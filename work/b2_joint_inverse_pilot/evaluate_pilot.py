"""Attach held-out truth after prediction, audit parity, and compute comparisons."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from nested_inputs import HERE
from common import CONTRAST, TRANSFER, difficult, load_pool

KEY = ["engine", "cycle", "budget", "sensor_set", "disturbance", "seed"]
CASE = KEY[2:] + ["method", "weight"]
TARGETS = ("eff", "flow")
SUPPORT_LIMIT = .75
STRONG_FLOW = -.04


def retrospective(pred, ids, target):
    """No fitted component reads this output."""
    labels = ids[["engine", "cycle"]].assign(actual_eff=target[:, 0], actual_flow=target[:, 1])
    flights = labels.drop_duplicates()
    assert len(flights) == 390
    selections = pred[["engine", "cycle", "budget", "h5_rows", "healthy_bad_fraction"]].drop_duplicates()
    assert len(selections) == 780 and not selections.duplicated(KEY[:3]).any()
    support = pd.read_csv(HERE.parent / "b2_failure_mechanisms" / "local_target_support.csv",
                          usecols=["h5_row", "joint_target_and_W_covered", "adequate_W_coverage",
                                   "global_joint_hull"]).set_index("h5_row")
    selections["true_local_W_fraction"] = [
        support.loc[[int(x) for x in rows.split()], "joint_target_and_W_covered"].mean()
        for rows in selections.h5_rows]
    selections["retrospective_covered"] = selections.true_local_W_fraction >= SUPPORT_LIMIT
    ranges = {}
    for e in ids.engine.unique():
        tr = target[ids.engine.ne(e)]
        ranges[e] = tr.min(axis=0), tr.max(axis=0)
    for j, t in enumerate(TARGETS):
        low = flights.engine.map({e: v[0][j] for e, v in ranges.items()})
        high = flights.engine.map({e: v[1][j] for e, v in ranges.items()})
        flights = flights.assign(**{
            f"true_{t}_outside_marginal": (flights[f"actual_{t}"] < low) | (flights[f"actual_{t}"] > high),
            f"oracle_box_{t}_minimum_abs_error": np.maximum(
                0, np.maximum(low - flights[f"actual_{t}"], flights[f"actual_{t}"] - high)),
        })
    native = ids[["engine", "cycle", "h5_row"]].join(support["global_joint_hull"], on="h5_row")
    glob = native.drop(columns="h5_row").drop_duplicates()
    assert len(glob) == len(flights)
    flights = flights.merge(glob.rename(columns={"global_joint_hull": "true_global_hull"}),
                            on=["engine", "cycle"], validate="one_to_one")
    flights["strong_flow"] = flights.actual_flow.le(STRONG_FLOW)
    pred = pred.drop(columns=["healthy_bad_fraction", "h5_rows"]).merge(
        selections.drop(columns="h5_rows"), on=KEY[:3], validate="many_to_one").merge(
        flights, on=KEY[:2], validate="many_to_one")
    for t in TARGETS:
        pred[f"err_{t}"] = pred[f"pred_{t}"] - pred[f"actual_{t}"]
    return pred, selections


def verify(pred, selections, audit, ids):
    assert not pred.duplicated(KEY + ["method", "weight"]).any()
    assert np.isfinite(pred[["pred_eff", "pred_flow", "actual_eff", "actual_flow"]]).all().all()
    assert pred.groupby(CASE, dropna=False).size().eq(390).all()
    assert selections.h5_rows.str.split().str.len().eq(selections.budget).all()
    for row in audit.itertuples():
        held = {int(i) for i in str(row.outer_population).split("/")} | {row.inner_held_engine}
        train = set(map(int, row.train_engines.split("|")))
        assert held.isdisjoint(train) and train | held == set(ids.engine.unique())
        assert row.n_train == len(train)*4160 and row.n_inner == 4160
    assert len(audit) == 46 and not audit.duplicated(["outer_population", "inner_held_engine"]).any()
    reference = pd.read_csv(TRANSFER / "metrics_by_flight.csv", usecols=[
        "engine", "cycle", "sensor_set", "method", "budget", "disturbance", "noise_seed", "selection_seed",
        "pred_eff", "pred_flow"])
    reference = reference.query("method in ['S4','S64'] and budget in [8,64] and selection_seed==0")
    reference = reference.rename(columns={"noise_seed": "seed"}).drop(columns=["method", "selection_seed"])
    mask = pred.method.isin(["J0", "J1"])
    comparison = pred.loc[mask, KEY + ["pred_eff", "pred_flow"]].merge(
        reference, on=KEY, suffixes=("", "_archive"), validate="one_to_one")
    assert len(comparison) == mask.sum()
    for t in TARGETS:
        np.testing.assert_allclose(comparison[f"pred_{t}"], comparison[f"pred_{t}_archive"], atol=1e-12, rtol=0.)
    baseline = pred.loc[mask].set_index(KEY)
    fallback = pred.loc[pred.method.eq("J3") & ~pred.accepted].set_index(KEY)
    assert len(fallback) > 0
    np.testing.assert_allclose(fallback[["pred_eff", "pred_flow"]], baseline.loc[
        fallback.index, ["pred_eff", "pred_flow"]], atol=1e-13, rtol=0.)
    accepted = pred.loc[pred.method.eq("J3") & pred.accepted]
    assert accepted.W_covered_fraction.ge(SUPPORT_LIMIT).all()
    assert accepted.nearest_train_pair_max.le(.5 + 1e-12).all()
    assert accepted.local_region_status.eq("available").all()
    return len(comparison), len(fallback)


def reduce_errors(block):
    out = {}
    if block.empty:
        for t in TARGETS:
            out.update({f"{what}_{t}": np.nan for what in ("MAE", "RMSE", "Bias")})
        return out
    for t in TARGETS:
        error = block[f"err_{t}"].to_numpy()
        out.update({f"MAE_{t}": np.abs(error).mean(), f"RMSE_{t}": np.sqrt(np.mean(error**2)),
                    f"Bias_{t}": np.mean(error)})
    cent = block[["err_eff", "err_flow"]]
    out["signed_error_pearson"] = cent.corr().iloc[0, 1]
    return out


def metrics(frame, paired):
    result = []
    for key, block in frame.groupby(CASE, sort=True):
        case = dict(zip(CASE, key))
        for engine, sub in [("pooled", block), *block.groupby("engine", sort=True)]:
            if engine != "pooled":
                engine = str(engine)
            strata = {"all": sub, "strong_flow": sub.loc[sub.strong_flow],
                      "retrospective_covered": sub.loc[sub.retrospective_covered],
                      "retrospective_uncovered": sub.loc[~sub.retrospective_covered],
                      "true_outside_flow_marginal": sub.loc[sub.true_flow_outside_marginal],
                      "true_inside_flow_marginal": sub.loc[~sub.true_flow_outside_marginal],
                      "true_outside_global_hull": sub.loc[~sub.true_global_hull],
                      "accepted": sub.loc[sub.accepted], "fallback": sub.loc[~sub.accepted]}
            for scope, rows in strata.items():
                scores = reduce_errors(rows)
                result.append(dict(**case, engine=engine, subset=scope, n=len(rows),
                                   fraction_of_flights=len(rows)/len(sub),
                                   active_fraction=rows.active.mean(),
                                   active_given_accepted=rows.loc[rows.accepted, "active"].mean(),
                                   fallback_fraction=1-rows.accepted.mean(), seconds=rows.solve_seconds.sum(),
                                   **scores))
    folds = pd.DataFrame(result)
    num = ["MAE_eff", "RMSE_eff", "Bias_eff", "MAE_flow", "RMSE_flow", "Bias_flow",
           "fraction_of_flights", "active_fraction", "active_given_accepted", "fallback_fraction"]
    folds_only = folds.query("engine != 'pooled'")
    macro = folds_only.groupby(CASE + ["subset"], as_index=False)[num].mean().assign(engine="macro")
    counts = folds_only.groupby(CASE + ["subset"], as_index=False).agg(
        n=("n", "sum"), n_contributing_engines=("n", lambda n: n.gt(0).sum()))
    macro = macro.merge(counts, on=CASE + ["subset"], validate="one_to_one")
    combined = pd.concat((folds, macro), ignore_index=True)
    records = []
    for key, block in paired.groupby(CASE, sort=True):
        for engine, part in [("pooled", block), *block.groupby("engine", sort=True)]:
            scopes = {"all": part, "accepted_same_flights": part.loc[part.accepted],
                      "fallback": part.loc[~part.accepted], "strong_flow": part.loc[part.strong_flow],
                      "retrospective_covered": part.loc[part.retrospective_covered],
                      "retrospective_uncovered": part.loc[~part.retrospective_covered]}
            for scope, rows in scopes.items():
                if rows.empty:
                    continue
                for t in TARGETS:
                    for comparator in ("R", "J4"):
                        delta = rows[f"delta_abs_{t}_vs_{comparator}"]
                        records.append(dict(zip(CASE, key), engine=str(engine), target=t,
                                            comparator=comparator, subset=scope,
                                            n=len(delta), fraction_of_flights=len(rows)/len(part),
                                            method_MAE=rows[f"err_{t}"].abs().mean(),
                                            comparator_MAE=rows[f"err_{t}_{comparator}"].abs().mean(),
                                            method_RMSE=np.sqrt(np.mean(rows[f"err_{t}"]**2)),
                                            comparator_RMSE=np.sqrt(np.mean(rows[f"err_{t}_{comparator}"]**2)),
                                            mean_delta=delta.mean(), median_delta=delta.median(),
                                            fraction_improved=(delta < -1e-12).mean()))
    return combined, pd.DataFrame(records)


def paired_errors(pred):
    reference = pred.loc[pred.method.isin(["J0", "J1"]), KEY + [
        "err_eff", "err_flow", "pred_eff", "pred_flow"]]
    frame = pred.merge(reference, on=KEY, validate="many_to_one", suffixes=("", "_R"))
    cal = pred.loc[pred.method.eq("J4"), KEY + ["err_eff", "err_flow"]].rename(
        columns={f"err_{t}": f"err_{t}_J4" for t in TARGETS})
    frame = frame.merge(cal, on=KEY, validate="many_to_one")
    for t in TARGETS:
        for comp in ("R", "J4"):
            frame[f"delta_abs_{t}_vs_{comp}"] = np.abs(frame[f"err_{t}"]) - np.abs(frame[f"err_{t}_{comp}"])
            frame[f"delta_sq_{t}_vs_{comp}"] = frame[f"err_{t}"]**2 - frame[f"err_{t}_{comp}"]**2
    checks = frame.loc[frame.method.eq("J3") & ~frame.accepted]
    assert np.allclose(checks[["delta_abs_eff_vs_R", "delta_abs_flow_vs_R"]], 0, atol=1e-13, rtol=0.)
    return frame


def pair_endpoints(pred, pairs, history):
    primary = pred.query("disturbance == 'clean'")[KEY[:4] + ["method", "weight", "pred_eff", "pred_flow"]]
    meta = ["contrast_id", "engine_a", "cycle_a", "engine_b", "cycle_b",
            "contrast", "anchor_delta_b_minus_a", "contrast_delta_b_minus_a"]
    subset = pairs[meta]
    staged = []
    for side in ("a", "b"):
        table = primary.merge(subset[["contrast_id", f"engine_{side}", f"cycle_{side}"]],
                              left_on=KEY[:2], right_on=[f"engine_{side}", f"cycle_{side}"])
        staged.append(table[["contrast_id", "budget", "sensor_set", "method", "weight",
                             "pred_eff", "pred_flow"]].assign(endpoint=side, population="separate_LOEO",
                                                              data_kind="selected_flight"))
    side_keys = ["contrast_id", "budget", "sensor_set", "method", "weight",
                 "endpoint", "population", "data_kind"]
    assert not history.duplicated(side_keys + ["matching_fold_side"]).any()
    exact = history.query("data_kind == 'historical_W_rows'")
    assert exact.groupby(side_keys).size().eq(2).all()
    values = exact.groupby(side_keys, as_index=False)[["pred_eff", "pred_flow"]].mean()
    common = history.query("data_kind == 'selected_flight'")[side_keys + ["pred_eff", "pred_flow"]]
    values = pd.concat([values, common, *staged], ignore_index=True)
    keys = [k for k in side_keys if k != "endpoint"]
    compare = values.pivot(index=keys, columns="endpoint", values=["pred_eff", "pred_flow"])
    compare.columns = [f"{value}_{side}" for value, side in compare.columns]
    compare = compare.reset_index().merge(subset, on="contrast_id", validate="many_to_one")
    for target in TARGETS:
        compare[f"actual_delta_{target}"] = np.where(compare.contrast.eq(target),
            compare.contrast_delta_b_minus_a, compare.anchor_delta_b_minus_a)
        compare[f"pred_delta_{target}"] = compare[f"pred_{target}_b"] - compare[f"pred_{target}_a"]
        compare[f"contrast_error_{target}"] = compare[f"pred_delta_{target}"] - compare[f"actual_delta_{target}"]
    actual = np.where(compare.contrast.eq("flow"), compare.actual_delta_flow, compare.actual_delta_eff)
    estimated = np.where(compare.contrast.eq("flow"), compare.pred_delta_flow, compare.pred_delta_eff)
    compare["direction_correct"] = actual*estimated > 0
    compare["contrast_abs_error"] = abs(estimated - actual)
    compare["contrast_signed_error"] = estimated - actual
    compare["cross_target_abs_error"] = np.where(compare.contrast.eq("flow"),
                                                compare.contrast_error_eff.abs(), compare.contrast_error_flow.abs())
    compare["cross_target_signed_error"] = np.where(compare.contrast.eq("flow"),
                                                     compare.contrast_error_eff, compare.contrast_error_flow)
    return compare


def verify_matching(history, ids):
    pairs, saved = difficult(ids)
    assert len(saved) == 816
    exact = history.query("data_kind == 'historical_W_rows'").drop_duplicates(
        ["contrast_id", "endpoint", "matching_fold_side", "population"])
    for row in exact.itertuples():
        expected = saved.loc[(saved.contrast_id == row.contrast_id) &
                             (saved.held_fold_side == row.matching_fold_side), f"h5_row_{row.endpoint}"]
        np.testing.assert_array_equal(np.array(row.h5_rows.split(), dtype=int), expected.to_numpy())
    return pairs


def compare_contrasts(pred, history, ids):
    hard = verify_matching(history, ids)
    pairs_all = pd.read_csv(CONTRAST / "target_overlap_matched.csv").query("W_support")
    frame = pair_endpoints(pred, pairs_all, history)
    frame["difficult26"] = frame.contrast_id.isin(hard.contrast_id)
    exact = frame.query("data_kind == 'historical_W_rows' and method == 'R_matched'")
    counts = exact.groupby(["population", "sensor_set"]).direction_correct.sum()
    assert counts["separate_LOEO", "full14"] == 0
    assert counts["separate_LOEO", "full_noNc"] == 14
    assert counts["common_leave_two", "full14"] == 21
    keys = ["contrast", "population", "data_kind", "budget", "sensor_set", "method", "weight"]
    out = []
    for name, select in (("W_archive", frame.query("data_kind == 'selected_flight' and population == 'separate_LOEO'")),
                         ("difficult26", frame.loc[frame.difficult26])):
        sub = select.groupby(keys, as_index=False).agg(
            n=("contrast_id", "size"), correct=("direction_correct", "sum"),
            mean_contrast_abs_error=("contrast_abs_error", "mean"),
            mean_contrast_signed_error=("contrast_signed_error", "mean"),
            mean_cross_target_abs_error=("cross_target_abs_error", "mean"),
            mean_cross_target_signed_error=("cross_target_signed_error", "mean"))
        out.append(sub.assign(cohort=name, direction_accuracy=sub.correct/sub.n))
    return frame, pd.concat(out, ignore_index=True)


def risk_checks(pred):
    data = pred.query("disturbance == 'clean' and method in ['J2','J3'] and weight == 'shrink'")
    covariates = ["reconstructed_rms", "sigma_min", "condition", "min_deletion_cosine",
                  "max_deletion_drift", "W_covered_fraction", "nearest_train_pair_max",
                  "healthy_bad_fraction", "active"]
    stats, strata = [], []
    for keys, block in data.groupby(["budget", "sensor_set", "method"]):
        attrs = dict(zip(["budget", "sensor_set", "method"], keys))
        for engine, sub in [("pooled", block), *block.groupby("engine", sort=True)]:
            for target in TARGETS:
                for name in covariates:
                    valid = sub[[name, f"err_{target}"]].dropna()
                    n = len(valid)
                    r = spearmanr(valid[name].astype(float), valid[f"err_{target}"].abs()).statistic if (
                        n >= 3 and valid[name].nunique() > 1 and valid[f"err_{target}"].nunique() > 1) else np.nan
                    stats.append(dict(**attrs, engine=engine, target=target, observable=name, n=n, spearman_r=r))
            stable = sub.stable_axes.astype(bool)
            risks = {"stable_axes": stable, "unstable_axes": ~stable,
                     "condition_le_30": sub.condition.le(30), "condition_gt_30": sub.condition.gt(30),
                     "active_boundary": sub.active, "inactive_boundary": ~sub.active,
                     "accepted": sub.accepted, "fallback": ~sub.accepted}
            for name, where in risks.items():
                selected = sub.loc[where]
                strata.append(dict(**attrs, engine=engine, subset=name, n=len(selected), fraction=where.mean(),
                                   **reduce_errors(selected)))
    return pd.DataFrame(stats), pd.DataFrame(strata)


def run(out):
    ids, _, _, y = load_pool()
    source = pd.read_csv(out / "prediction_stage.csv")
    pred, selection = retrospective(source, ids, y)
    audit = pd.read_csv(out / "nested_split_audit.csv", dtype={"outer_population": str})
    n_reference, n_fallback = verify(pred, selection, audit, ids)
    paired = paired_errors(pred)
    metric, deltas = metrics(pred, paired)
    hist = pd.read_csv(out / "matched_and_common_predictions.csv")
    cross, cross_summary = compare_contrasts(pred, hist, ids)
    risk, risk_strata = risk_checks(pred)
    forecast_cols = KEY + ["method", "weight", "selection", "actual_eff", "actual_flow", "pred_eff", "pred_flow",
                           "err_eff", "err_flow", "status", "accepted", "active", "solve_seconds", "strong_flow",
                           "retrospective_covered", "true_local_W_fraction", "true_global_hull",
                           "true_eff_outside_marginal", "true_flow_outside_marginal",
                           "oracle_box_eff_minimum_abs_error", "oracle_box_flow_minimum_abs_error"]
    prediction_cols = set(forecast_cols) - set(KEY + ["method", "weight"])
    cols_diag = [c for c in pred if c not in prediction_cols]
    assert "status" in forecast_cols
    support = pred.loc[pred.weight.ne("none"), cols_diag + ["status", "accepted", "active", "retrospective_covered"]]
    pair_cols = KEY + ["method", "weight", "accepted", "strong_flow", "retrospective_covered"] + [
        c for c in paired if c.startswith("delta_")]
    calibration = deltas.query("method == 'J4' and comparator == 'R' and subset == 'all'").merge(
        metric.query("subset == 'all' and method == 'J4'"), on=CASE + ["engine", "subset"], how="left")
    outputs = {"predictions_by_flight": pred[forecast_cols], "metrics_by_engine": metric,
               "paired_method_comparison": paired[pair_cols], "paired_summary": deltas,
               "support_and_failure_diagnostics": support, "calibration_comparison": calibration,
               "cross_target_comparison": cross, "cross_target_summary": cross_summary, "evaluation_rows": selection,
               "observable_risk_associations": risk, "observable_risk_strata": risk_strata}
    for name, data in outputs.items():
        data.to_csv(out / f"{name}.csv", index=False)
    text = (f"Verified {n_reference:,} direct flight forecasts against the original archive, "
            f"{n_fallback:,} exact J3 fallbacks, {len(audit)} nested splits and all 816 matching row links. "
            f"{len(pred):,} forecasts on {selection[KEY[:2]].drop_duplicates().shape[0]} distinct flights.\n")
    (out / "verification.log").write_text(text, encoding="utf-8")
    print(text, end="", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    run(cli.parse_args().out)
