"""Score matched DS05 flight estimates and check established controls."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_phase52b import BUDGETS, CFG, HERE, NAMES, PHASE52A, WORK, fixed_choices

FLIGHT = ["engine", "cycle", "budget"]
DIFFICULT = "difficult_flow_1_4"
TARGETS = ("eff", "flow")


def add_controls(predictions):
    markers = predictions[FLIGHT + ["true_eff", "true_flow"]].drop_duplicates()
    replay = pd.read_csv(PHASE52A/"ARCHIVED_A_REPLAY.csv.gz").query("offset_sd_pct==0")
    archive_base = replay.query("method=='J2_noNc' and weight=='shrink'")
    oracle = pd.read_csv(PHASE52A/"oracle_predictions.csv.gz").query(
        "offset_sd_pct==0 and variant=='D' and drop_Nc=='yes' and inversion=='zero'")
    comparator = {"J2_noNc": archive_base, "Oracle_D": oracle}
    checks = {}
    for model, past in comparator.items():
        local = predictions.loc[predictions.model.eq(model)]
        comparison = local.merge(past[FLIGHT+["pred_eff", "pred_flow"]], on=FLIGHT, suffixes=("", "_archive"),
                                 validate="one_to_one")
        assert len(comparison) == len(local) == 780 and comparison.valid.all()
        gaps = [np.max(np.abs(comparison[f"pred_{t}"]-comparison[f"pred_{t}_archive"])) for t in TARGETS]
        np.testing.assert_allclose(gaps, 0, atol=1e-10, rtol=0.)
        checks[model] = dict(rows=len(comparison), native_max_gap=max(gaps))
    forest = replay.query("method=='R_noNc'")[FLIGHT+["pred_eff", "pred_flow"]].assign(
        model="R_noNc", valid=True, health_boundary=np.nan)
    forest = forest.merge(markers, on=FLIGHT, validate="one_to_one")
    assert len(forest) == 780
    return pd.concat((predictions, forest), ignore_index=True), checks


def scores(block, axis):
    error = 100*(block[f"pred_{axis}"]-block[f"true_{axis}"])
    mse = error.pow(2)
    return dict(n=len(block), n_valid=error.count(), mae_pp=error.abs().mean(),
                rmse_pp=np.sqrt(mse.mean()), bias_pp=error.mean(),
                macro_mae_pp=error.abs().groupby(block.engine).mean().mean(),
                macro_rmse_pp=np.sqrt(mse.groupby(block.engine).mean()).mean(),
                macro_bias_pp=error.groupby(block.engine).mean().mean(),
                bound_rate_pct=100*block["health_boundary"].astype(float).where(block.valid).mean())


def summarize(pred, out):
    metrics = []
    by_engine = []
    for (model, budget), block in pred.groupby(["model", "budget"]):
        for agent, rows in (("all", block), ("strong_flow", block[block.true_flow <= -.04])):
            for axis in TARGETS:
                tags = dict(model=model, budget=budget, stratum=agent, target=axis)
                metrics.append(dict(**tags, **scores(rows, axis)))
                by_engine.extend(dict(**tags, engine=engine, **scores(frame, axis))
                                 for engine, frame in rows.groupby("engine"))
    summary, engines = pd.DataFrame(metrics), pd.DataFrame(by_engine)
    summary.to_csv(out/"health_metrics.csv", index=False)
    engines.to_csv(out/"health_by_engine.csv", index=False)

    paired = []
    base = pred.set_index(["model"]+FLIGHT)
    for model in NAMES:
        candidate = base.loc[model].sort_index().reset_index()
        for reference in ("J2_noNc", "R_noNc"):
            table = candidate.merge(base.loc[reference].reset_index(), on=FLIGHT,
                                    suffixes=("", "_base"), validate="one_to_one")
            for axis in TARGETS:
                table["error"] = np.abs(100*(table[f"true_{axis}"]-table[f"pred_{axis}"]))
                table["ref_error"] = np.abs(100*(table[f"true_{axis}_base"]-table[f"pred_{axis}_base"]))
                for (budget, engine), block in table.groupby(["budget", "engine"]):
                    paired.append(dict(model=model, against=reference, budget=budget, engine=engine, target=axis,
                                       n=len(block), n_valid=int(block.valid.sum()),
                                       n_improved=int((block.error < block.ref_error).sum()),
                                       mae_delta_pp=(block.error-block.ref_error).mean(),
                                       mae_change_pct=100*(block.error.mean()/block.ref_error.mean()-1)))
    paired = pd.DataFrame(paired)
    paired.to_csv(out/"paired_differences_by_engine.csv", index=False)
    return summary, paired


def state_scores(frame, out):
    assert (frame.pred_P30 > frame.Ps30).all() and (frame.pred_W25 > 0).all()
    ids = frame[["h5_row", "engine", "cycle"]].drop_duplicates().reset_index(drop=True)
    locked = fixed_choices(ids)
    selected_ids = ids.h5_row.iloc[np.concatenate(list(locked.values()))]
    summary = []
    for budget in BUDGETS:
        subset = frame if budget == 64 else frame[frame.h5_row.isin(selected_ids)]
        for (engine, name), block in subset.groupby(["engine", "model"]):
            qtrain = frame.loc[(frame.model == name) & (frame.engine != engine)]
            for q in ("P30", "W25"):
                err = block[f"pred_{q}"] - block[q]
                f = block.assign(err=err, severe=(block.true_flow <= -.04))
                for stratum, part in (("all", f), ("strong_flow", f.loc[f.severe])):
                    if part.empty:
                        continue
                    rmse = np.sqrt(np.mean(part.err**2))
                    summary.append(dict(engine=engine, model=name, budget=budget, state=q, stratum=stratum,
                                        rows=len(part), flights=part.cycle.nunique(), MAE=np.mean(np.abs(part.err)),
                                        RMSE=rmse, Bias=np.mean(part.err),
                                        NRMSE_training_raw_sd=rmse/qtrain[q].std(ddof=0),
                                        nrmse_pct_of_actual_median=100*rmse/part[q].median()))
    pd.DataFrame(summary).to_csv(out/"state_metrics.csv", index=False)


def contrasts(pred, out):
    paired = pd.read_csv(WORK/"b2_identifiability"/"target_overlap_matched.csv").query("W_support").copy()
    assert len(paired) == 1044
    flow = paired.contrast.eq("flow")
    groups = {"eff": ~flow, "flow": flow, DIFFICULT: flow & paired.engine_a.le(4) & paired.engine_b.le(4)}
    assert groups[DIFFICULT].sum() == 26
    rows = []
    for (model, budget), block in pred.groupby(["model", "budget"]):
        lookup = block.set_index(["engine", "cycle"])[["pred_eff", "pred_flow"]]
        a = lookup.loc[pd.MultiIndex.from_frame(paired[["engine_a", "cycle_a"]])].to_numpy()
        b = lookup.loc[pd.MultiIndex.from_frame(paired[["engine_b", "cycle_b"]])].to_numpy()
        z = b-a
        changed = np.where(flow, z[:,1], z[:,0])
        anchor = np.where(flow, z[:,0], z[:,1])
        actual_changed = paired.contrast_delta_b_minus_a.to_numpy()
        for label, ix in groups.items():
            n_valid = int(np.isfinite(changed[ix]).sum())
            rows.append(dict(model=model, budget=budget, contrast=label, n=int(ix.sum()), n_valid=n_valid,
                             correct=int((np.sign(changed[ix]) == np.sign(actual_changed[ix])).sum()),
                             changed_mae_pp=100*pd.Series(np.abs(changed[ix]-actual_changed[ix])).mean(),
                             anchor_mae_pp=100*pd.Series(np.abs(anchor[ix]-paired.anchor_delta_b_minus_a[ix])).mean()))
    pd.DataFrame(rows).to_csv(out/"contrasts.csv", index=False)


def decision(metrics, paired, out):
    all_cases = metrics.query("stratum=='all'").set_index(["budget", "model", "target"])
    result = {}
    for name in NAMES:
        result[name] = {}
        for budget in BUDGETS:
            eff = all_cases.loc[budget, name, "eff"]
            flow = all_cases.loc[budget, name, "flow"]
            rf = all_cases.loc[budget, "R_noNc", "flow"].macro_mae_pp
            j2 = all_cases.loc[budget, "J2_noNc", "flow"].macro_mae_pp
            j2eff = all_cases.loc[budget, "J2_noNc", "eff"].macro_mae_pp
            wins = paired.query("model==@name and budget==@budget and against=='R_noNc' and target=='flow'")
            checks = dict(complete=int(flow.n_valid)==390, beats_j2=flow.macro_mae_pp < j2,
                          beats_forest=flow.macro_mae_pp < rf,
                          enough_engine_wins=int((wins.mae_delta_pp < 0).sum()) >= CFG["success"]["minimum_flow_engine_wins_vs_forest"],
                          efficiency_tolerance=eff.macro_mae_pp <= j2eff*CFG["success"]["maximum_eff_mae_ratio_vs_j2_noNc"])
            result[name][str(budget)] = dict(checks={key:bool(value) for key,value in checks.items()},
                                              engines_beating_forest=int((wins.mae_delta_pp < 0).sum()),
                                              pass_budget=all(checks.values()))
        result[name]["go"] = all(result[name][str(n)]["pass_budget"] for n in BUDGETS)
    (out/"gate_decision.json").write_text(json.dumps(result, indent=2)+"\n")
    return result


def verify_audit(out, replay):
    audit = pd.read_csv(out/"reconstruction_splits.csv")
    fits = pd.read_csv(out/"reconstruction_fits.csv")
    gradient = pd.read_csv(out/"jacobian_checks.csv")
    assert len(audit) == 2*(6 + 30 + 60)
    assert len(fits) == 2*(6+15+20)
    assert len(gradient) == 24
    for row in audit.itertuples():
        trained = list(map(int, row.trained.split("|")))
        assert row.prediction_engine not in trained and len(trained)==row.reconstruction_fit_engines
        assert row.n_train_rows == 4160*len(trained) and row.n_prediction_rows==4160
    calibration = pd.read_csv(out/"covariance_splits.csv")
    solver = pd.read_csv(out/"solver_checks.csv")
    assert len(calibration)==120 and not calibration.duplicated(["outer", "inner", "model"]).any()
    assert len(solver)==72
    for row in calibration.itertuples():
        used = list(map(int, row.fit_engines.split("|")))
        assert len(used)==4 and row.outer not in used and row.inner not in used
        assert row.n_fit == 16640 and row.n_covariance == 4160
    data = dict(baseline_replay=replay, reconstruction_predictions=len(audit), unique_models=len(fits),
                covariance_splits=len(calibration), independent_solver_checks=len(solver),
                max_relative_solver_gap=solver.relative_objective_gap.max(),
                maximum_jacobian_gap=gradient.maximum_native_derivative_error.max())
    (out/"verification.json").write_text(json.dumps(data, indent=2)+"\n")


def main(out):
    predictions = pd.read_csv(out/"inverse_predictions.csv.gz")
    state = pd.read_csv(out/"state_predictions.csv.gz")
    assert len(predictions)==3120 and not predictions.duplicated(FLIGHT+["model"]).any()
    assert len(state)==49920 and not state.duplicated(["h5_row", "model"]).any()
    both, replay = add_controls(predictions)
    summary, paired = summarize(both, out)
    contrasts(both, out)
    state_scores(state, out)
    decision(summary, paired, out)
    verify_audit(out, replay)
    both.to_csv(out/"health_predictions_with_forest.csv.gz", index=False,
                compression={"method":"gzip", "mtime":0})


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    main(cli.parse_args().out)
