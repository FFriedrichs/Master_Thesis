"""Aggregate paired inverse, identifiability and matched-flight contrasts."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from development import HERE, WORK

KEYS = ["variant", "drop_Nc", "inversion", "budget", "offset_sd_pct"]
DESIGN_KEYS = ["variant", "drop_Nc", "mode", "budget"]
STATS = ["mae_pp", "rmse_pp", "bias_pp"]
TARGETS = ("eff", "flow")


def prediction_metrics(raw):
    frame = raw.copy()
    error = 100*(frame.predicted - frame.actual)
    frame["absolute"], frame["squared"], frame["signed"] = np.abs(error), error**2, error
    values = frame.groupby("engine").agg(mae_pp=("absolute", "mean"), mse=("squared", "mean"), bias_pp=("signed", "mean"))
    return dict(n_flights=len(frame[["engine", "cycle"]].drop_duplicates()), n=len(frame),
                mae_pp=frame.absolute.mean(), rmse_pp=np.sqrt(frame.squared.mean()), bias_pp=frame.signed.mean(),
                macro_mae_pp=values.mae_pp.mean(), macro_rmse_pp=np.sqrt(values.mse).mean(),
                macro_bias_pp=values.bias_pp.mean(), health_boundary_pct=100*frame.health_boundary.mean(),
                offset_boundary_pct=100*frame.offset_boundary.mean())


def inverse_summary(predictions, out):
    metrics, per_engine = [], []
    for axis in TARGETS:
        frame = predictions.rename(columns={f"true_{axis}": "actual", f"pred_{axis}": "predicted"})
        for key, block in frame.groupby(KEYS):
            tags = dict(zip(KEYS, key), target=axis)
            metrics.append(dict(**tags, group="all", **prediction_metrics(block)))
            for engine, subset in block.groupby("engine"):
                per_engine.append(dict(**tags, engine=engine, group="all", **prediction_metrics(subset)))
                severe = subset.loc[subset.severe_flow]
                if not severe.empty:
                    per_engine.append(dict(**tags, engine=engine, group="strong_flow", **prediction_metrics(severe)))
            severe_all = block.loc[block.severe_flow]
            if not severe_all.empty:
                metrics.append(dict(**tags, group="strong_flow", **prediction_metrics(severe_all)))
    summary = pd.DataFrame(metrics)
    base_keys = [key for key in KEYS if key != "variant"] + ["target", "group"]
    for table, file, join in ((summary, "inverse_summary.csv", base_keys),
                              (pd.DataFrame(per_engine), "inverse_by_engine.csv", base_keys + ["engine"])):
        base = table.loc[table.variant.eq("A"), join + STATS]
        report = table.merge(base, on=join, suffixes=("", "_A"), validate="many_to_one")
        report["mae_gain_pct"] = 100*(1 - report.mae_pp/report.mae_pp_A)
        report["rmse_gain_pct"] = 100*(1 - report.rmse_pp/report.rmse_pp_A)
        report.to_csv(out / file, index=False)
    subset = predictions.query("drop_Nc=='no' and inversion=='free'").copy()
    subset["abs_error_pp"] = 100*np.abs(subset.estimated_offset - subset.true_offset)
    subset["signed_error_pp"] = 100*(subset.estimated_offset - subset.true_offset)
    offset = []
    for key, block in subset.groupby(["variant", "budget", "offset_sd_pct"]):
        offset.append(dict(variant=key[0], budget=key[1], offset_sd_pct=key[2],
                           mae_pp=block.abs_error_pp.mean(), bias_pp=block.signed_error_pp.mean(),
                           rmse_pp=np.sqrt(np.mean(block.signed_error_pp**2)),
                           correlation=(block.estimated_offset.corr(block.true_offset) if key[2] else np.nan)))
    pd.DataFrame(offset).to_csv(out / "offset_summary.csv", index=False)


def archived_controls(pred, out):
    path = HERE / "ARCHIVED_A_REPLAY.csv.gz"
    historic = pd.read_csv(path).query("method in ['R', 'R_noNc']")
    truth = pred[["engine", "cycle", "true_eff", "true_flow", "severe_flow"]].drop_duplicates()
    historic = historic.merge(truth, on=["engine", "cycle"], validate="many_to_one")
    tables = []
    for axis in TARGETS:
        raw = historic.rename(columns={f"true_{axis}": "actual", f"pred_{axis}": "predicted"})
        keys = ["method", "budget", "offset_sd_pct"]
        for key, block in raw.groupby(keys):
            for name, subset in (("all", block), ("strong_flow", block.loc[block.severe_flow])):
                tags = dict(zip(keys, key), target=axis, group=name)
                tables.append(dict(**tags, **prediction_metrics(subset.assign(health_boundary=False,
                                                                             offset_boundary=False))))
    pd.DataFrame(tables).drop(columns=["health_boundary_pct", "offset_boundary_pct"]).to_csv(
        out / "archived_forest_summary.csv", index=False)


def geometry_summary(geom, inner, pred, out):
    x = geom.copy()
    x["sd_eff_pp"] = 100*x.sd_eff
    x["sd_flow_pp"] = 100*x.sd_flow
    clean = pred.query("offset_sd_pct==0").copy()
    clean["mode"] = clean.inversion.map({"zero": "known", "free": "free_offset"})
    x = x.merge(clean[DESIGN_KEYS + ["engine", "cycle", "true_eff", "true_flow", "pred_eff", "pred_flow"]],
                on=DESIGN_KEYS + ["engine", "cycle"], validate="one_to_one")
    x["observed_abs_eff_pp"] = 100*np.abs(x.pred_eff - x.true_eff)
    x["observed_abs_flow_pp"] = 100*np.abs(x.pred_flow - x.true_flow)
    columns = ["sigma_h1", "sigma_h2", "condition_health", "lambda_min", "min_eig_fraction",
               "sd_eff_pp", "sd_flow_pp", "sd_eff_multiplier", "sd_flow_multiplier",
               "angle_effective_deg", "corr_errors", "observed_abs_eff_pp", "observed_abs_flow_pp"]
    group = x.groupby(DESIGN_KEYS)
    summary = group[columns].median().add_suffix("_median").join(
        group[["rank_health", "rank_extended"]].min().add_suffix("_min")).reset_index()
    base = summary.loc[summary.variant.eq("A"), DESIGN_KEYS[1:] + ["lambda_min_median"]]
    summary = summary.merge(base, on=DESIGN_KEYS[1:], suffixes=("", "_A"), validate="many_to_one")
    summary["lambda_min_ratio_to_A"] = summary.lambda_min_median/summary.lambda_min_median_A
    summary.to_csv(out / "geometry_summary.csv", index=False)

    inner = inner.assign(abs_flow_to_eff=np.abs(inner.flow_to_eff), abs_eff_to_flow=np.abs(inner.eff_to_flow))
    agg = dict(n=("stable", "size"), stable_fraction=("stable", "mean"),
               cosine_eff_median=("cosine_eff", "median"), cosine_flow_median=("cosine_flow", "median"),
               drift_eff_median=("drift_eff", "median"), drift_flow_median=("drift_flow", "median"),
               abs_flow_to_eff_median=("abs_flow_to_eff", "median"),
               abs_eff_to_flow_median=("abs_eff_to_flow", "median"),
               abs_flow_to_eff_q95=("abs_flow_to_eff", lambda v: np.quantile(v, .95)),
               abs_eff_to_flow_q95=("abs_eff_to_flow", lambda v: np.quantile(v, .95)))
    inner.groupby(DESIGN_KEYS).agg(**agg).reset_index().to_csv(out / "inner_geometry_summary.csv", index=False)
    inner.groupby([*DESIGN_KEYS, "engine"]).agg(**agg).reset_index().to_csv(
        out / "inner_geometry_by_engine.csv", index=False)


def contrasts(p, out):
    """Use historical W-supported flight pairs and current independent flight estimates."""
    match = WORK / "b2_identifiability" / "target_overlap_matched.csv"
    pairs = pd.read_csv(match).query("W_support").copy()
    assert len(pairs) == 1044
    pairs["difficult"] = (pairs.contrast == "flow") & (pairs.engine_a <= 4) & (pairs.engine_b <= 4)
    assert pairs.difficult.sum() == 26
    summaries, cases = [], []
    for tags, block in p.query("offset_sd_pct==0").groupby(KEYS):
        v = block.set_index(["engine", "cycle"])
        delta = []
        for side in ("a", "b"):
            lookup = pd.MultiIndex.from_frame(pairs[[f"engine_{side}", f"cycle_{side}"]])
            delta.append(v.loc[lookup, ["pred_eff", "pred_flow"]].to_numpy())
        difference = delta[1] - delta[0]
        pure_flow = pairs.contrast.eq("flow")
        target = np.where(pure_flow, difference[:, 1], difference[:, 0])
        anchor = np.where(pure_flow, difference[:, 0], difference[:, 1])
        true = pairs.contrast_delta_b_minus_a.to_numpy()
        scored = pairs[["contrast_id", "contrast", "difficult"]].assign(
            target_error_pp=100*(target - true), anchor_error_pp=100*(anchor-pairs.anchor_delta_b_minus_a),
            correct=np.sign(target)==np.sign(true))
        parameters = dict(zip(KEYS, tags))
        cases.append(scored.assign(**parameters))
        for name, mask in (("eff", ~pure_flow), ("flow", pure_flow), ("difficult_flow_1_4", pairs.difficult)):
            b = scored[mask]
            summaries.append(dict(**parameters, contrast_group=name, n=len(b), correct=int(b.correct.sum()),
                                  target_MAE_pp=b.target_error_pp.abs().mean(),
                                  anchor_MAE_pp=b.anchor_error_pp.abs().mean()))
    pd.DataFrame(summaries).to_csv(out / "matched_flight_contrasts.csv", index=False)
    options = dict(index=False, compression={"method": "gzip", "mtime": 0})
    pd.concat(cases, ignore_index=True).to_csv(out / "matched_flight_contrast_details.csv.gz", **options)


def main(out):
    inverse = pd.read_csv(out / "oracle_predictions.csv.gz")
    geom = pd.read_csv(out / "oracle_geometry.csv.gz")
    inner = pd.read_csv(out / "oracle_inner_geometry.csv.gz")
    assert len(inverse) == 152100 and len(geom) == 11700 and len(inner) == 58500
    inverse_summary(inverse, out)
    archived_controls(inverse, out)
    geometry_summary(geom, inner, inverse, out)
    contrasts(inverse, out)
    audit = dict(predictions=len(inverse), geometry_records=len(geom), inner_geometry_records=len(inner),
                 contrasts=int(inverse[["engine", "cycle"]].drop_duplicates().shape[0]),
                 strong_flow_flights=int(inverse.loc[inverse.severe_flow, ["engine", "cycle"]].drop_duplicates().shape[0]))
    audit["unique_flights"] = audit.pop("contrasts")
    (out / "evaluation_audit.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    main(cli.parse_args().out)
