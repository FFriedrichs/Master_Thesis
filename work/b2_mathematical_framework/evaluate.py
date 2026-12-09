"""Post-hoc metrics and historical contrasts for the Phase 5.1 estimators."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from phase51_inputs import HERE, PHASE42, SCENARIOS
from common import CONTRAST, load_pool

TARGETS = ("eff", "flow")
METRICS = ("MAE", "RMSE", "Bias")
FLIGHT = ["engine","cycle","budget"]
COMPARE = ["budget","weight","method","offset_sd_pct"]
PAIRED = FLIGHT + ["scenario"]
FORECAST = COMPARE+FLIGHT[:2]+["seed","scenario","regime"]


def attach_truth(out):
    ids, _, _, y = load_pool()
    actual = ids[["engine","cycle"]].assign(actual_eff=y[:,0],actual_flow=y[:,1]).drop_duplicates()
    assert len(actual)==390 and not actual.duplicated(["engine","cycle"]).any()
    pre = pd.read_csv(out/"ds05_prediction_stage.csv")
    offs = pd.read_csv(out/"ds05_offset_truth.csv")
    post = pre.merge(actual,on=FLIGHT[:2],validate="many_to_one").merge(offs,on=PAIRED,validate="many_to_one")
    scen = pd.DataFrame(SCENARIOS,columns=["offset_sd_pct","seed"]).rename_axis("scenario").reset_index()
    post = post.merge(scen,on="scenario",validate="many_to_one")
    assert len(post)==len(pre) and not post.duplicated(PAIRED+["method","weight"]).any()
    assert post.groupby(COMPARE+["seed"], dropna=False).size().eq(390).all()
    funding = pd.read_csv(PHASE42/"evaluation_rows.csv",usecols=FLIGHT+["retrospective_covered","true_local_W_fraction"])
    post = post.merge(funding,on=FLIGHT,validate="many_to_one")
    post["strong_flow"] = post.actual_flow.le(-.04)
    post["unsupported"] = ~post.global_support | post.local_dense_fraction.lt(.75)
    for t in TARGETS:
        post[f"error_{t}"] = post[f"pred_{t}"]-post[f"actual_{t}"]
    post["offset_is_estimated"] = post.method.str.startswith(("exact_", "linear_")) | post.method.isin(
        ["indicator_free_offset","indicator_shrink_offset"])
    post["offset_error"] = post.estimated_offset - post.true_offset
    ref = post.query("method=='J2'")[PAIRED+["weight","error_eff","error_flow"]]
    linked = post.loc[post.weight.ne("none")].merge(ref,on=PAIRED+["weight"],suffixes=("", "_J2"),validate="many_to_one")
    for t in TARGETS:
        linked[f"abs_delta_{t}_J2"] = (linked[f"error_{t}"].abs() - linked[f"error_{t}_J2"].abs())
    offs = post.loc[post.offset_is_estimated].copy()
    no = post.loc[post.method.isin(("J2_noNc","indicator_noNc","R_noNc"))]
    assert no.groupby(FLIGHT + ["weight","method"])[["pred_eff","pred_flow"]].agg(
        lambda p: p.max() - p.min()).max().max()<1e-12
    return post, linked, offs


def summarize(series, keys):
    df = series.copy()
    for t in (*TARGETS,"offset"):
        e = df[f"error_{t}"] if t in TARGETS else df.offset_error
        df[f"abs_{t}"] = e.abs()
        df[f"sq_{t}"] = e**2
    outputs = {}
    for t in (*TARGETS,"offset"):
        outputs[f"MAE_{t}"]=(f"abs_{t}", "mean")
        outputs[f"RMSE_{t}"]=(f"sq_{t}", "mean")
        outputs[f"Bias_{t}"]=(f"error_{t}" if t in TARGETS else "offset_error", "mean")
    table = df.groupby(keys,as_index=False,dropna=False).agg(
        n=("scenario","size"),n_offset_values=("offset_error","count"),
        finite_rate=("finite","mean"), ever_at_health_bound=("health_bound","mean"),
        offset_bound_fraction=("offset_bound","mean"), unsupported_fraction=("unsupported","mean"),
        mean_sensor_rms=("reconstructed_rms","mean"), **outputs)
    for t in (*TARGETS,"offset"):
        table[f"RMSE_{t}"] = np.sqrt(table[f"RMSE_{t}"])
    return table


def metrics(data):
    for name in ("regime","retrospective_covered","strong_flow"):
        assert not data[name].isna().any()
    pieces = {"all":data, "strong_flow":data.loc[data.strong_flow],
              "retrospective_covered":data.loc[data.retrospective_covered],
              "retrospective_uncovered":data.loc[~data.retrospective_covered]}
    pieces.update({k:v for k,v in data.groupby("regime", sort=True)})
    entries = []
    for subset,d in pieces.items():
        local = summarize(d,COMPARE+["engine"])
        score_cols = [f"{m}_{t}" for t in (*TARGETS,"offset") for m in METRICS]
        score_cols += ["finite_rate","ever_at_health_bound","offset_bound_fraction","unsupported_fraction","mean_sensor_rms"]
        macro = local.groupby(COMPARE,as_index=False)[score_cols].mean()
        counts = local.groupby(COMPARE,as_index=False).agg(n=("n","sum"),n_engines=("engine","nunique"),
                                                          n_offset_values=("n_offset_values","sum"))
        macro = macro.merge(counts,on=COMPARE,validate="one_to_one").assign(engine="macro")
        pooled = summarize(d,COMPARE).assign(engine="pooled")
        entries.append(pd.concat((local,macro,pooled),ignore_index=True).assign(subset=subset))
    return pd.concat(entries,ignore_index=True)


def offset_association(offs):
    rows = []
    for name, view in [("pooled",offs), *offs.groupby("engine")]:
        for keys,g in view.groupby(COMPARE,sort=True):
            true = g.true_offset.to_numpy()
            estimate = g.estimated_offset.to_numpy()
            mu = np.std(estimate)
            rows.append(dict(zip(COMPARE,keys),engine=name,n=len(g), sd_true=np.std(true),sd_hat=mu,
                             correlation=np.corrcoef(estimate,true)[0,1] if mu>1e-15 and np.std(true)>1e-15 else np.nan,
                             mean_estimate=estimate.mean(),median_abs_estimate=np.median(abs(estimate))))
    return pd.DataFrame(rows)


def win_table(against):
    keys = COMPARE+["engine"]
    out = against.groupby(keys,as_index=False).agg(
        n=("scenario","size"),
        MAE_delta_eff_vs_J2=("abs_delta_eff_J2","mean"),MAE_delta_flow_vs_J2=("abs_delta_flow_J2","mean"),
        win_fraction_eff=("abs_delta_eff_J2",lambda d: (d<-1e-12).mean()),
        win_fraction_flow=("abs_delta_flow_J2",lambda d: (d<-1e-12).mean()))
    return out


def contrasts(pairs, pred, historical):
    history_keys = ["contrast_id","endpoint","budget","method","weight"]
    assert historical.groupby(history_keys).size().eq(2).all()
    history = historical.groupby(history_keys,as_index=False)[["pred_eff","pred_flow"]].mean().assign(kind="historical_W_rows")
    frames = [history]
    for side in ("a","b"):
        lookup = pairs[["contrast_id", f"engine_{side}", f"cycle_{side}"]]
        subset = pred.query("scenario==0")[["engine","cycle","budget","method","weight","pred_eff","pred_flow"]]
        subset = subset.merge(lookup,left_on=["engine","cycle"],right_on=[f"engine_{side}",f"cycle_{side}"])
        frames.append(subset.assign(endpoint=side,kind="selected_flight")[history_keys+["kind","pred_eff","pred_flow"]])
    all_values = pd.concat(frames,ignore_index=True)
    links = all_values.pivot(index=["contrast_id","budget","method","weight","kind"],columns="endpoint",
                              values=["pred_eff","pred_flow"])
    links.columns = [f"{target}_{side}" for target,side in links.columns]
    out = links.reset_index().merge(pairs,on="contrast_id",validate="many_to_one")
    for t in TARGETS:
        is_target = out.contrast.eq(t)
        out[f"true_{t}_delta"] = np.where(is_target,out.contrast_delta_b_minus_a,out.anchor_delta_b_minus_a)
        out[f"pred_{t}_delta"] = out[f"pred_{t}_b"]-out[f"pred_{t}_a"]
        out[f"abs_err_{t}"] = (out[f"pred_{t}_delta"]-out[f"true_{t}_delta"]).abs()
    flow = out.contrast.eq("flow")
    out["direction_correct"] = np.where(flow,out.true_flow_delta*out.pred_flow_delta,out.true_eff_delta*out.pred_eff_delta)>0
    out["contrast_error"] = np.where(flow,out.abs_err_flow,out.abs_err_eff)
    out["anchor_error"] = np.where(flow,out.abs_err_eff,out.abs_err_flow)
    out["difficulty"] = np.where(flow & out.engine_a.le(4) & out.engine_b.le(4),"difficult26","other")
    axes = ["budget","kind","method","weight","contrast"]
    stats = pd.concat([part.groupby(axes,as_index=False).agg(
        n=("contrast_id","size"),correct=("direction_correct","sum"), MAE_contrast=("contrast_error","mean"),
        MAE_anchor=("anchor_error","mean")).assign(cohort=cohort)
        for cohort,part in (("all",out),("difficult26",out.query("difficulty=='difficult26'")))],ignore_index=True)
    exact = stats.query("kind=='historical_W_rows' and cohort=='difficult26'").set_index(["method","weight"])
    assert int(exact.loc[("R","none"),"correct"])==0 and int(exact.loc[("R_noNc","none"),"correct"])==14
    assert int(exact.loc[("J2","shrink"),"correct"])==26
    return out,stats


def verify_indicator(pred, out):
    subset = pred.loc[pred.method.isin(("indicator_free_offset","linear_free"))]
    key = PAIRED+["weight"]
    u = subset.query("method=='indicator_free_offset'").set_index(key)
    b = subset.query("method=='linear_free' and ~health_bound").set_index(key)
    measured = u.loc[b.index,["pred_eff","pred_flow","estimated_offset"]]
    np.testing.assert_allclose(measured,b[measured.columns],atol=2e-9,rtol=0.)
    h = pd.read_csv(out/"ds05_fold_audit.csv")
    assert len(h)==30 and not h.duplicated(["engine","inner"]).any()
    for r in h.itertuples():
        assert set(map(int,r.trained.split("|"))) | {r.engine,r.inner} == set(range(1,7))
        assert not {r.engine,r.inner} & set(map(int,r.trained.split("|")))
        assert r.n_fit==16640 and r.n_covariance==4160
    v = pd.read_csv(out/"ds05_exact_solver_verification.csv")
    assert len(v)==48 and v.absolute_difference.max()<1e-7
    stage = pd.read_csv(out/"ds05_run_times.csv")
    return dict(n_flights=int(pred[["engine","cycle"]].drop_duplicates().shape[0]),n_forecasts=len(pred),
                n_nonfinite=int((~pred.finite).sum()),n_inner_folds=len(h),
                max_R_difference=stage.max_archived_R_difference.max(),
                max_J2_difference=stage.max_archived_J2_difference.max(),
                n_exact_multistart_checks=len(v),max_exact_difference=v.absolute_difference.max(),
                n_linear_equivalence_checks=len(b),max_linear_equivalence_difference=np.max(np.abs(
                    measured.to_numpy()-b[measured.columns].to_numpy())))


def raw_associations(signals, predictions):
    clean = predictions.query("method=='R' and scenario==0")[FLIGHT+["actual_eff","actual_flow"]]
    signal = signals.merge(clean,on=FLIGHT,validate="many_to_one")
    rows = []
    for label,sub in [("pooled",signal),*signal.groupby("engine")]:
        for (budget,sensor),g in sub.groupby(["budget","sensor"]):
            s = g[["mean_centered_residual","actual_eff","actual_flow"]].corr(method="spearman")
            rows.append(dict(engine=label,budget=budget,sensor=sensor,n=len(g),rho_eff=s.iloc[0,1],rho_flow=s.iloc[0,2]))
    return pd.DataFrame(rows)


def run(out):
    pred, linked, offs = attach_truth(out)
    checks=verify_indicator(pred,out)
    pairs = pd.read_csv(CONTRAST/"target_overlap_matched.csv").query("W_support")
    pairs = pairs[["contrast_id","engine_a","cycle_a","engine_b","cycle_b","contrast",
                   "anchor_delta_b_minus_a","contrast_delta_b_minus_a"]]
    contrast, summary = contrasts(pairs,pred,pd.read_csv(out/"ds05_matched_predictions.csv"))
    raw = raw_associations(pd.read_csv(out/"ds05_raw_sensor_signals.csv"),pred)
    result = {"predictions_by_flight.csv.gz":pred,"metrics_by_engine.csv":metrics(pred),
              "metrics_by_seed.csv":summarize(pred,COMPARE+["engine","seed"]),
              "paired_J2_comparison.csv":win_table(linked),"offset_diagnostics.csv":offset_association(offs),
              "cross_target_comparison.csv":contrast,"cross_target_summary.csv":summary,
              "sensor_signal_associations.csv":raw}
    for path,g in result.items():
        g.to_csv(out/path,index=False)
    for suffix,name in (("sensitivity","sensitivity_analysis"),("information","effective_information"),
                        ("noise","noise_amplification"),("responses","cross_sensitivity_analysis"),
                        ("weights","diagnostic_indicator_weights")):
        values = pd.concat([pd.read_csv(out/f"{source}_{suffix}.csv") for source in ("ds05","pycycle")],ignore_index=True)
        values.to_csv(out/f"{name}.csv",index=False)
    text = "\n".join(f"{key}: {value}" for key,value in checks.items())+"\n"
    (out/"evaluation_verification.log").write_text(text,encoding="utf-8")
    print(text, end="", flush=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    run(cli.parse_args().out)
