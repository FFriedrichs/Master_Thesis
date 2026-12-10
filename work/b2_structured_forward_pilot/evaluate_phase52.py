"""Evaluate locked baselines and apply the optional, gated neural inverse."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from forward_stage import HERE, PHASE42, PHASE51, PROTOCOL, BUDGETS, SCENARIO_IDS, frozen_s4
from phase51_inputs import SCENARIOS, offset_truth
from common import CONTRAST, ENGINES, NC, SENSORS, load_pool
from profile_inverse import MAX_BETA, Profile, active_box

KEY = ["engine","cycle","budget","offset_sd_pct","seed"]
SCENARIO = ["budget","offset_sd_pct","seed"]
NN_METHODS = ("NN_zero","NN_gain_free","NN_gain_regularized")
BASE_METHODS = {"J2":"J2","R":"R","R_noNc":"R_noNc",
                "exact_free":"Ridge_gain_free","exact_regularized":"Ridge_gain_regularized"}
OUTCOMES = ("eff","flow")
OFFSET_SCALE = .001


def archived_predictions():
    fields = KEY+["method","weight","regime","pred_eff","pred_flow","estimated_offset","finite",
                  "health_bound","offset_bound"]
    p = pd.read_csv(PHASE51/"predictions_by_flight.csv.gz",usecols=fields)
    p = p.loc[p.offset_sd_pct.isin(PROTOCOL["offset_sd_pct"]) & p.method.isin(BASE_METHODS) &
              p.weight.isin(("none","shrink"))].drop(columns="weight")
    p.method=p.method.map(BASE_METHODS)
    assert not p.duplicated(KEY+["method"]).any()
    assert p.groupby(SCENARIO+["method"]).size().eq(390).all()
    return p


def check_multistart(profile, z, beta, penalty):
    """Compare the exact gain profiler to an independent bounded optimizer."""
    from scipy.optimize import least_squares

    output=[]
    for j in (0,len(beta)-1):
        def vec(q):
            a=profile.a+q[2]*profile.d
            v=profile.x[j]-q[2]*profile.g-a@q[:2]
            return np.r_[v,np.sqrt(penalty)*q[2]]
        expected=np.sum(vec(np.r_[z[j],beta[j]])**2)
        fits=[least_squares(vec,np.r_[(profile.lo+profile.hi)/2,b],
                            bounds=(np.r_[profile.lo,-MAX_BETA],np.r_[profile.hi,MAX_BETA]),
                            ftol=1e-12,gtol=1e-12,xtol=1e-12) for b in (-15,0,15)]
        actual=min(2*p.cost for p in fits)
        if not np.isclose(expected,actual,atol=1e-8,rtol=1e-9):
            raise ArithmeticError(f"Exact profile disagrees with multistart: {expected} vs {actual}")
        output.append(abs(actual-expected))
    return max(output)


def neural_inverse(out, prepared, ids, gate):
    if not gate["passed"]:
        return None
    from run_pilot import archived_choices, partitions

    choices=archived_choices(ids)
    cfg=json.loads((PHASE51/"ds05_model_setup.json").read_text())
    rows, verification=[],[]
    for e in ENGINES:
        with np.load(out/"checkpoints"/f"outer_{e}.npz",allow_pickle=False) as save:
            f={k:save[k] for k in save.files}
        with np.load(prepared/f"fold_{e}.npz",allow_pickle=False) as save:
            np.testing.assert_array_equal(save["held"],f["held"])
            observed=save["observed_residual"][SCENARIO_IDS]
        held=f["held"]
        a0=f["center_prediction"]
        h=f["sensitivity"]*f["health_scale"][None,None,:]
        scale=f["health_scale"]
        lo,hi=f["health_lo"],f["health_hi"]
        w=np.linalg.solve(np.linalg.cholesky(f["covariance"]),np.diag(1./f["sensor_scale"]))
        a=w@h
        g=(f["reference"][:,NC]+a0[:,NC])[:,None]*w[None,:,NC]*OFFSET_SCALE
        d=w[None,:,NC,None]*h[:,NC,None,:]*OFFSET_SCALE
        centered=(observed-a0[None])@w.T
        s4=frozen_s4(ids,held,choices)
        for k,((engine,cycle),all_points) in enumerate(partitions(ids.iloc[held]).items()):
            for n in BUDGETS:
                ix=s4[k] if n==8 else all_points
                profile=Profile(a[ix].reshape(-1,2),g[ix].ravel(),d[ix].reshape(-1,2),
                                centered[:,ix].reshape(len(SCENARIO_IDS),-1),lo,hi)
                fixed=profile.known()
                free,b_free=profile.exact(0.)
                penalty=cfg[e-1]["offset_penalty"][f"shrink_{n}"]
                reg,b_reg=profile.exact(penalty)
                if k==32:
                    for m,z,b,pen in (("NN_gain_free",free,b_free,0.),
                                      ("NN_gain_regularized",reg,b_reg,penalty)):
                        error=check_multistart(profile,z,b,pen)
                        verification.append(dict(engine=int(e),budget=n,method=m,objective_gap=error))
                for method,z,b in zip(NN_METHODS,(fixed,free,reg),(np.zeros(len(fixed)),b_free,b_reg)):
                    pred=f["health_center"]+z*scale
                    valid=np.isfinite(pred).all(axis=1)&np.isfinite(b)
                    hb=active_box(z,lo,hi)
                    ob=(abs(b)>=MAX_BETA-1e-4)&(method!="NN_zero")
                    for j,case in enumerate(SCENARIO_IDS):
                        level,seed=SCENARIOS[case]
                        rows.append(dict(engine=engine,cycle=cycle,budget=n,offset_sd_pct=level,seed=seed,
                            method=method,pred_eff=pred[j,0],pred_flow=pred[j,1],estimated_offset=b[j]*OFFSET_SCALE,
                            finite=valid[j],health_bound=hb[j],offset_bound=ob[j]))
    data=pd.DataFrame(rows)
    ref=pd.read_csv(PHASE42/"evaluation_rows.csv",usecols=["engine","cycle","budget"])
    # The operating-regime labels are attached later, from identical archived points.
    assert data.groupby(SCENARIO+["method"]).size().eq(390).all()
    check=data[["engine","cycle","budget"]].drop_duplicates()
    assert len(check.merge(ref,validate="one_to_one"))==780
    pd.DataFrame(verification).to_csv(out/"neural_inverse_solver_verification.csv",index=False)
    return data


def apply_fallback(base, primary, label):
    signal=base.loc[base.method.eq("Ridge_gain_free"),KEY+["estimated_offset"]].rename(
        columns={"estimated_offset":"ridge_gain_signal"})
    reduced=base.loc[base.method.eq("R_noNc"),KEY+["pred_eff","pred_flow"]].rename(
        columns={"pred_eff":"eff_reduced","pred_flow":"flow_reduced"})
    target=base.loc[base.method.eq(primary)].merge(signal,on=KEY,validate="one_to_one").merge(
        reduced,on=KEY,validate="one_to_one")
    threshold=PROTOCOL["fallback"]["threshold_relative"]
    active=(target.ridge_gain_signal.abs()>threshold) | ~np.isfinite(target.ridge_gain_signal)
    target["fallback_used"]=active
    for t in OUTCOMES:
        target[f"pred_{t}"]=target[f"pred_{t}"].where(~active,target[f"{t}_reduced"])
    target["health_bound"]=target.health_bound & ~active
    target["offset_bound"]=target.offset_bound & ~active
    target["finite"]=np.isfinite(target[["pred_eff","pred_flow"]]).all(axis=1)
    target["estimated_offset"]=np.nan  # The diagnostic signal is not the hybrid's reported estimate.
    target["method"]=label
    return target.drop(columns=["eff_reduced","flow_reduced"])


def truth_for_scoring(ids,y):
    true=ids[["engine","cycle"]].assign(actual_eff=y[:,0],actual_flow=y[:,1]).drop_duplicates()
    assert len(true)==390 and not true.duplicated(["engine","cycle"]).any()
    records=[]
    for e in ENGINES:
        flights=ids.loc[ids.engine.eq(e)].reset_index(drop=True)
        scenarios=offset_truth(flights)
        for i in SCENARIO_IDS:
            level,seed=SCENARIOS[i]
            vector=scenarios[i].reshape(-1,64)
            assert np.all(vector==vector[:,:1])
            block=flights[["engine","cycle"]].iloc[::64].assign(offset_sd_pct=level,seed=seed,
                                                                 true_offset=vector[:,0])
            records.extend(block.assign(budget=n) for n in BUDGETS)
    return true,pd.concat(records,ignore_index=True)


def attach_errors(base,ids,y):
    y_true,b_true=truth_for_scoring(ids,y)
    p=base.merge(y_true,on=["engine","cycle"],validate="many_to_one").merge(b_true,on=KEY,validate="many_to_one")
    assert len(p)==len(base) and not p.duplicated(KEY+["method"]).any()
    for t in OUTCOMES:
        p[f"error_{t}"]=p[f"pred_{t}"]-p[f"actual_{t}"]
    p["strong_flow"]=p.actual_flow.le(PROTOCOL["severe_flow_at_or_below"])
    p["offset_error"]=p.estimated_offset-p.true_offset
    for t in OUTCOMES+("offset",):
        err=p[f"error_{t}"] if t!="offset" else p.offset_error
        p[f"abs_{t}"]=abs(err)
        p[f"sq_{t}"]=err**2
    return p


def measures(data, keys):
    summary={}
    for t in OUTCOMES+("offset",):
        summary.update({f"MAE_{t}":(f"abs_{t}","mean"),
                        f"RMSE_{t}":(f"sq_{t}","mean"),
                        f"Bias_{t}":(f"error_{t}" if t!="offset" else "offset_error","mean")})
    p=data.groupby(keys,as_index=False,dropna=False).agg(n=("cycle","size"),
        n_offset_values=("offset_error","count"), finite=("finite","mean"),
        health_bound_fraction=("health_bound","mean"), offset_bound_fraction=("offset_bound","mean"),
        fallback_fraction=("fallback_used","mean"),**summary)
    for t in OUTCOMES+("offset",):
        p[f"RMSE_{t}"]=np.sqrt(p[f"RMSE_{t}"])
    return p


def health_metrics(p):
    scenarios=["method","budget","offset_sd_pct"]
    categories={"all":p,"strong_flow":p.loc[p.strong_flow]}
    categories.update({k:v for k,v in p.groupby("regime",sort=True)})
    entries=[]
    for label,sub in categories.items():
        local=measures(sub,scenarios+["engine"])
        pooled=measures(sub,scenarios).assign(engine="pooled")
        vals=[c for c in local if c not in scenarios+["engine","n","n_offset_values"]]
        macro=local.groupby(scenarios,as_index=False)[vals].mean().assign(engine="macro")
        n=local.groupby(scenarios,as_index=False).agg(n=("n","sum"),n_offset_values=("n_offset_values","sum"))
        macro=macro.merge(n,on=scenarios,validate="one_to_one")
        entries.append(pd.concat((local,macro,pooled),ignore_index=True).assign(subset=label))
    return pd.concat(entries,ignore_index=True)


def offset_association(p):
    use=p.loc[p.method.str.endswith(("gain_free","gain_regularized"))]
    metrics=[]
    for scope,g in [("pooled",use),*use.groupby("engine")]:
        for (m,n,l),data in g.groupby(["method","budget","offset_sd_pct"]):
            rho=np.nan if l==0 else data[["true_offset","estimated_offset"]].corr().iloc[0,1]
            metrics.append(dict(engine=scope,method=m,budget=n,offset_sd_pct=l,n=len(data),correlation=rho,
                median_absolute_estimated_gain=data.estimated_offset.abs().median(),mae_gain=data.abs_offset.mean(),
                rmse_gain=np.sqrt(data.sq_offset.mean()),bias_gain=data.offset_error.mean()))
    return pd.DataFrame(metrics)


def forward_metrics(out):
    bases=[]
    for role in ("inner","outer"):
        source=pd.read_csv(out/f"forward_{role}_by_flight.csv")
        keys=["outer_engine","model","budget"]
        if role=="outer":
            keys+=["offset_sd_pct"]
        partitions=[("all",source),("strong_flow",source.loc[source.strong_flow])]
        partitions.extend(source.groupby("regime"))
        pieces=[]
        for subset,g in partitions:
            v=g.groupby(keys,as_index=False).agg(n=("cycle","size"),rmse=("sensor_nmse","mean"),
                nc_rmse=("nc_nrmse",lambda b:np.sqrt(np.mean(b**2))),
                whitened_rmse=("whitened_nrmse",lambda b:np.sqrt(np.mean(b**2))))
            v.rmse=np.sqrt(v.rmse)
            pieces.append(v.assign(subset=subset))
        bases.append(pd.concat(pieces,ignore_index=True).assign(role=role))
    return pd.concat(bases,ignore_index=True)


def forward_to_health(out,p,passed):
    f=pd.read_csv(out/"forward_outer_by_flight.csv")
    method_targets={"Ridge":"J2"}
    if passed:
        method_targets["Structured"]="NN_zero"
    results=[]
    for model,method in method_targets.items():
        data=f.loc[f.model.eq(model),KEY+["sensor_nrmse","nc_nrmse","whitened_nrmse"]].merge(
            p.loc[p.method.eq(method),KEY+["abs_eff","abs_flow"]],on=KEY,validate="one_to_one")
        # Average the matched seeds within each flight to avoid counting the same flight as independent.
        data=data.groupby(KEY[:-1],as_index=False).mean()
        for (n,l),group in data.groupby(["budget","offset_sd_pct"]):
            for e,scope in [("pooled",group),*group.groupby("engine")]:
                for t in OUTCOMES:
                    for fterm in ("sensor_nrmse","nc_nrmse","whitened_nrmse"):
                        r=spearmanr(scope[fterm],scope[f"abs_{t}"]).statistic
                        results.append(dict(budget=n,offset_sd_pct=l,engine=e,model=model,method=method,
                                            target=t,score=fterm,n=len(scope),rho=r))
    if passed:
        # Contrast model improvements on identical held flights as a separate relationship.
        columns=KEY+["sensor_nrmse"]
        fw=f.loc[f.model.eq("Structured"),columns].merge(f.loc[f.model.eq("Ridge"),columns],
                                                        on=KEY,suffixes=("_new","_base"),validate="one_to_one")
        q=p.loc[p.method.eq("NN_zero"),KEY+["abs_eff","abs_flow"]].merge(
            p.loc[p.method.eq("J2"),KEY+["abs_eff","abs_flow"]],on=KEY,suffixes=("_new","_base"),validate="one_to_one")
        vals=fw.merge(q,on=KEY,validate="one_to_one")
        vals=vals.groupby(KEY[:-1],as_index=False).mean()
        for (n,l),group in vals.groupby(["budget","offset_sd_pct"]):
            for t in OUTCOMES:
                delta=group[f"abs_{t}_new"]-group[f"abs_{t}_base"]
                dg=group.sensor_nrmse_new-group.sensor_nrmse_base
                results.append(dict(budget=n,offset_sd_pct=l,engine="pooled",model="Structured_vs_Ridge",
                                    method="NN_zero_vs_J2",target=t,score="paired_delta",n=len(group),
                                    rho=spearmanr(delta,dg).statistic,fraction_both_improve=np.mean((delta<0)&(dg<0))))
    return pd.DataFrame(results)


def separation(data):
    cols=["contrast_id","engine_a","cycle_a","engine_b","cycle_b","contrast",
          "anchor_delta_b_minus_a","contrast_delta_b_minus_a"]
    base=pd.read_csv(CONTRAST/"target_overlap_matched.csv").query("W_support")[cols]
    assert len(base)==1044
    idx=pd.MultiIndex.from_frame(data[["engine","cycle"]].drop_duplicates())
    sides=[idx.get_indexer(pd.MultiIndex.from_frame(base[[f"engine_{b}",f"cycle_{b}"]])) for b in ("a","b")]
    assert all((s>=0).all() for s in sides)
    flow=base.contrast.eq("flow").to_numpy()
    difficult=flow&base.engine_a.le(4).to_numpy()&base.engine_b.le(4).to_numpy()
    assert difficult.sum()==26
    actual=base.contrast_delta_b_minus_a.to_numpy()
    anchor=base.anchor_delta_b_minus_a.to_numpy()
    details,stats=[],[]
    values=["budget","offset_sd_pct","seed","method"]
    for key,p in data.groupby(values,sort=False):
        a,b=p.set_index(["engine","cycle"]).loc[idx,["pred_eff","pred_flow"]].to_numpy()[sides]
        pair=b-a
        delta=np.where(flow,pair[:,1],pair[:,0])
        other=np.where(flow,pair[:,0],pair[:,1])
        direct=actual*delta>0
        err=abs(delta-actual)
        anchor_err=abs(other-anchor)
        meta=dict(zip(values,key))
        if key[1]==0.:
            details.append(base.assign(**meta,direction_correct=direct,predicted_contrast=delta,
                                       predicted_anchor=other,MAE_contrast=err,MAE_anchor=anchor_err))
        for cohort,mask in (("flow_all",flow),("eff_all",~flow),("flow_difficult26",difficult)):
            stats.append(dict(**meta,cohort=cohort,n=int(mask.sum()),correct=int(direct[mask].sum()),
                              accuracy=float(direct[mask].mean()),MAE_contrast=err[mask].mean(),
                              MAE_anchor=anchor_err[mask].mean()))
    return pd.concat(details,ignore_index=True),pd.DataFrame(stats)


def run(out, prepared):
    ids,_,_,y=load_pool()
    gate=json.loads((out/"gate_decision.json").read_text())
    archive=archived_predictions()
    nn=neural_inverse(out,prepared,ids,gate)
    if nn is not None:
        regimes=archive[KEY+["regime"]].drop_duplicates()
        nn=nn.merge(regimes,on=KEY,validate="many_to_one")
        archive=pd.concat((archive,nn),ignore_index=True)
    # Construct every prediction and fallback before attaching held outcomes.
    variants=[archive,apply_fallback(archive,"J2","J2_fallback")]
    if nn is not None:
        variants.append(apply_fallback(archive,"NN_zero","NN_fallback"))
    forecasts=pd.concat(variants,ignore_index=True)
    forecasts.fallback_used=forecasts.fallback_used.eq(True)
    forecasts.to_csv(out/"health_predictions.csv.gz",index=False)
    p=attach_errors(forecasts,ids,y)
    metrics=health_metrics(p)
    c,cs=separation(p)
    tables={"metrics_by_engine":metrics,"metrics_by_seed":measures(p,["method","engine"]+SCENARIO),
        "offset_estimation":offset_association(p),"forward_summary":forward_metrics(out),
        "forward_vs_health":forward_to_health(out,p,gate["passed"]),
        "clean_historical_contrasts":c,"matched_contrast_summary":cs}
    # The original W-matched measurement-row analyses deliberately stay separate from flight means.
    historical=pd.read_csv(PHASE51/"cross_target_summary.csv").query(
        "kind=='historical_W_rows' and cohort=='difficult26' and method in @BASE_METHODS and weight in ['none','shrink']")
    tables["historical_W_row_baselines"]=historical.assign(method=historical.method.map(BASE_METHODS))
    switch=p.loc[p.method.str.endswith("fallback")]
    old=p.loc[p.method.isin(("J2","NN_zero")),KEY+["method","abs_eff","abs_flow"]]
    old=old.assign(method=old.method.map({"J2":"J2_fallback","NN_zero":"NN_fallback"}))
    paired=switch.merge(old,on=KEY+["method"],suffixes=("","_primary"),validate="one_to_one")
    for t in OUTCOMES:
        paired[f"delta_{t}"]=paired[f"abs_{t}"]-paired[f"abs_{t}_primary"]
    tables["fallback_analysis"]=paired.groupby(["method","engine","budget","offset_sd_pct"],as_index=False).agg(
        n=("cycle","size"),switched=("fallback_used","sum"),mean_delta_eff=("delta_eff","mean"),
        mean_delta_flow=("delta_flow","mean"),benefited_flow=("delta_flow",lambda v:(v<0).sum()),
        worsened_flow=("delta_flow",lambda v:(v>0).sum()))
    for name,value in tables.items():
        value.to_csv(out/f"{name}.csv",index=False)
    if not gate["passed"]:
        assert not any(m.startswith("NN_") for m in p.method.unique())
    assert p.groupby(SCENARIO+["method"]).size().eq(390).all()
    misc=dict(gate_passed=gate["passed"],n_forecasts=len(p),methods=sorted(p.method.unique()),
              n_fallback_switches=int(switch.fallback_used.sum()),n_scenario_cases=len(SCENARIO_IDS),
              n_historical_flight_pairs=int(c.contrast_id.nunique()))
    (out/"evaluation_check.json").write_text(json.dumps(misc,indent=2))
    print(misc,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    cli.add_argument("--prepared",type=Path,default=PHASE51/"run_data")
    a=cli.parse_args()
    run(a.out,a.prepared)
