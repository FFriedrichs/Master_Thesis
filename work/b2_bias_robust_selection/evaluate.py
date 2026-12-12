"""Verify predictions and quantify information transfer, paired errors and stress effects."""
import argparse
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from fold_data import CONFIG, FLIGHT, HERE, WORK
from selection import choose, time_whiten

KEYS = ["mode","selector","budget","trial","weight_rho","response","estimator","level_pct"]
PAIRKEY = [*FLIGHT,"seed"]
TARGETS = ("eff","flow")


def metrics(raw):
    per_engine = raw.groupby("engine").agg(mae=("ae","mean"),mse=("sq","mean"),
                                          bias=("err","mean"),boundary=("health_boundary","mean"))
    return dict(n_flights=len(raw[FLIGHT].drop_duplicates()), n=len(raw),
                mae_pp=raw.ae.mean(), rmse_pp=np.sqrt(raw.sq.mean()), bias_pp=raw.err.mean(),
                macro_mae_pp=per_engine.mae.mean(), macro_rmse_pp=np.sqrt(per_engine.mse).mean(),
                macro_bias_pp=per_engine.bias.mean(), boundary_pct=100*per_engine.boundary.mean())


def summarize(pred, out):
    rows, engines = [], []
    for axis in TARGETS:
        errors=100*(pred[f"pred_{axis}"]-pred[f"true_{axis}"])
        p=pred.assign(err=errors,ae=errors.abs(),sq=errors**2)
        for group,frame in p.groupby(KEYS):
            tags=dict(zip(KEYS,group),target=axis)
            for name,part in (("all",frame),("strong_flow",frame.loc[frame.true_flow<=-.04])):
                if part.empty:
                    continue
                rows.append(dict(**tags,stratum=name,**metrics(part)))
                for engine,sub in part.groupby("engine"):
                    engines.append(dict(**tags,stratum=name,engine=int(engine),**metrics(sub)))
    a,b=pd.DataFrame(rows),pd.DataFrame(engines)
    a.to_csv(out/"health_summary.csv",index=False)
    b.to_csv(out/"health_by_engine.csv",index=False)
    return a,b


def replay(p,archive,fallback):
    key=[*FLIGHT,"budget","level_pct","seed"]
    values=["pred_eff","pred_flow"]
    archive = archive if archive and archive.exists() else fallback
    historic=pd.read_csv(archive,usecols=lambda nm:nm in {*key,*values,"offset_sd_pct","weight","method"})
    historic=historic.rename(columns={"offset_sd_pct":"level_pct"})
    checks={}
    controls=[("gain","free","exact_free"),("gain","regularized","exact_regularized"),
              ("gain","J2","J2"),("missing","J2_noNc","J2_noNc"),("missing","R_noNc","R_noNc")]
    for mode,method,name in controls:
        weight="none" if name=="R_noNc" else "shrink"
        select=p.query("trial=='observed' and mode==@mode and estimator==@method and selector in ['A_S4','all64']")
        prior=historic.query("weight==@weight and method==@name")
        joined=select.merge(prior,on=key,suffixes=("","_archive"),validate="one_to_one")
        if joined.empty:
            assert name=="exact_regularized"
            continue
        x=joined[values].to_numpy()-joined[[c+"_archive" for c in values]].to_numpy()
        np.testing.assert_allclose(x,0.,rtol=0.,atol=3e-7 if name.startswith("exact") else 1e-10)
        checks[name]=dict(rows=len(x),max_native_abs_difference=float(np.abs(x).max()))
    return dict(archive=archive.name,checks=checks)


def primary_decision(metrics, by_engine, out):
    test=metrics.query("trial=='observed' and budget==8 and stratum=='all' and response=='outer'")
    keyed=test.set_index(["mode","selector","estimator","level_pct","target"])
    get=lambda mode,s,m,sd,y: float(keyed.loc[(mode,s,m,sd,y),"macro_mae_pp"])
    target="flow"
    a=get("gain","A_S4","free",.5,target)
    d=get("gain","D_robust","free",.5,target)
    forest=get("missing","A_S4","R_noNc",0.,target)
    d_eff=get("gain","D_robust","free",0.,"eff")
    a_eff=get("gain","A_S4","free",0.,"eff")
    outer=by_engine.query("trial=='observed' and mode=='gain' and estimator=='free' and "
                          "level_pct==.5 and target=='flow' and stratum=='all' and budget==8")
    mae=outer.pivot(index="engine",columns="selector",values="mae_pp")
    delta=mae.D_robust-mae.A_S4
    wins=int((delta<0).sum())
    criteria=dict(flow_beats_same_estimator_S4=d<a,flow_beats_historical_forest_without_Nc=d<forest,
                  n_engine_wins_meets_gate=wins>=CONFIG["thresholds"]["required_engines_better_than_A"],
                  clean_efficiency_within_5pct=d_eff<=a_eff*CONFIG["thresholds"]["max_clean_efficiency_mae_ratio"])
    result=dict(go=all(criteria.values()), criteria=criteria, flow_mae_pp=dict(A=a,D=d,R_noNc=forest),
                efficiency_clean_mae_pp=dict(A=a_eff,D=d_eff),engine_wins_vs_A=wins,
                delta_D_minus_A_flow_by_engine_pp=delta.to_dict())
    (out/"gate_decision.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


def information_link(p,info,out):
    base=p.query("trial=='observed' and budget==8 and response=='outer'")
    scalar=info.query("weight_rho==0 and budget==8").set_index(["mode","selector",*FLIGHT]).sort_index()
    results, details=[],[]
    for mode,estimator,sds in (("gain","free",(0.,.05,.1,.25,.5)),("missing","J2_noNc",(0.,))):
        for sd,axis in product(sds,TARGETS):
            df=base.query("mode==@mode and estimator==@estimator and level_pct==@sd").copy()
            df["AE_pp"] = 100*(df[f"pred_{axis}"]-df[f"true_{axis}"]).abs()
            e=df.groupby(["selector",*FLIGHT]).AE_pp.mean().unstack("selector")
            for candidate,control in product(("B_W","C_nominal","D_robust","P4_S5"),("A_S4","P4_S5")):
                if candidate==control:
                    continue
                mine=scalar.loc[(mode,candidate)].loc[e.index]
                old=scalar.loc[(mode,control)].loc[e.index]
                gain_Q=mine.min_eigen_bad_child/old.min_eigen_bad_child
                gain_F=mine.min_eigen_outer/old.min_eigen_outer
                reduction=e[control]-e[candidate]
                positive=gain_Q>1
                corr=spearmanr(np.log(gain_Q),reduction).statistic
                tag=dict(mode=mode,estimator=estimator,level_pct=sd,target=axis,selector=candidate,against=control)
                results.append(dict(**tag,Q_ratio_median=gain_Q.median(),Q_ratio_q25=gain_Q.quantile(.25),
                                    Q_ratio_q75=gain_Q.quantile(.75),nominal_ratio_median=gain_F.median(),
                                    fraction_Q_higher=positive.mean(),fraction_lower_AE=(reduction>0).mean(),
                                    fraction_lower_AE_if_Q_higher=(reduction.loc[positive]>0).mean(),
                                    fraction_both=(positive&(reduction>0)).mean(),pearson_rank=spearmanr(
                                        np.log(gain_F),reduction).statistic,
                                    spearman_Q_vs_AE_reduction=corr,mean_reduction_pp=reduction.mean()))
                if candidate=="D_robust" and control=="A_S4" and (sd in (0.,.5)):
                    details.append(pd.DataFrame(dict(Q_ratio=gain_Q,nominal_ratio=gain_F,
                                                     delta_abs_error_pp=-reduction)).reset_index().assign(**tag))
    pd.DataFrame(results).rename(columns={"pearson_rank":"spearman_outer_info_vs_AE_reduction"}).to_csv(
        out/"information_error_link.csv",index=False)
    pd.concat(details,ignore_index=True).to_csv(out/"paired_flight_information_error.csv",index=False)


def two_factor(metrics,out):
    m=metrics.query("trial=='observed' and response=='outer' and mode=='gain' and budget==8 and estimator in ['free','regularized']")
    records=[]
    for (sd,y,stratum),part in m.groupby(["level_pct","target","stratum"]):
        matrix=part.pivot(index="selector",columns="estimator",values="mae_pp")
        a=matrix.loc["A_S4"]
        for name,val in matrix.iterrows():
            records.append(dict(level_pct=sd,target=y,stratum=stratum,selector=name,
                                reference_free_pp=a.free,candidate_free_pp=val.free,
                                reference_regularized_pp=a.regularized,candidate_regularized_pp=val.regularized,
                                selection_difference_free_pp=val.free-a.free,
                                regularization_difference_at_fixed_selection_pp=val.regularized-val.free,
                                selection_by_regularization_interaction_pp=(val.regularized-val.free)-(a.regularized-a.free)))
    pd.DataFrame(records).to_csv(out/"regularization_factorial.csv",index=False)


def support_diagnostics(predictions, information, selection, out):
    keys = ["mode", "selector", "budget", *FLIGHT]
    geometry = information.loc[information.weight_rho.eq(0),
                               [*keys, "min_eigen_bad_child", "stable_child_fraction"]]
    diagnostics = geometry.merge(selection[[*keys, "share_low_support"]], on=keys, validate="one_to_one")
    quartile = diagnostics.groupby(["mode", "selector", "budget"]).min_eigen_bad_child.transform(
        "quantile", q=0.25)
    diagnostics["low_information"] = diagnostics.min_eigen_bad_child.le(quartile)
    diagnostics["low_support"] = diagnostics.share_low_support.gt(0)
    diagnostics["unstable_child"] = diagnostics.stable_child_fraction.lt(1)
    primary = predictions.query(
        "trial == 'observed' and ((estimator == 'free' and level_pct == .5) or estimator == 'J2_noNc')")
    primary = primary.merge(diagnostics, on=keys, validate="many_to_one")
    rows = []
    for (mode, selector, budget), block in primary.groupby(["mode", "selector", "budget"]):
        for axis in TARGETS:
            err = 100 * (block[f"pred_{axis}"] - block[f"true_{axis}"])
            data = block.assign(err=err, ae=err.abs(), sq=err**2)
            for name in ("low_information", "low_support", "unstable_child"):
                for flagged, part in data.groupby(name):
                    result = metrics(part)
                    rows.append(dict(mode=mode, selector=selector, budget=budget, target=axis,
                                     diagnostic=name, flagged=flagged, **result))
    pd.DataFrame(rows).to_csv(out/"support_diagnostics.csv", index=False)


def temporal_analysis(metrics,information,out):
    tags=["mode","selector","budget","target","level_pct","estimator","stratum"]
    selected=metrics.query("trial in ['observed','iid','corr'] and response=='outer' and estimator in ['free','J2_noNc']")
    idx=selected.set_index(tags+["trial","weight_rho"]).mae_pp
    geom=information.set_index(["mode","selector","budget","weight_rho"]).groupby(
        level=["mode","selector","budget","weight_rho"]).min_eigen_bad_child.median()
    records=[]
    for key in selected[tags].drop_duplicates().itertuples(index=False,name=None):
        if (*key,"iid",0.) not in idx:
            continue
        clean=idx.loc[(*key,"observed",0.)]
        i=idx.loc[(*key,"iid",0.)]
        c=idx.loc[(*key,"corr",0.)]
        gls=idx.loc[(*key,"corr",.5)]
        qs=[geom.loc[(*key[:3],rho)] for rho in (0.,.5)]
        records.append(dict(zip(tags,key),mae_observed_pp=clean,mae_stress_iid_pp=i,mae_stress_corr_fixed_pp=c,
                            mae_stress_corr_GLS_pp=gls,corr_minus_iid_pp=c-i,GLS_minus_fixed_pp=gls-c,
                            ratio_of_median_Q_corr_to_independence=qs[1]/qs[0]))
    pd.DataFrame(records).to_csv(out/"temporal_stress.csv",index=False)


def response_analysis(pred,out):
    records=[]
    data=pred.query("selector in ['A_S4','C_nominal','D_robust'] and trial in ['observed','response'] and budget==8 and "
                    "estimator in ['free','J2_noNc'] and level_pct in [0,.5]")
    for (mode,selector,level),b in data.groupby(["mode","selector","level_pct"]):
        for axis in TARGETS:
            p=b.assign(ae=100*(b[f"pred_{axis}"]-b[f"true_{axis}"]).abs())
            q=p.groupby([*FLIGHT,"response"]).ae.mean().unstack("response")
            children=q.drop(columns="outer")
            extrema=children.agg(["min","max"],axis=1)
            assert children.notna().sum(axis=1).eq(5).all()
            records.append(dict(mode=mode,selector=selector,level_pct=level,target=axis,
                                outer_mae_pp=q.outer.mean(),mean_of_flight_worst_inner_AE_pp=extrema["max"].mean(),
                                mean_of_flight_best_inner_AE_pp=extrema["min"].mean(),
                                median_range_inner_AE_pp=(extrema["max"]-extrema["min"]).median(),
                                share_all_children_worse_than_outer=(extrema["min"]>q.outer).mean()))
    pd.DataFrame(records).to_csv(out/"response_uncertainty.csv",index=False)


def contrast_analysis(pred,out):
    pairs=pd.read_csv(WORK/"b2_identifiability"/"target_overlap_matched.csv").query("W_support and contrast=='flow'")
    difficult=(pairs.engine_a<=4)&(pairs.engine_b<=4)
    assert len(pairs)==689 and difficult.sum()==26
    rows=[]
    subset=pred.query("trial=='observed' and level_pct in [0,.5] and "
                      "estimator in ['free','regularized','J2','J2_noNc','R_noNc']")
    keys=["mode","selector","budget","estimator","level_pct"]
    for key,b in subset.groupby(keys):
        for seed,frame in b.groupby("seed"):
            lookup=frame.set_index(FLIGHT)[["pred_eff","pred_flow"]]
            v=[lookup.loc[pd.MultiIndex.from_frame(pairs[[f"engine_{s}",f"cycle_{s}"]])].to_numpy() for s in ("a","b")]
            z=v[1]-v[0]
            flow=pairs.contrast_delta_b_minus_a.to_numpy()
            eff=pairs.anchor_delta_b_minus_a.to_numpy()
            for group,mask in (("all_flow",np.ones(len(flow),bool)),("difficult_1_to_4",difficult)):
                rows.append(dict(zip(keys,key),subset=group,seed=seed,n=int(mask.sum()),
                                 directions_correct=int((np.sign(z[:,1][mask])==np.sign(flow[mask])).sum()),
                                 flow_contrast_mae_pp=100*np.abs(z[:,1][mask]-flow[mask]).mean(),
                                 anchor_eff_mae_pp=100*np.abs(z[:,0][mask]-eff[mask]).mean()))
    pd.DataFrame(rows).to_csv(out/"flow_contrasts_by_seed.csv",index=False)


def offsets(pred,out):
    raw=pred.query("trial=='observed' and mode=='gain' and estimator in ['free','regularized']")
    rows=[]
    for key,q in raw.groupby(["selector","budget","estimator","level_pct"]):
        error=100*(q.estimated_gain-q.true_gain)
        rows.append(dict(zip(("selector","budget","estimator","level_pct"),key),MAE_gain_pp=error.abs().mean(),
                         RMSE_gain_pp=np.sqrt((error**2).mean()),bias_gain_pp=error.mean(),
                         boundary_pct=100*q.gain_boundary.mean()))
    pd.DataFrame(rows).to_csv(out/"gain_accuracy.csv",index=False)


def numerical_audit():
    rng=np.random.default_rng(5353)
    a,g=rng.normal(size=(5,10,7,2)),rng.normal(size=(5,10,7))
    candidate_ids=rng.permutation(np.arange(20,30))
    ordered=np.argsort(candidate_ids)
    def score(pick):
        mat=a[:,pick].reshape(len(a),-1,2)
        direction=g[:,pick].reshape(len(g),-1)
        projection=(mat - direction[...,None]*(np.einsum("ni,nij->nj",direction,mat)/
                    np.sum(direction**2,axis=1)[:,None])[:,None,:])
        return np.linalg.svd(projection,compute_uv=False)[:,-1].min()**2
    start=max(combinations(ordered,2),key=score)
    picked=list(start)
    while len(picked)<8:
        picked.append(max((j for j in ordered if j not in picked),key=lambda j:score(picked+[j])))
    np.testing.assert_array_equal(choose(a,g,candidate_ids),np.sort(picked))
    n,rho=8,.5
    k=(1-rho)*np.eye(n)+rho*np.ones((n,n))
    white=time_whiten(np.eye(n),rho,0)
    np.testing.assert_allclose(white@k@white.T,np.eye(n),atol=1e-14)
    return dict(selector_independently_recomputed=True, maximum_whitening_difference=float(
        np.abs(white@k@white.T-np.eye(n)).max()))


def main(out,archive):
    p=pd.read_csv(out/"predictions.csv.gz")
    info=pd.read_csv(out/"information_by_flight.csv")
    selection=pd.read_csv(out/"selection.csv")
    solver=pd.read_csv(out/"solver_check.csv")
    split=pd.read_csv(out/"fold_audit.csv")
    assert len(selection)==4680 and len(info)==9360 and len(split)==30 and len(solver)==24
    assert np.isfinite(p[["pred_eff","pred_flow"]]).all().all()
    assert p[FLIGHT].drop_duplicates().shape[0]==390
    assert p.loc[p.trial.eq("observed")].groupby(KEYS+["seed"]).size().eq(390).all()
    for x in split.itertuples():
        assert set(map(int,x.train.split("|"))).isdisjoint((x.outer,x.inner))
    archive_checks=replay(p,archive,WORK/"b2_thermodynamic_framework"/"ARCHIVED_A_REPLAY.csv.gz")
    metrics,engines=summarize(p,out)
    result=primary_decision(metrics,engines,out)
    information_link(p,info,out)
    two_factor(metrics,out)
    support_diagnostics(p,info,selection,out)
    temporal_analysis(metrics,info,out)
    response_analysis(p,out)
    contrast_analysis(p,out)
    offsets(p,out)
    verification=dict(archive_replay=archive_checks,predictions=len(p),selections=len(selection),
                      independent_profile_checks=len(solver),largest_relative_profile_gap=solver.relative_objective_gap.max(),
                      outer_folds=6,nested_folds=len(split), numerical_checks=numerical_audit())
    (out/"verification.json").write_text(json.dumps(verification,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    cli.add_argument("--phase51-archive",type=Path)
    args=cli.parse_args()
    main(args.out,args.phase51_archive)
