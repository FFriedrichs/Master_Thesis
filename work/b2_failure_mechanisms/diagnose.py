"""Diagnose S4/S5 differences, historical contrasts and Healthy-Reference offsets."""
import argparse
from pathlib import Path
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import (HERE,TRANSFER,ROBUST,B,SENSORS,NC,ENGINES,Y_NAMES,FLIGHT,
                    cache,difficult,held_data,healthy,load_pool)

SELECT=["sensor_set","disturbance","noise_seed","budget","engine","cycle"]
TARGETS={"eff":B.TARGETS[0],"flow":B.TARGETS[1]}


def severity(values,thresholds):
    return np.select([values<=thresholds[0],values<=thresholds[1]],["strong","moderate"],default="weak")


def compare_selectors(out,ids,y,support):
    raw=pd.read_csv(TRANSFER/"metrics_by_flight.csv")
    raw=raw.loc[raw.method.isin(["S4","S5"])].copy()
    a=raw.loc[raw.method.eq("S4")]; b=raw.loc[raw.method.eq("S5")]
    assert len(a)==len(b) and not a.duplicated(SELECT).any() and not b.duplicated(SELECT).any()
    paired=a.merge(b,on=SELECT,suffixes=("_S4","_S5"),validate="one_to_one")
    sample=pd.read_csv(TRANSFER/"flight_point_selections.csv",usecols=[
        "engine","cycle","sensor_set","method","budget","mean_W_pair_distance"])
    ss=sample.query("method in ['S4','S5']")
    ss=ss.pivot(index=["engine","cycle","sensor_set","budget"],columns="method",values="mean_W_pair_distance")
    ss.columns=[f"W_spread_{col}" for col in ss]
    columns=["engine","cycle","sensor_set","budget"]
    paired=paired.merge(ss.reset_index(),on=columns,validate="many_to_one")
    source=support.groupby(FLIGHT,as_index=False).agg(
        fraction_locally_joint_supported=("joint_target_and_W_covered","mean"))
    paired=paired.merge(source,on=FLIGHT,validate="many_to_one")
    ranges={}
    for e in ENGINES:
        train=ids.engine.ne(e)
        ranges[e]=(y[train].min(axis=0),y[train].max(axis=0))
    outputs=[]
    for i,t in enumerate(Y_NAMES):
        actual=paired[f"actual_{t}_S4"]
        np.testing.assert_array_equal(actual,paired[f"actual_{t}_S5"])
        abs4=paired[f"err_{t}_S4"].abs()
        abs5=paired[f"err_{t}_S5"].abs()
        lo=paired.engine.map({k:v[0][i] for k,v in ranges.items()})
        hi=paired.engine.map({k:v[1][i] for k,v in ranges.items()})
        flow=paired.actual_flow_S4
        diag=pd.cut(paired.healthy_bad_candidates_S4,[-1,8,32,64],labels=["0to8","9to32","over32"])
        records=paired[SELECT].assign(target=t,actual=actual,
            signed_error_S4=paired[f"err_{t}_S4"],signed_error_S5=paired[f"err_{t}_S5"],
            absolute_error_S4=abs4,absolute_error_S5=abs5,paired_delta_abs_S5_minus_S4=abs5-abs4,
            w_spread_S4=paired.W_spread_S4,w_spread_S5=paired.W_spread_S5,
            true_flow=flow,flow_severity=severity(flow,(-.04,-.01)),
            target_severity=severity(actual,(-.015,-.005) if t=="eff" else (-.04,-.01)),
            poor_healthy_candidates=paired.healthy_bad_candidates_S4,reference_bin=diag,
            selected_healthy_bad_S4=paired.n_selected_healthy_bad_S4,
            selected_healthy_bad_S5=paired.n_selected_healthy_bad_S5,
            insufficient_information=paired.insufficient_information_coverage_S5,
            S5_mode=paired.mode_S5,train_target_min=lo,train_target_max=hi,
            target_range=np.select([actual<lo-1e-12,actual>hi+1e-12],["below","above"],default="within"),
            joint_support_fraction=paired.fraction_locally_joint_supported,
            joint_support_bin=np.where(paired.fraction_locally_joint_supported>=.5,"majority_supported","poor_support"))
        outputs.append(records)
    data=pd.concat(outputs,ignore_index=True)
    data.to_csv(out/"s4_s5_paired_analysis.csv",index=False,float_format="%.11g")
    fixed=["sensor_set","disturbance","budget","engine","cycle","target"]
    analysis=data.groupby(fixed,as_index=False).agg(
        **{v:(v,"first") for v in ("flow_severity","target_severity","reference_bin","insufficient_information",
                                  "target_range","joint_support_bin","S5_mode")},
        delta=("paired_delta_abs_S5_minus_S4","mean"),
        a4=("absolute_error_S4","mean"),a5=("absolute_error_S5","mean"),
        e4=("signed_error_S4","mean"),e5=("signed_error_S5","mean"),
        n_repetitions=("noise_seed","size"))
    dimensions=("flow_severity","target_severity","reference_bin","insufficient_information","target_range","joint_support_bin")
    summary=[]
    strata=["sensor_set","disturbance","budget","target"]
    def summary_rows(x,property):
        groups=x.groupby([*strata,"engine",property],sort=True,observed=True)
        agg=groups.agg(n_flights=("delta","size"),n_repetitions=("n_repetitions","sum"),mean_delta=("delta","mean"),
                       median_delta=("delta","median"),mae_S4=("a4","mean"),mae_S5=("a5","mean"),
                       bias_S4=("e4","mean"),bias_S5=("e5","mean"),
                       fraction_better=("delta",lambda s:(s<-1e-12).mean()))
        for quantile in (.05,.25,.75,.95):
            agg[f"q{int(100*quantile)}_delta"]=groups.delta.quantile(quantile)
        return agg.reset_index().rename(columns={property:"level"}).assign(dimension=property)
    summary.append(summary_rows(analysis.assign(pool="all"),"pool"))
    for dim in dimensions:
        summary.append(summary_rows(analysis,dim))
    pd.concat(summary,ignore_index=True).to_csv(out/"s4_s5_stratified_summary.csv",index=False)
    engines=analysis.groupby([*strata,"engine"],as_index=False).agg(
        n_flights=("delta","size"),mean_delta=("delta","mean"),median_delta=("delta","median"),
        mae_S4=("a4","mean"),mae_S5=("a5","mean"),fraction_better=("delta",lambda s:(s<-1e-12).mean()))
    group=engines.groupby(strata)
    engines["macro_delta_all_engines"]=group.mean_delta.transform("mean")
    engines["engine_contribution_to_macro"]=engines.mean_delta/6
    engines["macro_delta_if_engine_omitted"]=(group.mean_delta.transform("sum")-engines.mean_delta)/5
    macro=engines.macro_delta_all_engines
    engines["signed_share_of_net_gain"]=np.where(abs(macro)>1e-12,engines.engine_contribution_to_macro/macro,np.nan)
    assert engines.n_flights.eq(65).all()
    engines.to_csv(out/"engine_influence_analysis.csv",index=False)
    return raw


def paired_sensor_record(rec,weights_a,weights_b,ids,w,x,r,h_diag,support,mode,model,method,budget,scale):
    wa,wb=w[weights_a],w[weights_b]
    ra,rb=r[weights_a],r[weights_b]
    da,db=h_diag[weights_a],h_diag[weights_b]
    qa,qb=support.iloc[weights_a],support.iloc[weights_b]
    info=dict(contrast_id=rec.contrast_id,comparison=mode,sensor_set=model,method=method,budget=budget,
              n_rows_a=len(weights_a),n_rows_b=len(weights_b))
    for j,key in enumerate(B.W):
        info[f"w_a_{key}"]=wa[:,j].mean(); info[f"w_b_{key}"]=wb[:,j].mean()
        info[f"delta_w_{key}"]=wb[:,j].mean()-wa[:,j].mean()
    for side,d,q in (("a",da,qa),("b",db,qb)):
        info[f"healthy_distance_ratio_{side}"]=np.mean(d[:,0]/d[:,1])
        info[f"poor_reference_fraction_{side}"]=np.mean((d[:,0]>d[:,1])|(d[:,2]>0))
        for name in ("local_joint_hull","joint_target_and_W_covered","global_joint_hull","adequate_W_coverage"):
            info[f"{name}_fraction_{side}"]=q[name].mean()
        info[f"mean_nearest_joint_target_distance_{side}"]=q.local_nearest_target_dist_train_sd.mean()
    records=[]
    for j,key in enumerate(SENSORS):
        xa,xb=x[weights_a,j].mean(),x[weights_b,j].mean()
        ea,eb=xa-ra[:,j].mean(),xb-rb[:,j].mean()
        drift=rb[:,j].mean()-ra[:,j].mean()
        records.append(dict(**info,sensor=key,sensor_used=(model!="full_noNc" or key!="Nc"),
                            raw_mean_a=xa,raw_mean_b=xb,raw_delta=xb-xa,expected_reference_mean_a=ea,
                            expected_reference_mean_b=eb,expected_reference_delta=eb-ea,
                            mean_residual_a=ra[:,j].mean(),mean_residual_b=rb[:,j].mean(),
                            residual_delta=drift,residual_delta_in_training_sd=drift/scale[j],
                            aligns_with_negative_pycycle_Nc_flow_slope=(drift*rec.contrast_delta_b_minus_a<0) if key=="Nc" else np.nan))
    return info,records


def contrasts(out,ids,w,x,y,support,flight_results):
    pairs,matched=difficult(ids)
    residual,h_diag,archive=held_data()
    scale={e:cache(e,"reference")["train_r"].std(axis=0) for e in ENGINES}
    stage=flight_results.query("sensor_set in ['full14','full_noNc'] and disturbance=='clean'").set_index(
        ["sensor_set","method","budget","engine","cycle"])
    selections=pd.read_csv(TRANSFER/"flight_point_selections.csv").query(
        "sensor_set in ['full14','full_noNc'] and method in ['S4','S5']").set_index(
            ["sensor_set","method","budget","engine","cycle"])
    row_lookup=pd.Series(np.arange(len(ids)),index=ids.h5_row)
    control=pd.read_csv(out/"shared_fold_control_matched_rows.csv")
    names=["h5_row_a","h5_row_b","contrast_id","held_fold_side"]
    verify=control.merge(matched[names+["W_distance"]],on=names,suffixes=("","_archive"),validate="many_to_one")
    assert len(verify)==len(control) and np.allclose(verify.W_distance,verify.W_distance_archive,atol=1e-15,rtol=0.)
    h_sensors=[]; match_records=[]; side_records=[]
    for rec in pairs.itertuples():
        pair=int(rec.contrast_id); e1,e2=rec.engine_a,rec.engine_b
        key_a,key_b=(e1,rec.cycle_a),(e2,rec.cycle_b)
        real=np.array([rec.anchor_delta_b_minus_a,rec.contrast_delta_b_minus_a])
        local=matched.loc[matched.contrast_id.eq(pair)]
        sides=[local.loc[local.held_fold_side.eq(d)] for d in ("a","b")]
        norm=(scale[e1]+scale[e2])/2
        pair_meta=dict(contrast_id=pair,engine_a=e1,cycle_a=rec.cycle_a,engine_b=e2,cycle_b=rec.cycle_b,
                       relative_cycle_a=rec.life_fraction_a,relative_cycle_b=rec.life_fraction_b,
                       relative_cycle_difference=rec.life_fraction_b-rec.life_fraction_a,
                       true_a_eff=rec.anchor_a,true_b_eff=rec.anchor_b,true_a_flow=rec.contrast_a,true_b_flow=rec.contrast_b,
                       true_eff_delta=real[0],true_flow_delta=real[1],
                       W_phase_support=rec.W_phase_support,w_pairs_fold_a=len(sides[0]),w_pairs_fold_b=len(sides[1]),
                       w_distance_fold_a=sides[0].W_distance.mean(),w_distance_fold_b=sides[1].W_distance.mean())
        # Duplicate matched rows are intentionally retained. Give the two original match directions equal weight.
        def register(mode,model,method,budget,pa,pb,split_info=None,reference_control="outer_by_engine"):
            delta=pb-pa
            detail=dict(**pair_meta,comparison=mode,sensor_set=model,method=method,budget=budget,
                        reference_control=reference_control,pred_eff_a=pa[0],pred_flow_a=pa[1],
                        pred_eff_b=pb[0],pred_flow_b=pb[1],pred_eff_delta=delta[0],pred_flow_delta=delta[1],
                        flow_direction_correct=bool(delta[1]*real[1]>0),
                        flow_contrast_error=delta[1]-real[1],cross_target_eff_error=delta[0]-real[0])
            if split_info:
                for k,v in split_info.items():
                    if k not in detail:
                        detail[k]=v
            match_records.append(detail)
        for model,pr in archive.items():
            local_records=[]; pa=[]; pb=[]
            for tag,group in zip(("a","b"),sides):
                a=group.idx_a.to_numpy(); b=group.idx_b.to_numpy()
                pa.append(pr[a].mean(axis=0)); pb.append(pr[b].mean(axis=0))
                np.testing.assert_allclose((y[b]-y[a]).mean(axis=0),real,atol=1e-13,rtol=0.)
                info,sensors=paired_sensor_record(rec,a,b,ids,w,x,residual,h_diag,support,
                                                 "historical_W_rows",model,"R",64,norm)
                local_records.append(info)
                h_sensors.extend(dict(s,matching_direction=tag) for s in sensors)
                for k,t in enumerate(Y_NAMES):
                    side_records.append(dict(contrast_id=pair,matching_direction=tag,sensor_set=model,
                                             target=t,pred_delta=pb[-1][k]-pa[-1][k],n_pairs=len(a)))
            info={k:np.mean([row[k] for row in local_records]) for k in local_records[0]
                  if k not in ("contrast_id","comparison","sensor_set","method","budget")}
            register("historical_W_rows",model,"R",64,np.mean(pa,axis=0),np.mean(pb,axis=0),info)
            for method,budget in product(("S4","S5"),(4,8,16)):
                arow=stage.loc[model,method,budget,*key_a]; brow=stage.loc[model,method,budget,*key_b]
                use_a=selections.loc[model,method,budget,*key_a].selected_h5_rows
                use_b=selections.loc[model,method,budget,*key_b].selected_h5_rows
                a=row_lookup.loc[[int(x) for x in use_a.split()]].to_numpy()
                b=row_lookup.loc[[int(x) for x in use_b.split()]].to_numpy()
                np.testing.assert_allclose(pr[a].mean(axis=0),arow[["pred_eff","pred_flow"]].to_numpy(dtype=float),atol=1e-12,rtol=0.)
                np.testing.assert_allclose(pr[b].mean(axis=0),brow[["pred_eff","pred_flow"]].to_numpy(dtype=float),atol=1e-12,rtol=0.)
                info,sensors=paired_sensor_record(rec,a,b,ids,w,x,residual,h_diag,support,
                                                 "selected_flight_means",model,method,budget,norm)
                h_sensors.extend(dict(s,matching_direction="none") for s in sensors)
                register("selected_flight_means",model,method,budget,pr[a].mean(axis=0),pr[b].mean(axis=0),info)
        for (mod,ref),g in control.loc[control.contrast_id.eq(pair)].groupby(["control_model","reference_control"]):
            left=g.groupby("held_fold_side")[["pred_a_eff","pred_a_flow"]].mean().mean(axis=0).to_numpy()
            right=g.groupby("held_fold_side")[["pred_b_eff","pred_b_flow"]].mean().mean(axis=0).to_numpy()
            register("same_model_W_control",mod,"R",64,left,right,
                     {"control_train_engines":g.train_engines.iat[0]},reference_control=ref)
    summary=pd.DataFrame(match_records)
    baseline=summary.query("comparison=='historical_W_rows'").groupby("sensor_set").flow_direction_correct.sum()
    assert baseline.to_dict()=={"full14":0,"full_noNc":14}
    replay=summary.query("comparison=='historical_W_rows' and sensor_set=='full14'").set_index("contrast_id")
    for t,old in [("eff","anchor"),("flow","contrast")]:
        expected=pairs.set_index("contrast_id")[[f"R_{old}_delta_W_fold_a",f"R_{old}_delta_W_fold_b"]].mean(axis=1)
        np.testing.assert_allclose(replay.loc[expected.index,f"pred_{t}_delta"],expected,atol=1e-12,rtol=0.)
    summary.to_csv(out/"difficult_flow_contrasts.csv",index=False)
    pd.DataFrame(h_sensors).to_csv(out/"sensor_residual_contrast_analysis.csv",index=False)
    pd.DataFrame(side_records).to_csv(out/"historical_contrast_by_matching_direction.csv",index=False)
    matched.drop(columns=["idx_a","idx_b"]).to_csv(out/"archived_26_exact_matched_links.csv",index=False)


def pearson(a,b):
    if np.isclose(np.std(a),0,atol=1e-15) or np.isclose(np.std(b),0,atol=1e-15):
        return np.nan
    return np.corrcoef(a,b)[0,1]


def offsets(out,ids,w,x):
    engine=ids.engine.to_numpy(); cycles=ids.cycle.to_numpy()
    historical,_,_=held_data()
    cases=[]; flow=[]
    for e in ENGINES:
        train=np.flatnonzero(engine!=e); held=np.flatnonzero(engine==e)
        flight_cycles=np.unique(cycles[held])
        late_threshold=flight_cycles[-1]-.15*(flight_cycles[-1]-flight_cycles[0])
        early=cycles[held]<=5
        lategroup=cycles[held]>=late_threshold
        for window in (5,10,15):
            train_early=train[cycles[train]<=window]
            pool_eng=[int(i) for i in ENGINES if i!=e]
            groups=[("pooled",0,train_early)]
            for other in pool_eng:
                groups.append(("each_only",other,train_early[engine[train_early]==other]))
                groups.append(("omit_one",other,train_early[engine[train_early]!=other]))
            for ref,source,ix in groups:
                sc,reg=healthy.fit_reference(w,x,ix)
                pv=reg.predict(sc.transform(w[held]))
                resid=x[held]-pv
                k_dist=reg.kneighbors(sc.transform(w[held]))[0][:,-1]
                conditions=[("fixed_cycle_1to5",early),("fixed_cycle_1to10",cycles[held]<=10)]
                if ref=="pooled":
                    conditions.append(("last_15pct_cycle_span",lategroup))
                    old=pd.read_csv(ROBUST/f"R_65_w{window}_k15_e{e}.csv.gz",float_precision="round_trip")
                    old=old.loc[old.eval65].set_index("h5_row").loc[ids.h5_row.iloc[held]]
                    late_flow=(old[f"R_{B.TARGETS[1]}"]-old[f"actual_{B.TARGETS[1]}"]).to_numpy()
                    if window==10:
                        np.testing.assert_allclose(resid,historical[held],atol=1e-10,rtol=0.)
                    for field,field_i in zip(B.W,range(4)):
                        edges=np.quantile(w[train_early,field_i],[.25,.5,.75])
                        which=np.searchsorted(edges,w[held,field_i],side="right")
                        conditions.extend((f"early_{field}_q{j+1}",early&(which==j)) for j in range(4))
                    flow.append(dict(engine=e,window=window,early_rows=int(early.sum()),late_rows=int(lategroup.sum()),
                                     early_Nc_mean=np.mean(resid[early,NC]),early_Nc_median=np.median(resid[early,NC]),
                                     late_flow_bias=np.mean(late_flow[lategroup]),
                                     late_flow_mae=np.mean(np.abs(late_flow[lategroup])),
                                     late_flights=len(np.unique(cycles[held][lategroup]))))
                for profile,keep in conditions:
                    if not keep.any():
                        continue
                    for j,sensor in enumerate(SENSORS):
                        signal=resid[keep,j]; d=k_dist[keep]
                        cases.append(dict(engine=e,window=window,reference_variant=ref,changed_reference_engine=source,
                                          profile=profile,sensor=sensor,n_rows=len(signal),
                                          n_flights=len(np.unique(cycles[held][keep])),n_reference_rows=len(ix),
                                          mean_residual=signal.mean(),median_residual=np.median(signal),
                                          std_residual=np.std(signal),mae_from_zero=np.mean(abs(signal)),
                                          median_k_distance=np.median(d)))
    data=pd.DataFrame(cases)
    base=data.query("reference_variant=='pooled'")[["engine","window","profile","sensor","mean_residual","median_residual"]]
    linked=data.merge(base,on=["engine","window","profile","sensor"],validate="many_to_one",suffixes=("","_pooled"))
    linked["mean_shift_vs_pooled"]=linked.mean_residual-linked.mean_residual_pooled
    linked["median_shift_vs_pooled"]=linked.median_residual-linked.median_residual_pooled
    linked.to_csv(out/"healthy_reference_offset_analysis.csv",index=False)
    late=pd.DataFrame(flow)
    late.to_csv(out/"early_Nc_and_late_flow_bias.csv",index=False)
    links=[]
    for window,part in late.groupby("window"):
        for removed in [0,*ENGINES]:
            kept=part.loc[part.engine.ne(removed)]
            a=kept.early_Nc_mean.to_numpy(); b=kept.late_flow_bias.to_numpy()
            links.append(dict(window=window,diagnostic_engine_omitted=removed,n_engines=len(kept),
                              pearson=pearson(a,b),spearman=pearson(rankdata(a),rankdata(b))))
    pd.DataFrame(links).to_csv(out/"early_late_offset_correlations.csv",index=False)


def main(out):
    ids,w,x,y=load_pool()
    support=pd.read_csv(out/"local_target_support.csv").set_index("h5_row").loc[ids.h5_row].reset_index()
    raw=compare_selectors(out,ids,y,support)
    contrasts(out,ids,w,x,y,support,raw)
    offsets(out,ids,w,x)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    main(cli.parse_args().out)
