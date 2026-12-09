"""Fair point selection, matched flight contrasts and robustness for the DS05 transfer."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.preprocessing import StandardScaler

from train_transfer import CONFIG, B, HERE, ROOT, sensor_indices

FLIGHT=["engine","cycle"]
TARGETS=("eff","flow")
METHODS=("S1","S2","S3","S4","S5","S5e")
RUN=["sensor_set","disturbance","noise_seed","method","selection_seed","budget"]


def progressive_diversity(distance, start, reliability):
    chosen=[start]
    far=distance[start].copy()
    while len(chosen)<16:
        score=far*reliability
        score[chosen]=-np.inf
        index=int(np.argmax(score))
        chosen.append(index)
        far=np.minimum(far,distance[index])
    return np.array(chosen)


def information_order(fim, support, medoid, dist, count):
    selected=[]
    total=np.zeros((2,2))
    possible=support.copy()
    for _ in range(count):
        value=np.linalg.eigvalsh(total[None,:,:]+fim)[:,0]
        if not selected:
            tie=-dist[medoid]
        else:
            tie=dist[selected].min(axis=0)
        # Operating-state spread breaks near-equal information scores only.
        ranking=np.lexsort((np.arange(len(fim)), -tie, -np.round(value,12)))
        first=int(ranking[np.flatnonzero(possible[ranking])[0]])
        possible[first]=False
        selected.append(first)
        total+=fim[first]
    return np.array(selected)


def choose_flight(ws,distance_h,threshold,outside,fim,proxy,engine,cycle):
    distances=np.linalg.norm(ws[:,None,:]-ws[None,:,:],axis=-1)
    medoid=int(np.argmin(distances.mean(axis=1)))
    similar=np.argsort(distances[medoid],kind="stable")
    diverse=progressive_diversity(distances,medoid,np.ones(len(ws)))
    # Prioritize the historical healthy condition before distance.
    healthy_bad=(distance_h>threshold)|outside
    healthy=np.lexsort((np.arange(len(ws)),distance_h/threshold,healthy_bad.astype(int)))
    exploratory=progressive_diversity(distances,int(np.argmax(proxy)),proxy/np.median(proxy))
    supported=np.trace(fim,axis1=1,axis2=2)>0
    n_support=int(supported.sum())
    selected_information=information_order(fim,supported,medoid,distances,min(16,n_support))
    for k in CONFIG["budgets"]:
        if k==64:
            yield ("S64",0,np.arange(64),"all",n_support,healthy_bad)
            continue
        for seed in CONFIG["selection_seeds"]:
            # The same random permutation is shared among sensor sets and nested budgets.
            rng=np.random.default_rng(np.random.SeedSequence([seed,engine,cycle]))
            yield ("S0",seed,rng.permutation(64)[:k],"random",n_support,healthy_bad)
        for method,rows,origin in (
            ("S1",((2*np.arange(k)+1)*64)//(2*k),"time"),
            ("S2",similar[:k],"similar"),
            ("S3",diverse[:k],"diverse"),
            ("S4",healthy[:k],"healthy_coverage"),
            ("S5",selected_information[:k] if n_support>=k else exploratory[:k],
             "qualified_information" if n_support>=k else "proxy_fallback"),
            ("S5e",exploratory[:k],"proxy"),
        ):
            yield method,0,rows,origin,n_support,healthy_bad


def selection_bank(out, w, ids, y):
    selections=[]; rows=[]
    observations=[]
    oof=[]
    for engine in B.ENGINES:
        with np.load(out/f"fold_{engine}_reference.npz",allow_pickle=False) as ref, np.load(
            out/f"fold_{engine}_information.npz",allow_pickle=False
        ) as scores, np.load(out/f"fold_{engine}_predictions.npz",allow_pickle=False) as result:
            held=ref["held"]; train=ref["train"]
            assert np.array_equal(held,result["held"])
            w_scaled=StandardScaler().fit(w[train]).transform(w[held])
            oof.append((held,result["predictions"]))
            held_table=ids.iloc[held].reset_index(drop=True)
            out_support=ref["healthy_outside"]; distance=ref["healthy_distance"]; threshold=ref["healthy_threshold"]
            held_sensor=ref["held_r"]
            for (_,cy), ii in held_table.groupby(FLIGHT,sort=True).indices.items():
                pos=held[ii]
                f_index=len(observations)
                observations.append(dict(engine=engine,cycle=cy,flight_index=f_index,actual_eff=y[pos[0],0],
                                         actual_flow=y[pos[0],1],healthy_bad_candidates=int(
                                             ((distance[ii]>threshold[ii])|out_support[ii]).sum())))
                rows.append(dict(engine=engine,cycle=cy,flight_index=f_index,**{
                    nm:arr for nm,arr in zip((*B.W,*B.SENSORS),np.column_stack((w[pos],held_sensor[ii])).mean(axis=0))}))
                for name in sensor_indices():
                    fim=scores[f"fim_{name}"][ii]; proxy=scores[f"proxy_{name}"][ii]
                    seen=set()
                    for method,seed,indices,origin,n_support,healthy_bad in choose_flight(
                        w_scaled[ii],distance[ii],threshold[ii],out_support[ii],fim,proxy,engine,int(cy)
                    ):
                        sample=np.sort(pos[indices])
                        assert len(np.unique(sample))==len(sample)
                        key=(method,seed,len(sample))
                        assert key not in seen; seen.add(key)
                        pair_dist=np.linalg.norm(w_scaled[ii][indices,None,:]-w_scaled[ii][None,indices,:],axis=-1)
                        average_distance=float(pair_dist.sum()/(len(sample)*(len(sample)-1)))
                        selections.append(dict(sensor_set=name,flight_index=f_index,engine=engine,cycle=cy,
                                               method=method,selection_seed=seed,budget=len(sample),mode=origin,
                                               n_information_candidates=n_support,
                                               n_healthy_bad_candidates=int(healthy_bad.sum()),
                                               n_selected_healthy_bad=int(healthy_bad[indices].sum()),
                                               mean_W_pair_distance=average_distance,
                                               indices=sample,selected_h5_rows=" ".join(map(str,ids.h5_row.to_numpy()[sample]))))
    bank=pd.DataFrame(selections)
    flights=pd.DataFrame(observations)
    nc_table=pd.DataFrame(rows)
    assert len(flights)==390
    bank.drop(columns="indices").to_csv(out/"flight_point_selections.csv",index=False)
    flights.to_csv(out/"evaluation_flights.csv",index=False)
    nc_table.to_csv(out/"operating_and_residual_flight_means.csv",index=False)
    scenario=pd.read_csv(out/"prediction_scenarios.csv")
    pred=np.full((len(scenario),len(ids),2),np.nan)
    for indices,x in oof:
        pred[:,indices,:]=x
    assert np.isfinite(pred).all()
    return flights,nc_table,bank,scenario,pred


def flight_predictions(out, flights, bank, scenario, predictions):
    results=[]
    for params,sub in bank.groupby(["sensor_set","method","selection_seed","budget"],sort=False):
        name,method,seed,budget=params
        sub=sub.sort_values("flight_index")
        idx=np.stack(sub.indices)
        assert np.array_equal(sub.flight_index,flights.flight_index)
        common=flights.copy()
        common["method"]=method
        common["selection_seed"]=seed
        common["budget"]=budget
        common["mode"]=sub["mode"].to_numpy()
        common["insufficient_healthy_coverage"]=sub.n_healthy_bad_candidates.to_numpy()>32
        common["insufficient_information_coverage"]=sub.n_information_candidates.to_numpy()<budget
        common["n_selected_healthy_bad"]=sub.n_selected_healthy_bad.to_numpy()
        for row in scenario.loc[scenario.sensor_set.eq(name)].itertuples():
            yhat=predictions[row.scenario_id][idx].mean(axis=1)
            use=common.assign(sensor_set=name,disturbance=row.disturbance,noise_seed=row.noise_seed,
                              scenario_id=row.scenario_id,
                              pred_eff=yhat[:,0],pred_flow=yhat[:,1])
            for i,t in enumerate(TARGETS):
                use[f"err_{t}"]=yhat[:,i]-use[f"actual_{t}"]
            results.append(use)
    whole=pd.concat(results,ignore_index=True)
    whole.to_csv(out/"metrics_by_flight.csv",index=False,float_format="%.11g")
    return whole


def metrics_rows(flights,out):
    specs={"all":flights,"strong_flow":flights.loc[flights.actual_flow.le(CONFIG["strong_flow_limit"])]}
    all_metrics=[]
    for label,rows in specs.items():
        errors=rows.copy()
        for t in TARGETS:
            errors[f"abs_{t}"]=errors[f"err_{t}"].abs()
            errors[f"square_{t}"]=errors[f"err_{t}"]**2
        g=errors.groupby([*RUN,"engine"],sort=True)
        agg=g.agg(n_flights=("flight_index","size"),
                  n_healthy_poor=("insufficient_healthy_coverage","sum"),
                  n_information_poor=("insufficient_information_coverage","sum"))
        for t in TARGETS:
            agg[f"MAE_{t}"]=g[f"abs_{t}"].mean()
            agg[f"RMSE_{t}"]=np.sqrt(g[f"square_{t}"].mean())
            agg[f"bias_{t}"]=g[f"err_{t}"].mean()
        all_metrics.append(agg.reset_index().assign(subset=label))
    metrics=pd.concat(all_metrics,ignore_index=True)
    metrics.to_csv(out/"metrics_by_engine.csv",index=False)
    cols=[f"{stat}_{t}" for stat in ("MAE","RMSE","bias") for t in TARGETS]
    # Replications are descriptive, averaged inside each engine before its macro summary.
    primary=metrics.groupby(["sensor_set","disturbance","method","budget","subset","engine"],as_index=False)[cols].mean()
    scopes={"all":primary,"1–4":primary.loc[primary.engine.le(4)],"5–6":primary.loc[primary.engine.ge(5)]}
    summary=[]
    for scope,frame in scopes.items():
        scope_table=frame.groupby(["sensor_set","disturbance","method","budget","subset"],as_index=False).agg(
            **{metric:(metric,"mean") for metric in cols},n_engines=("engine","size"))
        summary.append(scope_table.assign(engine_group=scope))
    result=pd.concat(summary,ignore_index=True)
    baseline=result.loc[result.method.eq("S0")].drop(columns="method")
    comparisons=result.merge(baseline,how="left",on=["sensor_set","disturbance","budget","subset","engine_group"],
                             suffixes=("","_S0"))
    for t in TARGETS:
        comparisons[f"MAE_delta_vs_S0_{t}"]=comparisons[f"MAE_{t}"]-comparisons[f"MAE_{t}_S0"]
    comparisons.to_csv(out/"measurement_budget_comparison.csv",index=False)
    clean=result.query("disturbance=='clean' and method=='S64'").copy()
    full=clean.query("sensor_set=='full14'").drop(columns="sensor_set")
    ablation=clean.merge(full,on=["engine_group","subset","disturbance","method","budget"],suffixes=("","_full14"))
    for t in TARGETS:
        ablation[f"MAE_delta_vs_full14_{t}"]=ablation[f"MAE_{t}"]-ablation[f"MAE_{t}_full14"]
    ablation.to_csv(out/"sensor_ablation.csv",index=False)
    disruption=result.loc[result.sensor_set.isin(["full14","full_noNc","analog7","analog_noNc"])].copy()
    orig=result.query("sensor_set=='full14' and disturbance=='clean'").drop(columns=["sensor_set","disturbance"])
    disruption=disruption.merge(orig,on=["method","budget","subset","engine_group"],suffixes=("","_clean_full"))
    for t in TARGETS:
        disruption[f"MAE_delta_vs_clean_full_{t}"]=disruption[f"MAE_{t}"]-disruption[f"MAE_{t}_clean_full"]
    disruption.to_csv(out/"robustness_comparison.csv",index=False)
    coverage=flights.loc[flights.disturbance.eq("clean")&flights.method.isin(["S5","S64"])]
    coverage.groupby(["sensor_set","method","budget","engine"],as_index=False).agg(
        flights=("flight_index","size"),
        proportion_healthy_poor=("insufficient_healthy_coverage","mean"),
        proportion_information_poor=("insufficient_information_coverage","mean"),
        proportion_info_used=("mode",lambda x:x.eq("qualified_information").mean())
    ).to_csv(out/"flight_coverage_summary.csv",index=False)


def pearson(a,b):
    if np.std(a)==0 or np.std(b)==0:
        return np.nan
    return np.corrcoef(a,b)[0,1]


def nc_association(out,nc,flights):
    data=nc.merge(flights,on=[*FLIGHT,"flight_index"])
    fields=[]
    for scope,f in [("all",data),*[(str(e),part) for e,part in data.groupby("engine")]]:
        raw=f.Nc.to_numpy()
        w=StandardScaler().fit_transform(f[list(B.W)])
        nuisance=np.column_stack([np.ones(len(w)),w,pd.get_dummies(f.engine).to_numpy()])
        for variable in (*B.W,"actual_eff","actual_flow"):
            peer="actual_flow" if variable=="actual_eff" else "actual_eff"
            y=f[variable].to_numpy()
            if variable in B.W:
                partial=np.nan
            else:
                x=np.column_stack((nuisance,f[peer]))
                adjust=np.column_stack((raw,y))
                adjusted=adjust-x@np.linalg.lstsq(x,adjust,rcond=None)[0]
                partial=pearson(adjusted[:,0],adjusted[:,1])
            fields.append(dict(scope=scope,n_flights=len(f),variable=variable,
                               pearson=pearson(raw,y),spearman=pearson(rankdata(raw),rankdata(y)),
                               partial_W_engine_and_other_health=partial,
                               target_correlation=pearson(f.actual_eff,f.actual_flow),
                               note="descriptive; not used for selection"))
    pd.DataFrame(fields).to_csv(out/"nc_association_by_flight.csv",index=False)


def contrast_tables(out, contrast_source, ids, flights, evaluations, scenario, pred):
    source=pd.read_csv(contrast_source/"target_overlap_matched.csv")
    pairs=source.loc[source.W_support].reset_index(drop=True).copy()
    assert pairs.contrast.value_counts().to_dict()=={"flow":689,"eff":355}
    matched=pd.read_csv(contrast_source/"target_overlap_matched_rows.csv")
    link={int(row):i for i,row in enumerate(ids.h5_row)}
    row_a=np.array([link[x] for x in matched.h5_row_a]); row_b=np.array([link[x] for x in matched.h5_row_b])
    target_index=pairs.contrast.map({"eff":0,"flow":1}).to_numpy()
    idx=dict(zip(pairs.contrast_id,np.arange(len(pairs))))
    match_pair=matched.contrast_id.map(idx).to_numpy()
    side=matched.held_fold_side.map({"a":0,"b":1}).to_numpy()
    bucket=2*match_pair+side
    weights=np.bincount(bucket,minlength=2*len(pairs))
    assert np.all(weights>=8)
    key={(row.engine,row.cycle):row.flight_index for row in flights.itertuples()}
    a=np.array([key[e,c] for e,c in zip(pairs.engine_a,pairs.cycle_a)])
    b=np.array([key[e,c] for e,c in zip(pairs.engine_b,pairs.cycle_b)])
    truth=pairs.contrast_delta_b_minus_a.to_numpy()
    anchor=pairs.anchor_delta_b_minus_a.to_numpy()
    ea,eb=(pairs[f"engine_{which}"].to_numpy() for which in ("a","b"))
    scopes={"all":np.ones(len(pairs),bool),"within_1–4":(ea<=4)&(eb<=4),
            "within_5–6":(ea>=5)&(eb>=5),"between_groups":(ea<=4)!=(eb<=4)}
    for e in B.ENGINES:
        scopes[f"engine_{e}"]=(ea==e)|(eb==e)
    # Full replay keeps both archived directions and their original matched rows.
    def matched_values(values):
        difference=values[row_b]-values[row_a]
        aggregated=np.column_stack([np.bincount(bucket,weights=difference[:,j],minlength=len(weights))
                                    /weights for j in range(len(TARGETS))])
        return aggregated.reshape(-1,2,2).mean(axis=1)

    support=[]
    for scope,mask in scopes.items():
        for j,t in enumerate(TARGETS):
            use=mask&(target_index==j)
            n_flights=len(np.unique(np.r_[a[use],b[use]]))
            n_engines=len(np.unique(np.r_[ea[use],eb[use]]))
            support.append((scope,t,use,n_flights,n_engines))
    records=[]
    def report(delta,meta):
        for scope,t,use,nf,ne in support:
            if not use.any():
                records.append(dict(**meta,scope=scope,target=t,n_pairs=0,n_distinct_flights=0,n_engines=0))
                continue
            j=TARGETS.index(t); d=delta[use,j]; true=truth[use]; aa=delta[use,1-j]
            records.append(dict(**meta,scope=scope,target=t,n_pairs=len(d),n_distinct_flights=nf,n_engines=ne,
                                n_correct_direction=int(np.sum(d*true>0)),correct_direction_fraction=np.mean(d*true>0),
                                contrast_mae=np.mean(abs(d-true)),signed_recovery_ratio_median=np.median(d/true),
                                cross_target_mae=np.mean(abs(aa-anchor[use]))))
    paircolumns=["contrast_id","anchor","contrast","engine_a","cycle_a","engine_b","cycle_b","W_phase_support",
                 "contrast_delta_b_minus_a","anchor_delta_b_minus_a","R_direction_correct_W"]
    pairs[paircolumns].to_csv(out/"archived_contrast_ids.csv",index=False)
    for r in scenario.itertuples():
        pred_diff=matched_values(pred[r.scenario_id])
        if r.sensor_set=="full14" and r.disturbance=="clean":
            expected=pairs.R_direction_correct_W.eq(True).to_numpy()
            correct=(pred_diff[np.arange(len(pairs)),target_index]*truth)>0
            np.testing.assert_array_equal(correct,expected)
            assert np.sum((ea<=4)&(eb<=4)&(target_index==1))==26
        report(pred_diff,dict(sensor_set=r.sensor_set,disturbance=r.disturbance,noise_seed=r.noise_seed,
                              method="S64",selection_seed=0,budget=64,comparison="historical_W_row_replay"))
    for details,block in evaluations.groupby(RUN,sort=False):
        block=block.sort_values("flight_index")
        predicted=block[["pred_eff","pred_flow"]].to_numpy()
        report(predicted[b]-predicted[a],dict(**dict(zip(RUN,details)),comparison="fixed_pair_flight_means"))
    pd.DataFrame(records).to_csv(out/"cross_target_comparison.csv",index=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--contrast-source",type=Path,default=ROOT/"b2_identifiability")
    args=parser.parse_args()
    ids=pd.read_csv(args.out/"candidate_rows.csv")
    with np.load(args.out/"candidate_arrays.npz",allow_pickle=False) as data:
        w,y=(data[k] for k in ("w","y"))
    flights,nc,bank,scenarios,pred=selection_bank(args.out,w,ids,y)
    evaluated=flight_predictions(args.out,flights,bank,scenarios,pred)
    metrics_rows(evaluated,args.out)
    nc_association(args.out,nc,flights)
    contrast_tables(args.out,args.contrast_source,ids,flights,evaluated,scenarios,pred)


if __name__=="__main__":
    main()
