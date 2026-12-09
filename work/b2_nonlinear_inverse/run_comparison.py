"""Audit the forward interpolants and compare inverse estimators on matched observations."""

import argparse
from itertools import product
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import pandas as pd

from scenarios import (CONFIG, CASES, GROUPS, HERE, HI, LEVELS, LO, Observations,
                       PHASE1, PHASE2, POINTS, SENSORS, TAGS, whiten)
from surrogates import Cell, METHODS, cells_from_nodes, inverse, predict
sys.path.insert(0,str(PHASE2))
from study_noise import fit_box, read_archive


def factor_key(row):
    return float(row.factor_eff),float(row.factor_flow)


def input_rows(out, points):
    training=pd.concat([pd.read_csv(out/f"surrogate_training_{point}.csv") for point in points],
                       ignore_index=True)
    valid=pd.concat([pd.read_csv(out/f"surrogate_validation_{point}.csv") for point in points],
                    ignore_index=True)
    if len(training)!=25*len(points) or len(valid)!=len(CONFIG["held_out_factors"])*len(points):
        raise ValueError("Forward batches have not reached their fixed budget.")
    assert not training.duplicated(["point","factor_eff","factor_flow"]).any()
    assert not valid.duplicated(["point","case"]).any()
    overlap=training.merge(valid,on=["point","factor_eff","factor_flow"])
    assert overlap.empty
    return training,valid


def arrays(frame, nominal, key):
    return {(r.point,key(r)): (np.array([getattr(r,s) for s in SENSORS])-nominal[r.point])/nominal[r.point]
            for r in frame.itertuples() if r.valid}


def whiten_cells(cells, experiment, chol):
    return [Cell(c.index,c.origin,whiten(chol,c.values[:,experiment.indices].T).T) for c in cells]


def settings_for(group):
    if group in POINTS:
        return [("all", noise) for noise in LEVELS]
    return list(product(("all","no_Nc"), (*LEVELS,"offset")))


def validation(archive, training, holdout, out):
    responses=arrays(holdout,archive.nominal,lambda row:row.case)
    nodes=arrays(training,archive.nominal,factor_key)
    base_lookup={r.point:r for r in training.itertuples() if factor_key(r)==(1.,1.)}
    knot_cols=[c for c in holdout.columns if c.endswith("_cell") and pd.notna(holdout[c]).any()]
    sim_by_case={(r.point,r.case):r for r in holdout.itertuples() if r.valid}
    cells={name:list(cells_from_nodes(points,nodes)) for name,points in GROUPS.items()}
    for group, items in cells.items():
        valid_grid_nodes=sum(all((point,key) in nodes for point in GROUPS[group])
                             for key in set(factor_key(r) for r in training.itertuples()))
        print(f"{group}: {len(items)} valid cells, {valid_grid_nodes} shared grid nodes",flush=True)
    details=[]; signals=[]; acceptance=[]
    for group, names in GROUPS.items():
        nominal=np.concatenate([archive.nominal[p] for p in names])
        for method,(sensor_mode,noise) in product(METHODS,settings_for(group)):
            trial=Observations(group,"nominal",sensor_mode,noise)
            keep=trial.indices
            covariance=trial.covariance()[np.ix_(keep,keep)]
            chol=np.linalg.cholesky(covariance)
            cw=whiten_cells(cells[group],trial,chol)
            selected_sensors=np.tile(SENSORS,len(names))[keep]
            selected_points=np.repeat(names,len(SENSORS))[keep]
            selected_slots=np.repeat(np.arange(len(names)),len(SENSORS))[keep]
            controls=[]
            for case,factors in CONFIG["held_out_factors"].items():
                predicted,cell_index=predict(cells[group],np.array(factors),method)
                row=dict(group=group,method=method,sensors=sensor_mode,noise=noise,case=case,
                         true_eff=factors[0],true_flow=factors[1], n_channels=len(keep))
                if not all((point,case) in responses for point in names):
                    controls.append(dict(**row,status="invalid_pycycle_truth"))
                    continue
                if predicted is None:
                    controls.append(dict(**row,status="outside_valid_cells"))
                    continue
                truth=np.concatenate([responses[point,case] for point in names])
                good_cell=cells[group][next(i for i,c in enumerate(cells[group]) if c.index==cell_index)]
                grid_pairs=[(good_cell.origin+delta).round(8) for delta in ((0,0),(.01,0),(0,.01),(.01,.01))]
                different_knot=0
                for point in dict.fromkeys(names):
                    corners=training[training.point.eq(point)].set_index(["factor_eff","factor_flow"])
                    record=sim_by_case[point,case]
                    baseline=base_lookup[point]
                    for column in knot_cols:
                        # Some coordinates can round to a neighboring segment exactly at a knot.
                        neighborhood={corners.loc[tuple(f),column] for f in grid_pairs}
                        different_knot += (len(neighborhood)>1 or getattr(record,column)!=getattr(baseline,column))
                error=(predicted-truth)[keep]
                wr=whiten(chol,error)
                scale=np.sqrt(np.diag(covariance))
                estimated,obj,_=inverse(whiten(chol,truth[keep])[None,:],cw,method)
                delta=100*(estimated[0]-factors)
                controls.append(dict(**row,status="ok",knot_axis_flags=different_knot,
                                     valid_cell_eff=cell_index[0],valid_cell_flow=cell_index[1],
                                     whitened_l2=np.linalg.norm(wr),whitened_rmse=np.sqrt(np.mean(wr**2)),
                                     max_std_sensor_error=np.max(abs(error)/scale),
                                     inverse_eff_error_pp=delta[0],inverse_flow_error_pp=delta[1],
                                     inverse_max_abs_error_pp=np.max(abs(delta)),inverse_chi2=obj[0]))
                actual_native=(1+truth[keep])*nominal[keep]
                native_delta=error*nominal[keep]
                for i,(point,sensor,slot) in enumerate(zip(selected_points,selected_sensors,selected_slots)):
                    signals.append(dict(**row,observation_slot=slot,point=point,sensor=sensor,
                                        true_relative_change=truth[keep[i]],predicted_relative_change=predicted[keep[i]],
                                        absolute_sensor_error=abs(native_delta[i]),
                                        relative_sensor_error_pct=100*abs(native_delta[i])/abs(actual_native[i]),
                                        normalized_sensor_error_in_sd=abs(error[i])/scale[i],
                                        whitened_component=wr[i]))
            good=[r for r in controls if r["status"]=="ok"]
            median=np.median([r["whitened_rmse"] for r in good]) if good else np.nan
            rms=np.sqrt(np.mean([r["whitened_rmse"]**2 for r in good])) if good else np.nan
            peak=max((r["whitened_rmse"] for r in good),default=np.nan)
            channel_peak=max((r["max_std_sensor_error"] for r in good),default=np.nan)
            median_inv=np.median([r["inverse_max_abs_error_pp"] for r in good]) if good else np.nan
            peak_inv=max((r["inverse_max_abs_error_pp"] for r in good),default=np.nan)
            f=CONFIG["forward_gate"]
            b=CONFIG["inverse_gate"]
            # A mathematically exact 0.5 pp can serialize as 0.5000000000000004.
            roundoff=1e-12
            accepted=(len(good)>=CONFIG["minimum_valid_holdouts"] and
                      median<=f["median_whitened_rmse_max"]+roundoff and peak<=f["maximum_whitened_rmse_max"]+roundoff and
                      channel_peak<=f["maximum_standardized_channel_error_max"]+roundoff and
                      median_inv<=b["median_case_maximum_abs_error_pp"]+roundoff and
                      peak_inv<=b["maximum_abs_error_pp"]+roundoff)
            acceptance.append(dict(group=group,method=method,sensors=sensor_mode,noise=noise,accepted=accepted,
                                   n_cells=len(cells[group]),n_valid=len(good),n_planned=len(controls),
                                   median_whitened_rmse=median,max_whitened_rmse=peak,rms_whitened=rms,
                                   max_channel_standardized_error=channel_peak,
                                   median_inverse_abs_pp=median_inv,max_inverse_abs_pp=peak_inv))
            details.extend(controls)
    result=pd.DataFrame(acceptance)
    result["selected"]=False
    per_group={}
    for key, block in result.groupby(["group","sensors","noise"],sort=False):
        candidates=block.loc[block.accepted]
        # An unavailable qualified interpolant is retained only as an exploratory comparator.
        if candidates.empty:
            candidates=block
        best=candidates.sort_values(["rms_whitened","method"],na_position="last").index[0]
        if result.loc[best,"accepted"]:
            result.loc[best,"selected"]=True
        per_group[key]=result.loc[best,["method","accepted"]].tolist()
    result.to_csv(out/"surrogate_acceptance.csv",index=False)
    pd.DataFrame(details).to_csv(out/"surrogate_accuracy.csv",index=False)
    pd.DataFrame(signals).to_csv(out/"surrogate_sensor_errors.csv",index=False)
    return cells,responses,per_group


def linear_fit(y, matrix, lower, upper):
    delta,loss=fit_box(y,matrix,lower,upper)
    return 1+delta,loss


def jacobian(archive, exp, branch, chol):
    native=np.vstack([archive.jac[pt][branch] for pt in exp.points])
    return whiten(chol,native[exp.indices])


def inverse_methods(archive, exp, chol, yw):
    central=jacobian(archive,exp,"central",chol)
    minus=jacobian(archive,exp,"minus",chol)
    plus=jacobian(archive,exp,"plus",chol)
    low=np.full(2,LO-1.)
    high=np.zeros(2)
    for name,matrix,left,right in (("A",central,low,high),("B",minus,low,high),
                                   ("A_signed",central,low,-low),("A_free",central,None,None)):
        start=perf_counter()
        values,loss=linear_fit(yw,matrix,left,right)
        elapsed=perf_counter()-start
        yield name,values,loss,elapsed
    start=perf_counter()
    signed=np.full((len(yw),2),np.nan)
    signed_loss=np.full(len(yw),np.inf)
    for sign in product((-1,1),repeat=2):
        negative=np.array(sign)<0
        matrix=np.where(negative,minus,plus)
        values,loss=linear_fit(yw,matrix,np.where(negative,low,0),np.where(negative,0,-low))
        use=loss<signed_loss
        signed[use]=values[use]
        signed_loss[use]=loss[use]
    yield "B_signed",signed,signed_loss,perf_counter()-start


def metrics(values, truth, method):
    ok=np.isfinite(values).all(axis=1)
    estimate=values[ok]
    diff=100*(estimate-truth)
    bounds=((-np.inf,np.inf) if method=="A_free" else (LO,2-LO) if method.endswith("_signed") else (LO,HI))
    for k,target in enumerate(TAGS):
        err=diff[:,k]
        x=estimate[:,k]
        if not len(err):
            yield dict(target=target,n_planned=len(values),n_success=0,failure_fraction=1.)
            continue
        nonzero=truth[k]!=1
        cross=not nonzero and truth[1-k]!=1
        inside=(abs(x-bounds[0])>1e-6)&(abs(x-bounds[1])>1e-6)
        yield dict(target=target,truth_pp=100*(truth[k]-1),n_planned=len(values),n_success=len(err),
                   failure_fraction=1-len(err)/len(values),mae_pp=np.mean(abs(err)),
                   rmse_pp=np.sqrt(np.mean(err**2)),bias_pp=np.mean(err),
                   sd_error_pp=np.std(err,ddof=1) if len(err)>1 else np.nan,
                   q95_abs_pp=np.quantile(abs(err),.95),cross_target_mae_pp=np.mean(abs(err)) if cross else np.nan,
                   sign_error_fraction=np.mean((x-1)*(truth[k]-1)<-1e-6*abs(truth[k]-1)) if nonzero else np.nan,
                   boundary_fraction=1-np.mean(inside),active_estimated_zero_fraction=np.mean(abs(x-1)<=1e-6)
                   if nonzero else np.nan)


def paired(values, truth, method, base):
    new=values[method]
    old=values[base]
    paired_mask=np.isfinite(new).all(axis=1)&np.isfinite(old).all(axis=1)
    n=paired_mask.sum()
    for k,target in enumerate(TAGS):
        if not n:
            yield dict(target=target,method=method,baseline=base,n_pair=0)
            continue
        difference=100*(abs(new[paired_mask,k]-truth[k])-abs(old[paired_mask,k]-truth[k]))
        yield dict(target=target,method=method,baseline=base,n_pair=n,mean_delta_abs_pp=difference.mean(),
                   median_delta_abs_pp=np.median(difference),q05_delta_abs_pp=np.quantile(difference,.05),
                   q95_delta_abs_pp=np.quantile(difference,.95),fraction_better=np.mean(difference<-1e-8))


def make_direct_inputs(archive, out, points):
    requests=[]
    for point in points:
        path=out/f"surrogate_validation_{point}.csv"
        frame=pd.read_csv(path)
        responses=arrays(frame,archive.nominal,lambda row:row.case)
        for group,case,noise,ix in CONFIG["direct_single"]:
            if group!=point:
                continue
            if (point,case) not in responses and case!="nominal":
                requests.append(dict(point=point,case=case,noise=noise,draw=ix,planned_status="invalid_pycycle_truth"))
                continue
            exp=Observations(point,case,"all",noise)
            r=np.zeros(7) if case=="nominal" else responses[point,case]
            y,chol,seed=exp.simulate(r,ix+1)
            yw=whiten(chol,y.T).T
            fits={name:value for name,value,_,_ in inverse_methods(archive,exp,chol,yw)}
            requests.append(dict(point=point,case=case,noise=noise,draw=ix,seed=seed,
                                 planned_status="ok",**dict(zip((f"true_{t}" for t in TAGS),CASES[case])),
                                 **{f"obs_{s}":y[ix,i] for i,s in enumerate(SENSORS)},
                                 **{f"{name}_{t}_factor":f[ix,i] for name,f in fits.items() for i,t in enumerate(TAGS)}))
    return requests


def monte_carlo(archive, cells, responses, selection, out):
    comparisons=[]; pair_rows=[]; diagnostics=[]; index=[]; saved=[]
    for group,points in GROUPS.items():
        extra=tuple((sensor,"noise_free") for sensor in dict.fromkeys(k[0] for k in settings_for(group)))
        for (sensor,noise),case in product((*settings_for(group),*extra),CONFIG["inverse_cases"]):
            trial=Observations(group,case,sensor,noise)
            truth=np.array(CASES[case])
            n=1 if noise=="noise_free" else CONFIG["draws"]
            response=np.zeros(7*len(points)) if case=="nominal" else (
                np.concatenate([responses[point,case] for point in points])
                if all((point,case) in responses for point in points) else None)
            gate_key=(group,sensor,"iid_0.1" if noise=="noise_free" else noise)
            mode,eligible=selection[gate_key]
            sid=len(index)
            key=dict(scenario_id=sid,group=group,case=case,sensors=sensor,noise=noise,
                     noise_free=noise=="noise_free",interpolant=mode,
                     d_gate_reference=gate_key[2],d_gate_eligible=eligible if noise!="noise_free" else False,
                     truth_eff=truth[0],truth_flow=truth[1])
            if response is None:
                index.append(dict(**key,status="invalid_pycycle_truth",n_draws=n))
                continue
            observed,chol,seed=trial.simulate(response,n)
            yw=whiten(chol,observed.T).T
            index.append(dict(**key,status="ok",n_draws=n,seed=seed))
            values={}; loss_by_method={}
            for name,est,chi,t in inverse_methods(archive,trial,chol,yw):
                values[name]=est
                loss_by_method[name]=chi
                diagnostics.append(fit_diagnostic(key,name,est,chi,t))
            cw=whiten_cells(cells[group],trial,chol)
            start=perf_counter()
            estimate,chi,location=inverse(yw,cw,mode)
            elapsed=perf_counter()-start
            values["D"]=estimate
            loss_by_method["D"]=chi
            diagnostics.append(dict(**fit_diagnostic(key,"D",estimate,chi,elapsed),n_valid_cells=len(cw),
                                    n_unmatched=int((location[:,0]<0).sum())))
            for name,est in values.items():
                comparisons.extend(dict(**key,method=name,**row) for row in metrics(est,truth,name))
            for method,baseline in (("B","A"),("D","A"),("D","B"),("A","A_free"),("A","A_signed"),("B","B_signed")):
                pair_rows.extend(dict(**key,**row) for row in paired(values,truth,method,baseline))
            saved.append(dict(scenario_id=sid,methods=tuple(values),
                              fitted=np.stack(list(values.values())).astype(np.float32),
                              chi2=np.stack(list(loss_by_method.values())).astype(np.float32)))
    pd.DataFrame(index).to_csv(out/"monte_carlo_scenarios.csv",index=False)
    pd.DataFrame(comparisons).to_csv(out/"paired_inverse_metrics.csv",index=False)
    pd.DataFrame(pair_rows).to_csv(out/"paired_error_differences.csv",index=False)
    pd.DataFrame(diagnostics).to_csv(out/"batch_optimization_diagnostics.csv",index=False)
    for n_draws in (1,CONFIG["draws"]):
        batch=[record for record in saved if record["fitted"].shape[1]==n_draws]
        np.savez_compressed(out/f"monte_carlo_fits_{n_draws}.npz",
                            scenario_ids=[r["scenario_id"] for r in batch],methods=batch[0]["methods"],
                            targets=TAGS,factors=np.stack([r["fitted"] for r in batch]),
                            chi2=np.stack([r["chi2"] for r in batch]))


def fit_diagnostic(key,name,est,chi,t):
    ok=np.isfinite(est).all(axis=1)&np.isfinite(chi)
    upper=2-LO if name.endswith("_signed") else HI
    boundary=((abs(est-LO)<=1e-6)|(abs(est-upper)<=1e-6)).any(axis=1)&ok
    return dict(**key,method=name,n_attempted=len(est),n_success=ok.sum(),n_failure=(~ok).sum(),
                seconds=t,seconds_per_fit=t/len(est),n_boundary=0 if name=="A_free" else boundary.sum(),
                median_weighted_l2=np.median(np.sqrt(chi[ok])) if ok.any() else np.nan)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--archive",type=Path,default=PHASE1)
    parser.add_argument("--prepare-direct",choices=POINTS)
    args=parser.parse_args()
    archive=read_archive(args.archive)
    if args.prepare_direct:
        requests=make_direct_inputs(archive,args.out,(args.prepare_direct,))
        pd.DataFrame(requests).to_csv(args.out/f"direct_inputs_{args.prepare_direct}.csv",index=False)
        return
    training,holdout=input_rows(args.out,POINTS)
    training.to_csv(args.out/"surrogate_training_runs.csv",index=False)
    holdout.to_csv(args.out/"surrogate_validation_runs.csv",index=False)
    cells,truth,selection=validation(archive,training,holdout,args.out)
    monte_carlo(archive,cells,truth,selection,args.out)
    pd.DataFrame(make_direct_inputs(archive,args.out,POINTS)).to_csv(args.out/"direct_pilot_inputs.csv",index=False)


if __name__=="__main__":
    main()
