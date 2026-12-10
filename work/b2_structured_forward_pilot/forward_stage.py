"""Nested forward validation. Neural health inversion is forbidden until the gate passes."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
PHASE51 = WORK / "b2_mathematical_framework"
sys.path.insert(0,str(PHASE51))
from phase51_inputs import PHASE42, SCENARIOS
from common import ENGINES, NC, SENSORS, cache, crossfit_reference, healthy, load_pool
from forward_feasibility import train_models
from inverse import covariance
from run_pilot import archived_choices, healthy_pick, pair_cache, partitions, split
from structured_model import check_gradient, fit

PROTOCOL = json.loads((HERE/"protocol.json").read_text())
BUDGETS = tuple(PROTOCOL["budgets"])
SCENARIO_IDS = [i for i,(l,s) in enumerate(SCENARIOS) if l in PROTOCOL["offset_sd_pct"]]
MODELS = ("Ridge","Structured")


def flight_arrays(ids, indices):
    flights = np.stack(list(partitions(ids.iloc[indices]).values()))
    assert flights.shape == (len(indices)//64,64)
    assert np.array_equal(flights.ravel(),np.arange(len(indices)))
    return flights


def healthy_prediction(w,raw,cycles,train,held):
    early = train[cycles[train]<=healthy.EARLY_MAX_CYCLE]
    scale,model = healthy.fit_reference(w,raw,early)
    return model.predict(scale.transform(w[held]))


@dataclass
class Group:
    train: np.ndarray
    held: np.ndarray
    truth_r: np.ndarray
    reference: np.ndarray
    models: dict
    fit_log: list
    check: float
    training_geometry_cov: np.ndarray


def train_group(ids,w,raw,y,omits):
    engines,cycles = ids.engine.to_numpy(),ids.cycle.to_numpy()
    train,held = split(engines,omits)
    assert set(engines[held])==set(omits) and not np.isin(engines[train],omits).any()
    flight_arrays(ids,train)
    if len(omits)==1:
        stored=cache(omits[0],"reference")
        np.testing.assert_array_equal(stored["train"],train)
        np.testing.assert_array_equal(stored["held"],held)
        train_r,held_r=stored["train_r"],stored["held_r"]
    else:
        train_r,held_r=crossfit_reference(w,raw,engines,cycles,train,held)
    reference=healthy_prediction(w,raw,cycles,train,held)
    np.testing.assert_allclose(raw[held]-reference,held_r,atol=1e-10,rtol=0.)
    ridge=train_models(w[train],y[train],train_r)["joint"]
    neural,history=fit(w[train],y[train],train_r,PROTOCOL["network"])
    checks=[check_gradient(neural)]
    center=neural.y_scale.mean_
    sd=neural.y_scale.scale_
    at=w[train[::173]]
    z=np.broadcast_to(center,(len(at),2))
    step=1e-4
    model_h=neural.native_sensitivity(at)*sd[None,None,:]
    diff=[]
    for j in range(2):
        inc=np.eye(2)[j]*sd*step
        diff.append((neural.predict(at,z+inc)-neural.predict(at,z-inc))/(2*step))
    checks.append(float(np.max(abs(np.stack(diff,axis=2)-model_h)/neural.r_scale.scale_[None,:,None])))
    beta=.002
    raw_nc=raw[train[::173],NC]-train_r[::173,NC]
    ww=w[train[::173]]
    zz=np.broadcast_to(center,(len(ww),2))
    delta=np.array([.3,-.6])
    ref=neural.predict(ww,zz)
    exact=neural.predict(ww,zz+sd*delta)
    exact[:,NC] += beta*(raw_nc+exact[:,NC])
    h=neural.native_sensitivity(ww)*sd[None,None,:]
    plain=ref + (h@delta)
    plain[:,NC] += beta*(raw_nc+ref[:,NC]+h[:,NC]@delta)
    checks.append(float(np.max(abs(exact-plain)/neural.r_scale.scale_[None,:])))
    geometry_cov=covariance(ridge.predict(w[train],y[train])-train_r,ridge.r_scale.scale_)["shrink"]
    return Group(train,held,held_r,reference,{"Ridge":ridge,"Structured":neural},history,max(checks),geometry_cov)


def rank2(matrix):
    s=np.linalg.svd(matrix,compute_uv=False)
    return s[...,1], (s[...,1] > PROTOCOL["inverse_gate"]["rank_rtol"]*s[...,0]) & (s[...,0]>0)


def project(a,u):
    uu=(u**2).sum(axis=-1,keepdims=True)
    coef=np.einsum("fp,fpk->fk",u,a)/uu
    return a-u[:,:,None]*coef[:,None,:]


def health_design(model, scale, center, whitener, w, chosen, healthy_nc):
    indices=chosen.ravel()
    ww=w[indices]
    h=model.native_sensitivity(ww)*scale[None,None,:]
    a=(whitener@h).reshape(len(chosen),-1,2)
    pred_nc=model.predict(ww,np.broadcast_to(center,(len(ww),2)))[:,NC]
    latent=(healthy_nc[indices]+pred_nc)*.001
    u=(latent[:,None]*whitener[:,NC]).reshape(len(chosen),-1)
    return a,u


def compare_design(a,b):
    # Both matrices use the outer-training standard deviations and the same whitening.
    norm=np.linalg.norm(a,axis=1)
    other=np.linalg.norm(b,axis=1)
    dot=np.einsum("fpk,fpk->fk",a,b)
    cosine=np.clip(dot/np.maximum(norm*other,1e-16),-1.,1.)
    drift=np.linalg.norm(a-b,axis=1)/np.maximum(norm,1e-16)
    return cosine,drift


def diagnostic_group(group, inner, model, w, scale_group, covariance, chosen, parent_ref, child_ref):
    main=scale_group.models["Ridge"]
    wh=np.linalg.solve(np.linalg.cholesky(covariance),np.diag(1./main.r_scale.scale_))
    kw=(main.y_scale.scale_,main.y_scale.mean_,wh,w,chosen)
    a,u=health_design(group.models[model],*kw,parent_ref)
    b,v=health_design(inner.models[model],*kw,child_ref)
    a_p,b_p=project(a,u),project(b,v)
    cosine,drift=compare_design(a,b)
    pc, pd_=compare_design(a_p,b_p)
    sigma, full_rank=rank2(b)
    psigma, projected=rank2(b_p)
    _, parent_projected=rank2(a_p)
    diag=PROTOCOL["inverse_gate"]
    stable=(cosine.min(axis=1)>=diag["min_cosine"]) & (drift.max(axis=1)<=diag["max_relative_drift"])
    stable_p=(pc.min(axis=1)>=diag["min_cosine"]) & (pd_.max(axis=1)<=diag["max_relative_drift"])
    return dict(cosine_eff=cosine[:,0],cosine_flow=cosine[:,1],relative_drift_eff=drift[:,0],
                relative_drift_flow=drift[:,1],stable=stable,stable_projected=stable_p,rank2=full_rank,
                projected_rank2=projected & parent_projected,sigma_min_per_sqrt_point=sigma/np.sqrt(chosen.shape[1]),
                projected_sigma_min_per_sqrt_point=psigma/np.sqrt(chosen.shape[1]),
                projected_cosine_eff=pc[:,0],projected_cosine_flow=pc[:,1],
                projected_drift_eff=pd_[:,0],projected_drift_flow=pd_[:,1])


def training_regimes(w,train,held,chosen):
    center=np.median(np.median(w[train].reshape(-1,64,4),axis=1),axis=0)
    modes=np.median(w[held][chosen],axis=1)
    return [f"alt_{'high' if a>=center[0] else 'low'}|TRA_{'high' if t>=center[2] else 'low'}"
            for a,t in modes[:,[0,2]]]


def forward_table(tags, meta, errors, train_sd, cov, chosen):
    err=errors[chosen]/train_sd
    transformed=err@np.linalg.solve(np.linalg.cholesky(cov),np.eye(len(SENSORS))).T
    return meta.assign(**tags, sensor_nrmse=np.sqrt(np.mean(err**2,axis=(1,2))),
                sensor_nmse=np.mean(err**2,axis=(1,2)),
                nc_nrmse=np.sqrt(np.mean(err[:,:,NC]**2,axis=1)),
                whitened_nrmse=np.sqrt(np.mean(transformed**2,axis=(1,2))))


def frozen_s4(ids,held,choices):
    chosen=np.stack([np.searchsorted(held,choices[flight]) for flight in partitions(ids.iloc[held])])
    full=flight_arrays(ids,held)
    assert chosen.shape==(len(full),8) and np.all((chosen[:,:,None]==full[:,None,:]).any(axis=2))
    return chosen


def write_csv(out,name,blocks):
    data=pd.concat(blocks,ignore_index=True) if isinstance(blocks[0],pd.DataFrame) else pd.DataFrame(blocks)
    data.to_csv(out/f"{name}.csv",index=False)
    return data


def run(out, prepared, inner):
    start=perf_counter()
    ids,w,raw,y=load_pool()
    engines,cycles=ids.engine.to_numpy(),ids.cycle.to_numpy()
    choices=archived_choices(ids)
    archived_cfg=json.loads((PHASE51/"ds05_model_setup.json").read_text())
    outer_results,inner_results,stability,sensor_losses,audit,training,gate_numerical=[],[],[],[],[],[],[]
    using={}
    ckpt=out/"checkpoints"
    ckpt.mkdir(exist_ok=True)
    for raw_e in ENGINES:
        e=int(raw_e)
        begin=perf_counter()
        group=train_group(ids,w,raw,y,(e,))
        training.extend(dict(excluded=str(e),epoch=p,loss=l) for p,l in group.fit_log)
        pairs=[]
        err=[]
        for raw_j in ENGINES[ENGINES!=e]:
            j=int(raw_j)
            key=tuple(sorted((e,j)))
            if key not in using:
                using[key]=train_group(ids,w,raw,y,key)
                training.extend(dict(excluded="|".join(map(str,key)),epoch=p,loss=l) for p,l in using[key].fit_log)
            child=using[key]
            assert not np.isin(child.train,group.held).any()
            keep=np.flatnonzero(engines[child.held]==j)
            valid=child.held[keep]
            assert np.isin(valid,group.train).all() and len(valid)==4160
            archive=pair_cache(inner,key,engines)
            at=np.searchsorted(archive["held"],valid)
            np.testing.assert_array_equal(archive["held"][at],valid)
            residual=child.truth_r[keep]
            rerr=child.models["Ridge"].predict(w[valid],y[valid])-residual
            np.testing.assert_allclose(rerr,archive["forward_error"][at],atol=1e-8,rtol=1e-9)
            err.append(rerr)
            nerr=child.models["Structured"].predict(w[valid],y[valid])-residual
            parentref=child.reference[keep,NC]
            # For the main model at this diagnostic W, its training benchmark reference is the
            # same inner-fold reference. The gate never connects to outer observations or labels.
            pairs.append((j,child,valid,rerr,nerr,archive,at,parentref))
            audit.append(dict(outer_engine=e,inner_engine=j,fit_engines="|".join(map(str,np.unique(engines[child.train]))),
                              n_fit=len(child.train),n_validation=len(valid)))
        ridge=group.models["Ridge"]
        scales=ridge.r_scale.scale_
        cov=covariance(np.concatenate(err),scales)["shrink"]
        np.testing.assert_allclose(cov,archived_cfg[e-1]["covariance"]["shrink"],atol=1e-11,rtol=1e-10)
        num=max(group.check,*(p[1].check for p in pairs))
        gate_numerical.append(dict(engine=e,max_error=num))
        for j,child,valid,rerr,nerr,archive,at,parentref in pairs:
            subsets=flight_arrays(ids,valid)
            base=ids.iloc[valid[subsets[:,0]]][["engine","cycle"]].reset_index(drop=True)
            base=base.assign(strong_flow=y[valid[subsets[:,0]],1]<=PROTOCOL["severe_flow_at_or_below"])
            for n in BUDGETS:
                chosen=np.stack([healthy_pick(f,archive["healthy_ratio"][at],archive["healthy_outside"][at],n)
                                 for f in subsets])
                meta=base.assign(regime=training_regimes(w,child.train,valid,chosen))
                for model,errors in zip(MODELS,(rerr,nerr)):
                    tags=dict(outer_engine=e,budget=n,model=model)
                    child_scale=child.models["Ridge"].r_scale.scale_
                    inner_results.append(forward_table(tags,meta,errors,child_scale,child.training_geometry_cov,chosen))
                    d=diagnostic_group(group,child,model,w[valid],child,child.training_geometry_cov,
                                       chosen,parentref,parentref)
                    stability.append(meta.assign(**tags,**d,role="inner_gate"))
        held=group.held
        with np.load(prepared/f"fold_{e}.npz",allow_pickle=False) as save:
            np.testing.assert_array_equal(held,save["held"])
            np.testing.assert_allclose(group.reference,save["healthy"],atol=1e-9,rtol=0.)
            observations=save["observed_residual"][SCENARIO_IDS]
        full=flight_arrays(ids,held)
        designs={8:frozen_s4(ids,held,choices),64:full}
        base=ids.iloc[held[full[:,0]]][["engine","cycle"]].reset_index(drop=True)
        base=base.assign(strong_flow=y[held[full[:,0]],1]<=PROTOCOL["severe_flow_at_or_below"])
        for n,chosen in designs.items():
            meta=base.assign(regime=training_regimes(w,group.train,held,chosen))
            for model in MODELS:
                mod=group.models[model]
                prediction=mod.predict(w[held],y[held])  # Targets used exclusively for forward scoring.
                for local,si in enumerate(SCENARIO_IDS):
                    level,seed=SCENARIOS[si]
                    diff=prediction-observations[local]
                    tags=dict(outer_engine=e,budget=n,model=model,offset_sd_pct=level,seed=seed)
                    outer_results.append(forward_table(tags,meta,diff,scales,cov,chosen))
                    if local==0:
                        v=diff[chosen]/scales
                        for regime in (*sorted(meta.regime.unique()),"all"):
                            ix=np.ones(len(meta),bool) if regime=="all" else meta.regime.eq(regime)
                            block=v[ix]
                            for col,name in enumerate(SENSORS):
                                d=block[:,:,col]
                                sensor_losses.append(dict(**tags,regime=regime,sensor=name,n_flights=len(d),
                                                          nrmse=np.sqrt(np.mean(d*d)),mae=np.mean(abs(d)),bias=d.mean()))
                for j,child,_,_,_,_,_,_ in pairs:
                    child_ref=healthy_prediction(w,raw,cycles,child.train,held)[:,NC]
                    d=diagnostic_group(group,child,model,w[held],group,cov,chosen,group.reference[:,NC],child_ref)
                    stability.append(meta.assign(outer_engine=e,inner_omitted=j,budget=n,model=model,
                                                 **d,role="outer_diagnostic"))
        nn=group.models["Structured"]
        np.savez_compressed(ckpt/f"outer_{e}.npz",held=held,covariance=cov,health_center=nn.y_scale.mean_,
            health_scale=nn.y_scale.scale_,sensor_scale=nn.r_scale.scale_,reference=group.reference,
            health_lo=nn.y_scale.transform(y[group.train]).min(axis=0),
            health_hi=nn.y_scale.transform(y[group.train]).max(axis=0),
            center_prediction=nn.predict(w[held],np.broadcast_to(nn.y_scale.mean_,(len(held),2))),
            sensitivity=nn.native_sensitivity(w[held]),**nn.checkpoint())
        print(f"Outer {e} has complete forward data · {perf_counter()-begin:.1f} s",flush=True)
    ins=write_csv(out,"forward_inner_by_flight",inner_results)
    sta=write_csv(out,"sensitivity_by_flight",stability)
    write_csv(out,"forward_outer_by_flight",outer_results)
    write_csv(out,"outer_sensor_metrics",sensor_losses)
    write_csv(out,"fold_audit",audit)
    write_csv(out,"training_trace",training)
    thresholds=PROTOCOL["inverse_gate"]
    gates=[]
    for (e,n),part in sta.query("role=='inner_gate' and model=='Structured'").groupby(["outer_engine","budget"]):
        s=ins.loc[ins.outer_engine.eq(e)&ins.budget.eq(n)].groupby("model").sensor_nmse.mean()
        ratio=float(np.sqrt(s["Structured"]/s["Ridge"]))
        bad_numeric=gate_numerical[e-1]["max_error"]
        finite=np.isfinite(part.select_dtypes(include=np.number).drop(columns="inner_omitted").to_numpy()).all()
        checks=dict(numerical=bool(finite and bad_numeric<=thresholds["max_numerical_check_error"]),
                    stable=bool(part.stable.mean()>=thresholds["min_stable_fraction"]),
                    rank=bool(part.projected_rank2.mean()>=thresholds["min_projected_full_rank_fraction"]),
                    forward=bool(ratio<=thresholds["max_inner_rmse_ratio_vs_ridge"]))
        gates.append(dict(engine=int(e),budget=int(n),n_inner_flights=len(part),inner_nrmse_ratio=ratio,
                          stable_fraction=float(part.stable.mean()),stable_projected_fraction=float(part.stable_projected.mean()),
                          projected_rank2_fraction=float(part.projected_rank2.mean()),max_numerical_error=bad_numeric,
                          **checks,passed=all(checks.values())))
    gate=pd.DataFrame(gates)
    gate.to_csv(out/"gate_by_fold.csv",index=False)
    passed=bool(gate.passed.all())
    (out/"gate_decision.json").write_text(json.dumps(dict(passed=passed,fit_count=6+len(using),elapsed=perf_counter()-start,
        n_passed=int(gate.passed.sum()),n_checks=len(gate),gate_uses_outer_labels=False),indent=2))
    print(gate.to_string(index=False),flush=True)
    print("Inverse gate passed:",passed,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    cli.add_argument("--prepared",type=Path,default=PHASE51/"run_data")
    cli.add_argument("--inner",type=Path,default=PHASE42/"inner")
    arg=cli.parse_args()
    arg.out.mkdir(parents=True,exist_ok=True)
    run(arg.out,arg.prepared,arg.inner)
