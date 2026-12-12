"""Phase 5.3b experiment. The outer measurement designs are determined before observations."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from fold_data import (CONFIG, ENGINES, FLIGHT, FULL, HERE, NC, SCENARIO_TAGS, STRESS_INDEX,
                       WITHOUT, WORK, earlier_s5, fixed_choices, fold_data, load_development, working_design)
from profile_inverse import MAX_BETA, Profile, active_box
from selection import choose, design_geometry, spread, time_whiten

METHODS = ("A_S4","B_W","C_nominal","D_robust","P4_S5","all64")
COV_STRESS = CONFIG["temporal_stress"]
RHO = COV_STRESS["within_flight_equicorrelation"]
GZIP = {"method":"gzip","mtime":0}


def observations(fold, ids, w):
    gains=fold.true_offset
    centered=np.broadcast_to(fold.centered,(len(gains),*fold.centered.shape)).copy()
    centered[:,:,NC] += gains*fold.absolute_nc_raw
    shape=(len(STRESS_INDEX),len(fold.held),len(FULL))
    independent=np.empty(shape)
    correlated=np.empty(shape)
    for (engine,cycle),rows in ids.iloc[fold.held].groupby(FLIGHT).indices.items():
        for k,index in enumerate(STRESS_INDEX):
            seed=SCENARIO_TAGS[index][1]
            rng=np.random.default_rng(np.random.SeedSequence([COV_STRESS["seed_namespace"],engine,cycle,seed]))
            z=rng.standard_normal((len(rows),len(FULL)))
            b=rng.standard_normal(len(FULL))
            independent[k,rows]=z
            correlated[k,rows]=np.sqrt(1-RHO)*z+np.sqrt(RHO)*b
    chol=np.linalg.cholesky(fold.native_cov)*COV_STRESS["marginal_sd_multiplier_of_inner_OOF"]
    forest={}
    for name,error in (("iid",independent),("corr",correlated)):
        error[:] = error@chol.T
        noisy=fold.residual[None,:,WITHOUT]+error[:,:,WITHOUT]
        xx=np.broadcast_to(w[fold.held],(len(noisy),len(fold.held),4))
        design=np.concatenate((xx,noisy),axis=-1).reshape(-1,4+len(WITHOUT))
        forest[name]=fold.forest.predict(design).reshape(len(noisy),len(fold.held),2)
    return centered,independent,correlated,forest


def fit_arrays(a,g,d,observed,rho,fold,estimator,penalty,compare=False):
    a0=time_whiten(a,rho,0).reshape(-1,2)
    g0=time_whiten(g,rho,0).ravel()
    d0=time_whiten(d,rho,0).reshape(-1,2)
    x=time_whiten(observed,rho,1).reshape(len(observed),-1)
    profile=Profile(a0,g0,d0,x,fold.lo,fold.hi)
    if estimator in ("free","regularized"):
        z,beta=profile.exact(penalty)
    else:
        z=profile.known()
        beta=np.full(len(z),np.nan if estimator=="J2_noNc" else 0.)
    absolute=z*fold.scale+fold.center
    assert np.isfinite(absolute).all()
    gap=np.nan
    if compare:
        j=len(x)-1
        def residual(q):
            return np.r_[a0@q[:2]+q[2]*(g0+d0@q[:2])-x[j],np.sqrt(penalty)*q[2]]
        start=np.r_[(fold.lo+fold.hi)/2,0.]
        checks=[least_squares(residual,start+[0.,0.,b],bounds=(np.r_[fold.lo,-MAX_BETA],np.r_[fold.hi,MAX_BETA]),
                             ftol=1e-12,gtol=1e-12,xtol=1e-12) for b in (-25,0,25)]
        best=min(2*z0.cost for z0 in checks if z0.success)
        ours=np.linalg.norm(residual(np.r_[z[j],beta[j]]))**2
        gap=abs(ours-best)/max(1.,best)
        assert gap<1e-7
    return absolute,beta*.001,active_box(z,fold.lo,fold.hi),gap


def fit_table(pred,tag,a,g,d,obs,rho,fold,approach,penalty,observed_cases,compare=False):
    absolute,b,active,gap=fit_arrays(a,g,d,obs,rho,fold,approach,penalty,compare)
    for j,case in enumerate(observed_cases):
        level,seed=SCENARIO_TAGS[case]
        pred.append(dict(**tag,estimator=approach,level_pct=level,seed=seed,
                         pred_eff=absolute[j,0],pred_flow=absolute[j,1],estimated_gain=b[j],
                         health_boundary=active[j],gain_boundary=abs(b[j])>=.05-1e-6 if np.isfinite(b[j]) else False))
    return gap


def forest_table(output,tags,values,indices):
    for j,index in enumerate(indices):
        level,seed=SCENARIO_TAGS[index]
        output.append(dict(**tags,estimator="R_noNc",level_pct=level,seed=seed,
                           pred_eff=values[j,0],pred_flow=values[j,1],estimated_gain=np.nan,
                           health_boundary=np.nan,gain_boundary=False))


def information_record(out,tags,a,g,rho,fold):
    info, spectrum=design_geometry(a,g,rho)
    no_bias, _=design_geometry(a,np.zeros_like(g),rho)
    denom=np.linalg.eigvalsh(no_bias[0])[0]
    # Directions in the same outer-whitened sensor units and same outer Health scales.
    axes=time_whiten(a,rho,1).reshape(len(a),-1,2)
    b=time_whiten(g,rho,1).reshape(len(a),-1)
    b2=(b*b).sum(axis=1)
    coeff=np.divide(np.einsum("ni,nij->nj",b,axes),b2[:,None],
                    out=np.zeros((len(a),2)),where=b2[:,None]>0)
    q=axes-b[:,:,None]*coeff[:,None,:]
    cosine=np.sum(q[1:]*q[0],axis=1)/(np.linalg.norm(q[1:],axis=1)*np.linalg.norm(q[0],axis=0))
    drift=np.linalg.norm(q[1:]-q[0],axis=1)/np.linalg.norm(q[0],axis=0)
    stable=(cosine.min(axis=1)>=CONFIG["thresholds"]["stability_minimum_cosine"]) & (
        drift.max(axis=1)<=CONFIG["thresholds"]["stability_maximum_relative_drift"])
    out.append(dict(**tags,weight_rho=rho,min_eigen_outer=spectrum[0,0],min_eigen_bad_child=spectrum[1:,0].min(),
                    min_eigen_good_child=spectrum[1:,0].max(),effective_fraction=spectrum[0,0]/denom,
                    worst_child=int(fold.child_engines[spectrum[1:,0].argmin()]),stable_child_fraction=stable.mean(),
                    child_max_drift=drift.max(),child_min_cosine=cosine.min(),
                    flow_working_sd_pp=np.sqrt(np.linalg.inv(info[0])[1,1])*fold.scale[1]*100))


def run(h5,out):
    ids,w,raw,y=load_development(h5)
    original=fixed_choices(ids)
    s5=earlier_s5(ids)
    variance=pd.read_csv(WORK/"b2_joint_inverse_pilot"/"within_flight_variance.csv").query("weight=='shrink'")
    penalties=variance.groupby(["fold","budget"]).variance_ratio.median()
    records,designs,information,audits,solvers=[],[],[],[],[]
    truth_rows=[]
    for e in ENGINES:
        begin=perf_counter()
        fold=fold_data(ids,w,raw,y,e)
        audits.extend(fold.audit)
        design_full={key:working_design(fold,channels) for key,channels in (("gain",FULL),("missing",WITHOUT))}
        # Fix every schedule using only W, archived rows and fold-trained quantities.
        flights=ids.iloc[fold.held].groupby(FLIGHT).indices
        schedules={}
        for (_,cycle),pool in flights.items():
            row_ids=ids.h5_row.to_numpy()[fold.held[pool]]
            choices0={"A_S4":np.searchsorted(pool,np.searchsorted(fold.held,original[e,cycle])),
                      "B_W":spread(fold.median_w[pool],row_ids),"all64":np.arange(64)}
            for scenario,(a,g,d,_white) in design_full.items():
                archive_id="full14" if scenario=="gain" else "full_noNc"
                selected,mode=s5[e,cycle,archive_id]
                choices={**choices0,
                         "C_nominal":choose(a[:1,pool],g[:1,pool],row_ids),
                         "D_robust":choose(a[1:,pool],g[1:,pool],row_ids),
                         "P4_S5":np.searchsorted(pool,np.searchsorted(fold.held,selected))}
                for name,pick in choices.items():
                    assert len(np.unique(pick))==(64 if name=="all64" else 8)
                    schedules[cycle,scenario,name]=pool[pick]
                    if name=="A_S4":
                        np.testing.assert_array_equal(fold.held[pool[pick]],original[e,cycle])
                    if name=="P4_S5":
                        np.testing.assert_array_equal(fold.held[pool[pick]],selected)
                    dW=fold.median_w[pool[pick]]
                    mean_distance=np.linalg.norm(dW[:,None]-dW[None,:],axis=-1).sum()/(len(pick)*(len(pick)-1))
                    tags=dict(engine=int(e),cycle=int(cycle),mode=scenario,selector=name,budget=len(pick))
                    designs.append(dict(**tags,h5_rows=" ".join(map(str,row_ids[pick])),
                                        history_S5_mode=mode if name=="P4_S5" else "",
                                        median_healthy_distance_ratio=np.median(fold.ratio[pool[pick]]),
                                        share_low_support=np.mean((fold.ratio[pool[pick]]>1)|fold.outside[pool[pick]]),
                                        mean_W_distance=mean_distance))
        observed,iid,correlated,stress_forest=observations(fold,ids,w)
        forest=fold.forest.predict(np.column_stack((w[fold.held],fold.residual[:,WITHOUT])))
        for (_,cycle),pool in flights.items():
            actual=y[fold.held[pool[0]]]
            assert np.all(y[fold.held[pool]]==actual)
            assert np.all(fold.true_offset[:,pool]==fold.true_offset[:,pool[:1]])
            for j,(sd,seed) in enumerate(SCENARIO_TAGS):
                truth_rows.append(dict(engine=int(e),cycle=int(cycle),level_pct=sd,seed=seed,
                                       true_eff=actual[0],true_flow=actual[1],true_gain=fold.true_offset[j,pool[0]]))
            for mode,(a,g,d,white) in design_full.items():
                channels=FULL if mode=="gain" else WITHOUT
                ob=observed[:,pool][:,:,channels]@white.T
                if mode=="missing":
                    np.testing.assert_array_equal(ob,np.broadcast_to(ob[:1],ob.shape))
                stress_indices=STRESS_INDEX if mode=="gain" else STRESS_INDEX[:1]
                extras={"iid":iid[:,pool][:,:,channels]@white.T,
                        "corr":correlated[:,pool][:,:,channels]@white.T}
                for name in METHODS:
                    rows=schedules[cycle,mode,name]
                    loc=np.searchsorted(pool,rows)
                    m,vg,dd=a[:,rows],g[:,rows],d[:,rows]
                    tags=dict(engine=int(e),cycle=int(cycle),mode=mode,selector=name,budget=len(rows))
                    xx=ob[:,loc]
                    for rho in (0.,RHO):
                        information_record(information,tags,m,vg,rho,fold)
                    historical=penalties[e,len(rows)]
                    if mode=="gain":
                        for approach,penalty in (("free",0.),("regularized",historical),("J2",0.)):
                            check = name in ("A_S4","D_robust") and cycle==min(c for _,c in flights) and approach!="J2"
                            tags0=dict(**tags,trial="observed",weight_rho=0.,response="outer")
                            gap=fit_table(records,tags0,m[0],vg[0],dd[0],xx,0.,fold,approach,penalty,
                                          range(len(SCENARIO_TAGS)),check)
                            if check:
                                solvers.append(dict(**tags,estimator=approach,relative_objective_gap=gap))
                    else:
                        fit_table(records,dict(**tags,trial="observed",weight_rho=0.,response="outer"),
                                  m[0],vg[0],dd[0],xx[:1],0.,fold,"J2_noNc",0.,[0])
                    forest_table(records,dict(**tags,trial="observed",weight_rho=0.,response="outer"),
                                 forest[rows].mean(axis=0)[None],[0])
                    approach="free" if mode=="gain" else "J2_noNc"
                    for label,rho in (("iid",0.),("corr",0.),("corr",RHO)):
                        obs=xx[stress_indices]+extras[label][:len(stress_indices),loc]
                        fit_table(records,dict(**tags,trial=label,weight_rho=rho,response="outer"),
                                  m[0],vg[0],dd[0],obs,rho,fold,approach,0.,stress_indices)
                        if rho==0:
                            forest_table(records,dict(**tags,trial=label,weight_rho=0.,response="outer"),
                                         stress_forest[label][:len(stress_indices),rows].mean(axis=1),stress_indices)
                    if name in ("A_S4","C_nominal","D_robust"):
                        for k,engine in enumerate(fold.child_engines,1):
                            # Changes only Health slopes. Gains at center and offsets in the measurements are unchanged.
                            fit_table(records,dict(**tags,trial="response",weight_rho=0.,response=f"omit_{engine}"),
                                      m[k],vg[0],dd[k],xx[stress_indices],0.,fold,approach,0.,stress_indices)
        print(f"Engine {e} · {len(flights)} flights · {perf_counter()-begin:.1f} s",flush=True)
    truth=pd.DataFrame(truth_rows)
    frame=pd.DataFrame(records).merge(truth,on=[*FLIGHT,"level_pct","seed"],validate="many_to_one")
    assert not frame.duplicated([*FLIGHT,"mode","selector","trial","weight_rho","response","estimator","level_pct","seed"]).any()
    for name,rows in (("selection",designs),("information_by_flight",information),
                      ("fold_audit",audits),("solver_check",solvers)):
        pd.DataFrame(rows).to_csv(out/f"{name}.csv",index=False)
    frame.to_csv(out/"predictions.csv.gz",index=False,compression=GZIP)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5",type=Path,required=True)
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    run(args.h5,args.out)
