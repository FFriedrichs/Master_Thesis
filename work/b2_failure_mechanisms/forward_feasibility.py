"""Cross-engine feasibility of a simple response model, with joint support diagnostics."""
import argparse
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, QhullError
from sklearn.linear_model import Ridge
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

from common import HERE,TRANSFER,NC,Y_NAMES,SENSORS,ENGINES,load_pool,cache,crossfit_reference

ALPHA=1.
NEIGHBORS=512
MODEL_TARGETS={"W_only":(),"eff_only":(0,),"flow_only":(1,),"joint":(0,1)}
W_PAIRS=tuple(combinations(range(4),2))


def design(w,y,which):
    base=np.column_stack((w,w**2,*[w[:,i]*w[:,j] for i,j in W_PAIRS]))
    if not which:
        return base
    state=y[:,which]
    return np.column_stack((base,state,(w[:,:,None]*state[:,None,:]).reshape(len(w),-1)))


@dataclass
class Response:
    w_scale: StandardScaler
    y_scale: StandardScaler
    r_scale: StandardScaler
    fit: Ridge
    which: tuple

    def predict(self,w,y):
        d=design(self.w_scale.transform(w),self.y_scale.transform(y),self.which)
        return self.r_scale.inverse_transform(self.fit.predict(d))

    def native_sensitivity(self,w):
        w=self.w_scale.transform(w)
        n_base=2*w.shape[1]+len(W_PAIRS)
        # Regression column order is main health terms, then W-feature by health interactions.
        beta=self.fit.coef_[:,n_base:n_base+2]
        interaction=self.fit.coef_[:,n_base+2:].reshape(len(SENSORS),w.shape[1],2)
        derivative=beta+np.einsum("nw,swk->nsk",w,interaction)
        return derivative*self.r_scale.scale_[None,:,None]/self.y_scale.scale_[None,None,:]


def train_models(w,y,r):
    sw=StandardScaler().fit(w)
    sy=StandardScaler().fit(y)
    sr=StandardScaler().fit(r)
    ww,yy,rr=sw.transform(w),sy.transform(y),sr.transform(r)
    return {name:Response(sw,sy,sr,Ridge(alpha=ALPHA).fit(design(ww,yy,which),rr),which)
            for name,which in MODEL_TARGETS.items()}


def in_hull(point,candidates):
    if len(candidates)<3:
        return False
    try:
        h=ConvexHull(candidates)
    except QhullError:
        return False
    return bool((h.equations[:,:2]@point+h.equations[:,2]<=1e-10).all())


def wider_support(ids,w,y,train,held,model,archived):
    x=model.w_scale.transform(w[train]); t=model.w_scale.transform(w[held])
    a=model.y_scale.transform(y[train]); z=model.y_scale.transform(y[held])
    model_nn=NearestNeighbors(n_neighbors=NEIGHBORS,algorithm="kd_tree").fit(x)
    dist,neighbors=model_nn.kneighbors(t)
    true_flights=ids.iloc[train][["engine","cycle"]]
    codes,levels=pd.factorize(pd.MultiIndex.from_frame(true_flights))
    whole_hull=ConvexHull(np.unique(a,axis=0))
    globally_joint=(z@whole_hull.equations[:,:2].T+whole_hull.equations[:,2]<=1e-10).all(axis=1)
    records=[]
    for i,linked in enumerate(neighbors):
        cloud=np.unique(a[linked],axis=0)
        within_axis=(z[i]>=cloud.min(axis=0)-1e-12)&(z[i]<=cloud.max(axis=0)+1e-12)
        records.append(dict(h5_row=ids.h5_row.iat[held[i]],engine=ids.engine.iat[held[i]],
                            cycle=ids.cycle.iat[held[i]],local_joint_hull=in_hull(z[i],cloud),
                            local_eff_in_range=within_axis[0],local_flow_in_range=within_axis[1],
                            global_joint_hull=globally_joint[i],
                            local_nearest_target_dist_train_sd=np.min(np.linalg.norm(cloud-z[i],axis=1)),
                            local_target_support_points=len(cloud),
                            local_distinct_flights=len(np.unique(codes[linked])),
                            local_engine_count=len(np.unique(true_flights.engine.to_numpy()[linked])),
                            near_W_512=dist[i,-1]))
    frame=pd.DataFrame(records).merge(archived,on=["h5_row","engine","cycle"],validate="one_to_one")
    # Phase 4 uses the same scaler, outer-training pool and nearest-neighbor width.
    np.testing.assert_allclose(frame.near_W_512,frame.local_W_distance,atol=1e-12,rtol=0.)
    frame["joint_target_and_W_covered"]=frame.local_joint_hull&frame.adequate_W_coverage
    return frame


def forward_scores(models,w,y,r,held_ids,fold,role,support=None):
    rows=[]
    engine=int(held_ids.engine.iat[0])
    sd=models["joint"].r_scale.scale_
    assert held_ids.engine.nunique()==1
    err={key:model.predict(w,y)-r for key,model in models.items()}
    bins={"all":np.ones(len(r),bool),"early_1to5":held_ids.cycle.to_numpy()<=5,
          "strong_flow":y[:,1]<=-.04}
    if support is not None:
        good=support.joint_target_and_W_covered.to_numpy()
        bins.update(joint_and_W_supported=good,unsupported_joint_or_W=~good)
    for subset,keep in bins.items():
        if not keep.any():
            continue
        def add(group,keys):
            errors={k:v[keep][:,keys] for k,v in err.items()}
            for name,value in errors.items():
                nmse=np.mean((value/sd[keys])**2)
                nmse_ref=np.mean((errors["W_only"]/sd[keys])**2)
                rows.append(dict(role=role,outer_engine=fold,evaluated_engine=engine,model=name,sensor_set=group,
                                 subset=subset,n_rows=int(keep.sum()),n_flights=held_ids.loc[keep,"cycle"].nunique(),
                                 mae_normalized=np.mean(abs(value)/sd[keys]),rmse_normalized=np.sqrt(nmse),
                                 bias_normalized=np.mean(value/sd[keys]),
                                 rmse_gain_over_W_only=1-np.sqrt(nmse)/np.sqrt(nmse_ref)))
        add("full14",np.arange(len(SENSORS)))
        add("full_noNc",np.flatnonzero(np.arange(len(SENSORS))!=NC))
        for i,sensor in enumerate(SENSORS):
            add(sensor,np.array([i]))
    return rows,err


def sensitivity_metrics(outer,deletions,w,train_r_traincov,qualified):
    native=outer.native_sensitivity(w)*outer.y_scale.scale_[None,None,:]/outer.r_scale.scale_[None,:,None]
    child=np.stack([m.native_sensitivity(w)*outer.y_scale.scale_[None,None,:]/
                    outer.r_scale.scale_[None,:,None] for m in deletions])
    standardized=train_r_traincov/outer.r_scale.scale_
    cov=np.cov(standardized,rowvar=False)
    cov=.85*cov+.15*np.diag(np.diag(cov))+1e-10*np.eye(len(SENSORS))
    directions=[("full14",np.arange(len(SENSORS))),("full_noNc",np.flatnonzero(np.arange(len(SENSORS))!=NC))]
    records={}
    for name,i in directions:
        chol=np.linalg.cholesky(cov[np.ix_(i,i)])
        basis=np.linalg.solve(chol,native[:,i,:])
        nested=np.linalg.solve(chol,child[:,:,i,:])
        dot=np.sum(nested*basis[None],axis=2)
        denominator=np.linalg.norm(nested,axis=2)*np.linalg.norm(basis,axis=1)[None]
        cosine=np.divide(dot,denominator,out=np.zeros_like(dot),where=denominator>1e-12)
        drift=np.linalg.norm(nested-basis[None],axis=2)/np.maximum(np.linalg.norm(basis,axis=1)[None],1e-12)
        singular=np.linalg.svd(basis,compute_uv=False)
        records[name]=dict(sigma_min=singular[:,1],condition=singular[:,0]/np.maximum(singular[:,1],1e-12),
                           rank=np.linalg.matrix_rank(basis),minimum_deletion_cosine=cosine.min(axis=(0,2)),
                           maximum_deletion_relative_drift=drift.max(axis=(0,2)),
                           stable_axes=(cosine.min(axis=(0,2))>=.7)&(drift.max(axis=(0,2))<=.75),
                           phase4_local_qualified=qualified[name])
    return records,native


def main(out):
    ids,w,x,y=load_pool()
    engines=ids.engine.to_numpy(); cyc=ids.cycle.to_numpy()
    archived=pd.read_csv(TRANSFER/"empirical_target_support.csv")
    flags=pd.read_csv(TRANSFER/"empirical_information_diagnostics.csv",
                      usecols=["h5_row","sensor_set","qualified_information"])
    flags=flags.pivot(index="h5_row",columns="sensor_set",values="qualified_information")
    all_scores=[]; all_support=[]; all_directions=[]; nc_directions=[]; overlap=[]
    for e in ENGINES:
        begin=perf_counter()
        saved=cache(e,"reference")
        train,held=saved["train"],saved["held"]
        assert e not in engines[train] and np.unique(engines[held]).tolist()==[e]
        models=train_models(w[train],y[train],saved["train_r"])
        support=wider_support(ids,w,y,train,held,models["joint"],archived)
        all_support.append(support)
        scores,_=forward_scores(models,w[held],y[held],saved["held_r"],ids.iloc[held],int(e),"outer",support)
        all_scores.extend(scores)
        children=[]
        for inner in ENGINES[ENGINES!=e]:
            tr=train[engines[train]!=inner]; he=train[engines[train]==inner]
            assert e not in engines[tr] and inner not in engines[tr] and set(engines[he])=={inner}
            r_tr,r_he=crossfit_reference(w,x,engines,cyc,tr,he)
            mm=train_models(w[tr],y[tr],r_tr)
            score,_=forward_scores(mm,w[he],y[he],r_he,ids.iloc[he],int(e),"nested_training_holdout")
            all_scores.extend(score)
            children.append(mm["joint"])
            overlap.append(dict(outer_engine=e,inner_engine=inner,training_engines="|".join(map(str,np.unique(engines[tr]))),
                                rows_fit=len(tr),rows_evaluated=len(he)))
        train_cov_residual=models["joint"].predict(w[train],y[train])-saved["train_r"]
        local_flags={name:flags.loc[ids.h5_row.iloc[held],name].to_numpy() for name in ("full14","full_noNc")}
        dirs,native=sensitivity_metrics(models["joint"],children,w[held],train_cov_residual,local_flags)
        base=support[["engine","cycle","h5_row","joint_target_and_W_covered"]]
        for kind,cols in dirs.items():
            all_directions.append(base.assign(sensor_set=kind,**cols))
        nc_directions.append(base.assign(Nc_eff_slope=native[:,NC,0],Nc_flow_slope=native[:,NC,1]))
        print(f"Engine {e} · joint local support {support.joint_target_and_W_covered.mean():.3f} "
              f"· stable global axes {dirs['full14']['stable_axes'].mean():.3f} · {perf_counter()-begin:.1f} s",flush=True)
    pd.DataFrame(all_scores).to_csv(out/"forward_model_feasibility.csv",index=False)
    pd.concat(all_support,ignore_index=True).to_csv(out/"local_target_support.csv",index=False)
    pd.concat(all_directions,ignore_index=True).to_csv(out/"forward_sensitivity_diagnostics.csv",index=False)
    pd.concat(nc_directions,ignore_index=True).to_csv(out/"forward_Nc_sensitivity.csv",index=False)
    pd.DataFrame(overlap).to_csv(out/"nested_forward_folds.csv",index=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    main(cli.parse_args().out)
