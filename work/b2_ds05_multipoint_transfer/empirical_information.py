"""Estimate local, fold-isolated DS05 response matrices and check their support."""
import argparse
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

from train_transfer import CONFIG, HERE, B, historic, sensor_indices

RULE=CONFIG["information"]
ALPHAS=(RULE["primary_ridge"],*RULE["ridge_controls"])


def local_flight_weights(local, distances, flight_codes, engine_codes):
    # Equal nominal leverage per flight in the local window, tapered by W-distance.
    weights=np.empty_like(distances)
    effective=np.empty(len(local))
    counts=np.empty(len(local),dtype=int)
    max_engine=np.empty(len(local))
    n_engines=np.empty(len(local),dtype=int)
    for i,neighbors in enumerate(local):
        flights,inverse,count=np.unique(flight_codes[neighbors],return_inverse=True,return_counts=True)
        if distances[i,-1]>0:
            kernel=np.exp(-(distances[i]/distances[i,-1])**2)
        else:
            kernel=np.ones(len(neighbors))
        weights[i]=kernel/count[inverse]
        weights[i]/=weights[i].sum()
        wflight=np.bincount(inverse,weights=weights[i])
        effective[i]=1/(wflight@wflight)
        counts[i]=len(flights)
        wengine=np.bincount(engine_codes[neighbors],weights=weights[i])
        max_engine[i]=wengine.max()
        n_engines[i]=np.count_nonzero(wengine)
    return weights,counts,effective,max_engine,n_engines


def partial_moments(nuisance, target, responses, weights):
    """Health/residual partial moments after removing local W and engine intercepts."""
    vectors=np.concatenate((nuisance,target,responses),axis=2)*np.sqrt(weights[:,:,None])
    gram=vectors.transpose(0,2,1)@vectors
    n=nuisance.shape[2]
    auxiliary=gram[:,:n,:n]
    cross=gram[:,:n,n:]
    remaining=gram[:,n:,n:]-cross.transpose(0,2,1)@(np.linalg.pinv(auxiliary,hermitian=True,rcond=1e-10)@cross)
    remaining=(remaining+remaining.transpose(0,2,1))/2
    return remaining[:,:2,:2],remaining[:,:2,2:],remaining[:,2:,2:]


def regression(syy,syr,alpha):
    return np.linalg.solve(syy+alpha*np.eye(2),syr).transpose(0,2,1)


def partial_quality(syy):
    eig=np.maximum(np.linalg.eigvalsh(syy),0.)
    condition=np.sqrt(np.divide(eig[:,1],eig[:,0],out=np.full(len(eig),np.inf),where=eig[:,0]>1e-15))
    rank=(eig>np.maximum(eig[:,1,None]*1e-10,1e-14)).sum(axis=1)
    return eig[:,0],condition,rank


def axis_comparison(alt, base):
    base_norm=np.linalg.norm(base,axis=1)
    alt_norm=np.linalg.norm(alt,axis=1)
    denom=base_norm*alt_norm
    cosine=(np.sum(alt*base,axis=1)/np.maximum(denom,1e-12)).min(axis=1)
    drift=(np.linalg.norm(alt-base,axis=1)/np.maximum(base_norm,1e-12)).max(axis=1)
    return cosine,drift


def correction_references(w,sensors,engine_ids,cycle,dropped):
    # Rebuild training residuals in this influence control with the omitted engine absent
    # from both the regressions and from every healthy-reference fit.
    result=np.zeros_like(sensors)
    good=engine_ids!=dropped
    healthy=good&(cycle<=historic.EARLY_MAX_CYCLE)
    for engine in np.unique(engine_ids[good]):
        mask=engine_ids==engine
        reference=np.flatnonzero(healthy&~mask)
        scaler,model=historic.fit_reference(w,sensors,reference)
        result[mask]=sensors[mask]-model.predict(scaler.transform(w[mask]))
    return result


def calibrate_support(scaled, engine_codes, flight_codes):
    distance_caps=[]
    seen=np.zeros(flight_codes.max()+1,dtype=int)
    fixed=np.zeros(len(flight_codes),dtype=bool)
    for i,f in enumerate(flight_codes):
        fixed[i]=(seen[f]%8)==0
        seen[f]+=1
    for engine in np.unique(engine_codes):
        own=engine_codes==engine
        model=NearestNeighbors(n_neighbors=RULE["neighbors"],algorithm="kd_tree").fit(scaled[~own])
        distance_caps.extend(model.kneighbors(scaled[own&fixed])[0][:,-1])
    return np.quantile(distance_caps,RULE["coverage_quantile"])


def reference_proxy(scaled_train, scaled_held, train_r, cycle, indices):
    early=cycle<=historic.EARLY_MAX_CYCLE
    early_r=train_r[early][:,indices]
    scale=np.maximum(early_r.std(axis=0),1e-12)
    loss=np.linalg.norm(early_r/scale,axis=1)/np.sqrt(len(scale))
    nearby=NearestNeighbors(n_neighbors=64,algorithm="kd_tree").fit(scaled_train[early])
    links=nearby.kneighbors(scaled_held,return_distance=False)
    return 1/(.25+np.median(loss[links],axis=1))


def diagnostics_fold(w,raw,y,ids,cache):
    train,held=cache["train"],cache["held"]
    train_r=cache["train_r"]
    engines=ids.engine.to_numpy()[train]
    cycles=ids.cycle.to_numpy()[train]
    es,engine_codes=np.unique(engines,return_inverse=True)
    assert len(es)==5 and set(es).isdisjoint(ids.engine.to_numpy()[held])
    flight_codes,_=pd.factorize(pd.MultiIndex.from_arrays([engines,cycles]))
    scaled=StandardScaler().fit(w[train])
    training=scaled.transform(w[train]); validation=scaled.transform(w[held])
    y_scaler=StandardScaler().fit(y[train])
    target=y_scaler.transform(y[train])
    residual_scaler=StandardScaler().fit(train_r)
    residual=residual_scaler.transform(train_r)
    without={e:residual_scaler.transform(correction_references(w[train],raw[train],engines,cycles,e)) for e in es}
    nuisance=np.column_stack((training,np.eye(len(es))[engine_codes]))
    neighbor=NearestNeighbors(n_neighbors=RULE["neighbors"],algorithm="kd_tree").fit(training)
    dist,neighbors=neighbor.kneighbors(validation)
    threshold=calibrate_support(training,engine_codes,flight_codes)
    beyond=np.any((validation<training.min(axis=0))|(validation>training.max(axis=0)),axis=1)
    covered=(dist[:,-1]<=threshold)&~beyond
    matrices={name:np.zeros((len(held),2,2)) for name in sensor_indices()}
    proxy={name:reference_proxy(training,validation,train_r,cycles,indices)
           for name,indices in sensor_indices().items()}
    common=[]; groups=[]
    for start in range(0,len(held),64):
        region=slice(start,start+64)
        local,ds=neighbors[region],dist[region]
        weights,counts,eff_n,max_w,n_engines=local_flight_weights(local,ds,flight_codes,engine_codes)
        aux,health,response=nuisance[local],target[local],residual[local]
        yy,yr,rr=partial_moments(aux,health,response,weights)
        primary=regression(yy,yr,ALPHAS[0])
        alternate=[regression(yy,yr,alpha) for alpha in ALPHAS[1:]]
        weak_eigen,health_cond,health_rank=partial_quality(yy)
        distinct=(counts>=RULE["min_flights"])&(eff_n>=RULE["min_effective_flights"])&(
            n_engines>=RULE["min_engines"])&(max_w<=RULE["max_engine_weight"])
        distinct&=(health_rank==2)
        support=distinct&(weak_eigen>=RULE["target_min_eigenvalue"])&(health_cond<=RULE["target_max_condition"])
        deleted=[]; deletion_eigs=[]
        for code,engine in enumerate(es):
            delete=weights*(engine_codes[local]!=code)
            total=delete.sum(axis=1)
            delete/=np.maximum(total[:,None],1e-15)
            dy,dr,_=partial_moments(aux,health,without[engine][local],delete)
            deletion_eigs.append(partial_quality(dy)[0])
            deleted.append(regression(dy,dr,ALPHAS[0]))
        delete_min=np.min(deletion_eigs,axis=0)
        # Remainder includes simulator variability, engine and reference mismatch.
        cov=rr-primary@yr-yr.transpose(0,2,1)@primary.transpose(0,2,1)+primary@yy@primary.transpose(0,2,1)
        cov=(cov+cov.transpose(0,2,1))/2
        diagonal=np.maximum(np.diagonal(cov,axis1=1,axis2=2),1e-8)
        shrink=RULE["residual_covariance_diagonal_shrinkage"]
        cov=(1-shrink)*cov+shrink*np.eye(cov.shape[-1])*diagonal[:,None,:]+1e-8*np.eye(cov.shape[-1])
        idx=held[region]
        meta=ids.iloc[idx].reset_index(drop=True).assign(
            n_flights=counts,effective_flights=eff_n,n_engines=n_engines,max_engine_weight=max_w,
            weak_target_eigen=weak_eigen,target_rank=health_rank,target_condition=health_cond,
            min_weak_target_eigen_after_engine_deletion=delete_min,
            adequate_target_variation=support,local_W_distance=ds[:,-1],W_distance_threshold=threshold,
            local_W_outside_marginal=beyond[region],adequate_W_coverage=covered[region])
        common.append(meta)
        for name,indices in sensor_indices().items():
            subset=cov[:,indices[:,None],indices]
            cholesky=np.linalg.cholesky(subset)
            sensor_condition=np.linalg.cond(subset)
            def whiten(columns):
                return np.linalg.solve(cholesky,columns[:,indices,:])
            basis=whiten(primary)
            eig=np.linalg.svd(basis,compute_uv=False)
            condition=np.divide(eig[:,0],eig[:,1],out=np.full(len(eig),np.inf),where=eig[:,1]>1e-12)
            directional=np.linalg.matrix_rank(basis)
            loo=[axis_comparison(whiten(candidate),basis) for candidate in deleted]
            cosine=np.min([x[0] for x in loo],axis=0); drift=np.max([x[1] for x in loo],axis=0)
            reg_low,reg_high=[axis_comparison(whiten(candidate),basis)[1] for candidate in alternate]
            stable=(cosine>=RULE["min_cosine"])&(drift<=RULE["max_relative_drift"])&(
                np.maximum(reg_low,reg_high)<=RULE["max_regularization_drift"])&(
                delete_min>=RULE["target_min_eigenvalue"]/2)
            qualified=support & covered[region] & stable & (directional==2) & (
                condition<=RULE["max_weighted_jacobian_condition"])
            f=basis.transpose(0,2,1)@basis
            matrices[name][region]=np.where(qualified[:,None,None],f,0.)
            groups.append(meta.assign(sensor_set=name,minimum_delete_cosine=cosine,
                                      maximum_delete_relative_drift=drift,relative_drift_ridge_0p001=reg_low,
                                      relative_drift_ridge_0p1=reg_high,whitened_jacobian_rank=directional,
                                      whitened_jacobian_condition=condition,whitened_jacobian_sigma_min=eig[:,1],
                                      response_covariance_condition=sensor_condition,stable_local_response=stable,
                                      qualified_information=qualified,healthy_repeatability_proxy=proxy[name][region]))
    return pd.concat(groups,ignore_index=True),pd.concat(common,ignore_index=True),matrices,proxy


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    out=args.out
    ids=pd.read_csv(out/"candidate_rows.csv")
    with np.load(out/"candidate_arrays.npz",allow_pickle=False) as data:
        w,raw,y=(data[k] for k in ("w","raw","y"))
    detailed=[]; support=[]
    for fold in sorted(ids.engine.unique()):
        start=perf_counter()
        path=out/f"fold_{fold}_reference.npz"
        # Fit diagnostics independently of the more expensive forest variants.
        import time
        while not path.exists():
            time.sleep(3)
        with np.load(path,allow_pickle=False) as f:
            d,s,matrices,proxy=diagnostics_fold(w,raw,y,ids,f)
        detailed.append(d);support.append(s)
        np.savez_compressed(out/f"fold_{fold}_information.npz",
                            **{f"fim_{name}":a for name,a in matrices.items()},
                            **{f"proxy_{name}":a for name,a in proxy.items()})
        print(f"Engine {fold}: qualified {d.groupby('sensor_set').qualified_information.sum().to_dict()} "
              f"of 4160 each · {perf_counter()-start:.1f} s",flush=True)
    pd.concat(detailed,ignore_index=True).to_csv(out/"empirical_information_diagnostics.csv",index=False)
    pd.concat(support,ignore_index=True).to_csv(out/"empirical_target_support.csv",index=False)


if __name__=="__main__":
    main()
