"""Numerically verify the derivations and export row-level weights for fixed cases."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from phase51_inputs import HERE, PHASE42
from common import ENGINES, NC, SENSORS, cache, load_pool
from forward_feasibility import train_models
from run_pilot import archived_choices, partitions
from linear_information import OFFSET_SCALE, MODES, geometry


def check_identities():
    rng = np.random.default_rng(5151)
    largest = 0.
    for n_point in (1, 4, 12):
        for _ in range(12):
            m = n_point*7
            t = rng.normal(size=(7,7))
            cov = np.kron(np.eye(n_point),t@t.T + np.eye(7))
            l = np.linalg.cholesky(cov)
            j = rng.normal(size=(m,2))
            g = np.zeros(m)
            g[np.arange(5,m,7)] = rng.uniform(.98,1.02,n_point)
            a,u = np.linalg.solve(l,j),np.linalg.solve(l,g)
            exact = geometry(a,u,"free_offset")
            pre = np.column_stack((a,u))
            independent = np.linalg.pinv(pre)[:2]
            kkt = np.linalg.solve(cov,np.column_stack((j,g)))
            c = kkt @ np.linalg.inv(np.column_stack((j,g)).T@kkt)
            schur = a.T@a - np.outer(a.T@u,a.T@u)/(u@u)
            np.testing.assert_allclose(schur,exact.info,atol=1e-12,rtol=0.)
            np.testing.assert_allclose(c[:,:2].T, np.linalg.solve(l.T,exact.weights.T).T, atol=1e-11,rtol=0.)
            np.testing.assert_allclose(independent,exact.weights,atol=1e-11,rtol=0.)
            np.testing.assert_allclose(exact.noise,np.linalg.inv(schur),atol=1e-11,rtol=0.)
            np.testing.assert_allclose(exact.response,np.c_[np.eye(2),np.zeros(2)],atol=1e-11,rtol=0.)
            loss = a.T@a - exact.info
            assert np.linalg.eigvalsh(loss)[0]>=-1e-12
            largest=max(largest,float(np.max(abs(exact.weights-independent))))
            lam=4.
            shrunk=geometry(a,u,"shrink_offset",lam)
            marginal = np.eye(m)+np.outer(u,u)/lam
            woodbury = a.T @ np.linalg.solve(marginal,a)
            np.testing.assert_allclose(shrunk.info,woodbury,atol=1e-11,rtol=0.)
            if n_point==1:
                keep = np.arange(7)!=5
                c_m = c[keep,:2].T
                cut = j[keep]
                winv = np.linalg.solve(cov[np.ix_(keep,keep)],cut)
                drop = np.linalg.solve(cut.T@winv,winv.T)
                np.testing.assert_allclose(drop,c_m,atol=1e-10,rtol=0.)
                np.testing.assert_allclose(c[5,:2],0.,atol=1e-10,rtol=0.)
    assert geometry(np.ones((6,2)),np.arange(6),"free_offset").weights is None
    return largest


def verify_and_export(out,prepared):
    largest = check_identities()
    ids,w,_,y=load_pool()
    selections=archived_choices(ids)
    fitted=json.loads((out/"ds05_model_setup.json").read_text())
    summary=pd.read_csv(out/"diagnostic_indicator_weights.csv").query(
        "source=='DS05' and covariance=='shrink' and sensor_set=='full14'").set_index(
        ["engine","cycle","budget","mode","sensor"])
    records=[]
    exact_error=0.
    for e in ENGINES:
        folder=fitted[e-1]
        ref=cache(e,"reference")
        train,held=ref["train"],ref["held"]
        model=train_models(w[train],y[train],ref["train_r"])["joint"]
        observed=np.load(prepared/f"fold_{e}.npz")
        with observed as saved:
            healthy=saved["healthy"]
        for rank, (flight, all_rows) in enumerate(partitions(ids.iloc[held]).items()):
            if rank not in (0,32,64):
                continue
            for n in (8,64):
                rows=all_rows if n==64 else np.searchsorted(held,selections[flight])
                inputs=w[held[rows]]
                t0=model.y_scale.mean_
                sd=model.y_scale.scale_
                baseline=model.predict(inputs,np.broadcast_to(t0,(n,2)))
                deriv=model.native_sensitivity(inputs)*sd[None,None,:]
                nc=healthy[rows,NC]+baseline[:,NC]
                L=np.linalg.cholesky(folder["covariance"]["shrink"])
                W=np.linalg.solve(L,np.diag(1./model.r_scale.scale_))
                a=(W@deriv).reshape(-1,2)
                u=(nc[:,None]*W[None,:,NC]*OFFSET_SCALE).ravel()
                z=np.array([.3,-.6])
                beta=1.5
                shifted=model.predict(inputs,np.broadcast_to(t0+sd*z,(n,2)))
                obs=shifted.copy()
                obs[:,NC] += beta*OFFSET_SCALE*(shifted[:,NC]+healthy[rows,NC])
                built=((obs-baseline)@W.T).ravel()
                d=(W[None,:,NC,None]*deriv[:,NC,None,:]*OFFSET_SCALE).reshape(-1,2)
                local=a@z + beta*u + beta*d@z
                np.testing.assert_allclose(built,local,atol=5e-9,rtol=0.)
                exact_error=max(exact_error,np.max(abs(built-local)))
                penalty=folder["offset_penalty"][f"shrink_{n}"]
                for mode in MODES:
                    fit=geometry(a,u,mode,penalty)
                    c=fit.weights.reshape(2,n,len(SENSORS))@W
                    for j,sensor in enumerate(SENSORS):
                        q=summary.loc[e,flight[1],n,mode,sensor]
                        np.testing.assert_allclose(c[:,:,j].sum(axis=1),
                            q[["weight_sum_eff","weight_sum_flow"]].to_numpy(dtype=float),atol=1e-10,rtol=0.)
                        records.extend(dict(engine=e,cycle=flight[1],budget=n,mode=mode,sensor=sensor,
                                            h5_row=ids.h5_row.iat[held[k]],weight_eff=c[0,i,j]*sd[0],
                                            weight_flow=c[1,i,j]*sd[1]) for i,k in enumerate(rows))
    table=pd.DataFrame(records)
    table.to_csv(out/"diagnostic_indicator_weights_by_measurement.csv",index=False)
    report=(f"36 random positive-definite systems and rank-deficient controls checked.\n"
            f"Largest GLS/projection weight discrepancy: {largest:.3g}\n"
            f"Exact observation equation on 36 archived DS05 flight/budget designs: {exact_error:.3g}\n"
            f"Pointwise native-parameter weight rows checked against summaries: {len(table)}\n")
    (out/"mathematical_verification.log").write_text(report,encoding="utf-8")
    print(report,end="")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    cli.add_argument("--prepared",type=Path,default=HERE/"run_data")
    args=cli.parse_args()
    verify_and_export(args.out,args.prepared)
