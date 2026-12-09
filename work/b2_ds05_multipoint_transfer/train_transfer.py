"""Reproduce the historical R folds and predict the locked DS05 candidate pool."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

import h5py
import numpy as np
import pandas as pd
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
import healthy_b2_ds05 as historic

B=historic.b2
CONFIG=json.loads((HERE/"protocol.json").read_text())
ANALOG=tuple(CONFIG["sensor_sets"]["analog7"])


def sensor_indices():
    groups={}
    for name,spec in CONFIG["sensor_sets"].items():
        if not spec:
            cols=B.SENSORS
        elif spec[0].startswith("-"):
            cols=[s for s in B.SENSORS if s not in {x[1:] for x in spec}]
        else:
            cols=spec
        groups[name]=np.array([B.SENSORS.index(s) for s in cols])
    return groups


def flight_constancy(h5, ids, y):
    """Check all rows of every archived flight, beyond the 64 sample positions."""
    unique=ids[["engine","cycle"]].drop_duplicates().sort_values(["engine","cycle"])
    with h5py.File(h5,"r") as f:
        keys=f["A_dev"][:, :2].astype(int)
        data=f["T_dev"][:,4:6]
    records=[]
    for engine,index in unique.groupby("engine",sort=True):
        selected=np.flatnonzero(keys[:,0]==engine)
        rows=selected[np.argsort(keys[selected,1],kind="stable")]
        cycles,starts=np.unique(keys[rows,1],return_index=True)
        for cycle,part in zip(cycles,np.split(rows,starts[1:])):
            sampled=ids.engine.eq(engine)&ids.cycle.eq(cycle)
            if not sampled.any():
                continue
            actual=data[part]
            expected=y[np.flatnonzero(sampled)[0]]
            r=dict(engine=engine,cycle=cycle,n_full=len(part),n_candidate=int(sampled.sum()))
            for i,t in enumerate(B.TARGETS):
                r[f"actual_{t}"]=float(expected[i])
                r[f"max_deviation_{t}"]=float(np.max(np.abs(actual[:,i]-expected[i])))
            records.append(r)
    result=pd.DataFrame(records)
    assert len(result)==390 and result.n_candidate.eq(64).all()
    assert result.filter(like="max_deviation_").eq(0.).all().all()
    return result


def signatures(paths):
    return {f:hashlib.sha256(path.read_bytes()).hexdigest() for f,path in paths.items()}


def load_inputs(h5, source, out):
    history=json.loads((source/"experiment_config.json").read_text())
    assert history["reference_k"]==historic.K and history["reference_cycle_max"]==historic.EARLY_MAX_CYCLE
    cfg=history["baseline"]
    assert cfg["split"]=="dev" and h5.stat().st_size==cfg["dataset_bytes"]
    old=pd.read_csv(source/"predictions_oof.csv",float_precision="round_trip")
    x,y,ids,strata=B.load_sample(h5)
    pd.testing.assert_frame_equal(old[ids.columns],ids,check_dtype=False)
    np.testing.assert_array_equal(old[[f"actual_{t}" for t in B.TARGETS]],y)
    flight=flight_constancy(h5,ids,y)
    flight.to_csv(out/"flight_constancy.csv",index=False)
    ids.to_csv(out/"candidate_rows.csv",index=False)
    np.savez_compressed(out/"candidate_arrays.npz",w=x[:,:4],raw=x[:,4:],y=y)
    print(f"Locked {len(ids)} HDF5 rows and verified {len(flight)} full development flights ({flight.n_full.sum()} raw rows).",flush=True)
    return cfg,old,x,y,ids


def name_scenarios():
    for s in sensor_indices():
        yield s,"clean",0
    for noise in ("iid","offset"):
        for level in CONFIG["relative_nc_noise_pct"]:
            for seed in CONFIG["noise_seeds"]:
                yield "full14",f"Nc_{noise}_{level:g}",seed


def nc_stresses(raw, held_ids):
    for seed in CONFIG["noise_seeds"]:
        rng=np.random.default_rng(seed+int(held_ids.engine.iat[0])*100000)
        row_innov=rng.standard_normal(len(raw))
        codes,levels=pd.factorize(held_ids.cycle,sort=True)
        common=rng.standard_normal(len(levels))[codes]
        for kind,innov in (("iid",row_innov),("offset",common)):
            for per in CONFIG["relative_nc_noise_pct"]:
                perturbed=raw.copy()
                nc=B.SENSORS.index("Nc")
                perturbed[:,nc]*=1+(per/100)*innov
                yield f"Nc_{kind}_{per:g}",seed,perturbed


def phase_fold(cfg, old, w, raw, y, ids, train, held, out):
    engine=int(ids.engine.iat[held[0]])
    group=ids.engine.to_numpy()
    cycle=ids.cycle.to_numpy()
    info=dict(held_out_engine=engine,train_engines=np.unique(group[train]).tolist(),
              n_train=len(train),n_evaluated=len(held))
    assert info in cfg["folds"] and set(group[train]).isdisjoint(group[held])
    train_r,held_r,diag,_=historic.evaluate_reference(w,raw,ids,train,held)
    np.savez_compressed(out/f"fold_{engine}_reference.npz",train=train,held=held,train_r=train_r,
                        held_r=held_r,healthy_distance=diag.distance_k,healthy_threshold=diag.distance_threshold,
                        healthy_outside=diag.outside_any)
    predicted=np.full((len(tuple(name_scenarios())),len(held),2),np.nan)
    records=[]
    for idx,(name,indices) in enumerate(sensor_indices().items()):
        x_train=np.column_stack((w[train],train_r[:,indices]))
        x_held=np.column_stack((w[held],held_r[:,indices]))
        start=perf_counter()
        model=TransformedTargetRegressor(regressor=RandomForestRegressor(**cfg["model_params"]),
                                         transformer=StandardScaler())
        model.fit(x_train,y[train])
        predicted[idx]=model.predict(x_held)
        if name=="full14":
            original=old[[historic.prediction_col(historic.VARIANTS[2],t) for t in B.TARGETS]].to_numpy()[held]
            for j,t in enumerate(B.TARGETS):
                error=predicted[idx,:,j]-y[held,j]
                delta=predicted[idx,:,j]-original[:,j]
                records.append(dict(engine=engine,target=t,n=len(held),archived_mae=np.mean(abs(original[:,j]-y[held,j])),
                                    reproduced_mae=np.mean(abs(error)),reproduced_rmse=np.sqrt(np.mean(error**2)),
                                    reproduced_bias=error.mean(),max_abs_prediction_delta=np.max(abs(delta)),
                                    matched=np.max(abs(delta))<=1e-12,seconds=perf_counter()-start))
            pd.DataFrame(records).to_csv(out/f"fold_{engine}_baseline.csv",index=False)
            np.testing.assert_allclose(predicted[idx],original,atol=1e-12,rtol=0.)
            # Hold the healthy estimate and trained model fixed, as an unobserved application drift.
            expected=raw[held]-held_r
            indexes={item:i for i,item in enumerate(name_scenarios())}
            for disturbance,seed,measured in nc_stresses(raw[held],ids.iloc[held]):
                residual=measured-expected
                predicted[indexes[name,disturbance,seed]]=model.predict(np.column_stack((w[held],residual)))
        print(f"Engine {engine} · {name} · {perf_counter()-start:.1f} s",flush=True)
    assert np.isfinite(predicted).all()
    np.savez_compressed(out/f"fold_{engine}_predictions.npz",held=held,predictions=predicted)


def run(args):
    out=args.out
    out.mkdir(parents=True,exist_ok=True)
    cfg,old,x,y,ids=load_inputs(args.h5,args.source,out)
    scenarios=pd.DataFrame(name_scenarios(),columns=["sensor_set","disturbance","noise_seed"])
    scenarios.index.name="scenario_id"
    scenarios.to_csv(out/"prediction_scenarios.csv")
    w,raw=x[:,:4],x[:,4:]
    groups=ids.engine.to_numpy()
    for train,held in B.LeaveOneGroupOut().split(w,groups=groups):
        phase_fold(cfg,old,w,raw,y,ids,train,held,out)
    pd.concat([pd.read_csv(out/f"fold_{e}_baseline.csv") for e in sorted(set(groups))]).to_csv(
        out/"baseline_reproduction.csv",index=False)
    meta={"archived_settings":cfg,"hardware_workers":cfg["model_params"]["n_jobs"],
          "dataset_bytes":args.h5.stat().st_size,"source_hashes":signatures({
              "historic_predictions":args.source/"predictions_oof.csv",
              "historic_settings":args.source/"experiment_config.json",
              "protocol":HERE/"protocol.json"}),
          "numpy":np.__version__,"pandas":pd.__version__,"sklearn":B.sklearn.__version__,
          "h5py":h5py.__version__,"python":sys.version.split()[0]}
    (out/"training_config.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--h5",type=Path,default=ROOT/"N-CMAPSS_DS05.h5")
    cli.add_argument("--source",type=Path,default=ROOT/"b2_healthy")
    cli.add_argument("--out",type=Path,default=HERE)
    run(cli.parse_args())
