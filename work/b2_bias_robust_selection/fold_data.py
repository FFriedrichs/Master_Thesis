"""Load measured DS05 Development data and rebuild historical fold-local fits."""
from dataclasses import dataclass
import json
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
for sibling in ("b2_thermodynamic_framework","b2_mathematical_framework"):
    sys.path.insert(0,str(WORK/sibling))
from development import fixed_choices, locked_rows, take
from common import ENGINES, NC, SENSORS, TRANSFER, crossfit_reference, healthy
from forward_feasibility import train_models
from inverse import covariance
from phase51_inputs import SCENARIOS, offset_truth

CONFIG = json.loads((HERE/"protocol.json").read_text())
SCENARIO_INDEX = [i for i,(sd,_) in enumerate(SCENARIOS) if sd in CONFIG["gain_sd_pct"]]
SCENARIO_TAGS = [SCENARIOS[i] for i in SCENARIO_INDEX]
STRESS_INDEX = [i for i,(sd,_) in enumerate(SCENARIO_TAGS) if sd in CONFIG["temporal_stress"]["levels_pct"]]
FULL = np.arange(len(SENSORS))
WITHOUT = FULL[FULL!=NC]
FLIGHT = ["engine","cycle"]


def load_development(path):
    ids = locked_rows()[["h5_row",*FLIGHT]].copy()
    row = ids.h5_row.to_numpy()
    with h5py.File(path,"r") as f:
        names = {key: tuple(value.decode().strip() for value in f[f"{key}_var"][:]) for key in ("W","X_s","T","A")}
        assert names["W"]==("alt","Mach","TRA","T2") and names["X_s"]==tuple(SENSORS)
        assert names["T"][4:6]==("HPC_eff_mod","HPC_flow_mod") and names["A"][:2]==("unit","cycle")
        w,x,y,a = [take(f[f"{key}_dev"],row) for key in ("W","X_s","T","A")]
    np.testing.assert_array_equal(a[:,:2],ids[FLIGHT])
    assert np.isfinite(w).all() and np.isfinite(x).all()
    return ids,w,x,y[:,4:6]


def earlier_s5(ids):
    archive = pd.read_csv(HERE/"PHASE4_S5_ROWS.csv")
    assert len(archive)==780 and not archive.duplicated([*FLIGHT,"sensor_set"]).any()
    lookup = pd.Series(np.arange(len(ids)),index=ids.h5_row)
    result = {}
    for q in archive.itertuples():
        rows=lookup.loc[list(map(int,q.selected_h5_rows.split()))].to_numpy()
        assert len(np.unique(rows))==8
        assert np.all(ids.iloc[rows].engine==q.engine) and np.all(ids.iloc[rows].cycle==q.cycle)
        result[q.engine,q.cycle,q.sensor_set] = (rows,q.mode)
    return result


@dataclass
class Fold:
    engine: int
    held: np.ndarray
    median_w: np.ndarray
    center: np.ndarray
    scale: np.ndarray
    lo: np.ndarray
    hi: np.ndarray
    native_cov: np.ndarray
    health: np.ndarray
    absolute_nc: np.ndarray
    absolute_nc_raw: np.ndarray
    centered: np.ndarray
    residual: np.ndarray
    ratio: np.ndarray
    outside: np.ndarray
    forest: object
    true_offset: np.ndarray
    child_engines: np.ndarray
    audit: list


def fold_data(ids,w,x,y,engine):
    group,cycles=ids.engine.to_numpy(),ids.cycle.to_numpy()
    train,held=np.flatnonzero(group!=engine),np.flatnonzero(group==engine)
    assert len(train)==20800 and len(held)==4160
    tr, he = crossfit_reference(w,x,group,cycles,train,held)
    model = train_models(w[train],y[train],tr)["joint"]
    center, scale=model.y_scale.mean_,model.y_scale.scale_
    at_center=np.broadcast_to(center,(len(held),2))
    bounds = model.y_scale.transform(y[train])
    base = model.predict(w[held],at_center)
    early=train[cycles[train]<=healthy.EARLY_MAX_CYCLE]
    scaler, knn=healthy.fit_reference(w,x,early)
    healthy_ref=knn.predict(scaler.transform(w[held]))
    np.testing.assert_allclose(x[held]-healthy_ref,he,atol=1e-10,rtol=0.)
    distance,threshold,outside=healthy.coverage(w,group,early,held,scaler,knn)
    h=[model.native_sensitivity(w[held])]
    nc=[healthy_ref[:,NC]+base[:,NC]]
    child_engines=ENGINES[ENGINES!=engine]
    audit,errors=[],[]
    for inner in child_engines:
        fit=np.flatnonzero(~np.isin(group,(engine,inner)))
        cv=np.flatnonzero(group==inner)
        assert set(group[fit]).isdisjoint((engine,inner)) and len(fit)==16640 and len(cv)==4160
        cr,hr=crossfit_reference(w,x,group,cycles,fit,cv)
        child=train_models(w[fit],y[fit],cr)["joint"]
        errors.append(child.predict(w[cv],y[cv])-hr)
        ce=fit[cycles[fit]<=healthy.EARLY_MAX_CYCLE]
        sc, ref=healthy.fit_reference(w,x,ce)
        h.append(child.native_sensitivity(w[held]))
        nc.append(ref.predict(sc.transform(w[held]))[:,NC]+child.predict(w[held],at_center)[:,NC])
        audit.append(dict(outer=int(engine),inner=int(inner),train="|".join(map(str,np.unique(group[fit]))),
                          n_train=len(fit),n_cv=len(cv),n_inner_reference=len(ce),n_outer_reference=len(early)))
    cov=covariance(np.concatenate(errors),model.r_scale.scale_)["shrink"]
    # Column restriction is equivalent to recomputing covariance and shrinkage on retained channels.
    # Return the native covariance to avoid dropping channels after whitening.
    native=cov*model.r_scale.scale_[:,None]*model.r_scale.scale_[None,:]
    cfg=json.loads((TRANSFER/"training_config.json").read_text())["archived_settings"]["model_params"]
    forest=TransformedTargetRegressor(regressor=RandomForestRegressor(**cfg),transformer=StandardScaler())
    forest.fit(np.column_stack((w[train],tr[:,WITHOUT])),y[train])
    return Fold(engine,held,model.w_scale.transform(w[held]),center,scale,bounds.min(0),bounds.max(0),
                native, np.stack(h)*scale,np.stack(nc),x[held,NC],he-base,he,distance/threshold,
                outside.any(axis=1),forest,offset_truth(ids.iloc[held])[SCENARIO_INDEX],child_engines,audit)


def working_design(fold, channels):
    cov=fold.native_cov[np.ix_(channels,channels)]
    chol=np.linalg.cholesky(cov)
    white=np.linalg.solve(chol,np.eye(len(channels)))
    a=white@fold.health[:,:,channels,:]
    unit=white[:,np.flatnonzero(channels==NC)[0]]*.001 if NC in channels else np.zeros(len(channels))
    g=fold.absolute_nc[:,:,None]*unit
    d=unit[None,None,:,None]*fold.health[:,:,NC,None,:]
    return a,g,d,white
