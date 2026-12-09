"""Access the locked Development pool and historical flight contrasts."""
from pathlib import Path
import sys
import hashlib

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
WORK=HERE.parent
TRANSFER=WORK/"b2_ds05_multipoint_transfer"
CONTRAST=WORK/"b2_identifiability"
ROBUST=WORK/"b2_healthy_robustness"/"checkpoints"
sys.path.insert(0,str(WORK))
import healthy_b2_ds05 as healthy
B=healthy.b2
SENSORS=B.SENSORS
NC=SENSORS.index("Nc")
Y_NAMES=("eff","flow")
FLIGHT=["engine","cycle"]
ENGINES=np.array(B.ENGINES)


def load_pool():
    ids=pd.read_csv(TRANSFER/"candidate_rows.csv")
    with np.load(TRANSFER/"candidate_arrays.npz",allow_pickle=False) as data:
        w,x,y=[data[k] for k in ("w","raw","y")]
    assert len(ids)==24960 and ids.h5_row.is_unique
    assert np.array_equal(ids.engine.unique(),ENGINES)
    assert ids.groupby(FLIGHT).size().eq(64).all()
    assert ids.assign(eff=y[:,0],flow=y[:,1]).groupby(FLIGHT)[["eff","flow"]].nunique().eq(1).all().all()
    return ids,w,x,y


def cache(engine, kind):
    with np.load(TRANSFER/f"fold_{engine}_{kind}.npz",allow_pickle=False) as z:
        return {key:z[key] for key in z.files}


def held_data():
    residual=np.empty((24960,len(SENSORS)))
    diagnostic=np.empty((24960,3))
    scenarios=pd.read_csv(TRANSFER/"prediction_scenarios.csv")
    clean=scenarios.query("disturbance=='clean'").set_index("sensor_set").scenario_id
    pred={k:np.empty((24960,2)) for k in ("full14","full_noNc")}
    for e in ENGINES:
        f=cache(e,"reference")
        q=cache(e,"predictions")
        held=f["held"]
        assert np.array_equal(held,q["held"])
        residual[held]=f["held_r"]
        diagnostic[held]=np.column_stack((f["healthy_distance"],f["healthy_threshold"],f["healthy_outside"]))
        for key in pred:
            pred[key][held]=q["predictions"][clean[key]]
    return residual,diagnostic,pred


def difficult(ids):
    pairs=pd.read_csv(CONTRAST/"target_overlap_matched.csv",float_precision="round_trip")
    pairs=pairs.query("W_support and contrast=='flow' and engine_a<=4 and engine_b<=4").copy()
    assert len(pairs)==26 and pairs.contrast_id.is_unique
    matched=pd.read_csv(CONTRAST/"target_overlap_matched_rows.csv",float_precision="round_trip")
    matched=matched.loc[matched.contrast_id.isin(pairs.contrast_id)].copy()
    assert matched.held_fold_side.isin(["a","b"]).all()
    counts=matched.groupby(["contrast_id","held_fold_side"]).size().unstack()
    assert counts.shape==(26,2)
    assert np.array_equal(counts.loc[pairs.contrast_id].to_numpy(),
                          pairs[["matched_rows_fold_a","matched_rows_fold_b"]].to_numpy())
    lookup=pd.Series(ids.index,index=ids.h5_row)
    for k in ("a","b"):
        matched[f"idx_{k}"]=lookup.loc[matched[f"h5_row_{k}"]].to_numpy()
        end=pairs.set_index("contrast_id").loc[matched.contrast_id]
        rows=ids.iloc[matched[f"idx_{k}"]]
        assert np.array_equal(rows.engine,end[f"engine_{k}"])
        assert np.array_equal(rows.cycle,end[f"cycle_{k}"])
    return pairs,matched


def crossfit_reference(w,x,units,cycles,train,held,window=10):
    distinct=np.unique(units[train])
    assert len(distinct)>=3 and not np.isin(units[held],distinct).any()
    early=train[cycles[train]<=window]
    tr=np.empty((len(train),x.shape[1]))
    for engine in distinct:
        own=units[train]==engine
        reference=early[units[early]!=engine]
        scaler,mod=healthy.fit_reference(w,x,reference)
        tr[own]=x[train[own]]-mod.predict(scaler.transform(w[train[own]]))
    scaler,mod=healthy.fit_reference(w,x,early)
    he=x[held]-mod.predict(scaler.transform(w[held]))
    return tr,he


def hash_artifacts(paths):
    result={}
    for path in paths:
        with path.open("rb") as f:
            result[str(path.relative_to(WORK))]=hashlib.file_digest(f,"sha256").hexdigest()
    return result
