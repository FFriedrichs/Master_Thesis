"""A diagnostic control that predicts the two flights through one RF and reference."""
import argparse
import json
from time import perf_counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler

from common import (HERE,TRANSFER,SENSORS,NC,Y_NAMES,load_pool,held_data,difficult,crossfit_reference)


def main(out):
    ids,w,x,y=load_pool()
    historical_residual,_,_=held_data()
    pairs,matched=difficult(ids)
    configs=json.loads((TRANSFER/"training_config.json").read_text())
    forest=configs["archived_settings"]["model_params"]
    engine=ids.engine.to_numpy(); cycle=ids.cycle.to_numpy()
    results=[]
    for group,pp in pairs.groupby(["engine_a","engine_b"],sort=True):
        t=perf_counter()
        train=np.flatnonzero(~np.isin(engine,group))
        evaluation=np.flatnonzero(np.isin(engine,group))
        assert set(engine[train]).isdisjoint(engine[evaluation])
        r_train,r_evaluation=crossfit_reference(w,x,engine,cycle,train,evaluation)
        masks={"common_full14":np.ones(len(SENSORS),bool),"common_noNc":np.arange(len(SENSORS))!=NC}
        sample=matched[matched.contrast_id.isin(pp.contrast_id)].copy()
        idx=np.stack((sample.idx_a.to_numpy(),sample.idx_b.to_numpy()),axis=1)
        local=np.searchsorted(evaluation,idx)
        assert np.array_equal(evaluation[local],idx)
        left,right=(r_evaluation[local[:,j]].copy() for j in (0,1))
        equal=0.5*(left[:,NC]+right[:,NC])
        for model_name,sensors in masks.items():
            reg=TransformedTargetRegressor(regressor=RandomForestRegressor(**forest),transformer=StandardScaler())
            reg.fit(np.column_stack((w[train],r_train[:,sensors])),y[train])
            variants={"common_reference":(left,right),
                      "separate_archived_references":(historical_residual[idx[:,0]],historical_residual[idx[:,1]])}
            if model_name=="common_full14":
                control_left,control_right=left.copy(),right.copy()
                control_left[:,NC]=equal
                control_right[:,NC]=equal
                variants["Nc_equalized_pair_diagnostic"]=(control_left,control_right)
            for reference,(r_a,r_b) in variants.items():
                record=sample[["contrast_id","held_fold_side","h5_row_a","h5_row_b","W_distance"]].copy()
                for j, rr in enumerate((r_a,r_b)):
                    p=reg.predict(np.column_stack((w[idx[:,j]],rr[:,sensors])))
                    suffix="a" if j==0 else "b"
                    for k,target in enumerate(Y_NAMES):
                        record[f"pred_{suffix}_{target}"]=p[:,k]
                    record[f"residual_{suffix}_Nc"]=rr[:,NC]
                record["control_model"]=model_name
                record["reference_control"]=reference
                record["train_engines"]="|".join(map(str,np.unique(engine[train])))
                results.append(record)
        pd.concat(results,ignore_index=True).to_csv(out/"shared_fold_control_matched_rows.csv",index=False)
        print(f"Shared predictor for {group}, {len(pp)} archived pairs, {perf_counter()-t:.1f} s",flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    main(cli.parse_args().out)
