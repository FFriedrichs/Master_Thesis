"""Audit the chosen rows, fold isolation, archive replay and fallback decisions."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from forward_stage import HERE, PHASE42, PHASE51, PROTOCOL, BUDGETS, frozen_s4, flight_arrays
from common import ENGINES, load_pool
from run_pilot import archived_choices
from evaluate_phase52 import KEY, OUTCOMES, BASE_METHODS, NN_METHODS


def verify(out):
    ids,_,_,_ = load_pool()
    historical = pd.read_csv(PHASE42/"evaluation_rows.csv").set_index(["engine","cycle","budget"])
    chosen = archived_choices(ids)
    for e in ENGINES:
        ids_e = ids.index[ids.engine.eq(e)].to_numpy()
        cycles = ids.iloc[ids_e].cycle.to_numpy()[::64]
        for n in BUDGETS:
            sel = frozen_s4(ids,ids_e,chosen) if n==8 else flight_arrays(ids,ids_e)
            for cycle, picked in zip(cycles,sel):
                old = [int(s) for s in historical.loc[(e,cycle,n),"h5_rows"].split()]
                np.testing.assert_array_equal(ids.h5_row.iloc[ids_e[picked]],old)
    audit = pd.read_csv(out/"fold_audit.csv")
    assert len(audit)==30 and not audit.duplicated(["outer_engine","inner_engine"]).any()
    for r in audit.itertuples():
        assert set(map(int,r.fit_engines.split("|"))) == set(ENGINES)-{r.outer_engine,r.inner_engine}
        assert r.n_fit==16640 and r.n_validation==4160
    g = pd.read_csv(out/"gate_by_fold.csv")
    assert len(g)==12 and g.n_inner_flights.eq(325).all()
    limit = PROTOCOL["inverse_gate"]
    expected = ((g.max_numerical_error<=limit["max_numerical_check_error"]) &
                (g.stable_fraction>=limit["min_stable_fraction"]) &
                (g.projected_rank2_fraction>=limit["min_projected_full_rank_fraction"]) &
                (g.inner_nrmse_ratio<=limit["max_inner_rmse_ratio_vs_ridge"]))
    np.testing.assert_array_equal(g.passed,expected)
    meta = json.loads((out/"gate_decision.json").read_text())
    assert meta["passed"]==bool(g.passed.all()) and meta["fit_count"]==21
    p = pd.read_csv(out/"health_predictions.csv.gz")
    assert not any(x.startswith("true_") or x.startswith("actual_") for x in p.columns)
    assert not p.duplicated(KEY+["method"]).any()
    assert p.finite.all()
    re = p.query("method=='R_noNc'").groupby(KEY[:3])[["pred_eff","pred_flow"]].agg(
        lambda a: a.max()-a.min())
    assert re.max().max()<1e-12
    signal = p.query("method=='Ridge_gain_free'").set_index(KEY)["estimated_offset"]
    pred = p.set_index(KEY+["method"])
    hybrids = p.loc[p.method.str.endswith("fallback")]
    for method, primary in (("J2_fallback","J2"),("NN_fallback","NN_zero")):
        frame = hybrids.loc[hybrids.method.eq(method)].set_index(KEY)
        if frame.empty:
            assert method=="NN_fallback" and not meta["passed"]
            continue
        b = signal.loc[frame.index].to_numpy()
        active = (abs(b)>PROTOCOL["fallback"]["threshold_relative"]) | ~np.isfinite(b)
        np.testing.assert_array_equal(frame.fallback_used,active)
        for t in OUTCOMES:
            r = pred.xs("R_noNc",level="method").loc[frame.index,f"pred_{t}"]
            orig = pred.xs(primary,level="method").loc[frame.index,f"pred_{t}"]
            np.testing.assert_allclose(frame[f"pred_{t}"],np.where(active,r,orig),rtol=0.,atol=1e-15)
    hist = pd.read_csv(PHASE51/"metrics_by_engine.csv",dtype={"engine":str})
    hist = hist.query("subset=='all' and weight in ['none','shrink'] and method in @BASE_METHODS")
    hist = hist.assign(method=hist.method.map(BASE_METHODS))
    m = pd.read_csv(out/"metrics_by_engine.csv",dtype={"engine":str})
    labels = ["method","engine","budget","offset_sd_pct"]
    table = m.query("subset=='all' and method in @hist.method").merge(hist,on=labels,
            suffixes=("", "_archive"),validate="one_to_one")
    assert len(table)==400
    for target in OUTCOMES:
        for measure in ("MAE","RMSE","Bias"):
            column=f"{measure}_{target}"
            np.testing.assert_allclose(table[column],table[f"{column}_archive"],rtol=0.,atol=1e-13)
    if meta["passed"]:
        assert set(NN_METHODS)<=set(p.method.unique())
        sol=pd.read_csv(out/"neural_inverse_solver_verification.csv")
        assert len(sol)==24 and np.isfinite(sol.objective_gap).all()
        objective=float(sol.objective_gap.max())
    else:
        assert not set(NN_METHODS)&set(p.method.unique())
        objective=None
    checked=dict(n_measurement_selections=780,n_nested_splits=len(audit),n_gate_rows=len(g),
                 n_predictions=len(p),n_fallback_decisions=len(hybrids),n_archived_metrics=len(table)*6,
                 max_independent_solver_objective_difference=objective)
    (out/"verification.json").write_text(json.dumps(checked,indent=2)+"\n")
    print(checked)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    verify(cli.parse_args().out)
