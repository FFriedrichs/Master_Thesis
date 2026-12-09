"""Independently verify archives, paired statistics and stored optimum residuals."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from finalize_results import raw_fits
from run_comparison import arrays, factor_key, input_rows, read_archive, whiten_cells
from scenarios import CONFIG, HERE, Observations, PHASE1, POINTS, SENSORS, TAGS, whiten
from surrogates import cells_from_nodes, predict


def verify_forward(out, phase1):
    train,held=input_rows(out,POINTS)
    archive=pd.read_csv(phase1/"simulation_runs.csv")
    reused=train.query("source=='phase1_archive'").merge(archive,on=["point","factor_eff","factor_flow"])
    sensor_check=np.ones(len(reused),dtype=bool)
    for sensor in SENSORS:
        sensor_check&=np.isclose(reused[sensor+"_x"],reused[sensor+"_y"],rtol=0,atol=1e-11)
    assert reused.assign(matching=sensor_check).groupby(["point","factor_eff","factor_flow"]).matching.any().all()
    disjoint=held.merge(archive,on=["point","factor_eff","factor_flow"])
    assert disjoint.empty
    print(f"{len(train)} grid nodes ({len(train.query('valid'))} valid). "
          f"{len(held)} out-of-grid simulations ({len(held.query('valid'))} valid).")
    return train,held


def verify_monte_carlo(out, archive, train, held):
    results=pd.read_csv(out/"paired_inverse_metrics.csv").set_index(["scenario_id","method","target"])
    cases=pd.read_csv(out/"monte_carlo_scenarios.csv").set_index("scenario_id")
    matrices=raw_fits(out)
    maximum=0.
    totals=0
    for sid,(fits,cost) in matrices.items():
        truth=cases.loc[sid,["truth_eff","truth_flow"]].to_numpy(dtype=float)
        for method,arr in fits.items():
            pooled=np.isfinite(arr).all(axis=1)
            assert np.array_equal(pooled,np.isfinite(cost[method]))
            for i,target in enumerate(TAGS):
                error=100*(arr[pooled,i]-truth[i])
                table=results.loc[sid,method,target]
                assert len(arr)==table.n_planned and len(error)==table.n_success
                if len(error):
                    original=table[["mae_pp","rmse_pp","bias_pp"]].to_numpy(dtype=float)
                    computed=[np.mean(abs(error)),np.sqrt(np.mean(error**2)),np.mean(error)]
                    # The archived factors are float32. Above 1 their spacing doubles.
                    largest_float32=np.float32(np.max(np.abs(arr[pooled,i])))
                    quantization_bound=50*float(np.spacing(largest_float32))+1e-10
                    np.testing.assert_allclose(original,computed,rtol=0,atol=quantization_bound)
                    maximum=max(maximum,np.max(np.abs(original-computed)))
                totals+=1
    print(f"Independent MAE/RMSE/bias and success-count check of {totals} rows. "
          f"Maximum discrepancy from float32 raw estimates {maximum:.3g} pp.")
    nodes=arrays(train,archive.nominal,factor_key)
    fresh=arrays(held,archive.nominal,lambda row:row.case)
    tested=0
    for group in ("REF","BODEN","REISE_M07","REFx3","varied3"):
        for no,sensor,case in (("iid_0.1","all","joint_mid"),
                               ("iid_0.5","no_Nc" if group not in POINTS else "all","mixed_eff")):
            r=cases.query("group==@group and case==@case and sensors==@sensor and noise==@no").iloc[0]
            if r.status!="ok":
                continue
            exp=Observations(group,case,sensor,no)
            physical=np.concatenate([fresh[point,case] for point in exp.points])
            sample,chol,_=exp.simulate(physical,1)
            y=whiten(chol,sample[0])
            native=list(cells_from_nodes(exp.points,nodes))
            cw=whiten_cells(native,exp,chol)
            mode=r.interpolant
            fields,cost=matrices[r.name]
            reported=cost["D"][0]
            pred,_=predict(cw,fields["D"][0],mode)
            np.testing.assert_allclose(np.sum((y-pred)**2),reported,rtol=3e-4,atol=.0003)
            fx=[]
            for cell in cw:
                for start in ((.2,.2),(.8,.8),(.2,.8),(.8,.2),(.5,.5)):
                    opt=least_squares(lambda x:cell.feature(*x,mode)-y,start,bounds=(0,1),
                                      max_nfev=100,ftol=1e-10,xtol=1e-10,gtol=1e-10)
                    fx.append(2*opt.cost)
            assert reported<=min(fx)+max(1e-5,abs(reported)*3e-7)
            tested+=1
    print(f"{tested} independent real-observation multistart optimizations agreed with the D objective.")


def verify_direct(out, archive):
    previous=pd.read_csv(out/"reproduction_audit.csv")
    base=previous.query("start_method=='B_deg'")
    extra=pd.read_csv(out/"paired_direct_pilot.csv").query("method=='C'")
    assert len(base)==6 and len(previous)==9
    raw=pd.concat([pd.read_csv(x) for x in sorted(out.glob("direct_extension_*.csv"))],ignore_index=True)
    assert len(raw)==len(CONFIG["direct_single"])
    alternate=previous.loc[previous.start_method.eq("fixed_alt")]
    print(f"{base.success.sum()}/6 successful reproductions, "
          f"{alternate.success.sum()}/3 alternate starts, "
          f"{raw.success.sum()}/{len(raw)} successful new fits.")
    for frame,phase in ((previous,"reproduction"),(raw,"extension")):
        for point,block in frame.groupby("point"):
            calls=pd.read_csv(out/f"direct_calls_{phase}_{point}.csv")
            valid=calls.query("valid")
            nom=archive.nominal[point]
            for r in block.query("success").itertuples():
                factor_match=(abs(valid.factor_eff-r.factor_eff)<5e-14)&(abs(valid.factor_flow-r.factor_flow)<5e-14)
                assert factor_match.any()
                matched=valid.loc[factor_match].iloc[-1]
                native=matched[list(SENSORS)].to_numpy(dtype=float)
                observed=np.array([getattr(r,f"obs_{s}") for s in SENSORS])
                sd=.001 if phase=="reproduction" else float(r.noise.split("_")[1])/100
                residual=((native-nom)/nom-observed)/sd
                np.testing.assert_allclose(residual@residual,r.chi2,rtol=2e-6,atol=1e-7)
    assert len(extra)==2*len(raw)
    print("All re-evaluated successful exact-model residuals match the reported weighted residuals.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--archive",type=Path,default=PHASE1)
    args=parser.parse_args()
    train,held=verify_forward(args.out,args.archive)
    archive=read_archive(args.archive)
    verify_monte_carlo(args.out,archive,train,held)
    verify_direct(args.out,archive)


if __name__=="__main__":
    main()
