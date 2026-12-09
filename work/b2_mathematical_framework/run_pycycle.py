"""Archived controlled pyCycle sensitivities, offsets and finite-amplitude replay."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from linear_information import OFFSET_SCALE, Records

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
OPERATING = WORK/"b2_operating_identifiability"
SENSORS = ("T24_degR","T30_degR","T48_degR","P24_psia","Ps30_psia","Nc_rpm","Wf_lbm_s")
NC = SENSORS.index("Nc_rpm")
SCALE = np.array([.01,.01])
NOISE = ("iid_0.01","iid_0.1","hetero","hetero_corr","equal_corr","nc_0.5")
BIASES = (0., -.001, .001, -.005, .005)


def designs():
    every = np.arange(len(SENSORS))
    groups = {"full7":every,"noNc":every[every!=NC],"three":np.array([3,5,6]),
              "Nc_Ps30":np.array([4,5]),"gas_path_noNc":np.array([1,4,6])}
    groups.update({f"only_{s}":np.array([i]) for i,s in enumerate(SENSORS)})
    groups.update({f"drop_{s}":every[every!=i] for i,s in enumerate(SENSORS) if i!=NC})
    return groups


def measurements(jac):
    data = pd.read_csv(OPERATING/"linearization_errors.csv")
    assert len(data)==53 and not data.duplicated(["point","kind","reduction_pct"]).any()
    assert set(data.point)==set(jac)
    nonlinear = []
    for row in data.to_dict("records"):
        step = row["reduction_pct"]/100
        value = -step*np.array([row["kind"] in ("eff","both"),row["kind"] in ("flow","both")])
        delta = np.array([row[s]/100 for s in SENSORS])
        nonlinear.append(("phase1",row["point"],row["kind"],row["reduction_pct"],value,delta))
    cases = pd.read_csv(WORK/"b2_nonlinear_inverse"/"surrogate_validation_runs.csv").query("valid")
    assert len(cases)==24
    for row in cases.to_dict("records"):
        nominal = jac[row["point"]].nominal.to_numpy()
        delta = np.array([row[s] for s in SENSORS])/nominal - 1
        value = np.array([row["factor_eff"],row["factor_flow"]])-1
        nonlinear.append(("phase3_independent",row["point"],row["case"],np.max(abs(value))*100,value,delta))
    return nonlinear


def noise_cov(noise):
    r = np.array(json.loads(noise.within_correlation))
    sd = np.array([float(noise[f"sd_pct_{s}"])/100 for s in SENSORS])
    cov = r * sd[:,None] * sd
    np.linalg.cholesky(cov)
    return cov


def process(out):
    source = pd.read_csv(OPERATING/"jacobian_by_operating_point.csv")
    assert source.groupby("point").size().eq(7).all() and source.point.nunique()==9
    jac = {name: part.set_index("sensor").loc[list(SENSORS)] for name,part in source.groupby("point")}
    noise = pd.read_csv(WORK/"b2_noise_identifiability"/"noise_scenarios.csv").set_index("name")
    points = list(jac)
    groups = designs()
    diagnostic = Records()
    tables = {}
    replay = []
    for noise_name in NOISE:
        cov = noise_cov(noise.loc[noise_name])
        collections = [(point,[point],"single_point", ("central", "minus")) for point in points]
        collections += [("all_9",points,"distinct_operating_points",("central","minus")),
                        ("REF_x9",["REF"]*9,"repeat_reference",("central","minus"))]
        for point, used, regime, branches in collections:
            for branch in branches:
                for group, sensors in groups.items():
                    h = np.stack([jac[k][[f"{branch}_eff",f"{branch}_flow"]].to_numpy() for k in used])[:,sensors]
                    # Archived sensitivities are relative sensor changes per native factor.
                    h = h*SCALE[None,None,:]
                    ct = cov[np.ix_(sensors,sensors)]
                    w = np.linalg.solve(np.linalg.cholesky(ct),np.eye(len(sensors)))
                    a = (w @ h).reshape(-1,2)
                    g_native = np.broadcast_to((sensors==NC)*OFFSET_SCALE, (len(used),len(sensors)))
                    g = (g_native @ w.T).ravel()
                    tags = dict(source="pyCycle",point=point,engine=None,cycle=None,budget=len(used),
                                sensor_set=group,covariance=noise_name,regime=regime,design=branch)
                    geometries = diagnostic.designs(tags,a,g,SCALE,1.)
                    for mode, fit in geometries.items():
                        if fit.weights is None:
                            continue
                        c = fit.weights.reshape(2,len(used),len(sensors)) @ w
                        diagnostic.channel_weights(dict(**tags,mode=mode),c,[SENSORS[i] for i in sensors])
                        if len(used)==1:
                            tables[point,noise_name,branch,group,mode] = (c[:,0,:], sensors,
                                                                           h[0]/SCALE[None,:])
    for origin, point, case, amplitude, truth, delta in measurements(jac):
        for branch in ("central","minus"):
            for name in ("iid_0.1","hetero_corr"):
                for group in ("full7","noNc","three","Nc_Ps30"):
                    for mode in ("known","free_offset","shrink_offset"):
                        key = (point,name,branch,group,mode)
                        if key not in tables:
                            continue
                        c, sensors, local = tables[key]
                        for b in BIASES:
                            observed = delta.copy()
                            observed[NC] += b*(1.+delta[NC])
                            fit = (c @ observed[sensors])*SCALE
                            expected = local@truth
                            replay.append(dict(source=origin,point=point,case=case,amplitude_pct=amplitude,
                                               noise=name,branch=branch,sensor_set=group,mode=mode,offset=b,
                                               true_eff=truth[0],true_flow=truth[1],pred_eff=fit[0],pred_flow=fit[1],
                                               error_eff=fit[0]-truth[0],error_flow=fit[1]-truth[1],
                                               relative_forward_error=(np.linalg.norm(expected-delta[sensors])/
                                                                       np.linalg.norm(delta[sensors]))))
    for name in ("sensitivity","information","noise","responses","weights"):
        pd.DataFrame(getattr(diagnostic,name)).to_csv(out/f"pycycle_{name}.csv",index=False)
    pd.DataFrame(replay).to_csv(out/"pycycle_nonlinear_indicator_replay.csv",index=False)
    print(f"pyCycle: {len(jac)} operating points, 53 Phase-1 and 24 further controlled truth cases.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    args = cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    process(args.out)
