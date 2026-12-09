"""Recalculate the archived Monte Carlo statistics and verify representative WLS fits."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear

from study_noise import ALL, HERE, KEY_CASES, NO_NC, PHASE1, noise_models, read_archive, stacked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--archive", type=Path, default=PHASE1)
    args = parser.parse_args()
    out, source = args.out, args.archive
    archive = read_archive(source)
    noises = noise_models()
    results = pd.read_csv(out/"inverse_estimation_metrics.csv")
    scenarios = pd.read_csv(out/"monte_carlo_scenarios.csv").set_index("scenario_id")
    theory = pd.read_csv(out/"parameter_uncertainty.csv")
    for row in theory.itertuples():
        j = archive.jac[row.point][row.branch]
        cov_y = noises[row.noise].covariance(1, ALL)
        fisher = j.T @ np.linalg.solve(cov_y,j)
        calculated = np.linalg.inv(fisher)*1e4
        archived = np.array([[row.cov_ee_pp2,row.cov_ef_pp2],[row.cov_ef_pp2,row.cov_ff_pp2]])
        np.testing.assert_allclose(archived,calculated,rtol=1e-10,atol=1e-12)

    n_metrics = 0
    compared = set()
    for path in sorted(out.glob("monte_carlo_estimates_*.npz")):
        with np.load(path,allow_pickle=False) as data:
            ids = data["scenario_ids"]
            keys = pd.MultiIndex.from_product([ids,data["methods"],data["targets"]],
                                               names=["scenario_id","method","target"])
            truth = 100*(scenarios.loc[ids,["eff_factor","flow_factor"]].to_numpy()-1)
            for stage, name in (("noise_free","noise_free_estimates"),("monte_carlo","estimates")):
                estimate = data[name].astype(float)
                errors = 100*estimate-truth[:,None,None,:]
                summed = results.query("stage==@stage").set_index(list(keys.names)).loc[keys]
                np.testing.assert_allclose(summed.mae_pp,np.mean(abs(errors),axis=2).ravel(),atol=2e-6,rtol=3e-7)
                np.testing.assert_allclose(summed.rmse_pp,np.sqrt(np.mean(errors**2,axis=2)).ravel(),atol=2e-6,rtol=3e-7)
                np.testing.assert_allclose(summed.bias_pp,np.mean(errors,axis=2).ravel(),atol=2e-6,rtol=3e-7)
                assert summed.failure_fraction.eq(0).all()
                n_metrics += len(summed)
            # Recreate an iid and a correlated or shared-offset draw with all or missing sensors.
            for index, sid in enumerate(ids):
                row = scenarios.loc[sid]
                if row["case"] not in ("both_3","eff_3") or row["group"] not in ("REF","BODEN","all9"):
                    continue
                control = (row["noise"],row["sensors"])
                if control in compared:
                    continue
                compared.add(control)
                points = tuple(row["points"].split("|"))
                selection = ALL if row["sensors"]=="all" else NO_NC
                indices = np.concatenate([np.array(selection)+7*i for i in range(len(points))])
                model = noises[row["noise"]]
                c = model.covariance(len(points),ALL)
                draw = np.random.default_rng(int(row["seed"])).standard_normal(len(points)*7)
                noisy = (np.concatenate([archive.responses[point,row["case"]] for point in points])
                         + np.linalg.cholesky(c)@draw + model.mean(len(points),ALL))[indices]
                chol = np.linalg.cholesky(c[np.ix_(indices,indices)])
                j, negative, positive = [np.linalg.solve(chol,stacked(archive,points,b,selection))
                                         for b in ("central","minus","plus")]
                y = np.linalg.solve(chol,noisy)
                reference = {"A_free":np.linalg.lstsq(j,y,rcond=None)[0],
                             "A_signed":lsq_linear(j,y,bounds=(-.04,.04),tol=1e-13).x,
                             "A_deg":lsq_linear(j,y,bounds=(-.04,0),tol=1e-13).x,
                             "B_deg":lsq_linear(negative,y,bounds=(-.04,0),tol=1e-13).x}
                candidates=[]
                for sign in product((-1,1),repeat=2):
                    neg=np.array(sign)<0
                    branch=np.where(neg,negative,positive)
                    sol=lsq_linear(branch,y,bounds=(np.where(neg,-.04,0),np.where(neg,0,.04)),tol=1e-13)
                    candidates.append((sol.cost,sol.x))
                reference["B_signed"]=min(candidates,key=lambda x:x[0])[1]
                for method, expected in reference.items():
                    k=list(data["methods"]).index(method)
                    np.testing.assert_allclose(data["estimates"][index,k,0,:],expected,atol=1e-7,rtol=1e-7)
    n_mc=int(results.query("stage=='monte_carlo' and method=='A_free' and target=='eff'").n.sum())
    assert len(archive.exclusions)==1 and len(results)==n_metrics==9880 and n_mc==494000
    print(f"Verified {len(theory)} local covariance matrices and MAE, RMSE and bias for {n_metrics} rows.")
    print(f"Recreated all five estimators using independent solvers in {len(compared)} covariance/sensor controls.")
    print(f"{n_mc:,} matched noise realizations, {len(scenarios)} scenarios, 1,000 draws each.")


if __name__=="__main__":
    main()
