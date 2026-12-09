"""Reproduce the Phase 2 fits and launch a predeclared small Phase 3 direct pilot."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import least_squares

from forward_trials import Solver, REPO, p
from scenarios import (CASES, CONFIG, HERE, HI, LO, Observations, PHASE1, PHASE2,
                       POINTS, SENSORS, TAGS, whiten)


def legacy_cases(phase2, archive, name):
    """Regenerate archived observations from the original truth runs and Phase 2 noise seed."""
    rows=p.read_csv(phase2/"nonlinear_pilot_solutions.csv")
    archived_nominal=next(r for r in archive if r["point"]==name and r["phase"]=="nominal")
    nom=p.signal_vector(archived_nominal)
    for row in rows:
        if row["point"]!=name:
            continue
        truth=np.array([float(row[f"truth_{t}_factor"]) for t in TAGS])
        orig=next(r for r in archive if r["point"]==name and r["valid"]=="True" and
                  tuple(float(r[f"factor_{t}"]) for t in TAGS)==tuple(truth))
        y=(p.signal_vector(orig)-nom)/nom
        if row["stage"]=="monte_carlo":
            y+=.001*np.random.default_rng(int(row["seed"])).standard_normal(len(SENSORS))
        stored=np.array([float(row[f"observation_{s}"]) for s in SENSORS])
        np.testing.assert_allclose(y,stored,atol=5e-14,rtol=0.)
        init=np.array([float(row[f"B_deg_{t}_factor"]) for t in TAGS])
        for method in ("A_deg","B_deg"):
            fit=np.array([float(row[f"{method}_{t}_factor"]) for t in TAGS])
            assert np.all((fit>=LO-1e-8)&(fit<=HI+1e-8))
        yield row,truth,y,init


def between(lo,hi):
    return np.array([lo,hi])


def solve_inverse(solver, y, chol, init, label, calls_file, use_totals=False):
    start_time=perf_counter()
    before=len(solver.calls)
    meta=dict(label=label,init_eff=init[0],init_flow=init[1])
    fit=None
    def residual(factors):
        nonlocal fit
        row=solver.solve(factors,label,calls_file)
        if not row["valid"]:
            raise ValueError(f"{row.get('error','invalid')} at ({factors[0]:.10g},{factors[1]:.10g})")
        modeled=(p.signal_vector(row)-solver.nominal)/solver.nominal
        fit=np.asarray(factors)
        return whiten(chol,modeled-y)

    def total_jacobian(factors):
        key=tuple(factors)
        if key not in solver.cache:
            residual(factors)
        solver.outputs.set_val(solver.cache[key][1])
        prob=solver.prob
        p.set_boundary(prob,solver.point)
        prob.set_val("hpc_factors.factor_eff",key[0])
        prob.set_val("hpc_factors.factor_flow",key[1])
        prob.model.run_apply_nonlinear()
        paths=[p.POINT+"."+output for _,output,_ in p.ref.OBSERVED]
        scales=["hpc_factors.factor_eff","hpc_factors.factor_flow"]
        try:
            derivative=prob.compute_totals(of=paths,wrt=scales,return_format="array")/solver.nominal[:,None]
        except ValueError as err:
            raise RuntimeError(f"OpenMDAO could not compute total derivatives: {err}") from err
        if not np.isfinite(derivative).all():
            raise FloatingPointError("Non-finite total derivative")
        return whiten(chol,derivative)

    jacobian_method="openmdao_totals" if use_totals else "two_point"
    def optimize(jacobian):
        return least_squares(residual,np.clip(init,LO+1e-8,HI-1e-8),bounds=(LO,HI),
                             jac=jacobian,diff_step=2e-5,max_nfev=CONFIG["max_direct_nfev"],
                             ftol=1e-7,xtol=1e-7,gtol=1e-5)
    fallback=""
    try:
        if use_totals:
            try:
                optimum=optimize(total_jacobian)
            except (FloatingPointError,np.linalg.LinAlgError,RuntimeError) as err:
                fallback=str(err)
                jacobian_method="two_point_fallback"
                optimum=optimize("2-point")
        else:
            optimum=optimize("2-point")
    except (ValueError, FloatingPointError, RuntimeError) as err:
        record=dict(**meta,success=False,status="forward_failure",message=str(err),
                    last_valid_eff=fit[0] if fit is not None else np.nan,
                    last_valid_flow=fit[1] if fit is not None else np.nan)
    else:
        status=bool(optimum.success and np.isfinite(optimum.x).all() and np.isfinite(optimum.fun).all())
        record=dict(**meta,success=status,status="converged" if status else "optimizer_nonconvergence",
                    message=optimum.message,scipy_status=optimum.status,
                    factor_eff=optimum.x[0],factor_flow=optimum.x[1],
                    chi2=optimum.fun@optimum.fun,weighted_residual_l2=np.linalg.norm(optimum.fun),
                    nfev=optimum.nfev,njev=optimum.njev,optimality=optimum.optimality,
                    active_eff=int(optimum.active_mask[0]),active_flow=int(optimum.active_mask[1]),
                    boundary_eff=bool(np.min(abs(optimum.x[0]-between(LO,HI)))<=1e-6),
                    boundary_flow=bool(np.min(abs(optimum.x[1]-between(LO,HI)))<=1e-6))
    counts=solver.calls[before:]
    record.update(new_calls=len(counts),invalid_calls=sum(not r["valid"] for r in counts),
                  seconds=perf_counter()-start_time,jacobian_method=jacobian_method,
                  derivative_fallback=fallback,lo_factor=LO,hi_factor=HI)
    return record


def run_reproduction(args, solver, archive):
    rows=[]
    calls=args.out/f"direct_calls_reproduction_{args.point}.csv"
    for old,truth,y,init in legacy_cases(args.phase2,archive,args.point):
        label=f"{args.point}/{old['case']}/{old['stage']}"
        starts=[("B_deg",init)]
        if label in CONFIG["alternative_starts"]:
            starts.append(("fixed_alt",np.asarray(CONFIG["alternate_factor_start"])))
        for start,value in starts:
            record=solve_inverse(solver,y,.001*np.eye(len(SENSORS)),value,f"{label}/{start}",calls)
            expected=np.array([float(old[f"factor_{t}"]) for t in TAGS])
            record.update(point=args.point,kind="reproduction",case=old["case"],stage=old["stage"],
                          noise="noise_free" if old["stage"]=="noise_free" else "iid_0.1",
                          start_method=start,draw=old["draw"],seed=old["seed"],observation_reproduced=True,
                          **{f"true_{t}":truth[i] for i,t in enumerate(TAGS)},
                          **{f"legacy_{t}":expected[i] for i,t in enumerate(TAGS)},
                          legacy_chi2=float(old["objective_chi2"]),
                          **{f"obs_{s}":y[i] for i,s in enumerate(SENSORS)})
            rows.append(record)
            p.persist(args.out/f"direct_reproduction_{args.point}.csv",rows)
            print(record["label"],record["status"],record.get("chi2",""),flush=True)


def run_extension(args, solver):
    # The analysis file stores B's initialization and one real pyCycle observation per pilot fit.
    path=args.out/f"direct_inputs_{args.point}.csv"
    if not path.exists():
        path=args.out/"direct_pilot_inputs.csv"
    requests=p.read_csv(path)
    derivative_check=args.out/"direct_derivative_check.json"
    if not derivative_check.exists():
        derivative_check=HERE/"direct_derivative_check.json"
    qualified=[] if not derivative_check.exists() else json.loads(derivative_check.read_text())["qualified_points"]
    rows=[]
    for row in requests:
        if row["point"]!=args.point:
            continue
        label=f"{args.point}/{row['case']}/{row['noise']}/{row['draw']}"
        if row["planned_status"]!="ok":
            rows.append(dict(**row,label=label,success=False,status=row["planned_status"],kind="new_direct"))
            p.persist(args.out/f"direct_extension_{args.point}.csv",rows)
            continue
        y=np.array([float(row[f"obs_{s}"]) for s in SENSORS])
        init=np.array([float(row[f"B_{t}_factor"]) for t in TAGS])
        record=solve_inverse(solver,y,np.linalg.cholesky(Observations(args.point,row["case"],"all",
                                                                     row["noise"]).covariance()),init,
                             label,args.out/f"direct_calls_extension_{args.point}.csv",
                             use_totals=args.point in qualified)
        record.update(row,**dict(kind="new_direct",start_method="B_deg"))
        rows.append(record)
        p.persist(args.out/f"direct_extension_{args.point}.csv",rows)
        print(record["label"],record["status"],record.get("chi2",""),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point",choices=POINTS,required=True)
    parser.add_argument("--phase",choices=("reproduction","new"),required=True)
    parser.add_argument("--archive",type=Path,default=PHASE1)
    parser.add_argument("--phase2",type=Path,default=PHASE2)
    parser.add_argument("--repo",type=Path,default=REPO)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    archive=p.read_csv(args.archive/"simulation_runs.csv")
    solver=Solver(args.repo,p.POINTS[args.point],archive)
    try:
        if args.phase=="reproduction":
            run_reproduction(args,solver,archive)
        else:
            run_extension(args,solver)
    finally:
        solver.close()


if __name__=="__main__":
    main()
