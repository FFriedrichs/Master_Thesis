"""Reproduce the nine controlled HBTF points and independently perturb selected closures."""
import argparse
import csv
from itertools import product
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
import openmdao.api as om
from openmdao.solvers.linear import direct as om_direct

from equilibrium import (FACTORS, HOLD_PATHS, HERE, KEYS, OUTPUTS, R_PATHS, REF, RESIDUAL_UNITS, SENSORS,
                         STATES, STATE_UNITS, WORK, closed_derivatives, derivatives, operating, output_vector,
                         point_conditions, prescribed_problem, read_vector, synchronize)

PHASE1 = WORK / "b2_operating_identifiability"
GROUPS = {
    "A": ("REF", "REISE_M07", "REISE_M07_TEIL", "REISE_TEILLAST", "STEIG_TEILLAST"),
    "B": ("STEIG_MITTEL", "STEIG_TIEF", "START", "BODEN"),
}
AXES = ("eff", "flow")
SMALL = .00025
OFF_KNOT_FACTORS = (.985, .985)


def emit(path, rows):
    if not rows:
        return
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def nominal_row(problem, row, z, r):
    fixed = {field: row[field] for field in ("point", "altitude_ft", "mach", "t4_command_degR",
             "hpc_alphaMap", "off_design_s_Nc", "off_design_s_Wc", "off_design_s_eff", "off_design_s_PR")}
    return dict(**fixed, factor_eff=row["factor_eff"], factor_flow=row["factor_flow"],
                max_absolute_raw_closure=np.max(np.abs(r)),
                **dict(zip(STATES, z)), **dict(zip(KEYS, output_vector(problem))))


def extract(d, tag):
    results = []
    shapes = {
        "r_z": (STATES, STATES), "r_theta": (STATES, AXES),
        "h_z": (KEYS, STATES), "direct": (KEYS, AXES),
        "mediated": (KEYS, AXES), "sum": (KEYS, AXES), "dz": (STATES, AXES),
        "closed_y": (KEYS, AXES), "closed_z": (STATES, AXES), "r_z_scaled": (STATES, STATES),
    }
    for kind, (names, inputs) in shapes.items():
        if kind not in d:
            continue
        results.extend(dict(**tag, matrix=kind, output=output, input=variable, value=d[kind][i,j])
                       for i,output in enumerate(names) for j,variable in enumerate(inputs))
    return results


def perturb_closed(problem, snapshot, p, axes, tag, theta, steps):
    vector = problem.model.get_nonlinear_vectors()[1]
    fits = []
    for step, axis, sign in product(steps, range(2), (-1, 1)):
        vector.set_val(snapshot)
        operating.set_boundary(problem, p)
        factors = np.asarray(theta)+np.eye(2)[axis]*sign*step
        r = operating.simulate(problem, p, tuple(factors), "phase53_closed", axes, step, AXES[axis], str(sign))
        keep = dict(**tag, step=step, axis=AXES[axis], sign=sign, valid=r["valid"], error=r.get("error", ""),
                    factor_eff=factors[0], factor_flow=factors[1])
        if r["valid"]:
            keep.update(dict(zip(KEYS, output_vector(problem))))
            keep.update({k: r[k] for k in ("off_design_s_Nc", "off_design_s_Wc", "off_design_s_eff",
                              "off_design_s_PR", "hpc_alphaMap", "HPC_mass_balance_lbm_s", "HPC_energy_balance_Btu_s")})
            keep.update({k: v for k,v in r.items() if k.endswith(("_cell", "_at_knot"))})
        fits.append(keep)
    return fits


def fixed_fd(problem, point, z, theta, d, tag):
    """Central finite differences at prescribed states against R_z, R_theta, h_z, h_theta."""
    vals = np.r_[z, theta]
    output = [*R_PATHS, *[f"{operating.POINT}.{p}" for _,p,_,_ in OUTPUTS]]
    n = len(z)
    analytic = np.block([[d["r_z"], d["r_theta"]], [d["h_z"], d["direct"]]])
    nom = read_vector(problem, output)
    orientation = np.r_[np.ones(n), [x[3] for x in OUTPUTS]]
    norm = np.r_[d["row_scale"], np.maximum(np.abs(nom[n:]), 1.)]
    snapshot = problem.model.get_nonlinear_vectors()[1].asarray(copy=True)
    records = []
    for relative_step, col in [(1e-4, k) for k in range(len(vals))] + [(5e-5, k) for k in (n,n+1)]:
        step = relative_step*abs(vals[col])
        ends = []
        error = ""
        for sign in (-1, 1):
            problem.model.get_nonlinear_vectors()[1].set_val(snapshot)
            perturbed = vals + np.eye(len(vals))[col]*sign*step
            point_conditions(problem, point, perturbed[:n], perturbed[n:])
            try:
                problem.run_model()
                ends.append(orientation*read_vector(problem, output))
            except (om.AnalysisError, FloatingPointError, ValueError, RuntimeError) as err:
                error = str(err).splitlines()[0]
                break
        finite = (ends[1]-ends[0])/(2*step) if not error else np.full(len(output), np.nan)
        rec = dict(**tag, input=(*STATES,*AXES)[col], step=step, relative_step=relative_step,
                   valid=not error, error=error)
        for k, key in enumerate([*STATES, *KEYS]):
            records.append(dict(**rec, output=key, type="closure" if k<n else "sensor_or_state",
                                analytic=analytic[k,col], central=finite[k], output_scale=norm[k],
                                normalized_abs_error=abs(finite[k]-analytic[k,col])*abs(vals[col])/norm[k]))
    return records


def run(repo, out, group, fd_points=None):
    out.mkdir(parents=True, exist_ok=True)
    rows, jac, condition, finite, open_checks, nominal_attempts, gate = [], [], [], [], [], [], []
    archives = operating.read_csv(PHASE1/"simulation_runs.csv")
    archived_base = {r["point"]: r for r in archives if r["phase"]=="nominal" and r["valid"]=="True"}
    closed = operating.setup(repo)
    prescribed = prescribed_problem(repo)
    axes = operating.map_axes(closed)
    reference = operating.simulate(closed, operating.BASE, (1.,1.), "nominal", axes)
    assert reference["valid"]
    outputs = closed.model.get_nonlinear_vectors()[1]
    seed, snapshot = operating.BASE, outputs.asarray(copy=True)
    try:
        for name in GROUPS[group]:
            begin = perf_counter()
            p = operating.POINTS[name]
            nominal = (dict(reference) if name=="REF"
                       else operating.find_nominal(closed, p, seed, snapshot, axes, nominal_attempts))
            assert nominal["valid"], (name, nominal)
            operating.check_design(nominal, reference)
            np.testing.assert_allclose(operating.signal_vector(nominal), operating.signal_vector(archived_base[name]),
                                       rtol=2e-8, atol=1e-7)
            seed, snapshot = p, outputs.asarray(copy=True)
            states = [("nominal", (1.,1.), nominal, (SMALL,))]
            for center, theta, active, steps in states + ([("degraded_interior", OFF_KNOT_FACTORS, None, (SMALL,.0001))]
                                                           if name=="REISE_M07" else []):
                tag = dict(point=name, center=center)
                if active is None:
                    outputs.set_val(snapshot)
                    active = operating.simulate(closed, p, theta, center, axes)
                    assert active["valid"]
                base_point = outputs.asarray(copy=True)
                z = read_vector(closed, [path.replace(".hold:", ".") for path in HOLD_PATHS])
                r = np.full(len(z), np.nan)
                analytic, errors = {}, {}
                # Solve and record the closed perturbations even if the analytic partition fails.
                if fd_points is None or name in fd_points:
                    finite.extend(perturb_closed(closed, base_point, p, axes, tag, theta, steps))
                outputs.set_val(base_point)
                operating.set_boundary(closed, p)
                for path, value in zip(FACTORS, theta):
                    closed.set_val(path,value)
                try:
                    analytic.update(closed_derivatives(closed))
                except (RuntimeError, om.AnalysisError, ValueError) as err:
                    errors["closed"] = str(err).splitlines()[0]
                try:
                    z, r, y = synchronize(closed, prescribed, p, theta)
                    analytic.update(derivatives(closed, prescribed, z, y))
                except (RuntimeError, om.AnalysisError, ValueError) as err:
                    errors["open"] = str(err).splitlines()[0]
                gate.append(dict(**tag, closed_analytic="closed" not in errors,
                                 prescribed_analytic="open" not in errors,
                                 closed_error=errors.get("closed", ""), prescribed_error=errors.get("open", "")))
                rows.append(dict(**nominal_row(closed, active, z, r), center=center))
                jac.extend(extract(analytic, tag))
                if "condition" in analytic:
                    for i, state in enumerate(STATES):
                        condition.append(dict(**tag, state=state, z_nominal=z[i], residual=r[i],
                                              residual_scale=analytic["row_scale"][i],
                                              scaled_Rz_condition=analytic["condition"], state_unit=STATE_UNITS[i],
                                              closure_unit=RESIDUAL_UNITS[i]))
                    if (name=="BODEN" or center=="degraded_interior") and "open" not in errors:
                        open_checks.extend(fixed_fd(prescribed, p, z, theta, analytic, tag))
                outputs.set_val(snapshot)
                operating.set_boundary(closed, p)
                for path, value in zip(FACTORS, (1.,1.)):
                    closed.set_val(path,value)
            for section, records in (("states",rows),("matrices",jac),("closure",condition),
                                      ("closed_endpoints",finite),("prescribed_fd",open_checks),("analytic_gate",gate)):
                emit(out/f"{section}_{group}.csv", records)
            print(f"{name}: verified nominal fingerprint and captured partials in {perf_counter()-begin:.1f} s", flush=True)
    finally:
        closed.cleanup()
        prescribed.cleanup()


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE/"run_phase53")
    cli.add_argument("--repo",type=Path,required=True)
    cli.add_argument("--group",choices=list(GROUPS),required=True)
    cli.add_argument("--fd-points", nargs="*", default=None, help="Reuse saved endpoints for omitted nominal cases.")
    args=cli.parse_args()
    # The dense SVD that formats OpenMDAO's singular-LU exception can take several minutes.
    # Preserve the failure and its system path without changing any solve or derivative.
    def short_failure(system, _matrix):
        return f"Singular linear factorization in {system.pathname}"
    with patch.object(om_direct, "format_singular_error", short_failure):
        run(args.repo,args.out,args.group,args.fd_points)
