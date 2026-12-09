"""Reproduce the HBTF pilot, check step stability, then run fixed operating points."""
import argparse
import csv
from dataclasses import dataclass
from importlib.metadata import version
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from openmdao.api import AnalysisError

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "b2_physics_feasibility"))
import run_hpc_sensitivity as ref

STEPS = (.001, .0025, .005, .01)
POINT = ref.POINT
SIGNALS = tuple(field[0] for field in ref.OBSERVED)
STANDARD_ATOL = 1e-8
TIGHT_ATOL = 1e-9
REPEAT_LIMIT = .01
STEP_LIMIT = .05
SIDED_LIMIT = .10

@dataclass(frozen=True)
class Point:
    name: str
    altitude_ft: float
    mach: float
    t4_degR: float
    rationale: str

    def boundary(self):
        return {"fc.alt": (self.altitude_ft, "ft"), "fc.MN": (self.mach, None),
                "fc.dTs": (0., "degR"), "T4_MAX": (self.t4_degR, "degR")}


BASE = Point("REF", 35000, .8, 2857, "Pilot und erster Full-Power-Punkt des offiziellen Beispiels")
CANDIDATES = (
    Point("BODEN", 0, .001, 2400, "Offizielle bodennahe Umgebung, niedrigerer Temperatur-Sollwert"),
    Point("START", 0, .2, 2857, "Offizielle Umgebung bei niedriger Höhe und hoher Last"),
    Point("STEIG_TIEF", 10000, .4, 2750, "Offizieller niedriger Steigflugpunkt mit hoher Teillast"),
    Point("STEIG_MITTEL", 20000, .6, 2857, "Offizieller mittlerer Steigflugpunkt bei hohem T4"),
    Point("STEIG_TEILLAST", 20000, .6, 2500, "Gleiche Umgebung wie STEIG_MITTEL bei niedrigerem T4"),
    Point("REISE_M07", 35000, .7, 2857, "Offizieller Reisepunkt, Mach-Vergleich mit REF"),
    Point("REISE_TEILLAST", 35000, .8, 2600, "Gleiche Umgebung wie REF bei niedrigerem T4"),
    Point("REISE_M07_TEIL", 35000, .7, 2700, "Gleiche Umgebung wie REISE_M07 bei moderat reduziertem T4"),
)
POINTS = {p.name: p for p in (BASE, *CANDIDATES)}


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def persist(path, rows):
    temporary = path.with_suffix(".tmp")
    ref.write_csv(temporary, rows)
    temporary.replace(path)


def setup(repo):
    original = ref.hbtf_source(repo)
    ref.BOUNDARY = BASE.boundary()
    return ref.setup(ref.with_multipliers(original)())


def set_boundary(prob, point):
    ref.BOUNDARY = point.boundary()
    for path, (value, units) in ref.BOUNDARY.items():
        prob.set_val(f"{POINT}.{path}", value, units=units)
    # This ancillary official point stays at PC=0.8, with the same flight environment.
    for path in ("fc.alt", "fc.MN", "fc.dTs"):
        value, units = ref.BOUNDARY[path]
        prob.set_val(f"OD_part_pwr.{path}", value, units=units)


def map_axes(prob):
    point = getattr(prob.model, POINT)
    return {
        f"{element}_{param['name']}": tuple(map(float, param["values"]))
        for element in ref.MAP_ELEMENTS
        for param in getattr(point, element).options["map_data"].param_data
    }


def brackets(row, axes):
    for name, grid in axes.items():
        # At a knot record the two possible adjacent intervals by also flagging the knot.
        x = row[name]
        i = min(max(int(np.searchsorted(grid, x, side="right") - 1), 0), len(grid)-2)
        row[f"{name}_cell"] = i
        row[f"{name}_at_knot"] = min(abs(x-k) for k in grid) <= 1e-8


def simulate(prob, point, factors, kind, axes, step=0., axis="", direction="", start="nominal"):
    e, w = factors
    row = ref.solve(prob, e, w, phase=kind)
    solver = getattr(prob.model, POINT).nonlinear_solver
    row.update(point=point.name, altitude_ft=point.altitude_ft, mach=point.mach,
               t4_command_degR=point.t4_degR, start=start, step=step, axis=axis, direction=direction,
               solver_atol=solver.options["atol"], iterations=solver._iter_count)
    if row["converged"]:
        row["HPC_shaft_power_hp"] = -ref.value(prob, f"{POINT}.hpc.power", "hp")
        row["HPC_stall_margin_SMN_pct"] = ref.value(prob, f"{POINT}.hpc.SMN")
        brackets(row, axes)
        record_values = np.asarray([row[s] for s in (*SIGNALS, "Fn_lbf", "HPC_shaft_power_hp")])
        row["finite_outputs_ok"] = bool(np.isfinite(record_values).all())
        row["valid"] = row["valid"] and row["finite_outputs_ok"]
        rejected = [k for k, v in row.items() if isinstance(v, (bool, np.bool_)) and (
            k.endswith("_ok") or k == "maps_within_grid") and not v]
        row["error"] = "; ".join(rejected)
    print(f"{point.name} {kind} e={e:.4f}, f={w:.4f} valid={row['valid']} {row.get('error', '')}", flush=True)
    return row


def check_design(row, nominal):
    if row["converged"]:
        keys = ("design_s_eff", "design_s_Wc", "design_s_PR", "design_s_Nc",
                "off_design_s_PR", "off_design_s_Nc")
        np.testing.assert_allclose([row[k] for k in keys], [nominal[k] for k in keys], rtol=1e-10, atol=1e-10)


def run_axes(prob, point, base_state, axes, steps, rows, out, kind, alt_starts=None):
    outputs = prob.model.get_nonlinear_vectors()[1]
    states = {}
    for step, axis, sign in product(steps, ("eff", "flow"), (-1, 1)):
        factors = (1 + sign * step, 1.) if axis == "eff" else (1., 1 + sign * step)
        alternate = alt_starts.get((axis, -sign)) if alt_starts is not None else None
        outputs.set_val(base_state if alternate is None else alternate)
        row = simulate(prob, point, factors, kind, axes, step, axis, str(sign),
                       "nominal" if alternate is None else "opposite_solution")
        check_design(row, rows[0])
        if row["valid"]:
            states[(axis, sign)] = outputs.asarray(copy=True)
        rows.append(row)
        persist(out, rows)
    return states


def signal_vector(row):
    return np.array([float(row[s]) for s in SIGNALS])


def jacobian(rows, base, step):
    nominal = signal_vector(base)
    cases = {(r["axis"], str(r["direction"])): r for r in rows if float(r["step"]) == step and
             str(r["valid"]) == "True"}
    if len(cases) != 4:
        return None
    negative = np.column_stack([(nominal - signal_vector(cases[(axis, "-1")]))/step/abs(nominal)
                                for axis in ("eff", "flow")])
    positive = np.column_stack([(signal_vector(cases[(axis, "1")]) - nominal)/step/abs(nominal)
                                for axis in ("eff", "flow")])
    return {"central": (negative + positive)/2, "minus": negative, "plus": positive}


def measures(j):
    sv = np.linalg.svd(j, compute_uv=False)
    norms = np.linalg.norm(j, axis=0)
    return {
        "sigma_max": sv[0], "sigma_min": sv[1], "rank": int(np.linalg.matrix_rank(j)),
        "condition_2": sv[0]/sv[1] if sv[1] else float("inf"),
        "cosine": (j[:,0] @ j[:,1]) / np.prod(norms) if np.prod(norms) else float("nan"),
        "eff_norm": norms[0], "flow_norm": norms[1]
    }


def relative_diff(x, reference):
    return np.linalg.norm(x-reference, axis=0) / np.maximum(np.linalg.norm(reference, axis=0), 1e-14)


def report_steps(rows, axes, out):
    original = rows[0]
    std = [r for r in rows if r["phase"] == "step"]
    snapshots = {h: jacobian(std, original, h) for h in STEPS}
    smallest = snapshots[STEPS[0]]
    if smallest is None:
        raise RuntimeError("The nominal Jacobian fails the smallest-step run checks.")
    comparisons = []
    for h, matrices in snapshots.items():
        if matrices is None:
            comparisons.append({"kind": "standard", "step": h, "valid": False})
            continue
        asym = relative_diff(matrices["minus"], matrices["central"]) * 2
        for scheme, j in matrices.items():
            drift = relative_diff(j, smallest[scheme])
            comparisons.append(dict(kind="standard", step=h, valid=True, scheme=scheme, **measures(j),
                                    drift_eff=drift[0], drift_flow=drift[1], asym_eff=asym[0], asym_flow=asym[1],
                                    **{f"{q}_{t}": j[i,k] for i,q in enumerate(SIGNALS)
                                       for k,t in enumerate(("eff", "flow"))}))
    for phase in ("tight", "alternate"):
        ref_row = next((r for r in rows if r["phase"] == ("tight_nominal" if phase == "tight" else "nominal")), None)
        control = jacobian([r for r in rows if r["phase"] == phase], ref_row, STEPS[0]) if ref_row else None
        if control is None:
            comparisons.append({"kind": phase, "step": STEPS[0], "valid": False})
            continue
        for scheme, j in control.items():
            drift = relative_diff(j, smallest[scheme])
            comparisons.append(dict(kind=phase, step=STEPS[0], valid=True, scheme=scheme, **measures(j),
                                    drift_eff=drift[0], drift_flow=drift[1],
                                    **{f"{q}_{t}": j[i,k] for i,q in enumerate(SIGNALS)
                                       for k,t in enumerate(("eff", "flow"))}))
    persist(out / "jacobian_step_convergence.csv", comparisons)
    (out / "map_axes.json").write_text(json.dumps(axes, indent=2)+"\n")
    central = [r for r in comparisons if r.get("scheme") == "central"]
    alternative = [r for r in central if r["kind"] in ("tight", "alternate")]
    rival = next((r for r in central if r["kind"]=="standard" and r["step"]==STEPS[1]), None)
    convergence = rival is not None and max(rival["drift_eff"], rival["drift_flow"]) <= STEP_LIMIT
    repeat = len(alternative) == 2 and max(max(r["drift_eff"], r["drift_flow"]) for r in alternative) <= REPEAT_LIMIT
    asym = relative_diff(smallest["minus"], smallest["central"]) * 2
    stable = bool(convergence and repeat)
    status = {
        "selected_step": STEPS[0], "small_step_drift_gate": STEP_LIMIT,
        "repeat_drift_gate": REPEAT_LIMIT, "sidedness_limit": SIDED_LIMIT,
        "central_step_stable": stable, "repeat_solutions_stable": bool(repeat),
        "one_sided_asym_at_smallest": asym.tolist(),
        "differentiability_supported": bool(stable and asym.max() <= SIDED_LIMIT),
        "interpretation": "central secant and separate directional slopes" if stable else
                          "unstable derivative: nominal screening only",
    }
    (out / "stability_gate.json").write_text(json.dumps(status, indent=2)+"\n")
    print(status, flush=True)


def run_base(repo, out):
    prob = setup(repo)
    axes = map_axes(prob)
    path = out / "reference_runs.csv"
    set_boundary(prob, BASE)
    old = read_csv(ROOT / "b2_physics_feasibility" / "sensitivity_runs.csv")
    base = simulate(prob, BASE, (1.,1.), "nominal", axes, start="official_guesses")
    if not base["valid"]:
        persist(path, [base])
        raise RuntimeError("The official reference point was not reproduced.")
    np.testing.assert_allclose(signal_vector(base), signal_vector(old[0]), atol=1e-9, rtol=1e-9)
    outputs = prob.model.get_nonlinear_vectors()[1]
    nominal_state = outputs.asarray(copy=True)
    rows = [base]
    persist(path, rows)
    # Preserve the smallest-step endpoint states for the independent initial-guess check.
    states = run_axes(prob, BASE, nominal_state, axes, (STEPS[0],), rows, path, "step")
    run_axes(prob, BASE, nominal_state, axes, STEPS[1:], rows, path, "step")
    run_axes(prob, BASE, nominal_state, axes, (STEPS[0],), rows, path, "alternate", states)
    solver = getattr(prob.model, POINT).nonlinear_solver
    solver.options["atol"] = TIGHT_ATOL
    outputs.set_val(nominal_state)
    tight_base = simulate(prob, BASE, (1.,1.), "tight_nominal", axes)
    rows.append(tight_base)
    persist(path, rows)
    if tight_base["valid"]:
        run_axes(prob, BASE, outputs.asarray(copy=True), axes, (STEPS[0],), rows, path, "tight")
    report_steps(rows, axes, out)
    prob.cleanup()



def find_nominal(prob, point, seed, seed_state, axes, rows):
    outputs = prob.model.get_nonlinear_vectors()[1]
    outputs.set_val(seed_state)
    set_boundary(prob, point)
    direct = simulate(prob, point, (1.,1.), "nominal", axes, start=seed.name)
    rows.append(direct)
    if direct["valid"] or (direct["converged"] and direct["solver_residual_ok"]):
        return direct
    # Match the official example's progression through conditions. Record all waypoints.
    direct["phase"] = "nominal_failed_attempt"
    outputs.set_val(seed_state)
    for fraction in (.25, .50, .75, 1.):
        waypoint = Point(
            point.name if fraction == 1. else f"{point.name}_ramp_{fraction:.2f}",
            seed.altitude_ft+fraction*(point.altitude_ft-seed.altitude_ft),
            seed.mach+fraction*(point.mach-seed.mach),
            seed.t4_degR+fraction*(point.t4_degR-seed.t4_degR), ""
        )
        set_boundary(prob, waypoint)
        row = simulate(prob, waypoint, (1.,1.), "nominal" if fraction == 1. else "continuation",
                       axes, start=seed.name)
        rows.append(row)
        if not row["converged"]:
            if fraction != 1.:
                failed = dict(point=point.name, phase="nominal", converged=False, valid=False,
                              factor_eff=1., factor_flow=1., altitude_ft=point.altitude_ft,
                              mach=point.mach, t4_command_degR=point.t4_degR,
                              error=f"Continuation failed at {waypoint.name}: {row.get('error', '')}")
                rows.append(failed)
                return failed
            break
    return row


def add_degradations(prob, point, fixed_design, nominal_state, axes, rows, path,
                     existing=()):
    outputs = prob.model.get_nonlinear_vectors()[1]
    present = set(existing)
    for reduction in (.01, .03):
        for factor_e, factor_f in ((1.-reduction, 1.), (1., 1.-reduction),
                                   (1.-reduction, 1.-reduction)):
            if (factor_e, factor_f) in present:
                continue
            outputs.set_val(nominal_state)
            row = simulate(prob, point, (factor_e, factor_f), "degradation", axes)
            check_design(row, fixed_design)
            rows.append(row)
            persist(path, rows)


def run_points(repo, out, group):
    status = json.loads((out / "stability_gate.json").read_text())
    if not status["central_step_stable"]:
        raise RuntimeError("The reference central-difference stability gate has not passed.")
    prob = setup(repo)
    axes = map_axes(prob)
    path = out / f"point_runs_{group}.csv"
    reference = simulate(prob, BASE, (1.,1.), "nominal", axes, start="official_guesses")
    if not reference["valid"]:
        raise RuntimeError("The worker did not reproduce the reference point.")
    existing = read_csv(out/"reference_runs.csv")
    np.testing.assert_allclose(signal_vector(reference), signal_vector(existing[0]), atol=1e-9, rtol=1e-9)
    outputs = prob.model.get_nonlinear_vectors()[1]
    seed, seed_state = BASE, outputs.asarray(copy=True)
    rows = []
    step = status["selected_step"]
    plans = {
        "A": ("REISE_M07", "REISE_M07_TEIL", "REISE_TEILLAST", "STEIG_TEILLAST"),
        "B": ("STEIG_MITTEL", "STEIG_TIEF", "START", "BODEN"),
    }
    if group == "A":
        if path.exists():
            rows.extend(r for r in read_csv(path) if r["point"] == "REF" and
                        r["phase"] == "degradation" and r["valid"] == "True")
        completed = {(float(r["factor_eff"]), float(r["factor_flow"])) for r in rows}
        add_degradations(prob, BASE, reference, seed_state, axes, rows, path,
                         existing={(.99,1.),(1.,.99), *completed})
    for name in plans[group]:
        point = POINTS[name]
        nominal = find_nominal(prob, point, seed, seed_state, axes, rows)
        persist(path, rows)
        check_design(nominal, reference)
        if not nominal["valid"]:
            continue
        seed, seed_state = point, outputs.asarray(copy=True)
        local = [nominal]
        scratch = out / f"step_{point.name}.csv"
        run_axes(prob, point, seed_state, axes, (step,), local, scratch, "step")
        rows.extend(local[1:])
        persist(path, rows)
        add_degradations(prob, point, reference, seed_state, axes, rows, path)
        scratch.unlink()
    prob.cleanup()


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=ROOT / "b2_pycycle" / "upstream-pycycle")
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--phase", choices=("reference", "A", "B"), default="reference")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.phase == "reference":
        run_base(args.repo.resolve(), args.out.resolve())
    else:
        run_points(args.repo.resolve(), args.out.resolve(), args.phase)


if __name__ == "__main__":
    cli()
