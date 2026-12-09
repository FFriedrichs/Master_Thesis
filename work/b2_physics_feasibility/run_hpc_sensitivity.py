"""Local two-factor HPC experiment using an unmodified official pyCycle HBTF."""
import argparse
import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import openmdao.api as om
from pycycle.constants import BTU_s2HP

POINT = "OD_full_pwr"
POINTS = ("DESIGN", POINT, "OD_part_pwr")
TAG = "4.4.0"
COMMIT = "867f1d6acb340d5a9840ce5a53345aa8893ce133"
FACTORS = (1.0, .99, .97)
STEP = .005
RESIDUAL_LIMIT = 1e-6
MASS_LIMIT = 1e-7
ENERGY_LIMIT = 1e-5
SHAFT_LIMIT = 1e-4
BLEEDS = ("cool1", "cool2", "cust")
MAP_ELEMENTS = ("fan", "lpc", "hpc", "hpt", "lpt")
OBSERVED = (
    ("T24_degR", "lpc.Fl_O:tot:T", "degR"),
    ("T30_degR", "hpc.Fl_O:tot:T", "degR"),
    ("T48_degR", "hpt.Fl_O:tot:T", "degR"),
    ("P24_psia", "lpc.Fl_O:tot:P", "psi"),
    ("Ps30_psia", "hpc.Fl_O:stat:P", "psi"),
    ("Nc_rpm", "balance.hp_Nmech", "rpm"),
    ("Wf_lbm_s", "burner.Wfuel", "lbm/s"),
)
MODEL_OUTPUTS = (
    ("hpc_Tt_in_degR", "duct6.Fl_O:tot:T", "degR"),
    ("hpc_Pt_in_psia", "duct6.Fl_O:tot:P", "psi"),
    ("Pt30_psia", "hpc.Fl_O:tot:P", "psi"),
    ("hpc_Wc_lbm_s", "hpc.Wc", "lbm/s"),
    ("hpc_W_in_lbm_s", "duct6.Fl_O:stat:W", "lbm/s"),
    ("hpc_eff", "hpc.eff", None),
    ("hpc_PR", "hpc.PR", None),
    ("Fn_lbf", "perf.Fn", "lbf"),
    ("T4_degR", "burner.Fl_O:tot:T", "degR"),
)
DESIGN_INPUTS = {
    "fan.PR": (1.685, None), "fan.eff": (.8948, None),
    "lpc.PR": (1.935, None), "lpc.eff": (.9243, None),
    "hpc.PR": (9.369, None), "hpc.eff": (.8707, None),
    "hpt.eff": (.8888, None), "lpt.eff": (.8996, None),
    "fc.alt": (35000., "ft"), "fc.MN": (.8, None),
    "T4_MAX": (2857., "degR"), "Fn_DES": (5900., "lbf"),
}
BOUNDARY = {"fc.alt": (35000., "ft"), "fc.MN": (.8, None),
            "fc.dTs": (0., "degR"), "T4_MAX": (2857., "degR")}


def value(prob, name, units=None):
    return float(np.asarray(prob.get_val(name, units=units)).item())


def hbtf_source(path):
    head = subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    if head != COMMIT:
        raise ValueError(f"Expected pyCycle tag {TAG}, found {head}.")
    subprocess.run(["git", "-C", str(path), "diff", "--quiet", "HEAD", "--", "example_cycles", "pycycle"],
                   check=True)
    sys.path.insert(0, str(path / "example_cycles"))
    from high_bypass_turbofan import MPhbtf
    return MPhbtf


def with_multipliers(original):
    class HighBypassWithHpcFactors(original):
        def setup(self):
            super().setup()
            self.add_subsystem("hpc_factors", om.ExecComp(
                ["eff_scaled = eff_nominal * factor_eff", "flow_scaled = flow_nominal * factor_flow"],
                factor_eff=1., factor_flow=1.))
            self.connect("DESIGN.hpc.s_eff", "hpc_factors.eff_nominal")
            self.connect("DESIGN.hpc.s_Wc", "hpc_factors.flow_nominal")
            self.connect("hpc_factors.eff_scaled", f"{POINT}.hpc.s_eff")
            self.connect("hpc_factors.flow_scaled", f"{POINT}.hpc.s_Wc")
            self.set_order(["DESIGN", "hpc_factors", POINT, "OD_part_pwr"])

        def configure(self):
            # Skip only these two default connections. Preserve the part-power reference.
            hpc = self.DESIGN.hpc
            replaced = {("s_eff", "s_eff"), ("s_Wc", "s_Wc")}
            connections = hpc.default_des_od_conns
            if not replaced.issubset(connections):
                raise ValueError("Unexpected HPC design-to-off-design connections.")
            hpc.default_des_od_conns = [c for c in connections if c not in replaced]
            try:
                super().configure()
            finally:
                hpc.default_des_od_conns = connections
            for source, target in sorted(replaced):
                self.connect(f"DESIGN.hpc.{source}", f"OD_part_pwr.hpc.{target}")

    return HighBypassWithHpcFactors


def setup(model):
    prob = om.Problem(model=model, reports=False)
    prob.setup()
    for path, (v, units) in DESIGN_INPUTS.items():
        prob.set_val(f"DESIGN.{path}", v, units=units)
    for path, (v, units) in BOUNDARY.items():
        prob.set_val(f"{POINT}.{path}", v, units=units)
    prob.set_val("OD_part_pwr.PC", .8)

    # Reuse the initial guesses of the official driver's first sweep point.
    for path, v in {
        "balance.FAR": .025, "balance.W": 100., "balance.lpt_PR": 4., "balance.hpt_PR": 3.,
        "fc.balance.Pt": 5.2, "fc.balance.Tt": 440.,
    }.items():
        prob.set_val(f"DESIGN.{path}", v)
    for point in (POINT, "OD_part_pwr"):
        for path, v in {
            "balance.FAR": .02467, "balance.W": 300., "balance.BPR": 5.105,
            "balance.lp_Nmech": 5000., "balance.hp_Nmech": 15000., "hpt.PR": 3., "lpt.PR": 4.,
            "fan.map.RlineMap": 2., "lpc.map.RlineMap": 2., "hpc.map.RlineMap": 2.,
        }.items():
            prob.set_val(f"{point}.{path}", v)

    prob.final_setup()
    prob.set_solver_print(level=-1)
    for point in POINTS:
        getattr(prob.model, point).nonlinear_solver.options["err_on_non_converge"] = True
    return prob


def map_diagnostics(prob):
    diagnostics = {}
    point = getattr(prob.model, POINT)
    for element_name in MAP_ELEMENTS:
        element = getattr(point, element_name)
        for parameter in element.options["map_data"].param_data:
            name = parameter["name"]
            p = value(prob, f"{POINT}.{element_name}.map.{name}")
            key = f"{element_name}_{name}"
            lower, upper = [float(f(parameter["values"])) for f in (np.min, np.max)]
            diagnostics.update({key: p, f"{key}_min": lower, f"{key}_max": upper,
                                f"{key}_inside": lower-1e-9 <= p <= upper+1e-9})
    return diagnostics


def observe(prob):
    prob.model.run_apply_nonlinear()
    result = {key: value(prob, f"{POINT}.{var}", units) for key, var, units in OBSERVED + MODEL_OUTPUTS}
    for point in POINTS:
        system = getattr(prob.model, point)
        result[f"{point}_residual_norm"] = float(system.get_nonlinear_vectors()[2].get_norm())

    def hpc(attr, units=None):
        return value(prob, f"{POINT}.hpc.{attr}", units)

    w_in = result["hpc_W_in_lbm_s"]
    w_out = hpc("Fl_O:stat:W", "lbm/s")
    h_in = value(prob, f"{POINT}.duct6.Fl_O:tot:h", "Btu/lbm")
    h_out = hpc("Fl_O:tot:h", "Btu/lbm")
    bleed_pairs = [(hpc(f"{b}:stat:W", "lbm/s"), hpc(f"{b}:tot:h", "Btu/lbm")) for b in BLEEDS]
    result.update({
        "HPC_mass_balance_lbm_s": w_in - w_out - sum(mass for mass, _ in bleed_pairs),
        "HPC_energy_balance_Btu_s": w_out*h_out + sum(mass*h for mass, h in bleed_pairs)
        - w_in*h_in + hpc("power", "hp")/BTU_s2HP,
        "HP_shaft_power_balance_hp": value(prob, f"{POINT}.hp_shaft.pwr_net", "hp"),
        "LP_shaft_power_balance_hp": value(prob, f"{POINT}.lp_shaft.pwr_net", "hp"),
    })

    for path, (expected, units) in BOUNDARY.items():
        obtained = value(prob, f"{POINT}.{path}", units)
        if not np.isclose(obtained, expected, rtol=0, atol=1e-8):
            raise ValueError(f"Boundary {path} changed: {obtained}")
        result[path] = obtained
    for scalar in ("s_eff", "s_Wc", "s_PR", "s_Nc"):
        result[f"design_{scalar}"] = value(prob, f"DESIGN.hpc.{scalar}")
        result[f"off_design_{scalar}"] = hpc(scalar)
    result.update(map_diagnostics(prob))
    return result


def gates(result):
    tests = {
        "solver_residual_ok": all(result[f"{p}_residual_norm"] <= RESIDUAL_LIMIT for p in POINTS),
        "physical_hpc_eff_ok": 0. < result["hpc_eff"] <= 1.,
        "mass_conservation_ok": abs(result["HPC_mass_balance_lbm_s"]) < MASS_LIMIT,
        "energy_conservation_ok": abs(result["HPC_energy_balance_Btu_s"]) < ENERGY_LIMIT,
        "shaft_powers_ok": max(abs(result[f"{side}_shaft_power_balance_hp"]) for side in ("HP", "LP")) < SHAFT_LIMIT,
        "maps_within_grid": all(v for k, v in result.items() if k.endswith("_inside")),
        "commanded_T4_ok": abs(result["T4_degR"] - BOUNDARY["T4_MAX"][0]) < 1e-6,
        "positive_outputs_ok": all(result[k] > 0. for k, _, _ in OBSERVED + MODEL_OUTPUTS)
    }
    return dict(tests, valid=all(tests.values()))


def solve(prob, e=1., w=1., phase="grid", perturb=True):
    row = {"phase": phase, "factor_eff": e, "factor_flow": w, "converged": False}
    if perturb:
        prob.set_val("hpc_factors.factor_eff", e)
        prob.set_val("hpc_factors.factor_flow", w)
    try:
        prob.run_model()
    except (om.AnalysisError, FloatingPointError, ValueError) as err:
        return dict(row, valid=False, error=str(err))
    row["converged"] = True
    row.update(observe(prob))
    applied = {"eff_applied": row["off_design_s_eff"] / row["design_s_eff"],
               "flow_applied": row["off_design_s_Wc"] / row["design_s_Wc"]}
    np.testing.assert_allclose(list(applied.values()), [e, w], rtol=0, atol=1e-12)
    return dict(row, **applied, **gates(row))


def write_csv(path, rows):
    fields = list(dict.fromkeys(f for row in rows for f in row))
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def sensitivity(rows, out):
    cases = {(r["factor_eff"], r["factor_flow"]): r for r in rows if r["valid"]}
    base = cases[(1., 1.)]
    analysis = []
    profiles = OBSERVED + MODEL_OUTPUTS
    for key, variable, units in profiles:
        deriv = np.array([(cases[plus][key] - cases[minus][key])/(2*STEP)
                          for minus, plus in (((1-STEP,1.),(1+STEP,1.)), ((1.,1-STEP),(1.,1+STEP)))])
        norm = deriv / abs(base[key])
        neg1 = np.array([cases[.99,1.][key], cases[1.,.99][key]]) - base[key]
        neg3 = np.array([cases[.97,1.][key], cases[1.,.97][key]]) - base[key]
        analysis.append({"output": key, "variable": variable, "unit": units or "1", "nominal": base[key],
                         "ds05_sensor_analog": key in {t[0] for t in OBSERVED},
                         "central_step": STEP, "d_output_d_eff_factor": deriv[0],
                         "d_output_d_flow_factor": deriv[1],
                         "relative_d_output_d_eff_factor": norm[0], "relative_d_output_d_flow_factor": norm[1],
                         "eff_minus_1pct_actual_pct": 100*neg1[0]/base[key],
                         "flow_minus_1pct_actual_pct": 100*neg1[1]/base[key],
                         "eff_minus_1pct_linear_pct": -norm[0],
                         "flow_minus_1pct_linear_pct": -norm[1],
                         "eff_minus_3pct_actual_pct": 100*neg3[0]/base[key],
                         "flow_minus_3pct_actual_pct": 100*neg3[1]/base[key],
                         "eff_minus_3pct_linear_pct": -3*norm[0],
                         "flow_minus_3pct_linear_pct": -3*norm[1]})
    write_csv(out / "jacobian.csv", analysis)

    diagnostics = {}
    for kind, selection in (("ds05_analogs", [a for a in analysis if a["ds05_sensor_analog"]]),
                             ("all_outputs", analysis)):
        jac = np.array([[a["relative_d_output_d_eff_factor"], a["relative_d_output_d_flow_factor"]]
                        for a in selection])
        actual = np.array([[a[f"{t}_minus_{amount}pct_actual_pct"] for t in ("eff", "flow")]
                           for amount in (1, 3) for a in selection]).reshape(2, len(selection), 2)
        estimated = np.array([-jac, -3*jac])
        mixed = np.array([[(cases[e,w][a["output"]]-base[a["output"]])/base[a["output"]]
                           for a in selection] for e,w in product(FACTORS[1:], repeat=2)])
        mix_predicted = np.array([jac@np.array([e-1.,w-1.]) for e,w in product(FACTORS[1:], repeat=2)])
        sing = np.linalg.svd(jac, compute_uv=False)
        diagnostics[kind] = {
            "outputs": [a["output"] for a in selection],
            "singular_values": sing.tolist(),
            "rank": int(np.linalg.matrix_rank(jac)),
            "cosine": float((jac[:,0]@jac[:,1])/np.prod(np.linalg.norm(jac, axis=0))),
            "condition_2": float(sing[0] / sing[-1]),
            "relative_vector_linearization_errors_pct_at_1pct_3pct": (
                100*np.linalg.norm(actual-estimated, axis=1)/np.linalg.norm(actual, axis=1)).tolist(),
            "mixed_grid_relative_vector_linearization_error_pct": (
                100*np.linalg.norm(mixed-mix_predicted, axis=1)/np.linalg.norm(mixed,axis=1)).tolist()
        }
    (out / "sensitivity_diagnostics.json").write_text(json.dumps(diagnostics, indent=2, allow_nan=False)+"\n")
    plot(analysis, out)


def plot(analysis, out):
    import matplotlib.pyplot as plt

    analogs = [a for a in analysis if a["ds05_sensor_analog"]]
    y = np.arange(len(analogs))
    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    for t, pos, color, label in (("eff", -.18, "#216e94", "−1 % Effizienz-Skalierung"),
                                  ("flow", .18, "#a85d36", "−1 % Flow-Capacity-Skalierung")):
        ax.barh(y+pos, [a[f"{t}_minus_1pct_linear_pct"] for a in analogs],
                height=.33, color=color, label=label)
    ax.axvline(0, color="#243741", lw=.9)
    ax.set(yticks=y, yticklabels=[a["output"].split("_", 1)[0] for a in analogs],
           xlabel="Lokale Änderung gegenüber dem Nominalwert (%)",
           title="Linearisierte Sensorantworten am festen Off-Design-Punkt")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=.2)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=2, frameon=False)
    fig.savefig(out / "sensor_response.png", dpi=180)
    plt.close(fig)


def run(repo, out):
    out.mkdir(parents=True, exist_ok=True)
    original = hbtf_source(repo)
    untouched_prob = setup(original())
    untouched = solve(untouched_prob, phase="official_hbtf_nominal", perturb=False)
    write_csv(out / "official_hbtf_nominal.csv", [untouched])
    if not untouched["valid"]:
        raise RuntimeError(f"Official nominal HBTF fails checks: {untouched}")
    untouched_prob.cleanup()

    prob = setup(with_multipliers(original)())
    nominal = solve(prob)
    if not nominal["valid"]:
        raise RuntimeError(f"Modified nominal HBTF fails checks: {nominal}")
    keys = [f[0] for f in OBSERVED + MODEL_OUTPUTS]
    np.testing.assert_allclose([nominal[k] for k in keys], [untouched[k] for k in keys], rtol=1e-10, atol=1e-10)
    outputs = prob.model.get_nonlinear_vectors()[1]
    nominal_state = outputs.asarray(copy=True)
    rows = [nominal]
    axis_checks = ((.99, 1.), (1., .99))
    grid = tuple(pair for pair in product(FACTORS, repeat=2) if pair not in ((1., 1.), *axis_checks))
    cases = [(e, w, "grid") for e, w in (*axis_checks, *grid)]
    cases.extend([(1-STEP, 1., "central"), (1+STEP, 1., "central"),
                  (1., 1-STEP, "central"), (1., 1+STEP, "central")])
    for e, w, phase in cases:
        outputs.set_val(nominal_state)
        row = solve(prob, e, w, phase)
        if row["converged"]:
            for fixed in ("design_s_eff", "design_s_Wc", "off_design_s_PR", "off_design_s_Nc"):
                np.testing.assert_allclose(row[fixed], nominal[fixed], rtol=1e-10, atol=1e-10)
        rows.append(row)
        print(f"{phase} Eff={e:.3f} Flow={w:.3f}: converged={row['converged']} valid={row['valid']}", flush=True)
        if (e, w) in axis_checks and not row["valid"]:
            write_csv(out / "sensitivity_runs.csv", rows)
            raise RuntimeError(f"Single-factor qualification failed for {(e, w)}.")

    write_csv(out / "sensitivity_runs.csv", rows)
    if not all(row["valid"] for row in rows):
        raise RuntimeError("At least one run failed. Invalid cases are preserved in sensitivity_runs.csv.")
    sensitivity(rows, out)
    record = {
        "upstream_commit": COMMIT, "driver_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "point": POINT, "outer_boundary": BOUNDARY, "factors": FACTORS, "central_step": STEP,
        "energy_balance_limit_Btu_s": ENERGY_LIMIT, "mass_balance_limit_lbm_s": MASS_LIMIT,
        "shaft_balance_limit_hp": SHAFT_LIMIT, "residual_limit": RESIDUAL_LIMIT,
        "nominal_baseline_verified": True,
        "normalization": "Jacobian rows divided by absolute nominal output; no measurement noise assumed"
    }
    (out / "experiment_config.json").write_text(json.dumps(record, indent=2)+"\n")
    prob.cleanup()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    run(args.repo.resolve(), args.out.resolve())
