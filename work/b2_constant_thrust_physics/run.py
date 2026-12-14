"""Paired HBTF equilibria. Use the original FAR balances for both constraints."""

import argparse
import sys
from dataclasses import replace
from importlib.metadata import version
from itertools import product
from pathlib import Path
from unittest.mock import patch

import numpy as np
from openmdao.solvers.linear import direct
from pycycle.constants import BTU_s2HP

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "b2_physical_sensitivity_model"
sys.path.insert(0, str(OLD))
import equilibrium as eq
from run_controls import GROUPS, emit

op, ref, P = eq.operating, eq.REF, eq.P
ENERGY = [
    "T4_degR",
    "Wf_lbm_s",
    "TSFC_lbm_h_lbf",
    "HPC_shaft_power_hp",
    "HPT_power_hp",
    "Nc_rpm",
    "hpc_PR",
    "hpc_eff",
    "hpc_W_in_lbm_s",
]
EXTRA = [
    ("TSFC_lbm_h_lbf", "perf.TSFC"),
    ("Pt4_psia", "burner.Fl_O:tot:P"),
    ("Pt48_psia", "hpt.Fl_O:tot:P"),
    ("T5_degR", "lpt.Fl_O:tot:T"),
    ("Pt5_psia", "lpt.Fl_O:tot:P"),
    ("LPT_hp", "lpt.power"),
]
paths = {k: (f"{P}.{path}", sign) for k, path, _, sign in eq.OUTPUTS}
paths.update({k: (f"{P}.{path}", 1) for k, path in EXTRA})
Y = (
    ENERGY
    + [
        "Fn_lbf",
        "T24_degR",
        "P24_psia",
        "hpc_Tt_in_degR",
        "hpc_Pt_in_psia",
        "T30_degR",
        "Pt30_psia",
        "Ps30_psia",
        "T48_degR",
    ]
    + [k for k, _ in EXTRA[1:]]
)
YP, SIG = zip(*(paths[k] for k in Y), strict=True)
F = Y.index("Fn_lbf")
AX = ["eff", "flow"]
STEPS = [0.001, 0.00025]


def thrust_problem(repo):
    original = ref.hbtf_source(repo)
    module = sys.modules[original.__module__]

    class ThrustPoint(module.HBTF):
        def setup(self):
            if self.pathname == P:
                self.options["throttle_mode"] = "percent_thrust"
            super().setup()

    ref.BOUNDARY = op.BASE.boundary()
    ref.BOUNDARY.pop("T4_MAX")
    with patch.object(module, "HBTF", ThrustPoint):
        prob = ref.setup(ref.with_multipliers(original)())
    prob.set_val(P + ".PC", 1.0)
    return prob


def at_thrust(prob, point, target):
    ref.BOUNDARY = point.boundary()
    ref.BOUNDARY.pop("T4_MAX")
    for path, (val, units) in ref.BOUNDARY.items():
        for name in (P, "OD_part_pwr"):
            prob.set_val(name + "." + path, val, units=units)
    prob.set_val(P + ".Fn_max", target, units="lbf")
    prob.set_val(P + ".PC", 1.0)


def capture(prob, point, mode, case, theta, axes, target, reference):
    if mode == "Fn":
        at_thrust(prob, point, target)
    else:
        op.set_boundary(prob, point)
    for path, x in zip(eq.FACTORS, theta, strict=True):
        prob.set_val(path, x)
    r = dict(
        point=point.name,
        mode=mode,
        case=case,
        alt_ft=point.altitude_ft,
        Mach=point.mach,
        eff=theta[0],
        flow=theta[1],
        required_lbf=target,
        converged=False,
        valid=False,
    )
    try:
        prob.run_model()
    except (RuntimeError, ValueError, FloatingPointError) as err:
        return dict(r, error=str(err).splitlines()[0])
    r.update(ref.observe(prob))
    r["converged"] = True

    def v(path, u=None):
        return ref.value(prob, P + "." + path, u)

    r.update(zip(eq.STATES, eq.read_vector(prob, eq.STATE_PATHS), strict=True))
    r.update(zip(Y, eq.read_vector(prob, YP) * SIG, strict=True))
    r.update(
        iterations=getattr(prob.model, P).nonlinear_solver._iter_count,
        cmd_R=point.t4_degR if mode == "T4" else None,
        delta_F_lbf=r["Fn_lbf"] - target,
        above_2857=r["T4_degR"] > 2857.000001,
        fuel_h_Btu_lbm=v("burner.mix_fuel.mix:h", "Btu/lbm"),
        net_mass_lbm_s=r["W"]
        + r["Wf_lbm_s"]
        - sum(
            v(s + ":stat:W", "lbm/s")
            for s in ["duct13.Fl_O", "duct15.Fl_O", "hpc.cust", "byp_bld.bypBld"]
        ),
        HP_components_hp=r["HPT_power_hp"] - r["HPC_shaft_power_hp"] - 250.0,
        LP_components_hp=r["LPT_hp"] + v("fan.power") + v("lpc.power"),
        V0_ft_s=v("fc.Fl_O:stat:V", "ft/s"),
    )

    def flux(stream):
        return v(stream + ":stat:W", "lbm/s") * v(stream + ":tot:h", "Btu/lbm")

    r["burner_Btu_s"] = (
        flux("burner.Fl_O") - flux("bld3.Fl_O") - r["Wf_lbm_s"] * r["fuel_h_Btu_lbm"]
    )
    for turb, src, bleeds in [
        ("hpt", "burner", ["bld3.cool3", "bld3.cool4"]),
        ("lpt", "duct11", ["hpc.cool1", "hpc.cool2"]),
    ]:
        r[turb + "_Btu_s"] = (
            flux(src + ".Fl_O")
            + sum(map(flux, bleeds))
            - flux(turb + ".Fl_O")
            - v(turb + ".power", "hp") / BTU_s2HP
        )
    for el in ref.MAP_ELEMENTS:
        r[el + "_eta"] = v(el + ".eff")
        if el in ("fan", "lpc", "hpc"):
            r[el + "_SMN"] = v(el + ".SMN")
    op.brackets(r, axes)
    tests = ref.gates(r) if mode == "T4" else None
    if mode == "Fn":
        # Reuse the legacy gates except the unused T4 command test.
        with patch.dict(ref.BOUNDARY, T4_MAX=(point.t4_degR, "degR")):
            tests = ref.gates(r)
        tests.pop("commanded_T4_ok")
    tests.pop("valid")
    tests.update(
        thrust=mode != "Fn" or abs(r["delta_F_lbf"]) <= 1e-7 * target,
        mass=abs(r["net_mass_lbm_s"]) < 1e-6,
        components=max(abs(r[k + "_components_hp"]) for k in ("LP", "HP")) < 0.002,
        controls=10 <= r["W"] <= 1000
        and 2 <= r["BPR"] <= 10
        and r["FAR"] >= 0.0001
        and min(r["hp_Nmech"], r["lp_Nmech"]) >= 500,
        efficiency=all(0 < r[el + "_eta"] <= 1 for el in ref.MAP_ELEMENTS),
        SMN=min(r[el + "_SMN"] for el in ("fan", "lpc", "hpc")) > 0,
        branch=max(abs(r[k] / reference[k] - 1) for k in ("Nc_rpm", "W", "T4_degR")) <= 0.10,
        finite=all(np.isfinite(r[k]) and r[k] > 0 for k in Y),
    )
    op.check_design(r, reference)
    np.testing.assert_allclose(
        [r["off_design_s_" + k] / r["design_s_" + k] for k in ("eff", "Wc")],
        theta,
        rtol=0,
        atol=1e-12,
    )
    r.update(valid=all(tests.values()), error=" ".join(k for k, b in tests.items() if not b))
    return r


def linearize(prob, opened, p, healthy, mode, totals, condition, blocks):
    tag = dict(point=p.name, mode=mode)
    prob.model.run_apply_nonlinear()
    wrt = [*eq.FACTORS] + ([P + ".T4_MAX"] if mode == "T4" else [])
    j = prob.compute_totals(of=list(YP), wrt=wrt, return_format="array") * np.array(SIG)[:, None]
    for k, row in zip(Y, j, strict=True):
        totals.append(
            dict(
                **tag,
                output=k,
                **dict(zip(AX + (["T4"] if mode == "T4" else []), row, strict=True)),
            )
        )
    if mode != "T4":
        return
    row = dict(point=p.name, Fn_per_R=j[F, 2], elasticity=j[F, 2] * p.t4_degR / healthy["Fn_lbf"])
    condition.append(row)
    try:
        z, _, _ = eq.synchronize(prob, opened, p, (1.0, 1.0))
        opened.model.run_apply_nonlinear()
        a = opened.compute_totals(
            of=[*eq.R_PATHS, *YP], wrt=[*eq.HOLD_PATHS, *eq.FACTORS], return_format="array"
        )
    except (RuntimeError, ValueError) as exc:
        row["error"] = str(exc).splitlines()[0]
        return
    a[9:] *= np.array(SIG)[:, None]
    # R1 = actual combustor temperature - requested temperature.
    aug = np.column_stack((a[[*range(9), 9 + F], :9], -np.eye(10)[:, 0]))
    b = a[[*range(9), 9 + F], 9:]
    scale = np.r_[eq.closure_scale(opened), healthy["Fn_lbf"]]
    state = np.r_[z, p.t4_degR]
    A = aug * state / scale[:, None]
    B = b / scale[:, None]
    sv = np.linalg.svd(A, compute_uv=False)
    row.update(
        rank=np.linalg.matrix_rank(A),
        cond=sv[0] / sv[-1],
        sigma_min=sv[-1],
        sigma_max=sv[0],
        cond_Rz=np.linalg.cond(A[:9, :9]),
    )
    for k, s, u, v in zip([*eq.STATES, "Fn"], scale, A, B, strict=True):
        blocks.append(
            dict(
                point=p.name,
                equation=k,
                residual_scale=s,
                **dict(zip([*eq.STATES, "T4", *AX], np.r_[u, v], strict=True)),
            )
        )
    if row["rank"] == 10 and row["cond"] < 1e8:
        sol = -state[:, None] * np.linalg.solve(A, B)
        deriv = a[9:, :9] @ sol[:9] + a[9:, 9:]
        for k, d in zip(Y, deriv, strict=True):
            totals.append(
                dict(point=p.name, mode="augmented", output=k, **dict(zip(AX, d, strict=True)))
            )


def run(repo, out, group):
    for line in (OLD / "requirements.txt").read_text().splitlines():
        if "==" in line:
            pkg, ver = line.split("==")
            assert version(pkg) == ver, (pkg, version(pkg))
    out.mkdir(exist_ok=True, parents=True)
    rows, totals, condition, blocks, tries = [], [], [], [], []
    fixed = op.setup(repo)
    fn = thrust_problem(repo)
    opened = eq.prescribed_problem(repo)
    axes = op.map_axes(fixed)
    for prob in (fixed, fn):
        solver = getattr(prob.model, P).nonlinear_solver.options
        assert (solver["atol"], solver["rtol"], solver["maxiter"]) == (1e-8, 1e-99, 50)
    op.set_boundary(fixed, op.BASE)
    base = op.simulate(fixed, op.BASE, (1.0, 1.0), "nominal", axes)
    assert base["valid"]
    seed = op.BASE

    def buf(prob):
        return prob.model.get_nonlinear_vectors()[1]

    snap = buf(fixed).asarray(copy=True)
    for name in GROUPS[group]:
        p = op.POINTS[name]
        r = base if name == "REF" else op.find_nominal(fixed, p, seed, snap, axes, tries)
        assert r["valid"]
        seed, snap = p, buf(fixed).asarray(copy=True)
        r["W"] = ref.value(fixed, P + ".balance.W")
        for mode, prob in [("T4", fixed), ("Fn", fn)]:
            if mode == "Fn":
                for path, info in fixed.model.list_outputs(out_stream=None):
                    if not path.startswith("_auto_ivc."):
                        fn.set_val(path, info["val"])
            healthy = capture(prob, p, mode, "healthy", (1.0, 1.0), axes, r["Fn_lbf"], base | r)
            rows.append(healthy)
            print(name, mode, healthy["valid"], healthy["error"], flush=True)
            if not healthy["valid"]:
                raise RuntimeError(f"Invalid healthy anchor: {healthy}")
            snapshot = buf(prob).asarray(copy=True)
            linearize(prob, opened, p, healthy, mode, totals, condition, blocks)
            cases = [("eff", (0.99, 1.0), p), ("flow", (1.0, 0.99), p), ("both", (0.99, 0.99), p)]
            for h, i, s in product(STEPS, range(2), [-1, 1]):
                cases.append((f"{AX[i]}{s * h:+.5f}", 1 + np.eye(2)[i] * s * h, p))
            if mode == "T4":
                for s in [-1, 1]:
                    cases.append(
                        (
                            f"T4{s * STEPS[-1]:+.5f}",
                            (1.0, 1.0),
                            replace(p, t4_degR=p.t4_degR * (1 + s * STEPS[-1])),
                        )
                    )
            for case, theta, point in cases:
                buf(prob).set_val(snapshot)
                ans = capture(prob, point, mode, case, theta, axes, r["Fn_lbf"], base | r)
                rows.append(ans)
                print(name, mode, case, ans["valid"], ans["error"], flush=True)
            buf(prob).set_val(snapshot)
            for key, table in zip(
                ["states", "totals", "condition", "blocks", "seeds"],
                [rows, totals, condition, blocks, tries],
                strict=True,
            ):
                emit(out / f"{key}_{group}.csv", table)
    for prob in [fixed, fn, opened]:
        prob.cleanup()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE / "raw")
    cli.add_argument("--group", choices=list(GROUPS), required=True)
    args = cli.parse_args()
    # Same abbreviated exception formatting as Phase 5.3a, no numerical change.
    with patch.object(
        direct, "format_singular_error", lambda s, m: f"Singular factorization in {s.pathname}"
    ):
        run(args.repo.resolve(), args.out, args.group)
