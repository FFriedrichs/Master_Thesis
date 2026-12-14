"""Reconcile archives, constrained derivatives, actual responses and operating limits."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run import AX, ENERGY, HERE, OLD, STEPS, F, Y, ref

CASES = ["eff", "flow", "both"]
MODES = ["T4", "Fn"]
H = STEPS[-1]


def close(a, b):
    return abs(a - b) <= 0.0005 + 0.01 * abs(b)


def slope(grid, axis, h, keys):
    base = grid.loc["healthy", keys].to_numpy(float)
    minus = grid.loc[f"{axis}{-h:+.5f}", keys].to_numpy(float)
    plus = grid.loc[f"{axis}{h:+.5f}", keys].to_numpy(float)
    return np.array([(base - minus) / h, (plus - base) / h, (plus - minus) / (2 * h)]) / base


def geometry(point, kind, matrix, approved):
    for desc, m in [("all9", matrix), ("reduced7", np.delete(matrix, [2, 4], axis=0))]:
        a, b = m.T
        s = np.linalg.svd(m, compute_uv=False)
        cos = a @ b / (np.linalg.norm(a) * np.linalg.norm(b))
        yield dict(
            point=point,
            method=kind,
            rows=desc,
            approved=approved,
            angle_deg=np.degrees(np.arccos(np.clip(cos, -1, 1))),
            sigma1=s[0],
            sigma2=s[1],
            condition=s[0] / s[1],
            eff_norm=np.linalg.norm(a),
            flow_norm=np.linalg.norm(b),
        )


def analyze(raw, out):
    out.mkdir(exist_ok=True, parents=True)

    def save(name, t):
        pd.DataFrame(t).to_csv(out / (name + ".csv"), index=False, float_format="%.14g")

    def load(name):
        return pd.concat(
            [pd.read_csv(raw / f"{name}_{g}.csv", float_precision="round_trip") for g in "AB"],
            ignore_index=True,
        )

    states = load("states")
    totals = load("totals").set_index(["point", "mode", "output"]).sort_index()
    cond = load("condition").set_index("point")
    old = pd.read_csv(OLD / "operating_states.csv").query('center=="nominal"').set_index("point")
    archive = pd.read_csv(OLD.parent / "b2_operating_identifiability/simulation_runs.csv")
    axes = json.loads((OLD.parent / "b2_operating_identifiability/map_axes.json").read_text())
    assert len(states) == 234 and not states.duplicated(["point", "mode", "case"]).any()
    assert set(states.point) == set(old.index)
    states["maps_within_grid"] = states.filter(regex="_inside$").all(axis=1)
    audit = [
        "point",
        "mode",
        "case",
        "converged",
        "valid",
        "error",
        "iterations",
        *[f"{p}_residual_norm" for p in ref.POINTS],
        "delta_F_lbf",
        "net_mass_lbm_s",
        "HPC_mass_balance_lbm_s",
        "HPC_energy_balance_Btu_s",
        "burner_Btu_s",
        "hpt_Btu_s",
        "lpt_Btu_s",
        "HP_shaft_power_balance_hp",
        "LP_shaft_power_balance_hp",
        "HP_components_hp",
        "LP_components_hp",
        "fan_SMN",
        "lpc_SMN",
        "hpc_SMN",
        "maps_within_grid",
        "above_2857",
    ]
    save("solver_audit", states[audit])
    main = states[states.case.isin(CASES + ["healthy"])].copy()
    main["T4_K"] = main.T4_degR / 1.8
    main["Wf_kg_s"] = main.Wf_lbm_s * 0.45359237
    main["Fn_N"] = main.Fn_lbf * 4.4482216152605
    main["TSFC_mg_N_s"] = 1e6 * main.Wf_kg_s / main.Fn_N
    main["useful_kW"] = main.Fn_N * main.V0_ft_s * 0.3048 / 1000
    main["overall_eta_43"] = main.useful_kW / (43000 * main.Wf_kg_s)
    save(
        "operating_points",
        main[
            [
                "point",
                "mode",
                "case",
                "valid",
                "alt_ft",
                "Mach",
                "eff",
                "flow",
                "required_lbf",
                "FAR",
                "W",
                "BPR",
                "lp_Nmech",
                *Y,
                "T4_K",
                "Wf_kg_s",
                "Fn_N",
                "TSFC_mg_N_s",
                "useful_kW",
                "overall_eta_43",
                "above_2857",
            ]
        ],
    )
    if not states.valid.all():
        print(states.loc[~states.valid, ["point", "mode", "case", "error"]])
        raise ValueError("Invalid solutions require investigation before analysis.")
    np.testing.assert_allclose(
        states.TSFC_lbm_h_lbf, 3600 * states.Wf_lbm_s / states.Fn_lbf, rtol=1e-10
    )
    checks, derivs, signatures, response, matrices, history = [], [], [], [], [], []
    for name, g in states.groupby("point", sort=False):
        grids = {m: g[g["mode"] == m].set_index("case") for m in MODES}
        t, f = grids.values()
        y0 = t.loc["healthy", Y].to_numpy(float)
        np.testing.assert_allclose(f.loc["healthy", Y].to_numpy(float), y0, rtol=1e-6, atol=0.0)
        histcols = [k for k in Y if k in old]
        np.testing.assert_allclose(
            t.loc["healthy", histcols].to_numpy(float),
            old.loc[name, histcols].to_numpy(float),
            rtol=2e-8,
            atol=1e-6,
        )
        for case in ["healthy", *CASES]:
            r = t.loc[case]
            match = archive[
                (archive.point == name)
                & (archive.factor_eff == r.eff)
                & (archive.factor_flow == r.flow)
                & archive.phase.isin(["nominal", "step", "degradation"])
            ]
            assert len(match) == 1
            keys = [k for k in histcols if k in archive]
            observed = r[keys].to_numpy(float)
            expected = match.iloc[0][keys].to_numpy(float)
            np.testing.assert_allclose(observed, expected, rtol=2e-8, atol=1e-6)
            history.append(
                dict(
                    point=name,
                    case=case,
                    n=len(keys),
                    max_relative_gap=max(abs(observed / expected - 1)),
                )
            )

        def totals_at(mode, name=name):
            return totals.loc[(name, mode)].loc[Y]

        fixed = totals_at("T4")
        a = fixed[AX].to_numpy() / y0[:, None]
        u = fixed.T4.to_numpy() * y0[0] / y0
        direct = totals_at("Fn")[AX].to_numpy() / y0[:, None]
        c = cond.loc[name]
        schur = abs(u[F]) > 0.01
        aug_ok = c["rank"] == 10 and c.cond < 1e8
        aug = (
            totals_at("augmented")[AX].to_numpy() / y0[:, None]
            if aug_ok
            else np.full_like(a, np.nan)
        )
        chain = a - np.outer(u, a[F] / u[F]) if schur else np.full_like(a, np.nan)
        tfd = slope(t, "T4", H, Y)
        check = dict(
            point=name,
            elasticity=u[F],
            lever_left=tfd[0, F],
            lever_right=tfd[1, F],
            lever_center=tfd[2, F],
            lever_ok=schur
            and close(tfd[2, F], u[F])
            and abs(tfd[0, F] - tfd[1, F]) <= 0.001 + 0.02 * abs(tfd[2, F]),
            augmented_ok=aug_ok,
            condition=c.cond,
            rank=c["rank"],
        )
        knots = [
            k for k in axes if t.at["healthy", k + "_at_knot"] and g[k].max() - g[k].min() > 1e-8
        ]
        check["moving_knots"] = " ".join(knots)
        left = {}
        for mode, grid in grids.items():
            left[mode] = np.empty_like(a)
            for i, axis in enumerate(AX):
                fd = slope(grid, axis, H, Y)
                big = slope(grid, axis, STEPS[0], Y)
                left[mode][:, i] = fd[0]
                cells = []
                for step in STEPS:
                    cells.append(
                        " ".join(
                            k
                            for k in axes
                            if grid.at[f"{axis}{step:+.5f}", k + "_cell"]
                            != grid.at[f"{axis}{-step:+.5f}", k + "_cell"]
                        )
                    )
                local = chain[:, i] if mode == "Fn" else a[:, i]
                for j, k in enumerate(Y):
                    ok = close(fd[2, j], local[j]) and close(big[2, j], fd[2, j])
                    sided = abs(fd[0, j] - fd[1, j]) <= 0.001 + 0.02 * abs(fd[2, j])
                    if mode == "Fn":
                        ok = (
                            ok
                            and close(fd[2, j], direct[j, i])
                            and close(direct[j, i], local[j])
                            and close(aug[j, i], local[j])
                        )
                    derivs.append(
                        dict(
                            point=name,
                            mode=mode,
                            axis=axis,
                            output=k,
                            fixed_T4=a[j, i],
                            T4_elasticity=u[j],
                            T4_fd_left=tfd[0, j],
                            T4_fd_right=tfd[1, j],
                            compensation=chain[j, i] - a[j, i],
                            chain=chain[j, i],
                            direct_Fn=direct[j, i],
                            augmented=aug[j, i],
                            fd_left=fd[0, j],
                            fd_right=fd[1, j],
                            fd_center=fd[2, j],
                            coarse_left=big[0, j],
                            coarse_right=big[1, j],
                            coarse_center=big[2, j],
                            fd_gap=abs(fd[2, j] - local[j]),
                            step_gap=abs(fd[2, j] - big[2, j]),
                            sides_ok=sided,
                            agreement=ok,
                            small_crossings=cells[1],
                            large_crossings=cells[0],
                        )
                    )
        local_rows = [r for r in derivs if r["point"] == name and r["output"] in ENERGY]
        check.update(
            energy_agreement=all(r["agreement"] for r in local_rows),
            energy_sides=all(r["sides_ok"] for r in local_rows),
            max_fd_gap=max(r["fd_gap"] for r in local_rows),
            max_step_gap=max(r["step_gap"] for r in local_rows),
            max_direct_gap=np.max(abs(chain - direct)),
            max_aug_gap=np.max(abs(chain - aug)),
        )
        passed = (
            all(check[k] for k in ["energy_agreement", "energy_sides", "lever_ok", "augmented_ok"])
            and not knots
        )
        check["approved"] = passed
        checks.append(check)
        for j, k in enumerate(ENERGY):
            matrices.append(
                dict(
                    point=name,
                    output=k,
                    nominal=y0[j],
                    approved=passed,
                    **{
                        key + axis: val
                        for i, axis in enumerate(AX)
                        for key, val in [
                            ("dY_d_", chain[j, i] * y0[j] if passed else np.nan),
                            ("scaled_", chain[j, i] if passed else np.nan),
                            ("secant_left_", left["Fn"][j, i]),
                        ]
                    },
                )
            )
        if passed:
            signatures.extend(geometry(name, "differential", chain[:9], True))
        signatures.extend(geometry(name, "left_h00025", left["Fn"][:9], False))
        changes = {}
        for mode, grid in grids.items():
            changes[mode] = 100 * (grid.loc[CASES, Y].to_numpy(float) / y0 - 1)
        signatures.extend(geometry(name, "finite_loss", changes["Fn"][:2, :9].T, False))
        for mode, M in zip(MODES, [a, chain], strict=True):
            d = changes[mode]
            for i, case in enumerate(CASES):
                vec = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])[i]
                approx = -M @ vec
                ls = -left[mode] @ vec
                for j, k in enumerate(Y):
                    response.append(
                        dict(
                            point=name,
                            case=case,
                            mode=mode,
                            output=k,
                            nominal=y0[j],
                            delta_native=y0[j] * d[i, j] / 100,
                            change_pct=d[i, j],
                            Fn_minus_T4_pp=changes["Fn"][i, j] - changes["T4"][i, j],
                            local_prediction_pct=approx[j] if passed else np.nan,
                            residual_pp=d[i, j] - approx[j] if passed else np.nan,
                            left_prediction_pct=ls[j],
                            left_residual_pp=d[i, j] - ls[j],
                            interaction_pp=d[2, j] - d[0, j] - d[1, j] if i == 2 else np.nan,
                        )
                    )
    for filename, table in zip(
        [
            "archive_check",
            "derivative_checks",
            "sensitivity_matrix",
            "verification",
            "comparison",
            "signatures",
        ],
        [history, derivs, matrices, checks, response, signatures],
        strict=True,
    ):
        save(filename, table)
    print(pd.DataFrame(checks).to_string(index=False))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=HERE / "raw")
    cli.add_argument("--out", type=Path, default=HERE / "results")
    args = cli.parse_args()
    analyze(args.raw, args.out)
