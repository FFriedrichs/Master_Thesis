"""Recheck the raw HBTF balances, design, feasible domain and released tables."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from baseline import HERE, HIST, h, history, op
from margins import KEY, OBS, read

close = np.testing.assert_allclose


def controls(baseline, req, loads):
    old = history()
    fields = [*h.Y, *h.eq.STATES, "fan_SMN", "lpc_SMN", "hpc_SMN"]
    assert len(baseline) == 72 and not baseline.duplicated([*KEY, "mode"]).any()
    assert len(req) == 81 and not req.duplicated(KEY).any()
    checks = 0
    data = req.set_index(KEY)
    for r in baseline.to_dict("records"):
        n, i, j, mode = r["point"], r["i"], r["j"], r["mode"]
        assert r["case"] == HIST[i, j]
        expected = old[n, mode, r["case"]]
        close([r[k] for k in fields], [expected[k] for k in fields], rtol=2e-8, atol=1e-6)
        if mode == "Fn":
            close(data.loc[(n, i, j), fields].astype(float), [r[k] for k in fields], rtol=0, atol=0)
        else:
            end = loads[
                (loads.alt_ft == r["alt_ft"])
                & (loads.Mach == r["Mach"])
                & (loads.i == i)
                & (loads.j == j)
                & (loads.cmd_R == r["cmd_R"])
            ]
            assert len(end) == 1
            close(end.iloc[0][h.Y].astype(float), [r[k] for k in h.Y], rtol=2e-8, atol=1e-6)
            checks += 1
    assert checks == 36
    return {
        "baseline_cases": len(baseline),
        "reference_fields": len(fields),
        "baseline_max_relative_gap": baseline.max_relative_gap.max(),
        "repeated_T4_loads": checks,
    }


def physical(x):
    assert x.converged.all() and x.valid.all()
    assert (x.iterations <= 50).all()
    assert np.isfinite(x[h.Y]).all().all() and (x[h.Y] > 0).all().all()
    assert (x.T4_degR > x.T30_degR).all() and (x.T30_degR > x.hpc_Tt_in_degR).all()
    assert (x.T4_degR > x.T48_degR).all() and (x.T48_degR > x.T5_degR).all()
    assert (x.Pt30_psia > x.Pt4_psia).all() and (x.Pt4_psia > x.Pt48_psia).all()
    assert (x.Pt48_psia > x.Pt5_psia).all() and (x.hpc_PR > 1).all()
    close(x.Pt30_psia / x.hpc_Pt_in_psia, x.hpc_PR, rtol=1e-7)
    close(x.hp_Nmech, x.Nc_rpm)
    assert x.W.between(10, 1000).all() and x.BPR.between(2, 10).all()
    assert (x.FAR >= 0.0001).all() and x[["hp_Nmech", "lp_Nmech"]].min().min() >= 500
    for turbine in ("hpt", "lpt"):
        assert (
            x[turbine + "_NpMap"].between(0.1, 200).all() and (x[turbine + "_PRmap"] >= 1.01).all()
        )
    for name in h.ref.MAP_ELEMENTS:
        assert x[name + "_eta"].between(0, 1, inclusive="right").all()
    for k in ("fan", "lpc", "hpc"):
        assert (x[k + "_SMN"] > 0).all()
    axes = [k.removesuffix("_inside") for k in x if k.endswith("_inside")]
    assert len(axes) == 15
    for k in axes:
        assert x[k].between(x[k + "_min"] - 1e-9, x[k + "_max"] + 1e-9).all(), k
    for col in ("eff", "Wc", "PR", "Nc"):
        design = x["design_s_" + col]
        close(design, design.iloc[0], rtol=1e-10, atol=1e-10)
        close(
            x["off_design_s_" + col] / design,
            {"eff": x.eff, "Wc": x.flow}.get(col, 1),
            rtol=0,
            atol=1e-12,
        )
    close(x["fc.alt"], x.alt_ft)
    close(x["fc.MN"], x.Mach)
    close(x["fc.dTs"], 0)
    for name, g in x.groupby("point"):
        close(g.alt_ft, op.POINTS[name].altitude_ft)
        close(g.Mach, op.POINTS[name].mach)
    fixed = x[x["mode"] == "Fn"]
    temp = x[x["mode"] == "T4"]
    assert len(fixed) + len(temp) == len(x)
    metrics = {
        "states": len(x),
        "max_iterations": int(x.iterations.max()),
        "max_abs_Fn_relative": float(abs(fixed.Fn_lbf / fixed.required_lbf - 1).max()),
        "max_abs_T4_error_R": float(abs(temp.T4_degR - temp.cmd_R).max()),
        "max_residual": x.filter(regex="_residual_norm$").abs().max().max(),
        "min_HPC_SMN_pct": x.hpc_SMN.min(),
        "min_all_SMN_pct": x.filter(regex="_SMN$").min().min(),
    }
    assert metrics["max_abs_Fn_relative"] <= 1e-7 and metrics["max_abs_T4_error_R"] < 1e-6
    assert metrics["max_residual"] <= 1e-6
    for col, threshold in {
        "net_mass_lbm_s": 1e-6,
        "HPC_mass_balance_lbm_s": 1e-7,
        "HP_shaft_power_balance_hp": 1e-4,
        "LP_shaft_power_balance_hp": 1e-4,
        "HP_components_hp": 0.002,
        "LP_components_hp": 0.002,
        "HPC_energy_balance_Btu_s": 1e-5,
        "burner_Btu_s": 1e-5,
        "hpt_Btu_s": 1e-5,
        "lpt_Btu_s": 1e-5,
    }.items():
        assert x[col].notna().all() and x[col].abs().max() < threshold, col
        metrics["max_abs_" + col] = x[col].abs().max()
    return metrics


def results(req, loads, table):
    assert set(table.point) == set(req.point) and len(table) == 81
    assert not table.duplicated(KEY).any()
    assert (table.max_constraint == "T4").all() and table.branch_verified.all()
    assert (loads[["DFAR_u", "DF_u"]] > 0).all().all()
    assert not loads.duplicated([*KEY, "cmd_R"]).any()
    assert loads.groupby(["alt_ft", "Mach", "i", "j"]).ngroups == 54
    for (name, i, j), pts in table.groupby(KEY):
        row = pts.iloc[0]
        goal = req[(req.point == name) & (req.i == 0) & (req.j == 0)].iloc[0]
        x = req[(req.point == name) & (req.i == i) & (req.j == j)].iloc[0]
        close([row.f_eta, row.f_flow, x.eff, x.flow], [1 - i / 100, 1 - j / 100] * 2)
        close([row.required_lbf, x.required_lbf], [goal.required_lbf] * 2)
        path = loads[
            (loads.alt_ft == goal.alt_ft)
            & (loads.Mach == goal.Mach)
            & (loads.i == i)
            & (loads.j == j)
        ].sort_values("cmd_R")
        assert (
            len(path) >= 3
            and path.cmd_R.iloc[-1] == 2857
            and np.diff(path.cmd_R).max() <= 100.00001
        )
        assert (np.diff(path[["T4_degR", "FAR", "Fn_lbf"]], axis=0) > 0).all()
        y = path.iloc[-1]
        for col in OBS:
            close([row["required_" + col], row["limit_" + col]], [x[col], y[col]], rtol=1e-10)
        mt = 2857 - x.T4_degR
        mf = y.Fn_lbf - goal.required_lbf
        close(
            [
                row.T_required_R,
                row.MT_R,
                row.MT_K,
                row.available_lbf,
                row.MF_lbf,
                row.MF_N,
                row.MF_pct,
            ],
            [
                x.T4_degR,
                mt,
                mt / 1.8,
                y.Fn_lbf,
                mf,
                4.4482216152605 * mf,
                100 * mf / goal.required_lbf,
            ],
            rtol=1e-10,
            atol=1e-11,
        )
        assert row.feasible == (mt >= -1e-5) == (mf >= -1e-7 * goal.required_lbf)
        assert (
            (row.status == "active") == (abs(mt) <= 1e-5) == (abs(mf) <= 1e-7 * goal.required_lbf)
        )
        assert (row.status == "slack") == (mt > 1e-5) and (row.status == "infeasible") == (
            mt < -1e-5
        )
        assert row.demand_T4_constraint == ("violated" if mt < -1e-5 else row.status)
        if row.feasible:
            close(row.fuel_kg_s, x.Wf_lbm_s * 0.45359237)
            close(
                row.TSFC_mg_N_s, x.TSFC_lbm_h_lbf * 0.45359237e6 / 3600 / 4.4482216152605, rtol=1e-7
            )
            close(row.fuel_pct, 100 * (x.Wf_lbm_s / goal.Wf_lbm_s - 1), rtol=1e-10, atol=1e-10)
            close(row.tsfc_pct, row.fuel_pct, atol=2e-5)
        else:
            assert row[["fuel_kg_s", "fuel_pct", "TSFC_mg_N_s", "tsfc_pct"]].isna().all()
    for _, g in table.groupby("point"):
        assert set(zip(g.i, g.j, strict=True)) == set(product(range(3), repeat=2))
    return dict(
        table.status.value_counts().to_dict(),
        loads=len(loads),
        paths=54,
        min_DF_u=loads.DF_u.min(),
        min_DFAR_u=loads.DFAR_u.min(),
    )


def derivative_checks(rank, sens, grad, fd, loads):
    """Check the two step sizes and recompute the boundary identity from separate tables."""
    assert len(rank) == 13 and len(sens) == 60 and len(fd) == 120
    for name, value in (("free", 8), ("FAR", 8), ("Fn", 9), ("T4", 9), ("extended", 10)):
        passed = rank[rank.qualified]
        assert (passed["rank_" + name] == value).all() and (passed["cond_" + name] < 1e8).all()
    key = [*KEY, "output", "axis"]
    assert not sens.duplicated(key).any() and not fd.duplicated([*key, "h"]).any()
    assert set(fd.h) == {0.001, 0.00025}
    wide = fd.pivot(index=key, columns="h", values="central").loc[sens.set_index(key).index]
    small, large = wide[0.00025].to_numpy(), wide[0.001].to_numpy()
    close(small, (sens.left + sens.right) * 0.5, atol=1e-10)
    close(abs(small - large) / sens.scale, sens.scaled_step_gap, atol=1e-12)
    close(abs(small - sens.automatic) / sens.scale, sens.scaled_error, atol=1e-12)
    ok = sens[sens.approved]
    assert (ok.upstream & ok.rank_ok & ok.steps_ok & ok.sides_ok & ok.knots.isna()).all()
    assert (ok.scaled_error <= 0.0005 + 0.01 * abs(ok.automatic) / ok.scale).all()
    assert sens.loc[~sens.approved, "derivative"].isna().all()
    assert not (ok.active & (ok.output == "fuel")).any()
    assert sens.approved.equals(sens.exclusions.isna())
    close(ok.derivative, ok.automatic)
    ends = loads[loads.cmd_R == 2857].set_index(KEY)
    boundary = grad[grad.boundary_gap.notna()]
    assert len(boundary) > 0
    for r in boundary.itertuples():
        z = ends.loc[r.point, r.i, r.j]
        t = np.array([r.MT_eta, r.MT_flow])
        f = np.array([r.MF_eta, r.MF_flow])
        close(f, z.DF_u * 1.8 * t, atol=z.Fn_lbf * 1e-5, rtol=0)
        close(f, [z.DF_e, z.DF_w], atol=z.Fn_lbf * 1e-5, rtol=0)
    return {
        "rank_passes": int(rank.qualified.sum()),
        "approved_components": len(ok),
        "max_scaled_error_approved": ok.scaled_error.max(),
        "boundary_identity_count": len(boundary),
        "max_boundary_gap": boundary.boundary_gap.max(),
    }


def verify(raw, out):
    base, req, loads, extra, attempts = [
        read(raw, k) for k in ("baseline", "required", "loads", "endpoints", "attempts")
    ]
    assert len(extra) == 33
    stats = controls(base, req, loads)
    x = pd.concat([base, req[(req.i == 2) | (req.j == 2)], loads, extra], ignore_index=True)
    stats.update(physical(x))

    def csv(name):
        return pd.read_csv(out / (name + ".csv"), float_precision="round_trip")

    stats.update(results(req, loads, csv("envelope")))
    assert len(csv("solver_audit")) == len(x)
    paths, steps = csv("paths"), csv("branch_steps")
    assert len(paths) == 54 and paths.approved.all() and steps.passed.all()
    stats.update(
        excluded_attempts=len(attempts),
        max_relative_step=paths.max_relative_step.max(),
        max_health_shift=paths.max_health_shift.max(),
    )
    if len(attempts):
        assert (~attempts.valid).all()
        for r in attempts.itertuples():
            table = loads if r.mode == "T4" else req
            match = table[(table.point == r.point) & (table.i == r.i) & (table.j == r.j)]
            assert len(match) > 0 and (r.mode == "Fn" or np.isclose(match.cmd_R, r.cmd_R).any())
    rank, sens, grad = csv("jacobian_rank"), csv("local_sensitivities"), csv("gradients")
    stats.update(derivative_checks(rank, sens, grad, csv("derivative_steps"), loads))
    return stats


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=HERE / "raw")
    cli.add_argument("--results", type=Path, default=HERE / "results")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    stats = verify(args.raw, args.results)
    record = json.dumps(stats, indent=2, sort_keys=True, allow_nan=False)
    print(record)
    if args.write:
        (args.results / "verification.json").write_text(record + "\n")
