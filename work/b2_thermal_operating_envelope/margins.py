"""Audit the connected paths, compare thermal and thrust margins and mask infeasible fuel."""

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

from baseline import ALL, HERE, LIMIT
from envelope import PATHS

GROUPS = {p: names[0] for group in PATHS.values() for names in group for p in names}
OBS = [
    "Nc_rpm",
    "lp_Nmech",
    "HPC_shaft_power_hp",
    "HPT_power_hp",
    "hpc_PR",
    "hpc_eff",
    "hpc_SMN",
    "hpc_W_in_lbm_s",
    "FAR",
    "T30_degR",
    "T48_degR",
    "T5_degR",
]
KEY = ["point", "i", "j"]
SCALE = 5 / 9


def read(raw, stem):
    files = sorted(raw.glob(stem + "_[AB].csv"))
    if stem == "loads":
        files += sorted(raw.glob("midpoints_[AB].csv"))
    if not files:
        return pd.DataFrame()
    return pd.concat(
        [pd.read_csv(f, float_precision="round_trip") for f in files], ignore_index=True
    )


def save(out, name, rows):
    out.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False, float_format="%.14g")


def sign(x, tol):
    return "positive" if x > tol else ("negative" if x < -tol else "zero")


def check_paths(loads, req, out):
    summary, steps = [], []
    for name in dict.fromkeys(GROUPS.values()):
        pts = [p for p in GROUPS if GROUPS[p] == name]
        grid = loads[loads.point == name]
        clean = grid[(grid.i == 0) & (grid.j == 0)].set_index("cmd_R")
        for i, j in ALL:
            a = grid[(grid.i == i) & (grid.j == j)].sort_values("cmd_R")
            b = req[(req.point.isin(pts)) & (req.i == i) & (req.j == j)]
            assert len(b) == len(pts)
            assert all(
                b[k].nunique() == 1 and b[k].iloc[0] == a[k].iloc[0] for k in ["alt_ft", "Mach"]
            )
            ok = bool(a.valid.all() and b.valid.all() and len(a) >= 3 and a.cmd_R.max() == LIMIT)
            if not ok:
                summary.append(
                    {"path": name, "i": i, "j": j, "approved": False, "issue": "missing_or_invalid"}
                )
                continue
            assert np.max(np.diff(a.cmd_R)) <= 100.00001
            rel = 0.0
            for r in a.itertuples():
                assert r.cmd_R in clean.index
                if i or j:
                    rel = max(
                        rel,
                        *[
                            abs(getattr(r, k) / clean.at[r.cmd_R, k] - 1)
                            for k in ["W", "Nc_rpm", "T4_degR"]
                        ],
                    )
            pts_all = pd.concat([a, b], ignore_index=True).sort_values("T4_degR")
            assert np.isfinite(pts_all[["FAR", "Fn_lbf", "T4_degR"]]).all().all()
            slopes = []
            worst = 0.0
            joint = True
            records = pts_all.to_dict("records")
            for lo, hi in itertools.pairwise(records):
                dt = hi["T4_degR"] - lo["T4_degR"]
                df = hi["Fn_lbf"] - lo["Fn_lbf"]
                dr = hi["FAR"] - lo["FAR"]
                distinct = dt > 1e-5
                gap = max(abs(hi[k] / lo[k] - 1) for k in ("Fn_lbf", "FAR", "Nc_rpm", "lp_Nmech"))
                jump = max(abs(hi[k] / lo[k] - 1) for k in ("Nc_rpm", "W", "T4_degR"))
                passes = (df > 0 and dr > 0 and jump <= 0.1) if distinct else gap <= 1e-6
                joint &= passes
                worst = max(worst, jump)
                if distinct and dr:
                    slopes.append((dt / dr, df / dr))
                steps.append(
                    {
                        "path": name,
                        "i": i,
                        "j": j,
                        "Tlo_R": lo["T4_degR"],
                        "Thi_R": hi["T4_degR"],
                        "source_lo": lo["mode"],
                        "source_hi": hi["mode"],
                        "FARlo": lo["FAR"],
                        "FARhi": hi["FAR"],
                        "Flo_lbf": lo["Fn_lbf"],
                        "Fhi_lbf": hi["Fn_lbf"],
                        "dT_dFAR": dt / dr if distinct and dr else np.nan,
                        "dF_dFAR": df / dr if distinct and dr else np.nan,
                        "coincident": not distinct,
                        "within_limit": hi["T4_degR"] <= LIMIT + 1e-5,
                        "relative_jump": jump,
                        "passed": passes,
                    }
                )
            local = bool(
                np.isfinite(a[["DF_u", "DFAR_u"]]).all().all()
                and (a.DF_u > 0).all()
                and (a.DFAR_u > 0).all()
            )
            approved = bool(joint and local and rel <= 0.10)
            summary.append(
                {
                    "path": name,
                    "i": i,
                    "j": j,
                    "n_load": len(a),
                    "n_req": len(b),
                    "Tmin_R": a.cmd_R.min(),
                    "max_dT_R": np.diff(a.cmd_R).max(),
                    "min_dT_dFAR": min(s[0] for s in slopes),
                    "min_dF_dFAR": min(s[1] for s in slopes),
                    "min_F_T": a.DF_u.min(),
                    "min_FAR_T": a.DFAR_u.min(),
                    "min_F_FAR": (a.DF_u / a.DFAR_u).min(),
                    "max_relative_step": worst,
                    "max_health_shift": rel,
                    "ordered": joint,
                    "positive_tangents": local,
                    "approved": approved,
                }
            )
    save(out, "branch_steps", steps)
    save(out, "paths", summary)
    return {(r["path"], r["i"], r["j"]): r["approved"] for r in summary}


def control_table(req, loads, approved):
    limits = loads[loads.cmd_R == LIMIT].set_index(KEY)
    data = req.set_index(KEY)
    rows = []
    for point, path in GROUPS.items():
        clean = data.loc[point, 0, 0]
        goal = clean.required_lbf
        for i, j in ALL:
            x = data.loc[point, i, j]
            ok = approved[path, i, j]
            assert x.required_lbf == goal
            mt = LIMIT - x.T4_degR if x.valid else np.nan
            r = {
                "point": point,
                "path": path,
                "alt_ft": x.alt_ft,
                "Mach": x.Mach,
                "i": i,
                "j": j,
                "f_eta": x.eff,
                "f_flow": x.flow,
                "required_lbf": goal,
                "T_required_R": x.T4_degR,
                "T_required_K": x.T4_degR * SCALE,
                "MT_R": mt,
                "MT_K": mt * SCALE,
                "branch_verified": ok,
            }
            r.update({"required_" + k: x[k] for k in OBS})
            if ok:
                y = limits.loc[path, i, j]
                mf = y.Fn_lbf - goal
                st, sf = sign(mt, 1e-5), sign(mf, goal * 1e-7)
                assert st == sf, (point, i, j, st, sf)
                r.update(
                    demand_T4_constraint={
                        "negative": "violated",
                        "zero": "active",
                        "positive": "slack",
                    }[st],
                    available_lbf=y.Fn_lbf,
                    MF_lbf=mf,
                    MF_N=mf * 4.4482216152605,
                    MF_pct=100 * mf / goal,
                    status={"negative": "infeasible", "zero": "active", "positive": "slack"}[st],
                    max_constraint="T4",
                    feasible=st != "negative",
                )
                r.update({"limit_" + k: y[k] for k in OBS})
                if r["feasible"]:
                    r.update(
                        fuel_kg_s=x.Wf_lbm_s * 0.45359237,
                        TSFC_mg_N_s=x.Wf_lbm_s * 0.45359237 * 1e6 / (x.Fn_lbf * 4.4482216152605),
                        fuel_pct=100 * (x.Wf_lbm_s / clean.Wf_lbm_s - 1),
                        tsfc_pct=100 * (x.TSFC_lbm_h_lbf / clean.TSFC_lbm_h_lbf - 1),
                    )
            else:
                r.update(status="unverified", max_constraint="unknown", feasible=None)
            rows.append(r)
    return pd.DataFrame(rows)


def contrasts(tab, out):
    d = tab.set_index(KEY)
    changes = []
    for p in GROUPS:
        ref = d.loc[p, 0, 0]
        for k in [
            "MT_K",
            "MF_lbf",
            "MF_pct",
            "fuel_pct",
            "tsfc_pct",
            *(role + "_" + var for role in ["required", "limit"] for var in OBS),
        ]:
            for i, j in ALL:
                if i == j == 0:
                    continue
                actual = d.at[(p, i, j), k]
                row = {"point": p, "i": i, "j": j, "output": k, "delta": actual - ref[k]}
                if i * j:
                    row["interaction"] = actual - d.at[(p, i, 0), k] - d.at[(p, 0, j), k] + ref[k]
                if i:
                    row["step_eff_loss"] = actual - d.at[(p, i - 1, j), k]
                if j:
                    row["step_flow_loss"] = actual - d.at[(p, i, j - 1), k]
                changes.append(row)
    save(out, "finite_changes", changes)


def analyze(raw, out):
    baseline, req, loads, extra = [
        read(raw, k) for k in ["baseline", "required", "loads", "endpoints"]
    ]
    assert len(baseline) == 72 and len(req) == 81 and len(extra) == 33
    assert not req.duplicated(KEY).any()
    # Exclude duplicate primary anchors. Preserve the interior repeat as an extra control.
    raw_states = pd.concat(
        [baseline, req[(req.i == 2) | (req.j == 2)], loads, extra], ignore_index=True
    )
    cols = [
        "point",
        "mode",
        "case",
        "i",
        "j",
        "eff",
        "flow",
        "valid",
        "iterations",
        "T4_degR",
        "cmd_R",
        "Fn_lbf",
        "delta_F_lbf",
        "HP_shaft_power_balance_hp",
        "LP_shaft_power_balance_hp",
        "net_mass_lbm_s",
        "HPC_mass_balance_lbm_s",
        "HPC_energy_balance_Btu_s",
        "burner_Btu_s",
        "hpt_Btu_s",
        "lpt_Btu_s",
        "fan_SMN",
        "lpc_SMN",
        "hpc_SMN",
        "DESIGN_residual_norm",
        "OD_full_pwr_residual_norm",
        "OD_part_pwr_residual_norm",
    ]
    audit = raw_states[cols].copy()
    audit["relative_F_error"] = (raw_states.Fn_lbf / raw_states.required_lbf - 1).where(
        raw_states["mode"] == "Fn"
    )
    audit["within_maps"] = raw_states.filter(regex="_inside$").all(axis=1)
    save(out, "solver_audit", audit)
    paths = check_paths(loads, req, out)
    result = control_table(req, loads, paths)
    save(out, "envelope", result)
    contrasts(result, out)
    print(result.groupby(["point", "status"]).size().unstack(fill_value=0))
    print("path approvals", sum(paths.values()), len(paths))
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=HERE / "raw")
    cli.add_argument("--out", type=Path, default=HERE / "results")
    a = cli.parse_args()
    analyze(a.raw, a.out)
