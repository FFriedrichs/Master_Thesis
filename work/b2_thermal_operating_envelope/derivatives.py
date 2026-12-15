"""Rank tests and matched finite-difference checks for local margin studies."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from baseline import HERE, LIMIT, OLD, h
from envelope import PILOT, PROBE
from margins import GROUPS, KEY, SCALE, read, save

AXES = ["eff", "flow"]
SMALL = 0.00025
LARGE = 0.001


def ranks(raw, out):
    reference = read(OLD / "raw", "blocks")
    matrices = []
    report = []
    conditions = read(OLD / "raw", "condition")
    for record in conditions.itertuples():
        p = record.point
        g = reference[reference.point == p].set_index("equation")
        if g.empty:
            assert pd.notna(record.error)
            report.append(
                {
                    "point": p,
                    "i": 0,
                    "j": 0,
                    "mode": "anchor",
                    "qualified": False,
                    "error": record.error,
                }
            )
            continue
        coords = list(h.eq.STATES)
        matrices.append((p, 0, 0, "anchor", g.loc[[*coords, "Fn"], coords].to_numpy()))
    for r in read(raw, "open").to_dict("records"):
        mat = np.array([[r.get(f"a{i}_{j}", np.nan) for j in range(9)] for i in range(10)])
        matrices.append((r["point"], r["i"], r["j"], r["mode"], mat))
    for p, i, j, mode, a in matrices:
        row = {"point": p, "i": i, "j": j, "mode": mode}
        if not np.isfinite(a).all():
            report.append(dict(**row, error="inner factorization unavailable", qualified=False))
            continue
        joint = np.column_stack((a, -np.eye(10)[:, 0]))
        parts = {"free": a[1:9], "FAR": a[1:9, 1:], "T4": a[:9], "Fn": a[1:], "extended": joint}
        passed = True
        for key, m in parts.items():
            rank = np.linalg.matrix_rank(m)
            cond = np.linalg.cond(m)
            row["rank_" + key] = rank
            row["cond_" + key] = cond
            passed &= rank == len(m) and cond < 1e8
        if passed:
            # dz/d(log FAR) with scaled FAR coordinate equal to one.
            dz = np.r_[1.0, np.linalg.solve(parts["FAR"], -a[1:9, 0])]
            row.update(
                elastic_T_FAR=a[0] @ dz,
                elastic_F_FAR=a[-1] @ dz,
                elastic_F_T=(a[-1] @ dz) / (a[0] @ dz),
            )
            passed &= (
                min(row["elastic_T_FAR"], row["elastic_F_FAR"]) > 0 and row["elastic_F_T"] > 0.01
            )
        report.append(dict(**row, qualified=passed))
    save(out, "jacobian_rank", report)
    return {(r["point"], r["i"], r["j"], r["mode"]): r["qualified"] for r in report}


def analyze(raw, out):
    rank = ranks(raw, out)
    old = read(OLD / "raw", "states")
    totals = read(OLD / "raw", "totals").set_index(["point", "mode", "output"])
    flags = pd.read_csv(OLD / "results/verification.csv").set_index("point")
    extra = read(raw, "endpoints")
    req = read(raw, "required").set_index(KEY)
    loads = read(raw, "loads")
    lim = loads[loads.cmd_R == LIMIT].set_index(KEY)
    results, summary = [], []

    def compare(p, ij, kind, axis):
        # The nominal fixed-thrust problem and four limit problems already exist in 6.1.
        fmode = kind == "MF"
        mode = "T4" if fmode else "Fn"
        var, sgn, k = {
            "MF": ("Fn_lbf", 1.0, "F"),
            "MT": ("T4_degR", -SCALE, "T"),
            "fuel": ("Wf_lbm_s", 0.45359237, "fuel"),
        }[kind]
        origin = GROUPS[p] if fmode else p
        old_problem = ij == (0, 0) and (not fmode or req.loc[origin, 0, 0].T4_degR >= LIMIT - 1e-5)
        coef = AXES[axis]
        base = req.loc[p, 0, 0]
        scale = {
            "MT": base.T4_degR * SCALE,
            "MF": base.required_lbf,
            "fuel": base.Wf_lbm_s * 0.45359237,
        }[kind]
        if old_problem:
            selection = old[(old.point == origin) & (old["mode"] == mode)].set_index("case")
            center = selection.loc["healthy"]
            tangent = totals.loc[(origin, mode, var), coef]

            def sample(step, side):
                return selection.loc[f"{coef}{side * step:+.5f}"]

            upstream = bool(flags.loc[origin, "approved"])
            block = rank[origin, 0, 0, "anchor"]
        else:
            selection = extra[
                (extra.point == origin)
                & (extra["mode"] == mode)
                & (extra.i == ij[0])
                & (extra.j == ij[1])
            ]
            center = (
                lim.loc[(origin, *ij)] if fmode else selection[selection.case == "interior"].iloc[0]
            )
            tangent = center[f"D{k}_{'ew'[axis]}"]

            def sample(step, side):
                return selection[
                    (selection.axis == axis) & (selection.step == step) & (selection.side == side)
                ].iloc[0]

            upstream = True
            block = rank.get((origin, *ij, mode), False)
        tag = {
            "point": p,
            "origin": origin,
            "i": ij[0],
            "j": ij[1],
            "output": kind,
            "axis": coef,
            "source": "6.1" if old_problem else "6.2a",
            "scale": scale,
            "automatic": sgn * tangent,
            "upstream": upstream,
            "rank_ok": block,
        }
        mov = set()
        centers = []
        for step in (LARGE, SMALL):
            l, r = sample(step, -1), sample(step, 1)
            assert l.valid and r.valid
            cells = []
            for col in center.index:
                if col.endswith("_cell") and l[col] != r[col]:
                    cells.append(col[:-5])
                if (
                    col.endswith("_at_knot")
                    and center[col]
                    and abs(l[col[:-8]] - r[col[:-8]]) > 1e-8
                ):
                    mov.add(col[:-8])
            left = sgn * (center[var] - l[var]) / step
            right = sgn * (r[var] - center[var]) / step
            central = (left + right) * 0.5
            centers.append(central)
            discrep = abs(central - sgn * tangent) / scale
            tol = 0.0005 + 0.01 * abs(tangent) / scale
            sided = abs(left - right) / scale <= 0.001 + 0.02 * abs(central) / scale
            results.append(
                dict(
                    **tag,
                    h=step,
                    left=left,
                    right=right,
                    central=central,
                    scaled_error=discrep,
                    within_tolerance=discrep <= tol,
                    sided_ok=sided,
                    crossings=" ".join(cells),
                )
            )
        drift = abs(centers[0] - centers[1]) / scale
        stable = drift <= 0.0005 + 0.01 * abs(central) / scale
        failed = [
            name
            for name, test in {
                "phase61": upstream,
                "rank": block,
                "steps": stable,
                "moving_knot": not mov,
                "automatic": discrep <= tol,
                "sides": sided,
            }.items()
            if not test
        ]
        active = abs(req.loc[p, *ij].T4_degR - LIMIT) <= 1e-5
        # The smooth signed margin may cross zero. Fuel is defined only inside the feasible set.
        if active and kind == "fuel":
            failed.append("fuel_boundary")
        passed = not failed
        summary.append(
            dict(
                **tag,
                left=left,
                right=right,
                scaled_error=discrep,
                scaled_step_gap=drift,
                steps_ok=stable,
                sides_ok=sided,
                knots=" ".join(sorted(mov)),
                active=active,
                approved=passed,
                exclusions=" ".join(failed),
                derivative=sgn * tangent if passed else np.nan,
            )
        )

    for p in GROUPS:
        for ij in [(0, 0), PILOT] if p == PROBE else [(0, 0)]:
            for kind in ["MT", "MF", "fuel"]:
                for axis in range(2):
                    compare(p, ij, kind, axis)
    save(out, "derivative_steps", results)
    save(out, "local_sensitivities", summary)
    s = pd.DataFrame(summary)
    normals = []
    for (p, i, j), g in s.groupby(KEY):
        row = {"point": p, "i": i, "j": j}
        for k, r in g.groupby("output"):
            if not r.approved.all():
                continue
            d = r.set_index("axis").derivative.loc[AXES].to_numpy()
            row[k + "_eta"], row[k + "_flow"] = d
            if k in ["MT", "MF"]:
                row[k + "_level_slope"] = -d[0] / d[1] if d[1] else np.nan
        if "MF_eta" in row and "MT_eta" in row:
            t = np.array([row["MT_eta"], row["MT_flow"]])
            f = np.array([row["MF_eta"], row["MF_flow"]])
            row["normal_angle_deg"] = np.degrees(
                np.arccos(np.clip(t @ f / np.linalg.norm(t) / np.linalg.norm(f), -1, 1))
            )
            if abs(req.loc[p, i, j].T4_degR - LIMIT) <= 1e-5:
                lever = lim.loc[(GROUPS[p], i, j)].DF_u / SCALE
                row["boundary_gap"] = max(abs(f - lever * t)) / req.loc[p, i, j].required_lbf
        normals.append(row)
    save(out, "gradients", normals)
    # Compare deterministic whole-grid losses against the approved tangent at health.
    predicted = []
    table = pd.read_csv(out / "envelope.csv").set_index(KEY)
    for row in normals:
        p = row["point"]
        if row["i"] or row["j"]:
            continue
        for key, col in [("MT", "MT_K"), ("MF", "MF_lbf"), ("fuel", "fuel_kg_s")]:
            if key + "_eta" not in row:
                continue
            B = table.loc[p]
            for (i, j), val in B[col].items():
                if not i + j or not np.isfinite(val):
                    continue
                actual = val - B.at[(0, 0), col]
                pred = -(i * row[key + "_eta"] + j * row[key + "_flow"]) / 100
                predicted.append(
                    {
                        "point": p,
                        "i": i,
                        "j": j,
                        "output": col,
                        "delta": actual,
                        "linear": pred,
                        "remainder": actual - pred,
                    }
                )
    save(out, "linear_vs_grid", predicted)
    print(s.groupby(["point", "i", "output"]).approved.sum().unstack())
    print(pd.DataFrame(normals).to_string(index=False))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=HERE / "raw")
    cli.add_argument("--out", type=Path, default=HERE / "results")
    a = cli.parse_args()
    analyze(a.raw, a.out)
