"""Verify the reference Jacobians, then freeze all factor pairs and predictions."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from model import AX, HERE, LIMIT, PARENT, POINTS, b, factors, labels

RADII = (0.00025, 0.0005, 0.001, 0.002)
SCALES = (0.0005, 0.002)
RHOS = (-0.8, 0.0, 0.8)
OUTPUT = {
    "MT": ("T4_degR", "T", -1 / 1.8),
    "MF": ("Fn_lbf", "F", 1.0),
    "q": ("Wf_lbm_s", "fuel", 0.45359237),
}
CATEGORIES = ["feasible", "infeasible", "open"]


def load(path):
    return pd.read_csv(path, float_precision="round_trip")


def save(rows, path):
    pd.DataFrame(rows).to_csv(path, index=False)


def classify(mt, mf, goal):
    if not np.isfinite([mt, mf]).all():
        return "open"

    def sign(x, h):
        return 0 if abs(x) <= h else np.sign(x)

    a, c = sign(mt, 1e-5 / 1.8), sign(mf, goal * 1e-7)
    if a != c:
        return "open"
    return {-1: "infeasible", 0: "active", 1: "slack"}[a]


def state(req, cap):
    goal = req["required_lbf"]
    mt = (LIMIT - req["T4_degR"]) / 1.8
    mf = cap["Fn_lbf"] - goal
    return mt, mf, classify(mt, mf, goal)


def ranks(block):
    a = np.array([[block[f"a{i}_{j}"] for j in range(9)] for i in range(10)])
    parts = {
        "free": a[1:9],
        "FAR": a[1:9, 1:],
        "T4": a[:9],
        "Fn": a[1:],
        "extended": np.column_stack((a, -np.eye(10)[:, 0])),
    }
    r = {}
    for name, m in parts.items():
        r["rank_" + name] = np.linalg.matrix_rank(m)
        r["cond_" + name] = np.linalg.cond(m)
    ok = all(r["rank_" + k] == len(m) and r["cond_" + k] < 1e8 for k, m in parts.items())
    if ok:
        dz = np.r_[1.0, np.linalg.solve(parts["FAR"], -a[1:9, 0])]
        r.update(T_FAR=a[0] @ dz, F_FAR=a[-1] @ dz)
        ok = r["T_FAR"] > 0 and r["F_FAR"] > 0.01 * r["T_FAR"]
    r["passed"] = ok
    return r


def crossed(l, r):
    keys = l.index if isinstance(l, pd.Series) else l
    return " ".join(k[:-5] for k in keys if k.endswith("_cell") and l[k] != r[k])


def check_fd(table, point, label, kind, key, scale, full, report):
    col, output, sgn = OUTPUT[kind]
    x = table.loc[key]
    values = []
    for axis in AX:
        auto = x[f"D{output}_{axis}"] * sgn
        moving = set()
        records = []
        for step in b.h.STEPS:
            lo, hi = (table.loc[f"{key}_{axis}{side * step:+.5f}"] for side in (-1, 1))
            for k in x.index:
                if k.endswith("_at_knot") and x[k] and abs(hi[k[:-8]] - lo[k[:-8]]) > 1e-8:
                    moving.add(k[:-8])
            left = (x[col] - lo[col]) * sgn / step
            right = (hi[col] - x[col]) * sgn / step
            central = (left + right) / 2
            err = abs(central - auto) / scale
            records.append(
                {
                    "point": point,
                    "label": label,
                    "output": kind,
                    "axis": axis,
                    "h": step,
                    "automatic": auto,
                    "left": left,
                    "right": right,
                    "central": central,
                    "scale": scale,
                    "error": err,
                    "endpoints": bool(lo.valid and hi.valid),
                    "cells": crossed(lo, hi),
                    "moving": " ".join(sorted(moving)),
                    "sides": abs(left - right) / scale <= 0.001 + 0.02 * abs(central) / scale,
                    "accuracy": err <= 0.0005 + 0.01 * abs(auto) / scale,
                }
            )
        gap = abs(records[0]["central"] - central) / scale
        stable = gap <= 0.0005 + 0.01 * abs(central) / scale
        ok = (
            full
            and stable
            and not moving
            and records[-1]["sides"]
            and records[-1]["accuracy"]
            and all(z["endpoints"] for z in records)
        )
        for rec in records:
            report.append(dict(rec, step_gap=gap, stable=stable, rank_ok=full, approved=ok))
        values.append(auto if ok else np.nan)
    return np.array(values)


def offsets(n, t):
    for radius, axis, side in product(RADII, ["e", "w", "n", "t"], [-1, 1]):
        if n is None and axis in ("n", "t"):
            continue
        vector = {"e": np.array([1.0, 0.0]), "w": np.array([0.0, 1.0]), "n": n, "t": t}[axis]
        yield (
            {
                "family": "axis" if n is None else "rays",
                "radius": radius,
                "direction": axis,
                "side": side,
                "bias": "none",
                "s": 0.0,
                "rho": 0.0,
                "u": 0,
                "v": 0,
                "mass": 1.0,
                "be": 0.0,
                "bw": 0.0,
            },
            side * radius * vector,
        )
    if n is None:
        return
    bias = {
        "zero": np.zeros(2),
        "n+": 0.0005 * n,
        "n-": -0.0005 * n,
        "t+": 0.0005 * t,
        "t-": -0.0005 * t,
    }
    for s, rho, (name, vec), u, v in product(SCALES, RHOS, bias.items(), [-1, 1], [-1, 1]):
        error = vec + s * np.array([u, rho * u + np.sqrt(1 - rho**2) * v])
        yield (
            {
                "family": "ensemble",
                "radius": 0.0,
                "direction": "ensemble",
                "side": 0,
                "bias": name,
                "s": s,
                "rho": rho,
                "u": u,
                "v": v,
                "mass": 0.25,
                "be": vec[0],
                "bw": vec[1],
            },
            error,
        )


def reference(raw, point):
    original = load(raw / f"references_{point}.csv")
    path = raw / f"retry_{point}.csv"
    if path.exists():
        again = load(path)
        original = pd.concat(
            [original, again[again.valid & again.case.isin(original.case)]], ignore_index=True
        )
    return original.drop_duplicates("case", keep="last").set_index("case")


def freeze(out, point):
    raw = out / "raw"
    table = reference(raw, point)
    blocks = load(raw / f"blocks_{point}.csv").set_index("case")
    cap = table.loc["cap"]
    r = {k: ranks(g) for k, g in blocks.iterrows()}
    save(
        [dict(point=point, case=k, **val) for k, val in r.items()],
        out / "results" / f"ranks_{point}.csv",
    )
    assert table.valid.all() and cap.DF_u > 0 and cap.DFAR_u > 0
    plans, checks, centers = [], [], []
    ref = (
        load(PARENT / "results/local_sensitivities.csv")
        .query('point=="REF"')
        .set_index(["output", "axis"])
    )
    for label in labels(point):
        req = table.loc[label]
        mt, mf, status = state(req, cap)
        goal = req.required_lbf
        c = {
            "point": point,
            "label": label,
            "goal": goal,
            "MT": mt,
            "MF": mf,
            "status": status,
            "q": req.Wf_lbm_s * 0.45359237 if status in ("slack", "active") else np.nan,
        }
        jac = {}
        for k, (var, _, sgn) in OUTPUT.items():
            key = "cap" if k == "MF" else label
            x = table.loc[key]
            repeat = table.loc[key + "_repeat"]
            scale = abs(x[var] * sgn) if k != "MF" else goal
            c["repeat_" + k] = max(abs(x[var] - repeat[var]) * abs(sgn), np.spacing(scale))
            jac[k] = check_fd(table, point, label, k, key, scale, r[key]["passed"], checks)
            for i, axis in enumerate(AX):
                c[k + "_" + axis] = jac[k][i] if k != "q" or status != "infeasible" else np.nan
        c["lever_lbf_K"] = 1.8 * cap.DF_u
        c["gap"] = (
            np.max(abs(jac["MF"] - c["lever_lbf_K"] * jac["MT"])) / goal
            if status == "active"
            else np.nan
        )
        knot = point == "REF"
        approved = (
            not knot
            and status != "open"
            and np.isfinite([jac["MT"], jac["MF"]]).all()
            and (status != "active" or c["gap"] < 1e-5)
        )
        c["approved"] = approved
        c["q_ok"] = approved and status != "infeasible" and np.isfinite(jac["q"]).all()
        if knot:
            n = t = None
        else:
            n = jac["MT"] / np.linalg.norm(jac["MT"])
            t = np.array([-n[1], n[0]])
            c.update(ne=n[0], nw=n[1], te=t[0], tw=t[1])
        centers.append(c)
        for i, (tag, e) in enumerate(offsets(n, t)):
            sid = f"{point}_{label}_{i:03d}"
            theta = np.array(b.theta(factors(point))) + e
            row = dict(
                point=point,
                label=label,
                sid=sid,
                **tag,
                ee=e[0],
                ew=e[1],
                norm=np.linalg.norm(e),
                eff=theta[0],
                flow=theta[1],
                goal=goal,
                linear_kind="one_sided" if knot else "smooth",
            )
            for k in OUTPUT:
                if knot:
                    axis = tag["direction"]
                    side = "left" if tag["side"] < 0 else "right"
                    value = (
                        ref.loc[("fuel" if k == "q" else k, "eff" if axis == "e" else "flow"), side]
                        * e.sum()
                    )
                else:
                    value = jac[k] @ e if approved else np.nan
                if k == "q":
                    # Frozen via center coefficients, only materialize after common feasibility.
                    continue
                row["L_" + k] = value
            row["forecast"] = classify(mt + row["L_MT"], mf + row["L_MF"], goal)
            plans.append(row)
    for name, rows in [("centers", centers), ("fd", checks), ("plan", plans)]:
        save(rows, out / "results" / f"{name}_{point}.csv")
    print(
        pd.DataFrame(centers)[["point", "label", "MT", "MF", "gap", "approved", "q_ok"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    cli.add_argument("--point", choices=POINTS)
    a = cli.parse_args()
    for point in [a.point] if a.point else POINTS:
        freeze(a.out, point)
