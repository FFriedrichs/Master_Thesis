"""Cross-check archived equilibria, weights, masks, direct effects and decision accounting."""

import argparse
import hashlib
import importlib.util
import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import KEY, STRATA, cat, compare_branch
from design import OUTPUT, RADII, RHOS, SCALES, load, reference, save, state
from model import HERE, PARENT, POINTS, TEMP, b, factors

spec = importlib.util.spec_from_file_location("phase62a_check", PARENT / "verify.py")
legacy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(legacy)
close = np.testing.assert_allclose


def synthetic(t, centers):
    regular = t[t.point != "REF"]
    assert t.sid.is_unique
    assert len(regular) == 7 * 152 and len(t) == 1080
    assert len(t[t.family == "axis"]) == 16
    for (p, l), g in t.groupby(KEY):
        assert len(g) == (16 if p == "REF" else 152)
        h = g[g.family != "ensemble"]
        assert set(h.radius) == set(RADII)
        close(h.norm, h.radius, atol=1e-16, rtol=0)
        close(
            g[["eff", "flow"]].to_numpy() - b.theta(factors(p)),
            g[["ee", "ew"]].to_numpy(),
            atol=2e-16,
            rtol=0,
        )
        if p == "REF":
            assert not g.reference_ok.any() and set(g.direction) == {"e", "w"}
            continue
        c = centers.loc[p, l]
        nt = np.array([[c["ne"], c.nw], [c.te, c.tw]])
        close(nt @ nt.T, np.eye(2), atol=1e-14)
        close(nt[0], np.array([c.MT_e, c.MT_w]) / np.hypot(c.MT_e, c.MT_w))
        assert not h.duplicated(["radius", "direction", "side"]).any() and len(h) == 32
        assert set(h.direction) == {"e", "w", "n", "t"} and set(h.side) == {-1, 1}
        for r in h.itertuples():
            vector = {"e": [1, 0], "w": [0, 1], "n": nt[0], "t": nt[1]}[r.direction]
            close([r.ee, r.ew], r.radius * r.side * np.array(vector), atol=1e-16)
        for k in OUTPUT:
            y = g if k != "q" else g[g.fuel_common]
            close(y["L_" + k], y[["ee", "ew"]].to_numpy() @ [c[k + "_e"], c[k + "_w"]], atol=1e-12)
    maxima = []
    ensemble = t[t.family == "ensemble"]
    assert len(ensemble) == 840
    for index, g in ensemble.groupby(STRATA):
        p, l, _, bias, s, rho = index
        c = centers.loc[p, l]
        assert s in SCALES and rho in RHOS and len(g) == 4
        assert set(zip(g.u, g.v, strict=True)) == set(product([-1, 1], repeat=2))
        assert (g.mass == 0.25).all() and g.mass.sum() == 1
        n, tan = np.array([c["ne"], c.nw]), np.array([c.te, c.tw])
        expected = 0.0005 * {"n+": n, "n-": -n, "t+": tan, "t-": -tan, "zero": np.zeros(2)}[bias]
        e = g[["ee", "ew"]].to_numpy()
        close(
            e,
            expected + s * np.column_stack((g.u, rho * g.u + np.sqrt(1 - rho**2) * g.v)),
            rtol=0,
            atol=1e-17,
        )
        sigma = s * s * np.array([[1, rho], [rho, 1]])
        maxima.append(
            [np.max(abs(e.mean(0) - expected)), np.max(abs(np.cov(e.T, bias=True) - sigma))]
        )
    assert len(maxima) == 210
    bias_gap, cov_gap = np.max(maxima, axis=0)
    assert bias_gap < 1e-17 and cov_gap < 1e-19
    return {"ensembles": len(maxima), "max_bias_gap": bias_gap, "max_cov_gap": cov_gap}


def check_point(root, res, point, t):
    raw = root / "raw"
    plan = res / f"plan_{point}.csv"
    digest = hashlib.sha256(plan.read_bytes()).hexdigest()
    links = load(raw / f"links_{point}.csv")
    assert links.plan_sha256.eq(digest).all() and len(links) == 2 * len(t)
    assert not links.duplicated(["sid", "mode"]).any()
    assert set(links.sid) == set(t.sid)
    table = reference(raw, point)
    assert table.valid.all()
    ranks = load(res / f"ranks_{point}.csv")
    assert ranks.passed.all()
    for k, n in [("free", 8), ("FAR", 8), ("Fn", 9), ("T4", 9), ("extended", 10)]:
        assert (ranks["rank_" + k] == n).all() and (ranks["cond_" + k] < 1e8).all()
    fd = load(res / f"fd_{point}.csv")
    assert set(fd.h) == {0.00025, 0.001}
    if point != "REF":
        assert fd.approved.all()
    for label, g in t.groupby("label"):
        req, cap = table.loc[label], table.loc["cap"]
        assert not compare_branch(req, cap)
        assert cap.DFAR_u > 0 and cap.DF_u > 0
        if label in TEMP:
            target = cap if label == "edge" else table.loc["demand_" + label]
            assert target.cmd_R == TEMP[label] and target.Fn_lbf == req.required_lbf
            assert abs(req.T4_degR - target.cmd_R) <= 1e-5
        assert g.goal.eq(req.required_lbf).all()
        assert g.A.eq(cat(state(req, cap)[2])).all()
        for key in [label, "cap"]:
            x, y = table.loc[key], table.loc[key + "_repeat"]
            close(x[b.h.Y].astype(float), y[b.h.Y].astype(float), rtol=2e-8, atol=1e-6)
    solved = load(raw / f"solves_{point}.csv")
    last = solved.drop_duplicates(["case", "mode"], keep="last")
    assert len(last) == links[["case", "mode"]].drop_duplicates().shape[0]
    ratio = 0.0
    for mode in ["Fn", "T4"]:
        z = (
            links[links["mode"] == mode]
            .merge(last, on=["case", "mode"], validate="many_to_one")
            .set_index("sid")
            .loc[t.sid]
        )
        close(z[["eff", "flow"]], t[["eff", "flow"]], rtol=0, atol=0)
        ok = z.valid.to_numpy()
        if mode == "Fn":
            close(z.required_lbf, t.goal, rtol=0, atol=0)
            close((2857 - z.T4_degR[ok]) / 1.8, t.estimated_MT[ok], atol=1e-12)
            fuel = t.fuel_common.to_numpy()
            close(z.Wf_lbm_s[fuel] * 0.45359237, t.estimated_q[fuel])
        else:
            assert (z.cmd_R[ok] == 2857).all()
            close(z.Fn_lbf.to_numpy()[ok] - t.goal.to_numpy()[ok], t.estimated_MF[ok], atol=1e-10)
        for col in ("Nc_rpm", "W", "T4_degR"):
            base = z.reference.map(table[col])
            ratio = max(ratio, abs(z[col][ok] / base[ok] - 1).max())
        assert ratio <= 0.10
    return ratio


def audit_flags(x):
    fields = [
        "source",
        "case",
        "mode",
        "attempt",
        "valid",
        "converged",
        "iterations",
        "error",
        "eff",
        "flow",
        "T4_degR",
        "Fn_lbf",
        "above_2857",
        "DESIGN_residual_norm",
        "OD_full_pwr_residual_norm",
        "OD_part_pwr_residual_norm",
    ]
    flags = x[fields].copy()
    flags["residual_ok"] = x.filter(regex="_residual_norm$").le(1e-6).all(axis=1)
    flags["mass_ok"] = x.net_mass_lbm_s.abs().lt(1e-6) & x.HPC_mass_balance_lbm_s.abs().lt(1e-7)
    flags["energy_ok"] = (
        x[["burner_Btu_s", "HPC_energy_balance_Btu_s", "hpt_Btu_s", "lpt_Btu_s"]]
        .abs()
        .lt(1e-5)
        .all(axis=1)
    )
    flags["shaft_ok"] = (
        x[["HP_shaft_power_balance_hp", "LP_shaft_power_balance_hp"]].abs().lt(1e-4).all(axis=1)
    )
    flags["components_ok"] = x[["HP_components_hp", "LP_components_hp"]].abs().lt(0.002).all(axis=1)
    flags["map_ok"] = x.filter(regex="_inside$").eq(True).all(axis=1)
    flags["match_ok"] = np.where(
        x["mode"] == "T4",
        (x.T4_degR - x.cmd_R).abs() < 1e-6,
        (x.Fn_lbf - x.required_lbf).abs() <= x.required_lbf * 1e-7,
    )
    flags["limits_ok"] = (
        x.W.between(10, 1000)
        & x.BPR.between(2, 10)
        & (x.FAR >= 0.0001)
        & (x.lp_Nmech >= 500)
        & (x.hp_Nmech >= 500)
    )
    flags["signs_ok"] = x[b.h.Y].gt(0).all(axis=1) & x.filter(regex="_SMN$").gt(0).all(axis=1)
    efficiencies = x[[el + "_eta" for el in b.h.ref.MAP_ELEMENTS]]
    flags["eff_ok"] = (efficiencies.gt(0) & efficiencies.le(1)).all(axis=1)
    gates = list(flags.filter(regex="_ok$").columns)
    assert flags.loc[x.valid, gates].all().all()
    flags[gates] = flags[gates].astype("boolean")
    flags.loc[~x.converged, gates] = pd.NA
    return flags


def checks(root, res, write):
    raw = root / "raw"
    t = load(res / "scenarios.csv")
    centers = pd.concat([load(res / f"centers_{p}.csv") for p in POINTS]).set_index(KEY)
    assert len(centers) == 8 and centers.approved.sum() == 7
    assert (centers.loc[centers.index.get_level_values("label") == "edge", "gap"] < 1e-5).all()
    stats = synthetic(t, centers)
    ratios = [check_point(root, res, p, t[t.point == p]) for p in POINTS]
    states = pd.concat(
        [
            load(f).assign(source=f.name)
            for f in sorted(raw.glob("*.csv"))
            if f.stem.split("_")[0] in ("references", "retry", "solves", "repeat")
        ],
        ignore_index=True,
    )
    physical = states[states.valid]
    stats.update(legacy.physical(physical))
    failed = states[~states.valid]
    assert failed.error.notna().all()
    arm = states[states.source.str.startswith("solves")]
    end = arm.drop_duplicates(["source", "mode", "case"], keep="last")
    stats.update(
        scenarios=len(t),
        classified=int(t.B.ne("open").sum()),
        open=int(t.B.eq("open").sum()),
        fuel_pairs=int(t.fuel_common.sum()),
        solver_attempts=len(states),
        failed_attempts=len(failed),
        distinct_experiment_solves=len(end),
        unresolved_solves=int((~end.valid).sum()),
        max_branch_jump=max(ratios),
        failed_by_reason=failed.error.value_counts().to_dict(),
    )
    assert t.loc[~t.fuel_common, ["estimated_q", "base_q", "D_q", "L_q", "R_q"]].isna().all().all()
    assert t.fuel_common.equals((t.A == "feasible") & (t.B == "feasible"))
    for k in OUTPUT:
        close(t["D_" + k] - t["L_" + k], t["R_" + k], equal_nan=True, atol=1e-12)
    d = load(res / "confusion.csv")
    for pair in ("AB", "BC", "AC"):
        a = t[pair[0]]
        y = t[pair[1]]
        row = d[(d.group == "all") & (d.comparison == pair)].iloc[0]
        assert row.N == len(t) and row.open == ((a == "open") | (y == "open")).sum()
        assert row.FA == ((a == "infeasible") & (y == "feasible")).sum()
        assert row.FR == ((a == "feasible") & (y == "infeasible")).sum()
        grp = d[(d.group == "stratum") & (d.comparison == pair)]
        for col in ["N", "open", "FA", "FR", "loss_1", "loss_5", "loss_10"]:
            assert grp[col].sum() == row[col]
    for w in [1, 5, 10]:
        close(d["loss_" + str(w)], d.FA * w + d.FR)
    h2 = load(res / "ensemble_moments.csv")
    sub = h2[(h2.domain == "fuel_common") & (h2["first"] == "q")]
    assert len(sub) == 210 and sub.retained.sum() * 4 == t[t.family == "ensemble"].fuel_common.sum()
    assert sub.loc[sub.retained < 1, ["theoretical_mean", "theoretical_cov"]].isna().all().all()
    for row in load(res / "h3.csv").itertuples():
        g = t[
            (t.point == row.point)
            & (t.label == row.label)
            & (t.radius == row.radius)
            & t.direction.isin(["t", "n"])
        ]
        assert len(g) == 4
        effects = (g["estimated_" + row.output] - g["base_" + row.output]).abs()
        if effects.notna().all():
            close(
                [row.normal, row.tangent],
                [effects[g.direction == "n"].max(), effects[g.direction == "t"].max()],
            )
            close(row.ratio, row.tangent / row.normal)
        assert row.open_cases == g.B.eq("open").sum()
        if row.open_cases:
            assert row.with_classification == "inconclusive"
    repeats = []
    for p in POINTS[:2]:
        alt = load(raw / f"repeat_{p}.csv")
        assert len(alt) == 8
        for sid, g in alt.groupby("case"):
            z = t.loc[t.sid == sid].iloc[0]
            x, y = (g[g["mode"] == k].iloc[0] for k in ("Fn", "T4"))
            issue = compare_branch(x, y)
            mt, mf, status = state(x, y) if not issue else (np.nan, np.nan, "open")
            repeats.append(
                {
                    "sid": sid,
                    "original": z.estimate,
                    "repeat": status,
                    "issue": issue,
                    "abs_MT_K": abs(z.estimated_MT - mt),
                    "abs_MF_lbf": abs(z.estimated_MF - mf),
                }
            )
    result = json.dumps(stats, indent=2, sort_keys=True, allow_nan=False)
    if write:
        save(audit_flags(states), res / "solver_audit.csv")
        save(repeats, res / "center_restart_check.csv")
        save(
            failed[
                [
                    "source",
                    "case",
                    "mode",
                    "eff",
                    "flow",
                    "converged",
                    "iterations",
                    "error",
                    "OD_full_pwr_residual_norm",
                    "OD_part_pwr_residual_norm",
                    "HP_shaft_power_balance_hp",
                    "LP_shaft_power_balance_hp",
                ]
            ],
            res / "failures.csv",
        )
        (res / "verification.json").write_text(result + "\n")
    else:
        assert json.loads((res / "verification.json").read_text()) == stats
        pd.testing.assert_frame_equal(
            load(res / "center_restart_check.csv").fillna(""), pd.DataFrame(repeats)
        )
    print(result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=HERE)
    cli.add_argument("--results", type=Path, default=HERE / "results")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    checks(args.root, args.results, args.write)
