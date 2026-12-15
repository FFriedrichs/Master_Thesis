"""Pair nonlinear HBTF results with the immutable predictions and evaluate H1--H3."""

import argparse
from itertools import pairwise, product
from pathlib import Path

import numpy as np
import pandas as pd

from design import OUTPUT, crossed, load, reference, save, state
from model import HERE, PARENT, POINTS

KEY = ["point", "label"]
STRATA = [*KEY, "family", "bias", "s", "rho"]
UNITS = {"MT": "K", "MF": "lbf", "q": "kg/s"}
NAN = float("nan")


def compare_branch(x, y):
    if not (x["valid"] and y["valid"]):
        return "solver"
    dt = y["T4_degR"] - x["T4_degR"]
    if abs(dt) <= 1e-5:
        if max(abs(x[k] / y[k] - 1) for k in ("Fn_lbf", "FAR", "Nc_rpm", "lp_Nmech")) > 1e-6:
            return "coincidence"
    elif dt * (y["Fn_lbf"] - x["Fn_lbf"]) <= 0 or dt * (y["FAR"] - x["FAR"]) <= 0:
        return "ordering"
    return ""


def cat(status):
    return {"slack": "feasible", "active": "feasible", "infeasible": "infeasible", "open": "open"}[
        status
    ]


def event(a, b):
    if "open" in (a, b):
        return "open"
    if a == b:
        return "correct"
    return "FA" if b == "feasible" else "FR"


def records(out, point):
    raw = out / "raw"
    res = out / "results"
    controls = reference(raw, point).to_dict("index")
    centers = load(res / f"centers_{point}.csv").set_index("label").to_dict("index")
    plan = load(res / f"plan_{point}.csv")
    links = load(raw / f"links_{point}.csv").set_index(["sid", "mode"]).case.to_dict()
    solved = (
        load(raw / f"solves_{point}.csv")
        .drop_duplicates(["case", "mode"], keep="last")
        .set_index(["case", "mode"])
        .to_dict("index")
    )
    side = (
        load(PARENT / "results/local_sensitivities.csv")
        .query('point=="REF" and output=="fuel"')
        .set_index("axis")
    )
    rows = []
    for r in plan.to_dict("records"):
        c = centers[r["label"]]
        z = controls[r["label"]]
        ids = [links.get((r["sid"], k)) for k in ("Fn", "T4")]
        x, y = [
            solved.get((s, k), {"valid": False}) for s, k in zip(ids, ["Fn", "T4"], strict=True)
        ]
        issue = compare_branch(x, y)
        mt, mf, status = (NAN, NAN, "open") if issue else state(x, y)
        if status == "open" and not issue:
            issue = "zero_band_discordance"
        a, b, d = cat(c["status"]), cat(status), cat(r["forecast"])
        common = a == b == "feasible"
        r.update(
            demand_case=ids[0],
            cap_case=ids[1],
            issue=issue,
            truth=c["status"],
            estimate=status,
            A=a,
            B=b,
            C=d,
            AB=event(a, b),
            BC=event(b, d),
            AC=event(a, d),
            transition=c["status"] + "->" + status,
            switched=c["status"] != status,
            fuel_common=common,
            reference_ok=c["approved"],
            delivered_A_lbf=c["goal"] + np.minimum(0, c["MF"]),
            delivered_B_lbf=c["goal"] + np.minimum(0, mf) if b != "open" else NAN,
            delivered_C_lbf=c["goal"] + np.minimum(0, c["MF"] + r["L_MF"]) if d != "open" else NAN,
        )
        for name, base, st in [("req", z, x), ("cap", controls["cap"], y)]:
            r["cells_" + name] = crossed(base, st) if st["valid"] else "unverified"
        r["cell_change"] = bool(r["cells_req"] or r["cells_cap"])
        r["retries"] = sum(v.get("attempt", 0) for v in [x, y])
        r["L_q"] = NAN
        if common:
            if point == "REF":
                col = "left" if r["side"] < 0 else "right"
                r["L_q"] = side.loc["eff" if r["direction"] == "e" else "flow", col] * (
                    r["ee"] + r["ew"]
                )
            elif c["q_ok"]:
                r["L_q"] = c["q_e"] * r["ee"] + c["q_w"] * r["ew"]
        for k, value in [
            ("MT", mt),
            ("MF", mf),
            ("q", x["Wf_lbm_s"] * 0.45359237 if common else NAN),
        ]:
            r["base_" + k] = c[k] if k != "q" or common else NAN
            r["estimated_" + k] = value
            r["raw_delta_" + k] = value - c[k]
            r["raw_residual_" + k] = value - c[k] - r["L_" + k]
            r["D_" + k] = value - c[k] if b != "open" else NAN
            r["R_" + k] = r["D_" + k] - r["L_" + k]
        rows.append(r)
    return rows


def metrics(values):
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    return {
        "n": len(v),
        "mean": v.mean() if len(v) else NAN,
        "sd": v.std() if len(v) else NAN,
        "mae": np.abs(v).mean() if len(v) else NAN,
        "rmse": np.sqrt(np.mean(v**2)) if len(v) else NAN,
        "maximum": np.abs(v).max() if len(v) else NAN,
    }


def summarize(t, out):
    summaries = []
    for dims, cols in [
        ("center", KEY),
        ("design", STRATA),
        ("transition", STRATA + ["cell_change", "transition"]),
    ]:
        for index, g in t.groupby(cols):
            for k, unit in UNITS.items():
                for kind in ["D", "L", "R"]:
                    m = metrics(g[kind + "_" + k])
                    summaries.append(
                        dict(
                            group=dims,
                            **dict(zip(cols, index, strict=True)),
                            output=k,
                            unit=unit,
                            quantity=kind,
                            total=len(g),
                            excluded=len(g) - m["n"],
                            **m,
                        )
                    )
    save(summaries, out / "errors.csv")


def ratios(t, centers, out):
    pairs = []
    for (p, l, axis, side), g in t[t.family == "rays"].groupby([*KEY, "direction", "side"]):
        c = centers.loc[p, l]
        ordered = g.sort_values("radius").to_dict("records")
        for lo, hi in pairwise(ordered):
            for k in OUTPUT:
                a, d = abs(lo["R_" + k]), abs(hi["R_" + k])
                reasons = []
                if not np.isfinite(a + d):
                    reasons.append("fuel_unavailable" if k == "q" else "unverified")
                if lo["cell_change"] or hi["cell_change"]:
                    reasons.append("cell")
                if min(a, d) <= 10 * c["repeat_" + k]:
                    reasons.append("floor")
                pairs.append(
                    {
                        "point": p,
                        "label": l,
                        "direction": axis,
                        "side": side,
                        "output": k,
                        "small": lo["sid"],
                        "large": hi["sid"],
                        "radius": hi["radius"],
                        "floor": 10 * c["repeat_" + k],
                        "R_small": a,
                        "R_large": d,
                        "ratio": d / a if a > 0 else NAN,
                        "switched": lo["switched"] or hi["switched"],
                        "any_cell": lo["cell_change"] or hi["cell_change"],
                        "eligible": not reasons,
                        "exclude": " ".join(reasons),
                    }
                )
    a = pd.DataFrame(pairs)
    save(a, out / "h1_pairs.csv")
    summary = []
    for (p, l, k), g in a.groupby([*KEY, "output"]):
        selected = g[g.eligible]
        fixed = selected[~selected.switched]
        med = selected.ratio.median()
        result = (
            "inconclusive"
            if len(selected) < 4
            else ("supported" if 3 <= med <= 5 else "contradicted")
        )
        rays = t[(t.point == p) & (t.label == l) & (t.family == "rays")]
        summary.append(
            {
                "point": p,
                "label": l,
                "output": k,
                "valid": len(selected),
                "excluded": len(g) - len(selected),
                "median": med,
                "no_switch_n": len(fixed),
                "no_switch_median": fixed.ratio.median(),
                "max_abs_R": rays["R_" + k].abs().max(),
                "result": result if k != "q" or l != "minus" else "not_applicable",
            }
        )
    save(summary, out / "h1.csv")


def h3(t, out):
    rows = []
    for (p, l, r), g in t[(t.family == "rays") & (t.label == "edge")].groupby([*KEY, "radius"]):
        for k in ("MT", "MF"):
            x = g[g.direction.isin(["n", "t"])]
            assert len(x) == 4 and np.allclose(x.norm, r, rtol=0, atol=1e-15)
            m = x.groupby("direction")["raw_delta_" + k].apply(
                lambda a: a.abs().max() if a.notna().all() else NAN
            )
            ratio = m.t / m.n if m.n > 0 else NAN
            # The direct effect is defined even when the two numerical zero bands
            # disagree. Failed branch checks have no raw delta. Report both tests.
            regular = x.reference_ok.all() and np.isfinite(ratio) and not x.cell_change.any()
            effect = ("supported" if ratio < 0.1 else "contradicted") if regular else "inconclusive"
            rows.append(
                {
                    "point": p,
                    "label": l,
                    "output": k,
                    "radius": r,
                    "primary": r == 0.0005,
                    "normal": m.n,
                    "tangent": m.t,
                    "ratio": ratio,
                    "below_threshold": ratio < 0.1 if np.isfinite(ratio) else None,
                    "cell_changes": x.cell_change.sum(),
                    "open_cases": x.B.eq("open").sum(),
                    "switches": x.switched.sum(),
                    "tangent_states": " ".join(x[x.direction == "t"].estimate),
                    "normal_states": " ".join(x[x.direction == "n"].estimate),
                    "result": effect,
                    "with_classification": effect if x.B.ne("open").all() else "inconclusive",
                }
            )
    save(rows, out / "h3.csv")


def moments(v, w):
    mu = w @ v
    return mu, ((v - mu) * w[:, None]).T @ (v - mu)


def h2(t, centers, out):
    details = []
    for index, g in t[t.family == "ensemble"].groupby(STRATA):
        p, l, _, _bias, s, rho = index
        c = centers.loc[p, l]
        eps = g[["ee", "ew"]].to_numpy()
        weights = g.mass.to_numpy()
        b = g.iloc[0][["be", "bw"]].to_numpy(dtype=float)
        sigma = s * s * np.array([[1.0, rho], [rho, 1.0]])
        mean, cov = moments(eps, weights)
        np.testing.assert_allclose(mean, b, rtol=0, atol=1e-17)
        np.testing.assert_allclose(cov, sigma, rtol=0, atol=1e-19)
        for domain, keys in [("margins", ["MT", "MF"]), ("fuel_common", ["MT", "MF", "q"])]:
            valid = g.B.ne("open") & g.reference_ok
            if domain == "fuel_common":
                valid &= g.fuel_common
            retained = weights[valid].sum()
            J = np.array([[c[k + "_e"], c[k + "_w"]] for k in keys])
            n = len(keys)
            a1 = d1 = np.full(n, NAN)
            a2 = d2 = np.full((n, n), NAN)
            if retained:
                w = weights[valid] / retained
                e1, e2 = moments(eps[valid], w)
                a1 = J @ e1
                a2 = J @ e2 @ J.T
                d1, d2 = moments(g.loc[valid, ["D_" + k for k in keys]].to_numpy(), w)
                expected = g.loc[valid, ["L_" + k for k in keys]].to_numpy()
                m, v = moments(expected, w)
                np.testing.assert_allclose(a1, m, rtol=1e-10, atol=1e-11)
                np.testing.assert_allclose(a2, v, rtol=1e-10, atol=1e-10)
            for i, k in enumerate(keys):
                for j in range(i, n):
                    details.append(
                        dict(
                            **dict(zip(STRATA, index, strict=True)),
                            domain=domain,
                            first=k,
                            second=keys[j],
                            retained=retained,
                            excluded=1 - retained,
                            theoretical_mean=(J @ b)[i] if retained == 1 else NAN,
                            theoretical_cov=(J @ sigma @ J.T)[i, j] if retained == 1 else NAN,
                            linear_mean=a1[i],
                            direct_mean=d1[i],
                            linear_cov=a2[i, j],
                            direct_cov=d2[i, j],
                            linear_sd=np.sqrt(a2[i, i]),
                            direct_sd=np.sqrt(d2[i, i]),
                            cell_changes=g.cell_change.sum(),
                            switches=g.switched.sum(),
                        )
                    )
    d = pd.DataFrame(details)
    save(d, out / "ensemble_moments.csv")
    tests = []
    for (p, l, s, k), g in d[
        (d.domain == "margins") & (d.bias == "zero") & (d["first"] == d.second)
    ].groupby([*KEY, "s", "first"]):
        g = g.set_index("rho")
        c = centers.loc[p, l]
        pred = c[k + "_e"] > 0 and c[k + "_w"] > 0
        diff = g.at[0.8, "direct_sd"] - g.at[-0.8, "direct_sd"]
        floor = c["repeat_" + k]
        result = "inconclusive"
        if pred and (g.retained == 1).all() and abs(diff) > floor:
            result = "supported" if diff > 0 else "contradicted"
        tests.append(
            {
                "point": p,
                "label": l,
                "s": s,
                "output": k,
                "positive_slopes": pred,
                "repeat": floor,
                "sd_negative": g.at[-0.8, "direct_sd"],
                "sd_zero": g.at[0.0, "direct_sd"],
                "sd_positive": g.at[0.8, "direct_sd"],
                "linear_negative": g.at[-0.8, "linear_sd"],
                "linear_positive": g.at[0.8, "linear_sd"],
                "difference": diff,
                "result": result,
            }
        )
    save(tests, out / "h2.csv")


def decisions(t, out):
    rows = []
    for level, cols in [
        ("all", []),
        ("family", ["family"]),
        ("center", KEY),
        ("stratum", STRATA),
        ("rays", [*KEY, "direction", "radius"]),
    ]:
        source = t[t.family != "ensemble"] if level == "rays" else t
        for index, g in source.groupby(cols) if cols else [((), source)]:
            for before, after in ("AB", "BC", "AC"):
                counts = pd.crosstab(g[before], g[after]).reindex(
                    index=["feasible", "infeasible", "open"],
                    columns=["feasible", "infeasible", "open"],
                    fill_value=0,
                )
                table = {
                    i + "_" + j: counts.loc[i, j] for i, j in product(counts.index, counts.columns)
                }
                fa = counts.loc["infeasible", "feasible"]
                fr = counts.loc["feasible", "infeasible"]
                unresolved = (g[before + after] == "open").sum()
                n = len(g)
                neg = (g[before] == "infeasible").sum()
                pos = (g[before] == "feasible").sum()
                rows.append(
                    dict(
                        group=level,
                        **dict(zip(cols, index, strict=True)),
                        comparison=before + after,
                        N=n,
                        FA=fa,
                        FR=fr,
                        open=unresolved,
                        FA_share=fa / n,
                        FR_share=fr / n,
                        FA_conditional=fa / neg if neg else NAN,
                        FR_conditional=fr / pos if pos else NAN,
                        **{f"loss_{w}": w * fa + fr for w in (1, 5, 10)},
                        **{f"mean_loss_{w}": (w * fa + fr) / n for w in (1, 5, 10)},
                        linear_gate=("blocked" if fa or unresolved else "clear")
                        if before == "B"
                        else "",
                        **table,
                    )
                )
    save(rows, out / "confusion.csv")


def analyze(root, out, points):
    out.mkdir(exist_ok=True, parents=True)
    t = pd.DataFrame([r for p in points for r in records(root, p)])
    centers = pd.concat([load(root / "results" / f"centers_{p}.csv") for p in points]).set_index(
        KEY
    )
    save(t, out / "scenarios.csv")
    ratios(t, centers, out)
    h2(t, centers, out)
    h3(t, out)
    decisions(t, out)
    summarize(t, out)
    print(t.groupby(["point", "label", "estimate"]).size().unstack(fill_value=0))
    for k in ["AB", "BC", "AC"]:
        print(k, t[k].value_counts().to_dict())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=HERE)
    cli.add_argument("--out", type=Path, default=HERE / "results")
    args = cli.parse_args()
    analyze(args.root, args.out, POINTS)
