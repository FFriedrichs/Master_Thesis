"""Reconcile blind fits, true archived measurements and direct HBTF evaluations."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from common import (
    HERE,
    LABEL,
    OUTPUT,
    POINTS3,
    SCALE,
    cat,
    classify,
    compare_branch,
    crossed,
    event,
    jac_g,
    legacy,
    load,
    refs,
    save,
    state,
)
from prepare import truth

METRICS = ["err_e_pp", "err_f_pp", "weak_free", "D_MT", "D_MF", "D_q", "R_MT", "R_MF", "R_q"]


def cases(root):
    path = root / "results/fits.csv"
    fits = load(path)
    modes = load(root / "results/information.csv").set_index(["point", "channels", "method"])
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    rows, raw = [], []
    for p in POINTS3:
        c, t = refs(p)
        actual, _ = truth(p)
        base = np.array([c[k] for k in OUTPUT])
        known = np.array([actual["estimated_" + k] for k in OUTPUT])
        J = jac_g(c)
        trials = load(root / "raw" / f"engine_{p}.csv")
        assert trials.fits_sha256.eq(digest).all()
        raw.extend([load(root / "raw" / f"center_{p}.csv"), trials])
        final = trials.drop_duplicates(["case", "mode"], keep="last").set_index(["case", "mode"])
        for r in fits[fits.point == p].itertuples():
            row = {
                "point": p,
                "case": r.case,
                "group": r.group,
                "channels": r.channels,
                "method": r.method,
                "truth_id": actual.sid,
                "truth_e": actual.eff,
                "truth_f": actual.flow,
                "A": actual.B,
                "B": "open",
                "C": "open",
                "AB": "open",
                "BC": "open",
                "AC": "open",
                "issue": "fit",
            }
            rows.append(row)
            if not r.ok:
                continue
            err = np.array([r.eff - actual.eff, r.flow - actual.flow])

            def weak(method, p=p, n=r.channels, err=err):
                m = modes.loc[p, n, method]
                return err @ np.array([m.weak_e, m.weak_f]) / SCALE

            linear = J @ err
            shift = J @ (SCALE * np.array([r.phi_e, r.phi_f]))
            prediction = base + shift
            forecast = classify(*prediction[1:], c.goal)
            row.update(
                err_e_pp=err[0] * 100,
                err_f_pp=err[1] * 100,
                weak_free=weak("free"),
                weak_own=weak("free" if r.method == "free" else "cal"),
                active=r.bound_e or r.bound_f or r.bound_gain,
                forecast=forecast,
                C=cat(forecast),
                AC=event(row["A"], cat(forecast)),
            )
            x, y = [final.loc[r.case, key] for key in ("Fn", "T4")]
            for z in (x, y):
                assert z.eff == r.eff and z.flow == r.flow and z.required_lbf == c.goal
            issue = compare_branch(x, y)
            row["issue"] = issue
            if issue:
                continue
            mt, mf, status = state(x, y)
            cx, cy = crossed(t.loc[LABEL[p]], x), crossed(t.loc["cap"], y)
            common = row["A"] == cat(status) == "feasible"
            row.update(
                estimate=status,
                B=cat(status),
                AB=event(row["A"], cat(status)),
                BC=event(cat(status), row["C"]),
                issue="zero_bands" if status == "open" else "",
                cell_change=bool(cx or cy),
                cells_req=cx,
                cells_cap=cy,
                fuel_pair=common,
            )
            value = np.array([x.Wf_lbm_s * 0.45359237, mt, mf])
            for i, k in enumerate(OUTPUT):
                if k == "q" and not common:
                    continue
                direct = value[i] - known[i]
                row.update(
                    {
                        name + "_" + k: v
                        for name, v in [
                            ("truth", known[i]),
                            ("nonlinear", value[i]),
                            ("from_center", value[i] - base[i]),
                            ("linear_shift", shift[i]),
                            ("forecast", prediction[i]),
                            ("D", direct),
                            ("L", linear[i]),
                            ("R", direct - linear[i]),
                            ("center_R", value[i] - prediction[i]),
                        ]
                    }
                )
    states = pd.concat(raw, ignore_index=True)
    stats = legacy.physical(states[states.valid])
    stats.update(
        attempts=len(states),
        failed_attempts=int((~states.valid).sum()),
        fits=len(fits),
        passed_fits=int(fits.ok.sum()),
        profile_max_abs_loss_gap=float(abs(fits.loss - fits.profile_loss).max()),
    )
    return pd.DataFrame(rows), stats


def report(root):
    t, stats = cases(root)
    out = root / "results"
    save(t, out / "cases.csv")
    stats.update(
        open=int(t.B.eq("open").sum()),
        cells=int(t.cell_change.sum()),
        active=int(t.active.sum()),
        fuel=int(t.fuel_pair.sum()),
    )
    pairs = []
    for (p, n, group), g in t.groupby(["point", "channels", "group"]):
        index = g.set_index("method")
        for left, right in [("free", "cal"), ("cal", "stress")]:
            if right not in index.index:
                continue
            a, b = index.loc[left], index.loc[right]
            changes = {k: abs(b[k]) - abs(a[k]) for k in METRICS}
            pairs.append(
                dict(
                    point=p,
                    channels=n,
                    group=group,
                    comparison=left + "_" + right,
                    jointly_feasible=a.fuel_pair and b.fuel_pair,
                    **changes,
                )
            )
    save(pairs, out / "paired.csv")
    summary = []
    for (n, m, group), g in t.groupby(
        ["channels", "method", t.group.replace({"plus": "noise", "minus": "noise"})]
    ):
        if m == "stress":
            group = "plus_stress"
        row = {"channels": n, "method": m, "group": group, "N": len(g), "active": g.active.sum()}
        for col in METRICS:
            row["n_" + col] = g[col].count()
            row["mae_" + col] = g[col].abs().mean()
            row["max_" + col] = g[col].abs().max()
        for col in ("AB", "BC", "AC"):
            for label in ("FA", "FR", "open", "correct"):
                row[col + "_" + label] = g[col].eq(label).sum()
        summary.append(row)
    save(summary, out / "summary.csv")
    print(json.dumps(stats, indent=2, sort_keys=True, allow_nan=False))
    (out / "verification.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=HERE)
    report(cli.parse_args().root)
