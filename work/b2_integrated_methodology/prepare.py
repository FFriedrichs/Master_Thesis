"""Verify the constant-Fn totals, generate paired observations, then estimate health."""

import argparse
from pathlib import Path

import numpy as np

from common import (
    BASE,
    CENTER,
    HERE,
    LABEL,
    POINTS3,
    SCALE,
    SENSORS,
    b,
    load,
    refs,
    save,
)
from inverse import fit


def derivatives(root, p):
    c, t = refs(p)
    label = LABEL[p]
    z = t.loc[label]
    cur = load(root / "raw" / f"center_{p}.csv").iloc[0]
    assert cur.valid and cur["mode"] == "Fn" and cur.required_lbf == c.goal
    np.testing.assert_allclose(
        cur[b.h.Y].astype(float), z[b.h.Y].astype(float), rtol=2e-8, atol=1e-6
    )
    mat = load(root / "raw" / f"totals_{p}.csv").set_index("channel")
    np.testing.assert_allclose(mat.loc["Fn_lbf"], 0, atol=1e-8)
    np.testing.assert_allclose(-mat.loc["T4_degR"] / 1.8, [c.MT_e, c.MT_w], rtol=1e-6)
    np.testing.assert_allclose(mat.loc["Wf_lbm_s"] * 0.45359237, [c.q_e, c.q_w], rtol=1e-6)
    rows = []
    for axis, col in zip("ew", ["eff", "flow"], strict=True):
        for k in SENSORS:
            auto = mat.at[k, col]
            steps = []
            for h in b.h.STEPS:
                lo, hi = [t.loc[f"{label}_{axis}{h * i:+.5f}"] for i in (-1, 1)]
                assert lo.valid and hi.valid and lo.required_lbf == hi.required_lbf == c.goal
                moving = [
                    a[:-8]
                    for a in z.index
                    if a.endswith("_at_knot") and z[a] and abs(hi[a[:-8]] - lo[a[:-8]]) > 1e-8
                ]
                left, right = (z[k] - lo[k]) / h, (hi[k] - z[k]) / h
                central = (left + right) / 2
                steps.append(central)
                assert not moving
            error = abs(steps[-1] - auto) / z[k]
            gap = abs(steps[0] - steps[1]) / z[k]
            sides = abs(left - right) / z[k]
            ok = (
                error <= 0.0005 + 0.01 * abs(auto / z[k])
                and gap <= 0.0005 + 0.01 * abs(central / z[k])
                and sides <= 0.001 + 0.02 * abs(central / z[k])
            )
            rows.append(
                {
                    "point": p,
                    "axis": col,
                    "channel": k,
                    "y0": z[k],
                    "total": auto,
                    "fd_001": steps[0],
                    "fd_00025": steps[1],
                    "left": left,
                    "right": right,
                    "error": error,
                    "gap": gap,
                    "sides": sides,
                    "passed": ok,
                }
            )
    assert all(r["passed"] for r in rows), [r for r in rows if not r["passed"]]
    return rows, z[SENSORS].to_numpy(float), mat.loc[SENSORS].to_numpy() * SCALE


def truth(p):
    cases = load(BASE / "results/scenarios.csv")
    chosen = cases[
        (cases.point == p)
        & (cases.label == LABEL[p])
        & (cases.direction == "t")
        & (cases.side == 1)
        & (cases.radius == 0.001)
    ]
    assert len(chosen) == 1
    r = chosen.iloc[0]
    assert r.B == "feasible" and r.reference_ok and not r.cell_change
    log = load(BASE / "raw" / f"solves_{p}.csv")
    x = log[(log.case == r.demand_case) & (log["mode"] == "Fn") & log.valid].iloc[-1]
    assert x.eff == r.eff and x.flow == r.flow and x.required_lbf == r.goal
    return r, x[SENSORS].to_numpy(float)


def run(root):
    checks, observations, fits = [], [], []
    noise = np.random.default_rng(6301).standard_normal((3, 7))
    instrument = np.random.default_rng(6302).standard_normal(3)
    for i, p in enumerate(POINTS3):
        fd, y0, h = derivatives(root, p)
        checks.extend(fd)
        r, y = truth(p)
        for group, sign in [("clean", 0), ("plus", 1), ("minus", -1)]:
            gain = 0.002 if sign else 0
            observed = y + sign * noise[i] * y0 * 1e-4
            observed[5] += gain * y[5]
            cal = gain + sign * instrument[i] * 1e-4
            observations.append(
                dict(
                    point=p,
                    source=r.sid,
                    group=group,
                    gain=gain,
                    cal=cal,
                    **dict(zip(SENSORS, observed, strict=True)),
                )
            )
            for n in (6, 7):
                modes = {"free": None, "cal": cal}
                if sign == 1:
                    modes["stress"] = cal + 0.0005
                for mode, reading in modes.items():
                    result = fit(y0[:n], h[:n], observed[:n], reading)
                    fits.append(
                        dict(
                            point=p,
                            case=f"{p}_{n}_{group}_{mode}",
                            channels=n,
                            group=group,
                            method=mode,
                            reading=reading,
                            **result,
                        )
                    )
                    if result["ok"]:
                        theta = CENTER + SCALE * np.array([result["phi_e"], result["phi_f"]])
                        fits[-1].update(eff=theta[0], flow=theta[1])
    for name, rows in [("derivatives", checks), ("observations", observations), ("fits", fits)]:
        save(rows, root / "results" / f"{name}.csv")
    print(
        len(checks), "totals verified,", sum(x["ok"] for x in fits), "of", len(fits), "valid fits"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE)
    run(parser.parse_args().root)
