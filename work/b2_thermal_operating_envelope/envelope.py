"""One-dimensional load continuation, with separate fixed-thrust HBTF solves."""

from dataclasses import replace
from itertools import product
from unittest.mock import patch

import numpy as np
import pandas as pd

from baseline import (
    ALL,
    HIST,
    LIMIT,
    P,
    args,
    checkpoint,
    h,
    op,
    setup,
    snapshot,
    theta,
    vec,
)

# Group by actual flight conditions. The first point names each path.
PATHS = {
    "A": [("REF", "REISE_TEILLAST"), ("REISE_M07", "REISE_M07_TEIL"), ("START",)],
    "B": [("STEIG_MITTEL", "STEIG_TEILLAST"), ("STEIG_TIEF",), ("BODEN",)],
}
PROBE = "STEIG_TEILLAST"
PILOT = (1, 1)


def capture(model, axes, p, mode, case, ij, ref, initial, goal, pair=None):
    vec(model).set_val(initial)
    x = h.capture(model, p, mode, case, theta(ij) if pair is None else pair, axes, goal, ref)
    x.update(i=ij[0], j=ij[1])
    if x["valid"] and max(abs(x[k]) for k in ("burner_Btu_s", "hpt_Btu_s", "lpt_Btu_s")) >= 1e-5:
        x.update(valid=False, error="additional_energy")
    return x


def linear(model, mode, x):
    model.model.run_apply_nonlinear()
    control = "T4_MAX" if mode == "T4" else "Fn_max"
    names = ["balance.FAR", "perf.Fn", "burner.Fl_O:tot:T", "burner.Wfuel"]
    try:
        mat = model.compute_totals(
            of=[P + "." + n for n in names],
            wrt=[*h.eq.FACTORS, P + "." + control],
            return_format="array",
        )
        for output, row in zip(["FAR", "F", "T", "fuel"], mat, strict=True):
            for col, num in zip(["e", "w", "u"], row, strict=True):
                x[f"D{output}_{col}"] = num
    except (RuntimeError, ValueError) as err:
        x["linear_error"] = str(err).splitlines()[0]


def rank_at(model, opened, p, x, ij):
    """Scaled rank after eliminating the inner CEA, nozzle and component equations."""
    eq = h.eq
    tag = {"point": p.name, "i": ij[0], "j": ij[1], "mode": x["mode"]}
    try:
        z, _, _ = eq.synchronize(model, opened, replace(p, t4_degR=x["T4_degR"]), theta(ij))
        opened.model.run_apply_nonlinear()
        jac = opened.compute_totals(
            of=[*eq.R_PATHS, P + ".perf.Fn"], wrt=list(eq.HOLD_PATHS), return_format="array"
        )
        scale = np.r_[eq.closure_scale(opened), x["Fn_lbf"]]
        A = jac * z / scale[:, None]
        return dict(**tag, **{f"a{r}_{c}": val for (r, c), val in np.ndenumerate(A)})
    except (RuntimeError, ValueError, AssertionError) as err:
        return dict(**tag, error=str(err).strip().splitlines()[0] or "synchronization")


def differences(model, axes, p, mode, center, ij, goal, rows):
    start = snapshot(model)
    for step, axis, side in product(h.STEPS, range(2), [-1, 1]):
        pair = np.array(theta(ij)) + side * step * np.eye(2)[axis]
        z = capture(model, axes, p, mode, "fd", ij, center, start, goal, pair)
        rows.append(dict(z, axis=axis, step=step, side=side))
        print("FD", p.name, mode, ij, axis, side, step, z["valid"], z["error"], flush=True)
    vec(model).set_val(start)


def main(a):
    base = pd.concat(
        [pd.read_csv(a.out / f"baseline_{g}.csv", float_precision="round_trip") for g in "AB"]
    )
    assert len(base) == 72 and base.valid.all()
    past = {(r["point"], r["mode"], (r["i"], r["j"])): r for r in base.to_dict("records")}
    models = setup(a.repo)
    fixed, fn = models["T4"], models["Fn"]
    axes = op.map_axes(fixed)
    need, loads, extra, open_rows, attempts = [], [], [], [], []

    def write():
        for key, table in zip(
            ["required", "loads", "endpoints", "open", "attempts"],
            [need, loads, extra, open_rows, attempts],
            strict=True,
        ):
            if table:
                h.emit(a.out / f"{key}_{a.group}.csv", table)

    # Off-design solver inputs are restored from freshly reproduced states.
    def restore(name, mode, ij):
        return np.load(checkpoint(a, name, mode, *ij))

    def goal(name):
        return past[name, "T4", (0, 0)]["Fn_lbf"]

    for names in PATHS[a.group]:
        for name in names:
            p = op.POINTS[name]
            for ij in ALL:
                if ij in HIST:
                    x = past[name, "Fn", ij].copy()
                else:
                    origin = tuple(min(t, 1) for t in ij)
                    x = capture(
                        fn,
                        axes,
                        p,
                        "Fn",
                        "required",
                        ij,
                        past[name, "Fn", (0, 0)],
                        restore(name, "Fn", origin),
                        goal(name),
                    )
                    if not x["valid"]:
                        attempts.append(x)
                        x = capture(
                            fn,
                            axes,
                            p,
                            "Fn",
                            "retry",
                            ij,
                            past[name, "Fn", (0, 0)],
                            restore(name, "Fn", (0, 0)),
                            goal(name),
                        )
                    if x["valid"]:
                        np.save(checkpoint(a, name, "Fn", *ij), snapshot(fn))
                print("required", name, ij, x["valid"], x["error"], flush=True)
                need.append(x)
                write()
    opened = h.eq.prescribed_problem(a.repo)
    for names in PATHS[a.group]:
        name = names[0]
        anchor = op.POINTS[name]
        low = min(op.POINTS[n].t4_degR for n in names)
        low = min(low, LIMIT - 80)
        grid = np.linspace(low, LIMIT, max(3, 1 + int(np.ceil((LIMIT - low) / 100))))
        # At a pure full-load point traverse downwards from its historical T4.
        if len(names) == 1 and anchor.t4_degR == LIMIT:
            grid = grid[::-1]
        source = names[-1]
        for ij in ALL:
            start = (
                restore(source, "Fn", ij)
                if checkpoint(a, source, "Fn", *ij).exists()
                else restore(source, "Fn", (0, 0))
            )
            # Different balance ports: only copy physically matching state variables.
            vec(fn).set_val(start)
            vec(fixed).set_val(restore(source, "T4", (0, 0)))
            for path, info in fn.model.list_outputs(out_stream=None):
                if not path.startswith("_auto_ivc."):
                    fixed.set_val(path, info["val"])
            state = snapshot(fixed)
            prev = next(x for x in need if x["point"] == source and (x["i"], x["j"]) == ij)
            if not prev["valid"]:
                prev = past[source, "T4", (0, 0)]

            def advance(temp, prev, state, depth=0, *, anchor=anchor, ij=ij, name=name):
                p = replace(anchor, t4_degR=float(temp))
                x = capture(fixed, axes, p, "T4", "load", ij, prev, state, goal(name))
                x.update(depth=depth, previous_T=prev["T4_degR"])
                if not x["valid"] and depth < 4 and abs(temp - prev["T4_degR"]) > 1e-4:
                    attempts.append(x)
                    print("subdivide", name, ij, temp, x["error"], flush=True)
                    mid, guess = advance((temp + prev["T4_degR"]) / 2, prev, state, depth + 1)
                    if mid["valid"]:
                        return advance(temp, mid, guess, depth + 1)
                    return mid, guess
                if x["valid"]:
                    linear(fixed, "T4", x)
                loads.append(x)
                print("load", name, ij, round(temp, 3), x["valid"], x.get("error"), flush=True)
                return x, snapshot(fixed)

            for temp in grid:
                prev, state = advance(temp, prev, state)
                write()
                if not prev["valid"]:
                    break
                if temp == LIMIT:
                    if ij in HIST and anchor.t4_degR == LIMIT:
                        old = past[name, "T4", ij]
                        np.testing.assert_allclose(
                            [prev[k] for k in h.Y], [old[k] for k in h.Y], rtol=2e-8, atol=1e-6
                        )
                    if (ij == (0, 0) and anchor.t4_degR != LIMIT) or (
                        ij == PILOT and PROBE in names
                    ):
                        p = replace(anchor, t4_degR=LIMIT)
                        open_rows.append(rank_at(fixed, opened, p, prev, ij))
                        differences(fixed, axes, p, "T4", prev, ij, goal(name), extra)
                        write()
        if PROBE in names:
            p = op.POINTS[PROBE]
            x = capture(
                fn,
                axes,
                p,
                "Fn",
                "interior",
                PILOT,
                past[PROBE, "Fn", (0, 0)],
                restore(PROBE, "Fn", PILOT),
                goal(PROBE),
            )
            assert x["valid"]
            linear(fn, "Fn", x)
            extra.append(x)
            open_rows.append(rank_at(fn, opened, p, x, PILOT))
            differences(fn, axes, p, "Fn", x, PILOT, goal(PROBE), extra)
            write()
    for model in [fixed, fn, opened]:
        model.cleanup()


if __name__ == "__main__":
    with patch.object(
        h.direct, "format_singular_error", lambda s, m: f"Singular factorization in {s.pathname}"
    ):
        main(args())
