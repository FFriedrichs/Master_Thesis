"""Estimate-to-engine interface. Run both nonlinear equilibria at every accepted fit."""

import hashlib
from dataclasses import replace

import numpy as np

from common import CENTER, LABEL, LIMIT, Guesses, b, compute, inputs, load, refs


def run(a):
    p = a.point
    c, t = refs(p)
    path = a.out / "results/fits.csv"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    d = load(path)
    models = b.setup(a.repo)
    axes = b.op.map_axes(models["T4"])
    out = a.out / "raw" / f"engine_{p}.csv"
    history = []
    for mode, key in [("Fn", LABEL[p]), ("T4", "cap")]:
        x = t.loc[key]
        m = models[mode]
        pt = replace(b.op.POINTS[x.point], t4_degR=LIMIT if mode == "T4" else x.T4_degR)
        guess = Guesses(a, t, key)

        def attempt(case, theta, seed, method, m=m, pt=pt, mode=mode, x=x, guess=guess):
            z = compute(m, axes, pt, mode, case, x, seed, c.goal, theta)
            history.append(dict(z, initialization=method, fits_sha256=digest))
            b.h.emit(out, history)
            if z["valid"]:
                guess.remember(z, b.snapshot(m))
            return z["valid"]

        for r in d[(d.point == p) & d.ok].itertuples():
            theta = np.array([r.eff, r.flow])
            if attempt(r.case, theta, guess.start(theta), "warm"):
                continue
            if attempt(r.case, theta, guess.center, "center"):
                continue
            if attempt(r.case + "_half", (theta + CENTER) / 2, guess.center, "half"):
                attempt(r.case, theta, b.snapshot(m), "via_half")
    for m in models.values():
        m.cleanup()


if __name__ == "__main__":
    run(inputs())
