"""Audit initialization effects at the primary H3 radius. No replacements."""

from dataclasses import replace

import numpy as np

from design import load, reference
from model import LIMIT, arguments, b, compute, log


def rerun(a):
    assert a.point in ["START", "STEIG_MITTEL"]
    frozen = load(a.out / "results" / f"plan_{a.point}.csv")
    refs = reference(a.out / "raw", a.point)
    models = b.setup(a.repo)
    axes = b.op.map_axes(models["T4"])
    rows = []
    for mode, name in [("Fn", "edge"), ("T4", "cap")]:
        x = refs.loc[name]
        initial = np.load(a.cache / f"{a.point}_{name}.npy")
        p = replace(b.op.POINTS[a.point], t4_degR=LIMIT)
        for row in frozen[
            (frozen.label == "edge") & (frozen.radius == 0.0005) & frozen.direction.isin(["t", "n"])
        ].itertuples():
            pair = np.array([row.eff, row.flow])
            r = compute(models[mode], axes, p, mode, row.sid, x, initial, x.required_lbf, pair)
            rows.append(r)
            log(a.out / "raw" / f"repeat_{a.point}.csv", rows)
    for m in models.values():
        m.cleanup()


if __name__ == "__main__":
    rerun(arguments())
