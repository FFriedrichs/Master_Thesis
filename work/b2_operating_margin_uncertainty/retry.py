"""Preserve failed reference FD attempts and repeat via half-step continuation."""

from dataclasses import replace

import numpy as np

from design import load
from model import arguments, b, compute, factors, log


def retry(a):
    point = a.point
    raw = a.out / "raw"
    refs = load(raw / f"references_{point}.csv").set_index("case")
    if refs.valid.all():
        return
    models = b.setup(a.repo)
    axes = b.op.map_axes(models["T4"])
    rows = []
    for case, z in refs[~refs.valid].iterrows():
        name = case.split("_")[0]
        x = refs.loc[name]
        mode = x["mode"]
        p = replace(b.op.POINTS[x.point], t4_degR=x.T4_degR if mode == "Fn" else x.cmd_R)
        center = np.load(a.cache / f"{point}_{name}.npy")
        pair = np.array([z.eff, z.flow])
        theta = np.array(b.theta(factors(point)))
        m = models[mode]
        mid = compute(
            m, axes, p, mode, case + "_half", x, center, x.required_lbf, (theta + pair) / 2
        )
        rows.append(mid)
        if mid["valid"]:
            second = compute(m, axes, p, mode, case, x, b.snapshot(m), x.required_lbf, pair)
            rows.append(second)
            if second["valid"]:
                np.save(a.cache / f"{point}_{case}.npy", b.snapshot(m))
        log(raw / f"retry_{point}.csv", rows)
    for m in models.values():
        m.cleanup()


if __name__ == "__main__":
    retry(arguments())
