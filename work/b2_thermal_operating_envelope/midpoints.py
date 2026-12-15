"""Supply exact healthy comparisons at any extra load accepted after a retry."""

from dataclasses import replace

import numpy as np
import pandas as pd

from baseline import args, checkpoint, h, op, snapshot
from envelope import PATHS, capture, linear


def controls(a):
    rows = []
    loads = pd.read_csv(a.out / f"loads_{a.group}.csv", float_precision="round_trip")
    model = None
    for names in PATHS[a.group]:
        name = names[0]
        grid = loads[loads.point == name]
        healthy = grid[(grid.i == 0) & (grid.j == 0)].set_index("cmd_R")
        missing = sorted(set(grid.cmd_R) - set(healthy.index))
        if not missing:
            continue
        if model is None:
            model = op.setup(a.repo)
            axes = op.map_axes(model)
        assert grid.valid.all() and grid.cmd_R.max() == 2857
        # The nearest archived T4 anchor supplies the initial vector. Traverse
        # intervening healthy stations if the new temperature is far away.
        for temp in missing:
            source = min(names, key=lambda n: abs(op.POINTS[n].t4_degR - temp))
            seed = np.load(checkpoint(a, source, "T4", 0, 0))
            start = op.POINTS[source].t4_degR
            prev = healthy.loc[start]
            path = sorted(
                (t for t in healthy.index if min(start, temp) < t < max(start, temp)),
                reverse=start > temp,
            )
            if abs(temp - start) <= 100:
                path = []
            for cmd in [*path, temp]:
                point = replace(op.POINTS[name], t4_degR=cmd)
                x = capture(
                    model,
                    axes,
                    point,
                    "T4",
                    "midpoint",
                    (0, 0),
                    prev,
                    seed,
                    healthy.required_lbf.iloc[0],
                )
                assert x["valid"], x
                if cmd != temp:
                    np.testing.assert_allclose(
                        [x[k] for k in h.Y],
                        healthy.loc[cmd, h.Y].astype(float),
                        rtol=2e-8,
                        atol=1e-6,
                    )
                    prev, seed = x, snapshot(model)
            x.update(depth=0, previous_T=prev["T4_degR"])
            linear(model, "T4", x)
            print(name, temp, x["valid"], flush=True)
            rows.append(x)
    if rows:
        h.emit(a.out / f"midpoints_{a.group}.csv", rows)
        model.cleanup()


if __name__ == "__main__":
    controls(args())
