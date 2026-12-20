"""Re-establish each fixed-thrust equilibrium and differentiate all seven channels."""

from dataclasses import replace

import numpy as np

from common import CENTER, LABEL, SENSORS, b, env, inputs, refs, save


def run(a):
    p = a.point
    label = LABEL[p]
    c, table = refs(p)
    x = table.loc[label]
    models = b.setup(a.repo)
    m = models["Fn"]
    axes = b.op.map_axes(models["T4"])
    pt = replace(b.op.POINTS[p], t4_degR=x.T4_degR)
    initial = np.load(a.cache / f"{p}_{label}.npy")
    z = env.capture(m, axes, pt, "Fn", label, (1, 1), x, initial, c.goal, CENTER)
    save([z], a.out / "raw" / f"center_{p}.csv")
    assert z["valid"], z["error"]
    np.testing.assert_allclose([z[k] for k in b.h.Y], x[b.h.Y].astype(float), rtol=2e-8, atol=1e-6)
    m.model.run_apply_nonlinear()
    mat = m.compute_totals(
        of=[b.h.paths[k][0] for k in SENSORS + ["Fn_lbf", "T4_degR"]],
        wrt=list(b.h.eq.FACTORS),
        return_format="array",
    )
    print(p, mat, flush=True)
    save(
        [
            {"channel": k, "eff": row[0], "flow": row[1]}
            for k, row in zip(SENSORS + ["Fn_lbf", "T4_degR"], mat, strict=True)
        ],
        a.out / "raw" / f"totals_{p}.csv",
    )
    for problem in models.values():
        problem.cleanup()


if __name__ == "__main__":
    run(inputs())
