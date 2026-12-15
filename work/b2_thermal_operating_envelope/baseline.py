"""Reproduce the two historical controls and checkpoint converged vector guesses."""

import argparse
import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "b2_constant_thrust_physics"
sys.path.insert(0, str(OLD))
import run as h

op = h.op
P = h.P
LIMIT = 2857.0
HIST = {(0, 0): "healthy", (1, 0): "eff", (0, 1): "flow", (1, 1): "both"}
ALL = [*HIST, (2, 0), (0, 2), (2, 1), (1, 2), (2, 2)]


def theta(pair):
    return tuple(1 - x / 100 for x in pair)


def args():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, required=True)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE / "raw")
    cli.add_argument("--group", choices=list(h.GROUPS), required=True)
    a = cli.parse_args()
    a.repo = a.repo.resolve()
    a.cache.mkdir(parents=True, exist_ok=True)
    a.out.mkdir(parents=True, exist_ok=True)
    for line in (h.OLD / "requirements.txt").read_text().splitlines():
        if "==" in line:
            pkg, ver = line.split("==")
            assert version(pkg) == ver, (pkg, version(pkg))
    return a


def setup(repo):
    models = {"T4": op.setup(repo), "Fn": h.thrust_problem(repo)}
    for prob in models.values():
        solver = getattr(prob.model, P).nonlinear_solver.options
        assert (solver["atol"], solver["rtol"], solver["maxiter"]) == (1e-8, 1e-99, 50)
    return models


def vec(model):
    return model.model.get_nonlinear_vectors()[1]


def snapshot(model):
    return vec(model).asarray(copy=True)


def history():
    data = pd.concat(
        [
            pd.read_csv(OLD / "raw" / f"states_{g}.csv", float_precision="round_trip")
            for g in h.GROUPS
        ]
    )
    return {(r["point"], r["mode"], r["case"]): r for r in data.to_dict("records")}


def checkpoint(a, name, mode, i, j):
    return a.cache / f"{name}_{mode}_{i}{j}.npy"


def reproduce(a):
    rows = []
    archived = history()
    models = setup(a.repo)
    fixed = models["T4"]
    axes = op.map_axes(fixed)
    op.set_boundary(fixed, op.BASE)
    base = op.simulate(fixed, op.BASE, (1.0, 1.0), "nominal", axes)
    assert base["valid"]
    seed, snap = op.BASE, snapshot(fixed)
    for name in h.GROUPS[a.group]:
        p = op.POINTS[name]
        r = base if name == "REF" else op.find_nominal(fixed, p, seed, snap, axes, [])
        assert r["valid"]
        seed, snap = p, snapshot(fixed)
        r["W"] = h.ref.value(fixed, P + ".balance.W")
        for mode, model in models.items():
            if mode == "Fn":
                for path, info in fixed.model.list_outputs(out_stream=None):
                    if not path.startswith("_auto_ivc."):
                        model.set_val(path, info["val"])
            start = None
            for pair, case in HIST.items():
                if case != "healthy":
                    vec(model).set_val(start)
                x = h.capture(model, p, mode, case, theta(pair), axes, r["Fn_lbf"], r)
                assert x["valid"], x
                if case == "healthy":
                    start = snapshot(model)
                fields = [*h.Y, *h.eq.STATES, "fan_SMN", "lpc_SMN", "hpc_SMN"]
                old = archived[name, mode, case]
                actual, expected = (np.array([row[k] for k in fields]) for row in (x, old))
                np.testing.assert_allclose(actual, expected, rtol=2e-8, atol=1e-6)
                np.save(checkpoint(a, name, mode, *pair), snapshot(model))
                x.update(i=pair[0], j=pair[1], max_relative_gap=max(abs(actual / expected - 1)))
                rows.append(x)
                print(name, mode, case, x["max_relative_gap"], flush=True)
            vec(model).set_val(start)
            h.emit(a.out / f"baseline_{a.group}.csv", rows)
    for m in models.values():
        m.cleanup()


if __name__ == "__main__":
    reproduce(args())
