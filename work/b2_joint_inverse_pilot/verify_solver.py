"""Cross-check archived constrained fits using an independent SciPy solver."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import LinearConstraint, minimize
from scipy.spatial import ConvexHull

from nested_inputs import HERE


def verify(out):
    data = json.loads((out / "objective_landscape_data.json").read_text())
    physical = pd.read_csv(out / "support_and_failure_diagnostics.csv")
    fits = physical.query("budget == 8 and sensor_set == 'full14' and disturbance == 'clean' and weight == 'shrink'")
    fits = fits.set_index(["engine", "cycle", "method"])
    largest_objective_gap = 0.
    n = 0
    for case in data:
        a, b = np.array(case["a"]), np.array(case["b"])
        mean, scale = np.array(case["y_mean"]), np.array(case["y_scale"])
        def cost(z):
            return np.mean((a @ z - b)**2)

        def gradient(z):
            return (2/len(b))*(a.T @ (a@z-b))

        for method, name in (("J2", "box"), ("J2H", "global_hull"), ("J3", "local_hull")):
            if case[name] is None:
                continue
            vertices = np.array(case[name])
            eq = ConvexHull(vertices).equations
            row = fits.loc[(*case["flight"], method)]
            actual = (row[["attempted_eff", "attempted_flow"]].to_numpy(dtype=float) - mean)/scale
            c = LinearConstraint(eq[:, :2], -np.inf, -eq[:, 2])
            fit = minimize(cost, vertices.mean(axis=0), jac=gradient, constraints=[c],
                           method="SLSQP", options={"maxiter": 250, "ftol": 1e-12})
            assert fit.success, fit.message
            assert np.max(eq[:, :2] @ actual + eq[:, 2]) <= 1e-8
            np.testing.assert_allclose(cost(actual), cost(fit.x), rtol=1e-8, atol=1e-9)
            np.testing.assert_allclose(cost(actual)**.5, row.attempted_reconstructed_rms, atol=1e-10)
            largest_objective_gap = max(largest_objective_gap, abs(cost(actual) - cost(fit.x)))
            n += 1
    msg = f"Independent SLSQP check on {n} fits. Maximum objective difference {largest_objective_gap:.3g}.\n"
    (out / "solver_verification.log").write_text(msg, encoding="utf-8")
    print(msg, end="")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    verify(cli.parse_args().out)
