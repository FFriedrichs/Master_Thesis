"""Solve each distinct nonlinear problem after freezing the design."""

import hashlib
from dataclasses import replace

import numpy as np

from design import load, reference
from model import LIMIT, arguments, b, compute, log


class Guesses:
    """Local polynomial interpolation of previous vectors for Newton initialization only."""

    def __init__(self, a, table, label):
        self.pairs = []
        self.vectors = []
        self.center = np.load(a.cache / f"{a.point}_{label}.npy")
        for case, z in table.iterrows():
            if z.valid and (
                case == label
                or (case.startswith(label + "_") and case.endswith(("00100", "00025")))
            ):
                self.remember(z, np.load(a.cache / f"{a.point}_{case}.npy"))

    def remember(self, x, snap):
        self.pairs.append((x["eff"], x["flow"]))
        self.vectors.append(snap)

    def start(self, target):
        delta = (np.asarray(self.pairs) - target) * 1000
        dist = np.linalg.norm(delta, axis=1)
        ix = dist.argsort()[:32]
        if dist[ix[0]] < 1e-12:
            return self.vectors[ix[0]]
        u, v = delta[ix].T
        w = 1 / (0.12 + dist[ix]) ** 2
        for degree in (4, 3, 2, 1):
            basis = np.stack([u**i * v ** (k - i) for k in range(degree + 1) for i in range(k + 1)])
            target_vector = np.eye(len(basis))[0]
            c, _, rank, _ = np.linalg.lstsq(basis * w, target_vector, rcond=1e-8)
            coeff = c * w
            if rank == len(basis) and np.linalg.norm(coeff, ord=1) < 12:
                ys = np.stack([self.vectors[j] for j in ix])
                return self.center + coeff @ (ys - self.center)
        return self.vectors[ix[0]]


def run(a):
    point = a.point
    raw = a.out / "raw"
    plan = a.out / "results" / f"plan_{point}.csv"
    data = load(plan)
    digest = hashlib.sha256(plan.read_bytes()).hexdigest()
    print("frozen", digest, flush=True)
    table = reference(raw, point)
    models = b.setup(a.repo)
    axes = b.op.map_axes(models["T4"])
    cases, observed = [], {}
    out = raw / f"solves_{point}.csv"
    links = []
    # Stable first occurrence of each identical limit problem, even across demands.
    for mode in ["Fn", "T4"]:
        m = models[mode]
        for label, group in data.groupby("label", sort=False):
            key = label if mode == "Fn" else "cap"
            x = table.loc[key]
            p = replace(b.op.POINTS[x.point], t4_degR=LIMIT if mode == "T4" else x.T4_degR)
            warm = Guesses(a, table, key)
            for row in group.itertuples():
                pair = np.array([row.eff, row.flow])
                sid = row.sid
                if not np.isfinite(pair).all():
                    continue
                tag = (key, *pair)
                if tag not in observed:
                    initial = warm.start(pair) if point != "REF" else warm.center
                    for attempt, seed in enumerate((initial, warm.center)):
                        y = compute(m, axes, p, mode, sid, x, seed, x.required_lbf, pair)
                        cases.append(dict(y, attempt=attempt, reference=key))
                        if y["valid"]:
                            warm.remember(y, b.snapshot(m))
                            break
                    observed[tag] = sid
                    if len(observed) % 10 == 0 or not y["valid"]:
                        log(out, cases)
                links.append(
                    {"sid": sid, "mode": mode, "case": observed[tag], "plan_sha256": digest}
                )
            log(out, cases)
            log(raw / f"links_{point}.csv", links)
    for m in models.values():
        m.cleanup()


if __name__ == "__main__":
    run(arguments())
