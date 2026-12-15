"""Re-use the pinned 6.2a HBTF interfaces and full solver gates."""

import argparse
import sys
import time
from dataclasses import replace
from importlib.metadata import version
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "b2_thermal_operating_envelope"
sys.path.insert(0, str(PARENT))
import baseline as b
import envelope as env
from margins import read

LIMIT = b.LIMIT
POINTS = ["START", "STEIG_MITTEL", "STEIG_TEILLAST", "REF"]
TEMP = {"plus": 2852.0, "edge": 2857.0, "minus": 2862.0}
AX = ["e", "w"]


def arguments():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, required=True)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--point", choices=POINTS, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    a = cli.parse_args()
    a.repo = a.repo.resolve()
    for path in (a.cache, a.out / "raw", a.out / "results"):
        path.mkdir(exist_ok=True, parents=True)
    for line in (b.h.OLD / "requirements.txt").read_text().splitlines():
        if "==" in line:
            pkg, ver = line.split("==")
            assert version(pkg) == ver
    return a


def factors(point):
    return (0, 0) if point == "REF" else (1, 1)


def labels(point):
    if point in POINTS[:2]:
        return list(TEMP)
    return ["control"] if point == "STEIG_TEILLAST" else ["knot"]


def capname(point):
    return "STEIG_MITTEL" if point == "STEIG_TEILLAST" else point


def seed(a, name, mode):
    return np.load(b.checkpoint(a, name, mode, *factors(name)))


def log(path, rows):
    b.h.emit(path, rows)


def archive(point, mode):
    frame = read(PARENT / "raw", "baseline")
    return (
        frame[
            (frame.point == point)
            & (frame["mode"] == mode)
            & (frame.i == factors(point)[0])
            & (frame.j == factors(point)[1])
        ]
        .iloc[0]
        .to_dict()
    )


def compute(prob, axes, p, mode, case, ref, initial, goal, pair):
    start = time.monotonic()
    x = env.capture(prob, axes, p, mode, case, factors(p.name), ref, initial, goal, pair)
    x.pop("i")
    x.pop("j")
    print(
        case,
        mode,
        x["valid"],
        x.get("iterations"),
        x["error"],
        round(time.monotonic() - start, 2),
        flush=True,
    )
    return x


def prepare(a):
    point = a.point
    ij = factors(point)
    pair = b.theta(ij)
    prob = b.setup(a.repo)
    opened = b.h.eq.prescribed_problem(a.repo)
    axes = b.op.map_axes(prob["T4"])
    original = archive(point, "Fn")
    cap = capname(point)
    top = archive(cap, "T4")
    rows, matrices = [], []

    def write():
        log(a.out / "raw" / f"references_{point}.csv", rows)
        if matrices:
            log(a.out / "raw" / f"blocks_{point}.csv", matrices)

    def run(name, mode, command, ref, initial, goal, derivative=False):
        p = replace(b.op.POINTS[cap if mode == "T4" else point], t4_degR=command)
        m = prob[mode]
        x = compute(m, axes, p, mode, name, ref, initial, goal, pair)
        rows.append(x)
        write()
        if not x["valid"]:
            raise RuntimeError(x["error"])
        snap = b.snapshot(m)
        if derivative:
            env.linear(m, mode, x)
            block = env.rank_at(m, opened, p, x, ij)
            matrices.append(dict(block, case=name))
            write()
            np.save(a.cache / f"{point}_{name}.npy", snap)
        return x, snap

    xcap, capvec = run("cap", "T4", LIMIT, top, seed(a, cap, "T4"), top["required_lbf"], True)
    np.testing.assert_allclose(
        [xcap[k] for k in b.h.Y], [top[k] for k in b.h.Y], rtol=2e-8, atol=1e-6
    )
    run(
        "cap_repeat",
        "T4",
        LIMIT,
        xcap,
        np.load(b.checkpoint(a, cap, "T4", 0, 0)),
        top["required_lbf"],
    )
    centers = [("cap", xcap, capvec)]
    for label in labels(point):
        temp = TEMP.get(label, b.op.POINTS[point].t4_degR)
        goal = original["required_lbf"]
        if point in POINTS[:2]:
            target = xcap
            if label != "edge":
                target, _ = run("demand_" + label, "T4", temp, xcap, capvec, goal)
            goal = target["Fn_lbf"]
        x, snap = run(label, "Fn", temp, original, seed(a, point, "Fn"), goal, True)
        run(label + "_repeat", "Fn", temp, x, np.load(b.checkpoint(a, point, "Fn", 0, 0)), goal)
        centers.append((label, x, snap))
    for label, x, snap in centers:
        mode = x["mode"]
        p = replace(b.op.POINTS[x["point"]], t4_degR=x["cmd_R"] if mode == "T4" else x["T4_degR"])
        for axis, step, side in product(range(2), b.h.STEPS, [-1, 1]):
            theta = np.array(pair) + side * step * np.eye(2)[axis]
            case = f"{label}_{AX[axis]}{side * step:+.5f}"
            z = compute(prob[mode], axes, p, mode, case, x, snap, x["required_lbf"], theta)
            rows.append(z)
            if z["valid"]:
                np.save(a.cache / f"{point}_{case}.npy", b.snapshot(prob[mode]))
            write()
    for m in [*prob.values(), opened]:
        m.cleanup()


if __name__ == "__main__":
    prepare(arguments())
