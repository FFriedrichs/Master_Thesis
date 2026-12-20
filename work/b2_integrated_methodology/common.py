"""Read-only interface to 6.2b and its pinned HBTF implementation."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "b2_operating_margin_uncertainty"
sys.path.insert(0, str(BASE))
# Import the 6.2b verifier first. Its dependencies also adjust sys.path.
from audit import checks as check_parent
from audit import legacy

# isort: split
from analyze import cat, compare_branch, event
from design import classify, crossed, load, reference, save, state
from model import LIMIT, POINTS, b, compute, env
from solve import Guesses

__all__ = [
    "BASE",
    "CENTER",
    "HERE",
    "LABEL",
    "LIMIT",
    "OUTPUT",
    "POINTS3",
    "SCALE",
    "SENSORS",
    "Guesses",
    "b",
    "cat",
    "check_parent",
    "classify",
    "compare_branch",
    "compute",
    "crossed",
    "env",
    "event",
    "inputs",
    "jac_g",
    "legacy",
    "load",
    "refs",
    "save",
    "state",
]

POINTS3 = POINTS[:3]
SENSORS = list(b.h.eq.SENSORS)
assert SENSORS == [
    "T24_degR",
    "T30_degR",
    "T48_degR",
    "P24_psia",
    "Ps30_psia",
    "Nc_rpm",
    "Wf_lbm_s",
]
LABEL = dict(zip(POINTS3, ["edge", "edge", "control"], strict=True))
SCALE = 0.01
CENTER = np.full(2, 0.99)
OUTPUT = ["q", "MT", "MF"]


def refs(p):
    table = reference(BASE / "raw", p)
    c = load(BASE / "results" / f"centers_{p}.csv").set_index("label").loc[LABEL[p]]
    assert c.approved and c.q_ok and table.valid.all()
    return c, table


def jac_g(c):
    return np.array([[c[k + "_e"], c[k + "_w"]] for k in OUTPUT])


def inputs():
    import argparse
    import subprocess
    from importlib.metadata import version

    cli = argparse.ArgumentParser()
    cli.add_argument("--repo", type=Path, required=True)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    cli.add_argument("--point", choices=POINTS3, required=True)
    a = cli.parse_args()
    a.repo = a.repo.resolve()
    assert (
        subprocess.check_output(["git", "-C", a.repo, "rev-parse", "HEAD"], text=True).strip()
        == "867f1d6acb340d5a9840ce5a53345aa8893ce133"
    )
    for line in (b.h.OLD / "requirements.txt").read_text().splitlines():
        if "==" in line:
            pkg, ver = line.split("==")
            assert version(pkg) == ver
    for sub in ("raw", "results"):
        (a.out / sub).mkdir(exist_ok=True, parents=True)
    return a
