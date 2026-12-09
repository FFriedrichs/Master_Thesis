"""Generate archived/reused grid nodes and fresh, disjoint HBTF validation runs."""

import argparse
import json
from itertools import product
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
PHASE1 = HERE.parent/"b2_operating_identifiability"
sys.path.insert(0,str(PHASE1))
import run_operating_identifiability as p

CONFIG = json.loads((HERE/"protocol.json").read_text())
REPO = HERE.parent/"b2_pycycle"/"upstream-pycycle"
GRID = set(product(CONFIG["grid_factors"], repeat=2))


def factor_pair(row):
    return float(row["factor_eff"]), float(row["factor_flow"])


class Solver:
    """Use the verified multipoint HBTF model and retain converged starts by factor pair."""
    def __init__(self, repo, point, archive):
        self.point = point
        self.prob = p.setup(repo)
        self.outputs = self.prob.model.get_nonlinear_vectors()[1]
        self.axes = p.map_axes(self.prob)
        self.calls = []
        p.set_boundary(self.prob,p.BASE)
        self.reference = p.simulate(self.prob,p.BASE,(1.,1.),"phase3_setup",self.axes)
        self.require(self.reference)
        self.base = self.reference
        if point is not p.BASE:
            p.set_boundary(self.prob,point)
            self.base = p.simulate(self.prob,point,(1.,1.),"phase3_setup",self.axes)
            self.require(self.base)
        self.nominal = p.signal_vector(self.base)
        archive_base = next(r for r in archive if r["phase"]=="nominal" and r["point"]==point.name)
        np.testing.assert_allclose(self.nominal,p.signal_vector(archive_base),atol=1e-8,rtol=1e-9)
        self.cache = {(1.,1.): (self.base,self.outputs.asarray(copy=True))}
        self.nominal_state = self.cache[(1.,1.)][1]
        self.last = self.base

    @staticmethod
    def require(row):
        if not row["valid"]:
            raise ValueError(f"{row['point']}: {row.get('error', 'invalid physical checks')}")

    def solve(self, factors, label, logfile, force=False):
        key = tuple(float(x) for x in factors)
        if key in self.cache and not force:
            self.last = self.cache[key][0]
            return self.last
        closest = min(self.cache, key=lambda x: np.linalg.norm(np.asarray(x)-key))
        starts = [(closest,self.cache[closest][1])]
        if closest != (1.,1.):
            starts.append(((1.,1.),self.nominal_state))
        for initial, vector in starts:
            self.outputs.set_val(vector)
            p.set_boundary(self.prob,self.point)
            t = perf_counter()
            result = p.simulate(self.prob,self.point,key,"phase3",self.axes,start="nearest_or_nominal")
            p.check_design(result,self.reference)
            result.update(label=label, start_eff_factor=initial[0], start_flow_factor=initial[1],
                          seconds=perf_counter()-t)
            self.calls.append(result)
            p.persist(logfile,self.calls)
            if result["valid"]:
                self.cache[key]=(result,self.outputs.asarray(copy=True))
                break
        self.last=result
        return result

    def close(self):
        self.prob.cleanup()


def sample_grid(solver, archive, out, order):
    name = solver.point.name
    path = out/f"surrogate_training_{name}.csv"
    rows = []
    for key in order:
        matched=[r for r in archive if r["point"]==name and r["valid"]=="True" and factor_pair(r)==key
                 and r["phase"] in ("nominal","degradation","step")]
        if matched:
            row=dict(matched[0], source="phase1_archive")
        else:
            row=dict(solver.solve(key,f"grid/{key}",out/f"forward_calls_{name}.csv"),
                     source="phase3_pycycle")
        rows.append(row)
        p.persist(path,rows)


def sample_validation(solver, archive, out):
    name = solver.point.name
    path = out/f"surrogate_validation_{name}.csv"
    rows = []
    for label, factors in CONFIG["held_out_factors"].items():
        key=tuple(factors)
        assert key not in GRID and not any(r["point"]==name and factor_pair(r)==key for r in archive)
        result=solver.solve(key,f"holdout/{label}",out/f"forward_calls_{name}.csv",force=True)
        rows.append(dict(result,case=label,source="independent_phase3_pycycle"))
        p.persist(path,rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point",choices=CONFIG["points"],required=True)
    parser.add_argument("--archive",type=Path,default=PHASE1)
    parser.add_argument("--repo",type=Path,default=REPO)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    archive=p.read_csv(args.archive/"simulation_runs.csv")
    solver=Solver(args.repo,p.POINTS[args.point],archive)
    try:
        # Visit nearby nodes before more degraded nodes to make validated warm starts available.
        order=sorted(GRID,key=lambda f: (2-sum(f),f[0]))
        sample_grid(solver,archive,args.out,order)
        sample_validation(solver,archive,args.out)
    finally:
        solver.close()


if __name__=="__main__":
    main()
