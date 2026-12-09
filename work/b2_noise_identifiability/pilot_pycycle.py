"""Small direct HBTF inversion pilot. Each objective evaluation runs pyCycle."""

import argparse
import csv
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
PHASE1 = HERE.parent/"b2_operating_identifiability"
sys.path.insert(0,str(PHASE1))
import run_operating_identifiability as p

PILOT = {"REF": ("eff_1", "both_3"), "REISE_M07": ("flow_3",)}
LOW, HIGH = .96, 1.
SOFTWARE = HERE.parent/"b2_pycycle"/"upstream-pycycle"
NOISE_SD = .001
MAX_NFEV = 12


class Forward:
    def __init__(self, repo, point, archive, calls_file):
        self.point = point
        self.calls_file = calls_file
        self.calls = []
        self.label = "startup"
        self.total_runtime = perf_counter()
        self.prob = p.setup(repo)
        self.outputs = self.prob.model.get_nonlinear_vectors()[1]
        self.axes = p.map_axes(self.prob)
        p.set_boundary(self.prob,p.BASE)
        ref = p.simulate(self.prob,p.BASE,(1.,1.),"phase2_reference",self.axes)
        self.require_valid(ref)
        self.held_design = ref
        if point is p.BASE:
            nominal = ref
        else:
            p.set_boundary(self.prob, point)
            nominal = p.simulate(self.prob,point,(1.,1.),"phase2_reference",self.axes)
            self.require_valid(nominal)
        self.nominal = p.signal_vector(nominal)
        np.testing.assert_allclose(self.nominal, archive, atol=1e-8, rtol=1e-9)
        self.nearby = {tuple(np.ones(2)): (np.zeros(len(p.SIGNALS)), self.outputs.asarray(copy=True))}
        self.startup_time = perf_counter()-self.total_runtime

    @staticmethod
    def require_valid(row):
        if not row["valid"]:
            raise ValueError(f"{row['point']}: {row.get('error', 'invalid physical checks')}")

    def __call__(self,factor):
        key = tuple(factor)
        if key in self.nearby:
            return self.nearby[key][0]
        closest = min(self.nearby, key=lambda x: np.linalg.norm(np.asarray(x)-factor))
        start = perf_counter()
        self.outputs.set_val(self.nearby[closest][1])
        p.set_boundary(self.prob,self.point)
        row = p.simulate(self.prob,self.point,key,"phase2_inverse",self.axes,start="nearest_valid")
        p.check_design(row,self.held_design)
        self.calls.append(dict(label=self.label, elapsed_seconds=perf_counter()-start, **row))
        p.persist(self.calls_file,self.calls)
        self.require_valid(row)
        response = (p.signal_vector(row)-self.nominal)/self.nominal
        self.nearby[key] = (response,self.outputs.asarray(copy=True))
        return response

    def close(self):
        self.prob.cleanup()


def loading(root, archive, point):
    with (root/"monte_carlo_scenarios.csv").open(newline="", encoding="utf-8") as file:
        chosen = {r["case"]: r for r in csv.DictReader(file) if r["group"]==point and r["noise"]=="iid_0.1"
                  and r["sensors"]=="all" and r["case"] in PILOT[point]}
    rows = p.read_csv(archive/"simulation_runs.csv")
    original = next(row for row in rows if row["point"]==point and row["phase"]=="nominal")
    nom = p.signal_vector(original)
    for case in PILOT[point]:
        info = chosen[case]
        factors = np.array([float(info[name+"_factor"]) for name in ("eff", "flow")])
        r = next(row for row in rows if row["point"]==point and row["valid"]=="True" and
                 all(float(row[name])==factor for name,factor in zip(("factor_eff","factor_flow"), factors)))
        yield case, info, factors, (p.signal_vector(r)-nom)/nom, nom


def archived_estimates(results, scenario_id, noisy):
    for path in sorted(results.glob("monte_carlo_estimates_*.npz")):
        with np.load(path,allow_pickle=False) as data:
            index = np.flatnonzero(data["scenario_ids"]==scenario_id)
            if len(index):
                vals = data["estimates" if noisy else "noise_free_estimates"][int(index[0]), :, 0, :]
                return dict(zip(data["methods"],1+vals.astype(float)))
    raise ValueError(f"Scenario {scenario_id} missing from Monte Carlo artifacts")


def direct(forward, initial, observed):
    def residual(factors):
        return (forward(factors)-observed)/NOISE_SD
    initial = np.clip(initial,LOW+1e-8,HIGH-1e-8)
    return least_squares(residual, initial, bounds=(LOW,HIGH), diff_step=2e-5,
                         max_nfev=MAX_NFEV, ftol=1e-7, xtol=1e-7, gtol=1e-5)


def run(args):
    point = p.POINTS[args.point]
    cases = list(loading(args.results,args.archive,args.point))
    forward = Forward(args.repo,point,cases[0][-1],args.results/f"pilot_calls_{point.name}.csv")
    records = []
    try:
        # Same forward mode and initialization strategy for the predeclared three truth cases.
        for case, info, factors, response, _ in cases:
            for noisy in (False,True):
                stage = "monte_carlo" if noisy else "noise_free"
                forward.label = f"{case}/{stage}"
                timing = perf_counter()
                n_before = len(forward.calls)
                seed, ix = int(info["seed"]), int(info["scenario_id"])
                eps = np.random.default_rng(seed).standard_normal(len(p.SIGNALS))*NOISE_SD
                observation = response + eps if noisy else response
                initials = archived_estimates(args.results,ix,noisy)
                meta = dict(point=point.name, case=case, stage=stage, scenario_id=ix, draw=0,
                            seed=seed, truth_eff_factor=factors[0], truth_flow_factor=factors[1],
                            initial_eff_factor=initials["B_deg"][0], initial_flow_factor=initials["B_deg"][1],
                            setup_seconds=forward.startup_time,
                            **{f"observation_{sensor}": val for sensor,val in zip(p.SIGNALS,observation)})
                try:
                    opt = direct(forward,initials["B_deg"],observation)
                except (ValueError, FloatingPointError, RuntimeError) as err:
                    record = dict(**meta, success=False, message=str(err))
                else:
                    # Only converged, finite estimates enter the accuracy summaries.
                    status = bool(opt.success and np.isfinite(opt.x).all())
                    cov = np.linalg.pinv(opt.jac) @ np.linalg.pinv(opt.jac).T
                    record = dict(**meta, success=status, scipy_status=opt.status, message=opt.message,
                                  factor_eff=opt.x[0], factor_flow=opt.x[1],
                                  objective_chi2=np.sum(opt.fun**2),
                                  local_sd_eff_pp=100*np.sqrt(cov[0,0]), local_sd_flow_pp=100*np.sqrt(cov[1,1]),
                                  optimality=opt.optimality, nfev=opt.nfev, njev=opt.njev,
                                  at_bound=bool(np.any(opt.active_mask)),
                                  **{f"{name}_{t}_factor": values[i] for name,values in initials.items()
                                     for i,t in enumerate(("eff","flow"))})
                record.update(wall_seconds=perf_counter()-timing,new_pycycle_calls=len(forward.calls)-n_before)
                print(json.dumps(record),flush=True)
                records.append(record)
                p.persist(args.results/f"pilot_solutions_{point.name}.csv",records)
    finally:
        forward.close()


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--point",choices=PILOT,required=True)
    cli.add_argument("--results",type=Path,default=HERE)
    cli.add_argument("--archive",type=Path,default=PHASE1)
    cli.add_argument("--repo",type=Path,default=SOFTWARE)
    run(cli.parse_args())
