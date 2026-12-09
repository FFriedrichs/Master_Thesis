from time import perf_counter
import numpy as np
from forward_trials import Solver, REPO, PHASE1, p
from pathlib import Path
w=Path("phase3_measure_totals.csv")
a=p.read_csv(PHASE1/'simulation_runs.csv')
s=Solver(REPO,p.POINTS['REISE_M07'],a)
x=np.array([.985,.985])
s.solve(x,"check",w)
s.require(s.last)
of=[p.POINT+"."+v[1] for v in p.ref.OBSERVED]
wrt=["hpc_factors.factor_eff","hpc_factors.factor_flow"]
t=perf_counter()
jac=s.prob.compute_totals(of=of,wrt=wrt,return_format="array")/s.nominal[:,None]
print("TOTALS",perf_counter()-t,jac,flush=True)
rows=[]
for j in range(2):
    fd=x.copy()
    fd[j]+=2e-5
    t=perf_counter()
    q=s.solve(fd,"numeric_check",w)
    s.require(q)
    print("SINGLE_FORW",perf_counter()-t,flush=True)
    reference=next(c[0] for k,c in s.cache.items() if k==tuple(x))
    rows.append((p.signal_vector(q)-p.signal_vector(reference))/s.nominal/2e-5)
numeric=np.array(rows).T
print("RATIO",np.linalg.norm(jac-numeric,axis=0)/np.linalg.norm(numeric,axis=0),flush=True)
s.close()
