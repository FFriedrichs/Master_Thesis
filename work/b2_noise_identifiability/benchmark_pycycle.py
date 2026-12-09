from time import perf_counter
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"b2_operating_identifiability"))
import run_operating_identifiability as p

t=perf_counter()
prob=p.setup(HERE.parent/"b2_pycycle"/"upstream-pycycle")
p.set_boundary(prob,p.BASE)
axes=p.map_axes(prob)
base=p.simulate(prob,p.BASE,(1,1),'benchmark',axes)
print("SETUP",perf_counter()-t,flush=True)
storage=prob.model.get_nonlinear_vectors()[1]
state=storage.asarray(copy=True)
arch=p.read_csv(Path(p.__file__).parent/'simulation_runs.csv')
truth=next(r for r in arch if r["point"]=="REF" and r["factor_eff"]==r["factor_flow"]=="0.97")
nom=p.signal_vector(base)
response=(p.signal_vector(truth)-nom)/nom
count=0
def forward(x):
    global count
    start=perf_counter()
    storage.set_val(state)
    case=p.simulate(prob,p.BASE,tuple(1+x),'benchmark',axes)
    count+=1
    print("FORWARD",count,perf_counter()-start,flush=True)
    if not case['valid']:
        raise RuntimeError(case['error'])
    return (p.signal_vector(case)-nom)/nom
t=perf_counter()
sol=least_squares(lambda x:(forward(x)-response)/.001,[-.025,-.025],
                  bounds=(-.04,0),diff_step=1e-3,max_nfev=12,xtol=1e-7,ftol=1e-7,gtol=1e-6)
print("OPTIMIZATION",perf_counter()-t,count,sol.success,sol.status,sol.x,np.linalg.norm(sol.fun),flush=True)
prob.cleanup()
