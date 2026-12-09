"""Common definitions shared by direct simulator runs and the Monte-Carlo analysis."""

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

HERE = Path(__file__).resolve().parent
PHASE1 = HERE.parent/"b2_operating_identifiability"
PHASE2 = HERE.parent/"b2_noise_identifiability"
CONFIG = json.loads((HERE/"protocol.json").read_text())
POINTS=tuple(CONFIG["points"])
SENSORS=("T24_degR","T30_degR","T48_degR","P24_psia","Ps30_psia","Nc_rpm","Wf_lbm_s")
TAGS=("eff","flow")
ALL=np.arange(len(SENSORS))
WITHOUT_NC=np.flatnonzero(ALL!=5)
LO,HI=CONFIG["primary_factor_bounds"]
SENSOR_DESIGNS={"all":ALL,"no_Nc":WITHOUT_NC}
GROUPS={**{point:(point,) for point in POINTS},"REFx3":("REF",)*3,"varied3":POINTS}
CASES={"nominal":(1.,1.),**CONFIG["held_out_factors"]}
LEVELS=tuple(f"iid_{sd:g}" for sd in CONFIG["noise_sd_pct"])


def whiten(chol, values):
    return solve_triangular(chol, values, lower=True, check_finite=False)


@dataclass(frozen=True)
class Observations:
    group: str
    case: str
    sensors: str
    noise: str

    @property
    def points(self):
        return GROUPS[self.group]

    @property
    def indices(self):
        return np.concatenate([7*i+SENSOR_DESIGNS[self.sensors] for i in range(len(self.points))])

    def random_inputs(self, count):
        """Share standard-normal rows across sensors, groups of equal size, and noise levels."""
        digest=hashlib.sha256(self.case.encode()).digest()
        seed=int.from_bytes(digest[:4],"little") ^ CONFIG["base_seed"]
        return np.random.default_rng(seed).standard_normal((count,len(self.points)*len(SENSORS))),seed

    def covariance(self):
        n=len(self.points)
        m=n*len(SENSORS)
        if self.noise=="offset":
            sd=CONFIG["offset_independent_sd_pct"]/100
            shared=CONFIG["offset_sd_pct"]/100
            return sd**2*np.eye(m)+shared**2*np.kron(np.ones((n,n)),np.eye(len(SENSORS)))
        sd=.001 if self.noise=="noise_free" else float(self.noise.split("_")[1])/100
        return sd**2*np.eye(m)

    def simulate(self, response, count):
        c=self.covariance()
        selected=self.indices
        chol=np.linalg.cholesky(c[np.ix_(selected,selected)])
        standard,seed=self.random_inputs(count)
        error=np.zeros_like(standard) if self.noise=="noise_free" else standard@np.linalg.cholesky(c).T
        return (np.asarray(response)[None,:]+error)[:,selected],chol,seed
