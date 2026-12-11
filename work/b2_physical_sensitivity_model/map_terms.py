"""Independent HPC map interpolation and caloric compressor-power sensitivity."""
import numpy as np
from scipy.special import lambertw

CP, GAS_R, GAMMA = 1005., 287.05, 1.4
KAPPA = (GAMMA - 1.)/GAMMA
OUTPUTS = ("effMap", "WcMap", "PRmap")


def cell(axis, x, direction):
    # At a knot use the requested directional cell without extrapolating at a boundary.
    idx = np.searchsorted(axis, x+np.sign(direction)*4e-13, side="right")-1
    return np.clip(idx, 0, len(axis)-2)


class Map:
    def __init__(self, alpha):
        from pycycle.maps.HPC_map import HPCMap
        index = np.flatnonzero(np.isclose(HPCMap.alphaMap, alpha, rtol=0., atol=1e-10))
        if len(index) != 1:
            raise ValueError(f"Expected a fixed alpha plane, found {alpha}")
        self.n, self.r = HPCMap.NcMap, HPCMap.RlineMap
        self.values = np.stack([getattr(HPCMap, key)[index[0]] for key in OUTPUTS])

    def evaluate(self, n, r, side=(1.,1.)):
        if not (self.n[0] <= n <= self.n[-1] and self.r[0] <= r <= self.r[-1]):
            raise ValueError("Map-coordinate extrapolation requested.")
        i, j = cell(self.n,n,side[0]), cell(self.r,r,side[1])
        dn, dr = self.n[i+1]-self.n[i], self.r[j+1]-self.r[j]
        wn, wr = (n-self.n[i])/dn, (r-self.r[j])/dr
        grid = self.values[:, i:i+2, j:j+2]
        weights_n, weights_r = np.array([1-wn,wn]), np.array([1-wr,wr])
        value = (weights_n @ grid) @ weights_r
        d_n = (np.array([-1.,1.]) @ grid) @ weights_r /dn
        d_r = (weights_n @ grid) @ np.array([-1.,1.]) /dr
        return value, np.column_stack((d_n,d_r))


def map_scales(row):
    # pyCycle applies the PR multiplier to PR-1, and Wc/Nc include the inlet correction.
    return np.array([row.off_design_s_eff, row.off_design_s_Wc, row.off_design_s_PR])


def calibrated_rises(t_in, pr):
    """Terms of d log isentropic enthalpy rise for two caloric models."""
    t_is = t_in * pr**KAPPA
    ideal = CP*(t_is-t_in)
    k_const = KAPPA*pr**KAPPA/(pr**KAPPA-1.)
    slope = .18  # Illustrative dry-air cp(T) sensitivity from Phase 5.2a, not a CEA fit.
    offset = CP-300*slope
    c = slope/offset
    ts = lambertw(c*t_in*np.exp(c*t_in+GAS_R*np.log(pr)/offset)).real/c
    rise = (ts-t_in)*(offset+slope*(ts+t_in)/2)
    k_t = (offset+slope*t_in)*(ts/t_in-1)*t_in/rise
    k_pi = GAS_R*ts/rise
    return ((ideal, 1., k_const), (rise, k_t, k_pi))
