"""Batched analytic target-box solves and bounded exact relative-offset profiles."""
import numpy as np

from linear_information import RCOND

MAX_BETA = 50.  # Relative Nc offset within +/- 5%; scale beta = b / 0.001.
PROFILE_GRID = np.linspace(-MAX_BETA, MAX_BETA, 41)


def box_minimum(g, h, lo, hi):
    """Minimize z'Gz - 2h'z over a rectangle for each observation."""
    g = np.broadcast_to(g, (len(h), 2, 2))
    empty = np.full((len(h), 5, 2), np.nan)
    determinant = g[:, 0, 0]*g[:, 1, 1] - g[:, 0, 1]**2
    invertible = determinant > RCOND**2*(np.trace(g, axis1=1, axis2=2)**2)
    g00, g01, g11 = g[:, 0, 0], g[:, 0, 1], g[:, 1, 1]
    safe = np.where(invertible, determinant, 1.)
    free = np.column_stack(((h[:, 0]*g11 - h[:, 1]*g01)/safe,
                            (h[:, 1]*g00 - h[:, 0]*g01)/safe))
    okay = invertible & np.all((free >= lo) & (free <= hi), axis=1)
    empty[okay, 0] = free[okay]
    for j, face in enumerate((lo, hi)):
        for dim in (0, 1):
            other = 1 - dim
            k = 1 + j*2 + dim
            empty[:, k, dim] = face[dim]
            diagonal = g[:, other, other]
            fitted = np.divide(h[:, other] - face[dim]*g[:, dim, other], diagonal,
                               out=np.full(len(h), lo[other]), where=diagonal > 0)
            empty[:, k, other] = np.clip(fitted, lo[other], hi[other])
    with np.errstate(invalid="ignore"):
        obj = np.einsum("nki,nij,nkj->nk", empty, g, empty) - 2*np.einsum("nki,ni->nk", empty, h)
    at = np.nanargmin(obj, axis=1)
    return empty[np.arange(len(h)), at], obj[np.arange(len(h)), at]


def active_box(z, lo, hi):
    return np.any((np.abs(z - lo) < 1e-7) | (np.abs(z - hi) < 1e-7), axis=-1)


class Profile:
    def __init__(self, a, g, d, x, lo, hi):
        self.a, self.g, self.d, self.x = a, g, d, x
        self.lo, self.hi = lo, hi
        self.gg = g @ g
        self.xg = x @ g
        self.ag = a.T @ g
        self.g0 = a.T @ a
        self.g1 = a.T @ d + d.T @ a
        self.g2 = d.T @ d
        self.h0 = x @ a
        self.h1 = x @ d - self.ag
        self.h2 = -d.T @ g

    def at(self, beta, penalty):
        b = beta[:, None]
        g = self.g0 + b[:, :, None]*(self.g1 + b[:, :, None]*self.g2)
        h = self.h0 + b*(self.h1 + b*self.h2)
        z, loss = box_minimum(g, h, self.lo, self.hi)
        return z, loss + beta*(beta*(self.gg + penalty) - 2*self.xg)

    def known(self):
        return self.at(np.zeros(len(self.x)), 0.)[0]

    def linear_free(self, penalty):
        if self.gg == 0.:
            return self.known(), np.full(len(self.x), np.nan)
        norm = self.gg + penalty
        g = self.g0 - np.outer(self.ag, self.ag)/norm
        h = self.h0 - self.xg[:, None]*self.ag[None, :]/norm
        z = box_minimum(g, h, self.lo, self.hi)[0]
        beta = (self.xg - z @ self.ag)/norm
        return z, beta

    def exact(self, penalty):
        # Identifying the lowest grid bracket permits non-unimodal global profiles.
        # Alternate isolated sub-grid minima are assessed by independent multistart checks.
        grid = np.broadcast_to(PROFILE_GRID[:, None], (len(PROFILE_GRID), len(self.x)))
        scores = np.stack([self.at(b, penalty)[1] for b in grid])
        at = np.argmin(scores, axis=0)
        lower, upper = PROFILE_GRID[np.maximum(0, at - 1)], PROFILE_GRID[np.minimum(len(grid)-1, at+1)]
        for _ in range(34):
            p = (2*lower + upper)/3
            q = (lower + 2*upper)/3
            left = self.at(p, penalty)[1] <= self.at(q, penalty)[1]
            lower, upper = np.where(left, lower, p), np.where(left, q, upper)
        trial = np.stack(((lower+upper)/2, PROFILE_GRID[at]))
        values = [self.at(b, penalty) for b in trial]
        choice = values[0][1] <= values[1][1]
        z = np.where(choice[:, None], values[0][0], values[1][0])
        beta = np.where(choice, trial[0], trial[1])
        return z, beta

    def reconstructed_rms(self, z, beta, exact):
        beta = np.nan_to_num(beta, nan=0.)
        pred = z @ self.a.T + beta[:, None]*self.g
        if exact:
            pred += beta[:, None]*(z @ self.d.T)
        return np.sqrt(np.mean((self.x - pred)**2, axis=1))
