"""Small convex least-squares problems and training-only support geometry."""
from dataclasses import dataclass

import numpy as np
from scipy.spatial import ConvexHull, QhullError
from sklearn.neighbors import NearestNeighbors

TOL = 1e-10
K_LOCAL = 512
MIN_W_FRACTION = .75
MAX_TARGET_DISTANCE = .5
SHRINK = .15


def hull(points):
    points = np.unique(points, axis=0)
    if len(points) < 3:
        return None, None
    try:
        fit = ConvexHull(points)
    except QhullError:
        return None, None
    return points[fit.vertices], fit.equations


def clip(poly, equation):
    before = np.roll(poly, 1, axis=0)
    current_d = poly @ equation[:2] + equation[2]
    before_d = np.roll(current_d, 1)
    result = []
    for a, b, da, db in zip(before, poly, before_d, current_d):
        if (da <= TOL) != (db <= TOL):
            result.append(a + (b - a) * (da / (da - db)))
        if db <= TOL:
            result.append(b)
    return np.asarray(result).reshape(-1, 2)


def area(poly):
    if poly is None or len(poly) < 3:
        return 0.
    nxt = np.roll(poly, -1, axis=0)
    return abs(np.sum(poly[:, 0]*nxt[:, 1] - poly[:, 1]*nxt[:, 0])) / 2


def solution(g, b, vertices, equations):
    """Minimize z'Gz - 2b'z on a convex polygon by checking every edge."""
    start = vertices
    steps = np.roll(start, -1, axis=0) - start
    num = np.einsum("ni,ni->n", steps, b - start @ g)
    denom = np.einsum("ni,ni->n", steps, steps @ g)
    along = np.clip(np.divide(num, denom, out=np.zeros_like(num), where=denom > 1e-14), 0, 1)
    candidates = start + along[:, None] * steps
    free = np.linalg.lstsq(g, b, rcond=1e-12)[0]
    if (equations[:, :2] @ free + equations[:, 2] <= TOL).all():
        candidates = np.vstack((candidates, free))
    objective = np.einsum("ni,ni->n", candidates, candidates @ g) - 2 * candidates @ b
    opt = candidates[np.argmin(objective)]
    active = np.any(np.abs(equations[:, :2] @ opt + equations[:, 2]) <= 1e-7)
    return opt, bool(active)


@dataclass
class Region:
    box: tuple
    global_hull: tuple
    local_hull: tuple
    clouds: list
    w_fraction: float
    status: str

    def density(self, z):
        if not self.clouds:
            return np.nan, np.nan
        distances = [np.linalg.norm(cloud - z, axis=1).min() for cloud, _ in self.clouds]
        return float(np.mean(distances)), float(max(distances))


class Support:
    def __init__(self, model, w, y, engines, cycles):
        self.w = model.w_scale.transform(w)
        self.z = model.y_scale.transform(y)
        lo, hi = self.z.min(axis=0), self.z.max(axis=0)
        self.box = hull(np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]]))
        self.global_hull = hull(self.z)
        self.prior = np.median(self.z, axis=0)
        self.neighbor = NearestNeighbors(n_neighbors=K_LOCAL, algorithm="kd_tree").fit(self.w)
        # Match Phase 4: take ranks 0, 8, ..., 56 from each training flight.
        audit = []
        for e in np.unique(engines):
            own = np.flatnonzero(engines == e)
            _, start, counts = np.unique(cycles[own], return_index=True, return_counts=True)
            assert np.all(counts == 64)
            selected = own[(start[:, None] + np.arange(0, 64, 8)).ravel()]
            nn = NearestNeighbors(n_neighbors=K_LOCAL, algorithm="kd_tree").fit(self.w[engines != e])
            audit.extend(nn.kneighbors(self.w[selected])[0][:, -1])
        self.threshold = float(np.quantile(audit, .95))

    def neighborhoods(self, model, w):
        scaled = model.w_scale.transform(w)
        distances, indices = self.neighbor.kneighbors(scaled)
        inside_w = np.all((scaled >= self.w.min(axis=0)) & (scaled <= self.w.max(axis=0)), axis=1)
        good = inside_w & (distances[:, -1] <= self.threshold)
        clouds = {}
        for i in np.flatnonzero(good):
            points = np.unique(self.z[indices[i]], axis=0)
            clouds[i] = points, hull(points)[1]
        return good, clouds

    def region(self, rows, good, clouds):
        # Matching can repeat a measurement. Repeats retain their weight in the fit only.
        selected = np.unique(rows)
        eligible = selected[good[selected]]
        fraction = len(eligible)/len(selected)
        candidates = [clouds[i] for i in eligible]
        if fraction < MIN_W_FRACTION:
            return Region(self.box, self.global_hull, (None, None), candidates, fraction, "inadequate_W")
        polygon = self.global_hull[0]
        for _, eq in candidates:
            if eq is None:
                return Region(self.box, self.global_hull, (None, None), candidates, fraction, "degenerate_local")
            for edge in eq:
                polygon = clip(polygon, edge)
                if len(polygon) < 3:
                    break
            if area(polygon) <= TOL:
                return Region(self.box, self.global_hull, (None, None), candidates, fraction, "empty_intersection")
        return Region(self.box, self.global_hull, hull(polygon), candidates, fraction, "available")


def covariance(errors, scale):
    std = errors / scale
    sample = np.cov(std, rowvar=False, ddof=1)
    diagonal = np.diag(np.maximum(np.diag(sample), 1e-10))
    return {"diag": diagonal, "shrink": (1 - SHRINK)*sample + SHRINK*diagonal}


class Objective:
    def __init__(self, model, inner_models, w, measured, channels, cov):
        sd = model.r_scale.scale_[channels]
        z_scale = model.y_scale.scale_
        mean = model.y_scale.mean_
        chol = np.linalg.cholesky(cov[np.ix_(channels, channels)])
        self.whitener = np.linalg.solve(chol, np.diag(1 / sd))
        self.channels = channels
        center = model.predict(w, np.broadcast_to(mean, (len(w), 2)))[:, channels]
        self.design = np.linalg.solve(chol, model.native_sensitivity(w)[:, channels, :] *
                                      z_scale[None, None, :]/sd[None, :, None])
        center_diff = ((measured[:, channels] - center)/sd).T
        self.response = np.linalg.solve(chol, center_diff).T
        self.inner = [np.linalg.solve(chol, item.native_sensitivity(w)[:, channels, :] *
                                     z_scale[None, None, :]/sd[None, :, None]) for item in inner_models]

    def flight(self, rows):
        a = self.design[rows].reshape(-1, 2)
        b = self.response[rows].ravel()
        singular = np.linalg.svd(a, compute_uv=False) / np.sqrt(len(rows))
        norms = np.linalg.norm(a, axis=0)
        deltas = [child[rows].reshape(-1, 2) for child in self.inner]
        cosine = min(np.min(np.sum(child*a, axis=0)/np.maximum(norms*np.linalg.norm(child, axis=0), 1e-12))
                     for child in deltas)
        drift = max(np.max(np.linalg.norm(child-a, axis=0)/np.maximum(norms, 1e-12)) for child in deltas)
        return a, b, dict(sigma_min=singular[1], condition=singular[0]/max(singular[1], 1e-12),
                           min_deletion_cosine=cosine, max_deletion_drift=drift,
                           stable_axes=cosine >= .7 and drift <= .75)
