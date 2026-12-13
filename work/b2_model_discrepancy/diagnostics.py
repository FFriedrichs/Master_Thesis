"""Sensor-space projections and local health-error propagation."""
from itertools import product

import numpy as np


def residualize(a, v):
    if v is None:
        return a
    return a - np.outer(v, (v @ a) / (v @ v)) if a.ndim == 2 else a - v * ((v @ a) / (v @ v))


def limited_mean(correction, a, g, fraction, supported):
    """Fixed W-only correction with a capped fraction of joint diagnostic projection."""
    directions = np.column_stack((a, g)) if np.linalg.norm(g) else a
    # Restrict the projection itself to supported measurements so it cannot change the fallback.
    directions = directions * supported[:, None]
    basis, singular, _ = np.linalg.svd(directions, full_matrices=False)
    basis = basis[:, singular > 1e-10 * singular[0]]
    overlap = basis @ (basis.T @ correction)
    return correction - (1 - fraction) * overlap


def information(a, v):
    matrix = residualize(a, v)
    u, s, vt = np.linalg.svd(matrix, full_matrices=False)
    assert np.isfinite(s).all()
    return matrix, u, s, vt


def bounded_tangent(design, error, lo, hi, free):
    """Exact minimizer of the two- or three-coordinate linearized box problem."""
    if np.all((free >= lo) & (free <= hi)):
        return free
    gram, rhs = design.T @ design, design.T @ error
    best, objective = None, np.inf
    for status in product((-1, 0, 1), repeat=len(lo)):
        status = np.array(status)
        rest = status == 0
        z = np.where(status < 0, lo, hi)
        if rest.any():
            z[rest] = np.linalg.solve(gram[np.ix_(rest, rest)],
                                     rhs[rest] - gram[np.ix_(rest, ~rest)] @ z[~rest])
        if np.any((z < lo - 1e-10) | (z > hi + 1e-10)):
            continue
        obj = z @ gram @ z - 2 * z @ rhs
        if obj < objective:
            best, objective = z, obj
    assert best is not None
    return best


def projection(a0, g, d, x, truth_z, true_beta, sd, free_gain, lo, hi, gain_bound,
               compute_box):
    """Retrospective linearization at truth, with an optional bounded tangent oracle."""
    beta = true_beta if free_gain else 0.
    a = a0 + beta * d
    v = g + d @ truth_z if free_gain else None
    e = x - a @ truth_z - beta * g
    health, u, s, vt = information(a, v)
    r = residualize(e, v)
    signs = np.where(vt[:, 1] < 0, -1., 1.)
    amps = (u.T @ r) * signs
    orth = r - u @ (u.T @ r)
    gain_amp = v @ e / np.linalg.norm(v) if free_gain else 0.
    health_error = vt.T @ ((u.T @ r) / s)
    local = np.column_stack((a, v)) if free_gain else a
    mismatch = np.linalg.lstsq(local, e, rcond=None)[0]
    np.testing.assert_allclose(health_error, mismatch[:2], atol=1e-8, rtol=1e-7)
    np.testing.assert_allclose(e @ e, amps @ amps + orth @ orth + gain_amp ** 2, atol=1e-7, rtol=1e-9)
    bounded = np.full(2, np.nan)
    if compute_box:
        lower, upper = lo - truth_z, hi - truth_z
        if free_gain:
            lower, upper = np.r_[lower, -gain_bound - beta], np.r_[upper, gain_bound - beta]
        bounded = bounded_tangent(local, e, lower, upper, mismatch)[:2] * sd * 100
    channel = e @ a / np.linalg.norm(a, axis=0)
    return dict(eff_direction=channel[0], flow_direction=channel[1], gain_direction=gain_amp,
                weak_score=amps[1], strong_score=amps[0], orthogonal_norm=np.linalg.norm(orth),
                weak_energy_fraction=amps[1] ** 2 / max(e @ e, 1e-30),
                gain_energy_fraction=gain_amp ** 2 / max(e @ e, 1e-30),
                orthogonal_energy_fraction=(orth @ orth) / max(e @ e, 1e-30),
                weak_flow_loading=abs(vt[1, 1]), s_min=s[1], s_max=s[0], error_norm=np.linalg.norm(e),
                weak_gain=1 / s[1], flow_weight_norm_pp=np.linalg.norm((vt.T / s)[1]) * sd[1] * 100,
                linear_eff_pp=health_error[0] * sd[0] * 100, linear_flow_pp=health_error[1] * sd[1] * 100,
                bounded_eff_pp=bounded[0], bounded_flow_pp=bounded[1])


def sensitivity_change(a, g, alternatives):
    a0, _, s, _ = information(a, g)
    operator = np.linalg.pinv(a0)
    a_norm = np.linalg.norm(a0, axis=0)
    cosines, drifts, gains, leaks = [], [], [], []
    for child in alternatives:
        adj = residualize(child, g)
        cosines.append((a0 * adj).sum(axis=0) / (a_norm * np.linalg.norm(adj, axis=0)))
        drifts.append(np.linalg.norm(adj - a0, axis=0) / a_norm)
        gains.append(np.linalg.svd(adj, compute_uv=False)[1] / s[1])
        leakage = (operator @ adj) - np.eye(2)
        leaks.append([abs(leakage[0, 1]), abs(leakage[1, 0])])
    return dict(min_cosine=np.min(cosines), max_rel_drift=np.max(drifts),
                min_child_to_anchor_smin=np.min(gains), max_flow_to_eff=np.max(leaks, axis=0)[0],
                max_eff_to_flow=np.max(leaks, axis=0)[1])
