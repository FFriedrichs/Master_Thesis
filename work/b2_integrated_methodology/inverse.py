"""Local J2: no truth, operating margins, scenario indices or simulator access."""

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "b2_mathematical_framework"))
from profile_inverse import MAX_BETA, Profile

SB = 0.001
SD_CAL = 0.0001
NC = 5
BOUNDS = np.array([0.5, 0.5, MAX_BETA])


def design(y0, h_scaled):
    sigma = 1e-4 * y0
    a = h_scaled / sigma[:, None]
    g = np.zeros(len(y0))
    d = np.zeros_like(a)
    g[NC] = SB * y0[NC] / sigma[NC]
    d[NC] = SB * a[NC]
    return a, g, d, sigma


def information(A, v, p):
    """Check Schur against projected design, including the calibration row."""
    c = A.T @ v
    den = v @ v + p
    H = A.T @ A
    F = H - np.outer(c, c) / den if den else H
    u = np.r_[v, np.sqrt(p)]
    P = np.eye(len(u))
    if den:
        P -= np.outer(u, u) / den
    Z = P @ np.vstack([A, [0.0, 0.0]])
    np.testing.assert_allclose(Z.T @ Z, F, rtol=1e-10, atol=1e-10)
    lam, V = np.linalg.eigh(F)
    for col in V.T:
        if col[np.argmax(abs(col))] < 0:
            col *= -1
    full = bool(lam[0] > 1e-12 * lam[1] and lam[1] > 0)
    unique = bool(lam[1] - lam[0] > 1e-12 * lam[1])
    meta = {
        "full": full,
        "unique": unique,
        "lambda_w": lam[0],
        "lambda_s": lam[1],
        "F11": F[0, 0],
        "F12": F[0, 1],
        "F22": F[1, 1],
        "weak_e": V[0, 0] if unique else np.nan,
        "weak_f": V[1, 0] if unique else np.nan,
        "strong_e": V[0, 1] if unique else np.nan,
        "strong_f": V[1, 1] if unique else np.nan,
    }
    if not full:
        return meta, None, None
    K = np.linalg.solve(F, A.T - np.outer(c, v) / den if den else A.T)
    k = -np.linalg.solve(F, c * p / den) if den else np.zeros(2)
    cov = K @ K.T
    if p:
        cov += np.outer(k, k) / p
    np.testing.assert_allclose(cov, np.linalg.solve(F, np.eye(2)), rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(
        np.column_stack([K, k / np.sqrt(p) if p else k]),
        np.linalg.solve(Z.T @ Z, Z.T),
        rtol=1e-8,
        atol=1e-10,
    )
    meta.update(sd_e=np.sqrt(cov[0, 0]), sd_f=np.sqrt(cov[1, 1]), cov_ef=cov[0, 1])
    return meta, K, k


def fit(y0, h_scaled, y, calibration):
    A, g, D, sigma = design(y0, h_scaled)
    x = (y - y0) / sigma
    p = 0 if calibration is None else (SB / SD_CAL) ** 2
    bc = 0 if calibration is None else calibration / SB
    if not information(A, g, p)[0]["full"]:
        return {"ok": False, "issue": "nonidentifiable"}

    def residual(z):
        return np.r_[A @ z[:2] + z[2] * (g + D @ z[:2]) - x, np.sqrt(p) * (z[2] - bc)]

    def jac(z):
        return np.vstack([np.column_stack([A + z[2] * D, g + D @ z[:2]]), [0, 0, np.sqrt(p)]])

    fit = least_squares(
        residual,
        np.zeros(3),
        jac=jac,
        bounds=(-BOUNDS, BOUNDS),
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-13,
        max_nfev=500,
    )
    # Historical 5.1 box solver with exactly the 5.5a precision and centred penalty.
    prof = Profile(A, g, D, x[None, :], -BOUNDS[:2], BOUNDS[:2])
    prof.xg += p * bc
    phi, beta = prof.exact(p)
    check = np.r_[phi[0], beta[0]]
    loss, other = [float(np.sum(residual(z) ** 2)) for z in (fit.x, check)]
    consistent = abs(loss - other) <= 1e-7 * (1 + min(loss, other))
    j = jac(fit.x)[:-1]
    info, _, _ = information(j[:, :2], j[:, 2], p)
    ok = fit.success and consistent and info["full"]
    active = BOUNDS - abs(fit.x) <= 1e-7
    return dict(
        ok=ok,
        issue="" if ok else "solver_profile_or_rank",
        phi_e=fit.x[0],
        phi_f=fit.x[1],
        gain=SB * fit.x[2],
        loss=loss,
        profile_loss=other,
        profile_max_gap=max(abs(fit.x - check)),
        evaluations=fit.nfev,
        optimality=fit.optimality,
        bound_e=active[0],
        bound_f=active[1],
        bound_gain=active[2],
        **{"fit_" + k: v for k, v in info.items()},
    )
