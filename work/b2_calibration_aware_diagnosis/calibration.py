"""Centred gain calibration, local Schur information and error propagation."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK / 'b2_model_discrepancy'))
from models import OFFSET_SCALE, Profile
from profile_inverse import MAX_BETA


def calibrated(profile, observation, sd):
    """Reuse the historical bounded profile after expanding the calibration penalty."""
    precision = (OFFSET_SCALE / sd) ** 2
    assert np.isfinite(precision) and precision > 0
    original = profile.xg
    # (beta-beta_cal)^2 = beta^2 - 2*beta*beta_cal + constant.
    profile.xg = original + precision * (observation / OFFSET_SCALE)
    try:
        return profile.exact(precision)
    finally:
        profile.xg = original


def effective(a, v, tau):
    """Return Schur health matrix, derivative operators and recovered rank-one share."""
    s = v @ v
    cross = a.T @ v
    h = a.T @ a
    if tau == 0:
        fraction = 1.
    elif np.isinf(tau):
        fraction = 0.
    else:
        fraction = 1 / (1 + s * tau ** 2)
    projected = a - np.outer(v, cross / s)
    information = projected.T @ projected + fraction * np.outer(cross, cross) / s
    operator = np.linalg.solve(information, projected.T + fraction * np.outer(cross, v) / s)
    direct_cal = -np.linalg.solve(information, fraction * cross)
    np.testing.assert_allclose(information, h - (1 - fraction) * np.outer(cross, cross) / s,
                               atol=1e-8, rtol=1e-10)
    return information, operator, direct_cal, fraction


def local_curves(a, v, cal_sds, health_sd):
    known = np.linalg.eigvalsh(a.T @ a)[0]
    free = np.linalg.eigvalsh(effective(a, v, np.inf)[0])[0]
    previous = np.inf
    for sd_pct in (0., *cal_sds, np.inf):
        tau = sd_pct / 100 / OFFSET_SCALE
        info, k_sensor, k_cal, recovery = effective(a, v, tau)
        eigen, rotation = np.linalg.eigh(info)
        least = eigen[0]
        assert least <= previous + 1e-9 and least > 0
        previous = least
        variance = np.linalg.inv(info)
        trans = 100 * health_sd
        yield dict(cal_sd_pct=sd_pct, lambda_min=least, lambda_max=eigen[1], lambda_free=free,
                   lambda_known=known, lambda_fraction_known=least / known,
                   lambda_lost_fraction_recovered=(least - free) / (known - free),
                   rank1_fraction_recovered=recovery, weak_amplification=1 / np.sqrt(least),
                   eff_formal_sd_pp=np.sqrt(variance[0, 0]) * trans[0],
                   flow_formal_sd_pp=np.sqrt(variance[1, 1]) * trans[1],
                   weak_flow_loading=abs(rotation[1, 0]),
                   flow_sensor_weight_pp=np.linalg.norm(k_sensor[1]) * trans[1],
                   flow_cal_bias_per_pct=k_cal[1] * trans[1] / (100 * OFFSET_SCALE),
                   gain_direction_energy=v @ v)


def check_profile(profile, chosen_z, chosen_beta, observation, sd, row):
    """Independent multistart bounded nonlinear check on the joint residual."""
    def discrepancy(q):
        y = profile.a @ q[:2] + q[2] * (profile.g + profile.d @ q[:2])
        return np.r_[y - profile.x[row], (q[2] * OFFSET_SCALE - observation) / sd]

    lower, upper = np.r_[profile.lo, -MAX_BETA], np.r_[profile.hi, MAX_BETA]
    start = (profile.lo + profile.hi) / 2
    centre = np.clip(observation / OFFSET_SCALE, -MAX_BETA, MAX_BETA)
    fits = [least_squares(discrepancy, np.r_[start, q], bounds=(lower, upper),
                          ftol=1e-12, xtol=1e-12, gtol=1e-12) for q in (-25., 0., 25., centre)]
    independent = min(2 * fit.cost for fit in fits if fit.success)
    archived = np.linalg.norm(discrepancy(np.r_[chosen_z, chosen_beta])) ** 2
    gap = abs(archived - independent) / max(1., independent)
    assert gap < 1e-7, gap
    return gap


def verify_math():
    rng = np.random.default_rng(5501)
    a, v = rng.normal(size=(49, 2)), rng.normal(size=49) + rng.normal(size=2) @ rng.normal(size=(2, 49))
    e, epsilon = rng.normal(size=49), rng.normal()
    matrices = []
    for tau in (np.inf, 5., .5, .05, 0.):
        f, k, kc, _ = effective(a, v, tau)
        matrices.append(f)
        if tau == 0:
            direct = np.linalg.lstsq(a, e - v * epsilon, rcond=None)[0]
        elif np.isinf(tau):
            direct = np.linalg.lstsq(np.column_stack((a, v)), e, rcond=None)[0][:2]
        else:
            design = np.vstack((np.column_stack((a, v)), [0., 0., 1 / tau]))
            direct = np.linalg.lstsq(design, np.r_[e, epsilon / tau], rcond=None)[0][:2]
            np.testing.assert_allclose(k @ k.T + tau ** 2 * np.outer(kc, kc), np.linalg.inv(f),
                                       atol=1e-10, rtol=1e-10)
        np.testing.assert_allclose(k @ e + kc * epsilon, direct, atol=1e-9, rtol=1e-9)
    assert all(np.linalg.eigvalsh(new - old).min() > -1e-10 for old, new in zip(matrices, matrices[1:]))
    return dict(augmented_least_squares=True, model_variance_identity=True, loewner_monotonicity=True)
