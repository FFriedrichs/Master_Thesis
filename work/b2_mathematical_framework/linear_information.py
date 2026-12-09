"""Weighted geometry and estimable linear indicators for a two-target model."""
from dataclasses import dataclass

import numpy as np

OFFSET_SCALE = .001
RCOND = 1e-10
MODES = ("known", "free_offset", "shrink_offset")


def dot_angle(a, b):
    denom = np.linalg.norm(a) * np.linalg.norm(b)
    if denom <= 0.:
        return np.nan
    return np.degrees(np.arccos(np.clip(a @ b / denom, -1., 1.)))


def singular(matrix, width):
    s = np.linalg.svd(matrix, compute_uv=False)
    m = np.pad(s, (0, max(0, width - len(s))))[:width]
    rank = int(np.sum(m > m[0] * RCOND))
    return m, rank, (float(m[0]/m[-1]) if rank == width else np.inf)


def project(a, u, penalty=0.):
    energy = float(u @ u)
    if energy == 0.:
        return a.copy()
    fraction = 1. - np.sqrt(penalty/(energy + penalty))
    return a - np.outer(u, (u @ a)*(fraction/energy))


@dataclass
class Geometry:
    a: np.ndarray
    u: np.ndarray
    eff: np.ndarray
    info: np.ndarray
    weights: np.ndarray | None
    noise: np.ndarray | None
    augmented_singular: np.ndarray
    augmented_rank: int
    s: np.ndarray
    rank: int
    condition: float

    @property
    def response(self):
        return None if self.weights is None else self.weights @ np.column_stack((self.a, self.u))


def geometry(a, u, mode, penalty=0.):
    if mode == "known":
        effective = a.copy()
        q = 0.
    else:
        q = penalty if mode == "shrink_offset" else 0.
        effective = project(a, u, q)
    s, rank, cond = singular(effective, 2)
    extended = np.column_stack((a, u))
    ext_s, ext_rank, _ = singular(extended, 3)
    weights = None
    if rank == 2:
        pinv = np.linalg.pinv(effective, rcond=RCOND)
        weights = pinv if mode == "known" else project(pinv.T, u, q).T
    return Geometry(a, u, effective, effective.T @ effective, weights,
                    weights @ weights.T if weights is not None else None,
                    ext_s, ext_rank, s, rank, cond)


def design_fields(g):
    return dict(rank_health=g.rank, rank_extended=g.augmented_rank, sigma_h1=g.s[0], sigma_h2=g.s[1],
                condition_health=g.condition, sigma_extended_1=g.augmented_singular[0],
                sigma_extended_2=g.augmented_singular[1], sigma_extended_3=g.augmented_singular[2],
                condition_extended=(g.augmented_singular[0]/g.augmented_singular[2]
                                    if g.augmented_rank == 3 else np.inf),
                angle_health_deg=dot_angle(g.a[:, 0], g.a[:, 1]),
                angle_effective_deg=dot_angle(g.eff[:, 0], g.eff[:, 1]),
                angle_eff_to_offset_deg=dot_angle(g.a[:, 0], g.u),
                angle_flow_to_offset_deg=dot_angle(g.a[:, 1], g.u))


def information_fields(g, known):
    info, base = g.info, known.info
    weakest = np.linalg.eigvalsh(info)[0]
    base_weakest = np.linalg.eigvalsh(base)[0]
    loss = base - info
    return dict(F_eff_eff=info[0, 0], F_eff_flow=info[0, 1], F_flow_flow=info[1, 1],
                eff_fraction=info[0, 0]/base[0, 0] if base[0, 0] > 0 else np.nan,
                flow_fraction=info[1, 1]/base[1, 1] if base[1, 1] > 0 else np.nan,
                min_eig_fraction=max(0., weakest)/base_weakest if known.rank == 2 else np.nan,
                trace_fraction=np.trace(info)/np.trace(base) if np.trace(base) > 0. else np.nan,
                loss_eff_eff=loss[0, 0], loss_eff_flow=loss[0, 1], loss_flow_flow=loss[1, 1])


def noise_fields(g, known, scale):
    if g.noise is None:
        return dict(sd_eff=np.nan, sd_flow=np.nan, corr_errors=np.nan,
                    sd_eff_multiplier=np.nan, sd_flow_multiplier=np.nan,
                    sqrt_inverse_information_eff=np.nan, sqrt_inverse_information_flow=np.nan)
    sd = np.sqrt(np.diag(g.noise))
    base = np.sqrt(np.diag(known.noise))
    inverse_info = np.sqrt(np.diag(np.linalg.pinv(g.eff, rcond=RCOND) @
                                   np.linalg.pinv(g.eff, rcond=RCOND).T))
    return dict(sd_eff=sd[0]*scale[0], sd_flow=sd[1]*scale[1], corr_errors=g.noise[0, 1]/np.prod(sd),
                sd_eff_multiplier=sd[0]/base[0], sd_flow_multiplier=sd[1]/base[1],
                sqrt_inverse_information_eff=inverse_info[0]*scale[0],
                sqrt_inverse_information_flow=inverse_info[1]*scale[1])


def response_fields(response):
    out = {}
    for j, target in enumerate(("eff", "flow")):
        for i, component in enumerate(("eff", "flow", "offset")):
            out[f"{target}_to_{component}"] = np.nan if response is None else response[j, i]
    return out


class Records:
    def __init__(self):
        self.sensitivity = []
        self.information = []
        self.noise = []
        self.responses = []
        self.weights = []

    def designs(self, tags, a, g, scale, penalty):
        known = geometry(a, g, "known")
        geoms = {}
        for mode in MODES:
            fit = known if mode == "known" else geometry(a, g, mode, penalty)
            fields = dict(**tags, mode=mode, penalty=penalty if mode == "shrink_offset" else 0.)
            self.sensitivity.append(dict(**fields, **design_fields(fit)))
            self.information.append(dict(**fields, **information_fields(fit, known)))
            self.noise.append(dict(**fields, **noise_fields(fit, known, scale)))
            self.responses.append(dict(**fields, design_variant="nominal", **response_fields(fit.response)))
            geoms[mode] = fit
        return geoms

    def channel_weights(self, tags, weights, names):
        if weights is not None:
            for j, name in enumerate(names):
                c = weights[:, :, j]
                self.weights.append(dict(**tags, sensor=name,
                    weight_sum_eff=c[0].sum(), weight_sum_flow=c[1].sum(),
                    weight_l1_eff=np.sum(np.abs(c[0])), weight_l1_flow=np.sum(np.abs(c[1])),
                    weight_l2_eff=np.linalg.norm(c[0]), weight_l2_flow=np.linalg.norm(c[1])))
