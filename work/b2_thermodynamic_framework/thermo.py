"""Small SI thermodynamic functions used for explicit, interpretable approximations."""
import numpy as np
from scipy.special import lambertw

ABS_R_TO_K = 5 / 9
PSIA_TO_PA = 6894.757293168
LBM_TO_KG = .45359237
HP_TO_W = 745.699871582
T_REF, P_REF = 288.15, 101325.
CP, GAMMA, R_AIR = 1005., 1.4, 287.05
KAPPA = (GAMMA - 1) / GAMMA


def states(t_in, t_out, p_in, p_out, mass, speed):
    rise = t_out - t_in
    ratio = p_out / p_in
    return dict(delta_T_K=rise, work_kJ_kg=CP * rise / 1e3, pressure_ratio=ratio,
                eta_is=(t_in * (ratio**KAPPA - 1)) / rise,
                Nc_corr_rpm=speed / np.sqrt(t_in / T_REF),
                W25_corr_kg_s=mass * np.sqrt(t_in / T_REF) / (p_in / P_REF),
                HPC_power_MW=mass * CP * rise / 1e6)


def variable_cp(t_in, t_out, ratio, slope=.18):
    """Illustrative dry-air cp=1005+slope*(T-300), over the temperature range studied."""
    intercept = CP - 300 * slope
    # Invert integral(cp/T dT)=R_air log(PR) for the isentropic outlet temperature.
    c = slope / intercept
    t_is = lambertw(c * t_in * np.exp(c * t_in + R_AIR * np.log(ratio) / intercept)).real / c
    h_diff = (t_out - t_in) * (intercept + slope * (t_in + t_out) / 2)
    h_is = (t_is - t_in) * (intercept + slope * (t_in + t_is) / 2)
    return h_diff, h_is / h_diff


def log_chain(log_state, state_gradient):
    """d log outputs from log(Tti,Pti,W,eta,PR); no overlapping sensors as regressors."""
    t_in, _, _, eta, ratio = np.exp(log_state)
    rise_ratio = (ratio**KAPPA - 1) / eta
    temp_share = rise_ratio / (1 + rise_ratio)
    k_pi = KAPPA * ratio**KAPPA / (ratio**KAPPA - 1)
    j = np.array([[1., 0., 0., -temp_share, temp_share * k_pi],  # Tto
                  [0., 1., 0., 0., 1.],                        # Pto
                  [.5, -1., 1., 0., 0.],                       # Wc
                  [1., 0., 1., -1., k_pi],                     # shaft power
                  [1., 0., 0., -1., k_pi]])                    # specific work
    return j @ state_gradient
