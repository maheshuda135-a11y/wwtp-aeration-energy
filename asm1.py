"""Activated Sludge Model No. 1 (ASM1), as used in the IWA benchmark BSM1.

Henze et al. (1987); parameter values at 15 degC from Alex et al. (2008),
"Benchmark Simulation Model no. 1 (BSM1)", Lund University, LTH-IEA-7229.

State order (13 components), units g/m3 (COD, N) except S_ALK in mol/m3:
    0 S_I   soluble inert organic matter         (g COD/m3)
    1 S_S   readily biodegradable substrate      (g COD/m3)
    2 X_I   particulate inert organic matter     (g COD/m3)
    3 X_S   slowly biodegradable substrate       (g COD/m3)
    4 X_BH  heterotrophic biomass                (g COD/m3)
    5 X_BA  autotrophic (nitrifying) biomass     (g COD/m3)
    6 X_P   inert products of biomass decay      (g COD/m3)
    7 S_O   dissolved oxygen                     (g O2/m3)
    8 S_NO  nitrate + nitrite nitrogen           (g N/m3)
    9 S_NH  ammonium + ammonia nitrogen          (g N/m3)
   10 S_ND  soluble biodegradable organic N      (g N/m3)
   11 X_ND  particulate biodegradable organic N  (g N/m3)
   12 S_ALK alkalinity                           (mol/m3)
"""
import numpy as np

NAMES = ["S_I", "S_S", "X_I", "X_S", "X_BH", "X_BA", "X_P",
         "S_O", "S_NO", "S_NH", "S_ND", "X_ND", "S_ALK"]
IDX = {n: i for i, n in enumerate(NAMES)}
N_STATES = len(NAMES)

# Particulate components (they settle) and soluble components (they don't)
PARTICULATE = [2, 3, 4, 5, 6, 11]
SOLUBLE = [0, 1, 7, 8, 9, 10, 12]
TSS_COMPONENTS = [2, 3, 4, 5, 6]  # TSS = 0.75 * sum(X_I, X_S, X_BH, X_BA, X_P)
TSS_FACTOR = 0.75

# Default parameters at 15 degC (BSM1, Alex et al. 2008, Table 2)
PARAMS = dict(
    Y_A=0.24, Y_H=0.67, f_P=0.08, i_XB=0.08, i_XP=0.06,
    mu_H=4.0, K_S=10.0, K_OH=0.2, K_NO=0.5, b_H=0.3,
    eta_g=0.8, eta_h=0.8, k_h=3.0, K_X=0.1,
    mu_A=0.5, K_NH=1.0, b_A=0.05, K_OA=0.4, k_a=0.05,
)

# Rate parameters that change with temperature, with Arrhenius-type
# coefficients theta (k_T = k_15 * theta**(T-15)), typical literature values
# (Henze et al. 1987; Hauduc et al. 2011).
THETA = dict(mu_H=1.072, b_H=1.12, mu_A=1.103, b_A=1.12, k_h=1.116, k_a=1.072)


def params_at(T_c, base=None):
    """Return a copy of the parameter set corrected to temperature T_c (degC)."""
    p = dict(PARAMS if base is None else base)
    for k, th in THETA.items():
        p[k] = p[k] * th ** (T_c - 15.0)
    return p


def reaction_rates(C, p):
    """Net conversion rates (g/m3/d) for every component.

    C has shape (..., 13): works for one reactor or several at once.
    """
    S_S, X_S, X_BH, X_BA = C[..., 1], C[..., 3], C[..., 4], C[..., 5]
    S_O, S_NO, S_NH, S_ND, X_ND = C[..., 7], C[..., 8], C[..., 9], C[..., 10], C[..., 11]

    # Clip tiny negative values from the solver so Monod terms stay sane
    S_S = np.maximum(S_S, 0.0); S_O = np.maximum(S_O, 0.0)
    S_NO = np.maximum(S_NO, 0.0); S_NH = np.maximum(S_NH, 0.0)
    X_BH_safe = np.maximum(X_BH, 1e-9)

    sw_O_H = S_O / (p["K_OH"] + S_O)          # oxygen switch (heterotrophs)
    sw_noO_H = p["K_OH"] / (p["K_OH"] + S_O)  # "no oxygen" switch
    sw_NO = S_NO / (p["K_NO"] + S_NO)
    monod_S = S_S / (p["K_S"] + S_S)

    r1 = p["mu_H"] * monod_S * sw_O_H * X_BH                       # aerobic growth heterotrophs
    r2 = p["mu_H"] * monod_S * sw_noO_H * sw_NO * p["eta_g"] * X_BH  # anoxic growth (denitrification)
    r3 = p["mu_A"] * S_NH / (p["K_NH"] + S_NH) * S_O / (p["K_OA"] + S_O) * X_BA  # nitrification
    r4 = p["b_H"] * X_BH                                            # decay heterotrophs
    r5 = p["b_A"] * X_BA                                            # decay autotrophs
    r6 = p["k_a"] * S_ND * X_BH                                     # ammonification
    ratio = X_S / X_BH_safe
    r7 = p["k_h"] * ratio / (p["K_X"] + ratio) * (sw_O_H + p["eta_h"] * sw_noO_H * sw_NO) * X_BH  # hydrolysis
    r8 = r7 * X_ND / np.maximum(X_S, 1e-9)                          # hydrolysis of organic N

    Y_A, Y_H, f_P, i_XB, i_XP = p["Y_A"], p["Y_H"], p["f_P"], p["i_XB"], p["i_XP"]
    R = np.zeros_like(C)
    R[..., 0] = 0.0
    R[..., 1] = -(r1 + r2) / Y_H + r7
    R[..., 2] = 0.0
    R[..., 3] = (1 - f_P) * (r4 + r5) - r7
    R[..., 4] = r1 + r2 - r4
    R[..., 5] = r3 - r5
    R[..., 6] = f_P * (r4 + r5)
    R[..., 7] = -(1 - Y_H) / Y_H * r1 - (4.57 - Y_A) / Y_A * r3
    R[..., 8] = -(1 - Y_H) / (2.86 * Y_H) * r2 + r3 / Y_A
    R[..., 9] = -i_XB * (r1 + r2) - (i_XB + 1 / Y_A) * r3 + r6
    R[..., 10] = -r6 + r8
    R[..., 11] = (i_XB - f_P * i_XP) * (r4 + r5) - r8
    R[..., 12] = (-i_XB / 14 * r1
                  + ((1 - Y_H) / (14 * 2.86 * Y_H) - i_XB / 14) * r2
                  - (i_XB / 14 + 1 / (7 * Y_A)) * r3
                  + r6 / 14)
    return R


def oxygen_uptake_rate(C, p):
    """Oxygen consumed by the biology (g O2/m3/d), positive number."""
    return -reaction_rates(C, p)[..., 7]
