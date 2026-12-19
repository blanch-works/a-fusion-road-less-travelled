"""Frozen verbatim pre-optimisation reference kernels for regression testing.

Copied verbatim from ``src/opentrap/disp_em.py`` prior to the Maxwellian performance
optimisation pass so the optimised kernel can always be verified against it.
"""

from __future__ import annotations

import math
import numpy as np
from scipy.special import ive, wofz

from opentrap.disp_es import ElectronLandauMode
from opentrap.species import C_LIGHT, E_CHARGE, Species
from opentrap.specfun import (
    SQRT_PI,
    auto_max_harmonic_gamma,
    cauchy_pwlinear,
    juttner_1d_grid,
    juttner_1d_superluminal_chi_par_factor,
)


def _ref_plasma_Z(zeta: complex | np.ndarray) -> complex | np.ndarray:
    """Verbatim pre-optimisation ``plasma_Z`` from ``src/opentrap/specfun.py``."""
    is_scalar = np.isscalar(zeta)
    z = np.asarray(zeta, dtype=np.complex128)
    out = 1j * SQRT_PI * wofz(z)
    if is_scalar:
        return complex(out)
    return out


def _ref_one_plus_zeta_Z(zeta: complex | np.ndarray) -> complex | np.ndarray:
    """Verbatim pre-optimisation ``one_plus_zeta_Z`` from ``src/opentrap/specfun.py``."""
    is_scalar = np.isscalar(zeta)
    z = np.asarray(zeta, dtype=np.complex128)
    abs_z = np.abs(z)
    re_z = np.real(z)
    im_z = np.imag(z)

    use_asymp = (abs_z > 26.0) & ((im_z >= 0.0) | ((re_z * re_z - im_z * im_z) > 60.0))

    out = np.empty_like(z, dtype=np.complex128)
    if np.any(~use_asymp):
        zm = z[~use_asymp]
        with np.errstate(over="ignore", invalid="ignore"):
            out[~use_asymp] = 1.0 + zm * (1j * SQRT_PI * wofz(zm))
    if np.any(use_asymp):
        za = z[use_asymp]
        inv_z2 = 1.0 / (za * za)
        term = -0.5 * inv_z2
        acc = term.copy()
        for k in range(2, 8):
            term = term * ((2 * k - 1) * 0.5) * inv_z2
            acc = acc + term
        out[use_asymp] = acc

    if is_scalar:
        return complex(out)
    return out


def _ref_gamma_n_table(n_max: int, b: float) -> np.ndarray:
    """Verbatim pre-optimisation ``gamma_n_table`` from ``src/opentrap/specfun.py``."""
    n = np.arange(0, n_max + 1, dtype=np.int64)
    return np.asarray(ive(n, float(b)), dtype=np.float64)


def _ref_gamma_and_prime_table(n_max: int, b: float) -> tuple[np.ndarray, np.ndarray]:
    """Verbatim reference ``_gamma_and_prime_table``."""
    g_ext = _ref_gamma_n_table(n_max + 1, b)  # 0 .. n_max + 1
    gam = g_ext[:-1]
    gp = np.empty_like(gam)
    gp[0] = g_ext[1] - g_ext[0]
    if n_max >= 1:
        gp[1:] = 0.5 * (g_ext[:-2] + g_ext[2:]) - g_ext[1:-1]
    return gam, gp


def ref_maxwellian_Q_tensor(
    sp: Species,
    omega: complex,
    k_perp: float,
    k_par: float,
    B0: float,
    *,
    electron_landau_mode: ElectronLandauMode = "cutoff_c",
    n_max: int | None = None,
) -> np.ndarray:
    """Verbatim pre-optimisation ``_maxwellian_Q_tensor`` from ``src/opentrap/disp_em.py``."""
    Q = np.zeros((3, 3), dtype=np.complex128)
    Om_abs = sp.omega_c(B0, signed=False)
    eps_s = 1.0 if sp.Z > 0 else -1.0
    Om_signed = eps_s * Om_abs
    wp2 = sp.omega_p2
    w2 = omega * omega

    if sp.role == "cold_electron" or sp.T_eV <= 0.0:
        denom = w2 - Om_abs * Om_abs
        q_xx = -wp2 / denom
        q_xy = -1j * (Om_signed / omega) * (wp2 / denom)
        Q[0, 0] = q_xx
        Q[1, 1] = q_xx
        Q[0, 1] = q_xy
        Q[1, 0] = -q_xy
        Q[2, 2] = -wp2 / w2
        return Q

    v_t = sp.v_t
    v_th = sp.v_th
    b = sp.b_param(k_perp, B0)
    k_par_abs = abs(k_par)
    s_par = 1.0 if k_par >= 0.0 else -1.0

    # --- Strictly perpendicular limit (k_par == 0) ---
    if k_par_abs == 0.0:
        if b < 1e-12:
            denom = w2 - Om_abs * Om_abs
            q_xx = -wp2 / denom
            q_xy = -1j * (Om_signed / omega) * (wp2 / denom)
            Q[0, 0] = q_xx
            Q[1, 1] = q_xx
            Q[0, 1] = q_xy
            Q[1, 0] = -q_xy
            Q[2, 2] = -wp2 / w2
            return Q

        n_hi = n_max if n_max is not None else auto_max_harmonic_gamma(b)
        gam, gp = _ref_gamma_and_prime_table(n_hi, b)
        n = np.arange(1, n_hi + 1, dtype=np.float64)
        nOm = n * Om_abs
        even_pair = -2.0 * w2 / (w2 - nOm * nOm)        # sum of zeta_0*(Z_n + Z_{-n})
        odd_pair = -2.0 * omega * nOm / (w2 - nOm * nOm)  # sum of zeta_0*(Z_n - Z_{-n})

        pref = wp2 / w2
        q_xx = pref * np.sum(((n * n) * gam[1:] / b) * even_pair)
        q_yy = q_xx + pref * (2.0 * b * gp[0] + np.sum((-2.0 * b * gp[1:]) * even_pair))
        q_xy = 1j * eps_s * pref * np.sum(n * gp[1:] * odd_pair)
        rel_n0_fac = 1.0
        if sp.Z < 0 and electron_landau_mode != "nonrel" and sp.T_eV > 0.0:
            theta_key = round((sp.T_eV * E_CHARGE) / (sp.mass * C_LIGHT * C_LIGHT), 12)
            beta_mj, wf_mj = juttner_1d_grid(theta_key, n_quad=96)
            rel_n0_fac = float(np.sum(wf_mj * ((1.0 - beta_mj * beta_mj) ** 1.5)))
        q_zz = pref * (-rel_n0_fac * gam[0] + np.sum(gam[1:] * even_pair))

        Q[0, 0] = q_xx
        Q[1, 1] = q_yy
        Q[0, 1] = q_xy
        Q[1, 0] = -q_xy
        Q[2, 2] = q_zz
        return Q

    # --- Finite k_par != 0 ---
    n_hi = n_max if n_max is not None else auto_max_harmonic_gamma(b)
    if sp.Z > 0:
        n_res = int(math.ceil(abs(omega.real) / Om_abs)) + 6
        n_hi = max(n_hi, n_res)
    else:
        n_hi = max(n_hi, 4)

    gam, gp = _ref_gamma_and_prime_table(n_hi, b)
    zeta_0 = omega / (k_par_abs * v_th)
    n = np.arange(1, n_hi + 1, dtype=np.float64)
    nOm = n * Om_abs
    zeta_p = (omega - nOm) / (k_par_abs * v_th)
    zeta_m = (omega + nOm) / (k_par_abs * v_th)

    opz_0 = _ref_one_plus_zeta_Z(zeta_0)
    opz_p = _ref_one_plus_zeta_Z(zeta_p)
    opz_m = _ref_one_plus_zeta_Z(zeta_m)

    near_0 = abs(omega) < 0.5 * k_par_abs * v_th
    near_p = np.abs(omega - nOm) < 0.5 * k_par_abs * v_th
    near_m = np.abs(omega + nOm) < 0.5 * k_par_abs * v_th

    z0Z0 = (zeta_0 * _ref_plasma_Z(zeta_0)) if near_0 else (opz_0 - 1.0)
    z0Zp = np.empty_like(zeta_p, dtype=np.complex128)
    z0Zm = np.empty_like(zeta_m, dtype=np.complex128)
    if np.any(near_p):
        z0Zp[near_p] = zeta_0 * _ref_plasma_Z(zeta_p[near_p])
    if np.any(~near_p):
        z0Zp[~near_p] = (omega / (omega - nOm[~near_p])) * (opz_p[~near_p] - 1.0)
    if np.any(near_m):
        z0Zm[near_m] = zeta_0 * _ref_plasma_Z(zeta_m[near_m])
    if np.any(~near_m):
        z0Zm[~near_m] = (omega / (omega + nOm[~near_m])) * (opz_m[~near_m] - 1.0)

    is_electron = sp.Z < 0
    v_phase_re = abs(omega.real) / k_par_abs
    use_rel_e0 = is_electron and (
        (electron_landau_mode == "cutoff_c" and v_phase_re >= C_LIGHT)
        or electron_landau_mode == "juttner_1d"
    )

    pref = wp2 / w2
    if b < 1e-12:
        n2_gam_over_b = np.zeros_like(n)
        n2_gam_over_b[0] = 0.5
        sqrt2_n_gam_over_sqrtb = np.zeros_like(n)
    else:
        n2_gam_over_b = (n * n) * gam[1:] / b
        sqrt2_n_gam_over_sqrtb = (math.sqrt(2.0) * n / math.sqrt(b)) * gam[1:]

    sum_even_Z = z0Zp + z0Zm
    sum_odd_Z = z0Zp - z0Zm

    q_xx = pref * np.sum(n2_gam_over_b * sum_even_Z)

    z0Z0_yy = z0Z0
    opz_0_yz = opz_0
    if use_rel_e0 and (v_phase_re >= C_LIGHT or electron_landau_mode == "juttner_1d"):
        if v_phase_re >= C_LIGHT and abs(zeta_0) <= 26.0:
            inv2 = 1.0 / (zeta_0 * zeta_0)
            z0Z0_yy = -1.0 - 0.5 * inv2 * (1.0 + 1.5 * inv2 * (1.0 + 2.5 * inv2))
            opz_0_yz = -0.5 * inv2 * (1.0 + 1.5 * inv2 * (1.0 + 2.5 * inv2))
        elif electron_landau_mode == "juttner_1d" and v_phase_re < C_LIGHT:
            theta_key = round((sp.T_eV * E_CHARGE) / (sp.mass * C_LIGHT * C_LIGHT), 12)
            b_ph = min(0.9995, v_phase_re / C_LIGHT)
            g_ph = 1.0 / math.sqrt(1.0 - b_ph * b_ph)
            gm1_ph = (b_ph * b_ph) / (math.sqrt(1.0 - b_ph * b_ph) * (1.0 + math.sqrt(1.0 - b_ph * b_ph)))
            ratio_j = math.exp(max(-700.0, -gm1_ph / theta_key + 0.5 * (b_ph * b_ph) / theta_key)) * (g_ph ** 3)
            ratio_j = min(1.0, max(0.0, ratio_j))
            z0Z0_yy = complex(z0Z0.real, z0Z0.imag * ratio_j)
            opz_0_yz = complex(opz_0.real, opz_0.imag * ratio_j)
    q_yy = q_xx + pref * (-2.0 * b * gp[0] * z0Z0_yy + np.sum((-2.0 * b * gp[1:]) * sum_even_Z))

    q_xy = 1j * eps_s * pref * np.sum(n * gp[1:] * sum_odd_Z)
    q_xz = s_par * pref * zeta_0 * np.sum(sqrt2_n_gam_over_sqrtb * (opz_p - opz_m))
    q_yz = (
        -1j * eps_s * s_par * pref * zeta_0 * math.sqrt(2.0 * b)
        * (gp[0] * opz_0_yz + np.sum(gp[1:] * (opz_p + opz_m)))
    )

    if use_rel_e0:
        if v_phase_re >= C_LIGHT or (electron_landau_mode == "juttner_1d" and abs(omega.imag) > 0.05 * k_par_abs * C_LIGHT):
            mj_fac = juttner_1d_superluminal_chi_par_factor(
                omega, k_par_abs, sp.T_eV, C_LIGHT, sp.mass, E_CHARGE
            )
            q_zz_0 = (wp2 / (k_par_abs * k_par_abs)) * gam[0] * mj_fac
        else:
            theta_key = round((sp.T_eV * E_CHARGE) / (sp.mass * C_LIGHT * C_LIGHT), 12)
            v_g = np.linspace(-0.9995 * C_LIGHT, 0.9995 * C_LIGHT, 401)
            b_g = v_g / C_LIGHT
            gam_g = 1.0 / np.sqrt(1.0 - b_g * b_g)
            gm1 = (b_g * b_g) / (np.sqrt(1.0 - b_g * b_g) * (1.0 + np.sqrt(1.0 - b_g * b_g)))
            raw = np.where(-gm1 / theta_key > -700.0, np.exp(np.maximum(-gm1 / theta_key, -700.0)) * (gam_g ** 3), 0.0)
            f_mj = raw / np.trapezoid(raw, v_g)
            df_du = -(v_g / (C_LIGHT * C_LIGHT * theta_key)) * f_mj
            z_pole = omega / k_par_abs
            c_int = cauchy_pwlinear(v_g, df_du, z_pole)
            q_zz_0 = -(wp2 / (k_par_abs * k_par_abs)) * gam[0] * c_int
    else:
        q_zz_0 = pref * 2.0 * (zeta_0 * zeta_0) * gam[0] * opz_0

    q_zz_harm = pref * 2.0 * zeta_0 * np.sum(gam[1:] * (zeta_p * opz_p + zeta_m * opz_m))
    q_zz = q_zz_0 + q_zz_harm

    Q[0, 0] = q_xx
    Q[1, 1] = q_yy
    Q[0, 1] = q_xy
    Q[1, 0] = -q_xy
    Q[0, 2] = q_xz
    Q[2, 0] = q_xz
    Q[1, 2] = q_yz
    Q[2, 1] = -q_yz
    Q[2, 2] = q_zz
    return Q
