"""0-D p-B11 power balance WITH fast protons (chi > 0): Ochs, Kolmes, Mlodik, Rubin & Fisch 2022.

Phys. Rev. E 106, 055215 (2022); erratum PRE 109, 049901 (2024).  Equations are those of
notes/STAGE1_SUPPORT_DIGEST.md section 1 (authoritative where they differ from the printed paper).

What this adds to scripts/pb0d_check.py (the thermal chi = 0 solver, imported and reused here):
  * the fourth population, a monoenergetic fast-proton beam (density n_f, energy E_f), Eq. (12);
  * its collisional drag on thermal protons, boron and electrons, Eqs. (A2)-(A4), (A8);
  * its beam-target fusion rate on Maxwellian boron, Eq. (B11), with an explicit cross section;
  * the full alpha partition (20)-(24) with alpha_f = eta_alpha * chi;
  * the paper's optimiser: minimise tau_E* = U_K / (P_F - P_B) at fixed n_i over (n_p, n_b, E_f, T_p).

Choice of unknowns (the consistency condition).  For given (n_p, n_b, E_f, T_p) the solver finds
(T_b, T_e, n_f) from Eqs. (14), (15) and (12) with P_H = 0.  Eq. (13) is then closed identically by
energy conservation (the four equations sum to P_F - P_B - P_L + P_H, so P_L = P_F - P_B) and its residual
is reported as a bookkeeping check.  n_f is solved for a given E_f (rather than E_f for a given n_f) because
Eq. (12) is close to linear in n_f (every term but the alpha source is proportional to n_f), so its
solution is unique, while at fixed n_f the beam loss rate n_f [a E_f + b E_f^(-1/2)] is non-monotonic in E_f
and Eq. (12) has zero or two roots in E_f.  The paper's fixed total ion density n_p + n_b + n_f = n_i is
the optimiser's equality constraint, exactly as the paper sets it up (SLSQP, Sec. IV A).

Cross sections.  The paper uses Sikora & Weller 2016 for both fusion rates (no parametrisation in the repo).
We use the Wang et al. 2026 S-factor fit (papers/Wang_2026_..., Table I; Nevins-Swain form, Becker +
Mazzucconi data) times ONE multiplier, fixed by the same single calibration as pb0d_check:
tau_E*(13% B, eta = 0, T_p = 300 keV) = 459 s (erratum Eq. 16).  Default thermal rate = Eq. (B13) Maxwellian
average of that sigma times phi_k; the beam-target rate K_F,f, Eq. (B11), uses the same sigma.
Variants (reported, not default): pb0d_check's digitised Fig. 3 reactivity shape for K_F,p (its tau_E*
optimum sits at T_p = 268 keV, not 290-300 keV), and a beam multiplier from Ochs Eq. (30) (1.44 b at
650 keV; our first a-priori choice, which over-predicts the chi = 1 gain: 55.5 s vs 66 s).
"""

from __future__ import annotations

from dataclasses import dataclass, asdict, field
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, root

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import pb0d_check as pb  # noqa: E402  (thermal kernels reused, never copied)

E_CHARGE = pb.E_CHARGE
E_F_EV = pb.E_F_EV
M_P, M_B, Z_P, Z_B = pb.M_P, pb.M_B, pb.Z_P, pb.Z_B
M_P_KG = 1.67262192369e-27
N_I_REF = 1.0e14

# ---------------------------------------------------------------------------------------------------
# p-B11 cross section: Wang et al. 2026, Table I (E = centre-of-mass energy in keV, S in MeV b)
# ---------------------------------------------------------------------------------------------------
_EG_KEV = 22589.0
_C = (197.0, 0.240, 2.31e-4)
_AL, _EL, _DEL = 1.82e4, 148.0, 2.35
_D0, _D1, _D2, _D5 = 330.2, 102.436, -58.481, 0.0933
_B3 = 0.209689
_AK = np.array([2.0235e6, 4.0102e6, 1.3220e6, 4.9451e6, 4.3430e5])
_EK = np.array([622.2, 1388.4, 2492.4, 3528.6, 4703.6])
_GK = np.array([99.6, 449.9, 238.6, 398.5, 152.5])


def s_factor_wang(E_keV: np.ndarray | float) -> np.ndarray:
    """Astrophysical S-factor [MeV b] of p-B11 vs centre-of-mass energy [keV] (Wang 2026, Eqs. 2-5)."""
    E = np.atleast_1d(np.asarray(E_keV, dtype=np.float64))
    s1 = _C[0] + _C[1] * E + _C[2] * E * E + _AL / ((E - _EL) ** 2 + _DEL ** 2)
    x = (E - 400.0) / 100.0
    s2 = _D0 + _D1 * x + _D2 * x * x + _D5 * x ** 5
    s3 = _B3 + np.sum(_AK[:, None] / ((E[None, :] - _EK[:, None]) ** 2 + _GK[:, None] ** 2), axis=0)
    return np.where(E <= 400.0, s1, np.where(E <= 700.0, s2, s3))


def sigma_wang_cm2(E_keV: np.ndarray | float) -> np.ndarray:
    """p-B11 fusion cross section [cm^2] vs centre-of-mass energy [keV], Wang 2026 fit (no rescaling)."""
    E = np.maximum(np.atleast_1d(np.asarray(E_keV, dtype=np.float64)), 1e-3)
    return s_factor_wang(E) / (E * 1e-3) * np.exp(-np.sqrt(_EG_KEV / E)) * 1e-24


MU_PB = M_P * M_B / (M_P + M_B)  # reduced mass in proton masses (11/12)


def _v_cm_s(E_eV: float, m_amu: float) -> float:
    return 100.0 * math.sqrt(2.0 * E_eV * E_CHARGE / (m_amu * M_P_KG))


def _eq30_sigma_scale() -> float:
    """Scale on Wang's sigma so that E_F v sigma(650 keV proton, cold boron) = 1.4e-8 eV cm^3/s (Ochs Eq. 30)."""
    E_lab = 650.0e3
    v0 = _v_cm_s(E_lab, M_P)
    eps_keV = MU_PB / M_P * E_lab * 1e-3
    return (1.4e-8 / E_F_EV) / (v0 * float(sigma_wang_cm2(eps_keV)[0]))


SIGMA_SCALE_EQ30 = _eq30_sigma_scale()

# Centre-of-mass energy grid for the beam-target integral: fine around the 148 keV narrow resonance.
_EPS_GRID_KEV = np.unique(np.concatenate([
    np.linspace(1.0, 130.0, 130),
    np.linspace(130.0, 170.0, 161),      # 0.25 keV steps across the 2.35 keV-wide 148 keV resonance
    np.linspace(170.0, 1500.0, 666),
    np.linspace(1500.0, 10000.0, 426),
]))  # integrals agree with a 4x finer grid to 3e-5
_SIGMA_GRID_CM2 = sigma_wang_cm2(_EPS_GRID_KEV)
_W_GRID_CM_S = np.array([_v_cm_s(e * 1e3, MU_PB) for e in _EPS_GRID_KEV])  # relative speed for each eps


def beam_target_sv(E_f_eV: float, T_b_eV: float, sigma_scale: float = SIGMA_SCALE_EQ30) -> float:
    """<sigma w> [cm^3/s] for a monoenergetic proton beam on Maxwellian boron: Ochs Eqs. (B8)/(B11).

    Written stably: sinh(2 v0 w / a^2) exp(-(w^2 + v0^2)/a^2) = [exp(-(w-v0)^2/a^2) - exp(-(w+v0)^2/a^2)] / 2,
    a^2 = 2 T_b / m_b, so <sigma w> = (1/(v0 a sqrt(pi))) Int sigma(w) w^2 [G(w - v0) - G(w + v0)] dw.
    """
    v0 = _v_cm_s(E_f_eV, M_P)
    a = _v_cm_s(T_b_eV, M_B)  # sqrt(2 T_b / m_b)
    w = _W_GRID_CM_S
    kern = np.exp(-((w - v0) / a) ** 2) - np.exp(-((w + v0) / a) ** 2)
    integ = sigma_scale * _SIGMA_GRID_CM2 * w * w * kern
    return float(np.trapezoid(integ, w) / (v0 * a * math.sqrt(math.pi)))


def maxwellian_sv(T_keV: float, sigma_scale: float = 1.0) -> float:
    """Maxwellian <sigma v> [cm^3/s] at one temperature (Eq. B13 without phi_k), for diagnostics only."""
    e = _EPS_GRID_KEV
    integ = sigma_scale * _SIGMA_GRID_CM2 * e * np.exp(-e / T_keV)
    mu_g = MU_PB * M_P_KG * 1e3
    T_erg = T_keV * 1e3 * E_CHARGE * 1e7
    I = float(np.trapezoid(integ, e)) * (1e3 * E_CHARGE * 1e7) ** 2  # cm^2 erg^2
    return math.sqrt(8.0 / (math.pi * mu_g)) * T_erg ** -1.5 * I


_SV300_WANG = maxwellian_sv(300.0)


# ---------------------------------------------------------------------------------------------------
# Fast-proton drag rates (energy-loss rates per unit E_f, power density = K * E_f) [cm^-3 s^-1]
# ---------------------------------------------------------------------------------------------------
def _lambda_ion_ion(Z1, m1, T1, Z2, m2, T2, n_p, T_p, n_b, T_b) -> float:
    """NRL mixed ion-ion Coulomb logarithm, same form as pb0d_check.coulomb_logs_nrl uses for lambda_pb."""
    return 23.0 - math.log(
        (Z1 * Z2 * (m1 + m2) / (m1 * T2 + m2 * T1)) * math.sqrt(n_p * Z_P ** 2 / T_p + n_b * Z_B ** 2 / T_b)
    )


def K_fast_ion(n_f, n_i, Z_i, m_i, T_i_eV, E_f_eV, lam) -> float:
    """Eqs. (A2)-(A5), corrected exponent m_f^(-1/2) (Catch O-2)."""
    K0 = 9.0e-8 * Z_P ** 2 * Z_i ** 2 * lam * M_P ** -0.5 * E_f_eV ** -1.5 * n_f * n_i
    x = (m_i / M_P) * E_f_eV / T_i_eV
    phi = float(pb.slp(math.sqrt(x)))
    dphi = 2.0 / math.sqrt(math.pi) * math.sqrt(x) * math.exp(-x)
    return 2.0 * K0 * ((M_P / m_i) * phi - dphi)


def K_fast_e(n_f, n_e, T_e_eV, E_f_eV, lam, R_rel) -> float:
    """Eq. (A8)."""
    return 1.6e-9 * Z_P ** 2 * lam * n_f * n_e * R_rel * (
        2.0 / M_P * T_e_eV ** -1.5 - 3.0 / M_P * T_e_eV ** -0.5 / E_f_eV
    )


# ---------------------------------------------------------------------------------------------------
# The model
# ---------------------------------------------------------------------------------------------------
@dataclass
class FastPoint:
    ok: bool
    eta_alpha: float
    chi: float
    n_p: float
    n_b: float
    n_f: float
    n_e: float
    E_f_keV: float
    T_p_keV: float
    T_b_keV: float
    T_e_keV: float
    P_F_W_cm3: float
    P_Ff_W_cm3: float          # fast-proton share of P_F
    P_B_W_cm3: float
    P_alpha_W_cm3: float
    U_K_J_cm3: float
    margin: float              # (P_F - P_B) / P_F
    tau_E_star_s: float
    residuals: dict = field(default_factory=dict)  # Eqs. (12)-(15), each divided by P_F
    alpha0: tuple = ()
    alphas: dict = field(default_factory=dict)
    max_rel_residual: float = math.inf

    @property
    def n_i(self) -> float:
        return self.n_p + self.n_b + self.n_f


class FastModel:
    """Four-population steady state, Eqs. (12)-(25).  Thermal kernels from pb0d_check."""

    def __init__(
        self,
        *,
        thermal_reactivity: str = "b13",
        include_x2_erratum: bool = True,
        spectrum_kind: str = "flat_secondary",
        sv_ef_300: float | None = None,
        sigma_scale: float | str = "thermal",
        fast_energy_in_UK: bool = True,
    ) -> None:
        """thermal_reactivity:
            "b13"        Eq. (B13)-(B14): Maxwellian average of the same Wang sigma used for the beam, times phi_k,
                         one constant calibrated so tau_E*(13% B, eta = 0, T_p = 300 keV) = 459 s (458 s for the
                         original Eq. 16).  Default.
            "pb0d_check" pb0d_check's digitised Fig. 3 shape and its calibrate_sv_ef_300 (the thermal solver as is).
        sigma_scale (multiplier on the Wang sigma inside the beam-target rate K_F,f):
            "thermal" (default): the multiplier implied by the thermal calibration, so ONE sigma and ONE calibrated
                constant serve both K_F,p and K_F,f, as in the paper (Sikora-Weller for both).
            "eq30": fixed by Ochs Eq. (30), E_F v sigma(650 keV) = 1.4e-8 eV cm^3/s (1.44 b).  Our first a-priori
                choice; it over-predicts the chi = 1 gain (55.5 s vs 66 s at eta = 1).  Kept as a variant.
            or a number.
        """
        if thermal_reactivity not in ("b13", "pb0d_check"):
            raise ValueError(thermal_reactivity)
        self.thermal_reactivity = thermal_reactivity
        self.include_x2_erratum = include_x2_erratum
        self.spectrum_kind = spectrum_kind
        self.fast_energy_in_UK = fast_energy_in_UK
        self._warm: np.ndarray | None = None
        self.sigma_scale = SIGMA_SCALE_EQ30  # placeholder during calibration (n_f = 0 there, so unused)
        if thermal_reactivity == "pb0d_check":
            self.sv_ef_300 = (
                sv_ef_300 if sv_ef_300 is not None
                else pb.calibrate_sv_ef_300(include_x2_erratum=include_x2_erratum, spectrum_kind=spectrum_kind)
            )
        else:
            self.sv_ef_300 = sv_ef_300 if sv_ef_300 is not None else self._calibrate_b13()
        # sigma multiplier implied by the thermal calibration (B13 at 300 keV)
        self.thermal_sigma_scale = (self.sv_ef_300 / E_F_EV / self._phi_k(300.0)) / maxwellian_sv(300.0)
        if sigma_scale == "eq30":
            self.sigma_scale = SIGMA_SCALE_EQ30
        elif sigma_scale == "thermal":
            self.sigma_scale = self.thermal_sigma_scale
        else:
            self.sigma_scale = float(sigma_scale)

    def _calibrate_b13(self) -> float:
        """Same single-constant condition as pb0d_check.calibrate_sv_ef_300, applied to the B13 reactivity."""
        from scipy.optimize import brentq
        target = 459.0 if self.include_x2_erratum else 458.0

        def g(sv):
            self.sv_ef_300 = sv
            self._warm = None
            p = self.solve_point(0.87 * N_I_REF, 0.13 * N_I_REF, 650.0, 300.0, 0.0, 0.0)
            return (1.0 / p.tau_E_star_s if p.ok else -1.0) - 1.0 / target

        sv = float(brentq(g, 3.6e-9, 5.2e-9, xtol=1e-15))
        self._warm = None
        return sv

    # identical to the phi_k / reactivity inside pb0d_check.solve_pb0d_point (nested there, not importable)
    def _phi_k(self, Tp_keV: float) -> float:
        phi0 = 1.178 if self.include_x2_erratum else 1.160
        return 1.0 + (phi0 - 1.0) * max(0.0, 1.0 - Tp_keV / 700.0)

    def thermal_sv_ef(self, T_p_keV: float, T_b_keV: float) -> float:
        """E_F <sigma v>_thermal [eV cm^3/s] incl. phi_k (Eqs. B13-B14), normalised to sv_ef_300 at 300 keV."""
        T_eff = (11.0 * T_p_keV + T_b_keV) / 12.0
        if self.thermal_reactivity == "b13":
            shape = maxwellian_sv(T_eff) / _SV300_WANG
        else:
            shape = float(pb._SV_INTERP(np.clip(T_eff, 100.0, 700.0)))
        return self.sv_ef_300 * self._phi_k(T_p_keV) / self._phi_k(300.0) * shape

    def balance(self, n_p, n_b, n_f, E_f_eV, T_p_eV, T_b_eV, T_e_eV, eta, chi) -> dict:
        """All terms of Eqs. (12)-(19) at one state; residuals in eV cm^-3 s^-1."""
        n_e = n_f + n_p + Z_B * n_b                                   # (25)
        K_Fp = n_p * n_b * self.thermal_sv_ef(T_p_eV * 1e-3, T_b_eV * 1e-3) / E_F_EV
        K_Ff = n_f * n_b * beam_target_sv(E_f_eV, T_b_eV, self.sigma_scale) if n_f != 0.0 else 0.0
        P_F = E_F_EV * (K_Ff + K_Fp)                                  # (19)
        P_alpha = P_F + K_Ff * (E_f_eV + 1.5 * T_b_eV) + 1.5 * K_Fp * (T_p_eV + T_b_eV)  # (18)
        # bremsstrahlung (16): all protons (thermal + fast) enter Z_eff and n_e
        P_B = pb.bremsstrahlung_eV_cm3_s(n_p + n_f, n_b, n_e, T_e_eV, include_x2_erratum=self.include_x2_erratum)
        P_L = P_F - P_B                                               # (1) with P_H = 0

        R_rel = pb.rel_factor_R(T_e_eV)
        logs = pb.coulomb_logs_nrl(n_p, n_b, n_e, T_p_eV, T_b_eV, T_e_eV)
        a0 = pb.alpha_collisional_partition(n_p, n_b, n_e, T_p_eV, T_b_eV, T_e_eV, R_rel, logs,
                                            spectrum_kind=self.spectrum_kind)
        ap0, ab0, ae0 = a0
        a_f = eta * chi                                               # (21)
        a_p = (1.0 - eta) * ap0 + eta * (1.0 - chi)                   # (22), corrected (Catch O-1)
        a_b = (1.0 - eta) * ab0                                       # (23)
        a_e = (1.0 - eta) * ae0                                       # (24)

        K_pb = (2.1e-7 * Z_P ** 2 * Z_B ** 2 * math.sqrt(M_P * M_B) * logs["pb"] * n_p * n_b
                / ((M_P * T_b_eV + M_B * T_p_eV) ** 1.5))             # (A1)
        K_pe = 4.8e-9 * Z_P ** 2 * logs["pe"] * n_p * n_e * R_rel / (M_P * T_e_eV ** 1.5)  # (A6)
        K_be = 4.8e-9 * Z_B ** 2 * logs["be"] * n_b * n_e * R_rel / (M_B * T_e_eV ** 1.5)

        if n_f != 0.0:
            lam_fp = _lambda_ion_ion(Z_P, M_P, T_p_eV, Z_P, M_P, T_p_eV, n_p, T_p_eV, n_b, T_b_eV)
            K_fp = K_fast_ion(n_f, n_p, Z_P, M_P, T_p_eV, E_f_eV, lam_fp)
            K_fb = K_fast_ion(n_f, n_b, Z_B, M_B, T_b_eV, E_f_eV, logs["pb"])   # lambda_pb, as Eq. (31)
            K_fe = K_fast_e(n_f, n_e, T_e_eV, E_f_eV, logs["pe"], R_rel)        # lambda_pe, as Eq. (33)
        else:
            K_fp = K_fb = K_fe = 0.0

        gamma_p = n_p * T_p_eV / (n_p * T_p_eV + n_b * T_b_eV)       # (17)
        gamma_b = 1.0 - gamma_p
        P_H = 0.0
        r12 = -(K_fp + K_fb + K_fe + K_Ff) * E_f_eV + a_f * P_alpha + P_H
        r13 = (K_fp * E_f_eV + K_pb * (T_b_eV - T_p_eV) + K_pe * (T_e_eV - T_p_eV)
               - 1.5 * K_Fp * T_p_eV + a_p * P_alpha - gamma_p * P_L)
        r14 = (K_fb * E_f_eV + K_pb * (T_p_eV - T_b_eV) + K_be * (T_e_eV - T_b_eV)
               - 1.5 * (K_Ff + K_Fp) * T_b_eV + a_b * P_alpha - gamma_b * P_L)
        r15 = K_fe * E_f_eV + K_pe * (T_p_eV - T_e_eV) + K_be * (T_b_eV - T_e_eV) - P_B + a_e * P_alpha
        U_K = 1.5 * (n_p * T_p_eV + n_b * T_b_eV + n_e * T_e_eV) + (n_f * E_f_eV if self.fast_energy_in_UK else 0.0)
        return dict(n_e=n_e, K_Fp=K_Fp, K_Ff=K_Ff, P_F=P_F, P_alpha=P_alpha, P_B=P_B, P_L=P_L, U_K=U_K,
                    r12=r12, r13=r13, r14=r14, r15=r15, alpha0=a0,
                    alphas=dict(f=a_f, p=a_p, b=a_b, e=a_e),
                    K=dict(fp=K_fp, fb=K_fb, fe=K_fe, pb=K_pb, pe=K_pe, be=K_be))

    # -----------------------------------------------------------------------------------------------
    def solve_point(self, n_p: float, n_b: float, E_f_keV: float, T_p_keV: float, eta: float, chi: float,
                    *, guess: np.ndarray | None = None) -> FastPoint:
        """Steady state at given (n_p, n_b, E_f, T_p): unknowns T_b, T_e (Eqs. 14-15) and n_f (Eq. 12, P_H = 0)."""
        T_p_eV, E_f_eV = T_p_keV * 1e3, E_f_keV * 1e3
        has_fast = eta * chi > 0.0
        nscale = 1e13

        def unpack(v):
            T_b = max(v[0], 0.05) * T_p_eV
            T_e = max(v[1], 0.05) * T_p_eV
            n_f = v[2] * nscale if has_fast else 0.0
            return T_b, T_e, n_f

        def resid(v):
            T_b, T_e, n_f = unpack(v)
            try:
                b = self.balance(n_p, n_b, n_f, E_f_eV, T_p_eV, T_b, T_e, eta, chi)
            except (ValueError, ZeroDivisionError, OverflowError):
                # extreme trial state outside the kernels' domain (e.g. birth-spectrum grid): push hybr back
                return np.full(3 if has_fast else 2, 1e3)
            r = [b["r14"] / b["P_F"], b["r15"] / b["P_F"]]
            if has_fast:
                r.append(b["r12"] / b["P_F"])
            return np.array(r)

        starts = []
        if guess is not None:
            starts.append(np.asarray(guess, dtype=float))
        if self._warm is not None:
            starts.append(self._warm.copy())
        starts.append(np.array([1.0, 0.52, 0.15 * N_I_REF / nscale * min(1.0, 2 * eta * chi)]))
        starts.append(np.array([1.0, 0.5, 0.05 * N_I_REF / nscale]))
        best = None
        for s0 in starts:
            s0 = s0[:3] if has_fast else s0[:2]
            if has_fast and len(s0) < 3:
                s0 = np.append(s0, 1.0)
            sol = root(resid, s0, method="hybr", tol=1e-13)
            err = float(np.max(np.abs(sol.fun)))
            if best is None or err < best[1]:
                best = (sol.x, err)
            if err < 1e-10 and (not has_fast or sol.x[2] > 0):
                break
        x, err = best
        if err < 1e-8:
            self._warm = np.append(x, 0.0)[:3] if not has_fast else x.copy()
        return self._make_point(n_p, n_b, E_f_eV, T_p_eV, *unpack(x), eta, chi, err < 1e-8)

    def _make_point(self, n_p, n_b, E_f_eV, T_p_eV, T_b_eV, T_e_eV, n_f, eta, chi, converged) -> FastPoint:
        b = self.balance(n_p, n_b, n_f, E_f_eV, T_p_eV, T_b_eV, T_e_eV, eta, chi)
        P_F, P_B = b["P_F"], b["P_B"]
        res = {k: b[k] / P_F for k in ("r12", "r13", "r14", "r15")}
        max_res = max(abs(v) for v in res.values())
        ok = bool(converged and n_f >= 0.0 and max_res < 1e-6)
        P_L = P_F - P_B
        tau = b["U_K"] / P_L if (ok and P_L > 0) else math.inf
        return FastPoint(
            ok=ok, eta_alpha=eta, chi=chi, n_p=n_p, n_b=n_b, n_f=n_f, n_e=b["n_e"],
            E_f_keV=E_f_eV * 1e-3, T_p_keV=T_p_eV * 1e-3, T_b_keV=T_b_eV * 1e-3, T_e_keV=T_e_eV * 1e-3,
            P_F_W_cm3=P_F * E_CHARGE, P_Ff_W_cm3=E_F_EV * b["K_Ff"] * E_CHARGE, P_B_W_cm3=P_B * E_CHARGE,
            P_alpha_W_cm3=b["P_alpha"] * E_CHARGE, U_K_J_cm3=b["U_K"] * E_CHARGE,
            margin=P_L / P_F, tau_E_star_s=tau, residuals=res, alpha0=tuple(b["alpha0"]),
            alphas=b["alphas"], max_rel_residual=max_res,
        )

    # -----------------------------------------------------------------------------------------------
    def optimise(self, eta: float, chi: float, *, n_i: float = N_I_REF, starts=None,
                 seed: FastPoint | None = None) -> FastPoint:
        """Minimise tau_E* at fixed n_i over (n_p, n_b, E_f, T_p) with SLSQP, multi-start (paper Sec. IV A).

        Starts: `starts` if given, else two fixed starts plus, when `seed` (a neighbouring optimum) is given,
        that optimum as a third start (continuation in eta).  Results are memoised per (eta, chi, n_i).

        Objective is -100 s / tau_E* = -100 (P_F - P_B)/U_K, smooth through P_F = P_B.  Equality constraint
        n_p + n_b + n_f = n_i, with n_f from Eq. (12).  Without a fast population (eta * chi = 0) n_f = 0,
        E_f drops out and the problem is 2-D in (n_b, T_p) with n_p = n_i - n_b.
        """
        memo_key = (round(eta, 12), round(chi, 12), n_i, None if starts is None else tuple(map(tuple, starts)))
        if not hasattr(self, "_opt_memo"):
            self._opt_memo = {}
        if memo_key in self._opt_memo:
            return self._opt_memo[memo_key]
        res = self._optimise(eta, chi, n_i, starts, seed)
        self._opt_memo[memo_key] = res
        return res

    def _optimise(self, eta, chi, n_i, starts, seed) -> FastPoint:
        has_fast = eta * chi > 0.0
        cache: dict[tuple, FastPoint] = {}

        if not has_fast:
            def point2(x):
                key = tuple(np.round(x, 14))
                if key not in cache:
                    fb, tp = x
                    cache[key] = self.solve_point(n_i * (1 - fb), n_i * fb, 650.0, 100.0 * tp, eta, chi)
                return cache[key]

            def obj2(x):
                p = point2(x)
                return -100.0 * (p.P_F_W_cm3 - p.P_B_W_cm3) / p.U_K_J_cm3 if p.max_rel_residual < 1e-6 else 1.0

            best = None
            x0s = list(starts) if starts else [(0.13, 2.9), (0.16, 3.1)]
            if seed is not None and not starts:
                x0s.insert(0, (seed.n_b / n_i, seed.T_p_keV / 100.0))
            for x0 in x0s:
                self._warm = None
                r = minimize(obj2, np.array(x0), method="SLSQP", bounds=[(0.04, 0.35), (1.5, 6.0)],
                             options=dict(ftol=1e-10, eps=1e-6, maxiter=200))
                p = point2(r.x)
                if p.ok and (best is None or p.tau_E_star_s < best.tau_E_star_s):
                    best = p
            return self._polish(best, eta, chi)

        def point4(x):
            key = tuple(np.round(x, 14))
            if key not in cache:
                fp, fb, ef, tp = x
                cache[key] = self.solve_point(n_i * fp, n_i * fb, 1000.0 * ef, 100.0 * tp, eta, chi)
            return cache[key]

        def obj4(x):
            p = point4(x)
            return -100.0 * (p.P_F_W_cm3 - p.P_B_W_cm3) / p.U_K_J_cm3 if p.max_rel_residual < 1e-6 else 1.0

        def eq4(x):
            p = point4(x)
            return (p.n_p + p.n_b + p.n_f) / n_i - 1.0

        best = None
        x0s = list(starts) if starts else [(0.70, 0.17, 0.65, 3.0), (0.66, 0.19, 1.0, 2.9)]
        if seed is not None and not starts:
            ef0 = seed.E_f_keV / 1000.0 if seed.n_f > 0 else 0.6
            nf0 = max(seed.n_f / n_i, 0.02)
            x0s.insert(0, (1.0 - seed.n_b / n_i - nf0, seed.n_b / n_i, ef0, seed.T_p_keV / 100.0))
        for x0 in x0s:
            self._warm = None
            r = minimize(obj4, np.array(x0), method="SLSQP",
                         bounds=[(0.2, 0.98), (0.04, 0.4), (0.15, 5.0), (1.5, 6.0)],
                         constraints=[dict(type="eq", fun=eq4)],
                         options=dict(ftol=1e-10, eps=1e-6, maxiter=300))
            p = point4(r.x)
            if p.ok and abs(eq4(r.x)) < 1e-6 and (best is None or p.tau_E_star_s < best.tau_E_star_s):
                best = p
        return self._polish(best, eta, chi)

    def _polish(self, p: FastPoint | None, eta, chi) -> FastPoint | None:
        """Re-solve the reported point cold-started from its own state so the residuals are tight (< 1e-10)."""
        if p is None:
            return None
        self._warm = None
        g = np.array([p.T_b_keV / p.T_p_keV, p.T_e_keV / p.T_p_keV, p.n_f / 1e13])
        return self.solve_point(p.n_p, p.n_b, p.E_f_keV, p.T_p_keV, eta, chi, guess=g)


def sweep(m: FastModel, etas, chi: float) -> list[FastPoint]:
    """Optimise along increasing eta at fixed chi, seeding each optimisation with the previous optimum."""
    out, prev = [], None
    for eta in etas:
        p = m.optimise(eta, chi, seed=prev)
        out.append(p)
        prev = p if p is not None else prev
    return out


def paper_fit_tau(eta: float, chi: float, *, erratum: bool = True) -> float:
    """Ochs Eq. (26): erratum form by default."""
    if erratum:
        return 459.0 / (1.0 + eta ** 1.24 * (1.78 + 3.86 * chi ** 1.14))
    return 458.0 / (1.0 + eta ** 1.24 * (1.72 + 3.85 * chi ** 1.15))


def _row(p: FastPoint) -> dict:
    n_i = p.n_i
    return dict(
        eta_alpha=p.eta_alpha, chi=p.chi, ok=p.ok,
        np_over_ni=p.n_p / n_i, nb_over_ni=p.n_b / n_i, nf_over_ni=p.n_f / n_i,
        E_f_keV=p.E_f_keV, T_p_keV=p.T_p_keV, T_b_keV=p.T_b_keV, T_e_keV=p.T_e_keV,
        P_F_W_cm3=p.P_F_W_cm3, P_F_fast_W_cm3=p.P_Ff_W_cm3, P_B_W_cm3=p.P_B_W_cm3,
        margin=p.margin, U_K_J_cm3=p.U_K_J_cm3, tau_E_star_s=p.tau_E_star_s,
        tau_fit_erratum_s=paper_fit_tau(p.eta_alpha, p.chi),
        max_rel_residual=p.max_rel_residual, residuals=p.residuals,
    )


ETA_GRID = (0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 1.0)
CHI_GRID = (0.0, 0.5, 1.0)


def _describe(m: FastModel) -> dict:
    return dict(
        thermal_reactivity=(
            "Eq. (B13): Maxwellian <sigma v> of the Wang 2026 sigma x phi_k, one constant calibrated to "
            f"{459 if m.include_x2_erratum else 458} s at 13% B, T_p = 300 keV, eta = 0"
            if m.thermal_reactivity == "b13" else
            "pb0d_check digitised Fig. 3 shape x phi_k, pb0d_check.calibrate_sv_ef_300"),
        E_F_sv_300_eV_cm3_s=m.sv_ef_300,
        thermal_sigma_scale_on_wang=m.thermal_sigma_scale,
        fast_sigma_scale_on_wang=m.sigma_scale,
        fast_sigma_rule=("same multiplier as the thermal calibration (one sigma for both rates)"
                         if abs(m.sigma_scale - m.thermal_sigma_scale) < 1e-12 else
                         "Eq. (30) anchor, 1.44 b at 650 keV" if abs(m.sigma_scale - SIGMA_SCALE_EQ30) < 1e-12
                         else "user value"),
        bremsstrahlung="erratum Eq. (16) with +x^2, phi_k(0) = 1.178" if m.include_x2_erratum
        else "original Eq. (16), phi_k(0) = 1.16",
        alpha_birth_spectrum=m.spectrum_kind,
        fast_phi_k="none (phi_k applies to K_F,p only, App. B)",
        U_K="1.5 (n_p T_p + n_b T_b + n_e T_e) + n_f E_f" if m.fast_energy_in_UK else "thermal only",
        alpha_partition="Eq. (20)/(C1) over thermal p, b, e only (fast protons are not a collisional alpha sink)",
        coulomb_logs="fast-b uses lambda_pb, fast-e lambda_pe (as Eqs. 31, 33); fast-p NRL ion-ion at T_p",
        unknowns="T_b, T_e from (14)-(15); n_f from (12) with P_H = 0 at given E_f; (13) closes by the sum",
        optimiser="SLSQP multi-start over (n_p, n_b, E_f, T_p), equality n_p + n_b + n_f = n_i = 1e14 cm^-3",
    )


FULL_GRID = [(0.0, 0.0)] + [(e, c) for e in ETA_GRID for c in CHI_GRID]
ANCHOR_GRID = [(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (0.5, 1.0), (1.0, 1.0)]


def run_grid(m: FastModel, grid) -> dict[tuple, FastPoint]:
    """Optimise every (eta, chi) in grid, by continuation in eta for each chi."""
    res: dict[tuple, FastPoint] = {}
    for chi in sorted({c for _, c in grid}):
        etas = sorted({e for e, c in grid if c == chi} | ({0.0} if chi > 0 else set()))
        for eta, p in zip(etas, sweep(m, etas, chi)):
            res[(eta, chi)] = p
    return {k: res[k] for k in grid}


def _table(m: FastModel, label: str, grid) -> list[dict]:
    print(f"\n--- {label} ---")
    print(f"E_F<sv>(300 keV) = {m.sv_ef_300:.4e} eV cm^3/s; multiplier on Wang sigma: thermal "
          f"{m.thermal_sigma_scale:.4f}, beam {m.sigma_scale:.4f}")
    hdr = (f"{'eta':>5} {'chi':>4} {'np/ni':>6} {'nb/ni':>6} {'nf/ni':>6} {'E_f':>6} {'T_p':>5} {'T_b':>5} {'T_e':>5} "
           f"{'P_F':>6} {'P_B':>6} {'margin':>7} {'U_K':>7} {'tau*':>7} {'fit':>6} {'maxres':>8}")
    print(hdr)
    rows = []
    for (eta, chi), p in run_grid(m, grid).items():
        r = _row(p)
        rows.append(r)
        ef = f"{r['E_f_keV']:6.0f}" if p.n_f > 0 else f"{'-':>6}"
        print(f"{eta:5.2f} {chi:4.1f} {r['np_over_ni']:6.3f} {r['nb_over_ni']:6.3f} {r['nf_over_ni']:6.3f} {ef} "
              f"{r['T_p_keV']:5.0f} {r['T_b_keV']:5.0f} {r['T_e_keV']:5.0f} {r['P_F_W_cm3']:6.3f} {r['P_B_W_cm3']:6.3f} "
              f"{100 * r['margin']:6.2f}% {r['U_K_J_cm3']:7.3f} {r['tau_E_star_s']:7.1f} {r['tau_fit_erratum_s']:6.1f} "
              f"{r['max_rel_residual']:8.1e}")
    return rows


VARIANTS = {
    "eq30_beam_sigma": dict(sigma_scale="eq30"),
    "original_eq16_v1": dict(include_x2_erratum=False),
    "pb0d_check_thermal_reactivity": dict(thermal_reactivity="pb0d_check"),
    "U_K_without_fast_energy": dict(fast_energy_in_UK=False),
}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Ochs 2022 four-population p-B11 balance with fast protons, n_i = 1e14 cm^-3 ===")
    print("U_K in J/cm^3, powers in W/cm^3, energies in keV, tau in s; 'fit' = erratum Eq. (26)")
    m = FastModel()
    rows = _table(m, "DEFAULT: erratum Eq. (16); thermal reactivity Eq. (B13) from the Wang sigma; "
                     "same sigma multiplier in the beam rate", FULL_GRID)
    variants = {}
    for name, kw in VARIANTS.items():
        mv = FastModel(**kw)
        variants[name] = dict(assumptions=_describe(mv), rows=_table(mv, f"VARIANT {name} {kw}", ANCHOR_GRID))
    out = dict(
        source="scripts/pb0d_fast.py",
        model=("Ochs et al. 2022 PRE 106 055215 (+ erratum PRE 109 049901) four-population 0-D balance, "
               "Eqs. (12)-(25) per notes/STAGE1_SUPPORT_DIGEST.md section 1"),
        units=dict(densities="fraction of n_i", n_i_cm3=N_I_REF, energies="keV", powers="W/cm^3",
                   U_K="J/cm^3", tau="s", margin="(P_F - P_B)/P_F", residuals="each Eq. (12)-(15) divided by P_F"),
        paper_points=dict(note="digest section 1.3, n_i = 1e14 cm^-3",
                          eta0=458.0, eta05_chi0=250.0, eta1_chi0=170.0, eta05_chi1=140.0, eta1_chi1=66.0),
        default=dict(assumptions=_describe(m), rows=rows),
        variants=variants,
        runtime_s=None,
    )
    out["runtime_s"] = round(time.perf_counter() - t0, 2)
    path = _HERE.parent / "findings" / "pb0d_fast_protons.json"
    path.write_text(json.dumps(out, indent=2, default=float), encoding="utf-8")
    print(f"\nwrote {path}  ({out['runtime_s']} s)")


if __name__ == "__main__":
    main()
