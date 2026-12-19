"""0-D power balance for advanced fuels: required tau_E (and n tau_E) for ignition, plant gain and net output.

Fuels: D-He3 (with D-D side reactions), helium-catalysed / catalysed D-D (three tritium options), D-T (reference),
p-B11 (Ochs & Fisch 2023 framework, four populations).  Steady state and a batch (pulsed) mode.  CPU only.

STATUS: PRELIMINARY.  Written for audit; every equation used is stated here or in the docstring of the function
that evaluates it.  Units: SI inside the generic model (n in m^-3, T in keV, power density in W m^-3, energy
density in J m^-3); the p-B11 Ochs-Fisch block works in the cgs-eV units of the repo kernels it reuses.

-----------------------------------------------------------------------------------------------------------------
GOVERNING EQUATIONS (generic model, D fuels and the p-B11 single-T_i variant)
-----------------------------------------------------------------------------------------------------------------
Reactions and products (MeV)                                    rate per volume
  D+D -> T(1.01) + p(3.02)                                      R_DDp = n_D^2 <sv>_DDp / 2
  D+D -> He3(0.82) + n(2.45)                                    R_DDn = n_D^2 <sv>_DDn / 2
  D+T -> a(3.5) + n(14.1)                                       R_DT  = n_D n_T <sv>_DT        (thermal T)
  D+T in flight (a fraction f_if of DDp tritons, default 0.07)  R_if  = f_if R_DDp
  D+He3 -> a(3.6) + p(14.7)                                     R_DHe3 = n_D n_He3 <sv>_DHe3
  p+B11 -> 3a (8.68 total)                                      R_pB  = n_p n_B <sv>_pB
<sv>: Bosch & Hale (1992) Eq. (12)-(13) parametrisation for D-T, D(d,p)T, D(d,n)He3, He3(d,p)He4;
p-B11: Maxwellian average of the Wang 2026 sigma (pb0d_fast.maxwellian_sv), times the repo's single calibrated
multiplier (FastModel.thermal_sigma_scale = 1.226, fixed by Ochs et al. 2022 tau_E* = 459 s) and Ochs'
kinetic factor phi_k(T_p) = 1 + 0.178 max(0, 1 - T_p/700 keV), at T_eff = (11 T_p + T_B)/12.

Tritium options for D-D (catalysed cycle):
  (a) burned in place: dn_T/dt = (1 - f_if) R_DDp - n_D n_T <sv>_DT - n_T / tau_T = 0,  tau_T = k_T tau_E;
      tritium leaving with tau_T is lost (k_T = inf is the fully catalysed limit of Wurzel & Hsu 2022 App. D).
  (b) removed on thermalisation and stored; decays to He3 which is returned: He3 source += (1 - f_if) R_DDp.
  (c) removed and discarded.
He3 (cat-D-D): steady balance, perfectly recycled:  R_DDn [+ (1 - f_if) R_DDp in (b)] = n_D n_He3 <sv>_DHe3.
He3 (D-He3 fuel): externally fuelled at a fixed ratio x_He3 = n_He3 / n_D.
Ash (alpha, protons): n_ash = S_ash tau_ash, tau_ash = k_ash tau_E (k_ash = 0: ash leaves at once, as in W&H
and O&F).  Optional (ash_esc_consistent, default off, T-137): S_ash -> (1 - f_esc) S_ash, the escaped products
leave the ash source.  Impurity: n_imp = f_imp n_e.  Quasi-neutrality n_e = sum Z_j n_j.

Pressure and density: beta = 2 mu0 p / B^2,  p = n_e T_e + T_i sum_ions n_j  [+ (2/3) W_fast if fast_pressure],
so p = beta B^2 / (2 mu0) fixes the absolute density for a given composition (fixed point when the composition
depends on density).  W_fast for a product of birth energy E0: W_k = R_k (tau_se/2) Int_0^E0 dE / (1 + (E_c/E)^1.5).

Charged-product deposition (Stix 1972): dE/dt = -(2E/tau_se) [1 + (E_c/E)^(3/2)],
  E_c = 14.8 A_f T_e [ sum_j n_j Z_j^2 / (n_e A_j) ]^(2/3)   (equal Coulomb logarithms),
  ion share of the energy given up from E0 to 0:  G_i(E0) = (E_c/E0) Int_0^(E0/E_c) dy / (1 + y^(3/2)),
  electron share 1 - G_i.  Non-relativistic electron drag; the 1.5 T_i floor is neglected.

Bremsstrahlung (Putvinski 2019 / Ochs-Fisch 2023 Eq. 14 / Wurzel-Hsu D1-D2; e-i with relativistic correction
plus e-e):  P_B = 7.56e-11 n_e^2 x^(1/2) [ Z_eff (1 + 1.78 x^1.34) + 2.12 x (1 + 1.1 x + x^2 - 1.25 x^2.5) ]
eV cm^3 s^-1 (n in cm^-3), x = T_e / 511 keV, Z_eff = sum n_j Z_j^2 / n_e.  Variant "nonrel": C_B Z_eff n_e^2 T^1/2,
C_B = 5.34e-37 W m^3 keV^-1/2 (W&H Eq. 7, used only for their D-T reference).

Synchrotron (Trubnikov, in the form of Costley 2015 / Xie 2024 Eq. 4.9, uniform plasma):
  P_S = 4.14e-7 n_e20^0.5 T_e^2.5 B^2.5 (1 - R_w)^0.5 (1 + 2.5 T_e/511) a^-0.5   MW m^-3,
capped at the optically thin emission 6.21e-17 B^2 n_e T_e W m^-3 (T_e keV).  R_w = 1 switches it off.

Electron-ion exchange (NRL; Ochs 2022 Eq. A6 with relativistic factor R(T_e)):
  P_ie = sum_j 4.8e-9 Z_j^2 lnL n_j n_e R(T_e) / (A_j T_e^1.5) (T_e - T_j)  [eV cm^-3 s^-1, cgs-eV inputs].

Steady power balance (volume-averaged, uniform plasma):
  P_H + (1 - f_esc) P_ch = P_B + P_S + P_L,    P_L = W / tau_E,    W = 1.5 (n_e T_e + T_i sum n_ions).
Plant (Ochs & Fisch 2023 Eqs. 3, 17 generalised):  P_in = P_H / eta_h,
  P_out = eta_th (P_n + P_B + (1 - eta_syn) P_S) + eta_syn P_S + eta_L (P_L + f_esc P_ch),
  eta_L = eta_dc + (1 - eta_dc) eta_th.   Engineering gain G = P_out / P_in  (O&F's Q_eng = G - 1).
  Ignition: P_H = 0 -> tau_E = W / ((1 - f_esc) P_ch - P_B - P_S).
  Gain G:   P_L = [A + (G/eta_h) (P_dep - P_rad)] / (G/eta_h - eta_L),  A = eta_th (P_n + P_B + (1-eta_syn) P_S)
            + eta_syn P_S + eta_L f_esc P_ch;  tau_E = W / P_L.
  Targets: "gain1" G = 1 (O&F plant breakeven, Q_eng = 0); "fnet" net electric = f_net P_out, G = 1/(1 - f_net).
Self-consistent T_e (option Te_mode="self"): electron balance
  (1 - G_i) P_dep + h_e P_H + P_ie(T_i -> e) = P_B + P_S + c_e W_e / tau_E,
  c_e = 1 ("proportional": each species loses its own energy on tau_E) or 0 ("ions_only", as Ochs 2022/2023).

Pulsed (batch) mode: fill clean fuel at (T_i, T_e) at t = 0 (energy W0 supplied at eta_h); burn for t_b with T
held, P_H(t) = max(0, P_B + P_S + W/tau_E + dW/dt - P_dep), where dW/dt = 1.5 (T_e dn_e/dt + T_i dn_ion/dt) is
the energy needed to bring newly made ions (ash) to the held temperature (p-B11: 2 ions -> 3 ions per reaction,
n_ion +15% in 30 s at the O&F base point; before the 2026-12-08 audit fix this energy was not charged to heating
but was recovered at the dump); species evolve by the rate equations with no removal and no fuelling;
transport P_L = P_H + P_dep - P_rad - dW/dt (= W/tau_E while P_H > 0); at t_b the plasma is dumped, a fraction eta_rec of W(t_b) is recovered as electricity and the rest goes
to the thermal cycle at eta_th.  Cycle gain G_cyc = E_out / E_in with
  E_in = (W0 + Int P_H dt) / eta_h,
  E_out = Int [eta_th (P_n + P_B + (1-eta_syn)P_S) + eta_syn P_S + eta_L P_L] dt + eta_rec W(t_b)
          + eta_th (1 - eta_rec) W(t_b).

-----------------------------------------------------------------------------------------------------------------
p-B11, OCHS & FISCH 2023 (arXiv:2310.18508) FRAMEWORK, four populations f (fast p), p, b, e
-----------------------------------------------------------------------------------------------------------------
Eqs. (4)-(7) of O&F 2023 with the repo kernels (scripts/pb0d_check.py, scripts/pb0d_fast.py; Ochs 2022 + erratum):
  0 = -(K_fp + K_fb + K_fe + K_Ff) E_f + a_f P_a + chi P_H - g_f P_L
  0 = K_fp E_f + K_pb (T_b - T_p) + K_pe (T_e - T_p) - 1.5 K_Fp T_p + a_p P_a + (1 - chi) P_H - g_p P_L
  0 = K_fb E_f + K_pb (T_p - T_b) + K_be (T_e - T_b) - 1.5 (K_Ff + K_Fp) T_b + a_b P_a - g_b P_L
  0 = K_fe E_f + K_pe (T_p - T_e) + K_be (T_b - T_e) - P_B - P_S + a_e P_a
  P_a = E_F (K_Ff + K_Fp) + K_Ff (E_f + 1.5 T_b) + 1.5 K_Fp (T_p + T_b),  E_F = 8.7 MeV  (Eq. 8)
  a_f = eta_a chi, a_p = (1 - eta_a) a_p0 + eta_a (1 - chi), a_b = (1 - eta_a) a_b0, a_e = (1 - eta_a) a_e0
  g_i = U_i / (U_f + U_p + U_b),  U_f = n_f E_f, U_p,b = 1.5 n T  (Eq. 15);  U_K = U_f + U_p + U_b + 1.5 n_e T_e
  n_i = n_f + n_p + n_b = 1e14 cm^-3, n_e = n_f + n_p + 5 n_b.
Synchrotron (added 2026-12-08 after audit; O&F omit it): P_S from sync_W_m3 (Trubnikov, a = 1 m, wall reflectivity
R_w) at the field that holds beta at the state being evaluated, B = sqrt(2 mu0 p / beta), p = n_e T_e + n_p T_p +
n_b T_b + (2/3) n_f E_f, so beta is exact at every solution (equivalent to iterating B to convergence); optionally
at the internal field B sqrt(1 - beta).  P_S enters the electron equation and is treated like bremsstrahlung in the
plant (absorbed at the wall, converted at eta_B): below, P_B stands for P_B + P_S.  sync off reproduces O&F.
Plant: Q_eng = eta_H (eta_B P_B + eta_L P_L) / P_H - 1 (Eq. 3).  Instead of maximising Q_eng at fixed tau_E and
scanning tau_E (the paper's route), we fix Q_eng and minimise tau_E: with a = eta_H / (1 + Q_eng),
  P_H = a (eta_B P_B + eta_L P_L)  and  P_L = P_F + P_H - P_B   =>   P_L = [P_F - (1 - a eta_B) P_B] / (1 - a eta_L).
For each (f_B = n_b/n_i, E_f, T_p) the unknowns (T_b, T_e, n_f) solve the b, e and f equations; the p equation
then holds by energy conservation (its residual is reported).  tau_E = U_K / P_L, minimised over (f_B, E_f, T_p)
(over (f_B, T_p) when chi = 0, where n_f = 0).  The minimum is the paper's breakeven time tau_E^dagger, since
Q_eng* rises monotonically with tau_E.  Ignition (a = 0) gives Ochs 2022's tau_E*.

-----------------------------------------------------------------------------------------------------------------
RUNNING (shared workstation: one process, idle priority, Run Console, checkpoint, pause)
-----------------------------------------------------------------------------------------------------------------
  pythonw scripts/zero_d_advanced_fuels.py [--out F] [--only checks,pB11,...,steady] [--steady-slice A:B]
                                           [--quick] [--fresh]
The full run (~50 min) reports to the Run Console (opentrap.runctl.RunReporter) in phases, one per section, with
units small enough to move: checks 1, pB11 1, pB11 synchrotron 1, pulsed 1, sensitivity 40 (fuel x variant),
headlines 39 (fuel x column x target), steady table 780 (one row each).  Every finished unit goes at once to
<out>.checkpoint.jsonl (exact: numpy types and floats round-trip bit for bit); re-running the same command
continues from it, --fresh starts over; the checkpoint is deleted once --out is written.  A PAUSE flag (repo root
or OPENTRAP_HOME), <out>.pause, or the console's pause stops the run after the unit in flight, exit code 3.
--steady-slice A:B (with --only ...,steady) recomputes rows A..B-1 of the steady table and keeps the other rows
from the existing --out file.  run_time_s is the sum of the unit times over all sessions.
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import sys
import time
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar, root

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from pb0d_fast import maxwellian_sv  # noqa: E402  (p-B11 Maxwellian <sigma v>, cm^3/s, Wang 2026 sigma)

ROOT = _HERE.parent
OUT_JSON = ROOT / "findings" / "zero_d_advanced_fuels.json"

# ---------------------------------------------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------------------------------------------
E_CH = 1.602176634e-19
KEV = 1.602176634e-16          # J per keV
MEV = 1.602176634e-13          # J per MeV
MU0 = 4.0e-7 * math.pi
ME_C2_KEV = 510.999

# product energies, MeV
E_DDP_T, E_DDP_P = 1.01, 3.02
E_DDN_HE3, E_DDN_N = 0.82, 2.45
E_DT_A, E_DT_N = 3.5, 14.1
E_DHE3_A, E_DHE3_P = 3.6, 14.7
E_PB = 8.68

# species: (Z, A)
SPECIES = {"D": (1, 2.0136), "T": (1, 3.0155), "He3": (2, 3.0160), "p": (1, 1.00728),
           "alpha": (2, 4.0015), "B": (5, 11.0093)}

# ---------------------------------------------------------------------------------------------------------------
# Reactivities
# ---------------------------------------------------------------------------------------------------------------
# Bosch & Hale (1992) Table IV coefficients: B_G [keV^1/2], m_r c^2 [keV], C1..C7, validity [keV]
_BH = {
    "DT":   (34.3827, 1124656.0, (1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35000e-2, -1.06750e-4, 1.36600e-5), (0.2, 100.0)),
    "DHe3": (68.7508, 1124572.0, (5.51036e-10, 6.41918e-3, -2.02896e-3, -1.91080e-5, 1.35776e-4, 0.0, 0.0), (0.5, 190.0)),
    "DDp":  (31.3970, 937814.0, (5.65718e-12, 3.41267e-3, 1.99167e-3, 0.0, 1.05060e-5, 0.0, 0.0), (0.2, 100.0)),
    "DDn":  (31.3970, 937814.0, (5.43360e-12, 5.85778e-3, 7.68222e-3, 0.0, -2.96400e-6, 0.0, 0.0), (0.2, 100.0)),
}


def bosch_hale_sv(reaction: str, T_keV: float) -> float:
    """Bosch & Hale (1992) Maxwellian reactivity [cm^3/s].

    theta = T / {1 - T (C2 + T (C4 + T C6)) / [1 + T (C3 + T (C5 + T C7))]},  xi = (B_G^2 / (4 theta))^(1/3),
    <sigma v> = C1 theta sqrt(xi / (m_r c^2 T^3)) exp(-3 xi).
    reaction in {"DT", "DHe3", "DDp" (D(d,p)T), "DDn" (D(d,n)He3)}.  Outside the fit's validity range the formula is
    evaluated anyway (callers record the range in the output metadata).
    """
    bg, mrc2, c, _ = _BH[reaction]
    T = float(T_keV)
    theta = T / (1.0 - T * (c[1] + T * (c[3] + T * c[5])) / (1.0 + T * (c[2] + T * (c[4] + T * c[6]))))
    xi = (bg * bg / (4.0 * theta)) ** (1.0 / 3.0)
    return c[0] * theta * math.sqrt(xi / (mrc2 * T ** 3)) * math.exp(-3.0 * xi)


def bh_valid(reaction: str, T_keV: float) -> bool:
    lo, hi = _BH[reaction][3]
    return lo <= T_keV <= hi


_FM = None


def _fast_model():
    """The repo's calibrated p-B11 model (pb0d_fast.FastModel, Ochs 2022 calibration); built once (~1 s)."""
    global _FM
    if _FM is None:
        from pb0d_fast import FastModel
        _FM = FastModel()
    return _FM


def phi_k(T_p_keV: float) -> float:
    """Ochs 2022 Appendix B kinetic enhancement (erratum value 1.178 at T_p = 0), linear to 1 at 700 keV."""
    return 1.0 + 0.178 * max(0.0, 1.0 - T_p_keV / 700.0)


def sv_pB11(T_p_keV: float, T_b_keV: float | None = None, *, calibrated: bool = True) -> float:
    """p-B11 thermal reactivity [cm^3/s] = scale * phi_k(T_p) * maxwellian_sv(T_eff), T_eff = (11 T_p + T_b)/12.

    calibrated=True: scale = FastModel.thermal_sigma_scale (one constant, Ochs 2022 tau_E* = 459 s) and phi_k,
    identical to FastModel.thermal_sv_ef / E_F.  calibrated=False: raw Wang 2026 Maxwellian (scale 1, no phi_k).
    """
    T_b = T_p_keV if T_b_keV is None else T_b_keV
    T_eff = (11.0 * T_p_keV + T_b) / 12.0
    if not calibrated:
        return maxwellian_sv(T_eff)
    return _fast_model().thermal_sigma_scale * phi_k(T_p_keV) * maxwellian_sv(T_eff)


# ---------------------------------------------------------------------------------------------------------------
# Radiation, collisions, slowing down
# ---------------------------------------------------------------------------------------------------------------
def _rel_R_exact(T_e_keV: float) -> float:
    """Ochs 2022 Eq. (A7) relativistic factor R(T_e) for e-i energy exchange (pb0d_check.rel_factor_R form)."""
    from scipy.integrate import quad
    x = T_e_keV / ME_C2_KEV
    num = (1.0 + 2.0 * x + 2.0 * x * x) * math.sqrt(0.5 * math.pi * x ** 3)
    den, _ = quad(lambda t: t * t * math.exp(-(math.sqrt(1.0 + t * t) - 1.0) / x), 0.0, np.inf, epsrel=1e-10)
    return num / den


_R_T = np.geomspace(0.5, 2000.0, 240)
_R_V = None


def rel_R(T_e_keV: float) -> float:
    """R(T_e), tabulated once (log-linear interpolation; table agrees with quad to < 1e-4)."""
    global _R_V
    if _R_V is None:
        _R_V = np.array([_rel_R_exact(t) for t in _R_T])
    return float(np.interp(math.log(T_e_keV), np.log(_R_T), _R_V))


def brems_W_m3(n_e: float, Zeff: float, T_e_keV: float, model: str = "putvinski") -> float:
    """Bremsstrahlung power density [W/m^3]; n_e [m^-3].  See module docstring for both forms."""
    if model == "nonrel":
        return 5.34e-37 * Zeff * n_e * n_e * math.sqrt(T_e_keV)
    x = T_e_keV / ME_C2_KEV
    bracket = Zeff * (1.0 + 1.78 * x ** 1.34) + 2.12 * x * (1.0 + 1.1 * x + x * x - 1.25 * x ** 2.5)
    n_cm = n_e * 1e-6
    return 7.56e-11 * n_cm * n_cm * math.sqrt(x) * bracket * E_CH * 1e6


def sync_W_m3(n_e: float, T_e_keV: float, B: float, a: float, R_w: float) -> float:
    """Trubnikov synchrotron loss [W/m^3] (Costley 2015 / Xie 2024 Eq. 4.9), capped at optically thin emission."""
    if R_w >= 1.0 or B <= 0.0:
        return 0.0
    p = (4.14e-7 * math.sqrt(n_e / 1e20) * T_e_keV ** 2.5 * B ** 2.5 * math.sqrt(1.0 - R_w)
         * (1.0 + 2.5 * T_e_keV / 511.0) / math.sqrt(a)) * 1e6
    return min(p, 6.21e-17 * B * B * n_e * T_e_keV)


def coulomb_log_e(n_e: float, T_e_keV: float) -> float:
    """NRL electron-ion Coulomb logarithm for T_e > 10 Z^2 eV: 24 - ln(n_e[cm^-3]^0.5 / T_e[eV])."""
    return 24.0 - math.log(math.sqrt(n_e * 1e-6) / (T_e_keV * 1e3))


def critical_energy_keV(A_f: float, T_e_keV: float, ions: list[tuple[float, float, float]], n_e: float) -> float:
    """Stix critical energy E_c = 14.8 A_f T_e [sum n_j Z_j^2 / (n_e A_j)]^(2/3); ions = [(n_j, Z_j, A_j)]."""
    s = sum(n * Z * Z / A for n, Z, A in ions) / n_e
    return 14.8 * A_f * T_e_keV * s ** (2.0 / 3.0)


def stix_ion_fraction(E0: float, Ec: float) -> float:
    """G_i = (Ec/E0) Int_0^(E0/Ec) dy/(1 + y^1.5), closed form:
    Int_0^u dy/(1+y^1.5) with w = sqrt(u):  (1/3) ln[(1 - w + w^2)/(1 + w)^2] + (2/sqrt3) [atan((2w - 1)/sqrt3) + pi/6].
    """
    u = E0 / Ec
    if u < 1e-6:
        return 1.0
    w = math.sqrt(u)
    integral = (math.log((1.0 - w + w * w) / (1.0 + w) ** 2) / 3.0
                + 2.0 / math.sqrt(3.0) * (math.atan((2.0 * w - 1.0) / math.sqrt(3.0)) + math.pi / 6.0))
    return integral / u


def _stix_energy_integral(E0: float, Ec: float) -> float:
    """Int_0^E0 dE / (1 + (Ec/E)^1.5) = E0 - Ec * u * G_i(u) (u = E0/Ec)."""
    return E0 * (1.0 - stix_ion_fraction(E0, Ec))


def tau_se_s(A_f: float, Z_f: float, T_e_keV: float, n_e: float) -> float:
    """Spitzer fast-ion slowing time on electrons: 6.27e8 A T_e[eV]^1.5 / (Z^2 n_e[cm^-3] lnL) s."""
    return 6.27e8 * A_f * (T_e_keV * 1e3) ** 1.5 / (Z_f * Z_f * n_e * 1e-6 * coulomb_log_e(n_e, T_e_keV))


# ---------------------------------------------------------------------------------------------------------------
# Generic model parameters
# ---------------------------------------------------------------------------------------------------------------
INF = float("inf")


@dataclass
class Params:
    fuel: str = "DHe3"                 # "DHe3", "catDD", "DT", "pB11"
    T_i: float = 60.0                  # keV
    T_e: float = 60.0                  # keV (input, or starting value when Te_mode="self")
    Te_mode: str = "input"             # "input" or "self"
    loss_partition: str = "proportional"   # electrons lose W_e/tau_E ("proportional") or nothing ("ions_only")
    h_e: float = 0.0                   # fraction of external heating going to electrons (self T_e only)
    density_mode: str = "beta"         # "beta" (from beta, B), "ne" (n_e = n_fixed), "ni" (n_ions = n_fixed)
    n_fixed: float = 1e20
    B: float = 10.0                    # T
    beta: float = 0.4
    a: float = 1.0                     # minor radius for synchrotron [m]
    sync_internal_field: bool = False  # evaluate P_S at the internal field B sqrt(1 - beta) instead of the vacuum B
    R_w: float = 1.0                   # synchrotron wall reflectivity (1 = no synchrotron loss)
    eta_syn: float = 0.0               # fraction of escaping synchrotron power converted directly (rectenna)
    x_He3: float = 1.0                 # n_He3 / n_D for D-He3 (1 = 50:50)
    x_B: float = 0.15 / 0.85           # n_B / n_p for p-B11
    include_DD: bool = True            # D-D side reactions in D-He3
    tritium: str = "a"                 # "a" burned in place, "b" stored -> He3 returned, "c" discarded
    k_T: float = 1.0                   # tau_T / tau_E for option (a)
    f_if: float = 0.07                 # fraction of D-D tritons fusing in flight
    k_ash: float = 0.0                 # tau_ash / tau_E (0 = ash removed at once)
    ash_protons: bool = True           # D fuels: protons are retained as ash with tau_ash (False: helium ash only,
                                       # Nevins 1998's tau*_He convention)
    Z_imp: float = 8.0
    f_imp: float = 0.0                 # n_imp / n_e
    brems_model: str = "putvinski"
    fast_pressure: bool = False
    f_esc: float = 0.0                 # fraction of charged-product power escaping unthermalised (to direct converter)
    ash_esc_consistent: bool = False   # True: the escaped fraction f_esc of every charged-product ash species
                                       # (alpha, protons) is taken out of the ash source, S -> (1 - f_esc) S
                                       # (T-137); False (default): escaped products still counted as ash
    # plant
    eta_th: float = 0.4
    eta_h: float = 0.7
    eta_dc: float = 0.0


def _B_sync(p: Params) -> float:
    """Field used in the synchrotron term: vacuum B, or the diamagnetically reduced B sqrt(1 - beta) (pressure
    balance B_in^2 / 2 mu0 + p = B^2 / 2 mu0) when p.sync_internal_field."""
    return p.B * math.sqrt(max(0.0, 1.0 - p.beta)) if p.sync_internal_field else p.B


def _eta_L(p: Params) -> float:
    return p.eta_dc + (1.0 - p.eta_dc) * p.eta_th


# ---------------------------------------------------------------------------------------------------------------
# Generic model: composition and state
# ---------------------------------------------------------------------------------------------------------------
def _sv_all(p: Params) -> dict:
    """Reactivities at T_i in m^3/s."""
    T = p.T_i
    out = {"DDp": bosch_hale_sv("DDp", T) * 1e-6, "DDn": bosch_hale_sv("DDn", T) * 1e-6,
           "DT": bosch_hale_sv("DT", T) * 1e-6, "DHe3": bosch_hale_sv("DHe3", T) * 1e-6}
    if p.fuel == "pB11":
        out["pB"] = sv_pB11(T) * 1e-6
    return out


def _composition(p: Params, n1: float, tau_E: float | None, sv: dict) -> dict:
    """Densities [m^-3] of all species for a primary-fuel density n1 (n_D, or n_p for p-B11)."""
    def tau(k):
        if k == 0.0:
            return 0.0
        if math.isinf(k):
            return INF
        if tau_E is None or not math.isfinite(tau_E):
            return INF
        return k * tau_E

    n = {k: 0.0 for k in SPECIES}
    tau_ash = tau(p.k_ash)
    if p.fuel == "pB11":
        n["p"] = n1
        n["B"] = p.x_B * n1
        S_a = 3.0 * n["p"] * n["B"] * sv["pB"]
        if p.ash_esc_consistent:
            S_a = (1.0 - p.f_esc) * S_a
        n["alpha"] = S_a * tau_ash if math.isfinite(tau_ash) else INF
    else:
        nD = n1
        n["D"] = nD
        dd = p.fuel in ("catDD", "DHe3") and (p.fuel == "catDD" or p.include_DD)
        R_DDp = 0.5 * nD * nD * sv["DDp"] if dd else 0.0
        R_DDn = 0.5 * nD * nD * sv["DDn"] if dd else 0.0
        if p.fuel == "DT":
            n["T"] = nD
        elif p.tritium == "a" and dd:
            tT = tau(p.k_T)
            loss = nD * sv["DT"] + (0.0 if not math.isfinite(tT) else (INF if tT == 0 else 1.0 / tT))
            n["T"] = (1.0 - p.f_if) * R_DDp / loss
        if p.fuel == "DHe3":
            n["He3"] = p.x_He3 * nD
        elif p.fuel == "catDD":
            src = R_DDn + ((1.0 - p.f_if) * R_DDp if p.tritium == "b" else 0.0)
            n["He3"] = src / (nD * sv["DHe3"])
        R_DT = nD * n["T"] * sv["DT"]
        R_DHe3 = nD * n["He3"] * sv["DHe3"]
        S_a = R_DT + R_DHe3 + p.f_if * R_DDp
        S_p = R_DDp + R_DHe3
        if p.ash_esc_consistent:
            S_a = (1.0 - p.f_esc) * S_a
            S_p = (1.0 - p.f_esc) * S_p
        n["alpha"] = S_a * tau_ash
        n["p"] = S_p * tau_ash if p.ash_protons else 0.0
    if any(math.isinf(v) for v in n.values()):
        raise ValueError("ash grows without bound: k_ash finite but tau_E missing")
    ne_fuel = sum(SPECIES[k][0] * v for k, v in n.items())
    if p.f_imp * p.Z_imp >= 1.0:
        raise ValueError("impurity fraction too large")
    n_e = ne_fuel / (1.0 - p.f_imp * p.Z_imp)
    n["imp"] = p.f_imp * n_e
    n["e"] = n_e
    return n


def _ions(n: dict, p: Params) -> list[tuple[float, float, float]]:
    out = [(n[k], SPECIES[k][0], SPECIES[k][1]) for k in SPECIES if n[k] > 0.0]
    if n["imp"] > 0.0:
        out.append((n["imp"], p.Z_imp, 2.0 * p.Z_imp))
    return out


def _reactions(n: dict, p: Params, sv: dict) -> list[tuple[str, float, list]]:
    """[(name, rate m^-3 s^-1, [(product, E_MeV, A, Z, charged)])]."""
    out = []
    if p.fuel == "pB11":
        R = n["p"] * n["B"] * sv["pB"]
        out.append(("pB", R, [("alpha", E_PB / 3.0, 4.0015, 2, True)] * 3))
        return out
    nD = n["D"]
    dd = p.fuel == "catDD" or (p.fuel == "DHe3" and p.include_DD)
    if dd:
        R_DDp = 0.5 * nD * nD * sv["DDp"]
        out.append(("DDp", R_DDp, [("T", E_DDP_T, 3.0155, 1, True), ("p", E_DDP_P, 1.00728, 1, True)]))
        out.append(("DDn", 0.5 * nD * nD * sv["DDn"], [("He3", E_DDN_HE3, 3.016, 2, True), ("n", E_DDN_N, 1, 0, False)]))
        out.append(("DT_inflight", p.f_if * R_DDp, [("alpha", E_DT_A, 4.0015, 2, True), ("n", E_DT_N, 1, 0, False)]))
    if n["T"] > 0.0:
        out.append(("DT", nD * n["T"] * sv["DT"], [("alpha", E_DT_A, 4.0015, 2, True), ("n", E_DT_N, 1, 0, False)]))
    if n["He3"] > 0.0:
        out.append(("DHe3", nD * n["He3"] * sv["DHe3"], [("alpha", E_DHE3_A, 4.0015, 2, True), ("p", E_DHE3_P, 1.00728, 1, True)]))
    return out


def _pressure_per_n1(p: Params, n: dict, n1: float, extra_fast_W: float) -> float:
    n_ion = sum(v for k, v in n.items() if k != "e")
    return (n["e"] * p.T_e + n_ion * p.T_i) * KEV + (2.0 / 3.0) * extra_fast_W


def state(p: Params, tau_E: float | None = None) -> dict:
    """All densities, powers [W/m^3] and energies [J/m^3] of the generic model at (p, tau_E).

    tau_E is needed only when the composition depends on it (k_ash > 0, or option (a) with finite k_T).
    """
    sv = _sv_all(p)
    target_p = p.beta * p.B ** 2 / (2.0 * MU0) if p.density_mode == "beta" else None
    n1 = 1e20
    for _ in range(200):
        n = _composition(p, n1, tau_E, sv)
        W_fast = 0.0
        if p.fast_pressure:
            W_fast = _fast_energy(n, p, sv)
        if p.density_mode == "beta":
            pr = _pressure_per_n1(p, n, n1, W_fast)
            new = n1 * target_p / pr
        elif p.density_mode == "ne":
            new = n1 * p.n_fixed / n["e"]
        else:
            n_ion = sum(v for k, v in n.items() if k != "e")
            new = n1 * p.n_fixed / n_ion
        if abs(new / n1 - 1.0) < 1e-12:
            n1 = new
            break
        n1 = new
    n = _composition(p, n1, tau_E, sv)
    W_fast = _fast_energy(n, p, sv) if p.fast_pressure else 0.0
    ions = _ions(n, p)
    n_e = n["e"]
    Zeff = sum(nj * Z * Z for nj, Z, _ in ions) / n_e
    reacts = _reactions(n, p, sv)
    P_fus = P_ch = P_n = P_ch_i = 0.0
    by_reaction = {}
    for name, R, prods in reacts:
        Pr = 0.0
        for prod, E, A, Z, charged in prods:
            P = R * E * MEV
            Pr += P
            if charged:
                P_ch += P
                Ec = critical_energy_keV(A, p.T_e, ions, n_e)
                P_ch_i += P * stix_ion_fraction(E * 1e3, Ec)
            else:
                P_n += P
        by_reaction[name] = Pr
        P_fus += Pr
    P_B = brems_W_m3(n_e, Zeff, p.T_e, p.brems_model)
    P_S = sync_W_m3(n_e, p.T_e, _B_sync(p), p.a, p.R_w)
    n_ion = sum(v for k, v in n.items() if k != "e")
    W_e = 1.5 * n_e * p.T_e * KEV
    W_i = 1.5 * n_ion * p.T_i * KEV
    return dict(n=n, n_e=n_e, n_ion=n_ion, Zeff=Zeff, P_fus=P_fus, P_ch=P_ch, P_n=P_n,
                f_ch_ion=(P_ch_i / P_ch if P_ch > 0 else 0.0), P_B=P_B, P_S=P_S, W=W_e + W_i, W_e=W_e, W_i=W_i,
                W_fast=W_fast, by_reaction=by_reaction, sv=sv,
                pressure_Pa=(n_e * p.T_e + n_ion * p.T_i) * KEV + (2.0 / 3.0) * W_fast)


def _fast_energy(n: dict, p: Params, sv: dict) -> float:
    """Slowing-down energy density of charged products [J/m^3], Stix; module docstring."""
    ions = _ions(n, p)
    W = 0.0
    for _, R, prods in _reactions(n, p, sv):
        for prod, E, A, Z, charged in prods:
            if not charged:
                continue
            Ec = critical_energy_keV(A, p.T_e, ions, n["e"])
            ts = tau_se_s(A, Z, p.T_e, n["e"])
            W += R * 0.5 * ts * _stix_energy_integral(E * 1e3, Ec) * KEV
    return W


def P_ie_W_m3(p: Params, st: dict) -> float:
    """Electron -> ion exchange power [W/m^3] (positive when T_e > T_i); module docstring."""
    n_e = st["n_e"]
    lam = coulomb_log_e(n_e, p.T_e)
    R = rel_R(p.T_e)
    Te_eV = p.T_e * 1e3
    s = sum(nj * 1e-6 * Z * Z / A for nj, Z, A in _ions(st["n"], p))
    K = 4.8e-9 * lam * s * n_e * 1e-6 * R / Te_eV ** 1.5     # eV cm^-3 s^-1 per eV
    return K * (Te_eV - p.T_i * 1e3) * E_CH * 1e6


def _gain_value(target) -> float | None:
    """target: "ignition" | ("gain", G) | ("fnet", f)."""
    if target == "ignition":
        return None
    kind, v = target
    if kind == "gain":
        return float(v)
    if kind == "fnet":
        return 1.0 / (1.0 - float(v))
    raise ValueError(target)


def _P_L_for_target(p: Params, st: dict, G: float | None) -> float:
    P_dep = (1.0 - p.f_esc) * st["P_ch"]
    P_rad = st["P_B"] + st["P_S"]
    if G is None:
        return P_dep - P_rad
    eta_L = _eta_L(p)
    A = (p.eta_th * (st["P_n"] + st["P_B"] + (1.0 - p.eta_syn) * st["P_S"]) + p.eta_syn * st["P_S"]
         + eta_L * p.f_esc * st["P_ch"])
    den = G / p.eta_h - eta_L
    if den <= 0.0:
        return INF   # any tau works: direct conversion of transport beats the heating cost
    return (A + (G / p.eta_h) * (P_dep - P_rad)) / den


def plant_powers(p: Params, st: dict, P_L: float) -> dict:
    P_dep = (1.0 - p.f_esc) * st["P_ch"]
    P_H = P_L + st["P_B"] + st["P_S"] - P_dep
    eta_L = _eta_L(p)
    P_out = (p.eta_th * (st["P_n"] + st["P_B"] + (1.0 - p.eta_syn) * st["P_S"]) + p.eta_syn * st["P_S"]
             + eta_L * (P_L + p.f_esc * st["P_ch"]))
    P_in = max(P_H, 0.0) / p.eta_h
    return dict(P_H=P_H, P_out=P_out, P_in=P_in, G=(P_out / P_in if P_in > 0 else INF))


def _needs_tau(p: Params) -> bool:
    return p.k_ash > 0.0 or (p.tritium == "a" and math.isfinite(p.k_T) and p.fuel in ("catDD", "DHe3"))


def required_tau_Te_fixed(p: Params, target="ignition") -> dict:
    """Required tau_E at given (T_i, T_e); fixed point in tau_E when the composition depends on it."""
    G = _gain_value(target)
    tau = None
    if _needs_tau(p):
        tau = 1.0
    for it in range(300):
        st = state(p, tau)
        P_L = _P_L_for_target(p, st, G)
        new = st["W"] / P_L if P_L > 0 else INF
        if tau is None or not _needs_tau(p):
            tau = new
            break
        if not math.isfinite(new):
            tau = INF
            break
        if abs(new / tau - 1.0) < 1e-9:
            tau = new
            break
        tau = math.sqrt(tau * new) if it > 20 else new   # geometric damping if slow
    st = state(p, tau if math.isfinite(tau) else None) if _needs_tau(p) and math.isfinite(tau) else st
    P_L = _P_L_for_target(p, st, G)
    tau = st["W"] / P_L if P_L > 0 else INF
    return _summarise(p, st, tau, P_L)


def _summarise(p: Params, st: dict, tau: float, P_L: float) -> dict:
    pp = plant_powers(p, st, P_L) if math.isfinite(tau) else {}
    return dict(tau_E=tau, T_i=p.T_i, T_e=p.T_e, n_e=st["n_e"], n_ion=st["n_ion"],
                n_e_tau=st["n_e"] * tau, n_i_tau=st["n_ion"] * tau, n_i_T_tau=st["n_ion"] * p.T_i * tau,
                P_fus=st["P_fus"], P_ch=st["P_ch"], P_n=st["P_n"], P_B=st["P_B"], P_S=st["P_S"], W=st["W"],
                f_ch_ion=st["f_ch_ion"], Zeff=st["Zeff"], beta_check=2 * MU0 * st["pressure_Pa"] / p.B ** 2,
                neutron_share=st["P_n"] / st["P_fus"] if st["P_fus"] > 0 else 0.0,
                n_ratio={k: v / st["n_e"] for k, v in st["n"].items() if v > 0 and k != "e"},
                P_H=pp.get("P_H"), G=pp.get("G"), P_L=P_L if math.isfinite(tau) else None)


def required_tau(p: Params, target="ignition") -> dict:
    """Required tau_E; with Te_mode="self" T_e is found from the electron balance (module docstring)."""
    if p.Te_mode == "input":
        return required_tau_Te_fixed(p, target)
    c_e = 1.0 if p.loss_partition == "proportional" else 0.0

    def resid(Te):
        q = replace(p, T_e=Te, Te_mode="input")
        r = required_tau_Te_fixed(q, target)
        if not math.isfinite(r["tau_E"]) or r["tau_E"] <= 0:
            return None, r
        st = state(q, r["tau_E"] if _needs_tau(q) else None)
        P_dep = (1.0 - q.f_esc) * st["P_ch"]
        P_H = max(r["P_H"] or 0.0, 0.0)
        heat_e = (1.0 - st["f_ch_ion"]) * P_dep + q.h_e * P_H - P_ie_W_m3(q, st)
        loss_e = st["P_B"] + st["P_S"] + c_e * st["W_e"] / r["tau_E"]
        return (heat_e - loss_e) / st["P_fus"], r

    # T_e grid, then bracketing at the existence edges: where one grid neighbour has a finite required tau_E and the
    # other has none, the edge is located by bisection (14 halvings in log T_e) and the last finite point before it
    # is added to the grid, so an electron-balance root lying within one grid step of the edge is not lost
    # (audit 2026-12-08: stored-tritium D-D with ash and oxygen was reported "none" for this reason).
    grid = list(np.geomspace(max(1.0, 0.05 * p.T_i), 2.5 * p.T_i, 28))
    vals = [resid(t) for t in grid]
    pts = list(zip(grid, vals))
    extra = []
    for i in range(len(grid) - 1):
        (t0, v0), (t1, v1) = pts[i], pts[i + 1]
        if (v0[0] is None) == (v1[0] is None):
            continue
        good, bad = (t0, t1) if v0[0] is not None else (t1, t0)
        for _ in range(14):
            mid = math.sqrt(good * bad)
            vm = resid(mid)
            if vm[0] is None:
                bad = mid
            else:
                good = mid
                extra.append((mid, vm))
    pts = sorted(pts + extra, key=lambda x: x[0])
    best = None
    for i in range(len(pts) - 1):
        (t0, v0), (t1, v1) = pts[i], pts[i + 1]
        f0, f1 = v0[0], v1[0]
        if f0 is None or f1 is None or f0 * f1 > 0:
            continue
        Te = brentq(lambda t: resid(t)[0], t0, t1, xtol=1e-6 * t0, rtol=1e-10)
        r = resid(Te)[1]
        if best is None or r["tau_E"] < best["tau_E"]:
            best = r
    if best is None:
        out = dict(tau_E=INF, T_i=p.T_i, T_e=float("nan"))
        return out
    return best


def optimise_Ti(p: Params, target, T_lo: float, T_hi: float, n_grid: int = 16) -> dict:
    """Minimum required tau_E over T_i.  T_e = T_i if Te_mode="equal".

    1. Coarse grid of n_grid points in log T_i.
    2. Bracketing scan: if no grid point has a solution, a 4x finer grid; then every interval between a point with a
       solution and one without is bisected (12 halvings) to the existence edge, adding the last solution point
       (the minimum often sits on that edge, where the ash fixed point or the electron balance ceases to exist).
    3. Bounded Brent refine on log T_i around the best point, restricted to points with a solution.
    The result carries status "found" or "none found" with the T_i range and number of points searched; "none
    found" means no solution on that search, not a proof that none exists.
    """
    cache = {}

    def f(logT):
        if logT not in cache:
            T = math.exp(logT)
            q = replace(p, T_i=T, T_e=(T if p.Te_mode == "equal" else p.T_e))
            if q.Te_mode == "equal":
                q = replace(q, Te_mode="input")
            cache[logT] = required_tau(q, target)
        return cache[logT]

    def ok(lg):
        t = f(lg)["tau_E"]
        return math.isfinite(t) and t > 0

    grid = list(np.linspace(math.log(T_lo), math.log(T_hi), n_grid))
    for g in grid:
        f(g)
    if not any(ok(g) for g in grid):
        grid = list(np.linspace(math.log(T_lo), math.log(T_hi), 4 * n_grid))
        for g in grid:
            f(g)
    for i in range(len(grid) - 1):
        a, b = grid[i], grid[i + 1]
        if ok(a) == ok(b):
            continue
        good, bad = (a, b) if ok(a) else (b, a)
        for _ in range(12):
            mid = 0.5 * (good + bad)
            if ok(mid):
                good = mid
            else:
                bad = mid
    pts = sorted(lg for lg in cache if ok(lg))
    status = dict(status="none found", search=f"T_i {T_lo:g}-{T_hi:g} keV, {len(cache)} points")
    if not pts:
        r = dict(tau_E=INF, T_i=None, T_e=None)
        r.update(status)
        return r
    j = int(np.argmin([f(lg)["tau_E"] for lg in pts]))
    lo, hi = pts[max(j - 1, 0)], pts[min(j + 1, len(pts) - 1)]
    best = f(pts[j])
    if hi > lo:
        res = minimize_scalar(lambda g: f(g)["tau_E"] if ok(g) else 1e30, bounds=(lo, hi), method="bounded",
                              options=dict(xatol=2e-3))
        if ok(res.x) and f(res.x)["tau_E"] < best["tau_E"]:
            best = f(res.x)
    r = dict(best)
    r.update(status="found", search=f"T_i {T_lo:g}-{T_hi:g} keV, {len(cache)} points")
    return r


# ---------------------------------------------------------------------------------------------------------------
# Wurzel & Hsu 2022 (arXiv:2105.10954, App. D) minimum ignition triple products
# ---------------------------------------------------------------------------------------------------------------
def wurzel_hsu_params(fuel: str) -> Params:
    """W&H assumptions: T = T_i = T_e; no synchrotron; ash and products leave at once; no impurities;
    D-T 50:50 with non-relativistic bremsstrahlung (W&H Eq. 7, Z = 1, C_B = 5.34e-37); D-He3 at k_j = 1/(2 Z_j)
    (n_He3/n_D = 1/2) with relativistic e-i + e-e bremsstrahlung (Eq. D1-D2), D-D side reactions ignored;
    catalysed D-D: T and He3 burn at the rate they are made (option (a), k_T = inf), no in-flight burn (f_if = 0),
    same bremsstrahlung.  Fusion products deposit fully (f_c = charged fraction).  Density is irrelevant
    (n^2 cancels); n_i = 1e20 m^-3 is used."""
    base = dict(Te_mode="input", density_mode="ni", n_fixed=1e20, R_w=1.0, k_ash=0.0, f_imp=0.0, f_if=0.0)
    if fuel == "DT":
        return Params(fuel="DT", brems_model="nonrel", **base)
    if fuel == "DHe3":
        return Params(fuel="DHe3", x_He3=0.5, include_DD=False, **base)
    if fuel == "catDD":
        return Params(fuel="catDD", tritium="a", k_T=INF, **base)
    raise ValueError(fuel)


def min_ignition_triple_product(fuel: str) -> dict:
    """min over T of n_i T tau_E at ignition, W&H assumptions (m^-3 keV s)."""
    p = wurzel_hsu_params(fuel)

    def tp(T):
        r = required_tau(replace(p, T_i=T, T_e=T), "ignition")
        return r["n_i_T_tau"] if math.isfinite(r["tau_E"]) else 1e40
    lo, hi = {"DT": (5.0, 60.0), "DHe3": (30.0, 180.0), "catDD": (20.0, 100.0)}[fuel]
    grid = np.geomspace(lo, hi, 60)
    v = [tp(t) for t in grid]
    i = int(np.argmin(v))
    res = minimize_scalar(lambda lt: tp(math.exp(lt)), bounds=(math.log(grid[max(i - 1, 0)]),
                          math.log(grid[min(i + 1, len(grid) - 1)])), method="bounded", options=dict(xatol=1e-5))
    T = float(math.exp(res.x))
    return dict(fuel=fuel, T_keV=T, n_i_T_tau=float(res.fun), bh_valid=all(bh_valid(r, T) for r in ("DT", "DDp", "DHe3")))


# ---------------------------------------------------------------------------------------------------------------
# Energy per D-D reaction in the catalysed cycle
# ---------------------------------------------------------------------------------------------------------------
def energy_per_DD_MeV(tritium: str, *, f_if: float = 0.0, branch_p: float = 0.5) -> float:
    """Energy released per D-D reaction, all He3 burned with D.
    (b) stored: every D-D gives one A=3 nucleus that ends as He3 -> E = <E_DD> + (1 - b_p f_if) E_DHe3 + b_p f_if E_DT.
    (c) discarded: E = <E_DD> + (1 - b_p) E_DHe3 + b_p f_if E_DT.
    (a) all burned: E = <E_DD> + (1 - b_p) E_DHe3 + b_p E_DT.
    <E_DD> = b_p (1.01 + 3.02) + (1 - b_p)(0.82 + 2.45); b_p = D(d,p)T branch share."""
    e_dd = branch_p * (E_DDP_T + E_DDP_P) + (1 - branch_p) * (E_DDN_HE3 + E_DDN_N)
    e_dhe3, e_dt = E_DHE3_A + E_DHE3_P, E_DT_A + E_DT_N
    if tritium == "b":
        return e_dd + (1 - branch_p) * e_dhe3 + branch_p * ((1 - f_if) * e_dhe3 + f_if * e_dt)
    if tritium == "c":
        return e_dd + (1 - branch_p) * e_dhe3 + branch_p * f_if * e_dt
    if tritium == "a":
        return e_dd + (1 - branch_p) * e_dhe3 + branch_p * e_dt
    raise ValueError(tritium)


# ---------------------------------------------------------------------------------------------------------------
# Kesner 2004 design point (NF 44, 193, Table 2, source A)
# ---------------------------------------------------------------------------------------------------------------
KESNER = dict(T_i=41.0, T_e=30.0, n_e=5.7e20, Zeff=1.5, W_P_J=2.94e9, P_fus_MW=610.0, P_brem_MW=430.0,
              tau_E_s=5.1, P_n245_MW=34.0, P_n141_MW=14.0, p_peak_MPa=5.4)


def kesner_point(f_if: float = 0.07) -> dict:
    """Uniform 0-D plasma at Kesner's peak values: T_i 41, T_e 30 keV, n_e 5.7e20, He-catalysed (option b,
    tritium removed, decay He3 returned, He3 recycled), f_if of tritons fusing in flight, oxygen impurity set so that
    Z_eff = 1.5 (Kesner sets Z_eff = 1.5 with 1% oxygen), no synchrotron (Kesner: high wall reflectivity, ignored).
    Volume: none is given; V_eff = W_P / w with Kesner's stored energy W_P = 2.94 GJ.  Kesner's tau_E^global is
    W_P / (P_fus - P_n) (2.94 GJ / 5.1 s = 576 MW = 610 - 34 MW), i.e. radiation counted as a loss."""
    def zeff_of(f):
        st = state(Params(fuel="catDD", tritium="b", f_if=f_if, T_i=41.0, T_e=30.0, density_mode="ne",
                          n_fixed=KESNER["n_e"], R_w=1.0, f_imp=f, Z_imp=8.0))
        return st["Zeff"] - KESNER["Zeff"]
    f_imp = brentq(zeff_of, 0.0, 0.05, xtol=1e-12)
    p = Params(fuel="catDD", tritium="b", f_if=f_if, T_i=41.0, T_e=30.0, density_mode="ne",
               n_fixed=KESNER["n_e"], R_w=1.0, f_imp=f_imp, Z_imp=8.0)
    st = state(p)
    V = KESNER["W_P_J"] / st["W"]
    P_fus = st["P_fus"] * V / 1e6
    P_B = st["P_B"] * V / 1e6
    P_n = st["P_n"] * V / 1e6
    tau_glob = KESNER["W_P_J"] / ((st["P_fus"] - st["P_n"]) * V)
    ign = required_tau(p, "ignition")
    return dict(f_imp_O=f_imp, Zeff=st["Zeff"], V_eff_m3=V, P_fus_MW=P_fus, P_brem_MW=P_B, P_n_MW=P_n,
                tau_E_global_s=tau_glob, tau_E_transport_ignition_s=ign["tau_E"],
                pressure_MPa=st["pressure_Pa"] / 1e6, n_He3_over_nD=st["n"]["He3"] / st["n"]["D"],
                brem_over_fus=st["P_B"] / st["P_fus"], f_ch_ion=st["f_ch_ion"])


def kesner_profile_point(f_if: float = 0.07, n_r: int = 400) -> dict:
    """Kesner's own profile laws integrated outside the pressure peak (R_p = 10.3 m to the wall at 30 m):
    point-dipole flux-tube volume U ~ r^4, dV ~ U dpsi ~ r^2 dr; n_e ~ 1/U ~ r^-4; p ~ U^-gamma (gamma = 5/3),
    so T_i ~ r^-(8/3); T_e = min(T_i, 30 keV); composition as kesner_point.  Normalised by W_P = 2.94 GJ.
    The region between the coil and R_p and the flat-density edge layer are left out (no geometry given)."""
    k = kesner_point(f_if)
    base = Params(fuel="catDD", tritium="b", f_if=f_if, T_i=41.0, T_e=30.0, density_mode="ne",
                  n_fixed=KESNER["n_e"], R_w=1.0, f_imp=k["f_imp_O"], Z_imp=8.0)
    xs = np.geomspace(1.0, 30.0 / 10.3, n_r)
    cols = {"W": [], "P_fus": [], "P_B": [], "P_n": []}
    for x in xs:
        Ti = 41.0 * x ** (-8.0 / 3.0)
        st = state(replace(base, T_i=Ti, T_e=min(Ti, 30.0), n_fixed=KESNER["n_e"] * x ** -4))
        for c in cols:
            cols[c].append(st[c])
    w = xs ** 2
    I = {c: float(np.trapezoid(np.array(v) * w, xs)) for c, v in cols.items()}
    C = KESNER["W_P_J"] / I["W"]
    return dict(P_fus_MW=C * I["P_fus"] / 1e6, P_brem_MW=C * I["P_B"] / 1e6, P_n_MW=C * I["P_n"] / 1e6,
                tau_E_global_s=KESNER["W_P_J"] / (C * (I["P_fus"] - I["P_n"])),
                neutron_share=I["P_n"] / I["P_fus"], brem_over_fus=I["P_B"] / I["P_fus"])


# ---------------------------------------------------------------------------------------------------------------
# Pulsed (batch) mode
# ---------------------------------------------------------------------------------------------------------------
def _rhs_batch(p: Params, n: dict, sv: dict) -> dict:
    """dn/dt with no removal and no fuelling, at fixed temperatures."""
    d = {k: 0.0 for k in n}
    if p.fuel == "pB11":
        R = n["p"] * n["B"] * sv["pB"]
        d["p"] -= R; d["B"] -= R; d["alpha"] += 3 * R
        return d
    nD = n["D"]
    dd = p.fuel == "catDD" or (p.fuel == "DHe3" and p.include_DD)
    R_DDp = 0.5 * nD * nD * sv["DDp"] if dd else 0.0
    R_DDn = 0.5 * nD * nD * sv["DDn"] if dd else 0.0
    R_if = p.f_if * R_DDp
    R_DT = nD * n["T"] * sv["DT"]
    R_DHe3 = nD * n["He3"] * sv["DHe3"]
    d["D"] = -2 * (R_DDp + R_DDn) - R_if - R_DT - R_DHe3
    d["T"] = (1 - p.f_if) * R_DDp - R_DT
    d["He3"] = R_DDn - R_DHe3
    d["p"] = R_DDp + R_DHe3
    d["alpha"] = R_if + R_DT + R_DHe3
    return d


def _batch_powers(p: Params, n: dict, sv: dict) -> dict:
    nn = dict(n)
    ne = sum(SPECIES[k][0] * nn[k] for k in SPECIES) + p.Z_imp * nn.get("imp", 0.0)
    nn["e"] = ne
    ions = _ions(nn, p)
    Zeff = sum(nj * Z * Z for nj, Z, _ in ions) / ne
    P_ch = P_n = 0.0
    for _, R, prods in _reactions(nn, p, sv):
        for prod, E, A, Z, charged in prods:
            if charged:
                P_ch += R * E * MEV
            else:
                P_n += R * E * MEV
    n_ion = sum(v for k, v in nn.items() if k not in ("e",))
    W = 1.5 * (ne * p.T_e + n_ion * p.T_i) * KEV
    d = _rhs_batch(p, n, sv)
    dne = sum(SPECIES[k][0] * d.get(k, 0.0) for k in SPECIES)
    dni = sum(d.get(k, 0.0) for k in SPECIES)
    dWdt = 1.5 * (dne * p.T_e + dni * p.T_i) * KEV
    return dict(P_ch=P_ch, P_n=P_n, dWdt=dWdt, P_B=brems_W_m3(ne, Zeff, p.T_e, p.brems_model),
                P_S=sync_W_m3(ne, p.T_e, _B_sync(p), p.a, p.R_w), W=W)


def batch_history(p: Params, t_b: float, *, n0: dict | None = None, freeze: bool = False, n_steps: int = 400) -> dict:
    """Time series of the powers during a batch burn (RK4 on a log-spaced grid; T fixed).
    n0: initial densities (default: clean fuel at the steady-state fuel density for (p, k_ash = 0)).
    freeze: hold composition fixed (used for the steady-state limit test)."""
    sv = _sv_all(p)
    if n0 is None:
        st = state(replace(p, k_ash=0.0, tritium=("c" if p.fuel != "DT" else p.tritium)))
        n0 = {k: v for k, v in st["n"].items() if k != "e"}
        for k in ("T", "alpha"):
            if p.fuel != "DT":
                n0[k] = 0.0
        n0["p"] = n0["p"] if p.fuel == "pB11" else 0.0
        if p.fuel == "catDD":
            n0["He3"] = 0.0
    keys = list(n0.keys())
    t = np.concatenate([[0.0], np.geomspace(min(1e-4, t_b / 1e3), t_b, n_steps)])
    y = np.array([n0[k] for k in keys], dtype=float)
    hist = []

    def f(yv):
        nd = dict(zip(keys, np.maximum(yv, 0.0)))
        d = _rhs_batch(p, nd, sv)
        return np.array([d.get(k, 0.0) for k in keys])

    for i in range(len(t)):
        nd = dict(zip(keys, np.maximum(y, 0.0)))
        hist.append(_batch_powers(p, nd, sv))
        if i == len(t) - 1 or freeze:
            if freeze and i < len(t) - 1:
                continue
            break
        h = t[i + 1] - t[i]
        k1 = f(y); k2 = f(y + 0.5 * h * k1); k3 = f(y + 0.5 * h * k2); k4 = f(y + h * k3)
        y = y + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    arr = {k: np.array([h[k] for h in hist]) for k in hist[0]}
    if freeze:
        arr["dWdt"] = np.zeros_like(arr["dWdt"])   # composition held: no energy goes into new particles
    arr["t"] = t
    arr["n_start"] = dict(n0)
    arr["n_end"] = dict(zip(keys, y))
    return arr


def batch_gain(p: Params, hist: dict, tau_E: float, eta_rec: float, include_dWdt: bool = True) -> dict:
    """Cycle gain for a batch history at tau_E (module docstring).  The heating includes dW/dt, the energy taken
    to bring the ions made during the burn to the held temperature.  At tau_E -> inf the gain is capped by fuel
    depletion: p-B11 burns 2 ions with sum n Z^2 = 26 into 3 alphas with 12, so bremsstrahlung per unit fusion power
    falls, but the fusion rate falls faster (n_p n_B drops); the alphas (ash) lower Z_eff rather than raise it."""
    t = hist["t"]
    P_dep = (1 - p.f_esc) * hist["P_ch"]
    P_rad = hist["P_B"] + hist["P_S"]
    dW = hist["dWdt"] if include_dWdt else np.zeros_like(hist["W"])
    P_H = np.maximum(0.0, P_rad + hist["W"] / tau_E + dW - P_dep)
    P_L = P_H + P_dep - P_rad - dW
    eta_L = _eta_L(p)
    P_out = (p.eta_th * (hist["P_n"] + hist["P_B"] + (1 - p.eta_syn) * hist["P_S"]) + p.eta_syn * hist["P_S"]
             + eta_L * (P_L + p.f_esc * hist["P_ch"]))
    E_H = float(np.trapezoid(P_H, t))
    W0, Wb = float(hist["W"][0]), float(hist["W"][-1])
    E_in = (W0 + E_H) / p.eta_h
    E_out = float(np.trapezoid(P_out, t)) + eta_rec * Wb + p.eta_th * (1 - eta_rec) * Wb
    return dict(G=E_out / E_in, E_in=E_in, E_out=E_out, reheat_share=W0 / (W0 + E_H) if W0 + E_H > 0 else 1.0)


def batch_peak_gain(p: Params, eta_rec: float, t_lo: float = 0.1, t_hi: float = 300.0, n: int = 25) -> dict:
    """Largest cycle gain at tau_E -> inf over burn time t_b (log grid, then bounded refine); also the same with
    dW/dt left out (the pre-audit bookkeeping) and the short-burn limit (t_b = t_lo)."""
    out = {}
    for inc in (True, False):
        def g(lt):
            return batch_gain(p, batch_history(p, math.exp(lt), n_steps=300), 1e12, eta_rec, include_dWdt=inc)["G"]
        grid = np.linspace(math.log(t_lo), math.log(t_hi), n)
        vals = [g(x) for x in grid]
        i = int(np.argmax(vals))
        res = minimize_scalar(lambda x: -g(x), bounds=(grid[max(i - 1, 0)], grid[min(i + 1, n - 1)]),
                              method="bounded", options=dict(xatol=1e-3))
        G, t = (-res.fun, math.exp(res.x)) if -res.fun >= vals[i] else (vals[i], math.exp(grid[i]))
        key = "with_dWdt" if inc else "without_dWdt_pre_audit"
        out[key] = dict(G_peak=G, t_b_peak=t, G_short=vals[0], t_b_short=t_lo)
    return out


def batch_required_tau(p: Params, t_b: float, G_target: float, eta_rec: float, *, hist=None, **kw) -> dict:
    hist = hist if hist is not None else batch_history(p, t_b, **kw)
    g_inf = batch_gain(p, hist, 1e12, eta_rec)
    if g_inf["G"] < G_target:
        return dict(tau_E=INF, G_tau_inf=g_inf["G"], reheat_share=g_inf["reheat_share"])
    tau = brentq(lambda lt: batch_gain(p, hist, math.exp(lt), eta_rec)["G"] - G_target, math.log(1e-4),
                 math.log(1e12), xtol=1e-9)
    g = batch_gain(p, hist, math.exp(tau), eta_rec)
    W_avg = float(np.trapezoid(hist["W"], hist["t"]) / hist["t"][-1])
    return dict(tau_E=math.exp(tau), G_tau_inf=g_inf["G"], reheat_share=g["reheat_share"], W_avg=W_avg)


# ---------------------------------------------------------------------------------------------------------------
# p-B11: Ochs & Fisch 2023 four-population framework
# ---------------------------------------------------------------------------------------------------------------
OF_SCENARIOS = {   # name: (eta_alpha, chi, eta_L/eta_B, eta_H), eta_B = 0.64; O&F 2023 Table I and Figs. 5-6
    "Base": (0.0, 0.0, 1.0, 0.8), "APC": (0.8, 0.0, 1.0, 0.8), "FPH": (0.0, 0.8, 1.0, 0.8),
    "DC": (0.0, 0.0, 4 / 3, 0.8), "EH": (0.0, 0.0, 1.0, 0.95), "FPH+APC": (0.8, 0.8, 1.0, 0.8),
    "FPH+DC": (0.0, 0.8, 4 / 3, 0.8), "FPH+EH": (0.0, 0.8, 1.0, 0.95), "FPH+DC+EH": (0.0, 0.8, 4 / 3, 0.95),
    "FPH+APC+DC": (0.8, 0.8, 4 / 3, 0.8), "FPH+APC+EH": (0.8, 0.8, 1.0, 0.95),
    "FPH+APC+DC+EH": (0.8, 0.8, 4 / 3, 0.95),
}
OF_PAPER_TAU = {"Base": 11.8, "APC": 10.5, "FPH": 9.8, "DC": 7.6, "EH": 7.5, "FPH+APC": 7.1, "FPH+DC": 5.8,
                "FPH+EH": 5.9, "FPH+DC+EH": 2.2, "FPH+APC+DC": 4.1, "FPH+APC+EH": 4.3, "FPH+APC+DC+EH": 1.4}


class OchsFisch:
    """O&F 2023 power balance (module docstring), kernels from pb0d_check / pb0d_fast (imported, not copied)."""

    def __init__(self, n_i_cm3: float = 1e14):
        import pb0d_check as pb
        import pb0d_fast as pf
        self.pb, self.pf = pb, pf
        self.fm = _fast_model()
        self.n_i = n_i_cm3
        self._warm = {}
        self.sync = None

    def set_sync(self, beta: float | None, R_w: float = 0.95, a: float = 1.0, internal: bool = False,
                 B_fixed: float | None = None):
        """Synchrotron on (beta held at every state, module docstring) or off (beta None).  B_fixed: use this
        vacuum field instead (for the outer B iteration of optimise_sync_iterated)."""
        self.sync = None if beta is None else dict(beta=beta, R_w=R_w, a=a, internal=internal, B_fixed=B_fixed)
        self._warm = {}

    def optimise_sync_iterated(self, eta_a, chi, plant, beta, R_w, a=1.0, internal=False, B0=None, n_it=12):
        """Audit's route: minimise tau_E at fixed B, set B from the optimum's pressure at beta, repeat until B moves
        < 0.1%.  It converges to a fixed point of (optimise at fixed B, update B), which is not the minimum at fixed
        beta (that is optimise() with B following the state): lower temperatures lower B and P_S, which the
        fixed-B optimiser cannot see.  Kept to reproduce the audit's numbers."""
        B = B0 if B0 is not None else math.sqrt(2.0 * MU0 * 9.07e6 / beta)
        r = dict(tau_E=INF)
        for it in range(n_it):
            self.set_sync(beta, R_w, a, internal, B_fixed=B)
            r = self.optimise(eta_a, chi, plant, grid=True)
            if not math.isfinite(r["tau_E"]):
                break
            n_b = r["f_B"] * self.n_i
            n_p = self.n_i - n_b - r["n_f_frac"] * self.n_i
            n_f = r["n_f_frac"] * self.n_i
            pr = ((n_p + n_f + 5 * n_b) * r["T_e_keV"] + n_p * r["T_p_keV"] + n_b * r["T_b_keV"]
                  + (2.0 / 3.0) * n_f * (r["E_f_keV"] or 0.0)) * 1e3 * E_CH * 1e6
            Bn = math.sqrt(2.0 * MU0 * pr / beta)
            if abs(Bn / B - 1.0) < 1e-3:
                B = Bn
                break
            B = Bn
        r = dict(r)
        r.update(B_T=B, iterations=it + 1)
        self.set_sync(None)
        return r

    def _sync_eV(self, n_e, n_p, n_b, n_f, E_f, T_p, T_b, T_e):
        """(P_S [eV cm^-3 s^-1], B [T]) at the field that holds beta."""
        if self.sync is None:
            return 0.0, None
        if self.sync.get("B_fixed") is not None:
            B = self.sync["B_fixed"]
        else:
            pr = (n_e * T_e + n_p * T_p + n_b * T_b + (2.0 / 3.0) * n_f * E_f) * E_CH * 1e6   # Pa
            B = math.sqrt(2.0 * MU0 * pr / self.sync["beta"])
        Bs = B * math.sqrt(max(0.0, 1.0 - self.sync["beta"])) if self.sync["internal"] else B
        P_S = sync_W_m3(n_e * 1e6, T_e * 1e-3, Bs, self.sync["a"], self.sync["R_w"]) / (E_CH * 1e6)
        return P_S, B

    def balance(self, n_p, n_b, n_f, E_f, T_p, T_b, T_e, eta_a, chi, plant):
        """All terms in eV cm^-3 s^-1 (n cm^-3, energies eV).  plant = None (ignition) or (eta_H, eta_B, eta_L, G)."""
        pb, pf = self.pb, self.pf
        Z_B, M_P, M_B = pb.Z_B, pb.M_P, pb.M_B
        E_F = pb.E_F_EV
        n_e = n_f + n_p + Z_B * n_b
        K_Fp = n_p * n_b * sv_pB11(T_p * 1e-3, T_b * 1e-3)
        K_Ff = n_f * n_b * pf.beam_target_sv(E_f, T_b, self.fm.sigma_scale) if n_f > 0 else 0.0
        P_F = E_F * (K_Ff + K_Fp)
        P_a = P_F + K_Ff * (E_f + 1.5 * T_b) + 1.5 * K_Fp * (T_p + T_b)
        P_Bonly = pb.bremsstrahlung_eV_cm3_s(n_p + n_f, n_b, n_e, T_e, include_x2_erratum=True)
        P_S, B_T = self._sync_eV(n_e, n_p, n_b, n_f, E_f, T_p, T_b, T_e)
        P_B = P_Bonly + P_S          # radiation: bremsstrahlung + synchrotron (converted alike at eta_B)
        if plant is None:
            P_L = P_F - P_B
        else:
            eH, eB, eL, G = plant
            a = eH / G
            P_L = (P_F - (1.0 - a * eB) * P_B) / (1.0 - a * eL)
        P_H = P_L + P_B - P_F
        R = rel_R(T_e * 1e-3)
        logs = pb.coulomb_logs_nrl(n_p, n_b, n_e, T_p, T_b, T_e)
        ap0, ab0, ae0 = pb.alpha_collisional_partition(n_p, n_b, n_e, T_p, T_b, T_e, R, logs)
        a_f = eta_a * chi
        a_p = (1 - eta_a) * ap0 + eta_a * (1 - chi)
        a_b = (1 - eta_a) * ab0
        a_e = (1 - eta_a) * ae0
        K_pb = 2.1e-7 * Z_B ** 2 * math.sqrt(M_P * M_B) * logs["pb"] * n_p * n_b / ((M_P * T_b + M_B * T_p) ** 1.5)
        K_pe = 4.8e-9 * logs["pe"] * n_p * n_e * R / (M_P * T_e ** 1.5)
        K_be = 4.8e-9 * Z_B ** 2 * logs["be"] * n_b * n_e * R / (M_B * T_e ** 1.5)
        if n_f > 0:
            lam_fp = pf._lambda_ion_ion(1, M_P, T_p, 1, M_P, T_p, n_p, T_p, n_b, T_b)
            K_fp = pf.K_fast_ion(n_f, n_p, 1, M_P, T_p, E_f, lam_fp)
            K_fb = pf.K_fast_ion(n_f, n_b, Z_B, M_B, T_b, E_f, logs["pb"])
            K_fe = pf.K_fast_e(n_f, n_e, T_e, E_f, logs["pe"], R)
        else:
            K_fp = K_fb = K_fe = 0.0
        U_f, U_p, U_b = n_f * E_f, 1.5 * n_p * T_p, 1.5 * n_b * T_b
        U_i = U_f + U_p + U_b
        g_f, g_p, g_b = U_f / U_i, U_p / U_i, U_b / U_i
        r_f = -(K_fp + K_fb + K_fe + K_Ff) * E_f + a_f * P_a + chi * P_H - g_f * P_L
        r_p = (K_fp * E_f + K_pb * (T_b - T_p) + K_pe * (T_e - T_p) - 1.5 * K_Fp * T_p + a_p * P_a
               + (1 - chi) * P_H - g_p * P_L)
        r_b = (K_fb * E_f + K_pb * (T_p - T_b) + K_be * (T_e - T_b) - 1.5 * (K_Ff + K_Fp) * T_b + a_b * P_a
               - g_b * P_L)
        r_e = K_fe * E_f + K_pe * (T_p - T_e) + K_be * (T_b - T_e) - P_B + a_e * P_a
        U_K = U_i + 1.5 * n_e * T_e
        return dict(P_F=P_F, P_B=P_B, P_Bonly=P_Bonly, P_S=P_S, B_T=B_T, P_L=P_L, P_H=P_H, P_a=P_a, U_K=U_K,
                    n_e=n_e, K_Ff=K_Ff, r=dict(f=r_f, p=r_p, b=r_b, e=r_e))

    def solve(self, f_b, E_f_keV, T_p_keV, eta_a, chi, plant, guess=None):
        """Unknowns (T_b/T_p, T_e/T_p[, n_f/1e13]) from the b, e[, f] equations; returns (ok, x, balance)."""
        n_i = self.n_i
        n_b = f_b * n_i
        T_p, E_f = T_p_keV * 1e3, E_f_keV * 1e3
        fast = chi > 0
        sc = 1e13

        def unpack(v):
            n_f = v[2] * sc if fast else 0.0
            return max(v[0], 0.05) * T_p, max(v[1], 0.05) * T_p, n_f

        def res(v):
            T_b, T_e, n_f = unpack(v)
            n_p = n_i - n_b - n_f
            if n_p <= 0:
                return np.full(3 if fast else 2, 1e3)
            try:
                b = self.balance(n_p, n_b, n_f, E_f, T_p, T_b, T_e, eta_a, chi, plant)
            except (ValueError, ZeroDivisionError, OverflowError, FloatingPointError):
                return np.full(3 if fast else 2, 1e3)
            r = [b["r"]["b"] / b["P_F"], b["r"]["e"] / b["P_F"]]
            if fast:
                r.append(b["r"]["f"] / b["P_F"])
            return np.array(r)

        key = (eta_a, chi, plant)
        starts = [g for g in (guess, self._warm.get(key)) if g is not None]
        starts += [np.array([1.0, 0.5, 0.1 * n_i / sc]), np.array([0.9, 0.4, 0.3 * n_i / sc]),
                   np.array([1.1, 0.6, 0.02 * n_i / sc])]
        best = None
        with np.errstate(all="ignore"):
            for s in starts:
                s = np.asarray(s, float)[: (3 if fast else 2)]
                sol = root(res, s, method="hybr", tol=1e-12)
                err = float(np.max(np.abs(sol.fun)))
                if best is None or err < best[1]:
                    best = (sol.x, err)
                if err < 1e-9 and (not fast or sol.x[2] >= 0):
                    break
        x, err = best
        T_b, T_e, n_f = unpack(x)
        n_p = n_i - n_b - n_f
        ok = err < 1e-7 and n_f >= 0 and n_p > 0
        b = self.balance(n_p, n_b, n_f, E_f, T_p, T_b, T_e, eta_a, chi, plant) if n_p > 0 else None
        if ok:
            self._warm[key] = x.copy()
        return ok, dict(T_b=T_b, T_e=T_e, n_f=n_f, n_p=n_p, n_b=n_b), b

    def tau(self, f_b, E_f_keV, T_p_keV, eta_a, chi, plant):
        ok, x, b = self.solve(f_b, E_f_keV, T_p_keV, eta_a, chi, plant)
        if not ok or b is None or b["P_L"] <= 0 or b["P_H"] < -1e-9 * b["P_F"]:
            return INF, x, b
        return b["U_K"] / b["P_L"], x, b

    GRID_FB = (0.08, 0.12, 0.16, 0.2, 0.25, 0.3, 0.36, 0.45)
    GRID_TP = (120.0, 160.0, 200.0, 230.0, 260.0, 290.0, 330.0, 400.0, 500.0)

    def optimise(self, eta_a, chi, plant, starts=None, grid: bool = False) -> dict:
        """min tau_E over (f_B, T_p[, E_f]) by Nelder-Mead in (logit f_B, log T_p[, log E_f]), multi-start.
        grid=True: first scan the 8 x 9 (f_B, T_p) grid GRID_FB x GRID_TP (E_f = 650 keV) and start from its best
        point as well; if no grid point has a solution the result is "none found" on that grid."""
        fast = chi > 0
        n_grid = 0
        if grid:
            gbest = (INF, None)
            for fb in self.GRID_FB:
                for Tp in self.GRID_TP:
                    n_grid += 1
                    t, _, _ = self.tau(fb, 650.0, Tp, eta_a, chi, plant)
                    if math.isfinite(t) and t < gbest[0]:
                        gbest = (t, (fb, Tp, 650.0))
            if gbest[1] is None:
                return dict(tau_E=INF, status="none found", search=f"{n_grid}-point (f_B, T_p) grid")
            starts = [gbest[1]] + list(starts or [(0.3, 250.0, 620.0), (0.15, 300.0, 620.0)])

        def unpackz(z):
            f_b = 1 / (1 + math.exp(-z[0]))
            T_p = math.exp(z[1])
            E_f = math.exp(z[2]) if fast else 650.0
            return f_b, E_f, T_p

        def obj(z):
            f_b, E_f, T_p = unpackz(z)
            if not (0.02 < f_b < 0.9 and 60 < T_p < 900 and 150 < E_f < 3000):
                return 1e6
            t, _, _ = self.tau(f_b, E_f, T_p, eta_a, chi, plant)
            return math.log(t) if math.isfinite(t) else 1e6

        if starts is None:
            starts = [(0.3, 250.0, 620.0), (0.15, 300.0, 620.0), (0.5, 180.0, 620.0)]
        best = None
        for fb, Tp, Ef in starts:
            z0 = [math.log(fb / (1 - fb)), math.log(Tp)] + ([math.log(Ef)] if fast else [])
            if obj(z0) >= 1e5:
                continue
            r = minimize(obj, z0, method="Nelder-Mead",
                         options=dict(xatol=1e-3, fatol=1e-5, maxiter=400, initial_simplex=None))
            if best is None or r.fun < best.fun:
                best = r
        if best is None or best.fun >= 1e5:
            return dict(tau_E=INF, status="none found", search="Nelder-Mead from %d starts" % len(starts))
        f_b, E_f, T_p = unpackz(best.x)
        t, x, b = self.tau(f_b, E_f, T_p, eta_a, chi, plant)
        P_F = b["P_F"]
        extra = {}
        if self.sync is not None:
            extra = dict(B_T=b["B_T"], P_S_over_P_F=b["P_S"] / P_F, P_Bonly_over_P_F=b["P_Bonly"] / P_F,
                         sync=dict(self.sync))
        return dict(status="found", **extra, tau_E=t, n_i_tau_cm3s=self.n_i * t, f_B=f_b, E_f_keV=(E_f if fast else None), T_p_keV=T_p,
                    T_b_keV=x["T_b"] * 1e-3, T_e_keV=x["T_e"] * 1e-3, n_f_frac=x["n_f"] / self.n_i,
                    n_p_frac=x["n_p"] / self.n_i, P_F_W_cm3=P_F * E_CH, P_B_W_cm3=b["P_B"] * E_CH,
                    P_H_W_cm3=b["P_H"] * E_CH, P_L_W_cm3=b["P_L"] * E_CH, Q_plasma=P_F / b["P_H"] if b["P_H"] > 0 else INF,
                    fast_fusion_share=pb_fast_share(b), p_residual=b["r"]["p"] / P_F)


def pb_fast_share(b) -> float:
    return b["K_Ff"] * 8.7e6 / b["P_F"] if b["P_F"] > 0 else 0.0


def of_plant(scenario: str, Q_eng: float = 0.0):
    eta_a, chi, ratio, eta_H = OF_SCENARIOS[scenario]
    return eta_a, chi, (eta_H, 0.64, 0.64 * ratio, 1.0 + Q_eng)


# ---------------------------------------------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------------------------------------------
PLANTS = {"A": (0.4, 0.7, 0.0), "B": (0.4, 0.7, 0.6), "C": (0.6, 0.8, 0.8)}   # (eta_th, eta_h, eta_dc)
TARGETS = {"ignition": "ignition", "gain1": ("gain", 1.0), "fnet0.2": ("fnet", 0.2)}


def _set_low_priority():
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
    if sys.platform == "win32":
        try:
            h = ctypes.windll.kernel32.GetCurrentProcess()
            ctypes.windll.kernel32.SetPriorityClass(h, 0x40)   # IDLE_PRIORITY_CLASS
        except Exception:  # pragma: no cover
            pass


def _clean(x):
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return None if not math.isfinite(v) else float(f"{v:.5g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


def _row(r: dict) -> dict:
    keys = ("tau_E", "n_e_tau", "n_i_tau", "n_i_T_tau", "T_i", "T_e", "n_e", "P_fus", "P_B", "P_S", "P_n",
            "neutron_share", "f_ch_ion", "Zeff", "x_He3", "status", "search")
    return {k: r.get(k) for k in keys if k in r}


def fuel_cases() -> dict:
    return {
        "DHe3_50_50": Params(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0),
        "DHe3_best": Params(fuel="DHe3", tritium="a", k_T=1.0),
        "catDD_a": Params(fuel="catDD", tritium="a", k_T=1.0),
        "catDD_b": Params(fuel="catDD", tritium="b"),
        "catDD_c": Params(fuel="catDD", tritium="c"),
    }


def steady_specs(quick: bool = False) -> list:
    """The rows of the steady table in order: (fuel, B, beta, R_w, eta_syn, target, plant)."""
    specs = []
    Bs = (5.0, 10.0, 16.0) if not quick else (10.0,)
    betas = (0.1, 0.4) if not quick else (0.4,)
    Rws = (0.6, 0.95) if not quick else (0.95,)
    esyns = (0.0, 0.6) if not quick else (0.0,)
    for name in fuel_cases():
        for B in Bs:
            for beta in betas:
                for Rw in Rws:
                    for es in esyns:
                        for tname in TARGETS:
                            for pname in PLANTS:
                                if tname == "ignition" and (pname != "A" or es > 0):
                                    continue   # ignition does not depend on plant efficiencies or eta_syn
                                specs.append((name, B, beta, Rw, es, tname, pname))
    return specs


def steady_row(spec: tuple) -> dict:
    """One row of the steady table (T_i optimised, T_e self-consistent; D-He3 'best' also optimises the mix)."""
    name, B, beta, Rw, es, tname, pname = spec
    base = fuel_cases()[name]
    target = TARGETS[tname]
    eth, eh, edc = PLANTS[pname]
    T_rng = {"DHe3": (25.0, 190.0), "catDD": (15.0, 100.0)}
    p = replace(base, B=B, beta=beta, R_w=Rw, eta_syn=es, eta_th=eth, eta_h=eh, eta_dc=edc, Te_mode="self")
    lo, hi = T_rng[p.fuel]
    if name == "DHe3_best":
        r = _best_mix(p, target, lo, hi)
    else:
        r = optimise_Ti(p, target, lo, hi, n_grid=12)
        r["x_He3"] = p.x_He3 if p.fuel == "DHe3" else None
    return dict(fuel=name, B=B, beta=beta, R_w=Rw, eta_syn=es, target=tname,
                plant=(pname if tname != "ignition" else None), **_row(r))


def run_steady_d_fuels(quick: bool = False) -> list:
    """Run (a)+(b): D fuels over B, beta, R_w, eta_syn; targets x plant sets; T_i optimised, T_e self-consistent."""
    return [steady_row(s) for s in steady_specs(quick)]


def _best_mix(p: Params, target, lo, hi) -> dict:
    """D-He3 mix minimising the required tau_E (bounded Brent on log x_He3 in [0.1, 4])."""
    cache = {}

    def f(lx):
        if lx not in cache:
            cache[lx] = optimise_Ti(replace(p, x_He3=math.exp(lx)), target, lo, hi, n_grid=10)
        return cache[lx]["tau_E"]
    grid = np.log([0.15, 0.3, 0.6, 1.0, 2.0])
    vals = [f(g) for g in grid]
    i = int(np.argmin(vals))
    if not math.isfinite(vals[i]):
        r = dict(cache[grid[i]]); r["x_He3"] = None
        return r
    res = minimize_scalar(f, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]), method="bounded",
                          options=dict(xatol=0.03))
    lx = res.x if f(res.x) <= vals[i] else grid[i]
    r = dict(cache[lx]); r["x_He3"] = math.exp(lx)
    return r


def run_pB11() -> dict:
    """O&F scenarios at their parameters, plus Base and FPH+APC physics with the task's plant sets."""
    of = OchsFisch()
    paper = {}
    for sc in OF_SCENARIOS:
        eta_a, chi, plant = of_plant(sc)
        r = of.optimise(eta_a, chi, plant)
        r["paper_tau_E"] = OF_PAPER_TAU[sc]
        paper[sc] = r
    plants = {}
    for phys, (eta_a, chi) in {"Base": (0.0, 0.0), "FPH+APC": (0.8, 0.8)}.items():
        plants[phys] = {"ignition": of.optimise(eta_a, chi, None)}
        for pname, (eth, eh, edc) in PLANTS.items():
            for tname, G in (("gain1", 1.0), ("fnet0.2", 1.25)):
                eL = edc + (1 - edc) * eth
                plants[phys][f"{tname}_{pname}"] = of.optimise(eta_a, chi, (eh, eth, eL, G))
    return dict(ochs_fisch_2023_scenarios=paper, task_plants=plants)


def pB11_generic_point(pB_point: dict, **kw) -> Params:
    """Generic single-T_i p-B11 plasma at an O&F optimum: T_i = T_p, T_e and f_B from that point, n_i = 1e20 m^-3."""
    f_B = pB_point["f_B"]
    return Params(fuel="pB11", T_i=pB_point["T_p_keV"], T_e=pB_point["T_e_keV"], density_mode="ni", n_fixed=1e20,
                  x_B=f_B / (1 - f_B), R_w=1.0, **kw)


def run_pulsed(pB_point: dict) -> dict:
    """Run (c): pulsed p-B11 (single-T_i generic model at the O&F base breakeven point) and pulsed D-He3 (50:50 at
    the steady self-consistent gain-1 optimum, B 10 T, beta 0.4, R_w 0.95), all three plant sets."""
    out = {}
    t_bs = (0.1, 0.3, 1.0, 3.0, 10.0, 20.0, 30.0, 60.0)
    pB = pB11_generic_point(pB_point)
    ref = optimise_Ti(Params(fuel="DHe3", x_He3=1.0, B=10.0, beta=0.4, R_w=0.95, tritium="a", k_T=INF,
                             Te_mode="self"), ("gain", 1.0), 25.0, 190.0, n_grid=12)
    dhe3 = Params(fuel="DHe3", x_He3=1.0, T_i=ref["T_i"], T_e=ref["T_e"], B=10.0, beta=0.4, R_w=0.95, tritium="a",
                  k_T=INF)
    for name, p0 in (("pB11_OF_base_point", pB), ("DHe3_50_50_B10_beta0.4_Rw0.95", dhe3)):
        res = {"T_i": p0.T_i, "T_e": p0.T_e, "fuel": p0.fuel}
        hists = {tb: batch_history(p0, tb) for tb in t_bs}
        res["burnup_at_30s"] = {k: v for k, v in hists[30.0]["n_end"].items()}
        h30 = hists[30.0]
        n_ion = lambda d: sum(v for k, v in d.items() if k in SPECIES)   # noqa: E731
        res["ion_count_rise_30s"] = n_ion(h30["n_end"]) / n_ion(h30["n_start"]) - 1.0
        res["G_tau_inf_peak_eta_rec0.8"] = {}
        for pname, (eth, eh, edc) in PLANTS.items():
            p = replace(p0, eta_th=eth, eta_h=eh, eta_dc=edc)
            res["G_tau_inf_peak_eta_rec0.8"][pname] = batch_peak_gain(p, 0.8)
        for pname, (eth, eh, edc) in PLANTS.items():
            p = replace(p0, eta_th=eth, eta_h=eh, eta_dc=edc)
            for tname, G in (("gain1", 1.0), ("fnet0.2", 1.25)):
                res[f"steady_{tname}_{pname}"] = required_tau(p, ("gain", G))["tau_E"]
                for eta_rec in (0.5, 0.8):
                    rows = []
                    for tb in t_bs:
                        r = batch_required_tau(p, tb, G, eta_rec, hist=hists[tb])
                        rows.append(dict(t_b=tb, tau_E=r["tau_E"], G_tau_inf=r["G_tau_inf"],
                                         reheat_share=r.get("reheat_share")))
                    res[f"{tname}_{pname}_eta_rec{eta_rec}"] = rows
        out[name] = res
    return out


HEADLINE_COLUMNS = {"clean": {}, "ash 5 tau_E": dict(k_ash=5.0), "ash 5 tau_E + 0.5% O": dict(k_ash=5.0, f_imp=0.005),
                    "ash 10 tau_E + 0.5% O": dict(k_ash=10.0, f_imp=0.005)}
HEADLINE_FUELS = {"DHe3_50_50": (Params(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0), (25.0, 190.0)),
                  "catDD_b_stored": (Params(fuel="catDD", tritium="b"), (15.0, 100.0)),
                  "catDD_a_burned": (Params(fuel="catDD", tritium="a", k_T=1.0), (15.0, 100.0))}


def run_headlines() -> dict:
    """Realistic headline beside the clean one: B 10 T, beta 0.4, R_w 0.95, a 1 m, T_e self-consistent, plant A
    (thermal set: eta_th 0.4, eta_h 0.7, eta_dc 0).  Targets ignition, gain 1, gain 3.33 (30% recirculation).
    Columns: clean; ash (alpha + protons) retained 5 tau_E; that + oxygen 0.5% of n_e; ash 10 tau_E + oxygen.
    Clean gain 3.33 also for plant C (best set).  Ash and oxygen use Z_imp = 8."""
    return headlines_assemble({u: headline_unit(*u) for u in headline_units()})


HEADLINE_TARGETS = {"ignition": "ignition", "gain1": ("gain", 1.0), "gain3.33": ("gain", 3.33)}


def headline_units() -> list:
    """(fuel, column, target) in output order; the plant-C row is (fuel, "clean", "gain3.33_plantC")."""
    units = []
    for fname in HEADLINE_FUELS:
        units += [(fname, cname, tname) for cname in HEADLINE_COLUMNS for tname in HEADLINE_TARGETS]
        units.append((fname, "clean", "gain3.33_plantC"))
    return units


def headline_unit(fname: str, cname: str, tname: str) -> dict:
    base, rng = HEADLINE_FUELS[fname]
    if tname == "gain3.33_plantC":
        eth, eh, edc = PLANTS["C"]
        p = replace(base, B=10.0, beta=0.4, R_w=0.95, Te_mode="self", eta_th=eth, eta_h=eh, eta_dc=edc)
        return _row(optimise_Ti(p, ("gain", 3.33), *rng, n_grid=12))
    p = replace(base, B=10.0, beta=0.4, R_w=0.95, Te_mode="self", eta_th=0.4, eta_h=0.7, eta_dc=0.0,
                **HEADLINE_COLUMNS[cname])
    return _row(optimise_Ti(p, HEADLINE_TARGETS[tname], *rng, n_grid=12))


def headlines_assemble(parts: dict) -> dict:
    out = {}
    for fname, cname, tname in headline_units():
        out.setdefault(fname, {}).setdefault(cname, {})[tname] = parts[(fname, cname, tname)]
    return out


def nevins_params(fuel: str, *, impurities: bool = False, k_ash: float = 0.0) -> Params:
    """Nevins 1998 (J. Fusion Energy 17, 25) assumptions: T_e = T_i, no synchrotron, f_if = 0, helium ash only
    (tau*_He / tau_E = k_ash; protons leave at once), D-He3 at n_He3/n_D = 1/2 without D-D side reactions, catalysed
    D-D with all T and He3 burned.  His impurity mix (1% C + 0.02% Fe of n_e) as one species matching both sum n Z
    and sum n Z^2: Z 7.6, 0.858% of n_e."""
    base = dict(Te_mode="input", density_mode="ne", n_fixed=1e20, R_w=1.0, f_if=0.0, k_ash=k_ash,
                ash_protons=False, **(dict(Z_imp=7.6, f_imp=0.00858) if impurities else {}))
    if fuel == "DHe3":
        return Params(fuel="DHe3", x_He3=0.5, include_DD=False, **base)
    if fuel == "catDD":
        return Params(fuel="catDD", tritium="a", k_T=INF, **base)
    raise ValueError(fuel)


def nevins_min_triple(p: Params, T_lo: float, T_hi: float, n: int = 36) -> dict:
    """min over T (= T_i = T_e) of n_e T tau_E at ignition (keV s m^-3); grid then bounded refine."""
    def v(T):
        r = required_tau(replace(p, T_i=T, T_e=T), "ignition")
        return r["n_e"] * T * r["tau_E"] if math.isfinite(r["tau_E"]) and r["tau_E"] > 0 else INF
    grid = np.linspace(T_lo, T_hi, n)
    vals = [v(T) for T in grid]
    i = int(np.argmin(vals))
    if not math.isfinite(vals[i]):
        return dict(n_e_T_tau=INF, T_keV=None, status="none found")
    res = minimize_scalar(v, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, n - 1)]), method="bounded",
                          options=dict(xatol=1e-3))
    T, val = (res.x, res.fun) if res.fun <= vals[i] else (grid[i], vals[i])
    return dict(n_e_T_tau=float(val), T_keV=float(T), status="found")


def nevins_ignition_limit(fuel: str, impurities: bool = True, T_lo: float = 30.0, T_hi: float = 130.0) -> float:
    """Largest tau*_He / tau_E at which ignition exists at some T (bisection, 51-point T scan per step)."""
    def ignites(k):
        p = nevins_params(fuel, impurities=impurities, k_ash=k)
        return any(math.isfinite(r["tau_E"]) and r["tau_E"] > 0 for r in
                   (required_tau(replace(p, T_i=T, T_e=T), "ignition") for T in np.linspace(T_lo, T_hi, 51)))
    lo, hi = 0.0, 12.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ignites(mid) else (lo, mid)
    return lo


NEVINS_1998 = {"DHe3_clean": (6.7e22, 68.0), "catDD_clean": (1.1e23, 54.0), "DHe3_imp_ash5": (2.4e23, 85.0),
               "catDD_imp_ignition_limit": 2.2}


def run_nevins() -> dict:
    """Reproduction of Nevins 1998 (notes/Nevins_1998_..., lines 105-111 and 368-411)."""
    out = {"DHe3_clean": nevins_min_triple(nevins_params("DHe3"), 40.0, 180.0),
           "catDD_clean": nevins_min_triple(nevins_params("catDD"), 25.0, 110.0),
           "DHe3_imp_ash5": nevins_min_triple(nevins_params("DHe3", impurities=True, k_ash=5.0), 40.0, 180.0),
           "catDD_imp_ignition_limit": nevins_ignition_limit("catDD")}
    out["nevins"] = {k: list(v) if isinstance(v, tuple) else v for k, v in NEVINS_1998.items()}
    return out


def run_sensitivity() -> dict:
    """Modelling choices at a reference point: B 10 T, beta 0.4, R_w 0.95, eta_syn 0, plant A; T_i optimised."""
    return sensitivity_assemble({u: sensitivity_unit(*u) for u in sensitivity_units()})


def _sens_refs() -> dict:
    return {"DHe3_50_50": Params(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0),
            "catDD_b": Params(fuel="catDD", tritium="b"), "catDD_a": Params(fuel="catDD", tritium="a", k_T=1.0)}


def sensitivity_units() -> list:
    """(fuel, variant) in output order."""
    return [(f, v) for f in _sens_refs() for v in SENS_VARIANTS if not (f == "catDD_b" and v.startswith("k_T"))]


def sensitivity_unit(fname: str, vname: str) -> dict:
    base = _sens_refs()[fname]
    T_rng = (25.0, 190.0) if base.fuel == "DHe3" else (15.0, 100.0)
    p = replace(base, B=10.0, beta=0.4, R_w=0.95, Te_mode="self", eta_th=0.4, eta_h=0.7, eta_dc=0.0)
    p = replace(p, **SENS_VARIANTS[vname])
    return {tname: _row(optimise_Ti(p, TARGETS[tname], *T_rng, n_grid=12)) for tname in ("ignition", "gain1")}


def sensitivity_assemble(parts: dict) -> dict:
    out = {}
    for fname, vname in sensitivity_units():
        out.setdefault(fname, {})[vname] = parts[(fname, vname)]
    for fname in out:
        # escape compared with plant B's own row (the pre-audit output compared it with the plant-A baseline)
        ref = out[fname]["plant B (eta_dc 0.6), reference for f_esc"]
        esc = out[fname]["f_esc = 0.2 to direct conversion (plant B)"]
        out[fname]["f_esc 0.2 vs plant B: tau_E ratio - 1"] = {
            t: (esc[t]["tau_E"] / ref[t]["tau_E"] - 1.0 if ref[t]["tau_E"] and esc[t]["tau_E"]
                and math.isfinite(ref[t]["tau_E"]) and math.isfinite(esc[t]["tau_E"]) else None)
            for t in ("ignition", "gain1")}
    return out


SENS_VARIANTS = {
    "baseline (Te self, proportional losses)": {},
    "T_e = T_i": dict(Te_mode="equal"),
    "losses from ions only (O&F convention)": dict(loss_partition="ions_only"),
    "heating to electrons": dict(h_e=1.0),
    "k_T = inf (all T burns)": dict(k_T=INF),
    "k_T = 3": dict(k_T=3.0),
    "ash k_ash = 3": dict(k_ash=3.0),
    "fast-product pressure in beta": dict(fast_pressure=True),
    "f_if = 0": dict(f_if=0.0),
    "non-relativistic brems, no e-e": dict(brems_model="nonrel"),
    "a = 2 m (synchrotron)": dict(a=2.0),
    "oxygen 0.5% of n_e": dict(f_imp=0.005),
    "plant B (eta_dc 0.6), reference for f_esc": dict(eta_dc=0.6),
    "f_esc = 0.2 to direct conversion (plant B)": dict(f_esc=0.2, eta_dc=0.6),
}


def run_pB11_consistency(pB_point: dict) -> dict:
    """Generic single-T model at the O&F base breakeven point with O&F's plant numbers (no synchrotron).  The
    pre-audit synchrotron rows here froze T_e at 141 keV and found no breakeven; they are replaced by run_pB11_sync,
    which re-solves the electron balance with P_S in it."""
    p = pB11_generic_point(pB_point, eta_th=0.64, eta_h=0.8, eta_dc=0.0)
    r0 = required_tau(p, ("gain", 1.0))
    st = state(p)
    return {"generic_tau_gain1_at_OF_base_point": r0["tau_E"], "OF_tau": pB_point["tau_E"],
            "pressure_Pa": st["pressure_Pa"]}


def run_pB11_sync(of: "OchsFisch | None" = None) -> dict:
    """p-B11 Base physics (no fast-proton heating, no alpha channelling), O&F plant (eta_H 0.8, eta_B = eta_L 0.64),
    gain 1 (Q_eng = 0), n_i = 1e20 m^-3, a = 1 m, with synchrotron in the electron balance (module docstring).
    Rows: beta 1 and 0.4, R_w 0.99 and 0.95, vacuum or internal field.  'beta_held': B follows the state so beta is
    exact at every trial point (the minimum at fixed beta, headline); 'B_iterated': the audit's outer iteration
    (optimise at fixed B, reset B), which lands on a higher fixed point."""
    of = of or OchsFisch()
    eta_a, chi, plant = of_plant("Base")
    out = {"no_sync": of.optimise(eta_a, chi, plant, grid=True)}
    for beta in (1.0, 0.4):
        for Rw in (0.99, 0.95):
            for internal in (False, True):
                if internal and beta >= 1.0:
                    continue    # internal field B sqrt(1 - beta) = 0 at beta 1: no synchrotron
                key = f"beta{beta}_Rw{Rw}_{'internal' if internal else 'vacuum'}_field"
                of.set_sync(beta, Rw, 1.0, internal)
                held = of.optimise(eta_a, chi, plant, grid=True)
                of.set_sync(None)
                it = of.optimise_sync_iterated(eta_a, chi, plant, beta, Rw, 1.0, internal)
                out[key] = dict(beta_held=held, B_iterated=dict(tau_E=it["tau_E"], T_e_keV=it.get("T_e_keV"),
                                                                B_T=it.get("B_T"), status=it.get("status"),
                                                                search=it.get("search")))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Run control: Run Console phases, checkpoint of every finished unit, pause (module docstring, RUNNING)
# ---------------------------------------------------------------------------------------------------------------
SECTIONS = ("checks", "pB11", "pB11_sync", "pulsed", "sensitivity", "headlines", "steady")
# section -> (console phase, prior seconds per unit; from the full run of 2026-12-08, 2911 s, one process, idle)
PHASES = {"checks": ("Checks (Wurzel-Hsu, Kesner, Nevins)", 2.1), "pB11": ("p-B11, Ochs & Fisch scenarios", 32.4),
          "pB11_sync": ("p-B11 synchrotron", 20.2), "pulsed": ("Pulsed", 7.6), "sensitivity": ("Sensitivity", 4.6),
          "headlines": ("Headlines", 19.5), "steady": ("Steady table", 1.0)}
STEADY_BEST_MIX_WEIGHT = 8.0     # a D-He3 'best mix' row optimises the mix too: ~10 s against ~1.2 s for a row
LAP = {"checks": "checks", "pB11": "pB11", "pB11_sync": "pB11 synchrotron", "pulsed": "pulsed",
       "sensitivity": "sensitivity", "headlines": "headlines", "steady": "steady"}


class _Paused(Exception):
    pass


def _enc(x):
    """Exact JSON form of a result for the checkpoint: numpy scalars and arrays, tuples and dicts with non-string
    keys are tagged so that _dec gives back the same types and the same bits (floats go through repr)."""
    if isinstance(x, dict):
        if all(type(k) is str and not k.startswith("__") for k in x):
            return {k: _enc(v) for k, v in x.items()}
        return {"__items__": [[_enc(k), _enc(v)] for k, v in x.items()]}
    if isinstance(x, tuple):
        return {"__tuple__": [_enc(v) for v in x]}
    if isinstance(x, list):
        return [_enc(v) for v in x]
    if isinstance(x, np.ndarray):
        return {"__ndarray__": x.dtype.str, "shape": list(x.shape), "v": x.ravel().tolist()}
    if isinstance(x, np.generic):
        return {"__np__": x.dtype.str, "v": x.item()}
    if x is None or type(x) in (bool, int, float, str):
        return x
    raise TypeError(f"cannot checkpoint a {type(x).__name__}")


def _dec(x):
    if isinstance(x, list):
        return [_dec(v) for v in x]
    if isinstance(x, dict):
        if len(x) == 1 and "__items__" in x:
            return {_dec(k): _dec(v) for k, v in x["__items__"]}
        if len(x) == 1 and "__tuple__" in x:
            return tuple(_dec(v) for v in x["__tuple__"])
        if len(x) == 2 and "__np__" in x:
            return np.dtype(x["__np__"]).type(x["v"])
        if len(x) == 3 and "__ndarray__" in x:
            return np.array(x["v"], dtype=np.dtype(x["__ndarray__"])).reshape(x["shape"])
        return {k: _dec(v) for k, v in x.items()}
    return x


def _sha1(path: Path) -> str:
    import hashlib
    return hashlib.sha1(Path(path).read_bytes()).hexdigest()


def _parse_slice(s: str | None, n: int) -> tuple[int, int] | None:
    if s is None:
        return None
    a, _, b = s.partition(":")
    lo, hi = int(a or 0), int(b or n)
    if not (0 <= lo < hi <= n):
        raise SystemExit(f"--steady-slice {s}: needs 0 <= A < B <= {n}")
    return lo, hi


def _units(sections: list, quick: bool, rows: tuple[int, int] | None, ctx: dict) -> dict:
    """section -> list of (key, label, prior weight, fn); fn() computes the unit's raw result."""
    def pB11_unit():
        r = run_pB11()
        r["generic_model_consistency"] = run_pB11_consistency(r["ochs_fisch_2023_scenarios"]["Base"])
        return r

    def checks_unit():
        out = {"wurzel_hsu": {f: min_ignition_triple_product(f) for f in ("DT", "DHe3", "catDD")},
               "kesner_2004": kesner_point(), "kesner_2004_profile": kesner_profile_point(),
               "energy_per_DD_MeV": {o: energy_per_DD_MeV(o) for o in ("a", "b", "c")},
               "nevins_1998": run_nevins()}
        wh = out["wurzel_hsu"]
        wh["ratio_DHe3_DT"] = wh["DHe3"]["n_i_T_tau"] / wh["DT"]["n_i_T_tau"]
        wh["ratio_catDD_DT"] = wh["catDD"]["n_i_T_tau"] / wh["DT"]["n_i_T_tau"]
        return out

    units = {}
    for sec in sections:
        w = PHASES[sec][1]
        if sec == "checks":
            units[sec] = [("checks", "checks", w, checks_unit)]
        elif sec == "pB11":
            units[sec] = [("pB11", "O&F scenarios and task plants", w, pB11_unit)]
        elif sec == "pB11_sync":
            units[sec] = [("pB11_sync", "synchrotron in the electron balance", w,
                           lambda: {"generic_model_consistency": run_pB11_consistency(ctx["base_pt"]()),
                                    "synchrotron_self_consistent_Te": run_pB11_sync()})]
        elif sec == "pulsed":
            units[sec] = [("pulsed", "pulsed p-B11 and D-He3", w, lambda: run_pulsed(ctx["base_pt"]()))]
        elif sec == "sensitivity":
            units[sec] = [(f"sensitivity:{f}:{v}", f"{f}, {v}", w, (lambda f=f, v=v: sensitivity_unit(f, v)))
                          for f, v in sensitivity_units()]
        elif sec == "headlines":
            units[sec] = [(f"headlines:{f}:{c}:{t}", f"{f}, {c}, {t}", w, (lambda u=(f, c, t): headline_unit(*u)))
                          for f, c, t in headline_units()]
        elif sec == "steady":
            specs = steady_specs(quick)
            lo, hi = rows if rows is not None else (0, len(specs))
            units[sec] = [(f"steady:{i}",
                           f"row {i + 1}/{len(specs)}: {s[0]}, B {s[1]:g} T, beta {s[2]:g}, R_w {s[3]:g}, "
                           f"eta_syn {s[4]:g}, {s[5]}" + (f", plant {s[6]}" if s[5] != "ignition" else ""),
                           w * (STEADY_BEST_MIX_WEIGHT if s[0] == "DHe3_best" else 1.0),
                           (lambda s=s: steady_row(s)))
                          for i, s in enumerate(specs) if lo <= i < hi]
    return units


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=str(OUT_JSON))
    ap.add_argument("--only", default=None,
                    help="comma list of sections to recompute (checks,pB11,pB11_sync,pulsed,sensitivity,headlines,"
                         "steady); the others are kept from the existing --out file")
    ap.add_argument("--steady-slice", default=None, metavar="A:B",
                    help="with --only ...,steady: recompute rows A..B-1 of the steady table, keep the rest from --out")
    ap.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    argv = list(sys.argv[1:] if argv is None else argv)
    args = ap.parse_args(argv)
    _set_low_priority()
    if str(ROOT / "src") not in sys.path:
        sys.path.insert(0, str(ROOT / "src"))
    from opentrap.runctl import (CheckpointMismatch, JsonlCheckpoint, PauseRequest, Phase, RunReporter,
                                 set_priority, strip_fresh_flag)
    t0 = time.time()
    out_path = Path(args.out).resolve()
    res = {"metadata": {
        "status": "PRELIMINARY",
        "script": "scripts/zero_d_advanced_fuels.py",
        "notes": ("Uniform 0-D; T_i optimised per row; T_e self-consistent (electron balance, losses proportional "
                  "to energy content, heating to ions); D-He3 includes D-D side reactions with tritium option (a), "
                  "k_T = 1; ash removed at once (k_ash = 0); no impurities; f_if = 0.07; synchrotron Trubnikov "
                  "(a = 1 m); plant sets (eta_th, eta_h, eta_dc); gain1 = P_out/P_in = 1; fnet0.2 = P_out/P_in = 1.25. "
                  "Bosch-Hale fits are used beyond 100 keV (D-D) / 190 keV (D-He3) only if the optimiser goes there "
                  "(flagged by bh_valid). Audit fixes 2026-12-08: (1) p-B11 synchrotron now in the O&F electron "
                  "balance with T_e re-solved and beta held (pB11.synchrotron_self_consistent_Te); the old frozen-T_e "
                  "(141 keV) 'no breakeven' rows are withdrawn; (2) batch heating includes dW/dt (energy for new ions), "
                  "and the batch gain cap comes from fuel depletion (p + B, sum n Z^2 = 26, burn to 3 alphas, 12; "
                  "fusion falls faster than bremsstrahlung), not from ash; (3) headlines_B10_beta0.4_Rw0.95: ash and "
                  "oxygen beside the clean values; (4) f_esc compared with plant B's own row; (5) optimiser brackets "
                  "existence edges in T_e and T_i; 'none found' = no solution on the stated search, not a proof. "
                  "checks.nevins_1998: Nevins 1998 reproduction (helium ash only, Z 7.6 impurity at 0.858% n_e)."),
        "parameters": {"plants": PLANTS, "targets": {k: str(v) for k, v in TARGETS.items()},
                       "defaults": asdict(Params())},
    }}
    only = None if args.only is None else set(args.only.split(","))
    old = {}
    if only is not None:
        old = json.loads(Path(args.out).read_text())
        res["metadata"]["partial_rerun"] = dict(sections=sorted(only),
                                                previous_run_time_s=old.get("metadata", {}).get("run_time_s"))

    def want(sec):
        return only is None or sec in only

    rows = None
    if args.steady_slice is not None:
        if only is None or "steady" not in only:
            raise SystemExit("--steady-slice needs --only with 'steady' in it (the other rows come from --out)")
        n_specs = len(steady_specs(args.quick))
        if len(old.get("steady_D_fuels") or []) != n_specs:
            raise SystemExit(f"--steady-slice: {args.out} has {len(old.get('steady_D_fuels') or [])} steady rows, "
                             f"this run has {n_specs}")
        rows = _parse_slice(args.steady_slice, n_specs)
        res["metadata"]["partial_rerun"]["steady_rows"] = list(rows)

    runs = {"checks": want("checks"), "pB11": want("pB11"), "pB11_sync": want("pB11_sync") or want("pB11"),
            "pulsed": want("pulsed"), "sensitivity": want("sensitivity"), "headlines": want("headlines"),
            "steady": want("steady")}
    sections = [s for s in SECTIONS if runs[s]]
    ckpt = None

    def value(key):
        return _dec(ckpt.get(key)["v"])

    def base_pt():
        pB = value("pB11") if runs["pB11"] else old["pB11"]
        return pB["ochs_fisch_2023_scenarios"]["Base"]

    units = _units(sections, args.quick, rows, {"base_pt": base_pt})

    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "zero_d_advanced_fuels", "quick": bool(args.quick),
              "only": None if only is None else sorted(only), "steady_rows": None if rows is None else list(rows),
              "code": {f: _sha1(_HERE / f) for f in ("zero_d_advanced_fuels.py", "pb0d_fast.py", "pb0d_check.py")},
              "previous_out": _sha1(out_path) if only is not None else None}
    try:
        ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    except CheckpointMismatch as exc:
        print(f"{exc}\nThe checkpoint is from other settings, other code or another --out file; re-run with --fresh "
              "to start over.", flush=True)
        return 2
    pause = PauseRequest(out_path.with_suffix(".pause"))
    what = "" if only is None else " (" + ",".join(sections) + (f", rows {rows[0]}:{rows[1]}" if rows else "") + ")"
    reporter = RunReporter(
        title="0-D power balance, advanced fuels" + (" (quick)" if args.quick else "") + what,
        kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"zero_d_advanced_fuels:{out_path}|{header['only']}|{header['steady_rows']}|quick={args.quick}",
        workers=1, workers_max=1, fresh=args.fresh)   # one process: the console shows 'single process'
    reporter.plan([Phase(PHASES[s][0], keys=[u[0] for u in units[s]], weights=[u[2] for u in units[s]],
                         weights_quality="prior") for s in sections])
    n_have = 0
    for s in sections:
        for key, *_ in units[s]:
            if key in ckpt:
                n_have += 1
                reporter.unit_done(PHASES[s][0], key, seconds=ckpt.get(key)["s"], already=True, flush=False)
    reporter.flush()
    n_all = sum(len(u) for u in units.values())
    print(f"0-D advanced fuels: {n_all} units in {len(sections)} phases ({', '.join(sections)}), {n_have} from "
          f"{ckpt_path.name}; one process, idle priority", flush=True)
    prio = ["idle"]

    def stop_requested() -> bool:
        ctrl = reporter.control()
        if ctrl.priority and ctrl.priority != prio[0]:
            set_priority(ctrl.priority)
            prio[0] = ctrl.priority
        return pause.requested() or ctrl.pause

    try:
        for s in sections:
            phase = PHASES[s][0]
            ran = False
            for key, label, _, fn in units[s]:
                if key in ckpt:
                    continue
                if stop_requested():
                    raise _Paused(f"Paused before {phase}: {label}")
                reporter.unit_started(phase, key)
                reporter.set_activity(f"{phase}: {label}")
                tu = time.perf_counter()
                v = fn()
                dt = time.perf_counter() - tu
                ckpt.append(key, {"v": _enc(v), "s": dt})
                reporter.unit_done(phase, key, seconds=dt)
                ran = True
            if ran:
                print(f"{LAP[s]} done", round(time.time() - t0, 1), "s", flush=True)
    except _Paused as stop:
        reporter.close(state="paused", message=str(stop))
        print(f"PAUSED: {stop}. Finished units are in {ckpt_path.name}; re-run the same command to continue.",
              flush=True)
        return 3
    except BaseException as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise

    try:
        reporter.set_activity("Assembling results")
        res["checks"] = value("checks") if runs["checks"] else old["checks"]
        res["pB11"] = value("pB11") if runs["pB11"] else old["pB11"]
        if runs["pB11_sync"]:
            res["pB11"].update(value("pB11_sync"))
        res["pulsed"] = value("pulsed") if runs["pulsed"] else old["pulsed"]
        res["sensitivity"] = (sensitivity_assemble({(f, v): value(f"sensitivity:{f}:{v}")
                                                    for f, v in sensitivity_units()})
                              if runs["sensitivity"] else old["sensitivity"])
        res["headlines_B10_beta0.4_Rw0.95"] = (headlines_assemble({u: value("headlines:{}:{}:{}".format(*u))
                                                                   for u in headline_units()})
                                               if runs["headlines"] else old.get("headlines_B10_beta0.4_Rw0.95"))
        if runs["steady"]:
            new = {int(k.split(":")[1]): value(k) for k, *_ in units["steady"]}
            res["steady_D_fuels"] = [new.get(i, r) for i, r in
                                     enumerate(old["steady_D_fuels"] if rows else [None] * len(new))]
        else:
            res["steady_D_fuels"] = old["steady_D_fuels"]
        res["metadata"]["run_time_s"] = round(sum(ckpt.get(u[0])["s"] for s in sections for u in units[s]), 1)
        Path(args.out).write_text(json.dumps(_clean(res), indent=1))
        ckpt_path.unlink(missing_ok=True)
    except BaseException as exc:
        reporter.close(state="failed", message=f"assembly: {type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print("wrote", args.out, res["metadata"]["run_time_s"], "s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
