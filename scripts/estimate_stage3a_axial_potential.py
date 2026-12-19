"""Electric potential along the field in the reference mirror: its size and what it does to each species
(Stage 3A', blocker B7; Fable.  Corrected after Council 8 Round 1: energy ledger, collision sums, energy time).

Every record of Stage 3A' takes the vacuum loss cone, ``K_perp (R - 1) = K_par``, for every species.  A mirror
whose electrons collide far more often than its ions charges positive until the electrons are held
electrostatically.  A drop ``Phi`` of the potential from the midplane to the mirror moves the loss boundary of
an ion of charge ``Z`` to

    K_perp (R - 1) = K_par + Z e Phi ,

so that ions with ``K_perp < Z e Phi / (R - 1)`` leave whatever their parallel energy (Baldwin 1977, Eq. 4.10).
A potential that rises towards the ends by ``phi_c`` (end plugs, or any other ion-confining potential) does the
opposite: an ion leaves only if ``K_par > K_perp (R - 1) + Z e phi_c``.

Three estimates for the reference plasma (protons 8.5e19, boron-11 1.5e19 per m^3 at 300 keV, electrons at
150 keV, mirror ratio 5):

1. The natural potential.  A species held by a barrier ``x = q phi / T`` leaves at the Pastukhov rate in the
   form of Cohen et al. (1980, Eqs. 5, 6, 30, B3, B10; ``notes/CLASSICS_DIGEST.md`` section 5):

       tau_p = (sqrt(pi) / 4) (tau / Z) G(R Z) x e^x / I(1/x) ,
       G(y) = W ln[(W + 1) / (W - 1)] ,  W = sqrt(1 + 1 / y) ,
       I(1/x) = 1 + (1/2) sqrt(pi / x) e^x erfc(sqrt(x)) ,
       electrons:  1 / tau = n_e e^4 ln(Lambda) / (4 pi eps0^2 m^2 v_th^3) ,  Z = (1 + Z_eff) / 2 ,
       ions:       1 / tau = z^2 e^4 ln(Lambda) / (4 pi eps0^2 m v_th^3) * sum_j z_j^2 n_j / m_j ,
                   Z = sum_j z_j^2 n_j / (2 m sum_j z_j^2 n_j / m_j) ,   v_th = sqrt(2 T / m) .

   ``Z`` is pitch scattering over twice the energy exchange; one species has ``Z = 1/2`` and the formula is then
   the one printed by Rognlien & Cutler (1980, Eq. 2, with ``1 + 1/(2x)`` for ``I``).  Each particle that leaves
   takes ``q phi + T`` out of the confined population (Cohen Eq. B9).  For electrons at 150 keV a relativistic
   factor on the time, ``(1 + 15 T_e / (8 m c^2)) / (1 + 2 e Phi / (m c^2))``, is applied as a second case: it is
   the form quoted by both council members from Ochs, Munirov & Fisch (2023), a paper the project does not
   hold; its numerator is the normalisation of the relativistic Maxwellian.

   Ions leave by pitch scattering across the moved boundary.  Per class of energy ``K`` the confined pitch range
   is ``|xi| < xi_b(K)``, ``xi_b^2 = (1 - 1/R) (1 - Z e Phi / ((R - 1) K))``, and its lowest pitch mode decays at
   ``(nu_perp(K) / 4) lambda_0(xi_b)`` with ``lambda_0`` the lowest eigenvalue of the Legendre operator with
   ``f(+-xi_b) = 0`` and ``nu_perp`` the deflection rate on the Maxwellian backgrounds (``opentrap.minority_ql``).
   Two limits: classes refilled by energy scattering as fast as they empty (Maxwellian weights kept: shortest
   time), and classes that decay alone (longest).  Charge balance, ``n_e / tau_e = sum Z_s n_s / tau_s``, gives
   ``x`` for each limit.  The density of each ion species is taken as the density confined, whatever share of a
   Maxwellian that is.

   The energy ledger is kept at one potential: an electron takes ``(x + 1) T_e`` out of the plasma and arrives
   with ``T_e``; an ion takes its kinetic energy and arrives with ``Z e Phi`` more.  With the charge balance the
   two sums are equal.  (The first version added the midplane electron term to the end ion term and counted
   ``e Phi`` twice: Astra and Neon, Council 8 Round 1.)

   Not in the estimate: the drop is taken to lie wholly between midplane and mirror; the two limits are not shown
   to bracket the solution with energy scattering and drag across the edge of the hole; the fuel is a Maxwellian
   background throughout (with most of the boron outside the boundary it is not); the first-passage time of a
   source-fed population.

2. What a drop does to each ion: the perpendicular energy below which it is lost, the share of a 300 keV
   Maxwellian inside the moved boundary, ``sqrt(1 - 1/R) exp(-Z e Phi / ((R - 1) T))``, and for alphas the
   channel budget.  An alpha born at ``K`` with pitch cosine ``xi`` can give the waves
   ``K_perp - (K_par + 2 e Phi) / (R - 1)``; over isotropic births that is ``(2/3) sqrt(1 - 1/R) a^(3/2) K``,
   ``a = 1 - 2 e Phi / ((R - 1) K)`` (0.596 K at ``Phi = 0``, the number of the S6a record).

3. A confining potential ``phi_c`` instead, flat inside the cell.  Protons and boron leave at the Pastukhov rate,
   electrons over their own barrier ``x_e T_e`` set by charge balance, and the energy time is
   ``U / sum Gamma_s (q_s phi_s + T_s)`` with ``U = 1.5 (n_i T_i + n_e T_e)``: it is a quarter to a third of the
   proton particle time, and it is the energy time that the 0-D balance asks for (Neon, Council 8 Round 1).
   An alpha cooled in ``K_perp`` at fixed ``K_par`` leaves only if ``K_par > 2 e phi_c`` at birth (a share
   ``1 - sqrt(u)``, ``u = 2 e phi_c / K``, of isotropic births, for a plug at any field).  What such an alpha can
   give the waves before it reaches the boundary is ``K_perp - (K_par - 2 e phi_c) / (R - 1)``; over isotropic
   births (Neon, checked)

       f(u) = (R / (R - 1)) (xi_max - xi_min)^2 (2 xi_max + xi_min) / 3 ,
       xi_min = sqrt(u) ,  xi_max = sqrt(1 - (1 - u) / R) ,

   which is ``(2/3) sqrt(1 - 1/R)`` at ``u = 0``.  An alpha that is held can still give its perpendicular energy
   to the waves; it does not leave.

Usage:  python scripts/estimate_stage3a_axial_potential.py
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcx, hyp2f1

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

import opentrap.minority_ql as mq  # noqa: E402
from opentrap.dist import pb11_birth_spectrum  # noqa: E402
from opentrap.species import DEFAULT_CHARGE_Z, REAL_NUCLEAR_MASS_U  # noqa: E402

R_MIRROR = 5.0
L_MIRROR_M = 10.0                     # B = B0 (1 + z^2 / L^2): the field reaches R B0 at z = L sqrt(R - 1) = 20 m
T_I_EV, T_E_EV = 3.0e5, 1.5e5
LN_LAMBDA = 20.0
MC2_E_J = 510998.95 * mq.QE
P_ALPHA_W_M3 = 1.72e7 / 20.0          # alpha power per unit volume of the reacting column, |z| < L
E_ALPHAS_PER_REACTION_J = 8.68e6 * mq.QE
X_TABLE = (0.5, 1.0, 1.6, 2.0, 3.0, 4.0)
PLUG_Y = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0)
PROTON_TIMES_S = (2.0, 10.0, 66.0, 170.0, 458.0)      # Ochs et al. 2022: 458 s without channelling, 170 and 66 s with
# energy times the 0-D balance asks for: Ochs et al. 2022 (2 s with 90% recovery and recycled bremsstrahlung,
# 66 s fast protons), half of 66 s (50% recovery, Eq. 36), the project's balance at 15% boron (162, 235, 561 s)
ENERGY_TIMES_S = (2.0, 10.0, 33.0, 66.0, 162.0, 235.0, 458.0, 561.0)
TABLE_IONS = ("p", "B11", "He4", "Xe136q51", "W184q69")


def tau_0(mass: float, Z: float, density: float, T_J: float, ln_lambda: float = LN_LAMBDA) -> float:
    """Collision time of Rognlien & Cutler (1980), Eq. 3, in SI units, for a species on itself."""
    v_th = math.sqrt(2.0 * T_J / mass)
    return 4.0 * math.pi * mq.EPS0 ** 2 * mass ** 2 * v_th ** 3 / (density * (Z * mq.QE) ** 4 * ln_lambda)


def G(y: float) -> float:
    s = math.sqrt(1.0 + 1.0 / y)
    return s * math.log((s + 1.0) / (s - 1.0))


def I_cohen(x: float) -> float:
    """Cohen et al. (1980), Eq. B3 at ``t = 1/x``: ``1 + (1/2) sqrt(pi/x) e^x erfc(sqrt(x))``."""
    return 1.0 + 0.5 * math.sqrt(math.pi / x) * float(erfcx(math.sqrt(x)))


def pastukhov_time(tau: float, Z: float, R: float, x: float, printed_form: bool = False) -> float:
    """End-loss time of a species held by a potential ``x = q phi / T`` in a mirror of ratio ``R``.

    ``printed_form`` uses ``1 + 1/(2x)`` for ``I(1/x)``, as printed by Rognlien & Cutler (their Eq. 2).
    """
    den = 1.0 + 0.5 / x if printed_form else I_cohen(x)
    return 0.25 * math.sqrt(math.pi) * (tau / Z) * G(Z * R) * x * math.exp(x) / den


def cohen_ion(s, ions) -> tuple[float, float]:
    """Collision time and ``Z`` of an ion species scattering on all ion species (Cohen et al. 1980, Eq. 6)."""
    drag = s.mass * sum(g.density * g.Z ** 2 / g.mass for g in ions)
    pitch = sum(g.density * g.Z ** 2 for g in ions)
    return tau_0(s.mass, s.Z, s.density, s.T_J) * s.density * s.Z ** 2 / drag, 0.5 * pitch / drag


def cohen_electron(e, ions) -> tuple[float, float]:
    """Collision time and ``Z`` of electrons on themselves and on the ions (Cohen et al. 1980, Eq. 5)."""
    Z_eff = sum(g.density * g.Z ** 2 for g in ions) / e.density
    return tau_0(mq.M_E, 1.0, e.density, e.T_J), 0.5 * (1.0 + Z_eff)


def relativistic_factor(x: float, T_e_J: float) -> float:
    """Factor on the electron time as quoted from Ochs, Munirov & Fisch (2023); the paper is not held."""
    theta = T_e_J / MC2_E_J
    return (1.0 + 15.0 * theta / 8.0) / (1.0 + 2.0 * x * theta)


def electron_time(e, ions, R: float, x: float, relativistic: bool) -> float:
    tau, Z = cohen_electron(e, ions)
    return pastukhov_time(tau, Z, R, x) * (relativistic_factor(x, e.T_J) if relativistic else 1.0)


def legendre_lambda0(xi_b: float) -> float:
    """Lowest ``lambda`` of ``d/dxi[(1 - xi^2) f'] = -lambda f`` with ``f(+-xi_b) = 0`` (even solution)."""
    def f(lam: float) -> float:
        nu = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 * lam))
        return float(hyp2f1(-0.5 * nu, 0.5 * (nu + 1.0), 0.5, xi_b * xi_b))

    hi = (0.5 * math.pi / xi_b) ** 2 + 1.0          # the flat-space value bounds it from above
    lam = np.linspace(1.0e-9, hi, 400)
    val = np.array([f(v) for v in lam])
    i = int(np.argmax(val < 0.0))
    return float(brentq(f, lam[i - 1], lam[i], xtol=1e-13, rtol=1e-12))


_XI = np.concatenate([np.linspace(0.02, 0.80, 40), np.linspace(0.81, 0.99, 37)])
_LAM = None


def lambda0_of(xi_b: np.ndarray) -> np.ndarray:
    """Interpolated ``lambda_0(xi_b)``; below the table the flat-space limit ``(pi / (2 xi_b))^2`` (within 0.1%)."""
    global _LAM
    if _LAM is None:
        _LAM = np.array([legendre_lambda0(float(v)) for v in _XI])
    xi_b = np.asarray(xi_b, dtype=float)
    return np.where(xi_b < _XI[0], (0.5 * math.pi / np.maximum(xi_b, 1e-12)) ** 2,
                    np.exp(np.interp(np.log(np.clip(xi_b, _XI[0], _XI[-1])), np.log(_XI), np.log(_LAM))))


def mirror_loss(mass: float, Z: float, T_J: float, q_J: float, R: float, backgrounds, n_K: int = 6000) -> dict:
    """Loss by pitch scattering of a Maxwellian species from a mirror with a potential drop ``q_J = Z e Phi``.

    Returns the two limiting loss times [s], the mean midplane kinetic energy of the ions that leave in each
    limit, the energy of the hole ``q / (R - 1)`` and the share of a Maxwellian inside the boundary.
    """
    K_h = q_J / (R - 1.0)
    K = K_h + T_J * np.logspace(-4.0, math.log10(40.0), n_K)
    v = np.sqrt(2.0 * K / mass)
    nu_perp = sum(mq.test_particle_rates(mass, Z, v, bg, LN_LAMBDA)["nu_perp"] for bg in backgrounds)
    xi_b = np.sqrt((1.0 - 1.0 / R) * (1.0 - K_h / K))
    rate = 0.25 * nu_perp * lambda0_of(xi_b)
    w = np.sqrt(K / T_J) * np.exp(-K / T_J) * xi_b            # Maxwellian number in the confined pitch range
    number = np.trapezoid(w, K)
    return {"tau_refilled_s": float(number / np.trapezoid(w * rate, K)),
            "tau_alone_s": float(np.trapezoid(w / rate, K) / number),
            "lost_energy_refilled_J": float(np.trapezoid(w * rate * K, K) / np.trapezoid(w * rate, K)),
            "lost_energy_alone_J": float(np.trapezoid(w * K, K) / number),
            "hole_J": float(K_h),
            "share_inside": float(math.sqrt(1.0 - 1.0 / R) * math.exp(-K_h / T_J)),
            "share_inside_numerical": float(number / (0.5 * math.sqrt(math.pi) * T_J))}


def ion(name: str) -> tuple[float, float]:
    return REAL_NUCLEAR_MASS_U[name] * mq.AMU, float(DEFAULT_CHARGE_Z[name])


def energy_content(bg) -> float:
    """Kinetic energy per unit volume [J/m^3]."""
    p, b, e = bg
    return 1.5 * ((p.density + b.density) * p.T_J + e.density * e.T_J)


def alpha_birth_rate() -> float:
    """Alphas born per m^3 and second at the reference fusion power."""
    return 3.0 * P_ALPHA_W_M3 / E_ALPHAS_PER_REACTION_J


def natural_potential(bg, R: float = R_MIRROR, relativistic: bool = False) -> dict:
    """Charge balance between Pastukhov electrons and mirror-confined fuel ions, in the two limits."""
    p, b, e = bg
    T_e = e.T_J
    tau_e0, Z_e = cohen_electron(e, (p, b))
    U = energy_content(bg)

    def state(x: float, key: str) -> dict:
        ions = {s.name: mirror_loss(s.mass, s.Z, s.T_J, s.Z * x * T_e, R, bg) for s in (p, b)}
        tau_e = electron_time(e, (p, b), R, x, relativistic)
        ion_charge = sum(s.Z * s.density / ions[s.name][key] for s in (p, b))
        return {"tau_e_s": tau_e, "ions": ions, "electron_rate": e.density / tau_e, "ion_charge_rate": ion_charge}

    out = {"Z_eff": 2.0 * Z_e - 1.0, "tau0_e_s": tau_e0, "Z_electrons": Z_e, "relativistic_factor_applied": relativistic}
    for key in ("tau_refilled_s", "tau_alone_s"):
        x = brentq(lambda v: math.log(state(v, key)["electron_rate"] / state(v, key)["ion_charge_rate"]), 0.6, 9.0, xtol=1e-9)
        st = state(x, key)
        lost = key.replace("tau_", "lost_energy_").replace("_s", "_J")
        flux = {s.name: s.density / st["ions"][s.name][key] for s in (p, b)}
        K_lost = {s.name: st["ions"][s.name][lost] for s in (p, b)}
        # one potential reference: what leaves the plasma (midplane) and what arrives at the ends
        P_out = st["electron_rate"] * (x + 1.0) * T_e + sum(flux[s.name] * K_lost[s.name] for s in (p, b))
        P_end = st["electron_rate"] * T_e + sum(flux[s.name] * (K_lost[s.name] + s.Z * x * T_e) for s in (p, b))
        P_out_15 = st["electron_rate"] * (x + 1.0) * T_e + sum(flux[s.name] * 1.5 * s.T_J for s in (p, b))
        ion_charge = flux["p"] * p.Z + flux["B11"] * b.Z
        out[key] = {"x": x, "e_Phi_keV": x * T_e / mq.QE / 1e3, "tau_e_s": st["tau_e_s"],
                    "tau_p_s": st["ions"]["p"][key], "tau_B_s": st["ions"]["B11"][key],
                    "boron_hole_keV": st["ions"]["B11"]["hole_J"] / mq.QE / 1e3,
                    "boron_share_inside": st["ions"]["B11"]["share_inside"],
                    "proton_hole_keV": st["ions"]["p"]["hole_J"] / mq.QE / 1e3,
                    "proton_share_inside": st["ions"]["p"]["share_inside"],
                    "lost_ion_energy_over_T": {s.name: K_lost[s.name] / s.T_J for s in (p, b)},
                    "power_leaving_the_plasma_W_m3": P_out, "power_arriving_at_the_ends_W_m3": P_end,
                    "end_loss_power_over_alpha_power": P_out / P_ALPHA_W_M3,
                    "the_same_with_1p5_T_per_ion": P_out_15 / P_ALPHA_W_M3,
                    "energy_time_s": U / P_out,
                    "electron_part": st["electron_rate"] * (x + 1.0) * T_e / P_out,
                    "boron_share_of_the_ion_charge": flux["B11"] * b.Z / ion_charge,
                    "alpha_current_over_ion_current": 2.0 * alpha_birth_rate() / ion_charge}
    return out


def alpha_budget(e_Phi_J: float, R: float = R_MIRROR) -> dict:
    """Channel budget and prompt loss of alphas with the boundary moved by ``2 e Phi``, for the birth spectra."""
    E = np.linspace(0.05, 6.0, 2400)                       # MeV
    K = E * 1e6 * mq.QE
    a = np.clip(1.0 - 2.0 * e_Phi_J / ((R - 1.0) * K), 0.0, None)
    xi_b0 = math.sqrt(1.0 - 1.0 / R)
    out = {}
    for kind in ("delta_2p9", "flat_secondary", "end_peaked"):
        pdf = pb11_birth_spectrum(E, kind)
        out[kind] = {"budget_over_birth_energy": float(np.trapezoid(pdf * E * (2.0 / 3.0) * xi_b0 * a ** 1.5, E) / np.trapezoid(pdf * E, E)),
                     "born_outside": float(np.trapezoid(pdf * (1.0 - xi_b0 * np.sqrt(a)), E) / np.trapezoid(pdf, E))}
    return out


def channel_budget_with_plug(u, R: float = R_MIRROR):
    """Share of the birth energy an isotropic birth can give the waves and still leave over ``u = 2 e phi_c / K``."""
    u = np.clip(np.asarray(u, dtype=float), 0.0, 1.0)
    xi_min, xi_max = np.sqrt(u), np.sqrt(1.0 - (1.0 - u) / R)
    return (R / (R - 1.0)) * (xi_max - xi_min) ** 2 * (2.0 * xi_max + xi_min) / 3.0


def alphas_behind_a_plug(e_phi_MeV: float, R: float = R_MIRROR, kind: str = "flat_secondary") -> dict:
    """Births that cooling in ``K_perp`` cannot bring out, and the channel budget of those it can."""
    E = np.linspace(0.05, 6.0, 4800)
    pdf = pb11_birth_spectrum(E, kind)
    u = 2.0 * e_phi_MeV / E
    return {"held": float(np.trapezoid(pdf * np.minimum(1.0, np.sqrt(u)), E) / np.trapezoid(pdf, E)),
            "budget_of_those_that_leave": float(np.trapezoid(pdf * E * channel_budget_with_plug(u, R), E) / np.trapezoid(pdf * E, E))}


def plug_state(bg, y: float, R: float = R_MIRROR, relativistic: bool = False) -> dict:
    """A confining potential ``e phi_c = y T_i``: particle times, the electrons' barrier, the energy time."""
    p, b, e = bg
    (t_p, Z_p), (t_b, Z_b) = cohen_ion(p, (p, b)), cohen_ion(b, (p, b))
    tau_p, tau_B = pastukhov_time(t_p, Z_p, R, y * p.Z), pastukhov_time(t_b, Z_b, R, y * b.Z)
    ion_charge = p.Z * p.density / tau_p + b.Z * b.density / tau_B
    x_e = brentq(lambda x: math.log(e.density / electron_time(e, (p, b), R, x, relativistic) / ion_charge), 0.5, 60.0, xtol=1e-9)
    P = (p.density / tau_p * (y * p.Z + 1.0) * p.T_J + b.density / tau_B * (y * b.Z + 1.0) * b.T_J
         + ion_charge * (x_e + 1.0) * e.T_J)
    e_phi_MeV = y * p.T_J / mq.QE / 1e6
    return {"e_phi_c_over_T_i": y, "e_phi_c_keV": 1e3 * e_phi_MeV, "tau_p_s": tau_p, "tau_B_s": tau_B,
            "electron_barrier_over_T_e": x_e, "electron_barrier_keV": x_e * e.T_J / mq.QE / 1e3,
            "energy_time_s": energy_content(bg) / P, "energy_lost_per_proton_MeV": P * tau_p / p.density / mq.QE / 1e6,
            "density_ratio_for_boltzmann_electrons": math.exp(y * p.T_J / e.T_J),
            "barrier_for_alpha_MeV": 2.0 * e_phi_MeV, "barrier_for_charge_51_MeV": 51.0 * e_phi_MeV,
            "alphas": alphas_behind_a_plug(e_phi_MeV, R)}


def plugs(bg, R: float = R_MIRROR, relativistic: bool = False) -> dict:
    """An ion-confining potential ``phi_c`` towards the ends, flat inside the cell."""
    p, b, _ = bg
    Zc = {s.name: cohen_ion(s, (p, b))[1] for s in (p, b)}
    tc = {s.name: cohen_ion(s, (p, b))[0] for s in (p, b)}
    rows = [plug_state(bg, y, R, relativistic) for y in PLUG_Y]
    by_tau_p = {f"{t:g} s": plug_state(bg, brentq(lambda y: math.log(plug_state(bg, y, R, relativistic)["tau_p_s"] / t), 0.05, 12.0), R, relativistic)
                for t in PROTON_TIMES_S}
    by_tau_E = {f"{t:g} s": plug_state(bg, brentq(lambda y: math.log(plug_state(bg, y, R, relativistic)["energy_time_s"] / t), 0.3, 12.0), R, relativistic)
                for t in ENERGY_TIMES_S}
    return {"tau_s": tc, "Z": Zc, "relativistic_factor_applied": relativistic, "rows": rows,
            "for_a_proton_particle_time": by_tau_p, "for_an_energy_time": by_tau_E,
            "note": "the Pastukhov form is an asymptote for q phi / T above about 2 and goes to zero with the barrier, where a"
                    " mirror still confines; for boron 5 e phi_c / T_i reaches (m_B / m_e)^(1/3) = 27 at 1.6 MV, where drag on"
                    " electrons enters and the form no longer holds (the boron times are then only an order of magnitude)"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_axial_potential.json")
    args = ap.parse_args()

    bg = mq.reference_background()
    p, b, e = bg
    T_i, T_e = T_I_EV * mq.QE, T_E_EV * mq.QE
    U = energy_content(bg)
    nat = {False: natural_potential(bg, relativistic=False), True: natural_potential(bg, relativistic=True)}
    vac = {s.name: mirror_loss(s.mass, s.Z, s.T_J, 0.0, R_MIRROR, bg) for s in bg[:2]}

    print(f"Vacuum loss cone, mirror ratio {R_MIRROR:g}:  tau_p = {vac['p']['tau_refilled_s']:.2f}-{vac['p']['tau_alone_s']:.2f} s,"
          f"  tau_B = {vac['B11']['tau_refilled_s']:.3f}-{vac['B11']['tau_alone_s']:.3f} s")
    print(f"Electrons: tau = {1e3 * nat[False]['tau0_e_s']:.2f} ms, Z_eff = {nat[False]['Z_eff']:.3f};  kinetic energy content {U:.3e} J/m^3;"
          f"  alphas born {alpha_birth_rate():.3e} per m^3 s (0.1% of the fuel ions in {1e3 * 1e-3 * (p.density + b.density) / alpha_birth_rate():.0f} ms)")
    at_root = {}
    for rel, title in ((False, "electrons without relativity"), (True, "electrons with the quoted relativistic factor")):
        print(f"\nNatural potential from charge balance (drop from midplane to mirror), {title}:")
        for key, label in (("tau_refilled_s", "classes refilled"), ("tau_alone_s", "classes alone")):
            n = nat[rel][key]
            print(f"  {label:17s} e Phi = {n['x']:.2f} T_e = {n['e_Phi_keV']:.0f} keV;  tau_e {n['tau_e_s']:.3f} s, tau_p {n['tau_p_s']:.3f} s,"
                  f" tau_B {n['tau_B_s']:.4f} s;  boron lost below {n['boron_hole_keV']:.0f} keV, {100 * n['boron_share_inside']:.0f}% of a"
                  f" Maxwellian inside (protons {n['proton_hole_keV']:.0f} keV, {100 * n['proton_share_inside']:.0f}%)")
            print(f"  {'':17s} end loss {n['power_leaving_the_plasma_W_m3'] / 1e6:.0f} MW/m^3 = {n['end_loss_power_over_alpha_power']:.0f} x alpha power"
                  f" (arriving at the ends {n['power_arriving_at_the_ends_W_m3'] / 1e6:.0f}; with 1.5 T per ion {n['the_same_with_1p5_T_per_ion']:.0f} x);"
                  f" energy time {1e3 * n['energy_time_s']:.0f} ms; lost ions carry {n['lost_ion_energy_over_T']['p']:.2f} T (p),"
                  f" {n['lost_ion_energy_over_T']['B11']:.2f} T (B); boron {100 * n['boron_share_of_the_ion_charge']:.0f}% of the ion charge;"
                  f" alpha current {100 * n['alpha_current_over_ion_current']:.2f}% of it")
            rows = {}
            for name in TABLE_IONS:
                m, Z = ion(name)
                r = mirror_loss(m, Z, T_i, Z * n["x"] * T_e, R_MIRROR, bg)
                rows[name] = {"lost_below_keV": r["hole_J"] / mq.QE / 1e3, "share_of_300keV_Maxwellian_inside": r["share_inside"]}
            rows["O16 bare"] = {"lost_below_keV": 8.0 * n["e_Phi_keV"] / (R_MIRROR - 1.0),
                                "share_of_300keV_Maxwellian_inside": math.sqrt(1.0 - 1.0 / R_MIRROR) * math.exp(-8.0 * n["e_Phi_keV"] / ((R_MIRROR - 1.0) * T_I_EV / 1e3))}
            at_root[f"{'relativistic' if rel else 'non_relativistic'}_{key}"] = {"x": n["x"], "ions": rows, "alphas": alpha_budget(n["x"] * T_e)}

    table = []
    print(f"\n{'e Phi/T_e':>9s} {'keV':>5s} | " + " | ".join(f"{name:>22s}" for name in TABLE_IONS))
    print(" " * 17 + "| " + " | ".join(f"{'lost below keV, inside':>22s}" for _ in TABLE_IONS) + " | alpha budget, born outside")
    for x in X_TABLE:
        row = {"x": x, "e_Phi_keV": x * T_E_EV / 1e3, "ions": {}}
        cells = []
        for name in TABLE_IONS:
            m, Z = ion(name)
            r = mirror_loss(m, Z, T_i, Z * x * T_e, R_MIRROR, bg)
            row["ions"][name] = {"lost_below_keV": r["hole_J"] / mq.QE / 1e3, "share_of_300keV_Maxwellian_inside": r["share_inside"],
                                 "tau_refilled_s": r["tau_refilled_s"], "tau_alone_s": r["tau_alone_s"]}
            cells.append(f"{r['hole_J'] / mq.QE / 1e3:12.0f}, {r['share_inside']:8.1e}")
        row["alphas"] = alpha_budget(x * T_e)
        al = row["alphas"]["flat_secondary"]
        table.append(row)
        print(f"{x:9.1f} {row['e_Phi_keV']:5.0f} | " + " | ".join(cells) + f" | {al['budget_over_birth_energy']:.3f}, {al['born_outside']:.3f}")
    al0 = alpha_budget(0.0)["flat_secondary"]
    print(f"{'0':>9s} {'0':>5s} |" + " " * (25 * len(TABLE_IONS) - 1) + f" | {al0['budget_over_birth_energy']:.3f}, {al0['born_outside']:.3f}")

    # time for a uniform field over the distance to the mirror to carry a cold heavy ion out, as its charge rises
    m_xe = REAL_NUCLEAR_MASS_U["Xe136q51"] * mq.AMU
    z_mirror = L_MIRROR_M * math.sqrt(R_MIRROR - 1.0)
    expel = {}
    for key in ("tau_refilled_s", "tau_alone_s"):
        x_nat = nat[False][key]["x"]
        expel[f"x = {x_nat:.2f}"] = {f"charge {z}": 2.0 * z_mirror / math.sqrt(2.0 * z * x_nat * T_e / m_xe) for z in (1, 10, 51)}
        print(f"\nCold xenon carried {z_mirror:.0f} m by a uniform field with a drop of {x_nat:.2f} T_e: "
              + ", ".join(f"{k} {1e6 * v:.0f} us" for k, v in expel[f"x = {x_nat:.2f}"].items()), end="")
    print()

    pl = {False: plugs(bg, relativistic=False), True: plugs(bg, relativistic=True)}
    print(f"\nA confining potential phi_c towards the ends instead (Z of Cohen Eq. 6: protons {pl[False]['Z']['p']:.3f}, boron {pl[False]['Z']['B11']:.3f}):")
    head = (f"{'e phi_c MV':>10s} {'tau_p s':>9s} {'tau_B s':>9s} {'tau_E s':>8s} {'tau_E/tau_p':>11s} {'electrons MV':>12s}"
            f" {'alphas held':>11s} {'budget of the rest':>18s} {'n_plug/n_cell':>13s}")

    def line(r: dict) -> str:
        return (f"{r['e_phi_c_keV'] / 1e3:10.3f} {r['tau_p_s']:9.3g} {r['tau_B_s']:9.2g} {r['energy_time_s']:8.3g}"
                f" {r['energy_time_s'] / r['tau_p_s']:11.2f} {r['electron_barrier_keV'] / 1e3:12.2f} {r['alphas']['held']:11.3f}"
                f" {r['alphas']['budget_of_those_that_leave']:18.4f} {r['density_ratio_for_boltzmann_electrons']:13.3g}")

    for rel, title in ((False, "electrons without relativity"), (True, "electrons with the quoted relativistic factor")):
        print(f"  {title}; for an energy time of:")
        print("  " + f"{'':>8s}" + head)
        for k, r in pl[rel]["for_an_energy_time"].items():
            print("  " + f"{k:>8s}" + line(r))
    print("  for a proton particle time of (electrons without relativity):")
    for k, r in pl[False]["for_a_proton_particle_time"].items():
        print("  " + f"{k:>8s}" + line(r))

    out = {"metadata": {"script": "scripts/estimate_stage3a_axial_potential.py", "mirror_ratio": R_MIRROR, "T_i_eV": T_I_EV,
                        "T_e_eV": T_E_EV, "ln_lambda": LN_LAMBDA, "alpha_power_W_per_m3": P_ALPHA_W_M3,
                        "kinetic_energy_content_J_per_m3": U, "alphas_born_per_m3_s": alpha_birth_rate(),
                        "distance_to_the_mirror_m": z_mirror,
                        "status": "PRELIMINARY: estimates with the limits stated in the script; corrected after Council 8 Round 1"},
           "vacuum_loss_cone": vac, "natural_potential": nat[False], "natural_potential_relativistic_electrons": nat[True],
           "at_the_natural_potential": at_root, "drop_table": table,
           "cold_xenon_carried_out_s": expel, "confining_potential": pl[False],
           "confining_potential_relativistic_electrons": pl[True]}
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
