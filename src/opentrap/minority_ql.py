"""Steady state of a trace ion species under prescribed trapped waves, with collisions (Stage 3A', Council 7).

Question.  A thermal ion with the alphas' charge-to-mass ratio damps the alpha-harmonic waves at first order;
in linear theory a few tens of parts per million of oxygen-16 stop the ``n = 3`` wave
(``findings/stage3a_minority_absorber.json``).  Linear theory keeps the species Maxwellian.  The waves diffuse
it in perpendicular energy thousands of times faster than collisions restore it, so the damping that
survives in a saturated state has to be computed with both in the equation.

Model.  The waves change ``K_perp`` at fixed midplane parallel energy ``K_par`` (as for the alphas,
``opentrap.alpha_channel``).  For one class of ``K_par`` the phase-space density ``F(K_perp)`` obeys

    (1 / nu_b) dF/dt = d/dK [ D_w dF/dK + sum_b (D_b / nu_b) (dF/dK + F / T_b) ] ,

``nu_b = v_perp / (pi L)`` passes per second, ``1 / nu_b`` the density of states of the class,
``D_w = sum_j E_j^2 V_j / 2`` with ``V_j`` the kick variance of one pass through wave ``j`` at 1 V/m
(``alpha_channel.unit_kick_variance`` with the mass and charge of the species), and ``D_b`` the collisional
diffusion of ``K_perp`` on background ``b`` (protons, boron-11, electrons) from the test-particle rates of a
Maxwellian background (NRL Plasma Formulary):

    D_b = 2 K_perp K [ nu_par sin^2(theta) + nu_perp cos^2(theta) / 2 ] ,      sin^2(theta) = K_perp / K .

The collision term is written so that it relaxes ``F`` to ``exp(-K_perp / T_b)``: the friction that goes with
``D_b`` is ``D_b / T_b``.  With no flux through either end of the ``K_perp`` axis the steady state is

    d ln F / dK = - sum_b (D_b / T_b) / (sum_b D_b + nu_b D_w) ,

a quadrature.  Per ion of the class the species takes from wave ``j`` the power
``P_j = E_j^2 int (V_j / 2) (-dF/dK) dK / int (F / nu_b) dK`` and passes to background ``b`` the power
``int (D_b / nu_b) (dF/dK + F / T_b) dK / int (F / nu_b) dK``; the two sums are equal in the steady state.

What is left out: collisions move ions between classes of ``K_par`` (the classes keep their Maxwellian
numbers); loss through the mirrors (the ``K_perp`` axis starts at the loss-cone edge, with no flux through
it); the change of the species' own contribution to the wave dispersion; every second-order effect of the
waves on the species.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.special import erf

from . import alpha_channel as ac
from .testparticle import PartBCase

QE = 1.602176634e-19
EPS0 = 8.8541878128e-12
AMU = 1.66053906660e-27
M_E = 9.1093837015e-31
M_P = 1.007276466621 * AMU
M_B11 = (11.009305167 - 5.0 * 5.48579909065e-4) * AMU


@dataclass(frozen=True)
class Background:
    name: str
    mass: float       # kg
    Z: float          # charge number (magnitude)
    density: float    # 1/m^3
    T_J: float        # J


def reference_background(n_p: float = 8.5e19, n_B: float = 1.5e19, T_i_eV: float = 3.0e5,
                         T_e_eV: float = 1.5e5) -> tuple[Background, ...]:
    """The p-B11 reference plasma of Stage 3A' (electrons from neutrality)."""
    return (Background("p", M_P, 1.0, n_p, T_i_eV * QE), Background("B11", M_B11, 5.0, n_B, T_i_eV * QE),
            Background("e", M_E, 1.0, n_p + 5.0 * n_B, T_e_eV * QE))


def chandrasekhar(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``psi(x)``, ``psi'(x)`` and ``(1 - 1/(2x)) psi + psi'`` for ``x = m_b v^2 / (2 T_b)`` (series below 0.01)."""
    x = np.asarray(x, dtype=float)
    small = x < 1.0e-2
    xs = np.where(small, x, 1.0)
    xl = np.where(small, 1.0, x)
    rt = 2.0 / math.sqrt(math.pi)
    psi_l = erf(np.sqrt(xl)) - rt * np.sqrt(xl) * np.exp(-xl)
    dpsi_l = rt * np.sqrt(xl) * np.exp(-xl)
    comb_l = (1.0 - 0.5 / xl) * psi_l + dpsi_l
    psi_s = (2.0 / 3.0) * rt * xs ** 1.5 * (1.0 - 0.6 * xs + (3.0 / 14.0) * xs * xs)
    dpsi_s = rt * np.sqrt(xs) * (1.0 - xs + 0.5 * xs * xs)
    comb_s = psi_s + rt * np.sqrt(xs) * (2.0 / 3.0 - 0.8 * xs + (3.0 / 7.0) * xs * xs)      # psi + psi' - psi / (2x)
    return np.where(small, psi_s, psi_l), np.where(small, dpsi_s, dpsi_l), np.where(small, comb_s, comb_l)


def test_particle_rates(mass: float, Z: float, v: np.ndarray, bg: Background, ln_lambda: float = 20.0) -> dict[str, np.ndarray]:
    """Slowing-down, parallel-diffusion and deflection rates [1/s] of a test ion of speed ``v`` on ``bg``."""
    v = np.maximum(np.asarray(v, dtype=float), 1.0)
    nu0 = bg.density * (Z * bg.Z) ** 2 * QE ** 4 * ln_lambda / (4.0 * math.pi * EPS0 ** 2 * mass ** 2 * v ** 3)
    x = bg.mass * v * v / (2.0 * bg.T_J)
    psi, _, comb = chandrasekhar(x)
    return {"nu_s": (1.0 + mass / bg.mass) * psi * nu0, "nu_par": psi / x * nu0, "nu_perp": 2.0 * comb * nu0}


def collisional_diffusion(mass: float, Z: float, K_perp: np.ndarray, K_par: float, backgrounds: tuple[Background, ...],
                          ln_lambda: float = 20.0) -> np.ndarray:
    """``D_b`` [J^2/s] of ``K_perp`` for each background (rows), at midplane energies ``K_perp``, ``K_par`` [J]."""
    K_perp = np.asarray(K_perp, dtype=float)
    K = K_perp + K_par
    v = np.sqrt(2.0 * K / mass)
    out = []
    for bg in backgrounds:
        r = test_particle_rates(mass, Z, v, bg, ln_lambda)
        out.append(2.0 * K_perp * K * (r["nu_par"] * K_perp / K + 0.5 * r["nu_perp"] * K_par / K))
    return np.array(out)


@dataclass
class ClassTable:
    """Everything that does not depend on the wave amplitudes, for one class of midplane parallel energy."""

    K_par: float
    dK_par: float
    K_perp: np.ndarray      # grid, uniform in v_perp, from the loss-cone edge up
    nu_b: np.ndarray        # passes per second
    V: np.ndarray           # (waves, K): kick variance of one pass at 1 V/m [J^2]
    D_c: np.ndarray         # (backgrounds, K) [J^2/s]
    weight: float           # share of the species' ions in this class (Maxwellian at T)


@dataclass
class SpeciesTables:
    name: str
    mass: float
    Z: float
    T_J: float
    T_b: np.ndarray                       # (backgrounds,)
    backgrounds: tuple[Background, ...]
    classes: list[ClassTable]
    linear_sink_per_density: np.ndarray   # (waves,): W/m^2 per (V/m)^2 per ion/m^3 at the midplane, Maxwellian at T


K_PAR_OVER_T = (0.005, 0.02, 0.05, 0.1, 0.2, 0.35, 0.55, 0.8, 1.1, 1.5, 2.0, 2.7, 3.6, 4.8)


def build_tables(name: str, mass: float, Z: float, T_eV: float, waves: list[tuple[PartBCase, int]],
                 backgrounds: tuple[Background, ...] | None = None, mirror_ratio: float = ac.MIRROR_RATIO_R5,
                 K_max_eV: float | None = None, n_v: int = 2400, n_quad: int = 2401, ln_lambda: float = 20.0,
                 K_par_over_T: tuple[float, ...] = K_PAR_OVER_T) -> SpeciesTables:
    """Kick variances and collisional diffusion on the ``K_perp`` grid of each class.

    ``K_max_eV``: top of the ``K_perp`` axis (default 4 MeV per nucleon); the result has to be checked against it.
    """
    backgrounds = reference_background() if backgrounds is None else backgrounds
    T = T_eV * QE
    K_max = (4.0e6 * round(mass / AMU) if K_max_eV is None else K_max_eV) * QE
    L = waves[0][0].L
    ion = (mass, Z * QE)
    kp = np.array(K_par_over_T) * T
    edges = np.concatenate(([0.0], 0.5 * (kp[1:] + kp[:-1]), [kp[-1] + 0.5 * (kp[-1] - kp[-2])]))
    classes, lin = [], np.zeros(len(waves))
    for K_par, dK in zip(kp, np.diff(edges)):
        v_lo = math.sqrt(2.0 * K_par / (mirror_ratio - 1.0) / mass)
        v = np.linspace(v_lo, math.sqrt(2.0 * K_max / mass), int(n_v) + 1)[1:]
        K_perp = 0.5 * mass * v * v
        V = np.array([ac.unit_kick_variance(c, n, K_perp, K_par, relativistic=True, n_quad=n_quad, ion=ion) for c, n in waves])
        nu_b = v / (math.pi * L)
        maxw = np.exp(-K_perp / T)
        w = dK * math.exp(-K_par / T) * np.trapezoid(maxw / nu_b, K_perp)
        lin += dK * math.exp(-K_par / T) * np.trapezoid(0.5 * V * maxw, K_perp, axis=1)
        classes.append(ClassTable(float(K_par), float(dK), K_perp, nu_b, V,
                                  collisional_diffusion(mass, Z, K_perp, float(K_par), backgrounds, ln_lambda), float(w)))
    tot = sum(c.weight for c in classes)
    for c in classes:
        c.weight /= tot
    lin *= (4.0 * math.pi / mass ** 2) * (mass / (2.0 * math.pi * T)) ** 1.5 / T
    return SpeciesTables(name, mass, Z, T, np.array([b.T_J for b in backgrounds]), backgrounds, classes, lin)


def steady_state(tab: SpeciesTables, E: tuple[float, ...] | np.ndarray) -> dict:
    """The species under waves of amplitudes ``E`` [V/m] (one per wave of the tables).

    Returned per ion of the species (average over the classes): power taken from each wave and passed to each
    background [W], the same without flattening (``linear``), their ratio ``saturation``, the mean
    perpendicular energy, and the share of the ions above ten times the temperature.
    """
    E2 = np.asarray(E, dtype=float) ** 2
    n_w, n_b = len(E2), len(tab.T_b)
    P_w, P_lin, P_b, mean_K, hot, resid = np.zeros(n_w), np.zeros(n_w), np.zeros(n_b), 0.0, 0.0, 0.0
    for c in tab.classes:
        K = c.K_perp
        num = (c.D_c / tab.T_b[:, None]).sum(axis=0)
        Dc = c.D_c.sum(axis=0)
        Dw = (E2[:, None] * c.V).sum(axis=0) * 0.5

        def solve(slope: np.ndarray) -> tuple[np.ndarray, float]:
            lnF = np.concatenate(([0.0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * np.diff(K))))
            F = np.exp(lnF - lnF.max())
            return F, float(np.trapezoid(F / c.nu_b, K))

        slope = -num / (Dc + c.nu_b * Dw)
        F, norm = solve(slope)
        pw = E2 * np.trapezoid(0.5 * c.V * (-slope * F)[None, :], K, axis=1) / norm
        pb = np.trapezoid(c.D_c / c.nu_b[None, :] * ((slope[None, :] + 1.0 / tab.T_b[:, None]) * F[None, :]), K, axis=1) / norm
        slope0 = -num / Dc
        F0, norm0 = solve(slope0)
        P_lin += c.weight * E2 * np.trapezoid(0.5 * c.V * (-slope0 * F0)[None, :], K, axis=1) / norm0
        P_w += c.weight * pw
        P_b += c.weight * pb
        mean_K += c.weight * float(np.trapezoid(K * F / c.nu_b, K)) / norm
        hot += c.weight * float(np.trapezoid(np.where(K > 10.0 * tab.T_J, F / c.nu_b, 0.0), K)) / norm
        resid += c.weight * abs(float(pw.sum() - pb.sum()))
    return {"power_from_waves_W_per_ion": P_w, "linear_W_per_ion": P_lin,
            "saturation": np.where(P_lin > 0.0, P_w / np.where(P_lin > 0.0, P_lin, 1.0), 1.0),
            "power_to_backgrounds_W_per_ion": P_b, "electron_share_of_what_it_passes_on": float(P_b[-1] / max(P_b.sum(), 1e-300)),
            "mean_K_perp_J": mean_K, "share_above_ten_T": hot,
            "energy_residual_over_power": resid / max(float(P_w.sum()), 1e-300)}
