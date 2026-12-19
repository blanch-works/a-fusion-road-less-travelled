"""Local kinetic dispersion relation of the flute drift family in a layer with a density gradient.

Lower-hybrid drift and its low-drift form, the drift-cyclotron instability, for perturbations with
``k . B = 0`` propagating along the diamagnetic current.  Electrons are magnetised, with the
grad-B drift kept inside the resonant denominator, and the perturbation is electromagnetic
(``delta B`` along ``B``).  The electron part is Davidson, Gladd, Wu & Huba, Phys. Fluids 20, 301
(1977), Eq. (48) with the integrals of Eqs. (36), (37), (42).  Two ion models:

``ions="unmagnetised"``  straight-line ions, the 1977 model, valid while ``gamma > Omega_i``;
``ions="magnetised"``    cyclotron-harmonic sum with the ion density-gradient drift and (optionally)
                         the ion grad-B drift in the resonance: the drift-cyclotron regime.

Frame and signs follow the 1977 paper: ions carry no current (``V_E = -V_di``), ``k > 0`` along
``V_E``, so unstable roots have ``0 < Re(omega) < k V_E``.

Units.  Frequencies in ``omega_lh0 = sqrt(omega_ce * omega_ci)``; wavenumber as
``b = k r_Le`` with ``r_Le = sqrt(2 T_e / m_e) / omega_ce``.  The drift parameter is the T-138 /
Carlson (1987) one, ``drift = rho_i / L_n`` with ``rho_i = sqrt(T_i m_i) / (e B)``; Davidson's
``V_E / v_i`` is ``drift / sqrt(2)``.

The resonant integrals.  With ``s = v_perp^2 / v_e^2`` every electron integral has the form

    C(s0) = int_0^inf exp(-s) G(s) / (s - s0) ds ,      s0 = (omega - k V_E) / (k V_B) ,

where ``G`` is an entire function of ``s`` (products of Bessel functions of ``b sqrt(s)``).  It is
evaluated as ``int exp(-s) [G(s) - G(s0)] / (s - s0) ds + G(s0) F(s0)``: the first piece has no
singularity, and ``F(s0) = exp(-s0) E1(-s0)`` is known in closed form and is continued
analytically from the causal side (``Im omega > 0``) across the positive real axis.  Growth rates
far below ``Omega_i`` are therefore resolved exactly; the complete "stabilisation" reported in
1977 was a failure to do this (Drake, Huba & Gladd, Phys. Fluids 26, 2247 (1983)).

Magnetised ions.  The ion term is ``tau [1 - omega sum_l int exp(-s) J_l^2(k r_Li sqrt(s)) /
(omega - k V_E - l Omega_i - omega_Bi s) ds]``, the standard form of first order in ``rho_i / L_n``
(its straight-line limit is ``1 + xi Z(xi - U)`` against the exact ``1 + xi Z(xi)``, a relative
difference of order ``xi U``: 1.4 % at drift 0.07, 4 % at 0.2).  The same subtraction and
continuation are used harmonic by harmonic, so the function continues across the real axis except
on cuts hanging down from the harmonics; ``magnetised_roots`` uses that to find roots of any
growth rate.  Unstable bands are narrow in ``b`` in this regime: scan ``b`` finely.

Ion temperature gradient, ``eta_i = d ln T_i / d ln n``, to first order in ``rho_i / L_T``.  The
frame is kept: ``V_E`` is minus the ion *density-gradient* diamagnetic drift, so with ``eta_i`` the
ions drift at ``-eta_i V_E`` in it and the ion-rest-frame frequency is ``omega + eta_i k V_E``.
Magnetised ions: the numerator ``omega`` of the harmonic sum becomes ``omega + eta_i k V_E (s - 1)``
(McBride & Hamasaki, LAPS-33 (1977), Eq. (4); at large ``k rho_i`` this is their factor
``1 - eta_i / 2``).  Unmagnetised ions: the straight-line limit of that same term,
``eta_i U [xi' (1 + xi' Z(xi')) - Z(xi') / 2]`` with ``xi' = xi - U`` and ``U = V_E / v_i``, added
to the exact ``1 + xi Z(xi)``; the two ion models then agree wherever both hold.  The expansion is
about the E x B frame on purpose: expanding about the ion rest frame instead (distribution
``f_M [1 - 2 eta_i U t (v^2 / v_i^2 - 5/2)]``) is the same to first order but moves the marginal
``eta_i`` by a relative ``27 eta_i^2 U^2`` (tried and rejected, T-144), against a few ``U^2`` here.
Pressure balance gains ``-beta_i eta_i / 2``
in ``eps_B / eps_n``.  The unstable band of ``Re(omega)`` lies between ``k V_E`` and about
``eta_i k V_E / 2``: above ``k V_E`` when ``eta_i > 2``, below zero when ``eta_i < 0``; pass
``re_span`` to the searches then.  With ``eta_i = 0`` every result is bit for bit the earlier one.

Limits: local theory, flute modes only, collisionless, non-relativistic, one ion species; gradients
to first order in ``rho_i / L`` (keep ``eta_i * drift`` below about 0.3); ion currents neglected in
the electromagnetic terms (order ``m_e / m_i``).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import cmath
import math

import numpy as np
from numpy.polynomial.laguerre import laggauss
from numpy.polynomial.legendre import leggauss
from scipy.special import exp1, ive, jv, wofz

from .specfun import one_plus_zeta_Z

MASS_RATIO_D = 3670.48
MASS_RATIO_H = 1836.15

_GL = {n: laggauss(n) for n in (128, 129)}
_DIRECT_DIST = 0.75


@dataclass(frozen=True)
class LayerParams:
    drift: float                      # rho_i / L_n, rho_i = sqrt(T_i m_i) / (e B)
    tau: float                        # T_e / T_i
    beta_i: float                     # 8 pi n T_i / B^2, local
    sigma: float                      # omega_pe^2 / omega_ce^2
    mass_ratio: float = MASS_RATIO_D  # m_i / m_e
    eta_e: float = 0.0                # d ln T_e / d ln n
    em: bool = True                   # electromagnetic coupling (delta B_z)
    grad_b: bool = True               # electron grad-B drift
    ions: str = "unmagnetised"        # or "magnetised"
    ion_grad_b: bool = True           # ion grad-B drift (magnetised ions only)
    ion_panels: float = 1.0           # quadrature panels per period of J_l^2 (magnetised ions only)
    eta_i: float = 0.0                # d ln T_i / d ln n (first order in rho_i / L_T)

    @property
    def u(self) -> float:
        """Davidson's V_E / v_i with v_i = sqrt(2 T_i / m_i)."""
        return self.drift / math.sqrt(2.0)

    @property
    def beta_e(self) -> float:
        return self.tau * self.beta_i

    @property
    def beta(self) -> float:
        return self.beta_i * (1.0 + self.tau)

    @property
    def eps_b_over_eps_n(self) -> float:
        """Pressure balance, Davidson Eq. (13), with the ion temperature gradient added."""
        return -0.5 * self.beta - 0.5 * self.beta_e * self.eta_e - 0.5 * self.beta_i * self.eta_i

    @property
    def omega_ci(self) -> float:
        """Ion cyclotron frequency in units of omega_lh0."""
        return 1.0 / math.sqrt(self.mass_ratio)

    def k_ve(self, b: float) -> float:
        """k V_E in units of omega_lh0."""
        return b * self.u / math.sqrt(self.tau)

    def k_rho_i(self, b: float) -> float:
        """k rho_i with rho_i = sqrt(T_i m_i) / (e B)."""
        return b * math.sqrt(self.mass_ratio / (2.0 * self.tau))


# ----------------------------------------------------------------------------------------------
# closed-form piece and its continuation
# ----------------------------------------------------------------------------------------------

def f_cont(s0: complex, sign_phys: int) -> complex:
    """``int_0^inf exp(-s) / (s - s0) ds`` continued from ``sign_phys * Im(s0) > 0``."""
    s0 = complex(s0)
    if s0.imag == 0.0:
        s0 = complex(s0.real, sign_phys * 1e-30)
    continued = s0.real > 0.0 and s0.imag * sign_phys < 0.0
    if abs(s0) > 40.0:
        term, total = -1.0 / s0, 0.0j
        for m in range(1, 30):
            total += term
            term *= m / s0
        val = total
        if continued and s0.real < 700.0:
            val += sign_phys * 2j * math.pi * cmath.exp(-s0)
        return val
    val = cmath.exp(-s0) * complex(exp1(-s0))
    if continued:
        val += sign_phys * 2j * math.pi * cmath.exp(-s0)
    return val


def _f_cont_array(s0: np.ndarray, sign_phys: int) -> np.ndarray:
    return np.array([f_cont(z, sign_phys) for z in np.asarray(s0).ravel()], dtype=complex).reshape(np.shape(s0))


def _g_electron(b: float, s):
    """G1 = s J1^2, G2 = sqrt(s) J0 J0' = -sqrt(s) J0 J1, G3 = J0^2 at argument b sqrt(s); all entire in s."""
    r = np.sqrt(np.asarray(s, dtype=complex))
    x = b * r
    j0, j1 = jv(0, x), jv(1, x)
    return np.asarray(s) * j1 * j1, -r * j0 * j1, j0 * j0


def _c_electron(b: float, s0: complex, sign_phys: int) -> tuple[complex, complex, complex]:
    """Continued ``int_0^inf exp(-s) G_j(s) / (s - s0) ds`` for j = 1, 2, 3."""
    s0 = complex(s0)
    if s0.imag == 0.0:
        s0 = complex(s0.real, sign_phys * 1e-30)
    dist = abs(s0.imag) if s0.real > 0.0 else abs(s0)
    g0 = [complex(g) for g in _g_electron(b, s0)]
    if dist > _DIRECT_DIST:
        x, w = _GL[128]
        gs = _g_electron(b, x)
        out = [complex(np.sum(w * g / (x - s0))) for g in gs]
        if s0.real > 0.0 and s0.imag * sign_phys < 0.0:
            res = sign_phys * 2j * math.pi * cmath.exp(-s0)
            out = [o + res * g for o, g in zip(out, g0)]
        return out[0], out[1], out[2]
    x, w = _GL[128]
    if np.min(np.abs(x - s0)) < np.min(np.abs(_GL[129][0] - s0)):
        x, w = _GL[129]
    gs = _g_electron(b, x)
    f = f_cont(s0, sign_phys)
    out = [complex(np.sum(w * (g - g0j) / (x - s0))) + g0j * f for g, g0j in zip(gs, g0)]
    return out[0], out[1], out[2]


def electron_phis(p: LayerParams, b: float, w: complex) -> tuple[complex, complex, complex]:
    """Phi1, Phi2, Phi3 of Davidson et al. 1977, Eqs. (36), (37), (42)."""
    w_e = p.k_ve(b)
    wp = complex(w) - w_e
    k_vn = p.tau * w_e
    k_vt = p.eta_e * k_vn
    a0, a1 = wp - k_vn + k_vt, -k_vt
    w_b = w_e * p.tau * p.eps_b_over_eps_n if p.grad_b else 0.0
    x, wt = _GL[128]
    gs = _g_electron(b, x)
    m0 = [complex(np.sum(wt * g)) for g in gs]
    if w_b == 0.0:
        m1 = [complex(np.sum(wt * x * g)) for g in gs]
        return tuple((a0 * m0[j] + a1 * m1[j]) / wp for j in range(3))  # type: ignore[return-value]
    s0 = wp / w_b
    c = _c_electron(b, s0, 1 if w_b > 0.0 else -1)
    return tuple(-(a1 * m0[j] + (a0 + a1 * s0) * c[j]) / w_b for j in range(3))  # type: ignore[return-value]


# ----------------------------------------------------------------------------------------------
# magnetised ions
# ----------------------------------------------------------------------------------------------

class IonHarmonics:
    """Tables for ``sum_l int exp(-s) J_l^2(b_i sqrt(s)) / (wp - l Omega_i - w_Bi s) ds``.

    ``b_i = k r_Li`` with ``r_Li = sqrt(2 T_i / m_i) / omega_ci``.  Composite 8-point Gauss-Legendre
    rule in ``t = sqrt(s)``, one panel per period of ``J_l^2`` (``pi / b_i``) or finer.
    ``quad_err`` is the largest error of the rule on the exact ``int exp(-s) J_l^2 ds``.
    """

    T_MAX = 5.0
    GL_M = 8

    def __init__(self, b_i: float, panels_per_period: float = 1.0, min_panels: int = 48):
        self.b_i = float(b_i)
        n_pan = max(min_panels, int(math.ceil(panels_per_period * self.T_MAX * self.b_i / math.pi)))
        edges = np.linspace(0.0, self.T_MAX, n_pan + 1)
        self.dt = edges[1] - edges[0]           # panel width in t
        x, w = leggauss(self.GL_M)
        self.t = (edges[:-1, None] + 0.5 * self.dt * (x[None, :] + 1.0)).ravel()
        wt_t = np.tile(0.5 * self.dt * w, n_pan)
        self.s = self.t * self.t
        self.s_max = self.T_MAX * self.T_MAX
        self.wt = wt_t * 2.0 * self.t * np.exp(-self.s)
        self.l_max = int(math.ceil(4.5 * self.b_i)) + 12
        self.l = np.arange(0, self.l_max + 1)
        jl = jv(self.l[:, None], self.b_i * self.t[None, :])
        self.g = jl * jl                         # G_l(s_j), shape (l_max + 1, n)
        self.gamma = ive(self.l, 0.5 * self.b_i * self.b_i)   # int exp(-s) J_l^2 ds, exact
        # Poles farther than CHEB_GAP from [0, s_max]: 1 / (s - s0) is interpolated at Chebyshev nodes
        # (error below 1e-11 for this gap and order), which turns the s-integral into a 24-term sum.
        m = self.CHEB_N
        theta = (2.0 * np.arange(1, m + 1) - 1.0) * math.pi / (2.0 * m)
        self.cheb_x = 0.5 * self.s_max * (1.0 + np.cos(theta))
        bary = np.sin(theta) * (-1.0) ** np.arange(m)
        diff = self.s[:, None] - self.cheb_x[None, :]
        hit = np.abs(diff) < 1e-14
        diff = np.where(hit, 1.0, diff)
        lag = bary[None, :] / diff
        lag /= lag.sum(axis=1, keepdims=True)
        rows = hit.any(axis=1)
        lag[rows] = hit[rows].astype(float)
        self.cheb_a = self.g @ (self.wt[:, None] * lag)       # shape (l_max + 1, CHEB_N)
        self.quad_err = float(np.max(np.abs(self.g @ self.wt - self.gamma)))
        self._weighted: tuple[np.ndarray, np.ndarray] | None = None

    CHEB_N = 24
    CHEB_GAP = 8.0

    def _g_at(self, l: np.ndarray, s0: np.ndarray) -> np.ndarray:
        j = jv(l, self.b_i * np.sqrt(s0.astype(complex)))
        return j * j

    def sum_k(self, wp: complex, omega_ci: float, w_bi: float) -> complex:
        """``sum_{l=-inf}^{inf} K_l`` with ``K_l = int exp(-s) J_l^2 / (wp - l Omega_i - w_Bi s) ds``."""
        l_all = np.concatenate((-self.l[:0:-1], self.l))            # -l_max .. l_max
        idx = np.abs(l_all)
        if w_bi == 0.0:
            return complex(np.sum(self.gamma[idx] / (wp - l_all * omega_ci)))
        sign_phys = 1 if w_bi > 0.0 else -1
        s0 = (wp - l_all * omega_ci) / w_bi
        on_axis = s0.imag == 0.0
        if np.any(on_axis):
            s0 = np.where(on_axis, s0.real + 1j * sign_phys * 1e-30, s0)
        s_max = self.s_max
        t_loc = np.sqrt(np.clip(s0.real, 0.0, None))
        delta = 4.0 * np.maximum(t_loc, self.dt) * self.dt      # pole closer than two panels in t
        near = (np.abs(s0.imag) < delta) & (s0.real > -delta) & (s0.real < s_max + delta)
        total = 0.0j
        remote = (s0.real < -self.CHEB_GAP) | (s0.real > s_max + self.CHEB_GAP) | (np.abs(s0.imag) > self.CHEB_GAP)
        remote &= ~((s0.real > 0.0) & (s0.imag * sign_phys < 0.0) & (s0.real < 700.0))   # continued ones go the long way
        if np.any(remote):
            total += (self.cheb_a[idx[remote]] / (self.cheb_x[None, :] - s0[remote][:, None])).sum()
        far = ~near & ~remote
        if np.any(far):
            sf = s0[far]
            direct = (self.g[idx[far]] * self.wt[None, :] / (self.s[None, :] - sf[:, None])).sum(axis=1)
            cont = (sf.real > 0.0) & (sf.imag * sign_phys < 0.0) & (sf.real < 700.0)
            if np.any(cont):
                direct[cont] += sign_phys * 2j * math.pi * np.exp(-sf[cont]) * self._g_at(idx[far][cont], sf[cont])
            total += direct.sum()
        if np.any(near):
            sn = s0[near].copy()
            gap = np.min(np.abs(self.s[None, :] - sn[:, None]), axis=1)
            sn = np.where(gap < 1e-10, sn + 1j * sign_phys * 1e-8, sn)
            g0 = self._g_at(idx[near], sn)
            rem = ((self.g[idx[near]] - g0[:, None]) * self.wt[None, :] / (self.s[None, :] - sn[:, None])).sum(axis=1)
            total += (rem + g0 * _f_cont_array(sn, sign_phys)).sum()
        return complex(-total / w_bi)


    def _weighted_tables(self) -> tuple[np.ndarray, np.ndarray]:
        """``int exp(-s) s J_l^2 ds`` (exact) and the Chebyshev table of ``s J_l^2``; built on first use."""
        if self._weighted is None:
            lam = 0.5 * self.b_i * self.b_i
            # d/d lam [exp(-lam) I_l] = exp(-lam) [(I_{l-1} + I_{l+1}) / 2 - I_l]
            dgamma = 0.5 * (ive(np.abs(self.l - 1), lam) + ive(self.l + 1, lam)) - self.gamma
            gamma1 = self.gamma + lam * dgamma
            m = self.CHEB_N
            theta = (2.0 * np.arange(1, m + 1) - 1.0) * math.pi / (2.0 * m)
            bary = np.sin(theta) * (-1.0) ** np.arange(m)
            diff = self.s[:, None] - self.cheb_x[None, :]
            hit = np.abs(diff) < 1e-14
            diff = np.where(hit, 1.0, diff)
            lag = bary[None, :] / diff
            lag /= lag.sum(axis=1, keepdims=True)
            rows = hit.any(axis=1)
            lag[rows] = hit[rows].astype(float)
            cheb_a1 = self.g @ ((self.wt * self.s)[:, None] * lag)
            self._weighted = (gamma1, cheb_a1)
        return self._weighted

    def sum_k_weighted(self, wp: complex, omega_ci: float, w_bi: float, c0: complex, c1: complex) -> complex:
        """``sum_l int exp(-s) (c0 + c1 s) J_l^2 / (wp - l Omega_i - w_Bi s) ds``; same scheme as ``sum_k``."""
        gamma1, cheb_a1 = self._weighted_tables()
        l_all = np.concatenate((-self.l[:0:-1], self.l))            # -l_max .. l_max
        idx = np.abs(l_all)
        if w_bi == 0.0:
            return complex(np.sum((c0 * self.gamma[idx] + c1 * gamma1[idx]) / (wp - l_all * omega_ci)))
        sign_phys = 1 if w_bi > 0.0 else -1
        s0 = (wp - l_all * omega_ci) / w_bi
        on_axis = s0.imag == 0.0
        if np.any(on_axis):
            s0 = np.where(on_axis, s0.real + 1j * sign_phys * 1e-30, s0)
        s_max = self.s_max
        t_loc = np.sqrt(np.clip(s0.real, 0.0, None))
        delta = 4.0 * np.maximum(t_loc, self.dt) * self.dt      # pole closer than two panels in t
        near = (np.abs(s0.imag) < delta) & (s0.real > -delta) & (s0.real < s_max + delta)
        total = 0.0j
        remote = (s0.real < -self.CHEB_GAP) | (s0.real > s_max + self.CHEB_GAP) | (np.abs(s0.imag) > self.CHEB_GAP)
        remote &= ~((s0.real > 0.0) & (s0.imag * sign_phys < 0.0) & (s0.real < 700.0))   # continued ones go the long way
        if np.any(remote):
            tab = c0 * self.cheb_a[idx[remote]] + c1 * cheb_a1[idx[remote]]
            total += (tab / (self.cheb_x[None, :] - s0[remote][:, None])).sum()
        weight = c0 + c1 * self.s                                # the numerator on the quadrature nodes
        far = ~near & ~remote
        if np.any(far):
            sf = s0[far]
            direct = (self.g[idx[far]] * (weight * self.wt)[None, :] / (self.s[None, :] - sf[:, None])).sum(axis=1)
            cont = (sf.real > 0.0) & (sf.imag * sign_phys < 0.0) & (sf.real < 700.0)
            if np.any(cont):
                sc = sf[cont]
                direct[cont] += sign_phys * 2j * math.pi * np.exp(-sc) * self._g_at(idx[far][cont], sc) * (c0 + c1 * sc)
            total += direct.sum()
        if np.any(near):
            sn = s0[near].copy()
            gap = np.min(np.abs(self.s[None, :] - sn[:, None]), axis=1)
            sn = np.where(gap < 1e-10, sn + 1j * sign_phys * 1e-8, sn)
            g0 = self._g_at(idx[near], sn) * (c0 + c1 * sn)
            rem = ((self.g[idx[near]] * weight[None, :] - g0[:, None]) * self.wt[None, :]
                   / (self.s[None, :] - sn[:, None])).sum(axis=1)
            total += (rem + g0 * _f_cont_array(sn, sign_phys)).sum()
        return complex(-total / w_bi)


_ION_CACHE: dict[tuple[float, float], IonHarmonics] = {}


def ion_tables(b_i: float, panels_per_period: float = 1.0) -> IonHarmonics:
    key = (round(b_i, 10), panels_per_period)
    if key not in _ION_CACHE:
        if len(_ION_CACHE) > 48:
            _ION_CACHE.pop(next(iter(_ION_CACHE)))
        _ION_CACHE[key] = IonHarmonics(b_i, panels_per_period)
    return _ION_CACHE[key]


_SQRT_PI = math.sqrt(math.pi)


def straight_eta_term(zeta: complex) -> complex:
    """``G(zeta) = zeta [1 + zeta Z(zeta)] - Z(zeta) / 2``.

    This is ``(1 / pi) int exp(-t^2 - p^2) (t^2 + p^2 - 1) / (t - zeta) dt dp``: straight-line ions with
    a temperature gradient add ``eta_i U G(xi - U)`` to the ion term.  The leading orders cancel at
    large ``|zeta|``, where ``G = -sum_{n>=1} n a_n zeta^-(2n+1)`` with ``a_n = (2n - 1)!! / 2^n`` is
    used (the same region as the asymptotic form of ``one_plus_zeta_Z``).
    """
    z = complex(zeta)
    if abs(z) > 26.0 and (z.imag >= 0.0 or (z.real * z.real - z.imag * z.imag) > 60.0):
        u = 1.0 / (z * z)
        a_n, term, total = 0.5, u / z, 0.0j                      # n = 1: a_1 = 1/2, zeta^-3
        for n in range(1, 10):
            total -= n * a_n * term
            a_n *= 0.5 * (2 * n + 1)
            term *= u
        return total
    return z * complex(one_plus_zeta_Z(z)) - 0.5j * _SQRT_PI * complex(wofz(z))


def ion_term(p: LayerParams, b: float, w: complex) -> complex:
    """Ion part of D_yy divided by ``2 sigma / b^2`` (unmagnetised, uniform T_i: ``tau [1 + xi Z(xi)]``)."""
    w = complex(w)
    if p.ions == "unmagnetised":
        xi = w * math.sqrt(p.tau) / b
        if p.eta_i == 0.0:
            return p.tau * complex(one_plus_zeta_Z(xi))
        return p.tau * (complex(one_plus_zeta_Z(xi)) + p.eta_i * p.u * straight_eta_term(xi - p.u))
    if p.ions != "magnetised":
        raise ValueError(f"unknown ion model {p.ions!r}")
    w_e = p.k_ve(b)
    b_i = b * math.sqrt(p.mass_ratio / p.tau)
    w_bi = -w_e * p.eps_b_over_eps_n if p.ion_grad_b else 0.0
    if p.eta_i == 0.0:
        return p.tau * (1.0 - w * ion_tables(b_i, p.ion_panels).sum_k(w - w_e, p.omega_ci, w_bi))
    k_vt = p.eta_i * w_e                                         # numerator omega + eta_i k V_E (s - 1)
    return p.tau * (1.0 - ion_tables(b_i, p.ion_panels).sum_k_weighted(w - w_e, p.omega_ci, w_bi, w - k_vt, k_vt))


# ----------------------------------------------------------------------------------------------
# dispersion function and searches
# ----------------------------------------------------------------------------------------------

def dispersion(p: LayerParams, b: float, w: complex) -> complex:
    """Davidson et al. 1977, Eq. (48), divided by ``2 sigma / b^2``; zero at an eigenfrequency."""
    phi1, phi2, phi3 = electron_phis(p, b, w)
    em = 2.0 * p.beta_e / (b * b) if p.em else 0.0
    return (b * b / (2.0 * p.sigma) + ion_term(p, b, w) + 1.0 - phi3) * (1.0 + em * phi1) + em * phi2 * phi2


def lower_hybrid(p: LayerParams) -> float:
    """Omega_lh = omega_pi / sqrt(1 + sigma) in units of omega_lh0."""
    return math.sqrt(p.sigma / (1.0 + p.sigma))


def cold_electron_growth(p: LayerParams, b: float) -> tuple[float, float]:
    """(omega_r, gamma) of Davidson Eqs. (57), (58): T_e << T_i, V_E < v_i; units of omega_lh0."""
    k_vi = b / math.sqrt(p.tau)
    k_vdi = -p.k_ve(b)
    km2 = 2.0 * (1.0 + 0.5 * p.beta_i) * lower_hybrid(p) ** 2      # (k_M v_i)^2
    q = k_vi * k_vi / km2                                           # k^2 / k_M^2
    w_r = -k_vdi * q / (1.0 + q)
    gamma = math.sqrt(math.pi) / (1.0 + 0.5 * p.beta_i) * k_vdi ** 2 / k_vi * (1.0 / (1.0 + q)) ** 3 * q
    return w_r, gamma


def _below_axis_spacing(p: LayerParams, w_e: float) -> tuple[float, float] | None:
    """Vertical sample spacing needed below the real axis, as ``(0, spacing)`` for ``find_zeros_in_box``.

    The continued grad-B terms carry ``exp(-s0)`` with ``s0 = (omega - ...) / w_b``, which turns once per
    ``2 pi |w_b|`` of ``Im(omega)``; ``w_b`` is ``k V_E tau eps_B`` for electrons and ``k V_E eps_B`` for
    magnetised ions.  An eighth of the shorter period keeps the first phase steps under a quarter turn.
    At ``tau beta`` of order 0.1 and above this is coarser than the default and changes nothing.
    """
    scales = []
    if p.grad_b:
        scales.append(abs(w_e * p.tau * p.eps_b_over_eps_n))
    if p.ions == "magnetised" and p.ion_grad_b:
        scales.append(abs(w_e * p.eps_b_over_eps_n))
    scales = [x for x in scales if x > 0.0]
    if not scales:
        return None
    return 0.0, 2.0 * math.pi * min(scales) / 8.0


def fastest_root(p: LayerParams, b: float, *, gamma_lo: float | None = None, gamma_hi: float | None = None,
                 h_bottom: float | None = None,
                 re_span: tuple[float, float] | None = None) -> tuple[complex | None, bool, int]:
    """Root of largest growth rate with ``0 < Re(omega) < k V_E``, unmagnetised ions.

    Returns ``(omega, complete, n_roots)``; ``omega`` is ``None`` when the search rectangle holds no
    root.  The rectangle reaches below the real axis (the function is continued), so weakly damped
    roots are returned too.  For magnetised ions use :func:`magnetised_roots`.

    ``re_span = (lo, hi)`` in units of ``k V_E`` replaces the range of ``Re(omega)`` (needed with an
    ion temperature gradient outside ``0 <= eta_i <= 2``).  A span that crosses ``k V_E`` is searched
    as two rectangles, because the electron grad-B cut hangs down from there.
    """
    from .rootfind import find_zeros_in_box

    if p.ions != "unmagnetised":
        res = magnetised_roots(p, b, gamma_hi=gamma_hi, re_span=re_span)
        return res.omega, res.complete, len(res.roots)
    w_e = p.k_ve(b)
    f = lambda z: dispersion(p, b, z)   # noqa: E731
    lo = -0.05 * w_e if gamma_lo is None else gamma_lo
    hi = max(1.5 * w_e, 0.5) if gamma_hi is None else gamma_hi
    hb = w_e / 96.0 if h_bottom is None else h_bottom
    below = _below_axis_spacing(p, w_e)
    if re_span is None:
        res = find_zeros_in_box(f, -0.02 * w_e, 0.999 * w_e, lo, hi, h_bottom=hb, h_side_below=below)
        zeros = list(res.roots)
        complete = bool(res.complete)
    else:
        zeros, complete = [], True
        x0, x1 = re_span[0] * w_e, re_span[1] * w_e
        for a, c in ((x0, min(x1, 0.999 * w_e)), (max(x0, 1.001 * w_e), x1)):
            if c - a > 0.0:
                res = find_zeros_in_box(f, a, c, lo, hi, h_bottom=hb, h_side_below=below)
                zeros += list(res.roots)
                complete = complete and bool(res.complete)
    if not zeros:
        return None, complete, 0
    best = max(zeros, key=lambda z: z.imag)
    return complex(best), complete, len(zeros)


@dataclass(frozen=True)
class MagnetisedSearch:
    omega: complex | None            # growing root of largest growth rate, None if none was found
    roots: tuple[complex, ...]       # every growing root found (deduplicated)
    complete: bool                   # every rectangle searched reported a complete inventory
    n_evals: int
    deep: bool                       # the near-axis stage ran
    floor: float                     # growth rate below which a root next to a harmonic can be missed


def magnetised_roots(p: LayerParams, b: float, *, gamma_hi: float | None = None,
                     stage_floors: tuple[float, ...] = (0.3, 0.03), harmonic_floor: float = 5e-4,
                     deep: bool = True, re_span: tuple[float, float] | None = None) -> MagnetisedSearch:
    """Growing roots with ``0 < Re(omega) < k V_E`` for magnetised ions.  Floors in units of Omega_i.

    Stages from the top down: a rectangle above each of ``stage_floors`` in turn; the search stops at
    the first stage that holds a root (the fastest mode is then known; slower ones below that stage
    are not listed).  If none does and ``deep`` is set, the near-axis stage runs.  With the ion grad-B
    drift on, the dispersion function continues analytically across the real axis everywhere except
    on vertical cuts hanging down from the cyclotron harmonics ``omega = k V_E - m Omega_i``, so strips
    between the harmonics straddle the real axis and find roots of any growth rate, however small; a
    small rectangle above each harmonic covers the rest down to ``harmonic_floor``.  With the grad-B
    drift off the harmonics are poles on the real axis and the near-axis stage is one rectangle down
    to ``harmonic_floor``.

    ``re_span = (lo, hi)`` in units of ``k V_E`` replaces the range of ``Re(omega)`` (needed with an
    ion temperature gradient outside ``0 <= eta_i <= 2``); it may reach above ``k V_E``.
    """
    from .rootfind import find_zeros_in_box

    if p.ions != "magnetised":
        raise ValueError("magnetised_roots needs ions='magnetised'")
    om = p.omega_ci
    w_e = p.k_ve(b)
    f = lambda z: dispersion(p, b, z)   # noqa: E731
    re_lo, re_hi = -0.02 * w_e, 0.9995 * w_e
    if re_span is not None:
        re_lo, re_hi = re_span[0] * w_e, re_span[1] * w_e
    found: list[complex] = []
    complete = True
    n_evals = 0
    below = _below_axis_spacing(p, w_e)

    def search(x0: float, x1: float, y0: float, y1: float, hb: float, keep: bool = True) -> bool:
        nonlocal complete, n_evals
        if x1 - x0 <= 0.0 or y1 - y0 <= 0.0:
            return True
        res = find_zeros_in_box(f, x0, x1, y0, y1, h_bottom=hb, h_side_below=below)
        n_evals += res.n_evals
        for z in res.roots:
            if z.imag > 0.0 and all(abs(z - q) > 1e-6 * om for q in found):
                found.append(complex(z))
        if keep:
            complete = complete and bool(res.complete)
        return bool(res.complete)

    top = max(0.6 * w_e, 3.0 * om) if gamma_hi is None else gamma_hi
    floor = float("inf")
    for fl in stage_floors:
        y0 = fl * om
        if y0 >= top:
            continue
        search(re_lo, re_hi, y0, top, y0)
        floor = fl
        top = 1.5 * y0                                   # the next stage overlaps this one
        if found:
            break
    ran_deep = False
    if deep and not found:
        ran_deep = True
        floor = harmonic_floor
        d = harmonic_floor * om
        w_bi = -w_e * p.eps_b_over_eps_n if p.ion_grad_b else 0.0
        if w_bi == 0.0:
            search(re_lo, re_hi, d, top, d)
        else:
            eps = 0.01 * om
            m_lo = 0 if re_span is None else min(0, -int((re_hi - w_e) / om) - 1)   # harmonics above k V_E too
            m_hi = int(w_e / om) + 2 if re_span is None else max(int((w_e - re_lo) / om) + 2, 1)
            marks = sorted(w_e - m * om for m in range(m_lo, m_hi) if w_e - m * om > re_lo)
            left = re_lo                                   # the last mark is k V_E itself
            for h in marks:
                right = min(h - eps, re_hi)
                ok = False
                for depth in (0.02 * om, 0.012 * om):      # a damped root on the edge spoils a strip: move it
                    ok = search(left, right, -depth, top, 0.5 * depth, keep=False)
                    if ok:
                        break
                if not ok:                                 # rigorous but slower: stay above the axis
                    search(left, right, d, top, d)
                search(max(h - 1.5 * eps, re_lo), min(h + 1.5 * eps, re_hi), d, top, d)
                left = h + eps
    best = max(found, key=lambda z: z.imag) if found else None
    return MagnetisedSearch(best, tuple(found), complete, n_evals, ran_deep, floor)


def with_(p: LayerParams, **kw) -> LayerParams:
    return replace(p, **kw)
