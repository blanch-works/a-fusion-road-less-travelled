"""T-139 kernel tests: local dispersion relation of the flute drift family (src/opentrap/disp_lhd.py).

Gates G1 to G5 with the tolerances of notes/t139_prediction.md, the electron resonant integrals against brute-force
quadrature, continuity of the continued functions across the real axis, and the magnetised-ion checks and
regression values the director measured before the scan (T-139).
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ive, jv

from opentrap import disp_lhd as L
from opentrap.rootfind import find_zeros_in_box

M_H = 1836.0
SIG_DHG = 2.0e5 / M_H          # omega_pi^2 / Omega_i^2 = 2e5 (Drake, Huba & Gladd 1983 Fig. 1)


# ------------------------------------------------------------------------------------------------ electron integrals
def _g_ref(b: float, s: float) -> tuple[float, float, float]:
    x = b * math.sqrt(s)
    j0, j1 = jv(0, x), jv(1, x)
    return s * j1 * j1, -math.sqrt(s) * j0 * j1, j0 * j0


def _phis_brute(p: L.LayerParams, b: float, w: complex) -> list[complex]:
    """int_0^inf exp(-s) G_j(s) (a0 + a1 s) / (wp - w_b s) ds by adaptive quadrature (Im w > 0 only)."""
    w_e = p.k_ve(b)
    wp = w - w_e
    k_vn = p.tau * w_e
    k_vt = p.eta_e * k_vn
    a0, a1 = wp - k_vn + k_vt, -k_vt
    w_b = w_e * p.tau * p.eps_b_over_eps_n
    s0 = wp / w_b
    out = []
    for j in range(3):
        def f(s, part):
            v = math.exp(-s) * _g_ref(b, s)[j] * (a0 + a1 * s) / (wp - w_b * s)
            return v.real if part == 0 else v.imag
        pts = [max(s0.real, 0.0)] if 0.0 < s0.real < 60.0 else None
        re = quad(f, 0.0, 60.0, args=(0,), limit=800, epsabs=1e-13, epsrel=1e-12, points=pts)[0]
        im = quad(f, 0.0, 60.0, args=(1,), limit=800, epsabs=1e-13, epsrel=1e-12, points=pts)[0]
        out.append(complex(re, im))
    return out


@pytest.mark.parametrize("b,w_frac,g_frac", [(0.7, 0.4, 0.3), (1.7, 0.5, 0.05), (1.7, 0.8, 0.6), (3.0, 0.3, 0.02),
                                             (1.2, 1.4, 0.2)])
def test_electron_integrals_against_quadrature(b, w_frac, g_frac):
    p = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=0.5, sigma=125.0, mass_ratio=M_H, eta_e=0.5)
    w_e = p.k_ve(b)
    w = complex(w_frac * w_e, g_frac * w_e)
    got = L.electron_phis(p, b, w)
    ref = _phis_brute(p, b, w)
    for g, r in zip(got, ref):
        assert abs(g - r) <= 1e-8 * max(1.0, abs(r)), (b, w, g, r)


def test_both_evaluation_routes_used():
    """The cases above straddle the switch between direct quadrature and subtraction (|Im s0| = 0.75)."""
    p = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=0.5, sigma=125.0, mass_ratio=M_H, eta_e=0.5)
    dists = []
    for b, wf, gf in [(0.7, 0.4, 0.3), (1.7, 0.5, 0.05), (1.7, 0.8, 0.6), (3.0, 0.3, 0.02), (1.2, 1.4, 0.2)]:
        w_e = p.k_ve(b)
        w_b = w_e * p.tau * p.eps_b_over_eps_n
        s0 = complex(wf * w_e - w_e, gf * w_e) / w_b
        dists.append(abs(s0.imag) if s0.real > 0 else abs(s0))
    assert min(dists) < L._DIRECT_DIST < max(dists)


# ------------------------------------------------------------------------------------------------ continuation
@pytest.mark.parametrize("ions", ["unmagnetised", "magnetised"])
def test_continuous_across_real_axis(ions):
    p = L.LayerParams(drift=0.5, tau=1.0, beta_i=0.5, sigma=100.0, mass_ratio=M_H, eta_e=0.3, ions=ions)
    b = 1.3
    w_e = p.k_ve(b)
    eps = 1e-9
    for frac in (0.05, 0.23, 0.5, 0.77, 0.95):
        x = frac * w_e
        if ions == "magnetised":                        # stay off the cuts below the harmonics
            m = round((w_e - x) / p.omega_ci)
            if abs(w_e - m * p.omega_ci - x) < 0.05 * p.omega_ci:
                x += 0.1 * p.omega_ci
        up, dn = complex(x, eps), complex(x, -eps)
        if ions == "unmagnetised":
            for a, c in zip(L.electron_phis(p, b, up), L.electron_phis(p, b, dn)):
                assert abs(a - c) <= 1e-6 * abs(a), (x, a, c)
        a, c = L.dispersion(p, b, up), L.dispersion(p, b, dn)
        assert abs(a - c) <= 1e-6 * max(abs(a), 1e-3), (x, a, c)


# ------------------------------------------------------------------------------------------------ G1
def _peak(p: L.LayerParams, bs) -> tuple[float, float]:
    g = []
    for b in bs:
        w, ok, _ = L.fastest_root(p, b)
        assert ok
        g.append(-np.inf if w is None else w.imag)
    i = int(np.argmax(g))
    return g[i], float(bs[i])


def test_g1_davidson_fig3():
    """V_E/v_i = 1, tau 1, m_i/m_e 1836, sigma 125, beta_i 0.5: peak 0.18 +- 0.02 at b 1.7 +- 0.2 (all on);
    0.31 +- 0.03 with the grad-B drift and the electromagnetic term off.  Units of omega_lh."""
    p = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=0.5, sigma=125.0, mass_ratio=M_H)
    bs = np.arange(1.0, 2.55, 0.05)
    g, b = _peak(p, bs)
    g /= L.lower_hybrid(p)
    assert abs(g - 0.18) <= 0.02 and abs(b - 1.7) <= 0.2, (g, b)
    g2, _ = _peak(L.with_(p, em=False, grad_b=False), bs)
    g2 /= L.lower_hybrid(p)
    assert abs(g2 - 0.31) <= 0.03, g2


# ------------------------------------------------------------------------------------------------ G2
def test_g2_cold_electron_limit():
    """tau 0.01, V_E/v_i 0.3, beta_i 0.5: gamma within 5 % of Davidson Eq. (58) across the peak (k = k_M).

    "Across the peak" is taken as 0.7 to 1.4 k_M, where Eq. (58) is above 0.78 of its maximum.  Measured: -4.0 %
    at 0.7 k_M, -2.6 % at k_M, -2.2 % at 1.4 k_M (and -6.6 % at 0.5 k_M, -2.4 % at 2 k_M, outside the range)."""
    p = L.LayerParams(drift=0.3 * math.sqrt(2.0), tau=0.01, beta_i=0.5, sigma=125.0, mass_ratio=M_H)
    b_m = math.sqrt(p.tau * 2.0 * (1.0 + 0.5 * p.beta_i)) * L.lower_hybrid(p)
    for f in (0.7, 0.85, 1.0, 1.2, 1.4):
        w, ok, _ = L.fastest_root(p, f * b_m)
        _, g_an = L.cold_electron_growth(p, f * b_m)
        assert ok and w is not None
        assert abs(w.imag / g_an - 1.0) <= 0.05, (f, w.imag, g_an)


# ------------------------------------------------------------------------------------------------ G3
def test_g3_drake_huba_gladd_peaks():
    """Hydrogen, tau 1, V_E/v_i 1, omega_pi^2/Omega_i^2 2e5: peak gamma/Omega_i 13.3 (beta 0), 7.4 (beta 1), 10 %."""
    rt = math.sqrt(M_H)
    bs = np.geomspace(0.8, 3.2, 25)
    for beta_i, target in ((0.0, 13.3), (0.5, 7.4)):
        p = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=beta_i, sigma=SIG_DHG, mass_ratio=M_H)
        g, _ = _peak(p, bs)
        assert abs(g * rt / target - 1.0) <= 0.10, (beta_i, g * rt)


def _small_root(p: L.LayerParams, b: float):
    w_e = p.k_ve(b)
    res = find_zeros_in_box(lambda z: L.dispersion(p, b, z), -0.02 * w_e, 0.05 * w_e, -0.01 * w_e, 0.02 * w_e,
                            h_bottom=w_e / 2000.0)
    assert res.complete and len(res.roots) == 1, (b, res.roots)
    return complex(res.roots[0])


def test_g3_beta2_residual_band():
    """beta 2.0: residual long-wavelength band, peak gamma/Omega_i 9e-5 within a factor 3, stable above it."""
    rt = math.sqrt(M_H)
    p = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=1.0, sigma=SIG_DHG, mass_ratio=M_H)
    g = {b: _small_root(p, b).imag * rt for b in (0.08, 0.11, 0.14, 0.17, 0.19, 0.22, 0.3)}
    peak = max(g.values())
    assert 9e-5 / 3.0 <= peak <= 9e-5 * 3.0, g
    assert g[0.22] < 0.0 and g[0.3] < 0.0, g
    assert all(v > 0.0 for b, v in g.items() if b <= 0.19), g


# ------------------------------------------------------------------------------------------------ G4
@pytest.mark.parametrize("beta_i", [0.0, 1.0])
def test_g4_long_wavelength_marginal_solution(beta_i):
    """omega -> omega_*i as k -> 0 (DHG Eq. 7).  In this frame (ions carry no current, V_E = -V_di) that is
    omega / (k V_E) -> 0: the small-k root's frequency relative to k V_E falls like k^2."""
    p = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=beta_i, sigma=SIG_DHG, mass_ratio=M_H)
    rel = {b: abs(_small_root(p, b)) / p.k_ve(b) for b in (0.01, 0.02, 0.05)}
    assert rel[0.01] < rel[0.02] < rel[0.05], rel
    assert rel[0.01] < 1e-4, rel
    assert 1.7 <= math.log(rel[0.02] / rel[0.01]) / math.log(2.0) <= 2.3, rel


# ------------------------------------------------------------------------------------------------ G5
def test_g5_beta_to_zero_closed_form():
    """beta -> 0: the grad-B integral Phi3 tends to (1 - tau k V_E / (omega - k V_E)) exp(-b^2/2) I0(b^2/2), and the
    full electromagnetic relation tends to the electrostatic lower-hybrid-drift relation."""
    for b, w in ((1.3, 0.4 + 0.2j), (0.6, 0.05 + 0.01j), (2.5, 1.2 + 0.05j)):
        p0 = L.LayerParams(drift=math.sqrt(2.0), tau=1.0, beta_i=1e-9, sigma=125.0, mass_ratio=M_H)
        w_e = p0.k_ve(b)
        closed = (1.0 - p0.tau * w_e / (w - w_e)) * ive(0, 0.5 * b * b)
        phi3 = L.electron_phis(p0, b, w)[2]
        assert abs(phi3 - closed) <= 1e-6 * abs(closed), (b, phi3, closed)
        phi3_off = L.electron_phis(L.with_(p0, grad_b=False, em=False), b, w)[2]
        assert abs(phi3_off - closed) <= 1e-10 * abs(closed)
        es = b * b / (2.0 * p0.sigma) + L.ion_term(p0, b, w) + 1.0 - closed
        assert abs(L.dispersion(p0, b, w) - es) <= 1e-6 * max(abs(es), 1.0), b


# ------------------------------------------------------------------------------------------------ model (b)
@pytest.mark.parametrize("b_i", [5.0, 30.0, 80.0])
def test_ion_tables_quadrature_error(b_i):
    assert L.IonHarmonics(b_i).quad_err < 1e-10


def _pu():
    return L.LayerParams(drift=0.5, tau=1.0, beta_i=0.5, sigma=100.0, mass_ratio=M_H)


def test_ion_grad_b_limit():
    pm = L.with_(_pu(), ions="magnetised", beta_i=1e-6)
    b = 1.0
    w = 0.5 * pm.k_ve(b) + 0.3j * pm.omega_ci
    on = L.ion_term(pm, b, w)
    off = L.ion_term(L.with_(pm, ion_grad_b=False), b, w)
    assert abs(on - off) <= 1e-5 * abs(off), (on, off)


def test_ion_panels_converged():
    pm1 = L.with_(_pu(), ions="magnetised")
    pm2 = L.with_(pm1, ion_panels=2.0)
    b = 1.0
    w_e, om = pm1.k_ve(b), pm1.omega_ci
    rng = np.random.default_rng(1)
    for _ in range(20):
        w = complex(rng.uniform(0.01, 0.99) * w_e, rng.choice([-1, 1]) * 10 ** rng.uniform(-6, 0.5) * om)
        a, c = L.ion_term(pm1, b, w), L.ion_term(pm2, b, w)
        assert abs(a - c) <= 1e-8 * abs(a), (w, a, c)


@pytest.mark.parametrize("drift,lo,hi", [(0.07, 0.010, 0.018), (0.2, 0.035, 0.055)])
def test_magnetised_against_straight_line_ions(drift, lo, hi):
    """At growth 6 Omega_i the harmonic sum differs from straight-line ions by the known first-order term."""
    q = L.with_(_pu(), drift=drift)
    qm = L.with_(q, ions="magnetised", ion_grad_b=False)
    b = 1.0
    w = 0.5 * q.k_ve(b) + 6.0j * q.omega_ci
    a, m = L.ion_term(q, b, w), L.ion_term(qm, b, w)
    rel = abs(a - m) / abs(a)
    assert lo <= rel <= hi, rel


def _best_over_om(r: L.MagnetisedSearch, om: float):
    return None if r.omega is None else r.omega / om


def test_magnetised_regression_shell_k35():
    p = L.LayerParams(drift=0.101, tau=1.0, beta_i=0.5, sigma=2.0, ions="magnetised")
    om = p.omega_ci
    r = L.magnetised_roots(p, 0.5, harmonic_floor=1e-4)
    assert r.complete and len(r.roots) == 1
    assert abs(_best_over_om(r, om) - (0.2304 + 0.024701j)) <= 1e-4
    r = L.magnetised_roots(p, 0.3, harmonic_floor=1e-4)
    assert r.complete and len(r.roots) == 1
    assert abs(_best_over_om(r, om) - (0.0571 + 0.001557j)) <= 1e-4


def test_magnetised_regression_beta0():
    p = L.LayerParams(drift=0.05, tau=1.0, beta_i=0.0, sigma=100.0, ions="magnetised")
    r = L.magnetised_roots(p, 1.0)
    assert r.complete and r.omega is not None
    assert abs(_best_over_om(r, p.omega_ci) - (1.1345 + 0.089565j)) <= 1e-4
    r = L.magnetised_roots(L.with_(p, drift=0.03), 1.0)
    assert r.complete and r.omega is None and r.deep


def test_cold_electron_point_keeps_its_root_below_axis_oscillation():
    """T-151: at tau 0.194, beta 0.04 the continued electron term turns once per 0.024 k V_E of Im(omega)
    below the real axis; the side sampling matched that period at this wavenumber and the search returned
    a complete inventory with no root.  The growing root is 1.7137 Omega_i (Muller, residual 5e-17)."""
    p = L.LayerParams(drift=0.729, tau=0.194, beta_i=0.04 / 1.194, sigma=16.5, ions="unmagnetised")
    for b, gamma in ((0.27435743110038047, 1.713663523508679),):
        w, complete, n = L.fastest_root(p, b)
        assert complete and w is not None and n >= 1
        assert abs(w.imag / p.omega_ci - gamma) < 1e-6
    for k_rho_e in (0.190, 0.192, 0.196, 0.198):          # the hole and its neighbours: one smooth curve
        w, complete, _ = L.fastest_root(p, k_rho_e * math.sqrt(2.0))
        assert complete and w is not None and 1.6 < w.imag / p.omega_ci < 1.85
