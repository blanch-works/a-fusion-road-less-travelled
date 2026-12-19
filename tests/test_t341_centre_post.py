"""T-341 Stage 1 checks: Hill form, current and pressure integrals, q integration, Spitzer and column power."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t341_centre_post as C  # noqa: E402


def test_hill_matches_t331():
    import t331_hill_spin as H
    x = np.random.default_rng(1).uniform([-1, -1, -5], [1, 1, 5], (500, 3))
    r = np.hypot(x[:, 0], x[:, 1])
    br, bz = C.hill(r, x[:, 2], 3., 1., 5.)
    ref = H.bfield(x)
    assert np.abs(bz-ref[:, 2]).max() < 1e-12 and np.abs(br*x[:, 1]/r-ref[:, 1]).max() < 1e-12


def test_current_matches_t330():
    assert abs(C.i_phi(3.5, 1.425, 7.125)/1e6-53.5) < .1


def test_pressure_peak_is_near_field_pressure():
    B0, a, c = 3.5, 1., 5.
    pmax = B0**2/(2*C.MU0)*(4/a**2+1/c**2)*a*a/4
    assert abs(pmax/(B0**2/(2*C.MU0))-(1+a*a/(4*c*c))) < 1e-12
    assert abs(C.p_mean(B0, a, c)/pmax-16/35) < 1e-12


def test_q_linear_converged_and_zero():
    q1, L1 = C.q_field_line(3.5, 1., 5., 1e6, n=4000)
    q2, L2 = C.q_field_line(3.5, 1., 5., 1e6, n=8000)
    assert abs(q1/q2-1) < 1e-3 and abs(L1/L2-1) < 1e-3
    assert C.q_field_line(3.5, 1., 5., 0.)[0] == 0
    assert abs(C.q_field_line(3.5, 1., 5., 3e6, n=4000)[0]/(3*q1)-1) < 1e-12


def test_q_matches_contour_quadrature():
    # q = mu0 I/(4 pi^2) * closed integral of dl/(r^2 B_p) on r^2(1-h) = a^2/8, by a parametrised contour
    B0, a, c, Ie = 3.5, 1., 5., 1e6
    th = np.linspace(0, 2*math.pi, 200001)
    # on the surface, solve r^2 for each z from r^2 - r^4/a^2 - r^2 z^2/c^2 = a^2/8 is awkward; use polar about the null
    rn = a/math.sqrt(2)
    pts = []
    for t in th[:-1]:
        lo, hi = 0., 3.
        for _ in range(80):
            m = (lo+hi)/2
            r, z = rn+m*math.cos(t)*a/2, m*math.sin(t)*c/2
            val = r*r*(1-r*r/a**2-z*z/c**2)
            if val > a*a/8:
                lo = m
            else:
                hi = m
        pts.append((rn+lo*math.cos(t)*a/2, lo*math.sin(t)*c/2))
    p = np.array(pts+[pts[0]])
    mid = (p[1:]+p[:-1])/2
    dl = np.linalg.norm(np.diff(p, axis=0), axis=1)
    br, bz = C.hill(mid[:, 0], mid[:, 1], B0, a, c)
    q = C.MU0*Ie/(4*math.pi**2)*np.sum(dl/(mid[:, 0]**2*np.hypot(br, bz)))
    assert abs(q/C.q_field_line(B0, a, c, Ie, n=8000)[0]-1) < 1e-3


def test_spitzer_value():
    # 1 keV, lnL taken from the formula; check the NRL parallel value scaling
    n = 1e20
    eta = C.eta_par(n, 1.)
    lnl = C.coulomb_log(n, 1.)
    assert abs(eta-1.03e-4*C.ZEFF*lnl/1e3**1.5/1.96) < 1e-20
    assert 14 < lnl < 16 and 2e-8 < eta < 4e-8


def test_ie_max_inverts_column_power():
    h = C.HOSTS["1m_3.5T"]
    I = C.ie_max(h, .05, 1., 77., 31e6)
    assert I > 0
    assert abs(C.column(I, h, .05, 1., 77.)["P_total"]/31e6-1) < 1e-9
