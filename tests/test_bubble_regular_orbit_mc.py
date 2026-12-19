"""Acceptance tests for scripts/bubble_regular_orbit_mc.py (T-136).

T0  the boundary-layer table: I_1 = eps s^(5/4) h(sin alpha) equals the specified integral in (s, sin alpha).
T1  kick: d<mu>/dt = -nu_d <mu> within 3 % over one deflection time, no loss.
T2  invariant measure: from alpha = 0, mu = 0.5, after 5 deflection times mu is uniform and alpha has density
    proportional to cos^2(alpha); a wrong position-sampling law (r uniform on (b, 1)) is caught by the same check.
T3  cone benchmark: loss if abs(mu) > mu_c; the asymptotic decay rate equals the lowest eigenvalue of
    -(1/2) d/dmu (1 - mu^2) d/dmu on (-mu_c, mu_c), zero at the ends, within 5 % (R = 10 and 100).
T4  convergence (halving eta changes the regular decay time by less than 5 %) is slow: it runs once in the main
    script (unit regular|200|4|1|0.0005) and is checked here only from findings/bubble_regular_orbit_mc.json when that
    file exists.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import bubble_regular_orbit_mc as m  # noqa: E402

FAST_ETA = 1e-2


def test_T0_layer_table_matches_direct_integral():
    assert abs(m.h_direct(1.0) - m.H1) < 1e-4
    for s in (0.05, 0.3, 0.77, 1.0):
        for x in (-0.95, -0.3, 0.0, 0.42, 0.9, 0.999):
            direct = m.i1_direct(s, x, 1 / 200)
            table = (1 / 200) * s ** 1.25 * float(m.h_interp(x))
            assert abs(table - direct) <= 2e-4 * abs(direct) + 1e-12, (s, x, direct, table)
    # I_0 limits (Kotelnikov eq. 117): s/pi through the axis, 0 at grazing
    s = np.array([0.8, 0.8, 0.8])
    p = np.array([0.0, 0.8, -0.8])
    i0 = m.invariant_I(s, p, 1 / 200, k1=0.0)
    assert abs(i0[0] - 0.8 / math.pi) < 1e-12 and abs(i0[1]) < 1e-12 and abs(i0[2]) < 1e-12


def test_T1_kick_mu_relaxation():
    n = 40000
    rng = np.random.default_rng(3)
    mu0 = np.full(n, 0.9)
    s0 = np.sqrt(1 - mu0 ** 2)
    p0 = s0 * (2 * rng.random(n) - 1) * np.sqrt(rng.random(n))
    res = m.evolve("none", n, 11, init=(mu0, p0), eta=FAST_ETA, t_max=1.0, window=1.0)
    assert not np.any(np.isfinite(res["tloss"]))
    # each ion's clock is within one step past 1; compare with mu0 exp(-clock) ion by ion
    clock_end = res["clock"]
    assert clock_end.min() >= 1.0 and clock_end.max() < 1.0 + FAST_ETA
    expected = float(np.mean(mu0 * np.exp(-clock_end)))
    got = float(res["mu"].mean())
    assert abs(got / expected - 1) < 0.03, (got, expected)


def _alpha_mu_after(law, n=20000, seed=5):
    mu0 = np.full(n, 0.5)
    p0 = np.zeros(n)
    res = m.evolve("none", n, seed, init=(mu0, p0), eta=FAST_ETA, t_max=5.0, window=5.0, law=law)
    mu, p, s = res["mu"], res["p"], res["s"]
    alpha = np.arcsin(np.clip(p / s, -1, 1))
    return mu, alpha


def _chi2_alpha(alpha, nb=12):
    edges = np.linspace(-math.pi / 2, math.pi / 2, nb + 1)
    obs = np.histogram(alpha, bins=edges)[0]
    # integral of cos^2 over each bin, normalised
    cdf = lambda a: (a + np.sin(a) * np.cos(a)) / math.pi + 0.5  # noqa: E731
    exp = np.diff(cdf(edges)) * alpha.size
    return float(np.sum((obs - exp) ** 2 / exp)), nb - 1


def test_T2_invariant_measure():
    from scipy.stats import chi2, kstest
    mu, alpha = _alpha_mu_after("chord")
    assert kstest(mu, "uniform", args=(-1, 2)).pvalue > 1e-3
    c2, dof = _chi2_alpha(alpha)
    assert chi2.sf(c2, dof) > 1e-3, c2
    assert abs(np.mean(np.sin(alpha) ** 2) - 0.25) < 0.01
    assert abs(np.mean(np.abs(np.sin(alpha))) - 4 / (3 * math.pi)) < 0.01
    # the wrong position law must be caught by the same chi-square
    _, alpha_bad = _alpha_mu_after("radius", seed=6)
    c2b, _ = _chi2_alpha(alpha_bad)
    assert chi2.sf(c2b, dof) < 1e-6, c2b


@pytest.mark.parametrize("R", [10, 100])
def test_T3_cone_benchmark(R):
    mu_c = math.sqrt(1 - 1 / R)
    lam = m.cone_eigenvalue(mu_c)
    res = m.evolve("cone", 12000, 21 + R, mu_c=mu_c, eta=2e-3, t_max=60.0, window=4.0)
    tau = m.survival_fit(res["tloss"], res["t_end"])
    assert abs(tau * lam - 1) < 0.05, (R, tau, 1 / lam)


def test_cone_eigenvalue_against_legendre():
    """The finite-difference eigenvalue against the even Legendre solution: P_nu(mu_c) + P_nu(-mu_c) = 0 gives
    lambda = nu (nu + 1) / 2."""
    from scipy.optimize import brentq
    from scipy.special import lpmv
    mu_c = math.sqrt(1 - 1 / 10)
    nu = brentq(lambda v: lpmv(0, v, mu_c) + lpmv(0, v, -mu_c), 0.05, 0.9)
    assert abs(m.cone_eigenvalue(mu_c) - nu * (nu + 1) / 2) < 1e-4 * nu * (nu + 1)


def test_T4_convergence_from_main_run():
    path = ROOT / "findings" / "bubble_regular_orbit_mc.json"
    if not path.exists():
        pytest.skip("main run not done yet")
    conv = json.loads(path.read_text(encoding="utf-8"))["results"].get("convergence_T4")
    if not conv:
        pytest.skip("convergence unit not finished")
    assert abs(conv["rel_change"]) < 0.05, conv
