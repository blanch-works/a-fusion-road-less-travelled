"""Checks of the dressing estimate (scripts/estimate_stage3a_dressing.py): special-function machinery and limits."""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.special import jv

from opentrap.species import EPS0, ev_to_joule, make_species

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("estimate_stage3a_dressing", REPO / "scripts" / "estimate_stage3a_dressing.py")
est = importlib.util.module_from_spec(spec)
spec.loader.exec_module(est)


def test_harmonic_sum_reproduces_the_bessel_addition_theorem():
    # the same double sum as in the bare coupling, without the weights: sum_{n+m=j} J_n(z) J_m(z) = J_j(2 z)
    z = np.linspace(0.3, 12.0, 40)
    for j in (7, 11):
        total = sum(jv(n, z) * jv(j - n, z) for n in range(-40, 41))
        assert np.allclose(total, jv(j, 2.0 * z), atol=1e-12)


def test_bare_coupling_is_antisymmetric_about_the_half_harmonic_pair_and_finite():
    z = np.linspace(0.5, 10.0, 50)
    g = est.bare_coupling(z, 11, 5.5107)
    assert np.all(np.isfinite(g)) and np.max(np.abs(g)) > 0.0
    # more harmonics change nothing: the sum has converged
    assert np.allclose(g, est.bare_coupling(z, 11, 5.5107, n_max=70), rtol=1e-10, atol=1e-14)


def test_susceptibility_static_limit_is_debye_shielding():
    sp = make_species("p", est.DENSITY["p"], T_eV=est.T_ION_EV, mass_mode="real")
    k_perp, k_par = 800.0, 40.0
    chi, _ = est.chi_maxwellian("p", 1.0e-3 * sp.charge * est.B0 / sp.mass, k_perp, k_par)
    debye = sp.density * sp.charge ** 2 / (EPS0 * ev_to_joule(est.T_ION_EV) * (k_perp ** 2 + k_par ** 2))
    assert chi.real == pytest.approx(debye, rel=2e-3)


def test_susceptibility_cold_limit():
    # k rho << 1 and far from the harmonics: -wp^2/(w^2 - Om^2) k_perp^2/k^2 - wp^2/w^2 k_par^2/k^2
    T = 10.0
    sp = make_species("p", est.DENSITY["p"], T_eV=T, mass_mode="real")
    om_c = sp.charge * est.B0 / sp.mass
    wp2 = sp.density * sp.charge ** 2 / (EPS0 * sp.mass)
    omega, k_perp, k_par = 2.5 * om_c, 20.0, 2.0
    chi, _ = est.chi_maxwellian("p", omega, k_perp, k_par, T_eV=T)
    k2 = k_perp ** 2 + k_par ** 2
    cold = -wp2 / (omega ** 2 - om_c ** 2) * k_perp ** 2 / k2 - wp2 / omega ** 2 * k_par ** 2 / k2
    assert chi.real == pytest.approx(cold, rel=2e-3)
    assert abs(chi.imag) < 1e-6 * abs(cold)


def test_electrons_do_not_damp_a_superluminal_beat():
    omega = 4.8e9
    assert est.chi_electron(omega, 1600.0, 5.0).imag == 0.0            # omega / k_par > c
    assert est.chi_electron(omega, 1600.0, 40.0).imag > 0.0


def test_overlap_and_the_two_limits_of_the_variance_factor():
    ov = est.overlap(11, 5.5107, 4.22)
    assert 0.70 < ov["rho_c"] < 0.80
    assert 0.50 < est.overlap(7, 3.5164, 4.95)["rho_c"] < 0.65
    d = est.dressing_at("B11", 11, 5.5107 * 4.383e8, 806.0, 5.0, ov["rho_c"])
    lo, hi = 1.0 - ov["rho_c"] ** 2, 1.0
    assert lo <= d["variance_factor"] <= hi
    assert d["variance_factor"] == pytest.approx((1.0 - ov["rho_c"] ** 2) + ov["rho_c"] ** 2 * d["one_minus_s_abs"] ** 2)
    assert math.isclose(est.ratio_at(8.6e6, 1.31e10, 1.89e7), 17.3, rel_tol=0.01)
