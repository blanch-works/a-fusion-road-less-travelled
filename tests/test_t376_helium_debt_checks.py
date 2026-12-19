"""T-376 helium-debt checks: coefficient form, assembly control against T-362, sphere test, flux, extrapolation."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.special import gammainc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t376_helium_debt_checks as t  # noqa: E402


def test_cell_average_moments():
    nodes, weights = t.GL
    for k, expected in ((0, 1.), (1, 0.), (2, 1/12), (4, 1/80)):
        assert abs(weights @ (nodes**k)-expected) < 1e-14


def test_psi_and_coefficients():
    z = np.array([1e-6, 1e-3, 9.99e-3, 1.001e-2, .3, 2., 20.])
    assert np.allclose(t.psi(z), gammainc(1.5, z), rtol=1e-11, atol=0)
    u = np.linspace(.01, 5, 57)
    par, perp = t.coeffs(u)
    rpar, rperp = t.H.he_diffusion(u)                       # T-362's own form, as a cross-check only
    assert np.allclose(par, rpar, rtol=1e-10) and np.allclose(perp, rperp, rtol=1e-10)


def test_staircase_control_small_mesh():
    """The staircase/midpoint variant re-derives T-362's operator: same mean exit on the 112 x 160 mesh."""
    mine = t.lifetimes(112, 160, "staircase_mid")
    ref = t.H.lifetimes("He", 20., 3.07, 2., (112, 160, 5, 8))
    assert mine["mean_exit"] == pytest.approx(ref["mean_exit"], rel=1e-9)
    assert mine["principal"] == pytest.approx(ref["principal"], rel=1e-7)
    assert mine["flux_error"] < 1e-9 and mine["prompt_loss"] == 0


def test_cut_variants_flux_and_theta():
    for var in ("cut_mid", "cut_avg"):
        r = t.lifetimes(112, 160, var, principal=False)
        assert r["flux_error"] < 1e-9
        assert 0 < r["theta_min"] <= 1


def test_sphere_against_radial_integral():
    ref = t.sphere_reference()
    for var in ("cut_mid", "cut_avg"):
        r = t.lifetimes(112, 160, var, sphere=True, principal=False)
        assert abs(r["mean_exit"]/ref-1) < .01


def test_extrapolate_and_verdict():
    e = t.extrapolate([10+4*.01, 10+.01, 10+.0025])
    assert e["order"] == pytest.approx(2) and e["richardson"] == pytest.approx(10)
    assert t.verdict([8.4, 8.41], 8.18) == "excluded"
    assert t.verdict([8.1, 8.12], 8.18).startswith("unresolved")
    assert t.verdict([8.0, 8.02], 8.18) == "admitted"
    assert t.verdict([8.56], 8.18).startswith("unresolved")
