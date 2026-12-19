"""Tests for scripts/t357_static_wiggler.py (field algebra, Warp == NumPy, rigid-rotor launch).  Warp CPU, FP64."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t357_static_wiggler as W  # noqa: E402


@pytest.fixture(scope="module")
def wpinit():
    W.wp.config.quiet = True
    W.wp.init()
    return "cpu"


def test_loop_axis_and_flux():
    """Loop field on the axis equals the closed form; B from the flux (4th-order differences) matches."""
    p, _ = W.base_params(1.0)
    z = np.linspace(-5, 8, 27)
    B, _ = W.loops_np(np.zeros_like(z), np.zeros_like(z), z, p)
    assert np.max(np.abs(B[:, 2] - W.baxis_np(z, p))) < 1e-12
    assert np.max(np.abs(B[:, :2])) == 0.0
    r, zz, h = np.array([0.1, 0.3, 0.45]), np.array([-2.0, 0.3, 3.0]), 1e-4
    f = lambda rr, z_: W.loops_np(rr, np.zeros_like(rr), z_, p)[1]
    dr = (-f(r + 2*h, zz) + 8*f(r + h, zz) - 8*f(r - h, zz) + f(r - 2*h, zz))/(12*h)
    Bl, _ = W.loops_np(r, np.zeros_like(r), zz, p)
    assert np.max(np.abs(dr/(2*math.pi*r) - Bl[:, 2])) < 1e-8


def test_chi_piece_matches_quadrature():
    """Closed-form multipole potential equals the line integral over the tapered bars."""
    p, _ = W.base_params(1.0, 2, 0.1)
    x, y, z = 0.6, -0.3, 2.7
    tot = 0.0
    for X, Y, sg in W.bars(p):
        rho2 = (x - X)**2 + (y - Y)**2
        for z1, z2, l0, l1 in W.pieces(p):
            tot += sg*quad(lambda s: (l0 + l1*s)/math.sqrt(rho2 + (s - z)**2), z1, z2, epsabs=0, epsrel=1e-13)[0]
    assert abs(W.chi_np(np.array(x), np.array(y), np.array(z), p) - tot) < 1e-11*abs(tot)


def test_shorted_potential_is_field_line_displacement():
    """phi1 = kappa x . grad_perp int_{z0}^{z} chi dz' (quadrature + differences)."""
    p, _ = W.base_params(1.0, 3, 0.1, short=True)
    x, y, z = 0.7, 0.4, 3.9

    def G(xx, yy):
        return quad(lambda s: float(W.chi_np(np.array(xx), np.array(yy), np.array(s), p)), p[W.P_Z0S], z,
                    epsabs=0, epsrel=1e-12, limit=200)[0]
    h = 1e-4
    gx = (G(x + h, y) - G(x - h, y))/(2*h)
    gy = (G(x, y + h) - G(x, y - h))/(2*h)
    phi1 = W.short_np(np.array(x), np.array(y), np.array(z), p)[0]
    ref = p[W.P_KAP]*(x*gx + y*gy)
    assert abs(phi1 - ref) < 1e-6*abs(ref)


def test_div_curl_and_warp_equals_numpy(wpinit):
    g = W.gate_fields(wpinit)
    for k in ("m2", "m3"):
        assert g[k]["div_max"] < 1e-12 and g[k]["curl_max"] < 1e-12
        assert g[k]["B_equals_minus_grad_chi"] < 1e-12
        assert g[k]["E1_equals_minus_grad_phi1"] < 1e-10
        assert g[k]["warp_vs_numpy_B"] < 1e-12 and g[k]["warp_vs_numpy_E"] < 1e-12
        assert g[k]["warp_vs_numpy_psi"] < 1e-12
    assert g["loops_flux_consistency"] < 1e-8


def test_ripple_calibration():
    p, _ = W.base_params(1.0, 2, 0.1)
    assert abs(W.ripple_ratio(p) - 0.1) < 1e-12


def test_rotor_launch_invariants():
    """Uniform field: P_phi = (m Omega_B / 2)(R_G^2 - rho^2) and the gyration speed in the rotating frame."""
    p, psi_a = W.base_params(1.0, loops=False)
    rng = np.random.default_rng(3)
    for spec in ("D", "e"):
        x, v, lab = W.launch(spec, 0.0, 50, p, psi_a, rng)
        m, Z = W.SPEC[spec]
        H, P = W.invariants(x, v, spec, p)
        ref = 0.5*m*lab["omB"]*(lab["RG"]**2 - lab["rho"]**2)
        assert np.max(np.abs(P - ref)) < 1e-9*np.max(np.abs(ref))
        zc = x[:, 0] + 1j*x[:, 1]
        dz = v[:, 0] + 1j*v[:, 1]
        assert np.allclose(np.abs(dz - 1j*lab["wr"]*zc), abs(lab["omB"])*lab["rho"], rtol=1e-12)
    om, omB, wr, wf = W.rotor("D", 0.3, 2.0e6/(0.95**2*0.3))
    assert abs(om - W.QE*0.3/W.SP.M_D) < 1e-6*om
    assert abs(om/(2.0e6/(0.95**2*0.3)) - 1.946) < 2e-3          # desk ruler 1.94
