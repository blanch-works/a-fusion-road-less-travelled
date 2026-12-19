"""Independent checks of T-158's change in ion density response."""
from dataclasses import replace
from math import pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from opentrap.disp_lhd import LayerParams, dispersion, electron_phis
from scripts.t158_channel_sensitivity import OPTICAL_K, RHO_E, determinant, follow


P = LayerParams(0.358, 0.139, 0.09 / 1.139, 40.0, eta_i=0.32, eta_e=0.32)


def test_shift_as_real_axis_integral():
    # In the upper half-plane no Landau residue is needed. Integrate the
    # difference directly with real velocities, independently of wofz.
    z, x = 1.3 + 2j, 0.16
    xi = z / (sqrt(2) * P.k_rho_i(sqrt(2) * x))
    def integrand(t):
        return np.exp(-t*t) * (1 / (t - xi + P.u) - 1 / (t - xi)) / sqrt(pi)

    delta = sum(factor * quad(lambda t: part(integrand(t)), -10, 10, epsabs=1e-12,
                              epsrel=1e-12)[0] for factor, part in ((1, np.real), (1j, np.imag)))
    b, w = x * sqrt(2), z * P.omega_ci
    expected = P.tau * xi * delta * (1 + P.beta_e / x**2 * electron_phis(P, b, w)[0])
    assert determinant(P, x, z, 1) - dispersion(P, b, w) == pytest.approx(expected, abs=1e-12)
    p0 = replace(P, drift=0, grad_b=False)
    assert determinant(p0, x, z, 1) == determinant(p0, x, z, 0)


def test_recover_reference_and_optical_signs():
    ref = dict(wr_kernel_over_Om=1.2976313970816598, gamma_over_Om=0.003400385188185976, k_rho_e=0.16)
    assert follow(P, ref, 0.16, 0, 4).imag == pytest.approx(ref["gamma_over_Om"], abs=1e-9)
    assert 5927 < OPTICAL_K < 5928
    assert follow(P, ref, OPTICAL_K * RHO_E, 0, 4).imag < 0
    assert follow(P, ref, OPTICAL_K * RHO_E, 1, 4).imag > 0
