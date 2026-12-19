"""T-235 CPU checks. Use actual pilot initial conditions for an independent integral."""
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp
from scipy.special import erf, ndtr


@pytest.fixture
def bound(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t235_escape
    return t235_escape


def test_angular_average(bound):
    for z in (-1., 0., .02, 1.):
        q = .021
        expect = quad(lambda x: 2*ndtr(-max(x, 0)/np.sqrt(q)), 0, z)[0]
        assert bound.primitive(z, q) == pytest.approx(expect, abs=1e-12)


def test_no_scattering(bound, monkeypatch):
    monkeypatch.setattr(bound, "ratio", np.zeros_like)
    row = bound.solve(3, 96, 64)
    assert row["deposition_floor"] == pytest.approx((1-row["accessible"])*(1-100/3500))


def rates_in_energy(keV, _):
    # Independent variable decreases in keV. Use erf and a Maxwellian integral
    # for the collision coefficients. No normalisation by local density needed.
    mass = np.array([3.3435838e-27, 5.007357e-27, 9.1093837e-31])/6.644657345e-27
    x = mass*keV/12
    fractions = np.array([.5, .5, 1.])
    tail = 2/np.sqrt(np.pi)*np.sqrt(x)*np.exp(-x)
    psi = erf(np.sqrt(x))-tail
    perpendicular = fractions @ (erf(np.sqrt(x)) - psi/(2*x))
    slowing = fractions @ (psi/mass-tail)
    return -perpendicular/(2*keV*slowing)*np.array([np.sqrt(keV/3500), keV/3500])


@pytest.mark.parametrize("field", [3, 4])
def test_direct_birth_integral(bound, field):
    import t231_equilibrium as eq
    x, v = eq.launch(65536)
    gap = -eq.angular_momentum(x, v, B0=field)/(eq.M_ALPHA*eq.SPEED)-1
    # Integrate with uniform energy midpoints, avoiding the analytic angular
    # primitive, Jacobi weights and the production log-speed quadrature.
    grid = np.linspace(3500., 100., 513)
    sol = solve_ivp(rates_in_energy, (3500., 100.), [0., 0.], rtol=1e-10, atol=1e-12,
                    t_eval=(grid[1:]+grid[:-1])/2)
    assert sol.success
    prob = np.array([2*ndtr(np.minimum(0., (b-gap)/np.sqrt(q))).mean() for b, q in sol.y.T])
    deposited = (1-prob.mean())*3400/3500
    calc = bound.solve(field, 128, 1024)
    print(field, "T direct", deposited, "quadrature", calc["deposition_floor"])
    assert abs(calc["deposition_floor"]-deposited) < .001
