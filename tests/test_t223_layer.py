"""Independent radial integrals and checks of the charged-particle access criterion."""
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad


@pytest.fixture
def models(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t223_layer
    import t224_orbits
    return t223_layer, t224_orbits


@pytest.mark.parametrize("name", ["flat", "electron", "ion", "both"])
@pytest.mark.parametrize("B,a,L", [(2., 1., 15.), (2.5, .8, 12.), (3., 1., 10.)])
def test_integrals(models, B, a, L, name):
    m, orbit = models
    b, state = m.profile(B, a, name)
    row = m.case((B, a, L), name)
    ei, ee = m.GRADIENTS[name]
    n0, ti0, te0 = state(b)
    n, ti, te = state(a)
    assert n*(ti+te) == pytest.approx(.1*n0*(ti0+te0), rel=1e-11)
    assert ti/ti0 == pytest.approx((n/n0)**ei)
    assert te/te0 == pytest.approx((n/n0)**ee)
    assert state(np.nextafter(b, a)) == pytest.approx(state(b), rel=1e-12)
    f = m.fuel
    # Direct volume integration with u proportional to cross-sectional area.
    def source(u):
        density, i, e = state(math.sqrt(u))
        return (density**2/4*f.bosch_hale_sv("DT", i)*1e-6*17.6*f.MEV,
                f.brems_W_m3(density, 1., e, model="putvinski"))
    for r, key in [(a, "outer"), (b, "core")]:
        fus, rad = [math.pi*L*quad(lambda u: source(u)[j], 0, r*r, points=[b*b])[0]
                    for j in (0, 1)]
        for frac in (.7, 1.):
            rec = row["budgets"][str(frac)][key]
            assert rec["fusion_W"] == pytest.approx(fus, rel=1e-10)
            assert rec["radiation_W"] == pytest.approx(rad, rel=1e-10)
            assert rec["side_W_m2"]*2*math.pi*r*L == pytest.approx(
                .8*(fus*(.1+frac*3.5/17.6)-rad), rel=1e-10)
            assert row["target_W"] == pytest.approx(
                .8*(fus*(.1+rec["required_deposition"]*3.5/17.6)-rad), rel=1e-10)
    fields = np.array([orbit.field(state, B, r) for r in np.linspace(0, a, 101)])
    assert np.all(np.diff(fields) > 0)
    assert fields[0] == pytest.approx(.25*B)


def test_uniform_circles(models):
    _, m = models
    # Guiding centre of positive charge is (r+vy/omega, -vx/omega).
    r = np.array([.01, .15, .45, .6, .95])
    edge, rho = 1., .34
    barrier = (edge**2-r*r)/(2*rho)
    result = m.angular(r, barrier, edge)
    mu = (np.arange(1024)+.5)/1024
    phi = (np.arange(2048)+.5)*math.pi/2048
    gyroradius = rho*np.sqrt(1-mu[:, None]**2)
    for x, pred in zip(r, result):
        centres = np.hypot(x+gyroradius*np.cos(phi), gyroradius*np.sin(phi))
        assert np.mean(centres+gyroradius >= edge) == pytest.approx(pred, abs=1e-4)


def test_barrier(models):
    layer, m = models
    b, state = layer.profile(3., 1., "ion")
    for zone in ("core_to_a", "core_to_b", "layer_to_a"):
        r, barrier, edge, _ = m.sample(3., 1., "ion", zone, 16, 32)
        for x, value in zip(r, barrier):
            expect = quad(lambda s: m.field(state, 3., s)*s, x, edge, points=[b])[0]
            assert value == pytest.approx(m.Q_OVER_P*expect, rel=1e-10)


def test_invalid(models):
    m, orbit = models
    with pytest.raises(ValueError):
        m.profile(3., .1, "ion")
    with pytest.raises(ValueError):
        m.profile(3., 1., "both")[1](-.1)
    with pytest.raises(ValueError):
        orbit.angular(np.array([1.]), np.array([1.]), 1.)
