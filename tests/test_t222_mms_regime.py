"""Synthetic checks without a CDF reader or network."""
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as c


@pytest.fixture
def m(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t222_mms_regime
    return t222_mms_regime


def test_dimensions(m):
    r = m.regime(30., 10., 700., 100., 60.)
    assert r["tau"] == pytest.approx(1/7)
    inertial_km = np.sqrt(c.m_p/(c.mu_0*1e7*c.e**2))/1000
    assert r["d"] == pytest.approx(inertial_km/60*np.sqrt(r["beta_perp"]/(2*(1+r["tau"]))))
    assert r["sigma"] == pytest.approx(r["beta_perp"]*c.m_e*c.c**2/(2*800*c.e))
    r2 = m.regime(60., 10., 700., 100., 60.)
    assert r2["rho_km"] == pytest.approx(.5*r["rho_km"])
    assert r2["sigma"] == pytest.approx(.25*r["sigma"])


def test_invalid(m):
    for i in range(5):
        for v in (0, -1, np.nan, np.inf):
            values = [1.]*5
            values[i] = v
            with pytest.raises(ValueError):
                m.regime(*values)


def test_timing(m):
    s = (np.array([.075,.225]), .15, np.array([15.,22.]), np.array([0,512]))
    assert m.nearest(s,.149)[0] == 15.
    v, detail = m.nearest(s,.16)
    assert v == 22. and detail["row"] == 1 and detail["flags"] == 512
    assert detail["offset_ms"] == pytest.approx(65.)
    with pytest.raises(ValueError):
        m.nearest(s,.301)
    s[-1][0] = 2**32-1
    with pytest.raises(ValueError):
        m.nearest(s,.075)
