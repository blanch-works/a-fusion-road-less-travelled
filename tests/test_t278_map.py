"""T-278 grid, sphere mask, fit and crossing on synthetic data. No production writes."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def m(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t278_map
    return t278_map


def test_grid(m):
    pts = m.grid()
    assert len(pts) == 25+6+2
    assert sum(p["block"] == "RT5" for p in pts.values()) == 25
    assert all(c in pts for c in m.CALIBRATION)
    assert m.pid(113/30, 5., 5.) in pts and m.pid(113/30, .3, 5.) in pts


def test_sphere_mask_and_fraction(m):
    x = 113/30
    u, mu = (np.arange(112)+.5)*5/112, (np.arange(160)+.5)/160
    lost = m.ts.lost_mask(u, mu, 1., 0., x)
    assert np.array_equal(lost, np.broadcast_to((u*u >= x)[:, None], lost.shape))
    from scipy.special import gammaincc
    assert m.ts.removed_fraction(1., 0., x) == pytest.approx(gammaincc(1.5, x), rel=1e-10)


def test_level_windows(m):
    t = list(m.EXT)
    r = dict(times=t, survival=np.exp(-np.array(t)/2500.).tolist())
    lv = m.level(r)
    assert lv["window"] == "32-64" and lv["lifetime"] == pytest.approx(2500.) and lv["late_ratio"] == pytest.approx(1.)
    short = dict(times=list(m.BASE), survival=np.exp(-np.array(m.BASE)/300.).tolist())
    assert not m.trigger(short) and m.trigger(dict(times=list(m.BASE),
                                                   survival=np.exp(-np.array(m.BASE)/3000.).tolist()))


def test_fit_and_crossing(m):
    pts = [dict(x=x, rp=rp, tau=math.exp(1.2+.4*math.log(rp)-.05*math.log(rp)**2)*x**.8*math.exp(x))
           for x in m.XS for rp in m.RPS]
    f = m.fit_rt5(pts)["C(L)_x^a_e^x"]
    assert f["coefficients"] == pytest.approx([1.2, .4, -.05, .8]) and f["max_relative_error"] < 1e-12
    taus = [x*math.exp(x) for x in m.XS]
    assert m.crossing(m.XS, taus, 5*math.exp(5)) == pytest.approx(5., abs=2e-3)
    assert m.crossing(m.XS, taus, 1e6) is None
    assert m.extrapolate([110., 104.]) == 98.
