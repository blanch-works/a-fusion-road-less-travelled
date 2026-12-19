from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def audit(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t177_signed_flux
    return t177_signed_flux


@pytest.mark.parametrize("shape", [(9, 10), (8, 11)])
def test_signed_spectrum(audit, shape):
    y, x = np.indices(shape)
    f = np.cos(2*np.pi*(x/shape[1]-2*y/shape[0]))
    g = np.sin(2*np.pi*y/shape[0])
    src = (2*f+3*g+1)/f.size
    field = 5*g-2*f-1
    result = audit.spectrum(src, field)
    assert result["total"] == pytest.approx(np.sum(src*field))
    assert result["absolute"] == pytest.approx(10.5)
    np.testing.assert_allclose(result["by_abs_my"], [-1,7.5,-2,0,0], atol=1e-13)
    with pytest.raises(ValueError):
        audit.spectrum(src, field.T)
    with pytest.raises(ValueError):
        audit.spectrum(src, field*np.nan)


def test_ring_transpose_crosses_y_boundary(audit):
    c = SimpleNamespace(nx=8, ny=4, lx=8., ly=4., n_ion=1, n_ele=1, tau=2., rho_e=.5)
    m = dict(ions=np.array([[1],[2],[3],[4],[.2]]), ele=np.array([[4.],[3.75],[.3]]),
             nring=np.array([4]), phase=np.zeros(1), s=np.array([.5]), radius=np.array([.5]))
    a = audit.sources(c,m,1,lambda: None)
    assert a["gi"][2,1] == pytest.approx(.2)
    assert a["qi"][2,1] == pytest.approx(2.5)
    assert a["ge_E"].sum() == pytest.approx(.3)
    # North and south points place 1/4 and 3/4 of their CIC weights at row 1 and 3.
    assert a["ge_B"][1].sum() == pytest.approx(.075, abs=1e-7)
    assert a["ge_B"][3].sum() == pytest.approx(-.225, abs=1e-7)
    np.testing.assert_array_equal(a["ge_B"], a["qe_B"])
    m["nring"][0] = 0
    with pytest.raises(ValueError):
        audit.sources(c,m,1,lambda: None)


def test_signed_thresholds(audit):
    vals = dict(ge_E=60, ge_B=-40, qe_E=10, qe_B=-5)
    grids = {k:dict(total=v, absolute=100000.) for k,v in vals.items()}
    wave = {"a":{"b":{"error":.001}}}
    d = audit.score(grids, {**grids,"ge_B":{"total":-39}}, {**vals,"qe_E":11}, wave)
    assert d["hits"] == dict(doubling=False, wave=False, signed_sum=False)
    wave["a"]["b"]["error"] = .00099
    assert all(audit.score(grids, grids, vals, wave)["hits"].values())


def test_direct_channels(audit):
    c = SimpleNamespace(n_ion=7, n_ele=4, tau=1.5)
    out = audit.sums_from_box(c,np.arange(14.))
    assert out == dict(gi=2/7,qi=3/7,ge_E=-1.,qe_E=-1.5,ge_B=3.,qe_B=4.875)
