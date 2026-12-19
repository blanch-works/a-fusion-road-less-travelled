import importlib
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def m(tmp_path,monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module("t202_ion_windows")


def test_grid(m):
    x=np.arange(488.,768.)
    np.testing.assert_allclose(m.windows(x),np.arange(498.,758.))
    assert m.signed(x,-x)["original_span"] == pytest.approx(dict(particle=661,anchor=-661))
    a=np.zeros(280)
    a[0]=a[-1]=1
    assert m.windows(a)[[0,-1]] == pytest.approx([.025,.025])
    for bad in [a[:-1], a[:,None], a+np.nan]:
        with pytest.raises(ValueError):
            m.windows(bad)


def test_gates(m):
    x=np.ones(280)
    for n,expected in [(26,"MISS"),(27,"HIT")]:
        a=np.zeros(280)
        a[:n]=-1
        out=m.signed(x,a)
        assert out["opposite"]==n and out["opposite_over_tenth"]==expected and out["zero"]==260-n
    sparse=dict(particle=10,anchor=-10)
    assert m.check_parent(dict(particle=9,anchor=-11),sparse)=="HIT"
    assert m.check_parent(dict(particle=8.99,anchor=-11),sparse)=="MISS"
    assert m.check_parent(dict(particle=-10,anchor=-10),sparse)=="MISS"
