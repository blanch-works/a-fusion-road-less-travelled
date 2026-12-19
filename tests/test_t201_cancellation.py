from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def mod(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/"scripts"))
    import t201_cancellation
    return t201_cancellation


def pair(e, r, extra=0):
    a = np.zeros(49)
    a[[1, 8, 15]] = e
    b = np.zeros(49)
    b[[1, 8, 15]] = -np.array(e)*r
    b[0] = extra
    return a, b


def test_exact(mod):
    base = pair([2,1,1],[.2,.4,.3])
    mix = pair([1,2,1],[.2,.4,.3])
    within = pair([2,1,1],[.3,.5,.4], .04)
    x = mod.split([base,mix])
    y = mod.split([base,within])
    assert x["mix"] == pytest.approx(.05)
    assert x["within"] == pytest.approx(0)
    assert y["within"] == pytest.approx(.1)
    assert y["mix"] == pytest.approx(0)
    assert y["delta"] == pytest.approx(.09)
    assert mod.verdict([x,y]) == "MISS"
    assert mod.verdict([y,y]) == "HIT"
    assert mod.verdict([dict(within=.1, mix=-.1),y]) == "MISS"
    assert mod.verdict([x,None]) == "INCONCLUSIVE"
    assert mod.split([base,within],mod.SINGLE) is None


def test_invalid(mod):
    a = pair([1,1,1],[.2,.5,.1])
    for v in (0,-1):
        assert mod.split([a,pair([v,1,2],[1,1,1])]) is None
    for v in (np.nan,np.inf):
        with pytest.raises(ValueError):
            mod.split([a,pair([1,1,1],[1,1,1],v)])
