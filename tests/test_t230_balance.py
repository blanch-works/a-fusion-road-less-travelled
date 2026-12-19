from pathlib import Path
import pytest
import numpy as np


@pytest.fixture
def t(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t230_balance
    return t230_balance


def test_continuity(t):
    b, state = t.profile("split")
    n, ti, te = state(b)
    q, i, e = state(1.)
    assert i == e
    assert q*(i+e)/(n*(ti+te)) == pytest.approx(.1)
    np.testing.assert_allclose(state(b+1e-12), state(b), rtol=1e-9)


@pytest.mark.parametrize("name", ["flat","ion","electron","both","split"])
def test_species(t, name):
    v = t.balance(name, 8, 8)
    assert all(x[0] == 0 for x in v.values())
    for share in ("0.70","0.85"):
        np.testing.assert_allclose(v["electron_"+share+"_W_m2"]+v["ion_"+share+"_W_m2"], v["total_W_m2"])
    assert np.sign(v["exchange_into_ions_W"][-1]) == {"ion":1,"electron":-1}.get(name,0)
    assert v["total_W_m2"][8] == pytest.approx(4.396e6,rel=.001)
