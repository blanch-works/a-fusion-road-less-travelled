from pathlib import Path
import pytest


def test_exchange(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t228_exchange as t
    n = 8e20
    assert t.exchange(n, 5., 5.)[0] == 0
    assert t.exchange(n, 7., 4.)[0] < 0 < t.exchange(n, 4., 7.)[0]
    with pytest.raises(ValueError):
        t.exchange(n, 0., 2.)
    data = t.calculate()
    assert all(data["forecasts"].values())
    j = data["rows"]["ion"]
    assert .04 < j["relaxation_at_b_s"] < .042
    assert j["into_ions_W_m2"] == pytest.approx(j["cgs_W_m2"], rel=.02)
    assert j["into_ions_W"] == pytest.approx(12.48e6, rel=.001)
