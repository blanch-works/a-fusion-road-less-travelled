from pathlib import Path
import pytest


@pytest.fixture
def model(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    import t231_budget
    return t231_budget


def test_scaling(model):
    a, b = model.source(3., order=8), model.source(4.)
    assert a["thermal_J"]/b["thermal_J"] == pytest.approx((3/4)**2)
    for key in ("fusion_W","brems_W"):
        assert a[key]/b[key] == pytest.approx((3/4)**4)
    with pytest.raises(ValueError):
        model.source(-3.)


def test_invert(model):
    r = model.requirement(3.)
    for k,t in r["breakeven_s_by_deposition"].items():
        if t:
            assert model.requirement(3.,t)["required_fraction"] == pytest.approx(float(k))
    assert model.requirement(3.,.001)["required_fraction"] > 1
