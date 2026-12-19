import math
from pathlib import Path
import pytest


@pytest.fixture
def calc(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t217_allowance
    return t217_allowance


def test_uniform_and_shape(calc):
    a = calc.source(2., 1., 15., "uniform")
    b = calc.source(2., 1., 15., "peaked")
    assert a["thermal_J"] == pytest.approx(1.5*.75*4/(8e-7*math.pi)*math.pi*15)
    # Integral of [1 + 0.25(1 - 2u)]^2 from zero to one.
    for k in ("fusion_W", "brems_W"):
        assert b[k]/a[k] == pytest.approx(1+1/48)
    for k in ("thermal_J", "mean_n_m3"):
        assert a[k] == pytest.approx(b[k])


def test_geometry_and_field_scaling(calc):
    def row(B,a,L):
        return calc.balance(calc.source(B,a,L,"cool"), "Q10", .7, .2)
    r = row(2.,1.,10.)
    s = row(4.,2.,20.)
    assert s["tau_s"]/r["tau_s"] == pytest.approx(.25)
    assert s["side_W_m2"]/r["side_W_m2"] == pytest.approx(32)
    assert s["fusion_W"]/r["fusion_W"] == pytest.approx(128)


def test_ledger(calc):
    src = dict(fusion_W=176.,brems_W=5.,side_m2=2.,thermal_J=300.)
    p = calc.balance(src,"ignition",1.,.2)
    assert p["side_W_m2"] == pytest.approx(12.)
    assert p["tau_s"] == pytest.approx(10.)
    assert p["neutron_W_m2"] == pytest.approx(70.5)
    q = calc.balance(src,"Q10",.5,0.)
    assert q["transport_W"] == pytest.approx(17.5+17.6-5.)
    assert q["before_services_W"]["40_50"] == pytest.approx(.4*(141*.9+17.5+17.6)-35.2)


@pytest.mark.parametrize("case,d,r", [("bad",1,0), ("Q10",1.1,0), ("ignition",0,0), ("Q10",.7,1)])
def test_refusals(calc,case,d,r):
    with pytest.raises(ValueError):
        calc.balance(calc.source(*calc.CYLINDERS[0],"uniform"),case,d,r)


def test_benchmark_and_inventory(calc):
    assert calc.benchmark() == pytest.approx(2.9e21,rel=.03)
    assert len(calc.calculate(lambda: False)["rows"]) == 72
    with pytest.raises(SystemExit) as stop:
        calc.calculate(lambda: True)
    assert stop.value.code == 3
