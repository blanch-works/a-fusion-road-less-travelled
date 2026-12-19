"""Independent limiting cases and numerical checks on the mirror screens."""
from pathlib import Path
import importlib
import math
import json
import pytest
from scipy.integrate import quad


@pytest.fixture
def load(monkeypatch,tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module


def test_end_current(load):
    m = load("t244_charge")
    assert m.barrier(7,0)==7
    xs = [m.barrier(7,x) for x in (1,2,3)]
    assert 7 > xs[0] > xs[1] > xs[2] > .5
    with pytest.raises(ValueError):
        m.barrier(7,-1)


def test_no_pump(load):
    m = load("t244_charge")
    b = json.loads((m.DATA/"t243_budget.json").read_bytes())["30"]
    for row in m.paths(b,30,2e20,math.inf):
        assert row["full"]["share"] == pytest.approx(b["direct_only"]["loss_over_budget"])


@pytest.mark.parametrize("density",[12e6,19e6])
def test_neutron_threshold(load,density):
    m = load("t245_size")
    limits=m.cylinder(1e9,300,density,-50)["max_fusion_W"]
    for lim,power in limits.items():
        out=m.cylinder(power,300,density,-50)
        assert out["neutron_W_m2"]==pytest.approx(float(lim)*1e6)
        assert out["residual_W_m2"]*out["area_m2"]==pytest.approx(out["residual_W"])


@pytest.mark.parametrize("a",[.237,.411])
def test_orbits(load,a):
    f = load("t246_field")
    g = load("t245_gyro")
    ref = g.geometry(a,300,30,False)
    assert f.retained(a,10,0)["intact"]==pytest.approx(ref["inside_plasma_and_outside_cone"])
    for b in (4,5,10):
        r=f.retained(a,b,113000)
        cutoff=math.acos(math.sqrt(1-(1-226/3500)/5))
        calc=quad(lambda t: math.sin(t)*(1-r["rho_m"]*math.sin(t)/a)**2,cutoff,math.pi/2)[0]
        assert calc==pytest.approx(r["intact"],rel=1e-12)
        assert 0 < calc < r["in_1m_wall"] < 1


def test_heat_flux(load):
    m = load("t246_field")
    p=m.transport(.3,5,50000)
    q=m.transport(.3,10,50000)
    assert p["ion_classical"]==pytest.approx(4*q["ion_classical"])
    assert p["gyro_Bohm"]==pytest.approx(4*q["gyro_Bohm"])
    assert p["Bohm"]==pytest.approx(2*q["Bohm"])
    assert p["chi_limit_tenth"]*m.N*m.KT/.03==pytest.approx(50000.)
    # Standard like-ion collision time in eV and cm^-3, rounded coefficient.
    assert p["ion_tau_s"]==pytest.approx(math.sqrt(2.514527)*30000**1.5/(4.80e-8*2e14*20),rel=.005)


def test_saved_balances(load):
    m = load("t247_headroom")
    rows=json.loads((m.DATA/"t247_headroom.json").read_bytes())["rows"]
    assert len(rows)==8
    for row in rows:
        difference=(row["alpha_fraction"]-row["min_deposition_at_40MW"])*row["fusion_GW"]*1e9*3.5/17.6
        assert row["max_unreturned_W"]-40e6==pytest.approx(difference,abs=1.e-6)
        assert row["barrier_radius_m"]**2*1.5==pytest.approx(row["throat_radius_m"]**2*25)
