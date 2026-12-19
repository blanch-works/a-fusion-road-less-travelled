"""Independent CPU checks of pre-disruption pulse yield and compact beam energy."""
import importlib
import json
import math
from pathlib import Path

import pytest
from scipy.integrate import solve_ivp

@pytest.fixture
def screens(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return tuple(importlib.import_module(k) for k in ("t240_pulse","t241_beam"))


def test_flat(screens):
    p,_ = screens
    assert p.burn(1e24,20,40,315e-6)["sv_m3_s"] == pytest.approx(4.330e-22,rel=.0003,abs=0)
    assert p.burn(1e24,20,40,315e-6)["Q_undepleted"] == pytest.approx(10,rel=.002)
    for bad in [(0,20,40,1),(1,21,20,1),(1,.1,40,1),(1,20,40,0)]:
        with pytest.raises(ValueError):
            p.burn(*bad)


@pytest.mark.parametrize("index",[0,1])
def test_burn(screens,index):
    p,_ = screens
    data=p.screen()
    assert data == json.loads((p.ROOT/"findings/t240_pulse.json").read_bytes())
    assert data["inferred_speed_m_s"] == pytest.approx(2500,rel=.003)
    row=data["rows"][index]
    # Independently integrate the D and T densities and count reactions.
    for dwell,q in ((7.04e-6,row["Q_fill"]),(row["Q10_time_s"],10)):
        def derivative(_,y):
            rate = row["sv_m3_s"]*y[0]*y[1]
            return -rate,-rate,rate
        sol=solve_ivp(derivative,(0,dwell),[7e24,7e24,0.],rtol=1e-11,atol=1.)
        d,t,reactions=sol.y[:,-1]
        assert sol.success and d+t+2*reactions == pytest.approx(1.4e25,rel=1e-12)
        assert reactions*17600/(1.4e25*22.5) == pytest.approx(q,rel=1e-9)
    for geom in row["geometry"].values():
        assert geom["thermal_J"]*row["Q_fill"] == pytest.approx(geom["fusion_J"])
        assert geom["gain_over_liner"]*560000 == pytest.approx(geom["fusion_J"])


def test_rigidity(screens):
    _,b=screens
    d=b.screen()
    assert d == json.loads((b.ROOT/"findings/t241_beam.json").read_bytes())
    a,c,B = d["a_m"],d["c_m"],d["B_T"]
    assert a*a*c == pytest.approx(5.)
    assert B**2*(4+a*a/c**2) == pytest.approx(3.5**2*4.04)
    for row in d["rows"]:
        for ek,radius in [(row["MeV"],a),(1.,row["max_device_radius_at_1MeV_same_B_m"])]:
            gamma = 1+ek/1875.613
            speed = 299792458*math.sqrt(1-1/gamma**2)
            gyro = 1.602176634e-19*B/(gamma*3.343584e-27)
            assert speed/gyro/radius == pytest.approx(row["source_speed_over_vA"]/18,rel=2e-6)
    with pytest.raises(ValueError):
        b.energy(-1.)
