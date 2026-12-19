"""Check the D-T accounting against balances rather than old fuel pass marks."""
import importlib
import math
from pathlib import Path
import pytest


@pytest.fixture
def m(monkeypatch,tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module("t243_pump")


@pytest.mark.parametrize("t",[15,20,30])
def test_rates(m,t):
    b=m.b
    c=b.case(t)
    assert set(c.order)=={"D","T"} and c.barrier_mix==1.
    assert c.mix=={"D":.5,"T":.5}
    v=b.budget(t)
    assert v["required_n_tau"]==pytest.approx(b.budget(t,b.N*3)["required_n_tau"])
    assert v["required_n_tau"]<b.budget(t,deposition=.7)["required_n_tau"]
    s=b.direct(t)
    # Independent ambipolar current and energy checks at stated electron barrier.
    tau=b.axial.tau_0(b.axial.mq.M_E,1,b.N,c.T)
    x=s["electron_x"]
    electron_loss=b.N/b.axial.pastukhov_time(tau,1,5,x)
    ion_loss=b.N*.5*(1/s["tau_D_s"]+1/s["tau_T_s"])
    assert electron_loss==pytest.approx(ion_loss,rel=1e-8)
    assert (s["electron_W_m3"]+s["ion_W_m3"]) == pytest.approx(
        ion_loss*(c.phi_p*b.door.E+c.T)+electron_loss*(x+1)*c.T,rel=1e-8)
    assert s["loss_over_budget"]==pytest.approx(s["required_n_tau"]/s["n_tau"])
    for k,(_,amu) in c.species.items():
        expect=math.sqrt(c.T/(2*math.pi*amu*b.door.AMU))*2/(5*100)
        assert b.door.nu_entry(k,L_c=100,case=c)==pytest.approx(expect)


def test_gate(m):
    budget=m.b.screen()["20"]
    row=dict(drain={k:dict(tau_drain_s=t,tau_drain_lower95_s=t/2) for k,t in zip("DT",(1.,2.))},
             pops={"D":dict(closure_dev=0,max_rel_dW_rf_off=0)},converged=True,trapped_over_passing=1.)
    v=m.score(row,budget)
    assert v["eligible"] and v["n_tau"]==pytest.approx(m.b.N/.75)
    assert v["upper_rate_cost_fraction"]==pytest.approx(2*v["full_cost_fraction"])
    assert not m.score(dict(row,converged=False),budget)["eligible"]
    assert not m.score(dict(row,trapped_over_passing=1.001),budget)["eligible"]
    row["pops"]["D"]["closure_dev"]=.01
    with pytest.raises(ValueError):
        m.score(row,budget)
