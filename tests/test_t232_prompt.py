from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def pilot(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t232_prompt
    return t232_prompt


@pytest.mark.parametrize("field",[3.,4.])
def test_reference(pilot,field):
    assert pilot.reference("cpu",field) < 1e-4


@pytest.mark.parametrize("field",[3.,4.])
def test_full_horizon(pilot,field):
    x,v = pilot.eq.launch(128)
    history = []
    for n in pilot.STEPS:
        r = pilot.track(x,v,field,pilot.HORIZON/n,n,"cpu")
        assert 0 < r["hit"].sum() < len(x)
        history.append(r)
    assert abs(history[0]["hit"].mean()-history[1]["hit"].mean()) < .05


def test_exact_axis(pilot):
    x = np.zeros((2,3))
    v = np.array([[0.,0.,pilot.eq.SPEED],[0.,0.,-pilot.eq.SPEED]])
    dt = 1.e-10
    r = pilot.track(x,v,3.,dt,5000,"cpu")
    np.testing.assert_equal(r["steps"], int(np.ceil(5/v[0,2]/dt)))
    np.testing.assert_equal(r["hit"],True)
    np.testing.assert_equal(x,0.)


def test_pause(pilot):
    x,v = pilot.eq.launch(4)
    def stop():
        raise InterruptedError
    with pytest.raises(InterruptedError):
        pilot.track(x,v,3.,1e-10,1000,"cpu",stop)


def test_decision(pilot):
    data = {(n,j):dict(hits=4096, pushes=2500, kernel_s=.1,energy=1e-12,angular=1e-5)
            for n in pilot.STEPS for j in range(4)}
    assert pilot.assess(3.,data,.75)["immediate_loss_model"] == "unresolved"
    assert pilot.assess(3.,data,.8)["immediate_loss_model"] == "fails"
    assert pilot.assess(3.,data,.4)["immediate_loss_margin"] == pytest.approx(.35)
    data[50000,0]["hits"] += 1000
    with pytest.raises(ArithmeticError):
        pilot.assess(3.,data,.4)


def test_campaign_resume(pilot, monkeypatch, tmp_path):
    monkeypatch.setattr(pilot,"CACHE",tmp_path/"logs")
    monkeypatch.setattr(pilot,"OUT",tmp_path/"report.json")
    monkeypatch.setattr(pilot,"BATCH",16)
    monkeypatch.setattr(pilot,"HORIZON",4e-8)
    monkeypatch.setattr(pilot,"STEPS",(200,400))
    monkeypatch.setattr(pilot,"LIMIT",.5)
    assert pilot.campaign("cpu") == 0
    first = pilot.OUT.read_bytes()
    assert pilot.campaign("cpu") == 0
    assert first == pilot.OUT.read_bytes()
    (pilot.CACHE/"3T_200_0.npz").write_bytes(b"bad")
    with pytest.raises(ValueError,match="checkpoint"):
        pilot.campaign("cpu")
