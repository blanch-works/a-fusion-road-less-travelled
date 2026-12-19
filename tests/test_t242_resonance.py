"""T-242. Rectangular start, physical mask, CPU recorder and dual preflight."""
from dataclasses import replace
from pathlib import Path
import json

import numpy as np
import pytest


@pytest.fixture
def model(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t242_resonance as t
    import t172_dense_run as d
    return t, d.real_deps(str(t.ROOT/"findings/t145_lhd_box.json"))["cfg"]


def test_pair(model):
    t, b = model
    w, h = [t.config(b, a) for a in ("W","H")]
    assert replace(w, d=h.d, eta_e=0.) == h
    assert w.k_cut == pytest.approx(b.k_cut, rel=1e-14)
    assert w.d*w.kappa_b == h.d*h.kappa_b
    assert abs(w.d*(2+w.eta_e)-2*h.d) < 2e-16
    x,y,p = t.modes()
    assert len(set(zip(x,y))) == len(p) == 99 and y.min() > 5
    assert np.max(abs(y*96/180-t.recipe.mode_recipe()[1])) <= 96/360+1e-14
    gate = json.loads(t.MODES.read_bytes())
    for arm, m in (("W",5),("H",4)):
        r = gate["arms"][arm]
        assert r["root"]["m"] == m and r["root"]["k"] == pytest.approx(2*np.pi*m/w.ly)
        assert r["fraction"] >= .8


def test_reference(model):
    t,b = model
    c = t.config(b, "W")
    y,x = np.indices((180,96))
    u = np.zeros((6,x.size))
    u[0],u[1] = x.ravel()*c.lx/96,y.ravel()*c.ly/180
    u[4] = t.recipe.prescribed_weights(u[0],u[1],c.lx,c.ly,t.modes(),t.recipe.AMP)
    a, mask, leak = t.initial(c,u)
    assert leak < 1e-20 and a["ey"].shape == (180,96)
    assert mask[60,0] and not mask[61,0] and mask[0,32] and not mask[0,33]
    u[4] += .001*np.sin(4*2*np.pi*u[1]/c.ly)
    with pytest.raises(ValueError, match="spectrum"):
        t.initial(c,u)


def test_cpu_record(model):
    t,b = model
    c = replace(t.config(b,"W"),n_ion=4096,n_ele=4096,diag_every=1,t_end=2*b.dt)
    record = []
    r = t.boxmod.run_box(c,device="cpu",check_initial=lambda box:record.append(t.Recorder(box)))
    d = record[0].diagnostics()
    assert r.complete and d["ni"].shape == (3,np.count_nonzero(t.boxmod.response_table(c)))
    assert d["gi_my"].shape == (3,91)
    np.testing.assert_allclose(d["gi_my"].sum(axis=1), r.gamma_i, atol=1e-12, rtol=1e-5)
