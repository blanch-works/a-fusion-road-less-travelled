"""Synthetic weak-drive orbit check and full-length mock restart."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
import pytest
import test_t191_counts as mock


@pytest.fixture
def t(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t211_density
    return t211_density


@pytest.fixture
def pair(t):
    c = t.box.BoxConfig(nx=96, ny=96, n_ion=512*9216, n_ele=512*9216,
                        lx=3.191060780883806, ly=3.191060780883806, t_end=1., sigma=.645,
                        dt_lh=.2, d=.2, eta_e=0., eta_i=0., beta=.3, tau=1., mass_ratio=3670.48,
                        em=True, ion_grad_b=True, grid_fp32=True, ion_orbit="true",
                        rng_seed=1, diag_every=87)
    c = replace(c, t_end=87000*c.dt)
    return t.configurations(c, json.loads(json.dumps(c.to_dict())))


def test_pair(t, pair):
    h, l = pair
    assert l.to_dict() == dict(h.to_dict(), d=.16, t_end=130500*h.dt)
    assert l.d*l.kappa_b == .024
    saved = json.loads(json.dumps(h.to_dict()))
    with pytest.raises(ValueError):
        t.configurations(h, dict(saved, d=.16))
    with pytest.raises(ValueError):
        t.configurations(h, dict(saved, ripple_window_kre=[.11, .77]))
    with pytest.raises(ValueError):
        t.configurations(replace(h, eta_e=.5), h.to_dict())
    with pytest.raises(ValueError):
        t.main(["--seed", "2"])


@pytest.mark.parametrize("fail", [False, True])
def test_exact_orbit_exchange(t, pair, monkeypatch, fail):
    h, l = pair
    s = t.DensityStart.__new__(t.DensityStart)
    s.cfg, s.base, s.pause = l, h, lambda: False
    u = np.random.default_rng(6).normal(size=(6, 100))
    u[5] = t.box.initial_xi(l, u[3])
    saved = u.copy()
    s.high, s.control = {}, {"ions_sha256": "control"}

    def donor(self, m):
        np.testing.assert_array_equal(m["ions"][5], t.box.initial_xi(h, saved[3]))
        assert self.high["ions_sha256"] == "control"
        if fail:
            raise RuntimeError("bad donor")

    monkeypatch.setattr(t.start.CountStart, "prepare", donor)
    if fail:
        with pytest.raises(RuntimeError):
            s.prepare({"ions": u})
    else:
        s.prepare({"ions": u})
        assert s.high["ions_sha256"] == t.start.fields.sha(u)
    np.testing.assert_array_equal(saved, u)
    u[5, 3] += 1e-9
    with pytest.raises(ValueError):
        s.prepare({"ions": u})


def test_restart(t, tmp_path):
    p = mock.Pause()
    d = t.driver
    before = d.TEST, d.N_END, d.__file__
    out = tmp_path/"out"
    assert t.run(mock.deps(d, mock.Box(on_batch=lambda step: setattr(p, "on", step >= 88000)), p), out) == 3
    assert before == (d.TEST, d.N_END, d.__file__)
    assert d.snapshot_step(out/"working.npz") > 87000
    assert t.run(mock.deps(d, mock.Box()), out) == 0
    r = t.read(out/"run.json")
    assert r["test"] == "T-211" and r["calls"] == 2 and r["n_samples"] == 1501
    with np.load(out/"diagnostics.npz") as z:
        np.testing.assert_array_equal(z["step"], np.arange(0, 130501, 87))
        np.testing.assert_array_equal(z["amp"], mock.diag_of(z["step"])["amp"])
    assert before == (d.TEST, d.N_END, d.__file__)
