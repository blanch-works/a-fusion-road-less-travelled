"""Pressure-balance and start equivalence for T-198."""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def g(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t198_gradient
    return t198_gradient


@pytest.fixture
def cfg(g):
    c = g.flat.B.BoxConfig(nx=96, ny=96, n_ion=512*9216, n_ele=512*9216,
                          lx=3.191060780883806, ly=3.191060780883806, t_end=1., sigma=.645,
                          dt_lh=.2, d=.2, beta=.3, tau=1., mass_ratio=3670.48,
                          em=True, ion_grad_b=True, grid_fp32=True, ion_orbit="true",
                          rng_seed=1, diag_every=87)
    return replace(c, t_end=c.dt*87000)


@pytest.mark.parametrize("seed", (1,2))
def test_pressure_balance(g, cfg, seed):
    c = replace(cfg, rng_seed=seed)
    new = g.gradient_config(c)
    assert new.to_dict() == dict(c.to_dict(), eta_e=.5)
    assert new.kappa_b == pytest.approx(.3/2 + (.3/2)*.5/2)
    assert c.kappa_b == .15


@pytest.mark.parametrize("change", [dict(n_ion=1),dict(n_ele=1),dict(d=.13),dict(beta=.29),
                                     dict(ion_grad_b=False),dict(eta_i=.5),dict(eta_e=.5),dict(rng_seed=3)])
def test_refuse_control(g, cfg, change):
    with pytest.raises(ValueError):
        g.gradient_config(replace(cfg, **change))


def test_real_loader_reconstruction(g, cfg):
    flat = replace(cfg, n_ion=256, n_ele=256)
    grad = replace(g.gradient_config(cfg), n_ion=256, n_ele=256)
    a, b = [g.flat.B.load_markers(c) for c in (flat, grad)]
    assert g.donor.electron_sha(a) == g.donor.electron_sha(b)
    x, y = a["ions"], b["ions"]
    np.testing.assert_array_equal(x[:5], y[:5])
    assert np.any(x[5] != y[5])
    ms = dict(ions_sha256=g.fields.sha(x),weights_sha256=g.fields.sha(x[4]))
    before = y.copy()
    assert g.match_ions(flat, y, ms)[0] == ms["ions_sha256"]
    np.testing.assert_array_equal(y, before)
    for row in range(6):
        z = y.copy()
        z[row, 0] += 1e-4
        with pytest.raises(ValueError):
            g.match_ions(flat,z,ms)
    with pytest.raises(ValueError):
        g.match_ions(flat,y,dict(ms,weights_sha256="invalid"))
