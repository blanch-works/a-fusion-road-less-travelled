import importlib
from pathlib import Path
from dataclasses import replace
import numpy as np
import pytest


@pytest.fixture
def setup(tmp_path, monkeypatch):
    root = Path(__file__).resolve().parents[1]
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(root/"scripts"))
    monkeypatch.syspath_prepend(str(root/"src"))
    m = importlib.import_module("t215_wide_density")
    B = m.control.B
    base = B.BoxConfig(nx=192, ny=192, lx=6.38, ly=6.38, n_ion=512*192**2, n_ele=512*192**2,
                       d=.2, eta_e=.5, sigma=.645, beta=.3, tau=1., em=True, ion_grad_b=True, grid_fp32=True,
                       rng_seed=1, dt_lh=.2, diag_every=87, t_end=87000*.2/np.sqrt(3670.48))
    return m, base


def test_density(setup):
    m, w = setup
    h = m.density_config(w)
    assert h == replace(w, d=0.25000000000000006, eta_e=0.)
    assert h.d*h.kappa_b == w.d*w.kappa_b
    assert 2*h.d == pytest.approx(.5, abs=2e-16)


@pytest.mark.parametrize('change', [
    dict(nx=96), dict(n_ele=512*9216), dict(d=.16), dict(eta_e=0), dict(eta_i=.5),
    dict(beta=.31), dict(dt_lh=.10), dict(rng_seed=2), dict(ion_grad_b=False), dict(diag_every=1),
])
def test_reject_changes(setup, change):
    m, w = setup
    with pytest.raises(ValueError):
        m.density_config(replace(w, **change))


def test_all_rows_and_weights(setup):
    m, w = setup
    h = m.density_config(w)
    u = np.random.default_rng(215).normal(size=(6, 70))
    u[3,:3] = [0,1e-12,-1e-12]
    u[5] = m.control.B.initial_xi(h,u[3])
    np.testing.assert_array_equal(u[5],m.control.B.initial_xi(w,u[3]))
    small = replace(w,n_ion=70)
    ref = dict(ions_sha256=m.fields.sha(u),weights_sha256=m.fields.sha(u[4]))
    before = u.copy()
    assert m.match_ions(small,u,ref)<1e-12
    np.testing.assert_array_equal(before,u)
    for i in range(6):
        changed = u.copy()
        changed[i,0] += 1e-6
        with pytest.raises(ValueError):
            m.match_ions(small,changed,ref)
    with pytest.raises(ValueError):
        m.match_ions(small,u,dict(ref, weights_sha256="wrong"))
    for value in (np.nan, 1., 20.):
        bad = u.copy()
        bad[3,0] = value
        with pytest.raises(ValueError):
            m.match_ions(small,bad,dict(ref,ions_sha256=m.fields.sha(bad)))
