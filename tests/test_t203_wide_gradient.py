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
    m = importlib.import_module("t203_wide_gradient")
    B = m.control.B
    base = B.BoxConfig(nx=192, ny=192, lx=6.38, ly=6.38, n_ion=512*192**2, n_ele=512*192**2,
                       d=.2, sigma=.645, beta=.3, tau=1., em=True, ion_grad_b=True, grid_fp32=True,
                       rng_seed=1, dt_lh=.2, diag_every=87, t_end=87000*.2/np.sqrt(3670.48))
    return m, base


def test_pressure(setup):
    m,c = setup
    g = m.gradient(c)
    assert g == replace(c,eta_e=.5)
    assert c.d*c.kappa_b == pytest.approx(.030)
    assert g.d*g.kappa_b == pytest.approx(.0375)
    for bad in [dict(d=.16),dict(nx=96),dict(eta_i=.5),dict(eta_e=.5),dict(ion_grad_b=False)]:
        with pytest.raises(ValueError):
            m.gradient(replace(c,**bad))


def test_orbit(setup):
    m,c = setup
    g = m.gradient(c)
    x = np.random.default_rng(23).normal(size=(6,85))
    x[3,:3] = [0,1e-12,-1e-12]
    x[5] = m.control.B.initial_xi(c,x[3])
    ref = dict(ions_sha256=m.fields.sha(x),weights_sha256=m.fields.sha(x[4]))
    x[5] = m.control.B.initial_xi(g,x[3])
    original = x.copy()
    small = replace(c,n_ion=x.shape[1])
    assert m.match_ions(small,x,ref)<1e-12
    np.testing.assert_array_equal(original,x)
    for index in range(6):
        y = x.copy()
        y[index,15] += .01
        with pytest.raises(ValueError):
            m.match_ions(small,y,ref)
    with pytest.raises(ValueError):
        m.match_ions(small,x,dict(ref,weights_sha256="bad"))


def test_fields(setup):
    m,c = setup
    mask=m.fields.retained_mask(192,192,64)
    a=dict(phi_hat=mask.astype(complex),db_hat=-mask.astype(complex),ex=np.ones((192,192)),ey=np.zeros((192,192)))
    assert max(m.compare(a,a,mask).values())==0
    for k in ("ex","phi_hat","db_hat"):
        with pytest.raises(ValueError):
            m.compare(dict(a,**{k:1.00002*a[k]}),a,mask)
