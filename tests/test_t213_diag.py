"""T-213 recorder: independent real-box checks on CPU with a temporary OPENTRAP_HOME.

Run through scripts/launch.py (cpu slot, lowest priority, nothing while PAUSE is set).
"""
from dataclasses import replace
from pathlib import Path
import numpy as np
import pytest
from opentrap import lhd_box2d as B

ETAS = (0., .5)


def config(eta_i=0., eta_e=0.):
    return B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=1024, n_ele=512,
                       tau=1., beta=.3, sigma=.645, em=True, ion_grad_b=True, grid_fp32=True,
                       t_end=16*.2/np.sqrt(B.MASS_RATIO_D), dt_lh=.2, diag_every=2,
                       ripple_diag=True, modes=((0,2),), track_modes=((0,2),), seed_noise=.002,
                       eta_i=eta_i, eta_e=eta_e)


@pytest.fixture
def mods(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t213_diag
    import t191_diag
    return t213_diag, t191_diag


def explicit(u, ex, ey, d, eta):
    """Ion moments from gathered marker values, written out from the brief's formulas."""
    vx, vy, w, xi = u[2:]
    k = .5*(vx*vx + vy*vy)
    power = vx*ex + vy*ey
    out = dict(particle=np.mean(w*k*vx), anchor=np.mean(w*k*ey), storage=np.mean(w*k*xi),
               work=np.mean(xi*w*power),
               source=np.mean(xi*k*(1-w)*(d*(1+eta*(k-1))*ey + vx*ex + vy*ey)))
    flat = np.mean(xi*k*(1-w)*(d*ey + vx*ex + vy*ey))
    grad = np.mean(xi*k*(1-w)*d*eta*(k-1)*ey)
    return out, flat, grad


@pytest.mark.parametrize("eta", ETAS)
def test_moments(mods, eta):
    mod, flat_mod = mods
    import t171_work_cadence as cadence
    c = config(eta)
    m = B.load_markers(c)
    rng = np.random.default_rng(213)
    m["ele"][2] = rng.normal(size=c.n_ele)*.001
    m["ions"][4] = rng.normal(size=c.n_ion)*.01      # signed ion weights
    m["ions"][5] = rng.normal(size=c.n_ion)
    box = B._Device(c, "cpu", m)
    rec = mod.Recorder(box)
    with pytest.raises(ValueError):
        mod.Recorder(box)
    box.reset_slot()
    box.diag_enqueue()
    box.step()
    box.diag_enqueue()
    box.fetch(2)
    saved = rec.diagnostics()
    keys = {ch+"_my" for ch in flat_mod.CHANNELS} | set(flat_mod.MOMENTS) | {"ni", "ne"}
    assert set(saved) == keys
    assert all(len(v) == 2 for v in saved.values())
    m.update(box.state())
    u = m["ions"]
    ex, ey = (cadence.gather(f.numpy(), u[0], u[1], c.lx, c.ly) for f in (box.ex, box.ey))
    ref, flat, grad = explicit(u, ex, ey, c.d, eta)
    for key, v in ref.items():
        np.testing.assert_allclose(saved[key][1], v, rtol=1e-10, atol=1e-15)
    if eta:
        assert abs(grad) > 1e-3*(abs(flat)+abs(grad))
        assert abs(saved["source"][1]-flat) > 1e-3*abs(saved["source"][1])
        np.testing.assert_allclose(saved["source"][1]-flat, grad, rtol=1e-6, atol=1e-15)


@pytest.mark.parametrize("kw", [dict(eta_i=.25), dict(eta_i=1.), dict(eta_e=.5),
                                dict(eta_i=.5, eta_e=.5)])
def test_rejects_unsupported_eta(mods, kw):
    mod, _ = mods
    c = replace(config(), **kw)
    box = B._Device(c, "cpu", B.load_markers(c))
    with pytest.raises(ValueError):
        mod.Recorder(box)


@pytest.mark.parametrize("eta", ETAS)
def test_batch(mods, eta):
    mod, flat_mod = mods
    c = config(eta)
    recs = []
    res = B.run_box(c, device="cpu", check_initial=lambda box: recs.append(mod.Recorder(box)))
    assert res.complete and len(res.t) == 9 and len(recs) == 1
    data = recs[0].diagnostics()
    assert all(len(v) == 9 for v in data.values())
    plain = B.run_box(c, device="cpu")
    for key in ("q_i", "q_e", "gamma_i", "gamma_e", "field_energy"):
        np.testing.assert_array_equal(getattr(plain, key), getattr(res, key))
    if eta == 0:
        flat = []
        B.run_box(c, device="cpu", check_initial=lambda box: flat.append(flat_mod.Recorder(box)))
        ref = flat[0].diagnostics()
        assert set(data) == set(ref)
        for key, v in ref.items():
            np.testing.assert_allclose(data[key], v, rtol=1e-10, atol=1e-12*np.abs(v).max())
