"""Independent real-box checks. Select GPU only on a dedicated launcher slot."""
from pathlib import Path
import os
import numpy as np
import pytest
from opentrap import lhd_box2d as B


@pytest.fixture
def model(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t191_diag as mod
    c = B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=1024, n_ele=512,
                    tau=1., beta=.3, sigma=.645, em=True, ion_grad_b=True, grid_fp32=True,
                    t_end=16*.2/np.sqrt(B.MASS_RATIO_D), dt_lh=.2, diag_every=2,
                    ripple_diag=True, modes=((0,2),), track_modes=((0,2),), seed_noise=.002)
    return c, mod, os.getenv("T191_DEVICE", "cpu")


def test_moments_and_spectrum(model):
    c, mod, dev = model
    import t177_signed_flux as signed
    import t187_ion_flux as ion
    import t171_work_cadence as cadence
    m = B.load_markers(c)
    rng = np.random.default_rng(191)
    m["ele"][2] = rng.normal(size=c.n_ele)*.001
    m["ions"][5] = rng.normal(size=c.n_ion)
    box = B._Device(c, dev, m)
    rec = mod.Recorder(box)
    with pytest.raises(ValueError):
        mod.Recorder(box)
    box.reset_slot()
    box.diag_enqueue()
    box.step()
    box.diag_enqueue()
    box.fetch(2)
    saved = rec.diagnostics()
    ex, ey, db = box.ex.numpy(), box.ey.numpy(), box.db.numpy()
    m.update(box.state())
    u = m["ions"]
    fields = [cadence.gather(f, u[0], u[1], c.lx, c.ly) for f in (ex, ey)]
    for key, v in ion.moments(u, *fields, c.d).items():
        np.testing.assert_allclose(saved[key][1], v, rtol=1e-10, atol=1e-15)
    for key, src in signed.sources(c, m, 1, lambda: None).items():
        ref = signed.spectrum(src, db if key.endswith("_B") else ey)["by_abs_my"]
        np.testing.assert_allclose(saved[key+"_my"][1], ref, rtol=1e-5, atol=2e-6*max(map(abs, ref)))
    with pytest.raises(ValueError):
        mod.bands(np.zeros((1,8,16,16)), c, np.ones((1,14)))


def test_batch(model):
    c, mod, dev = model
    boxes = []
    res = B.run_box(c, device=dev, check_initial=lambda box: boxes.append(mod.Recorder(box)))
    data = boxes[0].diagnostics()
    assert res.complete and len(res.t) == 9
    for channel, arr in (("gi", res.gamma_i), ("qi", res.q_i),
                         ("ge_E", res.gamma_e-res.extra["gamma_e_db"]),
                         ("qe_E", res.q_e-res.extra["q_e_db"]),
                         ("ge_B", res.extra["gamma_e_db"]), ("qe_B", res.extra["q_e_db"])):
        np.testing.assert_allclose(data[channel+"_my"].sum(axis=1), arr, atol=1e-14, rtol=1e-9)
    idx = np.flatnonzero(np.flatnonzero(B.response_table(c)) == 2*(c.nx//2+1)).item()
    for name, key in (("ni", "nmi"), ("ne", "nme")):
        np.testing.assert_allclose(data[name][:,idx], res.extra["ripple"][key][:,0], rtol=1e-7, atol=1e-14)
    if dev == "cpu":
        plain = B.run_box(c, device=dev)
        for key in ("q_i", "q_e", "gamma_i", "gamma_e", "field_energy"):
            np.testing.assert_array_equal(getattr(plain, key), getattr(res, key))
