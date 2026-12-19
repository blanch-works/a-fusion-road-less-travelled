from dataclasses import replace
from pathlib import Path
import pytest
import numpy as np


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t229_checkpoint
    return t229_checkpoint


def test_real_resume(mod, tmp_path):
    b = mod.split.B
    c = b.BoxConfig(d=.2, nx=16, ny=16, lx=.5, ly=.5, n_ion=4096, n_ele=2048,
                    beta=.3, tau=1., sigma=.645, eta_i=.25, eta_e=.25, em=True,
                    ion_grad_b=True, grid_fp32=True, rng_seed=213, diag_every=1,
                    dt_lh=.2, t_end=16*.2/np.sqrt(b.MASS_RATIO_D),
                    seed_mode=(1,2), seed_amp=.002, seed_noise=0.,
                    modes=((1,2),), track_modes=((1,2),))
    terminal = tmp_path/"terminal.npz"
    pause = tmp_path/"working.npz"
    run = mod.capture(b.run_box, terminal)
    kw = dict(device="cpu", check_initial=lambda box:None, max_graph_steps=2,
              batch_seconds=0., snapshot=pause)
    partial = run(c, progress=lambda info:True, **kw)
    assert not partial.complete and pause.exists() and not terminal.exists()
    done = run(c, progress=lambda info:False, **kw)
    assert done.complete and terminal.exists() and not pause.exists()
    with pytest.raises(FileExistsError):
        run(c, progress=lambda info:False, **kw)
    longer = replace(c,t_end=24*c.dt)
    direct = b.run_box(longer, **kw)
    resumed = b.run_box(longer, **dict(kw, snapshot=terminal))
    for k in ("t","field_energy","q_e","q_i","gamma_i","ky_spectrum"):
        np.testing.assert_allclose(getattr(resumed,k), getattr(direct,k), rtol=1e-10, atol=1e-14)
    for x,y in [(direct.modes,resumed.modes),(direct.extra["db_modes"],resumed.extra["db_modes"])]:
        for k in x:
            np.testing.assert_allclose(x[k],y[k],rtol=1e-10,atol=1e-14)


def test_backup(mod, tmp_path):
    a,b = tmp_path/"a",tmp_path/"copy"/"b"
    a.write_bytes(b"first")
    sha = mod.driver.sha(a)
    mod.backup(a,b,sha)
    mod.backup(a,b,sha)
    b.write_bytes(b"other")
    with pytest.raises(ValueError):
        mod.backup(a,b,sha)
    assert b.read_bytes() == b"other"
