from dataclasses import replace
from pathlib import Path
import json
import numpy as np
import pytest


@pytest.fixture
def split(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t229_split
    return t229_split


def test_configs(split):
    c = split.B.BoxConfig(d=.2, nx=96, ny=96, beta=.3, tau=1., em=True,
                          lx=3.19, ly=3.19, n_ion=128*96**2, n_ele=128*96**2, t_end=1.,
                          ion_grad_b=True, rng_seed=2, diag_every=87)
    w = replace(c, eta_e=.5, n_ion=512*96**2, n_ele=512*96**2, t_end=87000*c.dt)
    ref = json.loads(json.dumps(w.to_dict()))
    f, x = split.configs(c, ref)
    assert (x.eta_i, x.eta_e, x.n_steps) == (.25,.25,130500)
    assert abs(x.kappa_b-.1875) <= np.spacing(.1875)
    assert f.eta_e == f.eta_i == 0
    with pytest.raises(ValueError):
        split.configs(c, dict(ref, d=.25))
    with pytest.raises(ValueError):
        split.main(["--seed","1"])


def test_split_moments(split, monkeypatch):
    import t213_check
    monkeypatch.setattr(t213_check, "Recorder", split.Recorder)
    c = split.B.BoxConfig(d=.2, nx=16, ny=16, lx=.5, ly=.5, n_ion=4096, n_ele=2048,
                          beta=.3, tau=1., sigma=.645, eta_i=.25, eta_e=.25, em=True,
                          ion_grad_b=True, grid_fp32=True, rng_seed=213, diag_every=1,
                          dt_lh=.2, t_end=16*.2/np.sqrt(split.B.MASS_RATIO_D),
                          seed_mode=(1,2), seed_amp=.002, seed_noise=0.,
                          modes=((1,2),), track_modes=((1,2),))
    m = split.B.load_markers(c)
    for dt in (.2,.1):
        record = t213_check.run(replace(c,dt_lh=dt), m, lambda:False)
        assert record["history_identical"]
        assert max(record["max_error_over_limit"].values()) < 1
        assert record["old_source_max_error_over_limit"] > 1
    assert record["balance"]["error"] < .01


def test_resume(split, monkeypatch):
    monkeypatch.setattr(split, "dependencies", lambda: {})
    driver = split.driver
    old = driver.N_END, driver.TEST, driver.__file__
    def check(args, deps):
        assert args == split.ARGS
        assert driver.N_END == 130500 and driver.TEST == "T-229"
        assert driver.__file__ == split.__file__
        return 3
    monkeypatch.setattr(driver, "main", check)
    assert split.main([]) == split.main(split.ARGS) == 3
    assert old == (driver.N_END, driver.TEST, driver.__file__)
