"""T-175 donor identity and unequal marker normalisation on both CPU grid paths."""
from dataclasses import replace
import importlib
from pathlib import Path

import numpy as np
import pytest

from opentrap import lhd_box2d as B


@pytest.fixture
def start(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    B._ensure_warp_init()
    return importlib.import_module("t175_start")


def base(single=True):
    return B.BoxConfig(d=.2, nx=16, ny=16, lx=.5, ly=.5, n_ion=512, n_ele=512,
                       t_end=.1, tau=1., beta=.3, sigma=.645, em=True, ion_grad_b=True,
                       grid_fp32=single, seed_noise=.001, modes=((1, 2),), seed_mode=(1, 2), seed_amp=.002)


@pytest.mark.parametrize("ni,ne", [(512, 1024), (1024, 512)])
def test_rng_history(start, ni, ne):
    cfg = replace(base(), n_ion=ni, n_ele=ne)
    m = {n: B.load_markers(replace(cfg, n_ion=n, n_ele=n)) for n in (ni, ne)}
    expected = {n: start.density.fingerprint(v) for n, v in m.items()}
    both = start.mix(cfg, B.load_markers, expected, lambda: None)
    np.testing.assert_array_equal(both["ions"], m[ni]["ions"])
    assert start.electron_sha(both) == start.electron_sha(m[ne])
    assert start.electron_sha(both) != start.electron_sha(B.load_markers(cfg))
    with pytest.raises(ValueError, match="donor"):
        start.mix(cfg, B.load_markers, {**expected, ne: "bad"}, lambda: None)


def measure(cfg, m):
    box = B._Device(cfg, "cpu", m)
    sums, _, _ = box.diagnose()
    f = box.fields_numpy()
    flux = sums[[2, 3, 8, 9]] / np.array([cfg.n_ion, cfg.n_ion, cfg.n_ele, cfg.n_ele])
    return (*f, *flux)


@pytest.mark.parametrize("single", [False, True])
def test_duplicate_either_species(start, single):
    cfg = base(single)
    m = B.load_markers(cfg)
    # Controlled quadrature between the ion and electron density waves gives
    # nonzero fluxes in the initial state without relying on a noisy denominator.
    m["ele"][2] = .001*np.sin(2*np.pi*(m["ele"][0]/cfg.lx + 2*m["ele"][1]/cfg.ly))
    control = measure(cfg, m)
    for key in ("ions", "ele"):
        keys = ("ions",) if key == "ions" else start.ELECTRON
        doubled = {k: np.concatenate([v, v], axis=-1) if k in keys else v for k, v in m.items()}
        cfg2 = replace(cfg, n_ion=doubled["ions"].shape[1], n_ele=doubled["ele"].shape[1])
        result = measure(cfg2, doubled)
        assert min(np.linalg.norm(x) for x in control) > 1e-12
        errors = [float(np.linalg.norm(x-y)/np.linalg.norm(x)) for x, y in zip(control, result)]
        print("fp32", single, key, "relative errors Ex Ey db gi qi ge qe", errors)
        assert max(errors) < 1e-5
