"""Check production count pairing against archived start hashes, without stepping."""
import json
from pathlib import Path
from dataclasses import replace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def start(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    if not (ROOT/"logs/t190/seed2_m512.npz").exists():
        pytest.skip("requires the local T-190 and T-169 field archives")
    import t191_start
    return t191_start


@pytest.mark.parametrize("seed,nel", [(1,256),(2,256),(1,512),(2,512)])
def test_pair(start, seed, nel, tmp_path):
    import t172_dense_run as baseline
    import t175_species_run as species
    rows = str(ROOT/"findings/t145_lhd_box.json")
    cfg, _ = species.donor_config(rows, baseline.real_deps(rows), seed)
    cfg = replace(cfg, n_ion=512*96**2, n_ele=nel*96**2)
    trial = start.CountStart(ROOT, cfg, tmp_path, lambda: True, InterruptedError)
    assert trial.e == nel and trial.high["passed"]
    assert trial.expected_e == (trial.high["electrons_sha256"] if nel == 512 else
            json.loads((ROOT/f"logs/t{175 if seed == 1 else 182}/i128_e256/run.json").read_text())
            ["matched_start"]["electrons_sha256"])
    with pytest.raises(InterruptedError):
        trial.prepare({})
    with pytest.raises(InterruptedError):
        trial.verify(None)
    trial.pause = lambda: False
    with pytest.raises(ValueError, match="expected production"):
        from types import SimpleNamespace
        trial.verify(SimpleNamespace(dev="cpu"))
    with pytest.raises(ValueError, match="unexpected"):
        start.CountStart(ROOT, replace(cfg, n_ion=cfg.n_ion-1), tmp_path, lambda: False, InterruptedError)


def test_equal_load_rejects_wrong_fingerprint(start, tmp_path, monkeypatch):
    from opentrap.lhd_box2d import BoxConfig
    cfg = BoxConfig(d=.2, lx=.5, ly=.5, nx=96, ny=96, n_ion=512*96**2, n_ele=512*96**2,
                    tau=1., beta=.3, sigma=.645, rng_seed=1, t_end=1.)
    trial = start.CountStart(ROOT, cfg, tmp_path, lambda: False, InterruptedError)
    monkeypatch.setattr(start.recipe, "fingerprint", lambda m: "bad")
    with pytest.raises(ValueError, match="load mismatch"):
        trial.prepare({"ions": np.empty((6, 0))})
