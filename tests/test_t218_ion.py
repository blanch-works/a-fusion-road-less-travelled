"""T-218. Mock start and restart and synthetic histories, all in temporary folders."""
from dataclasses import replace
from types import SimpleNamespace
import json

import numpy as np
import pytest

import test_t191_counts as counts
from test_t191_counts import D
import test_t214_score as old
from test_t214_score import mod


def test_driver_resume_and_cleanup(D, tmp_path):
    import t218_ion as new
    cfg = counts.Cfg(rng_seed=2)
    ref = {"config": {"rng_seed": 2}}
    pause = counts.Pause()
    original = lambda c: c
    ion = SimpleNamespace(ion_config=original, mixed_config=original, replace=replace, NEW=set(old.NEW),
                          flat=SimpleNamespace(driver=D, B=SimpleNamespace(BoxConfig=counts.Cfg)))
    with pytest.raises(ValueError):
        new.run(ion, {"config": {"rng_seed": 1}})

    def run(box):
        assert ion.ion_config(cfg).n_steps == 174000
        assert new.MODULE in ion.NEW
        return counts.run(D, tmp_path, counts.deps(D, box, pause, cfg=cfg), seed=2, electrons=512)

    ion.main = lambda: run(counts.Box(on_batch=lambda n: setattr(pause, "on", n > 87000)))
    assert new.run(ion, ref) == 3
    assert D.N_END == 87000 and D.TEST == "T-191" and ion.ion_config is original
    pause.on = False
    ion.main = lambda: run(counts.Box())
    assert new.run(ion, ref) == 0
    out = tmp_path/"out"
    r = json.loads((out/"run.json").read_text())
    assert r["test"] == "T-218" and r["n_samples"] == 2001 and r["calls"] == 2
    for name in ("series", "diagnostics"):
        np.testing.assert_array_equal(counts.load(out/(name+".npz"))["step"], np.arange(2001)*87)


def make(mod, root, bad=None, peak=1140):
    old.build(mod, root, seed=2)
    path = root/"logs/t214/seed2"
    r = json.loads((path/"run.json").read_text())
    plat = json.loads((path/"platform.json").read_text())
    ext = root/"scripts/t218_ion.py"
    ext.write_text("# synthetic entry point")
    r["sources"]["scripts/t218_ion.py"] = old.sha(ext)
    r.update(test="T-218", n_samples=2001, n_steps=174000)
    r["config"]["t_end"] = r["config_changes"]["t_end"] = r["dt"]*174000
    plat["sources"] = r["sources"]
    for name in ("series", "diagnostics"):
        file = path/(name+".npz")
        a = counts.load(file)
        for k, v in a.items():
            if k != "ky":
                a[k] = np.concatenate([v, v[1:]])
        a["step"] = np.arange(2001, dtype=np.int64)*87
        if name == "series":
            a["t"] = a["step"]*r["dt"]
            a["W"][:] = 1e-12
            a["W"][976], a["W"][peak] = 1e-5, 2e-5
            if bad == "time":
                a["t"][1750] += 1e-4
        else:
            if bad == "step":
                a["step"][1900] -= 87
            if bad == "bands":
                a["qe_E_my"][1500, 0] += 1e7
            r["diagnostics_shapes"] = {k: list(v.shape) for k, v in a.items()}
        np.savez(file, **a)
        r[name+"_sha256"] = old.sha(file)
    if bad == "module":
        ext.write_text("tampered")
    if bad == "duration":
        r["config"]["t_end"] /= 2
    if bad == "driver":
        r["test"] = "T-191"
    (path/"run.json").write_text(json.dumps(r))
    (path/"platform.json").write_text(json.dumps(plat))


@pytest.mark.parametrize("peak", [1140, 1920])
def test_full_peak(mod, tmp_path, peak):
    import t218_score as new
    make(mod, tmp_path, peak=peak)
    assert new.main(tmp_path) == 0
    report = json.loads((tmp_path/"findings/t218_seed2.json").read_text())
    assert report["test"] == "T-218" and report["prefix_development"]["index_peak"] == 976
    assert report["primary"]["development"]["J"]["index_peak"] == peak
    assert report["primary"]["forecasts"]["gate"]["passed"] == (peak == 1140)
    assert report["timing_forecast"]["verdict"] == ("HIT" if peak == 1140 else "MISS")
    assert not any(old.outputs(tmp_path))


@pytest.mark.parametrize("bad", ["time", "step", "bands", "module", "duration", "driver"])
def test_reject(mod, tmp_path, bad):
    import t218_score as new
    make(mod, tmp_path, bad=bad)
    assert new.main(tmp_path) == 2
    assert not (tmp_path/"findings/t218_seed2.json").exists()
