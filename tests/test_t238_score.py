"""CPU-only checks of the T-238 coverage exception."""
import importlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def mod(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t238_score")


@pytest.mark.parametrize("r,peak,ok,expected", [
    (.05, 1378, True, ("HIT", "MISS")),
    (.50, 1378, True, ("MISS", "HIT")),
    (.12, 1378, True, ("HIT", "HIT")),
    (.12, 1510, True, ("INCONCLUSIVE",)*2),
    (.12, 1378, False, ("INCONCLUSIVE",)*2),
])
def test_locked(mod, r, peak, ok, expected):
    arms = {k: dict(energy=dict(S_particle=v)) for k, v in (("split", r), ("W", 1.))}
    devs = dict(split=dict(passed=True), W=dict(passed=ok, reason="test"))
    result = mod.gated(arms, devs, peak)
    assert tuple(result[k]["verdict"] for k in mod.prev.FORECASTS) == expected
    assert devs["split"]["passed"]


@pytest.mark.parametrize("change", ["ky", "dtype", "zero", "shape", "extra"])
def test_prefix(mod, tmp_path, change):
    x, y = tmp_path/"old.npz", tmp_path/"new.npz"
    a = dict(ky=np.array([2., 4.]), data=np.arange(6.).reshape(3, 2))
    np.savez(x, **a)
    a["data"] = np.vstack([a["data"], [6., 7.]])
    np.savez(y, **a)
    mod.same_prefix(x, y)
    if change == "ky":
        a["ky"] = np.arange(3.)
    elif change == "dtype":
        a["data"] = a["data"].astype("f4")
    elif change == "zero":
        a["data"][0, 0] = -0.
    elif change == "shape":
        a["data"] = a["data"].reshape(4, 1, 2)
    else:
        a["bad"] = [1.]
    np.savez(y, **a)
    with pytest.raises(ValueError):
        mod.same_prefix(x, y)


@pytest.mark.parametrize("higher", [False, True])
def test_score_from_archives(mod, monkeypatch, tmp_path, higher):
    import test_t229_score as fixture

    old, new = [tmp_path / f"logs/t{i}/seed2" for i in (229, 238)]
    mirror = tmp_path/"mirror"
    for name, path in dict(ROOT=tmp_path, PARENT=old, OUT=new, MIRROR=mirror).items():
        monkeypatch.setattr(mod, name, path)
    p = mod.prev
    monkeypatch.setattr(p.t191, "N_MODES", 4)
    peak = 1378*87*p.sc.DT
    ctl = fixture.setup(p, tmp_path, monkeypatch, peak=peak)
    base = mod.read(old/"run.json")
    parent = p.compare_runs(p.load_split(tmp_path, ctl), ctl)
    assert parent["scheduling"]["branch"] == "continuation_review"
    (tmp_path/"findings/t229_seed2.json").write_text(json.dumps(parent))
    (old/"terminal.npz").write_bytes(b"test terminal")
    for script in ("t229_checkpoint.py", "t238_extend.py"):
        (tmp_path/"scripts"/script).write_text("# fixture")
    sources = dict(base["sources"])
    for key in ("scripts/t238_extend.py", "scripts/t229_checkpoint.py", "findings/t229_seed2.json"):
        sources[key] = mod.sha(tmp_path/key)
    for key in ("terminal.npz", "run.json"):
        sources["parent/"+key] = mod.sha(old/key)
    shutil.copytree(old/"start", new/"start")
    _, z, diag = fixture.arm(p, 161820, .3, peak=peak)
    # The synthetic storage ramp depends on record length. Resume the saved prefix.
    for key, values in (("series", z), ("diagnostics", diag)):
        with np.load(old/(key+".npz")) as original:
            for k in original.files:
                values[k][:len(original[k])] = original[k]
    z["W"][1600] = z["W"][1378]*(2 if higher else 1)
    np.savez(new/"series.npz", **z)
    np.savez(new/"diagnostics.npz", **diag)
    end = 161820*base["dt"]
    cfg = dict(base["config"], t_end=end)
    data = dict(base, test="T-238", sources=sources, n_steps=161820, n_samples=1861,
                config=cfg, config_changes=dict(base["config_changes"], t_end=end),
                series_sha256=mod.sha(new/"series.npz"), diagnostics_sha256=mod.sha(new/"diagnostics.npz"),
                **fixture.diag_meta(diag, 1861))
    (new/"run.json").write_text(json.dumps(data))
    state = dict(mod.read(old/"state.json"), header=dict(config=cfg, sources=sources), wall_seconds=9000.)
    (new/"state.json").write_text(json.dumps(state))
    shutil.copytree(new, mirror)
    score = mod.score(ctl, parent, base)
    assert score["primary"]["forecasts"]["gate"]["passed"] is (not higher)
    assert score["primary"]["development"]["split"]["index_peak"] == 1378
    assert score["full_record_peak"]["index_peak"] == (1600 if higher else 1378)
    assert score["primary"]["arms"]["split"]["energy"]["S_particle"] == pytest.approx(.3)
    (mirror/"run.json").write_text("{}")
    with pytest.raises(ValueError, match="mirror"):
        mod.metadata(base, data)
