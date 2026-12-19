"""T-164. Intercept the real production configuration before any box work."""
from dataclasses import asdict
import importlib
from pathlib import Path

import pytest


def test_seed_only(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    lab = importlib.import_module("t145_lhd_box")
    units = lab.all_units(128)
    keys = ["S2|d0.2|m256", "S2|d0.2|m256|seed2", "S2|d0.2|m256|seed3"]
    by_key = {key: s for key, stage, s in units if key in keys and stage == "prod2"}
    assert sorted(by_key) == sorted(keys)
    specs = [by_key[key] for key in keys]
    assert all(s["optional"] and s["ppc"] == 256 for s in specs)
    for seed, spec in ((2, specs[1]), (3, specs[2])):
        assert spec == {**specs[0], "switches": {**specs[0]["switches"], "rng_seed": seed}}

    class Captured(Exception):
        pass

    def capture(cfg, **kwargs):
        configs.append(asdict(cfg))
        raise Captured

    configs = []
    for spec in specs:
        with pytest.raises(Captured):
            lab.run_nl(spec, {"kre_peak": .325, "gamma_peak": .1743364}, {"run": capture})
    assert configs[0]["rng_seed"] == 1
    assert configs[0]["seed_noise"] == .001
    assert configs[0]["n_ion"] == configs[0]["n_ele"] == 256*96**2
    assert len(configs) == 3
    assert configs[1] == {**configs[0], "rng_seed": 2}
    assert configs[2] == {**configs[0], "rng_seed": 3}


def test_score_boundaries(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    decide = importlib.import_module("t164_seed_score").decide
    assert decide(dict(D=.1, qe=-.1, qi=.2)) == "matched physical starts"
    assert decide(dict(D=.15, qe=.11)) == "third draw"
    assert decide(dict(D=.01, qe=-.151)) == "ensemble first"


def test_synthetic_seed_score(monkeypatch, tmp_path):
    import json
    import numpy as np

    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    mod = importlib.import_module("t164_seed_score")
    f = tmp_path / "findings"
    series = tmp_path / "logs/t145_series"
    f.mkdir()
    series.mkdir(parents=True)
    rows = {}
    t = np.arange(201.)
    def save(seed, flux):
        key = mod.KEY if seed == 1 else mod.KEY+f"|seed{seed}"
        rows[key] = dict(d=.2, tau=1., beta=.3, sigma=.645, ppc=256, nx=96, box_L=3.19, dt_lh=.2,
                         k_cut_rho_e=1.04, kref_key="same", complete=True, flags=[], t_peak=10*seed,
                         sat_window=[10*seed+29, 180], switches={} if seed == 1 else {"rng_seed": seed})
        unit = np.ones_like(t)
        np.savez(series / (mod.base.safe_name(key)+".npz"), t=t, gi=.2*unit, ge=.2*unit, qi=unit,
                 qe=flux*unit, w2i=unit, w2e=unit, ky=[0, 1], kys=np.ones((len(t), 2)),
                 kb=[0, 65], ks=unit[:, None])
        (f / "t145_lhd_box.json").write_text(json.dumps(dict(rows=rows)))

    save(1, 1.)
    save(2, 2.)
    (f / "t157_saved_flux.json").write_text(json.dumps(dict(common_window=[40, 170])))
    (f / "t161_transport_audit.json").write_text(json.dumps(
        dict(runs={mod.KEY: dict(matched=dict(D=1, qe=1, qi=1))})))
    result = mod.score(tmp_path)
    assert result["seed1"]["absolute"] and result["seed2"]["absolute"] is None
    assert result["seed2"]["post"]["window"] == [50, 150]
    assert result["decision"] == "ensemble first"
    save(2, .88)
    (f / "t164_seed_score.json").write_text(json.dumps(mod.score(tmp_path)))
    save(3, 1.03)
    third = mod.score(tmp_path, third=True)
    assert third["range_over_seed1"]["qe"] == pytest.approx(.15)
    assert third["decision"] == "matched physical starts"
    save(3, 1.04)
    assert mod.score(tmp_path, third=True)["decision"] == "ensemble first"
    rows[mod.KEY+"|seed3"]["switches"]["rng_seed"] = 2
    (f / "t145_lhd_box.json").write_text(json.dumps(dict(rows=rows)))
    with pytest.raises(ValueError, match="wrong settings"):
        mod.score(tmp_path, third=True)
