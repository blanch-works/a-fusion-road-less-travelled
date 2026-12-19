"""T-169 matched-start scorer: synthetic decisions, settings checks and missing data (no real outputs read)."""
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

BASE_SW = {"em": True, "ion_grad_b": True, "grid_fp32": True}


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t169_matched_score")


def row(ppc, seed=None, **over):
    r = dict(d=.2, tau=1., beta=.3, sigma=.645, ppc=ppc, nx=96, box_L=3.19, dt_lh=.2, k_cut_rho_e=1.04,
             kref_key="same", complete=True, counts=True, markers_per_species=ppc * 96 * 96, flags=[], t_peak=10.,
             sat_window=[39., 200.], switches=dict(BASE_SW))
    if seed is not None:
        r["switches"] = {**BASE_SW, "rng_seed": seed}
        r["matched_start"] = dict(recipe="T-167", seed=seed, ppc=ppc, passed=True, device="cuda:0",
                                  cpu_relative=dict(phi=1e-8, db=1e-8, e=1e-8),
                                  paired_relative=dict(phi=.001, db=.001, e=.001) if ppc == 256 else None)
    r.update(over)
    return r


def build(mod, root, values, rows_over=None, seeds=(1, 2), skip_series=()):
    """values[(ppc, seed)] = (D, qe, qi, ge); writes rows, series and the T-157 window."""
    f = root / "findings"
    s = root / "logs" / "t145_series"
    f.mkdir(parents=True, exist_ok=True)
    s.mkdir(parents=True, exist_ok=True)
    rows = {mod.BASELINE: row(256)}
    t = np.arange(301.)
    one = np.ones_like(t)
    for seed in seeds:
        for ppc in mod.PPCS:
            key = mod.run_key(ppc, seed)
            rows[key] = row(ppc, seed)
            D, qe, qi, ge = values[(ppc, seed)]
            gi = 2 * D * .2 - ge
            if key not in skip_series:
                np.savez(s / (mod.base.safe_name(key) + ".npz"), t=t, gi=gi * one, ge=ge * one, qi=qi * one,
                         qe=qe * one, w2i=one, w2e=one, ky=[0, 1], kys=np.ones((len(t), 2)), kb=[0, 65],
                         ks=one[:, None])
    for key, over in (rows_over or {}).items():
        if over is None:
            rows.pop(key, None)
        else:
            rows[key] = {**rows[key], **over}
    (f / "t145_lhd_box.json").write_text(json.dumps({"rows": rows}))
    (f / "t157_saved_flux.json").write_text(json.dumps({"common_window": [50., 150.]}))
    return rows


def vals(r1, r2, base=(1e-3, 2., 1., .1)):
    """Ratios (D, qe, qi) per seed applied to 256 relative to 128."""
    D, qe, qi, ge = base
    out = {}
    for seed, (rD, rq, ri) in ((1, r1), (2, r2)):
        out[(128, seed)] = (D, qe, qi, ge)
        out[(256, seed)] = (D * rD, qe * rq, qi * ri, ge)
    return out


def test_persistent(mod, tmp_path):
    build(mod, tmp_path, vals((1.3, 1.25, 1.1), (1.21, 1.4, .9)))
    out = mod.analyse(tmp_path)
    assert out["summary"] == "persistent sensitivity"
    p = out["pairs"]["seed1"]
    assert p["prediction"]["verdict"] == "HIT"
    assert p["comparison"]["post"]["ratio_256_over_128"]["D"] == pytest.approx(1.3)
    assert p["comparison"]["post"]["ratio_256_over_128"]["qi"] == pytest.approx(1.1)
    assert p["comparison"]["post"]["qe_minus_ge_256_minus_128"] == pytest.approx(2 * .25)
    assert p["m128"]["post"]["window"] == [40., 140.]
    assert p["m128"]["absolute"]["window"] == [50., 150.]
    assert p["comparison"]["absolute"] is not None
    json.dumps(out, allow_nan=False)


def test_small_gap(mod, tmp_path):
    build(mod, tmp_path, vals((1.1, .9, 2.), (1.0, 1.05, 1.)))
    assert mod.analyse(tmp_path)["summary"] == "small observed gap"


def test_mixed(mod, tmp_path):
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1.0, 1.0, 1.)))
    out = mod.analyse(tmp_path)
    assert out["summary"] == "mixed"
    assert out["pairs"]["seed2"]["prediction"]["verdict"] == "MISS"


def test_threshold_edges(mod):
    assert mod.pair_prediction({"D": 1.2, "qe": 1.5})["verdict"] == "MISS"
    assert mod.pair_prediction({"D": 1.2001, "qe": 1.5})["verdict"] == "HIT"
    assert mod.small_gap({"D": 1.1, "qe": .9})
    assert not mod.small_gap({"D": 1.11, "qe": 1.})
    # one quantity above, one below: not a hit, not small
    r = {"D": 1.5, "qe": 1.0}
    pairs = {f"seed{s}": {"comparison": {"post": {"ratio_256_over_128": r}}} for s in (1, 2)}
    assert mod.summarise(pairs) == "mixed"


def test_seed1_only_interim(mod, tmp_path):
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1., 1., 1.)), seeds=(1,))
    out = mod.analyse(tmp_path, seed1_only=True)
    assert list(out["pairs"]) == ["seed1"] and out["summary"] is None and out["interim_seed1_only"]
    with pytest.raises(mod.Invalid, match="row missing"):
        mod.analyse(tmp_path)


def test_main_writes_only_when_ready(mod, tmp_path):
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1., 1., 1.)), seeds=(1,))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (tmp_path / "findings" / "t169_matched_score.json").exists()
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 0
    assert (tmp_path / "findings" / "t169_seed1_score.json").exists()
    assert not (tmp_path / "findings" / "t169_matched_score.json").exists()
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1., 1., 1.)))
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert json.loads((tmp_path / "findings" / "t169_matched_score.json").read_text())["summary"] == "mixed"


BAD = [
    ("weight", {"counts": False}, "weight criterion"),
    ("paired", {"matched_start": {**row(256, 1)["matched_start"],
                                  "paired_relative": dict(phi=.01, db=0, e=0)}}, "paired_relative"),
    ("nx", {"nx": 128, "markers_per_species": 256 * 128 * 128}, "changed control nx"),
    ("kcut", {"k_cut_rho_e": 1.5}, "changed control k_cut_rho_e"),
    ("dt", {"dt_lh": .1}, "changed control dt_lh"),
    ("incomplete", {"complete": False}, "not complete"),
    ("counts", {"markers_per_species": 1}, "markers_per_species"),
    ("ppc", {"ppc": 128}, "ppc"),
    ("em", {"switches": {**BASE_SW, "em": False, "rng_seed": 1}}, "switches differ"),
    ("f32", {"switches": {"em": True, "ion_grad_b": True, "rng_seed": 1}}, "switches differ"),
    ("noseed", {"switches": dict(BASE_SW)}, "explicit rng_seed"),
    ("wrongseed", {"switches": {**BASE_SW, "rng_seed": 2}}, "explicit rng_seed"),
    ("nometa", {"matched_start": None}, "matched_start metadata missing"),
    ("recipe", {"matched_start": {"recipe": "T-166", "seed": 1, "ppc": 256, "passed": True}}, "recipe"),
    ("failed", {"matched_start": {"recipe": "T-167", "seed": 1, "ppc": 256, "passed": False}}, "passed"),
    ("metappc", {"matched_start": {"recipe": "T-167", "seed": 1, "ppc": 128, "passed": True}}, "matched_start ppc"),
]


@pytest.mark.parametrize("label,over,msg", BAD, ids=[b[0] for b in BAD])
def test_settings_rejected(mod, tmp_path, label, over, msg):
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1., 1., 1.)), rows_over={"S2|d0.2|m256|fixed1": over})
    with pytest.raises(mod.Invalid, match=msg):
        mod.analyse(tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (tmp_path / "findings" / "t169_matched_score.json").exists()


def test_missing_data(mod, tmp_path):
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1., 1., 1.)), rows_over={mod.BASELINE: None})
    with pytest.raises(mod.Invalid, match="baseline"):
        mod.analyse(tmp_path)
    build(mod, tmp_path / "b", vals((1.3, 1.3, 1.), (1., 1., 1.)), skip_series=("S2|d0.2|m128|fixed2",))
    with pytest.raises(mod.Invalid, match="series"):
        mod.analyse(tmp_path / "b")
    build(mod, tmp_path / "c", vals((1.3, 1.3, 1.), (1., 1., 1.)),
          rows_over={"S2|d0.2|m128|fixed1": {"t_peak": 250.}})
    with pytest.raises(mod.Invalid, match="primary age"):
        mod.analyse(tmp_path / "c")


def test_absolute_not_covered(mod, tmp_path):
    build(mod, tmp_path, vals((1.3, 1.3, 1.), (1.3, 1.3, 1.)),
          rows_over={"S2|d0.2|m256|fixed2": {"sat_window": [60., 200.], "t_peak": 35.}})
    out = mod.analyse(tmp_path)
    p = out["pairs"]["seed2"]
    assert p["m256"]["absolute"] is None and p["comparison"]["absolute"] is None
    assert p["comparison"]["post"] is not None
    assert out["summary"] == "persistent sensitivity"
