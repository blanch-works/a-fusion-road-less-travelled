"""T-193 Colab platform-repeat scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
import importlib
import json
import shutil
from pathlib import Path

import pytest

import test_t191_score as b

SOURCES = {"lhd_box2d.py": "b1" * 32, "t191_diag.py": "d1" * 32}
REMOTE_SOURCES = {"src/opentrap/lhd_box2d.py": "b1" * 32, "scripts/t191_diag.py": "d1" * 32,
                  "reference.json": "e1" * 32}
VERSIONS = dict(gpu="NVIDIA A100-SXM4-40GB, 550.54.15", python="3.11.13", numpy="2.0.2", scipy="1.14.1",
                warp="1.8.0")


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t193_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)                    # small complex histories on disk
    return scorer


def edit_json(p, f):
    obj = json.loads(p.read_text())
    f(obj)
    p.write_text(json.dumps(obj))


def hash_checks(mod, raw=True):
    return {k: (raw if k in mod.RAW else True) for k in mod.HASH_KEYS}


def c_meta(mod, seed, raw, extra):
    def f(meta):
        ms = meta["matched_start"]
        ms["gpu_vs_local"] = ms.pop("t169_relative")
        ms["gpu_vs_local"].update(phi=2e-6, db=1e-6, e=3e-6)
        ms.update(experiment="T-193", hash_checks=hash_checks(mod, raw))
        if not raw:
            ms.update(ions_sha256="c1" * 32, electrons_sha256="c3" * 32, weights_sha256="c2" * 32)
        meta.update(config_check={"identical": True, "reference": f"T-191 seed{seed} local"}, sources=REMOTE_SOURCES,
                    devices=["cuda:0"], calls=1, wall_seconds=3900.0)
        if extra:
            extra(meta)
    return f


def write_colab(mod, root, seed, scale, *, raw=True, meta_mut=None, diag_mut=None, plat_mut=None):
    d = b.write_run(mod, root / "scratch", seed, scale, meta_mut=c_meta(mod, seed, raw, meta_mut), diag_mut=diag_mut)
    dst = root / "logs" / "t193" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-193", elapsed=4100.0, versions=dict(VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, c=1.26, **kw):
    """Local T-191 synthetic runs (scales 1.2, 1.05) with their saved score, then the Colab repeat of one seed."""
    b.build(mod, root, with_s2=seed == 2)
    for s in (1, 2) if seed == 2 else (1,):
        edit_json(root / "logs" / "t191" / f"seed{s}_i512_e256" / "run.json", lambda m: m.update(sources=SOURCES))
    t191 = importlib.import_module("t191_score")
    assert t191.main(["--root", str(root)] + (["--seed1-only"] if seed == 1 else [])) == 0
    write_colab(mod, root, seed, c, **kw)


def outputs(root):
    return [(root / "findings" / f"t193_seed{s}.json").exists() for s in (1, 2)]


def test_seed1_bitwise_start_all_hit(mod, tmp_path):
    build(mod, tmp_path)
    saved = (tmp_path / "findings" / "t191_seed1.json").read_bytes()
    assert mod.main(["--root", str(tmp_path)]) == 0                    # --seed defaults to 1
    assert outputs(tmp_path) == [True, False]
    assert (tmp_path / "findings" / "t191_seed1.json").read_bytes() == saved
    assert not list((tmp_path / "findings").glob("*.tmp"))
    out = json.loads((tmp_path / "findings" / "t193_seed1.json").read_text())
    assert out["test"] == "T-193" and out["seed"] == 1
    assert out["inputs"]["local_saved_score"]["path"] == "findings/t191_seed1.json"
    assert out["start"]["identity"] == "bitwise" and all(out["start"]["recorded_equal_to_local"].values())
    f = out["primary"]["forecasts"]
    assert f["D_shift_lt_10pct"]["abs_shift"] == pytest.approx(.05) and f["D_shift_lt_10pct"]["verdict"] == "HIT"
    assert f["qe_shift_lt_10pct"]["verdict"] == "HIT" and f["elapsed_lt_5801"]["verdict"] == "HIT"
    c = out["primary"]["comparison"]
    assert c["qe_minus_ge"]["magnetic"]["C_over_L"] == pytest.approx(1.05)
    assert c["qe"]["electric"]["C_minus_L"] == pytest.approx(.8 * 1.2 * .05)
    assert out["secondary"]["comparison"]["D"]["total"]["abs_shift"] == pytest.approx(.05)
    assert set(out["secondary"]["development_flags"]) == {"L", "C"}
    d = out["primary"]["diagnostics"]
    assert d["C_minus_L"]["anchor"]["mean"] == pytest.approx(.8 * 1.2 * .05)
    assert d["C_minus_L"]["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * 1.2 * .05 * 1.5)
    assert out["bitwise_equal"] == {"series": False, "diagnostics": False}
    assert out["cost"]["C_elapsed_over_L_wall"] == pytest.approx(4100 / 870)
    assert out["sources"] == SOURCES and out["platform"]["versions"]["gpu"].startswith("NVIDIA A100")
    assert out["L_vs_saved_t191"]["development_means"] is True


def test_seed2_quantised_start_final_reference_and_miss(mod, tmp_path):
    build(mod, tmp_path, seed=2, c=1.05 * 1.2, raw=False, plat_mut=lambda p: p.update(elapsed=5801.0))
    assert mod.main(["--root", str(tmp_path)]) == 2                    # no seed-1 repeat
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t193_seed2.json").read_text())
    assert out["inputs"]["local_saved_score"]["path"] == "findings/t191_score.json"
    assert out["start"]["identity"] == "quantised" and not out["start"]["recorded_equal_to_local"]["ions_sha256"]
    f = out["primary"]["forecasts"]
    assert f["D_shift_lt_10pct"]["abs_shift"] == pytest.approx(.2) and f["D_shift_lt_10pct"]["verdict"] == "MISS"
    assert f["qe_shift_lt_10pct"]["verdict"] == "MISS" and f["elapsed_lt_5801"]["verdict"] == "MISS"


def test_numeric_type_only_config_difference_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config"].update(nx=96.0, n_ion=float(m["config"]["n_ion"])))
    assert mod.main(["--root", str(tmp_path)]) == 0


def test_forecasts_strict(mod):
    def fx(dl, dc, ql=1.0, qc=1.0):
        return {"D": {"total": {"L": dl, "C": dc}}, "qe": {"total": {"L": ql, "C": qc}}}
    v = mod.forecasts(fx(1.0, 1.0999, 1.0, 0.9001), 5800.9, 1)
    assert [x["verdict"] for x in v.values()] == ["HIT", "HIT", "HIT"]
    v = mod.forecasts(fx(1.0, 1.1001, 1.0, 0.8999), 5801.0, 1)
    assert [x["verdict"] for x in v.values()] == ["MISS", "MISS", "MISS"]
    v = mod.forecasts(fx(0.0, 1.0, -1.0, -1.0), 100.0, 2)
    assert [x["verdict"] for x in v.values()] == ["INCONCLUSIVE"] * 3
    assert mod.forecasts(fx(1.0, 1.0), 6000.0, 2)["elapsed_lt_5801"]["verdict"] == "MISS"


def test_hash_keys_match_t193_donor(mod):
    assert set(mod.HASH_KEYS) == {"ions_sha256", "electrons_sha256", "weights", "ions", "ele", "s", "radius",
                                  "nring", "phase"}


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _hc(k, v):
    return lambda m: m["matched_start"]["hash_checks"].__setitem__(k, v)


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_hc("weights", False)),
    dict(meta_mut=_hc("nring", False)),
    dict(meta_mut=lambda m: m["matched_start"]["hash_checks"].pop("phase")),
    dict(meta_mut=_hc("ions_sha256", 1)),
    dict(meta_mut=_hc("ions_sha256", False)),                           # claims differ, hashes equal
    dict(raw=False, meta_mut=_hc("electrons_sha256", True)),            # claims equal, hashes differ
    dict(meta_mut=_ms("weights_sha256", "c2" * 32)),                    # ions equal, weights differ
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_local"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"].update(t169_relative=dict(phi=0, db=0, e=0))),
    dict(meta_mut=_ms("experiment", "T-191")),
    dict(meta_mut=_ms("device", "cpu")),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-191 seed2 local")),
    dict(meta_mut=lambda m: m["config_check"].update(identical=1)),
    dict(meta_mut=lambda m: m["config"].update(d=.3)),
    dict(meta_mut=lambda m: m["config"].update(shape_correction=1)),
    dict(meta_mut=lambda m: m.update(devices=["cpu"])),
    dict(meta_mut=lambda m: m.update(test="T-193")),
    dict(meta_mut=lambda m: m.update(sources=dict(REMOTE_SOURCES, **{"src/opentrap/lhd_box2d.py": "0" * 64}))),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(plat_mut=lambda p: p["versions"].update(gpu="Tesla T4, 550.54.15")),
    dict(plat_mut=lambda p: p.update(test="T-191")),
    dict(plat_mut=lambda p: p.update(elapsed=3000.0)),                  # below the single-call wall time
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["quant_weights", "quant_ring", "hash_key", "hash_type", "raw_false_equal", "raw_true_differs",
        "weights_only", "gpu_field", "t169_kept", "experiment", "start_device", "cc_reference", "cc_identical",
        "config", "config_bool", "devices", "test", "solver_source", "platform_sources", "gpu", "platform_test",
        "elapsed", "band"])
def test_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t191_seed1.json").unlink(),
    lambda root, d: edit_json(root / "findings" / "t191_seed1.json", lambda o: o.update(seed1_only=False)),
    lambda root, d: edit_json(root / "findings" / "t191_seed1.json",
                              lambda o: o["seeds"]["seed1"]["primary"]["comparison"]["qe"]["total"].update(N=2.0)),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: [shutil.copyfile(root / "logs" / "t191" / "seed1_i512_e256" / p, d / p)
                     for p in ("series.npz", "diagnostics.npz")]
    and edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                    diagnostics_sha256=b.sha(d / "diagnostics.npz"))),
    lambda root, d: edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
], ids=["saved_missing", "saved_final", "saved_mean", "platform_missing", "series_altered", "local_copy", "state",
        "archive"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t193" / "seed1")
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
