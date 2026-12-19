"""T-194 A100 512/512 vs A100 512/256 scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
import importlib
import json
import shutil
from pathlib import Path

import pytest

import test_t191_score as b
import test_t193_score as t3

H_E = {s: f"{s}4" * 32 for s in (1, 2)}                       # T-190 seed<s>|m512 electron fingerprints


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t194_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def h_meta(mod, seed, raw, extra):
    def f(meta):
        n = 512 * 96 * 96
        ms = meta["matched_start"]
        ms["gpu_vs_low"] = ms.pop("t169_relative")
        ms["gpu_vs_low"].update(phi=2e-6, db=1e-6, e=3e-6)
        ms.update(experiment="T-194", electron_ppc=512, electrons_sha256=H_E[seed],
                  hash_checks=t3.hash_checks(mod, raw))
        if not raw:
            ms.update(ions_sha256="c1" * 32, weights_sha256="c2" * 32, electrons_sha256="c4" * 32)
        meta.update(combo=f"seed{seed}_i512_e512", electron_ppc=512, sources=t3.REMOTE_SOURCES, devices=["cuda:0"],
                    calls=1, wall_seconds=7800.0, config_check={"identical": True, "reference": f"T-193 seed{seed} A100"})
        meta["config"]["n_ele"] = meta["config_changes"]["n_ele"] = n
        if extra:
            extra(meta)
    return f


def write_high(mod, root, seed, scale, *, raw=True, meta_mut=None, diag_mut=None, plat_mut=None):
    d = b.write_run(mod, root / "scratch", seed, scale, meta_mut=h_meta(mod, seed, raw, meta_mut),
                    diag_mut=diag_mut or (lambda z: z.__setitem__("storage", z["storage"] + .5)))
    dst = root / "logs" / "t194" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-194", elapsed=8000.0, versions=dict(t3.VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, c=1.26, h=1.26 * 1.25, *, raw=True, h_raw=None, **kw):
    """Local T-191, saved T-191, A100 T-193 repeat and its saved score; then the A100 512/512 run of one seed."""
    t3.build(mod, root, seed=seed, c=c, raw=raw)
    t3.edit_json(root / "findings" / "t190_donors.json",
                 lambda o: [o["settings"][f"seed{s}|m512"].update(electrons_sha256=H_E[s]) for s in (1, 2)])
    assert importlib.import_module("t193_score").main(["--root", str(root), "--seed", str(seed)]) == 0
    write_high(mod, root, seed, h, raw=raw if h_raw is None else h_raw, **kw)


def outputs(root):
    return [(root / "findings" / f"t194_seed{s}.json").exists() for s in (1, 2)]


def test_seed1_bitwise_start_hits(mod, tmp_path):
    build(mod, tmp_path)
    saved = (tmp_path / "findings" / "t193_seed1.json").read_bytes()
    assert mod.main(["--root", str(tmp_path)]) == 0                    # --seed defaults to 1
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert (tmp_path / "findings" / "t193_seed1.json").read_bytes() == saved
    out = json.loads((tmp_path / "findings" / "t194_seed1.json").read_text())
    assert out["test"] == "T-194" and out["seed"] == 1 and out["config_differs_L_vs_H_in"] == ["n_ele"]
    assert out["inputs"]["t193_saved_score"]["path"] == "findings/t193_seed1.json"
    s = out["start"]
    assert s["identity_vs_t190"] == "bitwise" and all(s["recorded_equal_to_t190"].values())
    assert isinstance(s["start_archive_equal_to_L"], bool) and s["gpu_vs_low"]["e"] == 3e-6
    f = out["primary"]["forecasts"]
    assert f["D_ratio_gt_1"]["ratio"] == pytest.approx(1.25) and f["D_ratio_gt_1"]["verdict"] == "HIT"
    assert f["qe_ratio_gt_110"]["verdict"] == "HIT"
    c = out["primary"]["comparison"]
    assert c["qe"]["magnetic"]["L"] == pytest.approx(.2 * 1.26) and c["qe"]["magnetic"]["H_over_L"] == pytest.approx(1.25)
    assert c["qe_minus_ge"]["electric"]["H_minus_L"] == pytest.approx(.4 * 1.26 * .25)
    assert out["secondary"]["comparison"]["ge"]["total"]["H_over_L"] == pytest.approx(1.25)
    assert set(out["secondary"]["development_flags"]) == {"L", "H"}
    d = out["primary"]["diagnostics"]
    assert d["H_minus_L"]["storage"]["mean"] == pytest.approx(.5) and d["H_minus_L"]["particle"]["mean"] == 0
    assert d["H_minus_L"]["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * 1.26 * .25 * 1.5)
    assert out["cost"]["H_over_L_wall"] == pytest.approx(2.0)
    assert out["cost"]["H_over_L_elapsed"] == pytest.approx(8000 / 4100)
    assert out["runs"]["H"]["matched_start"]["electrons_sha256"] == H_E[1]
    assert out["runs"]["L"]["matched_start"]["electrons_sha256"] == "13" * 32
    assert out["sources"] == t3.SOURCES and out["platform"]["H"]["versions"] == out["platform"]["L"]["versions"]


def test_seed2_quantised_start_qe_miss(mod, tmp_path):
    build(mod, tmp_path, seed=2, h=1.26 * 1.05, raw=False)
    assert mod.main(["--root", str(tmp_path)]) == 2                    # no seed-1 T-193 or T-194
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t194_seed2.json").read_text())
    assert out["start"]["identity_vs_t190"] == "quantised" and not any(out["start"]["recorded_equal_to_t190"].values())
    f = out["primary"]["forecasts"]
    assert f["D_ratio_gt_1"]["verdict"] == "HIT" and f["qe_ratio_gt_110"]["verdict"] == "MISS"
    assert f["qe_ratio_gt_110"]["ratio"] == pytest.approx(1.05)


def test_ions_must_equal_a100_low_not_only_t190(mod, tmp_path):
    build(mod, tmp_path, raw=False, h_raw=True)                     # H ions = T-190, L ions quantised only
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def test_agree_tolerance(mod):
    assert mod.agree({"a": [1.0, "x", None]}, {"a": [1.0 * (1 + 1e-15), "x", None]}) == []
    assert mod.agree({"a": 1.0, "b": True}, {"a": 1.001, "b": 1}) == ["/a", "/b"]
    assert mod.agree({"a": 1}, {"a": 1, "c": 2}) == ["/"]


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _hc(k, v):
    return lambda m: m["matched_start"]["hash_checks"].__setitem__(k, v)


def _both(*fs):
    return lambda m: [f(m) for f in fs]


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_hc("nring", False)),
    dict(meta_mut=_hc("ions_sha256", False)),                               # claims differ, equals T-190
    dict(meta_mut=_ms("electrons_sha256", "15" * 32)),                       # claims equal, differs from T-190
    dict(meta_mut=_both(_ms("electrons_sha256", "13" * 32), _hc("electrons_sha256", False))),   # equals L
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_low"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"].update(gpu_vs_local=m["matched_start"].pop("gpu_vs_low"))),
    dict(meta_mut=_ms("t169_relative", dict(phi=0, db=0, e=0))),
    dict(meta_mut=_ms("experiment", "T-193")),
    dict(meta_mut=_both(_ms("device", "cuda:1"), lambda m: m.update(devices=["cuda:1"]))),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-191 seed1 local")),
    dict(meta_mut=lambda m: m["config"].update(d=.3)),
    dict(meta_mut=lambda m: m["config"].update(n_ion=float(m["config"]["n_ion"]))),
    dict(meta_mut=lambda m: m["config"].update(n_ele=256 * 96 * 96)),
    dict(meta_mut=lambda m: m["config_changes"].update(t_end=1.0)),
    dict(meta_mut=lambda m: m.update(electron_ppc=256)),
    dict(meta_mut=lambda m: m.update(test="T-194")),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=lambda m: m.update(dt=m["dt"] * (1 + 1e-14))),
    dict(meta_mut=lambda m: m.update(sources=dict(t3.REMOTE_SOURCES, **{"scripts/t191_diag.py": "0" * 64}))),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(plat_mut=lambda p: p["versions"].update(python="3.12.0")),
    dict(plat_mut=lambda p: p.update(test="T-193")),
    dict(plat_mut=lambda p: p.update(elapsed=7000.0)),                       # below the single-call wall time
    dict(plat_mut=lambda p: p.update(extra=1)),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["quant_ring", "raw_false_equal", "raw_true_differs", "electrons_equal_L", "weights", "gpu_field",
        "gpu_vs_local_kept", "t169_kept", "experiment", "other_gpu", "calls", "cc_reference", "config",
        "config_type", "n_ele", "config_changes", "electron_ppc", "test", "run_key", "dt", "recorder_source",
        "platform_sources", "versions", "platform_test", "elapsed", "platform_key", "band"])
def test_high_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def _saved(f):
    return lambda root, d: t3.edit_json(root / "findings" / "t193_seed1.json", f)


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t193_seed1.json").unlink(),
    _saved(lambda o: o.update(seed=2)),
    _saved(lambda o: o["primary"]["comparison"]["qe"]["total"].update(C=o["primary"]["comparison"]["qe"]["total"]["C"] * 1.001)),
    _saved(lambda o: o["runs"]["C"].update(series_sha256="0" * 64)),
    lambda root, d: (root / "logs" / "t193" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: [shutil.copyfile(root / "logs" / "t193" / "seed1" / p, d / p)
                     for p in ("series.npz", "diagnostics.npz")]
    and t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                        diagnostics_sha256=b.sha(d / "diagnostics.npz"))),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    lambda root, d: t3.edit_json(root / "findings" / "t190_donors.json",
                                 lambda o: o["settings"]["seed1|m512"].pop("electrons_sha256")),
], ids=["t193_missing", "t193_seed", "t193_mean", "t193_hash", "low_series", "platform_missing", "series_altered",
        "low_copy", "state", "archive", "t190_electrons"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t194" / "seed1")
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
