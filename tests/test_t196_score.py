"""T-196 A100 80GB control scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
import importlib
import json
import shutil
from pathlib import Path

import pytest

import test_t191_score as b
import test_t193_score as t3
import test_t194_score as t4

COUNTS = "c7" * 32                                                  # t191_counts.py hash, local and remote
C_SOURCES = dict(t3.REMOTE_SOURCES, **{"scripts/t191_counts.py": COUNTS})
C_VERSIONS = dict(t3.VERSIONS, gpu="NVIDIA A100-SXM4-80GB, 550.54.15")
H = 1.26 * 1.25                                                      # T-194 H scale (t4.build default)
C = H * 1.04                                                         # C/L = 1.04 everywhere


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t196_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    monkeypatch.setattr(t3, "SOURCES", dict(t3.SOURCES, **{"t191_counts.py": COUNTS}))   # local T-191 sources
    return scorer


def c_meta(mod, extra):
    def f(meta):
        ms = meta["matched_start"]
        ms["gpu_vs_local"] = ms.pop("t169_relative")
        ms["gpu_vs_local"].update(phi=2e-6, db=1e-6, e=3e-6)
        ms.update(experiment="T-196", electron_ppc=512, electrons_sha256=t4.H_E[1], hash_checks=t3.hash_checks(mod))
        meta.update(combo="seed1_i512_e512", electron_ppc=512, sources=dict(C_SOURCES), devices=["cuda:0"], calls=1,
                    wall_seconds=6000.0, config_check={"identical": True, "reference": "T-190 seed1 512/512"})
        meta["config"]["n_ele"] = meta["config_changes"]["n_ele"] = 512 * 96 * 96
        if extra:
            extra(meta)
    return f


def write_control(mod, root, scale=C, *, meta_mut=None, diag_mut=None, plat_mut=None):
    d = b.write_run(mod, root / "scratch", 1, scale, meta_mut=c_meta(mod, meta_mut),
                    diag_mut=diag_mut or (lambda z: z.__setitem__("storage", z["storage"] + .7)))
    dst = root / "logs" / "t196" / "seed1"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-196", elapsed=7000.0, versions=dict(C_VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build_control(mod, root, **kw):
    """Local T-191 with its saved score and the T-193 seed-1 logs (schema), no T-194; then the 80 GB control."""
    t3.build(mod, root)
    t3.edit_json(root / "findings" / "t190_donors.json",
                 lambda o: [o["settings"][f"seed{s}|m512"].update(electrons_sha256=t4.H_E[s]) for s in (1, 2)])
    write_control(mod, root, **kw)


def build_full(mod, root, *, control_only=True, **kw):
    t4.build(mod, root)
    assert importlib.import_module("t194_score").main(["--root", str(root)]) == 0
    write_control(mod, root, **kw)
    if control_only:
        assert mod.main(["--root", str(root), "--control-only"]) == 0


def outputs(root):
    return [(root / "findings" / n).exists() for n in ("t196_control.json", "t196_score.json")]


def read(root, name):
    return json.loads((root / "findings" / name).read_text())


def test_control_only_needs_no_t194(mod, tmp_path):
    build_control(mod, tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 2                        # no saved control, no T-194
    assert outputs(tmp_path) == [False, False]
    assert mod.main(["--root", str(tmp_path), "--control-only"]) == 0
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert mod.main(["--root", str(tmp_path)]) == 2                        # still no T-194
    assert outputs(tmp_path) == [True, False]
    text = (tmp_path / "findings" / "t196_control.json").read_text()
    out = json.loads(text)
    assert "forecast" not in text and out["mode"] == "control_only" and out["test"] == "T-196"
    assert out["start"]["identity_vs_t190"] == "bitwise" and all(out["start"]["recorded_equal_to_t190"].values())
    assert out["start"]["gpu_vs_local"]["e"] == 3e-6
    m = out["primary"]["means"]
    assert m["D"]["total"] == pytest.approx(3.75 * C) and m["qe"]["magnetic"] == pytest.approx(.2 * C)
    assert m["qe_minus_ge"]["electric"] == pytest.approx(.4 * C) and m["ge"]["electric"] == pytest.approx(.4 * C)
    s = out["secondary"]
    assert s["means"]["qe"]["total"] == pytest.approx(C) and s["window"]["n_samples_used"] > 0
    assert s["development_flag"]["passed"] == s["development"]["passed"]
    assert out["primary"]["diagnostics"]["storage"]["mean"] == pytest.approx(2 + 627.5 / 1000 + 1 + .7)
    assert out["primary"]["diagnostics"]["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * C * 1.5)
    assert out["cost"]["wall_seconds"] == 6000 and out["cost"]["elapsed"] == 7000
    assert out["sources"] == {"lhd_box2d.py": "b1" * 32, "t191_diag.py": "d1" * 32, "t191_counts.py": COUNTS}
    assert "80GB" in out["platform"]["versions"]["gpu"]


def test_compare_hits_and_revalidates(mod, tmp_path):
    build_full(mod, tmp_path)
    saved = {n: (tmp_path / "findings" / n).read_bytes() for n in ("t196_control.json", "t194_seed1.json")}
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert outputs(tmp_path) == [True, True]
    assert all((tmp_path / "findings" / n).read_bytes() == v for n, v in saved.items())
    out = read(tmp_path, "t196_score.json")
    assert out["mode"] == "compare" and "80GB" in out["labels"]["C"] and "40GB" in out["labels"]["L"]
    assert out["inputs"]["t196_saved_control"]["path"] == "findings/t196_control.json"
    f = out["primary"]["forecasts"]
    assert f["D_shift_lt_10pct"]["abs_shift"] == pytest.approx(.04) and f["D_shift_lt_10pct"]["verdict"] == "HIT"
    assert f["qe_shift_lt_10pct"]["verdict"] == "HIT"
    c = out["primary"]["comparison"]
    assert c["qe"]["magnetic"]["C_over_L"] == pytest.approx(1.04) and c["qe"]["magnetic"]["L"] == pytest.approx(.2 * H)
    assert c["qe_minus_ge"]["electric"]["C_minus_L"] == pytest.approx(.4 * H * .04)
    assert out["secondary"]["comparison"]["ge"]["total"]["C_over_L"] == pytest.approx(1.04)
    assert set(out["secondary"]["development_flags"]) == {"L", "C"}
    d = out["primary"]["diagnostics"]["C_minus_L"]
    assert d["storage"]["mean"] == pytest.approx(.2) and d["particle"]["mean"] == 0
    assert d["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * H * .04 * 1.5)
    assert out["cost"]["C_over_L_wall"] == pytest.approx(6000 / 7800)
    assert out["cost"]["C_over_L_elapsed"] == pytest.approx(7000 / 8000)
    assert out["platform"]["versions_equal_except_gpu"] is True and out["sources"]["equal"] is True
    assert all(out["start"]["recorded_equal_C_vs_L"].values())
    assert out["runs"]["L"]["matched_start"]["experiment"] == "T-194"


def test_compare_qe_miss(mod, tmp_path):
    build_full(mod, tmp_path, scale=H * 1.12)
    assert mod.main(["--root", str(tmp_path)]) == 0
    f = read(tmp_path, "t196_score.json")["primary"]["forecasts"]
    assert f["D_shift_lt_10pct"]["verdict"] == f["qe_shift_lt_10pct"]["verdict"] == "MISS"
    assert f["qe_shift_lt_10pct"]["abs_shift"] == pytest.approx(.12)


def test_compare_needs_saved_control(mod, tmp_path):
    build_full(mod, tmp_path, control_only=False)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def test_forecasts_strict(mod):
    def fx(dl, dc, ql=1.0, qc=1.0):
        return {"D": {"total": {"L": dl, "C": dc}}, "qe": {"total": {"L": ql, "C": qc}}}
    v = mod.forecasts(fx(1.0, 1.0999, 1.0, 0.9001))
    assert [x["verdict"] for x in v.values()] == ["HIT", "HIT"]
    v = mod.forecasts(fx(1.0, 1.1, 1.0, 0.8999))
    assert [x["verdict"] for x in v.values()] == ["MISS", "MISS"]
    v = mod.forecasts(fx(0.0, 1.0, -1.0, -1.0))
    assert [x["verdict"] for x in v.values()] == ["INCONCLUSIVE", "INCONCLUSIVE"]
    v = mod.forecasts(fx(1e-9, -1e-9))                                   # C not positive
    assert v["D_shift_lt_10pct"]["verdict"] == "MISS"


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _hc(k, v):
    return lambda m: m["matched_start"]["hash_checks"].__setitem__(k, v)


def _both(*fs):
    return lambda m: [f(m) for f in fs]


@pytest.mark.parametrize("kw", [
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-40GB, 550.54.15")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA H100 80GB HBM3, 550.54.15")),
    dict(plat_mut=lambda p: p["versions"].update(warp="")),
    dict(plat_mut=lambda p: p.update(test="T-194")),
    dict(plat_mut=lambda p: p.update(elapsed=5000.0)),                    # below the single-call wall time
    dict(plat_mut=lambda p: p.update(extra=1)),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(meta_mut=lambda m: m["sources"].update({"scripts/t191_counts.py": "0" * 64})),
    dict(meta_mut=lambda m: m["sources"].update({"src/opentrap/lhd_box2d.py": "0" * 64})),
    dict(meta_mut=lambda m: m["sources"].pop("scripts/t191_diag.py")),
    dict(meta_mut=_ms("experiment", "T-194")),
    dict(meta_mut=_ms("t169_relative", dict(phi=0, db=0, e=0))),
    dict(meta_mut=lambda m: m["matched_start"].update(gpu_vs_low=m["matched_start"].pop("gpu_vs_local"))),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_local"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(phi=1e-5)),
    dict(meta_mut=_hc("nring", False)),
    dict(meta_mut=_hc("ions_sha256", False)),                              # claims differ, equals T-190
    dict(meta_mut=_ms("electrons_sha256", "15" * 32)),                     # claims equal, differs from T-190
    dict(meta_mut=_both(_ms("electrons_sha256", "13" * 32), _hc("electrons_sha256", False))),   # local 512/256
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=_ms("electron_ppc", 256)),
    dict(meta_mut=lambda m: m["config"].update(d=.3)),
    dict(meta_mut=lambda m: m["config"].update(n_ele=256 * 96 * 96)),
    dict(meta_mut=lambda m: m["config"].update(n_ele=float(512 * 96 * 96))),
    dict(meta_mut=lambda m: m["config_changes"].update(t_end=1.0)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-194 seed1 A100")),
    dict(meta_mut=lambda m: m.update(combo="seed1_i512_e256")),
    dict(meta_mut=lambda m: m.update(electron_ppc=256)),
    dict(meta_mut=lambda m: m.update(test="T-196")),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=lambda m: m.update(dt=m["dt"] * (1 + 1e-14))),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["gpu_40gb", "gpu_h100", "versions", "platform_test", "elapsed", "platform_key", "platform_sources",
        "driver_source", "solver_source", "recorder_missing", "experiment", "t169_kept", "gpu_vs_low", "gpu_field",
        "cpu_field", "quant_ring", "raw_false_equal", "raw_true_differs", "electrons_local", "weights", "ms_ppc",
        "config", "n_ele", "n_ele_type", "config_changes", "cc_reference", "combo", "electron_ppc", "test",
        "run_key", "dt", "device", "calls", "band"])
def test_control_refusals_write_nothing(mod, tmp_path, kw):
    build_control(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--control-only"]) == 2
    assert outputs(tmp_path) == [False, False]


def _copy(src):
    def f(root, d):
        for p in ("series.npz", "diagnostics.npz"):
            shutil.copyfile(root / src / p, d / p)
        t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                        diagnostics_sha256=b.sha(d / "diagnostics.npz")))
    return f


@pytest.mark.parametrize("change", [
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    _copy("logs/t193/seed1"),
    _copy("logs/t191/seed1_i512_e256"),
    lambda root, d: t3.edit_json(root / "findings" / "t190_donors.json",
                                 lambda o: o["settings"]["seed1|m512"].pop("electrons_sha256")),
    lambda root, d: shutil.rmtree(root / "logs" / "t193"),
], ids=["platform_missing", "series_altered", "state", "archive", "t193_copy", "local_copy", "t190_electrons",
        "no_schema"])
def test_control_input_refusals(mod, tmp_path, change):
    build_control(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t196" / "seed1")
    assert mod.main(["--root", str(tmp_path), "--control-only"]) == 2
    assert outputs(tmp_path) == [False, False]


def _saved(name, f):
    return lambda root, d: t3.edit_json(root / "findings" / name, f)


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t196_control.json").unlink(),
    _saved("t196_control.json", lambda o: o.update(mode="compare")),
    _saved("t196_control.json", lambda o: o["primary"]["means"]["qe"].update(total=o["primary"]["means"]["qe"]["total"] * 1.001)),
    _saved("t196_control.json", lambda o: o["cost"].update(elapsed=7001.0)),
    lambda root, d: (root / "findings" / "t194_seed1.json").unlink(),
    _saved("t194_seed1.json", lambda o: o["primary"]["comparison"]["qe"]["total"].update(
        H=o["primary"]["comparison"]["qe"]["total"]["H"] * 1.001)),
    _saved("t194_seed1.json", lambda o: o.update(seed=2)),
    lambda root, d: (root / "logs" / "t194" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (d / "diagnostics.npz").write_bytes(b"x"),
    _copy("logs/t194/seed1"),
], ids=["control_missing", "control_mode", "control_mean", "control_cost", "t194_missing", "t194_mean", "t194_seed",
        "t194_series", "c_diagnostics", "t194_copy"])
def test_compare_refusals(mod, tmp_path, change):
    build_full(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t196" / "seed1")
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not outputs(tmp_path)[1]
