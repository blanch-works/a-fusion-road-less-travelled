"""T-197 wide-box scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
import importlib
import json
import math
import shutil
from pathlib import Path

import numpy as np
import pytest

import test_t191_score as b
import test_t193_score as t3
import test_t196_score as t6

C = t6.C                                                            # control scale
W = C * 1.05                                                        # W/C = 1.05 everywhere
PATTERN = np.zeros(97)
PATTERN[[0, 1, 6, 96]] = (1.2, .3, -.75, .25)                       # signed, sums to 1; k_y(6) = k_y(3) of the control
N_MODES = 6


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t197_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    monkeypatch.setattr(scorer, "N_MODES", N_MODES)
    monkeypatch.setattr(t3, "SOURCES", dict(t3.SOURCES, **{"t191_counts.py": t6.COUNTS}))
    return scorer


def write_wide(mod, root, scale=W, *, meta_mut=None, diag_mut=None, plat_mut=None):
    src, d = root / "logs" / "t196" / "seed1", root / "logs" / "t197" / "seed1"
    shutil.copytree(src, d)
    for p in (d / "start").glob("initial-*.npz"):
        p.unlink()
    with np.load(src / "series.npz") as f:
        z = {k: f[k] for k in f.files}
    n = len(z["step"])
    z.update(b.moments(scale, n))
    np.savez(d / "series.npz", **z)
    ch = dict(gi_my=z["gi"], qi_my=z["qi"], ge_E_my=z["ge"] - z["geb"], qe_E_my=z["qe"] - z["qeb"],
              ge_B_my=z["geb"], qe_B_my=z["qeb"])
    diag = {k: v[:, None] * PATTERN for k, v in ch.items()}
    diag.update(step=z["step"], particle=np.linspace(0, 1, n), anchor=z["qi"].copy(), storage=np.linspace(2, 3, n) + 1.9,
                work=np.full(n, .5), source=np.full(n, -.5), ni=np.ones((n, N_MODES), complex),
                ne=np.full((n, N_MODES), 1 - 1j))
    if diag_mut:
        diag_mut(diag)
    np.savez(d / "diagnostics.npz", **diag)
    arch = d / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(6))
    digest = b.sha(arch)
    arch.replace(d / "start" / f"initial-{digest}.npz")
    meta = json.loads((d / "run.json").read_text())
    cfg = meta["config"]
    for k in ("nx", "ny", "lx", "ly"):
        cfg[k] *= 2
    cfg["track_modes"] = [[2 * a for a in m] for m in cfg["track_modes"]]
    for k in ("n_ion", "n_ele"):
        cfg[k] *= 4
        meta["config_changes"][k] = cfg[k]
    ms = dict(passed=True, seed=1, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167 x2",
              ions_sha256="71" * 32, electrons_sha256="73" * 32, weights_sha256="72" * 32, arrays_sha256=digest,
              experiment="T-197", control_sha256=meta["matched_start"]["arrays_sha256"],
              cpu_relative=dict(phi=2e-6, db=1e-6, e=3e-6),
              tile_relative=[dict(phi=1e-3, db=2e-3, e=3e-3 + i * 1e-4) for i in range(4)], leak_fraction=2e-4)
    meta.update(config_check={"identical": True, "reference": "T-196 seed1 96x96"}, matched_start=ms,
                wall_seconds=24000.0, series_sha256=b.sha(d / "series.npz"),
                diagnostics_sha256=b.sha(d / "diagnostics.npz"), diagnostics_keys=sorted(diag),
                diagnostics_shapes={k: list(v.shape) for k, v in diag.items() if k != "step"},
                diagnostics_dtypes={k: str(v.dtype) for k, v in diag.items() if k != "step"})
    if meta_mut:
        meta_mut(meta)
    (d / "run.json").write_text(json.dumps(meta))
    (d / "state.json").write_text(json.dumps(dict(complete=True, matched_start=meta["matched_start"])))
    plat = json.loads((d / "platform.json").read_text())
    plat.update(test="T-197", elapsed=26000.0)
    if plat_mut:
        plat_mut(plat)
    (d / "platform.json").write_text(json.dumps(plat))
    return d


def build(mod, root, scale=W, *, control_only=True, **kw):
    """Local T-191, T-193 schema and the 80 GB T-196 control with its saved control-only report; then the wide box."""
    t6.build_control(mod.t196, root)
    if control_only:
        assert mod.t196.main(["--root", str(root), "--control-only"]) == 0
    write_wide(mod, root, scale, **kw)


def out_path(root):
    return root / "findings" / "t197_score.json"


def test_mode_and_band_counts(mod):
    assert mod.mode_count(32) == 1636 and mod.mode_count(mod.MODE_RADIUS) == 6490 and mod.N_MY == 97


def test_hit_both_clocks_bands_and_costs(mod, tmp_path):
    build(mod, tmp_path)
    saved = (tmp_path / "findings" / "t196_control.json").read_bytes()
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert (tmp_path / "findings" / "t196_control.json").read_bytes() == saved
    assert not list((tmp_path / "findings").glob("*.tmp"))
    out = json.loads(out_path(tmp_path).read_text())
    assert out["test"] == "T-197" and out["inputs"]["t196_saved_control"]["path"] == "findings/t196_control.json"
    f = out["primary"]["forecasts"]
    assert f["D_shift_lt_10pct"]["abs_shift"] == pytest.approx(.05) and f["D_shift_lt_10pct"]["verdict"] == "HIT"
    assert f["qe_shift_lt_10pct"]["verdict"] == "HIT"
    c = out["primary"]["comparison"]
    assert c["qe"]["magnetic"]["W_over_C"] == pytest.approx(1.05) and c["qe"]["magnetic"]["C"] == pytest.approx(.2 * C)
    assert c["qe_minus_ge"]["electric"]["W_minus_C"] == pytest.approx(.4 * C * .05)
    sec = out["secondary"]
    assert sec["comparison"]["ge"]["total"]["W_over_C"] == pytest.approx(1.05)
    assert set(sec["development_flags"]) == {"C", "W"} and sec["diagnostics"]["long_wave"]["channels"]
    d = out["primary"]["diagnostics"]
    assert d["W_minus_C"]["storage"]["mean"] == pytest.approx(.2) and d["W_minus_C"]["particle"]["mean"] == 0
    assert len(d["W"]["bands_mean"]["gi_my"]) == 97 and len(d["C"]["bands_mean"]["gi_my"]) == 49
    ky = out["ky"]["bands"]
    side = 20 * math.pi / (.325 * math.sqrt(3670.48))
    assert ky["C"][1] == pytest.approx(2 * math.pi / side) and ky["W"][2] == pytest.approx(ky["C"][1])
    lw = d["long_wave"]
    assert lw["new_band"]["ky"] == pytest.approx(ky["C"][1] / 2)
    assert lw["long_wave"]["m_y"] == {"C": list(range(1, 8)), "W": list(range(1, 15))}
    q = lw["channels"]["qe_B_my"]
    assert q["W_new_band"] == pytest.approx(.2 * W * .3)
    assert q["C_long_wave"] == pytest.approx(.2 * C * -.75) and q["W_long_wave"] == pytest.approx(.2 * W * -.45)
    assert q["new_over_C_long_wave"] == pytest.approx(W * .3 / (C * -.75))
    assert q["sum"]["W"] == pytest.approx(.2 * W) and q["ky0"]["C"] == pytest.approx(.2 * C * 1.5)
    s = out["start"]["W"]
    assert s["leak_fraction"] == 2e-4 and s["tile_relative_max"] == pytest.approx(3.3e-3)
    assert out["config"]["changed"]["nx"] == 192 and out["config"]["changed"]["track_modes"] == [[0, 20], [0, 10]]
    assert out["config"]["changed"]["n_ion"] == 512 * 192 * 192
    assert out["cost"]["W_over_C_wall"] == pytest.approx(4.0) and out["cost"]["W_over_C_elapsed"] == pytest.approx(26 / 7)
    assert out["sources"]["W"] == out["sources"]["C"]
    assert out["runs"]["W"]["matched_start"]["experiment"] == "T-197"


def test_qe_miss(mod, tmp_path):
    build(mod, tmp_path, scale=C * 1.12)
    assert mod.main(["--root", str(tmp_path)]) == 0
    f = json.loads(out_path(tmp_path).read_text())["primary"]["forecasts"]
    assert f["D_shift_lt_10pct"]["verdict"] == f["qe_shift_lt_10pct"]["verdict"] == "MISS"
    assert f["qe_shift_lt_10pct"]["abs_shift"] == pytest.approx(.12)


def test_forecasts_strict(mod):
    def fx(dc, dw, qc=1.0, qw=1.0):
        return {"D": {"total": {"C": dc, "W": dw}}, "qe": {"total": {"C": qc, "W": qw}}}
    assert [v["verdict"] for v in mod.forecasts(fx(1.0, 1.0999, 1.0, .9001)).values()] == ["HIT", "HIT"]
    assert [v["verdict"] for v in mod.forecasts(fx(1.0, 1.1, 1.0, .8999)).values()] == ["MISS", "MISS"]
    assert [v["verdict"] for v in mod.forecasts(fx(0.0, 1.0, -1.0, -1.0)).values()] == ["INCONCLUSIVE"] * 2
    assert mod.forecasts(fx(1e-9, -1e-9))["D_shift_lt_10pct"]["verdict"] == "MISS"


def test_needs_saved_control(mod, tmp_path):
    build(mod, tmp_path, control_only=False)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _cfg(k, v):
    return lambda m: m["config"].__setitem__(k, v(m["config"][k]) if callable(v) else v)


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_cfg("nx", 96)),
    dict(meta_mut=_cfg("ly", lambda x: x * (1 + 1e-15))),
    dict(meta_mut=_cfg("lx", lambda x: x / 2)),
    dict(meta_mut=_cfg("track_modes", [[0, 10], [0, 5]])),
    dict(meta_mut=_cfg("track_modes", lambda x: [[2 * a for a in m] for m in x])),
    dict(meta_mut=lambda m: [m[s].update(n_ion=m["config"]["n_ion"] // 2) for s in ("config", "config_changes")]),
    dict(meta_mut=lambda m: [m[s].update(n_ele=float(m["config"]["n_ele"])) for s in ("config", "config_changes")]),
    dict(meta_mut=_cfg("d", .3)),
    dict(meta_mut=lambda m: m["config_changes"].update(n_ele=512 * 96 * 96)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-196 seed1")),
    dict(meta_mut=lambda m: m["matched_start"].update(hash_checks={})),
    dict(meta_mut=lambda m: m["matched_start"].pop("leak_fraction")),
    dict(meta_mut=_ms("recipe", "T-167")),
    dict(meta_mut=_ms("experiment", "T-196")),
    dict(meta_mut=_ms("seed", True)),
    dict(meta_mut=_ms("control_sha256", "0" * 64)),
    dict(meta_mut=_ms("ions_sha256", "11" * 32)),                     # the control's ion digest
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["tile_relative"].pop()),
    dict(meta_mut=lambda m: m["matched_start"]["tile_relative"][2].update(db=.01)),
    dict(meta_mut=lambda m: m["matched_start"]["tile_relative"][0].pop("phi")),
    dict(meta_mut=_ms("leak_fraction", 1e-3)),
    dict(meta_mut=_ms("leak_fraction", -1e-12)),
    dict(meta_mut=_ms("leak_fraction", True)),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m.update(dt=m["dt"] * (1 + 1e-14))),
    dict(meta_mut=lambda m: m.update(test="T-197")),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=lambda m: m["sources"].update({"scripts/t191_counts.py": "0" * 64})),
    dict(meta_mut=lambda m: m["sources"].update({"src/opentrap/lhd_box2d.py": "0" * 64})),
    dict(plat_mut=lambda p: p.update(test="T-196")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-40GB, 550.54.15")),
    dict(plat_mut=lambda p: p["versions"].update(warp="1.8.1")),
    dict(plat_mut=lambda p: p.update(elapsed=20000.0)),
    dict(plat_mut=lambda p: p.update(extra=1)),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(diag_mut=lambda z: [z.__setitem__(k, z[k][:, :49].copy())
                             for k in ("gi_my", "qi_my", "ge_E_my", "qe_E_my", "ge_B_my", "qe_B_my")]),
    dict(diag_mut=lambda z: [z.__setitem__(k, z[k][:, :4].copy()) for k in ("ni", "ne")]),
    dict(diag_mut=b._bump("qe_B_my", 1e-3)),
], ids=["nx", "ly_ulp", "lx", "modes_kept", "modes_x4", "n_ion_x2", "n_ele_float", "config", "config_changes",
        "cc_reference", "ms_extra", "ms_missing", "recipe", "experiment", "seed_bool", "control_sha", "ions_control",
        "cpu_field", "tiles_three", "tile_field", "tile_keys", "leak", "leak_negative", "leak_bool", "device",
        "calls", "dt", "test", "run_key", "driver_source", "solver_source", "platform_test", "gpu_40gb",
        "versions", "elapsed", "platform_key", "platform_sources", "bands_49", "modes", "band_closure"])
def test_wide_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()


def _copy_series(root, d):
    shutil.copyfile(root / "logs" / "t196" / "seed1" / "series.npz", d / "series.npz")
    t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz")))


def _saved(f):
    return lambda root, d: t3.edit_json(root / "findings" / "t196_control.json", f)


@pytest.mark.parametrize("change", [
    lambda root, d: shutil.rmtree(d),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: (d / "diagnostics.npz").write_bytes(b"x"),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(leak_fraction=0)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    _copy_series,
    lambda root, d: (root / "findings" / "t196_control.json").unlink(),
    _saved(lambda o: o.update(mode="compare")),
    _saved(lambda o: o["primary"]["means"]["qe"].update(total=o["primary"]["means"]["qe"]["total"] * 1.001)),
    lambda root, d: (root / "logs" / "t196" / "seed1" / "series.npz").write_bytes(b"x"),
], ids=["wide_missing", "platform_missing", "series_altered", "diagnostics_altered", "state", "archive",
        "control_series_copy", "control_missing", "control_mode", "control_mean", "control_series_altered"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t197" / "seed1")
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()
