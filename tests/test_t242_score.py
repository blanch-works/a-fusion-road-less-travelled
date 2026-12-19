"""T-242 resonance-box scorer: synthetic records only (small grid, temporary OPENTRAP_HOME, no runs)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

PATTERN = np.zeros(9)
PATTERN[[0, 4, 5, 8]] = (0.5, 1.0, -0.75, 0.25)                    # signed |m_y| spectrum, sums to 1
SOURCES = {"src/opentrap/lhd_box2d.py": "aa" * 32, "scripts/t191_diag.py": "bb" * 32, "scripts/t242_run.py": "cc" * 32}


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t242_score")
    monkeypatch.setattr(scorer, "NX", 8)                             # 8 x 16 box: 9 |m_y| bands, few modes
    monkeypatch.setattr(scorer, "NY", 16)
    return scorer


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_json(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj))


def config(mod, arm):
    sc = mod.sc
    cells = mod.NX * mod.NY
    a = mod.ARMS[arm]
    return dict(d=a["d"], lx=mod.LX, ly=mod.LX * mod.NY / mod.NX, nx=mod.NX, ny=mod.NY, n_ion=512 * cells,
                n_ele=512 * cells, t_end=sc.N_END * sc.DT, tau=1.0, beta=0.3, sigma=2.0, mass_ratio=3670.48,
                dt_lh=0.2, linear=False, k_cut_frac=2.0 / 3.0, modes=None, shape_correction=True, rng_seed=1,
                diag_every=87, zero_ky0=False, em=True, ion_grad_b=True, eta_e=a["eta_e"], eta_i=a["eta_i"],
                k_cut_abs=None, ion_orbit="true", grid_fp32=True)


def w_of(t, peak):
    return 1e-4 + np.exp(-((t - peak) / 15.0) ** 2)


def build(mod, root, arm, *, qe=1.0, particle=0.1, peak=100.0, visible=True, series_mut=None, diag_mut=None,
          meta_mut=None, cfg_mut=None, ions="11" * 32):
    sc = mod.sc
    d = root / "logs" / "t242" / arm
    (d / "start").mkdir(parents=True, exist_ok=True)
    steps = sc.STEPS.copy()
    t = steps * sc.DT
    n = len(steps)
    w = w_of(t, peak)
    z = dict(step=steps, t=t, W=w, gi=0.3 + 0.01 * np.sin(t), ge=np.full(n, 0.5), qi=np.full(n, 0.2),
             qe=np.full(n, qe), geb=np.full(n, 0.1), qeb=np.full(n, 0.05), w2i=np.full(n, .03), w2e=np.full(n, .04),
             phi=np.ones(n) * (2.0 if arm == "H" else 1.0), kys=np.tile([1.0, 3.0, 0.0], (n, 1)), ky=np.array([0.0, 1.0, 2.0]))
    if series_mut:
        series_mut(z)
    cfg = config(mod, arm)
    if cfg_mut:
        cfg_mut(cfg)
    mask = mod.kept_mask(cfg)
    nm = int(np.count_nonzero(mask))
    bands = dict(gi_my=z["gi"], qi_my=z["qi"], ge_E_my=z["ge"] - z["geb"], qe_E_my=z["qe"] - z["qeb"],
                 ge_B_my=z["geb"], qe_B_my=z["qeb"])
    diag = {k: v[:, None] * PATTERN[: mod.NY // 2 + 1] for k, v in bands.items()}
    ni = np.full((n, nm), 1e-3 + 0j)
    for m in mod.MODES:
        if visible:
            ni[:, mod.column(mask, m)] = np.sqrt(w) * (1 + 1j) / np.sqrt(2)
    diag.update(step=steps, particle=np.full(n, particle), anchor=z["qi"].copy(), storage=np.linspace(2, 3, n) + (arm == "H"),
                work=np.full(n, .5), source=np.full(n, -.5), ni=ni, ne=ni - 1e-4)
    if diag_mut:
        diag_mut(diag, mask)
    np.savez(d / "series.npz", **z)
    np.savez(d / "diagnostics.npz", **diag)
    arch = d / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(3) * (arm == "W"))
    digest = sha(arch)
    arch.replace(d / "start" / f"initial-{digest}.npz")
    ms = dict(passed=True, seed=1, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167",
              experiment="T-242", ions_sha256=ions, weights_sha256="12" * 32, electrons_sha256="13" * 32,
              arrays_sha256=digest, cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7))
    meta = dict(test="T-191", combo=f"t242_{arm}", complete=True, dt=sc.DT, n_steps=sc.N_END, diag_every=87,
                n_samples=n, seed=1, ion_ppc=512, electron_ppc=512, config=cfg,
                config_changes=dict(n_ion=cfg["n_ion"], n_ele=cfg["n_ele"], t_end=cfg["t_end"]),
                config_check=None, matched_start=ms, devices=["cuda:0"], calls=1, wall_seconds=20000.0,
                series_sha256=sha(d / "series.npz"), series_keys=sorted(z),
                diagnostics_sha256=sha(d / "diagnostics.npz"), diagnostics_keys=sorted(diag),
                diagnostics_shapes={k: list(v.shape) for k, v in diag.items() if k != "step"},
                diagnostics_dtypes={k: str(v.dtype) for k, v in diag.items() if k != "step"},
                sources=dict(SOURCES))
    if meta_mut:
        meta_mut(meta)
    write_json(d / "run.json", meta)
    write_json(d / "state.json", dict(complete=True, matched_start=meta["matched_start"]))
    return meta


def run(mod, root, arm):
    return mod.main(["--root", str(root), "--arm", arm])


def read(root, name):
    return json.loads((root / "findings" / name).read_text())


# --------------------------------------------------------------------------------------------- W gate

def test_w_nonpositive_stops_before_h(mod, tmp_path):
    build(mod, tmp_path, "W", qe=-0.5)
    assert run(mod, tmp_path, "W") == 0
    result = read(tmp_path, "t242_W.json")
    assert result["H_launch_allowed"] is False
    assert result["gate"]["reasons"] == ["W: S = qe + particle not positive"]


def test_w_gate_passes_with_visible_target(mod, tmp_path):
    build(mod, tmp_path, "W")
    assert run(mod, tmp_path, "W") == 0
    o = read(tmp_path, "t242_W.json")
    assert o["arm"] == "W" and o["H_launch_allowed"] is True and o["gate"]["passed"] is True
    a = o["W"]
    assert a["gate"]["target_m_y"] == 5 and a["visibility"]["m5"]["ratio"] >= 100
    assert a["visibility"]["m5"]["window_end_index"] == a["primary"]["development"]["index_peak"]
    p = a["primary"]["summary"]
    assert p["S"]["particle"] == pytest.approx(1.1, rel=1e-12)
    assert p["S"]["anchor"] == pytest.approx(1.2, rel=1e-12)
    assert p["means"]["qe"]["magnetic"] == pytest.approx(0.05) and p["means"]["qe"]["electric"] == pytest.approx(0.95)
    b = p["bands"]["qe"]
    assert b["m4"] == pytest.approx(1.0) and b["m5"] == pytest.approx(-0.75) and b["m1_3"] == 0
    assert b["m0"] + b["m1_3"] + b["m4"] + b["m5"] + b["m6_up"] == pytest.approx(b["total"])
    assert p["bands"]["qe_plus_qi"]["total"] == pytest.approx(1.2)
    assert abs(p["band_total_minus_series"]["qe"]) < 1e-12
    f = a["fixed"]
    assert f["indices"] == [488, 768] and f["summary"]["n_samples_used"] == 280 and f["descriptive"] is True
    assert a["config"]["d"] == 0.2 and a["grid"]["n_my"] == 9
    assert not (tmp_path / "findings" / "t242_pair.json").exists()


def test_w_gate_fails_on_invisible_target_but_writes(mod, tmp_path):
    build(mod, tmp_path, "W", visible=False)
    assert run(mod, tmp_path, "W") == 0
    o = read(tmp_path, "t242_W.json")
    assert o["H_launch_allowed"] is False and o["gate"]["visible"] is False
    assert o["gate"]["grew"] and o["gate"]["covered"]
    assert any("m_y = 5" in r for r in o["gate"]["reasons"])


def test_w_gate_fails_when_peak_too_late(mod, tmp_path):
    build(mod, tmp_path, "W", peak=200.0)
    assert run(mod, tmp_path, "W") == 0
    o = read(tmp_path, "t242_W.json")
    assert o["gate"]["covered"] is False and o["H_launch_allowed"] is False
    assert o["W"]["primary"]["summary"] is None and o["W"]["fixed"]["summary"] is not None


def test_visibility_window_ends_by_peak_and_needs_positive_early(mod):
    n = 200
    p = np.full(n, 1.0)
    p[60] = 1e6                                                         # after the peak: not counted
    p[30:35] = 150.0                                                    # ends at index 34 <= peak 40
    run_ = {"diag": {"ni": np.sqrt(p)[:, None].astype(complex)}, "columns": {5: 0}, "steps": np.arange(n) * 87}
    v = mod.visibility(run_, 5, 40)
    assert v["window_end_index"] == 34 and v["ratio"] == pytest.approx(150.0) and v["visible"] is True
    p[30:35] = 99.0
    v = mod.visibility({**run_, "diag": {"ni": np.sqrt(p)[:, None].astype(complex)}}, 5, 40)
    assert v["visible"] is False
    q = np.zeros(n)
    q[30:35] = 1.0
    v = mod.visibility({**run_, "diag": {"ni": q[:, None].astype(complex)}}, 5, 40)
    assert v["early_mean_sq"] == 0 and v["ratio"] is None and v["visible"] is False
    v = mod.visibility({**run_, "diag": {"ni": np.sqrt(p)[:, None].astype(complex)}}, 5, 3)
    assert v["peak_mean_sq"] is None and v["visible"] is False


def test_mask_column_order(mod):
    cfg = config(mod, "W")
    mask = mod.kept_mask(cfg)
    assert not mask[0, 0] and not mask[mod.NY // 2].any() and not mask[:, -1].any()
    flat = np.flatnonzero(mask.ravel())
    for m in (4, 5):
        assert flat[mod.column(mask, m)] == m * mask.shape[1]
    with pytest.raises(mod.Invalid):
        mod.column(mask, mod.NY // 2)


def test_mask_matches_solver_on_production_grid(mod, monkeypatch):
    B = pytest.importorskip("opentrap.lhd_box2d")
    monkeypatch.setattr(mod, "NX", 96)
    monkeypatch.setattr(mod, "NY", 180)
    for arm in ("W", "H"):
        cfg = config(mod, arm)
        keys = {f for f in B.BoxConfig.__dataclass_fields__}
        box = B.BoxConfig(**{k: (tuple(v) if isinstance(v, list) else v) for k, v in cfg.items() if k in keys})
        assert np.array_equal(mod.kept_mask(cfg), B.response_table(box) != 0)
        assert box.ly == mod.LX * 180 / 96
    mask = mod.kept_mask(config(mod, "W"))
    assert mask[4, 0] and mask[5, 0] and mask.shape == (180, 49)


# ----------------------------------------------------------------------------------------------- pair

@pytest.mark.parametrize("qe_w, verdict", [(0.78, "HIT"), (0.95, "MISS")])
def test_pair_verdict(mod, tmp_path, qe_w, verdict):
    build(mod, tmp_path, "W", qe=qe_w)
    build(mod, tmp_path, "H")
    assert run(mod, tmp_path, "W") == 0
    assert run(mod, tmp_path, "H") == 0
    o = read(tmp_path, "t242_pair.json")
    f = o["forecast"]
    assert f["verdict"] == verdict and f["gate"]["passed"] is True
    assert f["ratio"] == pytest.approx((qe_w + 0.1) / 1.1, rel=1e-12)
    assert f["anchor_ratio"] == pytest.approx((qe_w + 0.2) / 1.2, rel=1e-12)
    assert o["H"]["gate"]["target_m_y"] == 4 and o["W"]["gate"]["target_m_y"] == 5
    assert o["pair_checks"]["config_differs_in"] == ["d", "eta_e"]
    assert o["saved_W_gate"]["passed"] is True and o["saved_W_gate"]["agrees"] is True
    c = o["comparison"]["primary"]
    assert c["S_particle"]["W_over_H"] == pytest.approx(f["ratio"])
    assert c["bands"]["qe"]["m5"]["W_minus_H"] == pytest.approx(-0.75 * (qe_w - 1.0))
    assert o["comparison"]["fixed"]["qe_total"]["W"] == pytest.approx(qe_w)
    assert o["H"]["config"]["d_kappa_b"] == pytest.approx(o["W"]["config"]["d_kappa_b"], rel=1e-15)


@pytest.mark.parametrize("which", ["h_invisible", "s_negative", "w_not_covered"])
def test_pair_inconclusive(mod, tmp_path, which):
    build(mod, tmp_path, "W", peak=200.0 if which == "w_not_covered" else 100.0)
    build(mod, tmp_path, "H", visible=which != "h_invisible", qe=-0.5 if which == "s_negative" else 1.0)
    assert run(mod, tmp_path, "H") == 0
    f = read(tmp_path, "t242_pair.json")["forecast"]
    assert f["verdict"] == "INCONCLUSIVE" and f["gate"]["passed"] is False and f["gate"]["reasons"]


def _cfg(k, v):
    return {"cfg_mut": lambda c: c.__setitem__(k, v)}


def _ms(k, v):
    return {"meta_mut": lambda m: m["matched_start"].__setitem__(k, v)}


@pytest.mark.parametrize("kw", [
    {"meta_mut": lambda m: m.__setitem__("series_sha256", "00" * 32)},
    {"meta_mut": lambda m: m.__setitem__("diagnostics_sha256", "00" * 32)},
    {"meta_mut": lambda m: m.__setitem__("test", "T-242")},
    {"meta_mut": lambda m: m.__setitem__("devices", ["cpu"])},
    {"meta_mut": lambda m: m.__setitem__("sources", {"scripts/t191_diag.py": "bb" * 32})},
    _ms("experiment", "T-210"), _ms("passed", False), _ms("arrays_sha256", "ee" * 32),
    _cfg("d", 0.25), _cfg("eta_e", 0.0), _cfg("eta_i", 0.5), _cfg("ny", 18), _cfg("lx", 3.2),
    {"series_mut": lambda z: z["qe"].__setitem__(5, np.nan)},
    {"diag_mut": lambda z, mask: z["qe_B_my"].__setitem__((7, 0), z["qe_B_my"][7, 0] + 1.0)},
    {"diag_mut": lambda z, mask: z.__setitem__("ni", z["ni"][:, :-1])},
])
def test_w_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, "W", **kw)
    assert run(mod, tmp_path, "W") == 2
    assert not (tmp_path / "findings" / "t242_W.json").exists()


@pytest.mark.parametrize("kw", [
    {"ions": "22" * 32},
    _cfg("beta", 0.1),
    {"meta_mut": lambda m: m.__setitem__("sources", dict(SOURCES, **{"scripts/t242_run.py": "dd" * 32}))},
])
def test_pair_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, "W")
    build(mod, tmp_path, "H", **kw)
    assert run(mod, tmp_path, "H") == 2
    assert not (tmp_path / "findings" / "t242_pair.json").exists()


def test_pair_refuses_identical_records(mod, tmp_path):
    build(mod, tmp_path, "W")
    build(mod, tmp_path, "H")
    w, h = tmp_path / "logs" / "t242" / "W", tmp_path / "logs" / "t242" / "H"
    (h / "series.npz").write_bytes((w / "series.npz").read_bytes())    # H series = W series, hash recorded
    meta = json.loads((h / "run.json").read_text())
    meta["series_sha256"] = sha(h / "series.npz")
    write_json(h / "run.json", meta)
    assert run(mod, tmp_path, "H") == 2
    assert not (tmp_path / "findings" / "t242_pair.json").exists()
