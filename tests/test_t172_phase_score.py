"""T-172 phase scorer: synthetic thresholds, phase and peak gating, time grid and corruption checks (no real outputs)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

SPLIT = 453 * 87                     # t = 130.10


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t172_phase_score")


def w_default(t):
    return np.where(t <= 100, np.exp(t / 10), np.exp(10 - (t - 100) / 50))


def pattern(mod, steps, values):
    """values[c] at window phase c (step - W0) % 87, zero elsewhere and outside the window."""
    p = np.zeros(len(steps))
    win = (steps >= mod.W0) & (steps < mod.W1)
    c = (steps - mod.W0) % 87
    for k, v in values.items():
        p[win & (c == k)] = v
    return p


def build(mod, root, *, split=SPLIT, W=w_default, flux=None, meta_over=None, mutate=None, config_over=None,
          ms_over=None):
    steps = mod.expected_steps(split)
    t = steps * mod.DT
    one = np.ones(len(steps))
    z = dict(step=steps, t=t, W=W(t), gi=one * 1.0, ge=one * .5, qi=one * .8, qe=one * 1.0, w2i=one * .01, w2e=one * .02,
             geb=one * .5, qeb=one, phi=one)
    if flux:
        z.update(flux(steps))
    if mutate:
        mutate(z)
    d = root / "logs" / "t172"
    d.mkdir(parents=True, exist_ok=True)
    np.savez(d / "series.npz", **z)
    cfg = dict(d=.2, tau=1.0, dt_lh=.2, em=True, grid_fp32=True, ion_grad_b=True, nx=96, ny=96, n_ion=128 * 96 ** 2,
               n_ele=128 * 96 ** 2, rng_seed=1, beta=.3, sigma=.645, mass_ratio=3670.48,
               lx=3.191060780883806, ly=3.191060780883806, zero_ky0=False, linear=False, eta_i=0., eta_e=0.,
               shape_correction=True, modes=None, k_cut_abs=None, k_cut_frac=2/3)
    cfg.update(config_over or {})
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=2e-8, e=3e-8),
              weights_sha256="26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6")
    ms.update(ms_over or {})
    meta = dict(complete=True, dt=0.2 / np.sqrt(3670.48), split_step=split, config=cfg, matched_start=ms,
                series_sha256=hashlib.sha256((d / "series.npz").read_bytes()).hexdigest())
    meta.update(meta_over or {})
    (d / "run.json").write_text(json.dumps(meta))
    return steps


def test_constant_hit_and_cli(mod, tmp_path):
    build(mod, tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 0
    dst = tmp_path / "findings" / "t172_phase_score.json"
    assert dst.exists() and not dst.with_suffix(".json.tmp").exists()
    out = json.loads(dst.read_text())
    assert out["verdict"] == "HIT" and out["development"]["passed"]
    assert out["dense"]["D"] == pytest.approx(1.5 / .4)
    assert out["dense"]["qe_minus_ge"] == pytest.approx(.5)
    assert len(out["phase_means"]["D"]) == 87 and out["n_steps"] == 24360 and out["rows"] == 280
    assert out["window_steps"] == [488 * 87, 768 * 87 - 1]
    assert abs(out["deviation"]["qe"]["closure"]) < 1e-12
    assert out["w2_max"]["w2e"]["window"] == pytest.approx(.02)


@pytest.mark.parametrize("a,verdict", [(.049, "HIT"), (.051, "MISS")])
def test_phase_threshold(mod, tmp_path, a, verdict):
    # qe = 1 +/- a at offsets 0 and 1 (zero mean): worst deviation a
    build(mod, tmp_path, flux=lambda s: {"qe": 1 + pattern(mod, s, {0: a, 1: -a})})
    out = mod.analyse(tmp_path)
    assert out["deviation"]["qe"]["worst"] == pytest.approx(a, rel=1e-9)
    assert out["deviation"]["qe"]["offset0"] == pytest.approx(a, rel=1e-9)
    assert out["phase_means"]["qe"][2] == pytest.approx(1.0)
    assert out["verdict"] == verdict


def test_threshold_is_strict(mod):
    s = {"deviation": {k: {"worst": .05} for k in ("D", "qe", "qe_minus_ge")},
         "reduced_sign": {"dense": 1, "mismatches": 0}}
    assert mod.verdict(True, s)[0] == "MISS"
    s["deviation"]["D"]["worst"] = s["deviation"]["qe"]["worst"] = s["deviation"]["qe_minus_ge"]["worst"] = .0499999
    assert mod.verdict(True, s)[0] == "HIT"
    assert mod.verdict(False, s)[0] == "INCONCLUSIVE"


def test_reduced_sign_flip_is_miss(mod, tmp_path):
    # qe - ge = 0.01 dense, -0.01 at offset 5; deviations only 2 % of qe
    build(mod, tmp_path, flux=lambda s: {"ge": .99 + pattern(mod, s, {5: .02, 6: -.02})})
    out = mod.analyse(tmp_path)
    assert out["deviation"]["qe_minus_ge"]["worst"] == pytest.approx(.02, rel=1e-6)
    assert out["deviation"]["qe_minus_ge"]["worst_offset"] in (5, 6)
    assert out["reduced_sign"]["dense"] == 1 and out["reduced_sign"]["mismatches"] == 1
    assert out["reduced_sign"]["phases"][5] == -1
    assert out["verdict"] == "MISS"


def test_zero_reduced_and_zero_denominator_inconclusive(mod, tmp_path):
    build(mod, tmp_path, flux=lambda s: {"ge": np.ones(len(s))})
    assert mod.analyse(tmp_path)["verdict"] == "INCONCLUSIVE"
    build(mod, tmp_path, flux=lambda s: {"qe": np.zeros(len(s)), "ge": -np.ones(len(s))})
    out = mod.analyse(tmp_path)
    assert out["deviation"]["qe"] is None and out["verdict"] == "INCONCLUSIVE"


@pytest.mark.parametrize("W", [
    lambda t: np.where(t <= 120, np.exp(t / 10), np.exp(12 - (t - 120) / 50)),       # peak 20 before window
    lambda t: np.where(t <= 100, np.exp(t / 30), np.exp(10 / 3 - (t - 100) / 50)),   # growth exp(3.3)
    lambda t: np.exp(-t / 50),                                                        # peak at step 0
])
def test_development_gate(mod, tmp_path, W):
    build(mod, tmp_path, W=W)
    out = mod.analyse(tmp_path)
    assert not out["development"]["passed"] and out["verdict"] == "INCONCLUSIVE"


def test_peak_only_on_87_grid(mod, tmp_path):
    def spike(z):
        z["W"][SPLIT // 87 + 1] = 1e9          # step SPLIT + 1, off the 87-step grid, 10 before the window
        z["W"][-100] = 1e8                     # inside the window
    build(mod, tmp_path, mutate=spike)
    out = mod.analyse(tmp_path)
    assert out["development"]["passed"] and out["development"]["t_peak"] < 101
    assert out["W_window_max"]["value"] == pytest.approx(1e8)
    assert out["verdict"] == "HIT"


def _drop(z):
    for k in z:
        z[k] = np.delete(z[k], 1000)


def _shift(z):
    z["t"][-5000] += z["t"][1] - z["t"][0]


def _wrong_step(z):
    z["step"][-1] -= 1


def _nan(z):
    z["qe"][30000 - 3000] = np.nan


def _missing(z):
    del z["geb"]


def _twod(z):
    z["phi"] = np.stack([z["phi"], z["phi"]], axis=1)


def _negw(z):
    z["W"][3] = -1.0


@pytest.mark.parametrize("kw", [
    dict(meta_over={"complete": False}), dict(meta_over={"dt": 0.2 / np.sqrt(3670.48) * (1 + 1e-9)}),
    dict(meta_over={"split_step": SPLIT + 1}), dict(meta_over={"split_step": 489 * 87}),
    dict(split=300 * 87), dict(meta_over={"series_sha256": "0" * 64}), dict(meta_over={"config": None}),
    dict(config_over={"rng_seed": 2}), dict(config_over={"grid_fp32": False}), dict(config_over={"n_ele": 1}),
    dict(config_over={"d": .07}), dict(ms_over={"passed": False}), dict(ms_over={"ppc": 256}),
    dict(config_over={"beta": .1}), dict(config_over={"lx": 4.}), dict(config_over={"k_cut_abs": 40.}),
    dict(ms_over={"weights_sha256": "0"*64}), dict(ms_over={"device": "cpu"}),
    dict(ms_over={"cpu_relative": dict(phi=0., db=0., e=1e-5)}), dict(split=452*87),
    dict(ms_over={"recipe": "T-166"}), dict(mutate=_drop), dict(mutate=_shift), dict(mutate=_nan),
    dict(mutate=_missing), dict(mutate=_twod), dict(mutate=_negw), dict(mutate=_wrong_step),
])
def test_refuses_invalid(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (tmp_path / "findings" / "t172_phase_score.json").exists()


def test_missing_files(mod, tmp_path):
    assert mod.main(["--root", str(tmp_path)]) == 2
