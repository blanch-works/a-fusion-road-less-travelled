"""T-182 seed 2 species-factorial scorer: synthetic records only (no real outputs, temporary OPENTRAP_HOME)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

W1_128 = "26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6"     # T-172 seed 1 record
W128, W256 = "c9" * 32, "9a" * 32                                                   # synthetic seed 2 weights
KEYS = {"A": "S2|d0.2|m128|fixed2", "B": "S2|d0.2|m256|fixed2"}
NAMES = {"A": "t169_s2_m128", "B": "t169_s2_m256"}


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t182_species_score")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def w_of(t, peak=100.0):
    return np.where(t <= peak, np.exp(t / 10), np.exp(peak / 10 - (t - peak) / 50))


def moments(s, n):
    """gi = s, ge = 0.5 s, qi = 0.8 s, qe = s, geb = 0.1 s, qeb = 0.2 s."""
    o = np.ones(n)
    return dict(gi=o * s, ge=o * .5 * s, qi=o * .8 * s, qe=o * s, geb=o * .1 * s, qeb=o * .2 * s)


def write_json(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj))


def ref_config(sc):
    return dict(sc.t172.CONFIG, t_end=768 * 87 * sc.DT, diag_every=87, track_modes=[[0, 10], [0, 5]],
                seed_amp=1e-4, modes=None)


def build_refs(mod, root, *, b_peak=100.0):
    sc, t172 = mod.sc, mod.sc.t172
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=1e-8, e=1e-8), weights_sha256=W1_128, arrays_sha256="0" * 64)
    write_json(root / "logs" / "t172" / "run.json",
               dict(complete=True, dt=t172.DT, split_step=454 * 87, config=ref_config(sc), matched_start=ms,
                    series_sha256="f" * 64))
    write_json(root / "findings" / "t168_start_fields.json",
               dict(device="cpu", flags=dict(all_predictions_pass=True),
                    settings={"seed2|m128": {"sha256": {"ion_weights": W128}},
                              "seed2|m256": {"sha256": {"ion_weights": W256}}}))
    st = np.arange(0, 1000 * 87 + 1, 87)
    t = st * sc.DT
    sd = root / "logs" / "t145_series"
    sd.mkdir(parents=True, exist_ok=True)
    saved, means, devs, hashes, mags = {}, {}, {}, {}, {}
    for lab, s in (("A", 1.0), ("B", 2.0)):
        g = dict(t=t, W=w_of(t, b_peak if lab == "B" else 100.0), w2i=np.full(len(t), .01 * s),
                 w2e=np.full(len(t), .02 * s), **moments(s, len(t)))
        p = sd / (sc.base.safe_name(KEYS[lab]) + ".npz")
        np.savez(p, kys=np.tile([1.0, 2.0, 1.0], (len(t), 1)), ky=np.array([0.0, 1.0, 2.0]), **g)
        hashes[NAMES[lab]] = sha(p)
        dev = t172.development(st, t, g["W"])
        saved[lab] = dict(peak=dev["t_peak"], flags=["synthetic flag"],
                          post=sc.post_stats(g, dev["t_peak"] + 30, dev["t_peak"] + 130))
        q = sc.quantities({k: g[k][488:768] for k in ("gi", "ge", "qi", "qe")})
        means[NAMES[lab]] = dict(means={k: float(np.mean(v)) for k, v in q.items()})
        devs[NAMES[lab]] = dev
        mags[NAMES[lab]] = {"ge": {"magnetic": .1 * s}, "qe": {"magnetic": .2 * s}}
    write_json(root / "findings" / "t169_matched_score.json",
               dict(pairs=dict(seed2=dict(keys={"128": KEYS["A"], "256": KEYS["B"]},
                                          matched_start={"128": dict(passed=True, seed=2, weights_sha256=W128),
                                                         "256": dict(passed=True, seed=2, weights_sha256=W256)},
                                          m128=saved["A"], m256=saved["B"]))))
    keys = {NAMES[k]: v for k, v in KEYS.items()}
    write_json(root / "findings" / "t174_repeat.json",
               dict(span=dict(steps=[488 * 87, 767 * 87], n_samples=280), keys=keys, runs=means, development=devs))
    write_json(root / "findings" / "t176_drift_split.json", dict(keys=keys, series_sha256=hashes, means=mags))


def write_run(mod, root, label, scale, *, series_mut=None, meta_mut=None):
    sc = mod.sc
    i, e = mod.RUNS[label]
    combo = f"i{i}_e{e}"
    d = root / "logs" / "t182" / combo
    (d / "start").mkdir(parents=True, exist_ok=True)
    steps = sc.STEPS.copy()
    t = steps * sc.DT
    n = len(steps)
    z = dict(step=steps, t=t, W=w_of(t), w2i=np.full(n, .03), w2e=np.full(n, .04), phi=np.ones(n),
             kys=np.tile([1.0, 3.0, 0.0], (n, 1)), ky=np.array([0.0, 1.0, 2.0]), **moments(scale, n))
    if series_mut:
        series_mut(z)
    np.savez(d / "series.npz", **z)
    arch = d / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(3) * i + e)
    digest = sha(arch)
    arch.replace(d / "start" / f"initial-{digest}.npz")
    cfg = dict(ref_config(sc), n_ion=i * sc.CELLS, n_ele=e * sc.CELLS, t_end=sc.N_END * sc.DT, rng_seed=2)
    ms = dict(passed=True, seed=2, ion_ppc=i, electron_ppc=e, device="cuda:0", ions_sha256="1" * 64,
              electrons_sha256="2" * 64, weights_sha256=W256 if i == 256 else W128, arrays_sha256=digest,
              t169_relative=dict(phi=1e-7, db=1e-7, e=2e-7), cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7))
    meta = dict(test="T-182", combo=combo, complete=True, dt=sc.DT, n_steps=sc.N_END, diag_every=87,
                n_samples=n, ion_ppc=i, electron_ppc=e, config=cfg,
                config_changes=dict(n_ion=cfg["n_ion"], n_ele=cfg["n_ele"], t_end=cfg["t_end"]),
                config_check=dict(captured=mod.CAPTURED, compared=mod.COMPARED, identical=True), matched_start=ms,
                devices=["cuda:0"], calls=1, wall_seconds=1.0, series_sha256=sha(d / "series.npz"),
                series_keys=sorted(z))
    if meta_mut:
        meta_mut(meta)
    write_json(d / "run.json", meta)
    write_json(d / "state.json", dict(complete=True, matched_start=meta["matched_start"]))


def build(mod, root, I=1.3, E=0.9, *, with_e=True, b_peak=100.0, **kw):
    build_refs(mod, root, b_peak=b_peak)
    write_run(mod, root, "I", I, **kw)
    if with_e:
        write_run(mod, root, "E", E)


def outputs(root):
    f = root / "findings"
    return [(f / n).exists() for n in ("t182_species_score.json", "t182_ion_only.json")]


def test_happy_path_both_clocks_components_and_forecasts(mod, tmp_path):
    build(mod, tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert outputs(tmp_path) == [True, False]
    out = json.loads((tmp_path / "findings" / "t182_species_score.json").read_text())
    assert out["test"] == "T-182" and out["seed"] == 2
    p = out["primary"]
    for k in ("D", "qe", "qi", "qe_minus_ge"):
        fr = p["changes_and_fractions"][k]
        assert fr["fi"] == pytest.approx(.3) and fr["fe"] == pytest.approx(-.1)      # signed, no clamping
        assert fr["residual_B_minus_A_minus_both"] == pytest.approx(.8 * (p["means"]["B"][k] - p["means"]["A"][k]))
    v = p["verdicts"]
    assert {k: x["verdict"] for k, x in v.items()} == {"ion_over_electron": "HIT", "no_single_species_075": "HIT",
                                                       "interaction_positive": "HIT"}
    c = p["components"]["contrasts"]
    assert c["qe"]["total"]["I_minus_A"] == pytest.approx(.3)
    assert c["qe"]["magnetic"]["I_minus_A"] == pytest.approx(.06)
    assert c["qe"]["electric"]["B_minus_I_minus_E_plus_A"] == pytest.approx(.8 * .8)
    assert c["qe_minus_ge"]["magnetic"]["B_minus_A"] == pytest.approx(.1)
    assert p["components"]["window_sensitivity"]["contrasts"]["D"]["I_minus_A"]["min"] == pytest.approx(.3 * 1.5 / .4)
    assert all(f["passed"] for f in p["development_flags"].values()) and p["t174_development_mismatch"] is None
    s = out["secondary"]
    assert s["clock"] == "development" and s["original_reference_mismatch"] is None
    assert s["fractions"]["D"]["fi"] == pytest.approx(.3, rel=1e-9)
    assert s["descriptive_same_criteria_not_scored"]["interaction_positive"] == "HIT"
    assert s["components"]["contrasts"]["ge"]["magnetic"]["E_minus_A"] == pytest.approx(-.01)
    assert out["runs"]["I"]["config_differs_from_t172_in"] == ["n_ion", "rng_seed", "t_end"]
    assert out["archives"]["A"]["path"].startswith("logs/t145_series/")


def test_large_species_changes_miss_two_forecasts(mod, tmp_path):
    build(mod, tmp_path, I=1.8, E=1.5)
    v = mod.analyse(tmp_path)["primary"]["verdicts"]
    assert v["ion_over_electron"]["verdict"] == "HIT"
    assert v["no_single_species_075"]["verdict"] == "MISS"
    assert v["interaction_positive"]["verdict"] == "MISS"
    assert v["interaction_positive"]["values"]["D"] == pytest.approx(-.3 * 1.5 / .4)


def test_zero_gap_fraction_forecasts_inconclusive_interaction_scored(mod):
    m = {"A": dict.fromkeys(mod.sc.QUANTS, 1.0), "B": dict.fromkeys(mod.sc.QUANTS, 1.0),
         "I": dict.fromkeys(mod.sc.QUANTS, .5), "E": dict.fromkeys(mod.sc.QUANTS, .5)}
    v = mod.forecasts(mod.sc.fractions(m, ("I", "E")))
    assert v["ion_over_electron"]["verdict"] == v["no_single_species_075"]["verdict"] == "INCONCLUSIVE"
    assert v["interaction_positive"]["verdict"] == "HIT"
    m["I"] = m["E"] = dict.fromkeys(mod.sc.QUANTS, 1.0)
    assert mod.forecasts(mod.sc.fractions(m, ("I", "E")))["interaction_positive"]["verdict"] == "MISS"   # 0 not > 0


def test_development_flag_reported_not_refused(mod, tmp_path):
    build(mod, tmp_path, b_peak=115.0)                     # B peaks 25 before the span start (t = 140.2)
    assert mod.main(["--root", str(tmp_path)]) == 0
    f = json.loads((tmp_path / "findings" / "t182_species_score.json").read_text())["primary"]["development_flags"]
    assert f["B"]["passed"] is False and f["B"]["reason"] == "peak within 30 of window"
    assert f["A"]["passed"] is True


def test_ion_only_interim(mod, tmp_path):
    build(mod, tmp_path, with_e=False)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
    assert mod.main(["--root", str(tmp_path), "--ion-only"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t182_ion_only.json").read_text())
    assert out["interim_ion_only"] is True and out["primary"]["verdicts"] is None and "prediction" not in out
    assert "fe" not in out["primary"]["changes_and_fractions"]["D"]
    assert "descriptive_same_criteria_not_scored" not in out["secondary"]
    assert out["primary"]["components"]["contrasts"]["qe"]["total"]["I_minus_A"] == pytest.approx(.3)


def _set(path, value):
    def f(d):
        *head, last = path
        for k in head:
            d = d[k]
        d[last] = value
    return f


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_set(["test"], "T-175")),
    dict(meta_mut=_set(["config", "rng_seed"], 1)),
    dict(meta_mut=_set(["config", "beta"], .31)),
    dict(meta_mut=_set(["config_changes", "rng_seed"], 2)),
    dict(meta_mut=_set(["config_check", "captured"], "S2|d0.2|m128|fixed1")),
    dict(meta_mut=_set(["config_check", "compared"], "S2|d0.2|m256|fixed1")),
    dict(meta_mut=_set(["config_check", "identical"], False)),
    dict(meta_mut=_set(["matched_start", "seed"], 1)),
    dict(meta_mut=_set(["matched_start", "weights_sha256"], W128)),
    dict(meta_mut=_set(["matched_start", "t169_relative", "db"], 2e-5)),
    dict(meta_mut=_set(["series_sha256"], "0" * 64)),
    dict(series_mut=lambda z: z["qeb"].__setitem__(500, np.nan)),
])
def test_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert mod.main(["--root", str(tmp_path), "--ion-only"]) == 2
    assert outputs(tmp_path) == [False, False]


@pytest.mark.parametrize("fname, path, value", [
    ("t176_drift_split.json", ["series_sha256", "t169_s2_m128"], "e" * 64),
    ("t176_drift_split.json", ["means", "t169_s2_m256", "qe", "magnetic"], .41),
    ("t174_repeat.json", ["runs", "t169_s2_m256", "means", "qe"], 2.0 * (1 + 1e-9)),
    ("t174_repeat.json", ["keys", "t169_s2_m128"], "S2|d0.2|m128|fixed1"),
    ("t169_matched_score.json", ["pairs", "seed2", "matched_start", "256", "seed"], 1),
    ("t168_start_fields.json", ["settings", "seed2|m128", "sha256", "ion_weights"], W1_128),
])
def test_reference_mismatch_refused(mod, tmp_path, fname, path, value):
    build(mod, tmp_path)
    p = tmp_path / "findings" / fname
    j = json.loads(p.read_text())
    _set(path, value)(j)
    p.write_text(json.dumps(j))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def test_identical_i_and_e_refused(mod, tmp_path):
    build(mod, tmp_path)
    d = tmp_path / "logs" / "t182"
    raw = (d / "i256_e128" / "series.npz").read_bytes()
    (d / "i128_e256" / "series.npz").write_bytes(raw)
    p = d / "i128_e256" / "run.json"
    j = json.loads(p.read_text())
    j["series_sha256"] = hashlib.sha256(raw).hexdigest()
    p.write_text(json.dumps(j))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
