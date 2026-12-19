"""T-175 species-factorial scorer: synthetic records only (no real outputs, temporary OPENTRAP_HOME)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

W128 = "26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6"
W256 = "ab" * 32
KEYS = {"A": "S2|d0.2|m128|fixed1", "B": "S2|d0.2|m256|fixed1"}
NAMES = {"A": "t169_s1_m128", "B": "t169_s1_m256"}


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t175_species_score")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def w_of(t):
    return np.where(t <= 100, np.exp(t / 10), np.exp(10 - (t - 100) / 50))


def moments(s, n):
    """Per-key scales: gi = s_D, ge = 0.5 s_D, qi = 0.8 s_qi, qe = s_qe; a scalar scales all."""
    if not isinstance(s, dict):
        s = {"D": s, "qe": s, "qi": s}
    o = np.ones(n)
    return dict(gi=o * s["D"], ge=o * .5 * s["D"], qi=o * .8 * s["qi"], qe=o * s["qe"])


def write_json(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj))


def ref_config(mod):
    return dict(mod.t172.CONFIG, t_end=768 * 87 * mod.DT, diag_every=87, track_modes=[[0, 10], [0, 5]],
                seed_amp=1e-4, modes=None)


def build_refs(mod, root, *, saved_peak_shift=0.0):
    t172 = mod.t172
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=1e-8, e=1e-8), weights_sha256=W128, arrays_sha256="0" * 64)
    write_json(root / "logs" / "t172" / "run.json",
               dict(complete=True, dt=t172.DT, split_step=454 * 87, config=ref_config(mod), matched_start=ms,
                    series_sha256="f" * 64))
    write_json(root / "findings" / "t168_start_fields.json",
               dict(device="cpu", flags=dict(all_predictions_pass=True),
                    settings={"seed1|m128": {"sha256": {"ion_weights": W128}},
                              "seed1|m256": {"sha256": {"ion_weights": W256}}}))
    st = np.arange(0, 1000 * 87 + 1, 87)
    t = st * mod.DT
    sd = root / "logs" / "t145_series"
    sd.mkdir(parents=True, exist_ok=True)
    ky = np.array([0.0, 1.0, 2.0])
    saved, means, devs = {}, {}, {}
    for lab, s in (("A", 1.0), ("B", 2.0)):
        g = dict(t=t, W=w_of(t), w2i=np.full(len(t), .01 * s), w2e=np.full(len(t), .02 * s), **moments(s, len(t)))
        np.savez(sd / (KEYS[lab].replace("|", "_") + ".npz"), kys=np.tile([1.0, 2.0, 1.0], (len(t), 1)), ky=ky, **g)
        dev = t172.development(st, t, g["W"])
        post = mod.post_stats(g, dev["t_peak"] + 30, dev["t_peak"] + 130)
        saved[lab] = dict(peak=dev["t_peak"] + saved_peak_shift, flags=["synthetic flag"], post=post)
        q = mod.quantities({k: g[k][488:768] for k in ("gi", "ge", "qi", "qe")})
        means[lab] = {k: float(np.mean(v)) for k, v in q.items()}
        devs[NAMES[lab]] = dev
    write_json(root / "findings" / "t169_matched_score.json",
               dict(pairs=dict(seed1=dict(matched_start={"128": dict(passed=True, weights_sha256=W128),
                                                         "256": dict(passed=True, weights_sha256=W256)},
                                          m128=saved["A"], m256=saved["B"]))))
    write_json(root / "findings" / "t174_repeat.json",
               dict(span=dict(steps=[488 * 87, 767 * 87], n_samples=280),
                    keys={NAMES[k]: v for k, v in KEYS.items()},
                    runs={NAMES[k]: dict(means=v) for k, v in means.items()}, development=devs))


def write_run(mod, root, label, scale, *, series_mut=None, meta_mut=None, state_mut=None, keep_archive=True):
    i, e = mod.RUNS[label]
    combo = f"i{i}_e{e}"
    d = root / "logs" / "t175" / combo
    (d / "start").mkdir(parents=True, exist_ok=True)
    steps = mod.STEPS.copy()
    t = steps * mod.DT
    n = len(steps)
    z = dict(step=steps, t=t, W=w_of(t), w2i=np.full(n, .03), w2e=np.full(n, .04), phi=np.ones(n),
             geb=np.ones(n), qeb=np.ones(n), kys=np.tile([1.0, 3.0, 0.0], (n, 1)), ky=np.array([0.0, 1.0, 2.0]),
             **moments(scale, n))
    if series_mut:
        series_mut(z)
    np.savez(d / "series.npz", **z)
    arch = d / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(3) * i + e)
    digest = sha(arch)
    if keep_archive:
        arch.replace(d / "start" / f"initial-{digest}.npz")
    else:
        arch.unlink()
    cfg = dict(ref_config(mod), n_ion=i * mod.CELLS, n_ele=e * mod.CELLS, t_end=mod.N_END * mod.DT)
    ms = dict(passed=True, seed=1, ion_ppc=i, electron_ppc=e, device="cuda:0", ions_sha256="1" * 64,
              electrons_sha256="2" * 64, weights_sha256=W256 if i == 256 else W128, arrays_sha256=digest,
              t169_relative=dict(phi=1e-7, db=1e-7, e=2e-7), cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7))
    meta = dict(test="T-175", combo=combo, complete=True, dt=mod.DT, n_steps=mod.N_END, diag_every=87,
                n_samples=n, ion_ppc=i, electron_ppc=e, config=cfg,
                config_changes=dict(n_ion=cfg["n_ion"], n_ele=cfg["n_ele"], t_end=cfg["t_end"]),
                config_check=dict(identical=True), matched_start=ms, devices=["cuda:0"], calls=1,
                wall_seconds=1.0, series_sha256=sha(d / "series.npz"), series_keys=sorted(z))
    state = dict(complete=True, matched_start=json.loads(json.dumps(ms)))
    if meta_mut:
        meta_mut(meta)
    if state_mut:
        state_mut(state)
    write_json(d / "run.json", meta)
    write_json(d / "state.json", state)


def build(mod, root, I=1.3, E=1.1, *, with_e=True, **kw):
    build_refs(mod, root, **{k: v for k, v in kw.items() if k == "saved_peak_shift"})
    run_kw = {k: v for k, v in kw.items() if k != "saved_peak_shift"}
    write_run(mod, root, "I", I, **run_kw)
    if with_e:
        write_run(mod, root, "E", E)


def outputs(root):
    f = root / "findings"
    return [(f / n).exists() for n in ("t175_species_score.json", "t175_ion_only.json")]


def test_happy_path_formulas_signs_and_filename(mod, tmp_path):
    build(mod, tmp_path, I=1.3, E=0.9)
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert outputs(tmp_path) == [True, False]
    out = json.loads((tmp_path / "findings" / "t175_species_score.json").read_text())
    p = out["primary"]
    for k in ("D", "qe", "qi", "qe_minus_ge"):
        fr = p["changes_and_fractions"][k]
        assert fr["fi"] == pytest.approx(.3, rel=1e-12)
        assert fr["fe"] == pytest.approx(-.1, rel=1e-12)            # negative kept, no clamping
        assert fr["interaction"] == pytest.approx(.8, rel=1e-12)
        a, b = p["means"]["A"][k], p["means"]["B"][k]
        assert fr["I_minus_A"] == pytest.approx(p["means"]["I"][k] - a)
        assert fr["residual_B_minus_A_minus_both"] == pytest.approx((b - a) * .8, rel=1e-12)
    assert p["means"]["A"]["D"] == pytest.approx(1.5 / .4)
    assert p["means"]["B"]["qe_minus_ge"] == pytest.approx(2 * .5)
    assert p["verdicts"]["ion_over_electron"]["verdict"] == "HIT"
    assert p["verdicts"]["no_single_species_075"]["verdict"] == "HIT"
    assert p["context"]["I"]["ky0_fraction"] == pytest.approx(.25)
    assert p["context"]["A"]["ky0_fraction"] == pytest.approx(.25)
    assert p["context"]["E"]["w2e_max"] == {"span": .04, "record": .04}
    s = out["secondary"]
    assert s["original_reference_mismatch"] is None
    assert all(c["peak_consistent"] and c["post_consistent"] for c in s["original_reference_checks"].values())
    assert s["fractions"]["D"]["fi"] == pytest.approx(.3, rel=1e-9)
    assert s["development"]["I"]["passed"] is True
    assert s["original_flags"]["A"] == ["synthetic flag"]
    assert out["runs"]["I"]["config_differs_from_t172_in"] == ["n_ion", "t_end"]


def test_electron_larger_misses_first_component(mod, tmp_path):
    build(mod, tmp_path, I=1.1, E=1.3)
    out = mod.analyse(tmp_path)
    assert out["primary"]["verdicts"]["ion_over_electron"]["verdict"] == "MISS"


def test_one_species_reaching_both_gaps_misses(mod, tmp_path):
    build(mod, tmp_path, I=1.8, E=1.0)
    v = mod.analyse(tmp_path)["primary"]["verdicts"]
    assert v["ion_over_electron"]["verdict"] == "HIT"
    assert v["no_single_species_075"]["verdict"] == "MISS"
    assert v["no_single_species_075"]["species_reaching_on_both"] == {"fi": True, "fe": False}


def test_reaching_on_one_quantity_only_hits(mod, tmp_path):
    build(mod, tmp_path, I={"D": 1.8, "qe": 1.5, "qi": 1.0}, E=1.0)
    v = mod.analyse(tmp_path)["primary"]["verdicts"]["no_single_species_075"]
    assert v["verdict"] == "HIT" and v["stricter_reading_all_below_075"] is False


def fr(fi_d, fe_d, fi_q, fe_q):
    return {"D": {"fi": fi_d, "fe": fe_d}, "qe": {"fi": fi_q, "fe": fe_q}}


@pytest.mark.parametrize("f, ion, single", [
    (fr(.5, .5, .6, .1), "MISS", "HIT"),            # fi == fe on D: not strictly larger
    (fr(.75, .1, .75, .1), "HIT", "MISS"),          # exactly 0.75 on both reaches
    (fr(.75, .1, .7499999, .1), "HIT", "HIT"),
    (fr(.1, .75, .2, .8), "MISS", "MISS"),          # electron reaches both
    (fr(-.2, -.3, .1, 0.0), "HIT", "HIT"),
    (fr(.9, .0, .2, .9), "MISS", "HIT"),            # each species reaches on one quantity only
])
def test_verdict_boundaries(mod, f, ion, single):
    v = mod.verdicts(f)
    assert v["ion_over_electron"]["verdict"] == ion
    assert v["no_single_species_075"]["verdict"] == single


def test_zero_gap_is_inconclusive(mod):
    m = {lab: {k: 1.0 for k in mod.QUANTS} for lab in "ABIE"}
    f = mod.fractions(m, ("I", "E"))
    assert f["D"]["fi"] is None and f["D"]["interaction"] is None
    v = mod.verdicts(f)
    assert {x["verdict"] for x in v.values()} == {"INCONCLUSIVE"}


def test_fraction_formula_independent(mod):
    m = {"A": {"D": 2.0, "qe": 1.0, "qi": 1.0, "qe_minus_ge": .1},
         "B": {"D": 4.0, "qe": 3.0, "qi": 2.0, "qe_minus_ge": .5},
         "I": {"D": 3.0, "qe": 1.5, "qi": 1.0, "qe_minus_ge": .3},
         "E": {"D": 1.0, "qe": 2.5, "qi": 3.0, "qe_minus_ge": .2}}
    f = mod.fractions(m, ("I", "E"))
    assert f["D"]["fi"] == .5 and f["D"]["fe"] == -.5 and f["D"]["interaction"] == 1.0
    assert f["qe"]["fi"] == .25 and f["qe"]["fe"] == .75 and f["qe"]["interaction"] == 0.0
    assert f["qe_minus_ge"]["changes_over_abs_A_qe"]["B_minus_A"] == pytest.approx(.4)
    assert f["D"]["residual_B_minus_A_minus_both"] == 2.0


def test_ion_only_interim(mod, tmp_path):
    build(mod, tmp_path, with_e=False)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
    assert mod.main(["--root", str(tmp_path), "--ion-only"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t175_ion_only.json").read_text())
    assert out["interim_ion_only"] is True and out["primary"]["verdicts"] is None
    assert "fe" not in out["primary"]["changes_and_fractions"]["D"]
    assert out["primary"]["changes_and_fractions"]["D"]["fi"] == pytest.approx(.3)
    assert "prediction" not in out


def test_secondary_flags_peak_mismatch_without_refusing(mod, tmp_path):
    build(mod, tmp_path, saved_peak_shift=1.0)
    assert mod.main(["--root", str(tmp_path)]) == 0
    s = json.loads((tmp_path / "findings" / "t175_species_score.json").read_text())["secondary"]
    assert "A: peak" in s["original_reference_mismatch"] and "B: peak" in s["original_reference_mismatch"]


def _set(path, value):
    def f(d):
        *head, last = path
        for k in head:
            d = d[k]
        d[last] = value
    return f


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_set(["series_sha256"], "0" * 64)),
    dict(meta_mut=_set(["config", "beta"], .31)),
    dict(meta_mut=_set(["config", "diag_every"], 1)),
    dict(meta_mut=_set(["config", "n_ele"], 256 * 9216)),
    dict(meta_mut=_set(["devices"], ["cpu"])),
    dict(meta_mut=_set(["complete"], False)),
    dict(meta_mut=_set(["config_check", "identical"], False)),
    dict(meta_mut=_set(["matched_start", "device"], "cpu")),
    dict(meta_mut=_set(["matched_start", "cpu_relative", "e"], 2e-5)),
    dict(meta_mut=_set(["matched_start", "t169_relative", "phi"], float("nan"))),
    dict(meta_mut=_set(["matched_start", "weights_sha256"], W128)),
    dict(meta_mut=_set(["matched_start", "ions_sha256"], "xyz")),
    dict(state_mut=_set(["complete"], False)),
    dict(state_mut=_set(["matched_start", "ions_sha256"], "3" * 64)),
    dict(keep_archive=False),
    dict(series_mut=lambda z: z["qe"].__setitem__(5, np.nan)),
    dict(series_mut=lambda z: z.__setitem__("t", z["t"] * (1 + 1e-12))),
    dict(series_mut=lambda z: z.__setitem__("W", z["W"][:-1])),
    dict(series_mut=lambda z: z.__setitem__("step", z["step"] + 1)),
    dict(series_mut=lambda z: z.__setitem__("ky", np.array([1.0, 2.0, 3.0]))),
])
def test_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert mod.main(["--root", str(tmp_path), "--ion-only"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_control_mismatch_refused(mod, tmp_path):
    build(mod, tmp_path)
    p = tmp_path / "findings" / "t174_repeat.json"
    j = json.loads(p.read_text())
    j["runs"]["t169_s1_m128"]["means"]["qe"] *= 1 + 1e-9
    p.write_text(json.dumps(j))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def test_span_uses_each_endpoint_once(mod):
    g = {k: np.zeros_like(mod.STEPS, dtype=float) for k in ("gi", "ge", "qi", "qe", "W")}
    g["qe"][[487, 488, 767, 768]] = [1000, 110, 170, 2000]
    g["gi"][488:768] = np.arange(280)
    values, _ = mod.span({"steps": mod.STEPS, "g": g})
    assert values["qe"] == values["qe_minus_ge"] == 1.
    assert values["D"] == pytest.approx(139.5 / .4)


def test_nonfinite_reference_refused(mod, tmp_path):
    build(mod, tmp_path)
    p = tmp_path / "findings" / "t174_repeat.json"
    j = json.loads(p.read_text())
    j["runs"]["t169_s1_m128"]["means"]["qe"] = float("nan")
    p.write_text(json.dumps(j))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def test_identical_i_and_e_refused(mod, tmp_path):
    build(mod, tmp_path)
    d = tmp_path / "logs" / "t175"
    raw = (d / "i256_e128" / "series.npz").read_bytes()
    (d / "i128_e256" / "series.npz").write_bytes(raw)
    p = d / "i128_e256" / "run.json"
    j = json.loads(p.read_text())
    j["series_sha256"] = hashlib.sha256(raw).hexdigest()
    p.write_text(json.dumps(j))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
