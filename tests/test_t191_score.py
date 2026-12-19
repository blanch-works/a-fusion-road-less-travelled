"""T-191 512/256 screen scorer: synthetic records only (no real outputs, temporary OPENTRAP_HOME)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

W1_128 = "26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6"     # T-172 seed 1 record
PRIOR = {1: ("T-175", "t175_species_score"), 2: ("T-182", "t182_species_score")}
PATTERN = np.zeros(49)
PATTERN[[0, 3, 48]] = (1.5, -0.75, 0.25)                                         # signed, sums to 1


@pytest.fixture
def mod(monkeypatch, tmp_path, request):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t191_score")
    # Exercise full-size complex histories once. Keep rejection tests cheap on disk.
    if request.node.name != "test_happy_path_per_seed_forecasts_components_and_diagnostics":
        monkeypatch.setattr(scorer, "N_MODES", 4)
    return scorer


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


def key(s):
    return f"S2|d0.2|m256|fixed{s}"


def build_refs(mod, root, *, b_scale=1.0):
    sc, t172 = mod.sc, mod.sc.t172
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=1e-8, e=1e-8), weights_sha256=W1_128, arrays_sha256="0" * 64)
    write_json(root / "logs" / "t172" / "run.json",
               dict(complete=True, dt=t172.DT, split_step=454 * 87, config=ref_config(sc), matched_start=ms,
                    series_sha256="f" * 64))
    write_json(root / "findings" / "t168_start_fields.json",
               dict(device="cpu", flags=dict(all_predictions_pass=True),
                    settings={f"seed{s}|m256": {"sha256": {"ion_weights": f"{s}a" * 32}} for s in (1, 2)}))
    st = np.arange(0, 1000 * 87 + 1, 87)
    t = st * sc.DT
    sd = root / "logs" / "t145_series"
    sd.mkdir(parents=True, exist_ok=True)
    pairs, keys, means, devs, hashes, mags, t190 = {}, {}, {}, {}, {}, {}, {}
    for s in (1, 2):
        name = f"t169_s{s}_m256"
        g = dict(t=t, W=w_of(t), w2i=np.full(len(t), .01), w2e=np.full(len(t), .02), **moments(b_scale, len(t)))
        p = sd / (sc.base.safe_name(key(s)) + ".npz")
        np.savez(p, kys=np.tile([1.0, 2.0, 1.0], (len(t), 1)), ky=np.array([0.0, 1.0, 2.0]), **g)
        hashes[name], keys[name] = sha(p), key(s)
        dev = t172.development(st, t, g["W"])
        pairs[f"seed{s}"] = dict(keys={"256": key(s)},
                                 matched_start={"256": dict(passed=True, seed=s, weights_sha256=f"{s}a" * 32)},
                                 m256=dict(peak=dev["t_peak"], flags=["synthetic"],
                                           post=sc.post_stats(g, dev["t_peak"] + 30, dev["t_peak"] + 130)))
        q = sc.quantities({k: g[k][488:768] for k in ("gi", "ge", "qi", "qe")})
        means[name] = dict(means={k: float(np.mean(v)) for k, v in q.items()})
        devs[name] = dev
        mags[name] = {"ge": {"magnetic": .1 * b_scale}, "qe": {"magnetic": .2 * b_scale}}
        t190[f"seed{s}|m512"] = dict(passed=True, flags=dict(a=True, b=True), ions_sha256=f"{s}1" * 32,
                                     weights_sha256=f"{s}2" * 32)
        test, fname = PRIOR[s]
        write_json(root / "findings" / f"{fname}.json",
                   dict(test=test, interim_ion_only=False,
                        runs=dict(E=dict(matched_start=dict(passed=True, seed=s, electron_ppc=256,
                                                            electrons_sha256=f"{s}3" * 32)))))
    write_json(root / "findings" / "t169_matched_score.json", dict(pairs=pairs))
    write_json(root / "findings" / "t174_repeat.json",
               dict(span=dict(steps=[488 * 87, 767 * 87], n_samples=280), keys=keys, runs=means, development=devs))
    write_json(root / "findings" / "t176_drift_split.json", dict(keys=keys, series_sha256=hashes, means=mags))
    write_json(root / "findings" / "t190_donors.json", dict(all_passed=True, settings=t190))


def diagnostics(g, n, modes):
    d = dict(gi_my=g["gi"], qi_my=g["qi"], ge_E_my=g["ge"] - g["geb"], qe_E_my=g["qe"] - g["qeb"],
             ge_B_my=g["geb"], qe_B_my=g["qeb"])
    d = {k: v[:, None] * PATTERN for k, v in d.items()}
    d.update(particle=np.linspace(0, 1, n), anchor=g["qi"].copy(), storage=np.linspace(2, 3, n),
             work=np.full(n, .5), source=np.full(n, -.5), ni=np.ones((n, modes), complex),
             ne=np.full((n, modes), 1 - 1j))
    return d


def write_run(mod, root, seed, scale, *, series_mut=None, diag_mut=None, meta_mut=None):
    sc = mod.sc
    combo = f"seed{seed}_i512_e256"
    d = root / "logs" / "t191" / combo
    (d / "start").mkdir(parents=True, exist_ok=True)
    steps = sc.STEPS.copy()
    t = steps * sc.DT
    n = len(steps)
    z = dict(step=steps, t=t, W=w_of(t), w2i=np.full(n, .03), w2e=np.full(n, .04), phi=np.ones(n) * seed,
             kys=np.tile([1.0, 3.0, 0.0], (n, 1)), ky=np.array([0.0, 1.0, 2.0]), **moments(scale, n))
    diag = dict(step=steps, **diagnostics(z, n, importlib.import_module("t191_score").N_MODES))
    diag["storage"] = diag["storage"] + seed
    if series_mut:
        series_mut(z)
    if diag_mut:
        diag_mut(diag)
    np.savez(d / "series.npz", **z)
    np.savez(d / "diagnostics.npz", **diag)
    arch = d / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(3) * seed)
    digest = sha(arch)
    arch.replace(d / "start" / f"initial-{digest}.npz")
    cfg = dict(ref_config(sc), n_ion=512 * sc.CELLS, n_ele=256 * sc.CELLS, t_end=sc.N_END * sc.DT, rng_seed=seed)
    ms = dict(passed=True, seed=seed, ion_ppc=512, electron_ppc=256, device="cuda:0", recipe="T-167",
              ions_sha256=f"{seed}1" * 32, weights_sha256=f"{seed}2" * 32, electrons_sha256=f"{seed}3" * 32,
              arrays_sha256=digest, t169_relative=dict(phi=3e-3, db=2e-3, e=4e-3),
              cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7))
    cc = dict(identical=True, captured=f"S2|d0.2|m128|fixed{seed}", compared=f"S2|d0.2|m256|fixed{seed}")
    if seed == 1:
        cc.update(captured="S2|d0.2|f32", compared="S2|d0.2|m128|fixed1")
    meta = dict(test="T-191", combo=combo, complete=True, dt=sc.DT, n_steps=sc.N_END, diag_every=87, n_samples=n,
                seed=seed, ion_ppc=512, electron_ppc=256, config=cfg,
                config_changes=dict(n_ion=cfg["n_ion"], n_ele=cfg["n_ele"], t_end=cfg["t_end"]), config_check=cc,
                matched_start=ms, devices=["cuda:0", "cuda:0"], calls=2, wall_seconds=870.0,
                series_sha256=sha(d / "series.npz"), series_keys=sorted(z),
                diagnostics_sha256=sha(d / "diagnostics.npz"), diagnostics_keys=sorted(diag),
                diagnostics_shapes={k: list(v.shape) for k, v in diag.items() if k != "step"},
                diagnostics_dtypes={k: str(v.dtype) for k, v in diag.items() if k != "step"})
    if meta_mut:
        meta_mut(meta)
    write_json(d / "run.json", meta)
    write_json(d / "state.json", dict(complete=True, matched_start=meta["matched_start"]))
    return d


def build(mod, root, s1=1.2, s2=1.05, *, with_s2=True, **kw):
    build_refs(mod, root, b_scale=kw.pop("b_scale", 1.0))
    write_run(mod, root, 1, s1, **kw)
    if with_s2:
        write_run(mod, root, 2, s2)


def outputs(root):
    f = root / "findings"
    return [(f / n).exists() for n in ("t191_score.json", "t191_seed1.json")]


def test_happy_path_per_seed_forecasts_components_and_diagnostics(mod, tmp_path):
    assert mod.N_MODES == 1636
    build(mod, tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert outputs(tmp_path) == [True, False]
    out = json.loads((tmp_path / "findings" / "t191_score.json").read_text())
    assert out["test"] == "T-191" and out["seed1_only"] is False and set(out["seeds"]) == {"seed1", "seed2"}
    s1, s2 = out["seeds"]["seed1"], out["seeds"]["seed2"]
    f1, f2 = s1["primary"]["forecasts"], s2["primary"]["forecasts"]
    assert f1["D_ratio_gt_1"]["ratio"] == pytest.approx(1.2) and f1["D_ratio_gt_1"]["verdict"] == "HIT"
    assert f1["qe_ratio_gt_110"]["verdict"] == "HIT"
    assert f2["D_ratio_gt_1"]["verdict"] == "HIT" and f2["qe_ratio_gt_110"]["verdict"] == "MISS"
    c = s1["primary"]["comparison"]
    assert c["qe"]["magnetic"]["N_over_B"] == pytest.approx(1.2) and c["qe"]["magnetic"]["B"] == pytest.approx(.2)
    assert c["qe_minus_ge"]["electric"]["N_minus_B"] == pytest.approx(.2 * .4)
    assert c["D"]["total"]["N"] == pytest.approx(1.2 * 1.5 / .4) and c["qi"]["total"]["N_over_B"] == pytest.approx(1.2)
    sec = s1["secondary"]
    assert sec["comparison"]["ge"]["total"]["N_over_B"] == pytest.approx(1.2)
    assert sec["B_t169_check"]["post_consistent"] and sec["B_t169_check"]["peak_consistent"]
    d = s1["primary"]["new_run_diagnostics"]
    assert d["particle"]["first"] == pytest.approx(488 / 1000) and d["particle"]["last"] == pytest.approx(767 / 1000)
    assert d["anchor"]["mean"] == pytest.approx(.8 * 1.2) and d["storage"]["mean"] == pytest.approx(3 + 627.5 / 1000)
    assert d["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * 1.2 * 1.5) and len(d["bands_mean"]["gi_my"]) == 49
    assert "work" not in d and "source" not in d
    assert s1["new_run_record_ends"]["storage"] == {"step0": 3.0, "end": 4.0}
    assert s1["wall_cost"]["wall_seconds"] == 870.0 and s1["wall_cost"]["wall_seconds_per_1000_steps"] == pytest.approx(10.0)
    assert all(v <= 1 for v in s1["run"]["band_checks"].values()) and len(s1["run"]["band_checks"]) == 7
    assert s1["run"]["config_differs_from_t172_in"] == ["n_ele", "n_ion", "t_end"]
    assert s2["run"]["config_differs_from_t172_in"] == ["n_ele", "n_ion", "rng_seed", "t_end"]
    assert s1["control"]["key"] == "S2|d0.2|m256|fixed1"


def test_seed1_control_identity(mod, tmp_path):
    build(mod, tmp_path, with_s2=False, meta_mut=_set(("config_check", "captured"), "wrong"))
    with pytest.raises(mod.Invalid, match="config_check keys"):
        mod.analyse(tmp_path, seed1_only=True)


def test_seed1_only_interim(mod, tmp_path):
    build(mod, tmp_path, with_s2=False)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t191_seed1.json").read_text())
    assert out["seed1_only"] is True and list(out["seeds"]) == ["seed1"]


def test_forecasts_strict_and_nonpositive_control(mod):
    def fixed(qb, qn, db=1.0, dn=1.0):
        return {"D": {"total": {"B": db, "N": dn}}, "qe": {"total": {"B": qb, "N": qn}}}
    v = mod.forecasts(fixed(1.0, 1.10))
    assert v["D_ratio_gt_1"]["verdict"] == "MISS" and v["qe_ratio_gt_110"]["verdict"] == "MISS"   # equal not >
    v = mod.forecasts(fixed(0.0, 1.0, db=-1.0, dn=2.0))
    assert v["D_ratio_gt_1"]["verdict"] == v["qe_ratio_gt_110"]["verdict"] == "INCONCLUSIVE"


def _bump(k, delta):
    def f(d):
        d[k] = d[k].copy()
        d[k][500, 3] += delta
    return f


def _set(path, value):
    def f(meta):
        obj = meta
        for p in path[:-1]:
            obj = obj[p]
        obj[path[-1]] = value
    return f


@pytest.mark.parametrize("kw", [
    dict(diag_mut=_bump("ge_B_my", 1e-3)),
    dict(diag_mut=_bump("qi_my", 1e-3)),
    dict(diag_mut=lambda d: d.__setitem__("anchor", d["anchor"] + 1e-4)),
    dict(diag_mut=lambda d: d.__setitem__("ni", d["ni"][:, :-1])),
    dict(diag_mut=lambda d: d.__setitem__("ne", d["ne"].real.copy())),
    dict(diag_mut=lambda d: d.__setitem__("step", d["step"] + 1)),
    dict(diag_mut=lambda d: d.__setitem__("particle", np.r_[np.nan, d["particle"][1:]])),
    dict(diag_mut=lambda d: d.pop("source")),
    dict(meta_mut=_set(("matched_start", "electrons_sha256"), "9" * 64)),
    dict(meta_mut=_set(("matched_start", "ions_sha256"), "9" * 64)),
    dict(meta_mut=_set(("matched_start", "t169_relative", "e"), .02)),
    dict(meta_mut=_set(("matched_start", "cpu_relative", "phi"), 2e-5)),
    dict(meta_mut=_set(("config", "d"), .3)),
    dict(meta_mut=_set(("config", "rng_seed"), 2)),
    dict(meta_mut=_set(("wall_seconds",), 0.0)),
    dict(meta_mut=_set(("devices",), ["cpu", "cuda:0"])),
    dict(meta_mut=_set(("diagnostics_shapes", "ni"), [1001, 1])),
], ids=["band_ge", "band_qi", "anchor", "ni_shape", "ne_real", "diag_steps", "nonfinite", "missing_key",
        "electrons", "ions", "t169_field", "cpu_field", "config", "seed", "wall", "device", "recorded_shape"])
def test_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_band_check_tolerance_is_relative_to_absolute_bands(mod, tmp_path):
    build(mod, tmp_path, diag_mut=_bump("ge_B_my", 1e-7))       # below 1e-12 + 1e-5 x sum |bands| (>= 3e-6)
    assert mod.main(["--root", str(tmp_path)]) == 0


@pytest.mark.parametrize("which", ["diagnostics", "series", "control_archive", "t174", "t176_magnetic", "prior"])
def test_altered_inputs_refused(mod, tmp_path, which):
    build(mod, tmp_path)
    f = tmp_path / "findings"
    if which in ("diagnostics", "series"):
        p = tmp_path / "logs" / "t191" / "seed2_i512_e256" / f"{which}.npz"
        p.write_bytes(p.read_bytes() + b"\0")
    elif which == "control_archive":
        p = f / "t176_drift_split.json"
        obj = json.loads(p.read_text())
        obj["series_sha256"]["t169_s1_m256"] = "0" * 64
        p.write_text(json.dumps(obj))
    elif which == "t174":
        p = f / "t174_repeat.json"
        obj = json.loads(p.read_text())
        obj["runs"]["t169_s2_m256"]["means"]["qe"] *= 1.001
        p.write_text(json.dumps(obj))
    elif which == "t176_magnetic":
        p = f / "t176_drift_split.json"
        obj = json.loads(p.read_text())
        obj["means"]["t169_s1_m256"]["qe"]["magnetic"] = .21
        p.write_text(json.dumps(obj))
    else:
        p = f / "t182_species_score.json"
        obj = json.loads(p.read_text())
        obj["interim_ion_only"] = True
        p.write_text(json.dumps(obj))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]


def test_t169_post_mismatch_flagged_not_refused(mod, tmp_path):
    build(mod, tmp_path)
    p = tmp_path / "findings" / "t169_matched_score.json"
    obj = json.loads(p.read_text())
    obj["pairs"]["seed1"]["m256"]["post"]["qe"] *= 1.01
    p.write_text(json.dumps(obj))
    assert mod.main(["--root", str(tmp_path)]) == 0
    chk = json.loads((tmp_path / "findings" / "t191_score.json").read_text())["seeds"]["seed1"]["secondary"]
    assert chk["B_t169_check"]["post_consistent"] is False and chk["comparison"] is not None
