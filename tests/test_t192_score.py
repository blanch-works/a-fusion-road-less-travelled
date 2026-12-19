"""T-192 512/512 vs 512/256 electron-count scorer: synthetic records only (temporary OPENTRAP_HOME, no real outputs)."""
import importlib
import json
import shutil
from pathlib import Path

import pytest

import test_t191_score as b

H_ELECTRONS = {s: f"{s}4" * 32 for s in (1, 2)}                   # T-190 seed<s>|m512 electron fingerprints


@pytest.fixture
def mod(monkeypatch, tmp_path, request):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t192_score")
    if request.node.name != "test_happy_path":
        monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def edit_json(p, f):
    obj = json.loads(p.read_text())
    f(obj)
    p.write_text(json.dumps(obj))


def h_meta(seed, extra=None):
    def f(meta):
        n = 512 * 96 * 96
        meta.update(combo=f"seed{seed}_i512_e512", electron_ppc=512, wall_seconds=1740.0)
        meta["config"]["n_ele"] = meta["config_changes"]["n_ele"] = n
        meta["matched_start"]["electron_ppc"] = 512
        meta["matched_start"]["electrons_sha256"] = H_ELECTRONS[seed]
        if extra:
            extra(meta)
    return f


def write_high(mod, root, seed, scale, *, meta_mut=None, diag_mut=None, series_mut=None):
    scratch = root / "scratch" / f"s{seed}"
    d = b.write_run(mod, scratch, seed, scale, meta_mut=h_meta(seed, meta_mut), series_mut=series_mut,
                    diag_mut=diag_mut or (lambda z: z.__setitem__("storage", z["storage"] + .5)))
    dst = root / "logs" / "t191" / f"seed{seed}_i512_e512"
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    return dst


def build(mod, root, h1=1.5, h2=1.0, *, with_h2=True, **kw):
    """L = T-191 synthetic runs (scales 1.2, 1.05) scored by t191_score; H written beside them."""
    b.build(mod, root)
    edit_json(root / "findings" / "t190_donors.json",
              lambda o: [o["settings"][f"seed{s}|m512"].update(electrons_sha256=H_ELECTRONS[s]) for s in (1, 2)])
    assert importlib.import_module("t191_score").main(["--root", str(root)]) == 0
    write_high(mod, root, 1, h1, **kw)
    if with_h2:
        write_high(mod, root, 2, h2)


def outputs(root):
    f = root / "findings"
    return [(f / n).exists() for n in ("t192_score.json", "t192_seed1.json")]


def test_happy_path(mod, tmp_path):
    assert mod.t191.N_MODES == 1636
    build(mod, tmp_path)
    t191_before = (tmp_path / "findings" / "t191_score.json").read_bytes()
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert outputs(tmp_path) == [True, False]
    assert (tmp_path / "findings" / "t191_score.json").read_bytes() == t191_before
    out = json.loads((tmp_path / "findings" / "t192_score.json").read_text())
    assert out["test"] == "T-192" and out["seed1_only"] is False and len(out["inputs"]["t191_score_sha256"]) == 64
    s1, s2 = out["seeds"]["seed1"], out["seeds"]["seed2"]
    f1, f2 = s1["primary"]["forecasts"], s2["primary"]["forecasts"]
    assert f1["D_ratio_gt_1"]["ratio"] == pytest.approx(1.25) and f1["D_ratio_gt_1"]["verdict"] == "HIT"
    assert f1["qe_ratio_gt_110"]["verdict"] == "HIT"
    assert f2["D_ratio_gt_1"]["verdict"] == "MISS" and f2["qe_ratio_gt_110"]["verdict"] == "MISS"
    c = s1["primary"]["comparison"]
    assert c["qe"]["magnetic"]["L"] == pytest.approx(.2 * 1.2) and c["qe"]["magnetic"]["H_over_L"] == pytest.approx(1.25)
    assert c["qe_minus_ge"]["electric"]["H_minus_L"] == pytest.approx(.4 * .3)
    assert c["D"]["total"]["H"] == pytest.approx(1.5 * 1.5 / .4) and c["qi"]["total"]["H_over_L"] == pytest.approx(1.25)
    assert c["ge"]["total"]["H_minus_L"] == pytest.approx(.5 * .3)
    sec = s1["secondary"]
    assert sec["comparison"]["ge"]["total"]["H_over_L"] == pytest.approx(1.25)
    assert set(sec["development_flags"]) == {"L", "H"} and sec["windows"]["H"]["n_samples_used"] % 8 == 0
    d = s1["primary"]["diagnostics"]
    assert d["H_minus_L"]["storage"]["mean"] == pytest.approx(.5) and d["H_minus_L"]["particle"]["mean"] == 0
    assert d["H"]["anchor"]["mean"] == pytest.approx(.8 * 1.5)
    assert d["H_minus_L"]["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * .3 * 1.5)
    assert "work" not in d["H"] and "source" not in d["H"]
    assert s1["record_ends"]["H"]["storage"] == {"step0": 3.5, "end": 4.5}
    assert s1["wall_cost"]["H_over_L"] == pytest.approx(2.0)
    assert s1["config_differs_L_vs_H_in"] == ["n_ele"]
    assert s1["L_vs_saved_t191"]["development_means"] is True
    assert s1["runs"]["H"]["matched_start"]["electrons_sha256"] == H_ELECTRONS[1]
    assert s1["runs"]["L"]["matched_start"]["electrons_sha256"] == "13" * 32


def test_seed1_only(mod, tmp_path):
    build(mod, tmp_path, with_h2=False)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t192_seed1.json").read_text())
    assert out["seed1_only"] is True and list(out["seeds"]) == ["seed1"]


def test_forecasts_strict_and_nonpositive_low(mod):
    def fixed(ql, qh, dl=1.0, dh=1.0):
        return {"D": {"total": {"L": dl, "H": dh}}, "qe": {"total": {"L": ql, "H": qh}}}
    v = mod.forecasts(fixed(1.0, 1.10))
    assert v["D_ratio_gt_1"]["verdict"] == "MISS" and v["qe_ratio_gt_110"]["verdict"] == "MISS"   # equal is not >
    v = mod.forecasts(fixed(1.0, 1.1000001, dh=1.0000001))
    assert v["D_ratio_gt_1"]["verdict"] == "HIT" and v["qe_ratio_gt_110"]["verdict"] == "HIT"
    v = mod.forecasts(fixed(0.0, 1.0, dl=-1.0, dh=2.0))
    assert v["D_ratio_gt_1"]["verdict"] == v["qe_ratio_gt_110"]["verdict"] == "INCONCLUSIVE"
    assert v["D_ratio_gt_1"]["ratio"] is None


@pytest.mark.parametrize("kw", [
    dict(meta_mut=lambda m: m["config"].__setitem__("t_end", m["config"]["t_end"] * (1 + 1e-14))),
    dict(meta_mut=b._set(("matched_start", "electrons_sha256"), "13" * 32)),
    dict(meta_mut=b._set(("matched_start", "ions_sha256"), "9" * 64)),
    dict(meta_mut=b._set(("matched_start", "weights_sha256"), "9" * 64)),
    dict(meta_mut=b._set(("matched_start", "electron_ppc"), 256)),
    dict(meta_mut=b._set(("matched_start", "cpu_relative", "phi"), 2e-5)),
    dict(meta_mut=b._set(("matched_start", "device"), "cpu")),
    dict(meta_mut=b._set(("devices",), ["cpu", "cuda:0"])),
    dict(meta_mut=b._set(("config", "d"), .3)),
    dict(meta_mut=b._set(("test",), "T-192")),
    dict(meta_mut=b._set(("config_check", "captured"), "wrong")),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["config_ulp", "low_electrons", "ions", "weights", "electron_ppc", "cpu_field", "start_device", "device",
        "config", "test_label", "config_check", "band"])
def test_high_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 2
    assert outputs(tmp_path) == [False, False]


def _t191(f):
    return lambda root: edit_json(root / "findings" / "t191_score.json", f)


@pytest.mark.parametrize("change", [
    lambda root: (root / "findings" / "t191_score.json").unlink(),
    _t191(lambda o: o.update(seed1_only=True)),
    _t191(lambda o: o.update(test="T-190")),
    _t191(lambda o: o["seeds"].pop("seed2")),
    _t191(lambda o: o["seeds"]["seed1"]["run"].update(series_sha256="0" * 64)),
    _t191(lambda o: o["seeds"]["seed1"]["run"].update(diagnostics_sha256="0" * 64)),
    _t191(lambda o: o["seeds"]["seed1"]["primary"]["comparison"]["qe"]["magnetic"].update(N=.2 * 1.2 * 1.001)),
    _t191(lambda o: o["seeds"]["seed1"]["secondary"]["comparison"]["D"]["total"].update(N=1.0)),
    _t191(lambda o: o["seeds"]["seed1"]["secondary"]["development"]["N"].update(t_peak=99.0)),
    _t191(lambda o: o["seeds"]["seed1"]["run"]["matched_start"].update(electrons_sha256="0" * 64)),
    lambda root: edit_json(root / "findings" / "t190_donors.json",
                           lambda o: o["settings"]["seed1|m512"].pop("electrons_sha256")),
], ids=["missing", "interim", "test", "seed2_missing", "series", "diagnostics", "primary", "development_mean",
        "development_peak", "start", "t190_electrons"])
def test_saved_inputs_refused(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_altered_high_outputs_refused(mod, tmp_path):
    build(mod, tmp_path)
    for p in ("series.npz", "diagnostics.npz"):
        f = tmp_path / "logs" / "t191" / "seed2_i512_e512" / p
        f.write_bytes(f.read_bytes() + b"\0")
        assert mod.main(["--root", str(tmp_path)]) == 2
        assert outputs(tmp_path) == [False, False]


def test_high_identical_to_low_refused(mod, tmp_path):
    build(mod, tmp_path, h1=1.2, diag_mut=lambda z: None)
    lo, hi = (tmp_path / "logs" / "t191" / f"seed1_i512_e{e}" for e in (256, 512))
    for p in ("series.npz", "diagnostics.npz"):                    # byte copies: np.savez stamps zip times
        shutil.copyfile(lo / p, hi / p)
    edit_json(hi / "run.json", lambda m: m.update(series_sha256=b.sha(hi / "series.npz"),
                                                 diagnostics_sha256=b.sha(hi / "diagnostics.npz")))
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 2
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert outputs(tmp_path) == [False, False]
