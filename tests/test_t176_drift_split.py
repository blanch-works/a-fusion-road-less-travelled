"""T-176 electric/magnetic split scorer: synthetic records only (no real outputs, temporary OPENTRAP_HOME)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

KEYS = {(1, 128): "S2|d0.2|m128|fixed1", (1, 256): "S2|d0.2|m256|fixed1",
        (2, 128): "S2|d0.2|m128|fixed2", (2, 256): "S2|d0.2|m256|fixed2"}
WEIGHTS = "26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6"


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t176_drift_split")


def w_default(t):
    return np.where(t <= 100, np.exp(t / 10), np.exp(10 - (t - 100) / 50))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fields(seed):
    r = np.random.default_rng(seed)
    c = lambda: r.normal(size=(96, 49)) + 1j * r.normal(size=(96, 49))  # noqa: E731
    return dict(phi_hat=c(), db_hat=c(), ex=r.normal(size=(96, 96)), ey=r.normal(size=(96, 96)))


def build(mod, root, monkeypatch, *, s256=(1.3, 1.3), mag256=((.2, .1), (.2, .1)), mutate=None):
    """Constant fluxes qe = s, ge = s/2; magnetic parts (qeb, geb) = (.1, .05) at 128 and mag256 at 256.
    T-172 has s = 1.05, geb = .05 and qeb = .1 + 1e-3 (step % 87)/86 in its dense window."""
    t172, t174 = mod.t172, mod.t174
    steps = t172.expected_steps(t174.SPLIT)
    t = steps * t172.DT
    one = np.ones(len(steps))
    s = 1.05
    z = dict(step=steps, t=t, W=w_default(t), gi=one * s, ge=one * s / 2, qi=one * .8 * s, qe=one * s,
             w2i=one * .01, w2e=one * .02, geb=one * .05, qeb=.1 + 1e-3 * (steps % 87) / 86, phi=one)
    d = root / "logs" / "t172"
    (d / "matched_start").mkdir(parents=True, exist_ok=True)
    np.savez(d / "series.npz", **z)
    np.savez(d / "matched_start" / "seed1_m128.npz", **fields(7))
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=2e-8, e=3e-8), weights_sha256=WEIGHTS,
              arrays_sha256=sha(d / "matched_start" / "seed1_m128.npz"))
    (d / "run.json").write_text(json.dumps(dict(complete=True, dt=t172.DT, split_step=t174.SPLIT,
                                                config=dict(t172.CONFIG), matched_start=ms,
                                                series_sha256=sha(d / "series.npz"))))
    (root / "findings").mkdir(exist_ok=True)
    (root / "findings" / "t172_phase_score.json").write_text(json.dumps(t172.analyse(root)))
    sd = root / "logs" / "t145_series"
    sd.mkdir(parents=True, exist_ok=True)
    st = np.arange(0, 780 * 87 + 1, 87)
    tt = np.append(st * t172.DT, (780 * 87 + 40) * t172.DT)
    o = np.ones(len(tt))
    for (seed, ppc), key in KEYS.items():
        sc = 1.0 if ppc == 128 else s256[seed - 1]
        qb, gb = (.1, .05) if ppc == 128 else mag256[seed - 1]
        zz = dict(t=tt.copy(), W=w_default(tt), gi=o * sc, ge=o * sc / 2, qi=o * .8 * sc, qe=o * sc,
                  geb=o * gb, qeb=o * qb)
        if mutate:
            mutate(seed, ppc, zz)
        np.savez(sd / (key.replace("|", "_") + ".npz"), **zz)
    init = root / "logs" / "t169_initial"
    init.mkdir(parents=True, exist_ok=True)
    np.savez(init / "seed1_m128.npz", **fields(7))
    info = dict(recipe="T-167", seed=1, ppc=128, passed=True, arrays_sha256=sha(init / "seed1_m128.npz"),
                weights_sha256=WEIGHTS)
    pairs = {f"seed{s}": {"keys": {"128": KEYS[(s, 128)], "256": KEYS[(s, 256)]},
                          "matched_start": {"128": info if s == 1 else {}, "256": {}},
                          "comparison": {"post": {"ratio_256_over_128": {"D": 1.27, "qe": 1.39, "qi": 1.28}}}}
             for s in (1, 2)}
    monkeypatch.setattr(t174.t169, "analyse", lambda r: {"pairs": pairs})
    assert t174.main(["--root", str(root)]) == 0


def run(mod, root):
    rc = mod.main(["--root", str(root)])
    dst = root / "findings" / "t176_drift_split.json"
    return rc, (json.loads(dst.read_text()) if dst.exists() else None)


def test_split_gaps_forecasts_offsets_and_atomic_write(mod, tmp_path, monkeypatch):
    build(mod, tmp_path, monkeypatch)
    rc, out = run(mod, tmp_path)
    assert rc == 0 and not (tmp_path / "findings" / "t176_drift_split.json.tmp").exists()
    m = out["means"]["t169_s1_m256"]
    assert m["qe"] == pytest.approx({"electric": 1.1, "magnetic": .2, "total": 1.3})
    assert m["qe_minus_ge"] == pytest.approx({"electric": .55, "magnetic": .1, "total": .65})
    g = out["gaps_256_minus_128"]
    assert g["seed1"]["qe"]["difference"] == pytest.approx({"electric": .2, "magnetic": .1, "total": .3})
    assert g["seed2"]["qe"]["fraction"]["electric"] == pytest.approx(2 / 3)
    assert g["seed1"]["qe_minus_ge"]["fraction"]["magnetic"] == pytest.approx(1 / 3)
    assert g["seed1"]["ge"]["difference"] == pytest.approx({"electric": .1, "magnetic": .05, "total": .15})
    assert g["seed1_with_repeat"]["qe"]["fraction"]["electric"] == pytest.approx(.6)   # T-172 offset 0
    f = out["forecasts"]
    assert f["electric_qe"]["verdict"] == "HIT" and f["magnetic_reduced"]["verdict"] == "HIT"
    assert f["magnetic_reduced"]["values"]["seed2"] == pytest.approx(1 / 3)
    off = out["t172_offsets"]
    assert off["n_offsets"] == 87 and off["window_steps"] == [488 * 87, 768 * 87 - 1]
    assert off["mean_range"]["qe"]["magnetic"] == pytest.approx([.1, .101])
    assert off["difference_vs_seed1_m256_range"]["qe"]["magnetic"] == pytest.approx([.099, .1])
    assert off["statistic_range"]["electric_qe"] == pytest.approx([.6, .604])
    assert off["statistic_range"]["magnetic_reduced"] == pytest.approx([.392, .4])
    assert out["t174_check"]["passed"] and out["t174_check"]["file_sha256"] == \
        sha(tmp_path / "findings" / "t174_repeat.json")
    assert set(out["series_sha256"]) == {"t169_s1_m128", "t169_s1_m256", "t169_s2_m128", "t169_s2_m256",
                                         "t172_s1_m128"}
    assert out["series_sha256"]["t169_s2_m256"] == sha(tmp_path / "logs" / "t145_series" / "S2_d0.2_m256_fixed2.npz")


@pytest.mark.parametrize("mag2,f1,f2", [((.3, .1), "MISS", "MISS"), ((.2, 0.), "HIT", "MISS"),
                                        ((.24, .14), "HIT", "HIT"), ((.26, .16), "MISS", "HIT")])
def test_forecasts_scored_separately(mod, tmp_path, monkeypatch, mag2, f1, f2):
    build(mod, tmp_path, monkeypatch, mag256=((.2, .1), mag2))
    rc, out = run(mod, tmp_path)
    assert rc == 0
    assert out["forecasts"]["electric_qe"]["verdict"] == f1 and out["forecasts"]["magnetic_reduced"]["verdict"] == f2


def test_zero_gap_inconclusive(mod, tmp_path, monkeypatch):
    build(mod, tmp_path, monkeypatch, s256=(1.3, 1.0), mag256=((.2, .1), (.1, .05)))
    rc, out = run(mod, tmp_path)
    assert rc == 0
    assert {v["verdict"] for v in out["forecasts"].values()} == {"INCONCLUSIVE"}
    assert out["gaps_256_minus_128"]["seed2"]["qe"]["fraction"]["electric"] is None


@pytest.mark.parametrize("case", ["no_qeb", "nan_geb", "misaligned", "saved_mean", "saved_missing", "saved_keys"])
def test_invalid_inputs_write_nothing(mod, tmp_path, monkeypatch, case):
    def mutate(seed, ppc, z):
        if (seed, ppc) != (2, 256):
            return
        if case == "no_qeb":
            del z["qeb"]
        elif case == "nan_geb":
            z["geb"][600] = np.nan
        elif case == "misaligned":
            z["geb"] = z["geb"][:-1]
    build(mod, tmp_path, monkeypatch, mutate=mutate)
    p = tmp_path / "findings" / "t174_repeat.json"
    if case == "saved_missing":
        p.unlink()
    elif case.startswith("saved"):
        saved = json.loads(p.read_text())
        if case == "saved_mean":
            saved["runs"]["t169_s2_m256"]["means"]["qe_minus_ge"] *= 1 + 1e-9
        else:
            saved["keys"]["t169_s1_m128"] = "other"
        p.write_text(json.dumps(saved))
    rc, out = run(mod, tmp_path)
    assert rc == 2 and out is None
