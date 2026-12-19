"""T-166. Three-start precision on synthetic data only (no live series)."""
import copy
import importlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = str(Path(__file__).resolve().parents[1] / "scripts")


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(SCRIPTS)
    return importlib.import_module("t166_seed_precision")


SCALE = {1: 1.0, 2: 1.4, 3: 1.2}


def build_root(mod, root, nan_seed3=False):
    """Three synthetic 256 draws laid out as t164_seed_score expects, with the T-164 record it re-checks."""
    auth = mod.authority
    f, series = root / "findings", root / "logs" / "t145_series"
    f.mkdir(parents=True)
    series.mkdir(parents=True)
    t = np.arange(201.0)
    rng = np.random.default_rng(166)
    rows = {}
    for seed in (1, 2, 3):
        key = auth.KEY if seed == 1 else auth.KEY + f"|seed{seed}"
        rows[key] = dict(d=.2, tau=1., beta=.3, sigma=.645, ppc=256, nx=96, box_L=3.19, dt_lh=.2,
                         k_cut_rho_e=1.04, kref_key="same", complete=True, flags=[], t_peak=10 * seed,
                         sat_window=[10 * seed + 29, 190], switches={} if seed == 1 else {"rng_seed": seed})
        s = SCALE[seed]
        ge = .2 * s * (1 + .01 * rng.standard_normal(len(t)))
        gi = .2 * s * (1 + .01 * rng.standard_normal(len(t)))
        qe = 1.5 * ge + .3 * s * (1 + .01 * rng.standard_normal(len(t)))
        qi = 1. + .01 * rng.standard_normal(len(t))
        if nan_seed3 and seed == 3:
            qe[100] = np.nan
        np.savez(series / (auth.base.safe_name(key) + ".npz"), t=t, gi=gi, ge=ge, qi=qi, qe=qe,
                 w2i=np.ones_like(t), w2e=np.ones_like(t), ky=[0, 1], kys=np.ones((len(t), 2)),
                 kb=[0, 65], ks=np.ones((len(t), 1)))
    (f / "t145_lhd_box.json").write_text(json.dumps(dict(rows=rows)))
    (f / "t157_saved_flux.json").write_text(json.dumps(dict(common_window=[40, 170])))
    ref = auth.measure(root, rows[auth.KEY], auth.KEY, [40, 170])["post"]
    (f / "t161_transport_audit.json").write_text(json.dumps(
        dict(runs={auth.KEY: dict(matched={k: ref[k] for k in ("D", "qe", "qi")})})))
    first = auth.score(root)
    (f / "t164_seed_score.json").write_text(json.dumps(dict(seed1=first["seed1"], seed2=first["seed2"])))
    return root


def test_remainder_and_block_sensitivity(mod):
    x = np.r_[np.zeros(96), np.full(5, 10.0)]
    p = mod.block_estimate(x, 8)
    assert (p["samples_used"], p["omitted"], p["mean"]) == (96, 5, 0.0)
    d = mod.per_draw(dict(gi=x + .2, ge=x + .2, qi=x, qe=x))["qe"]
    assert d["omitted"] == 5 and d["n_samples"] == 101
    assert d["untrimmed_mean"] == pytest.approx(50 / 101)
    assert d["untrimmed_delta"] == pytest.approx(50 / 101) and d["untrimmed_rel_delta"] is None
    assert set(d["se_by_blocks"]) == {"4", "8", "16"}
    assert mod.block_estimate(x, 4)["omitted"] == 1 and mod.block_estimate(x, 16)["omitted"] == 5


def test_block_se_matches_t157(mod):
    x = np.random.default_rng(1).standard_normal(203)
    m, e = mod.base.block_mean(x)
    p = mod.block_estimate(x, 8)
    assert p["mean"] == pytest.approx(m, rel=1e-14) and p["se"] == pytest.approx(e, rel=1e-14)


def test_midpoint_floor_and_minimum(mod):
    a, b = 1.0, 1.3
    s = mod.across([a, b, (a + b) / 2], a)
    from scipy.stats import t
    assert t.cdf(mod.T95_DF2, df=2) == pytest.approx(.975, abs=1e-14)
    floor = mod.T95_DF2 * abs(a - b) / (2 * math.sqrt(3))
    assert s["sample_sd"] == pytest.approx(abs(a - b) / 2)
    assert s["halfwidth_95"] == pytest.approx(floor) and s["min_halfwidth_first_two"] == pytest.approx(floor)
    assert s["min_halfwidth_over_seed1"] == pytest.approx(floor / a)
    for c in np.linspace(-1, 3, 41):
        assert mod.across([a, b, c], a)["halfwidth_95"] >= floor * (1 - 1e-12)
    # sample-variance identity from the T-166 design
    for c in (0.2, 1.15, 2.7):
        v = (a - b) ** 2 / 4 + (c - (a + b) / 2) ** 2 / 3
        assert mod.across([a, b, c], a)["sample_sd"] ** 2 == pytest.approx(v)


def test_leave_one_out_and_interval(mod):
    s = mod.across([1.0, 2.0, 6.0], -2.0)
    assert s["leave_one_out_means"] == {"without_seed1": 4.0, "without_seed2": 3.5, "without_seed3": 1.5}
    assert s["mean"] == pytest.approx(3.0) and s["range"] == 5.0 and s["range_over_seed1"] == 2.5
    lo, hi = s["interval_95"]
    assert hi - s["mean"] == pytest.approx(s["halfwidth_95"]) and s["mean"] - lo == pytest.approx(s["halfwidth_95"])
    assert s["se"] == pytest.approx(s["sample_sd"] / math.sqrt(3))


def test_paired_covariance(mod):
    rng = np.random.default_rng(7)
    common = rng.standard_normal(160)
    ge = .2 + .05 * common
    qe = .5 + .05 * common + 1e-4 * rng.standard_normal(160)
    d = mod.per_draw(dict(gi=ge.copy(), ge=ge, qi=qe.copy(), qe=qe))
    paired = d["qe_minus_ge"]["se"]
    naive = math.hypot(d["qe"]["se"], mod.block_estimate(ge, 8)["se"])
    assert paired < naive / 50
    assert d["qe_minus_ge"]["value"] == pytest.approx(d["qe"]["value"] - mod.block_estimate(ge, 8)["mean"])
    assert paired == pytest.approx(mod.block_estimate(qe - ge, 8)["se"])


@pytest.mark.parametrize("bad", ["missing_file", "missing_key", "shape", "length", "nonfinite", "chronology",
                                 "short", "t_nan"])
def test_input_failures(mod, tmp_path, bad):
    t = np.arange(100.0)
    arr = {k: np.ones_like(t) for k in ("gi", "ge", "qi", "qe")}
    arr["t"] = t
    window = [10, 80]
    if bad == "missing_key":
        del arr["qi"]
    elif bad == "shape":
        arr["qe"] = np.ones((100, 1))
    elif bad == "length":
        arr["ge"] = np.ones(99)
    elif bad == "nonfinite":
        arr["gi"][40] = np.inf
    elif bad == "chronology":
        arr["t"] = t.copy()
        arr["t"][50] = arr["t"][49]
    elif bad == "short":
        window = [10, 40]                 # 31 samples < 32
    elif bad == "t_nan":
        arr["t"] = t.copy()
        arr["t"][3] = np.nan
    path = tmp_path / "s.npz"
    if bad != "missing_file":
        np.savez(path, **arr)
    with pytest.raises(mod.Invalid):
        mod.load_window(path, window)


def test_nonfinite_outside_window_ignored(mod, tmp_path):
    t = np.arange(100.0)
    arr = dict(t=t, gi=np.ones_like(t), ge=np.ones_like(t), qi=np.ones_like(t), qe=np.ones_like(t))
    arr["qe"][95] = np.nan
    np.savez(tmp_path / "s.npz", **arr)
    assert len(mod.load_window(tmp_path / "s.npz", [10, 80])["qe"]) == 71


def test_across_rejects(mod):
    for v in ([1, 2], [1, 2, np.nan], [1, 2, 3, 4]):
        with pytest.raises(mod.Invalid):
            mod.across(v, 1)
    with pytest.raises(mod.Invalid):
        mod.across([1, 2, 3], np.inf)


def test_zero_reduced_moment_preserves_absolute_uncertainty(mod):
    # A reduced energy flux of zero is meaningful. Only its relative quantities are undefined.
    s = mod.across([0, -1, 1], 0)
    assert s["mean"] == 0 and s["sample_sd"] == 1
    assert s["halfwidth_95"] == pytest.approx(mod.T95_DF2 / math.sqrt(3))
    assert all(s[k] is None for k in ("halfwidth_over_seed1", "range_over_seed1", "min_halfwidth_over_seed1"))


def test_malformed_series_exits_cleanly(mod, tmp_path):
    root = tmp_path / "bad_shape"
    build_root(mod, root)
    path = root / "logs/t145_series" / (mod.base.safe_name(mod.authority.KEY + "|seed3") + ".npz")
    with np.load(path) as series:
        bad = dict(series)
    bad["qi"] = bad["qi"][:-1]
    np.savez(path, **bad)
    assert mod.main(["--root", str(root)]) == 2
    assert not (root / "findings/t166_seed_precision.json").exists()


def test_score_boundaries(mod):
    def draws(rel, red):
        return {s: {"D": {"untrimmed_rel_delta": rel}, "qe": {"untrimmed_rel_delta": rel},
                    "qe_minus_ge": {"value": red}} for s in mod.SEEDS}
    hit = {"D": {"min_halfwidth_over_seed1": .1391}, "qe": {"min_halfwidth_over_seed1": .1491}}
    out = mod.score(hit, draws(.009, 1e-3))
    assert [out[k]["verdict"] for k in ("P166-1", "P166-2", "P166-3")] == ["HIT"] * 3
    miss = {"D": {"min_halfwidth_over_seed1": .13}, "qe": {"min_halfwidth_over_seed1": .2}}
    out = mod.score(miss, draws(-.01, 0.0))
    assert [out[k]["verdict"] for k in ("P166-1", "P166-2", "P166-3")] == ["MISS"] * 3
    assert mod.score(hit, draws(None, 1.))["P166-2"]["verdict"] == "MISS"


def test_synthetic_end_to_end(mod, tmp_path):
    root = build_root(mod, tmp_path / "root")
    out = mod.analyse(root)
    for s, seed in zip(mod.SEEDS, (1, 2, 3)):
        d = out["draws"][s]
        assert d["window"] == [10 * seed + 30, 10 * seed + 130]
        assert d["quantities"]["D"]["n_samples"] == 101 and d["quantities"]["D"]["omitted"] == 5
        assert d["quantities"]["D"]["value"] == pytest.approx(SCALE[seed], rel=.01)
    a = out["across_primary"]["D"]
    assert a["min_halfwidth_over_seed1"] == pytest.approx(
        mod.T95_DF2 * abs(a["values"][0] - a["values"][1]) / (2 * math.sqrt(3)) / a["values"][0])
    assert set(out["across_untrimmed"]) == set(mod.QUANTITIES)
    assert out["within_run"]["D"]["rms_within_se"] > 0
    assert [out["predictions"][k]["verdict"] for k in ("P166-1", "P166-2", "P166-3")] == ["HIT"] * 3
    assert mod.main(["--root", str(root)]) == 0
    written = json.loads((root / "findings" / "t166_seed_precision.json").read_text(encoding="utf-8"))
    assert written["predictions"] == out["predictions"]


def test_authority_mismatch_rejected(mod, tmp_path, monkeypatch):
    root = build_root(mod, tmp_path / "root")
    real = mod.authority.score(root, third=True)
    bent = copy.deepcopy(real)
    bent["seed2"]["post"]["D_err"] *= 1 + 1e-6
    monkeypatch.setattr(mod.authority, "score", lambda r, third=False: bent)
    with pytest.raises(mod.Invalid, match="seed2: D"):
        mod.analyse(root)


def test_failure_writes_nothing(mod, tmp_path):
    root = build_root(mod, tmp_path / "root", nan_seed3=True)
    assert mod.main(["--root", str(root)]) == 2
    assert not (root / "findings" / "t166_seed_precision.json").exists()


def test_missing_seed3_writes_nothing(mod, tmp_path):
    root = build_root(mod, tmp_path / "root")
    (root / "logs" / "t145_series" / (mod.base.safe_name(mod.authority.KEY + "|seed3") + ".npz")).unlink()
    assert mod.main(["--root", str(root)]) == 2
    assert not (root / "findings" / "t166_seed_precision.json").exists()
