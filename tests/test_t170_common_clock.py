"""T-170 common-clock analysis: synthetic irregular grids with known integrals, windows, scoring and failures."""
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

BASE_SW = {"em": True, "ion_grad_b": True, "grid_fp32": True}
K = 0.002


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t170_common_clock")


def grid(end=300.):
    steps = np.resize([0.7, 1.3, 0.9, 1.1], 400)
    t = np.concatenate(([0.], np.cumsum(steps)))
    return t[t <= end]


def row(ppc, seed=None, peak=10.):
    r = dict(d=.2, tau=1., beta=.3, sigma=.645, ppc=ppc, nx=96, box_L=3.19, dt_lh=.2, k_cut_rho_e=1.04,
             kref_key="same", complete=True, counts=True, markers_per_species=ppc * 96 * 96, flags=[],
             t_peak=peak, sat_window=[39., 260.], switches=dict(BASE_SW))
    if seed is not None:
        r["switches"] = {**BASE_SW, "rng_seed": seed}
        r["matched_start"] = dict(recipe="T-167", seed=seed, ppc=ppc, passed=True, device="cuda:0",
                                  cpu_relative=dict(phi=1e-8, db=1e-8, e=1e-8),
                                  paired_relative=dict(phi=.001, db=.001, e=.001) if ppc == 256 else None)
    return r


def spec(peak, D0, qe0, qi, ge, k=K):
    return dict(peak=peak, D0=D0, qe0=qe0, qi=qi, ge=ge, k=k)


def default(seeds=(1, 2), **over256):
    out = {}
    for s in seeds:
        out[(128, s)] = spec(10., 1e-3, 2., 1., .1)
        out[(256, s)] = {**spec(20., 1.3e-3, 2.6, 1.1, .15), **over256}
    return out


def build(mod, root, values, t=None, mutate=None):
    """D(t) = D0 (1 + k t), qe(t) = qe0 (1 + k t), constant qi, ge; gi = 0.4 D - ge."""
    f, s = root / "findings", root / "logs" / "t145_series"
    f.mkdir(parents=True, exist_ok=True)
    s.mkdir(parents=True, exist_ok=True)
    rows = {"S2|d0.2|m256": row(256)}
    for (ppc, seed), v in values.items():
        key = f"S2|d0.2|m{ppc}|fixed{seed}"
        rows[key] = row(ppc, seed, v["peak"])
        tt = grid() if t is None else t
        one = np.ones_like(tt)
        lin = 1 + v["k"] * tt
        arr = dict(t=tt, gi=.4 * v["D0"] * lin - v["ge"], ge=v["ge"] * one, qi=v["qi"] * one,
                   qe=v["qe0"] * lin, w2i=one, w2e=one, ky=[0, 1], kys=np.ones((len(tt), 2)), kb=[0, 65],
                   ks=one[:, None])
        if mutate:
            mutate(key, arr)
        np.savez(s / (key.replace("|", "_") + ".npz"), **arr)
    (f / "t145_lhd_box.json").write_text(json.dumps({"rows": rows}))
    (f / "t157_saved_flux.json").write_text(json.dumps({"common_window": [50., 150.]}))


def ys(t, y):
    return {"y": np.asarray(y, dtype=float)}


# --- the integrator --------------------------------------------------------------------------------------------

def test_linear_exact_with_interpolated_endpoints(mod):
    t = grid()
    for a, b in ((40.3, 140.05), (0., t[-1]), (50., 50.35)):
        assert mod.trap_mean(t, ys(t, 3 * t + 1), a, b)["y"] == pytest.approx(3 * (a + b) / 2 + 1, rel=1e-13)


def test_piecewise_linear_known_integral(mod):
    t = np.array([0., .5, 2., 2.25, 4., 7.])
    y = np.array([1., 3., -1., 0., 2., 2.])
    # interpolant on [1, 5]: y(1) = 5/3 ... exact segment areas
    y1, y5 = np.interp(1., t, y), np.interp(5., t, y)
    exact = (.5 * (y1 - 1) * 1 + 0.5 * (-1 + 0) * .25 + .5 * (0 + 2) * 1.75 + .5 * (2 + y5) * 1) / 4
    assert mod.trap_mean(t, ys(t, y), 1., 5., gap_factor=2.)["y"] == pytest.approx(exact, rel=1e-14)
    assert mod.trap_mean(t, ys(t, y), 0., 7., gap_factor=2.)["y"] == pytest.approx(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(t)) / 7, rel=1e-14)


def test_single_missing_output_rejected(mod, tmp_path):
    t = np.delete(np.arange(301.), 88)
    build(mod, tmp_path, default(), t=t)
    with pytest.raises(mod.Invalid, match="gap"):
        mod.analyse(tmp_path)


@pytest.mark.parametrize("a,b,msg", [(10., 10., "empty"), (-1., 5., "outside"), (5., 300.5, "outside")])
def test_window_rejections(mod, a, b, msg):
    t = grid()
    with pytest.raises(mod.Invalid, match=msg):
        mod.trap_mean(t, ys(t, t), a, b)


def test_gap_and_nonfinite_rejected(mod):
    t = grid()
    keep = (t < 90) | (t > 96)
    with pytest.raises(mod.Invalid, match="gap"):
        mod.trap_mean(t[keep], ys(t[keep], t[keep]), 80., 120.)
    assert mod.trap_mean(t[keep], ys(t[keep], t[keep]), 100., 120.)["y"] == pytest.approx(110.)
    y = t.copy()
    y[100] = np.nan
    with pytest.raises(mod.Invalid, match="nonfinite"):
        mod.trap_mean(t, ys(t, y), t[90], t[110])
    assert np.isfinite(mod.trap_mean(t, ys(t, y), t[10], t[50])["y"])


def test_series_rejects_reversal_and_nonfinite_time(mod):
    t = grid()
    z = dict(t=t, gi=t, ge=t, qi=t, qe=t)
    mod.series(z)
    with pytest.raises(mod.Invalid, match="reversal"):
        mod.series({**z, "t": t[::-1]})
    bad = t.copy()
    bad[5] = np.inf
    with pytest.raises(mod.Invalid, match="nonfinite"):
        mod.series({**z, "t": bad})


# --- full analysis ---------------------------------------------------------------------------------------------

def test_common_clock_hit(mod, tmp_path):
    build(mod, tmp_path, default())
    out = mod.analyse(tmp_path)
    assert out["verdict"] == "HIT" and not out["interim_seed1_only"]
    p = out["pairs"]["seed1"]
    assert p["common_window"] == [50., 140.] and p["common_duration"] == pytest.approx(90.)
    assert p["m128"]["own_window"] == [40., 140.] and p["m256"]["own_window"] == [50., 150.]
    lin = lambda tm: 1 + K * tm  # noqa: E731
    assert p["m128"]["own"]["D"] == pytest.approx(1e-3 * lin(90.), rel=1e-12)
    assert p["m256"]["common"]["qe"] == pytest.approx(2.6 * lin(95.), rel=1e-12)
    for i, mid in enumerate((65., 95., 125.)):
        assert p["m128"]["common_thirds"][i]["D"] == pytest.approx(1e-3 * lin(mid), rel=1e-12)
    c = p["comparison"]
    assert c["common"]["ratio_256_over_128"]["D"] == pytest.approx(1.3, rel=1e-12)
    assert c["own"]["ratio_256_over_128"]["D"] == pytest.approx(1.3 * lin(100.) / lin(90.), rel=1e-12)
    assert p["ratio_shift"]["own_to_common"]["D"] == pytest.approx(1.3 - 1.3 * lin(100.) / lin(90.), rel=1e-10)
    d = c["common"]["diff_256_minus_128"]
    assert d["ge"] == pytest.approx(.05) and d["qe_minus_ge"] == pytest.approx(.6 * lin(95.) - .05)
    for name in ("blocked", "own", "common"):
        assert abs(c[name]["closure_dqe_minus_dge_minus_dreduced"]) < 1e-12
    assert c["blocked"]["ratio_256_over_128"]["qi"] == pytest.approx(1.1)
    json.dumps(out, allow_nan=False)


def test_ratio_shift_miss(mod, tmp_path):
    v = default(k=.02, peak=60.)
    for s in (1, 2):
        v[(128, s)]["k"] = .02
    build(mod, tmp_path, v)
    p = mod.analyse(tmp_path)["pairs"]["seed1"]
    assert p["common_window"] == [90., 140.]
    assert p["prediction"]["ratio_shift_within_0.10"]["D"] is False
    assert p["prediction"]["verdict"] == "MISS"


def test_negative_reduced_difference_miss(mod, tmp_path):
    build(mod, tmp_path, default(ge=1.))
    out = mod.analyse(tmp_path)
    pr = out["pairs"]["seed2"]["prediction"]
    assert pr["positive"] == {"D": True, "qe": True, "qe_minus_ge": False}
    assert out["verdict"] == "MISS"


def test_no_overlap_rejected(mod, tmp_path):
    build(mod, tmp_path, default(peak=120.))
    with pytest.raises(mod.Invalid, match="overlap"):
        mod.analyse(tmp_path)


def test_gap_in_saved_series_rejected(mod, tmp_path):
    t = grid()
    build(mod, tmp_path, default(), t=t[(t < 100) | (t > 106)])
    with pytest.raises(mod.Invalid, match="gap"):
        mod.analyse(tmp_path)


def test_nonfinite_edge_sample_rejected(mod, tmp_path):
    def poison(key, arr):
        if key.endswith("m128|fixed1"):
            i = int(np.searchsorted(arr["t"], 40.2)) - 1
            assert arr["t"][i] < 40.2 < arr["t"][i + 1]
            arr["ge"] = arr["ge"].copy()
            arr["ge"][i] = np.nan
    values = default()
    values[(128, 1)]["peak"] = 10.2
    build(mod, tmp_path, values, mutate=poison)
    with pytest.raises(mod.Invalid, match="nonfinite"):
        mod.analyse(tmp_path)


def test_main_outputs(mod, tmp_path):
    build(mod, tmp_path, default(seeds=(1,)))
    f = tmp_path / "findings"
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (f / "t170_common_clock.json").exists()
    assert mod.main(["--root", str(tmp_path), "--seed1-only"]) == 0
    out = json.loads((f / "t170_seed1_clock.json").read_text())
    assert list(out["pairs"]) == ["seed1"] and out["interim_seed1_only"]
    assert not (f / "t170_common_clock.json").exists()
    build(mod, tmp_path, default())
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert json.loads((f / "t170_common_clock.json").read_text())["verdict"] == "HIT"
