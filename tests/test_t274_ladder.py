"""T-274 analysis on synthetic ladders and T-271 anchors. No production writes, no GPU."""
from pathlib import Path
import json
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def ladder(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t274_ladder
    return t274_ladder


def counts_for(tau, n0=2_000_000):
    return [n0]+[round(n0*math.exp(-t/tau)) for t in (8, 16, 24, 32)]


def test_standard_error_anchors(ladder):
    rows = json.loads((ROOT/"findings/t271_gpu.json").read_bytes())["rows"]
    for s, se, rel in (("D", 1.075, .003258), ("T", .910, .003090)):
        pooled = np.sum([rows[f"design_{s}_512_{b}"]["counts"] for b in range(32)], axis=0)
        row = ladder.gpu_level(pooled)
        assert row["relative_se"] == pytest.approx(rel, abs=5e-7)
        assert row["se"] == pytest.approx(se, abs=5e-4)
        assert row["se"] == pytest.approx(row["lifetime"]*row["relative_se"])


def test_levels(ladder):
    row = ladder.gpu_level(counts_for(300.))
    assert row["lifetime"] == pytest.approx(300., rel=2e-3)
    assert row["late_ratio"] == pytest.approx(1., rel=1e-2)
    assert row["rate"] == pytest.approx(1/row["lifetime"])
    assert row["rate_se"]/row["rate"] == pytest.approx(row["relative_se"])
    assert ladder.cpu_level(np.exp(-np.array([8, 16, 24, 32])/250.))["lifetime"] == pytest.approx(250.)


def test_weighted_fit(ladder):
    h = 1/np.array(ladder.RATES, float)
    rng = np.random.default_rng(1)
    sig = np.full(h.size, .5)
    y = 300+80*np.sqrt(h)+rng.normal(0, .5, h.size)
    a = ladder.wls(h, y, sig, (0, .5))
    b = ladder.wls(h, 7*y, 7*sig, (0, .5))
    assert b["chi2"] == pytest.approx(a["chi2"]) and b["intercept"] == pytest.approx(7*a["intercept"])
    assert b["se"] == pytest.approx(7*a["se"])
    exact = ladder.wls(h, 300+80*np.sqrt(h), sig, (0, .5))
    assert exact["intercept"] == pytest.approx(300.) and exact["chi2"] < 1e-12
    x, w = np.sqrt(h), 1/sig**2
    S, Sx, Sxx = w.sum(), (w*x).sum(), (w*x*x).sum()
    assert exact["se"] == pytest.approx(math.sqrt(Sxx/(S*Sxx-Sx**2)))
    quad = ladder.wls(h, 300+80*np.sqrt(h)-200*h, sig, (0, .5, 1))
    assert quad["coefficients"] == pytest.approx([300, 80, -200])
    free = ladder.free_power(h, 300+80*h**.7, sig)
    assert free["power"] == pytest.approx(.7, rel=1e-5) and free["intercept"] == pytest.approx(300.)


def test_jackknife_matches_binomial_error(ladder):
    rng = np.random.default_rng(7)
    rates = ladder.RATES
    batches = []
    for r in rates:
        tau = 320+600*math.sqrt(1/r)
        p = np.exp(-np.array([8, 16, 24, 32])/tau)
        n0 = np.full(64, 60000)
        alive = [n0]
        for k in range(4):  # nested binomial thinning keeps each path history consistent
            alive.append(rng.binomial(alive[-1], p[k]/(p[k-1] if k else 1.)))
        batches.append(np.column_stack(alive))
    rows, fits = ladder.gpu_fits(rates, [b.sum(0) for b in batches])
    jk = ladder.jackknife(rates, batches)
    assert .6 < jk["sqrt_h"]/fits["sqrt_h"]["se"] < 1.6
    assert fits["sqrt_h_on_rate"]["intercept"] == pytest.approx(fits["sqrt_h"]["intercept"], rel=.02)


def test_cpu_extrapolation(ladder):
    h = np.array([1, .5, .25, .125])
    r = ladder.cpu_extrapolation(250+40*h)
    assert r["headline"] == pytest.approx(250.) and r["previous_pair"] == pytest.approx(250.)
    assert r["observed_order"] == pytest.approx(1.) and r["richardson_check"] == pytest.approx(250.)
    r = ladder.cpu_extrapolation(250+40*h**2)
    assert r["observed_order"] == pytest.approx(2.) and r["richardson_check"] == pytest.approx(250.)
    for bad in ([300., 290., 295.], [300., 299., 290.], [300., 290., 289.9]):
        r = ladder.cpu_extrapolation(bad)
        assert r["richardson_check"] is None and not r["richardson_valid"]


def test_analyse(ladder):
    rates = ladder.RATES
    gpu = {"D": [(r, np.array([counts_for(320+600*math.sqrt(1/r), 125_000)]*32)) for r in rates]}
    cpu = {"D": [(m, np.exp(-np.array([8, 16, 24, 32])/(310+30*k)).tolist())
                 for m, k in zip(ladder.LADDER, (1, .5, .25))]}
    out = ladder.analyse(gpu, cpu, {"D": 400.})["D"]
    assert out["gpu_headline"]["fit"] == "sqrt_h"
    assert out["gpu_headline"]["value"] == pytest.approx(320., rel=3e-3)
    assert out["cpu_headline"] == pytest.approx(310.)
    assert out["over_cohen"]["cpu_headline"] == pytest.approx(310/400)
    assert out["gpu_headline"]["se_jackknife"] == pytest.approx(0., abs=1e-6)
    assert out["monotone_in_resolution"] == dict(gpu=True, cpu=True)
