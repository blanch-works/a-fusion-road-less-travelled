import importlib
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def pair(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t184_paired_ions")


def example(pair):
    a = np.arange(12).reshape(6, 2).astype(float)
    a[4] = [.25, -.25]
    states = pair.arms(a, np.array([.125, .125]))
    series = {k:{q:np.ones(pair.STEPS+1) for q in pair.KEYS} for k in pair.ARMS}
    series["plus"]["E"][1:] += .02
    series["minus"]["E"][1:] -= .02
    return states, series


def test_twins_and_score(pair):
    states, series = example(pair)
    a, b = np.hsplit(states["twins"], 2)
    np.testing.assert_array_equal((a+b)/2, states["base"])
    np.testing.assert_array_equal(a, states["plus"])
    np.testing.assert_array_equal(b, states["minus"])
    series["plus"]["qe"] += .5
    result = pair.score(states, series, 1e-5)
    assert set(result["verdicts"].values()) == {"HIT"}
    assert result["even_qe_mean_change"] == .25
    assert result["mean_square_ratio"] == 1.25


@pytest.mark.parametrize("failure", ["cancellation","pooled","separation"])
def test_independent_misses(pair, failure):
    states, series = example(pair)
    if failure == "cancellation":
        series["twins"]["qi"] *= 1.001
    if failure == "pooled":
        states["twins"][4] *= .5
    if failure == "separation":
        series["minus"]["E"][0] = 2
    result = pair.score(states, series, 1e-5)
    assert [k for k,v in result["verdicts"].items() if v=="MISS"] == [failure]


def test_rejections(pair):
    states, series = example(pair)
    with pytest.raises(ValueError):
        pair.arms(states["base"], np.ones(2))
    series["plus"]["db"][-1] = np.nan
    with pytest.raises(ValueError):
        pair.score(states, series, 1e-5)
