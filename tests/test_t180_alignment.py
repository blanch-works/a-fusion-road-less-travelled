"""T-180. Electron-translation alignment maps checked against explicit np.roll."""
import importlib
from pathlib import Path

import numpy as np
import pytest

SRC = ("gi", "qi", "ge_E", "ge_B", "qe_E", "qe_B")
ELE = {"ge_E", "ge_B", "qe_E", "qe_B"}


@pytest.fixture
def lab(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t180_alignment")


def _inputs(shape, seed):
    rng = np.random.default_rng(seed)
    zm = lambda: (lambda a: a - a.mean())(rng.standard_normal(shape))
    sources = {k: rng.standard_normal(shape) for k in SRC}
    return sources, {"ey": zm(), "db": zm()}, {"ey": zm(), "db": zm()}


def _direct(sources, ion, ele, dy, dx):
    sh = lambda a: np.roll(a, (dy, dx), axis=(0, 1))
    f = {k: ion[k] + sh(ele[k]) for k in ("ey", "db")}
    out = {k: np.sum((sh(sources[k]) if k in ELE else sources[k])
                     * f["db" if k.endswith("_B") else "ey"]) for k in SRC}
    out["ge"] = out["ge_E"] + out["ge_B"]
    out["qe"] = out["qe_E"] + out["qe_B"]
    out["qe_minus_ge"] = out["qe"] - out["ge"]
    out["ey_power"] = np.mean(f["ey"]**2)
    return out


@pytest.mark.parametrize("shape", [(6, 9), (7, 10)])
def test_maps_match_roll_every_shift(lab, shape):
    sources, ion, ele = _inputs(shape, sum(shape))
    copies = [{k: v.copy() for k, v in d.items()} for d in (sources, ion, ele)]
    res = lab.maps(sources, ion, ele)
    for d, c in zip((sources, ion, ele), copies):
        assert d.keys() == c.keys() and all(np.array_equal(d[k], c[k]) for k in d)
    keys = SRC + ("ge", "qe", "qe_minus_ge", "ey_power")
    assert set(keys) <= set(res)
    want = {k: np.empty(shape) for k in keys}
    for dy in range(shape[0]):
        for dx in range(shape[1]):
            for k, v in _direct(sources, ion, ele, dy, dx).items():
                want[k][dy, dx] = v
    for k in keys:
        assert res[k].shape == shape, k
        np.testing.assert_allclose(res[k], want[k], rtol=0,
                                   atol=1e-10 * np.abs(want[k]).max(), err_msg=k)
    # Offset means: same-species products survive, cross terms vanish.
    s = lambda a, b: np.sum(a * b)
    assert np.isclose(res["gi"].mean(), s(sources["gi"], ion["ey"]))
    assert np.isclose(res["qi"].mean(), s(sources["qi"], ion["ey"]))
    for k in ELE:
        f = "db" if k.endswith("_B") else "ey"
        assert np.isclose(res[k].mean(), s(sources[k], ele[f])), k
    assert np.isclose(res["ey_power"].mean(),
                      np.mean(ion["ey"]**2) + np.mean(ele["ey"]**2))


def _data(origin_ge=100., rest_ge=0., origin_qe=100., rest_qe=900., low=1):
    d = {k: np.zeros((10, 10)) for k in SRC + ("qe_minus_ge",)}
    for k, o, r in (("ge", origin_ge, rest_ge), ("qe", origin_qe, rest_qe)):
        d[k] = np.zeros((10, 10))
        d[k][0, 0], d[k][5, 5] = o, r
    p = np.full((10, 10), 2.)
    p[0, 0] = 1.
    p.flat[1:low] = 1.  # low-1 further offsets as low as the origin
    d["ey_power"] = p
    d["qe_minus_ge"] = d["qe"] - d["ge"]
    return d


@pytest.mark.parametrize("kw, want", [
    ({}, {"low_power": "HIT", "mean_ge": "MISS", "mean_qe": "MISS"}),  # exact boundaries
    ({"low": 2, "rest_ge": -1., "rest_qe": 901.}, {"low_power": "MISS", "mean_ge": "HIT", "mean_qe": "HIT"}),
    ({"rest_ge": -200., "rest_qe": -100.}, {"mean_ge": "MISS", "mean_qe": "MISS"}),  # mean_qe = 0
    ({"rest_ge": -201., "rest_qe": -1200.}, {"mean_ge": "MISS", "mean_qe": "HIT"}),  # signs ignored
    ({"origin_ge": 0., "origin_qe": 0.}, {"mean_ge": "INCONCLUSIVE", "mean_qe": "INCONCLUSIVE"}),
])
def test_assess_boundaries(lab, kw, want):
    v = lab.assess(_data(**kw))["verdicts"]
    assert set(v) >= {"low_power", "mean_ge", "mean_qe"}
    assert {k: v[k] for k in want} == want
