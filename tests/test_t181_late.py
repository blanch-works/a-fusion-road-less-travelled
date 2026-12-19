"""T-181. Late-window means and forecast verdicts on synthetic step grids (no archives, no GPU)."""
import copy
import importlib
from pathlib import Path

import numpy as np
import pytest

N = 857
DT = 87 * 0.2 / np.sqrt(3670.48)
COLS = ("gi", "ge", "qi", "qe", "geb", "qeb")
OUT = ("D", "ge", "qi", "qe", "qe_minus_ge", "qe_E", "qe_B", "reduced_E", "reduced_B")


@pytest.fixture
def lab(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t181_late")


def _arch(n=N):
    j = np.arange(n, dtype=float)
    a = {"t": j * DT}
    for k, c in enumerate(COLS):
        a[c] = (k + 1) * 0.5 + (k + 2) * 1e-3 * j + (k % 3) * 1e-6 * j**2
    return a


def _expect(a, s):
    m = {c: a[c][s].mean() for c in COLS}
    qe_E, ge_E = m["qe"] - m["qeb"], m["ge"] - m["geb"]
    return {"D": (m["gi"] + m["ge"]) / 0.4, "ge": m["ge"], "qi": m["qi"],
            "qe": m["qe"], "qe_minus_ge": m["qe"] - m["ge"],
            "qe_E": qe_E, "qe_B": m["qeb"], "reduced_E": qe_E - ge_E, "reduced_B": m["qeb"] - m["geb"]}


def test_windows_match_slices_and_preserve_input(lab):
    a = _arch(N + 40)
    a["qe"][N:] = np.nan            # beyond index 856: ignored
    a["t"][N:] += 1.0
    keep = copy.deepcopy(a)
    w = lab.windows(a)
    assert set(w) == {"primary", "late", "last32"}
    for name, s in (("primary", slice(488, 768)), ("late", slice(768, 857)), ("last32", slice(825, 857))):
        assert set(w[name]) == set(OUT)
        exp = _expect(a, s)
        for k in OUT:
            assert w[name][k] == pytest.approx(exp[k], rel=1e-12, abs=1e-12), (name, k)
        assert w[name]["qe_E"] + w[name]["qe_B"] == pytest.approx(w[name]["qe"], rel=1e-12)
        assert w[name]["reduced_E"] + w[name]["reduced_B"] == pytest.approx(w[name]["qe_minus_ge"], rel=1e-12)
    for k in keep:
        np.testing.assert_array_equal(a[k], keep[k])


def test_window_boundaries(lab):
    a = _arch()
    for c in COLS:
        a[c] = np.zeros(N)
    a["gi"][[487, 768, 857 - 33]] = 1e6            # just outside primary / late-but-not-primary / outside last32
    a["gi"][[488, 767]] = 280.0 * 0.4 / 2          # primary edges
    w = lab.windows(a)
    assert w["primary"]["D"] == pytest.approx(1.0)
    assert w["late"]["D"] == pytest.approx((1e6 + 1e6) / 0.4 / 89)
    assert w["last32"]["D"] == 0.0


def _bad(kind):
    a = _arch()
    if kind == "missing":
        del a["geb"]
    elif kind == "2d":
        a["qe"] = a["qe"].reshape(1, -1)
    elif kind == "short":
        a = {k: v[:N - 1] for k, v in a.items()}
    elif kind == "nan":
        a["gi"][856] = np.nan
    elif kind == "inf":
        a["qeb"][0] = np.inf
    elif kind == "clock":
        a["t"][856] += 2e-8
    elif kind == "clock_t0":
        a["t"][0] = -2e-8
    return a


@pytest.mark.parametrize("kind", ["missing", "2d", "short", "nan", "inf", "clock", "clock_t0"])
def test_windows_rejects(lab, kind):
    with pytest.raises(ValueError):
        lab.windows(_bad(kind))


def test_clock_tolerance(lab):
    a = _arch()
    a["t"][856] += 5e-9
    lab.windows(a)


def _f(d, q):
    return {"D": d, "qe": q}


def _call(lab, p, l):
    keep = copy.deepcopy((p, l))
    v = lab.verdicts(p, l)
    assert (p, l) == keep
    return v


def test_verdict_hits_and_misses(lab):
    p = {"I": _f(10.0, -4.0), "B": _f(20.0, 8.0), "E": _f(1.0, 1.0)}
    hit = {"I": _f(4.9, 1.9), "B": _f(10.1, 4.1), "E": _f(5.0, 2.0)}
    assert _call(lab, p, hit) == {"ion_fades": "HIT", "joint_persists": "HIT", "electron_larger": "HIT"}
    # one field fails each forecast (the large reversal of qe counts against fading)
    miss = {"I": _f(1.0, -6.0), "B": _f(30.0, 3.0), "E": _f(5.0, -7.0)}
    assert _call(lab, p, miss) == {"ion_fades": "MISS", "joint_persists": "MISS", "electron_larger": "MISS"}


def test_equality_to_threshold_misses(lab):
    p = {"I": _f(10.0, 4.0), "B": _f(20.0, 8.0), "E": _f(0.0, 0.0)}
    eq = {"I": _f(5.0, 1.0), "B": _f(10.0, 5.0), "E": _f(5.0, 2.0)}
    v = _call(lab, p, eq)
    assert v == {"ion_fades": "MISS", "joint_persists": "MISS", "electron_larger": "MISS"}
    eq2 = {"I": _f(1.0, -2.0), "B": _f(11.0, 4.0), "E": _f(5.0, 0.0)}
    assert _call(lab, p, eq2)["ion_fades"] == "MISS"
    assert _call(lab, p, eq2)["joint_persists"] == "MISS"


@pytest.mark.parametrize("bd, bq", [(0.0, 8.0), (20.0, -1.0)])
def test_nonpositive_primary_b_inconclusive(lab, bd, bq):
    p = {"I": _f(10.0, 4.0), "B": _f(bd, bq)}
    l = {"I": _f(1.0, 1.0), "B": _f(50.0, 50.0)}
    v = _call(lab, p, l)
    assert v["joint_persists"] == "INCONCLUSIVE" and v["ion_fades"] == "HIT"


@pytest.mark.parametrize("idn, iq", [(0.0, 4.0), (10.0, 0.0)])
def test_zero_primary_i_inconclusive(lab, idn, iq):
    p = {"I": _f(idn, iq), "B": _f(20.0, 8.0)}
    l = {"I": _f(0.0, 0.0), "B": _f(15.0, 6.0)}
    v = _call(lab, p, l)
    assert v["ion_fades"] == "INCONCLUSIVE" and v["joint_persists"] == "HIT"


def test_no_e_gives_none(lab):
    p = {"I": _f(10.0, 4.0), "B": _f(20.0, 8.0)}
    l = {"I": _f(1.0, 1.0), "B": _f(15.0, 6.0)}
    v = _call(lab, p, l)
    assert set(v) == {"ion_fades", "joint_persists", "electron_larger"} and v["electron_larger"] is None
