"""T-301 species budget with the measured profile pump: pure checks (seconds)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t301_budget as t1  # noqa: E402

t6, tb2, tb = t1.t6, t1.tb2, t1.tb


@pytest.fixture(scope="module")
def c():
    return tb.constants()


@pytest.fixture(scope="module")
def ec():
    return tb2.electron_corrections()


@pytest.fixture(scope="module")
def rws():
    return t1.rows()[0]


@pytest.fixture(scope="module")
def P():
    return t1.pump298()


def test_pump_inputs(P):
    for k, v in (("S", .0843), ("M", .1209), ("Lg", .2203)):
        q = P["cases"][k]
        assert q["p5"] == pytest.approx(v, abs=6e-5)
        assert q["p_from_species"] == pytest.approx(q["p_last_iteration"], rel=1e-6)
        assert min(q["W_rem_species"].values()) <= q["W_rem"] <= max(q["W_rem_species"].values())
    assert P["slope"] == pytest.approx(.01976, abs=1e-4)


def test_pump_scaling_and_ratio(P, rws):
    ref = t1.flat180(rws)
    for B0 in t1.FIELDS:
        r = rws[f"{B0:g}T/180kV"]
        assert t1.with_pump(r, P, ref, "flat")["p"] == r["p"]
        m = t1.with_pump(r, P, ref, "M")
        assert m["voltage_ratio_inherited"] == pytest.approx(1., abs=1e-9)
        assert m["p"] == pytest.approx(P["cases"]["M"]["p5"]*B0/5., rel=1e-9)
    assert t1.with_pump(rws["3T/180kV"], P, ref, "M")["p"] == pytest.approx(.0725, abs=1e-4)
    assert t1.with_pump(rws["3T/180kV"], P, ref, "S")["p"] == pytest.approx(.0506, abs=1e-4)
    w = t1.with_pump(rws["5T/180kV"], P, ref, "M", removal=True)
    assert w["e_pump"] == pytest.approx(P["cases"]["M"]["W_rem"], rel=1e-12)


def test_choke_reproduces_t300():
    f, pts, coef = t1.choke_fn()
    assert coef == pytest.approx(3.17, abs=.01)
    for k, v in pts.items():
        assert f(float(k)) == pytest.approx(v, rel=1e-9)


def test_desk_column_30_flat(c, ec, rws):
    s = t1.stressed(c, rws["3T/180kV"], ec, 30., rws["3T/180kV"]["p"], 118., 19.)
    ln = s["lines"]
    assert ln["electron_escape"] == pytest.approx(371, abs=2)
    assert ln["edge_e"] == pytest.approx(29, abs=2) and ln["edge_i"] == pytest.approx(17, abs=2)
    assert ln["hot_helium"] == pytest.approx(43, abs=2)
    assert ln["relativistic"] == pytest.approx(23, abs=3)
    assert s["total"] == pytest.approx(322, abs=5)


def test_flat_solver_is_t296(c, ec, rws):
    r = rws["3T/180kV"]
    a = t1.solve(c, r, ec, "rp0.3", "45")
    b = t6.solve(c, r, ec, "rp0.3", "45")
    assert a["a"]["margin_after40_MW"] == b["min_heating"]["margin_after40_MW"]
    assert a["b"]["T_e"] == b["no_ion_sink"]["T_e"]


def test_fast_margin_matches_solver(c, ec, rws):
    r = dict(rws["5T/180kV"])
    f = t1.fast_margins(c, r, ec, "rp0.3", "45")
    s = t1.solve(c, r, ec, "rp0.3", "45")
    assert f["a"] == pytest.approx(s["a"]["margin_after40_MW"], abs=1.)
    assert f["electrons_only"] == pytest.approx(s["electrons_only"]["margin_after40_MW"], abs=1.)
