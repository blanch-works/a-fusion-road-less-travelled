"""T-306 driver: stream range, unit plan and cut order, frozen-time clock, tail diagnostics."""
import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def t():
    sys.path.insert(0, str(ROOT/"scripts"))
    return importlib.import_module("t306_efield")


def test_streams_disjoint_from_t293(t):
    lo, hi = t.stream_range()
    assert (lo, hi) == (2932000, 2932999)
    used = set()
    for ci in list(range(7))+[50, 96, 97, 98, 99]:
        used |= {t.m.stream_of(ci, s, k) for s in range(10) for k in range(10)}
    used |= {t.m.STREAM0+9000+i for i in range(3)}
    A, B = t.plan_units()
    mine = {t.m.stream_of(u["case"], u["spi"], u["kind"]) for u in A+B}
    mine |= {t.m.stream_of(t.CASE0+8+c, i//10, i % 10) for c in (0, 1) for i in range(12)}
    assert all(lo <= s <= hi for s in mine)
    assert not (mine & used)


def test_plan_and_cut_order(t):
    A, B = t.plan_units()
    keys = [u["key"] for u in A+B]
    assert len(keys) == len(set(keys)) == 4+8+1
    res = {u["key"]: u for u in A}
    assert res["E60_0.1_D"]["case"] == res["E60_0.05_D"]["case"]      # shared noise for the resolution pair
    assert res["E60_0.05_D"]["t_end"] == 20e-3
    assert {u["key"]: u["t_end"] for u in B}["E10_0.05_T"] == 20e-3
    n, lat, r = 4096, 4.9e-4, 1.67e7
    full = t.group_estimate(A, n, lat, r)+t.group_estimate(B, n, lat, r)
    assert t.choose_plan(n, lat, r, full*1.01)[:2] == (20e-3, ())
    A10, B10 = t.plan_units(10e-3)
    ten = t.group_estimate(A10, n, lat, r)+t.group_estimate(B10, n, lat, r)
    assert ten < full
    assert t.choose_plan(n, lat, r, ten*1.01)[:2] == (10e-3, ())
    assert t.choose_plan(n, lat, r, ten*.99)[:2] == (10e-3, ("E120",))
    assert t.snaps_for("D", 5e-3) == (2.5e-4, 5e-4, 1e-3, 2e-3, 5e-3)
    assert t.snaps_for("T", 20e-3)[-1] == 2e-2


def test_clock_excludes_frozen_rounds(t):
    c = t.Clock()
    for _ in range(20):
        c.add(.5)
    c.add(200.)
    c.add(.5)
    assert abs(c.active-(21*.5+1.5)) < 1e-9
    assert abs(c.frozen-198.5) < 1e-9


def test_tail_and_estimate(t):
    w = np.full(8, .125)
    x = np.array([1., 1, 1, 1, 1, 1, 1, 9])
    d = t.tail(x, w, np.ones(8, bool))
    assert abs(d["largest_share"]-.5625) < 1e-12
    assert abs(d["ess"]-256/88) < 1e-12
    grp = np.arange(8)
    est, se = t.estimate(x, w, grp, np.ones(8, bool))
    assert abs(est-2.) < 1e-12 and se > 0
