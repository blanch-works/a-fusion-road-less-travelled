"""T-379 regression and independent normalisation checks."""
import sys
import time
from itertools import product
from pathlib import Path

import pytest
from scipy.special import j0, j1, jv

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t352_pulse_batch as old
import t379_loose_ends as new


@pytest.mark.parametrize("bdef,eta,dep,x", list(product(("tot", "theta"), (.9, 0.), (1., .7), (2.55, 3.2))))
def test_original_conventions(bdef, eta, dep, x):
    args = (.15, bdef, eta, dep)
    ref = old.a6_cycle(.23, *args, mua=x)
    assert new.a6_cycle(.23, *args, mua=x) == pytest.approx(ref, rel=1e-12, abs=0)
    tau, at = new.a6_tau_required(*args, mua=x)
    expected, row = old.a6_tau_required(*args, mua=x)
    if expected is None:
        assert tau is None
    else:
        assert tau == pytest.approx(expected, rel=1e-12, abs=0)
    assert at == pytest.approx(row, rel=1e-12, abs=0)


@pytest.mark.parametrize("x", [2.55, 3.2, new.root(), new.root(1.175)])
def test_edge_and_integral(x):
    a, b = j0(x), j1(x)
    # Integral of r J_n^2 from the Bessel recurrence.
    avg = a*a + 2*b*b - a*jv(2, x)
    g = new.a6_cycle(.25, .154, "boundary", .9, mua=x)
    assert g["WB_over_W"] == pytest.approx(avg/(a*a+b*b)/(.154*1.5), rel=1e-8)
    assert 2*new.MU0*2e21*15*new.KEV/g["B_theta_a"]**2 == pytest.approx(.154*new.ratio(x))
    assert g["burn"] == pytest.approx(2*g["ash"])
    assert g["Q"] <= new.ash_ceiling(g, .9) < 10


def test_roots():
    for target in (1.175, 18.1/15.4):
        assert new.ratio(new.root(target)) == pytest.approx(target, abs=1e-12)


def test_selections():
    r = new.t341()["ranges"]
    for key, expected in (("grid_both", [17, 95215]), ("grid_forcefree", [17, 95012]),
                          ("grid_pressure", [56, 95215]), ("best_pressure", [56, 178]),
                          ("best_forcefree", [17, 138]), ("best20or77_pressure", [56, 213])):
        assert [round(r[key][k]["over_pass"]) for k in ("min", "max")] == expected
    assert r["best20or77_pressure"]["max"]["V"] == 77


def test_desk():
    record = new.t355()
    assert record["claim"] == 177 and round(record["ours"], 1) == 176.3


def teardown_module():
    print("process CPU s", time.process_time())
