"""T-333 checks: dilution limit, f = 0, conservation, burn fraction and feed, relaxation generator, lean branch."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t333_spin_supply as T  # noqa: E402


def test_dilution_limit_and_unpolarised():
    b = T.K0/(T.K0+T.NU)
    r = T.balance(0., 1., 1., preference=False)
    assert abs(r["d"]-b) < 1e-12 and abs(r["t"]-b) < 1e-12
    assert abs(r["G"]/1.0155-1) < .01
    for h in (.3, .7):
        r = T.balance(h, 1., 1., preference=False)
        assert abs(r["d"]-(b+(1-b)*h)) < 1e-12
    u = T.balance(.4, 0., 0.)
    assert u["G"] == 1.
    assert abs(u["burn_frac_T"]/.176-1) < .01 and abs(u["inject_T_A"]/970-1) < .01


def test_full_repolarising_perfect_source_reaches_1p5():
    r = T.balance(1., 1., 1.)
    assert abs(r["G"]-1.5) < 1e-12 and abs(r["d"]-1) < 1e-12


def test_conservation_and_preference_lowers_gain():
    for c in "AB":
        for g in T.GAMMAS:
            r = T.balance(.5, .8, .52, g, c)
            assert r["sum_err"] < 1e-12
    assert T.balance(0., 1., 1.)["G"] < T.balance(0., 1., 1., preference=False)["G"]


def test_relaxation_rates():
    R = T.d_relax(.01)
    assert np.allclose(R.sum(axis=0), 0., atol=1e-15)
    N = np.array([.6, .3, .1])
    dd = R@N
    d, q = N[0]-N[2], N[0]+N[2]-2*N[1]
    assert math.isclose(dd[0]-dd[2], -.01*d, rel_tol=1e-12)
    assert math.isclose(dd[0]+dd[2]-2*dd[1], -.03*q, rel_tol=1e-12)


def test_lean_branch_note_numbers():
    s = T.lean_simple(1.5)
    assert abs(s["x_T"]-.211) < .001 and abs(s["burn_frac_T"]-.34) < .005 and abs(s["DD_multiplier"]-2.49) < .01
    c = T.lean_consistent(1., 1., 1.)
    assert abs(4*c["G"]*c["x_T"]*(1-c["x_T"])-1) < 1e-9
