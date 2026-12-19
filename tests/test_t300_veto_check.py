"""Known-answer and consistency checks for scripts/t300_veto_check.py (T-300)."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t300_veto_check as v  # noqa: E402


def one(name, u):
    g = v.seg(name, np.array([u]))
    return float(g["B"][0]), float(g["phi"][0])


def test_geometry_joins_and_stations():
    assert one("ct", 1.0) == pytest.approx(one("tb", 0.0), abs=1e-12)
    assert one("ct", 0.0) == pytest.approx((3.0, 0.0), abs=1e-12)
    assert one("tb", 1.0) == pytest.approx(one("bO", 0.0), abs=1e-12)
    assert one("tb", 1.0) == pytest.approx((1.5, -30.0), abs=1e-12)
    assert one("bO", v.U_P) == pytest.approx((4.15, 180.0), abs=1e-9)
    assert one("bO", v.U_P - 1e-9)[1] == pytest.approx(one("bO", v.U_P + 1e-9)[1], abs=1e-6)
    assert one("bO", 1.0) == pytest.approx(one("oW", 0.0), abs=1e-12)
    assert one("oW", 1.0) == pytest.approx((0.25, -210.0), abs=1e-12)
    radii = [float(v.radius(B)) for B in (3, 25, 1.5, 4.15, 8, 0.25)]
    assert radii == pytest.approx([1.644, .569, 2.325, 1.398, 1.007, 5.695], abs=6e-4)
    assert (v.I_LEN, v.J_LEN, v.U_P) == pytest.approx((7.37, 6.55, .418), abs=6e-3)
    assert v.DELTA_M == pytest.approx(.23404, abs=1e-5)


@pytest.mark.parametrize("rs", [2.0, v.RM, 7.0])
def test_unobstructed_unity(rs):
    assert v.ion_density(rs, 0.0, "all") == pytest.approx(1.0, abs=1e-10)
    assert v.ion_density(rs, 0.0, "none") == pytest.approx((1 + math.sqrt(1 - rs/v.R))/2, abs=1e-10)


def test_lower_bounds_nested_and_note_values():
    assert v.lb_note(v.RM, v.DELTA_M) == pytest.approx(.943, abs=1.5e-3)
    assert v.lb_note(v.RM, v.DELTA_OLD) == pytest.approx(.936, abs=1.5e-3)
    for d in (0.05, v.DELTA_OLD, v.DELTA_M, 0.3):
        a, b = v.lb_note(v.RM, d), v.lb_tight(v.RM, d)
        c, e = v.ion_density(v.RM, d, "none"), v.ion_density(v.RM, d, "all")
        assert a <= b + 1e-12 <= c + 2e-12 <= e + 3e-12


def test_closed_form_pitch_sets_match_brute_force_maxima():
    """Occupancy from the end-point maxima (convexity) against the maxima on a fine r grid."""
    rs, delta = v.RM, v.DELTA_M
    ds = v.d_local(rs, delta)
    rin = np.linspace(1.0, rs, 801)
    rout = np.linspace(rs, v.R, 801)
    din, dout = v.d_local(rin, delta), v.d_local(rout, delta)
    bad = tot = 0
    for y in np.linspace(ds + 1e-3, 6.0, 120):
        for xi in np.linspace(0.0, 1.0, 121):
            k = y*(1 - xi*xi)/rs
            W = y - ds
            acc = W >= np.max(rin*k - din)
            turn = np.max(rout*k - dout) > W
            o, r = v.pitch(y, ds, rs)
            acc_c = xi >= 1 - o
            turn_c = (xi*xi < 1 - (rs/v.R)*(1 - ds/y))
            bad += (acc != acc_c) + (acc and turn != turn_c)
            tot += 1
    assert bad/tot < 0.003


def test_electron_bound_table():
    got = [v.ne_up(v.RM, v.DELTA_M, t) for t in (34, 30, 25, 24, 20, 15)]
    assert got == pytest.approx([.840, .817, .780, .771, .727, .646], abs=1e-3)   # note rounds .7794 to .780


def test_geometric_identities():
    ct = v.seg_integral("ct", lambda u: float(v.G_u("ct", np.array([u]))[0]))
    ident = -3*v.A_C**4/(4*v.I_LEN)*__import__("scipy.integrate", fromlist=["quad"]).quad(
        lambda u: float((np.exp(-math.log(v.R)*v.hfun(u)[0])*math.log(v.R)*v.hfun(u)[1])**2), 0, 1, epsabs=1e-13)[0]
    assert ct == pytest.approx(ident, rel=1e-8)
    ow = v.seg_integral("oW", lambda u: float(v.G_u("oW", np.array([u]))[0]))
    assert ow == pytest.approx(float(v.radius(8.0))**4/40*(62 + 1922/7), rel=1e-9)


def test_slosh_profile_integrates_to_inventory():
    """Fixed-z eps integral, integrated over z (Fubini), equals the per-orbit L_eff; n_s(b) = .0264."""
    assert v.slosh_at(v.L)["n"] == pytest.approx(v.NS_B, rel=1e-6)
    inv = v.inventory(32, 64)
    zlo = min(t[1] for t in inv["turns"]) - 1e-9
    zhi = max(t[2] for t in inv["turns"]) + 1e-9
    edges = sorted({zlo, max(t[1] for t in inv["turns"]), v.L, v.Z_P, min(t[2] for t in inv["turns"]), zhi})
    total = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        x, w = np.polynomial.legendre.leggauss(200)
        z = 0.5*(b - a)*x + 0.5*(b + a)
        total += 0.5*(b - a)*sum(wi*v.slosh_at(zi)["n"]*(v.BB/v.slosh_at(zi)["B"])/v.NS_B for zi, wi in zip(z, w))
    assert total == pytest.approx(inv["I0_tb"] + inv["I0_bp"] + inv["I0_pt"], rel=3e-3)
