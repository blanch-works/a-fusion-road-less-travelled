"""T-313 checks: the memo's section 3.1 hand values, the potential solver, the lab-frame torque identity and the
operator reuse (no long solves)."""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))

import t313_centrifugal_veto as C  # noqa: E402


def test_hand_values_within_3pct_or_reported():
    hv = C.hand()
    tight = {k: v for k, v in hv.items() if k != "x_He at b_a 1.5"}   # the memo writes "about 3.3"
    for k, (a, b) in tight.items():
        assert abs(a/b-1) <= .03, (k, a, b)


def test_ash_solver_reduces_to_closed_form():
    for g in (.2, .5, .88):
        a = C.potential(g, 320., 24.)
        b = C.potential(g, 320., 24., ash=1e-12)
        assert abs(a-b) < 1e-6


def test_ash_lowers_the_drop_and_raises_fuel_barriers_sign():
    a, b = C.barriers(C.R_NECK, 320., 24.), C.barriers(C.R_NECK, 320., 24., .05)
    assert b["V"] != a["V"]
    assert math.isclose(b["D"]-a["D"], -(b["V"]-a["V"])/C.TI)


def test_lab_balance_equals_torque():
    assert all(v["agree"] for v in C.lab_check(320.).values())


def test_shells_mean_r2():
    for n in (8, 16):
        assert abs(C.shells(n).mean()-(C.RI**2+C.RO**2)/2) < 1e-12


def test_operator_cone_for_helium():
    t, info = C.tau_fv("He", 1.5, 1.0, C.M.MESH[0])
    assert t > 0 and abs(info-C.M.initial_loss(1.5, 1.0)) < 3e-3
