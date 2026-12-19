"""The side wall as the cold end: ceiling of ideal one-way cooling (scripts/estimate_stage3a_radial_ceiling.py)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("radial_ceiling", REPO / "scripts" / "estimate_stage3a_radial_ceiling.py")
rc = importlib.util.module_from_spec(_spec)
sys.modules["radial_ceiling"] = rc
_spec.loader.exec_module(rc)


@pytest.mark.parametrize("kw", [dict(mode="midplane"), dict(mode="midplane", e_phi_MV=0.0), dict(mode="turning"),
                                dict(mode="turning", same_m=True), dict(mode="turning", profile="flat")])
def test_the_ledger_closes(kw):
    r = rc.ceiling(2.9, n_E=80, n_xi=80, n_u=80, **kw)
    assert abs(r["ledger_residual"]) < 1e-12
    assert r["helium_to_the_wall"] + r["helium_that_stays"] + r["helium_over_the_plug"] == pytest.approx(1.0, abs=1e-12)


def test_open_mirror_without_a_wall_is_two_thirds_of_the_trapped_fraction():
    """No wall in reach (huge c), no plug: an alpha is cooled at the midplane until it enters the loss cone.
    Analytically the wave receives (2/3) sqrt(1 - 1/R) of the birth energy, whatever the spectrum."""
    r = rc.ceiling(1e9, mode="midplane", e_phi_MV=0.0, n_E=60, n_xi=2000, n_u=4)
    assert r["share_to_waves"] == pytest.approx((2.0 / 3.0) * np.sqrt(1.0 - 1.0 / 5.0), abs=2e-4)
    assert r["helium_to_the_wall"] == 0.0 and r["helium_that_stays"] == pytest.approx(0.0, abs=1e-12)


def test_turning_point_cooling_reaches_all_the_energy():
    """Single energy, path constant equal to it, everything magnetically trapped: the wave gets the mean of
    1 - r^2/a^2 over the births (1/2 flat, 3/4 parabolic) and every alpha arrives at the wall."""
    flat = rc.ceiling(3.0, mode="turning", profile="flat", spectrum=3.0, mirror_ratio=1e9, n_xi=50, n_u=2000)
    para = rc.ceiling(3.0, mode="turning", profile="parabolic", spectrum=3.0, mirror_ratio=1e9, n_xi=50, n_u=2000)
    assert flat["share_to_waves"] == pytest.approx(0.5, abs=1e-4) and para["share_to_waves"] == pytest.approx(0.75, abs=1e-4)
    assert flat["helium_to_the_wall"] == pytest.approx(1.0, abs=1e-3)
    # with a longer path than the energy allows, the alphas that stay have given everything (turning field preserved)
    longer = rc.ceiling(6.0, mode="turning", profile="flat", spectrum=3.0, mirror_ratio=1e9, n_xi=50, n_u=2000)
    assert longer["share_left_in_helium_that_stays"] == pytest.approx(0.0, abs=1e-12) and longer["helium_that_stays"] == pytest.approx(0.5, abs=1e-3)


def test_a_very_short_path_puts_the_birth_energy_on_the_wall():
    r = rc.ceiling(1e-6, mode="midplane", n_E=60, n_xi=200, n_u=20)
    assert r["share_to_waves"] < 1e-6 and r["share_striking_the_wall"] + r["share_leaving_over_the_plug"] == pytest.approx(1.0, abs=1e-6)


def test_the_midplane_path_in_a_plugged_cell_gives_the_waves_under_a_third_from_helium_that_leaves():
    best = max(rc.ceiling(c, mode="midplane", n_E=100, n_xi=100, n_u=100)["share_to_waves_from_alphas_that_reach_the_wall"] for c in rc.C_SCAN_MEV)
    assert 0.27 < best < 0.32
    r = rc.ceiling(2.9, mode="midplane", n_E=100, n_xi=100, n_u=100)
    assert 0.38 < r["helium_to_the_wall"] < 0.47 and r["wall_strike_energy_mean_MeV"] > 1.5


def test_the_turning_point_path_gives_more_but_leaves_helium_inside():
    r = rc.ceiling(3.5, mode="turning", n_E=100, n_xi=100, n_u=100)
    assert 0.66 < r["share_to_waves"] < 0.74 and 0.45 < r["share_to_waves_from_alphas_that_reach_the_wall"] < 0.54
    assert 0.35 < r["helium_that_stays"] < 0.45 and 0.20 < r["share_striking_the_wall"] < 0.28


def test_the_grid_is_fine_enough():
    a = rc.ceiling(2.9, mode="turning", n_E=100, n_xi=100, n_u=100)
    b = rc.ceiling(2.9, mode="turning", n_E=200, n_xi=200, n_u=200)
    assert a["share_to_waves"] == pytest.approx(b["share_to_waves"], abs=0.005)


def test_mode_number_matches_the_local_slope():
    """A local slope of 0.125 m/MeV at r = 0.3 m (0.3 m for 2.4 MeV) is c = a^2 / (2 r slope) = 4.8 MeV,
    and k_theta rho_p = 19 at the second alpha harmonic."""
    c = rc.A_M ** 2 / (2 * 0.3 * 0.125)
    assert rc.mode_number(c, 2) / 0.3 * rc.RHO_P_M == pytest.approx(19.1, abs=0.2)
