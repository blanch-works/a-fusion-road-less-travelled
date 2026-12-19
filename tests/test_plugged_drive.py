"""Alpha distribution behind a plug and the growth of the three waves (scripts/check_stage3a_plugged_drive.py)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
_spec = importlib.util.spec_from_file_location("plugged_drive", REPO / "scripts" / "check_stage3a_plugged_drive.py")
pd = importlib.util.module_from_spec(_spec)
sys.modules["plugged_drive"] = pd
_spec.loader.exec_module(pd)

from opentrap import falpha_semi as fs  # noqa: E402


def test_loss_boundary_limits():
    E = np.array([0.5, 1.0, 2.0, 4.0])
    assert np.allclose(pd.loss_boundary(E, 0.0), np.sqrt(1.0 - 1.0 / pd.R_MIRROR))
    mu_b = pd.loss_boundary(E, 0.5)                             # barrier for an alpha: 1 MeV
    assert np.all(mu_b[:2] == 1.0) and np.all(np.diff(mu_b[1:]) < 0)
    # on the boundary K_par = 2 e phi + (R - 1) K_perp
    K_par, K_perp = E[2:] * mu_b[2:] ** 2, E[2:] * (1.0 - mu_b[2:] ** 2)
    assert np.allclose(K_par, 1.0 + (pd.R_MIRROR - 1.0) * K_perp)


def test_kernel_reproduces_the_legendre_mode_solution_without_a_plug():
    sp_a, bgs = pd.collision_partners()
    lib = fs.solve_mirror_falpha(pd.R_MIRROR, sp_a, pd.T_REF_EV, bgs, birth_kind="flat_secondary", n_modes=10, n_x=360)
    s = pd.plugged_falpha(0.0, inner="absorbing", n_x=360, n_mu=240)
    assert s["mean_energy_MeV"] == pytest.approx(lib.mean_energy_MeV, rel=2e-3)
    assert s["accounting"]["thermalised"] == pytest.approx(lib.thermalized_fraction, rel=5e-3)
    assert s["accounting"]["loss_cone"] == pytest.approx(lib.gradual_loss_fraction + lib.unresolved_source_fraction, rel=5e-3)
    assert s["tau_res_s"] == pytest.approx(0.659, rel=3e-3)     # findings/stage3a_g6a_checks.json, S1


@pytest.mark.parametrize("phi, tau, inner", [(0.0, None, "absorbing"), (0.0, None, "closed"), (0.455, 0.27, "closed"),
                                             (1.13, 2.4, "closed"), (1.13, None, "absorbing")])
def test_every_alpha_born_is_accounted_for(phi, tau, inner):
    s = pd.plugged_falpha(phi, tau_ash_s=tau, inner=inner, n_x=160, n_mu=80)
    assert s["accounted"] == pytest.approx(1.0, abs=1e-9)
    assert all(v >= -1e-12 for v in s["accounting"].values())
    assert np.all(s["f"] >= -1e-12 * s["f"].max())


def test_a_high_plug_with_a_pump_holds_everything_for_the_pump_time_and_is_isotropic():
    s = pd.plugged_falpha(5.0, tau_ash_s=1.0, n_x=160, n_mu=80)
    assert s["tau_res_s"] == pytest.approx(1.0, rel=1e-9)
    assert s["accounting"]["pumped"] == pytest.approx(1.0, rel=1e-9)
    assert np.max(np.abs(s["f"] / s["f"].mean(axis=1, keepdims=True) - 1.0)) < 1e-9
    assert np.all(np.diff(s["f"][:, 0]) <= 1e-12 * s["f"].max())  # falls with speed everywhere: nothing to drive a wave


def test_a_closed_cell_without_a_pump_has_no_steady_state():
    with pytest.raises(ValueError):
        pd.plugged_falpha(1.0, tau_ash_s=None, inner="closed")


def test_published_roots_are_reproduced_without_a_plug():
    s = pd.plugged_falpha(0.0, inner="absorbing")
    frac = pd.S_ALPHA * s["tau_res_s"] / (pd.N_P + pd.N_B)
    assert frac == pytest.approx(0.0122, rel=5e-3)
    em, Om_p, rho_p = pd.dispersion(pd.to_grid(s), frac)
    for n, (k0, w0) in pd.PUBLISHED.items():
        m = pd.track(em, Om_p, rho_p, k0, w0)
        assert m["unstable"] and m["gamma_over_Omp"] == pytest.approx(w0.imag, rel=0.02), n


def test_behind_a_plug_with_helium_held_2p4_s_the_drive_is_below_the_floor():
    s = pd.plugged_falpha(1.13, tau_ash_s=2.4)
    frac = pd.S_ALPHA * s["tau_res_s"] / (pd.N_P + pd.N_B)
    assert 0.035 < frac < 0.045 and s["share_below_the_barrier"] > 0.8
    em, Om_p, rho_p = pd.dispersion(pd.to_grid(s), frac)
    for n, (k0, w0) in pd.PUBLISHED.items():
        m = pd.track(em, Om_p, rho_p, k0, w0)
        assert (not m["unstable"]) or m["gamma_over_Omp"] < 0.3 * pd.GAMMA_FLOOR, n
