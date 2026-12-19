"""T-334: stage 1 hand numbers and cylinder flux balance; stage 2 basis, stiffness and the Hill / T-231 gate."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t334_shell_equilibrium as T  # noqa: E402


def test_note_hand_numbers():
    g = T.gates()
    assert abs(g["proton"]["Delta"]-.222) < .001
    assert abs(g["alpha"]["r1"]-.392) < .001 and abs(g["alpha"]["Delta"]-.154) < .001
    assert abs(g["step_vs_ramp"]["x_step"]-.074) < .001 and abs(g["step_vs_ramp"]["x_ramp"]-.147) < .001
    assert abs(g["step_vs_ramp"]["share_inside_step"]-.24) < .005
    assert abs(g["swing"]["x_ramp"]-.227) < .001
    assert abs(g["throat_share"]["value"]-.0193) < .0002


def test_regularised_flux_returns_to_zero():
    for e in T.EPS:
        r = T.regularised(e)
        assert abs(r["psi_end_rel"]) < 5e-4   # trapezoid quadrature across the field jump at r_1 (balance is exact by root-finding)
        assert r["sign_changes"] == 1


def test_basis_derivatives_match_finite_differences():
    import numpy as np
    x, s, h = np.array([.3, .7, .55]), np.array([.2, -.4, .6]), 1e-5
    b = T.basis(6, x, s, True)
    bp, bm, sp, sm = T.basis(6, x+h, s), T.basis(6, x-h, s), T.basis(6, x, s+h), T.basis(6, x, s-h)
    fx = (bp["phi"]-bm["phi"])/(2*h)/x
    fs = (sp["phi"]-sm["phi"])/(2*h)/x
    assert np.abs(fx-b["Fx"]).max() < 1e-6 and np.abs(fs-b["Fs"]).max() < 1e-6
    assert np.abs((bp["phi"]-2*b["phi"]+bm["phi"])/h**2-fx-b["Lr"]).max() < 1e-4
    assert np.abs((sp["phi"]-2*b["phi"]+sm["phi"])/h**2-b["Ls"]).max() < 1e-4


def test_stiffness_is_symmetric_and_well_conditioned():
    import numpy as np
    sol = T.Solver(12, 5.)
    assert np.allclose(sol.Kmat, sol.Kmat.T, rtol=0, atol=1e-14*np.abs(sol.Kmat).max())
    ev = np.linalg.eigvalsh(sol.Kmat)
    assert ev.min() > 0 and ev.max()/ev.min() < 1e8


def test_linear_profile_returns_hill():
    for E in (5., 10.):
        g = T.hill_gate(E, 12)
        assert abs(g["psi_rel_err"]) < 1e-10 and g["other_coeffs_rel"] < 1e-10 and abs(g["p0_rel_err"]) < 1e-10
