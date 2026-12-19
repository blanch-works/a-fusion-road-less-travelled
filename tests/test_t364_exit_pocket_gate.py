"""T-364 Council 19 screens: W2 host row and fraction, the escape-above-150-keV boundary data, the heating cut and
the ash mark."""
import importlib
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t356_alpha_waves as T  # noqa: E402
import t358_first_contact as F  # noqa: E402
import t364_exit_pocket_gate as G  # noqa: E402
import t350_plant_ledger as PL  # noqa: E402


def test_w2_row_and_fraction():
    importlib.reload(T)
    assert "A7_x2" not in T.HOSTS
    fr = T.t360_fractions(T.T364_ROWS)["A7_x2"]
    assert fr["src"] == "reflector_ideal/R20_separated/rows" and fr["x"] == 2. and abs(fr["ePhi_keV"]-60.) < 1e-9
    assert fr["frac_B"] is None and fr["frac_used"] == fr["frac_mine"] and abs(fr["frac_used"]-.02365) < 2e-4
    assert abs(fr["p_fast_from_beta_MPa"]/fr["p_fast_MPa"]-1) < 1e-4
    assert T.HOSTS["A7_x2"] == dict(B=1.25, Te_keV=45., R=20.)
    assert set(T.t360_fractions()) == {"PT_P", "PT_S", "PT_F"}


def test_w2_targets():
    u, xf, xi = F.grid(40, 40)
    esc, sc, names, hv, top = F.targets(u, xi, G.W2_MASK, 0., "w2")
    Ek = (u**2*F.TI)[:, None]*np.ones((1, len(xi)))
    assert names[:3] == ("exit150_hi", "exit150_lo", "exit") and top[:3] == [1., 1., 1.]
    assert np.array_equal(sc[0], (esc & (Ek >= 150.)).astype(float)) and np.array_equal(sc[2], esc.astype(float))
    assert np.array_equal(hv[0], (Ek >= 150.).astype(float)) and hv[2] is None
    assert np.all(hv[1] <= hv[0])                               # drained energy never above the contact energy
    e0, s0, n0, h0, t0 = F.targets(u, xi, G.W2_MASK, 0., "exit")
    assert n0 == ("exit", "E_out_hi", "E_out_lo") and np.array_equal(s0[0], sc[2])


def test_heat_cut_and_ash_mark():
    m = PL.machine()
    r = PL.ledger(m, 45., 2., 0., .0128)
    assert G.heat_cut(r, m, 0.)["P_ext"] == r["P_ext"]
    c = G.heat_cut(r, m, .1)
    assert abs(c["dH"]-m["D"]*352.) < 1e-9 and abs((c["F_e2"]-r["F_e2"])+(c["F_i"]-r["F_i"])-c["dH"]) < 1e-9
    assert G.ash_mark(8.45, m["a"]) == .88 and abs(G.ash_mark(200., m["a"])-(1-.05/(m["a"]*200.))) < 1e-12


def test_p1_levels_widths_and_desk_ball():
    u = np.array([[4., 9., 1., -1.]])
    r = np.array([1., 1.5, 2., 1.])
    wi, k, dk = G.p1_levels(u, r, 2)
    v = np.concatenate([[0.], np.unique((u[0]/r)[u[0] > 0])])
    assert np.allclose(np.add.reduceat(dk, np.arange(0, len(dk), 2)), np.diff(v)) and np.all(wi == 0)
    assert abs(G.desk_ball(33.)-.0104) < 3e-4                  # kill-round hand bound, 0.010 n0 at +33 kV


def test_p1_counted_and_bounded_minimax():
    eps = np.array([.5, 2.])
    assert np.array_equal(G.counted(eps, None, 1., 3.)[:, 0], [False, True])
    A = np.array([[1., 0.], [0., 1.]])
    Q, tol = np.array([1., 1.]), np.array([.1, .1])
    assert G.solve_b(A, Q, tol, [None, None])["t"] < 1e-9
    assert abs(G.solve_b(A, Q, tol, [None, .5])["t"]-5.) < 1e-9


def test_b4_cold_L_ion_cyclotron_branch():
    T.t360_register()
    sp = T.species("PT_S", .03549)
    sc = T.scales("PT_S")
    w = .2*sc["OmD"]
    assert G.cold_L(sp, 1.25, w) > 1e3                         # L-mode index squared, Alfvenic (n >> 1)
    assert G.cold_L(sp, 1.25, .6*sc["OmD"]) > G.cold_L(sp, 1.25, w)
