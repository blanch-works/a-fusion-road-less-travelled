"""T-318: builder regression to T-312, five-pulse control identities, debt identities, thin string, slope-cap ramp,
winding propagation (round limit, map reset, angular cancellation)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t312_return_geometry as r12  # noqa: E402
import t318_return_centring as T  # noqa: E402


def test_builder_reproduces_t312():
    g = T.three_vs_t312()
    assert g["total_diff_m"] < 1e-9 and g["frame_max_diff"] < 1e-12 and g["axis_max_diff"] < 1e-12, g
    assert g["seg_names_equal"]


def test_five_pulse_control_identities():
    c5 = T.Circuit(T.five_items(), "five")
    ch = T.circuit_checks(c5)
    assert ch["closure_position_m"] < 1e-6 and ch["closure_frame_rad"] < 1e-8 and ch["return_map_frame_rad"] < 1e-12
    assert ch["exit_frame_structure_rad"] < 1e-12
    assert abs(c5.return_length-(5+2*(T.GOLD-1))*T.LA) < 1e-9
    psi = np.radians([144, -72, 0, 72, -144])
    assert abs(np.exp(1j*psi).sum()) < 1e-12 and abs(np.exp(2j*psi).sum()) < 1e-12
    sn, sw = c5.nodes(panel=.5, n=16)
    ax = c5.axis(sn)
    it = T.circuit_integrals(c5, sn, sw, ax, 1.)
    for r in ("return1", "return2"):
        assert it[r]["int_kappa_over_b32_abs"] < 1e-9 and abs(it[r]["c11_minus_c22"]) < 1e-9 and abs(it[r]["c12"]) < 1e-9
    mo = T.moments(sn, sw, ax, seg_list=c5.segs)["unweighted"]
    assert mo["return1"]["M0_abs"] < 1e-9 and mo["return1"]["M1_abs"] < 1e-8 and mo["return2"]["M1_abs"] < 1e-8


def test_three_pulse_first_moment():
    sn, sw = r12.axis_nodes()
    ax = r12.axis(sn)
    mo = T.moments(sn, sw, ax)
    assert abs(mo["unweighted"]["return1"]["M1_abs"]-math.pi*T.LA*math.sqrt(3)) < 1e-6
    assert abs(mo["field_weighted"]["return1"]["M1_abs"]-math.pi*T.LA*math.sqrt(3)/8) < 1e-7
    assert mo["unweighted"]["return1"]["M0_abs"] < 1e-9
    # second return: -H M1 = -M1 in its own Bishop components
    m1, m2 = (np.array(mo["unweighted"][f"return{j}"]["M1"]) for j in (1, 2))
    assert np.abs(m1+m2).max() < 1e-6


def test_trapped_weight_identity():
    Z = np.linspace(.51, .99, 50)                         # b = 1/Z^2 in (1, 4)
    h = 1e-6

    def f(z):
        q = np.sqrt(1-1/(4*z*z))
        return (3*q+q**3)/4
    q = np.sqrt(1-1/(4*Z*Z))
    lhs = f(Z)+Z*(f(Z+h)-f(Z-h))/(2*h)/3
    assert np.abs(lhs-(3*q+1/q)/4).max() < 1e-8
    _, ff, w = T.trapped_weights(np.array([1., 4.]))
    assert abs(ff[0]-.8118988160479111) < 1e-12 and ff[1] == 0 and w[1] == 0


def test_debt_identities():
    sn, sw = r12.axis_nodes()
    ax = r12.axis(sn)
    d = T.debt_rows(sn, sw, ax, 1.)
    assert abs(d["total"]["C_iso_per_m"]-.313035) < 1e-5
    for n in ("ramp1_dn", "ramp1_up", "ramp2_dn", "ramp2_up"):
        r = d[n]
        assert abs(r["G_direct_form_m3"]-r["G_m3"]) < 1e-9*abs(r["G_m3"])
        assert abs(r["G_trapped_direct_m3"]-r["G_trapped_by_parts_m3"]) < 1e-6*abs(r["G_m3"])
    assert d["six_semicircles"]["G_trapped_by_parts_m3"] == 0
    assert abs(d["total"]["G_m3"]+T.A4*.313035) < 1e-3


def test_thin_string_linear_and_periodic():
    sn, sw = r12.axis_nodes()
    ax = r12.axis(sn)
    segs = r12.geometry()["segs"]
    z = T.thin_string(sn, sw, ax, 0., segs, r12.TOTAL)
    assert z["best_max_leg_offset_m"] < 1e-15
    a = T.thin_string(sn, sw, ax, .1, segs, r12.TOTAL)
    b = T.thin_string(sn, sw, ax, .2, segs, r12.TOTAL)
    assert abs(b["best_max_leg_offset_m"]-2*a["best_max_leg_offset_m"]) < 1e-12
    # forced shift per return = beta M1_w / 6 with M1_w = pi d sqrt3 / 8
    assert abs(a["returns"]["return1"]["shift_abs_m"]-.1*math.pi*T.LA*math.sqrt(3)/8/6) < 1e-9
    assert a["leg_tilt_rad"] < 1e-12


def test_min_circle():
    c, R = T.min_circle([[0, 0], [2, 0], [1, 0.1], [1, -0.1]])
    assert abs(R-1) < 1e-12 and np.abs(c-[1, 0]).max() < 1e-12
    c, R = T.min_circle([[0, 0], [2, 0], [1, math.sqrt(3)]])
    assert abs(R-2/math.sqrt(3)) < 1e-12


def test_slope_cap_ramp():
    r = T.slope_cap_ramp()
    assert abs(r["C_four_ramps"]-r["C_four_ramps_closed_form"]) < 1e-12
    assert abs(r["int_F"]-.5) < 1e-12 and abs(r["int_F2"]-.4195) < 5e-4
    assert abs(r["C_four_ramps"]-.1178) < 5e-4 and abs(r["b_end"]-4) < 1e-6


def test_winding_round_limit_and_reset():
    rows = [(0., 0.), (.4, .6)]
    g = T.winding_grid(rows, h=.05, record=False)
    sn, sw = r12.axis_nodes()
    ax = r12.axis(sn)
    d = T.debt_rows(sn, sw, ax, 1.)
    assert abs(g["C_bends_iso"][0]-d["six_semicircles"]["C_bends_per_m"]) < 1e-6
    for j in (1, 2):
        assert g["residual"][j]["first_order"].max() < 1e-8
        assert g["residual"][j]["centring_over_a"][0] < 1e-6 and g["residual"][j]["reshaping_over_a"][0] < 1e-6
        assert g["residual"][j]["prefix_end"].max() < 1e-8
    assert g["anisotropy"].max() < 1e-6
