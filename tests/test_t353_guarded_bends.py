"""T-353 guarded bends: CPU tests of the pressure weights, the pocket solver, the thin string and the hosts."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t353_guarded_bends as m  # noqa: E402
import t312_return_geometry as r12  # noqa: E402
import t318_return_centring as t18  # noqa: E402


def test_F_matches_pitch_quadrature():
    for b in (.3, .4, .48, .6):
        q = float(m.q_of(b, 1.))
        assert abs(m.pitch_moments(q, 20001)["curvature"]-float(m.F_of(q))) < 1e-8
    # the desk's values at 12 and 10 T
    assert abs(float(m.F_of(m.q_of(12/25, 1.)))-.3654) < 1e-4
    assert abs(float(m.F_of(m.q_of(10/25, 1.)))-.3029) < 1e-4


def test_even_series_solves_lorentz_with_sink():
    sig = 30.
    x = np.linspace(.05, .8, 400)
    f = m.even_series(sig, x)
    h = x[1]-x[0]
    flux = (1-x**2)*np.gradient(f, h)
    lhs = .5*np.gradient(flux, h)
    assert np.max(np.abs(lhs[3:-3]-sig*f[3:-3])/np.abs(sig*f[3:-3])) < 2e-3


def test_thomas_matches_dense():
    rng = np.random.default_rng(353)
    n = 40
    lo, up = -rng.random((2, n)), -rng.random((2, n))
    di = 3+rng.random((2, n))
    rhs = rng.random((2, n))
    x = m.thomas(lo, di, up, rhs)
    for k in range(2):
        A = np.diag(di[k])+np.diag(lo[k, 1:], -1)+np.diag(up[k, :-1], 1)
        assert np.allclose(A@x[k], rhs[k], atol=1e-12)


def test_flat_pocket_solver_against_series_and_conservation():
    h = m.host_312(12.)
    pc = m.pocket_coeffs(h)
    q, L = pc["q"], h["L_flat"]
    flat = dict(pc)
    flat["a_over_nu"] = L*(1-pc["faces"][:-1]**2)/h["b_bend"]
    flat["c"] = np.full_like(pc["cen"], 2*L/h["b_bend"])
    flat["a_q"] = L*(1-q*q)/h["b_bend"]
    f, flux, sink = m.solve_pocket(flat, np.array([1.]), np.full((1, len(pc["cen"])), 30.))
    exact = m.even_series(30., pc["cen"])/m.even_series(30., np.array([q]))[0]
    assert np.max(np.abs(f[0]-exact)) < 1e-4
    assert abs(flux[0]-sink[0]) < 1e-9*flux[0]


def test_axis_312_profile():
    sn, sw = r12.axis_nodes()
    base = r12.axis(sn)
    assert np.array_equal(m.axis_312(sn)["b"], base["b"])
    ax = m.axis_312(sn, 12.)
    arcs = m.flat_312(sn)
    assert np.allclose(ax["b"][arcs], 4.)
    assert abs(ax["b"].max()-25/3) < 1e-12
    assert np.array_equal(ax["k1"], base["k1"]) and np.array_equal(ax["k2"], base["k2"])
    # legs untouched
    legs = m.legs_312(sn)
    assert all(np.allclose(ax["b"][l_], 1.) for l_ in legs)


def test_generic_thin_string_equals_t318():
    base = m.baselines()
    h0 = m.host_312(None)
    beta = t18.beta_leg(base["p_pk_312"])
    ts = t18.thin_string(h0["sn"], h0["sw"], h0["ax"], beta, r12.geometry()["segs"], r12.TOTAL)
    mine = m.thin_string(h0, np.ones_like(h0["b"]), beta)
    assert abs(mine["best_offset_over_a"]-ts["best_max_leg_offset_over_a"]) < 1e-10
    assert abs(ts["best_max_leg_offset_over_a"]-.25598537049522607) < 1e-12


def test_weight_and_closure_312():
    h = m.host_312(12.)
    assert np.allclose(m.weight(h, 1.), 1.)
    w0 = m.weight(h, 0.)
    assert abs(w0[m.flat_312(h["sn"])].max()-float(m.F_of(m.q_of(12/25, 1.)))) < 1e-12
    mc = m.moments_closure(h, .5, .7e6)
    assert mc["trapped_residual"] < 1e-12 and mc["passing_residual"] < 1e-12


def test_host_292_connector_turn():
    h = m.host_292(15.)
    assert len(h["legs"]) >= 2 and all(p.any() for p in h["pockets"])
    K = abs(complex((h["sw"]*h["k"]*h["flat"]*h["pockets"][0]).sum()))
    assert 3.3 < K < 3.5                      # pi + 2 alpha of the T-292 connector arc
    assert abs(h["b_bend"]-5.) < 1e-12 and abs(h["b_guard"]-25/3) < 1e-12


def test_helium_deflection_matches_t344():
    import t344_ash_sieve as t44
    mine = float(m.nu_D("He", m.speed("He", 3500.), t44.N_D37))
    assert abs(mine/t44.nu_helium(3.5)-1) < 1e-10


def test_alpha_side_reads_t347():
    al = m.alpha_side()
    assert abs(al["15"]["retained"]-78.70) < .01
    assert abs(al["15"]["empty_additive"]-(al["15"]["retained"]+al["15"]["bend_birth_points"])) < 1e-12
    assert al["12"]["interpolated"]


def test_resonance_stable_form_and_transit_tables():
    phi = np.linspace(0., 7., 50)
    for g in (.05, .3, 2.):
        assert np.allclose(m.resonance(phi, g), np.sinh(g)/(np.cosh(g)-np.cos(phi)), rtol=1e-12)
    th = m.transit_host("b5")
    tt = m.transit_tables(th, 120)
    assert abs(tt["xi_min"]-math.sqrt(1-1/float(th["b"].max()))) < 1e-14
    assert abs(tt["xi_min"]-math.sqrt(.75)) < 1e-3    # 25 / 6.25 T mirror on the return
    # the most field-aligned particle's transit integral approaches the circuit length
    assert abs(tt["tau_tot"][-1]/float(th["sw"].sum())-1) < 1e-2
    mp = m.resonance_map(th, tt, 140e3)
    assert abs(mp["1"]["E_He_MeV"]/mp["2"]["E_He_MeV"]-4) < 1e-12
