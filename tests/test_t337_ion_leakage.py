"""T-337 stages 0-1: copied inputs, value arithmetic, profile functions and the equilibrium family."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t337_ion_leakage as L  # noqa: E402


def test_table_inputs_match_slough_text():
    assert L.table_provenance()["exact"]


def test_stage0_reproduces_printed_values():
    s0 = L.stage0()
    assert s0["pass"], s0["fails"]
    assert abs(s0["rows"]["H"]["sde_ratio"]-2*math.sqrt(2)/(3*math.sqrt(math.pi))) < 1e-12


def test_F_derivatives_and_continuity():
    eq = L.Equilibrium("H", "base")
    x = np.linspace(-3, 3, 6001)
    x = x[np.abs(np.abs(x)-1) > 1e-3]
    h = 1e-6
    assert np.max(np.abs((eq.F(x+h)-eq.F(x-h))/(2*h)-eq.F1(x))) < 1e-8
    assert np.max(np.abs((eq.F1(x+h)-eq.F1(x-h))/(2*h)-eq.F2(x))) < 1e-6
    for s in (-1, 1):
        assert abs(eq.F(s*(1+1e-12))-eq.F(s*(1-1e-12))) < 1e-10
        assert abs(eq.F1(s*(1+1e-12))-eq.F1(s*(1-1e-12))) < 1e-10


def test_midplane_rigid_rotor_and_pressure_balance():
    eq = L.Equilibrium("C", "base")
    r = np.linspace(0, eq.a, 301)
    y = 2*r*r/eq.a**2-1
    _, bz = eq.field(r, 0*r)
    assert np.max(np.abs(bz-eq.B_e*np.tanh(eq.K*y))) < 1e-12*eq.B_e
    n = eq.density(r, 0*r)
    assert np.max(np.abs(n/(eq.n_m/np.cosh(eq.K*y)**2)-1)) < 1e-12
    assert L.pressure_closure(eq) < 1e-12


def test_small_r_series_matches_direct():
    eq = L.Equilibrium("H", "retarding")
    z = 1.7
    r1 = eq.a*math.sqrt(0.5e-6*0.999)
    r2 = eq.a*math.sqrt(0.5e-6*1.001)
    p1, p2 = eq.psi(r1, z)/r1**2, eq.psi(r2, z)/r2**2
    assert abs(p1/p2-1) < 1e-5
    b1, b2 = eq.field(r1, z)[0]/r1, eq.field(r2, z)[0]/r2
    assert abs(b1/b2-1) < 1e-4


def test_field_from_psi_and_potential_substitution():
    eq = L.Equilibrium("H", "stationary")
    fd = L.fd_checks(eq, np.random.default_rng(1))
    assert fd["B_vs_psi_differences"] < 1e-5 and fd["E_vs_phi_differences"] < 1e-4
    assert fd["divB"] < 1e-4 and fd["curlE"] < 1e-4 and fd["substitution"] < 1e-9


def test_volume_and_c():
    for case in ("base", "shape"):
        eq = L.Equilibrium("C", case)
        assert abs(eq.core_volume(256)/eq.V-1) < 1e-12
        assert 0 < eq.c < eq.Z


# ---------------------------------------------------------------- stage 2 host parts
def test_sn_qeq_geometry_and_A4():
    import t337_stage2 as S2
    g = S2.sn_geometry()
    assert g["pass_"], g
    assert abs(g["vacuum_ratio"]-2.5) < 1e-12


def test_sn_field_from_flux_differences():
    import t337_orbits as O
    p = O.sn_params()
    rng = np.random.default_rng(3)
    r = rng.uniform(0.01, 0.8, 300)
    z = rng.uniform(-2.9, 2.9, 300)
    h = 1e-6
    psi, Br, Bz = O.sn_host(r, z, p)
    Bz_fd = (O.sn_host(r+h, z, p)[0]-O.sn_host(r-h, z, p)[0])/(2*h*r)
    Br_fd = -(O.sn_host(r, z+h, p)[0]-O.sn_host(r, z-h, p)[0])/(2*h*r)
    assert np.max(np.abs(Bz_fd-Bz)) < 1e-7 and np.max(np.abs(Br_fd-Br)) < 1e-7


def test_sn_launch_is_real():
    import t337_stage2 as S2
    L0 = S2.sn_launch(8)
    assert L0["worst_negative"] > -1e-10 and abs(L0["w"].sum()-1) < 1e-14
    import t337_orbits as O
    p = O.sn_params()
    psi = O.sn_host(L0["x"][:, 0], 0*L0["x"][:, 0], p)[0]
    P = L.M_D*L0["x"][:, 0]*L0["v"][:, 1]+L.E*psi
    assert np.max(np.abs(P/L0["P"]-1)) < 1e-10
    assert np.max(np.abs(np.linalg.norm(L0["v"], axis=1)/L0["speed"]-1)) < 1e-12


def test_source_inside_core_and_thermal():
    eq = L.Equilibrium("H", "base")
    x, v = L.source(eq, 4096, 0)
    r = np.hypot(x[:, 0], x[:, 1])
    assert np.all(eq.psi(r, x[:, 2]) < 0)
    vt2 = L.E*eq.Ti/L.M_D
    pec = v.copy()
    pec[:, 1] -= eq.drifts(r, x[:, 2])[0]*r
    assert abs(np.mean(pec**2)/vt2-1) < 0.03
    x2, _ = L.source(eq, 4096, 0)
    assert np.array_equal(x, x2)


def test_closure_detects_deeply_trapped():
    eq = L.Equilibrium("C", "base")
    cl = L.Closure(eq, 801, 801)
    # a cold ion at the null ring with P near e psi_O is closed; one far above the magnetic trap (H > abs(P) w_c,
    # about 190 Ti here, Steinhauer & Nicks Eq. 13) is not
    psiO = float(eq.psi(eq.a/math.sqrt(2), 0.))
    H = np.array([0.05*L.E*eq.Ti+L.E*float(eq.phi(eq.a/math.sqrt(2), 0.)), 1000*L.E*eq.Ti])
    P = np.array([L.E*psiO, L.E*psiO])
    closed, _ = cl.closed(H, P)
    assert closed[0] and not closed[1]
