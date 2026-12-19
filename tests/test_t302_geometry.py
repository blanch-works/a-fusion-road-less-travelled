"""T-302 host checks: the parameterised end-cell profile (bitwise T-298 limit, stations, C2 joins, monotone rise),
the sloshing bath arrays, the D-only reduction and the paired ratio (CPU, no device)."""
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
PARAMS = [(1., 6.), (1.5, 6.), (2., 6.), (1., 4.5)]


@pytest.fixture
def mods(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t298_geometry
    import t302_geometry
    return t298_geometry, t302_geometry


def test_base_limit_bitwise(mods):
    G, G2 = mods
    a = G.full_geometry("M")
    b = G2.full_geometry("M", 1., 6.)
    for k in ("z", "r", "phi", "Vp", "bin_of", "kick"):
        assert np.array_equal(getattr(a, k), getattr(b, k)), k
    assert (a.r_x, a.phi_x, a.p_face, a.b_face, a.nbins, a.L) == (b.r_x, b.phi_x, b.p_face, b.b_face, b.nbins, b.L)
    assert np.array_equal(G.fpass_faces(a), G.fpass_faces(b))
    c, a2, Q = G2.coefficients(1., 6.)
    assert (c, a2, Q) == (G.C_, G.A2_, G.Q_)
    z = np.linspace(0, G.profile("M").z_O+5, 4001)
    assert np.array_equal(G.profile("M").phi(z), G2.ProfileX("M", 6., 1., 6.).phi(z))


@pytest.mark.parametrize("db,x", PARAMS)
def test_stations(mods, db, x):
    G, G2 = mods
    p = G2.ProfileX("M", 6., db, x)
    assert p.phi(0.) == pytest.approx(0., abs=1e-12)
    assert p.phi(p.z_b) == pytest.approx(-db, abs=1e-12)
    assert p.phi(p.z_p) == pytest.approx(x, abs=1e-10)
    assert p.phi(p.z_O) == pytest.approx(-x, abs=1e-10)
    g = G2.full_geometry("M", db, x)
    assert g.phi[g.b_face] == -db and g.phi[g.p_face] == x and g.phi[-1] == -x and g.phi_x == -x
    # interior faces agree with the analytic profile
    assert np.allclose(g.phi[1:-1], p.phi(g.z[1:-1]), atol=1e-12)


@pytest.mark.parametrize("db,x", PARAMS)
def test_c2_joins(mods, db, x):
    G, G2 = mods
    p = G2.ProfileX("M", 6., db, x)
    e = 2e-4
    for z in (p.z_b, p.z_p):
        f = lambda s: float(p.phi(s))
        d1l = (3*f(z)-4*f(z-e)+f(z-2*e))/(2*e)
        d1r = (-3*f(z)+4*f(z+e)-f(z+2*e))/(2*e)
        d2l = (2*f(z)-5*f(z-e)+4*f(z-2*e)-f(z-3*e))/e**2
        d2r = (2*f(z)-5*f(z+e)+4*f(z+2*e)-f(z+3*e))/e**2
        assert d1l == pytest.approx(d1r, abs=1e-5), ("C1", z)
        assert d2l == pytest.approx(d2r, rel=2e-3, abs=2e-4), ("C2", z, d2l, d2r)
    # the C2 condition is not trivial: a wrong rise coefficient breaks it at b
    c, a2, Q = G2.coefficients(db, x)
    assert c*(x+db)/.53 == pytest.approx(db/4.7, rel=1e-14)
    assert (x+db)*(-2*a2)/.53**2 == pytest.approx(-2*Q, rel=1e-14)


@pytest.mark.parametrize("db,x", PARAMS)
def test_monotone_rise(mods, db, x):
    G, G2 = mods
    t = np.linspace(0, 1, 100001)[1:-1]
    assert np.all(G2.rise_slope(db, x, t) > 0)
    g = G2.full_geometry("M", db, x)
    rise = g.phi[g.b_face:g.p_face+1]
    assert np.all(np.diff(rise) > 0)
    inner = g.phi[:g.b_face+1]
    assert np.all(np.diff(inner) < 0)
    hill = g.phi[g.p_face:]
    assert np.all(np.diff(hill) < 0)


def test_slosh_bath(mods):
    G, G2 = mods
    g = G2.full_geometry("M")
    dens, Ts = G2.slosh_faces(g)
    assert dens[g.b_face] == pytest.approx(.0264, rel=1e-9)
    assert Ts[g.b_face] == pytest.approx(2*(445+30)/3, rel=1e-12)
    assert Ts[g.p_face] == pytest.approx(2*(445-180)/3, rel=1e-12)
    assert np.all(dens >= 0)
    assert dens[0] == 0. and dens[-1] == 0.           # no sloshing ions at the choke or at the outer mirror
    on = np.nonzero(dens > 0)[0]
    assert np.all(np.diff(on) == 1)                    # one connected support between the turns
    assert on[0] < g.b_face < g.p_face < on[-1]
    q = G2.slosh_q(Ts)
    assert q[0, g.b_face] == pytest.approx(np.sqrt(30/Ts[g.b_face]), rel=1e-12)
    assert q[1, g.b_face] == pytest.approx(np.sqrt(G.MASS["D"]/G.MASS["T"]*30/Ts[g.b_face]), rel=1e-12)
    mf = G2.slosh_mass_factor()
    assert mf[0] == 2. and mf[1] == pytest.approx(1+G.MASS["T"]/G.MASS["D"])
    with pytest.raises(ValueError):
        G2.slosh_faces(G2.full_geometry("M", 1.5, 6.))


def test_slosh_table_scaling(mods, monkeypatch):
    """The kernel's sloshing term reuses the D-on-D row at x = q u: C = q G1(qu) etc. equals the direct triple at
    a bath of mass m_D and temperature T_s."""
    G, G2 = mods
    import t298_pump_profile as P
    from scipy.special import gammainc, erf
    for s in G.SPECIES:
        for Ts in (150., 316.7):
            q = np.sqrt(G.MASS["D"]/G.MASS[s]*30/Ts)
            u = np.array([.05, .3, 1., 2.5, 6.])
            row = P.triple(q*u, G.MASS["D"], G.MASS["D"])      # (2 G1, G1, G2) at x = q u
            C = q*row[:, 1]
            B = q*row[:, 2]
            A = (1+G.MASS[s]/G.MASS["D"])*q*q*C
            x = q*u
            C_ref = gammainc(1.5, x*x)/(q*q*u**3)
            B_ref = erf(x)/u-C_ref/2
            assert np.allclose(C, C_ref, rtol=1e-12) and np.allclose(B, B_ref, rtol=1e-12)
            # identity of section 4.1: C'/2 + (C - B)/u = -q^2 u C (variable temperature check)
            h = 1e-5
            Cf = lambda uu: gammainc(1.5, (q*uu)**2)/(q*q*uu**3)
            dC = (Cf(u+h)-Cf(u-h))/(2*h)
            assert np.allclose(dC/2+(C-B)/u, -q*q*u*C, rtol=1e-6, atol=1e-9)
            # equilibrium: A = (q^2 + T/T_s) C relaxes the test ions to T_s
            assert np.allclose(A, (q*q+30/Ts)*C, rtol=1e-12)


def test_d_only_reduce_and_pairing(mods):
    G, G2 = mods
    import t298_pump_profile as P
    import t302_levers as L
    rng = np.random.default_rng(5)
    geom = G2.full_geometry("M")
    NP, nb = P.NPAR, geom.nbins
    groups = [24, 25]
    n = 2*NP*len(groups)
    tal = rng.random((n, 17))*1e-3
    cnt = rng.integers(0, 3, (n, 7))
    res = rng.random((n, 2*nb))*1e-6
    sim = dict(tal=tal, cnt=cnt, res=res)
    full = P.reduce_groups(sim, geom, groups)
    d_idx = np.concatenate([np.arange(2*gi*NP, (2*gi+1)*NP) for gi in range(len(groups))])
    donly = L.reduce(dict(tal=tal[d_idx], cnt=cnt[d_idx], res=res[d_idx]), geom, groups, (0,))
    for a, b in zip(full, donly):
        assert a["D"] == b["D"] and a["group"] == b["group"] and "T" not in b
    pg = {f"D:{g}": 1e-4*(1+.01*g) for g in range(48)}
    pg.update({f"T:{g}": 1.1e-4*(1-.01*g) for g in range(24)})
    case = dict(group_P=pg, p_mean=.12, p_sd=0.)
    r = L.paired(case, case)
    assert r["ratio"] == pytest.approx(1., abs=1e-15) and r["se"] == pytest.approx(0., abs=1e-15)
    pg2 = {k: 1.3*v for k, v in pg.items()}
    r = L.paired(dict(group_P=pg2, p_mean=.156, p_sd=0.), case)
    assert r["ratio"] == pytest.approx(1.3, rel=1e-12) and r["se_jackknife"] == pytest.approx(0., abs=1e-12)
