"""T-298 host checks: profile, envelopes, passing density, tables, streams, field transfer (CPU, no device)."""
from pathlib import Path
import math

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def G(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t298_geometry
    return t298_geometry


@pytest.fixture
def P(G):
    import t298_pump_profile
    return t298_pump_profile


def test_profile_stations_and_lengths(G):
    m = G.profile("M")
    assert m.r(0.) == pytest.approx(5., abs=1e-12) and m.phi(0.) == pytest.approx(0., abs=1e-12)
    assert m.r(m.z_b) == pytest.approx(.30, abs=1e-12) and m.phi(m.z_b) == pytest.approx(-1., abs=1e-12)
    assert m.r(m.z_p) == pytest.approx(.83, abs=1e-12) and m.phi(m.z_p) == pytest.approx(6., abs=1e-10)
    assert m.r(m.z_O) == pytest.approx(1.60, abs=1e-12) and m.phi(m.z_O) == pytest.approx(-6., abs=1e-10)
    assert m.r(m.z_O+40.) == pytest.approx(.05, abs=1e-12) and m.phi(m.z_O+40.) == pytest.approx(-7., abs=1e-10)
    # table of section 1: b to p, p to O, T to p, T to O
    for name, row in (("S", (1.88, 2.61, 6.00, 8.61)), ("M", (2.74, 3.80, 8.74, 12.55)),
                      ("Lg", (5.03, 6.97, 16.03, 23.00))):
        p = G.profile(name)
        got = (p.z_p-p.z_b, p.z_O-p.z_p, p.z_p, p.z_O)
        assert np.allclose(got, row, atol=.006), (name, got)
    assert G.profile("S").z_p == pytest.approx(6., abs=1e-12)


def test_smooth_joins(G):
    m = G.profile("M")
    e = 1e-6
    for z in (m.z_b, m.z_p):
        for f in (m.r, m.phi):
            left = (f(z)-f(z-e))/e
            right = (f(z+e)-f(z))/e
            assert left == pytest.approx(right, abs=2e-4)


def test_envelope_switch(G):
    # y = 5 h* is the switch for Z = 1: about 216.8 keV
    assert 30*5*G.H_STAR == pytest.approx(216.8, abs=.1)
    k = np.linspace(0, 2, 201)
    hp = G.h_plus(k)
    assert np.all(hp >= 5*k-1e-15) and np.all(hp >= G.h_outer(k)-1e-15)
    assert G.h_outer(0.) == pytest.approx(6.)


def test_b_density(G):
    closed = G.f_both(.30)
    quad = float(G.fpass_faces(G.step_geometry("M", x=1e9))[-1])
    assert abs(closed-quad) < 1e-7
    for x, ref in ((113/30, .0204963), (5.25, .0210230), (6., .0211142)):
        v = float(G.fpass_faces(G.step_geometry("M", x=x))[-1])
        assert abs(v/ref-1) < 2e-4, (x, v)
    # the T face holds one full central density with both streams in the zero-transmission limit
    fT = float(G.fpass_faces(G.step_geometry("M", x=1e9))[0])
    assert fT == pytest.approx(1., abs=1e-6)


def test_layer_crosscheck(G):
    c = G.layer_crosscheck()
    for key, ref in (("theta_c", .174), ("D_theta", .054), ("ell", .023), ("two_pass_rms", .00074)):
        assert c[key] == pytest.approx(ref, rel=.03), key


def test_rates_and_times(G):
    assert G.nu_entry("D") == pytest.approx(637.76, rel=2e-4)
    assert G.nu_entry("T") == pytest.approx(521.15, rel=2e-4)
    assert G.tau0("D") == pytest.approx(.0815, rel=3e-3)
    assert G.tau0("T") == pytest.approx(.0997, rel=3e-3)
    # flat limit: f_tr = .075 p at 10 ms over a 6 m plateau at r = .30
    assert G.L_C*G.TAU_PUMP/(2*6/.30) == pytest.approx(.075)


def test_tables_identity(P, G):
    """C'/2 + (C - B)/u = -q^2 u C for each test/bath pair, and C(0) = B(0) = 4 q / (3 sqrt(pi))."""
    for s in G.SPECIES:
        for b in G.SPECIES:
            q2 = G.MASS[b]/G.MASS[s]
            u = np.linspace(.05, 6, 300)
            e = 1e-5
            C = P.triple(u, G.MASS[s], G.MASS[b])[:, 1]
            B = P.triple(u, G.MASS[s], G.MASS[b])[:, 2]
            dC = (P.triple(u+e, G.MASS[s], G.MASS[b])[:, 1]-P.triple(u-e, G.MASS[s], G.MASS[b])[:, 1])/(2*e)
            assert np.allclose(dC/2+(C-B)/u, -q2*u*C, rtol=1e-6, atol=1e-9)
            z = P.triple(0., G.MASS[s], G.MASS[b])[0]
            ref = 4*math.sqrt(q2)/(3*math.sqrt(math.pi))
            assert z[1] == pytest.approx(ref, rel=1e-12) and z[2] == pytest.approx(ref, rel=1e-12)
    t = P.tables()
    assert t.shape == (4, 20*1024+1, 3) and t.dtype == np.float32


def test_streams_new(P):
    every = {P.stream(pu, g, s) for pu in range(P.PURPOSES) for g in range(1000) for s in (0, 1)}
    assert len(every) == P.PURPOSES*2000
    lo, hi = min(every), max(every)
    assert lo >= 2_980_000 and hi < 2_990_000
    # earlier namespaces: T-271/T-274 below 300; T-276 2,760,000-2,763,999; T-279 2,790,000-2,803,001;
    # T-286 2,860,000-2,874,001; T-287 2,870,000-2,886,999 and 3,770,000-3,781,024; T-291 2,910,000-2,910,999
    used = [(0, 300), (2_760_000, 2_764_000), (2_790_000, 2_803_002), (2_860_000, 2_887_000),
            (2_910_000, 2_911_000), (3_770_000, 3_781_025)]
    assert not any(a <= lo < b or a <= hi < b or (lo <= a and hi >= b) for a, b in used)
    with pytest.raises(ValueError):
        P.stream(5, 0, 0)
    with pytest.raises(ValueError):
        P.stream(0, 1000, 0)


def test_strata(P):
    lo, w, hi, mass = P.strata_arrays()
    assert len(lo) == 65536
    assert mass.sum() == pytest.approx(1., abs=1e-12)
    assert np.all(hi > lo)


def test_field_transfer_kappa(G):
    """Section 5 transfer: at fixed physical fields and a 25 T choke, kappa = R_T k is invariant. With
    r' = r 5 / B0' and k' = w eta / R_T', every r'k' equals r k, the throat test y - R_T' k' equals y - 5 k, flight
    times are identical, nu_j and V'_m both scale with B0'/5 (trapped-density map unchanged), so
    p(B0') = p(5 T) B0' / 5 T."""
    import t298_gates as GT
    geom = G.full_geometry("M")
    rng = np.random.default_rng(3)
    w = rng.exponential(1.5, 400)+.1
    eta = rng.random(400)
    for B0 in (4., 3.):
        tr = G.transfer(B0)
        Rt = tr["R_T"]
        k5 = w*eta/5.
        kB = w*eta/Rt
        rB = geom.r*5./B0
        assert np.allclose(np.outer(rB, kB), np.outer(geom.r, k5), rtol=1e-14, atol=0)
        assert np.allclose(w-Rt*kB, w-5*k5, rtol=1e-14, atol=1e-15)
        gB = G.Geometry(name="B", z=geom.z, r=rB, phi=geom.phi, r_x=geom.r_x*5/B0, phi_x=geom.phi_x,
                        kick=geom.kick, bin_of=geom.bin_of, nbins=geom.nbins, Vp=geom.Vp*B0/5, full=True,
                        p_face=geom.p_face, b_face=geom.b_face, L=geom.L)
        for i in range(0, 400, 20):
            f1, t1 = GT.host_flight(geom, float(w[i]), float(k5[i]))
            f2, t2 = GT.host_flight(gB, float(w[i]), float(kB[i]))
            assert f1 == f2
            assert t2 == pytest.approx(t1, rel=1e-6)
        for s in G.SPECIES:
            assert G.nu_entry(s, r_t=Rt)/G.nu_entry(s) == pytest.approx(B0/5, rel=1e-14)
            assert (G.nu_entry(s, r_t=Rt)/(geom.Vp*B0/5)) == pytest.approx(G.nu_entry(s)/geom.Vp, rel=1e-14)
        assert tr["p_scale"] == pytest.approx(B0/5)
