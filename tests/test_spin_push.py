"""Gates for scripts/spin_push.py (T-331 "T-001 before production" and "Orbits" rows of notes/t329 section 5).

Warp CPU device, FP64.  Each test names the acceptance it checks.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
import warp as wp
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import spin_push as SP  # noqa: E402

wp.init()
DEV = "cpu"


# ---------------------------------------------------------------- test fields

@wp.func
def uniform_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    return wp.vec3d(p[0], p[1], p[2])


@wp.func
def rf_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    # B0 z plus a circular field B1 rotating at angular frequency p[2] (signed)
    return wp.vec3d(p[1]*wp.cos(p[2]*t), p[1]*wp.sin(p[2]*t), p[0])


@wp.func
def sweep_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    # B = (Bmin, 0, Bdot t), uniform in space
    return wp.vec3d(p[0], wp.float64(0.0), p[1]*t)


@wp.func
def line_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    # divergence-free linear field G (x, 0, -z); a straight passage along z at x = b sees (G b, 0, -G z)
    return wp.vec3d(p[0]*x[0], wp.float64(0.0), -p[0]*x[2])


@wp.func
def hill_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    b0 = p[0]
    a2 = p[1]*p[1]
    c2 = p[2]*p[2]
    r2 = x[0]*x[0]+x[1]*x[1]
    return wp.vec3d(-b0*x[0]*x[2]/c2, -b0*x[1]*x[2]/c2, b0*(wp.float64(2.0)*r2/a2+x[2]*x[2]/c2-wp.float64(1.0)))


@wp.func
def hill_inside(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    h = (x[0]*x[0]+x[1]*x[1])/(p[1]*p[1])+x[2]*x[2]/(p[2]*p[2])
    if h >= wp.float64(1.0):
        return int(0)
    return int(1)


def hill_np(x, b0=3., a=1., c=5.):
    X, Y, Z = x[..., 0], x[..., 1], x[..., 2]
    return b0*np.stack([-X*Z/c**2, -Y*Z/c**2, 2*(X*X+Y*Y)/a**2+Z*Z/c**2-1], -1)


def hill_psi(x, b0=3., a=1., c=5.):
    r2 = x[..., 0]**2+x[..., 1]**2
    return b0*r2*(r2/a**2+x[..., 2]**2/c**2-1)/2


U = SP.Pusher(uniform_b)
RF = SP.Pusher(rf_b)
SW = SP.Pusher(sweep_b)
LN = SP.Pusher(line_b)
HILL = SP.Pusher(hill_b, inside=hill_inside)


def spins(st, s0):
    return SP.rotate(st.q.numpy(), s0)


# ---------------------------------------------------------------- T-001 rows

@pytest.mark.parametrize("sp", ["D", "T"])
def test_uniform_phase_million_periods(sp):
    """Accumulated spin phase error < 1e-4 rad over 1e6 Larmor periods against the FP64 reference."""
    B = 3.
    g = SP.SPECIES[sp][1]
    period = 2*math.pi/(g*B)
    dt = period/7.318         # noncommensurate step
    n = int(round(1e6*7.318))
    st = U.state_raw(np.zeros((1, 3)), np.zeros((1, 3)), [0.], [g], params=(0., 0., B), device=DEV)
    U.advance(st, dt, n, chunk=1 << 20)
    s = spins(st, np.array([[1., 0., 0.]]))[0]
    phi = math.atan2(s[1], s[0])
    # dS/dt = g S x B with B along +z rotates S by -g B t about z
    ref = math.fmod(-(g*B*dt)*n, 2*math.pi)
    err = (phi-ref+math.pi) % (2*math.pi)-math.pi
    assert abs(err) < 1e-4, err
    assert abs(np.linalg.norm(st.q.numpy()[0])-1) < 1e-9


@pytest.mark.parametrize("sp", ["D", "T"])
def test_resonant_rf_pi_pulse(sp):
    """Circular resonant RF pi pulse: vector projection -1 within 0.001."""
    g = SP.SPECIES[sp][1]
    B0, B1 = .1, 1e-4
    w = -g*B0                 # co-rotating with the spin precession
    tpi = math.pi/(g*B1)
    n = 40*int(math.ceil(tpi*g*B0/(2*math.pi)))
    st = RF.state_raw(np.zeros((1, 3)), np.zeros((1, 3)), [0.], [g], params=(B0, B1, w), device=DEV)
    RF.advance(st, tpi/n, n, chunk=1 << 20)
    s = spins(st, np.array([[0., 0., 1.]]))[0]
    assert abs(s[2]+1) < 1e-3, s


def sweep_projection(pusher, g, bmin, bdot, span=2e4, per=200, raw_x=None, v=None, line=False):
    """Final projection on the final field for a spin prepared along the initial field.  Time steps grow
    geometrically away from the crossing (dt = tau/per inside 20 tau, doubling each octave)."""
    tau = bmin/bdot
    t_end = span*tau
    edges = [20*tau]
    while edges[-1] < t_end:
        edges.append(min(2*edges[-1], t_end))
    if line:
        G = bdot/v
        b = bmin/G
        x0 = np.array([[b, 0., -v*t_end]])
        vel = np.array([[0., 0., v]])
        params = (G,)
        b_start = np.array([G*b, 0., G*v*t_end])
        b_final = np.array([G*b, 0., -G*v*t_end])
    else:
        x0 = np.zeros((1, 3))
        vel = np.zeros((1, 3))
        params = (bmin, bdot)
        b_start = np.array([bmin, 0., -bdot*t_end])
        b_final = np.array([bmin, 0., bdot*t_end])
    st = pusher.state_raw(x0, vel, [0.], [g], params=params, device=DEV)
    # segments: [-t_end, -20 tau] coarse to fine, [-20 tau, 20 tau] fine, then back out
    t = -t_end
    segs = []
    for k in range(len(edges)-1, 0, -1):
        segs.append((edges[k]-edges[k-1], tau/per*2**k))
    segs.append((2*edges[0], tau/per))
    for k in range(1, len(edges)):
        segs.append((edges[k]-edges[k-1], tau/per*2**k))
    for length, dt0 in segs:
        m = max(1, int(math.ceil(length/dt0)))
        dt = length/m
        # each segment restarts the step count so that t = t0 + dt*(j + 1/2)
        st.nstep.assign(np.zeros(1, np.int32))
        pusher.advance(st, dt, m, t0=t, chunk=1 << 20)
        t += length
    s0 = b_start/np.linalg.norm(b_start)
    s = spins(st, s0[None])[0]
    return float(s @ (b_final/np.linalg.norm(b_final)))


@pytest.mark.parametrize("p", [.1, .25, .5, .75, .9])
def test_landau_zener(p):
    """Linear sweep: T flip probability and D sublevels (p^2, 2p(1-p), (1-p)^2) each within 1% relative, at the
    base resolution and after doubling the endpoint distance and halving the step."""
    bmin = 1e-3
    for sp in ("D", "T"):
        g = SP.SPECIES[sp][1]
        bdot = math.pi*g*bmin**2/(2*math.log(1/p))
        for span, per in ((2e4, 200), (4e4, 400)):
            P = sweep_projection(SW, g, bmin, bdot, span=span, per=per)
            flip = (1-P)/2
            if sp == "T":
                assert abs(flip/p-1) < .01, (sp, p, span, flip)
            else:
                got = np.array([flip**2, 2*flip*(1-flip), (1-flip)**2])
                ref = np.array([p**2, 2*p*(1-p), (1-p)**2])
                assert np.all(np.abs(got/ref-1) < .01), (sp, p, span, got, ref)


def test_impact_scale_slope():
    """Straight passage at offset b through G (x, 0, -z): the p = 1/2 offset scales as G^-1/2 (slope -0.50 +- 0.05)
    over a decade of G, for both species."""
    v = 1.0e6
    for sp in ("D", "T"):
        g = SP.SPECIES[sp][1]
        Gs = np.array([1., 10**.5, 10.])
        bh = []
        for G in Gs:
            def flip(b):
                return (1-sweep_projection(LN, g, G*b, G*v, span=2e4, per=100, v=v, line=True))/2-.5
            b0 = math.sqrt(2*v*math.log(2)/(math.pi*g*G))
            lo, hi = .7*b0, 1.4*b0
            flo, fhi = flip(lo), flip(hi)
            assert flo > 0 > fhi
            for _ in range(30):
                mid = math.sqrt(lo*hi)
                fm = flip(mid)
                if fm > 0:
                    lo = mid
                else:
                    hi = mid
                if hi/lo-1 < 1e-4:
                    break
            bh.append(math.sqrt(lo*hi))
        slope = np.polyfit(np.log(Gs), np.log(bh), 1)[0]
        assert abs(slope+.5) < .05, (sp, slope, bh)


# ---------------------------------------------------------------- Orbits row (3 T Hill, a 1 m, c 5 m)

def hill_sample(n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        x = rng.uniform([-1, -1, -5], [1, 1, 5])
        if (x[0]**2+x[1]**2)+x[2]**2/25 < .8:
            out.append(x)
    x = np.array(out)
    sp = np.array(["D", "T"]*(n//2))
    m = np.array([SP.SPECIES[s][0] for s in sp])
    speed = np.sqrt(3*12e3*SP.E_CHARGE/m)
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    return x, d*speed[:, None], sp, m


def test_orbits_against_adaptive_reference():
    """32 short 40 ns paths against DOP853 orbit + spin integration: position within 0.1 mm, spin within 0.001 rad."""
    x, v, sp, m = hill_sample(32, 331)
    dt, n = 1e-10, 400
    st = HILL.state(x, v, sp, params=(3., 1., 5.), device=DEV)
    HILL.advance(st, dt, n)
    xf = st.x.numpy()
    rng = np.random.default_rng(7)
    s0 = rng.normal(size=(32, 3))
    s0 /= np.linalg.norm(s0, axis=1)[:, None]
    sf = SP.rotate(st.q.numpy(), s0)
    for i in range(32):
        qm, g = SP.E_CHARGE/m[i], SP.SPECIES[sp[i]][1]

        def rhs(t, y):
            b = hill_np(y[:3])
            return np.r_[y[3:6], qm*np.cross(y[3:6], b), g*np.cross(y[6:9], b)]
        sol = solve_ivp(rhs, (0, dt*n), np.r_[x[i], v[i], s0[i]], method="DOP853", rtol=1e-12, atol=1e-15)
        y = sol.y[:, -1]
        assert np.linalg.norm(y[:3]-xf[i]) < 1e-4
        c = np.clip(y[6:9] @ sf[i]/np.linalg.norm(y[6:9]), -1, 1)
        assert math.acos(c) < 1e-3


def test_orbit_invariants_and_reversal():
    """Over 1 us (10,000 steps of 0.1 ns): speed^2 error < 1e-9, quaternion norm error < 1e-9,
    max abs(dP_phi)/(m v a) < 1e-5 for surviving paths; reversing the steps returns position and spin with no hit."""
    x, v, sp, m = hill_sample(256, 332)
    st = HILL.state(x, v, sp, params=(3., 1., 5.), device=DEV)
    HILL.advance(st, 1e-10, 10000)
    xf, vf, qf, alive = st.x.numpy(), st.v.numpy(), st.q.numpy(), st.alive.numpy().astype(bool)
    assert alive.sum() > 100
    e2 = np.abs(np.sum(vf*vf, 1)/np.sum(v*v, 1)-1)
    assert e2.max() < 1e-9
    assert np.abs(np.linalg.norm(qf, axis=1)-1).max() < 1e-9
    Pphi = lambda xx, vv: m*(xx[:, 0]*vv[:, 1]-xx[:, 1]*vv[:, 0])+SP.E_CHARGE*hill_psi(xx)
    dP = np.abs(Pphi(xf, vf)-Pphi(x, v))/(m*np.linalg.norm(v, axis=1)*1.)
    assert dP[alive].max() < 1e-5
    # reverse the survivors
    k = np.nonzero(alive)[0]
    st2 = HILL.state(xf[k], vf[k], sp[k], params=(3., 1., 5.), device=DEV, spin_q=qf[k])
    HILL.advance(st2, -1e-10, 10000, t0=1e-10*10000)
    assert st2.alive.numpy().all()
    assert np.abs(st2.x.numpy()-x[k]).max() < 1e-9
    q2 = st2.q.numpy()
    assert np.abs(np.abs(q2[:, 3])-1).max() < 1e-9


def test_alignment_controls():
    """Zero field and pure parallel keep d.t = 1 (G = 1.5); independent random spins give G = 1."""
    n = 4096
    rng = np.random.default_rng(9)
    x = rng.uniform(-.1, .1, (n, 3))
    v = rng.normal(size=(n, 3))*1e6
    sp = np.array(["D", "T"]*(n//2))
    # zero field
    st = U.state(x, v, sp, params=(0., 0., 0.), device=DEV)
    U.advance(st, 1e-10, 200)
    s0 = np.tile([0., 0., 1.], (n, 1))
    s = SP.rotate(st.q.numpy(), s0)
    G0 = 1+np.mean(np.sum(s[0::2]*s[1::2], 1))/2
    # uniform parallel field, spins along it
    st = U.state(x, v, sp, params=(0., 0., 3.), device=DEV)
    U.advance(st, 1e-10, 200)
    s = SP.rotate(st.q.numpy(), s0)
    G1 = 1+np.mean(np.sum(s[0::2]*s[1::2], 1))/2
    # random independent spins
    r = rng.normal(size=(n, 3))
    r /= np.linalg.norm(r, axis=1)[:, None]
    s = SP.rotate(st.q.numpy(), r)
    G2 = 1+np.mean(np.sum(s[0::2]*s[1::2], 1))/2
    assert abs(G0-1.5) < 1e-12 and abs(G1-1.5) < 1e-12 and abs(G2-1) < 3*.5/math.sqrt(3*n/2)


def test_midplane_sz_exact():
    """Hill midplane (z = v_z = 0): B stays along +-z, so S_z is conserved exactly through betatron crossings of
    B_z = 0 (notes/t330_frc_line_review.md section 4).  S_z drift < 1e-9 over 20 us for D and T."""
    x = np.array([[1/math.sqrt(2)+.04, 0., 0.], [1/math.sqrt(2)-.03, .01, 0.]])
    v = np.array([[1.07e6, 2.0e5, 0.], [-.88e6, 1.5e5, 0.]])
    st = HILL.state(x, v, np.array(["D", "T"]), params=(3., 1., 5.), device=DEV)
    HILL.advance(st, 1e-10, 200000, chunk=1 << 17)
    assert st.alive.numpy().all()
    assert np.all(st.flips.numpy() > 0)
    assert np.all(st.x.numpy()[:, 2] == 0.)
    s = SP.rotate(st.q.numpy(), np.tile([0., 0., 1.], (2, 1)))
    assert np.abs(s[:, 2]-1).max() < 1e-9
