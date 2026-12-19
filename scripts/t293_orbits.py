"""T-293. Guiding-centre orbit pilot in the prescribed figure-eight tube (notes/t288_figure_eight.md sections 6.2-6.4).

FP64 state y = (s, X1, X2), v_par, M = v_perp^2/(2|B|) (magnetic moment per mass). Static first-order guiding-centre
equations of section 6.2 in the T-292 coordinates, RK4 at fixed time step v0 dt = 0.20, 0.10, 0.05 m. Field quantities
(g3, |B|, unit-field covector l_i, physical |x|) come from the section 2.2 map evaluated on device from a periodic
Hermite table of the axis functions b, b', b'', b''', kappa_1, kappa_2, kappa_1', kappa_2' (with their s-derivatives
as Hermite slopes); their derivatives in (s, X) are central differences of the analytic map. The kernel knows nothing
else about the figure-eight: any closed axis given as such a table (plus region and kind tags per node) can be traced.

Collisions: Lorentz pitch scattering at fixed local kinetic energy, rotation angle delta with two tangent-plane
Gaussian components of variance nu dt (section 6.2), Philox4x32-10 counters (particle, fine step, stream, sub-draw).
A coarse step uses the sum of the fine-step Gaussians over the steps it spans, so the three resolutions share noise.
The gyrocentre shift at a scattering event is omitted (recorded approximation).

Modes (Rule W launcher, GPU slot): gates, time, run, score.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t292_geometry as g2  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402
from t271_paths import philox, uniform, verify_rng, coefficients, RES  # noqa: E402

HERE = Path(__file__).resolve()
NOTE = ROOT/"notes/t288_figure_eight.md"
OUT = ROOT/"findings/t293_orbits.json"
CACHE = ROOT/"logs/t293"
BACKUP = MIRROR/"t293"
DEVICE = "cuda:0"

STREAM0 = 2930000            # T-293 range 2,930,000 - 2,939,999 (disjoint from T-271..T-291)
N_PK = 2.44e20               # section 2.3
TAU0_5E19 = {"D": .0815, "T": .0997}   # T-271 analysis, total ion density 5e19
NU_ALPHA_PK = .15            # section 3d, s^-1 at peak density (includes electrons)
WALL = 1.0
LAM_LO, LAM_HI = .2435, .2565   # pitch-parameter band containing every |B| maximum of the connectors (T-292)
EA = {"E0": 0., "Ep": 1.e4, "Em": -1.e4}
DT_LEVELS = (.20, .10, .05)
SNAP = {"thermal": (2.5e-4, 5e-4, 1e-3, 2e-3, 5e-3), "alpha": (5e-5, 1e-4, 2e-4, 5e-4, 1e-3)}
T_END = {"D": 5e-3, "T": 5e-3, "alpha": 1e-3}
STRATA = (("A_passing", 0., .2125), ("B_near_passing", .2125, LAM_LO), ("C_band", LAM_LO, LAM_HI),
          ("D_near_trapped", LAM_HI, .2875), ("E_deep", .2875, 2.))
ALLOC = {"control": 256, "A_passing": 256, "B_near_passing": 384, "C_band": 512, "D_near_trapped": 384, "E_deep": 256}

vec8d = wp.types.vector(length=8, dtype=wp.float64)
EVN, CNTN, KICKN, CONNN = 11, 8, 9, 4


# ---------------------------------------------------------------- species

def species(name):
    m, z, e = g2.SPECIES[name]
    mass = m*g2.AMU
    v = math.sqrt(2*e*1e3*g2.QE/mass)
    qm = z*g2.QE/mass
    if name == "alpha":
        nu = NU_ALPHA_PK
        b = None
    else:
        b = float(coefficients(name)[RES, 2])
        nu = b*(N_PK/5e19)/TAU0_5E19[name]
    return dict(name=name, mass=mass, v=v, qm=qm, rho_L=v/(qm*g2.BL), nu_pk=nu, b_perp_u1=b)


# ---------------------------------------------------------------- tables

def table_from_axis(axis_fn, total, ds=.01, region_fn=None, kind_fn=None):
    """Hermite table of the eight axis channels on a periodic grid; region and kind tags per node."""
    n = int(round(total/ds))
    ds = total/n
    s = np.arange(n+1)*ds
    a = axis_fn(s)
    val = np.stack([a["b"], a["b1"], a["b2"], a["b3"], a["k1"], a["k2"], a["k1p"], a["k2p"]], 1)
    der = np.stack([a["b1"], a["b2"], a["b3"], a["b4"], a["k1p"], a["k2p"], a["k1pp"], a["k2pp"]], 1)
    reg = region_fn(s) if region_fn else np.zeros(n+1, np.int32)
    kind = kind_fn(s, a) if kind_fn else np.where(np.hypot(a["k1"], a["k2"]) > 0, 2, np.where(a["b1"] != 0, 1, 0))
    return dict(val=val, der=der, n=n, ds=ds, total=float(total), reg=reg.astype(np.int32),
                kind=np.asarray(kind).astype(np.int32))


def fig8_table(ds=.01):
    geo = g2.geometry()
    segs = geo["segs"]
    tot = geo["total"]

    def region(s):
        _, idx = g2.locate(s)
        names = np.array([sg["name"] for sg in segs])[idx]
        out = np.zeros(len(s), np.int32)
        out[np.isin(names, ("ramp_R1", "S_R1", "arc_R", "S_R2", "ramp_R2"))] = 1
        out[np.isin(names, ("ramp_L1", "S_L1", "arc_L", "S_L2", "ramp_L2"))] = 2
        return out

    def kind(s, a):
        _, idx = g2.locate(s)
        kinds = np.array([sg["kind"] for sg in segs])[idx]
        return np.where(np.isin(kinds, ("S", "arc")), 2, np.where(np.isin(kinds, ("ramp_up", "ramp_dn")), 1, 0))
    t = table_from_axis(g2.axis, tot, ds, region, kind)
    conn_len = [0.]
    for side in ("R", "L"):
        names = [f"ramp_{side}1", f"S_{side}1", f"arc_{side}", f"S_{side}2", f"ramp_{side}2"]
        conn_len.append(sum(sg["L"] for sg in segs if sg["name"] in names))
    t["conn_len"] = np.array(conn_len)
    return t


def synthetic_axis(total, b0, blocks):
    """Constant b0, kappa_1 from smoothed blocks (start, end, amplitude) on [0, total), kappa_2 = 0."""
    def fn(s):
        s = np.mod(np.asarray(s, float), total)
        z = np.zeros_like(s)
        out = {k: z.copy() for k in g2.AXIS_KEYS}
        out["b"] = np.full_like(s, b0)
        for key, order in (("k1", 0), ("k1p", 1), ("k1pp", 2), ("k1ppp", 3)):
            out[key] = g2.pattern(s, blocks, order)
        return out
    return fn


def synthetic_table(total, b0, blocks, ds=.01):
    t = table_from_axis(synthetic_axis(total, b0, blocks), total, ds)
    t["conn_len"] = np.array([0., 1e9, 1e9])
    return t


# ---------------------------------------------------------------- device field

@wp.func
def axis8(tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64), n: int, ds: wp.float64,
          total: wp.float64, s: wp.float64):
    sm = s-total*wp.floor(s/total)
    i = int(sm/ds)
    if i > n-1:
        i = n-1
    if i < 0:
        i = 0
    t = (sm-wp.float64(i)*ds)/ds
    t2 = t*t
    t3 = t2*t
    h00 = wp.float64(2.0)*t3-wp.float64(3.0)*t2+wp.float64(1.0)
    h10 = t3-wp.float64(2.0)*t2+t
    h01 = wp.float64(3.0)*t2-wp.float64(2.0)*t3
    h11 = t3-t2
    out = vec8d()
    for c in range(8):
        out[c] = h00*tv[i, c]+h10*ds*td[i, c]+h01*tv[i+1, c]+h11*ds*td[i+1, c]
    return out


@wp.func
def fld(a: vec8d, X1: wp.float64, X2: wp.float64):
    """Section 2.2 map: (g3, |B|/B_L, l_s, l_1, l_2, |x|, h, D)."""
    one = wp.float64(1.0)
    q = wp.float64(0.25)
    e8 = wp.float64(0.125)
    two = wp.float64(2.0)
    b = a[0]
    b1 = a[1]
    b2 = a[2]
    b3 = a[3]
    k1 = a[4]
    k2 = a[5]
    k1p = a[6]
    k2p = a[7]
    rb = wp.sqrt(b)
    U1 = X1/rb
    U2 = X2/rb
    w = k1*U1+k2*U2
    u2 = U1*U1+U2*U2
    c = wp.float64(0.046875)*(k1*k1+k2*k2)+b2/(wp.float64(16.0)*b)
    cs = wp.float64(0.09375)*(k1*k1p+k2*k2p)+(b3/b-b2*b1/(b*b))/wp.float64(16.0)
    f = one-w*q+c*u2
    x1 = U1*f-k1*u2*e8
    x2 = U2*f-k2*u2*e8
    M11 = f+U1*(-k1*q+two*c*U1)-k1*U1*q
    M12 = U1*(-k2*q+two*c*U2)-k1*U2*q
    M21 = U2*(-k1*q+two*c*U1)-k2*U1*q
    M22 = f+U2*(-k2*q+two*c*U2)-k2*U2*q
    gg = -b1/(two*b)
    Us1 = gg*U1
    Us2 = gg*U2
    ukp = U1*k1p+U2*k2p
    xs1 = M11*Us1+M12*Us2-U1*ukp*q-k1p*u2*e8+u2*U1*cs
    xs2 = M21*Us1+M22*Us2-U2*ukp*q-k2p*u2*e8+u2*U2*cs
    J11 = M11/rb
    J12 = M12/rb
    J21 = M21/rb
    J22 = M22/rb
    D = J11*J22-J12*J21
    h = one-(k1*x1+k2*x2)
    G = wp.sqrt(h*h+xs1*xs1+xs2*xs2)
    g3 = h*D
    out = vec8d()
    out[0] = g3
    out[1] = G/g3
    out[2] = G
    out[3] = (xs1*J11+xs2*J21)/G
    out[4] = (xs1*J12+xs2*J22)/G
    out[5] = wp.sqrt(x1*x1+x2*x2)
    out[6] = h
    out[7] = D
    return out


@wp.func
def phi(r: wp.float64, Ea: wp.float64, a: wp.float64):
    """Phi = -Ea r^2/(2a) inside, continued with constant radial field -Ea (r - a/2) outside (C1)."""
    if r <= a:
        return -Ea*r*r/(wp.float64(2.0)*a)
    return -Ea*(r-a*wp.float64(0.5))


@wp.func
def rhs(y: wp.vec3d, vp: wp.float64, M: wp.float64, tv: wp.array2d(dtype=wp.float64),
        td: wp.array2d(dtype=wp.float64), n: int, ds: wp.float64, total: wp.float64, BL: wp.float64,
        qm: wp.float64, Ea: wp.float64, a: wp.float64, hs: wp.float64, hX: wp.float64):
    two = wp.float64(2.0)
    s = y[0]
    X1 = y[1]
    X2 = y[2]
    a0 = axis8(tv, td, n, ds, total, s)
    F0 = fld(a0, X1, X2)
    asp = axis8(tv, td, n, ds, total, s+hs)
    asm = axis8(tv, td, n, ds, total, s-hs)
    Ds = (fld(asp, X1, X2)-fld(asm, X1, X2))/(two*hs)
    D1 = (fld(a0, X1+hX, X2)-fld(a0, X1-hX, X2))/(two*hX)
    D2 = (fld(a0, X1, X2+hX)-fld(a0, X1, X2-hX))/(two*hX)
    r = wp.sqrt(X1*X1+X2*X2)
    dp1 = wp.float64(0.0)
    dp2 = wp.float64(0.0)
    if Ea != wp.float64(0.0):
        if r <= a:
            dp1 = -Ea*X1/a
            dp2 = -Ea*X2/a
        else:
            dp1 = -Ea*X1/r
            dp2 = -Ea*X2/r
    dUs = M*BL*Ds[1]
    dU1 = M*BL*D1[1]+qm*dp1
    dU2 = M*BL*D2[1]+qm*dp2
    g3 = F0[0]
    ls = F0[2]
    l1 = F0[3]
    l2 = F0[4]
    cs_ = D1[4]-D2[3]
    c1_ = D2[2]-Ds[4]
    c2_ = Ds[3]-D1[2]
    k = vp/qm
    Bss = (BL+k*cs_)/g3
    Bs1 = k*c1_/g3
    Bs2 = k*c2_/g3
    Bpar = ls*Bss+l1*Bs1+l2*Bs2
    xs_ = l1*dU2-l2*dU1
    x1_ = l2*dUs-ls*dU2
    x2_ = ls*dU1-l1*dUs
    den = qm*g3
    yd = wp.vec3d((vp*Bss+xs_/den)/Bpar, (vp*Bs1+x1_/den)/Bpar, (vp*Bs2+x2_/den)/Bpar)
    vd = -(Bss*dUs+Bs1*dU1+Bs2*dU2)/Bpar
    return yd, vd, Bpar/(BL*F0[1])


@wp.kernel
def field_probe(pts: wp.array2d(dtype=wp.float64), out: wp.array2d(dtype=wp.float64),
                tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64), n: int, ds: wp.float64,
                total: wp.float64):
    i = wp.tid()
    F = fld(axis8(tv, td, n, ds, total, pts[i, 0]), pts[i, 1], pts[i, 2])
    for c in range(8):
        out[i, c] = F[c]


@wp.kernel
def push(st: wp.array2d(dtype=wp.float64), tt: wp.array(dtype=wp.float64), status: wp.array(dtype=int),
         ev: wp.array2d(dtype=wp.float64), cnt: wp.array2d(dtype=int), kick: wp.array2d(dtype=wp.float64),
         conn: wp.array2d(dtype=wp.float64), snap: wp.array2d(dtype=wp.float64), snapk: wp.array(dtype=int),
         lim: wp.array2d(dtype=wp.float64), tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64),
         reg: wp.array(dtype=int), kind: wp.array(dtype=int), conn_len: wp.array(dtype=wp.float64), n: int,
         ds: wp.float64, total: wp.float64, snap_t: wp.array(dtype=wp.float64), nsnap: int, BL: wp.float64,
         qm: wp.float64, Ea: wp.float64, a: wp.float64, hs: wp.float64, hX: wp.float64, dt: wp.float64,
         nu_pk: wp.float64, nu_mode: int, xi_exit: wp.float64, lam_lo: wp.float64, lam_hi: wp.float64,
         wall: wp.float64, stream: int, fac: int, j0: int, nst: int):
    i = wp.tid()
    if status[i] != 0:
        return
    zero = wp.float64(0.0)
    one = wp.float64(1.0)
    half = wp.float64(0.5)
    two = wp.float64(2.0)
    s = st[i, 0]
    X1 = st[i, 1]
    X2 = st[i, 2]
    vp = st[i, 3]
    M = st[i, 4]
    t = tt[i]
    E0 = lim[i, 0]
    F = fld(axis8(tv, td, n, ds, total, s), X1, X2)
    r = wp.sqrt(X1*X1+X2*X2)
    xa = F[5]
    env = xa+wp.sqrt(two*M*BL*F[1])/(qm*BL*F[1])
    for jj in range(nst):
        j = j0+jj
        y = wp.vec3d(s, X1, X2)
        k1y, k1v, br = rhs(y, vp, M, tv, td, n, ds, total, BL, qm, Ea, a, hs, hX)
        k2y, k2v, b2 = rhs(y+k1y*(dt*half), vp+k1v*(dt*half), M, tv, td, n, ds, total, BL, qm, Ea, a, hs, hX)
        k3y, k3v, b3 = rhs(y+k2y*(dt*half), vp+k2v*(dt*half), M, tv, td, n, ds, total, BL, qm, Ea, a, hs, hX)
        k4y, k4v, b4 = rhs(y+k3y*dt, vp+k3v*dt, M, tv, td, n, ds, total, BL, qm, Ea, a, hs, hX)
        dev = wp.abs(br-one)
        if dev > ev[i, 7]:
            ev[i, 7] = dev
        if dev > wp.float64(0.1):
            cnt[i, 7] = cnt[i, 7]+1
        yn = y+(k1y+k2y*two+k3y*two+k4y)*(dt/wp.float64(6.0))
        vn = vp+(k1v+k2v*two+k3v*two+k4v)*(dt/wp.float64(6.0))
        tn = t+dt
        Fn = fld(axis8(tv, td, n, ds, total, yn[0]), yn[1], yn[2])
        if not (Fn[0] > zero) or not (Fn[1] > zero):
            status[i] = 2
            break
        rn = wp.sqrt(yn[1]*yn[1]+yn[2]*yn[2])
        xan = Fn[5]
        envn = xan+wp.sqrt(two*M*BL*Fn[1])/(qm*BL*Fn[1])
        # surface 1: |X| = a, first crossing and number of crossings
        ins0 = 0
        ins1 = 0
        if r < a:
            ins0 = 1
        if rn < a:
            ins1 = 1
        if ins0 != ins1:
            cnt[i, 5] = cnt[i, 5]+1
            if ev[i, 0] < zero:
                ev[i, 0] = t+dt*(a-r)/(rn-r)
        if rn > ev[i, 8]:
            ev[i, 8] = rn
        # surface 2: gyro-envelope and centre at the physical 1 m tube
        if ev[i, 1] < zero and envn >= wall:
            ev[i, 1] = t+dt*(wall-env)/(envn-env)
        if xan >= wall:
            ev[i, 2] = t+dt*(wall-xa)/(xan-xa)
            status[i] = 1
        # turning points, by region kind
        smn = yn[0]-total*wp.floor(yn[0]/total)
        node = int(smn/ds+half)
        if node > n:
            node = n
        if vp*vn < zero:
            kd = kind[node]
            if kd == 1:
                cnt[i, 0] = cnt[i, 0]+1
            if kd == 2:
                cnt[i, 1] = cnt[i, 1]+1
        # connector transits and interrupted visits
        rg = reg[node]
        rp = int(conn[i, 0])
        if rg != rp:
            if rp > 0:
                dsv = yn[0]-conn[i, 1]
                r_in = wp.sqrt(conn[i, 2]*conn[i, 2]+conn[i, 3]*conn[i, 3])
                dr = rn-r_in
                if wp.abs(dsv) > half*conn_len[rp]:
                    cnt[i, 1+rp] = cnt[i, 1+rp]+1
                    if kick[i, 0] > zero:
                        kick[i, 3] = kick[i, 3]+dr*kick[i, 4]
                    kick[i, 0] = kick[i, 0]+one
                    kick[i, 1] = kick[i, 1]+dr
                    kick[i, 2] = kick[i, 2]+dr*dr
                    kick[i, 4] = dr
                    d1 = yn[1]-conn[i, 2]
                    d2 = yn[2]-conn[i, 3]
                    kick[i, 5] = kick[i, 5]+d1*d1+d2*d2
                else:
                    cnt[i, 4] = cnt[i, 4]+1
                    kick[i, 6] = kick[i, 6]+one
                    kick[i, 7] = kick[i, 7]+dr
                    kick[i, 8] = kick[i, 8]+dr*dr
            if rg > 0:
                conn[i, 1] = yn[0]
                conn[i, 2] = yn[1]
                conn[i, 3] = yn[2]
            conn[i, 0] = wp.float64(rg)
        # launch-region exit (state recorded at the exit)
        if ev[i, 4] < zero and (yn[0] < lim[i, 1] or yn[0] > lim[i, 2]):
            edge = lim[i, 2]
            if yn[0] < lim[i, 1]:
                edge = lim[i, 1]
            fr = (edge-s)/(yn[0]-s)
            ev[i, 4] = t+dt*fr
            ev[i, 9] = X1+(yn[1]-X1)*fr
            ev[i, 10] = X2+(yn[2]-X2)*fr
        s = yn[0]
        X1 = yn[1]
        X2 = yn[2]
        vp = vn
        t = tn
        r = rn
        xa = xan
        env = envn
        # pitch-angle scattering at fixed local kinetic energy
        vk2 = vp*vp+two*M*BL*Fn[1]
        v = wp.sqrt(vk2)
        xi = vp/v
        if nu_pk > zero:
            nu = nu_pk
            if nu_mode == 0:
                if r < a:
                    sf = r*r/(a*a)
                    nu = nu_pk*(one-sf*sf)
                else:
                    nu = zero
            if nu > zero:
                g1 = float(0.0)
                g2 = float(0.0)
                for qq in range(fac):
                    u0, u1, u2, u3 = philox(i, j*fac+qq, stream, 0)
                    rad = wp.sqrt(-2.0*wp.log(uniform(u0)))
                    ph = 6.283185307179586*uniform(u1)
                    g1 = g1+rad*wp.cos(ph)
                    g2 = g2+rad*wp.sin(ph)
                sc = one/wp.sqrt(wp.float64(fac))
                G1 = wp.float64(g1)*sc
                G2 = wp.float64(g2)*sc
                gn = wp.sqrt(G1*G1+G2*G2)
                if gn > zero:
                    dl = wp.sqrt(nu*dt)*gn
                    cz = G1/gn
                    st_ = one-xi*xi
                    if st_ < zero:
                        st_ = zero
                    xin = xi*wp.cos(dl)+wp.sqrt(st_)*wp.sin(dl)*cz
                    if xin > one:
                        xin = one
                    if xin < -one:
                        xin = -one
                    vp = v*xin
                    M = vk2*(one-xin*xin)/(two*BL*Fn[1])
                    xi = xin
        if ev[i, 5] < zero and wp.abs(xi) >= xi_exit:
            ev[i, 5] = t
        lam = (one-xi*xi)/Fn[1]
        cl = 0
        if lam >= lam_lo:
            cl = 1
        if lam >= lam_hi:
            cl = 2
        if cl != int(lim[i, 3]):
            if ev[i, 3] < zero:
                ev[i, 3] = t
            cnt[i, 6] = cnt[i, 6]+1
            lim[i, 3] = wp.float64(cl)
        E = half*vp*vp+M*BL*Fn[1]+qm*phi(r, Ea, a)
        de = wp.abs(E-E0)/E0
        if de > ev[i, 6]:
            ev[i, 6] = de
        k = snapk[i]
        while k < nsnap and t >= snap_t[k]:
            snap[i, 3*k] = r
            snap[i, 3*k+1] = X1
            snap[i, 3*k+2] = X2
            k = k+1
        snapk[i] = k
        if status[i] != 0:
            break
    st[i, 0] = s
    st[i, 1] = X1
    st[i, 2] = X2
    st[i, 3] = vp
    st[i, 4] = M
    tt[i] = t


# ---------------------------------------------------------------- host driver

class Tracer:
    """One batch of guiding centres on one table: launch, advance in chunks, read back."""

    def __init__(self, table, sp, starts, a, Ea=0., dt_m=.2, nu_on=True, nu_mode=0, nu_pk=None, stream=0,
                 fine_m=.05, snap_t=(), xi_exit=2., s_lim=None, hs=2e-5, hX=2e-5, device=DEVICE):
        self.table, self.sp, self.dev = table, sp, device
        self.a = float(a)
        self.Ea = float(Ea)
        self.dt = dt_m/sp["v"]
        self.fac = int(round(dt_m/fine_m))
        if abs(self.fac*fine_m-dt_m) > 1e-12:
            raise ValueError("dt must be a multiple of the fine step")
        self.nu_pk = (sp["nu_pk"] if nu_pk is None else nu_pk) if nu_on else 0.
        self.nu_mode, self.stream, self.xi_exit = nu_mode, int(stream), float(xi_exit)
        self.hs, self.hX = hs, hX
        st = np.asarray(starts, float).reshape(-1, 5)
        self.n = len(st)
        self.snap_t = np.asarray(snap_t, float)
        beta = self.beta(st[:, 0], st[:, 1], st[:, 2])
        r = np.hypot(st[:, 1], st[:, 2])
        E0 = .5*st[:, 3]**2+st[:, 4]*g2.BL*beta+sp["qm"]*self.phi(r)
        lim = np.zeros((self.n, 4))
        lim[:, 0] = E0
        lim[:, 1], lim[:, 2] = (-1e300, 1e300) if s_lim is None else (np.asarray(s_lim[0]), np.asarray(s_lim[1]))
        lam = 2*st[:, 4]*g2.BL/(st[:, 3]**2+2*st[:, 4]*g2.BL*beta)
        cls0 = (lam >= LAM_LO).astype(int)+(lam >= LAM_HI).astype(int)
        lim[:, 3] = cls0
        self.cls0 = cls0
        ev = -np.ones((self.n, EVN))
        ev[:, 6:9] = 0.
        cnt = np.zeros((self.n, CNTN), np.int32)
        nodes = np.clip(np.rint(np.mod(st[:, 0], table["total"])/table["ds"]).astype(int), 0, table["n"])
        conn = np.zeros((self.n, CONNN))
        conn[:, 0] = table["reg"][nodes]
        conn[:, 1:4] = st[:, :3]
        A = lambda x, dt=wp.float64: wp.array(np.ascontiguousarray(x), dtype=dt, device=device)
        self.start = st.copy()
        self.st, self.tt = A(st), A(np.zeros(self.n))
        self.status = A(np.zeros(self.n, np.int32), int)
        self.ev, self.cnt, self.kick, self.conn = A(ev), A(cnt, int), A(np.zeros((self.n, KICKN))), A(conn)
        ns = max(1, len(self.snap_t))
        self.snap = A(np.full((self.n, 3*ns), np.nan))
        self.snapk = A(np.zeros(self.n, np.int32), int)
        self.lim = A(lim)
        self.tv, self.td = A(table["val"]), A(table["der"])
        self.reg, self.kind = A(table["reg"], int), A(table["kind"], int)
        self.conn_len = A(np.asarray(table["conn_len"], float))
        self.snap_dev = A(np.r_[self.snap_t, 1e300])
        self.steps = 0

    def phi(self, r):
        a, E = self.a, self.Ea
        return np.where(r <= a, -E*r*r/(2*a), -E*(r-a/2))

    def beta(self, s, X1, X2):
        return field_host(self.table, s, X1, X2, self.dev)[:, 1]

    def advance(self, nsteps, chunk=1024, check=None):
        done = 0
        while done < nsteps:
            k = min(chunk, nsteps-done)
            wp.launch(push, dim=self.n, inputs=[
                self.st, self.tt, self.status, self.ev, self.cnt, self.kick, self.conn, self.snap, self.snapk,
                self.lim, self.tv, self.td, self.reg, self.kind, self.conn_len, self.table["n"],
                wp.float64(self.table["ds"]), wp.float64(self.table["total"]), self.snap_dev, len(self.snap_t),
                wp.float64(g2.BL), wp.float64(self.sp["qm"]), wp.float64(self.Ea), wp.float64(self.a),
                wp.float64(self.hs), wp.float64(self.hX), wp.float64(self.dt), wp.float64(self.nu_pk),
                self.nu_mode, wp.float64(self.xi_exit), wp.float64(LAM_LO), wp.float64(LAM_HI), wp.float64(WALL),
                self.stream, self.fac, self.steps, k], device=self.dev)
            self.steps += k
            done += k
            if check is not None:
                wp.synchronize_device(self.dev)
                check()
        wp.synchronize_device(self.dev)

    def read(self):
        cnt = self.cnt.numpy().copy()
        return dict(state=self.st.numpy().copy(), t=self.tt.numpy().copy(), status=self.status.numpy().copy(),
                    ev=self.ev.numpy().copy(), cnt=cnt, kick=self.kick.numpy().copy(),
                    snap=self.snap.numpy().copy(), start=self.start, cls0=self.cls0, steps=self.steps, dt=self.dt)


def field_host(table, s, X1, X2, device=DEVICE):
    pts = np.stack([np.atleast_1d(v) for v in np.broadcast_arrays(np.asarray(s, float), np.asarray(X1, float), np.asarray(X2, float))], 1)
    out = wp.zeros((len(pts), 8), dtype=wp.float64, device=device)
    wp.launch(field_probe, dim=len(pts), inputs=[wp.array(pts, dtype=wp.float64, device=device), out,
                                                 wp.array(table["val"], dtype=wp.float64, device=device),
                                                 wp.array(table["der"], dtype=wp.float64, device=device),
                                                 table["n"], wp.float64(table["ds"]), wp.float64(table["total"])],
              device=device)
    return out.numpy()


def state(table, sp, s, X1, X2, xi, device=DEVICE):
    """Rows (s, X1, X2, v_par, M) for speed v and pitch xi at the local |B|."""
    s, X1, X2, xi = (np.atleast_1d(np.asarray(v, float)) for v in np.broadcast_arrays(s, X1, X2, xi))
    beta = field_host(table, s, X1, X2, device)[:, 1]
    v = sp["v"]
    return np.stack([s, X1, X2, v*xi, v*v*(1-xi*xi)/(2*g2.BL*beta)], 1)


# ---------------------------------------------------------------- sampling

def density(r, a):
    sf = (r/a)**2
    return np.where(r < a, 1-sf*sf, 0.)


def pool(sp_name, a, n, seed):
    """Isotropic draws uniform in physical volume with weight n (D, T) or n^2 (alpha births): (s, X1, X2, xi, lam)."""
    rng = np.random.default_rng(seed)
    tot = g2.geometry()["total"]
    rows = []
    power = 2 if sp_name == "alpha" else 1
    got = 0
    while got < n:
        m = 4*n
        s = rng.uniform(0, tot, m)
        rr = a*np.sqrt(rng.uniform(0, 1, m))
        th = rng.uniform(0, 2*np.pi, m)
        X1, X2 = rr*np.cos(th), rr*np.sin(th)
        mm = g2.metric(s, X1, X2)
        w = mm["g3"]*density(rr, a)**power
        keep = rng.uniform(0, 1.1, m) < w
        if np.any(w > 1.1):
            raise ValueError("rejection bound")
        xi = rng.uniform(-1, 1, m)
        lam = (1-xi*xi)/mm["beta"]
        rows.append(np.stack([s, X1, X2, xi, lam], 1)[keep])
        got += int(keep.sum())
    return np.concatenate(rows)[:n]


def stratify(P, alloc, seed):
    """Stratum probabilities from the pool and the starts (paired signs: each start is used with +xi and -xi)."""
    rng = np.random.default_rng(seed)
    lam = P[:, 4]
    probs, starts, labels = {}, [], []
    for name, lo, hi in STRATA:
        sel = np.nonzero((lam >= lo) & (lam < hi))[0]
        probs[name] = len(sel)/len(P)
        k = alloc[name]
        pick = rng.choice(sel, size=k, replace=len(sel) < k)
        starts.append(P[pick])
        labels += [name]*k
    ctrl = rng.choice(len(P), size=alloc["control"], replace=False)
    starts.append(P[ctrl])
    labels += ["control"]*alloc["control"]
    S = np.concatenate(starts)
    return probs, S, np.array(labels)


def paired_states(table, sp, S):
    """Each start twice: +|xi| then -|xi| (partner launch), rows interleaved (2k, 2k+1)."""
    xi = np.abs(S[:, 3])
    rows = np.empty((2*len(S), 5))
    rows[0::2] = state(table, sp, S[:, 0], S[:, 1], S[:, 2], xi)
    rows[1::2] = state(table, sp, S[:, 0], S[:, 1], S[:, 2], -xi)
    return rows


def pocket_starts(table, sp, a, n, seed):
    """Section 6.4 item 5 launch: middle of the right arc, |X| = a/2 on the outer side, |xi| < 0.05."""
    rng = np.random.default_rng(seed)
    arc = [q for q in g2.geometry()["segs"] if q["name"] == "arc_R"][0]
    s = np.full(n, arc["s0"]+arc["L"]/2)
    th = rng.uniform(-np.pi/4, np.pi/4, n)
    xi = rng.uniform(-.05, .05, n)
    rows = state(table, sp, s, a/2*np.cos(th), a/2*np.sin(th), xi)
    lims = (np.full(n, arc["s0"]+g2.SIG), np.full(n, arc["s0"]+arc["L"]-g2.SIG))
    return rows, lims


# ---------------------------------------------------------------- gates (section 6.4 items 2 and 3)

def H(p):
    return (1-p/2)/math.sqrt(1-p)


def gate_collisionless(fig, a, report=print):
    out = {}
    D = species("D")
    # uniform tube
    tub = synthetic_table(100., 1., [])
    rows = state(tub, D, 10., .2, .1, .7)
    tr = Tracer(tub, D, rows, dt_m=.05, nu_on=False, a=a)
    tr.advance(2000)
    r = tr.read()
    out["uniform_tube"] = dict(dX=float(np.max(np.abs(r["state"][0, 1:3]-rows[0, 1:3]))),
                               dE=float(r["ev"][0, 6]), passed=bool(np.max(np.abs(r["state"][0, 1:3]-rows[0, 1:3])) < 1e-12
                                                                    and r["ev"][0, 6] < 1e-12))
    report("gate uniform tube")
    # single arc, reflected pair, reversal: Theta = 1 rad at d = 10 m, b = 4
    one = synthetic_table(200., 4., [(40., 50., -.1)])
    pair = synthetic_table(200., 4., [(40., 50., -.1), (100., 110., .1)])
    rows_k = []
    for ekev in (30., 3.):
        sp = dict(D)
        sp["v"] = D["v"]*math.sqrt(ekev/30.)
        sp["rho_L"] = sp["v"]/(sp["qm"]*g2.BL)
        for p in (0., .5, .9):
            xi = math.sqrt(1-p)
            for X0 in (.005, .0025):
                res = {}
                for name, tab, s0, sg in (("single", one, 20., 1.), ("pair", pair, 20., 1.), ("reverse", one, 80., -1.)):
                    path = 100. if name == "pair" else 60.
                    rw = state(tab, sp, s0, X0, 0., sg*xi)
                    tr = Tracer(tab, sp, rw, dt_m=.05*math.sqrt(ekev/30.), fine_m=.05*math.sqrt(ekev/30.),
                                nu_on=False, a=a)
                    tr.advance(int(path/(xi*.05*math.sqrt(ekev/30.)))+1)
                    st = tr.read()["state"][0]
                    res[name] = (st[1]-X0, st[2])
                pred = sp["rho_L"]*H(p)*1./2.
                k = res["single"][1]
                rows_k.append(dict(E_keV=ekev, p=p, X0=X0, kick_X2=k, predicted=pred, rel_err=abs(abs(k)/pred-1),
                                   kick_X1=res["single"][0], pair_sum_over_kick=abs(res["pair"][1])/abs(k),
                                   reverse_X2=res["reverse"][1],
                                   reverse_same_direction=bool(np.sign(res["reverse"][1]) == np.sign(k)),
                                   kick_sign=int(np.sign(k))))
        report(f"gate arc kicks {ekev} keV")
    small = [q for q in rows_k if q["E_keV"] == 3. and q["X0"] == .0025]
    out["arc_kicks"] = dict(rows=rows_k, worst_rel_err_small=max(q["rel_err"] for q in small),
                            worst_pair_small=max(q["pair_sum_over_kick"] for q in small),
                            reverse_same=all(q["reverse_same_direction"] for q in rows_k),
                            passed=bool(max(q["rel_err"] for q in small) < .005
                                        and max(q["pair_sum_over_kick"] for q in small) < .001
                                        and all(q["reverse_same_direction"] for q in rows_k)))
    # ramp turn: leg-trapped D, lambda 0.5, 5 ms, no collisions
    rows = state(fig, D, 25., .2, .1, math.sqrt(.5))
    tr = Tracer(fig, D, rows, dt_m=.05, nu_on=False, a=a, snap_t=np.linspace(1e-4, 5e-3, 50))
    tr.advance(int(5e-3/tr.dt)+1)
    rr = tr.read()
    rmax = float(np.nanmax(np.abs(rr["snap"][0, 0::3]-math.hypot(.2, .1))))
    out["ramp_turn"] = dict(max_dr=rmax, limit=1e-4*a, max_dE=float(rr["ev"][0, 6]), turns_in_ramp=int(rr["cnt"][0, 0]),
                            passed=bool(rmax < 1e-4*a and rr["ev"][0, 6] < 1e-5 and rr["cnt"][0, 0] > 10))
    report("gate ramp turn")
    # unpaired pocket: drift speed at the middle of the right arc, small radius, xi 0.005
    arc = [q for q in g2.geometry()["segs"] if q["name"] == "arc_R"][0]
    sm = arc["s0"]+arc["L"]/2
    prow = []
    for name in ("D", "alpha"):
        sp = species(name)
        rows = state(fig, sp, sm, .02, 0., .005)
        tr = Tracer(fig, sp, rows, dt_m=.05, nu_on=False, a=a)
        nst = int(2e-6/tr.dt)+1
        tr.advance(nst)
        st = tr.read()["state"][0]
        vX2 = (st[2]-rows[0, 2])/(nst*tr.dt)
        p = 1-.005**2
        pred = 2*sp["v"]**2*(1-p/2)*.1/(sp["qm"]*4*g2.BL)
        prow.append(dict(species=name, dX2_dt=vX2, predicted=pred, rel_err=abs(abs(vX2)/pred-1),
                         dX1=float(st[1]-rows[0, 1])))
    out["pocket_drift"] = dict(rows=prow, passed=bool(max(q["rel_err"] for q in prow) < .005))
    report("gate pocket drift")
    # passing Hessian sign from the measured one-circuit map at p = 0.5 and 0.85
    tot = fig["total"]
    hrow = []
    for p in (.5, .85):
        lam = p/4
        res = {}
        for lab, X0 in (("X1", (.02, 0.)), ("X2", (0., .02))):
            beta = field_host(fig, 25., *X0)[0, 1]
            xi = math.sqrt(1-lam*beta)
            rows = state(fig, D, 25., X0[0], X0[1], xi)
            tr = Tracer(fig, D, rows, dt_m=.05, nu_on=False, a=a, s_lim=(np.array([-1e9]), np.array([25.+tot])))
            tr.advance(int(1.3*tot/(.05*math.sqrt(1-p)))+1)
            ev = tr.read()["ev"][0]
            res[lab] = (ev[9]-X0[0], ev[10]-X0[1], ev[4])
        rho = D["rho_L"]
        A1 = -res["X1"][1]/(2*rho*.02)
        A2 = res["X2"][0]/(2*rho*.02)
        hrow.append(dict(p=p, A1_measured=A1, A2_measured=A2, sign_A1A2=int(np.sign(A1*A2)),
                         circuit_time_s=res["X1"][2], off_axis_dX1_from_X1=res["X1"][0], dX2_from_X2=res["X2"][1]))
    out["hessian_map"] = dict(rows=hrow)
    report("gate Hessian map")
    # time reversal
    rows = state(fig, D, 150., .1, .1, .6)
    tr = Tracer(fig, D, rows, dt_m=.05, nu_on=False, a=a)
    tr.advance(2000)
    mid = tr.read()["state"].copy()
    tr.dt = -tr.dt
    tr.advance(2000)
    back = tr.read()["state"][0]
    err = float(np.max(np.abs(back[:3]-rows[0, :3])))
    out["time_reversal"] = dict(position_error_m=err, vpar_rel_error=float(abs(back[3]/rows[0, 3]-1)),
                                passed=bool(err < 1e-6))
    report("gate time reversal")
    return out


def gate_collisions(a, report=print):
    out = {}
    D = species("D")
    tub = synthetic_table(100., 1., [])
    nu = 1e5
    N = 65536
    rng = np.random.default_rng(293001)
    rows = state(tub, D, rng.uniform(0, 100, N), .1, 0., .5)
    res = {}
    for dt_m in (.2, .05):
        tr = Tracer(tub, D, rows, dt_m=dt_m, nu_on=True, nu_mode=1, nu_pk=nu, stream=STREAM0+9000, a=a)
        marks = []
        for tmark in (.5/nu, 1/nu, 3/nu):
            tr.advance(int(round(tmark/tr.dt))-tr.steps)
            st = tr.read()["state"]
            v = np.sqrt(st[:, 3]**2+2*st[:, 4]*g2.BL)
            xi = st[:, 3]/v
            P1, P2 = xi, (3*xi*xi-1)/2
            marks.append(dict(t_nu=tmark*nu, P1=float(P1.mean()), P1_se=float(P1.std()/math.sqrt(N)),
                              P1_pred=.5*math.exp(-tmark*nu), P2=float(P2.mean()), P2_se=float(P2.std()/math.sqrt(N)),
                              P2_pred=-.125*math.exp(-3*tmark*nu), xi2=float((xi*xi).mean()),
                              speed_rel_err=float(np.max(np.abs(v/D["v"]-1)))))
        res[f"{dt_m:g}"] = marks
    ok = True
    for marks in res.values():
        for m in marks:
            for key in ("P1", "P2"):
                ok &= abs(m[key]-m[key+"_pred"]) < 3*m[key+"_se"]+.01*abs(m[key+"_pred"])+1e-12
            ok &= m["speed_rel_err"] < 1e-12
    iso = res["0.05"][-1]
    out["legendre_decay"] = dict(rows=res, nu=nu, passed=bool(ok))
    # isotropy: start all at xi = 0.9, run to 6/nu
    tr = Tracer(tub, D, state(tub, D, rng.uniform(0, 100, N), .1, 0., .9), dt_m=.05, nu_on=True, nu_mode=1,
                nu_pk=nu, stream=STREAM0+9001, a=a)
    tr.advance(int(round(6/nu/tr.dt)))
    st = tr.read()["state"]
    xi = st[:, 3]/np.sqrt(st[:, 3]**2+2*st[:, 4]*g2.BL)
    x2 = float((xi*xi).mean())
    x2se = float((xi*xi).std()/math.sqrt(N))
    out["isotropy"] = dict(xi2=x2, se=x2se, target=1/3, passed=bool(abs(x2-1/3) < 3*x2se+.01/3))
    report("gate collisions legendre")
    # narrow-interval escape, w = 0.1, start xi = 0, mean time w^2/nu
    nu2, w = 1e3, .1
    esc = {}
    for dt_m in (.2, .05):
        tr = Tracer(tub, D, state(tub, D, rng.uniform(0, 100, 16384), .1, 0., 0.), dt_m=dt_m, nu_on=True,
                    nu_mode=1, nu_pk=nu2, stream=STREAM0+9002, xi_exit=w, a=a)
        tr.advance(int(round(12*w*w/nu2/tr.dt)))
        e = tr.read()["ev"][:, 5]
        done = e >= 0
        esc[f"{dt_m:g}"] = dict(mean_exit_s=float(e[done].mean()), se=float(e[done].std()/math.sqrt(done.sum())),
                                exited=float(done.mean()), dt_s=tr.dt)
    x = np.array([math.sqrt(esc[k]["dt_s"]) for k in ("0.2", "0.05")])
    yv = np.array([esc[k]["mean_exit_s"] for k in ("0.2", "0.05")])
    slope = (yv[1]-yv[0])/(x[1]-x[0])
    extrap = float(yv[1]-slope*x[1])
    se = math.hypot(esc["0.05"]["se"]*(1+x[1]/(x[0]-x[1])), esc["0.2"]["se"]*x[1]/(x[0]-x[1]))
    target = w*w/nu2
    out["narrow_escape"] = dict(rows=esc, extrapolated_s=extrap, se=se, target_s=target,
                                passed=bool(abs(extrap-target) < 3*se+.01*target))
    report("gate collisions escape")
    out["closure"] = dict(counts="every particle alive or absorbed by construction; checked per unit",
                          speed="kinetic speed fixed exactly at every scattering")
    return out


# ---------------------------------------------------------------- production

def unit_cases():
    """Ordered units: E = 0 at all three resolutions first (resolution gate), then the two field signs."""
    out = []
    for dt_m in DT_LEVELS:
        out.append(("E0", dt_m))
    for e in ("Ep", "Em"):
        for dt_m in (.10, .05):
            out.append((e, dt_m))
    return out


def stream_of(case_idx, sp_idx, kind):
    return STREAM0+100*case_idx+10*sp_idx+kind


def run_unit(fig, a, sp_name, Ea_key, dt_m, starts, case_idx, sp_idx, kind, s_lim=None, check=None, t_end=None):
    sp = species(sp_name)
    tend = T_END[sp_name] if t_end is None else t_end
    snaps = SNAP["alpha" if sp_name == "alpha" else "thermal"]
    tr = Tracer(fig, sp, starts, Ea=EA[Ea_key], dt_m=dt_m, nu_on=True, nu_mode=0,
                stream=stream_of(case_idx, sp_idx, kind), a=a, snap_t=snaps, s_lim=s_lim)
    nst = int(math.ceil(tend/tr.dt))
    t0 = monotonic()
    tr.advance(nst, check=check)
    res = tr.read()
    res["seconds"] = monotonic()-t0
    res["steps_total"] = nst*tr.n
    return res


def summarise(res, labels, probs, a, sp_name):
    """Stratified estimates with 8 batch groups (start index mod 8) for errors."""
    snaps = SNAP["alpha" if sp_name == "alpha" else "thermal"]
    n = len(res["status"])
    lab = np.repeat(labels, 2)
    grp = np.repeat(np.arange(len(labels)) % 8, 2)
    w = np.zeros(n)
    for name, _, _ in STRATA:
        m = lab == name
        if m.any():
            w[m] = probs[name]/m.sum()
    ctrl = lab == "control"
    r0 = np.hypot(res["start"][:, 1], res["start"][:, 2])
    ev, snap = res["ev"], res["snap"]
    # lost particles keep their last radius in later snapshots
    R = snap[:, 0::3].copy()
    last = np.hypot(res["state"][:, 1], res["state"][:, 2])
    for k in range(R.shape[1]):
        miss = np.isnan(R[:, k])
        R[miss, k] = last[miss]
    out = dict(n=n, steps=int(res["steps_total"]), seconds=res["seconds"],
               bad_g3=int((res["status"] == 2).sum()), bpar_steps_outside=int(res["cnt"][:, 7].sum()),
               max_bpar_dev=float(ev[:, 7].max()), max_energy_drift=float(ev[:, 6].max()))

    def est(x, mask=None):
        mk = np.ones(n, bool) if mask is None else mask
        tot = float(np.sum(w[mk]*x[mk])/max(np.sum(w[mk]), 1e-300))
        jk = []
        for g in range(8):
            m = mk & (grp != g)
            jk.append(np.sum(w[m]*x[m])/max(np.sum(w[m]), 1e-300))
        jk = np.array(jk)
        se = float(np.sqrt(7/8*np.sum((jk-jk.mean())**2)))
        return tot, se

    def ctl(x):
        v = x[ctrl]
        return float(v.mean()), float(v.std()/math.sqrt(max(len(v), 1)))
    T = T_END[sp_name]
    for key, col in (("wall_envelope", 1), ("wall_centre", 2), ("cross_a", 0)):
        hit = (ev[:, col] >= 0).astype(float)
        out[f"lost_{key}"] = est(hit)
        out[f"lost_{key}_control"] = ctl(hit)
        out[f"lost_{key}_by_stratum"] = {nm: float(hit[lab == nm].mean()) for nm in list(probs)+["control"]}
    blocks = []
    for k, tk in enumerate(snaps):
        dr = R[:, k]-r0
        D_, Dse = est(dr*dr/(2*tk))
        m_, mse = est(dr/tk)
        c_ = ctl(dr*dr/(2*tk))
        blocks.append(dict(t_s=tk, D_m2_s=D_, D_se=Dse, mean_dr_dt_m_s=m_, mean_dr_dt_se=mse, D_control=c_[0],
                           D_control_se=c_[1],
                           D_by_stratum={nm: float(np.mean((dr*dr/(2*tk))[lab == nm])) for nm in list(probs)+["control"]}))
    out["blocks"] = blocks
    kk = res["kick"]
    nk = kk[:, 0].sum()
    out["kicks"] = dict(transits=float(nk), interrupted=float(kk[:, 6].sum()),
                        mean_dr=float(kk[:, 1].sum()/max(nk, 1)), mean_dr2=float(kk[:, 2].sum()/max(nk, 1)),
                        lag1_corr=float(kk[:, 3].sum()/max(kk[:, 2].sum(), 1e-300)),
                        interrupted_mean_dr2=float(kk[:, 8].sum()/max(kk[:, 6].sum(), 1)))
    out["tags"] = dict(turns_ramp=float(res["cnt"][:, 0].mean()), turns_curv=float(res["cnt"][:, 1].mean()),
                       transits_R=float(res["cnt"][:, 2].mean()), transits_L=float(res["cnt"][:, 3].mean()),
                       class_changes=float(res["cnt"][:, 6].mean()),
                       fraction_changed_class=float((ev[:, 3] >= 0).mean()))
    out["paired_sign_dr2_diff"] = float(np.mean(((R[0::2, -1]-r0[0::2])**2-(R[1::2, -1]-r0[1::2])**2)))
    out["_per_particle"] = dict(R_last=R[:, -1].tolist())
    return out


def pocket_summary(res, sp_name):
    ev = res["ev"]
    env = ev[:, 1]
    out = dict(n=len(env))
    if sp_name == "alpha":
        out["wall_by_0.2ms"] = float(np.mean((env >= 0) & (env <= 2e-4)))
        out["wall_by_1ms"] = float(np.mean(env >= 0))
    left = np.where(ev[:, 3] >= 0, ev[:, 3], np.inf)
    left = np.minimum(left, np.where(ev[:, 4] >= 0, ev[:, 4], np.inf))
    wall = np.where(env >= 0, env, np.inf)
    out["left_well_before_wall"] = float(np.mean(left < wall))
    out["wall_before_leaving"] = float(np.mean(wall < left))
    out["neither"] = float(np.mean(~np.isfinite(left) & ~np.isfinite(wall)))
    out["median_wall_time_s"] = float(np.median(env[env >= 0])) if np.any(env >= 0) else None
    return out


# ---------------------------------------------------------------- campaign

SPECIES_ORDER = ("D", "T", "alpha")
BUDGET_S = 900.
POOL_N = 120000
SCALE_MIN = 1/16
POCKET_N = 512
ALLOC_PARTICLES = 2*sum(ALLOC.values())
CAMPAIGN_MARK = b"# " + b"-"*64 + b" campaign"
# sha256 of the source above the campaign marker, and of the whole script plus t292, at commit 819d26f
PREFIX_819D26F = "8ee49f4be88ff6a45de81ae80412a2a8ceaf33f4aeb5fef351501615658d9ef9"
LEGACY_IDENT_819D26F = "359950231a03cb10edb3265b3e6d5b9c1760b97f4222a87b240c09ab7999cfaf"


def plan_steps(scale, units):
    n = {k: int(v*scale) for k, v in ALLOC.items()}
    starts = sum(n.values())
    tot = 0.
    for e, dt_m in units:
        for sp in SPECIES_ORDER:
            tot += 2*starts*T_END[sp]*species(sp)["v"]/dt_m
    return tot


def pocket_steps():
    return sum(POCKET_N*T_END[sp]*species(sp)["v"]/.10 for sp in SPECIES_ORDER)


def launch_chunk(tr, k):
    """Tracer.advance for k steps without its device-wide synchronisation, on the current stream."""
    wp.launch(push, dim=tr.n, inputs=[
        tr.st, tr.tt, tr.status, tr.ev, tr.cnt, tr.kick, tr.conn, tr.snap, tr.snapk,
        tr.lim, tr.tv, tr.td, tr.reg, tr.kind, tr.conn_len, tr.table["n"],
        wp.float64(tr.table["ds"]), wp.float64(tr.table["total"]), tr.snap_dev, len(tr.snap_t),
        wp.float64(g2.BL), wp.float64(tr.sp["qm"]), wp.float64(tr.Ea), wp.float64(tr.a),
        wp.float64(tr.hs), wp.float64(tr.hX), wp.float64(tr.dt), wp.float64(tr.nu_pk),
        tr.nu_mode, wp.float64(tr.xi_exit), wp.float64(LAM_LO), wp.float64(LAM_HI), wp.float64(WALL),
        tr.stream, tr.fac, tr.steps, k], device=tr.dev)
    tr.steps += k


def run_group(fig, a, specs, check, on_done, chunk=1024):
    """Run units side by side, one CUDA stream each; each unit's result equals run_unit's (same Philox
    streams and step counts). on_done(i, res, t) fires after the chunk round in which unit i ends, t being
    seconds since the group started. Returns the wall seconds; a pause loses only the unfinished units."""
    trs, nst = [], []
    for u in specs:
        sp = species(u["sp"])
        tr = Tracer(fig, sp, u["rows"], Ea=EA[u["e"]], dt_m=u["dt_m"], nu_on=True, nu_mode=0,
                    stream=stream_of(u["case"], u["spi"], u["kind"]), a=a,
                    snap_t=SNAP["alpha" if u["sp"] == "alpha" else "thermal"], s_lim=u.get("s_lim"))
        trs.append(tr)
        nst.append(int(math.ceil(u.get("t_end", T_END[u["sp"]])/tr.dt)))
    wp.synchronize_device(DEVICE)
    streams = [wp.Stream(DEVICE) for _ in trs]
    left, fired = list(nst), [False]*len(trs)
    t0 = monotonic()
    while not all(fired):
        for i, tr in enumerate(trs):
            if left[i]:
                k = min(chunk, left[i])
                with wp.ScopedStream(streams[i], sync_enter=False):
                    launch_chunk(tr, k)
                left[i] -= k
        wp.synchronize_device(DEVICE)
        t = monotonic()-t0
        for i, tr in enumerate(trs):
            if not left[i] and not fired[i]:
                fired[i] = True
                res = tr.read()
                res["seconds"] = t
                res["steps_total"] = nst[i]*tr.n
                on_done(i, res, t)
        check()
    return monotonic()-t0


def unit_arrays(res, a):
    R = res["snap"][:, 0::3].copy()
    last = np.hypot(res["state"][:, 1], res["state"][:, 2])
    for k in range(R.shape[1]):
        m = np.isnan(R[:, k])
        R[m, k] = last[m]
    return dict(R=R, r0=np.hypot(res["start"][:, 1], res["start"][:, 2]), ev=res["ev"], cnt=res["cnt"],
                kick=res["kick"], status=res["status"])


def paired_change(A, B, labels, probs, key, sp_name):
    """Weighted estimate of B - A with batch-jackknife SE, same starts and shared noise."""
    snaps = SNAP["alpha" if sp_name == "alpha" else "thermal"]
    lab = np.repeat(labels, 2)
    grp = np.repeat(np.arange(len(labels)) % 8, 2)
    w = np.zeros(len(lab))
    for name, _, _ in STRATA:
        m = lab == name
        w[m] = probs[name]/m.sum()

    def q(U):
        if key == "lost":
            return (U["ev"][:, 1] >= 0).astype(float)
        k = int(key)
        return (U["R"][:, k]-U["r0"])**2/(2*snaps[k])
    d = q(B)-q(A)
    tot = np.sum(w*d)/np.sum(w)
    jk = np.array([np.sum(w[grp != g]*d[grp != g])/np.sum(w[grp != g]) for g in range(8)])
    se = math.sqrt(7/8*np.sum((jk-jk.mean())**2))
    base = np.sum(w*q(B))/np.sum(w)
    return float(tot), float(se), float(base)


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    wp.init()
    verify_rng(DEVICE)
    src = HERE.read_bytes()
    prefix = src.split(CAMPAIGN_MARK)[0]
    t292 = (SCRIPTS/"t292_geometry.py").read_bytes()
    # identity covers the physics, sampling and gate code above the campaign marker, not the scheduler below it
    ident = digest(prefix+t292)
    legacy_ok = digest(prefix) == PREFIX_819D26F
    units = unit_cases()
    keys = ["gates_collisionless", "gates_collisions", "timing_full", "timing_concurrent"]
    keys += [f"{e}_{dt:g}_{sp}" for e, dt in units for sp in SPECIES_ORDER]
    keys += [f"pocket_{sp}" for sp in SPECIES_ORDER]+["write"]
    rep = RunReporter(title="t293_orbits", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t293_orbits:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    udir = CACHE/"units"
    udir.mkdir(parents=True, exist_ok=True)

    def cached(k):
        p = udir/f"{k}.json"
        if p.exists():
            row = json.loads(p.read_text())
            if row.get("identity") == ident:
                return row
            # gate rows from the 819d26f launch: same code above the marker, same t292
            if k.startswith("gates_") and legacy_ok and row.get("identity") == LEGACY_IDENT_819D26F:
                return row
        return None

    def save(k, value, seconds, arrays=None):
        data = encode(json.loads(json.dumps(dict(identity=ident, seconds=seconds, value=value), default=float)))
        for d in (udir, BACKUP/"units"):
            d.mkdir(parents=True, exist_ok=True)
            (d/f"{k}.json").write_bytes(data)
            if arrays is not None:
                np.savez_compressed(d/f"{k}.npz", **arrays)

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    fig = fig8_table()
    a = float(json.loads((ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    doc = dict(a_m=a, species={k: species(k) for k in SPECIES_ORDER}, units={}, stopped=None)
    spent = 0.
    try:
        # gates
        for k in ("gates_collisionless", "gates_collisions"):
            check()
            got = cached(k)
            if got is None:
                rep.unit_started("Units", k)
                t0 = monotonic()
                val = gate_collisionless(fig, a, rep.set_activity) if k == "gates_collisionless" else \
                    gate_collisions(a, rep.set_activity)
                sec = monotonic()-t0
                save(k, val, sec)
                rep.unit_done("Units", k)
                got = dict(value=val, seconds=sec)
            else:
                rep.unit_done("Units", k, already=True)
            spent += got["seconds"]
            doc[k] = got["value"]
        h292 = json.loads((ROOT/"findings/t292_geometry.json").read_text())["passing_hessian"]["rows"]
        for row in doc["gates_collisionless"]["hessian_map"]["rows"]:
            ref = h292[f"{row['p']:g}"]
            row["T292_A1"], row["T292_A2"] = ref["numerical_A1"], ref["numerical_A2"]
            row["sign_matches"] = row["sign_A1A2"] == ref["sign_A1A2_numerical"]
        doc["gates_collisionless"]["hessian_map"]["passed"] = all(r["sign_matches"]
                                                                  for r in doc["gates_collisionless"]["hessian_map"]["rows"])
        failed = [f"{k}:{g}" for k in ("gates_collisionless", "gates_collisions") for g, v in doc[k].items()
                  if isinstance(v, dict) and v.get("passed") is False]
        doc["gates_failed"] = failed
        if failed:
            doc["stopped"] = "first failed gate: "+", ".join(failed)
            return finish(doc, rep, spent)
        # timing: one batch at the full production size, then twelve such batches side by side.
        # A batch of 512 and one of 4096 ran the same steps per second per particle (the first launch),
        # so the GPU is far from full and the wall time of a unit is set by its step count, not its size;
        # units of a phase therefore run together, one CUDA stream each.
        for k in ("timing_full", "timing_concurrent"):
            check()
            got = cached(k)
            if got is None:
                rep.unit_started("Units", k)
                rep.set_activity(k)
                t0 = monotonic()
                P = pool("D", a, POOL_N, STREAM0+700)
                _, S, _ = stratify(P, dict(ALLOC), STREAM0+702)
                rows = paired_states(fig, species("D"), S)
                if k == "timing_full":
                    res = run_unit(fig, a, "D", "E0", .2, rows, 98, 0, 9, check=check, t_end=2.5e-4)
                    val = dict(particles=len(rows), steps=res["steps_total"], kernel_seconds=res["seconds"],
                               steps_per_second=res["steps_total"]/res["seconds"])
                else:
                    specs = [dict(sp="D", e="E0", dt_m=.2, rows=rows, case=97, spi=j//4, kind=j % 4, t_end=2.5e-4)
                             for j in range(12)]
                    tot = []
                    wall = run_group(fig, a, specs, check, lambda i, res, t: tot.append(res["steps_total"]))
                    val = dict(particles=12*len(rows), steps=sum(tot), kernel_seconds=wall,
                               steps_per_second=sum(tot)/wall)
                sec = monotonic()-t0
                val["unit_seconds"] = sec
                save(k, val, sec)
                rep.unit_done("Units", k)
                got = dict(value=val, seconds=sec)
            else:
                rep.unit_done("Units", k, already=True)
            spent += got["seconds"]
            doc[k] = got["value"]
        lat = ALLOC_PARTICLES/doc["timing_full"]["steps_per_second"]
        r_agg = doc["timing_concurrent"]["steps_per_second"]
        phases = [[u for u in units if u[0] == "E0"], [u for u in units if u[0] != "E0"]]

        def group_seconds(sc, ph, pockets):
            n = 2*sum(max(1, int(v*sc)) for v in ALLOC.values())
            chain = max(T_END[sp]*species(sp)["v"]/dt for _, dt in ph for sp in SPECIES_ORDER)
            steps = sum(n*T_END[sp]*species(sp)["v"]/dt for _, dt in ph for sp in SPECIES_ORDER)
            if pockets:
                steps += pocket_steps()
            return 1.1*max(chain*lat, steps/r_agg)

        def stale_for(sc):
            tag = f"_s{sc:g}"
            out = 0.
            for p in sorted(udir.glob("*.json")):
                st = p.stem
                if st.startswith(("gates_", "timing_full", "timing_concurrent", "pocket_")) or st.endswith(tag):
                    continue
                out += float(json.loads(p.read_text())["seconds"])
            return out
        scale = 1.
        while (spent+stale_for(scale)+group_seconds(scale, phases[0], True)+group_seconds(scale, phases[1], False)
               > .95*BUDGET_S and scale > SCALE_MIN):
            scale /= 2
        stale = stale_for(scale)
        spent += stale
        doc["stale_seconds_counted"] = stale
        doc["timing"] = dict(scale=scale, latency_s_per_step=lat, concurrent_steps_per_second=r_agg,
                             planned_seconds=[group_seconds(scale, phases[0], True),
                                              group_seconds(scale, phases[1], False)],
                             spent_before_production=spent)
        alloc = {k: max(1, int(v*scale)) for k, v in ALLOC.items()}
        pools, strata = {}, {}
        for j, sp in enumerate(SPECIES_ORDER):
            P = pool(sp, a, POOL_N, STREAM0+800+j)
            probs, S, labels = stratify(P, alloc, STREAM0+810+j)
            pools[sp] = (probs, S, labels)
            strata[sp] = dict(probs=probs, alloc=alloc, pool=POOL_N)
        doc["strata"] = strata
        arrays = {}
        for pi, ph in enumerate(phases):
            if pi == 1 and not doc["resolution"]["passed"]:
                doc["stopped"] = "resolution gate failed at E = 0; no field cases run"
                break
            need = group_seconds(scale, ph, pi == 0)
            if spent+need > BUDGET_S:
                doc["stopped"] = (f"GPU budget: phase {pi+1} ({'E = 0 and pockets' if pi == 0 else 'field cases'}) "
                                  f"needs about {need:.0f} s with {spent:.0f} s spent")
                break
            specs = []
            for e, dt_m in ph:
                ci = units.index((e, dt_m))
                for j, sp in enumerate(SPECIES_ORDER):
                    k = f"{e}_{dt_m:g}_{sp}"
                    specs.append(dict(key=k, ck=f"{k}_s{scale:g}", sp=sp, e=e, dt_m=dt_m, case=ci, spi=j, kind=0,
                                      pocket=False))
            if pi == 0:
                for j, sp in enumerate(SPECIES_ORDER):
                    specs.append(dict(key=f"pocket_{sp}", ck=f"pocket_{sp}", sp=sp, e="E0", dt_m=.10, case=50, spi=j,
                                      kind=1, pocket=True))
            todo = []
            for u in specs:
                got = cached(u["ck"])
                if got is None:
                    if u["pocket"]:
                        u["rows"], u["s_lim"] = pocket_starts(fig, species(u["sp"]), a, POCKET_N,
                                                              STREAM0+900+u["spi"])
                    else:
                        u["rows"] = paired_states(fig, species(u["sp"]), pools[u["sp"]][1])
                    todo.append(u)
                    rep.unit_started("Units", u["key"])
                else:
                    rep.unit_done("Units", u["key"], already=True)
                    spent += got["seconds"]
                    doc["units"][u["key"]] = got["value"]
                    if not u["pocket"]:
                        arrays[u["key"]] = dict(np.load(udir/f"{u['ck']}.npz"))
            last = [0.]

            def done(i, res, t, todo=todo, last=last):
                nonlocal spent
                u = todo[i]
                sec = t-last[0]
                last[0] = t
                if u["pocket"]:
                    val = pocket_summary(res, u["sp"])
                else:
                    probs, S, labels = pools[u["sp"]]
                    val = summarise(res, labels, probs, a, u["sp"])
                    val.pop("_per_particle")
                    val["completed_after_s"] = t
                arr = unit_arrays(res, a)
                save(u["ck"], val, sec, arr)
                rep.unit_done("Units", u["key"])
                spent += sec
                doc["units"][u["key"]] = val
                if not u["pocket"]:
                    arrays[u["key"]] = arr
            if todo:
                rep.set_activity(f"phase {pi+1}: {len(todo)} units together")
                run_group(fig, a, todo, check, done)
            if pi == 0:
                resolution = {}
                ok = True
                for sp in SPECIES_ORDER:
                    probs, S, labels = pools[sp]
                    A_, B_ = arrays[f"E0_0.1_{sp}"], arrays[f"E0_0.05_{sp}"]
                    rows = {}
                    d, se, base = paired_change(A_, B_, labels, probs, "lost", sp)
                    good = abs(d) < max(3*se, .002)
                    rows["lost_envelope"] = dict(change=d, se=se, value=base, passed=bool(good))
                    ok &= good
                    for kb in range(len(SNAP["alpha" if sp == "alpha" else "thermal"])):
                        d, se, base = paired_change(A_, B_, labels, probs, str(kb), sp)
                        good = abs(d) < max(3*se, .1*abs(base))
                        rows[f"D_block{kb}"] = dict(change=d, se=se, value=base, passed=bool(good))
                        ok &= good
                    resolution[sp] = rows
                resolution["passed"] = bool(ok)
                doc["resolution"] = resolution
    except StopIteration:
        pass
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    return finish(doc, rep, spent)


def decide(doc):
    """Short-window transport scale and risk class (section 6.1 item 3, section 6.4 item 4)."""
    out = {}
    for sp in ("D", "T"):
        rows = {}
        for e in EA:
            for dt_m in (.05, .10, .20):
                k = f"{e}_{dt_m:g}_{sp}"
                if k in doc["units"]:
                    rows[e] = dict(dt_m=dt_m, blocks=[(b["t_s"], b["D_m2_s"], b["D_se"]) for b in doc["units"][k]["blocks"]],
                                   lost_envelope=doc["units"][k]["lost_wall_envelope"],
                                   strata=doc["units"][k]["blocks"][-1]["D_by_stratum"])
                    break
        out[sp] = rows
    long_ = [r["blocks"][-1][1] for sp in out for r in out[sp].values()]
    e0 = [out[sp]["E0"]["blocks"] for sp in out if "E0" in out[sp]]
    window = [max(b[1] for b in bl)/max(min(b[1] for b in bl), 1e-300) for bl in e0]
    efac = []
    for sp in out:
        vals = [r["blocks"][-1][1] for r in out[sp].values()]
        if len(vals) == 3:
            efac.append(max(vals)/max(min(vals), 1e-300))
    out["longest_block_scale_m2_s"] = long_
    out["window_ratio_E0"] = window
    out["field_factor"] = efac
    rising = all(bl[-1][1] >= bl[-2][1] for bl in e0) if e0 else None
    if long_ and max(long_) > .1:
        risk = "above 0.1 m²/s in the longest block: demotion level if it persists"
    elif long_ and max(long_) < .05 and (not efac or max(efac) < 2):
        risk = "below 0.05 m²/s with weak field dependence: next desk effort on compensated connectors"
    else:
        risk = "between 0.05 and 0.1 m²/s or field-dependent: needs an improved geometry or field model first"
    out["risk_class"] = risk
    out["longest_block_rising"] = rising
    return out


def forecast(doc):
    f = {}
    g1 = doc.get("gates_collisionless", {})
    f["arc_and_straight_checks_pass"] = dict(hit=bool(g1.get("arc_kicks", {}).get("passed") and
                                                       g1.get("ramp_turn", {}).get("passed")))
    pa = doc["units"].get("pocket_alpha")
    if pa:
        f["mid_pocket_alphas_wall_by_0.2ms"] = dict(value=pa["wall_by_0.2ms"], hit=pa["wall_by_0.2ms"] > .5)
    th = [doc["units"].get(f"pocket_{s}") for s in ("D", "T")]
    if all(th):
        v = [t["left_well_before_wall"] for t in th]
        f["thermal_leave_pocket_before_wall"] = dict(value=v, hit=min(v) > .5)
    dec = doc.get("decision")
    if dec and dec["longest_block_scale_m2_s"]:
        sps = [sp for sp in ("D", "T") if "E0" in dec[sp]]
        e0 = [dec[sp]["E0"] for sp in sps]
        scale = [r["blocks"][-1][1] for r in e0]
        f["thermal_scale_0.04_0.12_at_E0"] = dict(value=scale, hit=all(.04 <= x <= .12 for x in scale))
        f["strong_window_dependence"] = dict(value=dec["window_ratio_E0"], hit=all(w > 2 for w in dec["window_ratio_E0"]))
        if dec["field_factor"]:
            f["factor_two_among_fields"] = dict(value=dec["field_factor"], hit=max(dec["field_factor"]) >= 2)
        top = []
        for sp, r in zip(sps, e0):
            st = {k: v*doc["strata"][sp]["probs"].get(k, 0.) for k, v in r["strata"].items() if k != "control"}
            top.append(max(st, key=st.get))
        f["largest_from_near_threshold"] = dict(value=top, hit=all(t in ("B_near_passing", "D_near_trapped") for t in top))
        f["fable_0.03_0.15_not_cleanly_below_0.05"] = dict(value=scale, hit=all(.03 <= x <= .15 for x in scale)
                                                           and max(scale) >= .05)
    return f


def finish(doc, rep, spent):
    if doc.get("units") and any(k.startswith("E0_") for k in doc["units"]):
        doc["decision"] = decide(doc)
    doc["forecast"] = forecast(doc)
    doc["gpu_seconds"] = spent
    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                      for p in (HERE, SCRIPTS/"t292_geometry.py", NOTE)}
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), doc.get("stopped"), json.dumps(doc.get("gates_failed")), flush=True)
    rep.unit_done("Units", "write")
    rep.close(state="finished", message=f"{spent:.0f} GPU s; stopped: {doc.get('stopped')}")
    return 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("run",))
    p.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
