"""T-337 orbit kernels: LSX surrogate and Steinhauer & Nicks 2025 QeQ fields in Warp (FP64), the event pusher,
and the host (NumPy) QeQ field with its RK4 reference.

Pusher: drift - Boris (half E kick, magnetic rotation, half E kick) - drift, fields once at the midpoint, the
scripts/spin_push.py factory pattern (field functions closed over by a module="unique" kernel), spin omitted,
T-232 chunking (scripts/t232_prompt.py).  Events are located on both straight half-drifts in time order: the end
planes z = +-Z by plane intersection and the side wall r = R_w by the cylinder quadratic; the hit time is
interpolated on the drift.  On a hit the particle keeps its last completed full-step state (x, v, t) for invariant
checks, and the hit position, velocity and time are stored separately.  Every outward and inward psi = 0 crossing
(sign of psi at successive midpoints) is counted.  Midplane cycles (spec 3.1 step 4): a cycle ends at a
positive-v_z return to z = 0 after a negative crossing; the first and the n_stop-th return times are kept.

Status codes: 0 alive, 1 end +Z, 2 end -Z, 3 side wall, 4 cycle target reached.
"""
from __future__ import annotations

import math

import numpy as np
import warp as wp

E = 1.602176634e-19
M_D = 3.3435837768e-27
LN2 = math.log(2.)
vec8d = wp.types.vector(length=8, dtype=wp.float64)

# LSX parameter layout
LSX_KEYS = ("a", "c", "j", "K", "k_o", "B_e", "b", "Z", "R_w", "A_phi", "C_cf", "dTi", "lam", "z_coil", "w_coil")


def lsx_params(eq, R_w):
    """Parameter vector for an Equilibrium (scripts/t337_ion_leakage.py)."""
    vals = dict(a=eq.a, c=eq.c, j=float(eq.j), K=eq.K, k_o=eq.k_o, B_e=eq.B_e, b=eq.b, Z=eq.Z, R_w=R_w,
                A_phi=(1-eq.eta)*eq.kappa*eq.Ti, C_cf=M_D*eq.Omega**2/(2*E), dTi=eq.d*eq.Ti, lam=eq.lam,
                z_coil=1.5, w_coil=0.75)
    return np.array([vals[k] for k in LSX_KEYS], dtype=np.float64)


@wp.func
def logcosh(y: wp.float64):
    ay = wp.abs(y)
    return ay + wp.log(wp.float64(1.0) + wp.exp(wp.float64(-2.0)*ay)) - wp.float64(LN2)


@wp.func
def sech2(y: wp.float64):
    q = wp.exp(wp.float64(-2.0)*wp.abs(y))
    return wp.float64(4.0)*q/((wp.float64(1.0)+q)*(wp.float64(1.0)+q))


@wp.func
def smoothstep(x: wp.float64):
    xc = wp.clamp(x, wp.float64(0.0), wp.float64(1.0))
    return xc*xc*xc*(wp.float64(10.0) - wp.float64(15.0)*xc + wp.float64(6.0)*xc*xc)


@wp.func
def dsmoothstep(x: wp.float64):
    if x <= wp.float64(0.0) or x >= wp.float64(1.0):
        return wp.float64(0.0)
    return wp.float64(30.0)*x*x*(wp.float64(1.0)-x)*(wp.float64(1.0)-x)


@wp.func
def fF(x: wp.float64, K: wp.float64, ko: wp.float64):
    ax = wp.abs(x)
    if ax <= wp.float64(1.0):
        return logcosh(K*ax)/K
    return logcosh(K)/K + (logcosh(K + ko*(ax-wp.float64(1.0))) - logcosh(K))/ko


@wp.func
def fF1(x: wp.float64, K: wp.float64, ko: wp.float64):
    ax = wp.abs(x)
    s = wp.float64(1.0)
    if x < wp.float64(0.0):
        s = wp.float64(-1.0)
    if x == wp.float64(0.0):
        s = wp.float64(0.0)
    if ax <= wp.float64(1.0):
        return s*wp.tanh(K*ax)
    return s*wp.tanh(K + ko*(ax-wp.float64(1.0)))


@wp.func
def fF2(x: wp.float64, K: wp.float64, ko: wp.float64):
    ax = wp.abs(x)
    if ax <= wp.float64(1.0):
        return K*sech2(K*ax)
    return ko*sech2(K + ko*(ax-wp.float64(1.0)))


@wp.func
def lsx_field(pos: wp.vec3d, p: wp.array(dtype=wp.float64)):
    """(Bx, By, Bz, Ex, Ey, Ez, psi, Phi)."""
    one = wp.float64(1.0)
    a = p[0]
    c = p[1]
    jj = p[2]
    K = p[3]
    ko = p[4]
    Be = p[5]
    b = p[6]
    Z = p[7]
    x = pos[0]
    y = pos[1]
    z = pos[2]
    r2 = x*x + y*y
    az = wp.abs(z)
    sz = one
    if z < wp.float64(0.0):
        sz = -one
    zc = az/c
    h = one - wp.pow(zc, jj)
    dh = wp.float64(0.0)
    if az > wp.float64(0.0):
        dh = -jj*wp.pow(zc, jj-one)*sz/c
    xs = (az - p[13])/p[14]
    Bv = Be*(one + b*smoothstep(xs))
    dBv = Be*b*dsmoothstep(xs)*sz/p[14]
    delta = wp.float64(2.0)*r2/(a*a)
    u = delta - h
    q0 = wp.float64(0.0)
    q1 = wp.float64(0.0)
    if delta < wp.float64(1.0e-6):
        mid = -h + delta*wp.float64(0.5)
        q1 = fF2(mid, K, ko)
        q0 = fF1(-h, K, ko) + q1*delta*wp.float64(0.5)
    else:
        q0 = (fF(u, K, ko) - fF(-h, K, ko))/delta
        q1 = (fF1(u, K, ko) - fF1(-h, K, ko))/delta
    psi = Bv*a*a*q0*delta/wp.float64(4.0)
    br_r = -(dBv*q0*wp.float64(0.5) - Bv*dh*q1*wp.float64(0.5))      # B_r / r
    bz = Bv*fF1(u, K, ko)
    # potential and E = -grad Phi
    lam = p[12]
    pt = psi
    dpt = one
    if psi > wp.float64(0.0):
        pt = lam*wp.tanh(psi/lam)
        dpt = sech2(psi/lam)
    g = p[9]*dpt
    ccf = p[10]
    xe = (az - c)/(Z - c)
    phi = p[9]*pt + ccf*r2 + p[11]*smoothstep(xe)
    ex = -(g*x*bz + wp.float64(2.0)*ccf*x)
    ey = -(g*y*bz + wp.float64(2.0)*ccf*y)
    ez = -(g*(-r2*br_r) + p[11]*dsmoothstep(xe)*sz/(Z - c))
    return vec8d(br_r*x, br_r*y, bz, ex, ey, ez, psi, phi)


# ---------------------------------------------------------------- Steinhauer & Nicks 2025 QeQ (Appendix A1-A9)
SN = dict(Rw=0.8, Rphi0=0.43, k=0.7, D0=-0.604, DJ=0.5, Zm=3.0, Zphi=0.99, dZ=0.4, B0=0.07, RM=0.24, Mvac=2.5)
SN_KEYS = ("Rw", "x0", "k", "S", "Ck", "D0", "DJ", "Zphi", "dZ", "B0", "dBM", "RM", "Zm", "t0", "tZm", "Bv0", "c0")


def sn_G(z, RM, Zm):
    return (1+((z-Zm)/RM)**2)**-1.5+(1+((z+Zm)/RM)**2)**-1.5


def sn_params():
    s = SN
    G0, GZ = sn_G(0., s["RM"], s["Zm"]), sn_G(s["Zm"], s["RM"], s["Zm"])
    dBM = s["B0"]*(s["Mvac"]-1)/(GZ-s["Mvac"]*G0)
    t = lambda z: math.tanh((z-s["Zphi"])/s["dZ"])-math.tanh((z+s["Zphi"])/s["dZ"])
    S = math.tanh(s["k"])
    x0 = (s["Rphi0"]/s["Rw"])**2
    vals = dict(Rw=s["Rw"], x0=x0, k=s["k"], S=S, Ck=(s["k"]+math.log(2*math.cosh(s["k"])))/(2*(1+S)),
                D0=s["D0"], DJ=s["DJ"], Zphi=s["Zphi"], dZ=s["dZ"], B0=s["B0"], dBM=dBM, RM=s["RM"], Zm=s["Zm"],
                t0=t(0.), tZm=t(s["Zm"]), Bv0=s["B0"]+dBM*G0, c0=x0*(1-x0))
    return np.array([vals[k] for k in SN_KEYS], dtype=np.float64)


def _np_logcosh(y):
    y = np.abs(y)
    return y+np.log1p(np.exp(-2*y))-LN2


def sn_axial(z, p):
    """Host: D, D', B_v, B_v', x, x', B_e, B_e', R_R^2, (R_R^2)', discriminant."""
    P = dict(zip(SN_KEYS, p))
    z = np.asarray(z, float)
    a1, a2 = (z-P["Zphi"])/P["dZ"], (z+P["Zphi"])/P["dZ"]
    t = np.tanh(a1)-np.tanh(a2)
    dt = (1/np.cosh(a1)**2-1/np.cosh(a2)**2)/P["dZ"]
    span = P["tZm"]-P["t0"]
    D = P["D0"]+(P["DJ"]-P["D0"])*(t-P["t0"])/span
    dD = (P["DJ"]-P["D0"])*dt/span
    q1, q2 = 1+((z-P["Zm"])/P["RM"])**2, 1+((z+P["Zm"])/P["RM"])**2
    G = q1**-1.5+q2**-1.5
    dG = -3*(z-P["Zm"])/P["RM"]**2*q1**-2.5-3*(z+P["Zm"])/P["RM"]**2*q2**-2.5
    Bv, dBv = P["B0"]+P["dBM"]*G, P["dBM"]*dG
    gD = (1-D)/(1-P["D0"])
    dgD = -dD/(1-P["D0"])
    cz = P["c0"]*(Bv/P["Bv0"])*gD**2
    dcz = P["c0"]*(dBv/P["Bv0"]*gD**2+Bv/P["Bv0"]*2*gD*dgD)
    disc = 1-4*cz
    sq = np.sqrt(disc)
    x = (1-sq)/2
    dx = dcz/sq
    Be = Bv/(1-x)
    dBe = dBv/(1-x)+Bv*dx/(1-x)**2
    RR2 = P["Rw"]**2*x/((1-D)*P["Ck"])
    dRR2 = P["Rw"]**2/P["Ck"]*(dx/(1-D)+x*dD/(1-D)**2)
    return dict(D=D, dD=dD, Bv=Bv, dBv=dBv, x=x, dx=dx, Be=Be, dBe=dBe, RR2=RR2, dRR2=dRR2, disc=disc)


def sn_host(r, z, p):
    """Host QeQ: psi, B_r, B_z (independent NumPy implementation of A1-A9 with analytic z derivatives)."""
    P = dict(zip(SN_KEYS, p))
    r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
    A = sn_axial(z, p)
    S, k = P["S"], P["k"]
    u = r*r/A["RR2"]
    D = A["D"]
    L = _np_logcosh(2*u-k)-_np_logcosh(k)
    small = u < 1e-6
    us = np.where(small, 1., u)
    L_u = np.where(small, -2*S+2*(1-S*S)*u, L/us)
    Q_u_ratio = (D+S)+(1-D)*L_u/2          # Q/u
    Q = Q_u_ratio*u
    Qu = (D+S)+(1-D)*np.tanh(2*u-k)
    QD_u = 1-L_u/2                           # Q_D/u
    BeRR2 = A["Be"]*A["RR2"]
    dBeRR2 = A["dBe"]*A["RR2"]+A["Be"]*A["dRR2"]
    psi = BeRR2*Q/(2*(1+S))
    dzpsi_r2 = (dBeRR2*Q_u_ratio+BeRR2*(QD_u*A["dD"]-Qu*A["dRR2"]/A["RR2"]))/(2*(1+S)*A["RR2"])
    Br = -dzpsi_r2*r
    Bz = A["Be"]*Qu/(1+S)
    return psi, Br, Bz


@wp.func
def sn_field(pos: wp.vec3d, p: wp.array(dtype=wp.float64)):
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    Rw = p[0]
    k = p[2]
    S = p[3]
    Ck = p[4]
    D0 = p[5]
    DJ = p[6]
    Zphi = p[7]
    dZ = p[8]
    B0 = p[9]
    dBM = p[10]
    RM = p[11]
    Zm = p[12]
    x = pos[0]
    y = pos[1]
    z = pos[2]
    a1 = (z-Zphi)/dZ
    a2 = (z+Zphi)/dZ
    t = wp.tanh(a1) - wp.tanh(a2)
    dt = (sech2(a1) - sech2(a2))/dZ
    span = p[14] - p[13]
    D = D0 + (DJ-D0)*(t-p[13])/span
    dD = (DJ-D0)*dt/span
    q1 = one + ((z-Zm)/RM)*((z-Zm)/RM)
    q2 = one + ((z+Zm)/RM)*((z+Zm)/RM)
    G = wp.pow(q1, wp.float64(-1.5)) + wp.pow(q2, wp.float64(-1.5))
    dG = wp.float64(-3.0)*(z-Zm)/(RM*RM)*wp.pow(q1, wp.float64(-2.5)) \
        + wp.float64(-3.0)*(z+Zm)/(RM*RM)*wp.pow(q2, wp.float64(-2.5))
    Bv = B0 + dBM*G
    dBv = dBM*dG
    gD = (one-D)/(one-D0)
    dgD = -dD/(one-D0)
    cz = p[16]*(Bv/p[15])*gD*gD
    dcz = p[16]*(dBv/p[15]*gD*gD + Bv/p[15]*two*gD*dgD)
    sq = wp.sqrt(one - wp.float64(4.0)*cz)
    xx = (one-sq)*wp.float64(0.5)
    dx = dcz/sq
    Be = Bv/(one-xx)
    dBe = dBv/(one-xx) + Bv*dx/((one-xx)*(one-xx))
    RR2 = Rw*Rw*xx/((one-D)*Ck)
    dRR2 = Rw*Rw/Ck*(dx/(one-D) + xx*dD/((one-D)*(one-D)))
    r2 = x*x + y*y
    u = r2/RR2
    L_u = wp.float64(0.0)
    if u < wp.float64(1.0e-6):
        L_u = -two*S + two*(one-S*S)*u
    else:
        L_u = (logcosh(two*u-k) - logcosh(k))/u
    Qr = (D+S) + (one-D)*L_u*wp.float64(0.5)
    Qu = (D+S) + (one-D)*wp.tanh(two*u-k)
    QD_u = one - L_u*wp.float64(0.5)
    BeRR2 = Be*RR2
    dBeRR2 = dBe*RR2 + Be*dRR2
    psi = BeRR2*Qr*u/(two*(one+S))
    br_r = -(dBeRR2*Qr + BeRR2*(QD_u*dD - Qu*dRR2/RR2))/(two*(one+S)*RR2)
    bz = Be*Qu/(one+S)
    zero = wp.float64(0.0)
    return vec8d(br_r*x, br_r*y, bz, zero, zero, zero, psi, zero)


@wp.func
def uniform_field(pos: wp.vec3d, p: wp.array(dtype=wp.float64)):
    """Analytic controls: B = (p[2], p[3], p[4]), E = (p[5], p[6], p[7]); walls p[0], p[1]."""
    return vec8d(p[2], p[3], p[4], p[5], p[6], p[7], wp.float64(0.0), wp.float64(0.0))


# ---------------------------------------------------------------- pusher factory
@wp.func
def drift_event(r0: wp.vec3d, u: wp.vec3d, s_max: wp.float64, Z: wp.float64, Rw: wp.float64):
    """Earliest hit on [0, s_max]: returns (s, code) in a vec2d-like pair; code 0 none."""
    best = s_max + wp.float64(1.0)
    code = wp.float64(0.0)
    z1 = r0[2] + u[2]*s_max
    if z1 >= Z and r0[2] < Z and u[2] > wp.float64(0.0):
        s = (Z - r0[2])/u[2]
        if s < best:
            best = s
            code = wp.float64(1.0)
    if z1 <= -Z and r0[2] > -Z and u[2] < wp.float64(0.0):
        s = (-Z - r0[2])/u[2]
        if s < best:
            best = s
            code = wp.float64(2.0)
    x1 = r0[0] + u[0]*s_max
    y1 = r0[1] + u[1]*s_max
    rr0 = r0[0]*r0[0] + r0[1]*r0[1]
    if x1*x1 + y1*y1 >= Rw*Rw and rr0 < Rw*Rw:
        A = u[0]*u[0] + u[1]*u[1]
        B = r0[0]*u[0] + r0[1]*u[1]
        C = rr0 - Rw*Rw
        s = (-B + wp.sqrt(B*B - A*C))/A
        if s < best:
            best = s
            code = wp.float64(3.0)
    return wp.vec2d(best, code)



_KERNELS = {}


def make_push(field):
    """One kernel per field function (memoised)."""
    if field in _KERNELS:
        return _KERNELS[field]

    @wp.kernel(enable_backward=False, module="unique")
    def push(x: wp.array(dtype=wp.vec3d), v: wp.array(dtype=wp.vec3d), t: wp.array(dtype=wp.float64),
             status: wp.array(dtype=int), xh: wp.array(dtype=wp.vec3d), vh: wp.array(dtype=wp.vec3d),
             th: wp.array(dtype=wp.float64), cross: wp.array2d(dtype=int), psis: wp.array(dtype=int),
             cyc: wp.array(dtype=int), negf: wp.array(dtype=int), tret: wp.array2d(dtype=wp.float64),
             p: wp.array(dtype=wp.float64), Z: wp.float64, Rw: wp.float64, qm: wp.float64, dt: wp.float64,
             steps: int, tcap: wp.float64, nstop: int):
        i = wp.tid()
        if status[i] != 0:
            return
        r = x[i]
        u = v[i]
        tt = t[i]
        half = dt*wp.float64(0.5)
        ps = psis[i]
        nc = cyc[i]
        nf = negf[i]
        for j in range(steps):
            if tt >= tcap:
                break
            ev = drift_event(r, u, half, Z, Rw)
            if ev[1] > wp.float64(0.0):
                status[i] = int(ev[1])
                xh[i] = r + u*ev[0]
                vh[i] = u
                th[i] = tt + ev[0]
                break
            mid = r + u*half
            f = field(mid, p)
            b = wp.vec3d(f[0], f[1], f[2])
            e = wp.vec3d(f[3], f[4], f[5])
            um = u + e*(qm*half)
            hb = b*(qm*half)
            w = um + wp.cross(um, hb)
            up = um + wp.cross(w, hb)*(wp.float64(2.0)/(wp.float64(1.0)+wp.dot(hb, hb)))
            un = up + e*(qm*half)
            ev2 = drift_event(mid, un, half, Z, Rw)
            if ev2[1] > wp.float64(0.0):
                status[i] = int(ev2[1])
                xh[i] = mid + un*ev2[0]
                vh[i] = un
                th[i] = tt + half + ev2[0]
                break
            rn = mid + un*half
            # psi = 0 crossings, sign at successive midpoints
            sg = int(1)
            if f[6] < wp.float64(0.0):
                sg = int(-1)
            if ps != 0 and sg != ps:
                if sg > 0:
                    cross[i, 0] = cross[i, 0] + 1
                else:
                    cross[i, 1] = cross[i, 1] + 1
            ps = sg
            # midplane cycles
            if r[2] >= wp.float64(0.0) and rn[2] < wp.float64(0.0):
                nf = int(1)
            if r[2] < wp.float64(0.0) and rn[2] >= wp.float64(0.0) and nf == 1:
                nf = int(0)
                nc = nc + 1
                tr = tt + dt*(-r[2])/(rn[2]-r[2])
                if nc == 1:
                    tret[i, 0] = tr
                if nc == nstop:
                    tret[i, 1] = tr
            r = rn
            u = un
            tt = tt + dt
            if nstop > 0 and nc >= nstop:
                status[i] = int(4)
                break
        x[i] = r
        v[i] = u
        t[i] = tt
        psis[i] = ps
        cyc[i] = nc
        negf[i] = nf

    _KERNELS[field] = push
    return push


class Tracker:
    """Host wrapper: arrays on the device, chunked advance with a check() between chunks."""

    def __init__(self, kernel, params, Z, Rw, qm, device="cuda:0"):
        self.k, self.Z, self.Rw, self.qm, self.dev = kernel, float(Z), float(Rw), float(qm), device
        self.p = wp.array(np.asarray(params, np.float64), dtype=wp.float64, device=device)

    def run(self, x, v, dt, tcap, nstop=0, chunk=512, check=None, t0=None, nsteps=None):
        """Advance to tcap (all stopped or t >= tcap), or exactly nsteps steps if given (tcap then ignored)."""
        n = len(x)
        if nsteps is not None:
            tcap = 1e300
        d = self.dev
        A = lambda a, ty: wp.array(np.ascontiguousarray(a), dtype=ty, device=d)
        s = dict(x=A(x, wp.vec3d), v=A(v, wp.vec3d), t=A(np.zeros(n) if t0 is None else t0, wp.float64),
                 status=wp.zeros(n, dtype=int, device=d), xh=wp.zeros(n, dtype=wp.vec3d, device=d),
                 vh=wp.zeros(n, dtype=wp.vec3d, device=d), th=wp.zeros(n, dtype=wp.float64, device=d),
                 cross=wp.zeros((n, 2), dtype=int, device=d), psis=wp.zeros(n, dtype=int, device=d),
                 cyc=wp.zeros(n, dtype=int, device=d), negf=wp.zeros(n, dtype=int, device=d),
                 tret=wp.zeros((n, 2), dtype=wp.float64, device=d))
        done = 0
        while True:
            m = chunk if nsteps is None else min(chunk, nsteps-done)
            wp.launch(self.k, dim=n, inputs=[s["x"], s["v"], s["t"], s["status"], s["xh"], s["vh"], s["th"],
                                             s["cross"], s["psis"], s["cyc"], s["negf"], s["tret"], self.p,
                                             self.Z, self.Rw, self.qm, float(dt), int(m), float(tcap),
                                             int(nstop)], device=d)
            wp.synchronize_device(d)
            done += m
            if check is not None:
                check()
            st = s["status"].numpy()
            if nsteps is not None:
                if done >= nsteps or np.all(st != 0):
                    break
                continue
            tt = s["t"].numpy()
            if np.all((st != 0) | (tt >= tcap*(1-1e-12)-0.5*dt)):
                break
        return {k: a.numpy() for k, a in s.items()}


# ---------------------------------------------------------------- host RK4 for the QeQ (spec 3.1 step 5)
def sn_rk4(x, v, p, qm, dt, tcap, Z, Rw, nstop, check=None):
    """Vectorised classical RK4 of dx/dt = v, dv/dt = qm v x B on the host; same events and cycle rules."""
    def acc(X, V):
        r = np.hypot(X[:, 0], X[:, 1])
        _, Br, Bz = sn_host(r, X[:, 2], p)
        rs = np.where(r > 0, r, 1.)
        B = np.stack([np.where(r > 0, Br*X[:, 0]/rs, 0.), np.where(r > 0, Br*X[:, 1]/rs, 0.), Bz], 1)
        return qm*np.cross(V, B)
    x, v = x.copy(), v.copy()
    n = len(x)
    status = np.zeros(n, int)
    th = np.zeros(n)
    cyc = np.zeros(n, int)
    negf = np.zeros(n, int)
    tret = np.zeros((n, 2))
    t = 0.
    step = 0
    while t < tcap-0.5*dt:
        a = status == 0
        if not a.any():
            break
        X, V = x[a], v[a]
        k1x, k1v = V, acc(X, V)
        k2x, k2v = V+dt/2*k1v, acc(X+dt/2*k1x, V+dt/2*k1v)
        k3x, k3v = V+dt/2*k2v, acc(X+dt/2*k2x, V+dt/2*k2v)
        k4x, k4v = V+dt*k3v, acc(X+dt*k3x, V+dt*k3v)
        Xn = X+dt/6*(k1x+2*k2x+2*k3x+k4x)
        Vn = V+dt/6*(k1v+2*k2v+2*k3v+k4v)
        idx = np.flatnonzero(a)
        rn = np.hypot(Xn[:, 0], Xn[:, 1])
        for kk, i in enumerate(idx):
            z0, z1 = X[kk, 2], Xn[kk, 2]
            if z1 >= Z or z1 <= -Z or rn[kk] >= Rw:
                fz = (np.sign(z1)*Z-z0)/(z1-z0) if abs(z1) >= Z else 2.
                r0 = math.hypot(X[kk, 0], X[kk, 1])
                fr = (Rw-r0)/(rn[kk]-r0) if rn[kk] >= Rw else 2.
                if fz <= fr:
                    status[i] = 1 if z1 > 0 else 2
                    th[i] = t+fz*dt
                else:
                    status[i] = 3
                    th[i] = t+fr*dt
                continue
            if z0 >= 0 > z1:
                negf[i] = 1
            if z0 < 0 <= z1 and negf[i] == 1:
                negf[i] = 0
                cyc[i] += 1
                tr = t+dt*(-z0)/(z1-z0)
                if cyc[i] == 1:
                    tret[i, 0] = tr
                if cyc[i] == nstop:
                    tret[i, 1] = tr
                if cyc[i] >= nstop:
                    status[i] = 4
            x[i], v[i] = Xn[kk], Vn[kk]
        t += dt
        step += 1
        if check is not None and step % 512 == 0:
            check()
    return dict(x=x, v=v, status=status, th=th, cyc=cyc, tret=tret, t=np.full(n, t))
