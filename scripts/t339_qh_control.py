"""T-339 stage 1-2 of 6. Exact quasi-helical (QH) vacuum guiding-centre control and the bridges to the lab's alpha
reduction (spec: notes/t339_t340_validation_specs.md section 1, build-order rows 1 and 2 of the 1.6 table).

Field (spec 1.2 item 1). Boozer, I = 0, G constant; psi = toroidal flux / 2 pi, s = psi / psi_a, chi = theta - N zeta,
x = sqrt(s) cos chi, y = sqrt(s) sin chi;  B = Bc (1 + h x + delta cos k zeta), N = 4, iota = 1.24, D = N - iota,
h = 0.12, k = 4. LP normalisation: a = 1.7 m, Bc = 5.7 T, R = 8a, psi_a = Bc a^2 / 2, G = Bc R. Lab (Bader and D37)
normalisation: J_n = int_0^1 ds <b^-n>, Bc = 5.86 J2/J1, a^3 = 444 / (16 pi^2 J2), R = 8a, frozen at delta = 0.

Orbit (item 2). Hat units divide by q psi_a: p = P/(q psi_a) = D s + mh G w, w = u/B, mh = m/(q psi_a),
mu_hat = mu/(q psi_a), U = mu_hat + mh w^2 B, H_hat = mh u^2/2 + mu_hat B + Phi(s)/psi_a, Phi = ph1 s + ph2 s^2 (V).
    zeta' = u B / G,  p' = U Bc k delta sin k zeta,  x' = (D zeta' - Phi_s/psi_a) y,
    y' = -(D zeta' - Phi_s/psi_a) x + U Bc h / 2.
Step (item 3): the divided-difference midpoint, iterated to a scaled residual <= 3e-14 (A in rad, C as x, dP / D as
s), at most 10 iterations, then the step is halved (counted). Delta H cancels algebraically. Wall: both endpoints
and, on an outward-to-inward turn above s = 0.9, the cubic Hermite maximum; the first crossing is located by
bisection in time from the step start to 1e-5 in s.

Exact symmetry (item 4), the independent nonzero control by quadrature (item 5), the phase-volume check (1.5),
the legacy bridges 9a-9c and the thermal Lorentz gate (item 10) are host functions below; gates follow the 1.5
blocking table, orders 0-2. Hard stop after order 2.

Streams: Philox 3,390,000-3,399,999 (unused elsewhere): orbit decks host default_rng([3,390,000 + k]); strip kicks
3,391,000 + k; Lorentz kicks 3,392,000 + k; speed-history gates reuse T-297 inputs (3,393,000 + k for the shared
stream); T-307 / T-311 adapter streams 3,394,000 + k. Mode (Rule W launcher, GPU slot): gates.
"""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402
from t271_paths import philox, uniform, verify_rng  # noqa: E402
import t276_alpha as ta  # noqa: E402
from t276_alpha import interp  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t339"
BACKUP = MIRROR/"t339"
GATES = CACHE/"gates.json"
OUT = ROOT/"findings/t339_qh_control.json"

QE = ta.E_CH
AMU = ta.AMU
M_ALPHA = ta.M_ALPHA*AMU
Z_ALPHA = 2
NFP, IOTA = 4, 1.24
DD = NFP-IOTA
H_HEL, K_RIP = .12, 4
STEP_M = .45
E_LP, E_LAB = 3500., 3520.
TI, RES, FINE = ta.T_KEV, ta.RES, ta.FINE
STREAM0 = 3_390_000
TOL = 3e-14
MAXIT = 10
S_NEAR = .9
S_RES = 1e-5

vec8d = wp.types.vector(length=8, dtype=wp.float64)


# ---------------------------------------------------------------- field and units (host)

def J_analytic(n, h=H_HEL):
    if n == 1:
        return 2/h**2*(1-math.sqrt(1-h*h))
    if n == 2:
        return 2/h**2*(1/math.sqrt(1-h*h)-1)
    raise ValueError(n)


def J_quad(n, h=H_HEL, delta=0., k=K_RIP, ns=64, nchi=256, nz=64):
    """int_0^1 ds <b^-n>_{chi, zeta} by Gauss-Legendre in s and the periodic trapezoid in both angles."""
    xs, ws = np.polynomial.legendre.leggauss(ns)
    s = .5*(xs+1)
    chi = 2*math.pi*np.arange(nchi)/nchi
    z = 2*math.pi*np.arange(nz)/nz
    b = 1+h*np.sqrt(s)[:, None, None]*np.cos(chi)[None, :, None]+delta*np.cos(k*z)[None, None, :]
    return float(.5*np.sum(ws*np.mean(b**-n, axis=(1, 2))))


def norm(kind, delta=0., k=K_RIP):
    """Normalisation constants. Lab constants are frozen at delta = 0 (spec)."""
    if kind == "lp":
        a, Bc = 1.7, 5.7
    elif kind == "lab":
        J1, J2 = J_analytic(1), J_analytic(2)
        Bc = 5.86*J2/J1
        a = (444/(16*math.pi**2*J2))**(1/3)
    else:
        raise ValueError(kind)
    R = 8*a
    return dict(kind=kind, a=a, Bc=Bc, R=R, G=Bc*R, psi_a=Bc*a*a/2, h=H_HEL, delta=float(delta), k=float(k),
                D=DD, ph1=0., ph2=0.)


def b_of(x, zeta, nm):
    return 1+nm["h"]*x+nm["delta"]*np.cos(nm["k"]*zeta)


def species_alpha(e_kev):
    v = math.sqrt(2*e_kev*1e3*QE/M_ALPHA)
    return dict(m=M_ALPHA, q=Z_ALPHA*QE, v=v, E=e_kev*1e3*QE)


def init_state(nm, sp, x, y, zeta, xi):
    """Rows (x, y, zeta, p_hat, mu_hat, t) and per-path mh, H_hat."""
    x, y, zeta, xi = (np.asarray(v, float) for v in np.broadcast_arrays(x, y, zeta, xi))
    qpa = sp["q"]*nm["psi_a"]
    B = nm["Bc"]*b_of(x, zeta, nm)
    s = x*x+y*y
    u = xi*sp["v"]
    w = u/B
    mh = sp["m"]/qpa
    mu = sp["m"]*sp["v"]**2*(1-xi*xi)/(2*B)/qpa
    p = nm["D"]*s+mh*nm["G"]*w
    st = np.stack([x, y, zeta, p, mu, np.zeros_like(x)], 1)
    H = mh*u*u/2+mu*B+(nm["ph1"]*s+nm["ph2"]*s*s)/nm["psi_a"]
    return st, np.full(len(x), mh), H


def derived(st, mh, nm):
    """s, B, w, u, U, H_hat for host rows."""
    x, y, z, p, mu = st[:, 0], st[:, 1], st[:, 2], st[:, 3], st[:, 4]
    s = x*x+y*y
    B = nm["Bc"]*b_of(x, z, nm)
    w = (p-nm["D"]*s)/(mh*nm["G"])
    u = w*B
    U = mu+mh*w*w*B
    H = mh*u*u/2+mu*B+(nm["ph1"]*s+nm["ph2"]*s*s)/nm["psi_a"]
    return dict(s=s, B=B, w=w, u=u, U=U, H=H)


def rhs_host(t, Y, mu, mh, nm):
    x, y, z, p = Y
    s = x*x+y*y
    B = nm["Bc"]*(1+nm["h"]*x+nm["delta"]*math.cos(nm["k"]*z))
    w = (p-nm["D"]*s)/(mh*nm["G"])
    u = w*B
    U = mu+mh*w*w*B
    zd = u*B/nm["G"]
    rot = nm["D"]*zd-(nm["ph1"]+2*nm["ph2"]*s)/nm["psi_a"]
    return [rot*y, -rot*x+U*nm["Bc"]*nm["h"]/2, zd, U*nm["Bc"]*nm["k"]*nm["delta"]*math.sin(nm["k"]*z)]


def H_host(Y, mu, mh, nm):
    x, y, z, p = Y
    s = x*x+y*y
    B = nm["Bc"]*(1+nm["h"]*x+nm["delta"]*math.cos(nm["k"]*z))
    w = (p-nm["D"]*s)/(mh*nm["G"])
    return mh*(w*B)**2/2+mu*B+(nm["ph1"]*s+nm["ph2"]*s*s)/nm["psi_a"]


# ---------------------------------------------------------------- device: reversible step and wall search

@wp.func
def sincf(z: wp.float64):
    if wp.abs(z) < wp.float64(1.0e-4):
        z2 = z*z
        return wp.float64(1.0)-z2/wp.float64(6.0)+z2*z2/wp.float64(120.0)
    return wp.sin(z)/z


@wp.func
def bmag(x: wp.float64, zt: wp.float64, Bc: wp.float64, h: wp.float64, dl: wp.float64, k: wp.float64):
    return Bc*(wp.float64(1.0)+h*x+dl*wp.cos(k*zt))


@wp.func
def gstep(x0: wp.float64, y0: wp.float64, z0: wp.float64, p0: wp.float64, mu: wp.float64, mh: wp.float64,
          dt: wp.float64, Bc: wp.float64, h: wp.float64, dl: wp.float64, k: wp.float64, G: wp.float64,
          D: wp.float64, ph1: wp.float64, ph2: wp.float64, psa: wp.float64):
    """One divided-difference midpoint step. Returns (x1, y1, z1, p1, iterations, converged, 0, 0)."""
    half = wp.float64(0.5)
    two = wp.float64(2.0)
    one = wp.float64(1.0)
    s0 = x0*x0+y0*y0
    B0 = bmag(x0, z0, Bc, h, dl, k)
    w0 = (p0-D*s0)/(mh*G)
    u0 = w0*B0
    A = dt*u0*B0/G
    F = dt*(mu+mh*u0*w0)
    L = D*A-dt*(ph1+two*ph2*s0)/psa
    C = F*Bc*h*half
    dP = F*Bc*dl*k*wp.sin(k*z0)
    x1 = x0+L*y0
    y1 = y0-L*x0+C
    z1 = z0+A
    p1 = p0+dP
    conv = wp.float64(0.0)
    its = wp.float64(0.0)
    for it in range(MAXIT):
        its = its+one
        s1 = x1*x1+y1*y1
        B1 = bmag(x1, z1, Bc, h, dl, k)
        w1 = (p1-D*s1)/(mh*G)
        u1 = w1*B1
        ub = half*(u0+u1)
        Bb = half*(B0+B1)
        wb = half*(w0+w1)
        An = dt*ub*Bb/G
        Fn = dt*(mu+mh*ub*wb)
        Ln = D*An-dt*(ph1+ph2*(s0+s1))/psa
        Cn = Fn*Bc*h*half
        ka = k*An*half
        dPn = Fn*Bc*dl*k*wp.sin(k*z0+ka)*sincf(ka)
        hl = half*Ln
        xb = (x0+hl*(y0+half*Cn))/(one+hl*hl)
        yb = y0+half*Cn-hl*xb
        res = wp.max(wp.abs(An-A), wp.max(wp.abs(Cn-C), wp.abs(dPn-dP)/D))
        A = An
        C = Cn
        dP = dPn
        x1 = two*xb-x0
        y1 = two*yb-y0
        z1 = z0+An
        p1 = p0+dPn
        if res <= wp.float64(wp.static(TOL)):
            conv = one
            break
    return vec8d(x1, y1, z1, p1, its, conv, wp.float64(0.0), wp.float64(0.0))


@wp.func
def advance(x0: wp.float64, y0: wp.float64, z0: wp.float64, p0: wp.float64, mu: wp.float64, mh: wp.float64,
            dt: wp.float64, Bc: wp.float64, h: wp.float64, dl: wp.float64, k: wp.float64, G: wp.float64,
            D: wp.float64, ph1: wp.float64, ph2: wp.float64, psa: wp.float64):
    """Advance by dt with halving on non-convergence. Returns (x, y, z, p, iterations, retries, ok, 0)."""
    zero = wp.float64(0.0)
    half = wp.float64(0.5)
    x = x0
    y = y0
    z = z0
    p = p0
    rem = dt
    hs = dt
    its = zero
    ret = zero
    ok = wp.float64(1.0)
    guard = int(0)
    while rem != zero:
        guard = guard+1
        if guard > 100000:
            ok = zero
            break
        if wp.abs(hs) > wp.abs(rem):
            hs = rem
        r = gstep(x, y, z, p, mu, mh, hs, Bc, h, dl, k, G, D, ph1, ph2, psa)
        its = its+r[4]
        if r[5] > half:
            x = r[0]
            y = r[1]
            z = r[2]
            p = r[3]
            rem = rem-hs
        else:
            hs = hs*half
            ret = ret+wp.float64(1.0)
            if ret > wp.float64(40.0):
                ok = zero
                break
    return vec8d(x, y, z, p, its, ret, ok, zero)


@wp.func
def sdot(x: wp.float64, y: wp.float64, z: wp.float64, p: wp.float64, mu: wp.float64, mh: wp.float64,
         Bc: wp.float64, h: wp.float64, dl: wp.float64, k: wp.float64, G: wp.float64, D: wp.float64):
    s = x*x+y*y
    B = bmag(x, z, Bc, h, dl, k)
    w = (p-D*s)/(mh*G)
    return y*(mu+mh*w*w*B)*Bc*h


@wp.func
def hamil(x: wp.float64, y: wp.float64, z: wp.float64, p: wp.float64, mu: wp.float64, mh: wp.float64,
          Bc: wp.float64, h: wp.float64, dl: wp.float64, k: wp.float64, G: wp.float64, D: wp.float64,
          ph1: wp.float64, ph2: wp.float64, psa: wp.float64):
    s = x*x+y*y
    B = bmag(x, z, Bc, h, dl, k)
    w = (p-D*s)/(mh*G)
    u = w*B
    return wp.float64(0.5)*mh*u*u+mu*B+(ph1*s+ph2*s*s)/psa


@wp.func
def hermite_max(s0: wp.float64, s1: wp.float64, d0: wp.float64, d1: wp.float64, T: wp.float64):
    """Max over theta in [0, 1] of the cubic Hermite through (s0, d0) and (s1, d1) on a step of length T; returns
    (max, theta at max)."""
    a = wp.float64(6.0)*s0+wp.float64(3.0)*T*d0-wp.float64(6.0)*s1+wp.float64(3.0)*T*d1
    b = -wp.float64(6.0)*s0-wp.float64(4.0)*T*d0+wp.float64(6.0)*s1-wp.float64(2.0)*T*d1
    c = T*d0
    best = wp.max(s0, s1)
    tb = wp.float64(0.0)
    if s1 > s0:
        tb = wp.float64(1.0)
    for r in range(2):
        th = wp.float64(-1.0)
        if wp.abs(a) < wp.float64(1.0e-300):
            if wp.abs(b) > wp.float64(1.0e-300):
                th = -c/b
        else:
            disc = b*b-wp.float64(4.0)*a*c
            if disc >= wp.float64(0.0):
                sq = wp.sqrt(disc)
                if r == 0:
                    th = (-b+sq)/(wp.float64(2.0)*a)
                else:
                    th = (-b-sq)/(wp.float64(2.0)*a)
        if th > wp.float64(0.0) and th < wp.float64(1.0):
            t2 = th*th
            t3 = t2*th
            sv = (wp.float64(2.0)*t3-wp.float64(3.0)*t2+wp.float64(1.0))*s0+(t3-wp.float64(2.0)*t2+th)*T*d0 + \
                (-wp.float64(2.0)*t3+wp.float64(3.0)*t2)*s1+(t3-t2)*T*d1
            if sv > best:
                best = sv
                tb = th
    return wp.vec2d(best, tb)


@wp.kernel
def gc_run(st: wp.array2d(dtype=wp.float64), mhs: wp.array(dtype=wp.float64), H0: wp.array(dtype=wp.float64),
           P0: wp.array(dtype=wp.float64),
           dts: wp.array(dtype=wp.float64), status: wp.array(dtype=int), hit: wp.array2d(dtype=wp.float64),
           stats: wp.array2d(dtype=wp.float64), rec: wp.array3d(dtype=wp.float64), rec_every: int, nrec: int,
           Bc: wp.float64, h: wp.float64, dl: wp.float64, k: wp.float64, G: wp.float64, D: wp.float64,
           ph1: wp.float64, ph2: wp.float64, psa: wp.float64, wall: int, start: int, n: int, sgn: wp.float64):
    i = wp.tid()
    if status[i] != 0:
        return
    x = st[i, 0]
    y = st[i, 1]
    z = st[i, 2]
    p = st[i, 3]
    mu = st[i, 4]
    t = st[i, 5]
    mh = mhs[i]
    dt = dts[i]*sgn
    one = wp.float64(1.0)
    zero = wp.float64(0.0)
    half = wp.float64(0.5)
    for j in range(n):
        r = advance(x, y, z, p, mu, mh, dt, Bc, h, dl, k, G, D, ph1, ph2, psa)
        stats[i, 0] = stats[i, 0]+r[4]
        stats[i, 1] = stats[i, 1]+r[5]
        if r[6] < half:
            status[i] = 2
            break
        x1 = r[0]
        y1 = r[1]
        z1 = r[2]
        p1 = r[3]
        s0 = x*x+y*y
        s1 = x1*x1+y1*y1
        crossed = int(0)
        hi = dt
        if wall != 0:
            if s1 >= one:
                crossed = 1
            else:
                d0 = sdot(x, y, z, p, mu, mh, Bc, h, dl, k, G, D)
                d1 = sdot(x1, y1, z1, p1, mu, mh, Bc, h, dl, k, G, D)
                if d0 > zero and d1 < zero and wp.max(s0, s1) > wp.float64(wp.static(S_NEAR)):
                    hm = hermite_max(s0, s1, d0, d1, dt)
                    if hm[0] >= one-wp.float64(1.0e-6):
                        stats[i, 6] = stats[i, 6]+one
                        q = advance(x, y, z, p, mu, mh, dt*hm[1], Bc, h, dl, k, G, D, ph1, ph2, psa)
                        if q[0]*q[0]+q[1]*q[1] >= one:
                            crossed = 1
                            hi = dt*hm[1]
        if crossed == 1:
            lo = zero
            slo = s0
            shi = one
            qh = advance(x, y, z, p, mu, mh, hi, Bc, h, dl, k, G, D, ph1, ph2, psa)
            shi = qh[0]*qh[0]+qh[1]*qh[1]
            for b in range(80):
                if shi-slo <= wp.float64(wp.static(S_RES)):
                    break
                md = half*(lo+hi)
                qm = advance(x, y, z, p, mu, mh, md, Bc, h, dl, k, G, D, ph1, ph2, psa)
                sm = qm[0]*qm[0]+qm[1]*qm[1]
                if sm >= one:
                    hi = md
                    shi = sm
                    qh = qm
                else:
                    lo = md
                    slo = sm
            status[i] = 1
            hit[i, 0] = t+hi
            hit[i, 1] = slo
            hit[i, 2] = shi
            hit[i, 3] = wp.float64(start+j+1)
            x = qh[0]
            y = qh[1]
            z = qh[2]
            p = qh[3]
            t = t+hi
            break
        x = x1
        y = y1
        z = z1
        p = p1
        t = t+dt
        stats[i, 2] = stats[i, 2]+one
        hh = hamil(x, y, z, p, mu, mh, Bc, h, dl, k, G, D, ph1, ph2, psa)
        stats[i, 3] = wp.max(stats[i, 3], wp.abs(hh-H0[i])/wp.abs(H0[i]))
        stats[i, 4] = wp.max(stats[i, 4], wp.abs(p-P0[i]))
        stats[i, 5] = wp.max(stats[i, 5], s1)
        g = start+j+1
        if rec_every > 0:
            if g % rec_every == 0:
                kr = g // rec_every
                if kr < nrec:
                    rec[i, kr, 0] = s1
                    rec[i, kr, 1] = z
                    rec[i, kr, 2] = x
                    rec[i, kr, 3] = y
    st[i, 0] = x
    st[i, 1] = y
    st[i, 2] = z
    st[i, 3] = p
    st[i, 5] = t


# ---------------------------------------------------------------- device: speed (T-297 update), pitch kicks

@wp.kernel
def speed_run(vs: wp.array(dtype=wp.vec3), status: wp.array(dtype=int), step_at: wp.array(dtype=int),
              ystop: wp.array(dtype=float), base64: wp.array2d(dtype=wp.float64),
              snap64: wp.array2d(dtype=wp.float64), fatal: wp.array(dtype=int), table: wp.array(dtype=wp.vec3),
              te2: wp.array(dtype=wp.vec3), td2: wp.array(dtype=wp.vec3), tt2: wp.array(dtype=wp.vec3),
              stream: int, start: int, n: int, m: int, dt: float, rnorm: float, sign: float, yh: float,
              ulim2: float):
    """The T-297 / T-307 speed update, closed (no sink) to the 45 keV handoff, with its FP64 rate heats and Euler
    bias; Philox (particle, (start + j) m + q, stream, FINE) as in T-297."""
    i = wp.tid()
    if status[i] != 0 or fatal[i] != 0:
        return
    v = vs[i]
    dy = wp.float64(0.0)
    de = wp.float64(0.0)
    dd = wp.float64(0.0)
    dtt = wp.float64(0.0)
    db = wp.float64(0.0)
    for j in range(n):
        a = wp.dot(v, v)
        if not (a < ulim2):
            fatal[i] = 1
            break
        pos = wp.sqrt(a)*float(wp.static(RES))
        k = int(pos)
        f = pos-float(k)
        z = interp(table, k, f)
        we = interp(te2, k, f)
        wd = interp(td2, k, f)
        wt = interp(tt2, k, f)
        de = de+wp.float64((2.0*we[0]*a-we[1]-2.0*we[2])*dt)
        dd = dd+wp.float64((2.0*wd[0]*a-wd[1]-2.0*wd[2])*dt)
        dtt = dtt+wp.float64((2.0*wt[0]*a-wt[1]-2.0*wt[2])*dt)
        dy = dy+wp.float64(a)*wp.float64(dt)
        db = db+wp.float64(z[0]*z[0]*a*dt*dt)
        g = wp.vec3(0.0, 0.0, 0.0)
        for q in range(m):
            u0, u1, u2, u3 = philox(i, (start+j)*m+q, stream, wp.static(FINE))
            radius = wp.sqrt(-2.0*wp.log(uniform(u0)))
            phase = 6.283185307179586*uniform(u1)
            gz = wp.sqrt(-2.0*wp.log(uniform(u2)))*wp.cos(6.283185307179586*uniform(u3))
            g = g+wp.vec3(radius*wp.cos(phase), radius*wp.sin(phase), gz)
        g = g*(rnorm*sign)
        p = wp.sqrt(z[1]*dt)
        t = wp.sqrt(z[2]*dt)
        v = v*(1.0-z[0]*dt+(p-t)*wp.dot(g, v)/wp.max(a, 1.e-20))+g*t
        yn = wp.dot(v, v)
        if not (yn < ulim2):
            fatal[i] = 1
            break
        if yn <= yh:
            status[i] = 2
            step_at[i] = start+j+1
            ystop[i] = yn
            snap64[i, 0] = base64[i, 0]+dy
            snap64[i, 1] = base64[i, 1]+de
            snap64[i, 2] = base64[i, 2]+dd
            snap64[i, 3] = base64[i, 3]+dtt
            snap64[i, 4] = base64[i, 4]+db
            break
    vs[i] = v
    base64[i, 0] = base64[i, 0]+dy
    base64[i, 1] = base64[i, 1]+de
    base64[i, 2] = base64[i, 2]+dd
    base64[i, 3] = base64[i, 3]+dtt
    base64[i, 4] = base64[i, 4]+db


@wp.func
def pitch_kick(xi: wp.float64, dq: wp.float64, i: int, j: int, stream: int):
    """Angular operator: rho = hypot(g1, g2), d = rho sqrt(dq), xi' = xi cos d + sqrt(1 - xi^2) sin d g1 / rho."""
    u0, u1, u2, u3 = philox(i, j, stream, 0)
    rho = wp.sqrt(-wp.float64(2.0)*wp.log(wp.float64(uniform(u0))))
    cz = wp.cos(wp.float64(6.283185307179586)*wp.float64(uniform(u1)))
    d = rho*wp.sqrt(dq)
    st = wp.max(wp.float64(1.0)-xi*xi, wp.float64(0.0))
    return xi*wp.cos(d)+wp.sqrt(st)*wp.sin(d)*cz


@wp.kernel
def lorentz_run(xi: wp.array(dtype=wp.float64), dq: wp.float64, stream: int, start: int, n: int):
    i = wp.tid()
    x = xi[i]
    for j in range(n):
        x = pitch_kick(x, dq, i, start+j, stream)
    xi[i] = x


@wp.kernel
def strip_run(chi: wp.array(dtype=wp.float64), u: wp.array(dtype=wp.float64), mu: wp.array(dtype=wp.float64),
              status: wp.array(dtype=int), step_at: wp.array(dtype=int), occ: wp.array(dtype=wp.float64),
              thr: wp.array(dtype=wp.float64), its: wp.array(dtype=wp.float64), v: wp.float64, m: wp.float64,
              Bc: wp.float64, hs: wp.float64, G: wp.float64, D: wp.float64, dt: wp.float64, dq: wp.float64,
              lam_lo: wp.float64, lam_hi: wp.float64, bmin: wp.float64, mode: int, hz: wp.float64, stream: int,
              start: int, n: int):
    """Direct mirror streaming at fixed s, delta = Phi = 0: chi' = -D u B / G, u' = mu D B B_chi / (m G), the
    energy-conserving divided-difference midpoint; one pitch kick per step. mode 0: black strip (first entry after a
    kick); mode 1: constant hazard hz per second while lambda is in the strip, Exp(1) threshold."""
    i = wp.tid()
    if status[i] != 0:
        return
    c = chi[i]
    uu = u[i]
    mm = mu[i]
    half = wp.float64(0.5)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    oc = occ[i]
    ni = its[i]
    for j in range(n):
        g = start+j+1
        B0 = Bc*(one+hs*wp.cos(c))
        if mode == 1:
            lam0 = two*mm*bmin/(m*v*v)
            if lam0 >= lam_lo and lam0 < lam_hi:
                oc = oc+hz*dt
                if oc >= thr[i]:
                    status[i] = 3
                    step_at[i] = g
                    break
        A = -D*dt*uu*B0/G
        du = dt*mm*D*B0*(-Bc*hs*wp.sin(c))/(m*G)
        for it in range(30):
            ni = ni+one
            c1 = c+A
            u1 = uu+du
            B1 = Bc*(one+hs*wp.cos(c1))
            ub = half*(uu+u1)
            Bb = half*(B0+B1)
            An = -D*dt*ub*Bb/G
            dBdc = -Bc*hs*wp.sin(c+half*An)*sincf(half*An)
            dun = dt*mm*D*Bb*dBdc/(m*G)
            res = wp.abs(An-A)+wp.abs(dun-du)/v
            A = An
            du = dun
            if res <= wp.float64(1.0e-14):
                break
        c = c+A
        uu = uu+du
        B = Bc*(one+hs*wp.cos(c))
        xn = pitch_kick(uu/v, dq, i, g, stream)
        uu = v*xn
        mm = m*v*v*(one-xn*xn)/(two*B)
        if mode == 0:
            lam = (one-xn*xn)*bmin/B
            if lam >= lam_lo and lam < lam_hi:
                status[i] = 3
                step_at[i] = g
                break
    chi[i] = c
    u[i] = uu
    mu[i] = mm
    occ[i] = oc
    its[i] = ni


# ---------------------------------------------------------------- host drivers

def check_none():
    return None


class Orbits:
    """A batch of guiding centres on the GPU."""

    def __init__(self, nm, st, mh, H, dt, wall=True, rec_every=0, nrec=0, device="cuda:0"):
        self.nm, self.dev = nm, device
        self.n = len(st)
        A = lambda x, dtp=wp.float64: wp.array(np.ascontiguousarray(x), dtype=dtp, device=device)
        self.st, self.mh, self.H0, self.P0 = A(st), A(mh), A(H), A(np.asarray(st)[:, 3])
        self.dt = A(np.broadcast_to(np.asarray(dt, float), (self.n,)))
        self.status = A(np.zeros(self.n, np.int32), int)
        self.hit = A(np.full((self.n, 4), -1.))
        self.stats = A(np.zeros((self.n, 8)))
        self.rec_every, self.nrec = int(rec_every), int(max(nrec, 1))
        self.rec = A(np.full((self.n, self.nrec, 4), np.nan))
        self.wall = int(wall)
        self.steps = 0

    def advance(self, nsteps, block=256, check=check_none, sign=1.):
        nm = self.nm
        f = wp.float64
        done = 0
        while done < nsteps:
            k = min(block, nsteps-done)
            wp.launch(gc_run, dim=self.n, inputs=[self.st, self.mh, self.H0, self.P0, self.dt, self.status, self.hit,
                                                  self.stats, self.rec, self.rec_every, self.nrec, f(nm["Bc"]),
                                                  f(nm["h"]), f(nm["delta"]), f(nm["k"]), f(nm["G"]), f(nm["D"]),
                                                  f(nm["ph1"]), f(nm["ph2"]), f(nm["psi_a"]), self.wall,
                                                  self.steps, k, f(sign)], device=self.dev)
            done += k
            self.steps += k
            if (done//block) % 8 == 0:
                wp.synchronize_device(self.dev)
                check()
        wp.synchronize_device(self.dev)

    def read(self):
        return dict(st=self.st.numpy(), status=self.status.numpy(), hit=self.hit.numpy(), stats=self.stats.numpy(),
                    rec=self.rec.numpy())

    def load(self, r):
        """Restore a read() snapshot (restart twin)."""
        A = lambda x, dtp=wp.float64: wp.array(np.ascontiguousarray(x), dtype=dtp, device=self.dev)
        self.st, self.status, self.hit = A(r["st"]), A(r["status"], int), A(r["hit"])
        self.stats, self.rec = A(r["stats"]), A(r["rec"])


def dt_alpha(sp, step_m=STEP_M):
    return step_m/sp["v"]


def angles_b2(nm, s, n, rng, delta=None):
    """chi, zeta with conditional density proportional to b^-2 at fixed s (rejection)."""
    dl = nm["delta"] if delta is None else delta
    s = np.broadcast_to(np.asarray(s, float), (n,)).copy()
    chi, z = np.empty(n), np.empty(n)
    todo = np.arange(n)
    bmax_inv2 = (1-nm["h"]*np.sqrt(s)-abs(dl))**-2
    while len(todo):
        c = rng.uniform(0, 2*math.pi, len(todo))
        zz = rng.uniform(0, 2*math.pi, len(todo))
        b = 1+nm["h"]*np.sqrt(s[todo])*np.cos(c)+dl*np.cos(nm["k"]*zz)
        ok = rng.random(len(todo)) < b**-2/bmax_inv2[todo]
        chi[todo[ok]], z[todo[ok]] = c[ok], zz[ok]
        todo = todo[~ok]
    return chi, z


def xy(s, chi):
    r = np.sqrt(s)
    return r*np.cos(chi), r*np.sin(chi)


# ---------------------------------------------------------------- order 0: conventions and resources

def gate_conventions(check):
    out = {}
    # J2, J1 analytic against an independent quadrature; volume and mean B (lab); volume-fraction inverse
    J1q, J2q = J_quad(1), J_quad(2)
    J1a, J2a = J_analytic(1), J_analytic(2)
    nm = norm("lab")
    V = 4*math.pi**2*nm["G"]*nm["psi_a"]*J2q/nm["Bc"]**2
    Bmean = nm["Bc"]*J1q/J2q
    from scipy.optimize import brentq
    from scipy.integrate import quad

    def Vfrac(s1):
        h = H_HEL
        return quad(lambda s: (1-h*h*s)**-1.5, 0, s1, epsabs=1e-15, epsrel=1e-14)[0]/J2a
    inv = []
    for f in (.1, .25, .5, .9):
        s_ = brentq(lambda s: Vfrac(s)-f, 0, 1, xtol=1e-15, rtol=1e-15)
        inv.append(abs(Vfrac(s_)-f))
    out["units"] = dict(J1_analytic=J1a, J1_quad=J1q, J2_analytic=J2a, J2_quad=J2q, J2_err=abs(J2a-J2q),
                        a=nm["a"], R=nm["R"], Bc=nm["Bc"], V=V, V_rel_err=abs(V/444-1), Bmean=Bmean,
                        Bmean_rel_err=abs(Bmean/5.86-1), flux_inverse_max_err=max(inv), lp=norm("lp"))
    ok_u = max(abs(J2a-J2q), abs(J1a-J1q), abs(V/444-1), abs(Bmean/5.86-1), max(inv)) < 1e-8
    # O(delta^2) volume and field changes on the dial (reported, constants frozen at delta = 0)
    out["dial_changes"] = {f"{d:g}": dict(J2_rel=J_quad(2, delta=d)/J2q-1, Bmean_rel=(J_quad(1, delta=d)/J_quad(2, delta=d))
                                          / (J1q/J2q)-1) for d in (.01, .03, .1)}
    # analytic derivatives and torque sign
    lp = norm("lp", delta=.03)
    sp = species_alpha(E_LP)
    rng = np.random.default_rng([STREAM0, 1])
    errs, signs = [], []
    for _ in range(64):
        s_ = rng.uniform(.05, .9)
        c_, z_ = rng.uniform(0, 2*math.pi, 2)
        x_, y_ = xy(s_, c_)
        xi_ = rng.uniform(-1, 1)
        st, mh, H = init_state(lp, sp, [x_], [y_], [z_], [xi_])
        Y = st[0, :4]
        mu = st[0, 4]
        f = np.array(rhs_host(0, Y, mu, mh[0], lp))
        g = np.zeros(4)
        for j in range(4):
            e = np.zeros(4)
            hh = 1e-6*max(1., abs(Y[j]))
            e[j] = hh
            g[j] = (H_host(Y+e, mu, mh[0], lp)-H_host(Y-e, mu, mh[0], lp))/(2*hh)
        ham = np.array([-g[1]/2, g[0]/2, g[3], -g[2]])
        errs.append(float(np.max(np.abs(f-ham))/np.max(np.abs(f))))
        d = derived(st, mh, lp)
        dBdz = -lp["Bc"]*lp["delta"]*lp["k"]*math.sin(lp["k"]*z_)
        signs.append(bool(np.sign(f[3]) == np.sign(-d["U"][0]*dBdz) or abs(dBdz) < 1e-12))
    # torque through the device step: one short step at each point, (p1 - p0)/dt against the host p' (sign and size)
    pts = []
    for _ in range(64):
        s_ = rng.uniform(.05, .9)
        c_, z_ = rng.uniform(0, 2*math.pi, 2)
        x_, y_ = xy(s_, c_)
        pts.append((x_, y_, z_, rng.uniform(-1, 1)))
    pts = np.array(pts)
    st, mh, H = init_state(lp, sp, pts[:, 0], pts[:, 1], pts[:, 2], pts[:, 3])
    tqs = []
    for dtt in (1e-11, 5e-12):
        ob = Orbits(lp, st, mh, H, dtt, wall=False)
        ob.advance(1)
        tqs.append((ob.read()["st"][:, 3]-st[:, 3])/dtt)
    host = np.array([rhs_host(0, st[k, :4], st[k, 4], mh[k], lp)[3] for k in range(64)])
    tq = 2*tqs[1]-tqs[0]                     # Richardson: the midpoint torque is p'(0) + O(dt)
    big = np.abs(host) > 1e-6*np.abs(host).max()
    t_rel = float(np.max(np.abs(tq[big]/host[big]-1)))
    t_sign = bool(np.all(np.sign(tq[big]) == np.sign(host[big])))
    out["derivatives"] = dict(max_rel_err=max(errs), host_sign_ok=all(signs), device_torque_rel_err=t_rel,
                              device_torque_sign_ok=t_sign)
    ok_d = max(errs) < 1e-7 and all(signs) and t_sign and t_rel < 1e-7
    # uniform tube (h = delta = 0): radial change over 10^4 steps
    tube = dict(norm("lp"), h=0., delta=0.)
    n = 256
    s0 = rng.uniform(.01, .99, n)
    ch = rng.uniform(0, 2*math.pi, n)
    x0, y0 = xy(s0, ch)
    st, mh, H = init_state(tube, sp, x0, y0, rng.uniform(0, 2*math.pi, n), rng.uniform(-1, 1, n))
    ob = Orbits(tube, st, mh, H, dt_alpha(sp), wall=False)
    ob.advance(10000, check=check)
    r = ob.read()
    dr = np.abs(np.sqrt(r["st"][:, 0]**2+r["st"][:, 1]**2)-np.sqrt(s0))
    out["uniform_tube"] = dict(max_radial_change_over_a=float(dr.max()), steps=10000, paths=n)
    ok_t = dr.max() < 1e-10
    # 64-path restart and launch-chunk twins (delta 0.03, wall on, LP)
    n = 64
    s0 = rng.uniform(.5, .97, n)
    x0, y0 = xy(s0, rng.uniform(0, 2*math.pi, n))
    st, mh, H = init_state(lp, sp, x0, y0, rng.uniform(0, 2*math.pi, n), rng.uniform(-1, 1, n))
    a1 = Orbits(lp, st, mh, H, dt_alpha(sp))
    a1.advance(3000, block=256)
    ra = a1.read()
    b1 = Orbits(lp, st, mh, H, dt_alpha(sp))
    b1.advance(1100, block=100)
    snap = {k: v.copy() for k, v in b1.read().items()}
    b2 = Orbits(lp, st, mh, H, dt_alpha(sp))
    b2.load(snap)
    b2.steps = 1100
    b2.advance(1900, block=300)
    rb = b2.read()
    c1 = Orbits(lp, st[:32], mh[:32], H[:32], dt_alpha(sp))
    c2 = Orbits(lp, st[32:], mh[32:], H[32:], dt_alpha(sp))
    c1.advance(3000)
    c2.advance(3000)
    rc = {k: np.concatenate([c1.read()[k], c2.read()[k]]) for k in ("st", "status", "hit", "stats")}
    same = lambda u, v: all(np.array_equal(u[k], v[k], equal_nan=True) for k in ("st", "status", "hit", "stats"))
    out["twins"] = dict(restart_bitwise=same(ra, rb), chunk_bitwise=same(ra, rc), lost=int((ra["status"] == 1).sum()))
    ok_w = out["twins"]["restart_bitwise"] and out["twins"]["chunk_bitwise"]
    # speed-kernel restart twin (Philox counters)
    out["speed_twin"] = speed_twin(check)
    ok_w = ok_w and out["speed_twin"]["bitwise"]
    out["instrument"] = instrument(check)
    out["passed"] = bool(ok_u and ok_d and ok_t and ok_w)
    out["parts"] = dict(units=bool(ok_u), derivatives=bool(ok_d), tube=bool(ok_t), twins=bool(ok_w))
    return out


def lab_deck(n, rng, e_kev=E_LAB, delta=0.):
    """Isotropic, uniform in physical volume (b^-2 rejection on s, chi, zeta), lab normalisation."""
    nm = norm("lab", delta=delta)
    s = np.empty(0)
    c = np.empty(0)
    z = np.empty(0)
    while len(s) < n:
        m = 4*n
        ss = rng.random(m)
        cc = rng.uniform(0, 2*math.pi, m)
        zz = rng.uniform(0, 2*math.pi, m)
        b = 1+H_HEL*np.sqrt(ss)*np.cos(cc)+delta*np.cos(K_RIP*zz)
        ok = rng.random(m) < b**-2*(1-H_HEL-abs(delta))**2
        s, c, z = np.r_[s, ss[ok]], np.r_[c, cc[ok]], np.r_[z, zz[ok]]
    s, c, z = s[:n], c[:n], z[:n]
    xi = rng.uniform(-1, 1, n)
    x, y = xy(s, c)
    return nm, x, y, z, xi


def instrument(check):
    """10^4 steps at 128, 512 and 2,048 paths, production precision: lab alphas at delta = 0.03, wall on."""
    rows = {}
    sp = species_alpha(E_LAB)
    for n in (128, 512, 2048):
        rng = np.random.default_rng([STREAM0, 2, n])
        nm, x, y, z, xi = lab_deck(n, rng, delta=.03)
        st, mh, H = init_state(nm, sp, x, y, z, xi)
        ob = Orbits(nm, st, mh, H, dt_alpha(sp))
        ob.advance(16, check=check)                    # warm-up and compile outside the timing
        wp.synchronize_device()
        t0 = monotonic()
        ob.advance(10000, check=check)
        sec = monotonic()-t0
        r = ob.read()
        steps = float(r["stats"][:, 2].sum())
        rows[str(n)] = dict(paths=n, seconds=sec, accepted_steps=steps, steps_per_s=steps/sec,
                            mean_iterations=float(r["stats"][:, 0].sum()/max(steps, 1)),
                            retries=int(r["stats"][:, 1].sum()), lost=int((r["status"] == 1).sum()),
                            failed=int((r["status"] == 2).sum()), max_dH=float(r["stats"][:, 3].max()))
    return rows


# ---------------------------------------------------------------- order 1: LP, nonzero control, DOP853, phase volume

def lp_deck(n, seed):
    """5,000-style LP deck: s = 0.25, isotropic xi in sign pairs, angles with density b^-2 at fixed s."""
    nm = norm("lp")
    rng = np.random.default_rng([STREAM0, seed])
    half = n//2
    xi = rng.uniform(0, 1, half)
    xi = np.r_[xi, -xi]
    chi, z = angles_b2(nm, .25, half, rng)
    chi, z = np.r_[chi, chi], np.r_[z, z]
    x, y = xy(np.full(n, .25), chi)
    return nm, x, y, z, xi


def certificate(nm, sp, st, mh):
    """Exact symmetry bound: |Delta s| <= mh G (|w0| + v/Bmin) / D per path; generic 2 mh G v / (D Bmin)."""
    Bmin = nm["Bc"]*(1-nm["h"])
    d = derived(st, mh, nm)
    per = d["s"]+mh*nm["G"]*(np.abs(d["w"])+sp["v"]/Bmin)/nm["D"]
    gen = 2*mh[0]*nm["G"]*sp["v"]/(nm["D"]*Bmin)
    return dict(generic_bound=float(gen), generic_smax=float(.25+gen), per_path_smax_max=float(per.max()),
                certified=int((per < 1).sum()), n=len(per))


def gate_lp(check):
    sp = species_alpha(E_LP)
    nm, x, y, z, xi = lp_deck(5000, 10)
    st, mh, H = init_state(nm, sp, x, y, z, xi)
    cert = certificate(nm, sp, st, mh)
    # 128 stratified starts (64 |xi| strata, sign pairs) to 0.2 ms, 16 sentinels to 2 ms
    rng = np.random.default_rng([STREAM0, 11])
    ax = (np.arange(64)+rng.random(64))/64
    xi128 = np.r_[ax, -ax]
    chi, zz = angles_b2(nm, .25, 64, rng)
    chi, zz = np.r_[chi, chi], np.r_[zz, zz]
    x1, y1 = xy(np.full(128, .25), chi)
    st1, mh1, H1 = init_state(nm, sp, x1, y1, zz, xi128)
    dt = dt_alpha(sp)
    ob = Orbits(nm, st1, mh1, H1, dt)
    n02 = int(math.ceil(2e-4/dt))
    ob.advance(n02, check=check)
    r1 = ob.read()
    turns = mirror_turn_count(nm, sp, st1, mh1)
    sel = np.linspace(0, 127, 16).astype(int)
    ob2 = Orbits(nm, st1[sel], mh1[sel], H1[sel], dt)
    n2 = int(math.ceil(2e-3/dt))
    ob2.advance(n2, check=check)
    r2 = ob2.read()
    d0 = st1[sel, 3]
    long = dict(steps=n2, max_dH=float(r2["stats"][:, 3].max()), max_dP=float(np.abs(r2["st"][:, 3]-d0).max()),
                max_dP_running=float(r2["stats"][:, 4].max()), dmu=float(np.abs(r2["st"][:, 4]-st1[sel, 4]).max()),
                lost=int((r2["status"] != 0).sum()), smax=float(r2["stats"][:, 5].max()),
                mean_iterations=float(r2["stats"][:, 0].sum()/r2["stats"][:, 2].sum()),
                retries=int(r2["stats"][:, 1].sum()))
    # forward / back 100 steps
    ob3 = Orbits(nm, st1, mh1, H1, dt, wall=False)
    ob3.advance(100)
    ob3.advance(100, sign=-1.)
    r3 = ob3.read()["st"]
    back = np.max(np.abs(r3[:, :4]-st1[:, :4])/np.array([1., 1., 1., nm["D"]]))
    sim = dict(paths=128, steps=n02, lost=int((r1["status"] != 0).sum()), smax=float(r1["stats"][:, 5].max()),
               max_dH=float(r1["stats"][:, 3].max()), mirror_turners=int(turns), retries=int(r1["stats"][:, 1].sum()),
               mean_iterations=float(r1["stats"][:, 0].sum()/r1["stats"][:, 2].sum()))
    ok = (cert["certified"] == 5000 and sim["lost"] == 0 and long["lost"] == 0 and long["max_dH"] < 1e-7
          and long["dmu"] == 0. and long["max_dP_running"] < 1e-11 and back < 1e-8)
    return dict(certificate=cert, simulated_0p2ms=sim, sentinel_2ms=long, forward_back_scaled=float(back),
                passed=bool(ok))


def mirror_turn_count(nm, sp, st, mh):
    """Paths whose local pitch reaches zero somewhere on their surface (trapped in the helical well) at delta = 0."""
    d = derived(st, mh, nm)
    E = mh*d["u"]**2/2+st[:, 4]*d["B"]
    Bmax = nm["Bc"]*(1+nm["h"]*np.sqrt(d["s"]))
    return int((st[:, 4]*Bmax > E).sum())


# -- item 5: independent nonzero control by quadrature

def turning_roots(nm, sp, p, mu, mh):
    """Real z in [-1, 1] with E = mu Bc (1 + h z) + mh w(z^2)^2 Bc^2 (1 + h z)^2 / 2 (hat units)."""
    from scipy.optimize import brentq
    E = sp["E"]/(sp["q"]*nm["psi_a"])
    Bc, h, D, G = nm["Bc"], nm["h"], nm["D"], nm["G"]

    def g(z):
        w = (p-D*z*z)/(mh*G)
        B = Bc*(1+h*z)
        return mu*B+mh*w*w*B*B/2-E
    zz = np.linspace(-1, 1, 4001)
    gv = g(zz)
    roots = []
    for k in np.nonzero(np.sign(gv[:-1]) != np.sign(gv[1:]))[0]:
        roots.append(brentq(g, zz[k], zz[k+1], xtol=1e-15, rtol=1e-15))
    res = max([abs(g(r))/E for r in roots], default=0.)
    near = float(np.min(np.abs(gv))/E)
    return roots, res, g


def radial_speed(nm, sp, p, mu, mh, s):
    """|ds/dt| = U Bc h sqrt(Y^2) on the orbit (hat units) and Y^2."""
    E = sp["E"]/(sp["q"]*nm["psi_a"])
    w = (p-nm["D"]*s)/(mh*nm["G"])
    Breq = 2*E/(mu+np.sqrt(mu*mu+2*mh*E*w*w))
    X = (Breq/nm["Bc"]-1)/nm["h"]
    Y2 = s-X*X
    U = mu+mh*w*w*Breq
    return U*nm["Bc"]*nm["h"]*np.sqrt(np.maximum(Y2, 0.)), Y2


def edge_prediction(nm, sp, st, mh):
    """Label and first-hit time (s) by quadrature, or the radial period for closed orbits."""
    from scipy.integrate import quad
    x, y, p, mu = st[0], st[1], st[3], st[4]
    s0 = x*x+y*y
    roots, res, _ = turning_roots(nm, sp, p, mu, mh)
    ss = sorted(set([r*r for r in roots]))
    below = [r for r in ss if r <= s0]
    above = [r for r in ss if r > s0]
    lo = max(below) if below else 0.
    hi = min(above) if above else 1.
    hi = min(hi, 1.)
    hits = hi >= 1.

    def T(a, b):
        """int_a^b ds/|ds/dt| with s = lo + (hi - lo) sin^2 th."""
        top = 1. if hits else hi
        L = top-lo
        th = lambda s: math.asin(math.sqrt(min(max((s-lo)/L, 0.), 1.)))

        def f(t):
            s = lo+L*math.sin(t)**2
            v_, _ = radial_speed(nm, sp, p, mu, mh, s)
            return 2*L*math.sin(t)*math.cos(t)/v_ if v_ > 0 else 0.
        return quad(f, th(a), th(b), epsabs=0, epsrel=1e-11, limit=400)[0]
    out = dict(s0=float(s0), lo=float(lo), hi=float(hi), hits=bool(hits), root_residual=float(res))
    if hits:
        if y >= 0:
            out["t_hit"] = T(s0, 1.)
        else:
            out["t_hit"] = T(lo, s0)+T(lo, 1.)
    else:
        out["period"] = 2*T(lo, hi)
    return out


def gate_edge(check):
    """64 hits and 64 closed orbits from s = 0.96-0.999 (LP, 3.5 MeV, delta = Phi = 0), away from tangencies."""
    nm = norm("lp")
    sp = species_alpha(E_LP)
    rng = np.random.default_rng([STREAM0, 20])
    hits, closed = [], []
    tried = 0
    while (len(hits) < 64 or len(closed) < 64) and tried < 20000:
        tried += 1
        s0 = rng.uniform(.96, .999)
        c, z = angles_b2(nm, s0, 1, rng)
        x, y = xy(s0, c)
        xi = rng.uniform(-1, 1)
        st, mh, H = init_state(nm, sp, x, y, z, [xi])
        pr = edge_prediction(nm, sp, st[0], mh[0])
        if pr["root_residual"] > 1e-10:
            continue
        if pr["hits"]:
            # away from grazes: the orbit must cross s = 1 with Y^2(1) > 0.002 (no turning point just beyond the
            # wall); inward starts need a resolved lower turning point
            _, Y2w = radial_speed(nm, sp, st[0, 3], st[0, 4], mh[0], 1.)
            inward_ok = y[0] >= 0 or (pr["lo"] > 0. and pr["s0"]-pr["lo"] > 1e-6)
            if len(hits) < 64 and Y2w > .002 and inward_ok:
                hits.append((st[0], mh[0], H[0], pr))
        else:
            if len(closed) < 64 and 1-pr["hi"] > .002 and pr["hi"]-pr["s0"] > 1e-6:
                closed.append((st[0], mh[0], H[0], pr))
    rows = hits+closed
    st = np.array([r[0] for r in rows])
    mh = np.array([r[1] for r in rows])
    H = np.array([r[2] for r in rows])
    want = np.array([r[3]["hits"] for r in rows])
    tlim = np.array([3*r[3]["t_hit"] if r[3]["hits"] else 2*r[3]["period"] for r in rows])
    dt = dt_alpha(sp)
    nsteps = int(math.ceil(min(tlim.max(), 2e-2)/dt))
    ob = Orbits(nm, st, mh, H, dt)
    ob.advance(nsteps, check=check)
    r = ob.read()
    got = r["status"] == 1
    # labels: closed orbits must not hit within 2 radial periods; hits must hit
    t_k = r["hit"][:, 0]
    rel = []
    for k, row in enumerate(rows):
        if row[3]["hits"] and got[k]:
            rel.append(t_k[k]/row[3]["t_hit"]-1)
    labels_ok = bool(np.all(got == want))
    rel = np.array(rel)
    ok = labels_ok and len(rel) == 64 and np.all(np.abs(rel) <= .005)
    return dict(tried=tried, hits=len(hits), closed=len(closed), labels_correct=int((got == want).sum()),
                labels_ok=labels_ok, hit_time_rel_err_max=float(np.abs(rel).max()) if len(rel) else None,
                hit_time_rel_err_mean=float(rel.mean()) if len(rel) else None, steps=nsteps,
                max_dH=float(r["stats"][:, 3].max()), retries=int(r["stats"][:, 1].sum()),
                periods_ms=[1e3*row[3]["period"] for row in closed[:8]],
                hit_times_ms=[1e3*row[3]["t_hit"] for row in hits[:8]], passed=bool(ok))


def gate_dop(check):
    """32 regular points (16 at delta 0, 16 at 0.03), two full-speed transits, against DOP853; steps 0.45 / 0.225 /
    0.1125 m; max |Delta s| < 0.002 after refinement, error falls >= 3x per halving above roundoff."""
    from scipy.integrate import solve_ivp
    sp = species_alpha(E_LP)
    rng = np.random.default_rng([STREAM0, 30])
    rows = []
    rejected = 0
    for dl in (0., .03):
        nm = norm("lp", delta=dl)
        T = 2*2*math.pi*nm["R"]/sp["v"]
        dt_f = (STEP_M/4)/sp["v"]
        n0 = int(round(T/(4*dt_f)))
        nf = 4*n0
        tt = dt_f*np.arange(1, nf+1)
        acc, refs = [], []
        # regular points: the DOP853 orbit stays below s = 0.95 over the window (no wall in the reference ODE)
        while len(acc) < 16:
            s = rng.uniform(.1, .8)
            c, z = angles_b2(nm, s, 1, rng)
            x, y = xy(s, c)
            st1, mh1, H1 = init_state(nm, sp, x, y, z, [rng.uniform(-1, 1)])
            with np.errstate(all="ignore"):
                try:
                    sol = solve_ivp(rhs_host, (0, tt[-1]), st1[0, :4], method="DOP853", rtol=1e-13, atol=1e-15,
                                    t_eval=tt, args=(st1[0, 4], mh1[0], nm))
                    good = sol.status == 0 and np.all(np.isfinite(sol.y))
                except ValueError:
                    good = False
            if good:
                sr = sol.y[0]**2+sol.y[1]**2
                good = sr.max() < .95
            if not good:
                rejected += 1
                continue
            acc.append((st1[0], mh1[0], H1[0]))
            refs.append(sr)
        st = np.array([a[0] for a in acc])
        mh = np.array([a[1] for a in acc])
        H = np.array([a[2] for a in acc])
        refs = np.array(refs)
        errs = {}
        for step, stride in ((STEP_M, 4), (STEP_M/2, 2), (STEP_M/4, 1)):
            n = nf//stride
            ob = Orbits(nm, st, mh, H, stride*dt_f, wall=False, rec_every=1, nrec=n+1)
            ob.advance(n, check=check)
            rec = ob.read()["rec"]
            errs[f"{step:g}"] = [float(np.max(np.abs(rec[k, 1:n+1, 0]-refs[k, stride-1::stride])))
                                 for k in range(16)]
        rows.append(dict(delta=dl, errors=errs, s0=(st[:, 0]**2+st[:, 1]**2).tolist(),
                         smax_ref=refs.max(1).tolist()))
    e0 = np.array([r["errors"][f"{STEP_M:g}"] for r in rows]).ravel()
    e1 = np.array([r["errors"][f"{STEP_M/2:g}"] for r in rows]).ravel()
    e2 = np.array([r["errors"][f"{STEP_M/4:g}"] for r in rows]).ravel()
    floor = 1e-11
    fall1 = np.where(e1 > floor, e0/np.maximum(e1, 1e-300), np.inf)
    fall2 = np.where(e2 > floor, e1/np.maximum(e2, 1e-300), np.inf)
    ok = e1.max() < .002 and np.all(fall1 >= 3) and np.all(fall2 >= 3)
    return dict(rows=rows, rejected_irregular=rejected,
                max_err={"0.45": float(e0.max()), "0.225": float(e1.max()), "0.1125": float(e2.max())},
                min_fall_first=float(fall1.min()), min_fall_second=float(fall2.min()), passed=bool(ok))


def gate_phase(check):
    """4,096 collisionless lab launches, uniform in volume, isotropic, 3.52 MeV, conditioned on the invariant bound;
    initial and 0.2 ms means of s, s^2, xi^2, x; each change <= 0.002 + 4 SE, no loss."""
    sp = species_alpha(E_LAB)
    rng = np.random.default_rng([STREAM0, 40])
    keep = []
    nm = norm("lab")
    Bmin = nm["Bc"]*(1-nm["h"])
    while sum(len(k[0]) for k in keep) < 4096:
        nm, x, y, z, xi = lab_deck(8192, rng)
        st, mh, H = init_state(nm, sp, x, y, z, xi)
        ok = np.abs(st[:, 3]/nm["D"])+mh*nm["G"]*sp["v"]/(nm["D"]*Bmin) < 1
        keep.append((st[ok], mh[ok], H[ok]))
    st = np.concatenate([k[0] for k in keep])[:4096]
    mh = np.concatenate([k[1] for k in keep])[:4096]
    H = np.concatenate([k[2] for k in keep])[:4096]
    dt = dt_alpha(sp)
    ob = Orbits(nm, st, mh, H, dt)
    ob.advance(int(math.ceil(2e-4/dt)), check=check)
    r = ob.read()

    def q(stx):
        d = derived(stx, mh, nm)
        return dict(s=d["s"], s2=d["s"]**2, xi2=(d["u"]/sp["v"])**2, x=stx[:, 0])
    a, b = q(st), q(r["st"])
    rows, ok = {}, True
    for kk in a:
        dd = b[kk]-a[kk]
        se = float(dd.std(ddof=1)/math.sqrt(len(dd)))
        ch = float(dd.mean())
        rows[kk] = dict(initial=float(a[kk].mean()), final=float(b[kk].mean()), change=ch, se=se,
                        passed=bool(abs(ch) <= .002+4*se))
        ok &= rows[kk]["passed"]
    lost = int((r["status"] != 0).sum())
    return dict(n=len(st), steps=ob.steps, rows=rows, lost=lost, max_dH=float(r["stats"][:, 3].max()),
                passed=bool(ok and lost == 0))


# ---------------------------------------------------------------- order 2: legacy bridges

def gate_t307(check):
    import t307_alpha_band as band
    tab = band.load_tables()
    out = {}
    for nmx, fn in (("bit", lambda: band.gate_bit(check)),
                    ("equilibrium", lambda: band.gate_equilibrium(check, tab["tables"]["1"])),
                    ("constant_kappa", lambda: band.gate_constant_kappa(check, tab["tables"]["1"])),
                    ("black_5T", lambda: band.gate_black(check))):
        t0 = monotonic()
        out[nmx] = fn()
        out[nmx]["seconds"] = monotonic()-t0
    out["tables_passed"] = bool(tab["passed"])
    out["passed"] = bool(tab["passed"] and all(out[k]["passed"] for k in ("bit", "equilibrium", "constant_kappa",
                                                                         "black_5T")))
    return out


def gate_t311(check, te):
    import t311_alpha_dwell as t11
    t0 = monotonic()
    r = t11.gate_paths(check, te)
    r["seconds"] = monotonic()-t0
    return r


def speed_tables(te, device="cuda:0"):
    import t297_alpha_te as t97
    agg, per = t97.tables_te(te)
    return (wp.array(agg, dtype=wp.vec3, device=device),
            *(wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3)))


def run_speed(U0, stream, rate, te, check, steps=None, horizon=ta.HORIZON, start=0, state=None, device="cuda:0"):
    n = len(U0)
    tab, te2, td2, tt2 = speed_tables(te, device)
    if state is None:
        vs = wp.array(np.asarray(U0, np.float32), dtype=wp.vec3, device=device)
        status = wp.zeros(n, dtype=int, device=device)
        step_at = wp.zeros(n, dtype=int, device=device)
        ystop = wp.zeros(n, dtype=float, device=device)
        base64 = wp.zeros((n, 5), dtype=wp.float64, device=device)
        snap64 = wp.zeros((n, 5), dtype=wp.float64, device=device)
        fatal = wp.zeros(n, dtype=int, device=device)
    else:
        A = lambda x, d: wp.array(np.ascontiguousarray(x), dtype=d, device=device)
        vs, status, step_at = A(state["v"].astype(np.float32), wp.vec3), A(state["status"], int), A(state["step"], int)
        ystop, base64, snap64 = A(state["ystop"], float), A(state["base64"], wp.float64), A(state["snap64"], wp.float64)
        fatal = A(state["fatal"], int)
    m = FINE//rate
    total = steps if steps is not None else horizon*rate
    s0 = start
    while s0 < start+total:
        k = min(ta.BLOCK, start+total-s0)
        wp.launch(speed_run, dim=n, inputs=[vs, status, step_at, ystop, base64, snap64, fatal, tab, te2, td2, tt2,
                                            stream, s0, k, m, 1./rate, 1./math.sqrt(m), 1., float(ta.Y_H),
                                            float(ta.ULIM**2)], device=device)
        s0 += k
        if ((s0-start)//ta.BLOCK) % 8 == 0:
            wp.synchronize_device(device)
            check()
            if steps is None and not (status.numpy() == 0).any():
                break
    wp.synchronize_device(device)
    return dict(v=vs.numpy(), status=status.numpy(), step=step_at.numpy(), ystop=ystop.numpy(),
                base64=base64.numpy(), snap64=snap64.numpy(), fatal=fatal.numpy(), steps_run=s0-start)


def speed_twin(check):
    s = STREAM0+3000
    U0 = ta.directions(s, 64)*math.sqrt(E_LAB/TI)
    a = run_speed(U0, s, 1024, 30., check, steps=2048)
    b = run_speed(U0, s, 1024, 30., check, steps=1024)
    b = run_speed(U0, s, 1024, 30., check, steps=1024, start=1024, state=b)
    keys = ("v", "status", "step", "ystop", "base64", "snap64")
    return dict(bitwise=bool(all(np.array_equal(a[k], b[k]) for k in keys)))


def gate_speed(check):
    """Common fixed-bath speed history through the new routine: one step against t297_alpha_te.run_paths at 512
    and 1024 (<= 2 FP32 ulp, identical Philox inputs); the closed mean passage and e/D/T heats to the 45 keV handoff
    against t297.exact_passage (max(0.5 point or 1% in time, 3 SE)), for the new routine and the legacy kernel."""
    import t297_alpha_te as t97
    n = 16384
    rows, ok = {}, True
    ulp2 = 2*2.**-23*math.sqrt(ta.E_MONO/TI)
    for te in (30., 24.):
        ex = t97.exact_passage(te)
        tq = ex["mean_time_tau_star"]
        hx = np.array(list(ex["heat_keV"].values()))
        for rate in (512, 1024):
            s = STREAM0+3000+rate+int(te)
            U0 = ta.directions(s, n)*math.sqrt(ta.E_MONO/TI)
            one_ref = t97.run_paths(U0, np.zeros((n, 1), np.int32), s, rate, ta.HORIZON, check, te, masks=t97.ONE,
                                    escape=False, steps=1)["v"]
            one_new = run_speed(U0, s, rate, te, check, steps=1)["v"].astype(float)
            dv = float(np.max(np.abs(one_ref-one_new)))
            res = {}
            for who in ("new", "legacy"):
                if who == "new":
                    o = run_speed(U0, s, rate, te, check)
                    st_, step, snap = o["status"], o["step"], o["snap64"]
                else:
                    o = t97.run_paths(U0, np.zeros((n, 1), np.int32), s, rate, ta.HORIZON, check, te,
                                      masks=t97.ONE, escape=False)
                    st_, step, snap = o["status"][:, 0], o["step"][:, 0], o["snap64"][:, :5]
                if not np.all(st_ == 2):
                    raise ValueError(f"speed gate: {int((st_ != 2).sum())} paths not handed off")
                t = step/rate
                Q = TI*snap[:, 1:4]
                se_t = t.std(ddof=1)/math.sqrt(n)
                se_Q = Q.std(0, ddof=1)/math.sqrt(n)
                dpts = (Q.mean(0)-hx)/ta.E_MONO*100
                se_pts = se_Q/ta.E_MONO*100
                trel = t.mean()/tq-1
                good_t = abs(trel) <= max(.01, 3*se_t/tq)
                good_h = bool(np.all(np.abs(dpts) <= np.maximum(.5, 3*se_pts)))
                res[who] = dict(mean_time=float(t.mean()), exact_time=tq, time_rel=float(trel),
                                time_rel_se=float(se_t/tq), heat_points=dpts.tolist(), heat_se_points=se_pts.tolist(),
                                heat_split_percent=(Q.mean(0)/ta.E_MONO*100).tolist(),
                                exact_split_percent=(hx/ta.E_MONO*100).tolist(), passed=bool(good_t and good_h))
                ok &= res[who]["passed"]
            ok &= dv <= ulp2
            rows[f"{te:g}/{rate}"] = dict(one_step_max_abs=dv, two_ulp=ulp2, one_step_equal_fraction=float(
                np.all(one_ref == one_new, axis=1).mean()), **res)
    return dict(rows=rows, passed=bool(ok))


# -- 9b / 9c: QH narrow-orbit pitch strip

S_STRIP = .5
STRIP_HALF = .01


def strip_geometry():
    nm = norm("lp")
    rs = math.sqrt(S_STRIP)
    lam_c = (1-nm["h"]*rs)/(1+nm["h"]*rs)
    return nm, rs, lam_c


def strip_edges(ncell, lam_c):
    """Cells on lambda in [0, 1] with faces at lam_c - 0.01, lam_c and lam_c + 0.01."""
    lo, hi = lam_c-STRIP_HALF, lam_c+STRIP_HALF
    n_in = max(4, int(round(ncell*2*STRIP_HALF)))
    n_in += n_in % 2
    n_lo = int(round((ncell-n_in)*lo/(1-2*STRIP_HALF)))
    n_hi = ncell-n_in-n_lo
    e = np.r_[np.linspace(0, lo, n_lo+1)[:-1], np.linspace(lo, lam_c, n_in//2+1)[:-1],
              np.linspace(lam_c, hi, n_in//2+1)[:-1], np.linspace(hi, 1, n_hi+1)]
    return e


def strip_tables(ncell, nodes):
    """M_i and K at faces from the chi quadrature with dW proportional to b^-2 dchi (normalised)."""
    nm, rs, lam_c = strip_geometry()
    e = strip_edges(ncell, lam_c)
    chi = 2*math.pi*(np.arange(nodes)+.5)/nodes
    b = 1+nm["h"]*rs*np.cos(chi)
    W = b**-2
    W /= W.sum()
    beta = b/(1-nm["h"]*rs)
    sq = np.sqrt(np.maximum(1-beta[None, :]*e[:, None], 0.))
    C = (W[None, :]*sq).sum(1)
    M = C[:-1]-C[1:]
    K = (W[None, :]*e[:, None]*sq).sum(1)
    K[0] = K[-1] = 0.
    return e, M, K, lam_c


def generator_survival(e, M, K, lam_c, qs, hazard=None):
    """Killed tridiagonal generator from t307 rates_from. Black strip: strip cells absorbing, initial hits lost at
    q = 0. Finite hazard: strip cells keep their jumps and lose `hazard` per unit q."""
    import t307_alpha_band as band
    from scipy.linalg import expm
    up, dn = band.rates_from(M, K, e)
    n = len(M)
    Q = np.zeros((n, n))
    for i in range(n):
        if i+1 < n:
            Q[i, i+1] = up[i]
        if i > 0:
            Q[i, i-1] = dn[i]
        Q[i, i] = -(up[i]+dn[i])
    lo, hi = band.region_cells(e, lam_c-STRIP_HALF, lam_c+STRIP_HALF)
    strip = np.zeros(n, bool)
    strip[lo:hi] = True
    p0 = M/M.sum()
    if hazard is None:
        T = ~strip
        return [float(p0[T] @ expm(Q[np.ix_(T, T)]*q) @ np.ones(T.sum())) for q in qs]
    Qh = Q-np.diag(np.where(strip, hazard, 0.))
    return [float(p0 @ expm(Qh*q) @ np.ones(n)) for q in qs]


def jump_kernel_survival(e, M, K, lam_c, nu, check, n=65536, hazard=None, seed=0):
    """The actual T-307 jump kernel (band.run_paths, frozen speed at 3,500 keV, one region, one shell, dq 1e-4,
    steps 1,000; tstar = rate dq / nu); black strip or constant hazard (kappa0 = hazard nu per s)."""
    import t307_alpha_band as band
    up, dn = band.rates_from(M, K, e)
    lo, hi = band.region_cells(e, lam_c-STRIP_HALF, lam_c+STRIP_HALF)
    rng = np.random.default_rng([STREAM0+4000, seed])
    cell0 = rng.choice(len(M), size=n, p=M/M.sum())
    inside = (cell0 >= lo) & (cell0 < hi)
    regs = (("strip", lam_c-STRIP_HALF, lam_c+STRIP_HALF),)
    haz = (("strip", 0, 0.),)
    if hazard is None:
        masks = [dict(name="black", kind=1, reg=0, hz=0, scale=0., pocket=False)]
        st0 = np.where(inside, 3, 0).astype(np.int32)[:, None]
        k0 = 0.
    else:
        masks = [dict(name="hazard", kind=2, reg=0, hz=0, scale=1., pocket=False)]
        st0 = np.zeros((n, 1), np.int32)
        k0 = hazard*nu
    sd0 = np.where(st0 == 3, 0, -1).astype(np.int32)
    dq, rate = 1e-4, 1024
    U0 = np.tile(np.array([0., 0., math.sqrt(3500./TI)], np.float32), (n, 1))
    o = band.run_paths(U0, st0, sd0, cell0, np.zeros(n, int), np.full(n, rate*dq/nu), rng.exponential(size=n),
                       rng.random(n), up[None], dn[None], e, 30., STREAM0+4100+seed, STREAM0+4200+seed, rate, check,
                       masks=masks, regions=regs, haz=haz, kappa0=k0, steps=1000, frozen=True, dqf=dq, handoff=False)
    st, step = o["status"][:, 0], o["step"][:, 0]
    return {f"{q:g}": float(1-((st == 3) & (step <= int(round(q/dq)))).mean()) for q in (.01, .03, .1)}, n


def dwell_kernel_survival(e, M, K, lam_c, nu, check, n=65536, hazard=50., seed=0):
    """T-311 dwell_step with local arrays: sole clock (lo, hi, lo, hi, mid) at the strip faces and lam_c, weights 1,
    exponent 0, k0 = hazard nu, cumulative law, exponential set -1; frozen speed at 3,500 keV, dq 1e-4."""
    import t307_alpha_band as band
    import t311_alpha_dwell as t11
    import t297_alpha_te as t97
    dev = "cuda:0"
    up, dn = band.rates_from(M, K, e)
    lo, hi = band.region_cells(e, lam_c-STRIP_HALF, lam_c+STRIP_HALF)
    mid = int(np.argmin(np.abs(e-lam_c)))
    if abs(e[mid]-lam_c) > 1e-12:
        raise ValueError("lam_c is not a face")
    rng = np.random.default_rng([STREAM0+4300, seed])
    cell0 = rng.choice(len(M), size=n, p=M/M.sum())
    thr0 = rng.exponential(size=n)
    wait_u = rng.random(n)
    ia = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=dev)
    fa = lambda x: wp.array(np.asarray(x, np.float64), dtype=wp.float64, device=dev)
    NC, M_ = 1, 1
    dq, rate = 1e-4, 1024
    U0 = np.tile(np.array([0., 0., math.sqrt(3500./TI)], np.float32), (n, 1))
    vs = wp.array(U0, dtype=wp.vec3, device=dev)
    status = ia(np.zeros((n, M_)))
    step_at = wp.zeros((n, M_), dtype=int, device=dev)
    ystop = wp.zeros((n, M_), dtype=float, device=dev)
    side_at = ia(np.full((n, M_), -1))
    base64 = wp.zeros((n, 5), dtype=wp.float64, device=dev)
    snap64 = wp.zeros((n, 5*M_), dtype=wp.float64, device=dev)
    fatal = wp.zeros(n, dtype=int, device=dev)
    cell = ia(cell0)
    R = up[cell0]+dn[cell0]
    wait = fa(-np.log(wait_u)/R)
    jumps = wp.zeros(n, dtype=int, device=dev)
    thr = fa(thr0)
    uth = fa(np.exp(-thr0))
    sh = ia(np.zeros(n))
    tsd = fa(np.full(n, rate*dq/nu))
    z2 = lambda: wp.zeros((n, NC), dtype=wp.float64, device=dev)
    dcur, cum, wx = z2(), z2(), z2()
    sgn = fa(np.where(rng.random((n, NC)) < .5, -1., 1.))
    uv = fa(rng.random((n, NC)))
    eent = fa(np.full((n, NC), 3500.))
    inn = ((cell0 >= lo) & (cell0 < hi)).astype(np.int32)[:, None]
    invis, nvis = ia(inn), ia(inn)
    side = ia(np.where(inn == 1, 0, -1))
    args_cl = [ia([lo]), ia([hi]), ia([lo]), ia([hi]), ia([mid]), fa([hazard*nu]), fa(np.ones((1, 6))), fa([0.]), NC]
    args_mk = [ia([1]), ia([0]), ia([1]), ia([-1]), fa([1.]), M_]
    qd = wp.array(np.zeros((1, 3, 2)), dtype=wp.float64, device=dev)
    vstart = wp.zeros((M_, 6), dtype=int, device=dev)
    vloss = wp.zeros((M_, 6), dtype=int, device=dev)
    agg, per = t97.tables_te(30.)
    tab = wp.array(agg, dtype=wp.vec3, device=dev)
    te2, td2, tt2 = (wp.array(per[j], dtype=wp.vec3, device=dev) for j in range(3))
    upd, dnd = fa(up[None]), fa(dn[None])
    m = FINE//rate
    total, block = 1000, ta.BLOCK
    for s0 in range(0, total, block):
        wp.launch(t11.dwell_step, dim=n, inputs=[vs, status, step_at, ystop, side_at, base64, snap64, fatal, cell,
                                                 wait, jumps, thr, uth, sh, tsd, upd, dnd, dcur, cum, wx, sgn, uv,
                                                 eent, invis, nvis, side, *args_cl, *args_mk, qd, 2, vstart, vloss,
                                                 tab, te2, td2, tt2, STREAM0+4400+seed, STREAM0+4500+seed,
                                                 STREAM0+4600+seed, s0, min(block, total-s0), m, 1./rate,
                                                 1./math.sqrt(m), 1., 0, float(ta.Y_H), float(ta.ULIM**2), 1,
                                                 wp.float64(dq)], device=dev)
        wp.synchronize_device(dev)
        check()
    st, step = status.numpy()[:, 0], step_at.numpy()[:, 0]
    if fatal.numpy().any():
        raise ValueError("dwell adapter: fatal paths")
    return {f"{q:g}": float(1-((st == 3) & (step <= int(round(q/dq)))).mean()) for q in (.01, .03, .1)}, n


def streaming_survival(nu, step_m, check, n=8192, hazard=None, seed=0, qs=(.01, .03, .1)):
    """Direct mirror streaming at s = 0.5 (LP field, 3.5 MeV), one kick per step, dq = nu dt; isotropic connected
    starts (chi with density b^-2, xi uniform, sign pairs); black strip (initial hits lost) or constant hazard."""
    nm, rs, lam_c = strip_geometry()
    sp = species_alpha(E_LP)
    rng = np.random.default_rng([STREAM0+1000, seed])
    half = n//2
    chi, _ = angles_b2(dict(nm, delta=0.), S_STRIP, half, rng)
    chi = np.r_[chi, chi]
    xi = rng.uniform(-1, 1, half)
    xi = np.r_[xi, -xi]
    B = nm["Bc"]*(1+nm["h"]*rs*np.cos(chi))
    bmin = nm["Bc"]*(1-nm["h"]*rs)
    mu = sp["m"]*sp["v"]**2*(1-xi*xi)/(2*B)
    lam = (1-xi*xi)*bmin/B
    lo, hi = lam_c-STRIP_HALF, lam_c+STRIP_HALF
    inside = (lam >= lo) & (lam < hi)
    dev = "cuda:0"
    fa = lambda x: wp.array(np.ascontiguousarray(x, np.float64), dtype=wp.float64, device=dev)
    st0 = np.where(inside, 3, 0) if hazard is None else np.zeros(n)
    status = wp.array(st0.astype(np.int32), dtype=int, device=dev)
    step_at = wp.zeros(n, dtype=int, device=dev)
    occ = fa(np.zeros(n))
    thr = fa(rng.exponential(size=n))
    its = fa(np.zeros(n))
    chi_d, u_d, mu_d = fa(chi), fa(xi*sp["v"]), fa(mu)
    dt = step_m/sp["v"]
    dq = nu*dt
    total = int(math.ceil(max(qs)/dq))
    f = wp.float64
    done = 0
    t0 = monotonic()
    while done < total:
        k = min(1024, total-done)
        wp.launch(strip_run, dim=n, inputs=[chi_d, u_d, mu_d, status, step_at, occ, thr, its, f(sp["v"]), f(sp["m"]),
                                            f(nm["Bc"]), f(nm["h"]*rs), f(nm["G"]), f(nm["D"]), f(dt), f(dq), f(lo),
                                            f(hi), f(bmin), 0 if hazard is None else 1,
                                            f(0. if hazard is None else hazard*nu), STREAM0+1000+seed, done, k],
                  device=dev)
        done += k
        wp.synchronize_device(dev)
        check()
    st, step = status.numpy(), step_at.numpy()
    surv = {}
    for q in qs:
        k = int(math.floor(q/dq+1e-9))
        lost = (st == 3) & (step <= k)
        p = float(1-lost.mean())
        surv[f"{q:g}"] = dict(S=p, se=math.sqrt(max(p*(1-p), 1e-300)/n))
    return dict(survival=surv, n=n, dt=dt, dq=dq, steps=total, initial_hits=int(inside.sum()) if hazard is None else 0,
                mean_iterations=float(its.numpy().sum()/max(1, n*total)), seconds=monotonic()-t0)


def gate_strip(check):
    """9b / 9c: loss probability at q_pitch 0.01, 0.03, 0.10 three ways, plus the finite-memory hazard twin."""
    qs = (.01, .03, .1)
    out = dict(geometry=dict(s=S_STRIP, lam_c=strip_geometry()[2], half_width=STRIP_HALF))
    gens = {}
    for ncell, nodes in ((256, 2048), (512, 4096)):
        e, M, K, lam_c = strip_tables(ncell, nodes)
        gens[f"{ncell}"] = dict(black=generator_survival(e, M, K, lam_c, qs),
                                hazard50=generator_survival(e, M, K, lam_c, qs, hazard=50.),
                                initial_hits=float(M[(e[:-1] >= lam_c-STRIP_HALF-1e-12)
                                                    & (e[:-1] < lam_c+STRIP_HALF-1e-12)].sum()/M.sum()))
    out["generator"] = gens
    jumps, dwell, t307h = {}, {}, {}
    for ncell, nodes in ((256, 2048), (512, 4096)):
        e, M, K, lam_c = strip_tables(ncell, nodes)
        jumps[f"{ncell}"], nj = jump_kernel_survival(e, M, K, lam_c, 200., check, seed=ncell)
        t307h[f"{ncell}"], _ = jump_kernel_survival(e, M, K, lam_c, 200., check, hazard=50., seed=ncell+1)
        dwell[f"{ncell}"], nd = dwell_kernel_survival(e, M, K, lam_c, 200., check, seed=ncell)
    out["jump_kernel"] = dict(black=jumps, hazard50_t307=t307h, n=nj)
    out["dwell_kernel_hazard50"] = dict(rows=dwell, n=nd)
    strm = {}
    for nu in (200., 100.):
        for step in (STEP_M, STEP_M/2):
            strm[f"{nu:g}/{step:g}"] = streaming_survival(nu, step, check, seed=int(nu)+int(step*1000))
        strm[f"{nu:g}/{STEP_M:g}/hazard50"] = streaming_survival(nu, STEP_M, check, hazard=50.,
                                                                  seed=int(nu)+7)
    out["streaming"] = strm
    # gates: fine grid generator as reference
    gen = gens["512"]
    rows, ok = {}, True
    for j, q in enumerate(qs):
        qk = f"{q:g}"
        Lg = 1-gen["black"][j]
        Lg_coarse = 1-gens["256"]["black"][j]
        pj = 1-jumps["512"][qk]
        se_j = math.sqrt(max(pj*(1-pj), 1e-300)/nj)
        pj_c = 1-jumps["256"][qk]
        r = dict(generator=Lg, generator_256=Lg_coarse, jump=pj, jump_se=se_j, jump_256=pj_c)
        r["jump_ok"] = bool(abs(pj-Lg) <= .02+3*se_j and se_j < .01)
        r["grid_change_ok"] = bool(abs(Lg-Lg_coarse) < .01 and abs(pj-pj_c) < .01+2*math.sqrt(2)*se_j)
        for nu in (200., 100.):
            a = strm[f"{nu:g}/{STEP_M:g}"]["survival"][qk]
            b = strm[f"{nu:g}/{STEP_M/2:g}"]["survival"][qk]
            La, Lb = 1-a["S"], 1-b["S"]
            r[f"stream_{nu:g}"] = Lb
            r[f"stream_{nu:g}_se"] = b["se"]
            r[f"stream_{nu:g}_minus_generator"] = Lb-Lg
            r[f"stream_{nu:g}_ok"] = bool(abs(Lb-Lg) <= .02+3*b["se"] and b["se"] < .01)
            r[f"stream_{nu:g}_cadence_change"] = Lb-La
            r[f"stream_{nu:g}_cadence_ok"] = bool(abs(Lb-La) < .01+2*math.hypot(a["se"], b["se"]))
        hz = dict(generator=1-gen["hazard50"][j], dwell=1-dwell["512"][qk], t307=1-t307h["512"][qk])
        for nu in (200., 100.):
            hz[f"stream_{nu:g}"] = 1-strm[f"{nu:g}/{STEP_M:g}/hazard50"]["survival"][qk]["S"]
        sed = math.sqrt(max(hz["dwell"]*(1-hz["dwell"]), 1e-300)/nd)
        se3 = math.sqrt(max(hz["t307"]*(1-hz["t307"]), 1e-300)/nj)
        hz["dwell_minus_generator"] = hz["dwell"]-hz["generator"]
        hz["t307_minus_generator"] = hz["t307"]-hz["generator"]
        hz["dwell_ok"] = bool(abs(hz["dwell"]-hz["generator"]) <= .02+3*sed)
        hz["t307_ok"] = bool(abs(hz["t307"]-hz["generator"]) <= .02+3*se3)
        r["hazard50"] = hz
        good = (r["jump_ok"] and r["grid_change_ok"] and r["stream_200_ok"] and r["stream_100_ok"]
                and r["stream_200_cadence_ok"] and r["stream_100_cadence_ok"] and hz["dwell_ok"] and hz["t307_ok"])
        r["passed"] = bool(good)
        ok &= good
        rows[qk] = r
    out["rows"] = rows
    out["passed"] = bool(ok)
    return out


def gate_lorentz(check):
    """Item 10: fixed speed, per-kick Legendre decay exp(-l(l+1) nu t / 2), l = 1, 2, new operator and T-293's old
    routine (uniform no-drift tube), D and T at 30 keV; |error| <= 0.005 + 3 SE. Also the nu(z) table on T-309's
    18 quantile speeds with T-293's species clocks at n0."""
    import t293_orbits as t93
    import t309_resonance as t9
    from scipy.special import gammaincinv
    dev = "cuda:0"
    N = 65536
    marks = (.5, 1., 3.)
    rows, ok = {}, True
    for sp_name in ("D", "T"):
        sp = t93.species(sp_name)
        for dq in (1e-3, 4e-3):
            res = {}
            # new operator
            xi = wp.array(np.full(N, .5), dtype=wp.float64, device=dev)
            done = 0
            stream = STREAM0+2000+(0 if sp_name == "D" else 10)+int(dq*1e4)
            for mk in marks:
                k = int(round(mk/dq))
                wp.launch(lorentz_run, dim=N, inputs=[xi, wp.float64(dq), stream, done, k-done], device=dev)
                done = k
                x = xi.numpy()
                res[f"new/{mk:g}"] = legendre_row(x, mk)
            # old routine: t293 Tracer in the uniform tube, nu_mode 1, dq = nu dt
            tub = t93.synthetic_table(100., 1., [])
            dt_m = .05
            nu = dq*sp["v"]/dt_m
            rng = np.random.default_rng([STREAM0+2100, int(dq*1e4)])
            rows_ = t93.state(tub, sp, rng.uniform(0, 100, N), .1, 0., .5)
            tr = t93.Tracer(tub, sp, rows_, 1., dt_m=dt_m, nu_on=True, nu_mode=1, nu_pk=nu,
                            stream=STREAM0+2200+int(dq*1e4)+(0 if sp_name == "D" else 50), fine_m=dt_m)
            for mk in marks:
                tr.advance(int(round(mk/dq))-tr.steps)
                stt = tr.read()["state"]
                v = np.sqrt(stt[:, 3]**2+2*stt[:, 4]*t93.g2.BL)
                x = stt[:, 3]/v
                rr = legendre_row(x, mk)
                rr["speed_rel_err"] = float(np.max(np.abs(v/sp["v"]-1)))
                res[f"old/{mk:g}"] = rr
            good = all(r["P1_ok"] and r["P2_ok"] for r in res.values()) and \
                all(r.get("speed_rel_err", 0.) < 1e-12 for r in res.values())
            ok &= good
            rows[f"{sp_name}/{dq:g}"] = dict(res, passed=bool(good))
    # nu(z) on T-309's 18 quantile speeds at s = 0 (n0 = 5e19): T-309's rate rescaled from its peak density
    nut = {}
    for sp_name in ("D", "T"):
        us = [math.sqrt(gammaincinv(1.5, .5*(lo+hi))) for lo, hi in zip(t9.Q_EDGES[:-1], t9.Q_EDGES[1:])]
        nut[sp_name] = [dict(z=u, nu_per_s=float(t9.nu_of_u(sp_name, u))*5e19/t93.N_PK) for u in us]
    return dict(rows=rows, nu_table_n0=nut, passed=bool(ok))


def legendre_row(x, mk):
    n = len(x)
    P1, P2 = x, (3*x*x-1)/2
    p1, p2 = float(P1.mean()), float(P2.mean())
    s1, s2 = float(P1.std(ddof=1)/math.sqrt(n)), float(P2.std(ddof=1)/math.sqrt(n))
    e1, e2 = .5*math.exp(-mk), -.125*math.exp(-3*mk)
    return dict(nu_t=mk, P1=p1, P1_se=s1, P1_exact=e1, P1_err=p1-e1, P1_ok=bool(abs(p1-e1) <= .005+3*s1),
                P2=p2, P2_se=s2, P2_exact=e2, P2_err=p2-e2, P2_ok=bool(abs(p2-e2) <= .005+3*s2))


# ---------------------------------------------------------------- driver

ORDER0 = ("conventions",)
ORDER1 = ("lp", "edge", "dop", "phase")
ORDER2 = ("t307", "t311_30", "t311_24", "speed", "strip", "lorentz")


def gate_fns(check):
    return dict(conventions=lambda: gate_conventions(check), lp=lambda: gate_lp(check),
                edge=lambda: gate_edge(check), dop=lambda: gate_dop(check), phase=lambda: gate_phase(check),
                t307=lambda: gate_t307(check), t311_30=lambda: gate_t311(check, 30.),
                t311_24=lambda: gate_t311(check, 24.), speed=lambda: gate_speed(check),
                strip=lambda: gate_strip(check), lorentz=lambda: gate_lorentz(check))


@lru_cache(maxsize=None)
def code_identity():
    return digest(HERE.read_bytes())


LEGACY_UNITS = ("t307", "t311_30", "t311_24")


@lru_cache(maxsize=None)
def unit_identity(k):
    """Legacy gate units depend only on the sealed modules and their archived tables."""
    if k not in LEGACY_UNITS:
        return code_identity()
    files = [ROOT/"scripts"/f for f in ("t307_alpha_band.py", "t311_alpha_dwell.py", "t297_alpha_te.py",
                                         "t276_alpha.py", "t271_paths.py")]
    files += [ROOT/"logs/t307/tables.json", ROOT/"logs/t311/thresholds.json"]
    return digest(b"".join(p.read_bytes() for p in files))


def write_json(path, value, mirror):
    data = encode(json.loads(json.dumps(value, default=float)))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    mirror.parent.mkdir(parents=True, exist_ok=True)
    mirror.write_bytes(data)
    if digest(mirror.read_bytes()) != digest(data):
        raise ValueError("mirror readback")


def reporter(title, keys_):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Gates", keys=list(keys_), weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def run_gates(upto=2):
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    keys_ = [*ORDER0, *ORDER1, *ORDER2][:{0: 1, 1: 5, 2: 11}[upto]]
    pause, rep, check = reporter("t339_gates", keys_)
    if pause.requested():
        return 3
    wp.init()
    verify_rng("cuda:0")
    g = json.loads(GATES.read_bytes()) if GATES.exists() else dict(seconds={}, ident={})
    for k in [*ORDER0, *ORDER1, *ORDER2]:
        if k in g and g.get("ident", {}).get(k) != unit_identity(k):
            del g[k]
    g.setdefault("ident", {})
    g.setdefault("seconds", {})
    g["code"] = code_identity()
    fns = gate_fns(check)
    try:
        for order, names in ((0, ORDER0), (1, ORDER1), (2, ORDER2)):
            if order > upto:
                break
            for k in names:
                check()
                if k in g:
                    rep.unit_done("Gates", k, already=True)
                    continue
                rep.unit_started("Gates", k)
                rep.set_activity(k)
                t = monotonic()
                g[k] = fns[k]()
                g["seconds"][k] = monotonic()-t
                g["ident"][k] = unit_identity(k)
                write_json(GATES, g, BACKUP/"gates.json")
                rep.unit_done("Gates", k)
                print(f"gate {k}: passed {g[k]['passed']} in {g['seconds'][k]:.1f} s", flush=True)
            g[f"order{order}_passed"] = bool(all(g[k]["passed"] for k in names))
            write_json(GATES, g, BACKUP/"gates.json")
            print(f"order {order}: passed {g[f'order{order}_passed']}", flush=True)
            if not g[f"order{order}_passed"]:
                rep.close(state="failed", message=f"gate order {order} failed")
                return 1
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished gate")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"orders 0-{upto} passed")
    return 0


def slim(x, depth=0):
    """Drop long per-path lists (the full record stays in logs/t339/gates.json and its mirror)."""
    if isinstance(x, dict):
        return {k: slim(v, depth+1) for k, v in x.items()}
    if isinstance(x, list):
        if len(x) > 20 and all(isinstance(v, (int, float)) for v in x):
            a = np.asarray(x, float)
            return dict(n=len(x), min=float(a.min()), max=float(a.max()), mean=float(a.mean()))
        return [slim(v, depth+1) for v in x]
    return x


def write_finding():
    """findings/t339_qh_control.json: stage 1-2 of 6, the gate record slimmed, with code and input digests."""
    g = json.loads(GATES.read_bytes())
    doc = dict(test="T-339", stage="1-2 of 6 (build-order rows 1 and 2; gate orders 0, 1, 2)",
               spec="notes/t339_t340_validation_specs.md section 1",
               code={HERE.name: code_identity(), "gates_run_under": g["code"],
                     "gates_record_sha256": digest(GATES.read_bytes())},
               legacy_identity=unit_identity("t307"), unit_identity=g["ident"],
               orders={f"order{k}": g.get(f"order{k}_passed") for k in range(3)},
               gpu_seconds=g["seconds"], gates={k: slim(g[k]) for k in [*ORDER0, *ORDER1, *ORDER2] if k in g})
    write_json(OUT, doc, BACKUP/OUT.name)
    print(json.dumps(doc["orders"]), sum(g["seconds"].values()), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("gates", "finding"))
    ap.add_argument("--upto", type=int, default=2)
    a = ap.parse_args()
    if a.mode == "finding":
        return write_finding()
    return run_gates(a.upto)


if __name__ == "__main__":
    sys.exit(main())
