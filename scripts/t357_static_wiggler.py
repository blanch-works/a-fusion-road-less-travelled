"""T-357 . Static-wiggler plug (Council 18 kill round batch R . 16; seat B entry 7).

A static multipole ripple at the end of a rigidly rotating column is seen by the rotating ions as an oscillating
field; Rubin & Fisch (2025, arXiv:2502.02008, Eq. 59) give a repulsive magnetostatic ponderomotive barrier.  This
driver counts full-orbit reflection against transmission through such a wiggler, with `scripts/spin_push.py`
(Boris push, Warp field functions; imported, not edited).

Fields (all exact vacuum fields, SI):
  * axisymmetric expander: uniform background B_bg z-hat plus a column solenoid of NL coaxial current loops
    (radius R_sol, elliptic integrals by AGM), about 2.85 T in the column and 0.30 T at the wiggler (z = 4 m);
  * multipole of order m: 2m bars of magnetic charge parallel to z at radius R_bar, alternating sign, with a
    trapezoidal line density (linear ramps); potential chi in closed form, B_rip = -grad chi, so div B = 0 and
    curl B = 0 to rounding away from the bars;
  * rigid E x B rotation: phi0 = kappa psi / (2 pi), psi the axisymmetric flux, kappa = 2 pi Phi0 / psi_a, so the
    E x B frequency is kappa everywhere and Phi0 is the potential of the edge surface psi_a (inward E: ions are
    radially confined, Rubin & Fisch Eq. 41 with omega_E > 0);
  * loaded electrostatic response (labelled sensitivity): 'vac' keeps phi0; 'short' adds the first-order potential
    that makes phi constant along the rippled field lines, phi1 = kappa x_perp . grad_perp G, G = int_{z0}^{z} chi dz
    (straight unperturbed lines in the expanded section), E1 = -grad phi1 in closed form.

Launch: D, T, He2+ (and electrons, expanded plane only) with parallel energy uniform in ten bins over
[0.05, 5] T_i (T_i = 30 keV) and W_perp exponential (mean T_i) in the frame rotating with the guiding centre
(exact rigid-rotor decomposition, Rubin & Fisch Eqs. 41-47).  Plane 'B' is the expanded section just upstream of
the wiggler (z = 1.5 m); plane 'A' is the column centre (z = -1.8 m).  Reflected = back across the launch plane,
transmitted = past z = 7.5 m, wall = outside the wall flux surface.  Radial excursion from the canonical angular
momentum on the axisymmetric field: delta = |dP_phi| / (|m Omega_B| R_G a) at the wiggler field.

Gates (G1-G5) run before the grid; see `gates`.  GPU cases checkpoint to logs/t357/cases/<key>.json.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import ellipe, ellipk

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT/"src"))
CACHE = ROOT/"logs/t357/cases"

import warp as wp  # noqa: E402

import spin_push as SP  # noqa: E402

QE = 1.602176634e-19
ME = 9.1093837015e-31
MU0 = 1.25663706212e-6
KEV = 1e3*QE
TI = 30.0                       # keV
SPEC = {"D": (SP.M_D, 1.0), "T": (SP.M_T, 1.0), "He": (6.6446573450e-27, 2.0), "e": (ME, -1.0)}

# geometry
B_BG = 0.285
R_SOL = 0.6
Z_LOOP0, DZ_LOOP, N_LOOP = -3.6, 0.2, 19       # loops at -3.6 ... 0.0
B_SOL = 2.7
MU0I = B_SOL*DZ_LOOP                            # mu0 I per loop (mu0 n I = B_SOL)
Z_REF, A_REF = 4.0, 0.95                        # edge surface psi_a passes r = 0.95 m at z = 4 m
R_BAR = 1.30
R_WALL_REF = 1.15                               # wall surface passes r = 1.15 m at z = 4 m
ZA, ZB, ZC, ZD = 2.0, 3.5, 4.5, 6.0             # wiggler: ramp, flat, ramp
Z0_SHORT = 0.0                                  # shorted potential is zero upstream of here
PLANES = {"B": (1.5, 1.4, 7.5), "A": (-1.8, -1.9, 7.5)}   # launch z, reflected below, transmitted above
NBIN = 10
E_LO = 0.05                                     # lowest parallel energy, T_i

# parameter vector layout
P_BBG, P_NL, P_RSOL, P_Z0L, P_DZL, P_C, P_KAP, P_NB, P_RBAR, P_LAM, P_ZA, P_ZB, P_ZC, P_ZD, P_SHORT, P_Z0S, \
    P_ZLO, P_ZHI, P_PSIW, P_TH0 = range(20)
NPAR = 20

PI = math.pi
DSER = (3/16, 3/64, 45/2048, 105/8192)          # (1-m/2)E-(1-m)K = pi/2 sum DSER[k] m^(k+2)
FSER = (1/16, 3/64, 75/2048, 245/8192)          # (1-m/2)K-E      = pi/2 sum FSER[k] m^(k+2)
MSER = 3e-3
PI_W = wp.constant(wp.float64(math.pi))
HALF_PI = wp.constant(wp.float64(0.5*math.pi))
TWO_PI = wp.constant(wp.float64(2.0*math.pi))


# ===================================================================== NumPy fields (host, gates, calibration)

def _series(m, c):
    return 0.5*PI*m*m*(c[0] + m*(c[1] + m*(c[2] + m*c[3])))


def loops_np(x, y, z, p):
    """Axisymmetric field (Bx, By, Bz) and flux psi = 2 pi r A_phi (background + loops)."""
    r = np.hypot(x, y)
    bz = np.full(np.shape(r), p[P_BBG], float)
    br = np.zeros(np.shape(r))
    psi = PI*p[P_BBG]*r*r
    C = p[P_C]/PI
    for j in range(int(p[P_NL])):
        zeta = z - (p[P_Z0L] + j*p[P_DZL])
        R = p[P_RSOL]
        s = R*R + r*r + zeta*zeta
        a2 = s - 2*R*r
        b2 = s + 2*R*r
        b = np.sqrt(b2)
        m = 4*R*r/b2
        K, E = ellipk(m), ellipe(m)
        small = m < MSER
        D = np.where(small, _series(m, DSER), (1 - m/2)*E - (1 - m)*K)
        F = np.where(small, _series(m, FSER), (1 - m/2)*K - E)
        bz = bz + C/(2*a2*b)*((R*R - r*r - zeta*zeta)*E + a2*K)
        with np.errstate(invalid="ignore", divide="ignore"):
            br = br + np.where(r > 1e-12, C*zeta*b*D/(2*a2*np.where(r > 1e-12, r, 1.0)), 0.0)
        psi = psi + PI*C*b*F
    with np.errstate(invalid="ignore", divide="ignore"):
        cx = np.where(r > 0, x/np.where(r > 0, r, 1.0), 0.0)
        cy = np.where(r > 0, y/np.where(r > 0, r, 1.0), 0.0)
    return np.stack([br*cx, br*cy, bz], -1), psi


def baxis_np(z, p):
    out = np.full(np.shape(z), p[P_BBG], float)
    for j in range(int(p[P_NL])):
        zeta = z - (p[P_Z0L] + j*p[P_DZL])
        out = out + 0.5*p[P_C]*p[P_RSOL]**2/(p[P_RSOL]**2 + zeta*zeta)**1.5
    return out


def pieces(p):
    lam, za, zb, zc, zd = p[P_LAM], p[P_ZA], p[P_ZB], p[P_ZC], p[P_ZD]
    l1a = lam/(zb - za)
    l1c = -lam/(zd - zc)
    return [(za, zb, -l1a*za, l1a), (zb, zc, lam, 0.0), (zc, zd, lam*zd/(zd - zc), l1c)]


def bars(p):
    nb = int(p[P_NB])
    th = p[P_TH0] + np.arange(nb)*2*PI/max(nb, 1)
    return [(p[P_RBAR]*math.cos(t), p[P_RBAR]*math.sin(t), 1.0 if j % 2 == 0 else -1.0) for j, t in enumerate(th)]


def _s(u, d, rho2):
    """u + d without cancellation (u < 0 branch uses rho^2/(d - u)); real part picks the branch."""
    return np.where(np.real(u) >= 0, u + d, rho2/(d - u))


def chi_np(x, y, z, p):
    """Multipole scalar potential (complex-safe for complex-step derivatives)."""
    out = 0.0*(x + y + z)
    for X, Y, sg in bars(p):
        rx, ry = x - X, y - Y
        rho2 = rx*rx + ry*ry
        for z1, z2, l0, l1 in pieces(p):
            u1, u2 = z1 - z, z2 - z
            d1, d2 = np.sqrt(rho2 + u1*u1), np.sqrt(rho2 + u2*u2)
            L = np.log(_s(u2, d2, rho2)/_s(u1, d1, rho2))
            out = out + sg*((l0 + l1*z)*L + l1*(d2 - d1))
    return out


def brip_np(x, y, z, p):
    """B_rip = -grad chi (closed form, same algebra as the Warp function)."""
    g = np.zeros(np.shape(x) + (3,), dtype=np.result_type(x, y, z, float))
    for X, Y, sg in bars(p):
        rx, ry = x - X, y - Y
        rho2 = rx*rx + ry*ry
        for z1, z2, l0, l1 in pieces(p):
            u1, u2 = z1 - z, z2 - z
            d1, d2 = np.sqrt(rho2 + u1*u1), np.sqrt(rho2 + u2*u2)
            s1, s2 = _s(u1, d1, rho2), _s(u2, d2, rho2)
            Lam = l0 + l1*z
            L = np.log(s2/s1)
            t = Lam*(1/(d2*s2) - 1/(d1*s1)) + l1*(1/d2 - 1/d1)
            g[..., 0] += sg*rx*t
            g[..., 1] += sg*ry*t
            g[..., 2] += sg*(l1*L + Lam*(1/d1 - 1/d2) + l1*(u1/d1 - u2/d2))
    return -g


def _asinh(v):
    return np.arcsinh(v) if not np.iscomplexobj(v) else np.log(v + np.sqrt(v*v + 1))


def _Fr(rho, w, z1, z2, l0, l1):
    """dF/drho and d2F/drho2, F(rho, w) = int_{z1}^{z2} lambda(z'') asinh((w - z'')/rho) dz''."""
    u1, u2 = w - z1, w - z2
    d1, d2 = np.sqrt(rho*rho + u1*u1), np.sqrt(rho*rho + u2*u2)
    Lam = l0 + l1*w
    A = _asinh(u1/rho) - _asinh(u2/rho)
    dd = (u1 - u2)*(u1 + u2)/(d1 + d2)                       # d1 - d2
    S = Lam*dd - 0.5*l1*(u1*d1 - u2*d2) + 0.5*l1*rho*rho*A
    Sp = -Lam*rho*dd/(d1*d2) - l1*rho*(u1/d1 - u2/d2) + l1*rho*A
    return -S/rho, S/(rho*rho) - Sp/rho


def short_np(x, y, z, p):
    """First-order shorted potential phi1 and E1 = -grad phi1 (closed form)."""
    kap = p[P_KAP]
    gx = gy = 0.0*(x + y + z)
    hxx = hxy = hyy = 0.0*(x + y + z)
    for X, Y, sg in bars(p):
        rx, ry = x - X, y - Y
        rho = np.sqrt(rx*rx + ry*ry)
        nx, ny = rx/rho, ry/rho
        for z1, z2, l0, l1 in pieces(p):
            a1, a2 = _Fr(rho, z, z1, z2, l0, l1)
            b1, b2 = _Fr(rho, p[P_Z0S], z1, z2, l0, l1)
            Gr, Grr = sg*(a1 - b1), sg*(a2 - b2)
            gx = gx + Gr*nx
            gy = gy + Gr*ny
            hxx = hxx + Grr*nx*nx + Gr/rho*(1 - nx*nx)
            hyy = hyy + Grr*ny*ny + Gr/rho*(1 - ny*ny)
            hxy = hxy + (Grr - Gr/rho)*nx*ny
    br = brip_np(x, y, z, p)
    phi1 = kap*(x*gx + y*gy)
    ex = -kap*(gx + hxx*x + hxy*y)
    ey = -kap*(gy + hxy*x + hyy*y)
    ez = kap*(x*br[..., 0] + y*br[..., 1])
    return phi1, np.stack([ex, ey, ez], -1)


def fields_np(x, y, z, p):
    """Total B, E, potential phi and axisymmetric flux psi."""
    ba, psi = loops_np(x, y, z, p)
    kap = p[P_KAP]
    B = ba + (brip_np(x, y, z, p) if p[P_NB] > 0 else 0.0)
    E = -kap*np.stack([x*ba[..., 2], y*ba[..., 2], -(x*ba[..., 0] + y*ba[..., 1])], -1)
    phi = kap*psi/(2*PI)
    if p[P_SHORT] > 0 and p[P_NB] > 0:
        p1, e1 = short_np(x, y, z, p)
        E = E + e1
        phi = phi + p1
    return B, E, phi, psi


# ===================================================================== Warp fields

@wp.func
def ser(m: wp.float64, c0: wp.float64, c1: wp.float64, c2: wp.float64, c3: wp.float64):
    return HALF_PI*m*m*(c0 + m*(c1 + m*(c2 + m*c3)))


@wp.func
def agm_ke(m: wp.float64):
    a = wp.float64(1.0)
    b = wp.sqrt(wp.float64(1.0) - m)
    tot = wp.float64(0.5)*m
    w = wp.float64(0.5)
    for it in range(8):
        c = wp.float64(0.5)*(a - b)
        an = wp.float64(0.5)*(a + b)
        b = wp.sqrt(a*b)
        a = an
        w = w*wp.float64(2.0)
        tot = tot + w*c*c
    K = HALF_PI/a
    return wp.vec2d(K, K*(wp.float64(1.0) - tot))


@wp.func
def axi_b(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    r2 = x[0]*x[0] + x[1]*x[1]
    r = wp.sqrt(r2)
    bz = p[0]
    br = wp.float64(0.0)
    C = p[5]/PI_W
    R = p[2]
    for j in range(int(p[1])):
        zeta = x[2] - (p[3] + wp.float64(j)*p[4])
        s = R*R + r2 + zeta*zeta
        a2 = s - wp.float64(2.0)*R*r
        b2 = s + wp.float64(2.0)*R*r
        b = wp.sqrt(b2)
        m = wp.float64(4.0)*R*r/b2
        ke = agm_ke(m)
        D = (wp.float64(1.0) - wp.float64(0.5)*m)*ke[1] - (wp.float64(1.0) - m)*ke[0]
        if m < wp.float64(3e-3):
            D = ser(m, wp.float64(3.0/16.0), wp.float64(3.0/64.0), wp.float64(45.0/2048.0), wp.float64(105.0/8192.0))
        bz = bz + C/(wp.float64(2.0)*a2*b)*((R*R - r2 - zeta*zeta)*ke[1] + a2*ke[0])
        if r > wp.float64(1e-12):
            br = br + C*zeta*b*D/(wp.float64(2.0)*a2*r)
    bx = wp.float64(0.0)
    by = wp.float64(0.0)
    if r > wp.float64(0.0):
        bx = br*x[0]/r
        by = br*x[1]/r
    return wp.vec3d(bx, by, bz)


@wp.func
def axi_psi(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    r2 = x[0]*x[0] + x[1]*x[1]
    r = wp.sqrt(r2)
    psi = PI_W*p[0]*r2
    C = p[5]/PI_W
    R = p[2]
    for j in range(int(p[1])):
        zeta = x[2] - (p[3] + wp.float64(j)*p[4])
        s = R*R + r2 + zeta*zeta
        b2 = s + wp.float64(2.0)*R*r
        b = wp.sqrt(b2)
        m = wp.float64(4.0)*R*r/b2
        ke = agm_ke(m)
        F = (wp.float64(1.0) - wp.float64(0.5)*m)*ke[0] - ke[1]
        if m < wp.float64(3e-3):
            F = ser(m, wp.float64(1.0/16.0), wp.float64(3.0/64.0), wp.float64(75.0/2048.0), wp.float64(245.0/8192.0))
        psi = psi + PI_W*C*b*F
    return psi


@wp.func
def sfun(u: wp.float64, d: wp.float64, rho2: wp.float64):
    if u >= wp.float64(0.0):
        return u + d
    return rho2/(d - u)


@wp.func
def piece_grad(rx: wp.float64, ry: wp.float64, z: wp.float64, z1: wp.float64, z2: wp.float64,
               l0: wp.float64, l1: wp.float64):
    rho2 = rx*rx + ry*ry
    u1 = z1 - z
    u2 = z2 - z
    d1 = wp.sqrt(rho2 + u1*u1)
    d2 = wp.sqrt(rho2 + u2*u2)
    s1 = sfun(u1, d1, rho2)
    s2 = sfun(u2, d2, rho2)
    lam = l0 + l1*z
    L = wp.log(s2/s1)
    t = lam*(wp.float64(1.0)/(d2*s2) - wp.float64(1.0)/(d1*s1)) + l1*(wp.float64(1.0)/d2 - wp.float64(1.0)/d1)
    gz = l1*L + lam*(wp.float64(1.0)/d1 - wp.float64(1.0)/d2) + l1*(u1/d1 - u2/d2)
    return wp.vec3d(rx*t, ry*t, gz)


@wp.func
def piece_lam(k: int, p: wp.array(dtype=wp.float64)):
    """(z1, z2, l0, l1) of trapezoid piece k."""
    lam = p[9]
    za = p[10]
    zb = p[11]
    zc = p[12]
    zd = p[13]
    if k == 0:
        l1 = lam/(zb - za)
        return wp.vec4d(za, zb, -l1*za, l1)
    if k == 1:
        return wp.vec4d(zb, zc, lam, wp.float64(0.0))
    l1 = -lam/(zd - zc)
    return wp.vec4d(zc, zd, lam*zd/(zd - zc), l1)


@wp.func
def rip_b(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    nb = int(p[7])
    g = wp.vec3d(wp.float64(0.0), wp.float64(0.0), wp.float64(0.0))
    for j in range(nb):
        th = p[19] + wp.float64(j)*TWO_PI/wp.float64(nb)
        sg = wp.float64(1.0)
        if j % 2 == 1:
            sg = wp.float64(-1.0)
        rx = x[0] - p[8]*wp.cos(th)
        ry = x[1] - p[8]*wp.sin(th)
        for k in range(3):
            q = piece_lam(k, p)
            g = g + sg*piece_grad(rx, ry, x[2], q[0], q[1], q[2], q[3])
    return -g


@wp.func
def asinh_(v: wp.float64):
    a = wp.abs(v)
    r = wp.log(a + wp.sqrt(a*a + wp.float64(1.0)))
    if v < wp.float64(0.0):
        return -r
    return r


@wp.func
def fr(rho: wp.float64, w: wp.float64, z1: wp.float64, z2: wp.float64, l0: wp.float64, l1: wp.float64):
    u1 = w - z1
    u2 = w - z2
    d1 = wp.sqrt(rho*rho + u1*u1)
    d2 = wp.sqrt(rho*rho + u2*u2)
    lam = l0 + l1*w
    A = asinh_(u1/rho) - asinh_(u2/rho)
    dd = (u1 - u2)*(u1 + u2)/(d1 + d2)
    S = lam*dd - wp.float64(0.5)*l1*(u1*d1 - u2*d2) + wp.float64(0.5)*l1*rho*rho*A
    Sp = -lam*rho*dd/(d1*d2) - l1*rho*(u1/d1 - u2/d2) + l1*rho*A
    return wp.vec2d(-S/rho, S/(rho*rho) - Sp/rho)


@wp.func
def short_e(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    nb = int(p[7])
    kap = p[6]
    gx = wp.float64(0.0)
    gy = wp.float64(0.0)
    hxx = wp.float64(0.0)
    hxy = wp.float64(0.0)
    hyy = wp.float64(0.0)
    for j in range(nb):
        th = p[19] + wp.float64(j)*TWO_PI/wp.float64(nb)
        sg = wp.float64(1.0)
        if j % 2 == 1:
            sg = wp.float64(-1.0)
        rx = x[0] - p[8]*wp.cos(th)
        ry = x[1] - p[8]*wp.sin(th)
        rho = wp.sqrt(rx*rx + ry*ry)
        nx = rx/rho
        ny = ry/rho
        for k in range(3):
            q = piece_lam(k, p)
            a = fr(rho, x[2], q[0], q[1], q[2], q[3])
            b = fr(rho, p[15], q[0], q[1], q[2], q[3])
            Gr = sg*(a[0] - b[0])
            Grr = sg*(a[1] - b[1])
            gx = gx + Gr*nx
            gy = gy + Gr*ny
            hxx = hxx + Grr*nx*nx + Gr/rho*(wp.float64(1.0) - nx*nx)
            hyy = hyy + Grr*ny*ny + Gr/rho*(wp.float64(1.0) - ny*ny)
            hxy = hxy + (Grr - Gr/rho)*nx*ny
    br = rip_b(x, p)
    ex = -kap*(gx + hxx*x[0] + hxy*x[1])
    ey = -kap*(gy + hxy*x[0] + hyy*x[1])
    ez = kap*(x[0]*br[0] + x[1]*br[1])
    return wp.vec3d(ex, ey, ez)


@wp.func
def bfield(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    b = axi_b(x, p)
    if p[7] > wp.float64(0.0):
        b = b + rip_b(x, p)
    return b


@wp.func
def efield(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    kap = p[6]
    if kap == wp.float64(0.0):
        return wp.vec3d(wp.float64(0.0), wp.float64(0.0), wp.float64(0.0))
    b = axi_b(x, p)
    e = -kap*wp.vec3d(x[0]*b[2], x[1]*b[2], -(x[0]*b[0] + x[1]*b[1]))
    if p[14] > wp.float64(0.0) and p[7] > wp.float64(0.0):
        e = e + short_e(x, p)
    return e


@wp.func
def baxis(z: wp.float64, p: wp.array(dtype=wp.float64)):
    out = p[0]
    R = p[2]
    for j in range(int(p[1])):
        zeta = z - (p[3] + wp.float64(j)*p[4])
        q = R*R + zeta*zeta
        out = out + wp.float64(0.5)*p[5]*R*R/(q*wp.sqrt(q))
    return out


@wp.func
def inside(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    if x[2] < p[16] or x[2] > p[17]:
        return int(0)
    r2 = x[0]*x[0] + x[1]*x[1]
    if PI_W*baxis(x[2], p)*r2 > p[18]:
        return int(0)
    return int(1)


@wp.kernel
def diag_kernel(x: wp.array(dtype=wp.vec3d), v: wp.array(dtype=wp.vec3d), mass: wp.array(dtype=wp.float64),
                chg: wp.array(dtype=wp.float64), p: wp.array(dtype=wp.float64),
                p0: wp.array(dtype=wp.float64), dmax: wp.array(dtype=wp.float64)):
    i = wp.tid()
    r = x[i]
    u = v[i]
    pp = mass[i]*(r[0]*u[1] - r[1]*u[0]) + chg[i]*axi_psi(r, p)/TWO_PI
    d = wp.abs(pp - p0[i])
    if d > dmax[i]:
        dmax[i] = d


@wp.kernel
def probe_kernel(x: wp.array(dtype=wp.vec3d), p: wp.array(dtype=wp.float64), b: wp.array(dtype=wp.vec3d),
                 e: wp.array(dtype=wp.vec3d), psi: wp.array(dtype=wp.float64)):
    i = wp.tid()
    b[i] = bfield(x[i], wp.float64(0.0), p)
    e[i] = efield(x[i], wp.float64(0.0), p)
    psi[i] = axi_psi(x[i], p)


_PUSHER = None


def pusher():
    global _PUSHER
    if _PUSHER is None:
        _PUSHER = SP.Pusher(bfield, efield, inside)
    return _PUSHER


def probe(x, p, device):
    x = np.ascontiguousarray(x, float)
    n = len(x)
    X = wp.array(x, dtype=wp.vec3d, device=device)
    P = wp.array(np.asarray(p, float), dtype=wp.float64, device=device)
    b = wp.zeros(n, dtype=wp.vec3d, device=device)
    e = wp.zeros(n, dtype=wp.vec3d, device=device)
    s = wp.zeros(n, dtype=wp.float64, device=device)
    wp.launch(probe_kernel, dim=n, inputs=[X, P, b, e, s], device=device)
    wp.synchronize_device(device)
    return b.numpy(), e.numpy(), s.numpy()


# ===================================================================== configuration

def base_params(phi0_mv=1.0, order=0, eps=0.0, short=False, loops=True, plane="B"):
    p = np.zeros(NPAR)
    p[P_BBG], p[P_NL], p[P_RSOL], p[P_Z0L], p[P_DZL] = B_BG, (N_LOOP if loops else 0), R_SOL, Z_LOOP0, DZ_LOOP
    p[P_C] = MU0I if loops else 0.0
    p[P_RBAR], p[P_ZA], p[P_ZB], p[P_ZC], p[P_ZD], p[P_Z0S] = R_BAR, ZA, ZB, ZC, ZD, Z0_SHORT
    psi_a = float(loops_np(np.array(A_REF), np.array(0.0), np.array(Z_REF), p)[1])
    psi_w = float(loops_np(np.array(R_WALL_REF), np.array(0.0), np.array(Z_REF), p)[1])
    p[P_KAP] = 2*PI*phi0_mv*1e6/psi_a
    p[P_PSIW] = psi_w
    zl, zlo, zhi = PLANES[plane]
    p[P_ZLO], p[P_ZHI] = zlo, zhi
    p[P_SHORT] = 1.0 if short else 0.0
    if order and eps > 0:
        p[P_NB] = 2*order
        p[P_LAM] = 1.0
        p[P_LAM] = eps/ripple_ratio(p)
    return p, psi_a


def ripple_ratio(p, n=720):
    """max over theta of |B_rip| / |B_axi| on the edge surface at the wiggler middle, per unit lambda."""
    zm = 0.5*(p[P_ZB] + p[P_ZC])
    rm = A_REF*math.sqrt(float(baxis_np(np.array(Z_REF), p))/float(baxis_np(np.array(zm), p)))
    th = np.linspace(0, 2*PI, n, endpoint=False)
    x, y, z = rm*np.cos(th), rm*np.sin(th), np.full(n, zm)
    br = brip_np(x, y, z, p)
    ba, _ = loops_np(x, y, z, p)
    return float(np.max(np.linalg.norm(br, axis=-1)/np.linalg.norm(ba, axis=-1)))


def rotor(spec, B, kap):
    m, Z = SPEC[spec]
    om = Z*QE*B/m
    disc = om*om + 4*kap*om
    if disc < 0:
        raise ValueError("Brillouin: no rigid-rotor orbit")
    omB = math.copysign(math.sqrt(disc), om)
    return om, omB, 0.5*(omB - om), -0.5*(om + omB)


def launch(spec, plane, n, p, psi_a, rng, direction=1.0, tkev=TI, ebins=None, pitch_iso=False):
    """Initial x, v (n, 3) plus labels: parallel-energy bin, E_par (keV), flux fraction u, rho."""
    m, Z = SPEC[spec]
    zl = PLANES[plane][0] if isinstance(plane, str) else plane
    BL = float(baxis_np(np.array(zl), p))
    om, omB, wr, wf = rotor(spec, BL, p[P_KAP])
    aL = math.sqrt(psi_a/(PI*BL))
    u = rng.uniform(0.0, 1.0, n)
    RG = aL*np.sqrt(u)
    if pitch_iso:
        E = rng.exponential(tkev, n)*0 + tkev
        mu = rng.uniform(-1, 1, n)
        Epar, Wp = E*mu*mu, E*(1 - mu*mu)
        kbin = np.zeros(n, int)
    else:
        edges = np.linspace(0, 5*tkev, NBIN + 1) if ebins is None else ebins
        lo = np.maximum(edges[:-1], E_LO*tkev)
        kbin = np.repeat(np.arange(len(lo)), int(math.ceil(n/len(lo))))[:n]
        Epar = rng.uniform(lo[kbin], edges[1:][kbin])
        Wp = rng.exponential(tkev, n)
    rho = np.sqrt(2*Wp*KEV/m)/abs(omB)
    t1, t2 = rng.uniform(0, 2*PI, n), rng.uniform(0, 2*PI, n)
    zeta = RG*np.exp(1j*t1) + rho*np.exp(1j*t2)
    dz = 1j*wr*RG*np.exp(1j*t1) + 1j*wf*rho*np.exp(1j*t2)
    vz = direction*np.sqrt(2*Epar*KEV/m)
    x = np.stack([zeta.real, zeta.imag, np.full(n, zl)], -1)
    v = np.stack([dz.real, dz.imag, vz], -1)
    return x, v, dict(kbin=kbin, Epar=Epar, u=u, rho=rho, RG=RG, omB=omB, wr=wr, BL=BL)


def invariants(x, v, spec, p):
    m, Z = SPEC[spec]
    _, _, phi, psi = fields_np(x[:, 0], x[:, 1], x[:, 2], p)
    H = 0.5*m*np.sum(v*v, -1) + Z*QE*phi
    Pphi = m*(x[:, 0]*v[:, 1] - x[:, 1]*v[:, 0]) + Z*QE*psi/(2*PI)
    return H, Pphi


# ===================================================================== one case

def run_case(spec, plane, p, psi_a, n, seed, device, dt_frac=1/40., tmax_fac=3.0, check=None, direction=1.0,
             tkev=TI, pitch_iso=False, launch_z=None):
    rng = np.random.default_rng(seed)
    m, Z = SPEC[spec]
    x, v, lab = launch(spec, plane if launch_z is None else launch_z, n, p, psi_a, rng, direction, tkev,
                       pitch_iso=pitch_iso)
    zl = x[0, 2]
    # step from the largest |Omega_B| on the path (axis field between the stops)
    zz = np.linspace(p[P_ZLO], p[P_ZHI], 400)
    Bmax = float(np.max(baxis_np(zz, p)))
    omB = abs(rotor(spec, Bmax, p[P_KAP])[1])
    dt = dt_frac*2*PI/omB
    vmin = math.sqrt(2*max(E_LO*tkev, 1e-3)*KEV/m) if not pitch_iso else math.sqrt(2*0.02*tkev*KEV/m)
    tmax = tmax_fac*(p[P_ZHI] - p[P_ZLO])/vmin
    nsteps = int(math.ceil(tmax/dt))
    H0, P0 = invariants(x, v, spec, p)
    P = pusher()
    st = P.state_raw(x, v, np.full(n, Z*QE/m), np.zeros(n), params=p, device=device)
    mass = wp.array(np.full(n, m), dtype=wp.float64, device=device)
    chg = wp.array(np.full(n, Z*QE), dtype=wp.float64, device=device)
    p0 = wp.array(P0, dtype=wp.float64, device=device)
    dmax = wp.zeros(n, dtype=wp.float64, device=device)
    chunk = 128
    diag = lambda: wp.launch(diag_kernel, dim=n, inputs=[st.x, st.v, mass, chg, st.params, p0, dmax], device=device)
    done = 0
    block = chunk*40
    t0 = time.time()
    while done < nsteps:
        k = min(block, nsteps - done)
        P.advance(st, dt, k, chunk=chunk, check=diag)
        done += k
        if check is not None:
            check()
        if int(st.alive.numpy().sum()) == 0:
            break
    out = st.numpy()
    xf, vf, alive = out["x"], out["v"], out["alive"]
    H1, P1 = invariants(xf, vf, spec, p)
    refl = (alive == 0) & (xf[:, 2] < p[P_ZLO])
    trans = (alive == 0) & (xf[:, 2] > p[P_ZHI])
    wall = (alive == 0) & ~refl & ~trans
    # excursion normalisation at the wiggler middle
    Bw = float(baxis_np(np.array(0.5*(p[P_ZB] + p[P_ZC])), p))
    omBw = abs(rotor(spec, Bw, p[P_KAP])[1])
    aw = math.sqrt(psi_a/(PI*Bw))
    RGw = np.maximum(aw*np.sqrt(lab["u"]), 0.1*aw)
    norm = m*omBw*RGw*aw
    return dict(refl=refl, trans=trans, wall=wall, und=alive == 1, kbin=lab["kbin"], Epar=lab["Epar"],
                u=lab["u"], dmax=dmax.numpy()/norm, dnet=np.abs(P1 - P0)/norm, dH=np.abs(H1 - H0),
                H0=H0, dP=np.abs(P1 - P0), P0=P0, steps=done, nsteps=nsteps, dt=dt, wall_s=time.time() - t0,
                x0=x, v0=v, xf=xf, vf=vf, lab=lab)


def summarise(r, tkev=TI):
    """Per-bin and weighted reflection; excursion of reflected particles."""
    k = r["kbin"]
    w = np.exp(-r["Epar"]/tkev)
    bins = []
    for b in range(NBIN):
        s = k == b
        if not s.any():
            continue
        rf = r["refl"][s]
        bins.append(dict(bin=b, n=int(s.sum()), refl=float(rf.mean()), trans=float(r["trans"][s].mean()),
                         wall=float(r["wall"][s].mean()), und=float(r["und"][s].mean()),
                         dmax_med_refl=float(np.median(r["dmax"][s][rf])) if rf.any() else None))
    refl = r["refl"]
    ok = refl & (r["dmax"] <= 0.1)
    n = len(refl)
    lo95 = lambda f: float(max(0.0, f - 1.96*math.sqrt(max(f*(1 - f), 1e-12)/n)))
    fw = float(np.sum(w*refl)/np.sum(w))
    return dict(n=n, refl_uniform=float(refl.mean()), refl_flux=fw, refl_flux_lo95=lo95(fw),
                refl_ok_flux=float(np.sum(w*ok)/np.sum(w)), trans=float(r["trans"].mean()),
                wall=float(r["wall"].mean()), und=float(r["und"].mean()),
                dmax_refl_med=float(np.median(r["dmax"][refl])) if refl.any() else None,
                dmax_refl_p90=float(np.quantile(r["dmax"][refl], 0.9)) if refl.any() else None,
                dnet_refl_med=float(np.median(r["dnet"][refl])) if refl.any() else None,
                bins=bins, steps=int(r["steps"]), nsteps=int(r["nsteps"]), dt=float(r["dt"]),
                wall_s=float(r["wall_s"]))


# ===================================================================== gates

def gate_fields(device):
    """G5: div B and curl B of the multipole (complex step), Warp == NumPy, E1 = -grad phi1, loop flux."""
    rng = np.random.default_rng(5)
    out = {}
    for order in (2, 3):
        p, psi_a = base_params(1.0, order, 0.1, short=True)
        n = 200
        r = np.sqrt(rng.uniform(0, 1.0, n))*1.1
        th = rng.uniform(0, 2*PI, n)
        pts = np.stack([r*np.cos(th), r*np.sin(th), rng.uniform(0.5, 7.0, n)], -1)
        h = 1e-30
        J = np.zeros((n, 3, 3))
        Jphi = np.zeros((n, 3))
        gchi = np.zeros((n, 3))
        with np.errstate(all="ignore"):
            for j in range(3):
                q = pts.astype(complex)
                q[:, j] += 1j*h
                J[:, :, j] = np.imag(brip_np(q[:, 0], q[:, 1], q[:, 2], p))/h
                Jphi[:, j] = np.imag(short_np(q[:, 0], q[:, 1], q[:, 2], p)[0])/h
                gchi[:, j] = np.imag(chi_np(q[:, 0], q[:, 1], q[:, 2], p))/h
        Bm = np.linalg.norm(brip_np(pts[:, 0], pts[:, 1], pts[:, 2], p), axis=-1)
        scale = np.max(Bm)/R_BAR
        div = np.abs(J[:, 0, 0] + J[:, 1, 1] + J[:, 2, 2])/scale
        curl = np.linalg.norm(np.stack([J[:, 2, 1] - J[:, 1, 2], J[:, 0, 2] - J[:, 2, 0], J[:, 1, 0] - J[:, 0, 1]], -1),
                              axis=-1)/scale
        brip = brip_np(pts[:, 0], pts[:, 1], pts[:, 2], p)
        e1 = short_np(pts[:, 0], pts[:, 1], pts[:, 2], p)[1]
        ge = np.max(np.linalg.norm(e1 + Jphi, axis=-1))/np.max(np.linalg.norm(e1, axis=-1))
        gb = np.max(np.linalg.norm(brip + gchi, axis=-1))/np.max(Bm)
        Bw, Ew, Sw = probe(pts, p, device)
        Bn, En, phin, Sn = fields_np(pts[:, 0], pts[:, 1], pts[:, 2], p)
        out[f"m{order}"] = dict(div_max=float(div.max()), curl_max=float(curl.max()), B_equals_minus_grad_chi=float(gb),
                                E1_equals_minus_grad_phi1=float(ge),
                                warp_vs_numpy_B=float(np.max(np.linalg.norm(Bw - Bn, axis=-1))/np.max(np.linalg.norm(Bn, axis=-1))),
                                warp_vs_numpy_E=float(np.max(np.linalg.norm(Ew - En, axis=-1))/np.max(np.linalg.norm(En, axis=-1))),
                                warp_vs_numpy_psi=float(np.max(np.abs(Sw - Sn))/np.max(np.abs(Sn))),
                                lam=float(p[P_LAM]))
    # loop field from the flux: B_z = psi_r/(2 pi r), B_r = -psi_z/(2 pi r) (4th-order differences)
    p, _ = base_params(1.0)
    r = rng.uniform(0.05, 0.5, 50)
    z = rng.uniform(-3, 3, 50)
    hh = 1e-4
    f = lambda rr, zz: loops_np(rr, np.zeros_like(rr), zz, p)[1]
    dr = (-f(r + 2*hh, z) + 8*f(r + hh, z) - 8*f(r - hh, z) + f(r - 2*hh, z))/(12*hh)
    dz = (-f(r, z + 2*hh) + 8*f(r, z + hh) - 8*f(r, z - hh) + f(r, z - 2*hh))/(12*hh)
    B, _ = loops_np(r, np.zeros_like(r), z, p)
    out["loops_flux_consistency"] = float(max(np.max(np.abs(dr/(2*PI*r) - B[:, 2])),
                                              np.max(np.abs(-dz/(2*PI*r) - B[:, 0])))/np.max(np.abs(B[:, 2])))
    zz = np.linspace(-6, 8, 2801)
    ba = baxis_np(zz, p)
    out["axis"] = dict(B_column=float(baxis_np(np.array(-1.8), p)), B_launch_B=float(baxis_np(np.array(1.5), p)),
                       B_wiggler_mid=float(baxis_np(np.array(4.0), p)), B_max=float(ba.max()),
                       z_max=float(zz[np.argmax(ba)]))
    return out


def gate_mirror(device, n=4000):
    """G1: zero ripple, zero rotation: reflection matches the adiabatic loss-cone boundary."""
    p, psi_a = base_params(0.0)
    zz = np.linspace(-3.6, 4.0, 3801)
    ba = baxis_np(zz, p)
    zmax, Bmax = float(zz[np.argmax(ba)]), float(ba.max())
    zl = 4.0
    p[P_ZLO], p[P_ZHI] = zmax - 0.5, zl + 0.1
    rng = np.random.default_rng(11)
    spec, tk = "D", 3.0
    m = SPEC[spec][0]
    BL = float(baxis_np(np.array(zl), p))
    E = np.full(n, tk)
    mu = rng.uniform(0.0, 1.0, n)
    Wp, Ep = E*(1 - mu*mu), E*mu*mu
    om = QE*BL/m
    rho = np.sqrt(2*Wp*KEV/m)/om
    RG = 0.1*np.sqrt(rng.uniform(0, 1, n))
    t1, t2 = rng.uniform(0, 2*PI, n), rng.uniform(0, 2*PI, n)
    zeta = RG*np.exp(1j*t1) + rho*np.exp(1j*t2)
    dz = -1j*om*rho*np.exp(1j*t2)
    x = np.stack([zeta.real, zeta.imag, np.full(n, zl)], -1)
    v = np.stack([dz.real, dz.imag, -np.sqrt(2*Ep*KEV/m)], -1)
    dt = 2*PI/(om*Bmax/BL)/40
    nsteps = int(3*(p[P_ZHI] - p[P_ZLO])/math.sqrt(2*0.02*tk*KEV/m)/dt)
    P = pusher()
    st = P.state_raw(x, v, np.full(n, QE/m), np.zeros(n), params=p, device=device)
    P.advance(st, dt, nsteps, chunk=512)
    o = st.numpy()
    refl = (o["alive"] == 0) & (o["x"][:, 2] > p[P_ZHI])
    trans = (o["alive"] == 0) & (o["x"][:, 2] < p[P_ZLO])
    s2 = Wp/E
    pred = s2 > BL/Bmax
    band = np.abs(s2*Bmax/BL - 1) < 0.03
    agree = (pred == refl)[~band]
    H0, _ = invariants(x, v, spec, p)
    H1, _ = invariants(o["x"], o["v"], spec, p)
    return dict(B_launch=BL, B_max=Bmax, z_max=zmax, n=n, refl=float(refl.mean()), trans=float(trans.mean()),
                undecided=float((o["alive"] == 1).mean()), predicted_refl=float(pred.mean()),
                agree_outside_3pct_band=float(agree.mean()), n_band=int(band.sum()),
                dH_rel_max=float(np.max(np.abs(H1 - H0)/H0)), dt=dt, steps=nsteps)


def gate_rotor(device, n=400):
    """G2: uniform field, rigid rotation, no ripple: H, P_phi, rotating-frame energy and mu drift (exact invariants)."""
    out = {}
    p, psi_a = base_params(1.0, loops=False)
    p[P_ZLO], p[P_ZHI], p[P_PSIW] = -1e9, 1e9, 1e9
    B = p[P_BBG]
    for spec in ("D", "T", "He", "e"):
        rng = np.random.default_rng(21)
        m, Z = SPEC[spec]
        x, v, lab = launch(spec, 0.0, n, p, psi_a, rng, 1.0, TI)
        v[:, 2] *= 1e-3
        om, omB, wr, wf = rotor(spec, B, p[P_KAP])
        dt = 2*PI/abs(omB)/40
        steps = 40*200
        P = pusher()
        st = P.state_raw(x, v, np.full(n, Z*QE/m), np.zeros(n), params=p, device=device)
        P.advance(st, dt, steps, chunk=1000)
        o = st.numpy()
        H0, P0 = invariants(x, v, spec, p)
        H1, P1 = invariants(o["x"], o["v"], spec, p)

        def mu(xx, vv):
            z = xx[:, 0] + 1j*xx[:, 1]
            dz = vv[:, 0] + 1j*vv[:, 1]
            return 0.5*m*np.abs(dz - 1j*wr*z)**2/abs(omB)
        mu0, mu1 = mu(x, v), mu(o["x"], o["v"])
        Wrot0 = mu0*abs(omB)
        J0, J1 = H0 - wr*P0, H1 - wr*P1
        out[spec] = dict(Omega_B_over_omegaE=float(omB/p[P_KAP]), omega_rot_over_omegaE=float(wr/p[P_KAP]),
                         gyro_periods=200, dH_rel=float(np.max(np.abs(H1 - H0)/np.abs(H0))),
                         dP_rel=float(np.max(np.abs(P1 - P0))/np.max(np.abs(P0))),
                         dJacobi_over_Wrot=float(np.max(np.abs(J1 - J0)/Wrot0)),
                         dmu_rel=float(np.max(np.abs(mu1 - mu0)/mu0)))
    return out


# ===================================================================== grid

def case_list():
    keys = []
    for plane in ("B", "A"):
        for spec in ("D", "T", "He"):
            keys.append(f"{spec}_{plane}_m0_e0_vac_1MV")
            for order in (2, 3):
                for eps in (0.03, 0.1):
                    for pot in ("vac", "short"):
                        keys.append(f"{spec}_{plane}_m{order}_e{eps}_{pot}_1MV")
    keys.append("e_B_m0_e0_vac_1MV")
    for order in (2, 3):
        for pot in ("vac", "short"):
            keys.append(f"e_B_m{order}_e0.1_{pot}_1MV")
    for order in (2, 3):
        keys.append(f"D_B_m{order}_e0.1_vac_0.5MV")
    keys.append("D_B_m2_e0.1_vac_1MV_halfdt")
    return keys


def parse(key):
    f = key.split("_")
    spec, plane, order, eps, pot, mv = f[0], f[1], int(f[2][1:]), float(f[3][1:]), f[4], float(f[5][:-2])
    return spec, plane, order, eps, pot, mv, key.endswith("halfdt")


def solve_case(key, device, check=None, n_ion=2000, n_e=500):
    spec, plane, order, eps, pot, mv, half = parse(key)
    p, psi_a = base_params(mv, order, eps, short=(pot == "short"), plane=plane)
    n = n_e if spec == "e" else n_ion
    seed = {"D": 1, "T": 2, "He": 3, "e": 4}[spec]*10 + (plane == "A")
    r = run_case(spec, plane, p, psi_a, n, seed, device, dt_frac=(1/80. if half else 1/40.), check=check)
    s = summarise(r)
    s.update(key=key, spec=spec, plane=plane, order=order, eps=eps, pot=pot, phi0_MV=mv,
             lam=float(p[P_LAM]), dH_over_H_max=float(np.max(r["dH"]/np.abs(r["H0"]))),
             dP_over_P_max_ripple_off=(float(np.max(r["dP"])/np.max(np.abs(r["P0"]))) if order == 0 else None))
    return s


def report():
    """Compact verdict table from the cached cases -> findings/t357_static_wiggler.json."""
    rows = []
    for key in case_list():
        d = json.loads((CACHE/f"{key}.json").read_text())
        rows.append(dict(key=key, spec=d["spec"], plane=d["plane"], m=d["order"], eps=d["eps"], pot=d["pot"],
                         phi0_MV=d["phi0_MV"], n=d["n"], refl_uniform=d["refl_uniform"], refl_flux=d["refl_flux"],
                         refl_ok_flux=d["refl_ok_flux"], trans=d["trans"], wall=d["wall"], und=d["und"],
                         dmax_refl_med=d["dmax_refl_med"], dH_over_H_max=d["dH_over_H_max"],
                         refl_by_bin=[b["refl"] for b in d["bins"]]))
    gates = {k: json.loads((CACHE/f"{k}.json").read_text()) for k in ("gate_fields", "gate_mirror", "gate_rotor")}
    fuel = [r for r in rows if r["spec"] in ("D", "T")]
    out = dict(test="T-357", spec="notes/council18_kill_round.md row R . 16 (line 104), verdict row 16 (line 61)",
               geometry=dict(B_column=gates["gate_fields"]["axis"]["B_column"],
                             B_launch_B=gates["gate_fields"]["axis"]["B_launch_B"],
                             B_wiggler_mid=gates["gate_fields"]["axis"]["B_wiggler_mid"], a_wiggler=A_REF,
                             R_bar=R_BAR, wiggler_z=[ZA, ZB, ZC, ZD], planes=PLANES, T_i_keV=TI),
               gates=gates, rows=rows,
               mark=dict(max_fuel_refl_flux=max(r["refl_flux"] for r in fuel),
                         max_fuel_refl_uniform=max(r["refl_uniform"] for r in fuel),
                         fuel_particles=sum(r["n"] for r in fuel), met=False))
    (ROOT/"findings/t357_static_wiggler.json").write_text(json.dumps(out, indent=1, default=float))
    print("report rows", len(rows), "max fuel reflection", out["mark"]["max_fuel_refl_flux"], flush=True)


def main():
    from opentrap.runctl import Phase, PauseRequest, RunReporter, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--pilot", action="store_true", help="CPU pilot: gates on small samples, two tiny cases")
    ap.add_argument("--only", default="")
    ap.add_argument("--report", action="store_true", help="write the findings JSON from the cache (no compute)")
    args = ap.parse_args()
    if args.report:
        report()
        return
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    wp.config.quiet = True
    wp.init()
    dev = "cpu" if args.pilot else args.device
    CACHE.mkdir(parents=True, exist_ok=True)
    if args.pilot:
        t0 = time.time()
        g = gate_fields(dev)
        print(json.dumps(g, indent=1), flush=True)
        print("fields", round(time.time() - t0, 1), flush=True)
        for key in ("D_B_m2_e0.1_vac_1MV",):
            t1 = time.time()
            s = solve_case(key, dev, n_ion=20)
            print(key, {k: s[k] for k in ("refl_flux", "trans", "wall", "und", "steps", "nsteps", "dt")},
                  round(time.time() - t1, 1), flush=True)
        return
    keys = ["gate_fields", "gate_mirror", "gate_rotor"] + case_list()
    if args.only:
        keys = [k for k in keys if k in args.only.split(",")]
    rep = RunReporter(title="T-357 static wiggler", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key="t357_static_wiggler", workers=1, workers_max=1)
    rep.plan([Phase("Cases", keys=keys)])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    try:
        for key in keys:
            path = CACHE/f"{key}.json"
            if path.exists():
                rep.unit_done("Cases", key, already=True)
                continue
            check()
            rep.unit_started("Cases", key)
            rep.set_activity(key)
            t0 = time.time()
            if key == "gate_fields":
                res = gate_fields(dev)
            elif key == "gate_mirror":
                res = gate_mirror(dev)
            elif key == "gate_rotor":
                res = gate_rotor(dev)
            else:
                res = solve_case(key, dev, check)
            res["seconds"] = time.time() - t0
            path.write_text(json.dumps(res, default=float))
            print(key, round(res["seconds"], 1), flush=True)
            rep.unit_done("Cases", key)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first missing case")
        sys.exit(3)
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="all cases cached")


if __name__ == "__main__":
    main()
