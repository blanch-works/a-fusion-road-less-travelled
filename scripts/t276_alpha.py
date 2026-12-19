"""T-276. Central-cell alpha energy deposition (specification: notes/t276_alpha_spec.md, the Astra desk's).

A dilute test alpha in a fixed, homogeneous, common-temperature Maxwellian of electrons, D and T (n0 = n_e =
5e19 m^-3, T = 30 keV, all logs 20), with instantaneous axial absorption on two surfaces advanced on the same
path, and an absorbing thermal handoff at y = E/T <= 1.5. Units: U = v / sqrt(2T/m_alpha), y = u^2, s = t/tau*.

  (b) separated  U_z^2 - (R_T - 1) k >= 0  and  U_z^2 - (R_p - 1) k >= chi     (part E: R_T = 5, R_p = 0.3)
  (a) coincident U_z^2 - (R_T - 1) k >= chi                                    (the T-271 comparison)
  k = U_x^2 + U_y^2, chi = 2 e phi_p / T = 2 x 113/30; equality is lost; tested at birth and after every step.

Collision coefficients per bath j (q_j^2 = m_j/m_alpha, w_j = (n_j/n0) Z_j^2):
  c_j = w_j P(3/2, q_j^2 u^2)/(q_j^2 u^3), b_j = w_j erf(q_j u)/u - c_j/2, a_j = (1 + q_j^2) c_j,
  series below z = 0.05; FP32 table of (A, C, B) on u = 0..20 at 1024 per unit, linear interpolation.
Ito update with all coefficients at the old U:  U' = (1 - A h) U + t G + (p - t)(G.U) U / y,  p = sqrt(C h),
t = sqrt(B h). Paired 1024 fine grid: an update at rate r sums 1024/r consecutive fine normal vectors over
sqrt(1024/r); Philox counter (particle, fine index, stream, 1024), Box-Muller as T-271.
Heat by the endpoint estimator Q_j = T <F_j(y0) - F_j(y_stop)>, F_j(y) = int_0^y c_j/C dz (host FP64), and,
as an independent control, the pre-step rate integral T sum h (2 a_j y - c_j - 2 b_j) on the device.

Modes (Rule W launcher, GPU slot): gates | pilot | run | score (score lives in t276_score.py).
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
from scipy.integrate import quad
from scipy.special import erf, erfcx, gammainc

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm
import t271_paths as tp
from t271_paths import philox, uniform

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t271_paths.py", SCRIPTS/"t271_mirror.py", SCRIPTS/"c17_batches.py",
        SCRIPTS/"check_council11_round2.py"]
CACHE = ROOT/"logs/t276"
BACKUP = MIRROR/"t276"
GATES = CACHE/"gates.json"

# ---------------------------------------------------------------- constants
T_KEV = 30.
AMU = 1.66053906660e-27
E_CH = 1.602176634e-19
EPS0 = 8.8541878128e-12
M_ALPHA = 4.0015
M_E = 0.00054858
N0 = 5e19
LNL = 20.
BATHS = (("e", M_E, 1.), ("D", tm.MASS["D"], .5), ("T", tm.MASS["T"], .5))
CHI = 2*113/30
R_T, R_P = 5., .3
Y_H = 1.5
ULIM = 20.
RES = 1024
SMALL_Z = .05
FINE = 1024
RATES = (256, 512, 1024)
BLOCK = 128
HORIZON = 256                     # tau*; survivors are flagged unresolved, never thermal
BATCH, BATCHES, GROUPS = 65536, 4, 8
E_MONO, E_CTRL = 3520., 3500.
STREAM0 = 2_760_000               # stream = STREAM0 + 1000 family + batch
FAMILY = dict(open=0, maxwell=1, slowing=2, kick=3)
RADIUS_M = 1.6442197023127072     # findings/t249_density.json, the 300 m row
FIELDS_T = (5., 10.)              # edge screen: the spec's 5 T and the part E central 10 T
# Repair candidates (chair, 2026-12-14): separated surfaces at 157.5 kV and 180 kV, R_p = 0.3 and 0.83.
REPAIR = (("x5.25_Rp0.3", 10.5, 5., .3, 0), ("x6_Rp0.3", 12., 5., .3, 2),
          ("x5.25_Rp0.83", 10.5, 5., .83, 2), ("x6_Rp0.83", 12., 5., .83, 3))


def tau_star():
    """tau* = 4 pi eps0^2 m^2 v*^3 / (n0 Z^2 e^4 lnL) in seconds, Z = 2."""
    m = M_ALPHA*AMU
    v = math.sqrt(2*T_KEV*1e3*E_CH/m)
    return 4*math.pi*EPS0**2*m*m*v**3/(N0*4*E_CH**4*LNL)


# ---------------------------------------------------------------- coefficients (host FP64)

def series(z, m):
    z = np.asarray(z, float)
    return sum((-z)**k/(math.factorial(k)*(2*k+m)) for k in range(9))


def triples(u):
    """Per bath (e, D, T) arrays of (a, c, b) at speeds u: shape (3, len(u), 3)."""
    u = np.atleast_1d(np.asarray(u, float))
    out = np.zeros((3, u.size, 3))
    safe = np.where(u > 0, u, 1.)
    for j, (_, mass, w) in enumerate(BATHS):
        q2 = mass/M_ALPHA
        q = math.sqrt(q2)
        z = q2*u*u
        small = z <= SMALL_Z
        c = np.where(small, 4*w*q*series(z, 3)/math.sqrt(math.pi), w*gammainc(1.5, z)/(q2*safe**3))
        e = np.where(small, 2*q*series(z, 1)/math.sqrt(math.pi), erf(q*u)/safe)
        b = w*e-c/2
        out[j] = np.column_stack([(1+q2)*c, c, b])
    return out


def triples_quad(u):
    """Independent route: c = 4 w q S3/sqrt(pi), erf(qu)/u = 2 q S1/sqrt(pi), S_m by quadrature."""
    out = np.zeros((3, 3))
    for j, (_, mass, w) in enumerate(BATHS):
        q2 = mass/M_ALPHA
        q = math.sqrt(q2)
        z = q2*u*u
        s1 = quad(lambda t: math.exp(-z*t*t), 0, 1, epsabs=0, epsrel=1e-13, limit=200)[0]
        s3 = quad(lambda t: t*t*math.exp(-z*t*t), 0, 1, epsabs=0, epsrel=1e-13, limit=200)[0]
        c = 4*w*q*s3/math.sqrt(math.pi)
        b = w*2*q*s1/math.sqrt(math.pi)-c/2
        out[j] = ((1+q2)*c, c, b)
    return out


@lru_cache(maxsize=None)
def tables():
    """FP32 aggregate (A, C, B) and per-bath tables on u = 0..20 at RES per unit."""
    u = np.arange(int(ULIM*RES)+1)/RES
    tr = triples(u)
    agg = tr.sum(0)
    if not (np.all(np.isfinite(tr)) and np.all(agg > 0)):
        raise ValueError("invalid collision table")
    return agg.astype(np.float32), tr.astype(np.float32)


def aggregate(u):
    return triples(u).sum(0)


# ---------------------------------------------------------------- endpoint heat primitive F_j

FRES = 4096


@lru_cache(maxsize=None)
def f_table():
    """F_j at nodes y = u^2, u = 0..20 at FRES per unit; per-interval 5-point Gauss-Legendre of 2u c_j/C."""
    x, wt = np.polynomial.legendre.leggauss(5)
    nodes = np.arange(int(ULIM*FRES)+1)/FRES
    lo, hi = nodes[:-1], nodes[1:]
    mid, half = (lo+hi)/2, (hi-lo)/2
    pts = (mid[:, None]+half[:, None]*x[None, :]).ravel()
    tr = triples(pts)
    C = tr[:, :, 1].sum(0)
    F = np.zeros((3, nodes.size))
    for j in range(3):
        g = (2*pts*tr[j, :, 1]/C).reshape(lo.size, 5)
        F[j, 1:] = np.cumsum((g*wt[None, :]).sum(1)*half)
    return nodes**2, F


def F(y):
    """(3, n) values of F_e, F_D, F_T at y, linear in y between nodes (keeps sum_j F_j = y)."""
    yn, Fn = f_table()
    y = np.asarray(y, float)
    return np.stack([np.interp(y, yn, Fn[j]) for j in range(3)])


def F_quad(y, y0=0.):
    """Independent: int_{y0}^{y} c_j/C dz by adaptive quadrature in y."""
    def ratio(z, j):
        tr = triples(math.sqrt(z))[:, 0, 1]
        return tr[j]/tr.sum()
    cuts = sorted({y0, y, *[c for c in (1., 4., 16., 64., 150.) if y0 < c < y]})
    return np.array([sum(quad(ratio, a, b, args=(j,), epsabs=0, epsrel=1e-12, limit=400)[0]
                          for a, b in zip(cuts, cuts[1:])) for j in range(3)])


# ---------------------------------------------------------------- exact and Stix references

def exact_mean_time(y0, yh=Y_H):
    """Mean first-passage time (tau*) from y0 down to yh in the no-escape operator."""
    def f(u):
        return (1+math.sqrt(math.pi)*erfcx(u)/(2*u))/(u*aggregate(u)[0, 1])
    a, b = math.sqrt(yh), math.sqrt(y0)
    cuts = [a]+[c for c in (2., 3., 5., 8.) if a < c < b]+[b]
    return sum(quad(f, lo, hi, epsabs=0, epsrel=1e-12, limit=400)[0] for lo, hi in zip(cuts, cuts[1:]))


def stix():
    """Stix constants and closed forms (keV, s), with the IPP normalisations and direct integrals."""
    ts_star = tau_star()
    qe = math.sqrt(M_E/M_ALPHA)
    g = 4*1.*qe/(3*math.sqrt(math.pi))
    J = sum(w*M_ALPHA/mass for name, mass, w in BATHS if name != "e")
    t_s = ts_star/g
    e_c = T_KEV*(J/g)**(2/3)
    ipp_ts = 6.27e8*(M_ALPHA/4)*(T_KEV*1e3)**1.5/(N0*1e-6*LNL)
    ipp_ec = 14.8*T_KEV*M_ALPHA*(.5/tm.MASS["D"]+.5/tm.MASS["T"])**(2/3)

    def time(e0, el):
        return t_s/3*math.log((1+(e0/e_c)**1.5)/(1+(el/e_c)**1.5))

    def G(X):
        return (math.log((X*X-X+1)/(1+X)**2)/3+2/math.sqrt(3)*(math.atan((2*X-1)/math.sqrt(3))+math.pi/6))

    def q_ion(e0, el):
        return e_c*(G(math.sqrt(e0/e_c))-G(math.sqrt(el/e_c)))

    def direct_time(e0, el):
        return quad(lambda e: 1/((2*e/t_s)*(1+(e_c/e)**1.5)), el, e0, epsabs=0, epsrel=1e-12)[0]

    def direct_ion(e0, el):
        # ion share of dE: (E_c/E)^1.5 / (1 + (E_c/E)^1.5)
        return quad(lambda e: 1/(1+(e/e_c)**1.5), el, e0, epsabs=0, epsrel=1e-12)[0]

    wD, wT = .5*M_ALPHA/tm.MASS["D"], .5*M_ALPHA/tm.MASS["T"]
    return dict(tau_star_s=ts_star, g=g, J=J, t_s=t_s, E_c_keV=e_c, ipp_t_s=ipp_ts, ipp_E_c_keV=ipp_ec,
                time=time, q_ion=q_ion, direct_time=direct_time, direct_ion=direct_ion,
                share_D=wD/J, share_T=wT/J)


# ---------------------------------------------------------------- loss surfaces

def make_masks(chi=CHI, rt=R_T, rp=R_P, extra=None):
    """Mask list: (b) separated, (a) coincident at the same chi and R_T, then extra separated masks.
    parent = index of a superset with a lower index (the nesting the kernel asserts)."""
    out = [dict(name="b", chi=chi, rt=rt, rp=rp, parent=-1), dict(name="a", chi=chi, rt=rt, rp=rt, parent=0)]
    for name, c, t, p, par in (REPAIR if extra is None else extra):
        out.append(dict(name=name, chi=c, rt=t, rp=p, parent=par))
    return out


def lost_host(U, masks=None):
    """FP64 predicates, one boolean column per mask: U_z^2 - (R_T - 1) k >= 0 and U_z^2 - (R_p - 1) k >= chi."""
    masks = MASKS if masks is None else masks
    U = np.asarray(U, float)
    k = U[:, 0]**2+U[:, 1]**2
    zz = U[:, 2]**2
    return np.column_stack([(zz-(mk["rt"]-1)*k >= 0) & (zz-(mk["rp"]-1)*k >= mk["chi"]) for mk in masks])


MASKS = make_masks()
ONE = MASKS[:1]                    # controls with escape disabled carry one mask


def prompt_probability(y, chi, rt, rp):
    """Isotropic prompt-loss probability at y: l = 1 - mu^2 allowed below min(1/R_T, (1 - chi/y)/R_p)."""
    y = np.asarray(y, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        l = np.minimum(1/rt, np.where(y > 0, (1-chi/y)/rp, -1.))
    return np.where(y >= chi, 1-np.sqrt(1-np.clip(l, 0, 1)), 0.)


# ---------------------------------------------------------------- device kernel

@wp.func
def escapes(v: wp.vec3, rt: float, rp: float, chi: float):
    k = v[0]*v[0]+v[1]*v[1]
    zz = v[2]*v[2]
    if zz-(rt-1.0)*k >= 0.0:
        if zz-(rp-1.0)*k >= chi:
            return 1
    return 0


@wp.func
def interp(tab: wp.array(dtype=wp.vec3), k: int, f: float):
    return tab[k]*(1.0-f)+tab[k+1]*f


@wp.func
def take(i: int, mm: int, kind: int, st: int, yn: float, r: float, acc_y: float, acc_e: float, acc_d: float,
         acc_t: float, status: wp.array2d(dtype=int), step_at: wp.array2d(dtype=int),
         ystop: wp.array2d(dtype=float), resid: wp.array2d(dtype=float), base: wp.array2d(dtype=wp.float64),
         snap: wp.array2d(dtype=wp.float64)):
    status[i, mm] = kind
    step_at[i, mm] = st
    ystop[i, mm] = yn
    resid[i, mm] = r
    snap[i, 4*mm] = base[i, 0]+wp.float64(acc_y)
    snap[i, 4*mm+1] = base[i, 1]+wp.float64(acc_e)
    snap[i, 4*mm+2] = base[i, 2]+wp.float64(acc_d)
    snap[i, 4*mm+3] = base[i, 3]+wp.float64(acc_t)
    return 0


@wp.kernel
def alpha_step(vs: wp.array(dtype=wp.vec3), status: wp.array2d(dtype=int), step_at: wp.array2d(dtype=int),
               ystop: wp.array2d(dtype=float), resid: wp.array2d(dtype=float),
               base: wp.array2d(dtype=wp.float64), snap: wp.array2d(dtype=wp.float64),
               umax2: wp.array(dtype=float), fatal: wp.array(dtype=int),
               table: wp.array(dtype=wp.vec3), te: wp.array(dtype=wp.vec3), td: wp.array(dtype=wp.vec3),
               tt: wp.array(dtype=wp.vec3), mchi: wp.array(dtype=float), mrt: wp.array(dtype=float),
               mrp: wp.array(dtype=float), mpar: wp.array(dtype=int), M: int, stream: int, start: int, n: int,
               m: int, dt: float, rnorm: float, sign: float, escape: int, handoff: int, yh: float, heat: int,
               ulim2: float):
    """Masks are processed in index order; a mask's parent (its superset) has a lower index."""
    i = wp.tid()
    nlive = int(0)
    for mm in range(M):
        if status[i, mm] == 0:
            nlive = nlive+1
    if fatal[i] != 0 or nlive == 0:
        return
    v = vs[i]
    um = umax2[i]
    acc_y = float(0.0)
    acc_e = float(0.0)
    acc_d = float(0.0)
    acc_t = float(0.0)
    for j in range(n):
        a = wp.dot(v, v)
        if not (a < ulim2):
            fatal[i] = 1
            break
        pos = wp.sqrt(a)*float(wp.static(RES))
        k = int(pos)
        f = pos-float(k)
        z = interp(table, k, f)
        if heat != 0:
            ze = interp(te, k, f)
            zd = interp(td, k, f)
            zt = interp(tt, k, f)
            acc_e = acc_e+(2.0*ze[0]*a-ze[1]-2.0*ze[2])*dt
            acc_d = acc_d+(2.0*zd[0]*a-zd[1]-2.0*zd[2])*dt
            acc_t = acc_t+(2.0*zt[0]*a-zt[1]-2.0*zt[2])*dt
        acc_y = acc_y+a*dt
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
        um = wp.max(um, yn)
        st = start+j+1
        if escape != 0:
            kk = v[0]*v[0]+v[1]*v[1]
            for mm in range(M):
                if status[i, mm] == 0:
                    if escapes(v, mrt[mm], mrp[mm], mchi[mm]) == 1:
                        par = mpar[mm]
                        if par >= 0:
                            if status[i, par] == 0:
                                fatal[i] = 3                  # a subset escaped before its superset
                        take(i, mm, 1, st, yn, v[2]*v[2]-(mrp[mm]-1.0)*kk-mchi[mm], acc_y, acc_e, acc_d,
                             acc_t, status, step_at, ystop, resid, base, snap)
                        nlive = nlive-1
        if handoff != 0:
            if yn <= yh:
                for mm in range(M):
                    if status[i, mm] == 0:
                        take(i, mm, 2, st, yn, 0.0, acc_y, acc_e, acc_d, acc_t, status, step_at, ystop, resid,
                             base, snap)
                nlive = 0
        if nlive == 0:
            break
    vs[i] = v
    umax2[i] = um
    base[i, 0] = base[i, 0]+wp.float64(acc_y)
    base[i, 1] = base[i, 1]+wp.float64(acc_e)
    base[i, 2] = base[i, 2]+wp.float64(acc_d)
    base[i, 3] = base[i, 3]+wp.float64(acc_t)


@wp.kernel
def classify(vs: wp.array(dtype=wp.vec3), out: wp.array(dtype=int), rt: float, rp: float, chi: float):
    i = wp.tid()
    out[i] = escapes(vs[i], rt, rp, chi)


@wp.kernel
def lookup(us: wp.array(dtype=float), table: wp.array(dtype=wp.vec3), out: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    pos = us[i]*float(wp.static(RES))
    k = int(pos)
    out[i] = interp(table, k, pos-float(k))


def classify_gpu(U, masks=None, device="cuda:0"):
    """Device predicates, one boolean column per mask."""
    masks = MASKS if masks is None else masks
    vs = wp.array(np.asarray(U, np.float32), dtype=wp.vec3, device=device)
    cols = []
    for mk in masks:
        out = wp.zeros(len(U), dtype=int, device=device)
        wp.launch(classify, dim=len(U), inputs=[vs, out, float(mk["rt"]), float(mk["rp"]), float(mk["chi"])],
                  device=device)
        cols.append(out.numpy().astype(bool))
    return np.column_stack(cols)


def lookup_gpu(u, device="cuda:0"):
    agg, _ = tables()
    us = wp.array(np.asarray(u, np.float32), dtype=float, device=device)
    tab = wp.array(agg, dtype=wp.vec3, device=device)
    out = wp.zeros(len(u), dtype=wp.vec3, device=device)
    wp.launch(lookup, dim=len(u), inputs=[us, tab, out], device=device)
    return out.numpy().astype(float)


def stream_of(family, batch):
    if not 0 <= batch < 1000:
        raise ValueError("batch")
    return STREAM0+1000*FAMILY[family]+batch


def run_paths(U0, status0, stream, rate, horizon, check, *, masks=None, escape=True, handoff=True, heat=True,
              sign=1., steps=None, device="cuda:0"):
    """Advance paths until every mask has stopped or the horizon (tau*) is reached. Host arrays back.
    status0 has one column per mask (1 = already lost at birth)."""
    masks = MASKS if masks is None else masks
    if FINE % rate:
        raise ValueError("rate must divide the fine grid")
    for j, mk in enumerate(masks):
        if not -1 <= mk["parent"] < j:
            raise ValueError("mask parents must precede their subsets")
    n, M = len(U0), len(masks)
    status0 = np.asarray(status0, np.int32)
    if status0.shape != (n, M):
        raise ValueError("status shape")
    agg, per = tables()
    tab = wp.array(agg, dtype=wp.vec3, device=device)
    te, td, tt = (wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3))
    mchi, mrt, mrp = (wp.array(np.array([mk[k] for mk in masks], np.float32), dtype=float, device=device)
                      for k in ("chi", "rt", "rp"))
    mpar = wp.array(np.array([mk["parent"] for mk in masks], np.int32), dtype=int, device=device)
    vs = wp.array(np.asarray(U0, np.float32), dtype=wp.vec3, device=device)
    status = wp.array(status0, dtype=int, device=device)
    step_at = wp.zeros((n, M), dtype=int, device=device)
    ystop = wp.zeros((n, M), dtype=float, device=device)
    resid = wp.zeros((n, M), dtype=float, device=device)
    base = wp.zeros((n, 4), dtype=wp.float64, device=device)
    snap = wp.zeros((n, 4*M), dtype=wp.float64, device=device)
    u2 = np.sum(np.asarray(U0, np.float32).astype(float)**2, axis=1)
    umax2 = wp.array(u2.astype(np.float32), dtype=float, device=device)
    fatal = wp.zeros(n, dtype=int, device=device)
    if not (np.all(np.isfinite(u2)) and u2.max() < ULIM**2):
        raise ValueError(f"birth speed out of table: max u {math.sqrt(u2.max())}")
    m = FINE//rate
    total = steps if steps is not None else horizon*rate
    done = 0
    for start in range(0, total, BLOCK):
        if (start//BLOCK) % 8 == 0:
            wp.synchronize_device(device)
            check()
            if start and steps is None:
                if fatal.numpy().any():
                    break
                if (escape or handoff) and not (status.numpy() == 0).any():
                    break
        wp.launch(alpha_step, dim=n, inputs=[vs, status, step_at, ystop, resid, base, snap, umax2, fatal,
                                             tab, te, td, tt, mchi, mrt, mrp, mpar, M, stream, start,
                                             min(BLOCK, total-start), m, 1./rate, 1./math.sqrt(m), float(sign),
                                             int(escape), int(handoff), float(Y_H), int(heat), float(ULIM**2)],
                  device=device)
        done = start+min(BLOCK, total-start)
    wp.synchronize_device(device)
    out = dict(v=vs.numpy().astype(float), status=status.numpy(), step=step_at.numpy(), ystop=ystop.numpy(),
               resid=resid.numpy(), base=base.numpy(), snap=snap.numpy(), umax=np.sqrt(umax2.numpy()),
               fatal=fatal.numpy(), steps_run=done)
    if out["fatal"].any():
        bad = out["fatal"]
        raise ValueError(f"fatal paths: overflow {int((bad == 1).sum())}, nesting {int((bad == 3).sum())}, "
                         f"max u {float(out['umax'].max())}")
    return out


# ---------------------------------------------------------------- births

def directions(stream, n):
    """Isotropic unit vectors from the host generator, substream 0 (shared by every open source)."""
    r = np.random.default_rng([stream, 0])
    mu = 2*r.random(n)-1
    ph = 2*math.pi*r.random(n)
    s = np.sqrt(1-mu*mu)
    return np.column_stack([s*np.cos(ph), s*np.sin(ph), mu])


def mono(stream, n, e_kev):
    y0 = np.full(n, e_kev/T_KEV)
    return directions(stream, n)*np.sqrt(y0)[:, None], y0, {}


Q_KEV = 17600.
KAPPA = .8                 # mass-number share of helium in the birth split; m_alpha stays 4.0015 for the clock
ER_STEP, ER_TOP = .02, 60*T_KEV


@lru_cache(maxsize=None)
def relative_energy_cdf(step=ER_STEP):
    """Inverse-CDF table of the reacting-pair relative energy, weight sigma(E) E exp(-E/T) on [0, 60T]
    (t275_closure cross-section), trapezoid in FP64, flat tails dropped. Returns (cdf, energy, mean)."""
    from check_council11_round2 import sigma_dt_m2
    e = np.arange(0., ER_TOP+step/2, step)
    w = np.zeros_like(e)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        w[1:] = sigma_dt_m2(e[1:])*e[1:]*np.exp(-e[1:]/T_KEV)
    inc = .5*(w[1:]+w[:-1])*step
    cdf = np.r_[0., np.cumsum(inc)]
    cdf /= cdf[-1]
    keep = np.r_[True, np.diff(cdf) > 0]
    mean = float(np.sum(np.diff(cdf)*(e[1:]+e[:-1])/2))
    return cdf[keep], e[keep], mean


def thermal(stream, n):
    """Isotropic two-body births in the pair centre of mass (spec section 3), rotated onto the shared
    mono directions. Host substreams: 1 relative energy, 2 centre-of-mass normals xi, 3 CM-frame direction."""
    cdf, energy, _ = relative_energy_cdf()
    er = np.interp(np.random.default_rng([stream, 1]).random(n), cdf, energy)
    xi = np.random.default_rng([stream, 2]).normal(size=(n, 3))
    n0 = directions_sub(stream, n, 3)
    eps = (1-KAPPA)*(Q_KEV+er)
    K = np.sum(xi*xi, axis=1)*T_KEV/2
    U = np.sqrt(eps/T_KEV)[:, None]*n0+math.sqrt(KAPPA/2)*xi
    e0 = T_KEV*np.sum(U*U, axis=1)
    cosang = np.sum(xi*n0, axis=1)/np.linalg.norm(xi, axis=1)
    identity = eps+KAPPA*K+2*np.sqrt(eps*KAPPA*K)*cosang
    d = directions(stream, n)
    y0 = e0/T_KEV
    extra = dict(E0=e0, Epair=K+er, K=K, Er=er, mu=d[:, 2], mu2=d[:, 2]**2, E0sq_src=e0*e0,
                 identity_err=np.abs(identity-e0))
    return d*np.sqrt(y0)[:, None], y0, extra


def directions_sub(stream, n, sub):
    r = np.random.default_rng([stream, sub])
    mu = 2*r.random(n)-1
    ph = 2*math.pi*r.random(n)
    s = np.sqrt(1-mu*mu)
    return np.column_stack([s*np.cos(ph), s*np.sin(ph), mu])


SOURCES = {"mono3520": lambda s, n: mono(s, n, E_MONO), "mono3500": lambda s, n: mono(s, n, E_CTRL),
           "thermal": thermal}


# ---------------------------------------------------------------- tallies

HIST_BINS, HIST_WIDTH = 1024, .25        # stop-time histogram in tau*


def edge_weight(e0_kev, mu0, field):
    rho = np.sqrt(2*M_ALPHA*AMU*e0_kev*1e3*E_CH)/(2*E_CH*field)
    return np.maximum(0., 1-rho*np.sqrt(np.clip(1-mu0*mu0, 0, 1))/RADIUS_M)**2


def summarise(U0, y0, e0, prompt, out, rate, masks, extra=None):
    """Per-mask grouped sums (GROUPS equal groups in path order) plus unit diagnostics."""
    n = len(y0)
    h = 1/rate
    T = T_KEV
    grp = np.arange(n)//(n//GROUPS)
    mu0 = U0[:, 2]/np.sqrt(np.sum(U0*U0, axis=1))
    Fy0 = F(y0)
    ws = {f: edge_weight(e0, mu0, f) for f in FIELDS_T}
    res = {}
    tstop = np.zeros((n, len(masks)), int)
    for m, mk in enumerate(masks):
        st, step, ys = out["status"][:, m], out["step"][:, m], out["ystop"][:, m].astype(float)
        pr = prompt[:, m]
        late = (st == 1) & ~pr
        therm = st == 2
        unres = st == 0
        if np.any(pr & (st != 1)) or np.any(pr & (step != 0)):
            raise ValueError("prompt record")
        tstop[:, m] = np.where(pr, 0, step)
        ex = np.where(pr, e0, np.where(late, T*ys, 0.))
        yend = np.where(pr, y0, np.where(late, ys, Y_H))
        Q = T*(Fy0-F(yend))
        Q[:, unres] = 0.
        t = np.where(pr, 0., step*h)
        snap = out["snap"][:, 4*m:4*m+4]
        ie = np.where(pr, 0., T*snap[:, 0])
        rq = np.where(pr[None, :], 0., T*snap[:, 1:].T)
        p_an = prompt_probability(y0, mk["chi"], mk["rt"], mk["rp"])
        cols = dict(n=np.ones(n), E0=e0, E0sq=e0*e0, Ex=ex, Exsq=ex*ex, X=e0-ex, Xsq=(e0-ex)**2,
                    n_prompt=pr*1., Ex_prompt=np.where(pr, ex, 0.), n_late=late*1., Ex_late=np.where(late, ex, 0.),
                    n_H=therm*1., Qe=Q[0], QD=Q[1], QT=Q[2], t=t, tsq=t*t, IE=ie,
                    Re=rq[0], RD=rq[1], RT=rq[2], over=np.where(therm, Y_H-ys, 0.),
                    n_unres=unres*1., res_ind=pr-p_an, res_E=e0*(pr-p_an), p_an=p_an)
        for f, w in ws.items():
            cols[f"W{f:g}"] = w*(e0-ex)
            cols[f"Wx{f:g}"] = 1-w
            cols[f"WxE{f:g}"] = (1-w)*e0
        if extra:
            cols.update(extra)
        sums = {k: np.bincount(grp, weights=v, minlength=GROUPS).tolist() for k, v in cols.items()}
        hist = np.bincount(np.minimum((t[~unres]/HIST_WIDTH).astype(int), HIST_BINS-1), minlength=HIST_BINS)
        res[mk["name"]] = dict(sums=sums, hist=hist.tolist(),
                               min_plug_residual=float(out["resid"][late, m].min()) if late.any() else None,
                               max_overshoot=float((Y_H-ys[therm]).max()) if therm.any() else None,
                               max_handoff_y=float(ys[therm].max()) if therm.any() else None,
                               min_exit_y=float(ys[late].min()) if late.any() else None)
    nest = {}
    S = out["status"]
    for m, mk in enumerate(masks):
        p = mk["parent"]
        if p < 0:
            continue
        both = (S[:, m] != 0) & (S[:, p] != 0)
        nest[f"{mk['name']}_in_{masks[p]['name']}"] = dict(
            time_order=int(((tstop[:, p] > tstop[:, m]) & both).sum()),
            ash_order=int(((S[:, p] == 2) & (S[:, m] != 2)).sum()),
            prompt_order=int((prompt[:, m] & ~prompt[:, p]).sum()),
            escape_order=int(((S[:, m] == 1) & (S[:, p] != 1)).sum()))
    return dict(masks=res, nesting=nest, nesting_violations=sum(sum(v.values()) for v in nest.values()),
                max_u=float(out["umax"].max()), steps_run=int(out["steps_run"]),
                mean_updates=float(np.mean(tstop.max(1))), unresolved=int((S == 0).sum()))


def open_unit(source, rate, batch, check, masks=None, n=BATCH):
    masks = MASKS if masks is None else masks
    stream = stream_of("open", batch)
    U0, y0, extra = SOURCES[source](stream, n)
    e0 = extra.pop("E0", T_KEV*y0)
    ident = extra.pop("identity_err", None)
    prompt = lost_host(U0, masks)
    out = run_paths(U0, prompt.astype(np.int32), stream, rate, HORIZON, check, masks=masks)
    v = summarise(U0, y0, e0, prompt, out, rate, masks, extra)
    v.update(source=source, rate=rate, batch=batch, stream=stream, mask_list=masks)
    if ident is not None:
        v["kinetic_identity_max_keV"] = float(ident.max())
    return v


# ---------------------------------------------------------------- pre-production gates

def gate_host():
    """Coefficient identities, F_j, Stix scales and the exact references. No GPU."""
    out, ok = {}, {}
    agg, per = tables()
    out["table_rows"] = int(agg.shape[0])
    ok["table_positive_finite"] = bool(np.all(np.isfinite(per)) and np.all(agg > 0))
    pts = [0., 1e-5, .01, 1., math.sqrt(1.5), math.sqrt(CHI), math.sqrt(E_MONO/T_KEV), 19.99]
    for _, mass, _ in BATHS:
        zc = math.sqrt(SMALL_Z*M_ALPHA/mass)
        if zc < ULIM:
            pts += [zc*(1-1e-9), zc*(1+1e-9)]
    worst = 0.
    for u in pts:
        mine = triples(u)[:, 0, :]
        ref = triples_quad(u)
        worst = max(worst, float(np.max(np.abs(mine/ref-1))))
    out["triples_vs_quadrature_worst_rel"] = worst
    ok["triples_1e-11"] = worst <= 1e-11
    us = np.array([p for p in pts if p < ULIM-1e-3]+list(np.linspace(.0013, 19.9, 97)))
    dev = lookup_gpu(us)
    ref = aggregate(us.astype(np.float32).astype(float))
    out["gpu_interp_worst_rel"] = float(np.max(np.abs(dev/ref-1)))
    ok["gpu_interp_5e-6"] = out["gpu_interp_worst_rel"] <= 5e-6
    rng = np.random.default_rng(276)
    ys = np.sort(rng.uniform(.01, 390., 32))
    Fq = np.array([F_quad(y) for y in ys]).T
    Ft = F(ys)
    out["F_vs_quadrature_worst"] = float(np.max(np.abs(Ft-Fq)))
    out["F_sum_minus_y_worst"] = float(np.max(np.abs(Ft.sum(0)-ys)))
    ok["F_1e-6"] = out["F_vs_quadrature_worst"] <= 1e-6 and out["F_sum_minus_y_worst"] <= 1e-6
    s = stix()
    y0 = E_MONO/T_KEV
    e0, el = E_MONO, Y_H*T_KEV
    out["stix"] = dict(tau_star_s=s["tau_star_s"], g=s["g"], J=s["J"], t_s=s["t_s"], E_c_keV=s["E_c_keV"],
                       ipp_t_s=s["ipp_t_s"], ipp_E_c_keV=s["ipp_E_c_keV"],
                       time_to_Ec_s=s["time"](e0, s["E_c_keV"]), time_to_45_s=s["time"](e0, el),
                       time_to_0_s=s["time"](e0, 0.))
    ok["stix_ipp_0.5pct"] = (abs(s["t_s"]/s["ipp_t_s"]-1) <= .005 and abs(s["E_c_keV"]/s["ipp_E_c_keV"]-1) <= .005)
    qi = s["q_ion"](e0, el)
    td, qd = s["direct_time"](e0, el), s["direct_ion"](e0, el)
    out["stix"].update(ion_keV=qi, ion_direct_keV=qd, time_direct_s=td,
                       fractions_of_birth=dict(e=(e0-el-qi)/e0, D=qi*s["share_D"]/e0, T=qi*s["share_T"]/e0,
                                               inventory=el/e0),
                       ion_fraction_to_zero=s["q_ion"](e0, 1e-12)/e0)
    ok["stix_closed_forms_1e-6"] = (abs(td/s["time"](e0, el)-1) <= 1e-6 and abs(qd/qi-1) <= 1e-6)
    tq = exact_mean_time(y0)
    heats = T_KEV*F_quad(y0, Y_H)
    out["exact"] = dict(mean_time_tau_star=tq, mean_time_s=tq*s["tau_star_s"],
                        heat_keV=dict(zip(("e", "D", "T"), heats.tolist())),
                        heat_fraction=dict(zip(("e", "D", "T"), (heats/E_MONO).tolist())),
                        heat_total_keV=float(heats.sum()), F_table_heat_keV=(T_KEV*(F(y0)-F(Y_H))).ravel().tolist())
    ok["exact_total_3475"] = abs(heats.sum()-(E_MONO-Y_H*T_KEV)) <= 1e-6
    out["prompt_analytic"] = {f"{e:g}": dict(b=float(prompt_probability(e/T_KEV, CHI, R_T, R_P)),
                                             a=float(prompt_probability(e/T_KEV, CHI, R_T, R_T)))
                              for e in (E_MONO, E_CTRL)}
    out["prompt_analytic_all_masks_3520"] = {mk["name"]: float(prompt_probability(E_MONO/T_KEV, mk["chi"], mk["rt"], mk["rp"]))
                                             for mk in MASKS}
    import t275_closure as tc
    m1, m2, m3 = (tc._moment(T_KEV, k) for k in (1, 2, 3))
    _, _, table_mean = relative_energy_cdf()
    out["thermal_source"] = dict(relative_mean_quadrature_keV=m2/m1, relative_var_quadrature_keV2=m3/m1-(m2/m1)**2,
                                 relative_mean_table_keV=table_mean, step_keV=ER_STEP)
    ok["thermal_cdf_mean_0.01keV"] = abs(table_mean-m2/m1) <= .01
    pa = out["prompt_analytic"]["3520"]
    ok["prompt_analytic_spec"] = abs(pa["a"]-.098423) < 5e-7 and abs(pa["b"]-.105573) < 5e-7
    return out, ok


def gate_masks():
    """Deterministic mask cases on host FP64 and device FP32, all masks in MASKS order."""
    names = [mk["name"] for mk in MASKS]
    if names != ["b", "a", "x5.25_Rp0.3", "x6_Rp0.3", "x5.25_Rp0.83", "x6_Rp0.83"]:
        raise ValueError("gate cases are written for the six-mask list")
    T_, F_ = True, False
    cases = [(CHI+1e-4, 0., (T_, T_, F_, F_, F_, F_)), (CHI-1e-4, 0., (F_,)*6), (8., 1., (T_, F_, F_, F_, F_, F_)),
             (100., 19., (T_, F_, T_, T_, T_, T_)), (100., 21., (F_,)*6), (7., 0., (F_,)*6),
             (CHI*(1+1e-3), 0., (T_, T_, F_, F_, F_, F_)), (5.1, 1., (F_,)*6),
             (11., 0., (T_, T_, T_, F_, T_, F_)), (12.5, 1., (T_, F_, T_, T_, T_, F_))]
    rows, want = [], []
    for y, k, w in cases:
        uz = math.sqrt(y-k)
        for sx, sz, axis in ((1, 1, 0), (1, -1, 0), (-1, 1, 1), (1, -1, 1)):
            U = np.zeros(3)
            U[axis] = sx*math.sqrt(k)
            U[2] = sz*uz
            rows.append(U)
            want.append(w)
    U, want = np.array(rows), np.array(want)
    host, dev = lost_host(U), classify_gpu(U)
    # Throat equality on exactly representable numbers: k = 1, U_z = 2 (R_T = 5), with a low barrier.
    low = [dict(name="eq", chi=1., rt=R_T, rp=R_P, parent=-1)]
    eq = np.array([(1., 0., 2.), (0., -1., -2.), (1., 0., float(np.nextafter(np.float32(2), np.float32(0))))])
    ok = bool(np.array_equal(host, want) and np.array_equal(dev, want)
              and np.array_equal(lost_host(eq, low)[:, 0], [True, True, False])
              and np.array_equal(classify_gpu(eq, low)[:, 0], [True, True, False]))
    # Random fixture: host FP64 vs device FP32 off rounding ties, and nesting of every mask in its parent.
    r = np.random.default_rng(2761)
    V32 = (r.normal(size=(200000, 3))*4).astype(np.float32).astype(float)
    host, dev = lost_host(V32), classify_gpu(V32)
    k = V32[:, 0]**2+V32[:, 1]**2
    zz = V32[:, 2]**2
    scale = 1e-5*(zz+k+1)
    mism, ties, nest = 0, 0, 0
    for m, mk in enumerate(MASKS):
        tie = (np.abs(zz-(mk["rt"]-1)*k) < scale) | (np.abs(zz-(mk["rp"]-1)*k-mk["chi"]) < scale)
        mism += int((host[:, m] != dev[:, m])[~tie].sum())
        ties += int(tie.sum())
        if mk["parent"] >= 0:
            nest += int((host[:, m] & ~host[:, mk["parent"]]).sum()+(dev[:, m] & ~dev[:, mk["parent"]]).sum())
    return dict(cases=len(rows), deterministic_passed=ok, random_mismatches_off_ties=mism, random_ties=ties,
                nesting_violations=nest, lost_fraction_random=host.mean(0).tolist()), ok and mism == 0 and nest == 0


def gate_maxwell(check, rate=512, duration=4, batches=2):
    """Closed Maxwellian: escape and handoff off, 4 tau* at h = 1/512."""
    ys, comps = [], []
    for b in range(batches):
        stream = stream_of("maxwell", b)
        U0 = np.random.default_rng([stream, 4]).normal(scale=math.sqrt(.5), size=(BATCH, 3))
        out = run_paths(U0, np.zeros((BATCH, 1), np.int32), stream, rate, duration, check, masks=ONE,
                        escape=False, handoff=False, heat=False, steps=duration*rate)
        if (out["status"] != 0).any():
            raise ValueError("classified exit in closed Maxwellian")
        comps.append(out["v"])
    V = np.concatenate(comps)
    N = len(V)
    y = np.sum(V*V, axis=1)
    lim1, lim2, limc = 4*math.sqrt(1.5/N), 4*math.sqrt(45/N), 4*math.sqrt(.5/N)
    r = dict(N=N, mean_y=float(y.mean()), mean_y2=float((y*y).mean()), mean_components=V.mean(0).tolist(),
             mean_squares=(V*V).mean(0).tolist(), limits=dict(y=lim1, y2=lim2, comp=limc))
    ok = bool(abs(y.mean()-1.5) <= lim1 and abs((y*y).mean()-3.75) <= lim2 and
              np.all(np.abs(V.mean(0)) <= limc) and np.all(np.abs((V*V).mean(0)-.5) <= limc))
    return r, ok


def gate_kicks(check, rate=256, n=262144):
    """One-step mean and covariance in the old-velocity frame; antithetic pairs against the drift."""
    y0 = E_MONO/T_KEV
    tilt = np.array([.48, -.36, .8])
    states = dict(zero=np.zeros(3), thermal=np.array([0, 0, math.sqrt(1.5)]), birth=np.array([0, 0, math.sqrt(y0)]),
                  tilted=tilt/np.linalg.norm(tilt)*math.sqrt(y0))
    h = 1/rate
    agg, _ = tables()
    rows, ok = {}, True
    for idx, (name, U) in enumerate(states.items()):
        U32 = np.tile(U.astype(np.float32), (n, 1))
        stream = stream_of("kick", idx)
        outs = [run_paths(U32, np.zeros((n, 1), np.int32), stream, rate, 0, check, masks=ONE, escape=False,
                          handoff=False, heat=False, sign=s, steps=1)["v"] for s in (1., -1.)]
        Uf = U32[0].astype(float)
        u = float(np.linalg.norm(Uf))
        pos = np.float32(np.float32(u)*np.float32(RES))
        k = int(pos)
        f = float(pos-np.float32(k))
        A, C, B = (agg[k].astype(float)*(1-f)+agg[k+1].astype(float)*f)
        e1 = Uf/u if u > 0 else np.array([0., 0., 1.])
        e2 = np.cross(e1, [1., 0., 0.]) if abs(e1[0]) < .9 else np.cross(e1, [0., 1., 0.])
        e2 /= np.linalg.norm(e2)
        e3 = np.cross(e1, e2)
        R = np.vstack([e1, e2, e3])
        d = (outs[0]-Uf) @ R.T
        mean = d.mean(0)
        cov = np.cov(d.T)
        want_mean = np.array([-A*u*h, 0., 0.])
        want_var = np.array([C, B, B])*h
        mean_ok = bool(np.all(np.abs(mean-want_mean) <= 5*np.sqrt(want_var/n)))
        var_ok = bool(np.all(np.abs(np.diag(cov)/want_var-1) <= 5*math.sqrt(2/(n-1))))
        corr = cov/np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
        cross = float(np.max(np.abs(corr[np.triu_indices(3, 1)])))
        anti = .5*(outs[0]+outs[1])
        det = (1-A*h)*Uf
        anti_err = float(np.max(np.abs(anti-det)))
        anti_ok = anti_err <= 5e-6*max(1., u)
        good = mean_ok and var_ok and cross < 5/math.sqrt(n) and anti_ok
        ok &= good
        rows[name] = dict(u=u, mean=mean.tolist(), want_mean=want_mean.tolist(),
                          var_ratio=(np.diag(cov)/want_var).tolist(), max_abs_correlation=cross,
                          antithetic_max_error=anti_err, passed=bool(good))
    return rows, bool(ok)


def gate_slowing(check, rates=(512, 1024), batches=1):
    """No-escape slowing from 3520 keV: mean stop time and bath heats against the exact integrals."""
    y0 = E_MONO/T_KEV
    tq = exact_mean_time(y0)
    exact = T_KEV*F_quad(y0, Y_H)
    rows = {}
    for rate in rates:
        t, R, Qend, over = [], [], [], []
        for b in range(batches):
            stream = stream_of("slowing", b)
            U0 = directions(stream, BATCH)*math.sqrt(y0)
            out = run_paths(U0, np.zeros((BATCH, 1), np.int32), stream, rate, HORIZON, check, masks=ONE,
                            escape=False)
            st = out["status"][:, 0]
            if not np.all(st == 2):
                raise ValueError(f"slowing control: {int((st != 2).sum())} paths not thermalised")
            t.append(out["step"][:, 0]/rate)
            R.append(T_KEV*out["snap"][:, 1:4])
            Qend.append((T_KEV*(F(np.full(BATCH, y0))-F(np.full(BATCH, Y_H)))).T)
            over.append(Y_H-out["ystop"][:, 0])
        t, R, over = np.concatenate(t), np.concatenate(R), np.concatenate(over)
        N = len(t)
        se_t = t.std(ddof=1)/math.sqrt(N)
        se_R = R.std(0, ddof=1)/math.sqrt(N)
        rows[str(rate)] = dict(N=N, mean_time=float(t.mean()), se_time=float(se_t),
                               time_rel_error=float(t.mean()/tq-1), time_rel_se=float(se_t/tq),
                               rate_heat_keV=R.mean(0).tolist(), rate_heat_se_keV=se_R.tolist(),
                               rate_heat_minus_exact_points=((R.mean(0)-exact)/E_MONO*100).tolist(),
                               rate_heat_se_points=(se_R/E_MONO*100).tolist(),
                               mean_overshoot_y=float(over.mean()), max_overshoot_y=float(over.max()),
                               time_quantiles=np.quantile(t, [.05, .5, .95]).tolist())
    fine, mid = rows[str(rates[-1])], rows[str(rates[-2])]
    ext_time = fine["mean_time"]+(fine["mean_time"]-mid["mean_time"])/(math.sqrt(2)-1)
    time_tol = lambda r: max(.005, 4*r["time_rel_se"])
    time_ok = (abs(fine["time_rel_error"]) <= time_tol(fine) or abs(ext_time/tq-1) <= time_tol(fine))
    heat_ok = all(abs(d) <= max(.25, 4*se) for d, se in zip(fine["rate_heat_minus_exact_points"],
                                                             fine["rate_heat_se_points"]))
    se_ok = fine["time_rel_se"] < .0025 and max(fine["rate_heat_se_points"]) < .125
    s = stix()
    st_time = s["time"](E_MONO, Y_H*T_KEV)/s["tau_star_s"]
    qi = s["q_ion"](E_MONO, Y_H*T_KEV)
    st_frac = np.array([E_MONO-Y_H*T_KEV-qi, qi*s["share_D"], qi*s["share_T"]])/E_MONO
    alarm = dict(time_vs_stix=fine["mean_time"]/st_time-1,
                 heat_fraction_vs_stix=(np.array(fine["rate_heat_keV"])/E_MONO-st_frac).tolist())
    alarm["within"] = bool(abs(alarm["time_vs_stix"]) <= .1 and max(abs(x) for x in alarm["heat_fraction_vs_stix"]) <= .03)
    return dict(exact_mean_time=tq, exact_heat_keV=exact.tolist(), rates=rows, extrapolated_time=ext_time,
                extrapolated_rel_error=ext_time/tq-1, time_passed=bool(time_ok), heat_passed=bool(heat_ok),
                se_passed=bool(se_ok), stix_alarm=alarm), bool(time_ok and heat_ok and se_ok)


# ---------------------------------------------------------------- running

def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    fns = (series, triples, tables, run_paths, directions, directions_sub, mono, thermal, relative_energy_cdf,
           make_masks, lost_host, prompt_probability,
           summarise, open_unit, f_table, F, edge_weight)
    parts = [inspect.getsource(f) for f in fns]
    parts += [inspect.getsource(alpha_step.func), inspect.getsource(escapes.func), inspect.getsource(take.func), repr(MASKS),
              repr((CHI, R_T, R_P, Y_H, ULIM, RES, FINE, BLOCK, HORIZON, BATCH, GROUPS, STREAM0, FAMILY,
                    E_MONO, E_CTRL, BATHS, FRES, FIELDS_T, RADIUS_M, Q_KEV, KAPPA, ER_STEP, ER_TOP))]
    h = code_hashes()
    parts += [h[k] for k in sorted(h) if not k.endswith("t276_alpha.py")]
    return digest("\n".join(parts).encode())


def unit_keys(pilot=False):
    keys = [f"mono3520/{r}/{b}" for b in range(BATCHES) for r in RATES]
    if pilot:
        return keys[:len(RATES)]
    keys += [f"mono3500/1024/{b}" for b in range(BATCHES)]
    keys += [f"thermal/{r}/{b}" for b in range(BATCHES) for r in (512, 1024)]
    return keys


def unit_file(key):
    return key.replace("/", "_")+".json"


def load(key):
    p = CACHE/"units"/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key or r["compute"] != compute_identity():
        raise ValueError(f"stale unit {key}")
    return r


def solve(key, check):
    source, rate, batch = key.split("/")
    return open_unit(source, int(rate), int(batch), check)


def reporter(title, keys):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def run_units(keys, title):
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    gates = json.loads(GATES.read_bytes())
    if not gates["passed"] or gates["compute"] != compute_identity():
        raise ValueError("gates not passed for this code")
    pause, rep, check = reporter(title, keys)
    if pause.requested():
        rep.close(state="paused", message="PAUSE set")
        return 3
    try:
        for key in keys:
            check()
            r = load(key)
            if r is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve(key, check)
                r = dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes(),
                         compute=compute_identity())
                data = encode(r)
                commit(CACHE/"units"/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(r["seconds"], 3), "updates", round(values["mean_updates"]), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(keys)} units")
    return 0


def run_gates(slowing_batches=1):
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    steps = ["rng", "host", "masks", "maxwell", "kicks", "slowing"]
    pause, rep, check = reporter("t276_gates", steps)
    if pause.requested():
        rep.close(state="paused", message="PAUSE set")
        return 3
    doc, passed, seconds = {}, {}, {}
    try:
        for s in steps:
            check()
            rep.unit_started("Units", s)
            t0 = monotonic()
            if s == "rng":
                tp.verify_rng("cuda:0")
                doc[s], passed[s] = "Philox4x32-10 known answer", True
            elif s == "host":
                doc[s], ok = gate_host()
                passed.update({f"host_{k}": bool(v) for k, v in ok.items()})
            elif s == "masks":
                doc[s], passed[s] = gate_masks()
            elif s == "maxwell":
                doc[s], passed[s] = gate_maxwell(check)
            elif s == "kicks":
                doc[s], passed[s] = gate_kicks(check)
            else:
                doc[s], passed[s] = gate_slowing(check, batches=slowing_batches)
            seconds[s] = monotonic()-t0
            print(s, round(seconds[s], 2), {k: v for k, v in passed.items()}, flush=True)
            rep.unit_done("Units", s)
    except InterruptedError:
        rep.close(state="paused", message="Gates rerun from the start")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    ok = all(passed.values())
    report = dict(passed=ok, checks=passed, results=doc, seconds=seconds, compute=compute_identity(),
                  code=code_hashes(), device=wp.get_device("cuda:0").name, warp=wp.__version__)
    data = encode(report)
    for p in (GATES, BACKUP/GATES.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    rep.close(state="finished" if ok else "failed", message="all gates passed" if ok else "a gate failed")
    return 0 if ok else 4


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("gates", "pilot", "run"))
    parser.add_argument("--slowing-batches", type=int, default=1)
    args = parser.parse_args()
    if args.mode == "gates":
        return run_gates(args.slowing_batches)
    return run_units(unit_keys(pilot=args.mode == "pilot"), f"t276_{args.mode}")


if __name__ == "__main__":
    raise SystemExit(main())
