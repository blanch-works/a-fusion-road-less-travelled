"""T-297. Alpha deposition with colder electrons: T_e = 30, 25, 20, 15 keV in a T_i = 30 keV ion bath.

The T-276 alpha kernel and the T-291 mask driver (scripts/t276_alpha.py, t276_score.py, t291_alpha_masks.py,
imported, not edited) with one change of physics: each bath species has its own temperature. Electrons are at T_e,
D and T at T_i = 30 keV. Everything else is T-276's: n0 = n_e = 5e19 m^-3, all Coulomb logarithms 20 (constants in
the kernel, not functions of temperature, so unchanged), births mono 3520 keV isotropic (the reacting pair is ionic),
thermal handoff at y = E/T_i <= 1.5 (45 keV), escape on the three T-291 masks at chi = 12.

Units and clock (unchanged): U = v / sqrt(2 T_i / m_alpha), y = U^2 = E / T_i, s = t / tau*, tau* at T_i
(t276_alpha.tau_star). T_e enters only the collision table, through theta = T_e / T_i of the electron bath.

Coefficients per bath j (Rosenbluth potentials of a Maxwellian at T_j; q_j^2 = m_j / m_alpha, w_j = n_j Z_j^2 / n0,
theta_j = T_j / T_i, effective qt_j^2 = q_j^2 / theta_j, so qt_j u is the speed over the bath thermal speed):
    c_j = w_j P(3/2, qt^2 u^2) / (qt^2 u^3)            parallel diffusion
    b_j = w_j erf(qt u) / u - c_j / 2                  perpendicular diffusion, per direction
    a_j = (1/theta_j + qt^2) c_j = (1 + q^2) c_j / theta_j    drag (the friction carries 1 + m_alpha / m_j)
At theta = 1 these are t276_alpha.triples bit for bit. Heat rate to bath j, keV per tau*: T_i (2 a_j y - c_j - 2 b_j)
= (2 w_j T_i / u) [(m_alpha / m_j) P(3/2, x) - P'(x)], x = qt^2 u^2 (NRL nu_epsilon); zero on average for a
Maxwellian test population at T_j.

Heat split. T-276's endpoint estimator assumes one bath temperature and is NOT used. The heat to each bath is the
pre-step rate integral T_i sum h (2 a_j y - c_j - 2 b_j) along the path, summed in FP64 (FP32 increments, FP64
accumulators), from a second copy of the tables so that T-276's FP32 accumulators and the trajectory are unchanged
(bit for bit at theta = 1). The kernel also sums the scheme's O(h^2) energy bias A^2 h^2 y per step, so that
    E0 - E_stop - sum_j Q_j + T_i sum A^2 h^2 y = martingale noise (zero mean)
per path; its group sums are the energy-ledger check.

Streams. Gate units reuse T-291's production streams (2,910,000 + batch): the T_e = 30 keV run must equal T-291's
records of the three masks bit for bit. Production and controls use 2,970,000 + 1000 family + index (open 0:
batches 0-3, shared by all four temperatures, so births and kicks are common random numbers across T_e; closed 1;
slowing 2; kick 3), Philox (particle, fine index, stream, 1024), host directions default_rng([stream, 0]). Nothing
in T-271 to T-292 uses 2,970,000 to 2,973,999 (T-276 2,760,000-2,763,999; T-279 2,790,000-2,803,001; T-286
2,860,000-2,874,001; T-287 2,870,000-2,886,999; T-291 2,910,000-2,910,003; T-271/274/277/278 below 300,000 with
seeds 271,000+; T-282/283 host generators only; T-292 and T-295 no Philox). T-293 had no committed script at launch.

Modes (Rule W launcher, GPU slot): gates | run (gate units, production, then score) | score.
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
from scipy.integrate import quad, solve_ivp
from scipy.special import erf, gammainc

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_paths as tp
from t271_paths import philox, uniform
import t276_alpha as ta
from t276_alpha import escapes, interp, take
import t291_alpha_masks as t91

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, *t91.CODE]
CACHE = ROOT/"logs/t297"
BACKUP = MIRROR/"t297"
GATES = CACHE/"gates.json"
OUT = ROOT/"findings/t297_alpha_te.json"
T291 = ROOT/"findings/t291_alpha_masks.json"
T291_UNITS = ROOT/"logs/t291/units"

TI = ta.T_KEV
RES, FINE = ta.RES, ta.FINE
TE_KEV = (30., 25., 20., 15.)
STREAM0 = 2_970_000
FAMILY = dict(open=0, closed=1, slowing=2, kick=3)
NAMES = ("rt5_rp0.83", "rt6.25_rp1.04", "rt8.33_rp1.38")      # 5 T, 4 T, 3 T central field (25 T choke, 4.15 T peak)
_BY = {mk["name"]: mk for mk in t91.MASKS}
MASKS = [dict(_BY[n], parent=p) for n, p in zip(NAMES, (-1, 0, 1))]
FIELD = {n: t91.FIELD[n] for n in NAMES}
CLOSED_RATE, CLOSED_RELAX, CLOSED_WINDOW = 512, 16, 16
SLOW_RATES = (512, 1024)


def theta(te):
    return te/TI


def src_name(te):
    return f"te{te:g}"


# ---------------------------------------------------------------- coefficients (host FP64)

def triples_te(u, te):
    """Per bath (e, D, T) arrays of (a, c, b) at speeds u with electrons at te keV: shape (3, len(u), 3)."""
    u = np.atleast_1d(np.asarray(u, float))
    out = np.zeros((3, u.size, 3))
    safe = np.where(u > 0, u, 1.)
    for j, (name, mass, w) in enumerate(ta.BATHS):
        th = theta(te) if name == "e" else 1.
        q2 = mass/ta.M_ALPHA/th
        q = math.sqrt(q2)
        z = q2*u*u
        small = z <= ta.SMALL_Z
        c = np.where(small, 4*w*q*ta.series(z, 3)/math.sqrt(math.pi), w*gammainc(1.5, z)/(q2*safe**3))
        e = np.where(small, 2*q*ta.series(z, 1)/math.sqrt(math.pi), erf(q*u)/safe)
        b = w*e-c/2
        out[j] = np.column_stack([(1/th+q2)*c, c, b])
    return out


def triples_nrl(u, te):
    """Independent route (NRL test-particle rates, physical form): x_j = m_j v^2 / (2 T_j), psi(x) = P(3/2, x) by
    quadrature of (2/sqrt(pi)) sqrt(t) exp(-t), nu_0 tau* = w_j / u^3,
    A = (1 + m_alpha/m_j) psi nu_0, C = (psi/x) nu_0 u^2, B = [(1 - 1/(2x)) psi + psi'] nu_0 u^2."""
    out = np.zeros((3, 3))
    for j, (name, mass, w) in enumerate(ta.BATHS):
        tj = te if name == "e" else TI
        x = (mass/ta.M_ALPHA)*(TI/tj)*u*u
        cuts = [0.]+[c for c in (1., 5., 20., 60.) if c < x]+[x]
        psi = sum(quad(lambda t: 2/math.sqrt(math.pi)*math.sqrt(t)*math.exp(-t), lo, hi, epsabs=0, epsrel=2e-14,
                       limit=400)[0] for lo, hi in zip(cuts, cuts[1:]))
        dpsi = 2/math.sqrt(math.pi)*math.sqrt(x)*math.exp(-x)
        nu = w/u**3
        out[j] = ((1+ta.M_ALPHA/mass)*psi*nu, psi/x*nu*u*u, ((1-1/(2*x))*psi+dpsi)*nu*u*u)
    return out


def heat_rates(u, te):
    """(3, n) heat to each bath, keV per tau* per alpha: T_i (2 a y - c - 2 b)."""
    tr = triples_te(u, te)
    u = np.atleast_1d(np.asarray(u, float))
    return TI*(2*tr[:, :, 0]*u*u-tr[:, :, 1]-2*tr[:, :, 2])


@lru_cache(maxsize=None)
def tables_te(te):
    u = np.arange(int(ta.ULIM*ta.RES)+1)/ta.RES
    tr = triples_te(u, te)
    agg = tr.sum(0)
    if not (np.all(np.isfinite(tr)) and np.all(agg > 0)):
        raise ValueError("invalid collision table")
    return agg.astype(np.float32), tr.astype(np.float32)


# ---------------------------------------------------------------- exact references (one-dimensional speed process)
# Speed u = |U| obeys du = mu dt + sqrt(C) dW with mu = -A u + B / u (Ito). Downward first passage to u_h from u_0
# (natural boundary above): E int_0^tau g(u) dt = int_{u_h}^{u_0} V(u) du, V = s(u) int_u^inf g m dz,
# s = exp(-int 2 mu / C), m = 2 / (C s). V obeys V' = -(2 mu / C) V - 2 g / C with V(u_top) = 0 (integrated
# downward, the stable direction). Stationary density (escape and handoff off) is m(u).

def _mu_c(u, te):
    tr = triples_te(u, te)
    A, C, B = tr.sum(0)[0]
    return -A*u+B/u, C, tr


def exact_passage(te, y0=ta.E_MONO/TI, yh=ta.Y_H, top=ta.ULIM):
    """Mean first-passage time (tau*) and heat to each bath (keV) from y0 down to yh, no escape."""
    u0, uh = math.sqrt(y0), math.sqrt(yh)

    def rhs(u, s):
        mu, C, tr = _mu_c(u, te)
        g = np.r_[1., TI*(2*tr[:, 0, 0]*u*u-tr[:, 0, 1]-2*tr[:, 0, 2])]
        V = s[:4]
        return np.r_[-(2*mu/C)*V-2*g/C, -V]
    sol = solve_ivp(rhs, (top, uh), np.zeros(8), method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    if not sol.success:
        raise ValueError(sol.message)
    Q = sol.sol(uh)[4:]-sol.sol(u0)[4:]
    return dict(mean_time_tau_star=float(Q[0]), heat_keV=dict(zip(("e", "D", "T"), Q[1:].tolist())),
                heat_total_keV=float(Q[1:].sum()), drop_keV=TI*(y0-yh))


def exact_stationary(te, lo=1e-6, top=ta.ULIM):
    """Stationary density m(u) of the closed process: mean y and the steady heat rate to each bath (keV per tau*
    per alpha). phi = int (2 mu / C - 2 / u), m = 2 u^2 exp(phi) / C."""
    def rhs(u, s):
        mu, C, tr = _mu_c(u, te)
        m = 2*u*u*math.exp(s[0])/C
        g = TI*(2*tr[:, 0, 0]*u*u-tr[:, 0, 1]-2*tr[:, 0, 2])
        return np.r_[2*mu/C-2/u, m, u*u*m, g*m]
    sol = solve_ivp(rhs, (lo, top), np.zeros(6), method="DOP853", rtol=1e-12, atol=1e-15)
    if not sol.success:
        raise ValueError(sol.message)
    Z, Y, *H = sol.y[1:, -1]
    return dict(mean_y=float(Y/Z), mean_energy_keV=float(TI*Y/Z), heat_rate_keV_per_tau=dict(
        zip(("e", "D", "T"), (np.array(H)/Z).tolist())))


def stix_te(te):
    """T-276 Stix constants with the electron terms at te: t_s scales as theta^1.5 and E_c as theta."""
    s = ta.stix()
    th = theta(te)
    t_s, e_c = s["t_s"]*th**1.5, s["E_c_keV"]*th
    ipp_ts = 6.27e8*(ta.M_ALPHA/4)*(te*1e3)**1.5/(ta.N0*1e-6*ta.LNL)
    ipp_ec = 14.8*te*ta.M_ALPHA*(.5/ta.tm.MASS["D"]+.5/ta.tm.MASS["T"])**(2/3)

    def G(X):
        return (math.log((X*X-X+1)/(1+X)**2)/3+2/math.sqrt(3)*(math.atan((2*X-1)/math.sqrt(3))+math.pi/6))
    e0, el = ta.E_MONO, ta.Y_H*TI
    time = t_s/3*math.log((1+(e0/e_c)**1.5)/(1+(el/e_c)**1.5))
    q_ion = e_c*(G(math.sqrt(e0/e_c))-G(math.sqrt(el/e_c)))
    return dict(t_s=t_s, E_c_keV=e_c, ipp_t_s=ipp_ts, ipp_E_c_keV=ipp_ec, time_to_45_s=time,
                time_to_45_tau_star=time/s["tau_star_s"], ion_keV=q_ion,
                fractions_of_birth=dict(e=(e0-el-q_ion)/e0, D=q_ion*s["share_D"]/e0, T=q_ion*s["share_T"]/e0))


# ---------------------------------------------------------------- device kernel (copy of t276_alpha.alpha_step)

@wp.func
def take64(i: int, mm: int, dy: wp.float64, de: wp.float64, dd: wp.float64, dtt: wp.float64, db: wp.float64,
           base64: wp.array2d(dtype=wp.float64), snap64: wp.array2d(dtype=wp.float64)):
    snap64[i, 5*mm] = base64[i, 0]+dy
    snap64[i, 5*mm+1] = base64[i, 1]+de
    snap64[i, 5*mm+2] = base64[i, 2]+dd
    snap64[i, 5*mm+3] = base64[i, 3]+dtt
    snap64[i, 5*mm+4] = base64[i, 4]+db
    return 0


@wp.kernel
def alpha_step_te(vs: wp.array(dtype=wp.vec3), status: wp.array2d(dtype=int), step_at: wp.array2d(dtype=int),
                  ystop: wp.array2d(dtype=float), resid: wp.array2d(dtype=float),
                  base: wp.array2d(dtype=wp.float64), snap: wp.array2d(dtype=wp.float64),
                  umax2: wp.array(dtype=float), fatal: wp.array(dtype=int),
                  table: wp.array(dtype=wp.vec3), te: wp.array(dtype=wp.vec3), td: wp.array(dtype=wp.vec3),
                  tt: wp.array(dtype=wp.vec3), mchi: wp.array(dtype=float), mrt: wp.array(dtype=float),
                  mrp: wp.array(dtype=float), mpar: wp.array(dtype=int), M: int, stream: int, start: int, n: int,
                  m: int, dt: float, rnorm: float, sign: float, escape: int, handoff: int, yh: float, heat: int,
                  ulim2: float, table2: wp.array(dtype=wp.vec3), te2: wp.array(dtype=wp.vec3),
                  td2: wp.array(dtype=wp.vec3), tt2: wp.array(dtype=wp.vec3),
                  base64: wp.array2d(dtype=wp.float64), snap64: wp.array2d(dtype=wp.float64)):
    """t276_alpha.alpha_step unchanged, plus FP64 sums of y, the three heat rates and A^2 h^2 y, read from second
    copies of the tables (table2, te2, td2, tt2) so that no T-276 expression is shared or altered."""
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
        if heat != 0:
            ze = interp(te, k, f)
            zd = interp(td, k, f)
            zt = interp(tt, k, f)
            acc_e = acc_e+(2.0*ze[0]*a-ze[1]-2.0*ze[2])*dt
            acc_d = acc_d+(2.0*zd[0]*a-zd[1]-2.0*zd[2])*dt
            acc_t = acc_t+(2.0*zt[0]*a-zt[1]-2.0*zt[2])*dt
            we = interp(te2, k, f)
            wd = interp(td2, k, f)
            wt = interp(tt2, k, f)
            de = de+wp.float64((2.0*we[0]*a-we[1]-2.0*we[2])*dt)
            dd = dd+wp.float64((2.0*wd[0]*a-wd[1]-2.0*wd[2])*dt)
            dtt = dtt+wp.float64((2.0*wt[0]*a-wt[1]-2.0*wt[2])*dt)
        acc_y = acc_y+a*dt
        z2 = interp(table2, k, f)
        dy = dy+wp.float64(a)*wp.float64(dt)
        db = db+wp.float64(z2[0]*z2[0]*a*dt*dt)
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
                                fatal[i] = 3
                        take(i, mm, 1, st, yn, v[2]*v[2]-(mrp[mm]-1.0)*kk-mchi[mm], acc_y, acc_e, acc_d,
                                acc_t, status, step_at, ystop, resid, base, snap)
                        take64(i, mm, dy, de, dd, dtt, db, base64, snap64)
                        nlive = nlive-1
        if handoff != 0:
            if yn <= yh:
                for mm in range(M):
                    if status[i, mm] == 0:
                        take(i, mm, 2, st, yn, 0.0, acc_y, acc_e, acc_d, acc_t, status, step_at, ystop, resid,
                                base, snap)
                        take64(i, mm, dy, de, dd, dtt, db, base64, snap64)
                nlive = 0
        if nlive == 0:
            break
    vs[i] = v
    umax2[i] = um
    base[i, 0] = base[i, 0]+wp.float64(acc_y)
    base[i, 1] = base[i, 1]+wp.float64(acc_e)
    base[i, 2] = base[i, 2]+wp.float64(acc_d)
    base[i, 3] = base[i, 3]+wp.float64(acc_t)
    base64[i, 0] = base64[i, 0]+dy
    base64[i, 1] = base64[i, 1]+de
    base64[i, 2] = base64[i, 2]+dd
    base64[i, 3] = base64[i, 3]+dtt
    base64[i, 4] = base64[i, 4]+db


@wp.kernel
def lookup_te(us: wp.array(dtype=float), table: wp.array(dtype=wp.vec3), out: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    pos = us[i]*float(wp.static(RES))
    k = int(pos)
    out[i] = interp(table, k, pos-float(k))


def lookup_gpu(u, te, device="cuda:0"):
    agg, _ = tables_te(te)
    us = wp.array(np.asarray(u, np.float32), dtype=float, device=device)
    out = wp.zeros(len(u), dtype=wp.vec3, device=device)
    wp.launch(lookup_te, dim=len(u), inputs=[us, wp.array(agg, dtype=wp.vec3, device=device), out], device=device)
    return out.numpy().astype(float)


def run_paths(U0, status0, stream, rate, horizon, check, te, *, masks=None, escape=True, handoff=True, heat=True,
              sign=1., steps=None, offset=0, device="cuda:0"):
    """t276_alpha.run_paths with the te table and the FP64 sums; offset shifts the step counter (fresh random
    numbers for a continued segment). Host arrays back; snap64 has five columns per mask, base64 five."""
    masks = MASKS if masks is None else masks
    if ta.FINE % rate:
        raise ValueError("rate must divide the fine grid")
    for j, mk in enumerate(masks):
        if not -1 <= mk["parent"] < j:
            raise ValueError("mask parents must precede their subsets")
    n, M = len(U0), len(masks)
    status0 = np.asarray(status0, np.int32)
    if status0.shape != (n, M):
        raise ValueError("status shape")
    agg, per = tables_te(te)
    tab, tab2 = (wp.array(agg, dtype=wp.vec3, device=device) for _ in range(2))
    te_, td, tt = (wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3))
    te2, td2, tt2 = (wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3))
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
    base64 = wp.zeros((n, 5), dtype=wp.float64, device=device)
    snap64 = wp.zeros((n, 5*M), dtype=wp.float64, device=device)
    u2 = np.sum(np.asarray(U0, np.float32).astype(float)**2, axis=1)
    umax2 = wp.array(u2.astype(np.float32), dtype=float, device=device)
    fatal = wp.zeros(n, dtype=int, device=device)
    if not (np.all(np.isfinite(u2)) and u2.max() < ta.ULIM**2):
        raise ValueError(f"birth speed out of table: max u {math.sqrt(u2.max())}")
    m = ta.FINE//rate
    total = steps if steps is not None else horizon*rate
    done = 0
    for start in range(0, total, ta.BLOCK):
        if (start//ta.BLOCK) % 8 == 0:
            wp.synchronize_device(device)
            check()
            if start and steps is None:
                if fatal.numpy().any():
                    break
                if (escape or handoff) and not (status.numpy() == 0).any():
                    break
        wp.launch(alpha_step_te, dim=n, inputs=[vs, status, step_at, ystop, resid, base, snap, umax2, fatal,
                                                tab, te_, td, tt, mchi, mrt, mrp, mpar, M, stream, offset+start,
                                                min(ta.BLOCK, total-start), m, 1./rate, 1./math.sqrt(m), float(sign),
                                                int(escape), int(handoff), float(ta.Y_H), int(heat),
                                                float(ta.ULIM**2), tab2, te2, td2, tt2, base64, snap64],
                  device=device)
        done = start+min(ta.BLOCK, total-start)
    wp.synchronize_device(device)
    out = dict(v=vs.numpy().astype(float), status=status.numpy(), step=step_at.numpy(), ystop=ystop.numpy(),
               resid=resid.numpy(), base=base.numpy(), snap=snap.numpy(), base64=base64.numpy(),
               snap64=snap64.numpy(), umax=np.sqrt(umax2.numpy()), fatal=fatal.numpy(), steps_run=done)
    if out["fatal"].any():
        bad = out["fatal"]
        raise ValueError(f"fatal paths: overflow {int((bad == 1).sum())}, nesting {int((bad == 3).sum())}, "
                         f"max u {float(out['umax'].max())}")
    return out


# ---------------------------------------------------------------- units

def stream_of(family, index):
    if not 0 <= index < 1000:
        raise ValueError("index")
    return STREAM0+1000*FAMILY[family]+index


def ledger_cols(U0, out, prompt, masks):
    """Per mask: FP64 heats (keV), IE64 (keV tau*), bias (keV), the stop energy actually reached and the ledger
    L = E0 - E_stop - sum Q + bias (keV, zero mean per path) with L^2 for its group variance."""
    U32 = np.asarray(U0, np.float32).astype(float)
    y0 = np.sum(U32*U32, axis=1)
    cols = {}
    for m, mk in enumerate(masks):
        st, ys, pr = out["status"][:, m], out["ystop"][:, m].astype(float), prompt[:, m]
        live = (st != 0) & ~pr
        s64 = np.where(live[:, None], out["snap64"][:, 5*m:5*m+5], 0.)
        q = TI*s64[:, 1:4]
        bias = TI*s64[:, 4]
        L = np.where(live, TI*(y0-ys)-q.sum(1)+bias, 0.)
        cols[mk["name"]] = dict(Q64e=q[:, 0], Q64D=q[:, 1], Q64T=q[:, 2], IE64=TI*s64[:, 0], bias=bias,
                                Estop_H=np.where(st == 2, TI*ys, 0.), L=L, L2=L*L,
                                Q32e=np.where(live, TI*out["snap"][:, 4*m+1], 0.))
    return cols


def unit(kind, te, rate, batch, check):
    """One unit: the T-291 unit (t276_alpha.summarise + t291 edge sums at 5, 4, 3 T) on this kernel at te, plus
    the FP64 heat and ledger sums."""
    s = t91.stream("prod", batch) if kind == "gate" else stream_of("open", batch)
    U0, y0, extra = ta.SOURCES["mono3520"](s, ta.BATCH)
    e0 = extra.pop("E0", TI*y0)
    prompt = ta.lost_host(U0, MASKS)
    out = run_paths(U0, prompt.astype(np.int32), s, rate, ta.HORIZON, check, te, masks=MASKS)
    v = ta.summarise(U0, y0, e0, prompt, out, rate, MASKS, extra)
    for name, cols in t91.edge_sums(U0, e0, prompt, out, MASKS).items():
        if cols["W5"] != v["masks"][name]["sums"]["W5"]:
            raise ValueError("edge sums differ from t276_alpha.summarise at 5 T")
        for k, a in cols.items():
            v["masks"][name]["sums"].setdefault(k, a)
    grp = np.arange(len(e0))//(len(e0)//ta.GROUPS)
    for name, cols in ledger_cols(U0, out, prompt, MASKS).items():
        for k, a in cols.items():
            v["masks"][name]["sums"][k] = np.bincount(grp, weights=a, minlength=ta.GROUPS).tolist()
    v.update(source=src_name(te) if kind == "prod" else "gate", te_keV=te, rate=rate, batch=batch, stream=s,
             mask_list=MASKS, kind=kind)
    return v


def keys():
    gate = [f"gate/30/{r}/{b}" for b in range(ta.BATCHES) for r in ta.RATES]
    prod = [f"prod/{te:g}/{r}/{b}" for te in TE_KEV for b in range(ta.BATCHES) for r in ta.RATES]
    return gate+prod


def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    fns = (triples_te, tables_te, run_paths, stream_of, ledger_cols, unit)
    parts = [inspect.getsource(f) for f in fns]
    parts += [inspect.getsource(alpha_step_te.func), inspect.getsource(take64.func), repr(MASKS),
              repr((TI, TE_KEV, STREAM0, FAMILY, ta.RATES, ta.BATCH, ta.BATCHES, ta.GROUPS, ta.HORIZON))]
    parts += [ta.compute_identity(), t91.compute_identity()]
    h = code_hashes()
    parts += [h[k] for k in sorted(h) if not k.endswith("t297_alpha_te.py")]
    return digest("\n".join(parts).encode())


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


REG_FIELDS = t91.REG_FIELDS


def regression(key, values):
    """Gate units: every T-291 field of the three masks equals T-291's production record bit for bit."""
    kind, te, rate, batch = key.split("/")
    if kind != "gate":
        return None
    old = json.loads((T291_UNITS/f"prod_{rate}_{batch}.json").read_bytes())["values"]
    if old["stream"] != values["stream"]:
        raise ValueError(f"regression: stream {values['stream']} != T-291 {old['stream']}")
    n = 0
    for name in NAMES:
        a, b = values["masks"][name], old["masks"][name]
        for f, arr in b["sums"].items():
            if a["sums"][f] != arr:
                raise ValueError(f"regression: {key} {name} sum {f} differs from T-291")
            n += 1
        for f in REG_FIELDS:
            if a[f] != b[f]:
                raise ValueError(f"regression: {key} {name} {f} differs from T-291")
    return n


# ---------------------------------------------------------------- gates

def gate_host():
    out, ok = {}, {}
    pts = [1e-3, .01, .3, 1., math.sqrt(1.5), math.sqrt(12.), 5., math.sqrt(ta.E_MONO/TI), 15., 19.99]
    for te in TE_KEV:
        th = theta(te)
        for _, mass, _ in ta.BATHS:
            zc = math.sqrt(ta.SMALL_Z*ta.M_ALPHA/mass*th)
            if zc < ta.ULIM:
                pts += [zc*(1-1e-9), zc*(1+1e-9)]
    agg1, per1 = ta.tables()
    a30, p30 = tables_te(30.)
    ok["theta1_table_bitwise_t276"] = bool(np.array_equal(agg1, a30) and np.array_equal(per1, p30))
    worst, eq, gpu = {}, {}, {}
    for te in TE_KEV:
        w = 0.
        for u in pts:
            mine = triples_te(u, te)[:, 0, :]
            ref = triples_nrl(u, te)
            w = max(w, float(np.max(np.abs(mine/ref-1))))
        worst[f"{te:g}"] = w
        agg, per = tables_te(te)
        ok[f"table_positive_finite_{te:g}"] = bool(np.all(np.isfinite(per)) and np.all(agg > 0))
        # each bath alone: a Maxwellian test population at that bath's temperature exchanges no net heat
        rows = {}
        for j, (name, _, _) in enumerate(ta.BATHS):
            th = theta(te) if name == "e" else 1.

            def integrand(u, j=j, th=th):
                return heat_rates(u, te)[j, 0]*u*u*math.exp(-u*u/th)
            num = sum(quad(integrand, a, b, epsabs=0, epsrel=1e-12, limit=400)[0]
                      for a, b in ((0, .5*math.sqrt(th)), (.5*math.sqrt(th), 3*math.sqrt(th)), (3*math.sqrt(th), 12)))
            scale = quad(lambda u, j=j, th=th: abs(heat_rates(u, te)[j, 0])*u*u*math.exp(-u*u/th), 0, 12,
                         epsabs=0, epsrel=1e-10, limit=400)[0]
            rows[name] = num/scale
        eq[f"{te:g}"] = rows
        us = np.array([p for p in pts if p < ta.ULIM-1e-3]+list(np.linspace(.0013, 19.9, 97)))
        dev = lookup_gpu(us, te)
        ref = triples_te(us.astype(np.float32).astype(float), te).sum(0)
        gpu[f"{te:g}"] = float(np.max(np.abs(dev/ref-1)))
    out["triples_vs_nrl_worst_rel"] = worst
    ok["triples_vs_nrl_1e-11"] = max(worst.values()) <= 1e-11
    out["own_temperature_net_exchange_rel"] = eq
    ok["own_temperature_exchange_1e-9"] = max(abs(v) for r in eq.values() for v in r.values()) <= 1e-9
    out["gpu_interp_worst_rel"] = gpu
    ok["gpu_interp_5e-6"] = max(gpu.values()) <= 5e-6
    # exact references: theta = 1 against T-276's own exact forms, then every temperature
    ex1 = exact_passage(30.)
    t276_time = ta.exact_mean_time(ta.E_MONO/TI)
    t276_heat = TI*ta.F_quad(ta.E_MONO/TI, ta.Y_H)
    out["theta1_vs_t276"] = dict(time=ex1["mean_time_tau_star"], t276_time=t276_time,
                                 heat=list(ex1["heat_keV"].values()), t276_heat=t276_heat.tolist())
    ok["theta1_passage_vs_t276"] = bool(abs(ex1["mean_time_tau_star"]/t276_time-1) <= 1e-8
                                        and np.max(np.abs(np.array(list(ex1["heat_keV"].values()))-t276_heat))
                                        <= 1e-6)
    exact, stat, stix = {}, {}, {}
    for te in TE_KEV:
        exact[f"{te:g}"] = exact_passage(te)
        stat[f"{te:g}"] = exact_stationary(te)
        stix[f"{te:g}"] = stix_te(te)
    out.update(exact_passage=exact, exact_stationary=stat, stix=stix)
    ok["passage_heat_sum_1e-6"] = all(abs(r["heat_total_keV"]-r["drop_keV"]) <= 1e-6 for r in exact.values())
    s30 = stat["30"]
    ok["stationary_theta1_1e-9"] = bool(abs(s30["mean_y"]-1.5) <= 1e-9
                                        and max(abs(v) for v in s30["heat_rate_keV_per_tau"].values()) <= 1e-9)
    ok["stationary_between"] = all(1.5*te-1e-9 <= stat[f"{te:g}"]["mean_energy_keV"] <= 1.5*TI+1e-9
                                   for te in TE_KEV)
    ok["stix_ipp_0.5pct"] = all(abs(s["t_s"]/s["ipp_t_s"]-1) <= .005 and abs(s["E_c_keV"]/s["ipp_E_c_keV"]-1) <= .005
                                for s in stix.values())
    out["prompt_analytic_3520"] = {mk["name"]: float(ta.prompt_probability(ta.E_MONO/TI, mk["chi"], mk["rt"],
                                                                            mk["rp"])) for mk in MASKS}
    return out, ok


ONE = ta.ONE


def gate_kicks(check, te, rate=256, n=262144):
    """T-276's one-step moment gate on the te table (states zero, thermal, birth, tilted)."""
    y0 = ta.E_MONO/TI
    tilt = np.array([.48, -.36, .8])
    states = dict(zero=np.zeros(3), thermal=np.array([0, 0, math.sqrt(1.5)]), birth=np.array([0, 0, math.sqrt(y0)]),
                  tilted=tilt/np.linalg.norm(tilt)*math.sqrt(y0))
    h = 1/rate
    agg, _ = tables_te(te)
    rows, ok = {}, True
    for idx, (name, U) in enumerate(states.items()):
        U32 = np.tile(U.astype(np.float32), (n, 1))
        s = stream_of("kick", 10*TE_KEV.index(te)+idx)
        outs = [run_paths(U32, np.zeros((n, 1), np.int32), s, rate, 0, check, te, masks=ONE, escape=False,
                          handoff=False, heat=False, sign=sg, steps=1)["v"] for sg in (1., -1.)]
        Uf = U32[0].astype(float)
        u = float(np.linalg.norm(Uf))
        pos = np.float32(np.float32(u)*np.float32(ta.RES))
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
        anti_err = float(np.max(np.abs(anti-(1-A*h)*Uf)))
        good = mean_ok and var_ok and cross < 5/math.sqrt(n) and anti_err <= 5e-6*max(1., u)
        ok &= good
        rows[name] = dict(u=u, mean=mean.tolist(), want_mean=want_mean.tolist(),
                          var_ratio=(np.diag(cov)/want_var).tolist(), max_abs_correlation=cross,
                          antithetic_max_error=anti_err, passed=bool(good))
    return rows, bool(ok)


def gate_closed(check, te, batches=2):
    """Escape and handoff off. Start Maxwellian at T_i, relax CLOSED_RELAX tau*, then measure CLOSED_WINDOW tau*
    with fresh FP64 sums: time-mean y and the heat rate to each bath, against the stationary density."""
    ex = exact_stationary(te)
    rate = CLOSED_RATE
    Y, H, N = [], [], 0
    for b in range(batches):
        s = stream_of("closed", 10*TE_KEV.index(te)+b)
        U0 = np.random.default_rng([s, 4]).normal(scale=math.sqrt(.5), size=(ta.BATCH, 3))
        z = np.zeros((ta.BATCH, 1), np.int32)
        o1 = run_paths(U0, z, s, rate, 0, check, te, masks=ONE, escape=False, handoff=False,
                       steps=CLOSED_RELAX*rate)
        o2 = run_paths(o1["v"], z, s, rate, 0, check, te, masks=ONE, escape=False, handoff=False,
                       steps=CLOSED_WINDOW*rate, offset=CLOSED_RELAX*rate)
        if (o1["status"] != 0).any() or (o2["status"] != 0).any():
            raise ValueError("classified exit in closed control")
        Y.append(o2["base64"][:, 0]/CLOSED_WINDOW)
        H.append(TI*o2["base64"][:, 1:4]/CLOSED_WINDOW)
    Y, H = np.concatenate(Y), np.concatenate(H)
    N = len(Y)
    G = 16
    gi = np.arange(N)//(N//G)
    gy = np.bincount(gi, Y)/np.bincount(gi)
    gh = np.stack([np.bincount(gi, H[:, j])/np.bincount(gi) for j in range(3)], 1)
    se_y = float(gy.std(ddof=1)/math.sqrt(G))
    se_h = (gh.std(0, ddof=1)/math.sqrt(G))
    want_h = np.array(list(ex["heat_rate_keV_per_tau"].values()))
    my = float(Y.mean())
    mh = H.mean(0)
    ok_y = abs(my-ex["mean_y"]) <= 4*se_y
    ok_h = bool(np.all(np.abs(mh-want_h) <= 4*se_h+1e-6))
    sign_ok = True if te == TI else bool(mh[0] > 0 and mh[1]+mh[2] < 0)
    between = 1.5*te/TI-4*se_y <= my <= 1.5+4*se_y
    r = dict(N=N, rate=rate, relax_tau=CLOSED_RELAX, window_tau=CLOSED_WINDOW, mean_y=my, se_y=se_y,
             exact_mean_y=ex["mean_y"], mean_energy_keV=TI*my, exact_mean_energy_keV=ex["mean_energy_keV"],
             heat_rate_keV_per_tau=dict(zip(("e", "D", "T"), mh.tolist())),
             heat_rate_se=dict(zip(("e", "D", "T"), se_h.tolist())),
             exact_heat_rate_keV_per_tau=ex["heat_rate_keV_per_tau"],
             heat_rate_keV_per_s=dict(zip(("e", "D", "T"), (mh/ta.tau_star()).tolist())),
             ions_to_alpha_to_electrons=dict(ions_keV_per_tau=float(-(mh[1]+mh[2])), electrons_keV_per_tau=float(mh[0])),
             passed_mean=bool(ok_y), passed_heat=ok_h, passed_sign=sign_ok, passed_between=bool(between))
    return r, bool(ok_y and ok_h and sign_ok and between)


def gate_slowing(check, te, batches=1):
    """No escape from 3520 keV to the 45 keV handoff: mean time and FP64 rate heats against the exact passage
    integrals (T-276's criteria), the Stix alarm and the per-group energy ledger."""
    ex = exact_passage(te)
    tq = ex["mean_time_tau_star"]
    exact = np.array(list(ex["heat_keV"].values()))
    y0 = ta.E_MONO/TI
    rows = {}
    for rate in SLOW_RATES:
        t, Q, L = [], [], []
        for b in range(batches):
            s = stream_of("slowing", 10*TE_KEV.index(te)+b)
            U0 = ta.directions(s, ta.BATCH)*math.sqrt(y0)
            out = run_paths(U0, np.zeros((ta.BATCH, 1), np.int32), s, rate, ta.HORIZON, check, te, masks=ONE,
                            escape=False)
            if not np.all(out["status"][:, 0] == 2):
                raise ValueError(f"slowing control: {int((out['status'][:, 0] != 2).sum())} paths not thermalised")
            t.append(out["step"][:, 0]/rate)
            Q.append(TI*out["snap64"][:, 1:4])
            col = ledger_cols(U0, out, np.zeros((ta.BATCH, 1), bool), ONE)[ONE[0]["name"]]
            L.append(col["L"])
        t, Q, L = np.concatenate(t), np.concatenate(Q), np.concatenate(L)
        N = len(t)
        se_t = t.std(ddof=1)/math.sqrt(N)
        se_Q = Q.std(0, ddof=1)/math.sqrt(N)
        G = 8
        gi = np.arange(N)//(N//G)
        gL = np.bincount(gi, L)
        gL2 = np.bincount(gi, L*L)
        gn = np.bincount(gi)
        z = gL/np.sqrt(np.maximum(gL2-gL**2/gn, 1e-300))
        rows[str(rate)] = dict(N=N, mean_time=float(t.mean()), se_time=float(se_t), time_rel_error=float(t.mean()/tq-1),
                               time_rel_se=float(se_t/tq), heat_keV=Q.mean(0).tolist(), heat_se_keV=se_Q.tolist(),
                               heat_minus_exact_points=((Q.mean(0)-exact)/ta.E_MONO*100).tolist(),
                               heat_se_points=(se_Q/ta.E_MONO*100).tolist(),
                               ledger_keV_per_birth=float(L.mean()), ledger_se=float(L.std(ddof=1)/math.sqrt(N)),
                               ledger_group_z=z.tolist())
    fine, mid = rows[str(SLOW_RATES[-1])], rows[str(SLOW_RATES[-2])]
    ext_time = fine["mean_time"]+(fine["mean_time"]-mid["mean_time"])/(math.sqrt(2)-1)
    tol = max(.005, 4*fine["time_rel_se"])
    time_ok = abs(fine["time_rel_error"]) <= tol or abs(ext_time/tq-1) <= tol
    heat_ok = all(abs(d) <= max(.25, 4*se) for d, se in zip(fine["heat_minus_exact_points"], fine["heat_se_points"]))
    se_ok = fine["time_rel_se"] < .0025 and max(fine["heat_se_points"]) < .125
    ledger_ok = all(abs(r["ledger_keV_per_birth"]) <= 4*r["ledger_se"] and max(abs(x) for x in r["ledger_group_z"]) <= 4
                    for r in rows.values())
    st = stix_te(te)
    alarm = dict(time_vs_stix=fine["mean_time"]/st["time_to_45_tau_star"]-1,
                 heat_fraction_vs_stix=(np.array(fine["heat_keV"])/ta.E_MONO
                                        - np.array(list(st["fractions_of_birth"].values()))).tolist())
    alarm["within"] = bool(abs(alarm["time_vs_stix"]) <= .1 and max(abs(x) for x in alarm["heat_fraction_vs_stix"]) <= .03)
    return dict(exact=ex, rates=rows, extrapolated_time=ext_time, extrapolated_rel_error=ext_time/tq-1,
                mean_time_s=fine["mean_time"]*ta.tau_star(), stix_time_s=st["time_to_45_s"], stix_alarm=alarm,
                time_passed=bool(time_ok), heat_passed=bool(heat_ok), se_passed=bool(se_ok),
                ledger_passed=bool(ledger_ok)), bool(time_ok and heat_ok and se_ok and ledger_ok)


# ---------------------------------------------------------------- running

def reporter(title, keys_):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys_, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def sealed():
    """T-276 and T-291 code as they were scored."""
    t91.sealed()
    src = json.loads(T291.read_bytes())["sources"]
    now = code_hashes()
    for k in ("scripts/t291_alpha_masks.py", "scripts/t276_alpha.py", "scripts/t276_score.py"):
        if src[k] != now[k]:
            raise ValueError(f"sealed code changed: {k}")


def run_gates():
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    sealed()
    steps = ["rng", "host"]+[f"kicks/{te:g}" for te in TE_KEV[1:]]+[f"closed/{te:g}" for te in TE_KEV] \
        + [f"slowing/{te:g}" for te in TE_KEV]
    pause, rep, check = reporter("t297_gates", steps)
    if pause.requested():
        rep.close(state="paused", message="PAUSE set")
        return 3
    doc, passed, seconds = {}, {}, {}
    try:
        for s in steps:
            check()
            rep.unit_started("Units", s)
            t0 = monotonic()
            kind, _, te = s.partition("/")
            if kind == "rng":
                tp.verify_rng("cuda:0")
                doc[s], passed[s] = "Philox4x32-10 known answer", True
            elif kind == "host":
                doc[s], ok = gate_host()
                passed.update({f"host_{k}": bool(v) for k, v in ok.items()})
            elif kind == "kicks":
                doc[s], passed[s] = gate_kicks(check, float(te))
            elif kind == "closed":
                doc[s], passed[s] = gate_closed(check, float(te))
            else:
                doc[s], passed[s] = gate_slowing(check, float(te))
            seconds[s] = monotonic()-t0
            print(s, round(seconds[s], 2), {k: v for k, v in passed.items() if not v} or "ok", flush=True)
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
    data = encode(json.loads(json.dumps(report, default=lambda o: o.item() if hasattr(o, "item") else str(o))))
    for p in (GATES, BACKUP/GATES.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    rep.close(state="finished" if ok else "failed", message="all gates passed" if ok else "a gate failed")
    print("gates", "passed" if ok else "FAILED", round(sum(seconds.values()), 1), "s", flush=True)
    return 0 if ok else 4


def run():
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    sealed()
    gates = json.loads(GATES.read_bytes())
    if not gates["passed"] or gates["compute"] != compute_identity():
        raise ValueError("gates not passed for this code")
    todo = keys()
    pause, rep, check = reporter("t297_alpha_te", todo)
    if pause.requested():
        rep.close(state="paused", message="PAUSE set")
        return 3
    try:
        for key in todo:
            check()
            r = load(key)
            if r is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                kind, te, rate, batch = key.split("/")
                values = unit(kind, float(te), int(rate), int(batch), check)
                r = dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes(),
                         compute=compute_identity())
                data = encode(json.loads(json.dumps(r, default=lambda o: o.item())))
                commit(CACHE/"units"/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(r["seconds"], 3), "updates", round(values["mean_updates"]), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            regression(key, json.loads(json.dumps(r["values"], default=lambda o: o.item())))
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    import t297_score
    return t297_score.score()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("gates", "run", "score"))
    mode = parser.parse_args().mode
    if mode == "gates":
        return run_gates()
    if mode == "run":
        return run()
    import t297_score
    return t297_score.score()


if __name__ == "__main__":
    raise SystemExit(main())
