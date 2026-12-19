"""T-348. Rippled liquid-liner pulse: 0-D compress-burn-rebound cycle (council 18 seat B entry 1).

Per unit length, then times L. Incompressible liquid annulus R_o^2 - R^2 = S, E_k = pi rho (R Rdot)^2 ln(R_o/R),
dE_k/dt = 2 pi R Rdot p_w. Axial flux conserved (or lost as 2 delta/R), uniform D-T with ash, T_i = T_e.
Plasma pieces are imported from T-345 (burn, clocks, conduction, bremsstrahlung, pitch length, end clock).
CPU only. Rows are integrated vectorised in blocks (material x thickness); every row is written to
logs/t348/rows.jsonl after its block and PAUSE is honoured between blocks (exit 3).
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""   # zero GPU: the T-345 imports load warp
import json
import math
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
import t345_dense_line as d  # noqa: E402

ROOT = SCRIPTS.parent
OUT = ROOT/"findings/t348_liner_cycle.json"
CACHE = ROOT/"logs/t348"
fuel, E, MU0, KEV, EF = d.fuel, d.E, d.MU0, d.fuel.KEV, d.EF
ALPHA = .2                      # alpha share of E_f, as T-345
C_END = 8.                      # energy per escaping ion-electron pair, in T (seat B)
B_PEAK = 55.                    # vacuum-compressed field at the design R_min (seat B example)
C_STEP = .02                    # step = C_STEP / (sum of local rates)
GJ = 1e9

# Liquid metals near operating temperature: density kg/m3, resistivity Ohm m, c_p J/kg/K,
# latent heat of vaporisation J/kg, bulk modulus Pa (rho c_s^2). Sources in the finding.
MATERIALS = {
    "Li":    dict(rho=512., eta=2.4e-7, cp=4.2e3, lvap=21.2e6, K=10.6e9),
    "PbLi":  dict(rho=9800., eta=1.2e-6, cp=190., lvap=1.0e6, K=28e9),
    "Na":    dict(rho=900., eta=1.3e-7, cp=1.34e3, lvap=4.24e6, K=5.6e9),
}
N_PEAK, R_MIN, CR, T0S = (1e23, 2e23, 3e23, 5e23), (.03, .05, .10), (8., 10., 12.), (.3, .5, 1.)
N_HALF, THICK = (16, 24, 32), (.3, 1.)
VARIANTS = {   # chi factor, L_T divisor, f_dep, flux-loss multiple, end-clock factor, cond, end, brems on
    "ref":        (3., 1., 1., 0., 1., 1, 1, 1),
    "chi1":       (1., 1., 1., 0., 1., 1, 1, 1),
    "chi10":      (10., 1., 1., 0., 1., 1, 1, 1),
    "LT10":       (3., 10., 1., 0., 1., 1, 1, 1),
    "fdep07":     (3., 1., .7, 0., 1., 1, 1, 1),
    "flux1":      (3., 1., 1., 1., 1., 1, 1, 1),
    "flux2":      (3., 1., 1., 2., 1., 1, 1, 1),
    "end025":     (3., 1., 1., 0., .25, 1, 1, 1),
    "flux1_fdep07": (3., 1., .7, 1., 1., 1, 1, 1),
    "no_end":     (3., 1., 1., 0., 1., 1, 0, 1),
    "no_cond":    (3., 1., 1., 0., 1., 0, 1, 1),
    "no_losses":  (3., 1., 1., 0., 1., 0, 0, 0),
}

# ------------------------------------------------------------------ imported plasma pieces, vectorised

_LT = np.linspace(math.log(.2), math.log(100.), 4001)
_SV = CubicSpline(_LT, np.log([fuel.bosch_hale_sv("DT", math.exp(x))*1e-6 for x in _LT]))
LI0, LE0 = d.log_i(1e23, 10.), d.log_e(1e23, 10.)
CBR = d.brems(1.)/math.sqrt(10.)          # nonrel brems W m^3 per keV^0.5, Zeff 1


GAMOW = 3*(34.3827**2/4)**(1/3)   # 3 (B_G^2/4)^(1/3), DT Bosch-Hale, keV^(1/3)


def sv(tk):
    """Bosch-Hale <sigma v> (m^3/s); below its 0.2 keV floor continued with the Gamow form T^(-2/3) exp(-GAMOW T^(-1/3))."""
    tk = np.asarray(tk, float)
    base = np.exp(_SV(np.log(np.clip(tk, .2, 100.))))
    lo = np.maximum(tk, 1e-6)
    tail = (lo/.2)**(-2/3)*np.exp(-GAMOW*(lo**(-1/3)-.2**(-1/3)))
    return np.where(tk < .2, base*tail, base)


def logs(n, tk):
    """T-135 ion and NRL electron logs, both exactly log-linear in n and T, anchored on the scalar T-345 calls."""
    li = LI0-.5*np.log(n/1e23)+1.5*np.log(tk/10.)
    le = LE0-.5*np.log(n/1e23)+np.log(tk/10.)
    return np.maximum(li, 2.), np.maximum(le, 2.)


def plasma(n, na, tj, b, r, p, fixed_logs=None):
    """The plasma block, per unit length at radius r. Returns rates of N, Na and the powers."""
    tk = np.maximum(tj/KEV, 1e-3)
    v = np.pi*r*r
    ne = n+2*na*p["ash"]
    rate = (n/2)**2*sv(tk)*v*p["burn"]
    pfus = rate*EF
    li, le = logs(np.maximum(n, 1.), tk) if fixed_logs is None else fixed_logs
    chi = p["chi"]*d.chi(np.maximum(n, 1.), np.maximum(b, 1e-3), li, le, tk)
    pcond = p["cond"]*2*np.pi*r*n*tj*chi/(r/p["lt"])
    pbr = p["brems"]*CBR*ne*ne*np.sqrt(tk)*v
    tau = p["endf"]*p["nh"]**2*p["ell"]/np.sqrt(2*np.maximum(tj, 1e-3*KEV)/d.MD)
    out = p["end"]*(n+na*p["ash"])*v/tau
    pend = p["cend"]*tj*out
    return dict(dn=-2*rate-p["end"]*n*v/tau, dna=rate-p["end"]*na*v/tau*p["ash"], pfus=pfus, pcond=pcond,
                pbr=pbr, pend=pend, tau=tau)


# ------------------------------------------------------------------ liner

def mass(r, p):
    lam = .5*np.log1p(p["S"]/(r*r))
    m = 2*np.pi*p["rho"]*r*r*lam
    dm = 2*np.pi*p["rho"]*(2*r*lam-r*p["S"]/(r*r+p["S"]))
    return m, dm


def kinetic(r, u, p):
    return .5*mass(r, p)[0]*u*u


def rhs(y, phi, p):
    r, u, nn, na, w = y[0], y[1], y[2], y[3], y[4]
    v = np.pi*r*r
    npart = 2*nn+3*na
    tj = np.where(npart > 0, w/(1.5*np.maximum(npart, 1e-300)), 0.)
    b = phi/v
    pres = npart*tj/v
    pw = pres+b*b/(2*MU0)
    m, dm = mass(r, p)
    rdd = (2*np.pi*r*pw-.5*dm*u*u)/m
    dy = np.zeros_like(y)
    dy[0], dy[1], dy[10] = u, rdd, 1.
    live = npart > 0
    if live.any():
        q = plasma(nn/v, na/v, tj, b, r, p)
        dep = p["fdep"]*ALPHA*q["pfus"]
        dy[2], dy[3] = np.where(live, q["dn"], 0.), np.where(live, q["dna"], 0.)
        dy[4] = np.where(live, -pres*2*np.pi*r*u+dep-q["pend"], 0.)   # conduction and brems: exponential split step
        dy[5], dy[8] = np.where(live, q["pfus"], 0.), np.where(live, q["pend"], 0.)
        loss = q["pbr"]+q["pcond"]
        with np.errstate(over="ignore"):
            k = np.where(live & (w > 0), loss/np.maximum(w, 1e-300), 0.)
        fc = np.where(loss > 0, q["pcond"]/np.maximum(loss, 1e-300), 0.)
        dy[9] = np.where(live, (1-p["fdep"])*ALPHA*q["pfus"], 0.)
        dy[11] = np.where(live, dep, 0.)
    else:
        dy[4] = -pres*2*np.pi*r*u
        k = fc = np.zeros_like(r)
    return dy, dict(rdd=rdd, n=nn/v, tj=tj, b=b, pres=pres, pw=pw, k=k, fc=fc)


def lose(y, k, fc, h):
    """Exponential conduction + brems sink over h at frozen rate k (stable for stiff cooling, exact closure)."""
    dec = y[4]*-np.expm1(-k*h)
    y[4] -= dec
    y[7] += dec*fc
    y[6] += dec*(1-fc)
    return y


def stroke(p, c=C_STEP, stop="full", max_steps=400000, history=True):
    """RK4 with a per-row step. Returns arrays of the cycle outputs (per unit length)."""
    m = p["R0"].size
    y = np.zeros((12, m))
    y[0] = p["R0"]
    y[1] = -np.sqrt(2*p["Ek0"]/mass(p["R0"], p)[0])
    y[2], y[4] = p["N0"], p["W0"]
    phi0 = p["phi0"].copy()
    phi, flost, ebl = phi0.copy(), np.zeros(m), np.zeros(m)
    active, turned = np.ones(m, bool), np.zeros(m, bool)
    o = {k: np.full(m, np.nan) for k in ("Rmin", "t_turn", "n_turn", "T_turn", "B_turn", "beta_turn", "pfus_turn",
                                         "Eret", "Y", "Ebr", "Econd", "Eend", "Eaw", "Edep", "W_end", "EB_end", "t_end",
                                         "closure")}
    for k in ("Tmax", "pw_max", "umax", "rdd_max", "nmax", "Bmax", "adiabat"):
        o[k] = np.zeros(m)
    rseen = np.full(m, np.inf)
    hist_r, hist_t = [], []
    prev_u, prev_r, prev_rdd, prev_f = y[1].copy(), y[0].copy(), np.zeros(m), np.zeros(m)
    e0 = kinetic(y[0], y[1], p)+phi*phi/(2*MU0*np.pi*y[0]**2)+y[4]
    tad = np.where(p["N0"] > 0, p["W0"]/(3*np.maximum(p["N0"], 1e-300)), 0.)*p["R0"]**(4/3)
    steps = 0
    dom, row_steps = np.zeros((5, m), int), np.zeros(m, int)
    while active.any() and steps < max_steps:
        k1, a = rhs(y, phi, p)
        f_now = 2*np.pi*y[0]*a["pw"]
        # turnaround: U crosses zero (quadratic interpolation with the previous step's acceleration)
        now = active & ~turned & (y[1] >= 0) & (steps > 0)
        if now.any():
            acc = np.where(prev_rdd > 0, prev_rdd, a["rdd"])
            o["Rmin"][now] = (prev_r-prev_u**2/(2*acc))[now]
            o["t_turn"][now] = (y[10]-y[1]/np.maximum(a["rdd"], 1e-300))[now]
            turned |= now
            if stop == "turn":
                active &= ~now
        low = active & (y[0] < rseen)
        if low.any():
            rseen[low] = y[0][low]
            for key, val in (("n_turn", a["n"]), ("T_turn", a["tj"]/KEV), ("B_turn", a["b"]),
                             ("beta_turn", 2*MU0*a["pres"]/np.maximum(a["b"], 1e-30)**2),
                             ("pfus_turn", (a["n"]/2)**2*sv(a["tj"]/KEV)*EF*np.pi*y[0]**2*p["burn"])):
                o[key][low] = val[low]
        for key, val in (("Tmax", a["tj"]/KEV), ("pw_max", a["pw"]), ("umax", np.abs(y[1])), ("rdd_max", a["rdd"]),
                         ("nmax", a["n"]), ("Bmax", a["b"]),
                         ("adiabat", np.abs(a["tj"]*y[0]**(4/3)/np.maximum(tad, 1e-300)-1)*(y[2] > 0))):
            o[key] = np.where(active, np.maximum(o[key], val), o[key])
        # outward pass through R0: energy returned, trapezoid correction back to R0
        done = active & turned & (y[0] >= p["R0"]) & (y[1] > 0) & (stop == "full")
        if done.any():
            ek = kinetic(y[0], y[1], p)-.5*(prev_f+f_now)*(y[0]-p["R0"])
            o["Eret"][done] = ek[done]
            for key, idx in (("Y", 5), ("Ebr", 6), ("Econd", 7), ("Eend", 8), ("Eaw", 9), ("Edep", 11), ("W_end", 4),
                             ("t_end", 10)):
                o[key][done] = y[idx][done]
            eb = phi*phi/(2*MU0*np.pi*y[0]**2)
            o["EB_end"][done] = eb[done]
            tot = kinetic(y[0], y[1], p)+eb+y[4]+y[6]+y[7]+y[8]+ebl-y[11]
            o["closure"][done] = ((tot-e0)/p["Ek0"])[done]
            active &= ~done
        terms = np.array([np.abs(y[1])/y[0], np.sqrt(np.abs(a["rdd"])/y[0]),
                          np.abs(k1[4])/np.maximum(y[4], 1e-30*p["Ek0"]), np.abs(k1[2])/np.maximum(y[2], 1e-300)*(y[2] > 0)])
        rate = terms.sum(axis=0)
        dom[np.argmax(np.vstack([terms, np.minimum(a["k"], 5*rate)[None]]), axis=0), np.arange(m)] += active
        row_steps += active
        rate = rate+np.minimum(a["k"], 5*rate)
        dt = np.where(active, c/rate, 0.)
        prev_u, prev_r, prev_rdd, prev_f = y[1].copy(), y[0].copy(), a["rdd"].copy(), f_now
        y = lose(y, a["k"], a["fc"], dt/2)
        k1, _ = rhs(y, phi, p)
        k2, _ = rhs(y+.5*dt*k1, phi, p)
        k3, _ = rhs(y+.5*dt*k2, phi, p)
        k4, _ = rhs(y+dt*k3, phi, p)
        y = y+dt/6*(k1+2*k2+2*k3+k4)
        _, b2 = rhs(y, phi, p)
        y = lose(y, b2["k"], b2["fc"], dt/2)
        if (p["fluxk"] > 0).any():
            delta = np.sqrt(p["eta"]*y[10]/MU0)
            fnew = np.where(active, np.minimum(.99, np.maximum(flost, p["fluxk"]*2*delta/y[0])), flost)
            pn = phi0*(1-fnew)
            ebl += (phi*phi-pn*pn)/(2*MU0*np.pi*y[0]**2)
            phi, flost = pn, fnew
        if history:
            hist_r.append(y[0].astype(np.float32))
            hist_t.append(y[10].astype(np.float32))
        steps += 1
    o["steps"] = steps
    o["row_steps"], o["dominant"] = row_steps, dom
    o["unfinished"] = int(active.sum())
    o["flux_lost"] = flost
    if history and hist_r:
        hr, ht = np.array(hist_r), np.array(hist_t)
        o["dwell"] = dwell(hr, ht, 1.1*o["Rmin"])
    return o


def dwell(hr, ht, thr):
    inside = hr <= thr[None, :]
    has = inside.any(axis=0)
    first = np.argmax(inside, axis=0)
    last = hr.shape[0]-1-np.argmax(inside[::-1], axis=0)
    cols = np.arange(hr.shape[1])

    def cross(i0, i1):
        r0, r1, t0, t1 = hr[i0, cols], hr[i1, cols], ht[i0, cols], ht[i1, cols]
        w = np.where(r1 != r0, (thr-r0)/(r1-r0), 0.)
        return t0+w*(t1-t0)
    t_in = cross(np.maximum(first-1, 0), first)
    t_out = cross(last, np.minimum(last+1, hr.shape[0]-1))
    return np.where(has, t_out-t_in, np.nan)


# ------------------------------------------------------------------ rows and parameters

def row_params(rows, variant):
    chi, lt, fdep, fluxk, endf, cond, end, brems = VARIANTS[variant]
    p = {k: np.array([r[k] for r in rows], float) for k in ("R0", "S", "rho", "eta", "N0", "W0", "phi0", "ell", "nh", "Ek0")}
    m = len(rows)
    for k, v in (("chi", chi), ("lt", lt), ("fdep", fdep), ("fluxk", fluxk), ("endf", endf), ("cond", cond),
                 ("end", end), ("brems", brems), ("burn", 1.), ("ash", 1.), ("cend", C_END)):
        p[k] = np.full(m, float(v))
    return p


def make_rows(material, thick):
    mat = MATERIALS[material]
    rows = []
    for n_pk, rmin, cr, t0, nh in product(N_PEAK, R_MIN, CR, T0S, N_HALF):
        r0 = cr*rmin
        n0 = n_pk/cr**2
        tpk = t0*cr**(4/3)
        li = d.log_i(n_pk, tpk)
        ell = max(d.pitch(s, n_pk, tpk*KEV, li) for s in "DT")
        v0 = math.pi*r0*r0
        w0 = 3*n0*t0*KEV*v0
        b0 = B_PEAK/cr**2
        eb0 = b0*b0/(2*MU0)*v0
        rows.append(dict(material=material, thick=thick, n_peak=n_pk, R_min=rmin, CR=cr, T0=t0, N_half=nh,
                         R0=r0, S=(r0+thick)**2-r0*r0, rho=mat["rho"], eta=mat["eta"], N0=n0*v0, W0=w0,
                         phi0=b0*v0, B0=b0, EB0=eb0, ell=ell, nh=nh, L=2*nh*ell, T_peak_est=tpk,
                         Ek0=w0*(cr**(4/3)-1)+eb0*(cr**2-1)))
    return rows


def shoot(rows, iters=12, c=C_STEP):
    """Secant on ln E_k0 so the reference stroke turns at the design R_min."""
    target = np.array([r["R_min"] for r in rows])
    e1 = np.array([r["Ek0"] for r in rows])
    p = row_params(rows, "ref")
    g1 = np.log(stroke(p, c, stop="turn", history=False)["Rmin"]/target)
    e2 = e1*np.exp(np.clip(2*g1, -1, 1))
    for _ in range(iters):
        p["Ek0"] = e2
        g2 = np.log(stroke(p, c, stop="turn", history=False)["Rmin"]/target)
        if np.nanmax(np.abs(g2)) < 1e-5:
            break
        slope = np.where(np.abs(g2-g1) > 1e-14, (np.log(e2)-np.log(e1))/(g2-g1), -.5)
        e1, g1 = e2, g2
        e2 = np.exp(np.log(e2)-np.clip(slope*g2, -.5, .5))
    for r, e in zip(rows, e2):
        r["Ek0"] = float(e)
    return float(np.nanmax(np.abs(g2)))


def summarise_row(r, o, i, mat):
    """Totals over the length L for one trajectory."""
    L = r["L"]
    e0 = r["Ek0"]*L
    y = o["Y"][i]*L
    eret = o["Eret"][i]*L
    rmin = o["Rmin"][i]
    a_max = max(o["rdd_max"][i], 0.)
    gam2 = 4*math.pi**2*rmin**3*a_max
    lam = lambda rr: .5*math.log1p(r["S"]/rr**2)  # noqa: E731
    erot0 = mat["rho"]*gam2/(4*math.pi)*lam(r["R0"])*L
    erot_min = mat["rho"]*gam2/(4*math.pi)*lam(rmin)*L
    fluence = (o["Econd"][i]+o["Ebr"][i]+o["Eaw"][i])/(2*math.pi*rmin)
    areal = o["n_turn"][i]*d.MI*rmin/2
    drv = e0-eret+r["W0"]*L+(r["EB0"]-o["EB_end"][i])*L+erot0
    pfus = o["pfus_turn"][i]*L
    return dict(E0_GJ=e0/GJ, Y_GJ=y/GJ, gain=y/e0, recovery=eret/e0, Rmin=rmin, n_turn=o["n_turn"][i],
                T_turn=o["T_turn"][i], B_turn=o["B_turn"][i], beta_turn=o["beta_turn"][i], Tmax=o["Tmax"][i],
                dwell_s=o["dwell"][i], t_gain2_s=2*e0/pfus if pfus > 0 else math.inf, t_turn=o["t_turn"][i],
                v_max=o["umax"][i], pw_max=o["pw_max"][i], pw_over_K=o["pw_max"][i]/mat["K"],
                delta_over_Rmin=math.sqrt(mat["eta"]*o["t_turn"][i]/MU0)/rmin, flux_lost=float(o["flux_lost"][i]),
                fluence_MJ_m2=fluence/1e6, vapour_kg_m2=fluence/mat["lvap"], plasma_areal_kg_m2=areal,
                vapour_over_plasma=fluence/mat["lvap"]/areal, E_rot0_GJ=erot0/GJ, E_rot_turn_GJ=erot_min/GJ,
                recirc=drv/(.4*(y+drv)), driver_GJ=drv/GJ, losses_GJ={k: o[k][i]*L/GJ for k in ("Ebr", "Econd", "Eend", "Eaw")},
                closure=o["closure"][i])


def run_block(material, thick, c=C_STEP):
    clock = time.perf_counter()
    rows = make_rows(material, thick)
    miss = shoot(rows, c=c)
    names = list(VARIANTS)
    big = {k: np.concatenate([row_params(rows, v)[k] for v in names]) for k in row_params(rows, "ref")}
    o = stroke(big, c)
    m = len(rows)
    half = stroke(row_params(rows, "ref"), c/2)
    out = []
    for i, r in enumerate(rows):
        rec = {k: r[k] for k in ("material", "thick", "n_peak", "R_min", "CR", "T0", "N_half", "R0", "B0", "ell", "L",
                                 "T_peak_est")}
        rec["variants"] = {v: summarise_row(r, o, j*m+i, MATERIALS[material]) for j, v in enumerate(names)}
        hs = summarise_row(r, half, i, MATERIALS[material])
        ref = rec["variants"]["ref"]
        rec["step_halving"] = max(abs(hs["gain"]/ref["gain"]-1), abs(hs["recovery"]/ref["recovery"]-1))
        rec["shoot_miss"] = miss
        out.append(rec)
    return out, dict(unfinished=o["unfinished"]+half["unfinished"], steps=o["steps"], half_steps=half["steps"],
                     seconds=time.perf_counter()-clock)


# ------------------------------------------------------------------ gates

def gate_vacuum(c=.002):
    """(a) Field-only stroke: E_k + E_B conserved, turning at R0/sqrt(1 + E_k0/E_B0)."""
    rows = make_rows("Li", .3)[:3]
    p = row_params(rows, "ref")
    p["N0"][:] = 0.
    p["W0"][:] = 0.
    p["Ek0"] = np.array([r["EB0"] for r in rows])*np.array([3., 8., 20.])
    o = stroke(p, c)
    eb0 = np.array([r["EB0"] for r in rows])
    rt = p["R0"]/np.sqrt(1+p["Ek0"]/eb0)
    return dict(turn_err=float(np.max(np.abs(o["Rmin"]/rt-1))), closure=float(np.max(np.abs(o["closure"]))),
                recovery_err=float(np.max(np.abs(o["Eret"]/p["Ek0"]-1))))


def gate_adiabatic(c=.002):
    """(b) Plasma-only, losses and burn off: T proportional to R^(-4/3), all energy returned."""
    rows = make_rows("PbLi", 1.)[:3]
    p = row_params(rows, "ref")
    p["phi0"][:] = 0.
    for k in ("cond", "end", "brems", "burn"):
        p[k][:] = 0.
    p["Ek0"] = p["W0"]*np.array([2., 10., 40.])
    o = stroke(p, c)
    return dict(T_law_err=float(np.max(o["adiabat"])), recovery_err=float(np.max(np.abs(o["Eret"]/p["Ek0"]-1))),
                closure=float(np.max(np.abs(o["closure"]))))


def frozen_block(n, t, tau, c_end, vol, a, b, lt_div, f_dep):
    """(c) Liner frozen at R = a, T held at 10 keV, no ash, logs fixed at the start: the T-345 no-refuel ledger."""
    tj = d.TJ
    li, le = d.log_i(n), d.log_e(n)
    nh = 1.
    p = dict(chi=1., lt=lt_div, cond=1., brems=1., burn=1., ash=0., end=1., endf=1., nh=nh,
             ell=tau*math.sqrt(2*tj/d.MD), cend=c_end, fdep=f_dep)
    length = vol/(math.pi*a*a)

    def f(_, s):
        q = plasma(np.array([s[0]]), np.array([0.]), np.array([tj]), np.array([b]), np.array([a]), p, fixed_logs=(li, le))
        return [q["dn"][0]/(math.pi*a*a), q["pfus"][0], q["pend"][0], q["pbr"][0], q["pcond"][0]]
    s = solve_ivp(f, (0, t), [n, 0, 0, 0, 0], method="DOP853", rtol=1e-12, atol=[1e-9*n]+[1e-12]*4)
    nf, y, eo, er, es = s.y[:, -1]
    y, eo, er, es = y*length, eo*length, er*length, es*length
    dw = 3*(nf-n)*tj*vol+6*tj*y/EF
    return dict(Y=y, n_final=nf, E_heat=max(es+er+eo+dw-ALPHA*f_dep*y, 0.))


def gate_frozen():
    n, a, beta, nh, q = 5e23, .30, 1., 32, 20.
    t = d.q_time(n, q)
    li, le = d.log_i(n), d.log_e(n)
    ell = max(d.pitch(s, n, lnl=li) for s in "DT")
    tau = nh*nh*ell/d.vstar_d()
    b = d.b_of_beta(n, beta)
    vol = math.pi*a*a*2*nh*ell
    w = 3*n*d.TJ*vol
    p_side = 2*math.pi*a*n*d.TJ*float(d.chi(n, b, li, le))/a*(vol/(math.pi*a*a))
    out = {}
    for f_dep in (.7, 0.):
        ref = d.no_refuel(n, t, tau, 5, w, vol, p_side, f_dep)
        ours = frozen_block(n, t, tau, 5, vol, a, b, 1., f_dep)
        out[f"fdep{f_dep}"] = dict(t345=ref, ours=ours, rel={k: abs(ours[k]/ref[k]-1) for k in ("Y", "n_final", "E_heat") if ref[k]})
    return dict(row="5e23, a 0.30, beta 1, N 32, Q 20 (uniform B_min)", cases=out,
                rel_max=max(v for c in out.values() for v in c["rel"].values()))


# ------------------------------------------------------------------ summary

def summarise(rows):
    def get(r, v="ref"):
        return r["variants"][v]
    within = lambda s, e_max, v_max=500.: s["E0_GJ"] <= e_max and s["v_max"] <= v_max  # noqa: E731
    passing = [r for r in rows if get(r)["gain"] >= 2 and within(get(r), 2.)]
    pid = {id(r) for r in passing}
    open_ = [r for r in rows if get(r)["gain"] >= 2 and get(r)["E0_GJ"] <= 5. and id(r) not in pid]
    need_chi1 = [r for r in rows if get(r)["gain"] < 2 and get(r, "chi1")["gain"] >= 2 and get(r, "chi1")["E0_GJ"] <= 5.]
    verdict = "PASS" if passing else ("OPEN, EXPENSIVE" if open_ else "KILL")

    def brief(r):
        s = get(r)
        g = {v: get(r, v)["gain"] for v in VARIANTS}
        loss = {"end loss (dwell against end loss)": g["no_end"]-g["ref"], "radial heat to the wall": g["no_cond"]-g["ref"],
                "flux diffusion into the liner": g["ref"]-g["flux1"]}
        bind = max(loss, key=loss.get)
        if g["no_losses"] < 2:
            bind = "burn time against liner dwell (gain < 2 even with every loss off)"
        return dict(material=r["material"], thick=r["thick"], n_peak=r["n_peak"], R_min=r["R_min"], CR=r["CR"], T0=r["T0"],
                    N_half=r["N_half"], L=r["L"], ell=r["ell"], E0_GJ=s["E0_GJ"], Y_GJ=s["Y_GJ"], gain=s["gain"],
                    recovery=s["recovery"], v_max=s["v_max"], T_turn=s["T_turn"], n_turn=s["n_turn"], B_turn=s["B_turn"],
                    beta_turn=s["beta_turn"], dwell_ms=s["dwell_s"]*1e3, t_gain2_ms=s["t_gain2_s"]*1e3,
                    pw_GPa=s["pw_max"]/1e9, pw_over_K=s["pw_over_K"], delta_over_Rmin=s["delta_over_Rmin"],
                    fluence_MJ_m2=s["fluence_MJ_m2"], vapour_over_plasma=s["vapour_over_plasma"],
                    E_rot0_GJ=s["E_rot0_GJ"], recirc=s["recirc"], gains=g, loss_gain_shift=loss, binds=bind,
                    losses_GJ=s["losses_GJ"])
    by_gain = sorted(rows, key=lambda r: -get(r)["gain"])
    in_e2 = [r for r in by_gain if within(get(r), 2.)]
    in_e5 = [r for r in by_gain if get(r)["E0_GJ"] <= 5.]
    feed = []
    for r in (passing or in_e5 or by_gain)[:3]:
        s = get(r)
        fill = r["n_peak"]/r["CR"]**2*math.pi*r["R0"]**2*r["L"]/2
        hz = 3e9/(s["Y_GJ"]*GJ)
        feed.append(dict(material=r["material"], n_peak=r["n_peak"], R_min=r["R_min"], CR=r["CR"], T0=r["T0"],
                         N_half=r["N_half"], thick=r["thick"], nuclei_per_species=fill, Hz=hz, feed_per_species_s=fill*hz))
    overall = []
    for r in by_gain[:3]:
        s = get(r)
        fill = r["n_peak"]/r["CR"]**2*math.pi*r["R0"]**2*r["L"]/2
        hz = 3e9/(s["Y_GJ"]*GJ)
        overall.append(dict(material=r["material"], n_peak=r["n_peak"], R_min=r["R_min"], CR=r["CR"], T0=r["T0"],
                            N_half=r["N_half"], thick=r["thick"], gain=s["gain"], nuclei_per_species=fill, Hz=hz,
                            feed_per_species_s=fill*hz))
    head = ["material", "thick", "n_peak", "R_min", "CR", "T0", "N_half", "L", "E0_GJ", "gain", "recovery", "v_max",
            "delta_over_Rmin", "gain_flux1", "gain_fdep07", "gain_chi1", "pw_over_K", "vapour_over_plasma", "dwell_ms", "t_gain2_ms"]
    table = [[r["material"], r["thick"], r["n_peak"], r["R_min"], r["CR"], r["T0"], r["N_half"], round(r["L"], 2)]
             + [float(f"{x:.5g}") for x in (get(r)["E0_GJ"], get(r)["gain"], get(r)["recovery"], get(r)["v_max"],
                                             get(r)["delta_over_Rmin"], get(r, "flux1")["gain"], get(r, "fdep07")["gain"],
                                             get(r, "chi1")["gain"], get(r)["pw_over_K"], get(r)["vapour_over_plasma"],
                                             get(r)["dwell_s"]*1e3, get(r)["t_gain2_s"]*1e3)] for r in rows]
    gain2 = [r for r in rows if get(r)["gain"] >= 2]
    ok = [r for r in rows if np.isfinite(get(r)["gain"])]
    return dict(rows=len(rows), finite=len(ok), verdict=verdict, passing=[brief(r) for r in passing],
                open_count=len(open_), need_chi1_count=len(need_chi1),
                survive_flux1=sum(get(r, "flux1")["gain"] >= 2 and within(get(r, "flux1"), 2.) for r in passing),
                survive_fdep07=sum(get(r, "fdep07")["gain"] >= 2 and within(get(r, "fdep07"), 2.) for r in passing),
                survive_both=sum(get(r, "flux1_fdep07")["gain"] >= 2 and within(get(r, "flux1_fdep07"), 2.) for r in passing),
                gain2_count=len(gain2), gain2_v_over_500=sum(get(r)["v_max"] > 500 for r in gain2),
                gain2_min_v=min((get(r)["v_max"] for r in gain2), default=None),
                best5=[brief(r) for r in by_gain[:5]], best5_E2_v500=[brief(r) for r in in_e2[:5]],
                best5_E5=[brief(r) for r in in_e5[:5]], feed_best3=feed, feed_best3_overall=overall,
                table_header=head, table=table,
                max_gain_ref=get(by_gain[0])["gain"],
                max_gain_E2_v500=get(in_e2[0])["gain"] if in_e2 else None,
                delta_over_Rmin_range=[min(get(r)["delta_over_Rmin"] for r in ok), max(get(r)["delta_over_Rmin"] for r in ok)],
                pw_over_K_max=max(get(r)["pw_over_K"] for r in ok),
                vapour_over_plasma_range=[min(get(r)["vapour_over_plasma"] for r in ok), max(get(r)["vapour_over_plasma"] for r in ok)],
                closure_max=max(abs(s["closure"]) for r in ok for s in r["variants"].values() if np.isfinite(s["closure"])),
                step_halving_max=max(r["step_halving"] for r in ok), shoot_miss_max=max(r["shoot_miss"] for r in rows))


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    CACHE.mkdir(parents=True, exist_ok=True)
    gates = dict(a=gate_vacuum(), b=gate_adiabatic(), c=gate_frozen())
    print(json.dumps(gates, default=float), flush=True)
    path = CACHE/"rows.jsonl"
    done = set()
    if path.exists():
        done = {(json.loads(x)["material"], json.loads(x)["thick"]) for x in path.read_text().splitlines()}
    info = {}
    for material, thick in product(MATERIALS, THICK):
        if (material, thick) in done:
            continue
        if pause.requested():
            print("PAUSE before block", material, thick, flush=True)
            sys.exit(3)
        out, meta = run_block(material, thick)
        info[f"{material}_{thick}"] = meta
        with path.open("a") as fh:
            for rec in out:
                fh.write(json.dumps(rec, default=float)+"\n")
        print("block", material, thick, meta, flush=True)
    rows = [json.loads(x) for x in path.read_text().splitlines()]
    summary = summarise(rows)
    OUT.write_text(json.dumps(dict(test="T-348", spec="notes/council18_seat_B.md entry 1; chair brief", gates=gates,
                                   blocks=info, materials=MATERIALS, B_peak_T=B_PEAK, C_end=C_END, summary=summary),
                              indent=1, default=float))
    print(json.dumps({k: summary[k] for k in ("verdict", "gain2_count", "max_gain_ref", "max_gain_E2_v500", "open_count",
                                              "closure_max", "step_halving_max", "shoot_miss_max")}, default=float), flush=True)


if __name__ == "__main__":
    main()
