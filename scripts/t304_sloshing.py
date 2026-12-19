"""T-304: how long does a 475 keV sloshing deuteron keep the plug charged? (notes/t304_sloshing_spec.md; chair's
rulings in the T-304 lab-record row).

Modes (every start through scripts/launch.py, Rule W):
  host   G0 and the oracle parts of G1 on the CPU slot (FP64 host + Warp CPU for the RNG known answer)
  smoke  every device kernel at toy sizes on the Warp CPU device (CPU slot), no scoring
  gpu    G1 device parts, G2-G5, stage A pilot, stage B primary, stage C controls; units checkpointed under
         logs/t304/units and D:/Fusion Lab/Checkpoints/c17/t304; 20-minute cap including gates
  score  assembles findings/t304_sloshing.json from the units
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

from c17_batches import ROOT, MIRROR, digest, encode
import t298_geometry as G
import t298_pump_profile as PP
import t300_veto_check as V
import t304_host as H
import t304_kernel as KK
from t271_paths import verify_rng

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE]+[SCRIPTS/f for f in ("t304_host.py", "t304_kernel.py", "t298_geometry.py", "t298_kernel.py",
                                   "t298_pump_profile.py", "t300_veto_check.py", "t271_paths.py", "c17_batches.py",
                                   "t276_alpha.py")]
INPUTS = [H.T298, H.T300]
CACHE = ROOT/"logs/t304"
UNITS = CACHE/"units"
BACKUP = MIRROR/"t304"
OUT = ROOT/"findings/t304_sloshing.json"

STREAM0 = 3_040_000                 # T-303 below 3.04M, T-305 from 3.05M
P_INIT, P_NORM, P_PHASE, P_RES, P_G2, P_G3, P_G4 = range(7)
FINE = {0: 25e-6, 1: 6.25e-6}       # fine-normal namespaces (fid): production 100/50/25 us, short G5 windows
S_LIST = (math.inf, 30., 1.)
LAM = np.array([0., 100./30., 100.])
NPG = 512
P_TARGET = 163.72                   # MW, T-301 stressed least-total room for the beam
TAU_NEED = 35.9/P_TARGET
GPU_CAP = 20*60.
SURV_T = (1e-4, 1e-3, 5e-3, .01, .03, .1, .3, 1., 3., 10., 30.)


def stream(purpose, group):
    if not (0 <= purpose < 10 and 0 <= group < 1000):
        raise ValueError("stream word out of range")
    s = STREAM0+1000*purpose+group
    if not STREAM0 <= s < 3_050_000:
        raise ValueError("stream outside the T-304 block")
    return s


def code_identity():
    return {p.name: digest(p.read_bytes())[:16] for p in CODE+INPUTS}


def clean(o):
    """numpy scalars and arrays to plain JSON types, recursively."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return o


def save(name, doc):
    doc = clean(doc)
    data = encode(doc)
    for p in (UNITS/name, BACKUP/"units"/name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    return doc


def load(name):
    p = UNITS/name
    return json.loads(p.read_bytes()) if p.exists() else None


# ---------------------------------------------------------------- device setup

_BATH = {}


def baths(te, refine):
    key = (te, refine)
    if key not in _BATH:
        g = H.geometry("base", refine)
        _BATH[key] = H.face_baths(g, te, "base", refine)
    return _BATH[key]


class Dev:
    """Device arrays for one case: beam geometry (variant), frozen baths on the base faces."""

    def __init__(self, c, device):
        self.c, self.device = c, device
        te, var, ref = c["te"], c.get("variant", "base"), c.get("refine", 1)
        g = H.geometry(var, ref)
        self.geom = g
        f32 = lambda a: wp.array(np.asarray(a, np.float32), dtype=float, device=device)
        i32 = lambda a: wp.array(np.asarray(a, np.int32), dtype=int, device=device)
        f64 = lambda a: wp.array(np.asarray(a, np.float64), dtype=wp.float64, device=device)
        z = np.asarray(g.z, float)
        self.win = H.windows_of(g)
        names = [n for n, _, _ in H.SLICES]
        wa = [self.win[n][0] for n in names]
        wb = [self.win[n][1] for n in names]
        c0 = [max(0, int(np.searchsorted(z, a, "right"))-1) for a in wa]
        c1 = [min(g.nf-2, int(np.searchsorted(z, b, "left"))-1) for b in wb]
        fb = baths(te, ref)
        self.fb = fb
        ftr = H.fuel_field()[0]
        zf, ds, qs = H.slosh_fine(var)
        cx = H.cx_table(float(c.get("cx", 0.))) if c.get("cx", 0.) else np.zeros(H.NTAB, np.float32)
        self.a = dict(gz=f32(g.z), gr=f32(g.r), gp=f32(g.phi), gbin=i32(g.bin_of), nf=int(g.nf),
                      bface=int(g.b_face), pface=int(g.p_face), nb=int(g.nbins), wa=f32(wa), wb=f32(wb), wc0=i32(c0),
                      wc1=i32(c1), zb=float(z[g.b_face]), zp=float(z[g.p_face]), fp=f32(fb["fp"]),
                      ftr=wp.array(np.asarray(ftr, np.float32), dtype=float, device=device),
                      tab=wp.array(PP.tables(), dtype=wp.vec3, device=device),
                      etab=wp.array(H.electron_table(te), dtype=wp.vec3, device=device), ne=f32(fb["ne"]),
                      wA=f32(fb["wA"]), wC=f32(fb["wC"]), hA=f32(fb["hA"]*c.get("hot", 1.)),
                      hC=f32(fb["hC"]*c.get("hot", 1.)), dsf=f32(ds), qsf=f32(qs), dzf=float(H.DZ_FINE),
                      nzf=int(len(zf)), smode=int(c.get("smode", 1)), ws=float(c.get("ws", 1.)),
                      cxt=wp.array(cx, dtype=float, device=device), cxon=int(bool(c.get("cx", 0.))))
        if c.get("const_cx"):
            self.a["cxt"] = wp.array(np.full(H.NTAB, c["const_cx"], np.float32), dtype=float, device=device)
            self.a["cxon"] = 1
        if c.get("nobath"):
            for k in ("fp", "ne", "wA", "wC", "hA", "hC"):
                self.a[k] = f32(np.zeros(g.nf))
            self.a["ftr"] = wp.array(np.zeros((2, g.nbins), np.float32), dtype=float, device=device)
            self.a["smode"] = 0
        self.f64 = f64
        self.nrow = dict(res=(g.nbins+KK.NSL+1)*3, age=3*KK.NAGE*2, fate=KK.NFATE*3*2, heat=KK.NREC*KK.NZONE*2,
                         hsum=KK.NH, diag=KK.NDIAG)


def run_avg(dev, groups, npg, dt, horizon, check, *, kicks=1, eps=None, fid=0, lam=LAM, nsnap=0, snap_t=None,
            nt0=64, target=.15, launches=None, kind=None, deadline=None):
    """Bounce-averaged histories to their fates or the horizon. Returns host arrays (rows x N)."""
    d, a, c = dev.device, dev.a, dev.c
    N = len(groups)*npg
    gid = np.repeat(np.asarray(groups, np.int32), npg)
    loc = np.tile(np.arange(npg, dtype=np.int32), len(groups))
    i32 = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=d)
    m = int(round(dt/FINE[fid]))
    if m < 1 or abs(m*FINE[fid]-dt) > 1e-12:
        raise ValueError("dt is not a multiple of the fine step")
    kind = c.get("kind", 0) if kind is None else kind
    if eps is not None:
        kind = 2
    st = {k: wp.zeros(N, dtype=float, device=d) for k in ("yh", "yl", "kh", "kl", "e0")}
    init_eps = wp.array(np.asarray(eps if eps is not None else np.zeros(N), np.float32), dtype=float, device=d)
    pl, pi = i32(loc), i32([stream(P_INIT, x) for x in gid])
    wp.launch(KK.init_avg, dim=N, inputs=[kind, npg, float(math.radians(c.get("sig_deg", 0.))),
                                          float(H.theta_of_eps(19.)), init_eps, pl, pi, st["yh"], st["yl"],
                                          st["kh"], st["kl"], st["e0"]], device=d)
    y0 = st["yh"].numpy().copy()
    k0 = st["kh"].numpy().copy()
    eps0 = st["e0"].numpy().astype(float)
    tt = wp.zeros(N, dtype=wp.float64, device=d)
    step = wp.zeros(N, dtype=int, device=d)
    sw = wp.array(np.ones((3, N)), dtype=wp.float64, device=d)
    alive = i32(np.ones(N))
    isnap = wp.zeros(N, dtype=int, device=d)
    banded = wp.zeros(N, dtype=int, device=d)
    tal = {k: wp.zeros((n, N), dtype=wp.float64, device=d) for k, n in dev.nrow.items()}
    snap = wp.zeros((max(2*nsnap, 1), N), dtype=float, device=d)
    snapt = dev.f64(snap_t if snap_t is not None else [1e99])
    lamd = dev.f64(lam)
    fdec = dev.f64(np.exp(-lam*dt))
    fexp = dev.f64([dt if l == 0 else -math.expm1(-l*dt)/l for l in lam])
    nmax = int(round(horizon/dt))
    pn, pp = i32([stream(P_NORM, x) for x in gid]), i32([stream(P_PHASE, x) for x in gid])
    pfid = 100+16*fid+m
    nt = nt0
    wall = 0.
    nl = 0
    t0 = monotonic()
    cut = None
    while True:
        al = alive.numpy()
        idx = np.nonzero(al)[0].astype(np.int32)
        if len(idx) == 0:
            break
        check()
        nm = nmax
        if deadline is not None and monotonic() > deadline:
            # wall budget spent: censor every live history at its own age (a horizon, never a fate)
            nm, nt = 0, 1
            cut = dict(n=int(len(idx)), min_age_s=float(tt.numpy()[idx].min()))
        ts = monotonic()
        wp.launch(KK.avg_walk, dim=len(idx), inputs=[
            i32(idx), nt, nm, wp.float64(dt), float(dt/H.TAU_D), m, 0 if fid == 0 else 1, pfid,
            float(1/math.sqrt(m)), kicks,
            a["gz"], a["gr"], a["gp"], a["gbin"], a["nf"], a["bface"], a["pface"], a["nb"], a["wa"], a["wb"],
            a["wc0"], a["wc1"], a["zb"], a["zp"],
            a["fp"], a["ftr"], a["tab"], a["etab"], a["ne"], a["wA"], a["wC"], a["hA"], a["hC"], a["dsf"], a["qsf"],
            a["dzf"], a["nzf"], a["smode"], a["ws"], a["cxt"], a["cxon"],
            lamd, fdec, fexp, snapt, nsnap,
            pl, pn, pp,
            st["yh"], st["yl"], st["kh"], st["kl"], tt, step, sw, alive, isnap, banded,
            tal["res"], tal["age"], tal["fate"], tal["heat"], tal["hsum"], tal["diag"], snap], device=d)
        wp.synchronize_device(d)
        el = monotonic()-ts
        wall += el
        nl += 1
        if launches is not None:
            nt = launches[nl % len(launches)]
        else:
            nt = int(min(max(nt*target/max(el, 1e-3), 8), 1 << 16))
    out = {k: v.numpy() for k, v in tal.items()}
    out.update(y=st["yh"].numpy(), k=st["kh"].numpy(), yl=st["yl"].numpy(), y0=y0, k0=k0, eps0=eps0,
               gid=gid, snap=snap.numpy(), wall=wall, launches=nl, total=monotonic()-t0, N=N, dt=dt,
               horizon=horizon, m=m, cut=cut)
    return out


def res_run(dev, groups, npg, T, check, *, ticks=16, kicks=1, eps=None, window=None, target=.15):
    """Resolved walker (G1, G5) from the same births at b, outbound."""
    d, a, g = dev.device, dev.a, dev.geom
    N = len(groups)*npg
    gid = np.repeat(np.asarray(groups, np.int32), npg)
    loc = np.tile(np.arange(npg, dtype=np.int32), len(groups))
    i32 = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=d)
    st = {k: wp.zeros(N, dtype=float, device=d) for k in ("yh", "yl", "kh", "kl", "e0")}
    init_eps = wp.array(np.asarray(eps if eps is not None else np.zeros(N), np.float32), dtype=float, device=d)
    pl, pi = i32(loc), i32([stream(P_INIT, x) for x in gid])
    wp.launch(KK.init_avg, dim=N, inputs=[2 if eps is not None else dev.c.get("kind", 0), npg,
                                          float(math.radians(dev.c.get("sig_deg", 0.))), float(H.theta_of_eps(19.)),
                                          init_eps, pl, pi, st["yh"], st["yl"], st["kh"], st["kl"], st["e0"]], device=d)
    y = st["yh"].numpy()
    k = st["kh"].numpy()
    b = g.b_face
    Ub = np.float32(g.r[b])*k+np.float32(g.phi[b])
    wpar = np.sqrt(np.maximum(y-Ub, 0)).astype(np.float32)
    fine = 32
    m = fine//ticks
    dth = g.L/ticks/2
    h = 2*dth/H.VSTAR/H.TAU_D
    nmax = int(math.ceil(T*H.VSTAR/(2*dth)))
    pa, pb = window if window is not None else dev.win["p05"]
    cell, pos = i32(np.full(N, b)), wp.zeros(N, dtype=float, device=d)
    wv = wp.array(wpar, dtype=float, device=d)
    dirn, tick, alive = i32(np.ones(N)), wp.zeros(N, dtype=int, device=d), i32(np.ones(N))
    out = wp.zeros((8, N), dtype=wp.float64, device=d)
    banded = wp.zeros(N, dtype=int, device=d)
    o = out.numpy()
    o[3] = -1
    out = wp.array(o, dtype=wp.float64, device=d)
    pn = i32([stream(P_RES, x) for x in gid])
    nt, wall = 64, 0.
    while True:
        idx = np.nonzero(alive.numpy())[0].astype(np.int32)
        if len(idx) == 0:
            break
        check()
        ts = monotonic()
        wp.launch(KK.res_walk, dim=len(idx), inputs=[
            i32(idx), nt, nmax, float(dth), float(h), m, 7, float(1/math.sqrt(m)), kicks,
            a["gz"], a["gr"], a["gp"], a["gbin"], a["nf"], a["pface"], float(g.r_x), float(g.phi_x), float(pa),
            float(pb), a["fp"], a["ftr"], a["tab"], a["etab"], a["ne"], a["wA"], a["wC"], a["hA"], a["hC"], a["dsf"],
            a["qsf"], a["dzf"], a["nzf"], a["smode"], a["ws"],
            pl, pn, st["yh"], st["yl"], st["kh"], st["kl"], cell, pos, wv, dirn, tick, alive, out, banded], device=d)
        wp.synchronize_device(d)
        el = monotonic()-ts
        wall += el
        nt = int(min(max(nt*target/max(el, 1e-3), 8), 1 << 16))
    return dict(out=out.numpy(), y=st["yh"].numpy(), k=st["kh"].numpy(), y0=y, k0=k, eps0=st["e0"].numpy(),
                wall=wall, tick_s=2*dth/H.VSTAR, nmax=nmax, N=N)


# ---------------------------------------------------------------- statistics

def gstats(x, gid):
    """Mean, group SE, ESS and top-ten share of a per-history quantity."""
    x = np.asarray(x, float)
    groups = np.unique(gid)
    gm = np.array([x[gid == g].mean() for g in groups])
    se = float(gm.std(ddof=1)/math.sqrt(len(gm))) if len(gm) > 1 else float(x.std(ddof=1)/math.sqrt(len(x)))
    s, s2 = x.sum(), (x*x).sum()
    top = np.sort(x)[::-1][:10].sum()
    return dict(mean=float(x.mean()), se=se, groups=len(groups), ess=float(s*s/s2) if s2 > 0 else 0.,
                top10=float(top/s) if s != 0 else 0., largest_group=float(gm.max()/gm.sum()) if gm.sum() else 0.)


def least_s(age, f0, need=TAU_NEED):
    """Least pump rejection s whose reweighted peak residence meets need (age tally of R_p05 at s = inf)."""
    A0, A1 = age[0::2], age[1::2]
    tb = np.where(A0 > 0, A1/np.where(A0 > 0, A0, 1), 0)
    tau = lambda s: float(np.sum(A0*np.exp(-100*tb/s)))/f0
    if tau(1e12) < need:
        return None, tau
    lo, hi = 0., 12.
    for _ in range(100):
        mid = .5*(lo+hi)
        lo, hi = (lo, mid) if tau(10**mid) >= need else (mid, hi)
    return 10**hi, tau


# ---------------------------------------------------------------- case summary

def summarise(r, dev, tmpl, vols, stations):
    g = dev.geom
    nb = g.nbins
    gid = r["gid"]
    names = [n for n, _, _ in H.SLICES]
    out = dict(N=int(r["N"]), dt_us=r["dt"]*1e6, horizon_s=r["horizon"], wall_s=r["wall"], launches=r["launches"])
    res = r["res"]
    stat = {}
    for si, s in enumerate(("inf", "30", "1")):
        row = {}
        tot = gstats(res[(nb+KK.NSL)*3+si], gid)
        row["R_total_s"] = tot
        for w, n in enumerate(names):
            x = gstats(res[(nb+w)*3+si], gid)
            f0 = tmpl["f"][n]
            tau = x["mean"]/f0
            row[n] = dict(R=x, f0=f0, tau=tau, tau_se=x["se"]/f0, I_A=H.Q_TEMPLATE/tau if tau > 0 else None,
                          P_MW=35.9/tau if tau > 0 else None)
        # stations: one normalisation
        for st, n in (("b", "b05"), ("p", "p05")):
            R = row[n]["R"]["mean"]
            nreq = stations[st]["n_req"]
            I = H.E_CH*vols[n]*nreq*H.N0/R if R > 0 else math.inf
            row[f"I_req_{st}_A"] = I
            row[f"I_req_{st}_rel_se"] = row[n]["R"]["se"]/R if R > 0 else None
            row[f"P_req_{st}_MW"] = .475*I
        Ib, Ip = row["I_req_b_A"], row["I_req_p_A"]
        row["intersect_10pct"] = bool(max(.9*Ib, .9*Ip) <= min(1.1*Ib, 1.1*Ip))
        row["Ib_over_Ip"] = Ib/Ip if Ip > 0 else None
        # residual at the template current fitted to p
        row["bins_R"] = [float(res[b*3+si].mean()) for b in range(nb)]
        row["bins_identity"] = float(abs(sum(row["bins_R"])-tot["mean"])/max(tot["mean"], 1e-300))
        stat[s] = row
    out["scenarios"] = stat
    # least s
    age = r["age"].mean(axis=1)
    p_age = age[:KK.NAGE*2]
    sl, tau_fn = least_s(p_age, tmpl["f"]["p05"])
    out["least_s"] = sl
    out["reweight_check"] = {s: dict(reweighted=tau_fn(float(s)), exact=stat[s]["p05"]["tau"]) for s in ("30", "1")}
    out["reweight_check"]["inf"] = dict(reweighted=tau_fn(1e30), exact=stat["inf"]["p05"]["tau"])
    edges = 1e-4*10**(np.arange(KK.NAGE)/12.)
    out["age_p05"] = dict(edges_lo_s=[0.]+edges[:-1].tolist(), R=p_age[0::2].tolist())
    b_age = age[KK.NAGE*2:KK.NAGE*4]
    out["tau_restricted"] = {f"{T:g}": dict(p05=float(p_age[0:2*(a+1):2].sum())/tmpl["f"]["p05"],
                                            b10=float(b_age[0:2*(a+1):2].sum())/tmpl["f"]["b10"])
                             for T, a in ((.1, 36), (1., 48), (10., 60)) if T <= r["horizon"]+1e-9}
    out["cut"] = r.get("cut")
    # fates
    fate = r["fate"]
    fn = ("outer", "choke", "both", "disconnected", "pumped", "cx", "handoff", "live", "fatal")
    fr = {}
    for si, s in enumerate(("inf", "30", "1")):
        fr[s] = {n: dict(P=float(fate[(f*3+si)*2].mean()),
                         W_keV=float(fate[(f*3+si)*2+1].sum()/max(fate[(f*3+si)*2].sum(), 1e-300)))
                 for f, n in enumerate(fn)}
        fr[s]["sum"] = float(sum(fate[(f*3+si)*2] for f in range(KK.NFATE)).max())
        fr[s]["sum_min"] = float(sum(fate[(f*3+si)*2] for f in range(KK.NFATE)).min())
    out["fates"] = fr
    # heat: receiver x zone, % of 475 keV injection
    heat = r["heat"].mean(axis=1)
    rec = ("D", "T", "e_conn", "e_warm", "e_hot", "self")
    zon = ("T_b", "b_p", "p_turn", "zone_p", "zone_b")
    out["heat_pct"] = {s: {rn: {zn: 100*float(heat[(j*KK.NZONE+zi)*2+si])/H.E_INJ for zi, zn in enumerate(zon)}
                           for j, rn in enumerate(rec)} for si, s in enumerate(("inf", "30"))}
    hs = r["hsum"]
    wsum = [sum(fate[(f*3+si)*2+1] for f in range(KK.NFATE)) for si in range(3)]
    led = [H.W_S-hs[si]-wsum[si] for si in range(3)]
    out["ledger"] = dict(worst_abs_keV=[float(np.abs(x).max()) for x in led],
                         signed_mean_rel=[float(x.mean()/H.W_S) for x in led])
    dlt = hs[0]-hs[3]
    corr = hs[5]
    out["finite_step"] = dict(path_minus_gen=float(dlt.mean()), se=float(dlt.std(ddof=1)/math.sqrt(len(dlt))),
                              predicted=float(corr.mean()), heat_path_pct=100*float(hs[0].mean())/H.E_INJ,
                              heat_gen_pct=100*float(hs[3].mean())/H.E_INJ)
    # survival (s = inf; s = 30 multiplies by exp(-100 t/30) when no CX)
    dg = r["diag"]
    tf = dg[KK.D_TF]
    live = fate[(KK.F_LIVE*3)*2] > 0
    out["survival_inf"] = {f"{t:g}": float(np.mean((tf > t) | (live & (tf >= t)))) for t in SURV_T
                           if t <= r["horizon"]}
    out["physical_mean_restricted_s"] = gstats(np.minimum(tf, r["horizon"]), gid)
    out["S_live"] = {s: float(fate[(KK.F_LIVE*3+si)*2].mean()) for si, s in enumerate(("inf", "30", "1"))}
    out["censor_tau_p_add_max_s"] = {s: out["S_live"][s]*float(s)/100/tmpl["f"]["p05"] for s in ("30", "1")}
    n_k = dg[KK.D_KICKS].sum()
    out["kicks"] = float(n_k)
    out["kick_rate_per_s"] = float(n_k/max(r["wall"], 1e-9))
    out["steps"] = float(dg[KK.D_STEPS].sum())
    out["diag"] = dict(max_F_dev=float(dg[KK.D_FDEV].max()), k_negative=float(dg[KK.D_FNEG].sum()),
                       sampler_miss=float(dg[KK.D_SAMP].sum()), fatal=float((dg[KK.D_FATAL] > 0).sum()),
                       max_u=float(dg[KK.D_MAXU].max()),
                       inband_s=float(dg[KK.D_INBAND].mean()), eps_neg_s=float(dg[KK.D_NEG].mean()),
                       p_connected_s=float(dg[KK.D_PCON].mean()),
                       band_exit_mean_s=float(np.where(dg[KK.D_BAND1] > 0, dg[KK.D_BAND1], tf).mean()),
                       band_exit_median_s=float(np.median(np.where(dg[KK.D_BAND1] > 0, dg[KK.D_BAND1], tf))))
    W = dg[KK.D_WF]
    E = dg[KK.D_EF]
    out["final_state"] = dict(W_mean=float(W.mean()), W_q=np.percentile(W, [10, 50, 90]).tolist(),
                              eps_q=np.percentile(E, [10, 50, 90]).tolist(),
                              outer_eps_q=(np.percentile(E[fate[(KK.F_OUTER*3)*2] > 0], [10, 50, 90]).tolist()
                                           if np.any(fate[(KK.F_OUTER*3)*2] > 0) else None))
    out["pump_K_keV"] = dict(s30=float(dg[KK.D_KP1].sum()/max(fate[(KK.F_PUMP*3+1)*2].sum(), 1e-300)),
                             s1=float(dg[KK.D_KP2].sum()/max(fate[(KK.F_PUMP*3+2)*2].sum(), 1e-300)))
    return out


# ---------------------------------------------------------------- host gates (CPU slot)

def mode_host(args):
    t0 = monotonic()
    rep = {}
    ok = {}
    # G0 units and tables
    rep["tau_D"], rep["vstar"] = H.TAU_D, H.VSTAR
    ok["clock"] = abs(H.TAU_D/.0815-1) < .002 and abs(H.VSTAR/1.695e6-1) < .002
    tab = PP.tables()
    uu = np.array([.1, 1., 2., 4., 6.])
    mt = G.MASS["T"]/G.MASS["D"]
    dev = []
    idx = np.round(uu*H.RES).astype(int)
    for row, mr in ((0, 1.), (1, mt)):
        ref = H.triple(idx/H.RES, mr, 1.)            # table nodes nearest to u = .1, 1, 2, 4, 6
        dev.append(float(np.max(np.abs(tab[row][idx]/ref-1))))
    rep["table_vs_host_rel"] = dev
    ok["table"] = max(dev) < 2e-6
    qd = []
    for mr, th in ((1., 1.), (mt, 1.), (H.ME_MD, 1.), (H.ME_MD, .8), (H.ME_MD, .72)):
        for u in (.3, 1., 2., 3.85, 6., 12.):
            a = H.triple(u, mr, th)[0]
            b = H.triple_quad(u, mr, th)
            qd.append(float(np.max(np.abs(a/b-1))))
    rep["triple_vs_quad_rel"] = max(qd)
    ok["triple_quad"] = max(qd) < 1e-8
    zl = H.triple(1e-6, H.ME_MD, 1.)[0]
    q = math.sqrt(H.ME_MD)
    rep["small_speed"] = dict(C=float(zl[1]), B=float(zl[2]), expect=4*q/(3*math.sqrt(math.pi)))
    ok["small_speed"] = abs(zl[1]/rep["small_speed"]["expect"]-1) < 1e-6 and abs(zl[2]/zl[1]-1) < 1e-6
    ok["positive"] = bool(np.all(tab > 0) and np.all(H.electron_table(30.) > 0) and np.all(H.electron_table(24.) > 0))
    ftr, fpb = H.fuel_field()
    g = H.geometry()
    fpf = H.fpass()
    fpb2 = G.fpass_bins(g, fpf)
    rep["ftr_shape"] = list(ftr.shape)
    dfp = np.abs(fpb2-fpb)
    rep["fpass_bins_dev"] = dict(abs=float(dfp.max()), rel=float(np.max(dfp/np.maximum(np.abs(fpb), 1e-300))))
    ok["field"] = ftr.shape == (2, 32) and bool(np.all((dfp <= 1e-9) | (dfp <= 1e-5*np.abs(fpb))))
    nw = H.n_warm_faces(g)
    wc = H.warm_coef()
    rep["warm"] = dict(n_p=float(nw[g.p_face]), C0=float(nw[g.p_face]/H.N_T_WARM), n_b=float(nw[g.b_face]),
                       n_O=float(nw[-1]), C=wc["C"], C_nonrel=wc["C_nonrel"], rel_increase=wc["C"]/wc["C_nonrel"]-1)
    ok["warm"] = (abs(rep["warm"]["C0"]/.7983-1) < .005 and abs(nw[g.p_face]/.3056-1) < .005
                  and nw[g.b_face] < 1e-6 and nw[-1] < 1e-6)
    ncs = {}
    for te in (30., 24., 21.6):
        nc = H.n_conn_faces(g, te)
        ncs[te] = nc
        rep[f"n_conn_{te:g}"] = dict(b=float(nc[g.b_face]), p=float(nc[g.p_face]))
    nce = H.n_conn_faces(g, 30., endpoint_only=True)
    rep["n_conn_30_endpoint_p"] = float(nce[g.p_face])
    ok["n_conn"] = (abs(ncs[30.][g.b_face]/.03326-1) < .005 and abs(ncs[24.][g.b_face]/.0299-1) < .01
                    and abs(nce[g.p_face]/.02369-1) < .005)
    # RNG known answer and counter families
    wp.init()
    try:
        verify_rng("cpu")
        ok["rng_kat"] = True
    except Exception as e:                      # noqa: BLE001
        rep["rng_error"] = repr(e)
        ok["rng_kat"] = False
    fams = [stream(p, gg) for p in range(7) for gg in range(64)]
    ok["streams_disjoint"] = len(set(fams)) == len(fams) and min(fams) >= 3_040_000 and max(fams) < 3_050_000
    # G1 oracle
    win = H.windows_of(g)
    t32 = H.template(g, 32)
    t16 = H.template(g, 16)
    ta = H.template_analytic(32, 64)
    rep["template"] = dict(L_eff=t32["L_eff"], legs=t32["legs"], f=t32["f"], analytic_f=ta["f"],
                           analytic_L_eff=ta["L_eff"], analytic_legs=ta["legs"], n_p_analytic=ta["n_p"],
                           L_eff_16=t16["L_eff"], f_p05_16=t16["f"]["p05"])
    vols, _ = H.volumes(g)
    dens = {n: t32["f"][n]*H.N_TEMPLATE/(vols[n]*H.N0) for n in win}
    rep["template_density_n0"] = dens
    rep["volumes_m3"] = vols
    g2 = H.geometry("base", 2)
    t2 = H.template(g2, 32)
    rep["template_refine2"] = dict(L_eff=t2["L_eff"], f_p05=t2["f"]["p05"], f_b05=t2["f"]["b05"])
    ok["L_eff"] = abs(t32["L_eff"]/10.53-1) < .01 and all(abs(a/b-1) < .01 for a, b in
                                                         zip(t32["legs"], (4.73, 4.01, 1.80)))
    ok["slices_vs_analytic"] = all(abs(t32["f"][n]/ta["f"][n]-1) < .02 for n in ta["f"])
    ok["template_density"] = abs(dens["p05"]/.3335-1) < .02 and abs(dens["b05"]/.0264-1) < .02
    ok["nodes_16_32"] = abs(t16["L_eff"]/t32["L_eff"]-1) < .01 and abs(t16["f"]["p05"]/t32["f"]["p05"]-1) < .01
    ok["mesh_doubling"] = (abs(t2["L_eff"]/t32["L_eff"]-1) < .01 and abs(t2["f"]["p05"]/t32["f"]["p05"]-1) < .01)
    rep["mesh_doubling_shift"] = dict(L_eff=t2["L_eff"]/t32["L_eff"]-1, f_p05=t2["f"]["p05"]/t32["f"]["p05"]-1,
                                      f_b05=t2["f"]["b05"]/t32["f"]["b05"]-1)
    li, lo = H.slosh_integral("base", H.DZ_FINE), H.slosh_integral("base", H.DZ_FINE/2)
    n2a, n2b = H.slosh_n2_integral("base", H.DZ_FINE), H.slosh_n2_integral("base", H.DZ_FINE/2)
    rep["slosh"] = dict(L_eff_lookup=li, L_eff_lookup_half=lo, n2=n2a, n2_half=n2b,
                        L_eff_outer0=H.slosh_integral("outer0"))
    ok["slosh_lookup"] = abs(li/10.53-1) < .01 and abs(n2b/n2a-1) < .01
    # turns: face oracle vs analytic
    rows = []
    for e in (13., 16., 19., 22., 25.):
        y, k = H.yk_of_eps(e)
        zi, ci, zo, co, js, cl = H.turns(g, float(y), float(k))
        z1, z2, B1, B2, mu = V.turns(e)
        rows.append(dict(eps=e, z_in=zi, z_in_an=z1, z_out=zo, z_out_an=z2, B_in=B1, B_out=B2, closed=bool(cl)))
    rep["turns"] = rows
    ok["turns_closed"] = all(r["closed"] for r in rows)
    rep["turn_dz_max_m"] = max(max(abs(r["z_in"]-r["z_in_an"]), abs(r["z_out"]-r["z_out_an"])) for r in rows)
    ok["turn_B_ranges"] = (min(r["B_in"] for r in rows) > 7.6 and max(r["B_in"] for r in rows) < 8.1 and
                           min(r["B_out"] for r in rows) > 4.35 and max(r["B_out"] for r in rows) < 4.75)
    sad = {}
    for e in (32.0, 32.7):
        y, k = H.yk_of_eps(e)
        sad[f"{e:g}"] = bool(H.turns(g, float(y), float(k))[5])
    rep["saddle_classify"] = sad
    ok["saddle"] = sad["32"] and not sad["32.7"]
    go = H.geometry("outer0")
    es = None
    for e in np.arange(40., 70., .05):
        y, k = H.yk_of_eps(e)
        if not H.turns(go, float(y), float(k))[5]:
            es = float(e)
            break
    rep["outer0_saddle_eps"] = es
    st = {}
    for te in (30., 24., 21.6):
        sd = H.station_densities(g, te, ftr)
        st[f"{te:g}"] = sd
    rep["stations"] = st
    rep["g2_ref"] = {f"{te:g}": H.g2_reference(te) for te in (30., 24.)}
    rep["g3_ref"] = H.g3_reference()
    rep["wall_s"] = monotonic()-t0
    ok = {k: bool(v) for k, v in ok.items()}
    doc = save("host_gates.json", dict(ok=ok, all_ok=all(ok.values()), report=rep, identity=code_identity()))
    print(json.dumps(dict(ok=ok, all_ok=doc["all_ok"]), indent=1))
    print(json.dumps(doc["report"], indent=1)[:9000])
    return 0 if doc["all_ok"] else 3


# ---------------------------------------------------------------- device gates

def g1_device(device, check, scale=1.):
    """Kick-free averaged walker: bitwise invariants and device residence fractions against the FP64 oracle;
    phase sampler per leg; resolved walker leg times; near-saddle classification."""
    c = dict(te=30.)
    dv = Dev(c, device)
    g = dv.geom
    eps = np.array([13., 16., 19., 22., 25.])
    npg = int(4096*scale)
    rep, ok = {}, {}
    # (a) kick-free: invariants bitwise, residence fractions vs oracle
    E = np.repeat(eps, npg)
    r = run_avg(dv, [0], len(E), 1e-4, .01, check, kicks=0, eps=E)
    rep["bitwise_yk"] = bool(np.array_equal(r["y"], r["y0"]) and np.array_equal(r["k"], r["k0"]))
    rep["fates_nonlive"] = float(sum(r["fate"][(f*3)*2].sum() for f in range(KK.NFATE) if f != KK.F_LIVE))
    nb = g.nbins
    dev_w, dev_leg = [], []
    names = [n for n, _, _ in H.SLICES]
    for j, e in enumerate(eps):
        sl = slice(j*npg, (j+1)*npg)
        y, k = H.yk_of_eps(e)
        o = H.orbit_times(g, float(np.float32(y)), float(np.float32(k)), dv.win)
        tot = r["res"][(nb+KK.NSL)*3, sl].mean()
        for w, n in enumerate(names):
            fd = r["res"][(nb+w)*3, sl].mean()/tot
            fo = o["windows"][n]/o["D"]
            dev_w.append(abs(fd/fo-1))
        cnt = r["diag"][[KK.D_L0, KK.D_L1, KK.D_L2], sl].sum(axis=1)
        n = cnt.sum()
        for L, cc in zip(o["legs"], cnt):
            p = L/o["D"]
            dev_leg.append(abs(cc-n*p)/math.sqrt(n*p*(1-p)))
    rep["res_frac_rel_max"] = float(max(dev_w))
    rep["phase_leg_z_max"] = float(max(dev_leg))
    rep["phase_samples_per_eps"] = float(r["diag"][[KK.D_L0, KK.D_L1, KK.D_L2], :npg].sum())
    rep["bins_identity"] = float(np.max(np.abs(sum(r["res"][b*3] for b in range(nb))-r["res"][(nb+KK.NSL)*3]) /
                                        r["res"][(nb+KK.NSL)*3]))
    ok["bitwise"] = rep["bitwise_yk"] and rep["fates_nonlive"] == 0
    ok["device_vs_fp64"] = rep["res_frac_rel_max"] < 1e-3
    ok["phase_legs"] = rep["phase_leg_z_max"] < 4
    ok["bins_identity"] = rep["bins_identity"] < 1e-5
    # (b) resolved walker, kicks off: per-leg times over ~2000 bounces
    zb, zp, zO = g.z[g.b_face], g.z[g.p_face], g.z[-1]
    legs_dev = []
    bitwise = True
    for j, e in enumerate(eps):
        y, k = H.yk_of_eps(e)
        o = H.orbit_times(g, float(np.float32(y)), float(np.float32(k)), dv.win)
        T = 2000*2*o["D"]/H.VSTAR
        fr = []
        for lw in ((g.z[0], zb), (zb, zp), (zp, zO)):
            rr = res_run(dv, [0], 1, T, check, kicks=0, eps=np.array([e]), window=lw)
            if not (rr["out"][0, 0] == 3 and rr["y"][0] == rr["y0"][0] and rr["k"][0] == rr["k0"][0]):
                bitwise = False
            elapsed = rr["out"][1, 0]
            fr.append(rr["out"][2, 0]/elapsed)
        for f, L in zip(fr, o["legs"]):
            legs_dev.append(abs(f/(L/o["D"])-1))
    rep["resolved_leg_rel_max"] = float(max(legs_dev))
    rep["resolved_bitwise_no_exit"] = bitwise
    ok["resolved_legs"] = rep["resolved_leg_rel_max"] < .005 and bitwise
    # (c) near the saddle: prompt classification on the device against the face oracle
    E2 = np.array([31.5, 32.0, 32.3, 32.5, 32.7, 33.5], np.float32)
    r2 = run_avg(dv, [0], len(E2), 1e-4, 1e-4, check, kicks=0, eps=E2)
    dev_open = [bool(r2["fate"][(KK.F_LIVE*3)*2, i] == 0) for i in range(len(E2))]
    host_open = [not H.turns(g, float(np.float32(H.yk_of_eps(e)[0])), float(np.float32(H.yk_of_eps(e)[1])))[5]
                 for e in E2]
    rep["saddle_dev_open"], rep["saddle_host_open"] = dev_open, host_open
    ok["saddle_device"] = dev_open == host_open
    return dict(ok=ok, all_ok=all(ok.values()), report=rep)


def g2_device(device, check, scale=1.):
    rep, ok = {}, {}
    n = int(16384*scale)
    for te in (30., 24.):
        ref = H.g2_reference(te)
        u0 = math.sqrt(H.E_INJ/H.T0)
        row = {}
        for half in (1, 2):
            h = 1/(ref["a0"]*1024*half)
            nst = 512*half
            for drag in (0, 1):
                v = wp.array(np.tile([0., 0., u0], (n, 1)).astype(np.float32), dtype=wp.vec3, device=device)
                wp.launch(KK.g2_ou, dim=n, inputs=[v, float(ref["a0"]), float(ref["c0"]), float(h), nst, 2//half,
                                                   stream(P_G2, int(te)), 0, drag], device=device)
                vv = v.numpy().astype(float)
                K = H.T0*(vv**2).sum(axis=1)
                row[f"K_half_{half}_{'drag' if drag else 'ou'}"] = (float(K.mean()), float(K.std(ddof=1)/math.sqrt(n)))
        km, se = row["K_half_2_ou"]
        k1 = row["K_half_1_ou"][0]
        ts_fit = 2*(ref["t_s"]/2)/math.log((H.E_INJ-ref["K_eq"])/(km-ref["K_eq"]))
        row["t_s_fit"] = ts_fit
        row["ref"] = ref
        # first passage with the full triple at n_e = n0
        etab = wp.array(H.electron_table(te), dtype=wp.vec3, device=device)
        fpt = {}
        for half in (1, 2):
            dt = ref["t_s"]/1024/half
            v = wp.array(np.tile([0., 0., u0], (n, 1)).astype(np.float32), dtype=wp.vec3, device=device)
            tout = wp.zeros(n, dtype=int, device=device)
            wp.launch(KK.g2_fpt, dim=n, inputs=[v, etab, float(dt/H.TAU_D), 1024*half*8, 2//half,
                                                stream(P_G2, 100+int(te)), 0, tout], device=device)
            ns = tout.numpy()
            fpt[half] = (float(ns[ns >= 0].mean()*dt), float(ns[ns >= 0].std(ddof=1)*dt/math.sqrt(max((ns >= 0).sum(), 2))),
                         int((ns < 0).sum()))
        row["fpt"] = {str(k): v for k, v in fpt.items()}
        fm, fs, miss = fpt[2]
        okk = dict(t_s=abs(ts_fit/ref["t_s"]-1) < .01, K_half=abs(km/ref["K_half"]-1) < .01 and
                   abs(km-ref["K_half"]) < 4*se+abs(km-k1),
                   step=abs(km/k1-1) < .005,
                   drag=abs(row["K_half_2_drag"][0]/ref["drag_only_half"]-1) < .01,
                   fpt=abs(fm/ref["fpt_90"]-1) < .03 and abs(fm-ref["fpt_90"]) < 4*fs+abs(fm-fpt[1][0])+.03*fm
                   and miss == 0 and abs(fm/fpt[1][0]-1) < .01)
        rep[f"{te:g}"] = row
        for k, v in okk.items():
            ok[f"{k}_{te:g}"] = bool(v)
        check()
    return dict(ok=ok, all_ok=all(ok.values()), report=rep)


def g3_device(device, check, scale=1.):
    ref = H.g3_reference()
    n = int(16384*scale)
    nu = .010
    u = math.sqrt(H.E_INJ/H.T0)
    rows = {}
    for dtus, m in ((4., 16), (1., 4), (.25, 1)):
        dt = dtus*1e-6
        tout = wp.zeros(n, dtype=int, device=device)
        edge = wp.zeros(n, dtype=int, device=device)
        wp.launch(KK.g3_pitch, dim=n, inputs=[float(u), float(math.sqrt(nu*dt)), m, float(ref["xi1"]),
                                              float(ref["xi2"]), float(ref["xi0"]), int(.2/dt), stream(P_G3, 0), 9,
                                              float(1/math.sqrt(m)), tout, edge], device=device)
        ns, ed = tout.numpy(), edge.numpy()
        rows[dtus] = dict(t=float(ns.mean()*dt), se=float(ns.std(ddof=1)*dt/math.sqrt(n)), p_up=float(ed.mean()),
                          miss=int((ns < 0).sum()))
        check()
    t0 = 2*rows[.25]["t"]-rows[1.]["t"]
    t1 = 2*rows[1.]["t"]-rows[4.]["t"]
    se0 = math.sqrt(4*rows[.25]["se"]**2+rows[1.]["se"]**2)
    ok = dict(limit=abs(t0/ref["t_mean"]-1) < .03 or abs(t0-ref["t_mean"]) < 4*se0,
              successive=abs(t0/t1-1) < .03, p_upper=abs(rows[.25]["p_up"]-ref["p_upper"]) < .015,
              no_miss=all(r["miss"] == 0 for r in rows.values()))
    return dict(ok=ok, all_ok=all(ok.values()), report=dict(ref=ref, rows={str(k): v for k, v in rows.items()},
                                                            t_extrap=t0, t_extrap_coarse=t1, se=se0))


def g4_device(device, check, scale=1.):
    rep, ok = {}, {}
    c = dict(te=24.)
    dv = Dev(c, device)
    g = dv.geom
    nb = g.nbins
    E = np.full(256, 19., np.float32)
    # (a) pump-only closed orbit at s = 30 and 1, one and three lifetimes, plus split restart via launch sizes
    errs = []
    for si, s in ((1, 30.), (2, 1.)):
        for nlife in (1, 3):
            T = nlife*s/100
            r = run_avg(dv, [0], len(E), 1e-4, T, check, kicks=0, eps=E)
            S = r["fate"][(KK.F_LIVE*3+si)*2].mean()
            R = r["res"][(nb+KK.NSL)*3+si].mean()
            Rinf = r["res"][(nb+KK.NSL)*3].mean()
            errs += [abs(S/math.exp(-100*T/s)-1), abs(R/((1-math.exp(-100*T/s))*s/100)-1), abs(Rinf/T-1)]
    rep["pump_only_rel_max"] = float(max(errs))
    ok["pump_only"] = rep["pump_only_rel_max"] < 1e-5
    # (b) constant synthetic CX: branching fractions; fates + live = 1 per path
    dv2 = Dev(dict(te=24., const_cx=50.), device)
    r = run_avg(dv2, [0], len(E), 1e-4, .05, check, kicks=0, eps=E)
    pm = r["fate"][(KK.F_PUMP*3+2)*2].mean()
    cm = r["fate"][(KK.F_CX*3+2)*2].mean()
    rep["branching_pump_cx"] = [float(pm/(pm+cm)), 100/150]
    tot = sum(r["fate"][(f*3+2)*2] for f in range(KK.NFATE))
    rep["prob_sum_dev"] = float(np.abs(tot-1).max())
    ok["branching"] = abs(pm/(pm+cm)-2/3) < 1e-6
    ok["prob_sum"] = rep["prob_sum_dev"] < 1e-9
    # (c) full bath with kicks: ledger, finite-step correction, chunk-size determinism
    rk = []
    for launches in ([37], [256, 1, 1000]):
        rk.append(run_avg(dv, [0], 256, 1e-4, .3, check, launches=launches, nt0=launches[0]))
    rep["chunk_bitwise"] = bool(np.array_equal(rk[0]["y"], rk[1]["y"]) and np.array_equal(rk[0]["k"], rk[1]["k"]) and
                                np.array_equal(rk[0]["fate"], rk[1]["fate"]))
    ok["chunk_bitwise"] = rep["chunk_bitwise"]
    r = run_avg(dv, [1, 2], 512, 1e-4, .3, check)
    hs, fate = r["hsum"], r["fate"]
    led = []
    for si in range(3):
        wsum = sum(fate[(f*3+si)*2+1] for f in range(KK.NFATE))
        led.append(H.W_S-hs[si]-wsum)
    rep["ledger_worst_keV"] = [float(np.abs(x).max()) for x in led]
    rep["ledger_signed_rel"] = [float(x.mean()/H.W_S) for x in led]
    ok["ledger"] = max(rep["ledger_worst_keV"]) < 1e-4*H.E_INJ and max(abs(x) for x in rep["ledger_signed_rel"]) < 1e-6
    dlt = hs[0]-hs[3]
    rep["finite_step"] = dict(diff=float(dlt.mean()), se=float(dlt.std(ddof=1)/math.sqrt(len(dlt))),
                              predicted=float(hs[5].mean()))
    ok["finite_step"] = abs(rep["finite_step"]["diff"]-rep["finite_step"]["predicted"]) < \
        4*rep["finite_step"]["se"]+1e-3*H.E_INJ
    rep["bins_identity"] = float(np.max(np.abs(sum(r["res"][b*3] for b in range(nb))-r["res"][(nb+KK.NSL)*3]) /
                                        np.maximum(r["res"][(nb+KK.NSL)*3], 1e-300)))
    ok["bins_identity"] = rep["bins_identity"] < 1e-5
    rep["max_F_dev"] = float(r["diag"][KK.D_FDEV].max())
    rep["fatal"] = float((r["diag"][KK.D_FATAL] > 0).sum())
    ok["no_fatal"] = rep["fatal"] == 0 and r["diag"][KK.D_SAMP].sum() == 0
    return dict(ok=ok, all_ok=all(ok.values()), report=rep)


def g5_device(device, check, scale=1., te=24.):
    """Resolved vs averaged on the same births, same baths."""
    dv = Dev(dict(te=te), device)
    rep, ok = {}, {}
    plan = [(2.5e-4, int(4096*scale), ((12.5e-6, 1), (6.25e-6, 1))),
            (1e-3, int(4096*scale), ((25e-6, 1), (12.5e-6, 1))),
            (1e-2, int(2048*scale), ((1e-4, 0), (5e-5, 0)))]
    for T, n, steps in plan:
        rr = res_run(dv, [900], n, T, check)
        o = rr["out"]
        Wr = o[5]
        Er = o[6]
        out_r = float((o[0] == 2).mean())
        ch_r = float((o[0] == 1).mean())
        pr = o[2]/H.VSTAR
        row = dict(N=n, resolved=dict(dW=float((Wr-H.W_S).mean()), dW_se=float(Wr.std(ddof=1)/math.sqrt(n)),
                                      deps=float((Er-rr["eps0"]).mean()), var_eps=float((Er-rr["eps0"]).var()),
                                      outer=out_r, choke=ch_r, R_p05=float(pr.mean()),
                                      R_p05_se=float(pr.std(ddof=1)/math.sqrt(n)), wall=rr["wall"],
                                      fatal=int((o[7] > 0).sum())))
        for dt, fid in steps:
            ra = run_avg(dv, [900], n, dt, T, check, fid=fid)
            dg, fate = ra["diag"], ra["fate"]
            Wa, Ea = dg[KK.D_WF], dg[KK.D_EF]
            nb = dv.geom.nbins
            pa = ra["res"][(nb+4)*3]
            row[f"avg_{dt*1e6:g}us"] = dict(
                dW=float((Wa-H.W_S).mean()), dW_se=float(Wa.std(ddof=1)/math.sqrt(n)),
                deps=float((Ea-ra["eps0"]).mean()), var_eps=float((Ea-ra["eps0"]).var()),
                outer=float((fate[(KK.F_OUTER*3)*2]+fate[(KK.F_BOTH*3)*2]).mean()),
                choke=float(fate[(KK.F_CHOKE*3)*2].mean()), R_p05=float(pa.mean()),
                R_p05_se=float(pa.std(ddof=1)/math.sqrt(n)), births_same=bool(np.array_equal(ra["eps0"], rr["eps0"])))
            check()
        fine = row[f"avg_{steps[-1][0]*1e6:g}us"]
        R = row["resolved"]
        cmp = dict(dW=abs(fine["dW"]-R["dW"]) < 4*math.hypot(fine["dW_se"], R["dW_se"])+.2,
                   var=abs(fine["var_eps"]/max(R["var_eps"], 1e-300)-1) < .10,
                   R_p=abs(fine["R_p05"]/max(R["R_p05"], 1e-300)-1) < .05,
                   outer=abs(fine["outer"]-R["outer"]) < .01, choke=abs(fine["choke"]-R["choke"]) < .01)
        row["pass"] = cmp
        rep[f"{T*1e3:g}ms"] = row
        for k, v in cmp.items():
            ok[f"{k}_{T*1e3:g}ms"] = bool(v)
    # 16 -> 32 ticks per L on a subset at 1 ms
    a16 = res_run(dv, [901], int(1024*scale), 1e-3, check, ticks=16)
    a32 = res_run(dv, [901], int(1024*scale), 1e-3, check, ticks=32)
    rep["ticks_16_32"] = dict(R_p05=[float(a16["out"][2].mean()), float(a32["out"][2].mean())],
                              var_eps=[float((a16["out"][6]-a16["eps0"]).var()), float((a32["out"][6]-a32["eps0"]).var())])
    return dict(ok=ok, all_ok=all(ok.values()), report=rep)


def g5_big(device, check, te=24., n_groups=8, npg=2048, T=1e-2):
    """G5 refinement for the 10 ms transmission mark: 16,384 fresh births (groups 910-917), resolved walker against
    the averaged walker at 100 / 50 / 25 us on the same births; independent noise streams, binomial SEs."""
    dv = Dev(dict(te=te), device)
    groups = list(range(910, 910+n_groups))
    n = n_groups*npg
    rr = res_run(dv, groups, npg, T, check)
    o = rr["out"]
    nb = dv.geom.nbins
    rows = dict(resolved=dict(outer=float((o[0] == 2).mean()), choke=float((o[0] == 1).mean()),
                              R_p05=float((o[2]/H.VSTAR).mean()), R_p05_se=float((o[2]/H.VSTAR).std(ddof=1)/math.sqrt(n)),
                              var_eps=float((o[6]-rr["eps0"]).var()), dW=float((o[5]-H.W_S).mean()),
                              dW_se=float(o[5].std(ddof=1)/math.sqrt(n)), fatal=int((o[7] > 0).sum()), wall=rr["wall"]))
    for dt in (1e-4, 5e-5, 2.5e-5):
        ra = run_avg(dv, groups, npg, dt, T, check)
        dg, fate = ra["diag"], ra["fate"]
        pa = ra["res"][(nb+4)*3]
        rows[f"avg_{dt*1e6:g}us"] = dict(
            outer=float((fate[(KK.F_OUTER*3)*2]+fate[(KK.F_BOTH*3)*2]).mean()),
            choke=float(fate[(KK.F_CHOKE*3)*2].mean()), R_p05=float(pa.mean()),
            R_p05_se=float(pa.std(ddof=1)/math.sqrt(n)), var_eps=float((dg[KK.D_EF]-ra["eps0"]).var()),
            dW=float((dg[KK.D_WF]-H.W_S).mean()), dW_se=float(dg[KK.D_WF].std(ddof=1)/math.sqrt(n)),
            births_same=bool(np.array_equal(ra["eps0"], rr["eps0"])), wall=ra["wall"])
        check()
    R = rows["resolved"]
    ok = {}
    for k, v in rows.items():
        if k == "resolved":
            continue
        se = math.sqrt(v["outer"]*(1-v["outer"])/n+R["outer"]*(1-R["outer"])/n)
        v["outer_diff"] = v["outer"]-R["outer"]
        v["outer_diff_se"] = se
    fine = rows["avg_25us"]
    ok["outer"] = abs(fine["outer_diff"]) < .01
    ok["outer_resolved_at_3se"] = 3*fine["outer_diff_se"] < .01
    ok["var"] = abs(fine["var_eps"]/R["var_eps"]-1) < .10
    ok["R_p"] = abs(fine["R_p05"]/R["R_p05"]-1) < .05
    ok["dW"] = abs(fine["dW"]-R["dW"]) < 4*math.hypot(fine["dW_se"], R["dW_se"])+.2
    return dict(ok=ok, all_ok=all(ok.values()), report=dict(N=n, T=T, te=te, rows=rows))


def mode_g5b(args):
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    wp.init()
    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError
    ts = monotonic()
    try:
        doc = g5_big(args.device, check)
    except InterruptedError:
        return 75
    doc["wall_s"] = monotonic()-ts
    doc["identity"] = code_identity()
    doc = save("g5b.json", doc)
    print(json.dumps(doc["ok"]), json.dumps(doc["report"], indent=1))
    return 0


# ---------------------------------------------------------------- production cases

def case_unit(name, c, groups, dt, horizon, device, check, ctx, deadline=None, npg=NPG, allot=None):
    dv = Dev(c, device)
    g = dv.geom
    gb = H.geometry("base", c.get("refine", 1))
    key = (c.get("refine", 1),)
    if key not in ctx:
        ctx[key] = dict(tmpl=H.template(gb, 32), vols=H.volumes(gb)[0])
    st = H.station_densities(gb, c["te"], H.fuel_field()[0], "base", c.get("refine", 1), fb=dv.fb)
    if allot is not None:                       # the wall allotment starts after host setup (baths, template)
        deadline = min(monotonic()+allot, deadline if deadline is not None else math.inf)
    r = run_avg(dv, groups, npg, dt, horizon, check, deadline=deadline)
    s = summarise(r, dv, ctx[key]["tmpl"], ctx[key]["vols"], st)
    s["case"] = dict(c, groups=list(map(int, groups)), dt=dt, horizon=horizon)
    s["stations"] = st
    nb = g.nbins
    s["paths"] = dict(gid=r["gid"].tolist(), t_f=r["diag"][KK.D_TF].tolist(),
                      **{f"R_{w}_{sn}": r["res"][(nb+wi)*3+si].tolist() for wi, w in ((1, "b05"), (4, "p05"))
                         for si, sn in enumerate(("inf", "30", "1"))})
    return s


def mode_gpu(args):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    device = args.device
    wp.init()
    sc = args.scale
    host = load("host_gates.json")
    if host is None or not host["all_ok"]:
        if not args.force:
            print("host gates missing or failed")
            return 3
    units = [("g1", 10), ("g2", 5), ("g3", 5), ("g4", 5), ("g5", 30), ("A_pilot", 20)]
    # (name, case, groups, dt, wall allotment s), in decision order: primary pair, 24 keV refinement, controls in
    # the chair's order, 30 keV refinement, hot-electron detail last
    ref = lambda te: [(f"B_{te:g}_50", dict(te=te), [0, 1, 2, 3], 5e-5, 50.),
                      (f"B_{te:g}_25", dict(te=te), [0, 1, 2, 3], 2.5e-5, 70.),
                      (f"B_{te:g}_50_faces2", dict(te=te, refine=2), [0, 1, 2, 3], 5e-5, 45.)]
    cg = [100, 101, 102, 103]
    B = ([(f"B_{te:g}_100", dict(te=te, keep_paths=True), list(range(16)), 1e-4, 200.) for te in (24., 30.)]
         + ref(24.)
         + [(n, c, cg, 1e-4, 35.) for n, c in (
             ("C_base", dict(te=24.)), ("C_noself", dict(te=24., smode=0)), ("C_shell", dict(te=24., smode=2)),
             ("C_outer0", dict(te=24., variant="outer0")), ("C_te21.6", dict(te=21.6)),
             ("C_spread05", dict(te=24., kind=1, sig_deg=.5)), ("C_cx1e14", dict(te=24., cx=1e14)))]
         + ref(30.)
         + [(n, c, cg, 1e-4, 30.) for n, c in (("C_hot0", dict(te=24., hot=0.)), ("C_hot2", dict(te=24., hot=2.)))])
    C = []
    keys = [u for u, _ in units]+[b[0] for b in B]
    pause = PauseRequest()
    rep = RunReporter(title="T-304 sloshing deuteron", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-304:{UNITS}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    t_start = monotonic()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    horizon = args.horizon
    ctx = {}
    try:
        gates = {"g1": g1_device, "g2": g2_device, "g3": g3_device, "g4": g4_device, "g5": g5_device}
        for u, _ in units:
            if load(f"{u}.json"):
                rep.unit_done("Units", u)
                continue
            rep.unit_started("Units", u)
            ts = monotonic()
            if u in gates:
                doc = gates[u](device, check, sc)
            else:
                doc = case_unit(u, dict(te=24.), list(range(950, 954)), 1e-4, min(horizon, .3), device, check, ctx,
                                npg=args.npg)
                doc["projected"] = dict(kick_rate=doc["kick_rate_per_s"])
            doc["wall_s"] = monotonic()-ts
            doc["identity"] = code_identity()
            doc = save(f"{u}.json", doc)
            rep.unit_done("Units", u)
            print(u, json.dumps(doc.get("ok", {})), f"{doc['wall_s']:.1f}s", flush=True)
            if u in ("g1", "g2", "g4") and not doc["all_ok"] and not args.force:
                print("blocking gate failed:", u)
                return 4
        for name, c, groups, dt, allot in B:
            if load(f"{name}.json"):
                rep.unit_done("Units", name)
                continue
            used = monotonic()-t_start+args.used
            if used > GPU_CAP:
                print("GPU cap reached before", name)
                save(f"{name}.json", dict(skipped=True, reason="20-minute cap", used_s=used))
                rep.unit_done("Units", name)
                continue
            rep.unit_started("Units", name)
            ts = monotonic()
            dl = t_start+GPU_CAP-args.used
            doc = case_unit(name, c, [int(x) for x in groups], dt, horizon, device, check, ctx, deadline=dl, allot=allot*args.allot,
                            npg=args.npg)
            doc["wall_s"] = monotonic()-ts
            doc["identity"] = code_identity()
            doc = save(f"{name}.json", doc)
            rep.unit_done("Units", name)
            sc_ = doc["scenarios"]
            print(name, f"tau_p {sc_['inf']['p05']['tau']:.4f}/{sc_['30']['p05']['tau']:.4f}/{sc_['1']['p05']['tau']:.5f}",
                  f"wall {doc['wall_s']:.1f}s rate {doc['kick_rate_per_s']:.3g}", flush=True)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    rep.close("finished", "")
    print("total GPU wall", monotonic()-t_start)
    return 0


def mode_smoke(args):
    wp.init()
    dev = "cpu"
    chk = lambda: None
    out = {}
    out["g1"] = g1_device(dev, chk, scale=1/256)
    out["g4"] = g4_device(dev, chk, scale=1/64)
    out["g2"] = g2_device(dev, chk, scale=1/64)
    out["g3"] = g3_device(dev, chk, scale=1/64)
    dv = Dev(dict(te=24.), dev)
    r = run_avg(dv, [0], 64, 1e-4, .02, chk)
    gb = H.geometry()
    st = H.station_densities(gb, 24., H.fuel_field()[0], fb=dv.fb)
    s = summarise(r, dv, H.template(gb, 32), H.volumes(gb)[0], st)
    out["case"] = dict(tau_p=s["scenarios"]["inf"]["p05"]["tau"], ledger=s["ledger"], fates=s["fates"]["inf"],
                       rate=s["kick_rate_per_s"])
    for v in ("outer0",):
        dv = Dev(dict(te=24., variant=v, smode=2), dev)
        r = run_avg(dv, [0], 32, 1e-4, .01, chk)
        out[v] = float(r["res"][(dv.geom.nbins+4)*3].mean())
    rr = res_run(Dev(dict(te=24.), dev), [0], 16, 1e-4, chk)
    out["res_walk"] = dict(wall=rr["wall"], fates=rr["out"][0].tolist())
    print(json.dumps(out, indent=1, default=lambda x: x if not isinstance(x, np.generic) else x.item())[:8000])
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("host", "smoke", "gpu", "score", "g5b"))
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--scale", type=float, default=1.)
    ap.add_argument("--horizon", type=float, default=10.)
    ap.add_argument("--used", type=float, default=0., help="GPU seconds already used by earlier attempts")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--npg", type=int, default=NPG, help="paths per group (dry runs only)")
    ap.add_argument("--allot", type=float, default=1., help="multiplier on unit wall allotments (dry runs only)")
    ap.add_argument("--units", default=None, help="units folder for a dry run (default logs/t304/units)")
    a = ap.parse_args()
    if a.units:
        global UNITS, BACKUP, OUT
        UNITS = Path(a.units)
        BACKUP = UNITS/"mirror"
        OUT = UNITS/"t304_sloshing.json"
    if a.mode == "host":
        return mode_host(a)
    if a.mode == "smoke":
        return mode_smoke(a)
    if a.mode == "g5b":
        return mode_g5b(a)
    if a.mode == "gpu":
        return mode_gpu(a)
    import t304_score
    t304_score.S.UNITS, t304_score.S.BACKUP, t304_score.S.OUT = UNITS, BACKUP, OUT
    return t304_score.main()


if __name__ == "__main__":
    sys.exit(main())
