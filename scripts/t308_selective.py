"""T-308: can a pump that removes only the sloshing ions that no longer reach the peak hold both the dip and the peak
charge with one beam current, and at what beam power?

Same physics as T-304 (sealed: t304_host, t304_kernel, t304_sloshing are imported, never edited). The pump hazard
selects on the turning point: lambda_low on closed orbits whose outer turn falls short of the peak (eps < eps_c),
zero on orbits that reach it. The hazard depends only on the path's own (W, mu) history, so every (eps_c, lambda_low)
is a survival weight on one set of trajectories per profile (scripts/t308_kernel.py sel_walk). Scenario 0 is the
unpumped walk, scenario 1 T-304's uniform s = 30 law (the regression reproduces T-304's C_base unit bit for bit).

Modes (every start through scripts/launch.py, Rule W):
  smoke       CPU slot, Warp CPU: toy sizes; sel_walk against the sealed avg_walk per path, identities
  regression  GPU slot, short: T-304 C_base (te 24, groups 100-103 x 512, 100 us, 10 s) on T-304's streams;
              per-path t_f, R_b05 and R_p05 (s = inf, 30) must equal logs/t304/units/C_base.json exactly
  gpu         GPU slot, detached: production units on the T-308 stream block, 15-minute cap including the
              regression's minutes (--used), units checkpointed under logs/t308/units and the D mirror
  score       findings/t308_selective.json from the units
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
import t304_host as H
import t304_kernel as KK
import t304_sloshing as S
import t308_kernel as K8

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t308_kernel.py"]+S.CODE
CACHE = ROOT/"logs/t308"
UNITS = CACHE/"units"
BACKUP = MIRROR/"t308"
OUT = ROOT/"findings/t308_selective.json"
T304_UNITS = ROOT/"logs/t304/units"

STREAM0 = 3_080_000                 # T-308 block 3,080,000-3,089,999 (T-305 three-face below 3.07M)
GPU_CAP = 15*60.
NPG = 512
P_TARGET = S.P_TARGET               # 163.72 MW
TOL = .10                           # two stations within +-10%
FN = ("outer", "choke", "both", "disconnected", "pumped", "cx", "handoff", "live", "fatal")
REC = ("D", "T", "e_conn", "e_warm", "e_hot", "self")
ZON = ("T_b", "b_p", "p_turn", "zone_p", "zone_b")

LAM_E0 = (10., 20., 30., 50., 100., 200., 300., 1000., 3000.)
SCEN = ([("inf", -1e30, 0.), ("u30", 1e30, 100./30.)]
        + [(f"e0_l{x:g}", 0., x) for x in LAM_E0]
        + [(f"ep5_l{x:g}", 5., x) for x in (30., 100., 300.)]
        + [(f"em5_l{x:g}", -5., x) for x in (30., 100., 300.)])
NS = len(SCEN)


def stream(purpose, group):
    if not (0 <= purpose < 10 and 0 <= group < 1000):
        raise ValueError("stream word out of range")
    return STREAM0+1000*purpose+group


def code_identity():
    return {p.name: digest(p.read_bytes())[:16] for p in CODE+S.INPUTS}


def save(name, doc, arrays=None):
    doc = S.clean(doc)
    data = encode(doc)
    for base in (UNITS, BACKUP/"units"):
        p = base/name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
        if arrays is not None:
            np.savez_compressed(base/(Path(name).stem+".npz"), **arrays)
    return doc


def load(name):
    p = UNITS/name
    return json.loads(p.read_bytes()) if p.exists() else None


def load_paths(name):
    p = UNITS/(Path(name).stem+".npz")
    return dict(np.load(p)) if p.exists() else None


# ---------------------------------------------------------------- hazard factors (host, FP64)

def fdec_of(lam, dt):
    """exp(-lam dt), evaluated exactly as T-304 evaluated its s = 30 factor (np.exp on a length-3 vector)."""
    return float(np.exp(-np.array([0., lam, 100.])*dt)[1])


def fexp_of(lam, dt):
    return dt if lam == 0 else -math.expm1(-lam*dt)/lam


def hazard_arrays(scen, dt, device):
    f64 = lambda a: wp.array(np.asarray(a, np.float64), dtype=wp.float64, device=device)
    ecut = wp.array(np.asarray([e for _, e, _ in scen], np.float32), dtype=float, device=device)
    lo = [l for _, _, l in scen]
    return dict(ecut=ecut, llo=f64(lo), dlo=f64([fdec_of(l, dt) for l in lo]), xlo=f64([fexp_of(l, dt) for l in lo]),
                lhi=f64(np.zeros(len(scen))), dhi=f64([fdec_of(0., dt)]*len(scen)),
                xhi=f64([fexp_of(0., dt)]*len(scen)))


# ---------------------------------------------------------------- walker

class Clock:
    """Active GPU seconds. The launcher freezes this process while a short job holds the GPU; a launch whose wall
    time exceeds three times the median of the last 30 launches (and 1 s) counts only up to that bound."""

    def __init__(self):
        self.rounds, self.active, self.wall = [], 0., 0.

    def add(self, el):
        self.wall += el
        if len(self.rounds) >= 5:
            cap = max(3*float(np.median(self.rounds[-30:])), 1.)
            self.active += min(el, cap)
        else:
            self.active += el
        self.rounds.append(el)

    @property
    def frozen(self):
        return self.wall-self.active


def run_sel(dev, groups, npg, dt, horizon, check, scen=SCEN, *, block="t308", kicks=1, nt0=64, target=.15,
            launches=None, deadline=None, clock=None, limit=None):
    """deadline: monotonic wall time (smoke, regression); limit: active seconds on clock (production)."""
    d, a, c = dev.device, dev.a, dev.c
    ns = len(scen)
    g = dev.geom
    N = len(groups)*npg
    gid = np.repeat(np.asarray(groups, np.int32), npg)
    loc = np.tile(np.arange(npg, dtype=np.int32), len(groups))
    i32 = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=d)
    m = int(round(dt/S.FINE[0]))
    if m < 1 or abs(m*S.FINE[0]-dt) > 1e-12:
        raise ValueError("dt is not a multiple of the fine step")
    sf = S.stream if block == "t304" else stream
    st = {k: wp.zeros(N, dtype=float, device=d) for k in ("yh", "yl", "kh", "kl", "e0")}
    init_eps = wp.array(np.zeros(N, np.float32), dtype=float, device=d)
    pl, pi = i32(loc), i32([sf(S.P_INIT, x) for x in gid])
    wp.launch(KK.init_avg, dim=N, inputs=[c.get("kind", 0), npg, float(math.radians(c.get("sig_deg", 0.))),
                                          float(H.theta_of_eps(19.)), init_eps, pl, pi, st["yh"], st["yl"],
                                          st["kh"], st["kl"], st["e0"]], device=d)
    y0 = st["yh"].numpy().copy()
    k0 = st["kh"].numpy().copy()
    eps0 = st["e0"].numpy().astype(float)
    tt = wp.zeros(N, dtype=wp.float64, device=d)
    step = wp.zeros(N, dtype=int, device=d)
    sw = wp.array(np.ones((ns, N)), dtype=wp.float64, device=d)
    ex = wp.zeros((ns, N), dtype=wp.float64, device=d)
    alive = i32(np.ones(N))
    banded = wp.zeros(N, dtype=int, device=d)
    nrow = dict(res=(g.nbins+KK.NSL+1)*ns, age=3*KK.NAGE*2, fate=KK.NFATE*ns*2, heat=KK.NREC*KK.NZONE*ns,
                hsum=2*ns+1, kp=ns, tlow=ns, diag=KK.NDIAG)
    tal = {k: wp.zeros((n, N), dtype=wp.float64, device=d) for k, n in nrow.items()}
    hz = hazard_arrays(scen, dt, d)
    nmax = int(round(horizon/dt))
    pn, pp = i32([sf(S.P_NORM, x) for x in gid]), i32([sf(S.P_PHASE, x) for x in gid])
    pfid = 100+m
    nt, wall, act, nl, cut = nt0, 0., 0., 0, None
    t0 = monotonic()
    while True:
        idx = np.nonzero(alive.numpy())[0].astype(np.int32)
        if len(idx) == 0:
            break
        check()
        nm = nmax
        if (deadline is not None and monotonic() > deadline) or (limit is not None and clock.active > limit):
            nm, nt = 0, 1
            cut = dict(n=int(len(idx)), min_age_s=float(tt.numpy()[idx].min()))
        ts = monotonic()
        wp.launch(K8.sel_walk, dim=len(idx), inputs=[
            i32(idx), nt, nm, wp.float64(dt), float(dt/H.TAU_D), m, 0, pfid, float(1/math.sqrt(m)), kicks,
            a["gz"], a["gr"], a["gp"], a["gbin"], a["nf"], a["bface"], a["pface"], a["nb"], a["wa"], a["wb"],
            a["wc0"], a["wc1"], a["zb"], a["zp"],
            a["fp"], a["ftr"], a["tab"], a["etab"], a["ne"], a["wA"], a["wC"], a["hA"], a["hC"], a["dsf"], a["qsf"],
            a["dzf"], a["nzf"], a["smode"], a["ws"],
            ns, hz["ecut"], hz["llo"], hz["dlo"], hz["xlo"], hz["lhi"], hz["dhi"], hz["xhi"],
            pl, pn, pp,
            st["yh"], st["yl"], st["kh"], st["kl"], tt, step, sw, ex, alive, banded,
            tal["res"], tal["age"], tal["fate"], tal["heat"], tal["hsum"], tal["kp"], tal["tlow"], tal["diag"]],
            device=d)
        wp.synchronize_device(d)
        el = monotonic()-ts
        wall += el
        nl += 1
        if clock is not None:
            a0 = clock.active
            clock.add(el)
            el = clock.active-a0                # frozen time must not steer the launch size either
            act += el
        else:
            act += el
        if launches is not None:
            nt = launches[nl % len(launches)]
        else:
            nt = int(min(max(nt*target/max(el, 1e-3), 8), 1 << 16))
    out = {k: v.numpy() for k, v in tal.items()}
    out.update(y=st["yh"].numpy(), k=st["kh"].numpy(), y0=y0, k0=k0, eps0=eps0, gid=gid, wall=act, wall_raw=wall,
               launches=nl,
               total=monotonic()-t0, N=N, dt=dt, horizon=horizon, m=m, cut=cut, ns=ns)
    return out


# ---------------------------------------------------------------- statistics and per-unit summary

def jack_ratio(num, den, gid):
    """mean(num)/mean(den) with a delete-one-group jackknife SE."""
    groups = np.unique(gid)
    r = float(num.mean()/den.mean())
    if len(groups) < 2:
        return r, None
    sn = np.array([num[gid == g].sum() for g in groups])
    sd = np.array([den[gid == g].sum() for g in groups])
    rj = (sn.sum()-sn)/(sd.sum()-sd)
    G = len(groups)
    return r, float(math.sqrt((G-1)/G*np.sum((rj-rj.mean())**2)))


def bin_requirements(geom, fb):
    """n_req per fuel bin (units of n0): face values of connected + warm + hot electrons minus passing fuel averaged
    over the bin's faces, minus the bin's trapped fuel 0.5 (n_D + n_T) (the station convention of T-304)."""
    ftr = H.fuel_field()[0]
    out = []
    for m in range(geom.nbins):
        f = np.nonzero(geom.bin_of == m)[0]
        faces = np.append(f, f[-1]+1)
        z = geom.z[faces]
        v = (fb["ne"]+fb["nw"]+fb["nh"]-fb["fp"])[faces]
        avg = float(np.trapezoid(v, z)/(z[-1]-z[0])) if hasattr(np, "trapezoid") else float(np.trapz(v, z)/(z[-1]-z[0]))
        out.append(avg-.5*(ftr[0, m]+ftr[1, m]))
    return np.array(out)


def summarise(r, dev, scen, tmpl, vols, vbins, stations, nreq_bins):
    g = dev.geom
    nb = g.nbins
    ns = len(scen)
    gid = r["gid"]
    names = [n for n, _, _ in H.SLICES]
    res, fate, heat, hs, dg = r["res"], r["fate"], r["heat"], r["hsum"], r["diag"]
    out = dict(N=int(r["N"]), dt_us=r["dt"]*1e6, horizon_s=r["horizon"], wall_s=r["wall"], launches=r["launches"],
               cut=r["cut"])
    bb, bp = int(g.bin_of[g.b_face]), int(g.bin_of[g.p_face])
    inter = list(range(min(bb, bp)+1, max(bb, bp)))
    out["bins"] = dict(b=bb, p=bp, intervening=inter, n_req=nreq_bins.tolist(), V_m3=vbins.tolist())
    rows = {}
    for j, (sn, ec, lam) in enumerate(scen):
        row = dict(eps_c=ec, lam_low=lam)
        for w, n in enumerate(names):
            if n not in ("b10", "b05", "p05", "p10"):
                continue
            x = S.gstats(res[(nb+w)*ns+j], gid)
            tau = x["mean"]/tmpl["f"][n]
            row[n] = dict(R=x["mean"], R_se=x["se"], tau=tau, tau_se=x["se"]/tmpl["f"][n])
        tot = S.gstats(res[(nb+KK.NSL)*ns+j], gid)
        row["R_total_s"] = tot["mean"]
        tau_p = row["p05"]["tau"]
        row["tau_p"] = tau_p
        row["tau_b"] = row["b05"]["tau"]
        row["P_MW"] = 35.9/tau_p if tau_p > 0 else None
        row["P_se_MW"] = 35.9/tau_p**2*row["p05"]["tau_se"] if tau_p > 0 else None
        Rb, Rp = res[(nb+1)*ns+j], res[(nb+4)*ns+j]
        I = {}
        for stn, n, R in (("b", "b05", Rb), ("p", "p05", Rp)):
            I[stn] = H.E_CH*vols[n]*stations[stn]["n_req"]*H.N0/R.mean() if R.mean() > 0 else math.inf
        row["I_req_b_A"], row["I_req_p_A"] = I["b"], I["p"]
        # I_b/I_p = (V_b n_b / V_p n_p) * R_p/R_b
        cst = vols["b05"]*stations["b"]["n_req"]/(vols["p05"]*stations["p"]["n_req"])
        q, qse = jack_ratio(Rp, Rb, gid)
        row["Ib_over_Ip"] = cst*q
        row["Ib_over_Ip_se"] = cst*qse if qse is not None else None
        row["within_10pct"] = bool(abs(cst*q-1) <= TOL)
        row["intervals_overlap_10pct"] = bool(max(.9*I["b"], .9*I["p"]) <= min(1.1*I["b"], 1.1*I["p"]))
        row["P_req_p_MW"] = .475*I["p"]
        # residual charge at the peak-holding current: beam density per bin minus the bin's requirement (n0 units)
        Rbin = np.array([res[m*ns+j].mean() for m in range(nb)])
        nbeam = I["p"]*Rbin/(H.E_CH*vbins*H.N0)
        resid = nbeam-nreq_bins
        row["bins_identity"] = float(abs(Rbin.sum()-tot["mean"])/max(tot["mean"], 1e-300))
        row["residual_bins_n0"] = resid.tolist()
        if inter:
            wi = max(inter, key=lambda m: abs(resid[m]))
            row["worst_residual"] = dict(bin=int(wi), z=[float(g.z[np.nonzero(g.bin_of == wi)[0][0]]),
                                                         float(g.z[np.nonzero(g.bin_of == wi)[0][-1]+1])],
                                         resid_n0=float(resid[wi]), n_beam_n0=float(nbeam[wi]),
                                         n_req_n0=float(nreq_bins[wi]))
        row["dip_residual_at_Ip_n0"] = float((I["p"]/I["b"]-1)*stations["b"]["n_req"]) if I["b"] > 0 else None
        # fates per injected ion (probability, mean total energy W at the fate)
        fr = {}
        for f, n in enumerate(FN):
            P = fate[(f*ns+j)*2]
            fr[n] = dict(P=float(P.mean()), W_keV=float(fate[(f*ns+j)*2+1].sum()/max(P.sum(), 1e-300)))
        tsum = sum(fate[(f*ns+j)*2] for f in range(KK.NFATE))
        fr["sum_dev"] = float(np.abs(tsum-1).max())
        row["fates"] = fr
        # pumped ions: a new loss line and scraper current
        Ppump = fate[(KK.F_PUMP*ns+j)*2]
        K_pump = float(r["kp"][j].sum()/max(Ppump.sum(), 1e-300))
        row["pumped"] = dict(per_ion=float(Ppump.mean()), K_keV=K_pump, W_keV=fr["pumped"]["W_keV"],
                             I_A=I["p"]*float(Ppump.mean()),
                             P_kin_MW=I["p"]*float(r["kp"][j].mean())*1e-3,
                             share_of_beam=float(r["kp"][j].mean())/H.E_INJ)
        row["time_below_cut_s"] = float(r["tlow"][j].mean())
        # heat to baths: keV per injected ion by receiver (all three exclusive zones), % of 475 keV, MW at I_p
        hr = {}
        for ri, rn in enumerate(REC):
            kev = float(sum(heat[(ri*KK.NZONE+z)*ns+j].mean() for z in range(3)))
            hr[rn] = dict(pct=100*kev/H.E_INJ, MW=I["p"]*kev*1e-3,
                          zones_pct={zn: 100*float(heat[(ri*KK.NZONE+zi)*ns+j].mean())/H.E_INJ
                                     for zi, zn in enumerate(ZON)})
        row["heat"] = hr
        wsum = sum(fate[(f*ns+j)*2+1] for f in range(KK.NFATE))
        led = H.W_S-hs[j]-wsum
        row["ledger"] = dict(worst_abs_keV=float(np.abs(led).max()), signed_mean_rel=float(led.mean()/H.W_S))
        # censoring at the horizon: live mass, and the part of it on peak-reaching orbits (no pump hazard there)
        live = fate[(KK.F_LIVE*ns+j)*2]
        efin = dg[KK.D_EF]
        row["censor"] = dict(S_live=float(live.mean()), S_live_reaching=float((live*(efin >= ec)).mean()),
                             S_live_short=float((live*(efin < ec)).mean()),
                             tau_p_add_bound_short_s=(float((live*(efin < ec)).mean())/lam/tmpl["f"]["p05"]
                                                      if lam > 0 else None))
        rows[sn] = row
    out["scenarios"] = rows
    out["finite_step"] = dict(path_minus_gen=float((hs[0]-hs[ns]).mean()),
                              se=float((hs[0]-hs[ns]).std(ddof=1)/math.sqrt(len(gid))),
                              predicted=float(hs[2*ns].mean()))
    n_k = dg[KK.D_KICKS].sum()
    out["kicks"] = float(n_k)
    out["kick_rate_per_s"] = float(n_k/max(r["wall"], 1e-9))
    out["diag"] = dict(max_F_dev=float(dg[KK.D_FDEV].max()), k_negative=float(dg[KK.D_FNEG].sum()),
                       sampler_miss=float(dg[KK.D_SAMP].sum()), fatal=float((dg[KK.D_FATAL] > 0).sum()),
                       max_u=float(dg[KK.D_MAXU].max()))
    return out


def path_arrays(r, dev, scen):
    nb, ns = dev.geom.nbins, len(scen)
    arr = dict(gid=r["gid"], t_f=r["diag"][KK.D_TF], eps0=r["eps0"])
    for j, (sn, _, _) in enumerate(scen):
        arr[f"Rb_{sn}"] = r["res"][(nb+1)*ns+j]
        arr[f"Rp_{sn}"] = r["res"][(nb+4)*ns+j]
    return arr


_CTX = {}


def context(dev):
    key = (dev.c.get("variant", "base"), dev.c["te"])
    if key not in _CTX:
        gb = H.geometry("base", 1)
        vols, vb = H.volumes(gb)
        st = H.station_densities(gb, dev.c["te"], H.fuel_field()[0], "base", 1, fb=dev.fb)
        _CTX[key] = dict(tmpl=H.template(gb, 32), vols=vols, vbins=vb, st=st, nreq=bin_requirements(gb, dev.fb))
    return _CTX[key]


def case_unit(c, groups, dt, horizon, device, check, *, block="t308", npg=NPG, deadline=None, allot=None,
              clock=None, limit=None):
    dv = S.Dev(c, device)
    cx = context(dv)
    if clock is not None and allot is not None:     # active-second allotment, starting after host setup
        limit = min(clock.active+allot, limit if limit is not None else math.inf)
    elif allot is not None:
        deadline = min(monotonic()+allot, deadline if deadline is not None else math.inf)
    r = run_sel(dv, groups, npg, dt, horizon, check, block=block, deadline=deadline, clock=clock, limit=limit)
    s = summarise(r, dv, SCEN, cx["tmpl"], cx["vols"], cx["vbins"], cx["st"], cx["nreq"])
    s["case"] = dict(c, groups=list(map(int, groups)), npg=npg, dt=dt, horizon=horizon, block=block)
    s["stations"] = cx["st"]
    s["scenario_list"] = [list(x) for x in SCEN]
    return s, path_arrays(r, dv, SCEN), r


# ---------------------------------------------------------------- modes

def runctl():
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError
    return check


def mode_smoke(args):
    """Toy sizes on the Warp CPU device: sel_walk against the sealed avg_walk path by path (scenario 0 and the
    uniform s = 30 law), plus identities on the selective rows."""
    wp.init()
    dev = "cpu"
    chk = lambda: None
    out = {}
    for var in ("base", "outer0"):
        dv = S.Dev(dict(te=24., variant=var), dev)
        ra = S.run_avg(dv, [100], 24, 1e-4, .03, chk, launches=[37], nt0=37)
        rs = run_sel(dv, [100], 24, 1e-4, .03, chk, block="t304", launches=[37], nt0=37)
        nb = dv.geom.nbins
        same = {}
        for w in (1, 4):
            for j in (0, 1):
                same[f"res_w{w}_s{j}"] = bool(np.array_equal(ra["res"][(nb+w)*3+j], rs["res"][(nb+w)*NS+j]))
        same["t_f"] = bool(np.array_equal(ra["diag"][KK.D_TF], rs["diag"][KK.D_TF]))
        same["y"] = bool(np.array_equal(ra["y"], rs["y"]) and np.array_equal(ra["k"], rs["k"]))
        same["bins"] = bool(all(np.array_equal(ra["res"][m*3+j], rs["res"][m*NS+j]) for m in range(nb) for j in (0, 1)))
        same["fate"] = bool(all(np.array_equal(ra["fate"][(f*3+j)*2+q], rs["fate"][(f*NS+j)*2+q])
                                for f in range(KK.NFATE) for j in (0, 1) for q in (0, 1)))
        same["heat_zone"] = bool(all(np.array_equal(ra["heat"][(ri*KK.NZONE+z)*2+j], rs["heat"][(ri*KK.NZONE+z)*NS+j])
                                     for ri in range(KK.NREC) for z in range(KK.NZONE) for j in (0, 1)))
        same["hsum"] = bool(np.array_equal(ra["hsum"][0], rs["hsum"][0]) and
                            np.array_equal(ra["hsum"][3], rs["hsum"][NS]) and
                            np.array_equal(ra["hsum"][5], rs["hsum"][2*NS]))
        same["age"] = bool(np.array_equal(ra["age"], rs["age"]))
        cx = context(dv)
        s = summarise(rs, dv, SCEN, cx["tmpl"], cx["vols"], cx["vbins"], cx["st"], cx["nreq"])
        out[var] = dict(bitwise=same, all_bitwise=all(same.values()),
                        prob_sum_dev=max(v["fates"]["sum_dev"] for v in s["scenarios"].values()),
                        ledger_worst=max(v["ledger"]["worst_abs_keV"] for v in s["scenarios"].values()),
                        bins_identity=max(v["bins_identity"] for v in s["scenarios"].values()),
                        tau_p={k: v["tau_p"] for k, v in s["scenarios"].items()},
                        ratio={k: v["Ib_over_Ip"] for k, v in s["scenarios"].items()})
    # pump-only law (kicks off): a closed eps = -2 orbit under eps_c = 0 decays at lam_low exactly, an eps = 19 orbit
    # is not pumped; eps_c = +5 pumps eps = 2 orbits, eps_c = -5 does not
    dv = S.Dev(dict(te=24.), dev)
    g = dv.geom
    E = np.array([19., 2., 2., -2.], np.float32)
    rr = run_sel_eps(dv, E, 1e-4, .02, chk)
    nb = g.nbins
    S_live = {sn: rr["fate"][(KK.F_LIVE*NS+j)*2].tolist() for j, (sn, _, _) in enumerate(SCEN)}
    exp_ = lambda l: math.exp(-l*.02)
    chk_ = [abs(S_live["e0_l100"][0]-1) < 1e-12, abs(S_live["e0_l100"][1]-1) < 1e-12,
            abs(S_live["e0_l100"][3]/exp_(100)-1) < 1e-9, abs(S_live["ep5_l100"][1]/exp_(100)-1) < 1e-9,
            abs(S_live["em5_l100"][3]-1) < 1e-12, abs(S_live["u30"][0]/exp_(100/30)-1) < 1e-9]
    out["pump_law"] = dict(S_live={k: S_live[k] for k in ("inf", "u30", "e0_l100", "ep5_l100", "em5_l100")},
                           ok=bool(all(chk_)), checks=chk_)
    out["ok"] = bool(out["base"]["all_bitwise"] and out["outer0"]["all_bitwise"] and out["pump_law"]["ok"]
                     and max(out[v]["prob_sum_dev"] for v in ("base", "outer0")) < 1e-9)
    print(json.dumps(S.clean(out), indent=1)[:12000])
    return 0 if out["ok"] else 3


def run_sel_eps(dv, E, dt, horizon, chk):
    """Kick-free walk from given eps (smoke): births through init_avg kind 2."""
    d = dv.device
    N = len(E)
    i32 = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=d)
    st = {k: wp.zeros(N, dtype=float, device=d) for k in ("yh", "yl", "kh", "kl", "e0")}
    wp.launch(KK.init_avg, dim=N, inputs=[2, N, 0., 0., wp.array(E, dtype=float, device=d), i32(np.arange(N)),
                                          i32([stream(S.P_INIT, 999)]*N), st["yh"], st["yl"], st["kh"], st["kl"],
                                          st["e0"]], device=d)
    # reuse run_sel's launch path by temporarily substituting the births: simplest is a dedicated loop
    a, g, ns = dv.a, dv.geom, NS
    m = int(round(dt/S.FINE[0]))
    tt = wp.zeros(N, dtype=wp.float64, device=d)
    step = wp.zeros(N, dtype=int, device=d)
    sw = wp.array(np.ones((ns, N)), dtype=wp.float64, device=d)
    ex = wp.zeros((ns, N), dtype=wp.float64, device=d)
    alive = i32(np.ones(N))
    banded = wp.zeros(N, dtype=int, device=d)
    nrow = dict(res=(g.nbins+KK.NSL+1)*ns, age=3*KK.NAGE*2, fate=KK.NFATE*ns*2, heat=KK.NREC*KK.NZONE*ns,
                hsum=2*ns+1, kp=ns, tlow=ns, diag=KK.NDIAG)
    tal = {k: wp.zeros((n, N), dtype=wp.float64, device=d) for k, n in nrow.items()}
    hz = hazard_arrays(SCEN, dt, d)
    pl = i32(np.arange(N))
    ps = i32([stream(S.P_NORM, 999)]*N)
    pp = i32([stream(S.P_PHASE, 999)]*N)
    wp.launch(K8.sel_walk, dim=N, inputs=[
        i32(np.arange(N)), int(round(horizon/dt))+1, int(round(horizon/dt)), wp.float64(dt), float(dt/H.TAU_D), m, 0,
        100+m, float(1/math.sqrt(m)), 0,
        a["gz"], a["gr"], a["gp"], a["gbin"], a["nf"], a["bface"], a["pface"], a["nb"], a["wa"], a["wb"],
        a["wc0"], a["wc1"], a["zb"], a["zp"],
        a["fp"], a["ftr"], a["tab"], a["etab"], a["ne"], a["wA"], a["wC"], a["hA"], a["hC"], a["dsf"], a["qsf"],
        a["dzf"], a["nzf"], a["smode"], a["ws"],
        ns, hz["ecut"], hz["llo"], hz["dlo"], hz["xlo"], hz["lhi"], hz["dhi"], hz["xhi"],
        pl, ps, pp,
        st["yh"], st["yl"], st["kh"], st["kl"], tt, step, sw, ex, alive, banded,
        tal["res"], tal["age"], tal["fate"], tal["heat"], tal["hsum"], tal["kp"], tal["tlow"], tal["diag"]], device=d)
    wp.synchronize_device(d)
    return {k: v.numpy() for k, v in tal.items()}


C_BASE = dict(te=24.)
REG_GROUPS = [100, 101, 102, 103]


def mode_regression(args):
    check = runctl()
    wp.init()
    ref = json.loads((T304_UNITS/"C_base.json").read_bytes())
    ts = monotonic()
    try:
        s, arr, r = case_unit(C_BASE, REG_GROUPS, 1e-4, 10., args.device, check, block="t304")
    except InterruptedError:
        return 75
    P = ref["paths"]
    cmp = {}
    cmp["gid"] = bool(np.array_equal(np.asarray(P["gid"]), arr["gid"]))
    cmp["t_f"] = bool(np.array_equal(np.asarray(P["t_f"], float), arr["t_f"]))
    for w, key in (("b05", "Rb"), ("p05", "Rp")):
        for t3, t8 in (("inf", "inf"), ("30", "u30")):
            a, b = np.asarray(P[f"R_{w}_{t3}"], float), arr[f"{key}_{t8}"]
            cmp[f"R_{w}_{t3}"] = bool(np.array_equal(a, b))
            cmp[f"R_{w}_{t3}_maxrel"] = float(np.max(np.abs(a-b)/np.maximum(np.abs(a), 1e-300)))
    flags = [v for k, v in cmp.items() if not k.endswith("maxrel")]
    sc = s["scenarios"]
    doc = dict(bitwise=cmp, passed=bool(all(flags)), wall_s=monotonic()-ts, kick_rate=s["kick_rate_per_s"],
               tau_p=dict(inf=sc["inf"]["tau_p"], u30=sc["u30"]["tau_p"],
                          t304_inf=ref["scenarios"]["inf"]["p05"]["tau"], t304_30=ref["scenarios"]["30"]["p05"]["tau"]),
               summary=s, identity=code_identity())
    doc = save("regression.json", doc, arr)
    print(json.dumps(dict(passed=doc["passed"], bitwise=cmp, wall_s=doc["wall_s"], tau_p=doc["tau_p"],
                          rate=doc["kick_rate"]), indent=1), flush=True)
    return 0 if doc["passed"] else 5


def plan():
    """(name, case, groups, dt, wall allotment s) in decision order."""
    g16 = list(range(16))
    g4 = [0, 1, 2, 3]
    # wall time is set by the longest-lived paths (steps to the 10 s horizon), not by the path count
    return [("base_100", dict(te=24.), g16, 1e-4, 150.),
            ("outer0_100", dict(te=24., variant="outer0"), g16, 1e-4, 180.),
            ("outer0_noself", dict(te=24., variant="outer0", smode=0), g16, 1e-4, 150.),
            ("base_25", dict(te=24.), g4, 2.5e-5, 300.),
            ("base_noself", dict(te=24., smode=0), g16, 1e-4, 120.)]


def mode_gpu(args):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    wp.init()
    reg = load("regression.json")
    if reg is None or not reg["passed"]:
        print("regression missing or failed")
        return 3
    units = plan()
    pause = PauseRequest()
    rep = RunReporter(title="T-308 selective pump", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-308:{UNITS}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=[u[0] for u in units], weights_quality="prior")])
    t_start = monotonic()
    clock = Clock()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        for name, c, groups, dt, allot in units:
            if load(f"{name}.json"):
                rep.unit_done("Units", name)
                continue
            used = clock.active+args.used
            if used > GPU_CAP:
                save(f"{name}.json", dict(skipped=True, reason="15-minute cap", used_s=used))
                rep.unit_done("Units", name)
                continue
            rep.unit_started("Units", name)
            ts = monotonic()
            a0, w0 = clock.active, clock.wall
            s, arr, _ = case_unit(c, groups, dt, args.horizon, args.device, check, npg=args.npg,
                                  allot=allot*args.allot, clock=clock, limit=GPU_CAP-args.used)
            s["wall_s"] = clock.active-a0
            s["wall_total_s"] = monotonic()-ts
            s["frozen_s"] = (clock.wall-w0)-(clock.active-a0)
            s["identity"] = code_identity()
            s = save(f"{name}.json", s, arr)
            rep.unit_done("Units", name)
            sc = s["scenarios"]
            print(name, " ".join(f"{k}:{sc[k]['tau_p']:.4f}/{sc[k]['Ib_over_Ip']:.3f}"
                                 for k in ("inf", "u30", "e0_l30", "e0_l100", "e0_l300")),
                  f"wall {s['wall_s']:.1f}s rate {s['kick_rate_per_s']:.3g} cut {s['cut']}", flush=True)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    rep.close("finished", "")
    print("active GPU s this run", clock.active, "with earlier", clock.active+args.used, "frozen", clock.frozen,
          "wall", monotonic()-t_start)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("smoke", "regression", "gpu", "score"))
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--horizon", type=float, default=10.)
    ap.add_argument("--used", type=float, default=0., help="GPU seconds already used (regression)")
    ap.add_argument("--npg", type=int, default=NPG)
    ap.add_argument("--allot", type=float, default=1.)
    a = ap.parse_args()
    if a.mode == "smoke":
        return mode_smoke(a)
    if a.mode == "regression":
        return mode_regression(a)
    if a.mode == "gpu":
        return mode_gpu(a)
    import t308_score
    return t308_score.main()


if __name__ == "__main__":
    sys.exit(main())
