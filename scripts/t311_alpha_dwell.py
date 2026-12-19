"""T-311. A dwell clock for alphas in the figure-eight trapped-passing band, in place of T-307's constant rate.

T-307 stage 2 found that an alpha placed in the band C = [.2435, .2565) reaches the wall only after a delay of about
0.1 ms x 3.5 MeV/E (its drift time), then fast. Here band loss is a threshold on drift displacement, not a hazard.

Thresholds (host, CPU; from the T-307 stage-2 tracers logs/t307/calib/E{3500,1000,300}.npz): for starts inside C, the
wall time of the first continuous band visit (T-293 gyro-envelope wall event ev[:,1]), censored at the first band exit
(the first change of T-293's broad pitch class, ev[:,3]) or the horizon; Kaplan-Meier in scaled time t E/3500 (pure
drift: displacement speed proportional to E), separately for starts in the passing half C- = [.2435, .25) and the
trapped half C+ = [.25, .2565). Displacement is counted in ms of drift at 3.5 MeV. Each energy keeps its own empirical
curve: the threshold of a path is the C- quantile T_E(u) at its fixed uniform u, interpolated in ln E between the
3.5, 1.0 and 0.3 MeV curves (held flat outside). The trapped half's displacement rate is weighted by
w(E) = median_C-(E) / median_C+(E), also interpolated in ln E. A quantile beyond a tracer horizon (3.5 MeV tail, 2%;
0.3 MeV tail, 15%) takes max(T_1.0 MeV(u), the horizon), the pure 1/E continuation of the complete 1.0 MeV curve.

Paths: T-307 stage 1 exactly (scripts/t307_alpha_band.py, sealed, imported): same births, streams, cells, shell tables,
speed update and pitch jump process; band_step is copied into dwell_step with the hazard replaced by clocks.

Clocks (per path, on the same paths): while the cell lies in the clock's region the displacement grows by
k0 w (E/3500)^p dt_phys (w = 1 on C-, w(E) on C+; p = 1). A visit starts on entry into the region and ends when the
cell leaves the region widened by a buffer of one production cell on each side, lambda in [.24068, .25932) (hysteresis;
a no-buffer variant is run). Laws, one fixed threshold per path (u = exp(-theta), theta T-307's Exp(1) threshold):
  (i)   cumulative: c = all displacement so far, never reset; loss when c >= T;
  (ii)  random sign: each visit adds s d_visit (s = +-1 per visit) to a walk X; loss when |X + s d| >= T;
  (iii) reset: d restarts at every entry; loss when d >= T;
  (iii') reset with a fresh threshold drawn at every entry.
Losses are tested in every jump segment inside the region and on entry (so a zero threshold is T-307's black strip).

Streams: T-307's for births, speed and jumps (paired with its units); visit signs and fresh uniforms Philox
(path, visit number, 3,110,000 + 10 b + clock, 1); host draws for births inside the band [3,111,000 + b];
orbit measurement 3,112,000 + k. Nothing else in the registry uses 3,110,000-3,119,999.

Modes (Rule W launcher): thresholds (CPU) | run (GPU: gates, then units) | score (CPU, scripts/t311_score.py).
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
from c17_batches import ROOT, MIRROR, commit, digest, encode  # noqa: E402
from t271_paths import philox, uniform, verify_rng  # noqa: E402
import t276_alpha as ta  # noqa: E402
from t276_alpha import interp  # noqa: E402
import t297_alpha_te as t97  # noqa: E402
import t307_alpha_band as band  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t311"
BACKUP = MIRROR/"t311"
CALIB = ROOT/"logs/t307/calib"
THRESH = CACHE/"thresholds.json"
GATES = CACHE/"gates.json"
GATES_MARK = "# " + "-"*64 + " gates (GPU)"   # unit identity covers the code above this line

RES, FINE, TI, E_REF = band.RES, band.FINE, band.TI, band.E_REF
STREAM0 = 3_110_000
ENERGIES = (3500., 1000., 300.)
LE0, LE1, LE2 = (math.log(e) for e in ENERGIES)
HORIZON_MS = {3500.: 1.0, 1000.: 3.5, 300.: 2.5}
HALF_FACE = .25
NU = 4001
GRID_MS = np.round(np.arange(0., 1.0001, .005), 6)
INF = 1e300


def vstream(b):
    if not 0 <= b < 100:
        raise ValueError("index")
    return STREAM0+10*b


# ---------------------------------------------------------------- thresholds (host)

def km_points(times, events):
    """Kaplan-Meier: event times, survival just after each, Greenwood variance."""
    o = np.argsort(times, kind="stable")
    t, ev = np.asarray(times, float)[o], np.asarray(events, bool)[o]
    n = len(t)
    tk, Sk, vk = [], [], []
    S, var = 1., 0.
    at, i = n, 0
    while i < n:
        j = i
        d = 0
        while j < n and t[j] == t[i]:
            d += int(ev[j])
            j += 1
        if d:
            S *= 1-d/at
            var += d/(at*(at-d)) if at > d else 0.
            tk.append(t[i])
            Sk.append(S)
            vk.append(S*S*var)
        at -= j-i
        i = j
    return np.array(tk), np.array(Sk), np.array(vk)


def km_at(tk, vals, grid, before=1.):
    idx = np.searchsorted(tk, grid, side="right")-1
    return np.where(idx >= 0, np.asarray(vals)[np.maximum(idx, 0)] if len(tk) else before, before)


def quantiles(tk, Sk, fallback=None, horizon=None):
    """T(u) = first event time with S < u on the grid u = k/(NU-1); u at or below the last S takes
    max(fallback(u), horizon), or the u = 1/(NU-1) value when the curve reaches 0 (only u = 0 then)."""
    u = np.linspace(0., 1., NU)
    idx = np.searchsorted(-Sk, -u, side="right")
    T = np.where(idx < len(tk), tk[np.minimum(idx, len(tk)-1)], np.nan)
    miss = ~np.isfinite(T)
    if fallback is not None:
        T[miss] = np.maximum(np.asarray(fallback)[miss], horizon)
    else:
        if miss[1:].any():
            raise ValueError("curve does not reach zero and has no fallback")
        T[0] = T[1]
    return T


def visit_data(E, p=1.):
    """Per start inside C: scaled first-visit wall time (event) or censoring time, the half it started in."""
    z = np.load(CALIB/f"E{E:g}.npz", allow_pickle=False)
    ev, lam0 = z["ev"], z["lam0"]
    tw, tx = ev[:, 1], ev[:, 3]
    hor = HORIZON_MS[E]*1e-3
    inside = (lam0 >= .2435) & (lam0 < .2565)
    lost = (tw >= 0) & (tw <= hor) & ((tx < 0) | (tw <= tx))
    cens = np.where(tx >= 0, np.minimum(tx, hor), hor)
    t = np.where(lost, tw, cens)*1e3*(E/3500.)**p
    half = np.where(lam0 < HALF_FACE, 0, 1)
    return t[inside], lost[inside], half[inside], hor*1e3*(E/3500.)**p, (tx >= 0)[inside]


def build_thresholds():
    curves, pts, hz = {}, {}, {}
    for E in ENERGIES:
        t, ev, half, hmax, exited = visit_data(E)
        hz[E] = hmax
        for h, name in enumerate(("Cminus", "Cplus")):
            sel = half == h
            tk, Sk, vk = km_points(t[sel], ev[sel])
            S = km_at(tk, Sk, GRID_MS)
            se = np.sqrt(km_at(tk, vk, GRID_MS, 0.))
            ok = GRID_MS <= hmax+1e-12
            curves[f"{E:g}/{name}"] = dict(n=int(sel.sum()), events=int(ev[sel].sum()),
                                           censored_by_exit=int((~ev[sel] & exited[sel]).sum()),
                                           horizon_scaled_ms=hmax,
                                           S=[float(x) if k else None for x, k in zip(S, ok)],
                                           se=[float(x) if k else None for x, k in zip(se, ok)])
            pts[(E, name)] = (tk, Sk)
    Q = {}
    for name in ("Cminus", "Cplus"):
        q1 = quantiles(*pts[(1000., name)])
        Q[(1000., name)] = q1
        for E in (3500., 300.):
            Q[(E, name)] = quantiles(*pts[(E, name)], fallback=q1, horizon=hz[E])
    med = {f"{E:g}/{nm}": float(Q[(E, nm)][(NU-1)//2]) for E in ENERGIES for nm in ("Cminus", "Cplus")}
    w = [med[f"{E:g}/Cminus"]/med[f"{E:g}/Cplus"] for E in ENERGIES]
    qm = [Q[(E, "Cminus")] for E in ENERGIES]
    sets = dict(by_energy=qm, curve_1MeV=[qm[1]]*3, curve_3p5MeV=[qm[0]]*3)
    weights = dict(by_energy=w, curve_1MeV=[w[1]]*3, curve_3p5MeV=[w[0]]*3, equal=[1.]*3)
    collapse = {}
    for name in ("Cminus", "Cplus"):
        rows = {}
        for E in ENERGIES:
            q = Q[(E, name)]
            rows[f"{E:g}"] = dict(quantile_ms={f"{lev:g}": float(q[int(round(lev*(NU-1)))]) for lev in (.9, .75, .5, .25)},
                                  S_at={f"{x:g}": float(km_at(*pts[(E, name)], np.array([x]))[0])
                                        for x in (.1, .15, .2, .3, .5) if x <= hz[E]+1e-12})
        collapse[name] = rows
    fits = {}
    for name in ("Cminus", "Cplus"):
        for lev in ("0.9", "0.75", "0.5"):
            x = np.log(ENERGIES)
            y = np.log([collapse[name][f"{E:g}"]["quantile_ms"][lev]*3500./E for E in ENERGIES])
            fits[f"{name}/{lev}"] = float(-np.polyfit(x, y, 1)[0])
    return dict(grid_ms=GRID_MS.tolist(), curves=curves, medians_ms=med, w_trapped=w, collapse=collapse,
                exponent_p=fits, nu=NU, sets={k: [list(map(float, a)) for a in v] for k, v in sets.items()},
                weights=weights, fallback="beyond a tracer horizon: max(T_1MeV(u), horizon)")


def thresholds():
    t0 = monotonic()
    out = build_thresholds()
    out["seconds"] = monotonic()-t0
    band.write_json(THRESH, out, BACKUP/"thresholds.json")
    print(json.dumps(dict(medians=out["medians_ms"], w=out["w_trapped"], p=out["exponent_p"],
                          collapse=out["collapse"]), default=float), flush=True)
    return 0


@lru_cache(maxsize=None)
def load_thresholds():
    return json.loads(THRESH.read_bytes())


SETS = ("by_energy", "curve_1MeV", "curve_3p5MeV")
REGIONS = band.REGIONS[:2]                                    # C, C-


def clock_list(th):
    """Clock: region, buffer cells, k0 (displacement per s at 3.5 MeV; ms units, or kappa0 for the exponential
    gate), weights on C- and on C+ at 3.5 / 1.0 / 0.3 MeV, exponent p."""
    W = th["weights"]
    return [dict(name="main", reg=0, buf=1, k0=1e3, wl=[1.]*3, wh=W["by_energy"], p=1.),
            dict(name="equal", reg=0, buf=1, k0=1e3, wl=[1.]*3, wh=W["equal"], p=1.),
            dict(name="nobuffer", reg=0, buf=0, k0=1e3, wl=[1.]*3, wh=W["by_energy"], p=1.),
            dict(name="exp_Cminus", reg=1, buf=0, k0=band.KAPPA0, wl=[1.]*3, wh=[1.]*3, p=1.),
            dict(name="w1MeV", reg=0, buf=1, k0=1e3, wl=[1.]*3, wh=W["curve_1MeV"], p=1.),
            dict(name="w3p5MeV", reg=0, buf=1, k0=1e3, wl=[1.]*3, wh=W["curve_3p5MeV"], p=1.)]


CLOCK_IX = dict(main=0, equal=1, nobuffer=2, exp_Cminus=3, w1MeV=4, w3p5MeV=5)
LAWS = dict(cum=1, walk=2, reset=3, redraw=4)


def mk(name, clock=None, law=None, tset=0, tm=1., pocket=True):
    if clock is None:
        return dict(name=name, kind=0, cl=0, law=0, set=0, tm=0., pocket=pocket)
    return dict(name=name, kind=1, cl=CLOCK_IX[clock], law=LAWS[law], set=tset, tm=float(tm), pocket=pocket)


MASKS = [mk("closed", pocket=False), mk("pockets"),
         mk("cum", "main", "cum"), mk("walk", "main", "walk"), mk("reset", "main", "reset"),
         mk("reset_redraw", "main", "redraw"),
         mk("walk_nobuffer", "nobuffer", "walk"), mk("reset_nobuffer", "nobuffer", "reset"),
         mk("redraw_nobuffer", "nobuffer", "redraw"),
         mk("cum_equal", "equal", "cum"), mk("walk_equal", "equal", "walk"), mk("reset_equal", "equal", "reset"),
         mk("cum_1MeV", "w1MeV", "cum", 1), mk("walk_1MeV", "w1MeV", "walk", 1), mk("reset_1MeV", "w1MeV", "reset", 1),
         mk("cum_3p5MeV", "w3p5MeV", "cum", 2), mk("walk_3p5MeV", "w3p5MeV", "walk", 2),
         mk("reset_3p5MeV", "w3p5MeV", "reset", 2),
         mk("k1_exp", "exp_Cminus", "cum", -1)]
GATE_MASKS = [mk("closed", pocket=False),
              mk("zero_cum", "main", "cum", 0, 0.), mk("zero_walk", "main", "walk", 0, 0.),
              mk("zero_reset", "main", "reset", 0, 0.), mk("zero_redraw", "main", "redraw", 0, 0.),
              mk("zero_nobuffer", "nobuffer", "walk", 0, 0.),
              mk("inf_cum", "main", "cum", 0, INF, False), mk("inf_walk", "main", "walk", 0, INF, False),
              mk("inf_reset", "main", "reset", 0, INF, False), mk("inf_redraw", "main", "redraw", 0, INF, False),
              mk("k1_exp", "exp_Cminus", "cum", -1)]


# ---------------------------------------------------------------- device

@wp.func
def e_interp(v0: wp.float64, v1: wp.float64, v2: wp.float64, ek: wp.float64):
    le = wp.log(wp.max(ek, wp.float64(1.e-9)))
    l0 = wp.float64(wp.static(LE0))
    l1 = wp.float64(wp.static(LE1))
    l2 = wp.float64(wp.static(LE2))
    if le >= l0:
        return v0
    if le >= l1:
        return v0+(v1-v0)*((l0-le)/(l0-l1))
    if le >= l2:
        return v1+(v2-v1)*((l1-le)/(l1-l2))
    return v2


@wp.func
def qlook(qt: wp.array3d(dtype=wp.float64), s: int, e: int, u: wp.float64, nu: int):
    pos = u*wp.float64(nu-1)
    j = int(pos)
    if j > nu-2:
        j = nu-2
    if j < 0:
        j = 0
    fr = pos-wp.float64(j)
    return qt[s, e, j]+(qt[s, e, j+1]-qt[s, e, j])*fr


@wp.func
def ebin(e: wp.float64):
    b = int(0)
    if e >= wp.float64(100.0):
        b = 1
    if e >= wp.float64(300.0):
        b = 2
    if e >= wp.float64(1000.0):
        b = 3
    if e >= wp.float64(2000.0):
        b = 4
    if e >= wp.float64(3000.0):
        b = 5
    return b


@wp.func
def law_value(law: int, cu: wp.float64, dc: wp.float64, x: wp.float64, s: wp.float64):
    if law == 1:
        return cu
    if law == 2:
        return wp.abs(x+s*dc)
    return dc


@wp.func
def threshold(i: int, law: int, st: int, tm: wp.float64, thr: wp.array(dtype=wp.float64),
              uth: wp.array(dtype=wp.float64), uvv: wp.float64, ek: wp.float64,
              qt: wp.array3d(dtype=wp.float64), nu: int):
    if st < 0:
        return thr[i]*tm
    u = uth[i]
    if law == 4:
        u = uvv
    return e_interp(qlook(qt, st, 0, u, nu), qlook(qt, st, 1, u, nu), qlook(qt, st, 2, u, nu), ek)*tm


@wp.kernel
def dwell_step(vs: wp.array(dtype=wp.vec3), status: wp.array2d(dtype=int), step_at: wp.array2d(dtype=int),
               ystop: wp.array2d(dtype=float), side_at: wp.array2d(dtype=int),
               base64: wp.array2d(dtype=wp.float64), snap64: wp.array2d(dtype=wp.float64),
               fatal: wp.array(dtype=int), cell: wp.array(dtype=int), wait: wp.array(dtype=wp.float64),
               jumps: wp.array(dtype=int), thr: wp.array(dtype=wp.float64), uth: wp.array(dtype=wp.float64),
               shell: wp.array(dtype=int), tstar: wp.array(dtype=wp.float64),
               rup: wp.array2d(dtype=wp.float64), rdn: wp.array2d(dtype=wp.float64),
               dcur: wp.array2d(dtype=wp.float64), cum: wp.array2d(dtype=wp.float64), wx: wp.array2d(dtype=wp.float64),
               sgn: wp.array2d(dtype=wp.float64), uv: wp.array2d(dtype=wp.float64), eent: wp.array2d(dtype=wp.float64),
               invis: wp.array2d(dtype=int), nvis: wp.array2d(dtype=int), side: wp.array2d(dtype=int),
               cl_lo: wp.array(dtype=int), cl_hi: wp.array(dtype=int), cl_blo: wp.array(dtype=int),
               cl_bhi: wp.array(dtype=int), cl_mid: wp.array(dtype=int), cl_k0: wp.array(dtype=wp.float64),
               cl_w: wp.array2d(dtype=wp.float64), cl_p: wp.array(dtype=wp.float64), NC: int,
               mk_kind: wp.array(dtype=int), mk_cl: wp.array(dtype=int), mk_law: wp.array(dtype=int),
               mk_set: wp.array(dtype=int), mk_tm: wp.array(dtype=wp.float64), M: int,
               qt: wp.array3d(dtype=wp.float64), nu: int,
               vstart: wp.array2d(dtype=int), vloss: wp.array2d(dtype=int),
               table: wp.array(dtype=wp.vec3), te2: wp.array(dtype=wp.vec3), td2: wp.array(dtype=wp.vec3),
               tt2: wp.array(dtype=wp.vec3), stream: int, jstream: int, vstr: int, start: int, n: int, m: int,
               dt: float, rnorm: float, sign: float, handoff: int, yh: float, ulim2: float, frozen: int,
               dqf: wp.float64):
    i = wp.tid()
    nlive = int(0)
    for mm in range(M):
        if status[i, mm] == 0:
            nlive = nlive+1
    if fatal[i] != 0 or nlive == 0:
        return
    v = vs[i]
    c = cell[i]
    w = wait[i]
    jn = jumps[i]
    sh = shell[i]
    ts = tstar[i]
    zero = wp.float64(0.0)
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
        dq = dqf
        if frozen == 0:
            we = interp(te2, k, f)
            wd = interp(td2, k, f)
            wt = interp(tt2, k, f)
            de = de+wp.float64((2.0*we[0]*a-we[1]-2.0*we[2])*dt)
            dd = dd+wp.float64((2.0*wd[0]*a-wd[1]-2.0*wd[2])*dt)
            dtt = dtt+wp.float64((2.0*wt[0]*a-wt[1]-2.0*wt[2])*dt)
            dy = dy+wp.float64(a)*wp.float64(dt)
            db = db+wp.float64(z[0]*z[0]*a*dt*dt)
            dq = wp.float64(z[2])*wp.float64(dt)/wp.float64(wp.max(a, 1.e-20))
        # ---- pitch: consume dq, including every jump; clocks per residence; tests per segment and on entry
        hf = wp.float64(dt)*ts/dq
        ek = wp.float64(a)*wp.float64(wp.static(TI))
        rem = dq
        bits = int(0)
        while rem > zero:
            seg = wp.min(w, rem)
            for cl in range(NC):
                if c >= cl_lo[cl] and c < cl_hi[cl]:
                    wg = wp.float64(0.0)
                    if c < cl_mid[cl]:
                        wg = e_interp(cl_w[cl, 0], cl_w[cl, 1], cl_w[cl, 2], ek)
                    else:
                        wg = e_interp(cl_w[cl, 3], cl_w[cl, 4], cl_w[cl, 5], ek)
                    inc = cl_k0[cl]*wg*wp.pow(ek/wp.float64(wp.static(E_REF)), cl_p[cl])*seg*hf
                    dcur[i, cl] = dcur[i, cl]+inc
                    cum[i, cl] = cum[i, cl]+inc
                    for mm in range(M):
                        if status[i, mm] == 0 and mk_kind[mm] == 1 and mk_cl[mm] == cl:
                            lw = mk_law[mm]
                            val = law_value(lw, cum[i, cl], dcur[i, cl], wx[i, cl], sgn[i, cl])
                            if val >= threshold(i, lw, mk_set[mm], mk_tm[mm], thr, uth, uv[i, cl], ek, qt, nu):
                                status[i, mm] = 3
                                side_at[i, mm] = side[i, cl]
                                bits = bits | (1 << mm)
                                wp.atomic_add(vloss, mm, ebin(eent[i, cl]), 1)
            if w > rem:
                w = w-rem
                rem = zero
            else:
                rem = rem-w
                u0, u1, u2, u3 = philox(i, jn, jstream, 1)
                jn = jn+1
                up = rup[sh, c]
                dn = rdn[sh, c]
                nc = c-1
                if wp.float64(uniform(u0))*(up+dn) < up:
                    nc = c+1
                for cl in range(NC):
                    lo = cl_lo[cl]
                    hi = cl_hi[cl]
                    if nc >= lo and nc < hi:
                        if c < lo or c >= hi:
                            if nc == lo:
                                side[i, cl] = 1
                            else:
                                side[i, cl] = 2
                c = nc
                for cl in range(NC):
                    if invis[i, cl] == 1 and (c < cl_blo[cl] or c >= cl_bhi[cl]):
                        wx[i, cl] = wx[i, cl]+sgn[i, cl]*dcur[i, cl]
                        dcur[i, cl] = zero
                        invis[i, cl] = 0
                    if c >= cl_lo[cl] and c < cl_hi[cl]:
                        if invis[i, cl] == 0:
                            invis[i, cl] = 1
                            dcur[i, cl] = zero
                            q0, q1, q2, q3 = philox(i, nvis[i, cl], vstr+cl, 1)
                            nvis[i, cl] = nvis[i, cl]+1
                            sg = wp.float64(1.0)
                            if uniform(q0) < 0.5:
                                sg = wp.float64(-1.0)
                            sgn[i, cl] = sg
                            uv[i, cl] = wp.float64(uniform(q1))
                            eent[i, cl] = ek
                            for mm in range(M):
                                if status[i, mm] == 0 and mk_kind[mm] == 1 and mk_cl[mm] == cl:
                                    wp.atomic_add(vstart, mm, ebin(ek), 1)
                        for mm in range(M):
                            if status[i, mm] == 0 and mk_kind[mm] == 1 and mk_cl[mm] == cl:
                                lw = mk_law[mm]
                                val = law_value(lw, cum[i, cl], dcur[i, cl], wx[i, cl], sgn[i, cl])
                                if val >= threshold(i, lw, mk_set[mm], mk_tm[mm], thr, uth, uv[i, cl], ek, qt, nu):
                                    status[i, mm] = 3
                                    side_at[i, mm] = side[i, cl]
                                    bits = bits | (1 << mm)
                                    wp.atomic_add(vloss, mm, ebin(eent[i, cl]), 1)
                w = -wp.log(wp.float64(uniform(u1)))/(rup[sh, c]+rdn[sh, c])
        # ---- speed: T-297's update unchanged
        if frozen == 0:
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
        st = start+j+1
        if bits != 0:
            for mm in range(M):
                if ((bits >> mm) & 1) == 1:
                    step_at[i, mm] = st
                    ystop[i, mm] = yn
                    snap64[i, 5*mm] = base64[i, 0]+dy
                    snap64[i, 5*mm+1] = base64[i, 1]+de
                    snap64[i, 5*mm+2] = base64[i, 2]+dd
                    snap64[i, 5*mm+3] = base64[i, 3]+dtt
                    snap64[i, 5*mm+4] = base64[i, 4]+db
                    nlive = nlive-1
        if handoff != 0:
            if yn <= yh:
                for mm in range(M):
                    if status[i, mm] == 0:
                        status[i, mm] = 2
                        step_at[i, mm] = st
                        ystop[i, mm] = yn
                        snap64[i, 5*mm] = base64[i, 0]+dy
                        snap64[i, 5*mm+1] = base64[i, 1]+de
                        snap64[i, 5*mm+2] = base64[i, 2]+dd
                        snap64[i, 5*mm+3] = base64[i, 3]+dtt
                        snap64[i, 5*mm+4] = base64[i, 4]+db
                nlive = 0
        if nlive == 0:
            break
    vs[i] = v
    cell[i] = c
    wait[i] = w
    jumps[i] = jn
    base64[i, 0] = base64[i, 0]+dy
    base64[i, 1] = base64[i, 1]+de
    base64[i, 2] = base64[i, 2]+dd
    base64[i, 3] = base64[i, 3]+dtt
    base64[i, 4] = base64[i, 4]+db


def clock_cells(edges, clocks, refine=1):
    out = []
    mid = int(np.argmin(np.abs(edges-HALF_FACE)))
    if abs(edges[mid]-HALF_FACE) > 1e-12:
        raise ValueError("half face")
    for c in clocks:
        lo, hi = band.region_cells(edges, *REGIONS[c["reg"]][1:])
        b = c["buf"]*refine
        out.append((lo, hi, lo-b, hi+b, mid))
    return out


def host_state(B, b, edges, clocks, masks):
    """Prompt kills (pockets; zero thresholds on births inside the region), visits of births inside the band and
    their visit counts (by birth energy)."""
    n = len(B["cell"])
    NC, M = len(clocks), len(masks)
    cc = clock_cells(edges, clocks)
    U32 = np.asarray(B["U0"], np.float32).astype(float)
    E0 = TI*np.sum(U32*U32, axis=1)
    rng = np.random.default_rng([STREAM0+1000+b])
    sgn = np.where(rng.random((n, NC)) < .5, -1., 1.)
    uv = rng.random((n, NC))
    invis = np.zeros((n, NC), np.int32)
    side = np.full((n, NC), -1, np.int32)
    for k, (lo, hi, _, _, _) in enumerate(cc):
        inn = (B["cell"] >= lo) & (B["cell"] < hi)
        invis[inn, k] = 1
        side[inn, k] = 0
    st = np.zeros((n, M), np.int32)
    side0 = np.full((n, M), -1, np.int32)
    vstart = np.zeros((M, 6), np.int64)
    vloss = np.zeros((M, 6), np.int64)
    eb = np.clip(np.searchsorted(band.E_BINS, E0, side="right")-1, 0, 5)
    for k, m_ in enumerate(masks):
        if m_["pocket"]:
            st[B["pocket"], k] = 3
            side0[B["pocket"], k] = 3
        if m_["kind"] == 1:
            inn = (invis[:, m_["cl"]] == 1) & (st[:, k] == 0)
            np.add.at(vstart[k], eb[inn], 1)
            if m_["tm"] == 0.:
                st[inn, k] = 3
                side0[inn, k] = 0
                np.add.at(vloss[k], eb[inn], 1)
    return dict(st=st, side0=side0, sgn=sgn, uv=uv, invis=invis, nvis=invis.copy(), side=side, E0=E0,
                vstart=vstart, vloss=vloss, cc=cc)


def run_dwell(B, b, edges, up_, dn_, te, rate, check, *, masks=MASKS, th=None, horizon=ta.HORIZON,
              block=ta.BLOCK, device="cuda:0", steps=None, frozen=False, dqf=0., handoff=True):
    th = th or load_thresholds()
    clocks = clock_list(th)
    if FINE % rate:
        raise ValueError("rate must divide the fine grid")
    n, M, NC = len(B["cell"]), len(masks), len(clocks)
    if M > 30:
        raise ValueError("mask bits")
    hs = host_state(B, b, edges, clocks, masks)
    agg, per = t97.tables_te(te)
    tab = wp.array(agg, dtype=wp.vec3, device=device)
    te2, td2, tt2 = (wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3))
    ia = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=device)
    fa = lambda x: wp.array(np.asarray(x, np.float64), dtype=wp.float64, device=device)
    cc = np.array(hs["cc"])
    cl_w = np.array([c["wl"]+c["wh"] for c in clocks])
    qt = np.array([th["sets"][s] for s in SETS])
    st0 = hs["st"]
    vs = wp.array(np.asarray(B["U0"], np.float32), dtype=wp.vec3, device=device)
    status = ia(st0)
    side_at = ia(np.where(st0 == 3, hs["side0"], -1))
    step_at = wp.zeros((n, M), dtype=int, device=device)
    y32 = np.sum(np.asarray(B["U0"], np.float32).astype(float)**2, axis=1).astype(np.float32)
    ystop = wp.array(np.where(st0 == 3, y32[:, None], 0.).astype(np.float32), dtype=float, device=device)
    base64 = wp.zeros((n, 5), dtype=wp.float64, device=device)
    snap64 = wp.zeros((n, 5*M), dtype=wp.float64, device=device)
    fatal = wp.zeros(n, dtype=int, device=device)
    cell = ia(B["cell"])
    R = np.asarray(up_)[B["shell"], B["cell"]]+np.asarray(dn_)[B["shell"], B["cell"]]
    wait = fa(-np.log(np.asarray(B["wait_u"]))/R)
    jumps = wp.zeros(n, dtype=int, device=device)
    thr = fa(B["thr"])
    uth = fa(np.exp(-np.asarray(B["thr"])))
    z2 = lambda: wp.zeros((n, NC), dtype=wp.float64, device=device)
    dcur, cum, wx = z2(), z2(), z2()
    sgn, uv = fa(hs["sgn"]), fa(hs["uv"])
    eent = fa(np.repeat(hs["E0"][:, None], NC, 1))
    invis, nvis, side = ia(hs["invis"]), ia(hs["nvis"]), ia(hs["side"])
    vstart = wp.zeros((M, 6), dtype=int, device=device)
    vloss = wp.zeros((M, 6), dtype=int, device=device)
    args_cl = [ia(cc[:, 0]), ia(cc[:, 1]), ia(cc[:, 2]), ia(cc[:, 3]), ia(cc[:, 4]), fa([c["k0"] for c in clocks]),
               fa(cl_w), fa([c["p"] for c in clocks]), NC]
    args_mk = [ia([x["kind"] for x in masks]), ia([x["cl"] for x in masks]), ia([x["law"] for x in masks]),
               ia([x["set"] for x in masks]), fa([x["tm"] for x in masks]), M]
    qd = wp.array(qt, dtype=wp.float64, device=device)
    tsd = fa(B["tstar"])
    sh = ia(B["shell"])
    up, dn = fa(up_), fa(dn_)
    m = FINE//rate
    total = steps if steps is not None else horizon*rate
    done = 0
    for s0 in range(0, total, block):
        if (s0//block) % 8 == 0:
            wp.synchronize_device(device)
            check()
            if s0 and (fatal.numpy().any() or not (status.numpy() == 0).any()):
                break
        wp.launch(dwell_step, dim=n, inputs=[vs, status, step_at, ystop, side_at, base64, snap64, fatal, cell, wait,
                                             jumps, thr, uth, sh, tsd, up, dn, dcur, cum, wx, sgn, uv, eent, invis,
                                             nvis, side, *args_cl, *args_mk, qd, NU, vstart, vloss, tab, te2, td2,
                                             tt2, band.stream("speed", b), band.stream("jump", b), vstream(b), s0,
                                             min(block, total-s0), m, 1./rate, 1./math.sqrt(m), 1., int(handoff),
                                             float(ta.Y_H), float(ta.ULIM**2), int(frozen), wp.float64(dqf)], device=device)
        done = s0+min(block, total-s0)
    wp.synchronize_device(device)
    out = dict(v=vs.numpy().astype(float), status=status.numpy(), step=step_at.numpy(), ystop=ystop.numpy(),
               side=side_at.numpy(), base64=base64.numpy(), snap64=snap64.numpy(), fatal=fatal.numpy(),
               cell=cell.numpy(), jumps=jumps.numpy(), steps_run=done, nvis=nvis.numpy(), cum=cum.numpy(),
               vstart=vstart.numpy()+hs["vstart"], vloss=vloss.numpy()+hs["vloss"])
    if out["fatal"].any():
        raise ValueError(f"fatal paths: {int((out['fatal'] != 0).sum())}")
    return out


def summarise(B, out, rate, masks=MASKS):
    v = band.summarise(B, out, rate, masks)
    for k, m_ in enumerate(masks):
        row = v["masks"][m_["name"]]
        lost = (out["status"][:, k] == 3) & (out["step"][:, k] > 0)
        Ew = TI*out["ystop"][:, k].astype(float)
        row["loss_E_energy"] = np.histogram(Ew[lost], bins=band.E_BINS, weights=Ew[lost])[0].tolist()
        row["visits_started"] = np.asarray(out["vstart"][k]).tolist()
        row["visits_lost"] = np.asarray(out["vloss"][k]).tolist()
        if m_["kind"] == 1:
            row["visits_per_path"] = float(out["nvis"][:, m_["cl"]].mean())
    v["clock_mean_ms"] = out["cum"].mean(0).tolist()
    return v


# ---------------------------------------------------------------- units

def unit_key(te, rate, b):
    return f"prod/{te:g}/{rate}/{b}"


def solve_unit(key, check):
    _, te, rate, b = key.split("/")
    te, rate, b = float(te), int(rate), int(b)
    edges, up, dn = band.shell_rates(band.load_tables()["tables"]["1"])
    B = band.births(b, band.BATCH, edges)
    t0 = monotonic()
    out = run_dwell(B, b, edges, up, dn, te, rate, check)
    sec = monotonic()-t0
    v = summarise(B, out, rate)
    v.update(key=key, te_keV=te, rate=rate, batch=b, gpu_seconds=sec)
    return v


@lru_cache(maxsize=None)
def compute_identity():
    parts = [HERE.read_text(encoding="utf-8").split(GATES_MARK)[0], str(band.compute_identity()),
             THRESH.read_text(encoding="utf-8") if THRESH.exists() else ""]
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


def store(key, values, seconds):
    data = encode(json.loads(json.dumps(dict(key=key, values=values, seconds=seconds, compute=compute_identity()),
                                        default=float)))
    commit(CACHE/"units"/unit_file(key), data)
    commit(BACKUP/"units"/unit_file(key), data)


def keys():
    """Production at 1024 steps per tau* (the finest: T-297's noise grid FINE = 1024 per tau*), then the step check
    at 512 on batch 0."""
    return [unit_key(te, 1024, b) for b in range(band.BATCHES) for te in band.TE_KEV] + \
           [unit_key(te, 512, 0) for te in band.TE_KEV]


# ---------------------------------------------------------------- gates (GPU)

GATE_N = 16384


def sub(B, n):
    N = len(B["cell"])
    return {k: (v[:n] if isinstance(v, np.ndarray) and v.shape[:1] == (N,) else v) for k, v in B.items()}


def compare(a, ka, b_, kb):
    """Per-path agreement of mask ka of run a with mask kb of run b_."""
    sa, sb = a["status"][:, ka], b_["status"][:, kb]
    pa, pb = a["step"][:, ka], b_["step"][:, kb]
    ya, yb = a["ystop"][:, ka], b_["ystop"][:, kb]
    xa, xb = a["snap64"][:, 5*ka:5*ka+5], b_["snap64"][:, 5*kb:5*kb+5]
    lost_a, lost_b = sa == 3, sb == 3
    same = (sa == sb) & (pa == pb)
    bit = same & (ya == yb) & np.all(xa == xb, axis=1)
    Ea = np.where(lost_a, ya.astype(float), 0.).sum()
    Eb = np.where(lost_b, yb.astype(float), 0.).sum()
    E0 = len(sa)*ta.E_MONO/TI
    return dict(paths=len(sa), same_status_step=float(same.mean()), same_status=float((sa == sb).mean()),
                bitwise=float(bit.mean()), lost_a=int(lost_a.sum()), lost_b=int(lost_b.sum()),
                f_g_diff_points=float(100*(Ea-Eb)/E0))


PAIRS = [(nm, "black_C") for nm in ("zero_cum", "zero_walk", "zero_reset", "zero_redraw", "zero_nobuffer")] + \
        [(nm, "closed") for nm in ("inf_cum", "inf_walk", "inf_reset", "inf_redraw", "closed")] + [("k1_exp", "k1")]


def gate_paths(check, te):
    """Zero threshold = T-307 black C, infinite = closed, law (i) with the exponential threshold on C- = T-307 k1.
    (a) Frozen speed (energy held at birth, dq = 1e-3 per step, 4096 steps): the pitch, clock and kill logic alone,
    which must agree bit for bit. (b) Full paths to handoff: the speed update is T-297's text, but nvcc contracts
    FP32 products differently in this kernel than in T-307's (as T-307 found against T-297), so velocities differ by
    an ulp; a jump that completes near a step boundary then lands one step earlier or later, while the cell sequence
    (Philox by jump number) is unchanged. Roundoff identity: every one-step velocity within 2 ulp of the birth
    speed, statuses equal on at least 99.9% of paths, the closed stop step equal on at least 99%, |f_g| shift at most
    0.01 point."""
    edges, up, dn = band.shell_rates(band.load_tables()["tables"]["1"])
    B = sub(band.births(0, band.BATCH, edges), GATE_N)
    ref_masks = [x for x in band.MASKS if x["name"] in ("closed", "black_C", "k1")]
    st0, side0 = band.prompt_status(B, edges, ref_masks)
    args = (B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn, edges, te,
            band.stream("speed", 0), band.stream("jump", 0), 1024, check)
    ix = {x["name"]: k for k, x in enumerate(GATE_MASKS)}
    rx = {x["name"]: k for k, x in enumerate(ref_masks)}
    fz = dict(steps=4096, frozen=True, dqf=1e-3, handoff=False)
    ref_f = band.run_paths(*args, masks=ref_masks, **fz)
    mine_f = run_dwell(B, 0, edges, up, dn, te, 1024, check, masks=GATE_MASKS, **fz)
    frozen = {a: compare(ref_f, rx[b], mine_f, ix[a]) for a, b in PAIRS}
    ok_frozen = all(r["bitwise"] == 1. for r in frozen.values()) and frozen["zero_cum"]["lost_a"] > 0 \
        and frozen["k1_exp"]["lost_a"] > 0
    v1r = band.run_paths(*args, masks=ref_masks, steps=1)["v"]
    v1m = run_dwell(B, 0, edges, up, dn, te, 1024, check, masks=GATE_MASKS, steps=1)["v"]
    ulp2 = 2*2.**-23*math.sqrt(ta.E_MONO/TI)
    one = dict(v_equal_fraction=float(np.all(v1r == v1m, axis=1).mean()), v_max_abs=float(np.max(np.abs(v1r-v1m))),
               two_ulp=ulp2)
    ref = band.run_paths(*args, masks=ref_masks)
    mine = run_dwell(B, 0, edges, up, dn, te, 1024, check, masks=GATE_MASKS)
    full = {a: compare(ref, rx[b], mine, ix[a]) for a, b in PAIRS}
    ok_full = (one["v_max_abs"] <= ulp2 and all(r["same_status"] >= .999 and abs(r["f_g_diff_points"]) <= .01
                                                 for r in full.values())
               and full["closed"]["same_status_step"] >= .99)
    return dict(te_keV=te, frozen=frozen, frozen_bitwise=bool(ok_frozen), one_step=one, full=full,
                full_bitwise=bool(all(r["bitwise"] == 1. for r in full.values())), full_roundoff=bool(ok_full),
                passed=bool(ok_frozen and ok_full), visits_started_zero=int(mine["vstart"][ix["zero_cum"]].sum()))


def reporter(title, keys_, gpu=True):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=gpu,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys_, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


GATE_KEYS = ["gate_30", "gate_24"]


def run(batches=None, check512=None):
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = [k for k in keys() if (batches is None or k.split("/")[2] == "512" or int(k.split("/")[3]) < batches)
            and (check512 is None or k.split("/")[2] != "512" or k.split("/")[1] in check512)]
    pause, rep, check = reporter("t311_alpha_dwell", GATE_KEYS+todo)
    if pause.requested():
        return 3
    wp.init()
    verify_rng("cuda:0")
    t0 = monotonic()
    g = json.loads(GATES.read_bytes()) if GATES.exists() else {}
    if g.get("compute") != compute_identity():
        g = dict(compute=compute_identity(), seconds={})
    try:
        for gk, te in zip(GATE_KEYS, band.TE_KEV):
            check()
            if gk in g:
                rep.unit_done("Units", gk, already=True)
                continue
            rep.unit_started("Units", gk)
            t = monotonic()
            g[gk] = gate_paths(check, te)
            g["seconds"][gk] = monotonic()-t
            band.write_json(GATES, g, BACKUP/"gates.json")
            rep.unit_done("Units", gk)
            print(f"gate {gk}: passed {g[gk]['passed']} frozen bitwise {g[gk]['frozen_bitwise']} full bitwise {g[gk]['full_bitwise']} roundoff {g[gk]['full_roundoff']} in {g['seconds'][gk]:.1f} s",
                  flush=True)
            print(json.dumps(g[gk]), flush=True)
            if not g[gk]["passed"]:
                rep.close(state="failed", message=f"gate {gk} failed")
                return 1
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t = monotonic()
                store(key, solve_unit(key, check), monotonic()-t)
                rep.unit_done("Units", key)
                print(f"unit {key}: {monotonic()-t:.1f} s", flush=True)
            else:
                rep.unit_done("Units", key, already=True)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    print(f"done: {len(todo)} units in {monotonic()-t0:.1f} s", flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("thresholds", "run"))
    parser.add_argument("--batches", type=int, default=None)       # cap: production batches per temperature
    parser.add_argument("--check512", default=None)                # cap: temperatures for the 512 step check, e.g. 30
    a = parser.parse_args()
    mode = a.mode
    if mode == "run":
        return run(a.batches, None if a.check512 is None else a.check512.split(","))
    return dict(thresholds=thresholds, run=run)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
