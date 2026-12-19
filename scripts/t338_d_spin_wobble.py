"""T-338: the deuteron's near-gyro-resonant spin wobble.  A one-number rule for which fields keep D polarised.

An ion gyrating across a field whose direction varies sees that direction oscillate at its gyro-frequency Omega.
Split the transverse field-direction oscillation along the orbit into a part co-rotating with the gyration (and with
the spin precession, both clockwise about b for positive ions with positive gamma) of amplitude a_co and a
counter-rotating part a_ctr.  Small-angle prediction for a spin that starts along the local field:
    tilt(t) = F1 (e^{-i Omega t} - e^{-i w_s t}) + F2 (e^{+i Omega t} - e^{-i w_s t}),
    F1 = a_co Omega/(w_s - Omega),  F2 = a_ctr Omega/(w_s + Omega),
so the gyrophase-averaged loss of projection (tilt^2/2) is 2 F1^2 sin^2((Omega - w_s) t/2) + 2 F2^2 sin^2(...),
time average F1^2 + F2^2.  A field direction turning steadily at w_t (transit through a bend) gives F = w_t/w_s.
With w_s/Omega = 0.857 (D) and 8.92 (T).

Parts (all static fields, no collisions, no E; geometry-free kernel scripts/spin_push.py, CPU Warp FP64):
  slab   B = B0 (0, sin(x/L), cos(x/L)): constant magnitude, direction turning with x; linear oscillation,
         a_co = a_ctr = delta/2 with delta = rho/L.
  screw  B = B0 (-y/L, x/L, 1) (h = +1, curl type, pure co-rotating, a_co = delta) and B0 (x/L, -y/L, 1)
         (h = -1, strain type, pure counter-rotating): the handedness test.
  tor    B = B0 R0/r e_phi: direction turns along the parallel motion only; delta = v_par/(Omega R0).
  hill   T-336 guide field at B_t = 1.5 T, non-crossing ions at 0.1 us, measured loss against the rule.
The problems are scale-free (non-relativistic): L = R0 = 1 m and the speed sets delta.

Modes: run (CPU; all parts, the step-halving and uniform gates, the applied table) -> findings/t338_d_spin_wobble.json.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import spin_push as SP  # noqa: E402

ROOT = HERE.parents[1]
OUT = ROOT/"findings/t338_d_spin_wobble.json"
MIRROR = Path("<mirror>/t338")
DELTAS = (.003, .01, .03, .1, .2, .3)
B0S = (1.5, 3.)
NPH = 4
PERIODS = 200
SPP = 512
SAMPLE = 16
KEV = 1.602176634e-16


def freqs(sp, B):
    m, g = SP.SPECIES[sp]
    return SP.E_CHARGE*B/m, g*B


# ---------------------------------------------------------------- fields

def wp_fields():
    import warp as wp

    @wp.func
    def slab_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
        u = x[0]/p[1]
        return wp.vec3d(wp.float64(0.0), p[0]*wp.sin(u), p[0]*wp.cos(u))

    @wp.func
    def screw_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
        if p[2] > wp.float64(0.0):
            return wp.vec3d(-p[0]*x[1]/p[1], p[0]*x[0]/p[1], p[0])
        return wp.vec3d(p[0]*x[0]/p[1], -p[0]*x[1]/p[1], p[0])

    @wp.func
    def tor_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
        r2 = x[0]*x[0]+x[1]*x[1]
        s = p[0]*p[1]/r2
        return wp.vec3d(-x[1]*s, x[0]*s, wp.float64(0.0))
    return dict(slab=slab_b, screw=screw_b, tor=tor_b)


def b_np(geom, x, p):
    X, Y, Z = x[..., 0], x[..., 1], x[..., 2]
    if geom == "slab":
        u = X/p[1]
        return np.stack([0*u, p[0]*np.sin(u), p[0]*np.cos(u)], -1)
    if geom == "screw":
        if p[2] > 0:
            return np.stack([-p[0]*Y/p[1], p[0]*X/p[1], p[0]+0*X], -1)
        return np.stack([p[0]*X/p[1], -p[0]*Y/p[1], p[0]+0*X], -1)
    r2 = X*X+Y*Y
    s = p[0]*p[1]/r2
    return np.stack([-Y*s, X*s, 0*X], -1)


def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def basis(b, ref):
    e1 = unit(ref-np.sum(ref*b, -1, keepdims=True)*b)
    return e1, np.cross(b, e1)


# ---------------------------------------------------------------- prediction (small angle)

def handed(J, b, rho):
    """Co- and counter-rotating amplitudes of the field-direction swing over a gyro-orbit of radius rho.
    J[..., i, j] = d bhat_i / d x_j."""
    ref = np.where(np.abs(b[..., :1]) < .9, np.array([1., 0., 0.]), np.array([0., 1., 0.]))
    e1, e2 = basis(b, ref)
    D1 = np.einsum("...ij,...j->...i", J, e1)
    D2 = np.einsum("...ij,...j->...i", J, e2)
    d1 = np.sum(D1*e1, -1)+1j*np.sum(D1*e2, -1)
    d2 = np.sum(D2*e1, -1)+1j*np.sum(D2*e2, -1)
    return rho*np.abs(d1-1j*d2)/2, rho*np.abs(d1+1j*d2)/2, rho*np.sqrt(np.abs(d1)**2+np.abs(d2)**2)


def predict(a_co, a_ctr, w_t, Om, ws, t=None):
    F1 = a_co*Om/(ws-Om)
    F2 = a_ctr*Om/(ws+Om)
    Ft = w_t/ws
    if t is None:
        return F1**2+F2**2+Ft**2
    return (2*F1**2*np.sin((Om-ws)*t/2)**2+2*F2**2*np.sin((Om+ws)*t/2)**2+2*Ft**2*np.sin(ws*t/2)**2)


def jac_bhat(fb, x, h=1e-6):
    J = np.empty(x.shape+(3,))
    for j in range(3):
        d = np.zeros(3)
        d[j] = h
        J[..., :, j] = (unit(fb(x+d))-unit(fb(x-d)))/(2*h)
    return J


# ---------------------------------------------------------------- simulation

def initial(geom, sp, B0, deltas, nph):
    Om, _ = freqs(sp, B0)
    xs, vs, ds, ph = [], [], [], []
    for d in deltas:
        for k in range(nph if geom != "tor" else 1):
            f0 = 2*math.pi*k/nph
            if geom == "tor":
                x = np.array([1., 0., 0.])
                v = np.array([0., d*Om*1., 0.])
            else:
                rho = d*1.
                x = np.array([rho*math.cos(f0), rho*math.sin(f0), 0.])
                v = rho*Om*np.array([math.sin(f0), -math.cos(f0), 0.])
            xs.append(x); vs.append(v); ds.append(d); ph.append(f0)
    return np.array(xs), np.array(vs), np.array(ds), np.array(ph)


def simulate(P, geom, params, sp, x, v, spp=SPP, periods=PERIODS, sample=SAMPLE, reverse=True):
    B0 = params[0]
    Om, ws = freqs(sp, B0)
    fb = lambda y: b_np(geom, y, params)
    if geom != "tor":                            # start perpendicular to the local field, speed kept
        b = unit(fb(x))
        sp_ = np.linalg.norm(v, axis=1, keepdims=True)
        v = unit(v-np.sum(v*b, 1, keepdims=True)*b)*sp_
    s0 = unit(fb(x))
    n = len(x)
    dt = 2*math.pi/Om/spp
    st = P.state(x, v, sp, params=params, device="cpu")
    ns = spp*periods//sample
    tilt = np.empty((ns, n))
    loss = np.empty((ns, n))
    cpl = np.empty((ns, n), complex)
    ref = np.array([0., 0., 1.]) if geom == "tor" else np.array([1., 0., 0.])
    for k in range(ns):
        P.advance(st, dt, sample)
        xs, q = st.x.numpy(), st.q.numpy()
        s = SP.rotate(q, s0)
        b = unit(fb(xs))
        c = np.sum(s*b, 1)
        tv = s-c[:, None]*b
        tilt[k] = np.arctan2(np.linalg.norm(np.cross(s, b), axis=1), c)
        loss[k] = 1-c
        e1, e2 = basis(b, np.broadcast_to(ref, b.shape))
        cpl[k] = np.sum(tv*e1, 1)+1j*np.sum(tv*e2, 1)
    out = dict(t=(np.arange(ns)+1)*sample*dt, tilt=tilt, loss=loss, cpl=cpl, Om=Om, ws=ws, dt=dt)
    if reverse:
        P.advance(st, -dt, spp*periods)
        xs, q = st.x.numpy(), st.q.numpy()
        out["rev_x"] = float(np.abs(xs-x).max()/np.abs(x).max())
        out["rev_s"] = float(np.abs(SP.rotate(q, s0)-s0).max())
    return out


def amp(cpl, t, w):
    win = np.sin(math.pi*np.arange(len(t))/(len(t)-1))**2
    return np.abs(np.sum(win[:, None]*cpl*np.exp(1j*w*t)[:, None], 0)/win.sum())


def beat(loss, t, Om):
    y = loss-loss.mean()
    win = np.hanning(len(y))
    nf = 8*len(y)
    F = np.abs(np.fft.rfft(y*win, nf))
    f = np.fft.rfftfreq(nf, t[1]-t[0])*2*math.pi/Om
    m = (f > .03) & (f < .6)
    j = np.argmax(np.where(m, F, 0))
    return float(f[j])


def analyse(r, deltas, ds):
    t, Om, ws = r["t"], r["Om"], r["ws"]
    rows = []
    for d in deltas:
        sel = ds == d
        L, T_, C = r["loss"][:, sel], r["tilt"][:, sel], r["cpl"][:, sel]
        h = len(t)//2
        rows.append(dict(delta=d, loss_mean=float(L.mean()), k=float(L.mean()/d**2), tilt_mean=float(T_.mean()/d),
                         tilt_peak=float(T_.max()/d), co=float(amp(C, t, Om).mean()/d),
                         ctr=float(amp(C, t, -Om).mean()/d), free=float(amp(C, t, ws).mean()/d),
                         dc=float(amp(C, t, 0.).mean()/d), half_ratio=float(L[h:].mean()/L[:h].mean()),
                         peak_half_ratio=float(T_[h:].max()/T_[:h].max()),
                         beat_over_Om=beat(L.mean(1), t, Om)))
    return rows


def theory(geom, sp, h=1):
    Om, ws = freqs(sp, 1.)
    r = ws/Om
    if geom == "slab":
        F1, F2 = .5/abs(r-1), .5/(r+1)
    elif geom == "screw":
        F1, F2 = (1/abs(r-1), 0.) if h > 0 else (0., 1/(r+1))
    else:
        return dict(dc=1/r, k=1/r**2, peak=2/r, beat=r)
    return dict(co=F1, ctr=F2, k=F1**2+F2**2, peak=2*(F1+F2), beat=abs(1-r), ratio=r)


def fit(rows, small=.03):
    sm = [x for x in rows if x["delta"] <= small]
    k = float(np.mean([x["k"] for x in sm]))
    out = dict(k_small=k, co_small=float(np.mean([x["co"] for x in sm])),
               ctr_small=float(np.mean([x["ctr"] for x in sm])), dc_small=float(np.mean([x["dc"] for x in sm])),
               tilt_peak_small=float(np.mean([x["tilt_peak"] for x in sm])))
    brk = [x["delta"] for x in rows if abs(x["k"]/k-1) > .1]
    out["small_angle_breaks_at"] = min(brk) if brk else None
    return out


def thresholds(rows, levels=(.01, .1)):
    d = np.log([x["delta"] for x in rows])
    l = np.log([x["loss_mean"] for x in rows])
    res = {}
    for lv in levels:
        if np.log(lv) > l.max():
            res[f"{lv:g}"] = None
        else:
            res[f"{lv:g}"] = float(np.exp(np.interp(np.log(lv), l, d)))
    return res


# ---------------------------------------------------------------- Hill / T-336 part

def hill_part():
    import t331_hill_spin as H
    import t336_guide_field as G
    U = ROOT/"logs/t336/units"
    bt, prof = 1.5, "lin"
    fb = lambda y: G.bfield(y, bt, prof)
    t = 1e-7
    res = {}
    allm, allp, allw, allpa = {"D": [], "T": []}, {"D": [], "T": []}, {"D": [], "T": []}, {"D": [], "T": []}
    wtot = {"D": 0., "T": 0.}
    consistent = True
    for g in range(H.NSCR//H.GROUP):
        Z = dict(np.load(U/f"lin1.5_dt0.1ns_std_g{g}.npz"))
        x0, n = Z["x0"], len(Z["x0"])
        srcs = [H.source(s) for s in range(g*H.GROUP, (g+1)*H.GROUP)]
        consistent &= bool(np.array_equal(np.concatenate([s["x0"] for s in srcs]), x0))
        w0 = H.pres(x0)**2/(Z["qx"]*H.INT_P2)
        b0 = fb(x0)
        Bm = np.linalg.norm(b0, axis=1)
        bh0 = b0/Bm[:, None]
        J = jac_bhat(fb, x0)
        curv = np.linalg.norm(np.einsum("nij,nj->ni", J, bh0), axis=1)
        for sp, sl, vk in (("D", slice(0, n), "vD"), ("T", slice(n, 2*n), "vT")):
            v = np.concatenate([s[vk] for s in srcs])
            m = SP.SPECIES[sp][0]
            vpar = np.sum(v*bh0, 1)
            vperp = np.linalg.norm(v-vpar[:, None]*bh0, axis=1)
            Om, ws = freqs(sp, Bm)
            rho = vperp/Om
            a_co, a_ctr, dl = handed(J, bh0, rho)
            w_t = np.abs(vpar)*curv
            q, x1 = Z["s1_q"][sl], Z["s1_x"][sl]
            keep = (Z["s1_flips"][sl] == 0) & Z["s1_alive"][sl].astype(bool)
            b1 = unit(fb(x1))
            d = SP.rotate_back(q, b1)
            meas = 1-np.sum(d*bh0, 1)
            pred = predict(a_co, a_ctr, w_t, Om, ws, t)
            pavg = predict(a_co, a_ctr, w_t, Om, ws)
            allm[sp].append(meas[keep]); allp[sp].append(pred[keep]); allw[sp].append(w0[keep])
            wtot[sp] += float(w0.sum())
            allpa[sp].append(np.stack([dl, a_co, a_ctr, w_t/Om, Bm, pavg], 1)[keep])
    for sp in ("D", "T"):
        m_, p_, w_ = np.concatenate(allm[sp]), np.concatenate(allp[sp]), np.concatenate(allw[sp])
        X = np.concatenate(allpa[sp])
        q = np.quantile(p_, np.linspace(0, 1, 11))
        bins = []
        for lo, hi in zip(q[:-1], q[1:]):
            s = (p_ >= lo) & (p_ <= hi)
            bins.append(dict(pred=float(np.sum(w_[s]*p_[s])/w_[s].sum()), meas=float(np.sum(w_[s]*m_[s])/w_[s].sum()),
                             n=int(s.sum())))
        res[sp] = dict(n_noncrossing=int(len(m_)), weight_share=float(w_.sum()/wtot[sp]),
                       measured=float(np.sum(w_*m_)/w_.sum()), predicted=float(np.sum(w_*p_)/w_.sum()),
                       predicted_time_avg=float(np.sum(w_*X[:, 5])/w_.sum()),
                       corr=float(np.corrcoef(m_, p_)[0, 1]),
                       median_delta=float(np.median(X[:, 0])), median_a_co=float(np.median(X[:, 1])),
                       median_a_ctr=float(np.median(X[:, 2])), median_transit=float(np.median(X[:, 3])),
                       median_B=float(np.median(X[:, 4])), deciles=bins)
    res["source_consistent"] = consistent
    return res


# ---------------------------------------------------------------- applied table (estimates)

def applied(k_g, thr):
    """Hand applications of the small-angle rule; inputs are estimates."""
    rows = []

    def row(name, sp, B, Eperp_keV, Epar_keV, a_co, a_ctr, w_t_fn, note):
        m = SP.SPECIES[sp][0]
        Om, ws = freqs(sp, B)
        rho = math.sqrt(2*Eperp_keV*KEV/m)/Om
        vpar = math.sqrt(2*Epar_keV*KEV/m)
        ac, ar, dl = a_co(rho), a_ctr(rho), None
        wt = w_t_fn(vpar)
        loss = float(predict(ac, ar, wt, Om, ws))
        rows.append(dict(case=name, species=sp, B=B, rho_mm=rho*1e3, a_co=ac, a_ctr=ar, transit=wt/Om,
                         loss_time_avg=loss, note=note))
    for sp in ("D", "T"):
        row("3 T straight central cell", sp, 3., 30., 15., lambda r: 0., lambda r: 0., lambda v: 0.,
            "uniform direction (ripple not included)")
        for ell in (2., 5.):
            g = math.log(25/3)/ell                            # B'/B for an exponential 3 -> 25 T flare of length ell
            row(f"T-289 flare 3->25 T, r = 1 m, exponential length {ell:g} m", sp, 3., 30., 15.,
                lambda r, g=g: r*g/2, lambda r: 0., lambda v, g=g: v*1.*(g/2)**2,
                "paraxial b_perp = -(r/2)(B'/B) r_hat: divergence pattern, co-rotating, a_co = rho B'/(2B); "
                "field-line curvature r (B'/2B)^2; evaluated at the 3 T end")
        row("bend of 10 m radius at 3 T", sp, 3., 30., 15., lambda r: 0., lambda r: 0., lambda v: v/10.,
            "direction turns only along the parallel motion")
    # Hill FRC (T-331 field, B_t = 0) away from the null, T-331 source, 12 keV
    import t331_hill_spin as H
    src = H.source(0)
    x0 = src["x0"]
    w0 = H.pres(x0)**2/(src["qx"]*H.INT_P2)
    b = H.bfield(x0)
    Bm = np.linalg.norm(b, axis=1)
    bh = b/Bm[:, None]
    J = jac_bhat(H.bfield, x0)
    curv = np.linalg.norm(np.einsum("nij,nj->ni", J, bh), axis=1)
    hill = {}
    for sp, vk in (("D", "vD"), ("T", "vT")):
        v = src[vk]
        vpar = np.sum(v*bh, 1)
        Om, ws = freqs(sp, Bm)
        rho = np.linalg.norm(v-vpar[:, None]*bh, axis=1)/Om
        a_co, a_ctr, dl = handed(J, bh, rho)
        pl = predict(a_co, a_ctr, np.abs(vpar)*curv, Om, ws)
        out = {}
        for bmin in (1., 2.):
            s = Bm >= bmin
            out[f"B_ge_{bmin:g}T"] = dict(weight_share=float(w0[s].sum()/w0.sum()), median_delta=float(np.median(dl[s])),
                                          loss_time_avg_w=float(np.sum((w0*pl)[s])/w0[s].sum()),
                                          share_above_1pct=float(np.sum(w0[s]*(pl[s] > .01))/w0[s].sum()))
        hill[sp] = out
    return rows, hill


# ---------------------------------------------------------------- run

def mode_run(args):
    import warp as wp
    from opentrap.runctl import lower_priority
    lower_priority()
    wp.init()
    t00 = time.perf_counter()
    F = wp_fields()
    P = {g: SP.Pusher(f) for g, f in F.items()}
    res = dict(test="T-338", status="PRELIMINARY", deltas=DELTAS, periods=PERIODS, steps_per_period=SPP,
               theory={}, runs={}, fits={}, gates={})
    # gate: uniform field (slab with L huge) gives no tilt
    x, v, ds, _ = initial("slab", "D", 3., (.1,), NPH)
    r = simulate(P["slab"], "slab", (3., 1e15), "D", x, v, periods=20, reverse=False)
    res["gates"]["uniform_max_tilt"] = float(r["tilt"].max())
    cases = [("slab", (1.,), B0S), ("screw", (1., 1.), (3.,)), ("screw", (1., -1.), (3.,)), ("tor", (1.,), B0S)]
    for geom, extra, b0s in cases:
        for B0 in b0s:
            for sp in ("D", "T"):
                tag = f"{geom}{'' if geom != 'screw' else ('+' if extra[1] > 0 else '-')}_{B0:g}T_{sp}"
                x, v, ds, _ = initial(geom, sp, B0, DELTAS, NPH)
                r = simulate(P[geom], geom, (B0,)+extra, sp, x, v)
                rows = analyse(r, DELTAS, ds)
                res["runs"][tag] = dict(rows=rows, rev_x=r["rev_x"], rev_s=r["rev_s"])
                res["fits"][tag] = dict(fit(rows), thresholds=thresholds(rows))
                res["theory"][tag] = theory(geom, sp, extra[1] if geom == "screw" else 1)
                print(tag, json.dumps(res["fits"][tag]), flush=True)
    # gate: halve the step (slab, 3 T, both species)
    hg = {}
    for sp in ("D", "T"):
        x, v, ds, _ = initial("slab", sp, 3., DELTAS, NPH)
        r = simulate(P["slab"], "slab", (3., 1.), sp, x, v, spp=2*SPP, sample=2*SAMPLE, reverse=False)
        rows = analyse(r, DELTAS, ds)
        base = res["runs"][f"slab_3T_{sp}"]["rows"]
        hg[sp] = dict(k=max(abs(a["k"]/b["k"]-1) for a, b in zip(rows, base)),
                      co=max(abs(a["co"]/b["co"]-1) for a, b in zip(rows, base)))
    res["gates"]["step_halving_max_rel"] = hg
    res["gates"]["ok"] = bool(res["gates"]["uniform_max_tilt"] < 1e-9 and
                              all(v_ < .01 for d in hg.values() for v_ in d.values()))
    res["hill"] = hill_part()
    res["applied"], res["applied_hill"] = applied(res["fits"]["slab_3T_D"]["k_small"],
                                                  res["fits"]["slab_3T_D"]["thresholds"])
    res["cpu_s"] = time.perf_counter()-t00
    OUT.write_text(json.dumps(res, indent=1, default=float), encoding="utf8")
    MIRROR.mkdir(parents=True, exist_ok=True)
    (MIRROR/OUT.name).write_bytes(OUT.read_bytes())
    print(json.dumps(dict(gates=res["gates"], cpu_s=res["cpu_s"]), indent=1))
    return 0 if res["gates"]["ok"] else 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    args = ap.parse_args()
    return mode_run(args)


if __name__ == "__main__":
    sys.exit(main())
