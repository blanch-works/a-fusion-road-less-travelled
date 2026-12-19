"""T-336: how much toroidal (guide) field at the Hill null keeps reaction-weighted D-T spin alignment?

Kinematic field model (no equilibrium consistency claimed; the pressure law and the poloidal field are T-331's):
B = Hill (T-231) + B_phi e_phi inside the separatrix, with
    'lin'  : B_phi = B_t (r_null / r) y        y = psi/psi_null = 4 r^2 (1 - h)/a^2   (zero on the axis and the separatrix)
    'sqrt' : B_phi = B_t (r_null / r) sqrt(y)  (sensitivity; finite magnitude on the axis)
and zero outside; r_null = a/sqrt(2), so B_phi = B_t on the null ring.  B_phi is axisymmetric, so P_phi is still
conserved.  Source sampling, pairs, scrambles, meshes and score are T-331's (imported, not copied).

A crossing diagnostic on one scramble (4,096 pairs, fine mesh, 20 us) carries a spin vector prepared along the local
field and records, at every B_z sign change, the transverse field b = sqrt(B_r^2 + B_phi^2) (and its two parts), the
rate abs(dB_z/dt) along the orbit, and the projection on the local field at the largest abs(B_z) since the previous
crossing; the projection after a crossing is the next segment's.  The per-crossing loss is fitted to the
Landau-Zener form p = exp(-kappa pi gamma b^2 / (2 abs(Bdot))), projection factor 1 - 2p.

Modes: gates (CPU), time (GPU chunk), run (GPU, RunReporter, checkpoint per B_t, mesh and scramble group, PAUSE),
score (CPU).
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
import t331_hill_spin as H  # noqa: E402

ROOT = HERE.parents[1]
UNITS = ROOT/"logs/t336/units"
OUT = ROOT/"findings/t336_guide_field.json"
MIRROR = Path("<mirror>/t336")
B0, A, C_LEN = H.B0, H.A, H.C_LEN
R_NULL = A/math.sqrt(2)
BTS = (0., .05, .1, .2, .3, .5, .75, 1., 1.5)
CONFIGS = [("lin", b) for b in BTS]+[("sqrt", .3), ("sqrt", 1.)]
SNAP = (0., .1, 1., 5., 20.)
SNAP_LONG = (0., .1, 1., 5., 20., 100.)
KREC = 48
CAP_S = 45*60


def cname(prof, bt):
    return f"{prof}{bt:g}"


# ---------------------------------------------------------------- fields

def bfield(x, bt, prof):
    b = H.bfield(x)
    X, Y = x[..., 0], x[..., 1]
    r2 = X*X+Y*Y
    h = H.h_of(x)
    inside = h < 1
    if prof == "lin":
        amp = bt*R_NULL*4*(1-h)/A**2                         # B_phi / r
    else:
        r = np.sqrt(np.maximum(r2, 1e-300))
        amp = bt*R_NULL*2*np.sqrt(np.maximum(1-h, 0))/(A*r)
    amp = np.where(inside, amp, 0.)
    return b+np.stack([-Y*amp, X*amp, np.zeros_like(X)], -1)


def wp_funcs():
    import warp as wp

    @wp.func
    def guide_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
        b0 = p[0]
        a2 = p[1]*p[1]
        c2 = p[2]*p[2]
        r2 = x[0]*x[0]+x[1]*x[1]
        h = r2/a2+x[2]*x[2]/c2
        bz = b0*(wp.float64(2.0)*r2/a2+x[2]*x[2]/c2-wp.float64(1.0))
        bx = -b0*x[0]*x[2]/c2
        by = -b0*x[1]*x[2]/c2
        if h < wp.float64(1.0):
            amp = wp.float64(0.0)
            if p[4] == wp.float64(0.0):
                amp = p[3]*p[5]*wp.float64(4.0)*(wp.float64(1.0)-h)/a2
            else:
                r = wp.sqrt(r2)
                if r > wp.float64(0.0):
                    amp = p[3]*p[5]*wp.float64(2.0)*wp.sqrt(wp.float64(1.0)-h)/(p[1]*r)
            bx = bx-x[1]*amp
            by = by+x[0]*amp
        return wp.vec3d(bx, by, bz)

    @wp.func
    def inside(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
        h = (x[0]*x[0]+x[1]*x[1])/(p[1]*p[1])+x[2]*x[2]/(p[2]*p[2])
        if h >= wp.float64(1.0):
            return int(0)
        return int(1)
    return guide_b, inside


def params(bt, prof):
    return (B0, A, C_LEN, bt, 0. if prof == "lin" else 1., R_NULL)


def crossing_kernel(guide_b, inside):
    step_quat = SP.step_quat
    import warp as wp

    @wp.kernel(enable_backward=False, module="unique")
    def cross(x: wp.array(dtype=wp.vec3d), v: wp.array(dtype=wp.vec3d), s: wp.array(dtype=wp.vec3d),
              qm: wp.array(dtype=wp.float64), gam: wp.array(dtype=wp.float64), alive: wp.array(dtype=int),
              ncross: wp.array(dtype=int), bzl: wp.array(dtype=wp.float64), bzmax: wp.array(dtype=wp.float64),
              pmax: wp.array(dtype=wp.float64), rec: wp.array3d(dtype=wp.float64),
              p: wp.array(dtype=wp.float64), dt: wp.float64, steps: int, krec: int):
        i = wp.tid()
        if alive[i] == 0:
            return
        r = x[i]
        u = v[i]
        sv = s[i]
        k = qm[i]
        g = gam[i]
        half = dt*wp.float64(0.5)
        nc = ncross[i]
        last = bzl[i]
        mx = bzmax[i]
        pm = pmax[i]
        for j in range(steps):
            mid = r+u*half
            b = guide_b(mid, wp.float64(0.0), p)
            h_ = b*(k*half)
            w = u+wp.cross(u, h_)
            u = u+wp.cross(w, h_)*(wp.float64(2.0)/(wp.float64(1.0)+wp.dot(h_, h_)))
            r = mid+u*half
            sv = wp.quat_rotate(step_quat(b, g*dt), sv)
            mag = wp.length(b)
            bz = b[2]
            if last*bz < wp.float64(0.0):
                if nc < krec:
                    rr = wp.sqrt(mid[0]*mid[0]+mid[1]*mid[1])
                    br = wp.float64(0.0)
                    bp = wp.float64(0.0)
                    if rr > wp.float64(0.0):
                        br = (b[0]*mid[0]+b[1]*mid[1])/rr
                        bp = (-b[0]*mid[1]+b[1]*mid[0])/rr
                    rec[i, nc, 0] = wp.sqrt(br*br+bp*bp)
                    rec[i, nc, 1] = wp.abs(bz-last)/wp.abs(dt)
                    rec[i, nc, 2] = pm
                    rec[i, nc, 3] = br
                    rec[i, nc, 4] = bp
                    rec[i, nc, 5] = mid[2]
                    rec[i, nc, 6] = rr
                nc = nc+1
                mx = wp.float64(0.0)
            if bz != wp.float64(0.0):
                last = bz
            if wp.abs(bz) >= mx and mag > wp.float64(0.0):
                mx = wp.abs(bz)
                pm = wp.dot(sv, b)/mag
            if inside(r, p) == 0:
                alive[i] = 0
                break
        x[i] = r
        v[i] = u
        s[i] = sv
        ncross[i] = nc
        bzl[i] = last
        bzmax[i] = mx
        pmax[i] = pm
    return cross


# ---------------------------------------------------------------- gates (CPU)

def mode_gates(args):
    from opentrap.runctl import lower_priority
    import warp as wp
    lower_priority()
    wp.init()
    out = {}
    rng = np.random.default_rng(3)
    x = rng.uniform([-1, -1, -5], [1, 1, 5], (20000, 3))
    out["bt0_equals_hill"] = float(np.abs(bfield(x, 0., "lin")-H.bfield(x)).max())
    ring = np.array([[R_NULL*math.cos(t), R_NULL*math.sin(t), 0.] for t in np.linspace(0, 6, 7)])
    out["ring_lin"] = float(np.abs(np.linalg.norm(bfield(ring, .7, "lin"), axis=1)-.7).max())
    out["ring_sqrt"] = float(np.abs(np.linalg.norm(bfield(ring, .7, "sqrt"), axis=1)-.7).max())
    sep = rng.normal(size=(1000, 3))
    sep /= np.sqrt((sep[:, 0]**2+sep[:, 1]**2)/A**2+sep[:, 2]**2/C_LEN**2)[:, None]
    out["separatrix_bphi_lin"] = float(np.abs(bfield(sep*.999999, .7, "lin")-H.bfield(sep*.999999)).max())
    # div B by central differences inside
    xi = x[H.h_of(x) < .9][:2000]
    eps = 1e-6
    div = 0
    for j in range(3):
        d = np.zeros(3)
        d[j] = eps
        div = div+(bfield(xi+d, .7, "lin")[:, j]-bfield(xi-d, .7, "lin")[:, j])/(2*eps)
    out["divB_max"] = float(np.abs(div).max())
    # Warp field against NumPy, and P_phi, speed and spin norm with the guide field (1 us, 256 paths)
    gb, ins = wp_funcs()
    P = SP.Pusher(gb, inside=ins)
    src = H.source(0, 128)
    xx = np.concatenate([src["x0"], src["x0"]])
    vv = np.concatenate([src["vD"], src["vT"]])
    sp = np.array(["D"]*128+["T"]*128)
    res = {}
    for prof, bt in (("lin", 1.), ("sqrt", 1.)):
        st = P.state(xx, vv, sp, params=params(bt, prof), device="cpu")
        P.advance(st, -1e-10, 10000)
        xf, vf, qf, al = st.x.numpy(), st.v.numpy(), st.q.numpy(), st.alive.numpy().astype(bool)
        m = np.where(sp == "D", SP.M_D, SP.M_T)
        Pphi = lambda a_, b_: m*(a_[:, 0]*b_[:, 1]-a_[:, 1]*b_[:, 0])+SP.E_CHARGE*H.PSI_NULL*H.psi_label(a_)
        res[prof] = dict(speed2=float(np.abs(np.sum(vf*vf, 1)/np.sum(vv*vv, 1)-1).max()),
                         qnorm=float(np.abs(np.linalg.norm(qf, axis=1)-1).max()),
                         dPphi=float((np.abs(Pphi(xf, vf)-Pphi(xx, vv))/(m*np.linalg.norm(vv, axis=1)))[al].max()),
                         alive=int(al.sum()))
    out["invariants_1us"] = res
    out["ok"] = bool(out["bt0_equals_hill"] == 0 and out["ring_lin"] < 1e-12 and out["ring_sqrt"] < 1e-12
                     and out["separatrix_bphi_lin"] < 1e-5 and out["divB_max"] < 1e-6
                     and all(r["speed2"] < 1e-9 and r["qnorm"] < 1e-9 and r["dPphi"] < 1e-5 for r in res.values()))
    H.save_json(UNITS/"gates.json", out)
    print(json.dumps(out, indent=1))
    return 0 if out["ok"] else 3


# ---------------------------------------------------------------- GPU

def run_unit(P, cfg, mesh, g, device, check, snaps):
    prof, bt = cfg
    dt = H.MESHES[mesh]
    scr = list(range(g*H.GROUP, (g+1)*H.GROUP))
    srcs = [H.source(s) for s in scr]
    x0 = np.concatenate([s["x0"] for s in srcs])
    vD = np.concatenate([s["vD"] for s in srcs])
    vT = np.concatenate([s["vT"] for s in srcs])
    n = len(x0)
    st = P.state(np.concatenate([x0, x0]), np.concatenate([vD, vT]), np.array(["D"]*n+["T"]*n),
                 params=params(bt, prof), thresholds=H.THR, device=device)
    arrays, done = {}, 0
    t0 = time.perf_counter()
    for k, tus in enumerate(snaps):
        target = int(round(tus*1e-6/dt))
        if target > done:
            P.advance(st, -dt, target-done, chunk=512, check=check)
            done = target
        a = st.numpy()
        for kk in ("x", "q", "alive", "flips"):
            arrays[f"s{k}_{kk}"] = a[kk]
    el = time.perf_counter()-t0
    arrays.update(x0=x0, qx=np.concatenate([s["qx"] for s in srcs]), scr=np.repeat(scr, H.NPAIR))
    tag = f"{cname(prof, bt)}_{mesh}_{'long' if len(snaps) > 5 else 'std'}_g{g}"
    np.savez_compressed(UNITS/f"{tag}.npz", **arrays)
    H.save_json(UNITS/f"{tag}.json", dict(gpu_s=el, pushes=2*n*done, snaps=list(snaps)))
    return el


def run_cross(K, cfg, device, check):
    import warp as wp
    prof, bt = cfg
    src = H.source(0)
    n = len(src["x0"])
    x = np.concatenate([src["x0"], src["x0"]])
    v = np.concatenate([src["vD"], src["vT"]])
    b = bfield(x, bt, prof)
    s0 = b/np.linalg.norm(b, axis=1)[:, None]
    sp = ["D"]*n+["T"]*n
    f = lambda a, d: wp.array(np.ascontiguousarray(a), dtype=d, device=device)
    st = dict(x=f(x, wp.vec3d), v=f(v, wp.vec3d), s=f(s0, wp.vec3d),
              qm=f(np.array([SP.E_CHARGE/SP.SPECIES[c][0] for c in sp]), wp.float64),
              gam=f(np.array([SP.SPECIES[c][1] for c in sp]), wp.float64), alive=f(np.ones(2*n, np.int32), int),
              nc=f(np.zeros(2*n, np.int32), int), bzl=f(b[:, 2], wp.float64), bzmax=f(np.abs(b[:, 2]), wp.float64),
              pmax=f(np.ones(2*n), wp.float64), rec=wp.zeros((2*n, KREC, 7), dtype=wp.float64, device=device),
              p=f(np.array(params(bt, prof)), wp.float64))
    dt = H.MESHES["dt0.1ns"]
    steps = int(round(20e-6/dt))
    t0 = time.perf_counter()
    for start in range(0, steps, 512):
        wp.launch(K, dim=2*n, inputs=[st["x"], st["v"], st["s"], st["qm"], st["gam"], st["alive"], st["nc"],
                                      st["bzl"], st["bzmax"], st["pmax"], st["rec"], st["p"], wp.float64(-dt),
                                      min(512, steps-start), KREC], device=device)
        wp.synchronize_device(device)
        check()
    el = time.perf_counter()-t0
    np.savez_compressed(UNITS/f"{cname(prof, bt)}_cross.npz", rec=st["rec"].numpy(), nc=st["nc"].numpy(),
                        pend=st["pmax"].numpy(), alive=st["alive"].numpy(), x0=src["x0"], qx=src["qx"])
    H.save_json(UNITS/f"{cname(prof, bt)}_cross.json", dict(gpu_s=el))
    return el


def g20(cfg):
    """Quick G at 20 us (local-field preparation, fine mesh, random hits) from the saved std units."""
    prof, bt = cfg
    num = den = 0.
    for g in range(H.NSCR//H.GROUP):
        Z = dict(np.load(UNITS/f"{cname(prof, bt)}_dt0.1ns_std_g{g}.npz"))
        n = len(Z["x0"])
        w0 = H.pres(Z["x0"])**2/(Z["qx"]*H.INT_P2)
        xb, q, al = Z["s4_x"], Z["s4_q"], Z["s4_alive"].astype(bool)
        bb = bfield(xb, bt, prof)
        bh = bb/np.linalg.norm(bb, axis=1)[:, None]
        d = np.where(al[:n, None], SP.rotate_back(q[:n], bh[:n]), 0.)
        t = np.where(al[n:, None], SP.rotate_back(q[n:], bh[n:]), 0.)
        num += np.sum(w0*np.sum(d*t, 1))
        den += w0.sum()
    return 1+num/den/2


def mode_time(args):
    import warp as wp
    from opentrap.runctl import lower_priority
    lower_priority()
    wp.init()
    gb, ins = wp_funcs()
    P = SP.Pusher(gb, inside=ins)
    s = H.source(0)
    n = 4*H.NPAIR
    x = np.concatenate([s["x0"]]*4)
    v = np.concatenate([s["vD"]]*4)
    st = P.state(np.concatenate([x, x]), np.concatenate([v, v]), np.array(["D"]*n+["T"]*n), params=params(1., "lin"),
                 thresholds=H.THR, device=args.device)
    P.advance(st, -2e-10, 512)
    t0 = time.perf_counter()
    P.advance(st, -2e-10, 512)
    el = time.perf_counter()-t0
    rate = 2*n*512/el
    std = len(CONFIGS)*sum(2*H.NSCR*H.NPAIR*20e-6/dt for dt in H.MESHES.values())
    long_ = 2*H.NSCR*H.NPAIR*100e-6/1e-10
    cross = len(CONFIGS)*2*H.NPAIR*20e-6/1e-10
    doc = dict(rate_G_per_s=rate/1e9, std_min=std/rate/60, long_min_each=long_/rate/60, cross_min=cross/rate/60)
    H.save_json(UNITS/"timing.json", doc)
    print(json.dumps(doc, indent=1))
    return 0


def mode_run(args):
    import warp as wp
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    wp.init()
    UNITS.mkdir(parents=True, exist_ok=True)
    gb, ins = wp_funcs()
    P = SP.Pusher(gb, inside=ins)
    K = crossing_kernel(gb, ins)
    pause = PauseRequest()
    std_keys = [f"{cname(*c)}_{m}_std_g{g}" for c in CONFIGS for m in H.MESHES for g in range(H.NSCR//H.GROUP)]
    cross_keys = [f"{cname(*c)}_cross" for c in CONFIGS]
    rep = RunReporter(title="T-336 guide field at the Hill null", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-336:{UNITS}", workers=1, workers_max=1)
    rep.plan([Phase("std", keys=std_keys, weights_quality="prior"), Phase("cross", keys=cross_keys,
                                                                          weights_quality="prior")])
    log = open(UNITS.parent/"progress.log", "a", encoding="utf8")

    def say(s):
        print(s, flush=True)
        log.write(s+"\n")
        log.flush()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    used = sum(json.loads(p.read_bytes()).get("gpu_s", 0.) for p in UNITS.glob("*_g*.json"))
    used += sum(json.loads(p.read_bytes()).get("gpu_s", 0.) for p in UNITS.glob("*_cross.json"))
    try:
        for c in CONFIGS:
            for m in H.MESHES:
                for g in range(H.NSCR//H.GROUP):
                    key = f"{cname(*c)}_{m}_std_g{g}"
                    if (UNITS/f"{key}.json").exists():
                        rep.unit_done("std", key, already=True)
                        continue
                    rep.unit_started("std", key)
                    used += run_unit(P, c, m, g, args.device, check, SNAP)
                    rep.unit_done("std", key)
            key = f"{cname(*c)}_cross"
            if not (UNITS/f"{key}.json").exists():
                rep.unit_started("cross", key)
                used += run_cross(K, c, args.device, check)
                rep.unit_done("cross", key)
            G = g20(c)
            say(f"{cname(*c)}: G(20 us) {G:.4f}; active GPU {used/60:.2f} min")
        # 100 us where G(20 us) > 1.25, highest B_t first, inside the cap
        longs = sorted([c for c in CONFIGS if c[0] == "lin" and g20(c) > 1.25], key=lambda c: -c[1])
        say(f"100 us set: {[cname(*c) for c in longs]}")
        for c in longs:
            for g in range(H.NSCR//H.GROUP):
                key = f"{cname(*c)}_dt0.1ns_long_g{g}"
                if (UNITS/f"{key}.json").exists():
                    continue
                if used > CAP_S-120:
                    say("cap reached; 100 us set trimmed")
                    raise StopIteration
                used += run_unit(P, c, "dt0.1ns", g, args.device, check, SNAP_LONG)
            say(f"{cname(*c)} 100 us done; active GPU {used/60:.2f} min")
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        say("paused")
        return 75
    except StopIteration:
        pass
    rep.close("finished", "")
    say(f"done; active GPU {used/60:.2f} min")
    return 0


# ---------------------------------------------------------------- score (CPU)

def load(cfg, mesh, kind):
    parts = []
    for g in range(H.NSCR//H.GROUP):
        p = UNITS/f"{cname(*cfg)}_{mesh}_{kind}_g{g}.npz"
        if not p.exists():
            return None
        parts.append(dict(np.load(p)))
    Z = {}
    for k in parts[0]:
        if k[0] == "s" and k[1].isdigit():
            Z[k] = np.concatenate([p[k][:len(p["x0"])] for p in parts]+[p[k][len(p["x0"]):] for p in parts])
        else:
            Z[k] = np.concatenate([p[k] for p in parts])
    return Z


def table(Z, cfg, snaps, R):
    prof, bt = cfg
    x0 = Z["x0"]
    n = len(x0)
    scr = Z["scr"]
    w0 = H.pres(x0)**2/(Z["qx"]*H.INT_P2)
    r0 = np.hypot(x0[:, 0], x0[:, 1])
    L0, L2 = R.L(H.h_of(x0), r0)
    ephi = np.stack([-x0[:, 1], x0[:, 0], np.zeros(n)], -1)/r0[:, None]
    b0 = bfield(x0, bt, prof)
    bh0 = b0/np.linalg.norm(b0, axis=1)[:, None]
    tval = 2.131
    hw = lambda v: float(tval*np.std(v, ddof=1)/math.sqrt(H.NSCR))
    per = lambda a: np.array([np.sum((w0*a)[scr == s]) for s in range(H.NSCR)])/np.array(
        [w0[scr == s].sum() for s in range(H.NSCR)])
    perS = lambda a: np.array([np.sum((w0*a)[scr == s]) for s in range(H.NSCR)])/H.NPAIR
    rows = []
    for k, tus in enumerate(snaps):
        xb, q, al, fl = Z[f"s{k}_x"], Z[f"s{k}_q"], Z[f"s{k}_alive"].astype(bool), Z[f"s{k}_flips"]
        bb = bfield(xb, bt, prof)
        bh = bb/np.linalg.norm(bb, axis=1)[:, None]
        row = dict(t_us=tus, crossings_D=float(np.sum(w0*fl[:n])/w0.sum()), crossings_T=float(np.sum(w0*fl[n:])/w0.sum()),
                   hit_D=float(np.sum(w0*~al[:n])/w0.sum()), hit_T=float(np.sum(w0*~al[n:])/w0.sum()))
        for pname, (sD, sT) in (("localB", (bh[:n], bh[n:])), ("axis_z", (np.tile([0., 0., 1.], (n, 1)),)*2)):
            d = np.where(al[:n, None], SP.rotate_back(q[:n], sD), 0.)
            t = np.where(al[n:, None], SP.rotate_back(q[n:], sT), 0.)
            G, Ac = H.score_terms(d, t, ephi)
            dt_ = np.sum(d*t, 1)
            S = G*(L0+H.C_HEAT)-Ac*L2
            row[pname] = dict(G=float(np.sum(w0*G)/w0.sum()), G_hw=hw(per(G)), dt=float(np.sum(w0*dt_)/w0.sum()),
                              dt_hw=hw(per(dt_)), S_indicative=float(np.sum(w0*S)/n), S_hw=hw(perS(S)),
                              proj_D=float(np.sum(w0*np.sum(d*bh0, 1))/w0.sum()),
                              proj_T=float(np.sum(w0*np.sum(t*bh0, 1))/w0.sum()))
        rows.append(row)
    return dict(ESS=float(w0.sum()**2/np.sum(w0*w0)), max_weight=float(w0.max()/w0.sum()), rows=rows)


def crossings(cfg):
    """Per-crossing projection factors and the Landau-Zener fit, per species."""
    prof, bt = cfg
    Z = dict(np.load(UNITS/f"{cname(prof, bt)}_cross.npz"))
    rec, nc, pend, al = Z["rec"], Z["nc"], Z["pend"], Z["alive"].astype(bool)
    n = len(Z["x0"])
    w0 = H.pres(Z["x0"])**2/(Z["qx"]*H.INT_P2)
    out = {}
    for sp, sl in (("D", slice(0, n)), ("T", slice(n, 2*n))):
        g = SP.SPECIES[sp][1]
        R, N, PE, W = rec[sl], nc[sl], pend[sl], w0
        b, bd, pb, bp = [], [], [], []
        pa, wt, zc, rc = [], [], [], []
        for i in range(n):
            m = min(N[i], KREC)
            if m == 0:
                continue
            P = list(R[i, :m, 2])+([PE[i]] if N[i] <= KREC else [np.nan])
            for j in range(m):
                if j+1 < len(P) and np.isfinite(P[j+1]) and abs(P[j]) > .5:
                    b.append(R[i, j, 0]); bd.append(R[i, j, 1]); pb.append(P[j]); pa.append(P[j+1])
                    bp.append(R[i, j, 4]); wt.append(W[i]); zc.append(R[i, j, 5]); rc.append(R[i, j, 6])
        b, bd, pb, pa, wt = map(np.array, (b, bd, pb, pa, wt))
        bp, zc, rc = np.array(bp), np.array(zc), np.array(rc)
        if len(b) < 20:
            out[sp] = dict(n=int(len(b)))
            continue
        ratio = np.clip(pa/pb, -1, 1)
        p = (1-ratio)/2
        xlz = math.pi*g*b**2/(2*np.maximum(bd, 1e-300))
        # one-parameter fit p = exp(-kappa x), weighted least squares on binned medians in x
        edges = np.quantile(xlz, np.linspace(0, 1, 21))
        xm, pm = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (xlz >= lo) & (xlz <= hi)
            if s.sum() > 5:
                xm.append(np.median(xlz[s])); pm.append(np.median(p[s]))
        xm, pm = np.array(xm), np.array(pm)
        ks = np.exp(np.linspace(np.log(.01), np.log(100), 4001))
        err = [np.sum((np.exp(-k*xm)-pm)**2) for k in ks]
        kap = float(ks[int(np.argmin(err))])
        vth = math.sqrt(2*12*1.602176634e-16/SP.SPECIES[sp][0])
        bdot_ref = 8.49*vth
        out[sp] = dict(n=int(len(b)), kappa=kap,
                       half_point_ref_T=math.sqrt(2*math.log(2)*bdot_ref/(kap*math.pi*g)),
                       half_point_median_bdot_T=math.sqrt(2*math.log(2)*np.median(bd)/(kap*math.pi*g)),
                       median_bdot_T_per_s=float(np.median(bd)), median_b_T=float(np.median(b)),
                       mean_loss=float(np.sum(wt*p)/wt.sum()), binned=dict(x=xm.tolist(), p=pm.tolist()),
                       tip_share=float(np.mean(np.abs(zc) > C_LEN/2)))
        # accumulation: measured end projection against Markov product and linear sum of fitted LZ losses
        acc = {}
        for lab, lo, hi in (("1", 1, 1), ("2-3", 2, 3), ("4-7", 4, 7), ("8-15", 8, 15), ("16-47", 16, 47)):
            sel = [i for i in range(n) if lo <= N[i] <= hi and N[i] <= KREC]
            if len(sel) < 10:
                continue
            meas, prod, lin = [], [], []
            for i in sel:
                m = N[i]
                pk = np.exp(-kap*math.pi*g*R[i, :m, 0]**2/(2*np.maximum(R[i, :m, 1], 1e-300)))
                meas.append(PE[i]); prod.append(np.prod(1-2*pk)); lin.append(1-2*pk.sum())
            ww = W[sel]
            acc[lab] = dict(n=len(sel), measured=float(np.sum(ww*meas)/ww.sum()),
                            markov_product=float(np.sum(ww*prod)/ww.sum()), linear_sum=float(np.sum(ww*lin)/ww.sum()))
        out[sp]["accumulation"] = acc
        out[sp]["_records"] = (b, bd, bp, wt)
    return out


def requirement(fits, rate, target=.9, seconds=.3):
    """Extrapolated B_t for at most 10% loss of d.t over `seconds`: Markov product of the fitted per-crossing law
    over the recorded crossing population of the largest B_t run, with B_phi at each crossing scaled with B_t."""
    bt_ref = BTS[-1]
    res = {}
    for bt in np.exp(np.linspace(np.log(.5), np.log(20), 300)):
        lnP = 0.
        for sp in ("D", "T"):
            f = fits[sp]
            if "_records" not in f:
                return None
            b, bd, bp, wt = f["_records"]
            br2 = np.maximum(b**2-bp**2, 0)
            b2 = br2+(bp*bt/bt_ref)**2
            g = SP.SPECIES[sp][1]
            p = np.exp(-f["kappa"]*math.pi*g*b2/(2*np.maximum(bd, 1e-300)))
            pbar = float(np.sum(wt*p)/wt.sum())
            lnP += rate[sp]*seconds*math.log(max(1-2*pbar, 1e-300))
        res[float(bt)] = lnP
        if math.exp(lnP) >= target:
            return dict(B_t=float(bt), floor_note=None)
    return dict(B_t=None, floor_note="not reached by 20 T: crossings with B_phi near zero (axis, separatrix, tips) "
                                     "set a floor on the mean per-crossing loss")


def mode_score(args):
    from opentrap.runctl import lower_priority
    lower_priority()
    R = H.Response(bins=512, nu=128)
    t331 = json.loads((ROOT/"findings/t331_hill_spin.json").read_bytes())
    res = dict(test="T-336", status="PRELIMINARY", model="kinematic guide field, no equilibrium consistency",
               gates=json.loads((UNITS/"gates.json").read_bytes()),
               timing=json.loads((UNITS/"timing.json").read_bytes()), configs={})
    gpu = sum(json.loads(p.read_bytes()).get("gpu_s", 0.) for p in UNITS.glob("*.json")
              if p.name not in ("gates.json", "timing.json"))
    res["gpu_s"] = gpu
    for c in CONFIGS:
        name = cname(*c)
        fine, coarse = load(c, "dt0.1ns", "std"), load(c, "dt0.2ns", "std")
        if fine is None:
            continue
        tf, tc = table(fine, c, SNAP, R), table(coarse, c, SNAP, R)
        shift = max(max(abs(a[p]["G"]-b[p]["G"]), abs(a[p]["S_indicative"]-b[p]["S_indicative"]))
                    for a, b in zip(tf["rows"], tc["rows"]) for p in ("localB", "axis_z"))
        entry = dict(fine=tf, mesh_shift_max=shift)
        lg = load(c, "dt0.1ns", "long")
        if lg is not None:
            entry["long"] = table(lg, c, SNAP_LONG, R)
        fits = crossings(c)
        entry["crossings_fit"] = {sp: {k: v for k, v in f.items() if k != "_records"} for sp, f in fits.items()}
        if name == cname("lin", BTS[-1]):
            rate = {"D": tf["rows"][-1]["crossings_D"]/20e-6, "T": tf["rows"][-1]["crossings_T"]/20e-6}
            res["requirement_0p3s"] = requirement(fits, rate)
            res["requirement_rates_per_s"] = rate
        res["configs"][name] = entry
    # regression gate against T-331 at B_t = 0 (local B, random hits)
    z = res["configs"]["lin0"]["fine"]["rows"]
    ref = t331["meshes"]["dt0.1ns"]["snapshots"]
    reg = []
    for k in range(1, 5):
        a, b = z[k]["localB"], ref[k]["localB|random|f1"]
        reg.append(dict(t_us=SNAP[k], dG=a["G"]-b["G"], hw=b["G_hw"], ddt=a["dt"]-b["dt"], dt_hw=b["dt_hw"]))
    res["regression_bt0"] = dict(rows=reg, bitwise=bool(all(r["dG"] == 0 and r["ddt"] == 0 for r in reg)),
                                 ok=bool(all(abs(r["dG"]) <= r["hw"] and abs(r["ddt"]) <= r["dt_hw"] for r in reg)))
    # headline numbers
    def first(th, key):
        for bt in BTS:
            e = res["configs"].get(cname("lin", bt))
            if e is None:
                continue
            rows = e["long"]["rows"] if key == 100. and "long" in e else (e["fine"]["rows"] if key == 20. else None)
            if rows is None:
                continue
            r = [x for x in rows if x["t_us"] == key][0]["localB"]
            if r["G"]-r["G_hw"] >= th:
                return bt
        return None
    res["headline"] = dict(Bt_G14_20us=first(1.4, 20.), Bt_G14_100us=first(1.4, 100.),
                           Bt_0p3s_extrapolated=res.get("requirement_0p3s"))
    H.save_json(OUT, res)
    MIRROR.mkdir(parents=True, exist_ok=True)
    (MIRROR/OUT.name).write_bytes(OUT.read_bytes())
    print(json.dumps(dict(headline=res["headline"], regression=res["regression_bt0"], gpu_s=gpu), indent=1))
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("gates", "time", "run", "score"))
    ap.add_argument("--device", default="cuda:0")
    args = ap.parse_args()
    return dict(gates=mode_gates, time=mode_time, run=mode_run, score=mode_score)[args.mode](args)


if __name__ == "__main__":
    sys.exit(main())
