"""T-331: reaction-weighted D-T spin alignment through the 3 T Hill FRC null (notes/t329_polarised_fuel.md section 5).

Field: prolate Hill vortex (T-231), a 1 m, c 5 m, B0 3 T, B/B0 = (-XZ/c^2, -YZ/c^2, 2r^2/a^2 + Z^2/c^2 - 1); no E,
RF, collisions or spin force; stop on h >= 1.  Each candidate fusion event is drawn at one location from
q_x = 0.9 p^2/int p^2 + 0.1/V (p ~ r^2 (1 - h)), with the reacting pair's relative energy from
E sigma_DT(E) exp(-E/T) on 0-60T at 12 keV, isotropic relative velocity and a Maxwellian centre of mass.  D and T
are pushed BACKWARDS from the event (negative dt) with scripts/spin_push.py; at 0, 0.1, 1, 5 and 20 us the
backtraced position and the inverse-history rotation R give the spin at fusion, R^T S_init(x^-).

Preparations: local B at the backtraced position (both species along +B; the sign does not enter d.t), a common
fixed machine axis z, and a common transverse axis x.  Back-hits (h >= 1 before the snapshot): 'random' (spin
memory lost) or 'fresh' (aligned by the same rule at the boundary point, transported from there).  Ensembles:
'prescribed' (weight p(x)^2/(q_x int p^2), fixed) and 'free' (p(x_D^-) p(x_T^-)/(q_x int p^2), zero on a hit).

Score (section 4.1, step 6-8): G = 1 + d.t/2, A = 1.5 d_phi t_phi - 0.5 d.t + 0.5 Q_phiphi, with the D tensor
Q = (3 d d^T - I)/2 transported by the same rotation; W averaged about e_phi is G - A P2(u), u = k_phi.
S = <G (L0 + C) - A L2> with absolute weights, against F + C = 1.13426 (T-236 3 T, Z_eff 1.2, 5 He per 100 e).
L(x, u) = sum_i dE_i erf[max(0, centre - drift_i - r u)/sqrt(2 var_i)] (T-235 first-passage envelope with the
T-236 mixture rates), L_j = (1/2) int P_j(u) L du.

Modes: gates (CPU: sampler, L0, score identities), time (GPU, one 512-step chunk), run (GPU production, RunReporter,
checkpoint per mesh and scramble group, PAUSE), score (CPU: JSON).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import erf, roots_jacobi, roots_legendre
from scipy.stats import beta, norm, qmc

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import spin_push as SP  # noqa: E402

ROOT = HERE.parents[1]
UNITS = ROOT/"logs/t331/units"
OUT = ROOT/"findings/t331_hill_spin.json"
MIRROR = Path("D:/Fusion Lab/Checkpoints/c17/t331")
B0, A, C_LEN, TKEV = 3., 1., 5., 12.
KEV = 1.602176634e-16
PSI_NULL = -B0*A*A/8
C_HEAT = .1*17.6/3.5
SNAP_US = (0., .1, 1., 5., 20.)
MESHES = {"dt0.2ns": 2e-10, "dt0.1ns": 1e-10}
NSCR, NPAIR = 16, 4096
GROUP = 4                      # scrambles per GPU launch group (checkpoint unit)
STREAM0 = 3_310_000
THR = (.313, .107, .03, .01)   # |B| thresholds, T: p = 1/2 fields for D and T at thermal speed, then finer
INT_P2 = 2*math.pi*A**6*C_LEN*(8/693)*(16/15)
VOL = 4*math.pi*A*A*C_LEN/3
M_D, M_T = SP.M_D, SP.M_T
M_TOT, MU = M_D+M_T, M_D*M_T/(M_D+M_T)


# ---------------------------------------------------------------- field (Warp, for the pusher)

def pusher():
    import warp as wp

    @wp.func
    def hill_b(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
        b0 = p[0]
        a2 = p[1]*p[1]
        c2 = p[2]*p[2]
        r2 = x[0]*x[0]+x[1]*x[1]
        return wp.vec3d(-b0*x[0]*x[2]/c2, -b0*x[1]*x[2]/c2,
                        b0*(wp.float64(2.0)*r2/a2+x[2]*x[2]/c2-wp.float64(1.0)))

    @wp.func
    def hill_inside(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
        h = (x[0]*x[0]+x[1]*x[1])/(p[1]*p[1])+x[2]*x[2]/(p[2]*p[2])
        if h >= wp.float64(1.0):
            return int(0)
        return int(1)

    return SP.Pusher(hill_b, inside=hill_inside)


def bfield(x):
    X, Y, Z = x[..., 0], x[..., 1], x[..., 2]
    return B0*np.stack([-X*Z/C_LEN**2, -Y*Z/C_LEN**2, 2*(X*X+Y*Y)/A**2+Z*Z/C_LEN**2-1], -1)


def h_of(x):
    return (x[..., 0]**2+x[..., 1]**2)/A**2+x[..., 2]**2/C_LEN**2


def pres(x):
    """p up to a constant: r^2 (1 - h) inside, 0 outside."""
    h = h_of(x)
    return np.where(h < 1, (x[..., 0]**2+x[..., 1]**2)*(1-h), 0.)


def psi_label(x):
    r2 = x[..., 0]**2+x[..., 1]**2
    return (B0*r2*(h_of(x)-1)/2)/PSI_NULL


# ---------------------------------------------------------------- source

def relative_energy_table(step=.005):
    from check_council11_round2 import sigma_dt_m2
    e = np.arange(0., 60*TKEV+step/2, step)
    w = np.zeros_like(e)
    with np.errstate(all="ignore"):
        w[1:] = sigma_dt_m2(e[1:])*e[1:]*np.exp(-e[1:]/TKEV)
    cdf = np.r_[0., np.cumsum(.5*(w[1:]+w[:-1])*step)]
    cdf /= cdf[-1]
    keep = np.r_[True, np.diff(cdf) > 0]
    mean = float(np.sum(np.diff(cdf)*(e[1:]+e[:-1])/2))
    return cdf[keep], e[keep], mean


def stream(scr):
    return STREAM0+scr


def source(scr, n=NPAIR):
    """Events of one independent scramble: location x0, weight inputs, D and T velocities."""
    u = qmc.Sobol(d=10, scramble=True, seed=stream(scr)).random_base2(int(round(math.log2(n))))
    u = np.clip(u, 1e-15, 1-1e-15)
    p2 = u[:, 0] < .9
    s = np.where(p2, beta.ppf(u[:, 1], 3.5, 3.), u[:, 1]**(2/3))
    ct = np.where(p2, 2*beta.ppf(u[:, 2], 3., 3.)-1, 2*u[:, 2]-1)
    ph = 2*math.pi*u[:, 3]
    rho, st = np.sqrt(s), np.sqrt(1-ct*ct)
    x0 = np.stack([A*rho*st*np.cos(ph), A*rho*st*np.sin(ph), C_LEN*rho*ct], -1)
    cdf, en, _ = relative_energy_table()
    E = np.interp(u[:, 4], cdf, en)*KEV
    cw = 2*u[:, 5]-1
    aw = 2*math.pi*u[:, 6]
    sw = np.sqrt(1-cw*cw)
    wdir = np.stack([sw*np.cos(aw), sw*np.sin(aw), cw], -1)
    w = wdir*np.sqrt(2*E/MU)[:, None]
    V = norm.ppf(u[:, 7:10])*math.sqrt(TKEV*KEV/M_TOT)
    vD = V+(M_T/M_TOT)*w
    vT = V-(M_D/M_TOT)*w
    qx = .9*pres(x0)**2/INT_P2+.1/VOL
    return dict(x0=x0, vD=vD, vT=vT, qx=qx, E_keV=E/KEV)


def source_hash():
    h = hashlib.sha256()
    for f in ("scripts/t331_hill_spin.py", "scripts/spin_push.py"):
        h.update((ROOT/f).read_bytes())
    return h.hexdigest()[:16]


# ---------------------------------------------------------------- L tables (T-235 / T-236)

def envelope_rows():
    import t235_escape as esc
    import t236_composition as comp
    import t231_equilibrium as hill
    import zero_d_advanced_fuels as fuel
    ions = comp.mix(1.2, .05)
    scale = 2/(1+sum(f for _, _, f in ions))
    peak = hill.p_max(B0=B0)*scale/(2*comp.T*fuel.KEV)
    env = lambda e: comp.rates(e, ions, peak)
    rows = json.loads((ROOT/"findings/t236_composition.json").read_bytes())["rows"]
    row = [r for r in rows if r["B_T"] == 3. and r["Zeff"] == 1.2 and r["helium_per_electron"] == .05][0]
    return esc, hill, env, row


class Response:
    """H(y) = sum_i dE_i erf[max(0, y - drift_i)/sqrt(2 var_i)] on a fine y grid; L_j by Gauss-Legendre in u split
    at the clip."""

    def __init__(self, bins=512, nu=128, ny=200001):
        esc, hill, env, row = envelope_rows()
        energy, drift, var = esc.clocks(bins, env)
        self.widths = -np.diff(energy)
        self.d, self.v = drift[1:], var[1:]
        self.k = hill.Q_ALPHA*B0/(2*hill.M_ALPHA*hill.SPEED)
        self.y = np.linspace(-2.5, 2.5, ny)
        H = np.zeros(ny)
        for wd, d, v in zip(self.widths, self.d, self.v):
            z = np.maximum(self.y-d, 0.)
            H += wd*(erf(z/np.sqrt(2*v)) if v > 0 else (z > 0))
        self.H = H
        self.nu = nu
        self.t, self.wt = roots_legendre(nu)
        self.row = row
        self.bins = bins

    def centre(self, s, radius):
        return self.k*radius**2*(1-s)-1

    def L(self, s, radius):
        """(L0, L2) at points given by h = s and r = radius (both arrays)."""
        c = self.centre(s, radius)
        r = np.maximum(radius, 1e-12)
        uc = np.clip((c-self.d[0])/r, -1, 1)       # H = 0 for u > uc
        lo, hi = -1., uc
        mid, half = (hi+lo)/2, (hi-lo)/2
        u = mid[:, None]+half[:, None]*self.t[None, :]
        Hv = np.interp(c[:, None]-r[:, None]*u, self.y, self.H)
        wts = half[:, None]*self.wt[None, :]
        P2 = 1.5*u*u-.5
        return .5*np.sum(wts*Hv, 1), .5*np.sum(wts*Hv*P2, 1)

    def mean_L0_p2(self, order=128):
        """<L0> over the p^2 birth law by the T-235 Jacobi quadrature."""
        t, a = roots_jacobi(order, 2, 2.5)
        mu, b = roots_jacobi(order, 2, 2)
        s = ((1+t[:, None])/2)*np.ones_like(mu)[None, :]
        radius = np.sqrt(s*(1-mu[None, :]**2))
        L0, _ = self.L(s.ravel(), radius.ravel())
        return float((a/a.sum()) @ L0.reshape(s.shape) @ (b/b.sum()))


# ---------------------------------------------------------------- gates (CPU)

def mode_gates(args):
    from opentrap.runctl import lower_priority
    lower_priority()
    out = {}
    cdf, en, mean = relative_energy_table()
    import t275_closure as cl
    ref = cl.pair_energy_over_t(TKEV)["relative"]*TKEV
    out["energy_mean_keV"] = dict(sampler=mean, t275=ref, rel=mean/ref-1, ok=bool(abs(mean/ref-1) < .002))
    src = source(0)
    out["energy_sample_mean_keV"] = float(src["E_keV"].mean())
    # q_x normalisation, the p^2 mixture and the weight mean
    w = pres(src["x0"])**2/(src["qx"]*INT_P2)
    out["weight_mean_scr0"] = float(w.mean())
    rng = np.random.default_rng(1)
    xs = rng.uniform([-A, -A, -C_LEN], [A, A, C_LEN], (2_000_000, 3))
    inside = h_of(xs) < 1
    box = 8*A*A*C_LEN
    out["int_p2_mc_rel"] = float(np.mean(pres(xs)**2)*box/INT_P2-1)
    out["vol_mc_rel"] = float(inside.mean()*box/VOL-1)
    # L0 on the initial pressure law, two refinements
    lv = {}
    for bins, nu, order in ((256, 64, 96), (512, 128, 128)):
        R = Response(bins=bins, nu=nu)
        lv[f"{bins}_{nu}"] = R.mean_L0_p2(order)
    floor = R.row["floor"]
    out["L0"] = dict(levels=lv, t236_floor=floor, required=R.row["required"],
                     threshold=R.row["required"]+C_HEAT,
                     ok=bool(abs(lv["512_128"]-floor) <= .001 and abs(lv["256_64"]-lv["512_128"]) <= .001))
    # score identities on random spin states
    rng = np.random.default_rng(2)
    n = 20000
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    t = rng.normal(size=(n, 3))
    t /= np.linalg.norm(t, axis=1)[:, None]
    ephi = np.tile([0., 1., 0.], (n, 1))
    G, Acoef = score_terms(d, t, ephi)
    Wmin = np.minimum.reduce([G-Acoef, G+Acoef/2])           # P2 = 1 and -1/2
    out["W_nonneg_min"] = float(Wmin.min())
    # poloidal marginal at local-B preparation (b perpendicular to e_phi): W_bar(u) = G (3/4)(1 + u^2)
    b = np.tile([1., 0., 0.], (n, 1))
    G1, A1 = score_terms(b, b, ephi)
    uu = np.linspace(-1, 1, 11)
    lhs = G1[0]-A1[0]*(1.5*uu**2-.5)
    out["poloidal_marginal_err"] = float(np.max(np.abs(lhs-G1[0]*.75*(1+uu**2))))
    # azimuthal average of the full W about e_phi equals G - A P2(u) for aligned states (Monte Carlo over k)
    kk = rng.normal(size=(400000, 3))
    kk /= np.linalg.norm(kk, axis=1)[:, None]
    xi = kk @ np.array([1., 0., 0.])
    W = 1.5-1.5*(1.5*xi**2-.5)
    u = kk[:, 1]
    bins_ = np.linspace(-1, 1, 11)
    idx = np.digitize(u, bins_)-1
    um = np.array([u[idx == j].mean() for j in range(10)])
    Wm = np.array([W[idx == j].mean() for j in range(10)])
    out["azimuth_avg_err"] = float(np.max(np.abs(Wm-(G1[0]-A1[0]*(1.5*um**2-.5)))))
    out["ok"] = bool(out["energy_mean_keV"]["ok"] and out["L0"]["ok"] and abs(out["int_p2_mc_rel"]) < .005
                     and out["W_nonneg_min"] >= -1e-12 and out["poloidal_marginal_err"] < 1e-12
                     and out["azimuth_avg_err"] < .01)
    save_json(UNITS/"gates.json", out)
    print(json.dumps(out, indent=1))
    return 0 if out["ok"] else 3


def score_terms(d, t, ephi, f=1.):
    d, t = f*d, f*t
    dt = np.sum(d*t, 1)
    dp, tp = np.sum(d*ephi, 1), np.sum(t*ephi, 1)
    dn2 = np.sum(d*d, 1)
    # Q = f (3 dhat dhat^T - I)/2 for a pure m = +1 state scaled by f; with d = f dhat, Q_phiphi = (3 dp^2/f - f)/2
    Qpp = np.where(dn2 > 0, (3*dp*dp/np.maximum(f, 1e-300)-f*(dn2 > 0))/2, 0.)
    G = 1+dt/2
    Acoef = 1.5*dp*tp-.5*dt+.5*Qpp
    return G, Acoef


# ---------------------------------------------------------------- GPU

def save_json(p, doc):
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, indent=1, default=float), encoding="utf8")
    tmp.replace(p)


def group_keys():
    return {m: [f"{m}_g{g}" for g in range(NSCR//GROUP)] for m in MESHES}


def run_group(P, mesh, g, device, check):
    dt = MESHES[mesh]
    scr = list(range(g*GROUP, (g+1)*GROUP))
    srcs = [source(s) for s in scr]
    x0 = np.concatenate([s["x0"] for s in srcs])
    vD = np.concatenate([s["vD"] for s in srcs])
    vT = np.concatenate([s["vT"] for s in srcs])
    n = len(x0)
    x = np.concatenate([x0, x0])
    v = np.concatenate([vD, vT])
    sp = np.array(["D"]*n+["T"]*n)
    st = P.state(x, v, sp, params=(B0, A, C_LEN), thresholds=THR, device=device)
    snaps = {}
    done = 0
    t0 = time.perf_counter()
    for k, tus in enumerate(SNAP_US):
        target = int(round(tus*1e-6/dt))
        if target > done:
            P.advance(st, -dt, target-done, chunk=512, check=check)
            done = target
        a = st.numpy()
        snaps[k] = {kk: a[kk] for kk in ("x", "q", "alive", "flips", "bmin", "xmin", "expo")}
    gpu_s = time.perf_counter()-t0
    arrays = {}
    for k, d in snaps.items():
        for kk, vv in d.items():
            arrays[f"s{k}_{kk}"] = vv
    arrays["x0"], arrays["vD"], arrays["vT"] = x0, vD, vT
    arrays["qx"] = np.concatenate([s["qx"] for s in srcs])
    arrays["scr"] = np.repeat(scr, NPAIR)
    np.savez_compressed(UNITS/f"{mesh}_g{g}.npz", **arrays)
    pushes = 2*n*done
    save_json(UNITS/f"{mesh}_g{g}.json", dict(mesh=mesh, group=g, scrambles=scr, gpu_s=gpu_s, pushes=pushes,
                                               rate_G_per_s=pushes/gpu_s/1e9, source_hash=source_hash()))
    return gpu_s, pushes


def mode_time(args):
    import warp as wp
    from opentrap.runctl import lower_priority
    lower_priority()
    wp.init()
    P = pusher()
    s = source(0)
    n = 4*NPAIR
    x = np.concatenate([s["x0"]]*4)
    v = np.concatenate([s["vD"]]*4)
    st = P.state(np.concatenate([x, x]), np.concatenate([v, v]), np.array(["D"]*n+["T"]*n), params=(B0, A, C_LEN),
                 thresholds=THR, device=args.device)
    P.advance(st, -2e-10, 512)            # compile and warm
    t0 = time.perf_counter()
    P.advance(st, -2e-10, 512)
    el = time.perf_counter()-t0
    rate = 2*n*512/el
    total = sum(2*NSCR*NPAIR*SNAP_US[-1]*1e-6/dt for dt in MESHES.values())
    doc = dict(particles=2*n, steps=512, seconds=el, rate_G_per_s=rate/1e9, production_pushes=total,
               projected_min=total/rate/60)
    save_json(UNITS/"timing.json", doc)
    print(json.dumps(doc, indent=1))
    return 0


def mode_run(args):
    import warp as wp
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    wp.init()
    UNITS.mkdir(parents=True, exist_ok=True)
    keys = group_keys()
    pause = PauseRequest()
    rep = RunReporter(title="T-331 Hill spin alignment", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-331:{UNITS}", workers=1, workers_max=1)
    rep.plan([Phase(m, keys=k, weights_quality="prior") for m, k in keys.items()])
    log = open(UNITS.parent/"progress.log", "a", encoding="utf8")

    def say(s):
        print(s, flush=True)
        log.write(s+"\n")
        log.flush()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    P = pusher()
    used = sum(json.loads((UNITS/f"{k}.json").read_bytes())["gpu_s"] for ks in keys.values() for k in ks
               if (UNITS/f"{k}.json").exists())
    try:
        for m, ks in keys.items():
            for k in ks:
                if (UNITS/f"{k}.json").exists():
                    rep.unit_done(m, k, already=True)
                    continue
                if used > 25*60:
                    say("GPU cap reached")
                    rep.close("finished", "cap")
                    return 5
                rep.unit_started(m, k)
                g = int(k.split("_g")[1])
                s, pushes = run_group(P, m, g, args.device, check)
                used += s
                rep.unit_done(m, k)
                say(f"{k}: {s:.1f} s, {pushes/s/1e9:.3f} G pushes/s; active GPU {used/60:.2f} min")
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        say("paused")
        return 75
    rep.close("finished", "")
    say(f"done; active GPU {used/60:.2f} min")
    return 0


# ---------------------------------------------------------------- score (CPU)

def mode_score(args):
    from opentrap.runctl import lower_priority
    lower_priority()
    R = Response(bins=512, nu=128)
    R1 = Response(bins=256, nu=64)
    thr = R.row["required"]+C_HEAT
    res = dict(test="T-331", status="PRELIMINARY", threshold=thr, C=C_HEAT, snapshots_us=SNAP_US,
               gates=json.loads((UNITS/"gates.json").read_bytes()),
               timing=json.loads((UNITS/"timing.json").read_bytes()) if (UNITS/"timing.json").exists() else None)
    tval = 2.131                                      # t_{0.975, 15}
    meshes = {}
    for m in MESHES:
        parts = [dict(np.load(UNITS/f"{m}_g{g}.npz")) for g in range(NSCR//GROUP)]
        # particle arrays of a group are [D block, T block]; regroup as all D, then all T, in pair order
        Z = {}
        for k in parts[0]:
            if k[0] == "s" and k[1].isdigit():
                Z[k] = np.concatenate([p[k][:len(p["x0"])] for p in parts]+[p[k][len(p["x0"]):] for p in parts])
            else:
                Z[k] = np.concatenate([p[k] for p in parts])
        meshes[m] = Z
    gpu = [json.loads((UNITS/f"{m}_g{g}.json").read_bytes()) for m in MESHES for g in range(NSCR//GROUP)]
    res["gpu_s"] = sum(u["gpu_s"] for u in gpu)
    res["rate_G_per_s"] = [u["rate_G_per_s"] for u in gpu]
    out = {}
    for m, Z in meshes.items():
        x0 = Z["x0"]
        n = len(x0)
        scr = Z["scr"]
        h0 = h_of(x0)
        r0 = np.hypot(x0[:, 0], x0[:, 1])
        L0, L2 = R.L(h0, r0)
        L0c, L2c = R1.L(h0, r0)
        ephi = np.stack([-x0[:, 1], x0[:, 0], np.zeros(n)], -1)/np.maximum(r0, 1e-300)[:, None]
        b0 = bfield(x0)
        bn0 = np.linalg.norm(b0, axis=1)
        bhat0 = b0/np.maximum(bn0, 1e-300)[:, None]
        w0 = pres(x0)**2/(Z["qx"]*INT_P2)
        lab = np.clip(psi_label(x0), 0, 1)
        fbin = np.minimum((lab*8).astype(int), 7)
        mres = dict(ESS=float(w0.sum()**2/np.sum(w0*w0)), max_weight_share=float(w0.max()/w0.sum()),
                    zero_field_events=int(np.sum(bn0 < 1e-12)), L0_mean_w=float(np.sum(w0*L0)/w0.sum()),
                    L_refine_max=float(max(np.abs(L0-L0c).max(), np.abs(L2-L2c).max())),
                    flux_bin_weight_share=[float(w0[fbin == j].sum()/w0.sum()) for j in range(8)])
        snaps = []
        for k, tus in enumerate(SNAP_US):
            xb, q = Z[f"s{k}_x"], Z[f"s{k}_q"]
            alive = Z[f"s{k}_alive"].astype(bool)
            flips = Z[f"s{k}_flips"]
            bmin, xmin = Z[f"s{k}_bmin"], Z[f"s{k}_xmin"]
            expo = Z[f"s{k}_expo"]
            aD, aT = alive[:n], alive[n:]
            hitD, hitT = ~aD, ~aT
            cross = (flips[:n] > 0) | (flips[n:] > 0)
            bb = bfield(xb)
            bh = bb/np.maximum(np.linalg.norm(bb, axis=1), 1e-300)[:, None]
            qD, qT = q[:n], q[n:]
            wf = np.where(aD & aT, pres(xb[:n])*pres(xb[n:])/(Z["qx"]*INT_P2), 0.)
            row = dict(t_us=tus, hit_D=float(np.sum(w0*hitD)/w0.sum()), hit_T=float(np.sum(w0*hitT)/w0.sum()),
                       hit_any_weight=float(np.sum(w0*(hitD | hitT))/w0.sum()),
                       crossed_weight=float(np.sum(w0*cross)/w0.sum()),
                       raw_rate_free=float(wf.sum()/w0.sum()))
            # encounter classes from the smallest |B| met by either partner (k > 0)
            if k > 0:
                bm = np.minimum(bmin[:n], bmin[n:])
                which = np.where(bmin[:n] <= bmin[n:], 0, 1)
                xm = np.where(which[:, None] == 0, xmin[:n], xmin[n:])
                tip = (np.abs(xm[:, 2]) > C_LEN/2) & (np.hypot(xm[:, 0], xm[:, 1]) < .3*A)
                row["below_thr_weight"] = {f"{t_}T": float(np.sum(w0*(bm < t_))/w0.sum()) for t_ in THR}
                row["tip_min_weight"] = float(np.sum(w0*tip)/w0.sum())
                row["mean_exposure_ns_D"] = [float(np.sum(w0*expo[:n, j])/w0.sum()*1e9) for j in range(4)]
                row["mean_exposure_ns_T"] = [float(np.sum(w0*expo[n:, j])/w0.sum()*1e9) for j in range(4)]
            preps = {"localB": (bh[:n], bh[n:]), "axis_z": (np.tile([0., 0., 1.], (n, 1)),)*2,
                     "axis_x": (np.tile([1., 0., 0.], (n, 1)),)*2}
            for pname, (sD, sT) in preps.items():
                dfull = SP.rotate_back(qD, sD)
                tfull = SP.rotate_back(qT, sT)
                for bnd in ("random", "fresh"):
                    d = np.where(hitD[:, None] & (bnd == "random"), 0., dfull)
                    t = np.where(hitT[:, None] & (bnd == "random"), 0., tfull)
                    for f in (1., .8):
                        G, Ac = score_terms(d, t, ephi, f=f)
                        dt_ = np.sum(f*d*f*t, 1)
                        S_ev = G*(L0+C_HEAT)-Ac*L2
                        S_c = G*(L0c+C_HEAT)-Ac*L2c
                        Wmin = np.minimum(G-Ac, G+Ac/2)
                        key = f"{pname}|{bnd}|f{f:g}"
                        per = lambda a, w: np.array([np.sum((w*a)[scr == s]) for s in range(NSCR)])
                        wsum = per(np.ones(n), w0)
                        Gs = per(G, w0)/wsum
                        Ss = per(S_ev, w0)/NPAIR
                        dts = per(dt_, w0)/wsum
                        Sf = per(S_ev, wf)/NPAIR
                        hw = lambda v: float(tval*v.std(ddof=1)/math.sqrt(NSCR))
                        rec = dict(G=float(np.sum(w0*G)/w0.sum()), G_hw=hw(Gs),
                                   S=float(np.sum(w0*S_ev)/n), S_hw=hw(Ss),
                                   S_coarse_L=float(np.sum(w0*S_c)/n),
                                   dt=float(np.sum(w0*dt_)/w0.sum()), dt_hw=hw(dts),
                                   S_free=float(np.sum(wf*S_ev)/n), S_free_hw=hw(Sf),
                                   G_free=float(np.sum(wf*G)/max(wf.sum(), 1e-300)),
                                   abs_rate_free=float(np.sum(wf*G)/w0.sum()),
                                   W_min=float(Wmin.min()),
                                   proj_D_localB=float(np.sum(w0*np.sum(f*d*bhat0, 1))/w0.sum()),
                                   proj_T_localB=float(np.sum(w0*np.sum(f*t*bhat0, 1))/w0.sum()))
                        if f == 1.:
                            rec["by_flux_bin"] = [dict(
                                share=float(w0[fbin == j].sum()/w0.sum()),
                                dt=float(np.sum((w0*dt_)[fbin == j])/max(w0[fbin == j].sum(), 1e-300)),
                                G=float(np.sum((w0*G)[fbin == j])/max(w0[fbin == j].sum(), 1e-300)))
                                for j in range(8)]
                            rec["by_crossing"] = {c: dict(
                                share=float(w0[sel].sum()/w0.sum()),
                                dt=float(np.sum((w0*dt_)[sel])/max(w0[sel].sum(), 1e-300)),
                                G=float(np.sum((w0*G)[sel])/max(w0[sel].sum(), 1e-300)))
                                for c, sel in (("crossed", cross), ("not_crossed", ~cross))}
                        row[key] = rec
            snaps.append(row)
        mres["snapshots"] = snaps
        mres["extras"] = extras(Z, n, scr, w0, L0, L2, ephi, snaps)
        out[m] = mres
    res["meshes"] = out
    # mesh shifts and the decision
    fine, coarse = out["dt0.1ns"]["snapshots"], out["dt0.2ns"]["snapshots"]
    shifts = {}
    for k in range(len(SNAP_US)):
        for key in fine[k]:
            if "|" in key:
                shifts[f"{SNAP_US[k]}us|{key}"] = dict(dG=fine[k][key]["G"]-coarse[k][key]["G"],
                                                       dS=fine[k][key]["S"]-coarse[k][key]["S"])
    res["mesh_shift_max"] = dict(G=max(abs(v["dG"]) for v in shifts.values()),
                                 S=max(abs(v["dS"]) for v in shifts.values()))
    dec = {}
    for bnd in ("random", "fresh"):
        for k in (3, 4):
            r = fine[k][f"localB|{bnd}|f1"]
            dec[f"{SNAP_US[k]}us|{bnd}"] = dict(S=r["S"], hw=r["S_hw"], upper=r["S"]+r["S_hw"], lower=r["S"]-r["S_hw"])
    shelve = all(v["upper"] < thr for v in dec.values())
    earn = all(v["lower"] > thr for v in dec.values())
    res["decision"] = dict(rows=dec, verdict="SHELVE" if shelve else ("EARN LONGER STUDY" if earn else "UNRESOLVED"))
    save_json(OUT, res)
    MIRROR.mkdir(parents=True, exist_ok=True)
    (MIRROR/OUT.name).write_bytes(OUT.read_bytes())
    print(json.dumps(dict(decision=res["decision"], mesh_shift_max=res["mesh_shift_max"], gpu_s=res["gpu_s"]),
                     indent=1))
    return 0


def extras(Z, n, scr, w0, L0, L2, ephi, snaps):
    """Second pass from the saved rotations (chair's steer from notes/t330_frc_line_review.md section 4):
    every uniform preparation axis at once through the per-pair score s0 + e^T M e, the best common fixed axis held
    across times, and path classes (zero / one / repeated B_z crossings, minimum abs(B), tip minima) with the
    first-crossing transfer per species."""
    tval = 2.131
    hw = lambda v: float(tval*np.std(v, ddof=1)/math.sqrt(NSCR))
    perS = lambda a: np.array([np.sum((w0*a)[scr == s]) for s in range(NSCR)])/NPAIR
    out = dict(snapshots=[])
    Ms, s0s = {}, {}
    for k, tus in enumerate(SNAP_US):
        q = Z[f"s{k}_q"]
        alive = Z[f"s{k}_alive"].astype(bool)
        hD, hT = ~alive[:n], ~alive[n:]
        RD, RT = SP.quat_to_matrix(q[:n]), SP.quat_to_matrix(q[n:])
        K = np.einsum("nij,nkj->nik", RD, RT)                  # U_D^T U_T = R_D R_T^T
        u = np.einsum("nij,nj->ni", RD, ephi)                   # U_D^T e_phi
        v = np.einsum("nij,nj->ni", RT, ephi)
        sym = lambda X: (X+np.swapaxes(X, 1, 2))/2
        uu = np.einsum("ni,nj->nij", u, u)
        uv = sym(np.einsum("ni,nj->nij", u, v))
        a = L0+C_HEAT
        rows = {}
        for bnd in ("random", "fresh"):
            s0 = a+L2/4
            M = .5*(a+L2)[:, None, None]*sym(K)-1.5*L2[:, None, None]*uv-.75*L2[:, None, None]*uu
            if bnd == "random":
                s0 = np.where(hD, a, s0)
                M = np.where(hD[:, None, None], 0., np.where(hT[:, None, None], -.75*L2[:, None, None]*uu, M))
            Mbar = np.einsum("n,nij->ij", w0, M)/n
            s0bar = float(np.sum(w0*s0)/n)
            Ms[(k, bnd)], s0s[(k, bnd)] = (M, Mbar), (s0, s0bar)
            ez, ex = np.array([0., 0., 1.]), np.array([1., 0., 0.])
            Sz, Sx = s0bar+ez @ Mbar @ ez, s0bar+.5*(Mbar[0, 0]+Mbar[1, 1])
            ev, evec = np.linalg.eigh(Mbar)
            rows[bnd] = dict(S_axis_z=float(Sz), S_axis_x_azavg=float(Sx), M_bar=Mbar.tolist(), s0_bar=s0bar,
                             S_best_this_time=float(s0bar+ev[-1]), axis_best_this_time=evec[:, -1].tolist(),
                             check_axis_z_vs_direct=float(Sz-snaps[k][f"axis_z|{bnd}|f1"]["S"]))
        row = dict(t_us=tus, **rows)
        if k == 0:
            row["zero_time_identity"] = dict(value=float((rows["random"]["S_axis_z"]+2*rows["random"]["S_axis_x_azavg"])/3),
                                             expected_sample=float(1.5*(np.sum(w0*L0)/n+C_HEAT*w0.sum()/n)),
                                             expected_note=1.5*(.406115+C_HEAT))
        # path classes (k > 0)
        if k > 0:
            fl = Z[f"s{k}_flips"]
            fD, fT = fl[:n], fl[n:]
            bmin, xmin = Z[f"s{k}_bmin"], Z[f"s{k}_xmin"]
            bm = np.minimum(bmin[:n], bmin[n:])
            which = bmin[:n] <= bmin[n:]
            xm = np.where(which[:, None], xmin[:n], xmin[n:])
            tip = (np.abs(xm[:, 2]) > C_LEN/2) & (np.hypot(xm[:, 0], xm[:, 1]) < .3*A)
            xb = Z[f"s{k}_x"]
            bb = bfield(xb)
            bh = bb/np.maximum(np.linalg.norm(bb, axis=1), 1e-300)[:, None]
            d = SP.rotate_back(q[:n], bh[:n])
            t = SP.rotate_back(q[n:], bh[n:])
            dt_ = np.sum(d*t, 1)
            b0 = bfield(Z["x0"])
            bh0 = b0/np.linalg.norm(b0, axis=1)[:, None]
            pD, pT = np.sum(d*bh0, 1), np.sum(t*bh0, 1)
            W = w0.sum()
            cls = lambda sel: dict(share=float(w0[sel].sum()/W),
                                   dt=float(np.sum((w0*dt_)[sel])/max(w0[sel].sum(), 1e-300)))
            pair_max = np.maximum(fD, fT)
            row["pair_crossings"] = {"0": cls(pair_max == 0), "1": cls(pair_max == 1), "2+": cls(pair_max >= 2)}
            row["pair_min_absB"] = {f"<{THR[3]}": cls(bm < THR[3]),
                                    f"{THR[3]}-{THR[2]}": cls((bm >= THR[3]) & (bm < THR[2])),
                                    f"{THR[2]}-{THR[1]}": cls((bm >= THR[2]) & (bm < THR[1])),
                                    f"{THR[1]}-{THR[0]}": cls((bm >= THR[1]) & (bm < THR[0])),
                                    f">={THR[0]}": cls(bm >= THR[0])}
            row["tip_minimum"] = cls(tip)
            row["ring_minimum"] = cls(~tip)
            sp_cls = {}
            for name, f_, p_ in (("D", fD, pD), ("T", fT, pT)):
                sp_cls[name] = {c: dict(share=float(w0[s].sum()/W),
                                        proj_localB=float(np.sum((w0*p_)[s])/max(w0[s].sum(), 1e-300)))
                                for c, s in (("0", f_ == 0), ("1", f_ == 1), ("2+", f_ >= 2))}
            row["first_crossing_transfer"] = sp_cls
        out["snapshots"].append(row)
    # best common fixed axis held across the four nonzero snapshots (matrix averaged over them)
    for bnd in ("random", "fresh"):
        Mavg = np.mean([Ms[(k, bnd)][1] for k in range(1, len(SNAP_US))], 0)
        ev, evec = np.linalg.eigh(Mavg)
        e = evec[:, -1]
        rows = []
        for k in range(len(SNAP_US)):
            M, Mbar = Ms[(k, bnd)]
            s0, s0bar = s0s[(k, bnd)]
            Sev = s0+np.einsum("i,nij,j->n", e, M, e)
            rows.append(dict(t_us=SNAP_US[k], S=float(s0bar+e @ Mbar @ e), S_hw=hw(perS(Sev))))
        out[f"best_fixed_axis_{bnd}"] = dict(axis=e.tolist(), eigenvalues=ev.tolist(), rows=rows)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("gates", "time", "run", "score"))
    ap.add_argument("--device", default="cuda:0")
    args = ap.parse_args()
    return dict(gates=mode_gates, time=mode_time, run=mode_run, score=mode_score)[args.mode](args)


if __name__ == "__main__":
    sys.exit(main())
