"""T-298 gates 1 and 5 (notes/t289 section 4.5), run through t298_pump_profile.py gates (GPU slot).
Writes logs/t298/gates.json and its D mirror. Every number is reported; pass marks as in the note."""
from __future__ import annotations

import json
import math
from time import monotonic

import numpy as np
import warp as wp
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

import t298_geometry as G
import t298_kernel as K
import t298_pump_profile as P
from t271_paths import verify_rng


# ---------------------------------------------------------------- host FP64 orbit oracle on the face profile

def host_flight(geom, y, k):
    """Collisionless ray launched outward at T: fate (1 returned, 2 escaped) and time in metres at v*."""
    r = geom.r.astype(np.float32).astype(float)
    ph = geom.phi.astype(np.float32).astype(float)
    z = geom.z.astype(np.float32).astype(float)
    U = r*k+ph
    ux = float(np.float32(geom.r_x))*k+float(np.float32(geom.phi_x))
    t = 0.
    for c in range(geom.nf-1):
        dz = z[c+1]-z[c]
        Fa, Fb = y-U[c], y-U[c+1]
        if Fb > 0:
            t += 2*dz/(math.sqrt(Fa)+math.sqrt(Fb))
            if c+1 == geom.nf-1:
                return (2, t) if y > ux else (1, 2*t)
        else:
            g = (U[c+1]-U[c])/dz
            t += 2*(Fa/g)/math.sqrt(Fa)
            return 1, 2*t
    raise RuntimeError("unreachable")


def predicted_fate(geom, y, k):
    U = geom.r.astype(np.float32).astype(float)*k+geom.phi.astype(np.float32).astype(float)
    top = max(U[1:].max(), float(np.float32(geom.r_x))*k+float(np.float32(geom.phi_x)))
    return (2 if y > top else 1), y-top


def gate1(log):
    out = {}
    dev = "cuda:0"
    wp.init()
    verify_rng(dev)
    out["philox_kat"] = "6627e8d5 e169c58d bc57ac4c 9b00dbd8 matched"
    # ---- b density and quadrature (host)
    fb_closed = G.f_both(.30)
    fb_quad = float(G.fpass_faces(G.step_geometry("M", x=1e9))[-1])
    olds = {}
    for x, ref in ((113/30, .0204963), (5.25, .0210230), (6., .0211142)):
        v = float(G.fpass_faces(G.step_geometry("M", x=x))[-1])
        olds[f"{x:.4f}"] = dict(value=v, reference=ref, rel=v/ref-1)
    gM = G.full_geometry("M")
    fpM = G.fpass_faces(gM)
    fpM2 = G.fpass_faces(gM, panels=3200, order=12)
    bridge_fp = float(G.fpass_faces(G.bridge_geometry())[-1])
    out["b_density"] = dict(f_both_closed=fb_closed, f_both_quadrature=fb_quad, abs_diff=abs(fb_closed-fb_quad),
                            pass_two_sign=abs(fb_closed-fb_quad) < 1e-7, one_sign=olds,
                            pass_one_sign=all(abs(v["rel"]) < 2e-4 for v in olds.values()),
                            M_full_at_b=float(fpM[gM.b_face]), bridge_plateau=bridge_fp,
                            quadrature_refinement_max_rel=float(np.max(np.abs(fpM2/fpM-1))))
    # ---- envelope against resolved analytic extrema
    pr = G.profile("M")
    zz = np.linspace(pr.z_b, pr.z_O, 400001)
    rr, pp = pr.r(zz), pr.phi(zz)
    worst = 0.
    for k in np.linspace(0, 3, 61):
        j = int(np.argmax(rr*k+pp))
        lo, hi = zz[max(j-2, 0)], zz[min(j+2, len(zz)-1)]
        f = lambda s: -(float(pr.r(s))*k+float(pr.phi(s)))
        best = -minimize_scalar(f, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-12)).fun
        best = max(best, float(rr[j]*k+pp[j]))
        worst = max(worst, abs(best-float(G.h_outer(k))))
    # discrete envelope misclassification scale
    ks = np.linspace(0, 1.5, 301)
    dmax = max(abs(G.outer_value(gM, k)-float(G.h_outer(k))) for k in ks)
    out["envelope"] = dict(max_abs_analytic_vs_resolved=worst, pass_1e8=worst < 1e-8,
                           max_abs_discrete_vs_analytic=dmax, h_star=G.H_STAR)
    # ---- collisionless device run: invariants, fates, flight times, open occupancy
    field = P.Field(fpM, np.zeros((2, gM.nbins)))
    sim = P.simulate(gM, 3, field, [950], src_purpose=2, kick_purpose=3, keep_state=True)
    same_y = bool(np.array_equal(sim["y"], sim["y0"]))
    same_k = bool(np.array_equal(sim["k"], sim["k0"]))
    tal = sim["tal"]
    fate = np.where(tal[:, K.T_RET] > 0, 1, np.where(tal[:, K.T_ESC] > 0, 2, 0))
    rng = np.random.default_rng([P.STREAM0, 7])
    pick = rng.choice(len(fate), 4000, replace=False)
    mism, ties, terr = 0, 0, []
    vs = [G.vstar(s) for s in G.SPECIES]
    for i in range(len(fate)):
        pf, margin = predicted_fate(gM, float(sim["y0"][i]), float(sim["k0"][i]))
        if abs(margin) < 1e-5:
            ties += 1
            continue
        mism += int(pf != fate[i])
    for i in pick:
        y, k = float(sim["y0"][i]), float(sim["k0"][i])
        pf, margin = predicted_fate(gM, y, k)
        if abs(margin) < 1e-3:
            continue
        f, t = host_flight(gM, y, k)
        sp = 0 if (i // P.NPAR) % 2 == 0 else 1
        tk = tal[i, K.T_FATE]*vs[sp]
        terr.append(abs(tk/t-1))
    terr = np.array(terr)
    out["collisionless"] = dict(y_bitwise=same_y, k_bitwise=same_k, fate_mismatches=mism, ties_excluded=ties,
                                rays=len(fate), escaped=int((fate == 2).sum()), returned=int((fate == 1).sum()),
                                flight_time_max_rel=float(terr.max()), flight_time_median_rel=float(np.median(terr)),
                                flight_time_frac_over_1e5=float((terr > 1e-5).mean()), flight_time_rays=len(terr),
                                pass_flight=bool(terr.max() < 1e-5), holds=int(sim["cnt"][:, K.C_HOLD].sum()),
                                note="device FP32 streaming against a host FP64 replay of the same face profile")
    # flight time on the face profile against a 16x refined face profile (proxy for the analytic profile)
    gF = G.full_geometry("M", refine=16)
    rel = []
    for i in pick[:1500]:
        y, k = float(sim["y0"][i]), float(sim["k0"][i])
        _, margin = predicted_fate(gF, y, k)
        if abs(margin) < 1e-3 or abs(predicted_fate(gM, y, k)[1]) < 1e-3 or y-5*k < 1e-3:
            continue
        f1, t1 = host_flight(gM, y, k)
        f2, t2 = host_flight(gF, y, k)
        if f1 == f2:
            rel.append(abs(t1/t2-1))
    rel = np.array(rel)
    out["profile_quadrature"] = dict(max_rel=float(rel.max()), p99=float(np.quantile(rel, .99)),
                                     median=float(np.median(rel)), rays=len(rel),
                                     pass_half_percent=bool(rel.max() < .005),
                                     note="face profile against 16x refined faces; rays within 1e-3 T of the T "
                                          "maximum or of the outer envelope excluded (note section 4.5 gate 1)")
    rows = P.reduce_groups(sim, gM, [950])
    pr_ = P.pooled(rows, gM)
    fpb = G.fpass_bins(gM, fpM)
    fo = np.asarray(pr_["f_open"])
    # per-bin SE: 16 interleaved parent blocks within every stratum, delete-one-block jackknife
    _, _, _, wts = P.strata_arrays()
    se = np.zeros((2, gM.nbins))
    for si, s in enumerate(G.SPECIES):
        r = sim["res"][si*P.NPAR:(si+1)*P.NPAR, :gM.nbins]*wts[:, None]
        blk = np.array([r[np.arange(P.NPAR) % 16 == b].sum(0) for b in range(16)])
        tot = blk.sum(0)
        jk = (tot-blk)*16/15
        se[si] = np.sqrt(15/16*((jk-jk.mean(0))**2).sum(0))*G.nu_entry(s)*G.L_C/(2*gM.Vp)
    zsc = (fo-fpb)/se
    out["open_occupancy"] = dict(f_pass_bins=fpb.tolist(), f_open_D=fo[0].tolist(), f_open_T=fo[1].tolist(),
                                 se_D=se[0].tolist(), se_T=se[1].tolist(), z_max=float(np.abs(zsc).max()),
                                 chi2=float((zsc**2).sum()), dof=int(zsc.size),
                                 max_rel_D=float(np.max(np.abs(fo[0]/fpb-1))),
                                 max_rel_T=float(np.max(np.abs(fo[1]/fpb-1))),
                                 weighted_rel=float(np.sum(gM.Vp*np.abs(fo.mean(0)-fpb))/np.sum(gM.Vp*fpb)))
    # crossings of each face family by collisionless rays
    out["face_crossings"] = dict(note="rays launched per group 131072; returned rays turn before O, escaped cross all",
                                 escaped_cross_all=int((fate == 2).sum()))
    # ---- determinism: two block schedules (compaction at different points)
    fieldW = P.Field(fpM, np.zeros((2, gM.nbins)))
    a = P.simulate(gM, 2, fieldW, [951], src_purpose=2, kick_purpose=3)
    b = P.simulate(gM, 2, fieldW, [951], src_purpose=2, kick_purpose=3, nt0=29, target=7e6, block_cap=1000)
    cols_same = bool(np.array_equal(a["tal"], b["tal"]) and np.array_equal(a["cnt"], b["cnt"]))
    denom = np.maximum(np.abs(a["res"]), 1e-300)
    res_rel = float(np.max(np.abs(a["res"]-b["res"])/denom*(np.abs(a["res"]) > 1e-30)))
    out["determinism"] = dict(tallies_and_counts_bitwise=cols_same, residence_max_rel=res_rel,
                              launches=[a["launches"], b["launches"]], pass_=cols_same and res_rel < 1e-6)
    rowsW = P.reduce_groups(a, gM, [951])
    out["conservation_warm"] = {s: {k: rowsW[0][s][k] for k in ("cons_max", "cons_mean", "energy_max",
                                                                "energy_mean", "fatal", "holds")}
                                for s in G.SPECIES}
    out["seconds"] = sim["seconds"]+a["seconds"]+b["seconds"]
    return out


# ---------------------------------------------------------------- gate 5

def custom_state(geom, sp, y, k, cell, pos, wpar, dirn, closed=None):
    n = len(y)
    return dict(y=y, k=k, cell=cell, pos=pos, wpar=wpar, dirn=dirn, sp=sp, local=np.arange(n) % P.NPAR,
                stream=np.array([P.stream(4, 0, int(s)) for s in sp]), closed=closed if closed is not None else
                np.zeros(n))


def pump_only(log):
    gM = G.full_geometry("M")
    n = 1024
    sp = np.arange(n) % 2
    y = np.full(n, -.5)
    k = np.full(n, 1.)
    Ub = .30*1.-1.
    st = custom_state(gM, sp, y, k, np.full(n, gM.b_face), np.zeros(n), np.full(n, math.sqrt(-.5-Ub)), np.ones(n),
                      closed=np.ones(n))
    field = P.Field(np.full(gM.nf, .02684), np.zeros((2, gM.nbins)))
    out = {}
    worst = 0.
    secs = 0.
    for h in (.1, 1., 5.):
        sim = P.simulate(gM, 3, field, None, custom=st, horizon=h)
        secs += sim["seconds"]
        S = sim["tal"][:, K.T_RES]
        R = sim["res"][:, gM.nbins:].sum(1)
        th = np.array([sim["nh"][s]*2*sim["dth"][s]/G.vstar(G.SPECIES[s]) for s in sp])
        Se = np.exp(-th/G.TAU_PUMP)
        e1 = float(np.max(np.abs(S/Se-1)))
        e2 = float(np.max(np.abs(R/(G.TAU_PUMP*(1-Se))-1)))
        e3 = float(np.max(np.abs(sim["tal"][:, K.T_PUMP]+S-1)))
        worst = max(worst, e1, e2, e3)
        out[str(h)] = dict(S_rel=e1, R_rel=e2, sum_rel=e3, S_mean=float(S.mean()))
    out["pass"] = worst < 1e-5
    out["seconds"] = secs
    return out


def velocity_tests(log):
    dev = "cuda:0"
    tab = wp.array(P.tables(), dtype=wp.vec3, device=dev)
    out = {}
    t0 = monotonic()
    # Maxwellian stationarity after one tau0 in a unit-density bath (d_D = d_T = .5), both masses
    n = 1 << 20
    for si, s in enumerate(G.SPECIES):
        rng = np.random.default_rng([P.STREAM0, 40+si])
        v0 = (rng.standard_normal((n, 3))*math.sqrt(.5)).astype(np.float32)
        v = wp.array(v0, dtype=wp.vec3, device=dev)
        h, steps = 1e-3, 1000
        for start in range(0, steps, 250):
            wp.launch(K.kick_only, dim=n, inputs=[v, tab, si, 2, h, .5, .5, 250, start, P.stream(4, 1, si), 1],
                      device=dev)
        V = v.numpy().astype(float)
        u2 = (V**2).sum(1)
        comp = (V**2).mean(0)
        se_c = (V**2).std(0)/math.sqrt(n)
        m2, m4 = u2.mean(), (u2**2).mean()
        se2, se4 = u2.std()/math.sqrt(n), (u2**2).std()/math.sqrt(n)
        heat = float(u2.mean()-(v0.astype(float)**2).sum(1).mean())
        ok = (np.all(np.abs(comp-.5) < 3*se_c+.005*.5) and abs(m2-1.5) < 3*se2+.005*1.5
              and abs(m4-3.75) < 3*se4+.005*3.75)
        out[f"maxwell_{s}"] = dict(var_components=comp.tolist(), u2=m2, u4=m4, se_u2=se2, se_u4=se4, heat=heat,
                                   pass_=bool(ok))
    # one-step moments against the generator
    worst = []
    for u in (0., .1, 1., 2., 5.):
        for si, s in enumerate(G.SPECIES):
            v0 = wp.vec3(u*.6, u*.0, u*.8)
            h = 1e-2
            dv = wp.zeros(n, dtype=wp.vec3, device=dev)
            wp.launch(K.one_step, dim=n, inputs=[v0, tab, si, h, .5, .5, P.stream(4, 2, si), 1, dv], device=dev)
            d = dv.numpy().astype(float)
            V0 = np.array([u*.6, 0., u*.8])
            A, C, B = (.5*P.triple(u, G.MASS[s], G.MASS["D"])+.5*P.triple(u, G.MASS[s], G.MASS["T"]))[0]
            mean_e = -A*h*V0
            nn = V0/u if u > 0 else np.zeros(3)
            cov_e = h*(B*np.eye(3)+(C-B)*np.outer(nn, nn)) if u > 0 else h*B*np.eye(3)
            mu = d.mean(0)
            se_mu = d.std(0)/math.sqrt(n)
            cv = np.cov(d.T)
            dd = d-mu
            se_cv = np.sqrt(np.var(dd[:, :, None]*dd[:, None, :], axis=0)/n)
            dy = 2*d@V0+(d**2).sum(1)
            ey = h*(-2*A*u*u+C+2*B)+A*A*h*h*u*u
            z = dict(mean=float(np.max(np.abs(mu-mean_e)/(se_mu+1e-30))),
                     cov=float(np.max(np.abs(cv-cov_e)/(se_cv+1e-30))),
                     dy=float(abs(dy.mean()-ey)/(dy.std()/math.sqrt(n))))
            worst.append(max(z.values()))
            out[f"onestep_{s}_u{u}"] = z
    out["onestep_pass"] = bool(max(worst) < 4)
    # pitch-only decay of P1 and P2 at fixed speed
    for si, s in enumerate(G.SPECIES):
        u = 1.5
        v0 = np.tile(np.array([0., 0., u], np.float32), (n, 1))
        v = wp.array(v0, dtype=wp.vec3, device=dev)
        h, steps = 1e-3, 2000
        wp.launch(K.kick_only, dim=n, inputs=[v, tab, si, 1, h, .5, .5, steps, 0, P.stream(4, 3, si), 1],
                  device=dev)
        V = v.numpy().astype(float)
        mu = V[:, 2]/np.linalg.norm(V, axis=1)
        B = (.5*P.triple(u, G.MASS[s], G.MASS["D"])+.5*P.triple(u, G.MASS[s], G.MASS["T"]))[0][2]
        Dth = h*B/(2*u*u)
        p1, p2 = mu.mean(), (1.5*mu**2-.5).mean()
        e1, e2 = math.exp(-2*Dth*steps), math.exp(-6*Dth*steps)
        se1, se2 = mu.std()/math.sqrt(n), (1.5*mu**2-.5).std()/math.sqrt(n)
        speed = float(np.max(np.abs(np.linalg.norm(V, axis=1)-u)))
        out[f"pitch_{s}"] = dict(P1=p1, P1_expected=e1, z1=(p1-e1)/se1, P2=p2, P2_expected=e2, z2=(p2-e2)/se2,
                                 speed_change_max=speed, pass_=bool(abs(p1-e1) < 3*se1+.002 and
                                                                     abs(p2-e2) < 3*se2+.002))
    wp.synchronize_device(dev)
    out["seconds"] = monotonic()-t0
    return out


def spatial_equilibrium(log):
    gM = G.full_geometry("M")
    geom = G.full_geometry("M")
    geom.phi_x = 1e6                     # reflecting outer face
    n = 65536
    rng = np.random.default_rng([P.STREAM0, 50])
    # equilibrium sample exp(-phi) dz / r on the kernel's piecewise-linear r and phi
    sub = 64
    zs, ws, cs, xs = [], [], [], []
    for c in range(geom.nf-1):
        z0, z1 = geom.z[c], geom.z[c+1]
        s = (np.arange(sub)+.5)/sub
        r = geom.r[c]+(geom.r[c+1]-geom.r[c])*s
        ph = geom.phi[c]+(geom.phi[c+1]-geom.phi[c])*s
        ws.append(np.exp(-ph)/r*(z1-z0)/sub)
        cs.append(np.full(sub, c))
        xs.append(s*(z1-z0))
    ws, cs, xs = np.concatenate(ws), np.concatenate(cs), np.concatenate(xs)
    prob = ws/ws.sum()
    pick = rng.choice(len(ws), n, p=prob)
    width = np.array([(geom.z[c+1]-geom.z[c])/sub for c in cs[pick]])
    cell = cs[pick]
    pos = np.clip(xs[pick]+(rng.random(n)-.5)*width, 0, None)
    fr = pos/(geom.z[cell+1]-geom.z[cell])
    r = geom.r[cell]+(geom.r[cell+1]-geom.r[cell])*fr
    ph = geom.phi[cell]+(geom.phi[cell+1]-geom.phi[cell])*fr
    V = rng.standard_normal((n, 3))*math.sqrt(.5)
    y = (V**2).sum(1)+ph
    k = (V[:, 0]**2+V[:, 1]**2)/r
    sp = np.arange(n) % 2
    st = custom_state(geom, sp, y, k, cell, pos, np.abs(V[:, 2]), np.where(V[:, 2] >= 0, 1, -1))
    dens = 500.
    field = P.Field(np.full(geom.nf, 2*dens), np.zeros((2, geom.nbins)))
    ticks = 20000
    hz = ticks*geom.L/P.TICKS/(G.vstar("T")*G.TAU_PUMP)
    sim = P.simulate(geom, 2, field, None, custom=st, horizon=hz, inner_reflect=True, keep_state=True, pump=False)
    # final positions (all histories stop at the horizon; T stops at the same tick count as D)
    binf = geom.bin_of[sim["cell"]]
    cnt = np.bincount(binf, minlength=geom.nbins).astype(float)
    pb = np.bincount(geom.bin_of[cs], weights=prob, minlength=geom.nbins)
    exp = n*pb
    order = np.argsort(np.arange(geom.nbins))
    # merge bins with < 25 expected counts into their neighbours
    groups, cur, acc = [], [], 0.
    for b in order:
        cur.append(b)
        acc += exp[b]
        if acc >= 25:
            groups.append(cur)
            cur, acc = [], 0.
    if cur:
        groups[-1] += cur
    O = np.array([cnt[g].sum() for g in groups])
    E = np.array([exp[g].sum() for g in groups])
    x2 = float(((O-E)**2/E).sum())
    dof = len(groups)-1
    pval = float(chi2.sf(x2, dof))
    vpar = sim["dirn"]*sim["wpar"].astype(float)
    cur_z = []
    for g in groups:
        sel = np.isin(binf, g)
        if sel.sum() > 30:
            cur_z.append(float(vpar[sel].mean()/(vpar[sel].std()/math.sqrt(sel.sum()))))
    fr = sim["pos"]/(geom.z[sim["cell"]+1]-geom.z[sim["cell"]])
    phf = geom.phi[sim["cell"]]+(geom.phi[sim["cell"]+1]-geom.phi[sim["cell"]])*fr
    u2 = sim["y"].astype(float)-phf
    return dict(chi2=x2, dof=dof, p_value=pval, pass_chi2=pval > .001, current_z=cur_z,
                pass_current=bool(np.all(np.abs(cur_z) < 3.5)), u2_mean=float(u2.mean()),
                u2_se=float(u2.std()/math.sqrt(n)), observed=O.tolist(), expected=E.tolist(), bath_density=dens,
                ticks=ticks, seconds=sim["seconds"], holds=int(sim["cnt"][:, K.C_HOLD].sum()),
                fatal=int((sim["cnt"][:, K.C_FATAL] != 0).sum()))


def main():
    from opentrap.runctl import lower_priority, PauseRequest
    lower_priority()
    if PauseRequest().requested():
        return 3
    doc = {}
    t0 = monotonic()
    for name, fn in (("gate1", gate1), ("pump_only", pump_only), ("velocity", velocity_tests),
                     ("spatial_equilibrium", spatial_equilibrium)):
        t = monotonic()
        doc[name] = fn(print)
        doc[name] = json.loads(json.dumps(doc[name], default=lambda o: o.item() if hasattr(o, "item") else float(o)))
        for key, val in doc[name].items():
            print(name, key, json.dumps(val)[:1500], flush=True)
        print(name, round(monotonic()-t, 1), "s", flush=True)
        if PauseRequest().requested():
            return 3
    doc["wall_seconds"] = monotonic()-t0
    doc["code"] = P.code_identity()
    P.save("gates.json", doc)
    print(json.dumps(doc, default=float)[:6000], flush=True)
    return 0
