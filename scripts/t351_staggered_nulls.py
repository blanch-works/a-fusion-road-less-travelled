"""T-351 · Staggered-null magnetic insulation (Council 18 seat A entry 1; kill round rows "N · 06" and "N control").

Shell 2R/3 < r < R, isothermal faces, field B = b n(r) x r (tangent to every sphere, poles where r is along n).
Local symmetric conduction K = kperp I + (kpar - kperp) bb, Braginskii electrons and ions (Z = 1, no Hall) at the
local abs B, so the poles conduct as unmagnetised. Aligned n = z against a linear quarter turn of n with depth.

Two-sided variational bounds on the conductance G (unit temperature drop):
  upper  G <= int grad T . K grad T          T = T0(r) + sum phi_n(r) Y_lm,   T0 the isotropic profile, phi_n bubbles
  lower  1/G <= int j . K^-1 j               j = r_hat/(4 pi r^2) + sum a_lm Y/r^2 r_hat + poloidal + toroidal (div j = 0)
Trial spaces enlarged in l up to 16. Quadrature per radius in a frame aligned with n(r), graded at the poles.
"""
import argparse
import json
import math
import sys
import time

import numpy as np
from numpy.polynomial import legendre as npleg
from scipy.linalg import solve

from c17_batches import ROOT, MIRROR, digest, encode
sys.path.insert(0, str(ROOT/"src"))
from opentrap.species import E_CHARGE as E, MU0, AMU, M_ELECTRON as ME  # noqa: E402

HERE = ROOT/"scripts/t351_staggered_nulls.py"
OUT = ROOT/"findings/t351_staggered_nulls.json"
BACKUP = MIRROR/"t351"
MU_I = 2.5                                   # equal D-T, ion mass in u
R0, T0_EV, RHO0, BRMS0, VCOMP = .035, 100., .06, 10.8, 55e3   # Langendorf & Hsu case 2; compression speed
CS = (1., 2., 4., 8., 12.5)
LS = (0, 1, 2, 4, 8, 12, 16)
LMAX, NR = 16, 8


def plasma(C, ions=True):
    """Frozen-flux snapshot C: B ~ C^2, T ~ C^2, rho ~ C^3, R ~ 1/C. Braginskii kpar, kperp(B) (W/m/K)."""
    T, n, R = T0_EV*C*C, RHO0*C**3/(MU_I*AMU), R0/C
    ncm = n*1e-6
    lnl = max(2., 24.-math.log(math.sqrt(ncm)/T))
    te = 3.44e5*T**1.5/(ncm*lnl)
    ti = 2.09e7*T**1.5*math.sqrt(MU_I)/(ncm*lnl)
    ke, ki = n*T*E*te/ME, (n*T*E*ti/(MU_I*AMU) if ions else 0.)

    def kperp(B):
        xe, xi = E*B/ME*te, E*B/(MU_I*AMU)*ti
        return (ke*(4.664*xe**2+11.92)/(xe**4+14.79*xe**2+3.7703)
                + ki*(2*xi**2+2.645)/(xi**4+2.70*xi**2+.677))
    return dict(C=C, T_eV=T, n=n, R=R, lnL=lnl, tau_e=te, kpar=3.1616*ke+3.906*ki, kperp=kperp,
                eta=1.03e-4*lnl/T**1.5, Brms=BRMS0*C*C, x_e_rms=E*BRMS0*C*C/ME*te)


def theta_grid(ng=10):
    """Composite Gauss in theta on panels graded towards both poles; weights include sin(theta)."""
    t = np.array([0, 1e-4, 1e-3, 1e-2, .03, .1, .2, .35, .5, .65, .8, 1.])*math.pi/2
    edges = np.concatenate([t, math.pi-t[-2::-1]])
    x, w = npleg.leggauss(ng)
    th, wt = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        th.append((a+b)/2+(b-a)/2*x)
        wt.append((b-a)/2*w)
    th, wt = np.concatenate(th), np.concatenate(wt)
    return th, wt*np.sin(th)


def real_sh(L, th, ph):
    """Real orthonormal Y_lm (l <= L) and their surface gradients (theta, phi components) at global (th, ph),
    from the normalised associated-Legendre recurrence (columns ordered by l, then m = 0, cos m, sin m)."""
    st, ct = np.sin(th), np.cos(th)
    p = {(0, 0): np.full_like(th, 1/math.sqrt(4*math.pi))}
    for m in range(1, L+1):
        p[m, m] = math.sqrt((2*m+1)/(2*m))*st*p[m-1, m-1]
    for m in range(L):
        p[m+1, m] = math.sqrt(2*m+3)*ct*p[m, m]
        for l in range(m+2, L+1):
            p[l, m] = math.sqrt((4*l*l-1)/(l*l-m*m))*(ct*p[l-1, m]-math.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1))*p[l-2, m])
    Y, Gt, Gp, ells = [], [], [], []
    for l in range(L+1):
        for m in range(l+1):
            pl = p[l, m]
            dp = (l*ct*pl-(math.sqrt((2*l+1)/(2*l-1)*(l*l-m*m))*p[l-1, m] if l > m else 0.))/st
            if m == 0:
                Y.append(pl), Gt.append(dp), Gp.append(np.zeros_like(pl)), ells.append(l)
                continue
            c, s_ = np.cos(m*ph)*math.sqrt(2), np.sin(m*ph)*math.sqrt(2)
            Y += [pl*c, pl*s_]
            Gt += [dp*c, dp*s_]
            Gp += [-m*pl/st*s_, m*pl/st*c]
            ells += [l, l]
    return np.array(Y).T, np.array(Gt).T, np.array(Gp).T, np.array(ells)


def nvec(r, R, twisted, tilt=0.):
    """Pole axis: aligned along z (or tilted rigidly), twisted: linear quarter turn from z at r_i to x at R."""
    ri = 2*R/3
    a = (math.pi/2*(r-ri)/(R-ri) if twisted else 0.)+tilt
    da = (math.pi/2/(R-ri) if twisted else 0.)
    return np.array([math.sin(a), 0., math.cos(a)]), da*np.array([math.cos(a), 0., -math.sin(a)]), a


def assemble(P, twisted, L=LMAX, nr=NR, nrq=12, ng=10, nphi=48, kfun=None, tilt=0.):
    """Angular-radial assembly of both quadratic forms at full L; sub-ladders are index subsets."""
    R = P["R"]
    ri = 2*R/3
    xr, wr = npleg.leggauss(nrq)
    rs, wrs = ri+(R-ri)*(xr+1)/2, (R-ri)/2*wr
    th1, wth = theta_grid(ng)
    ph1 = 2*math.pi*np.arange(nphi)/nphi
    TH, PH = np.meshgrid(th1, ph1, indexing="ij")
    W = (wth[:, None]*np.full(nphi, 2*math.pi/nphi)[None, :]).ravel()
    loc = np.stack([np.sin(TH)*np.cos(PH), np.sin(TH)*np.sin(PH), np.cos(TH)], -1).reshape(-1, 3)
    bloc = np.stack([-np.sin(PH), np.cos(PH), np.zeros_like(PH)], -1).reshape(-1, 3)    # phi_hat about n
    sl = np.sin(TH).ravel()
    s = (rs-ri)/(R-ri)
    Pn = np.array([npleg.legval(2*s-1, np.eye(nr)[k]) for k in range(nr)])               # (nr, nrq)
    dPn = np.array([npleg.legval(2*s-1, npleg.legder(np.eye(nr)[k]))*2/(R-ri) for k in range(nr)])
    phi, dphi = s*(1-s)*Pn, s*(1-s)*dPn+(1-2*s)/(R-ri)*Pn                                  # bubbles
    T0p = -1/rs**2/(1/ri-1/R)
    out = dict(S0=[], S1=[], R0=[], Tgg=[], Tgh=[], Thh=[])
    energy = diss = 0.
    b = P["Brms"]/math.sqrt(2/3*.6*(R**5-ri**5)/(R**3-ri**3))
    for k, r in enumerate(rs):
        n, dn, a = nvec(r, R, twisted, tilt)
        c, s_ = math.cos(a), math.sin(a)
        rot = np.array([[c, 0, s_], [0, 1, 0], [-s_, 0, c]])                                # local z -> n
        g, bh = loc@rot.T, bloc@rot.T
        th, ph = np.arccos(np.clip(g[:, 2], -1, 1)), np.arctan2(g[:, 1], g[:, 0])
        Y, Gt, Gp, ells = real_sh(L, th, ph)
        that = np.stack([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)], -1)
        phat = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], -1)
        bt, bp = np.sum(bh*that, 1), np.sum(bh*phat, 1)
        Bmag = b*r*sl
        kp = np.full_like(Bmag, P["kpar"]) if kfun is None else kfun(Bmag)[0]
        kq = P["kperp"](Bmag) if kfun is None else kfun(Bmag)[1]
        Gb = Gt*bt[:, None]+Gp*bp[:, None]
        wk = W[:, None]
        out["S0"].append((Y*wk*kq[:, None]).T@Y)
        out["S1"].append((Gt*wk*kq[:, None]).T@Gt+(Gp*wk*kq[:, None]).T@Gp+(Gb*wk*(kp-kq)[:, None]).T@Gb)
        out["R0"].append((Y*wk/kq[:, None]).T@Y)
        dk = (1/kq-1/kp)[:, None]
        Hb = -Gp*bt[:, None]+Gt*bp[:, None]                                                 # b . (r x grad Y)
        out["Tgg"].append((Gt*wk/kq[:, None]).T@Gt+(Gp*wk/kq[:, None]).T@Gp-(Gb*wk*dk).T@Gb)
        out["Tgh"].append((Gt*wk/kq[:, None]).T@(-Gp)+(Gp*wk/kq[:, None]).T@Gt-(Gb*wk*dk).T@Hb)
        out["Thh"].append((Gp*wk/kq[:, None]).T@Gp+(Gt*wk/kq[:, None]).T@Gt-(Hb*wk*dk).T@Hb)
        J = b/MU0*(2*n+r*dn-r*(g@dn)[:, None]*g)
        energy += wrs[k]*r*r*np.sum(W*Bmag**2)/(2*MU0)
        diss += wrs[k]*r*r*np.sum(W*P["eta"]*np.sum(J*J, 1))
    for key in out:
        out[key] = np.array(out[key])
    out.update(rs=rs, wr=wrs, phi=phi, dphi=dphi, P=Pn, dP=dPn, T0p=T0p, ells=ells, ri=ri, R=R, nr=nr,
               tau_eta=energy/diss, b=b)
    return out


def bounds(A, Lc):
    """Upper and lower conductance bounds with the trial space cut at l <= Lc."""
    rs, wr, nr, ells = A["rs"], A["wr"], A["nr"], A["ells"]
    idx = np.where(ells <= Lc)[0]
    s4 = math.sqrt(4*math.pi)
    w2 = wr*rs**2
    # upper: base T0 (angularly constant) + bubbles x Y
    S0, S1 = A["S0"][:, idx][:, :, idx], A["S1"][:, idx][:, :, idx]
    E00 = np.sum(w2*A["T0p"]**2*4*math.pi*A["S0"][:, 0, 0])
    Q = (np.einsum("k,nk,mk,kij->nimj", w2, A["dphi"], A["dphi"], S0, optimize=True)
         + np.einsum("k,nk,mk,kij->nimj", wr, A["phi"], A["phi"], S1, optimize=True))
    m = nr*len(idx)
    Q = Q.reshape(m, m)
    bq = np.einsum("k,k,nk,ki->ni", w2, A["T0p"]*s4, A["dphi"], S0[:, 0, :]).reshape(m)
    up = E00-bq@ridge_solve(Q, bq)
    # lower: j = r_hat/(4 pi r^2) + a/r^2 Y r_hat + poloidal (P_n) + toroidal (chi_n), l >= 1
    j1 = idx[ells[idx] >= 1]
    ll = (ells[j1]*(ells[j1]+1)).astype(float)
    R0 = A["R0"]
    c0 = np.sum(w2/rs**4*R0[:, 0, 0])/(4*math.pi)
    rad_a = 1/rs**2                                                   # radial profile of a-terms
    rad_p = A["P"]/rs                                                 # times l(l+1)
    tan_p = (A["P"]+rs*A["dP"])/rs                                    # (r P)'/r
    R0s = R0[:, j1][:, :, j1]
    Tgg, Tgh, Thh = (A[k][:, j1][:, :, j1] for k in ("Tgg", "Tgh", "Thh"))
    na = len(j1)
    blocks = {}
    blocks["aa"] = np.einsum("k,kij->ij", w2*rad_a**2, R0s)
    blocks["ap"] = np.einsum("k,mk,kij->imj", w2*rad_a, rad_p, R0s)*ll[None, None, :]
    blocks["pp"] = (np.einsum("k,nk,mk,kij->nimj", w2, rad_p, rad_p, R0s, optimize=True)*np.outer(ll, ll)[None, :, None, :]
                    + np.einsum("k,nk,mk,kij->nimj", w2, tan_p, tan_p, Tgg, optimize=True))
    blocks["pt"] = -np.einsum("k,nk,mk,kij->nimj", w2, tan_p, A["P"], Tgh, optimize=True)
    blocks["tt"] = np.einsum("k,nk,mk,kij->nimj", w2, A["P"], A["P"], Thh, optimize=True)
    npn = nr*na
    M = np.zeros((na+2*npn, na+2*npn))
    M[:na, :na] = blocks["aa"]
    M[:na, na:na+npn] = blocks["ap"].reshape(na, npn)
    M[na:na+npn, :na] = M[:na, na:na+npn].T
    M[na:na+npn, na:na+npn] = blocks["pp"].reshape(npn, npn)
    M[na:na+npn, na+npn:] = blocks["pt"].reshape(npn, npn)
    M[na+npn:, na:na+npn] = M[na:na+npn, na+npn:].T
    M[na+npn:, na+npn:] = blocks["tt"].reshape(npn, npn)
    bl = np.zeros(na+2*npn)
    bl[:na] = np.einsum("k,ki->i", w2*rad_a/(rs**2*s4), R0[:, 0, j1])
    bl[na:na+npn] = (np.einsum("k,mk,ki->mi", w2/(rs**2*s4), rad_p, R0[:, 0, j1])*ll[None, :]).reshape(npn)
    lo = 1/(c0-bl@ridge_solve(M, bl)) if na else 1/c0
    return dict(L=Lc, upper=float(up), lower=float(lo), n_upper=m, n_lower=len(bl))


def ridge_solve(Q, b):
    """Solve on the trial subspace; a relative ridge of 1e-13 only shrinks the subspace minimum (bounds stay valid)."""
    if not len(b):
        return b
    tr = np.trace(Q)/len(b)
    return solve(Q+1e-13*tr*np.eye(len(b)), b, assume_a="pos")


def iso_exact(k, R):
    ri = 2*R/3
    return 4*math.pi*k/(1/ri-1/R)


def gates():
    """Isotropic exact, null limit, rigid-rotation invariance, upper >= lower."""
    P = plasma(1.)
    out = {}
    iso = lambda B: (np.full_like(B, 7.), np.full_like(B, 7.))      # noqa: E731
    for tw in (False, True):
        A = assemble(P, tw, L=4, kfun=iso)
        b = bounds(A, 4)
        ex = iso_exact(7., P["R"])
        out[f"isotropic_{'twisted' if tw else 'aligned'}"] = dict(upper=b["upper"]/ex-1, lower=b["lower"]/ex-1)
    null = lambda B: (np.full_like(B, P["kpar"]), np.full_like(B, P["kpar"]))   # noqa: E731
    b = bounds(assemble(P, True, L=4, kfun=null), 4)
    out["null_limit"] = dict(upper=b["upper"]/iso_exact(P["kpar"], P["R"])-1, lower=b["lower"]/iso_exact(P["kpar"], P["R"])-1)
    for tw in (False, True):
        b1 = bounds(assemble(P, tw, L=8), 8)
        b2 = bounds(assemble(P, tw, L=8, tilt=.7), 8)
        out[f"rotation_{'twisted' if tw else 'aligned'}"] = dict(upper=b2["upper"]/b1["upper"]-1, lower=b2["lower"]/b1["lower"]-1)
    q1 = bounds(assemble(P, True, L=8), 8)
    q2 = bounds(assemble(P, True, L=8, nrq=24, ng=16, nphi=72), 8)
    out["quadrature_doubling"] = dict(upper=q2["upper"]/q1["upper"]-1, lower=q2["lower"]/q1["lower"]-1)
    r1 = bounds(assemble(P, True, L=8, nr=12), 8)
    out["radial_basis_8_to_12"] = dict(upper=r1["upper"]/q1["upper"]-1, lower=r1["lower"]/q1["lower"]-1)
    out["ok"] = bool(max(abs(v) for k in ("isotropic_aligned", "isotropic_twisted", "null_limit")
                         for v in out[k].values()) < 1e-10
                     and max(abs(v) for k in ("rotation_aligned", "rotation_twisted") for v in out[k].values()) < 1e-8)
    return out


def snapshot(C, ions=True):
    P = plasma(C, ions)
    res = dict(C=C, R_m=P["R"], T_eV=P["T_eV"], n_m3=P["n"], B_rms_T=P["Brms"], lnL=P["lnL"], x_e_rms=P["x_e_rms"],
               kpar=P["kpar"], kperp_rms=float(P["kperp"](np.array([P["Brms"]]))[0]))
    gun, gref = iso_exact(P["kpar"], P["R"]), iso_exact(res["kperp_rms"], P["R"])
    res.update(G_unmagnetised=gun, G_no_null_reference=gref)
    for tw in (False, True):
        A = assemble(P, tw)
        lad = [bounds(A, Lc) for Lc in LS]
        for row in lad:
            row["excess_area_upper"] = (row["upper"]-gref)/gun
            row["excess_area_lower"] = (row["lower"]-gref)/gun
        res["twisted" if tw else "aligned"] = dict(ladder=lad, tau_eta_s=A["tau_eta"], b_T_per_m=A["b"])
    res["t_compress_s"] = P["R"]/VCOMP
    al, tw = res["aligned"]["ladder"][-1], res["twisted"]["ladder"][-1]
    f2_pass, f2_kill = tw["upper"] <= .5*al["lower"], tw["lower"] > .5*al["upper"]
    area_pass, area_kill = tw["excess_area_upper"] <= .005, tw["excess_area_lower"] > .005
    diff_ok = res["twisted"]["tau_eta_s"] > res["t_compress_s"] and res["aligned"]["tau_eta_s"] > res["t_compress_s"]
    res["marks"] = dict(factor_two_pass=bool(f2_pass), factor_two_kill=bool(f2_kill), area_pass=bool(area_pass),
                        area_kill=bool(area_kill), diffusion_ok=bool(diff_ok),
                        bounds_closed_twisted=bool(tw["upper"] <= 1.1*tw["lower"]),
                        bounds_closed_aligned=bool(al["upper"] <= 1.1*al["lower"]))
    res["verdict"] = ("pass" if f2_pass and area_pass and diff_ok else
                      "kill" if f2_kill or area_kill or not diff_ok else "deferred (bounds overlap at l = 16)")
    res["radial_T_invariance"] = res["twisted"]["ladder"][0]["upper"]/res["aligned"]["ladder"][0]["upper"]-1
    return res


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    t0 = time.process_time()
    rep = RunReporter(title="t351_staggered_nulls", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "run"], run_key="t351_staggered_nulls",
                      workers=1, workers_max=1)
    keys = ["gates"]+[f"C{c}" for c in CS]
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    ck = BACKUP/"t351_checkpoint.json"
    doc = json.loads(ck.read_text(encoding="utf-8")) if ck.exists() else dict(test="T-351", snapshots={})
    BACKUP.mkdir(parents=True, exist_ok=True)
    for key in keys:
        if rep.control().pause or PauseRequest().requested():
            ck.write_bytes(encode(doc))
            rep.close(state="paused", message="paused between snapshots")
            return 3
        rep.unit_started("Units", key)
        if key == "gates" and "gates" not in doc:
            doc["gates"] = gates()
        elif key.startswith("C") and key not in doc["snapshots"]:
            doc["snapshots"][key] = snapshot(float(key.split()[0][1:]), ions="electrons" not in key)
        ck.write_bytes(encode(doc))
        rep.unit_done("Units", key)
        print(key, round(time.process_time()-t0, 1), flush=True)
    sn = [doc["snapshots"][f"C{c}"] for c in CS]
    doc["verdict"] = ("pass" if all(s["verdict"] == "pass" for s in sn) else
                      "kill" if any(s["verdict"] == "kill" for s in sn) else "deferred")
    doc["cpu_seconds"] = time.process_time()-t0
    doc["sources"] = {HERE.relative_to(ROOT).as_posix(): digest(HERE.read_bytes())}
    data = encode(doc)
    for p in (OUT, BACKUP/OUT.name):
        p.write_bytes(data)
    rep.close(state="finished", message=doc["verdict"])
    print(json.dumps(dict(verdict=doc["verdict"], gates_ok=doc["gates"]["ok"])), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    ap.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
