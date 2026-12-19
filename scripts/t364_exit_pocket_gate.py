"""T-364: three Council 19 first screens (kill-round rows W2, P1, B4).

W2 (cluster 13, seat C concept 1, shallow-plug alpha-wave ejector).  Host: the x = 2 plain-tandem row of T-350's
A7 case, archive /reflector_ideal/R20_separated/rows/0 (T_e 45 keV, x 2, kappa 0, e Phi_i 60 keV, choke 20,
plug 3.07, 1.25 T, fuel return capped at 78 s).  Step 1 is t356_alpha_waves.py t364 (waves at this row's own
alpha fraction, T-360's proxy).  Step 2 here: T-358/T-360 first contact with the two-face natural exits, scored
as escape above 150 keV with a perfect exit at every contact (upper) or K_perp drained to the escape boundary
(lower).  Marks: kill below .88 with every valid line; go further needs >= max(.88, 1 - .05/(a tau_He)) with the
funded lines, tau_He from the T-362 operator at this mask and x, >= 65 % of line power to electrons and < 20 % to
fuel.  Plant price: T-350 ledger at x = 2 with the alpha heating the ejector carries out removed
(Delta H = D 3520 keV Delta E_out), A7 return and the host's own fuel lifetime; T-362's in-cap re-optimisation
side by side.

Imports t358_first_contact, t356_alpha_waves, t362_helium_debt and t350_plant_ledger unchanged.
"""
import argparse
import json
import math
import shutil
import sys
from time import monotonic, process_time

import numpy as np

from c17_batches import ROOT, MIRROR, digest, encode
import t350_plant_ledger as PL
import t356_alpha_waves as W
import t358_first_contact as F
import t362_helium_debt as H

HERE = ROOT/"scripts/t364_exit_pocket_gate.py"
OUT = ROOT/"findings/t364_exit_pocket_gate.json"
BACKUP = MIRROR/"t364"
W2_HOST = "A7_x2"
W2_MASK = dict(rt=20., rp=3.07, phi_kV=60., Z=2)
W2_KILL, E_SHARE, F_SHARE = .88, .65, .20
CAPS = dict(w2=12*60., p1=6*60., b4=4*60.)


def load():
    return json.loads(OUT.read_bytes()) if OUT.exists() else dict(test="T-364")


def save(doc):
    OUT.write_bytes(encode(W.clean(doc)))
    BACKUP.mkdir(parents=True, exist_ok=True)
    shutil.copy2(OUT, BACKUP/OUT.name)


def clock(cap):
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause, c0 = PauseRequest(), process_time()

    def check():
        if pause.requested():
            raise InterruptedError("PAUSE")
        if process_time()-c0 > cap:
            raise TimeoutError("CPU cap")
    return check, c0


# ---------------------------------------------------------------- W2
def ash_mark(tau_he, a):
    return max(W2_KILL, 1-H.ASH/(a*tau_he))


def heat_cut(r, m, dE):
    """Ledger row with the alpha heating the ejector carries out removed: Delta H = D 3520 dE, split h_e to the
    electrons and 1 - h_e to the ions; the beam and every other term unchanged."""
    dH = m["D"]*3520.*dE
    Fe, Fi = r["F_e2"]+r["h_e"]*dH, r["F_i"]+(1-r["h_e"])*dH
    return dict(r, F_e2=Fe, F_i=Fi, dH=dH, P_ext=r["P_beam_incident"]+max(Fe, 0.)+max(Fi, 0.))


def price(m, dfun, dE, x=2., check=lambda: None):
    """T-362 reopt at fixed x with the heating cut: min P_ext over T_e and kappa; the four product marks."""
    def obj(k, score):
        def fun(T, x_):
            r = heat_cut(PL.ledger(m, T, x_, k, dfun(x_)), m, dE)
            return score(r), r
        return fun
    curve = []
    for k in PL.KGRID:
        check()
        r = PL.best(obj(k, lambda r: r["P_ext"]), x_rng=(x, x))
        curve.append((float(k), r["P_ext"], r["T_e"]))
    pc = [(k, p) for k, p, _ in curve]
    out = dict(curve=curve, min_P_ext=min(p for _, p in pc))
    for anchor in PL.ANCHORS:
        H2, B4 = PL.h2_b4_pmax(8.)-anchor, PL.h2_b4_pmax(6.)-anchor
        a5 = []
        for k in PL.KGRID[::2]:
            check()
            r = PL.best(obj(k, lambda r: -PL.a5(r, anchor)[0]), x_rng=(x, x))
            a5.append((float(k), PL.a5(r, anchor)[0], r["T_e"]))
        out[f"anchor_{anchor:g}"] = dict(
            H2=dict(P_ext_max=H2, kappa_needed=PL.crossing(pc, lambda p: p < H2)),
            B4=dict(P_ext_max=B4, kappa_needed=PL.crossing(pc, lambda p: p <= B4)),
            A5=dict(best=max(v for _, v, _ in a5),
                    kappa_needed=PL.crossing([(k, v) for k, v, _ in a5], lambda v: v >= 1.10)))
    out["D3"] = dict(P_ext_max=750., kappa_needed=PL.crossing(pc, lambda p: p <= 750.))
    out["marks_kept"] = sorted({p for a in PL.ANCHORS for p in ("H2", "B4", "A5")
                                if out[f"anchor_{a:g}"][p]["kappa_needed"] is not None}
                               | ({"D3"} if out["D3"]["kappa_needed"] is not None else set()))
    return out


def shares(lines):
    return [dict(n=ln["n"], w=ln["w"], g=ln["g"], kr=ln["kr"], eta_e=ln.get("eta_e"), eta_DT=ln.get("eta_DT"),
                 funded=ln["funded_leak"], ok=bool((ln.get("eta_e") or 0) >= E_SHARE and (ln.get("eta_DT") or 1) < F_SHARE))
            for ln in lines]


def w2_scores(lines, te, fuel, check):
    sc = {}
    for nu in (160, 320):
        check()
        sc[nu] = F.screen(lines, te, fuel, nu, W2_MASK, stress=bool(lines), kind="w2")
        if not lines:
            sc[nu]["stress"] = sc[nu]["base"]
        print(len(lines), nu, json.dumps(sc[nu]), flush=True)
    return sc


def mode_w2():
    check, c0 = clock(CAPS["w2"])
    t0 = monotonic()
    W.t360_register(W.T364_ROWS)
    wav = json.loads((MIRROR/"t364"/"t364_waves_full.json").read_bytes())
    fr = wav["hand"]
    h = W2_HOST
    frac, te, x = fr[h]["frac_used"], fr[h]["T_e"], fr[h]["x"]
    fuel = .5-frac
    m = PL.machine()
    t350 = json.loads(H.T350_FULL.read_bytes())
    row = t350["reflector_ideal"]["R20_separated"]["rows"]["0"]
    doc = load()
    w2 = dict(identity=digest(HERE.read_bytes()+(ROOT/"scripts/t358_first_contact.py").read_bytes())[:16],
              host=dict(archive="/reflector_ideal/R20_separated/rows/0", row=row, fraction=fr[h], mask=W2_MASK),
              waves=wav["summary"][h])
    items, stops, counts = F.read_rows(wav, [(h, frac)], expect={})
    w2["counts"] = counts
    if stops:
        w2["verdict"] = "DATA STOP: "+"; ".join(stops)
        doc["w2"] = w2; save(doc); print(w2["verdict"]); return 0
    F.configure(1.25, 300., 2.30)
    ems = {}
    lines = [F.recover(it, ems) for it in items]
    for ln in lines:
        ln["cstar"], ln["cstar_refine"] = F.cstar(ln) if ln["valid"] else (None, None)
    F.configure(1.25, 300., 2.30*F.slow_time(te, fuel)/F.slow_time(30., .5))
    bath = [ln for ln in lines if ln["valid"]]
    funded = [ln for ln in bath if ln["funded_leak"]]
    w2.update(lines=[{k: v for k, v in ln.items() if k != "e"} for ln in lines], t_slow=F.T_SLOW,
              slow_time_s=F.slow_time(te, fuel), fuel=fuel, shares=shares(bath),
              funded_lines=[(ln["n"], ln["w"]) for ln in funded])
    try:
        he = H.he_point("R20_separated", x, check)
        tau = he["mean_exit_s"]
        w2["helium"] = dict(he, ash_no_exit=H.ash(m, x, tau), mark=ash_mark(tau, m["a"]),
                            ash_term=1-H.ASH/(m["a"]*tau))
        print("helium", tau, w2["helium"]["mark"], flush=True)
        marks = (W2_KILL, w2["helium"]["mark"])
        okf = lambda ln: (ln["eta_e"] or 0) >= E_SHARE and (ln["eta_DT"] or 1) < F_SHARE
        sets = (("control", []), ("funded", funded), ("all", bath), ("funded_shares_ok", [ln for ln in funded if okf(ln)]),
                ("all_shares_ok", [ln for ln in bath if okf(ln)]))
        w2["sets"] = {k: [(ln["n"], ln["w"]) for ln in L] for k, L in sets}
        for name, L in sets:
            if name != "control" and not L:
                w2[name] = None
                continue
            sc = w2_scores(L, te, fuel, check)
            w2[name] = dict(scores=sc, **{k: F.bounds(sc, k, marks) for k in ("exit150_hi", "exit150_lo", "exit")})
        ctl = w2["control"]["scores"][320]["base"]
        dE = {}
        for name in ("funded", "all", "funded_shares_ok", "all_shares_ok"):
            if w2[name] is None:
                continue
            s = w2[name]["scores"][320]
            dE[name] = dict(hi=max(s[v]["E_out_hi"] for v in ("base", "double"))-ctl["E_out_hi"],
                            lo=min(s[v]["E_out_lo"] for v in ("base", "double"))-ctl["E_out_lo"])
        w2["dE_out"] = dE
        d_ret = lambda x_: PL.d_host(t350["hosts"]["R20_separated"], x_, cap=PL.TAU_FUEL)
        d_nat = lambda x_: PL.d_host(t350["hosts"]["R20_separated"], x_)
        row_check = PL.ledger(m, row["T_e"], row["x"], row["kappa"], d_ret(row["x"]))
        w2["row_check"] = dict(P_ext=row_check["P_ext"], archive=row["P_ext"], d=row_check["d"], archive_d=row["d"])
        pr = {}
        use = dE.get("all") or dict(hi=0., lo=0.)
        for tag, dfun in (("return", d_ret), ("natural", d_nat)):
            for side, de in (("none", 0.), ("lo", use["lo"]), ("hi", use["hi"])):
                pr[f"{tag}_{side}"] = price(m, dfun, max(de, 0.), x, check)
                pr[f"{tag}_{side}"]["row"] = heat_cut(PL.ledger(m, row["T_e"], x, row["kappa"], dfun(x)), m, max(de, 0.))["P_ext"]
                print("price", tag, side, pr[f"{tag}_{side}"]["min_P_ext"], pr[f"{tag}_{side}"]["marks_kept"], flush=True)
        w2["price"] = pr
        t362 = json.loads(H.OUT.read_bytes())
        w2["t362_reopt"] = {k: (t362[k].get("R20_separated", t362[k]) if isinstance(t362.get(k), dict) else None)
                            for k in ("reopt", "refine")}
    except InterruptedError:
        w2["stopped"] = "PAUSE"
    except TimeoutError:
        w2["stopped"] = "CPU cap"
    w2["cpu_seconds"] = process_time()-c0
    w2["seconds"] = monotonic()-t0
    doc["w2"] = w2
    save(doc)
    print("cpu", w2["cpu_seconds"], w2.get("stopped"), flush=True)
    return 0


# ---------------------------------------------------------------- P1: electron pocket (cluster 05)
def p1_modules():
    import t298_geometry  # noqa: F401  (imported by t354 first)
    import t304_host as HH
    import t322_charge as C2
    import t325_charge_fit as T5
    import t354_split_plug as SP
    return HH, C2, T5, SP


def p1_levels(u, r, per):
    """electron_levels with the kappa width each level stands for (interval / per)."""
    fr = (np.arange(per)+1.)/(per+1.)
    Wi, K, dK = [], [], []
    for i in range(u.shape[0]):
        v = np.unique((u[i]/r)[u[i] > 0])
        if not len(v):
            continue
        v = np.concatenate([[0.], v])
        k = (v[:-1, None]+np.diff(v)[:, None]*fr[None, :]).ravel()
        Wi.append(np.full(len(k), i)), K.append(k), dK.append(np.repeat(np.diff(v)/per, per))
    return np.concatenate(Wi), np.concatenate(K), np.concatenate(dK)


def counted(eps, Hm, lo, hi):
    """Phase space already counted by a T-322 connected bath at each face: lo < eps < hi (eps, Hm in bath T)."""
    return (eps[:, None] > lo) & (eps[:, None] < hi)


def pocket_columns(Mf, phi_kv, pcs, grid, check=lambda: None, pop=None):
    """The two orbit sets T-354's electron_columns drops, as columns with an occupancy ceiling.
    A: closed runs from the K_inf >= 1 keV rows whose T-side turning cell lies past bin 15.
    B: rows with K_inf < 1 keV down to -max(e Phi) (every closed run; K_local >= 0 is P >= 0), normalised by the
       row's largest p_par^2 c^2 (a positive fixed normaliser; the columns are time fractions, so it cancels).
    Ceiling: the T-322 warm bath (120 keV, uncut N_T_WARM exp((Phi - 180)/120), extended as a Maxwellian in total
    energy) filled over the run's (W, kappa) cell: f = N_T_WARM e^-1.5 e^(-K_inf/T) / (2 pi m T)^1.5, phase space
    2 pi dkappa dW E / (p_par c) per face, volume 2 pi a^2 B_c dz / B; minus the share of the run's time on faces where
    T-322 already counts that (W, mu) as connected warm (C < eps - H < D) or connected cold (eps_c > running max)."""
    HH, C2, T5, SP = p1_modules()
    g = Mf.g
    r = np.asarray(g.r, float)
    ph = np.asarray(phi_kv, float)
    z = np.asarray(g.z, float)
    dz = np.diff(z)
    nf, b, p, O = g.nf, g.b_face, g.p_face, g.nf-1
    Tw, MEC2 = HH.T_WARM, SP.MEC2
    rarea = 2*math.pi*HH.A_C**2*HH.B_C/5.
    n = grid[0]
    Kp = np.geomspace(SP.K_E[0], SP.K_E[1], n)
    q = (SP.K_E[1]/SP.K_E[0])**(1/(n-1))
    dWp = Kp*(math.sqrt(q)-1/math.sqrt(q))
    edges = np.linspace(-ph.max(), SP.K_E[0], n+1)
    Kn, dWn = .5*(edges[1:]+edges[:-1]), np.diff(edges)
    Ks, dW, setB = np.concatenate([Kp, Kn]), np.concatenate([dWp, dWn]), np.r_[np.zeros(n, bool), np.ones(n, bool)]
    E = (MEC2+Ks)[:, None]+ph[None, :]
    u = np.where(E > MEC2, E**2-MEC2**2, -1.)
    wi, kap, dk = p1_levels(u, r, grid[1])
    out = dict(A=[], K_inf=[], kap=[], s=[], e=[], setB=[], full=[], counted=[], ctf=[])
    rates = pop is not None                                 # T-366: collision rates and the run graph
    if rates:
        B = 5*r
        rc, Bc = .5*(r[:-1]+r[1:]), .5*(B[:-1]+B[1:])
        nbath = (pop["ne"]+pop["nw"]+pop["nh"])*SP.N0
        nloc = .5*(nbath[:-1]+nbath[1:])
        out.update(drag=[], sync=[], nud=[], K=[], Dk=[], Rmax=[], Rmin=[], g=[], dk=[], nu_s=[])
        allr, ncol = dict(g=[], s=[], e=[], j=[]), 0
    for c0 in range(0, len(wi), SP.CHUNK):
        check()
        iw, kp, dkk = wi[c0:c0+SP.CHUNK], kap[c0:c0+SP.CHUNK], dk[c0:c0+SP.CHUNK]
        Pu = u[iw]-kp[:, None]*r[None, :]
        P = Pu/np.maximum(Pu.max(1), 1e-30)[:, None]
        ro, s, e = SP.closed_runs(P)
        cell = g.bin_of[s-1]
        keep = setB[iw[ro]] | (cell > 15)
        o, ss, ee = ro[keep], s[keep], e[keep]
        if rates:
            jj = -np.ones(len(ro), int)
            jj[keep] = ncol+np.arange(int(keep.sum()))
            ncol += int(keep.sum())
            for k_, v in (("g", c0+ro), ("s", s), ("e", e), ("j", jj)):
                allr[k_].append(v)
        if not len(o):
            continue
        Er = E[iw[o]]
        Ec = .5*(Er[:, :-1]+Er[:, 1:])
        A, ctf = SP.run_columns(Mf, P[o], ss, ee, pcs, wcell=Ec)
        cid = np.arange(nf-1)
        inside = (cid[None, :] >= (ss-1)[:, None]) & (cid[None, :] <= ee[:, None])
        tun = np.where(inside, 2*dz[None, :]*T5.gfun(Pu[o, :-1], Pu[o, 1:])*Ec, 0.).sum(1)
        K0 = Ks[iw[o]]
        full = (HH.N_T_WARM*math.exp(-1.5)*np.exp(-K0/Tw)*2*math.pi*dkk[o]*dW[iw[o]]
                / (2*math.pi*MEC2*Tw)**1.5*rarea*tun)
        # T-322 connected baths at the same (W, mu): warm on b..O, cold from the T end
        kw = kp[o]/(2*MEC2*Tw)
        Hw = r[None, :]*kw[:, None]-ph[None, :]/Tw
        C = np.full(Hw.shape, np.inf)
        C[:, b:p+1] = np.maximum.accumulate(Hw[:, b:p+1][:, ::-1], axis=1)[:, ::-1]
        C[:, p:] = np.maximum.accumulate(Hw[:, p:], axis=1)
        D = np.minimum(Hw[:, b], Hw[:, O])[:, None]*np.ones((1, nf))
        epsw = K0/Tw
        cw = (epsw[:, None] > C) & (epsw[:, None] < D)
        cw[:, :b] = False
        Hc = r[None, :]*(kp[o]/(2*MEC2*C2.TE))[:, None]-ph[None, :]/C2.TE
        cc = (K0/C2.TE)[:, None] > np.maximum.accumulate(Hc, axis=1)
        fl = (cw | cc).astype(float)
        cnt = np.sum(ctf*.5*(fl[:, :-1]+fl[:, 1:]), 1)
        if rates:
            drg, syn, nud, Kc = SP.electron_rates(Ec, kp[o], rc, Bc, nloc[None, :])
            Pc = np.maximum(.5*(Pu[o, :-1]+Pu[o, 1:]), 0.)
            fid = np.arange(nf)
            inrun = (fid[None, :] >= ss[:, None]) & (fid[None, :] <= ee[:, None])
            bmin = np.min(np.where(inrun, B[None, :], np.inf), axis=1)
            bt = np.stack([B[ss-1], B[ee+1]], axis=1)
            Kb, db = np.sum(ctf*Kc, 1), np.sum(ctf*drg, 1)
            for k_, v in (("drag", db), ("sync", np.sum(ctf*syn, 1)), ("nud", np.sum(ctf*nud, 1)), ("K", Kb),
                          ("Dk", np.sum(ctf*2*nud*kp[o][:, None]*Pc/rc[None, :], 1)), ("Rmax", bt.max(1)/bmin),
                          ("Rmin", bt.min(1)/bmin), ("g", c0+o), ("dk", dkk[o]), ("nu_s", db/(Kb*SP.KEV))):
                out[k_].append(v)
        for k_, v in (("A", A), ("K_inf", K0), ("kap", kp[o]), ("s", ss), ("e", ee), ("setB", setB[iw[o]]),
                      ("full", full), ("counted", cnt)):
            out[k_].append(v)
    res = {k: (np.hstack(v) if k == "A" else np.concatenate(v)) for k, v in out.items() if k != "ctf"}
    res["ub"] = res["full"]*(1-np.clip(res["counted"], 0., 1.))
    if rates:
        res["allruns"] = {k: np.concatenate(v) for k, v in allr.items()}
        res["wi"], res["kap_levels"] = wi, kap
    return res


def solve_b(A, Q, tol, ub):
    """T-325 minimax with column ceilings: min t s.t. |A x - Q| <= t tol, 0 <= x <= ub (ub None: no ceiling)."""
    from scipy.optimize import linprog
    nr, no = A.shape
    A_ub = np.vstack([np.hstack([A, -tol[:, None]]), np.hstack([-A, -tol[:, None]])])
    cost = np.zeros(no+1)
    cost[-1] = 1.
    bounds = [(0, None if u_ is None or not np.isfinite(u_) else float(u_)) for u_ in ub]+[(0, None)]
    res = linprog(cost, A_ub=A_ub, b_ub=np.concatenate([Q, -Q]), bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"linprog: {res.message}")
    return dict(t=float(res.x[-1]), x=res.x[:no], resid=A@res.x[:no]-Q)


def p1_case(M, Fd, phi, pk, nb, ftr, check, ub_p=None, pcost=None, nu=None):
    """T-354's ridge row (geo, ring, no upstream) at nb bins and trapped-fuel scale ftr, with the pocket block
    (negative charge, zero cost, ceilings ub) added: minimax t, gate t at 10% stations, finite gate, least power."""
    from scipy.optimize import linprog
    HH, C2, T5, SP = p1_modules()
    pos = SP.rows_of(nb)
    rows = [SP.ROWS_ALL[i] for i in pos]
    Q, V, delta = T5.charge(Fd["Mf"], phi, Fd["pop"], rows, ftr_scale=float(ftr))
    tol = V*delta
    blocks = [("ion_b", Fd["I1"]["A"][pos], 1.), ("ion_rest", Fd["I2"]["A"][pos], 1.),
              ("e_ring", Fd["E"]["ring"]["A"][pos], -1.)]
    Ab = np.hstack([sg*a for _, a, sg in blocks])
    no = Ab.shape[1]
    Ap = -pk["A"][pos]
    Acomb = np.hstack([Ab, Ap])
    ub = [None]*no+list(pk["ub"] if ub_p is None else ub_p)
    ib, ip = len(rows)-2, len(rows)-1
    i20 = pos.index(20) if 20 in pos else None
    out = dict(nbins=nb, ftr=ftr, n_pocket=int(Ap.shape[1]))
    check()
    tol2 = tol.copy()
    for i in (ib, ip):
        tol2[i] = min(tol[i], .1*abs(Q[i]))
    if pcost is None:                                       # a priced pocket leaves t as the unpriced fit
        sol = solve_b(Acomb, Q, tol, ub)
        out["t"] = sol["t"]
        out["t_gate"] = solve_b(Acomb, Q, tol2, ub)["t"]
        fin = SP.finite_mask(Fd, blocks)
        finc = np.concatenate([fin, np.ones(Ap.shape[1], bool)])
        out["t_gate_finite"] = solve_b(Acomb[:, finc], Q, tol2, [u_ for u_, f in zip(ub, finc) if f])["t"]
    names = [M.names[q] for q in rows]
    if nb == 32:
        out["need_bin20_n0"] = float(Q[20]/V[20])
        out["pocket_full_bin20_n0"] = float(pk["A"][20]@pk["ub"]/V[20])
        out["pocket_full_bin20_setB_n0"] = float(pk["A"][20]@np.where(pk["setB"], pk["ub"], 0.)/V[20])
        out["pocket_full_bin20_nosub_n0"] = float(pk["A"][20]@pk["full"]/V[20])
    pw = {}
    for opt in (True, False):
        check()
        cost = []
        for nm, a, _ in blocks:
            d = SP.block_data(Fd, nm)
            cost.append(SP.N0*d["K"]*SP.KEV/SP.TAU_R/1e6 if nm.startswith("ion") else SP.electron_cost(d, opt))
        cost = np.concatenate(cost+[np.zeros(Ap.shape[1]) if pcost is None else pcost[opt]])
        f = np.isfinite(cost)
        bd = [(0, None if u_ is None else float(u_)) for u_, ff in zip(ub, f) if ff]
        A_ = Acomb[:, f]
        r = linprog(cost[f], A_ub=np.vstack([A_, -A_]), b_ub=np.concatenate([Q+tol2, tol2-Q]), bounds=bd,
                    method="highs")
        key = "optimistic" if opt else "conservative"
        if r.status != 0:
            pw[key] = dict(status=r.message)
            continue
        xp = r.x[-Ap.shape[1]:]
        cont = (-Ap)@xp/V
        pw[key] = dict(total_MW=float(r.fun), pocket_inventory_n0m3=float(xp.sum()),
                       pocket_fill=float(xp.sum()/max(pk["ub"].sum(), 1e-300)),
                       pocket_peak_n0=float(cont[:-2].max()), pocket_peak_at=names[int(np.argmax(cont[:-2]))],
                       pocket_bin20_n0=float(cont[20]) if nb == 32 else None,
                       pocket_MW=float(cost[-Ap.shape[1]:]@xp),
                       current_A=float(F.E*SP.N0*(nu@xp)) if nu is not None else None)
    out["power"] = pw
    return out


def desk_ball(phi_kv, Tw=120., ntw=.38282):
    """Kill-round hand bound: the whole negative-energy ball of the warm Maxwellian at local Phi."""
    from scipy.special import gammainc
    return ntw*math.exp((phi_kv-180.)/Tw)*gammainc(1.5, phi_kv/Tw)


def mode_p1():
    check, c0 = clock(CAPS["p1"])
    t0 = monotonic()
    HH, C2, T5, SP = p1_modules()
    doc = load()
    p1 = dict(identity=digest(HERE.read_bytes())[:16], archive={})
    arch = json.loads(SP.OUT.read_bytes())["cases"]
    M = C2.mesh(1)
    drawn = T5.drawn_phi(M)
    pcs = T5.pieces(M, SP.ROWS_ALL)
    try:
        for tag, x2 in (("ridge_x2", True), ("ridge", False)):
            check()
            Fd = SP.build_field(M, "ridge", drawn, pcs, check, x2=x2)
            grid = SP.X2["egrid"] if x2 else SP.EGRID
            pk = pocket_columns(Fd["Mf"], drawn, pcs, grid, check)
            g = Fd["Mf"].g
            fb = np.asarray(g.bin_of)
            ph = np.asarray(drawn, float)
            phc = .5*(ph[:-1]+ph[1:])
            phi20 = float(phc[fb == 20].mean())
            info = dict(n_A=int((~pk["setB"]).sum()), n_B=int(pk["setB"].sum()), full_n0m3=float(pk["full"].sum()),
                        ub_n0m3=float(pk["ub"].sum()), counted_mean=float(np.mean(pk["counted"])),
                        counted_max=float(np.max(pk["counted"])), phi_bin20_kV=phi20,
                        desk_ball_bin20_n0=desk_ball(phi20), desk_ball_33kV_n0=desk_ball(33.))
            print(tag, json.dumps(info), flush=True)
            cases = {}
            for nb in (32, 64):
                ak = f"x2_ridge_U0_R1_f0_n{nb}" if x2 else f"ridge_U0_R1_f0_n{nb}"
                check()
                off = SP.case(M, Fd, drawn, geo=True, up=False, ring=True, ftr=0, nb=nb, price=True)
                a = arch[ak]
                cases[f"off_f0_n{nb}"] = dict(
                    t=off["t"], t_archive=a["t"], t_gate_finite=off.get("t_gate_finite"),
                    power={k: (v.get("total_MW") if isinstance(v, dict) else None) for k, v in (off.get("power") or {}).items()},
                    power_archive={k: (v.get("total_MW") if isinstance(v, dict) else None) for k, v in (a.get("power") or {}).items()})
                print(tag, nb, "off", json.dumps(cases[f"off_f0_n{nb}"]), flush=True)
                for ftr in (1, 0):
                    cases[f"pocket_f{ftr}_n{nb}"] = d = p1_case(M, Fd, drawn, pk, nb, ftr, check)
                    print(tag, nb, ftr, json.dumps(W.clean(d)), flush=True)
            p1[tag] = dict(pocket=info, cases=cases)
            del Fd, pk
    except InterruptedError:
        p1["stopped"] = "PAUSE"
    except TimeoutError:
        p1["stopped"] = "CPU cap"
    p1["cpu_seconds"] = process_time()-c0
    p1["seconds"] = monotonic()-t0
    doc = load()
    doc["p1"] = p1
    save(doc)
    print("cpu", p1["cpu_seconds"], p1.get("stopped"), flush=True)
    return 0


# ---------------------------------------------------------------- B4: Alfven gate access (cluster 11)
B4_HOST, B4_FRAC = "PT_S", .03549                         # T-362 L3 inventory on row S
B4_BAND = (.165, .22)                                     # omega / Omega_D
B4_KR = (.1, .3)                                          # k_perp rho_D: near-parallel and a sensitivity point
M_T = 3.015501*1.66053906660e-27


def cold_L(sp, B, w):
    """Cold parallel L-mode index squared (Stix L), every species including the alphas as a cold fluid."""
    L = 1.
    for s in sp.values():
        if s.density <= 0:
            continue
        wp2 = s.density*s.charge**2/(F.EPS0*s.mass)
        L -= wp2/(w*(w-s.charge*B/s.mass))
    return L


def detH(em, w, kp, kz):
    return float(np.linalg.det(W.MH(em, w, kp, kz)[0]).real)


def b4_point(em, sc, sp, B, wr, kr, check):
    """L-branch k_par at real omega = wr Omega_D and k_perp rho_D = kr: det of the Hermitian part bracketed within
    0.5-2 x the cold L-mode k_par, the root nearest the cold value; resonances and shares from wave_at."""
    from scipy.optimize import brentq
    w = wr*sc["OmD"]
    kc = w/F.C*math.sqrt(cold_L(sp, B, w))
    kp = kr/sc["rhoD"]
    ks = np.geomspace(.5*kc, 2.*kc, 25)
    check()
    d = [detH(em, w, kp, k) for k in ks]
    roots = []
    for i in range(len(ks)-1):
        if np.sign(d[i]) != np.sign(d[i+1]):
            check()
            roots.append(brentq(lambda k: detH(em, w, kp, k), ks[i], ks[i+1], xtol=1e-10*kc, rtol=1e-10))
    if not roots:
        return dict(wr=wr, kr=kr, k_cold=kc, k_par=None)
    kz = min(roots, key=lambda k: abs(math.log(k/kc)))
    wa = W.wave_at(em, w, kp, kz)
    H_, _ = W.MH(em, w, kp, kz)
    ev, vec = np.linalg.eigh(H_)
    e = vec[:, int(np.argmin(np.abs(ev)))]
    eL, eR = abs(e[0]+1j*e[1])/math.sqrt(2), abs(e[0]-1j*e[1])/math.sqrt(2)
    OmA, OmT = sc["OmA"], sc["OmT"]
    va = (OmA-w)/kz
    vt = (OmT-w)/kz
    gs = wa["g_s"]
    absn = sum(abs(v) for v in gs.values())
    return dict(wr=wr, kr=kr, k_cold=kc, k_par=kz, k_over_cold=kz/kc, roots=roots, pol_L=eL, pol_R=eR,
                v_alpha_Mm_s=va/1e6, E_alpha_MeV=.5*W.M_ALPHA*va**2/F.E/1e6,
                v_alpha_cold_Mm_s=(OmA-w)/kc/1e6, E_alpha_cold_MeV=.5*W.M_ALPHA*((OmA-w)/kc)**2/F.E/1e6,
                E_par_T_over_Ti=.5*M_T*vt**2/F.E/1e3/W.TI_KEV, E_par_T_cold_over_Ti=.5*M_T*((OmT-w)/kc)**2/F.E/1e3/W.TI_KEV,
                g_s_over_w={k: v/w for k, v in gs.items()}, shares={k: v/absn for k, v in gs.items()},
                herm_resid=wa["resid"], energy_sign=wa["energy_sign"], vg_par=wa["vg_par"], vg_perp=wa["vg_perp"])


def mode_b4():
    check, c0 = clock(CAPS["b4"])
    t0 = monotonic()
    W.t360_register()
    h = W.HOSTS[B4_HOST]
    em = W.build(B4_HOST, B4_FRAC, "slowing")
    sc = W.scales(B4_HOST)
    sp = W.species(B4_HOST, B4_FRAC)
    sp["alpha"] = W.species(B4_HOST, B4_FRAC, alpha_T_eV=1.)["alpha"]
    b4 = dict(identity=digest(HERE.read_bytes())[:16], host=dict(h, name=B4_HOST, frac=B4_FRAC),
              scales=sc, band=B4_BAND, points=[])
    try:
        for kr in B4_KR:
            for wr in (B4_BAND[0], .19, B4_BAND[1]):
                pt = b4_point(em, sc, sp, h["B"], wr, kr, check)
                b4["points"].append(pt)
                print(json.dumps(W.clean(pt)), flush=True)
        top = [p for p in b4["points"] if p["wr"] == B4_BAND[1] and p.get("k_par")]
        b4["floor"] = {f"{p['kr']:g}": dict(E_floor_MeV=p["E_alpha_MeV"], E_floor_cold_MeV=p["E_alpha_cold_MeV"],
                                           above_at_2p2=1-math.sqrt(min(p["E_alpha_MeV"], 2.2)/2.2),
                                           moves="down" if p["E_alpha_MeV"] < p["E_alpha_cold_MeV"] else "up")
                       for p in top}
    except InterruptedError:
        b4["stopped"] = "PAUSE"
    except TimeoutError:
        b4["stopped"] = "CPU cap"
    b4["cpu_seconds"] = process_time()-c0
    b4["seconds"] = monotonic()-t0
    doc = load()
    doc["b4"] = b4
    save(doc)
    print("floor", json.dumps(W.clean(b4.get("floor"))), "cpu", b4["cpu_seconds"], b4.get("stopped"), flush=True)
    return 0


# ---------------------------------------------------------------- T-366: pocket fill (kill round P2)
def p2_steady(pk, fb_closed):
    """Steady pocket occupancy f (fraction of the ceiling) from a bounce-averaged pitch-angle balance on the P1
    columns.  Neighbouring kappa levels of one energy row whose runs overlap exchange electrons with conductance
    J D / dkappa^2 (J = ceiling inventory per unit kappa, D = <2 nu_d kappa p_par^2 c^2 / r> bounce-averaged from
    electron_rates); a column whose lower-kappa neighbour run is open (connected) sees f = 1 (the warm value the
    ceiling is built on), one bordering a closed non-pocket run (T-354 ring or upstream) sees fb_closed; slowing
    (drag / K) removes electrons from the class.  Set B rows have no open neighbour: they are fed only through a
    pocket neighbour, which slowing out of set A is not credited as (no energy transfer)."""
    import scipy.sparse as sps
    from scipy.sparse.linalg import spsolve
    ar, wi, kl = pk["allruns"], pk["wi"], pk["kap_levels"]
    n = len(pk["ub"])
    by_g = {}
    for gg, s_, e_, j_ in zip(ar["g"], ar["s"], ar["e"], ar["j"]):
        by_g.setdefault(int(gg), []).append((int(s_), int(e_), int(j_)))
    J = pk["full"]/pk["dk"]
    Dk = pk["Dk"]
    nu = pk["nu_s"]
    rows, cols, vals = [], [], []
    diag = nu*pk["full"]
    rhs = np.zeros(n)
    kind = np.zeros(n, int)                                 # 0 reflecting, 1 open, 2 closed non-pocket, 3 pocket only
    for j in range(n):
        g = int(pk["g"][j])
        if g == 0 or wi[g-1] != wi[g]:
            continue
        dkap = kl[g]-kl[g-1]
        s_j, e_j = int(pk["s"][j]), int(pk["e"][j])
        nb_ = [x for x in by_g.get(g-1, []) if x[0] <= e_j and s_j <= x[1]]
        if not nb_:
            c = J[j]*Dk[j]/dkap**2
            diag[j] += c; rhs[j] += c; kind[j] = 1
            continue
        closed = [x for x in nb_ if x[2] < 0]
        if closed:
            c = J[j]*Dk[j]/dkap**2
            diag[j] += c; rhs[j] += c*fb_closed; kind[j] = 2
        for _, _, k in nb_:
            if k < 0:
                continue
            c = .25*(J[j]+J[k])*(Dk[j]+Dk[k])/dkap**2
            diag[j] += c; diag[k] += c
            rows += [j, k]; cols += [k, j]; vals += [-c, -c]
            kind[j] = kind[j] or 3
    A = sps.csr_matrix((np.r_[vals, diag], (np.r_[rows, np.arange(n)], np.r_[cols, np.arange(n)])), shape=(n, n))
    f = spsolve(A.tocsc(), rhs)
    return np.clip(f, 0., 1.), kind


def p2_costs(pk):
    """Sustaining cost per n0 m^3 of pocket inventory (MW): source electrons at entry energy (K nu_s) plus drag,
    synchrotron and pitch escape as T-354 prices the ring (electron_cost, both brackets).  The conservative
    bracket keeps the brief's literal sum (entry and drag both); the optimistic one counts the entry energy once
    (it is what drag dissipates) with C9's synchrotron credit and the stronger turn."""
    HH, C2, T5, SP = p1_modules()
    entry = SP.N0*pk["K"]*SP.KEV*pk["nu_s"]/1e6
    return {False: entry+SP.electron_cost(pk, False), True: SP.electron_cost(pk, True)}


def mode_p2():
    check, c0 = clock(6*60.)
    t0 = monotonic()
    HH, C2, T5, SP = p1_modules()
    p1 = load().get("p1", {})
    p2 = dict(identity=digest(HERE.read_bytes())[:16])
    M = C2.mesh(1)
    drawn = T5.drawn_phi(M)
    pcs = T5.pieces(M, SP.ROWS_ALL)
    try:
        for tag, x2 in (("ridge_x2", True), ("ridge", False)):
            check()
            Fd = SP.build_field(M, "ridge", drawn, pcs, check, x2=x2)
            grid = SP.X2["egrid"] if x2 else SP.EGRID
            pk = pocket_columns(Fd["Mf"], drawn, pcs, grid, check, pop=Fd["pop"])
            cost = p2_costs(pk)
            res = dict(cases={})
            for fbc in (1., 0.):
                f, kind = p2_steady(pk, fbc)
                ub2 = f*pk["ub"]
                key = f"fb{fbc:g}"
                A20 = pk["A"][20]
                res[key] = dict(fill_total=float(ub2.sum()/pk["ub"].sum()),
                                fill_setA=float(ub2[~pk["setB"]].sum()/pk["ub"][~pk["setB"]].sum()),
                                fill_bin20=float(A20@ub2/(A20@pk["ub"])),
                                kinds={k: int((kind == i).sum()) for i, k in enumerate(("reflecting", "open", "closed", "pocket"))},
                                steady_current_A=float(F.E*SP.N0*(pk["nu_s"]@ub2)),
                                steady_power_MW={("optimistic" if o else "conservative"): float(cost[o]@ub2) for o in (True, False)})
                print(tag, key, json.dumps(W.clean(res[key])), flush=True)
                for nb in (32, 64):
                    for ftr in ((0, 1) if fbc == 1. else (0,)):
                        if tag == "ridge" and nb == 64:
                            continue                        # finite gate 1.105 with or without any pocket (T-364)
                        check()
                        d = {}
                        if fbc == 1. and ftr == 0:
                            d["free"] = p1_case(M, Fd, drawn, pk, nb, 0, check)["power"]
                        d["steady_free"] = p1_case(M, Fd, drawn, pk, nb, ftr, check, ub_p=ub2)
                        if ftr == 0:
                            d["steady_paid"] = p1_case(M, Fd, drawn, pk, nb, 0, check, ub_p=ub2, pcost=cost,
                                                       nu=pk["nu_s"])
                        res["cases"][f"{key}_f{ftr}_n{nb}"] = d
                        print(tag, key, nb, ftr, json.dumps(W.clean({k: (v.get("power") if k != "free" else v)
                                                                     for k, v in d.items()}))[:1500],
                              "t", d["steady_free"]["t"], d["steady_free"].get("t_gate"), flush=True)
            p2[tag] = res
            del Fd, pk
    except InterruptedError:
        p2["stopped"] = "PAUSE"
    except TimeoutError:
        p2["stopped"] = "CPU cap"
    p2["cpu_seconds"] = process_time()-c0
    p2["seconds"] = monotonic()-t0
    doc = load()
    doc.pop("p2", None)
    T366 = ROOT/"findings/t366_pocket_fill.json"
    T366.write_bytes(encode(W.clean(dict(test="T-366", p1_reference={k: p1.get(k, {}).get("cases") for k in ("ridge_x2", "ridge")}, **p2))))
    (MIRROR/"t366").mkdir(parents=True, exist_ok=True)
    shutil.copy2(T366, MIRROR/"t366"/T366.name)
    print("cpu", p2["cpu_seconds"], p2.get("stopped"), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("w2", "p1", "b4", "p2"))
    a = ap.parse_args()
    return dict(w2=mode_w2, p1=mode_p1, b4=mode_b4, p2=mode_p2)[a.mode]()


if __name__ == "__main__":
    sys.exit(main())
