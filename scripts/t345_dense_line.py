"""T-345. Dense pulsed corrugated line, notes/t343_obscure_variants_triage.md section A, blocks A0-A5 in order.

CPU only (the sealed pitch imports load warp, so CUDA is hidden first). Rows checkpoint to logs/t345/rows.jsonl
and PAUSE is honoured at every row (exit 3). Chair additions (i) and (ii) are reported apart from A5.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""   # zero GPU
import json
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
import zero_d_advanced_fuels as fuel  # noqa: E402
from t240_pulse import burn, EF  # noqa: E402
import t246_field as t246  # noqa: E402
import bubble_kinetic_ceiling as t135  # noqa: E402
# Only the pitch calculations need the Warp-backed T-271 and T-293 modules.
from t271_mirror import MASS as PITCH_MASS  # noqa: E402

ROOT = SCRIPTS.parent
OUT = ROOT/"findings/t345_dense_line.json"
CACHE = ROOT/"logs/t345"
E, MU0, EPS0 = t246.E, t246.MU0, t246.EPS0
AMU, ME = 1.66053906660e-27, 9.1093837015e-31
TKEV = 10.
TJ = TKEV*fuel.KEV
MI = 2.5145*AMU
MD = PITCH_MASS["D"]*AMU
MALPHA, EALPHA = fuel.SPECIES["alpha"][1]*AMU, 3.5*fuel.MEV
SV = fuel.bosch_hale_sv("DT", TKEV)*1e-6
ETA, CV, D_CU, RHO_W = 2e-8, 3.45e6, .05, 19300.
NS, AS, BETA_WALL = (1e23, 2e23, 5e23), (.05, .10, .15, .30), (5., 10., 50.)
BETA_MAG, NHALF, QS = (.25, .5, 1.), (12, 16, 24, 32, 48, 64), (10., 15., 20.)
RECOVERY = (0., .9, .99)
SOURCE = 4.6e16


# ------------------------------------------------------------------ A0 primitives

def q_time(n, q):
    """Inverse T-240 burn: dwell for Q_fill = q at density n."""
    f = q*6*TJ/EF
    x = f/(1-f)
    return 2*x/(n*SV)


def pair_rate(n, t):
    """Independent integrated pair rate and energy: (fraction burned, Q_fill)."""
    rhs = lambda _, y: [-y[0]*y[0]*SV, y[0]*y[0]*SV*EF]  # noqa: E731
    s = solve_ivp(rhs, (0, t), [n/2, 0.], method="DOP853", rtol=1e-13, atol=[1e-6*n, 1e-30])
    return 1-s.y[0, -1]/(n/2), s.y[1, -1]/(3*n*TJ)


def log_i(n, tk=TKEV):
    """T-135 NRL mixed ion log, D on equal D-T."""
    _, logs = t135.collision_time("D", {"D": (1, fuel.SPECIES["D"][1], n/2), "T": (1, fuel.SPECIES["T"][1], n/2)}, tk)
    return logs["T"]


def log_e(n, tk=TKEV):
    return fuel.coulomb_log_e(n, tk)


def tau_i(n, lnl, t=TJ):
    """T-246 ion time at general n, T and log."""
    return 12*math.pi**1.5*EPS0**2*math.sqrt(MI)*t**1.5/(n*E**4*lnl)


def tau_e(n, lnl, tk=TKEV):
    return 3.44e5*(tk*1e3)**1.5/(n*1e-6*lnl)


def chi(n, b, li, le, tk=TKEV):
    """Braginskii cross-field heat diffusivity, both species; b may be an array."""
    b = np.asarray(b, float)
    tj = tk*fuel.KEV
    ri2, re2 = MI*tj/(E*b)**2, ME*tj/(E*b)**2
    return 2*ri2/tau_i(n, li, tj)+4.66*re2/tau_e(n, le, tk)


def omega_tau(n, b, li, le):
    return E*b/MI*tau_i(n, li), E*b/ME*tau_e(n, le)


def b_of_beta(n, beta):
    return math.sqrt(2*MU0*2*n*TJ/beta)


def brems(n, tk=TKEV):
    return fuel.brems_W_m3(n, 1., tk, model="nonrel")


def circle(k):
    """Fraction of alpha birth circles that reach a coincident wall."""
    if k >= 1:
        lim = math.sqrt(1-1/k**2)
        return 1-quad(lambda x: (1-k*math.sqrt(1-x*x))**2, lim, 1, epsabs=1e-13)[0]
    return 1-quad(lambda x: (1-k*math.sqrt(1-x*x))**2, 0, 1, epsabs=1e-13)[0]


def k_alpha(b, r):
    return math.sqrt(2*MALPHA*EALPHA)/(2*E*b*r)


def melt(t):
    return 48e6*math.sqrt(t)


def b_perp(name):
    from t271_paths import coefficients, RES
    return float(coefficients(name)[RES, 2])


def pitch(name, n, t=TJ, lnl=20.):
    """v* tau* / b_perp(1): T-271 pitch length. Never the heat clock."""
    m = PITCH_MASS[name]*AMU
    v = math.sqrt(2*t/m)
    tau = 4*math.pi*EPS0**2*m*m*v**3/(n*E**4*lnl)
    return v*tau/b_perp(name)


def vstar_d():
    return math.sqrt(2*TJ/MD)


# ------------------------------------------------------------------ A0

def a0():
    hand, out = [], {}
    for n, tag in ((1e23, "1e23"), (5e23, "5e23")):
        a, p = .15, 2*n*TJ
        t10 = q_time(n, 10)
        b10, bmin = b_of_beta(n, 10), b_of_beta(n, 1)
        bvmax = math.sqrt((2*bmin)**2+2*MU0*p)
        q_a = n*TJ*float(chi(n, b10, 17, 17))/a
        lam = {s: pitch(s, n) for s in "DT"}
        nreq = math.sqrt(t10*vstar_d()/lam["D"])
        vol23 = 2*23*lam["D"]*math.pi*a*a/math.sqrt(2)
        dt1 = bvmax**2/(MU0*CV)
        rows = [("t10_s", t10, (6.2e-3, 1.24e-3)), ("line_energy_J_m", 3*n*TJ*math.pi*a*a, (34e6, 170e6)),
                ("p_Pa", p, (.32e9, 1.60e9)), ("B_beta10_T", b10, (8.97, 20.1)), ("Ba_beta10_Tm", b10*a, (1.35, 3.01)),
                ("Bmin_beta1_T", bmin, (28.4, 63.5)), ("2Bmin_T", 2*bmin, (56.8, 127)), ("Bv_max_T", bvmax, (63.5, 142)),
                ("qt_LTa_J_m2", q_a*t10, (2.3e6, 2.3e6)), ("qt_LTa10_J_m2", 10*q_a*t10, (23e6, 23e6)),
                ("brems_side_J_m2", a/2*brems(n)*t10, (7.9e6, 39e6)), ("W_melt_J_m2", melt(t10), (3.78e6, 1.69e6)),
                ("alpha_circle_fraction", circle(k_alpha(b10, a)), (.287, .135)),
                ("alpha_prompt_J_m2", circle(k_alpha(b10, a))*.2*10*3*n*TJ*a/2, (20.6e6, 48.7e6)),
                ("areal_mass_kg_m2", p*t10**2/(.2*a), (4.1e5, 8.2e4)),
                ("W_liner_1cm_0.1a_s", math.sqrt(.2*a*RHO_W*.01/p), (.134e-3, .060e-3)),
                ("yield_per_m_Q10_J", 10*3*n*TJ*math.pi*a*a, (340e6, 1700e6)),
                ("rate_3GW_1m_Hz", 3e9/(10*3*n*TJ*math.pi*a*a), (8.8, 1.76)),
                ("length_per_100kJ_m", 1e5/(3*n*TJ*math.pi*a*a), (2.9e-3, .59e-3)),
                ("lambda_D_lnL20_m", lam["D"], (11.8, 2.37)), ("lambda_T_lnL20_m", lam["T"], (12.9, 2.58)),
                ("N_half_Q10_D", nreq, (23, 23)), ("L_N23_D_m", 2*23*lam["D"], (540, 109)),
                ("dT_one_skin_K", dt1, (930, 4640)), ("skins_for_500K", math.sqrt(dt1/500), (1.36, 3.05)),
                ("peak_magnetic_pressure_Pa", bvmax**2/(2*MU0), (1.60e9, 8.01e9))]
        if n == 1e23:
            wb23 = magnet_period(n, a, 1., 64)["wb"]*2*23*lam["D"]
            rows += [("W_N23_J", 3*n*TJ*vol23, (13e9,)), ("WB_N23_J", wb23, (85e9,))]
        for name, val, h in rows:
            want = h[0] if n == 1e23 else h[-1]
            hand.append(dict(n=tag, item=name, computed=val, hand=want, rel=val/want-1, ok=abs(val/want-1) <= .05))
        out[tag] = dict(t10=t10, log_i=log_i(n), log_e=log_e(n))
    sv = dict(sv=SV, f10=10*6*TJ/EF, nt10=1e23*q_time(1e23, 10))
    for name, val, want in (("sv_m3_s", sv["sv"], 1.14e-22), ("f_Q10", sv["f10"], .03409), ("nt_Q10", sv["nt10"], 6.21e20)):
        hand.append(dict(n="any", item=name, computed=val, hand=want, rel=val/want-1, ok=abs(val/want-1) <= .05))
    wb_w = magnet_period(1e23, .15, 1., 64)["WB_over_W"]
    hand.append(dict(n="any", item="WB_over_W_beta1", computed=wb_w, hand=6.50, rel=wb_w/6.5-1, ok=abs(wb_w/6.5-1) <= .05))
    hand.append(dict(n="any", item="Q_fill_lossless_eta0.9", computed=10*(1+.1*wb_w), hand=16.5,
                     rel=10*(1+.1*wb_w)/16.5-1, ok=abs(10*(1+.1*wb_w)/16.5-1) <= .05))
    burns = []
    for n, q in product(NS, QS):
        t = q_time(n, q)
        ref = burn(n, TKEV, 2*TKEV, t)
        f, qq = pair_rate(n, t)
        burns.append(dict(n=n, Q=q, t=t, t240_Q=ref["Q_fill"], pair_Q=qq,
                          err=max(abs(qq/ref["Q_fill"]-1), abs(f/ref["fraction_burned"]-1))))
    import t293_orbits as t293
    t293_lam, ours = {}, {}
    for s in "DT":
        sp = t293.species(s)
        t293_lam[s] = sp["v"]/sp["nu_pk"]*(t293.N_PK/5e19)
        ours[s] = pitch(s, 5e19, 30*fuel.KEV, 20.)
    tau246 = t246.transport(.1, 5., 1e6)["ion_tau_s"]
    return dict(hand=hand, hand_failures=[h for h in hand if not h["ok"]], burn=burns,
                burn_max_err=max(b["err"] for b in burns), logs=out,
                t293=dict(t293_m=t293_lam, ours_m=ours, rel={s: ours[s]/t293_lam[s]-1 for s in "DT"},
                          entry10_km=(213, 232)),
                t246_tau=dict(t246=tau246, ours_at_t246_mass=tau_i(t246.N, 20., t246.KT)*math.sqrt(t246.MI/MI)),
                b_perp=dict(D=b_perp("D"), T=b_perp("T")))


# ------------------------------------------------------------------ A1

def a1():
    rows = []
    for n, a, beta in product(NS, AS, BETA_WALL):
        li, le = log_i(n), log_e(n)
        t, p, b = q_time(n, 10), 2*n*TJ, b_of_beta(n, beta)
        c = float(chi(n, b, li, le))
        oi, oe = omega_tau(n, b, li, le)
        rho_i = math.sqrt(MI*TJ)/(E*b)
        frac = circle(k_alpha(b, a))
        f_br, f_al, m = a/2*brems(n)*t, frac*.2*10*3*n*TJ*a/2, melt(t)
        row = dict(n=n, a=a, beta=beta, B=b, t10=t, log_i=li, log_e=le, chi=c, omega_tau_i=float(oi),
                   omega_tau_e=float(oe), brems_J_m2=f_br, alpha_fraction=frac, alpha_J_m2=f_al, melt_J_m2=m,
                   sigma_kg_m2=p*t*t/(.2*a), drift_200_over_a=p*t*t/(2*200*a), hoop_Pa=p)
        for lt_name, lt in (("LT_a", a), ("LT_a10", a/10)):
            fc = n*TJ*c/lt*t
            row[lt_name] = dict(rho_i_over_LT=rho_i/lt, cond_J_m2=fc,
                                supp_s0=fc/m, supp_s1=(fc+f_br+f_al)/m)
        row["checks_ok"] = bool(oi > 10 and oe > 10 and row["LT_a"]["rho_i_over_LT"] < .2)
        row["melt_bare"] = row["LT_a"]["supp_s1"] > 1
        row["melt_conduction_only"] = row["LT_a"]["supp_s0"] > 1
        row["light_liner_fails"] = row["sigma_kg_m2"] > 200
        rows.append(row)
    return dict(rows=rows, melt_bare=sum(r["melt_bare"] for r in rows),
                melt_conduction_only=sum(r["melt_conduction_only"] for r in rows),
                melt_conduction_a10=sum(r["LT_a10"]["supp_s0"] > 1 for r in rows),
                liner_fails=sum(r["light_liner_fails"] for r in rows), count=len(rows),
                checks_fail=sum(not r["checks_ok"] for r in rows))


# ------------------------------------------------------------------ A2-A4 per row

def magnet_period(n, a, beta, nodes):
    """Per-length means over one period (midpoint rule, exact for the periodic integrand)."""
    p = 2*n*TJ
    bmin = math.sqrt(2*MU0*p/beta)
    s = (np.arange(nodes)+.5)/nodes
    b = 1+np.sin(np.pi*s)**2
    bf, area, r = bmin*b, np.pi*a*a/b, a/np.sqrt(b)
    bv2 = bf**2+2*MU0*p
    rr = 1.5*a
    vol, wb = area.mean(), (bf**2*area+bv2*(np.pi*rr*rr-area)).mean()/(2*MU0)
    return dict(bmin=bmin, b=b, B=bf, A=area, r=r, bv2=bv2, R=rr, vol=vol, wb=wb, W=3*n*TJ*vol,
                WB_over_W=wb/(3*n*TJ*vol), inv_b=(1/b).mean(), b2=(b*b).mean())


def ledger(n, t, tau, c_end, w, wb, wr, vol, p_side, f_dep):
    """Fixed-density reference: returns E_heat, E_driver per recovery and the closure residual."""
    y = burn(n, TKEV, 2*TKEV, t)["Q_fill"]*w
    loss = (p_side+brems(n)*vol)*t
    e_end = c_end*n*TJ*vol*t/tau
    raw = loss+e_end-.2*f_dep*y
    heat = max(raw, 0.)
    surplus = heat-raw
    closure = abs((w+heat)+.2*f_dep*y-(loss+e_end+w+surplus))/w
    drv = [w+(1-eta)*wb+wr+heat for eta in RECOVERY]
    return y, heat, drv, closure


def no_refuel(n, t, tau, c_end, w, vol, p_side, f_dep):
    """dn/dt = -n/tau - n^2 sv/2 at fixed tau, B, geometry, T; losses scale as n^2 (side, brems) or n (ends)."""
    pb = brems(n)

    def rhs(_, y):
        m = y[0]
        dn = -m/tau-m*m*SV/2
        dy = m*m/4*SV*EF*vol
        ps, pr, pe = p_side*(m/n)**2, pb*(m/n)**2*vol, c_end*TJ*m*vol/tau
        din = ps+pr+pe-.2*f_dep*dy+3*TJ*vol*dn+6*TJ*dy/EF
        return [dn, dy, pe, pr, ps, din]
    s = solve_ivp(rhs, (0, t), [n, 0, 0, 0, 0, 0], method="DOP853", rtol=1e-12, atol=[1e-9*n]+[1e-12*w]*5)
    nf, y, eo, er, es, ein = s.y[:, -1]
    dw = 3*(nf-n)*TJ*vol+6*TJ*y/EF
    raw = es+er+eo+dw-.2*f_dep*y
    return dict(Y=y, n_final=nf, E_heat=max(raw, 0.), closure=abs(ein-raw)/w)


def row_calc(n, a, beta, nh, q, nodes=32):
    li, le = log_i(n), log_e(n)
    lam = {s: pitch(s, n, lnl=li) for s in "DT"}
    ell = max(lam.values())
    length = 2*nh*ell
    v = vstar_d()
    tau_n = nh*nh*ell/v
    t = q_time(n, q)
    g = magnet_period(n, a, beta, nodes)
    vol, w, wb = g["vol"]*length, g["W"]*length, g["wb"]*length
    k_cu = np.sqrt(g["bv2"])/MU0
    skin = math.sqrt(ETA*t/MU0)
    bvmax = float(np.sqrt(g["bv2"].max()))
    cu = {}
    for mode, d in (("thick", D_CU), ("skin", min(D_CU, skin))):
        cu[mode] = dict(d=d, WR=2*math.pi*g["R"]*t*length*(ETA*k_cu**2).mean()/d,
                        dT=ETA*t*k_cu.max()**2/(d*d*CV))
    d_min = math.sqrt(ETA*t*k_cu.max()**2/(500*CV))
    chis = chi(n, g["B"], li, le)
    side = {"r": length*(2*np.pi*g["r"]*n*TJ*chis/g["r"]).mean(),
            "r10": length*(2*np.pi*g["r"]*n*TJ*chis/(g["r"]/10)).mean()}
    safe = 1-float((g["A"]*np.array([circle(k_alpha(bb, rr)) for bb, rr in zip(g["B"], g["r"])])).mean()/g["A"].mean())
    oi, _ = omega_tau(n, g["bmin"], li, le)
    row = dict(n=n, a=a, beta=beta, N_half=nh, Q=q, nodes=nodes, log_i=li, log_e=le, lambda_D=lam["D"],
               lambda_T=lam["T"], ell=ell, L=length, tau_N=tau_n, tau_lichtenberg=4*length**2/(2*lam["D"]*v),
               t=t, dwell_ok=t <= tau_n, dwell_ok_quarter=t <= .25*tau_n, ell_over_a=ell/a,
               omega_tau_i=float(oi), flag=bool(ell/a < 10 or oi <= 10), Bmin=g["bmin"], Bv_max=bvmax,
               stress_Pa=bvmax**2/(2*MU0), V=vol, W=w, WB=wb, WB_over_W=wb/w, skin_m=skin, d_min_500K_m=d_min,
               grading_skins=d_min/skin, cu=cu, P_side=side, f_dep_safe=safe)
    row["gates"] = dict(bore60=bvmax <= 60, bore100=bvmax <= 100, bore150=bvmax <= 150, stress=bvmax**2/(2*MU0) <= 1e9,
                        dT_thick=bool(cu["thick"]["dT"] < 500), skin=bool(cu["skin"]["dT"] < 500))
    cu = row["cu"] = {m: {k: float(x) for k, x in v.items()} for m, v in cu.items()}
    var = {}
    for lt, tf, ce, fd, cm in product(("r", "r10"), (1., .25), (3, 5), ("1", "0.7", "safe"), ("thick", "skin")):
        f_dep = {"1": 1., "0.7": .7, "safe": safe}[fd]
        y, heat, drv, clo = ledger(n, t, tf*tau_n, ce, w, wb, cu[cm]["WR"], vol, side[lt], f_dep)
        var[f"LT{lt}_tau{tf}_end{ce}_fdep{fd}_cu{cm}"] = dict(ratio=[y/d for d in drv], heat=heat, closure=clo,
                                                             driver=drv)
    ref = var["LTr_tau1.0_end5_fdep0.7_cuthick"]
    row["Y"] = q*w
    row["variants"] = {k: [round(x, 6) for x in v["ratio"]] for k, v in var.items()}
    row["reference"] = dict(ratio=ref["ratio"], driver=ref["driver"], E_heat=ref["heat"],
                            margin=[row["Y"]/10-d for d in ref["driver"]],
                            eta_needed=1-(row["Y"]/10-w-cu["thick"]["WR"]-ref["heat"])/wb,
                            Hz=3e9/row["Y"], recharge_W=[d*3e9/row["Y"] for d in ref["driver"]],
                            recirc=[d/(.4*(row["Y"]+d)) for d in ref["driver"]])
    row["closure_max"] = max(v["closure"] for v in var.values())
    nr = no_refuel(n, t, tau_n, 5, w, vol, side["r"], .7)
    drv_nr = [w+(1-eta)*wb+cu["thick"]["WR"]+nr["E_heat"] for eta in RECOVERY]
    row["no_refuel"] = dict(Y=nr["Y"], n_final=nr["n_final"], E_heat=nr["E_heat"], closure=nr["closure"],
                            ratio=[nr["Y"]/d for d in drv_nr])
    return row


# ------------------------------------------------------------------ A5 and the chair's columns

def binds(r):
    out = []
    if not r["dwell_ok"]:
        out.append("dwell t>tau_N")
    if r["reference"]["ratio"][2] < 10:
        out.append("Y/E<10 at 0.99")
    elif r["reference"]["ratio"][1] < 10:
        out.append("Y/E<10 at 0.9")
    if r["flag"]:
        out.append("ell/a<10 or Omega tau<=10")
    g = r["gates"]
    out += [name for name, ok in (("bore>100T", g["bore100"]), ("stress>1GPa", g["stress"]),
                                  ("dT thick>=500K", g["dT_thick"]), ("skin dT>=500K", g["skin"])) if not ok]
    return out


def summarise(rows):
    key = lambda r: r["reference"]["ratio"][1]  # noqa: E731
    ok = [r for r in rows if r["dwell_ok"]]
    a5 = [r for r in ok if r["reference"]["ratio"][2] >= 10]
    a5_09 = [r for r in ok if r["reference"]["ratio"][1] >= 10]
    hard = lambda r: all(r["gates"][g] for g in ("bore100", "stress", "dT_thick", "skin"))  # noqa: E731

    def brief(r):
        v = r["variants"]
        return dict(n=r["n"], a=r["a"], beta=r["beta"], N_half=r["N_half"], Q=r["Q"], L_m=r["L"], t_ms=r["t"]*1e3,
                    tau_N_ms=r["tau_N"]*1e3, ratio=r["reference"]["ratio"], eta_needed=r["reference"]["eta_needed"],
                    recirc=r["reference"]["recirc"], Hz=r["reference"]["Hz"], Bv_max=r["Bv_max"],
                    stress_GPa=r["stress_Pa"]/1e9, dT_thick=r["cu"]["thick"]["dT"], dT_skin=r["cu"]["skin"]["dT"],
                    grading_skins=r["grading_skins"], d_min_mm=r["d_min_500K_m"]*1e3, flag=r["flag"],
                    LT_r10=v["LTr10_tau1.0_end5_fdep0.7_cuthick"], tau_quarter=v["LTr_tau0.25_end5_fdep0.7_cuthick"],
                    tau_quarter_dwell_ok=r["dwell_ok_quarter"], skin_winding=v["LTr_tau1.0_end5_fdep0.7_cuskin"],
                    f_dep_safe=v["LTr_tau1.0_end5_fdepsafe_cuthick"], no_refuel=r["no_refuel"]["ratio"],
                    binds=binds(r))
    best = sorted(ok, key=lambda r: (-round(key(r), 9), r["N_half"]))
    seen, distinct = set(), []
    for r in best:
        if (r["n"], r["a"], r["beta"], r["Q"]) not in seen:
            seen.add((r["n"], r["a"], r["beta"], r["Q"]))
            distinct.append(r)
    extra = {}
    for th, ie in product((5, 2), (1, 2)):
        lab = f"ratio>={th}_eta{RECOVERY[ie]}"
        extra[lab] = [dict(n=r["n"], a=r["a"], beta=r["beta"], N_half=r["N_half"], Q=r["Q"],
                           dwell_ok=r["dwell_ok"], ratio=r["reference"]["ratio"][ie], recirc=r["reference"]["recirc"][ie])
                      for r in rows if r["reference"]["ratio"][ie] >= th]
    feeds = {}
    for tag, chosen in (("rows", best[:3]), ("distinct", distinct[:3])):
        feed = feeds[tag] = []
        for r in chosen:
            hz = r["reference"]["Hz"]
            nuc = r["n"]*r["V"]/2
            fb = burn(r["n"], TKEV, 2*TKEV, r["t"])["fraction_burned"]
            feed.append(dict(n=r["n"], a=r["a"], beta=r["beta"], N_half=r["N_half"], Q=r["Q"], Y_J=r["Y"], Hz=hz,
                             nuclei_per_species=nuc, feed_per_species_s=nuc*hz, burned_T_s=fb*nuc*hz,
                             feed_over_source=nuc*hz/SOURCE, burn_over_source=fb*nuc*hz/SOURCE))
    first = {}
    for r in rows:
        b = binds(r)
        first[b[0] if b else "none"] = first.get(b[0] if b else "none", 0)+1
    return dict(rows=len(rows), dwell_ok=len(ok), a5_pass=[brief(r) for r in a5], a5_pass_eta09=[brief(r) for r in a5_09],
                a5_hardware=[brief(r) for r in a5 if hard(r)], any_plasma_and_hardware=sum(hard(r) for r in a5),
                hardware_any_row=dict((g, sum(r["gates"][g] for r in rows)) for g in rows[0]["gates"]),
                best5=[brief(r) for r in best[:5]], best5_distinct=[brief(r) for r in distinct[:5]], best_ratio_eta09=key(best[0]) if best else None,
                first_binding=first, extra_i=extra, extra_ii=feeds["distinct"], extra_ii_rows=feeds["rows"],
                closure_max=max(r["closure_max"] for r in rows), no_refuel_closure_max=max(r["no_refuel"]["closure"] for r in rows),
                no_refuel_flips_eta09=sum((r["reference"]["ratio"][1] >= 10) != (r["no_refuel"]["ratio"][1] >= 10) for r in ok),
                no_refuel_flips=sum((r["reference"]["ratio"][2] >= 10) != (r["no_refuel"]["ratio"][2] >= 10) for r in ok),
                node_shift_max=max(r["node_shift"] for r in rows))


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    CACHE.mkdir(parents=True, exist_ok=True)
    block0, block1 = a0(), a1()
    done = {}
    path = CACHE/"rows.jsonl"
    if path.exists():
        for line in path.read_text().splitlines():
            r = json.loads(line)
            done[(r["n"], r["a"], r["beta"], r["N_half"], r["Q"])] = r
    with path.open("a") as fh:
        for key in product(NS, AS, BETA_MAG, NHALF, QS):
            if key in done:
                continue
            if pause.requested():
                print("PAUSE at row", key, flush=True)
                sys.exit(3)
            r = row_calc(*key)
            r64 = row_calc(*key, nodes=64)
            r["node_shift"] = max(abs(x/y-1) for x, y in zip(r64["reference"]["ratio"], r["reference"]["ratio"]))
            fh.write(json.dumps(r, default=float)+"\n")
            fh.flush()
            done[key] = r
    rows = [done[k] for k in product(NS, AS, BETA_MAG, NHALF, QS)]
    out = dict(test="T-345", spec="notes/t343_obscure_variants_triage.md section A", A0=block0,
               A1={k: v for k, v in block1.items()}, A2_A5=summarise(rows))
    OUT.write_text(json.dumps(out, indent=1, default=float))
    s = out["A2_A5"]
    print(json.dumps(dict(hand_failures=[(h["n"], h["item"], round(h["rel"], 4)) for h in block0["hand_failures"]],
                          burn_err=block0["burn_max_err"], t293=block0["t293"]["rel"],
                          melt_bare=block1["melt_bare"], melt_cond=block1["melt_conduction_only"], liner=block1["liner_fails"],
                          a5=len(s["a5_pass"]), a5_09=len(s["a5_pass_eta09"]), hw=s["any_plasma_and_hardware"],
                          best=s["best_ratio_eta09"], first=s["first_binding"], closure=s["closure_max"],
                          nr_closure=s["no_refuel_closure_max"], node=s["node_shift_max"]), default=float), flush=True)


if __name__ == "__main__":
    main()
