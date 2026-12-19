"""T-352. Council 18 kill round batch P: the rest of the pulsed proposals, each scored against the desk's own mark.

Blocks (switchable with --blocks; each checkpoints to logs/t352/<block>.json; PAUSE is honoured between blocks, exit 3):
  desk  every hand number of the kill-round rows 01, 10, 12, 17, 21 (and the seat numbers they rest on) recomputed.
  p01   H1 single-fill dense solenoid (T-345 pieces, single fill, spin G(t) from the R142 dephasing rate, T-345 melt
        gate) and C1 wall-confined cylinder (bound from the peak of Bosch-Hale <sigma v>/T first; stop if it fails).
  p12   A8 double-ended inertial theta pinch: exact parabolic pistons, then a 1-D isobaric Lagrangian column with
        flux-limited Spitzer electron conduction to the pistons, alpha, bremsstrahlung, end ablation, magnetic work.
  p17   B8 liquid-jet hard-core pinch: T-342 drift law with distributed (collisionless) and mean (collisional) drift
        times, alpha drift against slowing down, hard-core radial pressure balance (marginal r^(-10/3) profile), jet
        skin and resistive heat, surface temperature against boiling.
  p10   A6 RFP with scheduled ash dumps (time-resolved ash, replacement heating, RFP field energy) and C6 quiescent
        spheromak (first inequality W_mag/Y <= 0.04 at gun efficiency 0.4; the rest only if it passes).
  p21   D4 spin survival of a polarised fill through a magnetised-liner implosion along a LABELLED SURROGATE
        trajectory (no published B(t), T(t), R(t) with the preheat stage could be had): able to fail, not to pass.

Plasma pieces are imported from T-345 (logs, tau_i, chi, brems, circle, melt, pitch) and T-348 (sigma v with the
Gamow tail, log-linear logs). CPU only.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""   # zero GPU: the T-345 imports load warp
import argparse
import json
import math
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq, minimize_scalar
from scipy.special import j0, j1, jn_zeros, roots_genlaguerre

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
import t345_dense_line as d  # noqa: E402
import t348_liner_cycle as lc  # noqa: E402
import t240_pulse as t240  # noqa: E402
import t342_extrap_window as x342  # noqa: E402

ROOT = SCRIPTS.parent
OUT = ROOT/"findings/t352_pulse_batch.json"
CACHE = ROOT/"logs/t352"
fuel, EF, MU0, QE, KEV = d.fuel, d.EF, d.MU0, d.E, d.fuel.KEV
AMU, ME, MI, MD = d.AMU, d.ME, d.MI, d.MD
MT = 3.0155*AMU
MALPHA, EALPHA = d.MALPHA, d.EALPHA
ALPHA = .2                      # alpha share of E_f
GAMMA_D, GAMMA_T = 2*math.pi*6.536e6, 2*math.pi*45.415e6     # spin_push.py gyromagnetic ratios, rad/s/T
SOURCE = d.SOURCE               # polarised nuclei per second available today (T-329, T-333)
sv = lc.sv
CBR = lc.CBR                    # nonrelativistic brems, W m^3 keV^-0.5, Z = 1


def sv1(tk):
    return float(sv(tk))


def burn_frac(x):
    """Equal D-T, no refuel: dn/dt = -n^2 sv/2 gives burned fraction x/(1+x), x = n t sv/2 (T-240)."""
    return x/(1+x)


# ================================================================== desk: hand numbers of the kill-round rows

def desk():
    out = {}

    def put(key, value, hand, tol=.03, note=""):
        rel = value/hand-1 if hand else float("nan")
        out[key] = dict(value=value, hand=hand, rel=rel, ok=bool(abs(rel) <= tol), note=note)

    # row 01
    put("01_Q10_fill_5e23_ms", d.q_time(5e23, 10)*1e3, 1.24)
    f = 10*6*d.TJ/EF
    put("01_Q10_fill_5e23_polarised_ms", 2*f/(1-f)/(5e23*d.SV*1.5)*1e3, .83, note="sigma v x 1.5")
    v = math.pi*.05**2*30
    w_th, w_b = 3*3e23*d.TJ*v, 55**2/(2*MU0)*v
    put("01_B1_thermal_GJ", w_th/1e9, .340)
    put("01_B1_magnetic_GJ", w_b/1e9, .284)
    qf = t240.burn(3e23, 10., 20., .4e-3)["Q_fill"]
    put("01_B1_Q_fill_0.4ms", qf, 1.99)
    put("01_B1_Q_both_stores", qf*w_th/(w_th+w_b), 1.08)
    x = 5.2e22*5e-3*sv1(12.)/2
    put("01_C1_burn_12keV_5ms", burn_frac(x), .023)
    need2 = (1/9)*4*KEV/(300e6*5e-3)          # second-order depletion x/(1+x) = 0.1
    need1 = -math.log(.9)*4*KEV/(300e6*5e-3)  # first-order 1 - exp(-x) = 0.1
    put("01_C1_sv_over_T_needed_first_order", need1, 4.50e-23, note="desk used 1 - exp(-x)")
    put("01_C1_sv_over_T_needed_x_over_1px", need2, 4.50e-23, note="T-240 equal-species depletion x/(1+x)")
    pk = c1_peak()
    put("01_C1_needed_over_peak", need1/pk["sv_over_T"], 2., tol=.15, note="desk 'about 2x'")
    # row 10
    put("10_A6_Q_fill_10pct", .1*EF/(2*1.5*30*KEV), 19.56)
    put("10_A6_fill_plus_field_debit_Wth", 1+.1/(1.5*.15), 1.444)
    put("10_A6_spare_Wth", 1.956-1-.1/(1.5*.15), .512, note="Q_fill 19.56/10 - 1.444")
    p6 = 2*1e21*15*KEV
    put("10_A6_field_T", math.sqrt(2*MU0*p6/.15), 9.)
    ions = 1.2e21*math.pi*1.4**2*2.1
    put("10_C6_ions", ions, 1.56e22)
    put("10_C6_Y_25pct_GJ", .25*ions/2*EF/1e9, 5.5)
    put("10_C6_Q_max_25pct", .25*ions/2*EF/(.5e9/.4), 4.4)
    put("10_C6_Q_named", 3e9/(.5e9/.4), 2.4)
    put("10_C6_uniform_beta_12T", 2*1.2e21*15*KEV/(12**2/(2*MU0)), .101)
    put("10_C6_sv_15keV", sv1(15.), 2.74e-22, note="desk's sigma v at 15 keV")
    put("10_C6_flat_10s_burn", burn_frac(1.2e21*10*2.74e-22/2), .62)
    put("10_C6_flat_10s_burn_BH", burn_frac(1.2e21*10*sv1(15.)/2), .62, note="with Bosch-Hale sigma v")
    # row 12
    t10 = t240.burn(1.4e25, 7.5, 15., 1e-4)
    put("12_T240_Q10_us", t10["Q10_time_s"]*1e6, 72.77)
    p12 = 2*1.4e25*7.5*KEV
    put("12_A8_pressure_GPa", p12/1e9, 33.6)
    put("12_A8_field_T", math.sqrt(2*MU0*p12), 291.)
    put("12_A8_end_mass_kg_m2", p12*1e-4**2/8, 42.)
    put("12_A8_speed_km_s", 4*1./1e-4/1e3, 40.)
    put("12_A8_KE_both_GJ_m2", 2*p12*1./1e9, 67.)
    put("12_A8_thermal_TJ_m2", 1.5*p12*20/1e12, 1.01)
    put("12_A8_Q_fill_100us", t10["Q_fill"], 13.6)
    put("12_A8_spare_after_pistons_Wth", t10["Q_fill"]/10-1-2*p12/(1.5*p12*20), .29)
    put("12_A8_field_same_volume_Wth", 1/1.5, .67)
    # row 17
    put("17_B8_field_T", MU0*10e6/(2*math.pi*.1), 20.)
    sp = x342.speeds(10e6, 10.)
    put("17_B8_drift_km_s", sp["v_d"]/1e3, 10.)
    put("17_B8_mean_drift_ms", 40/(2*sp["v_d"])*1e3, 2.)
    put("17_B8_max_drift_ms", 40/sp["v_d"]*1e3, 4.)
    put("17_B8_seat_drift_ms", 40*10e6*1e-7/10e3*1e3, 4., note="seat's L I 1e-7/T(volts)")
    put("17_Q_fill_2ms", t240.burn(5e22, 10., 20., 2e-3)["Q_fill"], 1.66)
    put("17_Q_fill_4ms", t240.burn(5e22, 10., 20., 4e-3)["Q_fill"], 3.29)
    put("17_B8_seat_gain", 2.9/(1.5+.34), 1.58)
    # row 21
    nc8 = math.pi*.85e-3**2*15e-3*3e26
    put("21_C8_ions", nc8, 1.02e19)
    put("21_C8_mg", nc8*MI*1e6, .043)
    put("21_C8_MJ_full_burn", nc8/2*EF/1e6, 14.4)
    put("21_C8_mg_for_100MJ_at_30pct", 100e6/(.3*EF/2)*MI*1e6, .99)
    k = .635
    put("21_circle_change_points", (-math.pi*k/16+2*k*k/15)*100, -7.1)
    each = 1e-6/MI/2
    put("21_D4_ions_each_1mg", each, 1.20e20)
    put("21_D4_source_multiple_0.1Hz", each*.1/SOURCE, 260., tol=.05)
    put("21_D4_source_multiple_1Hz", each/SOURCE, 2600., tol=.05)
    put("21_D4_MW_at_1Hz", each*EF/1e6, 339.)
    rho = math.sqrt(2*.2*KEV/MD)/(QE*15/MD)
    put("21_D4_rho_preheat_mm", rho*1e3, .19)
    rho5 = math.sqrt(2*5*KEV/MD)/(QE*5000/MD)
    put("21_D4_rho_stagnation_um", rho5*1e6, 3.)
    put("21_D4_feed_rate_low", 2*each*.1, 2.4e19, note="seat: 2.4e19-2.4e20 /s of polarised nuclei")
    fails = [k for k, v in out.items() if not v["ok"]]
    return dict(rows=out, not_reproduced=fails, count=len(out))


# ================================================================== P.01 C1 bound

def c1_peak():
    """Peak of Bosch-Hale <sigma v>/T over 0.2-100 keV (T in keV)."""
    lt = np.linspace(math.log(.2), math.log(100.), 20001)
    vals = sv(np.exp(lt))/np.exp(lt)
    i = int(np.argmax(vals))
    r = minimize_scalar(lambda u: -sv1(math.exp(u))/math.exp(u), bracket=(lt[i-1], lt[i], lt[i+1]), tol=1e-12)
    t = math.exp(r.x)
    return dict(T_keV=t, sv_over_T=sv1(t)/t, sv=sv1(t))


def c1_block():
    pk = c1_peak()
    rows = []
    for p, t, g in product((200e6, 300e6), (2e-3, 5e-3), (1., 1.5)):
        x = p*t*pk["sv_over_T"]*g/(4*KEV)
        rows.append(dict(p_MPa=p/1e6, t_ms=t*1e3, G=g, x=x, burn_second_order=burn_frac(x), burn_first_order=-math.expm1(-x),
                         n_at_peak=p/(2*pk["T_keV"]*KEV)))
    seat = dict(p_MPa=2*5.2e22*12*KEV/1e6, burn_5ms=burn_frac(5.2e22*5e-3*sv1(12.)/2))
    ref = [r for r in rows if r["p_MPa"] == 300 and r["t_ms"] == 5 and r["G"] == 1.][0]
    return dict(peak=pk, rows=rows, seat_point=seat, bound_300MPa_5ms=ref["burn_second_order"],
                bound_pass=bool(ref["burn_second_order"] >= .1), stop=bool(ref["burn_second_order"] < .1))


# ================================================================== P.01 H1 single fill

T338 = json.loads((ROOT/"findings/t338_d_spin_wobble.json").read_text())


def _table(name):
    rows = T338["runs"][name]["rows"]
    return np.array([r["delta"] for r in rows]), np.array([r["loss_mean"] for r in rows])


DTAB, LTAB_D = _table("slab_1.5T_D")
_, LTAB_T = _table("slab_1.5T_T")


def loss338(delta, sp="D", cap=None):
    """T-338 time-averaged loss of projection (simple shear). Below the table: k delta^2 with the measured small-delta k;
    inside: log-log interpolation; above 0.3: held at the last measured value (or cap)."""
    tab = LTAB_D if sp == "D" else LTAB_T
    dl = np.asarray(delta, float)
    k = tab[0]/DTAB[0]**2
    with np.errstate(divide="ignore"):
        mid = np.exp(np.interp(np.log(np.clip(dl, DTAB[0], DTAB[-1])), np.log(DTAB), np.log(tab)))
    out = np.where(dl < DTAB[0], k*dl*dl, mid)
    if cap is not None:
        out = np.where(dl > DTAB[-1], cap, out)
    return out


def nu_i(n, tk):
    li, _ = lc.logs(np.maximum(n, 1.), tk)
    return 1/d.tau_i(n, li, tk*KEV)


def h1_ode(row, fixed_T=False, losses=True, rtol=1e-9, t_max=.05):
    """Single fill, flat profile, volume pi a^2 L. y = n, na, W, P, Y, Ebr, Eside, Eend, Eaesc, Eadep, Nlost (per m^3)."""
    n0, a, L, B, T0, P0, dl, fdep, cend = (row[k] for k in ("n", "a", "L", "B", "T0", "P0", "delta", "fdep", "cend"))
    W0 = 3*n0*T0*KEV
    li0 = d.log_i(n0, T0)
    ell = d.pitch("D", n0, T0*KEV, li0)        # cell = ion mean free path (H1's premise)
    esc = d.circle(d.k_alpha(B, a)) if losses else 0.

    def rhs(_, y):
        n, na, w, P = y[0], y[1], y[2], y[3]
        npart = 2*n+3*na
        tk = T0 if fixed_T else max(w/(1.5*npart*KEV), 1e-3)
        g = 1+P*P0/2
        r = (n/2)**2*sv1(tk)*g
        pa = ALPHA*EF*r
        ne = n+2*na
        if losses:
            li, le = lc.logs(max(n, 1.), tk)
            chi = float(d.chi(max(n, 1.), B, float(li), float(le), tk))
            pside = 2*n*tk*KEV*chi/(a*a)          # L_T = a, T-345 side form per volume
            pbr = CBR*ne*(n+4*na)*math.sqrt(tk)
            v = math.sqrt(2*tk*KEV/MD)
            nh = L/(2*ell)
            tau = nh*nh*ell/v if nh >= 1 else L/(2*v)
            out = (n+na)/tau
            pend = cend*tk*KEV*out
            dn_end, dna_end = n/tau, na/tau
        else:
            pside = pbr = pend = dn_end = dna_end = 0.
        dep = fdep*(1-esc)*pa
        gam = float(nu_i(n, tk)*loss338(dl*math.sqrt(tk/T0), "D")) if P0 > 0 else 0.   # rho ~ sqrt(T), L fixed
        dw = dep-pbr-pside-pend if not fixed_T else 0.
        return [-2*r-dn_end, r-dna_end, dw, -gam*P, r*EF, pbr, pside, pend, pa-dep, dep, dn_end+2*dna_end]

    def cold(_, y):
        return y[2]/(1.5*(2*y[0]+3*y[1])*KEV)-1.
    cold.terminal = True
    y0 = [n0, 0., W0, 1., 0, 0, 0, 0, 0, 0, 0]
    s = solve_ivp(rhs, (0, t_max), y0, method="DOP853", rtol=rtol, atol=[1e-12*n0]*2+[1e-12*W0, 1e-12]+[1e-12*W0]*6+[1e-12*n0],
                  dense_output=True, events=None if fixed_T else cold)
    return s, W0, ell, esc


def h1_score(row, rtol=1e-9):
    s, W0, ell, esc = h1_ode(row, rtol=rtol)
    vol = math.pi*row["a"]**2*row["L"]
    t = np.linspace(0, s.t[-1], 4001)[1:]
    y = s.sol(t)
    WB = row["B"]**2/(2*MU0)
    res = {}
    for eta in (0., .9):
        drv = W0+(1-eta)*WB
        q = y[4]/drv
        i = int(np.argmax(q))
        wall = (y[5]+y[6]+y[8])[i]*vol/(2*math.pi*row["a"]*row["L"])
        res[f"eta{eta:g}"] = dict(Q_driver=float(q[i]), t_best=float(t[i]), wall_J_m2=float(wall), melt_J_m2=d.melt(t[i]),
                                  wall_over_melt=float(wall/d.melt(t[i])))
    yend = s.y[:, -1]
    clos_e = abs(W0-(yend[2]+yend[5]+yend[6]+yend[7]-yend[9]))/W0
    clos_n = abs(row["n"]-(yend[0]+2*yend[1]+yend[10]))/row["n"]
    peak = (W0+WB)*vol
    P_end = float(s.sol(res["eta0.9"]["t_best"])[3])
    best = res["eta0.9"]
    return dict(row, Y_GJ=float(yend[4]*vol/1e9), peak_GJ=peak/1e9, cell_m=ell, N_cells=row["L"]/(2*ell), alpha_escape=esc,
                t_end=float(s.t[-1]), T_end=float(yend[2]/(1.5*(2*yend[0]+3*yend[1])*KEV)), burnup=float(1-yend[0]/row["n"]),
                P_at_best=P_end, G_at_best=1+P_end*row["P0"]/2, closure_energy=clos_e, closure_particles=clos_n, **res,
                passes=bool(best["Q_driver"] > 10 and peak < 10e9 and row["L"] < 200.0001 and best["wall_over_melt"] <= 1),
                passes_no_wall=bool(best["Q_driver"] > 10 and peak < 10e9 and row["L"] < 200.0001))


def h1_block():
    rows = []
    for n, a, L in product((1e23, 2e23, 3e23, 5e23), (.05, .1, .2, .35), (50., 100., 200.)):
        for P0, dl in ((0., 0.), (1., .002), (1., .01), (1., .02)):
            rows.append(h1_score(dict(n=n, a=a, L=L, B=10., T0=10., P0=P0, delta=dl, fdep=1., cend=5.)))
    # gates: fixed-T no-loss burn against T-240 and the independent T-345 pair-rate integral
    g = {}
    for n, t in ((1e23, 1e-3), (5e23, 1.24e-3)):
        s, W0, _, _ = h1_ode(dict(n=n, a=.1, L=100., B=10., T0=10., P0=0., delta=0., fdep=1., cend=5.), fixed_T=True,
                             losses=False, rtol=1e-12, t_max=t)
        qf = s.y[4, -1]/W0
        g[f"t240_{n:g}"] = abs(qf/t240.burn(n, 10., 20., t)["Q_fill"]-1)
        g[f"t345_pair_rate_{n:g}"] = abs(qf/d.pair_rate(n, t)[1]-1)
    # step: tighter tolerance on the best rows
    best = sorted(rows, key=lambda r: -r["eta0.9"]["Q_driver"])[:6]
    halv = max(abs(h1_score({k: r[k] for k in ("n", "a", "L", "B", "T0", "P0", "delta", "fdep", "cend")}, rtol=1e-11)
                   ["eta0.9"]["Q_driver"]/r["eta0.9"]["Q_driver"]-1) for r in best)
    g["rtol_tighten_max"] = halv
    g["closure_energy_max"] = max(r["closure_energy"] for r in rows)
    g["closure_particles_max"] = max(r["closure_particles"] for r in rows)
    return dict(rows=rows, gates=g, passes=sum(r["passes"] for r in rows), passes_no_wall=sum(r["passes_no_wall"] for r in rows),
                best_Q=max(r["eta0.9"]["Q_driver"] for r in rows),
                best_Q_wall_ok=max([r["eta0.9"]["Q_driver"] for r in rows if r["eta0.9"]["wall_over_melt"] <= 1], default=0.),
                min_wall_over_melt=min(r["eta0.9"]["wall_over_melt"] for r in rows))


# ================================================================== P.12 A8 pistons

def parabola(p, sigma, v0):
    a = p/sigma
    return dict(z_max=v0*v0/(2*a), t_turn=v0/a, t_return=2*v0/a, KE=.5*sigma*v0*v0)


def a8_run(cfg, dt_scale=1.):
    """1-D isobaric Lagrangian half-column (mass coordinate s from the piston face), uniform p(t), T_e = T_i.
    Piston (mass sigma per area) obeys sigma z'' = -p. Energy per area of one half column."""
    n0, T0, L0, tau, f_fl, Tw, fdep, J = (cfg[k] for k in ("n0", "T0", "L0", "tau", "f_fl", "Tw", "fdep", "J"))
    p0 = 2*n0*T0*KEV
    d_max = cfg["travel"]*L0
    sigma = p0*tau*tau/(8*d_max)
    v0 = 4*d_max/tau
    S = 2*n0*L0/2
    r_g = cfg.get("grade", 1.05)
    ds = S*(r_g-1)/(r_g**J-1)*r_g**np.arange(J)
    T = np.full(J, T0*KEV)
    fuel_f = np.ones(J)
    l = L0/2
    E = 1.5*p0*l
    z, u, t = 0., v0, 0.
    p = p0
    led = dict(Y=0., wall=0., brems=0., adep=0., aesc=0., work=0., WBpos=0., WBneg=0.)
    WB = p*l*cfg["fB"]
    WB0 = WB
    dt = 1e-10*dt_scale
    zmax, steps, collide = 0., 0, False
    pmin, pmax = p, p
    E0, KE0 = E, .5*sigma*v0*v0
    dcen = .5*(ds[1:]+ds[:-1])
    bt = None                                           # ablation burns through the piston (wall energy / h_abl = sigma)
    while True:
        steps += 1
        # ---- piston (constant-acceleration kinematics at the midpoint pressure, predictor-corrector)
        pm = p
        for _ in range(3):
            dz = u*dt-pm*dt*dt/(2*sigma)
            pm = p*(l/max(l-dz/2, 1e-12*l))**(5/3) if cfg["pistons"] else p
        if not cfg["pistons"]:
            dz = 0.
        un = u-pm*dt/sigma if cfg["pistons"] else u
        wp = pm*dz
        led["work"] += wp
        l_new = l-dz
        if l_new <= 1e-3*L0/2:
            collide = True
            break
        # ---- heat step at fixed p (implicit conduction, explicit burn / alpha, implicit-linear brems)
        tk = T/KEV
        ntot = p/T
        ne = ntot/2
        f_new = fuel_f/(1+fuel_f*ne*sv(tk)*dt/2)       # exact depletion at frozen T over the step
        r = (fuel_f-f_new)*ne/2/dt                      # mean reactions per m^3 per s over the step
        pa = ALPHA*EF*r
        h = (fdep*pa)/ntot                              # W per particle
        brate = cfg["brems"]*CBR*ne*ne*np.sqrt(tk)/ntot/T   # 1/s per unit T (linear implicit)
        if cfg["cond"]:
            tf = .5*(T[1:]+T[:-1])
            _, le = lc.logs(p/(2*tf), tf/KEV)
            K = 1.58*p*p*d.tau_e(p/(2*tf), le, tf/KEV)/(ME*tf)
            qsh = -K*(T[1:]-T[:-1])/dcen
            qfl = f_fl*(p/2)*np.sqrt(tf/ME)
            K = K/(1+np.abs(qsh)/qfl)
            tb = .5*(T[0]+Tw*KEV)
            _, leb = lc.logs(np.array([p/(2*tb)]), np.array([tb/KEV]))
            Kb = 1.58*p*p*float(d.tau_e(p/(2*tb), leb[0], tb/KEV))/(ME*tb)
            qb = -Kb*(T[0]-Tw*KEV)/(ds[0]/2)
            Kb = Kb/(1+abs(qb)/(f_fl*(p/2)*math.sqrt(tb/ME)))
            cb = Kb/(ds[0]/2)
            cf = K/dcen
        else:
            cb, cf = 0., np.zeros(J-1)
        diag = 2.5*ds/dt+brate*ds
        diag[0] += cb
        diag[:-1] += cf
        diag[1:] += cf
        ab = np.zeros((3, J))
        ab[1] = diag
        ab[0, 1:] = -cf
        ab[2, :-1] = -cf
        rhsv = 2.5*ds/dt*T+h*ds
        rhsv[0] += cb*Tw*KEV
        Tn = solve_banded((1, 1), ab, rhsv)
        Tn = np.maximum(Tn, .5*Tw*KEV)
        qwall = cb*(Tn[0]-Tw*KEV)*dt
        ebr = float(np.sum(brate*ds*Tn))*dt
        heat = 2.5*float(np.sum(ds*(Tn-T)))
        yld = float(np.sum(r*EF/ntot*ds))*dt
        adep = fdep*ALPHA*yld
        led["Y"] += yld
        led["adep"] += adep
        led["aesc"] += (1-fdep)*ALPHA*yld
        led["wall"] += qwall
        led["brems"] += ebr
        fuel_f = f_new
        if bt is None and cfg["pistons"] and led["wall"]/cfg["h_abl"] >= sigma:
            bt = dict(t=t+dt, Y=led["Y"], WBpos=led["WBpos"], WBneg=led["WBneg"], WB=WB, z=z+dz)
        rel = float(np.max(np.abs(Tn-T)/np.maximum(T, Tw*KEV)*(T > 10*Tw*KEV)))
        # ---- global energy and the piston-fixed volume: uniform (adiabatic) rescale
        E_new = E+heat+wp
        Tn = Tn*E_new/(1.5*float(np.sum(ds*Tn)))
        p_new = E_new/(1.5*l_new)
        WBn = p_new*l_new*cfg["fB"]
        if WBn > WB:
            led["WBpos"] += WBn-WB
        else:
            led["WBneg"] += WB-WBn
        WB = WBn
        T, E, p, l, u, t = Tn, E_new, p_new, l_new, un, t+dt
        z += dz
        zmax = max(zmax, z)
        pmin, pmax = min(pmin, p), max(pmax, p)
        # end: pistons back at the start, or the fixed-volume pulse length
        if (cfg["pistons"] and u < 0 and z <= 0) or (not cfg["pistons"] and t >= tau) or t > 20*tau or steps > 4_000_000:
            break
        lim = [2*dt, 1e-4*l/max(abs(u), 1.)*dt_scale, 2e-3*tau*dt_scale]
        if rel > 0:
            lim.append(dt*.02*dt_scale/rel)
        dt = max(min(lim), 1e-14)
    KE_out = .5*sigma*u*u if cfg["pistons"] else 0.
    close = abs((E+KE_out)-(E0+KE0*cfg["pistons"]+led["adep"]-led["wall"]-led["brems"]))/E0
    res = dict(cfg, p0=p0, sigma=sigma, v0=v0, d_max=d_max, parabola=parabola(p0, sigma, v0), z_max=zmax,
               travel_over_L=zmax/L0, t_end=t, steps=steps, collide=collide, p_min_over_p0=pmin/p0, p_max_over_p0=pmax/p0,
               E0=E0, KE_in=KE0, KE_out=KE_out, burnup=float(1-np.sum(ds*fuel_f)/S), closure=close, **{f"E_{k}": v for k, v in led.items()},
               Q_fill_raw=led["Y"]/E0, wall_over_E0=led["wall"]/E0, ablated_kg_m2=led["wall"]/cfg["h_abl"],
               ablated_over_sigma=led["wall"]/cfg["h_abl"]/sigma)
    for eta in (0., .9):
        if cfg["pistons"]:
            kin = KE0-eta*KE_out
        else:
            kin = 0.
        mag = WB0+led["WBpos"]-eta*(led["WBneg"]+WB)
        drv = E0+kin+mag
        res[f"Q_driver_eta{eta:g}"] = led["Y"]/drv
        res[f"Q_driver_eta{eta:g}_nofield"] = led["Y"]/(E0+kin)
    res["passes"] = bool(res["Q_driver_eta0.9"] >= 10 and zmax <= .05*L0*1.0001 and not collide)
    if bt is not None:
        # lower bracket: confinement ends when the piston is ablated through; its kinetic energy is not recovered
        for eta in (0., .9):
            mag = WB0+bt["WBpos"]-eta*(bt["WBneg"]+bt["WB"])
            res[f"Q_burnthrough_eta{eta:g}"] = bt["Y"]/(E0+KE0+mag)
        res["t_burnthrough"] = bt["t"]
    else:
        res["Q_burnthrough_eta0"], res["Q_burnthrough_eta0.9"], res["t_burnthrough"] = res["Q_driver_eta0"], res["Q_driver_eta0.9"], None
    res["passes_low_bracket"] = bool(res["passes"] and res["Q_burnthrough_eta0.9"] >= 10)
    res["passes_no_recovery"] = bool(res["Q_driver_eta0"] >= 10 and zmax <= .05*L0*1.0001 and not collide)
    res["passes_no_recovery_low"] = bool(res["passes_no_recovery"] and res["Q_burnthrough_eta0"] >= 10)
    return res


A8_BASE = dict(n0=1.4e25, T0=7.5, L0=20., tau=1e-4, travel=.05, f_fl=.1, Tw=.01, fdep=1., J=240, grade=1.05, fB=1.,
               cond=1, brems=1, pistons=1, h_abl=45*QE/MD)


def p12_block():
    runs = {}
    runs["ref"] = a8_run(dict(A8_BASE))
    runs["fl0.03"] = a8_run(dict(A8_BASE, f_fl=.03))
    runs["fdep0.7"] = a8_run(dict(A8_BASE, fdep=.7))
    runs["Tw0.1keV"] = a8_run(dict(A8_BASE, Tw=.1))
    runs["L100_tau500"] = a8_run(dict(A8_BASE, L0=100., tau=5e-4))
    runs["T10_same_p"] = a8_run(dict(A8_BASE, T0=10., n0=1.4e25*.75))
    runs["T15_same_p_L100"] = a8_run(dict(A8_BASE, T0=15., n0=1.4e25*.5, L0=100., tau=5e-4))
    runs["heavy20"] = a8_run(dict(A8_BASE, travel=.05/20))
    runs["heavy20_L100_tau500"] = a8_run(dict(A8_BASE, travel=.05/20, L0=100., tau=5e-4))
    runs["no_cond"] = a8_run(dict(A8_BASE, cond=0))
    runs["no_losses"] = a8_run(dict(A8_BASE, cond=0, brems=0))
    # gates
    g = {}
    gp = a8_run(dict(A8_BASE, cond=0, brems=0, fdep=0.))      # no loss, no heating: adiabatic stop
    l0 = A8_BASE["L0"]/2
    z_ad = l0*(1-(1+gp["KE_in"]/gp["E0"])**-1.5)
    g["adiabatic_stop"] = dict(z_max=gp["z_max"], analytic=z_ad, rel=abs(gp["z_max"]/z_ad-1), parabola=gp["parabola"],
                               KE_out_over_in=gp["KE_out"]/gp["KE_in"])
    fix = a8_run(dict(A8_BASE, cond=0, brems=0, fdep=0., pistons=0))
    g["t240_fixed_volume_Q_fill"] = abs(fix["E_Y"]/fix["E0"]/t240.burn(1.4e25, 7.5, 15., 1e-4)["Q_fill"]-1)
    half = a8_run(dict(A8_BASE), dt_scale=.5)
    g["step_halving_Q"] = abs(half["Q_driver_eta0.9"]/runs["ref"]["Q_driver_eta0.9"]-1)
    g["step_halving_wall"] = abs(half["E_wall"]/runs["ref"]["E_wall"]-1)
    m2 = a8_run(dict(A8_BASE, J=480, grade=1.025))
    g["mesh_doubling_Q"] = abs(m2["Q_driver_eta0.9"]/runs["ref"]["Q_driver_eta0.9"]-1)
    g["mesh_doubling_wall"] = abs(m2["E_wall"]/runs["ref"]["E_wall"]-1)
    g["closure_max"] = max(r["closure"] for r in runs.values())
    return dict(runs=runs, gates=g, passes=[k for k, r in runs.items() if r["passes"]],
                passes_low_bracket=[k for k, r in runs.items() if r["passes_low_bracket"]],
                passes_no_recovery=[k for k, r in runs.items() if r["passes_no_recovery"]],
                passes_no_recovery_low=[k for k, r in runs.items() if r["passes_no_recovery_low"]])


# ================================================================== P.17 B8 hard-core pinch

LI_JET = dict(rho=512., cp=4.2e3, k=50., eta=2.4e-7, T0=500., Tb=1615., Lmol=147.1e3, Tc=3223., pc=68.9e6)
NQ = 48
_XP, _WP = roots_genlaguerre(NQ, 0.)       # E_perp/T ~ e^-x (2-D Maxwellian)
_XA, _WA = roots_genlaguerre(NQ, -.5)      # E_par/T ~ x^-1/2 e^-x
_WP, _WA = _WP/_WP.sum(), _WA/_WA.sum()
EPERP, EPAR = np.meshgrid(_XP, _XA, indexing="ij")
WQ = np.outer(_WP, _WA)
WDRIFT = EPERP+2*EPAR                      # v_d = 2 pi T (E_perp + 2 E_par)/(q mu0 I), <w> = 2


def boil_T(p):
    j = LI_JET
    if p >= j["pc"]:
        return j["Tc"]
    return 1/(1/j["Tb"]-8.314462618*math.log(p/101325.)/j["Lmol"])


def alpha_dep(L, I, n, tk):
    """Fraction of alpha energy deposited before drifting to an end: E e-folds on electrons in tau_se/2, drift speed
    proportional to E (1 + mu^2); uniform birth in z on [0, L], isotropic mu."""
    _, le = lc.logs(n, tk)
    tse = 6.27e8*4*(tk*1e3)**1.5/(4*n*1e-6*float(le))
    mu = np.linspace(-1, 1, 401)
    v = 2*math.pi*EALPHA*(1+mu*mu)/(2*QE*MU0*I)
    lam = v*tse/2
    f = np.where(lam <= L, 1-lam/(2*L), L/(2*lam))
    return float(np.trapezoid(f, mu)/2), tse


def hard_core(I_tot, rj, beta_s, rw=1., imode="total"):
    """Marginal profile p = p_j (r_j/r)^(10/3) on [r_j, r_w]; total current fixed. Returns I_jet, B_s, p_j and the
    profile integrals (int 2 pi r p dr, int 2 pi r p^2 dr) in units of p_j, p_j^2."""
    x = rj/rw
    a43, a143 = 1-x**(4/3), 1-x**(14/3)
    # r_w^2 B_w^2 = r_j^2 B_s^2 + 2 mu0 [2.5 p_j r_j^2 (1 - x^(4/3)) + r_w^2 p_j x^(10/3)] and B_s^2 = 2 mu0 p_j / beta_s
    c = 2.5*a43+x**(10/3)/x**2
    ratio = math.sqrt(1+beta_s*c)                     # I_tot / I_jet
    if imode == "jet":                                # the 10 MA cap read as the jet current; plasma current on top
        I_jet, I_tot = I_tot, I_tot*ratio
    else:
        I_jet = I_tot/ratio
    # burn-weighted (n^2 2 pi r) harmonic mean of the enclosed current, for the drift speed of the burning plasma
    xs = np.geomspace(1., 1/x, 4001)
    wgt = xs**(-17/3)
    ienc = np.sqrt(1+beta_s*2.5*(1-xs**(-4/3)))
    I_burn = I_jet*np.trapezoid(wgt, xs)/np.trapezoid(wgt/ienc, xs)
    Bs = MU0*I_jet/(2*math.pi*rj)
    pj = beta_s*Bs*Bs/(2*MU0)
    return dict(I_jet=I_jet, I_total=I_tot, I_burn=float(I_burn), I_plasma=I_tot-I_jet, B_s=Bs, p_j=pj, int_p=2*math.pi*rj*rj*.75*a43,
                int_p2=2*math.pi*rj*rj*(3/14)*a143, surface_p=pj+Bs*Bs/(2*MU0))


def b8_run(cfg, nt=4000):
    I, rj, L, tk0, bs, mode, idrift = (cfg[k] for k in ("I", "rj", "L", "T0", "beta_s", "mode", "idrift"))
    hc = hard_core(I, rj, bs, imode=cfg.get("imode", "total"))
    pj = hc["p_j"]
    nj = pj/(2*tk0*KEV)
    W0 = 1.5*pj*hc["int_p"]*L                       # J
    Id = {"jet": hc["I_jet"], "total": hc["I_total"], "burn": hc["I_burn"]}[idrift]
    c = 2*math.pi*tk0*KEV/(QE*MU0*Id)               # drift speed per unit w at T0
    t_end = 3*L/(c*2)
    ts = np.linspace(0, t_end, nt+1)
    dt = ts[1]
    shift = np.zeros_like(WQ)                       # per class displacement / L (collisionless)
    h = 1.                                          # common energy scale (heating/cooling)
    mshift = 0.                                     # collisional: mean displacement / L
    se_col = 1.                                     # collisional: energy fraction left (2.5 T per leaving ion)
    Edrift = 0.
    Y = Ebr = Econd = Eaesc = Eadep = 0.
    fdep_a, tse = alpha_dep(L, Id, nj, tk0)
    N0 = nj*hc["int_p"]*L                           # ions (weighted by n ~ p)
    burn = 0.
    rows_t = []
    for i in range(nt):
        if mode == "collisionless":
            surv = np.clip(1-shift, 0, 1)
            S_N = float(np.sum(WQ*surv))
            S_E = float(np.sum(WQ*(EPERP+EPAR)*surv))/1.5
        else:
            S_N = max(0., 1-mshift)
            S_E = se_col
        if S_N < 1e-6 or S_E < 1e-6:
            break
        teff = tk0*h*(S_E/S_N)
        frac_fuel = 1-burn
        n_scale = S_N*frac_fuel
        pf = (nj*n_scale/2)**2*sv1(teff)*EF*hc["int_p2"]*L   # profile: n ~ p, n^2 ~ p^2 integral
        pa = ALPHA*pf
        pbr = CBR*(nj*S_N)**2*math.sqrt(teff)*hc["int_p2"]*L
        li, le = lc.logs(nj*S_N, teff)
        chi = float(d.chi(nj*S_N, hc["B_s"], float(li), float(le), teff))
        pcond = 2*math.pi*rj*L*nj*S_N*teff*KEV*chi/(rj*cfg["LT"])
        dep = fdep_a*pa
        Wnow = W0*h*S_E
        dW = (dep-pbr-pcond)*dt
        Y += pf*dt
        Ebr += pbr*dt
        Econd += pcond*dt
        Eadep += dep*dt
        Eaesc += (pa-dep)*dt
        burn += 2*(nj*n_scale/2)**2*sv1(teff)*hc["int_p2"]*L*dt/(N0*max(S_N, 1e-30))
        h = max(h*(1+dW/max(Wnow, 1e-30)), 1e-6)
        if mode == "collisionless":
            shift = shift+c*h*WDRIFT*dt/L
            S_E2 = float(np.sum(WQ*(EPERP+EPAR)*np.clip(1-shift, 0, 1)))/1.5
        else:
            step = min(c*h*(S_E/S_N)*2*dt/L, S_N)
            mshift += step
            S_E2 = max(S_E-(5/3)*(S_E/S_N)*step, 0.)   # 2.5 T per leaving ion against 1.5 T mean
            se_col = S_E2
        Edrift += W0*h*(S_E-S_E2)
        if i % 50 == 0:
            rows_t.append((ts[i], S_N, teff))
    # drift energy lost through the ends: W0 + deposited - radiated - conducted - remaining
    S_E = S_E2 if "S_E2" in dir() else S_E
    W_end_state = W0*h*S_E
    E_drift = Edrift
    # jet: skin and resistive heat, surface temperature
    j = LI_JET
    tp = ts[min(i, nt)]
    t_pulse = cfg.get("t_pulse") or L/(2*c*2)       # mean drift-out time of the thermal population
    delta = math.sqrt(2*j["eta"]*t_pulse/MU0)
    E_jet = hc["I_jet"]**2*L/(2*math.pi*rj)*math.sqrt(2*j["eta"]*MU0*t_pulse) if delta < rj else \
        hc["I_jet"]**2*j["eta"]/(math.pi*rj*rj)*L*t_pulse
    dT_ohm = hc["B_s"]**2/(2*MU0*j["rho"]*j["cp"])
    view = math.asin(min(1., rj/(rj*1.3)))/math.pi    # emission weighted near the jet (r ~ 1.3 r_j for n^2 ~ r^-20/3)
    q_surf = (Econd+view*Ebr)/(2*math.pi*rj*L)/max(tp, 1e-12)
    dT_flux = 2*q_surf*math.sqrt(tp/(math.pi*j["k"]*j["rho"]*j["cp"]))
    T_surf = j["T0"]+dT_ohm+dT_flux
    Tb = boil_T(hc["surface_p"])
    WB = MU0*hc["I_total"]**2/(4*math.pi)*math.log(1./rj)*L
    res = dict(cfg, **{k: v for k, v in hc.items()}, n_j=nj, W0=W0, Y=Y, Y_over_stored=Y/W0, Y_over_stored_jet=Y/(W0+E_jet),
               Y_over_all=Y/(W0+E_jet+WB), E_jet=E_jet, W_B=WB, skin_m=delta, E_brems=Ebr, E_cond=Econd, E_drift=E_drift,
               E_alpha_dep=Eadep, E_alpha_esc=Eaesc, f_alpha_dep=fdep_a, tau_se=tse, v_d_thermal=2*c, burnup=burn,
               t_run=tp, dT_ohm=dT_ohm, dT_flux=dT_flux, T_surface=T_surf, T_boil=Tb, history=rows_t[::4],
               closure=abs(W0+Eadep-Ebr-Econd-E_drift-W_end_state)/W0)
    res["passes"] = bool(res["Y_over_stored"] >= 2 and T_surf < Tb and I <= 10e6*1.0001)
    res["closure_note"] = "drift energy ledger explicit"
    return res


def b8_seat():
    """The seat's own flat annulus 0.1-0.245 m at 5e22, 10 keV, 40 m: the current that holds it."""
    p = 2*5e22*10*KEV
    rj, ro = .1, .245
    Bj = MU0*10e6/(2*math.pi*rj)
    # sharp-edged flat annulus: inside the plasma B^2 = Bj^2 - 2 mu0 p at r_j; r^2 B^2 const in a current-free flat region
    inside = Bj*Bj-2*MU0*p
    Bo_in2 = max(inside, 0.)*(rj/ro)**2
    Bo = math.sqrt(Bo_in2+2*MU0*p)
    W = 1.5*p*math.pi*(ro*ro-rj*rj)*40
    return dict(p_Pa=p, B_jet_surface=Bj, beta_at_jet=2*MU0*p/Bj**2, B_inside_sq=inside, B_outer=Bo,
                I_total_needed=2*math.pi*ro*Bo/MU0, W_GJ=W/1e9, Q_fill_4ms=t240.burn(5e22, 10., 20., 4e-3)["Q_fill"])


def p17_block():
    rows = []
    for im, rj, L, tk, bs, mode in product(("total", "jet"), (.03, .05, .1), (40., 80., 160.), (10., 15.), (.5, 1.),
                                           ("collisionless", "collisional")):
        rows.append(b8_run(dict(I=10e6, rj=rj, L=L, T0=tk, beta_s=bs, mode=mode, idrift="burn", LT=1., imode=im)))
    var = {}
    out = {}
    for im in ("total", "jet"):
        sub = [r for r in rows if r["imode"] == im]
        best = sorted(sub, key=lambda r: -r["Y_over_stored"])[0]
        base = {k: best[k] for k in ("I", "rj", "L", "T0", "beta_s", "mode", "idrift", "LT", "imode")}
        var[f"{im}_best_idrift_jet"] = b8_run(dict(base, idrift="jet"))
        var[f"{im}_best_idrift_total"] = b8_run(dict(base, idrift="total"))
        var[f"{im}_best_LT0.1"] = b8_run(dict(base, LT=.1))
        cool = [r for r in sub if r["T_surface"] < r["T_boil"]]
        out[im] = dict(passes=sum(r["passes"] for r in sub), best=best, best_Y_over_stored=best["Y_over_stored"],
                       best_cool=max([r["Y_over_stored"] for r in cool], default=0.),
                       best_collisionless=max(r["Y_over_stored"] for r in sub if r["mode"] == "collisionless"))
    best = out["total"]["best"]
    base = {k: best[k] for k in ("I", "rj", "L", "T0", "beta_s", "mode", "idrift", "LT", "imode")}
    g = dict(nt_halving=abs(b8_run(base, nt=8000)["Y_over_stored"]/best["Y_over_stored"]-1),
             closure_max=max(r["closure"] for r in rows))
    # drift distribution check at fixed T: S(t) small-t slope equals the mean drift
    sm = float(np.sum(WQ*WDRIFT))
    g["mean_w"] = sm
    return dict(rows=rows, variants=var, gates=g, seat=b8_seat(), readings=out, passes=sum(r["passes"] for r in rows))


# ================================================================== P.10 A6 RFP and C6 spheromak

def bfm_ratio(mua=3.2):
    """Bessel-function-model RFP: <B^2>/B_theta(a)^2 and Theta, F."""
    r = np.linspace(0, mua, 20001)
    avg = 2/mua**2*np.trapezoid((j0(r)**2+j1(r)**2)*r, r)
    return dict(mua=mua, Theta=mua/2, F=float(j0(mua)*mua/(2*j1(mua))), B2_over_Btheta2=float(avg/j1(mua)**2),
                B2_over_Baxis2=float(avg))


def a6_cycle(tauE, beta, bdef, eta, fdep=1., ash_max=.05, n0=1e21, tk=15., ohm=True, t_max=5., a=.5, mua=3.2):
    """Fixed T; fuel burns into ash (tau_p infinite); heater replaces losses beyond alpha and ohmic.
    Returns the best dump time (ash <= ash_max) and Q_cycle there."""
    p0 = 2*n0*tk*KEV
    W0 = 1.5*p0
    rb = bfm_ratio(mua)["B2_over_Btheta2"]
    WB = p0/beta*(1 if bdef == "tot" else rb)        # field energy per m^3
    # ohmic: Spitzer at tk, current density B_theta/(mu0 a) for the RFP edge field
    Bth = math.sqrt(2*MU0*p0/beta) if bdef == "theta" else math.sqrt(2*MU0*p0/beta/rb)
    eta_sp = 5.2e-5*17/(tk*1e3)**1.5
    pohm = eta_sp*(2*Bth/(MU0*a))**2 if ohm else 0.   # mean J = I/(pi a^2) = 2 B_theta/(mu0 a)

    def rhs(_, y):
        n, na = y[0], y[1]
        ne = n+2*na
        r = (n/2)**2*sv1(tk)
        w = 1.5*(ne+n+na)*tk*KEV
        pbr = CBR*ne*(n+4*na)*math.sqrt(tk)
        ploss = w/tauE+pbr
        dep = fdep*ALPHA*EF*r
        heat = max(ploss-dep, pohm)
        return [-2*r, r, r*EF, heat]
    ts = np.linspace(0, t_max, 2001)
    s = solve_ivp(rhs, (0, t_max), [n0, 0, 0, 0], t_eval=ts, method="DOP853", rtol=1e-10, atol=[1e6, 1e6, 1e-3, 1e-3])
    n, na, Y, H = s.y
    ash = na/(n+2*na)
    Q = Y/(W0+(1-eta)*WB+H)
    ok = ash <= ash_max
    i = int(np.argmax(np.where(ok, Q, -1)))
    return dict(Q=float(Q[i]), t_dump=float(ts[i]), ash=float(ash[i]), burn=float(1-n[i]/n0), WB_over_W=WB/W0,
                Q_inf_bound=float(np.max(np.where(ok, Y/(W0+(1-eta)*WB), -1))), field_T=math.sqrt(2*MU0*WB),
                B_theta_a=Bth, P_ohm=pohm)


def a6_tau_required(beta, bdef, eta, fdep=1., ash_max=.05, mua=3.2):
    hi = a6_cycle(1e6, beta, bdef, eta, fdep, ash_max, mua=mua)
    if hi["Q"] < 10:
        return None, hi
    f = lambda lt: a6_cycle(math.exp(lt), beta, bdef, eta, fdep, ash_max, mua=mua)["Q"]-10  # noqa: E731
    lt = brentq(f, math.log(1e-3), math.log(1e6), xtol=1e-6)
    return math.exp(lt), a6_cycle(math.exp(lt), beta, bdef, eta, fdep, ash_max, mua=mua)


def taylor():
    """Cylindrical Taylor state in R = 1.4, L = 2.1 (Bessel eigenmode); B normalised to the max |B| on the wall."""
    R, Lc = 1.4, 2.1
    kr, kz = jn_zeros(1, 1)[0]/R, math.pi/Lc
    lam2 = kr*kr+kz*kz
    J0z = float(j0(jn_zeros(1, 1)[0]))
    B2 = lam2*J0z**2                                    # <B^2> for B0 = 1
    xs = np.linspace(0, jn_zeros(1, 1)[0], 20001)
    edge = max(kr*abs(J0z), kz*float(np.max(np.abs(j1(xs)))))
    peak = kr
    return dict(kr=kr, kz=kz, B2_over_Bedge2=B2/edge**2, Bpeak_over_Bedge=peak/edge, V=math.pi*R*R*Lc, R=R, L=Lc)


def c6_first(Bedge=12., beta=.08, t_max=30., eta_gun=.4):
    ty = taylor()
    B2 = ty["B2_over_Bedge2"]*Bedge**2
    Wm = B2/(2*MU0)*ty["V"]
    named = {}
    n, tk = 1.2e21, 15.
    named["beta_vol"] = 2*n*tk*KEV/(B2/(2*MU0))
    named["W_mag_GJ"] = Wm/1e9
    named["seat_U_mag_GJ"] = .5
    for lab, F in (("15pct", .15), ("25pct", .25)):
        Y = n*ty["V"]*F*EF/2
        named[f"W_over_Y_{lab}"] = Wm/Y
    for t in (10., 30.):
        F = burn_frac(n*t*sv1(tk)/2)
        named[f"W_over_Y_flat_{t:g}s"] = Wm/(n*ty["V"]*F*EF/2)
    # revived bound: at the named field and geometry, beta <= 0.08, T free, flat burn without loss for t <= t_max
    def ratio(tk):
        n = beta*B2/(4*MU0*tk*KEV)
        F = burn_frac(n*t_max*sv1(tk)/2)
        return Wm/(n*ty["V"]*F*EF/2)
    ts = np.linspace(2., 40., 381)
    rs = np.array([ratio(t) for t in ts])
    i = int(np.argmin(rs))
    best = dict(T_keV=float(ts[i]), W_over_Y=float(rs[i]), n=beta*B2/(4*MU0*ts[i]*KEV))
    window = [float(t) for t, r in zip(ts, rs) if r <= .04]
    # any field: Y/W_mag = F EF beta / (4 T) with F < 1
    sup = dict(F_needed_15keV=.04**-1*4*15*KEV/(beta*EF), T_max_any_F1=beta*EF/(4*25*KEV))
    return dict(taylor=ty, B2=B2, named=named, revived=best, window_T_keV=[min(window), max(window)] if window else None,
                any_field=sup, named_pass=bool(named["W_over_Y_25pct"] <= .04), revived_pass=bool(best["W_over_Y"] <= .04),
                eta_gun=eta_gun)


def c6_full(tk, Bedge=12., beta=.08, chi=2., t_max=30., eta_gun=.4, fdep=1.):
    """0-D quiescent decay: flat n, T held by the heater if alpha cannot; conduction tau from the Taylor box modes."""
    ty = taylor()
    B2 = ty["B2_over_Bedge2"]*Bedge**2
    n0 = beta*B2/(4*MU0*tk*KEV)
    V = ty["V"]
    Wm = B2/(2*MU0)*V
    rate = chi*((2.4048/ty["R"])**2+(math.pi/ty["L"])**2)
    W0 = 3*n0*tk*KEV

    def rhs(_, y):
        n, na = y[0], y[1]
        ne = n+2*na
        r = (n/2)**2*sv1(tk)
        w = 1.5*(ne+n+na)*tk*KEV
        loss = w*rate+CBR*ne*(n+4*na)*math.sqrt(tk)
        return [-2*r, r, r*EF*V, max(loss-fdep*ALPHA*EF*r, 0.)*V]
    ts = np.linspace(0, t_max, 3001)
    s = solve_ivp(rhs, (0, t_max), [n0, 0, 0, 0], t_eval=ts, method="DOP853", rtol=1e-10, atol=[1e6, 1e6, 1, 1])
    Q = s.y[2]/(Wm/eta_gun+W0*V+s.y[3])
    i = int(np.argmax(Q))
    tilt_d = {m: 10*LIQ[m]/(MU0*ty["R"]) for m in LIQ}
    return dict(T_keV=tk, n=n0, tau_E=1/rate, Q_cycle=float(Q[i]), t_best=float(ts[i]), W_mag_GJ=Wm/1e9,
                ignition_ratio=float(ALPHA*EF*(n0/2)**2*sv1(tk)/(3*n0*tk*KEV*rate+CBR*n0*n0*math.sqrt(tk))),
                wall_thickness_for_10s_tilt_m=tilt_d)


LIQ = {"Li": 2.4e-7, "PbLi": 1.2e-6}


def p10_block():
    bf = bfm_ratio()
    a6 = {}
    for bdef, eta, fdep in product(("tot", "theta"), (.9, 0.), (1., .7)):
        tau, best = a6_tau_required(.15, bdef, eta, fdep)
        a6[f"{bdef}_eta{eta:g}_fdep{fdep:g}"] = dict(tau_required=tau, at=best)
    for mua in (2.55,):
        for eta in (.9,):
            tau, best = a6_tau_required(.15, "theta", eta, 1., mua=mua)
            a6[f"theta_mua{mua:g}_eta{eta:g}_fdep1"] = dict(tau_required=tau, at=best, bfm=bfm_ratio(mua))
    seat_check = a6_cycle(.23, .15, "tot", .9)
    ref = a6["tot_eta0.9_fdep1"]
    a6_pass = bool(ref["tau_required"] is not None and ref["tau_required"] <= .25 and ref["at"]["ash"] <= .05)
    first = c6_first()
    full = None
    if first["revived_pass"]:
        full = [c6_full(t) for t in (6., 8., 10., 12., 15.)]
    ty = taylor()
    lam2 = ty["kr"]**2+ty["kz"]**2
    x11 = jn_zeros(1, 1)[0]
    rr = np.linspace(0, ty["R"], 200001)
    xr = ty["kr"]*rr
    num = 2/ty["R"]**2*np.trapezoid(rr*(ty["kz"]**2*j1(xr)**2+ty["kr"]**2*j0(xr)**2+lam2*j1(xr)**2)/2, rr)
    g = dict(bfm_identity=bf, taylor_B2_quadrature=abs(num/(lam2*float(j0(x11))**2)-1))
    t1 = a6_cycle(.3, .15, "tot", .9)
    t2 = a6_cycle(.3, .15, "tot", .9, t_max=2.5)
    g["a6_grid"] = abs(t1["Q"]/t2["Q"]-1)
    return dict(A6=a6, A6_seat_tau_023=seat_check, A6_pass=a6_pass, C6_first=first, C6_full=full,
                C6_pass=bool(full is not None and any(r["Q_cycle"] >= 10 for r in full)), gates=g)


# ================================================================== P.21 D4 spin through a liner implosion (surrogate)

def traj(c, t):
    """LABELLED SURROGATE trajectory, built from published scalars only (Slutz et al. 2010 abstract, OSTI 21371208;
    SAND2009-5351C slides 7-12; AMPS 2025 Fig. 6): preheat stage at R0, B0, T_ph, rho0 for t_b, then a
    quadratic-in-time radial convergence to R0/CR over t_c with T rising as a power of the convergence fitted to
    T_stag, flux kept as phi_s^(tau) (Nernst loss), then a stagnation dwell t_s at constant state."""
    tb, tcmp, tst = c["t_b"], c["t_c"], c["t_s"]
    if t <= tb:
        return dict(phase="preheat", R=1., B=c["B0"], T=c["T_ph"], rho=c["rho0"], L=c["L_blast"])
    if t <= tb+tcmp:
        tau = (t-tb)/tcmp
        R = 1-(1-1/c["CR"])*tau*tau
        expo = math.log(c["T_stag"]/c["T_ph"])/math.log(c["CR"])
        Lc = c["L_coil"] if c["Lmode"] == "coil" else c["L_blast"]*R
        return dict(phase="compress", R=R, B=c["B0"]*c["phi_s"]**tau/R**2, T=c["T_ph"]*R**-expo, rho=c["rho0"]/R**2, L=Lc)
    return dict(phase="stagnation", R=1/c["CR"], B=c["B0"]*c["phi_s"]*c["CR"]**2, T=c["T_stag"], rho=c["rho0"]*c["CR"]**2,
                L=c["L_helix"])


def spin_rates(st, sp):
    m, gam = (MD, GAMMA_D) if sp == "D" else (MT, GAMMA_T)
    n = st["rho"]/MI
    tk = st["T"]
    li, _ = lc.logs(n, tk)
    nu = 1/d.tau_i(n, float(li), tk*KEV)*math.sqrt(MI/m)
    Om = QE*st["B"]/m
    ws = gam*st["B"]
    rho = math.sqrt(2*tk*KEV/m)/Om
    delta = rho/st["L"]
    g142 = nu*float(loss338(delta, sp))
    vth2 = tk*KEV/m
    Deff = vth2/nu/(1+(Om/nu)**2)
    gcol = Deff/st["L"]**2/(1+(ws/nu)**2)
    return dict(nu=nu, Om_tau=Om/nu, delta=delta, g142=g142, gcol=gcol, g_best=g142 if Om/nu >= 1 else gcol,
                g_max=max(g142, gcol))


def d4_run(c, npts=6000):
    T_total = c["t_b"]+c["t_c"]+c["t_s"]
    ts = np.linspace(0, T_total, npts+1)
    dt = ts[1]
    acc = {r: {"D": 0., "T": 0.} for r in ("g142", "gcol", "g_best", "g_max")}
    acc_nb = {r: {"D": 0., "T": 0.} for r in ("g142", "gcol", "g_best", "g_max")}   # without the blast stage
    stag = {r: [] for r in acc}
    stag_nb = {r: [] for r in acc}
    ph = {}
    for t in .5*(ts[1:]+ts[:-1]):
        st = traj(c, t)
        for sp in "DT":
            rr = spin_rates(st, sp)
            for r in acc:
                acc[r][sp] += rr[r]*dt
                if st["phase"] != "preheat":
                    acc_nb[r][sp] += rr[r]*dt
            ph.setdefault(st["phase"], {}).setdefault(sp, rr)
        if st["phase"] == "stagnation":
            for r in acc:
                stag[r].append(1+math.exp(-acc[r]["D"])*math.exp(-acc[r]["T"])/2)
                stag_nb[r].append(1+math.exp(-acc_nb[r]["D"])*math.exp(-acc_nb[r]["T"])/2)
    G = {r: float(np.mean(stag[r])) for r in acc}
    Gnb = {r: float(np.mean(stag_nb[r])) for r in acc}
    out = dict(c, G_blast=G, G_no_blast=Gnb, phase_rates={p: {sp: {k: float(v) for k, v in rr.items()} for sp, rr in x.items()}
                                                          for p, x in ph.items()})
    for fb in (.1, .3, 1.):
        out[f"G_mass_fb{fb:g}"] = {r: fb*G[r]+(1-fb)*Gnb[r] for r in acc}
    return out


D4_BASE = dict(B0=15., T_ph=.2, rho0=1., L_blast=.5e-3, t_b=8e-9, t_c=60e-9, t_s=2e-9, CR=25., phi_s=.4, T_stag=5.,
               L_coil=10e-3, L_helix=.5e-3, Lmode="coil")


def p21_block():
    rows = []
    for B0, Tph, rho0, Lb, tb in product((10., 15., 30.), (.2, .5), (1., 3.), (.5e-3, 1e-3), (8e-9, 30e-9)):
        c = dict(D4_BASE, B0=B0, T_ph=Tph, rho0=rho0, L_blast=Lb, t_b=tb)
        c["rho0"] = rho0                      # kg/m^3 (1 mg/cc = 1 kg/m^3)
        rows.append(d4_run(c))
    var = {"Lmode_blast": d4_run(dict(D4_BASE, Lmode="blast")), "phi1": d4_run(dict(D4_BASE, phi_s=1.)),
           "Tstag8": d4_run(dict(D4_BASE, T_stag=8.)), "CR20": d4_run(dict(D4_BASE, CR=20.))}
    g = dict(npts_halving=max(abs(d4_run(dict(D4_BASE), npts=12000)["G_blast"][r]/d4_run(dict(D4_BASE))["G_blast"][r]-1)
                              for r in ("g142", "gcol", "g_best")),
             small_delta_k=float(loss338(np.array([1e-3]))[0]/1e-6))
    gb = [r["G_blast"]["g_best"] for r in rows]
    g142 = [r["G_blast"]["g142"] for r in rows]
    return dict(rows=rows, variants=var, gates=g, G_best_range=[min(gb), max(gb)], G142_range=[min(g142), max(g142)],
                surrogate=True, gpu_triggered=bool(any(1.25 <= x <= 1.40 for x in gb)),
                verdict_rule="surrogate: can fail (G < 1.25), cannot pass")


# ================================================================== driver

BLOCKS = {"desk": desk, "p01c1": c1_block, "p01h1": h1_block, "p12": p12_block, "p17": p17_block, "p10": p10_block,
          "p21": p21_block}


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", default=",".join(BLOCKS))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    CACHE.mkdir(parents=True, exist_ok=True)
    for name in args.blocks.split(","):
        path = CACHE/f"{name}.json"
        if path.exists() and not args.force:
            print("cached", name, flush=True)
            continue
        if pause.requested():
            print("PAUSE before block", name, flush=True)
            sys.exit(3)
        t0 = time.time()
        res = BLOCKS[name]()
        res["cpu_s"] = time.time()-t0
        path.write_text(json.dumps(res, default=float))
        print("block", name, f"{res['cpu_s']:.1f} s", flush=True)
    print("done: blocks", args.blocks, flush=True)


if __name__ == "__main__":
    main()
