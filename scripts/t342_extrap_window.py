"""T-342. EXTRAP: is there any reactor window for a linear Z-pinch held by an external octupole? (Neon obscure-concept
entry 9; the lab's first 0-D ruler for the Z-pinch family, written to be reused.)

Stage 1, a 0-D window. Equimolar D-T, T_e = T_i = T, Z_eff = 1, ash removed, no synchrotron (no axial field; the
pinch field is not a confinement field for electrons' cyclotron emission in this ruler). Scan: pinch current
I = 0.5-20 MA, T = 5-30 keV, pinch radius a = 1 mm-0.5 m, length L free.

1. Bennett: mu0 I^2/(8 pi) = N k (T_e + T_i) gives the line density N. Profiles: flat (n = N/(pi a^2) inside a,
   current uniform) and Bennett (n = n0/(1 + r^2/a^2)^2, n0 = N/(pi a^2); integral of n^2 over the area is 1/3 of
   the flat value at the same a; current follows n).
2. Fusion power and bremsstrahlung per metre (rates from zero_d_advanced_fuels.state, Bosch-Hale and the Putvinski
   bremsstrahlung, scaled with n^2); length for 3 GW; Pease-Braginskii current from equal Spitzer ohmic heating and
   non-relativistic bremsstrahlung at Bennett equilibrium (temperature-independent).
3. Ends. tau_req for Q = 10 from the lab's power balance (t221_deposition.invert form):
   tau = W' / (f_alpha P_alpha' + P_fus'/10 - P_brems'), f_alpha the confined alpha fraction (item 4).
   Two end-loss rulers, each with tau = L/(2 v): sonic, v = c_s = sqrt(k (T_e + T_i)/m_i); axial drift of the pinch,
   v = v_d = 2 k T/(e B_theta a), B_theta = mu0 I/(2 pi a) at the edge, so v_d = 4 pi k T/(e mu0 I), independent of a.
   Gate: v_d / v_th = 2 rho_i / a with v_th = sqrt(kT/m_i), rho_i = m_i v_th/(e B_theta). The length for Q = 10 on
   end loss alone is L = 2 v tau_req (steady). Pulsed flow-through: gain per pass G = P_fus' tau/W' with
   tau = L/(2 c_s); the length for G = 10 is reported.
4. Alphas. Canonical axial momentum p_z = m v_z + q A_z(r) is conserved in the azimuthal field. A 3.5 MeV alpha born
   at r0 with pitch cosine mu reaches r only if q [A_z(r0) - A_z(r)] <= m v (1 - mu); it is counted confined if it
   cannot reach the confinement radius r_c = b (the rod radius; optimistic, the octupole separatrix lies inside the
   rods). Confined fraction at r0 = min(1, X/2), X = q dA/(m v), mu uniform; births weighted by n^2. Axial drift range
   in slowing down: v_d,alpha = (4/3) E_alpha 2 pi/(q mu0 I) (isotropic grad-B plus curvature at the edge), times
   tau_se/2 (energy e-folding on electrons).
5. Rods at b = 2a, 3a, 5a: neutron wall load 0.8 P_fus'/(2 pi b) (line source at the rod distance); the pinch field at
   the rods mu0 I/(2 pi b). The papers' rod-current ratio, rod size and any ohmic/cryogenic rule are not available
   (Still Wanted 12-19), so the rod current is not set here.
6. Window: Q >= 10 on the end-loss ruler, alpha confinement >= 80%, rod wall load <= 3 MW/m^2 and L <= 1 km;
   otherwise the nearest miss (smallest product of the failure factors) and each factor there.

a/rho_i = e mu0 I/(2 pi sqrt(k T m_i)) depends on I and T only. It is reported because EXTRAP's stability claim (abstract
level, unverified) rests on few ion Larmor radii per pinch radius; no stability threshold is applied.

Modes (Rule W launcher, CPU): window.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import zero_d_advanced_fuels as zd  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

OUT = ROOT/"findings/t342_extrap_window.json"
BACKUP = MIRROR/"t342"
MU0, QE, KEV, AMU = zd.MU0, zd.E_CH, zd.KEV, 1.66053906660e-27
M_I = .5*(2.0136 + 3.0155)*AMU          # mean D-T ion mass
M_A, Q_A, E_A = 4.0015*AMU, 2*QE, 3.5*zd.MEV
P_TARGET, L_MAX, WALL_MAX, FA_MIN, Q_TARGET = 3e9, 1e3, 3e6, .8, 10.
I_SCAN = np.geomspace(.5e6, 20e6, 17)
T_SCAN = (5., 7.5, 10., 12.5, 15., 20., 25., 30.)
A_SCAN = np.geomspace(1e-3, .5, 28)
B_OVER_A = (2., 3., 5.)
PROFILES = {"flat": 1., "bennett": 1/3}
_GL = np.polynomial.legendre.leggauss(96)


def bennett_N(I, T):
    """Line density [m^-1] from mu0 I^2/(8 pi) = N k (T_e + T_i), T_e = T_i = T [keV]."""
    return MU0*I*I/(8*math.pi*2*T*KEV)


_RATES = {}


def rates(T):
    """Per-n_e^2 powers [W m^3] and per-n_e energy [J] of equimolar D-T at T_e = T_i = T (zero_d.state)."""
    if T not in _RATES:
        n = 1e20
        st = zd.state(zd.Params(fuel="DT", T_i=T, T_e=T, density_mode="ne", n_fixed=n, R_w=1., f_imp=0., k_ash=0.))
        _RATES[T] = dict(fus=st["P_fus"]/n**2, alpha=st["P_ch"]/n**2, neutron=st["P_n"]/n**2,
                         brems=st["P_B"]/n**2, W=st["W"]/n, sync=st["P_S"])
    return _RATES[T]


def pease_braginskii(lnL=15.):
    """I_PB [A]: Spitzer ohmic = non-relativistic bremsstrahlung (5.34e-37 Z n^2 sqrt(T)) at Bennett, Z = 1.
    eta = 5.2e-5 lnL / T_eV^1.5 Ohm m. Temperature drops out."""
    eta0 = 5.2e-5/1e3**1.5
    return math.sqrt(256*math.pi**2*KEV**2*eta0*lnL/(5.34e-37*MU0**2))


def speeds(I, T):
    c_s = math.sqrt(2*T*KEV/M_I)
    v_d = 4*math.pi*T*KEV/(QE*MU0*I)
    v_th = math.sqrt(T*KEV/M_I)
    a_over_rho = QE*MU0*I/(2*math.pi*math.sqrt(T*KEV*M_I))
    return dict(c_s=c_s, v_d=v_d, v_th=v_th, a_over_rho_i=a_over_rho)


def drift_gate(I, T, a):
    """v_d / v_th against 2 rho_i / a, with B_theta at the edge (independent derivation)."""
    B = MU0*I/(2*math.pi*a)
    v_th = math.sqrt(T*KEV/M_I)
    rho = M_I*v_th/(QE*B)
    v_d = 2*T*KEV/(QE*B*a)
    return dict(ratio=v_d/v_th, two_rho_over_a=2*rho/a, rel=abs(v_d/v_th/(2*rho/a) - 1))


def alpha_confined(I, b_over_a, profile):
    """Fraction of 3.5 MeV alpha births (weighted by n^2) that cannot reach r_c = b (canonical-momentum bound)."""
    p_over_q = math.sqrt(2*M_A*E_A)/Q_A
    k = MU0*I/(4*math.pi)/p_over_q
    x, w = _GL
    if profile == "flat":
        s = .5*(x + 1)                    # s = r0^2/a^2, uniform in area on [0, 1]
        X = k*((1 - s) + 2*math.log(b_over_a))
        wt = .5*w
    else:
        smax = b_over_a**2                 # births inside b; weight (1 + s)^-4 ds
        s = .5*(x + 1)*smax
        X = k*np.log((smax + 1)/(s + 1))
        wt = .5*smax*w*(1 + s)**-4
    f = np.minimum(1., X/2)
    return float(np.sum(wt*f)/np.sum(wt))


def alpha_current(target, b_over_a, profile):
    from scipy.optimize import brentq
    return brentq(lambda I: alpha_confined(I, b_over_a, profile) - target, 1e3, 1e9, rtol=1e-10)


def point(I, T, a, profile, b_over_a):
    """All per-metre quantities and the end-loss lengths at one (I, T, a)."""
    r = rates(T)
    N = bennett_N(I, T)
    n = N/(math.pi*a*a)                   # flat density, or Bennett n0
    g = PROFILES[profile]
    area = math.pi*a*a
    Pf = r["fus"]*n*n*area*g
    Pa = r["alpha"]*n*n*area*g
    Pn = r["neutron"]*n*n*area*g
    Pb = r["brems"]*n*n*area*g
    W = r["W"]*n*area                     # = 3 N k T for both profiles
    fa = alpha_confined(I, b_over_a, profile)
    den = fa*Pa + Pf/Q_TARGET - Pb
    tau = W/den if den > 0 else math.inf
    sp = speeds(I, T)
    b = b_over_a*a
    lnL = zd.coulomb_log_e(n, T)
    tse = zd.tau_se_s(4.0015, 2., T, n)
    v_da = (4/3)*E_A*2*math.pi/(Q_A*MU0*I)
    out = dict(I_A=I, T_keV=T, a_m=a, profile=profile, b_over_a=b_over_a, N_per_m=N, n_m3=n, P_fus_W_per_m=Pf,
               P_brems_W_per_m=Pb, W_J_per_m=W, L_3GW_m=P_TARGET/Pf, f_alpha=fa, tau_Q10_s=tau,
               L_Q10_sonic_m=2*sp["c_s"]*tau, L_Q10_drift_m=2*sp["v_d"]*tau,
               L_gain10_pass_m=2*sp["c_s"]*Q_TARGET*W/Pf, wall_W_m2=Pn/(2*math.pi*b), B_at_rod_T=MU0*I/(2*math.pi*b),
               B_edge_T=MU0*I/(2*math.pi*a), a_over_rho_i=sp["a_over_rho_i"], v_d_m_s=sp["v_d"], c_s_m_s=sp["c_s"],
               I_over_IPB=I/pease_braginskii(lnL), lnL=lnL, alpha_drift_range_m=v_da*tse/2, tau_se_alpha_s=tse)
    return out


def factors(p, ruler):
    L = p[f"L_Q10_{ruler}_m"]
    f = dict(end_loss=max(1., L/L_MAX) if math.isfinite(L) else math.inf,
             alpha=max(1., FA_MIN/p["f_alpha"]) if p["f_alpha"] > 0 else math.inf,
             wall=max(1., p["wall_W_m2"]/WALL_MAX))
    f["product"] = f["end_loss"]*f["alpha"]*f["wall"]
    return f


def scan():
    best, window, summary = {}, [], []
    for prof in PROFILES:
        for ba in B_OVER_A:
            for ruler in ("drift", "sonic"):
                key = f"{prof}_b{ba:g}a_{ruler}"
                bp = None
                for I in I_SCAN:
                    for T in T_SCAN:
                        for a in A_SCAN:
                            p = point(I, T, a, prof, ba)
                            f = factors(p, ruler)
                            if f["product"] == 1.:
                                window.append(dict(case=key, **p))
                            if bp is None or f["product"] < bp[1]["product"]:
                                bp = (p, f)
                best[key] = dict(point=bp[0], factors=bp[1])
                summary.append(dict(case=key, **{k: bp[1][k] for k in ("end_loss", "alpha", "wall", "product")},
                                    I_MA=bp[0]["I_A"]/1e6, T_keV=bp[0]["T_keV"], a_m=bp[0]["a_m"],
                                    L_m=bp[0][f"L_Q10_{ruler}_m"], f_alpha=bp[0]["f_alpha"],
                                    wall_MW_m2=bp[0]["wall_W_m2"]/1e6, a_over_rho_i=bp[0]["a_over_rho_i"]))
    return best, window, summary


def gates():
    g = {}
    # Bennett against FuZE (Zhang et al. 2019 p. 1-2): 200 kA, T_i 1-2 keV, radius 0.3 cm, peak n 1.1e23 m^-3
    N = MU0*(200e3)**2/(8*math.pi*3.*KEV)      # T_e + T_i = 3 keV
    g["bennett_fuze"] = dict(N_per_m=N, n_flat_m3=N/(math.pi*.003**2), measured_peak_m3=1.1e23,
                             ratio=N/(math.pi*.003**2)/1.1e23)
    g["bennett_fuze"]["passed"] = bool(1/3 <= g["bennett_fuze"]["ratio"] <= 3)
    d = [drift_gate(I, T, a) for I in (1e6, 1e7) for T in (5., 30.) for a in (1e-3, .5)]
    g["drift_vs_rho"] = dict(max_rel=max(x["rel"] for x in d), passed=bool(max(x["rel"] for x in d) < 1e-12))
    ipb = pease_braginskii(15.)
    g["pease_braginskii"] = dict(I_PB_A_lnL15=ipb, passed=bool(1.2e6 < ipb < 1.6e6))
    fa = [alpha_confined(I, 2., "flat") for I in np.geomspace(1e5, 1e9, 30)]
    g["alpha_monotone_to_1"] = dict(f_at_1GA=fa[-1], monotone=bool(all(np.diff(fa) >= -1e-15)),
                                    passed=bool(fa[-1] == 1. and all(np.diff(fa) >= -1e-15)))
    r = rates(10.)
    sv = zd.bosch_hale_sv("DT", 10.)*1e-6
    pf = .25*sv*17.589*zd.MEV                  # per n_e^2, equimolar
    g["fusion_rate_10keV"] = dict(state=r["fus"], hand=pf, rel=abs(r["fus"]/pf - 1), passed=bool(abs(r["fus"]/pf - 1) < 2e-3),
                                  sync_W_m3=r["sync"])
    g["passed"] = all(v["passed"] for v in g.values() if isinstance(v, dict))
    return g


def alpha_currents():
    return {f"{prof}_b{ba:g}a": dict(I_half_MA=alpha_current(.5, ba, prof)/1e6, I_80_MA=alpha_current(.8, ba, prof)/1e6)
            for prof in PROFILES for ba in B_OVER_A}


def sfs_comparison():
    """Shumlak et al. 2020 IAEA poster sample point: I = 2 MA, T = 32 keV, a = 120 um, L = 0.75 m, P_f 3.1 TW."""
    p = point(2e6, 32., 120e-6, "flat", 2.)
    pb = point(2e6, 32., 120e-6, "bennett", 2.)
    return dict(P_fus_flat_W=p["P_fus_W_per_m"]*.75, P_fus_bennett_W=pb["P_fus_W_per_m"]*.75, poster_W=3.1e12,
                n_flat_m3=p["n_m3"], a_over_rho_i=p["a_over_rho_i"])


def regimes():
    """Forecast check: the smallest failure factor of one condition over a radius band, alone and with the others met."""
    out = {}
    for prof in PROFILES:
        for ba in B_OVER_A:
            pts = [point(I, T, a, prof, ba) for I in I_SCAN for T in T_SCAN for a in A_SCAN]
            small = [p for p in pts if p["a_m"] <= .0100001]
            large = [p for p in pts if p["a_m"] >= .0995]
            r = dict(small_a_wall_min=min(p["wall_W_m2"] for p in small)/WALL_MAX,
                     small_a_wall_min_alpha80=min([p["wall_W_m2"] for p in small if p["f_alpha"] >= FA_MIN] or [math.inf])/WALL_MAX)
            for ruler in ("drift", "sonic"):
                r[f"large_a_end_min_{ruler}"] = min(p[f"L_Q10_{ruler}_m"] for p in large)/L_MAX
                ok = [p[f"L_Q10_{ruler}_m"] for p in large if p["f_alpha"] >= FA_MIN and p["wall_W_m2"] <= WALL_MAX]
                r[f"large_a_end_min_{ruler}_others_met"] = (min(ok) if ok else math.inf)/L_MAX
            out[f"{prof}_b{ba:g}a"] = r
    return out


def edge_check(T=7.5):
    """Drift ruler without the a <= 0.5 m cap: a set where the rod wall load equals 3 MW/m^2, for each I."""
    from scipy.optimize import brentq
    rows = []
    for prof in PROFILES:
        for ba in B_OVER_A:
            for I in I_SCAN:
                a = brentq(lambda x: point(I, T, x, prof, ba)["wall_W_m2"] - WALL_MAX, 1e-4, 100.)
                p = point(I, T, a, prof, ba)
                rows.append(dict(profile=prof, b_over_a=ba, I_MA=I/1e6, T_keV=T, a_m=a, f_alpha=p["f_alpha"],
                                 L_drift_over_1km=p["L_Q10_drift_m"]/L_MAX,
                                 alpha_range_over_L=p["alpha_drift_range_m"]/p["L_Q10_drift_m"]))
    return rows


def write(doc):
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    if digest((BACKUP/OUT.name).read_bytes()) != digest(data):
        raise ValueError("mirror readback")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("window",))
    ap.parse_args()
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    g = gates()
    print(json.dumps(g), flush=True)
    doc = dict(test="T-342", gates=g, I_PB_A=pease_braginskii(), alpha_currents=alpha_currents(),
               sfs_comparison=sfs_comparison(),
               rates_per_ne2={str(T): rates(T) for T in T_SCAN},
               grid=dict(I_A=I_SCAN, T_keV=T_SCAN, a_m=A_SCAN, b_over_a=B_OVER_A, profiles=list(PROFILES)),
               limits=dict(L_max_m=L_MAX, wall_max_W_m2=WALL_MAX, f_alpha_min=FA_MIN, Q=Q_TARGET))
    if not g["passed"]:
        doc["stopped"] = "gates failed"
        write(doc)
        return 1
    best, window, summary = scan()
    doc.update(nearest=best, window_points=window, window_count=len(window), summary=summary, regimes=regimes(), edge_check=edge_check())
    write(doc)
    print(json.dumps(dict(window_count=len(window), summary=summary, alpha=doc["alpha_currents"],
                          sfs=doc["sfs_comparison"], regimes=doc["regimes"])), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
