"""T-341 Stage 1: 0-D power gate for a plasma centre-post (screw-pinch column) through the Hill FRC.

Hill vortex (T-231 form): B_r = -B0 r z/c^2, B_z = B0 (2 r^2/a^2 + z^2/c^2 - 1), psi = B0 r^2 (h - 1)/2,
psi_null = -B0 a^2/8 at r = a/sqrt(2), h = r^2/a^2 + z^2/c^2.
  pressure  p = (B0^2/2mu0)(4/a^2 + 1/c^2) r^2 (1 - h);  <p> = (B0^2/2mu0)(16/35)(1 + a^2/4c^2)
  toroidal current  I_phi = (B0/mu0)(8c/3 + 2a^2/(3c))
Column: B_phi = mu0 I_e/(2 pi r) everywhere (kinematic), length 2c + 2 x 0.5 m.

Required I_e:
  (i)   the papers' design ratio I_ST/I_e (PROTO-SPHERA: 2-4, Alladio 2006 p. S614; 4, Alladio 2024 p. 5)
  (ii)  the papers' stability statement: vacuum toroidal beta beta_T0 = 2 mu0 <p>/B_T0^2, with B_T0 the column field
        on the geometric axis of the torus (here the null ring, r = a/sqrt 2), at or below 72-84% for I_ST/I_e = 4 and
        25-30% for I_ST/I_e = 0.5 (Alladio 2006 p. S622; 2024 p. 5: 28-29% at 0.5)
  (iii) safety factor q = 1, 2 on psi/psi_null = 0.5 by field-line integration
Column power: Spitzer parallel resistivity (NRL: eta_perp = 1.03e-4 Z lnL T_eV^-1.5 Ohm m, eta_par = eta_perp/1.96),
Z_eff = 1.2, lnL = 24 - ln(sqrt(n_cm3)/T_eV); density from pressure balance n (Te + Ti) = B0^2/2mu0 with the
Hill axial field (Te = Ti); bremsstrahlung 5.34e-37 Z_eff n^2 sqrt(T_keV) W/m^3; electrode power I_e V_fall.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
OUT = ROOT/"findings/t341_centre_post.json"
MIRROR = Path("<mirror>/t341")
MU0 = 4e-7*math.pi
KEV = 1.602176634e-16
ZEFF = 1.2
HOSTS = {"1m_3.5T": dict(B0=3.5, a=1., c=5., aux=103.57e6, label="1 m Hill, 3.5 T, E = 5, 1.036 GW (T-236)"),
         "3GW": dict(B0=3.5, a=1.425, c=7.125, aux=300e6, label="3 GW similarity state (T-330 §2), a = 1.425 m")}
RATIOS = (2., 3., 4.)
BETA_T0 = {"ratio4_hi": .84, "ratio4_lo": .72, "ratio0.5": .29}
RCOL = (.05, .1, .2)
TCOL = (.016, .036, .1, .3, 1., 10.)          # keV; .016-.036 PROTO-SPHERA prediction, .1-.3 Hsu & Tang
SUPPORTED_T = .3
VFALL = (20., 50., 77., 100., 170., 200.)     # 77 V sheath and 170-220 V total, Alladio 2006 pp. S619-S620
JE_DESIGN = .8e6                              # A/m^2, 80 A/cm^2 (Alladio 2006 p. S614)


def hill(r, z, B0, a, c):
    return -B0*r*z/c**2, B0*(2*r*r/a**2+z*z/c**2-1)


def i_phi(B0, a, c):
    return B0/MU0*(8*c/3+2*a*a/(3*c))


def p_mean(B0, a, c):
    return B0**2/(2*MU0)*(16/35)*(1+a*a/(4*c*c))


def q_field_line(B0, a, c, Ie, frac=.5, n=4000):
    """q = toroidal turns per poloidal turn on psi/psi_null = frac, RK4 along the poloidal arc length."""
    # outer midplane point: r^2 (1 - r^2/a^2) = frac a^2/4  ->  u = r^2/a^2 = (1 + sqrt(1 - frac))/2
    u = (1+math.sqrt(1-frac))/2
    r0 = a*math.sqrt(u)
    k = MU0*Ie/(2*math.pi)

    def f(y):
        r, z = y[0], y[1]
        br, bz = hill(r, z, B0, a, c)
        bp = math.hypot(br, bz)
        return np.array([br/bp, bz/bp, k/r/(r*bp)])
    # perimeter estimate for the step (ellipse-like contour)
    ri = a*math.sqrt((1-math.sqrt(1-frac))/2)
    zmax = c*math.sqrt(1-math.sqrt(frac))            # highest point, at r^2 = a^2 sqrt(frac)/2
    per = math.pi*(3*((r0-ri)/2+zmax)-math.sqrt((3*(r0-ri)/2+zmax)*((r0-ri)/2+3*zmax)))
    ds = per/n
    y = np.array([r0, 0., 0.])
    s = 0.
    started = False
    for _ in range(4*n):
        k1 = f(y); k2 = f(y+ds/2*k1); k3 = f(y+ds/2*k2); k4 = f(y+ds*k3)
        yn = y+ds/6*(k1+2*k2+2*k3+k4)
        if started and y[1]*yn[1] <= 0 and yn[0] > a/math.sqrt(2):
            t = y[1]/(y[1]-yn[1])
            phi = y[2]+t*(yn[2]-y[2])
            return phi/(2*math.pi), s+t*ds
        if abs(yn[1]) > 1e-9*c:
            started = True
        y = yn
        s += ds
    raise RuntimeError("field line did not close")


def coulomb_log(n, T_keV):
    return 24-math.log(math.sqrt(n*1e-6)/(T_keV*1e3))


def eta_par(n, T_keV):
    return 1.03e-4*ZEFF*coulomb_log(n, T_keV)/(T_keV*1e3)**1.5/1.96


def column(Ie, h, rc_frac, T, V):
    B0, a, c = h["B0"], h["a"], h["c"]
    rc = rc_frac*a
    L = 2*c+1.
    A = math.pi*rc*rc
    n = B0**2/(2*MU0)/(2*T*KEV)
    eta = eta_par(n, T)
    P_ohm = Ie**2*eta*L/A
    P_br = 5.34e-37*ZEFF*n*n*math.sqrt(T)*A*L
    P_el = Ie*V
    Bth = MU0*Ie/(2*math.pi*rc)
    return dict(n=n, lnL=coulomb_log(n, T), eta=eta, P_ohm=P_ohm, P_brems=P_br, P_el=P_el, P_total=P_ohm+P_br+P_el,
                P_total_forcefree=P_ohm+P_el,
                load_MA_m2=Ie/A/1e6, load_over_design=Ie/A/JE_DESIGN, B_theta_edge=Bth,
                q_column=4*math.pi**2*rc*rc*B0/(MU0*Ie*L) if Ie > 0 else math.inf)


def ie_max(h, rc_frac, T, V, budget, brems=True):
    B0, a, c = h["B0"], h["a"], h["c"]
    rc = rc_frac*a
    L = 2*c+1.
    A = math.pi*rc*rc
    n = B0**2/(2*MU0)/(2*T*KEV)
    R = eta_par(n, T)*L/A
    Pb = 5.34e-37*ZEFF*n*n*math.sqrt(T)*A*L if brems else 0.
    if Pb >= budget:
        return 0.
    return (-V+math.sqrt(V*V+4*R*(budget-Pb)))/(2*R)


def main():
    from opentrap.runctl import lower_priority
    lower_priority()
    res = dict(test="T-341", stage=1, status="PRELIMINARY", hosts={}, gates={})
    # gates: Hill form against the T-331 module, current and <p> by quadrature, q resolution and linearity
    sys.path.insert(0, str(HERE.parent))
    import t331_hill_spin as H
    rng = np.random.default_rng(0)
    x = rng.uniform([-1, -1, -5], [1, 1, 5], (2000, 3))
    r = np.hypot(x[:, 0], x[:, 1])
    br, bz = hill(r, x[:, 2], 3., 1., 5.)
    ref = H.bfield(x)
    res["gates"]["hill_vs_t331"] = float(max(np.abs(bz-ref[:, 2]).max(), np.abs(br*x[:, 0]/r-ref[:, 0]).max()))
    rr, zz = np.meshgrid(np.linspace(0, 1, 2001), np.linspace(-5, 5, 4001), indexing="ij")
    hh = rr**2+zz**2/25
    dA = (rr[1, 0]-rr[0, 0])*(zz[0, 1]-zz[0, 0])
    jphi = np.where(hh < 1, 3./MU0*(4+1/25)*rr, 0.)
    res["gates"]["I_phi_rel"] = float(jphi.sum()*dA/i_phi(3., 1., 5.)-1)
    pr = np.where(hh < 1, 9/(2*MU0)*(4+1/25)*rr**2*(1-hh), 0.)
    vol = 4*math.pi*1.*5./3
    res["gates"]["p_mean_rel"] = float((pr*2*math.pi*rr).sum()*dA/vol/p_mean(3., 1., 5.)-1)
    qa, _ = q_field_line(3.5, 1., 5., 1e6, n=4000)
    qb, _ = q_field_line(3.5, 1., 5., 1e6, n=8000)
    qc, _ = q_field_line(3.5, 1., 5., 2e6, n=8000)
    res["gates"]["q_resolution_rel"] = float(abs(qa/qb-1))
    res["gates"]["q_linear_rel"] = float(abs(qc/(2*qb)-1))
    res["gates"]["q_zero_current"] = q_field_line(3.5, 1., 5., 0., n=4000)[0]
    res["gates"]["ok"] = bool(res["gates"]["hill_vs_t331"] < 1e-12 and abs(res["gates"]["I_phi_rel"]) < 2e-3
                              and abs(res["gates"]["p_mean_rel"]) < 2e-3 and res["gates"]["q_resolution_rel"] < 1e-3
                              and res["gates"]["q_linear_rel"] < 1e-9 and res["gates"]["q_zero_current"] == 0)
    for key, h in HOSTS.items():
        B0, a, c = h["B0"], h["a"], h["c"]
        Iphi = i_phi(B0, a, c)
        pm = p_mean(B0, a, c)
        Rax = a/math.sqrt(2)
        q1MA = q_field_line(B0, a, c, 1e6, n=8000)[0]
        req = {}
        for rt in RATIOS:
            req[f"(i) ratio {rt:g}"] = Iphi/rt
        for k, b in BETA_T0.items():
            req[f"(ii) beta_T0 {k} ({b:g})"] = 2*math.pi*Rax*math.sqrt(2*MU0*pm/b)/MU0
        for qv in (1., 2.):
            req[f"(iii) q = {qv:g}"] = qv/q1MA*1e6
        budget = .3*h["aux"]
        rows = {}
        for name, Ie in req.items():
            best_sup, best_all = None, None
            grid = []
            for rc in RCOL:
                for T in TCOL:
                    for V in VFALL:
                        col = column(Ie, h, rc, T, V)
                        g = dict(rc_frac=rc, T_keV=T, V=V, **col, over_pass=col["P_total"]/budget)
                        grid.append(g)
                        if T <= SUPPORTED_T and (best_sup is None or g["P_total"] < best_sup["P_total"]):
                            best_sup = g
                        if best_all is None or g["P_total"] < best_all["P_total"]:
                            best_all = g
            paper = min((g for g in grid if g["V"] == 77. and g["T_keV"] <= SUPPORTED_T), key=lambda g: g["P_total"])
            ff = min((g for g in grid if g["T_keV"] <= SUPPORTED_T), key=lambda g: g["P_total_forcefree"])
            ff77 = min((g for g in grid if g["V"] == 77. and g["T_keV"] <= SUPPORTED_T), key=lambda g: g["P_total_forcefree"])
            rows[name] = dict(I_e_MA=Ie/1e6, q_at_half=q1MA*Ie/1e6, I_ST_over_I_e=Iphi/Ie, best_supported=best_sup,
                              best_any=best_all, best_paper_sheath=paper,
                              forcefree_best_supported=dict(ff, over_pass_ff=ff["P_total_forcefree"]/budget),
                              forcefree_paper_sheath=dict(ff77, over_pass_ff=ff77["P_total_forcefree"]/budget), grid=grid)
        fits = {}
        for T in TCOL:
            for V in VFALL:
                best = max(((ie_max(h, rc, T, V, budget), rc) for rc in RCOL))
                bff = max(((ie_max(h, rc, T, V, budget, brems=False), rc) for rc in RCOL))
                fits[f"T{T:g}_V{V:g}"] = dict(T_keV=T, V=V, I_e_MA=best[0]/1e6, rc_frac=best[1],
                                              ff_I_e_MA=bff[0]/1e6, ff_rc_frac=bff[1], ff_q_at_half=q1MA*bff[0]/1e6,
                                              q_at_half=q1MA*best[0]/1e6, I_ST_over_I_e=Iphi/max(best[0], 1e-9))
        res["hosts"][key] = dict(label=h["label"], B0=B0, a=a, c=c, column_length=2*c+1., aux_W=h["aux"],
                                 pass_mark_W=budget, I_phi_MA=Iphi/1e6, p_mean_Pa=pm, R_axis=Rax,
                                 q_per_MA_at_half=q1MA, required=rows, largest_fitting=fits)
    # stage-2 trigger: any rule (i) or (ii) row within a factor 3 of the pass mark at a supported temperature
    trig = min(r["best_supported"]["over_pass"] for h in res["hosts"].values() for k, r in h["required"].items()
               if k.startswith("(i)") or k.startswith("(ii)"))
    res["stage2_min_over_pass_supported"] = trig
    res["stage2_triggered"] = bool(trig <= 3)
    OUT.write_text(json.dumps(res, indent=1, default=float), encoding="utf8")
    MIRROR.mkdir(parents=True, exist_ok=True)
    (MIRROR/OUT.name).write_bytes(OUT.read_bytes())
    print(json.dumps(dict(gates=res["gates"], trigger=trig), indent=1))
    return 0 if res["gates"]["ok"] else 3


if __name__ == "__main__":
    sys.exit(main())
