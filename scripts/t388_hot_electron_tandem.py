# Requires Scheffel2025 paper text extraction (not distributed).
"""T-388 items 1, 4 and 5. Serial CPU under Rule W. SI except labelled archive interfaces.
Each stage has a separate control gate. A common failure blocks dependent stages.
The new results are conditional on the distributions in the frozen scope.
"""
import hashlib
import json
import math
from pathlib import Path
import sys
from time import process_time

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import t284_screen as plug  # noqa: E402
import t362_helium_debt as he  # noqa: E402
import t375_industry_audits as audit  # noqa: E402
import t376_helium_debt_checks as fv  # noqa: E402
from zero_d_advanced_fuels import bosch_hale_sv  # noqa: E402

PAPER = "notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt"
OUT = ROOT / "findings/t388_hot_electron_tandem.json"
K = (10, 100)
RM, X, Q, QC = 10., 5., 30., 340.
N, T, EF = 1e20, 20*plug.KEV, 17600*plug.KEV
CAP, U0 = .05, math.sqrt(1.5)
GRIDS = (256, 512, 1024)
SQPI = math.sqrt(math.pi)


def check(label, actual, expected, atol=0., rtol=1e-8):
    if not math.isfinite(actual) or not math.isclose(actual, expected, abs_tol=atol, rel_tol=rtol):
        raise ValueError(f"{label}: got {actual}, expected {expected}")


def score(low, high):
    """The frozen rule has a fourth, deliberately unlettered, small miss."""
    if not 0 <= low <= high:
        raise ValueError("invalid burden interval")
    if high <= 1:
        return "M"
    if low <= 1:
        return "D"
    return "O" if low >= 2 else "miss under 2"


def paper_control():
    p = audit.novatron()
    v = audit.vals(p["inputs"])
    for key, value in dict(R_M=RM, X25=2.5, dphi_Tic=X, Tc=20., Tec_eq_Tic=1.,
                           Q_target=Q, Q43_DT=QC, tau41=92., tau42=2200.).items():
        check(key, v[key], value)
    c = p["control"]
    for name, i, archived, digit, printed, precision in (
        ("Eq41_42", 0, 91.8, .1, 92, 1), ("Eq41_42", 1, 2236, 1, 2200, 100),
        ("Eq46", 0, 2.514, .001, 2.5, .1), ("Eq46", 1, 1.892, .001, 1.9, .1)
    ):
        y = c[name]["ours"][i]
        check(name+" (paper)", y, printed, precision/2)
        check(name+" (T-375)", y, archived, digit/2)
    for k, lam in zip(K, c["Eq46"]["ours"]):
        check("Eq 38", (lam-1)*(1+math.log(k)), X)
    check("p12 isolation", math.exp(-1.9), .15, .005)
    return dict(inputs=p["inputs"], examples=c, isolation=math.exp(-1.9),
                allowance_MW_GW=p["heating_allowance_MW_per_GW_fusion"])


def density(d, H=1., cutoff=X, tol=1e-12):
    """Both legs. Rationalise the integrated pitch difference at large H."""
    if cutoff == 0:
        return 0.
    def integrand(w):
        return 2*w*math.exp(-w)/(H*SQPI*(math.sqrt(w+d)+math.sqrt(w*(1-1/H)+d)))
    return quad(integrand, 0, cutoff, epsabs=tol, epsrel=tol)[0]


def velocity_moments(d, H, sign):
    """Integrate local parallel velocity q and perpendicular energy t, in thermal units.

    y = q²-d, 0 <= t <= min(X-y,y/(H-1)). Integrate exp(-t) analytically.
    Moments per leg are n/n0 and signed flux/(n0 v_th).
    """
    def moment(q, power):
        y = q*q-d
        top = X-y if H == 1 else min(X-y, y/(H-1))
        return (sign*q)**power*math.exp(-y)*(-math.expm1(-top))/SQPI
    return [quad(moment, math.sqrt(d), math.sqrt(d+X), args=(j,),
                 points=[math.sqrt(d+X*(1-1/H))], epsabs=1e-13)[0] for j in (0, 1)]


def moments_check(d, H):
    out, back = (velocity_moments(d, H, s) for s in (1, -1))
    # Per central area, integrate the incident cone with mu = cos(theta).
    incoming = (quad(lambda w: w*math.exp(-w), 0, X)[0] *
                quad(lambda mu: mu, math.sqrt(1-1/RM), 1)[0]/SQPI)
    area = H/RM
    check("tube flux", out[1]*area, incoming)
    check("return flux", back[1], -out[1])
    check("velocity space", out[0]+back[0], density(d, H))
    check("quadrature refinement", density(d, H, tol=1e-9), density(d, H))
    return dict(H=H, d=d, sample_area_over_central=area, central_flux=incoming,
                outward=out, returning=back)


def charge_control():
    x, rp = 157.5/30, .3
    check("archive field", plug.H, 5/.3)
    fresh, both = plug.ion_pass(x, rp), plug.ion_both_closed()
    check("T-284 fresh", fresh, .0210237423, 5e-11, 0)
    check("T-284 both", both, .0212036376, 5e-11, 0)
    check("both quadrature", plug.ion_pass(x, rp, both=True), both)
    check("restored H", density(1., plug.H, math.inf), both)
    unity = density(0., 1., math.inf)
    check("unity", unity, 1.)
    check("one leg", unity/2, .5)
    check("empty cone", density(0., cutoff=0.), 0.)
    return dict(fresh=fresh, both=both, unity=unity, one_leg=unity/2,
                moments=[moments_check(d, H) for d in (0., 1.) for H in (1., 3., RM)])


def location_root(k, d, level):
    """Continue only the algebra past H=10 to show how far the root lies outside."""
    residual = lambda H: k*density(d, H)-level
    if residual(1.) < 0:
        return None
    H = brentq(residual, 1., 100.)
    check("field crossover", k*density(d, H), level)
    return dict(H=H, inside=H <= RM)


def charge(k, lam):
    rows = []
    for name, d in (("zero", 0.), ("cold", math.log(k)), ("upper", lam*math.log(k))):
        C, edge = density(d), density(d, RM)
        B, f = k*C, 1/(k*C)
        check("occupation", f*C, 1/k)
        check("attenuation", math.exp(-math.log(B))*B, 1.)
        floor = (1-(1+X)*math.exp(-X))/math.sqrt(math.pi*(X+d))
        if min(C, RM*edge) < floor:
            raise ValueError("charge lower bound")
        rows.append(dict(model=name, d=d, C=C, room_over_n0=1/k-C, B=B, filled=score(B, B),
                         one_leg_B=B/2, one_leg=score(B/2, B/2), f_star=f, depletion=1-f,
                         rt_min=math.log(B), loose_floor=floor, H10_B=k*edge, H10_f_max=min(1., 1/(k*edge)),
                         H10_class=score(k*edge, k*edge), location=score(k*edge, B),
                         H1_star=location_root(k, d, 1), H2_star=location_root(k, d, 2),
                         velocity=[moments_check(d, H) for H in (1., RM)]))
    lo, hi = rows[-1], rows[0]
    changes = {}
    for label, H, f in (("one_leg", 1., .5), ("H10", RM, 1.)):
        def residual(d):
            return k*f*density(d, H)-2
        if residual(0.) >= 0 >= residual(lo["d"]):
            changes[label] = brentq(residual, 0., lo["d"])
            check("drop at twice ceiling", residual(changes[label]), 0., 1e-9)
    return dict(k=k, lam=lam, ceiling_over_n0=1/k, rows=rows,
                d_at_twice_ceiling=changes,
                filled=score(lo["B"], hi["B"]), one_leg=score(lo["B"]/2, hi["B"]/2),
                filtered=score(0, hi["B"]), location=score(lo["H10_B"], hi["B"]))


def clock(base, n=N):
    return base*(T/(30*plug.KEV))**1.5*(5e19/n)


def exchange(lam, sv, n=N):
    return 4/SQPI*T*(lam-1)/(clock(.001345, n)*n*sv*EF/4)


def heating_control(p):
    check("Q allowance", p["allowance_MW_GW"], 33.3, .05)
    x, rp = 157.5/30, .3
    nt = plug.ratio(60., x, rp, "nu_half")*plug.e_conn()
    F, power = plug.F_exch(x, rp), plug.P_V(x, rp, 60., nt)
    check("full integrated bath", nt, 1.070617, 5e-7, 0)
    check("F", F, .00781772, 5e-9, 0)
    check("P_V", power, 39.3687, 5e-5, 0)
    check("uncapped", plug.F_exch(x, rp, caps=False), 1.)
    check("equal T", plug.P_V(x, rp, plug.TC, nt), 0.)
    check("no bath", plug.P_V(x, rp, 60., 0.), 0.)
    reconstructed = 4/SQPI*plug.N0*math.exp(-plug.D)*nt*30*plug.KEV*F*plug.V_P(rp)/.001345
    check("volume term W", power*1e6, reconstructed)
    sv = bosch_hale_sv("DT", T/plug.KEV)*1e-6
    check("equal T scaled", exchange(1., sv), 0.)
    check("density scaling", exchange(2., sv, N/2), exchange(2., sv))
    return dict(F=F, n_t_over_n0=nt, P_V_MW=power, sv_m3_s=sv, t_ref_s=clock(.001345))


def heating(k, lam, sv):
    C = exchange(lam, sv)
    rows = []
    for b in (0., Q/QC, 1.):
        A = (1-b)/(Q*C)
        check("heat balance", Q*C*A+b, 1.)
        rows.append(dict(b=b, A_star=A, compact_star=A/(1+A), available_MW_GW=1000*(1-b)/Q,
                         exchange_MW_GW=1000*C*A, balance_MW_GW=1000*((1-b)/Q-C*A),
                         status="D" if b < 1 else "boundary at A=0, positive A fails"))
    return dict(k=k, lam=lam, delta_T_J=T*(lam-1), C=C, status="D", rows=rows)


def reference(edge):
    """T-376 nested first-exit integral with the T-362 coefficient."""
    def mass(u):
        return u*u*math.exp(-u*u)

    def integrand(u):
        inner = quad(mass, 0., u, epsrel=1e-12, epsabs=0.)[0]
        return 2*inner/(mass(u)*he.he_diffusion(np.array([u]))[0][0])
    return quad(integrand, U0, edge, epsrel=1e-12, epsabs=0.)[0]


def source(cells, du):
    s = np.zeros(cells)
    x = U0/du-.5
    i = int(x)
    s[i:i+2] = [1-(x-i), x-i]
    check("source particle", s.sum(), 1.)
    check("source speed", s @ ((np.arange(cells)+.5)*du), U0)
    return s


class Sphere:
    """Cell averages, zero inner flux and an absorbing face half a cell from the last centre."""

    def __init__(self, cells, edge):
        du = edge/cells
        u = (np.arange(cells)+.5)*du
        nodes, weights = fv.GL
        q = u[:, None]+du*nodes
        self.mass = (q*q*np.exp(-q*q)) @ weights
        g = fv.G(u[:-1]+du/2)/du**2
        self.exit = 2*float(fv.G(edge-du/4))/du**2
        self.diag = np.r_[g, self.exit]+np.r_[0., g]
        self.off = -g
        self.src = source(cells, du)

    def solve(self, hazard, t0, arrivals=1.):
        if hazard < 0:
            raise ValueError("negative hazard")
        band = np.array([np.r_[0., self.off], self.diag+hazard*t0*self.mass, np.r_[self.off, 0.]])
        z = solve_banded((1, 1), band, arrivals*self.src)
        tau = float(t0*(self.mass @ z))
        axial = float(self.exit*z[-1])
        check("particle flux", axial+hazard*tau, arrivals, rtol=1e-6)
        if min(z) < 0:
            raise ValueError("negative residence density")
        return dict(tau_s=tau, axial=axial, removed=hazard*tau, residual=axial+hazard*tau-arrivals)


def sphere_control():
    check("handoff", he.U45, U0)
    check("Gauss second moment", fv.GL[1] @ fv.GL[0]**2, 1/12)
    s, prompt = fv.source(256, 1, np.ones((256, 1), bool))
    check("source", np.max(abs(s-source(256, fv.LIMIT/256))), 0., 1e-14)
    check("prompt", prompt, 0.)
    u = np.linspace(.001, math.sqrt(2*X), 1024)
    check("diffusion", np.max(abs(fv.coeffs(u)[0]/he.he_diffusion(u)[0]-1)), 0., 1e-10)
    old = fv.sphere_reference()
    check("T-376 sphere", old, 17.2023, .00005)
    check("T-362 sphere", reference(2.), old)
    old_cap = fv.ash_constants()["tau_allow_s"]
    check("T-362 inventory", he.ash(fv.PL.machine(), fv.X, old_cap), CAP)
    check("T-376 clock", he.CLOCK_HE, .028723, .0000005)
    trials = []
    check("zero source inventory", Sphere(256, 2.).solve(0., 1., 0.)["tau_s"], 0.)
    for cells in GRIDS:
        result = Sphere(cells, 2.).solve(0., 1.)
        check("old FV", result["tau_s"], old, rtol=.01)
        trials.append(dict(cells=cells, clocks=result["tau_s"], flux=result["axial"]))
    return dict(T376_clocks=old, T376_cap_s=old_cap, trials=trials)


def crossover(sphere, t0, a5, h):
    """The hazard-weighted survival integral decreases continuously from tau(0)."""
    if not 0 <= h <= 1:
        raise ValueError("arrival outside [0,1]")
    def residual(r):
        return h*sphere.solve(r, t0)["tau_s"]/a5-1
    if h == 0 or residual(0.) <= 0:
        return 0.
    r = brentq(residual, 0., h/a5, xtol=1e-13)
    check("hazard inverse", residual(r), 0., 1e-7)
    return r


def fuel_cost(r, births):
    """One GW of fusion. The two burned ions count towards fresh feed separately."""
    S = 1e9/EF
    stock = S/births
    loss = r*stock
    heat = 3*T*loss/1e6
    burn = 2*S*3*T/1e6
    check("replacement power", heat/1000, 3*T*r/(births*EF))
    check("burn plus loss", 3*T*(loss+2*S), (heat+burn)*1e6)
    cases = []
    for alpha in (0., .20):
        limit = 1000*(1/Q+alpha)
        rf = births*EF*(1/Q+alpha)/(3*T)
        check("fuel ceiling", 3*T*stock*rf, 1e6*limit)
        cases.append(dict(alpha=alpha, allowance_MW_GW=limit, r_f_max_s_inv=rf,
                          selectivity=r/rf, shared=score(heat/limit, heat/limit),
                          room_MW_GW=limit-heat, with_burn_room_MW_GW=limit-heat-burn,
                          with_burn_B=(heat+burn)/limit, with_burn=score((heat+burn)/limit, (heat+burn)/limit),
                          selectivity_with_burn=r/(rf-2*births)))
    return dict(births_s_GW=S, N_per_GW=stock, exhaust_s_GW=loss, feed_s_GW=loss+2*S,
                exhaust_per_birth=r/births, feed_per_birth=r/births+2,
                heat_MW_GW=heat, b_external=Q*heat/1000, burn_heat_MW_GW=burn,
                with_burn_MW_GW=heat+burn, allowances=cases)


def ash(sv):
    births = N*sv/4
    a5 = CAP/births
    t0 = clock(.028723)
    edge = math.sqrt(2*X)
    exact = reference(edge)*t0
    rows = []
    for cells in GRIDS:
        sphere = Sphere(cells, edge)
        zero = sphere.solve(0., t0)
        tau = zero["tau_s"]
        check("new FV", tau, exact, rtol=.01)
        h_star = a5/tau
        check("arrival inverse", h_star*births*tau, CAP)
        r = crossover(sphere, t0, a5, 1.)
        solution = sphere.solve(r, t0)
        check("full arrival", births*solution["tau_s"], CAP)
        rows.append(dict(cells=cells, zero=zero, ash_per_fuel=births*tau, room=CAP-births*tau,
                         B=tau/a5, h_star=h_star, r_star_s_inv=r, full_at_root=solution))
    finest = rows[-1]
    cost = fuel_cost(finest["r_star_s_inv"], births)
    for case in cost["allowances"]:
        rf = case["r_f_max_s_inv"]
        case["h_max_equal_rate"] = min(1., a5/sphere.solve(rf, t0)["tau_s"])
        case["h_max_with_burn"] = min(1., a5/sphere.solve(rf-2*births, t0)["tau_s"])
    for previous, current in zip(rows, rows[1:]):
        for key in ("h_star", "B", "r_star_s_inv"):
            check("refinement "+key, previous[key], current[key], rtol=.01)
        for key, threshold in (("B", 2.), ("r_star_s_inv", 2*cost["allowances"][0]["r_f_max_s_inv"]),
                               ("r_star_s_inv", 2*cost["allowances"][0]["r_f_max_s_inv"]-2*births),
                               ("r_star_s_inv", cost["allowances"][1]["r_f_max_s_inv"])):
            if 2*abs(previous[key]-current[key]) >= abs(current[key]-threshold):
                raise ValueError("unresolved margin "+key)
    # Hold h fixed for each inverse. For any r the corresponding h* is a5/tau(r).
    boundary = []
    for h in (0., finest["h_star"], .1, .25, .5, .75, 1.):
        r = crossover(sphere, t0, a5, h)
        sol = sphere.solve(r, t0)
        boundary.append(dict(h=h, r_star_s_inv=r, h_limit=a5/sol["tau_s"],
                             ash_per_fuel=h*births*sol["tau_s"], **sol))
    burdens = [row["B"] for row in rows]+[exact/a5]
    return dict(S_over_N_s_inv=births, a5_s=a5, t0_s=t0, edge=edge, reference_s=exact,
                grids=rows, boundary=boundary, cost=cost, axial_full=score(min(burdens), max(burdens)),
                variable_arrival_and_removal=score(0., max(burdens)), zero_arrival=score(0., 0.))


def run():
    controls = {}
    results = {}
    files = [PAPER, "notes/t388_industry_viability_scope.md", "notes/t281_plug_support.md",
             *["scripts/"+name+".py" for name in ("t284_screen", "t362_helium_debt",
               "t375_industry_audits", "t376_helium_debt_checks", "zero_d_advanced_fuels",
               "t388_hot_electron_tandem")]]
    report = dict(sha256_lf={f: hashlib.sha256((ROOT/f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                             for f in files},
                  inputs=dict(k=K, n_m3=N, T_J=T, E_DT_J=EF, DT_pair_factor=.25, ln_Lambda=20,
                              electron_clock_s=.001345, He_clock_s=.028723, clock_n_m3=5e19,
                              clock_T_keV=30, cap=CAP, u0=U0, f=[0, 1], field_H=[1, RM],
                              A_over_one_plus_A="[0,1)", b=[0, 1], h=[0, 1], r_s_inv="[0,h/a5]"),
                  controls=controls, results=results)
    controls["paper"] = p = paper_control()
    controls["charge"] = charge_control()
    controls["heating"] = heating_control(p)
    controls["ash"] = sphere_control()
    sv = controls["heating"]["sv_m3_s"]
    shared = ash(sv)
    for k, lam in zip(K, p["examples"]["Eq46"]["ours"]):
        results[str(k)] = dict(charge=charge(k, lam), heating=heating(k, lam, sv), ash=shared)
    return report


if __name__ == "__main__":
    report = run()
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    for k, row in report["results"].items():
        print("k", k)
        for case in row["charge"]["rows"]:
            print(case["model"], "f*, H*(1), H*(2) [ratios]", case["f_star"], case["H1_star"], case["H2_star"])
        print("A* [ratio]", [x["A_star"] for x in row["heating"]["rows"]])
        end = row["ash"]["grids"][-1]
        print("h* [fraction], r* [1/s], fuel [MW/GW]", end["h_star"], end["r_star_s_inv"],
              row["ash"]["cost"]["heat_MW_GW"])
    print("driver CPU seconds", process_time())
