"""T-388 Frank tandem. Rule W CPU: controls, then fuel, then helium, then collect.
Frozen accounting and operating brackets: notes/t388_industry_viability_scope.md §§3,6.
Each stage writes independent resumable units in logs/t388_frank. No archive writes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from time import process_time
from types import FunctionType

START = process_time()
HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
import numpy as np
from scipy.constants import atomic_mass, elementary_charge
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, splu

import t277_split as split
import t350_plant_ledger as plant
import t375_industry_audits as audit
import t376_helium_debt_checks as boundary

CACHE = ROOT / "logs/t388_frank"
OUT = ROOT / "findings/t388_frank_tandem.json"
MESH = plant.t8.MESHES
KEV = plant.KEV
V = audit.vals(audit.realta_inputs())
TI, TE, NC = V["Ti"], V["Te"], V["nc"]
DELTA = V["phip"] - V["phic"]
X = DELTA/TI
VOL = math.pi*V["a0"]**2*V["length"]
N = NC*VOL
S = V["Pfus"]*1e6/(17600*KEV)
A5 = .05*N/S
CLOCK = boundary.H.CLOCK_HE*(TI/30)**1.5*(5e19/NC)
BEAMS = 2*V["PNBI"]
FUS_HEAT = .20*V["Pfus"]
BASE = FUS_HEAT + V["PRF"]
STOCK = 1.5*(TI+TE)
K = N*KEV/1e6  # MW per (keV s^-1)
MG = 2.5*atomic_mass*N*1e6  # fuel stock, mg
PDF = ROOT/"papers/Frank_2026_JPP92_E94_Corrigendum_HighField_Axisymmetric_Tandem_Mirror.pdf"


def require(ok, what):
    if not ok:
        raise ValueError(what)


def close(x, ref, tol, name):
    require(abs(x-ref) <= tol, f"{name}: {x} vs {ref}, tolerance {tol}")


def dump(path, data):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(data, indent=1, allow_nan=False, default=lambda v: v.item())
                   + "\n", encoding="utf-8")
    tmp.replace(path)


def load(name):
    return json.loads((CACHE/f"{name}.json").read_bytes())


def unit(name, fn):
    path = CACHE/f"{name}.json"
    if path.exists():
        return load(name)
    start = process_time()
    print(f"starting {name}", flush=True)
    result = fn()
    result["cpu_s"] = process_time()-start
    dump(path, result)
    print(f"{name} OK {result['cpu_s']:.3f} CPU s", flush=True)
    return result


def turnover(am, n20, energy, ratio):
    return (40*(am/.25)**2*(n20/1.60)**2*math.sqrt(403/energy)
            * (ratio/6.51)*math.log(6.51)/math.log(ratio))


def drag(n20, volume, energy, te):
    """T-350 beam(), with local injection or stored particle energy explicit."""
    t = 3.26*2*(.5/n20)*(te/30)**1.5
    return 2*n20*1e20*volume*(energy-1.5*te)*KEV/1e6/t


def fuel_mode(species, rt, rp, x, mesh):
    """T-350 principal mode with separate outgoing face flux on the T-277 grid."""
    op, v, removed = split.operator((species, rt, x), mesh, rp)
    lam, vec = eigsh(op, k=1, sigma=0., which="LM", v0=v, tol=1e-11)
    g = vec[:, 0]/v
    g /= (v*v) @ g
    nu, nm, limit, _ = mesh
    du = limit/nu
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)/nm
    live = ~split.lost_mask(u, mu, rt, rp, x)
    rho = u*u*np.exp(-u*u)
    msum = rho @ live.sum(1)
    z = np.zeros_like(live, dtype=float)
    z[live] = g
    # Absorbing faces only, from the independently reconstructed live-side density.
    i, j = np.where(live[:-1] & ~live[1:])
    uf = u[i]+du/2
    gu = uf**2*np.exp(-uf**2)*split.tm.diffusion(uf, species)[0]/(2*du**2)
    vu = gu @ z[i, j]
    i, j = np.where(live[:, :-1] & ~live[:, 1:])
    gm = (np.exp(-u[i]**2)*split.tm.diffusion(u[i], species)[1]
          * (1-((j+1)/nm)**2)*nm**2/2)
    vm = gm @ z[i, j]
    flux = (vu+vm)/msum
    inventory = (v*v) @ g
    error = abs(flux/(lam[0]*inventory)-1)
    require(error < 1e-6 and lam[0] > 0, "fuel eigenmode boundary balance")
    return dict(clocks=1/lam[0], flux=flux, inventory=inventory, flux_relative=error,
                removed=removed, mesh=mesh[:2])


def archive_controls():
    q = V["Pfus"]/(BEAMS+V["PRF"])
    dv = TE*math.log(V["np"]/NC)
    close(q, V["Q"], .05, "corrigendum Q")
    close(q, 7.0333, .00005, "T375 Q")
    close(dv, DELTA, 1., "Boltzmann voltage")
    close(dv, 69.07, .005, "T375 voltage")
    close(350/turnover(.25, 1.60, 403, 6.51), 8.75, 1e-12, "2024 Table 2")
    close(turnover(.25, 1.60, 403, 6.51), 40, 1e-12, "T285 pair MW")
    close(drag(2.03, 10, 1.5*TE, TE), 0, 0, "drag equilibrium")
    a = json.loads(split.OUT.read_bytes())["species"]
    b = json.loads(split.T274.read_bytes())["checks"]
    knot = json.loads(plant.T278.read_bytes())["points"][plant.t8.pid(4.5, 5., 5.)]
    rows = {}
    for sp, targets in (("D", (99.88, 319.64)), ("T", (85.11, 285.49))):
        # Rescore saved time samples with their actual estimator, never an eigenvalue.
        curves = [a[sp]["levels"][2], b[sp]["cpu"][2]]
        t = [split.tl.cpu_level(row["survival"])["lifetime"] for row in curves]
        for value, ref, row in zip(t, targets, curves):
            require(row["mesh"] == list(MESH[2]), "wrong survival mesh")
            close(value, ref, .005, f"T277 {sp}")
        modes = [fuel_mode(sp, 5., 5., 4.5, m) for m in MESH[:2]]
        ext = plant.t8.extrapolate([p["clocks"] for p in modes])
        ref = knot[sp]["lifetime"]
        close(ext/ref, 1., .002, f"T278 {sp}")
        rows[sp] = dict(split=t[0], coincident=t[1], modes=modes, ext=ext, t278=ref)
    m = plant.machine()
    ledger = [plant.ledger(m, 90., 4.5, k, plant.desk_d(4.5), mode="desk")
              for k in (0., .5, 1.)]
    powers = [d["P_ext"] for d in ledger]
    for value, ref in zip(powers, (550.8, 694.9, 834.8)):
        close(value, ref, .05, "T350 desk MW")
    d = ledger[0]
    close(d["drag"], 42.2, .05, "T350 drag")
    close(drag(d["N"], m["V2"], 403., 90.), d["drag"], 1e-10, "drag formula")
    return dict(Q=q, delta_kV=dv, fuel=rows, desk_MW=powers, drag_MW=d["drag"],
                preprint_turnover_MW=turnover(.25, 1.6, 403., 6.51))


def helium_controls():
    doc = audit.realta()
    close(A5, 4.68, .005, "thermal allowance")
    close(CLOCK, .04665, .000005, "helium clock")
    close(doc["fast"]["t_slow"], 3.40, .005, "fast clock")
    rows = []
    for p, ref, frac in zip(doc["brackets"].values(), (7.10, 12.42), (.659, .377)):
        tau = p["mean_exit_extrap_s"]
        close(tau, ref, .005, "T375 staircase")
        close(A5/tau, frac, .0005, "T375 arrival")
        rows.append(dict(tau_s=tau, h=A5/tau, meshes_s=p["mean_exit_s"]))
    return dict(vacuum=rows, clock_s=CLOCK, a5_s=A5, fast=doc["fast"],
                full_retention_remainder_s=A5-doc["fast"]["t_slow"])


def reference(level):
    """Fresh T-381 cut average solves, using corrected half-cell nodes."""
    gauss, weights = boundary.GL
    close(weights @ gauss**2, 1/12, 1e-15, "half-cell quadrature")
    c = boundary.ash_constants()
    res = boundary.lifetimes(*boundary.MESHES[level], "cut_avg", principal=False)
    tau = res["mean_exit"]*c["clock_s"]
    ash = c["a"]*c["P_H"]*tau
    require(res["flux_error"] < 1e-6, "T381 flux")
    close(tau, {2: 8.564353, 3: 8.562164}[level], .0000005, "T381 time")
    if level == 3:
        close(ash, .052331, .0000005, "T381 ash")
    return dict(mesh=boundary.MESHES[level], tau_s=tau, ash=ash, flux_error=res["flux_error"])


def controls():
    unit("archive", archive_controls)
    unit("staircase", helium_controls)
    for level in (2, 3):
        unit(f"reference{level}", lambda: reference(level))


# Transcribed from the rendered Table 1 on PDF page 3, including its column headings.
TABLE_SHA = "7b757d63c056182d01396eb8b42434a4abadb63ae3a30ec20bebaed75d8ef842"
TABLE = dict(gas_mg_s=11., plug_radius_m=.70, throat_radius_m=.30, plug_length_m=4.5,
             plug_Ti_keV=330., beam_keV=500., angle_deg=55., beta_c=.70, beta_p=.60)
GAS = TABLE["gas_mg_s"]
G = GAS/MG
BURN = 2*S/N


def fields():
    for name, finite in (("vac", False), ("beta", True)):
        bc = V["B0c"]*math.sqrt(1-finite*TABLE["beta_c"])
        bp = V["B0p"]*math.sqrt(1-finite*TABLE["beta_p"])
        rt = V["Bm"]/bc
        for placement in ("split", "together"):
            yield name+"_"+placement, dict(bc_T=bc, bp_T=bp, rt=rt,
                                           rp=bp/bc if placement == "split" else rt)


def cut_system(species, rt, rp, x, mesh):
    """Use an isolated globals dict for T-376. Its loss functions bind the old host at definition."""
    chi = x*(2 if species == "He" else 1)
    env = dict(vars(boundary),
               lost=lambda u, mu: boundary.lost(u, mu, rt, rp, chi),
               u_cross=lambda mu: boundary.u_cross(mu, rp, chi),
               mu_cross=lambda u: boundary.mu_cross(u, rt, rp, chi))
    if species != "He":
        def diffusion(u):
            return split.tm.diffusion(u, species)
        env["G"] = lambda u: u*u*np.exp(-u*u)*diffusion(u)[0]/2
        env["E"] = lambda u: np.exp(-u*u)*diffusion(u)[1]/2
    fn = boundary.assemble
    build = FunctionType(fn.__code__, env, fn.__name__, fn.__defaults__, fn.__closure__)
    nu, nm = mesh[:2]
    a = build(nu, nm, "cut_avg")
    u = (np.arange(nu)+.5)*boundary.LIMIT/nu
    mu = (np.arange(nm)+.5)/nm
    require(np.array_equal(~a["alive"], split.lost_mask(u, mu, rt, rp, chi)), "cut mask")
    return a


def cut_mode(species, rt, rp, x, mesh):
    """Sensitivity to the staircased boundary. Same D/T collisions, T-381 cut faces."""
    a = cut_system(species, rt, rp, x, mesh)
    m = a["m"]
    r = diags(1/np.sqrt(m))
    lam, y = eigsh((r @ a["L"] @ r).tocsc(), k=1, sigma=0., which="LM",
                   v0=np.sqrt(m), tol=1e-11)
    z = r @ y[:, 0]
    z /= m @ z
    inventory = m @ z
    flux = a["bnd"] @ z
    error = abs(flux/(lam[0]*inventory)-1)
    require(error < 1e-6 and lam[0] > 0, "cut mode flux")
    return dict(clocks=1/lam[0], inventory=inventory, flux=flux, flux_relative=error,
                theta_min=a["theta_min"], mesh=mesh[:2])


def fuel_cell(f, mesh):
    out = {}
    for sp in plant.SPECIES:
        out[sp] = {name: fn(sp, f["rt"], f["rp"], X, mesh)
                   for name, fn in (("stair", fuel_mode), ("cut", cut_mode))}
    return out


def production(stage):
    require(hashlib.sha256(PDF.read_bytes()).hexdigest() == TABLE_SHA, "unverified table")
    for key, f in fields():
        for i, mesh in enumerate(MESH):
            unit(f"fuel_{key}_{i}", lambda: fuel_cell(f, mesh))
    if stage == "fuel":
        return
    for key, f in fields():
        for i in (1, 2):
            unit(f"he_{key}_{i}", lambda: helium_cell(f, MESH[i], load(f"fuel_{key}_{i}")))
    if stage == "helium":
        return
    for label in ("vac", "beta"):
        for i in (1, 2):
            unit(f"round_{label}_{i}", lambda: rounding_bound(label == "beta", MESH[i]))
    if stage == "collect":
        collect()


def axial(f, cells, method, flight):
    # Eq 3.6 uses sqrt(T/2m), half the speed used to define u.
    times = {}
    for sp in plant.SPECIES:
        clock = plant.TAU0[sp]*(TI/30)**1.5*plant.N0/NC
        v = math.sqrt(TI*KEV/(2*atomic_mass*split.tm.MASS[sp]))
        tf = math.sqrt(math.pi)*f["rt"]*V["length"]*math.exp(X)/v
        t = cells[sp][method]["clocks"]*clock
        times[sp] = dict(clock_s=clock, flight_s=tf, total_s=t+flight*tf)
    d = sum(.5/r["total_s"] for r in times.values())
    if not flight:
        host = {sp: {"lifetime": [cells[sp][method]["clocks"]]} for sp in plant.SPECIES}
        host["x"] = [X]
        close(d, plant.d_host(host, X, TI, NC), 1e-12, "T350 inverse lifetime")
    return dict(times=times, d_s=d)


def thermal_rate(d, c=1., phi=V["phic"], radial=STOCK):
    return (BASE+BEAMS*c-brem()-K*d*(TI+DELTA+TE+phi))/(K*radial)


def brem():
    return plant.fuel.brems_W_m3(NC, 1., TE)*VOL/1e6


class Residence:
    """A constant independent He hazard adds r t0 M. Reuse one LU for the root search."""

    def __init__(self, a, s, prompt, clock=CLOCK):
        self.L, self.m, self.b = a["L"], a["m"], a["bnd"]
        self.s, self.prompt, self.clock = s, prompt, clock
        close(float(s.sum())+prompt, 1., 1e-12, "birth normalisation")
        self.lu = splu(self.L)
        self.base = self.lu.solve(s)
        self.worst = 0.

    def at(self, rate, direct=False):
        from scipy.sparse.linalg import LinearOperator, gmres
        require(rate >= 0, "negative hazard")
        r = rate*self.clock
        if direct:
            z = splu((self.L+diags(r*self.m)).tocsc()).solve(self.s)
        elif rate == 0:
            z = self.base
        else:
            # Left-precondition by L^-1. The clock occurs once in the hazard.
            op = LinearOperator(self.L.shape, lambda u: u+r*self.lu.solve(self.m*u), dtype=float)
            z, info = gmres(op, self.base, rtol=2e-12, atol=0., maxiter=5)
            require(info == 0, "shifted solve")
        tau = self.clock*(self.m @ z)
        axial_share = self.b @ z
        error = abs(axial_share+rate*tau+self.prompt-1)
        require(error < 1e-6 and tau > 0 and z.min() > -1e-8, "helium flux")
        self.worst = max(error, self.worst)
        return dict(rate_s=rate, tau_s=tau, h_star=A5/tau, fraction_if_full=.05*tau/A5,
                    margin_to_cap_if_full=.05*(1-tau/A5), radial=rate*tau,
                    axial=axial_share, prompt=self.prompt, flux_error=error)

    def crossover(self, h, allowance=A5):
        require(0 <= h <= 1 and allowance > 0, "bad arrival fraction or allowance")
        if h*self.at(0.)["tau_s"] <= allowance:
            return 0.
        return brentq(lambda r: h*self.at(r)["tau_s"]-allowance, 0., h/allowance,
                      xtol=1e-10, rtol=1e-10)


def helium_cell(f, mesh, fuel=None):
    a = cut_system("He", f["rt"], f["rp"], X, mesh)
    s, prompt = boundary.source(*mesh[:2], a["alive"])
    problem = Residence(a, s, prompt)
    no_sink = problem.at(0.)
    root = problem.crossover(1.)
    at_root = problem.at(root, direct=True)
    close(at_root["tau_s"], min(A5, no_sink["tau_s"]), 1e-6*A5, "direct root check")
    rates = {str(h): problem.crossover(h) for h in (.25, .5, .75)}
    rates["1.0"] = root
    # Print the h*(r) curve including the exact fuel ceilings for both clocks.
    samples = {0., root, .25/A5, .50/A5, .75/A5, 1/A5, *rates.values()}
    if fuel is not None:
        for flight in (False, True):
            d = axial(f, fuel, "cut", flight)["d_s"]
            for credit in (0, BURN):
                limit = min(G-d-credit, thermal_rate(d))
                if limit > 0:
                    samples.add(limit)
    curve = [problem.at(r) for r in sorted(samples)]
    require(all(p["tau_s"] >= q["tau_s"]-1e-9 for p, q in zip(curve, curve[1:])),
            "constant removal must shorten residence")
    return dict(mesh=mesh[:2], no_sink=no_sink, full=at_root, rates_s=rates,
                curve=curve, max_flux_error=problem.worst, theta_min=a["theta_min"])


def grade(lo, hi):
    """Analytic range in burden, at fixed physical assumptions."""
    require(0 <= lo <= hi, "burden range")
    if hi <= 1:
        return "M"
    if lo <= 1:
        return "D"
    return "O" if lo >= 2 else "miss<2"


def plug(f):
    ratio = V["Bm"]/f["bp_T"]
    energy, am = TABLE["beam_keV"], TABLE["throat_radius_m"]
    n20 = V["np"]/1e20
    vol = 4*math.pi/3*am**2*ratio*TABLE["plug_length_m"]
    geom = TABLE["plug_radius_m"]**2/(am**2*ratio)
    p0 = drag(n20, vol, energy, TE)
    b = BEAMS/p0
    close(b*p0, BEAMS, 1e-10, "plug inverse")
    examples = {}
    for label, en in (("injected", energy), ("three_halves_T", 1.5*TABLE["plug_Ti_keV"]),
                      ("T_as_energy", TABLE["plug_Ti_keV"])):
        cost = drag(n20, geom*vol, en, TE)
        examples[label] = dict(keV=en, drag_MW=cost, margin_MW=BEAMS-cost,
                               capture_required=cost/BEAMS, weight=cost/p0)
    return dict(ratio=ratio, V0_m3=vol, geom_weight=geom, U0_MJ=V["np"]*vol*energy*KEV/1e6,
                fixed_radius_E_star_keV=1.5*TE+(energy-1.5*TE)*b/geom,
                pair_beam_A=BEAMS*1e6/(energy*1e3), P0_MW=p0, w_star_per_b=b,
                b_star_per_w=1/b, margin_at_unit_MW=BEAMS-p0, fixed_radius=examples,
                turnover_MW=turnover(am, n20, energy, ratio), score=grade(0., math.inf))


def central(f, d):
    """Margins are supply minus demand. Report both gas definitions and each radial heat convention."""
    gas, heat = {}, {}
    for name, burn in (("paper", 0.), ("fresh", BURN)):
        g0 = MG*(d+burn)
        rstar = G-d-burn
        close(g0+MG*rstar, GAS, 1e-10, "gas inverse")
        gas[name] = dict(mg_s=g0, margin_mg_s=GAS-g0, r_star_s=rstar,
                         shortfall_ions_s=max(-rstar, 0.)*N, burden=g0/GAS,
                         score=grade(g0/GAS, (g0+MG*G)/GAS))
        # Eq 3.7: a negative allowance cannot be repaired by increasing tau_ii.
        gas[name]["tau_ii_min_s"] = {sp: (4*(rho/V["a0"])**2/rstar if rstar > 0 else None)
                                     for sp, rho in rho_i(f).items()}
    exchange = plant.tx.exchange(NC, TI, TE)[0]*VOL/1e6
    ec = 59.2*TE/2.5**(2/3)
    ion_heat = FUS_HEAT*plant.fuel.stix_ion_fraction(3520., ec)
    for ref, phi in (("centre", V["phic"]), ("plug", V["phip"])):
        e_ax = TI+DELTA+TE+phi
        p = K*d*e_ax+brem()
        cstar = (p-BASE)/BEAMS
        ion_margin = ion_heat+exchange-K*d*(TI+DELTA)
        electron_margin = BASE-ion_heat-exchange-K*d*(TE+phi)-brem()
        close(ion_margin+electron_margin, BASE-p, 1e-8, "exchange cancellation")
        m = dict(R=f["rt"], n=NC)
        j0 = plant.C_R(f["rt"])*(NC/plant.N0)/(TE/30)**1.5/plant.tc.shape(phi/TE)
        currents = {}
        for key, j in (("fuel_only", d), ("full_axial_ash", d+BURN)):
            # The Maxwellian tail needs infinite voltage at exactly zero escaping charge.
            voltage = plant.y_of(j, TE, m)*TE if j > 0 else None
            currents[key] = dict(j_s=j, phi_required_kV=voltage,
                                 electron_minus_ion_A=N*elementary_charge*(j0-j))
        extra = max(p-BASE-BEAMS, 0.)
        heat[ref] = dict(min_MW=p, margin_c0_MW=BASE-p, margin_c1_MW=BASE+BEAMS-p,
                         min_added_MW=extra, Q_if_added=V["Pfus"]/(BEAMS+V["PRF"]+extra),
                         Q5_room_MW=V["Pfus"]/5-(BEAMS+V["PRF"]+extra),
                         c_star_at_zero=cstar, ion_margin_MW=ion_margin,
                         electron_margin_c0_MW=electron_margin, currents=currents,
                         axial_keV=e_ax, burden=p/(BASE+BEAMS), radial={})
        for name, energy in (("stock", STOCK), ("cold", 0.), ("eq3_1", e_ax)):
            slope = K*energy/BEAMS
            hi = (p+K*energy*G)/BASE
            lo = p/(BASE+BEAMS)
            arm = dict(c_slope_s=slope, c_star_at_g=cstar+slope*G, burden_range=[lo, hi],
                       margin_c0_g_MW=BASE-p-K*energy*G, score=grade(lo, hi))
            for c in (0, 1):
                r = thermal_rate(d, c, phi, energy) if energy else None
                if r is not None:
                    close(cstar+slope*r, c, 1e-10, "heat inverse")
                arm[f"r_star_c{c}_s"] = r
            heat[ref]["radial"][name] = arm
    return dict(gas=gas, heat=heat, exchange_to_ions_MW=exchange, stix_Ec_keV=ec,
                alpha_ions_MW=ion_heat, brem_MW=brem(), rho_m=rho_i(f))


def rho_i(f):
    return {s: math.sqrt(mass*atomic_mass*TI*KEV/2)/(elementary_charge*f["bc_T"])
            for s, mass in split.tm.MASS.items()}


def coupled(d, he):
    """Maximum thermal allowance uses c=1. Equal hazards remove fuel at Nr ions/s."""
    rate = he["full"]["rate_s"]
    h0 = he["no_sink"]["h_star"]
    tau = he["no_sink"]["tau_s"]
    heat = thermal_rate(d)
    cases = {}
    for name, burn in (("paper", 0.), ("fresh", BURN)):
        gas = G-d-burn
        rf = min(heat, gas)
        cases[name] = dict(gas_room_s=gas, fuel_room_s=rf,
                           selectivity_min=rate/rf if rf > 0 else None,
                           base_deficit_mg_s=max(-gas, 0.)*MG,
                           equal_gas_mg_s=(d+burn+rate)*MG,
                           equal_margin_mg_s=(gas-rate)*MG)
    return dict(thermal_score=grade(0., tau/A5), h_star_no_sink=h0, r_star_s=rate,
                inverse_lifetime_gap_s=1/A5-1/tau, heat_room_s=heat,
                heat_only_selectivity=rate/heat if heat > 0 else None,
                equal_ions_s=rate*N, equivalent_A=rate*N*elementary_charge,
                equal_added_mg_s=rate*MG, equal_added_MW=rate*K*STOCK,
                equal_heat_margin_MW=(heat-rate)*K*STOCK,
                perfect_selectivity_added_fuel_mg_s=0., cases=cases)


def shift(a, b):
    return abs(b/a-1) if a else (0. if not b else None)


def robust_range(rows, allowance):
    """Check the last two meshes, across the declared interval at fixed field.
    rows[i] is (minimum, maximum) demand. A crossover has two endpoint margins.
    """
    lo = min(r[0] for r in rows)/allowance
    hi = max(r[1] for r in rows)/allowance
    grade0 = grade(lo, hi)
    faces = (1., 2.) if grade0 in ("O", "miss<2") else (1.,)
    good = True
    for a, b in zip(*rows):
        radius = abs(a-b)
        good &= radius < .01*a and all(2*radius < abs(b-allowance*face) for face in faces)
    return dict(burden=[lo, hi], nominal=grade0, score=grade0 if good else "interval",
                max_shift=max(shift(a, b) for a, b in zip(*rows)))


def summarise(key, f):
    modes = [load(f"fuel_{key}_{i}") for i in range(3)]
    helium = [load(f"he_{key}_{i}") for i in (1, 2)]
    for cell, h in zip(modes[1:], helium):
        for flight in (False, True):
            d = axial(f, cell, "cut", flight)["d_s"]
            for debit in (0., BURN):
                allowed = min(G-d-debit, thermal_rate(d))
                if allowed > 0:
                    require(any(abs(p["rate_s"]-allowed) < 1e-12 for p in h["curve"]),
                            "missing h* at a positive fuel ceiling")
    cost = plug(f)
    result = dict(field=f, fuel_modes=modes, helium=helium, plug=cost, models={})
    for method in ("stair", "cut"):
        for flight in (False, True):
            title = method+("_flight" if flight else "_instant")
            grid = [axial(f, m, method, flight) for m in modes]
            rates = [row["d_s"] for row in grid]
            d = rates[-1]
            fine = central(f, d)
            coarse = central(f, rates[-2])
            tests = {}
            for label, burn in (("paper", 0.), ("fresh", BURN)):
                tests[label] = robust_range([((v+burn)*MG, (v+burn+G)*MG) for v in rates[-2:]], GAS)
            for label in ("centre", "plug"):
                hh = [arm["heat"][label] for arm in (coarse, fine)]
                tests[label] = robust_range([(a["burden"], a["radial"]["stock"]["burden_range"][1])
                                             for a in hh], 1.)
            # A bracket on return from drag alone, and ideal capture as an upper bound.
            c = fine["heat"]["centre"]["c_star_at_zero"]
            result["models"][title] = dict(grid=grid, d_shift=shift(*rates[-2:]),
                checks=tests, balance=fine, c_drag_only_w_min=max(c, 0.)*cost["w_star_per_b"],
                coarse_zero_radial=dict(gas_mg_s=coarse["gas"]["paper"]["mg_s"],
                                         heat_MW=coarse["heat"]["centre"]["min_MW"],
                                         c_star=coarse["heat"]["centre"]["c_star_at_zero"]),
                exhaust=coupled(d, helium[-1]))
    a, b = helium
    taus = [p["no_sink"]["tau_s"] for p in helium]
    result["he_check"] = dict(
        tau_shift=shift(*taus), h_shift=shift(a["no_sink"]["h_star"], b["no_sink"]["h_star"]),
        rate_shift=shift(a["full"]["rate_s"], b["full"]["rate_s"]),
        # h in [0,1], r in [0,h/a5]: the maximum is at full handoff and zero removal.
        thermal_range=[0., max(taus)/A5],
        adverse=robust_range([(t, t) for t in taus], A5))
    ok = result["he_check"]["adverse"]["score"] != "interval" and result["he_check"]["rate_shift"] < .01
    result["he_check"]["thermal_score"] = grade(0., max(taus)/A5) if ok else "interval"
    return result


def collect():
    ctrl = {name: load(name) for name in ("archive", "staircase", "reference2", "reference3")}
    arms = {key: summarise(key, f) for key, f in fields()}
    costs = {k: v["cpu_s"] for k, v in ctrl.items()}
    for key, data in arms.items():
        costs[key] = sum(u["cpu_s"] for u in data["fuel_modes"]+data["helium"])
        if key.endswith("split"):
            rows = [load(f"round_{key.split('_')[0]}_{i}") for i in (1, 2)]
            data["rounding"] = rows
            costs[key+"_round"] = sum(u["cpu_s"] for u in rows)
        summary_ranges(data)
    doc = dict(test="T-388 Frank 3a, 3b, 6", scope="notes/t388_industry_viability_scope.md",
               conventions=dict(rate_suffix="_s on rates is per second, times in seconds",
                                margin="allowance minus demand", cut="T381 cut_avg",
                                stair="T277 cell-centre mask", heat="optimistic pooled species",
                                selectivity_null="no positive transverse fuel allowance",
                                scores="O min >=2, M max <=1, D crosses 1, miss<2 otherwise. "
                                       "Use checks before nominal endpoint labels. interval withholds verdict."),
               inputs=audit.realta_inputs(), table_page3=TABLE, pdf_sha256=TABLE_SHA,
               eligible="cut_scores for each field only. No across-field O. Interval = unresolved grid.",
               hashes={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in (plant.T278, split.OUT, split.T274, HERE, Path(split.__file__),
                                 Path(plant.__file__), Path(audit.__file__), Path(boundary.__file__),
                                 Path(boundary.H.__file__), Path(split.tm.__file__))},
               constants=dict(volume_m3=VOL, N=N, S_s=S, clock_s=CLOCK, x=X, ash_s=A5,
                              gas_s=G, fuel_mg=MG, burn_s=BURN, stock_keV=STOCK,
                              full_heat_MW=BASE+BEAMS, base_heat_MW=BASE, K=K),
               controls=ctrl, arms=arms, cpu_s_by_unit=costs, compute_cpu_s=sum(costs.values()))
    dump(OUT, doc)
    print("unit seconds", sum(costs.values()))
    for key, data in arms.items():
        print(key, data["he_check"])
        for label, model in data["models"].items():
            bal = model["balance"]
            heat = bal["heat"]["centre"]
            print(label, "shift", model["d_shift"], "gas", bal["gas"]["paper"]["mg_s"],
                  "heat", heat["min_MW"], "c*", heat["c_star_at_zero"],
                  "checks", [v["score"] for v in model["checks"].values()])


def rounding_bound(beta, mesh):
    """Favourable outer bound for the two apparent O scores. Half a printed last unit each.

    Raising Rt, Rp or x shrinks the absorbing set. The stair operator is a principal
    submatrix of the same closed operator, so the ground-state lifetime increases by
    domain inclusion. Take the longest clock and flight, and smallest inventory,
    independently. The extrema need not be jointly realisable. Cut is a cross-check.
    """
    bc_min = 1.615*math.sqrt(.295 if beta else 1.)
    rt = 25.5/bc_min
    rp = 6.55*math.sqrt(.405 if beta else 1.)/bc_min
    x = 71/41.5
    n_min = 5.05e19
    mg_min = 2.5*atomic_mass*1e6*n_min*math.pi*1.615**2*49.5
    out = {}
    for name, fn in (("stair", fuel_mode), ("cut", cut_mode)):
        t = {}
        for sp, mass in split.tm.MASS.items():
            mode = fn(sp, rt, rp, x, mesh)
            vmax_time = math.sqrt(2*mass*atomic_mass/(41.5*KEV))
            clock = plant.TAU0[sp]*(42.5/30)**1.5*plant.N0/n_min
            flight = math.sqrt(math.pi)*rt*50.5*math.exp(x)*vmax_time
            t[sp] = mode["clocks"]*clock+flight
        feed = mg_min*sum(.5/s for s in t.values())
        out[name] = dict(upper_seconds=t, lower_mg_s=feed, lower_burden=feed/11.5)
    return dict(rt_max=rt, rp_max=rp, x_max=x, mg_min=mg_min, gas_max=11.5,
                mesh=mesh[:2], **out)


def rounded_fuel(rows, method):
    """A real corner inside the conservative envelope fixes Ti and length consistently."""
    lower, witness = [], []
    for row in rows:
        # Holding the dimensionless geometry fixed leaves only the clocks to rescale.
        times = row[method]["upper_seconds"]
        t = {}
        for sp, mass in split.tm.MASS.items():
            tf = (math.sqrt(math.pi)*row["rt_max"]*50.5*math.exp(row["x_max"])
                  * math.sqrt(2*mass*atomic_mass/(41.5*KEV)))
            t[sp] = (times[sp]-tf)*(41.5/42.5)**1.5+tf*(49.5/50.5)
        witness.append(row["mg_min"]*sum(.5/u for u in t.values())/row["gas_max"])
        lower.append(row[method]["lower_burden"])
    require(all(w >= b for b, w in zip(lower, witness)), "rounding envelope")
    check = robust_range(list(zip(lower, witness)), 1.)
    if check["score"] == "miss<2" and max(witness) >= 2:
        check["score"] = "interval"
    return dict(lower_bound=lower, favourable_corner=witness, refinement=check)


def summary_ranges(arm):
    """Only the cut result with both meshes passing can carry a cut-face verdict."""
    m = arm["models"]["cut_flight"]
    score = m["checks"]["paper"]["score"]
    if "rounding" in arm:
        arm["rounding_checks"] = {k: rounded_fuel(arm["rounding"], k) for k in ("stair", "cut")}
        if score == "O":
            score = arm["rounding_checks"]["cut"]["refinement"]["score"]
    arm["cut_scores"] = dict(fuel=score, heat=m["checks"]["centre"]["score"],
                             plug=arm["plug"]["score"], helium=arm["he_check"]["thermal_score"])
    out = {}
    for label, method in (("cut", "cut"), ("all_mesh_rules", "")):
        rows = [model for key, model in arm["models"].items() if key.startswith(method)]
        feed = [x for v in rows for x in (v["coarse_zero_radial"]["gas_mg_s"],
                                           v["balance"]["gas"]["paper"]["mg_s"])]
        powers = [x for v in rows for x in (v["coarse_zero_radial"]["heat_MW"],
                                             v["balance"]["heat"]["centre"]["min_MW"])]
        out[label] = dict(feed_mg_s=[min(feed), max(feed)],
                          r_star_s=[G-max(feed)/MG, G-min(feed)/MG],
                          heat_MW=[min(powers), max(powers)],
                          c_star=[(min(powers)-BASE)/BEAMS, (max(powers)-BASE)/BEAMS])
    arm["last_two_mesh_ranges"] = out


def main():
    stage = argparse.ArgumentParser()
    stage.add_argument("stage", choices=("controls", "table", "fuel", "helium", "collect"))
    stage.add_argument("--pdftoppm", default="pdftoppm")
    args = stage.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    controls()
    if args.stage == "table":
        import subprocess
        subprocess.run([args.pdftoppm, "-f", "3", "-l", "3", "-singlefile", "-r", "170",
                        "-png", str(PDF), str(CACHE/"page3")], check=True,
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        print(hashlib.sha256(PDF.read_bytes()).hexdigest())
    elif args.stage != "controls":
        production(args.stage)
    print(f"stage CPU including imports {process_time()-START:.3f} s", flush=True)


if __name__ == "__main__":
    main()
