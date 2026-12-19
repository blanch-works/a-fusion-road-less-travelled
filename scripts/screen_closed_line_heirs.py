"""Screening of the closed-line heirs (T-137): offered over required energy confinement time for the layouts left by
Council 12 Round 2 (notes/council12_round2_outcome.md).  Definitions, laws and the chair's predictions P1-P8:
notes/t137_prediction.md (on file before the run, commit 02ee094).

Requirement side: the audited 0-D engine (scripts/zero_d_advanced_fuels.py), gain 3.33 with the thermal plant set
(eta_th 0.4, eta_h 0.7, eta_dc 0), T_e self-consistent, T_i optimised (12-point grid + bracketing + Brent), exactly as
T-134 (scripts/screen_high_beta_layouts.py: grid_params, R_w 0.95, a 1 m, no impurities) unless stated.
Fuels: D-He3 50:50 (D-D side reactions, tritium burned, k_T 1), T_i search 25-190 keV; catalysed D-D, tritium stored
(option b), 15-100 keV.  Ash (helium and protons) kept with tau_ash = k_ash tau_E.

A1  beta 1 (internal field zero, so no synchrotron), B 3/5/7/10 T: D-He3 k_ash 8/3 and 0, cat-D-D stored k_ash 8/3;
    without and with fast_pressure (charged-product slowing-down pressure (2/3) W_fast counted in beta).
A2  beta 1, 5 T, D-He3, f_esc 0/0.1/0.26/0.4/0.55, k_ash 0 and 8/3; "engine" = the engine as it was (escaped products
    still counted in the ash source) and "consistent" = Params.ash_esc_consistent (S_ash -> (1 - f_esc) S_ash).
A3  D-He3, beta 1, 5 T, T_i fixed at 68/90/120/160/200 keV, k_ash 0 and 8/3 (fast_pressure off and on): required
    tau_E, deuteron collision time tau_D (T-135: momentum-exchange time on all ion species, NRL mixed ion-ion lnL,
    species densities of the state), N_req = tau_E / tau_D.  200 keV is above the Bosch-Hale validity (190 keV).
A4  fast_pressure on.  Thin-shell / FRC proxies: beta 0.89, 0.82, 0.64, 5 T, synchrotron at the internal field
    B sqrt(1 - beta), R_w 0.9, a 1 m.  Dipole local points: (beta 0.5, 3 T), (0.5, 2 T), (3.2, 2.4 T), R_w 0.9, a 1 m,
    synchrotron at B itself (B is read as the local field at the pressure peak, beta = 2 mu0 p / B^2 local; the engine
    accepts beta > 1 and takes the density from beta B^2 / 2 mu0).  Both fuels at every point, k_ash 8/3.
A4b Dipole sensitivity (added after the first run, not in the brief): synchrotron at B sqrt(1 - beta) instead
    (B read as the vacuum field), no synchrotron (R_w 1), and no product pressure.  P5 is scored on A4 only.
A5  B_wall(a): the field at which (P_B + P_S + P_n) a / 2 = 5 MW/m^2, D-He3 k_ash 8/3, beta 1 (T-134 settings, so
    P_S = 0), a = 1, 2, 3 m; fast_pressure off and on.  Secant iteration in log B (P ~ B^4 at fixed T), to 0.2 %.

B   Offered side (D-He3 k_ash 8/3, fast_pressure on, required side re-solved at each layout's own mean beta and field,
    synchrotron at the internal field with R_w 0.9 and a = the plasma radius).
    rho_i: thermal deuteron v = sqrt(2 T_i / m_D) in the external field B (T-135 gyroradius_D); rho_ie the same at T_e;
    rho_p: 14.7 MeV proton gyroradius (relativistic momentum) in B; tau_i = tau_D of the state.
B1  Thin-shell bubble: reversed flux inside r_1, field-free core to a, shell with B rising linearly over
    Delta = r_1^2 / a; k = r_1^2 / (2 a rho_i) = Delta / (2 rho_i); r_s = sqrt(a^2 + r_1^2);
    mean beta = (a^2 - r_1^2) / (a^2 + r_1^2).  Sizing k = 3.5 (iterated with T_i of the solved state to 0.5 %) or
    proton sizing r_1^2 = 2 a rho_p.  a = 1, 2, 3 m; B = 5 T and B_wall(a) (A5, fast_pressure on).
    Laws: classical chair tau_E = (k/2)(a/rho_i) tau_i; classical slab 0.405 s^2 tau_i, s = 2k;
    LSX fit tau_E = 1.3e-5 r_s^2 / rho_i^1.35 (m, s); empirical diffusivity D = 12.5 rho_ie[cm] m^2/s,
    thin shell tau_E = a Delta / (2 D).
B2  Standard FRC: r_s = 1, 2, 3 m, mean beta 0.82, same fields: LSX fit; empirical (r_s/4)^2 / D;
    classical reference (r_s/4)^2 / (rho_i^2 / tau_i).
B3  Levitated dipole (A4 points): 5.1 s (design study), Bohm tau = L^2 / (T_i / (16 e B)), gyro-Bohm
    tau = L^2 / ((rho_i / L) T_i / (e B)), L = 1 m, B the local field; indicative, coefficients unknown.
B4  Tandem bubble: T-134's stored flow-law ratio (kinetic_chaotic, D-He3 k_ash 8/3, gain 3.33, beta 1, sync internal)
    times exp(x), x = 2, 2.5, 3, 4.5, 5.5, three reference geometries at 5 and 10 T, and the case 3 GW, R_v 4,
    a/rho_i 50 (bare ratio 0.017 R_v P_GW / (a/rho_i)); x at unity = ln(1 / ratio).

Run: .venv/Scripts/pythonw.exe scripts/screen_closed_line_heirs.py > log 2>&1   (add --fresh to start over)
Reports to the Run Console (RunReporter), checkpoints every unit (JsonlCheckpoint), honours PAUSE (exit 3; re-run the
same command to continue).  Units run at idle priority in a pool of gentle_worker_count() processes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import replace
from pathlib import Path

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import bubble_kinetic_ceiling as bk  # noqa: E402  (T-135: collision time, gyroradius)
import screen_high_beta_layouts as s  # noqa: E402  (T-134: grid_params, settings, flow law)
import zero_d_advanced_fuels as z  # noqa: E402

ROOT = _HERE.parent
OUT_JSON = ROOT / "findings" / "screen_closed_line_heirs.json"
T134_JSON = ROOT / "findings" / "screen_high_beta_layouts.json"

E_CH = 1.602176634e-19
C_LIGHT = 2.99792458e8
MP_C2_MEV = 938.27208816
E_P_MEV = 14.7

GAIN = ("gain", 3.33)
FUELS = ("DHe3_50_50", "catDD_b_stored")
T_RANGE = {f: s.FUELS[f][1] for f in FUELS}
K83 = 8.0 / 3.0
KASH = {"8/3": K83, "0": 0.0}

A1_CASES = (("DHe3_50_50", "8/3"), ("DHe3_50_50", "0"), ("catDD_b_stored", "8/3"))
A1_BS = (3.0, 5.0, 7.0, 10.0)
A1_REF = {("DHe3_50_50", "8/3"): (6.52, 2.35, 1.20, 0.586), ("DHe3_50_50", "0"): (4.99, 1.80, 0.916, 0.449),
          ("catDD_b_stored", "8/3"): (8.80, 3.17, 1.62, 0.793)}
A2_FESC = (0.0, 0.1, 0.26, 0.4, 0.55)
A3_TI = (68.0, 90.0, 120.0, 160.0, 200.0)
A4_PROXY_BETAS = (0.89, 0.82, 0.64)
A4_DIPOLE = (("beta0.5_B3", 0.5, 3.0), ("beta0.5_B2", 0.5, 2.0), ("beta3.2_B2.4", 3.2, 2.4))
R_W_LAYOUT = 0.9
# dipole synchrotron sensitivity (not in the brief; the field the synchrotron term sees is the open question there)
A4B_VARIANTS = {"sync_internal_field": {"fp": True, "R_w": R_W_LAYOUT, "sync": "internal"},
                "no_synchrotron": {"fp": True, "R_w": 1.0, "sync": "vacuum"},
                "no_fast_pressure": {"fp": False, "R_w": R_W_LAYOUT, "sync": "vacuum"}}
A5_RADII = (1.0, 2.0, 3.0)
WALL_LIMIT = 5e6          # W/m^2
B1_RADII = (1.0, 2.0, 3.0)
K_THERMAL = 3.5
FRC_BETA = 0.82
DIPOLE_DESIGN_TAU = 5.1
L_DIPOLE = 1.0
B4_X = (2.0, 2.5, 3.0, 4.5, 5.5)
B4_GW_CASE = dict(P_GW=3.0, R_v=4.0, a_over_rho=50.0)


# ---------------------------------------------------------------------------------------------------------------
# Requirement side
# ---------------------------------------------------------------------------------------------------------------
def params(fuel: str, beta: float, B: float, k_ash: float, *, fp: bool = False, R_w: float = 0.95,
           sync: str = "internal", a: float = 1.0, f_esc: float = 0.0, consistent: bool = False) -> z.Params:
    """T-134's grid_params (gain 3.33, plant A) with the T-137 knobs.  Defaults reproduce T-134 exactly."""
    p = s.grid_params(fuel, beta, B, k_ash, "gain3.33", sync)
    if (fp, R_w, a, f_esc, consistent) == (False, 0.95, 1.0, 0.0, False):
        return p
    return replace(p, fast_pressure=fp, R_w=R_w, a=a, f_esc=f_esc, ash_esc_consistent=consistent)


def tau_D_of(n_e: float, n_ratio: dict, T_i: float) -> float:
    return bk.collision_time("D", bk.species_densities(n_e, n_ratio), T_i)[0]


def pack(r: dict, B: float) -> dict:
    """The stored fields of one requirement solution, plus tau_D, N_req and rho_i (external field B)."""
    keys = ("tau_E", "T_i", "T_e", "n_e", "P_fus", "P_ch", "P_n", "P_B", "P_S", "Zeff", "beta_check", "n_ratio",
            "status", "search")
    out = {k: r.get(k) for k in keys}
    tau = r.get("tau_E")
    ok = tau is not None and math.isfinite(tau) and tau > 0 and r.get("T_i") is not None
    if "status" not in r:
        out["status"] = "found" if ok else "no solution"
    if ok:
        tD = tau_D_of(r["n_e"], r["n_ratio"], r["T_i"])
        out.update(tau_D=tD, N_req=tau / tD, rho_i=bk.gyroradius_D(r["T_i"], B),
                   rho_ie=bk.gyroradius_D(r["T_e"], B),
                   X_wall=r["P_B"] + r["P_S"] + r["P_n"])
    else:
        out["tau_E"] = None
    return out


def solve(fuel: str, p: z.Params) -> dict:
    return pack(z.optimise_Ti(p, GAIN, *T_RANGE[fuel], n_grid=12), p.B)


def solve_fixed_Ti(p: z.Params, T_i: float) -> dict:
    return pack(z.required_tau(replace(p, T_i=T_i), GAIN), p.B)


def b_wall(a: float, fp: bool, tol: float = 2e-3, max_it: int = 6) -> dict:
    """Field at which (P_B + P_S + P_n) a / 2 = 5 MW/m^2; D-He3 k_ash 8/3, beta 1, T-134 settings."""
    B = 6.6 * a ** -0.25
    hist = []
    for _ in range(max_it):
        r = solve("DHe3_50_50", params("DHe3_50_50", 1.0, B, K83, fp=fp))
        load = r["X_wall"] * a / 2.0
        hist.append({"B": B, "load_MW_m2": load / 1e6, "tau_E": r["tau_E"], "T_i": r["T_i"]})
        if abs(load / WALL_LIMIT - 1.0) < tol:
            break
        if len(hist) >= 2 and hist[-2]["load_MW_m2"] != hist[-1]["load_MW_m2"]:
            h0, h1 = hist[-2], hist[-1]
            slope = math.log(h1["load_MW_m2"] / h0["load_MW_m2"]) / math.log(h1["B"] / h0["B"])
        else:
            slope = 4.0
        B = B * (WALL_LIMIT / load) ** (1.0 / slope)
    return {"B_wall": hist[-1]["B"], "converged": abs(hist[-1]["load_MW_m2"] * 1e6 / WALL_LIMIT - 1.0) < tol,
            "state": r, "history": hist}


# ---------------------------------------------------------------------------------------------------------------
# Geometry and offered laws
# ---------------------------------------------------------------------------------------------------------------
def rho_proton(B: float, E_MeV: float = E_P_MEV) -> float:
    """Gyroradius of a proton of kinetic energy E_MeV in B (relativistic momentum; 0.1112 m at 14.7 MeV, 5 T)."""
    pc = math.sqrt(E_MeV ** 2 + 2.0 * E_MeV * MP_C2_MEV) * 1e6 * E_CH   # J
    return pc / C_LIGHT / (E_CH * B)


def thin_shell(a: float, rho_i: float, B: float, sizing: str, k: float = K_THERMAL) -> dict:
    """Thin-shell bubble geometry (notes/t137_prediction.md).  sizing "k": r_1^2 = 2 a rho_i k; "proton":
    r_1^2 = 2 a rho_p."""
    r1sq = 2.0 * a * rho_i * k if sizing == "k" else 2.0 * a * rho_proton(B)
    if r1sq >= a * a:
        raise ValueError("reversed-flux radius reaches the core radius")
    delta = r1sq / a
    return dict(a=a, r_1=math.sqrt(r1sq), Delta=delta, k=delta / (2.0 * rho_i), r_s=math.sqrt(a * a + r1sq),
                beta_mean=(a * a - r1sq) / (a * a + r1sq), rho_i=rho_i, rho_p=rho_proton(B), a_over_rho_i=a / rho_i)


def tau_classical_chair(k: float, a_over_rho: float, tau_i: float) -> float:
    return 0.5 * k * a_over_rho * tau_i


def tau_classical_slab(k: float, tau_i: float) -> float:
    return 0.405 * (2.0 * k) ** 2 * tau_i


def tau_lsx(r_s: float, rho_i0: float) -> float:
    return 1.3e-5 * r_s ** 2 / rho_i0 ** 1.35


def D_empirical(rho_ie: float) -> float:
    """D_perp = 12.5 rho_ie[cm] m^2/s."""
    return 12.5 * rho_ie * 100.0


def tau_emp_thin(a: float, delta: float, rho_ie: float) -> float:
    return a * delta / (2.0 * D_empirical(rho_ie))


def tau_emp_frc(r_s: float, rho_ie: float) -> float:
    return (r_s / 4.0) ** 2 / D_empirical(rho_ie)


def tau_classical_frc(r_s: float, rho_i: float, tau_i: float) -> float:
    return (r_s / 4.0) ** 2 / (rho_i ** 2 / tau_i)


def tau_bohm(L: float, T_i_keV: float, B: float) -> float:
    return L ** 2 / (T_i_keV * 1e3 / (16.0 * B))          # T/(e) in volts = T[eV]


def tau_gyrobohm(L: float, T_i_keV: float, B: float, rho_i: float) -> float:
    return L ** 2 / ((rho_i / L) * T_i_keV * 1e3 / B)


def thin_shell_offer(geo: dict, st: dict) -> dict:
    """Four laws for one thin-shell point; k and a/rho_i re-evaluated with the solved T_i."""
    rho_i, rho_ie, tau_i = st["rho_i"], st["rho_ie"], st["tau_D"]
    k = geo["Delta"] / (2.0 * rho_i)
    laws = {"classical_chair": tau_classical_chair(k, geo["a"] / rho_i, tau_i),
            "classical_slab": tau_classical_slab(k, tau_i),
            "LSX_fit": tau_lsx(geo["r_s"], rho_i),
            "empirical_diffusivity": tau_emp_thin(geo["a"], geo["Delta"], rho_ie)}
    return {"k_at_solved_Ti": k, "a_over_rho_i": geo["a"] / rho_i, "tau_i": tau_i,
            "tau_E_offered": laws, "ratio": {n: v / st["tau_E"] for n, v in laws.items()}}


def thin_shell_case(a: float, B: float, sizing: str, tol: float = 5e-3, max_it: int = 5) -> dict:
    """Required side at the layout's own mean beta (D-He3 k_ash 8/3, fast pressure, sync internal, R_w 0.9, a),
    iterated with T_i for the thermal sizing; then the offered laws."""
    T_guess = 61.3
    hist = []
    for _ in range(max_it):
        geo = thin_shell(a, bk.gyroradius_D(T_guess, B), B, sizing)
        st = solve("DHe3_50_50", params("DHe3_50_50", geo["beta_mean"], B, K83, fp=True, R_w=R_W_LAYOUT, a=a))
        hist.append({"T_guess": T_guess, "beta_mean": geo["beta_mean"], "T_i": st["T_i"], "tau_E": st["tau_E"]})
        if st["tau_E"] is None or sizing == "proton" or abs(st["T_i"] / T_guess - 1.0) < tol:
            break
        T_guess = st["T_i"]
    out = {"geometry": geo, "required": st, "iterations": hist,
           "wall_load_MW_m2": None if st["tau_E"] is None else st["X_wall"] * a / 2.0 / 1e6}
    if st["tau_E"] is not None:
        out.update(thin_shell_offer(geo, st))
    return out


def frc_case(r_s: float, B: float) -> dict:
    st = solve("DHe3_50_50", params("DHe3_50_50", FRC_BETA, B, K83, fp=True, R_w=R_W_LAYOUT, a=r_s))
    out = {"r_s": r_s, "beta_mean": FRC_BETA, "required": st}
    if st["tau_E"] is not None:
        laws = {"LSX_fit": tau_lsx(r_s, st["rho_i"]), "empirical_diffusivity": tau_emp_frc(r_s, st["rho_ie"]),
                "classical_reference": tau_classical_frc(r_s, st["rho_i"], st["tau_D"])}
        out.update(tau_E_offered=laws, ratio={n: v / st["tau_E"] for n, v in laws.items()},
                   r_s_over_rho_i=r_s / st["rho_i"])
    return out


def dipole_offer(st: dict, B: float) -> dict | None:
    if st.get("tau_E") is None:
        return None
    laws = {"design_study_5.1s": DIPOLE_DESIGN_TAU, "Bohm_L1_indicative": tau_bohm(L_DIPOLE, st["T_i"], B),
            "gyroBohm_L1_indicative": tau_gyrobohm(L_DIPOLE, st["T_i"], B, st["rho_i"])}
    return {"tau_E_offered": laws, "ratio": {n: v / st["tau_E"] for n, v in laws.items()},
            "note": "Bohm and gyro-Bohm: indicative, coefficient unknown"}


def tandem_table(t134: dict) -> dict:
    out = {}
    for B in (5.0, 10.0):
        off = t134["bubble_offer_beta1"]["DHe3_50_50"][f"B{B:g}"]["k_ash 8/3"]["gain3.33"]
        for g in s.GEOMETRIES:
            r0 = off[g]["kinetic_chaotic"]["ratio"]
            out[f"B{B:g}|{g}"] = {"bare": r0, "x": {f"{x:g}": r0 * math.exp(x) for x in B4_X},
                                  "x_unity": math.log(1.0 / r0)}
    c = B4_GW_CASE
    r0 = 0.017 * c["R_v"] * c["P_GW"] / c["a_over_rho"]
    out["3GW_Rv4_a_over_rho50"] = {"bare": r0, "x": {f"{x:g}": r0 * math.exp(x) for x in B4_X},
                                   "x_unity": math.log(1.0 / r0)}
    return out


# ---------------------------------------------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------------------------------------------
def run_unit(args: tuple) -> dict:
    kind = args[0]
    if kind == "solve":
        _, fuel, beta, B, k_ash, kw = args
        return solve(fuel, params(fuel, beta, B, k_ash, **kw))
    if kind == "fixedTi":
        _, T_i, k_ash, fp = args
        return solve_fixed_Ti(params("DHe3_50_50", 1.0, 5.0, k_ash, fp=fp), T_i)
    if kind == "bwall":
        return b_wall(args[1], args[2])
    if kind == "thin":
        return thin_shell_case(*args[1:])
    if kind == "frc":
        return frc_case(*args[1:])
    raise ValueError(kind)


def phases(values: dict) -> list:
    """[(phase name, [(key, label, args or callable(values) -> args)])] in run order."""
    ph = []
    u = []
    for fuel, kn in A1_CASES:
        for fp in (False, True):
            for B in A1_BS:
                u.append((f"A1|{fuel}|k{kn}|B{B:g}|fp{int(fp)}", f"A1 {fuel} k_ash {kn} {B:g} T fp {fp}",
                          ("solve", fuel, 1.0, B, KASH[kn], {"fp": fp})))
    ph.append(("A1 beta 1 requirement", u))
    u = []
    for kn in ("0", "8/3"):
        for fe in A2_FESC:
            for cons in (False, True):
                if fe == 0.0 and cons:
                    continue
                u.append((f"A2|k{kn}|fesc{fe:g}|cons{int(cons)}", f"A2 k_ash {kn} f_esc {fe:g} consistent {cons}",
                          ("solve", "DHe3_50_50", 1.0, 5.0, KASH[kn], {"f_esc": fe, "consistent": cons})))
    ph.append(("A2 escaped products", u))
    u = [(f"A3|Ti{T:g}|k{kn}|fp{int(fp)}", f"A3 T_i {T:g} k_ash {kn} fp {fp}", ("fixedTi", T, KASH[kn], fp))
         for fp in (False, True) for kn in ("0", "8/3") for T in A3_TI]
    ph.append(("A3 fixed T_i", u))
    u = []
    for fuel in FUELS:
        for beta in A4_PROXY_BETAS:
            u.append((f"A4|proxy|{fuel}|beta{beta:g}", f"A4 proxy {fuel} beta {beta:g}",
                      ("solve", fuel, beta, 5.0, K83, {"fp": True, "R_w": R_W_LAYOUT})))
        for name, beta, B in A4_DIPOLE:
            u.append((f"A4|dipole|{fuel}|{name}", f"A4 dipole {fuel} {name}",
                      ("solve", fuel, beta, B, K83, {"fp": True, "R_w": R_W_LAYOUT, "sync": "vacuum"})))
    ph.append(("A4 layout points", u))
    u = []
    for fuel in FUELS:
        for name, beta, B in A4_DIPOLE:
            for vname, kw in A4B_VARIANTS.items():
                if beta >= 1.0 and vname == "sync_internal_field":
                    continue            # B sqrt(max(0, 1 - beta)) = 0: same as no synchrotron
                u.append((f"A4b|{fuel}|{name}|{vname}", f"A4b dipole {fuel} {name} {vname}",
                          ("solve", fuel, beta, B, K83, dict(kw))))
    ph.append(("A4b dipole synchrotron sensitivity", u))
    u = [(f"A5|a{a:g}|fp{int(fp)}", f"A5 B_wall a {a:g} fp {fp}", ("bwall", a, fp))
         for fp in (True, False) for a in A5_RADII]
    ph.append(("A5 wall-limited field", u))

    def bw(a):
        v = values.get(f"A5|a{a:g}|fp1")
        return None if v is None else v["B_wall"]

    u = []
    for a in B1_RADII:
        for bname in ("5T", "Bwall"):
            for sizing in ("k", "proton"):
                u.append((f"B1|a{a:g}|{bname}|{sizing}", f"B1 thin shell a {a:g} {bname} {sizing}",
                          (lambda vals, a=a, bname=bname, sizing=sizing:
                           ("thin", a, 5.0 if bname == "5T" else bw(a), sizing))))
    ph.append(("B1 thin-shell bubble", u))
    u = []
    for r in B1_RADII:
        for bname in ("5T", "Bwall"):
            u.append((f"B2|rs{r:g}|{bname}", f"B2 FRC r_s {r:g} {bname}",
                      (lambda vals, r=r, bname=bname: ("frc", r, 5.0 if bname == "5T" else bw(r)))))
    ph.append(("B2 standard FRC", u))
    return ph


PRIOR_S = {"A4b": 60.0, "A1": 40.0, "A2": 18.0, "A3": 4.0, "A4": 60.0, "A5": 150.0, "B1": 120.0, "B2": 60.0}


# ---------------------------------------------------------------------------------------------------------------
# Assembly and predictions
# ---------------------------------------------------------------------------------------------------------------
def _tau(v):
    return None if v is None else v.get("tau_E")


def _ratio(a, b):
    return None if a is None or b is None else a / b


def _in(v, lo, hi):
    return v is not None and lo <= v <= hi


def assemble(values: dict, t134: dict | None) -> dict:
    g = values.get
    A1 = {}
    for fuel, kn in A1_CASES:
        rows = {}
        for i, B in enumerate(A1_BS):
            r0, r1 = g(f"A1|{fuel}|k{kn}|B{B:g}|fp0"), g(f"A1|{fuel}|k{kn}|B{B:g}|fp1")
            rows[f"B{B:g}"] = {"tau_E": _tau(r0), "tau_E_fast_pressure": _tau(r1),
                               "fast_pressure_factor": _ratio(_tau(r1), _tau(r0)),
                               "T134_ref": A1_REF[(fuel, kn)][i],
                               "rel_dev_vs_T134": None if _tau(r0) is None else _tau(r0) / A1_REF[(fuel, kn)][i] - 1,
                               "state": r0, "state_fast_pressure": r1}
        A1[f"{fuel}|k_ash {kn}"] = rows
    A2 = {}
    for kn in ("0", "8/3"):
        base = _tau(g(f"A2|k{kn}|fesc0|cons0"))
        for mode, cons in (("engine", 0), ("consistent", 1)):
            rows = {}
            for fe in A2_FESC:
                v = g(f"A2|k{kn}|fesc{fe:g}|cons{0 if fe == 0.0 else cons}")
                rows[f"{fe:g}"] = {"tau_E": _tau(v), "rel_to_fesc0": _ratio(_tau(v), base),
                                   "status": None if v is None else v.get("status"),
                                   "T_i": None if v is None else v.get("T_i")}
            A2[f"k_ash {kn}|{mode}"] = rows
    A3 = {}
    for fp in (0, 1):
        for kn in ("0", "8/3"):
            A3[f"k_ash {kn}|fp{fp}"] = {f"{T:g}": g(f"A3|Ti{T:g}|k{kn}|fp{fp}") for T in A3_TI}
    A4 = {}
    for fuel in FUELS:
        for beta in A4_PROXY_BETAS:
            A4[f"proxy|{fuel}|beta{beta:g}"] = g(f"A4|proxy|{fuel}|beta{beta:g}")
        for name, _, _ in A4_DIPOLE:
            A4[f"dipole|{fuel}|{name}"] = g(f"A4|dipole|{fuel}|{name}")
    A4b = {f"{fuel}|{name}|{vn}": g(f"A4b|{fuel}|{name}|{vn}") for fuel in FUELS for name, _, _ in A4_DIPOLE
           for vn in A4B_VARIANTS}
    A5 = {f"a{a:g}|fp{fp}": g(f"A5|a{a:g}|fp{fp}") for fp in (0, 1) for a in A5_RADII}
    B1 = {f"a{a:g}|{bn}|{sz}": g(f"B1|a{a:g}|{bn}|{sz}") for a in B1_RADII for bn in ("5T", "Bwall")
          for sz in ("k", "proton")}
    B2 = {f"rs{r:g}|{bn}": g(f"B2|rs{r:g}|{bn}") for r in B1_RADII for bn in ("5T", "Bwall")}
    B3 = {}
    for fuel in FUELS:
        for name, beta, B in A4_DIPOLE:
            st = g(f"A4|dipole|{fuel}|{name}")
            B3[f"{fuel}|{name}"] = None if st is None else {"tau_E_req": st.get("tau_E"), "T_i": st.get("T_i"),
                                                            "offer": dipole_offer(st, B),
                                                            "tau_E_req_sensitivity": {
                                                                vn: _tau(g(f"A4b|{fuel}|{name}|{vn}"))
                                                                for vn in A4B_VARIANTS}}
    B4 = tandem_table(t134) if t134 is not None else None
    out = {"A1_beta1": A1, "A2_escape": A2, "A3_fixed_Ti": A3, "A4_layout_points": A4,
           "A4b_dipole_sensitivity": A4b, "A5_B_wall": A5,
           "B1_thin_shell": B1, "B2_standard_FRC": B2, "B3_dipole": B3, "B4_tandem": B4}
    out["predictions"] = predictions(out)
    return out


def predictions(o: dict) -> dict:
    P = {}
    try:
        f_cl = [o["A1_beta1"]["DHe3_50_50|k_ash 0"][f"B{B:g}"]["fast_pressure_factor"] for B in A1_BS]
        f_cat = [o["A1_beta1"]["catDD_b_stored|k_ash 8/3"][f"B{B:g}"]["fast_pressure_factor"] for B in A1_BS]
        f_83 = [o["A1_beta1"]["DHe3_50_50|k_ash 8/3"][f"B{B:g}"]["fast_pressure_factor"] for B in A1_BS]
        P["P1"] = {"DHe3_clean_factor": f_cl, "catDD_stored_factor": f_cat, "DHe3_ash83_factor_info": f_83,
                   "hit": all(_in(v, 1.20, 1.30) for v in f_cl) and all(_in(v, 1.10, 1.18) for v in f_cat)}
    except (KeyError, TypeError):
        P["P1"] = None
    try:
        c83 = o["A2_escape"]["k_ash 8/3|consistent"]
        c0 = o["A2_escape"]["k_ash 0|consistent"]
        a, b, c = c83["0.26"]["rel_to_fesc0"], c83["0.4"]["rel_to_fesc0"], c0["0.26"]["rel_to_fesc0"]
        P["P2"] = {"ash83_consistent_0.26": a, "ash83_consistent_0.4": b, "ash0_0.26": c,
                   "hit_parts": [_in(a, 1.5, 1.8), _in(b, 4.0, 7.0), _in(c, 1.30, 1.45)],
                   "hit": _in(a, 1.5, 1.8) and _in(b, 4.0, 7.0) and _in(c, 1.30, 1.45)}
    except (KeyError, TypeError):
        P["P2"] = None
    try:
        k, pr = o["B1_thin_shell"]["a1|5T|k"]["ratio"], o["B1_thin_shell"]["a1|5T|proton"]["ratio"]
        parts = {"chair_k3.5": (k["classical_chair"], 1.1, 1.6), "chair_proton": (pr["classical_chair"], 3.3, 4.8),
                 "slab_k3.5": (k["classical_slab"], 0.1, 0.2), "slab_proton": (pr["classical_slab"], 1.0, 1.6)}
        P["P3"] = {n: {"value": v, "range": [lo, hi], "hit": _in(v, lo, hi)} for n, (v, lo, hi) in parts.items()}
        P["P3"]["hit"] = all(x["hit"] for x in P["P3"].values())
    except (KeyError, TypeError):
        P["P3"] = None
    try:
        emp = []
        a1 = []
        for key, c in o["B1_thin_shell"].items():
            for law in ("LSX_fit", "empirical_diffusivity"):
                emp.append((f"thin|{key}|{law}", c["ratio"][law]))
                if key.startswith("a1|5T"):
                    a1.append((f"thin|{key}|{law}", c["ratio"][law]))
        for key, c in o["B2_standard_FRC"].items():
            for law in ("LSX_fit", "empirical_diffusivity"):
                emp.append((f"frc|{key}|{law}", c["ratio"][law]))
                if key == "rs1|5T":
                    a1.append((f"frc|{key}|{law}", c["ratio"][law]))
        vals = [v for _, v in emp]
        v1 = [v for _, v in a1]
        P["P4"] = {"all_range": [min(vals), max(vals)], "a1_5T_range": [min(v1), max(v1)],
                   "n_all": len(vals), "a1_5T_values": dict(a1),
                   "hit_all": all(_in(v, 0.001, 0.03) for v in vals), "hit_a1": all(_in(v, 0.0015, 0.004) for v in v1)}
        P["P4"]["hit"] = P["P4"]["hit_all"] and P["P4"]["hit_a1"]
    except (KeyError, TypeError, ValueError):
        P["P4"] = None
    try:
        d = o["B3_dipole"]
        parts = {"DHe3_beta0.5_B3": (d["DHe3_50_50|beta0.5_B3"]["tau_E_req"], 9.0, 13.0),
                 "DHe3_beta0.5_B2": (d["DHe3_50_50|beta0.5_B2"]["tau_E_req"], 20.0, 30.0),
                 "catDD_stored_beta3.2_B2.4": (d["catDD_b_stored|beta3.2_B2.4"]["tau_E_req"], 3.0, 8.0)}
        P["P5"] = {n: {"value": v, "range": [lo, hi], "hit": _in(v, lo, hi)} for n, (v, lo, hi) in parts.items()}
        P["P5"]["hit"] = all(x["hit"] for x in P["P5"].values())
    except (KeyError, TypeError):
        P["P5"] = None
    try:
        t = o["B4_tandem"]
        xu = t["3GW_Rv4_a_over_rho50"]["x_unity"]
        best5 = max(t[f"B5|{gname}"]["x"]["2.5"] for gname in s.GEOMETRIES)
        P["P6"] = {"x_unity_3GW": xu, "best_at_x2.5_5T": best5,
                   "hit": _in(xu, 5.3, 5.7) and best5 < 1.0}
    except (KeyError, TypeError):
        P["P6"] = None
    try:
        b0 = o["A5_B_wall"]["a1|fp0"]["B_wall"]
        b1 = o["A5_B_wall"]["a1|fp1"]["B_wall"]
        P["P7"] = {"B_wall_a1": b0, "B_wall_a1_fast_pressure": b1, "hit": _in(b0, 6.3, 6.9) and _in(b1, 6.3, 6.9),
                   "hit_no_fp": _in(b0, 6.3, 6.9), "hit_fp": _in(b1, 6.3, 6.9)}
    except (KeyError, TypeError):
        P["P7"] = None
    try:
        emp_max = P["P4"]["all_range"][1]
        prot = {k: c["ratio"] for k, c in o["B1_thin_shell"].items() if k.endswith("|proton")}
        any_cl = {k: max(r["classical_chair"], r["classical_slab"]) for k, r in prot.items()}
        th = {k: max(c["ratio"]["classical_chair"], c["ratio"]["classical_slab"])
              for k, c in o["B1_thin_shell"].items()}
        P["P8"] = {"max_empirical_ratio_a_le_3": emp_max,
                   "best_classical_at_proton_sizing": any_cl,
                   "max_classical_thin_shell": max(th.values()),
                   "hit_empirical_below_0.1": emp_max < 0.1,
                   "hit_classical_above_1_at_proton_sizing_every_case": all(v >= 1.0 for v in any_cl.values()),
                   "hit_thin_shell_exceeds_1_on_a_classical_law": max(th.values()) > 1.0}
        P["P8"]["hit"] = (P["P8"]["hit_empirical_below_0.1"]
                          and P["P8"]["hit_classical_above_1_at_proton_sizing_every_case"])
    except (KeyError, TypeError):
        P["P8"] = None
    return P


# ---------------------------------------------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------------------------------------------
def _sha1(path: Path) -> str:
    return hashlib.sha1(path.read_bytes()).hexdigest()


def _git_head() -> str | None:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              timeout=20, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout.strip()
    except Exception:  # pragma: no cover
        return None


def write_out(out_path: Path, values: dict, n_all: int, run_time: float, wall: float, complete: bool) -> None:
    t134 = json.loads(T134_JSON.read_text()) if T134_JSON.exists() else None
    res = {"metadata": {
        "test": "T-137", "status": "PRELIMINARY", "complete": complete,
        "units_done": len(values), "units_total": n_all,
        "script": "scripts/screen_closed_line_heirs.py",
        "model": ("scripts/zero_d_advanced_fuels.py with the optional Params.ash_esc_consistent (default off; "
                  "used only in A2 'consistent')"),
        "prediction": "notes/t137_prediction.md (chair, commit 02ee094)",
        "git_head_at_run": _git_head(),
        "code_sha1": {f: _sha1(_HERE / f) for f in ("screen_closed_line_heirs.py", "zero_d_advanced_fuels.py",
                                                     "screen_high_beta_layouts.py", "bubble_kinetic_ceiling.py")},
        "unit_time_s": round(run_time, 1), "wall_time_s": round(wall, 1),
        "settings": {"target": "gain 3.33, plant A (eta_th 0.4, eta_h 0.7, eta_dc 0)",
                     "T_i_search": T_RANGE, "R_w_beta1": 0.95, "R_w_layouts": R_W_LAYOUT,
                     "wall_limit_W_m2": WALL_LIMIT, "k_thermal": K_THERMAL, "FRC_beta": FRC_BETA,
                     "proton_E_MeV": E_P_MEV, "L_dipole_m": L_DIPOLE},
        "notes": ("See the module docstring. tau_i = tau_D: deuteron momentum-exchange time on all ion species "
                  "(T-135). rho_i deuteron at T_i, rho_ie at T_e, both sqrt(2T/m) in the external field. Thin shell "
                  "and FRC: required side at the layout's own mean beta and field, D-He3 k_ash 8/3, fast pressure, "
                  "synchrotron at B sqrt(1 - beta) with R_w 0.9 and a = plasma radius (thin shell: a; FRC: r_s). "
                  "Dipole: synchrotron at the local B, R_w 0.9, a 1 m. A5 at beta 1 has P_S = 0 (internal field). "
                  "'None' tau_E = no solution on the stated T_i search."),
    }}
    res.update(assemble(values, t134))
    tmp = out_path.with_suffix(".tmp")
    tmp.write_text(json.dumps(z._clean(res), indent=1))
    tmp.replace(out_path)


class _Paused(Exception):
    pass


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(OUT_JSON))
    ap.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    ap.add_argument("--max-units", type=int, default=None, help="test hook: stop (as paused) after this many units")
    argv = list(sys.argv[1:] if argv is None else argv)
    args = ap.parse_args(argv)
    z._set_low_priority()
    if str(ROOT / "src") not in sys.path:
        sys.path.insert(0, str(ROOT / "src"))
    from opentrap.runctl import (CheckpointMismatch, JsonlCheckpoint, PauseRequest, Phase, RunReporter,
                                 gentle_worker_count, set_priority, strip_fresh_flag)
    t_wall = time.perf_counter()
    out_path = Path(args.out).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plan = phases({})
    n_all = sum(len(u) for _, u in plan)
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "screen_closed_line_heirs",
              "code": {f: _sha1(_HERE / f) for f in ("screen_closed_line_heirs.py", "zero_d_advanced_fuels.py")}}
    try:
        ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    except CheckpointMismatch as exc:
        print(f"{exc}\nRe-run with --fresh to start over.", flush=True)
        return 2
    pause = PauseRequest(out_path.with_suffix(".pause"))
    workers0 = gentle_worker_count()
    reporter = RunReporter(
        title="Closed-line heirs screening (T-137)", kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"screen_closed_line_heirs:{out_path}", workers=workers0, workers_max=8, fresh=args.fresh)
    reporter.plan([Phase(name, keys=[k for k, *_ in us], weights=[PRIOR_S.get(k.split("|")[0], 30.0) for k, *_ in us],
                         weights_quality="prior") for name, us in plan])
    for name, us in plan:
        for key, *_ in us:
            if key in ckpt:
                reporter.unit_done(name, key, seconds=ckpt.get(key)["s"], already=True, flush=False)
    reporter.flush()
    values = {k: ckpt.get(k)["v"] for _, us in plan for k, *_ in us if k in ckpt}
    print(f"T-137 screening: {n_all} units, {len(values)} from {ckpt_path.name}; pool of {workers0}, idle", flush=True)
    prio = ["idle"]
    nw = [workers0]

    def stop_requested() -> bool:
        ctrl = reporter.control()
        if ctrl.priority and ctrl.priority != prio[0]:
            set_priority(ctrl.priority)
            prio[0] = ctrl.priority
        if ctrl.workers and ctrl.workers != nw[0]:
            nw[0] = max(1, min(8, int(ctrl.workers)))
            reporter.set_workers(nw[0])
        return pause.requested() or ctrl.pause

    def run_time():
        return sum(ckpt.get(k)["s"] for k in values if k in ckpt)

    done_this_session = 0
    pool = ProcessPoolExecutor(max_workers=8, initializer=z._set_low_priority)
    try:
        for i_ph in range(len(plan)):
            name, us = phases(values)[i_ph]     # rebuilt: later phases take arguments from earlier results
            todo = [u for u in us if u[0] not in ckpt]
            inflight = {}
            paused = None
            while todo or inflight:
                while todo and len(inflight) < nw[0] and paused is None:
                    if stop_requested() or (args.max_units is not None and done_this_session + len(inflight)
                                            >= args.max_units):
                        paused = f"Paused in {name}"
                        break
                    key, label, uargs = todo.pop(0)
                    if callable(uargs):
                        uargs = uargs(values)
                    reporter.unit_started(name, key)
                    inflight[pool.submit(run_unit, uargs)] = (key, label, time.perf_counter())
                if paused is not None:
                    todo = []
                if not inflight:
                    break
                fin, _ = wait(list(inflight), timeout=5.0, return_when=FIRST_COMPLETED)
                for f in fin:
                    key, label, tu = inflight.pop(f)
                    v = z._clean(f.result())
                    dt = time.perf_counter() - tu
                    ckpt.append(key, {"v": v, "s": dt})
                    values[key] = v
                    done_this_session += 1
                    reporter.unit_done(name, key, seconds=dt)
                    reporter.set_activity(f"{name}: {label}")
            write_out(out_path, values, n_all, run_time(), time.perf_counter() - t_wall, complete=False)
            if paused is not None:
                raise _Paused(paused)
            print(f"{name} done", flush=True)
    except _Paused as stop:
        pool.shutdown(wait=True)
        reporter.close(state="paused", message=str(stop))
        print(f"PAUSED: {stop}. {len(values)}/{n_all} units in {ckpt_path.name}; partial results in "
              f"{out_path.name}; re-run the same command to continue.", flush=True)
        return 3
    except BaseException as exc:
        pool.shutdown(wait=False, cancel_futures=True)
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    pool.shutdown(wait=True)
    write_out(out_path, values, n_all, run_time(), time.perf_counter() - t_wall, complete=True)
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print("wrote", out_path, round(run_time(), 1), "s of unit time", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
