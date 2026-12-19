"""Bubble kinetic ceiling (T-135): the beta-1 requirement in units of the ion-ion collision time, against the most that
regular ion orbits can offer.

Source of the law: findings/bubble_confinement_law.md (section 2).  Operating points: findings/screen_high_beta_layouts.json
(T-134), beta 1 (internal field zero), synchrotron at the internal field, all three fuels, B 3/5/7/10 T, k_ash 0 and 8/3,
targets gain 3.33 thermal set ("gain3.33", plant A) and ignition.  Species densities are taken from the stored n_ratio of
each point (densities relative to n_e, as returned by the 0-D model); nothing is recomputed.

Formulas (SI; T in joules unless stated):
 1. Coulomb logarithm, ion a on ion b, NRL mixed ion-ion, both at T_i (n in cm^-3, T in eV, masses in proton masses):
      lnL_ab = 23 - ln( Z_a Z_b (m_a + m_b) / (m_a T_b + m_b T_a) * sqrt(n_a Z_a^2 / T_a + n_b Z_b^2 / T_b) )
 2. Momentum-exchange time of test ion a on all ion species b:
      1/tau_a = sum_b n_b Z_a^2 Z_b^2 e^4 lnL_ab sqrt(2 m_b / (m_a + m_b)) / (12 pi^1.5 eps0^2 sqrt(m_a) T_i^1.5)
 3. N_req,a = tau_E(required) / tau_a  (a = D, He3)
 4. Kinetic ceiling tau_kin = C_k tau_D log10(R_eff); ratio = C_k log10(R_eff) / N_req,D,
      C_k in (0.42, 0.84, 1.7), R_eff in (1e2, 1e4, 1e6)
 5. v_T = sqrt(2 T_i / m_D), rho_i = v_T m_D / (e B) (vacuum B), c/omega_pe from n_e
 6. Flow law: the stored "kinetic_chaotic" ratio of T-134 (tau_E = (3/8) (R_v L / v_T)(a / rho_i), Chernoshtanov 2020
    eq. 17) re-derived and checked against the JSON, then multiplied by rho_i / (c/omega_pe) ("electron-scale skin").
    The note's section 2(a) writes the same law with a prefactor 2/3 (Khristo and Beklemishev eq. 4.14); that variant is
    stored alongside ("note_2_3") and is NOT the one T-134 tabulated.
 7. Co-rotation first estimate: exp(M^2)/M = N_req,D; He3 (1.5 times heavier at the same speed):
    exp(1.5 M^2) / (sqrt(1.5) M) = N_req,He3; requirement = the larger M.  Larger root (M > 1/sqrt(2) branch).

Run: .venv/Scripts/pythonw.exe scripts/bubble_kinetic_ceiling.py > log 2>&1   (seconds; no Run Console)
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import zero_d_advanced_fuels as z  # noqa: E402  (SPECIES only: charge and mass in amu)

ROOT = _HERE.parent
IN_JSON = ROOT / "findings" / "screen_high_beta_layouts.json"
OUT_JSON = ROOT / "findings" / "bubble_kinetic_ceiling.json"

E_CH = 1.602176634e-19
EPS0 = 8.8541878128e-12
C_LIGHT = 2.99792458e8
M_E = 9.1093837015e-31
AMU = 1.66053907e-27      # as screen_high_beta_layouts.py
M_P_AMU = 1.007276467     # proton mass in amu (for the NRL logarithm's masses in proton masses)
M_D = z.SPECIES["D"][1] * AMU

FUELS = ("DHe3_50_50", "catDD_b_stored", "catDD_a_burned")
BS = (3.0, 5.0, 7.0, 10.0)
K_ASH = ("0", "8/3")
TARGETS = ("gain3.33", "ignition")
GEOMETRIES = {"L30_a1_Rv2": (30.0, 1.0, 2.0), "L100_a2_Rv4": (100.0, 2.0, 4.0), "L300_a3_Rv10": (300.0, 3.0, 10.0)}
C_K = (0.42, 0.84, 1.7)
R_EFF = (1e2, 1e4, 1e6)
CENTRAL = (0.84, 1e4)
GENEROUS = (1.7, 1e6)


# ---------------------------------------------------------------------------------------------------------------
# Collision physics
# ---------------------------------------------------------------------------------------------------------------
def species_densities(n_e: float, n_ratio: dict) -> dict:
    """name -> (Z, A_amu, n [m^-3]) for the ion species the model carries (impurities not carried at these points)."""
    out = {}
    for k, f in n_ratio.items():
        if k not in z.SPECIES:
            raise KeyError(f"species {k!r} not in the 0-D model's table")
        if f > 0:
            Z, A = z.SPECIES[k]
            out[k] = (Z, A, f * n_e)
    return out


def coulomb_log_ii(Za, Aa, na, Zb, Ab, nb, T_eV: float) -> float:
    """NRL mixed ion-ion logarithm, both species at T_eV; n in m^-3 (converted to cm^-3), A in amu (-> proton masses)."""
    ma, mb = Aa / M_P_AMU, Ab / M_P_AMU
    Ta = Tb = T_eV
    na_c, nb_c = na * 1e-6, nb * 1e-6
    arg = Za * Zb * (ma + mb) / (ma * Tb + mb * Ta) * math.sqrt(na_c * Za ** 2 / Ta + nb_c * Zb ** 2 / Tb)
    return 23.0 - math.log(arg)


def collision_time(a: str, species: dict, T_i_keV: float, lnL_fixed: float | None = None) -> tuple[float, dict]:
    """Momentum-exchange time of test ion a on all ion species; returns (tau [s], {b: lnL_ab})."""
    Za, Aa, na = species[a]
    ma = Aa * AMU
    T = T_i_keV * 1e3 * E_CH
    T_eV = T_i_keV * 1e3
    denom = 12.0 * math.pi ** 1.5 * EPS0 ** 2 * math.sqrt(ma) * T ** 1.5
    rate = 0.0
    logs = {}
    for b, (Zb, Ab, nb) in species.items():
        mb = Ab * AMU
        lnL = lnL_fixed if lnL_fixed is not None else coulomb_log_ii(Za, Aa, na, Zb, Ab, nb, T_eV)
        logs[b] = lnL
        rate += nb * Za ** 2 * Zb ** 2 * E_CH ** 4 * lnL * math.sqrt(2.0 * mb / (ma + mb)) / denom
    return 1.0 / rate, logs


def braginskii_check(n=1e20, T_keV=1.0, lnL=17.0) -> float:
    """Pure deuterium, the formula's single-species limit (should be 9.33e17/(n lnL) s at 1 keV)."""
    tau, _ = collision_time("D", {"D": (1, z.SPECIES["D"][1], n)}, T_keV, lnL_fixed=lnL)
    return tau


# ---------------------------------------------------------------------------------------------------------------
# Scales, flow law, co-rotation
# ---------------------------------------------------------------------------------------------------------------
def thermal_speed_D(T_i_keV: float) -> float:
    return math.sqrt(2.0 * T_i_keV * 1e3 * E_CH / M_D)


def gyroradius_D(T_i_keV: float, B: float) -> float:
    return thermal_speed_D(T_i_keV) * M_D / (E_CH * B)


def electron_skin(n_e: float) -> float:
    omega_pe = math.sqrt(n_e * E_CH ** 2 / (EPS0 * M_E))
    return C_LIGHT / omega_pe


def flow_tau_E(T_i_keV: float, B: float, L: float, a: float, R_v: float, prefactor: float = 1.0) -> float:
    """(3/8) prefactor (R_v L / v_T)(a / rho_i); prefactor 1 = T-134's stored law (Chernoshtanov eq. 17),
    2/3 = the note's section 2(a)."""
    v = thermal_speed_D(T_i_keV)
    return 0.375 * prefactor * (R_v * L / v) * (a / gyroradius_D(T_i_keV, B))


def _g(x: float) -> float:
    return math.exp(x * x) / x


def solve_mach(N: float, mass_ratio: float = 1.0) -> float | None:
    """Larger root of exp(mu M^2)/(sqrt(mu) M) = N, mu = mass_ratio (substitute x = sqrt(mu) M: exp(x^2)/x = N).
    None if N is below the minimum sqrt(2e) (no root)."""
    x0 = 1.0 / math.sqrt(2.0)
    if N < _g(x0):
        return None
    lo, hi = x0, 1.0
    while _g(hi) < N:
        hi *= 1.5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _g(mid) < N:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) / math.sqrt(mass_ratio)


# ---------------------------------------------------------------------------------------------------------------
# One point
# ---------------------------------------------------------------------------------------------------------------
def analyse_point(row: dict, offer: dict | None, B: float) -> dict | None:
    if row is None or row.get("status") != "found":
        return None
    T_i, n_e, tau_req = row["T_i"], row["n_e"], row["tau_E"]
    sp = species_densities(n_e, row["n_ratio"])
    tau_D, logs_D = collision_time("D", sp, T_i)
    out = {"T_i_keV": T_i, "T_e_keV": row["T_e"], "n_e": n_e, "tau_E_req": tau_req,
           "n_species": {k: v[2] for k, v in sp.items()},
           "tau_D": tau_D, "lnL_D": logs_D, "N_req_D": tau_req / tau_D}
    if "He3" in sp:
        tau_He3, logs_He3 = collision_time("He3", sp, T_i)
        out.update(tau_He3=tau_He3, lnL_He3=logs_He3, N_req_He3=tau_req / tau_He3)
    else:
        out.update(tau_He3=None, lnL_He3=None, N_req_He3=None)
    out["ceiling_over_req"] = {f"Ck{ck:g}_Reff{re:.0e}": ck * math.log10(re) / out["N_req_D"]
                               for ck in C_K for re in R_EFF}
    out["ceiling_central"] = CENTRAL[0] * math.log10(CENTRAL[1]) / out["N_req_D"]
    out["ceiling_generous"] = GENEROUS[0] * math.log10(GENEROUS[1]) / out["N_req_D"]
    rho = gyroradius_D(T_i, B)
    skin = electron_skin(n_e)
    out.update(v_T_D=thermal_speed_D(T_i), rho_i=rho, c_over_omega_pe=skin, rho_over_skin=rho / skin)
    flow = {}
    for g, (L, a, R_v) in GEOMETRIES.items():
        r = flow_tau_E(T_i, B, L, a, R_v) / tau_req
        stored = None if offer is None else offer[g]["kinetic_chaotic"]["ratio"]
        flow[g] = {"ion_skin": r, "stored_T134": stored, "electron_skin": r * rho / skin,
                   "note_2_3_ion_skin": r * 2.0 / 3.0, "note_2_3_electron_skin": r * 2.0 / 3.0 * rho / skin}
    out["flow_ratio"] = flow
    M_D_req = solve_mach(out["N_req_D"])
    M_He3_req = solve_mach(out["N_req_He3"], 1.5) if out["N_req_He3"] is not None else None
    M_req = max(m for m in (M_D_req, M_He3_req) if m is not None) if (M_D_req or M_He3_req) else None
    out["corotation"] = {"M_D": M_D_req, "M_He3": M_He3_req, "M_req": M_req,
                         "binding": None if M_req is None else ("He3" if M_req == M_He3_req else "D"),
                         "edge_speed_m_s": None if M_req is None else M_req * out["v_T_D"],
                         "M2_Ti_keV": None if M_req is None else M_req ** 2 * T_i}
    return out


def analyse(screen: dict) -> dict:
    pts = {}
    for fuel in FUELS:
        for B in BS:
            for k in K_ASH:
                for t in TARGETS:
                    try:
                        row = screen["requirements"][fuel]["beta1"][f"B{B:g}"][f"k_ash {k}"][t]["sync_internal"]
                    except KeyError:
                        continue
                    offer = screen["bubble_offer_beta1"].get(fuel, {}).get(f"B{B:g}", {}).get(f"k_ash {k}", {}).get(t)
                    res = analyse_point(row, offer, B)
                    if res is not None:
                        pts[f"{fuel}|B{B:g}|k{k}|{t}"] = res
    return pts


def _span(vals):
    vals = [v for v in vals if v is not None]
    return (min(vals), max(vals)) if vals else (None, None)


def predictions(pts: dict) -> dict:
    def sel(fuel, k="8/3", t="gain3.33"):
        return [pts[f"{fuel}|B{B:g}|k{k}|{t}"] for B in BS if f"{fuel}|B{B:g}|k{k}|{t}" in pts]

    dh = sel("DHe3_50_50")
    P = {}
    nD = [p["N_req_D"] for p in dh]
    lo, hi = _span(nD)
    var = (hi - lo) / lo
    P["P1"] = {"values": nD, "variation": var, "hit": len(nD) == 4 and 50 <= lo and hi <= 100 and var < 0.10}
    nH = [p["N_req_He3"] for p in dh]
    lo, hi = _span(nH)
    P["P2"] = {"values": nH, "hit": 150 <= lo and hi <= 300}
    cat = sel("catDD_b_stored") + sel("catDD_a_burned")
    lo, hi = _span([p["N_req_D"] for p in cat])
    P["P3"] = {"range": [lo, hi], "n_points": len(cat), "hit": len(cat) == 8 and 30 <= lo and hi <= 90}
    allp = list(pts.values())
    cmax = max(p["ceiling_central"] for p in allp)
    gmax = max(p["ceiling_generous"] for p in allp)
    P["P4"] = {"central_max": cmax, "generous_max": gmax, "n_points": len(allp), "hit": cmax < 0.10 and gmax < 0.25}
    dh_all = [p for kk, p in pts.items() if kk.startswith("DHe3_50_50|")]
    lo, hi = _span([p["rho_over_skin"] for p in dh_all])
    P["P5"] = {"range": [lo, hi], "hit": 30 <= lo and hi <= 60}
    m = [p["corotation"]["M_D"] for p in dh]
    lo, hi = _span(m)
    P["P6"] = {"M_D_range": [lo, hi], "M_req_range": list(_span([p["corotation"]["M_req"] for p in dh])),
               "hit": 2.2 <= lo and hi <= 2.8}
    p5 = pts.get("DHe3_50_50|B5|k8/3|gain3.33")
    a = p5["flow_ratio"]["L100_a2_Rv4"]["electron_skin"]
    b = p5["flow_ratio"]["L300_a3_Rv10"]["electron_skin"]
    P["P7"] = {"L100_a2_Rv4": a, "L300_a3_Rv10": b, "hit_L100": 0.1 <= a <= 0.5, "hit_L300": 1.5 <= b <= 5,
               "hit": (0.1 <= a <= 0.5) and (1.5 <= b <= 5)}
    P["pass_mark"] = {"central_max": cmax, "hit": cmax < 0.2}
    return P


def main(argv=None) -> int:
    screen = json.loads(IN_JSON.read_text())
    pts = analyse(screen)
    worst = max(abs(fr["ion_skin"] / fr["stored_T134"] - 1.0)
                for p in pts.values() for fr in p["flow_ratio"].values() if fr["stored_T134"])
    P = predictions(pts)
    res = {"metadata": {
        "test": "T-135", "status": "PRELIMINARY", "script": "scripts/bubble_kinetic_ceiling.py",
        "source_points": "findings/screen_high_beta_layouts.json (T-134), beta 1, sync_internal",
        "composition_route": "species densities from the stored n_ratio of each point (relative to n_e); not recomputed",
        "flow_law_reproduction_max_rel_dev": worst,
        "notes": ("tau_a: momentum-exchange time on all ion species (NRL mixed ion-ion lnL, both at T_i). "
                  "Ceiling ratio = C_k log10(R_eff) / N_req,D. rho_i: thermal deuteron at the vacuum B. "
                  "Flow ratio 'ion_skin' = T-134's stored kinetic_chaotic law (prefactor 1); 'electron_skin' = that "
                  "times rho_i/(c/omega_pe); 'note_2_3_*' = the note's section 2(a) prefactor 2/3. Co-rotation: "
                  "larger root of exp(M^2)/M = N_req,D and exp(1.5 M^2)/(sqrt(1.5) M) = N_req,He3; M_req the larger."),
        "braginskii_check_s": braginskii_check()},
        "predictions": P, "points": pts}
    OUT_JSON.write_text(json.dumps(res, indent=1))
    print(f"T-135: {len(pts)} points; flow-law reproduction max rel dev {worst:.2e}; Braginskii {braginskii_check():.4e} s")
    hdr = ("fuel", "B", "k", "tgt", "T_i", "n_e", "tau_D", "tau_He3", "tau_E", "N_D", "N_He3", "cen", "gen",
           "rho_i", "c/wpe", "rho/skin", "M_D", "M_He3", "M_req", "v_edge", "M2Ti")
    print("\t".join(hdr))
    for kk, p in pts.items():
        f, B, k, t = kk.split("|")
        c = p["corotation"]
        print("\t".join([f, B, k, t] + [f"{x:.4g}" if isinstance(x, float) else str(x) for x in (
            p["T_i_keV"], p["n_e"], p["tau_D"], p["tau_He3"], p["tau_E_req"], p["N_req_D"], p["N_req_He3"],
            p["ceiling_central"], p["ceiling_generous"], p["rho_i"], p["c_over_omega_pe"], p["rho_over_skin"],
            c["M_D"], c["M_He3"], c["M_req"], c["edge_speed_m_s"], c["M2_Ti_keV"])]))
    print("flow ratios (ion skin / electron skin; stored T-134 in brackets)")
    for kk, p in pts.items():
        if "|k8/3|gain3.33" not in kk:
            continue
        print(kk, " ".join(f"{g}: {fr['ion_skin']:.4g} [{fr['stored_T134']}] / {fr['electron_skin']:.4g}"
                           for g, fr in p["flow_ratio"].items()))
    print("lnL_D sample:", json.dumps(pts["DHe3_50_50|B10|k8/3|gain3.33"]["lnL_D"]))
    print(json.dumps(P, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
