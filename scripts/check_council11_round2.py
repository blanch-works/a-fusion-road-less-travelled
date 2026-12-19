"""Council 11, Round 2: the chair's checks of the members' decision-relevant claims (lab record T-128, ledger check 37).

Independent of the members' own scratch scripts. Seconds of CPU; writes findings/council11_round2_checks.json.

(a) In-flight D-T burn of a 1 MeV triton while it slows down: Bosch-Hale T(d,n) cross-section, beam on a
    Maxwellian deuteron target (exact isotropic average), Stix slowing-down (electron and ion drag).
    Checks Fable V2.1/V2.2: burn-up, and how much of it happens early (above 400 keV, 250 keV).
(b) Share of isotropic births inside a mirror's loss cone at the midplane, 1 - sqrt(1 - 1/R).
    Bears on Astra's direction 1 (prompt export of 14.7 MeV protons from a mirror).
(c) Helium dilution time in a p-B11 batch burn at the reference case. Bears on Astra P.3 ("milliseconds").
(d) Magnetic drift frequency in a dipole, omega_d = 3 W / (q B r^2) (equatorial), and the E x B speed of
    an m = 1 perturbation. Checks Fable V2.5.
(e) Rotating plasma, T_e = T_i: outward potential of a trace species in units of m_u Omega^2 r^2 / 2 is A - Z.
(f) Fable's 0-D ratios (driven plant, products kept in or exported), re-evaluated from the stated model.
(g) Energy per D-D reaction in the helium-catalysed cycle, tritium stored or discarded.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

AMU = 1.66053907e-27
E_CH = 1.602176634e-19
M_T = 3.01550 * AMU
M_D = 2.01355 * AMU
MU_TD = M_T * M_D / (M_T + M_D)
OUT = Path(__file__).resolve().parents[1] / "findings" / "council11_round2_checks.json"


def sigma_dt_m2(ecm_kev):
    """Bosch & Hale (1992) T(d,n)He4 cross-section, centre-of-mass energy in keV, result in m^2."""
    e = np.asarray(ecm_kev, float)
    bg = 34.3827
    a = (6.927e4, 7.454e8, 2.050e6, 5.2002e4, 0.0)
    b = (6.38e1, -9.95e-1, 6.981e-5, 1.728e-4)
    s_lo = (a[0] + e * (a[1] + e * (a[2] + e * (a[3] + e * a[4])))) / (1 + e * (b[0] + e * (b[1] + e * (b[2] + e * b[3]))))
    bh = (-8.4127e-3, 4.7983e-6, -1.0748e-9, 8.5184e-14)
    s_hi = -1.4714e6 / (1 + e * (bh[0] + e * (bh[1] + e * (bh[2] + e * bh[3]))))
    s = np.where(e <= 550.0, s_lo, s_hi)
    with np.errstate(over="ignore"):
        return s / (e * np.exp(bg / np.sqrt(e))) * 1e-31  # mb -> m^2


def sv_beam(et_kev: float, td_kev: float) -> float:
    """<sigma v> of a triton of lab energy et_kev on an isotropic Maxwellian of deuterons at td_kev."""
    vb = math.sqrt(2 * et_kev * 1e3 * E_CH / M_T)
    u = math.sqrt(2 * td_kev * 1e3 * E_CH / M_D)
    v = np.linspace(1e3, vb + 8 * u, 6000)
    ecm = 0.5 * MU_TD * v**2 / E_CH / 1e3
    w = np.exp(-(((v - vb) / u) ** 2)) - np.exp(-(((v + vb) / u) ** 2))
    return float(np.trapezoid(sigma_dt_m2(ecm) * v**2 * w, v) / (vb * u * math.sqrt(math.pi)))


def triton_burn(n_d: float, n_he3: float, te: float, ti: float, ln_l: float = 17.0, e0: float = 1000.0) -> dict:
    n_e = n_d + 2 * n_he3
    tau_s = 6.27e8 * 3 * (te * 1e3) ** 1.5 / (n_e * 1e-6 * ln_l)  # Spitzer slowing time, s
    s = (n_d / n_e) / 2.0136 + (n_he3 / n_e) * 4 / 3.016
    e_c = 14.8 * te * 3 * s ** (2 / 3)  # critical energy, keV
    e_stop = 1.5 * ti
    e = np.geomspace(e0, e_stop, 800)
    dedt = (2 * e / tau_s) * (1 + (e_c / e) ** 1.5)  # keV/s
    burn_per_kev = np.array([n_d * sv_beam(x, ti) for x in e]) / dedt
    de = -np.diff(e)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (burn_per_kev[1:] + burn_per_kev[:-1]) * de)])
    t = np.concatenate([[0.0], np.cumsum(de / (0.5 * (dedt[1:] + dedt[:-1])))])
    total = float(cum[-1])
    early = {}
    for ek in (600, 400, 250, 150):
        i = int(np.searchsorted(-e, -ek))
        early[str(ek)] = {"share_of_burn_above": round(float(cum[i] / total), 3), "time_s": round(float(t[i]), 3)}
    return {
        "n_D": n_d, "n_He3": n_he3, "T_e_keV": te, "T_i_keV": ti, "lnLambda": ln_l,
        "tau_s_s": round(tau_s, 3), "E_crit_keV": round(e_c, 1),
        "burn_up": round(1 - math.exp(-total), 4), "time_to_1.5Ti_s": round(float(t[-1]), 3), "early": early,
    }


def main() -> None:
    res: dict = {"metadata": {
        "script": "scripts/check_council11_round2.py",
        "status": "PRELIMINARY: chair's verification arithmetic for Council 11 Round 2; slowing-down without the "
                  "thermal-ion energy terms (E >> T_i only), one Coulomb logarithm, cold electrons in the drag "
                  "formula; vacuum-dipole drift formula",
    }}

    # (a) triton in-flight burn
    res["a_triton_burn"] = [
        triton_burn(2e20, 0.0, 30, 41),
        triton_burn(2e20, 0.3e20, 30, 41),
        triton_burn(1e20, 1e20, 60, 60),
    ]

    # (b) loss-cone share of isotropic births at the midplane
    res["b_loss_cone_share"] = {str(r): round(1 - math.sqrt(1 - 1 / r), 4) for r in (2, 3, 5, 10, 20)}

    # (c) p-B11 batch burn: helium dilution time at the reference case
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from pb0d_fast import maxwellian_sv  # cm^3/s, Wang 2026 S-factor fit

    sv = maxwellian_sv(300.0) * 1e-6
    n_p, n_b = 8.5e19, 1.5e19
    n_e = n_p + 5 * n_b
    s_alpha = 3 * n_p * n_b * sv
    res["c_pB11_helium_dilution"] = {
        "sv_300keV_m3s": sv, "alpha_source_m3s": s_alpha, "n_e": n_e,
        "time_to_He_over_ne_s": {str(f): round(f * n_e / s_alpha, 3) for f in (0.01, 0.03, 0.05, 0.10)},
    }

    # (d) dipole drift resonance, Kesner-like geometry
    r_p, b_p = 10.3, 2.1
    drift = {}
    for name, w_mev, z in (("T 1 MeV", 1.0, 1), ("alpha 3.6 MeV", 3.6, 2), ("p 3 MeV", 3.0, 1),
                           ("p 14.7 MeV", 14.7, 1), ("D thermal 3/2*41 keV", 0.0615, 1)):
        omega = 3 * w_mev * 1e6 / (z * b_p * r_p**2)
        drift[name] = round(omega / (2 * math.pi) / 1e3, 3)  # kHz
    v_exb = 1 * 2200.0 / (r_p * b_p)
    res["d_dipole_drift"] = {
        "R_p_m": r_p, "B_T": b_p, "f_drift_kHz": drift,
        "ExB_speed_m_s_at_2.2kV_m1": round(v_exb, 1),
        "nonresonant_excursion_mm": round(1e3 * v_exb / (2 * math.pi * drift["T 1 MeV"] * 1e3), 2),
        "W_perp_ratio_at_2Rp_conserved_mu": 1 / 8,
    }

    # (e) rotation: outward potential in units of m_u Omega^2 r^2 / 2 at T_e = T_i (e phi = m_D Omega^2 r^2 / 4)
    res["e_rotation_A_minus_Z"] = {s: a - z for s, a, z in (("p", 1, 1), ("D", 2, 1), ("T", 3, 1), ("He3", 3, 2), ("He4", 4, 2))}

    # (f) Fable's 0-D ratios, re-evaluated
    rows = []
    for frad in (0.41, 0.55):
        for eo, ei in ((0.4, 0.7), (0.6, 0.8), (0.8, 0.9)):
            x = (eo - 0.2) / (1 / ei - eo)
            rows.append({"f_rad": frad, "eta_out": eo, "eta_heat": ei, "ntau_over_ignition": round((1 - frad) / (x + 1 - frad), 3)})
        x = (0.8 - 0.2) / (1 / 0.8 - 0.4)
        rows.append({"f_rad": frad, "products_exported_eta_dc": 0.8, "ntau_over_ignition": round((1 - frad) / (x - frad), 3)})
    res["f_driven_plant_net_0.2"] = rows

    # (g) helium-catalysed D-D: MeV per D-D reaction
    dd_t, dd_he3, dhe3 = 4.03, 3.27, 18.35
    res["g_MeV_per_DD"] = {"T_stored_to_He3": round((dd_t + dd_he3 + 2 * dhe3) / 2, 2),
                           "T_discarded": round((dd_t + dd_he3 + dhe3) / 2, 2)}

    OUT.write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
