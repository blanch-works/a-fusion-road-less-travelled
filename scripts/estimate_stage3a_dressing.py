"""Estimate of the plasma's own field at the beat ``(2 omega, 2 k_perp)`` and what it does to the S3/S3b ion sink (Fable).

Raised by Astra in Council 6.  The S3/S3b test ions move in the prescribed fundamental only.  In a plasma the
beat of the wave with itself also bunches the ions collectively; that charge makes a field ``phi_2`` at
``(2 omega, 2 k)`` which acts back on every ion *linearly*, at the same resonance ``2 omega = j Omega_s`` and
at the same order ``a^2`` as the bare second-order kick.  (In weak-turbulence terms the test particles give the
direct term, ``Im chi3``; the term ``-chi2 chi2 / eps(2 omega, 2 k)`` is missing.)

No simulation: Bessel functions and the Maxwellian susceptibility in a uniform field (seconds).

1. Bare coupling.  Second-order canonical perturbation theory for an ion in ``phi_1 cos(k x - omega t)`` and a
   uniform field gives the resonant term ``G_j(z) cos(2 k X + j phi - 2 omega t)`` with ``z = k rho`` and

       G_j(z) = (1/z) sum_{n+m=j} [m J_n'(z) J_m(z) - n J_n(z) J_m'(z)] / (n - omega/Omega_s).

   Benchmark: ``G_j^2`` against the first-crossing kick variance of the S3b campaign, velocity sample by
   velocity sample (the dependence on ``k rho``; the absolute size needs the resonance-crossing integral).

2. Linear coupling of the same ion to ``phi_2``: ``J_j(2 z)``.  The resonant species answers the beat with a
   field that cancels the part of the bare pattern that is proportional to ``J_j(2 z)`` over the Maxwellian.
   With ``rho_c`` the correlation of ``G_j`` and ``J_j(2 z)`` (weight ``z exp(-z^2/z_t^2)``) and
   ``s = chi_res / eps`` (resonant-harmonic susceptibility of the absorbing species over the full dielectric
   function at the beat),

       Var_dressed / Var_bare = (1 - rho_c^2) + rho_c^2 |1 - s|^2 ,

   which tends to ``1 - rho_c^2`` when the resonant species dominates ``eps`` (it does: ``|chi_res| = 20-110``).
   Sources of ``phi_2`` other than the resonant bunching (non-resonant second-order response) are dropped;
   they enter at relative order ``|eps - chi_res| / |chi_res|``.

3. Where the power of ``phi_2`` goes: other ion species ``Im chi_other |s|^2 rho_c^2`` and electrons
   ``Im chi_e |s|^2 rho_c^2`` (Landau damping; non-relativistic Maxwellian for ``k_par > 2 omega / c``, zero
   below, which is an upper bound), against ``Im chi_res`` for the bare sink.  Averaged over the parallel
   spectrum of the beat, ``exp(-k_par^2 sigma_z^2)`` for ``psi^2 = exp(-z^2 / 2 sigma_z^2)``.

4. The gate arithmetic of S3b repeated with the ion coefficient multiplied by the estimated factor.

5. Loss-cone boundary term (Neon, Council 6), as a check of the direct measurement in the analysis script.
   The kick changes ``K_perp`` at fixed ``K_par``; per crossing and in the flux-weighted measure
   ``exp(-K/T) dK_perp dK_par`` the mean kick is ``d Dt / dK_perp`` with ``Dt = <dK_1^2> / 2``.  For the confined
   class ``K_perp >= K_lc = K_par / (R - 1)`` the net heating is the bulk term ``(1/T) int_C exp(-K/T) Dt``
   minus ``int dK_par exp(-(K_par + K_lc)/T) Dt(K_lc, K_par)``.  Model: ``Dt = G_j(k rho)^2 H(K_par)`` with
   ``log H`` a quadratic in ``log K_par`` fitted to the campaign's velocity samples.

Items 2-4 are a local estimate (uniform field, the beat's own axial profile, Maxwellian), not a calculation in
the mirror.  Usage:  python scripts/estimate_stage3a_dressing.py
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import ive, jv, jvp, wofz

from opentrap.species import C_LIGHT, EPS0, ev_to_joule, make_species

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from analyse_stage3a_multibounce import MERIT_MARK, MERIT_WEIGHT, merged_main, merit, ratio_for_merit  # noqa: E402
B0 = 10.0
DENSITY = {"p": 8.5e19, "B11": 1.5e19}
T_ION_EV, T_E_EV = 3.0e5, 1.5e5
SPECIES_OF = {"B5": "B11", "P7": "p"}
K_PERP = {"B5": 806.0, "P7": 625.0}          # [1/m], the global modes of S3
MIRROR_RATIO = {"B5": 5.0, "P7": 2.0}


def plasma_z(zeta: complex) -> complex:
    return 1j * math.sqrt(math.pi) * wofz(zeta)


def bare_coupling(z: np.ndarray, j: int, w_over_om: float, n_max: int = 40) -> np.ndarray:
    """Resonant second-order coupling ``G_j(k rho)`` (up to a factor independent of ``rho``)."""
    z = np.asarray(z, dtype=float)
    out = np.zeros_like(z)
    for n in range(-n_max, n_max + 1):
        m = j - n
        out += (m * jvp(n, z) * jv(m, z) - n * jv(n, z) * jvp(m, z)) / (n - w_over_om)
    return out / z


def overlap(j: int, w_over_om: float, z_t: float, n: int = 6000) -> dict:
    """Correlation of ``G_j(z)`` with ``J_j(2 z)`` over a Maxwellian in ``v_perp`` (``z_t = k v_th / Omega``)."""
    z = np.linspace(0.02, 6.0 * z_t, n)
    w = z * np.exp(-(z / z_t) ** 2)
    g, lin = bare_coupling(z, j, w_over_om), jv(j, 2.0 * z)
    gg, ll, gl = float(np.sum(w * g * g)), float(np.sum(w * lin * lin)), float(np.sum(w * g * lin))
    cum = np.cumsum(w * g * g) / gg
    q = [float(z[np.searchsorted(cum, x)]) for x in (0.1, 0.5, 0.9)]
    return {"rho_c": gl / math.sqrt(gg * ll), "z": z, "G": g, "J": lin,
            "bare_heating_k_rho_10_50_90": q, "bare_heating_Kperp_over_T_10_50_90": [(x / z_t) ** 2 for x in q]}


def chi_maxwellian(name: str, omega: float, k_perp: float, k_par: float, T_eV: float = T_ION_EV,
                   density: float | None = None, n_max: int = 60) -> tuple[complex, dict[int, complex]]:
    """Electrostatic susceptibility of a magnetised Maxwellian species and its terms by harmonic."""
    sp = make_species(name, DENSITY[name] if density is None else density, T_eV=T_eV, mass_mode="real")
    om_c = abs(sp.charge) * B0 / sp.mass
    vt = math.sqrt(2.0 * ev_to_joule(T_eV) / sp.mass)
    lam = 0.5 * (k_perp * vt / om_c) ** 2
    pref = sp.density * sp.charge ** 2 / (EPS0 * ev_to_joule(T_eV) * (k_perp ** 2 + k_par ** 2))
    z0 = omega / (k_par * vt)
    terms = {n: pref * ive(n, lam) * z0 * plasma_z((omega - n * om_c) / (k_par * vt)) for n in range(-n_max, n_max + 1)}
    return pref + sum(terms.values()), terms


def chi_electron(omega: float, k_perp: float, k_par: float) -> complex:
    """Electrons at the beat: cold perpendicular polarisation and parallel inertia; Landau damping from a
    non-relativistic Maxwellian only where the parallel phase velocity is below ``c`` (an upper bound)."""
    n_e = DENSITY["p"] + 5.0 * DENSITY["B11"]
    e = make_species("e", n_e, T_eV=T_E_EV, mass_mode="real")
    wpe2 = n_e * e.charge ** 2 / (EPS0 * e.mass)
    om_e = abs(e.charge) * B0 / e.mass
    k2 = k_perp ** 2 + k_par ** 2
    re = wpe2 / om_e ** 2 * k_perp ** 2 / k2 - wpe2 / omega ** 2 * k_par ** 2 / k2
    im = 0.0
    if omega / k_par < C_LIGHT:
        vt = math.sqrt(2.0 * ev_to_joule(T_E_EV) / e.mass)
        zeta = omega / (k_par * vt)
        im = n_e * e.charge ** 2 / (EPS0 * ev_to_joule(T_E_EV) * k2) * zeta * math.sqrt(math.pi) * math.exp(-zeta * zeta)
    return complex(re, im)


def dressing_at(case_species: str, j: int, omega: float, k_perp: float, k_par: float, rho_c: float) -> dict:
    """Susceptibilities at the beat ``(2 omega, 2 k_perp, k_par)`` and the dressed absorption by species."""
    chis, res = {}, 0j
    for name in ("p", "B11"):
        c, terms = chi_maxwellian(name, 2.0 * omega, 2.0 * k_perp, k_par)
        chis[name] = c
        if name == case_species:
            res = terms[j]
    chi_e = chi_electron(2.0 * omega, 2.0 * k_perp, k_par)
    eps = 1.0 + chi_e + chis["p"] + chis["B11"]
    s = res / eps
    other = "p" if case_species == "B11" else "B11"
    bare = res.imag
    return {"k_par": k_par, "chi_e": chi_e, "chi_p": chis["p"], "chi_B11": chis["B11"], "chi_res": res, "eps": eps,
            "one_minus_s_abs": abs(1.0 - s), "variance_factor": (1.0 - rho_c ** 2) + rho_c ** 2 * abs(1.0 - s) ** 2,
            "bare_absorption": bare,
            "dressed_resonant_species": bare * ((1.0 - rho_c ** 2) + rho_c ** 2 * abs(1.0 - s) ** 2),
            "dressed_other_ions": chis[other].imag * rho_c ** 2 * abs(s) ** 2,
            "dressed_electrons": chi_e.imag * rho_c ** 2 * abs(s) ** 2}


def loss_cone_boundary(k_perp_T: np.ndarray, k_par_T: np.ndarray, var: np.ndarray, j: int, w_over_om: float, z_t: float,
                       mirror_ratio: float, p_min: float = 0.0) -> dict:
    """Bulk and boundary terms of the net heating of the confined class from ``Dt = G_j^2 H(K_par)``.

    ``k_perp_T``, ``k_par_T``: midplane energies of the velocity samples over ``T``; ``var``: their first-crossing
    kick variance.  ``p_min`` cuts the class at low pitch as the campaign ensemble does (0 for no cut).
    """
    zz = np.linspace(0.02, 6.5 * z_t, 12000)
    g2 = bare_coupling(zz, j, w_over_om) ** 2
    big = var > 1e-3 * var.max()
    h = var[big] / np.interp(z_t * np.sqrt(k_perp_T[big]), zz, g2)
    x = np.log(k_par_T[big])
    coef = np.polyfit(x, np.log(h), 2, w=np.sqrt(var[big] / var.max()) + 0.05)
    lo, hi = float(k_par_T[big].min()), float(k_par_T[big].max())
    h_of = lambda kl: math.exp(np.polyval(coef, math.log(min(max(kl, lo), hi))))        # noqa: E731
    kp = np.linspace(1e-3, 14.0, 2800)
    gk = np.interp(z_t * np.sqrt(kp), zz, g2)
    kl_grid = np.linspace(1e-3, 14.0, 1400)
    dkp, dkl = kp[1] - kp[0], kl_grid[1] - kl_grid[0]
    bulk = bnd = full = 0.0
    for kl in kl_grid:
        w = h_of(kl) * math.exp(-kl)
        k_lc = kl / (mirror_ratio - 1.0)
        k_hi = kl / p_min ** 2 if p_min > 0.0 else math.inf
        sel = (kp >= k_lc) & (kp <= k_hi)
        bulk += w * float(np.sum(np.exp(-kp[sel]) * gk[sel])) * dkp * dkl
        bnd += w * math.exp(-k_lc) * float(np.interp(k_lc, kp, gk)) * dkl
        full += w * float(np.sum(np.exp(-kp) * gk)) * dkp * dkl
    pred = np.interp(z_t * np.sqrt(k_perp_T), zz, g2) * np.array([h_of(v) for v in k_par_T])
    return {"mirror_ratio": mirror_ratio, "p_min": p_min, "bulk_over_filled_total": bulk / full,
            "boundary_over_filled_total": bnd / full, "net_over_bulk": (bulk - bnd) / bulk,
            "fit_rms_residual_log": float((np.log(h) - np.polyval(coef, x)).std()),
            "model_over_measured_total_variance": float(pred.sum() / var.sum())}


def ratio_at(p_ch: float, c_ion: float, c_e: float) -> float:
    x = 2.0 * p_ch / (c_e + math.sqrt(c_e ** 2 + 4.0 * c_ion * p_ch))
    return c_ion * x / c_e


def _c(v):
    return [v.real, v.imag] if isinstance(v, complex) else v


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=REPO / "findings" / "stage3a_multibounce.json")
    ap.add_argument("--reading", type=Path, default=REPO / "findings" / "stage3a_multibounce_reading.json")
    ap.add_argument("--s3", type=Path, default=REPO / "findings" / "stage3a_testparticle_reading.json")
    ap.add_argument("--raw", type=Path, default=REPO / "findings_raw" / "stage3a_multibounce_raw")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_dressing_estimate.json")
    args = ap.parse_args()
    res = json.loads(args.results.read_text(encoding="utf-8"))
    reading = json.loads(args.reading.read_text(encoding="utf-8"))
    s3 = json.loads(args.s3.read_text(encoding="utf-8"))
    out: dict = {"metadata": {"description": "Estimate of the dielectric dressing of the second-order ion kick at the beat "
                                             "(2 omega, 2 k_perp): uniform field, Maxwellian, the beat's own axial spectrum",
                              "status": "estimate, not a calculation in the mirror"}, "cases": {}}
    for case, cd in res["cases"].items():
        name = SPECIES_OF[case.split("-")[0]]
        fr = cd["frequencies"]
        j, omega, sigma_z = int(round(fr["j"])), fr["omega"], cd["sigma_z"]
        k_perp = K_PERP[case.split("-")[0]]
        sp = make_species(name, DENSITY[name], T_eV=T_ION_EV, mass_mode="real")
        om_s = fr["Om_s0"]
        z_t = k_perp * math.sqrt(2.0 * ev_to_joule(T_ION_EV) / sp.mass) / om_s
        ov = overlap(j, omega / om_s, z_t)
        rho_c = ov["rho_c"]
        print(f"\n{case}: {name}, j = {j}, omega/Omega_s = {omega / om_s:.4f}, k rho_t = {z_t:.2f}, sigma_z = {sigma_z} m")
        print(f"  overlap of the bare coupling with the linear one over the Maxwellian: rho_c = {rho_c:+.3f}; 1 - rho_c^2 = {1 - rho_c ** 2:.3f}")
        entry: dict = {"species": name, "j": j, "k_perp": k_perp, "k_rho_t": z_t, "rho_c": rho_c,
                       "strong_screening_limit": 1.0 - rho_c ** 2,
                       "bare_heating_k_rho_10_50_90": ov["bare_heating_k_rho_10_50_90"],
                       "bare_heating_Kperp_over_T_10_50_90": ov["bare_heating_Kperp_over_T_10_50_90"]}
        # benchmark of the bare coupling against the campaign (first-crossing kick variance by velocity sample)
        m = merged_main(args.raw, case, "1/8")                             # None without the raw files (not in git)
        if m is not None:
            ok = (m["n_cross"] >= 1) & (m["twin"] == 0)
            d1 = (m["k_hist"][ok, 1] - m["k_hist"][ok, 0]) / m["T_J"]
            ids, first, inv = np.unique(m["i_v"][ok], return_index=True, return_inverse=True)
            var = np.bincount(inv, weights=d1 * d1) / np.bincount(inv)
            zz = k_perp * m["v_perp0"][ok][first] / om_s
            g2, l2 = np.interp(zz, ov["z"], ov["G"] ** 2), np.interp(zz, ov["z"], ov["J"] ** 2)
            rank = lambda a: np.argsort(np.argsort(a))                     # noqa: E731
            edges = np.quantile(zz, np.linspace(0.0, 1.0, 9))
            bins = []
            for lo, hi in zip(edges[:-1], edges[1:]):
                sel = (zz >= lo) & (zz <= hi)
                bins.append({"k_rho": float(zz[sel].mean()), "measured": float(var[sel].mean() / var.mean()),
                             "G2": float(g2[sel].mean() / g2.mean()), "J2": float(l2[sel].mean() / l2.mean())})
            entry["benchmark"] = {"n_velocity_samples": int(len(zz)),
                                  "rank_correlation_with_G2": float(np.corrcoef(rank(var), rank(g2))[0, 1]),
                                  "rank_correlation_with_J2": float(np.corrcoef(rank(var), rank(l2))[0, 1]), "bins": bins}
            print(f"  benchmark, kick variance by velocity sample against G_j^2: rank correlation {entry['benchmark']['rank_correlation_with_G2']:+.2f} "
                  f"(against J_j(2 k rho)^2: {entry['benchmark']['rank_correlation_with_J2']:+.2f})")
            print("    k rho: measured | G^2 (each over its mean):  " + ";  ".join(f"{b['k_rho']:.1f}: {b['measured']:.2f} | {b['G2']:.2f}" for b in bins))
            kp_t = 0.5 * m["mass"] * m["v_perp0"][ok][first] ** 2 / m["T_J"]
            kl_t = m["pitch0"][ok][first] ** 2 * kp_t
            r_m = MIRROR_RATIO[case.split("-")[0]]
            entry["loss_cone_model"] = [loss_cone_boundary(kp_t, kl_t, var, j, omega / om_s, z_t, r_m, pm) for pm in (0.25, 0.0)]
            print("  loss-cone boundary term from the fitted kick, net heating of the confined class over its bulk term: "
                  + ";  ".join(f"pitch above {e_['p_min']}: {e_['net_over_bulk']:+.3f}" for e_ in entry["loss_cone_model"])
                  + f"   (R = {r_m:.0f}; fit residual {entry['loss_cone_model'][0]['fit_rms_residual_log']:.2f} in log)")
        # the beat's parallel spectrum, exp(-k^2 sigma_z^2)
        ks = np.linspace(0.05, 4.0, 160) / sigma_z
        wk = np.exp(-(ks * sigma_z) ** 2)
        rows = [dressing_at(name, j, omega, k_perp, float(k), rho_c) for k in ks]
        avg = {key: float(np.sum(wk * np.array([r[key] for r in rows])) / np.sum(wk))
               for key in ("bare_absorption", "dressed_resonant_species", "dressed_other_ions", "dressed_electrons", "one_minus_s_abs")}
        factor = avg["dressed_resonant_species"] / avg["bare_absorption"]
        fuel = (avg["dressed_resonant_species"] + avg["dressed_other_ions"]) / avg["bare_absorption"]
        k_c = 2.0 * omega / C_LIGHT
        entry.update({"k_par_luminal_cutoff": k_c, "share_of_beat_spectrum_above_cutoff": float(math.erfc(k_c * sigma_z)),
                      "spectrum_average": avg, "resonant_species_factor": factor, "all_fuel_ions_factor": fuel,
                      "nonlinear_ion_to_electron": (avg["dressed_resonant_species"] + avg["dressed_other_ions"]) / avg["dressed_electrons"]
                      if avg["dressed_electrons"] > 0 else None,
                      "at_k_par": [{k: _c(v) for k, v in dressing_at(name, j, omega, k_perp, x / sigma_z, rho_c).items()} for x in (0.35, 0.71, 1.41)]})
        print("  at the beat, k_par = 0.71/sigma_z: " +
              ", ".join(f"{k} = {complex(*v) if isinstance(v, list) else v:.1f}" for k, v in entry["at_k_par"][1].items() if k in ("chi_res", "eps", "chi_p", "chi_B11", "chi_e")))
        print(f"  averaged over the beat spectrum: |1 - s| = {avg['one_minus_s_abs']:.2f}; ion sink of the resonant species x {factor:.2f}; "
              f"with the other ion species heated by phi_2: x {fuel:.2f}; nonlinear ion : electron = "
              + (f"{entry['nonlinear_ion_to_electron']:.0f}" if entry["nonlinear_ion_to_electron"] else "no electron resonance in the spectrum"))
        # gate arithmetic with the dressed coefficient
        c_e = s3["cases"][case]["c_e_W_m2"]
        c_ion = reading["cases"][case]["two_waves"]["c_ion_used_W_m2"]
        gate = []
        for t in reading["cases"][case]["two_waves"]["throughput_full_persistence"]:
            gate.append({"label": t["label"], "P_ch_W_m2": t["P_ch_W_m2"], "bare": ratio_at(t["P_ch_W_m2"], c_ion, c_e),
                         "dressed": ratio_at(t["P_ch_W_m2"], factor * c_ion, c_e),
                         "strong_screening_limit": ratio_at(t["P_ch_W_m2"], (1.0 - rho_c ** 2) * c_ion, c_e)})
        w_m = MERIT_WEIGHT[case.split("-")[0]]
        for g, t in zip(gate, reading["cases"][case]["two_waves"]["throughput_full_persistence"]):
            g["merit_bare"], g["merit_dressed"] = merit(g["bare"], w_m), merit(g["dressed"], w_m)
            g["dressed_two_waves"] = ratio_at(g["P_ch_W_m2"], t["two_waves_measured"]["g"] * factor * c_ion, c_e)
            g["dressed_many_waves"] = ratio_at(g["P_ch_W_m2"], t["many_waves_extrapolated"]["g"] * factor * c_ion, c_e)
        entry["gate_one_wave"] = gate
        conf = reading["cases"][case]["confined_ions"]
        kept = conf["concentration"]["heating_kept_estimate"] if c_ion > 0.0 else None
        if kept is not None:                                               # same wave diffusion at a given ion power, so the factors multiply
            r_f = ratio_at(gate[0]["P_ch_W_m2"], factor * kept * c_ion, c_e)
            entry["dressed_and_flattened_full_power"] = {"heating_kept_estimate": kept, "ion_to_electron": r_f, "merit": merit(r_f, w_m)}
        r_mark = ratio_for_merit(MERIT_MARK, w_m)
        entry["net_share_needed_for_merit_mark"] = {
            "merit": MERIT_MARK, "ion_to_electron": r_mark,
            "dressed": {g["label"]: r_mark * (1.0 + r_mark) * c_e ** 2 / (factor * conf["confined"]["c_ion_W_m2"] * g["P_ch_W_m2"]) for g in gate[:2]}}
        print("  ion : electron, one wave, confined ions, bare -> dressed (merit): "
              + ";  ".join(f"{g['label']}: {g['bare']:.1f} -> {g['dressed']:.1f} ({g['merit_bare']:+.2f} -> {g['merit_dressed']:+.2f})" for g in gate))
        print(f"  dressed, full power, two waves (measured factor) / many (extrapolated): {gate[0]['dressed_two_waves']:.1f} / {gate[0]['dressed_many_waves']:.1f}")
        if kept is not None:
            d_f = entry["dressed_and_flattened_full_power"]
            print(f"  with the flattening estimate as well (heating kept {kept:.2f}), full power: {d_f['ion_to_electron']:.1f} (merit {d_f['merit']:+.2f})")
        print(f"  share of the bulk confined term needed for a merit of {MERIT_MARK} (ratio {r_mark:.1f}), dressed: "
              + ";  ".join(f"{k}: {v:.3f}" for k, v in entry["net_share_needed_for_merit_mark"]["dressed"].items()))
        if c_ion > 0.0:
            entry["P_for_ratio_20_W_m2"] = {"bare": 420.0 * c_e ** 2 / c_ion, "dressed": 420.0 * c_e ** 2 / (factor * c_ion)}
            print(f"  power for a ratio of 20: {entry['P_for_ratio_20_W_m2']['bare'] / 1e6:.2f} -> {entry['P_for_ratio_20_W_m2']['dressed'] / 1e6:.2f} MW/m^2")
        else:
            entry["P_for_ratio_20_W_m2"] = None                            # no net ion sink for the confined class
        out["cases"][case] = entry
    args.out.write_text(json.dumps(out, indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
