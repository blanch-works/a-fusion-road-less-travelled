"""Stage 2A: Full 3x3 Electromagnetic Falsification Check on Stage-1 G4 Candidates (beta = 0.220).

Compares Electrostatic (N-3 OFF), Electrostatic + Baldwin N-3 (N-3 ON), and FULL 3x3
Hot-Plasma Electromagnetic Dispersion (disp_em.py, full Maxwell + ion/electron finite-beta)
across all key Stage-1 candidates:
  1. Realistic Mirror f_alpha (R = 5, flat_secondary, full Eq. 7): n = 3, 5, 6, 8, 11, 13
  2. Compact Mirror f_alpha (R = 2, flat_secondary, full Eq. 7): n = 5, 7, 11, 13
  3. Gaussian Ring (true <E> = 2.90 MeV AND unscaled 3.81 MeV): n = 3, 5, 7, 9, 11, 13

Reports exact shift in (k_perp*rho_p, Re(w)/Om_p, gamma/Om_p, f_p, f_B, f_e, W_B/W_E, longitudinal_frac).
Saves machine-readable results to ``findings/stage2a_em_results.json``.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import time
import numpy as np

from opentrap.disp_em import ElectromagneticDispersion, EMRootResult
from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import SeparableGaussianRing
from opentrap.scan import build_pb11_reactor_entries, coherent_species_shares, find_best_unstable_root_near_harmonic

OUT_JSON = Path(__file__).resolve().parents[1] / "findings" / "stage2a_em_results.json"


def _find_best_em_root_near_harmonic(
    disp_em: ElectromagneticDispersion,
    disp_es_n3: ElectrostaticDispersion,
    n_harm: int,
    k_par: float = 0.3,
    k_perp_rho_p_range: tuple[float, float] = (1.0, 18.0),
) -> tuple[dict | None, EMRootResult | None]:
    """Find best ES+N3 root and best full-EM root (scanning both near ES+N3 k_perp and broader k_perp)."""
    sp_p = next(e.species for e in disp_em.entries if e.species.name == "p")
    sp_a = next(e.species for e in disp_em.entries if e.species.name == "alpha")
    Om_p = sp_p.omega_c(disp_em.B0)
    Om_a = sp_a.omega_c(disp_em.B0)
    rho_p = sp_p.rho_t(disp_em.B0)
    w_target = n_harm * Om_a

    # First get ES+N3 baseline root
    r_es = find_best_unstable_root_near_harmonic(
        disp_es_n3, n_harm, k_par=k_par, k_perp_rho_p_range=k_perp_rho_p_range, n_k_scan=60, gamma_seed_fracs=(0.002, 0.012)
    )
    es_info = None
    k_seeds: list[float] = []
    w_seeds: list[complex] = [complex(w_target, 0.003 * Om_p), complex(w_target, 0.015 * Om_p)]

    if r_es is not None and r_es.omega.imag > 0.0:
        sh = coherent_species_shares(r_es)
        es_info = {
            "k_perp_rho_p": r_es.k_perp * rho_p,
            "omega_re_over_Omp": r_es.omega.real / Om_p,
            "gamma_over_Omp": r_es.omega.imag / Om_p,
            "f_p": sh["f_p"],
            "f_B": sh["f_B"],
            "f_e": sh["f_e"],
            "M_proxy": sh["M_proxy"],
        }
        # Scan finely around ES+N3 k_perp (EM can shift k_perp down or up by 10-40%!)
        for fac in (0.65, 0.75, 0.85, 0.92, 0.97, 1.0, 1.03, 1.08, 1.18, 1.30):
            k_seeds.append(r_es.k_perp * fac)
        w_seeds.insert(0, r_es.omega)

    # Also add a coarse broad k_perp sweep to catch any EM-shifted crossing not present in ES+N3!
    for kr in np.linspace(k_perp_rho_p_range[0], min(k_perp_rho_p_range[1], 14.0), 18):
        k_seeds.append(float(kr) / rho_p)

    best_em: EMRootResult | None = None
    best_gamma = 0.0

    for kp in k_seeds:
        if kp <= 0.0:
            continue
        for ws in w_seeds:
            r = disp_em.solve_root(ws, kp, k_par, sv_tol=1e-9, max_iter=55)
            if not r.converged:
                continue
            if r.closure_rel_error > 1e-8:
                continue
            if r.omega.real <= 0.0 or r.omega.imag <= best_gamma:
                continue
            if abs(r.omega.real - w_target) > 0.45 * Om_a:
                continue
            best_gamma = r.omega.imag
            best_em = r

    # Refine peak in k_perp around best_em
    if best_em is not None:
        kc = best_em.k_perp
        for fac in (0.94, 0.97, 0.985, 1.015, 1.03, 1.06):
            r = disp_em.solve_root(best_em.omega, kc * fac, k_par, sv_tol=1e-10, max_iter=55)
            if (
                r.converged
                and r.closure_rel_error < 1e-8
                and r.omega.imag > best_gamma
                and abs(r.omega.real - w_target) <= 0.45 * Om_a
            ):
                best_gamma = r.omega.imag
                best_em = r

    return es_info, best_em


def main() -> None:
    t0 = time.perf_counter()
    B0 = 10.0
    all_out: dict[str, list[dict]] = {}

    # 1. Gaussian ring (true 2.90 MeV mean energy)
    e_base = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="gaussian_ring")
    sp_a = e_base[-1].species
    dist_2p9 = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.50, n_perp=200, match_mean_energy=True)
    e_ring_2p9 = e_base[:-1] + [DispersionSpecies(sp_a, dist=dist_2p9)]

    # 2. Realistic Mirror f_alpha (R = 5, flat_secondary)
    e_mir_r5 = build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=5.0
    )

    # 3. Compact Mirror f_alpha (R = 2, flat_secondary)
    e_mir_r2 = build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=2.0
    )

    cases = [
        ("ring_2p9_true", e_ring_2p9, [3, 5, 7, 9, 11, 13]),
        ("mirror_R2_flat", e_mir_r2, [3, 5, 7, 9, 11, 13]),
        ("mirror_R5_flat", e_mir_r5, [3, 5, 6, 7, 8, 11, 13]),
    ]

    for cname, entries, harmonics in cases:
        print(f"\n=== Stage 2A Full-EM vs ES+N3 Check: {cname} (10 T, beta = 0.220, n_B/n_p = 0.176, k_par = 0.3 m^-1) ===")
        print(f"{'n':>3} | {'ES+N3 k*rp':>10} {'ES gam/Op':>10} {'ES fp/fB':>11} | {'EM k*rp':>8} {'EM gam/Op':>10} {'EM fp/fB/fe':>16} {'WB/WE':>7} {'Long%':>6}")
        disp_es = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        disp_em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
        Om_p = entries[0].species.omega_c(B0)
        rho_p = entries[0].species.rho_t(B0)

        rows = []
        for n in harmonics:
            es_info, r_em = _find_best_em_root_near_harmonic(disp_em, disp_es, n, k_par=0.3)
            rec: dict[str, object] = {"harmonic_n": n, "es_n3": es_info, "em_found": r_em is not None}
            if r_em is not None:
                fp = r_em.shares_Lalpha.get("p", 0.0)
                fb = r_em.shares_Lalpha.get("B11", 0.0)
                fe = r_em.shares_Lalpha.get("e", 0.0)
                rec["em"] = {
                    "k_perp_rho_p": r_em.k_perp * rho_p,
                    "omega_re_over_Omp": r_em.omega.real / Om_p,
                    "gamma_over_Omp": r_em.omega.imag / Om_p,
                    "f_p": fp,
                    "f_B": fb,
                    "f_e": fe,
                    "WB_over_WE": r_em.WB_over_WE,
                    "longitudinal_frac": r_em.longitudinal_frac,
                    "min_singular_ratio": r_em.min_singular_ratio,
                    "closure_rel_error": r_em.closure_rel_error,
                }
            rows.append(rec)

            es_str = (
                f"{es_info['k_perp_rho_p']:10.2f} {es_info['gamma_over_Omp']:10.2e} "
                f"{100*es_info['f_p']:4.1f}%/{100*es_info['f_B']:4.1f}%"
                if es_info
                else f"{'STABLE':>10} {'0':>10} {'---':>11}"
            )
            if r_em is not None:
                em = rec["em"]
                em_str = (
                    f"{em['k_perp_rho_p']:8.2f} {em['gamma_over_Omp']:10.2e} "
                    f"{100*em['f_p']:4.1f}%/{100*em['f_B']:4.1f}%/{100*em['f_e']:4.1f}% "
                    f"{em['WB_over_WE']:7.3f} {100*em['longitudinal_frac']:5.1f}%"
                )
            else:
                em_str = f"{'STABLE':>8} {'0':>10} {'---':>16} {'---':>7} {'---':>6}"
            print(f"{n:3d} | {es_str} | {em_str}")

        all_out[cname] = rows

    elapsed = time.perf_counter() - t0
    OUT_JSON.write_text(json.dumps({"elapsed_s": elapsed, "cases": all_out}, indent=2), encoding="utf-8")
    print(f"\nSaved Stage 2A full-EM results to {OUT_JSON} in {elapsed:.1f} s.")


if __name__ == "__main__":
    main()
