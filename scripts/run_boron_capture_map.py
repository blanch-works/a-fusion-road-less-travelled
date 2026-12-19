"""Milestone M4 / Gate G4 Discovery Sweep: Boron Capture, Mirror f_alpha & Burn-Window Channeling.

Executes all Council-mandated Stage-1 G4 scans and reality checks (STAGE1_PLAN.md Rev 3):
  A. Harmonic & burn-window composition map (n = 2..13, n_B/n_p core [0.125..0.225] + extended [0.10, 0.29],
     plus self-consistent T_B/T_p in {0.93, 1.03, 1.17} and T_e/T_p in {0.48, 0.51, 0.55}).
  B. Check N-13: k_par electron-hazard sweep from pi/L up to >= 3 omega/c (cutoff_c & juttner_1d).
  C. Check N-3: electron finite-beta shift (beta ~ 0.22 at 10 T).
  D. Checks N-2 & N-2b: grad-B drift pole smearing (L_B = inf..2.5 m) & Baldwin Eq. (5.21) axial
     line-averaged growth vs convective loss |v_g_par| / ell_res (L = 1, 3, 5, 10 m).
  E. Check N-7: axial cyclotron resonance layer ordering & WKB single-pass absorption.
  F. Check N-14: realistic mirror slowing-down f_alpha (full Eq. 7 + exact Dirichlet Legendre R=5)
     across all three p-B11 birth spectra (delta_2p9, flat_secondary, end_peaked).
  G. Check N-5: Bessel-lobe extraction ceiling at actual resonant lam_alpha of candidate modes.

Saves full machine-readable results to ``findings/g4_boron_capture_results.json``.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import time
import numpy as np

from opentrap.disp_es import ElectrostaticDispersion
from opentrap.mirror_checks import (
    analytic_bessel_lobe_plateau,
    compute_axial_layer_absorption,
    compute_axial_line_averaged_growth,
    list_axial_cyclotron_layers,
    rotation_coriolis_detuning,
    run_ql_1d_bessel_diffusion,
)
from opentrap.scan import (
    build_pb11_reactor_entries,
    classify_coherent_mode,
    coherent_species_shares,
    evaluate_g4_gate,
    find_best_unstable_root_near_harmonic,
    sweep_kpar_electron_hazard,
)
from opentrap.species import C_LIGHT, plasma_beta, speed_from_energy_eV

OUT_JSON = Path(__file__).resolve().parents[1] / "findings" / "g4_boron_capture_results.json"


def _summarize_root(disp: ElectrostaticDispersion, root, n_harm: int) -> dict | None:
    if root is None or root.omega.imag <= 0.0:
        return None
    sp_p = next(e.species for e in disp.entries if e.species.name == "p")
    sp_a = next(e.species for e in disp.entries if e.species.name == "alpha")
    Om_p = sp_p.omega_c(disp.B0)
    Om_a = sp_a.omega_c(disp.B0)
    rho_p = sp_p.rho_t(disp.B0)
    v_a0 = speed_from_energy_eV(2.9e6, sp_a.mass)
    lam_a = root.k_perp * v_a0 / Om_a
    shares = coherent_species_shares(root)
    g_norm = root.omega.imag / Om_p
    mode_tag = classify_coherent_mode(g_norm, shares)
    lobe = analytic_bessel_lobe_plateau(n_harm, lam_a) if lam_a > 0.0 else {"delta_W_over_W": 0.0}
    return {
        "harmonic_n": n_harm,
        "k_perp": root.k_perp,
        "k_par": root.k_par,
        "k_perp_rho_p": root.k_perp * rho_p,
        "lam_alpha": lam_a,
        "omega_re_over_Omp": root.omega.real / Om_p,
        "gamma_over_Omp": g_norm,
        "f_p": shares["f_p"],
        "f_B": shares["f_B"],
        "f_e": shares["f_e"],
        "f_field": shares["f_field"],
        "M_proxy": shares["M_proxy"],
        "mode_tag": mode_tag,
        "verdict": mode_tag,
        "rel_residual": root.rel_residual,
        "closure_rel_error": root.closure_rel_error,
        "superluminal": (root.omega.real / root.k_par >= C_LIGHT) if root.k_par > 0 else True,
        "n5_single_mode_dW_W": lobe["delta_W_over_W"],
    }


def main() -> None:
    t0 = time.perf_counter()
    results: dict[str, object] = {}
    B0 = 10.0

    # Baseline check: plasma beta at Ochs point
    base_entries = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="gaussian_ring")
    beta_val = plasma_beta([e.species for e in base_entries], B0)
    print(f"=== Stage-1 Gate G4 Discovery Sweep (10 T, 300 keV p, n_i=1e20 m^-3, beta={beta_val:.3f}) ===")
    results["plasma_beta_ochs_10T"] = beta_val

    # ------------------------------------------------------------------
    # A1. Harmonic sweep n = 2..13 at Ochs optimum n_B/n_p = 0.176 (Gaussian ring, k_par = 0.3 m^-1)
    #     Compare with finite-beta N-3 ON and OFF!
    # ------------------------------------------------------------------
    print("\n--- [A1 + N-3] Harmonic Scan n = 2..13 at n_B/n_p = 0.176 (Gaussian ring 25%/50%, k_par=0.3 m^-1) ---")
    print(f"{'n':>3} {'beta_e':>6} {'k_perp*rho_p':>12} {'lam_a':>6} {'Re(w)/Op':>9} {'gam/Op':>10} {'f_p':>7} {'f_B':>7} {'f_e':>7} {'M':>6} {'N5_dW':>7} {'Verdict':>10}")
    a1_rows = []
    for inc_beta in (False, True):
        disp = ElectrostaticDispersion(
            base_entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=inc_beta
        )
        for n in range(2, 14):
            root = find_best_unstable_root_near_harmonic(disp, n, k_par=0.3, k_perp_rho_p_range=(1.2, 22.0), n_k_scan=90)
            s = _summarize_root(disp, root, n)
            if s is None:
                a1_rows.append({"harmonic_n": n, "include_finite_beta_e": inc_beta, "found": False})
                print(f"{n:3d} {str(inc_beta):>6} {'---':>12} {'---':>6} {'---':>9} {'0':>10} {'---':>7} {'---':>7} {'---':>7} {'---':>6} {'---':>7} {'NO-GROWTH':>10}")
            else:
                s["include_finite_beta_e"] = inc_beta
                s["found"] = True
                a1_rows.append(s)
                print(
                    f"{n:3d} {str(inc_beta):>6} {s['k_perp_rho_p']:12.3f} {s['lam_alpha']:6.2f} "
                    f"{s['omega_re_over_Omp']:9.5f} {s['gamma_over_Omp']:10.3e} "
                    f"{100*s['f_p']:6.2f}% {100*s['f_B']:6.2f}% {100*s['f_e']:6.2f}% "
                    f"{s['M_proxy']:6.3f} {100*s['n5_single_mode_dW_W']:6.1f}% {s['verdict']:>10}"
                )
    results["A1_harmonic_and_N3"] = a1_rows

    # ------------------------------------------------------------------
    # A2. Burn-window composition & self-consistent T_B/T_p sweep (with N-3 finite-beta ON!)
    # ------------------------------------------------------------------
    print("\n--- [A2] Burn-Window Composition Map (with N-3 finite-beta ON, k_par=0.3 m^-1) ---")
    print(f"{'nB/np':>7} {'TB/Tp':>6} {'n':>3} {'k_p*rp':>7} {'gam/Op':>10} {'f_p':>7} {'f_B':>7} {'f_e':>7} {'M':>6} {'Verdict':>10}")
    a2_rows = []
    for rB in (0.0, 0.10, 0.125, 0.149, 0.176, 0.225, 0.29):
        entries = build_pb11_reactor_entries(nB_over_np=rB, B0=B0, alpha_model="gaussian_ring")
        disp = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        for n in (2, 3, 5, 7, 9, 11, 13):
            root = find_best_unstable_root_near_harmonic(disp, n, k_par=0.3, k_perp_rho_p_range=(1.2, 22.0), n_k_scan=70)
            s = _summarize_root(disp, root, n)
            row = {"nB_over_np": rB, "TB_over_Tp": 1.0, "harmonic_n": n, "found": s is not None}
            if s is not None:
                row.update(s)
                print(
                    f"{rB:7.3f} {1.0:6.2f} {n:3d} {s['k_perp_rho_p']:7.2f} {s['gamma_over_Omp']:10.3e} "
                    f"{100*s['f_p']:6.2f}% {100*s['f_B']:6.2f}% {100*s['f_e']:6.2f}% {s['M_proxy']:6.3f} {s['verdict']:>10}"
                )
            a2_rows.append(row)

    # Self-consistent T_B/T_p sensitivity at n_B/n_p = 0.176
    tb_rows = []
    print("\n--- [A2b] Self-consistent T_B/T_p in {0.93, 1.03, 1.17} at n_B/n_p = 0.176 ---")
    for tb_rat, te_rat in ((0.93, 0.50), (1.03, 0.54), (1.17, 0.52)):
        entries = build_pb11_reactor_entries(
            nB_over_np=0.176, TB_over_Tp=tb_rat, Te_over_Tp=te_rat, B0=B0, alpha_model="gaussian_ring"
        )
        disp = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        for n in (2, 3, 5, 7, 9, 13):
            root = find_best_unstable_root_near_harmonic(disp, n, k_par=0.3, k_perp_rho_p_range=(1.2, 22.0), n_k_scan=70)
            s = _summarize_root(disp, root, n)
            row = {"TB_over_Tp": tb_rat, "Te_over_Tp": te_rat, "harmonic_n": n, "found": s is not None}
            if s is not None:
                row.update(s)
                print(
                    f"  TB/Tp={tb_rat:.2f}, Te/Tp={te_rat:.2f}, n={n:2d}: gam/Op={s['gamma_over_Omp']:.3e}, "
                    f"f_p={100*s['f_p']:5.1f}%, f_B={100*s['f_B']:5.1f}%, f_e={100*s['f_e']:5.2f}%, M={s['M_proxy']:.3f} [{s['verdict']}]"
                )
            tb_rows.append(row)
    results["A2_composition_map"] = a2_rows
    results["A2b_TB_sensitivity"] = tb_rows

    # ------------------------------------------------------------------
    # F. Check N-14: Realistic Mirror Slowing-Down f_alpha (R = 5, Eq. 7, 3 birth spectra!)
    # ------------------------------------------------------------------
    print("\n--- [F / N-14] Realistic Mirror Slowing-Down f_alpha (R = 5, Full Eq. 7, 3 Birth Spectra, N-3 ON) ---")
    n14_rows = []
    for bkind in ("delta_2p9", "flat_secondary", "end_peaked"):
        entries_m = build_pb11_reactor_entries(
            nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind=bkind, mirror_R=5.0
        )
        # Log anisotropy moments of realistic mirror f_alpha
        fa_grid = entries_m[-1].dist
        moms = fa_grid.moments(entries_m[-1].species.mass)
        print(
            f"\n  Birth spectrum = {bkind:14s} | <E>={moms['E_mean_eV']/1e6:.2f} MeV, "
            f"T_perp/T_par={moms['anisotropy_ratio']:.2f}"
        )
        disp_m = ElectrostaticDispersion(entries_m, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        for n in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13):
            root = find_best_unstable_root_near_harmonic(
                disp_m, n, k_par=0.3, k_perp_rho_p_range=(1.2, 22.0), n_k_scan=70, gamma_seed_fracs=(0.001, 0.008)
            )
            s = _summarize_root(disp_m, root, n)
            row = {"birth_kind": bkind, "mirror_R": 5.0, "anisotropy": moms["anisotropy_ratio"], "harmonic_n": n, "found": s is not None}
            if s is not None:
                row.update(s)
                print(
                    f"    n={n:2d}: k_p*rp={s['k_perp_rho_p']:6.2f}, lam_a={s['lam_alpha']:5.2f}, "
                    f"gam/Op={s['gamma_over_Omp']:.3e}, f_p={100*s['f_p']:5.1f}%, f_B={100*s['f_B']:5.1f}%, "
                    f"f_e={100*s['f_e']:5.2f}%, M={s['M_proxy']:.3f} [{s['verdict']}]"
                )
            else:
                print(f"    n={n:2d}: STABLE / NO GROWING ROOT")
            n14_rows.append(row)
    results["F_N14_mirror_falpha"] = n14_rows

    # ------------------------------------------------------------------
    # B. Check N-13: k_par Electron-Hazard Sweep from pi/L up to >= 3 omega/c
    # ------------------------------------------------------------------
    print("\n--- [B / N-13] k_par Electron-Hazard Sweep (pi/L to 3.2 omega/c, cutoff_c vs juttner_1d) ---")
    n13_summary = []
    for el_mode in ("cutoff_c", "juttner_1d"):
        disp_k = ElectrostaticDispersion(
            base_entries, B0, electron_landau_mode=el_mode, include_finite_beta_e=True  # type: ignore[arg-type]
        )
        for n in (2, 3, 5, 7, 9, 11, 13):
            # Hint from A1
            hint_rows = [r for r in a1_rows if r.get("found") and r["include_finite_beta_e"] and r["harmonic_n"] == n]
            k_hint = hint_rows[0]["k_perp"] if hint_rows else None
            sw = sweep_kpar_electron_hazard(disp_k, n, L_mirror=5.0, k_perp_hint=k_hint, n_kpar=16)
            sub_r = sw["best_subluminal_root"]
            sup_r = sw["best_superluminal_root"]
            sub_s = _summarize_root(disp_k, sub_r, n)
            sup_s = _summarize_root(disp_k, sup_r, n)
            rec = {
                "electron_mode": el_mode,
                "harmonic_n": n,
                "omega_over_c": sw["omega_over_c"],
                "max_f_e": sw["max_f_e"],
                "k_par_at_max_f_e": sw["k_par_at_max_f_e"],
                "max_gamma_over_Omp": sw["max_gamma_over_Om_p"],
                "best_superluminal": sup_s,
                "best_subluminal": sub_s,
            }
            n13_summary.append(rec)
            print(
                f"  mode={el_mode:10s} n={n:2d} (w/c={sw['omega_over_c']:5.2f} m^-1): "
                f"max_f_e={100*sw['max_f_e']:5.2f}% at k_par={sw['k_par_at_max_f_e']:5.2f} m^-1 | "
                f"sup_gam={sup_s['gamma_over_Omp'] if sup_s else 0.0:.2e} | "
                f"sub_gam={sub_s['gamma_over_Omp'] if sub_s else 0.0:.2e}"
            )
    results["B_N13_kpar_electron_hazard"] = n13_summary

    # ------------------------------------------------------------------
    # D. Checks N-2 (grad-B smearing) & N-2b (axial line-average vs convective loss)
    # ------------------------------------------------------------------
    print("\n--- [D1 / N-2] grad-B Drift Pole Smearing (L_B = inf, 20, 10, 5, 2.5 m) ---")
    n2_rows = []
    for n in (2, 3, 7):
        hint_rows = [r for r in a1_rows if r.get("found") and r["include_finite_beta_e"] and r["harmonic_n"] == n]
        if not hint_rows:
            continue
        k_ref = hint_rows[0]["k_perp"]
        w_seed = complex(hint_rows[0]["omega_re_over_Omp"], hint_rows[0]["gamma_over_Omp"])
        for L_B in (math.inf, 20.0, 10.0, 5.0, 2.5):
            e_lb = build_pb11_reactor_entries(
                nB_over_np=0.176, B0=B0, alpha_model="gaussian_ring", L_B_grad=None if math.isinf(L_B) else L_B
            )
            d_lb = ElectrostaticDispersion(e_lb, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
            Om_p = e_lb[0].species.omega_c(B0)
            r_lb = d_lb.solve_root(w_seed * Om_p, k_ref, 0.3, rel_tol=1e-11, max_iter=60)
            s = _summarize_root(d_lb, r_lb if r_lb.converged else None, n)
            row = {"harmonic_n": n, "L_B_m": "inf" if math.isinf(L_B) else L_B, "found": s is not None}
            if s is not None:
                row.update(s)
                w_seed = complex(s["omega_re_over_Omp"], max(s["gamma_over_Omp"], 1e-4))
                print(
                    f"  n={n:2d}, L_B={str(row['L_B_m']):>4s} m: gam/Op={s['gamma_over_Omp']:.3e}, "
                    f"f_p={100*s['f_p']:5.1f}%, f_B={100*s['f_B']:5.1f}%"
                )
            else:
                print(f"  n={n:2d}, L_B={str(row['L_B_m']):>4s} m: QUENCHED / NO ROOT")
            n2_rows.append(row)
    results["D1_N2_gradB_smearing"] = n2_rows

    print("\n--- [D2 / N-2b] Axial Line-Averaged Growth (Baldwin Eq. 5.21) vs Convective Loss |v_g_par|/ell_res ---")
    n2b_rows = []
    for n in (2, 3, 5, 7, 9, 11, 13):
        hint_rows = [r for r in a1_rows if r.get("found") and r["include_finite_beta_e"] and r["harmonic_n"] == n]
        if not hint_rows:
            continue
        k_ref = hint_rows[0]["k_perp"]
        Om_p = base_entries[0].species.omega_c(B0)
        w_loc = complex(hint_rows[0]["omega_re_over_Omp"] * Om_p, hint_rows[0]["gamma_over_Omp"] * Om_p)
        for L_m in (1.0, 3.0, 5.0, 10.0):
            ax = compute_axial_line_averaged_growth(
                base_entries, B0, w_loc, k_ref, k_par=0.3, L_mirror=L_m, include_finite_beta_e=True, n_z=21
            )
            row = {
                "harmonic_n": n,
                "L_mirror_m": L_m,
                "gamma_local_over_Omp": ax.gamma_local / Om_p,
                "gamma_line_over_Omp": ax.gamma_line_avg / Om_p,
                "gamma_conv_over_Omp": ax.gamma_convective / Om_p,
                "ell_res_m": ax.ell_res,
                "v_g_par_m_s": ax.v_g_par,
                "converged": ax.converged,
                "rel_residual": ax.rel_residual,
                "survives_convective": ax.survives_convective,
            }
            n2b_rows.append(row)
            print(
                f"  n={n:2d}, L={L_m:4.1f} m: gam_loc={row['gamma_local_over_Omp']:.2e}, "
                f"gam_line={row['gamma_line_over_Omp']:.2e} (conv={ax.converged}, res={ax.rel_residual:.1e}), "
                f"gam_conv={row['gamma_conv_over_Omp']:.2e}, ell_res={ax.ell_res:.2f} m -> survives={ax.survives_convective}"
            )
    results["D2_N2b_axial_line_avg"] = n2b_rows

    # ------------------------------------------------------------------
    # E. Check N-7: Axial Cyclotron Layer Ordering & Single-Pass Absorption
    # ------------------------------------------------------------------
    print("\n--- [E / N-7] Axial Cyclotron Resonance Layer Ordering & Single-Pass Absorption (L = 5 m) ---")
    n7_rows = []
    disp_n7 = ElectrostaticDispersion(base_entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
    Om_a = base_entries[-1].species.omega_c(B0)
    for n in (2, 3, 5, 7, 9, 10, 11, 13):
        hint_rows = [r for r in a1_rows if r.get("found") and r["include_finite_beta_e"] and r["harmonic_n"] == n]
        k_ref = hint_rows[0]["k_perp"] if hint_rows else 1000.0
        layers_geom = list_axial_cyclotron_layers(float(n), mass_mode="real", b_max=2.0, include_alpha=False)
        first_two = [(L.species, L.harmonic, round(L.b_res, 4)) for L in layers_geom[:3]]
        abs_info = compute_axial_layer_absorption(disp_n7, n * Om_a, k_ref, k_par=1.0, L_mirror=5.0, b_max=2.0)
        row = {
            "harmonic_n": n,
            "first_layers": first_two,
            "absorbed_by_species_kpar1": abs_info["absorbed_by_species"],
            "transmitted_kpar1": abs_info["transmitted_fraction"],
        }
        n7_rows.append(row)
        print(
            f"  n={n:2d}: first layers={first_two} | absorbed(k_par=1): {abs_info['absorbed_by_species']} "
            f"(trans={abs_info['transmitted_fraction']:.3f})"
        )
    results["E_N7_axial_layers"] = n7_rows

    # Log deferred Stage-2 rotation detuning diagnostic (Hook S-d)
    Om_p_10T = base_entries[0].species.omega_c(B0)
    results["deferred_rotation_diag"] = {
        "ambipolar_Omega_E_6e-4_Oma": rotation_coriolis_detuning(Om_p_10T, 3e-4 * Om_p_10T),
        "fetterman_Omega_E_0p05_Omp": rotation_coriolis_detuning(Om_p_10T, 0.05 * Om_p_10T),
    }

    # Multi-mode QL check (N-5) at reactor lam_alpha ~ 7..12
    ql_3 = run_ql_1d_bessel_diffusion([(3, 1.0, 1.0)], lam_alpha=9.0, n_grid=700, n_steps=300, t_final=800.0 * 81)
    ql_357 = run_ql_1d_bessel_diffusion(
        [(3, 1.0, 1.0), (5, 1.0, 1.0), (7, 1.0, 1.0)], lam_alpha=9.0, lam_max=18.0, n_grid=700, n_steps=300, t_final=800.0 * 81
    )
    results["G_N5_multimode_check"] = {
        "lam_alpha": 9.0,
        "single_n3_dW_W": ql_3.delta_W_over_W,
        "multi_n357_dW_W": ql_357.delta_W_over_W,
    }
    print(f"\n--- [G / N-5] Multi-mode QL at lam=9: single n=3 -> {100*ql_3.delta_W_over_W:.1f}%, multi (3,5,7) -> {100*ql_357.delta_W_over_W:.1f}% ---")

    # Also run N-13, N-2b, and composite G4 on REALISTIC mirror f_alpha (flat_secondary, R=5) for top modes (n=3, 5, 6, 8, 13)!
    print("\n--- [H] Realistic Mirror f_alpha (flat_secondary, R=5): N-13 k_par Hazard + N-2b Axial Survival ---")
    entries_mf = build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=5.0
    )
    disp_mf_j = ElectrostaticDispersion(entries_mf, B0, electron_landau_mode="juttner_1d", include_finite_beta_e=True)
    Om_p_mf = entries_mf[0].species.omega_c(B0)
    mirror_g4_rows = []
    for n in (3, 5, 6, 8, 13):
        mf_hints = [r for r in n14_rows if r.get("found") and r["birth_kind"] == "flat_secondary" and r["harmonic_n"] == n]
        if not mf_hints:
            continue
        r_mf = mf_hints[0]
        sw_mf = sweep_kpar_electron_hazard(disp_mf_j, n, L_mirror=5.0, k_perp_hint=r_mf["k_perp"], n_kpar=12)
        w_loc_mf = complex(r_mf["omega_re_over_Omp"] * Om_p_mf, r_mf["gamma_over_Omp"] * Om_p_mf)
        ax_mf = compute_axial_line_averaged_growth(
            entries_mf, B0, w_loc_mf, r_mf["k_perp"], k_par=0.3, L_mirror=5.0,
            electron_landau_mode="juttner_1d", include_finite_beta_e=True, n_z=15,
        )
        n7_m = [r for r in n7_rows if r["harmonic_n"] == n]
        has_layer_m = bool(n7_m and len(n7_m[0]["first_layers"]) > 0 and n7_m[0]["transmitted_kpar1"] < 0.99)
        v_1 = evaluate_g4_gate(
            gamma_over_Om_p=r_mf["gamma_over_Omp"],
            shares={"f_p": r_mf["f_p"], "f_B": r_mf["f_B"], "f_e": r_mf["f_e"], "M_proxy": r_mf["M_proxy"]},
            survives_axial_convective=ax_mf.survives_convective,
            max_f_e_kpar_sweep=float(sw_mf["max_f_e"]),
            has_accessible_damping_layer=has_layer_m,
            n5_extraction_bound=max(float(r_mf["n5_single_mode_dW_W"]), 0.0),
        )
        v_m = evaluate_g4_gate(
            gamma_over_Om_p=r_mf["gamma_over_Omp"],
            shares={"f_p": r_mf["f_p"], "f_B": r_mf["f_B"], "f_e": r_mf["f_e"], "M_proxy": r_mf["M_proxy"]},
            survives_axial_convective=ax_mf.survives_convective,
            max_f_e_kpar_sweep=float(sw_mf["max_f_e"]),
            has_accessible_damping_layer=has_layer_m,
            n5_extraction_bound=ql_357.delta_W_over_W,
        )
        mrec = {
            "harmonic_n": n,
            "mode_tag": r_mf["mode_tag"],
            "gamma_local": r_mf["gamma_over_Omp"],
            "gamma_line_L5m": ax_mf.gamma_line_avg / Om_p_mf,
            "gamma_conv_L5m": ax_mf.gamma_convective / Om_p_mf,
            "n2b_converged": ax_mf.converged,
            "survives_N2b_L5m": ax_mf.survives_convective,
            "max_fe_juttner": float(sw_mf["max_f_e"]),
            "kpar_at_max_fe": float(sw_mf["k_par_at_max_f_e"]),
            "f_p": r_mf["f_p"],
            "f_B": r_mf["f_B"],
            "M_proxy": r_mf["M_proxy"],
            "n5_single_dW": r_mf["n5_single_mode_dW_W"],
            "g4_verdict_single_mode": v_1,
            "g4_verdict_multimode": v_m,
        }
        mirror_g4_rows.append(mrec)
        print(
            f"  Mirror f_a n={n:2d}: tag={r_mf['mode_tag']:15s} | gam_loc={r_mf['gamma_over_Omp']:.2e}, "
            f"gam_line={mrec['gamma_line_L5m']:.2e} (conv={ax_mf.converged}), gam_conv={mrec['gamma_conv_L5m']:.2e} -> N2b={ax_mf.survives_convective} | "
            f"max_fe(jut)={100*mrec['max_fe_juttner']:4.1f}% | G4(1/multi)={v_1}/{v_m}"
        )
    results["H_mirror_falpha_G4_verdicts"] = mirror_g4_rows

    # Composite Stage-1 Gate G4 verdict per candidate harmonic (Gaussian ring, combining N-2b, N-13, N-7, N-5)
    print("\n=== COMPOSITE STAGE-1 GATE G4 VERDICTS (Gaussian ring, n_B/n_p = 0.176, N-3 ON, L = 5 m) ===")
    g4_verdicts = []
    for n in (2, 3, 5, 7, 9, 11, 13):
        a1 = [r for r in a1_rows if r.get("found") and r["include_finite_beta_e"] and r["harmonic_n"] == n]
        n2b = [r for r in n2b_rows if r["harmonic_n"] == n and r["L_mirror_m"] == 5.0]
        n13_c = [r for r in n13_summary if r["harmonic_n"] == n and r["electron_mode"] == "cutoff_c"]
        n13_j = [r for r in n13_summary if r["harmonic_n"] == n and r["electron_mode"] == "juttner_1d"]
        n7 = [r for r in n7_rows if r["harmonic_n"] == n]
        if not a1:
            g4_verdicts.append({"harmonic_n": n, "g4_verdict": "PIVOT", "reason": "no_local_root"})
            continue
        r1 = a1[0]
        surv_ax = bool(n2b[0]["survives_convective"]) if n2b else False
        max_fe_c = float(n13_c[0]["max_f_e"]) if n13_c else 1.0
        max_fe_j = float(n13_j[0]["max_f_e"]) if n13_j else 1.0
        has_layer = bool(n7 and len(n7[0]["first_layers"]) > 0 and n7[0]["transmitted_kpar1"] < 0.99)
        n5_single = float(r1["n5_single_mode_dW_W"])
        # Use multi-mode extraction ceiling if single-mode is below 5% (flagged separately)
        verdict_single = evaluate_g4_gate(
            gamma_over_Om_p=r1["gamma_over_Omp"],
            shares={"f_p": r1["f_p"], "f_B": r1["f_B"], "f_e": r1["f_e"], "M_proxy": r1["M_proxy"]},
            survives_axial_convective=surv_ax,
            max_f_e_kpar_sweep=max_fe_j,
            has_accessible_damping_layer=has_layer,
            n5_extraction_bound=max(n5_single, 0.0),
        )
        verdict_multimode = evaluate_g4_gate(
            gamma_over_Om_p=r1["gamma_over_Omp"],
            shares={"f_p": r1["f_p"], "f_B": r1["f_B"], "f_e": r1["f_e"], "M_proxy": r1["M_proxy"]},
            survives_axial_convective=surv_ax,
            max_f_e_kpar_sweep=max_fe_j,
            has_accessible_damping_layer=has_layer,
            n5_extraction_bound=ql_357.delta_W_over_W,
        )
        rec = {
            "harmonic_n": n,
            "mode_tag": r1["mode_tag"],
            "gamma_local": r1["gamma_over_Omp"],
            "survives_N2b_L5m": surv_ax,
            "max_fe_cutoff_c": max_fe_c,
            "max_fe_juttner": max_fe_j,
            "has_damping_layer": has_layer,
            "n5_single_dW": n5_single,
            "g4_verdict_single_mode": verdict_single,
            "g4_verdict_multimode": verdict_multimode,
        }
        g4_verdicts.append(rec)
        print(
            f"  n={n:2d}: tag={r1['mode_tag']:15s} | N2b(L=5m)={str(surv_ax):5s} | "
            f"max_fe(cut/jut)={100*max_fe_c:4.1f}%/{100*max_fe_j:4.1f}% | "
            f"N7_abs={str(has_layer):5s} | N5_1={100*n5_single:5.1f}% | "
            f"G4(1-mode)={verdict_single:4s}, G4(multi)={verdict_multimode:4s}"
        )
    results["G4_composite_verdicts"] = g4_verdicts

    elapsed = time.perf_counter() - t0
    results["elapsed_seconds"] = elapsed
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved complete G4 sweep results to {OUT_JSON} in {elapsed:.1f} s.")


if __name__ == "__main__":
    main()
