"""Stage 3A' prep check 1: PIC null-noise control runs.

Measures finite-particle thermal-noise drain into the Crank-Nicolson resistive
load (Type B: p + B11 only, identical electron dielectric) and tests alpha
macroparticle noise contribution (Type C: Maxwellian alphas at T = 2/3 <E_alpha>)
against full with-alpha runs (Type A) across two modes (R2_n7, R5_n5), five/four
resistive loads including gentle loads (sigma = 3, 6), and 1x vs 4x particle counts.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

import opentrap
from opentrap.dist import GyrotropicGrid
from opentrap.pic1d3v import PICConfig, PICSpeciesSpec, default_device, run_pic1d3v
from opentrap.scan import build_pb11_reactor_entries
from opentrap.species import E_CHARGE, make_species

ROOT = Path(__file__).resolve().parents[1]
STAGE2B_PATH = ROOT / "findings" / "stage2b_pic_results.json"
OUT_PATH = ROOT / "findings" / "stage3a_pic_null_control.json"

N1_PER_SP = 98304
N4_PER_SP = 393216

GATE1_KEYS = (
    "W_load_post_quench",
    "dK_alpha_post_quench",
    "dK_p_post_quench",
    "dK_B11_post_quench",
)
GATE1_RTOL = 1e-6
GATE2_MAX_DE = 0.5
GATE3_MAX_WE_RATIO = 0.05

MODE_SPECS: dict[str, dict[str, Any]] = {
    "R2_n7": {
        "R_mirror": 2.0,
        "n_harm": 7,
        "k_perp_rho_p": 2.92,
        "k_par": 0.3,
        "n_alpha_frac": 0.02,
        "n_steps": 26000,
        "dt_over_Omp": 0.02,
        "allowed_modes": (1,),
        "diag_every": 20,
        "published_seed": 101,
        "nx": 64,
        "include_n3": True,
        "loads": [
            (3.0, 30000),
            (6.0, 15000),
            (15.0, 6000),
            (40.0, 4000),
            (100.0, 3000),
        ],
    },
    "R5_n5": {
        "R_mirror": 5.0,
        "n_harm": 5,
        "k_perp_rho_p": 4.44,
        "k_par": 0.3,
        "n_alpha_frac": 0.02,
        "n_steps": 28000,
        "dt_over_Omp": 0.02,
        "allowed_modes": (1,),
        "diag_every": 20,
        "published_seed": 103,
        "nx": 64,
        "include_n3": True,
        "loads": [
            (3.0, 30000),
            (6.0, 15000),
            (15.0, 6000),
            (40.0, 4000),
        ],
    },
}

N4_CORE_SIGMAS = {6.0, 40.0}
TYPE_C_SIGMAS = {6.0, 40.0}


def _config_id(mode: str, sigma: float) -> str:
    return f"{mode}_sig{int(round(sigma))}"


def _build_mirror_falpha_grid(R_mirror: float) -> GyrotropicGrid:
    entries = build_pb11_reactor_entries(
        nB_over_np=0.176,
        B0=10.0,
        alpha_model="mirror_falpha",
        birth_kind="flat_secondary",
        mirror_R=R_mirror,
    )
    grid = entries[-1].dist
    assert isinstance(grid, GyrotropicGrid)
    return grid


def _stats(vals: list[float]) -> dict[str, Any]:
    arr = np.asarray(vals, dtype=np.float64)
    mean_v = float(np.mean(arr)) if arr.size > 0 else None
    std_v = float(np.std(arr, ddof=1)) if arr.size >= 2 else None
    return {
        "n": int(arr.size),
        "mean": mean_v,
        "std": std_v,
        "values": [float(v) for v in vals],
    }


def _run_one(
    *,
    run_type: str,
    mode: str,
    f_alpha_grid: GyrotropicGrid,
    sigma: float,
    quench_steps: int,
    n_level: str,
    n_particles_per_sp: int,
    seed: int,
    alpha_T_eV: float | None = None,
    alpha_mean_E_eV: float | None = None,
    ref_K_alpha_0: float | None = None,
) -> dict[str, Any]:
    ms = MODE_SPECS[mode]
    B0 = 10.0
    n_i = 1.0e20
    n_B_over_n_p = 0.176
    n_p = n_i / (1.0 + n_B_over_n_p)
    n_B = n_i - n_p
    n_a = ms["n_alpha_frac"] * n_i
    n_e = n_p + 5.0 * n_B + 2.0 * n_a

    sp_p = make_species("p", n_p, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", n_B, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", n_e, T_eV=150e3, mass_mode="real")
    Om_p = sp_p.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)

    k_perp = ms["k_perp_rho_p"] / rho_p
    k_par = ms["k_par"]
    k_mag = math.hypot(k_perp, k_par)
    theta_rad = math.atan2(k_par, k_perp)
    Lx = 2.0 * math.pi / k_mag

    cfg = PICConfig(
        B0=B0,
        Lx=Lx,
        nx=ms["nx"],
        theta_rad=theta_rad,
        dt=ms["dt_over_Omp"] / Om_p,
        n_steps=ms["n_steps"],
        quench_steps=quench_steps,
        quench_sigma_over_eps0_Omp=sigma,
        electron_species=sp_e,
        electron_model="fluid_parallel" if k_par > 0.0 else "static_dielectric",
        include_n3_em_inductive=ms["include_n3"],
        use_rel_electron_inertia=True,
        allowed_modes=ms["allowed_modes"],
        seed_mode=1,
        seed_displacement_frac=0.0,
        diag_every=ms["diag_every"],
        rng_seed=seed,
    )

    n_p_part = int(round(n_particles_per_sp * 2.0 / 8.0)) * 8
    n_B_part = max(8192, int(round((n_p_part * (n_B / n_p)) / 8.0)) * 8)
    n_a_part = max(32768, int(round((n_particles_per_sp * 0.75) / 8.0)) * 8)

    specs: list[PICSpeciesSpec] = [
        PICSpeciesSpec(sp_p, n_particles=n_p_part, k_phi=8),
        PICSpeciesSpec(sp_B, n_particles=n_B_part, k_phi=8),
    ]
    particle_counts: dict[str, int] = {"p": n_p_part, "B11": n_B_part}

    if run_type == "A":
        sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
        specs.append(PICSpeciesSpec(sp_a, n_particles=n_a_part, dist=f_alpha_grid, k_phi=8))
        particle_counts["alpha"] = n_a_part
    elif run_type == "B":
        pass
    elif run_type == "C":
        if alpha_T_eV is None or alpha_T_eV <= 0.0:
            raise ValueError("Type C requires positive alpha_T_eV derived from Type A.")
        sp_a = make_species("alpha", n_a, T_eV=alpha_T_eV, mass_mode="real", role="energetic")
        specs.append(PICSpeciesSpec(sp_a, n_particles=n_a_part, dist=None, k_phi=8))
        particle_counts["alpha"] = n_a_part
    else:
        raise ValueError(f"Unknown run_type {run_type!r}")

    res = run_pic1d3v(specs, cfg, omega_p_ref=Om_p)

    # Derived per-run diagnostics
    main_idx = np.flatnonzero(res.lambda_ramp >= 0.5)
    i_q = int(main_idx[-1])

    dK_main: dict[str, float] = {}
    dK_quench: dict[str, float] = {}
    dK_total: dict[str, float] = {}
    dK_coh_main: dict[str, float] = {}
    dK_coh_quench: dict[str, float] = {}
    dK_coh_total: dict[str, float] = {}
    K_0: dict[str, float] = {}
    K_coh_0: dict[str, float] = {}

    for sp_name in res.species_names:
        K_arr = res.K_species[sp_name]
        Kc_arr = res.K_coh_species[sp_name]
        K_0[sp_name] = float(K_arr[0])
        K_coh_0[sp_name] = float(Kc_arr[0])
        dK_main[sp_name] = float(K_arr[i_q] - K_arr[0])
        dK_quench[sp_name] = float(K_arr[-1] - K_arr[i_q])
        dK_total[sp_name] = float(K_arr[-1] - K_arr[0])
        dK_coh_main[sp_name] = float(Kc_arr[i_q] - Kc_arr[0])
        dK_coh_quench[sp_name] = float(Kc_arr[-1] - Kc_arr[i_q])
        dK_coh_total[sp_name] = float(Kc_arr[-1] - Kc_arr[0])

    W_field = res.W_E + res.W_e_par
    W_field_0 = float(W_field[0])
    W_field_q = float(np.mean(W_field[max(0, i_q - 9) : i_q + 1]))
    W_field_end = float(np.mean(W_field[-10:]))
    W_load_final = float(res.W_load[-1])
    max_abs_dE_total = float(np.max(np.abs(res.E_total - res.E_total[0])))
    W_E_peak_main = float(res.summary["W_E_peak"])
    W_E_peak_all = float(np.max(res.W_E))

    # 80-point downsampled trace (matching run_stage2b_pic.py + dK_coh per species)
    stride = max(1, len(res.t) // 80)
    idx_ds = list(range(0, len(res.t), stride))
    if idx_ds[-1] != len(res.t) - 1:
        idx_ds.append(len(res.t) - 1)

    trace: dict[str, list[float]] = {
        "t_gyro_p": [round(float(res.t_gyro_p[i]), 3) for i in idx_ds],
        "lam": [float(res.lambda_ramp[i]) for i in idx_ds],
        "W_E": [float(res.W_E[i]) for i in idx_ds],
        "W_e_par": [float(res.W_e_par[i]) for i in idx_ds],
        "W_load": [float(res.W_load[i]) for i in idx_ds],
    }
    for sp_name in res.species_names:
        trace[f"dK_{sp_name}"] = [float(res.K_species[sp_name][i] - res.K_species[sp_name][0]) for i in idx_ds]
        trace[f"dK_coh_{sp_name}"] = [
            float(res.K_coh_species[sp_name][i] - res.K_coh_species[sp_name][0]) for i in idx_ds
        ]

    cfg_id = _config_id(mode, sigma)
    run_id = f"{run_type}_{cfg_id}_{n_level}_seed{seed}"

    rec: dict[str, Any] = {
        "run_id": run_id,
        "run_type": run_type,
        "mode": mode,
        "config_id": cfg_id,
        "sigma": float(sigma),
        "n_steps": int(ms["n_steps"]),
        "quench_steps": int(quench_steps),
        "n_level": n_level,
        "n_particles_per_sp": int(n_particles_per_sp),
        "particle_counts": particle_counts,
        "seed": int(seed),
        "Lx": float(Lx),
        "n_alpha_m3": float(n_a),
        "n_e_m3": float(n_e),
        "wall_seconds": round(float(res.wall_seconds), 3),
        "device": str(res.device),
        "i_q": i_q,
        "K_0": K_0,
        "K_coh_0": K_coh_0,
        "dK_main": dK_main,
        "dK_quench": dK_quench,
        "dK_total": dK_total,
        "dK_coh_main": dK_coh_main,
        "dK_coh_quench": dK_coh_quench,
        "dK_coh_total": dK_coh_total,
        "W_load_final": W_load_final,
        "W_field_0": W_field_0,
        "W_field_q": W_field_q,
        "W_field_end": W_field_end,
        "W_E_peak_main": W_E_peak_main,
        "W_E_peak_all": W_E_peak_all,
        "max_abs_dE_total": max_abs_dE_total,
        "pic_summary": {k: float(v) for k, v in res.summary.items()},
        "trace": trace,
    }

    if run_type == "A":
        mean_E_J = K_0["alpha"] / (n_a * Lx)
        rec["alpha_mean_E_eV"] = float(mean_E_J / E_CHARGE)
        rec["alpha_equiv_T_eV"] = float((2.0 / 3.0) * rec["alpha_mean_E_eV"])
    elif run_type == "C":
        rec["alpha_mean_E_eV_target"] = float(alpha_mean_E_eV) if alpha_mean_E_eV is not None else None
        rec["alpha_T_eV"] = float(alpha_T_eV)
        mean_E_C_eV = (K_0["alpha"] / (n_a * Lx)) / E_CHARGE
        rec["alpha_mean_E_eV_actual"] = float(mean_E_C_eV)
        if ref_K_alpha_0 is not None and ref_K_alpha_0 > 0.0:
            rec["K_alpha_0_rel_diff_vs_A"] = float((K_0["alpha"] - ref_K_alpha_0) / ref_K_alpha_0)

    dKa = dK_total.get("alpha", 0.0)
    print(
        f"[{run_id:28s}] {res.wall_seconds:5.2f}s | "
        f"WE_pk={W_E_peak_all:7.4f} | Wload={W_load_final:7.3f} | "
        f"dKa={dKa:8.3f} dKp={dK_total['p']:8.3f} dKB={dK_total['B11']:8.3f} | "
        f"Wf_end={W_field_end:6.4f} | max|dE|={max_abs_dE_total:.3e}",
        flush=True,
    )
    return rec


def _check_gate1(repro_runs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    with STAGE2B_PATH.open("r", encoding="utf-8") as fh:
        stage2b = json.load(fh)
    ref_by_id = {c["case_id"]: c["pic_summary"] for c in stage2b["cases"]}

    checks: dict[str, Any] = {}
    max_rel = 0.0
    passed = True
    for cfg_id in ("R2_n7_sig40", "R5_n5_sig40"):
        got_s = repro_runs[cfg_id]["pic_summary"]
        ref_s = ref_by_id[cfg_id]
        key_report: dict[str, Any] = {}
        for k in GATE1_KEYS:
            got_v = float(got_s[k])
            ref_v = float(ref_s[k])
            rel_err = abs(got_v - ref_v) / max(abs(ref_v), 1e-30)
            max_rel = max(max_rel, rel_err)
            ok = rel_err <= GATE1_RTOL
            if not ok:
                passed = False
            key_report[k] = {
                "got": got_v,
                "ref": ref_v,
                "abs_diff": got_v - ref_v,
                "rel_err": rel_err,
                "passed": ok,
            }
        checks[cfg_id] = key_report

    return {
        "passed": passed,
        "rtol": GATE1_RTOL,
        "max_rel_err": max_rel,
        "cases": checks,
    }


def _compute_derived(
    runs: list[dict[str, Any]],
    gate1: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    # Index runs
    A_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    B_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}
    C_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}

    for r in runs:
        key = (r["config_id"], r["n_level"])
        rt = r["run_type"]
        if rt == "A":
            A_by_key[key] = r
        elif rt == "B":
            B_by_key.setdefault(key, []).append(r)
        elif rt == "C":
            C_by_key.setdefault(key, []).append(r)

    # Gate 2: energy closure across every run
    worst_dE = -1.0
    worst_dE_id = ""
    for r in runs:
        if r["max_abs_dE_total"] > worst_dE:
            worst_dE = r["max_abs_dE_total"]
            worst_dE_id = r["run_id"]
    gate2 = {
        "passed": bool(worst_dE <= GATE2_MAX_DE),
        "threshold_Jm2": GATE2_MAX_DE,
        "worst_max_abs_dE_total": worst_dE,
        "worst_run_id": worst_dE_id,
    }

    # Gate 3: null runs stay < 5% of Type A peak W_E for that config.
    # Also test whether any Type C run actually grew above the seed-matched Type B
    # thermal-noise floor (gamma > 0 or W_E_peak > 2x B_same_seed or alpha extraction).
    B_by_seed: dict[tuple[str, str, int], dict[str, Any]] = {
        (r["config_id"], r["n_level"], r["seed"]): r for r in runs if r["run_type"] == "B"
    }
    worst_ratio_B = -1.0
    worst_id_B = ""
    worst_ratio_C = -1.0
    worst_id_C = ""
    n_B_exceed_5pct = 0
    n_C_exceed_5pct = 0
    excluded_C_runs: list[dict[str, Any]] = []

    for r in runs:
        if r["run_type"] not in ("B", "C"):
            continue
        cfg_id = r["config_id"]
        n_lvl = r["n_level"]
        ref_A = A_by_key.get((cfg_id, n_lvl), A_by_key[(cfg_id, "N1")])
        ref_A_N1 = A_by_key[(cfg_id, "N1")]
        ratio_same = r["W_E_peak_all"] / max(ref_A["W_E_peak_all"], 1e-30)
        ratio_n1 = r["W_E_peak_all"] / max(ref_A_N1["W_E_peak_all"], 1e-30)
        ratio = max(ratio_same, ratio_n1)
        r["W_E_peak_ratio_vs_A"] = ratio
        r["W_E_peak_ratio_vs_A_same_N"] = ratio_same
        r["W_E_peak_ratio_vs_A_N1"] = ratio_n1
        r["exceeded_gate3_5pct"] = bool(ratio >= GATE3_MAX_WE_RATIO)
        if r["run_type"] == "B":
            if ratio >= GATE3_MAX_WE_RATIO:
                n_B_exceed_5pct += 1
            if ratio > worst_ratio_B:
                worst_ratio_B = ratio
                worst_id_B = r["run_id"]
        else:
            if ratio >= GATE3_MAX_WE_RATIO:
                n_C_exceed_5pct += 1
            if ratio > worst_ratio_C:
                worst_ratio_C = ratio
                worst_id_C = r["run_id"]
            b_match = B_by_seed.get((cfg_id, n_lvl, r["seed"]))
            c_over_b_pk = (
                r["W_E_peak_all"] / max(b_match["W_E_peak_all"], 1e-30)
                if b_match is not None
                else None
            )
            r["W_E_peak_ratio_vs_B_same_seed"] = c_over_b_pk
            ext_a = -float(ref_A["pic_summary"]["dK_alpha_post_quench"])
            grew = bool(
                (r["pic_summary"]["gamma_pic_over_Om_p"] > 1e-4)
                or (c_over_b_pk is not None and c_over_b_pk > 2.0)
                or (r["dK_main"].get("alpha", 0.0) < -0.1 * max(ext_a, 1.0))
            )
            r["excluded_due_to_growth"] = grew
            if grew:
                excluded_C_runs.append(
                    {
                        "run_id": r["run_id"],
                        "W_E_peak_all": r["W_E_peak_all"],
                        "A_W_E_peak_all": ref_A["W_E_peak_all"],
                        "ratio_vs_A": ratio,
                        "ratio_vs_B_same_seed": c_over_b_pk,
                        "gamma_pic_over_Om_p": r["pic_summary"]["gamma_pic_over_Om_p"],
                        "dK_main_alpha": r["dK_main"].get("alpha", 0.0),
                    }
                )

    if worst_ratio_B >= worst_ratio_C:
        worst_ratio_all, worst_id_all = worst_ratio_B, worst_id_B
    else:
        worst_ratio_all, worst_id_all = worst_ratio_C, worst_id_C

    gate3 = {
        "passed": bool(worst_ratio_all < GATE3_MAX_WE_RATIO),
        "threshold_ratio": GATE3_MAX_WE_RATIO,
        "n_B_exceed_5pct": n_B_exceed_5pct,
        "n_B_total": sum(1 for r in runs if r["run_type"] == "B"),
        "n_C_exceed_5pct": n_C_exceed_5pct,
        "n_C_total": sum(1 for r in runs if r["run_type"] == "C"),
        "worst_ratio_B": worst_ratio_B,
        "worst_run_id_B": worst_id_B,
        "worst_ratio_C": worst_ratio_C,
        "worst_run_id_C": worst_id_C,
        "worst_ratio_all": worst_ratio_all,
        "worst_run_id_all": worst_id_all,
        "excluded_C_runs": excluded_C_runs,
    }

    gates = {
        "gate1_reproduction": gate1,
        "gate2_energy_closure": gate2,
        "gate3_null_stability": gate3,
    }

    # Build ordered config list
    ordered_configs: list[tuple[str, float, int]] = []
    for mode, ms in MODE_SPECS.items():
        for sigma, qsteps in ms["loads"]:
            ordered_configs.append((mode, sigma, qsteps))

    by_config_and_N: dict[str, dict[str, Any]] = {}
    for mode, sigma, qsteps in ordered_configs:
        cfg_id = _config_id(mode, sigma)
        by_config_and_N[cfg_id] = {}
        for n_lvl in ("N1", "N4"):
            b_list = B_by_key.get((cfg_id, n_lvl), [])
            a_run = A_by_key.get((cfg_id, n_lvl))
            if not b_list and a_run is None:
                continue

            entry: dict[str, Any] = {
                "mode": mode,
                "sigma": float(sigma),
                "quench_steps": int(qsteps),
                "n_level": n_lvl,
            }

            if b_list:
                b_sorted = sorted(b_list, key=lambda r: r["seed"])
                noise_Wload = _stats([r["W_load_final"] for r in b_sorted])
                noise_dK_p = _stats([r["dK_total"]["p"] for r in b_sorted])
                noise_dK_B11 = _stats([r["dK_total"]["B11"] for r in b_sorted])
                noise_dK_p_main = _stats([r["dK_main"]["p"] for r in b_sorted])
                noise_dK_p_quench = _stats([r["dK_quench"]["p"] for r in b_sorted])
                noise_dK_B11_main = _stats([r["dK_main"]["B11"] for r in b_sorted])
                noise_dK_B11_quench = _stats([r["dK_quench"]["B11"] for r in b_sorted])
                noise_W_field_q = _stats([r["W_field_q"] for r in b_sorted])
                noise_W_field_end = _stats([r["W_field_end"] for r in b_sorted])
                entry["type_B_noise"] = {
                    "seeds": [r["seed"] for r in b_sorted],
                    "noise_Wload": noise_Wload,
                    "noise_dK_p": noise_dK_p,
                    "noise_dK_B11": noise_dK_B11,
                    "noise_dK_p_main": noise_dK_p_main,
                    "noise_dK_p_quench": noise_dK_p_quench,
                    "noise_dK_B11_main": noise_dK_B11_main,
                    "noise_dK_B11_quench": noise_dK_B11_quench,
                    "W_field_q": noise_W_field_q,
                    "W_field_end": noise_W_field_end,
                    "max_W_E_peak_ratio_vs_A": max(r["W_E_peak_ratio_vs_A"] for r in b_sorted),
                }

            if a_run is not None and b_list:
                n_wload = entry["type_B_noise"]["noise_Wload"]["mean"]
                n_wload_std = entry["type_B_noise"]["noise_Wload"]["std"]
                n_dkp = entry["type_B_noise"]["noise_dK_p"]["mean"]
                n_dkp_std = entry["type_B_noise"]["noise_dK_p"]["std"]
                n_dkb = entry["type_B_noise"]["noise_dK_B11"]["mean"]
                n_dkb_std = entry["type_B_noise"]["noise_dK_B11"]["std"]

                dKa_pq = float(a_run["pic_summary"]["dK_alpha_post_quench"])
                extracted = -dKa_pq
                wload_a = float(a_run["W_load_final"])
                dkp_a = float(a_run["pic_summary"]["dK_p_post_quench"])
                dkb_a = float(a_run["pic_summary"]["dK_B11_post_quench"])

                wload_corr = wload_a - n_wload
                dkp_corr = dkp_a - n_dkp
                dkb_corr = dkb_a - n_dkb

                f_load_raw = wload_a / extracted
                f_load_corr = wload_corr / extracted
                f_p_raw = dkp_a / extracted
                f_p_corr = dkp_corr / extracted
                f_B_raw = dkb_a / extracted
                f_B_corr = dkb_corr / extracted
                f_field_end = (float(a_run["W_field_end"]) - float(a_run["W_field_0"])) / extracted

                entry["type_A_accounting"] = {
                    "seed": a_run["seed"],
                    "W_E_peak": float(a_run["W_E_peak_all"]),
                    "dK_alpha_post_quench": dKa_pq,
                    "extracted": extracted,
                    "W_load_final_raw": wload_a,
                    "W_load_corr": wload_corr,
                    "dK_p_raw": dkp_a,
                    "dK_p_corr": dkp_corr,
                    "dK_B11_raw": dkb_a,
                    "dK_B11_corr": dkb_corr,
                    "W_field_0": float(a_run["W_field_0"]),
                    "W_field_q": float(a_run["W_field_q"]),
                    "W_field_end": float(a_run["W_field_end"]),
                    "f_load_raw": f_load_raw,
                    "f_load_corr": f_load_corr,
                    "f_load_corr_std_from_B": (n_wload_std / extracted) if n_wload_std is not None else None,
                    "f_p_raw": f_p_raw,
                    "f_p_corr": f_p_corr,
                    "f_p_corr_std_from_B": (n_dkp_std / extracted) if n_dkp_std is not None else None,
                    "f_B_raw": f_B_raw,
                    "f_B_corr": f_B_corr,
                    "f_B_corr_std_from_B": (n_dkb_std / extracted) if n_dkb_std is not None else None,
                    "f_field_end": f_field_end,
                    "sum_raw_with_field": f_load_raw + f_p_raw + f_B_raw + f_field_end,
                    "sum_corr_with_field": f_load_corr + f_p_corr + f_B_corr + f_field_end,
                }

            by_config_and_N[cfg_id][n_lvl] = entry

    # N1 vs N4 comparison
    n1_vs_n4: dict[str, Any] = {}
    for mode, sigma, _ in ordered_configs:
        cfg_id = _config_id(mode, sigma)
        e1 = by_config_and_N[cfg_id].get("N1")
        e4 = by_config_and_N[cfg_id].get("N4")
        if e1 is None or e4 is None:
            continue
        if "type_B_noise" not in e1 or "type_B_noise" not in e4:
            continue

        b1 = e1["type_B_noise"]
        b4 = e4["type_B_noise"]
        w1 = b1["noise_Wload"]["mean"]
        w4 = b4["noise_Wload"]["mean"]
        p1 = b1["noise_dK_p"]["mean"]
        p4 = b4["noise_dK_p"]["mean"]
        k1 = b1["noise_dK_B11"]["mean"]
        k4 = b4["noise_dK_B11"]["mean"]

        comp: dict[str, Any] = {
            "mode": mode,
            "sigma": float(sigma),
            "noise_Wload_N1": w1,
            "noise_Wload_N4": w4,
            "noise_Wload_ratio_N1_over_N4": (w1 / w4) if abs(w4) > 1e-30 else None,
            "noise_dK_p_N1": p1,
            "noise_dK_p_N4": p4,
            "noise_dK_p_ratio_N1_over_N4": (p1 / p4) if abs(p4) > 1e-30 else None,
            "noise_dK_B11_N1": k1,
            "noise_dK_B11_N4": k4,
            "noise_dK_B11_ratio_N1_over_N4": (k1 / k4) if abs(k4) > 1e-30 else None,
        }

        if "type_A_accounting" in e1 and "type_A_accounting" in e4:
            a1 = e1["type_A_accounting"]
            a4 = e4["type_A_accounting"]
            frac_comp: dict[str, Any] = {
                "extracted_N1": a1["extracted"],
                "extracted_N4": a4["extracted"],
                "extracted_rel_diff_N4_vs_N1": (a4["extracted"] - a1["extracted"]) / a1["extracted"],
            }
            for fname in ("f_load", "f_p", "f_B"):
                raw1 = a1[f"{fname}_raw"]
                raw4 = a4[f"{fname}_raw"]
                cor1 = a1[f"{fname}_corr"]
                cor4 = a4[f"{fname}_corr"]
                s1 = a1[f"{fname}_corr_std_from_B"]
                s4 = a4[f"{fname}_corr_std_from_B"]
                comb_std = math.hypot(s1 or 0.0, s4 or 0.0)
                frac_comp[fname] = {
                    "raw_N1": raw1,
                    "raw_N4": raw4,
                    "raw_diff_N4_minus_N1": raw4 - raw1,
                    "corr_N1": cor1,
                    "corr_N4": cor4,
                    "corr_diff_N4_minus_N1": cor4 - cor1,
                    "std_B_N1": s1,
                    "std_B_N4": s4,
                    "combined_B_std": comb_std,
                    "abs_corr_diff_over_combined_B_std": abs(cor4 - cor1) / comb_std if comb_std > 0.0 else None,
                }
            frac_comp["f_field_end"] = {
                "N1": a1["f_field_end"],
                "N4": a4["f_field_end"],
                "diff_N4_minus_N1": a4["f_field_end"] - a1["f_field_end"],
            }
            comp["type_A_N1_vs_N4"] = frac_comp

        n1_vs_n4[cfg_id] = comp

    # Type C vs Type B (N1)
    type_c_vs_b: dict[str, Any] = {}
    for mode, sigma, _ in ordered_configs:
        cfg_id = _config_id(mode, sigma)
        c_list = C_by_key.get((cfg_id, "N1"), [])
        if not c_list:
            continue
        c_sorted = sorted(c_list, key=lambda r: r["seed"])
        c_valid = [r for r in c_sorted if not r.get("excluded_due_to_growth", False)]
        b_n1 = by_config_and_N[cfg_id]["N1"]["type_B_noise"]
        valid_seeds = {r["seed"] for r in c_valid}
        b_same_seeds = sorted(
            [r for r in B_by_key.get((cfg_id, "N1"), []) if r["seed"] in valid_seeds],
            key=lambda r: r["seed"],
        )

        c_entry: dict[str, Any] = {
            "mode": mode,
            "sigma": float(sigma),
            "n_level": "N1",
            "seeds_all": [r["seed"] for r in c_sorted],
            "seeds_valid": [r["seed"] for r in c_valid],
            "n_excluded_growth": len(c_sorted) - len(c_valid),
            "alpha_T_eV": c_sorted[0]["alpha_T_eV"],
            "alpha_mean_E_eV_target": c_sorted[0]["alpha_mean_E_eV_target"],
            "max_W_E_peak_ratio_vs_A": max(r["W_E_peak_ratio_vs_A"] for r in c_sorted),
            "W_E_peak_ratio_vs_B_same_seed": [r["W_E_peak_ratio_vs_B_same_seed"] for r in c_sorted],
            "C_dK_alpha": _stats([r["dK_total"]["alpha"] for r in c_valid]),
            "C_W_load_final": _stats([r["W_load_final"] for r in c_valid]),
            "C_dK_p": _stats([r["dK_total"]["p"] for r in c_valid]),
            "C_dK_B11": _stats([r["dK_total"]["B11"] for r in c_valid]),
            "B_W_load_final": b_n1["noise_Wload"],
            "B_dK_p": b_n1["noise_dK_p"],
            "B_dK_B11": b_n1["noise_dK_B11"],
            "B_same_seeds_W_load_final": _stats([r["W_load_final"] for r in b_same_seeds]),
            "B_same_seeds_dK_p": _stats([r["dK_total"]["p"] for r in b_same_seeds]),
            "B_same_seeds_dK_B11": _stats([r["dK_total"]["B11"] for r in b_same_seeds]),
        }
        if c_valid:
            c_wl = c_entry["C_W_load_final"]["mean"]
            b_wl = b_n1["noise_Wload"]["mean"]
            c_entry["delta_W_load_C_minus_B"] = c_wl - b_wl
            c_entry["ratio_W_load_C_over_B"] = (c_wl / b_wl) if abs(b_wl) > 1e-30 else None
            if b_same_seeds:
                b2_wl = c_entry["B_same_seeds_W_load_final"]["mean"]
                c_entry["delta_W_load_C_minus_B_same_seeds"] = c_wl - b2_wl
                c_entry["ratio_W_load_C_over_B_same_seeds"] = (c_wl / b2_wl) if abs(b2_wl) > 1e-30 else None
        type_c_vs_b[cfg_id] = c_entry

    derived = {
        "by_config_and_N": by_config_and_N,
        "n1_vs_n4_comparison": n1_vs_n4,
        "type_c_vs_b": type_c_vs_b,
    }
    return derived, gates


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 3A' PIC null-noise control runs.")
    parser.add_argument(
        "--extend-b-n4",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Extend Type B at N4 to all nine configs (default: True).",
    )
    parser.add_argument(
        "--recompute-derived",
        action="store_true",
        help="Recompute derived/gates sections from existing runs in OUT_PATH without re-running PIC.",
    )
    args = parser.parse_args()

    if args.recompute_derived:
        payload = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        derived, gates = _compute_derived(payload["runs"], payload["gates"]["gate1_reproduction"])
        payload["gates"] = gates
        payload["derived"] = derived
        OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"Recomputed derived & gates in {OUT_PATH}", flush=True)
        print(
            f"Gates: G1={gates['gate1_reproduction']['passed']} (max_rel={gates['gate1_reproduction']['max_rel_err']:.2e}), "
            f"G2={gates['gate2_energy_closure']['passed']} (worst_dE={gates['gate2_energy_closure']['worst_max_abs_dE_total']:.4f} J/m^2 in {gates['gate2_energy_closure']['worst_run_id']}), "
            f"G3={gates['gate3_null_stability']['passed']} (worst_ratio={gates['gate3_null_stability']['worst_ratio_all']*100:.3f}% in {gates['gate3_null_stability']['worst_run_id_all']}, "
            f"excluded_C_growth={len(gates['gate3_null_stability']['excluded_C_runs'])})",
            flush=True,
        )
        return

    t_start = time.perf_counter()
    print(f"opentrap.__file__ = {opentrap.__file__}", flush=True)
    dev = default_device()
    print(
        f"=== Stage 3A' PIC Null-Noise Control Runs (device={dev}, extend_b_n4={args.extend_b_n4}) ===",
        flush=True,
    )

    f_grids = {
        "R2_n7": _build_mirror_falpha_grid(2.0),
        "R5_n5": _build_mirror_falpha_grid(5.0),
    }

    runs: list[dict[str, Any]] = []
    repro_runs: dict[str, dict[str, Any]] = {}

    # ------------------------------------------------------------------
    # Step 1: Gate 1 reproduction runs (MUST pass before running matrix)
    # ------------------------------------------------------------------
    print("\n--- Step 1: Gate 1 Reproduction Check (Type A, N1, sigma=40) ---", flush=True)
    for mode in ("R2_n7", "R5_n5"):
        ms = MODE_SPECS[mode]
        qsteps = dict(ms["loads"])[40.0]
        rec = _run_one(
            run_type="A",
            mode=mode,
            f_alpha_grid=f_grids[mode],
            sigma=40.0,
            quench_steps=qsteps,
            n_level="N1",
            n_particles_per_sp=N1_PER_SP,
            seed=ms["published_seed"],
        )
        runs.append(rec)
        repro_runs[rec["config_id"]] = rec

    gate1 = _check_gate1(repro_runs)
    for cfg_id, key_map in gate1["cases"].items():
        for k, info in key_map.items():
            status = "PASS" if info["passed"] else "FAIL"
            print(
                f"  Gate1 [{cfg_id}] {k:22s}: got={info['got']:14.8f} "
                f"ref={info['ref']:14.8f} rel={info['rel_err']:.3e} [{status}]",
                flush=True,
            )
    if not gate1["passed"]:
        print(
            f"\nGATE 1 FAILED (max_rel_err={gate1['max_rel_err']:.3e} > {GATE1_RTOL:.1e}). "
            "Stopping without running the rest of the matrix.",
            flush=True,
        )
        sys.exit(1)
    print(f"Gate 1 PASSED (max_rel_err={gate1['max_rel_err']:.3e} <= {GATE1_RTOL:.1e}).", flush=True)

    # ------------------------------------------------------------------
    # Step 2: Remaining Type A at N1 (all nine configs total)
    # ------------------------------------------------------------------
    print("\n--- Step 2: Remaining Type A at N1 ---", flush=True)
    a_n1_by_cfg: dict[str, dict[str, Any]] = dict(repro_runs)
    for mode, ms in MODE_SPECS.items():
        for sigma, qsteps in ms["loads"]:
            cfg_id = _config_id(mode, sigma)
            if cfg_id in a_n1_by_cfg:
                continue
            rec = _run_one(
                run_type="A",
                mode=mode,
                f_alpha_grid=f_grids[mode],
                sigma=sigma,
                quench_steps=qsteps,
                n_level="N1",
                n_particles_per_sp=N1_PER_SP,
                seed=ms["published_seed"],
            )
            runs.append(rec)
            a_n1_by_cfg[cfg_id] = rec

    # ------------------------------------------------------------------
    # Step 3: Type A at N4 (sigma = 6, 40 for both modes)
    # ------------------------------------------------------------------
    print("\n--- Step 3: Type A at N4 (sigma = 6, 40) ---", flush=True)
    for mode, ms in MODE_SPECS.items():
        for sigma, qsteps in ms["loads"]:
            if sigma not in N4_CORE_SIGMAS:
                continue
            rec = _run_one(
                run_type="A",
                mode=mode,
                f_alpha_grid=f_grids[mode],
                sigma=sigma,
                quench_steps=qsteps,
                n_level="N4",
                n_particles_per_sp=N4_PER_SP,
                seed=ms["published_seed"],
            )
            runs.append(rec)

    # ------------------------------------------------------------------
    # Step 4: Type B at N1 (all nine configs, 3 seeds each)
    # ------------------------------------------------------------------
    print("\n--- Step 4: Type B (Null) at N1 (all 9 configs x 3 seeds) ---", flush=True)
    for mode, ms in MODE_SPECS.items():
        pub = ms["published_seed"]
        for sigma, qsteps in ms["loads"]:
            for seed in (pub, pub + 100, pub + 200):
                rec = _run_one(
                    run_type="B",
                    mode=mode,
                    f_alpha_grid=f_grids[mode],
                    sigma=sigma,
                    quench_steps=qsteps,
                    n_level="N1",
                    n_particles_per_sp=N1_PER_SP,
                    seed=seed,
                )
                runs.append(rec)

    # ------------------------------------------------------------------
    # Step 5: Type C at N1 (sigma = 6, 40 for both modes, 2 seeds each)
    # ------------------------------------------------------------------
    print("\n--- Step 5: Type C (Maxwellian Alpha Control) at N1 (sigma = 6, 40 x 2 seeds) ---", flush=True)
    for mode, ms in MODE_SPECS.items():
        pub = ms["published_seed"]
        for sigma, qsteps in ms["loads"]:
            if sigma not in TYPE_C_SIGMAS:
                continue
            cfg_id = _config_id(mode, sigma)
            a_ref = a_n1_by_cfg[cfg_id]
            T_a_eV = a_ref["alpha_equiv_T_eV"]
            mean_E_eV = a_ref["alpha_mean_E_eV"]
            ref_Ka0 = a_ref["K_0"]["alpha"]
            print(
                f"  [{cfg_id}] target <E_alpha> = {mean_E_eV/1e6:.4f} MeV -> "
                f"Maxwellian T_alpha = {T_a_eV/1e6:.4f} MeV",
                flush=True,
            )
            for seed in (pub, pub + 100):
                rec = _run_one(
                    run_type="C",
                    mode=mode,
                    f_alpha_grid=f_grids[mode],
                    sigma=sigma,
                    quench_steps=qsteps,
                    n_level="N1",
                    n_particles_per_sp=N1_PER_SP,
                    seed=seed,
                    alpha_T_eV=T_a_eV,
                    alpha_mean_E_eV=mean_E_eV,
                    ref_K_alpha_0=ref_Ka0,
                )
                runs.append(rec)

    # ------------------------------------------------------------------
    # Step 6: Type B at N4 (core sigma=6,40 first; then extended to all 9)
    # ------------------------------------------------------------------
    print("\n--- Step 6a: Type B (Null) at N4 (core sigma = 6, 40 x 2 seeds) ---", flush=True)
    for mode, ms in MODE_SPECS.items():
        pub = ms["published_seed"]
        for sigma, qsteps in ms["loads"]:
            if sigma not in N4_CORE_SIGMAS:
                continue
            for seed in (pub, pub + 100):
                rec = _run_one(
                    run_type="B",
                    mode=mode,
                    f_alpha_grid=f_grids[mode],
                    sigma=sigma,
                    quench_steps=qsteps,
                    n_level="N4",
                    n_particles_per_sp=N4_PER_SP,
                    seed=seed,
                )
                runs.append(rec)

    if args.extend_b_n4:
        print("\n--- Step 6b: Type B (Null) at N4 (extended remaining 5 configs x 2 seeds) ---", flush=True)
        for mode, ms in MODE_SPECS.items():
            pub = ms["published_seed"]
            for sigma, qsteps in ms["loads"]:
                if sigma in N4_CORE_SIGMAS:
                    continue
                for seed in (pub, pub + 100):
                    rec = _run_one(
                        run_type="B",
                        mode=mode,
                        f_alpha_grid=f_grids[mode],
                        sigma=sigma,
                        quench_steps=qsteps,
                        n_level="N4",
                        n_particles_per_sp=N4_PER_SP,
                        seed=seed,
                    )
                    runs.append(rec)

    total_wall = time.perf_counter() - t_start
    derived, gates = _compute_derived(runs, gate1)

    n1_walls = [r["wall_seconds"] for r in runs if r["n_level"] == "N1"]
    n4_walls = [r["wall_seconds"] for r in runs if r["n_level"] == "N4"]

    payload = {
        "metadata": {
            "script": "scripts/run_stage3a_pic_null_control.py",
            "opentrap_file": str(opentrap.__file__),
            "device": dev,
            "B0_T": 10.0,
            "T_p_keV": 300.0,
            "T_B_keV": 300.0,
            "T_e_keV": 150.0,
            "n_i_m3": 1.0e20,
            "n_B_over_n_p": 0.176,
            "n_alpha_frac": 0.02,
            "include_n3_em_inductive": True,
            "N1_particles_per_sp": N1_PER_SP,
            "N4_particles_per_sp": N4_PER_SP,
            "extend_b_n4": bool(args.extend_b_n4),
            "n_runs_total": len(runs),
            "run_counts_by_type_and_N": {
                f"{rt}_{nl}": sum(1 for r in runs if r["run_type"] == rt and r["n_level"] == nl)
                for rt in ("A", "B", "C")
                for nl in ("N1", "N4")
                if any(r["run_type"] == rt and r["n_level"] == nl for r in runs)
            },
            "total_wall_seconds": round(total_wall, 2),
            "wall_seconds_range_N1": [min(n1_walls), max(n1_walls)] if n1_walls else None,
            "wall_seconds_range_N4": [min(n4_walls), max(n4_walls)] if n4_walls else None,
        },
        "gates": gates,
        "derived": derived,
        "runs": runs,
    }

    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {len(runs)} runs -> {OUT_PATH} (total wall {total_wall:.2f} s)", flush=True)
    print(
        f"Gates: G1={gates['gate1_reproduction']['passed']} (max_rel={gates['gate1_reproduction']['max_rel_err']:.2e}), "
        f"G2={gates['gate2_energy_closure']['passed']} (worst_dE={gates['gate2_energy_closure']['worst_max_abs_dE_total']:.4f} J/m^2 in {gates['gate2_energy_closure']['worst_run_id']}), "
        f"G3={gates['gate3_null_stability']['passed']} (worst_ratio={gates['gate3_null_stability']['worst_ratio_all']*100:.3f}% in {gates['gate3_null_stability']['worst_run_id_all']})",
        flush=True,
    )


if __name__ == "__main__":
    main()
