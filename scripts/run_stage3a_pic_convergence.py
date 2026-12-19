"""Stage 3A' prep check 1b: PIC particle-number convergence of saturation and energy split.

Measures particle-number convergence across N1, N4, N16, and N64 (if GPU memory
and per-run wall time allow) for R2_n7 and R5_n5 at 2x published main-phase
duration (52000 and 56000 steps) with sigma=40, quench_steps=4000, comparing
unseeded (noise) vs fixed-amplitude sinusoidal-seeded Type A runs alongside
Type B null-noise controls.
"""

from __future__ import annotations

import argparse
import gc
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import warp as wp

import opentrap
from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import GyrotropicGrid
from opentrap.pic1d3v import PICConfig, PICSpeciesSpec, default_device, run_pic1d3v
from opentrap.runctl import (
    JsonlCheckpoint,
    PauseRequest,
    Phase,
    RunReporter,
    lower_priority,
    priority_class,
    set_priority,
    strip_fresh_flag,
)
from opentrap.scan import coherent_species_shares
from opentrap.species import E_CHARGE, make_species

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_stage3a_pic_null_control import (  # noqa: E402
    GATE1_KEYS,
    GATE1_RTOL,
    GATE2_MAX_DE,
    STAGE2B_PATH,
    _build_mirror_falpha_grid,
    _stats,
)

ROOT = SCRIPT_DIR.parent
OUT_PATH = ROOT / "findings" / "stage3a_pic_convergence.json"

N_LEVELS: list[tuple[str, int]] = [
    ("N1", 98304),
    ("N4", 393216),
    ("N16", 1572864),
    ("N64", 6291456),
]
N_LEVEL_MAP: dict[str, int] = dict(N_LEVELS)

# Seed counts per (run_type, start, n_level)
MATRIX_SEED_COUNTS: dict[tuple[str, str], dict[str, int]] = {
    ("A", "noise"): {"N1": 3, "N4": 3, "N16": 2, "N64": 1},
    ("A", "seeded"): {"N1": 3, "N4": 3, "N16": 2, "N64": 1},
    ("B", "noise"): {"N1": 3, "N4": 2, "N16": 2, "N64": 1},
}

SIGMA_LOAD = 40.0
QUENCH_STEPS = 4000
TRACE_POINTS = 160
TARGET_SEED_FIELD_ENERGY = 0.05  # J/m^2 at t = 0 on R2_n7 at N16
GATE3_MAX_REL_ERR = 0.20
N64_MIN_FREE_MIB = 2048.0
N64_MAX_EST_RUN_SECONDS = 900.0  # 15 minutes per run cap

MODE_SPECS: dict[str, dict[str, Any]] = {
    "R2_n7": {
        "R_mirror": 2.0,
        "n_harm": 7,
        "k_perp_rho_p": 2.92,
        "k_par": 0.3,
        "n_alpha_frac": 0.02,
        "published_n_steps": 26000,
        "n_steps": 52000,
        "quench_steps": QUENCH_STEPS,
        "sigma": SIGMA_LOAD,
        "dt_over_Omp": 0.02,
        "allowed_modes": (1,),
        "diag_every": 20,
        "published_seed": 101,
        "nx": 64,
        "include_n3": True,
    },
    "R5_n5": {
        "R_mirror": 5.0,
        "n_harm": 5,
        "k_perp_rho_p": 4.44,
        "k_par": 0.3,
        "n_alpha_frac": 0.02,
        "published_n_steps": 28000,
        "n_steps": 56000,
        "quench_steps": QUENCH_STEPS,
        "sigma": SIGMA_LOAD,
        "dt_over_Omp": 0.02,
        "allowed_modes": (1,),
        "diag_every": 20,
        "published_seed": 103,
        "nx": 64,
        "include_n3": True,
    },
}

CONVERGENCE_QUANTITIES = (
    "extracted_frac_end_main",
    "f_load_corr",
    "f_p_corr",
    "f_B_corr",
)


def _plasma_setup(mode: str) -> dict[str, Any]:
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
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    Om_p = sp_p.omega_c(B0, signed=False)
    Om_a = sp_a.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)

    k_perp = ms["k_perp_rho_p"] / rho_p
    k_par = ms["k_par"]
    k_mag = math.hypot(k_perp, k_par)
    theta_rad = math.atan2(k_par, k_perp)
    Lx = 2.0 * math.pi / k_mag

    return {
        "B0": B0,
        "n_i": n_i,
        "n_p": n_p,
        "n_B": n_B,
        "n_a": n_a,
        "n_e": n_e,
        "sp_p": sp_p,
        "sp_B": sp_B,
        "sp_e": sp_e,
        "sp_a": sp_a,
        "Om_p": Om_p,
        "Om_a": Om_a,
        "rho_p": rho_p,
        "k_perp": k_perp,
        "k_par": k_par,
        "k_mag": k_mag,
        "theta_rad": theta_rad,
        "Lx": Lx,
    }


def _compute_disp_es_ref(mode: str, f_alpha: GyrotropicGrid) -> dict[str, float]:
    """Compute linear disp_es (ES+N3) reference exactly as run_stage2b_pic.py does."""
    ms = MODE_SPECS[mode]
    ps = _plasma_setup(mode)
    entries = [
        DispersionSpecies(ps["sp_p"]),
        DispersionSpecies(ps["sp_B"]),
        DispersionSpecies(ps["sp_e"]),
        DispersionSpecies(ps["sp_a"], dist=f_alpha),
    ]
    disp_es = ElectrostaticDispersion(
        entries,
        ps["B0"],
        electron_landau_mode="cutoff_c",
        include_finite_beta_e=ms["include_n3"],
    )
    n_harm = ms["n_harm"]
    Om_a = ps["Om_a"]
    Om_p = ps["Om_p"]

    best_root = None
    for shift in (0.04, 0.08, 0.12, -0.02):
        for g_seed in (0.025, 0.010, 0.004):
            r = disp_es.solve_root(
                complex((n_harm + shift) * Om_a, g_seed * Om_p),
                ps["k_perp"],
                ps["k_par"],
                rel_tol=1e-9,
                max_iter=45,
            )
            if r.converged and r.omega.imag > 1e-4 * Om_p and abs(r.omega.real / Om_a - n_harm) < 0.75:
                if best_root is None or r.omega.imag > best_root.omega.imag:
                    best_root = r

    if best_root is None:
        raise RuntimeError(f"Failed to find linear disp_es root for {mode}")

    shares_es = coherent_species_shares(best_root)
    return {
        "omega_r_over_Om_p": float(best_root.omega.real / Om_p),
        "omega_r_over_Om_a": float(best_root.omega.real / Om_a),
        "gamma_over_Om_p": float(best_root.omega.imag / Om_p),
        "f_p_coherent": float(shares_es.get("f_p", 0.0)),
        "f_B_coherent": float(shares_es.get("f_B", 0.0)),
        "f_e_coherent": float(shares_es.get("f_e", 0.0)),
        "P0_alpha_over_WE": float(-best_root.power_ratio_P0.get("alpha", 0.0)),
    }


def _particle_counts(run_type: str, n_particles_per_sp: int, n_B: float, n_p: float) -> dict[str, int]:
    n_p_part = int(round(n_particles_per_sp * 2.0 / 8.0)) * 8
    n_B_part = max(8192, int(round((n_p_part * (n_B / n_p)) / 8.0)) * 8)
    counts: dict[str, int] = {"p": n_p_part, "B11": n_B_part}
    if run_type == "A":
        n_a_part = max(32768, int(round((n_particles_per_sp * 0.75) / 8.0)) * 8)
        counts["alpha"] = n_a_part
    return counts


def _measure_initial_field_energy(
    mode: str,
    f_alpha_grid: GyrotropicGrid,
    n_particles_per_sp: int,
    seed_displacement_frac: float,
    seed: int,
) -> dict[str, float]:
    """Run a 0-step PIC initialization to measure exact W_E(0) and W_e_par(0)."""
    ms = MODE_SPECS[mode]
    ps = _plasma_setup(mode)
    counts = _particle_counts("A", n_particles_per_sp, ps["n_B"], ps["n_p"])
    cfg = PICConfig(
        B0=ps["B0"],
        Lx=ps["Lx"],
        nx=ms["nx"],
        theta_rad=ps["theta_rad"],
        dt=ms["dt_over_Omp"] / ps["Om_p"],
        n_steps=0,
        quench_steps=0,
        quench_sigma_over_eps0_Omp=ms["sigma"],
        electron_species=ps["sp_e"],
        electron_model="fluid_parallel" if ps["k_par"] > 0.0 else "static_dielectric",
        include_n3_em_inductive=ms["include_n3"],
        use_rel_electron_inertia=True,
        allowed_modes=ms["allowed_modes"],
        seed_mode=1,
        seed_displacement_frac=seed_displacement_frac,
        diag_every=ms["diag_every"],
        rng_seed=seed,
    )
    specs = [
        PICSpeciesSpec(ps["sp_p"], n_particles=counts["p"], k_phi=8),
        PICSpeciesSpec(ps["sp_B"], n_particles=counts["B11"], k_phi=8),
        PICSpeciesSpec(ps["sp_a"], n_particles=counts["alpha"], dist=f_alpha_grid, k_phi=8),
    ]
    res = run_pic1d3v(specs, cfg, omega_p_ref=ps["Om_p"])
    we0 = float(res.W_E[0])
    wep0 = float(res.W_e_par[0])
    return {
        "W_E_0": we0,
        "W_e_par_0": wep0,
        "W_field_0": we0 + wep0,
    }


def _calibrate_seed(f_grids: dict[str, GyrotropicGrid]) -> dict[str, Any]:
    """Calibrate seed_displacement_frac once on R2_n7 at N16 for W_E(0)+W_e_par(0) ~ 0.05 J/m^2."""
    probe_frac = 1.0e-4
    probe = _measure_initial_field_energy(
        "R2_n7",
        f_grids["R2_n7"],
        N_LEVEL_MAP["N16"],
        probe_frac,
        MODE_SPECS["R2_n7"]["published_seed"],
    )
    exact_frac = probe_frac * math.sqrt(TARGET_SEED_FIELD_ENERGY / probe["W_field_0"])
    # Round cleanly to 2 significant digits so R2_n7 sits at ~0.0503 J/m^2 (and R5_n5 ~ 0.0250 J/m^2)
    chosen_frac = float(f"{exact_frac:.2g}")

    per_mode: dict[str, Any] = {}
    for mode in ("R2_n7", "R5_n5"):
        per_mode[mode] = _measure_initial_field_energy(
            mode,
            f_grids[mode],
            N_LEVEL_MAP["N16"],
            chosen_frac,
            MODE_SPECS[mode]["published_seed"],
        )

    wf_r2 = per_mode["R2_n7"]["W_field_0"]
    if not (0.5 * TARGET_SEED_FIELD_ENERGY <= wf_r2 <= 2.0 * TARGET_SEED_FIELD_ENERGY):
        raise RuntimeError(
            f"Seed calibration failed on R2_n7 N16: W_field_0={wf_r2:.6e} J/m^2 "
            f"outside factor of 2 of {TARGET_SEED_FIELD_ENERGY} J/m^2"
        )

    return {
        "calibration_mode": "R2_n7",
        "calibration_n_level": "N16",
        "calibration_n_particles_per_sp": N_LEVEL_MAP["N16"],
        "target_W_field_0_Jm2": TARGET_SEED_FIELD_ENERGY,
        "probe_seed_displacement_frac": probe_frac,
        "probe_R2_n7_W_field_0": probe["W_field_0"],
        "exact_seed_displacement_frac": exact_frac,
        "chosen_seed_displacement_frac": chosen_frac,
        "initial_field_energy_by_mode_N16": per_mode,
    }


def _find_first_sat(
    t_gyro_main: np.ndarray,
    ext_main: np.ndarray,
    *,
    smooth_gyro: float = 1.0,
    drop_frac: float = 0.05,
    min_abs_Jm2: float = 2.0,
) -> tuple[float | None, float | None]:
    """Find first local maximum of alpha extraction -dK_alpha followed by >= 5% drop.

    Uses a 1.0-gyro-period boxcar average to reject sub-gyro-period wave
    sloshing ripple and an adaptive noise floor in [2.0, 10.0] J/m^2 to avoid
    early thermal-noise spikes around t = 0, then reports the exact local peak
    time and raw -dK_alpha within that peak window.
    """
    n = int(ext_main.size)
    if n < 5:
        return None, None

    dt_g = float(t_gyro_main[1] - t_gyro_main[0])
    w = max(1, int(round(smooth_gyro / max(dt_g, 1e-30))))
    if w % 2 == 0:
        w += 1
    if w > 1 and n > w:
        pad = w // 2
        padded = np.pad(ext_main, (pad, pad), mode="edge")
        kernel = np.ones(w, dtype=np.float64) / float(w)
        ys = np.convolve(padded, kernel, mode="valid")
    else:
        ys = ext_main

    min_peak = min(10.0, max(min_abs_Jm2, 0.10 * float(np.max(ys))))
    running_max = -1.0e300
    i_max = -1
    for i in range(n):
        val = float(ys[i])
        if val > running_max:
            running_max = val
            i_max = i
        elif running_max >= min_peak and val <= (1.0 - drop_frac) * running_max:
            lo = max(0, i_max - max(1, w // 2))
            hi = min(n, i_max + max(1, w // 2) + 1)
            i_exact = lo + int(np.argmax(ext_main[lo:hi]))
            return float(t_gyro_main[i_exact]), float(ext_main[i_exact])

    return None, None


def _stats_nullable(vals: list[float | None]) -> dict[str, Any]:
    valid = [float(v) for v in vals if v is not None]
    base = _stats(valid)
    base["n_total"] = len(vals)
    base["n_valid"] = len(valid)
    base["raw_values"] = [float(v) if v is not None else None for v in vals]
    return base


def _run_one(
    *,
    run_type: str,
    start: str,
    seed_displacement_frac: float,
    mode: str,
    f_alpha_grid: GyrotropicGrid,
    disp_es_ref: dict[str, float],
    n_level: str,
    n_particles_per_sp: int,
    seed: int,
    n_steps_override: int | None = None,
    run_id_override: str | None = None,
) -> dict[str, Any]:
    ms = MODE_SPECS[mode]
    ps = _plasma_setup(mode)
    n_steps = int(ms["n_steps"] if n_steps_override is None else n_steps_override)
    quench_steps = int(ms["quench_steps"])
    sigma = float(ms["sigma"])

    cfg = PICConfig(
        B0=ps["B0"],
        Lx=ps["Lx"],
        nx=ms["nx"],
        theta_rad=ps["theta_rad"],
        dt=ms["dt_over_Omp"] / ps["Om_p"],
        n_steps=n_steps,
        quench_steps=quench_steps,
        quench_sigma_over_eps0_Omp=sigma,
        electron_species=ps["sp_e"],
        electron_model="fluid_parallel" if ps["k_par"] > 0.0 else "static_dielectric",
        include_n3_em_inductive=ms["include_n3"],
        use_rel_electron_inertia=True,
        allowed_modes=ms["allowed_modes"],
        seed_mode=1,
        seed_displacement_frac=float(seed_displacement_frac),
        diag_every=ms["diag_every"],
        rng_seed=seed,
    )

    counts = _particle_counts(run_type, n_particles_per_sp, ps["n_B"], ps["n_p"])
    specs: list[PICSpeciesSpec] = [
        PICSpeciesSpec(ps["sp_p"], n_particles=counts["p"], k_phi=8),
        PICSpeciesSpec(ps["sp_B"], n_particles=counts["B11"], k_phi=8),
    ]
    if run_type == "A":
        specs.append(PICSpeciesSpec(ps["sp_a"], n_particles=counts["alpha"], dist=f_alpha_grid, k_phi=8))
    elif run_type != "B":
        raise ValueError(f"Unsupported run_type {run_type!r}")

    res = run_pic1d3v(specs, cfg, omega_p_ref=ps["Om_p"])

    main_idx = np.flatnonzero(res.lambda_ramp >= 0.5)
    n_main = int(main_idx.size)
    i_q = int(main_idx[-1])
    i_win_start = int(math.floor(0.9 * n_main))
    main_tail = slice(i_win_start, n_main)
    n_tail = n_main - i_win_start
    i_half_tail = i_win_start + n_tail // 2
    base_slice = slice(5, min(16, n_main))

    dK_main: dict[str, float] = {}
    dK_quench: dict[str, float] = {}
    dK_total: dict[str, float] = {}
    dK_coh_main: dict[str, float] = {}
    dK_coh_quench: dict[str, float] = {}
    dK_coh_total: dict[str, float] = {}
    K_0: dict[str, float] = {}
    K_coh_0: dict[str, float] = {}
    dK_end_main: dict[str, float] = {}
    dK_end_main_rel_5_15: dict[str, float] = {}
    dK_coh_end_main: dict[str, float] = {}
    dK_coh_end_main_rel_5_15: dict[str, float] = {}
    base_K_5_15: dict[str, float] = {}
    base_K_coh_5_15: dict[str, float] = {}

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

        k_tail_mean = float(np.mean(K_arr[main_tail]))
        kc_tail_mean = float(np.mean(Kc_arr[main_tail]))
        k_base = float(np.mean(K_arr[base_slice]))
        kc_base = float(np.mean(Kc_arr[base_slice]))
        base_K_5_15[sp_name] = k_base
        base_K_coh_5_15[sp_name] = kc_base
        dK_end_main[sp_name] = k_tail_mean - float(K_arr[0])
        dK_end_main_rel_5_15[sp_name] = k_tail_mean - k_base
        dK_coh_end_main[sp_name] = kc_tail_mean - float(Kc_arr[0])
        dK_coh_end_main_rel_5_15[sp_name] = kc_tail_mean - kc_base

    W_field = res.W_E + res.W_e_par
    W_field_0 = float(W_field[0])
    W_field_q = float(np.mean(W_field[max(0, i_q - 9) : i_q + 1]))
    W_field_end = float(np.mean(W_field[-10:]))
    W_load_final = float(res.W_load[-1])
    max_abs_dE_total = float(np.max(np.abs(res.E_total - res.E_total[0])))
    W_E_peak_main = float(res.summary["W_E_peak"])
    W_E_peak_all = float(np.max(res.W_E))
    W_E_plateau = float(np.mean(res.W_E[main_tail]))

    t_first_sat: float | None = None
    extracted_first_sat: float | None = None
    extracted_end_main: float | None = None
    extracted_end_main_min: float | None = None
    extracted_end_main_max: float | None = None
    extracted_end_main_trend: float | None = None
    extracted_frac_end_main: float | None = None
    extracted_frac_end_main_min: float | None = None
    extracted_frac_end_main_max: float | None = None
    still_climbing: bool | None = None

    if run_type == "A":
        ext_main = -(res.K_species["alpha"][:n_main] - res.K_species["alpha"][0])
        t_first_sat, extracted_first_sat = _find_first_sat(res.t_gyro_p[:n_main], ext_main)
        ext_tail = ext_main[main_tail]
        extracted_end_main = float(np.mean(ext_tail))
        extracted_end_main_min = float(np.min(ext_tail))
        extracted_end_main_max = float(np.max(ext_tail))
        first_half = float(np.mean(ext_main[i_win_start:i_half_tail]))
        second_half = float(np.mean(ext_main[i_half_tail:n_main]))
        extracted_end_main_trend = second_half - first_half
        k_a0 = K_0["alpha"]
        extracted_frac_end_main = extracted_end_main / k_a0
        extracted_frac_end_main_min = extracted_end_main_min / k_a0
        extracted_frac_end_main_max = extracted_end_main_max / k_a0
        # Mechanical climbing indicator: positive trend over last 10% exceeding 5% of mean level
        still_climbing = bool(
            extracted_end_main_trend > 0.05 * max(abs(extracted_end_main), 1.0)
        )

    # Exact 160-point downsampled trace
    n_tot = len(res.t)
    if n_tot <= TRACE_POINTS:
        idx_ds = list(range(n_tot))
    else:
        idx_ds = [int(i) for i in np.round(np.linspace(0, n_tot - 1, TRACE_POINTS)).astype(int)]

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

    cfg_id = f"{mode}_sig{int(round(sigma))}"
    run_id = run_id_override or f"{run_type}_{start}_{cfg_id}_{n_level}_seed{seed}"

    gamma_pic = float(res.summary["gamma_pic_over_Om_p"])
    omega_r_pic = float(res.summary["omega_r_pic_over_Om_p"])
    gamma_es = float(disp_es_ref["gamma_over_Om_p"])
    gamma_rel_err = abs(gamma_pic - gamma_es) / max(abs(gamma_es), 1e-30)

    rec: dict[str, Any] = {
        "run_id": run_id,
        "run_type": run_type,
        "start": start,
        "seed_displacement_frac": float(seed_displacement_frac),
        "mode": mode,
        "config_id": cfg_id,
        "sigma": sigma,
        "n_steps": n_steps,
        "quench_steps": quench_steps,
        "n_level": n_level,
        "n_particles_per_sp": int(n_particles_per_sp),
        "particle_counts": counts,
        "seed": int(seed),
        "Lx": float(ps["Lx"]),
        "n_alpha_m3": float(ps["n_a"]),
        "n_e_m3": float(ps["n_e"]),
        "wall_seconds": round(float(res.wall_seconds), 3),
        "device": str(res.device),
        "i_q": i_q,
        "end_main_window": {
            "i_start": i_win_start,
            "i_end_inclusive": i_q,
            "n_samples": n_tail,
            "t_gyro_start": round(float(res.t_gyro_p[i_win_start]), 4),
            "t_gyro_end": round(float(res.t_gyro_p[i_q]), 4),
        },
        "K_0": K_0,
        "K_coh_0": K_coh_0,
        "baseline_5_15": {"K": base_K_5_15, "K_coh": base_K_coh_5_15},
        "dK_main": dK_main,
        "dK_quench": dK_quench,
        "dK_total": dK_total,
        "dK_coh_main": dK_coh_main,
        "dK_coh_quench": dK_coh_quench,
        "dK_coh_total": dK_coh_total,
        "dK_end_main": dK_end_main,
        "dK_end_main_rel_5_15": dK_end_main_rel_5_15,
        "dK_coh_end_main": dK_coh_end_main,
        "dK_coh_end_main_rel_5_15": dK_coh_end_main_rel_5_15,
        "W_load_final": W_load_final,
        "W_field_0": W_field_0,
        "W_field_q": W_field_q,
        "W_field_end": W_field_end,
        "W_E_peak_main": W_E_peak_main,
        "W_E_peak_all": W_E_peak_all,
        "W_E_plateau": W_E_plateau,
        "max_abs_dE_total": max_abs_dE_total,
        "t_first_sat": t_first_sat,
        "extracted_first_sat": extracted_first_sat,
        "extracted_end_main": extracted_end_main,
        "extracted_end_main_min": extracted_end_main_min,
        "extracted_end_main_max": extracted_end_main_max,
        "extracted_end_main_trend": extracted_end_main_trend,
        "still_climbing": still_climbing,
        "extracted_frac_end_main": extracted_frac_end_main,
        "extracted_frac_end_main_min": extracted_frac_end_main_min,
        "extracted_frac_end_main_max": extracted_frac_end_main_max,
        "gamma_pic_over_Om_p": gamma_pic,
        "omega_r_pic_over_Om_p": omega_r_pic,
        "disp_es_ref": disp_es_ref,
        "gamma_rel_err_vs_disp_es": gamma_rel_err,
        "pic_summary": {k: float(v) for k, v in res.summary.items()},
        "trace": trace,
    }

    if run_type == "A":
        mean_E_J = K_0["alpha"] / (ps["n_a"] * ps["Lx"])
        rec["alpha_mean_E_eV"] = float(mean_E_J / E_CHARGE)
        rec["alpha_equiv_T_eV"] = float((2.0 / 3.0) * rec["alpha_mean_E_eV"])

    t_sat_s = f"{t_first_sat:5.1f}" if t_first_sat is not None else " none"
    ext_sat_s = f"{extracted_first_sat:6.2f}" if extracted_first_sat is not None else "  none"
    ext_end_s = f"{extracted_end_main:6.2f}" if extracted_end_main is not None else "   n/a"
    print(
        f"[{run_id:34s}] {res.wall_seconds:6.2f}s | "
        f"gam={gamma_pic:+.4f}({gamma_es:.4f}) | "
        f"sat1=({t_sat_s},{ext_sat_s}) end={ext_end_s} | "
        f"WEp={W_E_plateau:6.3f} Wload={W_load_final:7.3f} | "
        f"max|dE|={max_abs_dE_total:.2e}",
        flush=True,
    )
    del res
    gc.collect()
    return rec


def _check_gate1(repro_run: dict[str, Any]) -> dict[str, Any]:
    with STAGE2B_PATH.open("r", encoding="utf-8") as fh:
        stage2b = json.load(fh)
    ref_by_id = {c["case_id"]: c["pic_summary"] for c in stage2b["cases"]}

    cfg_id = "R2_n7_sig40"
    got_s = repro_run["pic_summary"]
    ref_s = ref_by_id[cfg_id]
    key_report: dict[str, Any] = {}
    max_rel = 0.0
    passed = True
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

    return {
        "passed": passed,
        "rtol": GATE1_RTOL,
        "max_rel_err": max_rel,
        "case_id": cfg_id,
        "keys": key_report,
    }


def _nearest_std(
    level_order: list[str],
    target_lvl: str,
    rows_by_lvl: dict[str, dict[str, Any]],
    qty_getter,
) -> tuple[float, str]:
    """Return sample std for target_lvl, or nearest level with n >= 2 if n == 1."""
    row = rows_by_lvl[target_lvl]
    st = qty_getter(row)
    if st["std"] is not None:
        return float(st["std"]), target_lvl

    idx = level_order.index(target_lvl)
    best_dist = 10**9
    best_lvl = None
    best_std = 0.0
    for j, cand in enumerate(level_order):
        if cand not in rows_by_lvl:
            continue
        cst = qty_getter(rows_by_lvl[cand])
        if cst["std"] is not None:
            dist = abs(j - idx)
            if dist < best_dist:
                best_dist = dist
                best_lvl = cand
                best_std = float(cst["std"])
    if best_lvl is None:
        return 0.0, "none"
    return best_std, best_lvl


def _compute_derived(
    runs: list[dict[str, Any]],
    gate1: dict[str, Any],
    gate1_repro_run: dict[str, Any],
    disp_es_refs: dict[str, dict[str, float]],
) -> tuple[dict[str, Any], dict[str, Any]]:
    # Index runs
    A_by_key: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    B_by_key: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for r in runs:
        if r["run_type"] == "A":
            A_by_key.setdefault((r["mode"], r["start"], r["n_level"]), []).append(r)
        elif r["run_type"] == "B":
            B_by_key.setdefault((r["mode"], r["n_level"]), []).append(r)

    level_names = [lvl for lvl, _ in N_LEVELS]

    # Gate 2: energy closure across ALL runs (including Gate 1 repro)
    all_checked = [gate1_repro_run] + runs
    worst_dE = -1.0
    worst_dE_id = ""
    for r in all_checked:
        if r["max_abs_dE_total"] > worst_dE:
            worst_dE = float(r["max_abs_dE_total"])
            worst_dE_id = r["run_id"]

    closure_by_N: dict[str, Any] = {}
    for lvl in level_names:
        sub = [r for r in runs if r["n_level"] == lvl]
        if not sub:
            continue
        worst_r = max(sub, key=lambda x: x["max_abs_dE_total"])
        vals = [float(x["max_abs_dE_total"]) for x in sub]
        closure_by_N[lvl] = {
            "n_runs": len(sub),
            "min": float(min(vals)),
            "median": float(np.median(vals)),
            "max": float(max(vals)),
            "worst_run_id": worst_r["run_id"],
        }

    # Direct duration comparison: R2_n7 noise N1 seed 101 at 26k vs 52k steps
    n1_long_match = next(
        (
            r
            for r in runs
            if r["run_type"] == "A"
            and r["start"] == "noise"
            and r["mode"] == "R2_n7"
            and r["n_level"] == "N1"
            and r["seed"] == 101
        ),
        None,
    )
    duration_dE_comparison = {
        "repro_26k_max_abs_dE_total": float(gate1_repro_run["max_abs_dE_total"]),
        "long_52k_max_abs_dE_total": float(n1_long_match["max_abs_dE_total"]) if n1_long_match else None,
        "ratio_52k_over_26k": (
            float(n1_long_match["max_abs_dE_total"]) / max(float(gate1_repro_run["max_abs_dE_total"]), 1e-30)
            if n1_long_match
            else None
        ),
    }

    gate2 = {
        "passed": bool(worst_dE <= GATE2_MAX_DE),
        "threshold_Jm2": GATE2_MAX_DE,
        "worst_max_abs_dE_total": worst_dE,
        "worst_run_id": worst_dE_id,
        "by_N": closure_by_N,
        "duration_comparison_R2_n7_N1_seed101": duration_dE_comparison,
    }

    # Gate 3: seeded linear phase at N16 (and N64 if run)
    g3_checks: list[dict[str, Any]] = []
    for mode in ("R2_n7", "R5_n5"):
        gamma_es = float(disp_es_refs[mode]["gamma_over_Om_p"])
        for lvl in ("N16", "N64"):
            for r in sorted(A_by_key.get((mode, "seeded", lvl), []), key=lambda x: x["seed"]):
                g_pic = float(r["gamma_pic_over_Om_p"])
                rel_err = abs(g_pic - gamma_es) / max(abs(gamma_es), 1e-30)
                g3_checks.append(
                    {
                        "run_id": r["run_id"],
                        "mode": mode,
                        "n_level": lvl,
                        "seed": r["seed"],
                        "gamma_pic_over_Om_p": g_pic,
                        "gamma_disp_es_over_Om_p": gamma_es,
                        "rel_err": rel_err,
                        "passed": bool(rel_err <= GATE3_MAX_REL_ERR),
                    }
                )

    gate3 = {
        "passed": bool(g3_checks and all(c["passed"] for c in g3_checks)),
        "max_rel_err_threshold": GATE3_MAX_REL_ERR,
        "n_passed": sum(1 for c in g3_checks if c["passed"]),
        "n_total": len(g3_checks),
        "worst_rel_err": max((c["rel_err"] for c in g3_checks), default=None),
        "checks": g3_checks,
    }

    gates = {
        "gate1_reproduction": gate1,
        "gate2_energy_closure": gate2,
        "gate3_seeded_linear_phase": gate3,
    }

    # Type B noise summary per mode and N + ratio to next N up
    noise_by_mode_and_N: dict[str, dict[str, Any]] = {}
    noise_ratios_by_mode: dict[str, dict[str, Any]] = {}
    for mode in ("R2_n7", "R5_n5"):
        noise_by_mode_and_N[mode] = {}
        present_lvls: list[str] = []
        for lvl in level_names:
            b_list = sorted(B_by_key.get((mode, lvl), []), key=lambda x: x["seed"])
            if not b_list:
                continue
            present_lvls.append(lvl)
            noise_by_mode_and_N[mode][lvl] = {
                "mode": mode,
                "n_level": lvl,
                "n_particles_per_sp": N_LEVEL_MAP[lvl],
                "particle_counts": b_list[0]["particle_counts"],
                "seeds": [r["seed"] for r in b_list],
                "noise_Wload": _stats([r["W_load_final"] for r in b_list]),
                "noise_dK_p": _stats([r["dK_total"]["p"] for r in b_list]),
                "noise_dK_B11": _stats([r["dK_total"]["B11"] for r in b_list]),
                "noise_dK_p_main": _stats([r["dK_main"]["p"] for r in b_list]),
                "noise_dK_p_quench": _stats([r["dK_quench"]["p"] for r in b_list]),
                "noise_dK_B11_main": _stats([r["dK_main"]["B11"] for r in b_list]),
                "noise_dK_B11_quench": _stats([r["dK_quench"]["B11"] for r in b_list]),
                "W_E_plateau": _stats([r["W_E_plateau"] for r in b_list]),
                "W_field_q": _stats([r["W_field_q"] for r in b_list]),
                "W_field_end": _stats([r["W_field_end"] for r in b_list]),
            }

        ratios: dict[str, Any] = {}
        for i, lvl in enumerate(present_lvls):
            if i + 1 < len(present_lvls):
                nxt = present_lvls[i + 1]
                w_lo = noise_by_mode_and_N[mode][lvl]["noise_Wload"]["mean"]
                w_hi = noise_by_mode_and_N[mode][nxt]["noise_Wload"]["mean"]
                ratio = (w_lo / w_hi) if abs(w_hi) > 1e-30 else None
                noise_by_mode_and_N[mode][lvl]["next_N_up"] = nxt
                noise_by_mode_and_N[mode][lvl]["noise_Wload_ratio_over_next_N_up"] = ratio
                ratios[f"{lvl}_over_{nxt}"] = {
                    "Wload_lo": w_lo,
                    "Wload_hi": w_hi,
                    "ratio": ratio,
                }
            else:
                noise_by_mode_and_N[mode][lvl]["next_N_up"] = None
                noise_by_mode_and_N[mode][lvl]["noise_Wload_ratio_over_next_N_up"] = None
        noise_ratios_by_mode[mode] = ratios

    # Type A per (mode, start, N) summary and noise-corrected post-quench accounting
    by_mode_start_and_N: dict[str, dict[str, dict[str, Any]]] = {}
    convergence_verdicts: dict[str, dict[str, dict[str, Any]]] = {}

    for mode in ("R2_n7", "R5_n5"):
        by_mode_start_and_N[mode] = {}
        convergence_verdicts[mode] = {}
        for start in ("noise", "seeded"):
            by_mode_start_and_N[mode][start] = {}
            ran_lvls: list[str] = []

            for lvl in level_names:
                a_list = sorted(A_by_key.get((mode, start, lvl), []), key=lambda x: x["seed"])
                if not a_list:
                    continue
                ran_lvls.append(lvl)
                b_noise = noise_by_mode_and_N[mode].get(lvl)

                row: dict[str, Any] = {
                    "mode": mode,
                    "start": start,
                    "n_level": lvl,
                    "n_particles_per_sp": N_LEVEL_MAP[lvl],
                    "particle_counts": a_list[0]["particle_counts"],
                    "seeds": [r["seed"] for r in a_list],
                    "n_seeds": len(a_list),
                    "extracted_frac_end_main": _stats([r["extracted_frac_end_main"] for r in a_list]),
                    "extracted_end_main": _stats([r["extracted_end_main"] for r in a_list]),
                    "extracted_end_main_min": _stats([r["extracted_end_main_min"] for r in a_list]),
                    "extracted_end_main_max": _stats([r["extracted_end_main_max"] for r in a_list]),
                    "extracted_end_main_trend": _stats([r["extracted_end_main_trend"] for r in a_list]),
                    "n_still_climbing": sum(1 for r in a_list if r["still_climbing"]),
                    "still_climbing_per_seed": [bool(r["still_climbing"]) for r in a_list],
                    "extracted_first_sat": _stats_nullable([r["extracted_first_sat"] for r in a_list]),
                    "t_first_sat": _stats_nullable([r["t_first_sat"] for r in a_list]),
                    "W_E_plateau": _stats([r["W_E_plateau"] for r in a_list]),
                    "gamma_pic_over_Om_p": _stats([r["gamma_pic_over_Om_p"] for r in a_list]),
                    "omega_r_pic_over_Om_p": _stats([r["omega_r_pic_over_Om_p"] for r in a_list]),
                    "disp_es_gamma_over_Om_p": float(disp_es_refs[mode]["gamma_over_Om_p"]),
                    "disp_es_omega_r_over_Om_p": float(disp_es_refs[mode]["omega_r_over_Om_p"]),
                    "dK_end_main_p": _stats([r["dK_end_main"]["p"] for r in a_list]),
                    "dK_end_main_B11": _stats([r["dK_end_main"]["B11"] for r in a_list]),
                    "dK_end_main_p_rel_5_15": _stats([r["dK_end_main_rel_5_15"]["p"] for r in a_list]),
                    "dK_end_main_B11_rel_5_15": _stats([r["dK_end_main_rel_5_15"]["B11"] for r in a_list]),
                    "dK_coh_end_main_p": _stats([r["dK_coh_end_main"]["p"] for r in a_list]),
                    "dK_coh_end_main_B11": _stats([r["dK_coh_end_main"]["B11"] for r in a_list]),
                    "dK_coh_end_main_p_rel_5_15": _stats([r["dK_coh_end_main_rel_5_15"]["p"] for r in a_list]),
                    "dK_coh_end_main_B11_rel_5_15": _stats([r["dK_coh_end_main_rel_5_15"]["B11"] for r in a_list]),
                }

                if b_noise is not None:
                    n_wload = float(b_noise["noise_Wload"]["mean"])
                    n_wload_std = b_noise["noise_Wload"]["std"]
                    n_dkp = float(b_noise["noise_dK_p"]["mean"])
                    n_dkp_std = b_noise["noise_dK_p"]["std"]
                    n_dkb = float(b_noise["noise_dK_B11"]["mean"])
                    n_dkb_std = b_noise["noise_dK_B11"]["std"]

                    per_seed_acc: list[dict[str, Any]] = []
                    for a_run in a_list:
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

                        per_seed_acc.append(
                            {
                                "seed": a_run["seed"],
                                "dK_alpha_post_quench": dKa_pq,
                                "extracted": extracted,
                                "W_load_final_raw": wload_a,
                                "W_load_corr": wload_corr,
                                "dK_p_raw": dkp_a,
                                "dK_p_corr": dkp_corr,
                                "dK_B11_raw": dkb_a,
                                "dK_B11_corr": dkb_corr,
                                "W_field_0": float(a_run["W_field_0"]),
                                "W_field_end": float(a_run["W_field_end"]),
                                "f_load_raw": f_load_raw,
                                "f_load_corr": f_load_corr,
                                "f_p_raw": f_p_raw,
                                "f_p_corr": f_p_corr,
                                "f_B_raw": f_B_raw,
                                "f_B_corr": f_B_corr,
                                "f_field_end": f_field_end,
                                "sum_raw_with_field": f_load_raw + f_p_raw + f_B_raw + f_field_end,
                                "sum_corr_with_field": f_load_corr + f_p_corr + f_B_corr + f_field_end,
                            }
                        )

                    mean_ext = float(np.mean([x["extracted"] for x in per_seed_acc]))
                    row["post_quench_accounting"] = {
                        "noise_ref_n_B_seeds": b_noise["noise_Wload"]["n"],
                        "noise_Wload_mean": n_wload,
                        "noise_dK_p_mean": n_dkp,
                        "noise_dK_B11_mean": n_dkb,
                        "extracted": _stats([x["extracted"] for x in per_seed_acc]),
                        "W_load_raw": _stats([x["W_load_final_raw"] for x in per_seed_acc]),
                        "W_load_corr": _stats([x["W_load_corr"] for x in per_seed_acc]),
                        "dK_p_raw": _stats([x["dK_p_raw"] for x in per_seed_acc]),
                        "dK_p_corr": _stats([x["dK_p_corr"] for x in per_seed_acc]),
                        "dK_B11_raw": _stats([x["dK_B11_raw"] for x in per_seed_acc]),
                        "dK_B11_corr": _stats([x["dK_B11_corr"] for x in per_seed_acc]),
                        "f_load_raw": _stats([x["f_load_raw"] for x in per_seed_acc]),
                        "f_load_corr": _stats([x["f_load_corr"] for x in per_seed_acc]),
                        "f_p_raw": _stats([x["f_p_raw"] for x in per_seed_acc]),
                        "f_p_corr": _stats([x["f_p_corr"] for x in per_seed_acc]),
                        "f_B_raw": _stats([x["f_B_raw"] for x in per_seed_acc]),
                        "f_B_corr": _stats([x["f_B_corr"] for x in per_seed_acc]),
                        "f_field_end": _stats([x["f_field_end"] for x in per_seed_acc]),
                        "sum_corr_with_field": _stats([x["sum_corr_with_field"] for x in per_seed_acc]),
                        "f_load_corr_std_from_B": (n_wload_std / mean_ext) if n_wload_std is not None else None,
                        "f_p_corr_std_from_B": (n_dkp_std / mean_ext) if n_dkp_std is not None else None,
                        "f_B_corr_std_from_B": (n_dkb_std / mean_ext) if n_dkb_std is not None else None,
                        "per_seed": per_seed_acc,
                    }

                by_mode_start_and_N[mode][start][lvl] = row

            # Mechanical convergence verdicts from two highest N levels that ran
            verdicts: dict[str, Any] = {}
            if len(ran_lvls) >= 2:
                lvl_lo, lvl_hi = ran_lvls[-2], ran_lvls[-1]
                rows_map = by_mode_start_and_N[mode][start]
                getters = {
                    "extracted_frac_end_main": lambda row: row["extracted_frac_end_main"],
                    "f_load_corr": lambda row: row["post_quench_accounting"]["f_load_corr"],
                    "f_p_corr": lambda row: row["post_quench_accounting"]["f_p_corr"],
                    "f_B_corr": lambda row: row["post_quench_accounting"]["f_B_corr"],
                }
                for qname in CONVERGENCE_QUANTITIES:
                    if qname != "extracted_frac_end_main" and (
                        "post_quench_accounting" not in rows_map[lvl_hi]
                        or "post_quench_accounting" not in rows_map[lvl_lo]
                    ):
                        continue
                    getter = getters[qname]
                    avail_lvls = [
                        l
                        for l in ran_lvls
                        if qname == "extracted_frac_end_main" or "post_quench_accounting" in rows_map[l]
                    ]
                    st_hi = getter(rows_map[lvl_hi])
                    st_lo = getter(rows_map[lvl_lo])
                    q_hi = float(st_hi["mean"])
                    q_lo = float(st_lo["mean"])
                    s_hi, src_hi = _nearest_std(avail_lvls, lvl_hi, rows_map, getter)
                    s_lo, src_lo = _nearest_std(avail_lvls, lvl_lo, rows_map, getter)
                    comb_std = math.hypot(s_hi, s_lo)
                    abs_diff = abs(q_hi - q_lo)
                    tol_2std = 2.0 * comb_std
                    tol_10pct = 0.10 * abs(q_hi)
                    threshold = max(tol_2std, tol_10pct)
                    verdicts[qname] = {
                        "level_lo": lvl_lo,
                        "level_hi": lvl_hi,
                        "Q_lo": q_lo,
                        "Q_hi": q_hi,
                        "diff_hi_minus_lo": q_hi - q_lo,
                        "abs_diff": abs_diff,
                        "std_lo": s_lo,
                        "std_lo_source": src_lo,
                        "std_hi": s_hi,
                        "std_hi_source": src_hi,
                        "combined_seed_std": comb_std,
                        "tol_2x_combined_std": tol_2std,
                        "tol_10pct_abs_Q_hi": tol_10pct,
                        "threshold": threshold,
                        "converged": bool(abs_diff <= threshold),
                    }
            convergence_verdicts[mode][start] = verdicts

    # Per-N wall time summary
    wall_by_N: dict[str, Any] = {}
    for lvl in level_names:
        sub = [r for r in runs if r["n_level"] == lvl]
        if not sub:
            continue
        sub_a = [r["wall_seconds"] for r in sub if r["run_type"] == "A"]
        sub_b = [r["wall_seconds"] for r in sub if r["run_type"] == "B"]
        all_w = [r["wall_seconds"] for r in sub]
        wall_by_N[lvl] = {
            "n_runs": len(sub),
            "all_min_s": min(all_w),
            "all_mean_s": round(float(np.mean(all_w)), 3),
            "all_max_s": max(all_w),
            "type_A_min_s": min(sub_a) if sub_a else None,
            "type_A_mean_s": round(float(np.mean(sub_a)), 3) if sub_a else None,
            "type_A_max_s": max(sub_a) if sub_a else None,
            "type_B_min_s": min(sub_b) if sub_b else None,
            "type_B_mean_s": round(float(np.mean(sub_b)), 3) if sub_b else None,
            "type_B_max_s": max(sub_b) if sub_b else None,
        }

    derived = {
        "disp_es_refs": disp_es_refs,
        "noise_by_mode_and_N": noise_by_mode_and_N,
        "noise_Wload_ratios_by_mode": noise_ratios_by_mode,
        "by_mode_start_and_N": by_mode_start_and_N,
        "convergence_verdicts": convergence_verdicts,
        "wall_time_by_N": wall_by_N,
    }
    return derived, gates


def _save_payload(
    *,
    dev: str,
    gpu_mem_info: dict[str, Any],
    seed_calibration: dict[str, Any],
    disp_es_refs: dict[str, dict[str, float]],
    gate1: dict[str, Any],
    gate1_repro_run: dict[str, Any],
    runs: list[dict[str, Any]],
    skipped_runs: list[dict[str, Any]],
    total_wall: float,
    complete: bool,
    out_path: Path = OUT_PATH,
    limit_runs: int | None = None,
) -> dict[str, Any]:
    derived, gates = _compute_derived(runs, gate1, gate1_repro_run, disp_es_refs)
    payload = {
        "metadata": {
            "script": "scripts/run_stage3a_pic_convergence.py",
            "opentrap_file": str(opentrap.__file__),
            "device": dev,
            "gpu_memory_initial": gpu_mem_info,
            "B0_T": 10.0,
            "T_p_keV": 300.0,
            "T_B_keV": 300.0,
            "T_e_keV": 150.0,
            "n_i_m3": 1.0e20,
            "n_B_over_n_p": 0.176,
            "n_alpha_frac": 0.02,
            "include_n3_em_inductive": True,
            "sigma_load": SIGMA_LOAD,
            "quench_steps": QUENCH_STEPS,
            "n_steps_by_mode": {m: ms["n_steps"] for m, ms in MODE_SPECS.items()},
            "particle_levels": dict(N_LEVELS),
            "trace_points": TRACE_POINTS,
            "seed_calibration": seed_calibration,
            "n_matrix_runs_completed": len(runs),
            "limit_runs": limit_runs,
            "run_counts_by_type_start_N": {
                f"{rt}_{st}_{nl}": sum(
                    1 for r in runs if r["run_type"] == rt and r["start"] == st and r["n_level"] == nl
                )
                for rt, st in (("A", "noise"), ("A", "seeded"), ("B", "noise"))
                for nl, _ in N_LEVELS
                if any(r["run_type"] == rt and r["start"] == st and r["n_level"] == nl for r in runs)
            },
            "skipped_runs": skipped_runs,
            "complete": complete,
            "total_wall_seconds": round(total_wall, 2),
        },
        "gates": gates,
        "gate1_repro_run": gate1_repro_run,
        "derived": derived,
        "runs": runs,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    os.replace(tmp, out_path)
    return payload


class _Paused(Exception):
    """A pause was requested between PIC runs; all finished runs are in the checkpoint."""


GATE1_RUN_ID = "GATE1_REPRO_A_R2_n7_sig40_N1_seed101"
SEED_CAL_KEY = "meta|seed_calibration"
_GATE1_PARTICLE_STEPS = 304936.0 * 30000.0


def _build_matrix_plan(
    *,
    skip_n64: bool,
    limit_runs: int | None,
    n_steps_override: int | None,
) -> list[dict[str, Any]]:
    """Build ordered list of matrix run specs (after Gate 1)."""
    max_matrix = None if limit_runs is None else max(0, int(limit_runs) - 1)
    plan: list[dict[str, Any]] = []
    for n_level, n_per_sp in N_LEVELS:
        if n_level == "N64" and skip_n64:
            continue
        for mode in ("R2_n7", "R5_n5"):
            pub = MODE_SPECS[mode]["published_seed"]
            n_steps_m = int(MODE_SPECS[mode]["n_steps"] if n_steps_override is None else n_steps_override)
            for rt, st in (("B", "noise"), ("A", "noise"), ("A", "seeded")):
                cnt = MATRIX_SEED_COUNTS[(rt, st)][n_level]
                for k in range(cnt):
                    if max_matrix is not None and len(plan) >= max_matrix:
                        return plan
                    seed = pub + 100 * k
                    cfg_id = f"{mode}_sig{int(round(SIGMA_LOAD))}"
                    rid = f"{rt}_{st}_{cfg_id}_{n_level}_seed{seed}"
                    counts = _particle_counts(rt, n_per_sp, 0.176 / 1.176, 1.0 / 1.176)
                    weight = max(1e-3, (sum(counts.values()) * (n_steps_m + QUENCH_STEPS)) / _GATE1_PARTICLE_STEPS)
                    plan.append(
                        {
                            "phase": f"{n_level} matrix",
                            "run_id": rid,
                            "run_type": rt,
                            "start": st,
                            "mode": mode,
                            "n_level": n_level,
                            "n_per_sp": n_per_sp,
                            "seed": seed,
                            "n_steps": n_steps_m,
                            "weight": weight,
                        }
                    )
    return plan


def _build_pic_energy_view(rec: dict[str, Any]) -> dict[str, Any]:
    """Build schema-1 line view ``energy`` from a finished PIC run record."""
    trace = rec["trace"]
    t = list(trace["t_gyro_p"])
    n = len(t)
    w_ep = trace["W_e_par"]
    w_e = trace["W_E"]
    w_ep0 = w_ep[0] if w_ep else 0.0
    w_e0 = w_e[0] if w_e else 0.0

    series: list[dict[str, Any]] = []
    if "dK_alpha" in trace:
        series.append({"name": "alphas", "x": t, "y": list(trace["dK_alpha"]), "dash": False})
    series.append({"name": "protons", "x": t, "y": list(trace["dK_p"]), "dash": False})
    series.append({"name": "boron-11", "x": t, "y": list(trace["dK_B11"]), "dash": False})
    series.append({"name": "electrons", "x": t, "y": [v - w_ep0 for v in w_ep], "dash": False})
    series.append({"name": "wave field", "x": t, "y": [v - w_e0 for v in w_e], "dash": False})
    series.append({"name": "taken out by the load", "x": t, "y": list(trace["W_load"]), "dash": False})

    sum_y = [sum(s["y"][i] for s in series) for i in range(n)]
    series.append({"name": "sum (should stay at zero)", "x": t, "y": sum_y, "dash": True})

    markers: list[dict[str, Any]] = []
    for ti, lv in zip(t, trace.get("lam", ())):
        if lv == 0.0:
            markers.append({"x": ti, "label": "wave drained from here on"})
            break

    spec: dict[str, Any] = {
        "schema": 1,
        "kind": "line",
        "title": f"Where the energy goes \u2014 {rec['run_id']}",
        "x": {"label": "Time (proton gyro-periods)", "log": False},
        "y": {"label": "Energy change since start (J/m\u00b2)", "log": False},
        "series": series,
    }
    if markers:
        spec["markers"] = markers
    return spec


def _build_pic_wave_view(rec: dict[str, Any]) -> dict[str, Any]:
    """Build schema-1 log-y line view ``wave`` from a finished PIC run record."""
    trace = rec["trace"]
    t = list(trace["t_gyro_p"])
    gamma_pic = float(rec["gamma_pic_over_Om_p"])
    gamma_ref = float(rec["disp_es_ref"]["gamma_over_Om_p"])
    return {
        "schema": 1,
        "kind": "line",
        "title": f"Wave strength over time \u2014 {rec['run_id']}",
        "subtitle": f"growth rate measured {gamma_pic:.4g} \u03a9_p, linear theory {gamma_ref:.4g} \u03a9_p",
        "x": {"label": "Time (proton gyro-periods)", "log": False},
        "y": {"label": "Wave field energy W_E (J/m\u00b2)", "log": True},
        "series": [
            {"name": "wave field W_E", "x": t, "y": list(trace["W_E"]), "dash": False},
        ],
    }


def _build_pic_convergence_view(matrix_runs: list[dict[str, Any]]) -> dict[str, Any]:
    """Build schema-1 log-x scatter view ``convergence`` across finished with-alpha matrix runs.

    Uses the same per-run noise-corrected proton share ``f_p_corr`` computed in
    :func:`_compute_derived` (``post_quench_accounting["per_seed"][i]["f_p_corr"]``),
    falling back to ``f_p_raw`` only if no matching Type B run exists yet for that
    ``(mode, n_level)``.
    """
    b_dkp: dict[tuple[str, str], list[float]] = {}
    for r in matrix_runs:
        if r.get("run_type") == "B":
            b_dkp.setdefault((str(r["mode"]), str(r["n_level"])), []).append(float(r["dK_total"]["p"]))
    b_dkp_mean = {k: float(np.mean(vs)) for k, vs in b_dkp.items() if vs}

    grouped: dict[tuple[str, str], list[tuple[int, float]]] = {}
    for r in matrix_runs:
        if r.get("run_type") != "A":
            continue
        ps = r.get("pic_summary") or {}
        if "dK_alpha_post_quench" not in ps or "dK_p_post_quench" not in ps:
            continue
        extracted = -float(ps["dK_alpha_post_quench"])
        if not math.isfinite(extracted) or abs(extracted) <= 1e-30:
            continue
        dkp_a = float(ps["dK_p_post_quench"])
        n_dkp = b_dkp_mean.get((str(r["mode"]), str(r["n_level"])), 0.0)
        f_p_pct = 100.0 * ((dkp_a - n_dkp) / extracted)
        if not math.isfinite(f_p_pct):
            continue
        key = (str(r["mode"]), str(r["start"]))
        grouped.setdefault(key, []).append((int(r["n_particles_per_sp"]), f_p_pct))

    series: list[dict[str, Any]] = []
    for mode in ("R2_n7", "R5_n5"):
        for start in ("noise", "seeded"):
            pts = grouped.get((mode, start))
            if not pts:
                continue
            series.append(
                {
                    "name": f"{mode} {start}",
                    "x": [p[0] for p in pts],
                    "y": [p[1] for p in pts],
                    "dash": False,
                }
            )

    return {
        "schema": 1,
        "kind": "scatter",
        "title": "Does the answer settle as particles are added?",
        "note": "A converged simulation would give the same share at every particle number.",
        "x": {"label": "Macro-particles per species", "log": True},
        "y": {"label": "Proton share of extracted energy (%)", "log": False},
        "series": series,
    }


def _publish_pic_views(
    reporter: RunReporter,
    latest_rec: dict[str, Any] | None,
    matrix_runs: list[dict[str, Any]],
) -> None:
    """Fail-safe publisher for the three PIC Run Console views."""
    try:
        if isinstance(latest_rec, dict) and isinstance(latest_rec.get("trace"), dict):
            reporter.publish_view("energy", _build_pic_energy_view(latest_rec))
            reporter.publish_view("wave", _build_pic_wave_view(latest_rec))
        reporter.publish_view("convergence", _build_pic_convergence_view(matrix_runs))
    except Exception as exc:
        reporter._note_view_failure(exc)


def _build_reporter_phases(matrix_plan: list[dict[str, Any]]) -> list[Phase]:
    phases: list[Phase] = [
        Phase(name="Gate 1 reproduction", keys=[GATE1_RUN_ID], weights=[1.0], weights_quality="prior")
    ]
    by_phase: dict[str, list[dict[str, Any]]] = {}
    for item in matrix_plan:
        by_phase.setdefault(item["phase"], []).append(item)
    for pname, items in by_phase.items():
        phases.append(
            Phase(
                name=pname,
                keys=[x["run_id"] for x in items],
                weights=[x["weight"] for x in items],
                weights_quality="prior",
            )
        )
    return phases


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 3A' prep check 1b: PIC particle-number convergence.")
    parser.add_argument(
        "--recompute-derived",
        action="store_true",
        help="Recompute derived/gates from existing --out file without running PIC.",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Import any already-completed run_ids from existing --out into the checkpoint before continuing.",
    )
    parser.add_argument(
        "--fresh",
        action="store_true",
        help="Discard the checkpoint and start the campaign from scratch.",
    )
    parser.add_argument(
        "--skip-n64",
        action="store_true",
        help="Force-skip N64 runs (default: auto-run if GPU memory and time budget allow).",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=OUT_PATH,
        help="Output JSON path (checkpoint is written beside it as <out>.checkpoint.jsonl).",
    )
    parser.add_argument(
        "--full-throttle",
        action="store_true",
        help="Normal CPU process priority: ONLY in an agreed time window.",
    )
    parser.add_argument(
        "--limit-runs",
        type=int,
        default=None,
        help="Execute at most N total PIC runs (Gate 1 reproduction plus the first N-1 matrix runs).",
    )
    parser.add_argument(
        "--n-steps",
        type=int,
        default=None,
        help="Optional main-phase step override for matrix runs (does not alter Gate 1 reproduction).",
    )
    args = parser.parse_args()

    out_path: Path = args.out
    if args.limit_runs is not None and args.limit_runs < 1:
        raise SystemExit("--limit-runs must be at least 1")
    if args.n_steps is not None and args.n_steps < 100:
        raise SystemExit("--n-steps must be at least 100")

    if args.recompute_derived:
        payload = json.loads(out_path.read_text(encoding="utf-8"))
        derived, gates = _compute_derived(
            payload["runs"],
            payload["gates"]["gate1_reproduction"],
            payload["gate1_repro_run"],
            payload["derived"]["disp_es_refs"],
        )
        payload["gates"] = gates
        payload["derived"] = derived
        tmp = out_path.with_suffix(out_path.suffix + ".tmp")
        tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        os.replace(tmp, out_path)
        print(f"Recomputed derived & gates in {out_path}", flush=True)
        return 0

    pause = PauseRequest(out_path.with_suffix(".pause"))
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()}); delete it to run", flush=True)
        return 3

    level = "normal" if args.full_throttle else "idle"
    if not args.full_throttle:
        lower_priority(level)

    t_start = time.perf_counter()
    print(f"opentrap.__file__ = {opentrap.__file__}", flush=True)
    dev = default_device()
    wp.init()
    wp_dev = wp.get_device(dev)
    gpu_mem_info: dict[str, Any] = {"device": dev}
    if wp_dev.is_cuda:
        free_mib = float(wp_dev.free_memory) / (1024.0 * 1024.0)
        tot_mib = float(wp_dev.total_memory) / (1024.0 * 1024.0)
        gpu_mem_info["free_MiB"] = round(free_mib, 1)
        gpu_mem_info["total_MiB"] = round(tot_mib, 1)
    print(
        f"=== Stage 3A' PIC Particle-Number Convergence Campaign "
        f"(device={dev}, prio={priority_class()}, mem={gpu_mem_info}) ===",
        flush=True,
    )

    matrix_plan = _build_matrix_plan(
        skip_n64=bool(args.skip_n64),
        limit_runs=args.limit_runs,
        n_steps_override=args.n_steps,
    )
    total_planned = 1 + len(matrix_plan)

    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {
        "script": "run_stage3a_pic_convergence",
        "sigma_load": SIGMA_LOAD,
        "quench_steps": QUENCH_STEPS,
        "n_steps_by_mode": {
            m: (int(args.n_steps) if args.n_steps is not None else int(ms["n_steps"]))
            for m, ms in MODE_SPECS.items()
        },
        "skip_n64": bool(args.skip_n64),
        "limit_runs": args.limit_runs,
    }
    ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)

    if args.resume and not args.fresh and out_path.exists():
        try:
            prev = json.loads(out_path.read_text(encoding="utf-8"))
            prev_repro = prev.get("gate1_repro_run")
            if isinstance(prev_repro, dict) and GATE1_RUN_ID not in ckpt:
                ckpt.append(GATE1_RUN_ID, prev_repro)
            prev_cal = prev.get("metadata", {}).get("seed_calibration")
            if isinstance(prev_cal, dict) and SEED_CAL_KEY not in ckpt:
                ckpt.append(SEED_CAL_KEY, prev_cal)
            n_imp = 0
            for r in prev.get("runs", []):
                if isinstance(r, dict) and r.get("run_id") and r["run_id"] not in ckpt:
                    ckpt.append(str(r["run_id"]), r)
                    n_imp += 1
            if n_imp:
                print(f"Imported {n_imp} completed matrix runs from {out_path} into {ckpt_path.name}", flush=True)
        except Exception as exc:
            print(f"[warn] could not import from {out_path}: {exc}", flush=True)

    resume_argv = [sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(sys.argv[1:])]
    title = "Stage 3A' PIC particle convergence"
    if args.limit_runs is not None:
        title += f" (limit {args.limit_runs} runs)"
    reporter = RunReporter(
        title=title,
        kind="generic",
        resume_argv=resume_argv,
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        uses_gpu=True,
        run_key=f"pic_convergence:{out_path.resolve()}",
        workers=1,
        workers_max=1,
        fresh=args.fresh,
    )

    def _plan_and_replay(plan_items: list[dict[str, Any]]) -> None:
        reporter.plan(_build_reporter_phases(plan_items))
        if GATE1_RUN_ID in ckpt:
            rec0 = ckpt.get(GATE1_RUN_ID)
            reporter.unit_done(
                "Gate 1 reproduction",
                GATE1_RUN_ID,
                seconds=rec0.get("wall_seconds") if isinstance(rec0, dict) else None,
                already=True,
            )
        for item in plan_items:
            rid = item["run_id"]
            if rid in ckpt:
                rec = ckpt.get(rid)
                reporter.unit_done(
                    item["phase"],
                    rid,
                    seconds=rec.get("wall_seconds") if isinstance(rec, dict) else None,
                    already=True,
                )
        reporter.flush()

    _plan_and_replay(matrix_plan)

    # On resume, publish views once from whatever finished runs are already in the checkpoint.
    ckpt_matrix_runs = [
        ckpt.get(item["run_id"])
        for item in matrix_plan
        if item["run_id"] in ckpt and isinstance(ckpt.get(item["run_id"]), dict)
    ]
    ckpt_gate1 = ckpt.get(GATE1_RUN_ID) if GATE1_RUN_ID in ckpt else None
    ckpt_latest = ckpt_matrix_runs[-1] if ckpt_matrix_runs else (ckpt_gate1 if isinstance(ckpt_gate1, dict) else None)
    if ckpt_latest is not None:
        _publish_pic_views(reporter, ckpt_latest, ckpt_matrix_runs)

    current_prio = level

    def _sync_controls() -> bool:
        nonlocal current_prio
        flag_paused = pause.requested()
        ctrl = reporter.control()
        if ctrl.priority and ctrl.priority != current_prio:
            set_priority(ctrl.priority)
            current_prio = ctrl.priority
            print(f"[control] priority changed to {current_prio}", flush=True)
        return flag_paused or ctrl.pause

    if _sync_controls():
        reporter.close(state="paused", message="Paused before starting runs")
        return 3

    runs: list[dict[str, Any]] = []
    skipped_runs: list[dict[str, Any]] = []

    try:
        f_grids = {
            "R2_n7": _build_mirror_falpha_grid(2.0),
            "R5_n5": _build_mirror_falpha_grid(5.0),
        }

        print("\n--- Step 0: Linear disp_es (ES+N3) References ---", flush=True)
        disp_es_refs: dict[str, dict[str, float]] = {}
        for mode in ("R2_n7", "R5_n5"):
            ref = _compute_disp_es_ref(mode, f_grids[mode])
            disp_es_refs[mode] = ref
            print(
                f"  {mode}: omega_r/Om_p={ref['omega_r_over_Om_p']:.6f}, "
                f"gamma/Om_p={ref['gamma_over_Om_p']:.6f}, "
                f"f_p_coh={ref['f_p_coherent']*100:.2f}%, f_B_coh={ref['f_B_coherent']*100:.2f}%",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Step 1: Gate 1 reproduction (R2_n7_sig40 unchanged at n_steps=26000, N1)
        # ------------------------------------------------------------------
        print("\n--- Step 1: Gate 1 Reproduction Check (R2_n7_sig40, n_steps=26000, N1) ---", flush=True)
        gate1_from_ckpt = GATE1_RUN_ID in ckpt
        if gate1_from_ckpt:
            gate1_repro_run = ckpt.get(GATE1_RUN_ID)
            print("  [reusing existing Gate 1 repro run from checkpoint]", flush=True)
        else:
            if _sync_controls():
                raise _Paused(f"Paused before Gate 1 (0/{total_planned} runs saved)")
            reporter.unit_started("Gate 1 reproduction", GATE1_RUN_ID)
            gate1_repro_run = _run_one(
                run_type="A",
                start="noise",
                seed_displacement_frac=0.0,
                mode="R2_n7",
                f_alpha_grid=f_grids["R2_n7"],
                disp_es_ref=disp_es_refs["R2_n7"],
                n_level="N1",
                n_particles_per_sp=N_LEVEL_MAP["N1"],
                seed=MODE_SPECS["R2_n7"]["published_seed"],
                n_steps_override=MODE_SPECS["R2_n7"]["published_n_steps"],
                run_id_override=GATE1_RUN_ID,
            )
            ckpt.append(GATE1_RUN_ID, gate1_repro_run)
            reporter.unit_done("Gate 1 reproduction", GATE1_RUN_ID, seconds=gate1_repro_run["wall_seconds"])
            _publish_pic_views(reporter, gate1_repro_run, runs)

        gate1 = _check_gate1(gate1_repro_run)
        for k, info in gate1["keys"].items():
            status = "PASS" if info["passed"] else "FAIL"
            print(
                f"  Gate1 [R2_n7_sig40] {k:22s}: got={info['got']:14.8f} "
                f"ref={info['ref']:14.8f} rel={info['rel_err']:.3e} [{status}]",
                flush=True,
            )
        if not gate1["passed"]:
            msg = f"GATE 1 FAILED (max_rel_err={gate1['max_rel_err']:.3e} > {GATE1_RTOL:.1e})"
            print(f"\n{msg}. Stopping.", flush=True)
            reporter.close(state="failed", message=msg)
            return 1
        print(f"Gate 1 PASSED (max_rel_err={gate1['max_rel_err']:.3e} <= {GATE1_RTOL:.1e}).", flush=True)

        remaining_matrix = [item for item in matrix_plan if item["run_id"] not in ckpt]
        if not gate1_from_ckpt and remaining_matrix and _sync_controls():
            raise _Paused(f"Paused after Gate 1 (1/{total_planned} runs saved)")

        # ------------------------------------------------------------------
        # Step 2: Seed calibration on R2_n7 at N16
        # ------------------------------------------------------------------
        print("\n--- Step 2: Seed Calibration (R2_n7 at N16, target W_field_0 ~ 0.05 J/m^2) ---", flush=True)
        if SEED_CAL_KEY in ckpt:
            seed_calibration = ckpt.get(SEED_CAL_KEY)
            print("  [reusing existing seed calibration from checkpoint]", flush=True)
        else:
            seed_calibration = _calibrate_seed(f_grids)
            ckpt.append(SEED_CAL_KEY, seed_calibration)
        seed_disp_frac = float(seed_calibration["chosen_seed_displacement_frac"])
        print(
            f"  chosen seed_displacement_frac = {seed_disp_frac:.6e} "
            f"(exact for 0.05 J/m^2: {seed_calibration['exact_seed_displacement_frac']:.6e})",
            flush=True,
        )
        for mode, info in seed_calibration["initial_field_energy_by_mode_N16"].items():
            print(
                f"  {mode} (N16, t=0): W_E={info['W_E_0']:.6f}, W_e_par={info['W_e_par_0']:.6f}, "
                f"W_field_0={info['W_field_0']:.6f} J/m^2",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Step 3: Execute planned convergence matrix runs
        # ------------------------------------------------------------------
        if args.skip_n64 and args.limit_runs is None:
            for mode in ("R2_n7", "R5_n5"):
                pub = MODE_SPECS[mode]["published_seed"]
                for rt, st in (("A", "noise"), ("A", "seeded"), ("B", "noise")):
                    cnt = MATRIX_SEED_COUNTS[(rt, st)]["N64"]
                    for k in range(cnt):
                        skipped_runs.append(
                            {
                                "mode": mode,
                                "run_type": rt,
                                "start": st,
                                "n_level": "N64",
                                "seed": pub + 100 * k,
                                "reason": "Skipped via --skip-n64 flag.",
                            }
                        )

        active_plan = list(matrix_plan)
        n64_checked = False
        idx_item = 0
        while idx_item < len(active_plan):
            item = active_plan[idx_item]
            n_level = item["n_level"]

            if n_level == "N64" and not n64_checked:
                n64_checked = True
                skip_reason: str | None = None
                if wp_dev.is_cuda:
                    cur_free_mib = float(wp_dev.free_memory) / (1024.0 * 1024.0)
                    print(f"\n[N64 pre-check] Free GPU memory: {cur_free_mib:.1f} MiB", flush=True)
                    if cur_free_mib < N64_MIN_FREE_MIB:
                        skip_reason = (
                            f"Insufficient free GPU memory ({cur_free_mib:.1f} MiB < {N64_MIN_FREE_MIB:.1f} MiB)."
                        )
                n16_type_a_walls = [
                    r["wall_seconds"] for r in runs if r["n_level"] == "N16" and r["run_type"] == "A"
                ]
                if skip_reason is None and n16_type_a_walls:
                    est_n64_wall = 4.0 * max(n16_type_a_walls)
                    print(
                        f"[N64 pre-check] Max N16 Type A wall={max(n16_type_a_walls):.1f}s -> "
                        f"est N64 single-run wall={est_n64_wall:.1f}s (cap {N64_MAX_EST_RUN_SECONDS:.0f}s)",
                        flush=True,
                    )
                    if est_n64_wall > N64_MAX_EST_RUN_SECONDS:
                        skip_reason = (
                            f"Estimated single-run N64 wall time ({est_n64_wall:.1f}s) exceeds "
                            f"{N64_MAX_EST_RUN_SECONDS:.0f}s cap."
                        )
                if skip_reason is not None:
                    print(f"\n--- Skipping N64: {skip_reason} ---", flush=True)
                    for n64_item in active_plan[idx_item:]:
                        if n64_item["n_level"] == "N64":
                            skipped_runs.append(
                                {
                                    "mode": n64_item["mode"],
                                    "run_type": n64_item["run_type"],
                                    "start": n64_item["start"],
                                    "n_level": "N64",
                                    "seed": n64_item["seed"],
                                    "reason": skip_reason,
                                }
                            )
                    active_plan = [x for x in active_plan if x["n_level"] != "N64"]
                    _plan_and_replay(active_plan)
                    break

            rid = item["run_id"]
            if rid in ckpt:
                rec = ckpt.get(rid)
                print(f"  [cached] {rid} ({rec['wall_seconds']:.2f}s)", flush=True)
                runs.append(rec)
                idx_item += 1
                continue

            if _sync_controls():
                _save_payload(
                    dev=dev,
                    gpu_mem_info=gpu_mem_info,
                    seed_calibration=seed_calibration,
                    disp_es_refs=disp_es_refs,
                    gate1=gate1,
                    gate1_repro_run=gate1_repro_run,
                    runs=runs,
                    skipped_runs=skipped_runs,
                    total_wall=time.perf_counter() - t_start,
                    complete=False,
                    out_path=out_path,
                    limit_runs=args.limit_runs,
                )
                raise _Paused(f"Paused with {1 + len(runs)}/{1 + len(active_plan)} runs saved")

            disp_f = seed_disp_frac if item["start"] == "seeded" else 0.0
            reporter.unit_started(item["phase"], rid)
            rec = _run_one(
                run_type=item["run_type"],
                start=item["start"],
                seed_displacement_frac=disp_f,
                mode=item["mode"],
                f_alpha_grid=f_grids[item["mode"]],
                disp_es_ref=disp_es_refs[item["mode"]],
                n_level=n_level,
                n_particles_per_sp=item["n_per_sp"],
                seed=item["seed"],
                n_steps_override=item["n_steps"],
                run_id_override=rid,
            )
            ckpt.append(rid, rec)
            reporter.unit_done(item["phase"], rid, seconds=rec["wall_seconds"])
            runs.append(rec)
            _publish_pic_views(reporter, rec, runs)
            idx_item += 1

            has_more = any(x["run_id"] not in ckpt for x in active_plan[idx_item:])
            if has_more and _sync_controls():
                _save_payload(
                    dev=dev,
                    gpu_mem_info=gpu_mem_info,
                    seed_calibration=seed_calibration,
                    disp_es_refs=disp_es_refs,
                    gate1=gate1,
                    gate1_repro_run=gate1_repro_run,
                    runs=runs,
                    skipped_runs=skipped_runs,
                    total_wall=time.perf_counter() - t_start,
                    complete=False,
                    out_path=out_path,
                    limit_runs=args.limit_runs,
                )
                raise _Paused(f"Paused with {1 + len(runs)}/{1 + len(active_plan)} runs saved")

            if n_level in ("N16", "N64"):
                _save_payload(
                    dev=dev,
                    gpu_mem_info=gpu_mem_info,
                    seed_calibration=seed_calibration,
                    disp_es_refs=disp_es_refs,
                    gate1=gate1,
                    gate1_repro_run=gate1_repro_run,
                    runs=runs,
                    skipped_runs=skipped_runs,
                    total_wall=time.perf_counter() - t_start,
                    complete=False,
                    out_path=out_path,
                    limit_runs=args.limit_runs,
                )

    except _Paused as stop:
        reporter.close(state="paused", message=str(stop))
        print(f"\nPAUSED: {stop}. Everything finished is in {ckpt_path.name}; re-run to continue.", flush=True)
        return 3
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise

    total_wall = time.perf_counter() - t_start
    payload = _save_payload(
        dev=dev,
        gpu_mem_info=gpu_mem_info,
        seed_calibration=seed_calibration,
        disp_es_refs=disp_es_refs,
        gate1=gate1,
        gate1_repro_run=gate1_repro_run,
        runs=runs,
        skipped_runs=skipped_runs,
        total_wall=total_wall,
        complete=True,
        out_path=out_path,
        limit_runs=args.limit_runs,
    )
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    gates = payload["gates"]
    print(f"\nSaved {len(runs)} matrix runs (+1 Gate 1 repro) -> {out_path} (total wall {total_wall:.2f} s)", flush=True)
    print(
        f"Gates: G1={gates['gate1_reproduction']['passed']} (max_rel={gates['gate1_reproduction']['max_rel_err']:.2e}), "
        f"G2={gates['gate2_energy_closure']['passed']} (worst_dE={gates['gate2_energy_closure']['worst_max_abs_dE_total']:.4f} J/m^2 in {gates['gate2_energy_closure']['worst_run_id']}), "
        f"G3={gates['gate3_seeded_linear_phase']['passed']} ({gates['gate3_seeded_linear_phase']['n_passed']}/{gates['gate3_seeded_linear_phase']['n_total']} within 20%)",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
