"""Stage 3A' Task S3 driver: noise-free test-particle heating near second-order cyclotron resonances.

Runs code verification gates G1-G6, the uniform-field Part A scan (B5, P7, and P5 control if
CPU budget permits), and the paraxial-mirror single-crossing Part B scan (B5-L5, B5-L10,
P7-L5, P7-L10).

Shared-workstation discipline:
    * Pure NumPy, single process, single BLAS thread, NO GPU, idle process priority.
    * Every finished run is appended to ``<out>.checkpoint.jsonl`` via
      ``opentrap.runctl.JsonlCheckpoint`` and resumed by default.
    * Checks ``opentrap.runctl.PauseRequest().requested()`` between every run and exits with
      code 3 if set.

Usage:
    python scripts/run_stage3a_testparticle.py [--out findings/stage3a_testparticle.json]
        [--fresh] [--p5 auto|yes|no] [--cpu-budget-hours 2.3]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

# Strictly single-threaded BLAS/OpenMP on the shared workstation
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

from opentrap.runctl import (  # noqa: E402
    JsonlCheckpoint,
    PauseRequest,
    lower_priority,
    priority_class,
)
from opentrap.species import ev_to_joule, make_species  # noqa: E402
from opentrap.testparticle import (  # noqa: E402
    B0_REF,
    PART_A_CASES,
    PART_B_CASES,
    linear_cyclotron_damping_rate,
    part_b_absorption_metrics,
    reference_constants,
    run_part_a,
    run_part_b,
    sample_velocities_maxwellian,
)

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "findings" / "stage3a_testparticle.json"

# Production numerical parameters (verified by Gate G4)
STEPS_PER_TP_B11 = 140   # 306 steps per T_B
STEPS_PER_TP_P = 280     # 280 steps per T_p (140 fails 3% dt convergence on P7 / P7-L5)
N_V_PROD = 512
N_PHI_PROD = 8
N_X_PROD = 8
SEED_PROD = 12345
SEED_G4_NV = 54321

# Gate G3 parameters (proton timestep 280, N_v=1024 for tight sampling in the narrow n=3 slice)
G3_STEPS_PER_TP = 280
G3_N_V = 1024

PART_A_DELTAS: tuple[float, ...] = (
    -1e-2, -3e-3, -1e-3, -3e-4, 0.0, 3e-4, 1e-3, 3e-3, 1e-2
)
PART_A_FULL_AMPS: tuple[tuple[str, float], ...] = (
    ("1/4", 0.25),
    ("1/2", 0.5),
    ("1", 1.0),
    ("2", 2.0),
)
PART_A_SMALL_AMPS: tuple[tuple[str, float], ...] = (
    ("1/16", 0.0625),
    ("1/8", 0.125),
)
PART_A_ALL_AMPS: tuple[tuple[str, float], ...] = PART_A_SMALL_AMPS + PART_A_FULL_AMPS
PART_A_KPAR0_AMPS: tuple[tuple[str, float], ...] = (
    ("1/4", 0.25),
    ("1", 1.0),
    ("2", 2.0),
)
PART_B_AMPS: tuple[tuple[str, float], ...] = (
    ("1/8", 0.125),
    ("1/4", 0.25),
    ("1/2", 0.5),
    ("1", 1.0),
    ("2", 2.0),
)


def steps_for_species(species_name: str) -> int:
    return STEPS_PER_TP_B11 if species_name == "B11" else STEPS_PER_TP_P


def _delta_tag(delta: float) -> str:
    if delta == 0.0:
        return "d0"
    return f"d{delta:+.0e}".replace("+", "p").replace("-", "m")


def _sanitize_json(obj: Any) -> Any:
    """Recursively replace non-finite floats with None for strict RFC 8259 JSON."""
    if isinstance(obj, dict):
        return {k: _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return f if math.isfinite(f) else None
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    return obj


def _strip_part_a_arrays(res: dict[str, Any]) -> dict[str, Any]:
    """Keep compact scalar diagnostics (drop full time series arrays for JSON/checkpoint)."""
    drop = {"diag_t_Tp", "R_t", "R_perp_t", "R_par_t", "vx0", "vy0", "vz0", "vx_end", "vy_end", "vz_end"}
    return _sanitize_json({k: v for k, v in res.items() if k not in drop})


def _strip_part_b_arrays(res: dict[str, Any]) -> dict[str, Any]:
    drop = {"max_z_per_particle", "status", "K0", "K_end", "mu0", "mu_end"}
    return _sanitize_json({k: v for k, v in res.items() if k not in drop})


def _run_or_load(
    ckpt: JsonlCheckpoint,
    pause: PauseRequest,
    key: str,
    fn,
    label: str,
) -> dict[str, Any]:
    if key in ckpt:
        return ckpt.get(key)
    if pause.requested():
        print(f"[PAUSE] Flag detected ({pause.which()}) before {key}; exiting with code 3.", flush=True)
        sys.exit(3)
    t_wall0 = time.perf_counter()
    t_cpu0 = time.process_time()
    val = fn()
    wall_s = time.perf_counter() - t_wall0
    cpu_s = time.process_time() - t_cpu0
    val["wall_s"] = wall_s
    val["cpu_s"] = cpu_s
    ckpt.append(key, val)
    print(f"[DONE] {label:<52s} wall={wall_s:6.1f}s cpu={cpu_s:6.1f}s", flush=True)
    return val


def _log_slope(x1: float, y1: float, x2: float, y2: float) -> float | None:
    if y1 <= 0.0 or y2 <= 0.0 or x1 <= 0.0 or x2 <= 0.0 or x1 == x2:
        return None
    return math.log(y2 / y1) / math.log(x2 / x1)


def _compute_part_a_summary(
    case_name: str,
    records: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    case = PART_A_CASES[case_name]
    b_res = case.b_res()

    def get_rec(a_lbl: str, ftag: str, kptag: str = "kp0p3") -> dict[str, Any] | None:
        return records.get(f"partA:{case_name}:a={a_lbl}:field={ftag}:kpar={kptag}")

    # 1. Table of R_end and hold slope vs delta (and b=1) for each amplitude
    by_amp: dict[str, Any] = {}
    for a_lbl, a_val in PART_A_ALL_AMPS:
        rows: dict[str, Any] = {}
        fields = (
            [(f"delta={d:+.0e}" if d != 0.0 else "delta=0", _delta_tag(d)) for d in PART_A_DELTAS]
            + [("b=1", "b1")]
            if a_val >= 0.25
            else [("delta=0", "d0"), ("b=1", "b1")]
        )
        for flbl, ftag in fields:
            r = get_rec(a_lbl, ftag, "kp0p3")
            if r is not None:
                rows[flbl] = {
                    "b_factor": r["b_factor"],
                    "R_mid": r["R_mid"],
                    "R_end": r["R_end"],
                    "R_end_se": r["R_end_se"],
                    "slope_R_per_Tp": r["slope_R_per_Tp"],
                    "R_perp_end": r["R_perp_end"],
                    "R_par_end": r["R_par_end"],
                    "perp_frac_end": r["perp_frac_end"],
                    "frac_abs_dK_gt_0p5T": r["frac_abs_dK_gt_0p5T"],
                }
        by_amp[a_lbl] = {"a": a_val, "E0_V_m": a_val * case.E0_sat, "fields": rows}

    # 2. On/off contrast R_end(delta=0) / R_end(delta=+-1e-2)
    on_off: dict[str, Any] = {}
    for a_lbl, _ in PART_A_FULL_AMPS:
        r0 = get_rec(a_lbl, "d0")
        rm = get_rec(a_lbl, _delta_tag(-1e-2))
        rp = get_rec(a_lbl, _delta_tag(+1e-2))
        if r0 and rm and rp:
            on_off[a_lbl] = {
                "R_end_d0": r0["R_end"],
                "R_end_dm1e2": rm["R_end"],
                "R_end_dp1e2": rp["R_end"],
                "contrast_minus": (r0["R_end"] / rm["R_end"]) if rm["R_end"] != 0.0 else None,
                "contrast_plus": (r0["R_end"] / rp["R_end"]) if rp["R_end"] != 0.0 else None,
            }

    # 3. Amplitude log-slopes at delta=0 (and b=1) between successive amplitudes
    amp_log_slopes_d0 = []
    amp_log_slopes_b1 = []
    for i in range(len(PART_A_ALL_AMPS) - 1):
        a1_lbl, a1 = PART_A_ALL_AMPS[i]
        a2_lbl, a2 = PART_A_ALL_AMPS[i + 1]
        r1 = get_rec(a1_lbl, "d0")
        r2 = get_rec(a2_lbl, "d0")
        if r1 and r2:
            amp_log_slopes_d0.append({
                "pair": f"{a1_lbl}->{a2_lbl}",
                "a1": a1,
                "a2": a2,
                "R_end_1": r1["R_end"],
                "R_end_2": r2["R_end"],
                "log_slope_R_end": _log_slope(a1, r1["R_end"], a2, r2["R_end"]),
                "slope_1": r1["slope_R_per_Tp"],
                "slope_2": r2["slope_R_per_Tp"],
                "log_slope_hold": _log_slope(a1, r1["slope_R_per_Tp"], a2, r2["slope_R_per_Tp"]),
            })
        rb1 = get_rec(a1_lbl, "b1")
        rb2 = get_rec(a2_lbl, "b1")
        if rb1 and rb2:
            amp_log_slopes_b1.append({
                "pair": f"{a1_lbl}->{a2_lbl}",
                "a1": a1,
                "a2": a2,
                "R_end_1": rb1["R_end"],
                "R_end_2": rb2["R_end"],
                "log_slope_R_end": _log_slope(a1, rb1["R_end"], a2, rb2["R_end"]),
            })

    # 4. k_par = 0 vs k_par = 0.3 comparison
    kpar0_cmp: dict[str, Any] = {}
    for a_lbl, _ in PART_A_KPAR0_AMPS:
        for flbl, ftag in (("delta=0", "d0"), ("b=1", "b1")):
            r_kp = get_rec(a_lbl, ftag, "kp0p3")
            r_k0 = get_rec(a_lbl, ftag, "kp0")
            if r_kp and r_k0:
                kpar0_cmp[f"a={a_lbl},{flbl}"] = {
                    "R_end_kpar0p3": r_kp["R_end"],
                    "R_end_kpar0": r_k0["R_end"],
                    "ratio_0_over_0p3": (r_k0["R_end"] / r_kp["R_end"]) if r_kp["R_end"] != 0.0 else None,
                    "slope_kpar0p3": r_kp["slope_R_per_Tp"],
                    "slope_kpar0": r_k0["slope_R_per_Tp"],
                }

    # 5. PIC point b=1, a=1
    r_pic = get_rec("1", "b1", "kp0p3")
    pic_point = None
    if r_pic is not None:
        pic_point = {
            "b_factor": 1.0,
            "delta_eff": (1.0 / b_res) - 1.0,
            "R_mid": r_pic["R_mid"],
            "R_end": r_pic["R_end"],
            "R_end_se": r_pic["R_end_se"],
            "slope_R_per_Tp": r_pic["slope_R_per_Tp"],
            "R_perp_end": r_pic["R_perp_end"],
            "R_par_end": r_pic["R_par_end"],
            "frac_abs_dK_gt_0p5T": r_pic["frac_abs_dK_gt_0p5T"],
        }

    return {
        "case": case_name,
        "species": case.species_name,
        "omega_over_Omp": case.omega_over_Omp,
        "k_perp": case.k_perp,
        "j_res": case.j_res,
        "b_res": b_res,
        "E0_sat": case.E0_sat,
        "steps_per_Tp": steps_for_species(case.species_name),
        "by_amp": by_amp,
        "on_off_contrast": on_off,
        "amp_log_slopes_delta0": amp_log_slopes_d0,
        "amp_log_slopes_b1": amp_log_slopes_b1,
        "kpar0_comparison": kpar0_cmp,
        "pic_point_b1_a1": pic_point,
    }


def _compute_part_b_summary(
    case_name: str,
    records: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    case = PART_B_CASES[case_name]
    rows = []
    for a_lbl, a_val in PART_B_AMPS:
        r = records.get(f"partB:{case_name}:a={a_lbl}")
        if r is not None:
            rows.append({
                "a_label": a_lbl,
                "a": a_val,
                "E0_V_m": a_val * case.E0_sat,
                "mean_dK_over_T": r["mean_dK_over_T"],
                "se_dK_over_T": r["se_dK_over_T"],
                "mean_dK2_over_T2": r["mean_dK2_over_T2"],
                "frac_transmitted": r["frac_transmitted"],
                "frac_reflected": r["frac_reflected"],
                "frac_capped": r["frac_capped"],
                "P_A_W_m2": r["P_A_W_m2"],
                "W_A_J_m2": r["W_A_J_m2"],
                "gamma_NL_over_Omp": r["gamma_NL_over_Omp"],
                "gamma_NL_se_over_Omp": r["gamma_NL_se_over_Omp"],
                "gamma_NL_over_gamma_e": r["gamma_NL_over_gamma_e"],
                "gamma_NL_se_over_gamma_e": r["gamma_NL_se_over_gamma_e"],
            })

    log_slopes = []
    for i in range(len(rows) - 1):
        r1, r2 = rows[i], rows[i + 1]
        log_slopes.append({
            "pair": f"{r1['a_label']}->{r2['a_label']}",
            "log_slope_dK": _log_slope(r1["a"], r1["mean_dK_over_T"], r2["a"], r2["mean_dK_over_T"]),
            "log_slope_gamma_NL": _log_slope(r1["a"], r1["gamma_NL_over_Omp"], r2["a"], r2["gamma_NL_over_Omp"]),
        })

    return {
        "case": case_name,
        "species": case.species_name,
        "density": case.density,
        "omega_over_Omp": case.omega_over_Omp,
        "k_perp": case.k_perp,
        "L": case.L,
        "sigma_z": case.sigma_z,
        "W_tot_over_W_E": case.W_tot_over_W_E,
        "gamma_e_over_Omp": case.gamma_e_over_Omp,
        "E0_sat": case.E0_sat,
        "steps_per_Tp": steps_for_species(case.species_name),
        "rows": rows,
        "log_slopes": log_slopes,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 3A' Task S3 noise-free test-particle campaign.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Final summary JSON path.")
    parser.add_argument("--fresh", action="store_true", help="Discard any existing checkpoint and start fresh.")
    parser.add_argument(
        "--p5",
        choices=("auto", "yes", "no"),
        default="auto",
        help="Whether to run the Part A P5 control scan (default: auto, runs if CPU budget allows).",
    )
    parser.add_argument(
        "--cpu-budget-hours",
        type=float,
        default=2.3,
        help="Soft CPU-hour budget for this driver (P5 skipped if cumulative driver CPU exceeds budget - 0.45 h).",
    )
    args = parser.parse_args()

    prio_mode = lower_priority("idle")
    print(f"[INIT] priority={priority_class()} ({prio_mode}), single-process pure-NumPy, no GPU", flush=True)

    out_path = args.out.resolve()
    ckpt_path = Path(str(out_path) + ".checkpoint.jsonl")
    pause = PauseRequest(Path(str(out_path) + ".pause"))

    header = {
        "script": "run_stage3a_testparticle",
        "version": 1,
        "steps_per_Tp_B11": STEPS_PER_TP_B11,
        "steps_per_Tp_p": STEPS_PER_TP_P,
        "n_v": N_V_PROD,
        "n_phi": N_PHI_PROD,
        "n_x": N_X_PROD,
        "seed": SEED_PROD,
        "g3_steps_per_Tp": G3_STEPS_PER_TP,
        "g3_n_v": G3_N_V,
    }
    ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    print(f"[INIT] checkpoint={ckpt_path} ({len(ckpt)} existing records)", flush=True)

    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    om_p = sp_p.omega_c(B0_REF)
    T_p = 2.0 * math.pi / om_p
    T_J = ev_to_joule(300e3)

    # ------------------------------------------------------------------
    # Helpers to execute Part A / Part B points cleanly
    # ------------------------------------------------------------------
    def exec_part_a(
        case_name: str,
        a_val: float,
        b_factor: float,
        k_par: float,
        *,
        spt: int | None = None,
        n_v: int = N_V_PROD,
        n_phi: int = N_PHI_PROD,
        n_x: int = N_X_PROD,
        seed: int = SEED_PROD,
    ) -> dict[str, Any]:
        c = PART_A_CASES[case_name]
        sp = c.make_species()
        spt_use = steps_for_species(c.species_name) if spt is None else spt
        res = run_part_a(
            sp,
            B0=c.B0,
            b_factor=b_factor,
            omega=c.omega_over_Omp * om_p,
            k_perp=c.k_perp,
            k_par=k_par,
            E0=a_val * c.E0_sat,
            t_rise_Tp=20.0,
            t_hold_Tp=100.0,
            t_fall_Tp=20.0,
            t_tail_Tp=5.0,
            steps_per_Tp=spt_use,
            n_v=n_v,
            n_phi=n_phi,
            n_x=n_x,
            seed=seed,
            diag_per_Tp=4,
        )
        out = _strip_part_a_arrays(res)
        out["case"] = case_name
        out["a"] = a_val
        out["b_res"] = c.b_res()
        out["delta_eff"] = b_factor / c.b_res() - 1.0
        return out

    def exec_part_b(
        case_name: str,
        a_val: float,
        *,
        spt: int | None = None,
        n_v: int = N_V_PROD,
        n_phi: int = N_PHI_PROD,
        n_x: int = N_X_PROD,
        z_s_over_sigma: float = 5.0,
        seed: int = SEED_PROD,
    ) -> dict[str, Any]:
        c = PART_B_CASES[case_name]
        sp = c.make_species()
        spt_use = steps_for_species(c.species_name) if spt is None else spt
        E0 = a_val * c.E0_sat
        res = run_part_b(
            sp,
            B0=c.B0,
            L=c.L,
            sigma_z=c.sigma_z,
            omega=c.omega_over_Omp * om_p,
            k_perp=c.k_perp,
            E0=E0,
            z_s_over_sigma=z_s_over_sigma,
            time_cap_factor=20.0,
            steps_per_Tp=spt_use,
            n_v=n_v,
            n_phi=n_phi,
            n_x=n_x,
            seed=seed,
        )
        out = _strip_part_b_arrays(res)
        metrics = part_b_absorption_metrics(c, E0, res["mean_dK_J"], res["se_dK_J"])
        out.update(metrics)
        out["case"] = case_name
        out["a"] = a_val
        return out

    # ------------------------------------------------------------------
    # G1: Reference constants
    # ------------------------------------------------------------------
    def _do_g1() -> dict[str, Any]:
        rc = reference_constants()
        checks = {
            "Om_p": (rc["Om_p"], 9.578833e8),
            "Om_B_over_Om_p": (rc["Om_B_over_Om_p"], 0.457580),
            "v_t_p": (rc["v_t_p"], 5.3606e6),
            "v_t_B": (rc["v_t_B"], 1.6217e6),
            "rho_p": (rc["rho_p"], 5.5963e-3),
            "T_p": (rc["T_p"], 6.5594e-9),
            "b_res_B5": (PART_A_CASES["B5"].b_res(), 1.000652),
            "b_res_P7": (PART_A_CASES["P7"].b_res(), 1.004906),
            "b_res_P5": (PART_A_CASES["P5"].b_res(), 1.007332),
        }
        max_rel = max(abs(v - ref) / abs(ref) for v, ref in checks.values())
        return {
            "constants": rc,
            "checks": {k: {"value": v, "ref": ref, "rel_err": abs(v - ref) / abs(ref)} for k, (v, ref) in checks.items()},
            "max_rel_err": max_rel,
            "passed": max_rel < 5e-5,
        }

    g1 = _run_or_load(ckpt, pause, "gate:G1", _do_g1, "Gate G1 (reference constants)")

    # ------------------------------------------------------------------
    # G2: No wave, uniform field
    # ------------------------------------------------------------------
    def _do_g2() -> dict[str, Any]:
        by_spt: dict[str, Any] = {}
        errs: dict[int, float] = {}
        max_dK = 0.0
        for spt in (140, 280, 560):
            r = run_part_a(
                sp_p,
                B0=B0_REF,
                b_factor=1.0,
                omega=om_p,
                k_perp=500.0,
                k_par=0.3,
                E0=0.0,
                t_rise_Tp=20.0,
                t_hold_Tp=100.0,
                t_fall_Tp=20.0,
                t_tail_Tp=5.0,
                steps_per_Tp=spt,
                n_v=32,
                n_phi=8,
                n_x=2,
                seed=SEED_PROD,
                return_particles=True,
            )
            phi0 = np.arctan2(r["vy0"], r["vx0"])
            phi_end = np.arctan2(r["vy_end"], r["vx_end"])
            dphi = (phi_end - phi0 + math.pi) % (2.0 * math.pi) - math.pi
            err_num = float(np.max(np.abs(dphi)))
            dt = T_p / spt
            n_steps = 145 * spt
            err_th = abs(n_steps * (om_p * dt - 2.0 * math.atan(0.5 * om_p * dt)))
            errs[spt] = err_num
            max_dK = max(max_dK, float(r["max_abs_rel_dK"]))
            by_spt[str(spt)] = {
                "max_abs_rel_dK": float(r["max_abs_rel_dK"]),
                "phase_err_rad": err_num,
                "phase_err_analytic_rad": err_th,
            }
        order_140_280 = math.log2(errs[140] / errs[280])
        order_280_560 = math.log2(errs[280] / errs[560])
        passed = (max_dK < 1e-12) and (1.99 < order_140_280 < 2.01) and (1.99 < order_280_560 < 2.01)
        return {
            "by_spt": by_spt,
            "max_abs_rel_dK": max_dK,
            "order_140_280": order_140_280,
            "order_280_560": order_280_560,
            "passed": passed,
        }

    g2 = _run_or_load(ckpt, pause, "gate:G2", _do_g2, "Gate G2 (no-wave energy & O(dt^2) phase)")

    # ------------------------------------------------------------------
    # G3: First-order linear cyclotron damping benchmark
    # ------------------------------------------------------------------
    def _do_g3_amp(eps: float) -> dict[str, Any]:
        rho_p = sp_p.rho_t(B0_REF)
        k_perp = 2.0 / rho_p
        k_par = 5.0
        omega = 3.012 * om_p
        phi0 = eps * T_J / sp_p.charge
        analytic = linear_cyclotron_damping_rate(sp_p, B0_REF, omega, k_perp, k_par, phi0)
        prefac = analytic / (omega * (sp_p.charge * phi0) ** 2 / (2.0 * T_J))
        r = run_part_a(
            sp_p,
            B0=B0_REF,
            b_factor=1.0,
            omega=omega,
            k_perp=k_perp,
            k_par=k_par,
            E0=phi0 * k_perp,
            t_rise_Tp=20.0,
            t_hold_Tp=60.0,
            t_fall_Tp=20.0,
            t_tail_Tp=0.0,
            steps_per_Tp=G3_STEPS_PER_TP,
            n_v=G3_N_V,
            n_phi=N_PHI_PROD,
            n_x=N_X_PROD,
            seed=SEED_PROD,
            diag_per_Tp=4,
        )
        meas = float(r["dK_dt_hold_J_s"])
        rel_err = (meas - analytic) / analytic
        return {
            "q_phi0_over_T": eps,
            "steps_per_Tp": G3_STEPS_PER_TP,
            "n_v": G3_N_V,
            "analytic_prefactor": prefac,
            "analytic_dK_dt_J_s": analytic,
            "measured_dK_dt_J_s": meas,
            "rel_err": rel_err,
            "R_end": float(r["R_end"]),
            "slope_R_per_Tp": float(r["slope_R_per_Tp"]),
        }

    g3_1 = _run_or_load(ckpt, pause, "gate:G3:eps=1e-3", lambda: _do_g3_amp(1e-3), "Gate G3 (eps=1e-3, spt=280, Nv=1024)")
    g3_2 = _run_or_load(ckpt, pause, "gate:G3:eps=2e-3", lambda: _do_g3_amp(2e-3), "Gate G3 (eps=2e-3, spt=280, Nv=1024)")
    g3_ratio = g3_2["measured_dK_dt_J_s"] / g3_1["measured_dK_dt_J_s"]
    g3 = {
        "eps_1e-3": g3_1,
        "eps_2e-3": g3_2,
        "amp_ratio": g3_ratio,
        "amp_ratio_rel_err": g3_ratio / 4.0 - 1.0,
        "passed": (
            abs(g3_1["rel_err"]) <= 0.05
            and abs(g3_2["rel_err"]) <= 0.05
            and abs(g3_ratio / 4.0 - 1.0) <= 0.03
        ),
    }

    # ------------------------------------------------------------------
    # G5: Part B without wave (energy, mu conservation, mirror reflection)
    # ------------------------------------------------------------------
    def _do_g5() -> dict[str, Any]:
        trans_results: dict[str, Any] = {}
        max_dK = 0.0
        max_dmu = 0.0
        for cname in ("B5-L5", "P7-L5"):
            c = PART_B_CASES[cname]
            sp = c.make_species()
            r = run_part_b(
                sp,
                B0=c.B0,
                L=c.L,
                sigma_z=c.sigma_z,
                omega=c.omega_over_Omp * om_p,
                k_perp=c.k_perp,
                E0=0.0,
                steps_per_Tp=steps_for_species(c.species_name),
                n_v=128,
                n_phi=4,
                n_x=2,
                seed=SEED_PROD,
            )
            max_dK = max(max_dK, float(r["max_abs_rel_dK"]))
            max_dmu = max(max_dmu, float(r["max_rel_dmu_transmitted"]))
            trans_results[cname] = {
                "frac_transmitted": float(r["frac_transmitted"]),
                "max_abs_rel_dK": float(r["max_abs_rel_dK"]),
                "max_rel_dmu_transmitted": float(r["max_rel_dmu_transmitted"]),
            }

        L_test = 5.0
        v_perp_ref = np.array([sp_p.v_t])
        v_par_ref = np.array([0.25 * sp_p.v_t])
        r_refl = run_part_b(
            sp_p,
            B0=B0_REF,
            L=L_test,
            sigma_z=0.5,
            omega=om_p,
            k_perp=500.0,
            E0=0.0,
            z_s_over_sigma=5.0,
            time_cap_factor=10.0,
            steps_per_Tp=STEPS_PER_TP_P,
            v_perp_custom=v_perp_ref,
            v_par_custom=v_par_ref,
            n_phi=8,
            n_x=1,
            z_launch=0.0,
            track_max_z=True,
        )
        z_turn = float(np.mean(r_refl["max_z_per_particle"]))
        B_ratio_num = 1.0 + (z_turn / L_test) ** 2
        B_ratio_pred = float((v_perp_ref[0] ** 2 + v_par_ref[0] ** 2) / (v_perp_ref[0] ** 2))
        B_ratio_rel_err = abs(B_ratio_num - B_ratio_pred) / B_ratio_pred
        max_dK = max(max_dK, float(r_refl["max_abs_rel_dK"]))
        passed = (
            max_dK < 1e-12
            and max_dmu < 1e-3
            and B_ratio_rel_err < 0.01
            and all(tr["frac_transmitted"] == 1.0 for tr in trans_results.values())
        )
        return {
            "transmitted": trans_results,
            "reflection": {
                "L_m": L_test,
                "v_par_over_v_perp": 0.25,
                "z_turn_num_m": z_turn,
                "z_turn_pred_m": 0.25 * L_test,
                "B_turn_over_B_entry_num": B_ratio_num,
                "B_turn_over_B_entry_pred": B_ratio_pred,
                "B_ratio_rel_err": B_ratio_rel_err,
                "max_abs_rel_dK": float(r_refl["max_abs_rel_dK"]),
            },
            "max_abs_rel_dK": max_dK,
            "max_rel_dmu_transmitted": max_dmu,
            "passed": passed,
        }

    g5 = _run_or_load(ckpt, pause, "gate:G5", _do_g5, "Gate G5 (Part B no-wave K, mu, reflection)")

    # ------------------------------------------------------------------
    # G6: Part B limit check (L = 1e6 m vs Part A matched Gaussian pulse)
    # ------------------------------------------------------------------
    def _do_g6() -> dict[str, Any]:
        c_a = PART_A_CASES["B5"]
        sp_B = c_a.make_species()
        b_res = c_a.b_res()
        omega = c_a.omega_over_Omp * om_p
        sig = 0.138
        z_s = 5.0 * sig
        vp, _ = sample_velocities_maxwellian(256, sp_B.v_t, seed=777, flux_weighted=False)
        vpar = np.full_like(vp, sp_B.v_t)
        spt = STEPS_PER_TP_B11

        r_b = run_part_b(
            sp_B,
            B0=b_res * B0_REF,
            L=1e6,
            sigma_z=sig,
            omega=omega,
            k_perp=c_a.k_perp,
            E0=c_a.E0_sat,
            z_s_over_sigma=5.0,
            steps_per_Tp=spt,
            v_perp_custom=vp,
            v_par_custom=vpar,
            n_phi=N_PHI_PROD,
            n_x=N_X_PROD,
            include_Ez=True,
        )
        r_b_noEz = run_part_b(
            sp_B,
            B0=b_res * B0_REF,
            L=1e6,
            sigma_z=sig,
            omega=omega,
            k_perp=c_a.k_perp,
            E0=c_a.E0_sat,
            z_s_over_sigma=5.0,
            steps_per_Tp=spt,
            v_perp_custom=vp,
            v_par_custom=vpar,
            n_phi=N_PHI_PROD,
            n_x=N_X_PROD,
            include_Ez=False,
        )
        dt = T_p / spt
        n_steps = int(round((2.0 * z_s / sp_B.v_t) / dt))
        t_grid = np.arange(n_steps + 1, dtype=np.float64) * dt
        z_traj = -z_s + sp_B.v_t * t_grid
        env = np.exp(-(z_traj * z_traj) / (4.0 * sig * sig))
        r_a = run_part_a(
            sp_B,
            B0=B0_REF,
            b_factor=b_res,
            omega=omega,
            k_perp=c_a.k_perp,
            k_par=0.0,
            E0=c_a.E0_sat,
            steps_per_Tp=spt,
            v_perp_custom=vp,
            v_par_custom=vpar,
            n_phi=N_PHI_PROD,
            n_x=N_X_PROD,
            envelope_custom=env,
            total_steps_custom=n_steps,
        )
        dK_a = float(r_a["R_end"] * 1.5)
        dK_b = float(r_b["mean_dK_over_T"])
        dK_b_noEz = float(r_b_noEz["mean_dK_over_T"])
        rel_diff = (dK_b - dK_a) / dK_a
        rel_diff_noEz = (dK_b_noEz - dK_a) / dK_a
        return {
            "matching": (
                "B5 on resonance (b=b_res, a=1, k_par=0), L=1e6 m, mono-v_par=v_t,B, "
                "256 Maxwellian v_perp samples x 8x8 phases; Part A uses exact Gaussian "
                "envelope A(t)=exp(-(-z_s + v_t,B*t)^2/(4*sigma_z^2)) over [0, 2*z_s/v_t,B]."
            ),
            "PartA_dK_over_T": dK_a,
            "PartB_L1e6_with_Ez_dK_over_T": dK_b,
            "PartB_L1e6_no_Ez_dK_over_T": dK_b_noEz,
            "rel_diff_with_Ez": rel_diff,
            "rel_diff_no_Ez": rel_diff_noEz,
            "passed": abs(rel_diff) < 0.05,
        }

    g6 = _run_or_load(ckpt, pause, "gate:G6", _do_g6, "Gate G6 (Part B L=1e6 vs Part A matched pulse)")

    # ------------------------------------------------------------------
    # G4: Convergence (shares the 4 production base points at a=1, delta=0 / a=1)
    # ------------------------------------------------------------------
    base_B5 = _run_or_load(
        ckpt, pause, "partA:B5:a=1:field=d0:kpar=kp0p3",
        lambda: exec_part_a("B5", 1.0, PART_A_CASES["B5"].b_res(), 0.3),
        "Part A B5 a=1 delta=0 (G4 base)",
    )
    base_P7 = _run_or_load(
        ckpt, pause, "partA:P7:a=1:field=d0:kpar=kp0p3",
        lambda: exec_part_a("P7", 1.0, PART_A_CASES["P7"].b_res(), 0.3),
        "Part A P7 a=1 delta=0 (G4 base)",
    )
    base_B5L5 = _run_or_load(
        ckpt, pause, "partB:B5-L5:a=1",
        lambda: exec_part_b("B5-L5", 1.0),
        "Part B B5-L5 a=1 (G4 base)",
    )
    base_P7L5 = _run_or_load(
        ckpt, pause, "partB:P7-L5:a=1",
        lambda: exec_part_b("P7-L5", 1.0),
        "Part B P7-L5 a=1 (G4 base)",
    )

    g4_part_a: dict[str, Any] = {}
    for cname, base_rec in (("B5", base_B5), ("P7", base_P7)):
        c = PART_A_CASES[cname]
        spt0 = steps_for_species(c.species_name)
        b_res = c.b_res()
        r_dt = _run_or_load(
            ckpt, pause, f"gate:G4:partA:{cname}:half_dt",
            lambda cn=cname, br=b_res, s2=2 * spt0: exec_part_a(cn, 1.0, br, 0.3, spt=s2),
            f"G4 Part A {cname} half dt (spt={2*spt0})",
        )
        r_nv = _run_or_load(
            ckpt, pause, f"gate:G4:partA:{cname}:double_Nv",
            lambda cn=cname, br=b_res: exec_part_a(cn, 1.0, br, 0.3, n_v=2 * N_V_PROD, seed=SEED_G4_NV),
            f"G4 Part A {cname} double N_v (1024, indep seed)",
        )
        r_ph = _run_or_load(
            ckpt, pause, f"gate:G4:partA:{cname}:double_phases",
            lambda cn=cname, br=b_res: exec_part_a(cn, 1.0, br, 0.3, n_phi=2 * N_PHI_PROD, n_x=2 * N_X_PROD),
            f"G4 Part A {cname} double phases (16x16)",
        )
        v0, se0 = base_rec["R_end"], base_rec["R_end_se"]
        d_dt = (r_dt["R_end"] - v0) / v0
        d_nv = (r_nv["R_end"] - v0) / v0
        se_comb = math.hypot(se0, r_nv["R_end_se"])
        z_nv = abs(r_nv["R_end"] - v0) / se_comb if se_comb > 0.0 else float("inf")
        d_ph = (r_ph["R_end"] - v0) / v0
        g4_part_a[cname] = {
            "base_spt": spt0,
            "base_R_end": v0,
            "base_R_end_se": se0,
            "half_dt_R_end": r_dt["R_end"],
            "half_dt_rel_diff": d_dt,
            "half_dt_pass": abs(d_dt) < 0.03,
            "double_Nv_R_end": r_nv["R_end"],
            "double_Nv_rel_diff": d_nv,
            "double_Nv_z_se": z_nv,
            "double_Nv_pass": (abs(d_nv) < 0.10) or (z_nv <= 2.0),
            "double_phases_R_end": r_ph["R_end"],
            "double_phases_rel_diff": d_ph,
            "double_phases_pass": abs(d_ph) < 0.05,
        }

    g4_part_b: dict[str, Any] = {}
    for cname, base_rec in (("B5-L5", base_B5L5), ("P7-L5", base_P7L5)):
        c = PART_B_CASES[cname]
        spt0 = steps_for_species(c.species_name)
        r_dt = _run_or_load(
            ckpt, pause, f"gate:G4:partB:{cname}:half_dt",
            lambda cn=cname, s2=2 * spt0: exec_part_b(cn, 1.0, spt=s2),
            f"G4 Part B {cname} half dt (spt={2*spt0})",
        )
        r_nv = _run_or_load(
            ckpt, pause, f"gate:G4:partB:{cname}:double_Nv",
            lambda cn=cname: exec_part_b(cn, 1.0, n_v=2 * N_V_PROD, seed=SEED_G4_NV),
            f"G4 Part B {cname} double N_v (1024, indep seed)",
        )
        r_ph = _run_or_load(
            ckpt, pause, f"gate:G4:partB:{cname}:double_phases",
            lambda cn=cname: exec_part_b(cn, 1.0, n_phi=2 * N_PHI_PROD, n_x=2 * N_X_PROD),
            f"G4 Part B {cname} double phases (16x16)",
        )
        r_zs = _run_or_load(
            ckpt, pause, f"gate:G4:partB:{cname}:zs7",
            lambda cn=cname: exec_part_b(cn, 1.0, z_s_over_sigma=7.0),
            f"G4 Part B {cname} z_s = 7 sigma_z",
        )
        v0, se0 = base_rec["mean_dK_over_T"], base_rec["se_dK_over_T"]
        d_dt = (r_dt["mean_dK_over_T"] - v0) / v0
        d_nv = (r_nv["mean_dK_over_T"] - v0) / v0
        se_comb = math.hypot(se0, r_nv["se_dK_over_T"])
        z_nv = abs(r_nv["mean_dK_over_T"] - v0) / se_comb if se_comb > 0.0 else float("inf")
        d_ph = (r_ph["mean_dK_over_T"] - v0) / v0
        d_zs = (r_zs["mean_dK_over_T"] - v0) / v0
        g4_part_b[cname] = {
            "base_spt": spt0,
            "base_dK_over_T": v0,
            "base_se_over_T": se0,
            "half_dt_dK_over_T": r_dt["mean_dK_over_T"],
            "half_dt_rel_diff": d_dt,
            "half_dt_pass": abs(d_dt) < 0.03,
            "double_Nv_dK_over_T": r_nv["mean_dK_over_T"],
            "double_Nv_rel_diff": d_nv,
            "double_Nv_z_se": z_nv,
            "double_Nv_pass": (abs(d_nv) < 0.10) or (z_nv <= 2.0),
            "double_phases_dK_over_T": r_ph["mean_dK_over_T"],
            "double_phases_rel_diff": d_ph,
            "double_phases_pass": abs(d_ph) < 0.05,
            "zs7_dK_over_T": r_zs["mean_dK_over_T"],
            "zs7_rel_diff": d_zs,
            "zs7_pass": abs(d_zs) < 0.03,
        }

    # Diagnostic control: B5-L5 z_s=5 vs 7 at L=1e6 m (separates wave truncation from finite-mirror cutoff)
    def _do_zs_uniform_control() -> dict[str, Any]:
        cB = PART_B_CASES["B5-L5"]
        spB = cB.make_species()
        wB = cB.omega_over_Omp * om_p
        b_res_B = 2.0 * cB.omega_over_Omp / (11.0 * (spB.omega_c(B0_REF) / om_p))
        r5 = run_part_b(
            spB, B0=b_res_B * B0_REF, L=1e6, sigma_z=cB.sigma_z, omega=wB,
            k_perp=cB.k_perp, E0=cB.E0_sat, z_s_over_sigma=5.0,
            steps_per_Tp=STEPS_PER_TP_B11, n_v=256, n_phi=4, n_x=4, seed=SEED_PROD,
        )
        r7 = run_part_b(
            spB, B0=b_res_B * B0_REF, L=1e6, sigma_z=cB.sigma_z, omega=wB,
            k_perp=cB.k_perp, E0=cB.E0_sat, z_s_over_sigma=7.0,
            steps_per_Tp=STEPS_PER_TP_B11, n_v=256, n_phi=4, n_x=4, seed=SEED_PROD,
        )
        v5 = float(r5["mean_dK_over_T"])
        v7 = float(r7["mean_dK_over_T"])
        return {
            "dK_over_T_zs5": v5,
            "dK_over_T_zs7": v7,
            "rel_diff": (v7 - v5) / v5,
        }

    g4_zs_ctrl = _run_or_load(
        ckpt, pause, "gate:G4:partB:B5-L1e6:zs_control", _do_zs_uniform_control,
        "G4 diag: B5 L=1e6 z_s=5 vs 7 control",
    )

    g4_all_pass = (
        all(
            d["half_dt_pass"] and d["double_Nv_pass"] and d["double_phases_pass"]
            for d in g4_part_a.values()
        )
        and all(
            d["half_dt_pass"] and d["double_Nv_pass"] and d["double_phases_pass"] and d["zs7_pass"]
            for d in g4_part_b.values()
        )
    )
    g4 = {
        "part_a": g4_part_a,
        "part_b": g4_part_b,
        "b5_L1e6_zs_control": g4_zs_ctrl,
        "passed": g4_all_pass,
    }

    # ------------------------------------------------------------------
    # Part A scan helper
    # ------------------------------------------------------------------
    def run_part_a_case_scan(case_name: str) -> None:
        c = PART_A_CASES[case_name]
        b_res = c.b_res()
        # Full delta grid + b=1 for a in {1/4, 1/2, 1, 2}
        for a_lbl, a_val in PART_A_FULL_AMPS:
            for d in PART_A_DELTAS:
                ftag = _delta_tag(d)
                key = f"partA:{case_name}:a={a_lbl}:field={ftag}:kpar=kp0p3"
                b_fac = b_res * (1.0 + d)
                _run_or_load(
                    ckpt, pause, key,
                    lambda cn=case_name, av=a_val, bf=b_fac: exec_part_a(cn, av, bf, 0.3),
                    f"Part A {case_name} a={a_lbl} {ftag} kpar=0.3",
                )
            key_b1 = f"partA:{case_name}:a={a_lbl}:field=b1:kpar=kp0p3"
            _run_or_load(
                ckpt, pause, key_b1,
                lambda cn=case_name, av=a_val: exec_part_a(cn, av, 1.0, 0.3),
                f"Part A {case_name} a={a_lbl} b=1 kpar=0.3",
            )
        # Small amplitudes a in {1/16, 1/8}: delta=0 and b=1 only
        for a_lbl, a_val in PART_A_SMALL_AMPS:
            key_d0 = f"partA:{case_name}:a={a_lbl}:field=d0:kpar=kp0p3"
            _run_or_load(
                ckpt, pause, key_d0,
                lambda cn=case_name, av=a_val, bf=b_res: exec_part_a(cn, av, bf, 0.3),
                f"Part A {case_name} a={a_lbl} d0 kpar=0.3",
            )
            key_b1 = f"partA:{case_name}:a={a_lbl}:field=b1:kpar=kp0p3"
            _run_or_load(
                ckpt, pause, key_b1,
                lambda cn=case_name, av=a_val: exec_part_a(cn, av, 1.0, 0.3),
                f"Part A {case_name} a={a_lbl} b=1 kpar=0.3",
            )
        # k_par = 0 at delta=0 and b=1 for a in {1/4, 1, 2}
        for a_lbl, a_val in PART_A_KPAR0_AMPS:
            key_d0 = f"partA:{case_name}:a={a_lbl}:field=d0:kpar=kp0"
            _run_or_load(
                ckpt, pause, key_d0,
                lambda cn=case_name, av=a_val, bf=b_res: exec_part_a(cn, av, bf, 0.0),
                f"Part A {case_name} a={a_lbl} d0 kpar=0",
            )
            key_b1 = f"partA:{case_name}:a={a_lbl}:field=b1:kpar=kp0"
            _run_or_load(
                ckpt, pause, key_b1,
                lambda cn=case_name, av=a_val: exec_part_a(cn, av, 1.0, 0.0),
                f"Part A {case_name} a={a_lbl} b=1 kpar=0",
            )

    # Run required Part A scans: B5 and P7
    run_part_a_case_scan("B5")
    run_part_a_case_scan("P7")

    # ------------------------------------------------------------------
    # Part B scan: B5-L5, B5-L10, P7-L5, P7-L10
    # ------------------------------------------------------------------
    for cname in ("B5-L5", "B5-L10", "P7-L5", "P7-L10"):
        for a_lbl, a_val in PART_B_AMPS:
            key = f"partB:{cname}:a={a_lbl}"
            _run_or_load(
                ckpt, pause, key,
                lambda cn=cname, av=a_val: exec_part_b(cn, av),
                f"Part B {cname} a={a_lbl}",
            )

    # ------------------------------------------------------------------
    # Optional Part A P5 control (if budget allows)
    # ------------------------------------------------------------------
    total_driver_cpu_s = sum(
        float(v.get("cpu_s", 0.0)) for v in ckpt.records.values() if isinstance(v, dict)
    )
    run_p5 = False
    if args.p5 == "yes":
        run_p5 = True
    elif args.p5 == "auto":
        # Need ~0.35 CPU-h for P5; run if cumulative driver CPU leaves >= 0.40 h headroom
        run_p5 = (total_driver_cpu_s / 3600.0) <= (args.cpu_budget_hours - 0.40)

    if run_p5:
        print(
            f"[P5] Driver CPU so far = {total_driver_cpu_s/3600.0:.2f} h <= "
            f"{args.cpu_budget_hours - 0.40:.2f} h; running Part A P5 control scan.",
            flush=True,
        )
        run_part_a_case_scan("P5")
    else:
        print(
            f"[P5] Skipping Part A P5 control scan (driver CPU so far = {total_driver_cpu_s/3600.0:.2f} h).",
            flush=True,
        )

    # ------------------------------------------------------------------
    # Assemble final structured summary JSON
    # ------------------------------------------------------------------
    records = ckpt.records
    total_cpu_s = sum(float(v.get("cpu_s", 0.0)) for v in records.values() if isinstance(v, dict))
    total_wall_s = sum(float(v.get("wall_s", 0.0)) for v in records.values() if isinstance(v, dict))

    part_a_cases_done = ["B5", "P7"] + (["P5"] if run_p5 else [])
    part_a_summary = {cn: _compute_part_a_summary(cn, records) for cn in part_a_cases_done}
    part_b_summary = {cn: _compute_part_b_summary(cn, records) for cn in ("B5-L5", "B5-L10", "P7-L5", "P7-L10")}

    payload = {
        "task": "Stage 3A' S3 — noise-free prescribed-wave test-particle heating",
        "config": header,
        "p5_control_included": run_p5,
        "timing": {
            "total_driver_cpu_s": total_cpu_s,
            "total_driver_cpu_hours": total_cpu_s / 3600.0,
            "total_driver_wall_s": total_wall_s,
            "total_driver_wall_hours": total_wall_s / 3600.0,
            "n_checkpoint_records": len(records),
        },
        "gates": {
            "G1": g1,
            "G2": g2,
            "G3": g3,
            "G4": g4,
            "G5": g5,
            "G6": g6,
        },
        "part_a": part_a_summary,
        "part_b": part_b_summary,
        "pic_reference_for_comparison": {
            "B5_R_end_range": [4.9e-4, 6.4e-4],
            "B5_R_mid_range": [1.2e-3, 1.35e-3],
            "P7_R_end_range": [4.6e-5, 6.6e-5],
        },
        "raw_records": records,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = Path(str(out_path) + ".tmp")
    with open(tmp_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(_sanitize_json(payload), fh, indent=2, allow_nan=False)
        fh.write("\n")
    os.replace(tmp_path, out_path)
    print(
        f"[COMPLETE] Wrote {out_path} ({len(records)} records, "
        f"driver CPU={total_cpu_s:.1f}s = {total_cpu_s/3600.0:.2f}h, "
        f"driver wall={total_wall_s:.1f}s = {total_wall_s/3600.0:.2f}h)",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
