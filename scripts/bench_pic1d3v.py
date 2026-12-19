"""Before/after benchmark and physics-regression harness for ``opentrap.pic1d3v``.

Modes
-----
* ``--mode baseline``: run the two reduced-step regression cases TWICE each,
  save all ``PICResult`` time series as ``.npz`` under ``--baseline-dir``, and
  record per-series GPU atomic-add run-to-run noise ``max|a-b| / max|a|``.
* ``--mode check``: run the same regression cases once and verify every series
  against the saved baseline using ``max|new-old| / max|old| <= max(10*noise, 1e-10)``.
* ``--mode bench``: run best-of-3 GPU timing benchmarks for:
    (a) full ``R2_n7_sig40`` production run (304,936 ions x 30,000 steps)
    (b) 1,000,000 ions x 10,000 steps, ``nx=128``, 6-mode
  and log wall seconds (all repeats + min), ms/step, ns/particle-step, and
  energy-conservation closure ``rel_energy_err_all_Wwave``.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np

from opentrap.dist import GyrotropicGrid
from opentrap.pic1d3v import PICConfig, PICResult, PICSpeciesSpec, default_device, run_pic1d3v
from opentrap.scan import build_pb11_reactor_entries
from opentrap.species import make_species

DEFAULT_BASELINE_DIR = Path(__file__).resolve().parents[1] / "logs" / "pic_baseline"
if os.environ.get("TEMP") and (os.environ.get("OPENTRAP_HOME") or (Path.home() / ".opentrap").is_dir()):
    # Keep the lab's existing noise reference and regression traces.
    DEFAULT_BASELINE_DIR = Path(os.environ["TEMP"]) / "claude" / "pic_baseline"


def build_r2_n7_context() -> dict[str, Any]:
    """Build deterministic R=2 mirror f_alpha and standard p-B11 reactor species."""
    entries = build_pb11_reactor_entries(
        nB_over_np=0.176,
        B0=10.0,
        alpha_model="mirror_falpha",
        birth_kind="flat_secondary",
        mirror_R=2.0,
    )
    f_R2 = entries[-1].dist
    assert isinstance(f_R2, GyrotropicGrid)

    B0 = 10.0
    n_i = 1.0e20
    n_p = n_i / 1.176
    n_B = n_i - n_p
    n_a = 0.02 * n_i
    n_e = n_p + 5.0 * n_B + 2.0 * n_a

    sp_p = make_species("p", n_p, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", n_B, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", n_e, T_eV=150e3, mass_mode="real")
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    Om_p = sp_p.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)

    k_perp = 2.92 / rho_p
    k_par = 0.3
    k_mag = math.hypot(k_perp, k_par)
    theta_rad = math.atan2(k_par, k_perp)
    Lx = 2.0 * math.pi / k_mag

    return {
        "B0": B0,
        "Lx": Lx,
        "theta_rad": theta_rad,
        "Om_p": Om_p,
        "sp_p": sp_p,
        "sp_B": sp_B,
        "sp_e": sp_e,
        "sp_a": sp_a,
        "f_R2": f_R2,
    }


def _make_cfg(base_kwargs: dict[str, Any], fast_launch: str) -> PICConfig:
    kwargs = dict(base_kwargs)
    field_names = {f.name for f in dataclasses.fields(PICConfig)}
    if fast_launch != "default":
        if "fast_launch" not in field_names:
            raise ValueError("--fast-launch was specified, but PICConfig has no 'fast_launch' field")
        kwargs["fast_launch"] = (fast_launch == "on")
    return PICConfig(**kwargs)


def make_case(
    ctx: dict[str, Any],
    case_name: str,
    *,
    device: str,
    fast_launch: str = "default",
) -> tuple[list[PICSpeciesSpec], PICConfig, float, int, int]:
    """Return ``(species_specs, cfg, omega_p_ref, total_particles, total_steps)``."""
    B0 = ctx["B0"]
    Lx = ctx["Lx"]
    theta_rad = ctx["theta_rad"]
    Om_p = ctx["Om_p"]
    sp_p, sp_B, sp_e, sp_a = ctx["sp_p"], ctx["sp_B"], ctx["sp_e"], ctx["sp_a"]
    f_R2 = ctx["f_R2"]

    if case_name == "R2_n7_sig40_short":
        specs = [
            PICSpeciesSpec(sp_p, n_particles=196608, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=34600, k_phi=8),
            PICSpeciesSpec(sp_a, n_particles=73728, dist=f_R2, k_phi=8),
        ]
        cfg = _make_cfg(
            dict(
                B0=B0,
                Lx=Lx,
                nx=64,
                theta_rad=theta_rad,
                dt=0.02 / Om_p,
                n_steps=3000,
                quench_steps=1000,
                quench_sigma_over_eps0_Omp=40.0,
                electron_species=sp_e,
                electron_model="fluid_parallel",
                include_n3_em_inductive=True,
                use_rel_electron_inertia=True,
                allowed_modes=(1,),
                seed_mode=1,
                seed_displacement_frac=0.0,
                diag_every=20,
                rng_seed=101,
                device=device,
            ),
            fast_launch,
        )
    elif case_name == "R2_n7_multimode6_short":
        specs = [
            PICSpeciesSpec(sp_p, n_particles=196608, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=34600, k_phi=8),
            PICSpeciesSpec(sp_a, n_particles=73728, dist=f_R2, k_phi=8),
        ]
        cfg = _make_cfg(
            dict(
                B0=B0,
                Lx=Lx,
                nx=64,
                theta_rad=theta_rad,
                dt=0.02 / Om_p,
                n_steps=3000,
                quench_steps=1000,
                quench_sigma_over_eps0_Omp=40.0,
                electron_species=sp_e,
                electron_model="fluid_parallel",
                include_n3_em_inductive=True,
                use_rel_electron_inertia=True,
                allowed_modes=(1, 2, 3, 4, 5, 6),
                seed_mode=1,
                seed_displacement_frac=0.0,
                diag_every=20,
                rng_seed=102,
                device=device,
            ),
            fast_launch,
        )
    elif case_name == "R2_n7_sig40_full":
        specs = [
            PICSpeciesSpec(sp_p, n_particles=196608, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=34600, k_phi=8),
            PICSpeciesSpec(sp_a, n_particles=73728, dist=f_R2, k_phi=8),
        ]
        cfg = _make_cfg(
            dict(
                B0=B0,
                Lx=Lx,
                nx=64,
                theta_rad=theta_rad,
                dt=0.02 / Om_p,
                n_steps=26000,
                quench_steps=4000,
                quench_sigma_over_eps0_Omp=40.0,
                electron_species=sp_e,
                electron_model="fluid_parallel",
                include_n3_em_inductive=True,
                use_rel_electron_inertia=True,
                allowed_modes=(1,),
                seed_mode=1,
                seed_displacement_frac=0.0,
                diag_every=20,
                rng_seed=101,
                device=device,
            ),
            fast_launch,
        )
    elif case_name == "1M_10k_6mode":
        specs = [
            PICSpeciesSpec(sp_p, n_particles=655360, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=115328, k_phi=8),
            PICSpeciesSpec(sp_a, n_particles=229312, dist=f_R2, k_phi=8),
        ]
        cfg = _make_cfg(
            dict(
                B0=B0,
                Lx=Lx,
                nx=128,
                theta_rad=theta_rad,
                dt=0.02 / Om_p,
                n_steps=10000,
                quench_steps=0,
                electron_species=sp_e,
                electron_model="fluid_parallel",
                include_n3_em_inductive=True,
                use_rel_electron_inertia=True,
                allowed_modes=(1, 2, 3, 4, 5, 6),
                seed_mode=1,
                seed_displacement_frac=0.0,
                diag_every=50,
                rng_seed=101,
                device=device,
            ),
            fast_launch,
        )
    else:
        raise ValueError(f"Unknown case_name: {case_name!r}")

    total_particles = sum(s.n_particles for s in specs)
    total_steps = int(cfg.n_steps) + int(cfg.quench_steps)
    return specs, cfg, Om_p, total_particles, total_steps


def extract_series(res: PICResult) -> dict[str, np.ndarray]:
    """Extract every required PICResult time series as a flat dict of float64 arrays."""
    out: dict[str, np.ndarray] = {
        "W_E": np.asarray(res.W_E, dtype=np.float64),
        "W_e_par": np.asarray(res.W_e_par, dtype=np.float64),
        "W_load": np.asarray(res.W_load, dtype=np.float64),
        "E_total": np.asarray(res.E_total, dtype=np.float64),
        "P_x_total": np.asarray(res.P_x_total, dtype=np.float64),
        "E_mode_re": np.asarray(res.E_mode_re, dtype=np.float64),
        "E_mode_im": np.asarray(res.E_mode_im, dtype=np.float64),
    }
    for prefix, mapping in (
        ("K_species", res.K_species),
        ("K_perp_species", res.K_perp_species),
        ("K_par_species", res.K_par_species),
        ("K_coh_species", res.K_coh_species),
    ):
        for sp_name, arr in mapping.items():
            out[f"{prefix}__{sp_name}"] = np.asarray(arr, dtype=np.float64)
    return out


def rel_max_diff(a: np.ndarray, b: np.ndarray) -> float:
    """Compute ``max|a - b| / max|a|`` (returning 0.0 when both are identically zero)."""
    diff = float(np.max(np.abs(a - b)))
    denom = float(np.max(np.abs(a)))
    if denom == 0.0:
        return 0.0 if diff == 0.0 else float("inf")
    return diff / denom


def run_warmup(ctx: dict[str, Any], device: str, fast_launch: str) -> None:
    """Short warmup run to exclude first-call Warp kernel compilation from timings."""
    specs = [
        PICSpeciesSpec(ctx["sp_p"], n_particles=1024, k_phi=8),
        PICSpeciesSpec(ctx["sp_B"], n_particles=1024, k_phi=8),
        PICSpeciesSpec(ctx["sp_a"], n_particles=1024, dist=ctx["f_R2"], k_phi=8),
    ]
    cfg = _make_cfg(
        dict(
            B0=ctx["B0"],
            Lx=ctx["Lx"],
            nx=64,
            theta_rad=ctx["theta_rad"],
            dt=0.02 / ctx["Om_p"],
            n_steps=40,
            quench_steps=20,
            quench_sigma_over_eps0_Omp=40.0,
            electron_species=ctx["sp_e"],
            electron_model="fluid_parallel",
            include_n3_em_inductive=True,
            use_rel_electron_inertia=True,
            allowed_modes=(1,),
            seed_mode=1,
            seed_displacement_frac=0.0,
            diag_every=20,
            rng_seed=1,
            device=device,
        ),
        fast_launch,
    )
    run_pic1d3v(specs, cfg, omega_p_ref=ctx["Om_p"])


def cmd_baseline(ctx: dict[str, Any], baseline_dir: Path, device: str, fast_launch: str) -> None:
    baseline_dir.mkdir(parents=True, exist_ok=True)
    run_warmup(ctx, device, fast_launch)

    noise_report: dict[str, Any] = {"device": device, "cases": {}}
    for case_name in ("R2_n7_sig40_short", "R2_n7_multimode6_short"):
        print(f"[baseline] Running {case_name} twice on {device}...", flush=True)
        specs, cfg, om_p, n_part, n_steps = make_case(ctx, case_name, device=device, fast_launch=fast_launch)
        res_a = run_pic1d3v(specs, cfg, omega_p_ref=om_p)
        res_b = run_pic1d3v(specs, cfg, omega_p_ref=om_p)

        ser_a = extract_series(res_a)
        ser_b = extract_series(res_b)
        np.savez(baseline_dir / f"{case_name}_a.npz", **ser_a)
        np.savez(baseline_dir / f"{case_name}_b.npz", **ser_b)

        per_series_noise: dict[str, float] = {}
        for key in ser_a:
            per_series_noise[key] = rel_max_diff(ser_a[key], ser_b[key])

        worst_key = max(per_series_noise, key=lambda k: per_series_noise[k])
        noise_report["cases"][case_name] = {
            "n_particles": n_part,
            "total_steps": n_steps,
            "wall_a_s": res_a.wall_seconds,
            "wall_b_s": res_b.wall_seconds,
            "dE_Wwave_a": float(res_a.summary["rel_energy_err_all_Wwave"]),
            "dE_Wwave_b": float(res_b.summary["rel_energy_err_all_Wwave"]),
            "noise": per_series_noise,
            "worst_noise_series": worst_key,
            "worst_noise_value": per_series_noise[worst_key],
        }
        print(
            f"  {case_name}: wall=({res_a.wall_seconds:.3f}s, {res_b.wall_seconds:.3f}s) | "
            f"worst run-to-run noise: {worst_key} = {per_series_noise[worst_key]:.3e}",
            flush=True,
        )

    out_json = baseline_dir / "noise.json"
    out_json.write_text(json.dumps(noise_report, indent=2), encoding="utf-8")
    print(f"[baseline] Saved baselines and noise report -> {out_json}", flush=True)


def cmd_check(ctx: dict[str, Any], baseline_dir: Path, device: str, fast_launch: str) -> int:
    noise_path = baseline_dir / "noise.json"
    if not noise_path.exists():
        raise FileNotFoundError(f"Missing baseline noise file: {noise_path}")
    noise_report = json.loads(noise_path.read_text(encoding="utf-8"))
    run_warmup(ctx, device, fast_launch)

    all_passed = True
    check_report: dict[str, Any] = {"device": device, "fast_launch": fast_launch, "cases": {}}
    for case_name in ("R2_n7_sig40_short", "R2_n7_multimode6_short"):
        specs, cfg, om_p, _, _ = make_case(ctx, case_name, device=device, fast_launch=fast_launch)
        res_new = run_pic1d3v(specs, cfg, omega_p_ref=om_p)
        ser_new = extract_series(res_new)

        base_npz = np.load(baseline_dir / f"{case_name}_a.npz")
        noise_map = noise_report["cases"][case_name]["noise"]

        per_series: dict[str, dict[str, Any]] = {}
        worst_err_key = ""
        worst_err_val = -1.0
        worst_ratio_key = ""
        worst_ratio_val = -1.0
        case_pass = True

        for key, arr_new in ser_new.items():
            arr_old = base_npz[key]
            err = rel_max_diff(arr_old, arr_new)
            nf = float(noise_map[key])
            tol = max(10.0 * nf, 1e-10)
            ok = err <= tol
            if not ok:
                case_pass = False
                all_passed = False
            ratio = err / tol if tol > 0.0 else float("inf")
            per_series[key] = {
                "noise": nf,
                "tol": tol,
                "err": err,
                "err_over_tol": ratio,
                "pass": ok,
            }
            if err > worst_err_val:
                worst_err_val = err
                worst_err_key = key
            if ratio > worst_ratio_val:
                worst_ratio_val = ratio
                worst_ratio_key = key

        check_report["cases"][case_name] = {
            "wall_s": res_new.wall_seconds,
            "pass": case_pass,
            "worst_err_series": worst_err_key,
            "worst_err_value": worst_err_val,
            "worst_err_noise": float(noise_map[worst_err_key]),
            "worst_err_tol": max(10.0 * float(noise_map[worst_err_key]), 1e-10),
            "worst_ratio_series": worst_ratio_key,
            "worst_ratio_value": worst_ratio_val,
            "worst_ratio_err": per_series[worst_ratio_key]["err"],
            "worst_ratio_noise": per_series[worst_ratio_key]["noise"],
            "worst_ratio_tol": per_series[worst_ratio_key]["tol"],
            "per_series": per_series,
        }
        status = "PASS" if case_pass else "FAIL"
        print(
            f"[check] {case_name}: {status} (wall={res_new.wall_seconds:.3f}s) | "
            f"worst err: {worst_err_key}={worst_err_val:.3e} (noise={noise_map[worst_err_key]:.3e}, "
            f"tol={max(10.0 * noise_map[worst_err_key], 1e-10):.3e}) | "
            f"worst err/tol: {worst_ratio_key}={worst_ratio_val:.3f}x "
            f"(err={per_series[worst_ratio_key]['err']:.3e}, noise={per_series[worst_ratio_key]['noise']:.3e})",
            flush=True,
        )

    out_path = baseline_dir / f"check_{fast_launch}.json"
    out_path.write_text(json.dumps(check_report, indent=2), encoding="utf-8")
    return 0 if all_passed else 1


def cmd_bench(
    ctx: dict[str, Any],
    baseline_dir: Path,
    device: str,
    fast_launch: str,
    repeats: int,
    tag: str,
    cases: list[str],
) -> None:
    baseline_dir.mkdir(parents=True, exist_ok=True)
    run_warmup(ctx, device, fast_launch)

    report: dict[str, Any] = {
        "tag": tag,
        "device": device,
        "fast_launch": fast_launch,
        "repeats": repeats,
        "cases": {},
    }
    for case_name in cases:
        specs, cfg, om_p, n_part, total_steps = make_case(ctx, case_name, device=device, fast_launch=fast_launch)
        walls: list[float] = []
        dE_Wwaves: list[float] = []
        dE_E0s: list[float] = []
        for r in range(repeats):
            res = run_pic1d3v(specs, cfg, omega_p_ref=om_p)
            walls.append(float(res.wall_seconds))
            dE_Wwaves.append(float(res.summary["rel_energy_err_all_Wwave"]))
            dE_E0s.append(float(res.summary["rel_energy_err_E0"]))
            print(
                f"  [{tag}] {case_name} rep {r + 1}/{repeats}: wall={res.wall_seconds:.4f}s | "
                f"dE/Wwave={res.summary['rel_energy_err_all_Wwave']:.3e} | "
                f"dE/E0={res.summary['rel_energy_err_E0']:.3e}",
                flush=True,
            )

        best_s = min(walls)
        ms_per_step = (best_s / float(total_steps)) * 1e3
        ns_per_part_step = (best_s / (float(total_steps) * float(n_part))) * 1e9
        report["cases"][case_name] = {
            "n_particles": n_part,
            "total_steps": total_steps,
            "walls_s": walls,
            "min_s": best_s,
            "max_s": max(walls),
            "spread_s": max(walls) - best_s,
            "ms_per_step": ms_per_step,
            "ns_per_particle_step": ns_per_part_step,
            "dE_Wwave_runs": dE_Wwaves,
            "dE_E0_runs": dE_E0s,
        }
        print(
            f"[bench:{tag}] {case_name}: min={best_s:.4f}s (all={[round(w, 4) for w in walls]}, "
            f"spread={max(walls) - best_s:.4f}s) | {ms_per_step:.4f} ms/step | "
            f"{ns_per_part_step:.4f} ns/particle-step | dE/Wwave={dE_Wwaves[0]:.3e}",
            flush=True,
        )

    out_path = baseline_dir / f"bench_{tag}.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"[bench:{tag}] Saved -> {out_path}", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Benchmark and regression harness for opentrap.pic1d3v")
    parser.add_argument("--mode", choices=("baseline", "check", "bench"), required=True)
    parser.add_argument("--baseline-dir", type=Path, default=DEFAULT_BASELINE_DIR)
    parser.add_argument("--device", type=str, default=None)
    parser.add_argument("--fast-launch", choices=("default", "on", "off"), default="default")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--tag", type=str, default="run")
    parser.add_argument(
        "--cases",
        nargs="+",
        default=["R2_n7_sig40_full", "1M_10k_6mode"],
        help="Cases to run in --mode bench",
    )
    args = parser.parse_args()

    device = args.device if args.device is not None else default_device()
    ctx = build_r2_n7_context()

    if args.mode == "baseline":
        cmd_baseline(ctx, args.baseline_dir, device, args.fast_launch)
        return 0
    if args.mode == "check":
        return cmd_check(ctx, args.baseline_dir, device, args.fast_launch)
    if args.mode == "bench":
        cmd_bench(ctx, args.baseline_dir, device, args.fast_launch, args.repeats, args.tag, args.cases)
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
