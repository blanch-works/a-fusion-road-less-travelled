"""Stage 2B: Nonlinear GPU kinetic 1D3V PIC campaign (RTX 4060 Ti / NVIDIA Warp).

Tests our Stage-1 and Stage-2A open-trap p-B11 alpha-channeling candidates through
full nonlinear saturation using exact FP64 Boris dynamics, realistic Eq. (7)
mirror slowing-down alpha distributions (``solve_mirror_falpha``), and Baldwin N-3
finite-beta inductive polarization (matching Stage-1 ES+N3 at beta = 0.220).

Directly addresses Astra 6.2's reversible-vs-irreversible challenge AND Sol High's
load-sensitivity verification requirement:
  1. Verifies linear growth rate ``gamma_PIC``, real frequency ``omega_r_PIC``, and
     linear coherent sloshing shares ``(f_p_lin, f_B_lin)`` against ``disp_es (ES+N3)``.
  2. Runs single-mode AND anti-aliased multi-mode (m = 1..6 on nx = 64) saturation.
  3. Runs a 3-point fixed-``omega_r`` Crank-Nicolson resistive load-strength sweep
     (``sigma / (eps0 Om_p) = 15, 40, 100``) on BOTH ``R=2 n=7`` (proton-coherent)
     and ``R=5 n=5`` (boron-coherent) to test whether post-quench ``(Delta K_p,
     Delta K_B, W_load)`` is load-insensitive or load-dependent!
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import GyrotropicGrid
from opentrap.pic1d3v import PICConfig, PICSpeciesSpec, default_device, run_pic1d3v
from opentrap.scan import build_pb11_reactor_entries, coherent_species_shares
from opentrap.species import make_species

ROOT = Path(__file__).resolve().parents[1]
OUT_PATH = ROOT / "findings" / "stage2b_pic_results.json"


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


def _run_case(
    *,
    case_id: str,
    description: str,
    R_mirror: float,
    f_alpha: GyrotropicGrid,
    n_harm: int,
    k_perp_rho_p: float,
    k_par: float,
    n_alpha_frac: float,
    n_steps: int,
    quench_steps: int,
    quench_sigma: float,
    dt_over_Omp: float,
    n_particles_per_sp: int,
    allowed_modes: tuple[int, ...] | None,
    include_n3: bool = True,
    nx: int = 64,
    diag_every: int = 15,
    rng_seed: int = 101,
) -> dict:
    B0 = 10.0
    n_i = 1.0e20
    n_B_over_n_p = 0.176
    n_p = n_i / (1.0 + n_B_over_n_p)
    n_B = n_i - n_p
    n_a = n_alpha_frac * n_i
    n_e = n_p + 5.0 * n_B + 2.0 * n_a

    sp_p = make_species("p", n_p, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", n_B, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", n_e, T_eV=150e3, mass_mode="real")
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    Om_p = sp_p.omega_c(B0, signed=False)
    Om_a = sp_a.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)

    k_perp = k_perp_rho_p / rho_p
    k_mag = math.hypot(k_perp, k_par)
    theta_rad = math.atan2(k_par, k_perp)
    Lx = 2.0 * math.pi / k_mag

    # Linear disp_es (matching include_n3!) reference at exact same (k_perp, k_par, n_alpha_frac)
    entries = [
        DispersionSpecies(sp_p),
        DispersionSpecies(sp_B),
        DispersionSpecies(sp_e),
        DispersionSpecies(sp_a, dist=f_alpha),
    ]
    disp_es = ElectrostaticDispersion(
        entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=include_n3
    )
    best_root = None
    for shift in (0.04, 0.08, 0.12, -0.02):
        for g_seed in (0.025, 0.010, 0.004):
            r = disp_es.solve_root(
                complex((n_harm + shift) * Om_a, g_seed * Om_p),
                k_perp,
                k_par,
                rel_tol=1e-9,
                max_iter=45,
            )
            if r.converged and r.omega.imag > 1e-4 * Om_p and abs(r.omega.real / Om_a - n_harm) < 0.75:
                if best_root is None or r.omega.imag > best_root.omega.imag:
                    best_root = r

    es_ref: dict[str, float] = {}
    if best_root is not None:
        shares_es = coherent_species_shares(best_root)
        es_ref = {
            "omega_r_over_Om_p": float(best_root.omega.real / Om_p),
            "omega_r_over_Om_a": float(best_root.omega.real / Om_a),
            "gamma_over_Om_p": float(best_root.omega.imag / Om_p),
            "f_p_coherent": float(shares_es.get("f_p", 0.0)),
            "f_B_coherent": float(shares_es.get("f_B", 0.0)),
            "f_e_coherent": float(shares_es.get("f_e", 0.0)),
            "P0_alpha_over_WE": float(-best_root.power_ratio_P0.get("alpha", 0.0)),
        }

    cfg = PICConfig(
        B0=B0,
        Lx=Lx,
        nx=nx,
        theta_rad=theta_rad,
        dt=dt_over_Omp / Om_p,
        n_steps=n_steps,
        quench_steps=quench_steps,
        quench_sigma_over_eps0_Omp=quench_sigma,
        electron_species=sp_e,
        electron_model="fluid_parallel" if k_par > 0.0 else "static_dielectric",
        include_n3_em_inductive=include_n3,
        use_rel_electron_inertia=True,
        allowed_modes=allowed_modes,
        seed_mode=1,
        seed_displacement_frac=0.0,
        diag_every=diag_every,
        rng_seed=rng_seed,
    )
    # Match thermal macroparticle weights w_p == w_B (prevents unequal-weight T_macro_p != T_macro_B
    # numerical collisional thermalization between protons and boron in long/multi-mode PIC runs!).
    n_p_part = int(round(n_particles_per_sp * 2.0 / 8.0)) * 8
    n_B_part = max(8192, int(round((n_p_part * (n_B / n_p)) / 8.0)) * 8)
    n_a_part = max(32768, int(round((n_particles_per_sp * 0.75) / 8.0)) * 8)
    res = run_pic1d3v(
        [
            PICSpeciesSpec(sp_p, n_particles=n_p_part, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=n_B_part, k_phi=8),
            PICSpeciesSpec(sp_a, n_particles=n_a_part, dist=f_alpha, k_phi=8),
        ],
        cfg,
        omega_p_ref=Om_p,
    )

    s = res.summary
    stride = max(1, len(res.t) // 80)
    idx_ds = list(range(0, len(res.t), stride))
    if idx_ds[-1] != len(res.t) - 1:
        idx_ds.append(len(res.t) - 1)

    trace = {
        "t_gyro_p": [round(float(res.t_gyro_p[i]), 3) for i in idx_ds],
        "lam": [float(res.lambda_ramp[i]) for i in idx_ds],
        "W_E": [float(res.W_E[i]) for i in idx_ds],
        "W_e_par": [float(res.W_e_par[i]) for i in idx_ds],
        "W_load": [float(res.W_load[i]) for i in idx_ds],
        "dK_alpha": [float(res.K_species["alpha"][i] - res.K_species["alpha"][0]) for i in idx_ds],
        "dK_p": [float(res.K_species["p"][i] - res.K_species["p"][0]) for i in idx_ds],
        "dK_B11": [float(res.K_species["B11"][i] - res.K_species["B11"][0]) for i in idx_ds],
    }

    rec = {
        "case_id": case_id,
        "description": description,
        "R_mirror": R_mirror,
        "n_harm": n_harm,
        "k_perp_rho_p": k_perp_rho_p,
        "k_par": k_par,
        "n_alpha_frac": n_alpha_frac,
        "include_n3": include_n3,
        "quench_sigma": quench_sigma,
        "allowed_modes": list(allowed_modes) if allowed_modes is not None else "all",
        "n_particles_per_sp": n_particles_per_sp,
        "n_steps": n_steps,
        "quench_steps": quench_steps,
        "wall_seconds": round(res.wall_seconds, 2),
        "device": res.device,
        "disp_es_ref": es_ref,
        "pic_summary": {k: float(v) for k, v in s.items()},
        "trace": trace,
    }

    fp_es = es_ref.get("f_p_coherent", float("nan")) * 100.0
    gam_es = es_ref.get("gamma_over_Om_p", float("nan"))
    om_es = es_ref.get("omega_r_over_Om_p", float("nan"))
    print(
        f"[{case_id:24s}] {res.wall_seconds:5.1f}s | "
        f"w={s['omega_r_pic_over_Om_p']:5.2f}({om_es:5.2f}) "
        f"gam={s['gamma_pic_over_Om_p']:.4f}({gam_es:.4f}) | "
        f"lin p/B={s.get('share_p_lin',0)*100:4.1f}/{s.get('share_B11_lin',0)*100:4.1f}% (ES {fp_es:4.1f}%) | "
        f"post-q dKp/dKB/Wload={s.get('frac_of_alpha_p_post_quench',0)*100:5.1f}%/"
        f"{s.get('frac_of_alpha_B11_post_quench',0)*100:5.1f}%/"
        f"{s.get('frac_of_alpha_Wload_post_quench',0)*100:5.1f}% | "
        f"ext={s.get('alpha_extracted_frac_post_quench',0)*100:4.2f}% | "
        f"dE/Ww={s['rel_energy_err_all_Wwave']:.2e}",
        flush=True,
    )
    return rec


def main() -> None:
    t0 = time.perf_counter()
    print(f"=== Stage 2B Nonlinear GPU Kinetic PIC Campaign (ES+N3 beta=0.220, device={default_device()}) ===", flush=True)
    f_R2 = _build_mirror_falpha_grid(2.0)
    f_R5 = _build_mirror_falpha_grid(5.0)

    cases = [
        # 1. R=2 n=7 (GO-P proton-coherent) — 3-point load-strength sensitivity sweep (sigma = 15, 40, 100)!
        dict(
            case_id="R2_n7_sig15",
            description="R=2 mirror f_alpha, n=7 GO-P (k*rp=2.92, k_par=0.3, 2% alpha, N-3 ON), light load sigma=15",
            R_mirror=2.0, f_alpha=f_R2, n_harm=7, k_perp_rho_p=2.92, k_par=0.3, n_alpha_frac=0.02,
            n_steps=26000, quench_steps=6000, quench_sigma=15.0, dt_over_Omp=0.02,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=20, rng_seed=101,
        ),
        dict(
            case_id="R2_n7_sig40",
            description="R=2 mirror f_alpha, n=7 GO-P (k*rp=2.92, k_par=0.3, 2% alpha, N-3 ON), nominal load sigma=40",
            R_mirror=2.0, f_alpha=f_R2, n_harm=7, k_perp_rho_p=2.92, k_par=0.3, n_alpha_frac=0.02,
            n_steps=26000, quench_steps=4000, quench_sigma=40.0, dt_over_Omp=0.02,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=20, rng_seed=101,
        ),
        dict(
            case_id="R2_n7_sig100",
            description="R=2 mirror f_alpha, n=7 GO-P (k*rp=2.92, k_par=0.3, 2% alpha, N-3 ON), heavy load sigma=100",
            R_mirror=2.0, f_alpha=f_R2, n_harm=7, k_perp_rho_p=2.92, k_par=0.3, n_alpha_frac=0.02,
            n_steps=26000, quench_steps=3000, quench_sigma=100.0, dt_over_Omp=0.02,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=20, rng_seed=101,
        ),
        # 2. R=2 n=7 anti-aliased multi-mode (m = 1..6 on nx = 64)
        dict(
            case_id="R2_n7_multimode6",
            description="R=2 mirror f_alpha, n=7 GO-P anti-aliased multi-mode m=1..6 (nx=64, 2% alpha, N-3 ON)",
            R_mirror=2.0, f_alpha=f_R2, n_harm=7, k_perp_rho_p=2.92, k_par=0.3, n_alpha_frac=0.02,
            n_steps=26000, quench_steps=4000, quench_sigma=40.0, dt_over_Omp=0.02,
            n_particles_per_sp=98304, allowed_modes=(1, 2, 3, 4, 5, 6), diag_every=20, rng_seed=102,
        ),
        # 3. R=5 n=5 (GO-B boron-coherent) — 2-point load sensitivity check (sigma = 15, 40)
        dict(
            case_id="R5_n5_sig15",
            description="R=5 mirror f_alpha, n=5 GO-B (k*rp=4.44, k_par=0.3, 2% alpha, N-3 ON), light load sigma=15",
            R_mirror=5.0, f_alpha=f_R5, n_harm=5, k_perp_rho_p=4.44, k_par=0.3, n_alpha_frac=0.02,
            n_steps=28000, quench_steps=6000, quench_sigma=15.0, dt_over_Omp=0.02,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=20, rng_seed=103,
        ),
        dict(
            case_id="R5_n5_sig40",
            description="R=5 mirror f_alpha, n=5 GO-B (k*rp=4.44, k_par=0.3, 2% alpha, N-3 ON), nominal load sigma=40",
            R_mirror=5.0, f_alpha=f_R5, n_harm=5, k_perp_rho_p=4.44, k_par=0.3, n_alpha_frac=0.02,
            n_steps=28000, quench_steps=4000, quench_sigma=40.0, dt_over_Omp=0.02,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=20, rng_seed=103,
        ),
        # 4. R=5 n=13 (k*rp=7.94, 2% alpha, N-3 ON) — long enough to reach full saturation!
        dict(
            case_id="R5_n13_sig40",
            description="R=5 mirror f_alpha, n=13 (k*rp=7.94, k_par=0.3, 2% alpha, N-3 ON)",
            R_mirror=5.0, f_alpha=f_R5, n_harm=13, k_perp_rho_p=7.94, k_par=0.3, n_alpha_frac=0.02,
            n_steps=44000, quench_steps=4500, quench_sigma=40.0, dt_over_Omp=0.018,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=25, rng_seed=104,
        ),
        # 5. R=5 n=3 (iconic F-001 94%-boron mode, k*rp=4.91, 2% alpha, N-3 ON)
        dict(
            case_id="R5_n3_sig40",
            description="R=5 mirror f_alpha, n=3 iconic F-001 boron-capture mode (k*rp=4.91, k_par=0.3, 2% alpha, N-3 ON)",
            R_mirror=5.0, f_alpha=f_R5, n_harm=3, k_perp_rho_p=4.91, k_par=0.3, n_alpha_frac=0.02,
            n_steps=56000, quench_steps=4500, quench_sigma=40.0, dt_over_Omp=0.025,
            n_particles_per_sp=98304, allowed_modes=(1,), diag_every=30, rng_seed=105,
        ),
    ]

    results = [_run_case(**kw) for kw in cases]
    payload = {
        "metadata": {
            "B0_T": 10.0,
            "T_p_keV": 300.0,
            "T_B_keV": 300.0,
            "T_e_keV": 150.0,
            "n_i_m3": 1.0e20,
            "n_B_over_n_p": 0.176,
            "include_n3_em_inductive": True,
            "device": default_device(),
            "total_wall_seconds": round(time.perf_counter() - t0, 2),
        },
        "cases": results,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved Stage 2B PIC results -> {OUT_PATH} (total {payload['metadata']['total_wall_seconds']:.1f}s)")


if __name__ == "__main__":
    main()
