"""Stage 3A' prep checks 2 and 3: parallel group velocity (ES vs full EM) and axial eigenmodes.

Part A  For every published Stage 2A mode: how the local root moves with ``k_par`` and with field
        strength, in the electrostatic (ES+N3) and the full electromagnetic solver.  Tests the
        Council Round 4 statement that the electrostatic N-7 check overestimated the parallel
        group velocity by 7-19x.

Part B  Axially trapped eigenmodes in a parabolic mirror ``B = B0 (1 + z^2 / L^2)`` built from the
        full local EM root curve ``omega_0(k_par)`` (see ``opentrap.axial_eigen``): global growth
        rate, axial width, and the share of the alpha power that goes irreversibly to electrons
        through Landau damping of the ``|k_par| > omega / c`` part of the mode spectrum.

Usage:
    python scripts/run_stage3a_axial_modes.py [--targets-only] [--out findings/stage3a_axial_modes.json]
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from opentrap.axial_eigen import LocalBranch, solve_axial_modes, solve_local_root, trace_local_branch, with_field
from opentrap.disp_em import ElectromagneticDispersion
from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import SeparableGaussianRing
from opentrap.scan import build_pb11_reactor_entries
from opentrap.species import C_LIGHT

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = ROOT / "findings" / "stage2a_em_results.json"
B0 = 10.0
K_PAR_PUBLISHED = 0.3
TARGETS = (("mirror_R5_flat", 5), ("mirror_R2_flat", 7), ("mirror_R5_flat", 3))
LENGTHS = (5.0, 10.0, 20.0, 100.0)
B_VALID = 0.04   # axial box: b - 1 <= B_VALID, the range over which omega_loc is checked to be linear in b


def build_entries(case: str) -> list[DispersionSpecies]:
    if case == "ring_2p9_true":
        e_base = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="gaussian_ring")
        sp_a = e_base[-1].species
        dist = SeparableGaussianRing.from_energy_and_spreads(
            2.9e6, sp_a.mass, 0.25, 0.50, n_perp=200, match_mean_energy=True
        )
        return e_base[:-1] + [DispersionSpecies(sp_a, dist=dist)]
    mirror_R = 2.0 if "R2" in case else 5.0
    return build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=mirror_R
    )


def local_derivatives(disp, omega_seed: complex, k_perp: float, Om_p: float) -> dict | None:
    """Group velocity at the published ``k_par``, curvature of ``omega(k_par)`` and shift with field."""
    w0, ok = solve_local_root(disp, omega_seed, k_perp, K_PAR_PUBLISHED)
    if not ok:
        return None
    br = trace_local_branch(disp, w0, k_perp, K_PAR_PUBLISHED, k_par_max=1.0, n_k=20, b_stride=5, with_rates=False)
    if not br.converged.all():
        return None
    k = br.k_par
    j = int(np.argmin(np.abs(k - K_PAR_PUBLISHED)))
    # central difference straddling k_par = 0.3 (grid points 0.275 and 0.325)
    j_lo, j_hi = (j - 1, j) if k[j] > K_PAR_PUBLISHED else (j, j + 1)
    dw_dk = (br.omega[j_hi] - br.omega[j_lo]) / (k[j_hi] - k[j_lo])
    sel = k <= 0.5
    coef = np.polyfit(k[sel] ** 2, br.omega[sel], 1)       # omega = coef[1] + coef[0] k^2
    w_kk = 2.0 * coef[0]
    w_b = br.omega_b[j]
    return {
        "omega_over_Omp": [w0.real / Om_p, w0.imag / Om_p],
        "vg_par_m_per_s": float(dw_dk.real),
        "dgamma_dkpar_over_Omp_m": float(dw_dk.imag / Om_p),
        "omega_kk_over_Omp_m2": [float(w_kk.real / Om_p), float(w_kk.imag / Om_p)],
        "omega_b_over_Omp": [float(w_b.real / Om_p), float(w_b.imag / Om_p)],
        "omega_b_over_omega": float(w_b.real / w0.real),
    }


def linearity_check(disp, br: LocalBranch, k_perp: float, Om_p: float) -> dict:
    """Is the local root linear in b out to 2 * B_VALID?  Compares direct solves with omega_0 + omega_b (b - 1)."""
    out: dict = {}
    for k_target in (0.3, 3.0):
        j = int(np.argmin(np.abs(br.k_par - k_target)))
        w0, wb = complex(br.omega[j]), complex(br.omega_b[j])
        rows = []
        w_prev, b_prev = w0, 1.0
        for b in (1.01, 1.02, 1.04, 1.08):
            # walk out in b so the solver always starts next to the root
            for b_step in np.linspace(b_prev, b, 5)[1:]:
                w_prev, ok = solve_local_root(with_field(disp, disp.B0 * float(b_step)), w_prev + wb * (float(b_step) - b_prev), k_perp, float(br.k_par[j]))
                b_prev = float(b_step)
            lin = w0 + wb * (b - 1.0)
            rows.append({
                "b": b,
                "converged": bool(ok),
                "omega_re_dev_over_Omp": float((w_prev.real - lin.real) / Om_p),
                "gamma_over_Omp": float(w_prev.imag / Om_p),
                "gamma_linear_over_Omp": float(lin.imag / Om_p),
            })
        out[f"k_par_{k_target}"] = rows
    return out


def branch_summary(br: LocalBranch, Om_p: float, stride: int = 4) -> dict:
    sl = slice(0, None, stride)
    out = {
        "k_par": [round(float(x), 5) for x in br.k_par[sl]],
        "omega_re_over_Omp": [float(x) for x in br.omega.real[sl] / Om_p],
        "gamma_over_Omp": [float(x) for x in br.omega.imag[sl] / Om_p],
        "omega_b_re_over_Omp": [float(x) for x in br.omega_b.real[sl] / Om_p],
        "omega_b_im_over_Omp": [float(x) for x in br.omega_b.imag[sl] / Om_p],
        "n_not_converged": int(np.sum(~br.converged)),
        "k_par_first_not_converged": float(br.k_par[~br.converged][0]) if (~br.converged).any() else None,
    }
    for nm, r in br.rates.items():
        out[f"rate_{nm}_over_Omp"] = [float(x) for x in r[sl] / Om_p]
    for nm, r in br.rates_res.items():
        out[f"rate_res_{nm}_over_Omp"] = [float(x) for x in r[sl] / Om_p]
    if br.WB_over_WE is not None:
        out["WB_over_WE"] = [float(x) for x in br.WB_over_WE[sl]]
    return out


def mode_record(mode, Om_p: float) -> dict:
    drive = -mode.rates.get("alpha", 0.0)
    rec = {
        "omega_re_over_Omp": mode.omega.real / Om_p,
        "gamma_over_Omp": mode.omega.imag / Om_p,
        "parity": mode.parity,
        "mean_local_gamma_over_Omp": mode.mean_omega0.imag / Om_p,
        "field_term_gamma_over_Omp": mode.field_term.imag / Om_p,
        "rayleigh_residual": mode.rayleigh_residual,
        "edge_weight_k": mode.edge_weight_k,
        "edge_weight_z": mode.edge_weight_z,
        "k_rms": mode.k_rms,
        "sigma_z_m": mode.sigma_z,
        "frac_subluminal": mode.frac_subluminal,
        "rates_over_Omp": {nm: v / Om_p for nm, v in mode.rates.items()},
        "rates_res_over_Omp": {nm: v / Om_p for nm, v in mode.rates_res.items()},
    }
    if drive > 0.0:
        rec["share_of_alpha_power"] = {nm: v / drive for nm, v in mode.rates.items() if nm != "alpha"}
        rec["share_of_alpha_power"]["field"] = mode.mean_omega0.imag / drive
        rec["electron_irreversible_share"] = mode.rates_res.get("e", 0.0) / drive
        rec["ion_irreversible_share"] = (mode.rates_res.get("p", 0.0) + mode.rates_res.get("B11", 0.0)) / drive
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "findings" / "stage3a_axial_modes.json")
    ap.add_argument("--targets-only", action="store_true", help="Part B for the three Gate G6 target modes only")
    ap.add_argument("--k-par-max", type=float, default=40.0)
    ap.add_argument("--n-k", type=int, default=320)
    args = ap.parse_args()

    t0 = time.perf_counter()
    published = json.loads(PUBLISHED.read_text(encoding="utf-8"))
    part_a: list[dict] = []
    part_b: list[dict] = []

    for case, rows in published["cases"].items():
        entries = build_entries(case)
        sp_p = entries[0].species
        Om_p, rho_p = sp_p.omega_c(B0), sp_p.rho_t(B0)
        es = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
        em_j = ElectromagneticDispersion(entries, B0, electron_landau_mode="juttner_1d")

        print(f"\n=== {case}: Part A (local derivatives at k_par = {K_PAR_PUBLISHED} 1/m) ===", flush=True)
        print(f"{'n':>3} {'solver':>10} {'k*rho_p':>8} {'vg_par [m/s]':>13} {'w_kk/Om_p [m^2]':>24} {'w_b/w':>7}")
        for row in rows:
            n = row["harmonic_n"]
            rec: dict = {"case": case, "harmonic_n": n}
            em_blk = row.get("em") if row["em_found"] else None
            es_blk = row.get("es_n3")
            if es_blk is not None:
                kp = es_blk["k_perp_rho_p"] / rho_p
                seed = complex(es_blk["omega_re_over_Omp"], es_blk["gamma_over_Omp"]) * Om_p
                rec["es_own_kperp"] = {"k_perp_rho_p": es_blk["k_perp_rho_p"], **(local_derivatives(es, seed, kp, Om_p) or {})}
            if em_blk is not None:
                kp = em_blk["k_perp_rho_p"] / rho_p
                seed = complex(em_blk["omega_re_over_Omp"], em_blk["gamma_over_Omp"]) * Om_p
                rec["em"] = {"k_perp_rho_p": em_blk["k_perp_rho_p"], **(local_derivatives(em, seed, kp, Om_p) or {})}
                # Same k_perp in the electrostatic solver, seeded from the EM root.
                d_es = local_derivatives(es, seed, kp, Om_p)
                if d_es is not None and abs(d_es["omega_over_Omp"][0] - em_blk["omega_re_over_Omp"]) < 0.05:
                    rec["es_at_em_kperp"] = {"k_perp_rho_p": em_blk["k_perp_rho_p"], **d_es}
            part_a.append(rec)
            for tag in ("es_own_kperp", "es_at_em_kperp", "em"):
                blk = rec.get(tag)
                if blk and "vg_par_m_per_s" in blk:
                    wkk = blk["omega_kk_over_Omp_m2"]
                    print(
                        f"{n:3d} {tag[:10]:>10} {blk['k_perp_rho_p']:8.3f} {blk['vg_par_m_per_s']:13.3e} "
                        f"{wkk[0]:11.3e}{wkk[1]:+11.3e}j {blk['omega_b_over_omega']:7.3f}",
                        flush=True,
                    )

            # ---------------- Part B ----------------
            if em_blk is None or (args.targets_only and (case, n) not in TARGETS):
                continue
            is_target = (case, n) in TARGETS
            kp = em_blk["k_perp_rho_p"] / rho_p
            seed = complex(em_blk["omega_re_over_Omp"], em_blk["gamma_over_Omp"]) * Om_p
            variants = [("cutoff_c", em, 0.0)]
            if is_target:
                variants += [("juttner_1d", em_j, 0.0), ("cutoff_c", em, 0.5)]
            for model, disp, kexp in variants:
                t1 = time.perf_counter()
                w_seed, ok = solve_local_root(disp, seed, kp, K_PAR_PUBLISHED)
                if not ok:
                    print(f"  [B] {case} n={n} {model}: seed root not converged, skipped", flush=True)
                    continue
                br = trace_local_branch(
                    disp, w_seed, kp, K_PAR_PUBLISHED, k_par_max=args.k_par_max, n_k=args.n_k, kperp_exponent=kexp
                )
                rec_b: dict = {
                    "case": case,
                    "harmonic_n": n,
                    "electron_model": model,
                    "kperp_exponent": kexp,
                    "k_perp_rho_p": em_blk["k_perp_rho_p"],
                    "k_par_light_line": float(w_seed.real / C_LIGHT),
                    "gamma_local_max_over_Omp": float(np.max(br.omega.imag) / Om_p),
                    "k_par_at_gamma_max": float(br.k_par[int(np.argmax(br.omega.imag))]),
                    "branch": branch_summary(br, Om_p),
                    "modes_by_L": {},
                    "trace_seconds": round(time.perf_counter() - t1, 1),
                }
                rec_b["linearity_in_b"] = linearity_check(disp, br, kp, Om_p) if is_target and kexp == 0.0 else None
                for L in LENGTHS:
                    k_max = min(args.k_par_max, 40.0 if L <= 20.0 else 12.0)
                    modes = solve_axial_modes(br, L, b_valid=B_VALID, k_max=k_max, n_keep=3)
                    rec_b["modes_by_L"][str(L)] = [mode_record(m, Om_p) for m in modes]
                    if not modes:
                        print(f"  [B] {case} n={n} {model} kexp={kexp} L={L}: no acceptable mode", flush=True)
                        continue
                    m = modes[0]
                    mr = rec_b["modes_by_L"][str(L)][0]
                    # Sensitivity of the leading mode to the two modelling choices.
                    alt = {
                        "ordering_zfz": solve_axial_modes(br, L, b_valid=B_VALID, k_max=k_max, ordering="zfz", n_keep=1),
                        "b_valid_x2": solve_axial_modes(br, L, b_valid=2.0 * B_VALID, k_max=k_max, n_keep=1),
                    }
                    mr["sensitivity_gamma_over_Omp"] = {
                        key: (ms[0].omega.imag / Om_p if ms else None) for key, ms in alt.items()
                    }
                    sens = [v for v in mr["sensitivity_gamma_over_Omp"].values() if v is not None]
                    spread = max([abs(v - mr["gamma_over_Omp"]) for v in sens] + [0.0])
                    print(
                        f"  [B] {case} n={n} {model:10s} kexp={kexp:.1f} L={L:5.0f} m: "
                        f"gamma={mr['gamma_over_Omp']:9.2e} +/-{spread:.0e} (local max {rec_b['gamma_local_max_over_Omp']:.2e}) "
                        f"{m.parity:4s} sigma_z={m.sigma_z:6.3f} m k_rms={m.k_rms:5.2f} "
                        f"sublum={100*m.frac_subluminal:5.1f}% e_irr={100*mr.get('electron_irreversible_share', float('nan')):6.2f}% "
                        f"edge k/z={m.edge_weight_k:.0e}/{m.edge_weight_z:.0e}",
                        flush=True,
                    )
                part_b.append(rec_b)

    payload = {
        "elapsed_s": round(time.perf_counter() - t0, 1),
        "k_par_published": K_PAR_PUBLISHED,
        "grid": {"k_par_max": args.k_par_max, "n_k": args.n_k},
        "lengths_m": list(LENGTHS),
        "part_a_local_derivatives": part_a,
        "part_b_axial_modes": part_b,
    }
    args.out.write_text(json.dumps(payload, indent=1), encoding="utf-8", newline="\n")
    print(f"\nSaved {args.out} in {payload['elapsed_s']} s")


if __name__ == "__main__":
    main()
