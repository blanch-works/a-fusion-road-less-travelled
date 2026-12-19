"""Resonance finder, retuning, and Stage-1 Gate G4 burn-window parameter scans."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Literal, Sequence
import numpy as np

from .disp_es import DispersionSpecies, ElectrostaticDispersion, ElectronLandauMode, RootResult
from .dist import BirthSpectrumKind, ColdRingDistribution, GyrotropicGrid, SeparableGaussianRing
from .falpha_semi import BackgroundCollisionalSpecies, solve_mirror_falpha
from .species import C_LIGHT, MassMode, check_quasineutrality, make_species

G4Verdict = Literal["GO-P", "GO-B", "PIVOT"]
CoherentModeTag = Literal["PROTON-COHERENT", "BORON-COHERENT", "HIGH-ELECTRON", "NO-GROWTH"]


def ochs_merit_proxy(f_B: float, f_e: float, f_field: float = 0.0) -> float:
    """Ochs (2022) reduced-model merit proxy ``M = 1 - 0.46 f_B - 5.8 f_e - f_field`` (Hook §1.7 / G4).

    Clamps inputs at 0 from below so negative reactive coherent shares can NEVER artificially
    inflate merit. Raw signed coherent shares are still logged separately.
    """
    fb = max(0.0, float(f_B))
    fe = max(0.0, float(f_e))
    ff = max(0.0, float(f_field))
    return 1.0 - 0.46 * fb - 5.8 * fe - ff


def coherent_species_shares(root: RootResult, alpha_name: str = "alpha") -> dict[str, float]:
    """Extract normalized coherent power shares ``(f_p, f_B, f_e, f_field)`` from an unstable root.

    Normalized to ``L_alpha = -P_alpha > 0`` (Qin & Fisch Eq. 37):
        ``f_s = P_s / (-P_alpha)`` so ``f_p + f_B + f_e + f_field = 1``.
    """
    p0_map = root.power_ratio_P0
    if alpha_name not in p0_map or p0_map[alpha_name] >= 0.0:
        return {"f_p": 0.0, "f_B": 0.0, "f_e": 0.0, "f_field": 0.0, "M_proxy": -999.0}
    L_alpha = -p0_map[alpha_name]
    f_p = p0_map.get("p", 0.0) / L_alpha
    f_B = p0_map.get("B11", 0.0) / L_alpha
    f_e = p0_map.get("e", 0.0) / L_alpha
    f_field = 1.0 / L_alpha
    return {
        "f_p": float(f_p),
        "f_B": float(f_B),
        "f_e": float(f_e),
        "f_field": float(f_field),
        "M_proxy": float(ochs_merit_proxy(f_B, f_e, f_field)),
    }


def classify_coherent_mode(gamma_over_Om_p: float, shares: dict[str, float]) -> CoherentModeTag:
    """Classify local linear mode's coherent partition (diagnostic ONLY — not full Gate G4!)."""
    if gamma_over_Om_p <= 1e-6:
        return "NO-GROWTH"
    if shares["f_e"] >= 0.05:
        return "HIGH-ELECTRON"
    if shares["f_p"] >= 0.50:
        return "PROTON-COHERENT"
    if shares["M_proxy"] >= 0.50:
        return "BORON-COHERENT"
    return "NO-GROWTH"


def evaluate_g4_gate(
    *,
    gamma_over_Om_p: float,
    shares: dict[str, float],
    survives_axial_convective: bool,
    max_f_e_kpar_sweep: float,
    has_accessible_damping_layer: bool,
    n5_extraction_bound: float,
    min_extraction: float = 0.05,
) -> G4Verdict:
    """Composite Stage-1 Gate G4 verdict requiring ALL Council-mandated survival checks.

    Never awards ``GO-P`` or ``GO-B`` from coherent power alone: requires converged N-2b
    axial survival, N-13 subluminal electron share < 5%, N-7 accessible damping layer,
    and non-trivial N-5 extraction ceiling.
    """
    if gamma_over_Om_p <= 1e-6:
        return "PIVOT"
    if not survives_axial_convective:
        return "PIVOT"
    if not has_accessible_damping_layer:
        return "PIVOT"
    if n5_extraction_bound < min_extraction:
        return "PIVOT"
    if max(shares["f_e"], max_f_e_kpar_sweep) >= 0.05:
        return "PIVOT"
    if shares["f_p"] >= 0.50:
        return "GO-P"
    if shares["M_proxy"] >= 0.50:
        return "GO-B"
    return "PIVOT"


# Backwards-compatible alias for mode-diagnostic labeling
classify_g4_mode = classify_coherent_mode


@dataclass
class ScanCandidate:
    """Best unstable mode found at a given ``(n_B/n_p, T_B/T_p, T_e/T_p, harmonic n, k_par)``."""

    nB_over_np: float
    TB_over_Tp: float
    Te_over_Tp: float
    harmonic_n: int
    k_par: float
    k_perp_best: float
    k_perp_rho_p: float
    omega_over_Om_p: complex
    gamma_over_Om_p: float
    f_p: float
    f_B: float
    f_e: float
    M_proxy: float
    verdict: G4Verdict
    rel_residual: float
    closure_rel_error: float
    superluminal: bool


def build_pb11_reactor_entries(
    *,
    n_i_total: float = 1.0e20,
    nB_over_np: float = 0.176,
    n_alpha_over_ni: float = 0.02,
    T_p_eV: float = 300e3,
    TB_over_Tp: float = 1.0,
    Te_over_Tp: float = 0.5,
    B0: float = 10.0,
    mass_mode: MassMode = "real",
    alpha_model: Literal["gaussian_ring", "mirror_falpha", "cold_ring"] = "gaussian_ring",
    birth_kind: BirthSpectrumKind = "delta_2p9",
    mirror_R: float = 5.0,
    perp_spread: float = 0.25,
    par_spread: float = 0.50,
    L_B_grad: float | None = None,
) -> list[DispersionSpecies]:
    """Construct a quasineutral ``p + B11 + e + alpha`` reactor plasma at ``n_i = n_p + n_B``."""
    n_p = n_i_total / (1.0 + nB_over_np)
    n_B = n_p * nB_over_np
    n_a = n_alpha_over_ni * n_i_total
    n_e = n_p + 5.0 * n_B + 2.0 * n_a

    sp_p = make_species("p", n_p, T_eV=T_p_eV, mass_mode=mass_mode)
    sp_B = make_species("B11", n_B, T_eV=TB_over_Tp * T_p_eV, mass_mode=mass_mode)
    sp_e = make_species("e", n_e, T_eV=Te_over_Tp * T_p_eV, mass_mode=mass_mode)
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode=mass_mode, role="energetic")

    species_list = [sp_p, sp_e, sp_a]
    if n_B > 0.0:
        species_list.insert(1, sp_B)
    check_quasineutrality(species_list)

    if alpha_model == "cold_ring":
        dist_a = ColdRingDistribution.from_energy_eV(2.9e6, sp_a.mass)
    elif alpha_model == "gaussian_ring":
        dist_a = SeparableGaussianRing.from_energy_and_spreads(
            2.9e6, sp_a.mass, perp_frac=perp_spread, par_frac=par_spread, n_perp=240
        )
    elif alpha_model == "mirror_falpha":
        bgs = [
            BackgroundCollisionalSpecies(sp_p, 25.15),
            BackgroundCollisionalSpecies(sp_e, 23.45),
        ]
        if n_B > 0.0:
            bgs.insert(1, BackgroundCollisionalSpecies(sp_B, 24.53))
        res_fa = solve_mirror_falpha(
            mirror_R,
            sp_a,
            2.9e6,
            bgs,
            birth_kind=birth_kind,
            n_modes=6,
            n_x=180,
            n_mu=101,
        )
        dist_a = res_fa.to_gyrotropic_grid(n_perp=140, n_par=181)
    else:
        raise ValueError(f"Unknown alpha_model {alpha_model!r}")

    entries = [DispersionSpecies(sp_p)]
    if n_B > 0.0:
        entries.append(DispersionSpecies(sp_B))
    entries.append(DispersionSpecies(sp_e))
    entries.append(DispersionSpecies(sp_a, dist=dist_a, L_B_grad=L_B_grad))
    return entries


def find_best_unstable_root_near_harmonic(
    disp: ElectrostaticDispersion,
    harmonic_n: int,
    k_par: float,
    *,
    k_perp_rho_p_range: tuple[float, float] = (1.5, 22.0),
    n_k_scan: int = 80,
    gamma_seed_fracs: Sequence[float] = (0.002, 0.015),
) -> RootResult | None:
    """Find thermal IBW crossings near ``omega = n * Omega_alpha`` and solve for the fastest growing mode."""
    sp_p = next(e.species for e in disp.entries if e.species.name == "p")
    sp_a = next(e.species for e in disp.entries if e.species.name == "alpha")
    Om_p = sp_p.omega_c(disp.B0)
    Om_a = sp_a.omega_c(disp.B0)
    rho_p = sp_p.rho_t(disp.B0)

    omega_target = harmonic_n * Om_a
    k_min = k_perp_rho_p_range[0] / rho_p
    k_max = k_perp_rho_p_range[1] / rho_p

    # Step 1: locate all thermal IBW crossings k* where Re D_thermal(omega_target, k*, k_par) = 0
    k_stars = disp.find_thermal_ibw_k_star(omega_target, k_min, k_max, k_par=k_par, n_scan=n_k_scan)

    # Also build a coarse fallback grid around k_stars (and across the scan band if broad spread shifts k*)
    k_candidates: list[float] = []
    for ks in k_stars:
        k_candidates.extend([ks * f for f in (0.97, 1.0, 1.03)])
    if not k_candidates:
        # Fallback coarse k_perp sweep (e.g. near near-degenerate even harmonics)
        k_candidates.extend(np.linspace(k_min, k_max, 14).tolist())

    best_root: RootResult | None = None
    best_gamma = 0.0

    for k_perp in k_candidates:
        if k_perp <= 0.0:
            continue
        for gfrac in gamma_seed_fracs:
            guess = complex(omega_target, gfrac * Om_p)
            res = disp.solve_root(guess, k_perp, k_par, rel_tol=1e-11, max_iter=50)
            if not res.converged:
                continue
            if res.rel_residual > 1e-10 or res.closure_rel_error > 1e-9:
                continue
            if res.omega.imag <= best_gamma:
                continue
            if abs(res.omega.real - omega_target) > 0.45 * Om_a:
                continue
            if res.omega.real <= 0.0:
                continue
            best_gamma = res.omega.imag
            best_root = res

    # Local k_perp refinement around best_root to capture the true peak growth rate
    if best_root is not None:
        k_center = best_root.k_perp
        for dk_fac in (0.97, 0.985, 0.995, 1.005, 1.015, 1.03):
            k_try = k_center * dk_fac
            res = disp.solve_root(best_root.omega, k_try, k_par, rel_tol=1e-12, max_iter=60)
            if (
                res.converged
                and res.rel_residual < 1e-10
                and res.closure_rel_error < 1e-9
                and res.omega.imag > best_gamma
                and abs(res.omega.real - omega_target) <= 0.45 * Om_a
            ):
                best_gamma = res.omega.imag
                best_root = res

    return best_root


def sweep_kpar_electron_hazard(
    disp: ElectrostaticDispersion,
    harmonic_n: int,
    L_mirror: float = 5.0,
    *,
    k_perp_hint: float | None = None,
    n_kpar: int = 18,
    max_kpar_over_w_over_c: float = 3.2,
) -> dict[str, object]:
    """Sweep ``k_par`` from ``pi / L`` up to ``>= 3 omega / c`` (Check N-13).

    Explicitly reports the maximum electron share ``f_e_max`` and the ``k_par`` at which
    it peaks, alongside whether each point is superluminal (``Re(omega)/k_par >= c``).
    """
    sp_p = next(e.species for e in disp.entries if e.species.name == "p")
    sp_a = next(e.species for e in disp.entries if e.species.name == "alpha")
    Om_p = sp_p.omega_c(disp.B0)
    Om_a = sp_a.omega_c(disp.B0)
    omega_target = harmonic_n * Om_a
    w_over_c = omega_target / C_LIGHT

    k_par_min = math.pi / L_mirror
    k_par_max = max(max_kpar_over_w_over_c * w_over_c, k_par_min * 4.0)
    # Build dense grid spanning superluminal (pi/L .. 0.95 w/c) and subluminal (1.02 w/c .. 3.2 w/c)
    k_pars = np.unique(
        np.concatenate(
            [
                np.geomspace(k_par_min, 0.95 * w_over_c, max(4, n_kpar // 3)),
                np.linspace(1.02 * w_over_c, k_par_max, max(8, 2 * n_kpar // 3)),
            ]
        )
    )

    records: list[dict[str, float | bool]] = []
    max_fe = 0.0
    kpar_at_max_fe = 0.0
    max_gamma_over_Omp = 0.0
    best_superluminal_root: RootResult | None = None
    best_subluminal_root: RootResult | None = None

    def _is_valid_harmonic_root(r: RootResult) -> bool:
        return (
            r.converged
            and r.omega.imag > 0.0
            and r.omega.real > 0.0
            and r.rel_residual < 1e-10
            and r.closure_rel_error < 1e-9
            and abs(r.omega.real - omega_target) <= 0.45 * Om_a
        )

    last_root: RootResult | None = None
    for kp in k_pars:
        kp_f = float(kp)
        root: RootResult | None = None
        if last_root is not None:
            r_cont = disp.solve_root(last_root.omega, last_root.k_perp, kp_f, rel_tol=1e-11, max_iter=60)
            if _is_valid_harmonic_root(r_cont):
                root = r_cont
        if root is None:
            if k_perp_hint is not None:
                for gfrac in (0.002, 0.01):
                    r_h = disp.solve_root(complex(omega_target, gfrac * Om_p), k_perp_hint, kp_f, rel_tol=1e-11)
                    if _is_valid_harmonic_root(r_h):
                        root = r_h
                        break
            if root is None:
                root = find_best_unstable_root_near_harmonic(disp, harmonic_n, kp_f, n_k_scan=50)

        if root is None or root.omega.imag <= 0.0:
            records.append(
                {
                    "k_par": kp_f,
                    "k_par_over_w_c": kp_f / w_over_c,
                    "superluminal": (omega_target / kp_f) >= C_LIGHT,
                    "gamma_over_Om_p": 0.0,
                    "f_p": 0.0,
                    "f_B": 0.0,
                    "f_e": 0.0,
                    "M_proxy": 0.0,
                }
            )
            continue

        last_root = root
        shares = coherent_species_shares(root)
        g_norm = root.omega.imag / Om_p
        is_sup = (root.omega.real / kp_f) >= C_LIGHT
        if shares["f_e"] > max_fe:
            max_fe = shares["f_e"]
            kpar_at_max_fe = kp_f
        if g_norm > max_gamma_over_Omp:
            max_gamma_over_Omp = g_norm
        if is_sup and (best_superluminal_root is None or root.omega.imag > best_superluminal_root.omega.imag):
            best_superluminal_root = root
        if (not is_sup) and (best_subluminal_root is None or root.omega.imag > best_subluminal_root.omega.imag):
            best_subluminal_root = root

        records.append(
            {
                "k_par": kp_f,
                "k_par_over_w_c": kp_f / w_over_c,
                "superluminal": is_sup,
                "gamma_over_Om_p": g_norm,
                "f_p": shares["f_p"],
                "f_B": shares["f_B"],
                "f_e": shares["f_e"],
                "M_proxy": shares["M_proxy"],
            }
        )

    return {
        "harmonic_n": harmonic_n,
        "omega_over_c": w_over_c,
        "records": records,
        "max_f_e": max_fe,
        "k_par_at_max_f_e": kpar_at_max_fe,
        "max_gamma_over_Om_p": max_gamma_over_Omp,
        "best_superluminal_root": best_superluminal_root,
        "best_subluminal_root": best_subluminal_root,
    }
