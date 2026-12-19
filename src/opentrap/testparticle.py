"""Noise-free prescribed-wave test-particle solver for open-trap cyclotron heating (Task S3).

Implements non-relativistic, FP64, pure-NumPy Boris test-particle integration with
quiet-start velocity/phase sampling in two geometries:

- **Part A (uniform magnetic field):** ``B = b * B0 * z_hat``, electrostatic wave
  ``phi = (E0 / k_perp) * A(t) * cos(k_perp * x + k_par * z - omega * t)`` with
  smooth sin^2 ramp-up / flat hold / sin^2 ramp-down pulse envelope ``A(t)``.
- **Part B (paraxial divergence-free mirror field):**
  ``B_z = B0 * (1 + z^2 / L^2)``, ``B_x = -x * z * B0 / L^2``, ``B_y = -y * z * B0 / L^2``,
  axially localised wave ``k_par = 0``, ``A = 1``, ``psi(z) = exp(-z^2 / (4 * sigma_z^2))``,
  flux-weighted single-crossing injection from ``z = -z_s`` with exact single-step exit
  detection and dynamic active-array compaction.

All physical quantities are in SI units; constants and species masses come from
``opentrap.species.make_species(..., mass_mode="real")``.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np
from scipy.special import ive, ndtri
from scipy.stats import qmc

from .species import E_CHARGE, EPS0, Species, ev_to_joule, make_species

B0_REF: float = 10.0
T_REF_EV: float = 300e3


@dataclass(frozen=True)
class PartACase:
    """Uniform-field test-particle case (Part A)."""

    name: str
    species_name: str
    density: float
    omega_over_Omp: float
    k_perp: float
    j_res: int
    E0_sat: float
    k_par: float = 0.3
    B0: float = B0_REF
    T_eV: float = T_REF_EV

    def make_species(self) -> Species:
        return make_species(self.species_name, self.density, T_eV=self.T_eV, mass_mode="real")

    def b_res(self) -> float:
        sp_p = make_species("p", 8.5e19, T_eV=self.T_eV, mass_mode="real")
        sp = self.make_species()
        om_p = sp_p.omega_c(self.B0)
        om_s = sp.omega_c(self.B0)
        omega = self.omega_over_Omp * om_p
        return 2.0 * omega / (self.j_res * om_s)


@dataclass(frozen=True)
class PartBCase:
    """Paraxial-mirror single-crossing test-particle case (Part B)."""

    name: str
    species_name: str
    density: float
    omega_over_Omp: float
    k_perp: float
    L: float
    sigma_z: float
    W_tot_over_W_E: float
    gamma_e_over_Omp: float
    E0_sat: float
    B0: float = B0_REF
    T_eV: float = T_REF_EV
    j_res: int | None = None      # resonance 2 omega = j Omega_s used for diagnostics (default: by species)

    def make_species(self) -> Species:
        return make_species(self.species_name, self.density, T_eV=self.T_eV, mass_mode="real")


PART_A_CASES: dict[str, PartACase] = {
    "B5": PartACase(
        name="B5",
        species_name="B11",
        density=1.5e19,
        omega_over_Omp=2.51833,
        k_perp=793.38,
        j_res=11,
        E0_sat=2.0e6,
    ),
    "P7": PartACase(
        name="P7",
        species_name="p",
        density=8.5e19,
        omega_over_Omp=3.51717,
        k_perp=521.77,
        j_res=7,
        E0_sat=5.0e6,
    ),
    "P5": PartACase(
        name="P5",
        species_name="p",
        density=8.5e19,
        omega_over_Omp=2.51833,
        k_perp=793.38,
        j_res=5,
        E0_sat=2.0e6,
    ),
}

PART_B_CASES: dict[str, PartBCase] = {
    "B5-L5": PartBCase(
        name="B5-L5",
        species_name="B11",
        density=1.5e19,
        omega_over_Omp=2.52160,
        k_perp=806.06,
        L=5.0,
        sigma_z=0.138,
        W_tot_over_W_E=257.0,
        gamma_e_over_Omp=1.25e-5,
        E0_sat=2.0e6,
    ),
    "B5-L10": PartBCase(
        name="B5-L10",
        species_name="B11",
        density=1.5e19,
        omega_over_Omp=2.52006,
        k_perp=806.06,
        L=10.0,
        sigma_z=0.224,
        W_tot_over_W_E=257.0,
        gamma_e_over_Omp=2.1e-6,
        E0_sat=2.0e6,
    ),
    "P7-L5": PartBCase(
        name="P7-L5",
        species_name="p",
        density=8.5e19,
        omega_over_Omp=3.51638,
        k_perp=624.69,
        L=5.0,
        sigma_z=0.127,
        W_tot_over_W_E=150.0,
        gamma_e_over_Omp=7.8e-6,
        E0_sat=5.0e6,
    ),
    "P7-L10": PartBCase(
        name="P7-L10",
        species_name="p",
        density=8.5e19,
        omega_over_Omp=3.51554,
        k_perp=624.69,
        L=10.0,
        sigma_z=0.231,
        W_tot_over_W_E=150.0,
        gamma_e_over_Omp=1.6e-6,
        E0_sat=5.0e6,
    ),
}


def reference_constants(B0: float = B0_REF, T_eV: float = T_REF_EV) -> dict[str, float]:
    """Return Gate G1 reference constants for protons and B11 at ``B0``, ``T_eV``."""
    sp_p = make_species("p", 8.5e19, T_eV=T_eV, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=T_eV, mass_mode="real")
    om_p = sp_p.omega_c(B0)
    om_B = sp_B.omega_c(B0)
    T_p = 2.0 * math.pi / om_p
    return {
        "B0": B0,
        "T_eV": T_eV,
        "T_J": ev_to_joule(T_eV),
        "Om_p": om_p,
        "Om_B": om_B,
        "Om_B_over_Om_p": om_B / om_p,
        "v_t_p": sp_p.v_t,
        "v_t_B": sp_B.v_t,
        "rho_p": sp_p.rho_t(B0),
        "rho_B": sp_B.rho_t(B0),
        "T_p": T_p,
    }


def linear_cyclotron_damping_rate(
    species: Species,
    B0: float,
    omega: float,
    k_perp: float,
    k_par: float,
    phi0: float,
    n_max: int = 30,
) -> float:
    """Analytical first-order linear cyclotron absorption per particle ``d<K>/dt`` [J/s].

    Formula:
        ``d<K>/dt = (omega * q^2 * phi0^2 / (2 T)) * sqrt(pi) * zeta_0 * sum_n Gamma_n(beta) * exp(-zeta_n^2)``
    with ``beta = (k_perp * v_t / Omega)^2``, ``Gamma_n(beta) = I_n(beta) * exp(-beta)``,
    ``zeta_n = (omega - n * Omega) / (sqrt(2) * |k_par| * v_t)``,
    ``zeta_0 = omega / (sqrt(2) * |k_par| * v_t)``.
    """
    if k_par == 0.0:
        return 0.0
    T_J = ev_to_joule(species.T_eV)
    om_c = species.omega_c(B0)
    v_t = species.v_t
    beta = (k_perp * v_t / om_c) ** 2
    denom = math.sqrt(2.0) * abs(k_par) * v_t
    zeta_0 = omega / denom
    ns = np.arange(-n_max, n_max + 1, dtype=np.int64)
    zeta_n = (omega - ns * om_c) / denom
    gam_n = ive(ns, beta)
    coeff = math.sqrt(math.pi) * zeta_0 * float(np.sum(gam_n * np.exp(-(zeta_n * zeta_n))))
    return (omega * (species.charge ** 2) * (phi0 ** 2) / (2.0 * T_J)) * coeff


def part_b_absorption_metrics(
    case: PartBCase,
    E0: float,
    mean_dK_J: float,
    se_dK_J: float = 0.0,
) -> dict[str, float]:
    """Convert Part B flux-weighted ``<Delta K>`` [J] to ``P_A``, ``W_A``, and ``gamma_NL / Om_p``."""
    sp = case.make_species()
    sp_p = make_species("p", 8.5e19, T_eV=case.T_eV, mass_mode="real")
    om_p = sp_p.omega_c(case.B0)
    sqrt_2pi = math.sqrt(2.0 * math.pi)
    flux_prefac = 2.0 * case.density * (sp.v_t / sqrt_2pi)
    P_A = flux_prefac * mean_dK_J
    P_A_se = flux_prefac * se_dK_J
    W_A = case.W_tot_over_W_E * (EPS0 * E0 * E0 / 4.0) * case.sigma_z * sqrt_2pi
    if W_A > 0.0:
        gamma_NL_over_Omp = P_A / (2.0 * W_A * om_p)
        gamma_NL_se_over_Omp = P_A_se / (2.0 * W_A * om_p)
    else:
        gamma_NL_over_Omp = 0.0
        gamma_NL_se_over_Omp = 0.0
    return {
        "P_A_W_m2": P_A,
        "P_A_se_W_m2": P_A_se,
        "W_A_J_m2": W_A,
        "gamma_NL_over_Omp": gamma_NL_over_Omp,
        "gamma_NL_se_over_Omp": gamma_NL_se_over_Omp,
        "gamma_NL_over_gamma_e": gamma_NL_over_Omp / case.gamma_e_over_Omp,
        "gamma_NL_se_over_gamma_e": gamma_NL_se_over_Omp / case.gamma_e_over_Omp,
    }


def sample_velocities_maxwellian(
    n_v: int,
    v_t: float,
    *,
    seed: int = 12345,
    flux_weighted: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Low-discrepancy (scrambled Sobol / Halton) samples ``(v_perp, v_par)``.

    Parameters
    ----------
    n_v : int
        Number of velocity samples. Powers of two use scrambled Sobol; other values use
        scrambled Halton.
    v_t : float
        Single-axis thermal speed ``sqrt(T / m)`` [m/s].
    seed : int
        Fixed RNG seed for reproducibility.
    flux_weighted : bool
        If False, sample the isotropic 3D Maxwellian (``v_perp`` Rayleigh, ``v_par`` Gaussian).
        If True, sample the one-way flux-weighted Maxwellian ``p ~ v_par * exp(-v^2 / 2 v_t^2)``
        for ``v_par > 0`` (both ``v_perp`` and ``v_par`` Rayleigh).
    """
    if n_v < 1:
        raise ValueError("n_v must be >= 1")
    is_pow2 = (n_v & (n_v - 1)) == 0
    if is_pow2:
        sampler = qmc.Sobol(d=2, scramble=True, seed=seed)
        u = sampler.random_base2(m=int(round(math.log2(n_v))))
    else:
        sampler = qmc.Halton(d=2, scramble=True, seed=seed)
        u = sampler.random(n=n_v)
    u = np.clip(u, 1e-12, 1.0 - 1e-12)
    v_perp = v_t * np.sqrt(-2.0 * np.log1p(-u[:, 0]))
    if flux_weighted:
        v_par = v_t * np.sqrt(-2.0 * np.log1p(-u[:, 1]))
    else:
        v_par = v_t * ndtri(u[:, 1])
    return np.ascontiguousarray(v_perp, dtype=np.float64), np.ascontiguousarray(v_par, dtype=np.float64)


def sin2_flat_envelope(
    t: np.ndarray,
    t_rise: float,
    t_hold: float,
    t_fall: float,
) -> np.ndarray:
    """Smooth ``sin^2`` rise, flat hold, ``sin^2`` fall, then zero."""
    t_arr = np.asarray(t, dtype=np.float64)
    A = np.zeros_like(t_arr)
    t1 = t_rise
    t2 = t_rise + t_hold
    t3 = t2 + t_fall
    if t_rise > 0.0:
        m_rise = (t_arr > 0.0) & (t_arr < t1)
        s = np.sin(0.5 * math.pi * t_arr[m_rise] / t_rise)
        A[m_rise] = s * s
    m_hold = (t_arr >= t1) & (t_arr <= t2)
    A[m_hold] = 1.0
    if t_fall > 0.0:
        m_fall = (t_arr > t2) & (t_arr < t3)
        s = np.sin(0.5 * math.pi * (t3 - t_arr[m_fall]) / t_fall)
        A[m_fall] = s * s
    return A


def build_part_a_ensemble(
    v_perp: np.ndarray,
    v_par: np.ndarray,
    omega_c: float,
    k_perp: float,
    *,
    n_phi: int = 8,
    n_x: int = 8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Replicate ``(v_perp, v_par)`` onto a regular ``n_phi x n_x`` gyro/wave-phase lattice.

    Particles are ordered as ``(i_v, i_phi, i_x)`` flattened in C-order so each
    contiguous block of ``n_phi * n_x`` particles belongs to one velocity sample.
    Guiding-centre ``x_gc`` spans ``[0, 2*pi/k_perp)`` uniformly with ``x = x_gc - v_y / omega_c``.
    """
    vp = np.asarray(v_perp, dtype=np.float64)
    vz = np.asarray(v_par, dtype=np.float64)
    n_v = vp.shape[0]
    phi = (2.0 * math.pi / n_phi) * np.arange(n_phi, dtype=np.float64)
    if k_perp > 0.0:
        x_gc = (2.0 * math.pi / (k_perp * n_x)) * np.arange(n_x, dtype=np.float64)
    else:
        x_gc = np.zeros(n_x, dtype=np.float64)

    cphi = np.cos(phi)[None, :, None]
    sphi = np.sin(phi)[None, :, None]
    vx0 = np.broadcast_to(vp[:, None, None] * cphi, (n_v, n_phi, n_x)).reshape(-1).copy()
    vy0 = np.broadcast_to(vp[:, None, None] * sphi, (n_v, n_phi, n_x)).reshape(-1).copy()
    vz0 = np.broadcast_to(vz[:, None, None], (n_v, n_phi, n_x)).reshape(-1).copy()
    x0 = (
        np.broadcast_to(x_gc[None, None, :], (n_v, n_phi, n_x)).reshape(-1)
        - vy0 / omega_c
    ).copy()
    z0 = np.zeros(n_v * n_phi * n_x, dtype=np.float64)
    return x0, z0, vx0, vy0, vz0


def _boris_rotate_3d(
    vx: np.ndarray,
    vy: np.ndarray,
    vz: np.ndarray,
    tx: np.ndarray,
    ty: np.ndarray,
    tz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact norm-preserving 3D Boris magnetic rotation (out-of-place helper)."""
    t2 = tx * tx + ty * ty + tz * tz
    fac = 2.0 / (1.0 + t2)
    sx = tx * fac
    sy = ty * fac
    sz = tz * fac
    vpx = vx + vy * tz - vz * ty
    vpy = vy + vz * tx - vx * tz
    vpz = vz + vx * ty - vy * tx
    vx_out = vx + vpy * sz - vpz * sy
    vy_out = vy + vpz * sx - vpx * sz
    vz_out = vz + vpx * sy - vpy * sx
    return vx_out, vy_out, vz_out


def mirror_field_B(
    x: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    B0: float,
    L: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Paraxial divergence-free mirror field ``B(x, y, z)``."""
    inv_L2 = 1.0 / (L * L)
    c_xy = -(B0 * inv_L2) * z
    Bx = c_xy * x
    By = c_xy * y
    Bz = B0 * (1.0 + (z * z) * inv_L2)
    return Bx, By, Bz


def build_part_b_ensemble(
    v_perp: np.ndarray,
    v_par: np.ndarray,
    species: Species,
    B0: float,
    L: float,
    z_launch: float,
    *,
    n_phi: int = 8,
    n_x: int = 8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build on-axis mirror launch ensemble at ``z = z_launch`` with ``n_phi x n_x`` phase lattice.

    The wave-phase lattice ``theta0 = 2*pi*j/n_x`` is equivalent to a start-time lattice
    ``t0 = -theta0 / omega`` because ``A = 1`` is constant in time. Guiding centres sit on
    the mirror symmetry axis ``(x_gc, y_gc) = (0, 0)``. Velocity is decomposed strictly along
    the local unit tangent ``phi_hat`` (perpendicular to ``B``) and local ``b_hat`` so
    ``v · b_hat = v_par`` and ``|v_perp| = v_perp`` to machine precision.
    """
    vp = np.asarray(v_perp, dtype=np.float64)
    vpar = np.asarray(v_par, dtype=np.float64)
    n_v = vp.shape[0]
    phi = (2.0 * math.pi / n_phi) * np.arange(n_phi, dtype=np.float64)
    theta0_grid = (2.0 * math.pi / n_x) * np.arange(n_x, dtype=np.float64)

    B_entry_axis = B0 * (1.0 + (z_launch / L) ** 2)
    om_entry = (species.charge * B_entry_axis) / species.mass

    cphi = np.cos(phi)[None, :, None]
    sphi = np.sin(phi)[None, :, None]

    vp_3 = np.broadcast_to(vp[:, None, None], (n_v, n_phi, n_x)).reshape(-1)
    vpar_3 = np.broadcast_to(vpar[:, None, None], (n_v, n_phi, n_x)).reshape(-1)
    cphi_3 = np.broadcast_to(cphi, (n_v, n_phi, n_x)).reshape(-1)
    sphi_3 = np.broadcast_to(sphi, (n_v, n_phi, n_x)).reshape(-1)
    theta0 = np.broadcast_to(theta0_grid[None, None, :], (n_v, n_phi, n_x)).reshape(-1).copy()

    rho_entry = vp_3 / om_entry
    x0 = (-rho_entry * sphi_3).copy()
    y0 = (rho_entry * cphi_3).copy()
    z0 = np.full_like(x0, z_launch)

    Bx, By, Bz = mirror_field_B(x0, y0, z0, B0, L)
    Bmag = np.sqrt(Bx * Bx + By * By + Bz * Bz)
    bx = Bx / Bmag
    by = By / Bmag
    bz = Bz / Bmag

    # phi_hat = (cos phi, sin phi, 0) is strictly orthogonal to b_hat because x0*cos + y0*sin = 0.
    vx0 = (vp_3 * cphi_3 + vpar_3 * bx).copy()
    vy0 = (vp_3 * sphi_3 + vpar_3 * by).copy()
    vz0 = (vpar_3 * bz).copy()
    return x0, y0, z0, vx0, vy0, vz0, theta0


def run_part_a(
    species: Species,
    *,
    B0: float = B0_REF,
    b_factor: float = 1.0,
    omega: float,
    k_perp: float,
    k_par: float,
    E0: float,
    t_rise_Tp: float = 20.0,
    t_hold_Tp: float = 100.0,
    t_fall_Tp: float = 20.0,
    t_tail_Tp: float = 5.0,
    steps_per_Tp: int = 140,
    n_v: int = 512,
    n_phi: int = 8,
    n_x: int = 8,
    seed: int = 12345,
    diag_per_Tp: int = 4,
    chunk_v: int = 256,
    v_perp_custom: np.ndarray | None = None,
    v_par_custom: np.ndarray | None = None,
    envelope_custom: np.ndarray | None = None,
    total_steps_custom: int | None = None,
    return_particles: bool = False,
) -> dict[str, Any]:
    """Run a uniform-field Part A test-particle simulation using standard Boris leapfrog.

    Times are expressed in units of the reference proton gyro-period ``T_p = 2*pi / Om_p(B0)``.
    """
    sp_p = make_species("p", 8.5e19, T_eV=species.T_eV, mass_mode="real")
    om_p_ref = sp_p.omega_c(B0)
    T_p = 2.0 * math.pi / om_p_ref
    T_J = ev_to_joule(species.T_eV)

    B_field = b_factor * B0
    qm = species.charge / species.mass
    om_c = qm * B_field
    dt = T_p / steps_per_Tp

    if envelope_custom is not None:
        env = np.asarray(envelope_custom, dtype=np.float64)
        n_steps = len(env) - 1 if total_steps_custom is None else int(total_steps_custom)
        if len(env) < n_steps + 1:
            raise ValueError("envelope_custom must have length >= n_steps + 1")
    else:
        total_Tp = t_rise_Tp + t_hold_Tp + t_fall_Tp + t_tail_Tp
        n_steps = int(round(total_Tp * steps_per_Tp)) if total_steps_custom is None else int(total_steps_custom)
        t_grid = np.arange(n_steps + 1, dtype=np.float64) * dt
        env = sin2_flat_envelope(t_grid, t_rise_Tp * T_p, t_hold_Tp * T_p, t_fall_Tp * T_p)

    # Diagnostic cadence (always includes step 0 and step n_steps)
    diag_stride = max(1, steps_per_Tp // max(1, diag_per_Tp))
    diag_steps = np.arange(0, n_steps + 1, diag_stride, dtype=np.int64)
    if diag_steps[-1] != n_steps:
        diag_steps = np.append(diag_steps, n_steps)
    n_diag = len(diag_steps)
    diag_t_Tp = diag_steps.astype(np.float64) / steps_per_Tp

    if v_perp_custom is not None and v_par_custom is not None:
        vp_samples = np.asarray(v_perp_custom, dtype=np.float64)
        vpar_samples = np.asarray(v_par_custom, dtype=np.float64)
        n_v_eff = len(vp_samples)
    else:
        vp_samples, vpar_samples = sample_velocities_maxwellian(
            n_v, species.v_t, seed=seed, flux_weighted=False
        )
        n_v_eff = n_v

    n_phase = n_phi * n_x
    n_tot = n_v_eff * n_phase

    # Standard Boris rotation scalars (skew-symmetric cross-product form avoids
    # O(N * eps_mach) radial drift from c_rot^2 + s_rot^2 != 1 in float64)
    tz = 0.5 * om_c * dt
    denom = 1.0 + tz * tz
    sz = (2.0 * tz) / denom

    # Exact half-angle Boris rotation for leapfrog staggering at t=0 and final sync
    t_half = tz / (1.0 + math.sqrt(denom))
    s_half_b = (2.0 * t_half) / (1.0 + t_half * t_half)

    qm_hdt = 0.5 * qm * dt
    has_wave = (E0 != 0.0)
    has_kpar = (k_par != 0.0)
    kpar_over_kperp = (k_par / k_perp) if (has_kpar and k_perp != 0.0) else 0.0
    half_m = 0.5 * species.mass

    # Ensemble accumulators across chunks
    sum_vperp2_diag = np.zeros(n_diag, dtype=np.float64)
    sum_vpar2_diag = np.zeros(n_diag, dtype=np.float64)
    dK_per_v = np.empty(n_v_eff, dtype=np.float64)
    dK_perp_per_v = np.empty(n_v_eff, dtype=np.float64)
    dK_par_per_v = np.empty(n_v_eff, dtype=np.float64)
    n_gt_0p5T_abs = 0
    n_gt_0p5T_pos = 0
    max_abs_rel_dK = 0.0
    K0_total_sum = 0.0
    K0_perp_sum = 0.0
    K0_par_sum = 0.0

    # Optional particle state collection (used by G2 / tests)
    out_vx_end = np.empty(n_tot, dtype=np.float64) if return_particles else None
    out_vy_end = np.empty(n_tot, dtype=np.float64) if return_particles else None
    out_vz_end = np.empty(n_tot, dtype=np.float64) if return_particles else None
    out_vx0 = np.empty(n_tot, dtype=np.float64) if return_particles else None
    out_vy0 = np.empty(n_tot, dtype=np.float64) if return_particles else None
    out_vz0 = np.empty(n_tot, dtype=np.float64) if return_particles else None

    chunk_v_eff = max(1, min(chunk_v, n_v_eff))
    diag_step_list = diag_steps.tolist()

    for v_start in range(0, n_v_eff, chunk_v_eff):
        v_end = min(v_start + chunk_v_eff, n_v_eff)
        nv_c = v_end - v_start
        m = nv_c * n_phase

        x, z, vx, vy, vz = build_part_a_ensemble(
            vp_samples[v_start:v_end],
            vpar_samples[v_start:v_end],
            om_c,
            k_perp,
            n_phi=n_phi,
            n_x=n_x,
        )

        vperp2_0 = vx * vx + vy * vy
        vpar2_0 = vz * vz
        v2_0 = vperp2_0 + vpar2_0
        K0_perp_sum += half_m * float(np.sum(vperp2_0))
        K0_par_sum += half_m * float(np.sum(vpar2_0))
        K0_total_sum += half_m * float(np.sum(v2_0))

        if return_particles:
            p0 = v_start * n_phase
            p1 = v_end * n_phase
            out_vx0[p0:p1] = vx
            out_vy0[p0:p1] = vy
            out_vz0[p0:p1] = vz

        # Scratch buffers (zero allocation inside step loop)
        th = np.empty(m, dtype=np.float64)
        ex = np.empty(m, dtype=np.float64)
        ez = np.empty(m, dtype=np.float64)
        tmp = np.empty(m, dtype=np.float64)
        tmp2 = np.empty(m, dtype=np.float64)

        # Leapfrog initialization: v^{-1/2} = R(-theta/2) v^0 - (q dt / 2 m) E^0
        # Backward half-rotation via skew-symmetric Boris with (-t_half, -s_half_b)
        np.multiply(vy, t_half, out=tmp)
        np.subtract(vx, tmp, out=tmp)          # vpx = vx - t_half * vy
        np.multiply(vx, t_half, out=tmp2)
        tmp2 += vy                             # vpy = vy + t_half * vx
        tmp2 *= s_half_b
        vx -= tmp2
        tmp *= s_half_b
        vy += tmp

        A0 = float(env[0])
        if has_wave and A0 != 0.0:
            np.multiply(x, k_perp, out=th)
            if has_kpar:
                np.multiply(z, k_par, out=tmp)
                th += tmp
            np.sin(th, out=ex)
            ex *= (E0 * A0 * qm_hdt)
            vx -= ex
            if has_kpar:
                np.multiply(ex, kpar_over_kperp, out=ez)
                vz -= ez

        next_diag_idx = 0
        next_diag_step = diag_step_list[0]
        w_dt = omega * dt

        for step in range(n_steps):
            A_n = float(env[step])
            wave_on = has_wave and (A_n != 0.0)

            # 1. First half electric kick -> v^- (synchronized in energy & v_perp^2, v_par^2 at t_n)
            if wave_on:
                np.multiply(x, k_perp, out=th)
                if has_kpar:
                    np.multiply(z, k_par, out=tmp)
                    th += tmp
                th -= w_dt * step
                np.sin(th, out=ex)
                ex *= (E0 * A_n * qm_hdt)
                vx += ex
                if has_kpar:
                    np.multiply(ex, kpar_over_kperp, out=ez)
                    vz += ez

            # Diagnostic at t_n (using v^-)
            if step == next_diag_step:
                sum_vperp2_diag[next_diag_idx] += float(np.dot(vx, vx) + np.dot(vy, vy))
                sum_vpar2_diag[next_diag_idx] += float(np.dot(vz, vz))
                next_diag_idx += 1
                if next_diag_idx < n_diag:
                    next_diag_step = diag_step_list[next_diag_idx]
                else:
                    next_diag_step = -1

            # 2. Exact standard Boris magnetic rotation -> v^+ (skew-symmetric form)
            np.multiply(vy, tz, out=tmp)
            tmp += vx                          # vpx = vx + tz * vy
            np.multiply(vx, tz, out=tmp2)
            np.subtract(vy, tmp2, out=tmp2)    # vpy = vy - tz * vx
            tmp2 *= sz
            vx += tmp2
            tmp *= sz
            vy -= tmp

            # 3. Second half electric kick -> v^{n+1/2}
            if wave_on:
                vx += ex
                if has_kpar:
                    vz += ez

            # 4. Position drift -> x^{n+1}
            np.multiply(vx, dt, out=tmp2)
            x += tmp2
            if has_kpar:
                np.multiply(vz, dt, out=tmp2)
                z += tmp2

        # Final half electric kick at t_N to synchronize kinetic energy -> v^-(t_N)
        A_N = float(env[n_steps])
        if has_wave and A_N != 0.0:
            np.multiply(x, k_perp, out=th)
            if has_kpar:
                np.multiply(z, k_par, out=tmp)
                th += tmp
            th -= w_dt * n_steps
            np.sin(th, out=ex)
            ex *= (E0 * A_N * qm_hdt)
            vx += ex
            if has_kpar:
                np.multiply(ex, kpar_over_kperp, out=ez)
                vz += ez

        if next_diag_idx < n_diag and diag_step_list[next_diag_idx] == n_steps:
            sum_vperp2_diag[next_diag_idx] += float(np.dot(vx, vx) + np.dot(vy, vy))
            sum_vpar2_diag[next_diag_idx] += float(np.dot(vz, vz))

        vperp2_end = vx * vx + vy * vy
        vpar2_end = vz * vz
        v2_end = vperp2_end + vpar2_end

        dK_perp = half_m * (vperp2_end - vperp2_0)
        dK_par = half_m * (vpar2_end - vpar2_0)
        dK = dK_perp + dK_par

        dK_per_v[v_start:v_end] = np.mean(dK.reshape(nv_c, n_phase), axis=1)
        dK_perp_per_v[v_start:v_end] = np.mean(dK_perp.reshape(nv_c, n_phase), axis=1)
        dK_par_per_v[v_start:v_end] = np.mean(dK_par.reshape(nv_c, n_phase), axis=1)

        n_gt_0p5T_abs += int(np.sum(np.abs(dK) > 0.5 * T_J))
        n_gt_0p5T_pos += int(np.sum(dK > 0.5 * T_J))

        rel_dK = np.abs(v2_end - v2_0) / np.maximum(v2_0, 1e-300)
        chunk_max_rel = float(np.max(rel_dK))
        if chunk_max_rel > max_abs_rel_dK:
            max_abs_rel_dK = chunk_max_rel

        if return_particles:
            # Synchronize final velocity vector by forward half-rotation (+theta/2)
            vpx_f = vx + t_half * vy
            vpy_f = vy - t_half * vx
            vx_sync = vx + s_half_b * vpy_f
            vy_sync = vy - s_half_b * vpx_f
            p0 = v_start * n_phase
            p1 = v_end * n_phase
            out_vx_end[p0:p1] = vx_sync
            out_vy_end[p0:p1] = vy_sync
            out_vz_end[p0:p1] = vz

    # Ensemble diagnostics
    K_perp_t = (half_m / n_tot) * sum_vperp2_diag
    K_par_t = (half_m / n_tot) * sum_vpar2_diag
    K_t = K_perp_t + K_par_t
    K0_perp = K0_perp_sum / n_tot
    K0_par = K0_par_sum / n_tot
    K0 = K0_total_sum / n_tot

    norm_E = 1.5 * T_J
    R_t = (K_t - K0) / norm_E
    R_perp_t = (K_perp_t - K0_perp) / norm_E
    R_par_t = (K_par_t - K0_par) / norm_E

    # Windowed diagnostics (hold & tail)
    t1 = t_rise_Tp
    t2 = t_rise_Tp + t_hold_Tp
    t3 = t2 + t_fall_Tp

    # Middle half of the hold: [t1 + 0.25*t_hold, t1 + 0.75*t_hold]
    m_mid = (diag_t_Tp >= t1 + 0.25 * t_hold_Tp - 1e-9) & (diag_t_Tp <= t1 + 0.75 * t_hold_Tp + 1e-9)
    R_mid = float(np.mean(R_t[m_mid])) if np.any(m_mid) else float("nan")

    # Last two thirds of the hold: [t1 + t_hold/3, t2]
    m_slope = (diag_t_Tp >= t1 + (t_hold_Tp / 3.0) - 1e-9) & (diag_t_Tp <= t2 + 1e-9)
    if np.count_nonzero(m_slope) >= 2:
        ts = diag_t_Tp[m_slope]
        rs = R_t[m_slope]
        t_mean = float(np.mean(ts))
        r_mean = float(np.mean(rs))
        dt_c = ts - t_mean
        denom_s = float(np.dot(dt_c, dt_c))
        slope_R_per_Tp = float(np.dot(dt_c, rs - r_mean) / denom_s) if denom_s > 0.0 else 0.0
    else:
        slope_R_per_Tp = float("nan")

    # After wave is gone
    R_end = float(np.mean(dK_per_v) / norm_E)
    R_perp_end = float(np.mean(dK_perp_per_v) / norm_E)
    R_par_end = float(np.mean(dK_par_per_v) / norm_E)
    if n_v_eff > 1:
        R_end_se = float(np.std(dK_per_v / norm_E, ddof=1) / math.sqrt(n_v_eff))
    else:
        R_end_se = 0.0

    # Tail constancy sanity check
    m_tail = diag_t_Tp >= t3 - 1e-9
    tail_drift = float(np.max(np.abs(R_t[m_tail] - R_end))) if np.any(m_tail) else 0.0

    res: dict[str, Any] = {
        "n_v": n_v_eff,
        "n_phi": n_phi,
        "n_x": n_x,
        "n_particles": n_tot,
        "steps_per_Tp": steps_per_Tp,
        "n_steps": n_steps,
        "dt": dt,
        "T_p": T_p,
        "B_field": B_field,
        "b_factor": b_factor,
        "omega": omega,
        "k_perp": k_perp,
        "k_par": k_par,
        "E0": E0,
        "K0_over_1p5T": K0 / norm_E,
        "R_mid": R_mid,
        "R_end": R_end,
        "R_end_se": R_end_se,
        "R_perp_end": R_perp_end,
        "R_par_end": R_par_end,
        "perp_frac_end": (R_perp_end / R_end) if abs(R_end) > 1e-30 else float("nan"),
        "slope_R_per_Tp": slope_R_per_Tp,
        "dK_dt_hold_J_s": slope_R_per_Tp * norm_E / T_p,
        "frac_abs_dK_gt_0p5T": n_gt_0p5T_abs / n_tot,
        "frac_pos_dK_gt_0p5T": n_gt_0p5T_pos / n_tot,
        "max_abs_rel_dK": max_abs_rel_dK,
        "tail_constancy_max_diff": tail_drift,
        "diag_t_Tp": diag_t_Tp,
        "R_t": R_t,
        "R_perp_t": R_perp_t,
        "R_par_t": R_par_t,
    }
    if return_particles:
        res["vx0"] = out_vx0
        res["vy0"] = out_vy0
        res["vz0"] = out_vz0
        res["vx_end"] = out_vx_end
        res["vy_end"] = out_vy_end
        res["vz_end"] = out_vz_end
    return res


def run_part_b(
    species: Species,
    *,
    B0: float = B0_REF,
    L: float,
    sigma_z: float,
    omega: float,
    k_perp: float,
    E0: float,
    z_s_over_sigma: float = 5.0,
    time_cap_factor: float = 20.0,
    steps_per_Tp: int = 140,
    n_v: int = 512,
    n_phi: int = 8,
    n_x: int = 8,
    seed: int = 12345,
    v_perp_custom: np.ndarray | None = None,
    v_par_custom: np.ndarray | None = None,
    z_launch: float | None = None,
    include_Ez: bool = True,
    track_max_z: bool = False,
) -> dict[str, Any]:
    """Run a Part B paraxial-mirror single-crossing simulation with active-array compaction.

    Ions are launched at ``z = -z_s`` (unless ``z_launch`` is specified) with ``v_par > 0``
    and followed until ``|z| > z_s`` or ``t = time_cap_factor * z_s / v_t``.
    """
    sp_p = make_species("p", 8.5e19, T_eV=species.T_eV, mass_mode="real")
    om_p_ref = sp_p.omega_c(B0_REF)
    T_p = 2.0 * math.pi / om_p_ref
    T_J = ev_to_joule(species.T_eV)

    z_s = z_s_over_sigma * sigma_z
    z0_val = -z_s if z_launch is None else float(z_launch)
    dt = T_p / steps_per_Tp
    t_cap = time_cap_factor * z_s / species.v_t
    max_steps = int(math.ceil(t_cap / dt))

    if v_perp_custom is not None and v_par_custom is not None:
        vp_samples = np.asarray(v_perp_custom, dtype=np.float64)
        vpar_samples = np.asarray(v_par_custom, dtype=np.float64)
        n_v_eff = len(vp_samples)
    else:
        vp_samples, vpar_samples = sample_velocities_maxwellian(
            n_v, species.v_t, seed=seed, flux_weighted=True
        )
        n_v_eff = n_v

    n_phase = n_phi * n_x
    n_tot = n_v_eff * n_phase

    x, y, z, vx, vy, vz, theta0 = build_part_b_ensemble(
        vp_samples,
        vpar_samples,
        species,
        B0,
        L,
        z0_val,
        n_phi=n_phi,
        n_x=n_x,
    )

    qm = species.charge / species.mass
    qm_hdt = 0.5 * qm * dt
    half_m = 0.5 * species.mass
    inv_L2 = 1.0 / (L * L)
    c_Bxy = -(B0 * inv_L2)
    inv_4sig2 = 1.0 / (4.0 * sigma_z * sigma_z)
    inv_2sig2 = 1.0 / (2.0 * sigma_z * sigma_z)
    E0_over_kperp = (E0 / k_perp) if (k_perp != 0.0 and E0 != 0.0) else 0.0
    has_wave = (E0 != 0.0)
    w_dt = omega * dt

    # Initial kinetic energy and magnetic moment at exact launch state
    K0 = half_m * (vx * vx + vy * vy + vz * vz)
    Bx0, By0, Bz0 = mirror_field_B(x, y, z, B0, L)
    Bmag0 = np.sqrt(Bx0 * Bx0 + By0 * By0 + Bz0 * Bz0)
    vpar0_loc = (vx * Bx0 + vy * By0 + vz * Bz0) / Bmag0
    vperp2_0 = np.maximum(0.0, (vx * vx + vy * vy + vz * vz) - vpar0_loc * vpar0_loc)
    mu0 = half_m * vperp2_0 / Bmag0

    # Leapfrog initialization: v^{-1/2} = R(-theta^0/2) v^0 - (q dt / 2 m) E^0
    tx0 = qm_hdt * Bx0
    ty0 = qm_hdt * By0
    tz0 = qm_hdt * Bz0
    r0 = 1.0 + np.sqrt(1.0 + tx0 * tx0 + ty0 * ty0 + tz0 * tz0)
    vx, vy, vz = _boris_rotate_3d(vx, vy, vz, -tx0 / r0, -ty0 / r0, -tz0 / r0)

    if has_wave:
        psi0 = np.exp(-(z * z) * inv_4sig2)
        th0 = k_perp * x + theta0
        vx -= (E0 * qm_hdt) * psi0 * np.sin(th0)
        if include_Ez:
            vz -= (E0_over_kperp * qm_hdt * inv_2sig2) * z * psi0 * np.cos(th0)

    # Outputs indexed by original particle id 0 .. n_tot - 1
    K_end = np.empty(n_tot, dtype=np.float64)
    mu_end = np.empty(n_tot, dtype=np.float64)
    status = np.zeros(n_tot, dtype=np.int8)  # 0=capped, 1=transmitted (z>z_s), 2=reflected (z<-z_s)
    exit_step = np.full(n_tot, max_steps, dtype=np.int64)
    max_z_per_particle = z.copy() if track_max_z else None

    active_idx = np.arange(n_tot, dtype=np.int64)
    alive = np.ones(n_tot, dtype=bool)
    n_dead = 0

    def _allocate_scratch(sz: int) -> tuple[np.ndarray, ...]:
        return tuple(np.empty(sz, dtype=np.float64) for _ in range(13))

    (
        tx, ty, tz, fac,
        vpx, vpy, vpz,
        psi, th, ex, ez,
        tmp, tmp2,
    ) = _allocate_scratch(n_tot)

    def _finalize_subset(sub: np.ndarray, step_next: int, mark_status: bool) -> None:
        xs = x[sub]
        ys = y[sub]
        zs = z[sub]
        vxs = vx[sub].copy()
        vys = vy[sub].copy()
        vzs = vz[sub].copy()
        th0s = theta0[sub]

        # Synchronize velocity to t = step_next * dt via half E-kick + half B-rotation
        if has_wave:
            psis = np.exp(-(zs * zs) * inv_4sig2)
            ths = k_perp * xs - w_dt * step_next + th0s
            vxs += (E0 * qm_hdt) * psis * np.sin(ths)
            if include_Ez:
                vzs += (E0_over_kperp * qm_hdt * inv_2sig2) * zs * psis * np.cos(ths)

        Bxs, Bys, Bzs = mirror_field_B(xs, ys, zs, B0, L)
        Bmags = np.sqrt(Bxs * Bxs + Bys * Bys + Bzs * Bzs)
        txs = qm_hdt * Bxs
        tys = qm_hdt * Bys
        tzs = qm_hdt * Bzs
        rs = 1.0 + np.sqrt(1.0 + txs * txs + tys * tys + tzs * tzs)
        vxs, vys, vzs = _boris_rotate_3d(vxs, vys, vzs, txs / rs, tys / rs, tzs / rs)

        v2s = vxs * vxs + vys * vys + vzs * vzs
        vpars = (vxs * Bxs + vys * Bys + vzs * Bzs) / Bmags
        vperp2s = np.maximum(0.0, v2s - vpars * vpars)

        orig = active_idx[sub]
        K_end[orig] = half_m * v2s
        mu_end[orig] = half_m * vperp2s / Bmags
        exit_step[orig] = step_next
        if mark_status:
            status[orig] = np.where(zs > z_s, 1, 2).astype(np.int8)

    for step in range(max_steps):
        if len(active_idx) == 0:
            break

        # 1. Magnetic field scaled by q*dt/(2*m): t = qm_hdt * B
        np.multiply(z, c_Bxy * qm_hdt, out=tmp)
        np.multiply(x, tmp, out=tx)
        np.multiply(y, tmp, out=ty)
        np.multiply(z, z, out=tmp2)
        np.multiply(tmp2, inv_L2, out=tz)
        tz += 1.0
        tz *= (B0 * qm_hdt)

        # 2. Electric field and first half kick
        if has_wave:
            np.multiply(tmp2, -inv_4sig2, out=psi)
            np.exp(psi, out=psi)
            np.multiply(x, k_perp, out=th)
            th += theta0
            th -= w_dt * step
            np.sin(th, out=ex)
            ex *= psi
            ex *= (E0 * qm_hdt)
            vx += ex
            if include_Ez:
                np.cos(th, out=ez)
                ez *= psi
                ez *= z
                ez *= (E0_over_kperp * qm_hdt * inv_2sig2)
                vz += ez

        # 3. 3D Boris rotation: v' = v^- + v^- x t, v^+ = v^- + v' x s
        np.multiply(tx, tx, out=fac)
        np.multiply(ty, ty, out=tmp)
        fac += tmp
        np.multiply(tz, tz, out=tmp)
        fac += tmp
        fac += 1.0
        np.divide(2.0, fac, out=fac)

        # vpx = vx + vy*tz - vz*ty
        np.multiply(vy, tz, out=vpx)
        np.multiply(vz, ty, out=tmp)
        vpx -= tmp
        vpx += vx
        # vpy = vy + vz*tx - vx*tz
        np.multiply(vz, tx, out=vpy)
        np.multiply(vx, tz, out=tmp)
        vpy -= tmp
        vpy += vy
        # vpz = vz + vx*ty - vy*tx
        np.multiply(vx, ty, out=vpz)
        np.multiply(vy, tx, out=tmp)
        vpz -= tmp
        vpz += vz

        # s = fac * t (overwrite tx, ty, tz with sx, sy, sz)
        tx *= fac
        ty *= fac
        tz *= fac

        # vx += vpy*sz - vpz*sy
        np.multiply(vpy, tz, out=tmp)
        np.multiply(vpz, ty, out=tmp2)
        tmp -= tmp2
        vx += tmp
        # vy += vpz*sx - vpx*sz
        np.multiply(vpz, tx, out=tmp)
        np.multiply(vpx, tz, out=tmp2)
        tmp -= tmp2
        vy += tmp
        # vz += vpx*sy - vpy*sx
        np.multiply(vpx, ty, out=tmp)
        np.multiply(vpy, tx, out=tmp2)
        tmp -= tmp2
        vz += tmp

        # 4. Second half electric kick
        if has_wave:
            vx += ex
            if include_Ez:
                vz += ez

        # 5. Position drift
        np.multiply(vx, dt, out=tmp)
        x += tmp
        np.multiply(vy, dt, out=tmp)
        y += tmp
        np.multiply(vz, dt, out=tmp)
        z += tmp

        if track_max_z:
            orig_alive = active_idx[alive]
            max_z_per_particle[orig_alive] = np.maximum(max_z_per_particle[orig_alive], z[alive])

        # 6. Exact single-step exit detection
        exited_mask = alive & ((z > z_s) | (z < -z_s))
        if np.any(exited_mask):
            sub = np.flatnonzero(exited_mask)
            _finalize_subset(sub, step + 1, mark_status=True)
            alive[sub] = False
            x[sub] = 0.0
            y[sub] = 0.0
            z[sub] = 0.0
            vx[sub] = 0.0
            vy[sub] = 0.0
            vz[sub] = 0.0
            n_dead += len(sub)

            if n_dead >= max(256, len(active_idx) // 8) or n_dead == len(active_idx):
                keep = alive
                x = x[keep].copy()
                y = y[keep].copy()
                z = z[keep].copy()
                vx = vx[keep].copy()
                vy = vy[keep].copy()
                vz = vz[keep].copy()
                theta0 = theta0[keep].copy()
                active_idx = active_idx[keep].copy()
                alive = np.ones(len(active_idx), dtype=bool)
                n_dead = 0
                if len(active_idx) > 0:
                    (
                        tx, ty, tz, fac,
                        vpx, vpy, vpz,
                        psi, th, ex, ez,
                        tmp, tmp2,
                    ) = _allocate_scratch(len(active_idx))

    # Finalize any particles still inside at the time cap (status stays 0 = capped)
    if len(active_idx) > 0 and np.any(alive):
        rem = np.flatnonzero(alive)
        _finalize_subset(rem, max_steps, mark_status=False)

    dK = K_end - K0
    uncapped = (status != 0)
    n_trans = int(np.sum(status == 1))
    n_refl = int(np.sum(status == 2))
    n_cap = int(np.sum(status == 0))

    f_trans = n_trans / n_tot
    f_refl = n_refl / n_tot
    f_cap = n_cap / n_tot

    # Flux-weighted mean <Delta K>/T excluding capped ions + cluster-robust SE over velocity samples
    n_uncap = n_trans + n_refl
    if n_uncap > 0:
        dK_uncap = dK[uncapped]
        mean_dK_J = float(np.mean(dK_uncap))
        mean_dK2_J2 = float(np.mean(dK_uncap * dK_uncap))

        dK_mat = dK.reshape(n_v_eff, n_phase)
        u_mat = uncapped.reshape(n_v_eff, n_phase)
        S_i = np.sum(np.where(u_mat, dK_mat, 0.0), axis=1)
        w_i = np.sum(u_mat, axis=1).astype(np.float64)
        w_tot = float(np.sum(w_i))
        if n_v_eff > 1 and w_tot > 0.0:
            resid = S_i - mean_dK_J * w_i
            se_dK_J = float(math.sqrt((n_v_eff / (n_v_eff - 1.0)) * float(np.dot(resid, resid))) / w_tot)
        else:
            se_dK_J = 0.0
    else:
        mean_dK_J = float("nan")
        mean_dK2_J2 = float("nan")
        se_dK_J = float("nan")

    # Also record mean including capped ions (diagnostic only)
    mean_dK_all_J = float(np.mean(dK))
    rel_dK_all = np.abs(dK) / np.maximum(K0, 1e-300)
    max_abs_rel_dK = float(np.max(rel_dK_all))

    trans_mask = (status == 1)
    if np.any(trans_mask):
        mu_rel_err = np.abs(mu_end[trans_mask] - mu0[trans_mask]) / np.maximum(mu0[trans_mask], 1e-300)
        max_rel_dmu_trans = float(np.max(mu_rel_err))
        mean_exit_Tp_trans = float(np.mean(exit_step[trans_mask]) / steps_per_Tp)
    else:
        max_rel_dmu_trans = float("nan")
        mean_exit_Tp_trans = float("nan")

    res: dict[str, Any] = {
        "n_v": n_v_eff,
        "n_phi": n_phi,
        "n_x": n_x,
        "n_particles": n_tot,
        "steps_per_Tp": steps_per_Tp,
        "max_steps": max_steps,
        "dt": dt,
        "T_p": T_p,
        "B0": B0,
        "L": L,
        "sigma_z": sigma_z,
        "z_s": z_s,
        "z_s_over_sigma": z_s_over_sigma,
        "omega": omega,
        "k_perp": k_perp,
        "E0": E0,
        "mean_dK_J": mean_dK_J,
        "se_dK_J": se_dK_J,
        "mean_dK_over_T": mean_dK_J / T_J,
        "se_dK_over_T": se_dK_J / T_J,
        "mean_dK2_over_T2": mean_dK2_J2 / (T_J * T_J),
        "mean_dK_all_over_T": mean_dK_all_J / T_J,
        "frac_transmitted": f_trans,
        "frac_reflected": f_refl,
        "frac_capped": f_cap,
        "mean_exit_Tp_trans": mean_exit_Tp_trans,
        "max_abs_rel_dK": max_abs_rel_dK,
        "max_rel_dmu_transmitted": max_rel_dmu_trans,
    }
    if track_max_z:
        res["max_z_per_particle"] = max_z_per_particle
        res["status"] = status
        res["K0"] = K0
        res["K_end"] = K_end
        res["mu0"] = mu0
        res["mu_end"] = mu_end
    return res
