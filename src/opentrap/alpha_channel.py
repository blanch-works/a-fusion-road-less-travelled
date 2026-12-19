"""Fusion alphas in a prescribed trapped wave of the paraxial mirror (Stage 3A' Task S6a).

Question.  Gate G6b was read at the amplitude at which a wave carries a given share of the alpha power.
Which wave the alphas feed, and how much of their energy a wave can take, is decided by what the waves
do to the alphas.  This module holds the analytic part; the particles are followed by
``opentrap.multibounce`` (same field, same wave, species ``alpha``).

First-order kick.  A wave ``phi = (E0 / k) psi(z) cos(k x + theta0 - omega t)`` with ``omega`` near the
``n``-th alpha harmonic changes the energy of an alpha on one pass through the layer by

    dK = q E0 (omega / k) J_n(k rho) sin(Phi_0) I_t ,
    I_t = int psi(z(t)) cos(Phi(t) - Phi_0) dt ,     dPhi/dt = n Omega_0 (z^2 / L^2 - delta) ,

``delta = omega / (n Omega_0) - 1`` (derivation: ``dK = q int d(phi)/dt|_partial dt``, Bessel expansion of
the wave phase at the gyrating ion, the resonant term kept; the other harmonics are detuned by
``Omega_alpha`` and average out over the transit).  Along the unperturbed orbit ``z = z_t sin(w_b t)``,
``w_b = v_perp0 / L``, ``z_t = v_par0 / w_b``, the phase is known in closed form.  For ``delta > 0`` the
alpha meets the resonance ``omega = n Omega(z)`` twice per pass, at ``z = +- L sqrt(delta)``, and the two
contributions interfere (an Airy pattern in ``v_par0``).

The kick is perpendicular: it changes the magnetic moment at the resonance, ``d mu = dK / B_res``, so the
midplane-equivalent parallel energy changes by ``delta dK`` only.  A wave therefore moves alphas in
``K_perp`` at fixed ``K_par``, and all waves of this kind share the same diffusion paths; they differ in
the weight ``J_n^2(k rho) I_t^2`` along the path.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import jv

from .species import make_species
from .testparticle import B0_REF, PartBCase

ALPHA_SAMPLING_T_EV = 1.45e6      # temperature of the sampling ensemble only (mean energy 2.9 MeV); not a physical T


def alpha_case(name: str, omega_over_Omp: float, k_perp: float, L: float, sigma_z: float, harmonic_n: int,
               E0_ref: float = 1.0e5, T_sample_eV: float = ALPHA_SAMPLING_T_EV, B0: float = B0_REF) -> PartBCase:
    """Alphas in the wave of an alpha-harmonic branch; amplitudes are in units of ``E0_ref`` [V/m]."""
    return PartBCase(name=name, species_name="alpha", density=1.0e18, omega_over_Omp=omega_over_Omp, k_perp=k_perp,
                     L=L, sigma_z=sigma_z, W_tot_over_W_E=float("nan"), gamma_e_over_Omp=float("nan"),
                     E0_sat=E0_ref, B0=B0, T_eV=T_sample_eV, j_res=2 * int(harmonic_n))


def alpha_frequencies(case: PartBCase, harmonic_n: int, ion: tuple[float, float] | None = None) -> dict[str, float]:
    """Wave frequency, alpha cyclotron frequency at the midplane and the offset ``delta`` from the harmonic.

    ``ion = (mass [kg], charge [C])`` puts another ion in the alpha's place (one with nearly the same
    charge-to-mass ratio: its harmonic ``n`` is then the one next to the wave); ``Om_alpha`` and ``delta``
    are that ion's.
    """
    proton = make_species("p", 1.0e18, T_eV=case.T_eV, mass_mode="real")
    if ion is None:
        alpha = make_species("alpha", 1.0e18, T_eV=case.T_eV, mass_mode="real")
        mass, charge, om_a = alpha.mass, alpha.charge, alpha.omega_c(case.B0)
    else:
        mass, charge = float(ion[0]), float(ion[1])
        om_a = charge * case.B0 / mass
    omega = case.omega_over_Omp * proton.omega_c(case.B0)
    delta = omega / (harmonic_n * om_a) - 1.0
    return {"omega": omega, "Om_alpha": om_a, "delta": delta, "mass": mass, "charge": charge,
            "z_res": case.L * math.sqrt(delta) if delta > 0.0 else float("nan")}


C_LIGHT = 299792458.0


def transit_integral(case: PartBCase, harmonic_n: int, v_perp0: np.ndarray, v_par0: np.ndarray,
                     z_cut_over_sigma: float = 7.0, n_quad: int = 6001, relativistic: bool = False,
                     shelf: float | None = None, v_shelf_floor: float = 3.0e4,
                     ion: tuple[float, float] | None = None) -> np.ndarray:
    """``I_t`` [s] for midplane velocities ``(v_perp0, v_par0)`` (arrays of equal shape), by quadrature.

    Quadrature in the bounce angle ``theta`` (``z = z_t sin(theta)``, ``t = theta / w_b``) over the part of
    the half bounce inside ``|z| < z_cut``; an alpha that turns inside the wave is integrated from turning
    point to turning point.  ``relativistic`` adds ``K / (m c^2)`` to ``delta`` (the cyclotron frequency of
    an alpha of energy ``K`` is lower by that fraction; the particle kernel is non-relativistic).

    ``shelf``: the field follows the parabola only up to ``1 + shelf`` times its midplane value and is flat
    beyond, ``b - 1 = min(z^2 / L^2, shelf)``, out to at least ``z_cut``.  Inside ``|z| < z_s = L sqrt(shelf)``
    orbit and phase are unchanged.  On the shelf the alpha moves at the constant speed
    ``v_s = sqrt(v_par0^2 - shelf v_perp0^2)`` and the phase advances at the constant rate
    ``n Omega_0 (shelf - delta)``; an alpha with ``v_par0^2 < shelf v_perp0^2`` turns inside the parabola.
    ``v_s`` is floored at ``v_shelf_floor`` (the pass of an alpha that almost stops on the shelf is not a
    perturbative kick).  The envelope stays the Gaussian of the case: the change of the mode's own shape in
    such a field is not in here.  ``ion``: see ``alpha_frequencies``.
    """
    fr = alpha_frequencies(case, harmonic_n, ion)
    v_perp0, v_par0 = np.broadcast_arrays(np.asarray(v_perp0, dtype=float), np.asarray(v_par0, dtype=float))
    shape = v_perp0.shape
    vp, vl = v_perp0.reshape(-1, 1), np.abs(v_par0).reshape(-1, 1)
    z_cut = z_cut_over_sigma * case.sigma_z
    z_in = z_cut if shelf is None else min(z_cut, case.L * math.sqrt(shelf))
    w_b = vp / case.L
    z_t = np.maximum(vl / w_b, 1e-12)
    theta_c = np.arcsin(np.minimum(1.0, z_in / z_t))
    theta = theta_c * np.linspace(-1.0, 1.0, int(n_quad))[None, :]
    delta = fr["delta"] + (0.5 * (vp * vp + vl * vl) / C_LIGHT ** 2 if relativistic else 0.0)
    n_om = harmonic_n * fr["Om_alpha"]

    def core_phase(th: np.ndarray) -> np.ndarray:
        # Phi - Phi_0 = (n Om0 / w_b) [ (z_t^2 / L^2) (theta/2 - sin(2 theta)/4) - delta theta ]
        return n_om / w_b * ((z_t / case.L) ** 2 * (0.5 * th - 0.25 * np.sin(2.0 * th)) - delta * th)

    integrand = np.exp(-(z_t * np.sin(theta) / (2.0 * case.sigma_z)) ** 2) * np.cos(core_phase(theta))
    d_theta = 2.0 * theta_c[:, 0] / (n_quad - 1)
    out = (integrand.sum(axis=1) - 0.5 * (integrand[:, 0] + integrand[:, -1])) * d_theta / w_b[:, 0]
    if shelf is not None and z_in < z_cut:
        v_s2 = vl * vl - shelf * vp * vp
        reaches = v_s2[:, 0] > 0.0
        v_s = np.sqrt(np.maximum(v_s2, v_shelf_floor ** 2))
        zz = z_in + (z_cut - z_in) * np.linspace(0.0, 1.0, int(n_quad))[None, :]
        phase_s = core_phase(theta_c) + n_om * (shelf - delta) * (zz - z_in) / v_s
        integrand = np.exp(-(zz / (2.0 * case.sigma_z)) ** 2) * np.cos(phase_s)
        dz = (z_cut - z_in) / (n_quad - 1)
        part = 2.0 * (integrand.sum(axis=1) - 0.5 * (integrand[:, 0] + integrand[:, -1])) * dz / v_s[:, 0]
        out = out + np.where(reaches, part, 0.0)
    return out.reshape(shape)


def kick_rms(case: PartBCase, harmonic_n: int, v_perp0: np.ndarray, v_par0: np.ndarray, E0: float,
             relativistic: bool = False, n_quad: int = 6001, shelf: float | None = None,
             ion: tuple[float, float] | None = None) -> np.ndarray:
    """Root mean square over the phases of the first-order energy kick of one pass [J]."""
    fr = alpha_frequencies(case, harmonic_n, ion)
    v_perp0 = np.asarray(v_perp0, dtype=float)
    k_rho = case.k_perp * v_perp0 / fr["Om_alpha"]
    amp = fr["charge"] * E0 * (fr["omega"] / case.k_perp) * jv(harmonic_n, k_rho) * transit_integral(
        case, harmonic_n, v_perp0, v_par0, relativistic=relativistic, n_quad=n_quad, shelf=shelf, ion=ion)
    return np.abs(amp) / math.sqrt(2.0)


def unit_kick_variance(case: PartBCase, harmonic_n: int, K_perp: np.ndarray, K_par: np.ndarray | float,
                       relativistic: bool = False, n_quad: int = 3001, shelf: float | None = None,
                       ion: tuple[float, float] | None = None) -> np.ndarray:
    """Kick variance per pass at a field of 1 V/m [J^2] for midplane energies ``K_perp``, ``K_par`` [J]."""
    mass = alpha_frequencies(case, harmonic_n, ion)["mass"]
    K_perp, K_par = np.broadcast_arrays(np.maximum(np.asarray(K_perp, dtype=float), 1e-30),
                                        np.asarray(K_par, dtype=float))
    return kick_rms(case, harmonic_n, np.sqrt(2.0 * K_perp / mass), np.sqrt(2.0 * K_par / mass), 1.0,
                    relativistic=relativistic, n_quad=n_quad, shelf=shelf, ion=ion) ** 2


def channelled_fraction_limit(mirror_ratio: float) -> float:
    """Largest share of the alpha birth power that waves of this kind can take, ``(2/3) sqrt(1 - 1/R)``.

    Isotropic birth at the midplane.  An alpha born with pitch cosine ``xi`` is trapped for
    ``xi^2 < 1 - 1/R``; pushed down in ``K_perp`` at fixed ``K_par`` it reaches the loss cone at
    ``K_perp = K_par / (R - 1)`` having given up the share ``1 - xi^2 R / (R - 1)`` of its energy.
    """
    return (2.0 / 3.0) * math.sqrt(1.0 - 1.0 / mirror_ratio)


# Unstable branches at mirror ratio 5, L = 10 m: fastest axial mode of each harmonic in
# findings/stage3a_axial_modes.json (case mirror_R5_flat, electron model cutoff_c, modes_by_L["10.0"]):
# omega / Omega_p, k_perp rho_p, sigma_z [m].  k_perp = 806.06 1/m for the n = 5 branch (the S3 case B5-L10).
K_PERP_PER_KRHO_P = 806.06 / 4.511
BRANCHES_R5_L10: dict[str, dict[str, float]] = {
    "n3": {"harmonic_n": 3, "omega_over_Omp": 1.51341, "k_perp_rho_p": 4.906, "sigma_z": 0.262},
    "n5": {"harmonic_n": 5, "omega_over_Omp": 2.52006, "k_perp_rho_p": 4.511, "sigma_z": 0.224},
    "n13": {"harmonic_n": 13, "omega_over_Omp": 6.55021, "k_perp_rho_p": 7.882, "sigma_z": 0.168},
}
MIRROR_RATIO_R5 = 5.0


def branch_case(name: str, species_name: str = "alpha", E0_ref: float = 1.0e5, T_eV: float | None = None,
                density: float = 1.0e18) -> PartBCase:
    """The wave of a branch of ``BRANCHES_R5_L10`` as a test-particle case for alphas or for a fuel-ion species."""
    b = BRANCHES_R5_L10[name]
    k_perp = b["k_perp_rho_p"] * K_PERP_PER_KRHO_P
    if species_name == "alpha":
        return alpha_case(f"A-{name}", b["omega_over_Omp"], k_perp, 10.0, b["sigma_z"], int(b["harmonic_n"]),
                          E0_ref=E0_ref, T_sample_eV=ALPHA_SAMPLING_T_EV if T_eV is None else T_eV)
    sp = make_species(species_name, density, T_eV=3.0e5, mass_mode="real")
    proton = make_species("p", 1.0e18, T_eV=3.0e5, mass_mode="real")
    # nearest second-order resonance 2 omega = j Omega_s met inside the trap (field above the midplane value)
    j = int(math.floor(2.0 * b["omega_over_Omp"] * proton.omega_c(B0_REF) / sp.omega_c(B0_REF)))
    return PartBCase(name=f"{species_name}-{name}", species_name=species_name, density=density,
                     omega_over_Omp=b["omega_over_Omp"], k_perp=k_perp, L=10.0, sigma_z=b["sigma_z"],
                     W_tot_over_W_E=float("nan"), gamma_e_over_Omp=float("nan"), E0_sat=E0_ref,
                     T_eV=3.0e5 if T_eV is None else T_eV, j_res=max(j, 1))


# ---------------------------------------------------------------------------------------------------------
# Quasilinear model of one alpha class (fixed midplane parallel energy)
#
# One pass changes K_perp by a kick of zero mean over the phases and variance V(K_perp) = sum_j V_j.  The
# pass map preserves the measure dK_perp at fixed K_par, so the number n(K_perp, t) of alphas obeys
#     dn/dt = d/dK [ D d(nu_b n)/dK ] ,   D = V / 2 ,   nu_b = v_perp / (pi L)  (passes per second),
# absorbing at the loss cone K_lc = K_par / (R - 1).  The energy the alphas hand to wave j per second is
#     P_j = int D_j d(nu_b n)/dK dK ,
# and in a steady state fed at K_birth the share of wave j is the average of V_j / V over the path from
# K_birth down to K_lc, whatever the amplitudes do to the time scale.
# ---------------------------------------------------------------------------------------------------------


def path_shares(K_grid: np.ndarray, variances: list[np.ndarray], K_lc: float, K_birth: float) -> np.ndarray:
    """Energy each wave receives from an alpha driven from ``K_birth`` to the loss cone at ``K_lc`` [same unit as K].

    ``variances[j]`` is the kick variance of wave ``j`` on ``K_grid`` (any common unit).  The sum of the
    shares is ``K_birth - K_lc``.
    """
    K_grid = np.asarray(K_grid, dtype=float)
    if K_birth <= K_lc:
        return np.zeros(len(variances))
    fine = np.linspace(K_lc, K_birth, 4001)
    parts = np.array([np.interp(fine, K_grid, np.asarray(v, dtype=float)) for v in variances])
    total = parts.sum(axis=0)
    frac = np.where(total > 0.0, parts / np.where(total > 0.0, total, 1.0), 1.0 / len(variances))
    dK = fine[1] - fine[0]
    return (frac.sum(axis=1) - 0.5 * (frac[:, 0] + frac[:, -1])) * dK


def ql_evolve(K_edges: np.ndarray, D_parts: np.ndarray, nu_b: np.ndarray, K_birth: float, t_grid: np.ndarray,
              steps_per_interval: int = 40) -> dict[str, np.ndarray]:
    """One alpha released at ``K_birth``: survival, mean energy change and work on each wave against time.

    Finite volumes on the cells between ``K_edges`` (uniform; the first edge is the absorbing loss cone, the
    last a reflecting lid).  ``D_parts[j, i]`` is ``V_j / 2`` at edge ``i`` (per pass) and ``nu_b[c]`` the pass
    rate in cell ``c``.  Backward Euler with ``steps_per_interval`` steps between the output times.  Returns
    ``survival``, ``dK`` (mean energy change of the alpha, absorbed ones counted with their exit energy)
    and ``work`` (``work[j, k]``: mean energy received by wave ``j`` up to ``t_grid[k]``; ``-dK`` is its sum).
    """
    from scipy.sparse import diags, identity
    from scipy.sparse.linalg import splu

    K_edges = np.asarray(K_edges, dtype=float)
    D_parts = np.asarray(D_parts, dtype=float)
    n_c = len(K_edges) - 1
    h = K_edges[1] - K_edges[0]
    centres = 0.5 * (K_edges[:-1] + K_edges[1:])
    D = D_parts.sum(axis=0)
    # flux through edge i (downward positive): D_i (u_i - u_{i-1}) / h with u = nu_b n / h; at the loss cone
    # the cell value falls to zero over half a cell; no flux through the lid
    lower = D[1:-1] / h ** 2                                        # couples cell c to c-1, c = 1..n_c-1
    main = np.zeros(n_c)
    main[1:] -= lower
    main[:-1] -= lower
    main[0] -= 2.0 * D[0] / h ** 2
    A = diags([lower, main, lower], [-1, 0, 1], format="csc") @ diags(nu_b, 0, format="csc")
    n = np.zeros(n_c)
    c0 = int(np.clip(np.searchsorted(K_edges, K_birth) - 1, 0, n_c - 1))
    n[c0] = 1.0
    t_grid = np.asarray(t_grid, dtype=float)
    survival, dK, work = np.ones(len(t_grid)), np.zeros(len(t_grid)), np.zeros((len(D_parts), len(t_grid)))
    w_acc = np.zeros(len(D_parts))
    K_start = centres[c0]
    lu, dt_last = None, None
    for k in range(1, len(t_grid)):
        dt = (t_grid[k] - t_grid[k - 1]) / steps_per_interval
        if lu is None or abs(dt - dt_last) > 1e-12 * dt:
            lu, dt_last = splu((identity(n_c, format="csc") - dt * A).tocsc()), dt
        for _ in range(steps_per_interval):
            n = lu.solve(n)
            u = nu_b * n
            # energy per second through each edge: flux times the distance between cell centres (half a
            # cell at the loss cone, where the flux is 2 D u_0 / h^2)
            grad = np.concatenate(([u[0]], np.diff(u)))
            w_acc += dt * (D_parts[:, :-1] * grad[None, :]).sum(axis=1) / h
        survival[k] = n.sum()
        dK[k] = float(np.dot(centres, n)) + (1.0 - survival[k]) * K_edges[0] - K_start
        work[:, k] = w_acc
    return {"survival": survival, "dK": dK, "work": work}


# ---------------------------------------------------------------------------------------------------------
# Which wave receives the alpha power (strong diffusion: every confined alpha is driven to the loss cone
# before it slows down)
# ---------------------------------------------------------------------------------------------------------


def birth_paths(branches: list[tuple[PartBCase, int]], K_birth: np.ndarray, weight_K: np.ndarray, mirror_ratio: float,
                n_xi: int = 48, n_path: int = 160, relativistic: bool = False, n_quad: int = 2001) -> dict[str, np.ndarray]:
    """Diffusion paths of an isotropic birth population and the unit kick variance of each wave along them.

    ``K_birth`` [J] with number weights ``weight_K`` (any normalisation) is the birth spectrum; the pitch is
    sampled at ``n_xi`` midpoints of ``xi = |v_par| / v`` (uniform for isotropic births).  A birth with
    ``K_perp <= K_par / (R - 1)`` is in the loss cone and gives nothing.  Returns ``K_perp0``, ``K_par``,
    ``K_lc``, ``weight`` (number weights of the confined births; all births, confined or not, sum to 1),
    ``mean_K_birth`` [J], ``path`` (``[sample, point]``, from the loss cone to the birth energy) and ``var``
    (``[wave, sample, point]``, kick variance per pass at 1 V/m).
    """
    K_birth = np.asarray(K_birth, dtype=float)
    wK = np.asarray(weight_K, dtype=float) / np.sum(weight_K)
    xi = (np.arange(n_xi) + 0.5) / n_xi
    KK, XI = np.meshgrid(K_birth, xi, indexing="ij")
    W = np.broadcast_to(wK[:, None] / n_xi, KK.shape)
    K_par, K_perp0 = (KK * XI ** 2).ravel(), (KK * (1.0 - XI ** 2)).ravel()
    K_lc = K_par / (mirror_ratio - 1.0)
    conf = K_perp0 > K_lc
    K_par, K_perp0, K_lc, w = K_par[conf], K_perp0[conf], K_lc[conf], W.ravel()[conf]
    frac = np.linspace(0.0, 1.0, n_path)
    path = K_lc[:, None] + (K_perp0 - K_lc)[:, None] * frac[None, :]
    var = np.empty((len(branches), len(w), n_path))
    for j, (case, n) in enumerate(branches):
        for i in range(len(w)):
            var[j, i] = unit_kick_variance(case, n, path[i], K_par[i], relativistic=relativistic, n_quad=n_quad)
    return {"K_perp0": K_perp0, "K_par": K_par, "K_lc": K_lc, "weight": w, "mean_K_birth": float(np.sum(wK * K_birth)),
            "path": path, "var": var}


def split_shares(paths: dict[str, np.ndarray], E0: np.ndarray) -> np.ndarray:
    """Fraction of the alpha birth power each wave receives, for wave field amplitudes ``E0`` [V/m].

    Along its path an alpha hands each energy step to the waves in proportion to their kick variances
    ``E0_j^2 var_j``; where every wave is dark the step is split evenly (it carries no weight worth
    arguing about unless all waves are dark over a stretch).  The shares add up to the channelled fraction,
    ``(2/3) sqrt(1 - 1/R)`` for isotropic births whatever the amplitudes.
    """
    E2 = np.asarray(E0, dtype=float) ** 2
    part = E2[:, None, None] * paths["var"]
    total = part.sum(axis=0)
    lit = total > 0.0
    frac = np.where(lit[None, :, :], part / np.where(lit, total, 1.0)[None, :, :], 1.0 / len(E2))
    step = (paths["K_perp0"] - paths["K_lc"]) / (frac.shape[2] - 1)
    integ = (frac.sum(axis=2) - 0.5 * (frac[:, :, 0] + frac[:, :, -1])) * step[None, :]
    return (integ * paths["weight"][None, :]).sum(axis=1) / paths["mean_K_birth"]
