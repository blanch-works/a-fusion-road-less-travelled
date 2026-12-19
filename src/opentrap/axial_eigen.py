"""Axially trapped eigenmodes of a long parabolic mirror, built from the local dispersion relation.

Model
-----
Near the midplane of a mirror with ``B(z) = B0 * b(z)``, ``b = 1 + z^2 / L^2``, a perturbation of
fixed perpendicular wavenumber obeys, to leading order in the WKB ordering,

    omega psi = omega_loc(k_par -> -i d/dz, z) psi,
    omega_loc(k_par, z) = omega_0(k_par) + omega_b(k_par) * z^2 / L^2,

where ``omega_0(k_par)`` is the complex root of the uniform-plasma dispersion relation at the
midplane field (the *whole* curve, not a Taylor expansion: the growth rate of the alpha-driven
modes is far from parabolic in ``k_par``) and ``omega_b = d omega_loc / d b`` is the shift of that
root with field strength.  ``omega_loc`` is measured to be linear in ``b - 1`` to better than one
part in a thousand over the axial extent of the modes, which is what makes this form sufficient.

The operator is built with the Weyl (symmetric) ordering,

    H = omega_0(k^) + [ z^2 f + 2 z f z + f z^2 ] / (4 L^2),    f = omega_b(k^),  k^ = -i d/dz,

on a pair of Fourier-conjugate grids: ``|z| <= Z`` and ``|k_par| <= K`` with ``dk = pi / Z`` and
``dz = pi / K``.  The axial box is not a numerical convenience but the statement of where the
model is valid: ``Z = L * sqrt(b_valid)``, the range of ``b - 1`` over which the linearity of
``omega_loc`` in ``b`` has been checked.  A mode is accepted only if it sits well inside the box.
(An unbounded parabolic model is ill-posed whenever ``Im omega_b > 0``: the local growth rate would
rise without limit along the field line and grid-scale junk at huge ``|z|`` would win.)

Exact consequence (Rayleigh quotient of an eigenvector, used as a self-check):

    omega = <omega_0(k)> + <field term>,    <omega_0> = sum_k |psi^(k)|^2 omega_0(k),

so the global growth rate is the spectrum-weighted local growth rate plus the (small) variation
of the local growth rate along the field line.  The other common ordering, ``z f z``, differs from
Weyl by ``f''(k) / (4 L^2)``; that difference is the same order as the terms the model drops, and
``solve_axial_modes(..., ordering='zfz')`` is provided to size it.

What this model leaves out (all flagged for the Stage 3A' design council):
  * radial structure and radial propagation (it is one-dimensional along the field line);
  * the factor ``d D / d omega`` varying across the mode (next order in the WKB expansion);
  * the change of the alpha distribution along the field line (``O(b - 1) ~ 1e-3`` here);
  * bounce-orbit effects for alphas that turn inside the mode (``v_par / v_perp < sigma_z / L``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Sequence

import numpy as np

from .disp_em import ElectromagneticDispersion
from .disp_es import ElectrostaticDispersion
from .species import C_LIGHT

Dispersion = ElectromagneticDispersion | ElectrostaticDispersion


# ---------------------------------------------------------------------------
# Local dispersion branch omega_0(k_par), omega_b(k_par) and species power rates
# ---------------------------------------------------------------------------


def with_field(disp: Dispersion, B_new: float) -> Dispersion:
    """Return a solver of the same kind and options as ``disp`` at magnetic field ``B_new``.

    The species entries (and so the velocity-space distributions) are shared, not copied.
    """
    if isinstance(disp, ElectromagneticDispersion):
        new: Dispersion = ElectromagneticDispersion(
            disp.entries, B_new, electron_landau_mode=disp.electron_landau_mode
        )
    else:
        new = ElectrostaticDispersion(
            disp.entries,
            B_new,
            electron_landau_mode=disp.electron_landau_mode,
            include_finite_beta_e=disp.include_finite_beta_e,
        )
    new.gyro_kernel = disp.gyro_kernel
    return new


def solve_local_root(disp: Dispersion, omega_guess: complex, k_perp: float, k_par: float) -> tuple[complex, bool]:
    """Uniform wrapper over the two solvers' ``solve_root``: returns ``(omega, converged)``."""
    if isinstance(disp, ElectromagneticDispersion):
        r_em = disp.solve_root(omega_guess, k_perp, k_par, sv_tol=1e-9, max_iter=60)
        return complex(r_em.omega), bool(r_em.converged)
    r_es = disp.solve_root(omega_guess, k_perp, k_par, rel_tol=1e-11, max_iter=60)
    return complex(r_es.omega), bool(r_es.converged)


@dataclass
class LocalBranch:
    """One root of the local dispersion relation followed along ``k_par`` at the midplane field.

    ``k_par`` is the cell-centred grid ``(j + 1/2) * dk``.  ``rates[s] = P_s / (2 (W_E + W_B))`` is
    the rate at which species ``s`` takes energy from the wave, in the same bookkeeping as the
    Stage 2A power balance (it includes the reversible sloshing energy of a growing wave), so that
    ``sum_s rates[s] = -Im omega`` exactly.  ``rates_res`` is the same with the susceptibilities
    evaluated at real frequency: the resonant, irreversible part.  Both are empty for the
    electrostatic solver.
    """

    k_perp: float
    B0: float
    dk: float
    k_par: np.ndarray
    omega: np.ndarray
    omega_b: np.ndarray
    converged: np.ndarray
    rates: dict[str, np.ndarray] = field(default_factory=dict)
    rates_res: dict[str, np.ndarray] = field(default_factory=dict)
    WB_over_WE: np.ndarray | None = None
    longitudinal_frac: np.ndarray | None = None
    kperp_exponent: float = 0.0
    c_light: float = C_LIGHT


def _march(
    disp: Dispersion,
    k_perp: float,
    k_from: float,
    w_from: complex,
    k_to: float,
    slope: complex,
    max_halvings: int = 5,
) -> tuple[complex, bool]:
    """Advance the root from ``k_from`` to ``k_to``, halving the step while the solver fails or jumps."""
    w_guess = w_from + slope * (k_to - k_from)
    w_new, ok = solve_local_root(disp, w_guess, k_perp, k_to)
    # A step is suspicious if the root moved much further than the extrapolation predicted.
    tol = max(20.0 * abs(slope * (k_to - k_from)), 2e-3 * abs(w_from))
    if ok and abs(w_new - w_guess) <= tol:
        return w_new, True
    if max_halvings <= 0:
        return w_new, ok
    k_mid = 0.5 * (k_from + k_to)
    w_mid, ok_mid = _march(disp, k_perp, k_from, w_from, k_mid, slope, max_halvings - 1)
    slope_mid = (w_mid - w_from) / (k_mid - k_from)
    w_end, ok_end = _march(disp, k_perp, k_mid, w_mid, k_to, slope_mid, max_halvings - 1)
    return w_end, bool(ok_mid and ok_end)


def trace_local_branch(
    disp: Dispersion,
    omega_seed: complex,
    k_perp: float,
    k_par_seed: float,
    *,
    k_par_max: float = 40.0,
    n_k: int = 320,
    db: float = 1.0e-3,
    b_stride: int = 4,
    kperp_exponent: float = 0.0,
    with_rates: bool = True,
) -> LocalBranch:
    """Follow one root along ``k_par`` and measure its shift with field strength.

    Parameters
    ----------
    omega_seed, k_par_seed:
        A converged root of ``disp`` at ``(k_perp, k_par_seed)`` (for example a published mode).
    k_par_max, n_k:
        The grid is ``k_j = (j + 1/2) * k_par_max / n_k``.
    db:
        Half-width of the central difference in ``b = B / B0`` used for ``omega_b``.
    b_stride:
        ``omega_b`` is evaluated on every ``b_stride``-th grid point and interpolated (it is smooth).
    kperp_exponent:
        ``k_perp`` is taken to vary along the field line as ``b ** kperp_exponent``:
        ``0`` holds it fixed, ``0.5`` follows a flux tube.
    """
    dk = k_par_max / n_k
    k = (np.arange(n_k) + 0.5) * dk
    omega = np.full(n_k, np.nan + 0j, dtype=np.complex128)
    conv = np.zeros(n_k, dtype=bool)

    i0 = int(np.argmin(np.abs(k - k_par_seed)))
    w0, ok0 = solve_local_root(disp, omega_seed, k_perp, k_par_seed)
    w_i0, ok_i0 = _march(disp, k_perp, k_par_seed, w0, float(k[i0]), 0j) if k[i0] != k_par_seed else (w0, ok0)
    omega[i0], conv[i0] = w_i0, bool(ok0 and ok_i0)

    for direction in (-1, +1):
        slope = 0j
        j = i0
        while 0 <= j + direction < n_k:
            jn = j + direction
            w_new, ok = _march(disp, k_perp, float(k[j]), complex(omega[j]), float(k[jn]), slope)
            omega[jn], conv[jn] = w_new, ok
            slope = (w_new - omega[j]) / (k[jn] - k[j])
            j = jn

    # Shift with field strength: central difference in b, optionally with k_perp following the field.
    idx_b = np.unique(np.concatenate((np.arange(0, n_k, max(1, b_stride)), [n_k - 1])))
    d_plus = with_field(disp, disp.B0 * (1.0 + db))
    d_minus = with_field(disp, disp.B0 * (1.0 - db))
    kp_plus = k_perp * (1.0 + db) ** kperp_exponent
    kp_minus = k_perp * (1.0 - db) ** kperp_exponent
    wb_coarse = np.empty(idx_b.size, dtype=np.complex128)
    ok_b = np.ones(idx_b.size, dtype=bool)
    for m, j in enumerate(idx_b):
        w_j = complex(omega[j])
        w_p, ok_p = solve_local_root(d_plus, w_j * (1.0 + db), kp_plus, float(k[j]))
        w_m, ok_m = solve_local_root(d_minus, w_j * (1.0 - db), kp_minus, float(k[j]))
        wb_coarse[m] = (w_p - w_m) / (2.0 * db)
        # The electron model switches at the light line k_par = Re(omega) / c; a difference that
        # straddles it is meaningless.  A root that hopped to another branch shows up as an
        # absurd derivative.
        sides = {float(k[j]) < w.real / C_LIGHT for w in (w_j, w_p, w_m)}
        near_line = abs(float(k[j]) - w_j.real / C_LIGHT) < 4.0 * db * w_j.real / C_LIGHT + dk
        ok_b[m] = bool(ok_p and ok_m and len(sides) == 1 and not near_line and abs(wb_coarse[m]) < 5.0 * abs(w_j))
    good = ok_b & conv[idx_b]
    if not np.any(good):
        raise RuntimeError("trace_local_branch: omega_b could not be evaluated anywhere on the branch")
    omega_b = np.interp(k, k[idx_b][good], wb_coarse[good].real) + 1j * np.interp(
        k, k[idx_b][good], wb_coarse[good].imag
    )

    rates: dict[str, np.ndarray] = {}
    rates_res: dict[str, np.ndarray] = {}
    wb_we: np.ndarray | None = None
    long_frac: np.ndarray | None = None
    if with_rates and isinstance(disp, ElectromagneticDispersion):
        names = [e.species.name for e in disp.entries]
        rates = {nm: np.zeros(n_k) for nm in names}
        rates_res = {nm: np.zeros(n_k) for nm in names}
        wb_we = np.zeros(n_k)
        long_frac = np.zeros(n_k)
        for j in range(n_k):
            w_j = complex(omega[j])
            info = disp.polarization_and_power(w_j, k_perp, float(k[j]))
            e_hat = info["e_hat"]
            norm = 1.0 + float(info["WB_over_WE"])  # type: ignore[arg-type]
            wb_we[j] = float(info["WB_over_WE"])  # type: ignore[arg-type]
            long_frac[j] = float(info["longitudinal_frac"])  # type: ignore[arg-type]
            for nm, val in info["P_over_2WE"].items():  # type: ignore[union-attr]
                rates[nm][j] = val / norm
            w_real = complex(w_j.real, 0.0)
            for nm, Q_s in disp.species_Q_tensors(w_real, k_perp, float(k[j])).items():
                q_eff = complex(np.vdot(e_hat, Q_s @ e_hat))
                rates_res[nm][j] = float((-1j * w_real * q_eff).real) / norm

    return LocalBranch(
        k_perp=float(k_perp),
        B0=float(disp.B0),
        dk=float(dk),
        k_par=k,
        omega=omega,
        omega_b=omega_b,
        converged=conv,
        rates=rates,
        rates_res=rates_res,
        WB_over_WE=wb_we,
        longitudinal_frac=long_frac,
        kperp_exponent=float(kperp_exponent),
    )


# ---------------------------------------------------------------------------
# Eigenmodes
# ---------------------------------------------------------------------------


@dataclass
class AxialGrid:
    """Fourier-conjugate grids of the axial problem (both symmetric about zero, half-cell offset)."""

    z: np.ndarray
    k: np.ndarray
    U: np.ndarray          # psi(z_m) = sum_j U[m, j] psi^(k_j), unitary
    Z_box: float
    K_box: float


@dataclass
class AxialMode:
    """One eigenmode of the axial problem, with its spectrum-weighted diagnostics."""

    omega: complex
    parity: str
    z: np.ndarray
    psi: np.ndarray                 # psi(z), normalised to sum |psi|^2 = 1
    k: np.ndarray
    psi_hat: np.ndarray             # psi^(k), same normalisation
    mean_omega0: complex            # <omega_0(k)>: spectrum-weighted local root
    field_term: complex             # contribution of the variation along the field line
    rayleigh_residual: float        # |omega - mean_omega0 - field_term| / |omega|
    k_rms: float                    # sqrt(<k_par^2>) [1/m]
    sigma_z: float                  # sqrt(<z^2>) [m]
    frac_subluminal: float          # spectral weight at |k_par| > Re(omega) / c
    edge_weight_k: float            # weight at |k_par| > 0.8 K (should be ~0)
    edge_weight_z: float            # weight at |z| > 0.8 Z (should be ~0)
    rates: dict[str, float] = field(default_factory=dict)       # spectrum-weighted P_s / (2 (W_E + W_B))
    rates_res: dict[str, float] = field(default_factory=dict)   # the same, resonant (irreversible) part


def _on_grid(branch: LocalBranch, values: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Even extension of a tabulated branch quantity onto signed wavenumbers (linear interpolation)."""
    ka = np.abs(k)
    if np.iscomplexobj(values):
        return np.interp(ka, branch.k_par, values.real) + 1j * np.interp(ka, branch.k_par, values.imag)
    return np.interp(ka, branch.k_par, values)


def axial_grid(branch: LocalBranch, L_mirror: float, b_valid: float = 0.04, k_max: float | None = None) -> AxialGrid:
    """Grids for a mirror of length scale ``L_mirror``: ``Z = L sqrt(b_valid)``, ``K <= k_max``."""
    k_table = float(branch.k_par[-1] + 0.5 * branch.dk)
    k_req = k_table if k_max is None else min(float(k_max), k_table)
    Z_box = L_mirror * math.sqrt(b_valid)
    n = 2 * int(math.floor(k_req * Z_box / math.pi))
    if n < 8:
        raise ValueError("axial_grid: box too small to hold a mode (increase b_valid, L_mirror or k_max)")
    dz = 2.0 * Z_box / n
    dk = math.pi / Z_box
    idx = np.arange(n) - n / 2 + 0.5
    z = idx * dz
    k = idx * dk
    U = np.exp(1j * np.outer(z, k)) / math.sqrt(n)
    return AxialGrid(z=z, k=k, U=U, Z_box=Z_box, K_box=0.5 * n * dk)


def axial_operator(
    branch: LocalBranch,
    L_mirror: float,
    grid: AxialGrid,
    ordering: str = "weyl",
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(H, H_field)`` in the ``z`` representation; ``H_field`` is the part that carries ``L``."""
    w0 = _on_grid(branch, branch.omega, grid.k)
    wb = _on_grid(branch, branch.omega_b, grid.k)
    U = grid.U
    A = (U * w0) @ U.conj().T
    F = (U * wb) @ U.conj().T
    z = grid.z
    zFz = (z[:, None] * F) * z[None, :]
    if ordering == "weyl":
        z2 = z * z
        field_op = 0.25 * (z2[:, None] * F + F * z2[None, :] + 2.0 * zFz)
    elif ordering == "zfz":
        field_op = zFz
    else:
        raise ValueError("ordering must be 'weyl' or 'zfz'")
    field_op = field_op / (L_mirror * L_mirror)
    return A + field_op, field_op


def _mode_diagnostics(
    branch: LocalBranch, grid: AxialGrid, H_field: np.ndarray, w: complex, v: np.ndarray
) -> AxialMode:
    v = v / np.linalg.norm(v)
    psi_hat = grid.U.conj().T @ v
    wk = np.abs(psi_hat) ** 2
    wz = np.abs(v) ** 2
    w0 = _on_grid(branch, branch.omega, grid.k)
    mean_w0 = complex(np.sum(wk * w0))
    field_term = complex(np.vdot(v, H_field @ v))
    # Parity under z -> -z (the grids are symmetric, so this is a reversal of the vector).
    overlap = complex(np.vdot(v, v[::-1]))
    parity = "even" if overlap.real > 0.5 else ("odd" if overlap.real < -0.5 else "mixed")
    k_c = abs(w.real) / branch.c_light
    return AxialMode(
        omega=complex(w),
        parity=parity,
        z=grid.z,
        psi=v,
        k=grid.k,
        psi_hat=psi_hat,
        mean_omega0=mean_w0,
        field_term=field_term,
        rayleigh_residual=abs(w - mean_w0 - field_term) / abs(w),
        k_rms=math.sqrt(float(np.sum(wk * grid.k ** 2))),
        sigma_z=math.sqrt(float(np.sum(wz * grid.z ** 2))),
        frac_subluminal=float(np.sum(wk[np.abs(grid.k) > k_c])),
        edge_weight_k=float(np.sum(wk[np.abs(grid.k) > 0.8 * grid.K_box])),
        edge_weight_z=float(np.sum(wz[np.abs(grid.z) > 0.8 * grid.Z_box])),
        rates={nm: float(np.sum(wk * _on_grid(branch, r, grid.k))) for nm, r in branch.rates.items()},
        rates_res={nm: float(np.sum(wk * _on_grid(branch, r, grid.k))) for nm, r in branch.rates_res.items()},
    )


def solve_axial_modes(
    branch: LocalBranch,
    L_mirror: float,
    *,
    b_valid: float = 0.04,
    k_max: float | None = None,
    ordering: str = "weyl",
    n_keep: int = 4,
    max_edge_weight: float = 1.0e-4,
) -> list[AxialMode]:
    """Return the most unstable axial eigenmodes (largest ``Im omega`` first).

    A mode is reported only if less than ``max_edge_weight`` of it lies in the outer 20% of the
    axial box or of the wavenumber range: anything else is leaning on the edge of the model.
    """
    if not np.all(np.isfinite(branch.omega)):
        raise ValueError("solve_axial_modes: the local branch has gaps (non-finite omega)")
    grid = axial_grid(branch, L_mirror, b_valid=b_valid, k_max=k_max)
    H, H_field = axial_operator(branch, L_mirror, grid, ordering=ordering)
    vals, vecs = np.linalg.eig(H)
    modes: list[AxialMode] = []
    for idx in np.argsort(-vals.imag):
        mode = _mode_diagnostics(branch, grid, H_field, complex(vals[idx]), vecs[:, idx])
        if mode.edge_weight_k > max_edge_weight or mode.edge_weight_z > max_edge_weight:
            continue
        modes.append(mode)
        if len(modes) >= n_keep:
            break
    return modes
