"""Tests for the axial eigenmode solver (``opentrap.axial_eigen``).

Analytic anchor: for ``omega_0(k) = w00 + a k^2 / 2`` and constant ``omega_b`` the problem is a
(complex) harmonic oscillator with

    omega_n = w00 + (2 n + 1) * sqrt(a * omega_b / 2) / L,
    psi^_0(k) = exp(-k^2 / (2 kappa^2)),   1 / kappa^2 = L * sqrt(a / (2 omega_b)),

with the square roots on the principal branch (decaying ground state).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from opentrap.axial_eigen import LocalBranch, axial_grid, axial_operator, solve_axial_modes, trace_local_branch
from opentrap.disp_em import ElectromagneticDispersion
from opentrap.disp_es import DispersionSpecies
from opentrap.dist import SeparableGaussianRing
from opentrap.scan import build_pb11_reactor_entries
from opentrap.species import C_LIGHT


def _oscillator_branch(w00: complex, a: complex, omega_b: complex, k_max: float, n_k: int) -> LocalBranch:
    dk = k_max / n_k
    k = (np.arange(n_k) + 0.5) * dk
    return LocalBranch(
        k_perp=1.0,
        B0=1.0,
        dk=dk,
        k_par=k,
        omega=w00 + 0.5 * a * k * k,
        omega_b=np.full(n_k, omega_b, dtype=np.complex128),
        converged=np.ones(n_k, dtype=bool),
    )


@pytest.mark.parametrize(
    "a",
    [2.0e-3 + 0.0j, (0.4 - 2.0j) * 1e-3, (-0.3 - 1.5j) * 1e-3],
    ids=["real_well", "complex_well", "anti_well_with_damping"],
)
def test_harmonic_oscillator_levels(a: complex) -> None:
    w00, omega_b, L = 3.5 + 0.012j, 3.6 + 0.0j, 5.0
    branch = _oscillator_branch(w00, a, omega_b, k_max=40.0, n_k=3200)
    step = np.sqrt(a * omega_b / 2.0) / L  # principal branch
    grid = axial_grid(branch, L, b_valid=0.16)
    for ordering in ("weyl", "zfz"):       # identical when omega_b does not depend on k
        H, _ = axial_operator(branch, L, grid, ordering=ordering)
        vals = np.linalg.eigvals(H)
        for n in range(4):
            err = np.min(np.abs(vals - (w00 + (2 * n + 1) * step)))
            assert err < 2e-5 * abs(step), (ordering, n, err / abs(step))


def test_ground_state_diagnostics_match_analytic() -> None:
    w00, a, omega_b, L = 1.0e9 + 1.2e7j, (0.4 - 2.0j) * 1e6, 3.6e9 + 0.0j, 5.0
    branch = _oscillator_branch(w00, a, omega_b, k_max=40.0, n_k=3200)
    modes = solve_axial_modes(branch, L, b_valid=0.16, n_keep=2)
    ground = modes[0]
    step = np.sqrt(a * omega_b / 2.0) / L
    assert abs(ground.omega - (w00 + step)) < 2e-5 * abs(step)
    assert ground.parity == "even" and modes[1].parity == "odd"
    assert abs(modes[1].omega - (w00 + 3 * step)) < 2e-5 * abs(step)
    assert ground.rayleigh_residual < 1e-12
    assert ground.edge_weight_k < 1e-9 and ground.edge_weight_z < 1e-9

    inv_kappa2 = L * np.sqrt(a / (2.0 * omega_b))            # psi^ = exp(-k^2 inv_kappa2 / 2)
    k2_mean = 1.0 / (2.0 * inv_kappa2.real)                  # <k^2> of |psi^|^2
    z2_mean = abs(inv_kappa2) ** 2 * k2_mean                 # <z^2> of |psi|^2
    assert ground.k_rms == pytest.approx(math.sqrt(k2_mean), rel=1e-6)
    assert ground.sigma_z == pytest.approx(math.sqrt(z2_mean), rel=1e-6)
    # Spectral weight beyond the light line, against the analytic spectrum on the same grid.
    spec = np.exp(-inv_kappa2.real * ground.k ** 2)
    k_c = ground.omega.real / C_LIGHT
    assert 1.0 < k_c < 5.0
    assert ground.frac_subluminal == pytest.approx(float(spec[np.abs(ground.k) > k_c].sum() / spec.sum()), abs=1e-6)
    assert 0.05 < ground.frac_subluminal < 0.5
    # The global growth rate is the spectrum average of the local one plus the field term.
    assert ground.omega.imag == pytest.approx(ground.mean_omega0.imag + ground.field_term.imag, rel=1e-10)


def test_growth_rising_along_the_field_line_stays_well_posed() -> None:
    # Im(omega_b) > 0: the local growth rate rises with |z|.  The bounded box keeps the problem
    # well-posed and the ground state is still the analytic complex-oscillator one.
    w00, a, omega_b, L = 3.5 + 0.012j, (0.4 - 2.0j) * 1e-3, 3.6 + 0.05j, 5.0
    branch = _oscillator_branch(w00, a, omega_b, k_max=40.0, n_k=3200)
    modes = solve_axial_modes(branch, L, b_valid=0.16, n_keep=1)
    step = np.sqrt(a * omega_b / 2.0) / L
    assert abs(modes[0].omega - (w00 + step)) < 2e-5 * abs(step)


def test_modes_leaning_on_the_box_are_rejected() -> None:
    # Growth rate rising towards large k_par: the "most unstable" eigenvectors sit on the edge of
    # the wavenumber range and must not be reported as modes of the plasma.
    branch = _oscillator_branch(3.5 + 0.0j, (2.0 + 0.5j) * 1e-3, 3.6 + 0.0j, k_max=20.0, n_k=1600)
    grid = axial_grid(branch, 5.0, b_valid=0.16)
    H, _ = axial_operator(branch, 5.0, grid)
    raw = np.linalg.eigvals(H)
    top = raw[np.argmax(raw.imag)]
    modes = solve_axial_modes(branch, 5.0, b_valid=0.16)
    assert all(m.edge_weight_k <= 1e-4 and m.edge_weight_z <= 1e-4 for m in modes)
    assert all(abs(m.omega - top) > 1e-6 for m in modes)
    assert all(m.rayleigh_residual < 1e-10 for m in modes)


@pytest.fixture(scope="module")
def ring_n7_branch() -> tuple[ElectromagneticDispersion, LocalBranch, complex, float]:
    B0 = 10.0
    e_base = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="gaussian_ring")
    sp_a = e_base[-1].species
    dist = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.50, n_perp=200, match_mean_energy=True)
    entries = e_base[:-1] + [DispersionSpecies(sp_a, dist=dist)]
    em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    sp_p = entries[0].species
    Om_p, rho_p = sp_p.omega_c(B0), sp_p.rho_t(B0)
    # Published Stage 2A full-EM mode: ring_2p9_true, n = 7.
    k_perp = 2.8203 / rho_p
    seed = complex(3.52575, 0.0230) * Om_p
    w_seed = em.solve_root(seed, k_perp, 0.3, sv_tol=1e-10).omega
    branch = trace_local_branch(em, w_seed, k_perp, 0.3, k_par_max=6.0, n_k=24, b_stride=6)
    return em, branch, w_seed, Om_p


def test_traced_branch_is_the_local_root(ring_n7_branch) -> None:
    em, branch, w_seed, Om_p = ring_n7_branch
    assert branch.converged.all()
    # Every tabulated point is a converged root of the solver it came from.
    for j in (0, 7, 23):
        r = em.solve_root(branch.omega[j], branch.k_perp, float(branch.k_par[j]), sv_tol=1e-10)
        assert r.converged
        assert abs(r.omega - branch.omega[j]) < 1e-9 * abs(r.omega)
    # The branch passes through the seed: omega is even and smooth in k_par, so the grid point next
    # to k_par = 0.3 differs from the seed only at second order in the offset.
    j = int(np.argmin(np.abs(branch.k_par - 0.3)))
    assert abs(branch.omega[j] - w_seed) < 2e-4 * Om_p


def test_power_rates_close_the_local_energy_balance(ring_n7_branch) -> None:
    _, branch, _, Om_p = ring_n7_branch
    total = sum(branch.rates.values())
    assert np.max(np.abs(total + branch.omega.imag)) < 1e-7 * Om_p
    # Alphas drive (negative rate) wherever the mode grows.
    growing = branch.omega.imag > 0
    assert growing.any()
    assert np.all(branch.rates["alpha"][growing] < 0)
    # Above the light line the electron response is purely reactive in the cutoff model.
    superluminal = branch.k_par < branch.omega.real / C_LIGHT
    assert np.max(np.abs(branch.rates_res["e"][superluminal])) < 1e-9 * Om_p


def test_field_derivative_tracks_the_cyclotron_frequency(ring_n7_branch) -> None:
    em, branch, _, _ = ring_n7_branch
    # The mode frequency scales almost in proportion to the field strength.
    ratio = branch.omega_b.real / branch.omega.real
    assert np.all((ratio > 0.9) & (ratio < 1.15)), ratio
    # Step-size check of the central difference at one point.
    from opentrap.axial_eigen import solve_local_root, with_field

    j, db = 6, 4.0e-3
    w_p, ok_p = solve_local_root(with_field(em, em.B0 * (1 + db)), branch.omega[j] * (1 + db), branch.k_perp, float(branch.k_par[j]))
    w_m, ok_m = solve_local_root(with_field(em, em.B0 * (1 - db)), branch.omega[j] * (1 - db), branch.k_perp, float(branch.k_par[j]))
    assert ok_p and ok_m
    assert abs((w_p - w_m) / (2 * db) - branch.omega_b[j]) < 2e-3 * abs(branch.omega_b[j])
