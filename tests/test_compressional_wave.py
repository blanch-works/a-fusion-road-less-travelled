"""A compressional wave from the wall at an even alpha harmonic (scripts/check_stage3a_compressional_wave.py)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("compressional_wave", REPO / "scripts" / "check_stage3a_compressional_wave.py")
cw = importlib.util.module_from_spec(_spec)
sys.modules["compressional_wave"] = cw
_spec.loader.exec_module(cw)

C = cw.C_LIGHT
MU0 = 4e-7 * np.pi


def test_a_cold_plasma_gives_the_cold_fast_wave():
    g = cw.gyro(10.0, 1e3)
    em, ent = cw.local_plasma(10.0, 1.0, 1e3)
    for x in (2.3, 2.6, 3.4):                                        # away from the proton harmonics
        w = x * g["Om_p"]
        k_par = 0.16 * w / C
        kc = cw.cold_kperp(ent, 10.0, w, k_par)
        rr = np.array(cw.real_roots(em, w, k_par, np.linspace(0.3, 1.7, 141) * kc))
        assert len(rr) == 1 and abs(rr[0] / kc - 1.0) < 0.01


def _fold(T_eV: float, lo: float, hi: float, want_roots_at_lo: bool) -> tuple[float, float, float]:
    """Bisect in ``x = omega / Omega_p`` for the place where the long-wave real roots appear or disappear."""
    g = cw.gyro(10.0, T_eV)
    w = 1.98 * g["Om_p"]
    k_par = 0.02 * w / C

    def state(x):
        B = 10.0 * 1.98 / x
        em, ent = cw.local_plasma(B, 1.0, T_eV)
        kc = cw.cold_kperp(ent, B, w, k_par)
        n_roots = len(cw.real_roots(em, w, k_par, np.linspace(0.05, 3.0, 180) * kc))     # the long waves only
        a = 0.25 * (2 * MU0 * cw.N_P * T_eV * cw.E_CHARGE / B ** 2) * x / (2.0 - x)
        return n_roots >= 1, a, cw.analytic_fold(ent, B, w, k_par)

    assert state(lo)[0] == want_roots_at_lo and state(hi)[0] != want_roots_at_lo
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        if state(mid)[0] == want_roots_at_lo:
            lo = mid
        else:
            hi = mid
    _, a, (a_minus, a_plus) = state(0.5 * (lo + hi))
    return a, a_minus, a_plus


@pytest.mark.parametrize("T_eV", [10e3, 30e3])
def test_the_band_below_the_second_proton_harmonic_is_where_first_order_theory_puts_it(T_eV):
    # outer end: the fast wave merges with the Bernstein branch at a = a_minus
    a, a_minus, _ = _fold(T_eV, 1.80, 1.985, True)
    assert abs(a / a_minus - 1.0) < 0.10
    # inner end: a pair of real roots again for a > a_plus, just below the harmonic
    a, _, a_plus = _fold(T_eV, 1.985, 1.9995, False)
    assert abs(a / a_plus - 1.0) < 0.10


def test_the_absorbing_proton_weight_is_the_kernels_own_absorption():
    """Sense of rotation and the pairing ``E_+ J_{m-1} + E_- J_{m+1}``, for five polarisations and two wavelengths."""
    g = cw.gyro(10.0)
    em, _ = cw.local_plasma(10.0)
    w = 4 * g["Om_alpha"]
    k_par = 0.16 * w / C
    for k_rho in (0.7, 1.4):
        _, Q = em.wave_matrix(complex(w, 0.0), k_rho / g["rho_p"], k_par)
        got = []
        for e in ((1, -1j, 0), (1, 1j, 0), (1, 0, 0), (0, 1, 0), (1, -0.4j, 0)):
            e = np.asarray(e, dtype=complex) / np.linalg.norm(e)
            Ep, Em = (e[0] + 1j * e[1]) / np.sqrt(2), (e[0] - 1j * e[1]) / np.sqrt(2)
            got.append((float(np.vdot(e, Q["p"] @ e).imag), float(np.trapezoid(cw.proton_weight(cw.X_GRID, k_rho, 2, Ep, Em), cw.X_GRID))))
        got = np.array(got)
        assert got[0, 0] > 0.0                                       # protons absorb
        assert np.allclose(got[:, 0] / got[0, 0], got[:, 1] / got[0, 1], rtol=1e-3)
        assert got[1, 0] < 0.1 * got[0, 0]                           # the ion sense is (1, -i): E_+ = (e_x + i e_y) / sqrt 2


@pytest.fixture(scope="module")
def axis():
    g = cw.gyro(10.0)
    em, _ = cw.local_plasma(10.0)
    return g, em


@pytest.mark.parametrize("n", [4, 6])
def test_first_order_damping_is_the_complex_root_where_the_damping_is_weak(axis, n):
    g, em = axis
    w = n * g["Om_alpha"]
    k_par = 0.12 * w / C
    k = cw.real_roots(em, w, k_par, cw.K_SCAN / g["rho_p"])[0]
    wv = cw.wave_at(em, w, k, k_par)
    full = em.solve_root(complex(w, wv["im_w"]), k, k_par)
    assert abs(full.omega.real / w - 1.0) < 1e-4
    assert wv["im_w"] < 0.0 and abs(wv["im_w"] / full.omega.imag - 1.0) < 0.05


def test_on_the_axis_only_protons_absorb_and_they_are_fast(axis):
    g, _ = axis
    for n in (4, 6, 8):
        c = cw.core(n, 0.16)
        assert c["root"] and c["kappa_per_m"]["p"] > 0.5
        assert abs(c["kappa_per_m"]["B11"]) + abs(c["kappa_per_m"]["e"]) < 1e-6 * c["kappa_per_m"]["p"]
        m = n // 2
        v_res = (n * g["Om_alpha"] - m * g["Om_p"]) / (0.16 * n * g["Om_alpha"] / C)
        assert c["protons"]["K_par_MeV"] == pytest.approx(0.5 * g["m_p"] * v_res ** 2 / cw.E_CHARGE / 1e6, rel=1e-9)
        assert c["protons"]["K_par_MeV"] == pytest.approx(0.86, abs=0.01)   # the same for every harmonic
        assert 0.9 < c["protons"]["K_perp_mean_MeV"] < 1.6


def test_the_relativistic_resonance_bounds_the_perpendicular_energy_of_an_absorbing_proton():
    """Astra, Council 10: ``p_perp^2 / (m_p c)^2 <= Y^2 / (1 - N^2) - 1``; 0.35 MeV at ``N = 0.12``, 0.69% above the harmonic."""
    Y = 1.0 / 1.0069
    r = cw.relativistic_protons(0.7, 2, 0.6 + 0j, 0.8 + 0j, Y, 0.12)
    assert r["K_perp_max_MeV"] == pytest.approx(0.5 * 938.272 * (Y * Y / (1.0 - 0.12 ** 2) - 1.0), rel=1e-6)
    assert r["K_perp_max_MeV"] == pytest.approx(0.353, abs=0.002)
    assert r["K_perp_mean_MeV"] < r["K_perp_max_MeV"] and r["K_min_MeV"] > 3.5        # only protons of several MeV along the field
    assert r["ratio"] < 1e-4
    # above the harmonic by less than N^2 / 2 nothing is forbidden; below N = sqrt(1 - Y^2) no proton resonates at all
    assert cw.relativistic_protons(0.7, 2, 0.6 + 0j, 0.8 + 0j, Y, 0.11)["ratio"] == 0.0
    assert cw.relativistic_protons(0.7, 2, 0.6 + 0j, 0.8 + 0j, Y, np.sqrt(1.0 - Y * Y) * 1.0001)["ratio"] >= 0.0


def test_the_relativistic_term_tends_to_the_kernels_in_a_cold_plasma_and_at_large_k_par():
    Y = 1.0 / 1.0069
    got = [cw.relativistic_protons(1.0, 3, 0.3 + 0.1j, 0.9 + 0j, Y, 0.30, cold=c)["ratio"] for c in (1.0, 10.0, 100.0, 300.0)]
    assert got[0] < got[1] < got[2] < got[3] < 1.0                     # (the scaled Bessel function fails beyond 1 / tau of 1e9)
    assert got[3] == pytest.approx(1.0, abs=1.5e-3) and got[2] == pytest.approx(1.0, abs=5e-3)
    by_n = [cw.relativistic_protons(0.7, 2, 0.6 + 0j, 0.8 + 0j, Y, N)["ratio"] for N in (0.12, 0.16, 0.20, 0.30, 0.60)]
    assert all(a < b for a, b in zip(by_n, by_n[1:])) and by_n[-1] > 0.9


def test_the_complex_pair_meets_the_real_roots_at_both_ends_of_the_band():
    g = cw.gyro(10.0)
    w = 4 * g["Om_alpha"]
    k_par = 0.16 * w / C
    b = cw.field_factor
    # outside the band (u = 0.84) the continuation returns the real root it is asked for
    em, _ = cw.local_plasma(10.0 * float(b(0.84, 0.22)), 0.16)
    rr = cw.real_roots(em, w, k_par, cw.K_SCAN / g["rho_p"])
    kr, ki = cw.complex_pair(em, w, k_par, rr[0])
    assert kr == pytest.approx(rr[0], rel=2e-3) and ki < 2e-3 * rr[0]
    # inside it (u = 0.5) there is no real root below k rho_p = 2 and the pair does not depend on the degree of the fit
    em, _ = cw.local_plasma(10.0 * float(b(0.5, 0.22)), 0.5)
    assert not [k for k in cw.real_roots(em, w, k_par, cw.K_SCAN / g["rho_p"]) if k * g["rho_p"] < 2.0]
    p8 = cw.complex_pair(em, w, k_par, 0.6 / g["rho_p"], deg=8)
    p12 = cw.complex_pair(em, w, k_par, 0.6 / g["rho_p"], deg=12)
    assert p8[1] * g["rho_p"] > 0.2 and np.allclose(p8, p12, rtol=0.02)


def test_from_the_wall_the_even_harmonic_is_turned_back_and_the_odd_one_is_not():
    even = cw.column_map(4, 0.16, n_u=25)
    assert even["layer_u"] == pytest.approx(((4 * 0.50345 / 2) ** 2 - 1.0) / 0.22, rel=2e-3)   # omega = 2 Omega_p at B = 1.0069 B_0
    assert not even["wall_branch_reaches_the_axis"]
    assert even["wall_branch_reaches_r_m"] > even["layer_r_m"] + 0.25          # it ends far outside the layer
    assert even["wall_branch_omega_over_Omp_there"] < 1.9
    assert even["band_efoldings_of_amplitude"] > 5.0 and even["band_power_transmission"] < 1e-4
    assert even["wall_leg"]["group_velocity_sign"] == -even["return_leg"]["group_velocity_sign"]
    assert 0.4 < 2.0 * even["band_efoldings_of_amplitude"] / even["second_harmonic_tunnelling_2eta_textbook"] < 2.5
    assert even["core_leg"]["tau"]["p"] > 1.0          # born in the core, absorbed there (5 at the resolution of the run)
    odd = cw.column_map(5, 0.16, n_u=25)
    assert odd["wall_branch_reaches_the_axis"] and "band_width_m" not in odd
    assert abs(odd["wall_leg"]["tau"]["p"]) < 1e-6
