"""Regression batteries locking optimised ES GyrotropicGrid, Maxwellian, and specfun kernels.

Verifies:
1. ES GyrotropicGrid fast moment+shared-weight kernel vs legacy ``cauchy_pwlinear`` oracle
   across mirror R=2 and R=5 reactor plasmas, uniform B and finite ``L_B_grad`` (N-2),
   covering k_par in {0, 0.3, -0.3, 30, -30, 300, 3000} and omega in
   {growing, on harmonic resonance, real, weakly damped}: every returned quantity
   (chi and j_scaled for all species) within relative 1e-11.
2. Optimised EM ``_maxwellian_Q_tensor`` vs independent verbatim pre-optimisation
   ``tests/reference_kernels.py::ref_maxwellian_Q_tensor`` across species p, B11, e,
   electron Landau modes (nonrel, cutoff_c, juttner_1d), k_par in {0, 0.3, -0.3, 15, 300},
   k_perp in {0, 1e-3, 200, 800, 3000}, and omega in {growing, real, damped,
   within 1e-6 of harmonic, superluminal, subluminal}: elementwise
   ``|new - ref| <= 1e-12 * max|ref|``.
3. Optimised ``specfun.one_plus_zeta_Z``, ``plasma_Z``, and ``gamma_n_table`` edge cases,
   plus ``ElectromagneticDispersion.solve_root`` consistency with ``polarization_and_power``.
"""

from __future__ import annotations

import os

import numpy as np
import pytest
from scipy.special import ive, wofz

import opentrap.disp_es as disp_es_mod
from opentrap.disp_em import ElectromagneticDispersion, _maxwellian_Q_tensor
from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.scan import build_pb11_reactor_entries
from opentrap.species import C_LIGHT, make_species
from opentrap.specfun import SQRT_PI, bessel_jn_table, gamma_n_table, one_plus_zeta_Z, plasma_Z
from reference_kernels import ref_maxwellian_Q_tensor


# The finite-L_B_grad legacy oracle costs ~0.3-1.3 s per evaluation.  The default run uses a
# representative subset (~4 s); set OPENTRAP_FULL_ORACLE=1 for the complete battery (~27 s), which is
# the gate for any further change to the ES GyrotropicGrid kernel.
_FULL_ORACLE = os.environ.get("OPENTRAP_FULL_ORACLE") == "1"


def _reactor_omegas(Om_p: float, Om_a: float) -> list[complex]:
    return [
        complex(3.52 * Om_p, 0.014 * Om_p),   # growing
        complex(7.0 * Om_a, 1e-4 * Om_p),     # on 7 Om_alpha resonance
        complex(3.52 * Om_p, 0.0),            # real frequency
        complex(3.52 * Om_p, -0.004 * Om_p),  # weakly damped (continuation)
    ]


def test_es_gyro_moments_matches_legacy_oracle_uniform_B():
    """New ES GyrotropicGrid kernel matches legacy oracle to rel < 1e-11 across full R=2 & R=5 battery."""
    B0 = 10.0
    k_pars = (0.0, 0.3, -0.3, 30.0, -30.0, 300.0, 3000.0)
    worst = 0.0

    for R in (2.0, 5.0):
        entries = build_pb11_reactor_entries(
            nB_over_np=0.176,
            B0=B0,
            alpha_model="mirror_falpha",
            birth_kind="flat_secondary",
            mirror_R=R,
        )
        es = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        sp_p = entries[0].species
        sp_a = next(e.species for e in entries if e.species.name == "alpha")
        Om_p, Om_a, rho_p = sp_p.omega_c(B0), sp_a.omega_c(B0), sp_p.rho_t(B0)
        k_perp = 3.50 / rho_p

        for k_par in k_pars:
            for w in _reactor_omegas(Om_p, Om_a):
                es.gyro_kernel = "moments"
                chi_new, j_new = es.species_susceptibilities_and_currents(w, k_perp, k_par)
                es.gyro_kernel = "legacy"
                chi_old, j_old = es.species_susceptibilities_and_currents(w, k_perp, k_par)
                es.gyro_kernel = "moments"

                for name in chi_old:
                    rel_chi = abs(chi_new[name] - chi_old[name]) / max(abs(chi_old[name]), 1e-30)
                    rel_j = abs(j_new[name] - j_old[name]) / max(abs(j_old[name]), 1e-30)
                    worst = max(worst, rel_chi, rel_j)
                    assert rel_chi < 1e-11, (
                        f"ES chi mismatch R={R} k_par={k_par} w/Om_p={w/Om_p} sp={name}: rel={rel_chi:.3e}"
                    )
                    assert rel_j < 1e-11, (
                        f"ES j mismatch R={R} k_par={k_par} w/Om_p={w/Om_p} sp={name}: rel={rel_j:.3e}"
                    )

    assert worst < 1e-11


def test_es_gyro_moments_matches_legacy_oracle_gradB():
    """New ES GyrotropicGrid finite-L_B_grad (N-2) kernel matches legacy oracle to rel < 1e-11.

    Default: R=2, k_par in {0, 0.3, -30, 3000} x {growing, damped} with capped harmonics, plus one
    full-harmonic check.  ``OPENTRAP_FULL_ORACLE=1``: R in {2, 5} x 7 k_par x 4 omegas plus 7 full checks.
    """
    B0 = 10.0
    k_pars = (0.0, 0.3, -0.3, 30.0, -30.0, 300.0, 3000.0) if _FULL_ORACLE else (0.0, 0.3, -30.0, 3000.0)
    worst = 0.0

    # 1. Full Cartesian (R in {2, 5}) x (all 7 k_par) x (all 4 omegas) with n_max=10 (still hits n=7
    #    resonance, far/mixed/near poles, real, damped continuation, negative k_par).
    for R in ((2.0, 5.0) if _FULL_ORACLE else (2.0,)):
        entries = build_pb11_reactor_entries(
            nB_over_np=0.176,
            B0=B0,
            alpha_model="mirror_falpha",
            birth_kind="flat_secondary",
            mirror_R=R,
            L_B_grad=5.0,
        )
        entries_cap = [
            DispersionSpecies(e.species, dist=e.dist, L_B_grad=e.L_B_grad, n_max=10 if e.dist is not None else e.n_max)
            for e in entries
        ]
        es_cap = ElectrostaticDispersion(entries_cap, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        es_full = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
        sp_p = entries[0].species
        sp_a = next(e.species for e in entries if e.species.name == "alpha")
        Om_p, Om_a, rho_p = sp_p.omega_c(B0), sp_a.omega_c(B0), sp_p.rho_t(B0)
        k_perp = 3.50 / rho_p
        omegas = _reactor_omegas(Om_p, Om_a)

        for k_par in k_pars:
            for w in (omegas if _FULL_ORACLE else (omegas[0], omegas[3])):
                es_cap.gyro_kernel = "moments"
                chi_new, j_new = es_cap.species_susceptibilities_and_currents(w, k_perp, k_par)
                es_cap.gyro_kernel = "legacy"
                chi_old, j_old = es_cap.species_susceptibilities_and_currents(w, k_perp, k_par)
                es_cap.gyro_kernel = "moments"
                for name in chi_old:
                    rel_chi = abs(chi_new[name] - chi_old[name]) / max(abs(chi_old[name]), 1e-30)
                    rel_j = abs(j_new[name] - j_old[name]) / max(abs(j_old[name]), 1e-30)
                    worst = max(worst, rel_chi, rel_j)
                    assert rel_chi < 1e-11, f"L_B chi R={R} k_par={k_par} sp={name}: rel={rel_chi:.3e}"
                    assert rel_j < 1e-11, f"L_B j R={R} k_par={k_par} sp={name}: rel={rel_j:.3e}"

        # 2. Full default harmonic count across all k_par regimes & all 4 omegas
        full_checks = (
            [(0.0, omegas[0]), (0.3, omegas[0]), (30.0, omegas[1]), (3000.0, omegas[3])]
            if R == 2.0
            else [(-0.3, omegas[2]), (-30.0, omegas[0]), (300.0, omegas[3])]
        )
        for k_par, w in (full_checks if _FULL_ORACLE else full_checks[1:2]):
            es_full.gyro_kernel = "moments"
            chi_new, j_new = es_full.species_susceptibilities_and_currents(w, k_perp, k_par)
            es_full.gyro_kernel = "legacy"
            chi_old, j_old = es_full.species_susceptibilities_and_currents(w, k_perp, k_par)
            es_full.gyro_kernel = "moments"
            for name in chi_old:
                rel_chi = abs(chi_new[name] - chi_old[name]) / max(abs(chi_old[name]), 1e-30)
                rel_j = abs(j_new[name] - j_old[name]) / max(abs(j_old[name]), 1e-30)
                worst = max(worst, rel_chi, rel_j)
                assert rel_chi < 1e-11, f"L_B full chi R={R} k_par={k_par} sp={name}: rel={rel_chi:.3e}"
                assert rel_j < 1e-11, f"L_B full j R={R} k_par={k_par} sp={name}: rel={rel_j:.3e}"

    assert worst < 1e-11


def test_es_gyro_moments_switch_continuity(monkeypatch):
    """Moving _GYRO_ES_NEAR_RATIO re-routes poles between branches with no jump."""
    B0 = 10.0
    entries = build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=2.0
    )
    es = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    sp_p = entries[0].species
    Om_p = sp_p.omega_c(B0)
    k_perp = 3.50 / sp_p.rho_t(B0)
    w = complex(3.52 * Om_p, 0.014 * Om_p)

    for k_par in (0.3, 3.0, 30.0, 300.0):
        monkeypatch.setattr(disp_es_mod, "_GYRO_ES_NEAR_RATIO", 3.0)
        c3, j3 = es.species_susceptibilities_and_currents(w, k_perp, k_par)
        monkeypatch.setattr(disp_es_mod, "_GYRO_ES_NEAR_RATIO", 8.0)
        c8, j8 = es.species_susceptibilities_and_currents(w, k_perp, k_par)
        monkeypatch.setattr(disp_es_mod, "_GYRO_ES_NEAR_RATIO", 3.0)
        assert abs(c3["alpha"] - c8["alpha"]) < 1e-12 * abs(c8["alpha"])
        assert abs(j3["alpha"] - j8["alpha"]) < 1e-12 * abs(j8["alpha"])


def test_maxwellian_Q_tensor_matches_verbatim_reference_battery():
    """Optimised _maxwellian_Q_tensor matches independent verbatim reference to elementwise <= 1e-12 * max|ref|."""
    B0 = 10.0
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", 1.64e20, T_eV=150e3, mass_mode="real")
    sp_ec = make_species("e", 1.64e20, T_eV=0.0, mass_mode="real", role="cold_electron")

    k_pars = (0.0, 0.3, -0.3, 15.0, 300.0)
    k_perps = (0.0, 1e-3, 200.0, 800.0, 3000.0)
    modes = ("nonrel", "cutoff_c", "juttner_1d")

    worst_rel = 0.0
    n_cases = 0

    for sp in (sp_p, sp_B, sp_e, sp_ec):
        Om = sp.omega_c(B0, signed=False)
        sp_modes = modes if sp.Z < 0 else ("cutoff_c",)
        for mode in sp_modes:
            for k_par in k_pars:
                omegas = [
                    complex(3.52 * Om, 0.014 * Om),               # growing
                    complex(2.35 * Om, 0.0),                      # real
                    complex(2.35 * Om, -0.008 * Om),              # damped
                    complex((3.0 + 1e-6) * Om, 1e-7 * Om),        # within 1e-6 of harmonic
                    complex((1.0 - 5e-7) * Om, 0.0),              # within 1e-6 of fundamental, real
                ]
                if sp.Z < 0 and k_par != 0.0:
                    kabs = abs(k_par)
                    omegas.extend([
                        complex(1.5 * kabs * C_LIGHT, 0.02 * kabs * C_LIGHT),   # superluminal growing
                        complex(1.2 * kabs * C_LIGHT, 0.0),                     # superluminal real
                        complex(0.6 * kabs * C_LIGHT, 0.01 * kabs * C_LIGHT),   # subluminal growing
                        complex(0.85 * kabs * C_LIGHT, 0.0),                    # subluminal real
                        complex(0.5 * kabs * C_LIGHT, -0.01 * kabs * C_LIGHT),  # subluminal damped
                        complex(0.7 * kabs * C_LIGHT, 0.08 * kabs * C_LIGHT),   # subluminal high-gamma (>0.05 k c)
                    ])
                for k_perp in k_perps:
                    for w in omegas:
                        Q_new = _maxwellian_Q_tensor(sp, w, k_perp, k_par, B0, electron_landau_mode=mode)
                        Q_ref = ref_maxwellian_Q_tensor(sp, w, k_perp, k_par, B0, electron_landau_mode=mode)
                        scale = float(np.max(np.abs(Q_ref)))
                        err = float(np.max(np.abs(Q_new - Q_ref)))
                        rel = err / max(scale, 1e-300)
                        worst_rel = max(worst_rel, rel)
                        n_cases += 1
                        assert err <= 1e-12 * max(scale, 1e-300), (
                            f"Maxwellian Q mismatch sp={sp.name}({sp.role}) mode={mode} "
                            f"k_perp={k_perp} k_par={k_par} w={w}: rel={rel:.3e}, max_abs={err:.3e}, scale={scale:.3e}"
                        )

    assert n_cases >= 500
    assert worst_rel <= 1e-12


def test_em_solve_root_reused_matrix_matches_fresh_eval():
    """Eliminating redundant post-convergence wave_matrix calls in solve_root is bit-identical."""
    B0 = 10.0
    entries = build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=2.0
    )
    em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    sp_p = entries[0].species
    Om_p, rho_p = sp_p.omega_c(B0), sp_p.rho_t(B0)
    k_perp = 3.50 / rho_p
    res = em.solve_root(complex(3.52 * Om_p, 0.014 * Om_p), k_perp, 0.3, sv_tol=1e-10)
    assert res.converged
    info = em.polarization_and_power(res.omega, k_perp, 0.3)
    assert np.array_equal(res.e_hat, info["e_hat"])
    assert res.min_singular_ratio == float(info["min_singular_ratio"])
    assert res.WB_over_WE == float(info["WB_over_WE"])
    assert res.longitudinal_frac == float(info["longitudinal_frac"])
    assert res.closure_rel_error == float(info["closure_rel_error"])
    assert res.shares_Lalpha == info["shares_Lalpha"]


def test_specfun_optimised_edge_cases():
    """Verify fast scalar/array one_plus_zeta_Z, plasma_Z, and Miller gamma_n_table across edge cases."""
    empty = np.array([], dtype=np.complex128)
    assert one_plus_zeta_Z(empty).shape == (0,)

    pts = np.array(
        [0.0 + 0.0j, 25.99 + 0.0j, 26.01 + 0.0j, 26.01 - 1.0j, 30.0 - 29.5j, -40.0 - 2.0j, 1e5 + 10.0j],
        dtype=np.complex128,
    )
    got_arr = one_plus_zeta_Z(pts)
    for i, z in enumerate(pts):
        zc = complex(z)
        got_sc = one_plus_zeta_Z(zc)
        assert abs(got_sc - got_arr[i]) <= 1e-15 * max(1.0, abs(got_arr[i]))
        assert abs(plasma_Z(zc) - (1j * SQRT_PI * complex(wofz(zc)))) <= 1e-15 * max(1.0, abs(plasma_Z(zc)))

    for b, n_max in [(0.0, 20), (1e-4, 24), (5.9, 45), (6.0, 45), (12.25, 64), (50.0, 140), (200.0, 360)]:
        got = gamma_n_table(n_max, b)
        ref = np.asarray(ive(np.arange(n_max + 1, dtype=np.int64), b), dtype=np.float64)
        assert np.max(np.abs(got - ref)) <= 1e-15
        mask = ref > 1e-250
        if np.any(mask):
            assert np.max(np.abs(got[mask] - ref[mask]) / ref[mask]) <= 1e-12


def test_solver_caches_follow_replaced_distribution():
    """A warmed solver whose alpha distribution is swapped must answer for the new one.

    The per-``k_perp`` caches and the GyrotropicGrid static tables are keyed by species index; without
    the identity guard a reused solver silently kept the old distribution's moments (27% wrong in EM,
    4x wrong in ES for R=2 -> R=5).  Found by the Sol review of 2026-12-06.
    """
    B0 = 10.0
    kw = dict(nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary")
    e2 = build_pb11_reactor_entries(mirror_R=2.0, **kw)
    e5 = build_pb11_reactor_entries(mirror_R=5.0, **kw)
    ia = next(i for i, e in enumerate(e2) if e.species.name == "alpha")
    sp_p = e2[0].species
    w = complex(3.52, 0.014) * sp_p.omega_c(B0)
    k_perp = 3.5 / sp_p.rho_t(B0)
    cases = (
        (ElectromagneticDispersion, lambda s: s._nonmaxwellian_Q_tensor(ia, w, k_perp, 0.3)),
        (ElectrostaticDispersion, lambda s: np.array(s._nonmaxwellian_chi_and_j(ia, w, k_perp, 0.3))),
    )
    for cls, fn in cases:
        ref = fn(cls(list(e5), B0))
        assert np.abs(fn(cls(list(e2), B0)) - ref).max() > 1e-3 * np.abs(ref).max()   # the two really differ
        for clear_first in (False, True):
            solver = cls(list(e2), B0)
            fn(solver)                                   # warm every cache on R = 2
            if clear_first:
                solver._cache.clear()
            solver.entries[ia] = e5[ia]                  # swap the distribution in place
            assert np.allclose(fn(solver), ref, rtol=1e-13, atol=0.0), (cls.__name__, clear_first)


def test_bessel_jn_table_refuses_absurd_arguments():
    """One huge argument must raise instead of allocating a ~100 GB recurrence table."""
    lam = np.full(128, 2.0)
    lam[7] = 1.0e8
    with pytest.raises(ValueError, match="out of range"):
        bessel_jn_table(1, lam)
    assert bessel_jn_table(1, np.full(128, 2.0)).shape == (2, 128)

