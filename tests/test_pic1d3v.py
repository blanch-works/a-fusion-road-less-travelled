"""Stage 2B verification suite (Gate G5) for the Warp 1D3V tilted-B kinetic PIC solver."""

from __future__ import annotations

import math
import numpy as np

from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import SeparableGaussianRing
from opentrap.pic1d3v import PICConfig, PICSpeciesSpec, default_device, run_pic1d3v
from opentrap.species import EPS0, make_species


def test_g5_boris_single_particle_energy_and_tilted_invariants():
    """Zero-field Boris push in tilted B_0 conserves K_perp, K_par, and total K to machine precision."""
    B0 = 10.0
    sp_p = make_species("p", 1.0e19, T_eV=300e3, mass_mode="real")
    Om_p = sp_p.omega_c(B0, signed=False)
    dt = 0.03 / Om_p  # large-ish dt to test tangent-exact rotation

    cfg = PICConfig(
        B0=B0,
        Lx=0.05,
        nx=32,
        theta_rad=math.radians(27.0),
        dt=dt,
        n_steps=2000,
        electron_species=None,
        electron_model="static_dielectric",
        allowed_modes=(),  # E_x == 0 identically
        seed_displacement_frac=0.0,
        diag_every=200,
        rng_seed=7,
    )
    res = run_pic1d3v([PICSpeciesSpec(sp_p, n_particles=512, k_phi=8)], cfg)
    kp = res.K_perp_species["p"]
    kz = res.K_par_species["p"]
    kt = res.K_species["p"]
    assert np.max(np.abs(kp - kp[0])) / kp[0] < 1e-12
    assert np.max(np.abs(kz - kz[0])) / kz[0] < 1e-12
    assert np.max(np.abs(kt - kt[0])) / kt[0] < 1e-12


def test_g5_warm_langmuir_bohm_gross_and_energy_conservation():
    """Unmagnetized 1D kinetic electrons reproduce exact Bohm-Gross frequency and conserve energy."""
    sp_e = make_species("e", 1.0e18, T_eV=100.0, mass_mode="real")
    wp_e = sp_e.omega_p
    v_th = sp_e.v_th  # sqrt(2 T / m)
    # Choose k * lambda_D = 0.15 => Bohm-Gross omega = wp_e * sqrt(1 + 3 * (0.15)^2) = 1.0332 wp_e
    lam_D = sp_e.lambda_D()
    k_target = 0.15 / lam_D
    Lx = 2.0 * math.pi / k_target
    dt = 0.05 / wp_e

    cfg = PICConfig(
        B0=0.0,
        Lx=Lx,
        nx=64,
        theta_rad=0.0,
        dt=dt,
        n_steps=800,  # ~6.4 plasma periods
        electron_species=None,
        electron_model="kinetic",
        allowed_modes=(1, 2, 3, 4),
        seed_mode=1,
        seed_displacement_frac=2e-3,
        diag_every=2,
        rng_seed=11,
    )
    res = run_pic1d3v([PICSpeciesSpec(sp_e, n_particles=32768, k_phi=8)], cfg, omega_p_ref=wp_e)

    # Measure oscillation frequency from zero-crossings of Re(E_1(t))
    re1 = res.E_mode_re[:, 0]
    zc = np.where(np.diff(np.signbit(re1)))[0]
    assert zc.size >= 8, f"Expected >= 8 half-cycles, got {zc.size}"
    dt_zc = float(res.t[zc[-1]] - res.t[zc[0]])
    omega_pic = math.pi * (zc.size - 1) / dt_zc
    omega_bg = wp_e * math.sqrt(1.0 + 1.5 * ((k_target * v_th / wp_e) ** 2))
    rel_freq_err = abs(omega_pic - omega_bg) / omega_bg
    assert rel_freq_err < 0.03, f"Bohm-Gross freq mismatch: PIC={omega_pic/wp_e:.4f}, exact={omega_bg/wp_e:.4f}"
    assert res.summary["rel_energy_err_WE"] < 0.02, (
        f"Langmuir energy conservation drift too large: {res.summary['rel_energy_err_WE']:.3e}"
    )


def test_g5_adiabatic_quench_removes_reversible_sloshing_in_stable_plasma():
    """In a stable thermal p+B11 plasma, adiabatic field ramp-down returns reversible sloshing to ~0."""
    B0 = 10.0
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", 1.60e20, T_eV=150e3, mass_mode="real")
    Om_p = sp_p.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)

    # Non-resonant perpendicular k_perp * rho_p = 2.7
    k_target = 2.7 / rho_p
    Lx = 2.0 * math.pi / k_target
    dt = 0.02 / Om_p

    cfg = PICConfig(
        B0=B0,
        Lx=Lx,
        nx=64,
        theta_rad=0.0,
        dt=dt,
        n_steps=600,
        quench_steps=1600,
        quench_sigma_over_eps0_Omp=25.0,
        electron_species=sp_e,
        electron_model="static_dielectric",
        allowed_modes=(1,),
        seed_mode=1,
        seed_displacement_frac=4e-3,
        diag_every=20,
        rng_seed=19,
    )
    res = run_pic1d3v(
        [
            PICSpeciesSpec(sp_p, n_particles=32768, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=32768, k_phi=8),
        ],
        cfg,
        omega_p_ref=Om_p,
    )
    we_pk = res.summary["W_E_peak"]
    assert we_pk > 0.0
    assert res.summary["rel_energy_err_all_WE"] < 0.03, (
        f"Energy conservation failed during resistive load quench: {res.summary['rel_energy_err_all_WE']:.3e}"
    )
    # Final field energy must vanish, and nearly 100% of the initial wave energy must drain into W_load!
    assert res.W_E[-1] < 1e-4 * we_pk
    assert res.W_load[-1] > 0.85 * we_pk, (
        f"Expected resistive load to absorb reversible wave energy: W_load/WE_pk = {res.W_load[-1]/we_pk:.3f}"
    )
    resid_p = abs(res.K_species["p"][-1] - res.K_species["p"][0])
    resid_B = abs(res.K_species["B11"][-1] - res.K_species["B11"][0])
    assert (resid_p + resid_B) < 0.15 * we_pk, (
        f"Expected resistive quench to strip reversible sloshing: (resid_p+resid_B)/WE_pk = {(resid_p+resid_B)/we_pk:.3f}"
    )


def test_g5_alpha_ring_ibw_growth_rate_and_coherent_partition_vs_disp_es():
    """PIC reproduces linear disp_es growth rate, frequency, and p/B11 uptake ratio on an unstable alpha IBW mode."""
    B0 = 10.0
    # Boost alpha fraction to 5% (n_a/n_i = 0.05) so growth is fast (~3-4% Om_p) and saturates quickly in test!
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=300e3, mass_mode="real")
    sp_a = make_species("alpha", 5.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    sp_e = make_species("e", 8.5e19 + 5.0 * 1.5e19 + 2.0 * 5.0e18, T_eV=150e3, mass_mode="real")
    Om_p = sp_p.omega_c(B0, signed=False)
    Om_a = sp_a.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)

    ring = SeparableGaussianRing.from_energy_and_spreads(
        2.9e6, sp_a.mass, 0.20, 0.40, n_perp=160, match_mean_energy=True
    )

    # Exact linear disp_es reference at k_par = 0, k_perp * rho_p = 2.75 near n = 7 Om_a (3.5 Om_p)
    entries = [
        DispersionSpecies(sp_p),
        DispersionSpecies(sp_B),
        DispersionSpecies(sp_e),
        DispersionSpecies(sp_a, dist=ring),
    ]
    disp_es = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    k_perp = 2.75 / rho_p
    root = disp_es.solve_root(
        complex(7.08 * Om_a, 0.05 * Om_p),
        k_perp,
        0.0,
        rel_tol=1e-10,
    )
    assert root.converged and root.omega.imag > 0.02 * Om_p
    gamma_es = root.omega.imag / Om_p
    omega_es = root.omega.real / Om_p

    # Match PIC box to exact k_perp on mode m = 1, k_par = 0
    Lx = 2.0 * math.pi / k_perp
    dt = 0.02 / Om_p
    cfg = PICConfig(
        B0=B0,
        Lx=Lx,
        nx=64,
        theta_rad=0.0,
        dt=dt,
        n_steps=14000,  # ~44.6 proton gyroperiods (~280 Om_p^-1 => clean exponential growth + saturation)
        quench_steps=2000,
        quench_sigma_over_eps0_Omp=30.0,
        electron_species=sp_e,
        electron_model="static_dielectric",
        allowed_modes=(1,),
        seed_mode=1,
        seed_displacement_frac=0.0,
        diag_every=10,
        rng_seed=123,
    )
    res = run_pic1d3v(
        [
            PICSpeciesSpec(sp_p, n_particles=65536, k_phi=8),
            PICSpeciesSpec(sp_B, n_particles=65536, k_phi=8),
            PICSpeciesSpec(sp_a, n_particles=65536, dist=ring, k_phi=8),
        ],
        cfg,
        omega_p_ref=Om_p,
    )

    gamma_pic = res.summary["gamma_pic_over_Om_p"]
    omega_pic = res.summary["omega_r_pic_over_Om_p"]
    rel_gam = abs(gamma_pic - gamma_es) / gamma_es
    rel_om = abs(omega_pic - omega_es) / omega_es
    assert rel_gam < 0.20, f"Growth rate mismatch: PIC={gamma_pic:.5f}, disp_es={gamma_es:.5f} (rel={rel_gam:.2%})"
    assert rel_om < 0.05, f"Real freq mismatch: PIC={omega_pic:.5f}, disp_es={omega_es:.5f} (rel={rel_om:.2%})"
    assert res.summary["rel_energy_err_WE"] < 0.03, (
        f"Main-phase energy conservation failed: {res.summary['rel_energy_err_WE']:.3e}"
    )
    assert res.summary["rel_energy_err_all_Wwave"] < 0.005, (
        f"Wave-energy conservation failed through saturation & quench: {res.summary['rel_energy_err_all_Wwave']:.3e}"
    )
    # Alpha must lose energy net through saturation
    assert res.summary["dK_alpha_sat"] < 0.0
    # At n=7, protons dominate linear coherent wave sloshing just like disp_es predicts!
    assert res.summary["share_p_lin"] > 0.70, f"Expected proton-dominant linear share, got {res.summary['share_p_lin']:.3f}"
    # At k_par=0, most saturated wave energy drains into the fixed-omega resistive load
    assert res.summary["frac_of_alpha_Wload_post_quench"] > 0.75, (
        f"Expected >75% wave energy extracted by load at k_par=0, got {res.summary['frac_of_alpha_Wload_post_quench']:.3f}"
    )


def test_g5_tilted_fluid_electron_exact_leapfrog_dispersion():
    """Sol High requested benchmark: verify exact discrete tilted fluid-electron frequency at theta=90 deg and 20 deg."""
    from opentrap.species import C_LIGHT, E_CHARGE
    from opentrap.specfun import gamma_n, juttner_1d_grid

    B0 = 10.0
    sp_e = make_species("e", 1.0e19, T_eV=150e3, mass_mode="real")
    # Heavy effectively immobile ions to neutralize charge and provide a clean initial perturbation
    sp_heavy = make_species("p", 1.0e19, T_eV=1.0, mass_mode="real")
    wp_e = sp_e.omega_p
    Om_e = sp_e.omega_c(B0, signed=False)
    rho_e = sp_e.rho_t(B0)
    theta_mj = round((sp_e.T_eV * E_CHARGE) / (sp_e.mass * C_LIGHT * C_LIGHT), 12)
    b_mj, w_mj = juttner_1d_grid(theta_mj)
    inv_g3 = float(np.sum(w_mj * ((1.0 - b_mj * b_mj) ** 1.5)))

    for theta_deg in (90.0, 20.0):
        th = math.radians(theta_deg)
        st = math.sin(th)
        ct = math.cos(th)
        k1 = 50.0
        Lx = 2.0 * math.pi / k1
        kp = abs(k1 * ct)
        be = (kp * rho_e) ** 2
        flr = (1.0 - 0.75 * be) if be < 1e-12 else (1.0 - gamma_n(0, be)) / be
        eps_perp_exact = 1.0 + (ct * ct) * (sp_e.omega_p2 / (Om_e * Om_e)) * flr
        # Exact analytical continuous frequency (including tiny immobile-proton contribution wp_p^2 ~ 1/1836)
        om_cont = math.sqrt((sp_e.omega_p2 * inv_g3 * st * st + sp_heavy.omega_p2) / eps_perp_exact)
        dt = 0.08 / om_cont
        # Exact discrete leapfrog dispersion: 2 * arcsin(0.5 * om_cont * dt) / dt
        om_num_exact = 2.0 * math.asin(0.5 * om_cont * dt) / dt

        cfg = PICConfig(
            B0=B0,
            Lx=Lx,
            nx=32,
            theta_rad=th,
            dt=dt,
            n_steps=800,
            electron_species=sp_e,
            electron_model="fluid_parallel",
            use_rel_electron_inertia=True,
            allowed_modes=(1,),
            seed_mode=1,
            seed_displacement_frac=1e-3,
            diag_every=2,
            rng_seed=5,
        )
        res = run_pic1d3v([PICSpeciesSpec(sp_heavy, n_particles=2048, k_phi=8)], cfg, omega_p_ref=om_cont)
        # Measure oscillation frequency using the dominant quadrature (Im(E_1) for sinusoidal displacement seed!)
        im1 = res.E_mode_im[:, 0]
        zc = np.where(np.diff(np.signbit(im1)))[0]
        assert zc.size >= 10
        dt_zc = float(res.t[zc[-1]] - res.t[zc[0]])
        om_pic = math.pi * (zc.size - 1) / dt_zc
        rel = abs(om_pic - om_num_exact) / om_num_exact
        assert rel < 0.015, f"theta={theta_deg} deg fluid freq mismatch: PIC={om_pic:.4e}, exact={om_num_exact:.4e} (rel={rel:.3e})"
        assert res.summary["rel_energy_err_WE"] < 0.01


def test_g5_fast_launch_matches_legacy_launch_and_cpu_fallback():
    """Fast CUDA-graph/fused launch path matches legacy launch path within max(10*noise, 1e-10), including partial chunks and CPU fallback."""
    B0 = 10.0
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=300e3, mass_mode="real")
    sp_a = make_species("alpha", 2.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    sp_e = make_species("e", 8.5e19 + 5.0 * 1.5e19 + 2.0 * 2.0e18, T_eV=150e3, mass_mode="real")
    Om_p = sp_p.omega_c(B0, signed=False)
    rho_p = sp_p.rho_t(B0)
    ring = SeparableGaussianRing.from_energy_and_spreads(
        2.9e6, sp_a.mass, 0.20, 0.40, n_perp=64, match_mean_energy=True
    )

    k_perp = 2.92 / rho_p
    k_par = 0.3
    Lx = 2.0 * math.pi / math.hypot(k_perp, k_par)
    theta_rad = math.atan2(k_par, k_perp)

    def _collect_series(res):
        series = {
            "W_E": res.W_E,
            "W_e_par": res.W_e_par,
            "W_load": res.W_load,
            "E_total": res.E_total,
            "P_x_total": res.P_x_total,
            "E_mode_re": res.E_mode_re,
            "E_mode_im": res.E_mode_im,
        }
        for prefix, mapping in (
            ("K_species", res.K_species),
            ("K_perp_species", res.K_perp_species),
            ("K_par_species", res.K_par_species),
            ("K_coh_species", res.K_coh_species),
        ):
            for name, arr in mapping.items():
                series[f"{prefix}__{name}"] = arr
        return series

    def _rel_diff(a: np.ndarray, b: np.ndarray) -> float:
        diff = float(np.max(np.abs(a - b)))
        denom = float(np.max(np.abs(a)))
        if denom == 0.0:
            return 0.0 if diff == 0.0 else float("inf")
        return diff / denom

    # 1. Default device (GPU on CUDA hosts): mid-chunk main->quench transition + partial trailing chunk
    dev = default_device()
    specs = [
        PICSpeciesSpec(sp_p, n_particles=8192, k_phi=8),
        PICSpeciesSpec(sp_B, n_particles=4096, k_phi=8),
        PICSpeciesSpec(sp_a, n_particles=4096, dist=ring, k_phi=8),
    ]
    common = dict(
        B0=B0,
        Lx=Lx,
        nx=64,
        theta_rad=theta_rad,
        dt=0.02 / Om_p,
        n_steps=45,          # mid-chunk quench boundary inside 20-step chunk (40 -> 60)
        quench_steps=32,     # total_steps = 77 => partial final chunk of 17 steps
        quench_sigma_over_eps0_Omp=40.0,
        electron_species=sp_e,
        electron_model="fluid_parallel",
        include_n3_em_inductive=True,
        use_rel_electron_inertia=True,
        allowed_modes=(1, 2, 3),
        seed_mode=1,
        seed_displacement_frac=1e-3,
        diag_every=20,
        rng_seed=77,
        device=dev,
    )
    res_old_a = run_pic1d3v(specs, PICConfig(**common, fast_launch=False), omega_p_ref=Om_p)
    res_old_b = run_pic1d3v(specs, PICConfig(**common, fast_launch=False), omega_p_ref=Om_p)
    res_fast = run_pic1d3v(specs, PICConfig(**common, fast_launch=True), omega_p_ref=Om_p)

    assert np.array_equal(res_fast.t, res_old_a.t)
    assert np.array_equal(res_fast.lambda_ramp, res_old_a.lambda_ramp)
    ser_a = _collect_series(res_old_a)
    ser_b = _collect_series(res_old_b)
    ser_f = _collect_series(res_fast)
    for key, arr_a in ser_a.items():
        noise = _rel_diff(arr_a, ser_b[key])
        err = _rel_diff(arr_a, ser_f[key])
        tol = max(10.0 * noise, 1e-10)
        assert err <= tol, f"fast_launch mismatch on {key}: err={err:.3e} > tol={tol:.3e} (noise={noise:.3e})"

    # 2. Explicit CPU-device path (no CUDA graph capture; plain launches with fused kernels)
    cpu_specs = [
        PICSpeciesSpec(sp_p, n_particles=256, k_phi=8),
        PICSpeciesSpec(sp_B, n_particles=256, k_phi=8),
        PICSpeciesSpec(sp_a, n_particles=256, dist=ring, k_phi=8),
    ]
    cpu_common = dict(common)
    cpu_common.update(n_steps=15, quench_steps=12, diag_every=10, device="cpu")
    res_cpu_old = run_pic1d3v(cpu_specs, PICConfig(**cpu_common, fast_launch=False), omega_p_ref=Om_p)
    res_cpu_fast = run_pic1d3v(cpu_specs, PICConfig(**cpu_common, fast_launch=True), omega_p_ref=Om_p)
    ser_cpu_old = _collect_series(res_cpu_old)
    ser_cpu_fast = _collect_series(res_cpu_fast)
    for key, arr_old in ser_cpu_old.items():
        err = _rel_diff(arr_old, ser_cpu_fast[key])
        assert err <= 1e-10, f"CPU fast_launch mismatch on {key}: err={err:.3e}"
