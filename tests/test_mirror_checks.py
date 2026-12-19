"""Checks N-5 / N-17 (Bessel-lobe QL plateau), N-7 / N-18 (axial resonance layers), and rotation diagnostic."""

from __future__ import annotations

import numpy as np

from opentrap.mirror_checks import (
    analytic_bessel_lobe_plateau,
    list_axial_cyclotron_layers,
    rotation_coriolis_detuning,
    run_ql_1d_bessel_diffusion,
)
from opentrap.species import make_species


def test_n17_bessel_lobe_analytic_and_1d_ql_agreement():
    """Check N-17: 1D QL diffusion matches S-h analytic plateau to < 1% for n=3 at lam=5, 6, 9, 12.5."""
    # Verify Fable's Hook S-h table values first
    expected = {
        5.0: 0.1859,
        6.0: 0.4346,
        6.38: 0.5000,
        9.0: 0.1606,
        12.5: 0.1530,
        19.0: 0.1137,
        20.0: -0.1084,
    }
    for lam, ref_dW in expected.items():
        info = analytic_bessel_lobe_plateau(3, lam)
        assert abs(info["delta_W_over_W"] - ref_dW) < 1e-3, f"lam={lam}: got {info['delta_W_over_W']:.4f} vs {ref_dW:.4f}"

    # Run full conservative 1D QL solver for n=3 at lam = 5, 6, 9, 12.5 and assert < 1% agreement!
    # Note: D(lam) = J_n^2(lam)/lam ~ 2/(pi lam^2), so relaxation time scales as O(lam^2 * width^2).
    for lam in (5.0, 6.0, 9.0, 12.5):
        ref = analytic_bessel_lobe_plateau(3, lam)["delta_W_over_W"]
        ql = run_ql_1d_bessel_diffusion(
            [(3, 1.0, 1.0)],
            lam_alpha=lam,
            n_grid=900,
            n_steps=450,
            t_final=800.0 * (lam ** 2),
        )
        assert ql.mass_rel_drift < 5e-11, f"QL mass drift = {ql.mass_rel_drift:.3e}"
        assert abs(ql.delta_W_over_W - ref) < 0.01, (
            f"lam={lam}: QL dW/W = {ql.delta_W_over_W:.4f} vs analytic {ref:.4f}"
        )

    # Multi-mode check (n = 3, 5, 7 at lam = 10): overlapping non-coincident Bessel zeros break the single-lobe barrier!
    ql_single = run_ql_1d_bessel_diffusion([(3, 1.0, 1.0)], lam_alpha=10.0, n_grid=700, n_steps=300, t_final=4000.0)
    ql_multi = run_ql_1d_bessel_diffusion(
        [(3, 1.0, 1.0), (5, 1.0, 1.0), (7, 1.0, 1.0)],
        lam_alpha=10.0,
        lam_max=18.0,
        n_grid=700,
        n_steps=300,
        t_final=4000.0,
    )
    assert ql_multi.mass_rel_drift < 2e-11
    assert ql_multi.delta_W_over_W > ql_single.delta_W_over_W + 0.05


def test_n18_axial_layer_table_and_n10_degeneracy():
    """Check N-18: reproduce Hook S-j layer positions, boron l=n+1 layers for n>=10, and n=10 degeneracy."""
    # Check real-mass frequency ratios (Hook S-k)
    sp_p = make_species("p", 1.0, mass_mode="real")
    sp_a = make_species("alpha", 1.0, mass_mode="real")
    sp_B = make_species("B11", 1.0, mass_mode="real")
    assert abs(sp_a.omega_c(1.0) / sp_p.omega_c(1.0) - 0.503449) < 1e-6
    assert abs(sp_B.omega_c(1.0) / sp_p.omega_c(1.0) - 0.457580) < 1e-6
    assert abs(sp_a.omega_c(1.0) / sp_B.omega_c(1.0) - 1.100242) < 1e-6

    # Check Hook S-j table: odd n proton layers and boron l=n layer
    odd_proton_refs = {3: 1.5103, 5: 1.2586, 7: 1.1747, 9: 1.1328, 11: 1.1076, 13: 1.0908}
    for n, b_p_ref in odd_proton_refs.items():
        layers = list_axial_cyclotron_layers(float(n), mass_mode="real", b_max=2.0, include_alpha=False)
        b_B_same = [L.b_res for L in layers if L.species == "B11" and L.harmonic == n]
        assert len(b_B_same) == 1 and abs(b_B_same[0] - 1.100242) < 1e-5
        p_layers = [L for L in layers if L.species == "p"]
        assert abs(p_layers[0].b_res - b_p_ref) < 2e-4, f"n={n}: got p layer b={p_layers[0].b_res:.4f} vs {b_p_ref}"
        # For odd n <= 9, boron l=n (1.1002) is reached BEFORE protons!
        if n <= 9:
            assert layers[0].species == "B11"

    # Even harmonic n = 2: proton fundamental at b = 1.0069 comes BEFORE boron l = 2 at 1.1002
    layers_2 = list_axial_cyclotron_layers(2.0, mass_mode="real", b_max=2.0, include_alpha=False)
    assert layers_2[0].species == "p" and layers_2[0].harmonic == 1
    assert abs(layers_2[0].b_res - 1.006897) < 1e-5
    assert layers_2[1].species == "B11" and layers_2[1].harmonic == 2

    # Check Hook S-i: boron l = n + 1 layers for n = 10..13 and n = 10 degeneracy (10 Om_a = 11 Om_B * 1.00022)
    b_B_np1_refs = {10: 1.0002, 11: 1.0086, 12: 1.0156, 13: 1.0217}
    for n, b_ref in b_B_np1_refs.items():
        layers = list_axial_cyclotron_layers(float(n), mass_mode="real", b_max=1.5, include_alpha=False)
        b_np1 = [L.b_res for L in layers if L.species == "B11" and L.harmonic == n + 1]
        assert len(b_np1) == 1 and abs(b_np1[0] - b_ref) < 2e-4, f"n={n}: B l=n+1 got {b_np1} vs {b_ref}"

    # Verify deferred rotation detuning diagnostic
    rot = rotation_coriolis_detuning(Omega_p=1e9, Omega_E=0.0)
    assert abs(rot["mass_defect_over_Omega_p"] - 0.006897) < 1e-5
    assert rot["deferred_to_stage2"] == 1.0

    # Sol audit regression: G4 composite gate never awards GO from coherent shares alone,
    # and negative f_e cannot inflate ochs_merit_proxy.
    from opentrap.scan import evaluate_g4_gate, ochs_merit_proxy

    assert ochs_merit_proxy(0.5, -0.2) == ochs_merit_proxy(0.5, 0.0)
    assert evaluate_g4_gate(
        gamma_over_Om_p=1e-2,
        shares={"f_p": 0.9, "f_B": 0.1, "f_e": 0.0, "M_proxy": 0.95},
        survives_axial_convective=False,
        max_f_e_kpar_sweep=0.01,
        has_accessible_damping_layer=True,
        n5_extraction_bound=0.2,
    ) == "PIVOT"
    assert evaluate_g4_gate(
        gamma_over_Om_p=1e-2,
        shares={"f_p": 0.9, "f_B": 0.1, "f_e": 0.0, "M_proxy": 0.95},
        survives_axial_convective=True,
        max_f_e_kpar_sweep=0.01,
        has_accessible_damping_layer=True,
        n5_extraction_bound=0.2,
    ) == "GO-P"
