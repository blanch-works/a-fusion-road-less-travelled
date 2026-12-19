"""Acceptance tests for scripts/zero_d_advanced_fuels.py (0-D power balance for advanced fuels).

Reference data:
  NRL Plasma Formulary (2019 ed., p. 45; same numbers 1994-2013 eds.), <sigma v> table, 2 significant figures,
  D-D column = both branches.  No accuracy statement is printed; we test agreement to the printed precision,
  with the known source difference at the low-T end (NRL's D-D and D-He3 values come from the older Duane fits).
  Bosch & Hale 1992 Table VIII (cm^3/s), as held in open-source repositories (PlasmaPy
  utils/data/bosch_hale_table_viii.json, OCR; cfspopcon tests/test_fusion_power.py for the D-D branches); the
  1.25 / 1.75 keV rows flagged there as uncertain are skipped.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import zero_d_advanced_fuels as z  # noqa: E402

# ------------------------------------------------------------------------------------------------ reactivities
NRL = {  # T keV: (D-D both branches, D-T, D-He3)
    1.0: (1.5e-22, 5.5e-21, 1e-26), 2.0: (5.4e-21, 2.6e-19, 1.4e-23), 5.0: (1.8e-19, 1.3e-17, 6.7e-21),
    10.0: (1.2e-18, 1.1e-16, 2.3e-19), 20.0: (5.2e-18, 4.2e-16, 3.8e-18), 50.0: (2.1e-17, 8.7e-16, 5.4e-17),
    100.0: (4.5e-17, 8.5e-16, 1.6e-16),
}
BH_TABLE = {  # T keV: (T(d,n)He4, He3(d,p)He4, D(d,p)T, D(d,n)He3)
    0.5: (5.697e-23, 1.241e-29, 1.204e-24, 1.169e-24), 1.0: (6.857e-21, 3.057e-26, 1.017e-22, 9.933e-23),
    1.5: (6.923e-20, 1.317e-24, 8.431e-22, 8.284e-22), 2.0: (2.977e-19, 1.399e-23, 3.150e-21, 3.110e-21),
    3.0: (1.867e-18, 2.676e-22, 1.608e-20, 1.602e-20), 5.0: (1.366e-17, 6.377e-21, 9.024e-20, 9.128e-20),
    10.0: (1.136e-16, 2.126e-19, 5.781e-19, 6.023e-19), 15.0: (2.740e-16, 1.175e-18, 1.390e-18, 1.481e-18),
    20.0: (4.330e-16, 3.482e-18, 2.399e-18, 2.603e-18), 30.0: (6.681e-16, 1.363e-17, 4.728e-18, 5.271e-18),
    40.0: (7.998e-16, 3.160e-17, 7.249e-18, 8.235e-18), 50.0: (8.649e-16, 5.554e-17, 9.838e-18, 1.133e-17),
}


def _nrl_dev(T):
    dd = z.bosch_hale_sv("DDp", T) + z.bosch_hale_sv("DDn", T)
    return [dd / NRL[T][0] - 1, z.bosch_hale_sv("DT", T) / NRL[T][1] - 1, z.bosch_hale_sv("DHe3", T) / NRL[T][2] - 1]


def test_reactivity_vs_bosch_hale_table():
    """Fit vs B&H's own tabulated values: B&H quote fit accuracy <= 0.25% (0.35% allowed for table rounding)."""
    worst = 0.0
    for T, vals in BH_TABLE.items():
        for r, v in zip(("DT", "DHe3", "DDp", "DDn"), vals):
            dev = abs(z.bosch_hale_sv(r, T) / v - 1)
            worst = max(worst, dev)
            assert dev < 3.5e-3, (r, T, dev)
    assert worst < 3.5e-3


@pytest.mark.xfail(strict=True, reason="NRL's table comes from the older Duane / Miley-Towner-Ivich fits; B&H "
                   "(which match B&H's own Table VIII to < 0.35%) differ from it by up to 9.5% at 5-100 keV, more "
                   "than NRL's printed 2-s.f. precision (e.g. D-He3 50 keV: 5.55e-17 vs 5.4e-17).")
def test_reactivity_vs_nrl_formulary_printed_precision():
    """Strict: B&H rounded to 2 s.f. equals every NRL entry 5-100 keV within one unit in the last digit."""
    for T in (5.0, 10.0, 20.0, 50.0, 100.0):
        for i, r in enumerate(("DD", "DT", "DHe3")):
            val = (z.bosch_hale_sv("DDp", T) + z.bosch_hale_sv("DDn", T)) if r == "DD" else z.bosch_hale_sv(r, T)
            ref = NRL[T][i]
            unit = 10.0 ** (math.floor(math.log10(ref)) - 1)
            assert abs(round(val / unit) - round(ref / unit)) <= 1, (r, T, val, ref)


@pytest.mark.parametrize("T", [5.0, 10.0, 20.0, 50.0, 100.0])
def test_reactivity_vs_nrl_formulary(T):
    """B&H within 10% of the NRL table at 5-100 keV for D-D (both branches), D-T and D-He3.
    Measured deviations (B&H/NRL - 1): DD -4%..+9.5%, DT -0.6%..+5%, DHe3 -8.4%..+7.4%."""
    assert max(abs(d) for d in _nrl_dev(T)) < 0.10


def test_reactivity_nrl_low_T_known_difference():
    """At 1-2 keV NRL sits 15-34% below B&H for D-D and D-T (B&H's own Table VIII confirms B&H); NRL prints D-He3 at
    1 keV as a bare power of ten.  Recorded, bounded at 40% (D-D, D-T) and a factor 3.5 (D-He3, 1 keV)."""
    for T in (1.0, 2.0):
        d = _nrl_dev(T)
        assert abs(d[0]) < 0.4 and abs(d[1]) < 0.4 and abs(d[2]) < 2.5


def test_pB11_reactivity_matches_repo_model():
    fm = z._fast_model()
    for Tp, Tb in ((300.0, 300.0), (200.0, 250.0)):
        assert z.sv_pB11(Tp, Tb) == pytest.approx(fm.thermal_sv_ef(Tp, Tb) / 8.7e6, rel=1e-12)


# ------------------------------------------------------------------------------------------------ kernels
def test_stix_limits_and_closed_form():
    assert z.stix_ion_fraction(1e-3, 1.0) == pytest.approx(1.0, abs=1e-3)
    u = 400.0
    num = sum(1.0 / (1.0 + y ** 1.5) for y in [(k + 0.5) * u / 200000 for k in range(200000)]) * u / 200000 / u
    assert z.stix_ion_fraction(u, 1.0) == pytest.approx(num, rel=1e-6)
    assert z.stix_ion_fraction(1e6, 1.0) < 0.003


def test_brems_forms_agree_at_low_T():
    a = z.brems_W_m3(1e20, 1.0, 0.5, "putvinski")
    b = z.brems_W_m3(1e20, 1.0, 0.5, "nonrel")
    assert a == pytest.approx(b, rel=0.01)


def test_beta_sets_density():
    p = z.Params(fuel="DHe3", T_i=60, T_e=50, B=10, beta=0.4)
    st = z.state(p)
    assert 2 * z.MU0 * st["pressure_Pa"] / p.B ** 2 == pytest.approx(0.4, rel=1e-9)


# ------------------------------------------------------------------------------------------------ W&H ratios
@pytest.fixture(scope="module")
def wh():
    return {f: z.min_ignition_triple_product(f) for f in ("DT", "DHe3", "catDD")}


def test_wurzel_hsu_ratios(wh):
    """W&H 2022 App. D: D-He3 / D-T = 5.2e22/2.9e21 ~ 18, cat-D-D / D-T = 1.1e23/2.9e21 ~ 38, within 15%."""
    r1 = wh["DHe3"]["n_i_T_tau"] / wh["DT"]["n_i_T_tau"]
    r2 = wh["catDD"]["n_i_T_tau"] / wh["DT"]["n_i_T_tau"]
    assert r1 == pytest.approx(18.0, rel=0.15)
    assert r2 == pytest.approx(38.0, rel=0.15)


def test_wurzel_hsu_absolute(wh):
    """Absolute minima and temperatures (W&H Table III): 2.9e21 @14, 5.2e22 @68, 1.1e23 @52 keV."""
    for f, (v, T) in {"DT": (2.9e21, 14.0), "DHe3": (5.2e22, 68.0), "catDD": (1.1e23, 52.0)}.items():
        assert wh[f]["n_i_T_tau"] == pytest.approx(v, rel=0.15), f
        assert wh[f]["T_keV"] == pytest.approx(T, rel=0.15), f


# ------------------------------------------------------------------------------------------------ catalysed D-D
def test_energy_per_DD():
    assert z.energy_per_DD_MeV("b") == pytest.approx(22.0, abs=0.06)
    assert z.energy_per_DD_MeV("c") == pytest.approx(12.83, abs=0.06)
    assert z.energy_per_DD_MeV("a") == pytest.approx((4.03 + 3.27 + 18.3 + 17.6) / 2, abs=1e-9)


def test_energy_per_DD_from_model_rates():
    """Model bookkeeping: P_fus / (R_DDp + R_DDn) at option (b) reproduces the cycle energy (with the actual
    branch ratio and f_if = 0)."""
    p = z.Params(fuel="catDD", tritium="b", f_if=0.0, T_i=40, T_e=40, density_mode="ne", n_fixed=1e20)
    st = z.state(p)
    sv = st["sv"]
    nD = st["n"]["D"]
    R_dd = 0.5 * nD * nD * (sv["DDp"] + sv["DDn"])
    bp = sv["DDp"] / (sv["DDp"] + sv["DDn"])
    assert st["P_fus"] / (R_dd * z.MEV) == pytest.approx(z.energy_per_DD_MeV("b", branch_p=bp), rel=1e-9)


@pytest.mark.xfail(strict=True, reason="Kesner's Table 2 is integrated over a dipole equilibrium (DIPEQ); a "
                   "uniform 0-D plasma at his peak values gives P_fus 1367 MW, P_brem 544 MW, tau_E 2.3 s; his "
                   "profile laws outside R_p give 399 MW, 360 MW, 8.0 s. Not reproducible to 20% without his geometry.")
def test_kesner_design_point():
    """Kesner 2004 Table 2 (source A) within 20%: P_fus 610 MW, P_brem 430 MW, tau_E 5.1 s at T_i 41 keV."""
    k = z.kesner_point()
    assert k["P_fus_MW"] == pytest.approx(610.0, rel=0.20)
    assert k["P_brem_MW"] == pytest.approx(430.0, rel=0.20)
    assert k["tau_E_global_s"] == pytest.approx(5.1, rel=0.20)


def test_kesner_what_0d_can_check():
    """Volume-free and bracketing checks against Kesner 2004 Table 2 (source A):
    neutron share (34 + 14)/610 = 7.9% within 20%; P_fus, P_brem and tau_E each lie between the uniform-at-peak
    and the profile-integrated (Kesner's own profile laws) 0-D estimates."""
    k = z.kesner_point()
    kp = z.kesner_profile_point()
    assert k["P_n_MW"] / k["P_fus_MW"] == pytest.approx(48.0 / 610.0, rel=0.20)
    assert kp["neutron_share"] == pytest.approx(48.0 / 610.0, rel=0.20)
    for key, ref in (("P_fus_MW", 610.0), ("P_brem_MW", 430.0), ("tau_E_global_s", 5.1)):
        lo, hi = sorted((k[key], kp[key]))
        assert lo < ref < hi, key
    assert kp["P_brem_MW"] == pytest.approx(430.0, rel=0.20)


# ------------------------------------------------------------------------------------------------ plant mode
def test_gain_closed_form_consistent():
    p = z.Params(fuel="DHe3", T_i=70, T_e=60, B=10, beta=0.4, R_w=0.9, eta_th=0.4, eta_h=0.7, eta_dc=0.6,
                 eta_syn=0.3, k_T=z.INF)
    for G in (1.0, 1.25, 3.0):
        r = z.required_tau(p, ("gain", G))
        assert r["G"] == pytest.approx(G, rel=1e-9)
    ign = z.required_tau(p, "ignition")["tau_E"]
    assert z.required_tau(p, ("gain", 3.0))["tau_E"] < ign


def test_self_consistent_Te_balances_electrons():
    p = z.Params(fuel="DHe3", T_i=70, B=10, beta=0.4, R_w=0.95, Te_mode="self", k_T=z.INF)
    r = z.required_tau(p, ("gain", 1.0))
    assert math.isfinite(r["tau_E"]) and 5 < r["T_e"] < 70


# ------------------------------------------------------------------------------------------------ Ochs & Fisch
@pytest.fixture(scope="module")
def of():
    return z.OchsFisch()


def test_ochs_fisch_energy_closure(of):
    eta_a, chi, plant = z.of_plant("FPH+APC")
    t, x, b = of.tau(0.4, 620.0, 250.0, eta_a, chi, plant)
    if math.isfinite(t):
        assert abs(b["r"]["p"] / b["P_F"]) < 1e-6


def test_ochs_fisch_base_breakeven(of):
    r = of.optimise(*z.of_plant("Base"))
    assert r["tau_E"] == pytest.approx(11.8, rel=0.10)


def test_ochs_fisch_all_four(of):
    r = of.optimise(*z.of_plant("FPH+APC+DC+EH"))
    assert r["tau_E"] == pytest.approx(1.4, rel=0.10)


# ------------------------------------------------------------------------------------------------ pulsed
def test_pulsed_tends_to_steady_state():
    """Composition frozen at the steady value (ash at k_ash = 3): required tau_E -> steady value as t_b grows."""
    p = z.Params(fuel="DHe3", x_He3=1.0, T_i=70, T_e=60, B=10, beta=0.4, R_w=0.95, k_T=z.INF, k_ash=3.0,
                 eta_th=0.4, eta_h=0.7)
    steady = z.required_tau(p, ("gain", 1.0))
    st = z.state(p, steady["tau_E"])
    n0 = {k: v for k, v in st["n"].items() if k != "e"}
    vals = [z.batch_required_tau(p, tb, 1.0, 0.5, n0=n0, freeze=True)["tau_E"] for tb in (10.0, 1e3, 1e5)]
    assert vals[0] > vals[1] > vals[2]
    assert vals[2] == pytest.approx(steady["tau_E"], rel=2e-3)


def test_pulsed_reheating_dominates_short_burns():
    p = z.Params(fuel="DHe3", x_He3=1.0, T_i=70, T_e=70, B=10, beta=0.4, R_w=0.95, k_T=z.INF,
                 eta_th=0.4, eta_h=0.7)
    short = z.batch_required_tau(p, 0.1, 1.0, 0.5)
    long_ = z.batch_required_tau(p, 30.0, 1.0, 0.5)
    assert short["reheat_share"] > 0.5 or not math.isfinite(short["tau_E"])
    assert (not math.isfinite(short["tau_E"])) or short["tau_E"] > long_["tau_E"]
    assert long_["reheat_share"] < short["reheat_share"]


def test_batch_conserves_charge_and_burns_fuel():
    p = z.Params(fuel="DHe3", x_He3=1.0, T_i=70, T_e=70, B=10, beta=0.4, k_T=z.INF)
    h = z.batch_history(p, 30.0)
    ne =lambda d: sum(z.SPECIES[k][0] * v for k, v in d.items() if k in z.SPECIES)  # noqa: E731
    end = h["n_end"]
    assert end["alpha"] > 0 and end["p"] > 0
    st0 = z.state(z.replace(p, k_ash=0.0, tritium="c"))
    start = {k: v for k, v in st0["n"].items() if k in z.SPECIES}
    start["T"] = start["alpha"] = start["p"] = 0.0
    # D+He3 -> a+p conserves charge; D+D->T+p does not change charge either (2 -> 2); D+D->He3+n (2 -> 2)
    assert ne(end) == pytest.approx(ne(start), rel=1e-6)


# ------------------------------------------------------------------------------------------------ audit fixes (2026-12-08)
def test_of_sync_off_reproduces_ochs_fisch(of):
    """Synchrotron switched off: the O&F base breakeven 11.7 s (paper 11.8 s) is unchanged by the new code path."""
    of.set_sync(None)
    r = of.optimise(*z.of_plant("Base"), grid=True)
    assert r["status"] == "found" and r["tau_E"] == pytest.approx(11.72, rel=0.01)


def test_of_sync_beta1_Rw099(of):
    """Fix 1: P_S in the electron balance, T_e re-solved, beta held at every state.  beta 1, R_w 0.99: tau_E 18.0 s
    (audit 18 s by its outer B iteration), T_e falls from 141 to ~115 keV, beta exact at the optimum."""
    eta_a, chi, plant = z.of_plant("Base")
    of.set_sync(1.0, 0.99)
    try:
        r = of.optimise(eta_a, chi, plant, grid=True)
    finally:
        of.set_sync(None)
    assert r["tau_E"] == pytest.approx(18.0, rel=0.05)
    assert 105.0 < r["T_e_keV"] < 125.0
    n_b = r["f_B"] * 1e20
    n_p = 1e20 - n_b
    pr = ((n_p + 5 * n_b) * r["T_e_keV"] + n_p * r["T_p_keV"] + n_b * r["T_b_keV"]) * z.KEV
    assert 2 * z.MU0 * pr / r["B_T"] ** 2 == pytest.approx(1.0, rel=1e-9)
    assert r["P_S_over_P_F"] > 0.3


def test_of_sync_iterated_reproduces_audit(of):
    """The audit's route (optimise at fixed B, reset B from pressure) lands on its numbers: 18 s at 118 keV and,
    at beta 0.4 R_w 0.99, 61 s at 103 keV; the beta-held minimum is lower in both cases."""
    eta_a, chi, plant = z.of_plant("Base")
    it = of.optimise_sync_iterated(eta_a, chi, plant, 1.0, 0.99)
    assert it["tau_E"] == pytest.approx(18.0, rel=0.05) and it["T_e_keV"] == pytest.approx(118.0, abs=3.0)
    it4 = of.optimise_sync_iterated(eta_a, chi, plant, 0.4, 0.99)
    assert it4["tau_E"] == pytest.approx(61.0, rel=0.05) and it4["T_e_keV"] == pytest.approx(103.0, abs=3.0)
    of.set_sync(0.4, 0.99)
    try:
        held = of.optimise(eta_a, chi, plant, grid=True)
    finally:
        of.set_sync(None)
    assert held["tau_E"] < it4["tau_E"]


def test_of_sync_beta04_Rw095_none_found(of):
    """beta 0.4, R_w 0.95, vacuum field: no solution on the 72-point grid (audit: none on a 72-point grid)."""
    of.set_sync(0.4, 0.95)
    try:
        r = of.optimise(*z.of_plant("Base"), grid=True)
    finally:
        of.set_sync(None)
    assert not math.isfinite(r["tau_E"]) and r["status"] == "none found"


def test_sync_internal_field_option():
    p = z.Params(fuel="DHe3", T_i=70, T_e=60, B=10, beta=0.4, R_w=0.95)
    a = z.state(p)["P_S"]
    b = z.state(z.replace(p, sync_internal_field=True))["P_S"]
    assert b / a == pytest.approx(0.6 ** 1.25, rel=1e-9)     # P_S ~ B^2.5, B_in = B sqrt(0.6)


@pytest.fixture(scope="module")
def pB_point(of):
    of.set_sync(None)
    return of.optimise(*z.of_plant("Base"))


def test_batch_heating_includes_dWdt(pB_point):
    """Fix 2: at fixed T the ion count rises (p + B -> 3 alpha) by ~15% in 30 s; the energy to heat the new ions is
    charged to P_H.  Plant A (thermal set), eta_rec 0.8, t_b 10 s: G(tau -> inf) 0.744 -> 0.723 (audit 0.723);
    short-burn limit unchanged 0.618."""
    p = z.replace(z.pB11_generic_point(pB_point), eta_th=0.4, eta_h=0.7, eta_dc=0.0)
    h = z.batch_history(p, 10.0)
    assert h["dWdt"].min() > 0
    g_new = z.batch_gain(p, h, 1e12, 0.8)["G"]
    g_old = z.batch_gain(p, h, 1e12, 0.8, include_dWdt=False)["G"]
    assert g_old == pytest.approx(0.744, abs=0.002)
    assert g_new == pytest.approx(0.723, abs=0.002)
    h30 = z.batch_history(p, 30.0)
    n_ion = lambda d: sum(v for k, v in d.items() if k in z.SPECIES)   # noqa: E731
    assert n_ion(h30["n_end"]) / n_ion(h30["n_start"]) - 1 == pytest.approx(0.15, abs=0.01)
    hs = z.batch_history(p, 0.1)
    assert z.batch_gain(p, hs, 1e12, 0.8)["G"] == pytest.approx(0.617, abs=0.002)


def test_batch_energy_bookkeeping(pB_point):
    """Energy conservation of the batch cycle at finite tau_E with P_H > 0 throughout:
    W0 + Int (P_H + P_dep - P_rad - P_L) dt = W(t_b)."""
    p = z.pB11_generic_point(pB_point)
    h = z.batch_history(p, 10.0)
    tau = 30.0
    P_dep = h["P_ch"]
    P_rad = h["P_B"] + h["P_S"]
    P_H = np.maximum(0.0, P_rad + h["W"] / tau + h["dWdt"] - P_dep)
    assert P_H.min() > 0
    P_L = P_H + P_dep - P_rad - h["dWdt"]
    assert P_L == pytest.approx(h["W"] / tau, rel=1e-9)
    gain = np.trapezoid(P_H + P_dep - P_rad - P_L, h["t"])
    assert h["W"][0] + gain == pytest.approx(h["W"][-1], rel=1e-4)


def test_best_set_batch_peak(pB_point):
    """Plant C (best set), eta_rec 0.8: peak G(tau -> inf) over t_b 1.045 -> ~1.006 (audit 1.044 -> 1.005)."""
    p = z.replace(z.pB11_generic_point(pB_point), eta_th=0.6, eta_h=0.8, eta_dc=0.8)
    r = z.batch_peak_gain(p, 0.8, n=13)
    assert r["without_dWdt_pre_audit"]["G_peak"] == pytest.approx(1.044, abs=0.003)
    assert r["with_dWdt"]["G_peak"] == pytest.approx(1.005, abs=0.004)


def test_optimiser_finds_narrow_window():
    """Fix 5: stored-tritium D-D, ash 5 tau_E, 0.5% O, gain 1 (plant A), B 10 T, beta 0.4, R_w 0.95, T_e self.
    The electron-balance root sits within one T_e grid step of the existence edge; the audit found 2.11 s at
    T_i 60 keV where the optimiser returned none.  Now found, at <= 2.11 s."""
    p = z.Params(fuel="catDD", tritium="b", B=10.0, beta=0.4, R_w=0.95, Te_mode="self", k_ash=5.0, f_imp=0.005)
    r60 = z.required_tau(z.replace(p, T_i=60.0), ("gain", 1.0))
    assert r60["tau_E"] == pytest.approx(2.11, rel=0.03)
    r = z.optimise_Ti(p, ("gain", 1.0), 15.0, 100.0, n_grid=12)
    assert r["status"] == "found" and r["tau_E"] <= 2.11 * 1.001


def test_optimiser_reports_none_found():
    p = z.Params(fuel="catDD", tritium="b", B=10.0, beta=0.4, R_w=0.95, Te_mode="self", k_ash=10.0, f_imp=0.005)
    r = z.optimise_Ti(p, "ignition", 15.0, 100.0, n_grid=8)
    assert r["status"] == "none found" and "points" in r["search"]


# ------------------------------------------------------------------------------------------------ Nevins 1998
def test_nevins_clean_triple_products():
    """Nevins 1998: D-He3 (n_He3/n_D = 1/2) 6.7e22 keV s m^-3 at 68 keV; catalysed D-D 1.1e23 at 54 keV."""
    a = z.nevins_min_triple(z.nevins_params("DHe3"), 40.0, 180.0)
    b = z.nevins_min_triple(z.nevins_params("catDD"), 25.0, 110.0)
    assert a["n_e_T_tau"] == pytest.approx(6.7e22, rel=0.03) and a["T_keV"] == pytest.approx(68.0, abs=3.0)
    assert b["n_e_T_tau"] == pytest.approx(1.1e23, rel=0.03) and b["T_keV"] == pytest.approx(54.0, abs=3.0)


def test_nevins_impurity_mix_matches_both_moments():
    """One species Z 7.6 at 0.858% of n_e stands for 1% C + 0.02% Fe: sum n Z and sum n Z^2 within 1%."""
    assert 0.00858 * 7.6 == pytest.approx(0.01 * 6 + 0.0002 * 26, rel=0.01)
    assert 0.00858 * 7.6 ** 2 == pytest.approx(0.01 * 36 + 0.0002 * 676, rel=0.01)


def test_nevins_DHe3_with_impurities_and_ash():
    """Nevins: D-He3 with his impurity mix at tau*_He/tau_E = 5 needs 2.4e23 (alpha fraction 12%)."""
    r = z.nevins_min_triple(z.nevins_params("DHe3", impurities=True, k_ash=5.0), 40.0, 180.0)
    assert r["n_e_T_tau"] == pytest.approx(2.4e23, rel=0.05)


def test_nevins_catDD_ignition_limit():
    """Nevins: catalysed D-D with his impurity mix cannot ignite above tau*_He/tau_E = 2.2 (model 2.12)."""
    assert z.nevins_ignition_limit("catDD") == pytest.approx(2.2, rel=0.06)


# ------------------------------------------------------------------------------- run control (Run Console, T-134)
# Partial runs (checks + two steady rows, a few seconds each) on a copy of the committed findings file, with a
# temporary OPENTRAP_HOME.  The PAUSE flag is the machine-wide one in that temporary home.
_ZD_ARGS = ["--only", "checks,steady", "--steady-slice", "0:2"]
_REAL_STEADY_ROW = z.steady_row


def _zd_home(mp, root: Path) -> Path:
    home = root / "home"
    mp.setenv("OPENTRAP_HOME", str(home))
    mp.setenv("CUDA_VISIBLE_DEVICES", "-1")        # main() sets it; monkeypatch restores it afterwards
    return home


def _zd_out(root: Path, name: str) -> Path:
    out = root / name
    out.write_bytes((Path(z.__file__).resolve().parents[1] / "findings" / "zero_d_advanced_fuels.json").read_bytes())
    return out


def _zd_status(home: Path) -> list:
    import json
    return [json.loads(p.read_text()) for p in sorted((home / "runs").glob("*/status.json"))]


def _zd_result(out: Path) -> dict:
    import json
    d = json.loads(out.read_text())
    d["metadata"].pop("run_time_s")
    return d


def _count_steady(mp, pause_flag: Path | None = None) -> list:
    calls = []
    real = _REAL_STEADY_ROW

    def wrapped(spec):
        r = real(spec)
        calls.append(spec)
        if pause_flag is not None:
            pause_flag.write_text("")                # pause requested while the first row runs
        return r
    mp.setattr(z, "steady_row", wrapped)
    return calls


@pytest.fixture(scope="module")
def zd_uninterrupted(tmp_path_factory):
    root = tmp_path_factory.mktemp("zd_run")
    with pytest.MonkeyPatch.context() as mp:
        home = _zd_home(mp, root)
        out = _zd_out(root, "out.json")
        code = z.main(_ZD_ARGS + ["--out", str(out)])
        return code, _zd_result(out), _zd_status(home), out


def test_run_console_status_phases_and_units(zd_uninterrupted):
    """A run reports to OPENTRAP_HOME/runs/<id>/status.json: one phase per section, one unit per steady row,
    single process, finished; the checkpoint is gone once the output is written."""
    code, res, status, out = zd_uninterrupted
    assert code == 0 and len(status) == 1
    st = status[0]
    assert st["state"] == "finished" and st["workers"] == 1 and st["workers_max"] == 1
    assert [(p["name"], p["units_total"], p["units_done"]) for p in st["phases"]] == [
        ("Checks (Wurzel-Hsu, Kesner, Nevins)", 1, 1), ("Steady table", 2, 2)]
    assert st["units_done"] == st["units_total"] == 3
    assert not out.with_suffix(".checkpoint.jsonl").exists()
    assert res["metadata"]["partial_rerun"]["steady_rows"] == [0, 2]


def test_run_partial_matches_committed_rows(zd_uninterrupted):
    """The recomputed rows and checks are the committed values bit for bit (after the file's 5-digit rounding)."""
    import json
    ref = json.loads((Path(z.__file__).resolve().parents[1] / "findings" / "zero_d_advanced_fuels.json").read_text())
    _, res, _, _ = zd_uninterrupted
    assert res["steady_D_fuels"] == ref["steady_D_fuels"] and res["checks"] == ref["checks"]


def test_run_pause_exits_3_and_resumes_to_same_result(zd_uninterrupted, tmp_path, monkeypatch):
    """PAUSE during the first steady row: that row finishes and is saved, exit code 3; the same command then runs
    only the remaining row and writes what the uninterrupted run wrote."""
    home = _zd_home(monkeypatch, tmp_path)
    home.mkdir(parents=True)
    out = _zd_out(tmp_path, "out.json")
    calls = _count_steady(monkeypatch, pause_flag=home / "PAUSE")
    assert z.main(_ZD_ARGS + ["--out", str(out)]) == 3
    assert len(calls) == 1 and out.with_suffix(".checkpoint.jsonl").exists()
    st = _zd_status(home)[0]
    assert st["state"] == "paused" and st["units_done"] == 2 and st["units_total"] == 3
    (home / "PAUSE").unlink()
    calls = _count_steady(monkeypatch)
    assert z.main(_ZD_ARGS + ["--out", str(out)]) == 0
    assert calls == [z.steady_specs()[1]]                       # only the row that was not done
    assert _zd_result(out) == zd_uninterrupted[1]
    st = _zd_status(home)[0]
    assert st["state"] == "finished" and st["units_done"] == 3 and len(st["sessions"]) == 2


def test_run_fresh_starts_over(tmp_path, monkeypatch):
    """After a paused run, --fresh discards the checkpoint and computes every unit again."""
    home = _zd_home(monkeypatch, tmp_path)
    home.mkdir(parents=True)
    out = _zd_out(tmp_path, "out.json")
    _count_steady(monkeypatch, pause_flag=home / "PAUSE")
    assert z.main(_ZD_ARGS + ["--out", str(out)]) == 3
    (home / "PAUSE").unlink()
    checks = []
    real_nevins = z.run_nevins                                   # called once per checks unit
    monkeypatch.setattr(z, "run_nevins", lambda *a, **k: checks.append(1) or real_nevins(*a, **k))
    calls = _count_steady(monkeypatch)
    assert z.main(_ZD_ARGS + ["--out", str(out), "--fresh"]) == 0
    assert len(calls) == 2 and len(checks) == 1                  # both rows and the checks again
    st = _zd_status(home)[0]
    assert st["state"] == "finished" and len(st["sessions"]) == 1
