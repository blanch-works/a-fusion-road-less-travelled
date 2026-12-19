"""What a trace ion with the alphas' charge-to-mass ratio does once the waves have reshaped it (Council 7, R1).

Linear theory (``scan_stage3a_minority_absorber.py``) keeps the added species Maxwellian and finds that tens of
parts per million of oxygen-16 stop the ``n = 3`` wave.  Here the species is put under the waves at the
amplitudes of the states of the three-wave balance, with collisions on protons, boron-11 and electrons
(``opentrap.minority_ql``: one quadrature per class of parallel energy), and three things are read off:

  saturation   the damping of each wave by the species, over its linear value (for a wave that is absent:
               the damping a seed of it would meet);
  throughput   the power one ion takes from the waves and passes on by collisions [MeV/s];
  electrons    the share of that power that ends in electrons.

From them: the concentration at which the species gives the ``n = 3`` wave an ion sink of ten times its
electron damping in the state where the three waves coexist; the share of the channelled alpha power the
species then carries; and what that power is worth on the merit scale ``0.54 ions - 4.8 electrons``.

Cross-check of the model: its linear damping per unit density against that of the dispersion scan (two
calculations with nothing in common but the plasma).

Second part: ions that meet the ``n = 3`` wave and no other.  Every ion of the family above has all its
harmonics on alpha harmonics, so the two strong waves flatten it where it would damp ``n = 3``.  An ion with
charge over mass near 0.374 has its fourth harmonic inside the ``n = 3`` wave and no harmonic within 2% of the
other two.  No bare nucleus is that neutron-rich; ions of heavy elements with three to five electrons left
are.  For each: where the resonance lies, the linear damping, and the damping left against the amplitude of
``n = 3`` with the other two waves at full strength (``model_stage3a_branch_competition.py --selective`` puts
that curve into the three-wave balance).

Usage:  python scripts/model_stage3a_minority_saturation.py [--species O16 Ne20 ...] [--selective-only]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import alpha_channel as ac  # noqa: E402
from opentrap import minority_ql as mq  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402

MEV = 1.0e6 * mq.QE
M_E_U = 5.48579909065e-4
ISOTOPES = {"D": (1, 2.01410177784), "He4": (2, 4.00260325413), "Li6": (3, 6.0151228874), "B10": (5, 10.01293695),
            "C12": (6, 12.0), "O16": (8, 15.99491461957), "Ne20": (10, 19.9924401762), "Si28": (14, 27.97692653465),
            "Ca40": (20, 39.962590863)}
# beyond neon: the bare nuclei with charge over mass one half (the family goes on), and a few others for the chart
BEYOND_NEON = {"Na23": (11, 22.98976928), "Mg24": (12, 23.985041697), "Al27": (13, 26.98153853), "Si28": (14, 27.97692653465),
               "S32": (16, 31.9720711744), "Ar36": (18, 35.967545105), "Ar40": (18, 39.9623831237), "Ca40": (20, 39.962590863),
               "Ca48": (20, 47.95252276), "Fe56": (26, 55.93493633), "Ni58": (28, 57.93534241), "Kr84": (36, 83.9114977282),
               "Xe132": (54, 131.9041550856), "Xe136": (54, 135.907214484), "W184": (74, 183.95093092), "Pb208": (82, 207.9766525),
               "Th232": (90, 232.0380558), "U238": (92, 238.0507884)}
# ions with a few electrons left whose fourth harmonic lies inside the n = 3 wave: name -> (charge, atomic mass [u])
ON_N3_ALONE = {"Xe136 51+": (51, 135.907214484), "Gd160 60+": (60, 159.9270541), "Yb176 66+": (66, 175.9425717),
               "W184 69+": (69, 183.95093092), "Os192 72+": (72, 191.9614807), "Pb208 78+": (78, 207.9766525),
               "Th232 87+": (87, 232.0380558), "U238 89+": (89, 238.0507884)}
M_P_U = 1.007276466621
ORDER = ("n3", "n5", "n13")
# amplitudes (n3, n5, n13) [V/m] of the states of the balance model (findings/stage3a_branch_competition.json)
STATES = (("n3 absent", (0.0, 1.5e5, 2.1e6)), ("three waves, n3 with an ion sink of 10 x its electron damping", (1.73e5, 1.96e5, 3.87e5)),
          ("end state with the beat", (1.06e6, 1.61e5, 0.0)), ("all three at 1e5 V/m", (1.0e5, 1.0e5, 1.0e5)),
          ("all three at 3e4 V/m", (3.0e4, 3.0e4, 3.0e4)), ("all three at 1e4 V/m", (1.0e4, 1.0e4, 1.0e4)),
          ("all three at 3e3 V/m", (3.0e3, 3.0e3, 3.0e3)))
P_CHANNELLED, C_E3 = 1.0e7, 7.23e-6           # W/m^2; W/m^2 per (V/m)^2 (electron damping of n3, cutoff_c)
W_ION, COST_E = 0.54, 4.8
BALANCE = REPO / "findings" / "stage3a_minority_balance.json"
OUT = REPO / "findings" / "stage3a_minority_saturation.json"


def state_row(tab: mq.SpeciesTables, E: tuple, base: dict) -> dict:
    # a wave that is absent enters as a seed of 1 V/m: its entry under ``saturation`` is then the damping a
    # seed of that wave would meet from the species as the other waves have left it
    s = mq.steady_state(tab, tuple(max(e, 1.0) for e in E))
    pb, pb0 = s["power_to_backgrounds_W_per_ion"], base["power_to_backgrounds_W_per_ion"]
    extra = pb - pb0                                   # what the waves add to the exchange with each background
    pw = s["power_from_waves_W_per_ion"]
    return {"E_V_per_m": list(E), "saturation": dict(zip(ORDER, map(float, s["saturation"]))),
            "MeV_per_s_per_ion": float(pw.sum() / MEV),
            "shares_taken_from_the_waves": dict(zip(ORDER, map(float, pw / max(pw.sum(), 1e-300)))),
            "electron_share_of_what_it_passes_on": float(extra[-1] / max(extra.sum(), 1e-300)),
            "mean_K_perp_MeV": float(s["mean_K_perp_J"] / MEV), "share_of_ions_above_ten_T": float(s["share_above_ten_T"]),
            "energy_residual_over_power": float(s["energy_residual_over_power"])}


def species_block(name: str, waves: list, scan_lin: dict | None, per_nucleon: float = 4.0, T_eV: float = 3.0e5) -> dict:
    Z, mu = ISOTOPES[name]
    mass = (mu - Z * M_E_U) * mq.AMU
    tab = mq.build_tables(name, mass, Z, T_eV, waves, K_max_eV=per_nucleon * 1.0e6 * round(mu))
    base = mq.steady_state(tab, (0.0, 0.0, 0.0))
    lin = dict(zip(ORDER, map(float, tab.linear_sink_per_density * 1.0e18)))
    # tube inventory per unit of midplane density: linear sink per density over linear power per ion
    probe = mq.steady_state(tab, (1.0, 1.0, 1.0))["linear_W_per_ion"]
    ell = float(np.mean(tab.linear_sink_per_density / probe))
    out = {"Z": Z, "mass_u": mu, "T_eV": T_eV, "top_of_the_K_perp_axis_MeV": per_nucleon * round(mu),
           "linear_sink_per_per_cent_W_m2_per_V2m2": lin,
           "the_same_from_the_dispersion_scan": scan_lin,
           "this_model_over_the_scan": None if scan_lin is None else {k: lin[k] / scan_lin[k] for k in ORDER},
           "tube_inventory_per_unit_midplane_density_m": ell, "states": {}}
    for label, E in STATES:
        out["states"][label] = state_row(tab, E, base)
    # the coexisting state: concentration that gives n3 an ion sink of ten times its electron damping
    row = out["states"][STATES[1][0]]
    per_pct3 = (scan_lin or lin)["n3"]
    pct = 10.0 * C_E3 / (per_pct3 * row["saturation"]["n3"])
    carried = pct * 1.0e18 * ell * row["MeV_per_s_per_ion"] * MEV / P_CHANNELLED
    eps = row["electron_share_of_what_it_passes_on"]
    out["for_an_n3_sink_of_ten_times_its_electron_damping"] = {
        "per_cent_of_fuel_ions_linear": 10.0 * C_E3 / per_pct3, "per_cent_of_fuel_ions_saturated": pct,
        "share_of_the_channelled_power_the_species_then_carries": carried,
        "worth_of_that_power_on_the_merit_scale_per_unit": W_ION * (1.0 - eps) - COST_E * eps}
    out["share_of_the_channelled_power_per_per_cent_at_the_cap"] = 1.0e18 * ell * out["states"][STATES[0][0]]["MeV_per_s_per_ion"] * MEV / P_CHANNELLED
    return out


def nearest_harmonics(charge: int, atomic_mass_u: float) -> dict:
    """For each wave: the harmonic of the ion nearest to it, the field offset ``omega / (m Omega_s) - 1`` and
    where the resonance lies [m, and in units of the wave's width]; no position if the offset is negative
    (the resonance would need a field below the midplane value)."""
    om = charge * M_P_U / (atomic_mass_u - charge * M_E_U)                # cyclotron frequency over the proton's
    out = {"Omega_over_Omega_p": om}
    for k in ORDER:
        b = ac.BRANCHES_R5_L10[k]
        m = max(1, round(b["omega_over_Omp"] / om))
        D = b["omega_over_Omp"] / (m * om) - 1.0
        z = 10.0 * math.sqrt(D) if D >= 0.0 else None
        out[k] = {"harmonic": m, "field_offset": D, "z_res_m": z, "z_res_over_sigma_z": None if z is None else z / b["sigma_z"]}
    return out


E3_GRID = tuple(float(x) for x in np.round(np.logspace(2.0, 6.5, 28), -1))
STRONG = (1.96e5, 3.87e5)          # n5 and n13 of the state where the three waves coexist


def selective_block(name: str, cases: dict) -> dict:
    """An ion on the n = 3 wave alone: linear damping of the three waves, and the damping of n = 3 that is left
    against that wave's amplitude with n5 and n13 at ``STRONG``."""
    q, mu = ON_N3_ALONE[name]
    near = nearest_harmonics(q, mu)
    mass = (mu - q * M_E_U) * mq.AMU
    waves = [(cases[k], near[k]["harmonic"]) for k in ORDER]
    tab = mq.build_tables(name, mass, float(q), 3.0e5, waves, K_max_eV=400.0 * 3.0e5)
    lin = dict(zip(ORDER, map(float, tab.linear_sink_per_density * 1.0e18)))
    base = mq.steady_state(tab, (0.0, 0.0, 0.0))["power_to_backgrounds_W_per_ion"]
    alone = mq.steady_state(tab, (100.0, 0.0, 0.0))
    rows = []
    for E3 in E3_GRID:
        s = mq.steady_state(tab, (E3, *STRONG))
        extra = s["power_to_backgrounds_W_per_ion"] - base
        pw = s["power_from_waves_W_per_ion"]
        rows.append({"E3_V_per_m": E3, "damping_left": float(s["saturation"][0]),
                     "sink_per_per_cent_W_m2_per_V2m2": float(lin["n3"] * s["saturation"][0]),
                     "taken_from_n5_and_n13_over_taken_from_n3": float((pw[1] + pw[2]) / max(pw[0], 1e-300)),
                     "MeV_per_s_per_ion": float(pw.sum() / MEV),
                     "electron_share_of_what_it_passes_on": float(extra[-1] / max(extra.sum(), 1e-300)),
                     "mean_K_perp_MeV": float(s["mean_K_perp_J"] / MEV),
                     "energy_residual_over_power": float(s["energy_residual_over_power"])})
    return {"charge": q, "atomic_mass_u": mu, "nearest_harmonics": near, "linear_sink_per_per_cent_W_m2_per_V2m2": lin,
            "per_cent_of_fuel_ions_for_a_linear_n3_sink_of_ten_times_its_electron_damping": 10.0 * C_E3 / lin["n3"],
            "damping_left_at_100_V_per_m_without_and_with_the_two_strong_waves":
                [float(alone["saturation"][0]), rows[0]["damping_left"]],
            "n5_and_n13_V_per_m": list(STRONG), "against_the_amplitude_of_n3": rows}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--species", nargs="+", default=["O16", "Ne20", "C12", "B10", "He4", "Li6", "D", "Ca40"], choices=list(ISOTOPES))
    ap.add_argument("--selective", nargs="+", default=list(ON_N3_ALONE), choices=list(ON_N3_ALONE))
    ap.add_argument("--selective-only", action="store_true", help="keep the family part of the existing result")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    lower_priority("idle")
    waves = [(ac.branch_case(b), n) for b, n in (("n3", 3), ("n5", 5), ("n13", 13))]
    scan = json.loads(BALANCE.read_text(encoding="utf-8"))["species"] if BALANCE.exists() else {}

    # collisions against the number the drag solver uses: slowing-down time of a 3.5 MeV alpha on electrons
    m_a = 4.001506179127 * mq.AMU
    bgs = mq.reference_background()
    tau = 1.0 / float(mq.test_particle_rates(m_a, 2.0, np.array([math.sqrt(2.0 * 3.5 * MEV / m_a)]), bgs[-1])["nu_s"][0])
    print(f"slowing-down time of a 3.5 MeV alpha on electrons: {tau:.2f} s (drag solver: 11.4 s)")
    out = {"metadata": {
        "description": "A trace ion with the alphas' charge-to-mass ratio under the three waves with collisions: what is left of "
                       "its damping, what it carries, where that ends (mirror ratio 5, L = 10 m)",
        "alpha_electron_slowing_down_time_s": tau, "ln_lambda": 20.0, "P_channelled_W_m2": P_CHANNELLED, "c_e_n3": C_E3,
        "merit_weights": {"ions": W_ION, "electron_cost": COST_E},
        "limits": ["quasilinear diffusion in K_perp at fixed K_par with first-order kicks; Gaussian wave envelopes",
                   "classes of K_par keep their Maxwellian numbers: no collisional exchange between them",
                   "no loss through the mirrors: no flux through the loss-cone edge (with it the species would be pumped out, "
                   "and next to the edge it would feed the waves, as the protons do)",
                   "the species does not change the waves; the amplitudes are those of the states without it",
                   "the electron share depends on how far up the species is allowed to go: see top_of_the_axis"]},
        "species": {}, "top_of_the_axis": {}}
    if args.selective_only and args.out.exists():
        old = json.loads(args.out.read_text(encoding="utf-8"))
        out["species"], out["top_of_the_axis"] = old["species"], old["top_of_the_axis"]
        args.species = []
    for name in args.species:
        t0 = time.time()
        b = species_block(name, waves, scan.get(f"{name} at 300 keV", {}).get("sink_per_per_cent_W_m2_per_V2m2"))
        out["species"][name] = b
        print(f"\n{name}   [{time.time() - t0:.0f} s]   linear sink per per cent, this model over the dispersion scan: "
              + ("not in the scan file" if b["this_model_over_the_scan"] is None
                 else " ".join(f"{k} {v:.2f}" for k, v in b["this_model_over_the_scan"].items()))
              + f";   tube inventory {b['tube_inventory_per_unit_midplane_density_m']:.1f} m of midplane density")
        for label, r in b["states"].items():
            print(f"  {label:<62s} damping left: " + " ".join(f"{r['saturation'][k]:8.1e}" for k in ORDER)
                  + f";  {r['MeV_per_s_per_ion']:6.1f} MeV/s per ion;  to electrons {r['electron_share_of_what_it_passes_on']:.3f};  "
                  f"mean K_perp {r['mean_K_perp_MeV']:5.2f} MeV")
        f = b["for_an_n3_sink_of_ten_times_its_electron_damping"]
        print(f"  n3 sink of 10 x its electron damping: {f['per_cent_of_fuel_ions_linear']:.2g}% in linear theory, "
              f"{f['per_cent_of_fuel_ions_saturated']:.2g}% saturated; the species then carries "
              f"{f['share_of_the_channelled_power_the_species_then_carries']:.2f} of the channelled power, worth "
              f"{f['worth_of_that_power_on_the_merit_scale_per_unit']:+.2f} per unit (boron heating: +0.54)")
        print(f"  at its cap 1% of the fuel ions carries {b['share_of_the_channelled_power_per_per_cent_at_the_cap']:.2f} of the channelled power")
        args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    if "O16" in args.species:
        print("\noxygen-16 in the coexisting state against the top of the K_perp axis [MeV per nucleon]:")
        for per_nucleon in (0.5, 1.0, 2.0, 4.0, 8.0):
            b = species_block("O16", waves, None, per_nucleon=per_nucleon)
            r = b["states"][STATES[1][0]]
            out["top_of_the_axis"][f"{per_nucleon}"] = r
            print(f"  {per_nucleon:4.1f}: damping left " + " ".join(f"{r['saturation'][k]:8.1e}" for k in ORDER)
                  + f";  {r['MeV_per_s_per_ion']:5.1f} MeV/s per ion;  to electrons {r['electron_share_of_what_it_passes_on']:.3f};  "
                  f"mean K_perp {r['mean_K_perp_MeV']:5.2f} MeV")
        args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")

    # ---- second part: which ions meet the n = 3 wave and no other
    out["chart_beyond_neon_bare_nuclei"] = {k: nearest_harmonics(*v) for k, v in BEYOND_NEON.items()}
    print("\nbare nuclei beyond neon: nearest harmonic, field offset [%] and resonance position [widths of the wave]")
    for k, r in out["chart_beyond_neon_bare_nuclei"].items():
        print(f"  {k:<6s} {r['Omega_over_Omega_p']:.5f}  " + "   ".join(
            f"{w}: m = {r[w]['harmonic']:2d} {100.0 * r[w]['field_offset']:+7.3f}% "
            + ("  none" if r[w]["z_res_over_sigma_z"] is None else f"{r[w]['z_res_over_sigma_z']:6.2f}") for w in ORDER))
    cases = {k: ac.branch_case(k) for k in ORDER}
    out["ions_on_n3_alone"] = {}
    print("\nions with a few electrons left that meet the n = 3 wave at their fourth harmonic")
    for name in args.selective:
        t0 = time.time()
        b = selective_block(name, cases)
        out["ions_on_n3_alone"][name] = b
        nh, lin = b["nearest_harmonics"], b["linear_sink_per_per_cent_W_m2_per_V2m2"]
        print(f"\n{name}   [{time.time() - t0:.0f} s]   n3: harmonic {nh['n3']['harmonic']}, offset {100.0 * nh['n3']['field_offset']:+.3f}%, "
              f"at {nh['n3']['z_res_over_sigma_z']:.2f} widths;  nearest to n5: {100.0 * nh['n5']['field_offset']:+.2f}%, to n13: "
              f"{100.0 * nh['n13']['field_offset']:+.2f}%")
        print(f"  linear sink per per cent [W/m2 per (V/m)^2]: n3 {lin['n3']:.3g}, n5 {lin['n5']:.1e}, n13 {lin['n13']:.1e};   "
              f"n3 sink of 10 x its electron damping at {b['per_cent_of_fuel_ions_for_a_linear_n3_sink_of_ten_times_its_electron_damping']:.2g}%")
        print("  damping of n3 left, MeV/s per ion, share to electrons, against the amplitude of n3 (n5, n13 at full strength):")
        for r in b["against_the_amplitude_of_n3"][::3]:
            print(f"    {r['E3_V_per_m']:9.3g} V/m: {r['damping_left']:8.3g}  {r['MeV_per_s_per_ion']:8.1f}  {r['electron_share_of_what_it_passes_on']:.3f}"
                  f"   mean K_perp {r['mean_K_perp_MeV']:6.2f} MeV")
        args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
