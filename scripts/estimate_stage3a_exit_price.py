"""What the helium costs the power balance: its density while it is held and its energy when it leaves
(Stage 3A', Council 8 Round 2, part B7e of the trap; Fable).

The required energy times of the project (``scripts/pb0d_check.py``, after Ochs et al. 2022) assume that an alpha
gives up all of its energy and is then gone.  Two things are missing from that:

* while it is held for a time ``tau_He`` the helium is there, at a density ``S_alpha tau_He``: it brings two
  electrons each and radiates (Ochs, Kolmes & Fisch 2025).  Here the bremsstrahlung formula of the balance is
  evaluated with the helium and its electrons added and the balance re-solved, as for the heavy ion
  (``estimate_stage3a_heavy_ion_cost.py``);
* when it leaves it takes an energy ``E_x`` with it (``3/2 T_i`` at the least for thermal helium; MeV for any exit
  that takes alphas before they are cold).  A fraction ``eta`` of that may be recovered and put back as heating.
  The loss budget of the balance, ``P_F - P_B = U / tau_E*``, is reduced by ``3 E_x (1 - eta)`` per reaction.  The
  temperatures are not re-solved for the smaller alpha heating (first order).

Output: the energy confinement time left for everything else, per case.  Two kinds of recovery are kept apart:
``returned`` is a share of the helium's own energy put back as heating; ``eta_L`` is a converter on all of the
end loss, the helium's exit energy included, whose output is put back as heating (Ochs et al. 2022, Eq. 36).

Usage:  python scripts/estimate_stage3a_exit_price.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

_spec = importlib.util.spec_from_file_location("pb0d_check", REPO / "scripts" / "pb0d_check.py")
pb0d = importlib.util.module_from_spec(_spec)
sys.modules["pb0d_check"] = pb0d
_spec.loader.exec_module(pb0d)

N_P, N_B = 8.5e13, 1.5e13                       # per cm^3
E_F_MEV = 8.68
CASES = {"no channelling": (0.0, (1.0, 0.0, 0.0)), "all to protons": (1.0, (1.0, 0.0, 0.0)), "all to boron": (1.0, (0.0, 1.0, 0.0))}
HOLD_TIMES_S = (0.0, 0.054, 0.27, 1.0, 2.4, 5.0)
EXIT_MEV = {"nothing (the balance as published)": 0.0, "thermal helium, 3/2 T_i": 0.45, "helium at 500 keV (Ochs, Kolmes & Fisch 2025)": 0.75,
            "the parallel third of the birth energy": 0.97, "radial exit at Neon's parameters": 2.0}
RETURNED = (0.0, 0.5)
CONVERTERS = (0.0, 0.5, 0.6, 0.9)
# Ochs et al. 2022, eta_alpha = 1, chi = 1 (all alpha power to fast protons), the paper's own point at
# n_i = 1e14 per cm^3: P_F = 1.23, P_B = 1.02 W/cm^3, P_L / P_F = 17%, tau_E* = 66 s
BEST = {"P_F_W_cm3": 1.23, "P_B_W_cm3": 1.02, "tau_E_s": 66.0, "n_i_cm3": 1.0e14}


def helium_per_cm3(tau_he_s: float, P_F_W_cm3: float) -> float:
    """Helium density held for ``tau_he_s`` at the fusion power of the point."""
    return 3.0 * P_F_W_cm3 / (E_F_MEV * 1e6 * pb0d.E_CHARGE) * tau_he_s


def solve(case: str, n_he: float):
    """The 0-D point with ``n_he`` helium ions per cm^3 added to the radiation (charge 2, their electrons included)."""
    eta, split = CASES[case]
    plain = pb0d.bremsstrahlung_eV_cm3_s
    sv = pb0d.calibrate_sv_ef_300(include_x2_erratum=False)

    def with_helium(n_p, n_b, n_e, T_e_eV, **kw):
        # the formula takes Z_eff from n_p + 25 n_b over n_e: fold the helium in as 4 n_He more "protons" of charge
        # weight and 2 n_He more electrons
        return plain(n_p + 4.0 * n_he, n_b, n_e + 2.0 * n_he, T_e_eV, **kw)

    pb0d.bremsstrahlung_eV_cm3_s = with_helium
    try:
        return pb0d.solve_pb0d_point(N_B / N_P, 300.0, eta_alpha=eta, split=split, sv_ef_300=sv, include_x2_erratum=False)
    finally:
        pb0d.bremsstrahlung_eV_cm3_s = plain


def exit_share(E_x_MeV: float, returned: float) -> float:
    """Share of the fusion power that three alphas per reaction take out and that does not come back."""
    return 3.0 * E_x_MeV * (1.0 - returned) / E_F_MEV


def time_left(r, E_x_MeV: float, returned: float) -> float | None:
    """Energy time left for everything else [s]; None when the budget is gone."""
    if not r.ignited:
        return None
    m = r.margin_PL_over_PF - exit_share(E_x_MeV, returned)
    return r.tau_E_star_s * r.margin_PL_over_PF / m if m > 0.0 else None


def time_left_with_converter(tau_star_s: float, margin: float, E_x_MeV: float, eta_L: float) -> float | None:
    """Energy time left [s] when a share ``eta_L`` of all the end loss, the helium's exit energy included, comes
    back as heating: ``(P_tr + P_He)(1 - eta_L) = P_F - P_B``.  ``margin`` is ``(P_F - P_B) / P_F``."""
    m = margin / (1.0 - eta_L) - exit_share(E_x_MeV, 0.0)
    return tau_star_s * margin / m if m > 0.0 else None


def best_published_case(tau_he_s: float) -> dict:
    """The fast-proton point of Ochs et al. 2022 with helium held for ``tau_he_s``: its share of the fuel ions and
    the loss budget left after its radiation (first order: Ochs, Kolmes & Fisch 2025, Eq. 11)."""
    P_F, P_B = BEST["P_F_W_cm3"], BEST["P_B_W_cm3"]
    x = helium_per_cm3(tau_he_s, P_F) / BEST["n_i_cm3"]
    m0 = (P_F - P_B) / P_F
    return {"helium_share_of_fuel_ions": x, "margin_without_helium": m0, "margin": m0 - 2.1 * x * P_B / P_F}


def best_case_time(tau_he_s: float, E_x_MeV: float, *, returned: float = 0.0, eta_L: float = 0.0) -> float | None:
    """Energy time left [s] in the fast-proton point; ``returned`` and ``eta_L`` are alternatives (see the module text)."""
    b = best_published_case(tau_he_s)
    budget0 = BEST["tau_E_s"] * b["margin_without_helium"]          # U / P_F [s]
    if b["margin"] <= 0.0:
        return None
    if eta_L > 0.0:
        m = b["margin"] / (1.0 - eta_L) - exit_share(E_x_MeV, 0.0)
    else:
        m = b["margin"] - exit_share(E_x_MeV, returned)
    return budget0 / m if m > 0.0 else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_exit_price.json")
    args = ap.parse_args()
    fmt = lambda t: "none" if t is None else f"{t:.0f} s"   # noqa: E731
    out = {"metadata": {"script": "scripts/estimate_stage3a_exit_price.py", "exit_energies_MeV": EXIT_MEV, "returned": RETURNED,
                        "status": "PRELIMINARY: first order in the exit energy; helium at the fuel temperature for its radiation only"},
           "exit_share_of_fusion_power": {k: exit_share(v, 0.0) for k, v in EXIT_MEV.items()}, "cases": {}}
    print("Share of the fusion power leaving with the helium: " + "; ".join(f"{k}: {100 * exit_share(v, 0.0):.1f}%" for k, v in EXIT_MEV.items()))
    for case in CASES:
        base = solve(case, 0.0)
        rows = []
        print(f"\n{case}: loss budget {100 * base.margin_PL_over_PF:.1f}% of the fusion power, required time {base.tau_E_star_s:.0f} s, T_e {base.T_e_keV:.0f} keV")
        for tau in HOLD_TIMES_S:
            n_he = helium_per_cm3(tau, base.P_F_W_cm3)
            r = solve(case, n_he)
            row = {"helium_held_s": tau, "helium_per_cent_of_fuel_ions": 100 * n_he / (N_P + N_B), "ignited": bool(r.ignited),
                   "loss_budget_over_fusion_power": r.margin_PL_over_PF if r.ignited else None, "T_e_keV": r.T_e_keV,
                   "radiation_over_fusion_power": r.P_B_W_cm3 / r.P_F_W_cm3,
                   "time_left_s": {k: {f"{int(100 * q)}% returned": time_left(r, v, q) for q in RETURNED} for k, v in EXIT_MEV.items()},
                   "time_left_with_converter_on_all_end_loss_s": {k: {f"eta_L {e:g}": (time_left_with_converter(r.tau_E_star_s, r.margin_PL_over_PF, v, e) if r.ignited else None)
                                                                        for e in CONVERTERS} for k, v in EXIT_MEV.items()}}
            rows.append(row)
            cells = "; ".join(f"{v:g} MeV: {fmt(time_left(r, v, 0.0))} / {fmt(time_left(r, v, 0.5))}" for v in EXIT_MEV.values())
            print(f"  helium held {tau:5.3f} s ({row['helium_per_cent_of_fuel_ions']:.2f}%): budget "
                  + (f"{100 * r.margin_PL_over_PF:.1f}%" if r.ignited else "gone") + f";  exit energy: time left with nothing / half returned:  {cells}")
        out["cases"][case] = rows
    # the most favourable published case (Ochs et al. 2022, all alpha power to fast protons: 66 s), its own powers
    best = []
    print(f"\nOchs et al. 2022, fast protons, 66 s (loss budget {100 * best_published_case(0.0)['margin']:.1f}% of its fusion power); thermal helium, 3/2 T_i:")
    for tau in HOLD_TIMES_S:
        b = best_published_case(tau)
        row = {"helium_held_s": tau, "helium_per_cent_of_fuel_ions": 100 * b["helium_share_of_fuel_ions"], "loss_budget_over_fusion_power": b["margin"],
               "time_left_s": {k: {f"{int(100 * q)}% returned": best_case_time(tau, v, returned=q) for q in RETURNED} for k, v in EXIT_MEV.items()},
               "time_left_with_converter_on_all_end_loss_s": {k: {f"eta_L {e:g}": best_case_time(tau, v, eta_L=e) for e in CONVERTERS if e > 0.0} for k, v in EXIT_MEV.items()}}
        best.append(row)
        print(f"  helium held {tau:5.3f} s ({row['helium_per_cent_of_fuel_ions']:.2f}%): budget {100 * b['margin']:.1f}%;  nothing / half of its energy returned: "
              f"{fmt(best_case_time(tau, 0.45))} / {fmt(best_case_time(tau, 0.45, returned=0.5))};  converter on all end loss at 50 / 60 / 90%: "
              + " / ".join(fmt(best_case_time(tau, 0.45, eta_L=e)) for e in (0.5, 0.6, 0.9)))
    out["most_favourable_published_case_66_s"] = best
    print("\nThe project's cases with a converter on all end loss at 50 / 60 / 90% (thermal helium, held 0 and 0.27 s):")
    for case in CASES:
        base = solve(case, 0.0)
        cells = []
        for tau in (0.0, 0.27):
            r = solve(case, helium_per_cm3(tau, base.P_F_W_cm3))
            cells.append(" / ".join(fmt(time_left_with_converter(r.tau_E_star_s, r.margin_PL_over_PF, 0.45, e) if r.ignited else None) for e in (0.5, 0.6, 0.9)))
        print(f"  {case}: {cells[0]};   {cells[1]}")
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"Saved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
