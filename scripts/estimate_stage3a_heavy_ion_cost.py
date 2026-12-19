"""What a heavy ion on the n = 3 wave costs in radiation (Stage 3A', Council 7 Round 2, R33; Fable).

The three-wave balance (``findings/stage3a_selective_absorber_balance.json``) gives the concentration of the one
charge state that is in resonance.  The element is spread over its charge states and all of them radiate.
With the share of the element in the resonant state and its radiated power per ion at 150 keV
(``notes/heavy_ion_charge_states_150keV.md``: coronal balance with relativistic rates, Opus 5.5, two steps
re-derived by hand by Fable) this script gives, per ion:

* the concentration of the element needed for the two thresholds of the balance (the lowest concentration
  at which a state with ``n = 3`` held down is reached at all, and the lowest at which no other state is
  reached from noise);
* the radiation that adds, in units of the fuel's bremsstrahlung (Ochs et al. 2022, Eq. 16, as in
  ``scripts/pb0d_check.py``);
* the energy confinement time the 0-D balance then asks for (``pb0d_check.solve_pb0d_point`` with the
  bremsstrahlung multiplied), without channelling and with all alpha power channelled to protons or to boron.

Not included: the electrons the element brings, which raise the fuel bremsstrahlung in proportion (0.2-0.3% more
electrons for lead, 0.5-10% for xenon over the rows of the table), the isotope (only one
isotope is in resonance: the element has to be enriched or its radiation rises by the inverse abundance),
departures from coronal balance.

Usage:  python scripts/estimate_stage3a_heavy_ion_cost.py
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
sys.modules["pb0d_check"] = pb0d               # dataclasses look the module up by name
_spec.loader.exec_module(pb0d)

T_E_EV = 1.5e5
N_P, N_B = 8.5e13, 1.5e13                      # per cm^3
# share of the element in the resonant charge state at 150 keV (best, low, high) and radiated power per ion and
# per electron density [W m^3]: notes/heavy_ion_charge_states_150keV.md, sections 0 and 4
IONS = {"Xe136 51+": {"share": (0.017, 0.010, 0.026), "L_Z": 3.6e-32, "abundance": 0.08857},
        "W184 69+": {"share": (0.008, 0.0035, 0.018), "L_Z": 6.5e-32, "abundance": 0.3064},
        "Pb208 78+": {"share": (0.17, 0.12, 0.23), "L_Z": 8.0e-32, "abundance": 0.524}}
GOOD = {"n5+n13", "n3+n5+n13"}                 # states of the balance with n = 3 absent or held at kV/m
CASES = {"no channelling": (0.0, (1.0, 0.0, 0.0)), "all to protons": (1.0, (1.0, 0.0, 0.0)), "all to boron": (1.0, (0.0, 1.0, 0.0))}


def fuel_radiation_per_ion() -> float:
    """Bremsstrahlung of the fuel per electron density and per fuel ion [W m^3] at the reference point."""
    n_e = N_P + 5.0 * N_B
    P = pb0d.bremsstrahlung_eV_cm3_s(N_P, N_B, n_e, T_E_EV, include_x2_erratum=False)
    return P * pb0d.E_CHARGE / (n_e * (N_P + N_B)) * 1.0e-6


def thresholds(rows: list[dict]) -> tuple[float, float]:
    """Per cent of the fuel ions in the charge state: first row with a good state, first row with nothing else."""
    some = min(r["per_cent_of_fuel_ions_in_the_charge_state"] for r in rows if GOOD & set(r["states_reached_from_noise"]))
    only = min(r["per_cent_of_fuel_ions_in_the_charge_state"] for r in rows if set(r["states_reached_from_noise"]) <= GOOD)
    return some, only


def required_time(extra: float) -> dict:
    """Energy confinement time [s] the 0-D balance asks for with the bremsstrahlung multiplied by ``1 + extra``."""
    plain = pb0d.bremsstrahlung_eV_cm3_s
    sv = pb0d.calibrate_sv_ef_300(include_x2_erratum=False)      # the baseline of F-001 (458 s at 13% boron)
    pb0d.bremsstrahlung_eV_cm3_s = lambda *a, **k: (1.0 + extra) * plain(*a, **k)
    try:
        out = {}
        for label, (eta, split) in CASES.items():
            r = pb0d.solve_pb0d_point(N_B / N_P, 300.0, eta_alpha=eta, split=split, sv_ef_300=sv, include_x2_erratum=False)
            out[label] = r.tau_E_star_s if r.ignited else None
        return out
    finally:
        pb0d.bremsstrahlung_eV_cm3_s = plain


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--balance", type=Path, default=REPO / "findings" / "stage3a_selective_absorber_balance.json")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_heavy_ion_cost.json")
    args = ap.parse_args()

    balance = json.loads(args.balance.read_text(encoding="utf-8"))["ions"]
    L_fuel = fuel_radiation_per_ion()
    base = required_time(0.0)
    fmt = lambda t: "no ignition" if t is None else f"{t:.0f} s"   # noqa: E731
    print(f"Fuel bremsstrahlung per fuel ion: {L_fuel:.3e} W m^3.  Required time without the ion: "
          + ", ".join(f"{k} {fmt(v)}" for k, v in base.items()))
    out = {"metadata": {"script": "scripts/estimate_stage3a_heavy_ion_cost.py", "T_e_eV": T_E_EV,
                        "fuel_radiation_W_m3_per_fuel_ion": L_fuel, "required_time_s_without_the_ion": base,
                        "status": "PRELIMINARY: charge-state shares computed from rates, not tabulated at 150 keV"},
           "ions": {}}
    for name, d in IONS.items():
        some, only = thresholds(balance[name]["rows"])
        rows = []
        for label, pct in (("n = 3 held in some runs", some), ("n = 3 held in every run", only)):
            for which, share in zip(("best", "low share", "high share"), d["share"]):
                element = pct / share                                  # per cent of the fuel ions
                extra = 0.01 * element * d["L_Z"] / L_fuel
                rows.append({"threshold": label, "share_case": which, "share_in_the_state": share,
                             "per_cent_in_the_state": pct, "per_cent_of_the_element": element,
                             "radiation_added_over_fuel_bremsstrahlung": extra,
                             "the_same_with_natural_isotopes": extra / d["abundance"],
                             "required_time_s": required_time(extra)})
                if which == "best":
                    r = rows[-1]
                    print(f"{name:10s} {label:24s} {pct:.4f}% in the state, {element:.4f}% of the element: radiation +{100 * extra:.0f}%"
                          f" (natural isotopes +{100 * extra / d['abundance']:.0f}%);  "
                          + ", ".join(f"{k} {fmt(v)}" for k, v in r["required_time_s"].items()))
        band = [r["radiation_added_over_fuel_bremsstrahlung"] for r in rows if r["threshold"] == "n = 3 held in every run"]
        print(f"{'':10s} band of the radiation at that threshold: +{100 * min(band):.0f}% to +{100 * max(band):.0f}%")
        out["ions"][name] = {"radiation_per_ion_over_a_fuel_ion": d["L_Z"] / L_fuel, "rows": rows}
    sens = {f"+{100 * x:.0f}%": required_time(x) for x in (0.02, 0.05, 0.10, 0.20)}
    out["required_time_s_against_added_radiation"] = sens
    print("Required time against added radiation: " + "; ".join(f"{k}: " + ", ".join(fmt(v) for v in t.values()) for k, t in sens.items()))
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"Saved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
