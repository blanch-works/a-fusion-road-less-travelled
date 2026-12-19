"""A wave at an even alpha harmonic in a plugged cell: who takes its power (retrospective of 2026-12-08; Fable).

Because the alpha gyrofrequency is 0.50345 of the proton one, a wave at the alpha harmonic ``n = 2m`` is 0.69% above
the proton harmonic ``m`` at the midplane, and protons absorb it at first order where the field is 0.69% higher
(0.83 m from the midplane at ``L = 10 m``).  Council 5 found this for the self-excited modes ``n = 6, 8`` of the open
mirror: at ``L = 10 m`` the protons absorb 1.98 and 1.31 times what the alphas drive (2% alphas), electrons
``1e-8`` of it (``findings/stage3a_axial_modes.json``).

Here the alpha term of those two waves is evaluated with the alpha population of a plugged cell
(``scripts/check_stage3a_plugged_drive.py``: plug at 1.13 MV, helium removed blindly in 0.054, 0.27, 2.4 s) and set
against that proton absorption.  The alpha term is local (uniform plasma, ``k_par = 0.3 /m``, the root of the open
mirror); the proton absorption of the axial mode is taken as fixed.  ``n = 5`` and ``n = 13`` are carried as controls.

Output: the alpha work relative to the drive of the open mirror, and the share of a launched wave's power that
reaches the protons.

Usage:  python scripts/check_stage3a_even_harmonic_plugged.py        (about two minutes at idle priority)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

_spec = importlib.util.spec_from_file_location("plugged_drive", REPO / "scripts" / "check_stage3a_plugged_drive.py")
pd = importlib.util.module_from_spec(_spec)
sys.modules["plugged_drive"] = pd
_spec.loader.exec_module(pd)

from opentrap.runctl import lower_priority  # noqa: E402

# (k_perp rho_p, omega / Om_p) of the open-mirror branches: findings/stage3a_axial_modes.json and S1b
SEEDS = {8: (9.504, 4.0285 + 0.0013j), 6: (11.172, 3.0220 + 0.0008j), 13: pd.PUBLISHED[13], 5: pd.PUBLISHED[5]}
# Council 5, axial modes at L = 10 m with 2% alphas: irreversible proton absorption over the alpha drive
PROTONS_OVER_DRIVE_AT_2_PER_CENT = {8: 1.31, 6: 1.98}
PLUG_MV = 1.13
PUMP_TIMES_S = (0.054, 0.27, 2.4)


def population(e_phi_MV: float, tau_ash_s: float | None, inner: str):
    sol = pd.plugged_falpha(e_phi_MV, tau_ash_s=tau_ash_s, inner=inner)
    frac = pd.S_ALPHA * sol["tau_res_s"] / (pd.N_P + pd.N_B)
    em, Om_p, rho_p = pd.dispersion(pd.to_grid(sol), frac)
    return sol, frac, em, Om_p, rho_p


def open_mirror_roots(harmonics=tuple(SEEDS)) -> dict:
    """The open-mirror roots and the alpha drive there (work per unit wave energy; negative: the alphas drive)."""
    _, frac, em, Om_p, rho_p = population(0.0, None, "absorbing")
    out = {}
    for n in harmonics:
        k0, w0 = SEEDS[n]
        best = None
        for kk in k0 * (1 + np.array([0.0, -0.02, 0.02, -0.04, 0.04])):
            try:
                r = em.solve_root(complex(w0.real, max(w0.imag, 1e-4)) * Om_p, kk / rho_p, pd.K_PAR)
            except Exception:                                   # noqa: BLE001  (a failed Muller step is "not found")
                continue
            w = complex(r.omega) / Om_p
            if r.converged and abs(w.real - w0.real) < 0.03 and (best is None or w.imag > best[1].imag):
                best = (float(kk), w)
        if best is None:
            raise RuntimeError(f"no root found for n = {n}")
        work = pd.alpha_power(em, Om_p, rho_p, best[0], best[1].real)
        out[n] = {"k_perp_rho_p": best[0], "omega_re_over_Omp": best[1].real, "gamma_over_Omp": best[1].imag,
                  "alpha_fraction": frac, "alpha_work": work["alpha"], "electron_work": work.get("e")}
    return out


def plugged_case(roots: dict, tau_ash_s: float, e_phi_MV: float = PLUG_MV) -> dict:
    sol, frac, em, Om_p, rho_p = population(e_phi_MV, tau_ash_s, "closed")
    row = {"pump_time_s": tau_ash_s, "e_phi_c_MV": e_phi_MV, "alphas_and_helium_over_fuel_ions": frac,
           "share_above_1MeV": sol["share_above_1MeV"], "modes": {}}
    for n, r in roots.items():
        a = pd.alpha_power(em, Om_p, rho_p, r["k_perp_rho_p"], r["omega_re_over_Omp"])["alpha"]
        m = {"alpha_work": a, "over_open_mirror_drive": a / abs(r["alpha_work"])}
        if n in PROTONS_OVER_DRIVE_AT_2_PER_CENT:
            p_abs = PROTONS_OVER_DRIVE_AT_2_PER_CENT[n] * abs(r["alpha_work"]) * 0.02 / r["alpha_fraction"]
            m["proton_absorption_of_the_axial_mode"] = p_abs
            m["share_of_the_wave_power_to_protons"] = p_abs / (p_abs + a) if a > 0.0 else None
        row["modes"][str(n)] = m
    return row


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_even_harmonic_plugged.json")
    args = ap.parse_args()
    lower_priority("idle")
    roots = open_mirror_roots()
    print("Open mirror (alphas %.2f%% of the fuel ions):" % (100 * roots[8]["alpha_fraction"]))
    for n, r in roots.items():
        print(f"  n = {n:2d}: k rho_p {r['k_perp_rho_p']:.3f}, omega {r['omega_re_over_Omp']:.5f}, growth {r['gamma_over_Omp']:+.2e}, alpha work {r['alpha_work']:+.3g}")
    rows = []
    for tau in PUMP_TIMES_S:
        row = plugged_case(roots, tau)
        rows.append(row)
        print(f"Behind {PLUG_MV} MV, helium out in {tau:g} s ({100 * row['alphas_and_helium_over_fuel_ions']:.2f}% of the fuel ions):")
        for n, m in row["modes"].items():
            tail = ""
            if "share_of_the_wave_power_to_protons" in m and m["share_of_the_wave_power_to_protons"] is not None:
                tail = f";  protons get {100 * m['share_of_the_wave_power_to_protons']:.0f}% of the wave's power"
            print(f"  n = {n:>2s}: alpha work {m['over_open_mirror_drive']:+7.2f} of the open-mirror drive" + tail)
    out = {"metadata": {"script": "scripts/check_stage3a_even_harmonic_plugged.py", "plug_MV": PLUG_MV,
                        "protons_over_drive_at_2_per_cent_L10m": PROTONS_OVER_DRIVE_AT_2_PER_CENT,
                        "status": "PRELIMINARY: local alpha term at the open-mirror root; proton absorption of the axial mode taken as fixed; blind pump"},
           "open_mirror": {str(n): r for n, r in roots.items()}, "plugged": rows}
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    print(f"Saved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
