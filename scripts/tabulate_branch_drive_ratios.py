"""Which branch would hold the alpha gradient?  Drive over electron damping for every unstable axial mode.

With a nonlinear ion sink of ratio ``r`` the total irreversible damping of a branch is ``gamma_e (1 + r)``.
If the branches draw on the same alpha gradient, the branch with the highest ratio of alpha drive to its own
damping stays marginal last and clamps the gradient, so a branch can hold an ion : electron ratio of at most

    1 + r_max = [drive / electron damping]_branch / [drive / electron damping]_competitor

(Neon, Council 6; the same statement follows from Astra's point that power diverted before the branch lowers
its ratio).  This script only tabulates the two rates from the single-branch axial eigenmode calculation
(``findings/stage3a_axial_modes.json``, 2% alpha inventory): the resonant alpha drive and the resonant electron
damping of the fastest-growing mode of each harmonic, mirror ratio and length.  It is an inventory, not a
competition model: the modes have different axial and velocity-space footprints, the single-branch model is not
trusted for ``n = 11``, and a branch with no electron damping is limited by something else (collisions).

Usage:  python scripts/tabulate_branch_drive_ratios.py
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CASES = {"mirror_R5_flat": "R5", "mirror_R2_flat": "R2"}
LENGTHS = ("5.0", "10.0")
RESONANT_BRANCH = {"R5": 5, "R2": 7}       # harmonic of the branch with the second-order ion resonance (B5, P7)


def tabulate(modes_file: Path) -> dict:
    data = json.loads(modes_file.read_text(encoding="utf-8"))
    table: dict = {}
    skipped: list = []
    for entry in data["part_b_axial_modes"]:
        tag = CASES.get(entry["case"])
        if tag is None:
            continue
        for length in LENGTHS:
            unstable = [m for m in entry["modes_by_L"].get(length, []) if m["gamma_over_Omp"] > 0.0]
            if not unstable:
                continue
            m = max(unstable, key=lambda x: x["gamma_over_Omp"])
            rr = m["rates_res_over_Omp"]
            if rr["e"] <= 0.0 or rr["alpha"] >= 0.0:       # no electron damping, or the resonant alpha term is not a drive
                skipped.append({"case": f"{tag}-L{length.split('.')[0]}", "harmonic_n": entry["harmonic_n"],
                                "electron_model": entry["electron_model"], "k_perp_rho_p": entry["k_perp_rho_p"],
                                "rate_res_alpha_over_Omp": rr["alpha"], "rate_res_e_over_Omp": rr["e"]})
                continue
            table.setdefault(f"{tag}-L{length.split('.')[0]}", {}).setdefault(str(entry["harmonic_n"]), []).append({
                "electron_model": entry["electron_model"], "k_perp_rho_p": entry["k_perp_rho_p"],
                "gamma_over_Omp": m["gamma_over_Omp"], "drive_over_electron_damping": -rr["alpha"] / rr["e"],
                "electron_irreversible_share": m["electron_irreversible_share"],
                "ion_irreversible_share": m["ion_irreversible_share"]})
    out: dict = {}
    for key, by_n in table.items():
        rows = {}
        for n, lst in by_n.items():
            ratios = [x["drive_over_electron_damping"] for x in lst]
            rows[n] = {"drive_over_electron_damping_min": min(ratios), "drive_over_electron_damping_max": max(ratios),
                       "gamma_over_Omp_max": max(x["gamma_over_Omp"] for x in lst),
                       "ion_irreversible_share_max": max(x["ion_irreversible_share"] for x in lst), "entries": lst}
        n_res = str(RESONANT_BRANCH[key.split("-")[0]])
        rel = None
        if n_res in rows:
            others = [v["drive_over_electron_damping_max"] for n, v in rows.items() if n != n_res]
            if others:
                rel = rows[n_res]["drive_over_electron_damping_max"] / max(others)
        # below 1: on one shared gradient the competitor reaches marginal stability first and the resonant branch is stable
        out[key] = {"resonant_branch_n": int(n_res), "branches": rows, "resonant_over_strongest_competitor": rel}
    return {"cases": out, "skipped": skipped}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--modes", type=Path, default=REPO / "findings" / "stage3a_axial_modes.json")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_branch_drive_ratios.json")
    args = ap.parse_args()
    res = tabulate(args.modes)
    out = res["cases"]
    for key in sorted(out):
        c = out[key]
        print(f"{key} (branch with the second-order ion resonance: n = {c['resonant_branch_n']})")
        for n, v in sorted(c["branches"].items(), key=lambda kv: -kv[1]["drive_over_electron_damping_max"]):
            lo, hi = v["drive_over_electron_damping_min"], v["drive_over_electron_damping_max"]
            rng = f"{hi:9.2e}" if hi / lo < 1.05 else f"{lo:9.2e} - {hi:9.2e}"
            print(f"   n = {n:>2}: drive / electron damping {rng};  growth up to {v['gamma_over_Omp_max']:.1e} Omega_p;"
                  f"  linear ion share up to {v['ion_irreversible_share_max']:.1e}")
        rel = c["resonant_over_strongest_competitor"]
        print("   resonant branch over the strongest competitor (1 + r it could hold on one shared gradient; below 1 it is stable): "
              + (f"{rel:.2g}" if rel is not None else "no resonant branch or no competitor in the table"))
    for sk in res["skipped"]:
        print(f"skipped {sk['case']} n = {sk['harmonic_n']} ({sk['electron_model']}, k rho_p = {sk['k_perp_rho_p']:.2f}): "
              f"resonant alpha rate {sk['rate_res_alpha_over_Omp']:+.1e}, electron {sk['rate_res_e_over_Omp']:+.1e} Omega_p")
    args.out.write_text(json.dumps({"metadata": {
        "description": "Alpha drive over electron damping (resonant rates) of the fastest-growing axial mode of each harmonic",
        "source": "findings/stage3a_axial_modes.json (single-branch axial eigenmodes, 2% alpha inventory)",
        "status": "inventory, not a competition model"}, **res}, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
