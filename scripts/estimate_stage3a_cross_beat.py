"""Fuel ions in two waves at once: the beat of two branches (S6a, Council 7 check; Fable).

Two waves of different branches act on an ion at second order through their beat, ``omega_a +- omega_b``.
With all branches near harmonics of the alpha frequency, ``omega_n = n Omega_alpha (1 + delta_n)``, the beat
of two odd branches sits at an even multiple of ``Omega_alpha``:

* ``omega_13 - omega_3 = 10 Omega_alpha = 11.002 Omega_B`` (the same coincidence that gives the n = 5 branch its
  boron resonance, ``2 omega_5``): an exact second-order boron resonance inside the wave layer;
* every pair of odd branches beats at an integer multiple of ``1.0069 Omega_p``: a proton resonance where
  the field is 0.8% above the midplane value (the place of the single-wave second-order proton resonance).

Measured here with the many-pass kernel (one pass, thermal ions, 16 phases per velocity sample, the two
waves collinear across the field with a random relative phase): the bulk heating ``flux <D> / T`` with both
waves on against each wave alone, and the work each wave does on the ions.  For a beat at the difference
frequency absorbed by a thermal population the Manley-Rowe relations require the upper wave to lose
``omega_13`` for every ``omega_3`` the lower wave gains: the lower wave receives ``omega_3 / omega_13`` of what
the upper one gives up, the ions the rest.

Usage:  python scripts/estimate_stage3a_cross_beat.py [--device cuda:0]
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

DENSITY = {"p": 8.5e19, "B11": 1.5e19}
P_RANGE = (0.25, 2.0)
E0_REF = 1.0e5
# pair, species, velocity samples, steps per proton period, amplitudes (first, second) in units of 1e5 V/m
JOBS = (("n3", "n13", "B11", 2048, 560, ((8.2, 20.6), (4.1, 20.6), (8.2, 10.3), (2.0, 5.0), (0.5, 1.6))),
        ("n3", "n13", "B11", 1024, 1120, ((8.2, 20.6), (2.0, 5.0))),
        ("n3", "n13", "p", 8192, 560, ((8.2, 20.6), (4.1, 10.3), (2.0, 5.0))),
        ("n3", "n5", "p", 2048, 560, ((8.2, 1.0),)), ("n5", "n13", "p", 2048, 560, ((1.0, 20.6),)),
        ("n5", "n13", "B11", 2048, 560, ((1.0, 20.6),)), ("n3", "n5", "B11", 2048, 560, ((8.2, 1.0),)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_cross_beat.json")
    args = ap.parse_args()

    import opentrap.multibounce as mb
    from opentrap.alpha_channel import BRANCHES_R5_L10 as B, branch_case
    from opentrap.runctl import lower_priority

    lower_priority("idle")
    rows = []
    for first, second, sp, n_v, steps, amps in JOBS:
        t0 = time.time()
        case = branch_case(first, sp, E0_ref=E0_REF, density=DENSITY[sp])
        sw = {"domega_rel": B[second]["omega_over_Omp"] / B[first]["omega_over_Omp"] - 1.0,
              "k_rel": B[second]["k_perp_rho_p"] / B[first]["k_perp_rho_p"],
              "sigma_rel": B[second]["sigma_z"] / B[first]["sigma_z"], "phase": "random"}
        base = {"n_v": n_v, "n_ph": 16, "p_min": P_RANGE[0], "p_max": P_RANGE[1], "seed": 4242}
        members = []
        for a1, a2 in amps:
            members += [{**base, "a": a1, "a2": a2}, {**base, "a": a1, "a2": 0.0}, {**base, "a": 1e-12, "a2": a2}]
        res = mb.run_bounce_batch(case, members, m_cross=1, steps_per_Tp=steps, z_cut_over_sigma=7.0, device=args.device,
                                  second_wave=sw)
        if not all(np.all(r["n_cross"] >= 1) for r in res):
            raise RuntimeError(f"{first}+{second} {sp}: not every ion finished its pass")
        T = float(res[0]["T_J"])
        _, idx, inv = np.unique(res[0]["i_v"], return_index=True, return_inverse=True)
        cnt = np.bincount(inv).astype(float)
        n = len(cnt)
        pitch = np.asarray(res[0]["pitch0"])[idx]
        K0 = np.asarray(res[0]["k_hist"][:, 0])[idx]
        u_lo, u_hi = (p * p / (1.0 + p * p) for p in P_RANGE)
        flux = 2.0 * DENSITY[sp] * case.make_species().v_t / math.sqrt(2.0 * math.pi) * (u_hi - u_lo)

        def per(x: np.ndarray) -> np.ndarray:
            return np.bincount(inv, weights=x) / cnt

        def se(x: np.ndarray) -> float:
            return float(x.std(ddof=1) / math.sqrt(n))

        for i, (a1, a2) in enumerate(amps):
            both, one, two = res[3 * i: 3 * i + 3]
            dk = [r["k_hist"][:, 1] - r["k_hist"][:, 0] for r in (both, one, two)]
            w2 = both["w2_hist"][:, 1] - both["w2_hist"][:, 0]
            D = [0.5 * per(v * v) for v in dk]
            cross = D[0] - D[1] - D[2]
            by2, by1 = per(w2), per(dk[0] - w2)
            X = (a1 * E0_REF) ** 2 * (a2 * E0_REF) ** 2
            row = {"first": first, "second": second, "species": sp, "n_v": n_v, "steps_per_Tp": steps,
                   "E_first_V_per_m": a1 * E0_REF, "E_second_V_per_m": a2 * E0_REF,
                   "bulk_both_W_m2": flux * float(D[0].mean()) / T, "bulk_first_alone_W_m2": flux * float(D[1].mean()) / T,
                   "bulk_second_alone_W_m2": flux * float(D[2].mean()) / T,
                   "cross_bulk_W_m2": flux * float(cross.mean()) / T, "cross_bulk_se_W_m2": flux * se(cross) / T,
                   "cross_coefficient_W_m2_per_V4m4": flux * float(cross.mean()) / T / X,
                   "both_over_sum": float(D[0].mean() / (D[1].mean() + D[2].mean())),
                   "net_both_W_m2": flux * float(per(dk[0]).mean()), "net_both_se_W_m2": flux * se(per(dk[0])),
                   "work_on_ions_by_first_W_m2": flux * float(by1.mean()), "work_on_ions_by_first_se_W_m2": flux * se(by1),
                   "work_on_ions_by_second_W_m2": flux * float(by2.mean()), "work_on_ions_by_second_se_W_m2": flux * se(by2),
                   "first_gains_over_second_gives": float(-by1.mean() / by2.mean()),
                   "frequency_ratio_first_over_second": B[first]["omega_over_Omp"] / B[second]["omega_over_Omp"],
                   "cross_share_pitch_above_1p5": float(cross[pitch > 1.5].sum() / cross.sum()),
                   "cross_share_pitch_below_1": float(cross[pitch < 1.0].sum() / cross.sum()),
                   "cross_weighted_K_over_T": float(np.sum(cross * K0) / cross.sum() / T)}
            rows.append(row)
            print(f"{first}+{second} {sp:<3s} {steps:>4d} steps, E = {a1 * E0_REF:.2g} + {a2 * E0_REF:.3g} V/m: both {row['bulk_both_W_m2']:.3g} W/m2 = "
                  f"{row['both_over_sum']:.2f} x the two alone; cross term {row['cross_bulk_W_m2']:.3g} +- {row['cross_bulk_se_W_m2']:.2g} "
                  f"({row['cross_coefficient_W_m2_per_V4m4']:.3g} per E1^2 E2^2); {first} gains / {second} gives "
                  f"{row['first_gains_over_second_gives']:+.3f} (frequency ratio {row['frequency_ratio_first_over_second']:.3f})", flush=True)
        print(f"   ({time.time() - t0:.0f} s)", flush=True)
    args.out.write_text(json.dumps({"metadata": {
        "description": "One-pass heating of thermal fuel ions by two waves at once against each alone (mirror ratio 5, L = 10 m)",
        "pitch_range": list(P_RANGE), "n_ph": 16, "device": args.device,
        "limits": ["the two waves are collinear across the field; other angles change the Bessel factors of the beat",
                   "one pass of a Maxwellian up to an empty loss cone; net work is noisy where a single wave dominates it",
                   "prescribed waves: no response of the plasma at the beat"]}, "rows": rows}, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
