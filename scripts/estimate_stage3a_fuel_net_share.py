"""Does a wave heat the confined fuel ions, or take energy from them at the loss cone?  (S6a, Fable)

One pass of thermal fuel ions through a wave (many-pass kernel, one crossing), read three ways:

* bulk term.  The kick changes the perpendicular energy at fixed midplane parallel energy with zero mean over
  the phases to lowest order and variance ``2 D(K_perp, K_par)``.  If every pass is independent a Maxwellian
  gains ``<D> / T`` per pass (fluctuation identity).  ``P_bulk = flux F <D> / T`` per unit area, with the
  one-way flux ``2 n v_t / sqrt(2 pi)`` and ``F`` the flux share of the pitch range of the ensemble.
* loss-cone term.  The confined ions end at ``K_perp = K_par / (R - 1)``.  The pass map preserves
  ``dK_perp dK_par``, so the mean kick is ``dD/dK_perp`` and the net heating of the confined ions is

      < dD/dK_perp > = <D> / T  -  boundary ,   boundary = int dK_par rho(K_lc, K_par) D(K_lc, K_par) ,

  with ``rho = exp(-K / T) / (T^2 F)`` the ensemble density (a flux-weighted Maxwellian is uniform in
  ``dK_perp dK_par`` times ``exp(-K / T)``).  An empty loss cone is a rising distribution at the boundary, and
  the wave takes energy from it.  In ``(K, u = K_par / K)`` the boundary is ``u_b = (R - 1) / R`` and

      boundary = u_b < (D / K) 1[u_b - du < u] > / du        (strip estimate, ensemble average)

* direct.  The mean kick of each velocity sample over its 16 phases is the drift itself; its ensemble
  mean over the bulk term is the net share, with the scatter over velocity samples as error.

``net / bulk`` near 1: the wave heats confined ions.  Below 0: with an empty loss cone the wave is driven by
the ions next to the loss cone and pushes them out.  Both readings assume a Maxwellian right up to the loss
cone; collisions and the wave itself shape that edge (work-plan item S3d).

Usage:  python scripts/estimate_stage3a_fuel_net_share.py [--device cuda:0] [--n-v 4096]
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

E_CHARGE = 1.602176634e-19
DENSITY = {"p": 8.5e19, "B11": 1.5e19}
P_RANGE = (0.25, 2.0)
E0_REF = 1.0e5
# branch, species, steps per proton period, amplitude in units of 1e5 V/m
JOBS = (("n13", "p", 560, 15.0), ("n13", "p", 560, 30.0), ("n13", "B11", 280, 20.0), ("n13", "B11", 280, 30.0),
        ("n5", "B11", 140, 3.0), ("n5", "p", 280, 3.0), ("n3", "p", 280, 3.0), ("n3", "B11", 140, 3.0),
        ("n3", "p", 280, 10.0), ("n3", "B11", 140, 10.0), ("n3", "B11", 140, 20.0))
STRIPS = (0.05, 0.1)
# detuning scans: branch, species, steps, amplitude, field multipliers (the wave is not touched)
SCANS = (("n13", "p", 560, 15.0, (0.99, 0.995, 1.0, 1.003, 1.006)),
         ("n13", "B11", 280, 20.0, (0.997, 0.998, 0.999, 1.0, 1.001, 1.002, 1.003)),
         ("n13", "B11", 280, 10.0, (0.9987,)), ("n13", "B11", 280, 5.0, (0.9987,)))


def net_share_from_first_pass(k0: np.ndarray, k1: np.ndarray, i_v: np.ndarray, pitch0: np.ndarray, T_J: float,
                              mirror_ratio: float, p_range: tuple[float, float] = P_RANGE,
                              strips: tuple[float, ...] = STRIPS) -> dict:
    """Bulk term, loss-cone term and direct mean of the first-pass kicks (energies in J, see the module text)."""
    dk = np.asarray(k1, float) - np.asarray(k0, float)
    _, first, inv = np.unique(i_v, return_index=True, return_inverse=True)
    cnt = np.bincount(inv).astype(float)
    D = 0.5 * np.bincount(inv, weights=dk * dk) / cnt                 # per velocity sample
    drift = np.bincount(inv, weights=dk) / cnt
    K = np.asarray(k0, float)[first]
    p = np.asarray(pitch0, float)[first]
    u = p * p / (1.0 + p * p)
    u_b = (mirror_ratio - 1.0) / mirror_ratio
    if abs(p_range[1] ** 2 / (1.0 + p_range[1] ** 2) - u_b) > 1e-9:
        raise ValueError("the ensemble must end at the loss cone (p_max^2 = R - 1)")
    n = len(D)
    bulk = float(D.mean() / T_J)
    out = {"n_velocity_samples": int(n), "rms_kick_J": math.sqrt(2.0 * float(D.mean())), "bulk_J_per_pass": bulk,
           "flux_share_of_pitch_range": u_b - p_range[0] ** 2 / (1.0 + p_range[0] ** 2),
           "mean_kick_J": float(drift.mean()), "mean_kick_se_J": float(drift.std(ddof=1) / math.sqrt(n)),
           "heating_share_pitch_above_1p5": float(D[p > 1.5].sum() / D.sum()),
           "heating_share_pitch_below_1": float(D[p < 1.0].sum() / D.sum()),
           "heating_weighted_K_over_T": float(np.sum(D * K) / D.sum() / T_J), "strips": {}}
    out["net_over_bulk_direct"] = out["mean_kick_J"] / bulk
    out["net_over_bulk_direct_se"] = out["mean_kick_se_J"] / bulk
    for du in strips:
        x = u_b * (D / K) * (u > u_b - du) / du
        out["strips"][f"{du:g}"] = {"n_in_strip": int(np.count_nonzero(u > u_b - du)),
                                    "boundary_J_per_pass": float(x.mean()),
                                    "net_over_bulk": 1.0 - float(x.mean()) / bulk,
                                    "net_over_bulk_se": float(x.std(ddof=1) / math.sqrt(n)) / bulk}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--n-v", type=int, default=4096, help="velocity samples (power of two), 16 phases each")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_fuel_net_share.json")
    args = ap.parse_args()

    import opentrap.multibounce as mb
    from opentrap.alpha_channel import MIRROR_RATIO_R5, branch_case
    from opentrap.runctl import lower_priority

    lower_priority("idle")
    rows = []
    for br, sp, steps, a in JOBS:
        t0 = time.time()
        case = branch_case(br, sp, E0_ref=E0_REF, density=DENSITY[sp])
        r = mb.run_bounce_batch(case, [{"a": a, "n_v": args.n_v, "n_ph": 16, "p_min": P_RANGE[0], "p_max": P_RANGE[1]}],
                                m_cross=1, steps_per_Tp=steps, z_cut_over_sigma=7.0, device=args.device)[0]
        if not np.all(r["n_cross"] >= 1):
            raise RuntimeError(f"{br} {sp}: not every ion finished its pass")
        o = net_share_from_first_pass(r["k_hist"][:, 0], r["k_hist"][:, 1], r["i_v"], r["pitch0"], float(r["T_J"]),
                                      MIRROR_RATIO_R5)
        flux = 2.0 * DENSITY[sp] * case.make_species().v_t / math.sqrt(2.0 * math.pi)
        o.update(branch=br, species=sp, a=a, E0_V_per_m=a * E0_REF, steps_per_Tp=steps,
                 rms_kick_eV=o["rms_kick_J"] / E_CHARGE,
                 P_bulk_W_m2=flux * o["flux_share_of_pitch_range"] * o["bulk_J_per_pass"])
        o["P_net_W_m2_direct"] = o["P_bulk_W_m2"] * o["net_over_bulk_direct"]
        rows.append(o)
        s = o["strips"]["0.1"]
        print(f"{br:>3} {sp:<3} E0 = {a * E0_REF:.1e} V/m: rms kick {o['rms_kick_eV']:8.1f} eV, bulk {o['P_bulk_W_m2']:.3g} W/m2, "
              f"net/bulk direct {o['net_over_bulk_direct']:+.2f} +- {o['net_over_bulk_direct_se']:.2f}, "
              f"strip {s['net_over_bulk']:+.2f} +- {s['net_over_bulk_se']:.2f}; "
              f"heating at pitch > 1.5: {o['heating_share_pitch_above_1p5']:.2f}, < 1: {o['heating_share_pitch_below_1']:.2f}"
              f"   ({time.time() - t0:.0f} s)", flush=True)
    scans = []
    for br, sp, steps, a, fields in SCANS:
        case = branch_case(br, sp, E0_ref=E0_REF, density=DENSITY[sp])
        fr = mb.case_frequencies(case)
        res = mb.run_bounce_batch(case, [{"a": a, "n_v": 1024, "n_ph": 16, "p_min": P_RANGE[0], "p_max": P_RANGE[1],
                                          "b_scale": b} for b in fields], m_cross=1, steps_per_Tp=steps,
                                  z_cut_over_sigma=7.0, device=args.device)
        for b, r in zip(fields, res):
            dk = r["k_hist"][:, 1] - r["k_hist"][:, 0]
            scans.append({"branch": br, "species": sp, "a": a, "field_multiplier": b,
                          "omega_over_Omega_s_midplane": fr["omega"] / (b * fr["Om_s0"]),
                          "rms_kick_eV": float(np.sqrt(np.mean(dk * dk)) / E_CHARGE)})
            print(f"scan {br} {sp} a = {a:g}, field x {b:.4f}: omega / Omega_s = {scans[-1]['omega_over_Omega_s_midplane']:.4f}, "
                  f"rms kick {scans[-1]['rms_kick_eV']:.1f} eV", flush=True)
    args.out.write_text(json.dumps({"detuning_scans": scans, "metadata": {
        "description": "One-pass bulk heating of thermal fuel ions by each wave branch and its net share for confined ions "
                       "with an empty loss cone (mirror ratio 5, L = 10 m, 300 keV)",
        "n_v": args.n_v, "n_ph": 16, "pitch_range": list(P_RANGE), "device": args.device,
        "limits": ["one pass; persistence over many passes is in stage3a_fuel_sink_reading.json",
                   "Maxwellian up to the loss cone: collisions and the wave shape that edge (S3d)",
                   "ions with pitch below 0.25 are not in the ensemble (6% of the flux)"]}, "rows": rows}, indent=1),
        encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
