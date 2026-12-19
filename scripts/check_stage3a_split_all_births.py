"""The split rule tested on every alpha followed, confined ones included (S6a, Council 7 check; Fable).

The first test of the split rule used the ejected alphas only (``predict_stage3a_alpha_channel.py``).  That
selects alphas by a deadline.  This script removes the selection.

Within the diffusion model the energy a wave has received from one alpha is a function of where that alpha
is now.  A pass gives the alpha the kick ``dK = dK_1 + dK_2`` with independent phases, means ``V_j' / 2`` and
variances ``V_j(K)`` (``K`` the perpendicular energy at fixed midplane parallel energy).  Given the whole kick,
wave ``j`` supplied ``V_j' / 2 + f_j (dK - V' / 2)`` of it on average, ``f_j = V_j / V``.  Summed along a path
that is the Ito integral of ``f_j dK`` plus ``(1/2) sum (V_j' - f_j V')``; Ito's formula turns the integral
into ``F_j(K_end) - F_j(K_0) - (1/2) sum f_j' V`` with ``F_j' = f_j``, and ``f_j' V = V_j' - f_j V'``.  The two
corrections cancel:

    E[ energy the alpha took from wave j | its path ] = F_j(K_end) - F_j(K_0) .

So the rule needs neither the time scale of the diffusion nor a choice of which alphas to count, and any
subset defined by the path (ejected before the deadline, still confined) must obey it separately.

For each two-wave run of Parts E and F: the work of the second wave on each alpha (``W2_end`` of the kernel)
next to ``F_2(K_end) - F_2(K_0)``, summed with birth weights over all alphas, the ejected and the confined;
errors from a paired bootstrap over the velocity samples.

Usage:  python scripts/check_stage3a_split_all_births.py
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import alpha_channel as ac  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402

N_GRID = 500


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def wave_pair(first: str, sw: dict) -> tuple[list, list[int]]:
    """The two waves as the kernel applied them (as in ``predict_stage3a_alpha_channel.py``)."""
    b1 = ac.BRANCHES_R5_L10[first]
    c1 = ac.branch_case(first)
    w2 = b1["omega_over_Omp"] * (1.0 + float(sw["domega_rel"]))
    name2 = min(ac.BRANCHES_R5_L10, key=lambda k: abs(ac.BRANCHES_R5_L10[k]["omega_over_Omp"] - w2))
    n2 = int(ac.BRANCHES_R5_L10[name2]["harmonic_n"])
    c2 = ac.alpha_case(f"{name2}-with-{first}", w2, c1.k_perp * float(sw["k_rel"]), c1.L,
                       c1.sigma_z * float(sw.get("sigma_rel", 1.0)), n2)
    return [c1, c2], [int(b1["harmonic_n"]), n2]


def state_function_work(d: dict, R: float) -> np.ndarray:
    """``F_2(K_end) - F_2(K_0)`` per alpha [J]: the energy it took from the second wave, by the rule."""
    E0 = [float(d["E0"]), float(d["E0_2"])]
    cases, harm = wave_pair(str(d["branch"]), d["second_wave"])
    uniq, first, inv = np.unique(d["i_v"], return_index=True, return_inverse=True)
    K0, Kpar0 = np.asarray(d["K0"], float), np.asarray(d["Kpar0"], float)
    kp0 = K0 - Kpar0
    kpe = np.asarray(d["K_end"], float) - np.asarray(d["Kpar_end"], float)
    pred = np.zeros(len(K0))
    for s in range(len(uniq)):
        m = inv == s
        kl = Kpar0[first[s]]
        g = np.linspace(min(kl / (R - 1.0), kpe[m].min()), max(kpe[m].max(), kp0[first[s]]) * 1.001, N_GRID)
        v = [ac.unit_kick_variance(c, n, g, kl) for c, n in zip(cases, harm)]
        p2, tot = E0[1] ** 2 * v[1], E0[0] ** 2 * v[0] + E0[1] ** 2 * v[1]
        f2 = np.where(tot > 0.0, p2 / np.where(tot > 0.0, tot, 1.0), 0.5)
        F2 = np.concatenate(([0.0], np.cumsum(0.5 * (f2[1:] + f2[:-1]) * np.diff(g))))
        pred[m] = np.interp(kpe[m], g, F2) - np.interp(kp0[m], g, F2)
    return pred


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--raw-dir", type=Path, default=REPO / "findings_raw" / "stage3a_alpha_channel_raw")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_split_all_births.json")
    args = ap.parse_args()

    lower_priority("idle")
    an = _load("analyse_s6a", "analyse_stage3a_alpha_channel.py")
    R = ac.MIRROR_RATIO_R5
    out: dict = {"metadata": {
        "description": "Energy given to the second wave by every alpha followed, next to the split rule read as a "
                       "function of where the alpha is now; units of the birth energy of all alphas in the run",
        "limits": ["first-order kick variances, independent phases from pass to pass",
                   "alphas with pitch below 0.2 are not in the runs"]}, "members": {}}
    for f in sorted(args.raw_dir.glob("E_*.npz")) + sorted(args.raw_dir.glob("F_*.npz")):
        d = an.load_result(f)
        if float(d.get("E0_2", 0.0)) <= 0.0:
            continue
        t0 = time.time()
        pred = state_function_work(d, R)
        uniq, inv = np.unique(d["i_v"], return_inverse=True)
        K0, Kend, W2 = (np.asarray(d[k], float) for k in ("K0", "K_end", "W2_end"))
        lost = np.asarray(d["lost"]) >= 0
        w = an.birth_weights(d["K0"], d["pitch0"], an.KIND_HEADLINE, ac.ALPHA_SAMPLING_T_EV)
        den = float(np.sum(w * K0))
        pick = np.random.default_rng(7).integers(0, len(uniq), size=(400, len(uniq)))

        def se(x: np.ndarray) -> float:
            return float(np.std(x[pick].sum(axis=1), ddof=1)) / den

        row = {}
        for name, sel in (("all", np.ones(len(K0), bool)), ("ejected", lost), ("confined", ~lost)):
            mc = np.bincount(inv, weights=np.where(sel, -w * W2, 0.0), minlength=len(uniq))
            pr = np.bincount(inv, weights=np.where(sel, -w * pred, 0.0), minlength=len(uniq))
            dk = np.bincount(inv, weights=np.where(sel, -w * (Kend - K0), 0.0), minlength=len(uniq))
            row[name] = {"number_share": float(w[sel].sum() / w.sum()),
                         "given_to_both": float(dk.sum() / den), "given_to_both_se": se(dk),
                         "to_second_wave_run": float(mc.sum() / den), "to_second_wave_run_se": se(mc),
                         "to_second_wave_rule": float(pr.sum() / den),
                         "run_minus_rule": float((mc.sum() - pr.sum()) / den), "run_minus_rule_se": se(mc - pr),
                         "to_first_wave_run": float((dk.sum() - mc.sum()) / den), "to_first_wave_run_se": se(dk - mc),
                         "to_first_wave_rule": float((dk.sum() - pr.sum()) / den)}
        key = f"{d['unit']} {d['label']}"
        out["members"][key] = row
        for name in ("all", "ejected", "confined"):
            r = row[name]
            print(f"{key if name == 'all' else '':<26s} {name:<8s} ({r['number_share']:.2f}): second wave, run "
                  f"{r['to_second_wave_run']:+.3f} +- {r['to_second_wave_run_se']:.3f}, rule {r['to_second_wave_rule']:+.3f}, "
                  f"run - rule {r['run_minus_rule']:+.4f} +- {r['run_minus_rule_se']:.4f};  first wave, run "
                  f"{r['to_first_wave_run']:+.3f}, rule {r['to_first_wave_rule']:+.3f}"
                  + (f"   ({time.time() - t0:.0f} s)" if name == "confined" else ""), flush=True)
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
