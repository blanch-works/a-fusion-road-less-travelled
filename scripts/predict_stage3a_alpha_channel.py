"""Quasilinear prediction for the S6a ejection runs (Parts E, F) and its comparison with the Monte Carlo (Fable).

For every velocity sample of a Part E member the alpha is followed along its diffusion path (midplane
parallel energy fixed, perpendicular energy from birth down to the loss cone at ``K_par / (R - 1)``) with the
model of ``opentrap.alpha_channel``: the kick variance per pass of each wave is the analytic first-order
value (``kick_rms`` squared, non-relativistic as in the particle kernel), the pass rate is ``v_perp / (pi L)``.
Nothing is fitted.  The second wave uses the first wave's axial profile, as in the kernel.

Outputs per member (birth-weighted exactly like ``analyse_stage3a_alpha_channel.time_curves``):

* survival, mean energy change over birth energy and work of the second wave over birth energy against time,
  model next to Monte Carlo;
* the long-time limit of the model (every alpha that can reach the loss cone has left): energy given to each
  wave, i.e. the path integral of each wave's share of the diffusion coefficient.

``--floor`` adds a kick of ``floor * a^2`` [keV rms per pass, ``a`` in units of 1e5 V/m] to the first wave
everywhere: the first-order kick vanishes at the zeros of ``J_n(k rho)`` and of the transit integral, where
only higher-order kicks move an alpha.  The default 0 is the pure first-order model.

Usage:  python scripts/predict_stage3a_alpha_channel.py [--floor 0.0] [--n-cells 320]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import alpha_channel as ac  # noqa: E402

MEV = 1.602176634e-13
KEV = 1.602176634e-16


def _load_analysis():
    spec = importlib.util.spec_from_file_location("analyse_s6a", REPO / "scripts" / "analyse_stage3a_alpha_channel.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sample_tables(K_perp0: np.ndarray, K_par0: np.ndarray, cases: list, harmonics: list[int], mass: float,
                  R: float, n_cells: int, K_top_J: float) -> list[dict]:
    """Per velocity sample: energy grid from the loss cone to the lid and unit kick variances of each wave."""
    out = []
    for kp, kl in zip(K_perp0, K_par0):
        K_lc = kl / (R - 1.0)
        top = max(K_top_J, 2.0 * kp)
        edges = np.linspace(K_lc, top, n_cells + 1)
        var = np.array([ac.unit_kick_variance(c, n, edges, kl) for c, n in zip(cases, harmonics)])
        centres = 0.5 * (edges[:-1] + edges[1:])
        out.append({"edges": edges, "var": var, "K_lc": K_lc, "K_perp0": kp, "K_par0": kl,
                    "nu_b": np.sqrt(2.0 * centres / mass) / (math.pi * cases[0].L)})
    return out


def barrier_counts(K_perp0: np.ndarray, K_par0: np.ndarray, case, harmonic_n: int, mass: float, R: float,
                   n_pts: int = 600) -> np.ndarray:
    """Per velocity sample: zeros of the first-order kick of one wave between the loss cone and the birth energy.

    The kick is ``J_n(k rho)`` times the transit integral; where either changes sign the wave does not move
    the alpha at first order, and a single wave cannot carry it across.
    """
    from scipy.special import jv

    fr = ac.alpha_frequencies(case, harmonic_n)
    out = np.zeros(len(K_perp0), dtype=int)
    for i, (kp, kl) in enumerate(zip(K_perp0, K_par0)):
        K_lc = kl / (R - 1.0)
        if kp <= K_lc:
            continue
        g = np.linspace(K_lc, kp, n_pts)
        vp = np.sqrt(2.0 * np.maximum(g, 1e-30) / mass)
        amp = jv(harmonic_n, case.k_perp * vp / fr["Om_alpha"]) * ac.transit_integral(
            case, harmonic_n, vp, np.full_like(vp, math.sqrt(2.0 * kl / mass)), n_quad=2001)
        out[i] = int(np.count_nonzero(np.sign(amp[1:]) * np.sign(amp[:-1]) < 0))
    return out


def predict_member(tabs: list[dict], E0: list[float], t_grid: np.ndarray, floor_J: float = 0.0) -> dict[str, np.ndarray]:
    """Model curves per velocity sample: survival, dK, work of each wave (rows: samples; energies in J)."""
    n_s, n_t, n_w = len(tabs), len(t_grid), len(E0)
    surv, dK, work = np.ones((n_s, n_t)), np.zeros((n_s, n_t)), np.zeros((n_s, n_w, n_t))
    limit = np.zeros((n_s, n_w))
    for i, tb in enumerate(tabs):
        D = 0.5 * np.array([e * e * v for e, v in zip(E0, tb["var"])])
        D[0] += 0.5 * floor_J ** 2
        if tb["K_perp0"] <= tb["K_lc"]:                       # born in the loss cone: leaves on its first pass
            surv[i, 1:] = 0.0
            continue
        o = ac.ql_evolve(tb["edges"], D, tb["nu_b"], tb["K_perp0"], t_grid, steps_per_interval=20)
        surv[i], dK[i], work[i] = o["survival"], o["dK"], o["work"]
        limit[i] = ac.path_shares(tb["edges"], list(D), tb["K_lc"], tb["K_perp0"])
    return {"survival": surv, "dK": dK, "work": work, "limit": limit}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--raw-dir", type=Path, default=REPO / "findings_raw" / "stage3a_alpha_channel_raw")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_alpha_channel_prediction.json")
    ap.add_argument("--floor", type=float, default=0.0, help="higher-order kick of the first wave, keV rms per pass at a = 1")
    ap.add_argument("--n-cells", type=int, default=320)
    ap.add_argument("--k-top-mev", type=float, default=8.0)
    ap.add_argument("--members", nargs="*", default=None, help="labels to do (default: all members of Parts E, F)")
    args = ap.parse_args()

    an = _load_analysis()
    files = sorted(args.raw_dir.glob("E_*.npz")) + sorted(args.raw_dir.glob("F_*.npz"))
    if not files:
        print("no Part E or F raw files yet")
        return 1
    R = ac.MIRROR_RATIO_R5

    def wave_pair(first: str, sw: dict) -> tuple[list, list[int]]:
        """The two waves as the kernel applies them: the second has its own frequency and wavenumber, on the
        first wave's axial profile unless the run gave it its own width (``sigma_rel``)."""
        b1 = ac.BRANCHES_R5_L10[first]
        c1 = ac.branch_case(first)
        w2 = b1["omega_over_Omp"] * (1.0 + float(sw["domega_rel"]))
        name2 = min(ac.BRANCHES_R5_L10, key=lambda k: abs(ac.BRANCHES_R5_L10[k]["omega_over_Omp"] - w2))
        n2 = int(ac.BRANCHES_R5_L10[name2]["harmonic_n"])
        c2 = ac.alpha_case(f"{name2}-with-{first}", w2, c1.k_perp * float(sw["k_rel"]), c1.L,
                           c1.sigma_z * float(sw.get("sigma_rel", 1.0)), n2)
        return [c1, c2], [int(b1["harmonic_n"]), n2]

    mass = ac.alpha_frequencies(ac.branch_case("n5"), 5)["mass"]

    out: dict = {"metadata": {
        "description": "Quasilinear model of the S6a ejection runs next to the Monte Carlo; nothing fitted",
        "floor_keV_rms_per_pass_at_a1": args.floor, "n_cells": args.n_cells, "K_top_MeV": args.k_top_mev,
        "birth_kind": an.KIND_HEADLINE, "mirror_ratio": R,
        "limits": ["first-order kicks, uncorrelated from pass to pass", "non-relativistic, like the particle kernel",
                   "Part E: the second wave has the first wave's axial profile, like the particle kernel there",
                   "a zero of the first-order kick is a barrier only as sharp as the energy grid",
                   "no collisions"]}, "members": {}}
    cache: dict = {}
    for f in files:
        d = an.load_result(f)
        label = str(d["label"])
        if args.members and label not in args.members:
            continue
        t0 = time.time()
        _, first = np.unique(d["i_v"], return_index=True)
        K0, Kpar0 = np.asarray(d["K0"], float)[first], np.asarray(d["Kpar0"], float)[first]
        key = (str(d["branch"]), json.dumps(d["second_wave"], sort_keys=True), len(first), float(K0.sum()),
               float(Kpar0.sum()))
        if key not in cache:
            cases, harmonics = wave_pair(str(d["branch"]), d["second_wave"])
            cache[key] = (sample_tables(K0 - Kpar0, Kpar0, cases, harmonics, mass, R, args.n_cells,
                                        args.k_top_mev * MEV),
                          barrier_counts(K0 - Kpar0, Kpar0, cases[0], harmonics[0], mass, R))
        tabs, n_bar = cache[key]
        E0 = [float(d["E0"]), float(d.get("E0_2", 0.0))]
        a = E0[0] / float(d["E0_ref"])
        n_t = 40
        t = float(d["t_max"]) * np.arange(n_t + 1) / n_t
        pr = predict_member(tabs, E0, t, floor_J=args.floor * a * a * KEV)
        w_all = an.birth_weights(d["K0"], d["pitch0"], an.KIND_HEADLINE, ac.ALPHA_SAMPLING_T_EV)
        w = np.bincount(np.unique(d["i_v"], return_inverse=True)[1], weights=w_all)      # per velocity sample
        den = float(np.sum(w * K0))
        mc = an.time_curves(d, w_all, n_t=n_t)
        model = {"survival": (w @ pr["survival"] / w.sum()).tolist(),
                 "dK_over_K0": (w @ pr["dK"] / den).tolist(),
                 "W2_over_K0": (-(w @ pr["work"][:, 1, :]) / den).tolist()}
        lim = {"given_over_K0": float(np.sum(w[:, None] * pr["limit"]) / den),
               "wave1_over_K0": float(np.sum(w * pr["limit"][:, 0]) / den),
               "wave2_over_K0": float(np.sum(w * pr["limit"][:, 1]) / den)}
        lim["wave2_share"] = lim["wave2_over_K0"] / lim["given_over_K0"] if lim["given_over_K0"] > 0 else None
        # births the first wave alone can and cannot bring to the loss cone, and what the run did with them
        inv = np.unique(d["i_v"], return_inverse=True)[1]
        lost = np.asarray(d["lost"]) >= 0
        conf = (K0 - Kpar0 > Kpar0 / (R - 1.0))[inv]
        free, barred = conf & (n_bar[inv] == 0), conf & (n_bar[inv] > 0)

        def share(m: np.ndarray, of: np.ndarray) -> float | None:
            return float(w_all[m & of].sum() / w_all[of].sum()) if w_all[of].sum() > 0 else None

        every = np.ones(len(lost), dtype=bool)
        bars = {"share_of_births_without_barrier": share(free, every), "share_of_births_behind_a_barrier": share(barred, every),
                "lost_all": share(lost, every), "lost_of_those_without_barrier": share(lost, free),
                "lost_of_those_behind_a_barrier": share(lost, barred),
                "lost_of_those_behind_one_barrier": share(lost, conf & (n_bar[inv] == 1))}
        dKe = np.asarray(d["K_end"], float) - np.asarray(d["K0"], float)
        den_all = float(np.sum(w_all * d["K0"]))
        energy = {"given_by_lost_over_K0": float(-np.sum((w_all * dKe)[lost]) / den_all),
                  "taken_by_survivors_over_K0": float(np.sum((w_all * dKe)[~lost]) / den_all)}
        # the ejected alphas have finished their path: the split of what they gave, next to the path integral
        # of the model for the same alphas (no transient in either)
        ej_split = None
        if E0[1] > 0.0 and np.any(lost):
            num_mc = np.bincount(inv, weights=np.where(lost, -w_all * np.asarray(d["W2_end"], float), 0.0), minlength=len(K0))
            den_mc = np.bincount(inv, weights=np.where(lost, -w_all * dKe, 0.0), minlength=len(K0))
            w_lost = np.bincount(inv, weights=np.where(lost, w_all, 0.0), minlength=len(K0))
            num_md, den_md = w_lost * pr["limit"][:, 1], w_lost * pr["limit"].sum(axis=1)
            rng = np.random.default_rng(12345)
            pick = rng.integers(0, len(K0), size=(400, len(K0)))
            boot = num_mc[pick].sum(axis=1) / den_mc[pick].sum(axis=1)
            ej_split = {"second_wave_share_monte_carlo": float(num_mc.sum() / den_mc.sum()),
                        "second_wave_share_monte_carlo_se": float(np.std(boot, ddof=1)),
                        "second_wave_share_model_path": float(num_md.sum() / den_md.sum()),
                        "given_over_path_energy": float(den_mc.sum() / den_md.sum())}
        out["members"][f"{d['unit']} {label}"] = {
            "a": a, "a2": float(d.get("a2", 0.0)), "t_max_ms": 1e3 * float(d["t_max"]), "t_ms": (1e3 * t).tolist(),
            "model": model, "monte_carlo": {k: mc[k] for k in ("survival", "dK_over_K0", "W2_over_K0")},
            "model_long_time_limit": lim, "first_wave_barriers": bars, "energy_at_end": energy,
            "ejected_alphas_split": ej_split}
        row = out["members"][f"{d['unit']} {label}"]
        print(f"\n{d['unit']} {label}: a = {a:g}, a2 = {row['a2']:g}   ({time.time() - t0:.0f} s)")
        print("   t [ms]    survival  model | MC      -dK/K0  model | MC      -W2/K0  model | MC")
        for k in (n_t // 8, n_t // 4, n_t // 2, n_t):
            print(f"   {1e3 * t[k]:6.2f}      {model['survival'][k]:6.3f} | {mc['survival'][k]:6.3f}"
                  f"        {-model['dK_over_K0'][k]:6.3f} | {-mc['dK_over_K0'][k]:6.3f}"
                  f"        {-model['W2_over_K0'][k]:6.3f} | {-mc['W2_over_K0'][k]:6.3f}")
        print(f"   long-time limit of the model: given {lim['given_over_K0']:.3f} of the birth energy, "
              f"second wave's share {lim['wave2_share']:.3f}" if lim["wave2_share"] is not None else "")
        w2_mc = mc["W2_over_K0"][n_t] / mc["dK_over_K0"][n_t] if mc["dK_over_K0"][n_t] != 0 else float("nan")
        w2_md = model["W2_over_K0"][n_t] / model["dK_over_K0"][n_t] if model["dK_over_K0"][n_t] != 0 else float("nan")
        row["second_wave_share_at_end"] = {"model": w2_md, "monte_carlo": w2_mc}
        print(f"   second wave's share of the net work at the end: model {w2_md:.3f} | MC {w2_mc:.3f};  given by the lost "
              f"{energy['given_by_lost_over_K0']:.3f}, taken by the survivors {energy['taken_by_survivors_over_K0']:.3f} of the birth energy")
        if ej_split:
            print(f"   ejected alphas only: second wave's share of what they gave, MC {ej_split['second_wave_share_monte_carlo']:.3f} "
                  f"+- {ej_split['second_wave_share_monte_carlo_se']:.3f} | path integral of the model {ej_split['second_wave_share_model_path']:.3f}; "
                  f"given over path energy {ej_split['given_over_path_energy']:.3f}")
        print(f"   first wave alone: {bars['share_of_births_without_barrier']:.3f} of the births have no zero of its kick "
              f"on the way to the loss cone; lost {bars['lost_of_those_without_barrier']:.3f} of those, "
              f"{bars['lost_of_those_behind_a_barrier']:.3f} of the others")
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
