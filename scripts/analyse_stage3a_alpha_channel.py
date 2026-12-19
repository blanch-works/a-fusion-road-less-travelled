"""Reading of the Stage 3A' S6a alpha-channel campaign (``run_stage3a_alpha_channel.py``).

Reads the raw ``.npz`` files, writes ``findings/stage3a_alpha_channel_reading.json`` and prints compact tables.

* Part A -- footprints: one-pass kicks against the analytic first-order kick ``kick_rms``.
* Part D -- fuel ions in the n13 wave: heating per pass, fluctuation identity.
* Part E -- ejection: share of the alpha birth energy given to the wave(s) before the loss cone takes the
  alpha (or by ``t_max``), against the prediction ``K_perp0 - K_par0 / (R - 1)`` of a pure perpendicular kick;
  survival and energy exchange against time.  Reweighted from the sampling ensemble (``K / T_s ~ Gamma(2)``,
  ``xi^2`` uniform) to isotropic births with a p-B11 spectrum.

Usage:
    python scripts/analyse_stage3a_alpha_channel.py [--raw-dir findings_raw/stage3a_alpha_channel_raw]
        [--out findings/stage3a_alpha_channel_reading.json]
"""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from typing import Any

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RAW = ROOT / "findings_raw" / "stage3a_alpha_channel_raw"
DEFAULT_OUT = ROOT / "findings" / "stage3a_alpha_channel_reading.json"

E_CHARGE = 1.602176634e-19
MEV = 1.0e6 * E_CHARGE
KIND_HEADLINE = "flat_secondary"
KINDS = ("flat_secondary", "delta_2p9", "end_peaked")
KPERP_EDGES_MEV = (0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 20.0)
N_BOOT = 200
BOOT_SEED = 20261207


# ----------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------

def load_result(path: Path | str) -> dict[str, Any]:
    """One stored member (same format as the driver's ``save_result``)."""
    with np.load(Path(path), allow_pickle=False) as z:
        out: dict[str, Any] = json.loads(str(z["meta"][()]))
        for k in z.files:
            if k != "meta":
                out[k] = z[k]
    return out


def weighted_quantile(x: np.ndarray, w: np.ndarray, q: float) -> float:
    """Smallest ``x`` at which the cumulative weight reaches ``q`` of the total (``nan`` if empty)."""
    x = np.asarray(x, dtype=float)
    w = np.asarray(w, dtype=float)
    if x.size == 0 or not np.sum(w) > 0.0:
        return float("nan")
    o = np.argsort(x, kind="stable")
    cw = np.cumsum(w[o])
    i = int(np.searchsorted(cw, q * cw[-1], side="left"))
    return float(x[o][min(i, len(x) - 1)])


def _ratio(num: np.ndarray, den: np.ndarray) -> float:
    d = float(np.sum(den))
    return float(np.sum(num)) / d if d != 0.0 else float("nan")


def cluster_bootstrap_ratio(num: np.ndarray, den: np.ndarray, cluster: np.ndarray, n_boot: int = N_BOOT,
                            seed: int = BOOT_SEED) -> float:
    """Standard error of ``sum(num) / sum(den)`` by resampling whole clusters with replacement."""
    uniq, inv = np.unique(cluster, return_inverse=True)
    n_c = len(uniq)
    if n_c < 2:
        return float("nan")
    cn = np.bincount(inv, weights=num, minlength=n_c)
    cd = np.bincount(inv, weights=den, minlength=n_c)
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n_c, np.full(n_c, 1.0 / n_c), size=n_boot).astype(float)
    dd = counts @ cd
    ok = dd != 0.0
    est = (counts @ cn)[ok] / dd[ok]
    return float(np.std(est, ddof=1)) if est.size > 1 else float("nan")


def clustered_mean(x: np.ndarray, cluster: np.ndarray) -> tuple[float, float]:
    """Mean of ``x`` and its standard error clustered by ``cluster``."""
    x = np.asarray(x, dtype=float)
    m = float(np.mean(x))
    uniq, inv = np.unique(cluster, return_inverse=True)
    n_c = len(uniq)
    if n_c < 2:
        return m, float("nan")
    r = np.bincount(inv, weights=x - m, minlength=n_c)
    return m, math.sqrt(n_c / (n_c - 1.0) * float(r @ r)) / len(x)


# ----------------------------------------------------------------------------------------------
# birth weights
# ----------------------------------------------------------------------------------------------

def birth_spectrum_on(K_MeV: np.ndarray, kind: str) -> np.ndarray:
    """``pb11_birth_spectrum`` [1/MeV] at arbitrary (unsorted) energies.

    ``pb11_birth_spectrum`` normalises its output by a trapezoid rule over the grid it is given, so it is
    evaluated on a fine sorted grid and interpolated (zero outside the grid).
    """
    from opentrap.dist import pb11_birth_spectrum

    K_MeV = np.asarray(K_MeV, dtype=float)
    e_hi = max(20.0, float(np.max(K_MeV)) * 1.01 if K_MeV.size else 20.0)
    grid = np.linspace(0.0, e_hi, 400001)
    g = pb11_birth_spectrum(grid, kind)
    return np.interp(K_MeV, grid, g, left=0.0, right=0.0)


def birth_weights(K0_J: np.ndarray, pitch0: np.ndarray, kind: str, T_s_eV: float) -> np.ndarray:
    """Weights (sum 1) taking the sampling ensemble to isotropic births with the p-B11 spectrum ``kind``.

    Sampler: ``K / T_s ~ Gamma(2)`` (density ``K exp(-K / T_s)``) and ``u = xi^2`` uniform (density ``2 xi`` in
    ``xi``), ``xi = p / sqrt(1 + p^2)``.  Target: ``g(K)`` times uniform in ``xi``.
    """
    K0_J = np.asarray(K0_J, dtype=float)
    p = np.asarray(pitch0, dtype=float)
    T_s = T_s_eV * E_CHARGE
    xi = p / np.sqrt(1.0 + p * p)
    g = birth_spectrum_on(K0_J / MEV, kind)
    x = K0_J / T_s
    w = np.where(g > 0.0, g / (x * np.exp(-x) * xi), 0.0)
    s = float(np.sum(w))
    if not s > 0.0:
        raise ValueError("no sample carries weight for this birth spectrum")
    return w / s


def effective_sample_size(w: np.ndarray) -> float:
    w = np.asarray(w, dtype=float)
    w = w / np.sum(w)
    return float(1.0 / np.sum(w * w))


# ----------------------------------------------------------------------------------------------
# Parts B, C: ejection
# ----------------------------------------------------------------------------------------------

def ejection_summary(d: dict[str, Any], w: np.ndarray, mirror_ratio: float) -> dict[str, Any]:
    """Weighted ejection statistics of one Part B / C member (energies in MeV, times in ms).

    ``d`` holds the per-ion arrays ``K0, Kpar0, K_end, Kpar_end, W2_end, lost, n_cross, n_step, step_cap,
    t_end, m_end, i_v`` (energies in J, time in s) and ``m_cross``.
    """
    w = np.asarray(w, dtype=float)
    K0, Kpar0 = np.asarray(d["K0"], float), np.asarray(d["Kpar0"], float)
    K_end, Kpar_end, W2 = np.asarray(d["K_end"], float), np.asarray(d["Kpar_end"], float), np.asarray(d["W2_end"], float)
    lost = np.asarray(d["lost"])
    m_cross = int(d["m_cross"])
    ej = lost >= 0
    full_t = (~ej) & (np.asarray(d["n_step"]) >= np.asarray(d["step_cap"]))
    out_p = (~ej) & (np.asarray(d["n_cross"]) >= m_cross)
    Kperp0 = K0 - Kpar0
    Rm1 = mirror_ratio - 1.0
    W = float(np.sum(w))
    given_num = w * (K0 - K_end)
    pred_num = w * (Kperp0 - Kpar0 / Rm1)
    den_K0 = w * K0
    gain = w * (K_end - K0)
    w2n = w * W2
    iv = np.asarray(d["i_v"])

    out: dict[str, Any] = {
        "n_ions": int(len(K0)), "n_ejected": int(np.count_nonzero(ej)),
        "frac_ejected": float(np.sum(w[ej]) / W), "frac_survived_full_time": float(np.sum(w[full_t]) / W),
        "frac_out_of_passes": float(np.sum(w[out_p]) / W),
        "mean_K0_MeV": float(np.sum(w * K0) / W / MEV),
        "mean_dK_MeV": float(np.sum(gain) / W / MEV), "mean_W2_MeV": float(np.sum(w2n) / W / MEV),
        "given_all": _ratio(given_num, den_K0), "given_ejected": _ratio(given_num[ej], den_K0[ej]),
        "pred_all": _ratio(pred_num, den_K0), "pred_ejected": _ratio(pred_num[ej], den_K0[ej]),
        "w2_share_all": _ratio(w2n, gain), "w2_share_ejected": _ratio(w2n[ej], gain[ej]),
    }
    if np.sum(w[ej]) > 0.0:
        we = w[ej]
        over = Kpar_end[ej] / Rm1 - (K_end[ej] - Kpar_end[ej])
        out["overshoot_mean_MeV"] = float(np.sum(we * over) / np.sum(we) / MEV)
        out["overshoot_max_MeV"] = float(np.max(over) / MEV)
        out["kpar_drift_rel_mean"] = float(np.sum(we * np.abs(Kpar_end[ej] - Kpar0[ej]) / K0[ej]) / np.sum(we))
        t_ms = np.asarray(d["t_end"], float)[ej] * 1e3
        out["t_eject_median_ms"] = weighted_quantile(t_ms, we, 0.5)
        out["t_eject_mean_ms"] = float(np.sum(we * t_ms) / np.sum(we))
        out["t_eject_p90_ms"] = weighted_quantile(t_ms, we, 0.9)
        out["m_end_median"] = weighted_quantile(np.asarray(d["m_end"], float)[ej], we, 0.5)
    else:
        for k in ("overshoot_mean_MeV", "overshoot_max_MeV", "kpar_drift_rel_mean", "t_eject_median_ms",
                  "t_eject_mean_ms", "t_eject_p90_ms", "m_end_median"):
            out[k] = float("nan")

    bins = []
    kp_mev = Kperp0 / MEV
    for lo, hi in zip(KPERP_EDGES_MEV[:-1], KPERP_EDGES_MEV[1:]):
        m = (kp_mev >= lo) & (kp_mev < hi)
        if not np.any(m):
            continue
        me = m & ej
        bins.append({"Kperp0_lo_MeV": lo, "Kperp0_hi_MeV": hi, "n": int(np.count_nonzero(m)),
                     "weight": float(np.sum(w[m]) / W), "frac_ejected": _ratio(w[me], w[m]),
                     "given_all": _ratio(given_num[m], den_K0[m]), "given_ejected": _ratio(given_num[me], den_K0[me]),
                     "pred_all": _ratio(pred_num[m], den_K0[m]),
                     "w2_share_all": _ratio(w2n[m], gain[m]), "w2_share_ejected": _ratio(w2n[me], gain[me])})
    out["by_Kperp0"] = bins
    out["given_all_se"] = cluster_bootstrap_ratio(given_num, den_K0, iv)
    out["given_ejected_se"] = cluster_bootstrap_ratio(np.where(ej, given_num, 0.0), np.where(ej, den_K0, 0.0), iv)
    out["w2_share_all_se"] = cluster_bootstrap_ratio(w2n, gain, iv)
    return out


def time_curves(d: dict[str, Any], w: np.ndarray, n_t: int = 40) -> dict[str, Any]:
    """Weighted survival and energy exchange on the common time grid ``t_k = t_max k / n_t``.

    ``survival[k]``: weighted fraction not ejected by ``t_k`` (an ejected ion counts from its ``t_end``).
    ``dK_over_K0[k] = sum w (K(t_k) - K0) / sum w K0`` and ``W2_over_K0[k] = sum w W2(t_k) / sum w K0``, with
    ``K(t)``, ``W2(t)`` the values at the last decimated pass whose time ``s_dec dt <= t`` (after an ion stopped
    the decimated arrays repeat its end values, so it keeps them).
    """
    w = np.asarray(w, dtype=float)
    t_max, dt = float(d["t_max"]), float(d["dt"])
    t = t_max * np.arange(n_t + 1) / n_t
    K0 = np.asarray(d["K0"], float)
    ej = np.asarray(d["lost"]) >= 0
    t_end = np.asarray(d["t_end"], float)
    W = float(np.sum(w))
    alive = (~ej)[:, None] | (t_end[:, None] > t[None, :])                       # (ion, k)
    survival = (w @ alive) / W
    times = np.asarray(d["s_dec"], float) * dt                                    # (ion, j), non-decreasing
    idx = np.maximum(np.sum(times[:, :, None] <= t[None, None, :] * (1.0 + 1e-12), axis=1) - 1, 0)   # (ion, k)
    K_t = np.take_along_axis(np.asarray(d["k_dec"], float), idx, axis=1)
    W2_t = np.take_along_axis(np.asarray(d["w2_dec"], float), idx, axis=1)
    den = float(np.sum(w * K0))
    below = np.flatnonzero(survival <= 0.5)
    return {"t_ms": (t * 1e3).tolist(), "survival": survival.tolist(),
            "dK_over_K0": ((w @ (K_t - K0[:, None])) / den).tolist(), "W2_over_K0": ((w @ W2_t) / den).tolist(),
            "median_ejection_time_ms": float(t[below[0]] * 1e3) if below.size else None}


# ----------------------------------------------------------------------------------------------
# Part A: footprints
# ----------------------------------------------------------------------------------------------

def footprint_summary(d: dict[str, Any], case: Any, n: int) -> dict[str, Any]:
    """One-pass kicks per velocity sample (rms over phases) against ``kick_rms`` of the analytic theory."""
    from opentrap.alpha_channel import kick_rms

    dk = np.asarray(d["k1"], float) - np.asarray(d["k0"], float)
    dkpar = np.asarray(d["kpar1"], float) - np.asarray(d["kpar0"], float)
    _, first, inv = np.unique(d["i_v"], return_index=True, return_inverse=True)
    rms = np.sqrt(np.bincount(inv, weights=dk * dk) / np.bincount(inv))
    v_perp = np.asarray(d["v_perp0"], float)[first]
    pitch = np.asarray(d["pitch0"], float)[first]
    E0 = float(d["E0"])
    pred = kick_rms(case, n, v_perp, pitch * v_perp, E0)
    ok = np.isfinite(pred)
    big = ok & (pred > 0.2 * np.median(pred[ok]))
    ratio = rms[big] / pred[big]
    out: dict[str, Any] = {
        "n_velocity_samples": int(len(rms)), "n_ions": int(len(dk)), "E0_V_per_m": E0,
        "ms_ratio_sim_over_pred": float(np.sum(rms[ok] ** 2) / np.sum(pred[ok] ** 2)),
        "n_big": int(np.count_nonzero(big)),
        "ratio_median": float(np.median(ratio)) if ratio.size else float("nan"),
        "ratio_p05": float(np.percentile(ratio, 5)) if ratio.size else float("nan"),
        "ratio_p95": float(np.percentile(ratio, 95)) if ratio.size else float("nan"),
        "rms_dKpar_over_rms_dK": float(np.sqrt(np.mean(dkpar ** 2)) / np.sqrt(np.mean(dk ** 2))),
    }
    kperp0 = (np.asarray(d["k0"], float) - np.asarray(d["kpar0"], float)) / MEV
    kperp_s = np.bincount(inv, weights=kperp0) / np.bincount(inv)
    rows = []
    for lo, hi in zip(KPERP_EDGES_MEV[:-1], KPERP_EDGES_MEV[1:]):
        m = (kperp0 >= lo) & (kperp0 < hi)
        if not np.any(m):
            continue
        ms_ = (kperp_s >= lo) & (kperp_s < hi) & ok
        rows.append({"Kperp0_lo_MeV": lo, "Kperp0_hi_MeV": hi, "n": int(np.count_nonzero(m)),
                     "rms_kick_over_E0_eV_per_V_per_m": float(np.sqrt(np.mean(dk[m] ** 2)) / E_CHARGE / E0),
                     "pred_rms_over_E0_eV_per_V_per_m": (float(np.sqrt(np.mean(pred[ms_] ** 2)) / E_CHARGE / E0)
                                                         if np.any(ms_) else float("nan"))})
    out["by_Kperp0"] = rows
    return out


# ----------------------------------------------------------------------------------------------
# Part D: fuel ions
# ----------------------------------------------------------------------------------------------

def fuel_summary(d: dict[str, Any], T_J: float) -> dict[str, Any]:
    """Heating of thermal fuel ions after pass 1 and after both passes (``k_hist`` columns 0, 1, 2)."""
    k = np.asarray(d["k_hist"], float)
    iv = np.asarray(d["i_v"])
    ok = np.asarray(d["n_cross"]) >= k.shape[1] - 1
    out: dict[str, Any] = {"n_ions": int(len(k)), "n_complete": int(np.count_nonzero(ok)),
                           "a": d.get("a"), "E0_V_per_m": d.get("E0")}
    for name, m in (("pass1", 1), ("both", k.shape[1] - 1)):
        x = (k[ok, m] - k[ok, 0]) / T_J
        mean, se = clustered_mean(x, iv[ok])
        out[name] = {"mean_dK_over_T": mean, "mean_dK_over_T_se": se,
                     "half_ms_dK_over_T2": float(0.5 * np.mean(x * x)),
                     "identity_mean_exp_minus_dK_over_T": float(np.mean(np.exp(-x))),
                     "frac_abs_dK_gt_T": float(np.mean(np.abs(x) > 1.0))}
    return out


# ----------------------------------------------------------------------------------------------
# driver
# ----------------------------------------------------------------------------------------------

def _fmt(v: Any, spec: str = ".4g") -> str:
    return format(v, spec) if isinstance(v, (int, float)) and v is not None and math.isfinite(v) else "-"


def strict_json(o: Any) -> Any:
    if isinstance(o, dict):
        return {str(k): strict_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [strict_json(v) for v in o]
    if isinstance(o, np.ndarray):
        return strict_json(o.tolist())
    if isinstance(o, np.generic):
        o = o.item()
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    return o


def analyse(raw_dir: Path) -> dict[str, Any]:
    from opentrap.alpha_channel import ALPHA_SAMPLING_T_EV, MIRROR_RATIO_R5, branch_case, channelled_fraction_limit

    files = sorted(Path(raw_dir).glob("*.npz"))
    res = [load_result(f) for f in files]
    out: dict[str, Any] = {
        "raw_dir": str(raw_dir), "mirror_ratio": MIRROR_RATIO_R5, "T_sampling_eV": ALPHA_SAMPLING_T_EV,
        "channelled_fraction_limit_isotropic": channelled_fraction_limit(MIRROR_RATIO_R5),
        "headline_kind": KIND_HEADLINE, "A": {}, "D": {}, "E": {},
    }
    for r in res:
        part = r.get("part")
        if part == "A":
            case = branch_case(r["branch"], "alpha", E0_ref=float(r["E0_ref"]))
            out["A"][r["branch"]] = footprint_summary(r, case, int(r["harmonic_n"]))
        elif part in ("E", "F"):                 # F: the two-wave split check, same format (run_stage3a_split_check.py)
            row: dict[str, Any] = {"unit": r["unit"], "label": r["label"], "a": r["a"], "E0_V_per_m": r["E0"],
                                   "branch": r.get("branch"), "second_branch": r.get("second_branch", "n13"),
                                   "second_wave": r.get("second_wave"),
                                   "a2": r.get("a2", 0.0), "E0_2_V_per_m": r.get("E0_2", 0.0),
                                   "m_cross": r["m_cross"], "t_max_ms": 1e3 * float(r["t_max"]),
                                   "steps_per_Tp": r["steps_per_Tp"], "n_ions": int(len(r["K0"])), "by_kind": {}}
            for kind in KINDS:
                try:
                    w = birth_weights(r["K0"], r["pitch0"], kind, ALPHA_SAMPLING_T_EV)
                except ValueError as exc:
                    row["by_kind"][kind] = {"error": str(exc)}
                    continue
                s = ejection_summary(r, w, MIRROR_RATIO_R5)
                s["ess"] = effective_sample_size(w)
                s["time_curves"] = time_curves(r, w)
                row["by_kind"][kind] = s
            out["E"][f"{r['unit']} {r['label']}"] = row
        elif part == "D":
            out["D"].setdefault(r["species"], {})[r["label"]] = fuel_summary(r, float(r["T_J"]))
    return out


def print_tables(out: dict[str, Any]) -> None:
    if out["A"]:
        print("\nPart A footprints: sim / first-order prediction")
        print(f"{'branch':<6} {'ms ratio':>9} {'median':>8} {'p05':>7} {'p95':>7} {'dKpar/dK':>9}")
        for br, s in out["A"].items():
            print(f"{br:<6} {_fmt(s['ms_ratio_sim_over_pred']):>9} {_fmt(s['ratio_median']):>8} {_fmt(s['ratio_p05']):>7} "
                  f"{_fmt(s['ratio_p95']):>7} {_fmt(s['rms_dKpar_over_rms_dK']):>9}")
    if out["E"]:
        print(f"\nParts E, F ejection ({KIND_HEADLINE} births; survival at t_max/4, t_max/2, t_max; energies in MeV per alpha)")
        print(f"{'member':<16} {'t_max ms':>8} {'ESS':>5} {'S(1/4)':>7} {'S(1/2)':>7} {'S(1)':>7} {'given_all':>15} "
              f"{'given_ej':>9} {'pred_ej':>8} {'w2 share':>9} {'<dK>':>8} {'<W2>':>8}")
        for key, row in out["E"].items():
            s = row["by_kind"][KIND_HEADLINE]
            if "error" in s:
                print(f"{key:<16} {s['error']}")
                continue
            sv = s["time_curves"]["survival"]
            n_t = len(sv) - 1
            g = f"{_fmt(s['given_all'], '.3f')}+-{_fmt(s['given_all_se'], '.2g')}"
            print(f"{key:<16} {_fmt(row['t_max_ms'], '.3g'):>8} {_fmt(s['ess'], '.0f'):>5} {_fmt(sv[n_t // 4], '.3f'):>7} "
                  f"{_fmt(sv[n_t // 2], '.3f'):>7} {_fmt(sv[n_t], '.3f'):>7} {g:>15} {_fmt(s['given_ejected'], '.3f'):>9} "
                  f"{_fmt(s['pred_ejected'], '.3f'):>8} {_fmt(s['w2_share_all'], '.3f'):>9} "
                  f"{_fmt(s['mean_dK_MeV'], '.3g'):>8} {_fmt(s['mean_W2_MeV'], '.3g'):>8}")
    if out["D"]:
        print("\nPart D fuel ions (both passes)")
        print(f"{'member':<18} {'<dK>/T':>16} {'<dK^2>/2T^2':>12} {'<e^-dK/T>':>10} {'|dK|>T':>8}")
        for sp, rows in out["D"].items():
            for lb, s in rows.items():
                b = s["both"]
                m = f"{_fmt(b['mean_dK_over_T'], '.3g')}+-{_fmt(b['mean_dK_over_T_se'], '.2g')}"
                print(f"{lb:<18} {m:>16} {_fmt(b['half_ms_dK_over_T2'], '.3g'):>12} "
                      f"{_fmt(b['identity_mean_exp_minus_dK_over_T'], '.4f'):>10} {_fmt(b['frac_abs_dK_gt_T'], '.3f'):>8}")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Reading of the S6a alpha-channel campaign.")
    p.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = p.parse_args(argv)
    raw_dir = Path(args.raw_dir).resolve()
    if not raw_dir.is_dir():
        print(f"no raw dir {raw_dir}", flush=True)
        return 1
    out = analyse(raw_dir)
    from opentrap.runctl import atomic_write_json

    atomic_write_json(Path(args.out).resolve(), strict_json(out))
    print_tables(out)
    print(f"\nWrote {Path(args.out).resolve()}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
