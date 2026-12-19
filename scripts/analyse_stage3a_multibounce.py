"""Reading of the S3b many-pass results for Gate G6b (Fable).  No simulation: arithmetic on the raw files
of ``scripts/run_stage3a_multibounce.py`` and on ``findings/stage3a_testparticle_reading.json`` (seconds).

1. Persistence.  ``D_m = <(K_m - K_0)^2> / (m <(K_1 - K_0)^2>)`` is 1 if the single-pass kicks are
   independent.  The heating rate that survives is the late slope of the spread,
   ``D_late = [Var(M) - Var(M/2)] / ((M/2) Var_1)``: by the fluctuation identity the mean energy gain per
   pass is that slope over ``2 T``.  ``D_late`` is 0 if the energy change stays bounded.  Standard errors
   come from the scatter over velocity samples.

2. Power throughput with persistence.  The S3 single-pass coefficients give ``P_ion = c_ion a^4`` and
   ``P_e = c_e a^2``.  With many passes the ion sink is ``D_late(a) c_ion a^4``; the amplitude follows
   from ``c_e a^2 + D_late(a) c_ion a^4 = P_ch`` and the ion : electron ratio is ``D_late c_ion a^2 / c_e``.
   ``D_late(a)`` is interpolated linearly in ``log a`` between the measured amplitudes and held constant
   outside them.  For the gate arithmetic it is capped at 1 (values above 1 are within two standard errors
   of 1 and are not credited); the uncapped figure is stored alongside.

3. Resonance width: single-pass kick variance against the field offset (equivalently the frequency offset
   ``delta = 2 omega / (j Omega_s0) - 1`` of the mode from the half harmonic at the midplane).  ``delta`` splits
   into the offset of the mode from the alpha harmonic, ``omega / (n Omega_alpha) - 1``, and a part fixed by
   nuclear masses, ``2 n Omega_alpha / (j Omega_s) - 1``.

4. Collision control (``findings/stage3a_multibounce_collisions.json``), copied into the reading.

5. Two waves sharing the power (``findings/stage3a_multibounce_twomode.json``).  ``N`` waves of equal
   amplitude within the resonance width give ``g = 2 - 1/N`` times the single-wave ion heating at the same
   total power (measured for ``N = 2``).  The throughput is repeated with the measured ``g_2`` and, labelled
   as an extrapolation, with ``g = 2``: ``c_e A^2 + g c_ion A^4 = P_ch``, ratio ``g c_ion A^2 / c_e``
   (full persistence, as with collisions; ``c_ion`` of the confined ions, item 6).

6. Confined ions only.  S3 filled the loss cone.  The many-pass ensemble covers the pitch range
   ``p_min <= p = v_par / v_perp <= p_max`` at the midplane, a share ``F = u(p_max) - u(p_min)``,
   ``u = p^2 / (1 + p^2)``, of the one-way flux, so the first-pass kicks give the heating coefficient by
   pitch class with the same conversion as S3: ``c_ion(class) = (P_ion / <dK>)_S3 F <dK_1^2 1[class]> / (2 T a^4)``.
   Confined means ``p <= sqrt(R - 1)`` (``R = 5`` for the boron branch, ``R = 2`` for the proton branch).
   That coefficient is the *bulk* term ``(1/T) int_C f_M D``.  The kick changes ``K_perp`` at fixed ``K_par``,
   so a class bounded by the loss cone at ``K_perp = K_par / (R - 1)`` has a boundary term as well: the net
   heating of the class is ``int_C f_M dD/dK_perp = bulk - [f_M D]_boundary`` (Neon, Council 6; an empty loss
   cone is a positive slope of the distribution, from which the wave takes energy).  It is measured directly:
   the mean first-pass kick of each velocity sample over its phases is the drift, and the ratio of the class
   mean to half the class variance is the net share (1 for a class without a boundary).  The gate arithmetic
   uses the bulk coefficient times that ratio, capped at 1.

7. Concentration of the heating and an estimate of tail flattening.  Per velocity sample the first-pass
   kick variance, scaled to the operating amplitude, over the half-bounce time is the wave-driven energy
   diffusion ``D_w = <dK^2> / tau`` [T^2/s].  Collisions diffuse the energy at ``D_c = 4 K^2 nu_par``
   (NRL Plasma Formulary, ``nu_par = sum_b (psi(x_b) / x_b) nu_0``, field protons and boron, ``lnLambda = 20``).
   Where ``D_w`` is not small against ``D_c`` the distribution flattens along the diffusion path and the
   local heating falls by about ``D_c / (D_c + D_w)``; the heating-weighted mean of that factor is stored
   as an estimate (not a calculation) of the loss of ion heating at full power.

Usage:  python scripts/analyse_stage3a_multibounce.py
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from opentrap.multibounce import MEMBER_DEFAULTS
from opentrap.multibounce import persistence_statistics as persistence
from opentrap.species import EPS0, ev_to_joule, make_species

REPO = Path(__file__).resolve().parents[1]


def load_npz(path: Path) -> dict:
    with np.load(path, allow_pickle=False) as z:
        out = json.loads(str(z["meta"][()]))
        for k in z.files:
            if k != "meta":
                out[k] = z[k]
    return out


def merged_main(raw: Path, case: str, frac: str) -> dict | None:
    parts = [load_npz(p) for p in sorted(raw.glob(f"{case}__main?__a={frac.replace('/', '_')}.npz"))]
    if not parts:
        return None
    out = dict(parts[0])
    for k, v in parts[0].items():
        if isinstance(v, np.ndarray):
            out[k] = np.concatenate([p[k] for p in parts], axis=0)
    return out


def interp_log(a: float, xs: list[float], ys: list[float]) -> float:
    if a <= xs[0]:
        return ys[0]
    if a >= xs[-1]:
        return ys[-1]
    i = int(np.searchsorted(xs, a)) - 1
    t = (math.log(a) - math.log(xs[i])) / (math.log(xs[i + 1]) - math.log(xs[i]))
    return ys[i] + t * (ys[i + 1] - ys[i])


def crossing(xs: list[float], ys: list[float], level: float) -> float | None:
    """Largest amplitude below which the curve is under ``level`` (log-linear interpolation)."""
    for i in range(len(xs) - 1, 0, -1):
        if ys[i] >= level > ys[i - 1]:
            t = (level - ys[i - 1]) / (ys[i] - ys[i - 1])
            return math.exp(math.log(xs[i - 1]) + t * (math.log(xs[i]) - math.log(xs[i - 1])))
    return None


MIRROR_RATIO = {"B5": 5.0, "P7": 2.0}     # mirror ratio of the linear case each branch belongs to
MERIT_WEIGHT = {"B5": 0.54, "P7": 1.0}    # M_wave = f_p + 0.54 f_B - 4.8 f_e (records/COUNCIL_LEDGER.md, Gate G6)
MERIT_MARK = 0.35                         # pass mark for a branch, ratified at Council 6
P_RANGE = (float(MEMBER_DEFAULTS["p_min"]), float(MEMBER_DEFAULTS["p_max"]))   # pitch range of the campaign ensemble


def confined_coefficient(r: dict, a: float, conv: float, p_lc: float) -> dict:
    """Heating coefficients ``c_ion`` [W/m^2 per a^4] from the first-pass kicks, by pitch class.

    The average runs over every ion launched, so all of them must have recorded their first pass
    (``coverage`` is returned and must be 1), and the pitch range must be the one the flux share assumes.
    """
    base = r["twin"] == 0
    ok = (r["n_cross"] >= 1) & base
    coverage = float(np.count_nonzero(ok) / np.count_nonzero(base))
    if coverage < 1.0:
        raise ValueError(f"first pass recorded for only {coverage:.4f} of the ions: the coefficient would be conditional")
    if r["pitch0"][base].min() < P_RANGE[0] * (1 - 1e-9) or r["pitch0"][base].max() > P_RANGE[1] * (1 + 1e-9):
        raise ValueError("ensemble pitch range differs from the range the flux share assumes")
    d1 = (r["k_hist"][ok, 1] - r["k_hist"][ok, 0]) / r["T_J"]
    pitch, iv = r["pitch0"][ok], r["i_v"][ok]
    u = lambda p_: p_ * p_ / (1.0 + p_ * p_)
    F = u(P_RANGE[1]) - u(P_RANGE[0])
    _, inv = np.unique(iv, return_inverse=True)
    cnt = np.bincount(inv).astype(float)
    out = {"flux_share_of_pitch_range": F, "p_loss_cone": p_lc, "a": a, "coverage": coverage}
    for name, mask in (("pitch_range", np.ones(len(d1), dtype=bool)), ("confined", pitch <= p_lc)):
        per = np.bincount(inv, weights=d1 * d1 * mask) / cnt          # one value per velocity sample
        scale = conv * F / (2.0 * a ** 4)
        out[name] = {"c_ion_W_m2": scale * float(per.mean()), "se": scale * float(per.std(ddof=1) / math.sqrt(len(per))),
                     "flux_share": F * float(np.mean(mask))}
    return out


def net_share(r: dict, p_lo: float, p_hi: float) -> dict:
    """Mean first-pass kick of a pitch class over half its kick variance (net heating over the bulk term).

    Per velocity sample the mean over the phases is free of the first-order kick (the phase lattice integrates
    the resonant harmonic exactly), so the ratio is a property of the sampled velocities; the error is from them.
    """
    ok = (r["n_cross"] >= 1) & (r["twin"] == 0)
    d1 = (r["k_hist"][ok, 1] - r["k_hist"][ok, 0]) / r["T_J"]
    _, first, inv = np.unique(r["i_v"][ok], return_index=True, return_inverse=True)
    cnt = np.bincount(inv).astype(float)
    mean, var = np.bincount(inv, weights=d1) / cnt, np.bincount(inv, weights=d1 * d1) / cnt
    pitch = r["pitch0"][ok][first]
    sel = (pitch >= p_lo) & (pitch <= p_hi)
    if not np.any(sel) or var[sel].sum() <= 0.0:
        return {"n_velocity_samples": int(np.count_nonzero(sel)), "ratio": float("nan"), "se": float("nan")}
    w = sel.astype(float)
    half = 0.5 * float(np.mean(var * w))
    ratio = float(np.mean(mean * w)) / half
    resid = (mean - ratio * 0.5 * var) * w
    return {"n_velocity_samples": int(np.count_nonzero(sel)), "ratio": ratio,
            "se": float(resid.std(ddof=1) / math.sqrt(len(resid)) / half)}


def nu_parallel(species: str, K_over_T: np.ndarray, T_eV: float = 3.0e5, ln_lambda: float = 20.0) -> np.ndarray:
    """NRL energy-diffusion rate ``nu_par`` [1/s] of a test ion of energy ``K`` on thermal protons and boron."""
    sp = make_species(species, 1e19, T_eV=T_eV, mass_mode="real")
    T_J = ev_to_joule(T_eV)
    v = np.sqrt(2.0 * np.asarray(K_over_T, dtype=float) * T_J / sp.mass)
    nu = np.zeros_like(v)
    for name, dens in (("p", 8.5e19), ("B11", 1.5e19)):
        fb = make_species(name, dens, T_eV=T_eV, mass_mode="real")
        x = fb.mass * v * v / (2.0 * T_J)
        psi = np.array([math.erf(math.sqrt(xi)) - 2.0 / math.sqrt(math.pi) * math.sqrt(xi) * math.exp(-xi) for xi in x])
        nu0 = dens * sp.charge ** 2 * fb.charge ** 2 * ln_lambda / (4.0 * math.pi * EPS0 ** 2 * sp.mass ** 2 * v ** 3)
        nu += psi / x * nu0
    return nu


def concentration(r: dict, a_run: float, a_op: float, species: str) -> dict:
    """Where the first-pass heating goes, and wave against collisional energy diffusion at amplitude ``a_op``."""
    ok = (r["n_cross"] >= 1) & (r["twin"] == 0)
    T, m, L = r["T_J"], r["mass"], r["L"]
    d1 = (r["k_hist"][ok, 1] - r["k_hist"][ok, 0]) / T
    ids, first, inv = np.unique(r["i_v"][ok], return_index=True, return_inverse=True)
    var = np.bincount(inv, weights=d1 * d1) / np.bincount(inv)
    vperp, pitch = r["v_perp0"][ok][first], r["pitch0"][ok][first]
    K = 0.5 * m * vperp ** 2 * (1.0 + pitch ** 2) / T
    d_wave = var * (a_op / a_run) ** 4 / (math.pi * L / vperp)             # T^2 / s
    d_coll = 4.0 * K * K * nu_parallel(species, K)
    order = np.argsort(var)[::-1]
    cum = np.cumsum(var[order]) / var.sum()
    top = order[: int(np.searchsorted(cum, 0.5)) + 1]
    keep = d_coll / (d_coll + d_wave)
    return {"a_operating": a_op, "flux_share_for_half_of_heating": len(top) / len(ids),
            "flux_share_for_90_percent": (int(np.searchsorted(cum, 0.9)) + 1) / len(ids),
            "top_class_K_over_T": [float(K[top].min()), float(np.median(K[top])), float(K[top].max())],
            "top_class_wave_diffusion_T2_per_s": float(d_wave[top].mean()),
            "top_class_collisional_diffusion_T2_per_s": float(d_coll[top].mean()),
            "heating_kept_estimate": float(np.sum(var * keep) / np.sum(var))}


def class_gain_after(r: dict, p_lo: float, p_hi: float, crossings: tuple[int, ...] = (10, 20, 40, 80)) -> list[dict]:
    """Mean energy gain of a pitch class after ``m`` crossings against half its variance (units of ``T``)."""
    ok = (r["n_cross"] >= max(crossings)) & (r["twin"] == 0) & (r["pitch0"] >= p_lo) & (r["pitch0"] <= p_hi)
    k = r["k_hist"][ok] / r["T_J"]
    _, inv = np.unique(r["i_v"][ok], return_inverse=True)
    cnt = np.bincount(inv).astype(float)
    out = []
    for m in crossings:
        d = k[:, m] - k[:, 0]
        by_sample = np.bincount(inv, weights=d) / cnt
        half = 0.5 * float(np.mean(d * d))
        out.append({"crossings": m, "mean": float(d.mean()), "se": float(by_sample.std(ddof=1) / math.sqrt(len(by_sample))),
                    "half_variance": half, "ratio": float(d.mean()) / half})
    return out


def merit(ratio: float, weight: float) -> float:
    """Merit of a branch whose power goes to one ion species and electrons in the ratio ``ratio`` : 1."""
    return (weight * ratio - 4.8) / (1.0 + ratio)


def ratio_for_merit(m: float, weight: float) -> float:
    """Ion : electron ratio at which ``merit`` equals ``m`` (27 for boron and 8 for protons at 0.35)."""
    return (4.8 + m) / (weight - m)


def ratio_at(p_ch: float, c_ion: float, c_e: float) -> tuple[float, float]:
    """Amplitude and ion : electron ratio from ``c_e a^2 + c_ion a^4 = P_ch`` (stable for small ``c_ion``)."""
    x = 2.0 * p_ch / (c_e + math.sqrt(c_e ** 2 + 4.0 * c_ion * p_ch))
    return math.sqrt(x), c_ion * x / c_e


def solve_amplitude(p_ch: float, c_e: float, c_ion: float, xs: list[float], ds: list[float]) -> tuple[float, int]:
    """Lowest root of ``c_e a^2 + D(a) c_ion a^4 = P_ch`` on ``1e-4 <= a <= 10`` and the number of roots found.

    ``D(a)`` is the log-linear interpolation of the measured persistence.  The excess is scanned on a fine
    grid so that a falling ``D`` cannot hide a second root; the lowest one is the state reached from small
    amplitude.  Raises if there is no root in the range.
    """
    def excess(a: float) -> float:
        return c_e * a * a + interp_log(a, xs, ds) * c_ion * a ** 4 - p_ch

    grid = np.geomspace(1e-4, 10.0, 4001)
    val = np.array([excess(float(a)) for a in grid])
    flips = np.flatnonzero((val[:-1] < 0.0) & (val[1:] >= 0.0))
    n_roots = int(np.count_nonzero(np.sign(val[:-1]) != np.sign(val[1:])))
    if len(flips) == 0:
        raise ValueError("no steady amplitude between 1e-4 and 10 for this power")
    lo, hi = float(grid[flips[0]]), float(grid[flips[0] + 1])
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if excess(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    a = math.sqrt(lo * hi)
    assert abs(excess(a)) <= 1e-9 * p_ch
    return a, n_roots


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=REPO / "findings" / "stage3a_multibounce.json")
    ap.add_argument("--raw", type=Path, default=REPO / "findings_raw" / "stage3a_multibounce_raw")
    ap.add_argument("--reading", type=Path, default=REPO / "findings" / "stage3a_testparticle_reading.json")
    ap.add_argument("--collisions", type=Path, default=REPO / "findings" / "stage3a_multibounce_collisions.json")
    ap.add_argument("--twomode", type=Path, default=REPO / "findings" / "stage3a_multibounce_twomode.json")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_multibounce_reading.json")
    args = ap.parse_args()
    res = json.loads(args.results.read_text(encoding="utf-8"))
    s3 = json.loads(args.reading.read_text(encoding="utf-8"))
    cfg = res["config"]
    p_fus = s3["metadata"]["fusion_power_density_W_m3"]
    out: dict = {"metadata": {"description": "Reading of the S3b many-pass results: persistence of the single-pass heating, "
                                             "power throughput with persistence, resonance width",
                              "m_cross": cfg["m_cross"], "inputs": [str(args.results.name), str(args.reading.name)],
                              "complete": res.get("complete")}, "cases": {}}
    ctrl_z: list[float] = []        # control after the review fixes minus campaign, same velocity samples, in standard errors
    for case in cfg["cases"]:
        cd = res["cases"][case]
        c3 = s3["cases"][case]
        ks1 = c3["phase_memory_estimate"]["K_s_per_a2"]
        c_ion, c_e = c3["c_ion_W_m2"], c3["c_e_W_m2"]
        L = cd["L"]
        rows = []
        print(f"\n=== {case}: L = {L} m, delta = {cd['frequencies']['delta']:.3e}, K_s = {ks1:.0f} a^2 (S3 estimate), "
              f"predicted threshold a = {c3['phase_memory_estimate']['a_threshold']:.3f}")
        print("   a        K_s     rms kick/T    D(5)   D(10)  D(20)  D(40)  D(M)  +-     D_late +-     late kicks  lag1   twins: growth/pass")
        twins = {t["a"]: t.get("divergence", {}).get("log_growth_per_pass") for t in cd.get("twins", [])}
        for frac, a in cfg["amps"]:
            r = merged_main(args.raw, case, frac)
            if r is None:
                continue
            p = persistence(r)
            if "D_last" not in p:
                continue
            p.update({"label": f"a={frac}", "a": a, "K_s": ks1 * a * a,
                      "p_le_1": persistence(r, r["pitch0"] <= 1.0), "p_gt_1": persistence(r, r["pitch0"] > 1.0)})
            tw = twins.get(a)
            p["twin_log_growth_per_pass"] = tw
            rows.append(p)
            D = p["D_at"]
            print(f"  {frac:<7s} {p['K_s']:7.2f}   {p['rms_kick1_over_T']:.3e}   " + "  ".join(f"{D.get(str(m), float('nan')):5.2f}" for m in (5, 10, 20, 40))
                  + f"  {p['D_last']:5.2f} {p['D_last_se']:4.2f}   {p['D_late']:5.2f}  {p['D_late_se']:4.2f}    {p['late_kick_ms_over_first']:5.2f}     {p['lag1']:+.2f}   "
                  + (f"{tw:.2f}" if isinstance(tw, (int, float)) and tw == tw else "-"))
        if not rows:
            continue
        print("  confined pitch only (p <= 1), D_late: " + "  ".join(
            f"{r['label'][2:]}: {r['p_le_1'].get('D_late', float('nan')):.2f}+-{r['p_le_1'].get('D_late_se', float('nan')):.2f}" for r in rows)
            + f"   [share of first-kick variance from p <= 1: " + ", ".join(
                f"{r['p_le_1']['rms_kick1_over_T'] ** 2 * r['p_le_1']['n'] / (r['rms_kick1_over_T'] ** 2 * r['n']):.2f}"
                for r in rows[-1:] if 'rms_kick1_over_T' in r['p_le_1']) + "]")
        xs = [r["a"] for r in rows]
        dl_raw = [max(r["D_late"], 0.0) for r in rows]
        dl = [min(d, 1.0) for d in dl_raw]
        a_half = crossing(xs, dl, 0.5)
        print(f"  heating half retained (D_late = 0.5) at a = {a_half:.3f}, K_s = {ks1 * a_half ** 2:.1f}" if a_half else "  no crossing of D_late = 0.5")
        # the same ions sorted by their own standard-map parameter, pooled over the amplitudes
        pooled: dict[tuple, list[tuple[int, float]]] = {}
        for mrow in cd.get("main", []):
            for cl in mrow.get("stats", {}).get("by_K_map", []):
                if cl.get("D_last") is not None:
                    pooled.setdefault((cl["K_lo"], cl["K_hi"]), []).append((cl["n"], cl["D_last"]))
        kmap = [{"K_lo": k[0], "K_hi": k[1], "n_ions": sum(n for n, _ in v),
                 "D_M_ion_weighted": sum(n * D for n, D in v) / sum(n for n, _ in v),
                 "D_M_min": min(D for _, D in v), "D_M_max": max(D for _, D in v)} for k, v in sorted(pooled.items())]
        if kmap:
            print("  by map parameter of the ion (all amplitudes pooled), D_M: " + ";  ".join(
                f"{r['K_lo']:g}-{r['K_hi'] if r['K_hi'] else 'inf'}: {r['D_M_ion_weighted']:.2f} ({r['n_ions']} ions)" for r in kmap))
        # controls
        ctl = {}
        for frac, a in cfg["halfstep_amps"]:
            f = args.raw / f"{case}__main0__halfstep_a={frac.replace('/', '_')}.npz"
            m = merged_main(args.raw, case, frac)
            if f.exists() and m is not None:
                h = load_npz(f)
                ph = persistence(h)
                pm = persistence(m, np.isin(m["i_v"], np.unique(h["i_v"])))
                ctl[f"halfstep a={frac}"] = {"half_step": ph, "same_ions_production_step": pm}
                print(f"  half the time step, a = {frac}: D(M) = {ph.get('D_last', float('nan')):.2f} +- {ph.get('D_last_se', float('nan')):.2f}, D_late = {ph.get('D_late', float('nan')):.2f}; "
                      f"same ions at the production step: {pm.get('D_last', float('nan')):.2f} +- {pm.get('D_last_se', float('nan')):.2f}, {pm.get('D_late', float('nan')):.2f}; "
                      f"rms first kick {ph.get('rms_kick1_over_T', float('nan')):.4e} vs {pm.get('rms_kick1_over_T', float('nan')):.4e}")
        det = cd.get("detuned")
        if det:
            f = next(iter(args.raw.glob(f"{case}__main0__detuned*.npz")), None)
            if f is not None:
                pdet = persistence(load_npz(f))
                ctl["detuned"] = {"b_scale": det["b_scale"], "a": det["a"], **pdet}
                print(f"  field +1%, a = 1/4: rms first kick {pdet.get('rms_kick1_over_T', float('nan')):.3e} T, D(M) = {pdet.get('D_last', float('nan')):.2f} +- {pdet.get('D_last_se', float('nan')):.2f}")
        # resonance width
        scan = cd.get("scan", [])
        ref = next((s["rms_kick_over_T"] for s in scan if abs(s["b_scale"] - 1.0) < 1e-9), None)
        width = [{"b_scale": s["b_scale"], "delta": s["delta"], "kick_variance_rel": (s["rms_kick_over_T"] / ref) ** 2} for s in scan] if ref else []
        if width:
            peak = max(w["kick_variance_rel"] for w in width)
            print("  one pass, field offset: " + "  ".join(f"{(w['b_scale'] - 1) * 100:+.1f}%: {w['kick_variance_rel']:.3g}" for w in width))
            print(f"  nominal mode sits at {1.0 / peak:.2f} of the peak single-pass heating")
        # throughput with persistence
        scen = []
        for label, frac_p in (("all alpha power of a column 2L long", 1.0), ("half of it", 0.5), ("a fifth of it", 0.2), ("a twentieth of it", 0.05)):
            p_ch = frac_p * p_fus * 2.0 * L

            a_op, n_roots = solve_amplitude(p_ch, c_e, c_ion, xs, dl)
            d_op = interp_log(a_op, xs, dl)
            x1 = ratio_at(p_ch, c_ion, c_e)[0] ** 2
            a_un, _ = solve_amplitude(p_ch, c_e, c_ion, xs, dl_raw)
            if n_roots != 1:
                print(f"  NOTE: {n_roots} steady amplitudes for '{label}'; the lowest is reported")
            scen.append({"label": label, "P_ch_W_m2": p_ch, "a": a_op, "E0_V_m": a_op * cd["E0_sat"], "K_s": ks1 * a_op ** 2,
                         "n_roots": n_roots, "D_late": d_op, "ion_to_electron": d_op * c_ion * a_op ** 2 / c_e,
                         "uncapped": {"a": a_un, "D_late": interp_log(a_un, xs, dl_raw),
                                      "ion_to_electron": interp_log(a_un, xs, dl_raw) * c_ion * a_un ** 2 / c_e},
                         "single_pass_a": math.sqrt(x1), "single_pass_ion_to_electron": c_ion * x1 / c_e})
            print(f"  {label:<38s} a = {a_op:.3f} (K_s {ks1 * a_op ** 2:5.1f}), heating retained {d_op:4.2f}, ion:electron = {scen[-1]['ion_to_electron']:6.1f}"
                  f"   [uncapped {scen[-1]['uncapped']['ion_to_electron']:6.1f}; single-pass reading: a = {math.sqrt(x1):.3f}, {c_ion * x1 / c_e:6.1f}]")
        # confined ions only (the loss cone is empty in the mirror; S3 filled it)
        conf = None
        r8 = merged_main(args.raw, case, "1/8")
        if r8 is not None:
            conv = c3["rows"][0]["P_ion_W_m2"] / c3["rows"][0]["mean_dK_over_T"]
            conf = confined_coefficient(r8, 0.125, conv, math.sqrt(MIRROR_RATIO[case[:2]] - 1.0))
            cr, cc = conf["pitch_range"], conf["confined"]
            conf["S3_c_ion_W_m2"] = c_ion
            conf["confined_over_S3"] = cc["c_ion_W_m2"] / c_ion
            # net heating of the confined class: bulk term minus the loss-cone boundary term, measured directly
            p_lc = conf["p_loss_cone"]
            by_a = []
            for frac in ("1/16", "3/32", "1/8", "3/16", "1/4"):
                rr = merged_main(args.raw, case, frac)
                if rr is None:
                    continue
                by_a.append({"a": frac, "confined": net_share(rr, P_RANGE[0], min(p_lc, P_RANGE[1])),
                             "above_loss_boundary": net_share(rr, p_lc, P_RANGE[1]) if p_lc < P_RANGE[1] else None,
                             "pitch_range": net_share(rr, P_RANGE[0], P_RANGE[1])})
            ref = next(b for b in by_a if b["a"] == "1/8")["confined"]
            factor = min(1.0, max(0.0, ref["ratio"]))
            conf["net"] = {"what": "mean first-pass kick of the class over half its kick variance (1 without a boundary term)",
                           "by_amplitude": by_a, "measured_at_a_1_8": ref, "factor_used": factor,
                           "c_ion_W_m2": factor * cc["c_ion_W_m2"], "over_S3": factor * cc["c_ion_W_m2"] / c_ion}
            r_half = merged_main(args.raw, case, "1/2")
            if r_half is not None:
                conf["net"]["after_many_crossings_a_1_2"] = {
                    "confined": class_gain_after(r_half, P_RANGE[0], min(p_lc, P_RANGE[1])),
                    "above_loss_boundary": class_gain_after(r_half, p_lc, P_RANGE[1]) if p_lc < P_RANGE[1] else None}
                many = conf["net"]["after_many_crossings_a_1_2"]
                print("  a = 1/2, mean gain of the confined class over half its variance after 10/20/40/80 crossings: "
                      + " / ".join(f"{m_['ratio']:+.2f}" for m_ in many["confined"])
                      + ("   above the loss boundary: " + " / ".join(f"{m_['ratio']:+.2f}" for m_ in many["above_loss_boundary"]) if many["above_loss_boundary"] else ""))
            print("  net heating of the confined class over its bulk term (first pass, by amplitude): "
                  + ";  ".join(f"a={b['a']}: {b['confined']['ratio']:+.2f}+-{b['confined']['se']:.2f}" for b in by_a)
                  + (";   above the loss boundary: " + ";  ".join(f"{b['above_loss_boundary']['ratio']:+.2f}" for b in by_a) if p_lc < P_RANGE[1] else "")
                  + f"   ->  factor used {factor:.2f}, c_ion(net) = {conf['net']['c_ion_W_m2']:.3e}")
            cc = dict(cc, c_ion_W_m2=conf["net"]["c_ion_W_m2"])              # the gate arithmetic uses the net coefficient
            conf["throughput_full_persistence"] = []
            for label, frac_p in (("all alpha power of a column 2L long", 1.0), ("half of it", 0.5), ("a fifth of it", 0.2), ("a twentieth of it", 0.05)):
                a_c, ratio_c = ratio_at(frac_p * p_fus * 2.0 * L, cc["c_ion_W_m2"], c_e)
                conf["throughput_full_persistence"].append({"label": label, "a": a_c, "ion_to_electron": ratio_c,
                                                            "merit": merit(ratio_c, MERIT_WEIGHT[case[:2]])})
            # share of the bulk term that has to survive the boundary term for the branch to reach the pass mark
            r_mark = ratio_for_merit(MERIT_MARK, MERIT_WEIGHT[case[:2]])
            conf["net"]["needed_for_merit_mark"] = {
                "merit": MERIT_MARK, "ion_to_electron": r_mark,
                "share_of_bulk_term": {label: r_mark * (1.0 + r_mark) * c_e ** 2 / (conf["confined"]["c_ion_W_m2"] * frac_p * p_fus * 2.0 * L)
                                       for label, frac_p in (("all alpha power of a column 2L long", 1.0), ("half of it", 0.5))}}
            print(f"  heating coefficient from the first pass (a = 1/8): pitch {P_RANGE[0]}-{P_RANGE[1]} ({cr['flux_share']:.0%} of the flux) "
                  f"{cr['c_ion_W_m2']:.3e} +- {cr['se']:.1e};  confined, p <= {conf['p_loss_cone']:.2f} ({cc['flux_share']:.0%}): "
                  f"{conf['confined']['c_ion_W_m2']:.3e} +- {conf['confined']['se']:.1e} = {conf['confined_over_S3']:.2f} of the S3 value {c_ion:.3e} (loss cone filled)")
            print("  confined ions only, net of the loss-cone term, full persistence, ion:electron for all / half / fifth / twentieth of the power: "
                  + " / ".join(f"{t['ion_to_electron']:.1f}" for t in conf["throughput_full_persistence"]))
            a_conc = conf["throughput_full_persistence"][0]["a"]
            if factor == 0.0:                                                # no net sink: the amplitude of the bulk coefficient, for reference
                a_conc = ratio_at(p_fus * 2.0 * L, conf["confined"]["c_ion_W_m2"], c_e)[0]
            conc = concentration(r8, 0.125, a_conc, "B11" if case.startswith("B5") else "p")
            conc["amplitude_from"] = "net coefficient" if factor > 0.0 else "bulk coefficient (the net coefficient is zero; the estimate does not apply)"
            conf["concentration"] = conc
            kq = conc["top_class_K_over_T"]
            print(f"  half of the heating goes to {conc['flux_share_for_half_of_heating']:.0%} of the ions (K = {kq[0]:.1f}-{kq[2]:.1f} T, median {kq[1]:.1f}); at a = {conc['a_operating']:.3f} "
                  f"their energy diffusion by the wave is {conc['top_class_wave_diffusion_T2_per_s']:.3g} T^2/s against {conc['top_class_collisional_diffusion_T2_per_s']:.3g} by collisions; "
                  f"estimated share of the heating kept against tail flattening {conc['heating_kept_estimate']:.2f}")
        # where the frequency offset comes from
        n_alpha = 5 if case.startswith("B5") else 7
        fr = cd["frequencies"]
        om_alpha = make_species("alpha", 1e18, T_eV=3.0e5, mass_mode="real").omega_c(10.0) * fr["Om_p"] / make_species("p", 1e19, T_eV=3.0e5, mass_mode="real").omega_c(10.0)
        off_mode = fr["omega"] / (n_alpha * om_alpha) - 1.0
        off_mass = 2.0 * n_alpha * om_alpha / (fr["j"] * fr["Om_s0"]) - 1.0
        print(f"  delta = {fr['delta']:+.3e} = mode offset from {n_alpha} Omega_alpha ({off_mode:+.3e}) + nuclear-mass part ({off_mass:+.3e})")
        coll = None
        if args.collisions.exists():
            cj = json.loads(args.collisions.read_text(encoding="utf-8"))
            if case in cj.get("cases", {}):
                cc = cj["cases"][case]
                coll = {"coulomb_sigma_rad": cc["coulomb"]["sigma_rad"], "nu_perp_per_s": cc["coulomb"]["nu_perp_per_s"],
                        "rows": [{k: r.get(k) for k in ("label", "a", "sigma_rad", "D_last", "D_last_se", "D_late", "D_late_se", "n")} for r in cc["rows"]]}
                print(f"  collisions (Coulomb turn per pass {coll['coulomb_sigma_rad']:.1e} rad): D_late by turn angle  " + "; ".join(
                    f"a={r['label'].split()[0][2:]} s={r['sigma_rad']:g}: {r['D_late']:.2f}" for r in coll["rows"] if r.get("D_late") is not None))
        two = None
        if args.twomode.exists():
            tj = json.loads(args.twomode.read_text(encoding="utf-8"))
            tc = tj.get("cases", {}).get(case, {})
            if "single_pass" in tc:
                trows = tc["single_pass"]["rows"]
                g2 = next((r["var_two_waves"] for r in trows if r["k_rel"] == 1.0), None)   # smallest separation
                print("  two waves of half the power each, kick variance / one wave (predicted from single-wave runs; value without the beat):")
                print("    " + ";  ".join(f"sep {r['separation']:+.0e}" + (f" k2/k {r['k_rel']:.1f}" if r["k_rel"] != 1.0 else "")
                                          + f": {r['var_two_waves']:.2f}+-{r['var_two_waves_se']:.2f}"
                                          + (f" ({r['predicted']:.2f}; {r['no_beat']:.2f})" if r.get("predicted") is not None else f" (-; {r['no_beat']:.2f})")
                                          for r in trows))
                share = []
                c_use = conf["net"]["c_ion_W_m2"] if conf else c_ion           # confined ions, net of the loss-cone term
                for label, frac_p in (("all alpha power of a column 2L long", 1.0), ("half of it", 0.5), ("a fifth of it", 0.2), ("a twentieth of it", 0.05)):
                    p_ch = frac_p * p_fus * 2.0 * L
                    row = {"label": label, "P_ch_W_m2": p_ch}
                    for name, g in (("one_wave", 1.0), ("two_waves_measured", g2), ("many_waves_extrapolated", 2.0), ("no_beat_two_waves", 0.5)):
                        a_tot, ratio_g = ratio_at(p_ch, g * c_use, c_e)
                        row[name] = {"g": g, "A_total": a_tot, "ion_to_electron": ratio_g}
                    share.append(row)
                    print(f"  {label:<38s} ion:electron, confined ions, full persistence: one wave {row['one_wave']['ion_to_electron']:6.1f}, two waves (g = {g2:.2f}) "
                          f"{row['two_waves_measured']['ion_to_electron']:6.1f}, many waves (g = 2, extrapolated) {row['many_waves_extrapolated']['ion_to_electron']:6.1f}"
                          f"   [two waves without the beat: {row['no_beat_two_waves']['ion_to_electron']:6.1f}]")
                two = {"single_pass_rows": trows, "g_two_waves_measured": g2, "c_ion_used_W_m2": c_use,
                       "throughput_full_persistence": share,
                       "many_pass": tc.get("many_pass")}
                # control of the campaign after the code-review fixes: the one-wave members of the two-wave run
                # (same velocity samples, phases shifted over the whole period, FP64 series coefficients)
                ctrl = []
                for mr in (tc.get("many_pass") or {}).get("rows", []):
                    if not mr["label"].startswith("one wave") or mr.get("D_late") is None:
                        continue
                    frac = mr["label"].split("a=")[1]
                    camp = next((r for r in rows if r["label"] == f"a={frac}"), None)
                    m = merged_main(args.raw, case, frac)
                    if camp is None or m is None:
                        continue
                    e = {"a": frac, "control_phase_shift": mr.get("phase_shift"), "control_D_late": mr["D_late"],
                         "control_D_late_se": mr["D_late_se"], "campaign_D_late": camp["D_late"],
                         "campaign_D_late_se": camp["D_late_se"],
                         "difference_in_se": (mr["D_late"] - camp["D_late"]) / math.hypot(mr["D_late_se"], camp["D_late_se"])}
                    if mr.get("rms_kick1_by_velocity_sample"):
                        # the campaign restricted to the control's velocity samples (the first ones of the same Sobol set)
                        sub = persistence(m, m["i_v"] < len(mr["rms_kick1_by_velocity_sample"]))
                        z = (mr["D_late"] - sub["D_late"]) / math.hypot(mr["D_late_se"], sub["D_late_se"])
                        e.update({"campaign_same_samples_D_late": sub["D_late"], "campaign_same_samples_D_late_se": sub["D_late_se"],
                                  "difference_same_samples_in_se": z})
                        ctrl_z.append(z)
                        cv = np.array(mr["rms_kick1_by_velocity_sample"]) ** 2
                        ok = (m["n_cross"] >= 1) & (m["twin"] == 0) & (m["i_v"] < len(cv))
                        d1 = (m["k_hist"][ok, 1] - m["k_hist"][ok, 0]) / m["T_J"]
                        pv = np.bincount(m["i_v"][ok], weights=d1 * d1, minlength=len(cv)) / np.bincount(m["i_v"][ok], minlength=len(cv))
                        e["first_kick_variance_control_over_campaign"] = float(cv.sum() / pv.sum())
                        e["per_sample_relative_difference_rms"] = float(np.sqrt(np.mean((cv / pv - 1.0) ** 2)))
                    ctrl.append(e)
                if ctrl:
                    two["control_after_review_fixes"] = ctrl
                    print("  control after the review fixes (64 of the 256 velocity samples, new phases), D_late control | campaign; first-kick variance ratio on the same samples:")
                    print("    " + ";  ".join(f"a={e['a']}: {e['control_D_late']:.2f}+-{e['control_D_late_se']:.2f} | {e['campaign_D_late']:.2f}+-{e['campaign_D_late_se']:.2f}"
                                              + (f"; {e['first_kick_variance_control_over_campaign']:.4f} (per sample rms {e['per_sample_relative_difference_rms']:.1e})"
                                                 if "first_kick_variance_control_over_campaign" in e else "") for e in ctrl))
                if tc.get("many_pass"):
                    print(f"  {cfg['m_cross']} passes without collisions, one wave against two (separation {tc['many_pass']['separation']:g}), D_late: " + ";  ".join(
                        f"{r['label']}: {r.get('D_late', float('nan')):.2f}+-{r.get('D_late_se', float('nan')):.2f}" for r in tc["many_pass"]["rows"]))
        out["cases"][case] = {"L_m": L, "two_waves": two, "confined_ions": conf, "by_map_parameter": kmap, "delta": cd["frequencies"]["delta"], "K_s_per_a2": ks1,
                              "predicted_threshold_a": c3["phase_memory_estimate"]["a_threshold"],
                              "a_where_half_retained": a_half, "K_s_where_half_retained": ks1 * a_half ** 2 if a_half else None,
                              "rows": rows, "controls": ctl, "resonance_width": width, "throughput": scen,
                              "delta_split": {"n_alpha": n_alpha, "mode_offset_from_alpha_harmonic": off_mode,
                                              "nuclear_mass_part": off_mass},
                              "collisions": coll}
    if ctrl_z:
        zz = np.array(ctrl_z)
        out["metadata"]["control_after_review_fixes"] = {
            "what": "D_late of the control (fixed kernel, new phases) minus the campaign on the same velocity samples, in standard errors",
            "n": len(zz), "mean": float(zz.mean()), "rms": float(np.sqrt(np.mean(zz * zz))), "max_abs": float(np.abs(zz).max())}
        print(f"\nControl after the review fixes against the campaign on the same velocity samples: {len(zz)} comparisons, "
              f"difference in standard errors mean {zz.mean():+.2f}, rms {np.sqrt(np.mean(zz * zz)):.2f}, largest {np.abs(zz).max():.1f}")
    args.out.write_text(json.dumps(out, indent=1, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
