"""T-151: the flute-drift kernel at the three INTEREX points (Fahrbach et al. 1981; notes/t151_prediction.md).

Deuterium; per fill (d, tau = T_e/T_i, beta total, sigma = omega_pe^2/Omega_e^2) and eta_e = eta_i = eta, each fill
at its INTEREX eta and at eta = 0 (six cells); beta_i = beta / (1 + tau), beta_e = tau beta_i.

Conventions of opentrap.disp_lhd.LayerParams at tau != 1 (checked against the code, stated in the output):
    drift = rho_i / L_n, rho_i = sqrt(T_i / m_i) / Omega_i;  b = k r_Le, r_Le = sqrt(2 T_e / m_e) / Omega_e,
    so k rho_e = b / sqrt(2) with rho_e on T_e;  k rho_i = b sqrt(M / (2 tau));  k V_E / Omega_i = k rho_i d;
    frequencies in omega_lh0 = sqrt(Omega_e Omega_i) (no temperature in it), Omega_i = 1 / sqrt(M) there.

Model: em on, electron grad-B drift, ion models as below, with the search rules of T-149 (scripts/t144_eta_scan.py
--t149: stage L, deep search where k V_E / Omega_i <= 12 with floors (0.3, 0.03), else floors (0.3, 0.03, 0.003);
span of Re omega / k V_E (min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25), widened by 0.5 while a root lies within
0.15 of an edge).  Ions (orchestrator, 2026-12-11 12:30, after the magnetised search at k rho_i 230 ran for 40 min):
magnetised ions with the ion grad-B drift only for k rho_i <= 30 (--mag-ceiling), each search capped at 120 s of the
search thread's CPU time (launcher freezes do not count; a capped search is recorded, not retried); unmagnetised
ions (fastest_root, same span and widening) over the whole grid.  The short-wave numbers (fastest root, growth at
the measured and printed wavenumbers, comparison with the printed growth) come from the unmagnetised kernel; the
magnetised scan gives the low harmonics and the long-wave measure.

Per cell: b over geomspace(0.9 / sqrt(M / 2 tau), 1.5 sqrt 2, N_COARSE) (k rho_i 0.9 to k rho_e 1.5); the
measured and the printed wavenumbers; the unmagnetised short-wave peak refined by midpoint insertion; magnetised
fine scans of 13 points over +-12 % round k rho_i = n / d, n = 1, 2, 3, extended and refined as in T-149.  Every
best root re-polished (Muller, opentrap.rootfind.polish_zero) and its residual |D| stated.

Gate: tau = 1 reproduction through this script's code path: T-149's drift 0.22, beta 0.3 (0, 0) magnetised roots
at k rho_i 4.84 and 9.28 (findings/t149_longwave_drift_scan.json) and T-144's unmagnetised peak at drift 0.22,
beta 0.3, eta 0 (findings/t144_eta_scan_beta0.3.json), to four figures (1e-4 relative in gamma).

Every start goes through the launcher (AGENTS.md rule W), e.g.

    .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-151 INTEREX points" --expect-seconds 9000 \
        --self-reporting --detach -- scripts/t151_interex_points.py --run > logs/t151_run.log 2>&1

Modes: --timing (gate points and one magnetised search at the ceiling, 8 mTorr), --run (everything; resumable,
honours PAUSE, exit 3), --max-units N (stop after N new searches), --diag (after --run: the checks of diagnose(),
seconds, written to findings/t151_interex_points_diagnostic.json).
Output findings/t151_interex_points.json; checkpoint findings/t151_interex_points.checkpoint.jsonl.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from opentrap import disp_lhd as L  # noqa: E402
from opentrap.rootfind import polish_zero  # noqa: E402
import t144_eta_scan as T  # noqa: E402  (mag_search, the T-149 search rules and constants)

FINDINGS = ROOT / "findings"
CKPT = FINDINGS / "t151_interex_points.checkpoint.jsonl"
OUT = FINDINGS / "t151_interex_points.json"
M = L.MASS_RATIO_D

# fill, d, tau, beta (total), sigma, eta (= eta_e = eta_i), measured k rho_e, printed k rho_e, printed gamma/Omega_i,
# electron-ion collision rate / Omega_i   (notes/t151_prediction.md, notes/saturation_law_measured.md section 8)
FILLS = (
    {"fill": "3 mTorr", "drift": 0.729, "tau": 0.194, "beta": 0.04, "sigma": 16.5, "eta": 0.14,
     "k_rho_e_measured": 0.194, "k_rho_e_printed": 0.43, "gamma_printed": 2.22, "nu_ei": 0.062},
    {"fill": "5 mTorr", "drift": 0.358, "tau": 0.139, "beta": 0.09, "sigma": 40.0, "eta": 0.32,
     "k_rho_e_measured": 0.160, "k_rho_e_printed": 0.37, "gamma_printed": 0.54, "nu_ei": 0.285},
    {"fill": "8 mTorr", "drift": 0.243, "tau": 0.156, "beta": 0.18, "sigma": 100.0, "eta": 0.42,
     "k_rho_e_measured": 0.172, "k_rho_e_printed": 0.41, "gamma_printed": 0.25, "nu_ei": 0.64},
)
B_FILL_T = {"3 mTorr": 0.79, "5 mTorr": 0.77, "8 mTorr": 0.73}   # Table II; Omega_i = e B / m_D for gamma in 1/s
GAMMA_PRINTED_PER_S = {"3 mTorr": 8.4e7, "5 mTorr": 2.0e7, "8 mTorr": 8.7e6}   # Table III
E_CHARGE, M_DEUTERON = 1.602176634e-19, 3.3435837768e-27
N_COARSE = 40
B_TOP = 1.5 * math.sqrt(2.0)                     # k rho_e 1.5
K_SHORT = 20.0                                   # short-wave branch: k rho_i >= 20 (T-144's split)
PEAK_ROUNDS = 4                                  # midpoint insertions round the short-wave peak (in log b)
BAND_HALF, BAND_N = 0.12, 13
GATE_REL = 1e-4
K_MAG_MAX = [30.0]                              # magnetised ions only up to this k rho_i (orchestrator, 12:30); --mag-ceiling
CAP_S = 120.0                                    # cap per magnetised search, s of the search thread's CPU time


def kr_per_b(tau: float) -> float:
    return math.sqrt(M / (2.0 * tau))


def cells() -> list:
    out = []
    for i, f in enumerate(FILLS):
        for eta in (f["eta"], 0.0):
            out.append((i, eta))
    return out


def cell_name(cell) -> str:
    i, eta = cell
    return f"{FILLS[i]['fill']} eta {eta:g}"


def params(cell, ions: str) -> L.LayerParams:
    i, eta = cell
    f = FILLS[i]
    return L.LayerParams(drift=f["drift"], tau=f["tau"], beta_i=f["beta"] / (1.0 + f["tau"]), sigma=f["sigma"],
                         eta_e=eta, eta_i=eta, ions=ions)


def coarse_b(cell) -> list:
    tau = FILLS[cell[0]]["tau"]
    return [float(b) for b in np.geomspace(0.9 / kr_per_b(tau), B_TOP, N_COARSE)]


# ----------------------------------------------------------------------------------------------- searches
def _polish(p: L.LayerParams, b: float, w: complex) -> dict:
    om = p.omega_ci
    f = lambda z: L.dispersion(p, b, z)   # noqa: E731
    d0 = abs(f(w))
    scale = max(0.2 * min(abs(w.imag), om), 1e-6 * om)
    try:
        wp, ok = polish_zero(f, w, scale)
        d1 = abs(f(wp))
        return {"converged": bool(ok), "abs_D_found": d0, "abs_D_polished": d1, "shift_over_Om": abs(wp - w) / om,
                "gamma_polished_over_Om": wp.imag / om, "wr_polished_over_Om": wp.real / om}
    except Exception as exc:                       # noqa: BLE001
        return {"converged": False, "abs_D_found": d0, "error": f"{type(exc).__name__}: {exc}"}


def _widening(run_one, eta_i: float):
    lo, hi = T.lw_span(eta_i)
    tries = []
    while True:
        rec = run_one((lo, hi))
        xs = [r["wr_over_kVE"] for r in rec["roots"]]
        near_lo = any(x - lo < T.LW_EDGE_GAP for x in xs)
        near_hi = any(hi - x < T.LW_EDGE_GAP for x in xs)
        tries.append({"span": [lo, hi], "n_roots": len(rec["roots"]), "seconds": rec["seconds"],
                      "root_near_lower_edge": near_lo, "root_near_upper_edge": near_hi})
        if not (near_lo or near_hi) or len(tries) > T.LW_MAX_WIDEN or "error" in rec:
            break
        lo, hi = lo - T.LW_WIDEN * near_lo, hi + T.LW_WIDEN * near_hi
    rec["span_attempts"] = tries
    rec["widened"] = len(tries) > 1
    rec["seconds"] = round(sum(t["seconds"] for t in tries), 3)
    return rec


class _Capped(Exception):
    pass


_ORIG_DISPERSION = L.dispersion
_DEADLINE: list = [None]          # thread CPU time (time.thread_time) at which a magnetised search is abandoned


def _dispersion_capped(p, b, w):
    """L.dispersion with the per-search cap; magnetised_roots looks ``dispersion`` up in the module at call time,
    so this wrapper (installed below, kernel file untouched) is what the searches call."""
    if _DEADLINE[0] is not None and time.thread_time() > _DEADLINE[0]:
        raise _Capped(f"search cap of {CAP_S:g} s of CPU time reached")
    return _ORIG_DISPERSION(p, b, w)


L.dispersion = _dispersion_capped


def search_mag(p: L.LayerParams, b: float, span="lw") -> dict:
    """T-149's lw_search for any LayerParams (stage L rules, widening span); best root polished.  Capped at CAP_S
    seconds of the search thread's CPU time (time frozen by the launcher does not count); a capped search is
    recorded with capped = True and no roots, and not retried."""
    c0, w0 = time.thread_time(), time.perf_counter()
    _DEADLINE[0] = c0 + CAP_S
    try:
        if span == "lw":
            rec = _widening(lambda sp: T.mag_search(p, b, T.DEEP_L, T.L_FLOORS_SHALLOW, T.HARMONIC_FLOOR_L, sp),
                            p.eta_i)
        else:
            rec = T.mag_search(p, b, T.DEEP_L, T.L_FLOORS_SHALLOW, T.HARMONIC_FLOOR_L, span)
    finally:
        _DEADLINE[0] = None
    rec["cpu_seconds"] = round(time.thread_time() - c0, 3)
    rec["wall_seconds"] = round(time.perf_counter() - w0, 3)
    rec["capped"] = "_Capped" in (rec.get("error") or "")
    if rec["capped"]:
        rec["roots"] = []
    if rec["roots"]:
        r = rec["roots"][0]
        t0 = time.perf_counter()
        rec["polish"] = _polish(p, b, complex(r["wr_over_Om"], r["gamma_over_Om"]) * p.omega_ci)
        rec["polish"]["seconds"] = round(time.perf_counter() - t0, 3)
    return rec


def _unmag_once(p: L.LayerParams, b: float, span) -> dict:
    om, w_e = p.omega_ci, p.k_ve(b)
    rec = {"b": b, "k_rho_i": p.k_rho_i(b), "kVE_over_Om": w_e / om, "re_span": None if span is None else list(span)}
    t0 = time.perf_counter()
    try:
        w, complete, n = L.fastest_root(p, b, re_span=span)
        rec.update(complete=bool(complete), n_roots=int(n),
                   roots=[] if w is None else [{"gamma_over_Om": w.imag / om, "wr_over_Om": w.real / om,
                                                "wr_over_kVE": w.real / w_e}])
    except Exception as exc:                       # noqa: BLE001
        rec.update(error=f"{type(exc).__name__}: {exc}", complete=False, roots=[])
    rec["seconds"] = round(time.perf_counter() - t0, 3)
    return rec


def search_unmag(p: L.LayerParams, b: float, span="lw") -> dict:
    """fastest_root (unmagnetised ions); the returned root may be damped (gamma <= 0 is no growth)."""
    if span == "lw":
        rec = _widening(lambda sp: _unmag_once(p, b, sp), p.eta_i)
    else:
        rec = _unmag_once(p, b, span)
    if rec["roots"]:
        r = rec["roots"][0]
        rec["polish"] = _polish(p, b, complex(r["wr_over_Om"], r["gamma_over_Om"]) * p.omega_ci)
    return rec


def gamma_of(rec: dict) -> float:
    """Growth rate of the fastest growing root, 0 where there is none (a damped unmagnetised root counts 0)."""
    if not rec["roots"]:
        return 0.0
    return max(0.0, max(r["gamma_over_Om"] for r in rec["roots"]))


class _Stop(Exception):
    pass


class Runner:
    def __init__(self, ckpt, rep, pause, max_units):
        self.ckpt, self.rep, self.pause, self.max_units = ckpt, rep, pause, max_units
        self.n_new, self.t0 = 0, time.perf_counter()

    @staticmethod
    def key(ions, cell, b) -> str:
        return f"{ions}|{cell_name(cell)}|b{float(b):.15g}"

    def _guard(self):
        if self.max_units is not None and self.n_new >= self.max_units:
            raise _Stop("max units")
        if self.pause.requested() or self.rep.control().pause:
            raise _Stop("pause")

    def run(self, phase, key, what, fn) -> dict:
        if key in self.ckpt:
            return self.ckpt.get(key)
        self._guard()
        self.rep.unit_started(phase, key)
        self.rep.set_activity(f"{phase}: {what}; search started {time.strftime('%H:%M:%S')}")
        r = fn()
        r["phase"] = phase
        self.ckpt.append(key, r)
        self.rep.unit_done(phase, key, seconds=r.get("wall_seconds", r["seconds"]))
        self.n_new += 1
        roots = "; ".join(f"{x['gamma_over_Om']:.4g}/{x['wr_over_kVE']:.3f}" for x in r["roots"]) or "none"
        pol = r.get("polish", {})
        print(f"[{self.n_new}] {phase} | {key}: k rho_i {r['k_rho_i']:.4g} kVE/Om {r['kVE_over_Om']:.3g} roots "
              f"(gamma/Om / Re w/kVE) {roots}; span {r.get('span_attempts', [{}])[-1].get('span', r.get('re_span'))}"
              f"{' WIDENED' if r.get('widened') else ''}; complete {r.get('complete')}"
              f"{', deep ' + str(r.get('deep_requested')) + '/' + str(r.get('deep_ran')) if 'deep_requested' in r else ''}"
              f"; |D| {pol.get('abs_D_found', float('nan')):.2e} -> {pol.get('abs_D_polished', float('nan')):.2e}"
              f"; {r['seconds']:.1f} s{' CAPPED' if r.get('capped') else ''}{'; ERROR ' + r['error'] if 'error' in r else ''}; run "
              f"{time.perf_counter() - self.t0:.0f} s", flush=True)
        return r

    def rec(self, phase, cell, b, ions="magnetised") -> dict:
        b = float(b)
        p = params(cell, ions)
        if ions == "magnetised" and p.k_rho_i(b) > K_MAG_MAX[0] * (1.0 + 1e-9):
            raise ValueError(f"magnetised search asked above the ceiling k rho_i {K_MAG_MAX[0]:g}: {p.k_rho_i(b):.4g}")
        what = f"{ions} {cell_name(cell)}, k rho_i {p.k_rho_i(b):.4g}, k rho_e {b / math.sqrt(2):.4g}"
        fn = (lambda: search_mag(p, b)) if ions == "magnetised" else (lambda: search_unmag(p, b))
        r = self.run(phase, self.key(ions, cell, b), what, fn)
        return r

    def records(self, ions, cell) -> list:
        pre = f"{ions}|{cell_name(cell)}|b"
        return sorted((r for k, r in self.ckpt.records.items() if k.startswith(pre)), key=lambda r: r["b"])

    def refine_peak(self, phase, cell, ions, bs: list) -> dict:
        """Midpoint insertion (in log b) on both sides of the current maximum among the points bs and those added."""
        g = {b: gamma_of(self.rec(phase, cell, b, ions)) for b in bs}
        bs = sorted(g)
        i = max(range(len(bs)), key=lambda j: g[bs[j]])
        if g[bs[i]] <= 0.0:
            return {"growth": False}
        if i == 0 or i == len(bs) - 1:
            return {"growth": True, "bracketed": False, "b": bs[i], "gamma_over_Om": g[bs[i]]}
        for _ in range(PEAK_ROUNDS):
            bs = sorted(g)
            i = max(range(len(bs)), key=lambda j: g[bs[j]])
            for nb in (math.sqrt(bs[i - 1] * bs[i]), math.sqrt(bs[i] * bs[i + 1])):
                g[nb] = gamma_of(self.rec(phase, cell, nb, ions))
        bs = sorted(g)
        i = max(range(len(bs)), key=lambda j: g[bs[j]])
        return {"growth": True, "bracketed": 0 < i < len(bs) - 1, "b": bs[i], "gamma_over_Om": g[bs[i]],
                "bracket_ratio": bs[min(i + 1, len(bs) - 1)] / bs[max(i - 1, 0)]}

    def band(self, phase, cell, b_centre) -> dict:
        """T-149's band scan (13 points +-12 %, peak bracketed and refined, half-height points bracketed and refined)."""
        kr = kr_per_b(FILLS[cell[0]]["tau"])
        xs = np.linspace(-BAND_HALF, BAND_HALF, BAND_N)
        step = float(b_centre * (xs[1] - xs[0]))
        g = {}

        flags = {"capped_k_rho_i": [], "above_ceiling_k_rho_i": []}

        def get(b):
            b = float(b)
            if b not in g:
                if b * kr > K_MAG_MAX[0] * (1.0 + 1e-9):        # not searched: counted as no growth, flagged
                    flags["above_ceiling_k_rho_i"].append(b * kr)
                    g[b] = 0.0
                    return g[b]
                r = self.rec(phase, cell, b)
                if r.get("capped"):                               # capped: counted as no growth, flagged
                    flags["capped_k_rho_i"].append(b * kr)
                g[b] = gamma_of(r)
            return g[b]

        for x in xs:
            get(b_centre * (1.0 + x))
        out = {"centre_k_rho_i": b_centre * kr, "half_range": BAND_HALF, "n_initial": BAND_N,
               "initial_growth": any(v > 0.0 for v in g.values())}
        if not out["initial_growth"]:
            out.update(growth=False, b=sorted(g), **flags)
            return out
        n_ext = 0
        while n_ext < T.T149_MAX_EXTEND:
            bs = sorted(g)
            i = max(range(len(bs)), key=lambda j: g[bs[j]])
            if i == 0:
                get(bs[0] - step)
            elif i == len(bs) - 1:
                get(bs[-1] + step)
            else:
                break
            n_ext += 1
        bs = sorted(g)
        i = max(range(len(bs)), key=lambda j: g[bs[j]])
        out["peak_bracketed"] = 0 < i < len(bs) - 1
        out["peak_extensions"] = n_ext
        if out["peak_bracketed"]:
            for _ in range(T.T149_PEAK_ROUNDS):
                bs = sorted(g)
                i = max(range(len(bs)), key=lambda j: g[bs[j]])
                get(0.5 * (bs[i - 1] + bs[i]))
                get(0.5 * (bs[i] + bs[i + 1]))
        bs = sorted(g)
        i = max(range(len(bs)), key=lambda j: g[bs[j]])
        b_pk, g_pk = bs[i], g[bs[i]]
        half = 0.5 * g_pk
        cross = {}
        for side in (-1, 1):
            n_ext = 0
            while True:
                bs = sorted(g)
                i = bs.index(b_pk)
                js = range(i - 1, -1, -1) if side < 0 else range(i + 1, len(bs))
                j = next((j for j in js if g[bs[j]] < half), None)
                if j is not None or n_ext >= T.T149_MAX_EXTEND:
                    break
                get(bs[0] - step if side < 0 else bs[-1] + step)
                n_ext += 1
            if j is None:
                cross[side] = {"bracketed": False, "extensions": n_ext}
                continue
            for _ in range(T.T149_HALF_ROUNDS):
                bs = sorted(g)
                i = bs.index(b_pk)
                js = range(i - 1, -1, -1) if side < 0 else range(i + 1, len(bs))
                j = next(j for j in js if g[bs[j]] < half)
                inner = j + 1 if side < 0 else j - 1
                get(0.5 * (bs[j] + bs[inner]))
            bs = sorted(g)
            i = bs.index(b_pk)
            js = range(i - 1, -1, -1) if side < 0 else range(i + 1, len(bs))
            j = next(j for j in js if g[bs[j]] < half)
            inner = j + 1 if side < 0 else j - 1
            b_out, b_in = bs[j], bs[inner]
            b_x = b_out + (half - g[b_out]) * (b_in - b_out) / (g[b_in] - g[b_out])
            cross[side] = {"bracketed": True, "extensions": n_ext, "b_half": b_x, "k_rho_i_half": b_x * kr}
        b_max = max(g, key=lambda b: g[b])
        out.update(flags)
        out.update(growth=True, b=sorted(g), peak_b=b_pk, peak_k_rho_i=b_pk * kr, peak_gamma_over_Om=g_pk,
                   half_left=cross[-1], half_right=cross[1],
                   peak_moved_in_half_refinement=None if b_max == b_pk else {"b": b_max, "gamma_over_Om": g[b_max]})
        if cross[-1]["bracketed"] and cross[1]["bracketed"]:
            out["fwhm_frac"] = (cross[1]["b_half"] - cross[-1]["b_half"]) / b_pk
        else:
            out["fwhm_frac"] = None
        return out


# ----------------------------------------------------------------------------------------------- gate (tau = 1)
GATE_BETA, GATE_DRIFT = 0.3, 0.22


def gate_params(ions: str) -> L.LayerParams:
    """T-144 / T-149's construction, written the T-151 way: beta_i = beta / (1 + tau), sigma passed explicitly."""
    tau = 1.0
    return L.LayerParams(drift=GATE_DRIFT, tau=tau, beta_i=GATE_BETA / (1.0 + tau), sigma=T.SIGMA_PER_BETA * GATE_BETA,
                         eta_e=0.0, eta_i=0.0, ions=ions)


def gate(run: Runner) -> dict:
    rows = []
    t149 = json.loads((FINDINGS / "t149_longwave_drift_scan.json").read_text(encoding="utf-8"))
    c22 = next(c for c in t149["cells"] if c["drift"] == 0.22 and c["eta_e"] == 0.0 and c["eta_i"] == 0.0)
    p = gate_params("magnetised")
    for b in (float(T.LW_B[5]), float(T.LW_B[9])):
        old = next(r for r in c22["all_rows"] if r["b"] == b)
        new = run.run("gate", f"gate|magnetised|b{b:.15g}", f"tau 1 magnetised, k rho_i {p.k_rho_i(b):.4g}",
                      lambda b=b: search_mag(p, b))
        worst = 0.0
        for ro in old["roots"]:
            rn = min(new["roots"], key=lambda x: abs(complex(x["wr_over_Om"] - ro["wr_over_Om"],
                                                            x["gamma_over_Om"] - ro["gamma_over_Om"])))
            worst = max(worst, abs(rn["gamma_over_Om"] - ro["gamma_over_Om"]) / abs(ro["gamma_over_Om"]),
                        abs(rn["wr_over_Om"] - ro["wr_over_Om"]) / max(abs(ro["wr_over_Om"]), 1e-300))
        rows.append({"ions": "magnetised", "source": "findings/t149_longwave_drift_scan.json", "b": b,
                     "k_rho_i": p.k_rho_i(b), "old": [r["gamma_over_Om"] for r in old["roots"]],
                     "new": [r["gamma_over_Om"] for r in new["roots"]], "worst_rel": worst,
                     "pass": len(old["roots"]) == len(new["roots"]) and worst <= GATE_REL})
    row = json.loads((FINDINGS / "t144_eta_scan_beta0.3.json").read_text(encoding="utf-8"))["cells"]["d0.22_ee0_ei0"]
    pk = row["peak"]
    pu = gate_params("unmagnetised")
    b = float(pk["b"])
    new = run.run("gate", f"gate|unmagnetised|b{b:.15g}", f"tau 1 unmagnetised, k rho_i {pu.k_rho_i(b):.4g}",
                  lambda: search_unmag(pu, b, span=None))
    g = new["roots"][0] if new["roots"] else None
    worst = math.inf if g is None else max(abs(g["gamma_over_Om"] - pk["gamma_over_Om"]) / pk["gamma_over_Om"],
                                           abs(g["wr_over_Om"] - pk["wr_over_Om"]) / abs(pk["wr_over_Om"]))
    rows.append({"ions": "unmagnetised", "source": "findings/t144_eta_scan_beta0.3.json d0.22_ee0_ei0 peak", "b": b,
                 "k_rho_i": pu.k_rho_i(b), "old": [pk["gamma_over_Om"]], "new": None if g is None else [g["gamma_over_Om"]],
                 "worst_rel": worst, "pass": worst <= GATE_REL})
    return {"rule": f"tau 1, drift 0.22, beta 0.3, eta 0 through this script (beta_i = beta/(1+tau), sigma explicit): "
                    f"gamma and Re omega of every root to {GATE_REL:g} relative", "rows": rows,
            "pass": all(r["pass"] for r in rows)}


# ----------------------------------------------------------------------------------------------- compile
def _row(r: dict, kr: float, d: float) -> dict:
    best = max(r["roots"], key=lambda x: x["gamma_over_Om"]) if r["roots"] else None
    out = {"b": r["b"], "k_rho_e": r["b"] / math.sqrt(2.0), "k_rho_i": r["k_rho_i"], "kVE_over_Om": r["kVE_over_Om"],
           "k_rho_i_over_drift": r["k_rho_i"] / d, "outside_local_theory": r["k_rho_i"] / d < T.LOCAL_MIN,
           "gamma_over_Om": gamma_of(r), "n_roots": len(r["roots"]), "complete": r.get("complete"),
           "deep_requested": r.get("deep_requested"), "deep_ran": r.get("deep_ran"), "floor": r.get("floor"),
           "widened": r.get("widened"), "final_span": r.get("span_attempts", [{}])[-1].get("span"),
           "seconds": r["seconds"], "cpu_seconds": r.get("cpu_seconds"), "capped": bool(r.get("capped")),
           "error": r.get("error"), "phase": r.get("phase")}
    if best is not None:
        out.update(wr_over_Om=best["wr_over_Om"], wr_over_kVE=best["wr_over_kVE"],
                   wr_ExB_over_Om=best["wr_over_Om"] - r["kVE_over_Om"],
                   gamma_over_krhoi2=best["gamma_over_Om"] / r["k_rho_i"] ** 2, polish=r.get("polish"),
                   all_roots=[{"gamma_over_Om": x["gamma_over_Om"], "wr_over_Om": x["wr_over_Om"]} for x in r["roots"]])
    return out


def _peak(rows, key="gamma_over_Om", lo=0.0, hi=math.inf):
    rs = [x for x in rows if lo <= x["k_rho_i"] < hi and x["gamma_over_Om"] > 0.0]
    if not rs:
        return None
    best = max(rs, key=lambda x: x[key])
    all_b = [x["b"] for x in rows if lo <= x["k_rho_i"] < hi]
    pos = "lower edge" if best["b"] == min(all_b) else "upper edge" if best["b"] == max(all_b) else "interior"
    return {**{k: best.get(k) for k in ("b", "k_rho_e", "k_rho_i", "gamma_over_Om", "wr_over_Om", "wr_over_kVE", "wr_ExB_over_Om",
                                         "gamma_over_krhoi2", "polish", "deep_requested", "deep_ran", "floor")},
            "position": pos}


def _at(rows, b):
    return next((x for x in rows if math.isclose(x["b"], b, rel_tol=1e-12)), None)


def cold_formula(cell) -> dict:
    """The kernel's Davidson et al. (1977) Eqs. (57), (58) (cold electrons, low drift) at the cell's parameters:
    the printed Table III values come from these formulae, so this checks the translation of the parameters."""
    p = params(cell, "unmagnetised")
    om = p.omega_ci
    bs = np.geomspace(0.01, 3.0, 4000)
    gs = [L.cold_electron_growth(p, float(b))[1] / om for b in bs]
    i = int(np.argmax(gs))
    return {"gamma_max_over_Om": float(gs[i]), "k_rho_e_at_max": float(bs[i] / math.sqrt(2.0)),
            "note": "no eta in the formula (uniform temperatures); same for both eta cells of a fill"}


def compile_out(run: Runner, gate_res: dict, bands: dict, peaks: dict) -> dict:
    out_cells = []
    for cell in cells():
        i, eta = cell
        f = FILLS[i]
        kr, d = kr_per_b(f["tau"]), f["drift"]
        mag_all = [_row(r, kr, d) for r in run.records("magnetised", cell)]
        mag = [x for x in mag_all if x["k_rho_i"] <= K_MAG_MAX[0] * (1.0 + 1e-9)]
        mag_above = [x for x in mag_all if x["k_rho_i"] > K_MAG_MAX[0] * (1.0 + 1e-9)]   # the stopped timing job's
        unm = [_row(r, kr, d) for r in run.records("unmagnetised", cell)]
        b_meas, b_print = f["k_rho_e_measured"] * math.sqrt(2.0), f["k_rho_e_printed"] * math.sqrt(2.0)
        cb = coarse_b(cell)
        short_m, short_u = _peak(mag, lo=K_SHORT), _peak(unm, lo=K_SHORT)
        joined = mag + [x for x in unm if x["k_rho_i"] > K_MAG_MAX[0] * (1.0 + 1e-9)]   # magnetised to the ceiling
        # magnetised against unmagnetised on the short-wave points both searched
        cmp = []
        for x in unm:
            y = _at(mag, x["b"])
            if y is not None:
                cmp.append({"k_rho_e": x["k_rho_e"], "k_rho_i": x["k_rho_i"], "gamma_mag": y["gamma_over_Om"],
                            "gamma_unmag": x["gamma_over_Om"],
                            "rel_diff": (y["gamma_over_Om"] - x["gamma_over_Om"]) / x["gamma_over_Om"]
                            if x["gamma_over_Om"] > 0 else None})
        out_cells.append({
            "fill": f["fill"], "drift": d, "tau": f["tau"], "beta": f["beta"], "beta_i": f["beta"] / (1 + f["tau"]),
            "beta_e": f["tau"] * f["beta"] / (1 + f["tau"]), "sigma": f["sigma"], "eta_e": eta, "eta_i": eta,
            "kr_per_b": kr, "k_rho_i_per_k_rho_e": kr * math.sqrt(2.0),
            "magnetised_ceiling_k_rho_i": K_MAG_MAX[0],
            "short_wave_peak_unmagnetised": short_u,
            "short_wave_peak_magnetised_below_ceiling": short_m,
            "peak_all_unmagnetised": _peak(unm), "peak_all_magnetised_below_ceiling": _peak(mag),
            "peak_gamma_over_krhoi2_unmagnetised": _peak(unm, "gamma_over_krhoi2"),
            "peak_gamma_over_krhoi2_magnetised_below_ceiling": _peak(mag, "gamma_over_krhoi2"),
            "peak_gamma_over_krhoi2_joined": _peak(joined, "gamma_over_krhoi2"), "peak_gamma_joined": _peak(joined),
            "capped_magnetised_k_rho_i": [x["k_rho_i"] for x in mag if x["capped"]],
            "at_measured_k": {"k_rho_e": f["k_rho_e_measured"], "magnetised": _at(mag, b_meas),
                              "unmagnetised": _at(unm, b_meas)},
            "at_printed_k": {"k_rho_e": f["k_rho_e_printed"], "magnetised": _at(mag, b_print),
                             "unmagnetised": _at(unm, b_print)},
            "printed_gamma_over_Om": f["gamma_printed"], "nu_ei_over_Om": f["nu_ei"],
            "short_peak_source": "unmagnetised ions (orchestrator 12:30: magnetised only to the ceiling)",
            "short_peak_over_printed": None if short_u is None else short_u["gamma_over_Om"] / f["gamma_printed"],
            "short_peak_over_nu": None if short_u is None else short_u["gamma_over_Om"] / f["nu_ei"],
            "cold_electron_formula": cold_formula(cell),
            "refinement": peaks.get(cell_name(cell)), "bands": bands.get(cell_name(cell)),
            "curve_coarse_magnetised": [x for x in mag if any(math.isclose(x["b"], b, rel_tol=1e-12) for b in cb)],
            "curve_coarse_unmagnetised": [x for x in unm if any(math.isclose(x["b"], b, rel_tol=1e-12) for b in cb)],
            "rows_magnetised": mag, "rows_unmagnetised": unm, "mag_vs_unmag_overlap": cmp,
            "magnetised_above_ceiling_from_stopped_timing_job": mag_above,
            "no_root_k_rho_i": [x["k_rho_i"] for x in mag if x["n_roots"] == 0],
            "incomplete_k_rho_i": [x["k_rho_i"] for x in mag + unm if not x["complete"]],
            "errors": [{"k_rho_i": x["k_rho_i"], "error": x["error"]} for x in mag + unm if x["error"]],
            "search_seconds_magnetised": round(sum(x["seconds"] for x in mag), 1),
            "search_seconds_unmagnetised": round(sum(x["seconds"] for x in unm), 1)})
    for c in out_cells:                                          # gamma in 1/s and ratios on the summary entries
        om_s = E_CHARGE * B_FILL_T[c["fill"]] / M_DEUTERON
        c["B_T"], c["Omega_i_per_s"] = B_FILL_T[c["fill"]], om_s
        c["gamma_printed_per_s"] = GAMMA_PRINTED_PER_S[c["fill"]]
        c["k_measured_note"] = "k rho_e at k = 6000 /m with rho_e = sqrt(T_e/m_e)/Omega_e from Table II"
        entries = [c[k] for k in c if k.startswith(("short_wave_peak", "peak_"))]
        entries += [c[w][ions] for w in ("at_measured_k", "at_printed_k") for ions in ("magnetised", "unmagnetised")]
        for e in entries:
            if e is None:
                continue
            e["gamma_per_s"] = e["gamma_over_Om"] * om_s
            e["gamma_over_printed"] = e["gamma_per_s"] / c["gamma_printed_per_s"]
            e["gamma_over_nu_ei"] = e["gamma_over_Om"] / c["nu_ei_over_Om"]
    ratios = []
    for i, f in enumerate(FILLS):
        cg = next(c for c in out_cells if c["fill"] == f["fill"] and c["eta_i"] == f["eta"])
        c0 = next(c for c in out_cells if c["fill"] == f["fill"] and c["eta_i"] == 0.0)
        r = {"fill": f["fill"]}
        for name in ("short_wave_peak_unmagnetised", "short_wave_peak_magnetised_below_ceiling",
                     "peak_all_magnetised_below_ceiling"):
            a, z = cg[name], c0[name]
            r[name] = None if (a is None or z is None) else a["gamma_over_Om"] / z["gamma_over_Om"]
        for ions in ("unmagnetised", "magnetised"):
            a, z = cg["at_measured_k"][ions], c0["at_measured_k"][ions]
            r[f"at_measured_k_{ions}"] = None if not (a and z and z["gamma_over_Om"] > 0) else \
                a["gamma_over_Om"] / z["gamma_over_Om"]
        ratios.append(r)
    return {"test": "T-151", "date": dt.date.today().isoformat(), "script": "scripts/t151_interex_points.py --run",
            "git_head": T._git("rev-parse", "--short", "HEAD"),
            "kernel_commit": T._git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
            "conventions": {
                "drift": "rho_i / L_n, rho_i = sqrt(T_i/m_i)/Omega_i (LayerParams.drift)",
                "tau": "T_e / T_i", "beta_i": "beta / (1 + tau) (LayerParams.beta = beta_i (1 + tau))",
                "beta_e": "tau beta_i", "b": "k r_Le, r_Le = sqrt(2 T_e/m_e)/Omega_e; k rho_e = b / sqrt 2",
                "k_rho_i": "b sqrt(M / (2 tau)) (LayerParams.k_rho_i)", "kVE_over_Om": "k rho_i d",
                "frequency_unit": "omega_lh0 = sqrt(Omega_e Omega_i), Omega_i = 1/sqrt(M); reported over Omega_i",
                "unmagnetised_xi": "omega sqrt(tau) / b = omega / (k v_i), v_i = sqrt(2 T_i/m_i)",
                "magnetised_b_i": "b sqrt(M / tau) = k r_Li, r_Li = sqrt(2 T_i/m_i)/Omega_i",
                "tau_in_terms": "ion term times tau; electron diamagnetic k V_ne = tau k V_E; electron grad-B drift "
                                "= tau k V_E eps_B/eps_n; ion grad-B drift = -k V_E eps_B/eps_n"},
            "rules": {"search": "T-149 (stage L; deep where kVE/Om <= 12, floors (0.3, 0.03); else (0.3, 0.03, 0.003)); "
                                "span (min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25) widened by 0.5 near an edge",
                      "short_wave": f"k rho_i >= {K_SHORT:g}", "n_coarse": N_COARSE,
                      "magnetised_ceiling_k_rho_i": K_MAG_MAX[0],
                      "cap": f"{CAP_S:g} s of the search thread's CPU time per magnetised search; capped searches "
                             "recorded (capped, no roots), not retried",
                      "ions": "magnetised for k rho_i <= ceiling (low harmonics, long-wave measure); unmagnetised over "
                              "the whole grid; the short-wave numbers come from the unmagnetised kernel",
                      "coarse_b": "geomspace(0.9 / sqrt(M/(2 tau)), 1.5 sqrt 2, N_COARSE)",
                      "peak_refinement": f"{PEAK_ROUNDS} rounds of log-midpoint insertion on both sides of the maximum",
                      "bands": "T-149: 13 points +-12 % round k rho_i = n/d, n = 1, 2, 3, extended and refined",
                      "polish": "Muller (opentrap.rootfind.polish_zero) from the best root of every search"},
            "gate": gate_res, "ratios_with_over_without_gradients": ratios, "cells": out_cells}


# ----------------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter

    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--max-units", type=int, default=None)
    ap.add_argument("--diag", action="store_true")
    ap.add_argument("--mag-ceiling", type=float, default=K_MAG_MAX[0])
    a = ap.parse_args(argv)
    K_MAG_MAX[0] = a.mag_ceiling
    if a.diag:                                                   # after --run; seconds, no checkpoint
        d = diagnose()
        T._write(DIAG_OUT, d)
        print(json.dumps(d, indent=1), flush=True)
        return 0
    header = {"script": "t151_interex_points", "version": 1, "fills": FILLS, "n_coarse": N_COARSE}
    ckpt = JsonlCheckpoint(CKPT, header)
    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    rep = RunReporter(title="T-151 INTEREX points" + (" (timing)" if a.timing else ""), kind="t151",
                      resume_argv=[sys.executable, str(Path(__file__).resolve()), "--run",
                                   "--mag-ceiling", f"{a.mag_ceiling:g}"],
                      artifacts={"checkpoint": CKPT, "output": OUT}, run_key=f"t151:{OUT}", workers=1)
    K = Runner.key

    def kri(c, b):
        return b * kr_per_b(FILLS[c[0]]["tau"])

    def below(c, b):
        return kri(c, b) <= K_MAG_MAX[0] * (1.0 + 1e-9)

    def wavenumbers(c):
        f = FILLS[c[0]]
        out = []
        for w in ("k_rho_e_measured", "k_rho_e_printed"):
            b = f[w] * math.sqrt(2.0)
            out.append(("unmagnetised", b))
            if below(c, b):
                out.append(("magnetised", b))
        return out

    plan = {"gate": [f"gate|magnetised|b{float(T.LW_B[5]):.15g}", f"gate|magnetised|b{float(T.LW_B[9]):.15g}"],
            "unmagnetised": [K("unmagnetised", c, b) for c in cells() for b in coarse_b(c)],
            "wavenumbers": [K(ions, c, b) for c in cells() for ions, b in wavenumbers(c)],
            "peak refinement": [],
            "magnetised": [K("magnetised", c, b) for c in cells() for b in coarse_b(c) if below(c, b)],
            "bands": []}
    rep.plan([Phase(name, list(dict.fromkeys(keys))) for name, keys in plan.items()])
    for name, keys in plan.items():
        for k in keys:
            if k in ckpt:
                rep.unit_done(name, k, seconds=ckpt.get(k)["seconds"], already=True)
    rep.flush()
    run = Runner(ckpt, rep, pause, a.max_units)
    print(f"T-151: {len(ckpt)} searches already in the checkpoint; magnetised ceiling k rho_i {K_MAG_MAX[0]:g}, "
          f"cap {CAP_S:g} s CPU per magnetised search", flush=True)
    try:
        gate_res = gate(run)
        print(f"gate: {'pass' if gate_res['pass'] else 'FAIL'}; " +
              "; ".join(f"{r['ions']} k rho_i {r['k_rho_i']:.4g} worst rel {r['worst_rel']:.2e}" for r in gate_res["rows"]),
              flush=True)
        if a.timing:                                             # one magnetised search at the ceiling, 8 mTorr
            r = run.rec("timing", (2, 0.42), K_MAG_MAX[0] / kr_per_b(0.156))
            print(f"timing: k rho_i {r['k_rho_i']:.4g}: {r.get('cpu_seconds')} s CPU, {r.get('wall_seconds')} s wall, "
                  f"capped {r.get('capped')}", flush=True)
            rep.close(state="finished", message="timing done")
            return 0
        if not gate_res["pass"]:
            rep.close(state="failed", message="tau = 1 gate failed: not scanning")
            _write_partial(run, gate_res)
            print("gate FAILED: not scanning (results so far written)", flush=True)
            return 1
        for cell in cells():                                     # unmagnetised curves first: the short-wave answer
            for b in coarse_b(cell):
                run.rec("unmagnetised", cell, b, ions="unmagnetised")
        for cell in cells():                                     # measured and printed wavenumbers
            for ions, b in wavenumbers(cell):
                run.rec("wavenumbers", cell, b, ions=ions)
        peaks = {}
        for cell in cells():                                     # unmagnetised short-wave peak refined
            sb = [b for b in coarse_b(cell) if kri(cell, b) >= K_SHORT]
            peaks[cell_name(cell)] = {"unmagnetised": run.refine_peak("peak refinement", cell, "unmagnetised", sb)}
        for cell in cells():                                     # magnetised to the ceiling
            for b in coarse_b(cell):
                if below(cell, b):
                    run.rec("magnetised", cell, b)
        bands = {}
        for cell in cells():                                     # long-wave bands round k rho_i = n / d (magnetised)
            d, kr = FILLS[cell[0]]["drift"], kr_per_b(FILLS[cell[0]]["tau"])
            bands[cell_name(cell)] = [dict(n=n, outside_local_theory=(n / d) / d < T.LOCAL_MIN,
                                           **run.band("bands", cell, (n / d) / kr)) for n in (1, 2, 3)]
        out = compile_out(run, gate_res, bands, peaks)
        T._write(OUT, out)
    except _Stop as stop:
        rep.close(state="paused", message=f"{stop}: {len(ckpt)} searches in the checkpoint")
        print(f"stopped ({stop}) with {len(ckpt)} searches in the checkpoint; run again to continue", flush=True)
        return 3 if str(stop) == "pause" else 0
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    rep.close(state="finished", message=f"Saved {OUT.name}; gate pass")
    print(f"saved {OUT}", flush=True)
    return 0




# ----------------------------------------------------------------------------------------------- diagnostic
DIAG_OUT = FINDINGS / "t151_interex_points_diagnostic.json"


def diagnose() -> dict:
    """After --run: (1) the unmagnetised hole at 3 mTorr eta 0, k rho_e 0.194 (fastest_root reported a complete
    inventory with no root): Muller from the root interpolated between the neighbours, fastest_root re-run with
    three spans and at four nearby wavenumbers; (2) the two magnetised dips (5 mTorr eta 0 at k rho_i 13.8, 8 mTorr
    eta 0 at 20.5): Muller from the interpolated guess and a single-stage search from 0.03 Omega_i; (3) the
    unmagnetised root followed in eta from 0 to the INTEREX value (steps of 0.01, Muller) at the measured
    wavenumber of each fill and at k rho_e 0.106 for 3 mTorr, against the search result at that eta."""
    res = json.loads(OUT.read_text(encoding="utf-8"))
    cell_rows = {(c["fill"], c["eta_i"]): c for c in res["cells"]}
    out = {"test": "T-151 diagnostic", "date": dt.date.today().isoformat(),
           "script": "scripts/t151_interex_points.py --diag", "items": []}

    def guess_between(rows, b):
        lo = max((r for r in rows if r["b"] < b and r["gamma_over_Om"] > 0), key=lambda r: r["b"])
        hi = min((r for r in rows if r["b"] > b and r["gamma_over_Om"] > 0), key=lambda r: r["b"])
        t = math.log(b / lo["b"]) / math.log(hi["b"] / lo["b"])
        return complex(lo["wr_over_Om"] + t * (hi["wr_over_Om"] - lo["wr_over_Om"]),
                       lo["gamma_over_Om"] + t * (hi["gamma_over_Om"] - lo["gamma_over_Om"])), lo, hi

    def muller(p, b, w_om):
        om = p.omega_ci
        f = lambda z: L.dispersion(p, b, z)   # noqa: E731
        z, ok = polish_zero(f, w_om * om, 0.2 * max(abs(w_om.imag), 0.05) * om)
        return {"gamma_over_Om": z.imag / om, "wr_over_Om": z.real / om, "wr_over_kVE": z.real / p.k_ve(b),
                "converged": bool(ok), "abs_D": abs(f(z))}

    # (1) unmagnetised hole
    cell = (0, 0.0)
    c = cell_rows[("3 mTorr", 0.0)]
    p = params(cell, "unmagnetised")
    om = p.omega_ci
    b = FILLS[0]["k_rho_e_measured"] * math.sqrt(2.0)
    g, lo, hi = guess_between(c["rows_unmagnetised"], b)
    item = {"what": "unmagnetised hole, 3 mTorr eta 0, k rho_e 0.194", "b": b, "guess": [g.real, g.imag],
            "neighbours": [[lo["k_rho_e"], lo["gamma_over_Om"]], [hi["k_rho_e"], hi["gamma_over_Om"]]],
            "muller_from_guess": muller(p, b, g), "fastest_root": [], "nearby": []}
    for span in (None, (-0.25, 1.25), (-0.75, 1.25)):
        w, complete, n = L.fastest_root(p, b, re_span=span)
        item["fastest_root"].append({"span": span, "root": None if w is None else [w.real / om, w.imag / om],
                                     "complete": bool(complete), "n": int(n)})
    for k in (0.19, 0.192, 0.196, 0.198):
        w, complete, n = L.fastest_root(p, k * math.sqrt(2.0), re_span=(-0.75, 1.25))
        item["nearby"].append({"k_rho_e": k, "root": None if w is None else [w.real / om, w.imag / om],
                               "complete": bool(complete), "n": int(n)})
    out["items"].append(item)
    # (2) magnetised dips
    for fill, i in (("5 mTorr", 1), ("8 mTorr", 2)):
        c = cell_rows[(fill, 0.0)]
        rows = c["rows_magnetised"]
        cell = (i, 0.0)
        p = params(cell, "magnetised")
        om = p.omega_ci
        tgt = next(rows[j] for j in range(1, len(rows) - 1)
                   if rows[j]["gamma_over_Om"] < 0.5 * min(rows[j - 1]["gamma_over_Om"], rows[j + 1]["gamma_over_Om"])
                   and min(rows[j - 1]["gamma_over_Om"], rows[j + 1]["gamma_over_Om"]) > 0.05)
        b = tgt["b"]
        g, lo, hi = guess_between(rows, b)
        r = L.magnetised_roots(p, b, harmonic_floor=5e-4, deep=False, stage_floors=(0.03,), re_span=(-0.75, 1.25))
        out["items"].append({"what": f"magnetised dip, {fill} eta 0, k rho_i {tgt['k_rho_i']:.4g}", "b": b,
                             "recorded": tgt["all_roots"], "guess": [g.real, g.imag],
                             "neighbours": [[lo["k_rho_i"], lo["gamma_over_Om"]], [hi["k_rho_i"], hi["gamma_over_Om"]]],
                             "muller_from_guess": muller(p, b, g),
                             "single_stage_from_0.03": [[z.real / om, z.imag / om] for z in r.roots],
                             "single_stage_complete": bool(r.complete)})
    # (3) eta continuation, unmagnetised
    for i, k_rho_e in ((0, FILLS[0]["k_rho_e_measured"]), (0, 0.106), (1, FILLS[1]["k_rho_e_measured"]),
                       (2, FILLS[2]["k_rho_e_measured"])):
        f = FILLS[i]
        b = k_rho_e * math.sqrt(2.0)
        p0 = params((i, 0.0), "unmagnetised")
        om = p0.omega_ci
        w0, _, _ = L.fastest_root(p0, b, re_span=T.lw_span(0.0))
        if w0 is None:                                           # the hole: start from the Muller root of item 1
            w0 = complex(out["items"][0]["muller_from_guess"]["wr_over_Om"],
                         out["items"][0]["muller_from_guess"]["gamma_over_Om"]) * om
        path = [{"eta": 0.0, "gamma_over_Om": w0.imag / om, "wr_over_Om": w0.real / om}]
        w = w0
        n = int(round(f["eta"] / 0.01))
        for j in range(1, n + 1):
            eta = f["eta"] * j / n
            p = L.with_(p0, eta_e=eta, eta_i=eta)
            fz = lambda z, p=p: L.dispersion(p, b, z)   # noqa: E731
            w, ok = polish_zero(fz, w, 0.2 * max(abs(w.imag), 0.05 * om))
            path.append({"eta": eta, "gamma_over_Om": w.imag / om, "wr_over_Om": w.real / om, "converged": bool(ok),
                         "abs_D": abs(fz(w))})
        pe = params((i, f["eta"]), "unmagnetised")
        ws, complete, nr = L.fastest_root(pe, b, re_span=T.lw_span(f["eta"]))
        out["items"].append({"what": f"eta continuation, unmagnetised, {f['fill']}, k rho_e {k_rho_e:g}", "b": b,
                             "path": path, "end": path[-1],
                             "search_at_end": None if ws is None else [ws.real / om, ws.imag / om],
                             "search_complete": bool(complete), "search_n": int(nr)})
    return out
def _write_partial(run: Runner, gate_res: dict) -> None:
    T._write(OUT, {"test": "T-151", "partial": True, "gate": gate_res})


if __name__ == "__main__":
    sys.exit(main())
