"""T-139 local stability map of the flute drift family (lower-hybrid drift and drift-cyclotron).

Scans the kernel src/opentrap/disp_lhd.py (commit 509993c; validated by tests/test_disp_lhd.py) over the stages
fixed by the director (notes/t139_prediction.md, the T-139 brief):

  A  model (a), unmagnetised ions: tau 1, sigma (100, 2), beta_i (0, 0.5), drift linspace(0.10, 1.00, 19),
     b geomspace(0.05, 6, 48)
  B  model (b), magnetised ions, the two shell points: tau 1, beta_i 0.5, sigma 2, drift (0.101, 0.032),
     b geomspace(0.06, 2.0, 72), deep everywhere, harmonic floor 1e-4
  C  model (b), beta 0: tau 1, beta_i 0, sigma (100, 2), 12 drifts 0.020..0.13, b geomspace(0.1, 4.0, 150), deep
     everywhere, harmonic floor 5e-4
  D  model (b), beta 1: tau 1, beta_i 0.5, sigma (100, 2), 7 drifts 0.025..0.101, b as B; deep where
     k V_E / Omega_i <= 6.5, harmonic floor 1e-4; sigma 2 at drifts 0.101 and 0.032 are taken from B
  E  model (b) map: tau 1, sigma 2, beta_i (0.05, 0.15, 0.5, 1, 2), 10 drifts 0.032..0.60, b geomspace(0.06, 3, 40),
     deep where k V_E / Omega_i <= 4, harmonic floor 5e-4
  F  measured machines (findings/frc_measured_corner.json rows with a drift and T_e/T_i): tau = T_e/T_i, total
     beta 1, sigma 100; model (a) on the A grid, model (b) on the E grid with deep off.  A quoted range is run
     at both ends (each combination of drift and tau ends).

Second run (director, 23:10, same checkpoint), run in the order Fa, H, G, I, J, K:
  Fa F model (a) only (the rest of the A grid); F model (b) is left as it stands
  H  beta 0 threshold refinement: tau 1, beta_i 0, sigma (100, 2), drift 0.041..0.049 step 0.001 (not 0.045), C grid,
     deep, harmonic floor 5e-4
  G  beta 0 upward in b: tau 1, beta_i 0, sigma (100, 2), drift (0.030, 0.035, 0.040, 0.045, 0.085), the 24 points of
     geomspace(4, 8, 25) above 4, deep, harmonic floor 5e-4
  I  shell points at other beta: tau 1, sigma 2, drift 0.032 with beta_i (0.05, 0.10, 0.15, 0.25, 0.35), drift 0.101
     with beta_i (0.05, 0.15), B grid, deep everywhere at 0.032, deep where k V_E / Omega_i <= 6.5 at 0.101,
     harmonic floor 1e-4
  J  shell points at tau 1.25: sigma 2, (0.101, 0.4444), (0.032, 0.4444), (0.032, 0.1333), B grid, rules as I
  K  beta 1 upward in b: tau 1, beta_i 0.5, sigma (100, 2), drift (0.025, 0.032), the 6 points of geomspace(2, 3, 7)
     above 2, deep, harmonic floor 1e-4
  K2 (third run) sigma 2, tau 1, drift 0.032, beta_i 0.10 on the K grid, deep, harmonic floor 1e-4
  L  (Council 13 Round 1, point 1) magnetised ions at the layer's own density ratio: tau 1, sigma = SIGMA_PER_BETA *
     beta (beta = 2 beta_i; T_i 60 keV, T_e 58.8 keV), rows beta (0.1, 0.3, 0.5, 1, 2, 4), stage E's drifts; cells with
     beta * drift / 2 > 0.3 are not run (outside the first-order range); b = stage E's grid extended down by three of
     its own steps to k rho_i < 2; deep where k V_E / Omega_i <= DEEP_L, else stage floors (0.3, 0.03, 0.003) with deep
     off; harmonic floor 5e-4; rows beta 1, 2, 4 first; one task per (set, b)
  --stages takes letters or comma-separated tokens; the tasks run in the order given; "Fa" is stage F, model (a) only.

Deuterium mass ratio throughout.  Parallel unit: one (stage, model, tau, b) with the parameter sets looped inside
(the ion tables depend only on b sqrt(m_i / (m_e tau)) and are cached per process).  One checkpoint line per
finished (stage, set, b), streamed back from the workers as each search ends.

Run:     .venv/Scripts/pythonw.exe scripts/t139_stability_map.py > logs/t139_stability_map.log 2>&1
Options: --stages A,B,..  --workers N  --stop-at HH:MM (optional)  --smoke  --fresh  --compile
Output:  findings/t139_stability_map.json (compiled from findings/t139_stability_map.checkpoint.jsonl).
Reports to the Run Console, honours PAUSE, lowest priority; workers run in opentrap.govpool.GovernedPool, so
a change of the PC-usage level freezes or thaws workers at once.  --stop-at HH:MM is optional (no default).
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

_HERE = Path(__file__).resolve().parent
ROOT = _HERE.parent
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

OUT_JSON = ROOT / "findings" / "t139_stability_map.json"
CORNER_JSON = ROOT / "findings" / "frc_measured_corner.json"
KERNEL_FILES = ("src/opentrap/disp_lhd.py", "src/opentrap/rootfind.py")

GRID_A = np.geomspace(0.05, 6.0, 48)
GRID_B = np.geomspace(0.06, 2.0, 72)
GRID_C = np.geomspace(0.1, 4.0, 150)
GRID_E = np.geomspace(0.06, 3.0, 40)
GRID_G = np.geomspace(4.0, 8.0, 25)[1:]
GRID_K = np.geomspace(2.0, 3.0, 7)[1:]
_E_STEP = (3.0 / 0.06) ** (1.0 / 39.0)
GRID_L = np.concatenate((0.06 * _E_STEP ** np.arange(-3, 0), GRID_E))    # E's 40 points plus 3 below (k rho_i 1.9)
GRIDS = {"A": GRID_A, "B": GRID_B, "C": GRID_C, "E": GRID_E, "G": GRID_G, "K": GRID_K, "L": GRID_L}
STAGE_ORDER = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "K2", "L"]

DRIFT_A = [round(float(x), 6) for x in np.linspace(0.10, 1.00, 19)]
DRIFT_B = [0.101, 0.032]
DRIFT_C = [0.020, 0.025, 0.030, 0.035, 0.040, 0.045, 0.050, 0.060, 0.070, 0.085, 0.101, 0.13]
DRIFT_D = [0.025, 0.032, 0.040, 0.050, 0.063, 0.080, 0.101]
DRIFT_E = [0.032, 0.05, 0.08, 0.101, 0.13, 0.17, 0.22, 0.30, 0.40, 0.60]
BETA_E = [0.05, 0.15, 0.5, 1.0, 2.0]
DRIFT_H = [round(0.040 + 0.001 * i, 3) for i in range(11) if round(0.040 + 0.001 * i, 3) not in DRIFT_C]
DRIFT_G = [0.030, 0.035, 0.040, 0.045, 0.085]
SETS_I = [(0.032, bi) for bi in (0.05, 0.10, 0.15, 0.25, 0.35)] + [(0.101, bi) for bi in (0.05, 0.15)]
SETS_J = [(0.101, 0.4444), (0.032, 0.4444), (0.032, 0.1333)]
DRIFT_K = [0.025, 0.032]
SETS_K2 = [(0.032, 0.10)]
SIGMA_PER_BETA = 511.0 / (2.0 * (60.0 + 58.8))   # sigma = beta m_e c^2 / (2 (T_e + T_i)), keV: 2.1507 per unit beta
BETA_L = [1.0, 2.0, 4.0, 0.1, 0.3, 0.5]          # run order: the decision-relevant high-beta rows first
DRIFT_L = DRIFT_E
L_RANGE = 0.3                                    # first-order range: rho_i / L_B = beta drift / 2 at most this
DEEP_L = 12.0                                    # deep search where k V_E / Omega_i <= DEEP_L
L_FLOORS_SHALLOW = (0.3, 0.03, 0.003)            # stage floors where the deep search does not run                  # sigma 2: stage I found growth at its top grid point (b 2)

# per-stage search rules: (harmonic_floor, deep rule as max k V_E / Omega_i for the deep stage, None = always)
GRACE_S = 600                 # after a stop request, in-flight searches get this long before the workers are terminated
RULES = {"B": (1e-4, None), "C": (5e-4, None), "D": (1e-4, 6.5), "E": (5e-4, 4.0), "F": (5e-4, -1.0),
         "G": (5e-4, None), "H": (5e-4, None), "I": (1e-4, 6.5), "J": (1e-4, 6.5), "K": (1e-4, None),
         "K2": (1e-4, None), "L": (5e-4, DEEP_L)}
DEEP_ALWAYS_DRIFT = {"I": 0.032, "J": 0.032}     # in I and J the drift-0.032 sets are deep everywhere


# ----------------------------------------------------------------------------------------------- parameter sets
def _set(stage, model, drift, tau, beta_i, sigma, grid, label=None):
    return {"stage": stage, "model": model, "drift": float(drift), "tau": float(tau), "beta_i": float(beta_i),
            "sigma": float(sigma), "grid": grid, "label": label}


def set_key(s: dict) -> str:
    lab = f"|{s['label']}" if s.get("label") else ""
    return f"{s['stage']}|{s['model']}|d{s['drift']:g}|t{s['tau']:.6g}|bi{s['beta_i']:.6g}|s{s['sigma']:g}{lab}"


def line_key(s: dict, ib: int) -> str:
    return f"{set_key(s)}|b{ib:03d}"


def corner_rows() -> tuple[list[dict], list[dict]]:
    """Rows of frc_measured_corner.json with a drift and T_e/T_i value; (used, unused) with reasons."""
    d = json.loads(CORNER_JSON.read_text(encoding="utf-8"))
    used, unused = [], []
    for r in d["records"]:
        q = r.get("q", {})
        drift = (q.get("drift") or {}).get("value")
        tau = (q.get("Te_over_Ti") or {}).get("value")
        if drift is None or tau is None:
            why = []
            if drift is None:
                why.append("no drift")
            if tau is None:
                why.append("no Te_over_Ti")
            unused.append({"id": r["id"], "reason": ", ".join(why)})
            continue
        used.append({"id": r["id"], "machine": r.get("machine"), "drift": drift, "Te_over_Ti": tau,
                     "drift_kind": q["drift"].get("kind"), "Te_over_Ti_kind": q["Te_over_Ti"].get("kind"),
                     "Te_over_Ti_alt_not_used": (q.get("Te_over_Ti_alt") or {}).get("value"),
                     "A_on_file": (q.get("A") or {}).get("value")})
    return used, unused


def _ends(v):
    return [float(v[0]), float(v[1])] if isinstance(v, (list, tuple)) else [float(v)]


def parse_stages(text: str) -> list[str]:
    """'Fa,H,G' or 'ABCDEF' -> ordered tokens; 'Fa' = stage F, model (a) only."""
    toks = []
    for part in text.replace(" ", "").split(","):
        if part in ("Fa", "FA", "fa"):
            toks.append("Fa")
            continue
        if part.upper() == "K2":
            toks.append("K2")
            continue
        if part.upper() == "L":
            toks.append("L")
            continue
        for c in part.upper():
            if c in STAGE_ORDER and c not in toks:
                toks.append(c)
    return toks


def all_sets(stages) -> list[dict]:
    if isinstance(stages, str):
        stages = parse_stages(stages) if "," in stages or "Fa" in stages else list(stages)
    out = []
    for tok in stages:
        out += _stage_sets(tok)
    return out


def _stage_sets(stages: str) -> list[dict]:
    out = []
    if "A" in stages:
        for sigma in (100.0, 2.0):
            for beta_i in (0.0, 0.5):
                for d in DRIFT_A:
                    out.append(_set("A", "a", d, 1.0, beta_i, sigma, "A"))
    if "B" in stages:
        for d in DRIFT_B:
            out.append(_set("B", "b", d, 1.0, 0.5, 2.0, "B"))
    if "C" in stages:
        for sigma in (100.0, 2.0):
            for d in DRIFT_C:
                out.append(_set("C", "b", d, 1.0, 0.0, sigma, "C"))
    if "D" in stages:
        for sigma in (100.0, 2.0):
            for d in DRIFT_D:
                if sigma == 2.0 and d in DRIFT_B:
                    continue                      # taken from stage B (same parameters, same grid, deeper search)
                out.append(_set("D", "b", d, 1.0, 0.5, sigma, "B"))
    if "E" in stages:
        for beta_i in BETA_E:
            for d in DRIFT_E:
                out.append(_set("E", "b", d, 1.0, beta_i, 2.0, "E"))
    if "F" in stages:
        used, _ = corner_rows()
        for r in used:
            for d in _ends(r["drift"]):
                for tau in _ends(r["Te_over_Ti"]):
                    lab = f"{r['id']}"
                    beta_i = 1.0 / (1.0 + tau)
                    out.append(_set("F", "a", d, tau, beta_i, 100.0, "A", lab))
                    out.append(_set("F", "b", d, tau, beta_i, 100.0, "E", lab))
    if stages == "Fa":
        out = [s for s in _stage_sets("F") if s["model"] == "a"]
    if stages == "H":
        for sigma in (100.0, 2.0):
            for d in DRIFT_H:
                out.append(_set("H", "b", d, 1.0, 0.0, sigma, "C"))
    if stages == "G":
        for sigma in (100.0, 2.0):
            for d in DRIFT_G:
                out.append(_set("G", "b", d, 1.0, 0.0, sigma, "G"))
    if stages == "I":
        for d, bi in SETS_I:
            out.append(_set("I", "b", d, 1.0, bi, 2.0, "B"))
    if stages == "J":
        for d, bi in SETS_J:
            out.append(_set("J", "b", d, 1.25, bi, 2.0, "B"))
    if stages == "K":
        for sigma in (100.0, 2.0):
            for d in DRIFT_K:
                out.append(_set("K", "b", d, 1.0, 0.5, sigma, "K"))
    if stages == "L":
        for beta in BETA_L:
            for d in DRIFT_L:
                if beta * d / 2.0 > L_RANGE + 1e-12:
                    continue
                st = _set("L", "b", d, 1.0, beta / 2.0, SIGMA_PER_BETA * beta, "L")
                st["prio"] = 0 if beta >= 1.0 else 1
                out.append(st)
    if stages == "K2":
        for d, bi in SETS_K2:
            out.append(_set("K2", "b", d, 1.0, bi, 2.0, "K"))
    return out


def deep_for(s: dict, b: float) -> bool:
    from opentrap import disp_lhd as L
    rule = RULES[s["stage"]][1]
    if DEEP_ALWAYS_DRIFT.get(s["stage"]) == s["drift"]:
        return True
    if rule is None:
        return True
    if rule < 0:
        return False
    p = L.LayerParams(drift=s["drift"], tau=s["tau"], beta_i=s["beta_i"], sigma=s["sigma"], ions="magnetised")
    return p.k_ve(b) / p.omega_ci <= rule


def prior_cost(s: dict, b: float) -> float:
    """Rough seconds for one search (for the ETA only)."""
    if s["model"] == "a":
        return 0.3
    m = 3670.48
    kvo = b * s["drift"] / math.sqrt(2.0 * s["tau"]) * math.sqrt(m)
    b_i = b * math.sqrt(m / s["tau"])
    base = 0.5 + 0.3 * kvo * (1.0 + b_i / 60.0)
    if deep_for(s, b):
        base *= 3.0 if s["beta_i"] == 0.0 else 4.0 + 30.0 * b ** 3 * s["drift"] / 0.1
    return base


# ----------------------------------------------------------------------------------------------- worker
def _f(x, nd=8):
    if x is None:
        return None
    x = float(x)
    return round(x, nd) if math.isfinite(x) else None


def search_one(s: dict, b: float) -> dict:
    from opentrap import disp_lhd as L
    t0, c0 = time.perf_counter(), time.process_time()
    ions = "unmagnetised" if s["model"] == "a" else "magnetised"
    p = L.LayerParams(drift=s["drift"], tau=s["tau"], beta_i=s["beta_i"], sigma=s["sigma"], ions=ions)
    om = p.omega_ci
    rec = {"stage": s["stage"], "model": s["model"], "label": s.get("label"), "drift": s["drift"], "tau": s["tau"],
           "beta_i": s["beta_i"], "sigma": s["sigma"], "b": _f(b, 10), "k_rho_i": _f(p.k_rho_i(b), 8),
           "kVE_over_Om": _f(p.k_ve(b) / om, 8)}
    try:
        if s["model"] == "a":
            w, complete, n = L.fastest_root(p, b)
            rec.update(n_roots=n, complete=bool(complete), deep=None, floor=None, n_evals=None)
        else:
            hf = RULES[s["stage"]][0]
            deep = deep_for(s, b)
            floors = L_FLOORS_SHALLOW if (s["stage"] == "L" and not deep) else (0.3, 0.03)
            r = L.magnetised_roots(p, b, harmonic_floor=hf, deep=deep, stage_floors=floors)
            w = r.omega
            rec.update(n_roots=len(r.roots), complete=bool(r.complete), deep=bool(r.deep), floor=_f(r.floor),
                       n_evals=int(r.n_evals), deep_requested=deep, harmonic_floor=hf,
                       other_roots=[[_f(z.real / om, 7), _f(z.imag / om, 9)] for z in r.roots if z != r.omega][:8])
        rec["wr_over_Om"] = None if w is None else _f(w.real / om, 7)
        rec["gamma_over_Om"] = None if w is None else float(f"{w.imag / om:.6e}")   # significant digits: weak growth
    except Exception as exc:                       # recorded, not fatal: the line says what happened
        rec.update(error=f"{type(exc).__name__}: {exc}", wr_over_Om=None, gamma_over_Om=None, complete=False)
    rec["seconds"] = round(time.perf_counter() - t0, 3)
    rec["cpu_s"] = round(time.process_time() - c0, 3)
    return rec


def run_task(task: dict) -> list:
    """One (stage, model, tau, b): loop over the parameter sets still to do; stream each finished line.

    Runs in a GovernedPool worker (lowest priority, frozen and thawed by the pool as the PC-usage level
    changes).  Each line goes to the parent at once with govpool.emit; the full list is also returned."""
    from opentrap import disp_lhd as L
    from opentrap.govpool import emit
    L._ION_CACHE.clear()          # one b per task: hold one ion table per worker (up to ~100 MB at low tau, large b)
    out = []
    b = task["b"]
    for key, s in task["sets"]:
        rec = search_one(s, b)
        out.append((key, rec))
        emit((key, rec))
    return out


# ----------------------------------------------------------------------------------------------- tasks
def build_tasks(sets: list[dict], smoke: bool, order_tokens: list[str] | None = None) -> list[dict]:
    """Tasks in the order of the stage tokens given (default A..K), small b first inside a stage."""
    order_tokens = order_tokens or list(STAGE_ORDER)
    rank = {("F" if t == "Fa" else t): i for i, t in enumerate(order_tokens)}
    groups: dict[tuple, dict] = {}
    for s in sets:
        grid = GRIDS[s["grid"]]
        idx = [0, 1] if smoke else range(len(grid))
        for ib in idx:
            b = float(grid[ib])
            per_set = s["stage"] == "L"                     # long deep searches: one task per (set, b)
            gk = (rank.get(s["stage"], STAGE_ORDER.index(s["stage"]) + 100), s.get("prio", 0), ib, s["model"],
                  s["tau"], s["grid"], set_key(s) if per_set else "")
            if gk not in groups:
                key = line_key(s, ib) if per_set else f"{s['stage']}|{s['model']}|t{s['tau']:.6g}|g{s['grid']}|b{ib:03d}"
                groups[gk] = {"key": key, "stage": s["stage"], "b": b, "ib": ib, "sets": []}
            groups[gk]["sets"].append((line_key(s, ib), s))
    order = sorted(groups, key=lambda g: g[:3])     # stage, priority class, then small b first (stable otherwise)
    return [groups[g] for g in order]


# ----------------------------------------------------------------------------------------------- compile
def _git(*args) -> str | None:
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, timeout=20,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout.strip() or None
    except Exception:
        return None


def _intervals(bs, gs):
    out, cur = [], None
    for b, g in zip(bs, gs):
        if g is not None and g > 0.0:
            cur = [b, b] if cur is None else [cur[0], b]
        else:
            if cur is not None:
                out.append(cur)
            cur = None
    if cur is not None:
        out.append(cur)
    return out


def summarise_set(s: dict, lines: list[dict], n_grid: int) -> dict:
    lines = sorted(lines, key=lambda r: r["b"])
    bs = [r["b"] for r in lines]
    gs = [r.get("gamma_over_Om") for r in lines]
    best = None
    for r in lines:
        g = r.get("gamma_over_Om")
        if g is not None and (best is None or g > best["gamma_over_Om"]):
            best = r
    floors = [r["floor"] for r in lines if r.get("floor") is not None]
    roots_jump = []
    for r0, r1 in zip(lines, lines[1:]):
        if r0.get("n_roots") is not None and r1.get("n_roots") is not None and abs(r1["n_roots"] - r0["n_roots"]) >= 2:
            roots_jump.append([r0["b"], r1["b"], r0["n_roots"], r1["n_roots"]])
    top_rising = False
    if len(gs) >= 3 and len(lines) == n_grid and gs[-1] is not None and gs[-1] > 0.0:
        g2 = gs[-2] if gs[-2] is not None else -math.inf
        top_rising = gs[-1] >= g2
    out = {
        "stage": s["stage"], "model": s["model"], "label": s.get("label"), "drift": s["drift"], "tau": s["tau"],
        "beta_i": s["beta_i"], "beta_total": round(s["beta_i"] * (1.0 + s["tau"]), 6), "sigma": s["sigma"],
        "b_done": len(lines), "b_total": n_grid, "b_max_searched": bs[-1] if bs else None,
        "b_grid_max": None if n_grid == 2 else float(GRIDS[s["grid"]][-1]),
        "b_missing": [] if n_grid == 2 else [round(float(x), 6) for x in GRIDS[s["grid"]]
                                             if all(abs(x - b) > 1e-9 * x for b in bs)],
        "peak_gamma_over_Om": None if best is None else best["gamma_over_Om"],
        "peak_b": None if best is None else best["b"],
        "peak_k_rho_i": None if best is None else best["k_rho_i"],
        "peak_wr_over_Om": None if best is None else best["wr_over_Om"],
        "peak_kVE_over_Om": None if best is None else best["kVE_over_Om"],
        "unstable": any(g is not None and g > 0.0 for g in gs),
        "unstable_b_intervals": _intervals(bs, gs),
        "lowest_floor_searched": min(floors) if floors else None,
        **_search_bounds(lines),
        "deep_points": sum(1 for r in lines if r.get("deep")),
        "all_complete": all(bool(r.get("complete")) for r in lines),
        "incomplete_b": [r["b"] for r in lines if not r.get("complete")],
        "errors": [[r["b"], r["error"]] for r in lines if r.get("error")],
        "root_count_jumps": roots_jump,
        "growth_at_top_of_grid_rising": top_rising,
        "seconds": round(sum(r.get("seconds", 0.0) for r in lines), 1),
        "cpu_s": round(sum(r.get("cpu_s", 0.0) for r in lines), 1),
    }
    if s["model"] == "a":
        out["note"] = "model (a): best root may be damped (negative gamma) when nothing grows"
    return out


def _search_bounds(lines: list[dict]) -> dict:
    """How far each wavenumber was searched, and the largest growth the set could have missed by its search rule.

    A wavenumber with a root found has its fastest root known (stages run from the top down).  One with none
    found could hide a root below its own floor: the near-axis (deep) search floor is the harmonic floor, a
    shallow search's floor is its last stage floor.  The bound is the largest such floor over the grid (sampling
    between grid points is a separate matter)."""
    mb = [r for r in lines if r.get("model") == "b" or r.get("deep") is not None]
    if not mb:
        return {}
    axis = [r for r in mb if r.get("deep")]
    shallow = [r for r in mb if not r.get("deep")]
    hidden = [r["floor"] for r in mb if r.get("gamma_over_Om") is None and r.get("floor") is not None]
    return {"n_b_searched_to_axis": len(axis), "n_b_searched_to_floor_only": len(shallow),
            "floor_of_floor_only_searches": max((r["floor"] for r in shallow if r.get("floor") is not None), default=None),
            "max_growth_possibly_missed": max(hidden) if hidden else None}


def cell_text(summ: dict) -> str:
    """Peak growth, or the bound below which the search rule could have missed growth (never a bare dash)."""
    g, bound = summ.get("peak_gamma_over_Om"), summ.get("max_growth_possibly_missed")
    if summ.get("b_done", 0) == 0:
        return "not searched"
    part = "" if summ.get("b_done") == summ.get("b_total") else f" [{summ['b_done']}/{summ['b_total']} b]"
    if g is None:
        return f"<{bound:.2g}{part}" if bound is not None else f"none{part}"
    if bound is not None and g < bound:
        return f"{g:.3g} (could miss <{bound:.2g}){part}"
    return f"{g:.3g}{part}"


def _crossing(drifts, peaks, level=1.0):
    pts = [(d, g) for d, g in zip(drifts, peaks) if g is not None]
    if not pts:
        return None
    if all(g < level for _, g in pts):
        return "above range"
    if pts[0][1] >= level:
        return "below range"
    for (d0, g0), (d1, g1) in zip(pts, pts[1:]):
        if g0 < level <= g1:
            if g0 > 0.0:
                t = (math.log(level) - math.log(g0)) / (math.log(g1) - math.log(g0))
            else:
                t = (level - g0) / (g1 - g0)
            return round(d0 + t * (d1 - d0), 5)
    return None


def compile_results(ckpt_path: Path, out_path: Path, stages: str, smoke: bool, run_meta: dict | None = None) -> dict:
    recs = {}
    if ckpt_path.exists():
        for line in ckpt_path.read_text(encoding="utf-8").splitlines():
            try:
                obj = json.loads(line)
            except ValueError:
                continue
            if "key" in obj:
                recs[obj["key"]] = obj["value"]
    sets = all_sets(STAGE_ORDER)
    by_set: dict[str, list] = {}
    for k, v in recs.items():
        by_set.setdefault(k.rsplit("|", 1)[0], []).append(v)
    n_of = lambda s: 2 if smoke else len(GRIDS[s["grid"]])   # noqa: E731
    summaries = {set_key(s): summarise_set(s, by_set.get(set_key(s), []), n_of(s)) for s in sets}
    # D at sigma 2 for the drifts of B: B's lines
    for d in DRIFT_B:
        sb = _set("B", "b", d, 1.0, 0.5, 2.0, "B")
        sd = _set("D", "b", d, 1.0, 0.5, 2.0, "B")
        summ = dict(summaries[set_key(sb)])
        summ.update(stage="D", reused_from=set_key(sb))
        summaries[set_key(sd)] = summ
    res: dict = {"sets": summaries}

    # stage A tables and crossings
    tabA = {}
    for sigma in (100.0, 2.0):
        for beta_i in (0.0, 0.5):
            rows = [summaries[set_key(_set("A", "a", d, 1.0, beta_i, sigma, "A"))] for d in DRIFT_A]
            tabA[f"sigma {sigma:g}, beta_i {beta_i:g} (beta {2 * beta_i:g})"] = {
                "drift": DRIFT_A, "peak_gamma_over_Om": [r["peak_gamma_over_Om"] for r in rows],
                "peak_b": [r["peak_b"] for r in rows], "b_done": [r["b_done"] for r in rows],
                "drift_where_peak_equals_Omega_i": _crossing(DRIFT_A, [r["peak_gamma_over_Om"] for r in rows]),
                "all_complete": all(r["all_complete"] for r in rows)}
    res["stage_A"] = tabA

    def thresholds(stage, drifts, beta_i):
        out = {}
        for sigma in (100.0, 2.0):
            rows = [summaries[set_key(_set(stage, "b", d, 1.0, beta_i, sigma, "B" if stage == "D" else "C"))]
                    for d in drifts]
            grow = [d for d, r in zip(drifts, rows) if r["unstable"]]
            none = [d for d, r in zip(drifts, rows) if not r["unstable"] and r["b_done"] == r["b_total"]]
            out[f"sigma {sigma:g}"] = {
                "drift": drifts, "peak_gamma_over_Om": [r["peak_gamma_over_Om"] for r in rows],
                "peak_b": [r["peak_b"] for r in rows], "peak_k_rho_i": [r["peak_k_rho_i"] for r in rows],
                "b_done": [r["b_done"] for r in rows], "all_complete": [r["all_complete"] for r in rows],
                "lowest_floor": [r["lowest_floor_searched"] for r in rows],
                "lowest_drift_with_growth": min(grow) if grow else None,
                "highest_drift_fully_searched_without_growth": max(none) if none else None}
        return out
    res["stage_C_threshold_beta0"] = thresholds("C", DRIFT_C, 0.0)
    res["stage_D_threshold_beta1"] = thresholds("D", DRIFT_D, 0.5)
    res["stage_B_shell_points"] = {f"drift {d:g}": summaries[set_key(_set("B", "b", d, 1.0, 0.5, 2.0, "B"))]
                                   for d in DRIFT_B}
    res["stage_E_map"] = {
        "rows_beta_i": BETA_E, "cols_drift": DRIFT_E,
        "peak_gamma_over_Om": [[summaries[set_key(_set("E", "b", d, 1.0, bi, 2.0, "E"))]["peak_gamma_over_Om"]
                                for d in DRIFT_E] for bi in BETA_E],
        "peak_b": [[summaries[set_key(_set("E", "b", d, 1.0, bi, 2.0, "E"))]["peak_b"] for d in DRIFT_E]
                   for bi in BETA_E],
        "b_done": [[summaries[set_key(_set("E", "b", d, 1.0, bi, 2.0, "E"))]["b_done"] for d in DRIFT_E]
                   for bi in BETA_E],
        "all_complete": [[summaries[set_key(_set("E", "b", d, 1.0, bi, 2.0, "E"))]["all_complete"] for d in DRIFT_E]
                         for bi in BETA_E]}
    eset = lambda d, bi: summaries[set_key(_set("E", "b", d, 1.0, bi, 2.0, "E"))]   # noqa: E731
    res["stage_E_map"]["cell_text"] = [[cell_text(eset(d, bi)) for d in DRIFT_E] for bi in BETA_E]
    for f_ in ("n_b_searched_to_axis", "n_b_searched_to_floor_only", "floor_of_floor_only_searches",
               "max_growth_possibly_missed"):
        res["stage_E_map"][f_] = [[eset(d, bi).get(f_) for d in DRIFT_E] for bi in BETA_E]
    res["stage_E_map"]["note"] = ("sigma held at 2 (Council 13: the layer has sigma = 2.15 beta); deep search only where "
                                  "k V_E/Omega_i <= 4, floor 0.03 elsewhere; cell_text gives the bound where nothing "
                                  "was found. Superseded by stage L.")
    try:
        ma = json.loads((ROOT / "findings" / "t139_model_a_map_local_sigma.json").read_text(encoding="utf-8"))
        ma_rows = {(round(r["beta"], 6), round(r["drift"], 6)): r for r in ma["rows"]}
    except Exception:
        ma_rows = {}
    betas_sorted = sorted(BETA_L)
    tabL = {"rows_beta": betas_sorted, "cols_drift": DRIFT_L, "sigma_per_beta": SIGMA_PER_BETA, "deep_limit_kVE_over_Om": DEEP_L,
            "cells": {}, "cell_text": [], "stage_E_cell_text_beta_i_equal": [], "model_a_local_sigma": []}
    for beta in betas_sorted:
        row_t, row_e, row_a = [], [], []
        for d in DRIFT_L:
            cname = f"beta {beta:g}, drift {d:g}"
            a_row = ma_rows.get((round(beta, 6), round(d, 6)))
            a_val = None if a_row is None else a_row.get("gamma_over_Om")
            e_s = eset(d, beta / 2.0) if (beta / 2.0) in BETA_E else None
            if beta * d / 2.0 > L_RANGE + 1e-12:
                tabL["cells"][cname] = {"status": "not run: outside first-order range", "beta_drift_over_2": beta * d / 2.0,
                                        "model_a_local_sigma": a_val}
                row_t.append("not run: outside first-order range")
            else:
                sl = summaries[set_key(_set("L", "b", d, 1.0, beta / 2.0, SIGMA_PER_BETA * beta, "L"))]
                cell = {k: sl.get(k) for k in ("peak_gamma_over_Om", "peak_b", "peak_k_rho_i", "peak_wr_over_Om",
                                               "peak_kVE_over_Om", "unstable_b_intervals", "b_done", "b_total",
                                               "n_b_searched_to_axis", "n_b_searched_to_floor_only",
                                               "floor_of_floor_only_searches", "max_growth_possibly_missed",
                                               "all_complete", "incomplete_b", "errors", "root_count_jumps",
                                               "growth_at_top_of_grid_rising")}
                cell["sigma"] = SIGMA_PER_BETA * beta
                cell["cell_text"] = cell_text(sl)
                cell["model_a_local_sigma"] = a_val
                if e_s is not None:
                    cell["stage_E_sigma2"] = {"peak_gamma_over_Om": e_s["peak_gamma_over_Om"], "cell_text": cell_text(e_s),
                                              "max_growth_possibly_missed": e_s.get("max_growth_possibly_missed")}
                    gl, ge = sl["peak_gamma_over_Om"], e_s["peak_gamma_over_Om"]
                    if gl is not None and ge is not None and gl > 0 and ge > 0:
                        cell["L_over_E"] = gl / ge
                    elif (gl is None) != (ge is None):
                        cell["L_over_E"] = "growth in one only"
                tabL["cells"][cname] = cell
                row_t.append(cell["cell_text"])
            row_e.append(None if e_s is None else cell_text(e_s))
            row_a.append(a_val)
        tabL["cell_text"].append(row_t)
        tabL["stage_E_cell_text_beta_i_equal"].append(row_e)
        tabL["model_a_local_sigma"].append(row_a)
    tabL["note"] = ("stage E ran at sigma 2 with the same beta_i = beta/2 (row beta 0.5 has no E counterpart: E's "
                    "rows were beta_i 0.05, 0.15, 0.5, 1, 2, i.e. beta 0.1, 0.3, 1, 2, 4); model (a) from "
                    "findings/t139_model_a_map_local_sigma.json")
    res["stage_L_magnetised_local_sigma"] = tabL
    used, unused = corner_rows()
    tabF = []
    for s in all_sets("F"):
        if s["model"] != "a":
            continue
        sa = summaries[set_key(s)]
        sb = summaries[set_key(dict(s, model="b", grid="E"))]
        tabF.append({"id": s["label"], "drift": s["drift"], "tau": s["tau"], "beta_i": round(s["beta_i"], 6),
                     "model_a_peak_gamma_over_Om": sa["peak_gamma_over_Om"], "model_a_peak_b": sa["peak_b"],
                     "model_a_b_done": sa["b_done"], "model_a_complete": sa["all_complete"],
                     "model_b_peak_gamma_over_Om": sb["peak_gamma_over_Om"], "model_b_peak_b": sb["peak_b"],
                     "model_b_peak_wr_over_Om": sb["peak_wr_over_Om"], "model_b_lowest_floor": sb["lowest_floor_searched"],
                     "model_b_b_done": sb["b_done"], "model_b_complete": sb["all_complete"]})
    res["stage_F_measured"] = {"table": tabF, "rows_used": used, "rows_not_used": unused,
                               "rule": "a quoted range is run at both ends; tau = T_e/T_i (the file's Te_over_Ti), "
                                       "beta_i = 1/(1 + tau) for total beta 1, sigma 100, deuterium mass ratio"}
    # ---- second run: H, G, I, J, K
    def _row(summ, keys=("peak_gamma_over_Om", "peak_b", "peak_k_rho_i", "peak_wr_over_Om", "unstable_b_intervals",
                         "b_done", "b_total", "b_max_searched", "all_complete", "lowest_floor_searched")):
        return {k: summ[k] for k in keys}
    tabH = {}
    for sigma in (100.0, 2.0):
        drifts = sorted(set(DRIFT_C) | set(DRIFT_H))
        drifts = [d for d in drifts if 0.035 <= d <= 0.06]
        rows = []
        for d in drifts:
            st = "C" if d in DRIFT_C else "H"
            rows.append((d, st, summaries[set_key(_set(st, "b", d, 1.0, 0.0, sigma, "C"))]))
        grow = [d for d, _, r in rows if r["unstable"]]
        none = [d for d, _, r in rows if not r["unstable"] and r["b_done"] == r["b_total"]]
        below = [d for d in none if not grow or d < min(grow)]
        tabH[f"sigma {sigma:g}"] = {
            "drift": [d for d, _, _ in rows], "from_stage": [st for _, st, _ in rows],
            "peak_gamma_over_Om": [r["peak_gamma_over_Om"] for _, _, r in rows],
            "peak_b": [r["peak_b"] for _, _, r in rows], "peak_k_rho_i": [r["peak_k_rho_i"] for _, _, r in rows],
            "b_done": [r["b_done"] for _, _, r in rows], "all_complete": [r["all_complete"] for _, _, r in rows],
            "lowest_drift_with_growth": min(grow) if grow else None,
            "highest_drift_fully_searched_without_growth_below_that": max(below) if below else None,
            "drifts_without_growth_above_the_lowest_with_growth": [d for d in none if grow and d > min(grow)],
            "note": "b grid geomspace(0.1, 4, 150) only; stage G extends some drifts to b 8"}
    res["stage_H_threshold_beta0_refined"] = tabH
    tabG = {}
    for sigma in (100.0, 2.0):
        for d in DRIFT_G:
            sg = summaries[set_key(_set("G", "b", d, 1.0, 0.0, sigma, "G"))]
            sc = summaries[set_key(_set("C", "b", d, 1.0, 0.0, sigma, "C"))]
            both = [x for x in (sc, sg) if x["peak_gamma_over_Om"] is not None]
            best = max(both, key=lambda x: x["peak_gamma_over_Om"]) if both else None
            tabG[f"sigma {sigma:g}, drift {d:g}"] = {
                "grows_above_b4": sg["unstable"], "b4_to_8": _row(sg),
                "peak_over_b_0.1_to_8_gamma_over_Om": None if best is None else best["peak_gamma_over_Om"],
                "peak_over_b_0.1_to_8_b": None if best is None else best["peak_b"],
                "peak_over_b_0.1_to_8_k_rho_i": None if best is None else best["peak_k_rho_i"],
                "peak_over_b_0.1_to_8_wr_over_Om": None if best is None else best["peak_wr_over_Om"],
                "peak_in_stage": None if best is None else best["stage"],
                "growth_at_b8_rising": sg["growth_at_top_of_grid_rising"]}
    res["stage_G_beta0_b4_to_8"] = tabG
    res["stage_I_shell_points_other_beta"] = {
        f"drift {d:g}, beta_i {bi:g}": _row(summaries[set_key(_set("I", "b", d, 1.0, bi, 2.0, "B"))]) for d, bi in SETS_I}
    res["stage_J_shell_points_tau_1.25"] = {
        f"drift {d:g}, beta_i {bi:g}": _row(summaries[set_key(_set("J", "b", d, 1.25, bi, 2.0, "B"))]) for d, bi in SETS_J}
    tabK = {}
    for sigma in (100.0, 2.0):
        for d in DRIFT_K:
            sk = set_key(_set("K", "b", d, 1.0, 0.5, sigma, "K"))
            lines = sorted(by_set.get(sk, []), key=lambda r: r["b"])
            tabK[f"sigma {sigma:g}, drift {d:g}"] = {
                "b_done": len(lines), "b_total": len(GRID_K), "any_root": any(r.get("gamma_over_Om") is not None for r in lines),
                "roots": [[r["b"], r["k_rho_i"], r["wr_over_Om"], r["gamma_over_Om"], r.get("n_roots")] for r in lines
                          if r.get("gamma_over_Om") is not None],
                "b_searched": [r["b"] for r in lines], "all_complete": all(r.get("complete") for r in lines)}
    for d, bi in SETS_K2:
        sk = set_key(_set("K2", "b", d, 1.0, bi, 2.0, "K"))
        lines = sorted(by_set.get(sk, []), key=lambda r: r["b"])
        tabK[f"K2: sigma 2, drift {d:g}, beta_i {bi:g}"] = {
            "b_done": len(lines), "b_total": len(GRID_K), "any_root": any(r.get("gamma_over_Om") is not None for r in lines),
            "roots": [[r["b"], r["k_rho_i"], r["wr_over_Om"], r["gamma_over_Om"], r.get("n_roots")] for r in lines
                      if r.get("gamma_over_Om") is not None],
            "b_searched": [r["b"] for r in lines], "all_complete": all(r.get("complete") for r in lines)}
    res["stage_K_beta1_b2_to_3"] = tabK

    progress = {}
    for st in STAGE_ORDER:
        ss = [s for s in sets if s["stage"] == st]
        tot = sum(n_of(s) for s in ss)
        done = sum(min(len(by_set.get(set_key(s), [])), n_of(s)) for s in ss)
        progress[st] = {"lines_done": done, "lines_total": tot, "complete": done == tot}
    allrec = list(recs.values())
    res["metadata"] = {
        "test": "T-139", "script": "scripts/t139_stability_map.py", "prediction": "notes/t139_prediction.md",
        "kernel": "src/opentrap/disp_lhd.py", "kernel_commit": _git("log", "-1", "--format=%h", "--", KERNEL_FILES[0]),
        "date": _dt.date.today().isoformat(), "smoke": smoke, "stages_requested": stages,
        "units": "frequencies in Omega_i (deuterium, m_i/m_e 3670.48); b = k r_Le, r_Le = sqrt(2 T_e/m_e)/omega_ce; "
                 "drift = rho_i/L_n, rho_i = sqrt(T_i m_i)/(e B); k_rho_i with that rho_i; tau = T_e/T_i; "
                 "total beta = beta_i (1 + tau); sigma = omega_pe^2/omega_ce^2",
        "grids": {"A": "geomspace(0.05, 6, 48)", "B": "geomspace(0.06, 2.0, 72)", "C": "geomspace(0.1, 4.0, 150)",
                  "D": "as B", "E": "geomspace(0.06, 3.0, 40)", "F": "model a on A, model b on E",
                  "G": "geomspace(4, 8, 25)[1:]", "H": "as C", "I": "as B", "J": "as B", "K": "geomspace(2, 3, 7)[1:]", "K2": "as K", "L": "stage E's geomspace(0.06, 3, 40) plus three of its own steps below 0.06 (43 points)"},
        "search_rules": {
            "A": "fastest_root (model a), default rectangle; best root may be damped",
            "B": "magnetised_roots, stage floors (0.3, 0.03), deep everywhere, harmonic floor 1e-4",
            "C": "magnetised_roots, deep everywhere, harmonic floor 5e-4",
            "D": "magnetised_roots, deep where k V_E/Omega_i <= 6.5 else floor 0.03, harmonic floor 1e-4; sigma 2 at "
                 "drifts 0.101 and 0.032 reuse stage B (deep everywhere)",
            "E": "magnetised_roots, deep where k V_E/Omega_i <= 4 else floor 0.03, harmonic floor 5e-4",
            "F": "model a as A; model b deep off (floor 0.03)",
            "G": "as C (deep everywhere, harmonic floor 5e-4)", "H": "as C",
            "I": "harmonic floor 1e-4; deep everywhere at drift 0.032, deep where k V_E/Omega_i <= 6.5 at drift 0.101",
            "J": "as I", "K": "deep everywhere, harmonic floor 1e-4",
            "K2": "as K; sigma 2, tau 1, drift 0.032, beta_i 0.10 (extends the stage I set above b 2)",
            "L": "magnetised_roots, ion grad-B on; deep where k V_E/Omega_i <= DEEP_L (see stage L table), else stage "
                 "floors (0.3, 0.03, 0.003) with deep off; harmonic floor 5e-4; sigma = 2.1507 beta"},
        "second_run": "director 2026-12-09 23:10: Fa, H, G, I, J, K; the E tail and the F model (b) tail were not "
                      "resumed",
        "floor_meaning": "growth rate (Omega_i) below which a root next to a harmonic can be missed; with deep on, "
                         "strips between harmonics find roots of any growth rate",
        "progress": progress,
        "lines_total_in_checkpoint": len(recs),
        "search_seconds_total": round(sum(r.get("seconds", 0.0) for r in allrec), 1),
        "search_cpu_seconds_total": round(sum(r.get("cpu_s", 0.0) for r in allrec), 1),
        "errors": sum(1 for r in allrec if r.get("error")),
        "checkpoint": str(ckpt_path.relative_to(ROOT)) if ckpt_path.is_relative_to(ROOT) else str(ckpt_path),
    }
    if run_meta:
        res["metadata"]["run"] = run_meta
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out = {"metadata": res.pop("metadata"), **res}
    tmp = out_path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1), encoding="utf-8")
    os.replace(tmp, out_path)
    return out


# ----------------------------------------------------------------------------------------------- main
def _sha1(paths) -> str:
    h = hashlib.sha1()
    for p in paths:
        h.update((ROOT / p).read_bytes())
    return h.hexdigest()[:12]


def _stop_epoch(hhmm: str) -> float:
    hh, mm = (int(x) for x in hhmm.split(":"))
    now = _dt.datetime.now()
    t = now.replace(hour=hh, minute=mm, second=0, microsecond=0)
    if t <= now:
        t += _dt.timedelta(days=1)
    return t.timestamp()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stages", default=",".join(STAGE_ORDER))
    ap.add_argument("--workers", type=int, default=8, help="worker processes (the PC-usage level sets how many compute)")
    ap.add_argument("--stop-at", default=None, help="HH:MM local: stop cleanly then (default: no stop time)")
    ap.add_argument("--smoke", action="store_true", help="two b values per stage, separate files under logs/")
    ap.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    ap.add_argument("--compile", action="store_true", help="only compile the JSON from the checkpoint")
    ap.add_argument("--out", default=None)
    argv = list(sys.argv[1:] if argv is None else argv)
    args = ap.parse_args(argv)
    tokens = parse_stages(args.stages)
    stages = ",".join(tokens)
    if args.smoke:
        out_path = Path(args.out) if args.out else ROOT / "logs" / "t139_smoke.json"
    else:
        out_path = Path(args.out) if args.out else OUT_JSON
    out_path = out_path.resolve()
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    if args.compile:
        compile_results(ckpt_path, out_path, stages, args.smoke)
        print("compiled", out_path, flush=True)
        return 0

    from opentrap.govpool import GovernedPool
    from opentrap.runctl import (CheckpointMismatch, JsonlCheckpoint, PauseRequest, Phase, RunReporter,
                                 lower_priority, strip_fresh_flag)
    lower_priority("idle")
    header = {"script": "t139_stability_map", "version": 1, "kernel_sha1": _sha1(KERNEL_FILES), "smoke": args.smoke}
    try:
        ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    except CheckpointMismatch as exc:
        print(f"{exc}\nRe-run with --fresh to start over.", flush=True)
        return 2
    stop_at = _stop_epoch(args.stop_at) if args.stop_at else None
    sets = all_sets(tokens)
    tasks = build_tasks(sets, args.smoke, tokens)
    for t in tasks:
        t["todo"] = [(k, s) for k, s in t["sets"] if k not in ckpt]
        t["weight"] = sum(prior_cost(s, t["b"]) for _, s in t["sets"])
    pause = PauseRequest(out_path.with_suffix(".pause"))
    n_workers = max(1, min(8, args.workers))
    reporter = RunReporter(
        title="T-139 stability map" + (" (smoke)" if args.smoke else ""), kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"t139_stability_map:{out_path}", workers=n_workers, workers_max=n_workers, fresh=args.fresh)
    phases = []
    for st in dict.fromkeys(t["stage"] for t in tasks):
        ts = [t for t in tasks if t["stage"] == st]
        if ts:
            phases.append(Phase(st, keys=[t["key"] for t in ts], weights=[t["weight"] for t in ts],
                                weights_quality="prior"))
    reporter.plan(phases)
    for t in tasks:
        if not t["todo"]:
            reporter.unit_done(t["stage"], t["key"], already=True, flush=False)
    reporter.flush()
    n_lines = sum(len(t["sets"]) for t in tasks)
    stop_txt = f"stop at {_dt.datetime.fromtimestamp(stop_at):%Y-%m-%d %H:%M}" if stop_at else "no stop time"
    print(f"T-139 map: stages {stages}, {len(tasks)} tasks, {n_lines} lines, {len(ckpt)} in checkpoint; "
          f"pool of {n_workers}, idle priority; {stop_txt}", flush=True)

    wall0 = time.time()
    session_cpu = [0.0]

    def stop_reason():
        if pause.requested() or reporter.control().pause:
            return "paused"
        if stop_at is not None and time.time() >= stop_at:
            return "stop-at"
        return None

    def take(key, rec):
        if key in ckpt:
            return
        ckpt.append(key, rec)
        session_cpu[0] += rec.get("cpu_s", 0.0)
        g = rec.get("gamma_over_Om")
        root = "none" if g is None else f"wr={rec['wr_over_Om']:.4g} g={g:.3e}"
        err = f" ERROR {rec['error']}" if rec.get("error") else ""
        print(f"{key}  b={rec['b']:.4g} kVE/Om={rec['kVE_over_Om']:.3g} {root} n={rec.get('n_roots')} "
              f"c={int(bool(rec.get('complete')))} deep={rec.get('deep')} fl={rec.get('floor')} "
              f"{rec['seconds']:.1f}s{err}", flush=True)

    by_key = {t["key"]: t for t in tasks}
    started: dict[str, float] = {}
    unit_errors = []

    def drain(pool):
        for _, (key, rec) in pool.take_emitted():
            take(key, rec)

    def finish(key, res):
        t = by_key[key]
        if isinstance(res, BaseException):
            unit_errors.append([key, f"{type(res).__name__}: {res}"])
            print(f"UNIT FAILED {key}: {type(res).__name__}: {res}", flush=True)
        else:
            for k, rec in res:
                take(k, rec)
        if not [k for k, _ in t["sets"] if k not in ckpt]:
            reporter.unit_done(t["stage"], key, seconds=time.perf_counter() - started.get(key, time.perf_counter()))
            reporter.set_activity(f"done {key}")

    todo = []
    for t in tasks:                                   # task order = stage order given, small b first
        t["todo"] = [(k, s) for k, s in t["todo"] if k not in ckpt]
        if t["todo"]:
            todo.append(t)
    stopped = None
    last_compile = time.time()
    rep = None
    with GovernedPool(n_workers, run_dir=reporter.run_dir, exit_grace_s=GRACE_S) as pool:
        pool.follow(reporter)                         # the PC-usage level freezes and thaws workers live
        for t in todo:
            pool.submit(t["key"], run_task, {"b": t["b"], "sets": t["todo"]})
        try:
            while pool.outstanding:
                stopped = stop_reason()
                if stopped:
                    n_run = pool.in_flight
                    reporter.set_activity(f"stopping ({stopped}); {n_run} tasks get up to {GRACE_S} s")
                    print(f"STOP requested ({stopped}); {n_run} tasks in flight get up to {GRACE_S} s", flush=True)
                    rep = pool.shutdown(grace_s=GRACE_S)
                    for key, res in rep.finished:
                        finish(key, res)
                    drain(pool)
                    print(f"pool shut down: {len(rep.finished)} finished in the grace, abandoned {rep.abandoned}, "
                          f"{len(rep.not_started)} never started, terminated {rep.terminated_pids}", flush=True)
                    break
                results = pool.poll(timeout=2.0)
                for key in pool.in_flight_keys:
                    if key not in started:
                        started[key] = time.perf_counter()
                        reporter.unit_started(by_key[key]["stage"], key)
                drain(pool)
                for key, res in results:
                    finish(key, res)
                if time.time() - last_compile > 600:
                    compile_results(ckpt_path, out_path, stages, args.smoke)
                    last_compile = time.time()
            drain(pool)
        except BaseException as exc:
            reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
            raise
    drain(pool)
    if pool.follow_error is not None:
        print(f"note: level follower error {pool.follow_error!r}", flush=True)
    run_meta = {"session_wall_s": round(time.time() - wall0, 1), "session_search_cpu_s": round(session_cpu[0], 1),
                "pool": n_workers, "stop_at": args.stop_at, "stopped": stopped, "unit_errors": unit_errors,
                "dead_workers": [list(d[:2]) + [str(d[2])] for d in pool.dead_workers],
                "abandoned": None if rep is None else rep.abandoned}
    compile_results(ckpt_path, out_path, stages, args.smoke, run_meta)
    left = sum(1 for t in tasks for k, _ in t["sets"] if k not in ckpt)
    if stopped:
        reporter.close(state="paused", message=f"{stopped}: {left} lines left; re-run the same command to continue")
        print(f"STOPPED ({stopped}): {left} lines left in {ckpt_path.name}; re-run the same command to continue",
              flush=True)
        return 3
    if left or unit_errors:
        reporter.close(state="failed", message=f"{left} lines missing, {len(unit_errors)} units failed")
        print(f"INCOMPLETE: {left} lines missing, unit errors {unit_errors}", flush=True)
        return 4
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print(f"finished: wrote {out_path}; session wall {time.time() - wall0:.0f} s, search CPU {session_cpu[0]:.0f} s",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
