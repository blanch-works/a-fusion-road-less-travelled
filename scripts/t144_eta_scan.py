"""T-144: peak growth of the flute-drift kernel (model (a), unmagnetised ions) with an ion temperature gradient.

Grid: drift (0.13, 0.22, 0.30) x beta (0.1, 0.3, 1.0) x eta_e (0, 1) x eta_i (-1, 0, 0.5, 1, 1.5, 2, 2.5, 3);
deuterium, tau 1, beta_i = beta / 2, sigma = SIGMA_PER_BETA beta (as scripts/t139_model_a_map.py), b over
geomspace(0.03, 6, 90).  Search span of Re(omega) in units of k V_E: the kernel default at eta_i = 0, else
(min(0, eta_i / 2) - 0.25, max(1, eta_i / 2) + 0.25).

Every start goes through the launcher (AGENTS.md rule W), one at a time, e.g.

    .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-144 scan beta 0.3" --expect-seconds 500 \
        -- scripts/t144_eta_scan.py --beta 0.3 > logs/t144_beta0.3.log 2>&1

Modes:
    --beta B [--eta-e E]   one beta row (or half of it); checkpoint findings/t144_eta_scan_beta<B>.json after
                           every cell, so re-running the same command resumes
    --timing               three cells at beta 0.3 (drift 0.22, eta_e 1, eta_i 0, 1.5, 3) into that checkpoint
    --gate2                gate 2: at eta_i = 0 the span (-0.25, 1.25) against the default span, three cells
                           (needs those cells in the row files); writes findings/t144_eta_scan_gate2.json
    --mag-timing           times one magnetised-ion search (drift 0.22, beta 0.3, eta_e 1, eta_i 2) at the b of
                           the unmagnetised peak, as stage L of scripts/t139_stability_map.py searches; no scan
    --merge                no computing: merges the three rows into findings/t144_eta_scan.json, checks gate 1
                           (assertion) and lists the flagged cells
    --magnetised           magnetised ions, drift 0.22, beta 0.3, cells (eta_e, eta_i) (1, 0), (1, 0.5), (1, 1),
                           (1, 1.5), (1, 2), (0, 0), (0, 1), b geomspace(0.3, 1.5, 12), with stage L's construction
                           and search rules; first re-runs the T-139 stage E records at drift 0.22, beta_i 0.15,
                           sigma 2 for b in [0.3, 1.5] (gate, asserted at the end).  Long: reports through
                           RunReporter, honours PAUSE (exit 3), checkpoint findings/t144_eta_scan_magnetised.
                           checkpoint.jsonl; output findings/t144_eta_scan_magnetised.json.  Launch with
                           --self-reporting --detach.
    --longwave             follow-up of --magnetised, same model and stage L rules: cells (0, 1), (1, 1), (1, 1.5),
                           (1, 2), (1, 3) at b geomspace(0.05, 0.3, 12), (1, 3) also on geomspace(0.3, 1.5, 12);
                           Re omega / k V_E span (min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25), widened by 0.5
                           (and recorded) while a root lies within 0.15 of an edge; re-search of (1, 0.5) at b 0.347;
                           gate: at b 0.30 the old cells' roots from findings/t144_eta_scan_magnetised.json to 1e-8
                           relative in gamma (asserted at the end).  Output findings/t144_eta_scan_magnetised_
                           longwave.json; checkpoint alongside.  Launch with --self-reporting --detach.
    --longwave-eta0        job A: as --longwave for the cells (0, 0), (1, 0), (1, 0.5) at b geomspace(0.05, 0.3, 12);
                           gate at b 0.30 against findings/t144_eta_scan_magnetised.json (1e-8 in gamma).  Output
                           findings/t144_eta_scan_magnetised_longwave_eta0.json.
    --longwave-ext         job B: all eight cells at b geomspace(0.02, 0.0425, 4); rows with k rho_i / drift < 6
                           flagged as outside local theory; the joined table b 0.02..1.5 from all four files.  Output
                           findings/t144_eta_scan_magnetised_longwave_ext.json.
    --t149                 T-149: drift 0.1 and 0.05 at (0, 0), (1, 1) on the joined b grid 0.02..1.5 plus fine scans
                           (13 points, +-12 %) round k rho_i = n / drift, n = 1, 2, 3; drift 0.22 (0, 0) band scans
                           (17 points, +-10 %) round k rho_i 4.84 and 9.28; every band with growth extended until its
                           peak is bracketed, the peak refined and both half-height points bracketed and refined;
                           drift 0.1 (1, 1) at beta 1 if items 1 and 2 took under an hour of search time.  Gate: the
                           drift 0.22 centres reproduce findings/t144_eta_scan_magnetised_longwave_eta0.json to 1e-8.
                           Output findings/t149_longwave_drift_scan.json.  --t149-timing runs four of its costliest
                           searches first (into the same checkpoint).
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from opentrap import disp_lhd as L  # noqa: E402

SIGMA_PER_BETA = 511.0 / (2.0 * (60.0 + 58.8))
B_GRID = np.geomspace(0.03, 6.0, 90)
DRIFTS = (0.13, 0.22, 0.30)
BETAS = (0.1, 0.3, 1.0)
ETA_ES = (0.0, 1.0)
ETA_IS = (-1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
K_SPLIT = 20.0                                   # long / short wavelength: k rho_i < 20 / >= 20
EDGE_TOL = 0.05                                  # Re omega / k V_E this close to the span edge is flagged
DEFAULT_SPAN = (-0.02, 0.999)                    # what fastest_root searches with re_span = None
FINDINGS = ROOT / "findings"
T139_REF = FINDINGS / "t139_model_a_map_local_sigma.json"
TIMING_CELLS = ((0.22, 1.0, 0.0), (0.22, 1.0, 1.5), (0.22, 1.0, 3.0))       # (drift, eta_e, eta_i) at beta 0.3
GATE2_CELLS = ((0.3, 0.13, 1.0), (0.3, 0.22, 0.0), (1.0, 0.30, 1.0))       # (beta, drift, eta_e) at eta_i 0
GATE2_SPAN = (-0.25, 1.25)

# --magnetised: stage L of scripts/t139_stability_map.py (construction and search rules) with eta_i
MAG_DRIFT, MAG_BETA = 0.22, 0.3
MAG_CELLS = ((1.0, 0.0), (1.0, 0.5), (1.0, 1.0), (1.0, 1.5), (1.0, 2.0), (0.0, 0.0), (0.0, 1.0))   # (eta_e, eta_i)
MAG_B = np.geomspace(0.3, 1.5, 12)
HARMONIC_FLOOR_L = 5e-4                          # RULES["L"][0]
DEEP_L = 12.0                                    # deep search where k V_E / Omega_i <= DEEP_L
FLOORS_DEEP = (0.3, 0.03)
L_FLOORS_SHALLOW = (0.3, 0.03, 0.003)            # stage floors where the deep search does not run
# stage E reproduction (the only magnetised T-139 record at beta_i 0.15, drift 0.22; stage L did not reach it):
# sigma 2, eta 0, deep where k V_E / Omega_i <= 4, floors (0.3, 0.03), harmonic floor 5e-4, stage E's own b grid
E_GRID = np.geomspace(0.06, 3.0, 40)
E_IB = tuple(i for i, b in enumerate(E_GRID) if 0.3 <= b <= 1.5)
E_SIGMA, E_DEEP, E_HARMONIC_FLOOR = 2.0, 4.0, 5e-4
T139_CKPT = FINDINGS / "t139_stability_map.checkpoint.jsonl"
T139_MAP = FINDINGS / "t139_stability_map.json"
MAG_CKPT = FINDINGS / "t144_eta_scan_magnetised.checkpoint.jsonl"
MAG_OUT = FINDINGS / "t144_eta_scan_magnetised.json"

# --longwave: the magnetised check extended to long wavelength
LW_CELLS = ((0.0, 1.0), (1.0, 1.0), (1.0, 1.5), (1.0, 2.0), (1.0, 3.0))            # (eta_e, eta_i)
LW_OLD_CELLS = ((0.0, 1.0), (1.0, 1.0), (1.0, 1.5), (1.0, 2.0))                    # in MAG_OUT (gate at b 0.30)
LW_B = np.geomspace(0.05, 0.3, 12)                                                 # LW_B[-1] == MAG_B[0] == 0.3
LW_EXTRA = ((1.0, 0.5, 1),)                                                        # (eta_e, eta_i, index in MAG_B)
LW_EDGE_GAP, LW_WIDEN, LW_MAX_WIDEN = 0.15, 0.5, 4
LW_CKPT = FINDINGS / "t144_eta_scan_magnetised_longwave.checkpoint.jsonl"
LW_OUT = FINDINGS / "t144_eta_scan_magnetised_longwave.json"
# --longwave-eta0 (job A) and --longwave-ext (job B)
LWA_CELLS = ((0.0, 0.0), (1.0, 0.0), (1.0, 0.5))
LWA_CKPT = FINDINGS / "t144_eta_scan_magnetised_longwave_eta0.checkpoint.jsonl"
LWA_OUT = FINDINGS / "t144_eta_scan_magnetised_longwave_eta0.json"
LWB_CELLS = ((0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 1.0), (1.0, 1.0), (1.0, 1.5), (1.0, 2.0), (1.0, 3.0))
LWB_B = np.geomspace(0.02, 0.0425, 4)
LWB_CKPT = FINDINGS / "t144_eta_scan_magnetised_longwave_ext.checkpoint.jsonl"
LWB_OUT = FINDINGS / "t144_eta_scan_magnetised_longwave_ext.json"
LOCAL_MIN = 6.0                                  # k rho_i / drift = k L_n below this: outside local theory
# --t149
T149_CKPT = FINDINGS / "t149_longwave_drift_scan.checkpoint.jsonl"
T149_OUT = FINDINGS / "t149_longwave_drift_scan.json"
KR_PER_B = math.sqrt(L.MASS_RATIO_D / 2.0)       # k rho_i per unit b at tau 1 (LayerParams.k_rho_i)
T149_COARSE_B = tuple(sorted({float(b) for b in (*LWB_B, *LW_B, *MAG_B)}))       # the joined grid, 27 values
T149_ITEM1 = ((0.3, 0.1, 0.0, 0.0), (0.3, 0.1, 1.0, 1.0), (0.3, 0.05, 0.0, 0.0), (0.3, 0.05, 1.0, 1.0))
T149_ITEM2 = (0.3, 0.22, 0.0, 0.0)
T149_ITEM2_CENTRES_B = (float(LW_B[5]), float(LW_B[9]))                           # k rho_i 4.84, 9.28 (job A b values)
T149_ITEM3 = (1.0, 0.1, 1.0, 1.0)
T149_ITEM3_BUDGET_S = 3600.0
T149_MAX_EXTEND, T149_PEAK_ROUNDS, T149_HALF_ROUNDS = 8, 3, 3


def span_for(eta_i: float):
    if eta_i == 0.0:
        return None
    return (min(0.0, 0.5 * eta_i) - 0.25, max(1.0, 0.5 * eta_i) + 0.25)


def params(beta: float, drift: float, eta_e: float, eta_i: float, ions: str = "unmagnetised") -> L.LayerParams:
    return L.LayerParams(drift=drift, tau=1.0, beta_i=beta / 2.0, sigma=SIGMA_PER_BETA * beta, eta_e=eta_e,
                         eta_i=eta_i, ions=ions)


def row_path(beta: float) -> Path:
    return FINDINGS / f"t144_eta_scan_beta{beta:g}.json"


def cell_key(drift: float, eta_e: float, eta_i: float) -> str:
    return f"d{drift:g}_ee{eta_e:g}_ei{eta_i:g}"


def _f(x):
    if x is None:
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def _git(*args) -> str | None:
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, timeout=30,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout.strip() or None
    except Exception:                                  # noqa: BLE001
        return None


def _write(path: Path, obj) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1), encoding="utf-8", newline="\n")
    os.replace(tmp, path)


# ----------------------------------------------------------------------------------------------- one cell
def peak_of(curve: list, lo: float = 0.0, hi: float = math.inf):
    """Largest positive gamma on the curve with lo <= k rho_i < hi, or None."""
    best = None
    for i, pt in enumerate(curve):
        g = pt["gamma_over_Om"]
        if g is None or g <= 0.0 or not (lo <= pt["k_rho_i"] < hi):
            continue
        if best is None or g > best["gamma_over_Om"]:
            best = {"gamma_over_Om": g, "b": pt["b"], "k_rho_i": pt["k_rho_i"], "wr_over_kVE": pt["wr_over_kVE"],
                    "wr_over_Om": pt["wr_over_Om"], "i_b": i}
    return best


def run_cell(beta: float, drift: float, eta_e: float, eta_i: float, span="auto") -> dict:
    p = params(beta, drift, eta_e, eta_i)
    om = p.omega_ci
    span = span_for(eta_i) if span == "auto" else span
    t0 = time.perf_counter()
    curve, errors = [], []
    for b in B_GRID:
        b = float(b)
        pt = {"b": b, "k_rho_i": p.k_rho_i(b), "gamma_over_Om": None, "wr_over_Om": None, "wr_over_kVE": None}
        try:
            w, complete, n = L.fastest_root(p, b, re_span=span)
            pt.update(complete=bool(complete), n_roots=int(n))
            if w is not None:
                pt.update(gamma_over_Om=_f(w.imag / om), wr_over_Om=_f(w.real / om), wr_over_kVE=_f(w.real / p.k_ve(b)))
        except Exception as exc:                       # noqa: BLE001  recorded, not skipped (gate 3)
            pt.update(error=f"{type(exc).__name__}: {exc}", complete=False)
            errors.append({"b": b, "error": pt["error"]})
        curve.append(pt)
    return {"beta": beta, "drift": drift, "eta_e": eta_e, "eta_i": eta_i, "sigma": p.sigma,
            "re_span": list(span) if span is not None else None,
            "search_span_kVE": list(span) if span is not None else list(DEFAULT_SPAN),
            "peak": peak_of(curve), "peak_long": peak_of(curve, 0.0, K_SPLIT), "peak_short": peak_of(curve, K_SPLIT),
            "all_complete": all(pt.get("complete", False) for pt in curve), "errors": errors,
            "seconds": round(time.perf_counter() - t0, 2), "curve": curve}


def _fmt_peak(pk) -> str:
    if pk is None:
        return "no growth"
    return f"gamma/Om {pk['gamma_over_Om']:.4g} at k rho_i {pk['k_rho_i']:.3g} (Re w/kVE {pk['wr_over_kVE']:.3f})"


def run_row(beta: float, cells: list) -> None:
    path = row_path(beta)
    data = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {"beta": beta, "cells": {}}
    todo = [c for c in cells if cell_key(*c) not in data["cells"]]
    print(f"T-144 beta {beta:g}: {len(cells)} cells asked, {len(cells) - len(todo)} already done, {len(todo)} to run",
          flush=True)
    t_row = time.perf_counter()
    for i, (drift, eta_e, eta_i) in enumerate(todo, 1):
        rec = run_cell(beta, drift, eta_e, eta_i)
        data["cells"][cell_key(drift, eta_e, eta_i)] = rec
        _write(path, data)                              # checkpoint after every cell
        print(f"[{i}/{len(todo)}] beta {beta:g} d {drift:g} eta_e {eta_e:g} eta_i {eta_i:g}: {_fmt_peak(rec['peak'])}; "
              f"{rec['seconds']:.1f} s, complete {rec['all_complete']}, errors {len(rec['errors'])}; "
              f"row {time.perf_counter() - t_row:.0f} s", flush=True)


# ----------------------------------------------------------------------------------------------- gate 2
def gate2() -> None:
    out = []
    for (beta, drift, eta_e) in GATE2_CELLS:
        path = row_path(beta)
        data = json.loads(path.read_text(encoding="utf-8"))
        ref = data["cells"][cell_key(drift, eta_e, 0.0)]
        rec = run_cell(beta, drift, eta_e, 0.0, span=GATE2_SPAN)
        g0 = None if ref["peak"] is None else ref["peak"]["gamma_over_Om"]
        g1 = None if rec["peak"] is None else rec["peak"]["gamma_over_Om"]
        rel = None if (g0 is None or g1 is None) else abs(g1 - g0) / abs(g0)
        ok = (g0 is None and g1 is None) or (rel is not None and rel < 1e-6)
        out.append({"beta": beta, "drift": drift, "eta_e": eta_e, "gamma_default_span": g0, "gamma_span_m025_125": g1,
                    "rel": rel, "pass": ok, "seconds": rec["seconds"]})
        print(out[-1], flush=True)
    _write(FINDINGS / "t144_eta_scan_gate2.json",
           {"test": "T-144 gate 2", "span": list(GATE2_SPAN), "rows": out, "pass": all(r["pass"] for r in out)})


# ----------------------------------------------------------------------------------------------- magnetised timing
def mag_timing() -> None:
    drift, beta, eta_e, eta_i = 0.22, 0.3, 1.0, 2.0
    b = None
    path = row_path(beta)
    if path.exists():
        rec = json.loads(path.read_text(encoding="utf-8"))["cells"].get(cell_key(drift, eta_e, eta_i))
        if rec is not None and rec["peak"] is not None:
            b = rec["peak"]["b"]
    if b is None:
        b = 0.7926949354829284                         # unmagnetised peak at eta_i = 0 (t139 model (a) map)
    p = params(beta, drift, eta_e, eta_i, ions="magnetised")
    span = span_for(eta_i)
    deep_l = 12.0                                       # as stage L of scripts/t139_stability_map.py
    deep = p.k_ve(b) / p.omega_ci <= deep_l
    floors = (0.3, 0.03) if deep else (0.3, 0.03, 0.003)
    print(f"magnetised timing: b {b:.6g}, k rho_i {p.k_rho_i(b):.4g}, k V_E / Omega_i {p.k_ve(b) / p.omega_ci:.4g}, "
          f"deep {deep}, floors {floors}, re_span {span}", flush=True)
    t0 = time.perf_counter()
    r = L.magnetised_roots(p, b, harmonic_floor=5e-4, deep=deep, stage_floors=floors, re_span=span)
    sec = time.perf_counter() - t0
    om = p.omega_ci
    print(f"magnetised_roots: {sec:.1f} s, omega/Omega_i {None if r.omega is None else r.omega / om}, "
          f"roots {len(r.roots)}, complete {r.complete}, evals {r.n_evals}, deep ran {r.deep}", flush=True)


# ----------------------------------------------------------------------------------------------- magnetised check
def mag_search(p: L.LayerParams, b: float, deep_limit: float, floors_shallow: tuple, harmonic_floor: float,
               span) -> dict:
    """One magnetised_roots search with the stage rules of scripts/t139_stability_map.py (search_one)."""
    om, w_e = p.omega_ci, p.k_ve(b)
    deep = bool(w_e / om <= deep_limit)
    floors = FLOORS_DEEP if deep else floors_shallow
    rec = {"b": b, "k_rho_i": p.k_rho_i(b), "kVE_over_Om": w_e / om, "deep_requested": deep, "stage_floors": floors,
           "harmonic_floor": harmonic_floor, "re_span": None if span is None else list(span)}
    t0 = time.perf_counter()
    try:
        r = L.magnetised_roots(p, b, harmonic_floor=harmonic_floor, deep=deep, stage_floors=floors, re_span=span)
        roots = sorted(r.roots, key=lambda z: -z.imag)
        rec.update(complete=bool(r.complete), n_evals=int(r.n_evals), deep_ran=bool(r.deep), floor=_f(r.floor),
                   roots=[{"gamma_over_Om": z.imag / om, "wr_over_Om": z.real / om, "wr_over_kVE": z.real / w_e}
                          for z in roots],
                   gamma_over_Om=None if r.omega is None else r.omega.imag / om,
                   wr_over_Om=None if r.omega is None else r.omega.real / om,
                   wr_over_kVE=None if r.omega is None else r.omega.real / w_e)
    except Exception as exc:                       # noqa: BLE001  recorded, not skipped
        rec.update(error=f"{type(exc).__name__}: {exc}", complete=False, roots=[], gamma_over_Om=None,
                   wr_over_Om=None, wr_over_kVE=None)
    rec["seconds"] = round(time.perf_counter() - t0, 3)
    return rec


def _mag_units() -> list:
    """(phase, key, kind, payload) in run order: the stage E reproduction, then b outer, cells inner (ion tables
    depend on b only and are cached)."""
    units = [("stage E reproduction", f"E|b{ib:02d}", "E", ib) for ib in E_IB]
    for ib, _ in enumerate(MAG_B):
        for (eta_e, eta_i) in MAG_CELLS:
            units.append(("magnetised cells", f"ee{eta_e:g}|ei{eta_i:g}|b{ib:02d}", "cell", (eta_e, eta_i, ib)))
    return units


def _mag_run_unit(kind: str, payload) -> dict:
    if kind == "E":
        b = float(E_GRID[payload])
        p = L.LayerParams(drift=MAG_DRIFT, tau=1.0, beta_i=MAG_BETA / 2.0, sigma=E_SIGMA, ions="magnetised")
        return mag_search(p, b, E_DEEP, FLOORS_DEEP, E_HARMONIC_FLOOR, None)
    eta_e, eta_i, ib = payload
    p = params(MAG_BETA, MAG_DRIFT, eta_e, eta_i, ions="magnetised")
    return mag_search(p, float(MAG_B[ib]), DEEP_L, L_FLOORS_SHALLOW, HARMONIC_FLOOR_L, span_for(eta_i))


def _t139_stage_e_records() -> dict:
    """Stage E records at drift 0.22, beta_i 0.15, sigma 2 from the T-139 checkpoint, keyed by grid index."""
    out = {}
    with open(T139_CKPT, encoding="utf-8") as fh:
        for line in fh:
            if '"stage": "E"' not in line:
                continue
            v = json.loads(line)["value"]
            if v["drift"] == MAG_DRIFT and v["beta_i"] == MAG_BETA / 2.0 and v["sigma"] == E_SIGMA and v["tau"] == 1.0:
                ib = int(np.argmin(np.abs(E_GRID - v["b"])))
                if abs(E_GRID[ib] - v["b"]) <= 1e-9 * v["b"]:
                    out[ib] = v
    return out


def mag_compile(ckpt) -> dict:
    # gate: reproduction of the T-139 stage E records
    ref = _t139_stage_e_records()
    gate_rows = []
    for ib in E_IB:
        mine, t = ckpt.get(f"E|b{ib:02d}"), ref.get(ib)
        row = {"b": float(E_GRID[ib]), "t139_gamma_over_Om": None if t is None else t["gamma_over_Om"],
               "t139_wr_over_Om": None if t is None else t["wr_over_Om"],
               "t139_n_roots": None if t is None else t["n_roots"], "t139_complete": None if t is None else t["complete"],
               "gamma_over_Om": mine["gamma_over_Om"], "wr_over_Om": mine["wr_over_Om"],
               "n_roots": len(mine["roots"]), "complete": mine["complete"]}
        if t is None:
            row.update({"pass": False, "why": "no T-139 record at this b"})
        elif t["gamma_over_Om"] is None or mine["gamma_over_Om"] is None:
            row["pass"] = t["gamma_over_Om"] is None and mine["gamma_over_Om"] is None
        else:                                       # T-139 stores gamma to 7 significant digits, Re omega to 1e-7
            rg = abs(mine["gamma_over_Om"] - t["gamma_over_Om"]) / abs(t["gamma_over_Om"])
            dw = abs(mine["wr_over_Om"] - t["wr_over_Om"])
            row.update({"rel_gamma": rg, "abs_wr": dw, "pass": rg <= 1e-5 and dw <= 1e-6})
        gate_rows.append(row)
    gate_pass = all(r["pass"] for r in gate_rows)

    # unmagnetised peaks of the same cells (merged file)
    unmag = {}
    merged = FINDINGS / "t144_eta_scan.json"
    if merged.exists():
        for c in json.loads(merged.read_text(encoding="utf-8"))["cells"]:
            if c["beta"] == MAG_BETA and c["drift"] == MAG_DRIFT:
                unmag[(c["eta_e"], c["eta_i"])] = c["peak"]
    stage_l = stage_e = model_a = None
    if T139_MAP.exists():
        cellL = json.loads(T139_MAP.read_text(encoding="utf-8"))["stage_L_magnetised_local_sigma"]["cells"].get(
            f"beta {MAG_BETA:g}, drift {MAG_DRIFT:g}")
        if cellL is not None:
            stage_l = {k: cellL.get(k) for k in ("cell_text", "b_done", "b_total", "peak_gamma_over_Om", "sigma")}
            stage_e = cellL.get("stage_E_sigma2")
            model_a = cellL.get("model_a_local_sigma")

    cells = []
    for (eta_e, eta_i) in MAG_CELLS:
        recs = [ckpt.get(f"ee{eta_e:g}|ei{eta_i:g}|b{ib:02d}") for ib in range(len(MAG_B))]
        peak = None
        for i, r in enumerate(recs):
            g = r["gamma_over_Om"]
            if g is not None and g > 0.0 and (peak is None or g > peak["gamma_over_Om"]):
                peak = {"gamma_over_Om": g, "b": r["b"], "k_rho_i": r["k_rho_i"], "wr_over_kVE": r["wr_over_kVE"],
                        "wr_over_Om": r["wr_over_Om"], "i_b": i}
        cells.append({"eta_e": eta_e, "eta_i": eta_i, "re_span": None if span_for(eta_i) is None else list(span_for(eta_i)),
                      "peak": peak, "n_growing_roots": sum(len(r["roots"]) for r in recs),
                      "n_b_with_growth": sum(1 for r in recs if r["roots"]),
                      "incomplete_b": [r["b"] for r in recs if not r["complete"]],
                      "errors": [{"b": r["b"], "error": r["error"]} for r in recs if "error" in r],
                      "seconds": round(sum(r["seconds"] for r in recs), 1),
                      "unmagnetised_peak": unmag.get((eta_e, eta_i)), "searches": recs})
    zero = next(c for c in cells if c["eta_e"] == 0.0 and c["eta_i"] == 0.0)
    return {
        "test": "T-144 magnetised check", "date": dt.date.today().isoformat(), "script": "scripts/t144_eta_scan.py --magnetised",
        "git_head": _git("rev-parse", "--short", "HEAD"),
        "kernel_commit": _git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
        "what": "disp_lhd model (b) (magnetised ions, ion grad-B on, em on, electron grad-B on), deuterium, tau 1, "
                "drift 0.22, beta 0.3 (beta_i 0.15), sigma = SIGMA_PER_BETA beta; magnetised_roots with stage L's rules: "
                "harmonic floor 5e-4, deep where k V_E / Omega_i <= 12 with floors (0.3, 0.03), else floors "
                "(0.3, 0.03, 0.003) with deep off; re_span None at eta_i 0, else (min(0, eta_i/2) - 0.25, "
                "max(1, eta_i/2) + 0.25) k V_E; gamma and Re omega in Omega_i; every growing root returned is listed",
        "b_grid": "geomspace(0.3, 1.5, 12)", "sigma": SIGMA_PER_BETA * MAG_BETA,
        "gate": {"compared": "stage E of findings/t139_stability_map.checkpoint.jsonl (drift 0.22, beta_i 0.15, "
                             "sigma 2, tau 1; the only magnetised T-139 record at this drift and beta) re-run here with "
                             "stage E's rules at its own b values in [0.3, 1.5]: gamma rel <= 1e-5, Re omega abs <= 1e-6 "
                             "Omega_i. Stage L (sigma 0.645, the sigma of this scan) was not searched at beta 0.3.",
                 "pass": gate_pass, "rows": gate_rows,
                 "stage_L_cell": stage_l, "stage_E_sigma2_peak": stage_e, "model_a_local_sigma_peak": model_a,
                 "eta0_cell_magnetised_peak": zero["peak"], "eta0_cell_unmagnetised_peak": zero["unmagnetised_peak"]},
        "cells": cells,
    }


def magnetised(max_units: int | None = None) -> int:
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter

    header = {"script": "t144_eta_scan --magnetised", "version": 1, "drift": MAG_DRIFT, "beta": MAG_BETA,
              "cells": MAG_CELLS, "b": [float(b) for b in MAG_B], "e_ib": E_IB, "deep_l": DEEP_L,
              "harmonic_floor": HARMONIC_FLOOR_L, "floors_shallow": L_FLOORS_SHALLOW}
    ckpt = JsonlCheckpoint(MAG_CKPT, header)
    units = _mag_units()
    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    rep = RunReporter(title="T-144 magnetised eta check", kind="t144_magnetised",
                      resume_argv=[sys.executable, str(Path(__file__).resolve()), "--magnetised"],
                      artifacts={"checkpoint": MAG_CKPT, "output": MAG_OUT}, run_key=f"t144_magnetised:{MAG_OUT}",
                      workers=1)
    phases = {}
    for ph, key, _, _ in units:
        phases.setdefault(ph, []).append(key)
    rep.plan([Phase(name, keys) for name, keys in phases.items()])
    for ph, key, _, _ in units:
        if key in ckpt:
            rep.unit_done(ph, key, seconds=ckpt.get(key)["seconds"], already=True)
    rep.flush()
    todo = [u for u in units if u[1] not in ckpt]
    print(f"T-144 magnetised: {len(units)} searches, {len(units) - len(todo)} done, {len(todo)} to run", flush=True)
    t_run = time.perf_counter()
    try:
        for i, (ph, key, kind, payload) in enumerate(todo if max_units is None else todo[:max_units], 1):
            if pause.requested() or rep.control().pause:
                rep.close(state="paused", message=f"paused after {len(ckpt)} of {len(units)} searches")
                print(f"PAUSED after {len(ckpt)} of {len(units)}; run the same command again to continue", flush=True)
                return 3
            rep.unit_started(ph, key)
            rec = _mag_run_unit(kind, payload)
            ckpt.append(key, rec)
            rep.unit_done(ph, key, seconds=rec["seconds"])
            g = rec["gamma_over_Om"]
            what = "no growing root" if g is None else f"gamma/Om {g:.4g} Re w/kVE {rec['wr_over_kVE']:.3f}"
            print(f"[{i}/{len(todo)}] {key}: b {rec['b']:.4g} k rho_i {rec['k_rho_i']:.3g} {what}; "
                  f"roots {len(rec['roots'])}, complete {rec['complete']}, evals {rec.get('n_evals')}, "
                  f"deep {rec['deep_requested']}, {rec['seconds']:.1f} s"
                  f"{'; ERROR ' + rec['error'] if 'error' in rec else ''}; run {time.perf_counter() - t_run:.0f} s",
                  flush=True)
        if len(ckpt) < len(units):                  # --max-units smoke: stop here, the long run resumes
            rep.close(state="paused", message=f"smoke: {len(ckpt)} of {len(units)} searches done")
            print(f"stopped after {len(ckpt)} of {len(units)} searches (--max-units)", flush=True)
            return 0
        out = mag_compile(ckpt)
        _write(MAG_OUT, out)
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    rep.close(state="finished", message=f"Saved {MAG_OUT.name}; gate {'pass' if out['gate']['pass'] else 'FAIL'}")
    print(f"saved {MAG_OUT}; gate {'pass' if out['gate']['pass'] else 'FAIL'}", flush=True)
    for c in out["cells"]:
        print(f"  eta_e {c['eta_e']:g} eta_i {c['eta_i']:g}: {_fmt_peak(c['peak'])}; growing roots "
              f"{c['n_growing_roots']}; incomplete {c['incomplete_b']}; {c['seconds']} s", flush=True)
    assert out["gate"]["pass"], f"gate failed: {[r for r in out['gate']['rows'] if not r['pass']]}"
    return 0


# ----------------------------------------------------------------------------------------------- long wavelength
def lw_span(eta_i: float) -> tuple:
    return (min(0.0, 0.5 * eta_i) - 0.75, max(1.0, 0.5 * eta_i) + 0.25)


def lw_search(eta_e: float, eta_i: float, b: float, drift: float = MAG_DRIFT, beta: float = MAG_BETA) -> dict:
    """mag_search with stage L's rules; the span is widened by LW_WIDEN at an edge while a root lies within
    LW_EDGE_GAP of it (every attempt recorded)."""
    p = params(beta, drift, eta_e, eta_i, ions="magnetised")
    lo, hi = lw_span(eta_i)
    tries = []
    while True:
        rec = mag_search(p, b, DEEP_L, L_FLOORS_SHALLOW, HARMONIC_FLOOR_L, (lo, hi))
        xs = [r["wr_over_kVE"] for r in rec["roots"]]
        near_lo = any(x - lo < LW_EDGE_GAP for x in xs)
        near_hi = any(hi - x < LW_EDGE_GAP for x in xs)
        tries.append({"span": [lo, hi], "n_roots": len(rec["roots"]), "seconds": rec["seconds"],
                      "root_near_lower_edge": near_lo, "root_near_upper_edge": near_hi})
        if not (near_lo or near_hi) or len(tries) > LW_MAX_WIDEN or "error" in rec:
            break
        lo, hi = lo - LW_WIDEN * near_lo, hi + LW_WIDEN * near_hi
    rec["span_attempts"] = tries
    rec["widened"] = len(tries) > 1
    rec["seconds"] = round(sum(t["seconds"] for t in tries), 3)
    rec["eta_e"], rec["eta_i"] = eta_e, eta_i
    return rec


def _lw_units() -> list:
    """(phase, key, eta_e, eta_i, b) in run order: the gate points first, then the edge re-search, then b outer."""
    units = [("gate b 0.30", f"ee{ee:g}|ei{ei:g}|lo11", ee, ei, float(LW_B[11])) for (ee, ei) in LW_OLD_CELLS]
    units += [("edge re-search", f"ee{ee:g}|ei{ei:g}|hi{ib:02d}", ee, ei, float(MAG_B[ib])) for (ee, ei, ib) in LW_EXTRA]
    for ib in range(len(LW_B)):
        for (ee, ei) in LW_CELLS:
            key = f"ee{ee:g}|ei{ei:g}|lo{ib:02d}"
            if not any(u[1] == key for u in units):
                units.append(("long wavelength", key, ee, ei, float(LW_B[ib])))
    for ib in range(1, len(MAG_B)):                       # MAG_B[0] == LW_B[-1]
        units.append(("eta_i 3 on the original grid", f"ee1|ei3|hi{ib:02d}", 1.0, 3.0, float(MAG_B[ib])))
    return units


def _lw_root_row(r: dict, s: dict) -> dict:
    return {"gamma_over_Om": r["gamma_over_Om"], "wr_over_kVE": r["wr_over_kVE"], "wr_over_Om": r["wr_over_Om"],
            "wr_ExB_over_Om": r["wr_over_Om"] - s["kVE_over_Om"],
            "gamma_over_krhoi2": r["gamma_over_Om"] / s["k_rho_i"] ** 2}


def _lw_peaks(rows: list, b_lo: float, b_hi: float) -> dict:
    """Peaks of gamma and of gamma / (k rho_i)^2 over rows [{b, k_rho_i, best}], with interior / edge."""
    out = {}
    for name, f in (("gamma", lambda r: r["best"]["gamma_over_Om"]),
                    ("gamma_over_krhoi2", lambda r: r["best"]["gamma_over_krhoi2"])):
        grow = [r for r in rows if r["best"] is not None]
        if not grow:
            out[name] = None
            continue
        r = max(grow, key=f)
        edge = "lower edge" if math.isclose(r["b"], b_lo, rel_tol=1e-9) else (
            "upper edge" if math.isclose(r["b"], b_hi, rel_tol=1e-9) else "interior")
        out[name] = {"b": r["b"], "k_rho_i": r["k_rho_i"], **r["best"], "position": edge, "grid": [b_lo, b_hi]}
    return out


def lw_compile(ckpt) -> dict:
    old = {(c["eta_e"], c["eta_i"]): c for c in json.loads(MAG_OUT.read_text(encoding="utf-8"))["cells"]}
    units = _lw_units()

    # gate: b 0.30 of the old cells
    gate_rows = []
    for (ee, ei) in LW_OLD_CELLS:
        s_old = old[(ee, ei)]["searches"][0]
        s_new = ckpt.get(f"ee{ee:g}|ei{ei:g}|lo11")
        assert math.isclose(s_old["b"], s_new["b"], rel_tol=1e-12), (s_old["b"], s_new["b"])
        old_span = s_old["re_span"]
        matches, all_ok = [], True
        for ro in s_old["roots"]:
            if not s_new["roots"]:
                matches.append({"old": ro, "new": None, "pass": False})
                all_ok = False
                continue
            rn = min(s_new["roots"], key=lambda r: abs(complex(r["wr_over_Om"] - ro["wr_over_Om"],
                                                                r["gamma_over_Om"] - ro["gamma_over_Om"])))
            rel = abs(rn["gamma_over_Om"] - ro["gamma_over_Om"]) / abs(ro["gamma_over_Om"])
            ok = rel <= 1e-8
            all_ok = all_ok and ok
            matches.append({"old": ro, "new": rn, "rel_gamma": rel, "abs_wr_over_Om": abs(rn["wr_over_Om"] - ro["wr_over_Om"]),
                            "pass": ok})
        matched_new = [m["new"] for m in matches if m["new"] is not None]
        extra = [{**r, "inside_old_span": old_span[0] <= r["wr_over_kVE"] <= old_span[1]}
                 for r in s_new["roots"] if r not in matched_new]
        gate_rows.append({"eta_e": ee, "eta_i": ei, "b": s_new["b"], "old_span": old_span,
                          "new_span": s_new["span_attempts"][-1]["span"], "old_n_roots": len(s_old["roots"]),
                          "new_n_roots": len(s_new["roots"]), "matches": matches, "new_roots_not_in_old": extra,
                          "pass": all_ok})
    gate_pass = all(g["pass"] for g in gate_rows)

    # edge re-search
    edge = []
    for (ee, ei, ib) in LW_EXTRA:
        s_new = ckpt.get(f"ee{ee:g}|ei{ei:g}|hi{ib:02d}")
        s_old = old[(ee, ei)]["searches"][ib]
        edge.append({"eta_e": ee, "eta_i": ei, "b": s_new["b"], "old_span": s_old["re_span"],
                     "old_roots": [_lw_root_row(r, s_old) for r in s_old["roots"]],
                     "new_span_attempts": s_new["span_attempts"], "new_complete": s_new["complete"],
                     "new_roots": [_lw_root_row(r, s_new) for r in s_new["roots"]]})

    cells = []
    for (ee, ei) in LW_CELLS:
        searches = [ckpt.get(k) for (_, k, e1, e2, _) in units if (e1, e2) == (ee, ei) and "|lo" in k]
        if (ee, ei) == (1.0, 3.0):
            searches += [ckpt.get(k) for (_, k, e1, e2, _) in units if (e1, e2) == (ee, ei) and "|hi" in k]
        searches.sort(key=lambda s: s["b"])
        rows = []
        for s in searches:
            roots = [_lw_root_row(r, s) for r in s["roots"]]
            best = max(roots, key=lambda r: r["gamma_over_Om"]) if roots else None
            rows.append({"b": s["b"], "k_rho_i": s["k_rho_i"], "kVE_over_Om": s["kVE_over_Om"],
                         "rule": {"deep_requested": s["deep_requested"], "deep_ran": s.get("deep_ran"),
                                  "stage_floors": s["stage_floors"], "harmonic_floor": s["harmonic_floor"],
                                  "floor_reached": s.get("floor")},
                         "span_attempts": s["span_attempts"], "widened": s["widened"], "complete": s["complete"],
                         "n_evals": s.get("n_evals"), "seconds": s["seconds"], "error": s.get("error"),
                         "roots": roots, "best": best})
        cell = {"eta_e": ee, "eta_i": ei, "base_span": list(lw_span(ei)), "rows": rows,
                "peaks_this_grid": _lw_peaks(rows, rows[0]["b"], rows[-1]["b"]),
                "incomplete_b": [r["b"] for r in rows if not r["complete"]],
                "widened_b": [r["b"] for r in rows if r["widened"]], "errors": [r for r in rows if r["error"]]}
        if (ee, ei) in old:                                 # joined with the old 0.347..1.5 searches (old span)
            old_rows = []
            for s in old[(ee, ei)]["searches"][1:]:
                roots = [_lw_root_row(r, s) for r in s["roots"]]
                old_rows.append({"b": s["b"], "k_rho_i": s["k_rho_i"],
                                 "best": max(roots, key=lambda r: r["gamma_over_Om"]) if roots else None})
            joined = [{"b": r["b"], "k_rho_i": r["k_rho_i"], "best": r["best"]} for r in rows] + old_rows
            cell["peaks_joined_0.05_to_1.5"] = _lw_peaks(joined, float(LW_B[0]), float(MAG_B[-1]))
        cells.append(cell)

    compare = {}
    for key in ((1.0, 0.0), (0.0, 0.0)):
        rows = []
        for s in old[key]["searches"]:
            roots = [_lw_root_row(r, s) for r in s["roots"]]
            rows.append({"b": s["b"], "k_rho_i": s["k_rho_i"],
                         "best": max(roots, key=lambda r: r["gamma_over_Om"]) if roots else None})
        compare[f"eta_e {key[0]:g}, eta_i {key[1]:g}"] = _lw_peaks(rows, float(MAG_B[0]), float(MAG_B[-1]))

    return {
        "test": "T-144 magnetised check, long wavelength", "date": dt.date.today().isoformat(),
        "script": "scripts/t144_eta_scan.py --longwave", "git_head": _git("rev-parse", "--short", "HEAD"),
        "kernel_commit": _git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
        "what": "as findings/t144_eta_scan_magnetised.json (magnetised ions, ion grad-B, em, electron grad-B, "
                "deuterium, tau 1, drift 0.22, beta 0.3, sigma 0.645; stage L rules: harmonic floor 5e-4, deep where "
                "k V_E / Omega_i <= 12 with floors (0.3, 0.03), else floors (0.3, 0.03, 0.003) with deep off; the "
                "search stops at the first floor stage that holds a root), at b geomspace(0.05, 0.3, 12); span "
                "(min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25) k V_E widened by 0.5 while a root is within 0.15 "
                "of an edge. omega is in the frame of the 1977 paper (ions at rest for eta_i 0, electrons drift at "
                "V_E); wr_ExB_over_Om = (Re omega - k V_E) / Omega_i is the frequency in the E x B frame, where the "
                "ion harmonics sit at integers. gamma_over_krhoi2 = (gamma / Omega_i) / (k rho_i)^2.",
        "b_grid_long": [float(b) for b in LW_B], "b_grid_eta3_upper": [float(b) for b in MAG_B],
        "gate": {"rule": "b 0.30, cells (0, 1), (1, 1), (1, 1.5), (1, 2): every root of the magnetised check found "
                         "again, gamma to 1e-8 relative (nearest new root in the complex plane)",
                 "pass": gate_pass, "rows": gate_rows},
        "edge_re_search": edge, "cells": cells, "eta0_comparison_from_magnetised_check": compare,
    }


def longwave(max_units: int | None = None) -> int:
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter

    header = {"script": "t144_eta_scan --longwave", "version": 1, "drift": MAG_DRIFT, "beta": MAG_BETA,
              "cells": LW_CELLS, "b_long": [float(b) for b in LW_B], "b_upper": [float(b) for b in MAG_B],
              "extra": LW_EXTRA, "deep_l": DEEP_L, "harmonic_floor": HARMONIC_FLOOR_L, "floors_shallow": L_FLOORS_SHALLOW,
              "span": "min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25", "edge_gap": LW_EDGE_GAP, "widen": LW_WIDEN}
    ckpt = JsonlCheckpoint(LW_CKPT, header)
    units = _lw_units()
    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    rep = RunReporter(title="T-144 magnetised long-wavelength check", kind="t144_longwave",
                      resume_argv=[sys.executable, str(Path(__file__).resolve()), "--longwave"],
                      artifacts={"checkpoint": LW_CKPT, "output": LW_OUT}, run_key=f"t144_longwave:{LW_OUT}", workers=1)
    phases = {}
    for ph, key, *_ in units:
        phases.setdefault(ph, []).append(key)
    rep.plan([Phase(name, keys) for name, keys in phases.items()])
    for ph, key, *_ in units:
        if key in ckpt:
            rep.unit_done(ph, key, seconds=ckpt.get(key)["seconds"], already=True)
    rep.flush()
    todo = [u for u in units if u[1] not in ckpt]
    print(f"T-144 long wavelength: {len(units)} searches, {len(units) - len(todo)} done, {len(todo)} to run", flush=True)
    t_run = time.perf_counter()
    try:
        for i, (ph, key, ee, ei, b) in enumerate(todo if max_units is None else todo[:max_units], 1):
            if pause.requested() or rep.control().pause:
                rep.close(state="paused", message=f"paused after {len(ckpt)} of {len(units)} searches")
                print(f"PAUSED after {len(ckpt)} of {len(units)}; run the same command again to continue", flush=True)
                return 3
            rep.unit_started(ph, key)
            rec = lw_search(ee, ei, b)
            ckpt.append(key, rec)
            rep.unit_done(ph, key, seconds=rec["seconds"])
            roots = "; ".join(f"{r['gamma_over_Om']:.4g}/{r['wr_over_kVE']:.3f}" for r in rec["roots"]) or "none"
            print(f"[{i}/{len(todo)}] {key}: b {b:.4g} k rho_i {rec['k_rho_i']:.3g} kVE/Om {rec['kVE_over_Om']:.3g} "
                  f"roots (gamma/Om / Re w/kVE) {roots}; span {rec['span_attempts'][-1]['span']}"
                  f"{' WIDENED' if rec['widened'] else ''}; complete {rec['complete']}, evals {rec.get('n_evals')}, "
                  f"deep {rec['deep_requested']}, {rec['seconds']:.1f} s"
                  f"{'; ERROR ' + rec['error'] if 'error' in rec else ''}; run {time.perf_counter() - t_run:.0f} s",
                  flush=True)
        if len(ckpt) < len(units):
            rep.close(state="paused", message=f"smoke: {len(ckpt)} of {len(units)} searches done")
            print(f"stopped after {len(ckpt)} of {len(units)} searches (--max-units)", flush=True)
            return 0
        out = lw_compile(ckpt)
        _write(LW_OUT, out)
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    rep.close(state="finished", message=f"Saved {LW_OUT.name}; gate {'pass' if out['gate']['pass'] else 'FAIL'}")
    print(f"saved {LW_OUT}; gate {'pass' if out['gate']['pass'] else 'FAIL'}", flush=True)
    assert out["gate"]["pass"], f"gate failed: {[g for g in out['gate']['rows'] if not g['pass']]}"
    return 0


# ----------------------------------------------------------------------------------------------- jobs A and B
def _search_rows(searches: list, drift: float = MAG_DRIFT) -> list:
    rows = []
    for s in sorted(searches, key=lambda s: s["b"]):
        roots = [_lw_root_row(r, s) for r in s["roots"]]
        k_over_d = s["k_rho_i"] / drift
        rows.append({"b": s["b"], "k_rho_i": s["k_rho_i"], "k_rho_i_over_drift": k_over_d,
                     "outside_local_theory": k_over_d < LOCAL_MIN, "kVE_over_Om": s["kVE_over_Om"],
                     "rule": {"deep_requested": s["deep_requested"], "deep_ran": s.get("deep_ran"),
                              "stage_floors": s["stage_floors"], "harmonic_floor": s["harmonic_floor"],
                              "floor_reached": s.get("floor")},
                     "span_attempts": s["span_attempts"], "widened": s["widened"], "complete": s["complete"],
                     "n_evals": s.get("n_evals"), "seconds": s["seconds"], "error": s.get("error"),
                     "roots": roots, "best": max(roots, key=lambda r: r["gamma_over_Om"]) if roots else None})
        if rows[-1]["outside_local_theory"]:
            rows[-1]["flag"] = "wavelength longer than the gradient length: outside local theory"
    return rows


def _old_rows(searches: list) -> list:
    """Rows {b, k_rho_i, best} from findings/t144_eta_scan_magnetised.json searches (old span)."""
    out = []
    for s in searches:
        roots = [_lw_root_row(r, s) for r in s["roots"]]
        out.append({"b": s["b"], "k_rho_i": s["k_rho_i"],
                    "best": max(roots, key=lambda r: r["gamma_over_Om"]) if roots else None})
    return out


def _gate_b030(cells, ckpt, old: dict) -> tuple:
    """Every root of the magnetised check at b 0.30 found again (gamma to 1e-8 relative, nearest new root)."""
    rows = []
    for (ee, ei) in cells:
        s_old = old[(ee, ei)]["searches"][0]
        s_new = ckpt.get(f"ee{ee:g}|ei{ei:g}|lo11")
        assert math.isclose(s_old["b"], s_new["b"], rel_tol=1e-12), (s_old["b"], s_new["b"])
        old_span = s_old["re_span"] if s_old["re_span"] is not None else list(DEFAULT_MAG_SPAN)
        matches, ok_all = [], True
        for ro in s_old["roots"]:
            if not s_new["roots"]:
                matches.append({"old": ro, "new": None, "pass": False})
                ok_all = False
                continue
            rn = min(s_new["roots"], key=lambda r: abs(complex(r["wr_over_Om"] - ro["wr_over_Om"],
                                                                r["gamma_over_Om"] - ro["gamma_over_Om"])))
            rel = abs(rn["gamma_over_Om"] - ro["gamma_over_Om"]) / abs(ro["gamma_over_Om"])
            matches.append({"old": ro, "new": rn, "rel_gamma": rel,
                            "abs_wr_over_Om": abs(rn["wr_over_Om"] - ro["wr_over_Om"]), "pass": rel <= 1e-8})
            ok_all = ok_all and rel <= 1e-8
        matched = [m["new"] for m in matches if m["new"] is not None]
        extra = [{**r, "inside_old_span": old_span[0] <= r["wr_over_kVE"] <= old_span[1]}
                 for r in s_new["roots"] if r not in matched]
        rows.append({"eta_e": ee, "eta_i": ei, "b": s_new["b"], "old_span": old_span,
                     "new_span": s_new["span_attempts"][-1]["span"], "old_n_roots": len(s_old["roots"]),
                     "new_n_roots": len(s_new["roots"]), "new_deep_ran": s_new.get("deep_ran"),
                     "new_floor_reached": s_new.get("floor"), "matches": matches, "new_roots_not_in_old": extra,
                     "pass": ok_all})
    return rows, all(r["pass"] for r in rows)


DEFAULT_MAG_SPAN = (-0.02, 0.9995)                # magnetised_roots with re_span None, units of k V_E


def _run_lw_job(title: str, kind: str, flag: str, units: list, ckpt_path: Path, out_path: Path, header: dict,
                compile_fn, max_units: int | None) -> int:
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter

    ckpt = JsonlCheckpoint(ckpt_path, header)
    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    rep = RunReporter(title=title, kind=kind, resume_argv=[sys.executable, str(Path(__file__).resolve()), flag],
                      artifacts={"checkpoint": ckpt_path, "output": out_path}, run_key=f"{kind}:{out_path}", workers=1)
    phases = {}
    for ph, key, *_ in units:
        phases.setdefault(ph, []).append(key)
    rep.plan([Phase(name, keys) for name, keys in phases.items()])
    for ph, key, *_ in units:
        if key in ckpt:
            rep.unit_done(ph, key, seconds=ckpt.get(key)["seconds"], already=True)
    rep.flush()
    todo = [u for u in units if u[1] not in ckpt]
    print(f"{title}: {len(units)} searches, {len(units) - len(todo)} done, {len(todo)} to run", flush=True)
    t_run = time.perf_counter()
    try:
        for i, (ph, key, ee, ei, b) in enumerate(todo if max_units is None else todo[:max_units], 1):
            if pause.requested() or rep.control().pause:
                rep.close(state="paused", message=f"paused after {len(ckpt)} of {len(units)} searches")
                print(f"PAUSED after {len(ckpt)} of {len(units)}; run the same command again to continue", flush=True)
                return 3
            rep.unit_started(ph, key)
            rec = lw_search(ee, ei, b)
            ckpt.append(key, rec)
            rep.unit_done(ph, key, seconds=rec["seconds"])
            roots = "; ".join(f"{r['gamma_over_Om']:.4g}/{r['wr_over_kVE']:.3f}" for r in rec["roots"]) or "none"
            print(f"[{i}/{len(todo)}] {key}: b {b:.4g} k rho_i {rec['k_rho_i']:.3g} kVE/Om {rec['kVE_over_Om']:.3g} "
                  f"roots (gamma/Om / Re w/kVE) {roots}; span {rec['span_attempts'][-1]['span']}"
                  f"{' WIDENED' if rec['widened'] else ''}; complete {rec['complete']}, evals {rec.get('n_evals')}, "
                  f"deep {rec['deep_requested']}/{rec.get('deep_ran')}, {rec['seconds']:.1f} s"
                  f"{'; ERROR ' + rec['error'] if 'error' in rec else ''}; run {time.perf_counter() - t_run:.0f} s",
                  flush=True)
        if len(ckpt) < len(units):
            rep.close(state="paused", message=f"smoke: {len(ckpt)} of {len(units)} searches done")
            print(f"stopped after {len(ckpt)} of {len(units)} searches (--max-units)", flush=True)
            return 0
        out = compile_fn(ckpt)
        _write(out_path, out)
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    gate = out.get("gate")
    verdict = "no gate" if gate is None else ("gate pass" if gate["pass"] else "gate FAIL")
    rep.close(state="finished", message=f"Saved {out_path.name}; {verdict}")
    print(f"saved {out_path}; {verdict}", flush=True)
    if gate is not None:
        assert gate["pass"], f"gate failed: {[g for g in gate['rows'] if not g['pass']]}"
    return 0


_LW_WHAT = ("magnetised ions, ion grad-B, em, electron grad-B, deuterium, tau 1, drift 0.22, beta 0.3, sigma 0.645; "
            "stage L rules: harmonic floor 5e-4, deep where k V_E / Omega_i <= 12 with floors (0.3, 0.03), else floors "
            "(0.3, 0.03, 0.003) with deep off; the search stops at the first floor stage that holds a root; span "
            "(min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25) k V_E widened by 0.5 while a root is within 0.15 of an "
            "edge. wr_ExB_over_Om = (Re omega - k V_E) / Omega_i (E x B frame, ion harmonics at integers); "
            "gamma_over_krhoi2 = (gamma / Omega_i) / (k rho_i)^2; k_rho_i_over_drift = k L_n.")


def _lwa_units() -> list:
    units = [("gate b 0.30", f"ee{ee:g}|ei{ei:g}|lo11", ee, ei, float(LW_B[11])) for (ee, ei) in LWA_CELLS]
    for ib in range(len(LW_B) - 1):
        for (ee, ei) in LWA_CELLS:
            units.append(("long wavelength", f"ee{ee:g}|ei{ei:g}|lo{ib:02d}", ee, ei, float(LW_B[ib])))
    return units


def lwa_compile(ckpt) -> dict:
    old = {(c["eta_e"], c["eta_i"]): c for c in json.loads(MAG_OUT.read_text(encoding="utf-8"))["cells"]}
    gate_rows, gate_pass = _gate_b030(LWA_CELLS, ckpt, old)
    cells = []
    for (ee, ei) in LWA_CELLS:
        rows = _search_rows([ckpt.get(f"ee{ee:g}|ei{ei:g}|lo{ib:02d}") for ib in range(len(LW_B))])
        joined = [{"b": r["b"], "k_rho_i": r["k_rho_i"], "best": r["best"]} for r in rows] + \
            _old_rows(old[(ee, ei)]["searches"][1:])
        cells.append({"eta_e": ee, "eta_i": ei, "base_span": list(lw_span(ei)), "rows": rows,
                      "peaks_this_grid": _lw_peaks(rows, rows[0]["b"], rows[-1]["b"]),
                      "peaks_joined_0.05_to_1.5": _lw_peaks(joined, float(LW_B[0]), float(MAG_B[-1])),
                      "incomplete_b": [r["b"] for r in rows if not r["complete"]],
                      "widened_b": [r["b"] for r in rows if r["widened"]], "errors": [r for r in rows if r["error"]]})
    # item 3: the two (1, 1) searches that stopped at the 0.03 floor stage
    lw = {(c["eta_e"], c["eta_i"]): c for c in json.loads(LW_OUT.read_text(encoding="utf-8"))["cells"]}
    stopped = [{"b": r["b"], "k_rho_i": r["k_rho_i"], "rule": r["rule"], "span": r["span_attempts"][-1]["span"],
                "roots": r["roots"]} for r in lw[(1.0, 1.0)]["rows"] if r["rule"]["deep_ran"] is False]
    return {"test": "T-144 magnetised long-wavelength check, eta = 0 cells (job A)", "date": dt.date.today().isoformat(),
            "script": "scripts/t144_eta_scan.py --longwave-eta0", "git_head": _git("rev-parse", "--short", "HEAD"),
            "kernel_commit": _git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
            "what": _LW_WHAT, "b_grid": [float(b) for b in LW_B],
            "gate": {"rule": "b 0.30, cells (0, 0), (1, 0), (1, 0.5): every root of findings/t144_eta_scan_"
                             "magnetised.json found again, gamma to 1e-8 relative (nearest new root)",
                     "pass": gate_pass, "rows": gate_rows},
            "cells": cells, "cell_1_1_searches_stopped_at_floor_0.03": stopped}


def longwave_eta0(max_units: int | None = None) -> int:
    header = {"script": "t144_eta_scan --longwave-eta0", "version": 1, "drift": MAG_DRIFT, "beta": MAG_BETA,
              "cells": LWA_CELLS, "b": [float(b) for b in LW_B], "deep_l": DEEP_L, "harmonic_floor": HARMONIC_FLOOR_L,
              "floors_shallow": L_FLOORS_SHALLOW, "span": "min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25",
              "edge_gap": LW_EDGE_GAP, "widen": LW_WIDEN}
    return _run_lw_job("T-144 long-wavelength check, eta 0 cells", "t144_longwave_eta0", "--longwave-eta0",
                       _lwa_units(), LWA_CKPT, LWA_OUT, header, lwa_compile, max_units)


def _lwb_units() -> list:
    return [("very long wavelength", f"ee{ee:g}|ei{ei:g}|xl{ib:02d}", ee, ei, float(LWB_B[ib]))
            for ib in range(len(LWB_B)) for (ee, ei) in LWB_CELLS]


def lwb_compile(ckpt) -> dict:
    mag = {(c["eta_e"], c["eta_i"]): c for c in json.loads(MAG_OUT.read_text(encoding="utf-8"))["cells"]}
    lw = {(c["eta_e"], c["eta_i"]): c for c in json.loads(LW_OUT.read_text(encoding="utf-8"))["cells"]}
    lwa = {(c["eta_e"], c["eta_i"]): c for c in json.loads(LWA_OUT.read_text(encoding="utf-8"))["cells"]}
    cells, final = [], []
    for (ee, ei) in LWB_CELLS:
        rows = _search_rows([ckpt.get(f"ee{ee:g}|ei{ei:g}|xl{ib:02d}") for ib in range(len(LWB_B))])
        cells.append({"eta_e": ee, "eta_i": ei, "base_span": list(lw_span(ei)), "rows": rows,
                      "incomplete_b": [r["b"] for r in rows if not r["complete"]],
                      "widened_b": [r["b"] for r in rows if r["widened"]], "errors": [r for r in rows if r["error"]]})
        # joined grid 0.02 .. 1.5
        low = lwa[(ee, ei)]["rows"] if (ee, ei) in lwa else lw[(ee, ei)]["rows"]
        sources = ["this file (b 0.02-0.0425)",
                   ("t144_eta_scan_magnetised_longwave_eta0.json" if (ee, ei) in lwa else
                    "t144_eta_scan_magnetised_longwave.json") + (" (b 0.05-1.5)" if (ee, ei) == (1.0, 3.0) else
                                                                 " (b 0.05-0.30)")]
        joined = [{"b": r["b"], "k_rho_i": r["k_rho_i"], "best": r["best"]} for r in rows + low]
        if (ee, ei) != (1.0, 3.0):
            joined += _old_rows(mag[(ee, ei)]["searches"][1:])
            sources.append("t144_eta_scan_magnetised.json (b 0.347-1.5, old span)")
        joined.sort(key=lambda r: r["b"])
        local = [r for r in joined if r["k_rho_i"] / MAG_DRIFT >= LOCAL_MIN]
        final.append({"eta_e": ee, "eta_i": ei, "sources": sources, "n_b": len(joined),
                      "peaks_all": _lw_peaks(joined, joined[0]["b"], joined[-1]["b"]),
                      "peak_gamma_over_krhoi2_local_only": _lw_peaks(local, local[0]["b"], local[-1]["b"])[
                          "gamma_over_krhoi2"]})
    return {"test": "T-144 magnetised check, very long wavelength (job B)", "date": dt.date.today().isoformat(),
            "script": "scripts/t144_eta_scan.py --longwave-ext", "git_head": _git("rev-parse", "--short", "HEAD"),
            "kernel_commit": _git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
            "what": _LW_WHAT + f" Rows with k rho_i / drift < {LOCAL_MIN:g} are flagged outside local theory; "
                    "peak_gamma_over_krhoi2_local_only keeps the rows with k rho_i / drift >= 6.",
            "b_grid": [float(b) for b in LWB_B], "cells": cells, "joined_0.02_to_1.5": final}


def longwave_ext(max_units: int | None = None) -> int:
    header = {"script": "t144_eta_scan --longwave-ext", "version": 1, "drift": MAG_DRIFT, "beta": MAG_BETA,
              "cells": LWB_CELLS, "b": [float(b) for b in LWB_B], "deep_l": DEEP_L, "harmonic_floor": HARMONIC_FLOOR_L,
              "floors_shallow": L_FLOORS_SHALLOW, "span": "min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25",
              "edge_gap": LW_EDGE_GAP, "widen": LW_WIDEN}
    return _run_lw_job("T-144 very-long-wavelength check", "t144_longwave_ext", "--longwave-ext",
                       _lwb_units(), LWB_CKPT, LWB_OUT, header, lwb_compile, max_units)


# ----------------------------------------------------------------------------------------------- T-149
class _Stop(Exception):
    pass


def _best_gamma(rec: dict) -> float:
    """Growth rate of the fastest growing root, 0 where the search found none."""
    g = rec["gamma_over_Om"]
    return 0.0 if g is None else float(g)


class _T149:
    """Searches on demand through the checkpoint (resumable; the scan logic is deterministic given the records)."""

    def __init__(self, ckpt, rep, pause, max_units):
        self.ckpt, self.rep, self.pause, self.max_units = ckpt, rep, pause, max_units
        self.n_new, self.t0 = 0, time.perf_counter()

    @staticmethod
    def key(beta, d, ee, ei, b) -> str:
        return f"B{beta:g}|d{d:g}|ee{ee:g}|ei{ei:g}|b{b:.15g}"

    def rec(self, phase, beta, d, ee, ei, b) -> dict:
        b = float(b)                                     # plain floats only (numpy scalars break the JSON)
        key = self.key(beta, d, ee, ei, b)
        if key in self.ckpt:
            return self.ckpt.get(key)
        if self.max_units is not None and self.n_new >= self.max_units:
            raise _Stop("smoke")
        if self.pause.requested() or self.rep.control().pause:
            raise _Stop("pause")
        self.rep.unit_started(phase, key)
        self.rep.set_activity(f"{phase}: drift {d:g}, beta {beta:g}, (eta_e, eta_i) ({ee:g}, {ei:g}), "
                              f"k rho_i {b * KR_PER_B:.4g}; search started {time.strftime('%H:%M:%S')}")
        r = lw_search(ee, ei, b, drift=d, beta=beta)
        r.update(drift=d, beta=beta, phase=phase)
        self.ckpt.append(key, r)
        self.rep.unit_done(phase, key, seconds=r["seconds"])
        self.n_new += 1
        roots = "; ".join(f"{x['gamma_over_Om']:.4g}/{x['wr_over_kVE']:.3f}" for x in r["roots"]) or "none"
        print(f"[{self.n_new}] {phase} | {key}: k rho_i {r['k_rho_i']:.4g} kVE/Om {r['kVE_over_Om']:.3g} roots "
              f"(gamma/Om / Re w/kVE) {roots}; span {r['span_attempts'][-1]['span']}{' WIDENED' if r['widened'] else ''}"
              f"; complete {r['complete']}, deep {r['deep_requested']}/{r.get('deep_ran')}, {r['seconds']:.1f} s"
              f"{'; ERROR ' + r['error'] if 'error' in r else ''}; run {time.perf_counter() - self.t0:.0f} s", flush=True)
        return r

    def band(self, phase, cell, b_centre, half_frac, npts) -> dict:
        """Fine scan in b round b_centre; with growth: extend to bracket the peak, refine it, bracket and refine
        both half-height points.  Everything in b (k rho_i = KR_PER_B b)."""
        beta, d, ee, ei = cell
        xs = np.linspace(-half_frac, half_frac, npts)
        step = float(b_centre * (xs[1] - xs[0]))
        pts = {float(b_centre * (1.0 + x)) for x in xs}
        g = {}

        def get(b):
            if b not in g:
                g[b] = _best_gamma(self.rec(phase, beta, d, ee, ei, b))
            return g[b]

        for b in sorted(pts):
            get(b)
        out = {"centre_k_rho_i": b_centre * KR_PER_B, "half_range": half_frac, "n_initial": npts,
               "initial_growth": any(v > 0.0 for v in g.values())}
        if not out["initial_growth"]:
            out.update(growth=False, b=sorted(g))
            return out
        # 1. bracket the peak
        n_ext = 0
        while n_ext < T149_MAX_EXTEND:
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
        # 2. refine the peak
        if out["peak_bracketed"]:
            for _ in range(T149_PEAK_ROUNDS):
                bs = sorted(g)
                i = max(range(len(bs)), key=lambda j: g[bs[j]])
                get(0.5 * (bs[i - 1] + bs[i]))
                get(0.5 * (bs[i] + bs[i + 1]))
        bs = sorted(g)
        i = max(range(len(bs)), key=lambda j: g[bs[j]])
        b_pk, g_pk = bs[i], g[bs[i]]
        half = 0.5 * g_pk
        # 3. half-height points: nearest point on each side below half, bracketed, then refined by bisection
        cross = {}
        for side in (-1, 1):
            n_ext = 0
            while True:
                bs = sorted(g)
                i = bs.index(b_pk)
                js = range(i - 1, -1, -1) if side < 0 else range(i + 1, len(bs))
                j = next((j for j in js if g[bs[j]] < half), None)
                if j is not None or n_ext >= T149_MAX_EXTEND:
                    break
                get(bs[0] - step if side < 0 else bs[-1] + step)
                n_ext += 1
            if j is None:
                cross[side] = {"bracketed": False, "extensions": n_ext}
                continue
            for _ in range(T149_HALF_ROUNDS):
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
            gb_out, gb_in = g[b_out], g[b_in]
            b_x = b_out + (half - gb_out) * (b_in - b_out) / (gb_in - gb_out)    # linear interpolation
            cross[side] = {"bracketed": True, "extensions": n_ext, "b_below_half": b_out, "b_above_half": b_in,
                           "gamma_below": gb_out, "gamma_above": gb_in, "b_half": b_x, "k_rho_i_half": b_x * KR_PER_B,
                           "bracket_width_frac": abs(b_in - b_out) / b_pk}
        b_max = max(g, key=lambda b: g[b])
        out.update(growth=True, b=sorted(g), peak_b=b_pk, peak_k_rho_i=b_pk * KR_PER_B, peak_gamma_over_Om=g_pk,
                   half_left=cross[-1], half_right=cross[1],
                   peak_moved_in_half_refinement=None if b_max == b_pk else {"b": b_max, "gamma_over_Om": g[b_max]})
        if cross[-1]["bracketed"] and cross[1]["bracketed"]:
            out["fwhm_k_rho_i"] = (cross[1]["b_half"] - cross[-1]["b_half"]) * KR_PER_B
            out["fwhm_frac"] = (cross[1]["b_half"] - cross[-1]["b_half"]) / b_pk
        else:
            out["fwhm_k_rho_i"] = out["fwhm_frac"] = None
        r = self.rec(phase, beta, d, ee, ei, b_pk)
        best = max(r["roots"], key=lambda x: x["gamma_over_Om"])
        out["peak_root"] = _lw_root_row(best, r)
        return out


def _t149_centres(d: float) -> list:
    return [(n, (n / d) / KR_PER_B) for n in (1, 2, 3)]


def _t149_cell_summary(t: _T149, cell, bands: list) -> dict:
    beta, d, ee, ei = cell
    recs = [r for k, r in t.ckpt.records.items() if k.startswith(f"B{beta:g}|d{d:g}|ee{ee:g}|ei{ei:g}|")]
    rows = _search_rows(recs, drift=d)
    coarse = [r for r in rows if any(math.isclose(r["b"], b, rel_tol=1e-12) for b in T149_COARSE_B)]

    def pk(rs, lo=0.0, hi=math.inf):
        rs = [{"b": r["b"], "k_rho_i": r["k_rho_i"], "best": r["best"]} for r in rs if lo <= r["k_rho_i"] < hi]
        return _lw_peaks(rs, rs[0]["b"], rs[-1]["b"]) if rs else None

    out = {"beta": beta, "drift": d, "eta_e": ee, "eta_i": ei, "sigma": SIGMA_PER_BETA * beta,
           "n_searches": len(rows), "coarse_rows": coarse, "all_rows": rows,
           "peaks_coarse": pk(coarse), "peaks_all_points": pk(rows),
           "peak_below_k_rho_i_8": pk(rows, 0.0, 8.0), "peak_below_k_rho_i_15": pk(rows, 0.0, 15.0),
           "bands": bands, "no_root_k_rho_i": [r["k_rho_i"] for r in rows if not r["roots"]],
           "incomplete": [r["k_rho_i"] for r in rows if not r["complete"]],
           "errors": [{"k_rho_i": r["k_rho_i"], "error": r["error"]} for r in rows if r["error"]],
           "widened_k_rho_i": [r["k_rho_i"] for r in rows if r["widened"]],
           "search_seconds": round(sum(r["seconds"] for r in rows), 1)}
    return out


def t149(max_units: int | None = None, timing: bool = False) -> int:
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter

    header = {"script": "t144_eta_scan --t149", "version": 1, "coarse_b": list(T149_COARSE_B), "item1": T149_ITEM1,
              "item2": T149_ITEM2, "item2_centres_b": T149_ITEM2_CENTRES_B, "item3": T149_ITEM3, "deep_l": DEEP_L,
              "harmonic_floor": HARMONIC_FLOOR_L, "floors_shallow": L_FLOORS_SHALLOW,
              "span": "min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25", "edge_gap": LW_EDGE_GAP, "widen": LW_WIDEN}
    ckpt = JsonlCheckpoint(T149_CKPT, header)
    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    rep = RunReporter(title="T-149 long-wave drift scan" + (" (timing)" if timing else ""), kind="t149",
                      resume_argv=[sys.executable, str(Path(__file__).resolve()), "--t149"],
                      artifacts={"checkpoint": T149_CKPT, "output": T149_OUT}, run_key=f"t149:{T149_OUT}", workers=1)
    # planned units (the refinements join their phase as they run)
    K = _T149.key
    plan = {"gate": [K(*T149_ITEM2, b) for b in T149_ITEM2_CENTRES_B],
            "coarse": [K(*c, b) for c in T149_ITEM1 for b in T149_COARSE_B],
            "bands": [K(*c, float(bc * (1.0 + x))) for c in T149_ITEM1 for _, bc in _t149_centres(c[1])
                      for x in np.linspace(-0.12, 0.12, 13)] +
                     [K(*T149_ITEM2, float(bc * (1.0 + x))) for bc in T149_ITEM2_CENTRES_B
                      for x in np.linspace(-0.10, 0.10, 17)]}
    rep.plan([Phase(name, list(dict.fromkeys(keys))) for name, keys in plan.items()])
    for name, keys in plan.items():
        for k in keys:
            if k in ckpt:
                rep.unit_done(name, k, seconds=ckpt.get(k)["seconds"], already=True)
    rep.flush()
    t = _T149(ckpt, rep, pause, max_units)
    print(f"T-149: {len(ckpt)} searches already in the checkpoint", flush=True)
    try:
        if timing:                                       # four of the costliest searches, into the same checkpoint
            for (beta, d, ee, ei), b in (((0.3, 0.1, 0.0, 0.0), T149_COARSE_B[-1]),
                                         ((0.3, 0.05, 1.0, 1.0), _t149_centres(0.05)[2][1]),
                                         ((0.3, 0.1, 1.0, 1.0), _t149_centres(0.1)[2][1]),
                                         ((0.3, 0.05, 0.0, 0.0), _t149_centres(0.05)[1][1])):
                t.rec("timing", beta, d, ee, ei, b)
            rep.close(state="finished", message="timing done")
            return 0
        # gate: drift 0.22 (0, 0) at the two band centres against job A
        lwa = {(c["eta_e"], c["eta_i"]): c for c in json.loads(LWA_OUT.read_text(encoding="utf-8"))["cells"]}
        gate_rows = []
        for ib in (5, 9):
            b = float(LW_B[ib])
            r = t.rec("gate", *T149_ITEM2, b)
            old = next(x for x in lwa[(0.0, 0.0)]["rows"] if x["b"] == b)
            worst, ok = 0.0, len(old["roots"]) == len(r["roots"])
            for ro in old["roots"]:
                rn = min(r["roots"], key=lambda x: abs(complex(x["wr_over_Om"] - ro["wr_over_Om"],
                                                                x["gamma_over_Om"] - ro["gamma_over_Om"])))
                worst = max(worst, abs(rn["gamma_over_Om"] - ro["gamma_over_Om"]) / abs(ro["gamma_over_Om"]))
            gate_rows.append({"b": b, "k_rho_i": b * KR_PER_B, "old_n_roots": len(old["roots"]),
                              "new_n_roots": len(r["roots"]), "worst_rel_gamma": worst,
                              "pass": ok and worst <= 1e-8})
        # item 1
        results = {}
        for cell in T149_ITEM1:
            for b in T149_COARSE_B:
                t.rec("coarse", *cell, b)
            results[cell] = [dict(n=n, **t.band("bands", cell, bc, 0.12, 13)) for n, bc in _t149_centres(cell[1])]
        # item 2
        results[T149_ITEM2] = [dict(n=n, **t.band("bands", T149_ITEM2, bc, 0.10, 17))
                               for n, bc in zip((1, 2), T149_ITEM2_CENTRES_B)]
        spent = sum(r["seconds"] for r in ckpt.records.values()
                    if r.get("beta") != T149_ITEM3[0] or r.get("drift") != T149_ITEM3[1])
        run3 = spent < T149_ITEM3_BUDGET_S
        print(f"items 1 and 2: {spent:.0f} s of search time; item 3 {'runs' if run3 else 'skipped'}", flush=True)
        if run3:
            for b in T149_COARSE_B:
                t.rec("coarse", *T149_ITEM3, b)
            results[T149_ITEM3] = [dict(n=n, **t.band("bands", T149_ITEM3, bc, 0.12, 13))
                                   for n, bc in _t149_centres(T149_ITEM3[1])]
        cells = [_t149_cell_summary(t, cell, bands) for cell, bands in results.items()]
        worst_edge = []
        for c in cells:
            for r in c["all_rows"]:
                lo, hi = r["span_attempts"][-1]["span"]
                for x in r["roots"]:
                    gap = min(x["wr_over_kVE"] - lo, hi - x["wr_over_kVE"])
                    if gap < LW_EDGE_GAP:
                        worst_edge.append({"drift": c["drift"], "k_rho_i": r["k_rho_i"], "gap": gap})
        out = {"test": "T-149", "date": dt.date.today().isoformat(), "script": "scripts/t144_eta_scan.py --t149",
               "git_head": _git("rev-parse", "--short", "HEAD"),
               "kernel_commit": _git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
               "what": _LW_WHAT.replace("drift 0.22, beta 0.3, sigma 0.645", "drift and beta per cell, "
                                        "sigma = SIGMA_PER_BETA beta") +
                       " No growth at a search means: no growing root in the span between the harmonics (strips "
                       "straddling the real axis, any growth rate) and none above 5e-4 Omega_i in the small "
                       "rectangles over each harmonic (deep stage), or none above the last floor where the deep "
                       "stage is off.  A search that holds a root above 0.03 Omega_i stops at that floor stage.",
               "coarse_b": list(T149_COARSE_B), "kr_per_b": KR_PER_B,
               "gate": {"rule": "drift 0.22 (0, 0) at k rho_i 4.84 and 9.28 reproduces job A (every root, gamma to "
                                "1e-8 relative, same root count)", "rows": gate_rows,
                        "pass": all(g["pass"] for g in gate_rows)},
               "item3_ran": run3, "item12_search_seconds": round(spent, 1),
               "roots_within_edge_gap_of_final_span": worst_edge, "cells": cells}
        _write(T149_OUT, out)
    except _Stop as stop:
        rep.close(state="paused", message=f"{stop}: {len(ckpt)} searches in the checkpoint")
        print(f"stopped ({stop}) with {len(ckpt)} searches in the checkpoint; run again to continue", flush=True)
        return 3 if str(stop) == "pause" else 0
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    verdict = "gate pass" if out["gate"]["pass"] else "gate FAIL"
    rep.close(state="finished", message=f"Saved {T149_OUT.name}; {verdict}")
    print(f"saved {T149_OUT}; {verdict}", flush=True)
    assert out["gate"]["pass"], out["gate"]["rows"]
    return 0


# ----------------------------------------------------------------------------------------------- merge
def merge() -> None:
    cells = []
    for beta in BETAS:
        data = json.loads(row_path(beta).read_text(encoding="utf-8"))
        cells += list(data["cells"].values())
    want = {(be, d, ee, ei) for be in BETAS for d in DRIFTS for ee in ETA_ES for ei in ETA_IS}
    have = {(c["beta"], c["drift"], c["eta_e"], c["eta_i"]) for c in cells}
    missing = sorted(want - have)
    assert not missing, f"cells missing: {missing}"
    cells = [c for c in cells if (c["beta"], c["drift"], c["eta_e"], c["eta_i"]) in want]
    cells.sort(key=lambda c: (c["beta"], c["eta_e"], c["drift"], c["eta_i"]))
    by = {(c["beta"], c["drift"], c["eta_e"], c["eta_i"]): c for c in cells}

    # gate 1: eta_i = eta_e = 0 reproduces the t139 model (a) map
    ref = json.loads(T139_REF.read_text(encoding="utf-8"))["rows"]
    g1 = []
    for beta in BETAS:
        for d in DRIFTS:
            r = next(x for x in ref if x["beta"] == beta and x["drift"] == d)
            pk = by[(beta, d, 0.0, 0.0)]["peak"]
            if r["gamma_over_Om"] is None or pk is None:
                ok = r["gamma_over_Om"] is None and pk is None
                rg = rb = None
            else:
                rg = abs(pk["gamma_over_Om"] - r["gamma_over_Om"]) / abs(r["gamma_over_Om"])
                rb = abs(pk["b"] - r["b_at_peak"]) / abs(r["b_at_peak"])
                ok = rg < 1e-9 and rb < 1e-9
            g1.append({"beta": beta, "drift": d, "t139_gamma": r["gamma_over_Om"],
                       "gamma": None if pk is None else pk["gamma_over_Om"], "rel_gamma": rg, "rel_b": rb, "pass": ok})
    assert all(x["pass"] for x in g1), f"gate 1 failed: {[x for x in g1 if not x['pass']]}"

    # gate 3: errors recorded per cell
    errs = [{"beta": c["beta"], "drift": c["drift"], "eta_e": c["eta_e"], "eta_i": c["eta_i"], "errors": c["errors"]}
            for c in cells if c["errors"]]
    incomplete = [{"beta": c["beta"], "drift": c["drift"], "eta_e": c["eta_e"], "eta_i": c["eta_i"],
                   "n_incomplete": sum(1 for pt in c["curve"] if not pt.get("complete", False))}
                  for c in cells if not c["all_complete"]]

    # flags
    flags = []
    for c in cells:
        pk = c["peak"]
        tag = {"beta": c["beta"], "drift": c["drift"], "eta_e": c["eta_e"], "eta_i": c["eta_i"]}
        if pk is not None:
            if pk["i_b"] in (0, len(B_GRID) - 1):
                flags.append({**tag, "flag": "peak at end of B_GRID", "b": pk["b"]})
            lo, hi = c["search_span_kVE"]
            x = pk["wr_over_kVE"]
            if x is not None and (x - lo < EDGE_TOL or hi - x < EDGE_TOL):
                flags.append({**tag, "flag": "Re omega / k V_E within 0.05 of the span edge", "wr_over_kVE": x,
                              "span": [lo, hi]})
            base = by[(c["beta"], c["drift"], c["eta_e"], 0.0)]["peak"]
            if base is None and pk["gamma_over_Om"] > 0.1:
                flags.append({**tag, "flag": "growth > 0.1 Omega_i where eta_i = 0 has none",
                              "gamma_over_Om": pk["gamma_over_Om"]})

    gate2_path = FINDINGS / "t144_eta_scan_gate2.json"
    out = {
        "test": "T-144", "date": dt.date.today().isoformat(), "script": "scripts/t144_eta_scan.py",
        "git_head": _git("rev-parse", "--short", "HEAD"),
        "kernel_commit": _git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
        "what": "disp_lhd model (a) (unmagnetised ions) with eta_i: growth over k; deuterium, tau 1, beta_i = beta/2, "
                "sigma = SIGMA_PER_BETA beta; gamma and Re omega in Omega_i; peak = largest positive gamma over B_GRID",
        "grid": {"drift": DRIFTS, "beta": BETAS, "eta_e": ETA_ES, "eta_i": ETA_IS, "b": "geomspace(0.03, 6, 90)",
                 "sigma_per_beta": SIGMA_PER_BETA, "k_rho_i_split": K_SPLIT,
                 "re_span": "None (kernel default -0.02..0.999 k V_E) at eta_i 0, else "
                            "(min(0, eta_i/2) - 0.25, max(1, eta_i/2) + 0.25) k V_E"},
        "gate1": {"pass": True, "rows": g1},
        "gate2": json.loads(gate2_path.read_text(encoding="utf-8")) if gate2_path.exists() else None,
        "gate3": {"cells_with_errors": errs, "cells_with_incomplete_search": incomplete},
        "flags": flags, "cells": cells,
    }
    _write(FINDINGS / "t144_eta_scan.json", out)
    print(f"merged {len(cells)} cells; gate 1 pass; errors in {len(errs)} cells; incomplete search in "
          f"{len(incomplete)} cells; {len(flags)} flags", flush=True)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--beta", type=float)
    ap.add_argument("--eta-e", type=float, choices=ETA_ES)
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--gate2", action="store_true")
    ap.add_argument("--mag-timing", action="store_true")
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--magnetised", action="store_true")
    ap.add_argument("--longwave", action="store_true")
    ap.add_argument("--longwave-eta0", action="store_true")
    ap.add_argument("--longwave-ext", action="store_true")
    ap.add_argument("--t149", action="store_true")
    ap.add_argument("--t149-timing", action="store_true")
    ap.add_argument("--max-units", type=int,
                    help="--magnetised / --longwave* / --t149 only: stop after this many new searches (smoke)")
    a = ap.parse_args(argv)
    if a.t149 or a.t149_timing:
        raise SystemExit(t149(a.max_units, timing=a.t149_timing))
    if a.magnetised:
        raise SystemExit(magnetised(a.max_units))
    if a.longwave:
        raise SystemExit(longwave(a.max_units))
    if a.longwave_eta0:
        raise SystemExit(longwave_eta0(a.max_units))
    if a.longwave_ext:
        raise SystemExit(longwave_ext(a.max_units))
    if a.merge:
        merge()
    elif a.gate2:
        gate2()
    elif a.mag_timing:
        mag_timing()
    elif a.timing:
        run_row(0.3, list(TIMING_CELLS))
    elif a.beta is not None:
        if a.beta not in BETAS:
            ap.error(f"--beta must be one of {BETAS}")
        etas_e = ETA_ES if a.eta_e is None else (a.eta_e,)
        run_row(a.beta, [(d, ee, ei) for ee in etas_e for d in DRIFTS for ei in ETA_IS])
    else:
        ap.error("give --beta, --timing, --gate2, --mag-timing or --merge")


if __name__ == "__main__":
    main()
