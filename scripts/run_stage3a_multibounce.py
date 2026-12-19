"""Stage 3A' Task S3b driver: confined ions through many passes of the wave layer.

Task S3 showed that a thermal ion gains energy on one pass through the wave layer.  This driver
follows the same ions (``opentrap.multibounce``) through ``M_CROSS`` passes to see whether the
single-pass kicks add up (irreversible heating) or are handed back.

Per Part B case (run order: all single-pass field scans first, then per case ``main0``, ``main1``):

* ``scan``  -- one pass at amplitude 1/8 for a set of field offsets (resonance width);
* ``main0`` -- ``M_CROSS`` passes: the main amplitudes (velocity samples of chunk 0), the twin
  divergence test, the detuned control and the half-step control;
* ``main1`` -- the main amplitudes again (chunk 1).

Shared-workstation discipline: one process, GPU by default, idle priority, single BLAS thread.
Every finished unit is stored as compressed ``.npz`` files under ``--raw-dir`` and recorded in
``<out>.checkpoint.jsonl``; a re-run resumes.  Pause (``<out>.pause``, the repository ``PAUSE``,
``OPENTRAP_HOME/PAUSE`` or the Run Console) stops within a second and exits with code 3; the unit
in progress is redone on resume.

Usage:
    python scripts/run_stage3a_multibounce.py [--device auto|cpu|cuda:0] [--cases P7-L5 ...]
        [--m-cross 80] [--n-v 256] [--fresh] [--assemble-only] [--quick]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Any

# Strictly single-threaded BLAS/OpenMP on the shared workstation
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

import opentrap.multibounce as mb  # noqa: E402
from opentrap.runctl import (  # noqa: E402
    JsonlCheckpoint,
    PauseRequest,
    Phase,
    RunReporter,
    atomic_write_json,
    lower_priority,
    priority_class,
    set_priority,
    strip_fresh_flag,
)
from opentrap.testparticle import PART_B_CASES  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "findings" / "stage3a_multibounce.json"
DEFAULT_RAW = ROOT / "findings_raw" / "stage3a_multibounce_raw"

CASE_ORDER = ("P7-L5", "B5-L5", "P7-L10", "B5-L10")
AMPS = (("1/128", 1 / 128), ("1/32", 1 / 32), ("3/64", 3 / 64), ("1/16", 1 / 16), ("3/32", 3 / 32),
        ("1/8", 1 / 8), ("3/16", 3 / 16), ("1/4", 1 / 4), ("1/2", 1 / 2))
M_CROSS = 80
N_V = 256
N_PH = 16
SEED = 20261207
TWIN_SEED = 20261208
SCAN_B = (0.990, 0.995, 0.998, 0.999, 1.000, 1.001, 1.002, 1.003, 1.005, 1.010, 1.020)
SCAN_A = ("1/8", 1 / 8)
TWIN_AMPS = (("1/32", 1 / 32), ("1/16", 1 / 16), ("1/8", 1 / 8), ("1/4", 1 / 4))
TWIN_N_V = 32
TWIN_EPS = 1e-7
HALFSTEP_AMPS = (("1/32", 1 / 32), ("1/16", 1 / 16), ("1/8", 1 / 8))
HALFSTEP_N_V = 64
DETUNED = {"a": ("1/4", 1 / 4), "b_scale": 1.01, "n_v": 64}
N_CHUNKS = 2

QUICK = {
    "cases": ["B5-L5"], "amps": (("1/8", 1 / 8), ("1/2", 1 / 2)), "m_cross": 3, "n_v": 4, "n_ph": 4,
    "scan_b": (1.000, 1.010), "twin_amps": (("1/8", 1 / 8),), "twin_n_v": 2,
    "halfstep_amps": (("1/8", 1 / 8),), "halfstep_n_v": 2, "detuned_n_v": 2,
}

UNITS = ("scan", "main0", "main1")
SPREAD_FLOOR = 1e-3
_SLUG_RE = re.compile(r"[^A-Za-z0-9.=-]")


class _Paused(Exception):
    pass


# ----------------------------------------------------------------------------------------------
# configuration and units
# ----------------------------------------------------------------------------------------------

def build_config(args: argparse.Namespace) -> dict[str, Any]:
    """All constants actually used by this invocation (quick mode and CLI overrides applied)."""
    q = bool(args.quick)
    cfg: dict[str, Any] = {
        "amps": [list(x) for x in (QUICK["amps"] if q else AMPS)],
        "m_cross": int(QUICK["m_cross"] if q else M_CROSS),
        "n_v": int(QUICK["n_v"] if q else N_V),
        "n_ph": int(QUICK["n_ph"] if q else N_PH),
        "seed": SEED, "twin_seed": TWIN_SEED,
        "scan_b": list(QUICK["scan_b"] if q else SCAN_B), "scan_a": list(SCAN_A),
        "twin_amps": [list(x) for x in (QUICK["twin_amps"] if q else TWIN_AMPS)],
        "twin_n_v": int(QUICK["twin_n_v"] if q else TWIN_N_V), "twin_eps": TWIN_EPS,
        "halfstep_amps": [list(x) for x in (QUICK["halfstep_amps"] if q else HALFSTEP_AMPS)],
        "halfstep_n_v": int(QUICK["halfstep_n_v"] if q else HALFSTEP_N_V),
        "detuned": {"a": list(DETUNED["a"]), "b_scale": DETUNED["b_scale"],
                    "n_v": int(QUICK["detuned_n_v"] if q else DETUNED["n_v"])},
        "n_chunks": N_CHUNKS, "steps_per_Tp": dict(mb.STEPS_PER_TP), "quick": q,
    }
    if args.m_cross is not None:
        cfg["m_cross"] = int(args.m_cross)
    if args.n_v is not None:
        cfg["n_v"] = int(args.n_v)
    return cfg


def unit_members(cfg: dict[str, Any], unit: str) -> tuple[list[dict[str, Any]], int]:
    """Members and ``m_cross`` of one unit."""
    n_v, n_ph = cfg["n_v"], cfg["n_ph"]
    if unit == "scan":
        a = float(cfg["scan_a"][1])
        return [{"a": a, "b_scale": float(b), "n_v": n_v, "n_ph": n_ph, "seed": SEED, "label": f"scan b={b:.3f}"}
                for b in cfg["scan_b"]], 1
    k = 0 if unit == "main0" else 1
    mem = [{"a": float(a), "n_v": n_v, "n_ph": n_ph, "seed": SEED, "chunk": (k, N_CHUNKS), "label": f"a={frac}"}
           for frac, a in cfg["amps"]]
    if unit == "main0":
        mem += [{"a": float(a), "n_v": cfg["twin_n_v"], "n_ph": n_ph, "twin_eps": cfg["twin_eps"], "seed": TWIN_SEED,
                 "label": f"twin a={frac}"} for frac, a in cfg["twin_amps"]]
        det = cfg["detuned"]
        mem.append({"a": float(det["a"][1]), "b_scale": float(det["b_scale"]), "n_v": det["n_v"], "n_ph": n_ph,
                    "seed": SEED, "label": f"detuned b={det['b_scale']:.3f} a={det['a'][0]}"})
        mem += [{"a": float(a), "n_v": cfg["halfstep_n_v"], "n_ph": n_ph, "seed": SEED, "steps_mult": 2,
                 "label": f"halfstep a={frac}"} for frac, a in cfg["halfstep_amps"]]
    return mem, int(cfg["m_cross"])


def member_ions(m: dict[str, Any]) -> int:
    n_v = m["n_v"] / N_CHUNKS if m.get("chunk") is not None else m["n_v"]
    return int(round(n_v * m["n_ph"] * (2 if m.get("twin_eps", 0.0) > 0.0 else 1)))


def unit_weight(case_name: str, cfg: dict[str, Any], unit: str) -> float:
    """Expected particle-steps of a unit (prior weight for the progress bar)."""
    case = PART_B_CASES[case_name]
    v_t = case.make_species().v_t
    T_p = mb.case_frequencies(case)["T_p"]
    members, m_cross = unit_members(cfg, unit)
    tot = 0.0
    for m in members:
        dt = T_p / (mb.STEPS_PER_TP[case.species_name] * int(m.get("steps_mult", 1)))
        tot += member_ions(m) * m_cross * math.pi * case.L * 0.884 / (v_t * dt)
    return tot


def slug(label: str) -> str:
    return _SLUG_RE.sub("_", label)


def unit_files(case_name: str, unit: str, labels: list[str]) -> list[str]:
    return [f"{case_name}__{unit}__{slug(lb)}.npz" for lb in labels]


# ----------------------------------------------------------------------------------------------
# storage
# ----------------------------------------------------------------------------------------------

def _json_default(o: Any) -> Any:
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, tuple):
        return list(o)
    raise TypeError(f"not JSON serialisable: {type(o).__name__}")


def save_result(path: Path | str, res: dict[str, Any]) -> None:
    """Store one member result: every array as itself plus a 0-d string array ``meta`` (JSON of the rest)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = {k: v for k, v in res.items() if isinstance(v, np.ndarray)}
    if "meta" in arrays:
        raise ValueError("result may not contain an array called 'meta'")
    meta = {k: v for k, v in res.items() if not isinstance(v, np.ndarray)}
    arrays["meta"] = np.array(json.dumps(meta, default=_json_default))
    tmp = path.parent / f".{path.name}.{os.getpid()}.tmp"
    try:
        with open(tmp, "wb") as fh:
            np.savez_compressed(fh, **arrays)
        os.replace(tmp, path)
    except BaseException:
        try:
            tmp.unlink()
        except OSError:
            pass
        raise


def load_result(path: Path | str) -> dict[str, Any]:
    """Inverse of :func:`save_result`."""
    with np.load(Path(path), allow_pickle=False) as z:
        out: dict[str, Any] = json.loads(str(z["meta"][()]))
        for k in z.files:
            if k != "meta":
                out[k] = z[k]
    if "chunk" in out:
        out["chunk"] = list(out["chunk"]) if out["chunk"] is not None else None
    return out


def strict_json(o: Any) -> Any:
    """Plain JSON types only; non-finite floats become ``None``."""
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


def unit_done_in(ckpt: JsonlCheckpoint, raw_dir: Path, key: str) -> bool:
    rec = ckpt.get(key)
    if not isinstance(rec, dict) or not isinstance(rec.get("files"), list):
        return False
    return all((raw_dir / f).is_file() for f in rec["files"])


def load_unit(ckpt: JsonlCheckpoint, raw_dir: Path, key: str) -> dict[str, dict[str, Any]]:
    """Results of a finished unit by label."""
    rec = ckpt.get(key)
    return {lb: load_result(raw_dir / f) for lb, f in zip(rec["labels"], rec["files"])}


# ----------------------------------------------------------------------------------------------
# reductions
# ----------------------------------------------------------------------------------------------

def scan_row(res: dict[str, Any]) -> dict[str, Any]:
    k = res["k_hist"]
    ok = res["n_cross"] >= 1
    d = (k[ok, 1] - k[ok, 0]) / res["T_J"]
    n = int(np.count_nonzero(ok))
    return {
        "label": res["label"], "b_scale": float(res["b_scale"]), "delta": res["frequencies"].get("delta"),
        "rms_kick_over_T": float(math.sqrt(float(np.mean(d * d)))) if n else float("nan"),
        "mean_dK_over_T": float(np.mean(d)) if n else float("nan"), "n_ions": n,
    }


def main_parts(by_unit: dict[str, dict[str, dict[str, Any]]], label: str) -> list[dict[str, Any]]:
    return [by_unit[u][label] for u in ("main0", "main1") if u in by_unit and label in by_unit[u]]


def main_rows(cfg: dict[str, Any], by_unit: dict[str, dict[str, dict[str, Any]]]) -> list[dict[str, Any]]:
    rows = []
    for frac, a in cfg["amps"]:
        label = f"a={frac}"
        parts = main_parts(by_unit, label)
        if not parts:
            continue
        res = mb.merge_bounce_results(parts) if len(parts) > 1 else parts[0]
        rows.append({"label": label, "a": float(a), "n_ions": int(len(res["n_cross"])),
                     "steps_per_Tp": int(res["steps_per_Tp"]), "chunks": len(parts),
                     "stats": mb.bounce_statistics(res)})
    return rows


def assemble_case(case_name: str, cfg: dict[str, Any], by_unit: dict[str, dict[str, dict[str, Any]]]) -> dict[str, Any]:
    case = PART_B_CASES[case_name]
    out: dict[str, Any] = {
        "frequencies": mb.case_frequencies(case), "L": case.L, "sigma_z": case.sigma_z, "E0_sat": case.E0_sat,
        "main": main_rows(cfg, by_unit), "halfstep": [], "detuned": None, "twins": [], "scan": [],
    }
    m0 = by_unit.get("main0", {})
    for frac, a in cfg["halfstep_amps"]:
        res = m0.get(f"halfstep a={frac}")
        if res is not None:
            out["halfstep"].append({"label": res["label"], "a": float(a), "stats": mb.bounce_statistics(res)})
    for lb, res in m0.items():
        if lb.startswith("detuned"):
            out["detuned"] = {"label": lb, "a": float(res["a"]), "b_scale": float(res["b_scale"]),
                              "stats": mb.bounce_statistics(res)}
    for frac, a in cfg["twin_amps"]:
        res = m0.get(f"twin a={frac}")
        if res is not None:
            out["twins"].append({"label": res["label"], "a": float(a), "stats": mb.bounce_statistics(res),
                                 "divergence": mb.twin_divergence(res)})
    sc = by_unit.get("scan", {})
    for b in cfg["scan_b"]:
        res = sc.get(f"scan b={b:.3f}")
        if res is not None:
            out["scan"].append(scan_row(res))
    return out


def assemble(out_path: Path, raw_dir: Path, ckpt: JsonlCheckpoint, cfg: dict[str, Any], cases: list[str],
             device: str) -> dict[str, Any]:
    by_key: dict[str, Any] = {}
    payload_cases: dict[str, Any] = {}
    complete = True
    for c in cases:
        by_unit = {}
        for u in UNITS:
            key = f"{c}:{u}"
            if unit_done_in(ckpt, raw_dir, key):
                by_unit[u] = load_unit(ckpt, raw_dir, key)
                rec = ckpt.get(key)
                by_key[key] = {"wall_s": rec.get("wall_s"), "steps_done": rec.get("steps_done"),
                               "n_ions": rec.get("n_ions"), "device": rec.get("device")}
            else:
                complete = False
        payload_cases[c] = assemble_case(c, cfg, by_unit)
    devices = sorted({str(v.get("device")) for v in by_key.values() if v.get("device")})
    payload = {
        "task": "S3b",
        "complete": complete,
        "config": {**cfg, "cases": list(cases), "device": device, "devices_used": devices,
                   "case_order": list(CASE_ORDER), "raw_dir": str(raw_dir)},
        "timing": {"wall_s_total": float(sum(float(v["wall_s"] or 0.0) for v in by_key.values())),
                   "steps_total": int(sum(int(v["steps_done"] or 0) for v in by_key.values())),
                   "by_unit": by_key},
        "cases": payload_cases,
    }
    atomic_write_json(out_path, strict_json(payload))
    return payload


def _fmt(v: Any, spec: str = ".4g") -> str:
    return format(v, spec) if isinstance(v, (int, float)) and v is not None and math.isfinite(v) else "-"


def print_tables(payload: dict[str, Any]) -> None:
    for c, d in payload["cases"].items():
        print(f"\n{c}:  {'label':<26} {'D after last pass':>22} {'rms first kick / T':>20}", flush=True)
        rows = list(d["main"]) + list(d["halfstep"]) + ([d["detuned"]] if d["detuned"] else []) + list(d["twins"])
        for r in rows:
            st = r.get("stats") or {}
            dl = f"{_fmt(st.get('D_last'))} +- {_fmt(st.get('D_last_se'), '.2g')}"
            print(f"{'':6} {r['label']:<26} {dl:>22} {_fmt(st.get('rms_kick1_over_T')):>20}", flush=True)


# ----------------------------------------------------------------------------------------------
# console views
# ----------------------------------------------------------------------------------------------

def _pos(v: Any) -> bool:
    return isinstance(v, (int, float)) and math.isfinite(v) and v > 0.0


def build_spread_view(case_name: str, members: list[dict[str, Any]]) -> dict[str, Any]:
    """``members``: dicts with ``label``, ``k_hist``, ``n_cross``, ``T_J`` (snapshot or finished results)."""
    series: list[dict[str, Any]] = []
    x_max = 1.0
    for m in members:
        if not str(m["label"]).startswith("a=") or len(series) >= 11:
            continue
        cur = mb.spread_curve(m["k_hist"], m["n_cross"], m["T_J"])
        if not cur["m"]:
            continue
        xs = cur["m"][:2000]
        ys = [max(float(y), SPREAD_FLOOR) if math.isfinite(y) else SPREAD_FLOOR for y in cur["D"][:2000]]
        x_max = max(x_max, xs[-1])
        series.append({"name": f"wave strength {str(m['label'])[2:]}", "x": xs, "y": ys, "dash": False})
    series.append({"name": "independent kicks", "x": [1.0, x_max], "y": [1.0, 1.0], "dash": True})
    return {
        "schema": 1, "kind": "line", "title": f"Do the kicks add up? ({case_name})",
        "note": "Near 1: every pass adds heat. Falling away: the ion hands the energy back.",
        "x": {"label": "Passes through the wave layer", "log": False},
        "y": {"label": "Energy spread relative to independent kicks", "log": True},
        "series": series,
    }


def build_summary_view(summary: dict[str, list[dict[str, Any]]]) -> dict[str, Any]:
    series = []
    for c in CASE_ORDER:
        rows = summary.get(c)
        if not rows:
            continue
        pts = [(r["a"], max(float(r["stats"]["D_last"]), SPREAD_FLOOR)) for r in rows
               if _pos(r["a"]) and isinstance(r["stats"].get("D_last"), (int, float))
               and math.isfinite(r["stats"]["D_last"])]
        if pts:
            series.append({"name": c, "x": [p[0] for p in pts], "y": [p[1] for p in pts], "dash": False})
    return {
        "schema": 1, "kind": "scatter", "title": "Heating after many passes, by wave strength",
        "note": "1: the kicks add up like independent ones. Well below 1: most of the heat is handed back.",
        "x": {"label": "Wave strength (fraction of nominal)", "log": True},
        "y": {"label": "Energy spread after the last pass, relative to independent kicks", "log": True},
        "series": series,
    }


def build_width_view(scans: dict[str, list[dict[str, Any]]]) -> dict[str, Any]:
    series = []
    for c in CASE_ORDER:
        rows = scans.get(c)
        if not rows:
            continue
        ref = next((r["rms_kick_over_T"] for r in rows if abs(r["b_scale"] - 1.0) < 1e-12), None)
        if not _pos(ref):
            continue
        pts = [((r["b_scale"] - 1.0) * 100.0, r["rms_kick_over_T"] / ref) for r in rows if _pos(r["rms_kick_over_T"])]
        series.append({"name": c, "x": [p[0] for p in pts], "y": [p[1] for p in pts], "dash": False})
    return {
        "schema": 1, "kind": "line", "title": "How sharp is the resonance? (one pass)",
        "note": "Kick size on a single pass as the magnetic field is moved off the nominal value.",
        "x": {"label": "Magnetic field offset (%)", "log": False},
        "y": {"label": "Single-pass kick (relative to no offset)", "log": True},
        "series": series,
    }


def _publish(reporter: RunReporter, view_id: str, builder: Any, *args: Any) -> None:
    try:
        reporter.publish_view(view_id, builder(*args))
    except Exception as exc:                                     # monitoring never stops a run
        reporter._note_view_failure(exc)


# ----------------------------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------------------------

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 3A' Task S3b: many passes of the wave layer.")
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    p.add_argument("--device", default="auto", help="auto | cpu | cuda:0")
    p.add_argument("--cases", nargs="+", choices=list(CASE_ORDER), default=None)
    p.add_argument("--m-cross", type=int, default=None)
    p.add_argument("--n-v", type=int, default=None)
    p.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    p.add_argument("--assemble-only", action="store_true", help="only write --out from finished units")
    p.add_argument("--quick", action="store_true", help="tiny smoke configuration (tests)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    out_path = Path(args.out).resolve()
    raw_dir = Path(args.raw_dir).resolve()
    cfg = build_config(args)
    sel = set(args.cases) if args.cases else set(QUICK["cases"] if args.quick else CASE_ORDER)
    cases = [c for c in CASE_ORDER if c in sel]
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "run_stage3a_multibounce", **cfg}

    if args.assemble_only:
        if not ckpt_path.exists():
            print(f"nothing to assemble: {ckpt_path} does not exist", flush=True)
            return 1
        ckpt = JsonlCheckpoint(ckpt_path, header)
        payload = assemble(out_path, raw_dir, ckpt, cfg, cases, str(args.device))
        print_tables(payload)
        print(f"\nAssembled -> {out_path} (complete={payload['complete']})", flush=True)
        return 0

    pause = PauseRequest(out_path.with_suffix(".pause"))
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()}); delete it to run", flush=True)
        return 3

    level = "idle"
    lower_priority(level)
    device = str(args.device)
    if device == "auto":
        device = "cuda:0" if mb.cuda_available() else "cpu"
    print(f"=== Stage 3A' S3b many-pass test particles (device={device}, prio={priority_class()}, "
          f"quick={cfg['quick']}, m_cross={cfg['m_cross']}, n_v={cfg['n_v']}) ===", flush=True)

    ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    raw_dir.mkdir(parents=True, exist_ok=True)

    order = [(c, "scan") for c in cases] + [(c, u) for c in cases for u in ("main0", "main1")]
    phase_of = {(c, u): ("Single-pass scans" if u == "scan" else f"{c} many passes") for c, u in order}
    phases = [Phase("Single-pass scans", keys=[f"{c}:scan" for c in cases],
                    weights=[unit_weight(c, cfg, "scan") for c in cases], weights_quality="prior")]
    for c in cases:
        phases.append(Phase(f"{c} many passes", keys=[f"{c}:main0", f"{c}:main1"],
                            weights=[unit_weight(c, cfg, "main0"), unit_weight(c, cfg, "main1")],
                            weights_quality="prior"))

    resume_argv = [sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(sys.argv[1:])]
    reporter = RunReporter(
        title="Stage 3A' S3b: do the kicks add up?" + (" (quick)" if cfg["quick"] else ""),
        kind="generic",
        resume_argv=resume_argv,
        artifacts={"checkpoint": ckpt_path, "output": out_path, "raw": raw_dir},
        uses_gpu=device.startswith("cuda"),
        run_key=f"multibounce:{out_path}",
        workers=1,
        workers_max=1,
        fresh=args.fresh,
    )
    reporter.plan(phases)

    # replay finished units; publish views from them
    scans: dict[str, list[dict[str, Any]]] = {}
    summary: dict[str, list[dict[str, Any]]] = {}

    def refresh_scan(c: str) -> None:
        res = load_unit(ckpt, raw_dir, f"{c}:scan")
        scans[c] = [scan_row(r) for r in res.values()]

    def refresh_summary(c: str) -> dict[str, dict[str, dict[str, Any]]]:
        by_unit = {u: load_unit(ckpt, raw_dir, f"{c}:{u}") for u in ("main0", "main1")
                   if unit_done_in(ckpt, raw_dir, f"{c}:{u}")}
        summary[c] = main_rows(cfg, by_unit)
        return by_unit

    for c, u in order:
        key = f"{c}:{u}"
        if unit_done_in(ckpt, raw_dir, key):
            reporter.unit_done(phase_of[(c, u)], key, seconds=ckpt.get(key).get("wall_s"), already=True, flush=False)
            if u == "scan":
                refresh_scan(c)
    reporter.flush()
    for c in cases:
        if any(unit_done_in(ckpt, raw_dir, f"{c}:{u}") for u in ("main0", "main1")):
            refresh_summary(c)
    if scans:
        _publish(reporter, "width", build_width_view, scans)
    if summary:
        _publish(reporter, "summary", build_summary_view, summary)

    current_prio = level

    def sync_controls() -> bool:
        nonlocal current_prio
        flag_paused = pause.requested()
        ctrl = reporter.control()
        if ctrl.priority and ctrl.priority != current_prio:
            set_priority(ctrl.priority)
            current_prio = ctrl.priority
            print(f"[control] priority changed to {current_prio}", flush=True)
        return flag_paused or ctrl.pause

    if sync_controls():
        reporter.close(state="paused", message="Paused before starting units")
        print("PAUSED before starting; re-run to continue.", flush=True)
        return 3

    try:
        for c, u in order:
            key = f"{c}:{u}"
            if unit_done_in(ckpt, raw_dir, key):
                continue
            if sync_controls():
                raise _Paused(f"Paused before {key}")
            case = PART_B_CASES[c]
            members, m_cross = unit_members(cfg, u)
            reporter.unit_started(phase_of[(c, u)], key)
            reporter.set_activity(f"{c} {u}: starting")
            t_act = [0.0]
            t_view = [time.monotonic()]

            def progress(info: dict[str, Any], c: str = c, u: str = u) -> bool:
                if sync_controls():
                    return False
                now = time.monotonic()
                if now - t_act[0] >= 2.0:
                    t_act[0] = now
                    rate = info["steps_done"] / max(info["elapsed_s"], 1e-9)
                    reporter.set_activity(f"{c} {u}: {info['frac']:.0%} of passes, {rate:.2g} particle-steps/s")
                if u != "scan" and now - t_view[0] >= 10.0:
                    t_view[0] = now
                    try:
                        _publish(reporter, "spread", build_spread_view, c, info["snapshot"]())
                    except Exception as exc:
                        reporter._note_view_failure(exc)
                return True

            t0 = time.perf_counter()
            results = mb.run_bounce_batch(case, members, m_cross=m_cross, device=device, progress=progress)
            wall = time.perf_counter() - t0
            if any(r["aborted"] for r in results):
                raise _Paused(f"Paused during {key}; that unit is redone on resume")
            labels = [r["label"] for r in results]
            files = unit_files(c, u, labels)
            for r, f in zip(results, files):
                save_result(raw_dir / f, r)
            steps = int(sum(r["steps_done"] for r in results))
            n_ions = int(sum(r["n_particles"] for r in results))
            ckpt.append(key, {"wall_s": wall, "steps_done": steps, "n_ions": n_ions, "labels": labels,
                              "files": files, "device": device})
            reporter.unit_done(phase_of[(c, u)], key, seconds=wall)
            print(f"[{key}] {wall:.1f} s, {steps:.3g} particle-steps, {steps / max(wall, 1e-9):.3g} steps/s "
                  f"({n_ions} ions)", flush=True)
            if u == "scan":
                scans[c] = [scan_row(r) for r in results]
                _publish(reporter, "width", build_width_view, scans)
            else:
                by_unit = refresh_summary(c)
                _publish(reporter, "summary", build_summary_view, summary)
                merged = []
                for frac, _a in cfg["amps"]:
                    parts = main_parts(by_unit, f"a={frac}")
                    if parts:
                        merged.append(mb.merge_bounce_results(parts) if len(parts) > 1 else parts[0])
                _publish(reporter, "spread", build_spread_view, c, merged)
    except _Paused as stop:
        reporter.close(state="paused", message=str(stop))
        print(f"\nPAUSED: {stop}. Finished units are in {ckpt_path.name}; re-run to continue.", flush=True)
        return 3
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise

    try:
        reporter.set_activity("Assembling results")
        payload = assemble(out_path, raw_dir, ckpt, cfg, cases, device)
    except Exception as exc:
        reporter.close(state="failed", message=f"assembly: {type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print_tables(payload)
    t = payload["timing"]
    print(f"\nSaved -> {out_path} ({t['steps_total']:.3g} particle-steps in {t['wall_s_total']:.1f} s of unit time)",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
