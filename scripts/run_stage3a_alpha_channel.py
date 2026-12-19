"""Stage 3A' Task S6a driver: fusion alphas (and fuel ions) in the trapped waves of the R = 5, L = 10 m mirror.

Parts (each unit is one ``run_bounce_batch`` call, stored as one ``.npz`` per member):

* ``A`` -- footprints: one pass of alphas through the n = 3, 5, 13 waves at a small amplitude (check of the
  analytic first-order kick, ``opentrap.alpha_channel.kick_rms``);
* ``D`` -- fuel ions (p, B11; 300 keV thermal) through two passes of the n = 13 wave;
* ``E`` -- ejection: alphas in the n = 5 wave, some members with the n = 13 branch as a second wave (sharing
  the first wave's axial profile, a known limit of the kernel), followed for a fixed physical time ``t_max``
  (kernel ``max_steps``) or until the absorbing loss cone at pitch ``p_loss = sqrt(R - 1) = 2`` takes them.
  Two units ("long", "short"), each one kernel launch holding all its members.

For Part E only per-ion end states and decimated histories (every 64th pass and the powers of two) are kept;
the full histories are gigabytes.  Amplitudes are in units of ``E0_ref = 1e5 V/m``.

Shared-workstation discipline (as ``run_stage3a_multibounce.py``): one process, GPU by default, idle
priority, single BLAS thread, ``<out>.checkpoint.jsonl`` so a re-run resumes, pause via ``opentrap.runctl``
(exit code 3; the unit in progress is redone on resume).

Usage:
    python scripts/run_stage3a_alpha_channel.py [--part A D E][--device auto|cpu|cuda:0]
        [--out findings/stage3a_alpha_channel.json] [--raw-dir findings_raw/stage3a_alpha_channel_raw]
        [--fresh] [--assemble-only] [--quick] [--seed 20261207]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

# Strictly single-threaded BLAS/OpenMP on the shared workstation
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

import opentrap.multibounce as mb  # noqa: E402
from opentrap.alpha_channel import BRANCHES_R5_L10, MIRROR_RATIO_R5, branch_case  # noqa: E402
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

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "findings" / "stage3a_alpha_channel.json"
DEFAULT_RAW = ROOT / "findings_raw" / "stage3a_alpha_channel_raw"

SEED = 20261207
E0_REF = 1.0e5
PARTS = ("A", "D", "E")
P_LOSS = math.sqrt(MIRROR_RATIO_R5 - 1.0)                       # = 2

# Part A: footprints
A_BRANCHES = ("n3", "n5", "n13")
A_MEMBER = {"a": 0.02, "n_v": 1024, "n_ph": 16, "p_min": 0.2, "p_max": 2.0}
# n3 needs a slightly larger p_min: build_bounce_ensemble requires p_min L > 1.1 z_rec, and for the n3 layer
# (sigma_z = 0.262 m) z_rec = 7.05 sigma_z = 1.847 m, so p_min = 0.2 (2.0 m) is rejected; 0.21 is the smallest
# round value that passes.
A_P_MIN = {"n3": 0.21}
A_STEPS = {"n3": 140, "n5": 140, "n13": 280}
# Part E: ejection. First wave n5, second wave the n13 branch; every ion followed for the same physical time
# t_max (``max_steps`` of the kernel) or until the loss cone takes it.  One kernel launch per unit.
E_STEPS_PER_TP = 70
E_BATCH = {"steps_per_Tp": E_STEPS_PER_TP, "z_cut_over_sigma": 7.0, "cap_factor": 50.0}
E_MEMBER = {"n_v": 512, "n_ph": 4, "p_min": 0.2, "p_max": 2.0, "p_loss": P_LOSS}
E_UNITS = (
    ("long", 20e-3, 16384, (("a3", {"a": 3.0}), ("a6", {"a": 6.0}),
                            ("a6_half", {"a": 6.0, "steps_mult": 2, "n_v": 256}),
                            ("a6_w2", {"a": 6.0, "a2": 2.0}), ("a6_w6", {"a": 6.0, "a2": 6.0}))),
    ("short", 5e-3, 8192, (("a12", {"a": 12.0}), ("a6_w20", {"a": 6.0, "a2": 20.0}))),
)
E_QUICK = {"t_max": 20e-6, "m_cross": 32, "members": {"long": ("a6", "a6_w6"), "short": ("a12",)}}
# Part D: fuel ions in the n13 wave
D_SPECIES = (("p", 8.5e19, 560), ("B11", 1.5e19, 280))
D_AMPS = (3.0, 10.0, 30.0, 100.0)
D_MEMBER = {"n_v": 256, "n_ph": 16, "p_min": 0.25, "p_max": 2.0}
D_M_CROSS = 2

QUICK = {"n_v": 16, "n_ph": 2, "n_ph_A": 4, "m_cross": 8, "d_amps": (3.0, 30.0)}

SECOND_WAVE_NOTE = ("The second wave (n13 branch frequency and k_perp) shares the first wave's (n5) axial profile "
                    "psi(z) = exp(-z^2 / (4 sigma_z^2)) with sigma_z = 0.224 m instead of its own 0.168 m, "
                    "and its axial field Ez is scaled by k_perp1 / k_perp2: a known limit of the kernel.")
_SLUG_RE = re.compile(r"[^A-Za-z0-9.=-]")


class _Paused(Exception):
    pass


# ----------------------------------------------------------------------------------------------
# configuration and units
# ----------------------------------------------------------------------------------------------

def second_wave_params() -> dict[str, Any]:
    b5, b13 = BRANCHES_R5_L10["n5"], BRANCHES_R5_L10["n13"]
    return {"domega_rel": b13["omega_over_Omp"] / b5["omega_over_Omp"] - 1.0,
            "k_rel": b13["k_perp_rho_p"] / b5["k_perp_rho_p"], "phase": "random"}


def build_config(args: argparse.Namespace) -> dict[str, Any]:
    """Everything that defines the stored results (quick mode applied); goes into the checkpoint header."""
    q = bool(args.quick)
    n_v = QUICK["n_v"] if q else None
    a_mem = dict(A_MEMBER)
    d_mem = dict(D_MEMBER)
    if q:
        a_mem.update(n_v=n_v, n_ph=QUICK["n_ph_A"])
        d_mem.update(n_v=n_v, n_ph=QUICK["n_ph"])
    e_units = []
    for name, t_max, m_cross, members in E_UNITS:
        mems = []
        for label, keys in members:
            if q and label not in E_QUICK["members"][name]:
                continue
            m = {**E_MEMBER, **keys, "label": label}
            if q:
                m.update(n_v=n_v, n_ph=QUICK["n_ph"])
            mems.append(m)
        e_units.append({"name": name, "t_max": E_QUICK["t_max"] if q else t_max,
                        "m_cross": E_QUICK["m_cross"] if q else m_cross, "members": mems})
    return {
        "quick": q, "seed": int(args.seed), "E0_ref": E0_REF, "mirror_ratio": MIRROR_RATIO_R5, "p_loss": P_LOSS,
        "A": {"branches": list(A_BRANCHES), "member": a_mem, "p_min_override": dict(A_P_MIN),
              "steps_per_Tp": dict(A_STEPS), "m_cross": 1, "z_cut_over_sigma": 7.0},
        "E": {"branch": "n5", "second_branch": "n13", "batch": dict(E_BATCH), "second_wave": second_wave_params(),
              "units": e_units},
        "D":{"branch": "n13", "species": [list(s) for s in D_SPECIES],
              "amps": list(QUICK["d_amps"] if q else D_AMPS), "member": d_mem, "m_cross": D_M_CROSS,
              "z_cut_over_sigma": 7.0},
    }


def _num(x: float) -> str:
    return f"{x:g}"


def unit_list(cfg: dict[str, Any], parts: list[str]) -> list[dict[str, Any]]:
    """All units of the requested parts, in run order: key, part, case, members, batch keyword arguments."""
    seed = cfg["seed"]
    units: list[dict[str, Any]] = []
    if "A" in parts:
        c = cfg["A"]
        for br in c["branches"]:
            mem = {**c["member"], "seed": seed, "label": f"A {br} a={_num(c['member']['a'])}"}
            if br in c["p_min_override"]:
                mem["p_min"] = c["p_min_override"][br]
            units.append({"key": f"A:{br}", "part": "A", "branch": br, "species": "alpha", "members": [mem],
                          "batch": {"m_cross": 1, "steps_per_Tp": c["steps_per_Tp"][br],
                                    "z_cut_over_sigma": c["z_cut_over_sigma"]}})
    if "D" in parts:
        c = cfg["D"]
        for sp, dens, steps in c["species"]:
            mem = [{**c["member"], "a": float(a), "seed": seed, "label": f"D {sp} a={_num(a)}"} for a in c["amps"]]
            units.append({"key": f"D:{sp}", "part": "D", "branch": c["branch"], "species": sp, "density": dens,
                          "members": mem, "batch": {"m_cross": c["m_cross"], "steps_per_Tp": int(steps),
                                                    "z_cut_over_sigma": c["z_cut_over_sigma"]}})
    if "E" in parts:
        c = cfg["E"]
        dt = mb.case_frequencies(branch_case(c["branch"], "alpha", E0_ref=E0_REF))["T_p"] / c["batch"]["steps_per_Tp"]
        for eu in c["units"]:
            mem = [{**m, "seed": seed} for m in eu["members"]]
            units.append({"key": f"E:{eu['name']}", "part": "E", "branch": c["branch"], "species": "alpha",
                          "members": mem, "t_max": float(eu["t_max"]),
                          "batch": {"m_cross": int(eu["m_cross"]), **c["batch"], "second_wave": dict(c["second_wave"]),
                                    "max_steps": int(round(eu["t_max"] / dt))}})
    return units


def unit_case(u: dict[str, Any]) -> Any:
    if u["species"] == "alpha":
        return branch_case(u["branch"], "alpha", E0_ref=E0_REF)
    return branch_case(u["branch"], u["species"], E0_ref=E0_REF, density=float(u["density"]))


def unit_weight(u: dict[str, Any]) -> float:
    """Prior estimate of the ion-steps of a unit (progress bar only): every ion runs all its passes / steps."""
    if u["batch"].get("max_steps"):
        return float(sum(m["n_v"] * m["n_ph"] * int(m.get("steps_mult", 1)) for m in u["members"])
                     * u["batch"]["max_steps"])
    case = unit_case(u)
    v_t = case.make_species().v_t
    dt = mb.case_frequencies(case)["T_p"] / u["batch"]["steps_per_Tp"]
    n_ions = sum(m["n_v"] * m["n_ph"] for m in u["members"])
    return n_ions * u["batch"]["m_cross"] * math.pi * case.L / (1.2 * v_t * dt)


def slug(label: str) -> str:
    return _SLUG_RE.sub("_", label)


def unit_files(u: dict[str, Any]) -> list[str]:
    return [f"{slug(u['key'])}__{slug(m['label'])}.npz" for m in u["members"]]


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


# ----------------------------------------------------------------------------------------------
# reductions of a kernel result to what is stored
# ----------------------------------------------------------------------------------------------

_META_KEYS = ("case", "species", "label", "a", "E0", "a2", "m_cross", "n_particles", "n_v", "n_ph", "p_min", "p_max",
              "p_loss", "steps_per_Tp", "dt", "z_cut", "z_rec", "seed", "second_wave", "device", "L", "sigma_z",
              "T_J", "mass", "frequencies", "steps_done", "wall_s", "batch_wall_s", "aborted")


DEC_EVERY = 64


def decimation_passes(m_cross: int, every: int = DEC_EVERY) -> np.ndarray:
    """``{0} U {2^k <= m_cross} U {every 64th pass <= m_cross}``, sorted."""
    s = {0}
    p = 1
    while p <= m_cross:
        s.add(p)
        p *= 2
    s.update(range(0, m_cross + 1, every))
    return np.array(sorted(s), dtype=np.int64)


def reduce_result(res: dict[str, Any], u: dict[str, Any]) -> dict[str, Any]:
    """Per-ion arrays to keep for one member of unit ``u`` plus the scalar metadata."""
    out: dict[str, Any] = {k: res[k] for k in _META_KEYS if k in res}
    out.update(part=u["part"], unit=u["key"], branch=u["branch"],
               harmonic_n=int(BRANCHES_R5_L10[u["branch"]]["harmonic_n"]), E0_ref=E0_REF,
               E0_2=float(res.get("a2", 0.0)) * E0_REF)
    for k in ("i_v", "slot", "v_perp0", "pitch0"):
        out[k] = np.asarray(res[k])
    kh, kp = res["k_hist"], res["kpar_hist"]
    part = u["part"]
    if part == "A":
        out.update(k0=kh[:, 0].copy(), k1=kh[:, 1].copy(), kpar0=kp[:, 0].copy(), kpar1=kp[:, 1].copy(),
                   n_cross=res["n_cross"].copy())
    elif part == "D":
        out.update(k_hist=kh.copy(), kpar_hist=kp.copy(), n_cross=res["n_cross"].copy())
    else:
        n = kh.shape[0]
        rows = np.arange(n)
        lost = res["lost"].astype(np.int64)
        ncr = res["n_cross"].astype(np.int64)
        m_end = np.where(lost >= 0, lost, ncr)
        dt = float(res["dt"])
        m_dec = decimation_passes(int(res["m_cross"]))
        idx = np.minimum(m_dec[None, :], m_end[:, None])
        out.update(
            K0=kh[:, 0].copy(), Kpar0=kp[:, 0].copy(), lost=res["lost"].copy(), n_cross=res["n_cross"].copy(),
            n_step=res["n_step"].copy(), step_cap=res["step_cap"].copy(), m_end=m_end.astype(np.int32),
            K_end=kh[rows, m_end].copy(), Kpar_end=kp[rows, m_end].copy(), W2_end=res["w2_hist"][rows, m_end].copy(),
            t_end=res["s_hist"][rows, m_end].astype(np.float64) * dt, m_dec=m_dec,
            k_dec=np.take_along_axis(kh, idx, axis=1).astype(np.float64),
            kpar_dec=np.take_along_axis(kp, idx, axis=1).astype(np.float64),
            w2_dec=np.take_along_axis(res["w2_hist"], idx, axis=1).astype(np.float64),
            s_dec=np.take_along_axis(res["s_hist"], idx, axis=1).astype(np.int64),
        )
        mult = int(res["steps_per_Tp"]) // int(u["batch"]["steps_per_Tp"])
        out.update(max_steps=int(u["batch"]["max_steps"]) * mult, max_steps_base=int(u["batch"]["max_steps"]),
                   t_max=float(u["t_max"]), steps_mult=mult)
    return out


def cheap_summary(r: dict[str, Any]) -> dict[str, Any]:
    n = int(len(r["i_v"]))
    row: dict[str, Any] = {"label": r["label"], "a": r["a"], "E0": r["E0"], "n_ions": n}
    m_cross = int(r["m_cross"])
    lost = r.get("lost")
    if lost is not None:
        row["n_lost"] = int(np.count_nonzero(lost >= 0))
        row["n_survived_full_time"] = int(np.count_nonzero((lost < 0) & (r["n_step"] >= r["step_cap"])))
        row["n_out_of_passes"] = int(np.count_nonzero((lost < 0) & (r["n_cross"] >= m_cross)))
    else:
        row["n_lost"] = 0
        row["n_survived_full_time"] = None                         # no time limit in Parts A and D
        row["n_out_of_passes"] = int(np.count_nonzero(r["n_cross"] >= m_cross))
    if r.get("a2"):
        row["a2"] = r["a2"]
        row["E0_2"] = r["E0_2"]
    return row


# ----------------------------------------------------------------------------------------------
# assembly
# ----------------------------------------------------------------------------------------------

def git_commit() -> str | None:
    try:
        p = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(ROOT), capture_output=True, text=True, timeout=10)
        return p.stdout.strip() if p.returncode == 0 else None
    except Exception:
        return None


def assemble(out_path: Path, raw_dir: Path, ckpt: JsonlCheckpoint, cfg: dict[str, Any],
             units: list[dict[str, Any]], device: str) -> dict[str, Any]:
    by_unit: dict[str, Any] = {}
    complete = True
    for u in units:
        key = u["key"]
        if not unit_done_in(ckpt, raw_dir, key):
            complete = False
            by_unit[key] = {"done": False}
            continue
        rec = ckpt.get(key)
        rows = [cheap_summary(load_result(raw_dir / f)) for f in rec["files"]]
        wall = float(rec.get("wall_s") or 0.0)
        steps = int(rec.get("steps_done") or 0)
        by_unit[key] = {"done": True, "part": u["part"], "branch": u["branch"], "species": u["species"],
                        "m_cross": u["batch"]["m_cross"], "steps_per_Tp": u["batch"]["steps_per_Tp"],
                        "wall_s": wall, "ion_steps": steps, "ion_steps_per_s": steps / wall if wall > 0 else None,
                        "device": rec.get("device"), "files": rec["files"], "members": rows}
    payload = {
        "task": "S6a alpha channel",
        "complete": complete,
        "metadata": {
            "git_commit": git_commit(), "device": device, "seed": cfg["seed"], "quick": cfg["quick"],
            "raw_dir": str(raw_dir), "E0_ref_V_per_m": E0_REF, "mirror_ratio": MIRROR_RATIO_R5, "p_loss": P_LOSS,
            "branches": {k: dict(v) for k, v in BRANCHES_R5_L10.items()},
            "second_wave": second_wave_params(), "second_wave_note": SECOND_WAVE_NOTE,
            "config": cfg, "units_requested": [u["key"] for u in units],
            "wall_s_total": float(sum(v.get("wall_s", 0.0) for v in by_unit.values())),
            "ion_steps_total": int(sum(v.get("ion_steps", 0) for v in by_unit.values())),
        },
        "units": by_unit,
    }
    atomic_write_json(out_path, strict_json(payload))
    return payload


def print_tables(payload: dict[str, Any]) -> None:
    print(f"\n{'unit':<12} {'member':<18} {'ions':>6} {'lost':>6} {'full t':>6} {'out':>6} {'wall s':>9} {'steps/s':>9}",
          flush=True)
    for key, u in payload["units"].items():
        if not u.get("done"):
            print(f"{key:<12} (not done)", flush=True)
            continue
        for r in u["members"]:
            cap = r["n_survived_full_time"] if r["n_survived_full_time"] is not None else "-"
            rate = u["ion_steps_per_s"]
            print(f"{key:<12} {r['label']:<18} {r['n_ions']:>6} {r['n_lost']:>6} {cap:>5} {r['n_out_of_passes']:>6} "
                  f"{u['wall_s']:>9.1f} {(f'{rate:.3g}' if rate else '-'):>9}", flush=True)


# ----------------------------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------------------------

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 3A' Task S6a: alphas in the trapped waves (alpha channel).")
    p.add_argument("--part", nargs="+", choices=list(PARTS), default=list(PARTS))
    p.add_argument("--device", default="auto", help="auto | cpu | cuda:0")
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    p.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    p.add_argument("--assemble-only", action="store_true", help="only write --out from finished units")
    p.add_argument("--quick", action="store_true", help="tiny smoke configuration (tests)")
    p.add_argument("--seed", type=int, default=SEED)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    out_path = Path(args.out).resolve()
    raw_dir = Path(args.raw_dir).resolve()
    cfg = build_config(args)
    parts = [p for p in PARTS if p in set(args.part)]
    units = unit_list(cfg, parts)
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "run_stage3a_alpha_channel", **cfg}

    if args.assemble_only:
        if not ckpt_path.exists():
            print(f"nothing to assemble: {ckpt_path} does not exist", flush=True)
            return 1
        ckpt = JsonlCheckpoint(ckpt_path, header)
        payload = assemble(out_path, raw_dir, ckpt, cfg, units, str(args.device))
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
    print(f"=== Stage 3A' S6a alpha channel (device={device}, prio={priority_class()}, quick={cfg['quick']}, "
          f"parts={''.join(parts)}) ===", flush=True)

    ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    raw_dir.mkdir(parents=True, exist_ok=True)

    phase_names = {"A": "A footprints", "D": "D fuel ions in the n13 wave", "E": "E ejection"}
    phases = []
    for p in parts:
        us = [u for u in units if u["part"] == p]
        phases.append(Phase(phase_names[p], keys=[u["key"] for u in us], weights=[unit_weight(u) for u in us],
                            weights_quality="prior"))

    resume_argv = [sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(sys.argv[1:])]
    reporter = RunReporter(
        title="Stage 3A' S6a: alpha channel" + (" (quick)" if cfg["quick"] else ""),
        kind="generic",
        resume_argv=resume_argv,
        artifacts={"checkpoint": ckpt_path, "output": out_path, "raw": raw_dir},
        uses_gpu=device.startswith("cuda"),
        run_key=f"alpha_channel:{out_path}",
        workers=1,
        workers_max=1,
        fresh=args.fresh,
    )
    reporter.plan(phases)
    for u in units:
        if unit_done_in(ckpt, raw_dir, u["key"]):
            reporter.unit_done(phase_names[u["part"]], u["key"], seconds=ckpt.get(u["key"]).get("wall_s"),
                               already=True, flush=False)
    reporter.flush()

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
        for u in units:
            key = u["key"]
            if unit_done_in(ckpt, raw_dir, key):
                continue
            if sync_controls():
                raise _Paused(f"Paused before {key}")
            case = unit_case(u)
            reporter.unit_started(phase_names[u["part"]], key)
            reporter.set_activity(f"{key}: starting")
            t_act = [0.0, time.monotonic()]
            timed = bool(u["batch"].get("max_steps"))
            steps_max = unit_weight(u) if timed else 0.0

            # fractions and rates only: never info["snapshot"]() (the histories of Part E are gigabytes)
            def progress(info: dict[str, Any], key: str = key, timed: bool = timed, steps_max: float = steps_max) -> bool:
                if sync_controls():
                    return False
                now = time.monotonic()
                if now - t_act[0] >= 2.0:
                    t_act[0] = now
                    rate = info["steps_done"] / max(info["elapsed_s"], 1e-9)
                    done = (f"{info['steps_done'] / steps_max:.1%} of ion-time" if timed
                            else f"{info['frac']:.0%} of passes")
                    msg = f"{key}: {done}, {info['n_active']} ions active, {rate:.3g} ion-steps/s"
                    reporter.set_activity(msg)
                    if now - t_act[1] >= 30.0:
                        t_act[1] = now
                        print(f"  [{info['elapsed_s']:.0f} s] {msg}", flush=True)
                return True

            t0 = time.perf_counter()
            results = mb.run_bounce_batch(case, u["members"], device=device, progress=progress, **u["batch"])
            wall = time.perf_counter() - t0
            if any(r["aborted"] for r in results):
                raise _Paused(f"Paused during {key}; that unit is redone on resume")
            files = unit_files(u)
            for r, f in zip(results, files):
                save_result(raw_dir / f, reduce_result(r, u))
            steps = int(sum(r["steps_done"] for r in results))
            n_ions = int(sum(r["n_particles"] for r in results))
            del results
            ckpt.append(key, {"wall_s": wall, "steps_done": steps, "n_ions": n_ions,
                              "labels": [m["label"] for m in u["members"]], "files": files, "device": device})
            reporter.unit_done(phase_names[u["part"]], key, seconds=wall)
            print(f"[{key}] {wall:.1f} s, {steps:.3g} ion-steps, {steps / max(wall, 1e-9):.3g} ion-steps/s "
                  f"({n_ions} ions)", flush=True)
    except _Paused as stop:
        reporter.close(state="paused", message=str(stop))
        print(f"\nPAUSED: {stop}. Finished units are in {ckpt_path.name}; re-run to continue.", flush=True)
        return 3
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise

    try:
        reporter.set_activity("Assembling results")
        payload = assemble(out_path, raw_dir, ckpt, cfg, units, device)
    except Exception as exc:
        reporter.close(state="failed", message=f"assembly: {type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print_tables(payload)
    m = payload["metadata"]
    print(f"\nSaved -> {out_path} ({m['ion_steps_total']:.3g} ion-steps in {m['wall_s_total']:.1f} s of unit time)",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
