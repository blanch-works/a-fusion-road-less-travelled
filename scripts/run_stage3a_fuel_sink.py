"""Stage 3A' Task S6a, fuel sink: thermal fuel ions (p, B11) through many passes of the n13 and n5 waves.

Part D of the alpha-channel campaign showed that the n13 wave heats thermal protons with a single-pass kick
variance growing like ``a^4`` and boron like ``a^6``.  This driver follows the same kind of ensembles through
``M_CROSS = 40`` passes at more amplitudes (does the heating persist?) with numerical controls (half step,
wider wave cut-off); ``analyse_stage3a_fuel_sink.py`` converts the result to power per unit area.

Units (each one ``run_bounce_batch`` call, one ``.npz`` per member):

* ``n13:p``       -- protons in the n13 wave, a = 7 .. 30, plus the half-step control ``a=15 half``;
* ``n13:B11``     -- boron in the n13 wave, a = 10 .. 30, plus the half-step control ``a=20 half``;
* ``n13:p:zcut9`` -- protons, a = 15, wave cut off at 9 sigma_z instead of 7 (control);
* ``n5:p``        -- protons in the n5 wave, a = 1 .. 6.

Amplitudes are in units of ``E0_ref = 1e5 V/m``.  Discipline as ``run_stage3a_alpha_channel.py`` (whose
storage helpers are imported): one process, idle priority, single BLAS thread, ``<out>.checkpoint.jsonl``
so a re-run resumes, pause via ``opentrap.runctl`` (exit code 3).

Usage:
    python scripts/run_stage3a_fuel_sink.py [--unit n13:p n13:B11 n13:p:zcut9 n5:p] [--device auto|cpu|cuda:0]
        [--out findings/stage3a_fuel_sink.json] [--raw-dir findings_raw/stage3a_fuel_sink_raw]
        [--fresh] [--assemble-only] [--quick]
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import sys
import time
from pathlib import Path
from typing import Any

# Strictly single-threaded BLAS/OpenMP on the shared workstation
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

import opentrap.multibounce as mb  # noqa: E402
from opentrap.alpha_channel import branch_case  # noqa: E402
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
DEFAULT_OUT = ROOT / "findings" / "stage3a_fuel_sink.json"
DEFAULT_RAW = ROOT / "findings_raw" / "stage3a_fuel_sink_raw"


def _load_alpha_driver() -> Any:
    name = "run_stage3a_alpha_channel"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


_AC = _load_alpha_driver()
save_result = _AC.save_result
load_result = _AC.load_result
strict_json = _AC.strict_json
slug = _AC.slug
git_commit = _AC.git_commit
unit_done_in = _AC.unit_done_in
_Paused = _AC._Paused
_META_KEYS = _AC._META_KEYS

SEED = 20261207
E0_REF = 1.0e5
M_CROSS = 40
DENSITY = {"p": 8.5e19, "B11": 1.5e19}
MEMBER = {"n_v": 256, "n_ph": 16, "p_min": 0.25, "p_max": 2.0}
# key, branch, species, steps_per_Tp, z_cut_over_sigma, main amplitudes, controls (label, member keys)
# 'detuned' controls: a small change of the field moves the harmonic resonance that does the heating, without
# touching the wave, so the heating should collapse if that resonance is its cause.  Protons in the n13 wave:
# 2 omega = 13 Omega_p (1 + 0.0077), resonant at 5.2 sigma_z; the field lowered by 1% puts it at 7.9 sigma_z.
# Boron in the n13 wave: 3 omega = 43 Omega_B (1 - 0.0013), a near miss at the midplane; the field raised by
# 0.2% widens the miss to 0.33%, where a one-pass scan (scripts/estimate_stage3a_fuel_net_share.py) has its
# minimum.  Other shifts bring other harmonics in (2 omega = 29 Omega_B, 4 omega = 57 Omega_B): boron sees a
# forest of high-order resonances, so this control only shows that the heating follows the detuning.
UNITS = (
    ("n13:p", "n13", "p", 560, 7.0, (7.0, 10.0, 15.0, 20.0, 30.0),
     (("a=15 half", {"a": 15.0, "steps_mult": 2, "n_v": 128}),
      ("a=15 detuned", {"a": 15.0, "b_scale": 0.99, "n_v": 128}))),
    ("n13:B11", "n13", "B11", 280, 7.0, (10.0, 15.0, 20.0, 30.0),
     (("a=20 half", {"a": 20.0, "steps_mult": 2, "n_v": 128}),
      ("a=20 detuned", {"a": 20.0, "b_scale": 1.002, "n_v": 128}))),
    ("n13:p:zcut9", "n13", "p", 560, 9.0, (), (("a=15", {"a": 15.0, "n_v": 128}),)),
    ("n5:p", "n5", "p", 280, 7.0, (1.0, 2.0, 3.0, 6.0), ()),
)
UNIT_KEYS = tuple(u[0] for u in UNITS)
QUICK = {"n_v": 8, "n_ph": 2, "m_cross": 4, "n_amps": 2, "keep_controls_of": ("n13:p:zcut9",)}


def build_config(args: argparse.Namespace) -> dict[str, Any]:
    """Everything that defines the stored results (quick mode applied); goes into the checkpoint header."""
    q = bool(args.quick)
    units = []
    for key, branch, species, steps, zc, amps, controls in UNITS:
        mems = []
        for a in (amps[:QUICK["n_amps"]] if q else amps):
            mems.append({**MEMBER, "a": float(a), "label": f"a={a:g}"})
        for label, keys in controls:
            if q and key not in QUICK["keep_controls_of"]:
                continue
            mems.append({**MEMBER, **keys, "label": label, "control": True})
        if q:
            for m in mems:
                m.update(n_v=QUICK["n_v"], n_ph=QUICK["n_ph"])
        units.append({"key": key, "branch": branch, "species": species, "density": DENSITY[species],
                      "steps_per_Tp": int(steps), "z_cut_over_sigma": float(zc), "members": mems})
    return {"quick": q, "seed": SEED, "E0_ref": E0_REF, "m_cross": int(QUICK["m_cross"] if q else M_CROSS),
            "units": units}


def unit_case(u: dict[str, Any]) -> Any:
    return branch_case(u["branch"], u["species"], E0_ref=E0_REF, density=float(u["density"]))


def kernel_members(u: dict[str, Any]) -> list[dict[str, Any]]:
    """Members as ``run_bounce_batch`` takes them (driver-only keys removed, seed added)."""
    return [{k: v for k, v in m.items() if k != "control"} | {"seed": SEED} for m in u["members"]]


def unit_weight(u: dict[str, Any], m_cross: int) -> float:
    """Prior estimate of the ion-steps of a unit (progress bar only)."""
    case = unit_case(u)
    v_t = case.make_species().v_t
    dt = mb.case_frequencies(case)["T_p"] / u["steps_per_Tp"]
    n = sum(m["n_v"] * m["n_ph"] * int(m.get("steps_mult", 1)) for m in u["members"])
    return n * m_cross * np.pi * case.L / (1.2 * v_t * dt)


def unit_files(u: dict[str, Any]) -> list[str]:
    return [f"{slug(u['key'])}__{slug(m['label'])}.npz" for m in u["members"]]


def reduce_result(res: dict[str, Any], u: dict[str, Any], spec: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {k: res[k] for k in _META_KEYS if k in res}
    out.update(unit=u["key"], branch=u["branch"], species=u["species"], density=float(u["density"]),
               E0_ref=E0_REF, control=bool(spec.get("control", False)),
               steps_mult=int(spec.get("steps_mult", 1)), z_cut_over_sigma=float(u["z_cut_over_sigma"]))
    for k in ("i_v", "slot", "v_perp0", "pitch0", "n_cross"):
        out[k] = np.asarray(res[k])
    out["twin"] = np.asarray(res["twin"]) if "twin" in res else np.zeros(len(res["i_v"]), dtype=np.int32)
    out["k_hist"] = np.asarray(res["k_hist"], dtype=np.float64)
    out["kpar_hist"] = np.asarray(res["kpar_hist"], dtype=np.float64)
    return out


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
        rows = []
        for f in rec["files"]:
            r = load_result(raw_dir / f)
            rows.append({"label": r["label"], "a": r["a"], "E0": r["E0"], "n_ions": int(len(r["i_v"])),
                         "n_complete": int(np.count_nonzero(r["n_cross"] >= int(r["m_cross"]))),
                         "file": f})
        wall = float(rec.get("wall_s") or 0.0)
        steps = int(rec.get("steps_done") or 0)
        by_unit[key] = {"done": True, "branch": u["branch"], "species": u["species"], "density": u["density"],
                        "steps_per_Tp": u["steps_per_Tp"], "z_cut_over_sigma": u["z_cut_over_sigma"],
                        "wall_s": wall, "ion_steps": steps, "ion_steps_per_s": steps / wall if wall > 0 else None,
                        "device": rec.get("device"), "members": rows}
    payload = {
        "task": "S6a fuel sink", "complete": complete,
        "metadata": {"git_commit": git_commit(), "device": device, "seed": SEED, "quick": cfg["quick"],
                     "raw_dir": str(raw_dir), "E0_ref_V_per_m": E0_REF, "config": cfg,
                     "units_requested": [u["key"] for u in units],
                     "wall_s_total": float(sum(v.get("wall_s", 0.0) for v in by_unit.values())),
                     "ion_steps_total": int(sum(v.get("ion_steps", 0) for v in by_unit.values()))},
        "units": by_unit,
    }
    atomic_write_json(out_path, strict_json(payload))
    return payload


def print_tables(payload: dict[str, Any]) -> None:
    print(f"\n{'unit':<13} {'member':<11} {'ions':>6} {'complete':>9} {'wall s':>8} {'steps/s':>9}", flush=True)
    for key, u in payload["units"].items():
        if not u.get("done"):
            print(f"{key:<13} (not done)", flush=True)
            continue
        rate = u["ion_steps_per_s"]
        for r in u["members"]:
            print(f"{key:<13} {r['label']:<11} {r['n_ions']:>6} {r['n_complete']:>9} {u['wall_s']:>8.1f} "
                  f"{(f'{rate:.3g}' if rate else '-'):>9}", flush=True)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 3A' S6a fuel sink: fuel ions through many passes of the waves.")
    p.add_argument("--unit", nargs="+", choices=list(UNIT_KEYS), default=list(UNIT_KEYS))
    p.add_argument("--device", default="auto", help="auto | cpu | cuda:0")
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    p.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    p.add_argument("--assemble-only", action="store_true", help="only write --out from finished units")
    p.add_argument("--quick", action="store_true", help="tiny smoke configuration (tests)")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    out_path = Path(args.out).resolve()
    raw_dir = Path(args.raw_dir).resolve()
    cfg = build_config(args)
    sel = set(args.unit)
    units = [u for u in cfg["units"] if u["key"] in sel]
    m_cross = int(cfg["m_cross"])
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "run_stage3a_fuel_sink", **cfg}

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
    print(f"=== Stage 3A' S6a fuel sink (device={device}, prio={priority_class()}, quick={cfg['quick']}, "
          f"m_cross={m_cross}, units={','.join(u['key'] for u in units)}) ===", flush=True)

    ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    raw_dir.mkdir(parents=True, exist_ok=True)

    phase = "Fuel ions, many passes"
    reporter = RunReporter(
        title="Stage 3A' S6a: fuel sink" + (" (quick)" if cfg["quick"] else ""),
        kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(sys.argv[1:])],
        artifacts={"checkpoint": ckpt_path, "output": out_path, "raw": raw_dir},
        uses_gpu=device.startswith("cuda"),
        run_key=f"fuel_sink:{out_path}",
        workers=1,
        workers_max=1,
        fresh=args.fresh,
    )
    reporter.plan([Phase(phase, keys=[u["key"] for u in units], weights=[unit_weight(u, m_cross) for u in units],
                         weights_quality="prior")])
    for u in units:
        if unit_done_in(ckpt, raw_dir, u["key"]):
            reporter.unit_done(phase, u["key"], seconds=ckpt.get(u["key"]).get("wall_s"), already=True, flush=False)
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
            reporter.unit_started(phase, key)
            reporter.set_activity(f"{key}: starting")
            t_act = [0.0, time.monotonic()]

            # fractions and rates only: never info["snapshot"]()
            def progress(info: dict[str, Any], key: str = key) -> bool:
                if sync_controls():
                    return False
                now = time.monotonic()
                if now - t_act[0] >= 2.0:
                    t_act[0] = now
                    rate = info["steps_done"] / max(info["elapsed_s"], 1e-9)
                    msg = f"{key}: {info['frac']:.1%} of passes, {info['n_active']} ions active, {rate:.3g} ion-steps/s"
                    reporter.set_activity(msg)
                    if now - t_act[1] >= 30.0:
                        t_act[1] = now
                        print(f"  [{info['elapsed_s']:.0f} s] {msg}", flush=True)
                return True

            t0 = time.perf_counter()
            results = mb.run_bounce_batch(unit_case(u), kernel_members(u), m_cross=m_cross,
                                          steps_per_Tp=u["steps_per_Tp"], z_cut_over_sigma=u["z_cut_over_sigma"],
                                          device=device, progress=progress)
            wall = time.perf_counter() - t0
            if any(r["aborted"] for r in results):
                raise _Paused(f"Paused during {key}; that unit is redone on resume")
            files = unit_files(u)
            for r, spec, f in zip(results, u["members"], files):
                save_result(raw_dir / f, reduce_result(r, u, spec))
            steps = int(sum(r["steps_done"] for r in results))
            n_ions = int(sum(r["n_particles"] for r in results))
            del results
            ckpt.append(key, {"wall_s": wall, "steps_done": steps, "n_ions": n_ions,
                              "labels": [m["label"] for m in u["members"]], "files": files, "device": device})
            reporter.unit_done(phase, key, seconds=wall)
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
