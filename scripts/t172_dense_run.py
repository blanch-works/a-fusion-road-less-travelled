"""T-172 production cadence run (GPU driver only; scoring is separate).

Design: findings/t161_transport_audit.md, section T-172.  Repeats the T-169 seed-1 128-marker matched start with the
unchanged opentrap.lhd_box2d.run_box.  The production BoxConfig is captured from t145_lhd_box.run_nl for unit
S2|d0.2|f32 (t167_start_audit.capture_config, kref from load_kref on that row) and checked equal, field by field, to
the config of the T-169 unit S2|d0.2|m128|fixed1 (the m256 baseline at 128 per cell).  Only t_end = 66816 dt and
diag_every change.  The start is prepared and verified with t169_start.MatchedStart, whose output directory is
redirected to logs/t172/matched_start before use (nothing is written to logs/t169_initial).

Phase 1 runs with the regular diag_every = 87.  The progress callback (every ~5 s) asks for an intentional snapshot
at the first callback with t >= 130 (a true return that is not "finish"); that snapshot (logs/t172/working.npz) is
copied once to logs/t172/branch.npz (read-only, sha256 recorded) as the future branch state.  A transition past
step 42456 (488 x 87, the measurement start) is refused (exit 4).  Phase 2 resumes run_box from the working
snapshot with diag_every = 1 through step 66816 inclusive.  PAUSE (file or console) is handled separately from the
transition in both phases: run_box saves the working snapshot, the driver exits 3, and the same command resumes.
State (phase, split step, branch hash, matched-start record) is in logs/t172/state.json with a header of config,
constants and source hashes; a resume with a different header, or with missing or altered files, is refused (exit
2).

Outputs (atomic): logs/t172/series.npz with t, W, gi, ge, qi, qe, w2i, w2e, geb, qeb, phi (native 1D history from
t = 0 through step 66816: every 87th step to the split, then every step) and step (int64); logs/t172/run.json.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-172 dense run" --expect-seconds N
      --self-reporting --detach -- scripts/t172_dense_run.py > logs/t172_launch.log 2>&1
Exit 0 complete (or already complete), 2 invalid inputs or refused resume, 3 paused, 4 run check failed.
"""
from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import os
import shutil
import stat
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

VERSION = "t172-dense-1"
KEY = "S2|d0.2|f32"
FIXED_KEY = "S2|d0.2|m128|fixed1"
SEED, PPC = 1, 128
DE = 87
N_END = 768 * DE                 # 66816
MAX_SPLIT = 488 * DE             # 42456, first step of the measurement window
T_SPLIT = 130.0
SERIES = {"t": "t", "W": "field_energy", "gi": "gamma_i", "ge": "gamma_e", "qi": "q_i", "qe": "q_e",
          "w2i": "w2_i", "w2e": "w2_e", "phi": "phi_rms"}
SERIES_EXTRA = {"geb": "gamma_e_db", "qeb": "q_e_db"}
N_TICKS = 100


class Paused(Exception):
    pass


class Invalid(Exception):
    pass


class Failed(Exception):
    pass


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_json(path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def snapshot_step(path):
    try:
        with np.load(path, allow_pickle=False) as z:
            return int(z["step"])
    except Exception as exc:                                     # truncated / not an npz
        raise Invalid(f"unreadable snapshot {path}: {type(exc).__name__}: {exc}") from exc


def expected_steps(split):
    return np.r_[np.arange(0, split + 1, DE), np.arange(split + 1, N_END + 1)].astype(np.int64)


def check_history(res, steps, dt, what):
    """Every series has one finite value per expected step and t == step * dt exactly."""
    t = np.asarray(res.t, dtype=float)
    if t.shape != steps.shape or not np.array_equal(t, steps * dt):
        raise Failed(f"{what}: t does not cover the expected {len(steps)} steps (got {t.shape})")
    out = {}
    for name, attr in SERIES.items():
        out[name] = np.asarray(getattr(res, attr), dtype=float)
    for name, key in SERIES_EXTRA.items():
        out[name] = np.asarray(res.extra.get(key, []), dtype=float)
    for name, v in out.items():
        if v.shape != steps.shape or not np.all(np.isfinite(v)):
            raise Failed(f"{what}: series {name} has shape {v.shape} or non-finite values")
    return out


# ---------------------------------------------------------------------------------------------- real inputs

def capture_unit(lab, t167, key, kref):
    specs = [s for k, st, s in lab.all_units(PPC) if k == key and st == "prod2"]
    if len(specs) != 1:
        raise Invalid(f"expected one prod2 unit {key}, found {len(specs)}")

    def run(cfg, **kwargs):
        raise t167.Captured(cfg)

    try:
        lab.run_nl(specs[0], kref, {"run": run})
    except t167.Captured as c:
        return c.cfg, specs[0]
    raise Invalid(f"{key}: run_nl returned without calling run")


def real_deps(rows):
    from opentrap import lhd_box2d as B
    from opentrap.runctl import PauseRequest, lower_priority
    import t145_lhd_box as lab
    import t167_start_audit as t167
    import t169_start

    kref = t167.load_kref(rows, KEY)
    cfg, ppc = t167.capture_config(lab, KEY, kref, SEED)
    fixed_ref = t167.load_kref(rows, FIXED_KEY)
    if fixed_ref != kref:
        raise Invalid(f"kernel references differ for {KEY} and {FIXED_KEY}")
    fixed, spec = capture_unit(lab, t167, FIXED_KEY, fixed_ref)
    a, b = cfg.to_dict(), fixed.to_dict()
    diff = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
    if ppc != PPC or diff or not spec.get("matched_start") or cfg.diag_every != DE:
        raise Invalid(f"config check failed: ppc {ppc}, differs from {FIXED_KEY} in {diff}, "
                      f"matched_start {spec.get('matched_start')}, diag_every {cfg.diag_every}")

    def matched_start(c, pause, paused):
        return t169_start.MatchedStart(ROOT, c, PPC, {}, pause, paused)

    sources = {Path(f).name: sha(f) for f in (__file__, B.__file__, t169_start.__file__, t167.__file__)}
    return dict(cfg=cfg, run_box=B.run_box, matched_start=matched_start, pause=PauseRequest(),
                lower_priority=lower_priority, sources=sources,
                config_check={"captured": KEY, "compared": FIXED_KEY, "identical": True, "kref": kref,
                              "switches": dict(spec.get("switches", {}))})


# ---------------------------------------------------------------------------------------------- driver

def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out-dir", default=str(ROOT / "logs" / "t172"))
    p.add_argument("--rows", default=str(ROOT / "findings" / "t145_lhd_box.json"))
    p.add_argument("--progress-every", type=float, default=5.0)
    args = p.parse_args(argv)
    from opentrap.runctl import Phase, RunReporter

    out = Path(args.out_dir).resolve()
    try:
        deps = deps or real_deps(args.rows)
    except (Invalid, ValueError, KeyError, OSError, json.JSONDecodeError) as exc:
        print(f"invalid inputs: {exc}", flush=True)
        return 2
    base = deps["cfg"]
    cfg1 = dataclasses.replace(base, diag_every=DE, t_end=N_END * base.dt)
    cfg2 = dataclasses.replace(cfg1, diag_every=1)
    dt = cfg1.dt
    if cfg1.n_steps != N_END or cfg2.n_steps != N_END or not dt * MAX_SPLIT > T_SPLIT:
        print(f"invalid inputs: n_steps {cfg1.n_steps}, dt {dt}", flush=True)
        return 2

    state_p, work, branch = out / "state.json", out / "working.npz", out / "branch.npz"
    series_p, run_p, ms_dir = out / "series.npz", out / "run.json", out / "matched_start"
    header = json.loads(json.dumps({
        "version": VERSION, "config": base.to_dict(), "t_end": cfg1.t_end, "diag_every": [DE, 1],
        "n_end": N_END, "max_split": MAX_SPLIT, "t_split": T_SPLIT, "sources": deps["sources"]}))

    # ---- validate what is on disk before anything runs
    try:
        out.mkdir(parents=True, exist_ok=True)
        if state_p.exists():
            state = json.loads(state_p.read_text(encoding="utf-8"))
            if state.get("header") != header:
                raise Invalid("state.json header differs from this config/version; refusing to resume")
        else:
            stray = [f.name for f in (work, branch, series_p, run_p) if f.exists()]
            if stray:
                raise Invalid(f"{stray} exist without state.json; refusing to resume")
            state = {"header": header, "phase": 1, "split_step": None, "branch_sha256": None,
                     "matched_start": None, "devices": []}
        phase = state["phase"]
        if phase not in (1, 2, "complete"):
            raise Invalid(f"state phase {phase!r}; refusing to resume")
        if phase != 1:
            if not branch.exists() or sha(branch) != state["branch_sha256"]:
                raise Invalid("branch snapshot missing or altered")
        if phase == "complete":
            done = json.loads(run_p.read_text(encoding="utf-8"))
            if not done.get("complete") or sha(series_p) != done["series_sha256"]:
                raise Invalid("run marked complete but series.npz is missing or altered")
            print(f"already complete: {series_p}", flush=True)
            return 0
        if (phase == 2 or state.get("paused_sha256")) and not work.exists():
            raise Invalid("missing working snapshot")
        if work.exists():
            if state.get("paused_sha256") and sha(work) != state["paused_sha256"]:
                raise Invalid("paused snapshot was altered")
            if not (state.get("matched_start") or {}).get("passed"):
                raise Invalid("working snapshot without a verified start")
            ws = snapshot_step(work)
            ok = (ws % DE == 0 and 0 < ws < N_END) if phase == 1 else (state["split_step"] <= ws < N_END)
            if not ok:
                raise Invalid(f"working snapshot at step {ws} does not fit phase {phase}")
            if phase == 2 and ws == state["split_step"] and sha(work) != state["branch_sha256"]:
                raise Invalid("working snapshot at the split differs from the branch copy")
    except (Invalid, OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
        print(f"invalid state: {exc}", flush=True)
        return 2
    write_json(state_p, state)

    pause = deps["pause"]
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    deps["lower_priority"]("idle")
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    reporter = RunReporter(title="T-172 dense cadence run (GPU)", kind="generic", uses_gpu=True,
                           artifacts={"series": series_p, "run": run_p, "state": state_p, "branch": branch},
                           resume_argv=resume, run_key=f"t172_dense_run:{out}", workers=1, workers_max=1)
    bounds = [round(N_END * (i + 1) / N_TICKS) for i in range(N_TICKS)]
    keys = [f"step#{i + 1:03d}" for i in range(N_TICKS)]
    reporter.plan([Phase("Steps", keys=keys, weights_quality="prior")])
    ticks = {"done": 0}

    def tick(step, already=False):
        while ticks["done"] < N_TICKS and bounds[ticks["done"]] <= step:
            reporter.unit_done("Steps", keys[ticks["done"]], already=already, flush=False)
            ticks["done"] += 1
        if ticks["done"] < N_TICKS:
            reporter.unit_started("Steps", keys[ticks["done"]])
        reporter.flush()

    tick(snapshot_step(work) if work.exists() else 0, already=True)

    def pause_wanted():
        return pause.requested() or reporter.control().pause

    def transition(split):
        if split % DE or split * dt < T_SPLIT:
            raise Failed(f"transition snapshot at step {split} is off the 87-step grid or before t = {T_SPLIT}")
        if split > MAX_SPLIT:
            state["phase"] = "refused"
            write_json(state_p, state)
            raise Failed(f"transition at step {split} is past step {MAX_SPLIT}; refused")
        wsha = sha(work)
        if branch.exists():
            if sha(branch) != wsha:
                raise Failed("an existing branch snapshot differs from the transition snapshot")
        else:
            tmp = out / "branch.tmp.npz"
            shutil.copyfile(work, tmp)
            if sha(tmp) != wsha:
                raise Failed("branch copy hash mismatch")
            tmp.replace(branch)
            os.chmod(branch, stat.S_IREAD)
        state.update(phase=2, split_step=split, branch_sha256=wsha)
        write_json(state_p, state)
        print(f"transition at step {split} (t = {split * dt:.3f}); branch sha256 {wsha}", flush=True)

    flags = {}

    def make_progress(ph):
        def progress(info):
            step = int(info["step"])
            tick(step)
            reporter.set_activity(f"phase {ph} ({'every 87' if ph == 1 else 'every step'}): step {step} of "
                                  f"{N_END}, t = {step * dt:.1f}")
            if ph == 1 and step * dt >= T_SPLIT:
                flags["transition"] = step
                return "transition"                              # true, not "finish": run_box saves the snapshot
            if pause_wanted():
                flags["paused"] = step
                return "pause"
            return None
        return progress

    try:
        if state["phase"] == 1 and work.exists() and snapshot_step(work) * dt >= T_SPLIT:
            transition(snapshot_step(work))                      # snapshot taken; bookkeeping was interrupted
        if state["phase"] == 1:
            hooks = {}
            if not work.exists():
                start = deps["matched_start"](cfg1, pause_wanted, Paused)
                start.directory = ms_dir                         # never logs/t169_initial
                def verify(box):
                    start.verify(box)
                    state["matched_start"] = start.record
                    write_json(state_p, state)

                hooks = dict(prepare_markers=start.prepare, check_initial=verify)
                reporter.set_activity("checking the prescribed GPU start against T-168")
            res = deps["run_box"](cfg1, progress=make_progress(1), progress_every_s=args.progress_every,
                                  snapshot=work, **hooks)
            state["devices"].append(str(res.extra.get("device")))
            state.pop("paused_sha256", None)
            write_json(state_p, state)
            if "transition" in flags:
                split = flags["transition"]
                if res.complete or res.steps_done != split or not work.exists() or snapshot_step(work) != split:
                    raise Failed(f"phase 1 stopped at {res.steps_done}, expected a snapshot at {split}")
                check_history(res, np.arange(0, split + 1, DE, dtype=np.int64), dt, "phase 1")
                transition(split)
            elif "paused" in flags and not res.complete and work.exists():
                raise Paused
            else:
                raise Failed(f"phase 1 ended at step {res.steps_done} without the transition snapshot")
        if pause_wanted():
            raise Paused
        flags.clear()
        res = deps["run_box"](cfg2, progress=make_progress(2), progress_every_s=args.progress_every, snapshot=work)
        state["devices"].append(str(res.extra.get("device")))
        state.pop("paused_sha256", None)
        write_json(state_p, state)
        if "paused" in flags and not res.complete and work.exists():
            raise Paused
        if not res.complete or res.steps_done != N_END:
            raise Failed(f"phase 2 ended at step {res.steps_done}, complete {res.complete}")
        split = state["split_step"]
        steps = expected_steps(split)
        series = check_history(res, steps, dt, "final")
        ms = state["matched_start"]
        if not (ms and ms.get("passed") and ms.get("seed") == SEED and ms.get("ppc") == PPC):
            raise Failed(f"matched start record missing or not passed: {ms}")
        if not all(d.startswith("cuda") for d in state["devices"]):
            raise Failed(f"not all calls ran on the GPU: {state['devices']}")
        tmp = out / "series.tmp.npz"
        np.savez(tmp, step=steps, **series)
        tmp.replace(series_p)
        result = {"test": "T-172", "design": "findings/t161_transport_audit.md", "complete": True,
                  "dt": dt, "split_step": split, "split_t": split * dt, "n_steps": N_END, "diag_every": [DE, 1],
                  "n_samples": int(len(steps)), "config": cfg1.to_dict(),
                  "config_changes": {"t_end": cfg1.t_end, "diag_every": "87 to the split, then 1"},
                  "config_check": deps.get("config_check"), "matched_start": ms, "devices": state["devices"],
                  "series_sha256": sha(series_p), "branch_sha256": state["branch_sha256"],
                  "sources": deps["sources"],
                  "paths": {"series": str(series_p), "branch": str(branch), "state": str(state_p),
                            "matched_start": str(ms_dir)}}
        write_json(run_p, result)
        state["phase"] = "complete"
        write_json(state_p, state)
        # A short final batch may finish before the next timed progress callback.
        tick(res.steps_done)
    except Paused:
        if work.exists():
            state["paused_sha256"] = sha(work)
            write_json(state_p, state)
        reporter.close(state="paused", message=f"Paused in phase {state['phase']}")
        print(f"PAUSED in phase {state['phase']}", flush=True)
        return 3
    except (Failed, Invalid) as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"FAILED: {exc}", flush=True)
        return 4
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {series_p.name}, split at step {split}")
    print(json.dumps({"split_step": split, "split_t": split * dt, "n_samples": int(len(steps)),
                      "series_sha256": result["series_sha256"], "branch_sha256": state["branch_sha256"]}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
