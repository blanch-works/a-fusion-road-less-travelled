"""T-186 refinement replay: time then mesh from the T-172 branch (GPU driver only; scoring is separate).

Design: findings/t161_transport_audit.md, section T-186.  Each arm restarts the T-172 branch at absolute step 39,498
(original units) with the start built by scripts/t186_start.py (deps = t186_start.real_deps(ROOT)) and runs the
unchanged opentrap.lhd_box2d.run_box to t_end = 27318 * 0.2/sqrt(3670.48), 1,179,648 markers per species:
  time  nx = ny = 96,  dt_lh = 0.1, 54,636 LOCAL steps, diag_every = 2
  mesh  nx = ny = 192, dt_lh = 0.2, 27,318 LOCAL steps, diag_every = 1
Both arms give 27,319 samples on the same physical times.  They run in the fixed order time, mesh inside one
invocation and one RunReporter (one console phase per arm).

The start object of each arm supplies the final local config (.cfg) and the prepare/verify hooks, which are passed
to run_box on every call, resumes included.  The first verified record of an arm is kept; a resume whose record
differs in passed, arm, ions_sha256 or electrons_sha256, or whose arm config differs, is refused.

Files: logs/t186/state.json (header of config, deps header with source/input hashes and this driver's sha256; per
arm status, config, first start record, devices, calls, wall seconds, paused snapshot hash, series and run.json
hashes); logs/t186/<arm>/working.npz (one working snapshot per arm, gone on completion), series.npz and run.json.
Completed arms are re-checked (run record, hashes) and skipped; altered or stray files are refused.

series.npz: step (LOCAL actual solver steps, int64, 0..54636 by 2 or 0..27318 by 1), t (= step * dt), W gi ge qi qe
w2i w2e geb qeb phi, kys (ky_spectrum), ky, db_rms.  All finite, one sample per diagnostic step.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-186 replay" --expect-seconds N
      --self-reporting --detach -- scripts/t186_replay.py > logs/t186_launch.log 2>&1
Exit 0 complete (or already complete), 2 invalid inputs or refused resume, 3 paused, 4 run check failed.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import t185_replay as helpers  # noqa: E402
from t172_dense_run import Failed, Invalid, Paused, check_history, sha, snapshot_step, write_json  # noqa: E402
from t185_replay import StartChanged, arm_files, canon, extra_series  # noqa: E402

VERSION = "t186-replay-1"
TEST = "T-186"
ARMS = ("time", "mesh")
SPLIT = 39498                                  # absolute branch step, original units
MASS_RATIO = 3670.48
DT_COMMON = 0.2 / math.sqrt(MASS_RATIO)
T_END = 27318 * DT_COMMON
N_SAMPLES = 27319
N_MARKERS = 1179648
SPEC = {"time": dict(nx=96, ny=96, dt_lh=0.1, n_steps=54636, diag_every=2),
        "mesh": dict(nx=192, ny=192, dt_lh=0.2, n_steps=27318, diag_every=1)}
N_TICKS = 25                                   # console units per arm
START_KEYS = ("passed", "arm", "ions_sha256", "electrons_sha256")


def arm_dt(arm):
    return SPEC[arm]["dt_lh"] / math.sqrt(MASS_RATIO)


def arm_steps(arm):
    s = SPEC[arm]
    return np.arange(0, s["n_steps"] + 1, s["diag_every"], dtype=np.int64)


def check_arm_cfg(arm, cfg):
    """Arm config, step count and sample times must match the T-186 plan before anything runs."""
    s = SPEC[arm]
    try:
        got = dict(nx=cfg.nx, ny=cfg.ny, n_steps=cfg.n_steps, diag_every=cfg.diag_every, n_ion=cfg.n_ion,
                   n_ele=cfg.n_ele)
        rel = [cfg.dt_lh / s["dt_lh"], cfg.dt / arm_dt(arm), cfg.t_end / T_END, cfg.n_steps * cfg.dt / T_END]
    except (AttributeError, TypeError, ZeroDivisionError) as exc:
        raise Invalid(f"{arm} config: {exc}") from exc
    want = dict(nx=s["nx"], ny=s["ny"], n_steps=s["n_steps"], diag_every=s["diag_every"], n_ion=N_MARKERS,
                n_ele=N_MARKERS)
    if got != want or any(abs(r - 1.0) > 1e-12 for r in rel):
        raise Invalid(f"{arm} config: {got}, dt_lh {cfg.dt_lh}, dt {cfg.dt}, t_end {cfg.t_end}; expected {want}")
    t = arm_steps(arm) * cfg.dt
    common = np.arange(N_SAMPLES) * DT_COMMON
    if t.shape != common.shape or float(np.max(np.abs(t - common))) > 1e-12 * T_END:
        raise Invalid(f"{arm}: sample times are not the common {N_SAMPLES} times")


def validate(out, state_p, header):
    """Check everything on disk before anything runs; return the state to continue from."""
    if state_p.exists():
        state = json.loads(state_p.read_text(encoding="utf-8"))
        if state.get("header") != header:
            raise Invalid("state.json header differs (config, sources, inputs or driver); refusing to resume")
    else:
        stray = [str(p.relative_to(out)) for a in ARMS for p in arm_files(out, a)[1:] if p.exists()]
        if stray:
            raise Invalid(f"{stray} exist without state.json; refusing to resume")
        state = {"header": header, "arms": {a: {"status": "pending", "config": None, "start": None, "devices": [],
                                                "calls": 0, "wall_seconds": 0.0} for a in ARMS}}
    if list(state["arms"]) != list(ARMS):
        raise Invalid(f"state arms {list(state['arms'])}")
    later = False                                  # arms after the first incomplete one must be untouched
    for arm in ARMS:
        a = state["arms"][arm]
        _, work, series_p, run_p = arm_files(out, arm)
        if a["status"] == "complete":
            if later:
                raise Invalid(f"{arm} complete after an incomplete arm")
            done = json.loads(run_p.read_text(encoding="utf-8"))
            if (sha(run_p) != a["run_sha256"] or not done.get("complete") or done.get("arm") != arm
                    or done.get("test") != TEST or sha(series_p) != a["series_sha256"]
                    or done.get("series_sha256") != a["series_sha256"] or done.get("header", {}).get("driver_sha256")
                    != header["deps_header"]["driver_sha256"] or work.exists()):
                raise Invalid(f"{arm}: marked complete but run.json, series.npz or working.npz is missing or altered")
            continue
        if a["status"] != "pending":
            raise Invalid(f"{arm}: status {a['status']!r}")
        if series_p.exists() or run_p.exists():
            raise Invalid(f"{arm}: outputs exist for an incomplete arm")
        if later and (work.exists() or a["start"] is not None):
            raise Invalid(f"{arm}: started while an earlier arm is incomplete")
        later = True
        if a.get("paused_sha256") and not work.exists():
            raise Invalid(f"{arm}: missing working snapshot")
        if work.exists():
            if not a.get("paused_sha256") or sha(work) != a["paused_sha256"]:
                raise Invalid(f"{arm}: paused snapshot is unverified or was altered")
            if not (a["start"] or {}).get("passed"):
                raise Invalid(f"{arm}: working snapshot without a verified start")
            ws = snapshot_step(work)
            if not 0 < ws < SPEC[arm]["n_steps"]:
                raise Invalid(f"{arm}: working snapshot at local step {ws}")
    return state


class Ticker:
    """Console units per arm (in local solver steps).  A unit's timer starts once (W-6)."""

    def __init__(self, reporter):
        self.r, self.done, self.started, self.partial = reporter, {a: 0 for a in ARMS}, None, set()
        self.bounds = {a: [round(SPEC[a]["n_steps"] * (i + 1) / N_TICKS) for i in range(N_TICKS)] for a in ARMS}

    def key(self, arm, i):
        return f"{arm}#{i + 1:02d}"

    def advance(self, arm, step, already=False, start=True):
        while self.done[arm] < N_TICKS and self.bounds[arm][self.done[arm]] <= step:
            k = self.key(arm, self.done[arm])
            self.r.unit_done(arm, k, already=already or k in self.partial, flush=False)
            self.done[arm] += 1
        if start and self.done[arm] < N_TICKS and self.started != (arm, self.done[arm]):
            self.r.unit_started(arm, self.key(arm, self.done[arm]))
            self.started = (arm, self.done[arm])
        self.r.flush()

    def resume_at(self, arm, step):
        self.advance(arm, step, already=True, start=False)
        if 0 < step and self.done[arm] < N_TICKS:
            self.partial.add(self.key(arm, self.done[arm]))


def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out-dir", default=str(ROOT / "logs" / "t186"))
    p.add_argument("--progress-every", type=float, default=5.0)
    args = p.parse_args(argv)
    from opentrap.runctl import Phase, RunReporter

    out = Path(args.out_dir).resolve()
    try:
        if deps is None:
            import t186_start
            deps = t186_start.real_deps(ROOT)
        base_cfg, B = deps["cfg"], deps["B"]
        deps_header = canon(deps["header"])
        deps_header["driver_sha256"] = sha(__file__)
        deps_header["helpers_sha256"] = {Path(helpers.__file__).name: sha(helpers.__file__)}
        header = canon({"version": VERSION, "test": TEST, "arms": list(ARMS), "split_step": SPLIT, "t_end": T_END,
                        "n_samples": N_SAMPLES, "n_markers": N_MARKERS,
                        "arm_specs": {a: dict(SPEC[a], dt=arm_dt(a)) for a in ARMS},
                        "config": base_cfg.to_dict(), "deps_header": deps_header})
    except Paused:
        # The external pause can arrive before a RunReporter exists.
        print("PAUSED during replay input checks", flush=True)
        return 3
    except (Invalid, ValueError, KeyError, TypeError, OSError, json.JSONDecodeError) as exc:
        print(f"invalid inputs: {exc}", flush=True)
        return 2
    state_p = out / "state.json"
    try:
        out.mkdir(parents=True, exist_ok=True)
        state = validate(out, state_p, header)
    except (Invalid, OSError, KeyError, TypeError, AttributeError, json.JSONDecodeError) as exc:
        print(f"invalid state: {exc}", flush=True)
        return 2
    write_json(state_p, state)
    arms = state["arms"]
    if all(arms[a]["status"] == "complete" for a in ARMS):
        print(f"already complete: {out}", flush=True)
        return 0

    pause = deps["pause"]
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    dev0 = str(B.default_device())
    if not dev0.startswith("cuda"):
        print(f"invalid inputs: default device {dev0}, not the GPU", flush=True)
        return 2
    deps["lower_priority"]("idle")
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    reporter = RunReporter(title="T-186 refinement replay, time then mesh (GPU)", kind="generic", uses_gpu=True,
                           artifacts={"state": state_p, **{f"{a}_series": arm_files(out, a)[2] for a in ARMS}},
                           resume_argv=resume, run_key=f"t186_replay:{out}", workers=1, workers_max=1)
    ticker = Ticker(reporter)
    # Prior cost per unit ~ solver steps per unit (same markers in both arms).
    cost = {a: SPEC[a]["n_steps"] / SPEC["mesh"]["n_steps"] for a in ARMS}
    reporter.plan([Phase(a, keys=[ticker.key(a, i) for i in range(N_TICKS)], weights=[cost[a]] * N_TICKS,
                         weights_quality="prior") for a in ARMS])
    for arm in ARMS:
        work = arm_files(out, arm)[1]
        ticker.resume_at(arm, SPEC[arm]["n_steps"] if arms[arm]["status"] == "complete"
                         else snapshot_step(work) if work.exists() else 0)

    def pause_wanted():
        return pause.requested() or reporter.control().pause

    def run_arm(arm):
        a, n = arms[arm], SPEC[arm]["n_steps"]
        d, work, series_p, run_p = arm_files(out, arm)
        d.mkdir(exist_ok=True)
        reporter.set_activity(f"{arm}: preparing the branch start")
        start = deps["start"](arm, pause_wanted)
        cfg = start.cfg
        check_arm_cfg(arm, cfg)
        cfgd = canon(cfg.to_dict())
        if a["config"] is None:
            a["config"] = cfgd
            write_json(state_p, state)
        elif a["config"] != cfgd:
            raise StartChanged(f"{arm}: run config differs from the recorded one")

        def verify(box):
            start.verify(box)
            rec, first = canon(start.record), a["start"]
            if rec.get("passed") is not True or rec.get("arm") != arm:
                raise Failed(f"{arm}: start record not passed or not this arm: {rec}")
            if first is None:
                a["start"] = rec
                write_json(state_p, state)
            elif any(rec.get(k) != first.get(k) for k in START_KEYS):
                raise StartChanged(f"{arm}: start differs from the first verified start; refusing to resume")
            reporter.set_activity(f"{arm}: start verified ({'first call' if first is None else 'resume'}), stepping")
            ticker.advance(arm, snapshot_step(work) if work.exists() else 0)

        flags = {}

        def progress(info):
            step = int(info["step"])
            ticker.advance(arm, step)
            reporter.set_activity(f"{arm}: local step {step} of {n}")
            if pause_wanted():
                flags["paused"] = step
                return "pause"
            return None

        res = B.run_box(cfg, progress=progress, progress_every_s=args.progress_every, snapshot=work,
                        prepare_markers=start.prepare, check_initial=verify)
        dev = str(res.extra.get("device"))
        a["devices"].append(dev)
        a["calls"] += 1
        a["wall_seconds"] += float(getattr(res, "wall_seconds", 0.0))
        a.pop("paused_sha256", None)
        write_json(state_p, state)
        if not dev.startswith("cuda"):
            raise Failed(f"{arm}: call ran on {dev}, not the GPU")
        if "paused" in flags and not res.complete and work.exists():
            raise Paused
        if not res.complete or res.steps_done != n or work.exists():
            raise Failed(f"{arm}: run ended at local step {res.steps_done}, complete {res.complete}")
        if a["start"] is None:
            raise Failed(f"{arm}: no verified start record")
        steps = arm_steps(arm)
        series = check_history(res, steps, cfg.dt, arm)
        series.update(extra_series(res, len(steps)))
        tmp = d / "series.tmp.npz"
        np.savez(tmp, step=steps, **series)
        digest = sha(tmp)
        tmp.replace(series_p)
        if sha(series_p) != digest:
            raise Failed(f"{arm}: series.npz hash changed on replace")
        result = {"test": TEST, "design": "findings/t161_transport_audit.md", "arm": arm, "complete": True,
                  "config": cfg.to_dict(), "dt": cfg.dt, "split_step": SPLIT, "n_steps": n, "t_end": cfg.t_end,
                  "n_samples": int(len(steps)), "diag_every": SPEC[arm]["diag_every"], "series_sha256": digest,
                  "series_keys": sorted(["step", *series]), "start": a["start"], "devices": a["devices"],
                  "calls": a["calls"], "wall_seconds": a["wall_seconds"], "header": deps_header,
                  "paths": {"series": str(series_p), "state": str(state_p)}}
        write_json(run_p, result)
        a.update(status="complete", series_sha256=digest, run_sha256=sha(run_p))
        write_json(state_p, state)
        ticker.advance(arm, n, start=False)                  # the last batch may end before a timed callback

    current = None
    try:
        for arm in ARMS:
            if arms[arm]["status"] == "complete":
                continue
            current = arm
            if pause_wanted():
                raise Paused
            run_arm(arm)
    except Paused:
        if current is not None and arm_files(out, current)[1].exists():
            arms[current]["paused_sha256"] = sha(arm_files(out, current)[1])
            write_json(state_p, state)
        reporter.close(state="paused", message=f"Paused in arm {current}")
        print(f"PAUSED in arm {current}", flush=True)
        return 3
    except (StartChanged, Invalid) as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"REFUSED: {exc}", flush=True)
        return 2
    except Failed as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"FAILED: {exc}", flush=True)
        return 4
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message="Saved series.npz for time and mesh")
    print(json.dumps({a: arms[a]["series_sha256"] for a in ARMS}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
