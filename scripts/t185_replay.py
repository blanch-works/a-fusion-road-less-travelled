"""T-185 branch replay: base, twins, plus and minus from the T-172 branch (GPU driver only; scoring is separate).

Design: findings/t161_transport_audit.md, section T-185.  Each arm restarts the T-172 branch at absolute step 39,498
with the start built by scripts/t185_start.py (deps = t185_start.real_deps(ROOT)) and runs the unchanged
opentrap.lhd_box2d.run_box for 27,318 LOCAL steps (dt = 0.2/sqrt(3670.48), diag_every = 1).  The arms run in the
fixed order base, twins, plus, minus inside one invocation and one RunReporter (one console phase per arm).

The start object of each arm supplies the final local config (.cfg) and the prepare/verify hooks, which are passed
to run_box on every call, resumes included.  The first verified record of an arm is kept; a resume whose record
differs in passed, arm, ions_sha256 or electrons_sha256, or whose arm config differs, is refused.

Files: logs/t185/state.json (header of config, deps header with source/input hashes and this driver's sha256; per
arm status, config, first start record, devices, calls, wall seconds, paused snapshot hash, series and run.json
hashes); logs/t185/<arm>/working.npz (one working snapshot per arm, gone on completion), series.npz and run.json.
Completed arms are re-checked (run record, hashes) and skipped; altered or stray files are refused.

series.npz: step (LOCAL int64 0..27318), t (= step * dt), W gi ge qi qe w2i w2e geb qeb phi, kys (ky_spectrum),
ky, db_rms.  All finite, one sample per step.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-185 replay" --expect-seconds N
      --self-reporting --detach -- scripts/t185_replay.py > logs/t185_launch.log 2>&1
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

from t172_dense_run import Failed, Invalid, Paused, check_history, sha, snapshot_step, write_json  # noqa: E402

VERSION = "t185-replay-1"
ARMS = ("base", "twins", "plus", "minus")
SPLIT = 39498
N_LOCAL = 27318
DT = 0.2 / math.sqrt(3670.48)
N_TICKS = 25                                   # console units per arm
START_KEYS = ("passed", "arm", "ions_sha256", "electrons_sha256")


class StartChanged(Exception):
    pass


def canon(obj):
    return json.loads(json.dumps(obj, allow_nan=False))


def arm_files(out, arm):
    d = out / arm
    return d, d / "working.npz", d / "series.npz", d / "run.json"


def check_arm_cfg(cfg):
    if cfg.n_steps != N_LOCAL or cfg.diag_every != 1 or abs(cfg.dt / DT - 1.0) > 1e-12:
        raise Invalid(f"arm config: n_steps {cfg.n_steps}, diag_every {cfg.diag_every}, dt {cfg.dt}")


def extra_series(res, n):
    kys, ky = np.asarray(res.ky_spectrum, dtype=float), np.asarray(res.ky, dtype=float)
    db = np.asarray(res.extra.get("db_rms", []), dtype=float)
    if (kys.ndim != 2 or kys.shape != (n, len(ky)) or db.shape != (n,) or not np.all(np.isfinite(kys))
            or not np.all(np.isfinite(ky)) or not np.all(np.isfinite(db))):
        raise Failed(f"kys {kys.shape} / ky {ky.shape} / db_rms {db.shape} wrong shape or non-finite")
    return {"kys": kys, "ky": ky, "db_rms": db}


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
                    or done.get("test") != "T-185" or sha(series_p) != a["series_sha256"]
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
            if a.get("paused_sha256") and sha(work) != a["paused_sha256"]:
                raise Invalid(f"{arm}: paused snapshot was altered")
            if not (a["start"] or {}).get("passed"):
                raise Invalid(f"{arm}: working snapshot without a verified start")
            ws = snapshot_step(work)
            if not 0 < ws < N_LOCAL:
                raise Invalid(f"{arm}: working snapshot at local step {ws}")
    return state


class Ticker:
    """Console units per arm.  A unit's timer starts once (W-6): never again on a repeated callback."""

    def __init__(self, reporter):
        self.r, self.done, self.started, self.partial = reporter, {a: 0 for a in ARMS}, None, set()
        self.bounds = [round(N_LOCAL * (i + 1) / N_TICKS) for i in range(N_TICKS)]

    def key(self, arm, i):
        return f"{arm}#{i + 1:02d}"

    def advance(self, arm, step, already=False, start=True):
        while self.done[arm] < N_TICKS and self.bounds[self.done[arm]] <= step:
            k = self.key(arm, self.done[arm])
            # a unit resumed part-way has no full duration: count it, but keep it out of the rate samples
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
    p.add_argument("--out-dir", default=str(ROOT / "logs" / "t185"))
    p.add_argument("--progress-every", type=float, default=5.0)
    args = p.parse_args(argv)
    from opentrap.runctl import Phase, RunReporter

    out = Path(args.out_dir).resolve()
    try:
        if deps is None:
            import t185_start
            deps = t185_start.real_deps(ROOT)
        base_cfg, B = deps["cfg"], deps["B"]
        deps_header = canon(deps["header"])
        deps_header["driver_sha256"] = sha(__file__)
        header = canon({"version": VERSION, "test": "T-185", "arms": list(ARMS), "split_step": SPLIT,
                        "n_steps": N_LOCAL, "dt": DT, "diag_every": 1, "config": base_cfg.to_dict(),
                        "deps_header": deps_header})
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
    reporter = RunReporter(title="T-185 branch replay, four arms (GPU)", kind="generic", uses_gpu=True,
                           artifacts={"state": state_p, **{f"{a}_series": arm_files(out, a)[2] for a in ARMS}},
                           resume_argv=resume, run_key=f"t185_replay:{out}", workers=1, workers_max=1)
    # Prior cost per unit ~ marker count: the twins arm carries two ions per original ion.
    n_i, n_e = base_cfg.n_ion, base_cfg.n_ele
    cost = {a: ((2 * n_i if a == "twins" else n_i) + n_e) / (n_i + n_e) for a in ARMS}
    ticker = Ticker(reporter)
    reporter.plan([Phase(a, keys=[ticker.key(a, i) for i in range(N_TICKS)], weights=[cost[a]] * N_TICKS,
                         weights_quality="prior") for a in ARMS])
    for arm in ARMS:
        work = arm_files(out, arm)[1]
        ticker.resume_at(arm, N_LOCAL if arms[arm]["status"] == "complete"
                         else snapshot_step(work) if work.exists() else 0)

    def pause_wanted():
        return pause.requested() or reporter.control().pause

    def run_arm(arm):
        a = arms[arm]
        d, work, series_p, run_p = arm_files(out, arm)
        d.mkdir(exist_ok=True)
        reporter.set_activity(f"{arm}: preparing the branch start")
        start = deps["start"](arm, pause_wanted)
        cfg = start.cfg
        check_arm_cfg(cfg)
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
            reporter.set_activity(f"{arm}: local step {step} of {N_LOCAL} (absolute {SPLIT + step})")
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
        if not res.complete or res.steps_done != N_LOCAL or work.exists():
            raise Failed(f"{arm}: run ended at local step {res.steps_done}, complete {res.complete}")
        if a["start"] is None:
            raise Failed(f"{arm}: no verified start record")
        steps = np.arange(0, N_LOCAL + 1, dtype=np.int64)
        series = check_history(res, steps, cfg.dt, arm)
        series.update(extra_series(res, len(steps)))
        tmp = d / "series.tmp.npz"
        np.savez(tmp, step=steps, **series)
        digest = sha(tmp)
        tmp.replace(series_p)
        if sha(series_p) != digest:
            raise Failed(f"{arm}: series.npz hash changed on replace")
        result = {"test": "T-185", "design": "findings/t161_transport_audit.md", "arm": arm, "complete": True,
                  "config": cfg.to_dict(), "dt": cfg.dt, "split_step": SPLIT, "n_steps": N_LOCAL,
                  "n_samples": int(len(steps)), "diag_every": 1, "series_sha256": digest,
                  "series_keys": sorted(["step", *series]), "start": a["start"], "devices": a["devices"],
                  "calls": a["calls"], "wall_seconds": a["wall_seconds"], "header": deps_header,
                  "paths": {"series": str(series_p), "state": str(state_p)}}
        write_json(run_p, result)
        a.update(status="complete", series_sha256=digest, run_sha256=sha(run_p))
        write_json(state_p, state)
        ticker.advance(arm, N_LOCAL, start=False)            # the last batch may end before a timed callback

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
    reporter.close(state="finished", message="Saved series.npz for base, twins, plus and minus")
    print(json.dumps({a: arms[a]["series_sha256"] for a in ARMS}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
