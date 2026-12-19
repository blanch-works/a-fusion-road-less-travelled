"""T-179. Spatially scrambled snapshot, one frozen state, no time integration (CPU): driver.

Design (frozen): findings/t161_transport_audit.md, section T-179.  The physics (draws, expected ion density power,
spectra, scoring) lives in scripts/t179_scramble.py; this file only runs it and checks inputs and checkpoints.

T-172 step 39,498 branch state, the single original production CPU box at 96 x 96 (em / stage 2 / grid_fp32), markers
generated once (T-168 fingerprint), immutable ring data.  Draw 0 is the unshifted state and must reproduce
findings/t177_signed_flux.json cpu_direct within 1e-7 relative per channel; draws 1-16 are physics.scramble.  Each draw:
restore_arrays, diagnose() (redeposit, solve, diagnose; no step), the T-178 quantities and physics.spectral.

Checkpoint logs/t179/state.json (header keyed to branch, config, T-177 result and the sha256 of the solver and every
script; one record per finished draw, each with its own integrity hash); PAUSE is checked before every draw.
findings/t179_scramble.json is written atomically only on success.  A forecast MISS does not change the exit code.

Launch only through the launcher (AGENTS.md rule W):
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-179 spatial scramble" --expect-seconds 900
      --self-reporting --detach -- scripts/t179_scramble_run.py > logs/t179_launch.log 2>&1
Exit 0 complete, 2 invalid inputs or refused resume, 3 paused, 4 a check failed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import t173_branch_work as replay      # noqa: E402
import t177_signed_flux as signed      # noqa: E402
import t178_mesh_translation as t178   # noqa: E402
import t179_scramble as physics        # noqa: E402

VERSION = "t179-scramble-1"
SPLIT = 39498
DRAWS = tuple(range(17))
KEYS = [str(d) for d in DRAWS]
VERDICTS = {"HIT", "MISS", "INCONCLUSIVE"}
INPUT_ERRORS = (replay.Invalid, replay.Failed, replay.driver.Invalid, replay.t172.Invalid, ValueError, KeyError,
                TypeError, OSError, RuntimeError, json.JSONDecodeError)


def record_sha(rec):
    body = {k: v for k, v in rec.items() if k != "record_sha256"}
    return hashlib.sha256(json.dumps(body, sort_keys=True, allow_nan=False).encode()).hexdigest()


def draw_state(cfg, ions, ele, draw):
    """physics.scramble with the driver's checks: originals untouched, draw 0 identical, only rows 0 and 1 moved,
    positions inside the periodic box, a valid branch-shaped state."""
    before = replay.array_sha(ions), replay.array_sha(ele)
    si, se = physics.scramble(cfg, ions, ele, draw)
    if (replay.array_sha(ions), replay.array_sha(ele)) != before:
        raise replay.Failed(f"draw {draw}: scramble modified the original arrays")
    si, se = np.asarray(si), np.asarray(se)
    replay.check_state(cfg, si, se)
    if draw == 0 and not (np.array_equal(si, ions) and np.array_equal(se, ele)):
        raise replay.Failed("draw 0 is not the unshifted state")
    for new, old in ((si, ions), (se, ele)):
        if not np.array_equal(new[2:], old[2:]):
            raise replay.Failed(f"draw {draw}: scramble changed rows other than positions")
        if not ((new[0] >= 0) & (new[0] < cfg.lx) & (new[1] >= 0) & (new[1] < cfg.ly)).all():
            raise replay.Failed(f"draw {draw}: positions left the periodic box")
        for row, n, length in ((0, cfg.nx, cfg.lx), (1, cfg.ny, cfg.ly)):
            cells = (new[row] - old[row]) * (n / length)
            if np.max(np.abs(cells - np.rint(cells))) > 1e-12:
                raise replay.Failed(f"draw {draw}: subcell position changed")
    return si, se


def load_state(path, header):
    if path.exists():
        state = json.loads(path.read_text(encoding="utf-8"))
        if state.get("header") != header or not set(state.get("records", {})) <= set(KEYS):
            raise replay.Invalid("state.json header or draws differ; refusing to resume")
        return state
    return {"header": header, "records": {}}


def check_saved(rec, cfg, key, d_drift, ions, ele):
    """A saved record must be intact, self-consistent and made from this branch state with this scramble."""
    raw = np.asarray(rec["raw_sums"], dtype=float)
    if (rec.get("record_sha256") != record_sha(rec) or rec["draw"] != int(key) or raw.ndim != 1 or len(raw) < 14
            or not np.isfinite(raw).all() or t178.quantities(cfg, raw, d_drift) != rec["values"]
            or not isinstance(rec["spectral"], dict)):
        raise replay.Invalid(f"inconsistent checkpoint for draw {key}")
    si, se = draw_state(cfg, ions, ele, int(key))
    if (rec["ions_sha256"], rec["ele_sha256"]) != (replay.array_sha(si), replay.array_sha(se)):
        raise replay.Invalid(f"checkpoint draw {key} was not made from this branch state and scramble")


def run_draw(box, cfg, markers, ions, ele, draw, d_drift):
    si, se = draw_state(cfg, ions, ele, draw)
    replay.restore_arrays(box, markers, si, se)
    raw = np.asarray(box.diagnose()[0], dtype=np.float64)
    if not np.isfinite(raw).all():
        raise replay.Failed(f"draw {draw}: nonfinite diagnostics")
    spectral = physics.spectral(cfg, box)
    if not isinstance(spectral, dict):
        raise replay.Failed(f"draw {draw}: spectral is not a dict")
    rec = replay.jsonable(dict(draw=draw, ions_sha256=replay.array_sha(si), ele_sha256=replay.array_sha(se),
                               raw_sums=raw.tolist(), values=t178.quantities(cfg, raw, d_drift),
                               spectral=json.loads(json.dumps(spectral, allow_nan=False, default=_np))))
    rec["record_sha256"] = record_sha(rec)
    return rec


def _np(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.generic):
        return o.item()
    raise TypeError(f"not JSON serialisable: {type(o).__name__}")


def check_score(sc):
    if not isinstance(sc, dict) or not isinstance(sc.get("verdicts"), dict) or not sc["verdicts"]:
        raise replay.Failed("physics.score returned no verdicts")
    bad = {k: v for k, v in sc["verdicts"].items() if v not in VERDICTS}
    if bad:
        raise replay.Failed(f"unknown verdicts {bad}")
    return json.loads(json.dumps(sc, allow_nan=False, default=_np))


def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", type=Path, default=ROOT)
    args = p.parse_args(argv)
    root = args.root.resolve()
    out, dst = root / "logs" / "t179", root / "findings" / "t179_scramble.json"
    state_p, t177_p = out / "state.json", root / "findings" / "t177_signed_flux.json"
    try:
        deps = deps or replay.real_deps(root)
        base, B = deps["cfg"], deps["B"]
        meta, ions, ele, _ = replay.read_t172(root, deps, base)
        if meta["split_step"] != SPLIT:
            raise replay.Invalid(f"unexpected production step {meta['split_step']}")
        t177 = json.loads(t177_p.read_text(encoding="utf-8"))
        if t177.get("step") != SPLIT or t177.get("branch_sha256") != meta["branch_sha256"]:
            raise replay.Invalid("T-177 result is not from this branch state")
        d_drift = replay.t172.D_DRIFT
        if base.d != d_drift or (base.nx, base.ny) != (96, 96):
            raise replay.Invalid(f"production d {base.d} or grid {base.nx}x{base.ny} unexpected")
        expected = physics.expected_ion_power(base, ions)
        if isinstance(expected, bool) or not isinstance(expected, (float, np.floating)) or not np.isfinite(expected):
            raise replay.Invalid(f"expected ion power {expected!r} is not a finite float")
        expected = float(expected)
        own = {Path(f).name: replay.driver.sha(f)
               for f in (__file__, replay.__file__, signed.__file__, t178.__file__, physics.__file__)}
        header = replay.jsonable({
            "version": VERSION, "branch_sha256": meta["branch_sha256"], "split_step": SPLIT,
            "config": base.to_dict(), "draws": list(DRAWS), "expected_fp": deps["expected_fp"],
            "t177_sha256": replay.driver.sha(t177_p), "sources": {**deps["sources"], **own}})
        out.mkdir(parents=True, exist_ok=True)
        state = load_state(state_p, header)
        for key, rec in state["records"].items():
            check_saved(rec, base, key, d_drift, ions, ele)
    except INPUT_ERRORS as exc:
        print(f"invalid inputs: {type(exc).__name__}: {exc}", flush=True)
        return 2
    replay.driver.write_json(state_p, state)

    pause = deps["pause"]
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    deps["lower_priority"]("idle")
    from opentrap.runctl import Phase, RunReporter
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    rep = RunReporter(title="T-179 spatial scramble (CPU)", kind="generic", uses_gpu=False,
                      artifacts={"result": dst, "state": state_p}, resume_argv=resume,
                      run_key=f"t179_scramble:{out}", workers=1, workers_max=1)
    rep.plan([Phase("Draws", keys=KEYS, weights_quality="prior")])
    for key in state["records"]:
        rep.unit_done("Draws", key, already=True, flush=False)
    rep.flush()
    try:
        markers, box, prereq = None, None, None
        for draw, key in zip(DRAWS, KEYS):
            if key not in state["records"]:
                if pause.requested() or rep.control().pause:
                    raise replay.Paused
                rep.unit_started("Draws", key)
                rep.set_activity(f"draw {key}: scramble, deposit, solve, diagnose")
                if box is None:
                    markers = B.load_markers(base)
                    if deps["fingerprint"](markers) != deps["expected_fp"]:
                        raise replay.Invalid("production ring fingerprint mismatch")
                    B._ensure_warp_init()
                    box = B._Device(base, "cpu", markers)
                    if not (box.stage2 and box.em and box.f32 and str(box.dev) == "cpu"):
                        raise replay.Invalid("wrong CPU diagnostic path")
                state["records"][key] = run_draw(box, base, markers, ions, ele, draw, d_drift)
                replay.driver.write_json(state_p, state)
                rep.unit_done("Draws", key)
                v = state["records"][key]["values"]
                print(key, v["ge"], v["qe"], flush=True)
            if draw == 0:
                prereq = t178.prerequisite(state["records"][key]["values"], t177["cpu_direct"])
        box = None
        records = {k: state["records"][k] for k in KEYS}
        sc = check_score(physics.score(records, expected))
        result = replay.t172.finite({
            "test": "T-179", "design": "findings/t161_transport_audit.md", "step": SPLIT,
            "branch_sha256": meta["branch_sha256"], "config": header["config"], "header": header,
            "expected_ion_power": expected, "prerequisite_vs_t177": dict(relative=prereq, tol=t178.PREREQ_TOL),
            "records": records, "score": sc,
            "caveat": "one physical state, CPU solve on single-precision grids; measures the instantaneous effect of "
                      "artificial spatial decorrelation, not the noise content of the evolving field",
            "sources": header["sources"]})
        dst.parent.mkdir(parents=True, exist_ok=True)
        replay.driver.write_json(dst, result)
    except replay.Paused:
        rep.close(state="paused", message=f"Paused; {len(state['records'])} of {len(KEYS)} draws saved")
        print("PAUSED", flush=True)
        return 3
    except replay.Invalid as exc:
        rep.close(state="failed", message=str(exc))
        print(f"invalid: {exc}", flush=True)
        return 2
    except (replay.Failed, ValueError) as exc:
        rep.close(state="failed", message=str(exc))
        print(f"FAILED: {type(exc).__name__}: {exc}", flush=True)
        return 4
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    rep.close(state="finished", message=f"Saved {dst.name}")
    print(json.dumps(sc["verdicts"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
