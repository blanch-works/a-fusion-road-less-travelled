"""T-173: local marker work balance at production amplitude, replayed from the T-172 branch state (GPU).

Design (frozen): findings/t161_transport_audit.md, section T-173; lab record row T-173.

Inputs, read only and only once T-172 is complete:
  logs/t172/run.json + logs/t172/series.npz through t172_phase_score.load (completeness, dt, config, matched start,
  series hash and step schedule); logs/t172/branch.npz (sha256 must equal run.json branch_sha256, its step must equal
  split_step; only ions, ele and step are read, allow_pickle=False).  The production BoxConfig is captured exactly as
  T-172 captured it (t172_dense_run.real_deps) and must equal the recorded run.json config in every field but t_end.
  The lhd_box2d.py sha256 must equal the one T-172 recorded.

Per refinement r in (1, 2) (dt_lh = 0.2 / r, 348 r steps = four ordinary save intervals, 1.149 Omega_i^-1):
  fresh B.load_markers(cfg) (immutable electron arrays s, radius, nring, phase from the exact production load) with
  the T-168 non-weight fingerprint of seed1|m128 required; B._Device on cuda (em, grid_fp32, stage 2); set_state with
  the branch ions and ele; bitwise check of ions0, ionss, ele0, eles and of s, radius, nring, phase on the device.
  Then t171_work_cadence.sample(box) at the start and after every box.step() (unmodified T-171 diagnostic, which
  includes the independent CIC ion flux), and t171_work_cadence.budget for every species integral.  Only dt_lh and
  t_end change; grid, field solve, populations and drive are the T-172 ones.

Checkpoint (logs/t173): run_r{r}.npz (raw per-step samples, written atomically) and state.json (header with branch
and series hashes, split step, config and source hashes, version; one entry per finished run with its npz sha256).
A resume with a different header or an altered npz is refused; an unfinished run is redone from the branch state.
PAUSE (file or console) is checked before each run and before every step: the run in flight is discarded, exit 3.

Output: findings/t173_branch_work.json.  Per run: the T-171 balances (ion, electron, work, drive_i, drive_e,
grad_b_e with signs) at strides {1, r, 3r, 29r, 87r}, weight extrema, max |gi independent - diagnostic| (must be
<= 1e-12, else exit 4).  Comparison with T-172: absolute differences of the first gi (diagnostic and independent),
ge and qe of both runs against the saved split-step sample, and the baseline (r = 1) drift against the saved dense
trajectory over the same 349 steps (no gate: GPU reductions may differ between runs).  The two frozen predictions
are scored separately: every-step residual < 1 % of the absolute-source integral for both species on both runs;
fine-run ion residual > 5 % at the ordinary spacing (stride 174).

Assumptions: tau = 1 (as in T-171's sample); the T-172 diagnostic gi is the solver's sums[2]/n_ion, recovered here
as sample gi - gi_mismatch; the branch state is the step-boundary state run_box saved at split_step.

Launch only through the launcher (AGENTS.md rule W), after T-172 has finished:
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-173 branch work" --expect-seconds 1800
      --self-reporting --detach -- scripts/t173_branch_work.py > logs/t173_launch.log 2>&1
Exit 0 complete, 2 invalid inputs or refused resume, 3 paused, 4 run check failed.
"""
from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import math
import os
import sys
import zipfile
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import t171_work_cadence as t171          # noqa: E402
import t172_dense_run as driver           # noqa: E402
import t172_phase_score as t172           # noqa: E402

VERSION = "t173-branch-1"
DE = 87
N_BASE = 4 * DE                                   # 348 baseline steps
REFINEMENTS = (1, 2)
GI_TOL = 1e-12
DENSE_LIMIT, SPARSE_LIMIT = 0.01, 0.05
FP_NAME = "seed1|m128"
COLUMNS = ("h_i", "h_e", "rate_i", "rate_e", "work_i", "gi", "ge", "qe", "gi_mismatch",
           "wi_min", "wi_max", "we_min", "we_max")      # t171.sample order
TICKS = 10


class Invalid(Exception):
    pass


class Failed(Exception):
    pass


class Paused(Exception):
    pass


def jsonable(o):
    return json.loads(json.dumps(o))


def array_sha(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(f"{a.dtype}{a.shape}".encode() + a.tobytes()).hexdigest()


def real_deps(root):
    from opentrap import lhd_box2d as B
    from opentrap.runctl import PauseRequest, lower_priority
    import t167_start_audit as t167

    cap = driver.real_deps(str(root / "findings" / "t145_lhd_box.json"))
    t168 = json.loads((root / "findings" / "t168_start_fields.json").read_text(encoding="utf-8"))
    if not t168["flags"]["all_predictions_pass"] or t168["device"] != "cpu":
        raise Invalid("T-168 prerequisite failed")
    return dict(cfg=cap["cfg"], sources=cap["sources"], B=B, fingerprint=t167.fingerprint,
                expected_fp=t168["settings"][FP_NAME]["fingerprint_non_weight"], pause=PauseRequest(),
                lower_priority=lower_priority, load_t172=t172.load, sample=t171.sample)


def check_state(cfg, ions, ele):
    if (ions.dtype != np.float64 or ele.dtype != np.float64 or ions.shape != (6, cfg.n_ion)
            or ele.shape != (3, cfg.n_ele) or not np.isfinite(ions).all() or not np.isfinite(ele).all()
            or np.any(ions[4] >= 1) or np.any(ele[2] >= 1)):
        raise Invalid(f"branch state invalid: ions {ions.dtype}{ions.shape}, ele {ele.dtype}{ele.shape}, "
                      "or non-finite, or a weight >= 1")


def read_t172(root, deps, base):
    """Completed T-172 record, series and branch state, with every cross-check."""
    meta, steps, z = deps["load_t172"](root)
    split = meta["split_step"]
    branch = root / "logs" / "t172" / "branch.npz"
    if not branch.exists() or driver.sha(branch) != meta.get("branch_sha256"):
        raise Invalid("branch.npz missing or its sha256 differs from run.json")
    if (meta.get("sources") or {}).get("lhd_box2d.py") != deps["sources"].get("lhd_box2d.py"):
        raise Invalid("lhd_box2d.py differs from the source T-172 ran")
    rec, now = meta.get("config") or {}, jsonable(base.to_dict())
    diff = sorted(k for k in set(rec) | set(now)
                  if k != "t_end" and (k not in rec or k not in now or rec[k] != now[k]))
    if diff:
        raise Invalid(f"captured config differs from the T-172 record in {diff}")
    if base.dt_lh != 0.2 or not math.isclose(base.dt, t172.DT, rel_tol=1e-12, abs_tol=0):
        raise Invalid(f"baseline dt_lh {base.dt_lh}, dt {base.dt}")
    try:
        with np.load(branch, allow_pickle=False) as f:
            if not {"ions", "ele", "step"} <= set(f.files):
                raise Invalid(f"branch.npz lacks ions/ele/step: {f.files}")
            step, ions, ele = int(f["step"]), np.array(f["ions"]), np.array(f["ele"])
    except (OSError, ValueError, zipfile.BadZipFile) as exc:
        raise Invalid(f"branch.npz unreadable: {exc}") from exc
    if step != split:
        raise Invalid(f"branch step {step} != split_step {split}")
    check_state(base, ions, ele)
    i0 = int(np.searchsorted(steps, split))
    if not np.array_equal(steps[i0:i0 + N_BASE + 1], split + np.arange(N_BASE + 1)):
        raise Invalid("T-172 series is not dense over the replay interval")
    ref = {k: z[k][i0:i0 + N_BASE + 1] for k in ("gi", "ge", "qe")}
    return meta, ions, ele, ref


def run_config(base, r):
    cfg = dataclasses.replace(base, dt_lh=base.dt_lh / r, t_end=N_BASE * base.dt)
    if cfg.n_steps != N_BASE * r:
        raise Invalid(f"refinement {r}: n_steps {cfg.n_steps}")
    return cfg


def restore(deps, cfg, dev, ions, ele):
    B = deps["B"]
    markers = B.load_markers(cfg)
    fp = deps["fingerprint"](markers)
    if fp != deps["expected_fp"]:
        raise Invalid("fresh production markers do not carry the T-168 non-weight fingerprint")
    box = B._Device(cfg, dev, markers)
    if not (str(box.dev).startswith("cuda") and box.em and box.f32 and box.stage2):
        raise Invalid("box is not the production electromagnetic single-precision GPU grid")
    restore_arrays(box, markers, ions, ele)
    return box, dict(device=str(box.dev), fingerprint=fp, ions_sha256=array_sha(ions), ele_sha256=array_sha(ele))


def restore_arrays(box, markers, ions, ele):
    """Restore only the evolving arrays. Check the immutable ring data too."""
    box.set_state(ions, ele)
    want = dict(ions0=ions, ionss=ions, ele0=ele, eles=ele, **{k: markers[k] for k in ("s", "radius", "nring", "phase")})
    bad = [k for k, v in want.items() if not np.array_equal(getattr(box, k).numpy(), v)]
    if bad:
        raise Failed(f"device state differs from the branch/production arrays in {bad}")


def trajectory(deps, box, n, pause_wanted, tick):
    rows = [deps["sample"](box)]
    for i in range(n):
        if pause_wanted():
            raise Paused
        box.step()
        rows.append(deps["sample"](box))
        tick(i + 1)
    data = np.array(rows, dtype=np.float64)
    if data.shape != (n + 1, len(COLUMNS)):
        raise Failed(f"samples have shape {data.shape}")
    return data


def save_run(out, r, data, split, cfg):
    path, tmp = out / f"run_r{r}.npz", out / f"run_r{r}.tmp.npz"
    k = np.arange(len(data), dtype=np.int64)
    np.savez(tmp, k=k, split_step=np.int64(split), dt=np.float64(cfg.dt),
             **{c: data[:, j] for j, c in enumerate(COLUMNS)})
    os.replace(tmp, path)
    return path


def load_run(path, digest):
    if not path.exists() or driver.sha(path) != digest:
        raise Invalid(f"{path.name} missing or altered")
    with np.load(path, allow_pickle=False) as f:
        return {k: np.array(f[k]) for k in f.files}


def summarize(raw, cfg, r):
    n = N_BASE * r
    if any(raw[c].shape != (n + 1,) for c in COLUMNS) or not all(np.isfinite(raw[c]).all() for c in COLUMNS):
        raise Failed(f"refinement {r}: raw samples have the wrong length or are not finite")
    mm = float(np.max(np.abs(raw["gi_mismatch"])))
    if not mm <= GI_TOL:
        raise Failed(f"refinement {r}: independent ion flux disagrees with the diagnostic by {mm}")
    dt = cfg.dt

    def tz(x, s):
        return float(trapezoid(x[::s], dx=dt * s))

    balances = {str(s): dict(ion=t171.budget(raw["h_i"], raw["rate_i"], dt, s),
                             electron=t171.budget(raw["h_e"], raw["rate_e"], dt, s),
                             work=tz(raw["work_i"], s), drive_i=cfg.d * tz(raw["gi"], s),
                             drive_e=cfg.d * tz(raw["ge"], s), grad_b_e=cfg.d * cfg.kappa_b * tz(raw["qe"], s))
                for s in sorted({1, *(m * r for m in (1, 3, 29, 87))})}
    return dict(refinement=r, dt_lh=cfg.dt_lh, dt=dt, steps=n, production_stride=DE * r, balances=balances,
                max_abs_gi_difference=mm,
                weight_ranges=dict(ion=[float(raw["wi_min"].min()), float(raw["wi_max"].max())],
                                   electron=[float(raw["we_min"].min()), float(raw["we_max"].max())]))


def compare(raws, ref):
    def cols(c):
        return {"gi": c["gi"] - c["gi_mismatch"], "ge": c["ge"], "qe": c["qe"]}

    first = {}
    for r, c in raws.items():
        first[f"r{r}"] = {k: dict(t173=float(v[0]), t172=float(ref[k][0]), abs_diff=float(abs(v[0] - ref[k][0])))
                          for k, v in cols(c).items()}
        first[f"r{r}"]["gi_independent_abs_diff"] = float(abs(c["gi"][0] - ref["gi"][0]))
    drift = {}
    for k, v in cols(raws[1]).items():
        d = v - ref[k]
        j = int(np.argmax(np.abs(d)))
        drift[k] = dict(max_abs=float(abs(d[j])), at_step_offset=j, end=float(d[-1]),
                        at_save_boundaries=d[::DE].tolist(), t172_max_abs=float(np.max(np.abs(ref[k]))))
    return first, drift


def score(runs):
    dense = {f"r{r}": {sp: run["balances"]["1"][sp]["error"] for sp in ("ion", "electron")} for r, run in runs.items()}
    dense_hit = all(e < DENSE_LIMIT for v in dense.values() for e in v.values())
    stride = str(DE * 2)
    sparse = runs[2]["balances"][stride]["ion"]["error"]
    return {"dense_below_one_percent": dict(errors=dense, limit=DENSE_LIMIT, verdict="HIT" if dense_hit else "MISS"),
            "fine_sparse_ion_above_five_percent": dict(error=sparse, stride=int(stride), limit=SPARSE_LIMIT,
                                                       verdict="HIT" if sparse > SPARSE_LIMIT else "MISS")}


def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", type=Path, default=ROOT)
    args = p.parse_args(argv)
    root = args.root.resolve()
    out, dst = root / "logs" / "t173", root / "findings" / "t173_branch_work.json"
    state_p = out / "state.json"

    try:
        deps = deps or real_deps(root)
        base = deps["cfg"]
        meta, ions, ele, ref = read_t172(root, deps, base)
        cfgs = {r: run_config(base, r) for r in REFINEMENTS}
        split = meta["split_step"]
        own = {Path(f).name: driver.sha(f) for f in (__file__, t171.__file__, t172.__file__)}
        header = jsonable({"version": VERSION, "branch_sha256": meta["branch_sha256"],
                           "series_sha256": meta["series_sha256"], "split_step": split, "config": base.to_dict(),
                           "refinements": list(REFINEMENTS), "n_base": N_BASE, "expected_fp": deps["expected_fp"],
                           "sources": {**deps["sources"], **own}})
        out.mkdir(parents=True, exist_ok=True)
        if state_p.exists():
            state = json.loads(state_p.read_text(encoding="utf-8"))
            if state.get("header") != header:
                raise Invalid("state.json header differs (hashes, config, sources or version); refusing to resume")
        else:
            stray = [f.name for f in out.glob("run_r*.npz")]
            if stray:
                raise Invalid(f"{stray} exist without state.json; refusing to resume")
            state = {"header": header, "runs": {}, "complete": False}
        raws = {}
        if state.get("complete") and set(state["runs"]) != {"1", "2"}:
            raise Invalid("incomplete set of saved refinements")
        for key, entry in state["runs"].items():
            r = int(key)
            if r not in REFINEMENTS or entry["npz"] != f"run_r{r}.npz":
                raise Invalid("unexpected refinement or checkpoint name")
            restore_info = entry["restore"]
            if (restore_info["fingerprint"] != deps["expected_fp"]
                    or restore_info["ions_sha256"] != array_sha(ions)
                    or restore_info["ele_sha256"] != array_sha(ele)):
                raise Invalid("checkpoint restore does not match the branch")
            raw = load_run(out / entry["npz"], entry["sha256"])
            if (int(raw["split_step"]) != split or float(raw["dt"]) != cfgs[r].dt
                    or not np.array_equal(raw["k"], np.arange(N_BASE * r + 1))):
                raise Invalid("checkpoint schedule inconsistent with branch or refinement")
            raws[r] = raw
        if len(raws) == 2 and state["runs"]["1"]["restore"] != state["runs"]["2"]["restore"]:
            raise Invalid("checkpoint restore records disagree")
    except (Invalid, driver.Invalid, t172.Invalid, ValueError, KeyError, TypeError, OSError, RuntimeError,
            json.JSONDecodeError) as exc:
        print(f"invalid inputs: {type(exc).__name__}: {exc}", flush=True)
        return 2
    driver.write_json(state_p, state)

    pause = deps["pause"]
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    deps["lower_priority"]("idle")
    from opentrap.runctl import Phase, RunReporter
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    reporter = RunReporter(title="T-173 branch work balance (GPU)", kind="generic", uses_gpu=True,
                           artifacts={"result": dst, "state": state_p}, resume_argv=resume,
                           run_key=f"t173_branch_work:{out}", workers=1, workers_max=1)
    keys = {r: [f"dt{0.2 / r:g}#{j + 1:02d}" for j in range(TICKS)] for r in REFINEMENTS}
    reporter.plan([Phase("Steps", keys=[k for r in REFINEMENTS for k in keys[r]],
                         weights={k: float(r) for r in REFINEMENTS for k in keys[r]}, weights_quality="prior")])
    done = {r: 0 for r in REFINEMENTS}

    def tick(r, i, already=False):
        n, before = N_BASE * r, done[r]
        while done[r] < TICKS and (done[r] + 1) * n <= i * TICKS:
            reporter.unit_done("Steps", keys[r][done[r]], already=already, flush=False)
            done[r] += 1
        if i == 0 or done[r] != before:
            if done[r] < TICKS:
                reporter.unit_started("Steps", keys[r][done[r]])
            reporter.flush()
        if i % 25 == 0:
            reporter.set_activity(f"dt_lh {0.2 / r:g}: step {i} of {n} from T-172 step {split}")

    def pause_wanted():
        return pause.requested() or reporter.control().pause

    try:
        for r in raws:
            summarize(raws[r], cfgs[r], r)                       # a recorded run that fails its checks stops here
            tick(r, N_BASE * r, already=True)
        dev = None
        for r in REFINEMENTS:
            if r in raws:
                continue
            if pause_wanted():
                raise Paused
            if dev is None:
                deps["B"]._ensure_warp_init()
                dev = deps["B"].default_device()
                if not str(dev).startswith("cuda"):
                    raise Invalid(f"no GPU: default device {dev}")
            box, rec = restore(deps, cfgs[r], dev, ions, ele)
            if any(e["restore"] != rec for e in state["runs"].values()):
                raise Failed("the refinements did not start from the identical restored state")
            tick(r, 0)
            data = trajectory(deps, box, N_BASE * r, pause_wanted, lambda i: tick(r, i))
            del box
            path = save_run(out, r, data, split, cfgs[r])
            state["runs"][str(r)] = {"npz": path.name, "sha256": driver.sha(path), "restore": rec}
            driver.write_json(state_p, state)
            raws[r] = load_run(path, state["runs"][str(r)]["sha256"])
            summarize(raws[r], cfgs[r], r)                       # fail now rather than after the next run
        runs = {r: summarize(raws[r], cfgs[r], r) for r in REFINEMENTS}
        first, drift = compare(raws, ref)
        result = t172.finite({
            "test": "T-173", "design": "findings/t161_transport_audit.md", "split_step": split,
            "split_t": split * base.dt, "branch_sha256": meta["branch_sha256"], "series_sha256": meta["series_sha256"],
            "config": jsonable(base.to_dict()), "changes": "dt_lh 0.2 / r and t_end = 348 baseline steps only",
            "restore": {r: e["restore"] for r, e in state["runs"].items()},
            "runs": {f"r{r}": v for r, v in runs.items()}, "first_sample_vs_t172": first,
            "baseline_drift_vs_t172": drift, "predictions": score(runs),
            "caveat": "one trajectory over 1.149 Omega_i^-1 from the T-172 split; local marker balances only; field "
                      "energy balance and long-time flux convergence stay open; GPU reductions may differ between runs",
            "raw": {r: e["npz"] for r, e in state["runs"].items()}, "sources": header["sources"]})
        dst.parent.mkdir(parents=True, exist_ok=True)
        driver.write_json(dst, result)
        state["complete"] = True
        driver.write_json(state_p, state)
    except Paused:
        reporter.close(state="paused", message=f"Paused; finished runs {sorted(raws)}")
        print(f"PAUSED; finished runs {sorted(raws)}", flush=True)
        return 3
    except Invalid as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"invalid: {exc}", flush=True)
        return 2
    except (Failed, ValueError) as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"FAILED: {type(exc).__name__}: {exc}", flush=True)
        return 4
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {dst.name}")
    print(json.dumps({k: v["verdict"] for k, v in result["predictions"].items()}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
