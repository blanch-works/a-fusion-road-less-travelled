"""T-178. Grid location at fixed physical cutoff, one frozen state, no time integration (CPU).

Design (frozen): findings/t161_transport_audit.md, section T-178.

T-172 step 39,498 branch state, production markers generated once at 96 (T-168 fingerprint), immutable ring data
(s, radius, nring, phase) unchanged.  For n in 96, 144, 192 the grid is dataclasses.replace(base, nx=n, ny=n,
k_cut_abs=base.k_cut); the retained integer (mx, my) set of B.response_table must be identical.  For each of 15
settings (3 grids x shifts (0,0), (1/2,0), (0,1/2), (1/2,1/2), (1,1) cells) rows 0 and 1 of ions and electrons are
shifted from the ORIGINAL arrays modulo lx, ly; xi, velocities, weights and everything else are kept.  set_state, the
T-173 device check, then diagnose() (redeposit, solve, diagnose; no step) on the production em / stage 2 / grid_fp32
CPU path.  The 96 origin must reproduce findings/t177_signed_flux.json cpu_direct within 1e-7 relative per channel.

Checkpoint logs/t178/state.json (header keyed to branch, config and code; one entry per finished setting); PAUSE is
checked before every setting.  findings/t178_mesh_translation.json is written atomically only on success.  Forecast
MISS does not change the exit code.

Launch only through the launcher (AGENTS.md rule W):
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-178 mesh translation" --expect-seconds 900
      --self-reporting --detach -- scripts/t178_mesh_translation.py > logs/t178_launch.log 2>&1
Exit 0 complete, 2 invalid inputs or refused resume, 3 paused, 4 a check failed.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import t173_branch_work as replay      # noqa: E402
import t177_signed_flux as signed      # noqa: E402

VERSION = "t178-mesh-1"
SPLIT = 39498
GRIDS = (96, 144, 192)
SHIFTS = {"0,0": (0.0, 0.0), "h,0": (0.5, 0.0), "0,h": (0.0, 0.5), "h,h": (0.5, 0.5), "1,1": (1.0, 1.0)}
SUBCELL = ("0,0", "h,0", "0,h", "h,h")
CHANNELS = ("gi", "qi", "ge_E", "qe_E", "ge_B", "qe_B")
QUANTS = CHANNELS + ("ge", "qe", "qe_minus_ge", "gi_minus_ge", "D")
FORECAST_Q = ("ge", "qe")
PREREQ_TOL, WHOLE_TOL, SPAN96, MEAN_TOL = 1e-7, 1e-5, 0.05, 0.05
SETTINGS = [f"{n}:{s}" for n in GRIDS for s in SHIFTS]


def grid_config(base, n):
    cfg = dataclasses.replace(base, nx=n, ny=n, k_cut_abs=base.k_cut)
    if cfg.k_cut != base.k_cut:
        raise replay.Invalid(f"grid {n}: k_cut {cfg.k_cut} != {base.k_cut}")
    return cfg


def retained_modes(B, cfg):
    """Sorted integer (mx, my) pairs kept by the response table, my signed."""
    my_idx, mx = np.nonzero(B.response_table(cfg))
    my = np.rint(np.fft.fftfreq(cfg.ny) * cfg.ny).astype(int)[my_idx]
    return sorted(zip(mx.tolist(), my.tolist()))


def shift_state(c, ions, ele, sx, sy):
    """Copies with rows 0, 1 of both species moved by (sx, sy) cells of this grid, periodically.  The origin is
    the original arrays unchanged."""
    ions, ele = ions.copy(), ele.copy()
    if sx or sy:
        for a in (ions, ele):
            a[0] = np.mod(a[0] + sx * c.lx / c.nx, c.lx)
            a[1] = np.mod(a[1] + sy * c.ly / c.ny, c.ly)
            if not ((a[0] >= 0) & (a[0] < c.lx) & (a[1] >= 0) & (a[1] < c.ly)).all():
                raise replay.Failed("shifted positions left the periodic box")
    return ions, ele


def quantities(c, raw, d_drift):
    ch = {k: float(v) for k, v in signed.sums_from_box(c, raw).items()}
    ge, qe = ch["ge_E"] + ch["ge_B"], ch["qe_E"] + ch["qe_B"]
    return dict(ch, ge=ge, qe=qe, qe_minus_ge=qe - ge, gi_minus_ge=ch["gi"] - ge, D=(ch["gi"] + ge) / (2 * d_drift))


def prerequisite(direct, ref):
    out = {}
    for k in CHANNELS:
        if not np.isfinite([direct[k], ref[k]]).all() or ref[k] == 0:
            raise replay.Failed(f"invalid T-177 comparison for {k}")
        out[k] = abs(direct[k] - ref[k]) / abs(ref[k])
    if not max(out.values()) <= PREREQ_TOL:
        raise replay.Failed(f"96 origin differs from T-177 cpu_direct: {out}")
    return out


def _verdict(flags):
    if any(f is not None and not f for f in flags):
        return "MISS"
    return "INCONCLUSIVE" if any(f is None for f in flags) else "HIT"


def _rel(a, b):
    return float(abs(a - b) / abs(b)) if b != 0 else None


def forecasts(vals):
    """vals[n][shift][quantity] -> phase statistics and the four frozen forecasts, scored separately."""
    phase, whole = {}, {}
    for n in GRIDS:
        phase[n] = {}
        for q in QUANTS:
            x = np.array([vals[n][s][q] for s in SUBCELL])
            mean = float(x.mean())
            phase[n][q] = dict(mean=mean, min=float(x.min()), max=float(x.max()),
                               span=float((x.max() - x.min()) / abs(mean)) if mean != 0 else None)
        whole[n] = {}
        for q in QUANTS:
            a, b = vals[n]["1,1"][q], vals[n]["0,0"][q]
            r = _rel(a, b)
            whole[n][q] = dict(diff=a - b, unshifted=b, relative=r)
    f = {}
    w = {f"{n}:{q}": (None if whole[n][q]["relative"] is None else whole[n][q]["relative"] < WHOLE_TOL)
         for n in GRIDS for q in FORECAST_Q}
    f["whole_cell_below_1e-5"] = dict(hits=w, verdict=_verdict(w.values()))
    s96 = {q: phase[96][q]["span"] for q in FORECAST_Q}
    h = {q: None if s96[q] is None else s96[q] < SPAN96 for q in FORECAST_Q}
    f["span96_below_5pct"] = dict(spans=s96, hits=h, verdict=_verdict(h.values()))
    s192 = {q: phase[192][q]["span"] for q in FORECAST_Q}
    h = {q: None if s96[q] is None or s192[q] is None else s192[q] < 0.5 * s96[q] for q in FORECAST_Q}
    f["span192_below_half_span96"] = dict(spans192=s192, hits=h, verdict=_verdict(h.values()))
    m = {q: _rel(phase[192][q]["mean"], phase[96][q]["mean"]) for q in FORECAST_Q}
    h = {q: None if m[q] is None else m[q] < MEAN_TOL for q in FORECAST_Q}
    f["mean192_within_5pct"] = dict(relative=m, hits=h, verdict=_verdict(h.values()))
    return phase, whole, f


def load_state(path, header):
    if path.exists():
        state = json.loads(path.read_text(encoding="utf-8"))
        if state.get("header") != header or not set(state.get("settings", {})) <= set(SETTINGS):
            raise replay.Invalid("state.json header or settings differ; refusing to resume")
        return state
    return {"header": header, "settings": {}}


def check_saved(e, c, key, d_drift):
    sx, sy = SHIFTS[key.split(":")[1]]
    raw = np.asarray(e["raw_sums"], dtype=float)
    if (raw.ndim != 1 or len(raw) < 14 or not np.isfinite(raw).all()
            or e["shift_cells"] != [sx, sy] or e["shift"] != [sx*c.lx/c.nx, sy*c.ly/c.ny]
            or quantities(c, raw, d_drift) != e["values"]):
        raise replay.Invalid(f"inconsistent checkpoint for {key}")


def run_setting(box, c, markers, ions, ele, key, d_drift):
    sx, sy = SHIFTS[key.split(":")[1]]
    si, se = shift_state(c, ions, ele, sx, sy)
    replay.restore_arrays(box, markers, si, se)
    raw = np.asarray(box.diagnose()[0], dtype=np.float64)
    if not np.isfinite(raw).all():
        raise replay.Failed(f"{key}: nonfinite diagnostics")
    return dict(shift_cells=[sx, sy], shift=[sx * c.lx / c.nx, sy * c.ly / c.ny],
                ions_sha256=replay.array_sha(si), ele_sha256=replay.array_sha(se),
                raw_sums=raw.tolist(), values=quantities(c, raw, d_drift))


def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", type=Path, default=ROOT)
    args = p.parse_args(argv)
    root = args.root.resolve()
    out, dst = root / "logs" / "t178", root / "findings" / "t178_mesh_translation.json"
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
        cfgs = {n: grid_config(base, n) for n in GRIDS}
        own = {Path(f).name: replay.driver.sha(f) for f in (__file__, replay.__file__, signed.__file__)}
        header = replay.jsonable({
            "version": VERSION, "branch_sha256": meta["branch_sha256"], "split_step": SPLIT,
            "config": base.to_dict(), "grids": list(GRIDS), "shifts": SHIFTS, "expected_fp": deps["expected_fp"],
            "t177_sha256": replay.driver.sha(t177_p), "sources": {**deps["sources"], **own}})
        out.mkdir(parents=True, exist_ok=True)
        state = load_state(state_p, header)
        for key, e in state["settings"].items():
            c = cfgs[int(key.split(":")[0])]
            check_saved(e, c, key, d_drift)
            si, se = shift_state(c, ions, ele, *SHIFTS[key.split(":")[1]])
            if (e["ions_sha256"], e["ele_sha256"]) != (replay.array_sha(si), replay.array_sha(se)):
                raise replay.Invalid(f"checkpoint {key} was not made from this branch state")
    except (replay.Invalid, replay.Failed, replay.driver.Invalid, replay.t172.Invalid, ValueError, KeyError, TypeError, OSError,
            RuntimeError, json.JSONDecodeError) as exc:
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
    rep = RunReporter(title="T-178 mesh translation (CPU)", kind="generic", uses_gpu=False,
                      artifacts={"result": dst, "state": state_p}, resume_argv=resume,
                      run_key=f"t178_mesh_translation:{out}", workers=1, workers_max=1)
    rep.plan([Phase("Settings", keys=SETTINGS, weights_quality="prior")])
    for key in state["settings"]:
        rep.unit_done("Settings", key, already=True, flush=False)
    rep.flush()
    try:
        modes = {n: retained_modes(B, cfgs[n]) for n in GRIDS}
        if any(modes[n] != modes[96] for n in GRIDS):
            raise replay.Failed(f"retained modes differ: counts {[len(modes[n]) for n in GRIDS]}")
        markers, box_n, box = None, None, None
        for key in SETTINGS:
            n = int(key.split(":")[0])
            if key not in state["settings"]:
                if pause.requested() or rep.control().pause:
                    raise replay.Paused
                rep.unit_started("Settings", key)
                rep.set_activity(f"{key}: deposit, solve, diagnose")
                if markers is None:
                    markers = B.load_markers(base)
                    if deps["fingerprint"](markers) != deps["expected_fp"]:
                        raise replay.Invalid("production ring fingerprint mismatch")
                    B._ensure_warp_init()
                if box_n != n:
                    box = None
                    box = B._Device(cfgs[n], "cpu", markers)
                    box_n = n
                    if not (box.stage2 and box.em and box.f32 and str(box.dev) == "cpu"):
                        raise replay.Invalid("wrong CPU diagnostic path")
                state["settings"][key] = run_setting(box, cfgs[n], markers, ions, ele, key, d_drift)
                replay.driver.write_json(state_p, state)
                rep.unit_done("Settings", key)
                print(key, state["settings"][key]["values"]["ge"], state["settings"][key]["values"]["qe"], flush=True)
            if key == "96:0,0":
                prereq = prerequisite(state["settings"][key]["values"], t177["cpu_direct"])
        box = None
        vals = {n: {s: state["settings"][f"{n}:{s}"]["values"] for s in SHIFTS} for n in GRIDS}
        phase, whole, fc = forecasts(vals)
        result = replay.t172.finite({
            "test": "T-178", "design": "findings/t161_transport_audit.md", "step": SPLIT,
            "branch_sha256": meta["branch_sha256"], "config": header["config"],
            "k_cut": base.k_cut, "retained_modes": dict(count=len(modes[96]), identical=True),
            "prerequisite_vs_t177": dict(relative=prereq, tol=PREREQ_TOL),
            "settings": state["settings"], "phase": {str(n): v for n, v in phase.items()},
            "whole_cell": {str(n): v for n, v in whole.items()}, "forecasts": fc,
            "caveat": "one physical state, fixed markers per area; CPU solve on single-precision grids; no bound on "
                      "time-accumulated mesh sensitivity", "sources": header["sources"]})
        dst.parent.mkdir(parents=True, exist_ok=True)
        replay.driver.write_json(dst, result)
    except replay.Paused:
        rep.close(state="paused", message=f"Paused; {len(state['settings'])} of {len(SETTINGS)} settings saved")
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
    print(json.dumps({k: v["verdict"] for k, v in fc.items()}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
