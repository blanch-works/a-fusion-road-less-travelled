"""Marker-count control run with diagnostics, T-191 (--seed 1 or 2, --ions 512, --electrons 256 or 512).

One GPU call per combination.  The BoxConfig is the T-175 config for the requested seed (t175_species_run.donor_config,
same checks), with only n_ion, n_ele (markers per cell x cells) and t_end = 87000 dt changed; diag_every stays 87
(1001 samples, step 0 included).  The start is t191_start.CountStart (same prepare / verify / record interface as
t175_start.SpeciesStart; its verify also attaches the T-191 diagnostics to the box).  prepare and verify go to run_box
on every call, resumes included; the first verified record is kept in state.json and a resume whose starting arrays
hash differently is refused.

After run_box returns, start.diagnostics() gives a dict of finite real or complex numpy arrays whose first dimension
is the number of NEW samples fetched in this call: steps 0, 87, ..., steps_done for a new run; only the samples after
the snapshot step for a resume.  On pause the concatenated prefix is saved atomically to diagnostics.partial.npz and
its SHA-256 goes into state.json next to the solver's working-snapshot hash; a resume validates both files, their
lengths against the snapshot step, and concatenates.  A snapshot or prefix without a recorded hash is refused.

Outputs in logs/t191/seed<seed>_i<ions>_e<electrons> (atomic): series.npz (as T-175: step, t, W, gi, ge, qi, qe, w2i,
w2e, phi, geb, qeb, kys, ky), diagnostics.npz (step plus every diagnostics array, 1001 rows) and run.json (with
series_sha256 and diagnostics_sha256).  No scoring here.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-191 s1 i512 e256" --expect-seconds N
      --self-reporting --detach -- scripts/t191_counts.py --seed 1 --ions 512 --electrons 256 > logs/t191_s1_e256.log 2>&1
Exit 0 complete (or already complete), 2 invalid inputs or refused resume, 3 paused, 4 run check failed.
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

import t175_species_run as t175  # noqa: E402
from t172_dense_run import Failed, Invalid, Paused, sha, snapshot_step, write_json  # noqa: E402

VERSION = "t191-counts-1"
TEST = "T-191"
DE, N_END, N_TICKS = t175.DE, t175.N_END, t175.N_TICKS          # 87, 87000, 100
IONS, ELECTRONS, SEEDS = (512,), (256, 512), (1, 2)
KINDS = "iufc"                                                   # real (integer or float) or complex
StartChanged = t175.StartChanged


def check_diagnostics(d, n, what, error=Failed, like=None):
    """A non-empty dict of finite real/complex numpy arrays, each with first dimension n; with `like`, the same keys,
    trailing shapes and dtypes as that dict."""
    if not isinstance(d, dict) or not d:
        raise error(f"{what}: expected a non-empty dict of arrays, got {type(d).__name__}")
    for k, v in d.items():
        if not isinstance(k, str) or not k.isidentifier() or k == "step":
            raise error(f"{what}: bad diagnostics name {k!r}")
        if not isinstance(v, np.ndarray) or v.dtype.kind not in KINDS or v.ndim < 1 or v.shape[0] != n:
            raise error(f"{what}: {k} is {type(v).__name__} {getattr(v, 'dtype', '')} {getattr(v, 'shape', '')}, "
                        f"expected a real or complex array with {n} rows")
        if not np.all(np.isfinite(v)):
            raise error(f"{what}: {k} has non-finite values")
    if like is not None:
        if set(d) != set(like):
            raise error(f"{what}: diagnostics keys {sorted(d)} differ from {sorted(like)}")
        bad = [k for k in d if d[k].shape[1:] != like[k].shape[1:] or d[k].dtype != like[k].dtype]
        if bad:
            raise error(f"{what}: {bad} change shape or dtype between calls")
    return d


def load_prefix(path, ws):
    """The saved diagnostics prefix: step == 0, 87, ..., ws and every array with that many rows."""
    try:
        with np.load(path, allow_pickle=False) as z:
            data = {k: z[k] for k in z.files}
    except Exception as exc:                                     # truncated / not an npz
        raise Invalid(f"unreadable diagnostics prefix {path}: {type(exc).__name__}: {exc}") from exc
    step = data.pop("step", None)
    expected = np.arange(0, ws + 1, DE, dtype=np.int64)
    if step is None or step.shape != expected.shape or not np.array_equal(step, expected):
        raise Invalid(f"diagnostics prefix steps do not match the snapshot step {ws}")
    return check_diagnostics(data, len(expected), "diagnostics prefix", Invalid)


def save_npz(path, arrays):
    """Write atomically; return the SHA-256 of the file in place."""
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez(tmp, **arrays)
    digest = sha(tmp)
    tmp.replace(path)
    if sha(path) != digest:
        raise Failed(f"{path.name} hash changed on replace")
    return digest


def real_deps(rows, seed):
    from opentrap import lhd_box2d as B
    from opentrap.runctl import PauseRequest, lower_priority
    import t145_lhd_box
    import t168_start_fields
    import t172_dense_run as t172
    import t175_start
    import t191_diag
    import t191_start

    base = t172.real_deps(rows)
    cfg, config_check = t175.donor_config(rows, base, seed)
    if not str(B.default_device()).startswith("cuda"):
        raise Invalid(f"no GPU: default device {B.default_device()}")

    def count_start(cfg, out_dir, pause_wanted):
        return t191_start.CountStart(ROOT, cfg, out_dir, pause_wanted, Paused)

    files = (__file__, t191_start.__file__, t191_diag.__file__, t175.__file__, t175_start.__file__, t172.__file__,
             t168_start_fields.__file__, t145_lhd_box.__file__, ROOT / "findings" / "t190_donors.json")
    sources = dict(base["sources"], **{Path(f).name: sha(f) for f in files})
    return dict(cfg=cfg, run_box=B.run_box, count_start=count_start, pause=PauseRequest(),
                lower_priority=lower_priority, sources=sources, config_check=config_check)


def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--seed", type=int, choices=SEEDS, required=True)
    p.add_argument("--ions", type=int, choices=IONS, required=True)
    p.add_argument("--electrons", type=int, choices=ELECTRONS, required=True)
    p.add_argument("--out-dir", default=None)
    p.add_argument("--rows", default=str(ROOT / "findings" / "t145_lhd_box.json"))
    p.add_argument("--progress-every", type=float, default=5.0)
    args = p.parse_args(argv)
    from opentrap.runctl import Phase, RunReporter

    combo = f"seed{args.seed}_i{args.ions}_e{args.electrons}"
    out = Path(args.out_dir or ROOT / "logs" / "t191" / combo).resolve()
    try:
        deps = deps or real_deps(args.rows, args.seed)
        base = deps["cfg"]
        cells = base.nx * base.ny
        cfg = dataclasses.replace(base, n_ion=args.ions * cells, n_ele=args.electrons * cells, t_end=N_END * base.dt)
        if (cfg.n_steps != N_END or cfg.diag_every != DE or cfg.rng_seed != args.seed or cfg.dt != base.dt
                or base.n_ion != base.n_ele or base.n_ion != 128 * cells):
            raise Invalid(f"config: n_steps {cfg.n_steps}, diag_every {cfg.diag_every}, seed {cfg.rng_seed}, "
                          f"base markers {base.n_ion}/{base.n_ele}")
    except (Invalid, ValueError, KeyError, OSError, json.JSONDecodeError) as exc:
        print(f"invalid inputs: {exc}", flush=True)
        return 2
    dt, steps = cfg.dt, np.arange(0, N_END + 1, DE, dtype=np.int64)
    state_p, work, series_p, run_p = out / "state.json", out / "working.npz", out / "series.npz", out / "run.json"
    diag_p, part_p = out / "diagnostics.npz", out / "diagnostics.partial.npz"
    header = json.loads(json.dumps({"version": VERSION, "combo": combo, "config": cfg.to_dict(), "n_end": N_END,
                                    "diag_every": DE, "sources": deps["sources"]}))

    try:
        out.mkdir(parents=True, exist_ok=True)
        if state_p.exists():
            state = json.loads(state_p.read_text(encoding="utf-8"))
            if state.get("header") != header:
                raise Invalid("state.json header differs from this config/version; refusing to resume")
        else:
            stray = [f.name for f in (work, part_p, series_p, diag_p, run_p) if f.exists()]
            if stray:
                raise Invalid(f"{stray} exist without state.json; refusing to resume")
            state = {"header": header, "matched_start": None, "devices": [], "wall_seconds": 0.0, "calls": 0}
        if state.get("complete"):
            done = json.loads(run_p.read_text(encoding="utf-8"))
            if (not done.get("complete") or sha(series_p) != done["series_sha256"]
                    or sha(diag_p) != done["diagnostics_sha256"]):
                raise Invalid("run marked complete but series.npz or diagnostics.npz is missing or altered")
            print(f"already complete: {series_p}", flush=True)
            return 0
        paused_sha, part_sha = state.get("paused_sha256"), state.get("diagnostics_partial_sha256")
        if bool(paused_sha) != bool(part_sha):
            raise Invalid("state.json records only one of the snapshot and diagnostics-prefix hashes")
        prefix, s0 = None, 0
        if paused_sha:
            if not work.exists() or not part_p.exists():
                raise Invalid("missing working snapshot or diagnostics prefix")
            if sha(work) != paused_sha:
                raise Invalid("paused snapshot was altered")
            if sha(part_p) != part_sha:
                raise Invalid("diagnostics prefix was altered")
            if not (state.get("matched_start") or {}).get("passed"):
                raise Invalid("working snapshot without a verified start")
            s0 = snapshot_step(work)
            if s0 % DE or not 0 < s0 < N_END:
                raise Invalid(f"working snapshot at step {s0} is off the grid")
            prefix = load_prefix(part_p, s0)
        else:
            stray = [f.name for f in (work, part_p) if f.exists()]
            if stray:
                raise Invalid(f"{stray} without a recorded hash (unverified snapshot); refusing to resume")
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
    reporter = RunReporter(title=f"{TEST} count control {combo} (GPU)", kind="generic", uses_gpu=True,
                           artifacts={"series": series_p, "diagnostics": diag_p, "run": run_p, "state": state_p},
                           resume_argv=resume, run_key=f"t191_counts:{out}", workers=1, workers_max=1)
    bounds = [round(N_END * (i + 1) / N_TICKS) for i in range(N_TICKS)]
    keys = [f"step#{i + 1:03d}" for i in range(N_TICKS)]
    reporter.plan([Phase("Steps", keys=keys, weights_quality="prior")])
    ticks = {"done": 0}

    def tick(step, already=False):
        previous = ticks["done"]
        while ticks["done"] < N_TICKS and bounds[ticks["done"]] <= step:
            reporter.unit_done("Steps", keys[ticks["done"]], already=already, flush=False)
            ticks["done"] += 1
        if ticks["done"] < N_TICKS and (already or ticks["done"] != previous):
            reporter.unit_started("Steps", keys[ticks["done"]])
        reporter.flush()

    tick(s0, already=True)

    def pause_wanted():
        return pause.requested() or reporter.control().pause

    def verify(box):
        start.verify(box)
        rec, first = json.loads(json.dumps(start.record)), state["matched_start"]
        if not (rec.get("passed") and rec.get("seed") == args.seed and rec.get("ion_ppc") == args.ions
                and rec.get("electron_ppc") == args.electrons and str(rec.get("device", "")).startswith("cuda")):
            raise Failed(f"start record not passed or not this combination: {rec}")
        if first is None:
            state["matched_start"] = rec
            write_json(state_p, state)
        elif any(rec.get(k) != first.get(k) for k in ("ions_sha256", "electrons_sha256", "seed", "ion_ppc",
                                                     "electron_ppc")):
            raise StartChanged("starting arrays differ from the first verified start; refusing to resume")
        reporter.set_activity(f"start verified ({'first call' if first is None else 'resume'}), stepping")

    flags = {}

    def progress(info):
        step = int(info["step"])
        tick(step)
        reporter.set_activity(f"{combo}: step {step} of {N_END}, t = {step * dt:.1f}")
        if pause_wanted():
            flags["paused"] = step
            return "pause"
        return None

    def fetch(s1):
        """This call's new diagnostics rows, checked and appended to the prefix (steps 0, 87, ..., s1)."""
        if s1 % DE or (prefix is not None and s1 <= s0):
            raise Failed(f"call ended at step {s1}, not on the sample grid after {s0}")
        n_new = (s1 - s0) // DE + (prefix is None)
        new = check_diagnostics(start.diagnostics(), n_new, f"diagnostics for steps {s0}..{s1}", like=prefix)
        if prefix is None:
            return new
        return {k: np.concatenate([prefix[k], new[k]]) for k in prefix}

    try:
        reporter.set_activity("preparing and checking the count start on the GPU")
        start = deps["count_start"](cfg, out / "start", pause_wanted)
        res = deps["run_box"](cfg, progress=progress, progress_every_s=args.progress_every, snapshot=work,
                              prepare_markers=start.prepare, check_initial=verify)
        dev = str(res.extra.get("device"))
        state["devices"].append(dev)
        state["calls"] += 1
        state["wall_seconds"] += float(getattr(res, "wall_seconds", 0.0))
        if not dev.startswith("cuda"):
            raise Failed(f"call ran on {dev}, not the GPU")
        if "paused" in flags and not res.complete and work.exists():
            s1 = snapshot_step(work)
            if s1 != res.steps_done or not 0 < s1 < N_END:
                raise Failed(f"snapshot step {s1} differs from steps_done {res.steps_done}")
            diag = fetch(s1)
            state["diagnostics_partial_sha256"] = save_npz(part_p, dict(step=steps[:s1 // DE + 1], **diag))
            state["paused_sha256"] = sha(work)
            write_json(state_p, state)
            raise Paused
        if not res.complete or res.steps_done != N_END:
            raise Failed(f"run ended at step {res.steps_done}, complete {res.complete}")
        series = t175.check_history(res, steps, dt)
        diag = fetch(N_END)
        digest = save_npz(series_p, dict(step=steps, **series))
        diag_digest = save_npz(diag_p, dict(step=steps, **diag))
        result = {"test": TEST, "combo": combo, "complete": True, "dt": dt, "n_steps": N_END, "diag_every": DE,
                  "n_samples": int(len(steps)), "seed": args.seed, "ion_ppc": args.ions,
                  "electron_ppc": args.electrons, "config": cfg.to_dict(),
                  "config_changes": {"n_ion": cfg.n_ion, "n_ele": cfg.n_ele, "t_end": cfg.t_end},
                  "config_check": deps.get("config_check"), "matched_start": state["matched_start"],
                  "devices": state["devices"], "calls": state["calls"], "wall_seconds": state["wall_seconds"],
                  "series_sha256": digest, "series_keys": sorted(["step", *series]),
                  "diagnostics_sha256": diag_digest, "diagnostics_keys": sorted(["step", *diag]),
                  "diagnostics_shapes": {k: list(v.shape) for k, v in sorted(diag.items())},
                  "diagnostics_dtypes": {k: str(v.dtype) for k, v in sorted(diag.items())},
                  "sources": deps["sources"],
                  "paths": {"series": str(series_p), "diagnostics": str(diag_p), "state": str(state_p),
                            "start": str(out / "start")}}
        write_json(run_p, result)
        state["complete"] = True
        state.pop("paused_sha256", None)
        state.pop("diagnostics_partial_sha256", None)
        write_json(state_p, state)
        if part_p.exists():
            part_p.unlink()
        tick(res.steps_done)                     # the last batch may end before a timed callback
    except Paused:
        reporter.close(state="paused", message=f"Paused {combo}")
        print(f"PAUSED {combo}", flush=True)
        return 3
    except StartChanged as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"REFUSED: {exc}", flush=True)
        return 2
    except (Failed, Invalid) as exc:
        reporter.close(state="failed", message=str(exc))
        print(f"FAILED: {exc}", flush=True)
        return 4
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {series_p.name} and {diag_p.name} for {combo}")
    print(json.dumps({"combo": combo, "n_samples": int(len(steps)), "series_sha256": digest,
                      "diagnostics_sha256": diag_digest}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
