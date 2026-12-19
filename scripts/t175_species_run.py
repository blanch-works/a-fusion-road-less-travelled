"""Species-count control run, T-175 (default seed 1) or T-182 (--seed 2).

One call per combination, --ions 256 --electrons 128 or --ions 128 --electrons 256 (markers per cell).  The
BoxConfig is the T-169 m128 config for the requested seed, with only n_ion, n_ele and
t_end = 87000 dt changed; diag_every stays 87 (1001 samples,
step 0 included).  The start is t175_start.SpeciesStart: its prepare and verify go to run_box on every call,
resumes included (run_box rebuilds the t = 0 markers on each call before restoring the snapshot); the first
verified record is kept in state.json and a resume whose starting arrays hash differently is refused.

Outputs in logs/t175 or logs/t182, under i<ions>_e<electrons> (atomic): series.npz (step, t, W, gi, ge, qi, qe, w2i, w2e, phi, geb,
qeb, kys = ky spectrum per sample, ky) and run.json.  No scoring here.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-175 i256 e128" --expect-seconds N
      --self-reporting --detach -- scripts/t175_species_run.py --ions 256 --electrons 128 > logs/t175_i256.log 2>&1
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

from t172_dense_run import (SERIES, SERIES_EXTRA, Failed, Invalid, Paused, sha, snapshot_step,  # noqa: E402
                            write_json)

VERSION = "t175-species-1"
DE, N_END, N_TICKS = 87, 1000 * 87, 100
TESTS = {1: "T-175", 2: "T-182"}
COMBOS = {(256, 128), (128, 256)}


class StartChanged(Exception):
    pass


def check_history(res, steps, dt):
    """One finite value per expected step for every series and the ky spectrum; t == step * dt exactly."""
    t = np.asarray(res.t, dtype=float)
    if t.shape != steps.shape or not np.array_equal(t, steps * dt):
        raise Failed(f"t does not cover the expected {len(steps)} steps (got {t.shape})")
    out = {n: np.asarray(getattr(res, a), dtype=float) for n, a in SERIES.items()}
    out.update({n: np.asarray(res.extra.get(k, []), dtype=float) for n, k in SERIES_EXTRA.items()})
    bad = [n for n, v in out.items() if v.shape != steps.shape or not np.all(np.isfinite(v))]
    kys, ky = np.asarray(res.ky_spectrum), np.asarray(res.ky, dtype=float)
    if (kys.ndim != 2 or kys.shape != (len(steps), len(ky)) or not np.all(np.isfinite(kys))
            or not np.all(np.isfinite(ky))):
        bad.append(f"kys {kys.shape} / ky {ky.shape}")
    if bad:
        raise Failed(f"series {bad} have the wrong shape or non-finite values")
    return dict(out, kys=kys, ky=ky)


def donor_config(rows, base, seed):
    """Compare both fixed2 unit configs with the frozen seed-1 reference."""
    if seed == 1:
        return base["cfg"], base["config_check"]
    import t145_lhd_box as lab
    import t167_start_audit as t167
    import t172_dense_run as t172

    cfg = dataclasses.replace(base["cfg"], rng_seed=seed)
    keys = [f"S2|d0.2|m{p}|fixed{seed}" for p in (128, 256)]
    kref = base["config_check"]["kref"]
    for key, p in zip(keys, (128, 256)):
        if t167.load_kref(rows, key) != kref:
            raise Invalid(f"kernel reference differs for {key}")
        fixed, spec = t172.capture_unit(lab, t167, key, kref)
        n = p * cfg.nx * cfg.ny
        expected = dataclasses.replace(cfg, n_ion=n, n_ele=n)
        if fixed.to_dict() != expected.to_dict() or not spec.get("matched_start"):
            raise Invalid(f"unexpected donor configuration for {key}")
    return cfg, dict(captured=keys[0], compared=keys[1], identical=True,
                     normalised_counts=True, kref=kref, switches=dict(spec["switches"]))


def real_deps(rows, seed=1):
    from opentrap import lhd_box2d as B
    from opentrap.runctl import PauseRequest, lower_priority
    import t172_dense_run as t172
    import t175_start

    base = t172.real_deps(rows)
    cfg, config_check = donor_config(rows, base, seed)
    if not str(B.default_device()).startswith("cuda"):
        raise Invalid(f"no GPU: default device {B.default_device()}")

    def species_start(cfg, out_dir, pause_wanted):
        return t175_start.SpeciesStart(ROOT, cfg, out_dir, pause_wanted, Paused)

    sources = dict(base["sources"], **{Path(f).name: sha(f) for f in (__file__, t172.__file__, t175_start.__file__)})
    return dict(cfg=cfg, run_box=B.run_box, species_start=species_start, pause=PauseRequest(),
                lower_priority=lower_priority, sources=sources, config_check=config_check)


def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--ions", type=int, choices=(128, 256), required=True)
    p.add_argument("--seed", type=int, choices=tuple(TESTS), default=1)
    p.add_argument("--electrons", type=int, choices=(128, 256), required=True)
    p.add_argument("--out-dir", default=None)
    p.add_argument("--rows", default=str(ROOT / "findings" / "t145_lhd_box.json"))
    p.add_argument("--progress-every", type=float, default=5.0)
    args = p.parse_args(argv)
    if (args.ions, args.electrons) not in COMBOS:
        p.error(f"allowed (ions, electrons): {sorted(COMBOS)}")
    from opentrap.runctl import Phase, RunReporter

    combo = f"i{args.ions}_e{args.electrons}"
    test = TESTS[args.seed]
    tag = test.lower().replace("-", "")
    out = Path(args.out_dir or ROOT / "logs" / tag / combo).resolve()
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
    header = json.loads(json.dumps({"version": VERSION, "combo": combo, "config": cfg.to_dict(), "n_end": N_END,
                                    "diag_every": DE, "sources": deps["sources"]}))

    try:
        out.mkdir(parents=True, exist_ok=True)
        if state_p.exists():
            state = json.loads(state_p.read_text(encoding="utf-8"))
            if state.get("header") != header:
                raise Invalid("state.json header differs from this config/version; refusing to resume")
        else:
            stray = [f.name for f in (work, series_p, run_p) if f.exists()]
            if stray:
                raise Invalid(f"{stray} exist without state.json; refusing to resume")
            state = {"header": header, "matched_start": None, "devices": [], "wall_seconds": 0.0, "calls": 0}
        if state.get("complete"):
            done = json.loads(run_p.read_text(encoding="utf-8"))
            if not done.get("complete") or sha(series_p) != done["series_sha256"]:
                raise Invalid("run marked complete but series.npz is missing or altered")
            print(f"already complete: {series_p}", flush=True)
            return 0
        if state.get("paused_sha256") and not work.exists():
            raise Invalid("missing working snapshot")
        if work.exists():
            if state.get("paused_sha256") and sha(work) != state["paused_sha256"]:
                raise Invalid("paused snapshot was altered")
            if not (state.get("matched_start") or {}).get("passed"):
                raise Invalid("working snapshot without a verified start")
            ws = snapshot_step(work)
            if ws % DE or not 0 < ws < N_END:
                raise Invalid(f"working snapshot at step {ws} is off the grid")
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
    reporter = RunReporter(title=f"{test} species control {combo} (GPU)", kind="generic", uses_gpu=True,
                           artifacts={"series": series_p, "run": run_p, "state": state_p}, resume_argv=resume,
                           run_key=f"{tag}_species_run:{out}", workers=1, workers_max=1)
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

    tick(snapshot_step(work) if work.exists() else 0, already=True)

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

    try:
        reporter.set_activity("preparing and checking the species start on the GPU")
        start = deps["species_start"](cfg, out / "start", pause_wanted)
        res = deps["run_box"](cfg, progress=progress, progress_every_s=args.progress_every, snapshot=work,
                              prepare_markers=start.prepare, check_initial=verify)
        dev = str(res.extra.get("device"))
        state["devices"].append(dev)
        state["calls"] += 1
        state["wall_seconds"] += float(getattr(res, "wall_seconds", 0.0))
        state.pop("paused_sha256", None)
        write_json(state_p, state)
        if not dev.startswith("cuda"):
            raise Failed(f"call ran on {dev}, not the GPU")
        if "paused" in flags and not res.complete and work.exists():
            raise Paused
        if not res.complete or res.steps_done != N_END:
            raise Failed(f"run ended at step {res.steps_done}, complete {res.complete}")
        series = check_history(res, steps, dt)
        tmp = out / "series.tmp.npz"
        np.savez(tmp, step=steps, **series)
        digest = sha(tmp)
        tmp.replace(series_p)
        if sha(series_p) != digest:
            raise Failed("series.npz hash changed on replace")
        result = {"test": test, "combo": combo, "complete": True, "dt": dt, "n_steps": N_END, "diag_every": DE,
                  "n_samples": int(len(steps)), "ion_ppc": args.ions, "electron_ppc": args.electrons,
                  "config": cfg.to_dict(),
                  "config_changes": {"n_ion": cfg.n_ion, "n_ele": cfg.n_ele, "t_end": cfg.t_end},
                  "config_check": deps.get("config_check"), "matched_start": state["matched_start"],
                  "devices": state["devices"], "calls": state["calls"], "wall_seconds": state["wall_seconds"],
                  "series_sha256": digest, "series_keys": sorted(["step", *series]), "sources": deps["sources"],
                  "paths": {"series": str(series_p), "state": str(state_p), "start": str(out / "start")}}
        write_json(run_p, result)
        state["complete"] = True
        write_json(state_p, state)
        tick(res.steps_done)                     # the last batch may end before a timed callback
    except Paused:
        if work.exists():
            state["paused_sha256"] = sha(work)
            write_json(state_p, state)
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
    reporter.close(state="finished", message=f"Saved {series_p.name} for {combo}")
    print(json.dumps({"combo": combo, "n_samples": int(len(steps)), "series_sha256": digest}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
