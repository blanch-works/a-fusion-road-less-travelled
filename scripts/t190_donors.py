"""T-190 equal-count 512-per-cell donors: CPU start fields at t = 0 (no steps, no GPU).

For RNG seeds 1 and 2 the production matched 256 config (t175_species_run.donor_config, then the captured
S2|d0.2|m256|fixed<seed> unit compared field by field with it) has n_ion and n_ele each set to 512 * 96^2.
Each donor is loaded once with the real opentrap.lhd_box2d.load_markers; the T-167 non-weight fingerprint is
taken before the T-167 prescribed ion weights (mode recipe checked against findings/t167_start_audit.json) are
put on a copy.  t168_start_fields.audit_setting then runs the production CPU field call (grid_fp32, em,
stage-2) and the independent FP64 reference (CIC deposit, rfft2, 2 x 2 solve, E = irfft2(-i k phi)).
The electron hash is t175_start.electron_sha (ele, s, radius, nring, phase: rings included).

Gates per setting (all required for passed):
  T-168 per-setting flags: non-weight state and device weights unchanged, retained mask identical with nothing
  outside it, electron weights and sources exactly zero;
  production vs independent reference: density, phi, db relative L2 < 1e-5 and vector E < 1e-5;
  production 512 vs the same seed's T-169 m256 initial fields (t169_start.read_fields, hash checked):
  phi, db spectra and vector E relative L2 < 1 % each (denominator: the 256 fields).

Outputs: logs/t190/seed<seed>_m512.npz (phi_hat, db_hat, ex, ey: the T-169 initial-field format, so
t169_start.read_fields(path, arrays_sha256) reads it) and findings/t190_donors.json (settings keyed
"seed1|m512", "seed2|m512").  Each finished setting is checkpointed (JSONL under logs/ plus the npz, SHA-256
checked on resume); re-running the same command continues.

Start only through the launcher (AGENTS.md rule W), CPU slot, e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-190 donors m512" --expect-seconds 600
      --self-reporting -- scripts/t190_donors.py > logs/t190_donors.out 2>&1
Idle priority, RunReporter, PAUSE honoured between and inside settings (exit 3).
Exit 0 written and every setting passed, 5 written with a failed gate, 2 invalid inputs, 3 paused,
4 a check or checkpoint failed (nothing written).
"""
from __future__ import annotations

import argparse
import dataclasses
import gc
import hashlib
import json
import os
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import t167_start_audit as T167  # noqa: E402
import t168_start_fields as T168  # noqa: E402
import t169_start as T169  # noqa: E402
import t175_start as T175  # noqa: E402

SEEDS = (1, 2)
PPC, REF_PPC, NGRID = 512, 256, 96
GATES = {"independent_rel_l2_lt": 1e-5, "matched_rel_l2_lt": 1e-2}
SPECTRAL = ("density", "phi", "db")
MATCHED = ("phi", "db", "e")


def name(seed):
    return f"seed{seed}|m{PPC}"


# ---------------------------------------------------------------------------------------------- pure pieces

def config_512(cfg256):
    """The production matched 256 config with each species count set to 512 per cell; nothing else changes."""
    nc = cfg256.nx * cfg256.ny
    if (cfg256.nx != NGRID or cfg256.ny != NGRID or cfg256.n_ion != REF_PPC * nc or cfg256.n_ele != REF_PPC * nc
            or cfg256.rng_seed not in SEEDS or not (cfg256.em and cfg256.stage2 and cfg256.grid_fp32)):
        raise ValueError("expected the production em stage-2 grid_fp32 96^2 config at 256 per cell, seed 1 or 2")
    return dataclasses.replace(cfg256, n_ion=PPC * nc, n_ele=PPC * nc)


def run_setting(cfg, recipe, load, fields, check=lambda: None, chunk=T167.CHUNK):
    """One donor load through T-168 audit_setting.  Adds the hashes of exactly what the field call received:
    ions (prescribed weights in place) and electrons with rings (t175_start.electron_sha)."""
    hashes = {}

    def traced(c, markers):
        hashes["ions_sha256"] = T168.sha(markers["ions"])
        hashes["electrons_sha256"] = T175.electron_sha(markers)
        check()
        return fields(c, markers)

    rec, arrays = T168.audit_setting(cfg, recipe, T167.AMP, load, traced, None, check, chunk)
    rec.pop("fingerprint_matches_t167")     # no T-167 fingerprint exists at 512 per cell
    rec.update(hashes, ppc=PPC, weights_sha256=rec["sha256"]["ion_weights"])
    return rec, arrays


def setting_flags(rec, vs256, gates=GATES):
    tol, mtol = gates["independent_rel_l2_lt"], gates["matched_rel_l2_lt"]
    flags = {
        "non_weight_state_identical": bool(rec["non_weight_state_identical"] and rec["device_weights_identical"]),
        "retained_mask_identical": bool(rec["retained_mask_identical"]
                                        and rec["production_outside_mask_max_abs"] == 0.0),
        "electron_sources_zero": bool(rec["electron_sources_zero"] and rec["electron_weights_zero"]),
    }
    for q in SPECTRAL:
        flags[f"{q}_rel_l2_lt_1e-5"] = bool(rec["rel_l2_vs_reference"][q] < tol)
    flags["e_rel_l2_lt_1e-5"] = bool(rec["real_space"]["e_vs_reference_phi"] < tol)
    for q in MATCHED:
        flags[f"matched_{q}_vs_m256_lt_1pct"] = bool(vs256[q] < mtol)
    return flags


def score_setting(rec, arrays, ref, gates=GATES):
    """Compare with the same seed's T-169 m256 initial fields and set the per-setting flags and verdict."""
    nx, ny = arrays["ex"].shape[1], arrays["ex"].shape[0]
    vs256 = T168.matched(arrays, ref, T168.retained_mask(nx, ny), T168.multiplicity(nx, ny))
    flags = setting_flags(rec, vs256, gates)
    return dict(rec, matched_vs_t169_m256=vs256, flags=flags, passed=all(flags.values()))


# ---------------------------------------------------------------------------------------------- real inputs

def t169_reference(root, seed):
    """The T-169 m256 initial fields of this seed, hash checked against findings/t169_matched_score.json."""
    root = Path(root)
    score = json.loads((root / "findings/t169_matched_score.json").read_text(encoding="utf-8"))
    info = score["pairs"][f"seed{seed}"]["matched_start"][str(REF_PPC)]
    if not (info["passed"] and info["seed"] == seed and info["ppc"] == REF_PPC and info["recipe"] == "T-167"):
        raise ValueError(f"T-169 seed {seed} m{REF_PPC} start is not a passed T-167 start")
    rel = f"logs/t169_initial/seed{seed}_m{REF_PPC}.npz"
    arrays = T169.read_fields(root / rel, info["arrays_sha256"])
    return arrays, {"npz": rel, "arrays_sha256": info["arrays_sha256"], "weights_sha256": info["weights_sha256"]}


def checked_recipe(t167_json):
    recipe = T167.mode_recipe()
    recorded = json.loads(Path(t167_json).read_text(encoding="utf-8"))["mode_recipe"]
    if (any(recorded[k] != v.tolist() for k, v in zip(("mx", "my", "phi"), recipe))
            or recorded["amplitude_a"] != T167.AMP or recorded["m_cut"] != T168.M_CUT):
        raise ValueError("mode recipe differs from T-167")
    return recipe


def real_deps(root, rows, t167_json):
    from opentrap import lhd_box2d as B
    from opentrap.runctl import PauseRequest, lower_priority
    import scipy
    import t145_lhd_box as lab
    import t172_dense_run as t172
    import t175_species_run as species
    import warp

    base = t172.real_deps(rows)
    cfgs, checks = {}, {}
    for seed in SEEDS:
        cfg, check = species.donor_config(rows, base, seed)
        nc = cfg.nx * cfg.ny
        cfg256 = dataclasses.replace(cfg, n_ion=REF_PPC * nc, n_ele=REF_PPC * nc)
        key = f"S2|d0.2|m{REF_PPC}|fixed{seed}"
        if T167.load_kref(rows, key) != check["kref"]:
            raise ValueError(f"kernel reference differs for {key}")
        fixed, spec = t172.capture_unit(lab, T167, key, check["kref"])
        if fixed.to_dict() != cfg256.to_dict() or not spec.get("matched_start"):
            raise ValueError(f"{key} differs from the donor config at {REF_PPC} per cell")
        cfgs[seed] = config_512(cfg256)
        checks[seed] = {"captured": key, "identical": True, "kref": check["kref"]}
    refs = {seed: t169_reference(root, seed) for seed in SEEDS}

    def fields(cfg, markers):
        return T168.production_fields(B, cfg, markers)

    files = (__file__, T167.__file__, T168.__file__, T169.__file__, T175.__file__, species.__file__, B.__file__)
    return dict(cfgs=cfgs, config_checks=checks, recipe=checked_recipe(t167_json), load=B.load_markers,
                fields=fields, refs={s: r[0] for s, r in refs.items()}, ref_info={s: r[1] for s, r in refs.items()},
                sources={Path(f).name: T168._file_sha(f) for f in files}, pause=PauseRequest(),
                lower_priority=lower_priority,
                versions={"numpy": np.__version__, "scipy": scipy.__version__,
                          "warp": str(getattr(warp, "__version__", getattr(warp.config, "version", "?")))})


# ---------------------------------------------------------------------------------------------- CLI

def main(argv=None, deps=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", default=str(ROOT / "findings" / "t190_donors.json"))
    p.add_argument("--log-dir", default=str(ROOT / "logs"))
    p.add_argument("--rows", default=str(ROOT / "findings" / "t145_lhd_box.json"))
    p.add_argument("--t167", default=str(ROOT / "findings" / "t167_start_audit.json"))
    p.add_argument("--chunk", type=int, default=T167.CHUNK)
    args = p.parse_args(argv)
    if args.chunk < 1:
        print("invalid --chunk", flush=True)
        return 2
    from opentrap.runctl import CheckpointMismatch, JsonlCheckpoint, Phase, RunReporter

    out, logs = Path(args.out).resolve(), Path(args.log_dir).resolve()
    try:
        deps = deps or real_deps(ROOT, args.rows, args.t167)
    except Exception as exc:     # any failure to assemble inputs: nothing has run
        print(f"invalid inputs: {type(exc).__name__}: {exc}", flush=True)
        return 2
    pause = deps["pause"]
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    deps["lower_priority"]("idle")

    names = [name(s) for s in SEEDS]
    stem = out.stem + "-" + hashlib.sha256(str(out).encode()).hexdigest()[:12]
    checkpoint, npz_dir = logs / (stem + ".jsonl"), logs / "t190"
    header = {"configs": {str(s): dataclasses.asdict(deps["cfgs"][s]) for s in SEEDS}, "chunk": args.chunk,
              "device": T168.DEVICE, "gates": GATES, "amplitude_a": T167.AMP, "ppc": PPC,
              "t169_m256": {str(s): deps["ref_info"][s] for s in SEEDS}, "sources": deps["sources"],
              "versions": deps["versions"]}
    try:
        cp = JsonlCheckpoint(checkpoint, header)
    except CheckpointMismatch as exc:
        print(f"invalid checkpoint: {exc}", flush=True)
        return 2
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    reporter = RunReporter(title="T-190 donors m512 (CPU, t = 0)", kind="generic",
                           artifacts={"output": out, "checkpoint": checkpoint}, resume_argv=resume,
                           run_key=f"t190_donors:{out}", workers=1, workers_max=1)
    reporter.plan([Phase("Settings", keys=names, weights_quality="prior")])

    def check():
        if pause.requested() or reporter.control().pause:
            raise T167.Paused

    settings = {}
    try:
        for seed, nm in zip(SEEDS, names):
            check()
            already = nm in cp

            def compute():
                reporter.unit_started("Settings", nm)
                reporter.set_activity(f"{nm}: load once, prescribe, FP64 reference, production CPU field call")
                rec, arrays = run_setting(deps["cfgs"][seed], deps["recipe"], deps["load"], deps["fields"],
                                          check, args.chunk)
                return score_setting(rec, arrays, deps["refs"][seed]), arrays

            rec, _ = T168.checkpoint_setting(cp, nm, compute, npz_dir)
            path = npz_dir / cp.get(nm)["npz"]
            settings[nm] = dict(rec, npz=str(path), arrays_sha256=cp.get(nm)["npz_sha256"],
                                t169_m256=deps["ref_info"][seed])
            reporter.unit_done("Settings", nm, seconds=rec["wall_s"], already=already)
            r, m = rec["rel_l2_vs_reference"], rec["matched_vs_t169_m256"]
            print(f"{nm}: n {r['density']:.2e} phi {r['phi']:.2e} db {r['db']:.2e} "
                  f"E {rec['real_space']['e_vs_reference_phi']:.2e} | vs m256 phi {m['phi']:.2e} db {m['db']:.2e} "
                  f"E {m['e']:.2e} | passed {rec['passed']} ({rec['wall_s']:.0f} s)", flush=True)
            gc.collect()
    except T167.Paused:
        reporter.close(state="paused", message=f"Paused with {len(cp)} settings saved")
        print(f"PAUSED with {len(cp)} settings saved", flush=True)
        return 3
    except ValueError as exc:
        reporter.close(state="failed", message=f"{exc}")
        print(f"check failed: {exc}", flush=True)
        return 4
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    all_passed = all(r["passed"] for r in settings.values())
    result = {
        "test": "T-190", "status": "complete", "device": T168.DEVICE, "ppc": PPC, "reference_ppc": REF_PPC,
        "seeds": list(SEEDS), "gates": GATES, "amplitude_a": T167.AMP, "recipe": "T-167",
        "config_checks": {str(s): v for s, v in deps.get("config_checks", {}).items()},
        "configs": header["configs"],
        "production_path": "t168_start_fields.production_fields: _Device(cfg, 'cpu', markers).field_from, grid_fp32,"
                           " em, stage-2; no steps",
        "reference": "t168_start_fields.audit_setting FP64 CIC + rfft2/N + 2x2 solve; E = irfft2(-i k phi nx ny)",
        "matched": "512 vs T-169 m256 same seed, retained 0 < |m| <= 32 with multiplicity, vector E;"
                   " denominator the 256 fields",
        "settings": settings,
        "all_passed": all_passed,
        "sources": deps["sources"],
    }
    if not T167._finite(result):
        reporter.close(state="failed", message="non-finite metric; nothing written")
        print("non-finite metric; nothing written", flush=True)
        return 4
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(out)
    reporter.close(state="finished", message=f"Saved {out.name}; all passed {all_passed}")
    print(json.dumps({"all_passed": all_passed, **{k: v["flags"] for k, v in settings.items()}}, indent=1),
          flush=True)
    return 0 if all_passed else 5


if __name__ == "__main__":
    raise SystemExit(main())
