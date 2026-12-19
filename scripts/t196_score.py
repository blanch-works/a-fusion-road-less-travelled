"""T-196: offline score of the A100 80GB 512/512 control against the A100 40GB T-194 seed-1 512/512 run (numpy only).

Labels: C = A100 80GB, second VM, T-196 control (logs/t196/seed1, scripts/t196_control.py through t191_counts.py);
L = A100 40GB, T-194 seed 1 (logs/t194/seed1).  Same T-190 seed1|m512 start, same 512/512 counts, no runs here.

--control-only (needs no T-194 file): C is checked alone and findings/t196_control.json is written.
  run.json and platform.json have the T-193/T-194 schema (keys of logs/t193/seed1); test T-191, combo
     seed1_i512_e512, complete, dt, 87,000 steps, cadence 87, 1001 samples, seed 1, 512/512; config equal to the
     local T-191 seed 1 config except n_ele (int 512 per cell); config_changes n_ion, n_ele, t_end consistent;
     config_check exactly {identical: true, reference: "T-190 seed1 512/512"}; every call on the start device,
     calls = devices; wall time finite and positive; series and diagnostics hashes differ from the local T-191 and
     the T-193 seed 1 files (not a copy).
  matched_start: the T-193 keys; passed, seed 1, 512/512, recipe T-167, cuda, experiment T-196; cpu_relative and
     gpu_vs_local each in [0, 1e-5); hash_checks against T-190 seed1|m512 as T-194: quantised keys all true, each raw
     flag true exactly when the recorded hash equals T-190 (ions: weights too); field archive present with its digest;
     state.json complete with the same record.  Series and diagnostics as T-191 (1001 samples, band and anchor sums).
  platform.json: test T-196, GPU name with both "A100" and "80GB", python, numpy, scipy and warp recorded, sources
     equal to run.json sources; lhd_box2d.py (solver), t191_diag.py (recorder) and t191_counts.py (driver) hashes
     equal those of the local T-191 seed 1 run; elapsed finite, positive, not below the wall time of a single call.
  Report: fixed clock (steps 488 x 87 .. 767 x 87) and own development clock (peak + [30, 130]); development;
     D, qe, qi, ge, qe - ge totals with signed electric and magnetic parts; T-187 moments and signed |m_y| bands;
     wall and VM costs.  No forecasts.

Default: findings/t196_score.json.  A fresh control-only report must agree with the saved findings/t196_control.json,
and a fresh T-194 seed 1 score (t194_score.score, which revalidates T-193 and T-191) with the saved
findings/t194_seed1.json (numbers to 1e-12 relative).  C and L hashes must differ.  Both clocks: L, C, C - L, C/L,
|C/L - 1| for every quantity and part; moment and band differences; start and version identity; cost ratios.
Forecasts, fixed clock, scored separately: D_shift_lt_10pct and qe_shift_lt_10pct, HIT when L > 0, C > 0 and
|C/L - 1| < 0.10; a non-positive L mean is INCONCLUSIVE.  Platform comparison of one draw: no pooling, no qualification.

Any failure: exit 2, nothing written.  Atomic output.

    pythonw scripts/launch.py --slot cpu --name "T-196 control" --expect-seconds 60 -- scripts/t196_score.py --control-only
    pythonw scripts/launch.py --slot cpu --name "T-196 score" --expect-seconds 180 -- scripts/t196_score.py
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import t191_score as t191
import t193_score as t193
import t194_score as t194

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
TEST, SEED = "T-196", 1
IONS, ELECTRONS = 512, 512
RAW, HASH_KEYS = t193.RAW, t193.HASH_KEYS
SOURCES = (*t193.SOURCES, "t191_counts.py")
SHIFT_LIMIT = t193.SHIFT_LIMIT
COMBO = f"seed{SEED}_i{IONS}_e{ELECTRONS}"
REFERENCE = f"T-190 seed{SEED} 512/512"
LABELS = {"C": "A100 80GB, second VM: T-196 control 512/512 (logs/t196/seed1)",
          "L": "A100 40GB: T-194 seed 1 512/512 (logs/t194/seed1)"}
exact = t194.exact


# ------------------------------------------------------------------------------------------------- control

def check_start(ms, ref, local_ms, schema_ms, start_dir):
    if not isinstance(ms, dict) or set(ms) != set(schema_ms):
        raise Invalid(f"C matched_start keys differ from T-193's: {sorted(set(ms or {}) ^ set(schema_ms))}")
    for k, v in (("passed", True), ("seed", SEED), ("ion_ppc", IONS), ("electron_ppc", ELECTRONS),
                 ("recipe", "T-167"), ("experiment", TEST)):
        if not sc.t172._same(ms.get(k), v):
            raise Invalid(f"C matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    if not str(ms.get("device", "")).startswith("cuda"):
        raise Invalid(f"C matched_start device {ms.get('device')!r} is not cuda")
    t191.hex64(ms, ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256"), "C matched_start")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_local")}
    hc = ms["hash_checks"]
    if not isinstance(hc, dict) or set(hc) != set(HASH_KEYS) or not all(type(v) is bool for v in hc.values()):
        raise Invalid(f"C hash_checks keys or values malformed: {hc!r}")
    failed = sorted(k for k in HASH_KEYS if k not in RAW and not hc[k])
    if failed:
        raise Invalid(f"C start differs from local T-190 beyond quantisation: {failed}")
    donor = ref["donor"]
    t191.hex64(donor, ("ions_sha256", "weights_sha256", "electrons_sha256"), f"T-190 seed{SEED}|m512")
    same = {k: ms[k] == donor[k] for k in ("ions_sha256", "electrons_sha256", "weights_sha256")}
    for k in RAW:
        if hc[k] != same[k]:
            raise Invalid(f"C hash_checks {k} = {hc[k]} but recorded hash {'equals' if same[k] else 'differs from'} T-190")
    if same["ions_sha256"] and not same["weights_sha256"]:
        raise Invalid("C ions equal T-190 but ion weights differ")
    if ms["electrons_sha256"] == local_ms["electrons_sha256"]:
        raise Invalid("C electrons equal the local 512/256 electrons")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"C initial field archive {p.name} missing or altered")
    return {"identity_vs_t190": "bitwise" if all(hc[k] for k in RAW) else "quantised", "hash_checks": hc,
            "recorded_equal_to_t190": same, **rel}


def load_control(root):
    ref = t191.reference(root, SEED)
    local = t191.load_run(root, SEED, ref)
    lmeta = t193.local_meta(root, local)
    sdir = root / "logs" / "t193" / f"seed{SEED}"
    smeta = sc.read_json(sdir / "run.json", "T-193 run.json (schema)")
    splat = sc.read_json(sdir / "platform.json", "T-193 platform.json (schema)")
    d = root / "logs" / "t196" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "C run.json")
    state = sc.read_json(d / "state.json", "C state.json")
    plat = sc.read_json(d / "platform.json", "C platform.json")
    try:
        for what, a, b in (("run.json", meta, smeta), ("platform.json", plat, splat)):
            if set(a) != set(b):
                raise Invalid(f"C {what} keys differ from T-193/T-194's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", "T-191"), ("combo", COMBO), ("complete", True), ("n_steps", sc.N_END),
                     ("diag_every", sc.CADENCE), ("n_samples", sc.N_SAMPLES), ("seed", SEED), ("ion_ppc", IONS),
                     ("electron_ppc", ELECTRONS)):
            if not exact(meta[k], v):
                raise Invalid(f"C: {k} = {meta[k]!r}, expected {v!r}")
        dt = meta["dt"]
        if (not isinstance(dt, float) or not math.isclose(dt, sc.DT, rel_tol=1e-12, abs_tol=0)
                or not exact(dt, lmeta["dt"])):
            raise Invalid(f"C: dt {dt!r} differs from local {lmeta['dt']!r}")
        cfg, lcfg = meta["config"], lmeta["config"]
        diff = sorted(k for k in set(cfg) | set(lcfg) if not t193.same_value(cfg.get(k), lcfg.get(k)))
        if diff != ["n_ele"] or not exact(cfg["n_ele"], ELECTRONS * sc.CELLS):
            raise Invalid(f"C: config differs from local T-191 in {diff} (expected only n_ele = {ELECTRONS * sc.CELLS})")
        ch = meta["config_changes"]
        if (not isinstance(ch, dict) or set(ch) != set(sc.CONFIG_CHANGES)
                or not all(t193.same_value(ch[k], cfg[k]) for k in sc.CONFIG_CHANGES)):
            raise Invalid("C: config_changes inconsistent")
        want = {"identical": True, "reference": REFERENCE}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"C: config_check {meta['config_check']!r}, expected {want!r}")
        ms = meta["matched_start"]
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not isinstance(ms, dict)
                or not all(x == ms.get("device") for x in devs) or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"C: devices {devs!r} not all on the start device or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"C: wall_seconds {wall!r}")
        start = check_start(ms, ref, local["matched_start"], smeta["matched_start"], d / "start")
        if state.get("complete") is not True or state.get("matched_start") != ms:
            raise Invalid("C: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] in (local[k], smeta.get(k)):
                raise Invalid(f"C: {k} missing or equal to the local T-191 or T-193 file (a copy)")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("C: platform.json sources differ from run.json sources")
        hashes = {n: t193.source_hash(src, n, "C sources") for n in SOURCES}
        for n, h in hashes.items():
            if h != t193.source_hash(lmeta["sources"], n, "local T-191 sources"):
                raise Invalid(f"C: {n} source hash differs from the local T-191 seed {SEED} run")
        el, ver = plat["elapsed"], plat["versions"]
        if plat["test"] != TEST:
            raise Invalid(f"C: platform.json test {plat['test']!r}")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"C: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        if (not isinstance(ver, dict) or not isinstance(ver.get("gpu"), str) or "A100" not in ver["gpu"]
                or "80GB" not in ver["gpu"]
                or not all(isinstance(ver.get(k), str) and ver[k] for k in ("python", "numpy", "scipy", "warp"))):
            raise Invalid(f"C: platform versions {ver!r} incomplete or not an A100 80GB")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"C: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"C: series keys missing {missing}")
    g = sc.check_series(z, dt, "C")
    diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "C")
    return {"combo": COMBO, "g": g, "steps": sc.STEPS, "diag": diag, "band_checks": t191.check_bands(g, diag, "C"),
            "series_sha256": meta["series_sha256"], "diagnostics_sha256": meta["diagnostics_sha256"],
            "config_check": meta["config_check"], "matched_start": ms, "start": start, "sources": hashes,
            "platform": {"elapsed": float(el), "versions": ver},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ windows

def windows(runs):
    """Fixed-clock and own-development-clock cell means of each run, checked against sc.span / sc.post_stats."""
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    w = {"m": {}, "idx": {}, "ctx": {}, "sm": None, "pi": None, "used": None, "reason": None}
    for lab, r in runs.items():
        means, w["ctx"][lab] = sc.span(r)
        w["idx"][lab] = comp.span_index(r["steps"], lab)
        w["m"][lab] = comp.cell_means(arrays[lab], w["idx"][lab], lab)[0]
        comp.check_against(w["m"][lab], means, lab, "fixed clock")
    w["devs"] = {lab: sc.development(r) for lab, r in runs.items()}
    posts = {lab: sc.post_stats(r["g"], w["devs"][lab]["t_peak"] + sc.POST[0], w["devs"][lab]["t_peak"] + sc.POST[1])
             for lab, r in runs.items()}
    if any(p is None for p in posts.values()):
        w["reason"] = "post window not covered: " + ", ".join(k for k, p in posts.items() if p is None)
        return w
    w["sm"], w["pi"], w["used"] = {}, {}, {}
    for lab in runs:
        w["pi"][lab] = comp.post_index(arrays[lab]["t"], posts[lab]["window"], lab)
        w["sm"][lab] = comp.cell_means(arrays[lab], w["pi"][lab], lab, comp.block_avg)[0]
        comp.check_against(w["sm"][lab], posts[lab], lab, "development clock")
        w["used"][lab] = {"window": posts[lab]["window"], "n_samples_used": int(len(w["pi"][lab]))}
    return w


SPAN = {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE}
POST_WHAT = "own peak + [30, 130], first 8 x floor(n/8) samples, mean of 8 block means"
DEFINITIONS = {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
               "reduced": "qe_minus_ge = qe - ge", "bands": "signed |m_y| spectra, sum over |m_y| = series",
               "moments": "T-187 particle, anchor, storage (ion kinetic energy)"}


def record_ends(r):
    return {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])} for k in t191.REPORTED}


def control_report(root):
    root = Path(root)
    c = load_control(root)
    w = windows({"C": c})
    dev = w["devs"]["C"]
    secondary = {"clock": "development", "what": POST_WHAT, "development": dev,
                 "development_flag": {"passed": dev.get("passed"), "reason": dev.get("reason")}}
    if w["sm"] is None:
        secondary.update(means=None, reason=w["reason"])
    else:
        secondary.update(window=w["used"]["C"], means=w["sm"]["C"],
                         diagnostics=t191.diag_summary(c["diag"], w["pi"]["C"]))
    out = {"test": TEST, "mode": "control_only", "what": "A100 80GB T-196 control, 512/512 seed 1, checked alone",
           "seed": SEED, "label": {"C": LABELS["C"]},
           "inputs": {"control": f"logs/t196/seed{SEED}", "local": f"logs/t191/seed{SEED}_i512_e256",
                      "schema": f"logs/t193/seed{SEED}", "electron_reference":
                      f"findings/t190_donors.json settings seed{SEED}|m512"},
           "config_differs_from_local_t191_in": ["n_ele"], "start": c["start"], "sources": c["sources"],
           "platform": c["platform"],
           "run": {k: c[k] for k in ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start",
                                      "band_checks")},
           "cost": {**c["cost"], "elapsed": c["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": record_ends(c),
           "primary": {"clock": "fixed", "span": SPAN, "means": w["m"]["C"], "context": w["ctx"]["C"],
                       "diagnostics": t191.diag_summary(c["diag"], w["idx"]["C"])},
           "secondary": secondary, "definitions": DEFINITIONS,
           "caveat": "one draw on one A100 80GB: descriptive only, nothing scored, no pooling, no qualification"}
    return sc.t172.finite(out), c


# ------------------------------------------------------------------------------------------------ compare

def forecasts(fixed):
    out = {}
    for name, q in (("D_shift_lt_10pct", "D"), ("qe_shift_lt_10pct", "qe")):
        lo, co = fixed[q]["total"]["L"], fixed[q]["total"]["C"]
        shift = abs(co / lo - 1) if lo > 0 else None
        v = "INCONCLUSIVE" if shift is None else ("HIT" if co > 0 and shift < SHIFT_LIMIT else "MISS")
        out[name] = {"text": f"C > 0, L > 0 and |C/L - 1| < {SHIFT_LIMIT:g} for {q} on the fixed clock "
                             f"(C = A100 80GB, L = A100 40GB)", "L": lo, "C": co, "abs_shift": shift, "verdict": v}
    return out


def saved(root, name, test, what):
    p = root / "findings" / name
    obj = sc.read_json(p, what)
    if obj.get("test") != test or not exact(obj.get("seed"), SEED):
        raise Invalid(f"findings/{name} is not the saved {what}")
    return obj, {"path": f"findings/{name}", "sha256": sc.sha_bytes(p.read_bytes())}


def unchanged(fresh, old, what):
    bad = t194.agree(json.loads(json.dumps(fresh, allow_nan=False)), old)
    if bad:
        raise Invalid(f"{what} re-score differs from the saved file at {bad[:5]}")


def score(root):
    root = Path(root)
    ctl, ctl_info = saved(root, "t196_control.json", TEST, "T-196 control-only report")
    if ctl.get("mode") != "control_only":
        raise Invalid("findings/t196_control.json is not a control-only report")
    s194, s194_info = saved(root, f"t194_seed{SEED}.json", "T-194", f"T-194 seed {SEED} score")
    report, c = control_report(root)
    unchanged(report, ctl, "T-196 control")
    unchanged(t194.score(root, SEED), s194, f"T-194 seed {SEED}")
    ref, local, low, lmeta, lplat, _ = t194.load_low(root, SEED)
    lo = t194.load_high(root, SEED, ref, low, lmeta, lplat, local)
    if lo["series_sha256"] != s194["runs"]["H"]["series_sha256"]:
        raise Invalid("L: T-194 files changed while reading")
    for k in ("series_sha256", "diagnostics_sha256"):
        if c[k] == lo[k]:
            raise Invalid(f"C {k} equals T-194's (a copy, not a control)")
    runs = {"L": lo, "C": c}
    w = windows(runs)
    diag = {k: r["diag"] for k, r in runs.items()}
    fixed = t193.compare(w["m"]["L"], w["m"]["C"])
    primary = {"clock": "fixed", "span": SPAN, "comparison": fixed, "context": w["ctx"],
               "diagnostics": t193.diagnostics(diag, w["idx"]), "forecasts": forecasts(fixed)}
    secondary = {"clock": "development", "what": POST_WHAT, "development": w["devs"],
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in w["devs"].items()}}
    if w["sm"] is None:
        secondary.update(comparison=None, reason=w["reason"])
    else:
        secondary.update(windows=w["used"], comparison=t193.compare(w["sm"]["L"], w["sm"]["C"]),
                         diagnostics=t193.diagnostics(diag, w["pi"]))
    lms, cms = lo["matched_start"], c["matched_start"]
    lv, cv = lo["platform"]["versions"], c["platform"]["versions"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    out = {"test": TEST, "mode": "compare", "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "inputs": {"t196_saved_control": ctl_info, "t194_saved_score": s194_info, "C": f"logs/t196/seed{SEED}",
                      "L": f"logs/t194/seed{SEED}"},
           "labels": LABELS,
           "start": {"C": c["start"], "L": lo["start"],
                     "recorded_equal_C_vs_L": {k: cms[k] == lms[k] for k in
                                               ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256")}},
           "sources": {"C": c["sources"], "L": lo["sources"],
                       "equal": all(c["sources"][n] == lo["sources"][n] for n in lo["sources"])},
           "platform": {"C": c["platform"], "L": lo["platform"],
                        "versions_equal_except_gpu": {k: v for k, v in cv.items() if k != "gpu"}
                        == {k: v for k, v in lv.items() if k != "gpu"}},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"C": c["cost"], "L": lo["cost"],
                    "C_over_L_wall": c["cost"]["wall_seconds"] / lo["cost"]["wall_seconds"],
                    "C_elapsed": c["platform"]["elapsed"], "L_elapsed": lo["platform"]["elapsed"],
                    "C_over_L_elapsed": c["platform"]["elapsed"] / lo["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: record_ends(r) for lab, r in runs.items()},
           "primary": primary, "secondary": secondary,
           "definitions": {**DEFINITIONS, "ratio": "C/L", "difference": "C - L", "abs_shift": "|C/L - 1|"},
           "prediction": "fixed clock, scored separately: |C/L - 1| < 0.10 with C, L > 0 for D and for qe; "
                         "non-positive L mean INCONCLUSIVE",
           "caveat": "platform comparison of one draw (A100 80GB vs A100 40GB): no pooling, no intervals, no "
                     "qualification of 512/512; work and source are not integrated"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--control-only", action="store_true", help="check C alone, findings/t196_control.json")
    a = ap.parse_args(argv)
    try:
        out = control_report(a.root)[0] if a.control_only else score(a.root)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t196_control.json" if a.control_only else "t196_score.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    if a.control_only:
        print(TEST, "control", out["start"]["identity_vs_t190"], {k: out["primary"]["means"][k]["total"]
                                                                  for k in ("D", "qe")},
              f"wall {out['cost']['wall_seconds']:.0f} s, elapsed {out['cost']['elapsed']:.0f} s", flush=True)
    else:
        print(TEST, {k: (v["abs_shift"], v["verdict"]) for k, v in out["primary"]["forecasts"].items()},
              f"wall C/L {out['cost']['C_over_L_wall']:.3f}, elapsed C/L {out['cost']['C_over_L_elapsed']:.3f}",
              flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
