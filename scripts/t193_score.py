"""T-193: offline score of the Colab A100 platform repeat of T-191 512/256 against the local run (numpy only, no runs).

Design: notes/marker_qualification.md, "T-193 · Colab A100 platform repeat".  One seed per call (--seed 1 or 2).
L = local T-191 512/256 (logs/t191/seed<s>_i512_e256), loaded with every T-191 gate (t191_score.reference/load_run)
and matched to its saved score: findings/t191_seed1.json (interim) for seed 1, findings/t191_score.json (final) for
seed 2.  C = the Colab repeat in logs/t193/seed<s> (written by scripts/t193_bridge.py through scripts/t191_counts.py).

Checks on C (any failure: exit 2, nothing written).
  run.json: test T-191, combo seed<s>_i512_e256, complete, dt, 87,000 steps, cadence 87, 1001 samples, seed, 512/256;
     config equal to L's key by key (int and float of equal value accepted, bool exact); config_changes as T-191;
     config_check exactly {identical: true, reference: "T-191 seed<s> local"}; every call on cuda; calls = devices;
     wall time finite and positive; series and diagnostics hashes differ from L's files (not a copy).
  matched_start: passed, this seed and count, recipe T-167, device cuda, experiment T-193, no t169_relative;
     cpu_relative and gpu_vs_local (phi, db, e) each in [0, 1e-5); field archive start/initial-<sha>.npz present.
     hash_checks has exactly the t193_donor.hashes keys, all booleans; the quantised ones (weights, ions and the
     electron and ring arrays) must be true; raw ions_sha256 and electrons_sha256 may be false.  Where a raw check
     is claimed true the recorded hash must equal L's (ions: ion weights too); where false it must differ.
  state.json complete with the same start record.  series.npz and diagnostics.npz as T-191 (sc.check_series,
     t191.load_diagnostics, band and anchor closure t191.check_bands).
  platform.json: test T-193, elapsed finite and positive (not below run.json wall time for a single call),
     versions with gpu naming an A100, sources equal to run.json sources.  The lhd_box2d.py and t191_diag.py source
     hashes equal L's.

Comparison, both clocks as T-191/T-192: fixed steps 488 x 87 .. 767 x 87 (280 samples) and each run's own peak +
[30, 130] (first 8 x floor(n/8) samples, mean of 8 block means).  D, qe, qi, ge, qe - ge with electric and magnetic
parts; L, C, C - L, C/L and |C/L - 1|.  Particle, anchor and storage moments and signed |m_y| band means with C - L;
development flags; whether the series and diagnostics arrays are bitwise equal.

Forecasts for this seed, strict: D_shift_lt_10pct and qe_shift_lt_10pct (|C/L - 1| < 0.10 on the fixed clock; a
non-positive L mean is INCONCLUSIVE) and elapsed_lt_5801 (platform elapsed < 5,801 s; for a resumed run, calls > 1,
elapsed covers the last call only, so a value below the limit is INCONCLUSIVE).  Cost ratios to the local wall time
are descriptive.  A platform repeat is not an independent draw and measures no count sensitivity; no pooling.

Output findings/t193_seed<s>.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-193 score" --expect-seconds 60 -- scripts/t193_score.py --seed 1
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

import t175_start as donor
import t191_score as t191
import t192_score as t192

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
TEST = "T-193"
SEEDS = t191.SEEDS
IONS, ELECTRONS = t191.IONS, t191.ELECTRONS
RAW = ("ions_sha256", "electrons_sha256")
HASH_KEYS = (*RAW, "weights", "ions", *donor.ELECTRON)          # t193_donor.hashes
FIELD_LIMIT = sc.FIELD_LIMIT                                    # 1e-5
SHIFT_LIMIT, ELAPSED_LIMIT = 0.10, 5801.0
SOURCES = ("lhd_box2d.py", "t191_diag.py")
SAVED = {1: ("t191_seed1.json", True), 2: ("t191_score.json", False)}


# ------------------------------------------------------------------------------------------------- inputs

def saved_local(root, seed):
    name, interim = SAVED[seed]
    p = root / "findings" / name
    obj = sc.read_json(p, f"T-191 {name}")
    if (obj.get("test") != "T-191" or obj.get("seed1_only") is not interim or not isinstance(obj.get("seeds"), dict)
            or f"seed{seed}" not in obj["seeds"]):
        raise Invalid(f"findings/{name} is not the saved T-191 score for seed {seed}")
    return obj, {"path": f"findings/{name}", "sha256": sc.sha_bytes(p.read_bytes())}


def same_value(a, b):
    """Equal values; int and float of equal value agree, bool only with bool."""
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return float(a) == float(b)
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(same_value(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same_value(x, y) for x, y in zip(a, b))
    return type(a) is type(b) and a == b


def source_hash(sources, name, what):
    hits = [v for k, v in sources.items() if re.split(r"[\\/]", k)[-1] == name]
    if len(hits) != 1 or not isinstance(hits[0], str) or not sc.HEX64.match(hits[0]):
        raise Invalid(f"{what}: expected one SHA-256 source entry for {name}, found {len(hits)}")
    return hits[0]


def check_rel(ms, key):
    rel = ms.get(key)
    if (not isinstance(rel, dict) or set(rel) != {"phi", "db", "e"}
            or not all(type(v) in (int, float) and math.isfinite(v) and 0 <= v < FIELD_LIMIT for v in rel.values())):
        raise Invalid(f"C matched_start {key} missing or not below {FIELD_LIMIT}: {rel!r}")
    return rel


def check_start(ms, seed, local, start_dir):
    """The Colab start record against the local one: strict where claimed, quantised otherwise."""
    if not isinstance(ms, dict):
        raise Invalid("C matched_start missing")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", ELECTRONS),
                 ("recipe", "T-167"), ("experiment", TEST)):
        if not sc.t172._same(ms.get(k), v):
            raise Invalid(f"C matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    if not str(ms.get("device", "")).startswith("cuda"):
        raise Invalid(f"C matched_start device {ms.get('device')!r} is not cuda")
    if "t169_relative" in ms:
        raise Invalid("C matched_start keeps t169_relative; expected gpu_vs_local")
    t191.hex64(ms, ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256"), "C matched_start")
    rel = {k: check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_local")}
    hc = ms.get("hash_checks")
    if not isinstance(hc, dict) or set(hc) != set(HASH_KEYS) or not all(type(v) is bool for v in hc.values()):
        raise Invalid(f"C hash_checks keys or values malformed: {hc!r}")
    failed = sorted(k for k in HASH_KEYS if k not in RAW and not hc[k])
    if failed:
        raise Invalid(f"C start differs from local beyond quantisation: {failed}")
    same = {k: ms[k] == local[k] for k in ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256")}
    for k in RAW:
        if hc[k] != same[k]:
            raise Invalid(f"C hash_checks {k} = {hc[k]} but recorded hashes {'agree' if same[k] else 'differ'}")
    if same["ions_sha256"] and not same["weights_sha256"]:
        raise Invalid("C ions equal local but ion weights differ")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"C initial field archive {p.name} missing or altered")
    return {"identity": "bitwise" if all(hc[k] for k in RAW) else "quantised", "hash_checks": hc,
            "recorded_equal_to_local": same, **rel}


def local_meta(root, run):
    meta = sc.read_json(root / "logs" / "t191" / run["combo"] / "run.json", f"L {run['combo']}")
    if meta.get("series_sha256") != run["series_sha256"] or not isinstance(meta.get("sources"), dict):
        raise Invalid(f"L {run['combo']}: run.json changed while reading or has no sources")
    return meta


def load_remote(root, seed, low, lmeta):
    combo = f"seed{seed}_i{IONS}_e{ELECTRONS}"
    d = root / "logs" / "t193" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", f"C {d.name} run.json")
    state = sc.read_json(d / "state.json", f"C {d.name} state.json")
    plat = sc.read_json(d / "platform.json", f"C {d.name} platform.json")
    try:
        for k, v in (("test", "T-191"), ("combo", combo), ("complete", True), ("n_steps", sc.N_END),
                     ("diag_every", sc.CADENCE), ("n_samples", sc.N_SAMPLES), ("seed", seed), ("ion_ppc", IONS),
                     ("electron_ppc", ELECTRONS)):
            if not sc.t172._same(meta.get(k), v):
                raise Invalid(f"C: {k} = {meta.get(k)!r}, expected {v!r}")
        dt = meta.get("dt")
        if (not isinstance(dt, float) or not math.isclose(dt, sc.DT, rel_tol=1e-12, abs_tol=0)
                or not sc.t172._same(dt, lmeta["dt"])):
            raise Invalid(f"C: dt {dt!r} differs from local {lmeta['dt']!r}")
        cfg = meta.get("config")
        if not same_value(cfg, lmeta["config"]):
            diff = sorted(k for k in set(cfg or {}) | set(lmeta["config"])
                          if not same_value((cfg or {}).get(k), lmeta["config"].get(k)))
            raise Invalid(f"C: config differs from local in {diff}")
        ch = meta.get("config_changes")
        if (not isinstance(ch, dict) or set(ch) != set(sc.CONFIG_CHANGES)
                or not all(same_value(ch[k], cfg[k]) for k in sc.CONFIG_CHANGES)):
            raise Invalid("C: config_changes inconsistent")
        want = {"identical": True, "reference": f"T-191 seed{seed} local"}
        if meta.get("config_check") != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"C: config_check {meta.get('config_check')!r}, expected {want!r}")
        devs, wall, calls = meta.get("devices"), meta.get("wall_seconds"), meta.get("calls")
        if (not isinstance(devs, list) or not devs or not all(str(x).startswith("cuda") for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"C: devices {devs!r} not all cuda or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"C: wall_seconds {wall!r}")
        start = check_start(meta.get("matched_start"), seed, low["matched_start"], d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("C: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta.get(k), str) or meta[k] == low[k]:
                raise Invalid(f"C: {k} missing or equal to the local file (a copy, not a repeat)")
        src = meta.get("sources")
        if not isinstance(src, dict) or not src or plat.get("sources") != src:
            raise Invalid("C: platform.json sources differ from run.json sources")
        hashes = {n: source_hash(src, n, "C sources") for n in SOURCES}
        for n, h in hashes.items():
            if h != source_hash(lmeta["sources"], n, "L sources"):
                raise Invalid(f"C: {n} source hash differs from local")
        el, ver = plat.get("elapsed"), plat.get("versions")
        if plat.get("test") != TEST:
            raise Invalid(f"C: platform.json test {plat.get('test')!r}")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"C: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        if (not isinstance(ver, dict) or not isinstance(ver.get("gpu"), str) or "A100" not in ver["gpu"]
                or not all(isinstance(ver.get(k), str) and ver[k] for k in ("python", "numpy", "scipy", "warp"))):
            raise Invalid(f"C: platform versions {ver!r} incomplete or not an A100")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"C: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"C: series keys missing {missing}")
    g = sc.check_series(z, dt, "C")
    diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "C")
    return {"combo": combo, "g": g, "steps": sc.STEPS, "diag": diag, "band_checks": t191.check_bands(g, diag, "C"),
            "series_sha256": meta["series_sha256"], "diagnostics_sha256": meta["diagnostics_sha256"],
            "config_check": meta["config_check"], "matched_start": meta["matched_start"], "start": start,
            "sources": hashes, "platform": {"elapsed": float(el), "versions": ver},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def compare(ml, mc):
    out = {}
    for q in ml:
        out[q] = {}
        for c in ml[q]:
            lo, co = ml[q][c], mc[q][c]
            r = co / lo if lo != 0 else None
            out[q][c] = {"L": lo, "C": co, "C_minus_L": co - lo, "C_over_L": r,
                         "abs_shift": None if r is None else abs(r - 1)}
    return out


def forecasts(fixed, elapsed, calls):
    out = {}
    for name, q in (("D_shift_lt_10pct", "D"), ("qe_shift_lt_10pct", "qe")):
        lo, co = fixed[q]["total"]["L"], fixed[q]["total"]["C"]
        shift = abs(co / lo - 1) if lo > 0 else None
        out[name] = {"text": f"|C/L - 1| < {SHIFT_LIMIT:g} for {q} on the fixed clock", "L": lo, "C": co,
                     "abs_shift": shift,
                     "verdict": "INCONCLUSIVE" if shift is None else ("HIT" if shift < SHIFT_LIMIT else "MISS")}
    v = "MISS" if elapsed >= ELAPSED_LIMIT else ("HIT" if calls == 1 else "INCONCLUSIVE")
    out["elapsed_lt_5801"] = {"text": f"platform elapsed < {ELAPSED_LIMIT:g} s (driver entry to completed output)",
                              "elapsed": elapsed, "calls": calls, "verdict": v}
    return out


def diagnostics(z, idx):
    d = {lab: t191.diag_summary(z[lab], idx[lab]) for lab in ("L", "C")}
    d["C_minus_L"] = {k: {s: d["C"][k][s] - d["L"][k][s] for s in ("first", "last", "mean")} for k in t191.REPORTED}
    d["C_minus_L"]["bands_mean"] = {k: [c - lo for c, lo in zip(d["C"]["bands_mean"][k], d["L"]["bands_mean"][k])]
                                    for k in t191.BANDS}
    return d


def score(root, seed):
    root = Path(root)
    saved, saved_info = saved_local(root, seed)
    ref = t191.reference(root, seed)
    low = t191.load_run(root, seed, ref)
    runs = {"L": low, "C": load_remote(root, seed, low, local_meta(root, low))}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    m, idx, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        m[lab] = comp.cell_means(arrays[lab], idx[lab], lab)[0]
        comp.check_against(m[lab], means, lab, "fixed clock")
    fixed = compare(m["L"], m["C"])
    c = runs["C"]
    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
               "comparison": fixed, "context": ctx,
               "diagnostics": diagnostics({k: r["diag"] for k, r in runs.items()}, idx),
               "forecasts": forecasts(fixed, c["platform"]["elapsed"], c["cost"]["calls"])}

    devs = {lab: sc.development(r) for lab, r in runs.items()}
    posts = {lab: sc.post_stats(r["g"], devs[lab]["t_peak"] + sc.POST[0], devs[lab]["t_peak"] + sc.POST[1])
             for lab, r in runs.items()}
    secondary = {"clock": "development", "what": "own peak + [30, 130], first 8 x floor(n/8) samples, mean of 8 "
                                                 "block means", "development": devs,
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in devs.items()}}
    sm = None
    if any(p is None for p in posts.values()):
        secondary["comparison"] = None
        secondary["reason"] = "post window not covered: " + ", ".join(k for k, p in posts.items() if p is None)
    else:
        sm, used, pi = {}, {}, {}
        for lab in runs:
            pi[lab] = comp.post_index(arrays[lab]["t"], posts[lab]["window"], lab)
            sm[lab] = comp.cell_means(arrays[lab], pi[lab], lab, comp.block_avg)[0]
            comp.check_against(sm[lab], posts[lab], lab, "development clock")
            used[lab] = {"window": posts[lab]["window"], "n_samples_used": int(len(pi[lab]))}
        secondary.update(windows=used, comparison=compare(sm["L"], sm["C"]),
                         diagnostics=diagnostics({k: r["diag"] for k, r in runs.items()}, pi))
    low_check = t192.recheck_low(seed, low, m["L"], None if sm is None else sm["L"], devs["L"], saved)

    wl = low["cost"]["wall_seconds"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "design": "notes/marker_qualification.md, T-193 Colab A100 platform repeat",
           "inputs": {"local_saved_score": saved_info, "local": f"logs/t191/{low['combo']}",
                      "colab": f"logs/t193/seed{seed}"},
           "labels": {"L": "local 512/256 T-191 (RTX 4060 Ti)", "C": "Colab A100 repeat, same sources and config"},
           "start": c["start"], "sources": c["sources"], "platform": c["platform"],
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "L_vs_saved_t191": low_check,
           "bitwise_equal": {"series": all(np.array_equal(arrays["L"][k], arrays["C"][k]) for k in comp.KEYS),
                             "diagnostics": all(np.array_equal(low["diag"][k], c["diag"][k]) for k in low["diag"])},
           "cost": {"L": low["cost"], "C": c["cost"], "C_elapsed": c["platform"]["elapsed"],
                    "C_elapsed_over_L_wall": c["platform"]["elapsed"] / wl,
                    "C_wall_over_L_wall": c["cost"]["wall_seconds"] / wl,
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "primary": primary, "secondary": secondary,
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge", "ratio": "C/L", "abs_shift": "|C/L - 1|",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor, storage (ion kinetic energy)"},
           "prediction": "this seed: |C/L - 1| < 0.10 for D and for qe on the fixed clock, and platform elapsed < "
                         "5801 s, strict, scored separately",
           "caveat": "platform repeat of one draw: not an independent seed, no count sensitivity, no pooling, no "
                     "qualification; GPU reductions can differ between devices; work and source are not integrated"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed", type=int, choices=SEEDS, default=1)
    a = ap.parse_args(argv)
    try:
        out = score(a.root, a.seed)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / f"t193_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f = out["primary"]["forecasts"]
    print(TEST, f"seed{a.seed}", out["start"]["identity"],
          {k: (v.get("abs_shift", v.get("elapsed")), v["verdict"]) for k, v in f.items()},
          f"elapsed/local wall {out['cost']['C_elapsed_over_L_wall']:.3f}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
