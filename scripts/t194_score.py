"""T-194: offline score of A100 512/512 against A100 512/256 of the same seed (numpy only, no runs).

One seed per call (--seed 1 or 2), both runs on the same Colab A100.  No local run enters the comparison.
L = the T-193 repeat logs/t193/seed<s> (512/256).  It is revalidated in full by t193_score.score (which itself
reloads the local T-191 run and the saved T-191 score) and that fresh score must agree with the saved
findings/t193_seed<s>.json everywhere (numbers to 1e-12 relative).  H = logs/t194/seed<s> (512/512).

Checks on H (any failure: exit 2, nothing written).
  run.json: the same top-level keys as L; test as L, combo seed<s>_i512_e512, complete, n_steps, diag_every,
     n_samples and dt exactly L's; seed, 512 ions, 512 electrons.  config equal to L's key by key with exact type
     and value except n_ele (int, 512 per cell); config_changes as L's except n_ele; config_check exactly
     {identical: true, reference: "T-193 seed<s> A100"}; every call on L's start device; calls = devices; wall
     time finite and positive; series and diagnostics hashes differ from L and from the local T-191 run.
  matched_start: L's keys with gpu_vs_local replaced by gpu_vs_low; passed, seed, 512/512, recipe T-167, device
     as L, experiment T-194.  Ion array and ion weight hashes equal A100 L's; electron hash differs from L's.
     cpu_relative and gpu_vs_low each in [0, 1e-5).  hash_checks against local T-190 seed<s>|m512: the t193_donor
     keys, booleans, quantised ones all true; each raw check true exactly when the recorded hash equals
     findings/t190_donors.json settings seed<s>|m512 (ions: weights too).  Field archive present with its digest.
  state.json complete with the same start record; series and diagnostics as T-191 (shapes, 1001 samples, band
     and anchor sums).  platform.json: L's keys, test T-194, versions equal to L's (same A100 and stack),
     sources equal to run.json sources, lhd_box2d.py and t191_diag.py hashes equal L's, elapsed as T-193.

Comparison as T-192, labels L and H: fixed clock steps 488 x 87 .. 767 x 87 (280 samples, primary) and each run's
own development peak + [30, 130] (secondary); D, qe, qi, ge, qe - ge with electric and magnetic parts; particle,
anchor and storage moments, signed |m_y| band means; H - L and H/L; wall and VM elapsed costs.

Forecasts for this seed, fixed clock, strict, as T-192: D_ratio_gt_1 (H/L > 1 for D) and qe_ratio_gt_110 (H/L > 1.10
for qe); non-positive L mean INCONCLUSIVE.  Screening data on one platform: no pooling, no comparison of species
counts across machines.

Output findings/t194_seed<s>.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-194 score" --expect-seconds 90 -- scripts/t194_score.py --seed 1
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import t191_score as t191
import t192_score as t192
import t193_score as t193

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
TEST = "T-194"
SEEDS = t191.SEEDS
IONS, LOW, HIGH = t191.IONS, t192.LOW, t192.HIGH
RAW, HASH_KEYS, SOURCES = t193.RAW, t193.HASH_KEYS, t193.SOURCES


def exact(a, b):
    return type(a) is type(b) and a == b


def agree(a, b, path=""):
    """Paths where a fresh score differs from the saved one; numbers within comp.TOL relative."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return [path or "/"]
        return [p for k in a for p in agree(a[k], b[k], f"{path}/{k}")]
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [path]
        return [p for i, (x, y) in enumerate(zip(a, b)) for p in agree(x, y, f"{path}/{i}")]
    num = [isinstance(v, (int, float)) and not isinstance(v, bool) for v in (a, b)]
    if all(num):
        return [] if a == b or comp.close(a, b) else [path]
    return [] if exact(a, b) else [path]


# ------------------------------------------------------------------------------------------------- inputs

def load_low(root, seed):
    """A100 512/256 = T-193 seed<s>: fresh T-193 score equal to the saved one, then its run record."""
    p = root / "findings" / f"t193_seed{seed}.json"
    saved = sc.read_json(p, f"T-193 seed {seed}")
    if saved.get("test") != "T-193" or not exact(saved.get("seed"), seed):
        raise Invalid(f"findings/t193_seed{seed}.json is not the saved T-193 score for seed {seed}")
    info = {"path": f"findings/t193_seed{seed}.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t193.score(root, seed), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-193 seed {seed} re-score differs from the saved file at {bad[:5]}")
    ref = t191.reference(root, seed)
    local = t191.load_run(root, seed, ref)
    low = t193.load_remote(root, seed, local, t193.local_meta(root, local))
    d = root / "logs" / "t193" / f"seed{seed}"
    lmeta = sc.read_json(d / "run.json", "L run.json")
    lplat = sc.read_json(d / "platform.json", "L platform.json")
    if (lmeta.get("series_sha256") != low["series_sha256"] or lmeta["series_sha256"] != saved["runs"]["C"]["series_sha256"]
            or lplat.get("versions") != low["platform"]["versions"]):
        raise Invalid("L: T-193 files changed while reading")
    return ref, local, low, lmeta, lplat, info


def check_start(ms, seed, ref, lms, start_dir):
    if not isinstance(ms, dict):
        raise Invalid("H matched_start missing")
    want = (set(lms) - {"gpu_vs_local"}) | {"gpu_vs_low"}
    if set(ms) != want:
        raise Invalid(f"H matched_start keys differ from L's: {sorted(set(ms) ^ want)}")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH), ("recipe", "T-167"),
                 ("experiment", TEST), ("device", lms["device"])):
        if not sc.t172._same(ms.get(k), v):
            raise Invalid(f"H matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    t191.hex64(ms, ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256"), "H matched_start")
    for k in ("ions_sha256", "weights_sha256"):
        if ms[k] != lms[k]:
            raise Invalid(f"H {k} differs from A100 L")
    if ms["electrons_sha256"] == lms["electrons_sha256"]:
        raise Invalid("H electrons equal A100 L's")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_low")}
    hc = ms.get("hash_checks")
    if not isinstance(hc, dict) or set(hc) != set(HASH_KEYS) or not all(type(v) is bool for v in hc.values()):
        raise Invalid(f"H hash_checks keys or values malformed: {hc!r}")
    failed = sorted(k for k in HASH_KEYS if k not in RAW and not hc[k])
    if failed:
        raise Invalid(f"H start differs from local T-190 beyond quantisation: {failed}")
    donor = ref["donor"]
    t191.hex64(donor, ("ions_sha256", "weights_sha256", "electrons_sha256"), f"T-190 seed{seed}|m512")
    same = {k: ms[k] == donor[k] for k in ("ions_sha256", "electrons_sha256", "weights_sha256")}
    for k in RAW:
        if hc[k] != same[k]:
            raise Invalid(f"H hash_checks {k} = {hc[k]} but recorded hash {'equals' if same[k] else 'differs from'} T-190")
    if same["ions_sha256"] and not same["weights_sha256"]:
        raise Invalid("H ions equal T-190 but ion weights differ")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"H initial field archive {p.name} missing or altered")
    return {"identity_vs_t190": "bitwise" if all(hc[k] for k in RAW) else "quantised", "hash_checks": hc,
            "recorded_equal_to_t190": same, "start_archive_equal_to_L": ms["arrays_sha256"] == lms["arrays_sha256"],
            **rel}


def load_high(root, seed, ref, low, lmeta, lplat, local):
    combo = f"seed{seed}_i{IONS}_e{HIGH}"
    d = root / "logs" / "t194" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", "H run.json")
    state = sc.read_json(d / "state.json", "H state.json")
    plat = sc.read_json(d / "platform.json", "H platform.json")
    lms = low["matched_start"]
    try:
        for what, a, b in (("run.json", meta, lmeta), ("platform.json", plat, lplat)):
            if set(a) != set(b):
                raise Invalid(f"H {what} keys differ from L's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", lmeta["test"]), ("combo", combo), ("complete", True), ("n_steps", lmeta["n_steps"]),
                     ("diag_every", lmeta["diag_every"]), ("n_samples", lmeta["n_samples"]), ("seed", seed),
                     ("ion_ppc", IONS), ("electron_ppc", HIGH), ("dt", lmeta["dt"])):
            if not exact(meta[k], v):
                raise Invalid(f"H: {k} = {meta[k]!r}, expected {v!r}")
        cfg, lcfg = meta["config"], lmeta["config"]
        diff = sorted(k for k in set(cfg) | set(lcfg) if k not in cfg or k not in lcfg or not exact(cfg[k], lcfg[k]))
        if diff != ["n_ele"] or not exact(cfg["n_ele"], HIGH * sc.CELLS):
            raise Invalid(f"H: config differs from L in {diff} (expected only n_ele = {HIGH * sc.CELLS})")
        ch, lch = meta["config_changes"], lmeta["config_changes"]
        if (set(ch) != set(lch) or not exact(ch["n_ele"], cfg["n_ele"])
                or not all(exact(ch[k], lch[k]) for k in lch if k != "n_ele")):
            raise Invalid("H: config_changes differ from L's other than n_ele")
        want = {"identical": True, "reference": f"T-193 seed{seed} A100"}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"H: config_check {meta['config_check']!r}, expected {want!r}")
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == lms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"H: devices {devs!r} not all {lms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"H: wall_seconds {wall!r}")
        start = check_start(meta["matched_start"], seed, ref, lms, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("H: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] in (low[k], local[k]):
                raise Invalid(f"H: {k} missing or equal to an existing 512/256 record")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("H: platform.json sources differ from run.json sources")
        hashes = {n: t193.source_hash(src, n, "H sources") for n in SOURCES}
        if hashes != low["sources"]:
            raise Invalid("H: solver or recorder source hash differs from L")
        el = plat["elapsed"]
        if plat["test"] != TEST:
            raise Invalid(f"H: platform.json test {plat['test']!r}")
        if plat["versions"] != lplat["versions"]:
            raise Invalid("H: platform versions differ from L (not the same A100 and stack)")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"H: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"H: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"H: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "H")
    diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "H")
    return {"combo": combo, "g": g, "steps": sc.STEPS, "diag": diag, "band_checks": t191.check_bands(g, diag, "H"),
            "series_sha256": meta["series_sha256"], "diagnostics_sha256": meta["diagnostics_sha256"],
            "config_check": meta["config_check"], "matched_start": meta["matched_start"], "start": start,
            "sources": hashes, "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def score(root, seed):
    root = Path(root)
    ref, local, low, lmeta, lplat, saved_info = load_low(root, seed)
    runs = {"L": low, "H": load_high(root, seed, ref, low, lmeta, lplat, local)}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    m, idx, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        m[lab] = comp.cell_means(arrays[lab], idx[lab], lab)[0]
        comp.check_against(m[lab], means, lab, "fixed clock")
    fixed = t192.compare(m["L"], m["H"])
    diag = {k: r["diag"] for k, r in runs.items()}
    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
               "comparison": fixed, "context": ctx, "diagnostics": t192.diagnostics(diag, idx),
               "forecasts": t192.forecasts(fixed)}

    devs = {lab: sc.development(r) for lab, r in runs.items()}
    posts = {lab: sc.post_stats(r["g"], devs[lab]["t_peak"] + sc.POST[0], devs[lab]["t_peak"] + sc.POST[1])
             for lab, r in runs.items()}
    secondary = {"clock": "development", "what": "own peak + [30, 130], first 8 x floor(n/8) samples, mean of 8 "
                                                 "block means", "development": devs,
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in devs.items()}}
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
        secondary.update(windows=used, comparison=t192.compare(sm["L"], sm["H"]),
                         diagnostics=t192.diagnostics(diag, pi))

    lo, hi = runs["L"], runs["H"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "inputs": {"t193_saved_score": saved_info, "low": f"logs/t193/seed{seed}", "high": f"logs/t194/seed{seed}",
                      "electron_reference": f"findings/t190_donors.json settings seed{seed}|m512"},
           "labels": {"L": "A100 512/256 (T-193 repeat)", "H": "A100 512/512, same VM, sources and stack"},
           "config_differs_L_vs_H_in": ["n_ele"], "start": hi["start"], "sources": hi["sources"],
           "platform": {"L": lo["platform"], "H": hi["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"L": lo["cost"], "H": hi["cost"],
                    "H_over_L_wall": hi["cost"]["wall_seconds"] / lo["cost"]["wall_seconds"],
                    "L_elapsed": lo["platform"]["elapsed"], "H_elapsed": hi["platform"]["elapsed"],
                    "H_over_L_elapsed": hi["platform"]["elapsed"] / lo["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "primary": primary, "secondary": secondary,
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge", "ratio": "H/L", "difference": "H - L",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor, storage (ion kinetic energy)"},
           "prediction": "this seed, fixed clock: D_ratio_gt_1 (H/L > 1 for D) and qe_ratio_gt_110 (H/L > 1.10 for "
                         "qe), strict, scored separately; non-positive L mean INCONCLUSIVE",
           "caveat": "screening data on one A100: one draw, no pooling, no intervals, no qualification of 512/512; no "
                     "species-count comparison across machines; work and source are not integrated"}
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
    dst = a.root / "findings" / f"t194_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    print(TEST, f"seed{a.seed}", out["start"]["identity_vs_t190"],
          {k: (v["ratio"], v["verdict"]) for k, v in out["primary"]["forecasts"].items()},
          f"wall H/L {out['cost']['H_over_L_wall']:.3f}, elapsed H/L {out['cost']['H_over_L_elapsed']:.3f}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
