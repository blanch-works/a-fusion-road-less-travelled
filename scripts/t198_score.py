"""T-198: offline score of the eta_e = 0.5 A100 512/512 run against the T-194 A100 512/512 draw of the same seed (numpy only, no runs).

One seed per call (--seed 1 or 2, required).  H = the T-194 high-count run logs/t194/seed<s> (A100 512/512).  It is
revalidated in full by t194_score.score (which itself re-scores T-193 and T-191) and that fresh score must agree
with the saved findings/t194_seed<s>.json everywhere (numbers to 1e-12 relative); H is then reloaded through the
T-194 gates.  W = logs/t198/seed<s>: the same scripts/t191_counts.py output with eta_e = 0.5, eta_i = 0.

Checks on W (any failure: exit 2, nothing written).
  run.json: H's top-level keys; test as H (T-191), combo as H, complete, n_steps, diag_every, n_samples and dt
     exactly H's; seed, 512 ions, 512 electrons.  config equal to H's key by key with exact type and value except
     eta_e (float 0.5); eta_i float 0.0.  config_changes as H's (eta_e / eta_i may be added, each equal to config);
     config_check exactly {identical: true, reference: "T-194 seed<s> A100"}; every call on H's start device;
     calls = devices; wall time finite and positive; series and diagnostics hashes differ from H, the A100
     512/256 run and the local T-191 run.
  matched_start: exactly passed, seed, ion_ppc, electron_ppc, device, recipe, ions/electrons/weights/arrays_sha256,
     experiment, gpu_vs_flat, cpu_relative, reference_ions_sha256, control_sha256, xi_max_error.  passed, seed,
     512/512, device as H, recipe T-167, experiment T-198.  Only the ion array changes (row 5, the initial_xi vy
     orbit shift from pressure balance kappa_b): ion hash differs from H's, reference_ions_sha256 equals H's ion
     hash, electron and ion weight hashes equal H's, control_sha256 equals H's arrays_sha256, xi_max_error in
     [0, 1e-12).  gpu_vs_flat and cpu_relative {phi, db, e} each in [0, 1e-5).  Field archive present with its
     digest.
  state.json complete with the same start record; series and diagnostics as T-191 (shapes, 1001 samples, band and
     anchor closures).  platform.json: H's keys, test T-198, versions equal to H's (same A100 and stack), sources
     equal to run.json sources, lhd_box2d.py and t191_diag.py hashes equal H's, elapsed as T-194.

Comparison as T-194, labels H and W: fixed clock steps 488 x 87 .. 767 x 87 (280 samples, primary) and each run's
own development peak + [30, 130] (secondary; reported even when a development flag fails, the fixed score stands);
D, qe, qi, ge, qe - ge, raw totals with signed electric and magnetic parts; particle, anchor and storage moments,
signed |m_y| band means; W - H and W/H; wall and VM elapsed costs.

Forecasts for this seed, fixed clock only, strict, scored separately, no pooling:
  qe_rise_gt_20pct: W/H > 1.20 for qe; non-positive H qe INCONCLUSIVE.
  reduced_rise_gt_010_qe: (qe - ge)_W - (qe - ge)_H > 0.1 |qe_H|; zero H qe INCONCLUSIVE.
Flux moments in a periodic box: no net heating or confinement claim.

Output findings/t198_seed<s>.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-198 score" --expect-seconds 150 -- scripts/t198_score.py --seed 1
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
TEST = "T-198"
SEEDS = t191.SEEDS
IONS, HIGH = t191.IONS, t194.HIGH
SOURCES = t193.SOURCES
ETA_E, ETA_I = 0.5, 0.0
XI_LIMIT = 1e-12
START_KEYS = ("passed", "seed", "ion_ppc", "electron_ppc", "device", "recipe", "ions_sha256", "electrons_sha256",
              "weights_sha256", "arrays_sha256", "experiment", "gpu_vs_flat", "cpu_relative",
              "reference_ions_sha256", "control_sha256", "xi_max_error")
HASHES = ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256", "reference_ions_sha256",
          "control_sha256")
QE_RISE, REDUCED_RISE = 1.20, 0.1
exact, agree = t194.exact, t194.agree


# ------------------------------------------------------------------------------------------------- inputs

def load_control(root, seed):
    """H = T-194 seed<s>: fresh T-194 score equal to the saved one, then the H run through the T-194 gates."""
    p = root / "findings" / f"t194_seed{seed}.json"
    saved = sc.read_json(p, f"T-194 seed {seed}")
    if saved.get("test") != "T-194" or not exact(saved.get("seed"), seed):
        raise Invalid(f"findings/t194_seed{seed}.json is not the saved T-194 score for seed {seed}")
    info = {"path": f"findings/t194_seed{seed}.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t194.score(root, seed), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-194 seed {seed} re-score differs from the saved file at {bad[:5]}")
    ref, local, low, lmeta, lplat, _ = t194.load_low(root, seed)
    hi = t194.load_high(root, seed, ref, low, lmeta, lplat, local)
    d = root / "logs" / "t194" / f"seed{seed}"
    hmeta = sc.read_json(d / "run.json", "H run.json")
    hplat = sc.read_json(d / "platform.json", "H platform.json")
    try:
        same = (hmeta.get("series_sha256") == hi["series_sha256"] == saved["runs"]["H"]["series_sha256"]
                and hmeta.get("diagnostics_sha256") == hi["diagnostics_sha256"]
                and hplat.get("versions") == hi["platform"]["versions"])
    except (KeyError, TypeError) as e:
        raise Invalid(f"findings/t194_seed{seed}.json incomplete: {e}") from e
    if not same:
        raise Invalid("H: T-194 files changed while reading")
    others = {low["series_sha256"], local["series_sha256"], low["diagnostics_sha256"], local["diagnostics_sha256"]}
    return hi, hmeta, hplat, info, others


def check_start(ms, seed, hms, start_dir):
    if not isinstance(ms, dict):
        raise Invalid("W matched_start missing")
    if set(ms) != set(START_KEYS):
        raise Invalid(f"W matched_start keys differ from the T-198 record: {sorted(set(ms) ^ set(START_KEYS))}")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH), ("recipe", "T-167"),
                 ("experiment", TEST), ("device", hms["device"])):
        if not sc.t172._same(ms[k], v):
            raise Invalid(f"W matched_start {k} = {ms[k]!r}, expected {v!r}")
    t191.hex64(ms, HASHES, "W matched_start")
    if ms["ions_sha256"] == hms["ions_sha256"]:
        raise Invalid("W ions equal H's: the initial_xi orbit shift is not in the start")
    for k, hk in (("reference_ions_sha256", "ions_sha256"), ("electrons_sha256", "electrons_sha256"),
                  ("weights_sha256", "weights_sha256"), ("control_sha256", "arrays_sha256")):
        if ms[k] != hms[hk]:
            raise Invalid(f"W {k} differs from H {hk}")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"W xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_flat")}
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"W initial field archive {p.name} missing or altered")
    return {"changed": ["ions"], "ions_differ_from_H": True, "reference_ions_equal_H": True,
            "electrons_equal_H": True, "weights_equal_H": True, "control_equal_H_arrays": True,
            "start_archive_equal_to_H": ms["arrays_sha256"] == hms["arrays_sha256"], "xi_max_error": xi, **rel}


def load_treatment(root, seed, hi, hmeta, hplat, others):
    d = root / "logs" / "t198" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", "W run.json")
    state = sc.read_json(d / "state.json", "W state.json")
    plat = sc.read_json(d / "platform.json", "W platform.json")
    hms = hi["matched_start"]
    try:
        for what, a, b in (("run.json", meta, hmeta), ("platform.json", plat, hplat)):
            if set(a) != set(b):
                raise Invalid(f"W {what} keys differ from H's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", hmeta["test"]), ("combo", hmeta["combo"]), ("complete", True),
                     ("n_steps", hmeta["n_steps"]), ("diag_every", hmeta["diag_every"]),
                     ("n_samples", hmeta["n_samples"]), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH),
                     ("dt", hmeta["dt"])):
            if not exact(meta[k], v):
                raise Invalid(f"W: {k} = {meta[k]!r}, expected {v!r}")
        cfg, hcfg = meta["config"], hmeta["config"]
        diff = sorted(k for k in set(cfg) | set(hcfg) if k not in cfg or k not in hcfg or not exact(cfg[k], hcfg[k]))
        if diff != ["eta_e"] or not exact(cfg["eta_e"], ETA_E) or not exact(cfg["eta_i"], ETA_I):
            raise Invalid(f"W: config differs from H in {diff} (expected only eta_e = {ETA_E}, eta_i = {ETA_I})")
        ch, hch = meta["config_changes"], hmeta["config_changes"]
        if (not isinstance(ch, dict) or not set(hch) <= set(ch) <= set(hch) | {"eta_e", "eta_i"}
                or not all(exact(ch[k], cfg[k]) for k in ch) or not all(exact(ch[k], hch[k]) for k in hch)):
            raise Invalid("W: config_changes differ from H's other than an added eta_e / eta_i")
        want = {"identical": True, "reference": f"T-194 seed{seed} A100"}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"W: config_check {meta['config_check']!r}, expected {want!r}")
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == hms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"W: devices {devs!r} not all {hms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"W: wall_seconds {wall!r}")
        start = check_start(meta["matched_start"], seed, hms, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("W: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] == hi[k] or meta[k] in others:
                raise Invalid(f"W: {k} missing or equal to an existing T-191/T-193/T-194 record")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("W: platform.json sources differ from run.json sources")
        hashes = {n: t193.source_hash(src, n, "W sources") for n in SOURCES}
        if hashes != hi["sources"]:
            raise Invalid("W: solver or recorder source hash differs from H")
        el = plat["elapsed"]
        if plat["test"] != TEST:
            raise Invalid(f"W: platform.json test {plat['test']!r}")
        if plat["versions"] != hplat["versions"]:
            raise Invalid("W: platform versions differ from H (not the same A100 and stack)")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"W: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"W: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"W: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "W")
    diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "W")
    return {"combo": meta["combo"], "g": g, "steps": sc.STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "W"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": meta["matched_start"], "start": start, "sources": hashes,
            "config": {"eta_e": cfg["eta_e"], "eta_i": cfg["eta_i"]},
            "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def compare(mh, mw):
    return {q: {c: {"H": mh[q][c], "W": mw[q][c], "W_minus_H": mw[q][c] - mh[q][c],
                    "W_over_H": mw[q][c] / mh[q][c] if mh[q][c] != 0 else None} for c in mh[q]} for q in mh}


def forecasts(fixed):
    qh, qw = fixed["qe"]["total"]["H"], fixed["qe"]["total"]["W"]
    rh, rw = fixed["qe_minus_ge"]["total"]["H"], fixed["qe_minus_ge"]["total"]["W"]
    a = {"text": f"W/H > {QE_RISE:g} for qe on the fixed clock", "H": qh, "W": qw,
         "ratio": qw / qh if qh > 0 else None}
    a["verdict"] = "INCONCLUSIVE" if qh <= 0 else ("HIT" if qw / qh > QE_RISE else "MISS")
    lim = REDUCED_RISE * abs(qh)
    b = {"text": f"(qe - ge)_W - (qe - ge)_H > {REDUCED_RISE:g} |qe_H| on the fixed clock", "H": rh, "W": rw,
         "increase": rw - rh, "threshold": lim, "H_qe": qh,
         "increase_over_abs_H_qe": (rw - rh) / abs(qh) if qh != 0 else None}
    b["verdict"] = "INCONCLUSIVE" if qh == 0 else ("HIT" if rw - rh > lim else "MISS")
    return {"qe_rise_gt_20pct": a, "reduced_rise_gt_010_qe": b}


def diagnostics(z, idx):
    d = {lab: t191.diag_summary(z[lab], idx[lab]) for lab in ("H", "W")}
    d["W_minus_H"] = {k: {s: d["W"][k][s] - d["H"][k][s] for s in ("first", "last", "mean")} for k in t191.REPORTED}
    d["W_minus_H"]["bands_mean"] = {k: [w - h for w, h in zip(d["W"]["bands_mean"][k], d["H"]["bands_mean"][k])]
                                    for k in t191.BANDS}
    return d


def score(root, seed):
    root = Path(root)
    hi, hmeta, hplat, saved_info, others = load_control(root, seed)
    runs = {"H": hi, "W": load_treatment(root, seed, hi, hmeta, hplat, others)}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    m, idx, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        m[lab] = comp.cell_means(arrays[lab], idx[lab], lab)[0]
        comp.check_against(m[lab], means, lab, "fixed clock")
    fixed = compare(m["H"], m["W"])
    diag = {k: r["diag"] for k, r in runs.items()}
    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
               "comparison": fixed, "context": ctx, "diagnostics": diagnostics(diag, idx),
               "forecasts": forecasts(fixed)}

    devs = {lab: sc.development(r) for lab, r in runs.items()}
    posts = {lab: sc.post_stats(r["g"], devs[lab]["t_peak"] + sc.POST[0], devs[lab]["t_peak"] + sc.POST[1])
             for lab, r in runs.items()}
    secondary = {"clock": "development", "what": "own peak + [30, 130], first 8 x floor(n/8) samples, mean of 8 "
                                                 "block means; reported whatever the development flags",
                 "development": devs,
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
        secondary.update(windows=used, comparison=compare(sm["H"], sm["W"]), diagnostics=diagnostics(diag, pi))

    h, w = runs["H"], runs["W"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "inputs": {"t194_saved_score": saved_info, "control": f"logs/t194/seed{seed}",
                      "treatment": f"logs/t198/seed{seed}"},
           "labels": {"H": "A100 512/512, eta_e = 0, eta_i = 0 (T-194 draw)",
                      "W": f"A100 512/512, eta_e = {ETA_E:g}, eta_i = {ETA_I:g}, initial_xi orbit shift in the "
                           "ion start, same VM, sources and stack"},
           "config_differs_H_vs_W_in": ["eta_e"], "config_W": w["config"], "start": w["start"], "sources": w["sources"],
           "platform": {"H": h["platform"], "W": w["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"H": h["cost"], "W": w["cost"],
                    "W_over_H_wall": w["cost"]["wall_seconds"] / h["cost"]["wall_seconds"],
                    "H_elapsed": h["platform"]["elapsed"], "W_elapsed": w["platform"]["elapsed"],
                    "W_over_H_elapsed": w["platform"]["elapsed"] / h["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "primary": primary, "secondary": secondary,
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge", "ratio": "W/H", "difference": "W - H",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor, storage (ion kinetic energy)"},
           "prediction": "this seed, fixed clock, scored separately: qe_rise_gt_20pct (W/H > 1.20 for qe; non-positive "
                         "H qe INCONCLUSIVE) and reduced_rise_gt_010_qe ((qe - ge)_W - (qe - ge)_H > 0.1 |qe_H|)",
           "caveat": "screening data on one A100: one draw, no pooling, no intervals; flux moments in a periodic box, "
                     "no net heating or confinement claim; work and source are not integrated"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed", type=int, choices=SEEDS, required=True)
    a = ap.parse_args(argv)
    try:
        out = score(a.root, a.seed)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / f"t198_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    print(TEST, f"seed{a.seed}", {k: v["verdict"] for k, v in out["primary"]["forecasts"].items()},
          f"qe W/H {out['primary']['comparison']['qe']['total']['W_over_H']}",
          f"wall W/H {out['cost']['W_over_H_wall']:.3f}, elapsed W/H {out['cost']['W_over_H_elapsed']:.3f}",
          flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
