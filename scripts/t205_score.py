"""T-205: offline score of the fixed-pressure-slope run (d = 0.16, eta_e = 0.5) against the T-194 A100 512/512 draw of
the same seed (numpy only, no runs).

Design: notes/marker_qualification.md, "T-205 · Gradient allocation at fixed pressure slope" (forecast frozen before
launch).  One seed per call (--seed 1 or 2, required).  H = the T-194 control logs/t194/seed<s>, loaded through
t198_score.load_control: a fresh T-194 score must equal the saved findings/t194_seed<s>.json, then H passes the T-194
gates.  W = logs/t205/seed<s>, written by scripts/t205_slope.py through the same driver.

Checks on W (any failure: exit 2, nothing written).
  run.json: H's top-level keys; test, combo, n_steps, diag_every, n_samples and dt exactly H's; complete; seed;
     512 ions, 512 electrons.  config equal to H's key by key (exact type and value) except d (float 0.16) and eta_e
     (float 0.5); eta_i float 0.0.  config_changes as H's, with d / eta_e / eta_i allowed as additions equal to config.
     config_check exactly {identical: true, reference: "T-194 seed<s> A100"}; every call on H's start device; calls =
     devices; wall time finite and positive; series and diagnostics hashes differ from H, the A100 512/256 run and the
     local T-191 run.
  matched_start: exactly the T-198 key set.  passed, seed, 512/512, device as H, recipe T-167, experiment T-205.
     Full ion array (including the orbit coordinate xi), ion weights and electrons identical to H: ions_sha256,
     reference_ions_sha256, electrons_sha256 and weights_sha256 equal H's; control_sha256 equals H's arrays_sha256;
     xi_max_error in [0, 1e-12); gpu_vs_flat and cpu_relative {phi, db, e} each in [0, 1e-5).  Field archive present
     with its digest.  state.json complete with the same start record.
  sources: keys = H's (control/run.json aside) plus scripts/t205_slope.py and control/run.json; every other entry
     equal to H's; control/run.json equal to the SHA-256 of logs/t194/seed<s>/run.json; solver and recorder
     (lhd_box2d.py, t191_diag.py) equal to H's.  platform.json: H's keys, test T-205, sources equal run.json sources,
     versions equal to H's (same A100 and stack), elapsed as T-194.
  series and diagnostics as T-191 (hashes, keys, 1001 samples on the common 87-step grid to step 87,000, shapes,
     band and anchor closures).

Primary clock (scored).  Each arm's development peak is the global maximum of W over the complete record, first on
ties; it needs an earlier minimum with ln growth >= 6 and coverage of peak + [30, 130] (inclusive, >= 16 samples).
Window means: first 8 x floor(n/8) samples, mean of the 8 block means (T-199 convention).
Fixed clock (descriptive only): steps 488 x 87 .. 767 x 87 (280 samples) with the original T-172 development flags.
Both clocks: D = (gi + ge)/(2 d) with each run's own config d; qe, ge, qe - ge with signed electric and magnetic
parts; qi (= anchor); T-187 particle, anchor and storage moments; signed |m_y| band means; S = qe + particle and the
orbit-centre alternative qe + anchor; (qe - ge)/ge per arm; W - H, W/H and relative changes.

Forecasts for this seed, primary clock only, strict, scored separately, no pooling:
  S_falls_gt_10pct: S_W / S_H - 1 < -0.10.
  reduced_per_particle_rises: (qe - ge)/ge rises strictly from H to W.
  Both need positive S_H, positive ge in both arms and a passed development and coverage gate in both arms;
  otherwise both are INCONCLUSIVE.  Flux moments in a periodic box: no net heating or confinement claim.

Output findings/t205_seed<s>.json, atomic, only when every check passes.  runs.W carries the T-198 summary keys used
by logs/a100_save_result.py.

    pythonw scripts/launch.py --slot cpu --name "T-205 score" --expect-seconds 150 -- scripts/t205_score.py --seed 1
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

import t198_score as t198

t191, t193, t194 = t198.t191, t198.t193, t198.t194
sc, comp = t198.sc, t198.comp
Invalid = t198.Invalid
exact = t198.exact
TEST = "T-205"
SEEDS = t198.SEEDS
IONS, HIGH = t198.IONS, t198.HIGH
SOURCES = t198.SOURCES
D_W, ETA_E, ETA_I = 0.16, 0.5, 0.0
CHANGED = ["d", "eta_e"]
XI_LIMIT = t198.XI_LIMIT
START_KEYS, HASHES = t198.START_KEYS, t198.HASHES
LAUNCHER, CONTROL = "scripts/t205_slope.py", "control/run.json"
GROWTH = sc.t172.GROWTH                                  # ln W growth from the earlier minimum to the peak
POST = sc.POST                                           # (30, 130) after the own peak
S_FALL, LABELS = -0.10, ("H", "W")


# ------------------------------------------------------------------------------------------------- inputs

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
    for k, hk in (("ions_sha256", "ions_sha256"), ("reference_ions_sha256", "ions_sha256"),
                  ("electrons_sha256", "electrons_sha256"), ("weights_sha256", "weights_sha256"),
                  ("control_sha256", "arrays_sha256")):
        if ms[k] != hms[hk]:
            raise Invalid(f"W {k} differs from H {hk}: the start is not the identical T-194 marker load")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"W xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_flat")}
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"W initial field archive {p.name} missing or altered")
    return {"changed": [], "ions_equal_H": True, "reference_ions_equal_H": True, "electrons_equal_H": True,
            "weights_equal_H": True, "control_equal_H_arrays": True,
            "start_archive_equal_to_H": ms["arrays_sha256"] == hms["arrays_sha256"], "xi_max_error": xi, **rel}


def check_sources(src, hsrc, control_sha, root):
    """Unchanged code: H's sources plus the launcher, with control/run.json the T-194 run record itself."""
    if not isinstance(src, dict) or not isinstance(hsrc, dict) or not hsrc:
        raise Invalid("W or H sources missing")
    want = (set(hsrc) - {CONTROL}) | {LAUNCHER, CONTROL}
    if set(src) != want:
        raise Invalid(f"W source files differ from H's plus the launcher: {sorted(set(src) ^ want)}")
    changed = sorted(k for k in hsrc if k != CONTROL and src[k] != hsrc[k])
    if changed:
        raise Invalid(f"W sources changed from H: {changed[:5]}")
    t191.hex64(src, (LAUNCHER, CONTROL), "W sources")
    if src[CONTROL] != control_sha:
        raise Invalid("W control/run.json hash is not that of logs/t194/seed<s>/run.json")
    local = root / LAUNCHER
    return {"files_equal_to_H": len(want) - 2, "launcher_sha256": src[LAUNCHER],
            "launcher_matches_local": sc.sha_bytes(local.read_bytes()) == src[LAUNCHER] if local.exists() else None,
            "control_run_json_sha256": control_sha}


def arm_config(cfg):
    d, eta_e = cfg["d"], cfg["eta_e"]
    return {"d": d, "eta_e": eta_e, "eta_i": cfg["eta_i"], "total_pressure_slope_d_2_plus_eta_e": d * (2 + eta_e)}


def load_treatment(root, seed, hi, hmeta, hplat, others):
    d = root / "logs" / "t205" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", "W run.json")
    state = sc.read_json(d / "state.json", "W state.json")
    plat = sc.read_json(d / "platform.json", "W platform.json")
    hms = hi["matched_start"]
    hpath = root / "logs" / "t194" / f"seed{seed}" / "run.json"
    control_sha = sc.sha_bytes(hpath.read_bytes())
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
        if (diff != CHANGED or not exact(cfg["d"], D_W) or not exact(cfg["eta_e"], ETA_E)
                or not exact(cfg["eta_i"], ETA_I)):
            raise Invalid(f"W: config differs from H in {diff} (expected only d = {D_W}, eta_e = {ETA_E}; "
                          f"eta_i = {ETA_I})")
        ch, hch = meta["config_changes"], hmeta["config_changes"]
        if (not isinstance(ch, dict) or not set(hch) <= set(ch) <= set(hch) | {"d", "eta_e", "eta_i"}
                or not all(exact(ch[k], cfg[k]) for k in ch) or not all(exact(ch[k], hch[k]) for k in hch)):
            raise Invalid("W: config_changes differ from H's other than an added d / eta_e / eta_i")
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
        source_check = check_sources(src, hmeta["sources"], control_sha, root)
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
        configs = {"H": arm_config(hcfg), "W": arm_config(cfg)}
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
            "matched_start": meta["matched_start"], "start": start, "sources": hashes, "source_check": source_check,
            "configs": configs, "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def own_d(d):
    if type(d) is not float or not math.isfinite(d) or d <= 0:
        raise Invalid(f"config d {d!r} is not a positive float")
    return d


def arm_means(a, idx, lab, d, avg, ref):
    """T-175 component means, with D over this run's own 2 d; cross-checked against the authority's window means."""
    m = comp.cell_means(a, idx, lab, avg)[0]
    m["D"] = {"total": float(avg((a["gi"][idx] + a["ge"][idx]) / (2 * d)))}
    for k in ("qe", "qi", "qe_minus_ge"):
        if not comp.close(m[k]["total"], ref[k]):
            raise Invalid(f"{lab}: {k} {m[k]['total']!r} != authority {ref[k]!r}")
    # The authority divides by the flat 2 x 0.2; undo it to compare gi + ge, not to set this run's D.
    if not comp.close(m["D"]["total"] * d, ref["D"] * sc.t172.D_DRIFT):
        raise Invalid(f"{lab}: D with own d disagrees with the authority's gi + ge")
    return m


def global_development(g, steps):
    """Global maximum of W over the complete record (first on ties), earlier minimum, growth and coverage."""
    t, w = g["t"], g["W"]
    j = int(np.argmax(w))
    out = {"t_peak": float(t[j]), "step_peak": int(steps[j]), "W_peak": float(w[j]), "index_peak": j,
           "window": [float(t[j] + POST[0]), float(t[j] + POST[1])], "record_end_t": float(t[-1])}
    if j == 0:
        out.update(W_min_before=None, t_min_before=None, ln_growth=None, grew=False)
    else:
        i = int(np.argmin(w[:j]))
        out.update(W_min_before=float(w[i]), t_min_before=float(t[i]),
                   ln_growth=float(np.log(w[j]) - np.log(w[i])))
        out["grew"] = bool(out["ln_growth"] >= GROWTH)
    t0, t1 = out["window"]
    n = int(np.count_nonzero((t >= t0) & (t <= t1)))
    out["n_samples_in_window"] = n
    out["covered"] = bool(t0 >= t[0] - sc.T_TOL and t1 <= t[-1] + sc.T_TOL and n >= 2 * comp.base.N_BLOCKS)
    out["passed"] = bool(out["grew"] and out["covered"])
    out["reason"] = (None if out["passed"] else "no earlier minimum" if j == 0 else
                     "growth below exp(6)" if not out["grew"] else "peak + 130 beyond the record")
    return out


def change(v):
    h, w = v["H"], v["W"]
    return {"H": h, "W": w, "W_minus_H": w - h, "W_over_H": w / h if h != 0 else None,
            "relative_change": (w - h) / h if h > 0 else None}


def energy(comparison, diag):
    """Signed sums with the ion kinetic energy moments, and the electron energy per particle, per arm."""
    qe = {lab: comparison["qe"]["total"][lab] for lab in LABELS}
    ge = {lab: comparison["ge"]["total"][lab] for lab in LABELS}
    red = {lab: comparison["qe_minus_ge"]["total"][lab] for lab in LABELS}
    out = {}
    for term in ("particle", "anchor"):
        ion = {lab: diag[lab][term]["mean"] for lab in LABELS}
        out[term] = change(ion)
        out["qe_plus_" + term] = change({lab: qe[lab] + ion[lab] for lab in LABELS})
    for name, num in (("qe_minus_ge_over_ge", red), ("qe_over_ge", qe)):
        r = {lab: num[lab] / ge[lab] if ge[lab] > 0 else None for lab in LABELS}
        out[name] = dict(r, W_minus_H=None if None in r.values() else r["W"] - r["H"])
    return out


def forecasts(e, devs):
    s, r = e["qe_plus_particle"], e["qe_minus_ge_over_ge"]
    ge = {lab: r[lab] is not None for lab in LABELS}
    reasons = [f"{lab}: {devs[lab]['reason']}" for lab in LABELS if not devs[lab]["passed"]]
    if not s["H"] > 0:
        reasons.append("flat S not positive")
    reasons += [f"{lab}: ge not positive" for lab in LABELS if not ge[lab]]
    ok = not reasons
    a = {"text": "S = qe + ion particle moment falls strictly more than 10% relative to flat (S_W/S_H - 1 < -0.10)",
         "H": s["H"], "W": s["W"], "relative_change": s["relative_change"]}
    a["verdict"] = "INCONCLUSIVE" if not ok else ("HIT" if s["relative_change"] < S_FALL else "MISS")
    b = {"text": "(qe - ge)/ge rises strictly from H to W", "H": r["H"], "W": r["W"], "W_minus_H": r["W_minus_H"]}
    b["verdict"] = "INCONCLUSIVE" if not ok else ("HIT" if r["W"] > r["H"] else "MISS")
    return {"gate": {"passed": ok, "reasons": reasons}, "S_falls_gt_10pct": a, "reduced_per_particle_rises": b}


def score(root, seed):
    root = Path(root)
    hi, hmeta, hplat, saved_info, others = t198.load_control(root, seed)
    w = load_treatment(root, seed, hi, hmeta, hplat, others)
    runs = {"H": hi, "W": w}
    d = {lab: own_d(w["configs"][lab]["d"]) for lab in LABELS}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    diag = {lab: r["diag"] for lab, r in runs.items()}

    devs = {lab: global_development(r["g"], r["steps"]) for lab, r in runs.items()}
    primary = {"clock": "global peak", "what": "own global W peak over the complete record (first on ties) + [30, "
                                               "130] inclusive, first 8 x floor(n/8) samples, mean of 8 block means",
               "development": devs}
    if not all(devs[lab]["covered"] for lab in LABELS):
        primary.update(comparison=None, reason="post window not covered: "
                       + ", ".join(lab for lab in LABELS if not devs[lab]["covered"]))
        primary["forecasts"] = {
            "gate": {"passed": False, "reasons": [f"{lab}: {devs[lab]['reason']}" for lab in LABELS
                                                  if not devs[lab]["passed"]]},
            **{k: {"verdict": "INCONCLUSIVE"} for k in ("S_falls_gt_10pct", "reduced_per_particle_rises")}}
    else:
        sm, used, pi = {}, {}, {}
        for lab in LABELS:
            win = devs[lab]["window"]
            ref = sc.post_stats(arrays[lab], *win)
            if ref is None:
                raise Invalid(f"{lab}: covered window refused by the authority")
            pi[lab] = comp.post_index(arrays[lab]["t"], win, lab)
            sm[lab] = arm_means(arrays[lab], pi[lab], lab, d[lab], comp.block_avg, ref)
            used[lab] = {"window": win, "n_samples_used": int(len(pi[lab]))}
        cmp_ = t198.compare(sm["H"], sm["W"])
        dg = t198.diagnostics(diag, pi)
        e = energy(cmp_, dg)
        primary.update(windows=used, comparison=cmp_, diagnostics=dg, energy=e, forecasts=forecasts(e, devs))

    idx, fm, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        fm[lab] = arm_means(arrays[lab], idx[lab], lab, d[lab], np.mean, means)
    fixed_cmp = t198.compare(fm["H"], fm["W"])
    fixed_diag = t198.diagnostics(diag, idx)
    flags = {lab: sc.development(r) for lab, r in runs.items()}
    fixed = {"clock": "fixed", "descriptive": True,
             "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
             "comparison": fixed_cmp, "context": ctx, "diagnostics": fixed_diag, "energy": energy(fixed_cmp, fixed_diag),
             "original_development": flags,
             "original_development_flags": {lab: {"passed": f.get("passed"), "reason": f.get("reason")}
                                            for lab, f in flags.items()}}

    h = runs["H"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    gate = primary["forecasts"]["gate"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "inputs": {"t194_saved_score": saved_info, "control": f"logs/t194/seed{seed}",
                      "treatment": f"logs/t205/seed{seed}"},
           "labels": {"H": "A100 512/512, d = 0.2, eta_e = 0, eta_i = 0 (T-194 draw)",
                      "W": f"A100 512/512, d = {D_W:g}, eta_e = {ETA_E:g}, eta_i = {ETA_I:g}, identical marker "
                           "start, same VM, sources and stack"},
           "config_differs_H_vs_W_in": CHANGED, "config": w["configs"], "start": w["start"], "sources": w["sources"],
           "source_check": w["source_check"], "platform": {"H": h["platform"], "W": w["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"H": h["cost"], "W": w["cost"],
                    "W_over_H_wall": w["cost"]["wall_seconds"] / h["cost"]["wall_seconds"],
                    "H_elapsed": h["platform"]["elapsed"], "W_elapsed": w["platform"]["elapsed"],
                    "W_over_H_elapsed": w["platform"]["elapsed"] / h["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "primary": primary, "fixed": fixed,
           "stop_and_review": seed == 1 and not gate["passed"],
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "reduced": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative: qe + anchor)",
                           "ratio": "W/H", "difference": "W - H", "relative_change": "(W - H)/H for positive H",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor (= qi), storage (ion kinetic energy)"},
           "prediction": "this seed, primary clock, scored separately: S_falls_gt_10pct (S_W/S_H - 1 < -0.10) and "
                         "reduced_per_particle_rises ((qe - ge)/ge strictly higher in W); positive S_H, positive ge "
                         "in both arms and passed development and coverage in both arms, otherwise both INCONCLUSIVE",
           "caveat": "screening data on one A100: one draw, no pooling, no intervals; a redistribution of density and "
                     "electron temperature slopes at fixed total pressure slope, not a single-coefficient test; flux "
                     "moments in a periodic box, no net heating or confinement claim; work and source are not "
                     "integrated; the fixed clock is descriptive"}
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
    dst = a.root / "findings" / f"t205_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f = out["primary"]["forecasts"]
    print(TEST, f"seed{a.seed}", {k: v["verdict"] for k, v in f.items() if k != "gate"},
          f"gate {f['gate']}", f"wall W/H {out['cost']['W_over_H_wall']:.3f}, "
          f"elapsed W/H {out['cost']['W_over_H_elapsed']:.3f}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
