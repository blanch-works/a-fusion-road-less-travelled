"""T-214: offline score of the ion-gradient arm (J) against mixed T-198 (W) and density-only T-210 (H) (numpy).

Equal total pressure slope d (2 + eta_e + eta_i) and identical d kappa_b in all three arms; no runs.

One seed per call (--seed 1 or 2, required).  Built on t210_score and t205_score; nothing in them is changed.
  W = the T-198 mixed arm logs/t198/seed<s> (d = 0.2, eta_e = 0.5, eta_i = 0).
  H = the T-210 density-only arm logs/t210/seed<s> (d = 0.25000000000000006, eta_e = eta_i = 0).  A fresh T-210 score
      (which re-scores T-198, T-194, T-193 and T-191) must equal the saved findings/t210_seed<s>.json (t198.agree,
      numbers to 1e-12 relative); W and H are then reloaded through t210_score.load_mixed and t210_score.load_density.
  J = the NEW ion-gradient arm logs/t214/seed<s> (d = 0.2, eta_e = 0, eta_i = 0.5), written by scripts/t214_ion.py
      through the same T-191 driver with the T-213 recorder (scripts/t213_diag.py).

Checks on J (any failure: exit 2, nothing written).  Layout as T-210: run.json, state.json, platform.json, series.npz,
diagnostics.npz, start/initial-<digest>.npz.
  run.json: W's top-level keys; test (T-191), combo, n_steps, diag_every, n_samples and dt exactly W's; complete; seed;
     512 ions, 512 electrons.  config equal to W's key by key (exact type and value) except eta_e (float 0.0) and eta_i
     (float 0.5); d exactly W's 0.2.  kappa_b (lhd_box2d.BoxConfig) exactly 0.1875 in J and W, d kappa_b and
     d (2 + eta_e + eta_i) identical in binary64.  config_changes as W's, d / eta_e / eta_i allowed as additions equal
     to config.  config_check exactly {identical: true, reference: "T-198 seed<s> A100"}; every call on W's start
     device; calls = devices; wall time finite and positive.  series and diagnostics hashes differ from W, H, T-194,
     the A100 512/256 run and the local T-191 run (no copies).
  matched_start: the T-210 key set (gpu_vs_mixed).  passed, seed, 512/512, device as W, recipe T-167, experiment
     T-214.  ions_sha256, reference_ions_sha256, electrons_sha256, weights_sha256 and control_sha256 as T-210 against
     W, and each equal to H's same key; xi_max_error in [0, 1e-12); gpu_vs_mixed and cpu_relative {phi, db, e} each in
     [0, 1e-5).  Field archive present with its digest.  state.json complete, same start record.
  sources: exactly W's entries (reference.json included; control/run.json aside) plus control/run.json = SHA-256 of
     logs/t198/seed<s>/run.json, scripts/t213_diag.py and scripts/t214_ion.py, each equal to the digest of the local
     file under --root; solver and recorder hashes equal W's.  platform.json: W's keys, test T-214, sources equal
     run.json sources, versions equal W's, elapsed as T-194.
  series and diagnostics as T-191 (hashes, keys, 1001 samples to step 87,000, shapes, band and anchor closures).

Scoring per arm, labels J, W, H, no pooling.  Matched age (primary): each arm's first global maximum of W over the
complete record, earlier minimum with ln growth >= 6, peak + [30, 130] covered, first 8 x floor(n/8) samples, mean of
8 block means (t205_score.global_development, arm_means).  Fixed clock 488..767 x 87, descriptive, with the original
development flags.  Per arm: D with its own 2 d, qe, ge, qe - ge (R) with signed electric and magnetic parts, qi,
T-187 particle / anchor / storage moments, signed |m_y| band means, S = qe + particle and qe + anchor, R/ge, qe/ge;
w2i / w2e maxima over the record, the primary window and the fixed span; wall and VM elapsed costs.  Contrasts J - X
and J/X for X = W and H on both clocks, with their signs.  The T-213 source moment is recorded, not scored.

Predictions for this seed, matched age only, strict, scored independently:
  S_J_over_S_H_lt_090: S_J / S_H < 0.90.
  S_J_over_S_W_gt_110: S_J / S_W > 1.10.
  Any failed development or coverage gate in J, W or H, or any S <= 0: both INCONCLUSIVE.  Flux moments in a periodic
  box: no inference about heating or confinement.

Output findings/t214_seed<s>.json, atomic, only when every check passes.  runs.J carries the T-210 runs.H keys for the
backup script.

    pythonw scripts/launch.py --slot cpu --name "T-214 score" --expect-seconds 600 -- scripts/t214_score.py --seed 1
"""

from __future__ import annotations

import argparse
import json
import math
import operator
import sys
from pathlib import Path

import numpy as np

import t210_score as t210

t205, t198 = t210.t205, t210.t198
t191, t193, t194 = t198.t191, t198.t193, t198.t194
sc, comp = t198.sc, t198.comp
Invalid, exact = t198.Invalid, t198.exact
TEST = "T-214"
SEEDS = t198.SEEDS
IONS, HIGH = t198.IONS, t198.HIGH
SOURCES = t198.SOURCES
D, ETA_E, ETA_I = 0.2, 0.0, 0.5
ETA_E_W, KAPPA = 0.5, 0.1875
CHANGED = ["eta_e", "eta_i"]
XI_LIMIT = t198.XI_LIMIT
START_KEYS, HASHES = t210.START_KEYS, t210.HASHES
MARKERS = ("ions_sha256", "reference_ions_sha256", "electrons_sha256", "weights_sha256", "control_sha256")
NEW = ("scripts/t213_diag.py", "scripts/t214_ion.py")
CONTROL = "control/run.json"
ARMS, REFS = ("J", "W", "H"), ("W", "H")
KEEP = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
SIGNED = ("S_particle", "S_anchor", "R_over_ge")
TEXT = {"S_J_over_S_H_lt_090": "S_J / S_H < 0.90: S = qe + ion particle moment, ion gradient T-214 (J) over "
                               "density-only T-210 (H), matched age",
        "S_J_over_S_W_gt_110": "S_J / S_W > 1.10: S = qe + ion particle moment, ion gradient T-214 (J) over mixed "
                               "T-198 (W), matched age"}
LIMIT = {"S_J_over_S_H_lt_090": ("H", operator.lt, 0.90), "S_J_over_S_W_gt_110": ("W", operator.gt, 1.10)}


# ------------------------------------------------------------------------------------------------- inputs

def load_saved(root, seed):
    """W and H: fresh T-210 score equal to the saved one, then both arms through the T-210 loaders."""
    p = root / "findings" / f"t210_seed{seed}.json"
    saved = sc.read_json(p, f"T-210 seed {seed}")
    if saved.get("test") != "T-210" or not exact(saved.get("seed"), seed):
        raise Invalid(f"findings/t210_seed{seed}.json is not the saved T-210 score for seed {seed}")
    info = {"path": f"findings/t210_seed{seed}.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t210.score(root, seed), allow_nan=False))
    bad = t198.agree(fresh, saved)
    if bad:
        raise Invalid(f"T-210 seed {seed} re-score differs from the saved file at {bad[:5]}")
    wi, wmeta, wplat, winfo, others = t210.load_mixed(root, seed)
    h = t210.load_density(root, seed, wi, wmeta, wplat, others)
    try:
        same = all(r[k] == saved["runs"][lab][k] for lab, r in (("H", h), ("W", wi))
                   for k in ("series_sha256", "diagnostics_sha256"))
    except (KeyError, TypeError) as e:
        raise Invalid(f"findings/t210_seed{seed}.json incomplete: {e}") from e
    if not same:
        raise Invalid("W or H: T-198 / T-210 files changed while reading")
    others = others | {r[k] for r in (wi, h) for k in ("series_sha256", "diagnostics_sha256")}
    return wi, h, wmeta, wplat, {"t198_saved_score": winfo, "t210_saved_score": info}, others


def check_start(ms, seed, wms, hms, start_dir):
    if not isinstance(ms, dict):
        raise Invalid("J matched_start missing")
    if set(ms) != set(START_KEYS):
        raise Invalid(f"J matched_start keys differ from the T-210 record: {sorted(set(ms) ^ set(START_KEYS))}")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH), ("recipe", "T-167"),
                 ("experiment", TEST), ("device", wms["device"])):
        if not sc.t172._same(ms[k], v):
            raise Invalid(f"J matched_start {k} = {ms[k]!r}, expected {v!r}")
    t191.hex64(ms, HASHES, "J matched_start")
    pairs = [("W", k, wk, wms) for k, wk in zip(MARKERS, ("ions_sha256", "ions_sha256", "electrons_sha256",
                                                          "weights_sha256", "arrays_sha256"))]
    for lab, k, rk, ref in pairs + [("H", k, k, hms) for k in MARKERS]:
        if ms[k] != ref.get(rk):
            raise Invalid(f"J {k} differs from {lab} {rk}: the start is not the identical T-198 marker load")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"J xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_mixed")}
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"J initial field archive {p.name} missing or altered")
    return {"changed": [], "markers_equal_W": True, "markers_equal_H": True,
            "start_archive_equal_to_W": ms["arrays_sha256"] == wms["arrays_sha256"],
            "start_archive_equal_to_H": ms["arrays_sha256"] == hms["arrays_sha256"], "xi_max_error": xi, **rel}


def check_sources(src, wsrc, control_sha, root, new=NEW):
    """W's sources (reference.json included) plus the recorder and launcher, control/run.json the T-198 run record."""
    if not isinstance(src, dict) or not isinstance(wsrc, dict) or "reference.json" not in wsrc:
        raise Invalid("J or W sources missing (W without reference.json)")
    want = (set(wsrc) - {CONTROL}) | {CONTROL, *new}
    if set(src) != want:
        raise Invalid(f"J source files differ from W's plus {list(new)}: {sorted(set(src) ^ want)}")
    changed = sorted(k for k in wsrc if k != CONTROL and k not in new and src[k] != wsrc[k])
    if changed:
        raise Invalid(f"J sources changed from W: {changed[:5]}")
    t191.hex64(src, (*new, CONTROL), "J sources")
    if src[CONTROL] != control_sha:
        raise Invalid("J control/run.json hash is not that of logs/t198/seed<s>/run.json")
    local = {}
    for n in new:
        p = root / n
        local[n] = sc.sha_bytes(p.read_bytes()) if p.is_file() else None
        if local[n] != src[n]:
            raise Invalid(f"J source {n} is not the local file (recorded {src[n]}, local {local[n]})")
    return {"files_equal_to_W": len(want) - 1 - len(new), "new_files": local, "control_run_json_sha256": control_sha}


def pressure(cj, cw):
    k = {"J": t210.kappa_b(cj), "W": t210.kappa_b(cw)}
    dk = {"J": cj["d"] * k["J"], "W": cw["d"] * k["W"]}
    slope = {lab: c["d"] * (2 + c["eta_e"] + c["eta_i"]) for lab, c in (("J", cj), ("W", cw))}
    if k["J"] != KAPPA or k["W"] != KAPPA or dk["J"] != dk["W"] or slope["J"] != slope["W"]:
        raise Invalid(f"J: kappa_b {k}, d kappa_b {dk} or total pressure slope {slope} not as planned")
    return {"kappa_b": k, "d_kappa_b": dk, "d_kappa_b_identical": True,
            "total_pressure_slope_d_2_plus_eta_e_plus_eta_i": slope, "slope_identical": True}


def arm_config(c):
    return {"d": c["d"], "eta_e": c["eta_e"], "eta_i": c["eta_i"],
            "total_pressure_slope_d_2_plus_eta_e_plus_eta_i": c["d"] * (2 + c["eta_e"] + c["eta_i"])}


def load_ion(root, seed, wi, h, wmeta, wplat, others, *, long_draw=False):
    steps, new = sc.STEPS, NEW
    if long_draw:
        if seed != 2 or wmeta["n_steps"] != 87000:
            raise Invalid("T-218 needs the original draw two control")
        steps = np.arange(0, 174001, 87, dtype=np.int64)
        new = (*NEW, "scripts/t218_ion.py")
        # Expected J metadata differs from the matched reference by protocol and duration.
        end = 174000 * wmeta["dt"]
        wmeta = dict(wmeta, test="T-218", n_steps=174000, n_samples=len(steps),
                     config=dict(wmeta["config"], t_end=end),
                     config_changes=dict(wmeta["config_changes"], t_end=end))
    d = root / "logs" / "t214" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", "J run.json")
    state = sc.read_json(d / "state.json", "J state.json")
    plat = sc.read_json(d / "platform.json", "J platform.json")
    wms = wi["matched_start"]
    control_sha = sc.sha_bytes((root / "logs" / "t198" / f"seed{seed}" / "run.json").read_bytes())
    try:
        for what, a, b in (("run.json", meta, wmeta), ("platform.json", plat, wplat)):
            if set(a) != set(b):
                raise Invalid(f"J {what} keys differ from W's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", wmeta["test"]), ("combo", wmeta["combo"]), ("complete", True),
                     ("n_steps", wmeta["n_steps"]), ("diag_every", wmeta["diag_every"]),
                     ("n_samples", wmeta["n_samples"]), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH),
                     ("dt", wmeta["dt"])):
            if not exact(meta[k], v):
                raise Invalid(f"J: {k} = {meta[k]!r}, expected {v!r}")
        cfg, wcfg = meta["config"], wmeta["config"]
        diff = sorted(k for k in set(cfg) | set(wcfg) if k not in cfg or k not in wcfg or not exact(cfg[k], wcfg[k]))
        if (diff != CHANGED or not exact(cfg["eta_e"], ETA_E) or not exact(cfg["eta_i"], ETA_I)
                or not exact(cfg["d"], D) or not exact(wcfg["eta_e"], ETA_E_W) or not exact(wcfg["eta_i"], 0.0)):
            raise Invalid(f"J: config differs from W in {diff} (expected only eta_e = {ETA_E}, eta_i = {ETA_I}; "
                          f"d = {D}; W eta_e = {ETA_E_W}, eta_i = 0)")
        slopes = pressure(cfg, wcfg)
        ch, wch = meta["config_changes"], wmeta["config_changes"]
        if (not isinstance(ch, dict) or not set(wch) <= set(ch) <= set(wch) | {"d", "eta_e", "eta_i"}
                or not all(exact(ch[k], cfg[k]) for k in ch) or not all(exact(ch[k], wch[k]) for k in wch)):
            raise Invalid("J: config_changes differ from W's other than an added d / eta_e / eta_i")
        want = {"identical": True, "reference": f"T-198 seed{seed} A100"}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"J: config_check {meta['config_check']!r}, expected {want!r}")
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == wms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"J: devices {devs!r} not all {wms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"J: wall_seconds {wall!r}")
        start = check_start(meta["matched_start"], seed, wms, h["matched_start"], d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("J: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] in others:
                raise Invalid(f"J: {k} missing or equal to an existing T-191/T-193/T-194/T-198/T-210 record")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("J: platform.json sources differ from run.json sources")
        source_check = check_sources(src, wmeta["sources"], control_sha, root, new)
        hashes = {n: t193.source_hash(src, n, "J sources") for n in SOURCES}
        if hashes != wi["sources"]:
            raise Invalid("J: solver or recorder source hash differs from W")
        el = plat["elapsed"]
        if plat["test"] != TEST:
            raise Invalid(f"J: platform.json test {plat['test']!r}")
        if plat["versions"] != wplat["versions"]:
            raise Invalid("J: platform versions differ from W (not the same A100 and stack)")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"J: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        configs = {"J": arm_config(cfg), "W": arm_config(wcfg), "H": arm_config(h["configs"]["H"])}
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"J: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"J: series keys missing {missing}")
    if long_draw:
        import t209_score as extended
        g = extended.check_series(z, meta["dt"], "J", steps=steps)
        diag = extended.load_diagnostics(d / "diagnostics.npz", meta, "J", steps=steps)
    else:
        g = sc.check_series(z, meta["dt"], "J")
        diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "J")
    return {"combo": meta["combo"], "g": g, "steps": steps, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "J"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": meta["matched_start"], "start": start, "sources": hashes, "source_check": source_check,
            "configs": configs, "pressure": dict(slopes, t210_H_vs_W=h["pressure"]),
            "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / int(steps[-1]) * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def pair(j, r):
    """J - X and J/X leaf by leaf (signed ratio; None for a zero or missing X)."""
    if isinstance(j, dict):
        return {k: pair(j[k], r[k]) for k in j}
    if j is None or r is None:
        return None
    return {"difference": j - r, "ratio": j / r if r != 0 else None}


def energy(m, s):
    qe, ge, red = m["qe"]["total"], m["ge"]["total"], m["qe_minus_ge"]["total"]
    return {"S_particle": qe + s["particle"]["mean"], "S_anchor": qe + s["anchor"]["mean"],
            "R_over_ge": red / ge if ge > 0 else None, "qe_over_ge": qe / ge if ge > 0 else None}


def clock_table(means, diag, idx):
    """Per arm means, T-187 moments and S; band means per arm; J against W and H."""
    arms, bands = {}, {}
    for lab in ARMS:
        s = t191.diag_summary(diag[lab], idx[lab])
        arms[lab] = {"means": means[lab], "moments": {k: s[k] for k in t191.REPORTED}, "energy": energy(means[lab], s)}
        bands[lab] = s["bands_mean"]
    return {"arms": arms, "bands_mean": bands, "contrasts": {f"J_vs_{x}": pair(arms["J"], arms[x]) for x in REFS}}


def forecasts(arms, devs):
    s = {lab: arms[lab]["energy"]["S_particle"] for lab in ARMS}
    reasons = [f"{lab}: {devs[lab]['reason']}" for lab in ARMS if not devs[lab]["passed"]]
    reasons += [f"{lab}: S not positive" for lab in ARMS if not s[lab] > 0]
    ok = not reasons
    out = {"gate": {"passed": ok, "reasons": reasons}}
    for k, (x, op, lim) in LIMIT.items():
        r = s["J"] / s[x] if s[x] > 0 else None
        hit = r is not None and op(r, lim)
        out[k] = {"S_J": s["J"], f"S_{x}": s[x], "ratio": r,
                  "verdict": "INCONCLUSIVE" if not ok else ("HIT" if hit else "MISS")}
    return out


def signs(table):
    def sgn(c):
        return None if c is None else int(np.sign(c["difference"]))
    return {f"J_vs_{x}": {k: sgn(table["contrasts"][f"J_vs_{x}"]["energy"][k]) for k in SIGNED} for x in REFS}


def score(root, seed):
    root = Path(root)
    wi, h, wmeta, wplat, saved_info, others = load_saved(root, seed)
    j = load_ion(root, seed, wi, h, wmeta, wplat, others)
    return compare_runs(seed, wi, h, j, saved_info)


def compare_runs(seed, wi, h, j, saved_info):
    runs = {"J": j, "W": wi, "H": h}
    d = {lab: t205.own_d(j["configs"][lab]["d"]) for lab in ARMS}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    diag = {lab: r["diag"] for lab, r in runs.items()}

    devs = {lab: t205.global_development(r["g"], r["steps"]) for lab, r in runs.items()}
    primary = {"clock": "matched age", "what": "own global W peak over the complete record (first on ties) + [30, "
                                               "130] inclusive, first 8 x floor(n/8) samples, mean of 8 block means",
               "development": devs}
    pi = {}
    if not all(devs[lab]["covered"] for lab in ARMS):
        primary.update(arms=None, reason="post window not covered: "
                       + ", ".join(lab for lab in ARMS if not devs[lab]["covered"]))
        primary["forecasts"] = {
            "gate": {"passed": False, "reasons": [f"{lab}: {devs[lab]['reason']}" for lab in ARMS
                                                  if not devs[lab]["passed"]]},
            **{k: {"verdict": "INCONCLUSIVE"} for k in TEXT}}
    else:
        sm, used = {}, {}
        for lab in ARMS:
            win = devs[lab]["window"]
            ref = sc.post_stats(arrays[lab], *win)
            if ref is None:
                raise Invalid(f"{lab}: covered window refused by the authority")
            pi[lab] = comp.post_index(arrays[lab]["t"], win, lab)
            sm[lab] = t205.arm_means(arrays[lab], pi[lab], lab, d[lab], comp.block_avg, ref)
            used[lab] = {"window": win, "n_samples_used": int(len(pi[lab]))}
        table = clock_table(sm, diag, pi)
        primary.update(windows=used, **table, forecasts=forecasts(table["arms"], devs))
    for k, text in TEXT.items():
        primary["forecasts"][k]["text"] = text

    idx, fm, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        fm[lab] = t205.arm_means(arrays[lab], idx[lab], lab, d[lab], np.mean, means)
    flags = {lab: sc.development(r) for lab, r in runs.items()}
    fixed = {"clock": "fixed", "descriptive": True,
             "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
             **clock_table(fm, diag, idx), "context": ctx, "original_development": flags,
             "original_development_flags": {lab: {"passed": f.get("passed"), "reason": f.get("reason")}
                                            for lab, f in flags.items()}}

    w2 = {lab: {s: {"record": float(np.max(r["g"][s])),
                    "primary_window": float(np.max(r["g"][s][pi[lab]])) if lab in pi else None,
                    "fixed_span": float(np.max(r["g"][s][idx[lab]]))} for s in ("w2i", "w2e")}
          for lab, r in runs.items()}
    sg = {"primary": signs(primary) if pi else None, "fixed": signs(fixed)}
    for x in REFS:
        # One clock alone cannot establish agreement between clocks.
        seen = [c[f"J_vs_{x}"][k] for c in (sg["primary"], sg["fixed"]) if c for k in ("S_particle", "S_anchor")]
        sg[f"J_vs_{x}_S_sign_same_across_ion_definition_and_clock"] = (
            len(set(seen)) == 1 if len(seen) == 4 and None not in seen else None)

    cost = {lab: r["cost"] for lab, r in runs.items()}
    cost.update({f"{lab}_elapsed": r["platform"]["elapsed"] for lab, r in runs.items()})
    for x in REFS:
        cost[f"J_over_{x}_wall"] = j["cost"]["wall_seconds"] / runs[x]["cost"]["wall_seconds"]
        cost[f"J_over_{x}_elapsed"] = j["platform"]["elapsed"] / runs[x]["platform"]["elapsed"]
    cost["note"] = "VM elapsed from driver entry to completed output; transfer and setup not included"

    gate = primary["forecasts"]["gate"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "inputs": {**saved_info, "mixed": f"logs/t198/seed{seed}", "density_only": f"logs/t210/seed{seed}",
                      "ion_gradient": f"logs/t214/seed{seed}"},
           "labels": {"J": f"A100 512/512, d = {D:g}, eta_e = {ETA_E:g}, eta_i = {ETA_I:g}, ion gradient, identical "
                           "T-198 marker start, same solver and software stack, T-213 recorder (new T-214 run)",
                      "W": f"A100 512/512, d = {D:g}, eta_e = {ETA_E_W:g}, eta_i = 0 (mixed T-198 draw)",
                      "H": f"A100 512/512, d = {t210.D_H!r}, eta_e = 0, eta_i = 0 (density-only T-210 draw)"},
           "orientation": "J - X and J/X for X = W (mixed) and H (density only)",
           "config_differs_J_vs_W_in": CHANGED, "config": j["configs"], "pressure": j["pressure"],
           "start": j["start"], "sources": j["sources"], "source_check": j["source_check"],
           "platform": {lab: r["platform"] for lab, r in runs.items()},
           "runs": {lab: {k: r[k] for k in KEEP} for lab, r in runs.items()}, "cost": cost,
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "w2_max": w2, "sign_checks": sg, "primary": primary, "fixed": fixed,
           "stop_and_review": seed == 1 and not gate["passed"],
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "R": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative S_anchor: qe + anchor)",
                           "kappa_b": "beta/2 + beta_e eta_e/2 + beta_i eta_i/2 (lhd_box2d.BoxConfig)",
                           "total_pressure_slope": "d (2 + eta_e + eta_i) (tau = 1)",
                           "contrast": "difference J - X, ratio J/X (signed; None for X = 0)",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor (= qi), storage = mean(xi * w * K), "
                                      "the first spatial moment of weighted ion kinetic energy about the orbit centre"},
           "prediction": "this seed, matched age only, strict, scored independently: S_J_over_S_H_lt_090 "
                         "(S_J/S_H < 0.90) and S_J_over_S_W_gt_110 (S_J/S_W > 1.10); passed development and coverage "
                         "in J, W and H and positive S in all three, otherwise both INCONCLUSIVE",
           "caveat": "screening data on one A100: one draw per arm, no pooling, no intervals; ion versus electron "
                     "temperature gradient versus density gradient at one total pressure slope and identical "
                     "d kappa_b; flux moments in a periodic box, no inference about heating or confinement; work "
                     "and source are not integrated; the fixed clock is descriptive"}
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
    dst = a.root / "findings" / f"t214_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f, c = out["primary"]["forecasts"], out["cost"]
    print(TEST, f"seed{a.seed}", {k: v["verdict"] for k, v in f.items() if k != "gate"}, f"gate {f['gate']}",
          f"wall J/W {c['J_over_W_wall']:.3f}, J/H {c['J_over_H_wall']:.3f}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
