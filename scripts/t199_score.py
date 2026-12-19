"""T-199: offline score of the eta_e = 0.5 A100 512/256 run, the electron-count check of the T-198 gradient response.

Design: notes/marker_qualification.md, "T-199 · Does electron sampling change the gradient response?" (frozen).
One seed per call (--seed 1 or 2, required), numpy only, no runs.  Labels: L = T-193 (A100 512/256, flat),
H = T-194 (A100 512/512, flat), W = T-198 (A100 512/512, eta_e = 0.5), V = T-199 (A100 512/256, eta_e = 0.5),
V read from logs/t199/seed<s>.

Revalidation.  t198_score.score is run afresh (it re-scores T-194 against the saved file, which re-scores T-193
against its saved file and the local T-191 run) and must agree with the saved findings/t198_seed<s>.json everywhere
(numbers to 1e-12 relative).  The saved T-194 and T-193 scores are then read by the path and SHA-256 recorded in the
fresh scores, and their numbers are reused: L from T-194, H and W from the fresh T-198 score; H must agree between
the two (both clocks, moments, bands and development records).  The L and W run.json and platform.json files must
match the recorded series and diagnostics digests, start records, config checks, versions and elapsed times.

Checks on V (any failure: exit 2, nothing written).
  run.json: W's top-level keys; test, combo, n_steps, diag_every, n_samples and dt exactly L's; complete, seed,
     512 ions, 256 electrons.  config equal to L's key by key with exact type and value except eta_e (float 0.5);
     eta_i float 0.0.  config_changes as L's (n_ion, n_ele, t_end; eta_e / eta_i may be added, each equal to
     config, as T-198); config_check exactly {identical: true, reference: "T-193 seed<s> A100"}; every call on L's
     start device; calls = devices; wall time finite and positive.
  matched_start: exactly the T-198 W keys (passed, seed, ion_ppc, electron_ppc, device, recipe, ions/electrons/
     weights/arrays_sha256, experiment, gpu_vs_flat, cpu_relative, reference_ions_sha256, control_sha256,
     xi_max_error).  passed, seed, 512/256, device as L and W, recipe T-167, experiment T-199.  Ion and ion weight
     hashes equal W's exactly; ion hash differs from L's; reference_ions_sha256 equals L's ion hash; electron
     hash equals L's; control_sha256 equals L's arrays_sha256; xi_max_error in [0, 1e-12); gpu_vs_flat and
     cpu_relative {phi, db, e} each in [0, 1e-5).  Field archive present with its digest.
  state.json complete with the same start record; series and diagnostics as T-191 (shapes, 1001 samples, band
     and anchor closures).  Series and diagnostics digests of L, H, W, V and the local T-191 run all distinct.
  platform.json: W's keys, test T-199, versions equal to L's and W's (same A100 and stack), sources equal to
     run.json sources, lhd_box2d.py and t191_diag.py hashes equal L's, H's and W's, elapsed as T-193.

Comparison on both clocks (fixed steps 488 x 87 .. 767 x 87, 280 samples, primary; each run's own peak +
[30, 130], secondary, reported whatever the development flags).  For D, qe, qi, ge, qe - ge and their total,
electric and magnetic parts: L, H, W, V, W - H, V - L, the raw interaction (W - H) - (V - L), the normalised
changes (W - H)/qe_H and (V - L)/qe_L (qe = flat total qe on the same clock) and their difference; sign
reversals ((W - H)(V - L) < 0).  Particle, anchor and storage moments and signed |m_y| band means the same way
(raw).  Wall and VM elapsed costs.

Forecasts for this seed, fixed clock only, strict, scored separately, no pooling:
  qe_normalised_difference_lt_010: |(W - H)/qe_H - (V - L)/qe_L| < 0.10 for qe;
  reduced_normalised_difference_lt_010: the same for R = qe - ge (normalised by flat qe);
  a non-positive flat qe_H or qe_L is INCONCLUSIVE.  The same calculation at matched age is shown, not scored.
A sign reversal or a normalised difference reaching 0.10 on either clock marks the response sensitive to sampling.
Agreement says nothing about residual ion bias or extrapolation; no production use of 512/256, no net heating claim.

Output findings/t199_seed<s>.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-199 score" --expect-seconds 300 -- scripts/t199_score.py --seed 1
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
import t198_score as t198

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
TEST = "T-199"
SEEDS = t191.SEEDS
IONS, LOW = t191.IONS, t191.ELECTRONS
SOURCES = t193.SOURCES
ETA_E, ETA_I = t198.ETA_E, t198.ETA_I
XI_LIMIT = t198.XI_LIMIT
START_KEYS, HASHES = t198.START_KEYS, t198.HASHES
LIMIT = 0.10
FORECASTS = (("qe_normalised_difference_lt_010", "qe"), ("reduced_normalised_difference_lt_010", "qe_minus_ge"))
LABELS = ("L", "H", "W", "V")
exact, agree = t194.exact, t194.agree


# ------------------------------------------------------------------------------------------------- inputs

def read_saved(root, info, test, seed):
    """A saved score by the path and digest a fresher score recorded for it."""
    try:
        p = root / info["path"]
        raw = p.read_bytes()
        if sc.sha_bytes(raw) != info["sha256"]:
            raise Invalid(f"{info['path']} changed after revalidation")
        obj = json.loads(raw)
    except (KeyError, TypeError, OSError, ValueError) as e:
        raise Invalid(f"saved {test} score unreadable: {e}") from e
    if not isinstance(obj, dict) or obj.get("test") != test or not exact(obj.get("seed"), seed):
        raise Invalid(f"{info['path']} is not the saved {test} score for seed {seed}")
    return obj, {"path": info["path"], "sha256": info["sha256"]}


def revalidate(root, seed):
    """Fresh T-198 (with its T-194, T-193 and T-191 chain) equal to the saved T-198; saved T-194 and T-193 by digest."""
    p = root / "findings" / f"t198_seed{seed}.json"
    saved = sc.read_json(p, f"T-198 seed {seed}")
    if saved.get("test") != "T-198" or not exact(saved.get("seed"), seed):
        raise Invalid(f"findings/t198_seed{seed}.json is not the saved T-198 score for seed {seed}")
    info = {"path": f"findings/t198_seed{seed}.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t198.score(root, seed), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-198 seed {seed} re-score differs from the saved file at {bad[:5]}")
    s194, i194 = read_saved(root, fresh["inputs"]["t194_saved_score"], "T-194", seed)
    s193, i193 = read_saved(root, s194["inputs"]["t193_saved_score"], "T-193", seed)
    return fresh, s194, s193, {"t198_saved_score": info, "t194_saved_score": i194, "t193_saved_score": i193}


def same_h(s194, s198):
    """H appears in both saved scores: its numbers must agree on every clock."""
    pairs = [("fixed means", s194["primary"]["comparison"], s198["primary"]["comparison"], "H"),
             ("fixed moments", s194["primary"]["diagnostics"], s198["primary"]["diagnostics"], None),
             ("development record", s194["secondary"]["development"], s198["secondary"]["development"], None)]
    a2, b2 = s194["secondary"].get("comparison"), s198["secondary"].get("comparison")
    if a2 is not None and b2 is not None:
        pairs += [("development means", a2, b2, "H"),
                  ("development moments", s194["secondary"]["diagnostics"], s198["secondary"]["diagnostics"], None),
                  ("development window", s194["secondary"]["windows"], s198["secondary"]["windows"], None)]
    for what, a, b, cell in pairs:
        if cell:
            x = {q: {c: a[q][c][cell] for c in a[q]} for q in a}
            y = {q: {c: b[q][c][cell] for c in b[q]} for q in b}
        else:
            x, y = a["H"], b["H"]
        bad = agree(x, y)
        if bad:
            raise Invalid(f"H {what} differ between the T-194 and T-198 scores at {bad[:5]}")


def read_run(root, sub, seed, label, rec, plat_ref):
    """run.json and platform.json of an already scored run, tied to the digests its score recorded."""
    d = root / "logs" / sub / f"seed{seed}"
    meta = sc.read_json(d / "run.json", f"{label} run.json")
    plat = sc.read_json(d / "platform.json", f"{label} platform.json")
    for k in ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start"):
        if meta.get(k) != rec.get(k):
            raise Invalid(f"{label}: run.json {k} differs from its revalidated score")
    el = plat.get("elapsed")
    if (plat.get("versions") != plat_ref["versions"] or type(el) not in (int, float)
            or float(el) != plat_ref["elapsed"]):
        raise Invalid(f"{label}: platform.json differs from its revalidated score")
    return meta, plat


def check_start(ms, seed, lms, wms, start_dir):
    if not isinstance(ms, dict):
        raise Invalid("V matched_start missing")
    if set(ms) != set(START_KEYS) or set(ms) != set(wms):
        raise Invalid(f"V matched_start keys differ from the T-198 record: {sorted(set(ms) ^ set(START_KEYS))}")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", LOW), ("recipe", "T-167"),
                 ("experiment", TEST), ("device", lms["device"]), ("device", wms["device"])):
        if not sc.t172._same(ms[k], v):
            raise Invalid(f"V matched_start {k} = {ms[k]!r}, expected {v!r}")
    t191.hex64(ms, HASHES, "V matched_start")
    if ms["ions_sha256"] == lms["ions_sha256"]:
        raise Invalid("V ions equal L's: the initial_xi orbit shift is not in the start")
    for k, ref, rk in (("ions_sha256", wms, "ions_sha256"), ("weights_sha256", wms, "weights_sha256"),
                       ("reference_ions_sha256", lms, "ions_sha256"), ("electrons_sha256", lms, "electrons_sha256"),
                       ("weights_sha256", lms, "weights_sha256"), ("control_sha256", lms, "arrays_sha256")):
        if ms[k] != ref[rk]:
            raise Invalid(f"V {k} differs from {'W' if ref is wms else 'L'} {rk}")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"V xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_flat")}
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"V initial field archive {p.name} missing or altered")
    return {"changed": ["ions"], "ions_equal_W": True, "weights_equal_W": True, "ions_differ_from_L": True,
            "reference_ions_equal_L": True, "electrons_equal_L": True, "weights_equal_L": True,
            "control_equal_L_arrays": True, "start_archive_equal_to_L": ms["arrays_sha256"] == lms["arrays_sha256"],
            "start_archive_equal_to_W": ms["arrays_sha256"] == wms["arrays_sha256"], "xi_max_error": xi, **rel}


def load_v(root, seed, lmeta, lplat, wmeta, wplat, src_ref, taken):
    d = root / "logs" / "t199" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", "V run.json")
    state = sc.read_json(d / "state.json", "V state.json")
    plat = sc.read_json(d / "platform.json", "V platform.json")
    lms, wms = lmeta["matched_start"], wmeta["matched_start"]
    try:
        for what, a, b in (("run.json", meta, wmeta), ("platform.json", plat, wplat)):
            if set(a) != set(b):
                raise Invalid(f"V {what} keys differ from W's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", lmeta["test"]), ("combo", lmeta["combo"]), ("complete", True),
                     ("n_steps", lmeta["n_steps"]), ("diag_every", lmeta["diag_every"]),
                     ("n_samples", lmeta["n_samples"]), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", LOW),
                     ("dt", lmeta["dt"])):
            if not exact(meta[k], v):
                raise Invalid(f"V: {k} = {meta[k]!r}, expected {v!r}")
        cfg, lcfg = meta["config"], lmeta["config"]
        diff = sorted(k for k in set(cfg) | set(lcfg) if k not in cfg or k not in lcfg or not exact(cfg[k], lcfg[k]))
        if diff != ["eta_e"] or not exact(cfg["eta_e"], ETA_E) or not exact(cfg["eta_i"], ETA_I):
            raise Invalid(f"V: config differs from L in {diff} (expected only eta_e = {ETA_E}, eta_i = {ETA_I})")
        ch, lch = meta["config_changes"], lmeta["config_changes"]
        if (not isinstance(ch, dict) or not set(lch) <= set(ch) <= set(lch) | {"eta_e", "eta_i"}
                or not all(exact(ch[k], cfg[k]) for k in ch) or not all(exact(ch[k], lch[k]) for k in lch)):
            raise Invalid("V: config_changes differ from L's other than an added eta_e / eta_i")
        want = {"identical": True, "reference": f"T-193 seed{seed} A100"}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"V: config_check {meta['config_check']!r}, expected {want!r}")
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == lms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"V: devices {devs!r} not all {lms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"V: wall_seconds {wall!r}")
        start = check_start(meta["matched_start"], seed, lms, wms, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("V: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] in taken:
                raise Invalid(f"V: {k} missing or equal to an existing L, H, W or local T-191 archive")
        if meta["series_sha256"] == meta["diagnostics_sha256"]:
            raise Invalid("V: series and diagnostics digests coincide")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("V: platform.json sources differ from run.json sources")
        hashes = {n: t193.source_hash(src, n, "V sources") for n in SOURCES}
        for lab, ref in src_ref.items():
            if hashes != ref:
                raise Invalid(f"V: solver or recorder source hash differs from {lab}")
        el = plat["elapsed"]
        if plat["test"] != TEST:
            raise Invalid(f"V: platform.json test {plat['test']!r}")
        if plat["versions"] != lplat["versions"] or plat["versions"] != wplat["versions"]:
            raise Invalid("V: platform versions differ from L or W (not the same A100 and stack)")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"V: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"V: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"V: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "V")
    diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "V")
    return {"combo": meta["combo"], "g": g, "steps": sc.STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "V"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": meta["matched_start"], "start": start, "sources": hashes,
            "config": {"eta_e": cfg["eta_e"], "eta_i": cfg["eta_i"]},
            "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def cells(cmp, label):
    return {q: {c: cmp[q][c][label] for c in cmp[q]} for q in cmp}


def interaction(m):
    """m: label -> q -> c -> mean.  Signed changes, raw interaction and changes over each flat total qe."""
    shape = {q: set(m["V"][q]) for q in m["V"]}
    for lab in LABELS:
        if {q: set(m[lab][q]) for q in m[lab]} != shape:
            raise Invalid(f"{lab}: quantities or components differ from V's")
    qh, ql = m["H"]["qe"]["total"], m["L"]["qe"]["total"]
    out = {}
    for q in m["V"]:
        out[q] = {}
        for c in m["V"][q]:
            lo, hi, w, v = (float(m[lab][q][c]) for lab in LABELS)
            dw, dv = w - hi, v - lo
            nw = dw / qh if qh != 0 else None
            nv = dv / ql if ql != 0 else None
            out[q][c] = {"L": lo, "H": hi, "W": w, "V": v, "W_minus_H": dw, "V_minus_L": dv,
                         "W_over_H": w / hi if hi != 0 else None, "V_over_L": v / lo if lo != 0 else None,
                         "interaction": dw - dv, "W_minus_H_over_qe_H": nw, "V_minus_L_over_qe_L": nv,
                         "normalised_difference": None if nw is None or nv is None else nw - nv,
                         "sign_reversal": dw * dv < 0}
    return out


def forecasts(inter):
    qh, ql = inter["qe"]["total"]["H"], inter["qe"]["total"]["L"]
    out = {}
    for name, q in FORECASTS:
        e = inter[q]["total"]
        nd = e["normalised_difference"]
        out[name] = {"text": f"|(W - H)/qe_H - (V - L)/qe_L| < {LIMIT:g} for {q}", "qe_H": qh, "qe_L": ql,
                     "W_minus_H": e["W_minus_H"], "V_minus_L": e["V_minus_L"], "interaction": e["interaction"],
                     "W_minus_H_over_qe_H": e["W_minus_H_over_qe_H"], "V_minus_L_over_qe_L": e["V_minus_L_over_qe_L"],
                     "normalised_difference": nd, "abs_normalised_difference": None if nd is None else abs(nd),
                     "sign_reversal": e["sign_reversal"],
                     "verdict": "INCONCLUSIVE" if qh <= 0 or ql <= 0 else ("HIT" if abs(nd) < LIMIT else "MISS")}
    return out


def sensitivity(inter):
    qh, ql = inter["qe"]["total"]["H"], inter["qe"]["total"]["L"]
    rev = sorted(f"{q}/{c}" for q in inter for c in inter[q] if inter[q][c]["sign_reversal"])
    big = sorted(f"{q}/{c}" for q in inter for c in inter[q]
                 if inter[q][c]["normalised_difference"] is not None
                 and abs(inter[q][c]["normalised_difference"]) >= LIMIT)
    per = {}
    for _, q in FORECASTS:
        e = inter[q]["total"]
        reach = None if qh <= 0 or ql <= 0 else abs(e["normalised_difference"]) >= LIMIT
        per[q] = {"sign_reversal": e["sign_reversal"], "normalised_difference": e["normalised_difference"],
                  "reaches_010": reach, "sensitive": True if e["sign_reversal"] or reach else reach}
    return {"sign_reversals": rev, "normalised_difference_ge_010": big, "primary_quantities": per}


def diag_interaction(dl, dh, dw, dv):
    d = {"L": dl, "H": dh, "W": dw, "V": dv}
    out = {}
    for k in t191.REPORTED:
        x = {lab: float(d[lab][k]["mean"]) for lab in LABELS}
        dW, dV = x["W"] - x["H"], x["V"] - x["L"]
        out[k] = {"mean": x, "W_minus_H": dW, "V_minus_L": dV, "interaction": dW - dV, "sign_reversal": dW * dV < 0}
    out["bands_mean"] = {}
    for k in t191.BANDS:
        x = {lab: [float(v) for v in d[lab]["bands_mean"][k]] for lab in LABELS}
        if len({len(v) for v in x.values()}) != 1:
            raise Invalid(f"band {k} lengths differ between runs")
        dW = [w - h for w, h in zip(x["W"], x["H"])]
        dV = [v - lo for v, lo in zip(x["V"], x["L"])]
        out["bands_mean"][k] = {"W_minus_H": dW, "V_minus_L": dV, "interaction": [a - b for a, b in zip(dW, dV)],
                                "sign_reversals_at_abs_my": [i for i, (a, b) in enumerate(zip(dW, dV)) if a * b < 0]}
    return out


def overall(fixed, dev):
    out = {}
    for _, q in FORECASTS:
        flags = [fixed["primary_quantities"][q]["sensitive"],
                 None if dev is None else dev["primary_quantities"][q]["sensitive"]]
        out[q] = True if any(f is True for f in flags) else (None if any(f is None for f in flags) else False)
    return out


def score(root, seed):
    root = Path(root)
    s198, s194, s193, inputs = revalidate(root, seed)
    same_h(s194, s198)
    lmeta, lplat = read_run(root, "t193", seed, "L", s194["runs"]["L"], s194["platform"]["L"])
    wmeta, wplat = read_run(root, "t198", seed, "W", s198["runs"]["W"], s198["platform"]["W"])
    loc = s193["runs"]["L"]
    archives = {f"{lab} {k}": r[k] for lab, r in (("L", s194["runs"]["L"]), ("H", s198["runs"]["H"]),
                                                   ("W", s198["runs"]["W"]), ("local", loc))
                for k in ("series_sha256", "diagnostics_sha256")}
    if len(set(archives.values())) != len(archives):
        raise Invalid(f"duplicate archives among L, H, W and local T-191: {archives}")
    v = load_v(root, seed, lmeta, lplat, wmeta, wplat, {"L": s194["sources"], "W": s198["sources"]},
               set(archives.values()))

    arrays = {k: v["g"][k] for k in comp.KEYS}
    means, ctx = sc.span(v)
    idx = comp.span_index(v["steps"], "V")
    mv = comp.cell_means(arrays, idx, "V")[0]
    comp.check_against(mv, means, "V", "fixed clock")
    pc = {"L": s194["primary"]["comparison"], "H": s198["primary"]["comparison"], "W": s198["primary"]["comparison"]}
    fixed = interaction({**{lab: cells(c, lab) for lab, c in pc.items()}, "V": mv})
    vd = t191.diag_summary(v["diag"], idx)
    pd = {"L": s194["primary"]["diagnostics"]["L"], "H": s198["primary"]["diagnostics"]["H"],
          "W": s198["primary"]["diagnostics"]["W"]}
    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
               "comparison": fixed, "context_V": ctx, "diagnostics_V": vd,
               "diagnostics": diag_interaction(pd["L"], pd["H"], pd["W"], vd),
               "forecasts": forecasts(fixed), "sensitivity": sensitivity(fixed)}

    dev = sc.development(v)
    post = sc.post_stats(v["g"], dev["t_peak"] + sc.POST[0], dev["t_peak"] + sc.POST[1])
    devs = {"L": s194["secondary"]["development"]["L"], "H": s198["secondary"]["development"]["H"],
            "W": s198["secondary"]["development"]["W"], "V": dev}
    secondary = {"clock": "development", "what": "own peak + [30, 130], first 8 x floor(n/8) samples, mean of 8 "
                                                 "block means; reported whatever the development flags",
                 "development": devs,
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in devs.items()}}
    missing = [lab for lab, c in (("L or H (T-194)", s194["secondary"].get("comparison")),
                                  ("H or W (T-198)", s198["secondary"].get("comparison")), ("V", post))
               if c is None]
    if missing:
        secondary.update(comparison=None, reason="post window not covered: " + ", ".join(missing),
                         matched_age_calculation=None, sensitivity=None)
    else:
        pi = comp.post_index(arrays["t"], post["window"], "V")
        sv = comp.cell_means(arrays, pi, "V", comp.block_avg)[0]
        comp.check_against(sv, post, "V", "development clock")
        sc2 = {"L": s194["secondary"]["comparison"], "H": s198["secondary"]["comparison"],
               "W": s198["secondary"]["comparison"]}
        inter = interaction({**{lab: cells(c, lab) for lab, c in sc2.items()}, "V": sv})
        sd = {"L": s194["secondary"]["diagnostics"]["L"], "H": s198["secondary"]["diagnostics"]["H"],
              "W": s198["secondary"]["diagnostics"]["W"]}
        vds = t191.diag_summary(v["diag"], pi)
        secondary.update(
            windows={"L": s194["secondary"]["windows"]["L"], "H": s198["secondary"]["windows"]["H"],
                     "W": s198["secondary"]["windows"]["W"],
                     "V": {"window": post["window"], "n_samples_used": int(len(pi))}},
            comparison=inter, diagnostics_V=vds, diagnostics=diag_interaction(sd["L"], sd["H"], sd["W"], vds),
            matched_age_calculation=dict(forecasts(inter), scored=False), sensitivity=sensitivity(inter))

    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    runs = {"L": s194["runs"]["L"], "H": s198["runs"]["H"], "W": s198["runs"]["W"],
            "V": {k: v[k] for k in keep}}
    plats = {"L": s194["platform"]["L"], "H": s198["platform"]["H"], "W": s198["platform"]["W"], "V": v["platform"]}
    costs = {"L": s194["cost"]["L"], "H": s198["cost"]["H"], "W": s198["cost"]["W"], "V": v["cost"]}
    ends = {"L": s194["record_ends"]["L"], "H": s198["record_ends"]["H"], "W": s198["record_ends"]["W"],
            "V": {k: {"step0": float(v["diag"][k][0]), "end": float(v["diag"][k][-1])} for k in t191.REPORTED}}
    fs = primary["sensitivity"]
    ss = secondary["sensitivity"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "design": "notes/marker_qualification.md, T-199 (frozen)",
           "inputs": {**inputs, "L": f"logs/t193/seed{seed}", "H": f"logs/t194/seed{seed}",
                      "W": f"logs/t198/seed{seed}", "V": f"logs/t199/seed{seed}"},
           "labels": {"L": "A100 512/256, eta_e = 0 (T-193)", "H": "A100 512/512, eta_e = 0 (T-194)",
                      "W": "A100 512/512, eta_e = 0.5 (T-198)",
                      "V": f"A100 512/256, eta_e = {ETA_E:g}, eta_i = {ETA_I:g}, W's ion start, L's electrons, same VM, "
                           "sources and stack"},
           "revalidation": {"t198_fresh_equals_saved": True, "H_equal_in_t194_and_t198": True,
                            "L_and_W_records_match_scores": True},
           "config_differs_L_vs_V_in": ["eta_e"], "config_V": v["config"], "start": v["start"], "sources": v["sources"],
           "platform": plats, "runs": runs,
           "cost": {**costs,
                    "V_over_L_wall": costs["V"]["wall_seconds"] / costs["L"]["wall_seconds"],
                    "W_over_H_wall": costs["W"]["wall_seconds"] / costs["H"]["wall_seconds"],
                    "elapsed": {lab: p["elapsed"] for lab, p in plats.items()},
                    "V_over_L_elapsed": plats["V"]["elapsed"] / plats["L"]["elapsed"],
                    "W_over_H_elapsed": plats["W"]["elapsed"] / plats["H"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": ends, "primary": primary, "secondary": secondary,
           "summary": {"forecasts": {k: e["verdict"] for k, e in primary["forecasts"].items()},
                       "sign_reversals": {"fixed": fs["sign_reversals"],
                                          "development": None if ss is None else ss["sign_reversals"]},
                       "normalised_difference_ge_010": {
                           "fixed": fs["normalised_difference_ge_010"],
                           "development": None if ss is None else ss["normalised_difference_ge_010"]},
                       "response_sensitive_to_sampling": overall(fs, ss)},
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "R = qe_minus_ge = qe - ge", "interaction": "(W - H) - (V - L), raw",
                           "normalised_change": "W - H over flat qe_H, V - L over flat qe_L (total qe, same clock)",
                           "normalised_difference": "(W - H)/qe_H - (V - L)/qe_L",
                           "sign_reversal": "(W - H)(V - L) < 0",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor, storage (ion kinetic energy)"},
           "prediction": "this seed, fixed clock, scored separately for qe and R = qe - ge: |(W - H)/qe_H - "
                         "(V - L)/qe_L| < 0.10, strict; non-positive flat qe INCONCLUSIVE; matched age shown, not "
                         "scored; a sign reversal or a difference reaching 0.10 on either clock marks sampling "
                         "sensitivity",
           "caveat": "screening data on one A100: one draw, no pooling, no intervals; agreement says nothing about "
                     "residual ion bias or extrapolation; no production use of 512/256; flux moments in a periodic "
                     "box, no net heating or confinement claim; work and source are not integrated"}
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
    dst = a.root / "findings" / f"t199_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f = out["primary"]["forecasts"]
    print(TEST, f"seed{a.seed}", {k: (e["normalised_difference"], e["verdict"]) for k, e in f.items()},
          f"sensitive {out['summary']['response_sensitive_to_sampling']}",
          f"wall V/L {out['cost']['V_over_L_wall']:.3f}, elapsed V/L {out['cost']['V_over_L_elapsed']:.3f}",
          flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
