"""T-175: score of the seed 1 species-count factorial (offline, numpy only, no runs).

Design: findings/t161_transport_audit.md, T-175 (frozen).  Runs, ion/electron markers per cell: A = 128/128 (original
T-169 seed 1), B = 256/256 (its partner), I = 256/128, E = 128/256.  A and B come from findings/t174_repeat.json
(t169_s1_m128, t169_s1_m256), recomputed from logs/t145_series/<key>.npz and required to agree.  I and E come from
logs/t175/i256_e128 and logs/t175/i128_e256 (scripts/t175_species_run.py): run.json, state.json, series.npz and the
start/initial-<sha>.npz field archive.

Checks (any failure: exit 2, nothing written).  run.json: test T-175, combo, complete, dt = 0.2/sqrt(3670.48),
n_steps 87,000, diag_every 87, 1001 samples, ppc; config equal key by key to the verified T-172 config
(logs/t172/run.json through t172_phase_score.check_meta, and t172_phase_score.CONFIG) except n_ion = i 96^2,
n_ele = e 96^2 and t_end = 87,000 dt; config_check identical; every call on cuda; matched_start passed, seed 1, this
combination, cuda, sha256 digests, ion weights equal to the T-168 seed1|m<i> value and the T-169 record, initial
field relative L2 against T-169 and against the T-168 CPU reference below 1e-5 for phi, db and e, field archive
present with that digest, state.json complete with the same record.  series.npz: SHA-256 as recorded, keys as
recorded, step 0, 87, ..., 87,000, t = step dt exactly, every 1D series (1001,) finite, W > 0, kys (1001, n_ky)
finite with one k_y = 0 bin.

Primary (scored).  The 280 T-174 timestamps, steps 488 x 87 through 767 x 87 inclusive, rectangular means of
D = (gi + ge)/0.4, qe, qi (anchor, descriptive) and qe - ge (paired, descriptive).  For each quantity: signed
changes I - A, E - A, B - A and the residual (B - A) - (I - A) - (E - A); fractions fi = (I - A)/(B - A),
fe = (E - A)/(B - A), interaction 1 - fi - fe, no clamping.  Two separate verdicts on D and qe only:
  ion_over_electron: fi > fe (strictly) for both D and qe -> HIT, else MISS;
  no_single_species_075: MISS if one species has f >= 0.75 for both D and qe (LAB_RECORD T-175: "neither species
  alone recovers >= 75 % of both gaps"), else HIT.  The stricter per-quantity reading is reported alongside.
B - A = 0 for D or qe: both verdicts INCONCLUSIVE.  Context: k_y = 0 share of the span-mean potential spectrum,
w2i and w2e maxima in the span and over the record, W maximum in the span, T-172 development of each run.

Secondary (separate, not scored).  Peak + [30, 130] with the peak from t172_phase_score.development (its flags
reported) and 8 trimmed blocks (t157_saved_flux.block_mean, as T-169).  A and B use their original T-169 post scores
(findings/t169_matched_score.json); the development peak and a recomputation of those scores are compared with the
saved ones and any mismatch is flagged, not refused.

--ion-only: interim, needs only I; writes findings/t175_ion_only.json with fi and no verdicts.  Default needs both
and writes findings/t175_species_score.json.  One draw: nominates a species for replication, no causal mechanism.

    pythonw scripts/launch.py --slot cpu --name "T-175 species score" --expect-seconds 60 -- scripts/t175_species_score.py
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import re
import sys
import zipfile
from pathlib import Path

import numpy as np

import t157_saved_flux as base
import t172_phase_score as t172

CADENCE, DT = t172.CADENCE, t172.DT
N_END = 1000 * CADENCE
STEPS = np.arange(0, N_END + 1, CADENCE, dtype=np.int64)
N_SAMPLES = len(STEPS)                                  # 1001
FIRST, LAST = 488 * CADENCE, 767 * CADENCE              # 42,456 .. 66,729 inclusive
N_SPAN = (LAST - FIRST) // CADENCE + 1                  # 280
NX = 96
CELLS = NX * NX
RUNS = {"I": (256, 128), "E": (128, 256)}
CONTROLS = {"A": "t169_s1_m128", "B": "t169_s1_m256"}
QUANTS = ("D", "qe", "qi", "qe_minus_ge")
PREDICTED = ("D", "qe")
SPECIES_LIMIT = 0.75
FIELD_LIMIT = 1e-5
CONTROL_TOL = 1e-12
SAVED_TOL = 1e-10
PEAK_TOL = 1e-9
T_TOL = 1e-8
POST = (30.0, 130.0)
SERIES_1D = ("t", "W", "gi", "ge", "qi", "qe", "w2i", "w2e", "phi", "geb", "qeb")
CONFIG_CHANGES = ("n_ion", "n_ele", "t_end")
HEX64 = re.compile(r"^[0-9a-f]{64}$")


class Invalid(Exception):
    pass


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def read_json(path, what):
    if not path.exists():
        raise Invalid(f"{what}: {path} not found")
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except ValueError as e:
        raise Invalid(f"{what}: unreadable: {e}") from e


def quantities(g):
    return {"D": (g["gi"] + g["ge"]) / (2 * t172.D_DRIFT), "qe": g["qe"], "qi": g["qi"],
            "qe_minus_ge": g["qe"] - g["ge"]}


# ------------------------------------------------------------------------------------------------- inputs

def reference(root):
    """Verified T-172 config (exact reference), T-168 ion weights per count, T-169 seed 1 record."""
    meta = read_json(root / "logs" / "t172" / "run.json", "T-172 run.json")
    try:
        t172.check_meta(meta)
    except t172.Invalid as e:
        raise Invalid(f"T-172 reference config: {e}") from e
    t168 = read_json(root / "findings" / "t168_start_fields.json", "T-168")
    t169 = read_json(root / "findings" / "t169_matched_score.json", "T-169")
    try:
        if t168["device"] != "cpu" or not t168["flags"]["all_predictions_pass"]:
            raise Invalid("T-168 reference failed")
        seed1 = t169["pairs"]["seed1"]
        weights = {}
        for p in (128, 256):
            w = t168["settings"][f"seed1|m{p}"]["sha256"]["ion_weights"]
            info = seed1["matched_start"][str(p)]
            if not info.get("passed") or info.get("weights_sha256") != w:
                raise Invalid(f"T-169 seed 1 m{p} start inconsistent with T-168")
            weights[p] = w
    except (KeyError, TypeError) as e:
        raise Invalid(f"T-168/T-169 reference incomplete: {e}") from e
    if weights[128] != t172.MATCHED["weights_sha256"]:
        raise Invalid("T-168 seed1|m128 weights differ from the T-172 record")
    return {"config": meta["config"], "weights": weights, "t169": seed1}


def check_config(cfg, ref, ions, electrons, *, seed=1):
    if not isinstance(cfg, dict) or set(cfg) != set(ref):
        raise Invalid(f"config keys differ from T-172: {sorted(set(cfg or {}) ^ set(ref))}")
    diff = sorted(k for k in ref if not t172._same(cfg[k], ref[k]) and cfg[k] != ref[k])
    if not set(diff) <= set(CONFIG_CHANGES) | ({"rng_seed"} if seed == 2 else set()):
        raise Invalid(f"config differs from T-172 in {diff}")
    for k, v in t172.CONFIG.items():
        if k == "rng_seed":
            v = seed
        if k not in ("n_ion", "n_ele") and not t172._same(cfg.get(k), v):
            raise Invalid(f"config {k} = {cfg.get(k)!r}, expected {v!r}")
    if cfg.get("n_ion") != ions * CELLS or cfg.get("n_ele") != electrons * CELLS:
        raise Invalid(f"markers {cfg.get('n_ion')}/{cfg.get('n_ele')}, expected {ions * CELLS}/{electrons * CELLS}")
    if not (isinstance(cfg.get("t_end"), float) and math.isclose(cfg["t_end"], N_END * DT, rel_tol=1e-12, abs_tol=0)):
        raise Invalid(f"t_end {cfg.get('t_end')!r} != {N_END} dt")
    if cfg.get("diag_every") != CADENCE or not t172._same(cfg.get("rng_seed"), seed):
        raise Invalid("diag_every or rng_seed changed")
    return diff


def check_start(ms, ions, electrons, weights, start_dir, *, seed=1):
    if not isinstance(ms, dict):
        raise Invalid("matched_start missing")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", ions), ("electron_ppc", electrons)):
        if not t172._same(ms.get(k), v):
            raise Invalid(f"matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    if not str(ms.get("device", "")).startswith("cuda"):
        raise Invalid(f"matched_start device {ms.get('device')!r} is not cuda")
    for k in ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256"):
        if not isinstance(ms.get(k), str) or not HEX64.match(ms[k]):
            raise Invalid(f"matched_start {k} missing or malformed")
    if ms["weights_sha256"] != weights[ions]:
        raise Invalid(f"ion weights differ from T-168 seed{seed}|m{ions}")
    for k in ("t169_relative", "cpu_relative"):
        rel = ms.get(k)
        if (not isinstance(rel, dict) or set(rel) != {"phi", "db", "e"}
                or not all(type(v) in (int, float) and math.isfinite(v) and 0 <= v < FIELD_LIMIT
                           for v in rel.values())):
            raise Invalid(f"matched_start {k} missing or not below {FIELD_LIMIT}: {rel!r}")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"initial field archive {p.name} missing or altered")


def load_series(path, digest, keys):
    raw = path.read_bytes() if path.exists() else None
    if raw is None:
        raise Invalid(f"{path} not found")
    if sha_bytes(raw) != digest:
        raise Invalid(f"{path.parent.name}: series_sha256 mismatch")
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            if sorted(f.files) != sorted(keys or []):
                raise Invalid(f"{path.parent.name}: series keys {sorted(f.files)} != recorded {keys}")
            z = {k: np.asarray(f[k]) for k in f.files}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{path.parent.name}: series unreadable: {e}") from e
    return z


def check_series(z, dt, name):
    if z["step"].dtype.kind not in "iu" or not np.array_equal(z["step"], STEPS):
        raise Invalid(f"{name}: steps are not 0, 87, ..., {N_END}")
    out = {"step": STEPS}
    for k in SERIES_1D:
        a = z[k]
        if a.dtype.kind not in "fiu" or a.shape != (N_SAMPLES,):
            raise Invalid(f"{name}: {k} has shape {a.shape}, expected ({N_SAMPLES},)")
        a = a.astype(np.float64)
        if not np.all(np.isfinite(a)):
            raise Invalid(f"{name}: {k} not finite")
        out[k] = a
    if not np.array_equal(out["t"], STEPS * dt):
        raise Invalid(f"{name}: t != step dt")
    if np.any(out["W"] <= 0):
        raise Invalid(f"{name}: W not positive")
    kys, ky = np.asarray(z["kys"], dtype=np.float64), np.asarray(z["ky"], dtype=np.float64)
    if (ky.ndim != 1 or kys.shape != (N_SAMPLES, len(ky)) or not np.all(np.isfinite(kys))
            or not np.all(np.isfinite(ky)) or np.count_nonzero(ky == 0) != 1):
        raise Invalid(f"{name}: kys {kys.shape} / ky {ky.shape} invalid or without one k_y = 0 bin")
    out["kys"], out["ky"] = kys, ky
    return out


def load_t175(root, label, ref):
    ions, electrons = RUNS[label]
    combo = f"i{ions}_e{electrons}"
    d = root / "logs" / "t175" / combo
    meta = read_json(d / "run.json", f"T-175 {combo}")
    state = read_json(d / "state.json", f"T-175 {combo} state")
    try:
        for k, v in (("test", "T-175"), ("combo", combo), ("complete", True), ("n_steps", N_END),
                     ("diag_every", CADENCE), ("n_samples", N_SAMPLES), ("ion_ppc", ions),
                     ("electron_ppc", electrons)):
            if not t172._same(meta.get(k), v):
                raise Invalid(f"{combo}: {k} = {meta.get(k)!r}, expected {v!r}")
        dt = meta.get("dt")
        if not isinstance(dt, float) or not math.isclose(dt, DT, rel_tol=1e-12, abs_tol=0):
            raise Invalid(f"{combo}: dt {dt!r} != 0.2/sqrt(3670.48)")
        diff = check_config(meta.get("config"), ref["config"], ions, electrons)
        ch = meta.get("config_changes")
        if (not isinstance(ch, dict) or ch.get("n_ion") != ions * CELLS or ch.get("n_ele") != electrons * CELLS
                or not t172._same(ch.get("t_end"), meta["config"]["t_end"])):
            raise Invalid(f"{combo}: config_changes inconsistent")
        cc = meta.get("config_check")
        if not isinstance(cc, dict) or cc.get("identical") is not True:
            raise Invalid(f"{combo}: config_check not identical")
        devs = meta.get("devices")
        if (not isinstance(devs, list) or not devs or not all(str(x).startswith("cuda") for x in devs)
                or meta.get("calls") != len(devs)):
            raise Invalid(f"{combo}: devices {devs!r} not all cuda or calls inconsistent")
        check_start(meta.get("matched_start"), ions, electrons, ref["weights"], d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid(f"{combo}: state.json not complete or start record differs")
        if not isinstance(meta.get("series_sha256"), str):
            raise Invalid(f"{combo}: series_sha256 missing")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"{combo}: run.json incomplete: {e}") from e
    z = load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"{combo}: series keys missing {missing}")
    g = check_series(z, dt, combo)
    return {"label": label, "combo": combo, "ion_ppc": ions, "electron_ppc": electrons, "g": g,
            "steps": STEPS, "series_sha256": meta["series_sha256"], "config_differs_from_t172_in": diff,
            "devices": devs, "calls": meta["calls"], "matched_start": meta["matched_start"]}


def load_t145(root, key):
    p = root / "logs" / "t145_series" / (base.safe_name(key) + ".npz")
    if not p.exists():
        raise Invalid(f"{key}: series {p.name} not found")
    try:
        with np.load(p, allow_pickle=False) as f:
            z = {k: np.asarray(f[k], dtype=np.float64) for k in f.files
                 if k in ("t", "W", "gi", "ge", "qi", "qe", "w2i", "w2e", "kys", "ky")}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{key}: series unreadable: {e}") from e
    if any(k not in z for k in ("t", "W", "gi", "ge", "qi", "qe")):
        raise Invalid(f"{key}: series lacks t, W or fluxes")
    t = z["t"]
    if t.ndim != 1 or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise Invalid(f"{key}: time axis not finite and increasing")
    want = np.arange(0, LAST + 1, CADENCE, dtype=np.int64)
    if len(t) < len(want) or not np.array_equal(np.rint(t[:len(want)] / DT).astype(np.int64), want) \
            or np.max(np.abs(t[:len(want)] - want * DT)) > T_TOL:
        raise Invalid(f"{key}: saved steps are not 0, 87, ..., {LAST}")
    for k in ("W", "gi", "ge", "qi", "qe", "w2i", "w2e"):
        if k in z and (z[k].shape != t.shape or not np.all(np.isfinite(z[k]))):
            raise Invalid(f"{key}: {k} short or not finite")
    if np.any(z["W"] <= 0):
        raise Invalid(f"{key}: W not positive")
    if "kys" in z and "ky" in z and (z["kys"].shape != (len(t), len(z["ky"])) or np.count_nonzero(z["ky"] == 0) != 1):
        z.pop("kys"), z.pop("ky")
    return {"g": z, "steps": np.rint(t / DT).astype(np.int64), "key": key}


# ------------------------------------------------------------------------------------------------ primary

def span(run):
    st = run["steps"]
    i0 = int(np.searchsorted(st, FIRST))
    sl = slice(i0, i0 + N_SPAN)
    s = st[sl]
    if len(s) != N_SPAN or s[0] != FIRST or s[-1] != LAST or np.any(np.diff(s) != CADENCE):
        raise Invalid(f"{run.get('combo', run.get('key'))}: span not on the 87-step grid")
    g = run["g"]
    q = quantities({k: g[k][sl] for k in ("gi", "ge", "qi", "qe")})
    if any(v.shape != (N_SPAN,) or not np.isfinite(v).all() for v in q.values()):
        raise Invalid("expected 280 finite values for each primary moment")
    ctx = {"W_span_max": float(np.max(g["W"][sl]))}
    for s_ in ("w2i", "w2e"):
        ctx[f"{s_}_max"] = ({"span": float(np.max(g[s_][sl])), "record": float(np.max(g[s_]))}
                            if s_ in g else None)
    if "kys" in g:
        k = g["kys"][sl].mean(axis=0)
        tot = float(k.sum())
        ctx["ky0_fraction"] = float(k[int(np.nonzero(g["ky"] == 0)[0][0])] / tot) if tot > 0 else None
    else:
        ctx["ky0_fraction"] = None
    return {k: float(np.mean(v)) for k, v in q.items()}, ctx


def controls(root):
    t174 = read_json(root / "findings" / "t174_repeat.json", "T-174")
    try:
        if t174["span"]["steps"] != [FIRST, LAST] or t174["span"]["n_samples"] != N_SPAN:
            raise Invalid("T-174 span differs from steps 42,456..66,729 (280)")
        out = {}
        for lab, name in CONTROLS.items():
            saved = {k: float(t174["runs"][name]["means"][k]) for k in QUANTS}
            run = load_t145(root, t174["keys"][name])
            means, ctx = span(run)
            for k in QUANTS:
                if not np.isfinite(saved[k]) or abs(means[k] - saved[k]) > CONTROL_TOL * max(abs(saved[k]), 1e-300):
                    raise Invalid(f"{lab}: recomputed {k} {means[k]!r} != T-174 {saved[k]!r}")
            out[lab] = {"source": name, "key": t174["keys"][name], "means": saved, "context": ctx, "run": run,
                        "t174_development": t174.get("development", {}).get(name)}
    except (KeyError, TypeError, ValueError) as e:
        raise Invalid(f"T-174 controls incomplete: {e}") from e
    return out


def fractions(m, labels):
    out = {}
    for k in QUANTS:
        a, b = m["A"][k], m["B"][k]
        den = b - a
        r = {"B_minus_A": den}
        for lab in labels:
            r[f"{lab}_minus_A"] = m[lab][k] - a
            r[f"{lab}_over_A_minus_1"] = m[lab][k] / a - 1 if a != 0 else None
            r[f"f{lab.lower()}"] = (m[lab][k] - a) / den if den != 0 else None
        if labels == ("I", "E"):
            r["residual_B_minus_A_minus_both"] = den - r["I_minus_A"] - r["E_minus_A"]
            r["interaction"] = 1 - r["fi"] - r["fe"] if den != 0 else None
        if k == "qe_minus_ge":
            r["changes_over_abs_A_qe"] = ({f"{lab}_minus_A": r[f"{lab}_minus_A"] / abs(m["A"]["qe"])
                                           for lab in ("B", *labels)} if m["A"]["qe"] != 0 else None)
        out[k] = r
    return out


def verdicts(fr):
    vals = {k: {"fi": fr[k]["fi"], "fe": fr[k]["fe"]} for k in PREDICTED}
    if any(v is None for q in vals.values() for v in q.values()):
        return {"ion_over_electron": {"verdict": "INCONCLUSIVE", "reason": "B - A = 0", "values": vals},
                "no_single_species_075": {"verdict": "INCONCLUSIVE", "reason": "B - A = 0", "values": vals}}
    ion = all(vals[k]["fi"] > vals[k]["fe"] for k in PREDICTED)
    reach = {s: all(vals[k][s] >= SPECIES_LIMIT for k in PREDICTED) for s in ("fi", "fe")}
    strict = all(vals[k][s] < SPECIES_LIMIT for k in PREDICTED for s in ("fi", "fe"))
    return {"ion_over_electron": {"text": "fi > fe for both D and qe", "verdict": "HIT" if ion else "MISS",
                                  "values": vals},
            "no_single_species_075": {"text": "no species alone has f >= 0.75 for both D and qe",
                                      "verdict": "MISS" if any(reach.values()) else "HIT",
                                      "species_reaching_on_both": reach, "threshold": SPECIES_LIMIT,
                                      "stricter_reading_all_below_075": strict, "values": vals}}


# ---------------------------------------------------------------------------------------------- secondary

def post_stats(g, t0, t1):
    t = g["t"]
    if t0 < t[0] - T_TOL or t1 > t[-1] + T_TOL:
        return None
    sel = (t >= t0) & (t <= t1)
    n = int(np.count_nonzero(sel))
    if n < 2 * base.N_BLOCKS:
        return None
    s = {k: g[k][sel] for k in ("gi", "ge", "qi", "qe")}
    out = {"window": [float(t0), float(t1)], "n_samples": n}
    m, e = base.block_mean(0.5 * (s["gi"] + s["ge"]))
    out["D"], out["D_err"] = m / t172.D_DRIFT, e / t172.D_DRIFT
    for k in ("qe", "qi"):
        out[k], out[k + "_err"] = base.block_mean(s[k])
    out["qe_minus_ge"], out["qe_minus_ge_err"] = base.block_mean(s["qe"] - s["ge"])
    return out


def development(run):
    g = run["g"]
    return t172.development(run["steps"], g["t"], g["W"])


def secondary(ctl, new, ref):
    saved = {"A": ref["t169"]["m128"], "B": ref["t169"]["m256"]}
    posts, devs, flags, checks = {}, {}, {}, {}
    for lab in ("A", "B"):
        s = saved[lab]
        dev = development(ctl[lab]["run"])
        devs[lab] = dev
        flags[lab] = s.get("flags")
        peak_ok = abs(dev["t_peak"] - s["peak"]) <= PEAK_TOL * max(1.0, abs(s["peak"]))
        rec = post_stats(ctl[lab]["run"]["g"], s["peak"] + POST[0], s["peak"] + POST[1])
        rel = None
        if rec is not None:
            rel = max(abs(rec[k] - s["post"][k]) / max(abs(s["post"][k]), 1e-300)
                      for k in ("D", "qe", "qi", "qe_minus_ge"))
        checks[lab] = {"saved_peak": s["peak"], "development_peak": dev["t_peak"], "peak_consistent": peak_ok,
                       "recomputed_post": rec, "max_relative_difference_vs_saved": rel,
                       "post_consistent": rel is not None and rel <= SAVED_TOL}
        posts[lab] = {k: s["post"][k] for k in ("D", "D_err", "qe", "qe_err", "qi", "qi_err", "qe_minus_ge",
                                                "qe_minus_ge_err", "window")}
    for lab, run in new.items():
        dev = development(run)
        devs[lab] = dev
        posts[lab] = post_stats(run["g"], dev["t_peak"] + POST[0], dev["t_peak"] + POST[1])
    labels = tuple(new)
    mismatch = [f"{lab}: {w}" for lab in ("A", "B") for w, ok in (("peak", checks[lab]["peak_consistent"]),
                                                                    ("post scores", checks[lab]["post_consistent"]))
                if not ok]
    out = {"window": "peak + [30, 130], peak by t172_phase_score.development; 8 trimmed blocks (T-169 convention)",
           "development": devs, "original_flags": flags, "posts": posts, "original_reference_checks": checks,
           "original_reference_mismatch": mismatch or None}
    if any(posts[lab] is None for lab in labels):
        out["fractions"] = None
        out["reason"] = "post window not covered: " + ", ".join(lab for lab in labels if posts[lab] is None)
        return out
    m = {lab: {k: posts[lab][k] for k in QUANTS} for lab in ("A", "B", *labels)}
    fr = fractions(m, labels)
    out["fractions"] = fr
    if labels == ("I", "E"):
        v = verdicts(fr)
        out["descriptive_same_criteria_not_scored"] = {k: x["verdict"] for k, x in v.items()}
    return out


# ------------------------------------------------------------------------------------------------- driver

def analyse(root, ion_only=False):
    root = Path(root)
    ref = reference(root)
    ctl = controls(root)
    labels = ("I",) if ion_only else ("I", "E")
    new = {lab: load_t175(root, lab, ref) for lab in labels}
    if not ion_only and new["I"]["series_sha256"] == new["E"]["series_sha256"]:
        raise Invalid("I and E series are identical")
    m, ctx = {lab: ctl[lab]["means"] for lab in ("A", "B")}, {lab: ctl[lab]["context"] for lab in ("A", "B")}
    for lab, run in new.items():
        m[lab], ctx[lab] = span(run)
    fr = fractions(m, labels)
    primary = {"span": {"steps": [FIRST, LAST], "t": [FIRST * DT, LAST * DT], "n_samples": N_SPAN,
                        "stride": CADENCE},
               "means": m, "changes_and_fractions": fr, "context": ctx,
               "development": {lab: development(run) for lab, run in new.items()}}
    primary["development"].update({lab: ctl[lab]["t174_development"] for lab in ("A", "B")})
    if ion_only:
        primary["verdicts"] = None
    else:
        primary["verdicts"] = verdicts(fr)
    runs = {lab: {k: run[k] for k in ("combo", "ion_ppc", "electron_ppc", "series_sha256", "devices", "calls",
                                      "matched_start", "config_differs_from_t172_in")} for lab, run in new.items()}
    out = {"test": "T-175", "what": __doc__.strip().splitlines()[0], "interim_ion_only": bool(ion_only),
           "design": "findings/t161_transport_audit.md, T-175 (frozen)",
           "labels": {"A": "128/128 T-169 seed 1", "B": "256/256 T-169 seed 1", "I": "256/128", "E": "128/256"},
           "controls": {lab: {"source": ctl[lab]["source"], "key": ctl[lab]["key"]} for lab in ("A", "B")},
           "runs": runs, "primary": primary, "secondary": secondary(ctl, new, ref),
           "caveat": "one draw at seed 1; nominates a species for replication, no causal noise mechanism; "
                     "GPU reductions can differ between runs"}
    if not ion_only:
        out["prediction"] = ("ion_over_electron: fi > fe for D and qe; no_single_species_075: no species alone "
                             "f >= 0.75 on both D and qe; scored separately on the T-174 clock")
    return t172.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--ion-only", action="store_true", help="interim: I only, no joint verdicts")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, ion_only=a.ion_only)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError) as e:
        print(f"T-175: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t175_ion_only.json" if a.ion_only else "t175_species_score.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    fr = out["primary"]["changes_and_fractions"]
    print("T-175", {k: {f: fr[k].get(f) for f in ("fi", "fe", "interaction")} for k in PREDICTED}, flush=True)
    if out["primary"]["verdicts"]:
        print("verdicts", {k: v["verdict"] for k, v in out["primary"]["verdicts"].items()}, flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
