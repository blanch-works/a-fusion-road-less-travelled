"""T-191: offline score of the 512/256 marker-count screen against the T-169 256/256 control (numpy only, no runs).

Design: notes/marker_qualification.md, "T-190 and T-191 screening order".  For each seed separately the new run
N = 512/256 (logs/t191/seed<s>_i512_e256, scripts/t191_counts.py) is compared with B = the T-169 fixed m256 run of the
same seed, the control already used by T-175 (seed 1) and T-182 (seed 2).  No pooling across seeds.

Checks (any failure: exit 2, nothing written).
  B: key from T-169 pairs seed<s> equal to T-174 and T-176 keys of t169_s<s>_m256; T-169 m256 start passed with the
     T-168 seed<s>|m256 ion weights; T-174 span means recomputed from logs/t145_series (relative 1e-12); archive
     SHA-256 and magnetic ge, qe means equal to T-176.  T-169 post scores recomputed at the saved peak: a mismatch is
     flagged, not refused (T-175/T-182 convention).
  N: run.json test T-191, combo, complete, dt, 87,000 steps, cadence 87, 1001 samples, seed, 512/256; config equal to
     the verified T-172 config except n_ion, n_ele, t_end (and rng_seed for seed 2); config_changes exactly those
     three; config_check identical with the T-175/T-182 unit keys for this seed; every call on cuda; wall
     time finite and positive.  matched_start passed, this seed and count, recipe T-167, ions and ion weights equal
     to T-190 seed<s>|m512 (all T-190 flags passed), electrons equal to E of T-175 (seed 1) or T-182 (seed 2), GPU
     fields within 1e-5 of the T-190 CPU start and within 1e-2 of T-169 m256, field archive present with its digest;
     state.json complete with the same record.  series.npz and diagnostics.npz hashes and keys as recorded, steps
     0, 87, ..., 87,000 in both, series as T-175; diagnostics finite with six signed |m_y| band arrays (1001, 49),
     five moments (1001,), ni and ne complex (1001, 1636), shapes and dtypes as recorded.  Every signed band sum
     equals its series per sample (gi, qi, ge_E + ge_B = ge, ge_B = geb, qe_E + qe_B = qe, qe_B = qeb) and the
     anchor moment equals qi, within 1e-12 + 1e-5 x (sum of absolute band values) of that sample.

Primary: steps 488 x 87 .. 767 x 87 (280 samples), rectangular means.  Secondary: peak + [30, 130], development peak
of N, saved T-169 peak for B, first 8 x floor(n/8) samples (T-182 convention).  On both: D = (gi + ge)/0.4, qe, qi,
qe - ge, ge, with electric (total - magnetic) and magnetic parts of ge, qe and qe - ge; N, B, N - B and N/B.
N only: particle, anchor and storage (T-187) at the window ends and record ends with window means, and window means
of the six signed |m_y| band spectra.  Work and source are point samples at cadence 87 and are not integrated here.

Forecasts per draw, fixed clock only, strict, scored separately: D_ratio_gt_1 (N/B > 1 for D) and qe_ratio_gt_110
(N/B > 1.10 for qe).  A non-positive control mean makes that forecast INCONCLUSIVE.  Screening data: no pooling and no
qualification of the higher count.

--seed1-only: seed 1 only, findings/t191_seed1.json.  Default: both seeds, findings/t191_score.json.  Atomic.

    pythonw scripts/launch.py --slot cpu --name "T-191 score" --expect-seconds 60 -- scripts/t191_score.py
"""

from __future__ import annotations

import argparse
import io
import json
import math
import sys
import zipfile
from pathlib import Path

import numpy as np

import t175_components as comp
import t175_species_score as sc

t172 = sc.t172
Invalid = sc.Invalid
TEST = "T-191"
IONS, ELECTRONS = 512, 256
SEEDS = (1, 2)
PRIOR = {1: ("T-175", "t175_species_score"), 2: ("T-182", "t182_species_score")}
BANDS = tuple(c + "_my" for c in ("gi", "qi", "ge_E", "qe_E", "ge_B", "qe_B"))
MOMENTS = ("particle", "anchor", "storage", "work", "source")
REPORTED = ("particle", "anchor", "storage")
DIAG_KEYS = ("step", *BANDS, *MOMENTS, "ni", "ne")
N_MY, N_MODES = sc.NX // 2 + 1, 1636
BAND_ATOL, BAND_RTOL = 1e-12, 1e-5
T169_LIMIT = 1e-2
SUMS = {"gi": ("gi_my",), "qi": ("qi_my",), "ge": ("ge_E_my", "ge_B_my"), "geb": ("ge_B_my",),
        "qe": ("qe_E_my", "qe_B_my"), "qeb": ("qe_B_my",)}
FORECASTS = (("D_ratio_gt_1", "D", 1.0), ("qe_ratio_gt_110", "qe", 1.10))


def hex64(d, keys, what):
    for k in keys:
        if not isinstance(d.get(k), str) or not sc.HEX64.match(d[k]):
            raise Invalid(f"{what}: {k} missing or malformed")


# ------------------------------------------------------------------------------------------------- inputs

def reference(root, seed):
    """T-172 config, T-169 m256 record, T-190 m512 ion donor and the E electron donor of this seed."""
    meta = sc.read_json(root / "logs" / "t172" / "run.json", "T-172 run.json")
    try:
        t172.check_meta(meta)
    except t172.Invalid as e:
        raise Invalid(f"T-172 reference config: {e}") from e
    t168 = sc.read_json(root / "findings" / "t168_start_fields.json", "T-168")
    t169 = sc.read_json(root / "findings" / "t169_matched_score.json", "T-169")
    t190 = sc.read_json(root / "findings" / "t190_donors.json", "T-190")
    test, name = PRIOR[seed]
    prior = sc.read_json(root / "findings" / f"{name}.json", test)
    try:
        if t168["device"] != "cpu" or not t168["flags"]["all_predictions_pass"]:
            raise Invalid("T-168 reference failed")
        rec = t169["pairs"][f"seed{seed}"]
        info = rec["matched_start"]["256"]
        if (not info.get("passed") or not t172._same(info.get("seed"), seed)
                or info.get("weights_sha256") != t168["settings"][f"seed{seed}|m256"]["sha256"]["ion_weights"]):
            raise Invalid(f"T-169 seed {seed} m256 start inconsistent with T-168")
        if not isinstance(rec["m256"]["peak"], (int, float)) or not isinstance(rec["m256"]["post"], dict):
            raise Invalid(f"T-169 seed {seed} m256 post record incomplete")
        h = t190["settings"][f"seed{seed}|m512"]
        if (t190.get("all_passed") is not True or h.get("passed") is not True or not isinstance(h.get("flags"), dict)
                or not h["flags"] or not all(v is True for v in h["flags"].values())):
            raise Invalid(f"T-190 seed{seed}|m512 donor not passed")
        hex64(h, ("ions_sha256", "weights_sha256"), "T-190 donor")
        if prior.get("test") != test or prior.get("interim_ion_only") is not False:
            raise Invalid(f"{name}.json is not the final {test} score")
        e = prior["runs"]["E"]["matched_start"]
        if not (e.get("passed") is True and t172._same(e.get("seed"), seed) and t172._same(e.get("electron_ppc"), 256)):
            raise Invalid(f"{test} E electron donor not passed for seed {seed}")
        hex64(e, ("electrons_sha256",), f"{test} E")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"seed {seed} references incomplete: {e}") from e
    return {"config": meta["config"], "t169": rec, "key": rec["keys"]["256"], "donor": h,
            "electrons": e["electrons_sha256"], "electron_source": f"findings/{name}.json runs.E"}


def control(root, seed, ref):
    """B = T-169 seed<s> m256: T-174 means, T-176 archive, T-169 post recomputed (flagged)."""
    t174 = sc.read_json(root / "findings" / "t174_repeat.json", "T-174")
    t176 = sc.read_json(root / "findings" / "t176_drift_split.json", "T-176")
    name = f"t169_s{seed}_m256"
    try:
        if t174["span"]["steps"] != [sc.FIRST, sc.LAST] or t174["span"]["n_samples"] != sc.N_SPAN:
            raise Invalid("T-174 span differs from steps 42,456..66,729 (280)")
        key = t174["keys"][name]
        if key != ref["key"] or t176["keys"][name] != key:
            raise Invalid(f"B: {name} key {key!r} differs between T-169, T-174 and T-176")
        saved = {k: float(t174["runs"][name]["means"][k]) for k in sc.QUANTS}
        run = sc.load_t145(root, key)
        means, ctx = sc.span(run)
        for k in sc.QUANTS:
            if not np.isfinite(saved[k]) or abs(means[k] - saved[k]) > sc.CONTROL_TOL * max(abs(saved[k]), 1e-300):
                raise Invalid(f"B: recomputed {k} {means[k]!r} != T-174 {saved[k]!r}")
        arrays, _, arch = comp.load_cell(root, "B", run, key)
        if arch["sha256"] != t176["series_sha256"][name]:
            raise Invalid(f"B: archive {arch['path']} differs from T-176")
        mag = t176["means"][name]
        s = ref["t169"]["m256"]
        dev = sc.development(run)
        post = sc.post_stats(run["g"], s["peak"] + sc.POST[0], s["peak"] + sc.POST[1])
        rel = None if post is None else max(abs(post[k] - s["post"][k]) / max(abs(s["post"][k]), 1e-300)
                                            for k in sc.QUANTS)
        check = {"saved_peak": s["peak"], "development_peak": dev["t_peak"],
                 "peak_consistent": abs(dev["t_peak"] - s["peak"]) <= sc.PEAK_TOL * max(1.0, abs(s["peak"])),
                 "max_relative_difference_vs_saved": rel, "post_consistent": rel is not None and rel <= sc.SAVED_TOL,
                 "original_flags": s.get("flags")}
        dev174 = t174.get("development", {}).get(name)
    except (KeyError, TypeError, ValueError, AttributeError) as e:
        raise Invalid(f"T-174/T-176 seed {seed} control incomplete: {e}") from e
    return {"source": name, "key": key, "means": saved, "context": ctx, "run": run, "arrays": arrays, "archive": arch,
            "magnetic": mag, "post": post, "t169_check": check, "development": dev, "t174_development": dev174}


def check_start(ms, seed, ref, start_dir, *, electrons=ELECTRONS):
    if not isinstance(ms, dict):
        raise Invalid("matched_start missing")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", electrons),
                 ("recipe", "T-167")):
        if not t172._same(ms.get(k), v):
            raise Invalid(f"matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    if not str(ms.get("device", "")).startswith("cuda"):
        raise Invalid(f"matched_start device {ms.get('device')!r} is not cuda")
    hex64(ms, ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256"), "matched_start")
    d = ref["donor"]
    if ms["ions_sha256"] != d["ions_sha256"] or ms["weights_sha256"] != d["weights_sha256"]:
        raise Invalid(f"ions differ from T-190 seed{seed}|m512")
    if ms["electrons_sha256"] != ref["electrons"]:
        raise Invalid(f"electrons differ from {ref['electron_source']}")
    for k, lim in (("cpu_relative", sc.FIELD_LIMIT), ("t169_relative", T169_LIMIT)):
        rel = ms.get(k)
        if (not isinstance(rel, dict) or set(rel) != {"phi", "db", "e"}
                or not all(type(v) in (int, float) and math.isfinite(v) and 0 <= v < lim for v in rel.values())):
            raise Invalid(f"matched_start {k} missing or not below {lim}: {rel!r}")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"initial field archive {p.name} missing or altered")


def load_diagnostics(path, meta, name):
    raw = path.read_bytes() if path.exists() else None
    if raw is None:
        raise Invalid(f"{name}: {path.name} not found")
    if sc.sha_bytes(raw) != meta.get("diagnostics_sha256"):
        raise Invalid(f"{name}: diagnostics_sha256 mismatch")
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            if sorted(f.files) != sorted(DIAG_KEYS) or sorted(f.files) != sorted(meta.get("diagnostics_keys") or []):
                raise Invalid(f"{name}: diagnostics keys {sorted(f.files)} differ from expected or recorded")
            z = {k: np.asarray(f[k]) for k in f.files}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{name}: diagnostics unreadable: {e}") from e
    if z["step"].dtype.kind not in "iu" or not np.array_equal(z["step"], sc.STEPS):
        raise Invalid(f"{name}: diagnostics steps are not those of the series")
    want = {**{k: ("f", (sc.N_SAMPLES, N_MY)) for k in BANDS}, **{k: ("f", (sc.N_SAMPLES,)) for k in MOMENTS},
            "ni": ("c", (sc.N_SAMPLES, N_MODES)), "ne": ("c", (sc.N_SAMPLES, N_MODES))}
    shapes, dtypes = meta.get("diagnostics_shapes") or {}, meta.get("diagnostics_dtypes") or {}
    for k, (kind, shape) in want.items():
        a = z[k]
        if a.dtype.kind != kind or a.shape != shape or not np.all(np.isfinite(a)):
            raise Invalid(f"{name}: {k} {a.dtype} {a.shape} not finite {kind}{shape}")
        if shapes.get(k) != list(shape) or dtypes.get(k) != str(a.dtype):
            raise Invalid(f"{name}: {k} shape or dtype differs from run.json")
    return z


def check_bands(g, z, name):
    """Max of |difference| / tolerance per identity; refuse any sample above 1."""
    out = {}
    for s, keys in SUMS.items():
        bands = [z[k] for k in keys]
        err = np.abs(sum(b.sum(axis=1) for b in bands) - g[s])
        tol = BAND_ATOL + BAND_RTOL * sum(np.abs(b).sum(axis=1) for b in bands)
        out[f"{'+'.join(keys)}_vs_{s}"] = float(np.max(err / tol))
    err = np.abs(z["anchor"] - g["qi"])
    out["anchor_vs_qi"] = float(np.max(err / (BAND_ATOL + BAND_RTOL * np.abs(z["qi_my"]).sum(axis=1))))
    bad = {k: v for k, v in out.items() if not v <= 1}
    if bad:
        raise Invalid(f"{name}: band or anchor sums disagree with the series: {bad}")
    return out


def load_run(root, seed, ref, *, electrons=ELECTRONS):
    combo = f"seed{seed}_i{IONS}_e{electrons}"
    d = root / "logs" / "t191" / combo
    meta = sc.read_json(d / "run.json", f"{TEST} {combo}")
    state = sc.read_json(d / "state.json", f"{TEST} {combo} state")
    try:
        for k, v in (("test", TEST), ("combo", combo), ("complete", True), ("n_steps", sc.N_END),
                     ("diag_every", sc.CADENCE), ("n_samples", sc.N_SAMPLES), ("seed", seed), ("ion_ppc", IONS),
                     ("electron_ppc", electrons)):
            if not t172._same(meta.get(k), v):
                raise Invalid(f"{combo}: {k} = {meta.get(k)!r}, expected {v!r}")
        dt = meta.get("dt")
        if not isinstance(dt, float) or not math.isclose(dt, sc.DT, rel_tol=1e-12, abs_tol=0):
            raise Invalid(f"{combo}: dt {dt!r} != 0.2/sqrt(3670.48)")
        diff = sc.check_config(meta.get("config"), ref["config"], IONS, electrons, seed=seed)
        ch, cfg = meta.get("config_changes"), meta["config"]
        if (not isinstance(ch, dict) or set(ch) != set(sc.CONFIG_CHANGES)
                or not all(t172._same(ch[k], cfg[k]) for k in sc.CONFIG_CHANGES)):
            raise Invalid(f"{combo}: config_changes inconsistent")
        cc = meta.get("config_check")
        if not isinstance(cc, dict) or cc.get("identical") is not True:
            raise Invalid(f"{combo}: config_check not identical")
        keys = (("S2|d0.2|f32", "S2|d0.2|m128|fixed1") if seed == 1 else
                ("S2|d0.2|m128|fixed2", "S2|d0.2|m256|fixed2"))
        if (cc.get("captured"), cc.get("compared")) != keys:
            raise Invalid(f"{combo}: config_check keys {cc.get('captured')!r}, {cc.get('compared')!r}")
        devs, wall = meta.get("devices"), meta.get("wall_seconds")
        if (not isinstance(devs, list) or not devs or not all(str(x).startswith("cuda") for x in devs)
                or meta.get("calls") != len(devs)):
            raise Invalid(f"{combo}: devices {devs!r} not all cuda or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"{combo}: wall_seconds {wall!r}")
        check_start(meta.get("matched_start"), seed, ref, d / "start", electrons=electrons)
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid(f"{combo}: state.json not complete or start record differs")
        if not isinstance(meta.get("series_sha256"), str):
            raise Invalid(f"{combo}: series_sha256 missing")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"{combo}: run.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"{combo}: series keys missing {missing}")
    g = sc.check_series(z, dt, combo)
    diag = load_diagnostics(d / "diagnostics.npz", meta, combo)
    return {"combo": combo, "g": g, "steps": sc.STEPS, "diag": diag, "band_checks": check_bands(g, diag, combo),
            "series_sha256": meta["series_sha256"], "diagnostics_sha256": meta["diagnostics_sha256"],
            "config_differs_from_t172_in": diff, "config_check": cc, "matched_start": meta["matched_start"],
            "cost": {"wall_seconds": float(wall), "calls": meta["calls"], "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def compare(mb, mn):
    return {q: {c: {"B": mb[q][c], "N": mn[q][c], "N_minus_B": mn[q][c] - mb[q][c],
                    "N_over_B": mn[q][c] / mb[q][c] if mb[q][c] != 0 else None} for c in mb[q]} for q in mb}


def forecasts(fixed):
    out = {}
    for name, q, lim in FORECASTS:
        b, n = fixed[q]["total"]["B"], fixed[q]["total"]["N"]
        r = {"text": f"N/B > {lim:g} for {q} on the fixed clock", "B": b, "N": n, "ratio": n / b if b > 0 else None}
        r["verdict"] = "INCONCLUSIVE" if b <= 0 else ("HIT" if n / b > lim else "MISS")
        out[name] = r
    return out


def diag_summary(z, idx):
    """N only: T-187 moments at the window ends and mean; band spectra means (index = |m_y|, 0..48)."""
    out = {k: {"first": float(z[k][idx[0]]), "last": float(z[k][idx[-1]]), "mean": float(np.mean(z[k][idx]))}
           for k in REPORTED}
    out["bands_mean"] = {k: [float(x) for x in np.mean(z[k][idx], axis=0)] for k in BANDS}
    return out


def score_seed(root, seed):
    ref = reference(root, seed)
    ctl = control(root, seed, ref)
    run = load_run(root, seed, ref)
    arrays = {"B": ctl["arrays"], "N": {k: run["g"][k] for k in comp.KEYS}}
    n_means, n_ctx = sc.span(run)
    means = {"B": ctl["means"], "N": n_means}
    m = {}
    for lab, steps in (("B", ctl["run"]["steps"]), ("N", run["steps"])):
        m[lab] = comp.cell_means(arrays[lab], comp.span_index(np.asarray(steps), lab), lab)[0]
        comp.check_against(m[lab], means[lab], lab, "fixed clock")
    for q in ("ge", "qe"):
        if not comp.close(m["B"][q]["magnetic"], ctl["magnetic"][q]["magnetic"]):
            raise Invalid(f"B seed {seed}: magnetic {q} differs from T-176")
    idx = comp.span_index(run["steps"], "N")
    fixed = compare(m["B"], m["N"])
    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN,
                                          "stride": sc.CADENCE},
               "comparison": fixed, "context": {"B": ctl["context"], "N": n_ctx},
               "new_run_diagnostics": diag_summary(run["diag"], idx), "forecasts": forecasts(fixed)}

    dev = sc.development(run)
    posts = {"B": ctl["post"], "N": sc.post_stats(run["g"], dev["t_peak"] + sc.POST[0], dev["t_peak"] + sc.POST[1])}
    secondary = {"clock": "development", "what": "peak + [30, 130] (B: saved T-169 peak), first 8 x floor(n/8) "
                                                 "samples, mean of 8 block means",
                 "development": {"N": dev, "B": ctl["development"], "B_t174": ctl["t174_development"]},
                 "B_t169_check": ctl["t169_check"]}
    if any(p is None for p in posts.values()):
        secondary["comparison"] = None
        secondary["reason"] = "post window not covered: " + ", ".join(k for k, p in posts.items() if p is None)
    else:
        sm, used, pi = {}, {}, {}
        for lab in ("B", "N"):
            pi[lab] = comp.post_index(arrays[lab]["t"], posts[lab]["window"], lab)
            sm[lab] = comp.cell_means(arrays[lab], pi[lab], lab, comp.block_avg)[0]
            comp.check_against(sm[lab], posts[lab], lab, "development clock")
            used[lab] = {"window": posts[lab]["window"], "n_samples_used": int(len(pi[lab]))}
        secondary.update(windows=used, comparison=compare(sm["B"], sm["N"]),
                         new_run_diagnostics=diag_summary(run["diag"], pi["N"]))
    z = run["diag"]
    record = {k: {"step0": float(z[k][0]), "end": float(z[k][-1])} for k in REPORTED}
    return {"seed": seed,
            "control": {"source": ctl["source"], "key": ctl["key"], "archive": ctl["archive"]},
            "run": {k: run[k] for k in ("combo", "series_sha256", "diagnostics_sha256", "config_differs_from_t172_in",
                                        "config_check", "matched_start", "band_checks")},
            "wall_cost": run["cost"], "new_run_record_ends": record, "primary": primary, "secondary": secondary}


# ------------------------------------------------------------------------------------------------- driver

def analyse(root, seed1_only=False):
    root = Path(root)
    seeds = (1,) if seed1_only else SEEDS
    res = {f"seed{s}": score_seed(root, s) for s in seeds}
    if not seed1_only:
        a, b = res["seed1"]["run"], res["seed2"]["run"]
        if a["series_sha256"] == b["series_sha256"] or a["diagnostics_sha256"] == b["diagnostics_sha256"]:
            raise Invalid("seed 1 and seed 2 outputs are identical")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed1_only": bool(seed1_only),
           "design": "notes/marker_qualification.md, T-190 and T-191 screening order",
           "labels": {"B": "256/256 T-169 fixed m256 of the same seed (T-175/T-182 B)", "N": "512/256 T-191"},
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge", "ratio": "N/B", "bands": "signed |m_y| spectra, "
                           "sum over |m_y| = series", "moments": "T-187 particle, anchor, storage (ion kinetic energy)"},
           "prediction": "per draw, fixed clock: D_ratio_gt_1 (N/B > 1 for D) and qe_ratio_gt_110 (N/B > 1.10 for "
                         "qe), strict, scored separately",
           "seeds": res,
           "caveat": "screening data: each seed scored alone, no pooling, no qualification of 512/256; work and "
                     "source are point samples and are not integrated; GPU reductions can differ between runs"}
    return t172.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed1-only", action="store_true", help="seed 1 only, findings/t191_seed1.json")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, seed1_only=a.seed1_only)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t191_seed1.json" if a.seed1_only else "t191_score.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    for s, r in out["seeds"].items():
        print(TEST, s, {k: (v["ratio"], v["verdict"]) for k, v in r["primary"]["forecasts"].items()},
              f"wall {r['wall_cost']['wall_seconds']:.0f} s", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
