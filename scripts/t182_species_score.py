"""T-182: score of the seed 2 species-count factorial (offline, numpy only, no runs).

Design: findings/t161_transport_audit.md, T-182 (frozen before either mixed run).  The T-175 procedure on the other
T-169 marker draw.  A = 128/128 and B = 256/256 are the T-169 seed 2 runs (t169_s2_m128 = S2|d0.2|m128|fixed2,
t169_s2_m256 = S2|d0.2|m256|fixed2): T-174 span means recomputed from logs/t145_series/<key>.npz and required to agree,
archive SHA-256 and magnetic means required to equal T-176, post scores from findings/t169_matched_score.json seed2
(peak and post recomputed, mismatch flagged, not refused).  I = 256/128 and E = 128/256 come from logs/t182/i256_e128
and logs/t182/i128_e256 (scripts/t175_species_run.py --seed 2).  No pooling with seed 1.

Checks (any failure: exit 2, nothing written): everything t175_species_score checks for a T-175 run, with test T-182,
config rng_seed 2 (so the config differs from T-172 in n_ion, n_ele, t_end and rng_seed only), config_changes exactly
n_ion, n_ele, t_end, config_check identical with captured S2|d0.2|m128|fixed2 and compared S2|d0.2|m256|fixed2
(count-normalised), matched_start seed 2 with ion weights equal to T-168 seed2|m<i> and the T-169 seed 2 record.
I and E series must differ.

Both clocks.  Fixed: steps 488 x 87 .. 767 x 87 inclusive (280 samples, the T-174 clock).  Development: peak + [30, 130]
with the peak from t172_phase_score.development, 8 trimmed blocks (T-169 convention).  On both: means of D = (gi +
ge)/0.4, qe, qi, qe - ge; electric (total - magnetic) and magnetic (geb, qeb) parts of ge, qe and qe - ge
(t175_components); signed contrasts I - A, E - A, B - A, B - E, B - I, B - I - E + A and the equal-order averages;
signed fractions fi = (I - A)/(B - A), fe = (E - A)/(B - A), no clamping.  Development flags of all four runs are
shown (B of seed 2 peaks 29.58 before the fixed span, under the 30 gap).  Window sensitivity on the fixed clock: leave
out each of eight contiguous 35-sample spans.

Three forecasts, scored separately on the fixed clock only:
  ion_over_electron: fi > fe strictly for both D and qe;
  no_single_species_075: no species alone has f >= 0.75 for both D and qe;
  interaction_positive: B - I - E + A > 0 strictly for both D and qe.
B - A = 0 for D or qe makes the two fraction forecasts INCONCLUSIVE; the interaction forecast is still scored.  The
development clock repeats the criteria descriptively, not scored.

--ion-only: interim, needs only I; writes findings/t182_ion_only.json, no verdicts.  Default needs both and writes
findings/t182_species_score.json.  Atomic.  One draw: no dissipative mechanism is identified by either score.

    pythonw scripts/launch.py --slot cpu --name "T-182 species score" --expect-seconds 60 -- scripts/t182_species_score.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

import t175_components as comp
import t175_species_score as sc

t172 = sc.t172
Invalid = sc.Invalid
TEST = "T-182"
SEED = 2
CONTROLS = {"A": "t169_s2_m128", "B": "t169_s2_m256"}
CAPTURED, COMPARED = "S2|d0.2|m128|fixed2", "S2|d0.2|m256|fixed2"
RUNS = sc.RUNS
PREDICTED = sc.PREDICTED


# ------------------------------------------------------------------------------------------------- inputs

def reference(root):
    """Verified T-172 config (exact reference), T-168 seed 2 ion weights per count, T-169 seed 2 record."""
    meta = sc.read_json(root / "logs" / "t172" / "run.json", "T-172 run.json")
    try:
        t172.check_meta(meta)
    except t172.Invalid as e:
        raise Invalid(f"T-172 reference config: {e}") from e
    t168 = sc.read_json(root / "findings" / "t168_start_fields.json", "T-168")
    t169 = sc.read_json(root / "findings" / "t169_matched_score.json", "T-169")
    try:
        if t168["device"] != "cpu" or not t168["flags"]["all_predictions_pass"]:
            raise Invalid("T-168 reference failed")
        rec = t169["pairs"]["seed2"]
        if rec["keys"] != {"128": CAPTURED, "256": COMPARED}:
            raise Invalid(f"T-169 seed 2 keys {rec['keys']!r}")
        weights = {}
        for p in (128, 256):
            w = t168["settings"][f"seed2|m{p}"]["sha256"]["ion_weights"]
            info = rec["matched_start"][str(p)]
            if (not info.get("passed") or not t172._same(info.get("seed"), SEED) or info.get("weights_sha256") != w
                    or not sc.HEX64.match(str(w))):
                raise Invalid(f"T-169 seed 2 m{p} start inconsistent with T-168")
            weights[p] = w
        for p in ("m128", "m256"):
            if not isinstance(rec[p]["peak"], (int, float)) or not isinstance(rec[p]["post"], dict):
                raise Invalid(f"T-169 seed 2 {p} post record incomplete")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"T-168/T-169 seed 2 reference incomplete: {e}") from e
    return {"config": meta["config"], "weights": weights, "t169": rec}


def load_run(root, label, ref):
    ions, electrons = RUNS[label]
    combo = f"i{ions}_e{electrons}"
    d = root / "logs" / "t182" / combo
    meta = sc.read_json(d / "run.json", f"{TEST} {combo}")
    state = sc.read_json(d / "state.json", f"{TEST} {combo} state")
    try:
        for k, v in (("test", TEST), ("combo", combo), ("complete", True), ("n_steps", sc.N_END),
                     ("diag_every", sc.CADENCE), ("n_samples", sc.N_SAMPLES), ("ion_ppc", ions),
                     ("electron_ppc", electrons)):
            if not t172._same(meta.get(k), v):
                raise Invalid(f"{combo}: {k} = {meta.get(k)!r}, expected {v!r}")
        dt = meta.get("dt")
        if not isinstance(dt, float) or abs(dt - sc.DT) > 1e-12 * sc.DT:
            raise Invalid(f"{combo}: dt {dt!r} != 0.2/sqrt(3670.48)")
        diff = sc.check_config(meta.get("config"), ref["config"], ions, electrons, seed=SEED)
        ch, cfg = meta.get("config_changes"), meta["config"]
        if (not isinstance(ch, dict) or set(ch) != set(sc.CONFIG_CHANGES)
                or not all(t172._same(ch[k], cfg[k]) for k in sc.CONFIG_CHANGES)):
            raise Invalid(f"{combo}: config_changes inconsistent")
        cc = meta.get("config_check")
        if (not isinstance(cc, dict) or cc.get("identical") is not True or cc.get("captured") != CAPTURED
                or cc.get("compared") != COMPARED):
            raise Invalid(f"{combo}: config_check not identical {CAPTURED} vs {COMPARED}")
        devs = meta.get("devices")
        if (not isinstance(devs, list) or not devs or not all(str(x).startswith("cuda") for x in devs)
                or meta.get("calls") != len(devs)):
            raise Invalid(f"{combo}: devices {devs!r} not all cuda or calls inconsistent")
        sc.check_start(meta.get("matched_start"), ions, electrons, ref["weights"], d / "start", seed=SEED)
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
    return {"label": label, "combo": combo, "ion_ppc": ions, "electron_ppc": electrons, "g": g,
            "steps": sc.STEPS, "series_sha256": meta["series_sha256"], "config_differs_from_t172_in": diff,
            "config_check": cc, "devices": devs, "calls": meta["calls"], "matched_start": meta["matched_start"]}


def controls(root):
    """A/B from T-174 seed 2 (means recomputed), archives and magnetic means equal to T-176."""
    t174 = sc.read_json(root / "findings" / "t174_repeat.json", "T-174")
    t176 = sc.read_json(root / "findings" / "t176_drift_split.json", "T-176")
    try:
        if t174["span"]["steps"] != [sc.FIRST, sc.LAST] or t174["span"]["n_samples"] != sc.N_SPAN:
            raise Invalid("T-174 span differs from steps 42,456..66,729 (280)")
        out = {}
        for lab, name in CONTROLS.items():
            key = t174["keys"][name]
            if key != (CAPTURED if lab == "A" else COMPARED) or t176["keys"][name] != key:
                raise Invalid(f"{lab}: key {key!r} differs from {name} in T-174/T-176")
            saved = {k: float(t174["runs"][name]["means"][k]) for k in sc.QUANTS}
            run = sc.load_t145(root, key)
            means, ctx = sc.span(run)
            for k in sc.QUANTS:
                if not np.isfinite(saved[k]) or abs(means[k] - saved[k]) > sc.CONTROL_TOL * max(abs(saved[k]), 1e-300):
                    raise Invalid(f"{lab}: recomputed {k} {means[k]!r} != T-174 {saved[k]!r}")
            a, steps, arch = comp.load_cell(root, lab, run, key)
            if arch["sha256"] != t176["series_sha256"][name]:
                raise Invalid(f"{lab}: archive {arch['path']} differs from T-176")
            out[lab] = {"source": name, "key": key, "means": saved, "context": ctx, "run": run, "arrays": a,
                        "archive": arch, "t176_means": t176["means"][name],
                        "t174_development": t174.get("development", {}).get(name)}
    except (KeyError, TypeError, ValueError, AttributeError) as e:
        raise Invalid(f"T-174/T-176 seed 2 controls incomplete: {e}") from e
    return out


# ------------------------------------------------------------------------------------------------ scoring

def forecasts(fr):
    """The three T-182 forecasts; the two fraction ones are INCONCLUSIVE at a zero joint gap."""
    out = sc.verdicts(fr)
    vals = {k: fr[k]["residual_B_minus_A_minus_both"] for k in PREDICTED}
    out["interaction_positive"] = {"text": "B - I - E + A > 0 strictly for both D and qe",
                                   "verdict": "HIT" if all(v > 0 for v in vals.values()) else "MISS", "values": vals}
    return out


def flags(dev):
    return {k: dev.get(k) for k in ("passed", "reason", "t_peak", "gap_to_window", "ln_growth")}


def components(cells, arrays, steps_of, labels, means, posts, t176):
    """Electric/magnetic parts and signed contrasts on both clocks (t175_components functions)."""
    m, resid = {}, {}
    idx = {lab: comp.span_index(steps_of[lab], lab) for lab in cells}
    for lab in cells:
        m[lab], resid[lab] = comp.cell_means(arrays[lab], idx[lab], lab)
        comp.check_against(m[lab], means[lab], lab, "fixed clock")
        if lab in t176:
            for q in ("ge", "qe"):
                if not comp.close(m[lab][q]["magnetic"], t176[lab][q]["magnetic"]):
                    raise Invalid(f"{lab}: magnetic {q} differs from T-176")
    drops = []
    for j in range(comp.N_DROP):
        keep = np.r_[0:j * comp.DROP_LEN, (j + 1) * comp.DROP_LEN:sc.N_SPAN]
        drops.append(comp.contrasts({lab: comp.cell_means(arrays[lab], idx[lab][keep], lab)[0] for lab in cells},
                                    labels))
    sens = {q: {n: {"min": min(d[q]["total"][n] for d in drops), "max": max(d[q]["total"][n] for d in drops),
                    "by_dropped_span": [d[q]["total"][n] for d in drops]} for n in drops[0][q]["total"]}
            for q in comp.SENSITIVITY}
    fixed = {"means": m, "closure_abs_residual": resid, "contrasts": comp.contrasts(m, labels),
             "window_sensitivity": {"what": "leave out one of eight contiguous 35-sample spans, same span in every "
                                            "cell; totals only", "contrasts": sens}}
    if any(posts[lab] is None for lab in cells):
        return fixed, {"means": None, "reason": "post window not covered: "
                                                + ", ".join(lab for lab in cells if posts[lab] is None)}
    sm, sres, used = {}, {}, {}
    for lab in cells:
        pi = comp.post_index(arrays[lab]["t"], posts[lab]["window"], lab)
        sm[lab], sres[lab] = comp.cell_means(arrays[lab], pi, lab, comp.block_avg)
        comp.check_against(sm[lab], posts[lab], lab, "development clock")
        used[lab] = {"window": posts[lab]["window"], "n_samples_used": int(len(pi))}
    return fixed, {"windows": used, "means": sm, "closure_abs_residual": sres, "contrasts": comp.contrasts(sm, labels)}


# ------------------------------------------------------------------------------------------------- driver

def analyse(root, ion_only=False):
    root = Path(root)
    ref = reference(root)
    ctl = controls(root)
    labels = ("I",) if ion_only else ("I", "E")
    new = {lab: load_run(root, lab, ref) for lab in labels}
    if not ion_only and new["I"]["series_sha256"] == new["E"]["series_sha256"]:
        raise Invalid("I and E series are identical")
    cells = ("A", "B", *labels)
    m, ctx = {lab: ctl[lab]["means"] for lab in ("A", "B")}, {lab: ctl[lab]["context"] for lab in ("A", "B")}
    for lab, run in new.items():
        m[lab], ctx[lab] = sc.span(run)
    fr = sc.fractions(m, labels)
    runs_all = {**{lab: ctl[lab]["run"] for lab in ("A", "B")}, **new}
    dev = {lab: sc.development(runs_all[lab]) for lab in cells}
    t174_dev = {lab: ctl[lab]["t174_development"] for lab in ("A", "B")}
    dev_mismatch = [lab for lab in ("A", "B") if not isinstance(t174_dev[lab], dict)
                    or not isinstance(t174_dev[lab].get("t_peak"), (int, float))
                    or abs(t174_dev[lab]["t_peak"] - dev[lab]["t_peak"]) > sc.PEAK_TOL * max(1.0, abs(dev[lab]["t_peak"]))]

    sec = sc.secondary(ctl, new, ref)
    if sec.get("fractions") is not None and not ion_only:
        sec["descriptive_same_criteria_not_scored"] = {k: v["verdict"] for k, v in forecasts(sec["fractions"]).items()}
    posts = {lab: (sec["original_reference_checks"][lab]["recomputed_post"] if lab in ("A", "B") else sec["posts"][lab])
             for lab in cells}
    arrays = {lab: ctl[lab]["arrays"] for lab in ("A", "B")}
    arrays.update({lab: {k: run["g"][k] for k in comp.KEYS} for lab, run in new.items()})
    steps_of = {lab: np.asarray(runs_all[lab]["steps"]) for lab in cells}
    comp_fixed, comp_dev = components(cells, arrays, steps_of, labels, m, posts,
                                      {lab: ctl[lab]["t176_means"] for lab in ("A", "B")})

    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "t": [sc.FIRST * sc.DT, sc.LAST * sc.DT],
                                          "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
               "means": m, "changes_and_fractions": fr, "context": ctx, "components": comp_fixed,
               "development": dev, "development_flags": {lab: flags(dev[lab]) for lab in cells},
               "t174_development": t174_dev, "t174_development_mismatch": dev_mismatch or None,
               "verdicts": None if ion_only else forecasts(fr)}
    sec["clock"] = "development"
    sec["components"] = comp_dev
    archives = {lab: ctl[lab]["archive"] for lab in ("A", "B")}
    archives.update({lab: {"path": f"logs/t182/{run['combo']}/series.npz", "sha256": run["series_sha256"]}
                     for lab, run in new.items()})
    runs = {lab: {k: run[k] for k in ("combo", "ion_ppc", "electron_ppc", "series_sha256", "devices", "calls",
                                      "matched_start", "config_differs_from_t172_in", "config_check")}
            for lab, run in new.items()}
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "interim_ion_only": bool(ion_only), "seed": SEED,
           "design": "findings/t161_transport_audit.md, T-182 (frozen)",
           "labels": {"A": "128/128 T-169 seed 2", "B": "256/256 T-169 seed 2", "I": "256/128", "E": "128/256"},
           "controls": {lab: {"source": ctl[lab]["source"], "key": ctl[lab]["key"]} for lab in ("A", "B")},
           "archives": archives, "runs": runs,
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge", "fi": "(I - A)/(B - A)", "fe": "(E - A)/(B - A)"},
           "primary": primary, "secondary": sec,
           "caveat": "seed 2 only, not pooled with seed 1; forecasts scored on the fixed clock only; neither score "
                     "identifies a dissipative mechanism; GPU reductions can differ between runs"}
    if not ion_only:
        out["prediction"] = ("ion_over_electron: fi > fe for D and qe; no_single_species_075: no species alone "
                             "f >= 0.75 on both D and qe; interaction_positive: B - I - E + A > 0 for D and qe; "
                             "scored separately on the T-174 clock")
    return t172.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--ion-only", action="store_true", help="interim: I only, no verdicts")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, ion_only=a.ion_only)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t182_ion_only.json" if a.ion_only else "t182_species_score.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    fr = out["primary"]["changes_and_fractions"]
    print(TEST, {k: {f: fr[k].get(f) for f in ("fi", "fe", "interaction")} for k in PREDICTED}, flush=True)
    if out["primary"]["verdicts"]:
        print("verdicts", {k: v["verdict"] for k, v in out["primary"]["verdicts"].items()}, flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
