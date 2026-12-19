"""T-272/273: offline score of the local 96 x 768 resonance box, W gate (--arm W) or W/H pair (--arm H) (numpy only, no runs).

Plan: records/LAB_RECORD.md T-272/273, notes/c17_heavy.md.  Scoring conventions as T-205 / T-210 (t205_score).
Inputs logs/t272/W and logs/t272/H in the t191_counts layout (run.json, state.json, series.npz, diagnostics.npz,
start/initial-<arrays_sha256>.npz).  No platform.json (local runs).

Checks on each arm (any failure: exit 2, nothing written).
  run.json: driver test T-272 or T-273, complete, 87,000 steps, cadence 87, 1001 samples, seed 1, 512/512, dt = 0.2/sqrt(M);
     config nx 96, ny 768, lx 3.191060780883806, ly lx x 768 / 96, n_ion = n_ele = 512 x 96 x 768, dt_lh 0.2,
     diag_every 87, rng_seed 1, t_end 87,000 dt; W d = 0.2, eta_e = 0.5; H d = (0.2 x 0.1875)/0.15, eta_e = 0
     (exact type and value); eta_i = 0.0 in both.  Every call on cuda, calls = devices, wall finite and positive.
  matched_start: passed, experiment T-272/273, seed 1, 512/512, cuda; ion, electron, weight and field archive hashes
     well formed; the field archive present with its digest.  state.json complete with the same start record.
  series.npz and diagnostics.npz: SHA-256 and keys as recorded in run.json, steps 0, 87, ..., 87,000, finite; the six
     signed |m_y| band arrays (1001, ny/2 + 1), the five T-187 moments, ni and ne complex (1001, kept modes) with the
     kept-mode count recomputed from the config (lhd_box2d.response_table mask: |k| <= k_cut, no DC, no Nyquist);
     every signed band sum equals its series per sample and the anchor equals qi (T-191 check_bands).
  Pair only: config identical key by key except d and eta_e; ion, electron and weight start hashes equal; sources
     equal; series and diagnostics hashes differ between the arms.

Clocks.  Primary (scored): each arm's first global W maximum over the record, earlier minimum with ln growth >= 6,
peak + [30, 130] inclusive covered with >= 16 samples, first 8 x floor(n/8) samples, mean of 8 block means
(t205_score.global_development, as T-210).  Fixed (descriptive): indices 488..767 (steps 488 x 87 .. 767 x 87) with
the original T-172 development flags.  Both clocks: D with each run's own d, qe and ge with signed electric and
magnetic parts, qi, T-187 particle / anchor / storage means, S = qe + particle and the orbit-centre alternative
S_anchor = qe + anchor, (qe - ge)/ge; signed |m_y| band sums in groups 0, 1–4, 5–16, 17, 18–20, 21, 22+ for qe (total,
electric, magnetic), ge, qi and qe + qi.  The ion particle moment is not band resolved; the anchor (= qi) is.

Visibility of a target mode (k_x = 0, +m_y): p = |ni[:, column]|^2 from diagnostics ni (rfft2 coefficients, k_y rows,
k_x columns, C order over the kept-mode mask).  Peak = the largest mean of 5 consecutive samples whose last sample is
at or before the global W peak; early = mean of the first 21 samples (step 0 included).  Visible: early > 0 and
peak / early >= 100.  Target m_y = 21 in W and 17 in H. Also require one visible mode in 1–4 in W.

--arm W: require growth, coverage, visible target and positive matched-age S before H. Output findings/t272_W.json.
--arm H: pair score of W and H.  Forecast S_W / S_H < 0.90 (S = qe + ion particle moment, primary clock); needs both
targets visible, both arms grown and covered and S positive in both, otherwise INCONCLUSIVE.  Output
findings/t272_pair.json.  Atomic, only when every check passes.  Flux moments in a periodic box: no net heating or
confinement claim.

    See scripts/c17_heavy.ps1, ScoreW and ScoreH. Leave both on hold until released.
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

import t205_score as t205

t198 = t205.t198
t191, t193 = t198.t191, t198.t193
sc, comp = t198.sc, t198.comp
Invalid, exact, same = t198.Invalid, t198.exact, sc.t172._same
TEST, DRIVER_TEST = "T-272/273", {"W":"T-272","H":"T-273"}
SEED, IONS, ELECTRONS = 1, 512, 512
NX, NY = 96, 768
LX = 3.191060780883806
DT_LH = 0.2
ARMS = {"W": {"d": 0.2, "eta_e": 0.5, "eta_i": 0.0, "target": 21},
        "H": {"d": (0.2 * 0.1875) / 0.15, "eta_e": 0.0, "eta_i": 0.0, "target": 17}}
CHANGED = ["d", "eta_e"]
MODES = (1, 2, 3, 4, 17, 21)
EARLY, AVG, VISIBLE = 21, 5, 100.0
S_RATIO = 0.90
GROUPS = (("m0", 0, 1), ("low", 1, 5), ("m5_16", 5, 17), ("m17", 17, 18),
          ("m18_20", 18, 21), ("m21", 21, 22), ("m22_up", 22, None))
START_HASHES = ("ions_sha256", "electrons_sha256", "weights_sha256")
LABELS = ("H", "W")


def ly():
    return LX * NY / NX


# ------------------------------------------------------------------------------------------------- inputs

def kept_mask(cfg):
    """lhd_box2d.response_table(cfg) != 0, shape (ny, nx//2 + 1), same operations (shape correction never zeroes)."""
    nx, ny, lx, ly_ = cfg["nx"], cfg["ny"], cfg["lx"], cfg["ly"]
    kx = 2.0 * math.pi * np.arange(nx // 2 + 1) / lx
    ky = 2.0 * math.pi * np.fft.fftfreq(ny, d=1.0 / ny) / ly_
    KX, KY = np.meshgrid(kx, ky)
    k2 = KX ** 2 + KY ** 2
    kc = cfg["k_cut_abs"]
    kc = float(kc) if kc is not None else cfg["k_cut_frac"] * min(math.pi * nx / lx, math.pi * ny / ly_)
    mask = (k2 > 0.0) & (np.sqrt(k2) <= kc * (1.0 + 1e-12))
    mask[:, -1] &= (nx % 2 == 1)
    if ny % 2 == 0:
        mask[ny // 2, :] = False
    if cfg["zero_ky0"]:
        mask[0, :] = False
    if cfg["modes"] is not None:
        keep = np.zeros_like(mask)
        for mx, my in cfg["modes"]:
            if mx < 0:
                mx, my = -mx, -my
            keep[my % ny, mx] = True
            if mx == 0:
                keep[(-my) % ny, 0] = True
        mask &= keep
    return mask


def column(mask, my, mx=0):
    """Index of (+m_y, k_x) in ni[:, mask] (C order over the mask)."""
    r = my % mask.shape[0]
    if not mask[r, mx]:
        raise Invalid(f"mode m_y = {my}, k_x index {mx} is not a kept mode")
    return int(np.count_nonzero(mask.ravel()[: r * mask.shape[1] + mx]))


def check_config(cfg, arm, name):
    if not isinstance(cfg, dict):
        raise Invalid(f"{name}: config missing")
    cells = NX * NY
    for k, v in (("nx", NX), ("ny", NY), ("lx", LX), ("ly", ly()), ("n_ion", IONS * cells),
                 ("n_ele", ELECTRONS * cells), ("dt_lh", DT_LH), ("diag_every", sc.CADENCE), ("rng_seed", SEED),
                 ("t_end", sc.N_END * sc.DT)):
        if not same(cfg[k], v):
            raise Invalid(f"{name}: config {k} = {cfg[k]!r}, expected {v!r}")
    p = ARMS[arm]
    for k in ("d", "eta_e", "eta_i"):
        if not exact(cfg[k], p[k]):
            raise Invalid(f"{name}: config {k} = {cfg[k]!r}, expected {p[k]!r}")
    return cfg


def check_start(ms, name, start_dir):
    if not isinstance(ms, dict):
        raise Invalid(f"{name}: matched_start missing")
    for k, v in (("passed", True), ("experiment", TEST), ("seed", SEED), ("ion_ppc", IONS),
                 ("electron_ppc", ELECTRONS)):
        if not same(ms.get(k), v):
            raise Invalid(f"{name}: matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    if not str(ms.get("device", "")).startswith("cuda"):
        raise Invalid(f"{name}: matched_start device {ms.get('device')!r} is not cuda")
    t191.hex64(ms, (*START_HASHES, "arrays_sha256"), f"{name} matched_start")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"{name}: initial field archive {p.name} missing or altered")
    return {k: ms[k] for k in (*START_HASHES, "arrays_sha256")}


def load_diagnostics(path, meta, name, n_my, n_modes):
    """t191_score.load_diagnostics with this box's band and mode counts."""
    raw = path.read_bytes() if path.exists() else None
    if raw is None:
        raise Invalid(f"{name}: {path.name} not found")
    if sc.sha_bytes(raw) != meta.get("diagnostics_sha256"):
        raise Invalid(f"{name}: diagnostics_sha256 mismatch")
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            if sorted(f.files) != sorted(t191.DIAG_KEYS) or sorted(f.files) != sorted(meta.get("diagnostics_keys") or []):
                raise Invalid(f"{name}: diagnostics keys {sorted(f.files)} differ from expected or recorded")
            z = {k: np.asarray(f[k]) for k in f.files}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{name}: diagnostics unreadable: {e}") from e
    if z["step"].dtype.kind not in "iu" or not np.array_equal(z["step"], sc.STEPS):
        raise Invalid(f"{name}: diagnostics steps are not those of the series")
    want = {**{k: ("f", (sc.N_SAMPLES, n_my)) for k in t191.BANDS}, **{k: ("f", (sc.N_SAMPLES,)) for k in t191.MOMENTS},
            "ni": ("c", (sc.N_SAMPLES, n_modes)), "ne": ("c", (sc.N_SAMPLES, n_modes))}
    shapes, dtypes = meta.get("diagnostics_shapes") or {}, meta.get("diagnostics_dtypes") or {}
    for k, (kind, shape) in want.items():
        a = z[k]
        if a.dtype.kind != kind or a.shape != shape or not np.all(np.isfinite(a)):
            raise Invalid(f"{name}: {k} {a.dtype} {a.shape} not finite {kind}{shape}")
        if shapes.get(k) != list(shape) or dtypes.get(k) != str(a.dtype):
            raise Invalid(f"{name}: {k} shape or dtype differs from run.json")
    return z


def load_arm(root, arm):
    name = f"T-272/273 {arm}"
    d = root / "logs" / "t272" / arm
    meta = sc.read_json(d / "run.json", f"{name} run.json")
    state = sc.read_json(d / "state.json", f"{name} state.json")
    try:
        for k, v in (("test", DRIVER_TEST[arm]), ("complete", True), ("n_steps", sc.N_END), ("diag_every", sc.CADENCE),
                     ("n_samples", sc.N_SAMPLES), ("seed", SEED), ("ion_ppc", IONS), ("electron_ppc", ELECTRONS)):
            if not same(meta[k], v):
                raise Invalid(f"{name}: {k} = {meta[k]!r}, expected {v!r}")
        dt = meta["dt"]
        if not isinstance(dt, float) or not same(dt, sc.DT):
            raise Invalid(f"{name}: dt {dt!r} != 0.2/sqrt(3670.48)")
        cfg = check_config(meta["config"], arm, name)
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(str(x).startswith("cuda") for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"{name}: devices {devs!r} not all cuda or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"{name}: wall_seconds {wall!r}")
        start = check_start(meta["matched_start"], name, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid(f"{name}: state.json not complete or start record differs")
        t191.hex64(meta, ("series_sha256", "diagnostics_sha256"), f"{name} run.json")
        src = meta["sources"]
        if not isinstance(src, dict) or not src:
            raise Invalid(f"{name}: sources missing")
        hashes = {n: t193.source_hash(src, n, f"{name} sources") for n in t193.SOURCES}
        mask = kept_mask(cfg)
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"{name}: run.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"{name}: series keys missing {missing}")
    g = sc.check_series(z, dt, name)
    n_my = cfg["ny"] // 2 + 1
    diag = load_diagnostics(d / "diagnostics.npz", meta, name, n_my, int(np.count_nonzero(mask)))
    return {"arm": arm, "combo": f"t272_{arm}", "g": g, "steps": sc.STEPS, "diag": diag, "config": cfg,
            "columns": {m: column(mask, m) for m in MODES}, "band_checks": t191.check_bands(g, diag, name),
            "grid": {"nx": cfg["nx"], "ny": cfg["ny"], "lx": cfg["lx"], "ly": cfg["ly"], "n_my": n_my,
                     "kept_modes": int(np.count_nonzero(mask))},
            "series_sha256": meta["series_sha256"], "diagnostics_sha256": meta["diagnostics_sha256"],
            "matched_start": meta["matched_start"], "start": start, "sources": src, "source_hashes": hashes,
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


def check_pair(runs):
    """Config identical except d and eta_e, identical start markers, same sources, distinct records."""
    cw, ch = runs["W"]["config"], runs["H"]["config"]
    diff = sorted(k for k in set(cw) | set(ch) if k not in cw or k not in ch or not exact(cw[k], ch[k]))
    if diff != CHANGED:
        raise Invalid(f"pair: config differs in {diff}, expected only {CHANGED}")
    sw, sh = runs["W"]["start"], runs["H"]["start"]
    bad = [k for k in START_HASHES if sw[k] != sh[k]]
    if bad:
        raise Invalid(f"pair: start {bad} differ between W and H")
    if runs["W"]["sources"] != runs["H"]["sources"]:
        raise Invalid("pair: source hashes differ between W and H")
    for k in ("series_sha256", "diagnostics_sha256"):
        if runs["W"][k] == runs["H"][k]:
            raise Invalid(f"pair: W and H share {k}")
    return {"config_differs_in": diff, "start_hashes_equal": list(START_HASHES), "sources_equal": True,
            "arrays_sha256_equal": sw["arrays_sha256"] == sh["arrays_sha256"]}


# ------------------------------------------------------------------------------------------------ scoring

def pressure(cfg):
    """lhd_box2d.BoxConfig.kappa_b (as t210_score.kappa_b); reported, not gated."""
    beta_e, beta_i = cfg["beta"] * cfg["tau"] / (1.0 + cfg["tau"]), cfg["beta"] / (1.0 + cfg["tau"])
    k = cfg["beta"] / 2.0 + beta_e * cfg["eta_e"] / 2.0 + beta_i * cfg["eta_i"] / 2.0
    return {"d": cfg["d"], "eta_e": cfg["eta_e"], "eta_i": cfg["eta_i"], "kappa_b": k, "d_kappa_b": cfg["d"] * k,
            "total_pressure_slope_d_2_plus_eta_e": cfg["d"] * (2 + cfg["eta_e"])}


def visibility(run, my, j):
    p = np.abs(run["diag"]["ni"][:, run["columns"][my]]) ** 2
    early = float(np.mean(p[:EARLY]))
    out = {"m_y": my, "k_x": 0, "column": run["columns"][my], "early_mean_sq": early, "peak_mean_sq": None,
           "window_end_index": None, "window_end_step": None, "ratio": None}
    if j + 1 >= AVG:
        means = np.lib.stride_tricks.sliding_window_view(p[: j + 1], AVG).mean(axis=1)
        k = int(np.argmax(means))
        out.update(peak_mean_sq=float(means[k]), window_end_index=k + AVG - 1,
                   window_end_step=int(run["steps"][k + AVG - 1]))
        if early > 0:
            out["ratio"] = out["peak_mean_sq"] / early
    out["visible"] = bool(early > 0 and out["ratio"] is not None and out["ratio"] >= VISIBLE)
    return out


def band_groups(z, idx):
    m = {k: np.mean(z[k][idx], axis=0) for k in t191.BANDS}
    ch = {"qe": m["qe_E_my"] + m["qe_B_my"], "qe_electric": m["qe_E_my"], "qe_magnetic": m["qe_B_my"],
          "ge": m["ge_E_my"] + m["ge_B_my"], "qi": m["qi_my"], "qe_plus_qi": m["qe_E_my"] + m["qe_B_my"] + m["qi_my"]}
    return {c: dict({g: float(v[a:b].sum()) for g, a, b in GROUPS}, total=float(v.sum())) for c, v in ch.items()}


def clock(run, idx, d, avg, ref, lab):
    arrays = {k: run["g"][k] for k in comp.KEYS}
    m = t205.arm_means(arrays, idx, lab, d, avg, ref)
    z = run["diag"]
    mom = {k: float(np.mean(z[k][idx])) for k in t191.REPORTED}
    qe, ge = m["qe"]["total"], m["ge"]["total"]
    bands = band_groups(z, idx)
    return {"n_samples_used": int(len(idx)), "steps": [int(run["steps"][idx[0]]), int(run["steps"][idx[-1]])],
            "means": m, "moments": mom,
            "S": {"particle": qe + mom["particle"], "anchor": qe + mom["anchor"]},
            "qe_minus_ge_over_ge": m["qe_minus_ge"]["total"] / ge if ge > 0 else None,
            "bands": bands,
            "band_total_minus_series": {"qe": bands["qe"]["total"] - qe, "qi": bands["qi"]["total"] - m["qi"]["total"],
                                        "ge": bands["ge"]["total"] - ge}}


def score_arm(run):
    lab, cfg = run["arm"], run["config"]
    d = t205.own_d(cfg["d"])
    g = run["g"]
    dev = t205.global_development(g, run["steps"])
    vis = {f"m{m}": visibility(run, m, dev["index_peak"]) for m in MODES}
    target = ARMS[lab]["target"]
    primary = {"clock": "global peak", "development": dev, "summary": None}
    if dev["covered"]:
        arrays = {k: g[k] for k in comp.KEYS}
        ref = sc.post_stats(arrays, *dev["window"])
        if ref is None:
            raise Invalid(f"{lab}: covered window refused by the authority")
        idx = comp.post_index(g["t"], dev["window"], lab)
        primary["summary"] = clock(run, idx, d, comp.block_avg, ref, lab)
    means, ctx = sc.span(run)
    idx = comp.span_index(run["steps"], lab)
    flag = sc.development(run)
    fixed = {"clock": "fixed", "descriptive": True, "indices": [int(idx[0]), int(idx[-1]) + 1], "context": ctx,
             "original_development": {"passed": flag.get("passed"), "reason": flag.get("reason")},
             "summary": clock(run, idx, d, np.mean, means, lab)}
    reasons = []
    if not dev["grew"]:
        reasons.append(f"{lab}: " + ("no earlier minimum" if dev["index_peak"] == 0 else "growth below exp(6)"))
    if not dev["covered"]:
        reasons.append(f"{lab}: peak + 130 beyond the record")
    if lab == "W" and not any(vis[f"m{m}"]["visible"] for m in range(1,5)):
        reasons.append("W: no visible new long wave")
    tv = vis[f"m{target}"]
    if not tv["visible"]:
        reasons.append(f"{lab}: m_y = {target}, k_x = 0 not visible (ratio {tv['ratio']!r})")
    if primary["summary"] is not None and not primary["summary"]["S"]["particle"] > 0:
        reasons.append(f"{lab}: S = qe + particle not positive")
    gate = {"target_m_y": target, "grew": dev["grew"], "covered": dev["covered"], "visible": tv["visible"],
            "passed": not reasons, "reasons": reasons}
    return {"config": pressure(cfg), "grid": run["grid"], "visibility": vis, "gate": gate, "primary": primary,
            "fixed": fixed, "band_checks": run["band_checks"], "series_sha256": run["series_sha256"],
            "diagnostics_sha256": run["diagnostics_sha256"], "start": run["start"],
            "source_hashes": run["source_hashes"], "cost": run["cost"]}


def compare(sh, sw):
    """W - H, W/H and (W - H)/H for one clock's summaries."""
    def pick(s):
        m = s["means"]
        v = {"S_particle": s["S"]["particle"], "S_anchor": s["S"]["anchor"], "D": m["D"]["total"],
             "qi": m["qi"]["total"], "qe_minus_ge_over_ge": s["qe_minus_ge_over_ge"]}
        for q in ("qe", "ge", "qe_minus_ge"):
            for c in comp.PARTS:
                v[f"{q}_{c}"] = m[q][c]
        v.update({f"ion_{k}": x for k, x in s["moments"].items()})
        return v
    ph, pw = pick(sh), pick(sw)
    out = {k: (t205.change({"H": ph[k], "W": pw[k]}) if ph[k] is not None and pw[k] is not None else None)
           for k in ph}
    out["bands"] = {c: {g: t205.change({"H": sh["bands"][c][g], "W": sw["bands"][c][g]}) for g in sh["bands"][c]}
                    for c in sh["bands"]}
    return out


def verdict(arms):
    reasons = [r for lab in LABELS for r in arms[lab]["gate"]["reasons"]]
    s = {lab: (arms[lab]["primary"]["summary"] or {}).get("S") for lab in LABELS}
    out = {"text": "S_W / S_H < 0.90, S = qe + ion particle moment, each arm's own peak + [30, 130]",
           "S_H": s["H"] and s["H"]["particle"], "S_W": s["W"] and s["W"]["particle"], "ratio": None,
           "anchor_ratio": None, "anchor_below_090": None}
    if None not in s.values():
        if s["H"]["particle"] != 0:
            out["ratio"] = s["W"]["particle"] / s["H"]["particle"]
        if s["H"]["anchor"] > 0:
            out["anchor_ratio"] = s["W"]["anchor"] / s["H"]["anchor"]
            out["anchor_below_090"] = out["anchor_ratio"] < S_RATIO
    out["gate"] = {"passed": not reasons, "reasons": reasons}
    out["verdict"] = "INCONCLUSIVE" if reasons else ("HIT" if out["ratio"] < S_RATIO else "MISS")
    return out


DEFINITIONS = {
    "D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic", "magnetic": "geb, qeb",
    "S": "qe + T-187 ion particle moment; S_anchor: qe + anchor (orbit centre, = qi)",
    "bands": "signed |m_y| sums, window means; groups 0, 1–4, 5–16, 17, 18–20, 21, 22+; ion particle moment "
             "not band resolved, qe_plus_qi is the band-resolved anchor S",
    "visibility": f"|ni(k_x = 0, +m_y)|^2: max {AVG}-sample mean ending at or before the global W peak over the mean "
                  f"of the first {EARLY} samples, >= {VISIBLE:g} and early > 0",
    "primary": "own global W peak (first on ties) + [30, 130], ln growth >= 6, first 8 x floor(n/8) samples, mean of "
               "8 block means (T-210)",
    "fixed": "indices 488..767 (steps 42,456 .. 66,729), rectangular means, descriptive"}
CAVEAT = ("local screening, one seed, no pooling, no intervals; mixed versus density-only allocation at one total "
          "pressure slope; flux moments in a periodic box, no net heating or confinement claim; work and source not "
          "integrated; the fixed clock is descriptive")


def score(root, arm):
    root = Path(root)
    if arm == "W":
        run = load_arm(root, "W")
        a = score_arm(run)
        return sc.t172.finite({
            "test": TEST, "arm": "W", "what": __doc__.strip().splitlines()[0], "seed": SEED,
            "inputs": {"W": "logs/t272/W"}, "W": a, "H_launch_allowed": a["gate"]["passed"],
            "gate": a["gate"], "definitions": DEFINITIONS, "caveat": CAVEAT})
    runs = {lab: load_arm(root, lab) for lab in LABELS}
    pair = check_pair(runs)
    arms = {lab: score_arm(runs[lab]) for lab in LABELS}
    cmp_ = {"fixed": compare(arms["H"]["fixed"]["summary"], arms["W"]["fixed"]["summary"]), "primary": None}
    if arms["H"]["primary"]["summary"] and arms["W"]["primary"]["summary"]:
        cmp_["primary"] = compare(arms["H"]["primary"]["summary"], arms["W"]["primary"]["summary"])
    saved = root / "findings" / "t272_W.json"
    saved_gate = None
    if saved.exists():
        s = sc.read_json(saved, "saved T-272/273 W gate")
        saved_gate = {"path": "findings/t272_W.json", "sha256": sc.sha_bytes(saved.read_bytes()),
                      "passed": (s.get("gate") or {}).get("passed"),
                      "agrees": (s.get("gate") or {}).get("passed") == arms["W"]["gate"]["passed"]}
    return sc.t172.finite({
        "test": TEST, "arm": "pair", "what": __doc__.strip().splitlines()[0], "seed": SEED,
        "inputs": {"W": "logs/t272/W", "H": "logs/t272/H"}, "orientation": "W - H, W/H, (W - H)/H",
        "pair_checks": pair, "saved_W_gate": saved_gate, "H": arms["H"], "W": arms["W"], "comparison": cmp_,
        "forecast": verdict(arms),
        "cost": {"W_over_H_wall": arms["W"]["cost"]["wall_seconds"] / arms["H"]["cost"]["wall_seconds"]},
        "definitions": DEFINITIONS, "caveat": CAVEAT})


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--arm", choices=("W", "H"), required=True, help="W: gate for the H launch; H: pair score")
    a = ap.parse_args(argv)
    try:
        out = score(a.root, a.arm)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t272_W.json" if a.arm == "W" else "t272_pair.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        raise FileExistsError(dst)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.rename(dst)
    if a.arm == "W":
        print(TEST, "W gate", out["gate"], flush=True)
    else:
        f = out["forecast"]
        print(TEST, "pair", f["verdict"], f"ratio {f['ratio']!r}", f"gate {f['gate']}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
