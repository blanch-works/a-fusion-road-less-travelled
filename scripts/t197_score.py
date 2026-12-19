"""T-197: offline score of the wide-box A100 80GB 512/512 run against the T-196 96^2 control (numpy only, no runs).

Design: notes/marker_qualification.md, "T-196 and T-197 · Domain size at fixed spacing".  Labels: C = T-196 control
(logs/t196/seed1, 96^2, 3.19106 rho_i), W = T-197 wide box (logs/t197/seed1, 192^2, 6.38212 rho_i), same draw
recipe, same counts per cell, same A100 80GB software.

Control: a fresh t196_score.control_report (every T-196 gate) must agree with the saved findings/t196_control.json
(numbers to comp.TOL relative); the control's own field archive digest is verified there.

Checks on W (any failure: exit 2, nothing written).
  run.json and platform.json keys equal to the control's; test, combo, complete, n_steps, diag_every, n_samples, seed,
     ion_ppc, electron_ppc and dt exactly the control's; config equal to the control's except nx, ny, lx, ly (each
     exactly x2), track_modes (both indices x2) and n_ion, n_ele (each int x4); config_changes consistent;
     config_check exactly {identical: true, reference: "T-196 seed1 96x96"}; every call on the start device,
     calls = devices; wall finite and positive; series and diagnostics hashes differ from the control's.
  matched_start has exactly MS_KEYS: passed, seed 1, 512/512, cuda, recipe "T-167 x2", experiment T-197, SHA-256
     digests differing from the control's, control_sha256 = control arrays_sha256, cpu_relative (phi, db, e) in
     [0, 1e-5), tile_relative four such dicts in [0, 1e-2), leak_fraction in [0, 1e-3); field archive present with
     its digest; state.json complete with the same record.
  platform.json: test T-197, versions identical to the control's (an A100 80GB), sources equal to run.json sources;
     lhd_box2d.py, t191_diag.py and t191_counts.py hashes equal the control's; elapsed finite, positive, not below
     the wall time of a single call.
  series as T-191 (steps, t = step dt, finite, W > 0, kys/ky); diagnostics as T-191 but with 97 signed |m_y| bands
     and N_MODES complex modes (circular |m| <= 64, m_x >= 0, origin excluded); band and anchor closure.

Report, both clocks (fixed steps 488 x 87 .. 767 x 87; own peak + [30, 130]): C, W, W - C, W/C, |W/C - 1| for D, qe,
qi, ge, qe - ge with electric and magnetic parts; development flags; particle, anchor and storage moments; signed
|m_y| band means with their physical k_y = 2 pi m_y / ly; for each signed channel the lowest new band (W, m_y = 1)
against the long-wave band 0 < k_y <= 14 rho_i^-1 of each run.  Costs.
Forecasts, fixed clock, scored separately: D_shift_lt_10pct and qe_shift_lt_10pct, HIT when C > 0, W > 0 and
|W/C - 1| < 0.10; a non-positive C mean is INCONCLUSIVE.  One pair: sensitivity only, no pooling, no qualification.

Output findings/t197_score.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-197 score" --expect-seconds 300 -- scripts/t197_score.py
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

import t191_score as t191
import t193_score as t193
import t196_score as t196

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
exact = t196.exact
TEST, SEED = "T-197", t196.SEED
IONS, ELECTRONS = t196.IONS, t196.ELECTRONS
SHIFT_LIMIT = t196.SHIFT_LIMIT
LENGTH, COUNT = 2, 4                                   # x2 per side, x4 markers
DOUBLED = ("nx", "ny", "lx", "ly")
CHANGED = (*DOUBLED, "track_modes", "n_ion", "n_ele")
RECIPE = "T-167 x2"
REFERENCE = "T-196 seed1 96x96"
MS_KEYS = ("passed", "seed", "ion_ppc", "electron_ppc", "device", "recipe", "ions_sha256", "electrons_sha256",
           "weights_sha256", "arrays_sha256", "experiment", "control_sha256", "cpu_relative", "tile_relative",
           "leak_fraction")
DIGESTS = ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256")
FIELD_LIMIT, TILE_LIMIT, LEAK_LIMIT = sc.FIELD_LIMIT, 1e-2, 1e-3
LONG_WAVE = 14.0                                       # rho_i^-1, upper edge of the long-wave band
MODE_RADIUS = 64                                       # 2/3 of the 96 Nyquist index at 192^2
N_MY = LENGTH * sc.NX // 2 + 1                         # 97


def mode_count(r):
    """Retained rfft2 modes of a circular cut |m| <= r: m_x >= 0, all signed m_y, origin excluded."""
    mx, my = np.meshgrid(np.arange(r + 1), np.arange(-r, r + 1))
    return int(np.count_nonzero(mx * mx + my * my <= r * r)) - 1


N_MODES = mode_count(MODE_RADIUS)                      # 6490
LABELS = {"C": "T-196 control 96^2, 3.19106 rho_i (logs/t196/seed1)",
          "W": "T-197 wide box 192^2, 6.38212 rho_i (logs/t197/seed1)"}


def canon(x):
    return json.dumps(x, sort_keys=True)


def rel_dict(rel, lim, what):
    if (not isinstance(rel, dict) or set(rel) != {"phi", "db", "e"}
            or not all(type(v) in (int, float) and math.isfinite(v) and 0 <= v < lim for v in rel.values())):
        raise Invalid(f"W matched_start {what} missing or not below {lim}: {rel!r}")
    return rel


# ------------------------------------------------------------------------------------------------- inputs

def load_control(root):
    ctl, info = t196.saved(root, "t196_control.json", "T-196", "T-196 control-only report")
    if ctl.get("mode") != "control_only":
        raise Invalid("findings/t196_control.json is not a control-only report")
    report, c = t196.control_report(root)
    t196.unchanged(report, ctl, "T-196 control")
    d = root / "logs" / "t196" / f"seed{SEED}"
    cmeta = sc.read_json(d / "run.json", "C run.json")
    cplat = sc.read_json(d / "platform.json", "C platform.json")
    if (cmeta.get("series_sha256") != c["series_sha256"] or cmeta.get("diagnostics_sha256") != c["diagnostics_sha256"]
            or cplat.get("versions") != c["platform"]["versions"]):
        raise Invalid("C: T-196 files changed while reading")
    return c, cmeta, cplat, info


def check_config(cfg, ccfg):
    if not isinstance(cfg, dict) or set(cfg) != set(ccfg):
        raise Invalid(f"W: config keys differ from the control's: {sorted(set(cfg or {}) ^ set(ccfg))}")
    want = {k: ccfg[k] * LENGTH for k in DOUBLED}
    want["track_modes"] = [[LENGTH * a for a in m] for m in ccfg["track_modes"]]
    want.update({k: ccfg[k] * COUNT for k in ("n_ion", "n_ele")})
    for k, v in want.items():
        if canon(cfg[k]) != canon(v):
            raise Invalid(f"W: config {k} = {cfg[k]!r}, expected {v!r}")
    diff = sorted(k for k in cfg if k not in CHANGED and not t193.same_value(cfg[k], ccfg[k]))
    if diff:
        raise Invalid(f"W: config differs from the control in {diff}")
    if cfg["ny"] // 2 + 1 != N_MY or cfg["n_ion"] != IONS * cfg["nx"] * cfg["ny"]:
        raise Invalid(f"W: grid {cfg['nx']}x{cfg['ny']} or n_ion {cfg['n_ion']} not 192^2 at {IONS} per cell")
    return {k: cfg[k] for k in CHANGED}


def check_start(ms, cms, start_dir):
    if not isinstance(ms, dict) or set(ms) != set(MS_KEYS):
        raise Invalid(f"W matched_start keys differ: {sorted(set(ms or {}) ^ set(MS_KEYS))}")
    for k, v in (("passed", True), ("seed", SEED), ("ion_ppc", IONS), ("electron_ppc", ELECTRONS),
                 ("recipe", RECIPE), ("experiment", TEST)):
        if not exact(ms[k], v):
            raise Invalid(f"W matched_start {k} = {ms[k]!r}, expected {v!r}")
    if not str(ms["device"]).startswith("cuda"):
        raise Invalid(f"W matched_start device {ms['device']!r} is not cuda")
    t191.hex64(ms, (*DIGESTS, "control_sha256"), "W matched_start")
    if ms["control_sha256"] != cms["arrays_sha256"]:
        raise Invalid("W matched_start control_sha256 differs from the T-196 control arrays_sha256")
    same = [k for k in DIGESTS if ms[k] == cms[k]]
    if same:
        raise Invalid(f"W matched_start {same} equal the 96^2 control's")
    cpu = rel_dict(ms["cpu_relative"], FIELD_LIMIT, "cpu_relative")
    tiles = ms["tile_relative"]
    if not isinstance(tiles, list) or len(tiles) != 4:
        raise Invalid(f"W matched_start tile_relative is not four tiles: {tiles!r}")
    tiles = [rel_dict(t, TILE_LIMIT, f"tile_relative[{i}]") for i, t in enumerate(tiles)]
    leak = ms["leak_fraction"]
    if type(leak) not in (int, float) or not math.isfinite(leak) or not 0 <= leak < LEAK_LIMIT:
        raise Invalid(f"W matched_start leak_fraction {leak!r} not in [0, {LEAK_LIMIT})")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"W initial field archive {p.name} missing or altered")
    return {"recipe": RECIPE, "control_sha256": ms["control_sha256"], "cpu_relative": cpu, "tile_relative": tiles,
            "tile_relative_max": max(max(t.values()) for t in tiles), "leak_fraction": leak}


def load_diagnostics(path, meta, name):
    """t191_score.load_diagnostics with the wide-box band and mode counts."""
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
    want = {**{k: ("f", (sc.N_SAMPLES, N_MY)) for k in t191.BANDS},
            **{k: ("f", (sc.N_SAMPLES,)) for k in t191.MOMENTS},
            "ni": ("c", (sc.N_SAMPLES, N_MODES)), "ne": ("c", (sc.N_SAMPLES, N_MODES))}
    shapes, dtypes = meta.get("diagnostics_shapes") or {}, meta.get("diagnostics_dtypes") or {}
    for k, (kind, shape) in want.items():
        a = z[k]
        if a.dtype.kind != kind or a.shape != shape or not np.all(np.isfinite(a)):
            raise Invalid(f"{name}: {k} {a.dtype} {a.shape} not finite {kind}{shape}")
        if shapes.get(k) != list(shape) or dtypes.get(k) != str(a.dtype):
            raise Invalid(f"{name}: {k} shape or dtype differs from run.json")
    return z


def load_wide(root, c, cmeta, cplat):
    d = root / "logs" / "t197" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "W run.json")
    state = sc.read_json(d / "state.json", "W state.json")
    plat = sc.read_json(d / "platform.json", "W platform.json")
    try:
        for what, a, b in (("run.json", meta, cmeta), ("platform.json", plat, cplat)):
            if set(a) != set(b):
                raise Invalid(f"W {what} keys differ from T-196's: {sorted(set(a) ^ set(b))}")
        for k in ("test", "combo", "complete", "n_steps", "diag_every", "n_samples", "seed", "ion_ppc",
                  "electron_ppc", "dt"):
            if not exact(meta[k], cmeta[k]):
                raise Invalid(f"W: {k} = {meta[k]!r}, control {cmeta[k]!r}")
        changed = check_config(meta["config"], cmeta["config"])
        cfg, ch = meta["config"], meta["config_changes"]
        if (not isinstance(ch, dict) or set(ch) != set(sc.CONFIG_CHANGES)
                or not all(t193.same_value(ch[k], cfg[k]) for k in sc.CONFIG_CHANGES)):
            raise Invalid("W: config_changes inconsistent")
        want = {"identical": True, "reference": REFERENCE}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"W: config_check {meta['config_check']!r}, expected {want!r}")
        ms = meta["matched_start"]
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not isinstance(ms, dict)
                or not all(x == ms.get("device") for x in devs) or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"W: devices {devs!r} not all on the start device or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"W: wall_seconds {wall!r}")
        start = check_start(ms, c["matched_start"], d / "start")
        if state.get("complete") is not True or state.get("matched_start") != ms:
            raise Invalid("W: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] == c[k]:
                raise Invalid(f"W: {k} missing or equal to the control's (a copy)")
        if sorted(meta["series_keys"] or []) != sorted(cmeta["series_keys"] or []):
            raise Invalid("W: series keys differ from the control's")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("W: platform.json sources differ from run.json sources")
        hashes = {n: t193.source_hash(src, n, "W sources") for n in t196.SOURCES}
        bad = [n for n, h in hashes.items() if h != c["sources"][n]]
        if bad:
            raise Invalid(f"W: source hashes differ from the control: {bad}")
        el, ver = plat["elapsed"], plat["versions"]
        if plat["test"] != TEST:
            raise Invalid(f"W: platform.json test {plat['test']!r}")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"W: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        if ver != c["platform"]["versions"] or "A100" not in ver["gpu"] or "80GB" not in ver["gpu"]:
            raise Invalid(f"W: platform versions {ver!r} differ from the control's A100 80GB")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"W: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta["series_keys"])
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"W: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "W")
    diag = load_diagnostics(d / "diagnostics.npz", meta, "W")
    return {"combo": meta["combo"], "g": g, "steps": sc.STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "W"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": ms, "start": start, "sources": hashes, "config_changed": changed,
            "ly": float(cfg["ly"]), "platform": {"elapsed": float(el), "versions": ver},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def compare(mc, mw):
    out = {}
    for q in mc:
        out[q] = {}
        for k in mc[q]:
            co, wo = mc[q][k], mw[q][k]
            r = wo / co if co != 0 else None
            out[q][k] = {"C": co, "W": wo, "W_minus_C": wo - co, "W_over_C": r,
                         "abs_shift": None if r is None else abs(r - 1)}
    return out


def forecasts(fixed):
    out = {}
    for name, q in (("D_shift_lt_10pct", "D"), ("qe_shift_lt_10pct", "qe")):
        co, wo = fixed[q]["total"]["C"], fixed[q]["total"]["W"]
        shift = abs(wo / co - 1) if co > 0 else None
        v = "INCONCLUSIVE" if shift is None else ("HIT" if wo > 0 and shift < SHIFT_LIMIT else "MISS")
        out[name] = {"text": f"C > 0, W > 0 and |W/C - 1| < {SHIFT_LIMIT:g} for {q} on the fixed clock "
                             f"(W = 192^2 wide box, C = 96^2 control)", "C": co, "W": wo, "abs_shift": shift,
                     "verdict": v}
    return out


def band_ky(ly, n):
    return 2 * math.pi * np.arange(n) / ly


def bands(runs, idx, ky):
    """Signed band means per run in physical k_y, and the lowest new band against the long-wave band."""
    mean = {lab: {k: np.mean(r["diag"][k][idx[lab]], axis=0) for k in t191.BANDS} for lab, r in runs.items()}
    long = {lab: (k > 0) & (k <= LONG_WAVE) for lab, k in ky.items()}
    ch = {}
    for k in t191.BANDS:
        new = float(mean["W"][k][1])
        lw = {lab: float(mean[lab][k][long[lab]].sum()) for lab in runs}
        ch[k] = {"W_new_band": new, "W_long_wave": lw["W"], "C_long_wave": lw["C"],
                 "W_minus_C_long_wave": lw["W"] - lw["C"],
                 "new_over_C_long_wave": new / lw["C"] if lw["C"] != 0 else None,
                 "new_over_W_long_wave": new / lw["W"] if lw["W"] != 0 else None,
                 "ky0": {lab: float(mean[lab][k][0]) for lab in runs},
                 "sum": {lab: float(mean[lab][k].sum()) for lab in runs}}
    return {"new_band": {"m_y": 1, "ky": float(ky["W"][1])},
            "long_wave": {"ky": [0.0, LONG_WAVE], "excludes_ky0": True,
                          "m_y": {lab: [int(i) for i in np.nonzero(long[lab])[0]] for lab in runs}},
            "channels": ch}


def diagnostics(runs, idx, ky):
    d = {lab: t191.diag_summary(r["diag"], idx[lab]) for lab, r in runs.items()}
    d["W_minus_C"] = {k: {s: d["W"][k][s] - d["C"][k][s] for s in ("first", "last", "mean")} for k in t191.REPORTED}
    d["long_wave"] = bands(runs, idx, ky)
    return d


def score(root):
    root = Path(root)
    c, cmeta, cplat, ctl_info = load_control(root)
    w = load_wide(root, c, cmeta, cplat)
    runs = {"C": c, "W": w}
    ky = {"C": band_ky(float(cmeta["config"]["ly"]), t191.N_MY), "W": band_ky(w["ly"], N_MY)}
    win = t196.windows(runs)
    fixed = compare(win["m"]["C"], win["m"]["W"])
    primary = {"clock": "fixed", "span": t196.SPAN, "comparison": fixed, "context": win["ctx"],
               "diagnostics": diagnostics(runs, win["idx"], ky), "forecasts": forecasts(fixed)}
    secondary = {"clock": "development", "what": t196.POST_WHAT, "development": win["devs"],
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in win["devs"].items()}}
    if win["sm"] is None:
        secondary.update(comparison=None, reason=win["reason"])
    else:
        secondary.update(windows=win["used"], comparison=compare(win["sm"]["C"], win["sm"]["W"]),
                         diagnostics=diagnostics(runs, win["pi"], ky))
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "design": "notes/marker_qualification.md, T-196 and T-197 domain size at fixed spacing",
           "inputs": {"t196_saved_control": ctl_info, "C": f"logs/t196/seed{SEED}", "W": f"logs/t197/seed{SEED}"},
           "labels": LABELS,
           "config": {"changed": w["config_changed"],
                      "control": {k: cmeta["config"][k] for k in CHANGED}},
           "start": {"W": w["start"], "C": c["start"]},
           "sources": {"W": w["sources"], "C": c["sources"]},
           "platform": {"W": w["platform"], "C": c["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "ky": {"bands": {lab: [float(x) for x in k] for lab, k in ky.items()},
                  "series": {lab: [float(x) for x in r["g"]["ky"]] for lab, r in runs.items()},
                  "units": "rho_i^-1; bands k_y = 2 pi m_y / ly, m_y = 0 .. ny/2"},
           "cost": {"W": w["cost"], "C": c["cost"],
                    "W_over_C_wall": w["cost"]["wall_seconds"] / c["cost"]["wall_seconds"],
                    "W_elapsed": w["platform"]["elapsed"], "C_elapsed": c["platform"]["elapsed"],
                    "W_over_C_elapsed": w["platform"]["elapsed"] / c["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: t196.record_ends(r) for lab, r in runs.items()},
           "primary": primary, "secondary": secondary,
           "definitions": {**t196.DEFINITIONS, "ratio": "W/C", "difference": "W - C", "abs_shift": "|W/C - 1|",
                           "long_wave": f"sum of signed band means over 0 < k_y <= {LONG_WAVE:g} rho_i^-1",
                           "new_band": "W band m_y = 1, below the control's lowest k_y > 0"},
           "prediction": "fixed clock, scored separately: |W/C - 1| < 0.10 with C, W > 0 for D and for qe; "
                         "non-positive C mean INCONCLUSIVE",
           "caveat": "one pair (one draw per box size): domain sensitivity only, no pooling, no intervals, no "
                     "qualification; a small shift cannot rule out modes longer than the wide box; band values are "
                     "per discrete band, so compare sums over physical k_y ranges; work and source not integrated"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = score(a.root)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t197_score.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    print(TEST, {k: (v["abs_shift"], v["verdict"]) for k, v in out["primary"]["forecasts"].items()},
          f"wall W/C {out['cost']['W_over_C_wall']:.3f}, elapsed W/C {out['cost']['W_over_C_elapsed']:.3f}",
          flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
