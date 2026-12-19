"""T-150: profile and exactness gates for the drift-wave box (opentrap.lhd_box2d).

Modes (one per launcher job; see the T-150 brief):
  --gate1 save|check --ref PATH     CPU device, bit-for-bit reference of five small cases (gate 1)
  --profile LABEL --setups A,B,C    per-bucket step timing on the GPU (synchronised timers, no graph capture)
  --stripes LABEL --setups A,B      the stripe-count scan (grid_fp32 runs)
  --gate2a                          one field solve, single against double precision, same markers
Results are merged into findings/t150_box_speedup.json under the given label.

Set-ups:
  A  run 2a S2|d0.2: d 0.2, tau 1, beta 0.3, sigma 0.645, k rho_e 0.325, 10 wavelengths, grid 96, 128 a cell,
     em + ion grad-B, dt_lh 0.2, diagnostics every 87 steps (run_nl's cadence for gamma 0.1743)
  B  A with the box and the grid doubled (grid 192, 128 a cell)
  C  run 2b (notes/t145_stage2_spec.md section 6): d 0.22, k_cut_abs 16, box 27 rho_i, dt_lh 0.4, eta (0, 0),
     em + ion grad-B; grid 208 (the cut at 2/3 of the Nyquist wavenumber), 128 a cell; diagnostics every 223 steps
     (run_nl's cadence for the A4 band growth 0.034 at dt_lh 0.4)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np  # noqa: E402

OUT = ROOT / "findings" / "t150_box_speedup.json"
M_D = 3670.48


def _cfg_common(B, **kw):
    return B.BoxConfig(**kw)


def setup_cfg(B, name, **over):
    rho_e = math.sqrt(1.0 / M_D)
    if name in ("A", "B"):
        mult = 1 if name == "A" else 2
        kre = 0.325
        L = mult * 10 * 2 * math.pi / (kre / rho_e)
        n = 96 * mult
        kw = dict(d=0.2, lx=L, ly=L, nx=n, ny=n, n_ion=128 * n * n, n_ele=128 * n * n, t_end=1.0, tau=1.0, beta=0.3,
                  sigma=0.645, mass_ratio=M_D, dt_lh=0.2, seed_noise=1e-3, diag_every=87,
                  track_modes=((0, 10 * mult), (0, 5 * mult)), em=True, ion_grad_b=True)
    elif name == "C":
        L, n = 27.0, 208
        kw = dict(d=0.22, lx=L, ly=L, nx=n, ny=n, n_ion=128 * n * n, n_ele=128 * n * n, t_end=1.0, tau=1.0, beta=0.3,
                  sigma=0.645, mass_ratio=M_D, dt_lh=0.4, seed_noise=1e-3, diag_every=223, k_cut_abs=16.0,
                  track_modes=((0, 20),), em=True, ion_grad_b=True)
    else:
        raise ValueError(name)
    kw.update(over)
    return B.BoxConfig(**kw)


# ------------------------------------------------------------------------------------------------
# gate 1: CPU bit for bit
# ------------------------------------------------------------------------------------------------

def gate1_cases(B):
    k = 0.65 * math.sqrt(M_D)
    L = 2 * 2 * math.pi / k
    dt = 0.2 / math.sqrt(M_D)
    base = dict(d=0.3, lx=L, ly=L, nx=16, ny=16, n_ion=1024, n_ele=1024, t_end=50 * dt, tau=1.0, beta=0.3,
                sigma=0.645, mass_ratio=M_D, seed_noise=1e-2, diag_every=10, track_modes=((0, 2), (1, 1)))
    k_def = B.BoxConfig(**base).k_cut
    return {
        "i_stage1_nl": B.BoxConfig(**base),
        "ii_stage2_em_igb_nl": B.BoxConfig(**base, em=True, ion_grad_b=True),
        "iii_linear_mode": B.BoxConfig(**{**base, "seed_noise": 0.0}, linear=True, modes=((0, 2),), seed_mode=(0, 2),
                                       seed_amp=1e-6, em=True, ion_grad_b=True),
        "iv_k_cut_abs": B.BoxConfig(**base, em=True, ion_grad_b=True, k_cut_abs=0.55 * k_def),
        "v_zero_ky0_stage1": B.BoxConfig(**base, zero_ky0=True),
    }


def gate1_arrays(B, cfg):
    """Every recorded diagnostic array of run_box and the final marker arrays after n_steps (CPU)."""
    out = {}
    res = B.run_box(cfg, device="cpu")
    for k, v in res.summary_arrays().items():
        out["res." + k] = v
    for m, v in res.modes.items():
        out[f"mode.{m[0]}_{m[1]}"] = v
    for k, v in res.extra.items():
        if isinstance(v, np.ndarray):
            out["extra." + k] = v
        elif isinstance(v, dict):
            for m, z in v.items():
                out[f"extra.{k}.{m[0]}_{m[1]}"] = np.asarray(z)
    m = B.load_markers(cfg)
    box = B._Device(cfg, "cpu", m)
    for _ in range(cfg.n_steps):
        box.step()
    st = box.state()
    out["final.ions"] = st["ions"]
    out["final.ele"] = st["ele"]
    return out


def gate1(B, mode, ref):
    B._ensure_warp_init()
    res = {}
    t0 = time.perf_counter()
    for name, cfg in gate1_cases(B).items():
        arrs = gate1_arrays(B, cfg)
        if mode == "save":
            np.savez_compressed(Path(ref).with_name(Path(ref).stem + f"_{name}.npz"), **arrs)
            res[name] = {"saved": len(arrs), "steps": cfg.n_steps}
        else:
            z = np.load(Path(ref).with_name(Path(ref).stem + f"_{name}.npz"))
            bad = [k for k in z.files if k not in arrs or not np.array_equal(z[k], arrs[k])]
            missing = [k for k in arrs if k not in z.files]
            res[name] = {"arrays": len(z.files), "steps": cfg.n_steps, "all_equal": not bad, "differ": bad,
                         "new_arrays": missing}
        print(name, json.dumps(res[name]), flush=True)
    res["seconds"] = time.perf_counter() - t0
    return res


# ------------------------------------------------------------------------------------------------
# profile
# ------------------------------------------------------------------------------------------------

BUCKETS = ("zero", "dep_e", "dep_i", "reduce", "spectral", "push_i", "push_e", "rest")


def profile_setup(B, cfg, n_warm=3, n_steps=30, n_diag=3, markers=None):
    import warp as wp
    dev = "cuda:0"
    t_l = time.perf_counter()
    m = B.load_markers(cfg) if markers is None else markers
    box = B._Device(cfg, dev, m)
    load_s = time.perf_counter() - t_l
    for _ in range(n_warm):
        box.step()
    box.reset_slot()
    box.diag_enqueue()
    wp.synchronize_device(dev)
    # steps with bucket timers (each bucket bracketed by a device synchronisation)
    box.prof = {b: 0.0 for b in BUCKETS}
    wall = 0.0
    for _ in range(n_steps):
        wp.synchronize_device(dev)
        t0 = time.perf_counter()
        box._prof_t = t0
        box.step()
        wp.synchronize_device(dev)
        t1 = time.perf_counter()
        box.prof["rest"] += t1 - box._prof_t
        wall += t1 - t0
    prof = dict(box.prof)
    box.prof = None
    # the same steps without the bucket synchronisations (the step's own time)
    wp.synchronize_device(dev)
    t0 = time.perf_counter()
    for _ in range(n_steps):
        box.step()
    wp.synchronize_device(dev)
    plain = (time.perf_counter() - t0) / n_steps
    # diagnostics, amortised over the production cadence
    wp.synchronize_device(dev)
    t0 = time.perf_counter()
    for _ in range(n_diag):
        box.reset_slot()
        box.diag_enqueue()
    wp.synchronize_device(dev)
    diag = (time.perf_counter() - t0) / n_diag
    per_step = {b: 1e3 * v / n_steps for b, v in prof.items()}
    per_step["diag_amortised"] = 1e3 * diag / cfg.diag_every
    total = sum(per_step.values())
    n_mk = cfg.n_ion + cfg.n_ele
    out = {"config": {"nx": cfg.nx, "lx": cfg.lx, "n_ion": cfg.n_ion, "n_ele": cfg.n_ele, "em": cfg.em,
                      "ion_grad_b": cfg.ion_grad_b, "dt_lh": cfg.dt_lh, "k_cut_rho_e": cfg.k_cut * cfg.rho_e,
                      "diag_every": cfg.diag_every, "grid_fp32": bool(getattr(cfg, "grid_fp32", False)),
                      "n_stripes": int(box.ns),
                      "mean_ring_points": float(np.mean(m["nring"]))},
           "steps_timed": n_steps, "load_s": load_s,
           "ms_per_step": per_step, "share": {b: v / total for b, v in per_step.items()},
           "ms_per_step_bucketed_total": total, "ms_per_step_plain": 1e3 * plain,
           "ms_per_step_plain_with_diag": 1e3 * plain + per_step["diag_amortised"],
           "diag_ms_each": 1e3 * diag,
           "marker_steps_per_s": n_mk / (plain + diag / cfg.diag_every)}
    del box
    return out


def sort_markers_by_cell(cfg, m, which=("ele",)):
    """Diagnostic only (T-150 report): the same markers permuted into cell order (row-major y, x), electrons with
    their per-electron arrays; the physics and the marker set are unchanged."""
    out = dict(m)
    if "ele" in which:
        e = m["ele"]
        cx = np.floor(e[0] * cfg.nx / cfg.lx).astype(np.int64) % cfg.nx
        cy = np.floor(e[1] * cfg.ny / cfg.ly).astype(np.int64) % cfg.ny
        p = np.argsort(cy * cfg.nx + cx, kind="stable")
        out["ele"] = np.ascontiguousarray(e[:, p])
        for k in ("s", "radius", "nring", "phase"):
            out[k] = np.ascontiguousarray(m[k][p])
    if "ions" in which:
        u = m["ions"]
        cx = np.floor(u[0] * cfg.nx / cfg.lx).astype(np.int64) % cfg.nx
        cy = np.floor(u[1] * cfg.ny / cfg.ly).astype(np.int64) % cfg.ny
        p = np.argsort(cy * cfg.nx + cx, kind="stable")
        out["ions"] = np.ascontiguousarray(u[:, p])
    return out


def merge_out(path, key, value):
    data = {}
    if path.exists():
        data = json.loads(path.read_text(encoding="utf-8"))
    cur = data
    *parents, last = key
    for p in parents:
        cur = cur.setdefault(p, {})
    cur[last] = value
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1, default=float), encoding="utf-8")
    tmp.replace(path)


# ------------------------------------------------------------------------------------------------
# gates 2b, 2c and step 3: rows of findings/t145_lhd_box.json (units added to scripts/t145_lhd_box.py for T-150)
# ------------------------------------------------------------------------------------------------

T145_CKPT = ROOT / "findings" / "t145_lhd_box.checkpoint.jsonl"
T145_SERIES = ROOT / "logs" / "t145_series"


def t145_rows(keys):
    rows = {}
    for line in T145_CKPT.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        if rec.get("key") in keys:
            rows[rec["key"]] = rec["value"]
    return rows


def _rel(a, b):
    return (b - a) / abs(a)


def gate2b_step3():
    """Gate 2b (linear: em yardstick at d 0.2 within 0.2 % in growth and frequency; band unit A4 within 1 % in
    growth) and step 3 (A4 at dt_lh 0.4 against 0.2, single precision both, within 0.5 %)."""
    em_d, em_f = "S2|d0.2|lin", "S2|d0.2|lin|f32"
    a4_d, a4_f, a4_f4 = "A2|A4|d0.22|em|igb|band", "A2|A4|d0.22|em|igb|band|f32", "A2|A4|d0.22|em|igb|band|f32|dt0.4"
    a4_dn = "A2|A4|d0.22|em|igb|band|f64"
    r = t145_rows({em_d, em_f, a4_d, a4_f, a4_f4, a4_dn})
    out = {}
    if a4_dn in r:                                     # the double unit rerun with the current diagnostic spacing
        r["A4_on_file_old_sampling"] = r[a4_d]
        r[a4_d] = r[a4_dn]
    if em_d in r and em_f in r:
        a, b = r[em_d], r[em_f]
        out["em_unit_d0.2"] = {"double": {"gamma": a["box_gamma"], "wr": a["box_wr"], "kre_box": a["kre_box"]},
                               "fp32": {"gamma": b["box_gamma"], "wr": b["box_wr"], "kre_box": b["kre_box"]},
                               "rel_gamma": _rel(a["box_gamma"], b["box_gamma"]),
                               "rel_wr": _rel(a["box_wr"], b["box_wr"]), "tol": 0.002}
        e = out["em_unit_d0.2"]
        e["pass"] = bool(abs(e["rel_gamma"]) < 0.002 and abs(e["rel_wr"]) < 0.002)
    if a4_d in r and a4_f in r:
        a, b = r[a4_d], r[a4_f]
        out["A4_band"] = {"double": {"gamma": a["box_gamma"], "wr": a["box_wr"], "krhoi_box": a["krhoi_box"]},
                          "fp32": {"gamma": b["box_gamma"], "wr": b["box_wr"], "krhoi_box": b["krhoi_box"]},
                          "rel_gamma": _rel(a["box_gamma"], b["box_gamma"]), "rel_wr": _rel(a["box_wr"], b["box_wr"]),
                          "tol_gamma": 0.01}
        out["A4_band"]["pass"] = bool(abs(out["A4_band"]["rel_gamma"]) < 0.01)
        out["A4_band"]["double_key"] = a4_dn if a4_dn in t145_rows({a4_dn}) else a4_d
        old = r.get("A4_on_file_old_sampling")
        if old is not None:
            out["A4_band"]["double_on_file_T_over_400_sampling"] = {
                "gamma": old["box_gamma"], "wr": old["box_wr"],
                "rel_gamma_fp32": _rel(old["box_gamma"], b["box_gamma"])}
    if a4_f in r and a4_f4 in r:
        a, b = r[a4_f], r[a4_f4]
        out["step3_A4_dt0.4"] = {"dt0.2_fp32": {"gamma": a["box_gamma"], "wr": a["box_wr"], "wall_s": a["wall_s"]},
                                 "dt0.4_fp32": {"gamma": b["box_gamma"], "wr": b["box_wr"], "wall_s": b["wall_s"]},
                                 "rel_gamma": _rel(a["box_gamma"], b["box_gamma"]),
                                 "rel_wr": _rel(a["box_wr"], b["box_wr"]), "tol_gamma": 0.005}
        s = out["step3_A4_dt0.4"]
        s["pass"] = bool(abs(s["rel_gamma"]) < 0.005)
        if a4_d in r:
            s["rel_gamma_vs_double_dt0.2"] = _rel(r[a4_d]["box_gamma"], b["box_gamma"])
    print(json.dumps(out, indent=1, default=float), flush=True)
    return out


def gate2c(B):
    """Gate 2c: S2|d0.2|f32 against S2|d0.2 (same seeds).  Linear-phase growth within 0.5 %; D, rms e phi/T_e,
    db/B, Q_i, Q_e over the same averaging window (the double run's saturated window, cut at the shorter run's
    end) each within two combined standard errors and within 10 %; Gamma_e/Gamma_i within 1 % of 1; electron
    markers across the peak resonance unchanged."""
    kd, kf = "S2|d0.2", "S2|d0.2|f32"
    r = t145_rows({kd, kf})
    a, b = r[kd], r[kf]
    d = a["d"]
    out = {"rows": {kd: {k: a.get(k) for k in ("box_gamma_linear", "box_gamma_mode_own", "D", "D_err",
                                               "phi_rms_eTe", "Q_i", "Q_e", "sat_window", "t_end", "wall_s",
                                               "marker_steps_per_s", "flux_e_over_i_sat", "db_rms_sat")},
                    kf: {k: b.get(k) for k in ("box_gamma_linear", "box_gamma_mode_own", "D", "D_err",
                                               "phi_rms_eTe", "Q_i", "Q_e", "sat_window", "t_end", "wall_s",
                                               "marker_steps_per_s", "flux_e_over_i_sat", "db_rms_sat", "flags")}}}
    out["linear_growth"] = {"double": a["box_gamma_linear"], "fp32": b["box_gamma_linear"],
                            "rel": _rel(a["box_gamma_linear"], b["box_gamma_linear"]), "tol": 0.005}
    out["linear_growth"]["pass"] = bool(abs(out["linear_growth"]["rel"]) < 0.005)
    sd = np.load(T145_SERIES / "S2_d0.2.npz")
    sf = np.load(T145_SERIES / "S2_d0.2_f32.npz")
    t0 = float(a["sat_window"][0])
    t1 = float(min(a["sat_window"][1], sf["t"][-1], sd["t"][-1]))
    out["window"] = [t0, t1]

    def stats(s):
        sel = (s["t"] >= t0) & (s["t"] <= t1 + 1e-9)
        res = {"n_points": int(np.count_nonzero(sel))}
        m, e = B.block_mean(0.5 * (s["gi"][sel] + s["ge"][sel]), 8)
        res["D"] = (m / d, e / d)
        for nm, key in (("Q_i", "qi"), ("Q_e", "qe")):
            m, e = B.block_mean(s[key][sel], 8)
            res[nm] = (m, e)
        for nm, key in (("phi_rms_eTe", "phi"), ("db_rms", "dbr")):
            m, e = B.block_mean(s[key][sel] ** 2, 8)          # rms averaged as squares; error propagated
            res[nm] = (math.sqrt(m), e / (2.0 * math.sqrt(m)))
        gi, ge = float(np.mean(s["gi"][sel])), float(np.mean(s["ge"][sel]))
        res["flux_e_over_i"] = ge / gi
        return res

    xd, xf = stats(sd), stats(sf)
    comp = {}
    for nm in ("D", "phi_rms_eTe", "db_rms", "Q_i", "Q_e"):
        (ma, ea), (mb, eb) = xd[nm], xf[nm]
        se = math.sqrt(ea * ea + eb * eb)
        comp[nm] = {"double": ma, "double_err": ea, "fp32": mb, "fp32_err": eb, "rel": _rel(ma, mb),
                    "diff_over_combined_se": (mb - ma) / se if se > 0 else None,
                    "pass": bool(abs(mb - ma) <= 2.0 * se and abs(mb - ma) <= 0.1 * abs(ma))}
    out["saturated_same_window"] = comp
    out["flux_e_over_i"] = {"double_window": xd["flux_e_over_i"], "fp32_window": xf["flux_e_over_i"],
                            "fp32_row_own_window": b.get("flux_e_over_i_sat"),
                            "pass": bool(abs(xf["flux_e_over_i"] - 1.0) < 0.01)}
    ra, rb = a.get("electron_resonance", {}), b.get("electron_resonance", {})
    out["electron_resonance"] = {"double": ra, "fp32": rb,
                                 "pass": bool(all(abs(ra[k]["markers_across"] - rb[k]["markers_across"]) < 1e-9
                                                  for k in ("kernel", "box_linear") if k in ra and k in rb))}
    out["n_points"] = {"double": xd["n_points"], "fp32": xf["n_points"]}
    out["pass"] = bool(out["linear_growth"]["pass"] and all(c["pass"] for c in comp.values())
                       and out["flux_e_over_i"]["pass"] and out["electron_resonance"]["pass"])
    print(json.dumps(out, indent=1, default=float), flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--gate1", choices=("save", "check"))
    ap.add_argument("--ref", default=str(ROOT / "logs" / "t150_gate1" / "ref.npz"))
    ap.add_argument("--label", default=None, help="gate-1 check label (stored in the output)")
    ap.add_argument("--profile", default=None, help="profile label: before, after_step1, after_step2, ...")
    ap.add_argument("--setups", default="A,B,C")
    ap.add_argument("--steps", type=int, default=30)
    ap.add_argument("--grid-fp32", action="store_true")
    ap.add_argument("--n-stripes", type=int, default=None)
    ap.add_argument("--stripes", default=None, help="stripe-scan label (grid_fp32)")
    ap.add_argument("--gate2a", action="store_true")
    ap.add_argument("--gate2b", action="store_true", help="gate 2b and step 3 from the T-145 rows")
    ap.add_argument("--gate2c", action="store_true", help="gate 2c from the T-145 rows and series")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--sort", default="", help="diagnostic: permute markers into cell order (ele, ions or ele,ions)")
    args = ap.parse_args(argv)
    from opentrap.runctl import lower_priority
    lower_priority("idle")
    from opentrap import lhd_box2d as B
    B._ensure_warp_init()
    pause = Path(os.environ.get("USERPROFILE", str(Path.home()))) / ".opentrap" / "PAUSE"
    if args.gate1:
        Path(args.ref).parent.mkdir(parents=True, exist_ok=True)
        r = gate1(B, args.gate1, args.ref)
        if not args.no_write:
            merge_out(OUT, ("gate1", args.label or args.gate1), r)
        ok = all(v.get("all_equal", True) for k, v in r.items() if isinstance(v, dict))
        return 0 if ok else 3
    if args.profile:
        for name in args.setups.split(","):
            if pause.exists():
                print("PAUSE set: stopping before set-up", name, flush=True)
                return 75
            over = {}
            if args.grid_fp32:
                over["grid_fp32"] = True
            if args.n_stripes:
                over["n_stripes"] = args.n_stripes
            cfg = setup_cfg(B, name, **over)
            mk = None
            if args.sort:
                mk = sort_markers_by_cell(cfg, B.load_markers(cfg), tuple(args.sort.split(",")))
            r = profile_setup(B, cfg, n_steps=args.steps, markers=mk)
            r["sorted"] = args.sort
            print(name, json.dumps({"ms": r["ms_per_step"], "plain": r["ms_per_step_plain"],
                                    "rate": r["marker_steps_per_s"]}, default=float), flush=True)
            if not args.no_write:
                merge_out(OUT, ("profiles", args.profile, name), r)
        return 0
    if args.stripes:
        for name in args.setups.split(","):
            mk = B.load_markers(setup_cfg(B, name))
            for ns in (4, 8, 16):
                if pause.exists():
                    return 75
                cfg = setup_cfg(B, name, grid_fp32=True, n_stripes=ns)
                r = profile_setup(B, cfg, n_steps=args.steps, markers=mk)
                print(name, ns, r["ms_per_step_plain"], r["marker_steps_per_s"], flush=True)
                if not args.no_write:
                    merge_out(OUT, ("stripe_scan", args.stripes, name, str(ns)), r)
        return 0
    if args.gate2b:
        r = gate2b_step3()
        if not args.no_write:
            for k, v in r.items():
                key = ("gate3", k) if k.startswith("step3") else ("gate2", "b_" + k)
                merge_out(OUT, key, v)
        return 0 if all(v.get("pass") for v in r.values()) else 3
    if args.gate2c:
        r = gate2c(B)
        if not args.no_write:
            merge_out(OUT, ("gate2", "c_nonlinear_S2_d0.2"), r)
        return 0 if r["pass"] else 3
    if args.gate2a:
        r = gate2a(B)
        if not args.no_write:
            merge_out(OUT, ("gate2", "a_field_solve"), r)
        return 0 if r["pass"] else 3
    ap.error("nothing to do")


def gate2a(B):
    """One field solve from identical markers, weights at nonlinear amplitude (1e-2 noise plus a 0.05 mode), set-up A,
    single against double precision grids: E_x, E_y, db differ by less than 1e-5 of their rms."""
    import warp as wp
    dev = "cuda:0"
    out = {}
    fields = {}
    for fp32 in (False, True):
        cfg = setup_cfg(B, "A", seed_noise=1e-2, seed_mode=(0, 10), seed_amp=0.05, grid_fp32=fp32)
        m = B.load_markers(cfg)
        box = B._Device(cfg, dev, m)
        box.field_from(box.ionss, box.eles)
        wp.synchronize_device(dev)
        fields[fp32] = {k: v for k, v in zip(("ex", "ey", "db"), box.fields_numpy())}
        del box
    for k in ("ex", "ey", "db"):
        a, b = fields[False][k], fields[True][k]
        rms = float(np.sqrt(np.mean(a * a)))
        err = float(np.max(np.abs(b - a)))
        out[k] = {"rms": rms, "max_abs_diff": err, "max_rel_to_rms": err / rms if rms else None,
                  "rms_diff_rel": float(np.sqrt(np.mean((b - a) ** 2))) / rms if rms else None}
    out["pass"] = all(out[k]["max_rel_to_rms"] is not None and out[k]["max_rel_to_rms"] < 1e-5
                      for k in ("ex", "ey", "db"))
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    sys.exit(main())
