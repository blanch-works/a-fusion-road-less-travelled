"""T-168: matched starts through the production single-precision field calculation (CPU, t = 0, no steps).

Design: findings/t161_transport_audit.md, section T-168; lab record row T-168.  No time integration, no GPU, no
production code changed.

The four T-167 prescribed loads (S2|d0.2 em box, 96^2, d = 0.2; 128 and 256 markers per cell; RNG seeds 1 and 2)
are rebuilt with the T-167 functions: production BoxConfig captured from t145_lhd_box.run_nl with rng_seed
overridden, markers from the real opentrap.lhd_box2d.load_markers once per setting, non-weight fingerprint
compared with findings/t167_start_audit.json, ion weights replaced by sum_m 2 a cos[2 pi (mx x/Lx + my y/Ly) +
phi_m] on a copy.  Electron weights stay zero (as loaded), so Nbar_e = Pbar_e = 0.

Production path: opentrap.lhd_box2d._Device(cfg, "cpu", markers) (grid_fp32, em, stage-2 kernels), one call of
field_from(ions0, ele0): FP32 deposit and stripes, FP64 reduction and spectral 2 x 2 solve, FP32 interleaved
fields.  No step is taken; the device is always the CPU.

Independent reference (NumPy/SciPy FP64): periodic CIC deposit rho[y, x] (t167 cic_deposit), n_hat =
rfft2(rho) / N on the half plane [my, mx], mx = 0..nx/2, my from fftfreq.  Retained modes: 0 < |m| <= 32
(m = (mx, my), the Nyquist row and column excluded), from np.fft only.  At each retained mode, b = k^2 rho_e^2,
D = k^2 lambda_De^2 + 1 - ive(0, b), g = ive(0, b) - ive(1, b), a = beta_e g / 2, c = 1 + beta_e g,
S = sinc^2(mx/nx) sinc^2(my/ny):  np.linalg.solve([[D, g], [-a, c]], [n_hat / S^2, 0]) = [phi/tau, db].
rho_e^2 = tau/M, lambda_De^2 = rho_e^2/sigma, beta_e = beta tau/(1 + tau) from the config's base fields.

Norms: relative complex L2 over the retained modes, each half-plane entry counted with its multiplicity in the
full plane (2 for 0 < mx < nx/2, 1 on the mx = 0 axis, where +my and -my are both stored).  Real-space E is
compared as a vector, sqrt(sum |E_a - E_b|^2) / sqrt(sum |E_b|^2).  E(x) = irfft2(-i k phi_hat nx ny).

Preregistered (T-168): production n_i, phi, db vs reference < 1e-5 relative L2 in every setting; electron
deposited density and pressure exactly zero; matched 256 vs 128 phi and db spectra and vector E < 1 % for both
seeds.  Also reported, not gated: production E (FP32 fields) vs irfft2 of the reference and of the production
phi, db in real space, a solve-only comparison from the production density, and SHA-256 hashes.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-168 start fields" --expect-seconds 1800
      --self-reporting --detach -- scripts/t168_start_fields.py > out.txt 2>&1
PAUSE is honoured between and inside settings (exit 3); each finished setting is checkpointed (JSONL record in
logs/ plus a .npz of its production spectra and fields) and a resume restores it.  Exit 2 on invalid inputs, 4 on
a non-finite result, 0 with findings/t168_start_fields.json written.
"""
from __future__ import annotations

import argparse
import dataclasses
import gc
import hashlib
import io
import json
import math
import os
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import numpy as np
from scipy.special import ive

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import t167_start_audit as T167  # noqa: E402

DEVICE = "cpu"
M_CUT = 32
GATES = {"spectral_rel_l2_lt": 1e-5, "matched_rel_l2_lt": 1e-2}
SPECTRAL = ("density", "phi", "db")
MATCHED = ("phi", "db", "e")


# ---------------------------------------------------------------------------------------------- pure pieces

def half_plane_modes(nx, ny):
    """Integer mode grids (MX, MY), shape (ny, nx//2 + 1), in the rfft2 layout [my, mx]."""
    mx = np.fft.rfftfreq(nx, 1.0 / nx)
    my = np.fft.fftfreq(ny, 1.0 / ny)
    MX, MY = np.meshgrid(mx, my)
    return MX, MY


def retained_mask(nx, ny, m_cut=M_CUT):
    """0 < |m| <= m_cut on the half plane; the Nyquist column (2 mx = nx) and row (2 |my| = ny) never kept."""
    MX, MY = half_plane_modes(nx, ny)
    m2 = MX ** 2 + MY ** 2
    keep = (m2 > 0) & (m2 <= m_cut ** 2)
    keep &= 2 * MX != nx
    keep &= 2 * np.abs(MY) != ny
    return keep


def multiplicity(nx, ny):
    """Full-plane count of each half-plane entry: 1 on the mx = 0 axis (and the Nyquist column), else 2."""
    MX, _ = half_plane_modes(nx, ny)
    return np.where((MX == 0) | (2 * MX == nx), 1.0, 2.0)


def rel_l2(a, b, mask, mult):
    """||a - b|| / ||b|| over the masked half-plane entries, each weighted by its full-plane multiplicity."""
    w = mult[mask]
    num = np.sum(w * np.abs(a[mask] - b[mask]) ** 2)
    den = np.sum(w * np.abs(b[mask]) ** 2)
    return float(math.sqrt(num / den)) if den > 0 else float("nan")


def vec_rel_l2(ax, ay, bx, by):
    """Vector real-space ||(ax, ay) - (bx, by)|| / ||(bx, by)||."""
    num = np.sum((ax - bx) ** 2 + (ay - by) ** 2)
    den = np.sum(bx ** 2 + by ** 2)
    return float(math.sqrt(num / den)) if den > 0 else float("nan")


def vec2_complex(a):
    """Warp vec2d array (..., 2) as complex128."""
    a = np.asarray(a, dtype=np.float64)
    return a[..., 0] + 1j * a[..., 1]


def solve_params(cfg):
    return {"lx": float(cfg.lx), "ly": float(cfg.ly), "nx": int(cfg.nx), "ny": int(cfg.ny), "tau": float(cfg.tau),
            "mass_ratio": float(cfg.mass_ratio), "sigma": float(cfg.sigma), "beta": float(cfg.beta)}


def reference_density(x, y, w, lx, ly, nx, ny, chunk=T167.CHUNK):
    """FP64 periodic CIC, then rfft2 / N on the half plane [my, mx]."""
    rho = T167.cic_deposit(x, y, w, lx, ly, nx, ny, chunk)
    return np.fft.rfft2(rho) / len(w)


def reference_solve(n_hat, p, mask):
    """Per retained mode, solve [[D, g], [-a, c]] [phi/tau, db] = [n_hat / S^2, 0]; zero elsewhere."""
    nx, ny = p["nx"], p["ny"]
    MX, MY = half_plane_modes(nx, ny)
    k2 = (2 * math.pi * MX / p["lx"]) ** 2 + (2 * math.pi * MY / p["ly"]) ** 2
    rho_e2 = p["tau"] / p["mass_ratio"]
    lam2 = rho_e2 / p["sigma"]
    beta_e = p["beta"] * p["tau"] / (1.0 + p["tau"])
    kk = k2[mask]
    b = kk * rho_e2
    g0, g1 = ive(0, b), ive(1, b)
    D = kk * lam2 + 1.0 - g0
    g = g0 - g1
    a = 0.5 * beta_e * g
    c = 1.0 + beta_e * g
    S = (np.sinc(MX / nx) ** 2 * np.sinc(MY / ny) ** 2)[mask]
    A = np.empty((len(kk), 2, 2), dtype=complex)
    A[:, 0, 0], A[:, 0, 1], A[:, 1, 0], A[:, 1, 1] = D, g, -a, c
    rhs = np.zeros((len(kk), 2, 1), dtype=complex)
    rhs[:, 0, 0] = n_hat[mask] / S ** 2
    sol = np.linalg.solve(A, rhs)[..., 0]
    phi = np.zeros(n_hat.shape, dtype=complex)
    db = np.zeros(n_hat.shape, dtype=complex)
    phi[mask] = p["tau"] * sol[:, 0]
    db[mask] = sol[:, 1]
    return phi, db


def real_field(f_hat, nx, ny):
    """Real grid field [y, x] whose normalised half-plane spectrum is f_hat (production inverse convention)."""
    return np.fft.irfft2(f_hat * (nx * ny), s=(ny, nx))


def e_from_phi(phi_hat, lx, ly, nx, ny):
    """(E_x, E_y) = irfft2(-i k phi_hat nx ny)."""
    MX, MY = half_plane_modes(nx, ny)
    kx, ky = 2 * math.pi * MX / lx, 2 * math.pi * MY / ly
    return real_field(-1j * kx * phi_hat, nx, ny), real_field(-1j * ky * phi_hat, nx, ny)


def sha(a):
    a = np.ascontiguousarray(a)
    h = hashlib.sha256(f"{a.dtype}{a.shape}".encode())
    h.update(a.tobytes())
    return h.hexdigest()


# ---------------------------------------------------------------------------------------------- production call

def production_fields(B, cfg, markers):
    """One production field_from on the CPU device at t = 0.  Returns (arrays, info)."""
    import warp as wp
    B._ensure_warp_init()
    dev = B._Device(cfg, DEVICE, markers)
    if not (dev.f32 and dev.em and dev.stage2):
        raise ValueError("expected the grid_fp32 electromagnetic stage-2 path")
    dev.field_from(dev.ions0, dev.ele0)
    wp.synchronize_device(DEVICE)
    out = {k: vec2_complex(getattr(dev, k).numpy()) for k in ("ni_hat", "ne_hat", "pe_hat", "phi_hat", "db_hat")}
    ex, ey, db = dev.fields_numpy()
    out.update(ex=np.array(ex, dtype=np.float64), ey=np.array(ey, dtype=np.float64),
               db_real=np.array(db, dtype=np.float64))
    src = {k: float(np.max(np.abs(getattr(dev, k).numpy()))) for k in ("src_e", "src_pa", "src_pc", "src_ps")}
    info = {"keep": dev.keep.numpy().astype(bool), "n_kept": int(dev.n_kept), "n_stripes": int(dev.ns),
            "device_weights": dev.ions0.numpy()[4].copy(), "electron_sources_max_abs": src}
    del dev
    gc.collect()
    return out, info


# ---------------------------------------------------------------------------------------------- one setting

def audit_setting(cfg, recipe, amp, load, fields, expected_fp, check=lambda: None, chunk=T167.CHUNK):
    """Load once, prescribe ion weights on a copy, run the production field call and the FP64 reference.
    ``fields(cfg, markers) -> (arrays, info)`` is production_fields bound to the module (injectable for tests).
    Returns (record, arrays to keep for the matched comparison)."""
    t0 = time.perf_counter()
    state = load(cfg)
    fp0 = T167.fingerprint(state)
    ions = state["ions"]
    n = ions.shape[1]
    if n != cfg.n_ion:
        raise ValueError("marker count differs from the config")
    w = T167.prescribed_weights(ions[0], ions[1], cfg.lx, cfg.ly, recipe, amp, check)
    check()
    markers = dict(state)
    markers["ions"] = ions.copy()
    markers["ions"][4] = w
    ele_w_zero = bool(not np.any(state["ele"][2]))
    n_ref = reference_density(ions[0], ions[1], w, cfg.lx, cfg.ly, cfg.nx, cfg.ny, chunk)
    check()
    prod, info = fields(cfg, markers)
    fp1 = T167.fingerprint(markers)
    del markers, state, ions
    gc.collect()
    nx, ny = cfg.nx, cfg.ny
    mask, mult = retained_mask(nx, ny), multiplicity(nx, ny)
    p = solve_params(cfg)
    phi_ref, db_ref = reference_solve(n_ref, p, mask)
    phi_solve, db_solve = reference_solve(prod["ni_hat"], p, mask)    # the solve alone, from production density
    ex_ref, ey_ref = e_from_phi(phi_ref, cfg.lx, cfg.ly, nx, ny)
    ex_pp, ey_pp = e_from_phi(prod["phi_hat"], cfg.lx, cfg.ly, nx, ny)
    outside = ~info["keep"]
    rec = {
        "n_markers": int(n), "rng_seed": int(cfg.rng_seed), "n_stripes": info["n_stripes"],
        "fingerprint_non_weight": fp0, "fingerprint_matches_t167": bool(fp0 == expected_fp),
        "non_weight_state_identical": bool(fp0 == fp1),
        "device_weights_identical": bool(np.array_equal(info["device_weights"], w)),
        "electron_weights_zero": ele_w_zero,
        "retained_mask_identical": bool(np.array_equal(info["keep"], mask)),
        "n_retained_half_plane": int(mask.sum()), "n_retained_full_plane": int(mult[mask].sum()),
        "production_outside_mask_max_abs": float(max(np.max(np.abs(prod[k][outside]), initial=0.0)
                                                     for k in ("ni_hat", "phi_hat", "db_hat"))),
        "rel_l2_vs_reference": {
            "density": rel_l2(prod["ni_hat"], n_ref, mask, mult),
            "phi": rel_l2(prod["phi_hat"], phi_ref, mask, mult),
            "db": rel_l2(prod["db_hat"], db_ref, mask, mult)},
        "rel_l2_solve_only": {"phi": rel_l2(prod["phi_hat"], phi_solve, mask, mult),
                              "db": rel_l2(prod["db_hat"], db_solve, mask, mult)},
        "electron_sources": {"ne_hat_max_abs": float(np.max(np.abs(prod["ne_hat"]))),
                             "pe_hat_max_abs": float(np.max(np.abs(prod["pe_hat"]))),
                             **info["electron_sources_max_abs"]},
        "real_space": {
            "e_vs_reference_phi": vec_rel_l2(prod["ex"], prod["ey"], ex_ref, ey_ref),
            "e_vs_production_phi": vec_rel_l2(prod["ex"], prod["ey"], ex_pp, ey_pp),
            "db_vs_reference": vec_rel_l2(prod["db_real"], 0.0, real_field(db_ref, nx, ny), 0.0),
            "db_vs_production_db_hat": vec_rel_l2(prod["db_real"], 0.0, real_field(prod["db_hat"], nx, ny), 0.0),
            "e_rms": float(np.sqrt(np.mean(prod["ex"] ** 2 + prod["ey"] ** 2))),
            "db_rms": float(np.sqrt(np.mean(prod["db_real"] ** 2)))},
        "sha256": {"ion_weights": sha(w), "reference_density": sha(n_ref),
                   **{k: sha(prod[k]) for k in ("ni_hat", "phi_hat", "db_hat", "ex", "ey", "db_real")}},
    }
    es = rec["electron_sources"]
    rec["electron_sources_zero"] = bool(all(v == 0.0 for v in es.values()))
    rec["wall_s"] = time.perf_counter() - t0
    keep = {k: prod[k] for k in ("phi_hat", "db_hat", "ex", "ey")}
    return rec, keep


def matched(a, b, mask, mult):
    """256 (a) vs 128 (b): phi and db spectra (retained, with multiplicity) and the vector real E."""
    return {"phi": rel_l2(a["phi_hat"], b["phi_hat"], mask, mult),
            "db": rel_l2(a["db_hat"], b["db_hat"], mask, mult),
            "e": vec_rel_l2(a["ex"], a["ey"], b["ex"], b["ey"])}


def score(records, pairs, gates=GATES):
    """records: name -> record; pairs: seed label -> matched() dict.  Returns (flags, worst)."""
    recs = list(records.values())
    tol, mtol = gates["spectral_rel_l2_lt"], gates["matched_rel_l2_lt"]
    flags = {
        "fingerprint_matches_t167_all": all(r["fingerprint_matches_t167"] for r in recs),
        "non_weight_state_identical_all": all(r["non_weight_state_identical"] and r["device_weights_identical"]
                                              for r in recs),
        "retained_mask_identical_all": all(r["retained_mask_identical"] and
                                           r["production_outside_mask_max_abs"] == 0.0 for r in recs),
        "electron_sources_zero_all": all(r["electron_sources_zero"] and r["electron_weights_zero"] for r in recs),
    }
    for q in SPECTRAL:
        flags[f"{q}_rel_l2_lt_1e-5_all"] = all(r["rel_l2_vs_reference"][q] < tol for r in recs)
    for q in MATCHED:
        flags[f"matched_{q}_lt_1pct_each_seed"] = bool(pairs) and all(p[q] < mtol for p in pairs.values())
    flags["all_predictions_pass"] = all(flags.values())
    worst = {**{f"{q}_rel_l2": max(r["rel_l2_vs_reference"][q] for r in recs) for q in SPECTRAL},
             **{f"matched_{q}": max((p[q] for p in pairs.values()), default=float("nan")) for q in MATCHED},
             "e_vs_reference_phi": max(r["real_space"]["e_vs_reference_phi"] for r in recs),
             "e_vs_production_phi": max(r["real_space"]["e_vs_production_phi"] for r in recs)}
    return flags, worst


# ---------------------------------------------------------------------------------------------- checkpoint

def _file_sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def checkpoint_setting(cp, name, compute, npz_dir):
    """Run ``compute() -> (record, arrays)`` unless ``name`` is saved; arrays go to a .npz next to the JSONL
    checkpoint (atomic write, SHA-256 checked on resume)."""
    npz_dir = Path(npz_dir)
    if name not in cp:
        rec, arrays = compute()
        if not T167._finite(rec) or not all(np.all(np.isfinite(v)) for v in arrays.values()):
            raise ValueError(f"{name}: non-finite checkpoint")
        npz_dir.mkdir(parents=True, exist_ok=True)
        path = npz_dir / (name.replace("|", "_") + ".npz")
        tmp = path.with_suffix(".npz.tmp")
        buf = io.BytesIO()
        np.savez(buf, **arrays)
        tmp.write_bytes(buf.getvalue())
        os.replace(tmp, path)
        cp.append(name, {"record": rec, "npz": path.name, "npz_sha256": _file_sha(path)})
    saved = cp.get(name)
    path = npz_dir / saved["npz"]
    if not path.exists() or _file_sha(path) != saved["npz_sha256"]:
        raise ValueError(f"{name}: checkpoint arrays {path} missing or altered; delete the checkpoint to redo")
    with np.load(path, allow_pickle=False) as z:
        arrays = {k: z[k] for k in z.files}
    return saved["record"], arrays


# ---------------------------------------------------------------------------------------------- CLI

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", default=str(ROOT / "findings" / "t168_start_fields.json"))
    p.add_argument("--rows", default=str(ROOT / "findings" / "t145_lhd_box.json"))
    p.add_argument("--t167", default=str(ROOT / "findings" / "t167_start_audit.json"))
    p.add_argument("--chunk", type=int, default=T167.CHUNK)
    args = p.parse_args(argv)
    if args.chunk < 1:
        print("invalid --chunk", flush=True)
        return 2
    from opentrap import lhd_box2d as B
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter, lower_priority
    import scipy
    import t145_lhd_box as lab
    import warp

    out = Path(args.out).resolve()
    order = [(s, ppc) for s in T167.SEEDS for ppc in T167.KEYS]
    names = [f"seed{s}|m{ppc}" for s, ppc in order]
    try:
        krefs = {ppc: T167.load_kref(args.rows, key) for ppc, key in T167.KEYS.items()}
        cfgs = {(s, ppc): T167.capture_config(lab, T167.KEYS[ppc], krefs[ppc], s) for s, ppc in order}
        t167 = json.loads(Path(args.t167).read_text(encoding="utf-8"))
        expected = {nm: t167["settings"][nm]["fingerprint_non_weight"] for nm in names}
        recipe = T167.mode_recipe()
        recorded = t167["mode_recipe"]
        if (any(recorded[k] != v.tolist() for k, v in zip(("mx", "my", "phi"), recipe))
                or recorded["amplitude_a"] != T167.AMP or recorded["m_cut"] != M_CUT):
            raise ValueError("mode recipe differs from T-167")
    except (ValueError, KeyError, OSError, json.JSONDecodeError) as exc:
        print(f"invalid inputs: {exc}", flush=True)
        return 2

    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    lower_priority("idle")
    stem = out.stem + "-" + hashlib.sha256(str(out).encode()).hexdigest()[:12]
    checkpoint = ROOT / "logs" / (stem + ".jsonl")
    npz_dir = ROOT / "logs" / stem
    header = {"configs": [dataclasses.asdict(cfgs[k][0]) for k in order], "chunk": args.chunk, "device": DEVICE,
              "expected_fingerprints": expected, "m_cut": M_CUT, "gates": GATES,
              "source": [_file_sha(f) for f in (__file__, T167.__file__, B.__file__)],
              "versions": {"numpy": np.__version__, "scipy": scipy.__version__, "warp": str(getattr(warp, "__version__", getattr(warp.config, "version", "?")))}}
    cp = JsonlCheckpoint(checkpoint, header)
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    reporter = RunReporter(title="T-168 start fields (CPU, t = 0)", kind="generic",
                           artifacts={"output": out, "checkpoint": checkpoint}, resume_argv=resume,
                           run_key=f"t168_start_fields:{out}", workers=1, workers_max=1)
    reporter.plan([Phase("Settings", keys=names, weights=[ppc for _, ppc in order], weights_quality="prior")])

    def check():
        if pause.requested() or reporter.control().pause:
            raise T167.Paused

    def fields(cfg, markers):
        return production_fields(B, cfg, markers)

    records, arrays = {}, {}
    try:
        for (seed, ppc), name in zip(order, names):
            check()
            already = name in cp

            def compute():
                reporter.unit_started("Settings", name)
                reporter.set_activity(f"{name}: load, prescribe, FP64 reference, production field call")
                rec, keep = audit_setting(cfgs[(seed, ppc)][0], recipe, T167.AMP, B.load_markers, fields,
                                          expected[name], check, args.chunk)
                rec["key"], rec["ppc"] = T167.KEYS[ppc], ppc
                return rec, keep

            rec, arr = checkpoint_setting(cp, name, compute, npz_dir)
            records[name], arrays[(seed, ppc)] = rec, arr
            reporter.unit_done("Settings", name, seconds=rec["wall_s"], already=already)
            r = rec["rel_l2_vs_reference"]
            print(f"{name}: n {r['density']:.2e} phi {r['phi']:.2e} db {r['db']:.2e}  "
                  f"e_ref {rec['real_space']['e_vs_reference_phi']:.2e}  fp {rec['fingerprint_matches_t167']}  "
                  f"ele0 {rec['electron_sources_zero']}  ({rec['wall_s']:.0f} s)", flush=True)
            gc.collect()
    except T167.Paused:
        reporter.close(state="paused", message=f"Paused with {len(cp)} settings saved")
        print(f"PAUSED with {len(cp)} settings saved", flush=True)
        return 3
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    cfg0 = cfgs[order[0]][0]
    mask, mult = retained_mask(cfg0.nx, cfg0.ny), multiplicity(cfg0.nx, cfg0.ny)
    pairs = {f"seed{s}": matched(arrays[(s, 256)], arrays[(s, 128)], mask, mult) for s in T167.SEEDS}
    flags, worst = score(records, pairs)
    result = {
        "test": "T-168", "design": "findings/t161_transport_audit.md", "status": "complete", "device": DEVICE,
        "keys": {str(k): v for k, v in T167.KEYS.items()}, "seeds": list(T167.SEEDS),
        "production_path": "opentrap.lhd_box2d._Device(cfg, 'cpu', markers).field_from(ions0, ele0): grid_fp32, em,"
                           " stage-2; FP32 deposit/stripes, FP64 reduce and spectral solve, FP32 fields; no steps",
        "reference": "FP64 CIC (t167 cic_deposit), rfft2/N; per retained mode np.linalg.solve([[D, g], [-a, c]],"
                     " [n/S^2, 0]) = [phi/tau, db], scipy ive; E = irfft2(-i k phi nx ny)",
        "norms": "relative complex L2 over 0 < |m| <= 32, half-plane entries weighted 2 (0 < mx < nx/2) or 1"
                 " (mx = 0); real E as a vector; matched: 256 vs 128, denominator 128",
        "m_cut": M_CUT, "gates": GATES, "amplitude_a": T167.AMP,
        "settings": records,
        "matched_256_vs_128": pairs,
        "worst": worst,
        "flags": flags,
        "checkpoint_arrays": {nm: {"npz": str((npz_dir / cp.get(nm)["npz"]).relative_to(ROOT)),
                                   "sha256": cp.get(nm)["npz_sha256"]} for nm in names},
    }
    if not T167._finite(result):
        reporter.close(state="failed", message="non-finite metric; nothing written")
        print("non-finite metric; nothing written", flush=True)
        return 4
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(out)
    reporter.close(state="finished", message=f"Saved {out.name}")
    print(json.dumps({"flags": flags, "worst": worst, "matched": pairs}, indent=1), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
