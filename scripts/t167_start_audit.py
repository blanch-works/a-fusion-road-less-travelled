"""T-167: deposited start at fixed physical amplitude (CPU initialisation audit only).

Design: findings/t161_transport_audit.md, section T-167; lab record row T-167.  No time integration, no GPU,
no field solve, no production code changed.

For the S2|d0.2 box (em, 96^2, d = 0.2) at 128 (unit S2|d0.2|f32) and 256 (unit S2|d0.2|m256) markers per cell
and RNG seeds 1 and 2, the true production BoxConfig is captured from t145_lhd_box.run_nl (the run callback
raises before any box work) and only rng_seed is overridden.  Each marker state is loaded once with the real
opentrap.lhd_box2d.load_markers (the Gaussian seed-noise draws stay on, so the electron stream -- rings and
ring phases -- is unchanged).  Only ion weights are replaced, on copies:

  original    the loader's weights, seed_noise * N(0, 1)
  rescaled    original * sqrt(p / 128)                (the CIC deposit is linear: its spectrum scales exactly)
  prescribed  w = sum_m 2 a cos[2 pi (mx x / Lx + my y / Ly) + phi_m],  mx in -4..4, my in 5..15 (99 modes),
              phi_m from numpy PCG64(167), uniform on [0, 2 pi), drawn in ascending my then mx order,
              a = 1e-3 / sqrt(128 * 96^2)

Deposit reference: NumPy FP64 periodic cloud-in-cell onto rho[y, x] (the layout of _deposit_ions_f32), before
any field solve.  Z_m = fft2(rho)[my mod ny, mx mod nx] / N (unnormalised forward FFT over the marker count).

Analytic target (positive-my modes): T_m = a exp(i phi_m) sinc^2(mx / nx) sinc^2(my / ny), sinc(z) =
sin(pi z) / (pi z): a marker's CIC deposit has Fourier transform exp(-i k.x) sinc^2 sinc^2 (plus aliases), and the
marker mean of 2 a cos(theta + phi) exp(-i theta) over a uniform load is a exp(i phi).

Noise scaling: with independent weights sigma N(0, 1) on N markers, E|sum_i w_i exp(-i k.x_i)|^2 = N sigma^2, so
the unsmoothed coefficient has rms modulus sigma / sqrt(N).  At 128 per cell, sigma = 1e-3: a = 1e-3 / sqrt(128
96^2).  At p per cell it falls as sqrt(128 / p); rescaling by sqrt(p / 128) restores the rms but not the draw: two
independent complex draws of equal rms differ by about sqrt(2) of either, so rescaling alone is expected to leave
a relative complex mismatch near 1.4 (preregistered expectation: > 0.5 in each paired draw).

Metrics per prescribed start: relative complex L2 error ||Z - T|| / ||T|| over the 99 modes, maximum absolute
wrapped phase residual arg(Z / T), and the retained power fraction (0 < |m| <= 32, both partners of each mode
counted) outside the 99 modes and their conjugates.  Paired random comparison: ||Z_256 - Z_128|| / ||Z_128||.
Preregistered: rescaling > 0.5 mismatch in each seed; prescribed L2 < 1 %, phase < 0.03 rad, leak < 0.1 %;
identical non-weight state.  The offline check cannot certify a GPU (float32) deposit or establish noise feedback.

Start only through the launcher (AGENTS.md rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-167 start audit" --expect-seconds 1200
      --self-reporting --detach -- scripts/t167_start_audit.py > out.txt 2>&1
PAUSE is honoured between settings and modes (exit 3). Resume restores completed settings from the checkpoint.
Exit 2 on invalid inputs, 0 with findings/t167_start_audit.json written.
"""
from __future__ import annotations

import argparse
import dataclasses
import gc
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

KEYS = {128: "S2|d0.2|f32", 256: "S2|d0.2|m256"}
SEEDS = (1, 2)
NGRID = 96
MX = tuple(range(-4, 5))
MY = tuple(range(5, 16))
PHASE_SEED = 167
SIGMA = 1e-3
AMP = SIGMA / math.sqrt(128 * NGRID ** 2)
M_CUT = 32.0
GATES = {"rescale_mismatch_gt": 0.5, "l2_lt": 0.01, "phase_lt": 0.03, "leak_lt": 1e-3}
CHUNK = 1 << 20


class Captured(Exception):
    def __init__(self, cfg):
        super().__init__("config captured")
        self.cfg = cfg


class Paused(Exception):
    pass


# ---------------------------------------------------------------------------------------------- pure pieces

def mode_recipe(mx=MX, my=MY, seed=PHASE_SEED):
    """(mx, my, phi) arrays, ascending my then mx; phases from PCG64(seed) uniform on [0, 2 pi)."""
    mxs = np.array([a for b in my for a in mx], dtype=np.int64)
    mys = np.array([b for b in my for a in mx], dtype=np.int64)
    rng = np.random.Generator(np.random.PCG64(seed))
    phi = rng.uniform(0.0, 2.0 * math.pi, size=len(mxs))
    return mxs, mys, phi


def cic_deposit(x, y, w, lx, ly, nx, ny, chunk=CHUNK):
    """FP64 periodic cloud-in-cell onto rho[y, x], in chunks of markers."""
    rho = np.zeros(nx * ny)
    for s in range(0, len(x), chunk):
        px = np.asarray(x[s:s + chunk], dtype=float) * (nx / lx)
        py = np.asarray(y[s:s + chunk], dtype=float) * (ny / ly)
        bx, by = np.floor(px), np.floor(py)
        fx, fy = px - bx, py - by
        i0 = np.mod(bx.astype(np.int64), nx)
        j0 = np.mod(by.astype(np.int64), ny)
        i1, j1 = (i0 + 1) % nx, (j0 + 1) % ny
        v = np.asarray(w[s:s + chunk], dtype=float)
        for jj, ii, f in ((j0, i0, (1 - fx) * (1 - fy)), (j0, i1, fx * (1 - fy)),
                          (j1, i0, (1 - fx) * fy), (j1, i1, fx * fy)):
            rho += np.bincount(jj * nx + ii, weights=v * f, minlength=nx * ny)
    return rho.reshape(ny, nx)


def prescribed_weights(x, y, lx, ly, recipe, amp, check=None):
    """sum_m 2 a cos[2 pi (mx x / Lx + my y / Ly) + phi], one mode at a time."""
    mxs, mys, phi = recipe
    X = (2.0 * math.pi / lx) * np.asarray(x, dtype=float)
    Y = (2.0 * math.pi / ly) * np.asarray(y, dtype=float)
    w = np.zeros(len(X))
    for a, b, p in zip(mxs, mys, phi):
        w += (2.0 * amp) * np.cos(a * X + b * Y + p)
        if check is not None:
            check()
    return w


def cic_target(recipe, amp, nx, ny):
    mxs, mys, phi = recipe
    return amp * np.exp(1j * phi) * np.sinc(mxs / nx) ** 2 * np.sinc(mys / ny) ** 2


def spectrum(rho, n_markers, recipe, m_cut=M_CUT):
    """Z on the recipe modes, retained power (both partners) and the fraction of it outside the modes and their
    conjugates."""
    ny, nx = rho.shape
    mxs, mys, _ = recipe
    F = np.fft.fft2(rho) / n_markers
    Z = F[np.mod(mys, ny), np.mod(mxs, nx)]
    kx = np.fft.fftfreq(nx, 1.0 / nx)
    ky = np.fft.fftfreq(ny, 1.0 / ny)
    m2 = ky[:, None] ** 2 + kx[None, :] ** 2
    keep = (m2 > 0) & (m2 <= m_cut ** 2)
    tgt = np.zeros_like(keep)
    tgt[np.mod(mys, ny), np.mod(mxs, nx)] = True
    tgt[np.mod(-mys, ny), np.mod(-mxs, nx)] = True
    P = np.abs(F) ** 2
    p_ret = float(P[keep].sum())
    p_out = float(P[keep & ~tgt].sum())
    return Z, {"retained_power": p_ret, "leak_fraction": p_out / p_ret if p_ret > 0 else float("nan"),
               "mean_weight_mode0": float(F[0, 0].real), "n_retained_modes": int(keep.sum())}


def target_errors(Z, T):
    rel = float(np.linalg.norm(Z - T) / np.linalg.norm(T))
    ph = float(np.max(np.abs(np.angle(Z / T))))      # angle() wraps to (-pi, pi]
    return {"rel_l2": rel, "max_phase_err": ph}


def paired_mismatch(z_other, z_128):
    return float(np.linalg.norm(z_other - z_128) / np.linalg.norm(z_128))


def fingerprint(state, weight_row=4):
    """sha256 of every non-weight array: ion rows except the weight, electrons, s, radius, ring count, phase."""
    h = hashlib.sha256()
    ions = state["ions"]
    for r in range(ions.shape[0]):
        if r != weight_row:
            h.update(f"ions{r}{ions[r].dtype}{ions[r].shape}".encode())
            h.update(np.ascontiguousarray(ions[r]).tobytes())
    for k in ("ele", "s", "radius", "nring", "phase"):
        a = np.ascontiguousarray(state[k])
        h.update(f"{k}{a.dtype}{a.shape}".encode())
        h.update(a.tobytes())
    return h.hexdigest()


def mass_closure(rho, w):
    return float(abs(rho.sum() - w.sum()) / max(np.abs(w).sum(), 1e-300))


# ---------------------------------------------------------------------------------------------- production config

def load_kref(findings_json, key):
    rows = json.loads(Path(findings_json).read_text(encoding="utf-8"))["rows"]
    if key not in rows:
        raise ValueError(f"{key} not in {findings_json}")
    kre, gk = rows[key].get("kernel_kre"), rows[key].get("kernel_gamma")
    if not all(isinstance(v, (int, float)) and math.isfinite(v) and v > 0 for v in (kre, gk)):
        raise ValueError(f"{key}: kernel_kre / kernel_gamma missing or not finite and positive")
    return {"kre_peak": float(kre), "gamma_peak": float(gk)}


def capture_config(lab, key, kref, seed):
    """The BoxConfig run_nl would run for unit key (stage prod2), rng_seed overridden only."""
    specs = [s for k, st, s in lab.all_units(128) if k == key and st == "prod2"]
    if len(specs) != 1:
        raise ValueError(f"expected one prod2 unit {key}, found {len(specs)}")

    def run(cfg, **kwargs):
        raise Captured(cfg)

    try:
        lab.run_nl(specs[0], kref, {"run": run})
    except Captured as c:
        cfg = c.cfg
    else:
        raise RuntimeError("run_nl returned without calling run")
    ppc = int(specs[0]["ppc"])
    if KEYS.get(ppc) != key:
        raise ValueError(f"{key}: unexpected ppc {ppc}")
    checks = {"rng_seed": cfg.rng_seed == 1, "grid": cfg.nx == cfg.ny == NGRID, "square": cfg.lx == cfg.ly,
              "markers": cfg.n_ion == cfg.n_ele == ppc * NGRID ** 2, "d": cfg.d == 0.2,
              "seed_noise": cfg.seed_noise == SIGMA, "no_seed_mode": cfg.seed_mode is None,
              "stage2_em": bool(cfg.stage2 and cfg.em), "grid_fp32": bool(cfg.grid_fp32)}
    bad = [k for k, ok in checks.items() if not ok]
    if bad:
        raise ValueError(f"{key}: captured config fails {bad}")
    return dataclasses.replace(cfg, rng_seed=int(seed)), ppc


# ---------------------------------------------------------------------------------------------- one setting

def audit_state(cfg, ppc, recipe, amp, load, check=None, ppc_ref=128, chunk=CHUNK):
    """Load once, deposit original and prescribed weights (rescaled follows by linearity), return the record and
    the mode spectra."""
    state = load(cfg)
    fp0 = fingerprint(state)
    ions = state["ions"]
    x, y, w0 = ions[0], ions[1], ions[4].copy()
    n = ions.shape[1]
    if n != cfg.n_ion:
        raise ValueError("marker count differs from the config")
    T = cic_target(recipe, amp, cfg.nx, cfg.ny)
    scale = math.sqrt(ppc / ppc_ref)
    rho = cic_deposit(x, y, w0, cfg.lx, cfg.ly, cfg.nx, cfg.ny, chunk)
    z_orig, s_orig = spectrum(rho, n, recipe)
    closure = {"original": mass_closure(rho, w0)}
    if check is not None:
        check()
    wp_ = prescribed_weights(x, y, cfg.lx, cfg.ly, recipe, amp, check)
    rho = cic_deposit(x, y, wp_, cfg.lx, cfg.ly, cfg.nx, cfg.ny, chunk)
    z_pre, s_pre = spectrum(rho, n, recipe)
    closure["prescribed"] = mass_closure(rho, wp_)
    fp1 = fingerprint(state)
    same_w = bool(np.array_equal(ions[4], w0))        # loader state untouched: weights replaced on copies only
    del state, ions, x, y, w0, wp_, rho
    gc.collect()
    S = np.sinc(recipe[0] / cfg.nx) ** 2 * np.sinc(recipe[1] / cfg.ny) ** 2
    rec = {
        "n_markers": int(n), "ppc": int(ppc), "rng_seed": int(cfg.rng_seed), "rescale_factor": scale,
        "fingerprint_non_weight": fp0, "non_weight_state_identical": bool(fp0 == fp1 and same_w),
        "mass_closure_rel": closure,
        "original": {**s_orig, "rms_unsmoothed_over_a": float(np.sqrt(np.mean(np.abs(z_orig / S) ** 2)) / amp)},
        "rescaled": {"retained_power": s_orig["retained_power"] * scale ** 2, "leak_fraction": s_orig["leak_fraction"],
                     "rms_unsmoothed_over_a": float(np.sqrt(np.mean(np.abs(scale * z_orig / S) ** 2)) / amp)},
        "prescribed": {**s_pre, **target_errors(z_pre, T)},
    }
    return rec, {"original": z_orig, "rescaled": scale * z_orig, "prescribed": z_pre}


def score(records, spectra):
    """Paired comparisons and the preregistered flags.  records/spectra keyed (seed, ppc)."""
    paired = {}
    for seed in SEEDS:
        a, b = spectra[(seed, 128)], spectra[(seed, 256)]
        paired[f"seed{seed}"] = {k: paired_mismatch(b[k], a[k]) for k in ("original", "rescaled", "prescribed")}
    recs = list(records.values())
    flags = {
        "rescaled_mismatch_gt_0p5_each_seed": all(p["rescaled"] > GATES["rescale_mismatch_gt"] for p in paired.values()),
        "prescribed_l2_lt_1pct_all": all(r["prescribed"]["rel_l2"] < GATES["l2_lt"] for r in recs),
        "prescribed_phase_lt_0p03_all": all(r["prescribed"]["max_phase_err"] < GATES["phase_lt"] for r in recs),
        "prescribed_leak_lt_0p1pct_all": all(r["prescribed"]["leak_fraction"] < GATES["leak_lt"] for r in recs),
        "non_weight_state_identical_all": all(r["non_weight_state_identical"] for r in recs),
    }
    flags["consider_dynamic_trial"] = all(flags.values())
    worst = {"prescribed_rel_l2": max(r["prescribed"]["rel_l2"] for r in recs),
             "prescribed_max_phase_err": max(r["prescribed"]["max_phase_err"] for r in recs),
             "prescribed_leak_fraction": max(r["prescribed"]["leak_fraction"] for r in recs),
             "mass_closure_rel": max(max(r["mass_closure_rel"].values()) for r in recs),
             "rescaled_mismatch_min": min(p["rescaled"] for p in paired.values())}
    return paired, flags, worst


def _finite(obj):
    if isinstance(obj, dict):
        return all(_finite(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return all(_finite(v) for v in obj)
    if isinstance(obj, float):
        return math.isfinite(obj)
    return True


# ---------------------------------------------------------------------------------------------- CLI

def checkpoint_setting(cp, name, compute):
    """Persist both quadratures so a resumed pair uses the original phases."""
    if name not in cp:
        rec, z = compute()
        values = {k: np.column_stack((v.real, v.imag)).tolist() for k, v in z.items()}
        if not _finite(rec) or not _finite(values):
            raise ValueError(f"{name}: non-finite checkpoint")
        cp.append(name, {"record": rec, "spectra": values})
    saved = cp.get(name)
    spectra = {k: np.array([complex(re, im) for re, im in v]) for k, v in saved["spectra"].items()}
    return saved["record"], spectra

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", default=str(ROOT / "findings" / "t167_start_audit.json"))
    p.add_argument("--rows", default=str(ROOT / "findings" / "t145_lhd_box.json"))
    p.add_argument("--chunk", type=int, default=CHUNK)
    args = p.parse_args(argv)
    if args.chunk < 1:
        print("invalid --chunk", flush=True)
        return 2
    from opentrap import lhd_box2d as B
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter, lower_priority
    import t145_lhd_box as lab

    out = Path(args.out).resolve()
    try:
        krefs = {ppc: load_kref(args.rows, key) for ppc, key in KEYS.items()}
        cfgs = {(seed, ppc): capture_config(lab, KEYS[ppc], krefs[ppc], seed) for seed in SEEDS for ppc in KEYS}
    except (ValueError, KeyError, OSError, json.JSONDecodeError) as exc:
        print(f"invalid inputs: {exc}", flush=True)
        return 2
    base = {k: v for k, v in dataclasses.asdict(cfgs[(1, 128)][0]).items() if k not in ("n_ion", "n_ele")}
    other = {k: v for k, v in dataclasses.asdict(cfgs[(1, 256)][0]).items() if k not in ("n_ion", "n_ele")}
    if base != other:
        print("invalid inputs: the 128 and 256 configs differ in more than the marker count", flush=True)
        return 2

    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: PAUSE is set ({pause.which()})", flush=True)
        return 3
    lower_priority("idle")
    order = [(s, ppc) for s in SEEDS for ppc in KEYS]
    names = [f"seed{s}|m{ppc}" for s, ppc in order]
    checkpoint = ROOT / "logs" / (out.stem + "-" + hashlib.sha256(str(out).encode()).hexdigest()[:12] + ".jsonl")
    header = {"configs": [dataclasses.asdict(cfgs[key][0]) for key in order], "chunk": args.chunk,
              "source": [hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in (__file__, B.__file__)],
              "numpy": np.__version__}
    cp = JsonlCheckpoint(checkpoint, header)
    resume = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *(sys.argv[1:] if argv is None else argv)]
    reporter = RunReporter(title="T-167 deposited-start audit (CPU)", kind="generic",
                           artifacts={"output": out, "checkpoint": checkpoint}, resume_argv=resume,
                           run_key=f"t167_start_audit:{out}", workers=1, workers_max=1)
    reporter.plan([Phase("Settings", keys=names, weights=[ppc for _, ppc in order], weights_quality="prior")])

    def check():
        if pause.requested() or reporter.control().pause:
            raise Paused

    recipe = mode_recipe()
    records, spectra = {}, {}
    try:
        for (seed, ppc), name in zip(order, names):
            check()
            already = name in cp

            def compute():
                reporter.unit_started("Settings", name)
                reporter.set_activity(f"{name}: loading markers, depositing")
                t0 = time.perf_counter()
                cfg, _ = cfgs[(seed, ppc)]
                rec, z = audit_state(cfg, ppc, recipe, AMP, B.load_markers, check, chunk=args.chunk)
                rec["key"], rec["wall_s"] = KEYS[ppc], time.perf_counter() - t0
                return rec, z

            rec, z = checkpoint_setting(cp, name, compute)
            records[(seed, ppc)], spectra[(seed, ppc)] = rec, z
            reporter.unit_done("Settings", name, seconds=rec["wall_s"], already=already)
            print(f"{name}: L2 {rec['prescribed']['rel_l2']:.3e}  phase {rec['prescribed']['max_phase_err']:.3e}  "
                  f"leak {rec['prescribed']['leak_fraction']:.3e}  identical {rec['non_weight_state_identical']}  "
                  f"({rec['wall_s']:.0f} s)", flush=True)
            gc.collect()
    except Paused:
        reporter.close(state="paused", message=f"Paused with {len(cp)} settings saved")
        print(f"PAUSED with {len(cp)} settings saved", flush=True)
        return 3
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    paired, flags, worst = score(records, spectra)
    mxs, mys, phi = recipe
    result = {
        "test": "T-167", "design": "findings/t161_transport_audit.md", "status": "complete",
        "keys": {str(k): v for k, v in KEYS.items()}, "seeds": list(SEEDS),
        "kref": {str(k): v for k, v in krefs.items()},
        "config_seed1_m128": {k: (list(v) if isinstance(v, tuple) else v) for k, v in base.items()},
        "deposit_reference": "NumPy FP64 periodic CIC onto rho[y, x], before the field solve; Z = fft2(rho)[my, mx] / N."
                             " Not a certification of the float32 GPU deposit (_deposit_ions_f32).",
        "analytic_target": "a exp(i phi) sinc^2(mx/96) sinc^2(my/96), sinc(z) = sin(pi z)/(pi z)",
        "noise_scaling": "iid weights sigma N(0,1) on N markers: coefficient rms sigma/sqrt(N); a = 1e-3/sqrt(128*96^2)"
                         " is that rms at 128 per cell; rescaling by sqrt(p/128) restores the rms but two independent"
                         " draws differ by about sqrt(2) of either",
        "mode_recipe": {"mx": [int(v) for v in mxs], "my": [int(v) for v in mys], "phi": [float(v) for v in phi],
                        "order": "ascending my then mx", "phase_rng": "numpy PCG64(167) uniform [0, 2 pi)",
                        "amplitude_a": AMP, "m_cut": M_CUT},
        "gates": GATES,
        "settings": {f"seed{s}|m{ppc}": records[(s, ppc)] for s, ppc in order},
        "paired_mismatch_vs_128": paired,
        "worst": worst,
        "flags": flags,
    }
    if not _finite(result):
        reporter.close(state="failed", message="non-finite metric; nothing written")
        print("non-finite metric; nothing written", flush=True)
        return 4
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(out)
    reporter.close(state="finished", message=f"Saved {out.name}")
    print(json.dumps({"flags": flags, "worst": worst, "paired": paired}, indent=1), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
