"""Benchmark + regression harness for the full-EM dispersion hot path (``disp_em.py``).

Times the pieces of one ``det M(omega, k_perp, k_par)`` evaluation on the standard p-B11 reactor
point with the mirror slowing-down ``f_alpha`` (``GyrotropicGrid``), and checks the fast moment
kernel against the legacy 12-Cauchy-call kernel that is kept in the code as an oracle.

Usage:
    python scripts/bench_disp_em.py                 # print tables
    python scripts/bench_disp_em.py --json out.json # also save machine-readable numbers
    python scripts/bench_disp_em.py --no-legacy     # skip the slow legacy timings

Exit code is non-zero if the regression check fails, so the script can gate optimisation work:
any speed-up of this module must keep ``regression.pass == true``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

from opentrap.disp_em import ElectromagneticDispersion, _maxwellian_Q_tensor
from opentrap.disp_es import ElectrostaticDispersion, _maxwellian_finite_kpar_chi_and_j
from opentrap.scan import build_pb11_reactor_entries

B0 = 10.0
K_PAR = 0.3
IJ = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 2), (2, 2)]
# Published Stage 2A modes (findings/stage2a_em_results.json): label, mirror R, k_perp rho_p, published omega / Om_p.
# Each solve starts 0.2 growth rates off the published root and must land back on it.
MODES = [
    ("R2 n=7", 2.0, 3.4963803744117334, complex(3.5159528606387576, 0.014014612391144397)),
    ("R2 n=5", 2.0, 2.453529411764706, complex(2.53029854645936, 0.00976428393672852)),
    ("R5 n=7", 5.0, 3.491764705882353, complex(3.526774120170083, 0.0020267497587055966)),
    ("R5 n=5", 5.0, 4.5107560949500565, complex(2.5179359035780866, 0.010314288214655003)),
    ("R5 n=3", 5.0, 4.905728505002979, complex(1.5110981890233603, 0.004342750735283)),
]
FROZEN_R2_N7 = complex(3.5159380148, 0.0140117201)


def _best_ms(fn, repeats: int, inner: int) -> float:
    """Best-of-``repeats`` mean wall time of ``fn`` in milliseconds (min is robust on a shared machine)."""
    best = float("inf")
    for _ in range(repeats):
        t0 = time.perf_counter()
        for _ in range(inner):
            fn()
        best = min(best, (time.perf_counter() - t0) / inner)
    return 1e3 * best


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", type=Path, default=None, help="write results to this JSON file")
    ap.add_argument("--no-legacy", action="store_true", help="skip legacy-kernel timings (regression check still runs)")
    args = ap.parse_args()

    out: dict[str, object] = {"k_par": K_PAR, "B0": B0}
    systems: dict[float, tuple] = {}
    for R in (2.0, 5.0):
        entries = build_pb11_reactor_entries(
            nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=R
        )
        em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
        sp_p = entries[0].species
        ia = next(i for i, e in enumerate(entries) if e.species.name == "alpha")
        systems[R] = (em, entries, ia, sp_p.omega_c(B0), sp_p.rho_t(B0))

    em, entries, ia, Om_p, rho_p = systems[2.0]
    es = ElectrostaticDispersion(entries, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
    k_perp = 3.50 / rho_p
    w = complex(3.52 * Om_p, 0.014 * Om_p)

    def q_alpha(kernel: str, k_par: float, omega: complex = w) -> np.ndarray:
        em.gyro_kernel = kernel
        try:
            return em._nonmaxwellian_Q_tensor(ia, omega, k_perp, k_par)
        finally:
            em.gyro_kernel = "moments"

    def es_alpha(kernel: str, k_par: float, omega: complex = w) -> tuple[complex, complex]:
        es.gyro_kernel = kernel
        try:
            return es._nonmaxwellian_chi_and_j(ia, omega, k_perp, k_par)
        finally:
            es.gyro_kernel = "moments"

    # ---------------- regression: fast kernel vs legacy oracle ----------------
    worst_zeroth = 0.0     # xx, yy, xy: identical definition, must agree to roundoff
    worst_higher = 0.0     # xz, yz, zz: documented O(dv_par^2) moment-definition difference
    worst_es_gyro = 0.0    # ES GyrotropicGrid: zeroth-order only, must agree to roundoff
    omegas = [w, complex(3.5242 * Om_p, 1e-4 * Om_p), complex(3.52 * Om_p, -0.004 * Om_p), complex(3.52 * Om_p, 0.0)]
    for k_par in (0.3, -0.3, 30.0, -30.0, 300.0):
        for omega in omegas:
            Qn = q_alpha("moments", k_par, omega)
            Ql = q_alpha("legacy", k_par, omega)
            rel = [abs(Qn[i, j] - Ql[i, j]) / abs(Ql[i, j]) for i, j in IJ]
            worst_zeroth = max(worst_zeroth, *rel[:3])
            worst_higher = max(worst_higher, *rel[3:])
            cn, jn = es_alpha("moments", k_par, omega)
            cl, jl = es_alpha("legacy", k_par, omega)
            worst_es_gyro = max(
                worst_es_gyro,
                abs(cn - cl) / max(abs(cl), 1e-30),
                abs(jn - jl) / max(abs(jl), 1e-30),
            )
    r_new = em.solve_root(w, k_perp, K_PAR, sv_tol=1e-10)
    root_err = abs(r_new.omega / Om_p - FROZEN_R2_N7)
    reg_pass = bool(
        worst_zeroth < 1e-11
        and worst_higher < 2e-3
        and worst_es_gyro < 1e-11
        and root_err < 1e-8
        and r_new.converged
    )
    out["regression"] = {
        "max_rel_diff_xx_yy_xy": worst_zeroth,
        "max_rel_diff_xz_yz_zz": worst_higher,
        "max_rel_diff_es_gyro": worst_es_gyro,
        "R2_n7_root_abs_err_vs_frozen": root_err,
        "pass": reg_pass,
    }
    print("## Regression (fast moment kernel vs legacy oracle)")
    print(f"- xx/yy/xy max rel diff: {worst_zeroth:.2e}  (limit 1e-11)")
    print(f"- xz/yz/zz max rel diff: {worst_higher:.2e}  (limit 2e-3, documented O(dv_par^2) definition change)")
    print(f"- ES gyro max rel diff:  {worst_es_gyro:.2e}  (limit 1e-11)")
    print(f"- R2 n=7 root |omega/Om_p - frozen|: {root_err:.2e}  (limit 1e-8)")
    print(f"- **{'PASS' if reg_pass else 'FAIL'}**\n")

    # ---------------- timings ----------------
    t: dict[str, float] = {}
    for k_par in (0.3, 30.0, 300.0):
        t[f"alpha_Q_new_kpar{k_par:g}"] = _best_ms(lambda kp=k_par: q_alpha("moments", kp), 5, 100)
        if not args.no_legacy:
            t[f"alpha_Q_legacy_kpar{k_par:g}"] = _best_ms(lambda kp=k_par: q_alpha("legacy", kp), 2, 3)
    for k_par in (0.3, 30.0, 300.0):
        t[f"es_alpha_new_kpar{k_par:g}"] = _best_ms(lambda kp=k_par: es_alpha("moments", kp), 5, 100)
        if not args.no_legacy:
            t[f"es_alpha_legacy_kpar{k_par:g}"] = _best_ms(lambda kp=k_par: es_alpha("legacy", kp), 3, 5)
    for e in entries:
        if e.dist is None:
            sp = e.species
            t[f"maxwellian_Q_{sp.name}"] = _best_ms(
                lambda sp=sp, n_max=e.n_max: _maxwellian_Q_tensor(sp, w, k_perp, K_PAR, B0, electron_landau_mode="cutoff_c", n_max=n_max), 5, 100
            )
            t[f"es_maxwellian_{sp.name}"] = _best_ms(
                lambda sp=sp, n_max=e.n_max: _maxwellian_finite_kpar_chi_and_j(sp, w, k_perp, K_PAR, B0, electron_landau_mode="cutoff_c", n_max=n_max), 5, 100
            )
    t["es_eval"] = _best_ms(lambda: es.species_susceptibilities_and_currents(w, k_perp, K_PAR), 5, 100)
    t["det_scaled"] = _best_ms(lambda: em.det_scaled(w, k_perp, K_PAR), 5, 100)

    def _fresh_k_perp() -> None:
        em._cache.clear()
        em._get_em_ring_cache(ia, k_perp)

    t["alpha_cache_build_new_k_perp"] = _best_ms(_fresh_k_perp, 5, 20)

    roots = []
    for label, R, kr, w_pub in MODES:
        em_r, _, _, Om_r, rho_r = systems[R]
        kp_r = kr / rho_r
        # start a fraction of a growth rate away (weak modes sit close to neighbouring neutral branches)
        w_guess = complex(w_pub.real + 0.2 * w_pub.imag, 0.9 * w_pub.imag)
        row: dict[str, object] = {"mode": label, "omega_published": [w_pub.real, w_pub.imag]}
        for kernel in ("moments",) if args.no_legacy else ("moments", "legacy"):
            em_r.gyro_kernel = kernel
            em_r._cache.clear()
            best = float("inf")
            res = None
            for _ in range(3 if kernel == "moments" else 1):
                em_r._cache.clear()
                t0 = time.perf_counter()
                res = em_r.solve_root(w_guess * Om_r, kp_r, K_PAR, sv_tol=1e-10)
                best = min(best, time.perf_counter() - t0)
            assert res is not None
            row[f"ms_{kernel}"] = 1e3 * best
            row[f"omega_{kernel}"] = [res.omega.real / Om_r, res.omega.imag / Om_r]
            row[f"converged_{kernel}"] = bool(res.converged)
            row[f"abs_err_vs_published_{kernel}"] = abs(res.omega / Om_r - w_pub)
        em_r.gyro_kernel = "moments"
        roots.append(row)
    worst_pub = max(float(row["abs_err_vs_published_moments"]) for row in roots)
    roots_ok = bool(worst_pub < 1e-9 and all(row["converged_moments"] for row in roots))
    out["regression"]["published_roots_max_abs_err"] = worst_pub      # type: ignore[index]
    out["regression"]["pass"] = bool(reg_pass and roots_ok)           # type: ignore[index]
    reg_pass = bool(reg_pass and roots_ok)

    # 50 roots along a k_perp scan (every root at a new k_perp): the figure of merit in docs/numerics_and_performance.md, section 1
    em._cache.clear()
    k_scan = np.linspace(3.2, 3.8, 50) / rho_p
    t0 = time.perf_counter()
    w_run = r_new.omega
    n_conv = 0
    for kp in k_scan:
        r = em.solve_root(w_run, float(kp), K_PAR, sv_tol=1e-10)
        n_conv += int(r.converged)
        if r.converged:
            w_run = r.omega
    t_scan = time.perf_counter() - t0
    t["k_perp_scan_50_roots_total_s"] = t_scan
    t["k_perp_scan_ms_per_root"] = 1e3 * t_scan / 50

    out["timings_ms"] = t
    out["roots"] = roots
    out["k_perp_scan_converged"] = n_conv

    print("## Per-evaluation timings (best of repeats, ms)")
    print("| piece | ms |")
    print("|---|---:|")
    for k, v in t.items():
        if not k.endswith("_s"):
            print(f"| {k} | {v:.3f} |")
    print(f"\n50-root k_perp scan: {t_scan:.2f} s total, {1e3 * t_scan / 50:.1f} ms/root, {n_conv}/50 converged")
    print("\n## Root solves (new k_perp each, cache cleared)")
    print("| mode | fast ms | legacy ms | speedup | omega/Om_p (fast) | abs err vs published |")
    print("|---|---:|---:|---:|---|---:|")
    for row in roots:
        om = row["omega_moments"]
        leg = row.get("ms_legacy")
        leg_s = f"{leg:.0f}" if leg is not None else "-"
        sp_s = f"{leg / row['ms_moments']:.0f}x" if leg is not None else "-"
        print(
            f"| {row['mode']} | {row['ms_moments']:.1f} | {leg_s} | {sp_s} | {om[0]:.8f} {om[1]:+.8f}i "
            f"| {row['abs_err_vs_published_moments']:.1e} |"
        )
    print(f"\nPublished-root regression (limit 1e-9): {'PASS' if roots_ok else 'FAIL'} (max {worst_pub:.1e})")

    if args.json is not None:
        args.json.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"\nSaved {args.json}")
    return 0 if reg_pass else 1


if __name__ == "__main__":
    sys.exit(main())
