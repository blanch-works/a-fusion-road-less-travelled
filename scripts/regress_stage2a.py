"""End-to-end regression: rerun the Stage 2A full-EM scan and diff it against the published results.

Runs ``scripts/run_stage2a_em_check.py`` unchanged, but writes its JSON to a scratch path (the
published ``findings/stage2a_em_results.json`` is never touched), then compares every mode:
same set of unstable modes found, and every stored number within tolerance.

Usage:
    python scripts/regress_stage2a.py [--out SCRATCH.json] [--tol-em 1e-9] [--tol-es 1e-9]

Exit code 0 only if the set of modes is identical and all differences are within tolerance.
Reference timing: 1482.8 s with the original kernels, 124.0 s after the 2026-12-06 disp_em rewrite.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PUBLISHED = ROOT / "findings" / "stage2a_em_results.json"
REL_KEYS = ("k_perp_rho_p", "omega_re_over_Omp", "gamma_over_Omp", "WB_over_WE")   # compared relatively
ABS_KEYS = ("f_p", "f_B", "f_e", "longitudinal_frac", "M_proxy")                   # fractions: absolutely


def _diff(block_old: dict, block_new: dict) -> dict[str, float]:
    out: dict[str, float] = {}
    for key, a in block_old.items():
        if key not in block_new or not isinstance(a, (int, float)):
            continue
        b = block_new[key]
        if key in REL_KEYS:
            out[key] = abs(a - b) / max(abs(a), 1e-30)
        elif key in ABS_KEYS:
            out[key] = abs(a - b)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path(tempfile.gettempdir()) / "stage2a_em_results_regress.json")
    ap.add_argument("--tol-em", type=float, default=1e-9)
    ap.add_argument("--tol-es", type=float, default=1e-9)
    args = ap.parse_args()

    spec = importlib.util.spec_from_file_location("run_stage2a_em_check", ROOT / "scripts" / "run_stage2a_em_check.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.OUT_JSON = args.out
    t0 = time.perf_counter()
    mod.main()
    elapsed = time.perf_counter() - t0

    old = json.loads(PUBLISHED.read_text(encoding="utf-8"))
    new = json.loads(args.out.read_text(encoding="utf-8"))
    worst_em: dict[str, tuple] = {}
    worst_es: dict[str, tuple] = {}
    mismatched: list[str] = []
    n_em = 0
    for cname, rows_old in old["cases"].items():
        rows_new = new["cases"][cname]
        for ro, rn in zip(rows_old, rows_new):
            n = ro["harmonic_n"]
            if n != rn["harmonic_n"] or ro["em_found"] != rn["em_found"] or (ro["es_n3"] is None) != (rn["es_n3"] is None):
                mismatched.append(f"{cname} n={n}")
                continue
            if ro["em_found"]:
                n_em += 1
                for key, d in _diff(ro["em"], rn["em"]).items():
                    if d > worst_em.get(key, (-1.0,))[0]:
                        worst_em[key] = (d, cname, n)
            if ro["es_n3"] is not None:
                for key, d in _diff(ro["es_n3"], rn["es_n3"]).items():
                    if d > worst_es.get(key, (-1.0,))[0]:
                        worst_es[key] = (d, cname, n)

    max_em = max([v[0] for v in worst_em.values()] + [0.0])
    max_es = max([v[0] for v in worst_es.values()] + [0.0])
    ok = (not mismatched) and max_em <= args.tol_em and max_es <= args.tol_es
    print(f"\n## Stage 2A end-to-end regression: {'PASS' if ok else 'FAIL'}")
    print(f"- wall time {elapsed:.1f} s (published run: {old['elapsed_s']:.1f} s)")
    print(f"- EM modes compared: {n_em}; mode-set mismatches: {mismatched or 'none'}")
    for label, worst, tol in (("EM", worst_em, args.tol_em), ("ES+N3", worst_es, args.tol_es)):
        for key, (d, cname, n) in sorted(worst.items(), key=lambda kv: -kv[1][0]):
            print(f"- {label} worst {key}: {d:.2e} ({cname} n={n}; tol {tol:.0e})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
