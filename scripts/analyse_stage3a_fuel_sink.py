"""Reading of the Stage 3A' S6a fuel-sink campaign (``run_stage3a_fuel_sink.py``).

Per member: persistence of the heating over the passes (``opentrap.multibounce.persistence_statistics``), the
single-pass kick variance ``var1`` and the heating power per unit area of the wave layer,

    flux   = 2 n v_t / sqrt(2 pi)                 (ions crossing the layer per unit area and time, both ways)
    P_bulk = flux F var1 / (2 T)                  (every pass independent; fluctuation identity)
    P_late = min(max(D_late, 0), 1) P_bulk         (the share of the single-pass heating that persists)

with ``F = u(p_max) - u(p_min)``, ``u(p) = p^2 / (1 + p^2)`` the fraction of the flux inside the sampled pitch
range.  Controls (half step, wider cut-off) are compared with the main member at the same amplitude on the
common velocity samples.

Usage:
    python scripts/analyse_stage3a_fuel_sink.py [--raw-dir findings_raw/stage3a_fuel_sink_raw]
        [--out findings/stage3a_fuel_sink_reading.json]
"""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from typing import Any

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RAW = ROOT / "findings_raw" / "stage3a_fuel_sink_raw"
DEFAULT_OUT = ROOT / "findings" / "stage3a_fuel_sink_reading.json"
E_CHARGE = 1.602176634e-19
_PER_ION = ("i_v", "slot", "twin", "v_perp0", "pitch0", "n_cross", "k_hist", "kpar_hist")


def load_result(path: Path | str) -> dict[str, Any]:
    """One stored member (format of the drivers' ``save_result``)."""
    with np.load(Path(path), allow_pickle=False) as z:
        out: dict[str, Any] = json.loads(str(z["meta"][()]))
        for k in z.files:
            if k != "meta":
                out[k] = z[k]
    return out


def strict_json(o: Any) -> Any:
    if isinstance(o, dict):
        return {str(k): strict_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [strict_json(v) for v in o]
    if isinstance(o, np.ndarray):
        return strict_json(o.tolist())
    if isinstance(o, np.generic):
        o = o.item()
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    return o


def restrict(r: dict[str, Any], keep: np.ndarray) -> dict[str, Any]:
    """Copy of a member with only the ions where ``keep`` is true."""
    return {k: (v[keep] if k in _PER_ION and isinstance(v, np.ndarray) else v) for k, v in r.items()}


def var1_and_coverage(r: dict[str, Any]) -> tuple[float, float]:
    """Mean square first-pass kick [J^2] over the ions that made one pass, and the fraction that did."""
    ok = np.asarray(r["n_cross"]) >= 1
    k = np.asarray(r["k_hist"], float)
    cov = float(np.mean(ok)) if ok.size else float("nan")
    if not np.any(ok):
        return float("nan"), cov
    d = k[ok, 1] - k[ok, 0]
    return float(np.mean(d * d)), cov


def pitch_fraction(p_min: float, p_max: float) -> float:
    def u(p: float) -> float:
        return p * p / (1.0 + p * p)
    return u(p_max) - u(p_min)


def flux_per_area(density: float, T_J: float, mass: float) -> float:
    """Ions crossing a plane per unit area and time, both directions: ``2 n v_t / sqrt(2 pi)``."""
    return 2.0 * density * math.sqrt(T_J / mass) / math.sqrt(2.0 * math.pi)


def member_summary(r: dict[str, Any]) -> dict[str, Any]:
    """Persistence statistics, single-pass variance and heating power per unit area of one member."""
    from opentrap.multibounce import persistence_statistics

    st = persistence_statistics(r)
    var1, cov = var1_and_coverage(r)
    T_J, mass, dens = float(r["T_J"]), float(r["mass"]), float(r["density"])
    F = pitch_fraction(float(r["p_min"]), float(r["p_max"]))
    flux = flux_per_area(dens, T_J, mass)
    p_bulk = flux * F * var1 / (2.0 * T_J)
    d_late = st.get("D_late")
    ok = isinstance(d_late, (int, float)) and math.isfinite(d_late)
    return {
        "unit": r.get("unit"), "label": r["label"], "a": float(r["a"]), "E0_V_per_m": float(r["E0"]),
        "control": bool(r.get("control", False)), "n_ions": int(len(r["i_v"])), "m_cross": int(r["m_cross"]),
        "coverage": cov, "var1_J2": var1, "rms_kick1_eV": math.sqrt(var1) / E_CHARGE if var1 == var1 else None,
        "pitch_fraction_F": F, "flux_m2_s": flux, "P_bulk_W_m2": p_bulk,
        "D_late_capped": min(max(d_late, 0.0), 1.0) if ok else None,
        "P_late_W_m2": min(max(d_late, 0.0), 1.0) * p_bulk if ok else None,
        "P_late_uncapped_W_m2": max(d_late, 0.0) * p_bulk if ok else None,
        "persistence": st,
    }


def control_comparison(main: dict[str, Any], control: dict[str, Any]) -> dict[str, Any]:
    """Ratios control / main of ``var1`` and ``D_late`` on the velocity samples both have (``i_v < n_v`` of the
    control: members with the same seed share their first ``n_v`` samples)."""
    from opentrap.multibounce import persistence_statistics

    n_common = int(control.get("n_v", int(np.max(control["i_v"])) + 1))
    m_c = restrict(main, np.asarray(main["i_v"]) < n_common)
    c_c = restrict(control, np.asarray(control["i_v"]) < n_common)
    v_m, _ = var1_and_coverage(m_c)
    v_c, _ = var1_and_coverage(c_c)
    d_m = persistence_statistics(m_c).get("D_late")
    d_c = persistence_statistics(c_c).get("D_late")
    return {"main_label": main["label"], "main_unit": main.get("unit"), "n_v_common": n_common,
            "var1_ratio_common_iv": v_c / v_m if v_m else float("nan"),
            "D_late_ratio_common_iv": (d_c / d_m) if (d_m and d_c is not None) else None,
            "D_late_main_common_iv": d_m, "D_late_control_common_iv": d_c}


def local_exponents(a: list[float], p: list[float]) -> list[float | None]:
    """``d log P / d log a`` between adjacent rows, attached to the upper row (``None`` for the first)."""
    out: list[float | None] = [None]
    for i in range(1, len(a)):
        ok = p[i] > 0.0 and p[i - 1] > 0.0 and a[i] != a[i - 1]
        out.append(math.log(p[i] / p[i - 1]) / math.log(a[i] / a[i - 1]) if ok else None)
    return out


def analyse(raw_dir: Path) -> dict[str, Any]:
    res = [load_result(f) for f in sorted(Path(raw_dir).glob("*.npz"))]
    units: dict[str, Any] = {}
    for unit in sorted({r["unit"] for r in res}):
        rs = [r for r in res if r["unit"] == unit]
        main = sorted([r for r in rs if not r.get("control")], key=lambda r: float(r["a"]))
        rows = [member_summary(r) for r in main]
        for row, e in zip(rows, local_exponents([x["a"] for x in rows], [x["P_bulk_W_m2"] for x in rows])):
            row["exponent_P_bulk"] = e
        ctrl = []
        for r in sorted([r for r in rs if r.get("control")], key=lambda r: float(r["a"])):
            s = member_summary(r)
            # main member at the same amplitude: same unit first, else any unit with the same branch and species
            cands = [m for m in res if not m.get("control") and float(m["a"]) == float(r["a"])
                     and m["branch"] == r["branch"] and m["species"] == r["species"]]
            cands.sort(key=lambda m: m["unit"] != unit)
            s["vs_main"] = control_comparison(cands[0], r) if cands else None
            ctrl.append(s)
        units[unit] = {"branch": rs[0]["branch"], "species": rs[0]["species"], "density": rs[0]["density"],
                       "steps_per_Tp_base": int(min(int(r["steps_per_Tp"]) for r in rs)), "rows": rows,
                       "controls": ctrl}
    return {"raw_dir": str(raw_dir), "units": units}


def _fmt(v: Any, spec: str = ".3g") -> str:
    return format(v, spec) if isinstance(v, (int, float)) and v is not None and math.isfinite(v) else "-"


def print_table(out: dict[str, Any]) -> None:
    print(f"\n{'unit':<12} {'member':<10} {'a':>5} {'E0 V/m':>9} {'kick eV':>9} {'D(10)':>7} {'D(40)':>7} "
          f"{'D_late +- se':>16} {'P_bulk W/m2':>12} {'P_late W/m2':>12} {'exp':>6}")
    for unit, u in out["units"].items():
        for r in u["rows"] + u["controls"]:
            st = r["persistence"]
            da = st.get("D_at", {})
            dl = f"{_fmt(st.get('D_late'))}+-{_fmt(st.get('D_late_se'), '.2g')}"
            warn = "" if r["coverage"] == 1.0 else f"  coverage {r['coverage']:.3f}"
            print(f"{unit:<12} {r['label']:<10} {r['a']:>5g} {r['E0_V_per_m']:>9.3g} {_fmt(r['rms_kick1_eV']):>9} "
                  f"{_fmt(da.get('10')):>7} {_fmt(da.get('40')):>7} {dl:>16} {_fmt(r['P_bulk_W_m2']):>12} "
                  f"{_fmt(r['P_late_W_m2']):>12} {_fmt(r.get('exponent_P_bulk'), '.2f'):>6}{warn}")
            vm = r.get("vs_main")
            if vm:
                print(f"{'':12}   vs {vm['main_unit']} {vm['main_label']} on i_v < {vm['n_v_common']}: "
                      f"var1 ratio {_fmt(vm['var1_ratio_common_iv'], '.4f')}, "
                      f"D_late ratio {_fmt(vm['D_late_ratio_common_iv'], '.3f')}")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Reading of the S6a fuel-sink campaign.")
    p.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = p.parse_args(argv)
    raw_dir = Path(args.raw_dir).resolve()
    if not raw_dir.is_dir():
        print(f"no raw dir {raw_dir}", flush=True)
        return 1
    out = analyse(raw_dir)
    from opentrap.runctl import atomic_write_json

    atomic_write_json(Path(args.out).resolve(), strict_json(out))
    print_table(out)
    print(f"\nWrote {Path(args.out).resolve()}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
