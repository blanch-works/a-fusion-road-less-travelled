"""T-138: the corner of parameter space in which FRC confinement has been measured.

Reads findings/frc_measured_corner.json (one record per machine and regime, compiled from the papers on file;
definitions in notes/t138_prediction.md), recomputes every derived number from its stated inputs, and rebuilds the
generated blocks of notes/frc_measured_corner.md (the main table and the numbers that decide P1 to P6).

    pythonw scripts/frc_measured_corner.py --check    recompute every derived value and compare with the JSON
    pythonw scripts/frc_measured_corner.py --fill     recompute and write the derived values back into the JSON
    pythonw scripts/frc_measured_corner.py --md       rebuild the generated blocks of the markdown note

Conventions.  SI units throughout except temperatures (eV).  A value is a number, a [lo, hi] range, a string
(qualitative statement), or null.  Every formula here is monotone in each argument over the ranges used, so a
range is propagated by evaluating the formula at every corner of the input box and taking the min and max.
A derived quantity names its formula and its inputs; an input is either the name of another quantity in the same
record or a literal number or range.  Derived values are stored to 4 significant figures and the check
recomputes from the stored (rounded) upstream values, so a fill followed by a check is exact to that rounding.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
JSON_PATH = ROOT / "findings" / "frc_measured_corner.json"
MD_PATH = ROOT / "notes" / "frc_measured_corner.md"

E = 1.602176634e-19          # C, and J per eV
AMU = 1.66053906660e-27      # kg
MU0 = 1.25663706212e-6       # H/m
SIG = 4                      # significant figures stored for derived values
REL_TOL = 1e-3               # check tolerance on each endpoint


# ---------------------------------------------------------------- formulas (all monotone in each argument)
def f_rho_i(T_i, B, A):
    """Prediction-file gyroradius rho_i = sqrt(T_i m_i) / (e B), T_i in eV, m_i = A amu."""
    return math.sqrt(T_i * E * A * AMU) / (E * B)


def f_c_s(T_e, T_i, A):
    """c_s = sqrt((T_e + T_i) / m_i)."""
    return math.sqrt((T_e + T_i) * E / (A * AMU))


def f_tau_sonic(l_s, T_e, T_i, A):
    """tau_sonic = l_s / (2 c_s), prediction-file definition."""
    return l_s / (2.0 * f_c_s(T_e, T_i, A))


def f_tau_sonic_tt(l_s, T_t, A):
    """tau_sonic with only the total temperature T_t = T_e + T_i on file."""
    return l_s / (2.0 * math.sqrt(T_t * E / (A * AMU)))


def f_sum(a, b):
    return a + b


def f_beta_e(n, T_e, B):
    """beta_e = n T_e / (B^2 / 2 mu0)."""
    return n * T_e * E / (B * B / (2.0 * MU0))


def f_ratio(a, b):
    return a / b


def f_product(a, b):
    return a * b


def f_inverse(x):
    return 1.0 / x


def f_difference(a, b):
    return a - b


def f_null_radius(r_s):
    """R = r_s / sqrt(2) (elongated FRC, rigid-rotor-like pressure balance)."""
    return r_s / math.sqrt(2.0)


def f_s_bar_rigid(r_s, x_s, rho):
    """Steinhauer 2011 (note 10 and Eq. 14): s_bar ~ x_s S / 5 with S = R / rho_i0 and R = r_s / sqrt(2)."""
    return x_s * (r_s / math.sqrt(2.0)) / rho / 5.0


def f_length_from_elongation(E_el, R_s):
    """l_s = 2 E R_s (Steinhauer 2011 Eq. 2, E = L_s / 2 R_s)."""
    return 2.0 * E_el * R_s


def f_n_s_from_avg(n_avg, f_s, f_avg):
    """n_s = n_avg f_s / f_avg with f_s = n_s / n_max and f_avg = <n> / n_max."""
    return n_avg * f_s / f_avg


FORMULAS = {
    "rho_i": (f_rho_i, "sqrt(T_i e m_i)/(e B), m_i = A amu"),
    "c_s": (f_c_s, "sqrt(e (T_e + T_i) / m_i)"),
    "tau_sonic": (f_tau_sonic, "l_s / (2 c_s), c_s = sqrt(e (T_e + T_i) / m_i)"),
    "tau_sonic_tt": (f_tau_sonic_tt, "l_s / (2 sqrt(e T_t / m_i)), T_t = T_e + T_i"),
    "sum": (f_sum, "a + b"),
    "beta_e": (f_beta_e, "n e T_e / (B^2 / 2 mu0)"),
    "ratio": (f_ratio, "a / b"),
    "product": (f_product, "a * b"),
    "inverse": (f_inverse, "1 / x"),
    "difference": (f_difference, "a - b"),
    "null_radius": (f_null_radius, "r_s / sqrt(2)"),
    "s_bar_rigid": (f_s_bar_rigid, "x_s (r_s / sqrt 2) / rho / 5"),
    "length_from_elongation": (f_length_from_elongation, "2 E R_s"),
    "n_s_from_avg": (f_n_s_from_avg, "n_avg f_s / f_avg"),
}


# ---------------------------------------------------------------- helpers
def round_sig(x: float, sig: int = SIG) -> float:
    if x == 0 or not math.isfinite(x):
        return x
    return float(f"{x:.{sig - 1}e}")


def as_interval(v):
    """Number -> (x, x); [lo, hi] -> (lo, hi); anything else -> None."""
    if isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        return float(v), float(v)
    if isinstance(v, list) and len(v) == 2 and all(isinstance(t, (int, float)) for t in v):
        return float(min(v)), float(max(v))
    return None


def to_value(lo: float, hi: float):
    lo, hi = round_sig(lo), round_sig(hi)
    return lo if lo == hi else [lo, hi]


def resolve_input(rec: dict, spec):
    """An input is a quantity name in the record or a literal number / range."""
    if isinstance(spec, str):
        q = rec["q"].get(spec)
        if q is None:
            raise KeyError(f"{rec['id']}: input quantity '{spec}' not in record")
        iv = as_interval(q.get("value"))
        if iv is None:
            raise ValueError(f"{rec['id']}: input '{spec}' has no numeric value")
        return iv
    iv = as_interval(spec)
    if iv is None:
        raise ValueError(f"{rec['id']}: bad literal input {spec!r}")
    return iv


def evaluate(rec: dict, name: str):
    q = rec["q"][name]
    fn, _ = FORMULAS[q["formula"]]
    args = list(q["inputs"].items())
    ivs = [resolve_input(rec, spec) for _, spec in args]
    vals = [fn(*corner) for corner in itertools.product(*ivs)]
    return min(vals), max(vals)


def derived_order(rec: dict) -> list[str]:
    """Derived quantities in dependency order (inputs before users)."""
    names = [k for k, q in rec["q"].items() if q.get("kind") == "derived"]
    done, order = set(), []

    def visit(n, stack):
        if n in done:
            return
        if n in stack:
            raise ValueError(f"{rec['id']}: cycle at {n}")
        for spec in rec["q"][n]["inputs"].values():
            if isinstance(spec, str) and rec["q"].get(spec, {}).get("kind") == "derived":
                visit(spec, stack | {n})
        done.add(n)
        order.append(n)

    for n in names:
        visit(n, set())
    return order


def all_records(data: dict) -> list[dict]:
    return data["records"] + data["shell_rows"]


# ---------------------------------------------------------------- fill / check
def fill(data: dict) -> int:
    count = 0
    for rec in all_records(data):
        for name in derived_order(rec):
            lo, hi = evaluate(rec, name)
            rec["q"][name]["value"] = to_value(lo, hi)
            rec["q"][name]["formula_text"] = FORMULAS[rec["q"][name]["formula"]][1]
            count += 1
    return count


def check(data: dict) -> list[str]:
    problems = []
    for rec in all_records(data):
        for name in derived_order(rec):
            q = rec["q"][name]
            stored = as_interval(q.get("value"))
            if stored is None:
                problems.append(f"{rec['id']}.{name}: derived value missing")
                continue
            lo, hi = evaluate(rec, name)
            for s, c in zip(stored, (lo, hi)):
                if abs(s - c) > REL_TOL * max(abs(c), 1e-300):
                    problems.append(f"{rec['id']}.{name}: stored {stored} recomputed {(lo, hi)}")
                    break
        for name, q in rec["q"].items():
            if q.get("kind") in ("quoted", "assumed") and not q.get("source"):
                problems.append(f"{rec['id']}.{name}: {q.get('kind')} value without a source")
            if q.get("kind") == "derived" and q.get("formula") not in FORMULAS:
                problems.append(f"{rec['id']}.{name}: unknown formula {q.get('formula')}")
    return problems


# ---------------------------------------------------------------- markdown
def fmt_num(x: float) -> str:
    ax = abs(x)
    if ax == 0:
        return "0"
    if ax >= 1e4 or ax < 1e-2:
        m, e = f"{x:.2e}".split("e")
        return f"{float(m):g}e{int(e)}"
    if ax >= 100:
        return f"{x:.0f}"
    if ax >= 10:
        return f"{x:.1f}".rstrip("0").rstrip(".")
    return f"{x:.3g}"


def fmt(q: dict | None, scale: float = 1.0) -> str:
    if q is None:
        return "not on file"
    v = q.get("value")
    if v is None:
        return "not on file"
    iv = as_interval(v)
    if iv is None:
        return str(v)
    lo, hi = iv[0] * scale, iv[1] * scale
    s = fmt_num(lo) if lo == hi else f"{fmt_num(lo)} to {fmt_num(hi)}"
    if q.get("kind") == "derived":
        s += " d"
    if q.get("figure_read"):
        s += " f"
    if q.get("kind") == "assumed":
        s += " a"
    if q.get("inferred"):
        s += " i"
    return s


TABLE_COLS = [
    # header, quantity name, scale for display
    ("B_e (T)", "B_e", 1.0),
    ("T_i (eV)", "T_i", 1.0),
    ("T_e (eV)", "T_e", 1.0),
    ("T_e/T_i", "Te_over_Ti", 1.0),
    ("r_s (m)", "r_s", 1.0),
    ("l_s (m)", "l_s", 1.0),
    ("s (source def.)", "s", 1.0),
    ("rho_i (mm)", "rho_i", 1e3),
    ("L_n/rho_i", "Ln_over_rho_i", 1.0),
    ("rho_i/L_n", "drift", 1.0),
    ("beta_e,s", "beta_e_s", 1.0),
    ("tau_N (us)", "tau_N", 1e6),
    ("tau_E (us)", "tau_E", 1e6),
    ("tau_sonic (us)", "tau_sonic", 1e6),
    ("tau_N/tau_sonic", "tauN_over_tausonic", 1.0),
]


def table_md(data: dict) -> str:
    head = "| Machine, regime | " + " | ".join(c[0] for c in TABLE_COLS) + " |"
    sep = "|" + "---|" * (len(TABLE_COLS) + 1)
    lines = [head, sep]
    for rec in data["records"]:
        cells = [fmt(rec["q"].get(n), sc) for _, n, sc in TABLE_COLS]
        lines.append(f"| {rec['machine']}, {rec['regime_short']} | " + " | ".join(cells) + " |")
    lines.append("")
    lines.append("Reactor shell rows (T-137 model, `findings/screen_closed_line_heirs.json`, B1_thin_shell); "
                 "Delta is the shell thickness. The rho_i/Delta column is rho_i0/Delta, rho_i0 the gyroradius in "
                 "the vacuum field: it compares with the measured rho_i/delta_n only for an FRC-like profile cut at "
                 "the separatrix (there rho_i/delta_n = 0.94 rho_i0/Delta), and it is not the local drift "
                 "rho_i/L_n = 2 rho_i0 (du/dx)/(1 - u^2), u = B/B_v, in which the thresholds are stated; on T-137's "
                 "linear ramp that is 2.5 to 8.7 times rho_i0/Delta and of order 1 at the edge (lab record R121; "
                 "`notes/council13_round1_verdict.md` points 2 and 8):")
    lines.append("")
    shell_cols = [("B (T)", "B", 1.0), ("T_i (keV)", "T_i", 1e-3), ("T_e (keV)", "T_e", 1e-3),
                  ("T_e/T_i", "Te_over_Ti", 1.0), ("rho_i (mm)", "rho_i", 1e3), ("Delta (mm)", "Delta", 1e3),
                  ("rho_i/Delta", "drift", 1.0), ("Delta/rho_i", "Delta_over_rho_i", 1.0),
                  ("mean beta (model)", "beta_mean", 1.0), ("mean beta_e (n_e T_e, B)", "beta_e_mean", 1.0)]
    lines.append("| Shell | " + " | ".join(c[0] for c in shell_cols) + " |")
    lines.append("|" + "---|" * (len(shell_cols) + 1))
    for rec in data["shell_rows"]:
        cells = [fmt(rec["q"].get(n), sc) for _, n, sc in shell_cols]
        lines.append(f"| {rec['regime_short']} | " + " | ".join(cells) + " |")
    lines.append("")
    lines.append("Marks: d = derived (formula and inputs in the JSON), f = read from a figure, a = assumed "
                 "(stated in the JSON), i = T_e not measured in that regime (inferred by the authors or carried over "
                 "from other discharges). Ranges are kept as ranges.")
    return "\n".join(lines)


def extremes(data: dict, qname: str, where=None):
    """(min lo, max hi, id at min, id at max) of a quantity over the measured records."""
    best_lo, best_hi = (math.inf, None), (-math.inf, None)
    for rec in data["records"]:
        if not rec.get("measured", True):
            continue
        if where and not where(rec):
            continue
        iv = as_interval(rec["q"].get(qname, {}).get("value"))
        if iv is None:
            continue
        if iv[0] < best_lo[0]:
            best_lo = (iv[0], rec["id"])
        if iv[1] > best_hi[0]:
            best_hi = (iv[1], rec["id"])
    return best_lo, best_hi


def numbers_md(data: dict) -> str:
    out = []
    (dlo, dlo_id), (dhi, dhi_id) = extremes(data, "drift")
    out.append(f"- Drift parameter rho_i/L_n over measured rows with a gradient length: lowest {dlo:.3g} "
               f"({dlo_id}), highest {dhi:.3g} ({dhi_id}).")
    for rec in data["records"]:
        iv = as_interval(rec["q"].get("drift_local_field_reading", {}).get("value"))
        if iv is not None:
            out.append(f"- Drift parameter, {rec['id']}, if the source's gyroradius is in the separatrix field: "
                       f"{fmt_num(iv[0])} to {fmt_num(iv[1])}.")
    (tlo, tlo_id), (thi, thi_id) = extremes(data, "Te_over_Ti")
    out.append(f"- T_e/T_i over measured rows: lowest {tlo:.3g} ({tlo_id}), highest {thi:.3g} ({thi_id}).")
    (_, _), (mhi, mhi_id) = extremes(data, "Te_over_Ti", where=te_measured)
    out.append(f"- T_e/T_i over measured rows whose T_e was measured in that regime (not inferred or carried over): "
               f"highest {mhi:.3g} ({mhi_id}).")
    (_, _), (ahi, ahi_id) = extremes(data, "Te_over_Ti_alt")
    (_, _), (ahi2, ahi2_id) = extremes(data, "Te_over_Ti_alt2")
    if ahi2 > ahi:
        ahi, ahi_id = ahi2, ahi2_id
    if math.isfinite(ahi):
        out.append(f"- Alternative T_e/T_i reading (second or third source for the same regime): highest {ahi:.3g} "
                   f"({ahi_id}).")
    (_, _), (lhi, lhi_id) = extremes(data, "Ln_over_rho_i")
    out.append(f"- L_n/rho_i over measured rows: largest {lhi:.3g} ({lhi_id}).")
    best = (-math.inf, None, None)
    for rec in data["records"]:
        r = as_interval(rec["q"].get("Te_over_Ti", {}).get("value"))
        te = as_interval(rec["q"].get("T_e", {}).get("value"))
        if rec.get("measured", True) and r is not None and te is not None and r[1] >= 0.6 and te[1] > best[0]:
            best = (te[1], rec["id"], r)
    if best[1]:
        out.append(f"- Highest T_e in a measured row with T_e/T_i reaching 0.6 or more: {best[0]:.3g} eV ({best[1]}, "
                   f"T_e/T_i {fmt_num(best[2][0])}" + (f" to {fmt_num(best[2][1])}" if best[2][0] != best[2][1] else "")
                   + ").")
    (slo, slo_id), (shi, shi_id) = extremes(data, "s")
    out.append(f"- s as the sources define it: highest {shi:.3g} ({shi_id}).")
    for rec in data["records"]:
        iv = as_interval(rec["q"].get("tauN_over_tausonic", {}).get("value"))
        if iv is not None and rec.get("measured", True):
            span = fmt_num(iv[0]) if iv[0] == iv[1] else f"{fmt_num(iv[0])} to {fmt_num(iv[1])}"
            out.append(f"- tau_N/tau_sonic, {rec['id']}: {span}.")
        for k, label in (("tauN_over_tausonic_HPF12", "HPF12"),
                         ("tauN_over_tausonic_alt", "alternative length")):
            iv = as_interval(rec["q"].get(k, {}).get("value"))
            if iv is not None:
                out.append(f"- tau_N/tau_sonic, {rec['id']}, {label}: {fmt_num(iv[0])} to {fmt_num(iv[1])}.")
    for rec in data["records"]:
        iv = as_interval(rec["q"].get("beta_e_s", {}).get("value"))
        if iv is not None:
            out.append(f"- beta_e at the separatrix, {rec['id']} ({rec['formation']}): "
                       f"{fmt_num(iv[0])} to {fmt_num(iv[1])}.")
        iv = as_interval(rec["q"].get("beta_e_s_alt", {}).get("value"))
        if iv is not None:
            out.append(f"- beta_e at the separatrix, {rec['id']}, alternative reading: "
                       f"{fmt_num(iv[0])} to {fmt_num(iv[1])}.")
    for rec in data["shell_rows"]:
        d = as_interval(rec["q"]["drift"]["value"])
        t = as_interval(rec["q"]["Te_over_Ti"]["value"])
        out.append(f"- Shell {rec['id']}: rho_i0/Delta {d[0]:.3g} (not the local drift, R121), "
                   f"lowest measured / shell = {dlo / d[1]:.3g}; "
                   f"T_e/T_i {t[0]:.3g}, shell / highest measured = {t[0] / thi:.3g}"
                   f" (/ highest with measured T_e {mhi:.3g}: {t[0] / mhi:.3g}"
                   + (f"; / alternative {ahi:.3g}: {t[0] / ahi:.3g}" if math.isfinite(ahi) else "") + ").")
    return "\n".join(out)


def te_measured(rec: dict) -> bool:
    """True unless the row's T_e is flagged as inferred (model, figure or carried over from other discharges)."""
    return not rec["q"].get("T_e", {}).get("inferred", False)


def replace_block(text: str, tag: str, body: str) -> str:
    start, end = f"<!-- {tag} START -->", f"<!-- {tag} END -->"
    i, j = text.find(start), text.find(end)
    if i < 0 or j < 0:
        raise ValueError(f"markers for {tag} not found in {MD_PATH}")
    return text[: i + len(start)] + "\n" + body + "\n" + text[j:]


def rebuild_md(data: dict) -> None:
    text = MD_PATH.read_text(encoding="utf-8")
    text = replace_block(text, "TABLE", table_md(data))
    text = replace_block(text, "NUMBERS", numbers_md(data))
    MD_PATH.write_bytes(text.replace("\r\n", "\n").encode("utf-8"))


def load(path: Path = JSON_PATH) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def save(data: dict, path: Path = JSON_PATH) -> None:
    path.write_bytes((json.dumps(data, indent=1, ensure_ascii=False) + "\n").encode("utf-8"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fill", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--md", action="store_true")
    args = ap.parse_args(argv)
    data = load()
    if args.fill:
        n = fill(data)
        save(data)
        print(f"filled {n} derived values")
    if args.check or not (args.fill or args.md):
        problems = check(data)
        for p in problems:
            print("PROBLEM", p)
        print(f"check: {len(problems)} problems")
        if problems:
            return 1
    if args.md:
        rebuild_md(data)
        print(f"rebuilt generated blocks in {MD_PATH}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
