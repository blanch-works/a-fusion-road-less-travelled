"""T-156: kernel checks requested in Council 14 Round 1 (notes/t156_prediction.md).  Collisionless kernel as it stands
(opentrap.disp_lhd after 3083e23); nothing in src/ changed.

PART A, INTEREX sensitivity to the ion temperature gradient (fills as T-151: d, tau, beta, sigma, eta nominal; em on,
electron and ion grad-B drifts on).
  A1  5 and 8 mTorr, eta_e at its nominal value, eta_i in (0, nominal, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6): unmagnetised
      ions over k rho_e geomspace(0.10, 1.0, 40) plus the measured wavenumber (T-151's k rho_e 0.160 / 0.172, k = 6000
      per metre); the fastest wave refined by log-midpoint insertion; magnetised ions at the measured wavenumber.
  A2  3 mTorr, eta_e 0.14, eta_i 0.076 against 0.14 (same set).
  A3  8 mTorr, eta 0.42, beta 0.224 against 0.18 (same set).
  Search rules as T-151 (scripts/t151_interex_points.py): span (min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25) k V_E,
  widened near an edge; magnetised: T-149's stage rules.
PART B, the lattice of the runs-2a boxes: tau 1, beta 0.3, sigma 0.645, eta 0, em, ion grad-B, magnetised ions; for the
  rows S2|d0.3, d0.2, d0.13, d0.1 of findings/t145_lhd_box.json the lattice k rho_e = m kernel_kre / n_wave (k rho_i =
  m kernel_krhoi / n_wave), m = 1 .. up to k_cut_rho_e; the magnetised search (T-145's _mag_at rules, the same as T-149)
  at every m.  Order: the tracked mode (m = n_wave) and its neighbours for every d, then every m with k rho_i <= 25,
  then the rest; the part stops at its ceiling (recorded as not searched).
Caps: every search at most CAP_S of wall-clock time (recorded as capped, never as zero); each part at most PART_S of
  summed search time.  Every search with no root gets a second look: Muller from the nearest searched point's root.
Gates: A at nominal eta reproduces T-151's fastest-wave growth (4.29 / 0.869 / 0.347 Omega_i) to 3 digits; B: the
  tracked mode reproduces yardstick.kernel_gamma_with_switches to 1e-4 relative.

Frames (disp_lhd docstring; lhd_box2d docstring): the kernel works where the ions carry no current, V_E = -V_di, with
k > 0 along V_E (the electron diamagnetic direction).  E x B frame: omega - k V_E (the frame of lhd_box2d and of the
T-145 rows).  Ion rest frame: omega + eta_i k V_E (with eta_i the ions drift at -eta_i V_E in the kernel frame).
Frequencies in MHz: Re omega / Omega_i times 7.62 B MHz (deuterium), B 0.79 / 0.77 / 0.73 T; positive = phase moving
along +k, the electron diamagnetic direction.

Launch (AGENTS.md rule W):
    .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-156 kernel checks" --expect-seconds 3600 \
        --self-reporting -- scripts/t156_council14_kernel_checks.py --run > logs/t156_run.log 2>&1
Resumable (checkpoint findings/t156_council14_kernel_checks.checkpoint.jsonl), honours PAUSE (exit 3).
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from opentrap import disp_lhd as L  # noqa: E402
from opentrap.rootfind import polish_zero  # noqa: E402
import t144_eta_scan as T  # noqa: E402
import t151_interex_points as S  # noqa: E402   (FILLS, _polish, _widening, _unmag_once; its own cap stays unarmed)

FINDINGS = ROOT / "findings"
CKPT = FINDINGS / "t156_council14_kernel_checks.checkpoint.jsonl"
OUT = FINDINGS / "t156_council14_kernel_checks.json"
M = L.MASS_RATIO_D
CAP_S = 120.0
PART_S = 2400.0
MHZ_PER_OM_PER_T = 7.62
FILL = {f["fill"]: f for f in S.FILLS}
B_T = {"3 mTorr": 0.79, "5 mTorr": 0.77, "8 mTorr": 0.73}
KRE_GRID = [float(x) for x in np.geomspace(0.10, 1.0, 40)]
PEAK_ROUNDS = 5
ETA_I_A1 = (0.0, None, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6)          # None: the nominal value
T151_GATE = {"3 mTorr": 4.29, "5 mTorr": 0.869, "8 mTorr": 0.347}
T151_OUT = FINDINGS / "t151_interex_points.json"
T145 = FINDINGS / "t145_lhd_box.json"
B_ROWS = ("S2|d0.3", "S2|d0.2", "S2|d0.13", "S2|d0.1")
B_KRHOI_ALL = 25.0
GATE_B_REL = 1e-4


# ----------------------------------------------------------------------------------------------- cases
def a_cases() -> list:
    """(label, fill, eta_e, eta_i, beta) for every Part A case, in run order, no duplicates."""
    out = []
    for fill in ("5 mTorr", "8 mTorr"):
        f = FILL[fill]
        for ei in ETA_I_A1:
            out.append(("A1", fill, f["eta"], f["eta"] if ei is None else ei, f["beta"]))
    out.append(("A2", "3 mTorr", 0.14, 0.076, 0.04))
    out.append(("A2", "3 mTorr", 0.14, 0.14, 0.04))
    out.append(("A3", "8 mTorr", 0.42, 0.42, 0.224))
    out.append(("A3", "8 mTorr", 0.42, 0.42, 0.18))
    return out


def a_params(fill, eta_e, eta_i, beta, ions) -> L.LayerParams:
    f = FILL[fill]
    return L.LayerParams(drift=f["drift"], tau=f["tau"], beta_i=beta / (1.0 + f["tau"]), sigma=f["sigma"],
                         eta_e=eta_e, eta_i=eta_i, ions=ions)


def a_key(fill, eta_e, eta_i, beta, ions, b) -> str:
    return f"A|{fill}|ee{eta_e:g}|ei{eta_i:g}|beta{beta:g}|{ions}|b{float(b):.15g}"


def b_rows() -> dict:
    data = json.loads(T145.read_text(encoding="utf-8"))
    out = {}
    for k in B_ROWS:
        r = data["rows"][k]
        out[k] = {"d": r["d"], "tau": r["tau"], "beta": r["beta"], "sigma": r["sigma"], "n_wave": r["n_wave"],
                  "box_L": r["box_L"], "kernel_kre": r["kernel_kre"], "kernel_krhoi": r["kernel_krhoi"],
                  "k_cut_rho_e": r["k_cut_rho_e"], "switches": r["switches"],
                  "yardstick_gamma": r["yardstick"]["kernel_gamma_with_switches"],
                  "yardstick_wr_exb": r["yardstick"]["kernel_wr_exb_with_switches"]}
        out[k]["m_max"] = int(math.floor(r["k_cut_rho_e"] / r["kernel_kre"] * r["n_wave"] + 1e-9))
    return out


def b_params(row) -> L.LayerParams:
    return L.LayerParams(drift=row["d"], tau=row["tau"], beta_i=row["beta"] / (1.0 + row["tau"]), sigma=row["sigma"],
                         mass_ratio=M, em=True, grad_b=True, ions="magnetised", ion_grad_b=True, eta_e=0.0, eta_i=0.0)


def b_kre(row, m) -> float:
    return row["kernel_kre"] if m == row["n_wave"] else row["kernel_kre"] * m / row["n_wave"]


def b_order(rows) -> list:
    """(row key, m) in run order: tracked and neighbours, then k rho_i <= 25, then the rest."""
    seen, out = set(), []
    for stage in (0, 1, 2):
        for k, r in rows.items():
            for m in range(1, r["m_max"] + 1):
                kri = r["kernel_krhoi"] * m / r["n_wave"]
                ok = (abs(m - r["n_wave"]) <= 1 if stage == 0 else kri <= B_KRHOI_ALL if stage == 1 else True)
                if ok and (k, m) not in seen:
                    seen.add((k, m))
                    out.append((k, m, stage))
    return out


# ----------------------------------------------------------------------------------------------- capped searches
class _Capped(Exception):
    pass


_INNER = L.dispersion
_DEADLINE: list = [None]


def _disp(p, b, w):
    if _DEADLINE[0] is not None and time.perf_counter() > _DEADLINE[0]:
        raise _Capped(f"search cap of {CAP_S:g} s wall-clock reached")
    return _INNER(p, b, w)


L.dispersion = _disp


def _capped_call(fn) -> dict:
    t0 = time.perf_counter()
    _DEADLINE[0] = t0 + CAP_S
    try:
        rec = fn()
    finally:
        _DEADLINE[0] = None
    rec["wall_seconds"] = round(time.perf_counter() - t0, 3)
    rec["capped"] = "_Capped" in (rec.get("error") or "")
    if rec["capped"]:
        rec["roots"] = []
    return rec


def search_mag(p, b) -> dict:
    rec = _capped_call(lambda: S._widening(
        lambda sp: T.mag_search(p, b, T.DEEP_L, T.L_FLOORS_SHALLOW, T.HARMONIC_FLOOR_L, sp), p.eta_i))
    if rec["roots"]:
        r = rec["roots"][0]
        rec["polish"] = S._polish(p, b, complex(r["wr_over_Om"], r["gamma_over_Om"]) * p.omega_ci)
    return rec


def search_unmag(p, b) -> dict:
    rec = _capped_call(lambda: S._widening(lambda sp: S._unmag_once(p, b, sp), p.eta_i))
    if rec["roots"]:
        r = rec["roots"][0]
        rec["polish"] = S._polish(p, b, complex(r["wr_over_Om"], r["gamma_over_Om"]) * p.omega_ci)
    return rec


def best(rec):
    if not rec["roots"]:
        return None
    return max(rec["roots"], key=lambda x: x["gamma_over_Om"])


def growth(rec) -> float:
    r = best(rec)
    return 0.0 if r is None else max(0.0, r["gamma_over_Om"])


class _Stop(Exception):
    pass


class Runner:
    def __init__(self, ckpt, rep, pause):
        self.ckpt, self.rep, self.pause = ckpt, rep, pause
        self.n_new, self.t0 = 0, time.perf_counter()

    def run(self, phase, key, what, fn) -> dict:
        if key in self.ckpt:
            return self.ckpt.get(key)
        if self.pause.requested() or self.rep.control().pause:
            raise _Stop("pause")
        self.rep.unit_started(phase, key)
        self.rep.set_activity(f"{phase}: {what}; search started {time.strftime('%H:%M:%S')}")
        r = fn()
        r["phase"] = phase
        self.ckpt.append(key, r)
        self.rep.unit_done(phase, key, seconds=r["wall_seconds"])
        self.n_new += 1
        roots = "; ".join(f"{x['gamma_over_Om']:.4g}/{x['wr_over_kVE']:.3f}" for x in r["roots"]) or "none"
        print(f"[{self.n_new}] {phase} | {key}: k rho_i {r['k_rho_i']:.4g} kVE/Om {r['kVE_over_Om']:.3g} roots "
              f"(gamma/Om / Re w/kVE) {roots}; complete {r.get('complete')}"
              f"{'; WIDENED' if r.get('widened') else ''}{'; CAPPED' if r['capped'] else ''}"
              f"{'; ERROR ' + r['error'] if r.get('error') else ''}; {r['wall_seconds']:.1f} s; run "
              f"{time.perf_counter() - self.t0:.0f} s", flush=True)
        return r

    def a_rec(self, case, ions, b) -> dict:
        _, fill, ee, ei, beta = case
        p = a_params(fill, ee, ei, beta, ions)
        b = float(b)
        fn = (lambda: search_mag(p, b)) if ions == "magnetised" else (lambda: search_unmag(p, b))
        return self.run(f"A {ions}", a_key(fill, ee, ei, beta, ions, b),
                        f"{ions} {fill} eta_e {ee:g} eta_i {ei:g} beta {beta:g} k rho_e {b / math.sqrt(2):.4g}", fn)

    def a_peak(self, case, bs) -> None:
        g = {b: growth(self.a_rec(case, "unmagnetised", b)) for b in bs}
        for _ in range(PEAK_ROUNDS):
            xs = sorted(g)
            i = max(range(len(xs)), key=lambda j: g[xs[j]])
            if g[xs[i]] <= 0.0 or i == 0 or i == len(xs) - 1:
                return
            for nb in (math.sqrt(xs[i - 1] * xs[i]), math.sqrt(xs[i] * xs[i + 1])):
                g[nb] = growth(self.a_rec(case, "unmagnetised", nb))


# ----------------------------------------------------------------------------------------------- second look
def second_looks(p, recs: list, sources: list | None = None) -> None:
    """Every search in recs with no root: Muller from the nearest (in b) root among sources (default recs), capped."""
    with_root = [r for r in (recs if sources is None else sources) if r["roots"] and not r.get("capped")]
    for r in recs:
        if r["roots"] or r.get("capped") or not with_root:
            continue
        nb = min(with_root, key=lambda x: abs(math.log(x["b"] / r["b"])))
        x = best(nb)
        om = p.omega_ci
        start = complex(x["wr_over_Om"], x["gamma_over_Om"])
        f = lambda z, b=r["b"]: L.dispersion(p, b, z)   # noqa: E731
        t0 = time.perf_counter()
        _DEADLINE[0] = t0 + CAP_S
        try:
            z, ok = polish_zero(f, start * om, 0.2 * max(abs(start.imag), 0.05) * om)
            dz = abs(f(z))
            res = {"from_k_rho_i": nb["k_rho_i"], "start": [start.real, start.imag], "converged": bool(ok),
                   "gamma_over_Om": z.imag / om, "wr_over_Om": z.real / om, "abs_D": dz,
                   "growing_root_found": bool(ok and z.imag > 0.0 and dz < 1e-10)}
        except Exception as exc:                     # noqa: BLE001
            res = {"from_k_rho_i": nb["k_rho_i"], "error": f"{type(exc).__name__}: {exc}", "growing_root_found": False}
        finally:
            _DEADLINE[0] = None
        res["seconds"] = round(time.perf_counter() - t0, 3)
        r["second_look"] = res


# ----------------------------------------------------------------------------------------------- compile
def freqs(wr_om: float, kve_om: float, eta_i: float, B: float | None) -> dict:
    out = {"wr_kernel_over_Om": wr_om, "wr_ExB_over_Om": wr_om - kve_om, "wr_ion_rest_over_Om": wr_om + eta_i * kve_om}
    if B is not None:
        s = MHZ_PER_OM_PER_T * B
        out.update(f_kernel_MHz=wr_om * s, f_ExB_MHz=(wr_om - kve_om) * s, f_ion_rest_MHz=(wr_om + eta_i * kve_om) * s)
    return out


def row_of(r: dict, eta_i: float, B) -> dict:
    x = best(r)
    out = {"b": r["b"], "k_rho_e": r["b"] / math.sqrt(2.0), "k_rho_i": r["k_rho_i"], "kVE_over_Om": r["kVE_over_Om"],
           "gamma_over_Om": None if r.get("capped") else growth(r), "n_roots": len(r["roots"]), "complete": r.get("complete"),
           "capped": r.get("capped"), "error": r.get("error"), "widened": r.get("widened"),
           "wall_seconds": r["wall_seconds"], "polish": r.get("polish"), "second_look": r.get("second_look")}
    if x is not None:
        out.update(best_root_gamma_over_Om=x["gamma_over_Om"], wr_over_kVE=x["wr_over_kVE"],
                   **freqs(x["wr_over_Om"], r["kVE_over_Om"], eta_i, B),
                   all_roots=[[y["gamma_over_Om"], y["wr_over_Om"] - r["kVE_over_Om"]] for y in r["roots"]])
        if B is not None:
            out["gamma_per_s"] = x["gamma_over_Om"] * S.E_CHARGE * B / S.M_DEUTERON
    sl = r.get("second_look")
    if sl and sl.get("growing_root_found"):
        out["flag"] = "search found no root; the second look found a growing root (see second_look)"
    return out


def compile_a(run: Runner) -> dict:
    cases = []
    for case in a_cases():
        label, fill, ee, ei, beta = case
        f, B = FILL[fill], B_T[fill]
        pu, pm = a_params(fill, ee, ei, beta, "unmagnetised"), a_params(fill, ee, ei, beta, "magnetised")
        pre = a_key(fill, ee, ei, beta, "unmagnetised", 0.0).rsplit("|b", 1)[0] + "|b"
        recs = sorted((r for k, r in run.ckpt.records.items() if k.startswith(pre)), key=lambda r: r["b"])
        second_looks(pu, recs)
        rows = [row_of(r, ei, B) for r in recs]
        grow = [x for x in rows if (x["gamma_over_Om"] or 0.0) > 0.0]
        fastest = max(grow, key=lambda x: x["gamma_over_Om"]) if grow else None
        if fastest is not None:
            fastest = dict(fastest, position="lower edge" if fastest["b"] == rows[0]["b"] else
                           "upper edge" if fastest["b"] == rows[-1]["b"] else "interior")
        bm = f["k_rho_e_measured"] * math.sqrt(2.0)
        meas_u = next((x for x in rows if x["b"] == bm), None)
        rm = run.ckpt.get(a_key(fill, ee, ei, beta, "magnetised", bm))
        others = [run.ckpt.get(a_key(fill, c2, c3, c4, "magnetised", bm)) for (_, f2, c2, c3, c4) in a_cases()
                  if f2 == fill and a_key(fill, c2, c3, c4, "magnetised", bm) in run.ckpt]
        second_looks(pm, [rm], sources=sorted(others, key=lambda r: abs(r["k_rho_i"] - rm["k_rho_i"])))
        meas_m = row_of(rm, ei, B)
        cases.append({"part": label, "fill": fill, "drift": f["drift"], "tau": f["tau"], "beta": beta,
                      "beta_i": beta / (1.0 + f["tau"]), "sigma": f["sigma"], "eta_e": ee, "eta_i": ei, "B_T": B,
                      "eta_i_times_drift": ei * f["drift"],
                      "beyond_kernel_gradient_limit": ei * f["drift"] > 0.3,
                      "fastest_unmagnetised": fastest, "measured_k_rho_e": f["k_rho_e_measured"],
                      "at_measured_unmagnetised": meas_u, "at_measured_magnetised": meas_m,
                      "no_growth_on_grid": fastest is None, "curve_unmagnetised": rows,
                      "capped": [x["k_rho_e"] for x in rows + [meas_m] if x["capped"]],
                      "errors": [x["error"] for x in rows + [meas_m] if x["error"] and not x["capped"]],
                      "second_look_growing": [x["k_rho_e"] for x in rows + [meas_m] if x.get("flag")]})
    gate = []
    for fill, (ee, ei, beta) in (("3 mTorr", (0.14, 0.14, 0.04)), ("5 mTorr", (0.32, 0.32, 0.09)),
                                 ("8 mTorr", (0.42, 0.42, 0.18))):
        c = next(c for c in cases if c["fill"] == fill and c["eta_e"] == ee and c["eta_i"] == ei and c["beta"] == beta)
        t151 = next(x for x in json.loads(T151_OUT.read_text(encoding="utf-8"))["cells"]
                    if x["fill"] == fill and x["eta_i"] == ei)["short_wave_peak_unmagnetised"]["gamma_over_Om"]
        g = None if c["fastest_unmagnetised"] is None else c["fastest_unmagnetised"]["gamma_over_Om"]
        gate.append({"fill": fill, "new": g, "t151_printed_3_digits": T151_GATE[fill], "t151_full": t151,
                     "rel_to_t151_full": None if g is None else (g - t151) / t151,
                     "pass": g is not None and float(f"{g:.3g}") == T151_GATE[fill]})
    return {"cases": cases, "gate": {"rule": "nominal eta: fastest-wave growth to 3 significant digits of T-151's",
                                     "rows": gate, "pass": all(x["pass"] for x in gate)}}


def compile_b(run: Runner, rows: dict, part_stopped: bool) -> dict:
    out = {}
    for k, r in rows.items():
        p = b_params(r)
        recs = []
        for m in range(1, r["m_max"] + 1):
            rec = run.ckpt.get(f"B|{k}|m{m}") if f"B|{k}|m{m}" in run.ckpt else None
            recs.append((m, rec))
        second_looks(p, [rec for _, rec in recs if rec is not None])
        lattice = []
        for m, rec in recs:
            kri = r["kernel_krhoi"] * m / r["n_wave"]
            if rec is None:
                lattice.append({"m": m, "k_rho_i": kri, "k_rho_e": b_kre(r, m), "searched": False,
                                "note": "not searched: part ceiling"})
                continue
            x = row_of(rec, 0.0, None)
            x.update(m=m, searched=True, tracked=(m == r["n_wave"]),
                     harmonic=None if x.get("wr_ExB_over_Om") is None else int(round(-x["wr_ExB_over_Om"])),
                     floor=rec.get("floor"), deep_ran=rec.get("deep_ran"))
            lattice.append(x)
        grow = [x for x in lattice if x.get("searched") and (x["gamma_over_Om"] or 0.0) > 0.0]
        fastest = max(grow, key=lambda x: x["gamma_over_Om"]) if grow else None
        tr = next(x for x in lattice if x["m"] == r["n_wave"])
        g = tr.get("gamma_over_Om") if tr.get("searched") else None
        out[k] = {**{q: r[q] for q in ("d", "tau", "beta", "sigma", "n_wave", "box_L", "kernel_kre", "kernel_krhoi",
                                       "k_cut_rho_e", "m_max", "switches", "yardstick_gamma", "yardstick_wr_exb")},
                  "lattice_k_rho_i_step": r["kernel_krhoi"] / r["n_wave"],
                  "growing": [{q: x.get(q) for q in ("m", "k_rho_i", "k_rho_e", "gamma_over_Om", "wr_ExB_over_Om",
                                                       "wr_kernel_over_Om", "harmonic", "complete", "tracked")}
                              for x in grow],
                  "fastest": None if fastest is None else {q: fastest.get(q) for q in
                                                           ("m", "k_rho_i", "gamma_over_Om", "wr_ExB_over_Om",
                                                            "harmonic", "tracked")},
                  "fastest_is_tracked": fastest is not None and fastest["m"] == r["n_wave"],
                  "tracked_gamma": g,
                  "gate": {"yardstick": r["yardstick_gamma"], "new": g,
                           "rel": None if g is None else (g - r["yardstick_gamma"]) / r["yardstick_gamma"],
                           "pass": g is not None and abs(g - r["yardstick_gamma"]) <= GATE_B_REL * r["yardstick_gamma"]},
                  "capped_m": [x["m"] for x in lattice if x.get("capped")],
                  "not_searched_m": [x["m"] for x in lattice if not x.get("searched")],
                  "incomplete_m": [x["m"] for x in lattice if x.get("searched") and not x.get("complete")],
                  "second_look_growing_m": [x["m"] for x in lattice if x.get("flag")],
                  "lattice": lattice}
    return {"rows": out, "part_ceiling_reached": part_stopped,
            "gate": {"rule": f"tracked mode gamma = yardstick.kernel_gamma_with_switches to {GATE_B_REL:g} relative",
                     "pass": all(v["gate"]["pass"] for v in out.values())}}


# ----------------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter

    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true")
    a = ap.parse_args(argv)
    rows = b_rows()
    header = {"script": "t156_council14_kernel_checks", "version": 1, "a_cases": a_cases(), "kre_grid": KRE_GRID,
              "peak_rounds": PEAK_ROUNDS, "b_rows": {k: [v["kernel_kre"], v["n_wave"], v["m_max"]] for k, v in rows.items()},
              "cap_s": CAP_S}
    ckpt = JsonlCheckpoint(CKPT, header)
    pause = PauseRequest()
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    rep = RunReporter(title="T-156 kernel checks (Council 14)", kind="t156",
                      resume_argv=[sys.executable, str(Path(__file__).resolve()), "--run"],
                      artifacts={"checkpoint": CKPT, "output": OUT}, run_key=f"t156:{OUT}", workers=1)
    plan_a_u = [a_key(c[1], c[2], c[3], c[4], "unmagnetised", kre * math.sqrt(2.0)) for c in a_cases()
                for kre in KRE_GRID + [FILL[c[1]]["k_rho_e_measured"]]]
    plan_a_m = [a_key(c[1], c[2], c[3], c[4], "magnetised", FILL[c[1]]["k_rho_e_measured"] * math.sqrt(2.0))
                for c in a_cases()]
    plan_b = [f"B|{k}|m{m}" for k, m, _ in b_order(rows)]
    phases = {"A unmagnetised": list(dict.fromkeys(plan_a_u)), "A magnetised": list(dict.fromkeys(plan_a_m)),
              "B lattice": plan_b}
    rep.plan([Phase(n, ks) for n, ks in phases.items()])
    for n, ks in phases.items():
        for k in ks:
            if k in ckpt:
                rep.unit_done(n, k, seconds=ckpt.get(k)["wall_seconds"], already=True)
    rep.flush()
    run = Runner(ckpt, rep, pause)
    print(f"T-156: {len(ckpt)} searches already in the checkpoint", flush=True)
    try:
        # PART A
        for case in a_cases():
            bs = [kre * math.sqrt(2.0) for kre in KRE_GRID]
            run.a_peak(case, bs)
            run.a_rec(case, "unmagnetised", FILL[case[1]]["k_rho_e_measured"] * math.sqrt(2.0))
        for case in a_cases():
            run.a_rec(case, "magnetised", FILL[case[1]]["k_rho_e_measured"] * math.sqrt(2.0))
        part_a = compile_a(run)
        print("gate A: " + ("pass" if part_a["gate"]["pass"] else "FAIL") + "; " +
              "; ".join(f"{g['fill']} {g['new']}" for g in part_a["gate"]["rows"]), flush=True)
        # PART B
        spent = sum(r["wall_seconds"] for k, r in ckpt.records.items() if k.startswith("B|"))
        stopped = False
        for k, m, stage in b_order(rows):
            key = f"B|{k}|m{m}"
            if key in ckpt:
                continue
            if spent >= PART_S:
                stopped = True
                print(f"part B ceiling ({PART_S:g} s of search time) reached: stopping part B", flush=True)
                break
            r = rows[k]
            p = b_params(r)
            b = b_kre(r, m) * math.sqrt(2.0)
            rec = run.run("B lattice", key, f"{k} m {m} k rho_i {p.k_rho_i(b):.4g} (stage {stage})",
                          lambda p=p, b=b: search_mag(p, b))
            spent += rec["wall_seconds"]
        part_b = compile_b(run, rows, stopped)
        print("gate B: " + ("pass" if part_b["gate"]["pass"] else "FAIL") + "; " +
              "; ".join(f"{k} {v['gate']['new']} vs {v['gate']['yardstick']}" for k, v in part_b["rows"].items()),
              flush=True)
        out = {"test": "T-156", "date": dt.date.today().isoformat(),
               "script": "scripts/t156_council14_kernel_checks.py --run",
               "git_head": T._git("rev-parse", "--short", "HEAD"),
               "kernel_commit": T._git("log", "-1", "--format=%h", "--", "src/opentrap/disp_lhd.py"),
               "rootfind_commit": T._git("log", "-1", "--format=%h", "--", "src/opentrap/rootfind.py"),
               "frames": {"kernel": "ions carry no current (V_E = -V_di); k > 0 along V_E, the electron diamagnetic "
                                    "direction; Re omega in this frame is wr_kernel",
                          "ExB": "omega - k V_E (frame of lhd_box2d and of the T-145 rows)",
                          "ion_rest": "omega + eta_i k V_E (ions drift at -eta_i V_E in the kernel frame)",
                          "MHz": "Re omega / Omega_i x 7.62 B MHz; positive: phase moves along +k (electron "
                                 "diamagnetic direction)"},
               "rules": {"cap_s_wall": CAP_S, "part_ceiling_s": PART_S, "kre_grid": "geomspace(0.10, 1.0, 40)",
                         "peak_rounds": PEAK_ROUNDS, "search": "T-151 / T-149 rules (scripts/t151_interex_points.py)",
                         "second_look": "Muller from the nearest searched point's best root for every search with no "
                                        "root; a converged growing root with |D| < 1e-10 is flagged",
                         "part_b_order": "tracked mode and neighbours, then k rho_i <= 25, then the rest"},
               "part_a": part_a, "part_b": part_b,
               "gates_pass": {"A": part_a["gate"]["pass"], "B": part_b["gate"]["pass"]}}
        T._write(OUT, out)
    except _Stop as stop:
        rep.close(state="paused", message=f"{stop}: {len(ckpt)} searches in the checkpoint")
        print(f"stopped ({stop}); run again to continue", flush=True)
        return 3
    except Exception as exc:
        rep.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    rep.close(state="finished", message=f"Saved {OUT.name}; gates A {part_a['gate']['pass']}, B {part_b['gate']['pass']}")
    print(f"saved {OUT}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
