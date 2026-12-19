"""Stage 3A' prep checks 4 and 5: a complete inventory of the unstable local modes.

Earlier sweeps (Stage 1, Stage 2A) started a root finder from seeds near each alpha harmonic and
kept the fastest-growing root they reached.  That cannot show that nothing was missed.  Here, for
every alpha model and every ``k_perp`` on a grid, ALL roots of the full electromagnetic
dispersion relation with

    gamma_lo <= Im(omega) <= gamma_hi,    w_lo <= Re(omega) / Om_p <= w_hi

are counted with the argument principle and then located (``opentrap.rootfind``).  The number of
roots found has to equal the winding number of the determinant around the box, otherwise the
point is reported as incomplete.

Prep check 4 (fast-wave / ICE branches): ``k_perp rho_p`` from 0.30 to 3.00 in steps of 0.02;
    every root is kept whatever its polarisation, and roots with a longitudinal fraction below
    50 % are listed separately.
Prep check 5 (multi-root map): the same inventory up to ``k_perp rho_p = 14``; roots are linked
    into branches along ``k_perp`` and the growth-rate maximum of each branch is refined.

Usage:
    python scripts/run_stage3a_root_inventory.py [--cases mirror_R2_flat mirror_R5_flat ring_2p9_true]
        [--gamma-lo 5e-4] [--k-top 14] [--w-lo 0.30] [--w-hi 6.90] [--out findings/stage3a_root_inventory.json]

``--w-lo`` / ``--w-hi`` move the Re(omega) band of the box (in Om_p), e.g. 6.4 .. 9.0 for alpha
harmonics 13 .. 17.  The defaults reproduce the published inventory and its checkpoint header.

Running on the shared workstation (see ``opentrap.runctl``):
    * Default is a background run: lowest process priority and two workers on the 4-core PC.
      ``--full-throttle`` (normal priority, six workers) is for a time window agreed with the user.
    * Every finished ``k_perp`` point is appended to ``<out>.checkpoint.jsonl`` at once.  Re-running
      the same command continues where the last run stopped, whether it was paused or killed.
    * To pause: create an empty file ``PAUSE`` in the repository root (``scripts/pause_all.cmd``) or
      ``<out>.pause``.  Points in flight are finished and saved, then the run exits with code 3.
"""

from __future__ import annotations

import argparse
from bisect import bisect_left
import json
import math
import os
import sys
import time
import traceback
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait
from pathlib import Path

# One thread per worker process: the linear algebra here is 3 x 3, threads only fight each other.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

from opentrap.disp_em import ElectromagneticDispersion  # noqa: E402
from opentrap.disp_es import DispersionSpecies  # noqa: E402
from opentrap.dist import SeparableGaussianRing  # noqa: E402
from opentrap.rootfind import find_zeros_in_box  # noqa: E402
from opentrap.runctl import (  # noqa: E402
    JsonlCheckpoint,
    PauseRequest,
    Phase,
    RunReporter,
    gentle_worker_count,
    lower_priority,
    priority_class,
    read_json_atomic,
    set_priority,
    strip_fresh_flag,
)
from opentrap.scan import build_pb11_reactor_entries  # noqa: E402
from opentrap.species import C_LIGHT  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = ROOT / "findings" / "stage2a_em_results.json"
PUBLISHED_INVENTORY = ROOT / "findings" / "stage3a_root_inventory.json"
B0 = 10.0
K_PAR = 0.3
W_LO, W_HI = 0.30, 6.90          # Re(omega) / Om_p: alpha harmonics 1 .. 13 (Om_alpha = 0.5034 Om_p)
# The band actually used: the defaults above, or ``--w-lo`` / ``--w-hi``.  Set in the parent and handed
# to every worker through the pool initialiser (workers are spawned on Windows and do not see the parent).
RE_BOX: list[float] = [W_LO, W_HI]
GAMMA_HI = 0.25                  # top of the main box, in Om_p
GAMMA_TOP = 2.0                  # a second, cheap box [GAMMA_HI, GAMMA_TOP] is checked to be empty
CASES = ("mirror_R2_flat", "mirror_R5_flat", "ring_2p9_true")

_EM_CACHE: dict[str, tuple[ElectromagneticDispersion, float, float, float]] = {}
# case -> n_alpha / n_i.  Empty: the library default (2%), which is what the published inventory used.
# Filled by ``--alpha-fraction`` in the parent and handed to every worker through the pool initialiser.
ALPHA_FRACTION: dict[str, float] = {}
G6A_CHECKS = ROOT / "findings" / "stage3a_g6a_checks.json"


def build_entries(case: str) -> list[DispersionSpecies]:
    extra = {"n_alpha_over_ni": ALPHA_FRACTION[case]} if case in ALPHA_FRACTION else {}
    if case == "ring_2p9_true":
        e_base = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="gaussian_ring", **extra)
        sp_a = e_base[-1].species
        dist = SeparableGaussianRing.from_energy_and_spreads(
            2.9e6, sp_a.mass, 0.25, 0.50, n_perp=200, match_mean_energy=True
        )
        return e_base[:-1] + [DispersionSpecies(sp_a, dist=dist)]
    mirror_R = 2.0 if "R2" in case else 5.0
    return build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=mirror_R, **extra
    )


def resolve_alpha_fraction(spec: str | None, cases: list[str]) -> dict[str, float]:
    """``--alpha-fraction``: nothing (library default), a number for every case, or ``source``.

    ``source`` takes the source-consistent alpha density of each mirror case from check S1
    (``findings/stage3a_g6a_checks.json``); the ring model has no such calculation.
    """
    if spec is None:
        return {}
    if spec != "source":
        val = float(spec)
        if not 0.0 < val < 0.2:
            raise SystemExit("--alpha-fraction must be between 0 and 0.2 (it is n_alpha / n_i, not a percentage)")
        return {case: val for case in cases}
    table = json.loads(G6A_CHECKS.read_text(encoding="utf-8"))["S1b_growth_vs_alpha_fraction"]["source_consistent_fraction"]
    out = {}
    for case in cases:
        tag = "R2" if "R2" in case else "R5" if "R5" in case else None
        if tag is None:
            raise SystemExit(f"--alpha-fraction source: no source-consistent density exists for {case}; pass --cases")
        out[case] = float(table[tag])
    return out


def get_em(case: str) -> tuple[ElectromagneticDispersion, float, float, float]:
    """``(solver, Om_p, rho_p, Om_alpha)``, built once per process."""
    if case not in _EM_CACHE:
        entries = build_entries(case)
        em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
        sp_p = next(e.species for e in entries if e.species.name == "p")
        sp_a = next(e.species for e in entries if e.species.name == "alpha")
        _EM_CACHE[case] = (em, sp_p.omega_c(B0), sp_p.rho_t(B0), sp_a.omega_c(B0))
    return _EM_CACHE[case]


def k_grid(k_top: float = 14.0) -> list[float]:
    """``k_perp rho_p``: 0.30 .. 3.00 step 0.02, .. 8.00 step 0.05, .. 14.0 step 0.1, then step 0.2 up to ``k_top``."""
    ks = [round(0.30 + 0.02 * i, 4) for i in range(136)]
    ks += [round(3.05 + 0.05 * i, 4) for i in range(100)]
    ks += [round(8.10 + 0.10 * i, 4) for i in range(60)]
    k = 14.2
    while k <= k_top + 1e-9:
        ks.append(round(k, 4))
        k += 0.2
    return [k for k in ks if k <= k_top + 1e-9]


def analytic_det(em: ElectromagneticDispersion, k_perp: float, k_par: float, Om_p: float):
    """``x -> det M(x Om_p) * (omega^2 / k^2 c^2)^2``: analytic in ``omega`` (unlike ``det_scaled``,
    whose ``|omega|`` normalisation leaves the phase alone but is not analytic), and of order one."""
    k2c2 = (k_perp * k_perp + k_par * k_par) * C_LIGHT * C_LIGHT

    def f(x: complex) -> complex:
        w = x * Om_p
        M, _ = em.wave_matrix(w, k_perp, k_par)
        return complex(np.linalg.det(M)) * (w * w / k2c2) ** 2

    return f


def describe_root(case: str, omega: complex, k_rho: float, k_par: float) -> dict:
    """Polarisation, energy shares and solver cross-check of one root (``omega`` in rad/s)."""
    em, Om_p, rho_p, Om_a = get_em(case)
    k_perp = k_rho / rho_p
    r = em.solve_root(omega, k_perp, k_par, sv_tol=1e-10, max_iter=50)
    shift = abs(r.omega - omega) / Om_p
    w_use = r.omega if (r.converged and shift < 1e-5) else omega
    pp = em.polarization_and_power(w_use, k_perp, k_par)
    p2we = pp["P_over_2WE"]
    sh = pp["shares_Lalpha"]
    return {
        "k_perp_rho_p": k_rho,
        "omega_re_over_Omp": w_use.real / Om_p,
        "gamma_over_Omp": w_use.imag / Om_p,
        "omega_over_Om_alpha": w_use.real / Om_a,
        "harmonic_n": int(round(w_use.real / Om_a)),
        "solver_converged": bool(r.converged),
        "solver_shift_over_Omp": shift,
        "min_singular_ratio": float(pp["min_singular_ratio"]),
        "closure_rel_error": float(pp["closure_rel_error"]),
        "longitudinal_frac": float(pp["longitudinal_frac"]),
        "WB_over_WE": float(pp["WB_over_WE"]),
        "alpha_drives": bool(p2we.get("alpha", 0.0) < 0.0),
        "f_p": sh.get("p"),
        "f_B": sh.get("B11"),
        "f_e": sh.get("e"),
        "f_field": sh.get("field_EM"),
    }


def inventory_at(case: str, k_rho: float, k_par: float, gamma_lo: float, h_fac: float, retry: bool = True) -> dict:
    """Every root with ``gamma >= gamma_lo`` at one ``k_perp``."""
    em, Om_p, rho_p, _ = get_em(case)
    k_perp = k_rho / rho_p
    f = analytic_det(em, k_perp, k_par, Om_p)
    t0 = time.perf_counter()
    w_lo, w_hi = RE_BOX
    res = find_zeros_in_box(f, w_lo, w_hi, gamma_lo, GAMMA_HI, h_bottom=gamma_lo * h_fac)
    h_used = h_fac
    first_warnings = list(res.warnings)
    if retry and not res.complete:
        h_used = 0.25 * h_fac
        res = find_zeros_in_box(f, w_lo, w_hi, gamma_lo, GAMMA_HI, h_bottom=gamma_lo * h_used)
    top = find_zeros_in_box(f, w_lo, w_hi, GAMMA_HI, GAMMA_TOP, h_bottom=0.05)
    roots = [describe_root(case, z * Om_p, k_rho, k_par) for z in res.roots]
    return {
        "case": case,
        "k_perp_rho_p": k_rho,
        "n_winding": res.n_expected,
        "n_found": len(res.roots),
        "complete": bool(res.complete),
        "h_bottom_over_gamma_lo": h_used,
        "n_evals": res.n_evals,
        "warnings": res.warnings,
        "first_pass_warnings": first_warnings if h_used != h_fac else [],
        "top_box_winding": top.n_expected,
        "top_box_complete": bool(top.complete),
        "seconds": time.perf_counter() - t0,
        "roots": roots,
    }


def _task(args: tuple) -> dict:
    try:
        return inventory_at(*args)
    except Exception:  # one bad point must not cost the whole sweep; it is reported as incomplete
        case, k_rho, _, _, h_fac, _ = args
        return {
            "case": case,
            "k_perp_rho_p": k_rho,
            "n_winding": -1,
            "n_found": 0,
            "complete": False,
            "h_bottom_over_gamma_lo": h_fac,
            "n_evals": 0,
            "warnings": ["exception: " + traceback.format_exc(limit=4)],
            "first_pass_warnings": [],
            "top_box_winding": 0,
            "top_box_complete": False,
            "seconds": 0.0,
            "roots": [],
        }


# --------------------------------------------------------------------------------------------
# Post-processing: branches along k_perp and their growth-rate maxima
# --------------------------------------------------------------------------------------------

def link_branches(points: list[dict]) -> list[list[dict]]:
    """Link the roots of neighbouring ``k_perp`` points into branches (greedy, with extrapolation)."""
    points = sorted(points, key=lambda p: p["k_perp_rho_p"])
    finished: list[list[dict]] = []
    active: list[list[dict]] = []
    k_prev: float | None = None
    for pt in points:
        k = pt["k_perp_rho_p"]
        roots = pt["roots"]
        dk = (k - k_prev) if k_prev is not None else 0.0
        tol = 0.02 + 0.3 * dk
        pairs = []
        for ib, br in enumerate(active):
            w1 = complex(br[-1]["omega_re_over_Omp"], br[-1]["gamma_over_Omp"])
            pred = w1
            if len(br) >= 2:
                w0 = complex(br[-2]["omega_re_over_Omp"], br[-2]["gamma_over_Omp"])
                dk0 = br[-1]["k_perp_rho_p"] - br[-2]["k_perp_rho_p"]
                if dk0 > 0:
                    pred = w1 + (w1 - w0) * (dk / dk0)
            for ir, rt in enumerate(roots):
                w = complex(rt["omega_re_over_Omp"], rt["gamma_over_Omp"])
                pairs.append((min(abs(w - pred), abs(w - w1)), ib, ir))
        pairs.sort()
        used_b: set[int] = set()
        used_r: set[int] = set()
        for cost, ib, ir in pairs:
            if cost > tol or ib in used_b or ir in used_r:
                continue
            active[ib].append(roots[ir])
            used_b.add(ib)
            used_r.add(ir)
        still = [br for ib, br in enumerate(active) if ib in used_b]
        finished += [br for ib, br in enumerate(active) if ib not in used_b]
        still += [[rt] for ir, rt in enumerate(roots) if ir not in used_r]
        active = still
        k_prev = k
    return finished + active


def refine_peak(case: str, k_par: float, k_lo: float, k_hi: float, k0: float, w0_over_Omp: complex) -> dict | None:
    """Golden-section maximum of ``gamma(k_perp)`` on ``[k_lo, k_hi]`` by continuation from ``(k0, w0)``."""
    em, Om_p, rho_p, _ = get_em(case)
    known: dict[float, complex] = {k0: w0_over_Omp * Om_p}

    def gamma(k: float) -> float:
        ks = min(known, key=lambda q: abs(q - k))
        r = em.solve_root(known[ks], k / rho_p, k_par, sv_tol=1e-10, max_iter=50)
        if not r.converged or abs(r.omega - known[ks]) > 0.03 * Om_p:
            return -math.inf
        known[k] = r.omega
        return r.omega.imag

    inv_phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = k_lo, k_hi
    c, d = b - inv_phi * (b - a), a + inv_phi * (b - a)
    gc, gd = gamma(c), gamma(d)
    for _ in range(60):
        if b - a < 2e-5:
            break
        if gc >= gd:
            b, d, gd = d, c, gc
            c = b - inv_phi * (b - a)
            gc = gamma(c)
        else:
            a, c, gc = c, d, gd
            d = a + inv_phi * (b - a)
            gd = gamma(d)
    finite = {k: w for k, w in known.items() if k_lo <= k <= k_hi}
    if not finite:
        return None
    k_best = max(finite, key=lambda k: finite[k].imag)
    rec = describe_root(case, finite[k_best], k_best, k_par)
    rec["bracket"] = [k_lo, k_hi]
    return rec


def summarise_case(case: str, points: list[dict], k_par: float, gamma_lo: float, re_box: tuple[float, float] | None = None) -> dict:
    """``re_box`` (the Re(omega) band in Om_p, default ``RE_BOX``) is used only to flag branches whose
    roots come within 0.01 Om_p of its edges: such a branch may continue outside the band."""
    w_lo, w_hi = re_box if re_box is not None else RE_BOX
    points = sorted(points, key=lambda p: p["k_perp_rho_p"])
    ks = [p["k_perp_rho_p"] for p in points]
    k_min, k_max = ks[0], ks[-1]
    branches = []
    for br in link_branches(points):
        g = [r["gamma_over_Omp"] for r in br]
        i_pk = int(np.argmax(g))
        kb = [r["k_perp_rho_p"] for r in br]
        i_grid = ks.index(kb[i_pk])
        k_lo = ks[max(i_grid - 1, 0)]
        k_hi = ks[min(i_grid + 1, len(ks) - 1)]
        peak = refine_peak(
            case, k_par, k_lo, k_hi, kb[i_pk], complex(br[i_pk]["omega_re_over_Omp"], br[i_pk]["gamma_over_Omp"])
        )
        if peak is None or peak["gamma_over_Omp"] < g[i_pk] - 1e-9:
            peak = dict(br[i_pk], bracket=[k_lo, k_hi])
        at_edge = kb[i_pk] in (k_min, k_max)
        w_br = [r["omega_re_over_Omp"] for r in br]
        near_band_edge = min(w_br) - w_lo < 0.01 or w_hi - max(w_br) < 0.01
        n_votes = [r["harmonic_n"] for r in br]
        branches.append(
            {
                "harmonic_n": int(max(set(n_votes), key=n_votes.count)),
                "k_range": [kb[0], kb[-1]],
                "n_points": len(br),
                "peak": peak,
                "peak_grid_gamma_over_Omp": g[i_pk],
                "peak_at_scan_edge": bool(at_edge),
                "near_band_edge": bool(near_band_edge),
                "min_longitudinal_frac": float(min(r["longitudinal_frac"] for r in br)),
                "max_WB_over_WE": float(max(r["WB_over_WE"] for r in br)),
                "track": [
                    [r["k_perp_rho_p"], r["omega_re_over_Omp"], r["gamma_over_Omp"], r["longitudinal_frac"], r["f_p"], r["f_B"], r["f_e"]]
                    for r in br
                ],
            }
        )
    branches.sort(key=lambda b: -b["peak"]["gamma_over_Omp"])

    by_harmonic: dict[str, list[dict]] = {}
    for b in branches:
        p = b["peak"]
        by_harmonic.setdefault(str(b["harmonic_n"]), []).append(
            {
                "k_perp_rho_p": p["k_perp_rho_p"],
                "omega_re_over_Omp": p["omega_re_over_Omp"],
                "gamma_over_Omp": p["gamma_over_Omp"],
                "f_p": p["f_p"],
                "f_B": p["f_B"],
                "f_e": p["f_e"],
                "WB_over_WE": p["WB_over_WE"],
                "longitudinal_frac": p["longitudinal_frac"],
                "k_range": b["k_range"],
                "n_points": b["n_points"],
                "peak_at_scan_edge": b["peak_at_scan_edge"],
                "near_band_edge": b["near_band_edge"],
            }
        )

    all_roots = [r for p in points for r in p["roots"]]
    low_k = [r for r in all_roots if r["k_perp_rho_p"] <= 3.0 + 1e-9]
    em_like = [r for r in all_roots if r["longitudinal_frac"] < 0.5]
    check4 = {
        "k_perp_rho_p_range": [k_min, 3.0],
        "n_roots": len(low_k),
        "min_longitudinal_frac": min((r["longitudinal_frac"] for r in low_k), default=None),
        "n_roots_longitudinal_below_50pct": len([r for r in low_k if r["longitudinal_frac"] < 0.5]),
        "lowest_k_perp_rho_p_with_a_root": min((r["k_perp_rho_p"] for r in low_k), default=None),
        "max_gamma_by_harmonic": {
            str(n): max(r["gamma_over_Omp"] for r in low_k if r["harmonic_n"] == n)
            for n in sorted({r["harmonic_n"] for r in low_k})
        },
    }
    quality = {
        "n_k_points": len(points),
        "n_complete": sum(p["complete"] for p in points),
        "incomplete_k": [p["k_perp_rho_p"] for p in points if not p["complete"]],
        "n_retried_with_finer_contour": sum(p["h_bottom_over_gamma_lo"] != points[0]["h_bottom_over_gamma_lo"] for p in points),
        "top_box_nonzero_k": [p["k_perp_rho_p"] for p in points if p["top_box_winding"] != 0 or not p["top_box_complete"]],
        "n_roots_total": len(all_roots),
        "max_solver_shift_over_Omp": max((r["solver_shift_over_Omp"] for r in all_roots), default=0.0),
        "n_solver_not_converged": sum(not r["solver_converged"] for r in all_roots),
        "max_closure_rel_error": max((r["closure_rel_error"] for r in all_roots), default=0.0),
        "n_not_alpha_driven": sum(not r["alpha_drives"] for r in all_roots),
        "max_gamma_over_Omp": max((r["gamma_over_Omp"] for r in all_roots), default=0.0),
        "evals": int(sum(p["n_evals"] for p in points)),
        "cpu_seconds": float(sum(p["seconds"] for p in points)),
    }
    return {
        "quality": quality,
        "check4_low_k": check4,
        "em_like_roots": em_like,
        "by_harmonic": {n: by_harmonic[n] for n in sorted(by_harmonic, key=int)},
        "branches": branches,
    }


def compare_with_published(
    case: str,
    summary: dict,
    re_box: tuple[float, float] | None = None,
    om_alpha_over_omp: float | None = None,
    published_path: Path = PUBLISHED,
) -> list[dict]:
    """For each published Stage 2A full-EM mode: the matching branch and anything stronger nearby.

    A published mode whose frequency lies outside the Re(omega) band of this inventory (``re_box``,
    default ``RE_BOX``) is listed with ``outside_band: true`` and not compared: the inventory cannot
    hold it, and an empty match there is not a miss.  The frequency is the published EM root's, else
    its electrostatic one, else ``n * Om_alpha`` (needs ``om_alpha_over_omp``).
    """
    w_lo, w_hi = re_box if re_box is not None else RE_BOX
    try:
        pub = json.loads(Path(published_path).read_text(encoding="utf-8"))["cases"].get(case, [])
    except (OSError, ValueError, KeyError, AttributeError):
        return []
    out = []
    for row in pub:
        n = row["harmonic_n"]
        w_pub = None
        for key in ("em", f"es_n{n}"):
            if isinstance(row.get(key), dict) and "omega_re_over_Omp" in row[key]:
                w_pub = float(row[key]["omega_re_over_Omp"])
                break
        if w_pub is None and om_alpha_over_omp is not None:
            w_pub = n * om_alpha_over_omp
        if w_pub is not None and not (w_lo <= w_pub <= w_hi):
            out.append({"harmonic_n": n, "published_em": row.get("em"), "outside_band": True,
                        "published_omega_re_over_Omp": w_pub})
            continue
        mine = summary["by_harmonic"].get(str(n), [])
        rec: dict = {"harmonic_n": n, "published_em": row.get("em"), "n_branches_in_harmonic": len(mine)}
        if mine:
            best = mine[0]
            rec["strongest_branch"] = best
            if row.get("em"):
                em = row["em"]
                near = min(mine, key=lambda b: abs(b["k_perp_rho_p"] - em["k_perp_rho_p"]))
                rec["matching_branch"] = near
                rec["match_dk"] = near["k_perp_rho_p"] - em["k_perp_rho_p"]
                rec["match_gamma_ratio"] = near["gamma_over_Omp"] / em["gamma_over_Omp"]
                rec["published_is_strongest"] = bool(near is best)
                rec["strongest_over_published_gamma"] = best["gamma_over_Omp"] / em["gamma_over_Omp"]
        out.append(rec)
    return out


class Paused(Exception):
    """A pause was requested; everything finished so far is in the checkpoint."""


def _init_worker(
    level: str | None,
    control_path: str | None = None,
    alpha_fraction: dict | None = None,
    re_box: tuple[float, float] | None = None,
) -> None:
    if alpha_fraction:
        ALPHA_FRACTION.update(alpha_fraction)
    if re_box is not None:
        RE_BOX[:] = [float(re_box[0]), float(re_box[1])]
    target = level
    if control_path:
        try:
            ctrl = read_json_atomic(control_path, default=None)
        except (OSError, ValueError, RuntimeError):       # monitoring must never stop a worker
            ctrl = None
        if isinstance(ctrl, dict) and ctrl.get("priority") in ("idle", "below_normal", "normal"):
            target = str(ctrl["priority"])
    if target:
        set_priority(target)


def _task_with_priority(args: tuple, level: str | None) -> dict:
    if level and priority_class() != level:
        set_priority(level)
    return _task(args)


def _key(case: str, kind: str, k_rho: float) -> str:
    return f"{case}|{kind}|{k_rho:.4f}"


def _load_published_inventory_cases(published_path: Path = PUBLISHED_INVENTORY) -> dict | None:
    """Fail-safe reader for ``findings/stage3a_root_inventory.json`` cases map."""
    try:
        raw = json.loads(published_path.read_text(encoding="utf-8"))
        cases_map = raw.get("cases") if isinstance(raw, dict) else None
        return cases_map if isinstance(cases_map, dict) and cases_map else None
    except Exception:
        return None


def _published_inventory_box(published_path: Path = PUBLISHED_INVENTORY) -> tuple[float, float] | None:
    """``metadata.box_re_over_Omp`` of the published inventory, or ``None``."""
    try:
        box = json.loads(Path(published_path).read_text(encoding="utf-8"))["metadata"]["box_re_over_Omp"]
        lo, hi = float(box[0]), float(box[1])
        return (lo, hi) if hi > lo else None
    except Exception:
        return None


def _seed_k_weights_from_published(
    pub_cases: dict | None,
    preferred_cases: list[str],
    ks: list[float],
) -> dict[float, float] | None:
    """Seed per-k weights from a published inventory case (exact or nearest ``k_perp_rho_p``)."""
    if not pub_cases or not ks:
        return None

    def _extract_pairs(entry: object) -> list[tuple[float, float]]:
        if not isinstance(entry, dict):
            return []
        pts = entry.get("points")
        if not isinstance(pts, list):
            return []
        by_k: dict[float, float] = {}
        for pt in pts:
            if not isinstance(pt, dict):
                continue
            try:
                kv = float(pt["k_perp_rho_p"])
                sec = float(pt["seconds"])
            except (KeyError, TypeError, ValueError):
                continue
            if math.isfinite(kv) and math.isfinite(sec) and sec > 0.0:
                by_k[kv] = sec
        return sorted(by_k.items())

    pairs: list[tuple[float, float]] = []
    for cname in preferred_cases:
        if cname in pub_cases:
            pairs = _extract_pairs(pub_cases[cname])
            if pairs:
                break
    if not pairs:
        for entry in pub_cases.values():
            pairs = _extract_pairs(entry)
            if pairs:
                break
    if not pairs:
        return None

    pub_ks = [p[0] for p in pairs]
    pub_secs = [p[1] for p in pairs]
    exact_map = {round(kp, 4): sc for kp, sc in pairs}
    out: dict[float, float] = {}
    for k in ks:
        rk = round(float(k), 4)
        if rk in exact_map:
            out[k] = exact_map[rk]
            continue
        pos = bisect_left(pub_ks, k)
        if pos == 0:
            out[k] = pub_secs[0]
        elif pos >= len(pub_ks):
            out[k] = pub_secs[-1]
        else:
            lo_k, hi_k = pub_ks[pos - 1], pub_ks[pos]
            out[k] = pub_secs[pos - 1] if abs(k - lo_k) <= abs(hi_k - k) else pub_secs[pos]
    return out


def _ckpt_reference_k_weights(
    ckpt: JsonlCheckpoint,
    cases: list[str],
    ks: list[float],
    conv_ks: list[float],
) -> tuple[dict[float, float] | None, dict[float, float] | None]:
    """Use recorded per-k seconds from any already-complete case in ``ckpt`` as ETA weights."""
    search_cases = list(dict.fromkeys([*cases, *CASES]))
    ref_main: dict[float, float] | None = None
    for c in search_cases:
        recs = [ckpt.get(_key(c, "main", k)) for k in ks]
        if recs and all(isinstance(r, dict) and float(r.get("seconds", 0.0)) > 0.0 for r in recs):
            ref_main = {k: float(r["seconds"]) for k, r in zip(ks, recs)}
            break

    ref_conv: dict[float, float] | None = None
    if conv_ks:
        for c in search_cases:
            recs = [ckpt.get(_key(c, "conv", k)) for k in conv_ks]
            if recs and all(isinstance(r, dict) and float(r.get("seconds", 0.0)) > 0.0 for r in recs):
                ref_conv = {k: float(r["seconds"]) for k, r in zip(conv_ks, recs)}
                break
    return ref_main, ref_conv


def _reference_k_weights(
    ckpt: JsonlCheckpoint,
    cases: list[str],
    ks: list[float],
    conv_ks: list[float],
    *,
    published_path: Path = PUBLISHED_INVENTORY,
) -> tuple[dict[float, float] | None, dict[float, float] | None, str]:
    """Return ``(ref_main, ref_conv, quality)`` from ``ckpt`` or seeded from the published inventory."""
    ref_main, ref_conv = _ckpt_reference_k_weights(ckpt, cases, ks, conv_ks)
    if ref_main is not None:
        return ref_main, ref_conv, "measured"
    pub_cases = _load_published_inventory_cases(published_path)
    seeded = _seed_k_weights_from_published(pub_cases, list(cases), ks)
    if seeded is not None:
        return seeded, ref_conv, "prior"
    return None, ref_conv, "none"


def _build_phases(
    ckpt: JsonlCheckpoint,
    cases: list[str],
    ks: list[float],
    conv_stride: int,
    *,
    published_path: Path = PUBLISHED_INVENTORY,
    re_box: tuple[float, float] | None = None,
) -> list[Phase]:
    """``re_box``: the band of this run.  The cost of a point grows with the length of the box, so
    seconds seeded from a published inventory with another band are scaled by the ratio of widths."""
    conv_ks = ks[::conv_stride] if conv_stride > 0 else []
    ckpt_main, ckpt_conv = _ckpt_reference_k_weights(ckpt, cases, ks, conv_ks)
    pub_cases = None if ckpt_main is not None else _load_published_inventory_cases(published_path)
    scale = 1.0
    if pub_cases is not None and re_box is not None:
        pub_box = _published_inventory_box(published_path)
        if pub_box is not None and tuple(pub_box) != tuple(re_box):
            scale = (re_box[1] - re_box[0]) / (pub_box[1] - pub_box[0])
    phases: list[Phase] = []
    for case in cases:
        main_keys = [_key(case, "main", k) for k in ks]
        if ckpt_main is not None:
            case_main = ckpt_main
            main_q = "measured"
        else:
            case_main = _seed_k_weights_from_published(pub_cases, [case], ks)
            if case_main is not None and scale != 1.0:
                case_main = {k: scale * v for k, v in case_main.items()}
            main_q = "prior" if case_main is not None else "none"
        main_w = [case_main[k] for k in ks] if case_main is not None else None
        phases.append(Phase(name=f"{case} main", keys=main_keys, weights=main_w, weights_quality=main_q))
        if conv_ks:
            conv_keys = [_key(case, "conv", k) for k in conv_ks]
            if ckpt_conv is not None:
                conv_w = [ckpt_conv[k] for k in conv_ks]
                conv_q = "measured"
            elif case_main is not None:
                conv_w = [4.0 * case_main[k] for k in conv_ks]
                conv_q = main_q
            else:
                conv_w = [4.0 for _ in conv_ks]
                conv_q = "none"
            phases.append(Phase(name=f"{case} convergence", keys=conv_keys, weights=conv_w, weights_quality=conv_q))
    return phases


def _refresh_phase_weights(
    rep: RunReporter,
    ckpt: JsonlCheckpoint,
    cases: list[str],
    ks: list[float],
    conv_stride: int,
) -> None:
    conv_ks = ks[::conv_stride] if conv_stride > 0 else []
    ref_main, ref_conv = _ckpt_reference_k_weights(ckpt, cases, ks, conv_ks)
    if ref_main is None and ref_conv is None:
        return
    for case in cases:
        if ref_main is not None:
            rep.update_weights(f"{case} main", [ref_main[k] for k in ks], weights_quality="measured")
        if conv_ks:
            if ref_conv is not None:
                rep.update_weights(f"{case} convergence", [ref_conv[k] for k in conv_ks], weights_quality="measured")
            elif ref_main is not None:
                rep.update_weights(f"{case} convergence", [4.0 * ref_main[k] for k in conv_ks], weights_quality="measured")


def _build_growth_view(ckpt: JsonlCheckpoint, cases: list[str]) -> dict:
    """Build schema-1 scatter view ``growth`` from finished main checkpoint records."""
    best_by_case: dict[str, dict[int, float]] = {}
    for key, rec in ckpt.records.items():
        if not isinstance(key, str) or not isinstance(rec, dict):
            continue
        parts = key.split("|")
        if len(parts) != 3 or parts[1] != "main":
            continue
        cname = parts[0]
        cmap = best_by_case.setdefault(cname, {})
        for rt in rec.get("roots", ()):
            if not isinstance(rt, dict):
                continue
            try:
                n = int(rt["harmonic_n"])
                g = float(rt["gamma_over_Omp"])
            except (KeyError, TypeError, ValueError):
                continue
            if n >= 1 and math.isfinite(g):
                prev = cmap.get(n)
                if prev is None or g > prev:
                    cmap[n] = g

    case_order = list(cases)
    for cname in best_by_case:
        if cname not in case_order:
            case_order.append(cname)

    series: list[dict] = []
    all_ns = [n for cmap in best_by_case.values() for n in cmap]
    x_line = [min([1, *all_ns]), max([13, *all_ns])]
    for cname in case_order:
        cmap = best_by_case.get(cname)
        if not cmap:
            continue
        ns = sorted(cmap.keys())
        series.append({"name": cname, "x": ns, "y": [cmap[n] for n in ns], "dash": False})

    series.append({"name": "Gate G6a target (1e-3)", "x": x_line, "y": [1e-3, 1e-3], "dash": True})

    return {
        "schema": 1,
        "kind": "scatter",
        "title": "Strongest growth found so far, by harmonic",
        "note": "Dashed line: the growth rate Gate G6a asks for",
        "x": {"label": "Alpha cyclotron harmonic n", "log": False},
        "y": {"label": "Largest \u03b3 / \u03a9_p", "log": False},
        "series": series,
    }


def _publish_growth_view(
    reporter: RunReporter,
    ckpt: JsonlCheckpoint,
    cases: list[str],
    state: dict | None = None,
) -> None:
    """Fail-safe publisher for the root-inventory ``growth`` view."""
    try:
        n_main = sum(
            1
            for key in ckpt.records
            if isinstance(key, str) and len(key.split("|")) == 3 and key.split("|")[1] == "main"
        )
        if n_main == 0:
            return
        if state is not None and state.get("n_main") == n_main:
            return
        reporter.publish_view("growth", _build_growth_view(ckpt, cases))
        if state is not None:
            state["n_main"] = n_main
    except Exception as exc:
        reporter._note_view_failure(exc)


def run_units(
    pool,
    ckpt: JsonlCheckpoint,
    pause: PauseRequest,
    tasks: dict[str, tuple],
    label: str,
    reporter: RunReporter | None = None,
    runtime_ctrl: dict | None = None,
    on_batch_done=None,
) -> None:
    """Run every task that is not in the checkpoint yet and record each result the moment it is done."""
    todo = {key: a for key, a in tasks.items() if key not in ckpt}
    n_have = len(tasks) - len(todo)
    if n_have:
        print(f"[{label}] {n_have}/{len(tasks)} units already in the checkpoint", flush=True)
    if not todo:
        return
    t0 = time.perf_counter()
    queue = iter(todo.items())
    pool_max = getattr(pool, "_max_workers", 2)
    if runtime_ctrl is None:
        runtime_ctrl = {"slots": pool_max, "priority": priority_class(), "pool_max": pool_max}
    pending: dict = {}
    n_done = n_have
    exhausted = False

    def _poll_control() -> tuple[bool, str | None]:
        flag = pause.which()
        ctrl_pause = False
        if reporter is not None:
            ctrl = reporter.control()
            if ctrl.priority and ctrl.priority != runtime_ctrl["priority"]:
                set_priority(ctrl.priority)
                runtime_ctrl["priority"] = ctrl.priority
                print(f"[{label}] priority changed to {ctrl.priority}", flush=True)
            if ctrl.workers is not None:
                new_slots = max(1, min(int(runtime_ctrl["pool_max"]), int(ctrl.workers)))
                if new_slots != runtime_ctrl["slots"]:
                    runtime_ctrl["slots"] = new_slots
                    reporter.set_workers(new_slots)
                    print(f"[{label}] active workers changed to {new_slots}", flush=True)
            ctrl_pause = ctrl.pause
        reason = str(flag) if flag is not None else ("control.json" if ctrl_pause else None)
        return (flag is not None or ctrl_pause), reason

    while True:
        want_pause, pause_reason = _poll_control()
        n_slots = int(runtime_ctrl["slots"])
        while not exhausted and len(pending) < n_slots and not want_pause:
            try:
                key, a = next(queue)
            except StopIteration:
                exhausted = True
                break
            if reporter is not None:
                reporter.unit_started(label, key)
            pending[pool.submit(_task_with_priority, a, runtime_ctrl["priority"])] = key
        if not pending:
            if exhausted:
                return
            raise Paused(f"{label}: paused with {n_done}/{len(tasks)} units saved")
        finished, _ = wait(list(pending), timeout=2.0, return_when=FIRST_COMPLETED)
        for fut in finished:
            key = pending.pop(fut)
            res = fut.result()
            ckpt.append(key, res)
            if reporter is not None:
                reporter.unit_done(label, key, seconds=res.get("seconds"))
            n_done += 1
            if n_done % 20 == 0 or n_done == len(tasks):
                print(f"[{label}] {n_done}/{len(tasks)} units, {time.perf_counter() - t0:.0f} s this session", flush=True)
                if on_batch_done is not None:
                    on_batch_done(n_done, len(tasks))
        want_pause, pause_reason = _poll_control()
        if want_pause and pending and not exhausted:
            print(f"[{label}] pause requested ({pause_reason}): finishing {len(pending)} unit(s) in flight ...", flush=True)
            if reporter is not None:
                reporter.set_state(
                    "pausing",
                    activity=f"Pausing {label}: finishing {len(pending)} unit(s) in flight...",
                )
            for fut in as_completed(list(pending)):
                key = pending.pop(fut)
                res = fut.result()
                ckpt.append(key, res)
                if reporter is not None:
                    reporter.unit_done(label, key, seconds=res.get("seconds"))
                n_done += 1
            raise Paused(f"{label}: paused with {n_done}/{len(tasks)} units saved")


def convergence_check(case: str, points: list[dict], ckpt: JsonlCheckpoint) -> dict:
    """Compare each re-run with a four times finer contour (checkpoint kind ``conv``) with its point."""
    rows = []
    for coarse in points:
        fine = ckpt.get(_key(case, "conv", coarse["k_perp_rho_p"]))
        if fine is None:
            continue
        wc = [complex(r["omega_re_over_Omp"], r["gamma_over_Omp"]) for r in coarse["roots"]]
        wf = [complex(r["omega_re_over_Omp"], r["gamma_over_Omp"]) for r in fine["roots"]]
        wc.sort(key=lambda z: (z.real, z.imag))
        wf.sort(key=lambda z: (z.real, z.imag))
        same = len(wc) == len(wf) and coarse["n_winding"] == fine["n_winding"]
        dmax = max((abs(a - b) for a, b in zip(wc, wf)), default=0.0) if same else None
        rows.append(
            {
                "k_perp_rho_p": coarse["k_perp_rho_p"],
                "n_winding": [coarse["n_winding"], fine["n_winding"]],
                "n_found": [coarse["n_found"], fine["n_found"]],
                "complete": [coarse["complete"], fine["complete"]],
                "same_inventory": bool(same),
                "max_root_shift_over_Omp": dmax,
            }
        )
    return {
        "n_checked": len(rows),
        "n_same_inventory": sum(r["same_inventory"] for r in rows),
        "max_root_shift_over_Omp": max((r["max_root_shift_over_Omp"] or 0.0 for r in rows), default=0.0),
        "rows": rows,
    }


def import_previous_output(path: Path, ckpt: JsonlCheckpoint, header: dict) -> dict[str, dict]:
    """Seed the checkpoint from an output file of the same run parameters (written before
    checkpointing existed, or by an earlier session).  Returns the stored convergence checks,
    which hold comparison rows only and are reused as they are."""
    if not path.exists():
        return {}
    prev = json.loads(path.read_text(encoding="utf-8"))
    md = prev.get("metadata", {})
    same = (
        md.get("k_par_m") == header["k_par_m"]
        and md.get("gamma_lo_over_Omp") == header["gamma_lo_over_Omp"]
        and md.get("h_bottom_over_gamma_lo") == header["h_bottom_over_gamma_lo"]
        and md.get("box_re_over_Omp") == header["box_re_over_Omp"]
    )
    if not same:
        return {}
    conv: dict[str, dict] = {}
    n_new = 0
    for case, summary in prev.get("cases", {}).items():
        for pt in summary.get("points", []):
            key = _key(case, "main", pt["k_perp_rho_p"])
            if key not in ckpt:
                ckpt.append(key, pt)
                n_new += 1
        if "convergence_check" in summary:
            conv[case] = summary["convergence_check"]
    if n_new:
        print(f"imported {n_new} finished points from {path.name} into the checkpoint", flush=True)
    return conv


def save(out: dict, path: Path, t0: float) -> None:
    out["metadata"]["wall_seconds_last_session"] = time.perf_counter() - t0
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    os.replace(tmp, path)                       # never leave a half-written results file behind


def print_case(case: str, summary: dict) -> None:
    q = summary["quality"]
    print(
        f"\n=== {case}: {q['n_complete']}/{q['n_k_points']} k-points complete, {q['n_roots_total']} roots, "
        f"{len(summary['branches'])} branches, max gamma {q['max_gamma_over_Omp']:.3e} Om_p ==="
    )
    if "convergence_check" in summary:
        cc = summary["convergence_check"]
        print(
            f"    contour 4x finer on {cc['n_checked']} points: {cc['n_same_inventory']} identical inventories, "
            f"max root shift {cc['max_root_shift_over_Omp']:.1e} Om_p"
        )
    print(f"    {'n':>3} {'k*rho_p':>8} {'w/Om_p':>8} {'gamma/Om_p':>10} {'p%':>6} {'B%':>6} {'e%':>6} {'WB/WE':>7} {'Long%':>6}  k-range")
    for n, lst in summary["by_harmonic"].items():
        for b in lst:
            pct = lambda v: f"{100 * v:6.1f}" if v is not None else "   ---"
            print(
                f"    {n:>3} {b['k_perp_rho_p']:8.3f} {b['omega_re_over_Omp']:8.4f} {b['gamma_over_Omp']:10.3e} "
                f"{pct(b['f_p'])} {pct(b['f_B'])} {pct(b['f_e'])} {b['WB_over_WE']:7.2f} {100 * b['longitudinal_frac']:6.1f}  "
                f"{b['k_range'][0]:.2f}-{b['k_range'][1]:.2f}{'  (edge)' if b['peak_at_scan_edge'] else ''}"
                f"{'  (band edge)' if b.get('near_band_edge') else ''}"
            )
    c4 = summary["check4_low_k"]
    print(
        f"    low-k window (k*rho_p <= 3): {c4['n_roots']} roots, {c4['n_roots_longitudinal_below_50pct']} with Long < 50 %, "
        f"min Long {c4['min_longitudinal_frac']}, lowest k with a root {c4['lowest_k_perp_rho_p_with_a_root']}"
    )


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="+", default=list(CASES), choices=CASES)
    ap.add_argument("--workers", type=int, default=None, help="worker processes (capped; default 4 on the 4-core PC)")
    ap.add_argument("--full-throttle", action="store_true", help="normal priority, all CPUs but two: ONLY in a time window agreed with the user")
    ap.add_argument("--fresh", action="store_true", help="discard the checkpoint and start again")
    ap.add_argument("--gamma-lo", type=float, default=5e-4, help="growth-rate floor of the inventory, in Om_p")
    ap.add_argument("--h-fac", type=float, default=1.0, help="bottom-edge sample spacing in units of gamma-lo")
    ap.add_argument("--k-par", type=float, default=K_PAR)
    ap.add_argument("--k-stride", type=int, default=1, help="use every n-th k_perp of the grid (quick looks)")
    ap.add_argument("--k-min", type=float, default=0.0)
    ap.add_argument("--k-max", type=float, default=1e9)
    ap.add_argument("--k-top", type=float, default=14.0, help="extend the grid above 14 in steps of 0.2")
    ap.add_argument("--w-lo", type=float, default=W_LO, help="lower edge of the Re(omega) band, in Om_p (default %(default)s)")
    ap.add_argument("--w-hi", type=float, default=W_HI, help="upper edge of the Re(omega) band, in Om_p (default %(default)s)")
    ap.add_argument("--conv-stride", type=int, default=12, help="convergence check on every n-th point (0: off)")
    ap.add_argument("--alpha-fraction", default=None, metavar="X|source",
                    help="n_alpha/n_i for every case, or 'source' for the source-consistent densities of check S1 "
                         "(mirror cases only). Default: the 2%% of the published inventory. Changes the default --out")
    ap.add_argument("--out", type=Path, default=None)
    return ap


def main() -> int:
    args = build_parser().parse_args()
    if not 0.0 < args.w_lo < args.w_hi:
        raise SystemExit("--w-lo and --w-hi must satisfy 0 < w_lo < w_hi (in Om_p)")

    if args.out is None:
        suffix = "" if args.alpha_fraction is None else "_source_alpha" if args.alpha_fraction == "source" else f"_alpha_{args.alpha_fraction}"
        args.out = ROOT / "findings" / f"stage3a_root_inventory{suffix}.json"
    pause = PauseRequest(args.out.with_suffix(".pause"))
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()}); delete it to run")
        return 3
    level = "normal" if args.full_throttle else "idle"
    if not args.full_throttle:
        lower_priority(level)
    ALPHA_FRACTION.update(resolve_alpha_fraction(args.alpha_fraction, list(args.cases)))
    RE_BOX[:] = [args.w_lo, args.w_hi]
    re_box = (args.w_lo, args.w_hi)
    workers = gentle_worker_count(args.workers, full_throttle=args.full_throttle)
    pool_max = max(workers, gentle_worker_count(full_throttle=True))
    print(f"priority class: {priority_class()}, workers: {workers}{'  (FULL THROTTLE)' if args.full_throttle else ''}", flush=True)

    Om_p, Om_a = get_em(args.cases[0])[1], get_em(args.cases[0])[3]
    if args.k_par * C_LIGHT >= args.w_lo * Om_p:
        raise SystemExit("the frequency band crosses the light line k_par c: the electron model switches there")

    ks = [k for k in k_grid(args.k_top)[:: args.k_stride] if args.k_min <= k <= args.k_max]
    header = {
        "B0_T": B0,
        "k_par_m": args.k_par,
        "gamma_lo_over_Omp": args.gamma_lo,
        "box_re_over_Omp": [args.w_lo, args.w_hi],
        "box_im_over_Omp": [args.gamma_lo, GAMMA_HI],
        "top_box_im_over_Omp": [GAMMA_HI, GAMMA_TOP],
        "h_bottom_over_gamma_lo": args.h_fac,
        "electron_landau_mode": "cutoff_c",
    }
    if ALPHA_FRACTION:                               # absent for the default run: its checkpoint stays valid
        header["alpha_fraction_of_fuel_ions"] = dict(ALPHA_FRACTION)
    ckpt = JsonlCheckpoint(args.out.with_suffix(".checkpoint.jsonl"), header, fresh=args.fresh)
    prev_conv = {} if args.fresh else import_previous_output(args.out, ckpt, header)

    resume_argv = [sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(sys.argv[1:])]
    reporter = RunReporter(
        title="Stage 3A' root inventory" + (" (source-consistent alpha density)" if args.alpha_fraction == "source"
                                             else f" ({args.alpha_fraction} alphas)" if args.alpha_fraction else ""),
        kind="root_inventory",
        resume_argv=resume_argv,
        artifacts={"checkpoint": ckpt.path, "output": args.out},
        uses_gpu=False,
        run_key=f"root_inventory:{args.out.resolve()}",
        workers=workers,
        workers_max=pool_max,
        fresh=args.fresh,
    )
    phases = _build_phases(ckpt, list(args.cases), ks, args.conv_stride, re_box=re_box)
    reporter.plan(phases)
    conv_ks = ks[:: args.conv_stride] if args.conv_stride > 0 else []
    for case in args.cases:
        main_label = f"{case} main"
        for k in ks:
            key = _key(case, "main", k)
            if key in ckpt:
                rec = ckpt.get(key)
                reporter.unit_done(
                    main_label,
                    key,
                    seconds=rec.get("seconds") if isinstance(rec, dict) else None,
                    already=True,
                )
        if conv_ks:
            conv_label = f"{case} convergence"
            reuse = prev_conv.get(case)
            reused_ok = reuse is not None and [r["k_perp_rho_p"] for r in reuse.get("rows", [])] == conv_ks
            for k in conv_ks:
                key = _key(case, "conv", k)
                if key in ckpt:
                    rec = ckpt.get(key)
                    reporter.unit_done(
                        conv_label,
                        key,
                        seconds=rec.get("seconds") if isinstance(rec, dict) else None,
                        already=True,
                    )
                elif reused_ok:
                    reporter.unit_done(conv_label, key, already=True)
    reporter.flush()
    growth_view_state: dict = {"n_main": -1}
    _publish_growth_view(reporter, ckpt, list(args.cases), growth_view_state)

    runtime_ctrl = {"slots": workers, "priority": level, "pool_max": pool_max}
    init_ctrl = reporter.control()
    if init_ctrl.priority and init_ctrl.priority != runtime_ctrl["priority"]:
        set_priority(init_ctrl.priority)
        runtime_ctrl["priority"] = init_ctrl.priority
    if init_ctrl.workers is not None:
        runtime_ctrl["slots"] = max(1, min(pool_max, int(init_ctrl.workers)))
        reporter.set_workers(runtime_ctrl["slots"])

    t0 = time.perf_counter()
    out: dict = {
        "metadata": {
            "description": "Complete inventory of unstable full-EM roots (argument principle), Stage 3A' prep checks 4 and 5",
            **header,
            "k_perp_rho_p_grid": ks,
            "Om_alpha_over_Om_p": Om_a / Om_p,
            "checkpoint": args.out.with_suffix(".checkpoint.jsonl").name,
        },
        "cases": {},
    }
    try:
        with ProcessPoolExecutor(
            max_workers=pool_max,
            initializer=_init_worker,
            initargs=(runtime_ctrl["priority"], str(reporter.control_path), dict(ALPHA_FRACTION), re_box),
        ) as pool:
            for case in args.cases:
                run_units(
                    pool, ckpt, pause,
                    {_key(case, "main", k): (case, k, args.k_par, args.gamma_lo, args.h_fac, True) for k in ks},
                    f"{case} main",
                    reporter=reporter,
                    runtime_ctrl=runtime_ctrl,
                    on_batch_done=lambda _done, _tot: _publish_growth_view(
                        reporter, ckpt, list(args.cases), growth_view_state
                    ),
                )
                _publish_growth_view(reporter, ckpt, list(args.cases), growth_view_state)
                _refresh_phase_weights(reporter, ckpt, list(args.cases), ks, args.conv_stride)
                points = [ckpt.get(_key(case, "main", k)) for k in ks]
                reuse = prev_conv.get(case) if args.conv_stride > 0 else None
                wanted = [p["k_perp_rho_p"] for p in points[:: args.conv_stride]] if args.conv_stride > 0 else []
                if reuse is not None and [r["k_perp_rho_p"] for r in reuse["rows"]] == wanted:
                    conv = dict(reuse, reused_from_previous_output=True)
                elif args.conv_stride > 0:
                    run_units(
                        pool, ckpt, pause,
                        {
                            _key(case, "conv", p["k_perp_rho_p"]): (
                                case, p["k_perp_rho_p"], args.k_par, args.gamma_lo, 0.25 * p["h_bottom_over_gamma_lo"], False
                            )
                            for p in points[:: args.conv_stride]
                        },
                        f"{case} convergence",
                        reporter=reporter,
                        runtime_ctrl=runtime_ctrl,
                    )
                    _refresh_phase_weights(reporter, ckpt, list(args.cases), ks, args.conv_stride)
                    conv = convergence_check(case, points[:: args.conv_stride], ckpt)
                else:
                    conv = None
                reporter.set_activity(f"Summarising {case} branches and peaks...")
                summary = summarise_case(case, points, args.k_par, args.gamma_lo, re_box=re_box)
                summary["published_comparison"] = compare_with_published(case, summary, re_box=re_box, om_alpha_over_omp=Om_a / Om_p)
                if conv is not None:
                    summary["convergence_check"] = conv
                summary["points"] = points
                out["cases"][case] = summary
                print_case(case, summary)
                save(out, args.out, t0)
    except Paused as stop:
        _publish_growth_view(reporter, ckpt, list(args.cases), growth_view_state)
        reporter.close(state="paused", message=str(stop))
        print(f"\nPAUSED. {stop}. Everything finished is in {ckpt.path.name}; run the same command again to continue.")
        return 3
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise

    save(out, args.out, t0)
    _publish_growth_view(reporter, ckpt, list(args.cases), growth_view_state)
    reporter.close(state="finished", message=f"Saved {args.out.name}")
    print(f"\nSaved {args.out} ({args.out.stat().st_size / 1e6:.2f} MB), {time.perf_counter() - t0:.0f} s this session")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
