"""T-145: the saturation law of the flute drift mode by simulation (local 2D delta-f box, opentrap.lhd_box2d).

Stages (notes/t145_prediction.md), chosen with --stage (one or several, comma-separated; in this order):
  kernel      disp_lhd references (CPU only, its own launcher job with --slot cpu): peak growth, frequency and
              wavenumber at every point (em=False, magnetised ions without the ion grad-B drift; unmagnetised
              ions at P1 and P2; em=True at the production points).  Every scan point is checkpointed.
  p4diag     the stable point P4 (d = 0.03, beta 0, sigma 2): noise growth of the delta-f weights against the
              number of markers per cell (N = 32 against 4N = 128, the 4N run for 2000/Omega_i); optional
              variants (dt/2, no shape correction, d = 0) only with --only.  The chair's P4 criterion: rate
              scales as 1/N within 30 %, the k_y = 0 bin grows like the others within 20 %, and at the
              production marker count the noise growth is below 0.003 Omega_i.
  accept      P1 to P3: one mode (the kernel's peak) in a 4-wavelength box, linear (unperturbed orbits) and
              full code at small amplitude; growth within 10 % (or 0.005 Omega_i) and frequency within 5 % of
              the kernel (em=False, magnetised ions without the ion grad-B drift).
  checks      time step halved (P3 linear), CPU against GPU on a short run.
  drake       Drake, Guzdar & Huba 1983: d = 0.40, beta = 0, cold electrons (tau = 0.1, sigma = 10: a choice).
  prod        beta 0.3 (sigma 0.645), tau 1: d = 0.3, 0.2, 0.13, 0.1, then 0.07, 0.05; d = 0.1 at beta 0.1
              and 0.5; the 20-wavelength box at d = 0.3; markers doubled at d = 0.1.
A box stage refuses to start (exit 6, message naming the missing keys) if a kernel reference it needs is not on
file.  If an acceptance unit fails, drake and prod are not run.  The kernel stage writes
findings/t145_lhd_box.kernel.jsonl and box stages write findings/t145_lhd_box.checkpoint.jsonl; each only reads
the other's file, so one CPU kernel job and one GPU box job may run side by side.  The findings JSON is compiled
from both files as they stand on disk.  The production run at d = 0.3 uses P2's reference (same parameters).

Run Console via RunReporter, one checkpoint line per unit (a restart skips finished units), PAUSE honoured
between units, between kernel scan points and at least every 20 s inside a box (the box state is saved and
resumed).  Start only through the launcher (AGENTS.md rule W), for example
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-145 kernel refs" --expect-seconds 1200
      --self-reporting --detach -- scripts/t145_lhd_box.py --stage kernel --only K|P3|es|mag > out.txt 2>&1
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name "T-145 accept+checks" --expect-seconds 900
      --self-reporting --detach -- scripts/t145_lhd_box.py --stage accept,checks > out.txt 2>&1
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

M_D = 3670.48
VERSION = 2
STAGES = ("kernel", "p4diag", "accept", "checks", "drake", "prod", "accept2", "prod2", "ix", "ixprod")

# name: (d, tau, beta, sigma)
POINTS = {
    "P1": (0.6, 1.0, 0.0, 2.0),
    "P2": (0.3, 1.0, 0.3, 0.645),
    "P3": (0.101, 1.0, 0.3, 0.645),
    "P4": (0.03, 1.0, 0.0, 2.0),
    "DGH": (0.40, 0.1, 0.0, 10.0),
    "d0.22": (0.22, 1.0, 0.3, 0.645),        # stage-2 acceptance A4 to A6 (T-144 cell, sigma 0.645 here)
    "d0.3b0.15": (0.3, 1.0, 0.15, 0.3225),   # stage-2 diagnostic: A3 with the grad-B parameter d kappa_b halved
    "d0.3b0.075": (0.3, 1.0, 0.075, 0.16125),  # stage-2 diagnostic: d kappa_b a quarter
    "d0.3": (0.3, 1.0, 0.3, 0.645),
    "d0.2": (0.2, 1.0, 0.3, 0.645),
    "d0.13": (0.13, 1.0, 0.3, 0.645),
    "d0.1": (0.1, 1.0, 0.3, 0.645),
    "d0.07": (0.07, 1.0, 0.3, 0.645),
    "d0.05": (0.05, 1.0, 0.3, 0.645),
    "d0.1b0.1": (0.1, 1.0, 0.1, 0.215),
    "d0.1b0.5": (0.1, 1.0, 0.5, 1.075),
    # T-153: the three INTEREX fills (Fahrbach et al. 1981; scripts/t151_interex_points.py), eta passed per unit
    "IX3": (0.729, 0.194, 0.04, 16.5),
    "IX5": (0.358, 0.139, 0.09, 40.0),
    "IX8": (0.243, 0.156, 0.18, 100.0),
}
PROD = ["d0.3", "d0.2", "d0.13", "d0.1", "d0.07", "d0.05", "d0.1b0.1", "d0.1b0.5"]
DOUBLE_PPC = ("d0.07", "d0.05")           # production points run at 2 x --ppc markers per cell per species
NOT_IN_STAGE1 = ("d0.07", "d0.05", "d0.1b0.1", "d0.1b0.5")   # chair 2026-12-10: electromagnetic stage first
REF_ALIAS = {"d0.3": "P2"}                # same (d, tau, beta, sigma): the production run uses P2's kernel reference
OLD_WEIGHT = "|w1028785"                  # suffix of stage-2 rows run with the (1 - eps xi) ion drive factor (superseded)


class Paused(Exception):
    pass


# ------------------------------------------------------------------------------------------------
# kernel references
# ------------------------------------------------------------------------------------------------

def _layer(name, em, ions, ion_grad_b=False):
    from opentrap import disp_lhd as L
    d, tau, beta, sigma = POINTS[name]
    return L.LayerParams(drift=d, tau=tau, beta_i=beta / (1.0 + tau), sigma=sigma, mass_ratio=M_D, em=em,
                         grad_b=True, ions=ions, ion_grad_b=bool(ion_grad_b))


def _kernel_at(p, kre):
    """(gamma, omega_r kernel frame, k V_E), all in Omega_i, at k rho_e = kre."""
    from opentrap import disp_lhd as L
    sq = math.sqrt(p.mass_ratio)
    b = kre * math.sqrt(2.0)
    om = L.fastest_root(p, b)[0]
    kve = p.k_ve(b) * sq
    if om is None:
        return None, None, kve
    return om.imag * sq, om.real * sq, kve


def kernel_unit(spec, should_stop, point_cache):
    """Peak of the fastest growing root over k rho_e (coarse 0.05 grid, refined to 0.0125), or a scan showing
    no root.  spec = (name, em, ions[, ion_grad_b]).  ``point_cache(kre, fn)`` returns the checkpointed evaluation at kre or
    computes it with fn() and checkpoints it, so a pause loses at most one scan point."""
    name, em, ions, *rest = spec
    igb = bool(rest[0]) if rest else False
    p = _layer(name, em, ions, igb)
    t0 = time.perf_counter()
    rho_e = math.sqrt(p.tau / p.mass_ratio)
    curve = []

    def ev(kre):
        if should_stop():
            raise Paused()
        g, wr, kve = point_cache(round(kre, 5), lambda: _kernel_at(p, kre))
        curve.append([round(kre, 5), g, wr, kve])
        return g if g is not None else -1.0

    out = {"name": name, "em": em, "ions": ions, "ion_grad_b": igb}
    lo, hi = (0.1, 1.6) if p.tau >= 0.5 else (0.05, 0.8)
    grid = [lo + 0.05 * i for i in range(int(round((hi - lo) / 0.05)) + 1)]
    gs = [ev(k) for k in grid]
    i = max(range(len(gs)), key=lambda j: gs[j])
    if gs[i] <= 0.0:
        out.update({"stable": True, "kre_peak": None, "gamma_peak": None})
    else:
        best_k, best_g = grid[i], gs[i]
        for kk in [grid[i] + 0.0125 * j for j in range(-3, 4) if j != 0]:
            if kk <= 0:
                continue
            g = ev(kk)
            if g > best_g:
                best_k, best_g = kk, g
        g, wr, kve = point_cache(round(best_k, 5), lambda: _kernel_at(p, best_k))
        out.update({"stable": False, "kre_peak": best_k, "krhoi_peak": best_k / rho_e, "gamma_peak": g,
                    "wr_kernel_peak": wr, "kve_peak": kve, "wr_exb_peak": wr - kve,
                    "gamma_over_k2": g / (best_k / rho_e) ** 2})
    out["curve"] = sorted(curve)
    out["seconds"] = time.perf_counter() - t0
    return out


# ------------------------------------------------------------------------------------------------
# units
# ------------------------------------------------------------------------------------------------

def all_units(ppc):
    """Ordered list of (key, stage, spec).  Kernel units have kind 'kernel'."""
    u = []

    def K(name, em="es", ions="mag", grad_b=False):
        sp = (name, em == "em", "magnetised" if ions == "mag" else "unmagnetised")
        if grad_b:                          # with the ion grad-B drift (disp_lhd ion_grad_b=True)
            return (f"K|{name}|{em}|{ions}|gradB", "kernel", {"kind": "kernel", "spec": sp + (True,)})
        return (f"K|{name}|{em}|{ions}", "kernel", {"kind": "kernel", "spec": sp})
    # kernel references (CPU only; their own stage and launcher job), in the order the box stages need them
    for name in ("P4", "P1", "P2", "P3"):
        u.append(K(name))
    for name in ("P1", "P2"):
        u.append(K(name, ions="unm"))
    u.append(K("DGH"))
    for name in PROD:                       # in the order the production runs need them
        if name not in REF_ALIAS:
            u.append(K(name))
    for name in PROD:
        u.append(K(name, em="em"))
    # chair's check 3 (2026-12-10): the same scans with the ion grad-B drift, electrostatic and electromagnetic
    for name in ("d0.3", "d0.2", "d0.13", "d0.1"):
        u.append(K(name, em="es", grad_b=True))
        u.append(K(name, em="em", grad_b=True))
    # p4diag
    u.append(("D|P4|N32", "p4diag", {"kind": "noise", "point": "P4", "ppc": 32, "T": 600.0}))
    u.append(("D|P4|N128", "p4diag", {"kind": "noise", "point": "P4", "ppc": 128, "T": 2000.0}))
    u.append(("D|P4|N32|dt/2", "p4diag", {"kind": "noise", "point": "P4", "ppc": 32, "T": 600.0, "dt_lh": 0.1,
                                          "optional": True}))
    u.append(("D|P4|N32|noshape", "p4diag", {"kind": "noise", "point": "P4", "ppc": 32, "T": 600.0,
                                             "shape_correction": False, "optional": True}))
    u.append(("D|P4|N32|d0", "p4diag", {"kind": "noise", "point": "P4", "ppc": 32, "T": 600.0, "d": 0.0,
                                        "optional": True}))
    # accept
    for name in ("P1", "P2", "P3"):
        u.append((f"A|{name}|lin", "accept", {"kind": "acc", "point": name, "linear": True}))
        u.append((f"A|{name}|full", "accept", {"kind": "acc", "point": name, "linear": False}))
    # checks
    u.append(("C|P3|lin|dt/2", "checks", {"kind": "acc", "point": "P3", "linear": True, "dt_lh": 0.1}))
    u.append(("C|cpu-gpu", "checks", {"kind": "cpu_gpu", "point": "P1"}))
    # drake
    u.append(("N|DGH", "drake", {"kind": "nl", "point": "DGH", "n_wave": 10, "ppc": ppc}))
    # production (chair, 2026-12-10: the long, slow-growth points d = 0.07 and 0.05 run at twice the marker count
    # from the start, because P4 noise alone would take <w_i^2> to 0.1 near t = 4500 at 128 per cell)
    # chair, 2026-12-10 16:05: d 0.07, 0.05 and the beta 0.1 / 0.5 points are not run in stage 1 (electrostatic):
    # optional, so only an explicit --only starts them
    for name in PROD:
        p = 2 * ppc if name in DOUBLE_PPC else ppc
        u.append((f"S|{name}", "prod", {"kind": "nl", "point": name, "n_wave": 10, "ppc": p,
                                        "optional": name in NOT_IN_STAGE1}))
    u.append(("S|d0.3|L2x", "prod", {"kind": "nl", "point": "d0.3", "n_wave": 20, "ppc": ppc, "optional": True}))
    u.append(("S|d0.1|2x", "prod", {"kind": "nl", "point": "d0.1", "n_wave": 10, "ppc": 2 * ppc, "optional": True}))
    # chair's checks (2026-12-10 16:05), each identical to S|d0.2 or S|d0.13 except as named:
    #   noZF  the k_y = 0 part of phi removed in every field solve (flows removed)
    #   L20   20 wavelengths each way at the same cell size (grid 2 x 72 = 144, 128 per cell)
    #   mode  S|d0.2 to t = 80 only: growth of the single (k_x = 0, m_y = 10) mode against the band fit
    #   long  run to twice the length: 2 x (t_peak + 26/gamma)
    u.append(("S|d0.2|noZF", "prod", {"kind": "nl", "point": "d0.2", "n_wave": 10, "ppc": ppc, "zero_ky0": True,
                                      "optional": True}))
    u.append(("S|d0.2|L20", "prod", {"kind": "nl", "point": "d0.2", "n_wave": 10, "box_mult": 2, "ppc": ppc,
                                     "optional": True}))
    u.append(("C|d0.2|mode", "prod", {"kind": "nl", "point": "d0.2", "n_wave": 10, "ppc": ppc, "t_stop": 80.0,
                                      "optional": True}))
    u.append(("S|d0.13|long", "prod", {"kind": "nl", "point": "d0.13", "n_wave": 10, "ppc": ppc,
                                       "length_mult": 2.0, "optional": True}))
    # a two-minute run (S|d0.2 to t = 40) to see the console's progress fraction move inside a unit
    u.append(("C|d0.2|progress", "prod", {"kind": "nl", "point": "d0.2", "n_wave": 10, "ppc": ppc, "t_stop": 40.0,
                                          "optional": True}))
    # stage-2 acceptance (notes/t145_stage2_spec.md section 5): linear single mode in a 4-wavelength box, the
    # kernel recomputed at the exact box wavenumber.  "k": where the box mode sits -- ("peak", K-unit) the
    # kernel's own peak on file, ("ref", K-unit) another unit's peak, ("fixed", k rho_e), ("band", lo, hi) the
    # band peak searched in k rho_i with magnetised_roots, ("unit", key) the wavenumber of an earlier unit.
    # "gate": "match" (growth within 3 % of the kernel, or 0.002 Omega_i below 0.05; frequency within 5 %),
    # "below" (box growth below "limit").
    a2 = [
        ("A1|d0.3|em", dict(point="d0.3", em=True, k=("peak", "K|d0.3|em|mag"), es_ref="K|P2|es|mag")),
        ("A1|d0.2|em", dict(point="d0.2", em=True, k=("peak", "K|d0.2|em|mag"), es_ref="K|d0.2|es|mag")),
        ("A1|d0.1|em", dict(point="d0.1", em=True, k=("peak", "K|d0.1|em|mag"), es_ref="K|d0.1|es|mag")),
        ("A1|d0.3|em|full", dict(point="d0.3", em=True, k=("peak", "K|d0.3|em|mag"), es_ref="K|P2|es|mag",
                                 linear=False)),
        ("A2|d0.05|em", dict(point="d0.05", em=True, k=("ref", "K|d0.05|es|mag"), gate="below", limit=0.005)),
        ("A3|d0.3|igb", dict(point="d0.3", igb=True, k=("fixed", 0.70), es_ref="K|P2|es|mag",
                             cached="K|d0.3|es|mag|gradB")),
        ("A4|d0.22|em|igb|band", dict(point="d0.22", em=True, igb=True, k=("band", 4.55, 5.15))),
        ("A4|d0.22|em|igb|sw", dict(point="d0.22", em=True, igb=True, k=("band", 26.0, 36.0))),
        ("A5|d0.22|em|igb|eta1-1|band", dict(point="d0.22", em=True, igb=True, eta=(1.0, 1.0),
                                              k=("band", 4.45, 5.15))),
        ("A6|d0.22|em|igb|eta1-1|sw", dict(point="d0.22", em=True, igb=True, eta=(1.0, 1.0),
                                           k=("unit", "A2|A4|d0.22|em|igb|sw"), gate="match_or_below")),
    ]
    # diagnostics of the A3 miss (not gates): the box's ion orbit in the field 1 + eps xi has a second-harmonic
    # wobble eps v^2/8 along y that the kernel's circle-plus-drift orbit lacks, a phase error k eps v^2/8; if that
    # is the cause the miss scales as (k eps)^2: A3 repeated at smaller k at the same eps, and at half eps
    # (beta 0.15, sigma 0.3225 keeps sigma/beta) at the same k rho_e
    a2 += [
        ("A3x|d0.3|igb|kre0.35", dict(point="d0.3", igb=True, k=("fixed", 0.35), cached="K|d0.3|es|mag|gradB",
                                      diag=True)),
        ("A3x|d0.3|igb|kre0.5", dict(point="d0.3", igb=True, k=("fixed", 0.50), cached="K|d0.3|es|mag|gradB",
                                     diag=True)),
        ("A3x|d0.3b0.15|igb|kre0.7", dict(point="d0.3b0.15", igb=True, k=("fixed", 0.70), diag=True)),
        ("A3x|d0.3b0.075|igb|kre0.7", dict(point="d0.3b0.075", igb=True, k=("fixed", 0.70), diag=True)),
        ("A3x|d0.3b0.15|igb|kre0.5", dict(point="d0.3b0.15", igb=True, k=("fixed", 0.50), diag=True)),
    ]
    # chair 2026-12-10 19:20 (spec 86b689d), step 2: the same units with the kernel's ion orbit (circle plus
    # explicit drift; diagnostic, linear only) to separate a box error from the kernel's truncation
    for key in ("A3|d0.3|igb", "A4|d0.22|em|igb|band", "A5|d0.22|em|igb|eta1-1|band", "A3x|d0.3|igb|kre0.35",
                "A3x|d0.3|igb|kre0.5"):
        sp = dict(next(s for k_, s in a2 if k_ == key))
        sp.update(ion_orbit="kernel", diag=True)
        a2.append((key + "|korb", sp))
    # chair's Job 1 (2026-12-10 20:00): the omega -1.03 component; twice as long, dense sampling, last-third fit and a
    # matrix-pencil fit of the complex mode amplitude (true-field orbit, corrected weight)
    for key, src in (("J1|d0.3|igb|kre0.35", "A3x|d0.3|igb|kre0.35"), ("J1|d0.3|igb|kre0.5", "A3x|d0.3|igb|kre0.5"),
                     ("J1|A4|d0.22|em|igb|band", "A4|d0.22|em|igb|band"),
                     ("J1|A5|d0.22|em|igb|eta1-1|band", "A5|d0.22|em|igb|eta1-1|band")):
        sp = dict(next(s for k_, s in a2 if k_ == src))
        sp.update(t_mult=2.0, pencil=True, diag=True)
        a2.append((key, sp))
    # Job 1 discriminators (20:20): is the extra component at k rho_e 0.35 (omega -6.03, gamma 0.052, 27 % of the
    # amplitude at the end) a mode of the model or of the discretisation?  The same unit with the kernel's orbit;
    # with 4 x the markers; with another marker draw; with half the time step
    j1 = dict(next(s for k_, s in a2 if k_ == "J1|d0.3|igb|kre0.35"))
    for suffix, extra in (("korb", {"ion_orbit": "kernel"}), ("N4", {"n_markers": 4 * 65536}),
                          ("seed2", {"rng_seed": 2}), ("dt/2", {"dt_lh": 0.1})):
        a2.append((f"J1x|d0.3|igb|kre0.35|{suffix}", {**j1, **extra}))
    # chair 21:35 (step 1): the electron grad-B resonance of the omega -6.00 component sits at s = 6.3, about three
    # electron markers across it at 65k; the kernel-orbit unit with 16 x the electrons, ions unchanged
    a2.append(("J1x|d0.3|igb|kre0.35|korb|e16", {**j1, "ion_orbit": "kernel", "n_ele": 16 * 65536}))
    j1b = dict(next(s for k_, s in a2 if k_ == "J1|d0.3|igb|kre0.5"))
    a2.append(("J1x|d0.3|igb|kre0.5|N4", {**j1b, "n_markers": 4 * 65536}))
    for key, sp in a2:
        sp = {"kind": "acc2", "linear": True, "em": False, "igb": False, "eta": (0.0, 0.0), "gate": "match",
              "optional": bool(sp.get("diag")), **sp}
        sp["kref"] = sp["k"][1] if sp["k"][0] in ("peak", "ref") else None
        u.append((f"A2|{key}", "accept2", sp))
        if sp["igb"]:
            # rows of build 1028785, with the (1 - eps xi) factor on the ion gradient drive (spec e7a970f, since
            # corrected): kept under this name, never run again
            u.append((f"A2|{key}{OLD_WEIGHT}", "accept2", {**sp, "archived": True, "optional": True}))
    u.append(("A2|speed", "accept2", {"kind": "speed2", "point": "d0.2", "kref": "K|d0.2|es|mag", "ppc": ppc}))
    # one small nonlinear box with em and the ion grad-B drift (flux identity with em on; spread of xi)
    nl2 = {"kind": "nl2", "point": "d0.3", "em": True, "igb": True, "kref": "K|d0.3|em|mag|gradB"}
    u.append(("A2|nl|d0.3|em|igb", "accept2", nl2))
    u.append((f"A2|nl|d0.3|em|igb{OLD_WEIGHT}", "accept2", {**nl2, "archived": True, "optional": True}))
    # step 3: is the box's mode at k rho_e 0.35 (omega_ExB about -1.02) a root of the kernel's dispersion function?
    u.append(("A2|rootcheck|d0.3|igb|kre0.35", "accept2",
              {"kind": "rootcheck", "point": "d0.3", "em": False, "igb": True, "kref": None, "optional": True,
               "from_unit": "A2|A3x|d0.3|igb|kre0.35"}))
    # Job 1 (20:20): the kernel's dispersion function at the box's extra components (pencil fits of the J1 units)
    for tag, frm, seed in (("kre0.35|w-6.03", "A2|J1|d0.3|igb|kre0.35", (-6.0298, 0.0518)),
                           ("kre0.35|w-5.90", "A2|J1|d0.3|igb|kre0.35", (-5.8984, 0.0417)),
                           ("kre0.5|w-6.14", "A2|J1|d0.3|igb|kre0.5", (-6.146, 0.1236))):
        u.append((f"A2|rootcheck|d0.3|igb|{tag}", "accept2",
                  {"kind": "rootcheck", "point": "d0.3", "em": False, "igb": True, "kref": None, "optional": True,
                   "from_unit": frm, "seed": seed}))
    # stage-2 runs 2a (chair, 2026-12-10 20:00): nonlinear, em + ion grad-B (true-field orbit), eta (0, 0), the
    # stage-1 S recipe (128 per cell, noise seed, same stop and steadiness rules) in a box of 10 wavelengths of the
    # electromagnetic kernel peak, at the same cells per wavelength as the stage-1 S unit of that point (grid 72 and 88
    # for d 0.3 and 0.13; k_cut rho_e follows as nx kre / (3 n_wave)).  Box size from the gradB unit where one is on
    # file (d 0.3, 0.2), otherwise from the em unit without the ion drift (d 0.13, 0.1).  Each is preceded by its
    # yardstick: a linear single mode at the same k with the same switches (4-wavelength acceptance box,
    # late-window fit), the box's own growth rate for D / (gamma / k^2).
    # chair 21:35: the cut must not remove a linearly unstable band of the model run: d 0.2 on grid 96 (cut k rho_e
    # 1.04, keeps the second band at 0.8 to 0.95); d 0.1 in 6 wavelengths on grid 96 (cut 1.0)
    for name, kref_key, nx_s1, n_wave, wt in (("d0.3", "K|d0.3|em|mag|gradB", 72, 10, 12.0),
                                              ("d0.2", "K|d0.2|em|mag|gradB", 96, 10, 45.0),
                                              ("d0.13", "K|d0.13|em|mag", 88, 10, 45.0),
                                              ("d0.1", "K|d0.1|em|mag", 96, 6, 130.0)):
        u.append((f"S2|{name}|lin", "prod2",
                  {"kind": "acc2", "point": name, "linear": True, "em": True, "igb": True, "eta": (0.0, 0.0),
                   "k": ("peak", kref_key), "kref": kref_key, "gate": "match", "diag": True,
                   "cached": kref_key if kref_key.endswith("gradB") else None}))
        u.append((f"S2|{name}", "prod2",
                  {"kind": "nl", "point": name, "n_wave": n_wave, "ppc": ppc, "kref": kref_key, "nx": nx_s1,
                   "switches": {"em": True, "ion_grad_b": True}, "yard": f"S2|{name}|lin", "s1": f"S|{name}",
                   "weight": wt}))
    # T-150 (2026-12-11): the single-precision grid path (BoxConfig.grid_fp32) against the double rows on file, same
    # seeds; gate 2b: the em yardstick at d 0.2 and the band unit A4; gate 2c: the full S2|d0.2 run; step 3: A4 at
    # dt_lh 0.4 against 0.2 (both single precision).  Optional: run only with --only.
    sp = dict(next(s for k_, st_, s in u if k_ == "S2|d0.2|lin"))
    u.append(("S2|d0.2|lin|f32", "prod2", {**sp, "grid_fp32": True, "optional": True}))
    sp = dict(next(s for k_, st_, s in u if k_ == "S2|d0.2"))
    u.append(("S2|d0.2|f32", "prod2", {**sp, "switches": {**sp["switches"], "grid_fp32": True}, "optional": True}))
    a4 = dict(next(s for k_, st_, s in u if k_ == "A2|A4|d0.22|em|igb|band"))
    a4.update(k=("unit", "A2|A4|d0.22|em|igb|band"), grid_fp32=True, optional=True, diag=True)
    u.append(("A2|A4|d0.22|em|igb|band|f32", "accept2", a4))
    u.append(("A2|A4|d0.22|em|igb|band|f32|dt0.4", "accept2", {**a4, "dt_lh": 0.4}))
    # the double row on file predates the diagnostic spacing of 20:10 (T/400 then, 0.3/|omega| now): the same unit
    # in double precision with the current code, so gate 2b compares like with like
    u.append(("A2|A4|d0.22|em|igb|band|f64", "accept2", {**a4, "grid_fp32": False}))
    # T-153 (2026-12-11, notes/t153_prediction.md): the box at the three INTEREX fills, stage-2 model as runs 2a (em,
    # ion grad-B drift, true-field ion orbit), eta_e = eta_i.  Stage ix: the linear gate at the fastest wave of the
    # unmagnetised kernel (T-151), a 4-wavelength single-mode box against disp_lhd with magnetised ions and the box's
    # switches at the box wavenumber (T-151's capped search), growth within 5 % and frequency within 2 %; the
    # 3 mTorr unit again at half the step (growth 4.3, k V_E 44 Omega_i).  Stage ixprod: nonlinear, 10 wavelengths,
    # grid so that the cut sits at k rho_e >= 1.0 (k_cut rho_e = nx kre / 30), 128 per cell, double precision, the
    # density ripple diagnostic on, a cap of 90 min of wall time.  Optional: run with --only.
    ix = (("8mTorr", "IX8", 0.42, 0.460, 72), ("3mTorr", "IX3", 0.14, 0.439, 72), ("5mTorr", "IX5", 0.32, 0.408, 80),
          ("8mTorr|eta0", "IX8", 0.0, 0.410, 80))
    for tag, pt, eta, kre, nx in ix:
        g = {"kind": "acc2", "point": pt, "linear": True, "em": True, "igb": True, "eta": (eta, eta),
             "k": ("mag_fixed", kre), "kref": None, "gate": "ix", "optional": True, "ripple_diag": True}
        u.append((f"IX|{tag}|lin", "ix", g))
        if tag == "3mTorr":
            u.append((f"IX|{tag}|lin|dt/2", "ix", {**g, "dt_lh": 0.1}))
    for tag, pt, eta, kre, nx in ix:
        u.append((f"IX|{tag}", "ixprod",
                  {"kind": "nl", "point": pt, "n_wave": 10, "ppc": ppc, "kref": f"IX|{tag}|lin", "nx": nx,
                   "switches": {"em": True, "ion_grad_b": True, "eta_e": eta, "eta_i": eta, "ripple_diag": True},
                   "yard": f"IX|{tag}|lin", "weight": 30.0, "optional": True, "wall_cap_s": 5400.0}))
    # T-154: convergence of S2|d0.2 on the single-precision grid path, one change each: box doubled each way at the
    # same resolution; 256 markers per cell; grid 1.5 times finer (144, the cut rises in proportion)
    sp = dict(next(s for k_, st_, s in u if k_ == "S2|d0.2"))
    sw = {**sp["switches"], "grid_fp32": True}
    for tag, extra in (("box2", {"box_mult": 2}), ("m256", {"ppc": 256}), ("fine", {"nx": 144})):
        u.append((f"S2|d0.2|{tag}", "prod2", {**sp, "switches": sw, "optional": True, **extra}))
    # T-155 (2026-12-11): marker count.  S2|d0.2 at 64 and 512 per cell (grid_fp32, as the T-154 units; 512 per cell
    # on grid 96 is 4.7 million markers per species, as box2 held); IX 8 and 3 mTorr at 256 per cell (double, ripple
    # diagnostic on, same box, grid, cut and seeds as IX|8mTorr and IX|3mTorr)
    # (listed in the run order: the units run in list order)
    for tag in ("8mTorr", "3mTorr"):
        ip = dict(next(s for k_, st_, s in u if k_ == f"IX|{tag}"))
        u.append((f"IX|{tag}|m256", "ixprod", {**ip, "ppc": 256}))
    for tag, n_pc in (("m64", 64), ("m512", 512)):
        u.append((f"S2|d0.2|{tag}", "prod2", {**sp, "switches": sw, "optional": True, "ppc": n_pc}))
    # T-164/165: preserve the T-154 initialisation, diagnostics and stopping rules.
    baseline = next(s for key, _, s in u if key == "S2|d0.2|m256")
    for seed in (2, 3):
        u.append((f"S2|d0.2|m256|seed{seed}", "prod2",
                  {**baseline, "switches": {**baseline["switches"], "rng_seed": seed}}))
    # T-169. Each 256 start must pass against the saved 128 start of its own pair.
    for seed in (1, 2):
        for count in (128, 256):
            u.append((f"S2|d0.2|m{count}|fixed{seed}", "prod2",
                      {**baseline, "ppc": count, "matched_start": True,
                       "switches": {**baseline["switches"], "rng_seed": seed}}))
    return u


def kernel_key_for(spec):
    if "kref" in spec:
        return spec["kref"]
    return f"K|{REF_ALIAS.get(spec['point'], spec['point'])}|es|mag"


def read_jsonl(path):
    """Read-only view of a JsonlCheckpoint file: {key: value} of its complete lines (a torn last line, or a
    line being written by the other job, is skipped and nothing is truncated)."""
    recs = {}
    try:
        raw = Path(path).read_bytes()
    except FileNotFoundError:
        return recs
    first = True
    for line in raw.splitlines(keepends=True):
        if not line.endswith(b"\n"):
            break
        try:
            obj = json.loads(line.decode("utf-8"))
        except (ValueError, UnicodeDecodeError):
            break
        if first:
            first = False
            continue
        recs[obj["key"]] = obj["value"]
    return recs


class Records:
    """Merged, read-only lookup over several {key: value} sources (the writer's checkpoint first)."""

    def __init__(self, *sources):
        self.sources = sources

    def __contains__(self, key):
        return any(key in s for s in self.sources)

    def get(self, key, default=None):
        for s in self.sources:
            if key in s:
                return s.get(key)
        return default


def _box_cfg_common(name, d=None):
    d0, tau, beta, sigma = POINTS[name]
    return dict(d=d0 if d is None else d, tau=tau, beta=beta, sigma=sigma, mass_ratio=M_D)


def _amp_rate(t, y, t0, t1):
    """Amplitude growth rate: half the slope of ln y over [t0, t1]."""
    import numpy as np
    sel = (t >= t0) & (t <= t1) & (y > 0)
    if np.count_nonzero(sel) < 5:
        return float("nan")
    return float(np.polyfit(t[sel], np.log(y[sel]), 1)[0]) / 2.0


def run_acc(spec, kref, ctx):
    from opentrap import lhd_box2d as B
    name = spec["point"]
    rho_e = math.sqrt(POINTS[name][1] / M_D)
    kre = kref["kre_peak"]
    k = kre / rho_e
    L = 4 * 2 * math.pi / k
    g_k = kref["gamma_peak"]
    w_k = kref["wr_exb_peak"]
    # full code: smaller seed and a shorter run, so the mode stays far below its single-mode saturation
    T = (14.0 if spec["linear"] else 10.0) / g_k
    dt_lh = spec.get("dt_lh", 0.2)
    n_steps = int(math.ceil(T / (dt_lh / math.sqrt(M_D))))
    cfg = B.BoxConfig(lx=L, ly=L, nx=32, ny=32, n_ion=65536, n_ele=65536, t_end=T, dt_lh=dt_lh,
                      linear=spec["linear"], modes=((0, 4),), seed_mode=(0, 4),
                      seed_amp=1e-6 if spec["linear"] else 1e-8, diag_every=max(1, n_steps // 400),
                      track_modes=((0, 4),), **_box_cfg_common(name))
    res = ctx["run"](cfg)
    z = res.modes[(0, 4)]
    wr, g, resid = B.fit_mode(res.t, z, 0.5 * T, T)
    tol_g = max(0.10 * g_k, 0.005)
    row = {"point": name, "linear": spec["linear"], "dt_lh": dt_lh, "kre": kre, "krhoi": k, "box_L": L, "nx": 32,
           "markers_per_species": 65536, "T": T, "fit_window": [0.5 * T, T],
           "kernel_gamma": g_k, "kernel_wr_exb": w_k, "box_gamma": g, "box_wr": wr, "ln_resid": resid,
           "gamma_ratio": g / g_k, "wr_ratio": wr / w_k, "phi_end_Ti": float(abs(z[-1])),
           "pass_gamma": abs(g - g_k) <= tol_g, "pass_wr": abs(wr - w_k) <= 0.05 * abs(w_k),
           "wall_s": res.wall_seconds, "marker_steps_per_s": res.marker_steps_per_second}
    row["pass"] = bool(row["pass_gamma"] and row["pass_wr"])
    return row


def run_noise(spec, kref, ctx):
    """Stable-point box with a noise seed: growth of every k_y bin, of the k_y = 0 bin and of <w_i^2>."""
    import numpy as np
    from opentrap import lhd_box2d as B
    name = spec["point"]
    rho_e = math.sqrt(POINTS[name][1] / M_D)
    L = 5 * 2 * math.pi / (0.7 / rho_e)
    T = spec["T"]
    nm = spec["ppc"] * 32 * 32
    cfg = B.BoxConfig(lx=L, ly=L, nx=32, ny=32, n_ion=nm, n_ele=nm, t_end=T, seed_noise=1e-3, diag_every=100,
                      dt_lh=spec.get("dt_lh", 0.2), shape_correction=spec.get("shape_correction", True),
                      **_box_cfg_common(name, spec.get("d")))
    res = ctx["run"](cfg)
    t = res.t
    t0 = 150.0
    kys = res.ky_spectrum.astype(float)
    bins = [_amp_rate(t, kys[:, j], t0, T) for j in range(kys.shape[1]) if np.any(kys[:, j] > 0)]
    rate_ky0 = bins[0]
    others = [r for r in bins[1:] if np.isfinite(r)]
    row = {"point": name, "d": cfg.d, "ppc": spec["ppc"], "markers_per_species": nm, "box_L": L, "nx": 32, "T": T,
           "dt_lh": cfg.dt_lh, "shape_correction": cfg.shape_correction, "kernel_stable": bool(kref.get("stable")),
           "fit_window": [t0, T],
           "amp_rate_W": _amp_rate(t, res.field_energy, t0, T),
           "amp_rate_w2_i": _amp_rate(t, res.w2_i, t0, T), "amp_rate_w2_e": _amp_rate(t, res.w2_e, t0, T),
           "amp_rate_ky0": rate_ky0, "amp_rate_ky_bins_mean": float(np.mean(others)),
           "amp_rate_ky_bins_min": float(np.min(others)), "amp_rate_ky_bins_max": float(np.max(others)),
           "amp_rate_ky_bins": [float(r) for r in bins],
           "w2_i_end": float(res.w2_i[-1]), "w2_e_end": float(res.w2_e[-1]), "W_end": float(res.field_energy[-1]),
           "wall_s": res.wall_seconds, "marker_steps_per_s": res.marker_steps_per_second}
    ctx["save_series"](res)
    return row


def p4_verdict(ckpt, ppc_prod):
    """The chair's P4 criterion from the two noise runs."""
    a, b = ckpt.get("D|P4|N32"), ckpt.get("D|P4|N128")
    if a is None or b is None:
        return None
    ra, rb = a["amp_rate_ky_bins_mean"], b["amp_rate_ky_bins_mean"]
    scale = ra / rb if rb > 0 else float("inf")
    i_ok = 4.0 / 1.3 <= scale <= 4.0 * 1.3
    ii = [abs(r["amp_rate_ky0"] / r["amp_rate_ky_bins_mean"] - 1.0) for r in (a, b)]
    ii_ok = all(x <= 0.2 for x in ii)
    rate_prod = rb * 128.0 / ppc_prod
    iii_ok = rate_prod < 0.003
    return {"rate_N32": ra, "rate_N128": rb, "ratio_N32_over_N128": scale, "i_scales_as_1_over_N": i_ok,
            "ky0_vs_bins_rel_diff": ii, "ii_ky0_like_others": ii_ok, "ppc_production": ppc_prod,
            "rate_at_production_ppc": rate_prod, "iii_rate_below_0.003": iii_ok,
            "kernel_stable": bool(b["kernel_stable"]),
            "pass_pending_w2_in_production": bool(i_ok and ii_ok and iii_ok and b["kernel_stable"])}


def run_cpu_gpu(spec, kref, ctx):
    """The same short P1 run (full code) on the CPU and the GPU device (both FP64 apart from ring trig)."""
    import numpy as np
    from opentrap import lhd_box2d as B
    rho_e = math.sqrt(1.0 / M_D)
    k = kref["kre_peak"] / rho_e
    L = 2 * 2 * math.pi / k
    cfg = B.BoxConfig(lx=L, ly=L, nx=8, ny=8, n_ion=2048, n_ele=2048, t_end=1.6, linear=False,
                      modes=((0, 2),), seed_mode=(0, 2), seed_amp=1e-6, diag_every=10, track_modes=((0, 2),),
                      **_box_cfg_common("P1"))
    out = {dev: B.run_box(cfg, device=dev) for dev in ("cpu", "cuda:0")}
    zc, zg = out["cpu"].modes[(0, 2)], out["cuda:0"].modes[(0, 2)]
    rel = float(np.max(np.abs(zc - zg)) / np.max(np.abs(zc)))
    fc = B.fit_mode(out["cpu"].t, zc, 0.6, 1.6)
    fg = B.fit_mode(out["cuda:0"].t, zg, 0.6, 1.6)
    return {"max_rel_diff_mode_history": rel, "cpu_gamma": fc[1], "gpu_gamma": fg[1], "cpu_wr": fc[0],
            "gpu_wr": fg[0], "pass": rel < 1e-6}


def _grid_n(kre, n_wave, kcut_rho_e):
    # k_cut rho_e = (2/3) (pi n / L) rho_e = n kre / (3 n_wave)
    n = int(math.ceil(3.0 * n_wave * kcut_rho_e / kre))
    return max(32, 8 * int(math.ceil(n / 8)))


def run_nl(spec, kref, ctx):
    import numpy as np
    from opentrap import lhd_box2d as B
    name = spec["point"]
    d, tau, beta, sigma = POINTS[name]
    rho_e = math.sqrt(tau / M_D)
    kre = kref["kre_peak"]
    k = kre / rho_e
    g_k = kref["gamma_peak"]
    # box_mult: the box is box_mult times larger each way at the same cell size (grid box_mult times the
    # n_wave grid); the kernel peak is then box mode m_y = box_mult * n_wave
    box_mult = int(spec.get("box_mult", 1))
    n_wave = spec["n_wave"] * box_mult
    L = n_wave * 2 * math.pi / k
    kcut_rho_e = 1.5 if name != "DGH" else 3.0 * kre      # DGH: cold electrons, k_cut = 3 k_peak
    n = box_mult * _grid_n(kre, spec["n_wave"], kcut_rho_e)
    if spec.get("nx"):                                    # stage 2: the stage-1 grid (same cells per wavelength)
        n = box_mult * int(spec["nx"])
    switches = dict(spec.get("switches", {}))             # stage-2 switches (em, ion_grad_b, eta_e, eta_i)
    nm = spec["ppc"] * n * n
    dt_lh = spec.get("dt_lh", 0.2)
    t_stop = spec.get("t_stop")                           # linear-phase-only unit: stop at this time
    t_cap = float(t_stop) if t_stop else min(160.0 / g_k, 12000.0)
    length_mult = float(spec.get("length_mult", 1.0))     # run to length_mult * (t_peak + 26/gamma)
    de = max(5, int(round(0.05 / g_k / (dt_lh / math.sqrt(M_D)))))   # about 20 diagnostics per 1/gamma
    cfg = B.BoxConfig(lx=L, ly=L, nx=n, ny=n, n_ion=nm, n_ele=nm, t_end=t_cap, dt_lh=dt_lh, seed_noise=1e-3,
                      diag_every=de, track_modes=((0, n_wave), (0, max(1, n_wave // 2))),
                      zero_ky0=bool(spec.get("zero_ky0", False)), **switches, **_box_cfg_common(name))
    state = {"t_sat": None, "scanned": 0, "wall0": time.perf_counter(), "wall_capped": False}
    wall_cap = spec.get("wall_cap_s")                      # T-153: stop at this wall time (this call), counts complete

    def saturated_at(t, lw, j):
        # saturated at index j: W rose by e^6 above its earlier minimum and grew less than 0.1 gamma
        # (amplitude) over the 5/gamma before
        if t[j] < 5.0 / g_k or lw[: j + 1].max() - lw[: j + 1].min() < 6.0:
            return False
        sel = (t >= t[j] - 5.0 / g_k) & (t <= t[j])
        if np.count_nonzero(sel) < 5:
            return False
        return np.polyfit(t[sel], lw[sel], 1)[0] / 2.0 < 0.1 * g_k

    def finish_rule(hist):
        t = np.asarray(hist["t"])
        W = np.asarray(hist["W"])
        if wall_cap and time.perf_counter() - state["wall0"] > float(wall_cap):
            state["wall_capped"] = True
            return True
        if len(t) < 20:
            return False
        lw = np.log(np.maximum(W, 1e-300))
        if state["t_sat"] is None:
            for j in range(max(state["scanned"], 19), len(t), 4):     # also scans history from a snapshot
                if saturated_at(t, lw, j):
                    state["t_sat"] = float(t[j])
                    break
            state["scanned"] = len(t)
            if state["t_sat"] is None:
                return False
        sel = t <= state["t_sat"] + 10.0 / g_k
        t_peak = float(t[sel][int(np.argmax(lw[sel]))])
        state["t_peak"] = t_peak
        return t[-1] >= length_mult * (t_peak + 26.0 / g_k)

    def planned_end(info):
        # for the progress bar only: the stop time once the peak is known, before that about 40/gamma
        if t_stop:
            return t_cap
        tp = state.get("t_peak")
        base = (tp + 26.0 / g_k) if tp is not None else 40.0 / g_k
        return min(t_cap, length_mult * base)

    res = ctx["run"](cfg, finish_rule=None if t_stop else finish_rule, planned_end=planned_end)
    t = res.t
    lin = B.linear_phase_growth(t, res.field_energy)
    # growth of the k_y bins within a factor 1.5 of the kernel peak (the total field energy is dominated by the
    # noise floor at small k, where 1 - Gamma_0 is small)
    m_lo, m_hi = int(math.floor(n_wave / 1.5)), int(math.ceil(n_wave * 1.5))
    kys = res.ky_spectrum.astype(float)
    near = kys[:, m_lo:m_hi + 1].sum(axis=1)
    lin_near = B.linear_phase_growth(t, near)
    # the single Fourier mode (k_x = 0, m_y = n_wave) at the kernel peak: growth and frequency over the band
    # fit's window, and over its own linear window (|phi|^2 between e^-7 and e^-2 of its first peak)
    z = res.modes[(0, n_wave)]
    if np.isfinite(lin_near["gamma"]):
        wr_m, g_m, res_m = B.fit_mode(t, z, lin_near["t0"], lin_near["t1"])
    else:
        wr_m = g_m = res_m = float("nan")
    own = B.linear_phase_growth(t, np.abs(z) ** 2)
    if np.isfinite(own["gamma"]):
        wr_o, g_o, res_o = B.fit_mode(t, z, own["t0"], own["t1"])
    else:
        wr_o = g_o = res_o = float("nan")
    mode_fit = {"box_gamma_mode": g_m, "box_wr_mode": wr_m, "box_mode_ln_resid": res_m,
                "box_gamma_mode_own": g_o, "box_wr_mode_own": wr_o, "box_mode_own_ln_resid": res_o,
                "box_gamma_mode_own_window": [own["t0"], own["t1"]], "box_mode_m": [0, n_wave]}
    if t_stop:
        return {"point": name, "d": d, "ppc": spec["ppc"], "n_wave": n_wave, "box_mult": box_mult, "nx": n,
                "markers_per_species": nm, "t_end": float(t[-1]), "kernel_kre": kre, "kernel_gamma": g_k,
                "kernel_wr_exb": kref["wr_exb_peak"],
                "box_gamma_band": lin_near["gamma"], "box_gamma_window": [lin_near["t0"], lin_near["t1"]],
                "box_gamma_bins_m": [int(math.floor(n_wave / 1.5)), int(math.ceil(n_wave * 1.5))],
                "box_gamma_linear_W": lin["gamma"], **mode_fit,
                "mode_over_kernel_gamma": g_m / g_k, "mode_own_over_kernel_gamma": g_o / g_k,
                "band_over_kernel_gamma": lin_near["gamma"] / g_k,
                "mode_wr_over_kernel": wr_m / kref["wr_exb_peak"],
                "wall_s": res.wall_seconds, "marker_steps_per_s": res.marker_steps_per_second}
    # noise growth in the k_y = 0 bin (no gradient drive) of this run: from 2/gamma until the near-peak bins are
    # within e^-6 of their maximum (before mode coupling feeds k_y = 0)
    i_mx = int(np.argmax(near))
    above = np.nonzero(near[: i_mx + 1] >= near[i_mx] * math.exp(-6.0))[0]
    t_noise_end = float(t[above[0]]) if len(above) else float(t[i_mx])
    rate_ky0 = _amp_rate(t, kys[:, 0], 2.0 / g_k, t_noise_end)
    lw = np.log(np.maximum(res.field_energy, 1e-300))
    t_sat = state["t_sat"]
    if t_sat is None:
        t_peak = float(t[int(np.argmax(lw))])
    else:
        selm = t <= t_sat + 10.0 / g_k
        t_peak = float(t[selm][int(np.argmax(lw[selm]))])
    sat = B.saturated_stats(res, t_peak + 5.0 / g_k, d=d)
    gk2 = g_k / k ** 2
    row = {"point": name, "d": d, "tau": tau, "beta": beta, "sigma": sigma, "ppc": spec["ppc"], "n_wave": n_wave,
           "kernel_kre": kre, "kernel_krhoi": k, "kernel_gamma": g_k, "kernel_wr_exb": kref["wr_exb_peak"],
           "kernel_gamma_over_k2": gk2,
           "box_L": L, "nx": n, "markers_per_species": nm, "dt_lh": dt_lh, "k_cut_rho_e": res.extra["k_cut_rho_e"],
           "t_end": float(t[-1]), "t_sat_detected": t_sat, "t_peak": t_peak, "complete": res.complete,
           "box_gamma_linear_W": lin["gamma"], "box_gamma_window_W": [lin["t0"], lin["t1"]],
           # box linear gamma = growth of the single (k_x = 0, m_y = n_wave) mode over the band window (chair's
           # check 4, 2026-12-10: the band fit of the summed k_y bins reads low); the band fit is box_gamma_band
           "box_gamma_linear": g_m, "box_gamma_band": lin_near["gamma"],
           "box_gamma_window": [lin_near["t0"], lin_near["t1"]],
           "box_gamma_bins_m": [m_lo, m_hi], **mode_fit,
           "box_mult": box_mult, "zero_ky0": bool(cfg.zero_ky0), "length_mult": length_mult,
           "noise_rate_ky0": rate_ky0, "noise_rate_window": [2.0 / g_k, t_noise_end],
           "w2_i_final": float(res.w2_i[-1]), "w2_e_final": float(res.w2_e[-1]),
           "wall_s": res.wall_seconds, "marker_steps_per_s": res.marker_steps_per_second,
           "mean_ring_points": res.extra["mean_ring_points"]}
    if sat.get("ok"):
        sel = t >= sat["t0"]
        gm = 0.5 * (res.gamma_i[sel] + res.gamma_e[sel])
        thirds = np.array_split(gm, 3)
        third_means = [float(np.mean(x)) / d for x in thirds]
        last_blocks = [float(np.mean(x)) / d for x in np.array_split(thirds[2], 3)]
        steady_last = bool(abs(third_means[2] - np.mean(third_means[:2])) <= 0.3 * abs(np.mean(third_means))
                           and (max(last_blocks) - min(last_blocks)) <= 0.5 * abs(np.mean(last_blocks)))
        row.update({
            "phi_rms_eTe": sat["phi_rms"], "phi_rms_eTi": sat["phi_rms"] * tau, "dn_rms": sat["dn_rms"],
            "D": sat["D"], "D_err": sat["D_err"], "D_over_gk2": sat["D"] / gk2, "D_over_gk2_err": sat["D_err"] / gk2,
            "flux_mismatch_i_minus_e_rel": sat["flux_mismatch"],
            "Q_i": sat["q_i"], "Q_e": sat["q_e"], "Q_i_err": sat["q_i_err"], "Q_e_err": sat["q_e_err"],
            "ky_peak_phi2_rho_e": sat["ky_peak"] * rho_e, "ky_mean_phi2_rho_e": sat["ky_mean"] * rho_e,
            "ky_peak_Ey2_rho_e": sat["ky_peak_Ey"] * rho_e, "ky_mean_Ey2_rho_e": sat["ky_mean_Ey"] * rho_e,
            "ky_box_min_rho_e": 2 * math.pi / L * rho_e, "ky0_energy_fraction": sat["ky0_energy_fraction"],
            "character": sat["character"], "flux_rel_sd": sat["flux_rel_sd"],
            "D_thirds": third_means, "D_last_third_blocks": last_blocks, "steady_last_third": steady_last,
            "sat_window": [sat["t0"], sat["t1"]], "sat_window_gamma_times": (sat["t1"] - sat["t0"]) * g_k})
    flags = []
    w2max = max(float(np.max(res.w2_i)), float(np.max(res.w2_e)))
    if w2max > 0.1:
        i_fl = int(np.argmax((res.w2_i > 0.1) | (res.w2_e > 0.1)))
        flags.append(f"<w^2> above 0.1 from t = {t[i_fl]:.1f}")
    if np.isfinite(rate_ky0) and rate_ky0 > 0.1 * g_k:
        flags.append("noise growth in k_y = 0 above 0.1 gamma")
    if not res.complete:
        flags.append("hit the time cap before 26/gamma past the peak")
    if sat.get("ok") and sat["t1"] - sat["t0"] < 20.0 / g_k:
        flags.append("saturated window shorter than 20/gamma")
    row["flags"] = flags
    row["w2_max"] = w2max
    # chair, 2026-12-10: a production run counts only if ion <w^2> stays under 0.1 to its end
    row["w2_i_max"] = float(np.max(res.w2_i))
    row["w2_e_max"] = float(np.max(res.w2_e))
    row["counts"] = bool(row["w2_i_max"] < 0.1)
    if switches:
        row.update(_nl_stage2_extra(spec, res, sat, row, ctx, d=d, k=k, gk2=gk2))
    if wall_cap:
        row["wall_cap_s"] = float(wall_cap)
        row["wall_capped"] = bool(state["wall_capped"])
        if state["wall_capped"]:
            row.setdefault("flags", []).append(f"stopped at the wall-time cap of {float(wall_cap):.0f} s")
    if "ripple" in res.extra:
        row.update(_ripple_extra(res, sat, row, d=d, tau=tau, rho_e=rho_e))
    if spec.get("matched_start"):
        row["matched_start"] = res.extra["matched_start"]
    ctx["save_series"](res)
    return row


def _ripple_extra(res, sat, row, *, d, tau, rho_e):
    """T-153: density ripple over the saturated window (rms as squares, block standard errors), its spectral peak,
    first-third against last-third drift, the quantities of the INTEREX table, and the noise floor at the start."""
    import numpy as np
    from opentrap import lhd_box2d as B
    rp = res.extra["ripple"]
    t = res.t
    out = {"ripple_window_kre": list(rp["window_kre"]), "ripple_n_kept_in_window": rp["n_kept_in_window"],
           "ripple_definition": "rms over the kept modes (|k| <= cut, k = 0 removed), Parseval on the half spectrum; "
                                "dn_e = particle density N_bar_e + (1 - Gamma_0) e phi/T_e + G01 db (gyrocentre deposit "
                                "plus polarisation), dn_i = ion deposit, both over S^2",
           "ripple_start": {k_: float(rp[k_][0]) for k_ in ("rne", "rnew", "rni", "rniw", "rneg")}}
    if not sat.get("ok"):
        return out
    sel = t >= sat["t0"]
    st = {}
    for k_, nm in (("rne", "dn_e_rms"), ("rnew", "dn_e_rms_window"), ("rni", "dn_i_rms"), ("rniw", "dn_i_rms_window"),
                   ("rneg", "dn_e_gyrocentre_rms")):
        m, e = B.block_mean(np.asarray(rp[k_])[sel] ** 2, 8)
        st[nm] = math.sqrt(m)
        st[nm + "_err"] = e / (2.0 * math.sqrt(m)) if m > 0 else None
        th = [float(np.sqrt(np.mean(x ** 2))) for x in np.array_split(np.asarray(rp[k_])[sel], 3)]
        st[nm + "_thirds"] = th
    out["ripple_sat"] = st
    kb = np.asarray(rp["k_bins"])
    kc = 0.5 * (kb[1:] + kb[:-1]) * rho_e
    for nm, k_ in (("e", "kse"), ("i", "ksi")):
        spec_m = np.asarray(rp[k_])[sel].mean(axis=0)
        out[f"ripple_spectrum_k_{nm}"] = {"k_rho_e_bin_centres": kc.tolist(), "dn2": spec_m.tolist(),
                                          "peak_k_rho_e": float(kc[int(np.argmax(spec_m))])}
    ky = np.asarray(rp["ky"]) * rho_e
    for nm, k_ in (("e", "kyse"), ("i", "kysi")):
        spec_m = np.asarray(rp[k_])[sel].mean(axis=0)
        out[f"ripple_spectrum_ky_{nm}"] = {"ky_rho_e": ky.tolist(), "dn2": spec_m.tolist(),
                                           "peak_ky_rho_e": float(ky[1 + int(np.argmax(spec_m[1:]))])}
    # the INTEREX table
    gi, gm = sat["gamma_i"], 0.5 * (sat["gamma_i"] + sat["gamma_e"])
    out["interex_table"] = {
        "D": sat["D"], "D_err": sat["D_err"], "D_over_0.0198_d2": sat["D"] / (0.0198 * d * d),
        "e_phi_over_Te": sat["phi_rms"], "e_phi_over_Ti": sat["phi_rms"] * tau,
        "Q_i_per_particle": sat["q_i"] / gi if gi else None, "Q_e_per_particle": sat["q_e"] / sat["gamma_e"]
        if sat["gamma_e"] else None, "Gamma_e_over_Gamma_i": sat["gamma_e"] / gi if gi else None,
        "ky0_energy_fraction": sat["ky0_energy_fraction"], "ky_peak_phi2_rho_e": sat["ky_peak"] * rho_e,
        "mean_flux_D_check": gm / d}
    xi_max = max(abs(res.extra.get("xi_min", 0.0)), abs(res.extra.get("xi_max", 0.0)))
    kap = res.extra.get("kappa_b", 0.0)
    if kap:
        out["xi_max_times_d_kappa_b"] = xi_max * d * kap
        out["xi_rms_times_d_kappa_b"] = res.extra.get("xi_rms", 0.0) * d * kap
    return out


def _nl_stage2_extra(spec, res, sat, row, ctx, *, d, k, gk2):
    """Stage-2 additions to a nonlinear row (chair, 2026-12-10 20:00): switches, rms db, the flux identity, the
    spread of xi at the end, the electron flux split into its <E> and db parts, and D against the box's own linear
    growth at the box wavenumber (the yardstick unit) as well as against the kernel value used for the box size."""
    import numpy as np
    out = {"switches": dict(spec["switches"]), "kref_key": spec["kref"], "grid_rule":
           "grid so that the cut keeps every linearly unstable band where it can (chair 21:35); k_cut rho_e = nx kre / (3 n_wave)",
           "stage2_kernels": bool(res.extra.get("stage2_kernels", False))}
    for k_ in ("xi_min", "xi_max", "xi_rms", "kappa_b", "beta_e", "beta_i"):
        if k_ in res.extra:
            out[k_ + ("_end" if k_.startswith("xi") else "")] = res.extra[k_]
    gi, ge = res.gamma_i, res.gamma_e
    scale = max(float(np.max(np.abs(gi))), 1e-300)
    out["flux_identity_max_abs_mismatch_rel"] = float(np.max(np.abs(ge - gi)) / scale)
    if "db_rms" in res.extra:
        dbr = res.extra["db_rms"]
        out["db_rms_end"] = float(dbr[-1])
        out["db_rms_max"] = float(np.max(dbr))
    if sat.get("ok"):
        sel = res.t >= sat["t0"]
        out["flux_e_over_i_sat"] = float(np.mean(ge[sel]) / np.mean(gi[sel])) if np.mean(gi[sel]) != 0 else None
        if "db_rms" in res.extra and len(res.extra["db_rms"]) == len(res.t):
            out["db_rms_sat"] = float(np.sqrt(np.mean(res.extra["db_rms"][sel] ** 2)))
            out["db_rms_over_phi_rms_eTe_sat"] = out["db_rms_sat"] / max(sat["phi_rms"], 1e-300)
        geb, qeb = res.extra.get("gamma_e_db"), res.extra.get("q_e_db")
        if geb is not None and len(geb) == len(res.t):
            g_db, q_db = float(np.mean(geb[sel])), float(np.mean(qeb[sel]))
            g_tot, q_tot = float(np.mean(ge[sel])), float(np.mean(res.q_e[sel]))
            out["electron_flux_split_sat"] = {
                "Gamma_e": g_tot, "Gamma_e_db_part": g_db, "Gamma_e_E_part": g_tot - g_db,
                "Q_e": q_tot, "Q_e_db_part": q_db, "Q_e_E_part": q_tot - q_db,
                "db_part_fraction_Gamma": g_db / g_tot if g_tot != 0 else None,
                "db_part_fraction_Q": q_db / q_tot if q_tot != 0 else None}
    lin = ctx["records"].get(spec.get("yard")) if spec.get("yard") else None
    if lin is not None:
        g_lin = lin["box_gamma"]
        out["yardstick"] = {"unit": spec["yard"], "box_gamma_linear": g_lin, "box_wr_linear": lin["box_wr"],
                            "kre_box": lin["kre_box"], "kernel_gamma_with_switches": lin["kernel_gamma"],
                            "kernel_wr_exb_with_switches": lin["kernel_wr_exb"],
                            "box_over_kernel_with_switches": lin.get("gamma_ratio")}
        out["box_lin_gamma_over_k2"] = g_lin / k ** 2
        if "D" in row:
            out["D_over_gk2_kernel"] = row["D"] / gk2
            out["D_over_gk2_box_linear"] = row["D"] * k ** 2 / g_lin if g_lin else None
            out["D_over_gk2_box_linear_err"] = row["D_err"] * k ** 2 / g_lin if g_lin else None
    # electron markers across the grad-B resonance of the peak mode (chair 21:35): omega = -k rho_i tau d kappa_b s,
    # s_res = |omega_ExB| / (k tau d kappa_b), width gamma / (k tau d kappa_b) in s, s loaded as Exp(1)
    tau = res.config["tau"]
    kap = res.extra.get("kappa_b", 0.0)
    n_e = res.config["n_ele"]
    coef = k * tau * d * kap
    reso = {"coef_k_tau_d_kappa_b": coef, "n_ele": n_e}
    for lab, wr_, g_ in (("kernel", row["kernel_wr_exb"], row["kernel_gamma"]),
                         ("box_linear", (lin or {}).get("box_wr"), (lin or {}).get("box_gamma"))):
        if coef > 0 and wr_ is not None and g_:
            s_res, ds = abs(wr_) / coef, abs(g_) / coef
            cnt = n_e * (math.exp(-(s_res - ds / 2)) - math.exp(-(s_res + ds / 2)))
            reso[lab] = {"s_res": s_res, "width_s": ds, "markers_across": cnt}
    out["electron_resonance"] = reso
    few = [lab for lab in ("kernel", "box_linear") if lab in reso and reso[lab]["markers_across"] < 30]
    if few:
        row.setdefault("flags", []).append(
            f"fewer than 30 electron markers across the grad-B resonance of the peak mode ({', '.join(few)}: "
            + ", ".join(f"{reso[lab]['markers_across']:.1f}" for lab in few) + ")")
    s1 = ctx["records"].get(spec.get("s1")) if spec.get("s1") else None
    if s1 is not None:
        out["stage1_row"] = {k_: s1.get(k_) for k_ in ("kernel_kre", "kernel_gamma", "kernel_gamma_over_k2", "nx",
                                                        "k_cut_rho_e", "box_gamma_linear", "D", "D_err",
                                                        "D_over_gk2", "phi_rms_eTe", "character",
                                                        "steady_last_third", "w2_i_max", "counts", "t_end",
                                                        "wall_s", "ky_peak_phi2_rho_e")}
    return out


# ------------------------------------------------------------------------------------------------
# stage-2 acceptance (notes/t145_stage2_spec.md section 5)
# ------------------------------------------------------------------------------------------------

_T151 = []


def _t151():
    """scripts/t151_interex_points.py as a module (its capped magnetised search; T-153).  Importing it installs its
    capped wrapper of disp_lhd.dispersion, which is inactive outside its searches."""
    if not _T151:
        import importlib.util
        sys.path.insert(0, str(ROOT / "scripts"))
        spec = importlib.util.spec_from_file_location("t151_interex_points", ROOT / "scripts" / "t151_interex_points.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _T151.append(mod)
    return _T151[0]


def _layer2(name, em, igb, eta_e=0.0, eta_i=0.0):
    from opentrap import disp_lhd as L
    d, tau, beta, sigma = POINTS[name]
    return L.LayerParams(drift=d, tau=tau, beta_i=beta / (1.0 + tau), sigma=sigma, mass_ratio=M_D, em=bool(em),
                         grad_b=True, ions="magnetised", ion_grad_b=bool(igb), eta_e=float(eta_e),
                         eta_i=float(eta_i))


def _mag_at(p, kre):
    """magnetised_roots at k rho_e = kre with the T-144 long-wave rules (harmonic floor 5e-4; deep search where
    k V_E <= 12 Omega_i with floors (0.3, 0.03), else floors (0.3, 0.03, 0.003); Re omega span
    (min(0, eta_i/2) - 0.75, max(1, eta_i/2) + 0.25) k V_E, widened by 0.5 while a root lies within 0.15 of an
    edge).  Returns {gamma, wr (kernel frame), kve, roots [[gamma, wr_ExB]], complete}, rates in Omega_i."""
    from opentrap import disp_lhd as L
    b = kre * math.sqrt(2.0)
    om, w_e = p.omega_ci, p.k_ve(b)
    deep = w_e / om <= 12.0
    floors = (0.3, 0.03) if deep else (0.3, 0.03, 0.003)
    lo, hi = min(0.0, 0.5 * p.eta_i) - 0.75, max(1.0, 0.5 * p.eta_i) + 0.25
    for _ in range(5):
        r = L.magnetised_roots(p, b, harmonic_floor=5e-4, deep=deep, stage_floors=floors, re_span=(lo, hi))
        xs = [z.real / w_e for z in r.roots]
        near_lo, near_hi = any(x - lo < 0.15 for x in xs), any(hi - x < 0.15 for x in xs)
        if not (near_lo or near_hi):
            break
        lo, hi = lo - 0.5 * near_lo, hi + 0.5 * near_hi
    roots = sorted(r.roots, key=lambda z: -z.imag)
    out = {"gamma": None, "wr": None, "kve": w_e / om, "complete": bool(r.complete), "span_kVE": [lo, hi],
           "roots": [[z.imag / om, z.real / om - w_e / om] for z in roots]}
    if roots:
        out["gamma"], out["wr"] = roots[0].imag / om, roots[0].real / om
    return out


def _band_peak(p, krhoi_lo, krhoi_hi, rho_e, n_grid=25, should_stop=None):
    """Peak of the fastest magnetised root over k rho_i in [lo, hi]: a uniform grid, then golden-section between
    the best point's neighbours to 2e-5 relative.  Returns (k rho_e at the peak, list of [k rho_i, gamma])."""
    seen = {}

    def g(krhoi):
        if should_stop is not None and should_stop():
            raise Paused()
        key = round(krhoi, 10)
        if key not in seen:
            seen[key] = _mag_at(p, krhoi * rho_e)["gamma"]
        v = seen[key]
        return -1.0 if v is None else v

    grid = [krhoi_lo + (krhoi_hi - krhoi_lo) * i / (n_grid - 1) for i in range(n_grid)]
    vals = [g(x) for x in grid]
    i = max(range(n_grid), key=lambda j: vals[j])
    a, b = grid[max(0, i - 1)], grid[min(n_grid - 1, i + 1)]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = g(c), g(d)
    while (b - a) > 2e-5 * grid[i]:
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = g(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = g(d)
    best = max(seen.items(), key=lambda kv: -1.0 if kv[1] is None else kv[1])
    return best[0] * rho_e, sorted([k, v] for k, v in seen.items())


def _pencil(t, z, t0, t1, max_comp=6, rel_sv=1e-4, max_n=3000):
    """Matrix-pencil fit of z(t) ~ sum_k a_k exp(-i omega_k t) over [t0, t1] (uniform samples, decimated to at most
    max_n): components with singular value above rel_sv of the largest (at most max_comp), each with omega_r
    (E x B frame, as the box's), gamma, |a| at t0 and its share of the energy at t1.  Returns a dict."""
    import numpy as np
    sel = (t >= t0) & (t <= t1)
    tt, x = t[sel], z[sel]
    q = max(1, int(math.ceil(len(x) / max_n)))
    tt, x = tt[::q], x[::q]
    n = len(x)
    if n < 12:
        return {"error": "too few samples"}
    h = float(np.median(np.diff(tt)))
    Lp = n // 3
    Y = np.array([x[i:i + Lp + 1] for i in range(n - Lp)])
    _, s, vh = np.linalg.svd(Y, full_matrices=False)
    m = int(min(max_comp, np.sum(s > rel_sv * s[0])))
    v = vh[:m].T                                   # (Lp + 1, m): the signal row space (rows of Y are combinations of rows of Vh)
    lam = np.linalg.eigvals(np.linalg.pinv(v[:-1]) @ v[1:])
    sk = np.log(lam) / h                           # z ~ exp(s t): gamma = Re s, omega_r = -Im s
    V = np.exp(np.outer(tt - tt[0], sk))
    a, *_ = np.linalg.lstsq(V, x, rcond=None)
    fit = V @ a
    rel_err = float(np.linalg.norm(fit - x) / max(np.linalg.norm(x), 1e-300))
    end = np.abs(a) * np.exp(sk.real * (tt[-1] - tt[0]))
    comps = sorted(({"wr": float(-c.imag), "gamma": float(c.real), "amp_t0": float(abs(ak)),
                     "share_end": float(e2 / max(np.sum(end ** 2), 1e-300))}
                    for c, ak, e2 in zip(sk, a, end ** 2)), key=lambda c: -c["share_end"])
    return {"window": [float(tt[0]), float(tt[-1])], "dt": h, "nyquist_omega": math.pi / h, "n": n,
            "singular_values_rel": [float(v_ / s[0]) for v_ in s[:8]], "n_comp": m, "rel_fit_error": rel_err,
            "components": comps}


def run_acc2(spec, kref, ctx):
    """Stage-2 acceptance unit: a linear (or full, small-amplitude) single mode in a 4-wavelength box with the
    switches on, against disp_lhd recomputed at the box's own wavenumber."""
    import numpy as np
    from opentrap import lhd_box2d as B
    name = spec["point"]
    d, tau, beta, sigma = POINTS[name]
    rho_e = math.sqrt(tau / M_D)
    eta_e, eta_i = spec["eta"]
    p = _layer2(name, spec["em"], spec["igb"], eta_e, eta_i)
    recs = ctx["records"]
    t_k0 = time.perf_counter()
    how, *arg = spec["k"]
    band = None
    if how in ("peak", "ref"):
        kre_target = kref["kre_peak"]
    elif how == "fixed":
        kre_target = float(arg[0])
    elif how == "band":
        kre_target, band = _band_peak(p, arg[0], arg[1], rho_e, should_stop=ctx["should_stop"])
    elif how == "unit":
        kre_target = recs.get(arg[0])["kre_box"]
    elif how == "mag_fixed":
        kre_target = float(arg[0])
    else:
        raise ValueError(how)
    n_wave = 4
    k = kre_target / rho_e
    L = n_wave * 2 * math.pi / k
    k_box = n_wave * 2 * math.pi / L                  # the box's own wavenumber (rounding away from k)
    kre_box = k_box * rho_e
    # the kernel at the box wavenumber: the method of the reference on file (fastest_root for the stage-1 K units,
    # magnetised_roots with T-144's rules for the band searches) and magnetised_roots as a cross-check
    kern = {"kre": kre_box, "krhoi": k_box}
    if how in ("peak", "ref", "fixed"):
        # "cached": None when the reference unit lacks a switch of this run (its points are not this kernel)
        cached = spec["cached"] if "cached" in spec else (spec["kref"] if how == "peak" else None)
        val = None
        if cached and abs(kre_box - round(kre_box, 5)) < 1e-12:
            v = recs.get(f"KP|{cached[2:]}|{round(kre_box, 5):.5f}")
            val = None if v is None else tuple(v)
        if val is None:
            val = _kernel_at(p, kre_box)
            kern["fastest_root_from"] = "computed"
        else:
            kern["fastest_root_from"] = f"KP|{cached[2:]}|{round(kre_box, 5):.5f} (on file, same k rho_e to 1e-12)"
        g_fr, wr_fr, kve = val
        kern.update(method="fastest_root", gamma=g_fr, wr_exb=None if wr_fr is None else wr_fr - kve, kve=kve)
        try:
            mg = _mag_at(p, kre_box)
            kern["magnetised_roots"] = {"gamma": mg["gamma"], "wr_exb": None if mg["wr"] is None else mg["wr"] - mg["kve"],
                                        "roots": mg["roots"], "complete": mg["complete"]}
        except Exception as exc:                       # noqa: BLE001  recorded, not fatal: a cross-check only
            kern["magnetised_roots"] = {"error": f"{type(exc).__name__}: {exc}"}
    elif how == "mag_fixed":
        # T-153: magnetised ions with the box's switches through T-151's search (T-149 stage-L rules, widening span,
        # 120 s CPU cap per search, best root polished); the unmagnetised fastest root alongside for information
        t151 = _t151()
        b_box = kre_box * math.sqrt(2.0)
        rec = t151.search_mag(p, b_box)
        kve = rec.get("kVE_over_Om")
        pol = rec.get("polish") or {}
        if rec["roots"]:
            g_m = pol.get("gamma_polished_over_Om", rec["roots"][0]["gamma_over_Om"]) if pol.get("converged") \
                else rec["roots"][0]["gamma_over_Om"]
            w_m = pol.get("wr_polished_over_Om", rec["roots"][0]["wr_over_Om"]) if pol.get("converged") \
                else rec["roots"][0]["wr_over_Om"]
        else:
            g_m = w_m = None
        kern.update(method="magnetised (T-151 search_mag: T-149 stage-L rules, 120 s CPU cap, polished)",
                    gamma=g_m, wr_exb=None if w_m is None else w_m - kve, kve=kve, capped=bool(rec.get("capped")),
                    complete=rec.get("complete"), search_cpu_s=rec.get("cpu_seconds"),
                    roots=[[r["gamma_over_Om"], r["wr_over_Om"] - kve] for r in rec["roots"][:6]],
                    polish=pol, span_attempts=rec.get("span_attempts"))
        try:
            import dataclasses
            pu = dataclasses.replace(p, ions="unmagnetised")
            ru = t151.search_unmag(pu, b_box)
            if ru["roots"]:
                kern["unmagnetised"] = {"gamma": ru["roots"][0]["gamma_over_Om"],
                                        "wr_exb": ru["roots"][0]["wr_over_Om"] - kve}
        except Exception as exc:                       # noqa: BLE001  information only
            kern["unmagnetised"] = {"error": f"{type(exc).__name__}: {exc}"}
    else:
        mg = _mag_at(p, kre_box)
        kern.update(method="magnetised_roots (T-144 rules)", gamma=mg["gamma"],
                    wr_exb=None if mg["wr"] is None else mg["wr"] - mg["kve"], kve=mg["kve"], roots=mg["roots"],
                    complete=mg["complete"], span_kVE=mg["span_kVE"])
        if band is not None:
            kern["band_scan_krhoi_gamma"] = band
    kern["seconds"] = time.perf_counter() - t_k0
    es = None
    if spec.get("es_ref") and spec["es_ref"] in recs:
        e = recs.get(spec["es_ref"])
        es = {"key": spec["es_ref"], "gamma_peak": e["gamma_peak"], "kre_peak": e["kre_peak"]}
        if how == "fixed":
            v = recs.get(f"KP|{spec['es_ref'][2:]}|{round(kre_box, 5):.5f}")
            es["gamma_at_box_k"] = None if v is None else v[0]
    g_k = kern["gamma"]
    w_k = kern["wr_exb"]
    if spec["gate"] == "below":
        e = recs.get(spec["kref"])
        g_run = e["gamma_peak"]                        # run length from the electrostatic growth at this k
    else:
        g_run = g_k if g_k is not None else 0.0
    g_run = max(g_run, 0.02)
    T = spec.get("t_mult", 1.0) * (14.0 if spec["linear"] else 10.0) / g_run
    dt_lh = float(spec.get("dt_lh", 0.2))
    n_mk = int(spec.get("n_markers", 65536))           # markers per species (discriminator runs: more)
    n_el = int(spec.get("n_ele", n_mk))                # electrons alone (chair 21:35: resonance sampling)
    dt = dt_lh / math.sqrt(M_D)
    n_steps = int(math.ceil(T / dt))
    mode = (0, n_wave)
    # diagnostic spacing: at most T/400, and since 20:10 (chair's Job 1) also at most 0.3 / max(1, |omega|) so the
    # mode's phase is sampled without aliasing (earlier units used T/400 alone: at k rho_e 0.35, d 0.3 that was
    # 1.27 / Omega_i, and the kernel root at omega -5.98 aliased to -5.98 + 2 pi/1.27 = -1.04)
    w_abs = max(1.0, abs(w_k) if w_k is not None else 1.0)
    de = max(1, int(min(n_steps // 400, (0.3 / w_abs) / dt)))
    cfg = B.BoxConfig(lx=L, ly=L, nx=32, ny=32, n_ion=n_mk, n_ele=n_el, t_end=T, dt_lh=dt_lh,
                      linear=spec["linear"], modes=(mode,), seed_mode=mode,
                      seed_amp=1e-6 if spec["linear"] else 1e-8, diag_every=de,
                      track_modes=(mode,), em=spec["em"], ion_grad_b=spec["igb"], eta_e=eta_e, eta_i=eta_i,
                      ion_orbit=spec.get("ion_orbit", "true"), rng_seed=int(spec.get("rng_seed", 1)),
                      grid_fp32=bool(spec.get("grid_fp32", False)), ripple_diag=bool(spec.get("ripple_diag", False)),
                      d=d, tau=tau, beta=beta, sigma=sigma, mass_ratio=M_D)
    res = ctx["run"](cfg)
    z = res.modes[mode]
    ctx["save_mode"](res.t, z)
    poisson = None
    if "ripple" in res.extra:
        # T-153 unit check over the fit window: (dn_i - dn_e)/n_0 against k^2 lambda_De^2 e phi / T_e for the seeded
        # mode, with the electron particle density (deposit + polarisation + db term) and with the deposit alone
        rp = res.extra["ripple"]
        k2l2 = rp["k2lambda2_modes"][0]
        s_m = rp["shape_modes"][0]                     # felt field = S phi_grid (the solve divides by S^2)
        selp = (res.t >= 0.5 * T) & (np.abs(z) > 0)
        ni_m, ne_m, ng_m = (np.asarray(rp[k_])[:, 0] for k_ in ("nmi", "nme", "nmg"))
        pois = k2l2 * s_m * z / tau
        r_part = (ni_m - ne_m)[selp] / pois[selp]
        r_dep = (ni_m - ng_m)[selp] / pois[selp]
        poisson = {"k2_lambda_De2": k2l2, "sigma": sigma, "relation": "(dn_i - dn_e)/n_0 = k^2 lambda_De^2 S e phi_grid/T_e",
                   "ratio_particle_density": {"median_re": float(np.median(r_part.real)),
                                              "max_abs_minus_1": float(np.max(np.abs(r_part - 1.0)))},
                   "ratio_deposit_only": {"median_re": float(np.median(r_dep.real)),
                                          "max_abs_minus_1": float(np.max(np.abs(r_dep - 1.0)))},
                   "dn_e_over_ephi_Te_median": float(np.median(np.abs(ne_m[selp]) / (s_m * np.abs(z[selp]) / tau))),
                   "shape_factor_mode": s_m,
                   "dn_i_over_dn_e_median": float(np.median(np.abs(ni_m[selp]) / np.abs(ne_m[selp]))),
                   "pass_5pc": bool(abs(float(np.median(r_part.real)) - 1.0) < 0.05)}
    wr, g, resid = B.fit_mode(res.t, z, 0.5 * T, T)
    late = {}
    if spec.get("pencil"):
        w3, g3, r3 = B.fit_mode(res.t, z, 2.0 * T / 3.0, T)
        late = {"last_third_fit": {"gamma": g3, "wr": w3, "ln_resid": r3, "window": [2.0 * T / 3.0, T]},
                "pencil": {"from_T_over_3": _pencil(res.t, z, T / 3.0, T),
                           "last_third": _pencil(res.t, z, 2.0 * T / 3.0, T)}}
    sel = res.t >= 0.5 * T
    gi, ge = res.gamma_i[sel], res.gamma_e[sel]
    row = {"point": name, "switches": {"em": spec["em"], "ion_grad_b": spec["igb"], "eta_e": eta_e, "eta_i": eta_i},
           "linear": spec["linear"], "k_how": list(spec["k"]), "kre_box": kre_box, "krhoi_box": k_box, "box_L": L,
           "n_wave": n_wave, "nx": 32, "markers_per_species": n_mk, "n_ele": n_el, "T": T, "dt_lh": dt_lh,
           "fit_window": [0.5 * T, T], "kernel": kern, "kernel_gamma": g_k, "kernel_wr_exb": w_k,
           "box_gamma": g, "box_wr": wr, "ln_resid": resid,
           "gamma_ratio": None if not g_k else g / g_k, "wr_ratio": None if not w_k else wr / w_k,
           "flux_e_over_i_fit_window": float(np.mean(ge) / np.mean(gi)) if np.mean(gi) != 0 else None,
           "flux_e_over_i_end": float(res.gamma_e[-1] / res.gamma_i[-1]) if res.gamma_i[-1] != 0 else None,
           "phi_end_Ti": float(abs(z[-1])), "mean_ring_points": res.extra["mean_ring_points"],
           "wall_s": res.wall_seconds, "marker_steps_per_s": res.marker_steps_per_second}
    row.update(late)
    row["diag_dt"] = de * dt
    if poisson is not None:
        row["poisson_check"] = poisson
    if es is not None:
        row["kernel_es"] = es
        if g_k is not None and how == "peak":
            row["kernel_em_over_es_peak"] = g_k / es["gamma_peak"]
    if spec["em"] and "db_modes" in res.extra:
        zb = res.extra["db_modes"][mode]
        row["db_over_ephi_Te_end"] = float(abs(zb[-1]) / (abs(z[-1]) / tau)) if abs(z[-1]) > 0 else None
    if spec["gate"] == "ix":
        # T-153 gate: growth within 5 %, frequency within 2 % of the magnetised kernel at the box wavenumber
        row["tol_gamma"] = None if g_k is None else 0.05 * abs(g_k)
        row["tol_wr"] = None if w_k is None else 0.02 * abs(w_k)
        row["pass_gamma"] = bool(g_k is not None and abs(g - g_k) <= 0.05 * abs(g_k))
        row["pass_wr"] = bool(w_k is not None and abs(wr - w_k) <= 0.02 * abs(w_k))
        # kernel-reference fields, so the nonlinear unit of the fill can take this row as its reference
        row.update(kre_peak=kre_box, gamma_peak=g_k, wr_exb_peak=w_k, stable=bool(g_k is None or g_k <= 0.0))
    elif spec["gate"] == "below":
        row["tol_gamma"] = spec["limit"]
        row["pass_gamma"] = bool(g < spec["limit"])
        row["pass_wr"] = True
    elif spec["gate"] == "match_or_below" and (g_k is None or g_k < 0.002):
        row["tol_gamma"] = 0.002
        row["pass_gamma"] = bool(g < max(g_k or 0.0, 0.0) + 0.002)
        row["pass_wr"] = True
    else:
        tol = 0.03 * g_k if g_k >= 0.05 else 0.002
        row["tol_gamma"] = tol
        row["pass_gamma"] = bool(abs(g - g_k) <= tol)
        row["pass_wr"] = bool(w_k is not None and abs(wr - w_k) <= 0.05 * abs(w_k))
    row["pass"] = bool(row["pass_gamma"] and row["pass_wr"])
    row["diagnostic"] = bool(spec.get("diag"))        # not an acceptance gate
    row["ion_orbit"] = spec.get("ion_orbit", "true")
    if spec.get("grid_fp32"):
        row["grid_fp32"] = True
    if spec["igb"]:
        row["ion_weight"] = "d [1 + eta_i (v^2/2 - 1)] E_y + E . v (anchor x - xi; spec 86b689d)"
    return row


def run_speed2(spec, kref, ctx):
    """Marker-steps per second with each stage-2 switch, on the production box of S|d0.2 (10 wavelengths of the
    electrostatic peak, 128 markers per cell per species), 300 steps each, full code from a noise seed."""
    from opentrap import lhd_box2d as B
    name = spec["point"]
    d, tau, beta, sigma = POINTS[name]
    rho_e = math.sqrt(tau / M_D)
    kre = kref["kre_peak"]
    L = 10 * 2 * math.pi / (kre / rho_e)
    n = _grid_n(kre, 10, 1.5)
    nm = spec["ppc"] * n * n
    sets = [("off", {}), ("em", {"em": True}), ("ion_grad_b", {"ion_grad_b": True}),
            ("eta (1, 1)", {"eta_e": 1.0, "eta_i": 1.0}), ("em + ion_grad_b", {"em": True, "ion_grad_b": True}),
            ("em + ion_grad_b + eta (1, 1)", {"em": True, "ion_grad_b": True, "eta_e": 1.0, "eta_i": 1.0})]
    out = {"point": name, "nx": n, "box_L": L, "markers_per_species": nm, "steps": 300, "rates": {}}
    for i, (label, kw) in enumerate(sets):
        if ctx["should_stop"]():
            raise Paused()
        cfg = B.BoxConfig(lx=L, ly=L, nx=n, ny=n, n_ion=nm, n_ele=nm, t_end=300 * 0.2 / math.sqrt(M_D),
                          seed_noise=1e-3, diag_every=20, d=d, tau=tau, beta=beta, sigma=sigma, mass_ratio=M_D, **kw)
        B.run_box(cfg)                                   # first call compiles and captures; timed below
        res = B.run_box(cfg)
        out["rates"][label] = {"marker_steps_per_s": res.marker_steps_per_second, "wall_s": res.wall_seconds,
                               "mean_ring_points": res.extra["mean_ring_points"]}
        ctx["progress"]((i + 1) / len(sets))
    base = out["rates"]["off"]["marker_steps_per_s"]
    for v in out["rates"].values():
        v["relative_to_off"] = v["marker_steps_per_s"] / base
    return out


def run_nl2(spec, kref, ctx):
    """A small nonlinear check with the stage-2 switches (not a section-6 run): 4 wavelengths of the kernel peak of
    the model run, 32 x 32 cells, 64 markers per cell per species, noise seed, full code to t = 40/gamma (well into
    saturation).  Reports the electron against ion particle flux (the identity with em on) over the second half,
    and the spread of the ion variable xi at the end (chair, 2026-12-10: within a few thermal gyroradii)."""
    import numpy as np
    from opentrap import lhd_box2d as B
    name = spec["point"]
    d, tau, beta, sigma = POINTS[name]
    rho_e = math.sqrt(tau / M_D)
    kre, g_k = kref["kre_peak"], kref["gamma_peak"]
    L = 4 * 2 * math.pi / (kre / rho_e)
    T = 40.0 / g_k
    nm = 64 * 32 * 32
    n_steps = int(math.ceil(T / (0.2 / math.sqrt(M_D))))
    cfg = B.BoxConfig(lx=L, ly=L, nx=32, ny=32, n_ion=nm, n_ele=nm, t_end=T, seed_noise=1e-3,
                      diag_every=max(5, n_steps // 2000), track_modes=((0, 4),), em=spec["em"],
                      ion_grad_b=spec["igb"], d=d, tau=tau, beta=beta, sigma=sigma, mass_ratio=M_D)
    res = ctx["run"](cfg)
    sel = res.t >= 0.5 * T
    gi, ge = res.gamma_i[sel], res.gamma_e[sel]
    lp = B.linear_phase_growth(res.t, res.field_energy)
    row = {"point": name, "switches": {"em": spec["em"], "ion_grad_b": spec["igb"]}, "kre_peak": kre,
           "kernel_gamma_peak": g_k, "box_L": L, "nx": 32, "markers_per_species": nm, "T": T,
           "box_gamma_W_linear_phase": lp["gamma"], "t_peak": lp["t_peak"],
           "gamma_i_second_half": float(np.mean(gi)), "gamma_e_second_half": float(np.mean(ge)),
           "flux_e_over_i_second_half": float(np.mean(ge) / np.mean(gi)) if np.mean(gi) != 0 else None,
           "flux_rel_mismatch_max_abs": float(np.max(np.abs(ge - gi)) / max(np.max(np.abs(gi)), 1e-300)),
           "phi_rms_end": float(res.phi_rms[-1]), "w2_i_end": float(res.w2_i[-1]), "w2_e_end": float(res.w2_e[-1]),
           "wall_s": res.wall_seconds, "marker_steps_per_s": res.marker_steps_per_second}
    row["ion_weight"] = "d E_y + E . v (anchor x - xi; spec 86b689d)"
    for k_ in ("xi_min", "xi_max", "xi_rms"):
        if k_ in res.extra:
            row[k_] = res.extra[k_]
    if "db_rms" in res.extra:
        row["db_rms_end"] = float(res.extra["db_rms"][-1])
    ctx["save_series"](res)
    return row


def _muller(f, z0, z1, z2, tol=1e-12, max_iter=80):
    """Muller's method for an analytic f: (root, iterations, |f(root)|, converged)."""
    f0, f1, f2 = f(z0), f(z1), f(z2)
    for it in range(1, max_iter + 1):
        h1, h2 = z1 - z0, z2 - z1
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1)
        b = a * h2 + d2
        disc = (b * b - 4.0 * f2 * a) ** 0.5
        den = b + disc if abs(b + disc) >= abs(b - disc) else b - disc
        dz = -2.0 * f2 / den
        z0, z1, z2 = z1, z2, z2 + dz
        f0, f1, f2 = f1, f2, f(z2)
        if abs(dz) <= tol * max(abs(z2), 1e-300):
            return z2, it, abs(f2), True
    return z2, max_iter, abs(f2), False


def run_rootcheck(spec, kref, ctx):
    """Step 3 of the chair's 19:20 message: evaluate the kernel's dispersion function at the box's complex frequency
    (frame shift applied) of an earlier unit, polish a root from there (Muller), and search a narrow rectangle
    around it with magnetised_roots at low floors."""
    from opentrap import disp_lhd as L
    r = ctx["records"].get(spec["from_unit"])
    p = _layer2(spec["point"], spec["em"], spec["igb"])
    kre = r["kre_box"]
    b = kre * math.sqrt(2.0)
    om = p.omega_ci
    kve = p.k_ve(b) / om                                         # Omega_i
    # "seed": a box component (omega_ExB, gamma) to test instead of the unit's half-window fit
    s_wr, s_g = spec.get("seed") or (r["box_wr"], r["box_gamma"])
    w_box = complex(s_wr + kve, s_g)                             # kernel frame, Omega_i
    f = lambda z: L.dispersion(p, b, z)                          # noqa: E731  (z in the kernel's units)
    z0 = w_box * om
    # scale of D: its value at the kernel's listed root's real frequency, one growth rate up
    lst = r["kernel"].get("magnetised_roots", {}).get("roots") or r["kernel"].get("roots") or []
    out = {"from_unit": spec["from_unit"], "kre": kre, "krhoi": kre / math.sqrt(p.tau / M_D), "kve": kve,
           "box_omega_exb": [s_wr, s_g], "D_at_box_omega": [f(z0).real, f(z0).imag],
           "abs_D_at_box_omega": abs(f(z0)), "kernel_listed_roots_exb": lst}
    if lst:
        zr = complex(lst[0][1] + kve, lst[0][0] + abs(lst[0][0])) * om
        out["abs_D_near_listed_root_for_scale"] = abs(f(zr))
    root, it, fr, ok = _muller(f, z0, z0 * (1 + 1e-3), z0 * (1 - 1e-3) + 1e-3j * abs(z0))
    out["muller"] = {"converged": ok, "iterations": it, "abs_D": fr, "gamma": root.imag / om,
                     "omega_exb": root.real / om - kve, "distance_from_box_omega_Om": abs(root / om - w_box)}
    # magnetised_roots on a narrow span around the box frequency, all floors low, deep search on
    re_lo, re_hi = (w_box.real - 0.3) / kve, (w_box.real + 0.3) / kve
    try:
        ms = L.magnetised_roots(p, b, harmonic_floor=1e-4, deep=True, stage_floors=(0.01,),
                                re_span=(re_lo, re_hi))
        out["narrow_search"] = {"re_span_kVE": [re_lo, re_hi], "complete": bool(ms.complete),
                                "roots_exb": [[z.imag / om, z.real / om - kve] for z in
                                              sorted(ms.roots, key=lambda z: -z.imag)]}
    except Exception as exc:                                     # noqa: BLE001  recorded
        out["narrow_search"] = {"error": f"{type(exc).__name__}: {exc}"}
    return out


RUNNERS = {"acc": run_acc, "noise": run_noise, "cpu_gpu": run_cpu_gpu, "nl": run_nl, "acc2": run_acc2,
           "speed2": run_speed2, "nl2": run_nl2, "rootcheck": run_rootcheck}


# ------------------------------------------------------------------------------------------------
# output
# ------------------------------------------------------------------------------------------------

def compile_out(ckpt, out_path, units, ppc):
    kern, rows = {}, {}
    for key, _, spec in units:
        if key not in ckpt:
            continue
        v = ckpt.get(key)
        if spec["kind"] == "kernel":
            slim = {kk: vv for kk, vv in v.items() if kk != "curve"}
            slim["curve_kre_gamma"] = [[c[0], c[1]] for c in v.get("curve", [])]
            kern[key] = slim
        else:
            v = dict(v)
            if spec["kind"] == "nl" and "box_gamma_band" not in v and "box_gamma_linear" in v:
                # rows from before check 4: their box_gamma_linear was the band fit; no single-mode growth on file
                v["box_gamma_band"] = v.pop("box_gamma_linear")
                v["box_gamma_linear"] = v.get("box_gamma_mode")
            if spec.get("archived"):
                v["ion_weight"] = ("d [1 + eta_i (v^2/2 - 1)] (1 - eps xi) E_y + E . v (spec e7a970f, build 1028785; "
                                   "superseded by 86b689d)")
                v["superseded"] = True
            rows[key] = v
    out = {"what": "T-145 local 2D delta-f box (opentrap.lhd_box2d) against disp_lhd: P4 noise diagnostics, "
                   "stage-2 acceptance (rows A2|..., notes/t145_stage2_spec.md section 5: em, ion_grad_b, eta switches), "
                   "acceptance, Drake-Guzdar-Huba case and production saturation runs; stage-2 runs 2a (rows S2|..., em + "
                   "ion grad-B, with their linear yardstick units S2|...|lin)",
           "units": "length rho_i, time 1/Omega_i, D in rho_i^2 Omega_i, frequencies in the E x B frame (kernel's "
                    "omega - k V_E) for k_y > 0; phi_rms_eTe = rms e phi / T_e; rates are amplitude rates",
           "flux_identity": "Gamma_i = Gamma_e holds to round-off at every diagnostic: with CIC deposit and gather "
                            "sum_p w_p E_y(x_p) = sum_grid E_y n, and sum_grid E_y (n_i - n_e) = sum_k i k_y |phi_k|^2 "
                            "/ G_k = 0 for the real, even response G; the mismatch is an identity of the model, not a test",
           "model": "electrostatic, uniform T, flute, local; ions full orbits (RK4), electron guiding centres with "
                    "ring gyro-average and grad-B drift; kernel reference em=False, magnetised ions, ion_grad_b=False",
           "production_markers_per_cell": ppc,
           "p4_verdict": p4_verdict(ckpt, ppc),
           "kernel": kern, "rows": rows}
    tmp = out_path.with_suffix(f".{os.getpid()}.tmp")       # per process: a kernel and a box job may both write
    tmp.write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    for i in range(20):
        try:
            tmp.replace(out_path)
            break
        except PermissionError:                             # the other job is replacing it at this moment
            time.sleep(0.25)
    else:
        tmp.unlink(missing_ok=True)


# ------------------------------------------------------------------------------------------------
# main
# ------------------------------------------------------------------------------------------------

def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="p4diag", help="comma-separated stages from " + ", ".join(STAGES))
    ap.add_argument("--only", default="", help="comma-separated unit keys to run (optional units need this)")
    ap.add_argument("--ppc", type=int, default=128, help="markers per cell per species in drake and production")
    ap.add_argument("--fresh", action="store_true")
    ap.add_argument("--redo", default="", help="comma-separated unit keys to run again (their new rows supersede the old)")
    args = ap.parse_args(argv)
    import numpy as np
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter, lower_priority, strip_fresh_flag
    from opentrap import lhd_box2d as B
    lower_priority("idle")
    stages = [s for s in args.stage.split(",") if s]
    for s in stages:
        if s not in STAGES:
            raise SystemExit(f"unknown stage {s!r}")
    only = [s for s in args.only.split(",") if s]
    out_path = ROOT / "findings" / "t145_lhd_box.json"
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    snap_dir = ROOT / "logs" / "t145_snapshots"
    series_dir = ROOT / "logs" / "t145_series"
    snap_dir.mkdir(parents=True, exist_ok=True)
    series_dir.mkdir(parents=True, exist_ok=True)
    kern_path = out_path.with_suffix(".kernel.jsonl")
    header = {"script": "t145_lhd_box", "version": VERSION}
    # one writer per file, so a CPU kernel job and a GPU box job can run side by side: the kernel stage appends
    # to the kernel file and only reads the main one; box stages append to the main file and only read the
    # kernel file (kernel references from before the split are in the main file)
    if "kernel" in args.stage.split(","):
        own = JsonlCheckpoint(kern_path, header, fresh=args.fresh)
        other_path = ckpt_path
    else:
        own = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
        other_path = kern_path
    for _k in filter(None, args.redo.split(",")):          # run again; the later line wins on every load
        own.records.pop(_k, None)
    ckpt = Records(own.records, read_jsonl(other_path))

    def all_records():
        return Records(read_jsonl(ckpt_path), read_jsonl(kern_path))

    pause = PauseRequest(out_path.with_suffix(".pause"))
    units_all = all_units(args.ppc)

    def selected(key, stage, spec):
        if stage not in stages:
            return False
        if only:
            return key in only
        return not spec.get("optional", False)

    units = [(k, s, sp) for k, s, sp in units_all if selected(k, s, sp)]
    if "kernel" in stages and len(stages) > 1:
        raise SystemExit("the kernel stage is CPU only: run it as its own job (--slot cpu), not with box stages")
    # box stages need their kernel references on file (made by the kernel stage)
    missing = sorted({kernel_key_for(sp) for k, st, sp in units
                      if sp["kind"] != "kernel" and k not in ckpt and kernel_key_for(sp) is not None
                      and kernel_key_for(sp) not in ckpt})
    if missing:
        msg = ("kernel references missing: " + ", ".join(missing) + ". Run first: scripts/launch.py --slot cpu ... "
               "-- scripts/t145_lhd_box.py --stage kernel --only " + ",".join(missing))
        print(msg, flush=True)
        return 6
    reporter = RunReporter(
        title=f"T-145 drift-wave box: {', '.join(stages)}", kind="generic", uses_gpu="kernel" not in stages,
        resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"t145_lhd_box:{args.stage}:{args.only}", workers=1, workers_max=1, fresh=args.fresh)

    def weight(spec):
        if spec["kind"] == "kernel":
            return 3.0
        if "weight" in spec:
            return float(spec["weight"])
        if spec["kind"] == "nl":
            return 30.0 * spec.get("ppc", 128) / 128.0 * (4.0 if spec.get("n_wave", 10) == 20 else 1.0)
        if spec["kind"] == "noise":
            return spec["T"] / 100.0 * spec["ppc"] / 32.0
        return 1.0

    # Progress inside a unit (chair, 2026-12-10 17:25).  RunReporter counts finished units and has no
    # within-unit field, so each unit is planned as n_ticks(spec) sub-units "<key>#001".. carrying its weight in
    # equal parts, and the ticks are marked done as the unit advances: a box run by simulated time over its planned
    # end, a kernel unit by wavenumbers done over wavenumbers planned.  The checkpoint still holds whole units.
    def n_ticks(spec):
        if spec["kind"] == "kernel":
            tau = POINTS[spec["spec"][0]][1]
            n_coarse = 31 if tau >= 0.5 else 16          # kernel_unit's coarse grid, then 6 refinement points
            return n_coarse + 6
        return 100 if spec["kind"] in ("nl", "noise") else 20

    def ticks(key, spec):
        return [f"{key}#{i:03d}" for i in range(1, n_ticks(spec) + 1)]

    reporter.plan([Phase(s, keys=[tk for k, st, sp in units if st == s for tk in ticks(k, sp)],
                         weights=[weight(sp) / n_ticks(sp) for k, st, sp in units if st == s
                                  for _ in range(n_ticks(sp))], weights_quality="prior")
                   for s in stages if any(st == s for _, st, _ in units)])
    for k, st, sp in units:
        if k in ckpt:
            for tk in ticks(k, sp):
                reporter.unit_done(st, tk, already=True, flush=False)
    reporter.flush()

    class UnitProgress:
        """Marks a unit's ticks done as its fraction advances (never backwards; the last one at the end)."""

        def __init__(self, stage, key, spec):
            self.stage, self.keys, self.done = stage, ticks(key, spec), 0
            reporter.unit_started(stage, self.keys[0])

        def to(self, frac):
            target = min(len(self.keys) - 1, int(max(0.0, frac) * len(self.keys)))
            while self.done < target:
                reporter.unit_done(self.stage, self.keys[self.done], flush=False)
                self.done += 1
                reporter.unit_started(self.stage, self.keys[self.done])      # writes status.json

        def finish(self):
            while self.done < len(self.keys):
                reporter.unit_done(self.stage, self.keys[self.done], flush=False)
                self.done += 1
            reporter.flush()
    print(f"stages {stages}; {len(units)} units, {sum(k not in ckpt for k, _, _ in units)} to do", flush=True)

    def pause_wanted():
        return pause.requested() or reporter.control().pause

    def make_ctx(key, prog, spec):
        safe = key.replace("|", "_").replace("/", "-")
        snap = snap_dir / (safe + ".npz")

        def run(cfg, finish_rule=None, planned_end=None):
            def progress(info):
                t_plan = planned_end(info) if planned_end is not None else cfg.t_end
                prog.to(info["t"] / max(t_plan, 1e-12))
                reporter.set_activity(f"{key}: t = {info['t']:.1f} of about {t_plan:.0f} (cap {cfg.t_end:.0f}), "
                                      f"phi_rms = {info['phi_rms']:.2e}, <w2_i> = {info['w2_i']:.1e}")
                if pause_wanted():
                    return "pause"
                if finish_rule is not None and finish_rule(info["hist"]):
                    return "finish"
                return None

            hooks = {}
            if spec.get("matched_start"):
                from t169_start import MatchedStart
                start = MatchedStart(ROOT, cfg, spec["ppc"], ckpt, pause_wanted, Paused)
                reporter.set_activity(f"{key}: checking prescribed GPU fields against T-168")
                hooks = dict(prepare_markers=start.prepare, check_initial=start.verify)
            res = B.run_box(cfg, progress=progress, progress_every_s=20.0, snapshot=snap, **hooks)
            if hooks:
                res.extra["matched_start"] = start.record
            if not res.complete and snap.exists():
                raise Paused()
            return res

        def save_series(res):
            stride = max(1, len(res.t) // 1500)
            more = {}                                         # stage-2 series (em): db rms, the db flux parts
            for nm_, k_ in (("dbr", "db_rms"), ("geb", "gamma_e_db"), ("qeb", "q_e_db")):
                v = res.extra.get(k_)
                if v is not None and len(v) == len(res.t):
                    more[nm_] = v[::stride]
            rp = res.extra.get("ripple")                     # T-153: density ripple series and spectra
            if rp is not None:
                for k_ in ("rne", "rnew", "rni", "rniw", "rneg", "kse", "ksi", "kyse", "kysi"):
                    more["rip_" + k_] = np.asarray(rp[k_])[::stride]
                more["rip_kb"] = np.asarray(rp["k_bins"])
                more["rip_ky"] = np.asarray(rp["ky"])
            np.savez_compressed(series_dir / (safe + ".npz"),
                                t=res.t[::stride], W=res.field_energy[::stride], phi=res.phi_rms[::stride],
                                dn=res.dn_rms[::stride], gi=res.gamma_i[::stride], ge=res.gamma_e[::stride],
                                qi=res.q_i[::stride], qe=res.q_e[::stride], w2i=res.w2_i[::stride],
                                w2e=res.w2_e[::stride], kys=res.ky_spectrum[::stride], ky=res.ky,
                                ks=res.k_spectrum[::stride], kb=res.k_bins, **more)
        def save_mode(t, z):
            np.savez_compressed(series_dir / (safe + "_mode.npz"), t=t, z=z)

        return {"run": run, "save_series": save_series, "records": all_records(), "should_stop": pause_wanted,
                "progress": prog.to, "save_mode": save_mode}

    stopped = None
    failed_accept2 = []
    failed_acceptance = [k for k, st, sp in units_all
                         if st == "accept" and sp["kind"] != "kernel" and k in ckpt and not ckpt.get(k).get("pass", False)]
    try:
        for key, stage, spec in units:
            if key in ckpt:
                continue
            if stage in ("drake", "prod") and failed_acceptance:
                print(f"acceptance failed ({failed_acceptance}); not running {key}", flush=True)
                continue
            if spec.get("archived"):                 # superseded rows on file: never run again
                continue
            if pause_wanted():
                stopped = "paused"
                break
            prog = UnitProgress(stage, key, spec)
            t0 = time.perf_counter()
            try:
                if spec["kind"] == "kernel":
                    reporter.set_activity(f"{key}: kernel scan")
                    n_pts = {"n": 0}

                    def point_cache(kre, fn, _key=key, _prog=prog, _n=n_pts):
                        pk = f"KP|{_key[2:]}|{kre:.5f}"
                        if pk in ckpt:
                            val = tuple(ckpt.get(pk))
                        else:
                            val = fn()
                            own.append(pk, list(val))
                            reporter.set_activity(f"{_key}: kernel scan, k rho_e = {kre:.4f} done")
                        _n["n"] += 1
                        _prog.to(_n["n"] / len(_prog.keys))
                        return val
                    row = kernel_unit(spec["spec"], pause_wanted, point_cache)
                else:
                    kref = ckpt.get(kernel_key_for(spec))
                    if spec["kind"] in ("acc", "nl", "cpu_gpu") and kref.get("stable"):
                        print(f"{key}: kernel finds no growing root, skipped", flush=True)
                        prog.finish()
                        continue
                    row = RUNNERS[spec["kind"]](spec, kref, make_ctx(key, prog, spec))
            except Paused:
                stopped = "paused"
                break
            row["unit_seconds"] = time.perf_counter() - t0
            own.append(key, row)
            prog.finish()
            print(key, json.dumps({k: v for k, v in row.items() if not isinstance(v, (list, dict))}, default=float),
                  flush=True)
            if stage == "accept2" and "pass" in row and not row["pass"] and not spec.get("diag"):
                failed_accept2.append(key)
            if stage == "accept" and spec["kind"] != "kernel" and not row.get("pass", False):
                failed_acceptance.append(key)
            compile_out(all_records(), out_path, units_all, args.ppc)
    except BaseException as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    compile_out(all_records(), out_path, units_all, args.ppc)
    if stopped:
        reporter.close(state="paused", message="re-run the same command to continue")
        return 3
    if failed_accept2:
        reporter.close(state="finished", message=f"STAGE-2 ACCEPTANCE FAILED: {failed_accept2}")
        return 5
    if failed_acceptance and any(s in stages for s in ("accept", "drake", "prod")):
        reporter.close(state="finished", message=f"ACCEPTANCE FAILED: {failed_acceptance}")
        return 5
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print("finished", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
