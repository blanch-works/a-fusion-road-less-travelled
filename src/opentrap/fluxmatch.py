"""Flux-matched shell model (T-141; Council 13 Round 2, result point 1).

A slab edge layer, x outward.  At a fixed particle (heat) flux the density profile settles where the local
transport carries exactly that flux at every radius; the shell thickness follows by integration.

Symbols (SI):
  u = B / B_v in (0, 1);  pressure balance p / p_0 = 1 - u^2;  beta = (1 - u^2) / u^2.
  constant eta = d ln T / d ln n:  n / n_0 = (p / p_0)^(1/(1+eta)),  T / T_0 = (p / p_0)^(eta/(1+eta)) = (n/n_0)^eta.
  rho_i = rho_i0 sqrt(T/T_0) / u;  Omega_i = Omega_i0 u;  Omega_i rho_i^2 = Omega_i0 rho_i0^2 (T/T_0) / u.
  d_n = rho_i |dn/dx| / n (density-gradient drift);  d_p = (1 + eta) d_n (pressure-gradient drift).
  D_turb = f (gamma_eff/Omega_i) Omega_i rho_i^2 / (k rho_i)^2   ("mix");  stiff = mix * min(gamma_eff/Omega_i, 1)^2;
  empirical D_turb = C d^2 (T/T_0)/u m^2/s with C = 600 (no map).
  shear: gamma_eff / Omega_i0 = max(0, (gamma/Omega_i) u - omega_s/Omega_i0).
  chi_cl = 2.0e-3 (n/n_0) / (u^2 sqrt(T/T_0)) m^2/s;  particle floor "flat" 0.005, "beta" 2.0e-3 beta, or "none" 0.
  heat-flux condition:  3 T_0 Gamma_0 (a / 1 m) = n T (d_n / rho_i) [(3 + 2 eta)(D_turb + D_floor) + 2 eta chi_cl];
  thickness x = integral of rho_i / d_n d ln n from p/p_0 = 0.8 outward to n_s.

Growth maps gamma/Omega_i (d, beta) and k rho_i at the peak: bilinear in (log d, log beta) of log gamma (and of k),
power-law extrapolation in d off the grid (flagged; held flat where the end slope is negative), beta clamped to
the grid (flagged), no-root cells gamma = 1e-30, k at a no-root cell = 30 (the chair's check convention).  Pure functions; nothing runs at import.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
import json
import math
import time
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------------------------- reference values
RHO_I0 = 7.1e-3                       # m
OMEGA_I0 = 2.4e8                      # s^-1
OMRHO2 = OMEGA_I0 * RHO_I0 ** 2       # Omega_i0 rho_i0^2, m^2/s (1.21e4)
N0 = 5.0e20                           # m^-3
T0_KEV = 60.0
GAMMA0 = 4.5e19                       # m^-2 s^-1 at a = 1 m
SHELL_RHO0 = 31.5                     # proton-sized shell, rho_i0
SHELL_M = SHELL_RHO0 * RHO_I0         # 0.224 m (the brief rounds to 0.222)
P_START = 0.8                         # p / p_0 where the integral starts (beta 4)
P_BETA_HALF = 1.0 / 3.0               # p / p_0 at beta 0.5
G_NONE = 1e-30                        # growth assigned to a cell with no root
K_DEFAULT = 30.0                      # k rho_i at a no-root cell
MASS_RATIO_D = 3670.4829654           # m_D / m_e (as disp_lhd.MASS_RATIO_D)
C_EMPIRICAL = 600.0                   # m^2/s, empirical D = C d^2 (T/T_0)/u

# source codes of map cells (bit flags so a mixture of corners can be ORed)
SRC_PRIMARY = 0
SRC_E_SIGMA2 = 1          # stage E at sigma 2 standing in for stage L
SRC_MODEL_A = 2           # model (a) standing in (not run: outside the first-order range)
SRC_NONE_FOUND = 4        # none found: gamma 0 or the missed-growth bound, per variant
SRC_NAMES = {SRC_E_SIGMA2: "stage E (sigma 2) fallback", SRC_MODEL_A: "model (a) fallback",
             SRC_NONE_FOUND: "none-found cell (gamma 0 or bound)"}


# ---------------------------------------------------------------------------------------------- growth maps
@dataclass
class GrowthMap:
    label: str
    betas: np.ndarray                  # ascending
    drifts: np.ndarray                 # ascending
    log_gamma: np.ndarray              # (n_beta, n_drift), log of gamma/Omega_i (G_NONE where no root)
    k_peak: np.ndarray                 # (n_beta, n_drift), k rho_i at the peak (K_DEFAULT where no root)
    source: np.ndarray                 # (n_beta, n_drift) int bit flags, SRC_*
    note: str = ""
    info: dict = field(default_factory=dict)

    def evaluate(self, d, beta, gamma_scale: float = 1.0):
        """gamma/Omega_i, k rho_i, d-extrapolated mask, beta-clamped mask, OR of corner source flags."""
        d = np.asarray(d, float)
        beta = np.asarray(beta, float)
        d, beta = np.broadcast_arrays(d, beta)
        ld = np.log(self.drifts)
        lb = np.log(self.betas)
        x = np.log(d)
        y = np.log(beta)
        nd, nb = len(ld), len(lb)
        j = np.clip(np.searchsorted(ld, x) - 1, 0, nd - 2)
        t = (x - ld[j]) / (ld[j + 1] - ld[j])              # unclipped: power-law extrapolation off the grid
        tk = np.clip(t, 0.0, 1.0)                           # k held at the end value off the grid
        if nb == 1:
            i = np.zeros_like(j)
            s = np.zeros_like(t)
            i1 = i
        else:
            i = np.clip(np.searchsorted(lb, y) - 1, 0, nb - 2)
            s = np.clip((y - lb[i]) / (lb[i + 1] - lb[i]), 0.0, 1.0)
            i1 = i + 1
        L, K, S = self.log_gamma, self.k_peak, self.source
        # power-law extrapolation off the d grid, but never growth that rises as the gradient falls (or falls as it
        # rises): where a row's end segment slopes down, hold the end value (guards bound-valued edge cells)
        t0 = np.where(L[i, j + 1] < L[i, j], tk, t)
        t1 = np.where(L[i1, j + 1] < L[i1, j], tk, t)
        lg = ((1 - s) * ((1 - t0) * L[i, j] + t0 * L[i, j + 1]) + s * ((1 - t1) * L[i1, j] + t1 * L[i1, j + 1]))
        kk = ((1 - s) * ((1 - tk) * K[i, j] + tk * K[i, j + 1]) + s * ((1 - tk) * K[i1, j] + tk * K[i1, j + 1]))
        w00, w01, w10, w11 = (1 - s) * (1 - tk), (1 - s) * tk, s * (1 - tk), s * tk
        src = np.zeros(lg.shape, dtype=np.int64)
        for w, ii, jj in ((w00, i, j), (w01, i, j + 1), (w10, i1, j), (w11, i1, j + 1)):
            src |= np.where(w > 0, S[ii, jj], 0)
        extrap = (x < ld[0] - 1e-12) | (x > ld[-1] + 1e-12)
        clamped = (y < lb[0] - 1e-12) | (y > lb[-1] + 1e-12)
        return gamma_scale * np.exp(lg), kk, extrap, clamped, src


def read_json_retry(path, tries: int = 5, wait_s: float = 1.0) -> dict:
    """Read a JSON file another process may be rewriting (retry on a partial read)."""
    last = None
    for _ in range(tries):
        try:
            return json.loads(Path(path).read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError) as exc:          # pragma: no cover - timing dependent
            last = exc
            time.sleep(wait_s)
    raise last


def _from_cells(label, betas, drifts, cells, note="", info=None) -> GrowthMap:
    """cells[(beta, drift)] = (gamma or None, k or None, source flag)."""
    betas = np.array(sorted(betas), float)
    drifts = np.array(sorted(drifts), float)
    lg = np.full((len(betas), len(drifts)), math.log(G_NONE))
    kk = np.full_like(lg, K_DEFAULT)
    src = np.zeros(lg.shape, dtype=np.int64)
    for a, b in enumerate(betas):
        for c, d in enumerate(drifts):
            g, k, s = cells[(round(float(b), 9), round(float(d), 9))]
            if g is not None and g > 0:
                lg[a, c] = math.log(g)
                kk[a, c] = k if (k is not None and k > 0) else K_DEFAULT
            src[a, c] = s
    return GrowthMap(label, betas, drifts, lg, kk, src, note, info or {})


def load_model_a(path) -> GrowthMap:
    """Model (a), unmagnetised ions, at the layer's own sigma: rows with beta, drift, gamma_over_Om, k_rho_i_at_peak."""
    rows = read_json_retry(path)["rows"]
    cells = {}
    for r in rows:
        g = r.get("gamma_over_Om")
        cells[(round(r["beta"], 9), round(r["drift"], 9))] = (g if (g is not None and g > 0) else None,
                                                             r.get("k_rho_i_at_peak"), SRC_PRIMARY)
    return _from_cells("a", {r["beta"] for r in rows}, {r["drift"] for r in rows}, cells,
                       "model (a), unmagnetised ions, sigma = 2.15 beta")


def _none_value(bound, none_found: str):
    if none_found == "zero" or bound is None:
        return None
    return float(bound)


def load_stage_e(path, none_found: str = "zero") -> GrowthMap:
    """Model (b) stage E: sigma held at 2, rows beta = 2 beta_i (0.1, 0.3, 1, 2, 4).

    none_found: "zero" (no growth where nothing was found) or "bound" (the cell's missed-growth bound)."""
    E = read_json_retry(path)["stage_E_map"]
    kfac = math.sqrt(MASS_RATIO_D / 2.0)              # k rho_i = b sqrt(m_i / (2 m_e tau)), tau 1
    betas = [2.0 * bi for bi in E["rows_beta_i"]]
    cells = {}
    for a, beta in enumerate(betas):
        for c, d in enumerate(E["cols_drift"]):
            g = E["peak_gamma_over_Om"][a][c]
            if g is not None and g > 0:
                pb = E["peak_b"][a][c]
                cells[(round(beta, 9), round(d, 9))] = (g, None if pb is None else pb * kfac, SRC_PRIMARY)
            else:
                cells[(round(beta, 9), round(d, 9))] = (
                    _none_value(E["max_growth_possibly_missed"][a][c], none_found), None, SRC_NONE_FOUND)
    return _from_cells(f"b_E_{none_found}", betas, E["cols_drift"], cells,
                       "model (b) stage E, sigma fixed at 2 (not the layer's own 2.15 beta)")


def load_stage_l(path, model_a: GrowthMap, none_found: str = "zero") -> GrowthMap:
    """Model (b) at the layer's own sigma (stage L), cell by cell:

    - a run cell whose wavenumbers are all present (b_done == b_total): stage L (none found -> zero or bound);
    - a cell not run (outside the first-order range): model (a) at the same (beta, drift), flagged;
    - a cell still running: stage E at the same beta (sigma 2), flagged; a beta row with neither a finished L
      cell nor a stage E row is left out of the grid (log-beta interpolation across it), recorded in info.
    """
    data = read_json_retry(path)
    Lt = data["stage_L_magnetised_local_sigma"]
    E = data["stage_E_map"]
    kfac = math.sqrt(MASS_RATIO_D / 2.0)
    e_rows = {round(2.0 * bi, 9): a for a, bi in enumerate(E["rows_beta_i"])}
    e_cols = {round(d, 9): c for c, d in enumerate(E["cols_drift"])}
    a_lg = {(round(float(b), 9), round(float(d), 9)): (model_a.log_gamma[i, j], model_a.k_peak[i, j])
            for i, b in enumerate(model_a.betas) for j, d in enumerate(model_a.drifts)}
    cells, used_rows = {}, []
    counts = {"L_complete": 0, "L_none_found": 0, "E_fallback": 0, "E_fallback_none_found": 0,
              "model_a_not_run": 0, "running_no_E": 0}
    available = []
    for beta in Lt["rows_beta"]:
        rb = round(beta, 9)
        row, row_ok = {}, True
        for d in Lt["cols_drift"]:
            rd = round(d, 9)
            cell = Lt["cells"][f"beta {beta:g}, drift {d:g}"]
            if str(cell.get("status", "")).startswith("not run"):
                lg, k = a_lg[(rb, rd)]
                g = math.exp(lg)
                row[rd] = (g if g > G_NONE * 10 else None, k, SRC_MODEL_A)
                counts["model_a_not_run"] += 1
            elif cell.get("b_done") and cell.get("b_done") == cell.get("b_total"):
                available.append(f"beta {beta:g}, drift {d:g}")
                g = cell.get("peak_gamma_over_Om")
                if g is not None and g > 0:
                    row[rd] = (g, cell.get("peak_k_rho_i"), SRC_PRIMARY)
                    counts["L_complete"] += 1
                else:
                    row[rd] = (_none_value(cell.get("max_growth_possibly_missed"), none_found), None, SRC_NONE_FOUND)
                    counts["L_none_found"] += 1
            elif rb in e_rows:
                a, c = e_rows[rb], e_cols[rd]
                g = E["peak_gamma_over_Om"][a][c]
                if g is not None and g > 0:
                    pb = E["peak_b"][a][c]
                    row[rd] = (g, None if pb is None else pb * kfac, SRC_E_SIGMA2)
                    counts["E_fallback"] += 1
                else:
                    row[rd] = (_none_value(E["max_growth_possibly_missed"][a][c], none_found), None,
                               SRC_E_SIGMA2 | SRC_NONE_FOUND)
                    counts["E_fallback_none_found"] += 1
            else:
                row_ok = False
                counts["running_no_E"] += 1
        if row_ok:
            used_rows.append(beta)
            for rd, v in row.items():
                cells[(rb, rd)] = v
    info = {"rows_used": used_rows, "rows_left_out": [b for b in Lt["rows_beta"] if b not in used_rows],
            "cells_from_finished_L": available, "counts": counts}
    return _from_cells(f"b_L_{none_found}", used_rows, Lt["cols_drift"], cells,
                       "model (b) stage L (sigma 2.15 beta) where finished; stage E (sigma 2) and model (a) fallbacks",
                       info)


# ---------------------------------------------------------------------------------------------- local physics
def local_state(n, eta: float):
    """n = n/n_0 (array) -> dict of P = p/p_0, u, theta = T/T_0, beta, rho_i (m), chi_cl (m^2/s)."""
    n = np.asarray(n, float)
    P = n ** (1.0 + eta)
    u = np.sqrt(1.0 - P)
    theta = n ** eta
    beta = P / (1.0 - P)
    rho = RHO_I0 * np.sqrt(theta) / u
    chi = 2.0e-3 * n / (u * u * np.sqrt(theta))
    return {"n": n, "P": P, "u": u, "theta": theta, "beta": beta, "rho": rho, "chi": chi}


def d_floor(kind: str, beta):
    beta = np.asarray(beta, float)
    if kind == "flat":
        return np.full_like(beta, 0.005)
    if kind == "beta":
        return 2.0e-3 * beta
    if kind in ("none", "0", None):
        return np.zeros_like(beta)
    raise ValueError(f"unknown floor {kind!r}")


@dataclass(frozen=True)
class Rule:
    kind: str = "mix"                 # "mix", "stiff", "empirical", or "cd2" (D = C d^2 exactly; test use)
    f: float = 1.0
    k_fixed: float | None = None      # None: the map's own peak k
    omega_s: float = 0.0              # shear rate / Omega_i0
    C: float = C_EMPIRICAL            # for "empirical" and "cd2"

    @property
    def name(self) -> str:
        if self.kind == "empirical":
            return f"empirical C{self.C:g}"
        k = "peak" if self.k_fixed is None else f"k{self.k_fixed:g}"
        return f"{self.kind} f{self.f:g} {k}"


def d_turb(rule: Rule, gmap: GrowthMap | None, d_eval, st: dict, gamma_scale: float = 1.0):
    """Turbulent diffusivity (m^2/s) at drift d_eval (broadcast against the state arrays).

    Returns D, gamma/Omega_i (raw, map), gamma_eff/Omega_i (after shear), extrap, clamped, source."""
    u, theta, beta = st["u"], st["theta"], st["beta"]
    if rule.kind in ("empirical", "cd2"):
        D = rule.C * d_eval ** 2 * (theta / u if rule.kind == "empirical" else 1.0)
        z = np.zeros(np.broadcast(d_eval, u).shape)
        return D, z, z, z.astype(bool), z.astype(bool), z.astype(np.int64)
    g, k, ex, cl, src = gmap.evaluate(d_eval, beta, gamma_scale)
    if rule.k_fixed is not None:
        k = np.full_like(g, rule.k_fixed)
    geff = np.maximum(0.0, g * u - rule.omega_s) / u
    D = rule.f * geff * OMRHO2 * theta / u / (k * k)
    if rule.kind == "stiff":
        D = D * np.minimum(geff, 1.0) ** 2
    elif rule.kind != "mix":
        raise ValueError(f"unknown rule {rule.kind!r}")
    return D, g, geff, ex, cl, src


# ---------------------------------------------------------------------------------------------- the solver
def solve_drift(resid, shape_cells, d_lo: float = 1e-6, d_hi: float = 30.0, n_scan: int = 48, n_bisect: int = 34):
    """Smallest root in d of resid(d) for each cell, vectorized.

    resid(d) takes d of shape (n_cells, m) and returns the same shape; it must be negative at d_lo.
    Returns d (n_cells,), flags dict: nonmono (residual falls somewhere below the root), multi (more than one
    sign change on the scan), noroot (no root up to d_hi; d set to d_hi), lowroot (residual >= 0 at d_lo)."""
    n = int(np.prod(shape_cells))
    grid = np.geomspace(d_lo, d_hi, n_scan)
    R = resid(np.broadcast_to(grid, (n, n_scan)).copy())
    pos = R >= 0.0
    has = pos.any(axis=1)
    j = np.where(has, pos.argmax(axis=1), n_scan - 1)
    dR = np.diff(R, axis=1)
    scale = np.abs(R).max(axis=1, keepdims=True) + 1e-300
    falls = dR < -1e-12 * scale
    idx = np.arange(n_scan - 1)[None, :]
    nonmono = (falls & (idx < j[:, None])).any(axis=1)
    sign_changes = (np.diff(pos.astype(np.int8), axis=1) != 0).sum(axis=1)
    multi = sign_changes > 1
    lowroot = pos[:, 0]
    lo = np.log(grid[np.maximum(j - 1, 0)])
    hi = np.log(grid[j])
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        rm = resid(np.exp(mid)[:, None])[:, 0]
        up = rm >= 0.0
        hi = np.where(up, mid, hi)
        lo = np.where(up, lo, mid)
    d = np.exp(0.5 * (lo + hi))
    d = np.where(has, d, d_hi)
    d = np.where(lowroot, d_lo, d)
    return d, {"nonmono": nonmono, "multi": multi, "noroot": ~has, "lowroot": lowroot}


@dataclass(frozen=True)
class ShellCase:
    gmap: GrowthMap | None
    rule: Rule
    eta: float = 0.0
    side: str = "n"                   # "n": map at d_n (optimistic); "p": map at d_p = (1+eta) d_n (pessimistic)
    a_m: float = 1.0                  # radius, m (required flux Gamma_0 a)
    floor: str = "flat"
    gamma_scale: float = 1.0


def _cell_residual(case: ShellCase, st: dict, qf):
    """resid(d) for cells with state st and required-flux multipliers qf (each cell: Gamma_0 * qf)."""
    eta = case.eta
    Df = d_floor(case.floor, st["beta"])
    A = N0 * st["n"] * st["theta"] / st["rho"]
    target = 3.0 * GAMMA0 * qf
    mult = (1.0 + eta) if case.side == "p" else 1.0
    col = lambda v: np.asarray(v)[:, None]          # noqa: E731
    stc = {k: col(v) for k, v in st.items()}

    def resid(d):
        D = d_turb(case.rule, case.gmap, mult * d, stc, case.gamma_scale)[0]
        return col(A) * d * ((3.0 + 2.0 * eta) * (D + col(Df)) + 2.0 * eta * stc["chi"]) - col(target)
    return resid


def solve_cells(case: ShellCase, n, qf):
    """d_n at density n/n_0 (array) for required-flux multipliers qf (array, Gamma_0 * qf)."""
    st = local_state(n, case.eta)
    qf = np.broadcast_to(np.asarray(qf, float), st["n"].shape)
    d, flags = solve_drift(_cell_residual(case, st, qf), st["n"].shape)
    return d, flags, st


def ln_nodes(lnn_start: float, lnn_points, steps_per_efold: float, min_steps: int = 4):
    """Midpoints and widths in ln n from lnn_start outward through the descending points; node index of each point."""
    pts = [lnn_start] + list(lnn_points)
    mids, widths, node_idx = [], [], []
    count = 0
    for a, b in zip(pts[:-1], pts[1:]):
        L = a - b
        m = max(min_steps, int(math.ceil(L * steps_per_efold))) if L > 0 else 0
        if m:
            e = np.linspace(a, b, m + 1)
            mids.append(0.5 * (e[:-1] + e[1:]))
            widths.append(np.full(m, L / m))
            count += m
        node_idx.append(count)
    return np.concatenate(mids), np.concatenate(widths), node_idx


def shell_profile(case: ShellCase, n_marks, steps_per_efold: float = 40.0, flux_mult=(1.0,)):
    """Integrate the flux-matched profile from p/p_0 = 0.8 outward to each n_s in n_marks.

    flux_mult: extra multipliers of the required flux (stacked in one solve; 1 = the size-scaled requirement).
    Returns a list (one per flux multiplier) of dicts keyed by n_s with thickness (m), part above beta 0.5 (m),
    d_n and gamma/Omega_i at the outer end, and thickness-weighted flag fractions."""
    eta = case.eta
    n_start = P_START ** (1.0 / (1.0 + eta))
    n_half = P_BETA_HALF ** (1.0 / (1.0 + eta))
    marks = sorted({float(m) for m in n_marks}, reverse=True)
    pts = sorted(set(marks) | ({n_half} if n_half > marks[-1] else set()), reverse=True)
    pts = [p for p in pts if p < n_start]
    mids, widths, node_idx = ln_nodes(math.log(n_start), [math.log(p) for p in pts], steps_per_efold)
    nm = len(mids)
    npt = len(pts)
    fm = np.asarray(flux_mult, float)
    nf = len(fm)
    n_all = np.concatenate([np.exp(mids), np.array(pts)])
    n_cells = np.tile(n_all, nf)
    qf = np.repeat(fm * case.a_m, len(n_all))
    d, flags, st = solve_cells(case, n_cells, qf)
    mult = (1.0 + eta) if case.side == "p" else 1.0
    D, g, geff, ex, cl, src = d_turb(case.rule, case.gmap, mult * d, st, case.gamma_scale)
    out = []
    for f in range(nf):
        sl = slice(f * len(n_all), f * len(n_all) + nm)
        sp = slice(f * len(n_all) + nm, (f + 1) * len(n_all))
        dx = widths * st["rho"][sl] / d[sl]
        cum = np.concatenate([[0.0], np.cumsum(dx)])
        res = {}
        for p_i, p in enumerate(pts):
            if p not in marks:
                continue
            k = node_idx[p_i]
            x = cum[k]
            w = dx[:k]
            wsum = max(x, 1e-300)
            half_k = node_idx[pts.index(n_half)] if n_half in pts else None
            x_above = cum[half_k] if (half_k is not None and half_k <= k) else x
            pi = sp.start + p_i
            res[p] = {
                "x_m": x, "x_above_m": x_above, "x_below_m": x - x_above,
                "d_n_end": float(d[pi]), "gamma_end": float(g[pi]), "gamma_eff_end": float(geff[pi]),
                "beta_end": float(st["beta"][pi]), "T_end_keV": float(T0_KEV * st["theta"][pi]),
                "frac_extrap": float((w * ex[sl][:k]).sum() / wsum),
                "frac_beta_clamped": float((w * cl[sl][:k]).sum() / wsum),
                "frac_src": {nm_: float((w * ((src[sl][:k] & code) > 0)).sum() / wsum)
                             for code, nm_ in ((SRC_E_SIGMA2, "E"), (SRC_MODEL_A, "a"), (SRC_NONE_FOUND, "none"))},
                "n_nonmono": int(flags["nonmono"][sl][:k].sum()), "n_multi": int(flags["multi"][sl][:k].sum()),
                "n_noroot": int(flags["noroot"][sl][:k].sum()), "n_lowroot": int(flags["lowroot"][sl][:k].sum()),
                "n_steps": int(k),
            }
        out.append(res)
    return out


def thickness(case: ShellCase, n_s: float, steps_per_efold: float = 40.0) -> float:
    """Thickness in metres from p/p_0 = 0.8 to n_s."""
    return shell_profile(case, [n_s], steps_per_efold)[0][n_s]["x_m"]


def carried_flux(case: ShellCase, n_marks, shell_m: float = SHELL_M, steps_per_efold: float = 40.0,
                 tol: float = 1e-3):
    """Flux carried by a shell of thickness shell_m, over the required flux, for each n_s (thickness falls with flux).

    A coarse table of multipliers (one stacked solve), log-log interpolation, then secant refinement."""
    grid = np.geomspace(1e-3, 1e5, 25)
    prof = shell_profile(case, n_marks, steps_per_efold, grid)
    res = {}
    for n_s in n_marks:
        xs = np.array([prof[i][n_s]["x_m"] for i in range(len(grid))])
        if xs[-1] > shell_m:
            res[n_s] = {"ratio": float("inf"), "note": f"> {grid[-1]:g}"}
            continue
        if xs[0] < shell_m:
            res[n_s] = {"ratio": 0.0, "note": f"< {grid[0]:g}"}
            continue
        i = int(np.argmax(xs <= shell_m))
        lm = np.log(grid)
        lx = np.log(xs)
        y = math.log(shell_m)
        m0 = lm[i - 1] + (y - lx[i - 1]) * (lm[i] - lm[i - 1]) / (lx[i] - lx[i - 1])
        a_, fa = lm[i - 1], lx[i - 1] - y
        b_, fb = lm[i], lx[i] - y
        m = m0
        for _ in range(30):
            xm = shell_profile(case, [n_s], steps_per_efold, [math.exp(m)])[0][n_s]["x_m"]
            fm = math.log(xm) - y
            if abs(fm) < tol:
                break
            if fm > 0:
                a_, fa = m, fm
            else:
                b_, fb = m, fm
            m = b_ - fb * (b_ - a_) / (fb - fa)
        res[n_s] = {"ratio": float(math.exp(m)), "note": ""}
    return res


def smallest_radius(case: ShellCase, n_s: float, frac: float = 0.25, a_lo: float = 0.1, a_hi: float = 100.0,
                    steps_per_efold: float = 40.0, rtol: float = 1e-3):
    """Smallest a (m) with thickness(a) <= frac * a (bisection in log a); None if not within [a_lo, a_hi]."""
    fit = lambda a: thickness(replace(case, a_m=a), n_s, steps_per_efold) <= frac * a    # noqa: E731
    if fit(a_lo):
        return a_lo
    if not fit(a_hi):
        return None
    lo, hi = math.log(a_lo), math.log(a_hi)
    while hi - lo > rtol:
        mid = 0.5 * (lo + hi)
        if fit(math.exp(mid)):
            hi = mid
        else:
            lo = mid
    return math.exp(hi)
