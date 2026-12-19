"""T-382. Recheck the doubled ridge pocket without changing the pinned T-366 code.

All energies in keV, kappa in keV^2, inventories in n0 m^3 (two ends).
Only through scripts/launch.py, CPU slot, self-reporting. The legacy path
calls the original column builder and balance without calling their writers.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import sys
from time import process_time

import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.sparse.linalg import spsolve

from c17_batches import ROOT, MIRROR, digest, encode, sources
import t364_exit_pocket_gate as old

HERE = Path(__file__).resolve()
OUT = ROOT/"findings"/(HERE.stem+".json")
PIN = "4f617cd928d367bd"
CPU_CAP = 1380.  # reserve 120 of the 1500 s for launcher, tests and shutdown
GRIDS = (32, 64)


def steady(pk, fb_closed=1., *, legacy=False, scale=1., diagnostics=None):
    """Balance integrated collision fluxes against integrated slowing losses."""
    if legacy:
        if scale != 1.:
            raise ValueError("use the original kappa units for regression")
        return old.p2_steady(pk, fb_closed)[0]

    ar, wi = pk["allruns"], pk["wi"]
    # Transform the coordinate, the integration width and the diffusivity.
    levels = pk["kap_levels"]*scale
    J = pk["full"]/(pk["dk"]*scale)
    D = pk["Dk"]*scale**2
    by_level = {}
    for g, s, e, j in zip(ar["g"], ar["s"], ar["e"], ar["j"]):
        by_level.setdefault(int(g), []).append((int(s), int(e), int(j)))

    loss = pk["nu_s"]*pk["full"]
    src = np.zeros_like(loss)
    boundary = np.zeros_like(loss)
    edges, conductance, gaps = [], [], []
    for j, (g, s, e) in enumerate(zip(pk["g"], pk["s"], pk["e"])):
        if g == 0 or wi[g-1] != wi[g]:
            continue
        gap = levels[g]-levels[g-1]
        if not gap > 0:
            raise ArithmeticError("degenerate pitch spacing")
        gaps.append(gap)
        lower = [i for a, b, i in by_level.get(g-1, ()) if a <= e and b >= s]
        # J already divides out the quadrature width. Only the gradient
        # divides by the centre spacing. Each internal face is visited once.
        if not lower or any(i < 0 for i in lower):
            boundary[j] = J[j]*D[j]/gap
            src[j] = boundary[j]*(fb_closed if lower else 1.)
        for i in lower:
            if i >= 0:
                edges.append((j, i))
                conductance.append(.25*(J[j]+J[i])*(D[j]+D[i])/gap)
    n = len(loss)
    i, j = np.asarray(edges, dtype=int).reshape(-1, 2).T
    c = np.asarray(conductance)
    diagonal = loss+boundary+np.bincount(np.r_[i, j], weights=np.r_[c, c], minlength=n)
    ix = np.arange(n)
    mat = sparse.csc_matrix((np.r_[diagonal, -c, -c], (np.r_[ix, i, j], np.r_[ix, j, i])), shape=(n, n))
    f = spsolve(mat, src)
    # Measure the actual imbalance before applying any bound to f.
    inflow = float(np.sum(src-boundary*f))
    drag = float(loss@f)
    norm = max(inflow, drag, 1.e-300)
    residual = float(np.abs(mat@f-src).sum()/norm)
    if diagnostics is not None:
        diagnostics.update(residual_L1_over_inflow=residual, net_inflow=inflow, slowing=drag,
                           relative_balance=abs(inflow-drag)/norm, raw_min=float(f.min()),
                           raw_max=float(f.max()), edges=len(edges), source_edges=int(np.count_nonzero(src)),
                           gap_quantiles=np.quantile(gaps, [0., .25, .5, .75, 1.]).tolist(),
                           gap_gt_one_fraction=float(np.mean(np.asarray(gaps) > 1.)))
    if not (np.isfinite(f).all() and f.min() >= -1.e-12 and f.max() <= 1+1.e-12):
        raise ArithmeticError("unphysical steady fill")
    return np.clip(f, 0., 1.)


def window_time(P, E, dz, cs, lo, hi):
    """Integrate linear E dz/sqrt(P) analytically, including partial station cells."""
    pa, pb = P[:, cs], P[:, cs+1]
    a, b = (1-lo)*pa+lo*pb, (1-hi)*pa+hi*pb
    span = np.where(a != b, b-a, 1.)
    turn = lo-(hi-lo)*a/span
    l = np.where(a <= 0, turn, lo)
    h = np.where(b <= 0, turn, hi)
    sa, sb = np.sqrt(np.maximum(a, 0.)), np.sqrt(np.maximum(b, 0.))
    den = np.where(sa+sb > 0., sa+sb, 1.)
    mean = l+(h-l)*(2*sa+sb)/(3*den)
    energy = E[:, cs]+mean*(E[:, cs+1]-E[:, cs])
    return np.where((a > 0) | (b > 0), 2*(h-l)*dz[cs]*energy/den, 0.)


def integrated_runs(S, P, E, kp, start, end, r, bath, dz, flags, pcs):
    """Clip first, then use Gauss nodes in sqrt(P) for the integrable turn singularity.

    E interpolates the face-model Jacobian. For a collision use the physical
    on-shell energy reconstructed from the two local momentum components.
    """
    cells = np.arange(len(dz))
    active = (cells >= start[:, None]-1) & (cells <= end[:, None])
    row, c = np.nonzero(active)
    a, b = P[row, c], P[row, c+1]
    span = np.where(a != b, b-a, 1.)
    lo, hi = np.where(a <= 0, -a/span, 0.), np.where(b <= 0, -a/span, 1.)
    sa, sb = np.sqrt(np.maximum(a, 0.)), np.sqrt(np.maximum(b, 0.))
    den = sa+sb
    if np.any(den <= 0) or np.any(hi <= lo):
        raise ArithmeticError("empty turn cell")
    half = dz[c]*(hi-lo)/den
    ct = np.zeros_like(active, dtype=float)
    sums = {key: np.zeros(len(kp)) for key in ("drag", "sync", "nud", "K", "Dk", "counted")}
    min_kin = math.inf
    for t in (.5-.5/math.sqrt(3.), .5+.5/math.sqrt(3.)):
        root = (1-t)*sa+t*sb
        x = lo+(hi-lo)*t*(sa+root)/den
        if np.any((x < lo) | (x > hi) | (root <= 0.)):
            raise ArithmeticError("rate outside orbit")
        w = half*((1-x)*E[row, c]+x*E[row, c+1])
        ct[row, c] += w
        rq = (1-x)*r[c]+x*r[c+1]
        nq = (1-x)*bath[c]+x*bath[c+1]
        counted = (1-x)*flags[row, c]+x*flags[row, c+1]
        perp = kp[row]*rq
        energy = np.sqrt(S.MEC2**2+perp+root**2)
        min_kin = min(min_kin, float(np.min(energy-S.MEC2)))
        if min_kin <= S.MEC2*1.e-12:
            raise ArithmeticError("electron-rate floor reached")
        # One local sample per row. Pass kappa*r with r=1 in the synchrotron term.
        d, syn, nu, kin = (v.ravel() for v in S.electron_rates(
            energy[:, None], perp, np.ones(1), (5*rq)[:, None], nq[:, None]))
        for key, value in (("drag", d), ("sync", syn), ("nud", nu), ("K", kin),
                           ("Dk", 2*nu*kp[row]*root**2/rq), ("counted", counted)):
            sums[key] += np.bincount(row, weights=w*value, minlength=len(kp))
    total = ct.sum(1)
    A = np.empty((len(pcs), len(kp)))
    for q, (cs, lo, hi, whole) in enumerate(pcs):
        if whole:
            A[q] = ct[:, cs].sum(1)
        else:
            clipped = window_time(P, E, dz, cs, lo, hi)
            A[q] = np.where(active[:, cs], clipped, 0.).sum(1)
    return A/total, total, {key: v/total for key, v in sums.items()}, min_kin


def connected(H, C, ph, r, kp, K, b, p):
    """Same cold/warm face-access masks as P1, for the union of the two supplies."""
    h = (kp[:, None]*r/(2*H.MEC2)-ph)/H.T_WARM
    barrier = np.full_like(h, np.inf)
    barrier[:, b:p+1] = np.maximum.accumulate(h[:, b:p+1][:, ::-1], axis=1)[:, ::-1]
    barrier[:, p:] = np.maximum.accumulate(h[:, p:], axis=1)
    cut = np.minimum(h[:, b], h[:, -1])[:, None]
    warm = (K[:, None]/H.T_WARM > barrier) & (K[:, None]/H.T_WARM < cut)
    h = (kp[:, None]*r/(2*H.MEC2)-ph)/C.TE
    cold = K[:, None]/C.TE > np.maximum.accumulate(h, axis=1)
    return (warm | cold).astype(float)


def columns(Mf, phi, pcs, grid, pop, check=lambda: None, *, legacy=False, subdivisions=1):
    """Hold the doubled (K, kappa) quadrature fixed while subdividing spatial faces."""
    if legacy:
        return old.pocket_columns(Mf, phi, pcs, grid, check, pop=pop)
    H, C, T, S = old.p1_modules()
    g, n, m = Mf.g, grid[0], subdivisions
    positive = np.geomspace(*S.K_E, n)
    step = (S.K_E[1]/S.K_E[0])**(.5/(n-1))
    edges = np.linspace(-np.max(phi), S.K_E[0], n+1)
    energies = np.r_[positive, .5*(edges[1:]+edges[:-1])]
    widths = np.r_[positive*(step-1/step), np.diff(edges)]
    # Keep negative P on the forbidden side. A sentinel changes the root.
    kin = energies[:, None]+phi
    u = kin*(kin+2*S.MEC2)
    wi, kap, dk = old.p1_levels(u, g.r, grid[1])
    z, r, ph = np.asarray(g.z), np.asarray(g.r), np.asarray(phi)
    bath = (pop["ne"]+pop["nw"]+pop["nh"])*S.N0
    if m > 1:
        from dataclasses import replace
        zz = np.r_[np.linspace(z[:-1], z[1:], m, endpoint=False, axis=1).ravel(), z[-1]]
        r, ph, bath = (np.interp(zz, z, a) for a in (r, ph, bath))
        z = zz
        pcs = T.pieces(replace(Mf, g=replace(g, z=zz)), S.ROWS_ALL)
        kin = energies[:, None]+ph
        u = kin*(kin+2*S.MEC2)
    dz = np.diff(z)
    area = 2*math.pi*H.A_C**2*H.B_C/5
    prefactor = (H.N_T_WARM*math.exp(-1.5)*2*math.pi*area/(2*math.pi*S.MEC2*H.T_WARM)**1.5)
    graph = dict(g=[], s=[], e=[], j=[])
    parts, ncol, min_kin = [], 0, math.inf
    chunk = max(128, S.CHUNK//m)
    for c0 in range(0, len(wi), chunk):
        check()
        iw, k = wi[c0:c0+chunk], kap[c0:c0+chunk]
        P = u[iw]-k[:, None]*r
        ro, s, e = S.closed_runs(P)
        keep = (iw[ro] >= n) | (g.bin_of[(s-1)//m] > 15)
        indices = np.full(len(ro), -1, int)
        indices[keep] = ncol+np.arange(keep.sum())
        for key, v in (("g", c0+ro), ("s", s), ("e", e), ("j", indices)):
            graph[key].append(v)
        o, ss, ee = ro[keep], s[keep], e[keep]
        if len(o) == 0:
            continue
        ncol += len(o)
        rows, levels, kp = iw[o], c0+o, k[o]
        K = energies[rows]
        flags = connected(H, C, ph, r, kp, K, g.b_face*m, g.p_face*m)
        A, time, moments, low = integrated_runs(
            S, P[o], S.MEC2+kin[rows], kp, ss, ee, r, bath, dz, flags, pcs)
        min_kin = min(min_kin, low)
        full = prefactor*np.exp(-K/H.T_WARM)*dk[levels]*widths[rows]*time
        ids = np.arange(len(z))
        rmin = np.min(np.where((ids >= ss[:, None]) & (ids <= ee[:, None]), r, np.inf), 1)
        left, right = r[ss-1], r[ee+1]
        parts.append(dict(A=A, K_inf=K, kap=kp, s=ss, e=ee, setB=rows >= n, full=full,
                          g=levels, dk=dk[levels], Rmax=np.maximum(left, right)/rmin,
                          Rmin=np.minimum(left, right)/rmin, **moments))
    pk = {key: np.hstack([part[key] for part in parts]) for key in parts[0]}
    pk.update(allruns={k: np.concatenate(v) for k, v in graph.items()}, wi=wi,
              kap_levels=kap, min_K_sample_keV=min_kin,
              nu_s=pk["drag"]/(pk["K"]*S.KEV),
              ub=pk["full"]*(1-np.clip(pk["counted"], 0., 1.)))
    return pk


class Price:
    """The finite-column T-364 LP. Each invocation solves one priced row only."""

    def __init__(self, fd, phi, bins):
        _, _, T, S = old.p1_modules()
        self.pos = S.rows_of(bins)
        rows = [S.ROWS_ALL[i] for i in self.pos]
        Q, V, delta = T.charge(fd["Mf"], phi, fd["pop"], rows, ftr_scale=0.)
        tol = V*delta
        tol[-2:] = np.minimum(tol[-2:], .1*np.abs(Q[-2:]))
        self.Q, self.tol = Q, tol
        self.b = np.r_[Q+tol, tol-Q]
        ions, rest, ring = fd["I1"], fd["I2"], fd["E"]["ring"]
        ion_price = S.N0*np.r_[ions["K"], rest["K"]]*S.KEV/S.TAU_R/1e6
        self.cost = {opt: np.r_[ion_price, S.electron_cost(ring, opt)] for opt in (True, False)}
        self.finite = np.isfinite(self.cost[False])
        if not np.array_equal(self.finite, np.isfinite(self.cost[True])):
            raise ArithmeticError("inconsistent finite columns")
        self.A = sparse.hstack([sparse.csc_matrix(d["A"][self.pos]*sg)
                                for d, sg in ((ions, 1), (rest, 1), (ring, -1))],
                               format="csc")[:, self.finite]

    def solve(self, pk, limits, cost, opt, seconds_left, *, legacy=False):
        import warnings
        from scipy.optimize import OptimizeWarning
        c = self.cost[opt][self.finite]
        A, n = self.A, 0
        if pk is not None:
            n = len(limits)
            A = sparse.hstack([A, -sparse.csc_matrix(pk["A"][self.pos])], format="csc")
            c = np.r_[c, np.zeros(n) if cost is None else cost[opt]]
        bounds = np.zeros((len(c), 2))
        bounds[:, 1] = np.inf
        if n:
            bounds[-n:, 1] = limits
        # The archived midpoint can give a negative orbit-mean K and pitch
        # price. Keep the historical coefficients only in the replay and
        # report whether any such column is available or selected.
        if not np.isfinite(c).all() or (np.any(c < 0) and not legacy):
            raise ArithmeticError("nonfinite cost or negative corrected price")
        with warnings.catch_warnings():
            # scipy forwards the explicit single-worker option to HiGHS.
            warnings.filterwarnings("ignore", "Unrecognized options.*threads.*", OptimizeWarning)
            result = linprog(c, A_ub=sparse.vstack([A, -A], format="csc"), b_ub=self.b,
                             bounds=bounds, method="highs",
                             options={"threads": 1, "time_limit": max(1., seconds_left/2)})
        if not result.success:
            raise RuntimeError(result.message)
        residual = np.abs(A@result.x-self.Q)
        row = dict(MW=float(result.fun), charge_max=float(np.max(residual/self.tol)),
                   station_relative=(residual[-2:]/np.abs(self.Q[-2:])).tolist(),
                   violation=float(max(0., np.max(residual-self.tol))))
        if n:
            xp = result.x[-n:]
            neg = c[-n:] < 0
            row.update(negative_prices=int(neg.sum()), negative_available=int((neg & (limits > 0)).sum()),
                       negative_MW=float(c[-n:][neg]@xp[neg]),
                       pocket_MW=float(c[-n:]@xp), used_n0m3=float(xp.sum()),
                       used_fraction=float(xp.sum()/pk["ub"].sum()),
                       pocket_A=float(old.F.E*old.p1_modules()[3].N0*(pk["nu_s"]@xp)),
                       bound_violation=float(max(0., np.max(xp-limits))))
        return row


def capacity(pk, V):
    weights = pk["A"][20]*pk["ub"]/V
    K = pk["K_inf"]
    return dict(columns=int(len(K)), ceiling_n0m3=float(pk["ub"].sum()),
                nonpositive_mean_K=int((pk["K"] <= 0).sum()), min_mean_K_keV=float(pk["K"].min()),
                bin20_n0=float(weights.sum()), negative_n0=float(weights[K < 0].sum()),
                zero_to_one_n0=float(weights[(K >= 0) & (K < 1)].sum()),
                setB_n0=float(weights[pk["setB"]].sum()), setA_n0=float(weights[~pk["setB"]].sum()),
                max_bin_closure=float(np.max(np.abs(pk["A"][:32].sum(0)-1.))),
                max_half_closure=float(np.max(np.abs(pk["A"][32:96].sum(0)-1.))),
                min_sample_keV=pk.get("min_K_sample_keV"))


def occupancy(pk, f, V, costs):
    _, _, _, S = old.p1_modules()
    cap = pk["ub"]*f
    return dict(overall_pct=float(100*cap.sum()/pk["ub"].sum()),
                bin20_pct=float(100*(pk["A"][20]@cap)/(pk["A"][20]@pk["ub"])),
                bin20_n0=float(pk["A"][20]@cap/V),
                source_A=float(old.F.E*S.N0*(pk["nu_s"]@cap)),
                full_upkeep_MW={name: float(costs[opt]@cap) for opt, name in BRACKETS})


BRACKETS = ((False, "conservative"), (True, "optimistic"))
REGRESSION = {
    "legacy/off/32/conservative": ("MW", 113.961, .01),
    "legacy/off/64/conservative": ("MW", 125.104, .01),
    "legacy/capacity": ("setB_n0", .00459, .0001),
    "legacy/p1/64/conservative": ("MW", 80.09, .1),
    "legacy/free/32/conservative": ("MW", 109.62, .02),
    "legacy/free/64/conservative": ("MW", 122.18, .02),
    "legacy/paid/64/optimistic": ("MW", 99.85, .02),
    "legacy/paid/64/conservative": ("MW", 125.10, .02),
}


def regression(rows):
    checks = {}
    for k, (field, expected, tol) in REGRESSION.items():
        checks[k] = abs(rows[k][field]-expected) <= tol
    for key, expected in (("overall_pct", 2.27), ("bin20_pct", 3.42)):
        checks[key] = abs(rows["legacy/fill"][key]-expected) <= .01
    return checks


def verdict(coarse, fine):
    if abs(fine/coarse-1) >= .05:
        return "unresolved"
    if max(coarse, fine) <= 120.:
        return "removed"
    if min(coarse, fine) > 120.:
        return "stands"
    return "unresolved"


def compare(rows, prefix):
    result = {}
    for mode in ("free", "paid"):
        for _, bracket in BRACKETS:
            a, b = [rows[f"{prefix}/{mode}/{nb}/{bracket}"]["MW"] for nb in GRIDS]
            result[f"{mode}_{bracket}"] = dict(MW_32=a, MW_64=b, shift_pct=100*(b/a-1),
                                                budget=verdict(a, b))
    return result


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)
    if path.read_bytes() != data:
        raise IOError(f"readback failed: {path}")


def main():
    from opentrap.runctl import lower_priority, PauseRequest, RunReporter, Phase
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    H, C, T, S = old.p1_modules()
    import t298_geometry as geometry
    archive = ROOT/"findings/t366_pocket_fill.json"
    if digest(old.HERE.read_bytes())[:16] != PIN or json.loads(archive.read_bytes())["identity"] != PIN:
        raise RuntimeError("T-366 identity mismatch")
    files = [HERE, old.HERE, archive, H.T298, H.T300,
             *(Path(m.__file__).resolve() for m in (H, C, T, S, geometry))]
    manifest = sources(files)
    progress = ROOT/"logs/t382/progress.json"
    mirror = MIRROR/"t382"
    prior = json.loads(progress.read_bytes()) if progress.exists() else {}
    spent = prior.get("cpu_seconds", 0.)
    rows = prior.get("rows", {}) if prior.get("sources") == manifest else {}
    doc = dict(test="T-382", sources=manifest, rows=rows, state="running",
               prior_cpu_seconds=spent, case=dict(profile="drawn", field="ridge", basis=S.X2, upstream=False, trapped_fuel=0,
                         fb_closed=1, bins=GRIDS, station_limit=.1, kappa_rescale=1.e-6),
               gates=dict(MW=120., shift_pct=5., kappa_fill=1.e-8, kappa_MW=.01, residual=1.e-8,
                          ceiling_n0=.0001, free_MW=.1, regression=REGRESSION))
    rep = RunReporter(title="T-382 pocket fill", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE)],
                      run_key=f"T-382:{progress}", workers=1, workers_max=1, artifacts={"score": OUT})
    keys = ["ridge", "legacy/gates", "units", "convergence"]
    for p in ("legacy", "corrected", "rescaled"):
        keys.append(p+"/fill")
        for nb in GRIDS:
            if p != "rescaled":
                keys.append(f"{p}/p1/{nb}/conservative")
            for mode in ("free", "paid"):
                keys.extend(f"{p}/{mode}/{nb}/{b}" for _, b in BRACKETS)
    rep.plan([Phase("Rows", keys=keys, weights_quality="prior")])

    def remaining():
        return CPU_CAP-spent-process_time()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        if remaining() <= 0.:
            raise TimeoutError("T-382 CPU allowance")

    def save():
        doc["cpu_seconds"] = spent+process_time()
        data = encode(doc)
        atomic(progress, data)
        atomic(mirror/progress.name, data)
        return data

    def record(key, row):
        rows[key] = row
        save()
        print(key, f'{doc["cpu_seconds"]:.2f} CPU s', json.dumps(row), flush=True)
        rep.unit_done("Rows", key)

    def price(prefix, mode, nb, opt=False, pk=None, cap=None, cost=None):
        key = f"{prefix}/{mode}/{nb}/"+("optimistic" if opt else "conservative")
        check()
        if key in rows:
            rep.unit_done("Rows", key, already=True)
        else:
            rep.unit_started("Rows", key)
            rep.set_activity(key)
            record(key, prices[nb].solve(pk, cap, cost, opt, remaining(), legacy=prefix == "legacy"))
        if max(rows[key]["violation"], rows[key].get("bound_violation", 0.)) > 1.e-6:
            raise ArithmeticError(f"LP violation: {key}")
        return rows[key]["MW"]

    def pocket(prefix, subdivisions=1):
        check()
        rep.set_activity(prefix+" pocket columns")
        pk = columns(fd["Mf"], phi, pcs, S.X2["egrid"], fd["pop"], check,
                     legacy=prefix == "legacy", subdivisions=subdivisions)
        cap = capacity(pk, V)
        record(prefix+"/capacity", cap)
        if max(cap["max_bin_closure"], cap["max_half_closure"]) >= 1.e-9:
            raise ArithmeticError("residence fractions do not sum to unity")
        return pk

    def fill(prefix, pk, costs, scale=1.):
        check()
        rep.unit_started("Rows", prefix+"/fill")
        diag = {}
        f = steady(pk, legacy=prefix == "legacy", scale=scale, diagnostics=diag)
        record(prefix+"/fill", dict(occupancy(pk, f, V, costs), sparse=diag))
        if diag and max(diag["residual_L1_over_inflow"], diag["relative_balance"]) >= 1.e-8:
            raise ArithmeticError("steady residual")
        return f

    def suite(prefix, pk, f, costs):
        for nb in GRIDS:
            if prefix != "rescaled":
                price(prefix, "p1", nb, False, pk, pk["ub"])
            for mode, c in (("free", None), ("paid", costs)):
                for opt, _ in BRACKETS:
                    price(prefix, mode, nb, opt, pk, pk["ub"]*f, c)

    try:
        check()
        rep.unit_started("Rows", "ridge")
        M = C.mesh(1)
        phi = T.drawn_phi(M)
        pcs = T.pieces(M, S.ROWS_ALL)
        fd = S.build_field(M, "ridge", phi, pcs, check, x2=True)
        V = fd["Mf"].V[20]
        prices = {nb: Price(fd, phi, nb) for nb in GRIDS}
        record("ridge", dict(cells=len(M.g.z)-1, bin20_m3=float(V), peak_kV=float(phi.max()),
                             ion_b=len(fd["I1"]["K"]), ion_rest=len(fd["I2"]["K"]),
                             ring=len(fd["E"]["ring"]["K"])))
        for nb in GRIDS:
            price("legacy", "off", nb)
        pk = pocket("legacy")
        costs = old.p2_costs(pk)
        f = fill("legacy", pk, costs)
        suite("legacy", pk, f, costs)
        gates = regression(rows)
        record("legacy/gates", gates)
        if not all(gates.values()):
            raise ArithmeticError("archive regression failed")
        del pk, f, costs

        pk = pocket("corrected")
        costs = old.p2_costs(pk)
        f = fill("corrected", pk, costs)
        suite("corrected", pk, f, costs)
        ff = fill("rescaled", pk, costs, scale=1.e-6)
        suite("rescaled", pk, ff, costs)
        diffs = {key: abs(row["MW"]-rows[key.replace("rescaled/", "corrected/")]["MW"])
                 for key, row in rows.items() if key.startswith("rescaled/") and "MW" in row}
        err = float(np.max(np.abs(ff-f)))
        record("units", dict(max_abs_f=err, price_delta_MW=diffs, max_delta_MW=max(diffs.values())))
        if err >= 1.e-8 or max(diffs.values()) > .01:
            raise ArithmeticError("kappa unit error")
        del pk, f, ff, costs

        prev, m = "corrected", 2
        while True:
            prefix = f"cells_x{m}"
            pk = pocket(prefix, m)
            costs = old.p2_costs(pk)
            f = fill(prefix, pk, costs)
            delta = {key: abs(rows[prev+"/capacity"][key]-rows[prefix+"/capacity"][key])
                     for key in ("bin20_n0", "setB_n0", "negative_n0", "zero_to_one_n0")}
            for mode, cap in (("p1", pk["ub"]), ("free", pk["ub"]*f)):
                power = price(prefix, mode, 64, False, pk, cap)
                delta[mode+"_MW"] = abs(rows[prev+"/"+mode+"/64/conservative"]["MW"]-power)
            passed = all(v < (.1 if k.endswith("_MW") else .0001) for k, v in delta.items())
            record(prefix+"/delta", dict(previous=prev, passed=passed, **delta))
            if passed:
                break
            prev, m = prefix, 2*m
            del pk, f, costs, cap
        record("convergence", dict(subdivisions=m, prefix=prefix, **delta))
        # Verify that refining the pocket leaves the decision on the same side of the marks.
        for nb in GRIDS:
            price(prefix, "paid", nb, False, pk, pk["ub"]*f, costs)
        doc["legacy"] = compare(rows, "legacy")
        doc["corrected"] = compare(rows, "corrected")
        lo, hi = [rows[f"{prefix}/paid/{nb}/conservative"]["MW"] for nb in GRIDS]
        doc["refined"] = dict(MW_32=lo, MW_64=hi, shift_pct=100*(hi/lo-1), budget=verdict(lo, hi))
        decision = doc["corrected"]["paid_conservative"]["budget"]
        doc["budget_objection"] = decision if verdict(lo, hi) == decision else "unresolved"
        check()
        if sources(files) != manifest:
            raise RuntimeError("inputs changed")
        doc["state"] = "finished"
        data = save()
        atomic(mirror/OUT.name, data)
        atomic(OUT, data)
        print(doc["budget_objection"], "CPU s", doc["cpu_seconds"], flush=True)
    except InterruptedError:
        doc["state"] = "paused"
        save()
        rep.close(state="paused", message="Reuse completed prices on resume")
        return 3
    except Exception as exc:
        doc.update(state="failed", reason=str(exc))
        save()
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="T-382 written and read back on both disks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
