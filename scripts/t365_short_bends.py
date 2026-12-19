"""T-365 test G1: short filled bends (Council 19 cluster 03, seats A4 and D2).

The T-353 compensated return (T-312 geometry: three equal half-turns per end, directions 120 degrees apart, 3 m
smoothing allowance; T-353 profile: 3 T legs, 25 T guards, bend field B) is left with its pockets full (u = 1) and
the half-turn radius R is shortened.  Imported, never edited: t353_guarded_bends (host, normalisation, thin string,
moments), t312_return_geometry (geometry constants re-set per row, caches cleared, restored to 12 m after),
t318 centring (through t353.thin_string), t300 synchrotron ruler.

Per row (R, B), each renormalised to 3 GW (T-353 `normalise`, u_n = 1):
  offset/a (T-353 thin string at u = 1); geometric closure |sum int kappa ds| / int |kappa| ds per bend; T-353
  moment residuals; bounce-class current residuals on off-axis field lines; swept-envelope clearance (overlap,
  wall strike, coil inner-edge field); int kappa^2 ds against 12 m; synchrotron on T-312's uniform-density ruler.

Bounce classes on a field line at leg position X (bend position X / sqrt(b)): |B| = b / (1 - kappa . X(s)).
  W3  samples all three arcs: mirror field above the highest arc field in the pocket, F(q_all);
  W1  trapped inside one arc: mirror field below that arc's lower join barrier (the guard side of an end arc does
      not count as a barrier), 1 - F(q_i);
  the remainder reflects across two arcs.
Current source of a class: contracted (z x kappa) . grad p / |B|^1.5 (grad p radial); residual = |class source| /
int |kappa| / |B|^1.5 over the pocket (T-353's normalisation); a single-arc class must close inside its own arc,
so its residual is the sum over arcs of |source in that arc|.  Cross-section average weighted by r^2 (area times
|grad p| for a parabolic profile).
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t353_guarded_bends as T  # noqa: E402
import t312_return_geometry as r12  # noqa: E402

ROOT = T.ROOT
CACHE = ROOT/"logs/t365"
OUT = ROOT/"findings/t365_short_bends.json"
RADII = (4., 5., 6., 6.9, 8., 10., 12.)
FIELDS = (15., 18., 20.)
GATE = .19026812328476775            # T-353 archived offset/a, 12 m, 15 T, u = 1
CUT_OFF, CUT_RES = .10, .01
B_COIL_MAX = T.B_G                   # winding inner-edge field cap: the 25 T guard technology
R0 = 12.


def set_radius(R):
    r12.K0 = 1/R
    r12.L_BLOCK = R*math.pi
    r12.LA = r12.L_BLOCK+2*r12.SIG
    r12.LB = 3*r12.LA
    r12.TOTAL = 2*r12.LB+2*r12.L_STRAIGHT
    r12.BLOCK = ((r12.SIG, r12.SIG+r12.L_BLOCK, r12.K0),)
    for f in (r12.arc_table, r12.geometry, r12.axis_nodes, r12.response_nodes):
        f.cache_clear()


def host(R, B, panel=.25):
    set_radius(R)
    if panel != .25:
        sn, sw = r12.axis_nodes(panel)
        orig = r12.axis_nodes
        r12.axis_nodes = lambda *a, **k: (sn, sw)
        try:
            return T.host_312(B)
        finally:
            r12.axis_nodes = orig
    return T.host_312(B)


def arcs_of(h, bend):
    g = r12.geometry()
    out = []
    for sg in g["segs"]:
        if sg["kind"] == "arc" and sg["bend"] == bend:
            out.append((h["sn"] >= sg["s0"]) & (h["sn"] < sg["s0"]+sg["L"]))
    return out


def classes(h, nr=6, nth=24):
    """Bounce-class residuals averaged over the cross-section (both pockets, worst reported)."""
    k = np.stack([h["k"].real, h["k"].imag])
    b, sw = h["b"], h["sw"]
    rs = (np.arange(nr)+.5)/nr
    ths = 2*math.pi*np.arange(nth)/nth
    res = {}
    for ip, pk in enumerate(h["pockets"]):
        arcs = arcs_of(h, ip+1)
        kp, bp, wp = k[:, pk], b[pk], sw[pk]
        arcm = [a[pk] for a in arcs]
        ka = np.hypot(*kp)
        acc = {key: np.zeros((nr, nth)) for key in ("all3", "single", "two", "share_single", "share_all3")}
        for i, r in enumerate(rs):
            for j, th in enumerate(ths):
                Xl = r*h["a_leg"]*np.array([math.cos(th), math.sin(th)])
                X = Xl[:, None]/np.sqrt(bp)[None]
                bx = bp/(1-(kp*X).sum(0))
                sig = (-kp[1]*math.cos(th)+kp[0]*math.sin(th))/bx**1.5
                U = (wp*ka/bx**1.5).sum()
                inarc = np.zeros(bp.size, bool)
                for m in arcm:
                    inarc |= m
                B_all = bx[inarc].max()
                W3 = T.F_of(T.q_of(bx, B_all))
                W1 = np.zeros_like(bx)
                single = 0.
                for ia, m in enumerate(arcm):
                    idx = np.flatnonzero(m)
                    seg = bx[idx]
                    imin = int(np.argmin(seg))
                    left, right = seg[:imin+1].max(), seg[imin:].max()
                    # the end arcs face a guard on their outer side (arc 0 first and arc 2 last along s in both
                    # pockets): only the join to the next arc is a single-arc barrier there
                    if ia == 0:
                        left = np.inf
                    if ia == len(arcm)-1:
                        right = np.inf
                    w = 1-T.F_of(T.q_of(seg, min(left, right)))
                    W1[idx] = w
                    single += abs((wp[idx]*w*sig[idx]).sum())
                Wtwo = np.clip(1-W3-W1, 0., None)
                acc["all3"][i, j] = abs((wp*W3*sig).sum())/U
                acc["single"][i, j] = single/U
                acc["two"][i, j] = abs((wp*Wtwo*sig).sum())/U
                acc["share_single"][i, j] = (wp*W1*ka).sum()/(wp*ka).sum()
                acc["share_all3"][i, j] = (wp*W3*ka).sum()/(wp*ka).sum()
        wr = rs**2/(rs**2).sum()
        res[f"pocket{ip+1}"] = {key: dict(mean=float((v.mean(1)*wr).sum()), half_radius=float(v[nr//2].mean()),
                                          edge=float(v[-1].mean()), max=float(v.max())) for key, v in acc.items()}
    return {key: max((res[p][key] for p in res), key=lambda d: d["mean"]) for key in res["pocket1"]} | dict(
        by_pocket=res)


def closure_geom(h):
    out = []
    for pk in h["pockets"]:
        v = complex((h["sw"]*h["k"]*pk).sum())
        out.append(abs(v)/float((h["sw"]*np.abs(h["k"])*pk).sum()))
    return max(out)


def clearance(h, R, B, off_m):
    """T-312 swept-tube check with the arcs at this bend field (ramps logB to the bend field: larger envelope than
    the guard plateaus, so conservative), local band 2R; wall strike: offset in the bend against the 0.5 m gap;
    coil: winding inner-surface field B / (1 - (a_bend + wall gap) / R) against 25 T, and room R > a_bend + wall gap
    + filament allowance for the winding."""
    orig = r12.axis
    ln_r = math.log(B/r12.B_L)
    r12.axis = lambda s, ln_r_=ln_r, ramp="logB": orig(s, ln_r_, ramp)
    try:
        ov = r12.check_overlap(band=2*R)
    finally:
        r12.axis = orig
    bb = B/r12.B_L
    a_b = r12.A_PL/math.sqrt(bb)
    r_coil = a_b+r12.WALL_GAP                    # winding inner surface (the filament allowance lies outside it)
    return dict(overlap=ov, no_overlap=bool(ov["no_overlap"]), a_bend_m=a_b, offset_bend_m=off_m/math.sqrt(bb),
                wall_strike=bool(off_m/math.sqrt(bb) >= r12.WALL_GAP), B_inner_plasma_T=B/(1-a_b/R),
                coil_inner_radius_m=r_coil, B_inner_coil_T=(B/(1-r_coil/R) if r_coil < R else math.inf),
                winding_room_m=R-(r_coil+r12.FILAMENT),
                coil_ok=bool(r_coil+r12.FILAMENT < R and B/(1-r_coil/R) <= B_COIL_MAX))


def radiation(h):
    import t300_veto_check as v3
    per_m = v3.SYNC_C*(r12.B_L*h["b"]/25.)**1.75*r12.tf_sync(24.)
    arcs = h["flat"]
    return dict(total_MW=float((h["sw"]*per_m).sum()), arcs_MW=float((h["sw"]*per_m*arcs).sum()))


def row(R, B, base, panel=.25, nr=6, nth=24, clear=True):
    h = host(R, B, panel)
    nrm = T.normalise(h, base, 1.)
    ts = T.thin_string(h, T.weight(h, 1.), nrm["beta_leg"])
    mc = T.moments_closure(h, 1., nrm["p_pk_Pa"])
    cl = classes(h, nr, nth)
    k2 = float((h["sw"]*np.abs(h["k"])**2).sum())
    out = dict(R=R, B=B, n_pk=nrm["n_pk"], p_pk_Pa=nrm["p_pk_Pa"], beta_leg=nrm["beta_leg"], V_lead=nrm["V_lead"],
               offset_over_a=ts["best_offset_over_a"], offset_m=ts["best_offset_m"], closure_geom=closure_geom(h),
               t353_total_residual=mc["total_residual"], t353_passing_residual=mc["passing_residual"],
               classes=cl, kappa2_int=k2, total_m=float(h["total"]), radiation=radiation(h))
    if clear:
        out["clearance"] = clearance(h, R, B, ts["best_offset_m"])
    return out


def verdict(r):
    c = r["clearance"]
    fails = []
    if r["offset_over_a"] > CUT_OFF:
        fails.append("offset")
    if r["closure_geom"] > CUT_RES:
        fails.append("closure")
    if r["classes"]["all3"]["mean"] > CUT_RES:
        fails.append("passing residual")
    if r["classes"]["single"]["mean"] > CUT_RES:
        fails.append("single-arc residual")
    if not c["no_overlap"]:
        fails.append("overlap")
    if c["wall_strike"]:
        fails.append("wall strike")
    if not c["coil_ok"]:
        fails.append("coil")
    return fails


def run():
    base = T.baselines()                 # at the original 12 m geometry, before any radius change
    set_radius(R0)
    h0 = T.host_312(15.)
    nrm = T.normalise(h0, base, 1.)
    gate = T.thin_string(h0, T.weight(h0, 1.), nrm["beta_leg"])["best_offset_over_a"]
    out = dict(gate=dict(offset_over_a=gate, archived=GATE, diff=gate-GATE), rows=[])
    try:
        for R in RADII:
            for B in FIELDS:
                r = row(R, B, base)
                r["fails"] = verdict(r)
                out["rows"].append(r)
                print(f"R {R:g} B {B:g}: off {r['offset_over_a']:.4f} single {r['classes']['single']['mean']:.4f} "
                      f"pass {r['classes']['all3']['mean']:.2e} fails {r['fails']}", flush=True)
        k12 = {r["B"]: r["kappa2_int"] for r in out["rows"] if r["R"] == R0}
        for r in out["rows"]:
            r["kappa2_over_12m"] = r["kappa2_int"]/k12[r["B"]]
        # doubling: axis quadrature and cross-section grid, on every radius at 18 T and on the D2/A4 rows
        out["doubled"] = []
        for R, B in sorted({(R, 18.) for R in RADII} | {(5., 15.), (6.9, 18.)}):
            d = row(R, B, base, panel=.125, nr=12, nth=48, clear=False)
            ref = next(r for r in out["rows"] if r["R"] == R and r["B"] == B)
            out["doubled"].append(dict(R=R, B=B, offset_over_a=d["offset_over_a"], single=d["classes"]["single"]["mean"],
                                       all3=d["classes"]["all3"]["mean"], closure_geom=d["closure_geom"],
                                       d_offset=d["offset_over_a"]-ref["offset_over_a"],
                                       d_single=d["classes"]["single"]["mean"]-ref["classes"]["single"]["mean"]))
    finally:
        set_radius(R0)
    d2 = next(r for r in out["rows"] if r["R"] == 5. and r["B"] == 15.)
    out["D2_5m_15T"] = dict(offset_over_a=d2["offset_over_a"], hand=.091, ratio=d2["offset_over_a"]/.091,
                            n_pk=d2["n_pk"], p_pk_MPa=d2["p_pk_Pa"]/1e6)
    a4 = next(r for r in out["rows"] if r["R"] == 6.9 and r["B"] == 18.)
    out["A4_6p9m_18T"] = dict(offset_over_a=a4["offset_over_a"], hand=.088, B_inner_plasma_T=a4["clearance"]["B_inner_plasma_T"])
    passing = [r for r in out["rows"] if not r["fails"]]
    out["passing_rows"] = [(r["R"], r["B"]) for r in passing]
    out["verdict"] = "PASSES" if passing else "FAILS"
    return out


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE/"g1.json"
    if path.exists() and not args.force:
        print("cached", flush=True)
    else:
        t0, w0 = time.process_time(), time.time()
        res = run()
        res["cpu_s"], res["wall_s"] = time.process_time()-t0, time.time()-w0
        path.write_text(json.dumps(res, default=float, indent=1))
        OUT.write_text(json.dumps(res, default=float, indent=1))
        print(f"done {res['cpu_s']:.1f} cpu s", flush=True)


if __name__ == "__main__":
    main()
