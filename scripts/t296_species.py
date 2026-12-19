"""T-296. Species-resolved budget: electrons and ions balanced separately at fixed T_i = 30 keV, solving for T_e.

Imports the sealed T-290 (t290_budget) and T-295 results; nothing in them is changed. Seconds of CPU, no sampling.

Ledger per row (MW, positive = needs external heat, negative = surplus needing a sink), audit convention
(notes/t294_omissions_audit.md section 2.2):
  D_e = end electrons + bremsstrahlung (base + fast-alpha increment) + synchrotron - A_e - X
  D_i = direct + pumped fuel ions - A_i + X
  A_e = h_e D (3520 + share)            electron alpha heat, h_e the electron heat of birth (T-291)
  A_i = alpha_total - A_e               alpha_total = D [3520 f_g - E_pair + share f_g - P_H E_out] (T-283)
  X   = Coulomb exchange ions -> electrons (t228_exchange.exchange at n = 5e19, T_i, T_e)
D_e + D_i = 300 - (room before support) at T_e = T_i, where X = 0.

Fixed T_i keeps fusion power, the ion collision clock, the direct lifetimes and exit energies (units of T_i), the
pump, the plug potential in kV and the reacting-pair and helium terms. With T_e free:
  electron barrier z (units of T_e): F(z) R(z) shape(z) j (T_e / 30)^1.5 = shape(x0) d0, j = d + p + 2a (phi = 1)
    unchanged; F and the exit excess delta(z) from T-287 (coincident; R_p 0.3 low-field drop); R(z) = 1, or the
    relativistic electron-time factor of estimate_stage3a_axial_potential (sensitivity);
  end electrons K (T_e / 30) (z + delta(z)) j, K = n T_i V; wall potential z T_e (kV);
  bremsstrahlung and synchrotron from the lab functions at T_e (n_e = n (1 + 2r) for the fast-alpha electrons);
  alpha (scored): findings/t297_alpha_te.json, the field's mask (2.5 T uses 3 T's), linear in T_e between 15 and
    30 keV, applied as the change from T-297's own T_e = 30 record to the row's equal-temperature f_g, P_H, heat of
    birth (e; D + T), fast fraction (ratio) and hard-edge loss, so that T_e = T_i reproduces T-290 exactly.
  alpha (sensitivity column): the chair's placeholder, T-291's values with the electron heat of birth raised by 0,
    5, 11, 17 points at T_e = 30, 25, 20, 15 keV and f_g by 2 points per 5 keV of cooling, P_H and r unchanged.
  Both: linear between points, the end segments extended outside 15-30 keV (flagged).
Solutions over T_e in [12, 34] keV: (a) minimum of H = max(0, D_e) + max(0, D_i); (b) D_i = 0 (no ion sink) and
D_e there. Margin after the 40 MW = 300 - 40 - H. T_e outside [15, 30] keV is flagged as extrapolated.
Sensitivities, separate: relativistic electron time; T-291 hard-edge alpha loss split between the species by the
measured heat shares; external heating to electrons only (ECRH: minimise max(0, D_e) subject to D_i <= 0).
Rows: 5, 4, 3 T at 180 kV (T-290); T-295's +100 MW (helium 45 keV) threshold voltage per field and geometry,
inputs interpolated linearly in x between T-295's bracketing grid rows. Helium at 45 keV and over the plug.

Modes (Rule W launcher, CPU slot): score.
"""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from c17_batches import ROOT, MIRROR, digest, encode
import estimate_stage3a_axial_potential as ax
import t228_exchange as tx
import t275_closure as tc
import t290_budget as tb2
import zero_d_advanced_fuels as fuel

tb = tb2.tb
HERE = ROOT/"scripts/t296_species.py"
OUT = ROOT/"findings/t296_species.json"
BACKUP = MIRROR/"t296"
T290 = ROOT/"findings/t290_budget.json"
T295 = ROOT/"findings/t295_map.json"
T297 = ROOT/"findings/t297_alpha_te.json"
T291 = tb2.T291
CODE = [HERE, ROOT/"scripts/t290_budget.py", ROOT/"scripts/t283_budget.py", ROOT/"scripts/t275_closure.py",
        ROOT/"scripts/t228_exchange.py", ROOT/"scripts/estimate_stage3a_axial_potential.py",
        ROOT/"scripts/zero_d_advanced_fuels.py", ROOT/"scripts/t295_map.py"]
INPUTS = tb2.INPUTS + [T290, T295, T297]
T_I = 30.
TE_LO, TE_HI, TE_STEP = 12., 34., .05
TE_TABLE = (34., 30., 25., 20., 15., 12.)
TE_VALID = (15., 30.)
KINDS = ("coin", "rp0.3")
HELIUM = ("45", "plug")
E_SHIFT = ((15., .17), (20., .11), (25., .05), (30., 0.))    # chair's forecast: 53 -> 58 -> 64 -> 70% at 3 T
RETENTION_PER_KEV = .02/5.
AUDIT = {5.: dict(D_e=331.9, D_i=-67.9), 3.: dict(D_e=94.4, D_i=-114.6)}
MASK = {**tb2.T291_MASK, 2.5: tb2.T291_MASK[3.]}


def te_grid():
    return np.round(np.arange(TE_LO, TE_HI+TE_STEP/2, TE_STEP), 10)


# ---------------------------------------------------------------- alpha inputs against T_e

def heat_shares(B0):
    h = json.loads(T291.read_bytes())["production"][MASK[B0]]["heat_split_1024"]
    return {s: h[f"of_birth_{s}"]["value"] for s in ("e", "D", "T")}


def lin(points, x):
    """Piecewise linear through sorted (x, y) points; end segments extended outside."""
    xs, ys = [p[0] for p in points], [p[1] for p in points]
    i = max(0, min(len(xs)-2, sum(1 for v in xs if v <= x)-1))
    return ys[i]+(ys[i+1]-ys[i])*(x-xs[i])/(xs[i+1]-xs[i])


T297_KEYS = ("f_g", "P_H", "h_e", "h_i", "r_fast", "edge_delta")


def t297_table():
    """{mask: {T_e: record}} from findings/t297_alpha_te.json (T_i = 30 keV)."""
    out = {}
    for r in json.loads(T297.read_bytes())["table"]:
        if r["T_i_keV"] != T_I:
            raise ValueError("T-297 record not at T_i = 30 keV")
        h = r["heat_of_birth"]
        out.setdefault(r["mask"], {})[float(r["T_e_keV"])] = dict(
            f_g=r["f_g"], P_H=r["P_H"], h_e=h["e"], h_i=h["D"]+h["T"], r_fast=r["n_fast_over_n"],
            edge_delta=r["f_g"]-r["edge_f_g_weighted_matching_field"])
    for m, v in out.items():
        if sorted(v) != [15., 20., 25., 30.]:
            raise ValueError(f"T-297 mask {m}: T_e set {sorted(v)}")
    return out


_T297 = {}


def t297_at(B0, T_e):
    """T-297 quantities at T_e for the field's mask, linear in T_e between 15 and 30 keV (end segments extended,
    flagged by the caller), and their T_e = 30 values."""
    if not _T297:
        _T297.update(t297_table())
    tab = _T297[MASK[B0]]
    pts = sorted(tab)
    return ({k: lin([(t, tab[t][k]) for t in pts], T_e) for k in T297_KEYS}, tab[30.])


def alpha_at(row, T_e, model="t297"):
    """f_g, P_H, electron and ion heat of birth (h_e, h_i), fast fraction r and the hard-edge f_g loss at T_e.

    model "t297" (scored): the row's equal-temperature inputs (T-291 / T-290, T-295's voltage shift) plus T-297's
    measured change from its own T_e = 30 record, so T_e = T_i reproduces T-290 exactly; r scaled by T-297's ratio.
    model "placeholder" (sensitivity): the chair's forecast shifts on T-291's values."""
    h = heat_shares(row["B0"])
    if model == "t297":
        if not T297.exists():
            raise FileNotFoundError("findings/t297_alpha_te.json missing: score with model='placeholder'")
        v, v30 = t297_at(row["B0"], T_e)
        return dict(f_g=row["f_g"]+v["f_g"]-v30["f_g"], P_H=row["P_H"]+v["P_H"]-v30["P_H"],
                    h_e=h["e"]+v["h_e"]-v30["h_e"], h_i=h["D"]+h["T"]+v["h_i"]-v30["h_i"],
                    r_fast=row["r_fast"]*v["r_fast"]/v30["r_fast"],
                    edge_delta=edge_delta(row["B0"])+v["edge_delta"]-v30["edge_delta"],
                    source="T-297 measured (mask per field, 2.5 T uses 3 T's), applied as the change from its "
                           "T_e = 30 keV record; linear in T_e, extrapolated outside 15-30 keV")
    shift = lin(E_SHIFT, T_e)
    dr = RETENTION_PER_KEV*(T_I-T_e)
    return dict(f_g=row["f_g"]+dr, P_H=row["P_H"], h_e=h["e"]+shift, h_i=h["D"]+h["T"]+dr-shift,
                r_fast=row["r_fast"], edge_delta=edge_delta(row["B0"]),
                source="placeholder (sensitivity): T-291 at T_e = T_i, electron heat of birth +0/+5/+11/+17 points "
                       "at 30/25/20/15 keV, f_g +2 points per 5 keV of cooling, P_H and r unchanged")


def edge_delta(B0):
    """T-291 hard-edge exposure: f_g minus the edge-weighted f_g at the matching field (2.5 T: the 3 T value)."""
    al = tb2.alpha_inputs(3. if B0 == 2.5 else B0)
    return al["f_g"]-al["edge"]["f_g_weighted"]["value"]


# ---------------------------------------------------------------- ledger

def exchange_MW(c, T_e):
    """Ions -> electrons (MW), positive when T_i > T_e."""
    return -tx.exchange(tc.N, T_I, T_e)[0]*c["ref"]["V"]/1e6


def ledger(c, row, ec, kind, T_e, he="45", rel=False, edge=False, model="t297"):
    ref = c["ref"]
    V = ref["V"]
    K = ref["nt"]*V/1e6
    F, dl = ec[kind]["F"], ec[kind]["delta"]
    d_s = [.5/t for t in row["tau"]]
    j = sum(d_s)+row["p"]+2*c["a"]
    target = tc.shape(ref["x0"])*ref["d0"]
    g = (T_e/T_I)**1.5
    T_J = T_e*fuel.KEV
    rf = (lambda z: ax.relativistic_factor(z, T_J)) if rel else (lambda z: 1.)
    z = brentq(lambda z: F(z)*rf(z)*tc.shape(z)*j*g-target, .1, 80., xtol=1e-14, rtol=1e-14, maxiter=500)
    end = K*(T_e/T_I)*(z+dl(z))*j
    al = alpha_at(row, T_e, model)
    r, n = al["r_fast"], tc.N
    ne = n*(1+2*r)
    b0 = fuel.brems_W_m3(n, 1., T_e)*V/1e6
    bf = fuel.brems_W_m3(ne, (1+4*r)/(1+2*r), T_e)*V/1e6-b0
    sy = fuel.sync_W_m3(ne, T_e, row["B0"], tb2.A_PLASMA, tb2.R_W)*V/1e6
    W = c["D"]*(tb.E_COLD+c["share"])
    f_g, A_e = al["f_g"], al["h_e"]*W
    if edge:
        lost = al["edge_delta"]
        f_g -= lost
        A_e -= lost*W*al["h_e"]/(al["h_e"]+al["h_i"])
    e_out = tb.E_H if he == "45" else (1+2*row["x"])*tc.T_KEV
    total = c["D"]*(tb.E_COLD*f_g-c["e_pair"]+c["share"]*f_g-al["P_H"]*e_out)
    A_i = total-A_e
    X = exchange_MW(c, T_e)
    direct = K*sum(q*e for q, e in zip(d_s, row["eps"]))
    pumped = K*row["e_pump"]*row["p"]
    D_e = end+b0+bf+sy-A_e-X
    D_i = direct+pumped-A_i+X
    return dict(T_e=T_e, D_e=D_e, D_i=D_i, x_e=z, wall_kV=z*T_e, end_electrons=end, brems_base=b0, brems_fast=bf,
                sync=sy, alpha_e=A_e, alpha_i=A_i, alpha_total=total, exchange=X, direct=direct, pumped=pumped,
                F=F(z), delta=dl(z), rel_factor=rf(z), h_e=al["h_e"], f_g=f_g)


def solve(c, row, ec, kind, he, rel=False, edge=False, model="t297"):
    te = te_grid()
    L = [ledger(c, row, ec, kind, t, he, rel, edge, model) for t in te]
    De, Di = np.array([q["D_e"] for q in L]), np.array([q["D_i"] for q in L])

    def H(t):
        q = ledger(c, row, ec, kind, t, he, rel, edge, model)
        return max(0., q["D_e"])+max(0., q["D_i"])
    h = np.maximum(De, 0.)+np.maximum(Di, 0.)
    sink = -np.minimum(De, 0.)-np.minimum(Di, 0.)
    flat = h <= 1e-9
    if flat.any():
        # Zero external heating over a range of T_e: report the range, pick the point needing the least sink.
        i = int(np.argmin(np.where(flat, sink, np.inf)))
        t_a = float(te[i])
        zero_range = [float(te[flat].min()), float(te[flat].max())]
    else:
        i = int(np.argmin(h))
        lo, hi = te[max(i-1, 0)], te[min(i+1, len(te)-1)]
        t_a = float(minimize_scalar(H, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-6)).x)
        if H(t_a) > h[i]:
            t_a = float(te[i])
        zero_range = None
    a = ledger(c, row, ec, kind, t_a, he, rel, edge, model)
    Ha = max(0., a["D_e"])+max(0., a["D_i"])
    out = dict(min_heating=dict(**pick(a), heating_MW=Ha, margin_after40_MW=260.-Ha, taker=taker(a),
                                sink_MW=-min(0., a["D_e"])-min(0., a["D_i"]),
                                signed_after40_MW=260.-a["D_e"]-a["D_i"], zero_heating_T_e_range=zero_range,
                                extrapolated=not TE_VALID[0] <= t_a <= TE_VALID[1],
                                at_scan_edge=bool(i in (0, len(te)-1))))
    s = np.where(np.sign(Di[:-1]) != np.sign(Di[1:]))[0]
    if len(s):
        k = int(s[-1])
        t_b = brentq(lambda t: ledger(c, row, ec, kind, t, he, rel, edge, model)["D_i"], te[k], te[k+1], xtol=1e-10)
        b = ledger(c, row, ec, kind, t_b, he, rel, edge, model)
        out["no_ion_sink"] = dict(**pick(b), heating_MW=max(0., b["D_e"]), margin_after40_MW=260.-max(0., b["D_e"]),
                                  signed_after40_MW=260.-b["D_e"]-b["D_i"],
                                  extrapolated=not TE_VALID[0] <= t_b <= TE_VALID[1], crossings=len(s))
    else:
        out["no_ion_sink"] = dict(T_e=None, note="D_i does not cross zero in 12-34 keV",
                                  D_i_range=[float(Di.min()), float(Di.max())])
    ok = Di <= 0.
    if ok.any():
        e = np.where(ok, np.maximum(De, 0.), np.inf)
        best = e <= e.min()+1e-9
        k = int(np.argmin(np.where(best, sink, np.inf)))
        q = L[k]
        out["electrons_only"] = dict(**pick(q), heating_MW=max(0., q["D_e"]), margin_after40_MW=260.-max(0., q["D_e"]),
                                     sink_MW=float(sink[k]), signed_after40_MW=260.-q["D_e"]-q["D_i"],
                                     extrapolated=not TE_VALID[0] <= q["T_e"] <= TE_VALID[1],
                                     resolution_keV=TE_STEP)
    else:
        out["electrons_only"] = dict(T_e=None, note="D_i > 0 everywhere: ions need heat electrons cannot give")
    out["curve"] = dict(T_e=[float(t) for t in te[::20]], D_e=[float(v) for v in De[::20]],
                        D_i=[float(v) for v in Di[::20]])
    return out


def pick(q):
    return {k: float(q[k]) for k in ("T_e", "D_e", "D_i", "x_e", "wall_kV", "exchange", "end_electrons", "sync",
                                     "alpha_e", "alpha_i", "F", "delta")}


def taker(q):
    e, i = q["D_e"] > 0, q["D_i"] > 0
    return "both" if e and i else "electrons" if e else "ions" if i else "none"


# ---------------------------------------------------------------- rows

def rows():
    t290 = json.loads(T290.read_bytes())["rows"]
    out = {f"{B0:g}T/180kV": dict(t290[f"B{B0:g}"]["inputs"], kinds=list(KINDS), source="T-290")
           for B0 in tb2.FIELDS}
    if not T295.exists():
        return out, "T-295 not scored: threshold rows omitted"
    t295 = json.loads(T295.read_bytes())
    xs = (4.5, 5.25, 6., 7.)
    notes = []
    for B0 in (5., 4., 3., 2.5):
        for kind in KINDS:
            th = t295["thresholds"][f"B{B0:g}/{kind}/he45/100"]
            if th["status"] == "above_grid_top":
                notes.append(f"{B0:g} T {kind}: +100 MW not reached by 210 kV (margin {th['margin_at_top_MW']:.1f})")
                continue
            if th["status"] == "at_or_below_grid_floor":
                x, (xa, xb) = 4.5, (4.5, 5.25)
            else:
                x = th["x"]
                xa, xb = (min(xs, key=lambda v: abs(v-k/30.)) for k in th["bracket_kV"])
            A = t295["rows"][f"B{B0:g}/x{xa:g}"]["inputs"]
            B = t295["rows"][f"B{B0:g}/x{xb:g}"]["inputs"]
            w = (x-xa)/(xb-xa)
            mix = lambda a, b: a+(b-a)*w
            row = dict(A, x=x, kv=f"{30*x:.1f}", tau=[mix(a, b) for a, b in zip(A["tau"], B["tau"])],
                       eps=[mix(a, b) for a, b in zip(A["eps"], B["eps"])],
                       **{k: mix(A[k], B[k]) for k in ("p", "e_pump", "f_g", "P_H")},
                       kinds=[kind], threshold=th, bracket_x=[xa, xb], weight=w,
                       source=f"T-295 +100 MW threshold ({kind}, helium 45 keV), inputs linear in x"
                              + ("; at or below 135 kV: the 135 kV row" if th["status"] != "interpolated" else "")
                              + ("; 2.5 T alpha from the 3 T mask (flagged)" if B0 == 2.5 else ""))
            out[f"{B0:g}T/threshold_{kind}"] = row
    return out, "; ".join(notes)


# ---------------------------------------------------------------- checks

def equal_t_checks(c, rws, ec):
    """At T_e = T_i: D_e + D_i = 300 - room before support (T-290 stored), and the audit's 5 / 3 T numbers."""
    t290 = json.loads(T290.read_bytes())["rows"]
    out, worst = {}, 0.
    for B0 in tb2.FIELDS:
        row = rws[f"{B0:g}T/180kV"]
        for kind in KINDS:
            for he in HELIUM:
                q = ledger(c, row, ec, kind, T_I, he)
                room = t290[f"B{B0:g}"]["cases"][f"{kind}/phi1/he{he}"]["before40_MW"]
                err = q["D_e"]+q["D_i"]-(300.-room)
                worst = max(worst, abs(err))
                out[f"{B0:g}T/{kind}/he{he}"] = dict(D_e=q["D_e"], D_i=q["D_i"], sum_minus_300_less_room=err,
                                                     lines=pick(q), brems_base=q["brems_base"],
                                                     brems_fast=q["brems_fast"], direct=q["direct"],
                                                     pumped=q["pumped"], alpha_total=q["alpha_total"])
    audit = {f"{B0:g}T": dict(mine={k: out[f"{B0:g}T/rp0.3/he45"][k] for k in ("D_e", "D_i")}, audit=v,
                              diff={k: out[f"{B0:g}T/rp0.3/he45"][k]-v[k] for k in v})
             for B0, v in AUDIT.items()}
    return out, worst, audit


def exchange_check(c):
    h = .05
    slope = (exchange_MW(c, T_I-h)-exchange_MW(c, T_I+h))/(2*h)
    return dict(MW_per_keV_at_30=slope, X_at_24_MW=exchange_MW(c, 24.), audit_MW_per_keV=7.3,
                within_10pct=bool(abs(slope/7.3-1) < .1))


# ---------------------------------------------------------------- score

def score():
    c = tb.constants()
    ec = tb2.electron_corrections()
    rws, row_notes = rows()
    eq, worst, audit = equal_t_checks(c, rws, ec)
    xc = exchange_check(c)
    results, tables = {}, {}
    for label, row in rws.items():
        for kind in row["kinds"]:
            for he in HELIUM:
                key = f"{label}/{kind}/he{he}"
                base = solve(c, row, ec, kind, he)
                results[key] = dict(
                    base=base, relativistic=solve(c, row, ec, kind, he, rel=True),
                    hard_edge=solve(c, row, ec, kind, he, edge=True),
                    placeholder_alpha=solve(c, row, ec, kind, he, model="placeholder"),
                    equal_T=pick(ledger(c, row, ec, kind, T_I, he)),
                    pooled_after40_MW=260.-sum(ledger(c, row, ec, kind, T_I, he)[k] for k in ("D_e", "D_i")))
                tables[key] = [dict(pick(q), h_e=q["h_e"], f_g=q["f_g"], brems_MW=q["brems_base"]+q["brems_fast"])
                               for q in (ledger(c, row, ec, kind, t, he) for t in TE_TABLE)]
    checks = dict(equal_T_sum_vs_t290_worst_MW=worst, audit=audit, exchange=xc,
                  audit_within_2MW=bool(all(abs(d) <= 2. for v in audit.values() for d in v["diff"].values())))
    checks["passed"] = bool(worst <= .1 and xc["within_10pct"])
    alpha_src = alpha_at(rws["5T/180kV"], 25.)["source"]
    doc = dict(test="T-296", T_i_keV=T_I, T_e_scan=[TE_LO, TE_HI, TE_STEP], alpha_source=alpha_src,
               rows={k: {q: v for q, v in r.items()} for k, r in rws.items()}, row_notes=row_notes,
               equal_T=eq, tables_vs_T_e=tables, results=results, checks=checks,
               notes=["MW; D positive needs external heat, negative is a surplus needing a sink.",
                      "Margin after 40 = 300 - 40 - [max(0, D_e) + max(0, D_i)]; pooled = 260 - (D_e + D_i) at "
                      "T_e = T_i.",
                      "Fixed T_i = 30 keV: fusion, direct lifetimes, exit energies, pump and plug potential in kV "
                      "unchanged. Electron collision time scaled as T_e^1.5 (Coulomb logarithm held).",
                      "Exchange at n = 5e19 (fast-alpha electrons not added to the exchange).",
                      "Threshold rows: T-295's helium-45 +100 MW voltage per geometry, inputs linear in x."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS if p.exists()})
    data_b = encode(_clean(doc))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_b)
        if digest(path.read_bytes()) != digest(data_b):
            raise ValueError(f"readback {path}")
    print(digest(data_b), json.dumps(dict(worst=worst, audit=audit, exchange=xc)), flush=True)
    return 0


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items() if not callable(v)}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("score",))
    parser.parse_args()
    return score()


if __name__ == "__main__":
    raise SystemExit(main())
