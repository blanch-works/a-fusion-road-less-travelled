"""T-301. The species-resolved budget (T-296, sealed, imported) with T-298's measured profile pump rates, the pump
ceilings, and the Astra desk's stressed 3 T ledger (notes/t299_veto.md section 6).

1. Clean re-score with T-296's own solver (t296_species.solve: (a) minimum of max(0, D_e) + max(0, D_i), ties to the
   least sink; (b) D_i = 0; electrons-only heating; margin after 40 = 260 - heating; signed pooled 260 - (D_e + D_i)
   at T_e = T_i alongside). Rows: 5, 4, 3 T at 180 kV (T-290), 2.5 T at 180 kV (T-295's x 6 row, alpha from the 3 T
   mask, flagged) and T-295's +100 MW threshold rows as in T-296. Pump: flat (the row's own) beside T-298's S, M, Lg
   (180 kV, 5 T) scaled by B0 / 5 T and by the row's T-295 voltage ratio to the flat 180 kV value (inherited: T-298
   ran only at 180 kV). A separate column replaces the pumped-ion energy by T-298's entry-rate-weighted removal energy
   W_rem, times the row's ratio of pumped energies to the 180 kV value.
2. Pump ceilings at 180 kV per field: the pump rate at which the margin after 40 MW is +100 and 0 MW, for (a) and for
   electrons-only heating; in the field's units and as an M-family flare length L = (p_5T - intercept) / slope (T-298's
   straight line). Root-found on a monotone shortcut ((a): max(0, D_i) where D_e = 0; electrons-only: max(0, D_e) where
   D_i = 0) and checked against the full solver at every root.
3. Stressed 3 T ledger at 180 kV, R_p 0.3 electrons, as the desk: its four columns (30, 24 keV x flat and its M
   forecast 0.104 x 3/5) with its stress lines (edge cut split by T-297 heat shares; relativistic time shift as the
   first iterate I_e T_e [-0.95 ln R]; choke radiation 19 / 10 MW; helium at (1 + 2x) T = 390 keV; gross peak and
   barrier 28, beam 118, anchor 11; no credited returns). Total = support + [D_e]+ + [D_i]+, room = 300 - total. Then
   the measured M and S pumps at 24 keV on the desk's lines, and with T-300's machine values (beam 119.76 MW; choke
   through T-300's L_25 at 20, 24, 30 keV) at the T_e of least total.

Modes (Rule W launcher, CPU slot): score.
"""
import argparse
import functools
import json
import math

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from c17_batches import ROOT, MIRROR, digest, encode
import t296_species as t6
import t298_geometry as g298

tb2, tb, tc = t6.tb2, t6.tb, t6.tc
HERE = ROOT/"scripts/t301_budget.py"
OUT = ROOT/"findings/t301_budget.json"
BACKUP = MIRROR/"t301"
T296 = ROOT/"findings/t296_species.json"
T298 = ROOT/"findings/t298_pump_profile.json"
T300 = ROOT/"findings/t300_veto_check.json"
CODE = [HERE, ROOT/"scripts/t296_species.py", ROOT/"scripts/t298_geometry.py"] + t6.CODE[1:]
INPUTS = t6.INPUTS + [T296, T298, T300]
CASES = ("S", "M", "Lg")
PUMPS = ("flat",) + CASES
FIELDS = (5., 4., 3., 2.5)
KINDS, HELIUM = t6.KINDS, t6.HELIUM
TARGETS = (100., 0.)
DESK = dict(peak_barrier=28., beam=118., anchor=11., choke={30.: 19., 24.: 10.}, p_M=.104*3/5,
            totals={"30/flat": 322., "30/M_desk": 407., "24/flat": 188., "24/M_desk": 255.},
            D={"30/flat": (165., -55.), "30/M_desk": (250., -43.), "24/flat": (-16., 31.), "24/M_desk": (55., 43.)})
SOLS = (("a", "min_heating"), ("b", "no_ion_sink"), ("electrons_only", "electrons_only"))

# Runtime memo of two pure file reads inside the sealed module (same values, read once); the module file is unchanged.
t6.heat_shares = functools.lru_cache(maxsize=None)(t6.heat_shares)
t6.edge_delta = functools.lru_cache(maxsize=None)(t6.edge_delta)


def pos(v):
    return max(0., v)


# ---------------------------------------------------------------- inputs

def pump298():
    d = json.loads(T298.read_bytes())
    nu = {s: g298.nu_entry(s) for s in ("D", "T")}
    out = {}
    for k in CASES:
        r = d["cases"][f"{k}_iii"]
        ps = r["per_species"]
        w = {s: nu[s]*ps[s]["P"] for s in nu}
        out[k] = dict(p5=r["p"], se5=r["se"], W_rem=sum(w[s]*ps[s]["W_rem"] for s in w)/sum(w.values()),
                      W_rem_species={s: ps[s]["W_rem"] for s in nu}, P_species={s: ps[s]["P"] for s in nu},
                      p_from_species=.5*sum(w.values()), p_last_iteration=r["p_last_iteration"])
    ln = d["length"]
    return dict(cases=out, nu_entry=nu, slope=ln["slope"], intercept=ln["intercept"], L=dict(zip(CASES, ln["L"])),
                status=d["status"])


def rows():
    base, notes = t6.rows()
    t295 = json.loads(t6.T295.read_bytes())
    base["2.5T/180kV"] = dict(t295["rows"]["B2.5/x6"]["inputs"], kinds=list(KINDS),
                              source="T-295 2.5 T 180 kV row (alpha from the 3 T mask, flagged)")
    return base, notes


def flat180(rws):
    r5 = rws["5T/180kV"]
    return r5["p"], r5["e_pump"]


def with_pump(row, P, ref, case, removal=False):
    """Row with pump ``case``: flat keeps the row's rate; S / M / Lg are T-298 x B0/5 x the row's voltage ratio
    (inherited from T-295 through the row's flat rate). ``removal`` sets the pumped energy to T-298's W_rem x the
    row's ratio of pumped energies."""
    p5, e5 = ref
    vr = row["p"]/(p5*row["B0"]/5.)
    r = dict(row, pump=case, voltage_ratio_inherited=vr, e_ratio_inherited=row["e_pump"]/e5)
    if case != "flat":
        q = P["cases"][case]
        r.update(p=q["p5"]*row["B0"]/5.*vr, p_se=q["se5"]*row["B0"]/5.*vr)
        if removal:
            r["e_pump"] = q["W_rem"]*row["e_pump"]/e5
    return r


# ---------------------------------------------------------------- clean solutions

KEEP = ("T_e", "D_e", "D_i", "heating_MW", "margin_after40_MW", "signed_after40_MW", "sink_MW", "wall_kV", "x_e",
        "zero_heating_T_e_range", "extrapolated", "at_scan_edge", "note", "D_i_range", "exchange", "end_electrons",
        "sync")


def solve(c, row, ec, kind, he):
    s = t6.solve(c, row, ec, kind, he)
    out = {}
    for name, key in SOLS:
        q = s[key]
        o = {k: q[k] for k in KEEP if k in q}
        if q.get("T_e") is not None:
            o["taker"] = t6.taker(q)
            o["taker_0p5MW"] = t6.taker(dict(D_e=q["D_e"]-.5, D_i=q["D_i"]-.5))
            o["sink_MW"] = -min(0., q["D_e"])-min(0., q["D_i"])
        out[name] = o
    return out


def fast_margins(c, row, ec, kind, he):
    """Monotone shortcut: (a) 260 - max(0, D_i) at D_e = 0; electrons-only 260 - max(0, D_e) at D_i = 0."""
    L = functools.lru_cache(maxsize=None)(lambda t: t6.ledger(c, row, ec, kind, t, he))
    lo, hi = t6.TE_LO, t6.TE_HI
    fe, fi = (lambda t: L(t)["D_e"]), (lambda t: L(t)["D_i"])
    if fe(lo)*fe(hi) < 0:
        t_a = brentq(fe, lo, hi, xtol=1e-9)
        m_a = 260.-pos(fi(t_a))
    else:
        t_a = lo if fe(lo) > 0 else hi
        m_a = 260.-pos(fe(t_a))-pos(fi(t_a))
    if fi(lo)*fi(hi) < 0:
        t_b = brentq(fi, lo, hi, xtol=1e-9)
        m_e = 260.-pos(fe(t_b))
    elif fi(lo) <= 0 and fi(hi) <= 0:
        t_b = t_a if fe(lo)*fe(hi) < 0 else lo
        m_e = 260.-pos(fe(t_b))
    else:
        t_b, m_e = None, None
    return dict(a=m_a, electrons_only=m_e, T_e_a=t_a, T_e_e=t_b)


def ceiling(c, row, ec, kind, he, target, which):
    def f(p):
        m = fast_margins(c, dict(row, p=p), ec, kind, he)[which]
        return (-1e3 if m is None else m)-target
    lo, hi = 1e-4, row["p"]
    if f(lo) < 0:
        return dict(p=None, target=target, note="below the target even with no pump")
    while f(hi) > 0:
        hi *= 1.5
        if hi > 3.:
            return dict(p=None, target=target, note="above the target for p up to 3 s^-1")
    p = brentq(f, lo, hi, xtol=1e-10)
    full = solve(c, dict(row, p=p), ec, kind, he)
    # (a) is continuous in T-296's solver; electrons-only there picks a 0.05 keV grid point, so the shortcut is checked
    # against the continuous D_i = 0 solution (b), and the grid value is kept beside it.
    cont = full["a" if which == "a" else "b"]
    return dict(p=p, target=target, full_solver_margin=cont.get("margin_after40_MW"), T_e=cont.get("T_e"),
                taker=cont.get("taker_0p5MW"),
                grid_electrons_only_margin=full["electrons_only"].get("margin_after40_MW"))


# ---------------------------------------------------------------- stressed ledger (desk section 6)

def choke_fn():
    d = json.loads(T300.read_bytes())["item4"]
    pts = sorted((float(k[:-3]), v["L25_both_ends"], v["P_MW"]) for k, v in d.items()
                 if k.endswith("keV") and k[:-3].replace(".", "", 1).isdigit())
    shape = lambda t: (t/30.)**2.5*(1+2.5*t/511.)/(1+75./511.)
    l30, p30 = [(q[1], q[2]) for q in pts if q[0] == 30.][0]
    coef = p30/l30
    L25 = lambda t: t6.lin([(q[0], q[1]) for q in pts], t)
    return (lambda t: coef*L25(t)*shape(t)), {f"{q[0]:g}": q[2] for q in pts}, coef


def beam300():
    return json.loads(T300.read_bytes())["item2"]["16x32"]["MW_at_0p3s"]


def desk_rel_shift(q):
    """First iterate: electron current x T_e x -0.95 ln[(1 + 15 th/8)/(1 + 2 th x_e)], th = T_e/511; the end-electron
    line is K (T_e/30) (x_e + delta) j, so the current x T_e is that line over (x_e + delta)."""
    th = q["T_e"]/511.
    return q["end_electrons"]/(q["x_e"]+q["delta"])*(-.95*math.log((1+15*th/8)/(1+2*th*q["x_e"])))


def stressed(c, row, ec, T_e, p, beam, choke, e_pump=None):
    r = dict(row, p=p, **({} if e_pump is None else dict(e_pump=e_pump)))
    q0 = t6.ledger(c, r, ec, "rp0.3", T_e, "45")
    qe = t6.ledger(c, r, ec, "rp0.3", T_e, "45", edge=True)
    qh = t6.ledger(c, r, ec, "rp0.3", T_e, "plug", edge=True)
    ln = dict(electron_escape=q0["end_electrons"], free_free=q0["brems_base"]+q0["brems_fast"],
              synchrotron=q0["sync"], electron_alpha=-q0["alpha_e"], exchange_e=-q0["exchange"], D_e_clean=q0["D_e"],
              direct=q0["direct"], pumped=q0["pumped"], ion_alpha=-q0["alpha_i"], exchange_i=q0["exchange"],
              D_i_clean=q0["D_i"], edge_e=q0["alpha_e"]-qe["alpha_e"], relativistic=desk_rel_shift(q0),
              choke=choke(T_e) if callable(choke) else choke, edge_i=q0["alpha_i"]-qe["alpha_i"],
              hot_helium=qe["alpha_i"]-qh["alpha_i"])
    De = ln["D_e_clean"]+ln["edge_e"]+ln["relativistic"]+ln["choke"]
    Di = ln["D_i_clean"]+ln["edge_i"]+ln["hot_helium"]
    support = dict(peak_barrier=DESK["peak_barrier"], beam=beam, anchor=DESK["anchor"])
    total = sum(support.values())+pos(De)+pos(Di)
    return dict(T_e=T_e, p=p, e_pump=r["e_pump"], lines=ln, D_e=De, D_i=Di, support=support, total=total,
                room=300.-total, sink=-min(0., De)-min(0., Di),
                sink_species="e" if De < 0 else "i" if Di < 0 else None, wall_kV=q0["wall_kV"], x_e=q0["x_e"],
                f_g=q0["f_g"], h_e=q0["h_e"])


def least_total(c, row, ec, p, beam, choke, e_pump=None):
    f = functools.lru_cache(maxsize=None)(lambda t: stressed(c, row, ec, t, p, beam, choke, e_pump)["total"])
    te = np.round(np.arange(t6.TE_LO, t6.TE_HI+.125, .25), 10)
    tot = [f(float(t)) for t in te]
    i = int(np.argmin(tot))
    lo, hi = float(te[max(i-1, 0)]), float(te[min(i+1, len(te)-1)])
    t = float(minimize_scalar(f, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-7)).x)
    t = t if f(t) <= tot[i] else float(te[i])
    s = stressed(c, row, ec, t, p, beam, choke, e_pump)
    near = [t]+[float(x) for x, v in zip(te, tot) if v <= s["total"]+1.]
    return dict(s, within_1MW_T_e=[min(near), max(near)], at_scan_edge=bool(i in (0, len(te)-1)),
                extrapolated=not t6.TE_VALID[0] <= t <= t6.TE_VALID[1],
                curve=dict(T_e=[float(x) for x in te[::4]], total=[float(v) for v in tot[::4]]))


# ---------------------------------------------------------------- score

def regression(new, old):
    """New flat minus T-296 stored, per solution: margin and T_e (both missing counts as zero)."""
    d = {}
    for a, b in SOLS:
        for f in ("margin_after40_MW", "T_e"):
            nv, ov = new[a].get(f), old[b].get(f)
            d[f"{a}/{f}"] = 0. if nv is None and ov is None else math.inf if nv is None or ov is None else nv-ov
    return d


def score():
    from opentrap.runctl import PauseRequest
    pause = PauseRequest()
    if pause.requested():
        return 3
    c = tb.constants()
    ec = tb2.electron_corrections()
    P = pump298()
    rws, notes = rows()
    ref = flat180(rws)
    t296 = json.loads(T296.read_bytes())["results"]
    clean, reg = {}, {}
    for label, row in rws.items():
        for kind in row["kinds"]:
            for he in HELIUM:
                if pause.requested():
                    return 3
                for case in PUMPS:
                    for removal in ((False,) if case == "flat" else (False, True)):
                        r = with_pump(row, P, ref, case, removal)
                        key = f"{label}/{kind}/he{he}/{case}"+("/W_rem" if removal else "")
                        eq = t6.ledger(c, r, ec, kind, t6.T_I, he)
                        clean[key] = dict(p=r["p"], p_se=r.get("p_se"), e_pump=r["e_pump"],
                                          voltage_ratio_inherited=r["voltage_ratio_inherited"],
                                          pooled_after40_MW=260.-eq["D_e"]-eq["D_i"], **solve(c, r, ec, kind, he))
                        old = t296.get(f"{label}/{kind}/he{he}", {}).get("base")
                        if case == "flat" and old:
                            reg[key] = regression(clean[key], old)
    ceilings = {}
    for B0 in FIELDS:
        row = rws[f"{B0:g}T/180kV"]
        for kind in KINDS:
            for he in HELIUM:
                for which in ("a", "electrons_only"):
                    for t in TARGETS:
                        if pause.requested():
                            return 3
                        q = ceiling(c, row, ec, kind, he, t, which)
                        if q["p"] is not None:
                            p5 = q["p"]*5./B0
                            q.update(p_5T_units=p5, flare_m=(p5-P["intercept"])/P["slope"],
                                     over_measured_M=q["p"]/(P["cases"]["M"]["p5"]*B0/5.))
                        ceilings[f"{B0:g}T/{kind}/he{he}/{which}/{t:g}"] = q
    row3 = rws["3T/180kV"]
    choke, choke_pts, choke_coef = choke_fn()
    beam = beam300()
    pm = {"flat": row3["p"], "M_desk": DESK["p_M"], **{k: P["cases"][k]["p5"]*3/5 for k in CASES}}
    desk = {}
    for T_e in (30., 24.):
        for name in ("flat", "M_desk", "M", "S"):
            s = stressed(c, row3, ec, T_e, pm[name], DESK["beam"], DESK["choke"][T_e])
            k = f"{T_e:g}/{name}"
            if k in DESK["totals"]:
                s.update(desk_total=DESK["totals"][k], diff_total=s["total"]-DESK["totals"][k],
                         desk_D=DESK["D"][k], diff_D=[s["D_e"]-DESK["D"][k][0], s["D_i"]-DESK["D"][k][1]])
            desk[k] = s
    machine = {}
    for name in ("flat", "M_desk", "M", "S", "Lg"):
        if pause.requested():
            return 3
        for T_e in (30., 24.):
            machine[f"{T_e:g}/{name}"] = stressed(c, row3, ec, T_e, pm[name], beam, choke)
        machine[f"least/{name}"] = least_total(c, row3, ec, pm[name], beam, choke)
        machine[f"least_desk_lines/{name}"] = least_total(c, row3, ec, pm[name], DESK["beam"], choke)
    for name in CASES:
        e = P["cases"][name]["W_rem"]*row3["e_pump"]/ref[1]
        machine[f"least_W_rem/{name}"] = least_total(c, row3, ec, pm[name], beam, choke, e_pump=e)
    worst = {k: max(abs(d[k]) for d in reg.values()) for k in next(iter(reg.values()))}
    checks = dict(
        t296_flat_regression=dict(cases=len(reg), worst_abs=worst),
        desk_totals_within_5MW=bool(all(abs(desk[k]["diff_total"]) <= 5. for k in DESK["totals"])),
        choke_fn_minus_t300={k: choke(float(k))-v for k, v in choke_pts.items()}, choke_coef=choke_coef,
        ceiling_fast_minus_full_worst_MW=max(abs(q["full_solver_margin"]-q["target"]) for q in ceilings.values()
                                             if q["p"] is not None and q["full_solver_margin"] is not None),
        ceiling_electrons_only_grid_gap_worst_MW=max(abs(q["grid_electrons_only_margin"]-q["target"])
                                                     for k, q in ceilings.items()
                                                     if q["p"] is not None and "electrons_only" in k),
        pump_species_identity={k: q["p_from_species"]/q["p_last_iteration"]-1 for k, q in P["cases"].items()},
        voltage_ratio_180kV={k: with_pump(rws[k], P, ref, "M")["voltage_ratio_inherited"]
                             for k in rws if k.endswith("180kV")})
    checks["passed"] = bool(max(worst.values()) <= 1e-9 and checks["desk_totals_within_5MW"]
                            and checks["ceiling_fast_minus_full_worst_MW"] <= .05)
    doc = dict(test="T-301", pump=P, pump_status=P["status"], flat_180kV_5T=dict(p=ref[0], e_pump=ref[1]),
               rows={k: {q: v for q, v in r.items()} for k, r in rws.items()}, row_notes=notes, clean=clean,
               t296_regression=reg, ceilings=ceilings, desk=desk, machine=machine, choke_points=choke_pts,
               beam_MW=beam, checks=checks, alpha_source=t6.alpha_at(rws["5T/180kV"], 25.)["source"],
               notes=["MW. Margin after 40 = 260 - [max(0, D_e) + max(0, D_i)]; pooled = 260 - (D_e + D_i) at "
                      "T_e = T_i.",
                      "T-298 pump PRELIMINARY (kernel not yet reviewed by the Astra desk); scaled by B0/5 T and by "
                      "T-295's voltage ratio (inherited: T-298 ran only at 180 kV).",
                      "Stressed ledger: the 40 MW is replaced by gross support (peak and barrier 28 + beam + anchor "
                      "11); room = 300 - total; the stress lines are the desk's assumptions, not measurements.",
                      "Ceilings: flare length from T-298's straight-line fit in L (intercept "
                      f"{P['intercept']:.5f} s^-1, slope {P['slope']:.5f} s^-1/m at 5 T)."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS if p.exists()})
    data_b = encode(t6._clean(doc))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_b)
        if digest(path.read_bytes()) != digest(data_b):
            raise ValueError(f"readback {path}")
    print(digest(data_b), json.dumps(t6._clean(checks)), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("score",))
    parser.parse_args()
    return score()


if __name__ == "__main__":
    raise SystemExit(main())
