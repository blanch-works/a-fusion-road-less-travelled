"""T-328. The power ledger with spin-polarised D-T fuel, on the sealed T-296 / T-301 budget (imported, never edited).

A fraction f of both D and T polarised along B multiplies the D-T reactivity by m = 1 + f^2/2 (Kulsrud et al. 1982;
the factor is a parameter). Nothing else in the thermal plasma changes. Two ways of spending it:

(a) Same plasma, more fusion: fusion power, alpha birth rate and ash rate x m (c["D"], c["a"]), fast-alpha fraction
    r = n_fast / n x m (birth rate x slowing time). Exchange and T_e re-solved by T-296 / T-301's own solvers.
(b) Same 3 GW, less plasma: n -> s n, s = m^-1/2, at fixed temperatures and geometry. Every density path of the ledger
    is re-evaluated through the sealed code: the module density tc.N (bremsstrahlung, synchrotron, exchange) is set to
    s N for the call; K = n T V (direct, pumped, end-electron lines) through ref["nt"] x s; the ion collision clock
    (lifetimes tau_s / s, so d_s x s); the electron closure target shape(x0) d0 (an electron collision rate) x s; the
    pump rate p x s (T-298's entry rate v*/(sqrt(pi) R_T L_c) is density-free, the trapping probability per entry is
    taken proportional to the collision rate: an assumption, flagged; p unchanged is the sensitivity); burn rate per
    ion a x m s; r x m s^2 / s^2... = m (birth rate unchanged, slowing time / s, per ion / s). Thermal beta x s.
    The stressed ledger's choke radiation x s (no density path in T-300's function; radiation per volume ~ n_e,
    flagged); peak and barrier 28 MW and anchor 11 MW held (desk numbers, no density path; flagged).

Alpha retention and its electron / ion split are inputs: T-297's archived values (scored model) as the base case, then
+5 and +10 points of f_g with the extra heat split by the row's own h_e : h_i (sensitivity; T-327 measures the real
change from the polarised birth pitch).

Rows: T-301 clean rows at 180 kV, 5 / 4 / 3 / 2.5 T x flat / S / M / Lg pump (R_p 0.3 electrons and coincident,
helium 45 keV), solutions (a) min heating and electrons-only; the stressed 3 T M rows: desk lines at T_e 24 keV
(archived total 301.2 MW, room -1.2) and T-300 machine lines at the T_e of least total (21.6 keV, 256.0 MW, +44.0).
Q = fusion / (40 + heating) for clean rows, fusion / total for stressed rows. Room at Q 10: clean 300 m - 40 -
heating (a) or 260 - heating (b); stressed (a) 300 m - total, and room for an end plug's beam = allowance - (total -
beam). Neutron wall load on the plasma side, 14.1/17.6 of fusion over 2 V / a (labelled convention, T-217).

f = 0 reproduces T-301's archived rows exactly (checked bit for bit).

Modes (Rule W launcher, CPU slot): score [--quick].
"""
import argparse
import contextlib
import copy
import json
import math
from dataclasses import replace

from c17_batches import ROOT, MIRROR, digest, encode
import t301_budget as t1
import zero_d_advanced_fuels as fuel

t6, tb2, tb, tc = t1.t6, t1.tb2, t1.tb, t1.tc
HERE = ROOT/"scripts/t328_polarised_budget.py"
OUT = ROOT/"findings/t328_polarised_budget.json"
BACKUP = MIRROR/"t328"
T301 = ROOT/"findings/t301_budget.json"
FS = (0., .5, .8, 1.)
RET = (0., .05, .1)
FIELDS = (5., 4., 3., 2.5)
PUMPS = t1.PUMPS
KINDS = ("rp0.3", "coin")
PLUG = dict(self_on=170., self_off=88.)        # T-308 parked plug, outer mirror 0 kV best row (MW)
TANDEM = (490., 810.)                           # notes/t285_plain_tandem.md input range at 3 GW (MW)
E_N = 14.1/17.6


def mult(f, factor=.5):
    return 1.+factor*f*f


# ---------------------------------------------------------------- runtime hooks (this process only)

_alpha_at = t6.alpha_at
_SHIFT = {"dp": 0.}


def _alpha_shifted(row, T_e, model="t297"):
    """T-297 alpha inputs plus a retention shift of dp in f_g, the extra heat split by the row's h_e : h_i."""
    al = _alpha_at(row, T_e, model)
    d = _SHIFT["dp"]
    if d:
        he, hi = al["h_e"], al["h_i"]
        al = dict(al, f_g=al["f_g"]+d, h_e=he+d*he/(he+hi), h_i=hi+d*hi/(he+hi))
    return al


t6.alpha_at = _alpha_shifted


@contextlib.contextmanager
def plasma(s, dp=0.):
    """Module density tc.N x s and retention shift dp for the duration of the block."""
    n0 = tc.N
    tc.N = n0*s if s != 1. else n0
    _SHIFT["dp"] = dp
    try:
        yield
    finally:
        tc.N = n0
        _SHIFT["dp"] = 0.


def case(c0, f, way, pump_scales=True):
    """(constants, row transform, s, m) for polarisation f spent as way 'a' (same plasma) or 'b' (same 3 GW)."""
    m = mult(f)
    s = 1. if way == "a" or f == 0. else 1./math.sqrt(m)
    c = copy.deepcopy(c0)
    if f:
        ref = c["ref"]
        ref.update(nt=ref["nt"]*s, d0=ref["d0"]*s, K=ref["K"]*s, fusion=ref["fusion"]*m*s*s)
        c.update(D=c0["D"]*m*s*s, a=c0["a"]*m*s)

    def row_of(row):
        if not f:
            return row
        r = dict(row, tau=[t/s for t in row["tau"]], r_fast=row["r_fast"]*m)
        if pump_scales:
            r.update(p=row["p"]*s, **({"p_se": row["p_se"]*s} if row.get("p_se") is not None else {}))
        return r
    return c, row_of, s, m


def geometry(c0):
    V, a = c0["ref"]["V"], tb2.A_PLASMA
    return dict(V_m3=V, a_m=a, side_area_m2=2*V/a, length_m=V/(math.pi*a*a))


# ---------------------------------------------------------------- clean rows

def clean_row(c0, ec, row0, kind, f, way, dp=0., pump_scales=True):
    c, row_of, s, m = case(c0, f, way, pump_scales)
    row = row_of(row0)
    with plasma(s, dp):
        sol = t1.solve(c, row, ec, kind, "45")
        q = t6.ledger(c, row, ec, kind, sol["a"]["T_e"], "45") if sol["a"].get("T_e") is not None else None
    fus = 3000.*m*s*s
    g = geometry(c0)
    allowance = 300.*m*s*s
    out = dict(f=f, way=way, m=m, s=s, retention_shift=dp, pump_scales=pump_scales, p=row["p"], fusion_MW=fus,
               neutron_wall_MW_m2=E_N*fus/g["side_area_m2"], solve=sol)
    a = sol["a"]
    H = a["heating_MW"]
    out.update(T_e=a["T_e"], heating_MW=H, heat_e=max(0., a["D_e"]), heat_i=max(0., a["D_i"]),
               no_external_heat=bool(H <= 1e-6), Q=fus/(40.+H), room_Q10_MW=allowance-40.-H,
               alpha_e=q["alpha_e"], alpha_i=q["alpha_i"], alpha_total=q["alpha_e"]+q["alpha_i"],
               exchange=q["exchange"], end_electrons=q["end_electrons"], brems=q["brems_base"]+q["brems_fast"],
               sync=q["sync"], direct=q["direct"], pumped=q["pumped"], x_e=q["x_e"],
               beta_thermal_ratio=s*(t6.T_I+a["T_e"])/(2*t6.T_I))
    eo = sol["electrons_only"]
    out["electrons_only_heating_MW"] = eo.get("heating_MW")
    out["electrons_only_T_e"] = eo.get("T_e")
    return out


# ---------------------------------------------------------------- stressed 3 T M rows

def stressed_rows(c0, ec, row3, P, f, way, dp=0., pump_scales=True):
    c, row_of, s, m = case(c0, f, way, pump_scales)
    row = row_of(row3)
    pM = P["cases"]["M"]["p5"]*3/5*(s if pump_scales else 1.)
    choke, _, _ = t1.choke_fn()
    beam = t1.beam300()
    allowance = 300.*m*s*s
    fus = 3000.*m*s*s
    out = {}
    with plasma(s, dp):
        desk = t1.stressed(c, row, ec, 24., pM, t1.DESK["beam"], t1.DESK["choke"][24.]*s)
        mach = t1.least_total(c, row, ec, pM, beam, (lambda t: s*choke(t)) if s != 1. else choke)
    for name, q in (("24/M", desk), ("least/M", mach)):
        b = q["support"]["beam"]
        o = dict(T_e=q["T_e"], total=q["total"], room_T301=q["room"], allowance=allowance,
                 room=allowance-q["total"], room_for_plug_beam=allowance-(q["total"]-b), beam=b,
                 D_e=q["D_e"], D_i=q["D_i"], heat_e=max(0., q["D_e"]), heat_i=max(0., q["D_i"]),
                 species_heating=max(0., q["D_e"])+max(0., q["D_i"]), Q=fus/q["total"],
                 alpha_e=-q["lines"]["electron_alpha"], alpha_i=-q["lines"]["ion_alpha"],
                 exchange=q["lines"]["exchange_e"], choke=q["lines"]["choke"], lines=q["lines"], sink=q["sink"],
                 sink_species=q["sink_species"], within_1MW_T_e=q.get("within_1MW_T_e"))
        o["alpha_total"] = o["alpha_e"]+o["alpha_i"]
        if way == "b":
            o["plug_hand"] = {k: dict(n2=v*s*s, n1=v*s) for k, v in PLUG.items()}
        out[name] = o
    return dict(f=f, way=way, m=m, s=s, retention_shift=dp, p=pM, fusion_MW=fus, rows=out)


# ---------------------------------------------------------------- one-liners

def dhe3(factor):
    """F-002 headline D-He3 50:50, clean, gain 3.33, with the D-He3 reactivity x factor (D-D unchanged)."""
    orig = fuel._sv_all

    def sv(p):
        o = orig(p)
        return dict(o, DHe3=o["DHe3"]*factor)
    fuel._sv_all = sv
    try:
        return fuel.headline_unit("DHe3_50_50", "clean", "gain3.33")
    finally:
        fuel._sv_all = orig


def tandem_hand(m):
    s = 1/math.sqrt(m)
    lo, hi = TANDEM
    return dict(label="HAND ARITHMETIC (no routine for T-285's sum)",
                a_same_plasma=dict(Q_before=[3000/hi, 3000/lo], Q_after_input_unchanged=[3000*m/hi, 3000*m/lo],
                                   note="fusion x m over the same input; the extra alpha heat is not credited"),
                b_same_3GW=dict(input_if_all_n2=[lo*s*s, hi*s*s], input_if_all_n1=[lo*s, hi*s],
                                note="every input term scales between n and n^2 at fixed T and geometry"))


# ---------------------------------------------------------------- score

def regression(c0, ec, rws, P, ref, kinds):
    old = json.loads(T301.read_bytes())
    worst, n = 0., 0
    for B0 in FIELDS:
        row = rws[f"{B0:g}T/180kV"]
        for kind in kinds:
            for pump in PUMPS:
                key = f"{B0:g}T/180kV/{kind}/he45/{pump}"
                r = t1.with_pump(row, P, ref, pump)
                new = clean_row(c0, ec, r, kind, 0., "a")["solve"]
                for sol in ("a", "b", "electrons_only"):
                    for k in ("margin_after40_MW", "T_e", "D_e", "D_i"):
                        nv, ov = new[sol].get(k), old["clean"][key][sol].get(k)
                        d = 0. if nv is None and ov is None else math.inf if nv is None or ov is None else abs(nv-ov)
                        worst, n = max(worst, d), n+1
    s = stressed_rows(c0, ec, rws["3T/180kV"], P, 0., "a")["rows"]
    st = dict(desk=abs(s["24/M"]["total"]-old["desk"]["24/M"]["total"]),
              machine=abs(s["least/M"]["total"]-old["machine"]["least/M"]["total"]),
              machine_T_e=abs(s["least/M"]["T_e"]-old["machine"]["least/M"]["T_e"]))
    return dict(clean_values=n, clean_worst_abs=worst, stressed_abs=st,
                passed=bool(worst == 0. and max(st.values()) == 0.))


def score(quick=False):
    from opentrap.runctl import PauseRequest
    pause = PauseRequest()
    if pause.requested():
        return 3
    c0 = tb.constants()
    ec = tb2.electron_corrections()
    P = t1.pump298()
    rws, _ = t1.rows()
    ref = t1.flat180(rws)
    kinds = KINDS[:1] if quick else KINDS
    fields = (3.,) if quick else FIELDS
    reg = regression(c0, ec, rws, P, ref, kinds)
    print("regression", json.dumps(reg), flush=True)
    clean = {}
    for B0 in fields:
        for pump in PUMPS:
            r = t1.with_pump(rws[f"{B0:g}T/180kV"], P, ref, pump)
            for kind in kinds:
                for way in ("a", "b"):
                    for f in FS:
                        if pause.requested():
                            return 3
                        clean[f"{B0:g}T/{pump}/{kind}/{way}/f{f:g}"] = clean_row(c0, ec, r, kind, f, way)
                        pass
    sens = {}
    for B0 in (3.,):
        r = t1.with_pump(rws["3T/180kV"], P, ref, "M")
        for f in (1.,):
            sens["3T/M/rp0.3/b/f1/pump_fixed"] = clean_row(c0, ec, r, "rp0.3", f, "b", pump_scales=False)
            for dp in RET[1:]:
                for way in ("a", "b"):
                    sens[f"3T/M/rp0.3/{way}/f1/ret+{dp*100:g}"] = clean_row(c0, ec, r, "rp0.3", f, way, dp)
    stressed = {}
    for way in ("a", "b"):
        for f in FS:
            for dp in RET:
                if pause.requested():
                    return 3
                stressed[f"{way}/f{f:g}/ret+{dp*100:g}"] = stressed_rows(c0, ec, rws["3T/180kV"], P, f, way, dp)
                pass
    stressed["b/f1/pump_fixed"] = stressed_rows(c0, ec, rws["3T/180kV"], P, 1., "b", pump_scales=False)
    base = dhe3(1.)
    pol = dhe3(mult(1.))
    pass
    doc = dict(test="T-328", factor="1 + f^2/2 (Kulsrud et al. 1982), parameter", fs=FS, geometry=geometry(c0),
               regression=reg, clean=clean, sensitivity=sens, stressed=stressed,
               dhe3=dict(base=base, polarised_x1p5=pol, tau_ratio=pol["tau_E"]/base["tau_E"]),
               tandem=tandem_hand(mult(1.)), plug=PLUG,
               not_touched=["flute stabiliser", "charge consistency of the plug (T-322 / T-325)",
                            "thermal-ion transport in bends", "ash", "whether polarisation survives in the plasma"],
               notes=["Alpha retention and split: T-297 archived (base) and +5 / +10 points sensitivity; T-327 pending.",
                      "(b) pump x s assumes the per-entry trapping probability is proportional to the collision rate.",
                      "(b) peak and barrier 28 MW and anchor 11 MW held; choke radiation x s; plug numbers hand "
                      "arithmetic (n^2: density x collision rate; n: tau_p held)."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                        for p in [HERE, T301]+t1.CODE+t1.INPUTS if p.exists()})
    data = encode(t6._clean(doc))
    if not quick:
        for path in (OUT, BACKUP/OUT.name):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    print(digest(data), json.dumps(t6._clean(reg)), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("score",))
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    return score(a.quick)


if __name__ == "__main__":
    raise SystemExit(main())
