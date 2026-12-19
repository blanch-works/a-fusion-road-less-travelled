"""T-295. The voltage-field map: margin after the 40 MW over plug voltage x = 4.5, 5.25, 6, 7 (135, 157.5, 180,
210 kV) and central field B0 = 5, 4, 3, 2.5 T at a fixed 25 T choke, 1.5 T barrier minimum and 4.15 T potential
peak (dip -30 kV, 6 m, 10 ms), and for each field the lowest plug voltage that leaves +100 MW and +200 MW.

Imports the sealed T-290 code (t290_budget's margin with synchrotron and the electron hook, t290_field's units and
ratios); nothing in it is changed.

Inputs per (x, B0):
  Direct lifetimes and exit energies: finite-volume solver at (x, R_T = 25/B0, R_p = 4.15/B0) on the two T-278 map
    meshes plus the third mesh (three-mesh first order headline, tl.cpu_extrapolation), flux-weighted exit energy on
    the third mesh. Units already computed at the identical point are reused: T-290 (x 6 at 5, 4, 3 T: map, third,
    eig), T-280 (x 5.25 at 5 T: map), T-283 (x 7 at 5 T: map).
  Pump: T-282's measured fixed point at 5 T times 5/R_T (exact, T-290). Voltage: 135 kV uses T-282's 113 kV value
    (ratio 1.000, the chair's below-threshold argument; 157.5 kV's value as a sensitivity), 157.5 and 180 kV use
    T-282's own values (1.0273 and 1.0267 times 113 kV), 210 kV uses T-283's paired kv210 ratio on T-282's 180 kV
    value (1.0236 x 1.0267). Pumped-ion energy from the same source.
  Alpha retention: T-291's peak-field mask for the field (2.5 T has none: the 3 T mask, flagged, which understates
    f_g since f_g rises as the field falls), shifted in x by T-276's measured x 5.25 - x 6 difference at R_p 0.83
    (f_g and P_H, linear in x; extrapolated at 135 and 210 kV, flagged). Fast-alpha density and pressure from the
    same mask (synchrotron, bremsstrahlung, beta).
  Synchrotron: the lab function per field (R_w 0.8). Electron correction: T-287's coincident and R_p 0.3 low-field
    drop cases (Cohen shown as reference). Helium at 45 keV and over the plug; phi = 1.
  Lever (flagged): T-283's 4.5 m ratio (0.754) on the pump rate and on the pumped-ion energy, multiplicatively.

Threshold: lowest x on the piecewise-linear interpolant (in x) of the four grid margins at which the margin reaches
the target; a monotone cubic (PCHIP) through the same points as a method check. Reached at 135 kV: reported as at
or below 135 kV, not extrapolated; never reached: above 210 kV with the 210 kV margin.

Declared fourth-mesh rule (before launch): if replacing every three-mesh headline by its two-mesh value moves any
coincident or R_p 0.3 threshold (helium 45 keV or over the plug, +100 or +200 MW) by more than 5 kV, the 896 x 1280
mesh is run for both species at the grid points bracketing the largest such moves, at most two points (four units).
The headline stays the three-mesh first order; the four-mesh sequence is reported beside it.

Modes (Rule W launcher, CPU slot): run (units, fourth-mesh stage, score) | score.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t280_reprice as t80
import t282_pump as t82
import t283_levers as t3
import t290_budget as tb2
import t290_field as tf

tb = tb2.tb
door = t82.door
t8, tm, tl = t80.t8, t80.tm, t80.tl
HERE = Path(__file__).resolve()
SPECIES = t82.SPECIES
CACHE = ROOT/"logs/t295"
BACKUP = MIRROR/"t295"
OUT = ROOT/"findings/t295_map.json"
CODE = [HERE] + tf.CODE
SEALED = tf.SEALED
T276 = tb.T276
INPUTS = tb2.INPUTS + [ROOT/"findings/t290_budget.json", ROOT/"findings/t248_bound.json"]
XS = (4.5, 5.25, 6., 7.)
KV = {4.5: "135", 5.25: "157.5", 6.: "180", 7.: "210"}
FIELDS = (5., 4., 3., 2.5)
ECASES = ("none", "coin", "rp0.3")
TARGETS = (100., 200.)
FOURTH = tl.LADDER[3]
FOURTH_KV = 5.
FOURTH_POINTS = 2


def ratios(B0):
    return tf.ratios(B0)


def point(B0, x):
    r = ratios(B0)
    return t80.point(x, r["R_p"], r["R_T"])


# ---------------------------------------------------------------- units (own and reused)

def reused(key):
    """(source, key there) for a unit already computed at the identical point, else None."""
    parts = key.split("/")
    if parts[0] != "life":
        return None
    _, kind, b, xs, label = parts
    B0, x = float(b[1:]), float(xs[1:])
    if x == 6. and B0 in tb2.FIELDS and kind in ("map", "third", "eig"):
        return "t290", f"life/{kind}/B{B0:g}/{label}"
    if B0 == 5. and kind == "map" and x == 5.25:
        return "t280", f"fv/x5.2500_Rp0.83/{label}"
    if B0 == 5. and kind == "map" and x == 7.:
        return "t283", f"life/map/0.83/{label}"
    return None


def sealed_now():
    return {k: digest((ROOT/k).read_bytes()) for k in SEALED}


def load_foreign(src, key):
    if src == "t290":
        r = tf.load(key)
    elif src == "t283":
        r = t3.load(key)
    else:
        p = t80.CACHE/t80.unit_file(key)
        r = json.loads(p.read_bytes()) if p.exists() else None
        if r is not None:
            now = sealed_now()
            shared = [k for k in SEALED if k in r["code"]]
            if r["key"] != key or len(shared) < 4 or any(r["code"][k] != now[k] for k in shared):
                raise ValueError(f"stale T-280 unit {key}")
    if r is None:
        raise FileNotFoundError(f"{src} unit {key} missing")
    return r


def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def unit_file(key):
    return key.replace("/", "__")+".json"


def load_own(key):
    p = CACHE/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    now = code_hashes()
    if r["key"] != key or any(r["code"][k] != now[k] for k in SEALED):
        raise ValueError(f"stale unit {key}")
    return r


def get(key):
    """Unit record (own cache or the reused one); None if not yet computed."""
    src = reused(key)
    if src is not None:
        r = load_foreign(*src)
        if key.startswith("life/map/") and r["values"]["point"] != point(*_bx(key)):
            raise ValueError(f"reused {key}: point differs")
        return r
    return load_own(key)


def _bx(key):
    parts = key.split("/")
    return float(parts[2][1:]), float(parts[3][1:])


def life_keys():
    return [f"life/{kind}/B{B0:g}/x{x:g}/{lab}" for B0 in FIELDS for x in XS for kind in ("map", "third", "eig")
            for lab in tm.CASES]


def keys():
    return ["pump/B2.5", "reg/map_B5_x6_D", "reg/eig_B3_x6_D"] + life_keys()


def fourth_keys(points):
    return [f"life/fourth/B{B0:g}/x{x:g}/{lab}" for B0, x in points for lab in tm.CASES]


def solve_key(key, check):
    parts = key.split("/")
    if parts[0] == "pump":
        return tf.pump_unit(float(parts[1][1:]), check)
    if key == "reg/map_B5_x6_D":
        mine = t8.unit_point(point(5., 6.), "design_D", check)
        return dict(bit_for_bit_vs_t290=bool(json.loads(encode(mine)) == tf.load("life/map/B5/design_D")["values"]))
    if key == "reg/eig_B3_x6_D":
        r = ratios(3.)
        check()
        mine = t80.exit_energy("D", r["R_T"], r["R_p"], 6., t8.MESHES[2])
        return dict(bit_for_bit_vs_t290=bool(json.loads(encode(mine)) == tf.load("life/eig/B3/design_D")["values"]))
    _, kind, b, xs, label = parts
    B0, x = float(b[1:]), float(xs[1:])
    p = point(B0, x)
    if kind == "map":
        return t8.unit_point(p, label, check)
    if kind in ("third", "fourth"):
        horizon = get(f"life/map/B{B0:g}/x{x:g}/{label}")["values"]["horizon"]
        mesh = t8.MESHES[2] if kind == "third" else FOURTH
        return t8.solve(p, label, mesh, t8.EXT if horizon == 64 else t8.BASE, check)
    check()
    return t80.exit_energy(tm.CASES[label][0], p["rt"], p["rp"], p["x"], t8.MESHES[2])


# ---------------------------------------------------------------- inputs (pure given units)

def lifetimes():
    out = {}
    for B0 in FIELDS:
        for x in XS:
            for label, case in tm.CASES.items():
                s = case[0]
                k = f"B{B0:g}/x{x:g}/{label}"
                u = get(f"life/map/{k}")["values"]
                third = t8.level(get(f"life/third/{k}")["values"])
                lv = [t8.level(m) for m in u["meshes"]]
                taus = [v["lifetime"] for v in lv]+[third["lifetime"]]
                ext = tl.cpu_extrapolation(taus)
                d = dict(value=ext["headline"], meshes=taus, two_mesh=t8.extrapolate(taus[:2]),
                         observed_order=ext["observed_order"], richardson_valid=ext["richardson_valid"],
                         richardson=ext["richardson_check"], horizon=u["horizon"],
                         late=[v["late_ratio"] for v in lv]+[third["late_ratio"]],
                         monotone_in_mesh=bool(all(a > b for a, b in zip(taus, taus[1:]))
                                               or all(a < b for a, b in zip(taus, taus[1:]))),
                         point=point(B0, x), exit=get(f"life/eig/{k}")["values"],
                         reused={kind: (reused(f"life/{kind}/{k}") or [None])[0] for kind in ("map", "third", "eig")})
                four = load_own(f"life/fourth/{k}")
                if four is not None:
                    f4 = t8.level(four["values"])
                    e4 = tl.cpu_extrapolation(taus+[f4["lifetime"]])
                    d.update(fourth_mesh=f4["lifetime"], fourth_late=f4["late_ratio"], four_mesh_headline=e4["headline"],
                             four_mesh_order=e4["observed_order"])
                out[f"B{B0:g}/x{x:g}/{s}"] = d
    return out


def pump_for(x, B0):
    """p (s^-1) and pumped-ion energy (T) at this voltage and field: T-282 / T-283 at 5 T times 5 / R_T."""
    t282 = json.loads(t82.OUT.read_bytes())
    t283 = json.loads(tb2.T283.read_bytes())["levers"]
    p113 = t282["fixed_point"]["113"]["p"]["value"]
    rt = tb2.B_CHOKE/B0
    if x == 7.:
        v = t283["kv210"]["p_on_t282_base"]
        e = t283["kv210"]["pumped_energy_over_T"]["value"]
        src = "T-282 180 kV x T-283 paired kv210 ratio"
    else:
        kv = {4.5: "113", 5.25: "157.5", 6.: "180"}[x]
        v = t282["fixed_point"][kv]["p"]
        e = t282["pumped_energy_over_T"][kv]["value"]
        src = f"T-282 {kv} kV" + (" (135 kV: ratio 1.000 to 113 kV, below-threshold argument)" if x == 4.5 else "")
    return dict(value=v["value"]*5./rt, se=v["se"]*5./rt, e_pump=e, ratio_to_113kV=v["value"]/p113,
                source=src+" x 5 / R_T")


def alpha_for(x, B0):
    """T-291's mask for the field, shifted in x by T-276's x 5.25 - x 6 difference at R_p 0.83."""
    al = dict(tb2.alpha_inputs(3. if B0 == 2.5 else B0))
    masks = json.loads(T276.read_bytes())["masks"]
    lo, hi = masks["x5.25_Rp0.83"]["selected"], masks["x6_Rp0.83"]["selected"]
    sf = (hi["f_g"]["value"]-lo["f_g"]["value"])/.75
    sp = (hi["P_H"]["value"]-lo["P_H"]["value"])/.75
    al.update(f_g_mask=al["f_g"], P_H_mask=al["P_H"], f_g=al["f_g"]+sf*(x-6.), P_H=al["P_H"]+sp*(x-6.),
              chi_shift=dict(f_g_per_x=sf, P_H_per_x=sp,
                             how=("none (mask voltage)" if x == 6. else "T-276 measured difference" if x == 5.25
                                  else "linear extrapolation of T-276's difference (flagged)")))
    if B0 == 2.5:
        al["alpha_source"] = "2.5 T has no T-291 mask: the 3 T mask (flagged; understates f_g)"
    return al


def rows(c, life):
    cohen = json.loads(tb.T280.read_bytes())["cohen_R5_x113"]
    lev = json.loads(tb2.T283.read_bytes())["levers"]
    r45, e45 = lev["L4.5"]["ratio_to_base"], lev["L4.5"]["pumped_energy_over_T"]["value"]
    e_base = lev["base"]["pumped_energy_over_T"]["value"]
    out = {}
    for B0 in FIELDS:
        fp = ratios(B0)
        for x in XS:
            lt = {s: life[f"B{B0:g}/x{x:g}/{s}"]["value"] for s in SPECIES}
            al = alpha_for(x, B0)
            pm = pump_for(x, B0)
            row = dict(kv=KV[x], x=x, rp=fp["R_p"], R_T=fp["R_T"], B0=B0, lever="base", lifetimes=lt,
                       tau=tb.mult_tau(c, lt, cohen),
                       eps=[life[f"B{B0:g}/x{x:g}/{s}"]["exit"]["mean_exit_energy"] for s in SPECIES],
                       p=pm["value"], p_se=pm["se"], e_pump=pm["e_pump"], pump_source=pm["source"],
                       pump_ratio_to_113kV=pm["ratio_to_113kV"],
                       brems=tb.brems_extra(c["ref"], al["r_fast"])["extra_MW"],
                       sync=tb2.sync_MW(c, B0, r=al["r_fast"]), **al)
            out[f"B{B0:g}/x{x:g}"] = row
            se = row["p"]*r45["value"]*math.hypot(r45["se"]/r45["value"], row["p_se"]/row["p"])
            out[f"B{B0:g}/x{x:g}/L4.5"] = dict(row, lever="L4.5", p=row["p"]*r45["value"], p_se=se,
                                               e_pump=row["e_pump"]*e45/e_base,
                                               pump_source=row["pump_source"]+"; x T-283 4.5 m ratio (flagged)")
    return out


def cases(c, row, ec):
    out = {}
    for ek in ECASES:
        e = ec[ek]
        on = tb2.ALL if ek != "none" else tb2.ALL-{"viii"}
        for he in ("45", "plug"):
            m = tb2.margin(c, row, on, 1., he, F=e["F"], delta=e["delta"])
            lo = tb2.margin(c, row, on, 1., he, p=row["p"]+2*row["p_se"], F=e["F"], delta=e["delta"])["after40"]
            hi = tb2.margin(c, row, on, 1., he, p=row["p"]-2*row["p_se"], F=e["F"], delta=e["delta"])["after40"]
            nochi = tb2.margin(c, dict(row, f_g=row["f_g_mask"], P_H=row["P_H_mask"]), on, 1., he,
                               F=e["F"], delta=e["delta"])["after40"]
            out[f"{ek}/he{he}"] = dict(after40_MW=m["after40"], before40_MW=m["before40"], pump_2sigma_after40_MW=[lo, hi],
                                       x_e=m["x_e"], F_at_x_e=m["F_at_x_e"], delta_at_x_e=m["delta_at_x_e"],
                                       sync_MW=m["sync"], alpha_MW=m["alpha"], brems_extra_MW=m["brems_extra"],
                                       P_base_MW=m["P_base"], lines_MW=m["lines"],
                                       alpha_chi_shift_MW=m["after40"]-nochi)
    return out


# ---------------------------------------------------------------- thresholds (pure)

def threshold(xs, ms, target):
    """Lowest x with margin >= target on the piecewise-linear interpolant; PCHIP through the same points as a
    method check. kV = 30 x."""
    xs, ms = list(xs), list(ms)
    if ms[0] >= target:
        return dict(status="at_or_below_grid_floor", kV=None, bound_kV=30*xs[0], margin_at_floor_MW=ms[0])
    for i in range(len(xs)-1):
        if ms[i] < target <= ms[i+1]:
            x = xs[i]+(target-ms[i])*(xs[i+1]-xs[i])/(ms[i+1]-ms[i])
            pc = PchipInterpolator(xs, ms)
            xp = brentq(lambda z: float(pc(z))-target, xs[i], xs[i+1], xtol=1e-12)
            return dict(status="interpolated", x=x, kV=30*x, pchip_kV=30*xp, bracket_kV=[30*xs[i], 30*xs[i+1]])
    return dict(status="above_grid_top", kV=None, bound_kV=30*xs[-1], margin_at_top_MW=ms[-1])


def thresholds(table, lever=""):
    out = {}
    for B0 in FIELDS:
        for ek in ECASES:
            for he in ("45", "plug"):
                ms = [table[f"B{B0:g}/x{x:g}{lever}"]["cases"][f"{ek}/he{he}"]["after40_MW"] for x in XS]
                for t in TARGETS:
                    out[f"B{B0:g}/{ek}/he{he}/{t:g}"] = dict(threshold(XS, ms, t), margins_MW=ms)
    return out


def build(c, life, two_mesh=False):
    if two_mesh:
        life = {k: dict(v, value=v["two_mesh"]) for k, v in life.items()}
    ec = tb2.electron_corrections()
    rws = rows(c, life)
    table = {k: dict(inputs={q: v for q, v in r.items()}, cases=cases(c, r, ec)) for k, r in rws.items()}
    return table, thresholds(table), thresholds(table, "/L4.5")


def fourth_plan(th3, th2):
    """Declared rule: threshold moves over FOURTH_KV between three- and two-mesh lifetimes pick the bracketing
    points, largest move first, at most FOURTH_POINTS points."""
    moves = []
    for k, a in th3.items():
        _, ek, _, _ = k.split("/")
        if ek == "none":
            continue
        b = th2[k]
        va = a["kV"] if a["kV"] is not None else a["bound_kV"]
        vb = b["kV"] if b["kV"] is not None else b["bound_kV"]
        if abs(va-vb) > FOURTH_KV:
            B0 = float(k.split("/")[0][1:])
            br = (a.get("bracket_kV") or b.get("bracket_kV") or [va, va])
            moves.append((abs(va-vb), B0, [kv/30. for kv in br], k))
    pts = []
    for _, B0, xs, _ in sorted(moves, reverse=True):
        for x in xs:
            if x in XS and (B0, x) not in pts and len(pts) < FOURTH_POINTS:
                pts.append((B0, x))
    return pts, [dict(move_kV=m, key=k) for m, _, _, k in sorted(moves, reverse=True)]


# ---------------------------------------------------------------- run

def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = [k for k in keys() if reused(k) is None]
    rep = RunReporter(title="t295_map", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t295_map:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    def do(phase, key):
        check()
        if load_own(key) is None:
            rep.unit_started(phase, key)
            rep.set_activity(key)
            t0 = monotonic()
            values = solve_key(key, check)
            data = encode(dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes()))
            commit(CACHE/unit_file(key), data)
            commit(BACKUP/"units"/unit_file(key), data)
            print(key, round(monotonic()-t0, 3), flush=True)
            rep.unit_done(phase, key)
        else:
            rep.unit_done(phase, key, already=True)
        v = load_own(key)["values"]
        if (key.startswith("pump/") and not v["bit_for_bit_vs_t282"]) or (key.startswith("reg/")
                                                                          and not v["bit_for_bit_vs_t290"]):
            raise ValueError(f"{key}: regression failed")
    try:
        for key in todo:
            do("Units", key)
        c = tb.constants()
        life = lifetimes()
        _, th3, _ = build(c, life)
        _, th2, _ = build(c, life, two_mesh=True)
        pts, _ = fourth_plan(th3, th2)
        extra = fourth_keys(pts)
        if extra:
            rep.plan([Phase("Units", keys=todo, weights_quality="prior"),
                      Phase("Fourth mesh", keys=extra, weights_quality="prior")])
            for key in todo:
                rep.unit_done("Units", key, already=True)
        print("fourth mesh", json.dumps(pts), flush=True)
        for key in extra:
            do("Fourth mesh", key)
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


# ---------------------------------------------------------------- scoring

def edge_MW(c, row, ec):
    """T-291 hard-edge exposure (context): margin change with f_g replaced by the edge-weighted f_g."""
    if row["edge"] is None:
        return None
    w = row["edge"]["f_g_weighted"]["value"]
    e = ec["rp0.3"]
    a = tb2.margin(c, row, tb2.ALL, 1., F=e["F"], delta=e["delta"])["after40"]
    b = tb2.margin(c, dict(row, f_g=w), tb2.ALL, 1., F=e["F"], delta=e["delta"])["after40"]
    return dict(MW=b-a, f_g_weighted=w, excluded_birth_energy_MW=row["edge"]["excluded_birth_energy_MW"]["value"])


def context_lines(c, table, ec, rws):
    out = {}
    for B0 in FIELDS:
        row = rws[f"B{B0:g}/x6"]
        ctx = tb2.context(B0, r=row["r_fast"], p_fast_over_p=row["p_fast_over_p"])
        ch = {f"{t:g}": tb2.chi_allowed(t) for t in TARGETS}
        out[f"{B0:g}T"] = dict(
            ctx, edge=edge_MW(c, row, ec), edge_note=("2.5 T: no T-291 mask; the 3 T exposure (a lower bound) "
                                                      "applies" if B0 == 2.5 else "T-291 at the matching field"),
            chi_allowed_at_threshold=ch,
            chi_100_over_classical=ch["100"]["chi_m2_s"]/ctx["chi_classical_m2_s"],
            chi_100_over_gyro_bohm=ch["100"]["chi_m2_s"]/ctx["chi_gyro_bohm_m2_s"],
            electron_mirror_factor_context=tb2.electron_mirror_factor(row["R_T"]),
            sync_MW=row["sync"], sync_R_w_sensitivity_MW={f"{rw:g}": tb2.sync_MW(c, B0, rw, row["r_fast"])
                                                         for rw in tb2.R_W_SENS},
            alpha=dict(f_g=row["f_g"], P_H=row["P_H"], source=row["alpha_source"]))
    return out


def regress_t290(table):
    """x 6 at 5, 4, 3 T equals T-290's stored after-40 margins (same units, pump, alpha masks)."""
    t290 = json.loads((ROOT/"findings/t290_budget.json").read_bytes())["rows"]
    worst, n = 0., 0
    for B0 in tb2.FIELDS:
        for ek in ECASES:
            for he in ("45", "plug"):
                a = table[f"B{B0:g}/x6"]["cases"][f"{ek}/he{he}"]["after40_MW"]
                b = t290[f"B{B0:g}"]["cases"][f"{ek}/phi1/he{he}"]["after40_MW"]
                worst = max(worst, abs(a-b))
                n += 1
    return dict(worst_MW=worst, cases=n)


def score():
    c = tb.constants()
    life = lifetimes()
    table, th, th_lever = build(c, life)
    _, th2, th2_lever = build(c, life, two_mesh=True)
    pts, moves = fourth_plan(th, th2)
    ec = tb2.electron_corrections()
    rws = rows(c, life)
    four = {k: v for k, v in life.items() if "fourth_mesh" in v}
    four_th = None
    if four:
        life4 = {k: dict(v, value=v["four_mesh_headline"]) if "fourth_mesh" in v else v for k, v in life.items()}
        _, four_th, _ = build(c, life4)
    reg = regress_t290(table)
    sens135 = {}
    t282 = json.loads(t82.OUT.read_bytes())
    for B0 in FIELDS:
        row = rws[f"B{B0:g}/x4.5"]
        alt = dict(row, p=t282["fixed_point"]["157.5"]["p"]["value"]*B0/5.,
                   e_pump=t282["pumped_energy_over_T"]["157.5"]["value"])
        for ek in ("coin", "rp0.3"):
            e = ec[ek]
            sens135[f"B{B0:g}/{ek}/he45"] = (tb2.margin(c, alt, tb2.ALL, 1., F=e["F"], delta=e["delta"])["after40"]
                                            - table[f"B{B0:g}/x4.5"]["cases"][f"{ek}/he45"]["after40_MW"])
    own = [k for k in keys()+fourth_keys(pts) if reused(k) is None and load_own(k) is not None]
    checks = dict(
        pump_2p5T_bit_for_bit=load_own("pump/B2.5")["values"]["bit_for_bit_vs_t282"],
        map_B5_x6_bit_for_bit=load_own("reg/map_B5_x6_D")["values"]["bit_for_bit_vs_t290"],
        eig_B3_x6_bit_for_bit=load_own("reg/eig_B3_x6_D")["values"]["bit_for_bit_vs_t290"],
        t290_regression=reg,
        exit_outflow_balance=max(abs(v["exit"]["outflow_over_lambda_population"]-1) for v in life.values()),
        exit_min_flux_positive=all(v["exit"]["min_flux"] > 0 for v in life.values()),
        units_total=len(life_keys())+3, units_reused=sum(1 for k in life_keys() if reused(k) is not None),
        units_new=len([k for k in keys() if reused(k) is None]), fourth_mesh_points=[list(p) for p in pts])
    checks["passed"] = bool(checks["pump_2p5T_bit_for_bit"] and checks["map_B5_x6_bit_for_bit"]
                            and checks["eig_B3_x6_bit_for_bit"] and reg["worst_MW"] <= 1e-6
                            and checks["exit_outflow_balance"] < 1e-6 and checks["exit_min_flux_positive"])
    doc = dict(test="T-295", fields={f"{B0:g}T": ratios(B0) for B0 in FIELDS}, voltages_kV=KV, lifetimes=life,
               rows=table, thresholds=th, thresholds_lever_L4p5=th_lever, thresholds_two_mesh=th2,
               thresholds_two_mesh_lever_L4p5=th2_lever, fourth_mesh_rule=dict(moves=moves, points=pts),
               thresholds_four_mesh=four_th, context=context_lines(c, table, ec, rws),
               pump_135kV_sensitivity_157p5_value_MW=sens135,
               electron_corrections={k: {q: v for q, v in e.items() if not callable(v)} for k, e in ec.items()},
               checks=checks, cpu_seconds=sum(load_own(k)["seconds"] for k in own),
               notes=["Margins in MW after the 40 MW at phi = 1; before40 adds it back.",
                      "Pump: flat-cell part E (plug test at the barrier field) at every point, T-282 / T-283 at 5 T "
                      "times 5 / R_T; lifetimes and alpha masks at the 4.15 T peak: mixed geometry.",
                      "135 kV pump: T-282's 113 kV value (ratio 1.000, below-threshold argument).",
                      "Alpha: T-291 mask per field (2.5 T uses 3 T's), shifted in x by T-276's x 5.25 - x 6 "
                      "difference; extrapolated at 135 and 210 kV (flagged).",
                      "Threshold: piecewise linear in x between grid voltages (kV = 30 x); PCHIP as a check.",
                      "Lever rows: T-283's 4.5 m ratio on p and pumped-ion energy, multiplicative (flagged)."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS if p.exists()})
    data_b = encode(door.clean(doc))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_b)
        if digest(path.read_bytes()) != digest(data_b):
            raise ValueError(f"readback {path}")
    print(digest(data_b), json.dumps({k: v for k, v in checks.items()}), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    mode = parser.parse_args().mode
    return dict(run=run, score=score)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
