"""T-290. The T-283 consolidated budget plus central synchrotron, an electron-correction hook and the central-field
lever at fixed physical fields (choke 25 T, barrier 1.5 T, potential peak 4.15 T).

Imports t283_budget (sealed) for its constants, rows and margin; the margin here re-implements T-283's arithmetic
with two additions and must reproduce t283_budget.margin to 1e-9 MW with both off:

  (vii) synchrotron: the lab's capped Trubnikov cylinder (zero_d_advanced_fuels.sync_W_m3) for the central cell at
        n_e = n (1 + 2 r) (fast-alpha electrons, r = n_fast / n of T-276's separated mask), T_e = 30 keV, field B0,
        minor radius a = 1.644 m, wall reflectivity R_w (0.8; 0.6 and 0.9 as sensitivities), times the budget
        volume V.
  (viii) electron correction: F(z) multiplies the Cohen electron time on the kinetic side only,
        F(z) shape(z) j = shape(x0) d0 (right-hand side untouched), and the end electrons leave with
        (x_e + delta(x_e)) T instead of (1 + x_e) T. Default F = 1, delta = 1.
"""
import json
import math

from scipy.optimize import brentq

from c17_batches import ROOT
import t275_closure as tc
import t283_budget as tb
import zero_d_advanced_fuels as fuel

T283 = ROOT/"findings/t283_budget.json"
T287 = ROOT/"findings/t287_electrons.json"
T291 = ROOT/"findings/t291_alpha_masks.json"
INPUTS = tb.INPUTS+[T283, T287, T291]          # T-287 and T-291 recorded when present
A_PLASMA = 1.644                      # m, T-249 eligible row (findings/t249_density.json), held fixed
R_W = .8
R_W_SENS = (.6, .9)
B_CHOKE, B_BARRIER, B_PEAK = 25., 1.5, 4.15
FIELDS = (5., 4., 3.)
X_PLUG = 6.                           # 180 kV
E_CORR = {"none": dict(F=1., delta=1., label="Cohen electron time, exit (1 + x_e) T"),
          "coincident": dict(F=.66, delta=1., label="placeholder: coincident forecast F = 0.66, exit (1 + x_e) T"),
          "separated": dict(F=.23, delta=.5, label="placeholder: separated forecast F = 0.23, exit (x_e + 0.5) T")}


def field_point(B0):
    """Ratios at central field B0 with the choke, barrier minimum and potential peak fixed."""
    return dict(B0=B0, R_T=B_CHOKE/B0, barrier_ratio=B_BARRIER/B0, R_p=B_PEAK/B0, dip_mirror=B_CHOKE/B_BARRIER)


def sync_MW(c, B0, R_w=R_W, r=None):
    """Central synchrotron (MW): lab Trubnikov cylinder at n_e including the fast-alpha electrons."""
    if r is None:
        r = fast_fraction()
    n_e = tc.N*(1+2*r)
    return fuel.sync_W_m3(n_e, tc.T_KEV, B0, A_PLASMA, R_w)*c["ref"]["V"]/1e6


def sync_hand_MW(B0, R_w=R_W, n_e=tc.N):
    """The chair's hand scaling P = 4.14e-7 V sqrt(n20 (1 - R_w)/a)(1 + 2.5 T/511)(B T)^2.5 with V = pi a^2 300."""
    V = math.pi*A_PLASMA**2*300.
    return (4.14e-7*V*math.sqrt(n_e/1e20*(1-R_w)/A_PLASMA)*(1+2.5*tc.T_KEV/511.)*(B0*tc.T_KEV)**2.5)


def fast_fraction():
    return json.loads(tb.T276.read_bytes())["diagnostics"]["b"]["residence"]["n_fast_over_n"]


def margin(c, row, on, phi, he="45", p=None, e_pump=None, F=None, delta=None, sync=None):
    """T-283's margin with the synchrotron line (switch 'vii', value ``sync`` MW or row['sync']) and the electron
    hook (switch 'viii': F(z) callable or constant, delta(z) callable or constant; Cohen when off)."""
    ref = c["ref"]
    tau = row["tau"] if "ii" in on else [t*m for t, m in zip(ref["tau"], tb.CHAIR)]
    eps = row["eps"] if "ii" in on else [1+tc.PLUG]*2
    pp = (row["p"] if p is None else p) if "i" in on else ref["pumps"]["nominal"]
    ep = (row["e_pump"] if e_pump is None else e_pump) if "iv" in on else 1.5
    d_s = [.5/t for t in tau]
    a = c["a"]
    j = sum(d_s)+pp+2*a*phi
    target = tc.shape(ref["x0"])*ref["d0"]
    Ff = (F if callable(F) else (lambda z, v=F: v)) if ("viii" in on and F is not None) else (lambda z: 1.)
    df = (delta if callable(delta) else (lambda z, v=delta: v)) if ("viii" in on and delta is not None) \
        else (lambda z: 1.)
    x_e = brentq(lambda z: Ff(z)*tc.shape(z)*j-target, .1, 40., xtol=1e-15, rtol=1e-15, maxiter=500)
    K = ref["nt"]*ref["V"]/1e6
    lines = dict(direct_ions=K*sum(r*e for r, e in zip(d_s, eps)), pumped_ions=K*ep*pp,
                 end_electrons=K*(x_e+df(x_e))*j, local_ash_electrons=K*2*a*(1-phi)*tb.E_LOC)
    p_base = (ref["avail_full"]-ref["slope"])*ref["V"]/1e6-sum(lines.values())-40.
    if "iii" in on:
        e_out = tb.E_H if he == "45" else (1+2*row["x"])*tc.T_KEV
        alpha = c["D"]*(tb.E_COLD*row["f_g"]-c["e_pair"]+c["share"]*row["f_g"]-row["P_H"]*e_out)
    else:
        alpha = tb.DEP_OLD*ref["slope"]*ref["V"]/1e6-K*(1.5*a+a*c["pair"]*(1-.2*tb.DEP_OLD))
    brem = row["brems"] if "vi" in on else 0.
    syn = (row["sync"] if sync is None else sync) if "vii" in on else 0.
    m = p_base+alpha-brem-syn
    return dict(after40=m, before40=m+40., P_base=p_base, alpha=alpha, brems_extra=brem, sync=syn, x_e=x_e, j=j,
                F_at_x_e=Ff(x_e), delta_at_x_e=df(x_e), p=pp, e_pump=ep, lines=lines)


# ---------------------------------------------------------------- electron correction sources

def interp(xs, ys, x, log=True):
    """Piecewise-linear (in log y if ``log``) interpolation with linear extrapolation, as in t287_score.interp."""
    i = max(0, min(len(xs)-2, sum(1 for v in xs if v <= x)-1))
    f = (lambda v: math.log(v)) if log else (lambda v: v)
    y0, y1 = f(ys[i]), f(ys[i+1])
    v = y0+(y1-y0)*(x-xs[i])/(xs[i+1]-xs[i])
    return math.exp(v) if log else v


def electron_corrections():
    """Placeholders until findings/t287_electrons.json exists; then F(x) and delta(x) per geometry kind from its
    cases (F = kinetic / Pastukhov lifetime, delta = exit energy minus x, both interpolated in x)."""
    out = {"none": dict(E_CORR["none"], source="Cohen")}
    if not T287.exists():
        for k in ("coincident", "separated"):
            out[k] = dict(E_CORR[k], source="forecast placeholder (T-287 not yet scored)")
        return out
    cases = json.loads(T287.read_bytes())["cases"]
    kinds = sorted({v["case"]["kind"] for v in cases.values() if v["case"].get("kind") != "sphere"})
    for kind in kinds:
        pts = sorted((v["case"]["x"], v["F"], v["exit"]["intercept"]) for v in cases.values()
                     if v["case"]["kind"] == kind)
        xs, Fs, ds = [q[0] for q in pts], [q[1] for q in pts], [q[2] for q in pts]
        out[kind] = dict(F=(lambda z, xs=xs, Fs=Fs: interp(xs, Fs, z)),
                         delta=(lambda z, xs=xs, ds=ds: interp(xs, ds, z, log=False)),
                         x=xs, F_table=Fs, delta_table=ds, source="findings/t287_electrons.json",
                         label=f"T-287 measured, {kind}")
    return out


# ---------------------------------------------------------------- context lines (no pass mark)

E = 1.602176634e-19
MU0 = 1.25663706127e-6
EPS0 = 8.8541878128e-12
M_I = (2.013553+3.015501)*.5*1.66053906660e-27          # mean D-T ion mass, as T-246
M_A = 6.64465734e-27
E_ALPHA = 3.52e6*E


def context(B0, r=None, p_fast_over_p=None):
    """beta with and without the fast alphas (thermal p = 2 n T; fast p from T-276; neutralising electrons 2 n_fast
    T), alpha gyroradius over the plasma radius, and T-246's classical / gyro-Bohm ion diffusivities at n = 5e19."""
    doc = json.loads(tb.T276.read_bytes())["diagnostics"]["b"]["residence"]
    r = doc["n_fast_over_n"] if r is None else r
    pf = doc["p_fast_over_p_thermal"] if p_fast_over_p is None else p_fast_over_p
    kT = tc.T_KEV*1e3*E
    p_th = 2*tc.N*kT
    p_all = p_th*(1+pf)+2*r*tc.N*kT
    v = math.sqrt(kT/M_I)
    rho = v/(E*B0/M_I)
    ti = 12*math.pi**1.5*EPS0**2*math.sqrt(M_I)*kT**1.5/(tc.N*E**4*20)
    return dict(beta_thermal=2*MU0*p_th/B0**2, beta_with_fast=2*MU0*p_all/B0**2, p_thermal_MPa=p_th/1e6,
                p_with_fast_MPa=p_all/1e6, rho_alpha_over_a=math.sqrt(2*M_A*E_ALPHA)/(2*E*B0)/A_PLASMA,
                rho_i_m=rho, chi_classical_m2_s=2*rho*rho/ti, chi_gyro_bohm_m2_s=rho*rho*v/A_PLASMA,
                chi_classical_rel_5T=(5./B0)**2)


def chi_allowed(margin_MW):
    """Radial ion heat diffusivity that would consume ``margin_MW`` with L_T = a: T-248's chi = P/(2 pi L n kT),
    taken at this point's density 5e19 (T-248 used 2e20, so its 0.483 m2/s scaled by room alone is 4x lower)."""
    nkT = tc.N*tc.T_KEV*1e3*E
    t248 = json.loads((ROOT/"findings/t248_bound.json").read_bytes())
    row, = [q for q in t248["rows"] if q["fusion_GW"] == 3 and q["length_m"] == 300 and q["deposition"] == "full"]
    room_t248 = row["chi_max_a"]*2*math.pi*300.*2e20*tc.T_KEV*1e3*E/1e6
    return dict(chi_m2_s=max(margin_MW, 0.)*1e6/(2*math.pi*300.*nkT), t248_chi=row["chi_max_a"],
                t248_room_MW=room_t248, chi_scaled_by_room_only=row["chi_max_a"]*max(margin_MW, 0.)/room_t248)


def electron_mirror_factor(R_T):
    """Context: G(Z_e R)/G(Z_e 5) of the lab's Pastukhov electron time (Z_e = 1 for D-T); T-275 omits it."""
    import estimate_stage3a_axial_potential as ax
    return ax.G(R_T)/ax.G(5.)


# ---------------------------------------------------------------- rows, table and regressions

ALL = tb.ALL | {"vii", "viii"}
LEVERS = ("L4.5", "dip45")


T291_MASK = {5.: "rt5_rp0.83", 4.: "rt6.25_rp1.04", 3.: "rt8.33_rp1.38"}


def alpha_inputs(B0):
    """T-291's peak-field mask for this field when released, else T-276's chi = 12, R_p 0.83 value (placeholder).
    Also the fast-alpha density and pressure of that mask (synchrotron, bremsstrahlung and beta)."""
    if T291.exists():
        doc = json.loads(T291.read_bytes())
        if doc.get("release") is not True:
            raise ValueError("T-291 present but not released")
        m = doc["production"][T291_MASK[B0]]
        s, res = m["selected"], m["residence"]
        return dict(f_g=s["f_g"]["value"], P_H=s["P_H"]["value"], f_g_allowance=s["f_g"]["allowance"],
                    P_H_allowance=s["P_H"]["allowance"], r_fast=res["n_fast_over_n"],
                    p_fast_over_p=res["p_fast_over_p_thermal"], edge=m.get("edge_at_matching_field"),
                    alpha_source=f"T-291 mask {T291_MASK[B0]} (chi 12, R_T {m['R_T']:g}, R_p {m['R_p']:g})")
    s = json.loads(tb.T276.read_bytes())["masks"]["x6_Rp0.83"]["selected"]
    res = json.loads(tb.T276.read_bytes())["diagnostics"]["b"]["residence"]
    return dict(f_g=s["f_g"]["value"], P_H=s["P_H"]["value"], f_g_allowance=s["f_g"]["allowance"],
                P_H_allowance=s["P_H"]["allowance"], r_fast=res["n_fast_over_n"],
                p_fast_over_p=res["p_fast_over_p_thermal"], edge=None,
                alpha_source="placeholder: T-276 chi = 12, R_p 0.83 at every field (T-291 not yet scored)")


def rows(c, life, pumps):
    """life: {'B5/D': {'value': tau0 lifetime, 'exit': {...}}, ...}; pumps: {B0: {'value', 'se', 'e_pump'}}."""
    t283 = json.loads(T283.read_bytes())
    cohen = json.loads(tb.T280.read_bytes())["cohen_R5_x113"]
    out = {}
    for B0 in FIELDS:
        fp = field_point(B0)
        lt = {s: life[f"B{B0:g}/{s}"]["value"] for s in tb.SPECIES}
        al = alpha_inputs(B0)
        row = dict(kv="180", x=X_PLUG, rp=fp["R_p"], R_T=fp["R_T"], B0=B0, lever="base", lifetimes=lt,
                   tau=tb.mult_tau(c, lt, cohen),
                   eps=[life[f"B{B0:g}/{s}"]["exit"]["mean_exit_energy"] for s in tb.SPECIES],
                   p=pumps[B0]["value"], p_se=pumps[B0]["se"], e_pump=pumps[B0]["e_pump"],
                   brems=tb.brems_extra(c["ref"], al["r_fast"])["extra_MW"],
                   sync=sync_MW(c, B0, r=al["r_fast"]), **al,
                   pump_source="T-282 180 kV x 5 / R_T (per-entry pumping independent of B0; bit for bit)")
        out[f"B{B0:g}"] = row
        if B0 != 5.:
            for k in LEVERS:
                lv = t283["levers"][k]
                r, rse = lv["ratio_to_base"]["value"], lv["ratio_to_base"]["se"]
                se = row["p"]*r*math.hypot(rse/r, row["p_se"]/row["p"])
                out[f"B{B0:g}/{k}"] = dict(row, lever=k, p=row["p"]*r, p_se=se,
                                          e_pump=lv["pumped_energy_over_T"]["value"],
                                          pump_source=f"T-283 {k} ratio at 5 T applied multiplicatively (flagged)")
    return out


def table(c, rws, ecorr):
    out = {}
    for label, row in rws.items():
        cases = {}
        for ek, e in ecorr.items():
            for phi in (1., 0.):
                for he in ("45", "plug"):
                    on = ALL if ek != "none" else ALL-{"viii"}
                    kw = dict(F=e["F"], delta=e["delta"])
                    full = margin(c, row, on, phi, he, **kw)
                    lo = margin(c, row, on, phi, he, p=row["p"]+2*row["p_se"], **kw)["after40"]
                    hi = margin(c, row, on, phi, he, p=row["p"]-2*row["p_se"], **kw)["after40"]
                    nosync = margin(c, row, on-{"vii"}, phi, he, **kw)["after40"]
                    cohen = margin(c, row, ALL-{"viii"}, phi, he)["after40"]
                    sens = {f"R_w{rw:g}": margin(c, row, on, phi, he, sync=sync_MW(c, row["B0"], rw, row["r_fast"]),
                                                 **kw)["after40"] for rw in R_W_SENS}
                    cases[f"{ek}/phi{phi:g}/he{he}"] = dict(
                        before40_MW=full["before40"], after40_MW=full["after40"], pump_2sigma_after40_MW=[lo, hi],
                        sync_MW=full["sync"], after40_without_sync_MW=nosync,
                        electron_correction_MW=full["after40"]-cohen, x_e=full["x_e"], F_at_x_e=full["F_at_x_e"],
                        delta_at_x_e=full["delta_at_x_e"], P_base_MW=full["P_base"], alpha_MW=full["alpha"],
                        lines_MW=full["lines"], after40_sync_sensitivity_MW=sens,
                        he_exit_keV=tb.E_H if he == "45" else (1+2*row["x"])*tc.T_KEV,
                        radial=chi_allowed(full["after40"]))
        out[label] = dict(inputs={k: v for k, v in row.items()},
                          context=context(row["B0"], r=row["r_fast"], p_fast_over_p=row["p_fast_over_p"]),
                          electron_mirror_factor_context=electron_mirror_factor(row["R_T"]), cases=cases)
    return out


def check_t283(c):
    """Synchrotron and electron hook off: t283_budget.margin for every stored T-283 row, case and switch set, and
    the stored T-283 after-40 values."""
    t283 = json.loads(T283.read_bytes())["budget"]["rows"]
    worst_fn, worst_stored, n = 0., 0., 0
    subsets = [set(), {"ii"}, {"ii", "i"}, {"ii", "i", "iv"}, {"ii", "i", "iv", "iii"}, set(tb.ALL)]
    for label, r in t283.items():
        row = dict(r["inputs"], brems=t283[label]["cases"]["phi1/he45"]["brems_extra_MW"])
        for case, v in r["cases"].items():
            phi = float(case.split("/")[0][3:])
            he = case.split("/he")[1]
            for on in subsets:
                mine = margin(c, row, set(on), phi, he)["after40"]
                theirs = tb.margin(c, row, set(on), phi, he)["after40"]
                worst_fn = max(worst_fn, abs(mine-theirs))
                n += 1
            worst_stored = max(worst_stored, abs(margin(c, row, set(tb.ALL), phi, he)["after40"]-v["after40_MW"]))
    return dict(vs_t283_function_MW=worst_fn, vs_t283_stored_MW=worst_stored, cases=n)


def check_hook(c):
    """F constant: the kinetic-side-only solve equals x_e from shape(z) = target / (F j); F on both sides would
    leave x_e unchanged (the T-287 first-pass error)."""
    row = json.loads(T283.read_bytes())["budget"]["rows"]["180/Rp0.83/mixed"]["inputs"]
    row = dict(row, brems=0., sync=0.)
    F = .23
    m = margin(c, row, ALL-{"vii"}, 1., F=F, delta=1.)
    ref = c["ref"]
    want = brentq(lambda z: tc.shape(z)-tc.shape(ref["x0"])*ref["d0"]/(F*m["j"]), .1, 40., xtol=1e-15, rtol=1e-15)
    base = margin(c, row, tb.ALL, 1.)["x_e"]
    return dict(x_e_kinetic=m["x_e"], x_e_expected=want, x_e_cohen=base, abs_error=abs(m["x_e"]-want),
                rises=bool(m["x_e"] > base))
