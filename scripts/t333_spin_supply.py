"""T-333. Six-substate fuel balance: how much repolarising does a steady polarised D-T burn need?

Spec: notes/t329_polarised_fuel.md section 3 (second bullet), section 6 rank 3 and section 4.4 (last bullet).

States: D m = -1, 0, +1 (populations N_m, fractions of the D density) and T s = +1, -1 (spin +1/2, -1/2; N_s).
Burn: a D in m reacts with a T in s at a rate proportional to N_m N_s (1 + m s / 2), normalised so that
unpolarised fuel burns at the T-301 rate k = 2 I_b / (e N) = 0.01670 /s per fuel ion (3 GW, I_b 170.45 particle A
per species, e N = 20.41 kC of fuel ions). So a D in m burns at k (1 + m t / 2), a T in s at k (1 + s d / 2), with
d = N_+ - N_-, t = N_up - N_down, q = N_+ + N_- - 2 N_0, and the pair gain G = 1 + d t / 2.
Loss: nu = 0.0725 + 0.0055 = 0.078 /s per ion to the pump (all states alike). Every lost ion returns: a fraction h is
repolarised to source purity P (fraction P fully aligned, m = +1 / s = +1, the rest random; d = q = P for D,
t = P for T), the rest returns random. Burned ions are replaced by fresh make-up at the source purity. The density
of each species is held fixed by the refuelling.
Case A: fixed plasma (per-ion rates as above, yield x G). Case B: fixed 3 GW, density x G^-1/2 (per-ion burn rates
x G^-1/2, ion count per species x G^-1/2), nu held at 0.078 /s (the brief's model; T-328 scaled the pump with density).
Optional spin decay Gamma per species: vector at Gamma, D rank two at 3 Gamma, populations conserved.
Steady state: for fixed partner polarisation each species is a linear system (source, burn, loss, relaxation);
the two are iterated to a fixed point (case B also iterates G).

Tritium-lean branch (section 4.4): at unchanged hot density, choose the T fraction x_T so the reaction rate equals
the unpolarised 50:50 rate, 4 G x_T (1 - x_T) = 1. Simple form: G given, equal losses, T burn fraction
b_T = (k / 2x_T) / (k / 2x_T + nu), D-D rate multiplier 4 (1 - x_T)^2. Self-consistent form: per-D rate 2 x_T k
(1 + m t / 2), per-T rate 2 (1 - x_T) k (1 + s d / 2), x_T root-found with G from the six-state balance.

Modes (Rule W launcher, CPU slot): score.
"""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq

from c17_batches import ROOT, MIRROR, digest, encode

HERE = ROOT/"scripts/t333_spin_supply.py"
OUT = ROOT/"findings/t333_spin_supply.json"
BACKUP = MIRROR/"t333"
E = 1.602176634e-19
AMU = 1.66053906660e-27
I_B = 170.45                    # particle A burned per species at 3 GW (T-329 section 3)
EN = 20.41e3                    # C of fuel ions, both species
K0 = 2*I_B/EN                   # /s per fuel ion, unpolarised
NU = .0725+.0055                # /s per ion to the pump
EN_S = EN/2                     # C per species
M_T = 3.01605
SOURCES = dict(measured=4.6e16, state_of_art=1e17)
HS = tuple(round(.05*i, 2) for i in range(21))
PDS = (1., .8, .7)
TRATIO = (1., .65)
GAMMAS = (0., .0031, .0075, .03)
MD = np.array([1., 0., -1.])    # D m in the order (+1, 0, -1)
ST = np.array([1., -1.])        # T s in the order (up, down)


def d_source(P):
    """Fraction P fully aligned (m = +1) plus random remainder."""
    return np.array([P+(1-P)/3, (1-P)/3, (1-P)/3])


def t_source(P):
    return np.array([P+(1-P)/2, (1-P)/2])


def d_relax(gamma):
    """Generator on (N+, N0, N-): vector d at gamma, tensor q at 3 gamma, total conserved."""
    # N = A (1, d, q): N+ = (2+q)/6 + d/2, N0 = (1-q)/3, N- = (2+q)/6 - d/2
    A = np.array([[1/3, .5, 1/6], [1/3, 0., -1/3], [1/3, -.5, 1/6]])
    return A@np.diag([0., -gamma, -3*gamma])@np.linalg.inv(A)


def t_relax(gamma):
    A = np.array([[.5, .5], [.5, -.5]])
    return A@np.diag([0., -gamma])@np.linalg.inv(A)


def species(rates, src, uni, h, nu, R):
    """Steady populations: 0 = (-diag(rates + nu) + R + src rates^T) N + nu (h src + (1 - h) uni)."""
    M = -np.diag(rates+nu)+R+np.outer(src, rates)
    return np.linalg.solve(M, -nu*(h*src+(1-h)*uni))


def balance(h, P_D, P_T, gamma=0., case="A", nu=NU, k=K0, preference=True, x_T=.5, tol=1e-15, it=10000):
    """Steady six-substate balance. Returns populations, moments, gain, burn fractions and feed."""
    sd, st = d_source(P_D), t_source(P_T)
    ud, ut = np.full(3, 1/3), np.full(2, .5)
    Rd, Rt = d_relax(gamma), t_relax(gamma)
    d = t = 0.
    G = 1.
    for n in range(it):
        scale = G**-.5 if case == "B" else 1.
        pref = 1. if preference else 0.
        kd = k*scale*2*x_T*(1+pref*MD*t/2)
        kt = k*scale*2*(1-x_T)*(1+pref*ST*d/2)
        Nd = species(kd, sd, ud, h, nu, Rd)
        Nt = species(kt, st, ut, h, nu, Rt)
        d2, t2 = Nd[0]-Nd[2], Nt[0]-Nt[1]
        G2 = 1+d2*t2/2
        if abs(d2-d) < tol and abs(t2-t) < tol and abs(G2-G) < tol:
            d, t, G = d2, t2, G2
            break
        d, t, G = d2, t2, G2
    scale = G**-.5 if case == "B" else 1.
    kd = k*scale*2*x_T*(1+(1. if preference else 0.)*MD*t/2)
    kt = k*scale*2*(1-x_T)*(1+(1. if preference else 0.)*ST*d/2)
    Bd, Bt = float(kd@Nd), float(kt@Nt)          # burn per ion per second
    q = Nd[0]+Nd[2]-2*Nd[1]
    ns = scale                                   # ion count per species relative to 3 GW unpolarised (case B)
    out = dict(h=h, P_D=P_D, P_T=P_T, gamma=gamma, case=case, iterations=n+1, x_T=x_T,
               N_D=Nd.tolist(), N_T=Nt.tolist(), d=float(d), q=float(q), t=float(t), dt=float(d*t), G=float(G),
               sum_err=float(max(abs(Nd.sum()-1), abs(Nt.sum()-1))),
               burn_frac_D=Bd/(Bd+nu), burn_frac_T=Bt/(Bt+nu), burn_per_ion_D=Bd, burn_per_ion_T=Bt)
    for sp, B, frac in (("D", Bd, 1-x_T), ("T", Bt, x_T)):
        eNs = EN*frac*ns
        pol = (B+h*nu)*eNs                       # particle A needing the polarised source: make-up + repolarised
        out[f"feed_{sp}_A"] = pol
        out[f"feed_{sp}_per_s"] = pol/E
        out[f"inject_{sp}_A"] = (B+nu)*eNs
        out[f"burn_{sp}_A"] = B*eNs
        for name, v in SOURCES.items():
            out[f"feed_{sp}_over_{name}"] = pol/E/v
    out["T_throughput_kg_day"] = out["inject_T_A"]/E*M_T*AMU*86400
    out["T_burn_kg_day"] = out["burn_T_A"]/E*M_T*AMU*86400
    out["yield_rel"] = float(G*4*x_T*(1-x_T)) if case == "A" else 1.
    return out


def lean_simple(G, nu=NU, k=K0):
    x = (1-math.sqrt(1-1/G))/2 if G > 1 else .5
    kt = k/(2*x)
    return dict(G=G, x_T=x, burn_frac_T=kt/(kt+nu), DD_multiplier=4*(1-x)**2)


def lean_consistent(h, P_D, P_T, gamma=0.):
    """x_T with 4 G(x) x (1 - x) = 1, G from the six-state balance at that x (fixed hot density)."""
    f = lambda x: 4*balance(h, P_D, P_T, gamma, x_T=x)["G"]*x*(1-x)-1
    if f(.5) <= 0:
        return dict(x_T=.5, note="G = 1: no lean option")
    x = brentq(f, 1e-4, .5, xtol=1e-13)
    r = balance(h, P_D, P_T, gamma, x_T=x)
    return dict(x_T=x, G=r["G"], d=r["d"], t=r["t"], burn_frac_T=r["burn_frac_T"], burn_frac_D=r["burn_frac_D"],
                DD_multiplier=4*(1-x)**2, feed_T_per_s=r["feed_T_per_s"], feed_D_per_s=r["feed_D_per_s"],
                T_throughput_kg_day=r["T_throughput_kg_day"])


def gates():
    b = K0/(K0+NU)
    simple = balance(0., 1., 1., preference=False)
    six = balance(0., 1., 1.)
    zero = balance(.5, 0., 0.)
    unp = balance(0., 0., 0.)
    sums = max(balance(h, p, p*r, g, c)["sum_err"] for h in (0., .5, 1.) for p in PDS for r in TRATIO
               for g in GAMMAS for c in "AB")
    G_note = 1+b*b/2
    return dict(
        burn_fraction=dict(value=unp["burn_frac_D"], note_value=.176, rel=unp["burn_frac_D"]/.176-1),
        inject_A=dict(value=unp["inject_D_A"], note_value=970., rel=unp["inject_D_A"]/970.-1),
        dilution=dict(b=b, d_no_pref=simple["d"], P_formula=b, G_no_pref=simple["G"], G_formula=G_note,
                      G_note=1.0155, rel_vs_note=simple["G"]/1.0155-1, d_six=six["d"], t_six=six["t"],
                      G_six=six["G"], six_minus_simple_G=six["G"]-simple["G"]),
        f0=dict(G=zero["G"], G_minus_1=zero["G"]-1, d=zero["d"], t=zero["t"]),
        sum_err_max=sums,
        passed=bool(abs(unp["burn_frac_D"]/.176-1) < .01 and abs(unp["inject_D_A"]/970.-1) < .01
                    and abs(simple["G"]/1.0155-1) < .01 and abs(simple["d"]-b) < 1e-12
                    and zero["G"] == 1. and sums < 1e-12))


def thresholds(rows, case="A", ratio=1., gamma=0.):
    """Smallest grid h giving G >= 1.25 and >= 1.4, and the feed there, per D purity."""
    out = {}
    for P in PDS:
        sel = [r for r in rows if r["case"] == case and r["P_D"] == P and math.isclose(r["P_T"], P*ratio)
               and r["gamma"] == gamma]
        sel.sort(key=lambda r: r["h"])
        for tgt in (1.25, 1.4):
            ok = [r for r in sel if r["G"] >= tgt]
            if ok:
                lo = [r for r in sel if r["G"] < tgt]
                r = ok[0]
                hx = r["h"]
                if lo and lo[-1]["h"] < r["h"]:      # linear interpolation in h for the crossing
                    a = lo[-1]
                    hx = a["h"]+(tgt-a["G"])*(r["h"]-a["h"])/(r["G"]-a["G"])
                out[f"P{P:g}/G{tgt:g}"] = dict(h_grid=r["h"], h_interp=hx, G=r["G"], feed_D_per_s=r["feed_D_per_s"],
                                               feed_T_per_s=r["feed_T_per_s"],
                                               over_measured=r["feed_D_per_s"]/SOURCES["measured"],
                                               over_state_of_art=r["feed_D_per_s"]/SOURCES["state_of_art"])
            else:
                out[f"P{P:g}/G{tgt:g}"] = dict(h_grid=None, G_max=max(r["G"] for r in sel))
    return out


def score():
    from opentrap.runctl import PauseRequest
    if PauseRequest().requested():
        return 3
    rows = [balance(h, P, P*r, g, c) for c in "AB" for P in PDS for r in TRATIO for g in GAMMAS for h in HS]
    gt = gates()
    th = {f"{c}/T{r:g}/G{g:g}": thresholds(rows, c, r, g) for c in "AB" for r in TRATIO for g in GAMMAS}
    lean = dict(simple=[lean_simple(G) for G in (1.0155, 1.1, 1.2, 1.25, 1.32, 1.334, 1.4, 1.5)],
                consistent={f"h{h:g}/P{P:g}": lean_consistent(h, P, P) for P in PDS for h in (0., .5, .8, .9, 1.)})
    G30 = brentq(lambda G: lean_simple(G)["burn_frac_T"]-.30, 1.0001, 1.5)
    lean["G_for_30pct_simple"] = G30
    doc = dict(test="T-333", constants=dict(k=K0, nu=NU, I_b=I_B, eN=EN, sources=SOURCES), gates=gt,
               thresholds=th, lean=lean, rows=rows,
               notes=["Source purity P: fraction P fully aligned plus random remainder (d = q = P for D, t = P for T).",
                      "T purity is P_D x 1 or x 0.65.", "Case B holds nu = 0.078 /s (brief); ion count x G^-1/2.",
                      "Feed = make-up plus repolarised returns, the stream needing the polarised source."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in (HERE,)})
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(json.dumps(gt), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("score",))
    ap.parse_args()
    return score()


if __name__ == "__main__":
    raise SystemExit(main())
