"""Independent T-217 cross-check of findings/t217_allowance.json (rows list). No lab modules imported.

Run only through the launcher (AGENTS.md Rule W), e.g.
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-217 cross" --expect-seconds 30 -- scripts/t217_cross.py > out.txt 2>&1
Reads one JSON file, writes nothing, prints a report, exits 1 on any failure.

Model (notes/direction_d.md T-217 and the task brief), every row recomputed from scratch:
  volume-mean pressure  <p> = 0.75 B^2/(2 mu0), mu0 = 4 pi 1e-7
  u = (r/a)^2;  uniform: p = <p>, T = 12 keV;  peaked: p = <p>(1.25 - 0.5 u), T = 12 keV;
                cool:    p = <p>(1.25 - 0.5 u), T = 12 (1 - 0.35 u) keV
  equimolar D-T, n_i = n_e = p/(2 kT), n_D = n_T = n_i/2
  fusion   = Int (n_i^2/4) <sv>_DT(T) 17.6 MeV dV,  <sv> Bosch & Hale (1992) D-T, cm^3/s -> m^3/s
  brems    = Int P_B dV, Putvinski form of scripts/zero_d_advanced_fuels.py with Z_eff = 1
  thermal  = Int 1.5 p dV
  alpha    = (3.5/17.6) fusion;  neutrons = (14.1/17.6) fusion
  aux      = fusion/10 (case Q10) or 0 (case ignition)
  transport= deposit * alpha + aux - brems
  side     = (1 - reserve) transport / (2 pi a L)
  tau      = thermal / transport
  neutron_W_m2 = neutrons / (2 pi a L)   (side area only, no end faces)
  dV = 2 pi r L dr, r in [0, a], scipy.integrate.quad.
"""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "findings" / "t217_allowance.json"

MU0 = 4.0e-7 * math.pi
KEV = 1.602176634e-16          # J per keV
MEV = 1.602176634e-13          # J per MeV
E_CH = 1.602176634e-19
ME_C2_KEV = 510.999            # as in zero_d_advanced_fuels.py
E_FUS, E_ALPHA = 17.6, 3.5     # MeV
E_NEUT = E_FUS - E_ALPHA       # 14.1 MeV

# Bosch & Hale (1992) D-T (coefficients as tabulated in scripts/zero_d_advanced_fuels.py)
BG, MRC2 = 34.3827, 1124656.0
C1, C2, C3, C4, C5, C6, C7 = 1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35000e-2, -1.06750e-4, 1.36600e-5

CYLS = [(2.0, 1.0, 15.0), (2.5, 0.8, 12.0), (3.0, 1.0, 10.0)]
PROFILES = ("uniform", "peaked", "cool")
DEPOSITS = (1.0, 0.7)
RESERVES = (0.0, 0.2)
CASES = ("Q10", "ignition")
ID_KEYS = ("B_T", "a_m", "L_m", "profile", "deposit", "reserve", "case")
VAL_KEYS = ("fusion_W", "brems_W", "thermal_J", "aux_W", "transport_W", "side_W_m2", "tau_s", "neutron_W_m2")
RTOL = 1e-9


def sv_dt_m3s(T):
    theta = T / (1.0 - T * (C2 + T * (C4 + T * C6)) / (1.0 + T * (C3 + T * (C5 + T * C7))))
    xi = (BG * BG / (4.0 * theta)) ** (1.0 / 3.0)
    return C1 * theta * math.sqrt(xi / (MRC2 * T ** 3)) * math.exp(-3.0 * xi) * 1e-6


def brems_W_m3(n_e, T):
    """Putvinski e-i (relativistic) + e-e, Z_eff = 1: 7.56e-11 n_e^2 x^1/2 [...] eV cm^3/s, n in cm^-3."""
    x = T / ME_C2_KEV
    bracket = (1.0 + 1.78 * x ** 1.34) + 2.12 * x * (1.0 + 1.1 * x + x * x - 1.25 * x ** 2.5)
    n_cm = n_e * 1e-6
    return 7.56e-11 * n_cm * n_cm * math.sqrt(x) * bracket * E_CH * 1e6


def shape(profile, u):
    """(p/<p>, T keV) at u = (r/a)^2."""
    if profile == "uniform":
        return 1.0, 12.0
    if profile == "peaked":
        return 1.25 - 0.5 * u, 12.0
    if profile == "cool":
        return 1.25 - 0.5 * u, 12.0 * (1.0 - 0.35 * u)
    raise ValueError(profile)


def integrals(B, a, L, profile):
    pm = 0.75 * B * B / (2.0 * MU0)

    def local(r):
        s, T = shape(profile, (r / a) ** 2)
        p = pm * s
        n = p / (2.0 * T * KEV)
        return p, n, T

    def vint(f):
        v, err = quad(lambda r: f(r) * 2.0 * math.pi * r * L, 0.0, a, epsabs=0.0, epsrel=1e-13, limit=200)
        return v

    def fus(r):
        p, n, T = local(r)
        return 0.25 * n * n * sv_dt_m3s(T) * E_FUS * MEV

    def brm(r):
        p, n, T = local(r)
        return brems_W_m3(n, T)

    V = math.pi * a * a * L
    pmean = vint(lambda r: local(r)[0]) / V
    assert math.isclose(pmean, pm, rel_tol=1e-11), ("mean pressure", profile, pmean, pm)
    T_edge = local(a)[2]
    assert math.isclose(local(0.0)[2], 12.0) and math.isclose(T_edge, 7.8 if profile == "cool" else 12.0)
    return vint(fus), vint(brm), vint(lambda r: 1.5 * local(r)[0]), vint(lambda r: local(r)[1])/V


def expected(B, a, L, profile, deposit, reserve, case, cache):
    key = (B, a, L, profile)
    if key not in cache:
        cache[key] = integrals(B, a, L, profile)
    fusion, brems, thermal, density = cache[key]
    aux = fusion / 10.0 if case == "Q10" else 0.0
    transport = deposit * (E_ALPHA / E_FUS) * fusion + aux - brems
    side_area = 2.0 * math.pi * a * L
    recovered = .9*E_NEUT/E_FUS*fusion + transport + brems
    return dict(mean_n_m3=density, mean_pressure_Pa=thermal/(1.5*math.pi*a*a*L),
                other_W=reserve*transport, side_m2=side_area, deposited_alpha_W=transport-aux+brems,
                e40_50=.4*recovered-2*aux, e35_30=.35*recovered-aux/.30,
                fusion_W=fusion, brems_W=brems, thermal_J=thermal, aux_W=aux, transport_W=transport,
                side_W_m2=(1.0 - reserve) * transport / side_area, tau_s=thermal / transport,
                neutron_W_m2=(E_NEUT / E_FUS) * fusion / side_area)


def main():
    j = json.loads(SRC.read_bytes())
    rows = j["rows"]
    fails, warns = [], []
    need = set(ID_KEYS) | set(VAL_KEYS) | {"mean_n_m3","mean_pressure_Pa","other_W","side_m2",
                                          "deposited_alpha_W","e40_50","e35_30"}
    for row in rows:
        for key, value in row.pop("before_services_W").items():
            row["e"+key] = value
    for i, r in enumerate(rows):
        miss, extra = need - set(r), set(r) - need
        if miss:
            fails.append(f"row {i}: missing keys {sorted(miss)}")
        if extra:
            warns.append(f"row {i}: extra keys {sorted(extra)}")

    def match(r, B, a, L, prof, dep, res, case):
        try:
            return (all(math.isclose(float(r[k]), v, rel_tol=0, abs_tol=1e-12)
                        for k, v in (("B_T", B), ("a_m", a), ("L_m", L), ("deposit", dep), ("reserve", res)))
                    and r["profile"] == prof and r["case"] == case)
        except (KeyError, TypeError, ValueError):
            return False

    cache, used, worst, n_checked = {}, set(), 0.0, 0
    for B, a, L in CYLS:
        for prof in PROFILES:
            for dep in DEPOSITS:
                for res in RESERVES:
                    for case in CASES:
                        hits = [i for i, r in enumerate(rows) if match(r, B, a, L, prof, dep, res, case)]
                        tag = f"({B},{a},{L},{prof},{dep},{res},{case})"
                        if len(hits) != 1:
                            fails.append(f"{tag}: {len(hits)} matching rows")
                            continue
                        used.add(hits[0])
                        r = rows[hits[0]]
                        exp = expected(B, a, L, prof, dep, res, case, cache)
                        for k, v in exp.items():
                            if k not in r:
                                continue
                            got = float(r[k])
                            n_checked += 1
                            rel = abs(got - v) / abs(v) if v != 0.0 else abs(got)
                            worst = max(worst, rel)
                            if not math.isclose(got, v, rel_tol=RTOL, abs_tol=0.0):
                                fails.append(f"{tag} {k}: file {got!r} vs cross {v!r} (rel {rel:.3e})")
    stray = sorted(set(range(len(rows))) - used)
    if stray:
        fails.append(f"rows not in the 72-combination grid: {stray}")

    print(f"rows in file: {len(rows)}; expected 72; values compared: {n_checked}; worst rel diff {worst:.3e}")
    for (B, a, L, prof), (f, b, w, _) in cache.items():
        print(f"  B={B} a={a} L={L} {prof:8s} fusion {f:.6e} W  brems {b:.6e} W  thermal {w:.6e} J")
    for w_ in warns:
        print("WARN", w_)
    for f_ in fails:
        print("FAIL", f_)
    if fails:
        print(f"T-217 cross-check FAILED ({len(fails)} problems)")
        sys.exit(1)
    print("Independent T-217 allowance rows agree (rel tol 1e-9)")


if __name__ == "__main__":
    main()
