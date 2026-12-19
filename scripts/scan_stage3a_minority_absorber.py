"""A trace fourth ion species as an absorber of the alpha-harmonic waves (user's idea; chair's proposal F2).

Mirror ratio 5, L = 10 m, the three unstable branches n = 3, 5, 13.  Two parts.

Part 1 (table, analytic).  For every stable isotope up to neon, fully stripped: its cyclotron frequency, and
for each wave the cyclotron harmonic ``m`` nearest to the wave frequency.  The resonance ``m Omega_s(z) = omega``
is met where the field is ``1 + D`` times the midplane value, ``D = omega / (m Omega_s) - 1``; with
``B = B0 (1 + z^2/L^2)`` that is ``z = L sqrt(D)`` if ``D >= 0`` and nowhere if ``D < 0``.  Thermal motion along
the field widens it by ``k_par v_th / omega``.  Also the thermal Bessel weight ``I_m(b) exp(-b)``,
``b = (k_perp rho_t)^2``, which says how strongly a Maxwellian of that species couples at that harmonic.

Part 2 (dispersion).  The candidate is added to the plasma as a Maxwellian (electrons added for neutrality),
the local electromagnetic root of each branch is followed along ``k_par`` and the axial eigenmodes are solved,
as in ``run_stage3a_axial_modes.py``.  Each species is a ramp in concentration, every step seeded with the
root of the step before, so that the same branch is followed; a ramp ends when no branch grows any more.
Reported per branch: growth of the fastest axial mode, and the resonant (irreversible, real-frequency) rates
of electrons, alphas and the added species per unit of electric plus magnetic wave energy.  The added
species' rate over the electrons' is the ion sink it gives that wave in units of the wave's electron damping
(the balance model needs 10 for ``n = 3`` to coexist harmlessly and about 270 to remove it); its rate over the
alpha drive says how much of the wave's drive it costs.  As a measure of how far the midplane-local picture
can be trusted for a species whose resonance lies off the midplane, the local growth at the mode's ``k_rms``
is also given with the field raised by 0.1% and 0.2%.

Concentrations are trace levels on purpose: 0.1% of thermal helium-4 already takes most of the growth of all
three branches, and above about 0.5% none of them grows.

Usage:  python scripts/scan_stage3a_minority_absorber.py [--workers 3] [--species C12 O16 ...]
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.special import ive

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap.axial_eigen import solve_axial_modes, solve_local_root, trace_local_branch, with_field  # noqa: E402
from opentrap.disp_em import ElectromagneticDispersion  # noqa: E402
from opentrap.disp_es import DispersionSpecies  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402
from opentrap.scan import build_pb11_reactor_entries  # noqa: E402
from opentrap.species import Species  # noqa: E402

AMU, M_E_U, M_P_U = 1.66053906660e-27, 5.48579909065e-4, 1.007276466621
B0, L, T_ION_EV, N_ION = 10.0, 10.0, 300e3, 1.0e20
K_PAR_SEED, B_VALID = 0.3, 0.04
PUBLISHED = REPO / "findings" / "stage2a_em_results.json"
MODES = REPO / "findings" / "stage3a_axial_modes.json"
OUT = REPO / "findings" / "stage3a_minority_absorber.json"
# stable isotopes to neon: name -> (Z, atomic mass [u])
ISOTOPES = {"H1": (1, 1.00782503190), "D": (1, 2.01410177784), "He3": (2, 3.01602932197), "He4": (2, 4.00260325413),
            "Li6": (3, 6.0151228874), "Li7": (3, 7.0160034366), "Be9": (4, 9.012183065), "B10": (5, 10.01293695),
            "B11": (5, 11.00930536), "C12": (6, 12.0), "C13": (6, 13.00335483507), "N14": (7, 14.00307400443),
            "N15": (7, 15.00010889888), "O16": (8, 15.99491461957), "O17": (8, 16.99913175650), "O18": (8, 17.99915961286),
            "F19": (9, 18.99840316273), "Ne20": (10, 19.9924401762), "Ne21": (10, 20.993846685), "Ne22": (10, 21.991385114)}
BRANCHES = (3, 5, 13)
# (species, temperature [eV], per cent of the fuel-ion density in rising order)
RAMPS = [("none", T_ION_EV, (0.0,)),
         ("He4", T_ION_EV, (0.001, 0.003, 0.01, 0.03, 0.1, 0.2)), ("He4", 100e3, (0.001, 0.003, 0.01, 0.03, 0.1, 0.2)),
         ("B10", T_ION_EV, (0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.5)), ("C12", T_ION_EV, (0.001, 0.003, 0.01, 0.03, 0.1, 0.2)),
         ("O16", T_ION_EV, (0.0003, 0.001, 0.003, 0.01, 0.03, 0.1)), ("Ne20", T_ION_EV, (0.0003, 0.001, 0.003, 0.01, 0.03, 0.1)),
         ("Li6", T_ION_EV, (0.003, 0.01, 0.03, 0.1, 0.3, 1.0)), ("D", T_ION_EV, (0.1, 0.3, 1.0, 3.0)),
         ("He3", T_ION_EV, (1.0, 3.0)), ("Li7", T_ION_EV, (1.0, 3.0)), ("Be9", T_ION_EV, (1.0, 3.0))]

_base = None
_kperp: dict = {}
_k_rms: dict = {}


def nuclear_mass(name: str) -> float:
    Z, m = ISOTOPES[name]
    return (m - Z * M_E_U) * AMU


def harmonic_table(waves: dict) -> list[dict]:
    """``waves``: n -> dict(omega_over_Omp, k_perp_rho_p, sigma_z_m, k_rms)."""
    m_p = M_P_U * AMU
    rho_p = math.sqrt(T_ION_EV * 1.602176634e-19 / m_p) / (1.602176634e-19 * B0 / m_p)
    rows = []
    for name, (Z, _) in ISOTOPES.items():
        mass = nuclear_mass(name)
        Om = Z * m_p / mass                                                  # in units of Omega_p
        rho_t = math.sqrt(T_ION_EV * 1.602176634e-19 / mass) / (Z * 1.602176634e-19 * B0 / mass)
        v_th = math.sqrt(2.0 * T_ION_EV * 1.602176634e-19 / mass)
        row = {"species": name, "Z": Z, "Omega_over_Omega_p": Om, "waves": {}}
        for n, w in waves.items():
            m = max(1, round(w["omega_over_Omp"] / Om))
            D = w["omega_over_Omp"] / (m * Om) - 1.0
            b = (w["k_perp_rho_p"] * rho_t / rho_p) ** 2
            doppler = w["k_rms"] * v_th / (w["omega_over_Omp"] * 1.602176634e-19 * B0 / m_p)
            row["waves"][f"n{n}"] = {
                "harmonic": m, "field_offset": D, "z_res_m": L * math.sqrt(D) if D >= 0.0 else None,
                "z_res_over_sigma_z": L * math.sqrt(D) / w["sigma_z_m"] if D >= 0.0 else None,
                "doppler_width_in_field": doppler, "offset_over_doppler": D / doppler,
                "bessel_weight": float(ive(m, b)), "b": b}
        rows.append(row)
    return rows


def _init() -> None:
    global _base
    lower_priority("idle")
    _base = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha",
                                       birth_kind="flat_secondary", mirror_R=5.0)


def run_step(name: str, T_eV: float, pct: float, seeds: dict) -> dict:
    """One concentration.  ``seeds`` (harmonic -> complex frequency at ``K_PAR_SEED``, or ``None`` for a branch
    no longer followed) is updated in place with the roots found."""
    t0 = time.time()
    entries = list(_base)
    if name != "none":
        Z = ISOTOPES[name][0]
        n_m = 0.01 * pct * N_ION
        i_e = next(i for i, e in enumerate(entries) if e.species.name == "e")
        sp_e = entries[i_e].species
        entries[i_e] = DispersionSpecies(dataclasses.replace(sp_e, density=sp_e.density + Z * n_m))
        entries.append(DispersionSpecies(Species(name=f"{name}_minority", Z=Z, mass=nuclear_mass(name), density=n_m, T_eV=T_eV)))
    disp = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    sp_p = entries[0].species
    Om_p, rho_p = sp_p.omega_c(B0), sp_p.rho_t(B0)
    out: dict = {"species": name, "T_eV": T_eV, "per_cent_of_fuel_ions": pct, "branches": {}}
    for n in BRANCHES:
        rec: dict = {}
        out["branches"][f"n{n}"] = rec
        if seeds[n] is None:
            rec["error"] = "branch not followed beyond the concentration at which it was lost"
            continue
        kp = _kperp[n] / rho_p
        try:
            w_seed, ok = solve_local_root(disp, seeds[n] * Om_p, kp, K_PAR_SEED)
            rec["local_root_at_seed_k_par"] = [w_seed.real / Om_p, w_seed.imag / Om_p, bool(ok)]
            if not ok:
                raise RuntimeError("seed root not converged")
            if abs(w_seed / Om_p - seeds[n]) > 0.02:
                raise RuntimeError("seed root jumped to another branch")
            seeds[n] = w_seed / Om_p
            br = trace_local_branch(disp, w_seed, kp, K_PAR_SEED, k_par_max=40.0, n_k=320)
            rec["gamma_local_max_over_Omp"] = float(np.max(br.omega.imag) / Om_p)
            modes = solve_axial_modes(br, L, b_valid=B_VALID, k_max=40.0, n_keep=3)
            rec["axial_modes"] = [{"omega_re_over_Omp": m.omega.real / Om_p, "gamma_over_Omp": m.omega.imag / Om_p, "parity": m.parity,
                                   "sigma_z_m": m.sigma_z, "k_rms": m.k_rms,
                                   "rates_res_over_Omp": {k: v / Om_p for k, v in m.rates_res.items()},
                                   "rates_over_Omp": {k: v / Om_p for k, v in m.rates.items()}} for m in modes]
            # local root at the k_rms of the unperturbed mode, at the midplane field and 0.1%, 0.2% above it
            k_typ = _k_rms[n]
            w0 = complex(np.interp(k_typ, br.k_par, br.omega.real), np.interp(k_typ, br.k_par, br.omega.imag))
            rec["local_gamma_at_k_rms_by_field"] = {}
            for b in (1.0, 1.001, 1.002):
                w, ok = solve_local_root(with_field(disp, B0 * b), w0 * b, kp, k_typ)
                rec["local_gamma_at_k_rms_by_field"][f"{b:.3f}"] = [w.imag / Om_p, bool(ok)]
        except Exception as exc:                                    # a branch that is lost is a result, recorded as such
            rec["error"] = f"{type(exc).__name__}: {exc}"
            seeds[n] = None
    out["seconds"] = round(time.time() - t0, 1)
    return out


def run_ramp(arg: tuple[str, float, tuple]) -> list[dict]:
    name, T_eV, pcts = arg
    pub = {r["harmonic_n"]: r["em"] for r in json.loads(PUBLISHED.read_text(encoding="utf-8"))["cases"]["mirror_R5_flat"] if r["em_found"]}
    global _kperp, _k_rms
    _kperp = {n: pub[n]["k_perp_rho_p"] for n in BRANCHES}
    _k_rms = {3: 2.05, 5: 2.68, 13: 3.53}
    seeds = {n: complex(pub[n]["omega_re_over_Omp"], pub[n]["gamma_over_Omp"]) for n in BRANCHES}
    rows = []
    for pct in pcts:
        row = run_step(name, T_eV, pct, seeds)
        rows.append(row)
        growing = [b["axial_modes"][0]["gamma_over_Omp"] > 0.0 for b in row["branches"].values() if b.get("axial_modes")]
        if not any(growing):
            break
    return rows


def _line(r: dict) -> str:
    cells = []
    for n in BRANCHES:
        b = r["branches"][f"n{n}"]
        if b.get("axial_modes"):
            m = b["axial_modes"][0]
            rr = m["rates_res_over_Omp"]
            mino = sum(v for k, v in rr.items() if k.endswith("_minority"))
            cells.append(f"n{n}: gamma {m['gamma_over_Omp']:+.2e}, minority/e {mino / rr['e']:8.2e}, minority/alpha {mino / -rr['alpha']:6.3f}")
        else:
            cells.append(f"n{n}: no axial mode ({b.get('error', 'none confined')[:60]})")
    return (f"{r['species']:<5s} {r['T_eV'] / 1e3:4.0f} keV {r['per_cent_of_fuel_ions']:7.4f}%  " + "  |  ".join(cells)
            + f"   [{r['seconds']:.0f} s]")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--table-only", action="store_true")
    ap.add_argument("--species", nargs="*", default=None,
                    help="run only the ramps of these species and replace their rows in the existing result")
    args = ap.parse_args()
    lower_priority("idle")

    ref = {}
    for e in json.loads(MODES.read_text(encoding="utf-8"))["part_b_axial_modes"]:
        if e["case"] == "mirror_R5_flat" and e["kperp_exponent"] == 0.0 and e["electron_model"] == "cutoff_c" and e["harmonic_n"] in BRANCHES:
            m = max((q for q in e["modes_by_L"]["10.0"] if q["gamma_over_Omp"] > 0.0), key=lambda q: q["gamma_over_Omp"])
            ref[e["harmonic_n"]] = {"omega_over_Omp": m["omega_re_over_Omp"], "k_perp_rho_p": e["k_perp_rho_p"],
                                    "sigma_z_m": m["sigma_z_m"], "k_rms": m["k_rms"]}
    table = harmonic_table(ref)
    print("Part 1: nearest cyclotron harmonic of each fully stripped isotope to each wave")
    print(f"{'species':<6s} {'Om/Om_p':>8s} " + " ".join(f"| n={n}: m, offset %, z_res/sigma, offset/Doppler, Bessel" for n in BRANCHES))
    for r in table:
        cells = []
        for n in BRANCHES:
            c = r["waves"][f"n{n}"]
            zs = "  none" if c["z_res_over_sigma_z"] is None else f"{c['z_res_over_sigma_z']:6.2f}"
            cells.append(f"| {c['harmonic']:3d} {100 * c['field_offset']:+7.3f} {zs} {c['offset_over_doppler']:+7.2f} {c['bessel_weight']:9.2e}")
        print(f"{r['species']:<6s} {r['Omega_over_Omega_p']:8.5f} " + " ".join(cells))
    out = {"metadata": {"description": "A trace fourth ion species as an absorber of the alpha-harmonic waves (mirror ratio 5, L = 10 m)",
                        "T_ion_eV": T_ION_EV, "fuel_ion_density_m3": N_ION, "reference_modes": ref,
                        "limits": ["minority Maxwellian; fuel not diluted, electrons added for neutrality",
                                   "axial modes from the midplane-local root with a linear dependence on field: a species whose "
                                   "resonance lies off the midplane is treated only as far as Doppler broadening brings it to the midplane",
                                   "linear theory: what the absorbed power does to the minority distribution is not followed"]},
           "harmonic_table": table, "variants": []}
    ramps = RAMPS
    if args.species:
        ramps = [r for r in RAMPS if r[0] in args.species]
        out["variants"] = [v for v in json.loads(OUT.read_text(encoding="utf-8"))["variants"] if v["species"] not in args.species]
    if not args.table_only:
        t0 = time.time()
        with Pool(args.workers, initializer=_init) as pool:
            for rows in pool.imap(run_ramp, ramps):
                for r in rows:
                    out["variants"].append(r)
                    print(_line(r), flush=True)
                OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"\n{time.time() - t0:.0f} s")
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"Saved {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
