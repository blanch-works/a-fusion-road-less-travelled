"""Reading of the S3 test-particle results for Gate G6b (Fable).  No simulation: arithmetic on
``findings/stage3a_testparticle.json`` (seconds).

1. Fluctuation identity.  For a thermal ensemble under any Hamiltonian kick, <exp(-dK/T)> = 1, so for
   small kicks the mean energy gain is half the mean squared kick over the temperature:
   <dK> = <dK^2> / (2 T).  It ties the mean heating to the energy diffusion and is an exact benchmark
   of the ensemble average, independent of the integrator.

2. Power throughput.  The test particles were run at multiples a of a nominal field E0_sat.  In a
   steady state the amplitude is not a free choice: the wave carries a power P_ch per unit cross-section
   of the flux tube (a fraction of the alpha power) and loses it to two sinks of the same mode,

       P_e(a)   = 2 gamma_e Omega_p W_A(a)   = c_e a^2     electron Landau damping
       P_ion(a) = (flux) <dK>(a)             = c_ion a^4   second-order cyclotron heating, one crossing

   Solving c_e a^2 + c_ion a^4 = P_ch gives the amplitude, and the ion:electron ratio is c_ion a^2 / c_e.
   A steady amplitude is the unfavourable case: in a bursting state the ratio is larger (it grows as a^2).

3. Phase memory between crossings (estimate, not a simulation).  Between two crossings of the layer the
   resonant phase advances by  dPhi = j Omega_s0 pi (L / v_perp) (delta - v_par^2 / (2 v_perp^2)),
   delta = 2 omega / (j Omega_s0) - 1.  A kick dK in perpendicular energy changes it by
   (3/2) dPhi dK / K_perp.  Successive kicks are independent (heating irreversible without collisions)
   when  K_s = (3/2) |dPhi| rms(dK) / T > 1.  Thermal values v_perp^2 = 2 T / m, v_par^2 = T / m.

Usage:  python scripts/analyse_stage3a_testparticle.py  [--out findings/stage3a_testparticle_reading.json]
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
E_CHARGE = 1.602176634e-19
M_P = 1.67262192369e-27
M_B11 = 11.00656 * 1.66053906660e-27          # bare boron-11 nucleus
E_FUS_J = 8.68e6 * E_CHARGE                    # p + B11 -> 3 alpha
J_RES = {"B11": 11, "p": 7}                    # second-order resonance 2 omega = j Omega_s
MASS = {"B11": M_B11, "p": M_P}
CHARGE = {"B11": 5 * E_CHARGE, "p": E_CHARGE}


def _collect(obj, out: dict) -> None:
    if isinstance(obj, dict):
        if "case" in obj and "a" in obj and "P_A_W_m2" in obj:
            out[(obj["case"], float(obj["a"]))] = obj
        for v in obj.values():
            _collect(v, out)
    elif isinstance(obj, list):
        for v in obj:
            _collect(v, out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=REPO / "findings" / "stage3a_testparticle.json")
    ap.add_argument("--inventory", type=Path, default=REPO / "findings" / "stage3a_g6a_checks.json")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_testparticle_reading.json")
    args = ap.parse_args()

    d = json.loads(args.results.read_text(encoding="utf-8"))
    inv = json.loads(args.inventory.read_text(encoding="utf-8"))
    n_p, n_B = inv["metadata"]["n_p_m3"], inv["metadata"]["n_B_m3"]
    sigma_v = inv["S1_inventory"]["sigma_v_m3_s"]
    p_fus = n_p * n_B * sigma_v * E_FUS_J
    recs: dict = {}
    _collect(d["part_b"], recs)
    _collect(d["raw_records"], recs)
    cases = sorted({k[0] for k in recs})
    out = {
        "metadata": {
            "description": "Reading of the S3 single-crossing results: fluctuation identity, power throughput, phase-memory estimate",
            "inputs": [str(args.results.relative_to(REPO)).replace("\\", "/"), str(args.inventory.relative_to(REPO)).replace("\\", "/")],
            "fusion_power_density_W_m3": p_fus, "sigma_v_m3_s": sigma_v, "n_p_m3": n_p, "n_B_m3": n_B,
            "E_fus_MeV": 8.68,
        },
        "cases": {},
    }
    print(f"fusion power density {p_fus / 1e6:.3f} MW/m3")
    for name in cases:
        rows = [recs[k] for k in sorted(recs) if k[0] == name]
        r0 = rows[0]
        sp = "B11" if name.startswith("B5") else "p"
        L, B0, T_J = r0["L"], r0["B0"], None
        e0_sat = r0["E0"] / r0["a"]
        omega_p = E_CHARGE * B0 / M_P
        table, c_num, c_den, c_e, rms1 = [], 0.0, 0.0, None, None
        for r in rows:
            a, m, m2 = r["a"], r["mean_dK_over_T"], r["mean_dK2_over_T2"]
            T_J = r["mean_dK_J"] / m
            p_ion, ratio = r["P_A_W_m2"], r["gamma_NL_over_gamma_e"]
            p_e = p_ion / ratio
            c_e = p_e / a ** 2
            rel = r["se_dK_over_T"] / abs(m)
            if a <= 0.5 + 1e-9:
                c_num += (p_ion / a ** 4) / rel ** 2
                c_den += 1.0 / rel ** 2
                rms1 = math.sqrt(m2) / a ** 2                  # rms kick at a = 1 from the a^2 law
            table.append({"a": a, "mean_dK_over_T": m, "se_dK_over_T": r["se_dK_over_T"],
                          "half_mean_dK2_over_T2": m2 / 2.0, "identity_ratio": m / (m2 / 2.0),
                          "P_ion_W_m2": p_ion, "P_e_W_m2": p_e, "ion_to_electron": ratio,
                          "ion_to_electron_se": r["gamma_NL_se_over_gamma_e"]})
        c_ion = c_num / c_den
        a20 = math.sqrt(20.0 * c_e / c_ion)
        p20 = c_ion * a20 ** 4 + c_e * a20 ** 2
        scen = []
        for label, p_ch in [("all alpha power of a column 2L long", p_fus * 2 * L),
                            ("half of it", 0.5 * p_fus * 2 * L),
                            ("a fifth of it", 0.2 * p_fus * 2 * L),
                            ("a twentieth of it", 0.05 * p_fus * 2 * L)]:
            x = (-c_e + math.sqrt(c_e ** 2 + 4.0 * c_ion * p_ch)) / (2.0 * c_ion)
            scen.append({"label": label, "P_ch_W_m2": p_ch, "a": math.sqrt(x), "E0_V_m": math.sqrt(x) * e0_sat,
                         "ion_to_electron": c_ion * x / c_e, "ion_share": c_ion * x / (c_e + c_ion * x)})
        # phase memory between crossings
        j = J_RES[sp]
        om_s0 = CHARGE[sp] * B0 / MASS[sp]
        delta = 2.0 * r0["omega"] / (j * om_s0) - 1.0
        v_perp = math.sqrt(2.0 * T_J / MASS[sp])
        dphi = j * om_s0 * math.pi * (L / v_perp) * (delta - 0.25)
        ks1 = 1.5 * abs(dphi) * rms1                            # K_s at a = 1; K_s = ks1 * a^2
        a_c = 1.0 / math.sqrt(ks1)
        out["cases"][name] = {
            "species": sp, "L_m": L, "sigma_z_m": r0["sigma_z"], "E0_sat_V_m": e0_sat, "steps_per_Tp": r0["steps_per_Tp"],
            "rows": table, "c_ion_W_m2": c_ion, "c_e_W_m2": c_e, "ion_to_electron_per_a2": c_ion / c_e,
            "a_where_ratio_is_20": a20, "P_where_ratio_is_20_W_m2": p20,
            "column_length_for_ratio_20_m": p20 / p_fus, "throughput": scen,
            "resonance": {"j": j, "delta": delta, "z_res_m": L * math.sqrt(delta) if delta > 0 else None,
                          "z_res_over_sigma_z": L * math.sqrt(delta) / r0["sigma_z"] if delta > 0 else None},
            "phase_memory_estimate": {"dPhi_rad_between_crossings": dphi, "rms_kick_over_T_at_a1": rms1,
                                      "K_s_per_a2": ks1, "a_threshold": a_c,
                                      "K_s_at_full_alpha_power": ks1 * scen[0]["a"] ** 2},
        }
        print(f"\n{name}: P_ion = {c_ion:.3e} a^4, P_e = {c_e:.3e} a^2 W/m2; ion:electron = {c_ion / c_e:.0f} a^2; "
              f"identity ratio {min(t['identity_ratio'] for t in table if t['a'] <= 0.5):.3f}-{max(t['identity_ratio'] for t in table if t['a'] <= 0.5):.3f} (a <= 1/2)")
        print(f"  resonance at z = {L * math.sqrt(max(delta, 0)):.3f} m = {L * math.sqrt(max(delta, 0)) / r0['sigma_z']:.2f} sigma_z; "
              f"ratio 20 needs a = {a20:.3f}, {p20 / 1e6:.2f} MW/m2 (alpha power of {p20 / p_fus:.1f} m of column)")
        for s in scen:
            print(f"  {s['label']:<38s} {s['P_ch_W_m2'] / 1e6:6.2f} MW/m2  a = {s['a']:.3f}  E0 = {s['E0_V_m']:.2e} V/m  ion:electron = {s['ion_to_electron']:6.1f}  ion share {s['ion_share']:.3f}")
        print(f"  phase memory: K_s = {ks1:.0f} a^2, lost above a = {a_c:.3f}; K_s = {ks1 * scen[0]['a'] ** 2:.0f} at full alpha power")
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
