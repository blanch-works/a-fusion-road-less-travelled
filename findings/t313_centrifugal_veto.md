# T-313 · Cheap veto for a centrifugal D–T annulus (torque, ash, voltage)

**PRELIMINARY.** This is a CPU screen of [notes/t310_options.md](../notes/t310_options.md) §3.1, in the favourable case only. Every lifetime comes from a ruler outside its checked range.

**Plain words.**
- **The rotor is not vetoed.** In the favourable case it costs **127 MW** at the cheapest scanned point: inner K_D 220 keV, T_e 24 keV, ash surface at b_a = 2.0, P_H 0.6, 5% ash.
  - At P_H 0.75 the minimum is 143 MW.
  - The memo's own point (K_D 320, T_e 24, b_a 1.5, P_H 0.75) costs **209 MW** with the computed fuel lifetimes, and 237 MW with 78 s fuel (memo 238).
  - Under the stop rule this is **below 260 MW**, so the rotor stays only provisionally. It still owes:
    - a physically specified extraction point;
    - separate ion and electron power and charge balances;
    - a source for the 7.4–9.5 MV radial bias.
- **Helium sets the cost.** Thermal helium has to be removed at b_a ≤ 1.25–2.0 to stay at or below 0.05 n₀, so removing it there carries away most of the angular momentum. At the memo point the largest accessible b_a is **1.5**, the desk's forecast value. Lower rotation (220 keV) allows b_a up to 1.75–2.0.
- **The cheapest rows leak deuterium.** At K_D 220 the effective D lifetime is 21–48 s, below the 78 s reference. That D current is not charged here; only its torque is. With fuel held at 78 s or more, the minimum is **146 MW** (K_D 260, T_e 24, b_a 1.75, P_H 0.6). Tritium is held for thousands of seconds at every setting: equal temperatures with unequal masses make a D-leaking, T-trapping rotor.
- **Fields, bias and passive selectivity.**
  - At K_D 320: Ω 2.22×10⁶ s⁻¹, inner and outer edge fields 16.6 and 19.9 MV/m, bias 8.98 MV, Ω/Ω_cD 0.015.
  - The mass load is 1.38 MPa, so the outside field is 3.53 T for a 3 T inside field.
  - The alpha gyroradius is 0.090 m, 18% of the 0.492 m width.
  - Passive radial ash removal needs D_He ≥ 0.0025 m²/s at P_H 0.75. Against the computed D lifetimes (21–1018 s) that is a selectivity burden of τ_D/8 s, about 3 to 130 times; it is 10 times at 78 s.

## Model

- **Geometry and scan.** r_i 2.50 m, r_o 2.992 m, 3 T × 300 m, 25 T neck (R = 8.333), n₀ 5×10¹⁹ fuel ions, T_i 30 keV. 8 and 16 equal-area shells at their mean r². The scan covers inner K_D 220–360 keV and T_e 21.6, 24, 30 keV, each with no ash and with 5% ash.
- **Potential.** V(b) and x_s(b) come from the memo's three equations. With ash, the solver adds 2n_He exp[(2V − gK_He)/T_i] and takes n_e0 = 1.1 n₀.
- **Monotonicity.** Checked on 241 values of b for every setting. x_D, x_T, x_He and V all rise to the neck everywhere, so a coincident mask is exact for the fuel and a mask at b_a is exact for helium.
- **Lifetimes.** From the sealed T-271 finite-volume operator, imported:
  - lifetime = 1/λ_min on the 112×160 and 224×320 meshes with first-order extrapolation;
  - tabulated on a 0.5 grid in x and splined in ln τ − x (spline error ≤ 3.4%);
  - helium uses the same operator with its test mass, against an absorbing surface at b_a with perfect selectivity;
  - τ₀: D 0.0815 s, T 0.0997 s, He²⁺ 0.0287 s.
  - Regression: the T-278 coincident cell (R 5, x 113/30) gives 321.40 / 286.23 τ₀, against 321.4 / 286.2.
- **Torque, favourable case.** Each corotating exit on its own field line costs 2K/b (qψ cancels). Neutrons leave at birth (66 MW at K_D 320), thermal helium at b_a, fast alphas and fuel at the neck. Viscosity, charge exchange and leakage are zero. Fuel is also priced with ×2 and ×4 lever arms.
- **Energy cross-check.** Per particle, lab energy minus rotating-frame energy, averaged over gyrophase, equals Ω × ΔP_φ exactly for neutrons, helium at 1.5 and at the neck, and D at the neck. Supplying ΩΔP_φ once is therefore the whole external cost. Adding the rotation energy per transit on top would count it twice.

## Hand values (memo against computed, K_D 320, T_e 24)

| Quantity | Memo | Computed | Δ |
|---|---|---|---|
| g K_D (keV) | 282 | 281.6 | −0.1% |
| V (keV) | 134 | 134.3 | +0.2% |
| x_D / x_T / x_He / x_e | 4.9 / 9.6 / 9.7 / 5.6 | 4.91 / 9.58 / 9.70 / 5.59 | ≤ 0.2% |
| Neutrons (MW) | 66 | 66.5 | +0.7% |
| He, all at birth / neck (MW) | 265 / 32 | 263.7 / 31.6 | −0.5% / −1.1% |
| He at P_H 0.75, b_a 1.5 (MW) | 141 | 139.7 | −0.9% |
| Fuel at 78 s (MW) | 31 | 30.5 | −1.6% |
| Total (MW) | 238 | 236.7 | −0.5% |
| Bias (MV) / E_i (MV/m) | 9.0 / 16.6 | 8.98 / 16.61 | −0.2% / +0.1% |
| Mass load (MPa) / outside field (T) | 1.38 / 3.53 | 1.384 / 3.533 | +0.3% / +0.1% |
| x_He at b_a 1.5 | about 3.3 | 3.43 | **+3.9% (flag)** |

## Accessible b_a and minimum torque (16 shells, 5% ash; full table in the JSON)

Largest b_a with source-weighted thermal He ≤ 0.05 n₀ at P_H 0.6 / 0.75 / 1:

| K_D \ T_e | 21.6 | 24 | 30 |
|---|---|---|---|
| 220 | 1.75 / 1.75 / 1.75 | 2.0 / 1.75 / 1.75 | 2.0 / 2.0 / 2.0 |
| 260 | 1.5 / 1.5 / 1.5 | 1.75 / 1.5 / 1.5 | 1.75 / 1.75 / 1.75 |
| 290 | 1.5 / 1.5 / 1.5 | 1.5 / 1.5 / 1.5 | 1.75 / 1.5 / 1.5 |
| 320 | 1.5 / 1.25 / 1.25 | 1.5 / 1.5 / 1.25 | 1.5 / 1.5 / 1.5 |
| 360 | 1.25 / 1.25 / 1.25 | 1.25 / 1.25 / 1.25 | 1.5 / 1.5 / 1.25 |

Every setting has at least b_a = 1.25. The accessible set always runs from 1.25 up to the value shown.

Favourable torque at P_H 0.75 and the largest accessible b_a, with the effective D lifetime:

| K_D \ T_e | 21.6 | 24 | 30 |
|---|---|---|---|
| 220 | 143 MW (46 s) | 147 (36 s) | 149 (21 s) |
| 260 | 174 (113 s) | 176 (85 s) | 168 (46 s) |
| 290 | 190 (230 s) | 192 (165 s) | 197 (83 s) |
| 320 | 235 (426 s) | 209 (317 s) | 212 (148 s) |
| 360 | 263 (1018 s) | 263 (694 s) | 235 (327 s) |

Minima, 5% ash:

| Case | Torque (MW) | Fuel lever ×2 / ×4 (MW) | Setting | Breakdown (MW) |
|---|---|---|---|---|
| Overall | **126.6** | 144 / 180 | K_D 220, T_e 24, b_a 2.0, P_H 0.6 | neutrons 45.7, thermal He 54.4, fast 8.7, fuel 17.8 |
| P_H 0.75 | 142.6 | 156 / 184 | K_D 220, T_e 21.6, b_a 1.75 | — |
| P_H 1 | 163.1 | — | K_D 220, T_e 21.6, b_a 1.75 | — |

Without ash the minimum is 129.7 MW. Shell count changes torque by under 0.03%, and He and fuel lifetimes by up to 3%.

## Where the ruler is out of range (what would earn the §6.2 GPU test)

Every lifetime-dependent row is marked in the JSON:
- No checked row has a coincident mask at R ≠ 5. Fuel sits at R 8.33, and helium at R = b_a.
- Helium has never been checked on this operator.
- x_T at 6.2–15.8 and the outer-shell x_D at higher K_D lie beyond T-278's x range of 3–6.

The decision rests on the **helium lifetime at b_a 1.5–2.0** (x_He about 1–10). There the extrapolation step is 5–10% and the accessible boundary moves by one grid step. That boundary, together with the D lifetimes below 78 s at K_D 220–260, is what §6.2 should measure. The potential is a trial closure (rotating Maxwellians upstream). The electron throat current against the wall current, the kinetic presheath and off-rigid rotation are not checked.

## Forecast

- **Astra hand value: HIT.** 238 MW at K_D 320 / T_e 24 / b_a 1.5 / P_H 0.75; recomputed as 236.7 MW with 78 s fuel, and 209 MW with the computed fuel lifetimes.
- **Chair: MISS.** Scan minimum 200–270 MW; measured 127 MW, well below the range, so this is a provisional pass, not a park. The breaking condition did not occur: thermal He is held to 5% at b_a ≥ 1.5 for 12 of 15 (K_D, T_e) settings at P_H 0.75.

Files: [data](t313_centrifugal_veto.json), [script](../scripts/t313_centrifugal_veto.py), [tests](../tests/test_t313_centrifugal_veto.py). CPU about 2.5 min.
