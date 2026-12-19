# T-290 · Synchrotron, kinetic electron loss and the central-field lever

**MEASURED (pump scaling, lifetimes, synchrotron line) · PRELIMINARY (budget: mixed geometry, no end-cell equilibrium, electron F extrapolated past x = 7, support cost unpriced).**

At the 5 T design field the 180 kV, R_p 0.83 point is about zero once central synchrotron and the kinetic electron loss are included. Synchrotron costs 83 MW. With the electron potential drop at low field, the margin after the 40 MW is −4 to +5 MW (φ = 1, helium at 45 keV). The coincident drop gives +42 MW, and the Cohen time +51 MW.

Lowering the central field at the fixed 25 T choke buys most of the room back. At 4 T the margin is +143 to +189 MW, and at 3 T +280 to +319 MW, across the same electron cases. Three things add up:
- synchrotron falls as B^2.5 (48 and 23 MW);
- the pump rate falls as 1/R_T (×0.80 and ×0.60, exactly);
- alpha retention rises (T-291: f_g 0.786 → 0.818 → 0.850).

Against that, β rises (thermal 4.8% → 7.6% → 13.4%; with the fast alphas 6.2% → 9.8% → 17.6%) and the alpha orbits widen (ρ_α/a 0.033 → 0.055).

**The 10 T variant of the design point is excluded by the synchrotron line alone:** 472 MW at reflectivity 0.8, more than the whole room of any row here.

## Model

- **Budget:** [`scripts/t290_budget.py`](../scripts/t290_budget.py) imports the sealed `t283_budget` and re-implements its margin with two switchable additions:
  - **(vii) Synchrotron.** The lab's capped Trubnikov cylinder (`zero_d_advanced_fuels.sync_W_m3`) for the central cell.
    - Inputs: n_e = n(1 + 2r) including the fast-alpha electrons (r from the matching T-291 mask), T_e = 30 keV, field B0, a = 1.644 m, wall reflectivity 0.8 (0.6 and 0.9 as sensitivities), times the budget volume.
  - **(viii) Electron hook.** F(z) multiplies the Cohen electron time on the kinetic side only: F(z)·shape(z)·j = shape(x0)·d0, with the right-hand side untouched. End electrons leave at (x_e + δ)T instead of (1 + x_e)T.
    - F and δ come from [T-287](t287_electrons.md) (findings/t287_electrons.json, b3eac943…), which was scored while this run was in progress, so the measured tables replace the forecast placeholders. Four cases are used: coincident, and drop at R = 1, 0.3 and 0.05 of the central field.
    - Both are interpolated in x (log-linear in F). Every separated case here has x_e between 7.6 and 8.9, beyond T-287's x ≤ 7 grid, so **F is extrapolated there**.
  - With (vii) and (viii) off, the budget reproduces t283_budget for all 264 stored T-283 cases and switch subsets to 0.0 MW, and T-283's stored values to 0.0 MW.
  - A constant F = 0.23 gives exactly the x_e that solves shape(z) = shape(x0)d0/(F j) (7.956 against 6.673). The same F on both sides would cancel; a test checks this.
- **Fields:** the choke is 25 T, the barrier minimum 1.5 T and the potential peak 4.15 T, so the dip mirror ratio is 16.67 throughout. Settings: 180 kV, dip −30 kV, 6 m, 10 ms.

| B0 | R_T | Barrier ratio | R_p |
|---|---:|---:|---:|
| 5 T | 5 | 0.3 | 0.83 |
| 4 T | 6.25 | 0.375 | 1.0375 |
| 3 T | 8.33 | 0.5 | 1.383 |

- **Pump: where the central field enters part E.** The door's fields are B_T = 50, E_BB = 3 and B0 = 10, twice the physical ones. With the choke and the barrier held fixed:
  1. `door.nu_entry`: its literal 1/5 is 1/R_T. It is scaled by 5/R_T.
  2. `door.f_pass_E`: γ (from nu_entry, ∝ 1/R_T) × B_b/B0. The product is B_b/B_T, so the passing density in the barrier does not depend on B0. It is generalised with both factors; equal to 1×10⁻¹⁶.
  3. `door.B_T` is the choke field. It enters the entry pitch y = μB_T/W, which is uniform on [0, 1] at the throat for any B0. It also enters the throat return test, the strip widths, t_pass_mean (B_b/B_T), pitch_angle and theta_edge. All are unchanged.
  4. Nothing in the sampler reads B0. One chunk per new field with `door.B0` patched (8 and 6 in door units) **equals T-282's cached chunk bit for bit**.
  5. `t243_budget`'s `plug_state(R = B_T/B0)` is not on the part-E path.

  So the pumped probability per entry, the fixed point (f* = 0.02684 at every field) and trapped/passing (0.271) are T-282's, and **p = p_T282 × 5/R_T exactly**. The plug test stays at the barrier field, as in part E. The pump is the flat-cell model at every field, while the lifetimes and alpha masks use the 4.15 T peak (mixed geometry, as in T-283's R_p 0.83 rows).
- **Lifetimes:** finite-volume direct lifetimes at (x 6, R_T, R_p) on the three T-278 meshes, with a first-order three-mesh headline. Exit energy is taken at the finest mesh. The 5 T map meshes equal T-280's exactly (two-mesh 1654.0 / 1298.0).
- **Alpha retention:** f_g and P_H come from T-291's peak-field masks (rt5_rp0.83, rt6.25_rp1.04, rt8.33_rp1.38), released and committed (97ac1f8, 13905459…), so the χ = 12, R_p 0.83 placeholder was not needed. The bremsstrahlung (vi) uses each mask's n_fast/n.

## 1. The lever by field

| | 5 T | 4 T | 3 T |
|---|---:|---:|---:|
| Pump p (s⁻¹), ratio to 5 T | 0.07632 ± 0.00046, 1 | 0.06106 ± 0.00037, **0.800** | 0.04579 ± 0.00028, **0.600** |
| Direct lifetime D (τ₀): meshes; three-mesh | 1781.6, 1717.8, 1684.7; **1651.5** | 2079.6, 1990.2, 1958.8; **1927.5** | 2560.2, 2352.4, 2341.1; **2329.7** |
| Direct lifetime T (τ₀): meshes; three-mesh | 1404.6, 1351.3, 1324.1; **1297.0** | 1659.2, 1583.1, 1557.6; **1532.0** | 2067.3, 1899.7, 1887.1; **1874.5** |
| Observed order (D / T) | 0.95 / 0.97 | 1.51 / 1.58 | 4.19 / 3.73 |
| Exit energy D / T (units of T) | 6.690 / 6.675 | 6.701 / 6.686 | 6.724 / 6.710 |
| Alpha f_g / P_H (T-291) | 0.786 / 0.643 | 0.818 / 0.684 | 0.850 / 0.727 |
| Synchrotron, R_w 0.8 (0.6 / 0.9), MW | **83.4** (118.0 / 59.0) | **47.7** (67.5 / 33.8) | **23.3** (32.9 / 16.4) |
| Fast-alpha bremsstrahlung, MW | 1.91 | 1.99 | 2.08 |
| β thermal / with fast alphas | 4.83% / 6.23% | 7.55% / 9.81% | 13.42% / 17.58% |
| ρ_α / a (3.52 MeV) | 0.033 | 0.041 | 0.055 |
| Classical ion χ (m²/s), relative to 5 T | 3.7×10⁻⁴, 1 | 5.7×10⁻⁴, 1.56 | 1.0×10⁻³, 2.78 |
| Gyro-Bohm χ, T-246 convention ρ²v/a (m²/s) | 20.4 | 31.9 | 56.7 |
| Context: T-291 edge-weighted f_g at the matching field | 0.742 (−4.4 points, ≈ −27 MW) | 0.761 (−5.7, ≈ −34 MW) | 0.773 (−7.7, ≈ −46 MW) |

**Notes on the table:**
- **Pump.** The pump error is fully correlated across fields.
- **Synchrotron.** The lab function gives 83.41 MW at 5 T and 0.8. The chair's hand figure, 82.19 MW, omits the fast-alpha electrons: ×√1.0296 accounts for +1.20 MW. The rest (0.02 MW) is the budget volume (2547.95 m³) against π a² 300 m (2547.3 m³). The optically thin cap does not bind.
- **The 3 T lifetimes converge irregularly** (a 208 then 11 τ₀ step). The first-order headline is 0.5% below the finest mesh; the two-mesh value would be 8% lower still.
- **Context lines, none in the budget:**
  - The edge-weighted f_g is T-291's hard-edge screen at a = 1.644 m (uniform guiding centres). Its cost grows as the field falls.
  - The Pastukhov electron mirror factor G(R_T)/G(5), which T-275's shape omits, would lengthen the electron time by ×1.049 at 4 T and ×1.115 at 3 T. It is not applied.

## 2. Margin after 40 MW (total room before it in brackets), φ = 1

Rows: 180 kV, R_p = 4.15 T / B0, synchrotron on at reflectivity 0.8. The electron cases are T-287's measured F and δ. "Drop at R" means the electron potential drop sits at R times the central field. The first value in each cell is helium at 45 keV; the second is helium over the plug at 390 keV.

| | Cohen (no correction) | Coincident | Drop at 1 | Drop at 0.3 | Drop at 0.05 |
|---|---|---|---|---|---|
| **5 T** | **+51.0** (91.0) / +13.2 | +42.4 (82.4) / +4.6 | +5.2 (45.2) / −32.6 | **−4.0** (36.0) / −41.8 | −3.0 (37.0) / −40.8 |
| **4 T** | **+189.4** (229.4) / +149.2 | +181.6 / +141.4 | +150.4 / +110.2 | **+142.5** (182.5) / +102.3 | +143.6 / +103.4 |
| **3 T** | **+318.9** (358.9) / +276.2 | +312.0 / +269.2 | +286.8 / +244.0 | **+280.3** (320.3) / +237.5 | +281.5 / +238.7 |
| 4 T, 4.5 m ⚑ | +264.4 / +224.2 | +257.4 / +217.2 | +231.7 / +191.5 | +225.1 / +184.9 | +226.2 / +186.0 |
| 4 T, dip −45 kV ⚑ | +252.5 / +212.3 | +245.4 / +205.2 | +218.9 / +178.7 | +212.2 / +171.9 | +213.3 / +173.1 |
| 3 T, 4.5 m ⚑ | +376.4 / +333.7 | +370.2 / +327.4 | +349.1 / +306.4 | +343.6 / +300.8 | +344.8 / +302.0 |
| 3 T, dip −45 kV ⚑ | +367.4 / +324.6 | +361.0 / +318.2 | +339.4 / +296.6 | +333.8 / +291.0 | +334.9 / +292.2 |

- ⚑ T-283's 5 T lever ratios (0.754 ± 0.012, 0.787 ± 0.015) and pumped energies are applied multiplicatively at 3 and 4 T. They were not run at these fields, and their holding cost is unpriced.
- **Electron correction** (MW, helium at 45 keV), coincident / drop at 1 / 0.3 / 0.05:
  - 5 T: −8.6 / −45.8 / −55.0 / −54.0;
  - 4 T: −7.8 / −39.0 / −46.9 / −45.8;
  - 3 T: −6.9 / −32.1 / −38.6 / −37.5.

  The correction shrinks with field because the end current j shrinks with the pump.
- **Pump ±2σ** moves each margin by about ±4.5 MW at 5 T, ±3.7 at 4 T and ±2.8 at 3 T. The lever rows move by ±6 to ±10.
- **Reflectivity 0.6 / 0.9** moves the 5 T margins by −34.6 / +24.4 MW, the 4 T ones by −19.8 / +14.0 and the 3 T ones by −9.6 / +6.9.
- **From T-283's +135.1 to the 5 T Cohen +51.0:**
  - the inputs updated here move it by −0.7 MW: three-mesh lifetimes, T-291's f_g of 0.7863 against T-276's 0.7873, and each mask's own fast fraction in the bremsstrahlung;
  - synchrotron then takes −83.4 MW.

## 3. Radial heat diffusivity that would consume the remaining margin

I use T-248's χ = P/(2π L n kT), with L_T = a and all of the after-40 margin going to ion heat conduction, at this point's density of 5×10¹⁹ m⁻³ (300 m, 30 keV).

T-248's 0.483 m²/s was at 2×10²⁰ m⁻³ with an 875 MW room. Scaling it by the room alone (0.483 × margin / 875) gives values 4× smaller than below. The JSON keeps that literal scaling as `chi_scaled_by_room_only`.

| Row (helium 45 keV) | Cohen | Drop at 0.3 | Classical | Gyro-Bohm |
|---|---:|---:|---:|---:|
| 5 T | 0.113 m²/s | 0 (negative margin) | 3.7×10⁻⁴ | 20.4 |
| 4 T | 0.418 | 0.315 | 5.7×10⁻⁴ | 31.9 |
| 3 T | 0.704 | 0.619 | 1.0×10⁻³ | 56.7 |
| 3 T, 4.5 m ⚑ | 0.831 | 0.759 | 1.0×10⁻³ | 56.7 |

The allowed χ is 300 to 800 times classical and 0.5–1.5% of gyro-Bohm (T-246's ρ²v/a, which carries no small coefficient). The lower field gains allowance faster than classical transport grows: ×6.2 against ×2.8 from 5 to 3 T in the Cohen case.

## Forecast scoring

| Forecast (Fable, before launch) | Measured | Score |
|---|---|---|
| Synchrotron 82 MW at 5 T (R_w 0.8) | 83.4 (82.2 without the fast-alpha electrons) | HIT |
| About 47 MW at 4 T, 23 MW at 3 T | 47.7, 23.3 | HIT |
| Pump 0.80 ± 0.04 at 4 T, 0.60 ± 0.05 at 3 T | 0.800, 0.600 exactly | HIT |
| Direct lifetime D at 3 T 2,400 to 3,100 τ₀ | 2329.7 (finest mesh 2341.1) | MISS (narrow, 3% below) |
| 3 T margin, φ 1, 45 keV, synchrotron, no electron correction: +240 to +330 MW | +318.9 | HIT |
| Separated correction takes 40 to 70 MW off at 3 T | 32.1 (drop at 1), 38.6 (0.3), 37.5 (0.05) | MISS (smaller: the lower pump lowers j) |
| 5 T with synchrotron and the separated correction: −30 to +20 MW | +5.2 / −4.0 / −3.0 | HIT |

## Limits

- **Mixed geometry.** The pump rate is the flat-cell part-E model at every field, with the plug test at the barrier field. The lifetimes and alpha masks use the 4.15 T peak.
- **Unpriced costs.** No end-cell equilibrium has been shown at any field. The 40 MW and the levers' holding costs are unpriced.
- **High β at 3 T.** 17.6% with the fast alphas, against the in-plasma field taken as B0, so the diamagnetic reduction is ignored. Neither the equilibrium nor the stability is checked.
- **Electron F is extrapolated** beyond T-287's x ≤ 7 grid for every separated case, and T-287 itself is preliminary: non-relativistic and on a fixed bath.
- **Not in the budget:** the edge exposure of the alpha orbits (context line in §1) and the radial loss of the fuel.

Data: [JSON](t290_budget.json) (1b15907f…; every row, electron case, φ, helium case, sensitivity and context line; all checks). Tests: [`tests/test_t290_budget.py`](../tests/test_t290_budget.py) (10). Runner: [`scripts/t290_field.py`](../scripts/t290_field.py). CPU 522 s in units; wall 8.8 min, plus a 20 s rescore to record the T-287 and T-291 input hashes.
