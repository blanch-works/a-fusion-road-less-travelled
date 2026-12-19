# T-280. Raised plug potential at the 300 m D-T point, with a fresh part E pump rate

**Verdict: MEASURED. Trust: PRELIMINARY; the pump rates here are superseded by [T-282](t282_pump.md)** (one sampling of the pump rate per voltage; finite-volume lifetimes cross-checked against eigenvalues, not against the GPU).

> **Pump rate corrected by T-282.** Resolved over 144 seed groups, p is 0.0743 / 0.0764 / 0.0763 s⁻¹ at 113 / 157.5 / 180 kV. The rise is +2.7% at both raised plugs, not +46% / +82%. The single populations used here were sampling noise (effective sample size about 50). With the resolved p, the measured energies, 70% deposition and φ = 1, the margin after 40 MW is −48 MW at 157.5 kV and +49 MW at 180 kV (T-282 §4). The lifetimes, exit energies and budget machinery below stand; the pump-driven margins and the "Answer" below do not.
Data: [`t280_reprice.json`](t280_reprice.json). Driver: [`scripts/t280_reprice.py`](../scripts/t280_reprice.py). Tests: [`tests/test_t280_reprice.py`](../tests/test_t280_reprice.py).

## Answer

Raising the plug potential does not restore a positive budget at 70% deposition with φ = 1. The pump rate is the reason: it rises by 46% at 157.5 kV and by 82% at 180 kV over 113 kV, not by the 2–9% forecast.

The longer direct lifetime is bought back almost one for one by the larger pump drain. With the fresh pump at R_p = 0.3, nominal drain, φ = 1 and 70% deposition, the margin after 40 MW is:

| Plug potential | Margin after 40 MW |
|---|---|
| 157.5 kV | −99 MW |
| 180 kV | −99 MW |

The nominal case closes only above 86.5% deposition (zero margin at 0.865 at both voltages). That is below the axial prompt ceiling of 89.44%, where the margin is +18 MW. The upper drain does not close at any deposition (zero at 1.08 and 1.11).

The old-pump repricing, Astra's hand numbers, is reproduced to 2 MW. That pricing does not survive the fresh drain.

## Method

**Case.** The case is T-249's eligible row: 5×10¹⁹ m⁻³, 30 keV, 300 m, L_b = 6 m, 10 ms pump time, Φ_b = −30 kV, B_b = 3 T, single worker, seeds E_SEED + 100·species. Only `phi_p` changes. `iterate_E` and `case_rows_E` are imported unchanged.

**Pump energy.** The mean entry energy of pumped and plug-lost ions comes from a same-seed replica of the converged population (the calls of `sim_pop_E`). With RF off an ion's energy is conserved, so its entry energy is its energy when pumped. The replica reproduces the converged P_pumped exactly for all six populations.

**Direct lifetimes.** These are T-277/T-278 finite volumes on the separated surface μ² ≥ 1 − 1/R_T, u²(R_p μ² − R_p + 1) ≥ x with R_T = 5. The first-order extrapolation is 2τ_fine − τ_mid.

**Exit energy.** Flux-weighted u_face² over live-to-dead faces of the lowest eigenvector of the same operator. The face flux is f·(ψ/v) and is positive on every face. Outflow equals λ × population to 1.7×10⁻⁹. The eigen-lifetime agrees with the window lifetime on the same mesh to 0.03%.

**Budget.** Astra §7 recipe with the T-275 terms: ash charge 2a, ash heat 1.5 a T, burn debit 3.79 a T (1 − 0.2 f) and local electrons 1.5 T.

- x enters both the lifetime (multiplier τ/Cohen(5, 113/30) on T-249's seconds) and the ion loss energy.
- x_e is re-solved from shape(x_e)·j = shape(x_e0)·d₀.
- Pumped ions carry 1.5 T.
- With x = 113/30 and ε = 1 + x the budget reproduces `t275_closure.closure` to 0.0 MW.

## 1. Regression anchor (113 kV)

The 113 kV rerun reproduces `findings/t249_density.json` (n = 5×10¹⁹) exactly. The largest relative difference over every raw field is 0.0, with timing keys excluded.

## 2. Pump table (part E, L_C = 300 m)

The entry frequency does not depend on the plug: ν_entry = 637.76 s⁻¹ (D) and 521.15 s⁻¹ (T) at all three voltages. All three rows converged (2, 3 and 3 iterations) and are eligible (trapped/passing ≤ 1). Population closure is 3×10⁻¹⁵ and the RF-off energy drift is 0.

| kV | x | f_b | f_pass | f_trapped | trapped/passing | p nominal (s⁻¹) | p upper (s⁻¹) | rise over 113 kV |
|---|---|---|---|---|---|---|---|---|
| 113 | 3.767 | 0.02467 | 0.02050 | 0.00417 | 0.204 | 0.05561 | 0.07118 | — |
| 157.5 | 5.25 | 0.02711 | 0.02102 | 0.00608 | 0.289 | 0.08112 | 0.10684 | +46% / +50% |
| 180 | 6 | 0.02873 | 0.02111 | 0.00761 | 0.360 | 0.10147 | 0.13110 | +82% / +84% |

| kV | species | P_pumped (± 1σ) | P_lost_plug | P_returned | P_trapped | f_pass | f_trapped | pumped W/T | plug-lost W/T |
|---|---|---|---|---|---|---|---|---|---|
| 113 | D | 8.18e-5 ± 1.2e-5 | 0.0985 | 0.9014 | 0.0029 | 0.0205 | 0.00391 | 1.16 ± 0.12 | 5.14 ± 0.06 |
| 113 | T | 1.133e-4 ± 1.5e-5 | 0.0906 | 0.9092 | 0.0028 | 0.0205 | 0.00443 | 1.19 ± 0.09 | 5.17 ± 0.07 |
| 157.5 | D | 1.205e-4 ± 2.0e-5 | 0.0299 | 0.9700 | 0.0029 | 0.0210 | 0.00577 | 1.09 ± 0.13 | 6.51 ± 0.07 |
| 157.5 | T | 1.638e-4 ± 2.5e-5 | 0.0285 | 0.9713 | 0.0031 | 0.0210 | 0.00640 | 0.92 ± 0.11 | 6.52 ± 0.08 |
| 180 | D | 1.707e-4 ± 2.4e-5 | 0.0137 | 0.9861 | 0.0033 | 0.0211 | 0.00816 | 0.94 ± 0.10 | 7.40 ± 0.09 |
| 180 | T | 1.806e-4 ± 2.7e-5 | 0.0125 | 0.9873 | 0.0032 | 0.0211 | 0.00706 | 0.96 ± 0.12 | 7.49 ± 0.09 |

**Mechanism.** The higher plug sends back ions that would have left over it. Plug loss per entry falls from about 9.5% to 2.9% and then 1.3%. Returned ions make more barrier passes, so the trapped population grows (f_trapped rises 46%, then 82%). The self-consistent barrier density f_b rises with it, and a denser barrier scatters more entering ions into the pump. P_pumped per entry rises 45–47% at 157.5 kV and 59–109% at 180 kV.

**Sampling.** Errors on the rates are single-population stratified errors. The populations at different voltages share seeds, but their paired difference was not estimated. With independent errors, the rise is about 1.7σ at 157.5 kV and about 2.7σ at 180 kV, so the 157.5 kV rise is not resolved on its own. The trend across three voltages is monotone in every species.

**Pumped-ion energy.** Pumped ions enter with about 1.0 T on average: 0.92–1.19 T, with the rate-weighted mean 1.00 at 157.5 kV and 0.95 at 180 kV. The recipe assumes 1.5 T. Using the measured value would add +25 MW (157.5) and +34 MW (180) to the nominal margins, and +33 and +45 MW to the upper ones. This is a sensitivity only and is not in the budget table below.

## 3. Direct lifetimes (τ₀) and exit energies (units of T)

| point | D | T | how |
|---|---|---|---|
| x = 113/30, R_p = 0.3 | 97.98 | 83.43 | T-277 three meshes |
| x = 5.25, R_p = 0.3 | 506.72 | 403.64 | T-278 three meshes |
| x = 6, R_p = 0.3 | 1144.14 | 892.32 | three meshes, 448 × 640 added here: 1246.2 / 1205.0 / 1174.5 (D), 976.2 / 941.5 / 916.9 (T) |
| x = 5.25, R_p = 0.83 | 716.17 | 571.20 | two meshes, horizon 32, late ratio within 2×10⁻⁴ |
| x = 6, R_p = 0.83 | 1653.98 | 1297.96 | two meshes, horizon 32, late ratio within 2×10⁻⁴ |

At x = 6 the observed order is 0.44 (D) and 0.49 (T). The three meshes are not in the asymptotic range, so Richardson extrapolation is not valid there. The two-mesh value from T-278 (1163.7 / 906.9) is 1.7% above the three-mesh value, and the first-order value may still be a few per cent high. The R_p = 0.83 values are two-mesh values and carry the T-278 map uncertainty: two-mesh lies 0.3–2.5% above three-mesh.

**Exit energy.** Columns give the finest mesh used, mean ε and ε − x, as D / T. The radial share is the fraction of the outflow through speed faces; the rest goes through pitch faces.

| point | mesh | mean ε, D / T | ε − x, D / T | radial share, D / T |
|---|---|---|---|---|
| R_p = 0.3, x = 113/30 | 448 | 4.154 / 4.137 | 0.388 / 0.371 | 0.54 / 0.58 |
| R_p = 0.3, x = 5.25 | 448 | 5.671 / 5.647 | 0.421 / 0.397 | 0.56 / 0.61 |
| R_p = 0.3, x = 6 | 448 | 6.437 / 6.412 | 0.437 / 0.412 | 0.57 / 0.63 |
| R_p = 0.83, x = 5.25 | 224 | 5.916 / 5.901 | 0.666 / 0.651 | 0.50 / 0.56 |
| R_p = 0.83, x = 6 | 224 | 6.694 / 6.678 | 0.694 / 0.678 | 0.50 / 0.57 |

**Sphere check** (R_T = 1, R_p = 0). The exit energy returns x within the mesh step:

| x | 224-mesh ε − x | 448-mesh ε − x |
|---|---|---|
| 113/30 | +0.005 | +0.005 |
| 5.25 | +0.036 | −0.015 |

The bound √x·du is 0.022–0.026 at the 448 mesh and 0.043–0.051 at the 224 mesh. The loss face snaps to the cell grid, so the error is not monotone in the mesh.

The measured exit energy lies below the 1 + x convention by 0.31–0.63 T. Directly escaping ions are close to the lowest point of the loss surface, and the convention overstates their energy.

## 4. Budget (MW after 40 MW; available power before the 40 MW is the margin + 40)

All rows use φ ∈ {0, 1}, pumped ions at 1.5 T, and ash and burn terms as in T-275. Margins are given as ε = 1 + x / ε measured at depositions 70%, 80%, 89.44% and 100%. f₀ is the zero-margin deposition with ε = 1 + x (measured in brackets). dM/dp is in MW per 0.001 s⁻¹ at 70% deposition.

| kV | variant | drain | φ | 70% | 80% | 89.44% | 100% | f₀ | dM/dp |
|---|---|---|---|---|---|---|---|---|---|
| 113 | fresh = T-249 pump, R_p 0.3 | nominal | 0 | −578 / −531 | −518 / −471 | −461 / −414 | −397 / −351 | 1.66 (1.58) | −4.8 |
| 113 | | nominal | 1 | −627 / −580 | −567 / −520 | −510 / −463 | −446 / −400 | 1.74 (1.67) | −4.8 |
| 113 | | upper | 0 | −652 / −605 | −592 / −545 | −535 / −489 | −472 / −425 | 1.79 (1.71) | −4.8 |
| 113 | | upper | 1 | −700 / −654 | −640 / −594 | −584 / −537 | −520 / −473 | 1.87 (1.79) | −4.7 |
| 157.5 | (a) old pump, R_p 0.3 | nominal | 0 | +85 / +94 | +145 / +154 | +202 / +211 | +265 / +274 | 0.559 (0.544) | −5.2 |
| 157.5 | (a) | nominal | 1 | **+29 / +38** | +90 / +98 | +146 / +155 | +210 / +219 | 0.651 (0.636) | −5.1 |
| 157.5 | (a) | upper | 0 | +5 / +13 | +65 / +73 | +121 / +130 | +185 / +194 | 0.693 (0.678) | −5.1 |
| 157.5 | (a) | upper | 1 | **−50 / −41** | +11 / +19 | +67 / +76 | +131 / +140 | 0.782 (0.768) | −5.0 |
| 157.5 | (b) fresh pump, R_p 0.3 | nominal | 0 | −46 / −37 | +14 / +23 | +71 / +80 | +134 / +143 | 0.777 (0.762) | −5.1 |
| 157.5 | (b) | nominal | 1 | **−99 / −90** | −39 / −30 | +18 / +26 | +81 / +90 | 0.865 (0.851) | −5.0 |
| 157.5 | (b) | upper | 0 | −175 / −166 | −115 / −106 | −58 / −49 | +5 / +14 | 0.991 (0.976) | −5.0 |
| 157.5 | (b) | upper | 1 | **−226 / −217** | −166 / −157 | −110 / −101 | −46 / −37 | 1.077 (1.062) | −4.9 |
| 157.5 | (c) fresh pump, R_p 0.83 lifetimes (mixed) | nominal | 0 | +11 / +15 | +71 / +75 | +128 / +132 | +192 / +195 | 0.681 (0.675) | −5.1 |
| 157.5 | (c) | nominal | 1 | −42 / −39 | +18 / +21 | +74 / +78 | +138 / +141 | 0.771 (0.765) | −5.0 |
| 157.5 | (c) | upper | 0 | −118 / −115 | −58 / −55 | −2 / +2 | +62 / +66 | 0.897 (0.891) | −5.0 |
| 157.5 | (c) | upper | 1 | −170 / −167 | −110 / −106 | −53 / −50 | +10 / +14 | 0.983 (0.977) | −4.9 |
| 180 | (a) old pump, R_p 0.3 | nominal | 0 | +190 / +194 | +251 / +254 | +307 / +311 | +371 / +374 | 0.383 (0.376) | −5.3 |
| 180 | (a) | nominal | 1 | **+134 / +137** | +194 / +198 | +250 / +254 | +314 / +318 | 0.478 (0.471) | −5.2 |
| 180 | (a) | upper | 0 | +109 / +113 | +169 / +173 | +225 / +229 | +289 / +293 | 0.519 (0.513) | −5.2 |
| 180 | (a) | upper | 1 | **+54 / +57** | +114 / +117 | +170 / +174 | +234 / +238 | 0.611 (0.605) | −5.1 |
| 180 | (b) fresh pump, R_p 0.3 | nominal | 0 | −46 / −42 | +14 / +18 | +71 / +75 | +134 / +138 | 0.777 (0.770) | −5.0 |
| 180 | (b) | nominal | 1 | **−99 / −95** | −39 / −35 | +18 / +22 | +81 / +85 | 0.865 (0.858) | −5.0 |
| 180 | (b) | upper | 0 | −193 / −189 | −133 / −129 | −77 / −73 | −13 / −9 | 1.022 (1.015) | −4.9 |
| 180 | (b) | upper | 1 | **−244 / −240** | −184 / −180 | −127 / −124 | −64 / −60 | 1.106 (1.100) | −4.9 |
| 180 | (c) fresh pump, R_p 0.83 lifetimes (mixed) | nominal | 0 | −17 / −16 | +43 / +44 | +99 / +101 | +163 / +164 | 0.729 (0.727) | −5.1 |
| 180 | (c) | nominal | 1 | −70 / −69 | −10 / −9 | +46 / +48 | +110 / +111 | 0.817 (0.815) | −5.0 |
| 180 | (c) | upper | 0 | −165 / −164 | −105 / −104 | −48 / −47 | +15 / +17 | 0.975 (0.972) | −4.9 |
| 180 | (c) | upper | 1 | −216 / −215 | −156 / −155 | −99 / −98 | −36 / −34 | 1.060 (1.057) | −4.9 |

Multipliers over Cohen(5, 113/30):

| point | D | T |
|---|---|---|
| R_p = 0.3, x = 5.25 | 1.293 | 1.115 |
| R_p = 0.3, x = 6 | 2.919 | 2.465 |
| R_p = 0.83, x = 5.25 | 1.827 | 1.578 |
| R_p = 0.83, x = 6 | 4.219 | 3.586 |

Direct rates d (s⁻¹):

| case | d |
|---|---|
| 113 kV | 0.1227 |
| 157.5 kV | 0.0245 (0.0173 at R_p 0.83) |
| 180 kV | 0.0110 (0.0076 at R_p 0.83) |

The re-solved electron barrier x_e lies between 6.0 and 7.0.

**Reading.**

- **Direct loss is no longer the limit at 157.5 kV.** Above 157.5 kV the direct rate d is below a third of the pump rate p. The budget then follows p: dM/dp is about −5 MW per 0.001 s⁻¹. The extra pump at 180 kV (+0.020 s⁻¹ nominal) costs about 100 MW. The direct gain from 157.5 to 180 kV is also about 100 MW. The two cancel, which is why variant (b) gives about the same margins at both voltages; the −46 MW nominal φ = 0 rows agree to 0.02 MW by coincidence.
- **R_p = 0.83 is worth +52 to +57 MW at 157.5 kV and +26 to +29 MW at 180 kV**, at fixed pump. This is a mixed-geometry sensitivity: the pump rate was not recomputed at R_p = 0.83.
- **The measured exit energy is worth +9 MW at 157.5 kV and +4 MW at 180 kV (R_p = 0.3), and +47 MW at 113 kV.** It is small at high x because the direct rate is small there.

## Forecast scoring (lab record T-280)

| forecast item | result | score |
|---|---|---|
| Pump rise 2–8% at 157.5 kV and 3–9% at 180 kV | +46% / +50% and +82% / +84% (nominal / upper) | MISS |
| Fresh pump, 70%, φ = 1: 157.5 kV nominal +5 to +35 MW | −99 (ε measured −90) | MISS |
| 157.5 kV upper −75 to −40 MW | −226 (−217) | MISS |
| 180 kV nominal +100 to +140 MW | −99 (−95) | MISS |
| 180 kV upper +20 to +60 MW | −244 (−240) | MISS |
| Exit energy between x + 0.4 and x + 1.0 | x + 0.397 to x + 0.694 at 157.5 and 180 kV; the lowest (T, 157.5 kV, R_p 0.3) is 0.003 under the edge; the 113 kV anchor is x + 0.37 / x + 0.39 | HIT (marginal) |
| R_p = 0.83 adds 40 to 70 MW at 157.5 kV | +52 to +57 MW | HIT |
| Astra desk, old pump: +29 / −50 at 157.5 kV and +135 / +55 at 180 kV | variant (a): +29.4 / −49.5 and +133.5 / +53.5 | HIT (arithmetic), but the premise of an unchanged pump fails |

## Odd and open

- The pump-rate rise is the decision-relevant number, and it rests on single populations per voltage. A paired error estimate would settle whether +46% at 157.5 kV is resolved; it is about 1.7σ with independent errors. More populations or seeds at 157.5 kV would do it.
- The pump rate was computed only for R_p = 0.3. Variant (c) mixes geometries.
- The measured pumped-ion energy (about 1.0 T) is below the 1.5 T in the recipe. This is worth +25 to +45 MW and is not applied.
- The x = 6 lifetimes are not in the asymptotic range (order 0.44 to 0.49).
- Run time: 185 s on the CPU slot.
  - Part E: 7.6, 10.2 and 17.1 s.
  - Third mesh at x = 6: 54 and 41 s.
  - R_p = 0.83: about 5 s per unit.
  - Eigenvectors: 0.2–4.6 s.
