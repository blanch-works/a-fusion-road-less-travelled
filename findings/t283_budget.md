# T-283 · Pump levers and the consolidated budget of the repaired 300 m point

**MEASURED (levers, x = 7 lifetimes) · PRELIMINARY (budget: no end-cell equilibrium, support cost unpriced).** In this intermediate budget before central synchrotron and kinetic electron loss ([T-290](t290_budget.md)), the 180 kV point keeps **+135 MW at R_p = 0.83 and +108 MW at R_p = 0.3** after the 40 MW set aside. Both figures take φ = 1 (all ash electrons at the ends) and helium leaving at 45 keV. If thermal helium leaves over the plug at 390 keV, they fall to +97 and +71 MW. 157.5 kV is positive only at R_p = 0.83 or with helium at 45 keV. 210 kV adds 33–49 MW over 180 kV.

The pump rate scales with barrier length: ×0.754 at 4.5 m and ×0.510 at 3 m. It falls with dip depth: ×0.787 at −45 kV and ×0.612 at −60 kV. The two levers multiply: 4.5 m with −45 kV gives ×0.591. A 210 kV plug changes the pump rate by ×1.024 ± 0.018. In this budget each lever is free: the cost of holding a shorter barrier or a deeper dip is not priced. Neither is the 40 MW, which has no evidence behind it (T-281).

## Model and inputs

- **Levers:** [`scripts/t283_levers.py`](../scripts/t283_levers.py) uses the T-282 sampler and estimator, with the barrier length L_b and the dip φ_b as parameters.
  - Nothing in the sampler is hard-wired. The dip enters only through `case.phi_b`, which covers the strip widths, ν_⊥, pitch angle, θ_edge, the plug and barrier tests, the entry kinetic energy W − qφ_b, t_pass_mean and f_pass_E. The length enters only through l = L_b − 8 m and the L_b argument of t_pass_mean and f_pass_E. **No file was changed**; the wrappers pass both values.
  - The base chunk (180 kV, f180, groups 0–23) reproduces T-282's cached unit **bit for bit**.
  - Run settings: 180 kV plug, 10 ms pump time, everything else as T-249.
  - Each lever runs 48 seed groups, paired with T-282's groups 0–47, at T-282's two 180 kV densities (0.028725 and 0.024667). The pooled fixed point uses T-282's method.
  - Errors: the ratio to the base has a delete-one-group jackknife over the paired groups; frozen-density ratios use the Astra desk batch estimator.
  - Stage 2 was declared before launch: if a lever's fixed point fell outside [0.9 f113, 1.1 f180], the lever was rerun at its fixed point. Only dip −60 kV triggered it, rerunning at 0.0213936.
- **Lifetimes:** direct lifetimes at x = 7, R_t = 5 use the T-277 operator on the T-278 meshes.
  - R_p = 0.3: three meshes, first-order extrapolation.
  - R_p = 0.83: two meshes.
  - Exit energy: the flux-weighted u² over the live-to-dead faces of the lowest eigenpair (T-280 method) at the finest mesh used.
  - In this model the direct loss does not depend on the dip or the barrier length.
- **Budget:** [`scripts/t283_budget.py`](../scripts/t283_budget.py) uses the T-275 closure with the electron barrier x_e re-solved. Each switch turns one old assumption into a measured input:

| Switch | Off (T-275) | On (measured) |
|---|---|---|
| (ii) direct loss | τ = T-249 τ × chair pair 0.79 / 0.76; ion loss energy 1 + 113/30 | τ = T-249 τ × lifetime / Cohen (R_t 5, x 113/30), from T-280 (x 5.25, 6) or T-283 (x 7); flux-weighted exit energy |
| (i) pump rate | T-249 nominal | T-282 (157.5, 180 kV); T-282's 180 kV × T-283 paired ratio (210 kV, levers); ±2σ shown |
| (iv) pumped-ion energy | 1.5 T | measured rate-weighted mean W/T of pumped ions |
| (iii) alpha and helium ledger | 70% deposition credit, burn debit a·pair(1 − 0.2 dep), ash heat 1.5 aT | form 2 of [the spec](../notes/t276_alpha_spec.md) §5: D[3520 f_g − E_pair + 49.75 f_g − P_H E_out], D = 0.17045 MW per keV per birth; f_g and P_H from the matching T-276 mask (χ = 10.5 at 157.5 kV, χ = 12 at 180 kV and, for want of a χ = 14 mask, at 210 kV); E_out = 45 keV or (1 + 2x)T = 345 / 390 / 450 keV |
| (vi) fast-alpha bremsstrahlung | none | T-249 form at n_e(1 + 2r), Z_eff = (1 + 4r)/(1 + 2r), r = 0.014712: ×1.0866 on 21.92 MW, **+1.90 MW** |
| (v) ash charge | φ = 0 (all local, 1.5 T) and φ = 1 (all over the end barrier) | both shown |

- **Regressions, all in the JSON:**
  - With every switch off, the budget reproduces T-275's frozen closure to 8×10⁻¹⁴ MW.
  - With (ii) and (i) on, it reproduces all 48 rows of T-282's 70% table to 2×10⁻¹³ MW.
  - (iii) alone, on T-275's inputs with T-276's separated mask, reproduces T-276's mono 3520 rows to 6×10⁻¹⁴ MW, including the review's P_base −437.094 MW and its +14.67 / −5.98 MW.
  - The base bremsstrahlung equals T-249's exactly.

## 1. Pump levers (180 kV, 10 ms, 48 paired groups)

| Point | p (s⁻¹), own 48 groups | Ratio to base | Frozen ratio at f180 / f113 | p on T-282 base | Trapped/passing | f_b (n₀) | f_pass (n₀) | Pumped W/T |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| base 6 m, −30 kV | 0.0756 ± 0.0010 | 1 | 1 / 1 | 0.0763 ± 0.0005 | 0.269 ± 0.003 | 0.02679 | 0.02111 | 1.121 ± 0.012 |
| 4.5 m | 0.0570 ± 0.0007 | **0.754 ± 0.012** | 0.763 / 0.742 (± 0.014) | 0.0576 ± 0.0010 | 0.270 | 0.02682 | 0.02111 | 1.119 ± 0.013 |
| 3 m | 0.0386 ± 0.0005 | **0.510 ± 0.008** | 0.509 / 0.510 (± 0.010) | 0.0390 ± 0.0007 | 0.274 | 0.02690 | 0.02111 | 1.109 ± 0.016 |
| dip −45 kV | 0.0595 ± 0.0011 | **0.787 ± 0.015** | 0.844 / 0.838 (± 0.015) | 0.0601 ± 0.0012 | 0.234 | 0.02359 | 0.01912 | 1.177 ± 0.012 |
| dip −60 kV | 0.0463 ± 0.0008 | **0.612 ± 0.012** | 0.713 / 0.725 (± 0.015) | 0.0467 ± 0.0010 | 0.197 | 0.02112 | 0.01764 | 1.245 ± 0.014 |
| 4.5 m, −45 kV | 0.0447 ± 0.0012 | **0.591 ± 0.019** | 0.636 / 0.630 (± 0.015) | 0.0451 ± 0.0015 | 0.234 | 0.02359 | 0.01912 | 1.163 ± 0.015 |
| 210 kV (x = 7) | 0.0774 ± 0.0009 | **1.024 ± 0.018** | 1.027 / 1.010 (± 0.021) | 0.0781 ± 0.0014 | 0.274 | 0.02697 | 0.02117 | 1.099 ± 0.013 |

The largest relative SE on a ratio is 3.2%, against the 4% target. The 48-group base is 0.9% below T-282's 144-group value, within 1σ (0.8σ of the subset difference). The budget uses each ratio times T-282's 144-group p.

**Length.**
- Shorter barriers leave f_pass and the trapped-to-passing ratio unchanged, within 2%.
- The pumped probability per entry and the pass time both scale with L_b, so p ∝ L_b almost exactly (0.754 at 4.5/6 = 0.75; 0.510 at 3/6 = 0.5).

**Dip.**
- A deeper dip speeds the passing ions, which lowers f_pass. It also lowers the trapped fraction, so f_b falls by 12% at −45 kV and 21% at −60 kV.
- At fixed density the pump rate still falls by 16% at −45 kV and 28% at −60 kV. The self-consistent fall in scatterers adds the rest.
- The ions that are pumped are more energetic: W/T 1.18 at −45 kV and 1.24 at −60 kV, against 1.12 at base.

**Combination.** 0.754 × 0.787 = 0.593 against the measured 0.591 ± 0.019, so the two levers multiply.

**210 kV.** The pump rises 2.4 ± 1.8%, the same small plug effect as T-282 found from 113 to 180 kV.

The fixed points lie 1–7% below the nearest run density. Most fall inside the bracket of the two run densities and are interpolated. Three are extrapolated a short way under the power law: dip −45 kV and 4.5 m with −45 kV lie 4.4% below f113 (inside the declared 10% band, so no stage 2), and dip −60 kV lies 1.3% below its stage 2 density.

## 2. Direct lifetimes at x = 7 (τ₀; CPU this test, GPU T-286)

| | Meshes (112, 224, 448) | CPU headline | GPU (T-286) | GPU − CPU | Exit energy (T) | Eigen lifetime, finest mesh |
|---|---|---:|---:|---:|---:|---:|
| R_p 0.3, D | 3736.8, 3546.0, 3461.5 | **3377.0** (3 meshes, order 1.18) | 3407 ± 16 | +0.9% | 7.460 | 3461.5 |
| R_p 0.3, T | 2873.3, 2718.5, 2651.5 | **2584.5** (order 1.21) | 2612 ± 12 | +1.0% | 7.433 | 2651.5 |
| R_p 0.83, D | 5425.3, 5278.2 | **5131.1** (2 meshes) | 5086 ± 24 | −0.9% | 7.738 | 5278.3 |
| R_p 0.83, T | 4217.8, 4088.9 | **3960.1** (2 meshes) | 3911 ± 21 | −1.2% | 7.722 | 4088.9 |

- The run reached the 64 τ₀ horizon, and the late-window ratio is 1.000 throughout.
- Richardson extrapolation with the observed order gives 3394 / 2600, the same as the GPU to 0.4%.
- The exit energy is x + 0.46 at R_p 0.3 and x + 0.74 at 0.83, the same offsets as at x = 6.
- Outflow equals λ times the population to 5×10⁻⁹.
- Against x = 6, the lifetime grows by ×2.95 (D) and ×2.90 (T) at R_p 0.3, and by ×3.10 and ×3.05 at 0.83.
- Taking the GPU values instead of the CPU ones changes the 210 kV margins by less than 1 MW.

## 3. Consolidated budget (MW)

T-284 rejects every end-cell population with the plug at 0.3 or 0.39 of the central field and leaves survivors only at 0.83. **The R_p = 0.83 rows are therefore the headline and the 0.3 rows the comparison.**

**The 0.83 rows are mixed geometry.** Their pump rate comes from the part-E run, whose barrier cell has a flat field at the plug. This is a small risk: in T-282, 98% of the pump weight (97.6–97.9% per species at 157.5 and 180 kV) comes from ions entering below W/T = 113/30. Those ions are reflected well below the plug peak, so they do not sample the field there.

"Room" is the total before any support cost, that is, before the 40 MW. The pump interval is the after-40 margin at p ± 2σ.

| Row | φ | Helium out | Room before 40 | After 40 | Pump ±2σ |
|---|---|---|---:|---:|---|
| **180 kV, R_p 0.83** | 1 | 45 keV | 175.1 | **+135.1** | 130.6 to 139.6 |
| | 1 | 390 keV | 137.3 | +97.3 | 92.8 to 101.8 |
| | 0 | 45 keV | 230.1 | +190.1 | 185.6 to 194.7 |
| | 0 | 390 keV | 192.3 | +152.3 | 147.8 to 156.9 |
| **157.5 kV, R_p 0.83** | 1 | 45 keV | 102.4 | **+62.4** | 55.5 to 69.3 |
| | 1 | 345 keV | 70.3 | +30.3 | 23.5 to 37.2 |
| | 0 | 45 keV | 156.6 | +116.6 | 109.6 to 123.6 |
| | 0 | 345 keV | 124.5 | +84.5 | 77.5 to 91.5 |
| **210 kV, R_p 0.83** | 1 | 45 keV | 207.9 | **+167.9** | 154.2 to 181.7 |
| | 1 | 450 keV | 163.5 | +123.5 | 109.8 to 137.3 |
| | 0 | 45 keV | 263.3 | +223.3 | 209.3 to 237.4 |
| | 0 | 450 keV | 218.9 | +178.9 | 164.9 to 193.0 |
| 180 kV, R_p 0.3 | 1 | 45 keV | 148.0 | **+108.0** | 103.6 to 112.5 |
| | 1 | 390 keV | 110.9 | +70.9 | 66.4 to 75.4 |
| | 0 | 45 keV | 202.8 | +162.8 | 158.2 to 167.4 |
| | 0 | 390 keV | 165.6 | +125.6 | 121.1 to 130.2 |
| 157.5 kV, R_p 0.3 | 1 | 45 keV | 50.1 | +10.1 | 3.3 to 17.0 |
| | 1 | 345 keV | 18.6 | **−21.4** | −28.2 to −14.5 |
| | 0 | 45 keV | 103.7 | +63.7 | 56.8 to 70.7 |
| | 0 | 345 keV | 72.2 | +32.2 | 25.3 to 39.2 |
| 210 kV, R_p 0.3 | 1 | 45 keV | 196.4 | +156.4 | 142.7 to 170.1 |
| | 1 | 450 keV | 152.8 | +112.8 | 99.1 to 126.5 |
| | 0 | 45 keV | 251.6 | +211.6 | 197.7 to 225.7 |
| | 0 | 450 keV | 208.0 | +168.0 | 154.1 to 182.1 |

**Levers (180 kV, R_p 0.3, φ = 1):**

| Lever | After 40, helium 45 keV (pump ±2σ) | After 40, helium 390 keV | Gain over base |
|---|---:|---:|---:|
| base 6 m, −30 kV | +108.0 (103.6 to 112.5) | +70.9 | 0 |
| 4.5 m | +199.7 (190.3 to 209.2) | +162.6 | +91.7 |
| 3 m | +293.0 (286.4 to 299.6) | +255.8 | +185.0 |
| dip −45 kV | +185.2 (173.3 to 197.0) | +148.0 | +77.2 |
| dip −60 kV | +250.0 (240.3 to 259.6) | +212.8 | +142.0 |
| 4.5 m, −45 kV | +260.5 (245.7 to 275.3) | +223.3 | +152.5 |

At φ = 0, every lever row is 55–59 MW higher (JSON).

**Waterfall, φ = 1, helium 45 keV.** Each step is taken in the order shown; the first number is the frozen T-275 value: chair pair 0.79 / 0.76, T-249 nominal pump, 70% deposition. That value is −43.8 MW at φ = 1 for every row, and +10.4 MW at φ = 0.

| Row | T-275 | (ii) lifetimes, exit energy | (i) pump | (iv) pumped energy | (iii) alpha ledger (45 / plug) | (vi) brems | Consolidated |
|---|---:|---:|---:|---:|---:|---:|---:|
| 157.5, R_p 0.83 | −43.8 | +134.7 | −105.7 | +18.6 | +60.6 / +28.5 | −1.9 | +62.4 |
| 180, R_p 0.83 | −43.8 | +208.0 | −106.6 | +17.9 | +61.5 / +23.7 | −1.9 | +135.1 |
| 210, R_p 0.83 | −43.8 | +249.4 | −116.4 | +19.2 | +61.5 / +17.1 | −1.9 | +167.9 |
| 157.5, R_p 0.3 | −43.8 | +82.2 | −104.9 | +18.6 | +60.1 / +28.6 | −1.9 | +10.1 |
| 180, R_p 0.3 | −43.8 | +181.2 | −106.2 | +17.9 | +60.8 / +23.7 | −1.9 | +108.0 |
| 210, R_p 0.3 | −43.8 | +238.3 | −116.3 | +19.2 | +60.8 / +17.2 | −1.9 | +156.4 |

- The pump correction (i) costs 105–116 MW everywhere. The higher plug's gain comes entirely from the direct loss (ii).
- The alpha ledger (iii) is worth +61 MW with helium at 45 keV. With helium out over the plug it is worth only +17–29 MW: the plug exit costs 32 MW at 157.5 kV, 37 MW at 180 kV and 44 MW at 210 kV.
- The ash-charge route moves every row by 54–55 MW (φ 1 → 0).
- The pumped-ion energy is worth 18–19 MW, because the measured 1.10–1.12 T replaces 1.5 T.

## Forecast scoring

| Forecast (before launch) | Measured | Score |
|---|---|---|
| Fable: 4.5 m 0.75 ± 0.05 | 0.754 ± 0.012 | HIT |
| Fable: 3 m 0.55 ± 0.07 | 0.510 ± 0.008 | HIT |
| Fable: dip −45 kV 0.78 ± 0.06 | 0.787 ± 0.015 | HIT |
| Fable: dip −60 kV 0.66 ± 0.07 | 0.612 ± 0.012 | HIT |
| Fable: 210 kV 1.00 to 1.02 | 1.024 ± 0.018 | MISS (narrow: the centre is 0.004 above the range, inside 0.3σ) |
| Fable: x = 7, R_p 0.3, D 3,100 to 3,800 τ₀ | 3377 (GPU 3407) | HIT |
| Fable: x = 7, R_p 0.3, T 2,400 to 2,900 τ₀ | 2585 (GPU 2612) | HIT |
| Fable: 180 → 210 kV adds 45 to 65 MW | +48.4 (R_p 0.3, φ 1, 45 keV); +48.8 at φ 0; +41.9 with helium over the plug; +32.8 at R_p 0.83 | HIT on the stated case (R_p 0.3); below the range at R_p 0.83 |
| Fable: consolidated 180 kV, R_p 0.3, φ 1, 45 keV, after 40: +95 to +120 MW | +108.0 (pump ±2σ 103.6 to 112.5) | HIT |
| Astra: 4.5 m saves about 95 MW | +91.7 | HIT |
| Astra: 3 m saves about 190 MW | +185.0 | HIT |
| Astra: p ∝ length | 0.754 / 0.510 against 0.75 / 0.50 | HIT |
| Astra: dip −45 kV saves 20 to 23% of the pump | 21.3 ± 1.5% | HIT |
| Astra: dip −60 kV saves about one third | 38.8 ± 1.2% | MISS (saves more: 4.6σ above 33%) |

## Limits and open items

- **The levers are free here.**
  - A shorter barrier cell or a deeper dip has a holding cost: pumping, ECRH and sloshing beam in a self-consistent end cell. That cost is not in this budget, which carries only the unevidenced 40 MW (T-281).
  - Whether a 3 m cell can keep the barrier shape and the part-E pump physics is unchecked.
- **210 kV uses the χ = 12 alpha masks.** A χ = 14 plug would retain slightly more (T-276 gains 0.15 points of f_g and 1.6 points of P_H from χ 10.5 to 12), so its 45 keV row is if anything conservative. Its plug-exit row carries 450 keV per thermal helium.
- **The fast-alpha bremsstrahlung** uses the separated mask's n_fast/n for every row. Holding n_e fixed instead, and the radial edge exposure (T-276 review §4), are not included.
- **Part E has no end-cell equilibrium**, so the pump rate is VERIFIED for the model as written and PRELIMINARY as physics (T-282).

Data: [JSON](t283_budget.json) (levers, x = 7 lifetimes with exit-energy diagnostics, every budget case with its lines, waterfall and checks). Tests: [`tests/test_t283_budget.py`](../tests/test_t283_budget.py) (10). CPU 812 s in units; wall 13.7 min including the regression and the stage 2 rerun.
