# T-388 · Frank's corrected high-field tandem, fuel, heat and helium

**PRELIMINARY · conditional on the field and the uniform central cylinder.** [Scope and frozen rule](../notes/t388_industry_viability_scope.md) · [driver](../scripts/t388_frank_tandem.py) · [15 tests](../tests/test_t388_frank_tandem.py) · [numbers, inputs, hashes and conditional scores](t388_frank_tandem.json).

**There is no spare fuel for helium pumping in any of the four calculated cases.** The uniform cylinder already loses more fuel through its ends than the 11 mg/s in the corrected table. The size of the miss depends strongly on where the voltage rises. The vacuum field with separated peaks clears the lab's factor-of-two rejection threshold even after favourable rounding on the cut grid. That conclusion belongs to this one field assumption. In the most favourable field the fuel calculation changes by 3.19% on refinement and the helium time by 6.90%. Only numerical intervals are warranted there.

## What reproduced first

1. [Frank et al. 2026, corrigendum p 3, Table 1](../papers/Frank_2026_JPP92_E94_Corrigendum_HighField_Axisymmetric_Tandem_Mirror.pdf#page=3) gives 633 MW fusion, 35 MW per end and 20 MW central electron heating. The [T-375](t375_industry_audits.md) checks give Q = 7.0333 against 7.0, and 50 ln(203/51) = 69.069 kV against 230 − 160 = 70 kV, within 1 kV. [Frank 2024, p 27 Table 2](../notes/Frank_2024_HTS_Axisymmetric_Tandem_Mirror_2411.06644.txt) recovers the historical 40 MW beam normalisation and Q = 8.75 only.
2. Rescoring the saved 16–32 collision-time survival windows at 448×640 gives T-277 separated D/T 99.88/85.11 and T-274 coincident 319.64/285.49 clocks. Fresh principal lifetimes at the T-278 knot R = Rₚ = 5, x = 4.5, extrapolated from meshes 0 and 1, give 748.143/650.228 against 748.015/650.212, within 0.2%. Flux summed across absorbing faces agrees with eigenvalue times inventory within 10⁻⁶. The T-350 desk reproduces 550.8/694.9/834.8 MW and 42.2 MW drag. Drag vanishes at E = 1.5Tₑ.
3. Fresh T-375 helium staircase extrapolations give 7.104/12.418 s against 4.683 s, h* = 0.659/0.377. Fresh [T-381](t381_purge_stock_check.md) half-cell quadrature at its own R = 20, Rₚ = 3.07, x = 2 gives 8.564353 and 8.562164 s on 448×640 and 896×1,280, finest ash 0.052331. The corrected quadrature passes its second moment control.
4. After the controls I rendered p 3 of the local corrigendum with Poppler at 170 dpi and read the image by row and column. The central gas is **11 mg/s**. The D plug has a₀ = **0.70 m**, Tᵢ = **330 keV**, injection **500 keV at 55°**. Fig. 1(b) plots mean ion energy separately, visually near 460–470 keV over much of the radius. This is a visual reading only. The full PDF hash is in the JSON.

## Calculation and scope

[Frank 2025, pp 11–14 Eqs 3.1–3.12 and p 18](../notes/Frank_2025_JPP91_E110_Realta_HighField_Axisymmetric_Tandem_Mirror.txt) allows radial variation and proposes drift pumping. Here the table average of 5.1×10¹⁹ m⁻³ fills a 1.62 m radius, 50 m cylinder. At 42/50 keV D–T/electrons the 87.279 mg stock contains 2.10242×10²² fuel ions. The table gives a gas replacement rate g = 0.126033 s⁻¹ using 2.5 u per ion and 100% penetration. Fusion consumes another 0.021355 s⁻¹ or 1.864 mg/s if fresh gas also pays for burn. No recycling credit.

The magnetic throat is at 25 T. **Split** puts the voltage peak at the plug field and zero rise at the throat. **Together** puts all 70 kV at the throat. Vacuum uses 1.62/6.5 T central/plug fields. The pressure correction multiplies each by √(1−β) with β = 0.70/0.60. This gives throat and split plug ratios 15.432/4.012 or 28.175/4.633. The four scenarios have no demonstrated ordering around the actual radial and axial profiles.

The T-277 loss mask requires both magnetic and electric escape. T-350 gives d = 0.5/τ_D + 0.5/τ_T. We used 112×160, 224×320 and 448×640. The original staircase and the T-381 cut faces use the same ion diffusion tensor. Cut faces put the absorbing boundary at its intersection with each grid edge. The results below use that placement and give the separate staircase sensitivity. The favourable fuel clock adds Eq. 3.6 flight time using √(Tᵢ/2mᵢ), 7.2–16.1 ms across the four species/field combinations. The JSON also gives instantaneous escape.

**Reading the tables.** Margins are supply minus demand. O requires at least 2× across the specified bracket. D gives a crossing, M clears the full range. The frozen rule also requires a smaller miss to be reported at its actual size and an unresolved mesh to be reported as an interval. The last refinement must change the result by <1% and less than half the deciding margin. All class letters refer to the named necessary condition alone. JSON `cut_scores` includes those restrictions. `models` contains the individual comparisons before rounding.

## 3a · Central fuel and heat

Fine cut values with flight and no transverse fuel loss follow. For the pressure-corrected coincident case the interval spans both clock conventions and both finer meshes. Negative r* means the gas is already short at r = 0.

|Field and peaks|Feed mg/s|Gas margin mg/s|r* s⁻¹|Heat MW|Heat margin MW at c = 1|c* at r = 0|Fuel / heat|
|---|---:|---:|---:|---:|---:|---:|---|
|Vacuum split|27.86|−16.86|−0.19318|351.55|−134.95|2.928|O / 1.62× miss|
|Pressure split|23.53|−12.53|−0.14361|297.79|−81.19|2.160|2.14× nominal, below 2× with rounding / 1.37× miss|
|Vacuum together|17.43|−6.43|−0.07368|221.93|−5.33|1.076|1.58× / 1.025× misses on cut faces|
|Pressure together|13.73–14.20|−3.20 to −2.73|−0.03665 to −0.03125|175.92–181.78|+34.82 to +40.68|0.419–0.503|Interval / nominal D, interval only|

**Fuel.** The paper's Eq. 3.1a needs d + r ≤ g, for r from zero to g. The fresh-fuel comparison adds the burn debit to d. The extra feed is 87.279 r mg/s. Every nominal r* = g − d is negative. This also leaves no positive rate to insert in Eq. 3.7 for a sufficient classical radial confinement time.

**Rounding challenge to O.** Each split field was given half a last printed unit in its favour, including 11.5 mg/s supply. To bound loss from below we combined the smallest stock with the largest field ratios, 71/41.5 barrier, longest collision clocks and longest flight. This is more generous than a joint operating point. Increasing either field ratio or the barrier shrinks the absorbing domain. Existing boundary edges lengthen or become internal, reducing the grounded conductance on the old domain. The lowest decay rate can only fall. For a realisable corner we used 41.5 keV and 49.5 m consistently in the clocks and inventory. The vacuum cut lower estimates are 24.790/24.801 mg/s, at least 2.155× the generous gas supply. The pressure cut lower estimates are 20.870/20.871 mg/s and the consistent corner needs 1.881×. Thus the pressure case misses throughout and loses the O label. The bounding cut results shift by 0.043%/0.0032%. The corresponding stair bounds shift by 2.85%/1.46% and carry no rounding verdict.

**Heat.** We credited 126.6 MW alpha heat, all 20 MW of RF and an unknown fraction c from zero to one of the 70 MW of beams. The total allowance is 146.6 + 70c MW. At the 160 kV electron reference, end loss costs 322 keV per pair. Bremsstrahlung costs 5.322 MW. Replacing thermal stock costs 138 keV per pair, giving c*(r) = c*(0) + 6.641 r with r in s⁻¹. At c = 1 the transverse heat allowances are −0.2903, −0.1747, −0.01147 and about +0.0758 s⁻¹ in table order on the fine flight cases. Cold escape leaves c* unchanged. Using Eq. 3.1's full end cost for radial loss is more expensive. Charging electrons at 230 kV instead gives 426.82, 361.37, 269.02 and 219.63 MW at r = 0 on that mesh. Synchrotron, ash removal work and burn kinetic costs are unpaid.

Even with full beam return, paying the central deficits alone would reduce Q to at most 2.81 and 3.70 in the split cases, below the paper's Q > 5 headline. Vacuum together gives 6.64 on cut faces. At zero return the ion and electron balances include 66.82 MW alpha power into ions and 4.63 MW exchange into ions. Their sum reproduces the pooled balance. At 160 kV the T-350 electron law would require 244–267 kV to balance the fuel current alone on the fine grid. Beam current and actual escaping alpha charge are unresolved. The pooled calculation gives no current-closure pass.

**Refinement and the main uncertainty.** Last fuel-rate shifts with flight in table order are 0.010%, 0.033%, 0.714%, 3.189% on cut faces and 0.523%, 0.345%, 3.766%, 10.528% on the staircase. The vacuum coincident heat comparison changes sides across discretisations. It spans 206.87–222.28 MW including the unconverged staircase. Pressure together spans 12.22–14.20 mg/s and 157.14–181.78 MW across both discretisations. The placement of voltage along the occupied tubes is the least secure input. A rise already at the throat reduces the end current. A nonuniform source can change both the inventory and its loss weighting.

## 3b · Drag in the two plugs

**D.** Let b be the useful beam fraction between zero and one and w the effective density and slowing integral relative to the two uniform 500 keV reference plugs. For all w ≥ 0 the crossover is w* = 70b/P₀. If drag supplies the central return, 70c ≤ wP₀ ≤ 70b MW. Beam source current is 140 A for both ends.

|Plug field|P₀ MW|70 − P₀ MW|w*|T-285 turnover proxy MW|
|---|---:|---:|---:|---:|
|Vacuum|52.20|+17.80|1.341 b|68.39|
|Pressure reduced|82.54|−12.54|0.8481 b|80.69|

Using the printed 0.70 m radius and 4.5 m length in the same two-ellipsoid rule gives 73.90 MW at 500 keV, 73.03 MW at 1.5Tᵢ = 495 keV and 44.34 MW if 330 keV is treated as a mean energy. At perfect capture the constant-density threshold is **477.59 keV**. The figure distinguishes mean energy from the tabulated temperature. The latter two substitutions are sensitivities. Actual density-weighted slowing, axial volume and capture decide which side applies. The turnover proxy was calibrated at 403 keV and 50°. Adding it to drag would count overlapping costs twice.

## 6 · Thermal helium and the fuel bill

The lab's 5% **thermal** cap permits h τ ≤ 4.68284 s at 2.24482×10²⁰ births/s. Here h is the fraction reaching 63 keV and τ the mean residence thereafter. We solved the T-381 conductance system with an added uniform helium removal rate r_He, using L + r_He t₀ diag(m) at t₀ = 0.0466466 s. We solved across h = 0–1 via h*(r) = 4.68284/τ(r) and bracketed r between zero and h/4.68284. The full-arrival crossover passed a second direct factorisation. Axial flux, prompt exit and radial loss sum to one within 10⁻⁶. The mean alone cannot specify the time distribution. The separate 3.396 s fast clock leaves 1.287 s if every birth is retained and both populations count towards the cap.

|Field and peaks|Axial τ s|h* without pumping|r_He* at h = 1, s⁻¹|Extra mg/s / MW at equal rates, fine|Last shift τ / rate|Verdict|
|---|---:|---:|---:|---:|---:|---|
|Vacuum split|6.996|0.66935|0.07087|6.19 / 32.94|0.0108% / 0.0218%|D|
|Pressure split|8.098|0.57827|0.09036|7.89 / 42.01|0.0343% / 0.0469%|D|
|Vacuum together|12.42–12.66|0.370–0.377|0.13343–0.13494|11.65 / 62.03|1.86% / 1.11%|Interval|
|Pressure together|15.74–16.91|0.277–0.298|0.15042–0.15481|13.13 / 69.92|6.90% / 2.84%|Interval|

The split cases need 34.05 and 31.42 mg/s in total at full arrival and equal-rate removal, leaving −23.05 and −20.42 mg/s against the gas feed. Their heat margins fall to −167.90 and −123.19 MW. The extra fuel currents are 239 and 304 A equivalent. They are excluded from the axial current. Perfect selectivity would spare that extra fuel, leaving the original end-loss deficits. **No finite helium-to-fuel selectivity closes the joint balance** on these inputs. The signed fuel allowance is already negative. Quoting the pressure-coincident heat-only ratio of about 1.98 as sufficient would omit the gas constraint. A smaller h or a driven sink can clear the thermal cap. Their actual values and exhaust drive power remain unchecked.

## Reproduction and cost

Run the driver through Rule W on the CPU in order `controls`, `table` (optional Poppler render), `fuel`, `helium`, `collect` (includes rounding), then the named pytest module through the same launcher. Use an empty `logs/t388_frank` for an independent replay. Each completed unit is saved there for resumption. The JSON contains all four fields, the two boundary rules and both flight conventions. The numerical units took **270.77 CPU s**. The driver stages including imports, rendering wrapper and collection passes used **282.72 CPU s**. This excludes the external renderer, launcher and pytest. The final 15 tests passed in 1.87 s pytest wall time. No GPU was used. The first collection multiplied by lifetime in the rate sum. We corrected it to inverse lifetime and checked every rate against T-350 and the species currents. No cached helium root depends on that rate. The zero-current test also exposed the infinite-voltage limit, now represented explicitly by a null required voltage. The saved results include both fixes.

## Publication wording

**3a fuel.** At the published operating point, by this lab's accounting, the uniform central cell with separate vacuum-field peaks requires 27.86 mg/s against 11 mg/s even at zero radial loss. The cut-face lower bound is 2.15 times the supply after favourable rounding. This is out of reach by this lab's accounting for that placement. The pressure-reduced separated case requires 23.53 mg/s at the printed inputs and misses by less than twofold at a favourable rounding corner.

**3a heat.** At the published operating point, by this lab's accounting, the two separated-peak cases require 351.55 and 297.79 MW against at most 216.60 MW of central heating. Coincident peaks lower the requirement, with 175.92–181.78 MW in the unresolved pressure-reduced cut-face calculation.

**3b.** At the published operating point, by this lab's accounting, beam replacement of plug drag requires the effective slowing integral to stay below 1.341 or 0.848 times the respective vacuum or pressure-reduced reference at full capture. The ceilings fall in proportion to capture.

**6.** At the published operating point, by this lab's accounting, holding thermal helium below 5% with separated peaks requires added removal of 0.0709 or 0.0904 s⁻¹ if all births thermalise. Equal-rate transport costs another 6.19 or 7.89 mg/s of fuel. Even perfectly selective pumping leaves the axial fuel deficit.
