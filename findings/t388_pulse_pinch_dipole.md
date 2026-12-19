# T-388 · What four published examples require

**VERIFIED arithmetic, PRELIMINARY physical transfers.** The [scope](../notes/t388_industry_viability_scope.md) fixes the comparisons. The [driver](../scripts/t388_pulse_pinch_dipole.py), [tests](../tests/test_t388_pulse_pinch_dipole.py) and [results](t388_pulse_pinch_dipole.json) keep each operating point separate. The CPU modes are 2 (including 2b), 7, 8 and 9. Run all four with `--mode all --save` through the Rule W launcher.

Each burden divides demand by the available amount on the same boundary. **M** meets that one condition throughout the range. **D** crosses unity as an unpublished input varies. **O** misses by at least two throughout. A smaller outright miss gets its factor and repair. Equalities obtained by solving backwards check the arithmetic only. The calculation uses SI with temperatures labelled in keV and converts reactivities from cm³/s by multiplying by 10⁻⁶. Relative closure tolerance is 10⁻⁶. The tabulated precision sets the rounding tests.

## 2 · Two examples in a critique of adiabatic FRC compression

**Reproduction.** [Nicolas et al., pp 2–7](../notes/Nicolas_2026_JFE_Challenge_Adiabatic_FRC_DHe3.txt#L75) use a frozen burn in Eqs 1–2. Their examples describe assumptions about the compressed plasma. Neither is a measured pulse. The 20 T assigned to Kirtley and Milroy's Fig. 15 is Nicolas's assumption. Table 1 at β = 1 and Tₑ/Tᵢ = 0.1 gives the following GW/m³.

| Quantity | Ref. 4 as quoted | Nicolas | T-369 replay |
|---|---:|---:|---:|
| Fusion at 10/1 keV | 8 | 2.2 | 1.58 |
| Fusion at 50/5 keV | 140 | 16 | 12.44 |
| Bremsstrahlung at 10/1 keV | 12 | 12 | 15.0 |

The first column reports all products as quoted through the critique. The other fusion columns count charged products. The [T-369 discrepancies](t369_industry_power_checks.md#L197) persist at the stated density. Relativistic bremsstrahlung at 50/5 keV gives 1.36 GW/m³. Eq. 28 gives 18.5 ms without radiation near the optimum. The initial electron heating time of 58 µs describes internal exchange. The Bosch–Hale and exchange controls allow 1% and 2% respectively.

I checked the typeset [Nicolas Eqs 13–15, pp 3–4](../papers/Nicolas_2026_JFE_Challenge_Adiabatic_FRC_DHe3.pdf) and [Hoffman and Slough, p 10](../papers/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.pdf). Fig. 9 labels LSX r_c = 45 cm, consistent with the 90 cm diameter on p 2. The plasma tube on p 3 is 80 cm across. Fig. 10 labels the ordinate τ_E/(2r_s/r_c)³ᐟ⁴ and the fit x_s⁰·⁷⁵(r_s/√ρᵢ)¹·⁹⁷, confirming the [T-138 reading](../notes/frc_measured_corner.md#L217). Fig. 9's LSX-only slope is 2.70. No new regression or scatter estimate was made.

The [hot deuterium row](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L188) at 0.7 mTorr gives 7.6 kG, 14.3 cm, 1,500 eV total less 500 eV electrons and 63 ± 11 µs. [Eq. 4](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L542) and the radiation discussion on p 11 put this on total losses. At fixed x_s the [T-330 ring](../notes/t330_frc_line_review.md#L71) reproduces [T-386](t386_review4_checks.md#L5) at **109.92×**, **28.10–69.41×** short on total loss and 38.27–101.22× on the allocated channel. Only the total clock is used below.

### Transport and radiation

Each species has n = βB²/[2μ₀(2+3η)Tᵢ] with temperature in joules, nₑ = 3n and u = 1.5p. The charged power uses 18.3 MeV for D–³He and 4.03 and 0.82 MeV for D–D with one identical-pair half. Both geometries use 50/5 keV and 20 T. The large example uses length 10 m, conserver radius 1 m and x_s = 0.5, giving r_s = 0.5 m and β = 0.875. The sketch-based small example uses 2 m, 0.25 m and 0.3, giving 0.075 m and 0.955.

Eq. 13 prints nₑ in m⁻³. Its time in seconds is 3×10⁻¹⁵ √[ℓ/(2r_s)] x_s⁰·⁸ r_s²·¹ nₑ⁰·⁶. Substituting Eq. 5 yields **0.039850** in Eq. 14 units. Substituting one species gives **0.020613**, a factor 3⁰·⁶ = 1.933 lower. Both direct substitutions agree with their own reductions. The independent printed **0.021** gives 4.0193×10⁷ in Eq. 15 and 1.0482×10⁸ and 7.6011×10⁹ multiplying B⁰·⁸ Tᵢ⁰·⁶ in Eqs 16–17. These are within 10% of 4.1×10⁷, 1.1×10⁸ and 7.7×10⁹. The intended density calibration remains unclear.

Each pair below gives Eq. 18 then relativistic bremsstrahlung. Powers are in GW/m³. B here denotes total losses divided by charged power. The largest Bosch–Hale deviation was 0.0198% and SI exchange differed from cgs by −1.38%.

| Example and clock | τ_n (ms) | Transport | Total losses | B | Result |
|---|---:|---:|---:|---:|---|
| Large, Eq. 13 nₑ | 32.920 | 6.345 | 7.367 / 7.389 | 0.773 / 0.776 | M |
| Large, Eq. 13 n | 17.029 | 12.267 | 13.289 / 13.310 | 1.395 / 1.397 | miss |
| Large, Eq. 14 printed | 17.348 | 12.041 | 13.063 / 13.084 | 1.371 / 1.373 | miss |
| Small, Eq. 13 nₑ | 0.49549 | 460.126 | 461.343 / 461.369 | 40.654 / 40.656 | O |
| Small, Eq. 13 n | 0.25631 | 889.507 | 890.724 / 890.750 | 78.492 / 78.494 | O |
| Small, Eq. 14 printed | 0.26112 | 873.134 | 874.352 / 874.377 | 77.049 / 77.051 | O |

The repair is τ_n ≥ u/(P_ch − P_brem). Large needs **24.562 / 24.624 ms**, equivalent coefficients **0.02973 / 0.02981**. Small needs **22.505 / 22.562 ms**, coefficients **1.810 / 1.814**. The large result depends on the density reading. Each sub-twofold miss stays a miss under the frozen rule. The scope's 6.3 and 12.6 become 6.35 and 12.27 for direct substitution. Its small 450–880 becomes 460–890. Radiation contributes 1.022 / 1.043 and 1.217 / 1.243 respectively.

### Total energy lifetime

Full charged deposition requires τ_req = u/P_ch. Counting radiation again would double charge a loss already in the fitted total. Put z = x_s/(0.143/0.45), R = r_s/0.143 with r_s in metres and g = ρ/ρ₀ = (0.76/20)√(50A/2)/Z for (A,Z) = (2,1) or (3,2). The fixed-x sensitivity sets z = 1 with each example's β retained.

I checked the page image of [Hoffman and Slough, PDF p 10, Table III](../papers/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.pdf). The τ_E column in the row with no additional parameters gives x_s⁰·⁴³ r_s²·¹⁶/ρᵢ¹·⁴⁸. It prints no absolute coefficient. Both fits use the same measured hot D row for normalisation. Fig. 10 gives τ₀ z⁰·⁷⁵ (R/√g)¹·⁹⁷ and Table III gives τ₀ z⁰·⁴³ R²·¹⁶ g⁻¹·⁴⁸. Each time increases with τ₀ and decreases with rigidity. The 52 µs D and 74 µs ³He endpoints therefore bound each branch. Required multipliers are τ_req/τ_fit in increasing order.

| Example | Required ms | Size convention | D fit ms | ³He fit ms | Multiplier | Result |
|---|---:|---|---:|---:|---:|---|
| Large | 21.928 | Fig. 10 | 3.139–4.467 | 5.088–7.241 | 3.028–6.986 | O |
| Large | 21.928 | Fig. 10 fixed x | 2.234–3.180 | 3.622–5.154 | 4.254–9.814 | O |
| Large | 21.928 | Table III | 6.601–9.393 | 13.639–19.410 | 1.130–3.322 | miss |
| Large | 21.928 | Table III fixed x | 5.432–7.730 | 11.224–15.973 | 1.373–4.037 | miss |
| Small | 20.091 | Fig. 10 | 0.05097–0.07253 | 0.08262–0.11757 | 170.88–394.20 | O |
| Small | 20.091 | Fig. 10 fixed x | 0.05321–0.07573 | 0.08626–0.12276 | 163.66–377.54 | O |
| Small | 20.091 | Table III | 0.08801–0.12525 | 0.18187–0.25881 | 77.63–228.27 | O |
| Small | 20.091 | Table III fixed x | 0.09022–0.12839 | 0.18643–0.26530 | 75.73–222.69 | O |

**Across both fits and both x conventions**, large misses by **1.130–9.814×**. Its best case needs another 2.518 ms or 13.0%, below the twofold threshold for O. Small is **O at 75.73–394.20×**. The [independent estimates](../publication_draft/audit/code_review_6b_t388_others.md#L158) of 1.13× and about 78× hold on the geometry-specific Table III branches. Fixed x gives the small example its longest time. The [authors, p 11](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L880) describe coupling between x_s and temperature in the data. These ranges measure sensitivity to the stated choices. Prediction error remains unknown.

The scope's 22 and 20 ms hold to rounding. Its small lower estimate of 0.06 ms falls to 0.051 ms. Enlarging r_s at fixed x_s by the multiplier raised to 1/1.97 gives 0.877–1.341 m large and 1.020–1.558 m small on the Fig. 10 transfer. This holds the state fixed. The rigidity limits span individual ions. The largest uncertainty is whether collective loss in a rapidly compressed mixture follows the moderate-size deuterium law at all. Escaping protons reduce useful yield. No extra transport benefit has been assigned.

### Sensitivity of T-386 A · lab 3 GW D–T ring

With the printed deposition fractions 1, 0.527 and 0.363, [T-386 A](../scripts/t386_review4_checks.py#L55) supplies the same 205 MJ inventory and powers for both fits. Its 3.5 T, 12 keV, singly charged 2.5 u mean ion and 1.425 m radius give g = (0.76/3.5)√(30/2) = 0.840991 and R = 9.96503. The only geometry assumption beyond the radius is [T-330's fixed a/r_coil](../notes/t330_frc_line_review.md#L78), shared by both fits. This fixes z at 1 and x_s at 0.31778, implying a 4.484 m coil radius by similarity. No independent coil measurement or range is specified. For a different ratio, multiply the Table III times by z⁰·⁴³ and divide the shortfalls by the same factor. The selected row needs no extra length or temperature input.

| Fit | Factor | Time from 52–74 µs (ms) | Total loss shortfall | Allocated channel shortfall |
|---|---:|---:|---:|---:|
| Fig. 10 | 109.92 | 5.716–8.134 | 28.10–69.41× | 38.27–101.22× |
| Table III | 185.36 | 9.639–13.717 | 16.66–41.16× | 22.69–60.02× |

The total comparison uses 300 + 597f MW for deposition f. The allocated comparison uses 0.8(300 + 597f − 73.8) MW. Even the most favourable total lifetime leaves a 16.66× shortfall.

### 2b · Flux-compression illustration

**Reproduction.** [Nicolas p 9](../notes/Nicolas_2026_JFE_Challenge_Adiabatic_FRC_DHe3.txt#L686) gives 100 MWe at 10 Hz, hence 10 MJ electric per cycle. Of 1 GJ mobilised, about 10 MJ transfers to plasma. Define circuit return r_c = 1 − circuit loss/D. Circuit loss below 10 MJ requires Q_c > 100 and **r_c > 0.99**. Define r₀ separately as the total fraction returned to the bank on a zero-fusion pulse. The [T-369 bank](../scripts/t369_industry_power_checks.py#L341) recovers r₀ = 0.994 at Y/D = 0.01 for zero net, and Y/D = 0.25 at 50 MJ, 10 Hz, r₀ = 0.95 and 50 MW net. Both use 60% conversion and zero other loads.

**D.** Credit the converted increment once. For fusion yield Y in MJ, Y* = [10 + 1,000(1−r₀)]/η_f and r₀* = 1.01 − η_f Y/1,000. Net supply meets the mark at or above either threshold. Required yield falls monotonically as r₀ or η_f increases. Over 0 ≤ r₀ ≤ 1 and 0 < η_f ≤ 1 the minimum is 10 MJ and there is no finite upper bound. At r₀ = 0.99 the full 10 MJ residual charged to the circuit gives Q_c = 100 and fails the strict test. Splitting it equally between circuit and other losses gives Q_c = 200 and passes. Both splits need the same fusion yield.

| Conversion | Y* at r₀ = 0 (MJ) | r₀ = 0.99 | r₀ = 1 |
|---:|---:|---:|---:|
| 40% | 2,525 | 50 | 25 |
| 60% | 1,683.33 | 33.33 | 16.67 |
| 80% | 1,262.50 | 25 | 12.50 |
| 100% | 1,010 | 20 | 10 |

The 60% estimates agree. Plasma transfer supplies no independent fusion yield. A different compression driver changes the bank. A converter efficiency, pulse history and measured zero-fusion recovery remain unchecked.

## 7 · Hot pass in a sheared-flow pinch

**Reproduction.** The [poster extract](../notes/Shumlak_2020_IAEA_FEC_P4-952_SFS_Zpinch_Compact_Fusion_Poster.txt#L134) loses µ. The [typeset sample, p 1](../papers/Shumlak_2020_IAEA_FEC_P4-952_SFS_Zpinch_Compact_Fusion_Poster.pdf) confirms 120 µm, 2 MA, 32 keV, 75 cm, Q = 29 and 3.1 TW. The 650 kA heading concerns another point. For equal D–T and equal temperatures, N = μ₀I²/(16πkT), n₀ = N/(πa²), W = 3NkTL = 0.225 MJ. [T-342](../scripts/t342_extrap_window.py#L221) gives 4.31149×10²⁶ m⁻³, a/ρᵢ = 13.851 and 3.119 TW flat, rounding to the poster. The Bennett full plane gives 1.040 TW. The drift check v_d/v_th = 2ρᵢ/a passes. Drift and sound speeds are 160 and 1,567 km/s. [T-240](../scripts/t240_pulse.py#L14) at 1.4×10²⁵ m⁻³, Tᵢ = T_sum = 15 keV and 7.04 µs gives 5.21057 per fill.

**D for each exit count and row.** The poster's gain denominator is unspecified. The lab uses 29 times the thermal fill in fusion yield. At maintained density t* = 29W/P_f with no refill cost. An isolated parcel needs b = 29×3×64/17,600 = 0.31636 of its fuel ions consumed, two per reaction. With z = n₀⟨σv⟩t/2 the flat burn is z/(1+z). For n = n₀/(1+r²/a²)², initial ion weight is uniform in y = 1/(1+r²/a²). Integrating zy²/(1+zy²) gives 1 − atan(√z)/√z. The 64 and 128 point inversions agree within 7×10⁻¹⁶ relative and reproduce this integral. The factor three in initial power cannot scale the depleted pass.

| Profile | Supply | t* (µs) | v* one exit (km/s) | v* two exits (km/s) |
|---|---|---:|---:|---:|
| Flat | Maintained | 2.092 | 358.50 | 179.25 |
| Flat | Single parcel | 3.060 | 245.09 | 122.54 |
| Bennett | Maintained | 6.276 | 119.50 | 59.75 |
| Bennett | Single parcel | 12.610 | 59.48 | 29.74 |

The hand estimates agree to rounding. Burden jvt*/L rises linearly from zero to above unity by the sound speed for either exit count j. The limit is v ≤ L/(jt*). A shorter hot length cuts v* proportionally. Shear alone leaves mean through-speed unknown. Reheating, recirculation, stability and electrical gain remain unpriced.

## 8 · Reservoirs on the levitated dipole

**Reproduction.** [T-355](../scripts/t355_council18_screens.py#L578) used 1 kW conduction and 9 MW hot for A, giving 3.122 and 18.141 m³. Its separate 3 GW, two-hour stress gives 291.45 GJ, 215.19 m³ and 717.87 t hot. The journal uses 3 kW conduction. [Simpson et al., Tables 2–3, pp 13–14](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L113) give 1.3 kW electrical heat, a 5 min dock, thermal, auxiliary and cryogenic efficiencies of 0.4, 0.7 and 0.0125 and 60% solid in both reservoirs. Neon at 24.6 K gives 1,440 kg/m³ and 16.6 kJ/kg. Al–Cu at 571 °C gives 5,560 kg/m³ and 406 kJ/kg.

[Tables 5–7, pp 15–16](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L410) give A/B flights 45.5/46.1 min, fusion 667/237 MW and auxiliary 44.5/15.8 MW, reproducing Q = 15 to printed precision. With 741/264 MW thermal, the T-369 duty and net are 90.10/90.22% and 208.45/74.04 MWe against 90.1/90.2% and 208/74.4 MWe. The [Eq. 9 discrepancy](t369_industry_power_checks.md#L74) repeats. Plasma stores of 543/263 MJ give 3.993/5.656 s against 3.5/5.9 s, zero common matches within 2% across 64 choices. This discrepancy concerns plasma confinement. The reservoir calculation uses the published heat loads directly.

[Table 8, p 19](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L732) gives 14.1/7.67 kW nuclear heat at the cold store. Adding electrical and conductive heat gives 18.4/11.97 kW, within 0.05 kW of [Table 9, p 21](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L817). Use Table 9's 18.4/12.0 kW and net shield 7.76/2.65 MW. Eq. 24 applies a fraction to neutron power reaching the shield. The T-369 sensitivity takes 10% of Table 8's 90/30 MW total nuclear heating, giving a distinct 9/3 MW comparison.

**Inverse.** For each material, heat Pt requires solid mass Pt/L_f and reservoir volume Pt/(0.6ρL_f). Dividing heat by 300 s gives the dock removal rate. Each comparison replaces the optimisation load in [Eq. 24](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L300) with its selected shield load. Reusing that load recovers the stated flight and duty by construction.

**Printed Eq. 24 at the Table 9 minimum volumes.** Hold the same 21,184.8/7,329.9 MJ hot capacities and cold stores. Tables 2 and 3 give f_b = 0.8 and fᵣ = 0.1. [Table 6](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L565) gives total neutron powers of 532 + 0.51 and 189 + 0.18 MW. Eq. 24 therefore uses fᵣ(1−f_b)Pₙ = **10.6502/3.7836 MW**. The hot stores limit flight to **33.15/32.29 min** or 72.86/70.04% of the stated durations. With five minutes docked, duty falls to **86.89/86.59%**. This sensitivity holds the inferred volumes fixed. Installed capacities remain unknown.

| Case | Heat per flight | Solid (t) | Minimum (m³) | Dock rate | Core mass share | Torus share |
|---|---:|---:|---:|---:|---:|---:|
| A neon | 50.232 MJ | 3.026 | 3.502 | 167.44 kW | 0.118% | 1.531% |
| A Al–Cu, Table 9 | 21.185 GJ | 52.179 | 15.641 | 70.616 MW | 2.038% | 6.839% |
| A Al–Cu, tenth of Table 8 | 24.570 GJ | 60.517 | 18.141 | 81.900 MW | 2.364% | 7.932% |
| B neon | 33.192 MJ | 2.000 | 2.314 | 110.64 kW | 0.134% | 1.861% |
| B Al–Cu, Table 9 | 7.330 GJ | 18.054 | 5.412 | 24.433 MW | 1.212% | 4.352% |
| B Al–Cu, tenth of Table 8 | 8.298 GJ | 20.438 | 6.127 | 27.660 MW | 1.372% | 4.927% |

**M on gross mass and circular volume separately.** Use the entire Table 5 core masses of 2,560/1,490 t. With outer radii 7.1/6.1 m and Table 6 areas S = 320/221 m², the circular torus has minor radius a = [R_out − √(R_out² − S/π²)]/2 and volume Sa/2 = 228.71/124.34 m³. Table 9 solids total **55.205/20.053 t**, **2.156/1.346%** of core mass. Both stores take **19.144/7.726 m³**, **8.370/6.213%** of the reference volume. The tenth-of-Table-8 shares rise to 2.482/1.506% by mass and 9.463/6.788% by volume. The scope estimates agree to rounding.

The [optimiser, §3.2.4](../notes/Simpson_2026_FED230_115864_tables_raw.txt#L135) shapes the core and allocates reservoir thicknesses. These gross checks establish no spare space after the shield, structure and winding. Actual usable volumes remain unchecked. If only fraction f of latent heat is accessible before the temperature limit, required volumes rise by 1/f. Refreezing during docking would draw 13.4/8.9 MWe. [Sections 2.2.3 and 2.2.7](../notes/Simpson_2026_FED230_115864_DT_Levitated_Dipole_Power_Plants.txt#L372) allow slush exchange and external reprocessing. The plumbing and local cooling rates remain open.

## 9 · Recharge after a magnetic implosion

**Reproduction.** [AMPS §2.3, pp 7–8](../logs/t375_amps_paged.txt#L274) gives about 90% to the electrical pulse on discharge. [Table 1, p 15](../papers/PacificFusion_2025_AMPS_HighGain_Pulser_MagLIF_2504.10680.pdf) gives 80 MJ stored, 8.3/8.4 MJ delivered and 109/380 MJ yield in the two 56 MA one-dimensional simulations. The stored-energy gains are 1.3625/4.75, printing as 1.36/4.75. [T-375](../scripts/t375_industry_audits.py#L152) gives −36.4/+72 MJ at ideal recharge and zero return. At 80% efficiency both drop by 20 MJ. The Be ideal return threshold is 45.5%. The 0.994 bank control in 2b passes here too.

**D for each simulation over the full range.** At unity blanket multiplier, 40% conversion and zero other loads, the signed balance is 0.4Y − (1−r)D/η. Recovery r returns to the bank. Grid charging efficiency η acts on the remainder. The discharge fraction incurs no second debit. Required return r* = 1 − 0.4ηG_f has a physical minimum of zero if negative. Required yield fraction y* = (1−r)/(0.4ηG_f) is the burden at simulated yield. This falls to zero at the deliberately generous r = 1 and grows without bound as η approaches zero at r < 1.

| 56 MA shot, r = 0 | η | Net MJ | Raw r* | Required MJ | y* | Fixed case |
|---|---:|---:|---:|---:|---:|---|
| Be | 1 | −36.4 | 45.5% | 200 | 183.49% | miss 1.835× |
| Be | 0.8 | −56.4 | 56.4% | 250 | 229.36% | O 2.294× |
| Al | 1 | +72 | −90% | 200 | 52.63% | M |
| Al | 0.8 | +52 | −52% | 250 | 65.79% | M |

The scope's y* estimates agree. At zero return the minimum η is 1.835 for Be and 0.5263 for Al. Actual survival of simulated yield through multidimensional losses remains unknown. Other loads raise the required yield. [Page 25](../logs/t375_amps_paged.txt#L1069) leaves recovery unspecified.

**65 MA, D.** The typeset p 15 confirms the [fairness reading](../notes/t375_fairness_check.md#L47) of 816 MJ and G_f ≳ 7. At the nominal floor, η ≥ (1−r)/2.8 suffices. A larger gain can ease this bound. There is no upper gain bound to support O and no stated bank to support a +246.4 MJ plant balance.

## Publication sentences

**2, transport.** At the published operating point, by this lab's accounting, Nicolas's large example supplies 9.526 GW/m³ charged heating against 7.367–7.389 GW/m³ losses with electron density, meeting the frozen heating mark. At one-species density in the clock it misses by 1.395–1.397×, requiring 24.562–24.624 ms. The printed Eq. 14 misses by 1.371–1.373×. The small example supplies 11.348 GW/m³ against 461.343–461.369 with electron density, 890.724–890.750 with one-species density and 874.352–874.377 GW/m³ with Eq. 14. This is out of reach by this lab's accounting across both radiation models for each small-example clock.

**2, total loss.** At the published operating point, by this lab's accounting, Nicolas's large 20 T example requires 21.928 ms for unit charged yield per thermal fill. It misses by 1.13–9.81× depending on the source fit, radius ratio, anchor lifetime and ion rigidity. The small example requires 20.091 ms, 75.73–394.20× the extrapolated lifetime. The small example is out of reach by this lab's accounting across Fig. 10 and Table III, 52–74 µs, D through ³He rigidity and both radius-ratio conventions.

**2b.** At the published operating point, by this lab's accounting, 100 MW requires 33.33 MJ fusion per shot at 99% total zero-fusion recovery r₀ and 60% conversion, or 16.67 MJ at perfect recovery. The separate circuit loss limit requires circuit return r_c above 99%.

**7.** At the published operating point, by this lab's accounting, a gain of 29 per fill requires at least 2.092 µs flat or 6.276 µs Bennett at maintained density, limiting mean flow to 358.50 or 119.50 km/s for one exit and 179.25 or 59.75 km/s for two. Single parcels require 3.060 or 12.610 µs, limiting flow to 245.09 or 59.48 km/s for one exit and 122.54 or 29.74 km/s for two.

**8.** At the published operating point, by this lab's accounting, the stated flight on Table 9 loads requires at least 3.502 m³ of neon slush and 15.641 m³ of hot store for A, and 2.314 and 5.412 m³ for B at 60% solid with fully usable latent heat. Both meet the gross core mass and circular torus volume comparisons. On the printed Eq. 24 loads these same volumes give 33.15 and 32.29 min of flight at 86.89% and 86.59% duty. Usable installed capacity remains open.

**9.** At the published operating point, by this lab's accounting, recharging after the Be simulation requires return ≥45.5% at ideal charging or ≥56.4% at 80% charging. With zero return at 80% charging, 250 MJ is 2.294× the simulated yield. This is out of reach by this lab's accounting across that fixed case. With zero return the Al simulation covers recharge by 72 or 52 MJ per shot respectively before other loads. At 65 MA, taking the quoted gain floor, η ≥ 1/2.8 (about 35.71%) suffices at zero return, with plant bank size unreported.
