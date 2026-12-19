# T-375 · Independent publication check

**Publication limits.** Keep Pacific’s two demonstration-shot calculations with their assumptions, the conditional axial helium comparison, the Novatron heating allowance, the FuZE full-column sensitivity, the TAE injected-power bound and the descriptive LM26 ratios. None of these checks gives a verdict on a company.

I scoped T-368 and saw the chair’s brief and the reported results. I read the [finding](../findings/t375_industry_audits.md), [JSON](../findings/t375_industry_audits.json), [driver](../scripts/t375_industry_audits.py), [T-374 brief](t374_sweep_revisit.md#L71) and the cited pages independently. No runs. **M** marks manuscript values, **L** archived lab results or conventions, **U** my hand arithmetic and conditional estimates, UNCHECKED by machine. Labels cover the following clause or paragraph including its working. Pages are PDF/extract pages. Equation, figure, line and shot numbers are identifiers.

## FuZE · retain a narrow discrepancy, drop the physical inference

**M** [Zhang pp 1–4, Eq. 1 and Figs 3–6](Zhang_Shumlak_2019_PRL122_135001_SFS_Zpinch_Sustained_Neutrons_1806.05894.txt#L80). All numerical inputs in [driver lines 233–290](../scripts/t375_industry_audits.py#L233) check. The explicit (1.25 ± 0.45) × 10⁵ is on pp 1 and 3, the mean and 36% on p 4. Gas fraction 20%, n_D = 0.2 nᵢ, peak nᵢ₀ = 10¹⁷ cm⁻³, r₀ = 0.3 cm, length 50 cm, neutron plateau 5 μs, inferred **ion** temperature 1.1–1.3 keV. The [APS accepted manuscript p 4](https://link.aps.org/accepted/10.1103/PhysRevLett.122.135001#page=5) and [typeset text, Eq. 1](https://www.researchgate.net/publication/332215316_Sustained_Neutron_Production_from_a_Sheared-Flow_Stabilized_Z_Pinch) confirm the digits, half factor, single denominator power and reference [34] after the bracket. No OCR rescue.

**M** pp 2–3 distinguish the line-integrated electron measurement from the Abel-inverted peak ≈1.1×10¹⁷ cm⁻³ at z = 13.8 and 15 cm. The 3 mm radius is the density half-width at half maximum. Carbon Doppler widths give chord ion estimates of 1–2 keV, with dim edge chords omitted. The yield for the 20% deuterium mixture is an ensemble mean. The 200 kA plateau sits inside 16 μs of quiet plasma. The Bennett current argument on p 4 explains timing. No current, line density or electron temperature enters the yield inversion. The paper gives no shot-matched density and temperature history for that ensemble.

**U** Let n_D = n_D₀[1+(r/b)²]⁻ᵖ. For constant Tᵢ and full radial integration, the area integral of n_D² is πb²n_D₀²/(2p−1). In centimetres the printed p = 1 gives Y = ½π(0.3)²(2×10¹⁶)²×50×5×10⁻⁶ ⟨σv⟩ = 1.414×10²⁸ ⟨σv⟩. Required neutron-branch rate = 8.84×10⁻²⁴ cm³/s, or 8.84×10⁻³⁰ m³/s. The half counts identical pairs once. No further neutron branching factor.

**M** p 5 ref [33] cites Bosch–Hale. **L** [Local coefficients](../scripts/zero_d_advanced_fuels.py#L168) and [tabulation](../tests/test_zero_d_advanced_fuels.py#L29). **U** Low-temperature hand check with T in keV gives θ ≈ T/(1−.00586T), ξ = (246.45/θ)¹ᐟ³, rate ≈ 5.434×10⁻¹² θ √[ξ/(937814 T³)] exp(−3ξ) cm³/s. At 0.67 keV ξ ≈ 7.15 and the rate ≈ 8.7×10⁻²⁴. At 1.1 / 1.3 keV I get ≈(1.68 / 4.06) ×10⁻²², hence **19 / 46 times** the central yield. Inverting the count range gives about 0.63–0.70 keV. **L** 0.627–0.704.

**U** Stopping at r₀ halves the printed integral and still gives 9.5× at the low temperature. A squared Bennett denominator with the same scale divides it by 3, giving 6.35–15.3× and ≈0.74–0.84 keV. Even truncating that case at r₀ gives 5.55×, or 4.1× the upper count. Preserving the measured half-width requires b = 3/√(√2−1) = 4.66 mm for p = 2, giving 0.805 of the printed integral and 15–37×. **L** The reported 6–46× pools distinct models. The 9–27% length example is at 1 keV only.

**U** Most charitable reading is a small hot region or a different joint density–temperature history. Eq. 1 supplies no radial integration limit or temperature profile. At 1.2 keV the printed full column gives ≈30×, so an effective length of 1.7 cm, a hot radius ≈0.56 mm under the printed density law, or an effective peak density ≈1.8×10¹⁶ cm⁻³ individually reconcile it. No such weighting is given. The whole-column check fails under ordinary readings. The measurements alone leave the emitting integral open.

**Publish** — With Zhang’s printed density law and dimensions, a uniform-temperature full-column evaluation of Eq. 1 gives L 0.63–0.70 keV from the count uncertainty, below M 1.1–1.3 keV on p 4.

**Withhold** — The measured plasma should have produced L 6–46 times as many neutrons, so the authors’ temperature measurement or thermal interpretation is wrong.

## Realta · keep as an axial-loss sensitivity on the corrected point

**M** [Corrigendum pp 1–3, Table 1](Frank_2026_JPP92_E94_Corrigendum_HighField_Axisymmetric_Tandem_Mirror.txt#L117), cross-checked against the [Cambridge table](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/1721170FA043DFF371E5565DBB8960DD/S0022377826102037a.pdf/confinement_performance_predictions_for_a_high_field_axisymmetric_tandem_mirror_corrigendum.pdf#page=3) because the local labels slip. All [driver lines 48–130](../scripts/t375_industry_audits.py#L48) design inputs match. Central 50:50 D–T, a₀ = 1.62 m, length 50 m, B₀ = 1.62 T, Bₘ = 25 T, Tᵢ/Tₑ = 42/50 keV, plug B₀ = 6.5 T, plug/centre ⟨nₑ₀⟩ = 2.03×10²⁰/5.1×10¹⁹ m⁻³, potentials 230/160 kV, fusion 633 MW, injected beams 35 MW per end, central RF 20 MW electron-directed, Q = 7.0. No superseded operating point used.

**M** [Frank pp 6, 11–13](Frank_2025_JPP91_E110_Realta_HighField_Axisymmetric_Tandem_Mirror.txt#L632) defines subscript zero at the midplane, allows radial variation and combines axial and radial transport. The table averages are used as uniform cylinder values in L. **U** Q = 633/(2×35+20) = 7.03. Eq. 3.4 with those averages gives 50 ln(203/51) = 69.1 kV against the 70 kV difference. V = π×1.62²×50 = 412.24 m³, fuel inventory ≈2.102×10²². At 17.6 MeV per reaction births = 633×10⁶/(17.6×1.602×10⁻¹³) = 2.245×10²⁰/s. **L** The 5% cap is ours. **U** P_thermal × mean τ_thermal ≤ 0.05×inventory/births = **4.68 s**, for a thermal-only cap.

**L** [T-350 clock](../scripts/t350_plant_ledger.py#L63), [T-362 source and coefficients](../scripts/t362_helium_debt.py#L50), [T-277 boundary](../scripts/t277_split.py#L50). **U** The D/T-only test-ion clock is 0.0815√(4.0015/2.0136) (42/30)¹·⁵ (5/5.1)/4 = 0.04665 s. Charge squared enters once. The legacy source at u² = 45/30 = 1.5 becomes **63 keV** here. Helium barrier 2×70/42 = 3.333. The thresholds at the throat and plug use vacuum ratios 15.43 and 4.01, or 15.43 at both. **M** Frank p 13 uses Bₘ/(B₀c√(1−βc)) for fuel. **U** At M corrected p 3 ⟨β₀c⟩ = 0.70 this gives ≈28.2. The two lab placements span scenarios, with no guaranteed ordering around the real profile.

**L** Mesh mean exits in helium clocks 154.717→153.504 and 297.954→282.087. **U** (twice fine minus coarse) ×0.04665 = **7.10 / 12.42 s**. I checked conversion and extrapolation only. **L** [T-376’s 1.4%](../findings/t376_helium_debt_checks.md#L38) is for another host and barrier. **U** Thermal-only cap permits arrival fractions ≤0.659 / 0.377. At half arrival the shorter case clears, the longer misses. At full arrival the extra equivalent inverse lifetimes are 1/4.683−1/τ = 0.073 / 0.133 s⁻¹. The requested T-374 radial term is absent. Radial exhaust could cover some or all of this difference. Frank gives neither helium transport rate.

**U** For all births retained to handoff, L Stix convention gives lnΛ ≈19.04, tₛ ≈7.22 s, E_c ≈1,645 keV, t_fast ≈ (7.22/3) ln[(1+(3520/1645)¹·⁵)/(1+(63/1645)¹·⁵)] = 3.40 s. Counting fast helium in the same inventory leaves 1.29 s, with equivalent added rates ≈0.64 / 0.70 s⁻¹. For partial escape subtract the mean fast time **over all births**. Do not combine the full fast debit and the thermal-only rate requirement. **M** [Frank p 18](Frank_2025_JPP91_E110_Realta_HighField_Axisymmetric_Tandem_Mirror.txt#L1056) explicitly recognises accumulation and proposes drift pumping without sizing it.

**Publish** — At Frank’s corrected operating point our axial-only model gives L 7.10 and 12.42 s for thermal helium in two assumed fields, exceeding our L 4.68 s thermal allowance if every alpha thermalises.

**Withhold** — Frank’s design has a demonstrated helium residence of L 7.10–12.42 s and requires a pump rate of L 0.073–0.133 s⁻¹ even after radial loss and fast helium are counted.

## Pacific Fusion · keep the demonstration arithmetic, drop the plant carry-over

**M** [AMPS pp 7–8, 11, 15, 25](../logs/t375_amps_paged.txt#L630) and [typeset Table 1 and following text](https://arxiv.org/html/2504.10680v1). Both 56 MA one-dimensional simulations store 80 MJ, deliver 8.3 / 8.4 MJ to Be / Al targets and yield 109 / 380 MJ. Gains 1.36 / 4.75 check. The ≈90% electrical pulse fraction is in §2.3. [Driver lines 148–149](../scripts/t375_industry_audits.py#L148) distinguish it from charger efficiency. Page 8 contemplates partial magnetic energy recapture and p 25 mentions recovery. Neither gives a recovery fraction.

**U** Facility gains = 109/80 = 1.3625 and 380/80 = 4.75. **L** Thermal efficiency 40%, blanket factor 1, ideal recharge, no recovery, no auxiliaries. **U** Available before other loads = 0.4Y−80 = **−36.4 / +72.0 MJ electric per shot**. At 80% charger efficiency subtract another 20 MJ each. Lower case needs 36.4/80 = 45.5% bank-equivalent recovery at ideal recharge, or conversion × blanket factor ≥0.734.

**M** p 15 separately scales to 65 MA, 816 MJ and **Q_f ≳ 7**. The text extraction loses the inequality. **L** [The driver](../scripts/t375_industry_audits.py#L170) keeps this scaling separate and computes no plant electricity balance. **U** At gain 7 the bank would be 816/7 ≈117 MJ and the surplus ≈210 MJ. A bank of 80 MJ implies gain 10.2, possible but unconfirmed. No unique plant balance follows.

**Publish** — The M p 15 simulated demonstration yields leave L −36.4 and +72 MJ electric per shot before other loads at L 40% conversion, unity blanket factor, ideal recharge and zero recovery.

**Withhold** — Pacific predicts L +246.4 MJ net electricity per plant shot.

## Novatron · keep controls and missing-power finding, drop the claimed volume limit

**M** [Scheffel pp 2, 6, 11–12](Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L622). [Lines 179–231](../scripts/t375_industry_audits.py#L179) have the right values. Q ≥30 is an aim. Eq. 14 uses 3nT/τ_E, Eq. 43 explicitly estimates central D–T Q ≈340 at 20 keV. Eq. 40 uses total electric plus wave barrier X. At R = 10 and X = 2.5 / 5, Eqs 41–42 print 92 / 2,200. Equal central temperatures and equal **maximum** plug/centre densities precede Eq. 45. Eq. 46 on p 12 uses electric barrier alone of 5 and plug/**throat** ratios 10 / 100, giving 2.5 / 1.9. The paper allows extra wave support and discusses electrostatic isolation on p 12.

**U** (√π/2)×1.1 ln(22) X exp(X) ≈91.8 / 2,236. Scaling M p 6 Eq. 18 Q≈0.30 by 2,236/(0.87 ln 10) gives ≈335, consistent with rounding. 1+5/(1+ln ratio) gives 2.514 / 1.892, or 50.3 / 37.8 keV for the chosen centre. The cheaper electric example is legitimate.

**L** [The driver](../scripts/t375_industry_audits.py#L215) reports the all-heating allowance at Q ≥ 30. It infers neither a plug volume nor a central electron heat leak. Relative peak densities are given. Operating profiles, plug volumes and drive costs remain open.

**Publish** — Scheffel’s confinement and temperature examples reproduce, and meeting M p 2 Q ≥30 leaves U 33.3 MW per GW fusion for all heating, with plug and wave demand unresolved.

**Withhold** — Heat transfer to the central plasma limits each Novatron plug to L 31–33% of central volume.

## TAE · keep only the conditional scale and specific data gap

**M** [Gota pp 2, 4–7, 9–10, 13](Gota_2024_NF_C2W_Norman_FRC_Overview.txt#L235). Approximate total energy 13 kJ and duration up to 40 ms are separate summaries. Eight injectors at ~140 A each, four fixed at 15 keV and four tunable 15–40 keV. Stated input ~13 MW at 15 keV and up to ~20 MW includes neutralisation. Attenuated power generally <half **electrical** power. Shine-through 15 ±5% refers to Fig. 8(a), §3.3, not §4. Fig. 8 uses upper 20% ensembles and normalised current after duct losses. **Fig. 4 explicitly pairs peak total energy with injected neutral power**, different ensembles and biases.

**U** 8×140 A×15 kV = 16.8 MW, 13/16.8 = 0.77, a nominal comparison. At 13 kJ and ≤20 MW, **W/P ≥0.65 ms**, or 1.0 ms at 13 MW. Constant maximum for 40 ms would supply 800 kJ or 61.5×W. **L** [Lines 331–340](../scripts/t375_industry_audits.py#L331) give the lower bound on W/P using injected neutral power. Absorbed power per Fig. 8(a) bin is unavailable. Neither stored energy nor injected power fixes loss power.

**Publish** — M Gota pp 5–7 relate peak stored energy to injected neutral power, with U W/P at least about 0.65 ms at M 13 kJ under the quoted M ~20 MW ceiling, and no absolute absorbed-power pairing for Fig. 8.

**Withhold** — The M 13 kJ plasma was maintained for M 40 ms with L 800 kJ of beam and replaced its energy every ≤1.53 ms.

## General Fusion · keep the ratios, drop significance and causal wording

**M** [Howard pp 2, 20, 25 Table 2](Howard_2026_NF67_026048_LM26_Compressional_Heating.txt#L865), online 2026, issue 2027. [Lines 330–365](../scripts/t375_industry_audits.py#L330) transcribe both shots correctly. LMC-9 239±57→546±100 eV at 3.50→6.38 ms, core density ×8 at 6.55 ms. LMC-11 210±53→667±134 eV at 2.49→5.47 ms, ×10 at 5.36 ms. Eq. 22 is p 52, Eq. 23 and ideal fixed-mass argument p 53. The same plasma element and matched endpoints are unverified.

**U** Temperature factors 546/239 = 2.285 and 667/210 = 3.176. Ideal factors 8²ᐟ³ = 4 and 10²ᐟ³ = 4.642 give ratios 0.571 and 0.684. Using s = √[(ΔT₀/T₀)²+(ΔT₁/T₁)²] gives 0.301 / 0.323 and ln(ideal/observed)/s = **1.86 / 1.18**, matching L with density held exact and independent log errors. Density factors of 3.45 / 5.66 would close the respective gaps. Times differ by −0.17 / +0.11 ms.

**M** [pp 22, 25, 45](Howard_2026_NF67_026048_LM26_Compressional_Heating.txt#L1720) describe moving views and symmetrised spreads including filter-thickness uncertainty, with a ~20% floor or larger inter-ratio disagreement. Independent standard errors are unsupported. [§4.5, pp 39–42](Howard_2026_NF67_026048_LM26_Compressional_Heating.txt#L1551) already models compression, Ohmic heating, exchange and transport. No observed heat-loss fraction follows from this ratio alone.

**Publish** — The measured final-to-initial electron temperature ratios are U 57% and 68% of the ideal ratios calculated from nearby core-density measurements, with unmatched sampling and timing.

**Withhold** — Howard measured electron heat leakage at L 1.86σ and 1.18σ significance.

## Further checks in priority order · U estimates, zero GPU

1. Keep the LM26 forecast descriptive. The blanket “each reproduces a control” claim also fails for TAE.
2. **L** [FuZE quadrature and tabulated neutron branch](../findings/t375_industry_audits.md#L29) complete. Keep the fixed-half-width variant separate from the printed profile.
3. For a TAE paired estimate, digitise Fig. 4(b) with its actual axis units and point spread, 35–60 lines, <1 CPU minute. Stop if normalisation or overlap prevents assignment.
4. Only for a stronger Realta claim, rerun the two placements with finite-pressure ratios and cut faces, 35–60 lines, 2–5 CPU minutes. A net residence claim still requires radial and driven exhaust inputs. No further computation warranted on the other three.
