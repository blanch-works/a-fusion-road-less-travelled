# T-386 · Five numerical checks from publication review 4

**VERIFIED for the arithmetic and the two specified model strokes.** The physical extrapolations remain **PRELIMINARY**. Each section first reproduces its parent result. The [CPU driver](../scripts/t386_review4_checks.py), [tests](../tests/test_t386_review4_checks.py) and [numerical results with input hashes](t386_review4_checks.json) give the calculation and tolerances. Line numbers for JSONL files are one-based. All gains below use the denominator specified in their own section.

## A · How far short is the FRC energy lifetime on the same loss basis?

For the 3 GW D–T ring, dividing the required total-loss lifetime by the extrapolated total-loss lifetime gives **28.10–69.41×** on the Fig. 10 law and **16.66–41.16×** on the Table III regression. Using the time allocated to one loss channel as the numerator and the same extrapolated total lifetimes as denominators gives **38.27–101.22×** and **22.69–60.02×** respectively [findings/t388_pulse_pinch_dipole.md:65–72].

| Input | Value and source |
|---|---|
| LSX hot deuterium, Z preionisation at 0.7 mTorr | External field 7.6 kG = 0.76 T, separatrix radius 14.3 cm = 0.143 m, Tᵢ + Tₑ = 1,500 eV and Tₑ = 500 eV, hence Tᵢ = 1 keV. Hoffman & Slough (1993) [Table I, lines 188–194](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L188) and [224–239](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L224), [T-138 transcription, line 36](../notes/frc_measured_corner.md#L36). |
| Energy lifetime | 63 ± 11 µs gives 52–74 µs. [Table I, lines 199–200](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L199), [T-138, line 36](../notes/frc_measured_corner.md#L36). The paper uses Eq. 4 for Table I and counts radiation in energy loss, [lines 542–564](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L542) and [908–915](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L908). |
| Size law | τ_E/(2r_s/r_c)^(3/4) ∝ (r_s/√ρᵢ)^1.97 across devices. The [Fig. 10 caption, line 839](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L839) survives OCR. The exponent comes from the [figure transcription, lines 217–220](../notes/frc_measured_corner.md#L217). For ρᵢ ∝ √(mᵢTᵢ)/B see [lines 932–934](../notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt#L932) and [T-138, lines 208–212](../notes/frc_measured_corner.md#L208). |
| Ring and transfer | 3.5 T, Tᵢ = Tₑ = 12 keV, equal D and T, radius 1.425 m. Hold r_s/r_c fixed and use 2 u for D and 2.5 u for D–T, giving mᵢTᵢ products 2 and 30 in u keV. [T-330, lines 71–73](../notes/t330_frc_line_review.md#L71) and [78](../notes/t330_frc_line_review.md#L78). |
| Energy budget | 205 MJ, 300 MW auxiliary at plasma gain 10, 597 MW alpha power, 73.8 MW bremsstrahlung, 20% reserved after radiation. Deposited fractions f = 1, 0.527, 0.363. [T-330, lines 71–73](../notes/t330_frc_line_review.md#L71). The latter two before rounding are [T-236, lines 346–347](t236_composition.json#L346), in reverse order. |

The factor is [(1.425/0.143)² (3.5/0.76) √(2/30)]^0.985 = **109.921837**. This takes 52–74 µs to **5.715936–8.134216 ms**. At steady state total loss equals absorbed input, P = 300 + 597f MW. The old allocation spends 0.8(P − 73.8) MW on one channel. Each shortfall divides 205 MJ by the corresponding power and then by the extrapolated lifetime, longest lifetime first.

| f as printed | Allocated time (s) | Allocated shortfall | Total time (s) | Total shortfall |
|---:|---:|---:|---:|---:|
| 1 | 0.311285 | 38.27–54.46× | 0.228540 | 28.10–39.98× |
| 0.527 | 0.473818 | 58.25–82.89× | 0.333540 | 41.00–58.35× |
| 0.363 | 0.578559 | 71.13–101.22× | 0.396740 | 48.77–69.41× |

**Reproduction.** Exact anchor endpoints, ±0.05 ms for 5.7–8.1 ms and ±0.5 for 38–101×. The first check caught a rounding issue. Printed 36.3% gives 0.579 s to three decimals. T-236’s 36.331132% gives 0.578316 s. Using both parent fractions recovers 0.311, 0.474 and 0.578 s within ±0.0005 s. The upper ratios then become 101.1761× and 69.3845×. Both sets give the same whole-number ranges.

**Unchecked.** Transfer from moderate-size deuterium experiments to hot D–T, fixed radius ratio and the loss partition. The ranges propagate only the anchor interval.

## B · How many T-345 rows pass with steady refuelling?

**Reproduction.** All 648 distinct [saved rows](../logs/t345/rows.jsonl) match the prescribed grid. Exactly 360 satisfy t ≤ τ_N. The archived reference used x = n⟨σv⟩t/2 and Y = (nV E_f/2)x/(1+x). It reproduces the old gains and reversal counts below. Tolerances are 10⁻¹⁰ relative on yield and gains including the no-refill gains, with 10⁻¹² absolute also allowed for heater energy divided by W. Dwell flags and counts must match exactly.

For equal species held at n/2 throughout the saved dwell, Y = (n/2)²⟨σv⟩Vt E_f. Recompute heater energy H = max(0, losses − 0.14Y) before testing Y/[W + (1−η)W_B + W_R + H] ≥ 10. The old Q_fill label still selects t. A reversal means the pass flag changes when refuelling stops. Every reversal here loses a pass.

| Recovery | Old passes → corrected | Old reversals → corrected | No-refill passes | Best eligible gain, old → corrected | Combined hardware passes |
|---:|---:|---:|---:|---:|---:|
| 99% | 120 → **138** | 74 → **92** | 46 | 17.9033 → 19.2133 | 0 |
| 90% | 21 → **24** | 21 → **24** | 0 | 11.7546 → 12.6147 | 0 |

Both review examples use N_half = 32 and Q_fill label 20. [Line 138](../logs/t345/rows.jsonl#L138) at n = 10²³ m⁻³, a = 0.15 m, β = 0.5 and η = 0.99 moves from 9.978238 to **10.708353** (5.078622 without refill). [Line 318](../logs/t345/rows.jsonl#L318) at 2×10²³ m⁻³, 0.10 m, β = 1 and η = 0.90 moves from 9.800773 to **10.517902** (5.047005 without refill). Both corrected heater debits are zero. The JSON lists every added pass.

**Consequence and limits.** More plasma gains clear 10. All still fail at least one hardware cut. The [dwell law](../scripts/t345_dense_line.py#L47), [loss model and no-refill branch](../scripts/t345_dense_line.py#L244), [reference choices](../scripts/t345_dense_line.py#L313), [cuts](../scripts/t345_dense_line.py#L347) and [reversal definition](../scripts/t345_dense_line.py#L397) stay fixed. Actual refuelling and ash removal costs remain unchecked.

## C · Where do the sealed liners reach maximum temperature and fusion power?

**Reproduction.** The [PbLi row 1296](../logs/t348/rows.jsonl#L1296) and [sodium row 1878](../logs/t348/rows.jsonl#L1878) store maximum temperature and a gain-two time based on power at the smallest sampled radius. The archive omits peak power. At the saved initial radial kinetic energies E₀ of 204.265045 and 1.684171 GJ, respectively, replaying just these two rows recovers the turn temperature, 2E₀/P_turn, maximum temperature, minimum radius, yield, gain and recovered fraction to 10⁻⁷ relative. The [parent stepper](../scripts/t348_liner_cycle.py#L180) interpolates the zero of radial velocity separately. The [gain and power definitions](../scripts/t348_liner_cycle.py#L320) apply to the whole column.

| Sealed stroke and quantity | Old turn sample | Maximum over full steps | Refined continuous maximum |
|---|---:|---:|---:|
| PbLi temperature (keV) | 26.095205 | 29.650314 | **29.650028** |
| PbLi fusion power (PW) | 2.945140 | 3.049546 | **3.049777** |
| PbLi 2E₀/P (ms) | 0.138713 | 0.133964 | 0.133954 |
| Sodium temperature (keV) | 6.022494 | 6.022494 | **6.022197** |
| Sodium fusion power (TW) | 2.481339 | 2.481339 | **2.481065** |
| Sodium 2E₀/P (ms) | 1.357470 | 1.357470 | 1.357620 |

The times in the table assume constant power at the indicated value. PbLi turns at 10.827513 ms in the archive. Refined power peaks at 10.860462 ms and temperature at 10.933960 ms. Sodium reaches both sampled maxima on the same step. The small sodium differences between columns reflect different time integration. The refined maxima occur at 1.292203 ms for power and 1.292270 ms for temperature.

The replay samples complete states only. A second calculation integrates the [same sealed equations](../scripts/t348_liner_cycle.py#L118) with continuous bremsstrahlung and conduction sinks using DOP853 to the outward crossing of the launch radius. It checks the mesh and midpoints, then refines the highest bracket of each observable separately. Tightening relative tolerance from 2×10⁻⁹ to 2×10⁻¹¹ and halving the maximum step from 0.03 to 0.015 of the saved turn time changes either maximum and integrated gain by less than 7×10⁻¹⁰ relative (limit 10⁻⁶). Absolute energy residuals divided by E₀ stay below 9×10⁻¹¹ (limit 10⁻⁷). The two schemes give Y/E₀ of 6.766007 and 6.765931 for PbLi, 0.066518 and 0.066502 for sodium. **The published sealed gains 6.77 and 0.067 survive.**

### How severe is the PbLi leakage case?

At the same launch energy the saved flux1 row gives Y/E₀ = **0.015737**, recovering 0.016 within ±0.0005. The [loss rule](../scripts/t348_liner_cycle.py#L232) reaches its 99% cap. Reconstructing δ = √(η t_turn/μ₀) with [resistivity 1.2×10⁻⁶ Ω m and K = 28 GPa](../scripts/t348_liner_cycle.py#L40) and each stroke's own minimum radius and maximum wall pressure reproduces both ratios to 10⁻¹⁰ relative.

| PbLi variant | δ (mm) | Minimum radius (mm) | δ/R_min | Peak pressure (GPa) | p_max/K |
|---|---:|---:|---:|---:|---:|
| Sealed | 101.683 | 100 | 1.01683 | 4.7225 | 0.16866 |
| flux1 | 101.342 | 0.591569 | **171.311** | 98,275.3 | **3,509.83** |

**Consequence and limits.** Label 0.016 a **capped stress case**. Both the thin diffusion estimate and the incompressible liquid assumption are far outside their useful range there. The saved leakage result supplies a sensitivity only. No new launch optimisation, leakage integration or compressible-fluid model was used.

## D · How much gain comes from field recovery alone, and how much burn does a pressure limit permit?

**Reproduction.** Reconstructing the [two saved piston runs](../logs/t352/p12.json) at zero recovery and 90% joint recovery matches the stored gains to 10⁻¹⁰ relative. All energies refer to one [half-column per unit area](../scripts/t352_pulse_batch.py#L315), in J/m². The [field increments and final field](../scripts/t352_pulse_batch.py#L411) telescope. The debit is E₀ + KE_in − η_K KE_out + (1−η_B)(p₀L₀f_B/2 + E_WBpos). Hold η_B = 0.9 and set η_K = 0.

| T-352 A8 run | Zero recovery | Old 90% joint | 90% field alone |
|---|---:|---:|---:|
| Reference | 8.968552 | 16.217759 | **15.141174** |
| Heavy20 | 8.366542 | 14.575381 | **14.524439** |

Both field-only upper cases remain above 10. Heavy20 rounds to **14.52** at two decimals. These are full-trajectory figures. The separate burn-through calculation and the feasibility of recovering field energy remain unchecked here.

For [C1 at 300 MPa over 5 ms](../logs/t352/p01c1.json), recompute x = ptG max(⟨σv⟩/T)/(4 × joules per keV) using the [saved maximum with T in keV](../scripts/t352_pulse_batch.py#L156). The old fixed-volume burn is x/(1+x). A pressure limit bounds the instantaneous reaction rate per remaining fuel particle, giving 1 − exp(−x). The exponent, old burn and saved exponential column agree to 10⁻¹⁰ relative.

| Reactivity factor G | Old fixed volume | Pressure-only ceiling | Increase (percentage points) |
|---:|---:|---:|---:|
| 1 | 5.030561% | **5.159183%** | 0.128622 |
| 1.5 | 7.360699% | **7.638085%** | 0.277386 |

Both stay below 10% burn. Sustaining the optimum temperature and pressure is unchecked.

## E · What fraction of the whole alpha birth energy can reach ions?

**Reproduction.** At the [displayed T-355 B26 point](../logs/t355/b26.json), E_F = 30 keV, nₑ = 2.4644714×10³⁴ m⁻³ and Tᵢ = 300 keV. Re-evaluating the [original stopping integral](../scripts/t355_council18_screens.py#L730) reproduces all three shares to 10⁻¹⁰ relative. The integration ends at 1.8 Tᵢ = 540 keV, so its denominator covers 2,360 keV of a 2,900 keV birth. For old share s the endpoints are 2,360s/2,900 and (2,360s + 540)/2,900.

| Electron stopping multiplier | Old share over integrated interval | Residual all to electrons | Residual all to ions |
|---:|---:|---:|---:|
| 1.00 | 0.516005 | 0.419922 | 0.606129 |
| 0.85 | 0.553839 | 0.450710 | 0.636917 |
| 0.70 | 0.598313 | 0.486903 | **0.673110** |

Even the most favourable endpoint falls short of the [0.8 requirement](../scripts/t355_council18_screens.py#L769). Stopping below the cutoff, calibration of the rates and other density or temperature points remain unchecked.

## Execution

Rule W CPU slot only. The successful driver recorded 5.094 CPU seconds including imports. All **11 tests passed** in 5.15 s of pytest elapsed time. The launcher recorded 1.551 s for the initial rounding stop, 5.626 s for the successful driver and 6.109 s for tests, **13.286 s of occupied slot time** excluding the queue. The first stop and tests have elapsed times only. No parent source, result or publication file was changed.
