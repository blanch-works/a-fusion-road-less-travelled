# T-387 · First contact on the shallow plug and RF anchor phase

**Scope.** Two saved-checkpoint checks from [review 5](../publication_draft/audit/code_review_5_contact_anchor_waves.md), checks 1 and 3. The [driver](../scripts/t387_review5_checks.py) evaluates the ten frozen T-364 roots and the T-346 radial paths. It performs no dispersion search. The [results](t387_review5_checks.json) include the input hashes, identities, work, both meshes and controls. The chair’s forecasts are in [the lab record](../records/LAB_RECORD.md) under T-387.

## A · Does the W2 return score clear 0.88 after correcting the line list?

**VERIFIED for this discrete screen.** The old six gave **0.795971**. The corrected six give **0.744634**, a miss by 0.135366 on the fine grid. Crediting both lines with unresolved absorption gives **0.795972**, still short by 0.084028. The miss survives on both grids. This is the chair’s 40% outcome. The leading forecast of a crossing missed.

T-364’s A7_x2 case uses 1.25 T, a 300 m packet, 45 keV electrons, a fast fraction of 0.02364807, and a two-face escape mask with ratios 20 and 3.07 and a 60 kV plug. Charge two gives a 120 keV potential step. The inherited mark is 0.88. The score is the share of isotropic births leaving at ≥150 keV, granting immediate exit at full particle energy on first contact. “Funded” means that the line’s growth covers the modelled leakage. The return case admits lines requiring externally returned wave energy.

**Replay first.** The old return set, filtered funded set, both funded lines and all ten lines reproduced 0.79597112, 0.64874310, 0.92127222 and 0.97809990 within 10⁻⁶ before scoring new selections. All 24 underlying upper scores matched the archive exactly. The calibrated slowing clock in the screen is 3.253433 s. Its input integral is 3.208253 s.

**Membership.** IDs are ωᵣ/Ωα rounded to eight decimals. A star marks the sole funded line passing the local cuts.

| Lines | IDs | Old | Zero handled explicitly | Corrected |
|---|---|:---:|:---:|:---:|
| Common | 1.03205376, 2.08326168, 3.14490376, 3.09406880★ | yes | yes | yes |
| Archived fuel share exactly zero | 1.05133666, 4.16462186 | no | yes | yes |
| Absorption unresolved | 1.01896935, 3.05667552 | yes | yes | no |
| Fail local cuts | 1.01970573, 3.05868739 | no | no | no |
| Total (requiring return) | | 6 (5) | 8 (7) | 6 (5) |

The selector tests each line’s fractions of **positive local D, T and electron dissipation**. It requires electron share ≥65% and fuel share <20%. The two fractions sum to one for resolved absorption, so together they require >80% electrons. The cases (1,0), (0.8,0.2) and (missing,missing) returned true, false and false. The old fallback replaced valid zero fuel absorption with unity. The corrected screen still makes no measurement of total delivered power or a mixture of lines.

At each saved complex root the driver recovers the unit polarisation e. It projects the dissipative tensor at the real frequency, Pₛ = ωᵣ e†[(Qₛ − Qₛ†)/(2i)]e, before clipping the background contributions to positive work. A total smaller than 10⁻¹⁴ of the absolute alpha drive leaves the shares undefined. Both flagged lines have parallel phase speed 1.813c. The electron Landau pole is outside the implemented distribution’s support. The nearest nonzero cyclotron harmonics have absolute ζ above 15,459 and 5,150 respectively, with exp(−ζ²) zero at working precision. The independent residue check and tensor projection both give zero electron work. The old electron fractions 0.999756 and 0.941176 came from near-zero denominators. The remaining positive totals are 3.70 × 10⁻²⁴ and 4.75 × 10⁻²⁴ of drive. All other shares agree within 10⁻⁵ absolute. Both unresolved lines remain in the unfiltered controls.

| Return set | Grid | Base | Doubled | Sidelobe stress | Padded | Against 0.88 |
|---|---:|---:|---:|---:|---:|---|
| Old six | 160² | 0.618932 | 0.774689 | 0.972231 | 0.796497 | below |
| Old six | 320² | 0.617684 | 0.774163 | 0.974039 | 0.795971 | below |
| Zero fixed, also optimistic eight | 160² | 0.618932 | 0.774689 | 0.972231 | 0.796498 | below |
| Zero fixed, also optimistic eight | 320² | 0.617684 | 0.774163 | 0.974040 | 0.795972 | below |
| Corrected six | 160² | 0.618932 | 0.724051 | 0.894604 | 0.745848 | below |
| Corrected six | 320² | 0.617684 | 0.722837 | 0.896401 | 0.744634 | below |

T-358’s published rule takes the higher of base and double on the fine grid, plus 0.02 and the largest absolute 160²→320² change across **all three** variants. The 160² comparison applies that same allowance to the coarse score. The stress supplies the largest shifts of 0.001808, 0.001809 and 0.001797 respectively. Its absolute level is excluded under the existing W2 rule. The corresponding padded shifts are 0.000526, 0.000526 and 0.001214. Both corrected margins exceed the largest shift by a wide margin.

Adding the two zero-fuel lines leaves both ordinary contact masks unchanged. These are nested unions and the cell counts agree at both widths and resolutions. Only the stress drift moves the padded result, by 0.00000128. Excluding the two unresolved lines reduces the doubled-width 320² contact count from 36,837 to 32,988 and the raw doubled score by 0.05133. That change determines the correction.

**Unchecked.** The result is conditional on the frozen lines, widths, transport, leakage and per-line cuts. No extra wavelengths, new damping model, successive encounters, external return hardware or delivered heating were tested. The grid shift is an empirical allowance. The stress score by itself exceeds 0.88 on all three lists.

## B · Do the RF anchor rows survive phase alignment?

**VERIFIED for the saved paths.** All **18** original conditional passes survive with precisely the same identities, 13 closed and five open. No row, individual entry or restoring sign changes classification after alignment. The chair’s 75% forecast hit. The two minimum-input passing entries at external Q = 10⁶ keep their original powers within 0.01 MW. The original interpolator is sensitive to arbitrary vector signs.

The comparison uses the T-349 all-species force on 135 rows with hot-wave entries. There are 434 scored entries, 90 restoring. Eight more entries have insufficient saved vectors and retain their archived status. A row passes when any of its entries passes. For each coarse and fine chain in increasing radius, set z = eᵢ†eᵢ₊₁ and multiply the next vector by conjugate(z)/abs(z) before interpolating. This changes neither its norm nor its circular intensities. Near-zero overlaps would stop the check. The smallest magnitude was 0.917646 across 246 paths. Twelve stored adjacent overlaps had nonpositive real part. After alignment all were positive with maximum absolute imaginary part 1.52 × 10⁻³² or less.

| Input to the interpolator | Closed passes | Open passes | Closed leader MW | Open leader MW |
|---|---:|---:|---:|---:|
| Stored vectors | 13 | 5 | 126.079 | 314.297 |
| Alternate signs, unaligned control | 17 | 7 | 120.609 | 303.531 |
| Stored then aligned | 13 | 5 | 126.079 | 314.297 |
| Alternate signs then aligned | 13 | 5 | 126.079 | 314.297 |

For a constant unit vector, flipping the sign of the second node collapses the interpolated midpoint norm from one to zero. Alignment restores one within 10⁻¹². On the saved paths, changing signs before alignment produced identical aligned slip power, peak quiver and excursion on both meshes (relative tolerance 10⁻⁸). Compared with the stored calculation, alignment changed these quantities by at most 4.38%, 0.795% and 3.88 × 10⁻¹⁶ relative respectively. The unaligned control changed slip by up to 67.63%. The force uses intensities at nodes and kept its sign throughout.

**Row identities.** Each cell lists q = ω/ΩD for the passing rows with the given host, density and falling intensity g = 1 − xˢ. No rising envelope passes.

| Host | Density | s = 2 | s = 8 | s = 16 | s = 32 |
|---|---|---|---|---|---|
| Closed | 1 − x⁴ | — | 0.90, 0.95 | 0.90, 0.95 | 0.90, 0.95 |
| Closed | Sharp | — | 0.90, 0.95 | 0.90, 0.95 | 0.857, 0.90, 0.95 |
| Open | Sharp | — | 0.95 | 0.90, 0.95 | 0.90, 0.95 |
| Open | 1 − x⁴ | — | — | — | — |

Both leaders have sharp density, s = 32, q = 0.95, k∥ = 0.05 m⁻¹ and uniform field. The power includes real losses plus ωU/Qext. Their minimum external Q for 100 MW is 1,284,283.44 closed and 3,559,226.76 open. The 100 MW test allows Qext up to 10⁸, so conditional passes can exceed 100 MW at 10⁶. The remaining gates use the original transmission requirement, ion quiver ≤0.5, excursion <0.1a/s and ≤10% change under refinement.

Only the deliberately unaligned alternating-sign control changed classifications. Twelve individual entries changed and six extra rows passed. They were closed smooth (s,q) = (2,0.90), closed sharp (2,0.90), (8,0.857), (16,0.857), and open sharp (8,0.90), (32,0.857). These additions disappear when the sign-flipped chains are aligned.

**Unchecked.** The preserved identities apply to the archived radial paths and assumed envelopes. Branch discovery, unavailable vectors, measured external Q, the cost of imposing the fields and the physical stability of a machine remain outside this check. Future interpolation needs consistent vector phase. The original drivers are unchanged.

## Verification and cost

The [targeted tests](../tests/test_t387_review5_checks.py) passed, 17 of 17. They include a lossless Hermitian tensor, a signed rank-one dissipative tensor, phase rotation and orthogonality, direct padding, exact ID comparisons and an independent minimum over the passing powers. The main run used 104.92 CPU s through completion (104.91 s at the JSON snapshot). A preflight stopped before any grid when the new check compared the calibrated clock with the raw integral. The corrected check verifies both separately. The launcher recorded 1.792 wall s for that start and 2.560 and 2.556 wall s for the initial and expanded tests. Their separate CPU times were unmetered. Even charging eight logical CPUs for every second of those three jobs gives less than 161 CPU s including the measured main run, within the 480 CPU s cap. No GPU was used.
