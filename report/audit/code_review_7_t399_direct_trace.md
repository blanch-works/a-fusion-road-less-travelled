# Independent review of T-399 · Direct alpha losses in the 15 T straight throat

**Prior exposure.** None to T-395, T-398 or T-399 before the assignment. I had no hand in their design, code or scoring. The brief supplied the result, the proposed explanation and the earlier comparison. I read the house review, project records, specifications, code, tests and saved results afterwards. This is an independent technical review with CPU checks of the archives.

**Advice to the chair.** The hot-loss miss stands with high confidence for the specified guiding-centre model. I get **10.58313 and 10.52830 against 10** after the frozen allowance for sampling error. All 279 coarse and 275 fine hits from the other births finish in the curved connectors. The analytic tube map confirms every production wall flag. Halving the step moves the non-well loss by 0.045 point. I found no error in the push, scattering rate, sampling or score capable of explaining away the miss. Total retention against 85% stays open.

**Correct the headcount and the margin.** One surviving birth near the end of a leg-side ramp was filed in the connector well. There are 697 births trapped between the throats by the simple geometric and pitch test, 698 by the frozen archive flag. The energy split stands to every digit. The fine decision can be lost by removing **46** high-energy hits. The 1.5-point figure in the brief answers a different question about the raw mean. The biggest limitation is path identity. Only 161 other-birth hits are common to both steps. Publish the aggregate decision and describe the wall as first gyro-envelope contact.

## Verdict table

D = independently derived or recalculated, R = checked by reading the implementation and records, W = wrong as printed in the named source, S = suspect, ? = unchecked. Each numbered row counts once. U marks estimates, hand calculations and proposed checks. Points are percentages of all 8,192 birth energies. Signed changes are the stated intervention minus the reported value, or coarse minus fine where indicated. A zero means no effect of the specific issue on this score.

| Item | Class | Effect on W_hot in points | Evidence or settling check |
|---|:---:|---|---|
| 01 · Observed 38 ms hot energy and lower limits | D | 11.71562 / 11.65852, change 0 | Rebuilt from all four state files and the common birth archive. §1 |
| 02 · Brief and D79 margin of 1.5–1.7 to lose the call | W | 0 to the score. As little as −0.56227 on fine suffices in a deletion test | Recompute the SE as each hit is removed. §1 |
| 03 · Equal weighting, profile, signed pitches and disjoint blocks | D | 0. Substituting 8.29% as an illustrative well weight gives −0.221 / −0.221 | Archive regenerated, source and cohort checks. §2 |
| 04 · Dossier 08 line 17, 698 born trapped between the throats | W | 0 to both subtotals. −1 birth in that group | Row 23638 survives both steps. §2, check 1 |
| 05 · Assignment's “694 … lost promptly” if read as by 1 ms | W | 0 at 38 ms. U about −0.024 if limited to the first ms for those births | 692 by 1 ms, 694 by 38 ms on coarse. Use the actual horizon. §2 |
| 06 · Physical radius plus gyroradius at stored production endpoints | D | 0 reclassified | Analytic map versus device outputs. §3 |
| 07 · First contact, timing and energy within a step | R | An unseen graze can delay or lose a hit. Removing net orbit drift at fixed hits gives +0.000006 / +0.0000002 | Step order, endpoint overshoots, checks 2 and 4. §3 |
| 08 · Field map, mirror force and magnetic drifts | D | 0 sign, metric or scale correction found | Coordinate derivation and invariants. §4 |
| 09 · T-395 collisionless, frozen and homogeneous controls | R | No detected contribution. The 1 ms hot shift was +0.04571 | Archived gates. §4–5 |
| 10 · Local slowing, pitch variance and Itô terms | D | 0 factor correction. Peak birth pitch rate 0.14548 s⁻¹ | Two rate evaluations and vector expansion. §5, check 3 |
| 11 · Random streams, counters, compaction and restart | R | 0 reuse fault found. Paired noise makes the two scores dependent | Counter construction and byte controls. §5 |
| 12 · Correlated positive energy residuals | D | Replacing hit energies by their heat-ledger estimates gives +0.00189 / +0.00834 | Split by terminal status. §6 |
| 13 · Above-birth energy at loss | D | Clipping to birth costs −0.00702 / −0.00548 | Clipped lower limits 10.57681 / 10.52336. §6 |
| 14 · Stopping rule, standard errors and confirmation | D | 0. Nominal false-miss ceiling 1.327% under the stated approximation | Frozen ten-look rule. §1 |
| 15 · Step sensitivity of reported means | D | +0.05709 ± 0.17606 at 38 ms | Paired differences, including zeros. §7 |
| 16 · Limit as the time step tends to zero | ? | Unknown sign. U linear extension from fine gives −0.05709 | Two steps cannot measure order. §7, check 4 |
| 17 · Transfer to phase-resolved impacts and full orbits | ? | Envelope tends to count early. Net physical correction unknown | T-347 delay comparison and ordering estimates. §3–4, check 2 for the wall proxy only |
| 18 · Regression coverage | R | 0 direct effect. Row 23638 escapes the tests | 25 CPU passes and eight GPU skips. §8 |

## 1. Decision from the saved rows

I reviewed the source at `3bc4ec1` and the run identified by `287726f052b7`. The [ledger recalculation](../../logs/code_review_7/ledger.py) checks the manifest identity, 23 distinct source/input hashes excluding the evolving note, all four state hashes, checkpoint identities and counters, stage nesting and final file equality. The verdict hash matches the result. The original brief, plan, tested driver, paired gate, call and confirmation are in order at `15e051c`, `cc9effb`, `7cef479`, `9bc5e57`, `998785d`, `f8fb2b7`. See notes/t390_t392_reopening_tests.md:88–103,131–176, findings/t399_capped_trace.md:86–96 and scripts/t399_capped_trace.py:139–167,216–291. References below to driver filenames are under scripts/. Review logs are under logs/code_review_7/.

For one birth let e = 100 E/3520, E in keV. On first wall status x = e and h = x if E ≥ 1000. Else the corresponding variable is zero. For a live birth l = e and c = max(100,e). Both vanish at wall or handoff. A wall above birth contributes its actual energy. A later gain can exceed c. Only the measured losses enter the T-399 miss rule. The well and previous-cold flags enter summaries alone. See t398_capped_trace.py:93–150,161–219 and t399_capped_trace.py:74–106,187–193.

For each column the SE is √[Σ(xᵢ − mean)² / (8192 × 8191)]. Each lower limit is the mean minus 3.21 SE. From terminal counters and energies I recover the 19 ms coarse wall score as well as the 38 ms scores. No lost path can change again. The 19 ms live ledger survives as a summary. I could independently reconstruct live energies only at the final horizons. The [checkpoint table](../../findings/t399_capped_trace.md#L13-L15) agrees.

| Sample | Hits | W = W_hot ± SE | Lower | L | C |
|---|---:|---:|---:|---:|---:|
| 19 ms coarse | 854 | 10.37811 ± 0.33617 | 9.29900 | 84.74228 | 89.61576 |
| 38 ms coarse | 973 | 11.71562 ± 0.35280 | 10.58313 | 78.82022 | 88.12987 |
| 38 ms fine | 968 | 11.65852 ± 0.35209 | 10.52830 | 78.87084 | 88.19021 |

The look depths are 2,475,477 and 4,950,954 with confirmation at 9,901,908. Rounding up extends the second horizon by 4.65 ns. The latest coarse loss was at 37.83124 ms and the latest fine loss at 37.60214 ms. Neither count depends on rounding. No handoffs. The smallest wall energies were 2.750 and 2.789 MeV. The history observer guards against missing a cold step by shortening the batch, replaying one step if its bound fails. Its recorded prior-cold flags are all zero. Threshold history has no vote in h.

At each of at most ten coarse horizons either lower limit must strictly exceed its own mark, 10 hot or 15 total. Two coarse looks used four comparisons. Confirmation requires a shared crossing at double depth. The probability of a false call under the coarse null is at most the sum over the twenty possible coarse comparisons, nominally 20 Φ(−3.21) = 0.0132735. The requirement of confirmation can only reduce that event. This uses a normal approximation with estimated SE, with skewness 2.36–2.37 and about 970 positives. Treat the percentage as nominal. There is one production sample. The observed cumulative losses are monotone. The estimated lower limits need no such property. See findings/t398_capped_trace.md:36–44,99–103 and findings/t399_capped_trace.md:17,43–50.

**How far the call can move.** U 10 − 8.47035 = 1.52965 points is the raw gap. Holding labels fixed and multiplying every non-well energy contribution by a common factor, the crossing occurs at 2.60795 points on coarse and 2.62226 on fine, drops of 19.64% and 18.06%. Scaling just the well contributions takes drops of 7.62% and 6.92%. These are stress tests. Deleting the highest-energy non-well hits first takes 50 coarse or 46 fine to fail, the lowest first 56 or 51. Deleting the highest-energy well hits takes 50 or 46. Either arm losing the crossing defeats confirmation at this horizon. A changed coarse result could have led to a later look. See [logs/code_review_7/ledger.log:30–74](../../logs/code_review_7/ledger.log#L30).

## 2. Births and the misplaced label

T-347 samples s uniformly around the 358.75535 m axis, X uniformly in the disc by radius a√U and uniform azimuth, then accepts with probability 0.6 g₃ [1 − (|X|/a)⁴]² / 1.1. Here a = 0.50423637 m in flux coordinates. The volume element is g₃ ds d²X. At fixed composition and temperature the fusion source is proportional to n_D n_T, hence the square. The random pitch cosine is uniform on [−1,1] independent of acceptance. Each retained birth carries the same initial energy and has unit sampling weight. The stored sample has one signed pitch per row. The sign-paired, deliberately selected classes used in T-347's separate tracer controls never enter this average. See t347_straight_throat.py:350–433,438–460, t307_alpha_band.py:60–68,272–279 and t293_orbits.py:577–589.

With host seed 3072000 the uncached sampler reproduces every s, X₁, X₂, ξ and λ of the 65,536 rows. The separate rejection calculation using the analytic host metric also reproduces β and the accepted rows exactly. Maximum proposed weight before division by 1.1 was 1.00000 to five decimals. In production 4,061 pitches are positive, mean ξ = −0.00910, mean ξ² = 0.33290. T-395 reads the first four columns, builds v∥ = vξ and M = v²(1−ξ²)/(2B), and T-399 slices the prefix at zero-based rows [8192,16384) for validation or [16384,24576) for production and confirmation. Counters use positions within each block. Fresh means disjoint for the long direct test. T-347 and T-395 had already used this archive. T-347's 8.25% sample share therefore shares input with T-399. See t395_direct_slowing.py:314–336, t399_capped_trace.py:36–61,127–136 and [logs/code_review_7/map.log:95–127](../../logs/code_review_7/map.log#L95).

**Geometric check.** In the region between the two 25 T plateaus, an isotropic pitch sees a trapped fraction √max(0,1−β/5), β = B/(5 T). Integrating with the same physical source weight but integrating out pitch gives 8.27264% on two tensor grids (750 × 6 × 8 and 1500 × 8 × 12, half the axis by symmetry). T-347's full access-barrier quadrature gives 8.28843% including small local pockets (t347_straight_throat.py:248–331 and logs/t347/prep/tables_15.json). The archive flag gives 5,408/65,536 = 8.25195%. U a binomial SE at 8.29% on 8,192 is 0.305 point. 8.5205% is about 0.76 SE high. Reweighting the two observed conditional means to 8.29% gives 11.49465 / 11.43776 points. This is a sensitivity calculation only.

**One demonstrably wrong connector label.** There are 1,139 production births geographically between the plateaus, 697 satisfying λ = (1−ξ²)/β > 0.2 there. The frozen λ > 1/H flag adds one. Row 23638 has s = 137.37410546 m, 3.57 mm inside the leg-side ramp end at 137.37767412 m. The access grid uses 20 mm midpoint panels. Beyond the last midpoint, the missing right barrier defaults to **1** instead of the leg value **0.6** (t347_straight_throat.py:220–227,377–395). With β ≈ 0.6 and ξ = 0.54238, U λ ≈ 1.176. It clears that side into the 3 T leg. H = 1 invents a barrier. The fallback for a missing left barrier has the same defect. The flag disagrees with the simple connector test on 12 of 65,536 births, all on flanks. I established this specific cause for the single production discrepancy.

Row 23638 remains live on both meshes. Report **694 of 697 and 279 of 7,495** on coarse for this geometric definition, **693 and 275** on fine. Alternatively keep the frozen counts and explicitly call them archive flags, identifying the extra survivor. The count of 698 is correct for that flag. The erroneous interpretation is in findings/t399_capped_trace.md:23–30 and publication_draft/dossiers/08_figure_eight.md:17. No code in the push reads H. The brief's “promptly” needs a time. Both meshes lose 664 flagged well births by 0.2 ms and 692 by 1 ms. The last coarse one hits at 34.49424 ms. The dossier's 38 ms timing is sound.

With either labelling, the well and other contributions at 38 ms are **8.47035 + 3.24527** points on coarse and **8.45830 + 3.20023** on fine. The 19 ms coarse split was 8.45830 + 1.91981. The second interval added 0.01205 and 1.32546 points respectively. See findings/t399_capped_trace.json:197–198,264–265,327–328,394–395 and [logs/code_review_7/ledger.log:35–56](../../logs/code_review_7/ledger.log#L35).

## 3. What hits the wall

The wall is a 1 m circular tube around the local three-dimensional axis. The code uses |x|, the **physical** perpendicular offset of the guiding centre from that axis, plus ρ = √(2MB)/[(q/m)B]. It uses |X| for plasma density. Interchanging these radii would be a serious error. On coarse, the smallest |X| at an other-birth wall hit is 1.648 m. At the crossing the two straight axes are at +2.5 and −2.5 m, leaving 3 m between the wall surfaces. The local frame is right handed and periodic, the curvature radius at least 10 m. The orbit follows its continuous s coordinate. Only field lookup wraps s. There is no nearest-branch selection or projection onto the plan view. See t292_geometry.py:179–215,233–257,305–332, findings/t292_geometry.json:102249–102282 and t293_orbits.py:138–212.

The push tests the initial envelope and every RK4 endpoint. If the endpoint reaches the wall, the timestamp is linearly interpolated between the two envelope values. The saved state and energy belong to the endpoint before the next collision. The orbit is magnetostatic with zero electric field, so exact kinetic energy is constant over this substep. A kick inside the plasma would also be tested immediately, ahead of handoff. Every archived production hit has |X| ≥ 1.641 m, well outside the kick region. No intra-step search catches a touch followed by a retreat below 1 m between samples. That can delay or miss an event, with a later change in energy of either sign. See t395_direct_slowing.py:182–278. This differs from the old control which records envelope time and continues to centre impact or its horizon (t293_orbits.py:345–350).

| Stored endpoints | Coarse | Fine |
|---|---:|---:|
| Well hits in S pieces / horizontal arcs / down-ramp | 249 / 444 / 1 | 249 / 443 / 1 |
| Other hits in S pieces / horizontal arcs / elsewhere | 154 / 125 / 0 | 141 / 134 / 0 |
| Other-hit field, T | 13.656–15.315 | 13.660–15.277 |
| Other-hit ρ, mm | 12.58–14.71 | 12.88–14.61 |
| Maximum envelope overshoot, mm | 3.721 | 1.701 |
| Maximum live envelope, m | 0.92429 | 0.92004 |
| Centre already at 1 m | 0 | 0 |

Using T-292's analytic host metric with T-347's profile, I rebuilt B, ρ, |x| and E from s, X, v∥, M for both production files. Maximum discrepancies were 2.06 × 10⁻¹¹ m in envelope and 1.51 × 10⁻⁷ keV in energy. All 16,384 terminal labels agree. The smallest positive overshoot is 1.89 × 10⁻⁸ m. This rules out a terminal coordinate mix-up. Prior unsaved steps remain a code check. See [logs/code_review_7/map.log:129–157](../../logs/code_review_7/map.log#L129).

The envelope assumes immediate access to the most outward phase. A particular spiral can arrive later or miss a grazing event. U at the maximum measured tilt sine 0.0642 and ρ ≤ 18.67 mm, the loss of radial reach from projecting the gyro-circle onto the radial direction at fixed centre is at most ρ[1−√(1−0.0642²)] ≈ 0.039 mm. Phase timing adds uncertainty. In the existing 3.5 MeV T-347 fixed-speed traces all 719 envelope hits also reached centre impact by 1 ms, including all 206 near-face hits. Median near-face delays were 0.86 and 0.85 µs, maximum over all classes 15.69 µs ([logs/code_review_7/map.log:90–94](../../logs/code_review_7/map.log#L90)). U the last T-399 hit is over 168 µs before the cut. This makes a 46-hit timing excess unlikely. The two decks and collision laws differ. The saved T-399 hits alone cannot settle phase-resolved contact.

## 4. Magnetic field and guiding-centre dynamics

I use the standard first-order guiding-centre one-form and the Maxwellian collision moments in §5 from memory. The following reductions check the implementation directly. No outside sources were consulted.

The two 84 m flat legs are at 3 T. Each approach rises over 8 m to 25 T, holds for 2 m and falls over 6 m to the curved 15 T connector. On a ramp ln(b/b₀) = ln(B_hi/B_lo) F(u), F′ = 8 sin⁴(πu)/3. Reversing u reverses odd derivatives. T-347 rescales each kth derivative by the kth power of the inverse length ratio, then differentiates the exponential. The field ratio b is relative to **5 T**, including on the 3 T legs. T-292's vertical S has κ₂ = −θ′, the horizontal arc κ₁ = φ′, consistent with the tangent and Bishop frame. The sharp arc length is 10(π+2α), with 1.5 m smoothing support added at each end. See t292_geometry.py:56–88,132–149,154–175,233–285 and t347_straight_throat.py:110–215.

Write U = X/√b, c = 3κ²/64 + b″/(16b). The map is x = U(1−κ·U/4+cU²) − κU²/8. Its transverse derivative with respect to U is the scalar bracket times I, minus (Uκᵀ + κUᵀ)/4, plus 2cUUᵀ. Divide by √b to get J = ∂x/∂X. At fixed X, U′ = −b′U/(2b) and c′ = 3κ·κ′/32 + (b‴/b − b″b′/b²)/16. This yields the coded xₛ. The axial basis vector is rₛ = (1−κ·x)t + e·xₛ. Thus g₃ = (1−κ·x) det J, G = |rₛ|, B vector = B_L rₛ/g₃ and magnitude B = B_L G/g₃. The only contravariant flux density is g₃ Bˢ = B_L, giving zero divergence in the analytic map. The unit covector is ℓ = (G, Jᵀxₛ/G). T-293 interpolates eight axial channels by periodic cubic Hermite at about 1 cm. T-395 differences the mapped strength and covector with ±20 μm in each coordinate at all four RK stages. The 3-D tariff interpolant and mixed kick of T-395 are absent from production.

Let α_q = q/m > 0, v = v∥, U_m = MB. Varying (α_q A + v b̂)·dR − (v²/2 + U_m)dt at fixed M gives B⋆ = B vector + v curl b̂ / α_q and B⋆∥ = ℓᵢ B⋆ⁱ. In the oriented (s,X₁,X₂) basis,

- B⋆ⁱ = [B_L δⁱₛ + v εⁱʲᵏ ∂ⱼℓₖ / α_q] / g₃.
- ẏⁱ = [v B⋆ⁱ + εⁱʲᵏ ℓⱼ ∂ₖU_m / (α_q g₃)] / B⋆∥.
- v̇ = −B⋆ⁱ ∂ᵢU_m / B⋆∥.

Expanding the perpendicular velocity gives b̂ × (v²κ_field + M∇B)/(α_q B). The leading acceleration is −M b̂·∇B, correctly decelerating positive v into a rising field. B⋆ has units T, M has m² s⁻² T⁻¹, velocity m/s and acceleration m/s². The cross term vanishes against ∇U_m and the B⋆ terms cancel in d(v²/2+MB)/dt. The collisionless push carries M unchanged. These are the signs and metric factors in t293_orbits.py:224–269 and t395_direct_slowing.py:116–172. The latter fixes contraction order after two failed exact replays. It preserves the equations.

The T-395 controls report unchanged M and peak relative kinetic drift 1.94 × 10⁻⁷ over 256 births up to 32,768 steps. The repaired fixed-speed counts match all 40 archived totals, including 44/51 and 66/79 held-out at the two horizons. These test inheritance of T-293. The 1 ms mesh test had 185/184 hits, hot shift +0.04571 ± 0.07910. See findings/t395_direct_slowing.md:32–89 and its JSON:974–1215. The long-run peak monitors record the maximum absolute **cumulative signed** drift on each path. They cannot bound trajectory error near a trapping boundary.

**Ordering.** U v₀ = 13.029 Mm/s gives v₀/Ω ≈ 90, 18 and 11 mm at 3, 15 and 25 T. The straight 3 T interior has zero field gradient. The most rapid on-axis logarithmic rise is 0.707 m⁻¹. A finite plasma grid on the up-ramp gave maxima 0.0325 and 0.0231 for (v₀/Ω)|∇ln B| and (v₀/Ω)‖∇b̂‖_F. The down-ramp gave 0.00331 and 0.00234. At the **actual non-well contact endpoints**, both measures are below 0.0032. These use physical gradients with the basis rotation included. The local expansion looks sound. Long-time trapping is more delicate. The other-birth median terminal λ is 0.200493 / 0.200432 against nominal 0.2, and 277/279 and 271/275 are above it. Small shifts in turning or pitch can move a path either way. Endpoints alone cannot identify prior bounces. Initialising births at guiding centres, neglecting collision-induced centre shifts and omitting higher-order orbit terms have no demonstrated net sign. The local estimates cannot certify a physical loss fraction to half a point.

## 5. Collision operator and random numbers

At the common 30 keV temperature set v★² = 2T/mα, u = speed/v★, y = u², rⱼ = mⱼ/mα, z = rⱼ y. For an isotropic Maxwellian the enclosed velocity fraction is P = erf(√z) − 2√(z/π) exp(−z). The test-particle drag rate in units of 1/τ★ is (1+1/rⱼ) wⱼ P/u³. The longitudinal variance is wⱼ P/(zu) and the trace of the diffusion tensor is 2wⱼ erf(√z)/u. Subtracting the longitudinal variance and dividing the remainder between the two transverse directions gives, per species,

- Cⱼ = wⱼ P/(rⱼ u³), Aⱼ = (1+rⱼ) Cⱼ, Bⱼ = wⱼ erf(√z)/u − Cⱼ/2.
- w = (1, ½, ½) for e, D, T. The alpha charge square is already in τ★ = 4π ε₀² mα² v★³/(n_pk Zα² e⁴ lnΛ), with Zα = 2, lnΛ = 20, n_pk = 2.44 × 10²⁰ m⁻³.
- τ★ = 5.884565 ms. The local dimensionless step δ = Δt max(0,1−(|X|/a)⁴)/τ★ applies density once. The orbits use 4.001506 u for the alpha mass and the bath constants 4.0015 u. U the relative mass difference is 1.5 × 10⁻⁶.

This agrees with t276_alpha.py:48–83,88–105,267–269, t297_alpha_te.py:91–140,251–288, t307_alpha_band.py:60–64, t307_calibrate.py:53–57,92–97 and t395_direct_slowing.py:37–44,87–112,234–254. For example replacing exp(−zt²) by its power series in the Maxwellian integral gives the coded denominators 2k+3 for P and 2k+1 for erf. Aggregate and individual tables are FP32, resolution 1/1024 in u. The state and sums are FP64. Against T-297's separate physical-rate quadrature, linear interpolation of the stored table differs by <5 × 10⁻⁸ relative at 1 and 3.52 MeV ([logs/code_review_7/map.log:158–160](../../logs/code_review_7/map.log#L158)). This comparison used host interpolation.

The time step is 7.6753 or 3.8376 ns, fixed at birth. After the orbit step take independent standard normals g and form a = u(1−Aδ)+√(Cδ)g₃, p = √(Bδ)g₁, q = √(Bδ)g₂, using summed rates. Then y′ = a²+p²+q² and ξ′ = (aξ+p√(1−ξ²))/√y′. This is a pre-kick Itô vector update. Expanding the norm gives mean speed drift −Au+B/u and variance C per unit local time. Expanding its direction gives

- E[Δξ] = −ν ξ δ to first order, Var[Δξ] = ν(1−ξ²)δ with ν = B/y.
- The two perpendicular variances supply the angular drift. Only one projects onto the pitch noise. The update points inward at both poles by normalisation. Clamping protects roundoff. There is no scalar reflecting boundary, extra drift or second application of the frozen-speed kick.

At the peak density the pitch rate ν/τ★ is 0.14548 s⁻¹ at birth and 0.90593 s⁻¹ at 1 MeV. U at birth the rms tangent kick per coarse step is 3.34 × 10⁻⁵ rad per component. Constant peak coefficients give about 0.074 rad per component in 38 ms. There is ample motion near a face. I find no factor-of-two excess.

T-271's Philox4x32-10 uses a distinct counter (within-block id, fine index, stream, 1024). The index reaches only 9,901,907 here. Validation uses stream 3990001, production 3990002. The two Box–Muller pairs supply cosine and sine from the first and cosine from the second. Coarse uses (g₂ⱼ+g₂ⱼ₊₁)/√2, with FP32 addition. Fine takes the two vectors separately. These are common underlying draws, with different states, local variances and occasionally different active masks. The global step counter advances even outside the plasma. Compaction changes the list of ids only. This is appropriate pseudorandom separation across births and steps. No independent statistical certification of the generator was attempted. See t271_paths.py:33–73, t395_direct_slowing.py:50–60,182–202,261–278,351–386,425–446 and t399_capped_trace.py:36–45,98–136.

## 6. Why the energy residual and above-birth hits coexist

The vector update gives E[Δy] = (−2Ay + C + 2B)δ + A²yδ². The heat Qⱼ is 30(2Aⱼy−Cⱼ−2Bⱼ)δ keV. The recorded bias is +30 A²yδ². Thus the mean of R = 3520 − E_stop − ΣQⱼ + bias should vanish up to orbit and arithmetic errors. Individual paths retain a stochastic term dominated by 60u√(Cδ)g₃ keV in the energy. Stopping at wall, handoff or the finite horizon still permits this mean check. See t395_direct_slowing.py:81–112,215–253,393–409,467–496.

In the homogeneous speed problem the backward equation for time and heat is (C/2)V′ + (−Au+B/u)V = −g, where V is the derivative of accumulated expected reward with respect to start speed. Integrate V from handoff u = 1 to birth. T-297 uses a remote upper boundary at u = 20 (t297_alpha_te.py:143–169). T-395 reports 80.74578 against 80.67760 τ★ and e/D/T errors −0.42, +1.10, +0.94 keV on 16,384 paths, exact total 3490 keV (findings/t395_direct_slowing.json:900–939). The reference shares the coefficient model. The homogeneous test exercises speed and heat most directly.

| At 38 ms, keV per original birth unless shown | Coarse | Fine |
|---|---:|---:|
| Mean R ± SE | +4.24763 ± 1.57438 | +4.28956 ± 1.57789 |
| Live contribution | +4.18116 | +3.99596 |
| Well-hit contribution | +0.01350 | +0.01041 |
| Other-hit contribution | +0.05298 | +0.28318 |
| SD of R, keV per path | 142.50 | 142.81 |
| Mean bias | 0.00000230 | 0.00000115 |
| Mean signed orbit drift | −0.01472 | −0.00048 |
| Hits above birth, well + other | 344 + 36 | 344 + 22 |

The residuals have correlation 0.98983 and differ by −0.04192 ± 0.22480 keV. This is effectively one +2.7 SE excursion, worth disclosing. A positive residual has the sign of less particle energy than predicted by the heats. Most of it belongs to live rows. On the fixed wall labels the heat-ledger substitution would **raise** W_hot by 0.00189 / 0.00834 point. Removing the orbit drift only would raise it by about 6 × 10⁻⁶ / 2 × 10⁻⁷ point. These checks quantify direct energy effects. A changed trajectory can change labels separately. The disjoint 35 ms pair has residuals +0.57 / +0.45 SE.

U at fixed peak birth coefficients the mean loss is 11.86 keV/ms and diffusion rms is 26.83√(t/ms) keV. At the well median 0.139 ms that is about 1.65 keV lost with 10.0 keV rms, even before accounting for time outside the dense core. A large fraction finishing slightly above birth is natural. The largest observed ratios are 1.03908 and 1.02517. The decisive test is clipping all excess to zero while keeping hit identities. The lower limits still clear by 0.57681 / 0.52336 point. The residual and the high tail are consistent with bath noise. I see no evidence of spurious hot energy driving this call.

## 7. What step halving establishes

The 35 ms check used fresh rows and all three paired tests. Absolute shift plus two paired SE was 0.41027 point for hit fraction and 0.40054 for gross and hot energy. Peak cumulative drift 0.0020885 / 0.0000765 point was within 0.05. Both ledgers passed. T-398's 20 ms check remains a failed gate on another sample. The fresh test had a separate specification and production used a further disjoint block.

| Paired hit identity | Both | Coarse only | Fine only | Coarse − fine hot points ± paired SE |
|---|---:|---:|---:|---:|
| 35 ms all | 830 | 85 | 92 | −0.09101 ± 0.15476 |
| 35 ms other | 158 | 85 | 92 | −0.09127 ± 0.15476 |
| 38 ms all | 854 | 119 | 114 | +0.05709 ± 0.17606 |
| 38 ms other | 161 | 118 | 114 | +0.04504 ± 0.17565 |

The signs reverse across blocks. At 38 ms even the retrospective absolute difference plus two SE is 0.40922. The fine-only and coarse-only losses largely balance. The other-birth overlap is U 161/393 = 41.0% of the union. Keeping only mutual hits gives lower limits 9.26849 / 9.27060. That changes the estimand to joint loss under two numerical paths and discards losses in both directions. It is a warning against claiming individual capture histories. The 35 ms coarse validation ledger on its own would give 9.93531, fine 10.02204. That cohort was reserved for the step test. See [logs/code_review_7/ledger.log:7–28](../../logs/code_review_7/ledger.log#L7) and [68–74](../../logs/code_review_7/ledger.log#L68).

RK4, endpoint sampling of density, a following Euler collision and endpoint absorption have distinct errors. A regular first-order mean bias halves on halving Δt. Taking 2h_fine − h_coarse per birth as a sensitivity test gives 11.60143 ± 0.43066 and lower 10.21900, still above 10. Neither order nor the absence of a slower boundary error follows from two steps. Grazing, long phase accumulation and sharply separated trapping classes deserve care. A fixed field table, derivative spacing, collision coefficients, guiding-centre approximation and gyro-envelope rule are common to both. The tests and derivations support the **specified two-step decision**. A converged continuum estimate with a rigorous half-point error bound remains unchecked.

## 8. Evidence, limitations and tests

- [test_t395_direct_slowing.py](../../tests/test_t395_direct_slowing.py):25–145 covers the inclusive threshold, ledger sign, identity and restart, a frozen-kick replay, the T-297 one-step vector comparison, rounding-sensitive states and compaction. Tests sharing the same field or coefficient table can agree through a common defect. The early exact replay is a strong regression check.
- [test_t398_capped_trace.py](../../tests/test_t398_capped_trace.py):27–149 exercises the sums and their own SEs, reheating, threshold equality, gate failure, power and the history observer against every step. The observer tests use a short initial block or manufactured near-threshold energies.
- [test_t399_capped_trace.py](../../tests/test_t399_capped_trace.py):30–146 exercises slices, paired horizons, drift, strict marks, disagreement, synthetic checkpoint sequencing and a short restart on the old prefix. All can pass with the edge-barrier fault, a common map error or different long-run hit identities. The new checks use the actual production files.
- The three files together gave [25 passed, 8 GPU-only skipped](../../logs/code_review_7/tests.log) in 1.63 s. I used the CPU launcher with CUDA hidden, the three opt-in GPU switches off, bytecode and pytest caching off and temporary test data under the review directory. I used no GPU, external service or paid compute. GPU checks quoted above are archive evidence. I did not replay the full simulator or verify the second disk.
- I used three short CPU diagnostic starts. [ledger.py](../../logs/code_review_7/ledger.py) succeeded. My first independent geometry attempt [failed the archive comparison](../../logs/code_review_7/geometry.log). In the expanded [geometry.py](../../logs/code_review_7/geometry.py) run I isolated my own error. I used the **smoothed support** as the sharp arc length, extending the horizontal curvature pulse by 3 m. T-292 correctly adds the two 1.5 m margins once (t292_geometry.py:167–169,184–193). The failed branch is retained and labelled for audit. Discard its bend fields, rejection sample and terminal discrepancies in map.log:4–87. The straight ramp estimates in lines 88–89 are unaffected. The T-347 delay check uses archived times only. The successful recalculation in **map.log:107–160** uses the analytic T-292/T-347 host map, independent of the Warp interpolation and scoring, sharing the field model. A separate corrected independent map was not run. All starts went through Rule W at idle priority. Each diagnostic finished within five seconds by launcher timestamps.

## Counts and ranked checks for the chair

**18 verdicts** · 9 independently derived, 4 checked by reading, 3 wrong as printed or briefed, 0 suspect, 2 unchecked. The W rows cover the decision-margin description, one birth label and the prompt shorthand. None changes the 38 ms energy result.

The following are proposals only. U timings are local execution estimates excluding development, 0 paid units. Only the first is needed to tidy the headcount. The others would support stronger numerical or physical claims.

1. **Check the outer half-panels and relabel the split.** U 2–10 CPU seconds. Use the archived 65,536 starts, the two exact leg-side limits per connector and the first/last 0.01 m of each ramp. Evaluate the missing barrier from b_leg and the actual birth strength. Check both sides with a synthetic pitch ξ = ±0.54. Require row 23638 to leave the connector class, 697 between-throat trapped births under the geometric cut, zero changes in hit flags and both energy sums unchanged to 10⁻¹⁰ point. Preserve the historical λ > 1/H counts. **Cannot change the verdict.**
2. **Continue the stored contact states to centre impact.** U 15–40 GPU seconds with an existing compiled field kernel or about a minute with compilation. Start with the 973 and 968 stored wall states, reset the stop flag, retain M and v∥, use centre radius only and stop after 50 µs or the remaining time to 38 ms. The endpoints are outside the plasma. Check |X| stays above a until impact or mark that row unresolved. Charge zero to every unconfirmed hit and recompute both lower limits. Require both >10 with no invalid states. This tests how much the phase-independent envelope matters. **Could weaken the physical interpretation.** The specified envelope call remains the archived result.
3. **Check the angular moments in the actual slowing branch.** U 10–40 GPU seconds including a small test kernel. Use 2²⁰ independent one-step draws per case at peak density, E = 3520 and 1000 keV, ξ = 0, ±0.8 and ±1, both physical Δt. Compare the transverse variance at interior pitches and inward mean at the poles with §5, and the speed variance with Cδ. Require each within the larger of 1% or four sample SE, zero invalid states. Use the production counter mapping with a disjoint stream. **A material rate error could reopen the call.** The existing derivation and coefficient checks make this unlikely.
4. **One finer paired confirmation only for a stronger convergence claim.** U about 2.54 GPU hours at 240.7 s/ms (findings/t398_capped_trace.md:90), plus setup. Same production births, 19,803,816 steps at 0.025 m to the calling horizon. Split each existing fine normal G into (G+Z)/√2 and (G−Z)/√2 with independent Z on a fresh stream. Check that the old increment is recovered and old controls still pass before tracing. Require lower hot >10, paired absolute shift plus two SE versus 0.05 m <0.5 point, ledger within 3 SE, drift ≤0.05 point and no invalid states. Stop there. **A lost crossing would reopen numerical confidence.** A failed precision check alone leaves the continuum size open. This costs a substantial fraction of the original run and cannot test common physical assumptions.

**Label recommendation — verified in the model.** Keep the 15 T, zero-electric-field hot-loss miss at 38 ms under the prescribed first gyro-envelope rule. Correct the connector headcount or identify it as an archive flag. Leave total retention, path-by-path capture and the phase-resolved machine prediction open.
