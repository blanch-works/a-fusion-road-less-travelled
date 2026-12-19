# T-373 · A linked-mirror field of our own: Fig. 15 read, coil family fitted, real vacuum tube traced (stages 0, A, A continued, B)

**Date** 2026-12-15 · **Scripts** [t373_fig15.py](../scripts/t373_fig15.py) (stage 0) and [t373_linked_mirror_search.py](../scripts/t373_linked_mirror_search.py) (modes `A`, `diagA`, `A2`, `A2x`, `B`, `diagB`, `wellconv`, `summaryB`) · **Tests** [test_t373_fig15.py](../tests/test_t373_fig15.py) (2 pass), [test_t373_linked_mirror_search.py](../tests/test_t373_linked_mirror_search.py) (13 pass) · **JSON** [t373_linked_mirror_search.json](t373_linked_mirror_search.json) (keys `stage0`, `stageA`, `stageA_continued`, `stageB`) · **Spec** [T-372 note §1.5 and §2](../notes/t372_qiu_without_field_data.md#L65) (Astra reviewer A) · **Decision** D56 and the chair's ruling after stage A

**Outcome: no candidate passes stage B, and the vacuum well is what fails.**
- **Stage A.** Continued under the chair's ruling, it carried the best fit of each mirror ratio (normal RMS 1.59–1.97%) to stage B, labelled unpromoted on the 1% mark.
- **Stage B surfaces and transform.** All four candidates have a fixed point and nested surfaces well past 90% of the target flux. Three of them have an axis transform within 0.08–0.32.
- **Stage B well.** None has the vacuum well. R 8 and R 6 are clear magnetic hills (−1.45% and −0.97% at s 0.9). R 3 is a weak hill and also sits below the transform floor (0.074). R 4, the only completed full pass, meets step resolution but misses circuit resolution and has a hill of about −0.1 to −0.2% at s 0.9 against the +0.2% mark.
- **Stage C** has not earned GPU time and was not costed.

## In plain words

- **What we tried.** The Qiu linked mirror is two long magnetic bottles (the straights) joined end to end by two curved sections (the bends), like a racetrack. We did not try to copy their machine. We wrote our own family of designs:
  - plain round coils along the straights and oval coils along the bends;
  - the ovals twist as they go round each bend, which gives the field lines their slow rotation;
  - four strengths of magnetic bottle (end field 3, 4, 6 or 8 times the field in the middle of the straight).
  - For each design, a computer chose the 28 coil currents that best reproduce a target magnetic tube. It tried 32 starting designs, then kept adjusting the best design of each bottle strength until the adjustments stopped helping.
- **Their published curve, read properly.** We read the confinement curves of their Fig. 15 straight from the image data. They keep **87.2%** (ratio 4) and **92.8%** (ratio 8) of their test particles after 0.1 s. Both curves are still falling slightly at the end, by about 0.2 and 0.5 points over the last 40 ms.
- **The coil fit.** The coils make the right field along the centre line (within 2%) and the right peak field (within 1.6%), with the required 1.2 m between coils and plasma. They follow the target tube's shape to 1.6–2.0% (the original mark was 1%). The best fits got there by making the bends less shaped, closer to a plain racetrack of bottles.
- **The real test: what the field lines actually do.** We followed field lines round the machine hundreds of times.
  - The good news: in all four designs the field lines stay on neat, nested tubes. Those tubes reach well beyond the plasma edge the design needs. The field lines also twist slowly round the tube, as they should.
  - The bad news: all four lack a **magnetic well**. A magnetic well means the field gets stronger, on average, as you move outward, so the plasma is pushed back to the middle when it tries to bulge. Here the field gets weaker outward on average: a **hill**.
  - The two steep bottles (ratios 6 and 8) have clear hills, about 1–1.5%.
  - Ratio 3 has a small hill, and its field lines also twist a little too slowly.
  - Ratio 4 comes closest: almost flat to halfway out, then a small hill of about 0.1–0.2% near the edge, where the mark asks for a well of +0.2%.
- **What this does and does not say.** This coil family, as far as it was searched, buys a good magnetic tube but not a magnetic well. The cheap way to fit the target shape was to make the bends less shaped, and the bend shaping is what would make a well. So the shape mark and the well pull against each other in this family.
  - It does **not** prove that no linked mirror has a well. The search was bounded and its best designs sat on the edges of the allowed ranges.
  - Ratio 8 also needs a plasma pressure of about 38% of the magnetic pressure even at 1.5 times the compact size. Ratio 4 needs about 9%.

## 1. Stage 0: Fig. 15 (note §1.5)

Read in memory from the hashed source tar (`coil_particle_v1.png`, tar SHA-256 67d5b6d5…864be, image SHA-256 11247b48…c931); the raster was never written to disk in the repo. Six ticks per axis (frame and four gridlines), red and blue excess over both other channels above 40 (excess-weighted centre, read B) and above 90 (column midpoint, read A), connected tracking from 50 ms outwards, runs on the top frame censored, everything below S 0.65 (the legend box) excluded.

| Gate | Mark | R 4 (red) | R 8 (blue) |
|---|---|---|---|
| tick residual | ≤ 1 px | 0.55 px | 0.55 px |
| coverage 4–99 ms | ≥ 95% | 100% | 100% |
| two reads | within 0.20 points | 0.03 | 0.03 |
| largest rise | ≤ 0.2 points | 0.014 | 0.016 |
| last clear column | within 0.5 ms of 100 | 99.8 ms | 99.8 ms |

| Read (%) | 10 ms | 20 | 40 | 60 | 80 | 100 (99.8) | observed-loss median | ∫(1−S)dt | mean loss time |
|---|---|---|---|---|---|---|---|---|---|
| R 4 | 92.47 | 89.12 | 87.84 | 87.42 | 87.29 | **87.22** | 8.5 ms | 11.2 ms | 12.4 ms |
| R 8 | 97.01 | 95.25 | 93.83 | 93.29 | 92.96 | **92.80** | 13.4 ms | 5.7 ms | 20.5 ms |

Tail drop 60 → 99.5 ms: R 4 0.20 points (pixel bounds −0.07 to 0.46), R 8 0.47 (0.20 to 0.73). Neither is flat to plotting accuracy (upper bound above 0.3). Ceilings for identical collisionless starts: raw 87.22 / 92.80% (line edge 87.35 / 92.92%); drag-adjusted (note §1.2) 87.36 / 92.89% compact and 87.31 / 92.85% dilute. On the note's rule for a matched, unrescued prompt model (upper < 80 parks, lower ≥ 85 earns refill tests), both curves sit in the refill-test band. No extrapolation; no Fig. 16 pixel counting.

## 2. Stage A: the bounded family (note §2.1, first row of §2.2)

**Family as built.**
- **Axis and target.** Planar racetrack in compact units (straights 4.8, bend radius 1.2, a₀ 0.2, circuit 17.14), period two by a proper π rotation about the vertical. The target on axis is as §2.1 items 1–2.
- **Bend shaping.** Ellipse axes rotate by Δ/2, with Δ′ ∝ W² normalised to 2π ι* (Δ capped at 2π per bend; never reached), target X = A[cos θ + δW cos 2θ], Y = D sin θ, AD = a₀²Bmin/B.
- **Size.** Lengths × k so the target tube holds 159.25 m³ (k 5.20 at R 4, 5.55 at R 8).
- **Coils.**
  - 16 circular loops per straight and 12 shaped loops per bend, at interval centres.
  - Start offset 0.20 m wall + 1.10 m (physical), on the local axes enlarged by that distance.
  - Bend variables: stand-off and ellipticity scales ±20%, centre shift ±0.15 a₀, axial warp c₂, s₂, c₃ ±0.20, all ramped with W.
- **Currents.** 28 paired nonnegative currents by NNLS on the §2.1 item 4 objective: 64 axis stations and 64 × 16 target samples over one half circuit, exact by the π symmetry.
- **Search.** 32 seeds: per R, the named seed with δ ±0.25 plus six scrambled-Sobol points (seed 373) with alternating δ sign. Then 48 bounded coordinate trials, 24 on each of the two best fits.
- **Biot–Savart.** The T-370 `Coils` sum (T-261) at 64 segments; checks: circular loop against the analytic elliptic-integral field 6.8×10⁻⁸ (mark 10⁻⁵), π-rotation symmetry 2×10⁻¹⁶ (mark 10⁻⁹), best fit identical at 64, 128 and 256 segments.
- **Clearances.** In physical metres at compact size: filament to target plasma ≥ 1.20 m, coil separation ≥ 0.40 m, curvature radius ≥ 0.30 m, monotone polar angle in each loop's plane (no cusp, self-intersection or reversed winding).

**Marks for promotion.** Axis RMS ≤ 5%, target normal RMS ≤ 1%, peak ≤ 4%, measured mirror ratio within 2.8–8.2, and clearance.

| Group | best seed (before trials) | axis RMS | normal RMS | peak | R measured | clearance |
|---|---|---|---|---|---|---|
| R 3 | Sobol 2 | 2.4% | 3.18% | 0.6% | 3.04 | met (1.26 m) |
| R 4 | Sobol 12 | 2.0% | 2.64% | 0.7% | 4.04 | met (1.27 m) |
| R 6 | named δ −0.25 | 2.0% | 2.55% | 1.1% | 6.13 | missed (1.197 m) |
| R 8 | Sobol 26 | 2.0% | 2.16% | 1.6% | 8.22 | met |
| **R 8 after trials** | Sobol 26, trial 21 | **1.8%** | **1.76%** | **1.4%** | **8.20** | **met (1.26 m)** |

The second lineage (R 8, Sobol 27) reached 1.81%. **Promoted: none.** Every one of the 80 fits misses the 1% normal mark; the axis and peak marks are met throughout (axis 1.8–3.1%, peak 0.5–1.9%), and clearance binds only where the start offset meets ξ above about 0.4 (enlarged ellipses come in to 1.18 m mid-bend at stand-off scale 1).

**Best miss.** R 8, h 0.306, d 0, ξ₀ 0.348, ι* 0.12, δ +0.084, stand-off scale 1.0, ellipticity scale 1.1, centre shift +0.05 a₀, warp c₂ 0, s₂ −0.10, c₃ 0. It was still improving when the 48-trial budget ran out (2.16% → 1.76% over its 24 trials; s₂ −0.10 alone took 2.1% to 1.8%).

| Best miss, physical (Bmax 25 T on the coil-field axis) | value |
|---|---|
| Bmin on axis | 3.05 T (measured mirror ratio 8.20) |
| peak coil current, compact size | 39.6 MA per loop; total 12,950 MA·m of conductor |
| loop lengths, compact | 10.6–15.1 m |
| clearances, compact | filament to plasma 1.26 m, coil separation 1.27 m, curvature radius 1.20 m |
| wall area after 0.20 m offset (mark 801 m²) | 526 m² compact; 1,092 m² at 1.5×, 1,859 at 2×, 2,870 at 2.52× |
| §2.1 item 6 pressure, uniform dV/ds estimate | β₀ 71% compact (fails area), **38.7% at 1.5× (smallest area-feasible)**, 25.2% at 2×, 17.8% at 2.52× |

**Where it binds (diagnostics outside the family, no promotion).**
- **Normal RMS on the best miss, by stations:**
  - straights 1.29%;
  - bend cores (W = 1) 1.31%;
  - **bend ramps (0 < W < 1), where the circular straight joins the shaped bend: 3.15%.**
- **More loops.** 24 + 18 loops reach 1.46%; 32 + 24 loops reach 1.45%. Discrete-coil ripple is therefore not the limit. The residual is the mismatch between the first-order target shapes and any field this loop family makes, largest at the joins.
- **Trend with ratio.** On the seeds the error falls with R (3.2% at R 3 to 2.2% at R 8), as expected if the bend cross-section's aspect ratio a/R_bend ∝ R^−½ sets it.
- **Discarded first diagnostic.** A first try that moved the coils closer or doubled the bend radius changed the loop spacing as well, and was dominated by coil ripple (axis errors 9–34%). It is not used as evidence.

## 2b. Stage A continued (chair ruling after stage A)

**Ruling as applied.**
- **Search.** For each ratio group (3, 4, 6, 8), a pattern search starts from the group's best stage A fit that meets clearance. Moves are first-improvement coordinate moves at the stage A step sizes, and the steps halve after a full cycle without improvement. The groups take turns in blocks of 20 trials.
- **Phases.** Phase 1 uses the declared family. Phase 2 adds the **join extension**, an extension of the family stated as such: a second harmonic, Gaussian-weighted over about one loop spacing (0.4 compact units), on the coil cross-section at the entry join (straight to bend) and the exit join (bend to straight), with four coefficients each within ±0.3.
- **Stop rule.** A phase ends when 20 trials improve the leader's normal RMS by less than 0.02 points.
- **Promotion rule.** The best fit in each group with normal RMS at most 2.5% and all other marks met, at most four, labelled "unpromoted on the 1% mark".
- **Mode and state.** Modes `A2` and `A2x`; state `logs/t373/stageA2.json`; JSON key `stageA_continued`.

| Group | normal RMS (stage A best → continued) | axis RMS | peak | R measured | clearance (filament to plasma, separation) | extension used | promoted |
|---|---|---|---|---|---|---|---|
| R 3 | 3.18% → **1.97%** | 1.9% | 0.5% | 3.03 | 1.21 m, 1.00 m | yes (jic, joc −0.05) | yes, unpromoted on 1% |
| R 4 | 2.64% → **1.76%** | 1.8% | 0.8% | 4.05 | 1.27 m, 1.12 m | no | yes, unpromoted on 1% |
| R 6 | 2.55% (clearance missed) → **1.63%** | 1.7% | 1.0% | 6.10 | 1.28 m, 1.16 m | no | yes, unpromoted on 1% |
| R 8 | 1.76% → **1.59%** | 1.8% | 1.5% | 8.17 | 1.29 m, 1.22 m | no | yes, unpromoted on 1% |

**What the search shows.**
- Every phase stopped on the 0.02-point rule within one to three blocks. The whole continuation used **5.0 of its 36 CPU min**, so the cap never bound.
- No group reached 1.5%. The join extension helped only R 3, by 0.12 points.
- **The leaders sit on the edges of the box.** All four have ellipticity ξ₀ 0.28 (lower bound), ellipticity scale 1.2 (upper) and warp s₂ −0.20 (lower). The target transform ι* is 0.12 (lower bound) in R 4, 6 and 8, and the ramp fraction h is 0.40 (upper) in R 3, 4 and 8.
- So the normal-field mark is bought by making the bends **less shaped** (less ellipticity, less twist): a field closer to a plain racetrack of mirrors. Whether that leaves enough transform and well is what stage B measures.

| Leader parameters | R | h | d | ξ₀ | ι* | δ | so | se | cs | c₂ | s₂ | c₃ | join |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R 3 | 3 | 0.40 | 0 | 0.28 | 0.219 | +0.007 | 0.95 | 1.2 | 0 | 0 | −0.2 | 0.05 | jic −0.05, joc −0.05 |
| R 4 | 4 | 0.40 | 0 | 0.28 | 0.12 | −0.013 | 1.0 | 1.2 | 0.025 | 0 | −0.2 | 0 | none |
| R 6 | 6 | 0.343 | 0.05 | 0.28 | 0.12 | +0.028 | 1.0 | 1.2 | 0.025 | 0 | −0.2 | 0 | none |
| R 8 | 8 | 0.40 | 0.05 | 0.28 | 0.12 | −0.016 | 1.1 | 1.2 | 0.025 | 0 | −0.2 | 0 | none |

**Engineering of the four (Bmax 25 T on axis, target-tube volume and area; stage B replaces the uniform dV/ds pressure estimate with the traced one).** All four first meet the 801 m² wall-area mark at 1.5× compact (1,110–1,130 m²).

| | Bmin on axis | peak loop current, compact | β₀ at 1.5× (uniform dV/ds) | β₀ at 2.52× |
|---|---|---|---|---|
| R 3 | 8.26 T | 33.5 MA | 5.3% | 2.4% |
| R 4 | 6.18 T | 35.1 MA | 9.4% | 4.3% |
| R 6 | 4.10 T | 37.6 MA | 21.4% | 9.8% |
| R 8 | 3.06 T | 37.7 MA | 38.5% | 17.7% |

**Slip.** The first phase-2 run started its cursor on the base variables. Its single 20-trial block therefore never reached the join keys before the gain rule closed it. Phase 2 was rerun from the phase-1 leaders with the join keys tried first (mode `A2x`, 1.9 min); the first run's record is kept in the state file under `phase2_first_run`.

## 3. Stage B: the actual vacuum tube (note §2.2 second row and the B. paragraphs)

**Method as built.**
- **Field.** Field lines are traced through the direct Biot–Savart sum of the fitted filaments (64 segments; T-370 `Coils`). Nothing is splined. The spec's grid and its interpolation gates are therefore not needed. In their place, 64- against 128-segment filaments differ by at most 1.5×10⁻¹⁵ relative at 2,048 random points inside 1.2× the target tube.
- **Section and map.** The section is the plane x = 0 at the straight-1 centre. The period map runs to the straight-2 centre and returns by the π rotation. In section coordinates q = (|y| − R_bend, z) that rotation is the identity, so the map is a single area-preserving map: det J = 1 − 10⁻⁸ on every candidate.
- **Tracing.** RK4 in arc length. Each crossing is placed by one Newton-corrected partial step.
- **Fixed point.** Newton with a central-difference Jacobian at twice the trace steps. The axis transform comes from the trace of J.
- **Surfaces.** Lines are launched on a vertical ray from the axis. Each line's section points are fitted with 12 harmonics in the curve's own whitened frame (second moment about the axis mapped to the unit matrix, orientation kept), with transform from a least-squares slope of the unwrapped angle.
- **Surface criteria.** A surface needs RMS closure < 0.005a and a largest angular gap < 90°. The nested set runs outward from the axis while each surface encloses the last. s is the enclosed flux (B_x by polar Gauss–Legendre in the curve's frame) over the target flux π a₀² Bmin.
- **Well and volume.** U = ∮dl/|B| per circuit on each surface. The well is W(s) = 1 − U(s)/U(0), from a cubic through the axis value. The traced volume is Φ_t ∫U ds.
- **Bounce action.** J/(mv) = 2∫√(1 − uB/Bmax)dl, per complete well. It uses 16 labels (32 on the full pass) on rays in the outer neighbouring surface's frame, at s 0.25, 0.5 and 0.8 and u 0.98, 1.01, 1.03, 1.1, 1.3 and 2, with the axis maximum as the common Bmax. Each label is traced one period back and one forward. The spread is taken over labels of the well containing the straight centre. Topology changes (main well present, number of complete wells) are counted separately.
- **Passes.** Coarse pass: 64 circuits at 256 steps per period. Full pass: 500 circuits at 256 steps, with a halving check at 512 steps over 100 circuits.
- **Step size (deviation from the spec's 128 minimum).** The trace step was chosen from a convergence check (`diagB`, R 8, s ≈ 0.225). Closure is 0.0157a at 64 steps per period, 6.9×10⁻⁴a at 128, 2.3×10⁻⁵a at 256 and 7.3×10⁻⁷a at 512; the transform agrees to 2×10⁻⁷ from 128 up. The bend-coil ripple makes 128 marginal at the edge, so 256 is used.

**Coarse pass (all four candidates).**

| | R 3 | R 4 | R 6 | R 8 |
|---|---|---|---|---|
| axis offset from the target axis (outward) | 0.06 a₀ | 0.47 a₀ | 0.46 a₀ | 0.48 a₀ |
| measured R on the traced axis | 3.04 | 4.01 | 6.06 | 8.14 |
| axis transform ι₀ (mark 0.08–0.32) | **0.074 (below)** | 0.084 | 0.102 | 0.102 |
| section elongation | 1.1 | 2.2–2.3 | 2.3–2.4 | 2.2–2.4 |
| nested surfaces, outermost s | 22, s 1.69 | 14, s 1.68 | 11, s 1.37 | 11, s 1.33 |
| largest closure / a | 6×10⁻⁵ | 0.0042 | 0.0031 | 0.0049 |
| well W at s 0.5 / 0.9 | −0.05% / **−0.20%** | +0.06% / +0.11% | −0.33% / **−0.97%** | −0.50% / **−1.45%** |
| J spread over labels, u ≥ 1.01 (worst) | 0.3% | 1.1% | 0.8% | 0.8% |
| J spread at u 0.98 (few labels trapped) | 5.7% | 3.0% | 0.5% | 0.7% |
| β₀ at 1.5×, traced profile | 5.3% | 9.3% | 21.2% | 38.2% |
| full pass | no: fails the transform floor on the coarse pass; full attempt interrupted after 27.7 CPU min, restart skipped | **yes** | no: clear hill | no: clear hill |

- **12-surface count.** In the coarse pass the ray was spaced in launch radius. Elongated sections put s at 1.5–2.2 times the launch fraction, so R 4, 6 and 8 have seven nested surfaces inside s 0.9 there, with the eighth just beyond, although their nested sets reach s 1.3–1.7. The full pass launches at flux targets.
- **Full-pass order (deviation from the spec's ranking, approved by the chair).** The spec ranks by missing surfaces, then topology changes, then J spread, which would put R 3 first. R 3 already fails the transform floor, which is converged to 2×10⁻⁷, so its full pass cannot change its verdict. The hold interrupted R 3 after 27.7 CPU min. Only R 4, the candidate with a positive coarse well, ran on restart and completed the full pass.
- **Clear hills.** R 8 and R 6 have W(0.9) below −0.5%, ten times the 0.05-point resolution tolerance, and got no full pass.

**Full pass, R 4 (500 circuits, 256 steps per period, 32 labels).**

| Requirement | Mark | R 4 | |
|---|---|---|---|
| fixed point | found | found (residual below 10⁻¹¹, det J 1 − 10⁻⁸) | met |
| nested surfaces out to 90% of the target flux | at least 12 | 16 inside s 0.9 plus the first beyond (17 counted); 20 to s 1.19 | met |
| closure | < 0.005a | at most 0.0030a | met |
| no crossing | none | none | met |
| transform | ι₀ 0.08–0.32 | ι₀ 0.084, edge 0.081 | met (near the floor) |
| halving: volume, transform | 0.5%, 0.002 | 0.47%, 1.3×10⁻⁵ (fixed point moves 7×10⁻⁹) | met |
| well at s 0.5 | positive | +0.003% | met, barely |
| **well at s 0.9** | **≥ +0.2%** | **−0.19%** | **missed** |
| well resolution | ≤ 0.05 points | steps: 0.002056 points; circuits: not met (below) | open on circuits |
| **passes stage B** | | **no** | |

**How firm the R 4 hill is (`wellconv`, the full-pass crossings cut at fewer circuits).**

| circuits | 64 | 100 | 250 | 500 |
|---|---|---|---|---|
| W(0.5) | +0.12% | +0.06% | +0.03% | +0.003% |
| W(0.9) | −0.05% | −0.11% | −0.11% | −0.19% |

The sign at s 0.9 is negative at every count, and the best value is 0.25 points under the mark. The size of the hill moves by about 0.1 points with circuit count, so it is known only to about ±0.1 points. The coarse +0.11% came from the coarse launch set and its fit range. The verdict, a missed well, does not depend on that resolution.

**Bounce action and pressure on R 4.**
- **J spread.** The spread of J across 32 labels is at most 1.2% for u ≥ 1.01 at s 0.25, 0.5 and 0.8 (0.14% at u 1.1). At u 0.98 only 9 of 32 labels are trapped and the spread is 4.0%.
- **Topology changes.** All of them sit at u 0.98–1.1: small ripple wells at the bend tops for barely trapped particles. There are none at u 1.3 and 2.
- **Circuit drift** was not computed, since it is reserved for passing cases.
- **Pressure.** The traced profile gives ∫(1−s²)²dV / V = 0.533, essentially the uniform-dV/ds value 8/15. β₀ is 17.1% compact, **9.3% at 1.5×** (the smallest wall-area-feasible size) and 4.3% at 2.52×. The traced tube to s 1 is 1.5% larger in volume than the target tube (k_traced/k 0.995). Its own wall area and clearance were not reconstructed and are OPEN; the stage A target-tube values stand.

## 4. Forecasts

**Sealed in the planned row.**

| Forecast | Chair | Result | Score |
|---|---|---|---|
| Stage 0 extraction succeeds and reads 87.0–87.5% and 92.5–93.1% | 90% | all gates pass; 87.22% and 92.80% | HIT |
| Stage A promotes at least one fit | 55% | none on the 1% mark (best 1.76% then) | MISS |
| Best stage A fit in the R 3–4 group | 65% | best is R 8 (1.76%; 1.59% after continuing); R 3–4 best 2.64% then 1.76% | MISS |
| Stage B nested tube with a positive well on at least one fit, given A passes | 35% | condition not met (A never passed its 1% mark) | VOID |
| If it stops, the well and the wall clearance together stop it | 50% | it stopped at stage A on the normal field; clearance was met | MISS |

**Sealed with the chair's ruling after stage A.**

| Forecast | Chair | Result | Score |
|---|---|---|---|
| Continued stage A gets some group below 1.5% | 60% | best 1.587% (R 8) | MISS |
| Continued stage A gets some group below 1.0% | 20% | best 1.587% | MISS (the forecast leaned the right way) |
| Stage B finds nested surfaces to 90% on at least one candidate | 45% | all four coarse passes nest past s 1.3; R 4 full pass 16 inside s 0.9 plus the first beyond, outermost s 1.19 | HIT |
| With a positive well at s 0.9 as well | 25% | none: R 4 −0.19%, R 3 −0.20%, R 6 −0.97%, R 8 −1.45% | MISS (the forecast leaned the right way) |
| If B fails everywhere, the first failure is surfaces breaking up at the joins | 55% | surfaces hold everywhere; the vacuum well fails on all four, and the transform floor on R 3 | MISS |

## 5. Cost

All CPU, through the launcher at idle priority; no GPU.

| Item | CPU min | Cap |
|---|---|---|
| Stage 0 | about 0.1 | 2 |
| Stage A (with its reruns, diagnostics and tests) | about 3.5 | 20 |
| Stage A continued | 5.0 | 36 |
| **Stage B** | **about 105** | **120** |

The stage B figure includes:
- two superseded coarse passes (about 9);
- the step-convergence check and the circuit check (about 2);
- one crash (about 1.5);
- **27.7 min lost when the 18:49 hold stopped the first R 3 full pass**, counted under the chair's ruling;
- R 4's full pass with its halving check (38).

Holds from the owner were excluded from the cap: 15:14:42 to 16:34, then queued to 16:47; and 18:49:05 to 18:58.

## 6. Slips and fixes disclosed

**Stage A.**
1. The first stage A run computed the target volume with finite-difference θ derivatives. The origin of the divergence-theorem volume is far from the tube, so r·n cancels heavily. Spectral θ derivatives and periodic l differences now pass the Pappus test to 10⁻⁴. Stage A was rerun from a clean state; the best miss changed in the fourth significant figure.
2. A first diagnostic (coils closer, bend radius doubled) was confounded by coil ripple and was replaced by the loop-count diagnostic.
3. One stage A launch failed on a transient Windows write error (Errno 22) on the state file. It was rerun and resumed from the cached fits.
4. A ξ₀ = 0 edge case divided by zero in the transform normalisation. It is outside the family, but it is now guarded.

**Stage A continued.**

5. The first phase-2 run started its cursor on the base variables, so it never tried the join keys. Phase 2 was rerun with them first (`A2x`).
6. The script hash written into `stageA_continued` is of the file as edited for stage B during the run, not of the file the run loaded.

**Stage B.**

7. The first coarse pass used a 12-harmonic polar fit about the axis. Its classification was suspect, so it was superseded. Stopped through the run's control file.
8. The second coarse pass ran at 64 steps per period, which does not converge on this field. It read the R 6 and R 8 surfaces as broken. Superseded after `diagB`.
9. A Perl edit swallowed a matrix-product operator, and one stage B run crashed in the label placement.
10. The coarse pass spaced its ray in launch radius rather than flux, so its 12-surface counts understate. The full pass launches at flux targets.
11. Cost estimates first used wall time, which a run frozen behind other jobs overstates (R 4's coarse pass showed 2,012 s). They now use CPU time.
12. Checkpoints were per candidate, so the 18:49 hold cost 27.7 CPU min of a full pass. Long traces are now resumable from npz state (resume test added).

## 7. Recommendation

**Stage C has not earned its GPU time:** no candidate passes stage B. The family, as searched, gives good nested surfaces and a slow transform (0.07–0.10 per circuit), but no vacuum well.
- The best near-miss is R 4: −0.1 to −0.2% at s 0.9 against +0.2%, with step resolution met but circuit sensitivity about 0.1 points against 0.05 allowed.
- R 6 and R 8 are clear hills. R 3 is a weak hill below the transform floor.

The search pressed the bend shaping to the lower edge of its box (ellipticity 0.28, target twist 0.12) to fit the 1% normal-field target. That shaping is what a well needs, so the shape target and the well pull against each other in this family.

If the chair wants another step, the decision-relevant one is CPU only: put the vacuum well into the stage A objective (U = ∮dl/B on two near-axis surfaces of the coil field), widen the shaping box, and re-test R 4-like fits. No run is proposed here without a ruling.
