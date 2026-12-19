# T-397 · Collisionless alpha retention in trial 303

**PRELIMINARY · prompt retention UNRESOLVED.** At 1.5× size, both steps gave 58.301% collisionless survival at 600 circuits. The full edge sensitivity was 2.197 points against <2 required. The orbit-model and paired-step gates passed. A traced clearance witness also rules out the specified 1.20 m combined allowance at this size. See [T-372 stage C](../notes/t372_qiu_without_field_data.md#L96) and the [chair's order and forecast](../notes/t390_t392_reopening_tests.md#L115).

## Frozen measurement plan

* Reconstruct the T-391 trial 303 filaments, s labels and fixed point. Use the 64-point fit currents, 25 T at the maximum on axis and 1.5 × (159.25 m³ / traced volume)^(1/3) for lengths. Recompute the on-axis circuit. Keep 3.52 MeV and mα, 2e from T-370, with both speed and rigidity rescaled.
* Propagate section contours with direct Biot–Savart RK4. Use the full π period without reflection. Require positive Bφ on the tube for the polar chart. Use a moving transverse frame with the chain rule in all field derivatives. Keep filaments out of the spline support. At least 40 cells across the narrow diameter and four cells beyond the tube. Use periodic cubic angular splines starting at 256 and 512 planes, double again if required within budget. Check a transverse doubling on patches. Compare 2,048 fixed off-node samples inside the tube to direct sums at 128 terms per coil or finer with centred finite differences. Require maximum vector norm error / local |B| <10⁻⁴ and RMS gradient-vector error / RMS direct gradient norm <0.005. Require both |B| extrema (minimum and maximum on a dense common trace, including the edge) to change by <0.1% under refinement and agree with direct to <0.1%. Use the finer passing grid. Check the doubled patches against the same accuracy marks. Require maximum |Δs| ≤0.025 on withheld near-edge direct contours including the periodic join. A failed map leaves stage C open.
* Use T-370 FP64 implicit midpoint with discrete gradient, tolerance 10⁻¹² m, 30 iterations and one half-step retry. Uniform 5 T through 1 m, maximum position error <10⁻¹¹ m and relative energy error <10⁻¹². Wire Bφ = 27.5/R through 90 m at 0.30 and 0.15 m, radius deviation <10⁻⁶ m, drift error <10⁻³, error ratio strictly between 3 and 5, energy error <10⁻¹⁰. Require relative energy drift <10⁻⁸ throughout orbit tests and zero unresolved paths. Stop on any failed prerequisite.
* Warm and time 2,000 steps for the actual GPU methods and group sizes, using control inputs. Reprice remaining required steps with no early exits, including both phases and both production steps. Add elapsed GPU slot time including build and controls. Stop and report if over cap. Retain group checkpoints. No production starts before a written T-396 pass.
* Draw 256 independent matched control births (seed 39701), isotropic pitch, uniform gyrophase, density proportional to (1−s²)² dV, dV including the cylindrical and frame Jacobians. Direct filament vs gridded Boris, same initial conditions, two speed-length circuits, ≥85 steps per gyroperiod at 25 T. As in T-370 take each path's maximum |Δ√s| with both gyrocentres inside, sampled at intervals ≤0.15 m, require the 90th percentile <0.01. Report spatial deviations separately.
* For the same 256 births compare 1 ms of gridded Boris with GC at 0.15 m. Test first s ≥1 on gyrocentres at least every eight Boris steps and each GC step. Require |FO loss fraction − GC loss fraction| ≤0.03 and the whole T-370 paired 95% conditional exact interval strictly inside ±0.06. Report Jaccard loss overlap and a second full run with gyrophase shifted by π. These diagnostics cannot substitute for the fraction gate. No path-level certification.
* Production conditional on all gates. Seed 39702, 1,024 independent n²dV positions with uniform |pitch| and both signs, 2,048 matched trajectories per step. Separately 256 starts (seed 39703) in eight equal strata in u = (1−pitch²) 25 T / |B| from 0.9 to 1.3, both pitch signs at feasible positions. Never include them in the headline. No collisions. Use first crossing at s ≥1, record energy, pitch, local u, side of u = 1 and physical location. Continue to s ≥1.025 solely for edge sensitivity and record s ≥0.975 too.
* Report survival at 50, 100, 300 and 600 speed-length circuits at 0.15 and 0.075 m. Compute SE of means and paired differences over independent sign-pair means. Require absolute step shift <0.01 + 2 paired SE and full span across the edge choices <0.02 at both steps, each horizon. Score the fine-step 600-circuit central value. With controls and resolution passed, ≥90% advances, 80–<90% open, <80% needs live collisions and an upper 95% energy ceiling before parking. Failed gates leave confinement open.
* Forecast events in order are orbit-model pass (60%), then conditional survival ≥90% / 80–<90% / <80% (35/35/30%) and paired-step pass (80%). Leave unreached events unscored. Check the proposed loss mechanism against the stratified results if earned.

## Field map · PASS

Recomputing the traced-volume scale gives 8.1775676241 m per model unit, a₀ = 1.635513525 m, 142.519108532 m per circuit and 6.247572522 T per field unit. Direct RK4 transport used 2,048 intervals per π and 64 labels per contour, reaching s = 1.19467. The axis returned within 1.49×10⁻⁹ model units. The minimum Bφ/|B| was 0.44436. Thirteen section fits plus the axis set the interpolated √s. The s = 0.50553 and 0.99701 contours tested the radial interpolation, with the latter also defining the moving frame.

The frame follows the polygon area centroid. The inverse square root of four times the area covariance gives two dimensionless coordinates, with both frame and origin derivatives included. For the 67 × 67 transverse grid, the narrow diameter spans ≥45.03 cells and the radial mask extends 4.895 cells beyond the largest edge radius. The largest normalised edge radius is 1.10838, mask radius 1.30417 and smallest sampled filament radius 1.40417. Values outside the mask extend radially from its boundary. The axis-centred frame failed this global padding check and was replaced before filling. The first section pilot accidentally mutated the fixed point through a NumPy view. It was discarded, charged, and rerun with a copy and a circuit-length assertion.

| Check | 256 planes | 512 planes | Mark and result |
|---|---:|---:|---|
| Max vector error / field magnitude over 2,048 points | 8.10210×10⁻⁴ | 3.78157×10⁻⁵ | <10⁻⁴ PASS at 512 |
| RMS gradient error / RMS direct | 0.835204% | 0.064801% | <0.5% PASS at 512 |
| Largest change in any traced minimum or maximum | — | 0.007945% | <0.1% PASS |
| Largest extreme error against direct | 0.007944% | 0.0003475% | <0.1% PASS |
| Max absolute edge Δs including seam | 0.0015583 | 0.0015579 | ≤0.025 PASS |

Off-grid reference used 128 samples per winding and centred differences at ±10⁻⁵ model units. The extrema check covers axis, mid-radius and edge. Direct near-edge extrema were 5.28714 and 26.69988 T. Three patches, each tested on 512 further off-grid points, halved transverse spacing from 0.04 to 0.02. Worst changes were 4.970×10⁻⁷ in field, 0.001957% RMS gradient and 0.00000711% in extrema. All three passed against direct on both meshes. Four initial tests passed, including analytic chain rule and period checks.

**Clearance finding at 1.5×.** The traced plasma already comes too close to the wires for a 0.20 m gap plus 1.00 m wall-to-filament allowance. At s = 0.897700 a sampled distance is 0.919645 m. At s = 0.997013 it is **0.850935 m**, versus 0.850937 m at half the wire resolution. These are upper bounds on the minimum. The second pair is (3.645021, −12.497573, −0.311863) m and (3.679905, −13.342358, −0.407839) m. See [numerical witnesses](t397_linked_mirror_alphas.json) for all three contours. The target-surface clearance in T-391 does not transfer to the displaced tube. A wall design and a different scale remain outside this particle test.

## Analytic controls and rate gate · PASS

Uniform 5 T gave 3.33×10⁻¹⁶ m maximum position error (<10⁻¹¹ m) and 3.33×10⁻¹⁶ relative energy error (<10⁻¹²). Wire radius deviation was 5.69×10⁻¹⁴ m (<10⁻⁶ m), relative drift errors were 5.84669×10⁻⁵ and 1.46119×10⁻⁵ (<10⁻³), ratio 4.00131 (3–5) and maximum energy error 5.89×10⁻¹⁵ (<10⁻¹⁰). All passed. Nine targeted tests passed.

The warm 2,000-step timings in seconds were 6.250 for direct Boris, 0.031 for grid Boris with records, 0.016 for grid Boris with loss checks, 0.406 for matched guiding centres and 0.578 / 0.500 for 2,304 guiding centres at 0.15 / 0.075 m. The latter used permuted copies of control births. The shortest timings have coarse clock resolution. No retries or failures, maximum energy drift 3.16×10⁻¹². The projection including 84.31 s already used and both phases was **32.23 GPU min of 75**. Even an extra 0.016 s per 2,000 grid steps through both phases adds about 4.35 min.

## Replication and orbit field

[T-396's verdict](t396_well_replication.md#L5) passes every frozen well mark. The compact CSV hash is `e71f8a1d7998ea93fa821bb010f5884ce01b26ecfff4afd15405ea3eca5b4c1e`. At its k = 5.489739513892, all 3,584 start and end coordinates and signed currents agree exactly with the T-391 constructor, 56 windings × 64 nodes. At the orbit scale the length ratio to that file is 1.48960940741 and the current ratio is 9.30644280233. These include the traced-volume and field normalisations. Direct orbit nodes agree to 7.11×10⁻¹⁵ m after rescaling.

**Discretisation matters.** T-396 sums finite straight chords. The direct orbits and map use T-391's spectral tangents and periodic quadrature on the smooth windings. Comparing the two sums at the 256 control positions in common units gives a relative vector difference of 0.0164013% RMS and 0.0661569% maximum. The map accuracy marks above refer to the smooth-winding field. The independent well replication does not validate particles in the polygonal field. Eleven targeted tests passed, including a finite-wire sign benchmark and preservation of loss IDs.

## Orbit gates · PASS

* **Field interpolation.** 256/256 paths compared through two speed-length circuits, 356,960 Boris steps of 0.798516 mm each. At 1,940 common times spaced 0.146927 m, the median, 90th percentile and maximum of per-path max |Δ√s| were 2.020×10⁻⁶, **1.5912×10⁻⁵** (<0.01) and 4.086×10⁻⁴. The corresponding 90th and maximum spatial errors were 1.694 and 85.15 mm. Maximum relative energy drift was 1.27×10⁻¹³ in direct and 1.06×10⁻¹³ in gridded Boris (<10⁻⁸). Zero failed paths.
* **Orbit model.** At 1 ms the gridded full orbit, its π-shifted control and guiding centres all lost the same **62/256 (24.21875%)** at s ≥1. Full minus GC was **0.000 point** (≤3) and the frozen conditional paired interval [0, 0] was inside ±6. Both Jaccard overlaps were 1.000. With zero discordances the conditional interval degenerates. A separate two-sided 95% Clopper–Pearson upper limit on the discordance probability, 1 − 0.025^(1/256), bounds the absolute population difference by **1.431 points**. This too clears the gate.
* **Checks on the agreement.** Full orbits used 16,309,736 steps of 0.7988372 mm through 1 ms (85 steps per gyro at 25 T). GC used 86,859 steps of 0.15 m. Relative energy drifts in full, shifted full and GC were 7.78×10⁻¹³, 7.88×10⁻¹³ and 7.23×10⁻¹¹, all <10⁻⁸. No failures or retries. Despite identical nominal loss IDs, outer threshold losses were 58, 57 and 58. The median absolute difference in first loss distance was 4.6045 m for the two phases and 1.5028 m for full versus GC, maxima 479.94 and 454.80 m. This validates a fraction over the matched interval. Individual long trajectories remain unvalidated.

## Production · UNRESOLVED at the edge

The 2,048 isotropic births at 1.5× size reached 600 speed-length circuits (6.56325 ms). Both steps used the same 1,024 independent positions and absolute pitches, with both signs at each. Sampling in the moving coordinates included R / det(A) and (1−s²)². The 256 extra starts are excluded here. The [result file](t397_linked_mirror_alphas.json) retains first-hit IDs, coordinates, birth and local pitch and u, side, s, energy and distance at both steps.

| Circuits | Survival at 0.15 m, % ± SE | Survival at 0.075 m, % ± SE | Fine − coarse ± SE, points | Survivors at s = .975 / 1 / 1.025, both steps | Edge span, points (<2) |
|---:|---:|---:|---:|---:|---:|
| 50 | 77.881 ± 1.211 | 77.881 ± 1.211 | 0 ± 0 | 1,578 / 1,595 / 1,606 | 1.367 PASS |
| 100 | 69.678 ± 1.359 | 69.678 ± 1.359 | 0 ± 0 | 1,404 / 1,427 / 1,442 | 1.855 PASS |
| 300 | 59.668 ± 1.460 | 59.668 ± 1.460 | 0 ± 0 | 1,193 / 1,222 / 1,242 | 2.393 FAIL |
| 600 | 58.301 ± 1.469 | 58.301 ± 1.469 | 0 ± 0 | 1,164 / 1,194 / 1,209 | 2.197 FAIL |

The paired-step mark (<1 point + 2 SE) passed at every horizon. The same IDs survived at every reported time, checked separately against the raw event lists. Hence zero observed SE on the paired differences. Absolute differences in nominal hit distance among the 854 primary losses averaged 7.375 m and reached 1,159.8 m. The integrator retried 15 / 2 steps across all 2,304 trajectories at 0.15 / 0.075 m respectively. Zero unresolved trajectories. Peak relative energy drift was 3.21×10⁻¹⁰ / 4.85×10⁻¹⁰ (<10⁻⁸ PASS).

**Verdict.** Unresolved under the frozen rule. Prompt survival was below 80% even at the outer edge (59.033% at 600), and the full edge spans at 300 and 600 failed. No advance. Parking requires a live-collision check over the same interval with an upper 95% energy ceiling. This collisionless calculation gives no deposited-heat estimate.

## Where the losses went

At the fine step, 854/2,048 left by 600 circuits. Their median first loss came at 44.81 circuits, 10th–90th percentiles 5.17–219.97. All carried 3.52 MeV to within 10⁻⁹ MeV (mean lost per birth 1.4678125 MeV). Pitch was positive for 425, negative for 429, with 10th/median/90th percentiles −0.7589 / −0.0051 / +0.7407. A total of 763 hits were at positive z. Splitting at the nominal joins |x| = 2.4 × 8.17757 m gives 290 / 322 hits on the +y / −y straights and 142 / 100 in the +x / −x bends. A hit location does not identify where drift accumulated.

Local u at impact had 10th/median/90th percentiles 0.9510 / 1.6890 / 3.5738. There were 153 on the u < 1 side and 701 on the u ≥1 side, with 220 in |u−1| <0.1. The side labels refer to the common 25 T boundary. On the static GC trajectories u is conserved to 8.88×10⁻¹⁰ in the isotropic losses. These labels alone do not determine the connectivity of each local mirror.

| Birth u | Isotropic starts | Lost by 600 | Loss rate |
|---|---:|---:|---:|
| <0.90 | 666 | 65 | 9.76% |
| 0.90–<1.00 | 178 | 88 | 49.44% |
| 1.00–<1.10 | 150 | 132 | 88.00% |
| 1.10–<1.30 | 82 | 58 | 70.73% |
| ≥1.30 | 972 | 511 | 52.57% |

**Separate stratified check.** Each row has 16 positions and both pitch signs. u was stratified uniformly in 128 subintervals and the position drawn from feasible n²dV at that u. These are conditional counts. Both step sizes gave the same 600-circuit counts.

| Birth u | Fine survivors at 50 / 100 / 300 / 600, out of 32 |
|---|---:|
| 0.90–0.95 | 26 / 26 / 26 / 26 |
| 0.95–1.00 | 14 / 14 / 12 / 12 |
| 1.00–1.05 | 18 / 14 / 2 / 0 |
| 1.05–1.10 | 26 / 24 / 16 / 16 |
| 1.10–1.15 | 30 / 24 / 12 / 12 |
| 1.15–1.20 | 29 / 20 / 12 / 8 |
| 1.20–1.25 | 32 / 28 / 22 / 18 |
| 1.25–1.30 | 32 / 28 / 16 / 14 |

The barely trapped band was particularly vulnerable. The larger population at u ≥1.3 supplied 511/854 (59.84%) of all isotropic losses. This supports the chair's concern about poor protection beyond leading order. The experiment does not isolate a bend-driven mechanism.

## Forecast score and cost

| Frozen event | Probability | Observed | Binary Brier loss |
|---|---:|---|---:|
| Orbit-model pass | 60% | Yes | 0.1600 |
| Given pass, survival ≥90% | 35% | No | 0.1225 |
| Given pass, 80–<90% | 35% | No | 0.1225 |
| Given pass, <80% | 30% | Yes, 58.301% central | 0.4900 |
| Paired step inside mark | 80% | Yes | 0.0400 |

The three survival bins score the measured value. All tested edges fall in the same bin. The categorical Brier sum is 0.735. The separate edge-resolution condition still failed.

Rule W totals were **2.53 / 30 CPU min** for the map, including the invalid pilot, remap and distance witnesses, and 3.20 min of CPU slot wall time across all CPU launches including tests and file checks. GPU job times were 84.313 s for controls and probe, 1,966.703 s for gates and 410.687 s for production. Even charging 388 s frozen for other desks gives **41.03 / 75 GPU min**, about 34.56 active. The agent spent about 1.12 / 12 hours through scoring and verification. Zero CU. Twelve targeted tests passed. Production held up T-398 for 6.85 minutes. Its downstream cost is unassessed.

All required collisionless stages ran. The failed edge criterion, low survival and clearance witness leave little decision value in optional compact or published waypoint comparisons here. Neither ran. Reproduction uses [the driver](../scripts/t397_linked_mirror_alphas.py) via Rule W with self-reporting, CPU stages `tube map audit`, GPU `probe`, CPU `wires`, GPU `gates production`, then CPU `publish`. Each stage is a separate launch. Local loss arrays and per-group checkpoints are in `logs/t397`.
