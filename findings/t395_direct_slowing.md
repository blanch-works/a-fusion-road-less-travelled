# T-395 · Direct alpha slowing in the 15 T straight throat, stage 0

**Stage 0 passed. The complete 2,188-birth calculation still prices at 94.75 GPU hours.** Matching the double-precision rounding order restored every frozen count. The field takes about 88% of a step. Measured throughput stays nearly flat per path up to 8,704 live paths. At a fixed time cap, 8,192 paths buy about half the sampling error of 2,188 for similar elapsed time. The slowest birth sets a different cost for completion.

**Retention remains UNRESOLVED.** The 85% retained and 10-point hot-loss marks require a separate decision and forecast. Neither pilot nor production ran. [Driver](../scripts/t395_direct_slowing.py), [tests](../tests/test_t395_direct_slowing.py) and [stage data](t395_direct_slowing.json).

## Frozen plan before scoring

[Brief](../notes/t390_t392_reopening_tests.md#L88). T-347 already runs [up to 1,024 steps per launch](../scripts/t347_straight_throat.py#L1175) with [the loop inside T-293](../scripts/t293_orbits.py#L312). Measure the new code at one and many steps per launch. The historical comparison is 2,000 steps/s per particle. The chair assigns 70% to exact frozen counts (90% within 2 SE), 65% to 10× and 35% to 30× speed at 2,188 births, 50% to finishing that batch in 12 hours and 70% in 24 hours.

Use T-347's 15 T geometry, 25 T straight plateaus, zero electric field, 30 keV e/D/T bath, peak density 2.44 × 10²⁰ m⁻³ and local density factor max(0, 1 − (r/a)⁴). For physical blocks use the first N saved batch-0 births in archive order at 3.52 MeV with their own signed pitch, including all well births. Follow T-293's RK4 guiding centre. Stop at first gyro-envelope contact with the 1 m wall or E ≤30 keV. Use T-297's vector collision in a local velocity frame, one parallel and two tangent kicks, with pre-kick species heat rates and Euler bias. No pitch rule. Keep the guiding-centre location fixed during a kick. Use signed Philox stream IDs 3950000 onwards with particle ID and absolute fine-step counter. The 0.10 m step at birth shares the two 0.05 m draws. Time step stays fixed during each run.

Apply these tests in order and stop at the first failed gate.

1. **Identity.** Synthetic tests and direct checks of the imported formulas, Philox known answer. All states, counters, events and accumulated ledgers must agree byte for byte on 256 births × 4,096 steps at K = 16, 256 and 4,096 against K = 1. Reload an interrupted calculation and require the same bytes. Test compaction with forced early finishes. No invalid paths.
2. **Frozen speed.** T-347 starts, paired signs, streams 3470020 and 3470021, pitch scattering only. At 3.5 MeV / 1 ms and 1 MeV / 3.5 ms require exactly 44, 51 and 66, 79 losses per 256 held-out below and above the face. Also require the four full near-face counts 104, 102, 141, 165 per 512. Compare first-hit counts at 5, 10, 20, 50 and 100% of the horizons. Report any mismatches. Check maximum relative energy drift ≤5 × 10⁻⁶. Exact counts at the horizons are the gate.
3. **Invariants and homogeneous slowing.** Collisionless, 256 births × 32,768 steps, require magnetic moment unchanged and peak relative kinetic drift ≤5 × 10⁻⁶. In the homogeneous no-wall operator, 16,384 paths, 1,024 steps per τ★, all must reach 30 keV within 256 τ★. Compare mean passage time and e/D/T heats with T-297's exact integral to this handoff. Require time error ≤max(0.5%, 4 SE), each heat error ≤max(0.25 point of birth energy, 4 SE), integral heat sum 3,490 keV within 10⁻⁵ keV and absolute mean ledger residual ≤4 SE. These follow T-297's finest-level allowances. Check the vector update against a one-step reference.
4. **Step and ledger.** Use 2,188 matched independent births for 1 ms, same fine noise, 0.10 and 0.05 m. Require each absolute change plus two paired SE ≤1 point for cumulative hit fraction, gross wall energy and hot wall energy. Require absolute mean energy ledger residual ≤3 SE for each mesh, including wall, handoff, live energy and bias. Resolve deterministic orbit drift separately (peak cumulative absolute net drift relative to birth energy ≤5 × 10⁻⁶). Zero invalid states. This checks early loss and the energy ledger. Long-time convergence remains open.
5. **Price only after passing.** For 256, 2,188 and 8,192 births take median wall time of three warmed 4,096-step trials per K = 1, 16, 256, 1,024, plus 4,096 where the 1,024 timing projects a launch under 1.8 s. Include live-ID compaction, exclude one-off table compilation and checkpoint writes. Select the fastest measured median for each N. Then measure 1 ms per batch, reporting live particle-steps/s, step depth/s, seconds per simulated ms and live fraction. At 2,188 measure paired short blocks for RK4 plus endpoint field only, adding diagnostics and then collisions. Use differences as estimates of bookkeeping and collision costs, record raw times and noise. Time a mixed-precision candidate separately. Price only, with no substitution for the validated calculation.
6. **Reprice.** Use [T-394's clock and tail scenario](t394_straight_throat_bracket.md#L86), including the median maximum inverse density among N births. Take the larger of the aggregate work and slowest lane times. Use the 256-birth step depth rate for the sparse tail and show sensitivity to the 2,188 rate. Price fixed time and the unadopted step following the instantaneous speed. A forecast is no authorisation for a pilot.

Use the local GPU through Rule W in jobs capped below 20 minutes each. Estimate 15–30 GPU minutes for the controls and timing, hard total 90 min, 10 agent hours, 0 CU. Archive and mirror completed units and resumable states. An earlier failure saves the remaining measurements. Existing data cannot demonstrate kernel equivalence, collision coupling or new timing. A stage-0 pass and a sufficiently fast result would let the chair consider a direct run. A slow result goes back for an owner decision.

### Timing extensions requested by the chair

Only after the remaining controls pass, add 512-step blocks on 3,072 to 7,168 paths at 1,024-path spacing and at 32,768 and 65,536. Compare three warmed trials at K 16 and K 256 (128 at 32,768, 64 at 65,536 to protect the display). Quote the first tested N down 20% from the 256-path best short-block depth rate. Keep the three original sweeps and 1 ms runs. Depth rate times actual active fraction gives the average rate per initial particle.

Estimate the costs at 2,188 by seven alternating-order rounds of 1,024 steps after warm-up. A separate RK4 probe uses local birth coefficients with weak position dependence to keep each substep live. Its cost estimates the guiding-centre algebra. Subtract it from direct RK4 with endpoint field for field cost. Measure bookkeeping and collisions by successive differences. Keep signed differences and the raw scatter. A second probe uses a periodic 16,384 × 17 × 17 trilinear grid of the 12 coefficients, at ±1.5 m across the tube. Report the measured time and interpolation error against the original evaluator on the same 2,188 starts. A useful grid would need the kinetic effect of the field error below 5 × 10⁻⁶ and to pass the actual controls including exact contact counts. A throughput estimate gives no such assurance.

Price options via the slowest-path scenario above. Invert the T-394 mean first-passage integral at each saved birth density, counting residual energy until handoff, to estimate the cap times leaving 1 and 3 points. Also quote the more conservative fixed-radius caps counting a full birth per unfinished path. In a real run the interval must use actual live energy and include every path still able to escape. Use the measured sparse rate for cap cost, the T-394 occupation integral for the speed-dependent step, and the measured ratios at 2,188 to estimate table and mixed-precision times. Keep these planning cases separate from the validated calculation.

## Controls on the current kernel

**Identity passed.** All nine [tests](../tests/test_t395_direct_slowing.py) passed, including the collision update against T-297 and forced compaction of every third ID. State, counters, event status and energy ledgers on 256 paths × 4,096 steps matched K = 1 byte for byte at K = 16, 256 and 4,096. A separate run stopped at step 1,537 and reloaded the D copy to the same bytes. No exits or invalid paths. State SHA-256 `e1fe2bf1d433242be1a4be41f7cd0fc02a05adffeb9871d99590ec2efd58512a`.

### Exact frozen replay

**Pass.** Both signed samples matched at every recorded fraction of the horizon (40/40 totals). No gate changed. The full restored replay cost 174.545 GPU-slot seconds. These values score both the chair's exact and within-2-SE forecasts.

| Energy / horizon | Odd below / 256 | Odd above / 256 | All below / 512 | All above / 512 | Peak drift vs 5 × 10⁻⁶ |
|---|---:|---:|---:|---:|---:|
| 3.5 MeV / 1 ms | 44 | 51 | 104 | 102 | 7.48299 × 10⁻⁷ |
| 1 MeV / 3.5 ms | 66 | 79 | 141 | 165 | 1.33487 × 10⁻⁶ |

### Invariants and homogeneous passage

**Pass.** Magnetic moment was unchanged on the collisionless 256-path block, 26 exits, 230 live. Peak relative kinetic drift was 1.93850 × 10⁻⁷ against 5 × 10⁻⁶. All 16,384 no-wall paths reached 30 keV within 256 τ★. Mean passage took 80.745783 τ★ versus 80.677603, an error of +0.08451% against 0.5%. Mean residual was −0.8303 keV, −0.230 SE against ±4. Exact heat sum was 3,490.000000 keV within 10⁻⁵ keV.

| Bath | Mean keV | Exact keV | Error keV | Limit keV |
|---|---:|---:|---:|---:|
| e | 2143.12725 | 2143.54944 | −0.42219 | 9.55113 |
| D | 798.73818 | 797.64001 | +1.09817 | 8.8 |
| T | 549.75477 | 548.81055 | +0.94422 | 8.8 |

### Matched mesh and full ledger

**Pass.** For 2,188 matched births through 1 ms, coarse minus fine. Each absolute shift plus 2 paired SE must be ≤1 point. Hits were 185 on 0.10 m and 184 on 0.05 m. There were no invalid states or handoffs.

| Quantity | Shift, points | SE, points | Upper, points |
|---|---:|---:|---:|
| First hits | +0.045704 | 0.079173 | 0.204051 |
| Gross wall energy | +0.045711 | 0.079098 | 0.203907 |
| Wall energy ≥1 MeV | +0.045711 | 0.079098 | 0.203907 |

Mean residuals were −0.981408 and −0.956487 keV per birth (−1.899 and −1.848 SE, limit ±3). Peak relative orbit drift was 9.92312 × 10⁻⁷ and 7.10546 × 10⁻⁸ (limit 5 × 10⁻⁶). The block checks early loss. Its 2,003 and 2,004 live particles leave the slowing tail untested. The three controls took 215.884 GPU-slot seconds.

## Why the initial replay failed

Plan `c9172ec` and implementation `08e0206` were pushed before scoring. The original block passed seven tests, restart and K independence. Its first exact 3.5 MeV count failure stopped the job. The [data](t395_direct_slowing.json) preserve the original and intermediate attempts. The chair authorised diagnosis and repair with all gates unchanged. The first two jobs occupied 68.047 and 63.006 GPU-slot seconds.

T-347's [host loop](../scripts/t347_straight_throat.py#L1175) issued up to 1,024 steps at once. The old push already did RK4, wall tests and pitch scattering [inside that loop on the device](../scripts/t293_orbits.py#L309). The initial 3.5 MeV frozen control also used K = 1,024. Its 129,918 steps took 127 launches and 60.624561 s of stepping including compaction. That is 229,311,307 live particle-steps, **3.78248 million live steps/s**, **2,142.99 steps/s per surviving particle**, **60.625 s per simulated ms** or **466.64 µs per step**. Even a hypothetical 0.5 ms per launch would cost only 0.0635 s of the 60.625 s. The single-launch-per-step premise is ruled out.

### First divergence

**The frozen rotation differs by one double-precision increment on the first step.** Among the held-out rows, 9 hits occurred only in the archive and 4 only in the replay below the face, with 8 each above. For the first eight changed IDs on each side, both pushes on the same input with scattering disabled yielded identical bytes. The Philox fine counters 0 and 1 gave the same scalar and vector normal sums on all 16. No path had hit the wall. With scattering on, 10 state entries differed. First example, row 1027, parallel speed −12,198,314.372053917 versus −12,198,314.372053916 m/s. The two transverse normals were 0.14616150902955088 and −1.1267837723526837.

The compiled forward kernels explain the rounding difference. At the final rotation ξ cos δ + b c, where b = √(1 − ξ²) sin δ and c is the first normal divided by the length of the pair, T-293 (Warp module 097f914) multiplies b c then issues a double fused multiply-add on ξ cos δ. T-395 (665a387) multiplies ξ cos δ then fuses b c. This precision difference is avoidable. The repaired rotation uses an explicit fused operation in T-293 order. Diagnostic plan `6170602`, tracer comparison `2119ae2`, GPU-slot cost 64.107 s including compilation.

### Where the first correction stopped

**Fail.** The first correction restored agreement on all 16 first steps. Identity and eight tests passed in 79.369 s. The 3.5 MeV check in 62.276 s (`94fbfe0`) gave 50 / 44 and 52 / 51 on odd pairs, 108 / 104 and 112 / 102 on all pairs. In the next 16-path trace (`e194608`) the two kernels agreed through step 289. Row 1566 differed in parallel velocity on step 290. Disabling the kick still gave 1,572,603.318201394 and 1,572,603.3182013943 m/s. The normal sums agreed on every step and no wall had been reached.

The sealed derivative called inside the new push compiles differently. In the parallel acceleration numerator Bˢ dUₛ + B¹ dU₁ + B² dU₂, T-293 rounds the B¹ term then fuses Bˢ in all four RK stages. The recompiled T-395 (37c7900) does the reverse in stages one and two. The B-parallel denominator in both modules rounds the s term first in stages one and two, then the 1 term first in stages three and four. The repaired zero-electric-field derivative fixes both sums in the reference order.

### Direct versus sealed after pinning the arithmetic

The derivative repair reproduced the shared step 290. By step 1,024, 6 of 11,520 state elements differed across the full sample. The first of those three paths to split was row 1101, step 580, parallel speed −1,004,967.3646210105 versus −1,004,967.3646210104 m/s. No-kick states and normal sums agreed. T-293's endpoint radius fuses the second coordinate square into the rounded first. The new compiler did the reverse. Pinning that order too (`0f75d71`) gave **exact equality of all five state entries on all surviving rows at steps 1, 290, 1,024, 2,048, 3,072 and 4,096**. The two unsuccessful diagnostic checks and identity job took 13.255, 7.210 and 23.541 GPU-slot seconds.

The first two [paired diagnostics](../tests/test_t395_direct_slowing.py) used full-deck particle IDs and recorded both kernels per step. The second cost 68.599 GPU-slot seconds. Equality of the signed counts required matching the double-precision operation order in the rotation, derivative and endpoint density. The stream, push order, wall criterion and tolerances stayed fixed.

## Where the step time goes

**The field dominates.** At 2,188 births the warmed full median was 468.6275 ms per 1,024 steps or 457.64 µs per step. The direct method calls the [axis interpolator and mapped field](../scripts/t293_orbits.py#L139) 13 and 29 times per RK4 step. At each of four stages it needs the centre and six displaced fields for centred derivatives of field strength and direction. The mapped field computes the metric, Jacobian, field magnitude and direction, then the endpoint evaluation supplies the wall radius and energy. These timings bundle FP64 arithmetic, table traffic and dependencies. They isolate the field workload, without identifying a hardware instruction bottleneck.

| Component | Paired median µs/step | Range over seven pairs | Paired median share |
|---|---:|---:|---:|
| Field evaluation and differencing | 414.49 | 397.06 to 418.63 | 87.56% |
| Guiding-centre algebra and RK4, surrogate | 44.92 | 44.25 to 46.42 | 9.68% |
| Collision update | 10.11 | 9.23 to 10.75 | 2.21% |
| Bookkeeping and wall checks | 3.27 | −16.71 to 4.21 | 0.69% |

Each row takes within-round differences and then the median. Separate medians need not sum to 100%. Subtraction of the unpaired mode medians in the JSON gives 90.66%, 9.82%, 2.22%, −2.70% respectively. The accounting cost is below the noise in that subtraction. A negative cost has no physical meaning. Replacing just the collision increments with single precision took 468.937 ms per block (0.99934×), with no measurable gain.

**Field table for pricing only.** The 454,557,696-byte grid (0.021897 m along, 0.1875 m across) took 3.60 s to prepare including compilation. Against direct fields at the 2,188 starts the maximum relative field-strength error was 0.00207014, 95th percentile 0.00015480. At fixed moment and parallel speed, the relative kinetic effect is the perpendicular energy share times the relative field error. To spend the entire 5 × 10⁻⁶ allowance on that term requires |δB/B| ≤ 5 × 10⁻⁶ divided by that share. The maximum effect was 0.00181379 (363× budget), with 294 exceedances. Physical radius error reached 35.40 mm. Even a pointwise pass would still require the trajectory controls and exact hit counts. This grid is unusable for a verdict.

The table plus RK4 took 87.939 ms per 1,024 steps. Adding full minus field-only median cost gives a nominal 5.47×, inflated by the noisy bookkeeping difference. Taking the median of seven paired ratios instead gives 4.61× (4.57–5.83×). Carry both as hypothetical prices. No speed is assigned to an accurate table.

## Launch size and throughput

**Median microseconds per step of batch depth** including compaction, three warmed 4,096-step trials each. The corresponding projected single K = 4,096 launches all exceeded 1.8 seconds, so that K was confined to the exact identity test.

| Births | K = 1 | 16 | 256 | 1,024 | Best K | Gain vs K = 1 |
|---|---:|---:|---:|---:|---:|---:|
| 256 | 736.55 | 500.53 | 458.92 | 471.67 | 256 | 1.605× |
| 2,188 | 815.73 | 504.70 | 458.20 | 456.86 | 1,024 | 1.786× |
| 8,192 | 901.72 | 510.13 | 479.49 | 479.42 | 1,024 | 1.881× |

**The first measured drop of at least 20% occurs at 8,705 live paths.** The 256-path short rate was 2,179.04 steps/s, so the cutoff was 1,743.24. The initial bracket was 8,192 to 32,768, then 8,192 to 9,216. The adjacent-size check resolved it to 8,704 → 8,705. Throughput peaks at 18.91 million steps/s on the measured grid and returns to about 17.8 million at 16,384, 24,576, 32,768 and 65,536. Sampling precision at a fixed physical horizon is cheap through 8,192. More births can still extend the slowest path.

| Births | Best K tested | Million live steps/s | Steps/s per path | Seconds/ms extrapolated |
|---:|---:|---:|---:|---:|
| 8,704 | 256 | 18.907 | 2172.2 | 59.98 |
| 8,705 | 256 | 14.133 | 1623.5 | 80.25 |
| 8,960 | 256 | 9.768 | 1090.2 | 119.51 |
| 9,216 | 256 | 10.053 | 1090.8 | 119.44 |
| 16,384 | 256 | 17.826 | 1088.0 | 119.75 |
| 24,576 | 256 | 17.812 | 724.8 | 179.77 |
| 32,768 | 128 | 17.802 | 543.3 | 239.81 |
| 65,536 | 64 | 17.799 | 271.6 | 479.72 |

All entries here are short probes of 512 steps with all paths live. The [JSON](t395_direct_slowing.json) stores every trial. The initial sizes are in `units.price.lane_per_s` and the complete sweep in `units.boundary.lane_per_s`.

### Measured 1 ms blocks

Each original birth ran for one physical millisecond or until wall contact. Each batch had 130,289 steps of depth. Lane rate means steps/s along a surviving trajectory. Per initial is live steps/s divided by initial N, including lost paths in the denominator. Time includes live ID compaction and excludes one-off preparation and checkpoint I/O.

| Births | K | Live at end | Live steps | Live steps/s | Lane/s | Per initial/s | Seconds/ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 256 | 230 | 30,415,573 | 500,749 | 2,145.0 | 1,956.1 | 60.740 |
| 2,188 | 1,024 | 2,000 | 264,302,106 | 4,319,196 | 2,129.2 | 1,974.0 | 61.192 |
| 8,192 | 1,024 | 7,503 | 991,310,288 | 16,473,431 | 2,165.1 | 2,010.9 | 60.176 |

## Cost to the 30 keV handoff or loss

**No validated complete run fits 12 hours.** Use the [T-394 fixed-radius, no-escape clock](t394_straight_throat_bracket.md#L86). Costs are elapsed GPU hours per independent batch. Work alone divides aggregate steps by the measured 2,188-path live rate. For elapsed time take the larger of work and the median longest path at 2,145.0 steps/s. The median maximum inverse density factors are 5.08, 6.65 and 11.83. Using the 2,188-path rate for that tail gives 40.99, 53.63, 95.46 h at fixed step. Radial motion, thermal diffusion, sparse tails below 256, early wall exits and restarts can move elapsed time. The two planning margins in the table use the upper T-347 ledger SD and have units of percentage points. Only fixed Δt has passed the early controls.

| Births | 2 SE retained | 2 SE hot | Work | **Fixed Δt** | Speed step | Mixed kick | Table | Table + speed |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 4.38 | 4.47 | 1.28 | 40.69 | 25.51 | 40.72 | 7.44 | 4.67 |
| 547 | 3.00 | 3.06 | 2.73 | 53.24 | 33.38 | 53.27 | 9.74 | 6.10 |
| 2,188 | 1.50 | 1.53 | 10.90 | 94.75 | 59.40 | 94.81 | 17.33 | 10.86 |

Tracking speed reduces expected steps from 77.48 to 48.57 million per unlost birth. It needs a separate convergence check as speed falls. The last three columns scale measured ratios at 2,188 into the sparse tail. Using the more stable paired table ratio gives 8.82, 11.54, 20.53 h at fixed step and 5.53, 7.23, 12.87 h tracking speed. The grid already fails the interpolation budget. No candidate has been substituted in the direct runs.

### Capping the slow tail

Let W be wall energy already lost and L the live energy, both in points of birth energy. Charging all live energy to the wall gives 100 − W − L retained. Crediting it all gives 100 − W. The accounting interval is L points wide, separate from sampling error. For hot losses a downward crossing of 1 MeV is reversible. Track all live particles. Later stochastic energy exchange with the bath also means these bookings are scenarios, without a pathwise bound on future energy gains.

| Scenario | Cap, physical s | Live / 65,536 | L points | At a full birth each | Fixed h | Speed h |
|---|---:|---:|---:|---:|---:|---:|
| 12 h fixed | 0.71123 | 8,814 | 2.539 | 13.449 | 12.00 | 11.84 |
| 24 h fixed | 1.42246 | 917 | 0.285 | 1.399 | 24.00 | 23.25 |
| 3 pt energy | 0.67680 | 10,522 | 3.000 | 16.055 | 11.42 | 11.27 |
| 3 pt count | 1.11158 | 1,966 | 0.602 | 3.000 | 18.75 | 18.31 |
| 1 pt energy | 0.94630 | 3,373 | 1.000 | 5.147 | 15.97 | 15.65 |
| 1 pt count | 1.57705 | 655 | 0.209 | 0.999 | 26.61 | 25.67 |

These are proxy widths from inverting the T-276 mean clock at the empirical 65,536 radii. The quadrature matched both T-394 clocks within 10⁻⁸ relative. For the speed-step cap the cost uses the largest partial occupation integral across those radii. Elapsed cap costs use the sparse rate at any of the three sizes. The count rows charge each remaining birth at 3.52 MeV. Neither rule replaces measuring the actual live ledger. A complete answer requires measured wall energy and its hot component through the slow tail.

## Forecast, recommendation and spend

| Chair forecast | Probability | Measured or priced result | Score |
|---|---:|---|---|
| Four held-out counts exact | 70% | 44, 51, 66, 79 | Hit after repair |
| Four counts within 2 SE | 90% | All differences zero | Hit |
| At least 10× at 2,188 | 65% | 1.065× vs 2,000/s, 1.786× vs new K = 1 | Miss |
| At least 30× at 2,188 | 35% | Same comparison | Miss |
| Complete 2,188 in ≤12 h | 50% | 94.75 h estimate | Miss on price |
| Complete 2,188 in ≤24 h | 70% | 94.75 h estimate | Miss on price |

**Recommendation to the chair.** Keep the validated fixed step. No method passing the controls prices a complete decisive run under 12 h. For a capped decision test, consider a precommitted 8,192-birth block at a 12-hour budget (about 0.71 physical seconds). The ledger proxy gives 0.78 points at 2 SE for retained and 0.79 for hot energy. The fixed-radius proxy adds 2.54 points of unresolved interval width. Keep only a conclusion that survives both live-energy bookings, sampling uncertainty and a long-time convergence check. A 16-hour budget buys roughly the 1-point width scenario. Long-time validation and restart overhead are additional. The chair and owner decide whether to fund any such run.

**Cost.** 1,207.758 local GPU-slot seconds (20 min 7.758 s) including failed starts, compile, tests and reporting, 46.931 s queue, longest job 215.884 s, zero paid units. Diagnosis through exact replay used 492.902 s of 900. About 47 agent minutes in total. The timing preflights stopped twice before timing data existed. T-396 appended a result to the shared note (2.063 s), then the cap consistency check caught a boundary rounding difference (3.864 s). The driver verifies the entire frozen section through T-395 and tests handoff at the same quotient as the quantile. All six stage results and seven final state archives matched their D mirrors byte for byte. Raw result `dacb523`. No physical alternative, tolerance change, pilot or production was adopted.
