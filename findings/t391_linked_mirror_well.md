# T-391 · Can a linked mirror make a vacuum well if we ask for one?

**PASS on the vacuum screen · PRELIMINARY.** R 4 trial 303 has a **+0.794146% vacuum well at s = 0.9** after 500 circuits against +0.20% required. Its field lines stay on nested tubes and meet every transform and resolution mark. The [old R 4 fit](t373_linked_mirror_search.md) had a −0.190943% hill. Asking for a well and widening the coil family together found a design that clears this gate. Pressure, particle losses and the traced tube's wall area and clearance remain open.

## Scoring plan

Under [D65](../notes/t390_t392_reopening_tests.md#L30) the following rules are fixed before any scores. Units below are percentages for wells and **percentage points** for differences. A positive well means the volume per unit flux decreases outwards.

1. Refit the four T-373 stage A continuation leaders. Use the completed 500-circuit reference at R 4 and the only completed references at R 3, 6 and 8 (64 circuits each). Require the same sign **and** absolute error ≤0.15 point at s = 0.9 on every one. A missing estimate fails. Stop on failure. These are known checks, all hills. Only the full pass can decide a new design.
2. Proxy on the direct 64-segment field, in T-373 section coordinates. Find the elliptic fixed point by Newton at 512 steps per period. Estimate the vertical squared launch radius f in units of a₀² from the linearised ellipse. Its flux per f in target units is Bₓ |J₁₂| / √(det J − (tr J/2)²), with J the half-turn map derivative. Trace vertically from the fixed point and adjust f by 0.9/s using the fitted section flux. Use a 16-circuit placement then 64 circuits at 256 RK4 steps per period, at most four 64-circuit attempts, |s − 0.9| ≤ 0.002. Require coverage and closure <0.005a on that line. Use W = 1 − U/U₀ there, U the line's ∫dl/|B| per circuit and U₀ twice the fixed-point period integral. No global fit or calibrated correction. The proxy uses just one surface so that the fit range outside the required tube cannot swing the result. Keep its finite-circuit phase error visible.
3. Stage A′ maximises proxy W subject to axis RMS ≤5%, normal RMS ≤2.5%, peak error ≤4%, measured R in [2.8, 8.2], T-373 clearance (target to filament ≥1.20 m, coil separation ≥0.40 m, curvature radius ≥0.30 m and monotone winding), and absolute axis and proxy-edge transforms in [0.08, 0.32]. Skip expensive evaluations of infeasible fits. Recheck the fit at 128 and 256 segments before promotion. Promote at most three distinct feasible designs at W ≥+0.30%, in descending W. Take the best per qualifying R first, then fill vacancies by W with a separation of ≥1 initial coordinate step in at least one variable from each prior pick of that R. Ties go to the earlier trial. Stop if none qualify.
4. Stage B′ uses T-373's 64-circuit coarse flux inversion, then its full 500 circuits at 256 steps per period, fixed point, ≥12 nested surfaces to s ≥0.9 (through the first at or beyond), closure <0.005a, coverage and no crossing. Require absolute transform 0.08–0.32 on axis and at the outermost nested surface, W(0.5) >0, W(0.9) ≥+0.20%, |ΔW(0.9)| ≤0.05 point for 250 → 500 circuits on the same launches and for 256 → 512 steps over the same 100 circuits. Step halving also requires volume change ≤0.5% and transform change ≤0.002. Report the 64 and 100 circuit cuts too. Use T-373's 32-label bounce action at s = 0.25, 0.5, 0.8 and u = 0.98, 1.01, 1.03, 1.1, 1.3, 2. Stop at the first complete pass. Only then time a probe for [stage C](../notes/t372_qiu_without_field_data.md#L102). No stage C run.

CPU only, single worker, launcher and Run Console, resume per trial. Allow 120 CPU min for A′ and 150 CPU min for B′. Count proxy validation within the A′ allowance as a precaution. No paid compute. The existing traces supply the cheapest validation targets. A direct rerun of the old fits cannot test the new objective. Each failed gate saves the remaining stages for the other queued work.

## Exact coil family and search

Use the [T-373 geometry and current fit](../scripts/t373_linked_mirror_search.py#L87) throughout unless changed here. Retain R = 3, 4, 6, 8, the twofold racetrack, 16 straight and 12 bend loops per period, the 2π twist cap, the target, the offset and all 28 nonnegative paired currents fitted on the same mesh. W in the following geometry denotes the existing bend ramp.

Widen each occupied face by **half its old interval width**, including d = 0. This keeps h ≤0.5 so the straight-end ramps can just meet. Negative d gives a bend crest. Unoccupied faces stay put.

| Variable in search order | Range | First step |
|---|---|---|
| h | 0.20 to 0.50 | 0.05 |
| d | −0.03 to 0.06 | 0.02 |
| ξ₀ | 0.18 to 0.48 | 0.03 |
| ι* | 0.05 to 0.26 | 0.02 |
| δ | ±0.30 | 0.05 |
| stand-off so | 0.8 to 1.2 | 0.05 |
| ellipticity se | 0.8 to 1.4 | 0.10 |
| centre shift cs | ±0.15 | 0.025 |
| c₂, s₂, c₃ | ±0.20, −0.40 to +0.20, ±0.20 | 0.05 |
| s₃, c₄, s₄ | ±0.20 | 0.05 |
| bc, bs | ±0.15 | 0.025 |
| jic, jis, joc, jos | ±0.30 | 0.025 |
| ic3, is3, oc3, os3 | ±0.30 | 0.025 |

Add a₀ W (s₃ sin 3θ + c₄ cos 4θ + s₄ sin 4θ) to the axial warp. Add the following to the T-373 second-harmonic join multiplier on both enlarged transverse coordinates before centre shift and rotation, using its same entry and exit Gaussians Ji, Jo of width 0.4 compact metres.

    W (bc cos 3θ + bs sin 3θ) + Ji (ic3 cos 3θ + is3 sin 3θ) + Jo (oc3 cos 3θ + os3 sin 3θ)

Start at the four old leaders (absent coefficients zero) and 32 fresh scrambled Sobol points (seed 391, 24 dimensions in table order, contiguous blocks of eight per R in increasing order). Displace each leader by (2u − 1) times the tabulated steps, multiplied by 0.5 for the first four, 1 for the last four of each block. Clip to the box. These starts explore the neighbourhood in which the tight clearance and normal marks are attainable.

From the best start per R take two coordinate sweeps (first step then half step), in increasing R within each sweep. Try + then −, clip, skip duplicates, accept the first improvement per coordinate. Feasible beats infeasible. Rank infeasible designs by the stage reached, then least total normalised constraint excess within that stage. After each improving sweep try extending the net move once. Stop after these sweeps or at the CPU cap with time reserved for finalist checks. Score every eligible trial for promotion.

## Chair's forecast

Proxy validates 80%, A′ promotes 55%, a promoted design clears the resolved full well 30%, any complete pass 22%. Given no pass, the named first failures are well shrinkage 45%, transform 25%, surfaces 15%. Score conditional events only where tested.

## Proxy validation · PASS

| R | Reference circuits | T-373 W(0.9) | Proxy W | Actual s | Error (points) | Same sign and ≤0.15 point |
|---|---:|---:|---:|---:|---:|---|
| 3 | 64 | −0.195228% | −0.198190% | 0.899575 | 0.002963 | PASS |
| 4 | 500 | −0.190943% | −0.072189% | 0.899390 | 0.118754 | PASS |
| 6 | 64 | −0.974358% | −1.033089% | 0.899365 | 0.058731 | PASS |
| 8 | 64 | −1.446978% | −1.520202% | 0.899297 | 0.073224 | PASS |

The proxy recovered all four hills in 24.859375 CPU s including the cross-checks. The largest discrepancy, R 4, exceeds the 0.10-point margin between the promotion and full well marks. A positive proxy therefore still needs the full trace.

The compiled FP64 CPU loop integrates the same direct Biot–Savart sum as T-373, with a different order of summation. Against each saved 64-circuit line nearest s = 0.9, absolute differences were below 10⁻¹³ for s, U, closure/a and transform. The largest |det J − 1| on axis was 3.53×10⁻⁸. Analytic circular fields with both signs of well recover W = 1 − (1 + 2αs)⁻¹ᐟ² to within 10⁻⁶ for α = ±0.01. The [driver](../scripts/t391_linked_mirror_well.py), [tests](../tests/test_t391_linked_mirror_well.py) and [numerical results](t391_linked_mirror_well.json) use fractional wells internally.

## Stage A′ · PASS

Both sweeps finished. Of 397 distinct trials including the four leaders and 32 fresh starts, 291 yielded a proxy, 288 met the other constraints and 89 also reached +0.30%. These are correlated search moves. Three designs advanced. Every entry below meets all marks except the two negative wells. All five have monotone winding.

| R, trial | Axis RMS ≤5% | Normal RMS ≤2.5% | Peak ≤4% | Measured R 2.8–8.2 | Filament ≥1.2 m | Spacing ≥0.4 m | Radius ≥0.3 m | Axis / edge ι 0.08–0.32 | Proxy W ≥+0.30% | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4, 303 | 1.76194% | 1.89234% | 0.85820% | 4.05482 | 1.200411 | 1.036475 | 0.822722 | 0.108085 / 0.102686 | +1.011079% | PASS, first |
| 4, 302 | 1.76057% | 1.89063% | 0.85026% | 4.05450 | 1.200411 | 1.036475 | 0.822722 | 0.107910 / 0.102769 | +0.989162% | PASS, second |
| 3, 260 | 1.94076% | 2.23644% | 1.08597% | 3.04162 | 1.200901 | 1.053080 | 1.086379 | 0.088267 / 0.088334 | +0.615708% | PASS, third |
| 6, 353 | 1.81017% | 1.79619% | 1.11052% | 6.10898 | 1.201229 | 1.131326 | 1.102527 | 0.091672 / 0.088326 | −0.458947% | FAIL well |
| 8, 395 | 1.78687% | 1.53880% | 1.68588% | 8.19900 | 1.215502 | 1.158567 | 0.863518 | 0.120711 / 0.117997 | −0.607261% | FAIL well |

Both R 4 picks came from Sobol start 3 in that group. Their entry sin 3θ coefficients are −0.027257822 and −0.002257822, one first step apart. All other coordinates coincide. The R 3 pick came from the old R 3 leader. Full coordinates and 128/256-segment rechecks are in `stageA.promoted`. All rechecks passed. The maximum relative 64/128-segment field discrepancy at 2,048 points per pick was below 1.52×10⁻¹⁵. Peak compact currents were 35.0255, 35.0244 and 33.1105 MA in promotion order. The sampled target margins of 0.411, 0.411 and 0.901 mm need particular caution in any mechanical reading. They give no assurance of continuous or traced clearance.

## Stage B′ · PASS on the first full trace

**R 4 trial 303** used 64 filament samples, a coarse 64-circuit launch inversion, then 500 circuits with 256 steps per period and 32 bounce labels. The stop rule leaves R 4 trial 302 and R 3 trial 260 unrun at B′. All B′ values below are from `stageB.rows.trial303`. The traced-axis mirror ratio is 4.0297485.

| Mark | Measured | Verdict |
|---|---|---|
| Fixed point found | residual 1.48×10⁻¹², det J 0.999999966 | PASS |
| ≥12 nested through s = 0.9 | 16 inside plus the first beyond, 22 in total to s = 1.489178 | PASS |
| Closure <0.005a, angular coverage, no crossing | worst 0.00406208a, all 22 covered, no crossing | PASS |
| Axis and outer edge transform 0.08–0.32 | 0.108085 and 0.098013, with 0.102821 at s = 0.897700 | PASS |
| W(0.5) >0 | +0.462443% | PASS |
| W(0.9) ≥+0.20% | +0.794146% | PASS |
| 250 → 500 circuits, ΔW(0.9) ≤0.05 point | 0.0126686 point | PASS |
| 256 → 512 steps, ΔW(0.9) ≤0.05 point | 0.0000826753 point | PASS |
| Same step check, volume ≤0.5% | 0.147886% on 22 common surfaces | PASS |
| Same step check, transform ≤0.002 | maximum 0.0000176373 | PASS |

W(0.9) on identical launches at 64, 100, 250 and 500 circuits is +1.006245%, +0.827408%, +0.806814% and +0.794146%. The 64-circuit result differs from 500 by 0.212100 point. The last doubling is the predeclared circuit check. Both step sizes were compared over the first 100 circuits. The proxy overestimated the final well by 0.216933 point, beyond every error on the four old hills.

**Bounce action.** Across the 32 labels, the worst standard deviation divided by mean was **0.979742% for u ≥1.01**, at s = 0.8 and u = 2. Every label there had a complete central well. At u = 0.98 the trapped counts for s = 0.25, 0.5 and 0.8 were 0, 4 and 13 of 32. The respective spreads were undefined, 5.15448% and **20.24835%**. There were 183 departures from the most common well topology across the 18 groups, all at u ≤1.1. These diagnostics have no pass mark. Barely trapped particles merit particular attention in a loss test.

The measured volume weighting gives ∫(1−s²)²dV/V = 0.5342204 and a traced to target length-scale ratio of 0.993073. With the assumed pressure profile and 25 T on axis, the estimated central β is 17.1770% at compact size and 9.34997% at 1.5×. The equilibrium at that pressure remains untested. This search changes the verdict for our own vacuum family. It does not isolate which shaping change earned the improvement or reproduce Qiu's field.

The fixed point sits 0.6920a₀ from the target centre at the straight midpoint. Even the **target** spacing to the nearest filament scales from 1.200411 m at the A′ size to 1.192095 m if the whole field is shrunk to the compact traced volume. The frozen A′ clearance test is on the former. The shape of the traced tube matters for a build.

## Forecast score and cost

The four forecast events all occurred. Proxy validation (80%) and promotion (55%) were hits on the likely side. The resolved well (30%) and complete B′ pass (22%) were surprises. The binary Brier losses are 0.0400, 0.2025, 0.4900 and 0.6084 respectively. The predicted failure causes are void. The proxy did shrink on the full check and the remaining margin was +0.594146 point.

The Rule W launcher ran one idle-priority CPU worker. Validation used 24.859375 s and A′ 1,413.90625 s, together **23.9794 of 120 CPU min**. B′ used **7.4271 of 150 CPU min** (445.625 s). These are final process times from the launcher logs. The published JSON freezes each stage just before the final file writes, within 0.08 s of those totals. The two pytest jobs took about 36 and 20 wall seconds separately. Eight tests passed before validation, then all 11 before B′. No GPU kernels ran and cost was 0 CU.

Using the saved references avoided four new traces. Two sweeps earned a decision on the first full candidate. The two unneeded passes would have cost about 15 more CPU minutes at that rate. Other CPU jobs queued during the search and full trace. Their downstream cost is unassessed.

## Timing probe

**Stage C earned a cost estimate only.** The probe took 7.89 CPU seconds. Total process time for validation, A′, B′ and the probe was 31.54 CPU minutes. The final driver was exercised in probe mode after the 11 tests. No production births, orbit-loss scoring or stage C run.

**Measured on the CPU.** Three warm timings of the [T-370 direct Boris kernel](../scripts/t370_w7x_orbits.py#L448), 16 synthetic starts × 2,000 steps, gave median 0.500 s for 3,584 terms on trial 303 and 0.84375 s for 6,400 terms on the reference. Maximum relative energy drift was below 6.67×10⁻¹⁵. Direct field sampling took 1.015625 s for 8,192 points. At that rate a nominal 49 × 49 transverse patch at 256 and 512 stations costs 1.27 and 2.54 CPU min respectively, 3.81 min together. Actual padding and aspect ratio, map construction and validation remain unpriced within the proposed 30 CPU min.

**Projected GPU minutes per candidate.** The measured CPU ratio 0.59259 applied to [T-370's GPU time](t370_w7x_real_field.json) per direct step gives 308.5 steps/s per path for 256 paths. Use its measured 102,564 steps/s for interpolated full orbits and two guiding-centre rates of 4,415 and 1,305 steps/s per path at 64 and 8,192 paths. The two scenarios transfer these rates to the new field. Actual GPU performance on this field is unmeasured.

| Size | Circuit (m) | Main kernels | Including both K checks | Also including optional H |
|---|---:|---:|---:|---:|
| Compact | 95.013 | 22.82–33.86 | 25.55–43.09 | 27.49–49.62 |
| 1.5× | 142.519 | 31.42–47.58 | 35.52–61.43 | 38.41–71.23 |

The projection allows two circuits of direct and gridded Boris comparison, both phases of the 1 ms interpolated ensemble, the matched guiding centres and 600 circuits for 2,048 + 256 starts together at 0.15 and 0.075 m without early exits. Boris uses 0.798837 mm at 3.52 MeV for 85 steps per gyroperiod at 25 T. The additional [orbit-scale comparisons](../notes/t372_qiu_without_field_data.md#L19) use K = 0.04 and 0.102 for 571 circuits each and optionally H at K = 0.072 for 808 circuits, costed at 0.15 m. At 1.5× the slower case with H leaves 3.77 GPU minutes under the proposed 75. Compilation, controls, retries and any collisional follow-up are unpriced. Neither time cap is assured.

## Limits and slips

The proxy gate covered four known hills, including three with only coarse references. The positive well decision rests on the 500-circuit calculation. The two R 4 promotions are close neighbours. The nominal Sobol starts cover local neighbourhoods, and capped target twist can make distinct inputs physically equivalent. The 397 trials count parameter vectors. No threshold changed, no run was discarded and no additional design was traced after the pass. Independent reproduction is outstanding. As a rough implementation allowance, reproducing trial 303 from the recorded parameters would take about 10 CPU minutes plus review. A traced wall and clearance reconstruction needs a separate mesh check, estimated at 1–2 hours of work. The physics and engineering decisions beyond this screen belong to the chair.
