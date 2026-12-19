# T-394 · Can a sampling allowance rescue the straight-throat bracket?

**UNRESOLVED against 85% at 30 keV in the 15 T straight-throat figure-eight.** Both laws passed calibration. The optimistic law then predicted too many losses in four held-out comparisons. Just below the face at 3.5 MeV and 1 ms it gave 29.952594% against 17.187500% observed, a 5.800348 SE gap against a mark of 2. The pessimistic law passed. The pair fails as a bracket, so there is no new retention estimate for dossier 08.

## Frozen scoring plan

Use the [T-394 rule](../notes/t390_t392_reopening_tests.md#L76) and [T-393 stages](../notes/t390_t392_reopening_tests.md#L60). Keep T-390's shape-3 cumulative Erlang law, energy dependence, pitch band, traces, grids, launch classes and pairing. Scale the threshold by one number s per law across all energies, times and starts, so the two clock rates become κ/s. Keep [P](t393_straight_throat_bracket.md#L23) at its archived full precision 0.6166662445379381 (0.61666624454 rounded), with no refit.

**Calibration, even pairs only.** On the 4× grid compare means at 5, 10, 20, 50 and 100% of the 1 ms and 3.5 ms horizons (3.5 MeV and 1 MeV), separately below and above the face. A wall hit at the endpoint counts. Require O ≤ the one-sided 97.5% upper limit at all 20 comparisons. Use T-385's mean of the two loss flags per start, n = 128 starts, k = total sign losses / 2. Use the Clopper–Pearson formula U = Beta⁻¹(0.975, k + 1, n − k), U = 1 at k = n. A split pair contributes ½. For half-integer totals this uses the continuous beta formula at the observed fraction. Record the adjacent integer limits to expose the convention. Exact binomial coverage applies to Bernoulli counts. The paired responses can take three values.

Use T-394's smallest positive common s. Loss decreases with s. Bracket the boundary with P as the initial trial, check that it violates at least one O limit, then bisect in log s to relative width below 10⁻⁹. Save the feasible endpoint, rejected neighbour and binding row. Also report whether unity already satisfies all training limits, since T-393's previous search for O started at 1. Use only the minimum for scoring. Where relevant the published T-390 check already describes unity. If calibration is infeasible, stop. Commit and push both laws before held-out scoring.

1. **Held-out bounds.** Use T-385's odd near-face pairs and all ordinary passing and leg-trapped starts. For each of 40 comparisons per law, require observed minus P ≤ 2 SE and O minus observed ≤ 2 SE at 4×. Use each model's paired residual SE with the T-385 perfect-correlation floor at earlier times and for ordinary starts. Require each absolute 2× to 4× shift ≤ 0.5 percentage point. T-390's unit-scale results are public. This checks the prescribed bounds on the same holdout.
2. **Blind 2 MeV.** Only after a pass, commit and push both loss predictions on both sides at all five times before tracing. Use T-347's deck and tracer, 256 pairs per side, 1.75 ms, stream 3900000, cap 30 GPU minutes. Every observation must lie between O and P allowing 2.5 SE at each end.
3. **Production.** Only after both checks pass, use 65,536 matched births at 30 keV under each law on 2× and 4×. Report retention and points lost at ≥1 MeV including prompt and overflow, check energy closure and mesh sensitivity. On the refined grid both retentions ≥85% and P hot loss ≤10 points resolve a pass. Both below 85% resolve a miss. Otherwise report width and leave retention unresolved.

Stop at the first failure. Existing traces test both bounds in seconds and leave the GPU free until a blind check can affect the verdict. Budget under 5 CPU minutes and 30 GPU minutes locally, 0 CU. The chair forecasts 85% for calibration, 65% for each subsequent check conditional on reaching it, then 30/62/8% below/straddling/above. Overall 11% resolved miss, 3% resolved pass, 86% unresolved including 22% for a printed straddle around 72–87%.

## Frozen laws from the even pairs

**Calibration passed.** P covers 20/20 observed fractions with the T-393 multiplier 0.6166662445379381. Its limiting row was 3.5 MeV above the face at 0.20 ms (9/256). O covers 20/20 upper limits with the minimum common multiplier **0.8897564681434691**. The next lower trial, 0.889756467729144, fails at 3.5 MeV above the face at 1.00 ms. With 51/256 sign losses (19.921875%, k = 25.5 of 128), the upper limit is 27.8984568245% and O predicts 27.8984568223%. The adjacent integer limits are 27.467202% and 28.328724%.

| Law | Threshold multiplier | Clock at 3.5 MeV, s⁻¹ | Clock at 1 MeV, s⁻¹ |
|---|---:|---:|---:|
| P | 0.6166662445379381 | 4205.548211 | 4334.568006 |
| O | 0.8897564681434691 | 2914.752198 | 3004.172344 |

The eight zero counts now allow up to 2.840805% loss each. O's largest prediction there is 2.618382% (1 MeV below, 0.350 ms). The unscaled T-390 law already satisfies 20/20 upper limits, even rounding all half counts down. The specified minimum therefore shortens the dwell threshold relative to T-390. O predicts less loss than P and more than T-390.

## Stage 1 · Held-out bounds

**Failed.** P passes 40/40 and O passes 36/40. Both pass mesh refinement 40/40. The table shows counts passed and the maximum signed discrepancy in the tested direction. For P this is (observed − predicted)/SE, for O it is (predicted − observed)/SE. Negative values are inside the required side of the bound.

| Check | Mark | P passed | P maximum | O passed | O maximum |
|---|---:|---:|---:|---:|---:|
| Near-face horizons | ≤2 SE | 4/4 | −6.703822 | **1/4** | **5.800348** |
| Near-face earlier times | ≤2 SE | 16/16 | −0.367327 | **15/16** | **2.108697** |
| Ordinary horizons | ≤2 SE | 4/4 | −0.256255 | 4/4 | 0.684192 |
| Ordinary earlier times | ≤2 SE | 16/16 | −0.000024 | 16/16 | 1.124917 |
| Absolute 2× to 4× shift | ≤0.5 point | 40/40 | 0.217646 | 40/40 | 0.203011 |

The table lists all four failures. Each row is a cumulative fraction of lost paths for 128 odd starts with two signs each. Predictions and observations are percentages. The last two columns give O's gate SE in percentage points and the signed discrepancy in SE. At 1.75 ms the perfect-correlation floor raises the paired SE from 2.364628 to 3.662053 points. The other three rows use the paired residual SE.

| MeV | Side | ms | Lost | Direct % | P 4× % | O 2× % | O 4× % | O SE | O discrepancy |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 3.5 | Below | 1.00 | 44/256 | 17.187500 | 47.518332 | 30.155604 | 29.952594 | 2.200746 | **5.800348** |
| 3.5 | Above | 1.00 | 51/256 | 19.921875 | 44.707503 | 28.137693 | 28.022488 | 2.346272 | **3.452546** |
| 1.0 | Below | 1.75 | 37/256 | 14.453125 | 35.838750 | 22.244183 | 22.175284 | 3.662053 | **2.108697** |
| 1.0 | Below | 3.50 | 66/256 | 25.781250 | 51.723741 | 37.170489 | 37.108352 | 2.824325 | **4.010552** |

The remaining near-face horizon (1 MeV above) passed at 1.798698 SE. The worst miss exceeds the 2 SE allowance by 8.363602 points. The signs of the two laws' discrepancies explain the failure. Both predict more loss than observed at every near-face horizon. An upper limit on the training loss fraction permits a law that loses too much to serve as the optimistic bound on new starts.

### Why rounding cannot change the verdict

At the 3.5 MeV lower-side horizon [T-390 at s = 1](t390_straight_throat_dwell.md#L50) had mean residual 0.0784294551 and paired SE 0.0220418941 (3.558199 SE). Every s ≤ 1 increases or preserves each predicted probability. Write the increases as aᵢ ∈ [0, 1] with mean d. Since aᵢ² ≤ aᵢ, SE(a) ≤ √(d/127). By the triangle inequality the new paired SE increases by at most that amount. The excess over the allowed 2 SE is therefore at least

> 0.0784294551 − 2 × 0.0220418941 + d − 2√(d/127) ≥ 0.0784294551 − 2 × 0.0220418941 − 1/127 ≈ 0.02647165.

That leaves at least **2.64716 points** beyond the mark. Unity already passes every training comparison at the lower adjacent integer limits. Thus either rounding convention also gives a minimum ≤1. Retaining T-393's old floor at unity would give s = 1 and the same failed gate. This uses the published comparison and monotonicity alone.

## Scope, forecast and slips

Stop at stage 1. Stage 2 (2.5 SE) was never reached, so there is no blind prediction commit or 2 MeV trace. Stage 3 has no 2× or 4× retention bracket, width or points lost above 1 MeV. T-347's original-grid 78.70% remains unconverged. Failure of these bounds cannot establish a physical miss against 85%.

The chair's **85% calibration** and **86% unresolved** calls hit. The **65% conditional stage 1 pass** missed. The conditional blind and production forecasts remain unscored. The unresolved outcome came through a failed check, leaving the proposed 72–87% range unmeasured.

[Plan](#frozen-scoring-plan) committed and pushed at `1ac9d35d8c4c671125bb5a07e451fb676f2cb6c6`. The first launch stopped before tests or scoring because the source manifest omitted the T-393 test file. [Driver](../scripts/t394_straight_throat_bracket.py) fix `b1f09ad` added its hash. All [10 synthetic tests](../tests/test_t394_straight_throat_bracket.py) passed. Both laws were committed and pushed at `3989a98d06bee248316bd011e5ad49b77d6515c4` before validation. The [JSON](t394_straight_throat_bracket.json) records the inputs, limits, laws and all 80 held-out scores. The D copies agree byte for byte with each stage. No scoring changes or repeats.

Local CPU slot **17.997 s** including 1.801 s failed preflight, 7.670 s tests and calibration and 8.526 s validation. The two successful jobs recorded 11.375 process CPU seconds. The failed launch's process time was unmeasured. Queue time was 1,993.263 s. GPU use and paid spend were zero. The saved traces settled the model check before either GPU job was needed.

## Closing assessment for dossier 08

### Why the reduced route closed

**The traces support (a), a flattening over the observed window.** Below the face at 3.5 MeV, T-390 predicted 8.58% lost by 0.5 ms against 8.98% observed on odd starts, then another 16.45 points against 8.20. First hits per path entering the quarter fell from quarter 2 to quarter 4 on both splits at both energies. The decline persists if we pool the splits and keep only leg starts (8.26 → 3.96% and 10.09 → 6.13%). [Starts were drawn in random order within each class](../scripts/t347_straight_throat.py#L438). Some imbalances are real (5 even versus 17 odd bend starts below the face, 44 versus 28 in the innermost shell), yet both splits cover all eight fine pitch cells per side and the four even–odd horizon differences range from 0 to 1.77 SE using one start as the sampling unit. The evidence favours slower late loss over a systematic ordering effect or scatter alone. The finite traces establish neither a permanently safe fraction nor a unique mechanism.

| Alpha energy and horizon | First hits in successive quarters, both sides pooled | Quarter 2 → 4 loss among survivors | Fall, paired SE | Even / odd horizon hits, each of 512 |
|---|---|---|---:|---:|
| 3.5 MeV, 1 ms | 38, 78, 58, 32 | 78/986 → 32/850 (7.91 → 3.76%) | 3.84 | 111 / 95 |
| 1 MeV, 3.5 ms | 101, 90, 67, 48 | 90/923 → 48/766 (9.75 → 6.27%) | 2.63 | 161 / 145 |

### What a direct answer would cost

**Budget days on the RTX 4060 Ti for a complete batch.** A full guiding-centre calculation would follow each physical birth from 3.52 MeV to first wall-envelope contact or 30 keV. Here retained means 1 − ΣEwall/ΣEbirth, crediting the residual at handoff as in T-347. Hot points are 100 Σ(Ewall for exits ≥1 MeV)/ΣEbirth including prompt and overflow. Keep the 15 T connector, straight 25 T plateaus, 3 T legs, 30 keV baths and zero radial field. The figures below are estimates. No pilot ran.

**Physical clock.** [T-347](../scripts/t347_straight_throat.py#L414) uses peak electron density 2.44 × 10²⁰ m⁻³ and local factor f = max(0, 1 − (r/a)⁴). At peak density τ★ = 5.884565 ms. The [equal-temperature first-passage integral](../scripts/t276_alpha.py#L181) gives 80.677603 τ★ to 30 keV, or 0.474753 s at peak. The mean of 1/f over the saved 65,536 births is 1.252655. Holding each birth radius fixed for sizing gives **0.594701 s** mean to 30 keV, **0.379553 s** to first reach 1 MeV. The old 45 keV handoff (1.5 × 30 keV) gives 0.589610 s. Wall exits shorten paths. Radial motion changes f and can leave an alpha outside the plasma with zero collision rate. A physical time cap must record unresolved energy.

**Step and measured speed.** T-347 used a fixed time step with birth speed × Δt = 0.10 m. At 3.52 MeV this is 7.67529 ns, hence **77.48 million steps** per unlost birth on average (49.45 million to first reach 1 MeV). A separately validated step tracking 0.10 m at the current speed would average 48.57 million to 30 keV. [T-385](t385_straight_throat_rate.md#L13) reused the traces and supplies no independent GPU timing. T-347's [15 T unit](../logs/t347/units/tracers_bc15.json#L3) ran two CUDA streams together in 112.532 s on this [card](../logs/t347/run.log#L7), 2,304 paths each × 129,918 and 243,054 steps. That is 7.636 million scheduled particle-steps/s, or **5.686 million live steps/s** counting steps through centre loss, when the old kernel stopped. The longest path advanced at about **2,160 steps/s**.

**Birth count.** For a one-sided 2 SE margin δ use N = ceil[(2σ/δ)²] independent physical births. The [ledger](../scripts/t347_straight_throat.py#L538) saved eight groups of 8,192, plus counts by exit-energy bin and energy totals. Inverting the SE of those eight means suggests σ = 0.28707 and 367 / 1,466 births. This understates the spread. The saved counts and totals constrain the per-birth sample SD to **0.32351–0.35078**. For each side of 1 MeV, minimise the sum of squares by clipping a common value to each bin at fixed sum, maximise it by filling the highest bins first. Include 5,408 prompt losses, 31,437 handoffs and four exits over 3.6 MeV with the kernel ceiling of 12 MeV. This gives 466–547 births for 3 points and 1,861–2,188 for 1.5. Use the upper ends for planning. The direct variance needs measurement. A margin sizes precision and gives no guarantee of separating a result close to 85%.

**GPU hours for one batch from birth to 30 keV.** The work column divides mean total steps by the measured live rate. The next two columns estimate elapsed time with the slowest path in the batch, first at the original time step and then at the proposed speed-dependent step. Each row is a total for that N, excluding validation and development.

| Independent births | Purpose | Work at 5.686 M/s, h | Fixed Δt, h | Speed-dependent Δt, h |
|---:|---|---:|---:|---:|
| 256 | Pilot, 2 SE ≈4.04–4.38 points | 0.97 | 40.4 | 25.3 |
| 367 | 3 points from group SE alone | 1.39 | 45.0 | 28.2 |
| **547** | **3 points, ledger upper SD** | **2.07** | **52.9** | **33.1** |
| 1,466 | 1.5 points from group SE alone | 5.55 | 74.6 | 46.7 |
| **2,188** | **1.5 points, ledger upper SD** | **8.28** | **94.1** | **59.0** |

**Why the times differ.** The [same tracer](t293_orbits.md#L135) managed about 2,000 steps/s per particle at both 512 and 4,096 particles. A partly occupied GPU waits for the longest trajectory. For a transparent planning scenario take the median maximum of N independent birth factors, the empirical 0.5^(1/N) quantile of 1/f, times the peak-density mean steps divided by 2,160/s. The factors are 5.08, 6.65 and 11.83 at 256, 547 and 2,188. Even a mean-length path takes 9.96 h at fixed Δt. These are fixed-radius, no-escape scenarios. Early deaths, radial excursions, stochastic slowing, the new collision cost and the sparsely sampled tail can move actual elapsed time either way. No full-orbit throughput was measured.

### Proposed decision sequence

1. **Build and validate before a pilot.** Allow 6–10 agent hours and roughly 0.5–1 local GPU hour for controls and timing. [T-293's RK4 guiding-centre push](../scripts/t293_orbits.py#L408) scatters pitch at fixed kinetic energy. Couple it to [T-297's speed operator](../scripts/t297_alpha_te.py#L144) at the instantaneous position and energy, applying angular diffusion once. Update parallel speed, magnetic moment, gyro-envelope and species heats. Follow all births including connector births, with their actual pitch signs. Score first envelope contact at the 1 m wall, with no pitch-face rule. Save states, clocks, random counters, first hits and energy ledgers in resumable chunks, mirror them, report through RunReporter and honour PAUSE. Test exact interrupted replay.
2. **Controls.** With speed frozen restore T-347's starts, streams, step and peak frequencies. Reproduce [T-385's held-out first-hit bins](t385_straight_throat_rate.md#L49) including near-face horizon counts 44/51 and 66/79 per 256 below/above, and 104/102 and 141/165 per 512 on the full deck. Check collisionless invariants, homogeneous no-wall first-passage time and heat split, and a 3,490 keV mean heat sum to 30 keV. Require the full ledger to close including scheme bias and live energy. Compare matched 0.10 and 0.05 m batches with shared noise for loss timing, retained energy and hot points. A short test checks early errors. Long-time drift and convergence still need checks in the pilot. Freeze tolerances first.
3. **Stop after a 256-birth pilot.** Start with a timed 1–2 ms block at the intended batch sizes. Measure live steps/s, seconds per simulated ms, tail and restart overhead before committing the full pilot. If viable, continue 256 independent births through handoff or loss, reporting cumulative hot wall points and the energy still in flight. Later energy diffusion can carry an alpha back above 1 MeV after its first downward crossing. At completion report both fractions, birth-level SDs, 2 SE margins (hot proxy 4.19–4.47 points), cost per finished birth and elapsed time for the slow tail. A cap leaves a censored result. Review before increasing N. If the chair precommits an early decision, hot wall points alone above 15 by the required margin suffice for a miss against 85%.
4. **Reprice from the pilot.** Keep the pilot separate for estimation unless a combined sampling rule is fixed in advance. Select a fixed independent batch for the chosen precision and account for the separate 10-point hot-loss mark. Under the fixed-step scenario a separate pilot plus a 547-birth run takes about 93 h, or about 135 h with 2,188 births, before overhead and refinement. I recommend only the controls and timing block initially, capped at 1 GPU hour. Review their measured speed and accuracy before deciding whether to fund the pilot.

**Desk work only.** The two Rule W CPU jobs occupied 5.126 seconds (3.328 process seconds recorded). GPU use and paid spend were zero. The [JSON](t394_straight_throat_bracket.json) preserves the stage 1 results and adds `closing_desk` with the source hashes, quarter counts, at-risk denominators, paired errors, clock integrals, variance bounds and sizing cases.
