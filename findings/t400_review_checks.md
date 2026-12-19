# T-400 · Review checks on the straight-throat alpha losses

**Verified in the model.** All four checks passed. The 15 T straight-throat figure-eight loses too much alpha birth energy at or above 1 MeV by 38 ms. At 0.025 m the hot loss was **11.71077 ± 0.35303 points**, with a lower limit of **10.57754** against 10. The separate 85% total-retention question remains unresolved. The model uses guiding centres, zero electric field, a 30 keV bath and first gyro-envelope contact with a 1 m tube.

[Machine-readable results](t400_review_checks.json) · [Checks 1–3](../scripts/t400_review_checks.py) · [Third step](../scripts/t400_third_step.py) · [Independent review](../report/audit/code_review_7_t399_direct_trace.md) · [Frozen T-399 result](t399_capped_trace.md).

## 1 · Barrier regression — pass

**697/8,192 (8.50830%)** satisfy the between-throat cut and λ > 0.2. The original access flag counts 698. Only archive row 23638 changes production group. Its λ is 1.17637166. At the missing right half-panel the barrier is max(0.6, β at birth) = 0.6, where the archive used 1. The birth survives both steps. Zero hit flags changed. Both groups' gross and hot energy subtotals changed by exactly zero on both meshes against a 10⁻¹⁰ point tolerance.

| Step | Trapped hits at 0.2 / 1 / 38 ms, of 697 | Other hits at 38 ms, of 7,495 | Trapped points | Other points |
|---|---|---:|---:|---:|
| 0.10 m | 664 / 692 / 694 | 279 | 8.470346 | 3.245273 |
| 0.05 m | 664 / 692 / 693 | 275 | 8.458296 | 3.200229 |

Across all 65,536 starts the archive flags 5,408, the half-panel repair flags 5,402, and the geometric cut flags 5,396. Six of the 12 archive differences are removed by the fallback repair. The two definitions still differ outside production. All 40 synthetic pitch and end probes were outside the geometric class. The legacy rule flagged 28 and the repaired rule zero. The archived inputs remain untouched.

## 2 · Centre impact after first contact — pass

Both lower limits stayed above 10 after assigning zero loss to each unconfirmed contact. On each mesh **one** contact timed out at 50 µs, the same row 19152. There were zero invalid states and zero detected plasma re-entries. Minimum sampled flux radius was 1.62917 m against the plasma radius 0.50424 m.

| Step | Confirmed | Hot points ± SE | Mean − 3.21 SE | Mark |
|---|---:|---:|---:|---|
| 0.10 m | 972/973 | 11.703420 ± 0.352638 | 10.571453 | >10 pass |
| 0.05 m | 967/968 | 11.646326 ± 0.351933 | 10.516622 | >10 pass |

Delays from interpolated first gyro-envelope contact to interpolated centre impact, in µs for confirmed contacts only. Each continuation retains the saved moment and parallel speed. Radius here is the physical displacement from the axis. The plasma check uses flux radius at each step endpoint.

| Step | Min | P5 | P25 | Median | P75 | P95 | P99 | Max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 m | 0.02775 | 0.04561 | 0.86599 | 1.41396 | 1.82681 | 8.23181 | 10.20195 | 29.10301 |
| 0.05 m | 0.02765 | 0.05146 | 0.85999 | 1.38355 | 1.61308 | 8.39168 | 10.21057 | 28.98535 |

The loss margin depends on which contacts are removed. In the [review's deletion test](../logs/code_review_7/ledger.log#L59), removing the 46 highest-energy other-birth hits on fine removed 0.562267 point and reduced the recalculated lower limit to 9.990513. The 1.53-point gap from the coarse well subtotal to 10 measures something else. This continuation tests sensitivity to the envelope convention. Actual gyro-phase and full-orbit impact remain open.

## 3 · Production collision moments — pass

All **40/40** comparisons passed over 20 cases of 1,048,576 draws each, with zero invalid states. Four sample SE reached at most 0.5544% of target, so 1% governed every comparison. Worst absolute relative errors by observable follow. Pitch is the signed parallel speed fraction. Speed u is in thermal units.

| Observable | Cases | Worst error | Energy, step, pitch | Target | Measured |
|---|---:|---:|---|---:|---:|
| Interior pitch variance | 12 | 0.17638% | 3,520 keV, 0.05 m, −0.8 | 2.009859 × 10⁻¹⁰ | 2.013405 × 10⁻¹⁰ |
| Inward pole mean | 8 | 0.20377% | 1,000 keV, 0.05 m, −1 | 3.476627 × 10⁻⁹ | 3.483711 × 10⁻⁹ |
| Speed variance | 20 | 0.32797% | 3,520 keV, 0.10 m, +0.8 | 1.307859 × 10⁻⁸ | 1.312148 × 10⁻⁸ |

These are local one-step tests of the actual production collision branch and counter mapping against the analytic Maxwellian coefficients. They check the angular normalisation, pole treatment and speed diffusion at the two requested energies.

## 4 · Third-step confirmation — pass

At 38.00000465 ms all observed wall energy was hot. The 0.025 m trace used the same 8,192 production births, 19,803,816 steps of depth and one score at the frozen horizon. The 3.21 SE lower limit crossed 10 on every step.

| Step at birth speed | Hits | W = W_hot ± SE, points | Lower limit | Mean ledger residual / SE | Peak orbit drift, points |
|---|---:|---:|---:|---:|---:|
| 0.10 m | 973 | 11.715619 ± 0.352799 | 10.583134 | +2.69797 | 0.00221438 |
| 0.05 m | 968 | 11.658525 ± 0.352095 | 10.528301 | +2.71853 | 0.00010782 |
| **0.025 m** | **971** | **11.710773 ± 0.353033** | **10.577537** | **+2.93651** | **0.00006073** |

The third-step energy residual was +4.62524 ± 1.57508 keV, just 0.10001 keV inside the +3 SE mark. The drift mark was ≤0.05 point. Zero invalid states. The positive residuals share a sample and noise. They warrant disclosure as a close control. No cold-then-hot losses occurred. The 694 trapped hits supplied 8.470557 points and 277 other hits supplied 3.240217 points. There were 7,221 live paths carrying 78.81912 points and zero 30 keV handoffs.

**Third minus fine hot shift +0.052249 ± 0.166937 point**, paired across all 8,192 births including zeros. This shift was reported without a gate. Both steps lost the same 865 births, 103 hit only on fine and 106 only on third. The aggregate decision is stable here. Individual capture histories and a continuum error bound remain unresolved. The lower limit on total loss, 10.57754 points on third, does not reach 15.

## Forecast and spend

| Chair forecast | Result | Score |
|---|---|---|
| Barrier as specified, 97% | One surviving birth moved, all energy shares unchanged | Hit |
| Centre lower limits >10, 88%, at most a handful unconfirmed | 10.57145 and 10.51662, one timeout each | Hit |
| Moments within tolerance, 92% | 40/40 | Hit |
| Third lower limit >10, 90% | 10.57754 | Hit |
| Third mean 11.45–11.85 | 11.71077 | Inside |
| All four leave the miss standing, 75% | Verified in the specified model | Hit |

The proposed common contact or collision error did not surface in these checks. Common physical approximations remain. The third step shares the two earlier traces' field representation and guiding-centre dynamics.

Checks 2 and 3 used 9.414 and 4.089 GPU seconds. Check 4 used 9,987.813 s (2.7744 h) of 12,600 s including controls and restarts. The trace used 9,517.878 s across seven segments. The sixth reached the segment time stop and the seventh resumed from the mirrored checkpoint. Longest job 1,750.808 s. **T-400 total 10,001.316 local GPU seconds (2.7781 h)**, 5.696 CPU-slot seconds including tests, zero paid units. T-398 through T-400 total about 7.444 GPU hours on net slot accounting. The run ended at the single planned third-step score.

The [synthetic tests](../tests/test_t400_review_checks.py) passed 5/5. Three [offline archive tests](../tests/test_t400_archive.py) independently rebuilt the centre limits, third-step paired shift, ledger and drift. All final files in the run directory matched the second-drive copies. Frozen plan `db4fc8f`, first three scores `9104062e`, `e8a71d8a`, `f8c89790`, third-step source `5c7de1ae`, controls `8fe14e1e`, result `7beb6d04`. Result SHA-256 `e528c1d13d6026ab0a640315e41879c0f2fac99b0962ab4180cbeb85c8728ee3`.

## Scoring plan

The [frozen specification](../notes/t390_t392_reopening_tests.md) at `9bf32cbffdff1e7af1a96e6f8c2b7ec1ac6c654a` governs these checks.

1. **Barrier.** Check all 65,536 archived starts. Test the missing left and right extrema against the leg value and the actual birth field, including exact ends, outer 10 mm and synthetic pitches ±0.54. Compare the original flag with the geometric cut between the plateaus and λ > 0.2. Require row 23638 to leave the well, 697 geometric trapped births on zero-based rows [16384,24576), unchanged hit masks on both steps and energy subtotals unchanged within 10⁻¹⁰ point. Count losses at 0.2, 1 and 38 ms.
2. **Centre.** Continue all 973 and 968 saved wall states with the T-395 orbit step and no envelope stop. Retain magnetic moment and parallel speed. End at centre radius 1 m, 50 µs after contact or 38 ms, whichever comes first. The stored state is at the endpoint of the contact step, so debit the part after interpolated contact. Use the actual step in each arm and shorten the last step at the deadline. Any re-entry into the plasma leaves that row unconfirmed. Count zero for unconfirmed rows. Retain the archived hot energy for confirmed rows, then recompute the SE over all 8,192 births. Require both means minus 3.21 SE >10 points, zero invalid states. A failure weakens the wall interpretation. It leaves the specified envelope test intact.
3. **Collision moments.** Call T-395's production collision routine with the original counter convention, peak density, 2²⁰ draws each at 3,520 and 1,000 keV, ξ = 0, ±0.8, ±1 and both step sizes. Assign distinct streams starting at 4000100. Compare Var(Δξ) with B(1−ξ²)δ/y for interior pitches, mean −ξΔξ with Bδ/y at the poles and Var(Δu) with Cδ throughout. Use independent analytic Maxwellian coefficients at the requested speeds. The sample SE of a variance uses the empirical fourth central moment. Require every deviation ≤max(1% of target, 4 sample SE) with zero invalid states. A tracer fault stops work for review.
4. **Third step.** Use the same T-399 production cohort, 19,803,816 steps of 0.025 m at birth speed, first gyro-envelope contact and the unchanged heat ledger. For each original fine normal G (stream 3990002) split using independent Z (4000001), giving (G ± Z)/√2. Check exact recovery in parent increment units before tracing, verify inherited controls, then score once at the matched horizon. Require W_hot − 3.21 SE >10, absolute mean ledger residual ≤3 SE, peak cumulative orbit drift ≤0.05 point and zero invalid states. Report the paired shift versus 0.05 m without gating it. Failure reopens the result. No extra seed or step.

The checks cost seconds for the first three, then an estimated 2.54 GPU hours plus controls for the fourth, capped at 3.5 local GPU hours including verification, overhead and restarts. No paid units. Use Rule W and PAUSE, idle priority and mirrored resumable segments of at most 30 minutes. The existing two-step result cannot test a third step or distinguish centre from envelope impact. A lost crossing can change the published verdict. Stop after this comparison. No changes to the original drivers, notes, record or chapters.

## Power before running

The observed T-399 SE of the paired shift is 0.17606 point. At true zero shift the review's proposed |shift| + 2 SE <0.5 would pass with probability 2Φ(0.5/0.17606 − 2) − 1 = 59.9% under a normal approximation (56.3% at 0.18). Keep the frozen decision rule. Holding SE near 0.35209, a fresh sample with true mean 11.65852 would cross with probability Φ((11.65852 − 10)/0.35209 − 3.21) = 93.3%. This falls to 81.8% at 11.45 and rises to 98.0% at 11.85. A 90% crossing probability needs about 11.5815 points on that basis.

This is a paired replay of existing births. The observed fine limit has 0.52830 point of clearance. As a sensitivity calculation, if the next shift has SD 0.17606 and is centred at zero with little SE change, Φ(0.52830/0.17606) = 99.87% retain the crossing. Even centring it at −0.05709 and using SD 0.25 gives 97.0%. The heat ledger is closer to its mark. With fine residual +2.71853 SE, SE 1.57789 keV and the previous paired difference SE 0.22480 keV, the available +0.444 keV gives about 97.6% chance of remaining within 3 SE under a centred normal shift. These conditional scenarios are planning estimates. The paired sample is shared and the third-step variance and bias are unknown. There is no design defect requiring a change.

**Forecast.** Barrier 97%, centre limits 88% with at most a handful unconfirmed, moments 92%, third-step crossing 90% and mean 11.45–11.85 points. All four leave the miss standing 75%. The leading concern is a shared contact or collision error.

## Controls before the third trace · passed

The [third-step driver](../scripts/t400_third_step.py) copies the sealed T-395 push at one draw site. The [source and replay tests](../tests/test_t400_third_step.py) check that substitution, the old 0.10 and 0.05 m state bytes, third-step launch sizes 1, 16, 256 and 1,024, and a restart after an odd child step. All 14 tests including the original T-395 suite passed.

At fine step j, draw G from the original counter and Z from independent stream 4000001. Store each child increment logically as (G ± Z)/2 in parent units with the TwoSum rounding remainder. Standardise by √2 for the collision routine. The [audit](t400_review_checks.json?plain=1#L990) checked all 8,192 × 9,901,908 parent counters before tracing, including stopped paths. All 243,349,291,008 scalar increments reconstructed exactly, with zero child-index errors. Two components needed the low-order correction. Exact recovery refers to the noise increments in parent units before standardisation. Local coefficients change along the path.

The [inherited controls](t400_review_checks.json?plain=1#L1000) reproduced all 40 frozen-speed totals including 44, 51, 66 and 79 held-out hits. Magnetic moment was unchanged and peak relative collisionless drift was 1.94 × 10⁻⁷. The homogeneous bath clock differed by +0.0845% and the heat tests passed. At 1 ms the largest paired upper bound was 0.204051 point. Verification, the counter audit and control replay used 469.935 GPU seconds within check 4.
