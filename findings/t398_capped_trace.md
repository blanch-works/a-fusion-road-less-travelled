# T-398 · Direct alpha retention in the 15 T straight-throat figure-eight

**UNRESOLVED. All three 20 ms step comparisons failed.** Neither 85% retained nor 10 hot points can be decided from this test. The [stage 1 verdict](t398_capped_trace.json) stopped the run before production. Zero production launches and zero looks. There is no 8,192-birth checkpoint, loss distribution, well split, maximum loss or reheating attribution to report. The chair's 85% forecast for passing stage 1 missed. All conditional forecasts below are unscored.

## Stage 1 result

First 1,024 signed births, 20.00000043 ms. Shifts are coarse minus fine, in points. The same births and fine random draws are paired. [Raw score](../logs/t398/stage1.json) at `8b871a7`.

| Observable | Shift | Paired SE | Absolute shift + 2 SE | Required | Result |
|---|---:|---:|---:|---:|---|
| First hits | +0.292969 | 0.425783 | 1.144535 | ≤1 | Fail |
| Gross wall energy | +0.297341 | 0.412663 | 1.122666 | ≤1 | Fail |
| Wall energy at ≥1 MeV | +0.297341 | 0.412663 | 1.122666 | ≤1 | Fail |

| Step | Depth | Hits | Live | Handoffs | Residual ± SE, keV | Residual / SE vs ±3 | Peak orbit drift / birth |
|---|---:|---:|---:|---:|---:|---|---:|
| 0.10 m | 2,605,765 | 119 | 905 | 0 | −0.74474 ± 3.31780 | −0.22447 pass | 1.12103 × 10⁻⁵ |
| 0.05 m | 5,211,530 | 116 | 908 | 0 | −1.32416 ± 3.32310 | −0.39847 pass | 4.46072 × 10⁻⁷ |

The shifts are consistent with zero. Their upper bounds exceed the frozen allowance. Passing either ledger leaves the failed step checks unchanged. Peak orbit drift is reported separately as specified. The 0.10 m peak also exceeds T-395's short-block 5 × 10⁻⁶ reference.

## Implementation and cost

The [driver](../scripts/t398_capped_trace.py) imports T-395's exact kernel. [Ten tests](../tests/test_t398_capped_trace.py) passed at `2e51a44`, including byte identity after restoring at step 1,537 of 4,096, per-step threshold history and each decision branch. The first test launch failed on an expectation left over from the withdrawn two-SE rule. At 3.21 SE the synthetic reheating case stays open. The corrected expectation and versioned manifest changed no scoring arithmetic. [Coarse](../logs/t398/coarse.npz) and [fine](../logs/t398/fine.npz) archives and the score matched the D copies byte for byte.

The launcher's five GPU job durations were 19.832 and 7.570 s for verification, 1,614.666 s coarse and 1,202.087 plus 1,196.522 s fine. Total elapsed in those jobs was 4,040.677 s, including 411.539 s assigned to T-397 while T-398 was suspended. Net GPU-slot use was about **3,629.1 s (60.49 min)**. The in-driver clock at scoring, 4,040.309 s, conservatively includes that suspension and excludes final shutdown. The 4,200 s stage cap held on either accounting. The stage ended at the failure. Zero production spend, zero paid compute. The 12-hour production allocation remains unused and conditional.

## Frozen plan

[Chair's rule](../notes/t390_t392_reopening_tests.md#L129), commit `bdf3f640399b35bc0fc05879f143cb11c06f1207`. Use the unmodified [T-395](t395_direct_slowing.md) fixed-time-step FP64 guiding centre, 30 keV bath, local instantaneous collision operator, first 1 m gyro-envelope contact and 30 keV handoff. Birth energy 3,520 keV. Take the first signed births in T-347 archive order, including the connector well. No pitch-loss rule. Stop on invalid states. All physics controls and production use the local GPU through Rule W. Paid spend zero.

1. **Before scoring**, test each stopping branch, equality, charge, individual standard errors, reheating history, energy accounting, restart and byte identity with T-395. Count test time inside stage 1.
2. **Stage 1.** First 1,024 births to 20 ms at 0.10 and 0.05 m per step at birth speed. Use T-395 control 4 stream 3950002 with shared fine draws. Round the coarse horizon up and double its step count on the fine mesh. For each of first-hit fraction, gross wall energy and wall energy lost at ≥1 MeV require |coarse − fine| + 2 paired SE ≤1 point. Each mean energy residual including live energy, handoff, wall, e/D/T heats and scheme bias must be within 3 SE of zero. Report orbit drift separately. A failure ends the test. No production before a committed pass. Cap 4,200 local GPU seconds. Estimate about 3,660 s from the 1 ms controls.
3. **Stage 2, conditional on that pass.** First 8,192 births at 0.10 m with independent collision stream 3980000, original particle IDs and absolute step counters. Checkpoint and mirror restart state through each segment, honour PAUSE and report through RunReporter. Segments ≤30 min. Score only segment ends, targeting 25 looks across 43,200 GPU-slot seconds including restarts, never more than 26 looks. Recovery saves are unscored. A queued segment exits on a verdict. Total cap 13.2 GPU hours. The current action without this test is to leave both marks open. Existing data cannot settle the long-time mesh error or the two direct loss totals. Stage 1 goes first, followed only if warranted by the shortest possible prefix of stage 2, sharing the card with T-397.

**Scoring.** For each birth, use 100 times energy divided by 3,520 keV. x is its energy at first wall hit or zero otherwise. h is x for hits at ≥1,000 keV and zero otherwise. For live particles only, l is current energy in the same units, c = max(100, l), and l_hot is l if currently ≥1,000 keV. Report the corresponding means W, W_hot, L, C, L_hot. Use sample SD divided by √N on each per-birth quantity, including the two sums below. A production checkpoint would have one row per scored look.

- **Miss** if W_hot − 3.21 SE(h) > 10 or W − 3.21 SE(x) > 15.
- **Pass** if W + C + 3.21 SE(x + c) ≤ 15 and W_hot + C + 3.21 SE(h + c) ≤ 10.
- Otherwise continue to the cap, then report **unresolved** with the live ledger and saved state.

The margin is an engineering criterion. Under a normal approximation to the means, two miss comparisons at up to 26 looks give a nominal union bound below 3.5%. The approximation carries no distribution-free coverage claim. At decision report zero fractions, nonzero quantiles and skewness, well and other births, energy-at-loss bins, reheated hot losses and maximum loss relative to birth. Use [T-347's birth flag](../scripts/t347_straight_throat.py#L414) λ > 1/H. Other births supply the scattering-in category by origin. That split alone cannot establish an individual orbit's loss mechanism.

**Charge and reheating.** From [T-297's longitudinal diffusion coefficient](../scripts/t297_alpha_te.py#L89), the leading RMS energy kick is 2 T u √(C∥ Δt / τ★) at peak density. With [Δt = 7.67529 ns and τ★ = 5.884565 ms](t394_straight_throat_bracket.md#L86), this is about 52 eV at 1 MeV and 74 eV at birth, or 19 and 27 keV over 1 ms if local coefficients are held fixed. The charge allows every live particle to escape hot. Further bath heating can exceed it. Track whether a particle was below 1 MeV on an earlier completed step before its hot wall loss. Shorten batches near the threshold to avoid missing a down-and-up crossing. Preserve the stage 0 kernel and require byte agreement.

**Forecast.** Stage 1 passes 85%. Conditional on passing, miss 68% (hot 62%, total alone 6%), pass 1%, unresolved 31%. Conditional on missing, call within three production GPU hours 60%. At call W_hot 12–16 points, including 8–9 points from well births.

## Desk proposal after the stop · unrun

**Recommendation.** One fresh 8,192-pair check at 35 ms, then 0.10 m production on different births, with a 0.05 m confirmation at the first decision horizon. Budget 11.28 more GPU hours worst case before overhead. A decision would establish which side of a mark both meshes reach. Pointwise convergence through 0.7 s would cost about 35.10 h just for the pair. If that is required, stop here. Nothing further is authorised.

### Power

The chair's diagnosis holds. Only 0.14843 point (one net hit) fitted beside the observed 2 SE. The observed hit and energy shifts were 0.69 and 0.72 SE from zero. At the observed discordance rate a true zero hit shift clears the old gate only 31.18% of the time, modelling the number of discordances as binomial and their signs as fair, recomputing the paired SE for each count. Conditional on exactly 19 discordances, the chance is 35.24%. This explains the low power. The frozen failure stands.

Reconstruct each cut from the saved time and energy of first contact. Discordance can disappear when the second arm hits. The two energy comparisons coincide in these data. Units are points per birth averaged over the sample.

| ms | Coarse only | Fine only | Hit shift ± SE | Gross and hot shift ± SE |
|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 ± 0 | −0.00000044 ± 0.00000047 |
| 5 | 5 | 2 | +0.293 ± 0.258 | +0.293 ± 0.257 |
| 10 | 8 | 6 | +0.195 ± 0.366 | +0.189 ± 0.360 |
| 15 | 10 | 5 | +0.488 ± 0.378 | +0.469 ± 0.372 |
| 20 | 11 | 8 | +0.293 ± 0.426 | +0.297 ± 0.413 |

Scale 20 ms paired variances by elapsed time and divide by 8,192. Continuing only the observed 10–20 ms variance slope gives the smaller SE pair in parentheses. Hot and gross may separate later. Only 20 ms has direct variance evidence for the proposed horizons.

| ms | SE hits | SE gross or hot | Zero-shift pass, hits / energy | Joint lower estimate | 0.10 + 0.05 GPU h |
|---:|---:|---:|---:|---:|---:|
| 20 | .151 (.151) | .146 (.146) | >99.99% / >99.99% | 99.46% | 1.00 |
| **35** | **.199 (.178)** | **.193 (.170)** | **99.75% / 99.85%** | **98.92%** | **1.76** |
| 50 | .238 (.201) | .231 (.191) | 97.23% / 98.05% | 92.78% | 2.51 |
| 100 | .337 (.265) | .326 (.248) | 66.83% / 71.32% | 8.94% | 5.01 |

**One equivalence look.** Require |paired mean difference| + 2 paired SE ≤1 point for each observable, both absolute ledger residuals ≤3 SE, zero invalid states and the drift check below. Under a normal approximation with fixed SE s in points, a zero shift passes each comparison with probability max(0, 2Φ(1/s − 2) − 1). At ±1 point in either energy, failure probability is at least Φ(2) = 97.72%. The joint column subtracts all three failure probabilities and two centred ledger tails from one, with no independence assumption. These estimates assume valid states and acceptable drift.

The one-sided 95% exact upper discordance rate for 19/1,024 is 2.711%. Inflating all three SEs by √(2.711/1.855) as a sensitivity gives 0.241 and 0.233 point at 35 ms and a 91.90% joint floor. At 50 ms that floor falls to 62.93%. The inflation is a planning scenario for energy variance. Later variance growth is unmeasured. [CPU calculation](../scripts/t398_capped_trace.py) in `desk` mode reproduces the signed gate from both saved states and records [the inputs and projections](t398_capped_trace.json) under `desk`.

### Drift and time budget

Compare T-395's first 1,024 matched rows at 1 ms with T-398 at 20 ms. Only the two peak snapshots survive. Coarse growth is closer to linear than to a random walk (20× and 4.47× benchmarks). The fine maximum moved between paths. Neither series establishes a long-time exponent or saturation.

| Step | Peak relative drift, 1 → 20 ms | Peak / median growth | Over 5 × 10⁻⁶ at 20 ms | At 0.7 s, points if flat / √t / linear |
|---|---|---|---:|---|
| 0.10 m | 8.00 × 10⁻⁷ → 1.121 × 10⁻⁵ | 14.02× / 13.64× | 208 | .00112 / .00663 / .03924 |
| 0.05 m | 5.49 × 10⁻⁸ → 4.461 × 10⁻⁷ | 8.12× / 7.70× | 0 | .000045 / .000264 / .00156 |

I would reserve 5% of one point for direct orbit-energy error. Require peak absolute cumulative orbit drift ≤5 × 10⁻⁴ of birth (0.05 point, 1.76 keV) over every path and step, checked at saves. Keep the T-395 short controls intact. A small energy error can still change which paths hit. The paired tests address that risk.

T-395 measured 60.176 GPU s/ms at 8,192. T-398 measured 60.16 and 119.93 s/ms net at 1,024. Price 0.05 m at 120.35 s/ms and 0.025 m at 240.70. A 0.05 m production proposal still needs a 0.05/0.025 m check, about 2.01 h at 20 ms or 3.51 h at 35 ms. It needs a new fine counter base, paired draws, restart and byte replay tests. Its paired variance is unknown.

| Step | Standalone 12 h reaches | Charge C | Reached 1 MeV | Hot energy-time covered | Reach after own 35 ms check within remaining budget |
|---|---:|---:|---:|---:|---:|
| 0.10 m | 718 ms | 13.04 pt | 97.1% | 98.1% | 624 ms |
| 0.05 m | 359 ms | 100 pt | 66.9% | 91.3% | 260 ms |

These are T-394 mean clocks at all 65,536 fixed birth radii, no wall exits or reheating. Even peak density takes 475 ms to reach 30 keV on this clock. C charges one full birth per unhanded path. Hot coverage integrates energy over time up to the earlier of the cap and the 1 MeV crossing, divided by the corresponding full integral. It approximates the fraction of hot wall energy incurred only for a small, uniform loss hazard. The true time dependence, wall depletion and reheating are unknown. Observer overhead near 1 MeV and restarts reduce reach.

### Independence and a bounded decision

Leave the first 8,192 out. The failed check exposed 1,024 of them (12.5%) at 20 ms and T-395 used the prefix for shorter checks. Use zero-based archive rows [8192, 16384) for the check and [16384, 24576) for production with separate predeclared streams, shared noise within each pair. These are fresh for the long direct comparison. T-347 used the archive and T-395 timed short blocks. Reusing the coarse arm saves 0.585 h of coarse tracing but selects production on the gate. Separate cohorts avoid that dependence.

If authorised, stop on any failed check. Otherwise use ten fixed coarse looks 19 ms apart through 190 ms, with the T-398 3.21 SE rule. At the first crossing require the same decision on the same mark on a paired fine trace to that exact horizon. A disagreement, timeout or no crossing ends unresolved. Count even the potential fine comparisons, 40 across both meshes and marks. This tests the decision beyond 35 ms and gives no one-point equivalence claim there. Maximum price is 1.755 h check + 3.176 h coarse + 6.352 h confirmation = 11.283 h before overhead. An early miss can settle the question. A pass is implausible with this much charge outstanding.

**Spend and headroom.** Net 1.008 h used, 9.51 min unused on the closed stage, 12.192 h unspent of 13.2 h. Counting suspension gives 1.122 h used and 12.078 h left. Production used 0 of 12 h. Even charging suspension, the proposal totals 12.41 h before overhead, leaving 35.7 minutes to a stricter 13 h ceiling. Cap the whole exercise there including restarts. The desk and nine CPU tests used 17.82 CPU-slot seconds, zero further GPU time. No production outcomes were examined. Active desk and implementation time is roughly 20 minutes. Even charging the whole 100 minutes from the first brief through the write-up, including queue and tracing, leaves at least 4 h 20 min of the six agent hours.
