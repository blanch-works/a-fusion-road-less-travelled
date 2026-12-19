# T-399 · Direct alpha wall losses in the 15 T straight throat

## Result for the straight-throat dossier

**The 15 T straight throat misses the hot-loss requirement.** At 38.00000465 ms, 11.71562 ± 0.35280 points of birth energy had hit the wall at or above 1 MeV on the 0.10 m step. On the paired 0.05 m step it was 11.65852 ± 0.35209. The respective lower limits, 10.58313 and 10.52830 points, both exceed 10. Each loss is final, so subsequent slowing cannot undo this miss. The 85% total-retention requirement alone remains unresolved. At this horizon all wall losses were hot, neither lower limit reached 15, and over 78 points of energy were still live on both meshes.

### Decision ledger

[Machine-readable result](t399_capped_trace.json), [checkpoint table](../logs/t399/checkpoints.tsv). All four energy entries are points of birth energy ± one sample SE. W and W_hot coincide in every row and have identical SE. The lower limit is W_hot − 3.21 SE(h). GPU seconds are cumulative through scoring, including validation.

| Step, look | ms | GPU s | W = W_hot | L | C | Live | Lower limit | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 0.10 m, 1 | 19.000002 | 7,475.1 | 10.37811 ± .33617 | 84.74228 ± .32114 | 89.61576 ± .33781 | 7,338 | 9.29900 | Continue |
| 0.10 m, 2 | 38.000005 | 8,615.2 | 11.71562 ± .35280 | 78.82022 ± .32323 | 88.12987 ± .35750 | 7,219 | 10.58313 | Call, hot |
| 0.05 m, confirmation | 38.000005 | 13,168.3 | 11.65852 ± .35209 | 78.87084 ± .32250 | 88.19021 ± .35670 | 7,224 | 10.52830 | Confirmed, hot |

Two coarse looks, four coarse comparisons, one paired confirmation at depths 4,950,954 and 9,901,908. No 30 keV handoffs. The coarse and fine estimates differ by 0.05709 point. The two meshes share the same births and driving noise. Confirmation checks the decision's sensitivity to step size. The nominal false-miss bound from 20 possible coarse comparisons at 3.21 SE is about 1.33% under the normal approximation. Requiring a matching fine crossing can only reduce the set of calls. No independence of the meshes or successive looks is assumed.

At 38 ms the energy residuals were +4.248 ± 1.574 and +4.290 ± 1.578 keV per birth (+2.698 and +2.719 SE). Maximum cumulative orbit drift was 0.0022144 and 0.0001078 point. The same positive residual on both meshes merits reporting. It remains within 3 SE. The direct comparison was gated at 35 ms on its own cohort.

### What hit the wall

The production block had 698 well births in 8,192 (8.5205%), against T-347's 8.3% and 100/1,024 (9.7656%) in T-398. At the first look the well supplied 8.45830 points and the rest 1.91981. Over the next 19 ms the well added 0.01205 point. The other births added 1.32546 points, enough to move the lower limit past 10.

| At 38 ms | Well hits / 698 | Well points | Other hits / 7,494 | Other points | All hits |
|---|---:|---:|---:|---:|---:|
| 0.10 m | 694 | 8.47035 | 279 | 3.24527 | 973 |
| 0.05 m | 693 | 8.45830 | 275 | 3.20023 | 968 |

These are birth categories. The non-well subtotal alone cannot establish how each trajectory reached the wall. Energy-at-contact bins include their lower edge.

| Energy at loss, MeV | Coarse hits | Coarse points | Fine hits | Fine points |
|---|---:|---:|---:|---:|
| Below 1 | 0 | 0 | 0 | 0 |
| 1 to 2 | 0 | 0 | 0 | 0 |
| 2 to 3 | 5 | 0.050513 | 4 | 0.040310 |
| 3 to 3.52 | 588 | 7.019416 | 598 | 7.144965 |
| 3.52 to 3.60 | 379 | 4.633005 | 365 | 4.460736 |
| 3.60 and above | 1 | 0.012684 | 1 | 0.012514 |

**No hot loss followed an earlier step below 1 MeV** on either mesh (zero particles, zero points). Loss above birth energy did occur, for 380 coarse and 366 fine paths. Maxima were 1.039082 and 1.025167 times birth (3.65757 and 3.60859 MeV). The charge C is a live-particle accounting convention. Bath heating can exceed it. The miss rule uses only observed wall losses.

Both per-birth distributions x and h have the following shape. Skewness includes zeros. Conditional quantiles are percentages of a single birth's 3.52 MeV.

| Step | Zero fraction | Skewness | Min | P5 | P25 | Median | P75 | P95 | Max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 m | 88.123% | 2.362 | 78.123 | 91.335 | 99.658 | 99.952 | 100.043 | 100.224 | 103.908 |
| 0.05 m | 88.184% | 2.370 | 79.226 | 91.703 | 99.525 | 99.946 | 100.039 | 100.201 | 102.517 |

The individual distributions are highly asymmetric, with roughly 970 nonzero observations on each mesh. The engineering margin uses a normal approximation for the 8,192-birth mean. Its nominal error rate depends on that approximation.

## Paired step check · passed

[Raw stage 1](../logs/t399/stage1.json) at `9bc5e57`. At 35.00000267 ms the two meshes had 915 and 922 first hits among the 8,192 matched births, with no handoffs. 676 births (8.252%) were in the well. Shifts are coarse minus fine, in points.

| Comparison | Shift | Paired SE | Absolute shift + 2 SE | Gate |
|---|---:|---:|---:|---|
| First hits | −0.085449 | 0.162411 | 0.410272 | ≤1 pass |
| Gross wall energy | −0.091013 | 0.154761 | 0.400536 | ≤1 pass |
| Wall energy at ≥1 MeV | −0.091013 | 0.154761 | 0.400536 | ≤1 pass |

| Step | Steps | Residual ± SE, keV | Residual in SE vs ±3 | Peak drift, points vs 0.05 |
|---|---:|---:|---:|---:|
| 0.10 m | 4,560,089 | +0.870324 ± 1.536332 | +0.56649 pass | 0.00208850 pass |
| 0.05 m | 9,120,178 | +0.692921 ± 1.534461 | +0.45157 pass | 0.00007653 pass |

[T-398](t398_capped_trace.md) remains unresolved on its original 1,024-pair test. The fresh 35 ms sample gave a paired hit SE of 0.1624 against the planning estimate 0.1991. The [driver](../scripts/t399_capped_trace.py) imports the [T-395 kernel](../scripts/t395_direct_slowing.py) and [T-398 observer and ledger](../scripts/t398_capped_trace.py). All 13 [tests](../tests/test_t399_capped_trace.py) passed before stage 1, including checks of archive selection, restart bytes on both meshes, a different crossing on fine, and the cap during a partial segment.

## Forecast and spend

| Chair forecast | Outcome | Score |
|---|---|---|
| Step check passes, 88% | All seven numerical checks passed | Hit |
| Given a pass, coarse call by 190 ms, 85% | Hot at 38 ms | Hit |
| First or second look, 60% | Look 2 | Hit |
| Given a call, fine confirms, 93% | Same hot mark, same horizon | Hit |
| Overall miss 70%, unresolved 30% | Resolved miss | Hit on the 70% forecast |
| Pass 0% | Excluded by design | Unscored |
| W_hot 11.5–14 points at call | 11.71562 | Inside |
| Fewer fresh well births could keep W_hot close to 10 | Well fraction fell from 9.766% to 8.521%. W_hot exceeded 11 by look 2 | Lower fraction occurred, proposed consequence failed |

The forecast used T-398's 20 ms result. The validation and production blocks are disjoint from that sample and each other. The confirmation is a paired numerical check on production.

**Local GPU spend** was 6,337.225 s through validation including 5.614 s of tests, 2,278.506 s coarse production and 4,552.989 s fine confirmation. Total 13,168.720 s (3.658 h), leaving 8.212 h unused of 11.87 h. T-398 and T-399 together used 4.666 GPU hours, or 4.780 h charging T-398's suspension. The longest job lasted 1,407.552 s. Launcher queue time was 2.724 s. The standalone CPU checks used 2.436 s. Zero paid units. Stopping at look two saved the remaining eight coarse looks and the matching fine depth. The open total-retention question would require separate authority and a longer trace.

The plan was pushed at `cc9effb` and the tested code at `7cef479`. Stage 1, coarse call and confirmation were pushed at `9bc5e57`, `998785d` and `f8fb2b7`. All four final trajectory archives, all stage results and the checkpoint table matched their second-drive copies byte for byte. The [result](t399_capped_trace.json) SHA-256 is `9be238a59a9cfe17e1dcdb487e7ea60a89340103c79717011511582f2f8045fe`.

## Frozen scoring plan

[Frozen brief](../notes/t390_t392_reopening_tests.md) at `15e051c048d54fa4afac77e086f3c68fe1fedb18`. All physical quantities use T-395's direct guiding centres on the T-347 deck at 30 keV. The short controls, collision operator, time step within each trace, gyro-envelope contact and 30 keV handoff remain unchanged. No reduced capture law. The target is at least 85% of 3.52 MeV retained with at most 10 points of birth energy lost hot.

- **Step check.** Use zero-based T-347 rows [8192, 16384), signed pitches, connector well included. Pair 0.10 and 0.05 m at birth speed on stream 3990001. Take the first coarse step reaching 35 ms and exactly double the depth for fine. Use the same fine draws with the T-395 counter indexed by within-block row. Require |mean paired shift| + 2 paired SE ≤1 point separately for first hits, gross wall energy and wall energy lost at ≥1 MeV. Each mean ledger residual including live, wall, handoff, e/D/T heats and bias must be within 3 SE of zero. Require maximum absolute cumulative orbit drift on each path ≤0.05 point of birth energy and zero invalid states. Stop unresolved at failure.
- **Coarse decision.** Only after passing, use rows [16384, 24576), stream 3990002. Look at 19, 38, …, 190 ms, rounding each up to the first coarse step reaching that horizon. Recovery saves never count as looks. Use T-398's per-birth ledger and sample SD/√8192. Stop at the first strict crossing of W_hot − 3.21 SE(h) > 10 or W − 3.21 SE(x) > 15. Preserve both crossing flags. Without a crossing stop unresolved at look ten. There is no pass branch.
- **Confirmation.** Run only on a coarse call. Same births, same stream and shared fine draws to exactly twice the calling depth on the 0.05 m grid. Resolve a miss only if at least one inequality that crossed on coarse also crosses on fine. A different mark alone leaves the result unresolved. Stop there. Report the two ledgers separately. This checks the threshold decision. One-point step agreement is tested only at 35 ms.
- **Bookkeeping.** In points of birth energy x is wall loss or zero, h counts the same loss only if hot, l is live energy or zero, c is max(100, l) for live particles and zero otherwise. Report W, W_hot, L and C with SE at each look. Use T-347 λ > 1/H for well origin. Record energy bins, shape and maximum of wall losses, prior live steps below 1 MeV before a hot hit and physical and GPU time. At a cap save and report partial ledgers without a new look. An invalid state stops the trace.
- **Cost and stop.** The existing data cannot settle the marks. This test can establish an early miss on both meshes and stop. Long-time convergence through 0.7 s would need about 35 h. The checks and traces cost an estimated 1.76, 3.18 and 6.35 local GPU hours at maximum horizon. One pooled 11.87 GPU-hour hard stop including verification, overhead and restarts. An incomplete stage at that limit ends unresolved. Use Rule W, idle priority, one GPU job at a time in segments under 30 min, RunReporter, mirrored recovery states and PAUSE. No paid compute.

**Chair forecast.** Check passes 88%. Given a pass, coarse call by 190 ms 85%, at look one or two 60%. Given a call, confirmation 93%. Overall resolved miss 70%, unresolved 30%, pass excluded. W_hot at call 11.5–14 points. Main risk is fewer well births on fresh rows, keeping W_hot within one point of the mark throughout. Compare against T-347's 8.3% and the first 1,024.
