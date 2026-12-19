# T-393 · Can two dwell laws bound alpha retention in the 15 T straight throat?

**UNRESOLVED against 85% at 30 keV. Calibration failed before stage 1.** The pessimistic law P covers all 20 training comparisons. The optimistic law O cannot be made by any finite scaling of the T-390 threshold. Eight early comparisons each recorded zero losses in 256 paths. Every finite multiplier still gives some particles a threshold small enough for early loss.

At 3.5 MeV the even pairs recorded 0/256 below and 0/256 above the face at both 0.05 and 0.10 ms. At 1 MeV both sides recorded 0/256 at both 0.175 and 0.350 ms. These are cumulative counts on the same paths at successive times. A sample with zero losses leaves room for a small true probability. The exact calibration rule allows none.

## Frozen scoring plan

Apply the [chair's specification](../notes/t390_t392_reopening_tests.md#L60) with the [T-390 shape-3 fit](t390_straight_throat_dwell.md#L33) unchanged. Use the same 15 T deck, 4× calibration grid, physical band, pitch evolution, birth radii and loss flags. Keep the same power law in energy. For a given bound the threshold is multiplied by one positive finite number s common to both sides, both energies and all times. Equivalently divide both fitted clock rates by s. Loss is monotone decreasing in s.

**Calibration gate.** Use only T-385's even pairs within each near-face class at 3.5 and 1 MeV. Keep signs together, count both signs, and include a wall-envelope hit at a right endpoint. Compare means separately above and below at 5, 10, 20, 50 and 100% of the 1 and 3.5 ms horizons, 20 comparisons per bound. P uses the largest s ≤ 1 such that predicted loss ≥ observed loss in every comparison. O uses the smallest s ≥ 1 such that predicted loss ≤ observed loss in every comparison. A scale of 1 is retained if it already works. No sampling allowance at calibration.

Solve by monotone bracketing and bisection on the log scale, returning the feasible endpoint with a relative interval below 10⁻⁹. Check exact zero and unit fractions by support before searching. For a near-face start and positive time, the accumulated in-band residence is positive almost surely and bounded above by elapsed time. A shape-3 Erlang threshold gives a loss probability strictly between zero and one for every finite s > 0. An observed zero therefore makes O impossible and an observed one makes P impossible. A zero from numerical underflow cannot satisfy the rule. Infinite scaling would switch off dwell losses altogether. Record both calibration outcomes and stop if either bound fails. No relaxation, refit or replacement.

1. **Held-out bounds.** After committing and pushing both scalings, score the odd pairs and all ordinary passing and leg-trapped pairs. At each of the 40 T-390 comparisons require P underprediction and O overprediction ≤2 SE, with each law's own T-385 paired SE and the same sparse-event floor for earlier times and ordinary classes. Require each absolute 2× to 4× shift ≤0.5 percentage point.
2. **Blind 2 MeV.** After a stage 1 pass, commit and push both predictions at all five endpoints on each side before any new trace. Use T-347's deck and tracer with 256 pairs per side, 1.75 ms, stream 3900000, 30 GPU minutes maximum. Require every observation within the O to P interval allowing 2.5 SE at each end.
3. **Production.** After both checks pass, run 65,536 matched births at 30 keV for each law on 2× and 4×. Report retention and all wall energy ≥1 MeV including prompt and overflow, check the ledger and grid sensitivity. Use the refined figures. Both retentions ≥85% and P hot loss ≤10 points resolve a pass. Both below 85% resolve a miss. Otherwise report the width and leave retention unresolved.

Stop at the first failed gate. The archived traces can settle feasibility and held-out coverage before the GPU is used. Only a surviving bracket warrants blind tracing and slowing runs for dossier 08. Budget estimate under 5 local CPU minutes and 30 local GPU minutes, 0 CU. The chair assigns 70% to stage 1, 70% to stage 2 conditional on stage 1, then 45/45/10% to below/straddling/above. Overall forecast 22% resolved miss, 5% resolved pass, 73% unresolved.

## Calibration results

**P passed 20/20.** The closest feasible threshold multiplier to unity was 0.6166662445379381. The next tested value, 0.6166662448250957, failed. The limiting comparison is 3.5 MeV just above the face at 0.20 ms. The direct loss was 9/256 (3.515625%), the original law gave 1.028321% and P gave 3.515625004%. The effective clock rates κ/s are 4,205.548211 s⁻¹ at 3.5 MeV and 4,334.568006 s⁻¹ at 1 MeV. This is a training result only.

**O failed.** Eight of 20 comparisons cannot be satisfied for any finite multiplier. The table gives percentages of paths lost on the 4× training grid. The middle columns are the unscaled T-390 model. O would have to reach exactly zero in both columns on all four rows.

| MeV | ms | Unscaled below, % | Unscaled above, % | Observed below | Observed above |
|---:|---:|---:|---:|---:|---:|
| 3.5 | 0.050 | 0.028975 | 0.026113 | 0/256 | 0/256 |
| 3.5 | 0.100 | 0.197052 | 0.172829 | 0/256 | 0/256 |
| 1.0 | 0.175 | 0.492165 | 0.453482 | 0/256 | 0/256 |
| 1.0 | 0.350 | 1.965925 | 1.848621 | 0/256 | 0/256 |

**Why O fails exactly.** Every training start lies inside the band. For any positive time δ up to the endpoint, a particle in a cell with total pitch jump rate r has probability exp(−rδ) of staying put for δ. On such paths, thresholds below κδ/s suffice for loss. With F₃ the unit-rate Erlang shape-3 cumulative distribution, the loss probability is at least exp(−rδ) F₃(κδ/s) > 0. This holds for every finite s > 0, however large. The driver checked the starting cells and rates and evaluated this lower bound at unit scale. The limiting case s → ∞ removes the dwell loss channel. Adopting it would change the specified law.

## Scope, forecast and slips

The stop rule applied at calibration. There is no pair of frozen laws, held-out score (2 SE and 0.5 point), blind prediction commit or 2 MeV trace (2.5 SE). Neither pitch grid has a retention bracket, a bracket width or a loss above 1 MeV from this test. T-347's original-grid 78.70% remains unconverged. The failure concerns exact coverage of finite-sample counts and leaves the physical loss rate open.

The chair's **73% unresolved call hit** through a failed gate. The forecast of reaching and passing stage 1 (70%) missed at its prerequisite. The held-out accuracy itself, the conditional blind check and the forecast bracket of 77–86% remain unscored.

Plan `43558f0951be74a78937871a8c55d2a01c484dcf` was pushed before the run. No slips, retries or changes of rule. The [driver](../scripts/t393_straight_throat_bracket.py) imports the frozen T-390 solver. All [six synthetic checks](../tests/test_t393_straight_throat_bracket.py) passed, including exact Erlang probabilities, the two one-sided extrema, split and endpoint handling. The [JSON](t393_straight_throat_bracket.json) records all 20 comparisons, the limiting row and input hashes. Result and D copy agree. The CPU slot was occupied for 4.605 s including tests (4.0625 process CPU seconds recorded, 2.5625 for calibration). Queue time was 922.209 s. GPU time and paid spend were zero.
