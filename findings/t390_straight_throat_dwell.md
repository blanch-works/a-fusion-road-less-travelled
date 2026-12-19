# T-390 · How much alpha energy stays in the 15 T straight throat?

**UNRESOLVED against 85% at 30 keV. Stage 1 failed.** Giving each alpha one threshold for time accumulated near the pitch boundary cleared all 16 early timing checks. By 1 ms at 3.5 MeV, the model lost 25.030446% of the paths starting just below the boundary. The held-out traces lost 44 of 256 (17.187500%). The difference was +3.558199 paired standard errors against a limit of 3.

The excess built up in the second half of that millisecond. By 0.5 ms the model and traces had lost 8.578160% and 8.984375%. From 0.5 to 1 ms they lost another 16.452285 and 8.203125 percentage points respectively. The largest pitch-grid shift was only 0.186025 point. The stop rule leaves the blind 2 MeV check and the 65,536-birth calculation unrun.

## Frozen scoring plan

[D65 brief](../notes/t390_t392_reopening_tests.md) · [T-385 comparisons](t385_straight_throat_rate.md) · [T-347 deck](t347_straight_throat.md) · [T-311 cumulative law](t311_alpha_dwell.md). Stop at the first failed stage. T-385 already publishes the odd-pair outcomes. Only the 2 MeV run is blind.

**Model.** Keep the T-385 conservative pitch chain, local scattering frequency, shells, starting cells and fixed interval λf − 0.005 ≤ λ < λf + 0.005. Switch off the crossing split. Keep connector-well births as T-347 prompt losses. The clock advances by κ(E) dt inside the band and pauses outside. At birth draw one dimensionless threshold from a unit-rate Erlang distribution of integer shape m. Lose the particle when the cumulative clock reaches this threshold. Its mean dwell at constant energy is m/κ(E). For m ≥ 2 the initial loss density is zero. Shape 1 recovers the T-385 exponential control.

The saved pitch-change flag uses T-293's old 0.2435 and 0.2565 edges. It cannot censor visits around this face at 0.19999665258507743. Infer the effective threshold distribution from first wall-envelope times with the pitch motion integrated out. This leaves the separate times of well capture and drift to the wall unidentified.

1. **Fit and held-out test.** Use T-385's even pairs within each near-face class at 3.5 and 1 MeV. Pool the two sides for one scale per energy. Fit κ in [1, 100000] s⁻¹ by T-385's grouped first-event likelihood on the 4× grid, including right-censored survivors. Choose the common shape from 2, 3 and 4 by the lowest sum of fitted negative log likelihoods across the two energies, breaking a tie towards smaller m. This small family covers threshold spreads of 50–71% of the mean. Freeze shape and scales before scoring. Use T-347's power law through the two scales for interpolation and extrapolation. Check the fixed-energy calculation against a matrix exponential, full-band analytical survival and the shape-1 control.

   Score the odd pairs on each side and all ordinary passing and leg-trapped pairs. T-385's endpoints are 5, 10, 20, 50 and 100% of the horizon (1 ms at 3.5 MeV, 3.5 ms at 1 MeV), inclusive. Use the 4× predictions and T-385 paired residual SE for near-face horizons. For earlier times and all ordinary checks take the larger of this SE and the T-385 perfect-sign-correlation floor. Require absolute differences ≤3 SE in all 4 near horizons, 16 near timings and 20 ordinary comparisons. Require all 40 absolute differences between the 2× and 4× predicted means ≤0.5 percentage point (D65's tighter limit).
2. **Blind 2 MeV check.** Only after stage 1 passes, commit and push forecasts for each side at all five endpoints and their first-loss bin probabilities, including survival, before tracing. Use all 256 saved pairs per side, the full T-347 15 T deck, paired signs, 0.10 m step, zero radial field, scattering on, stream 3900000 and 1.75 ms horizon. Require both 4× horizons within 2.5 paired SE and all eight earlier points within T-385's 3 SE. No refit. Cap 30 GPU minutes.
3. **Slowing down.** Only after both validation stages pass, run the same 65,536 batch-0 T-347 births at 30 keV on 2× and 4× with 1,024 speed steps per τ★. Transform the T-311 fixed survival uniform exp(−θ) to the fitted threshold. Keep T-347's speed, jump and birth streams. Check the energy ledger, path completion and speed-step sensitivity. Retention is 100 × (1 − total wall energy / total birth energy). Count all exits ≥1 MeV including prompt and overflow against the same denominator. Report both grids, paired shifts and sampling errors. Require absolute mesh shifts ≤0.5 point for both quantities. Compare 4× retention against ≥85% and hot loss against ≤10 points separately. A validation or convergence failure leaves retention unresolved.

**Value and stops.** Existing traces can disqualify the law first, using only the CPU. A pass earns a fresh energy check because neither saved energy tests interpolation. Only a blind pass earns the two refined slowing runs. These can change the retention verdict in dossier 08. The cheaper original-grid result fails the pitch check. Estimate under 30 local CPU minutes and under 30 local GPU minutes total, 0 CU. Use the launcher queue shared with the other reopening checks. Stop after these gates, with no repeat or tuning. The chair's prior assigns 55% to stage 1 passing, then 65% to stage 2 and 25% to retention ≥85% conditional on both passes. The overall forecast is 64% unresolved, 27% below and 9% at or above 85%.

## Fit and numerical checks

The even pairs gave 111/512 losses at 3.5 MeV and 161/512 at 1 MeV. Each pair shares a starting position and pitch magnitude, with opposite signs of parallel velocity. Both signs enter the fit. One pair is the sampling unit for validation.

| Shape | Negative log likelihood at 3.5 MeV | At 1 MeV | Sum |
|---:|---:|---:|---:|
| 2 | 381.813412 | 507.059627 | 888.873039 |
| **3** | **390.294933** | **498.443761** | **888.738694** |
| 4 | 404.290694 | 496.741879 | 901.032572 |

Shape 3 won by 0.134345 over shape 2. The two energies separately favour different shapes. The common shape is weakly identified. The selected κ values were 2,593.419621 and 2,672.981774 s⁻¹ respectively, giving mean accumulated dwell thresholds of 1.156774 and 1.122342 ms. Elapsed time can exceed accumulated dwell time because the clock pauses outside the band. Neither threshold is a direct measurement of drift time.

For fixed energy, an Erlang threshold of shape m is equivalent to m successive exponential stages, each advancing only inside the band. With j stages left, solve (zI − tνL + D) fⱼ = D fⱼ₋₁, f₀ = 1/z, D = tκ Iband, on the T-385 inverse Laplace contour. Eliminating the exterior pitch cells preserves excursions and returns. The [CPU tests](../tests/test_t390_straight_throat_dwell.py) check a dense matrix exponential, zero clock loss, the full-band analytical distribution, shape 1 against T-385 and halving the contour spacing on archived grids. They also check the split, likelihood, limits and an energy example including prompt and overflow losses. All 13 tests passed.

## Stage 1 results

| Check | Mark | Passed | Largest absolute value | Verdict |
|---|---|---:|---:|---|
| Near-face horizon losses | ≤3 paired SE | 3/4 | 3.558199 SE | **Fail** |
| Near-face early losses | ≤3 SE | 16/16 | 1.606132 SE | Pass |
| Ordinary passing and leg-trapped starts | ≤3 SE | 20/20 | 0.983536 SE | Pass |
| Absolute change from 2× to 4× | ≤0.5 point | 40/40 | 0.186025 point | Pass |

Near-face horizon loss as a percentage of paths. Each class has 128 held-out pairs. SE is the sample standard deviation of the 4× prediction minus the mean of the two observed loss flags per pair, divided by √128, expressed in percentage points.

| MeV | Start | ms | Lost | Direct % | 2× % | 4× % | SE | Signed z |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3.5 | Below | 1.0 | 44/256 | 17.187500 | 25.216471 | 25.030446 | 2.204189 | **+3.558199** |
| 3.5 | Above | 1.0 | 51/256 | 19.921875 | 23.488543 | 23.381434 | 2.347010 | +1.474028 |
| 1.0 | Below | 3.5 | 66/256 | 25.781250 | 32.598337 | 32.536408 | 2.824188 | +2.391894 |
| 1.0 | Above | 3.5 | 79/256 | 30.859375 | 31.698490 | 31.655960 | 2.943207 | +0.270652 |

The failing difference of +7.842946 points exceeds the 6.612568-point allowance by 1.230377 points. At the earlier 1 MeV, 0.35 ms check that stopped T-385, the dwell law predicts 1.974263% below and 1.854218% above, against zero observed on both sides. Both clear the sparse timing check. The 20 ordinary comparisons comprise 4 horizons and 16 earlier points. The [result file](t390_straight_throat_dwell.json) gives all 40 comparisons and both SE terms.

## Scope, forecast and slips

**This cumulative law with a common threshold shape is REFUTED under the frozen checks.** The data leave open how the delay depends on pitch, energy or launch position. The failure gives no corrected retained energy, no cost above 1 MeV and no direction for the error in T-347's original-grid 78.70%. T-309's thermal transport question (10–20 ms D/T at +60 kV/m, [0.148 / 0.161 m²/s](t309_resonance.md#L20) against 0.1) and connector engineering remain separate.

**Forecast.** The chair's 55% call for a stage 1 pass missed. The 64% overall call for unresolved retention hit. The conditional 65% blind-pass and 25% retention calls are unscored. The fit records the interpolated clock coefficient at 2 MeV. The run stopped before predicting losses or tracing at that energy, so there is no prediction commit. The GPU paths in the driver remain untested.

**Provenance and spend.** Scoring plan committed and pushed at `45f9b8d30dac229b7900cd57ac62687088ebf205` and [driver](../scripts/t390_straight_throat_dwell.py) with tests at `b5f50c8e905ec0a7ff3cedd760c47eec008ba37d` before the fit. No scoring changes or reruns. The fit and held-out checks used 5.625 process CPU seconds. The CPU slot was occupied for 6.373 s including startup, plus 2.059 s for tests, 8.432 s total excluding queue time. GPU use was zero, 0 CU. The archived checks avoided both downstream runs. Input hashes and the result copy on D were verified.
