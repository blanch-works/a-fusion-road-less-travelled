# T-385 · Can a residence rate predict loss in the 15 T straight throat?

**Stage 1 failed. Retained alpha energy at 30 keV remains unresolved.** At 1 MeV the fitted rate predicts 8.67% and 8.32% loss by 0.35 ms on either side of the pitch boundary. No held-out particle had reached the wall by then, across 512 traces. The predicted losses exceed the timing tolerance on both sides, even allowing perfect correlation of the two signs at each start. The same fit passes all four end-of-trace comparisons.

The CPU result ends the test. Neither the original 78.70% on the T-347 grid nor this rate fit settles the 85% reopening mark. The next test needs a capture law that carries the delay to wall loss and can predict held-out first-loss times. The chair's 55% forecast of a failed gate and unresolved retention was borne out.

## Question and method

[T-383](t383_bend_alpha_checks.md) found that the T-347 split gives repeated chances of loss at a pitch face as the cells narrow. T-385 asks whether a rate per second spent near that face reproduces both the time course and total of the archived direct losses. The rate is an effective description of loss in a fixed pitch interval. The two rate estimates below apply only to this interval and these launch populations.

- Use the 15 T T-347 deck, 3 T legs and 25 T straight plateaus. The split is disabled. Keep the physical interval λf − 0.005 ≤ λ < λf + 0.005 with λf = 0.19999665258507743. A trajectory spends hazard κ(E) dt in this interval and zero outside. Initial connector-well births are a separate prompt channel and are excluded from this fit.
- At fixed energy the survival vector is exp[t (ν L − κ Iband)] 1. L is the conservative T-347 backwards pitch generator, Iband a diagonal indicator, and ν = νpk [1 − (r/a)⁴] uses each birth radius. Use each start's actual shell and cell. Evaluate the exponential by inverse Laplace quadrature with tridiagonal solves. The tests compare this method with a dense matrix exponential, uniform-rate survival and an independent eigensolve on the saved grids.
- Use the first wall-envelope crossing in the saved event array. Keep the two signs of parallel velocity together. Within each near-face class, zero-based even starts enter the fit and odd starts are held out. Ordinary passing and leg-trapped starts are entirely held out. No additional trajectories were generated.
- Fit one positive κ per energy across both sides on the 4× grid, maximising the grouped likelihood of the two sign outcomes at each start. The first-event intervals end at 5%, 10%, 20%, 50% and 100% of the horizon. Loss at the right endpoint counts in the interval. A survivor contributes the survival probability at the horizon. The fit uses both signs. The checks take one start as the independent sampling unit.
- Freeze each fitted rate for the 2× and 4× predictions. The archived T-383 grids contain 370 and 740 cells. The same physical band occupies eight and sixteen cells respectively. The fit and the scoring plan were checkpointed separately, with the plan written before fitting.

## Fit on even pairs

| Alpha energy (MeV) | Horizon (ms) | Training pairs | Training losses | κ (s⁻¹) |
|---:|---:|---:|---:|---:|
| 3.5 | 1.0 | 256 | 111/512 | 404.567608 |
| 1.0 | 3.5 | 256 | 161/512 | 517.344785 |

The interpolant is κ(E) = 404.567608 × (E / 3.5 MeV)^γ s⁻¹ with γ = −0.196278699. The shorter high-energy horizon and energy-dependent pitch diffusion both enter the fit. These are effective rates, with no independent validation of the interpolation.

## Acceptance gates

| Check | Rule | Outcome |
|---|---|---|
| Near-face horizon loss | Each of four held-out classes within 3 paired standard errors | **Pass** · largest absolute z = 2.15 |
| Near-face timing | Each earlier cumulative loss within 3 standard errors | **Fail** · 14/16 pass, two fail at 1 MeV and 0.35 ms |
| Ordinary passing and leg-trapped horizons | Each within 3 standard errors | **Pass** · 4/4 |
| Ordinary passing and leg-trapped timing | Each earlier cumulative loss within 3 standard errors | **Pass** · 16/16 |
| Conditional pitch refinement | Absolute 2× to 4× shift below 1 percentage point at each time and class | **Pass** · 40/40, maximum 0.07883 point |
| Blind 2 MeV prediction and traces | 256 pairs per side, 1.75 ms, same loss and timing rules | Unrun after stage 1 failure |
| Half-width sensitivity | Refit at half width and compare retention within 1 point | Unrun |
| Gross and ≥1 MeV lost energy | Each absolute mesh shift plus 2 paired standard errors ≤0.5 point | Unrun |
| Energy ledger | Absolute z <3 | Unrun |
| Sub-MeV capture bracket and 85% comparison | Report sensitivity and compare the supported retention range with 85% | Unresolved |

For start i, let pᵢ be the predicted 4× loss probability by the check time and yᵢ the mean of its two sign flags. The paired SE is the sample standard deviation of pᵢ − yᵢ divided by √N. The four near-face horizon gates use this SE directly. For interior times and the sparse ordinary controls, use the larger of that SE and √[Σ pᵢ(1 − pᵢ)] / N. The second term allows both signs to move together under the fitted model, so no observed losses need not imply a vanishing SE. The z values are signed model-minus-direct differences divided by the gate SE, conditional on the fitted rates. These are pointwise checks of cumulative loss. Successive times on one trajectory are dependent.

## Horizon losses

Percentages are fractions of paths. SE is in percentage points. The ordinary classes use all archived pairs. Near-face counts use half of the T-383 comparison deck.

| MeV | Class | ms | Direct count | Direct % | 2× % | 4× % | SE | z | Gate |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 3.5 | Below face | 1.0 | 44/256 | 17.188 | 22.011 | 21.932 | 2.211 | 2.15 | Pass |
| 3.5 | Above face | 1.0 | 51/256 | 19.922 | 20.881 | 20.830 | 2.353 | 0.39 | Pass |
| 3.5 | Ordinary passing | 1.0 | 5/512 | 0.977 | 0.816 | 0.824 | 0.537 | -0.28 | Pass |
| 3.5 | Leg-trapped | 1.0 | 0/256 | 0.000 | 0.033 | 0.031 | 0.153 | 0.20 | Pass |
| 1.0 | Below face | 3.5 | 66/256 | 25.781 | 29.853 | 29.817 | 2.820 | 1.43 | Pass |
| 1.0 | Above face | 3.5 | 79/256 | 30.859 | 29.189 | 29.166 | 2.939 | -0.58 | Pass |
| 1.0 | Ordinary passing | 3.5 | 24/512 | 4.688 | 4.886 | 4.888 | 1.247 | 0.16 | Pass |
| 1.0 | Leg-trapped | 3.5 | 1/256 | 0.391 | 0.682 | 0.666 | 0.670 | 0.41 | Pass |

## Earlier near-face losses

Each row gives the cumulative number of paths lost by the stated time. At 1 MeV the 4× prediction at 0.35 ms corresponds to about 22 and 21 losses below and above the face respectively. By 3.5 ms the traces have lost 66 and 79. A single rate starts removing particles too soon.

| MeV | Class | ms | Direct count | Direct % | 4× % | SE (points) | z | Gate |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 3.5 | Below face | 0.050 | 0/256 | 0.000 | 1.853 | 1.192 | 1.55 | Pass |
| 3.5 | Below face | 0.100 | 0/256 | 0.000 | 3.529 | 1.630 | 2.16 | Pass |
| 3.5 | Below face | 0.200 | 4/256 | 1.563 | 6.520 | 2.181 | 2.27 | Pass |
| 3.5 | Below face | 0.500 | 23/256 | 8.984 | 13.605 | 3.026 | 1.53 | Pass |
| 3.5 | Above face | 0.050 | 0/256 | 0.000 | 1.742 | 1.156 | 1.51 | Pass |
| 3.5 | Above face | 0.100 | 0/256 | 0.000 | 3.273 | 1.572 | 2.08 | Pass |
| 3.5 | Above face | 0.200 | 3/256 | 1.172 | 6.026 | 2.102 | 2.31 | Pass |
| 3.5 | Above face | 0.500 | 28/256 | 10.938 | 12.744 | 2.944 | 0.61 | Pass |
| 1.0 | Below face | 0.175 | 0/256 | 0.000 | 5.408 | 1.998 | 2.71 | Pass |
| 1.0 | Below face | 0.350 | 0/256 | 0.000 | 8.673 | 2.486 | 3.49 | **Fail** |
| 1.0 | Below face | 0.700 | 14/256 | 5.469 | 13.244 | 2.994 | 2.60 | Pass |
| 1.0 | Below face | 1.750 | 37/256 | 14.453 | 21.628 | 3.636 | 1.97 | Pass |
| 1.0 | Above face | 0.175 | 0/256 | 0.000 | 5.133 | 1.950 | 2.63 | Pass |
| 1.0 | Above face | 0.350 | 0/256 | 0.000 | 8.320 | 2.440 | 3.41 | **Fail** |
| 1.0 | Above face | 0.700 | 21/256 | 8.203 | 12.805 | 2.952 | 1.56 | Pass |
| 1.0 | Above face | 1.750 | 50/256 | 19.531 | 21.067 | 3.602 | 0.43 | Pass |

## Scope and records

The timing mismatch persists on both pitch meshes. It rules out this fixed-width, memoryless rate under the stated gates. The data establish a delay in first wall losses relative to this model. They leave the separate times of capture, escape and drift to the wall undetermined. A matched slowing-down calculation, sampling error on retained energy, sensitivity to the band width and the low-energy bracket all remain unchecked.

The [result file](t385_straight_throat_rate.json) includes all 40 comparisons, input hashes, likelihoods, the gate definitions and the stop decision. The [driver](../scripts/t385_straight_throat_rate.py) reads the T-347 starts and fixed-energy traces and the T-383 shell checkpoints. The [eight CPU tests](../tests/test_t385_straight_throat_rate.py) passed. The fit and scoring took 40.06 CPU seconds, 41.45 seconds elapsed in the driver. The test launcher occupied the CPU slot for another 3.06 seconds. GPU use was zero. The fit checkpoints and results were read back from the archive.
