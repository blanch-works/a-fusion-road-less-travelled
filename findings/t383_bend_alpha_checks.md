# T-383 · Straight-throat capture, short-bend barriers and alpha loss counters

**Verdict.** The 15 T split rule fails the matched comparison in all four classes. Its loss probability rises sharply with pitch resolution. The corrected single-arc means still reject every short bend. Restoring omitted exit energy and pooling reset visits changes two supporting statements in T-311. Gross retained energy stays unchanged.

The [machine-readable results](t383_bend_alpha_checks.json) include input hashes, controls and individual means. The [driver](../scripts/t383_bend_alpha_checks.py) read the saved decks and used one CPU worker. Each shell and geometry has a restart file under `logs/t383/checks/` with a verified backup. The four shell files contain the complete reconstructed edge, mass and conductance tables and loss estimates. The run used 54.45 CPU seconds. No new orbit or slowing-down campaign was run.

## A · Does the 15 T split reproduce near-face losses?

Compare the same 256 starting points per class with both signs of parallel velocity. Below and above refer to the intervals of width 0.005 either side of λf = 0.19999665258507743. The saved T-347 loss flag is the first envelope crossing by the horizon. Every counted loss in these classes followed a well turn. The measured counts therefore isolate the relevant failure without a fitted contribution from the separate no-turn hazard.

Hold birth density and energy fixed. Use 1 ms at 3.5 MeV and 3.5 ms at 1 MeV. The archived peak scattering frequencies are 0.1466854133 and 0.9059272346 s⁻¹ respectively. Use each start's shell, pitch cell and clock Q = νpk [1 − (r/a)⁴] t. For the backwards generator L, multiply only the upward off-diagonal rate across the face by 1 − p. Keep the full exit rate in the diagonal. The predicted loss is 1 − exp(Q L) 1 evaluated at that start. Recompute p = Kwell/Kface on every mesh using the original 3 × 32 transverse quadrature per shell and 0.02 m longitudinal sampling.

The direct column gives counts and percentages. Model columns give predicted loss in percent with signed differences in paired standard errors in brackets. SE is the sample standard deviation over starting points of predicted loss minus the mean of the two sign flags, divided by √256. The last two numerical columns are percentage points. A match requires |z| ≤ 3 and an absolute 2× to 4× shift below one point.

| MeV | Start | Direct (%) | Base (%) (z) | 2× (%) (z) | 4× (%) (z) | SE at 4× | 4× − 2× | Verdict at 4× |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 3.5 | below | 104/512 (20.313) | 9.095 (-6.39) | 15.914 (-2.53) | 26.335 (+3.46) | 1.743 | +10.422 | excess |
| 3.5 | above | 102/512 (19.922) | 7.165 (-7.25) | 15.044 (-2.78) | 27.209 (+4.16) | 1.751 | +12.165 | excess |
| 1.0 | below | 141/512 (27.539) | 41.780 (+6.68) | 59.536 (+14.97) | 74.595 (+22.08) | 2.131 | +15.060 | excess |
| 1.0 | above | 165/512 (32.227) | 40.093 (+3.81) | 58.838 (+12.88) | 74.641 (+20.57) | 2.062 | +15.803 | excess |

**Controls.** The grids have 185, 370 and 740 cells with the face at edge 29, 58 and 116. Reconstructed base masses, conductances and split probabilities agree with the saved table to 2.13 × 10⁻¹³ absolute. The maximum closed-chain survival error at p = 0 is 1.88 × 10⁻¹¹. At p = 1, absorption from below agrees with the separate first-entry eigensolve to 1.66 × 10⁻¹². For the actual split, Poisson uniformisation and a symmetrised tridiagonal eigensolve agree within 6.01 × 10⁻¹². All clear 10⁻⁸.

| Shell, inner to outer | Base p | 2× p | 4× p |
|---:|---:|---:|---:|
| 1 | 0.093885693 | 0.093885693 | 0.093885693 |
| 2 | 0.093878141 | 0.093878141 | 0.093878141 |
| 3 | 0.093869110 | 0.093869110 | 0.093869110 |
| 4 | 0.093854883 | 0.093854883 | 0.093854883 |

**Interpretation.** Finer cells give repeated chances to be killed at the same physical face. The per-crossing probability stays near 9.39% throughout. All four loss predictions rise monotonically. Both 3.5 MeV classes start in deficit, pass through the three-SE band at 2× and finish in excess. Both 1 MeV classes already show excess at base resolution. The 4× losses exceed the direct values by 6.02–47.06 points. All four fail the mesh criterion. This is the repeated-kill signature. A converged physical cost cannot be assigned to this rule.

**Unchecked.** The 78.70% retained at 15 T remains a result on the original mesh. This conditional test gives no corrected gross retention or sign for its net bias across the whole slowing history. The 85% reopening mark remains unmet. The original 65,536-birth, 30 keV row took 30.75 GPU seconds at base resolution in T-347. Its refinements remain unrun. Allow an estimated 1–3 GPU minutes for 2× and up to six more for 4× if the size of the shift matters. The comparison would keep the same physical births, jump streams, masks, speed grid and horizon. Other throats and an alternative physical capture law remain unchecked.

## B · Does the single-arc classification survive reversal?

On the field [1, 2, 1] with the left side guarded, the right shoulder can reach the join. The old rule takes both barriers from the first global minimum. It fails reversal by 0.6187184335. The corrected rule looks from each sample to each join, takes the running maximum along each route and uses the lower of the two barriers, treating the guarded direction as closed.

| Rule | Forward single-arc share | Reversed with guard swapped, mapped back | Maximum error |
|---|---|---|---:|
| Old | [0.618718, 0, 0.618718] | [0, 0, 0] | 0.618718 |
| Corrected | [0.618718, 0, 0] | [0.618718, 0, 0] | 0 |

For an independent check, split mirror field at the join and peak values. In each interval, trace accessibility from each open join to the first blocked sample. Integrate (3 + 3ξ²)/4 over the remaining pitch intervals at each sample. The maximum difference from the new share across the scan is 1.77 × 10⁻⁹ or less. Reversal error is zero. The old means reproduce the archive within 2 × 10⁻¹⁷ in fractional units.

Use the signed integral inside each arc, sum absolute arc contributions, divide by the original pocket normalisation, average with r² weights and take the worse pocket. Each entry below is the mean single-arc residual in percent. The cut is 1%.

### Main scan · 6 × 24 samples, 0.25 m panels

| Radius (m) | Field (T) | Old (%) | Corrected (%) | Relative to cut |
|---:|---:|---:|---:|---|
| 4 | 15 | 6.122728 | 6.122728 | above → above |
| 4 | 18 | 5.802769 | 5.802769 | above → above |
| 4 | 20 | 5.627069 | 5.627069 | above → above |
| 5 | 15 | 5.380116 | 5.380116 | above → above |
| 5 | 18 | 5.105623 | 5.105623 | above → above |
| 5 | 20 | 4.954598 | 4.954598 | above → above |
| 6 | 15 | 4.849471 | 4.850545 | above → above |
| 6 | 18 | 4.607448 | 4.607448 | above → above |
| 6 | 20 | 4.462847 | 4.473494 | above → above |
| 6.9 | 15 | 4.485275 | 4.485275 | above → above |
| 6.9 | 18 | 4.263283 | 4.263283 | above → above |
| 6.9 | 20 | 4.140820 | 4.140820 | above → above |
| 8 | 15 | 4.132686 | 4.132686 | above → above |
| 8 | 18 | 3.930612 | 3.930612 | above → above |
| 8 | 20 | 3.819013 | 3.819013 | above → above |
| 10 | 15 | 3.658854 | 3.658854 | above → above |
| 10 | 18 | 3.482816 | 3.482816 | above → above |
| 10 | 20 | 3.385449 | 3.385449 | above → above |
| 12 | 15 | 3.316827 | 3.316827 | above → above |
| 12 | 18 | 3.159053 | 3.159053 | above → above |
| 12 | 20 | 3.071692 | 3.071692 | above → above |

### Archived doubled subset · 12 × 48 samples, 0.125 m panels

| Radius (m) | Field (T) | Old (%) | Corrected (%) | Relative to cut |
|---:|---:|---:|---:|---|
| 4 | 18 | 6.013371 | 6.013371 | above → above |
| 5 | 15 | 5.576266 | 5.576266 | above → above |
| 5 | 18 | 5.292347 | 5.292347 | above → above |
| 6 | 18 | 4.776843 | 4.776843 | above → above |
| 6.9 | 18 | 4.420575 | 4.420575 | above → above |
| 8 | 18 | 4.076106 | 4.076106 | above → above |
| 10 | 18 | 3.612276 | 3.612276 | above → above |
| 12 | 18 | 3.276811 | 3.276811 | above → above |

**Verdict.** Both rules put 21/21 main rows and 8/8 doubled rows above 1%. The largest change is +0.010647 point at 6 m and 20 T, below the 0.2-point comparison tolerance. The main range stays 3.07–6.12% and the doubled range stays 3.28–6.01%. This one cut still rejects all rows. The chair's 80% forecast holds. Part A produced the chair's 35% excess outcome.

**Unchecked.** These are pitch integrals over the sampled field. Continuous-field barrier errors, orbit transport and changes to the two-arc class were outside this check. No row passed the single-arc cut, so no further geometry or engineering cuts were repeated.

## C · What energy and visits did T-311 omit from the printed comparison?

Pool the two saved production batches at rate 1024 for each temperature, 131,072 births and 461,373,440.018543 keV of initial energy per temperature. The main laws are cumulative, signed walk and buffered reset. The old histogram includes 3,600 keV in its last bin. Its lost-energy weights omit all larger exits and the step-zero pocket. Recover overflow from unrestricted wall energy minus prompt energy and the sum of the six non-prompt bins. Independently sum the three non-prompt side energies and subtract the bins below 1,000 keV. These two calculations close to 10⁻⁵ keV on the saved aggregates. All paths are resolved. The aggregate overflow is recoverable to saved precision. Individual overflow energies are unavailable.

Energy columns labelled points give percentage points of birth energy. Both the old and corrected band columns exclude the prompt pocket. The final column includes that pocket, worth 0.923920 point in every row.

| Electron keV | Law | Old band points | Exits >3,600 keV | Restored keV | Added points | Corrected band ≥1 MeV | All ≥1 MeV |
|---:|---|---:|---:|---:|---:|---:|---:|
| 30 | Cumulative | 20.817090 | 59 | 214018.045 | 0.046387 | 20.863477 | 21.787396 |
| 30 | Signed walk | 20.658421 | 62 | 224892.128 | 0.048744 | 20.707165 | 21.631085 |
| 30 | Reset | 20.566125 | 63 | 228477.486 | 0.049521 | 20.615646 | 21.539565 |
| 24 | Cumulative | 18.688990 | 27 | 97776.880 | 0.021193 | 18.710182 | 19.634102 |
| 24 | Signed walk | 18.514024 | 29 | 105008.693 | 0.022760 | 18.536784 | 19.460704 |
| 24 | Reset | 18.432191 | 30 | 108609.624 | 0.023541 | 18.455731 | 19.379651 |

**Band loss at or above 1 MeV** is **20.615646–20.863477 points at 30 keV** and **18.455731–18.710182 at 24 keV**. At one decimal place those ranges are **20.6–20.9** and **18.5–18.7**. The unrestricted wall ledger already contains this energy. Gross retention across the three laws stays 75.4–77.1% and 77.5–79.3% respectively.

For reset visits, count starts and losses by entry energy over [0, 100), [100, 300) and [300, 1,000) keV. Safe means the visit ended without loss. Pool the counts first. A particle can visit repeatedly.

| Electron keV | Old 300–1,000 keV only | Started below 1 MeV | Lost | Safe | Pooled safe (%) |
|---:|---:|---:|---:|---:|---:|
| 30 | 98.829892% | 3,057,550 | 7,668 | 3,049,882 | **99.749211** |
| 24 | 98.814301% | 3,172,521 | 7,563 | 3,164,958 | **99.761609** |

**Unchecked.** Visit counts give a descriptive fraction. They cannot supply independent-particle uncertainties or choose a physical memory law. This rescore preserves the saved trajectories, handover and losses.
