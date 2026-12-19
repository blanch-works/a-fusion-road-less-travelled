# T-307 · How much alpha energy the figure-eight keeps when the trapped–passing band is a sink

**Status: PRELIMINARY.** The pitch motion is a bounce-pooled jump process, each birth keeps its radius, there is no radial field and no passing-orbit loss. The calibrated band rate fails its own goodness-of-fit test, because losses lag band entry.

## What we learnt, in plain words

- **The figure-eight keeps about 76% of the alpha birth energy at T_e = 30 keV and 78% at 24 keV.**
  - The rate on the band's passing half C⁻ comes from orbit launches: κ = 4256 (E / 3.5 MeV)^0.95 s⁻¹.
  - With it, the gross retained fraction is **75.7 ± 0.1%** at 30 keV and **77.9 ± 0.1%** at 24 keV.
  - That loses 146 and 133 MW of a 600 MW birth power. The tandem keeps 85–87%.
  - With the desk's starting rate (2034 s⁻¹ × E / 3.5 MeV) the figures are 76.8% and 79.0%.
  - **Superseded by [T-311](t311_alpha_dwell.md) for the band loss.** T-311 replaces the single rate with a drift clock and orbit-measured thresholds. Retention there is 75.4–77.1% at 30 keV and 77.5–79.3% at 24 keV, from the cumulative to the reset memory law.
- **The answer hardly depends on how fast the band kills, once it kills at all.** Without a band only the pocket births are lost (99.1%). Even a sixteenth of the starting rate takes away 13 points. From the starting rate up to a perfectly absorbing strip the retention falls by only 2.8 points.

  | Rate on C⁻ (× 2034 s⁻¹ × E/3.5 MeV) | 0 | 1/16 | 1/4 | 1/2 | 1 | 2 | 4 | 16 | 64 | black C⁻ | black C |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | Retained at 30 keV, % | 99.1 | 86.2 | 80.1 | 78.2 | 76.8 | 75.9 | 75.3 | 74.5 | 74.2 | 74.0 | 73.6 |
  | Retained at 24 keV, % | 99.1 | 88.3 | 82.4 | 80.4 | 79.0 | 78.0 | 77.4 | 76.6 | 76.3 | 76.1 | 75.6 |

  Reaching 80% at 30 keV needs an effective band rate near a quarter of the starting rate. That is about an eighth of the calibrated rate.
- **Half the alphas never thermalise, but they leave with half their energy spent.**
  - With the calibrated rate, 50% (30 keV) and 47% (24 keV) of the alphas reach the band and are lost, at a mean energy of about 1.7 MeV.
  - The lost energy divides almost evenly between entries from the passing side (12.0 points at 30 keV) and from the trapped side (10.2). Births inside the band add 1.2 points and isolated-pocket births 0.9.
  - Keeping the pocket births alive changes nothing (+0.03 point): they are born next to the band and enter it anyway.
- **Heat split.**
  - Calibrated case: electrons get 49.3%, D 15.4% and T 10.5% of the birth energy at 30 keV. At 24 keV the shares are 54.8%, 13.3% and 9.1%.
  - Closed system (no band): 60.9 / 22.5 / 15.4% at 30 keV, the exact T-297 passage split.
  - The band takes 11.6 points from the electrons and 12.0 from the ions. Against the closed split the ions lose a third of their share and the electrons a fifth, because the lost alphas would still have slowed through the energies where ion drag dominates.
- **The perfectly absorbing strip is only 2–3 points below the finite one, not 6–12.** Most alphas that reach C⁻ die there even at the starting rate. The black strip is therefore a tight floor: 73.6% (all of C) and 74.0% (C⁻) at 30 keV, 75.6% and 76.1% at 24 keV.
- **Isolated-pocket births are 0.90% of births.** The deterministic tube quadrature gives 0.898%, against the desk's hand estimate of 0.9% (0.6–1.2%). The birth samples give 0.86–0.96%.
- **The calibration shows a delay that a single rate cannot hold.**
  - The launches at 3.5, 1.0 and 0.3 MeV used pitch scattering and the T-293 orbit kernel, starting inside C⁻, on its two shoulders and in C⁺.
  - Nothing reaches the wall for about 0.1 ms × 3.5 MeV/E. After that, losses come quickly: 92% of 3.5 MeV starts in C⁻ are lost by 1 ms and 82% of 1 MeV starts by 3.5 ms.
  - C⁺, the band's trapped half, is not safe either: 60% of 3.5 MeV starts there are lost by 1 ms.
  - The fitted effective rates on C⁻ are 3880 ± 95, 1572 ± 41 and 379 ± 19 s⁻¹ at 3.5, 1.0 and 0.3 MeV. The 0.3 MeV value is weak: its 2.5 ms window sees only the first 1.3 ms after the delay.
  - On held-out starts the exponential model over-predicts loss before the delay and under-predicts it near the end of each window, so the goodness-of-fit test fails at every energy.
  - The physical-birth control passes where it matters. The weighted 1 ms wall loss at 3.5 MeV is 2.89% against the model's 2.92%, reproducing the T-293 pilot (2.890%). At 1.0 MeV it is 5.10% against 4.87% by 3.5 ms.

**Decision it changes.**
- Both temperatures fall below the desk's 80% cut on the calibrated case, so by that threshold the connector parks on alpha performance.
- One assumption could still move the answer: a lag that resets every time an alpha leaves the band. If it does, alphas that cross the band quickly at low energy (crossing in tens of µs against a delay of 0.35 ms at 1 MeV and 1.2 ms at 0.3 MeV) would survive more often than any constant rate allows. Only a lag-aware kernel can settle this. **[T-311](t311_alpha_dwell.md) settled it.** Even a lag that resets at every exit keeps only 77.1% at 30 keV and 79.3% at 24 keV. The low-energy crossings do survive (99.75% / 99.76% of reset visits below 1 MeV at 30 / 24 keV, T-383), but most of the lost energy goes in visits above 1 MeV, where the alpha stays in the band past the delay.
- The retention-against-rate curve bounds what that could buy: 80% needs the effective rate cut fourfold below the starting law at every energy.

## How it was done

**Model** (scripts/t307_alpha_band.py; notes/t307_alpha_band_spec.md §2).
- **Speed and bath heats.** These use T-297's vector update, copied. It matches `t297_alpha_te.run_paths` to roundoff: 99.9% of single-step velocities are identical and the rest differ by one FP32 ulp from compiler contraction. Mean steps and heats agree to 10⁻⁶. 99.85% of paths stop on the same step.
- **Pitch.** It is a jump process on λ = (1−ξ²)/β cells, with the spec's faces and four cells per 0.0065 in C. Cell masses and face conductances come from a deterministic quadrature of the tube: 4 equal-birth-mass shells, n² weight, and only phases with access to a flat leg (λ ≤ 1/H).
- **Angular clock** dq = (B/y)h. Jumps use persistent Philox counters.
- **Masks on the same paths:**
  - closed;
  - pocket births only;
  - a black strip on C and on C⁻;
  - a finite rate on C⁻ at ×1/16 to ×64 and ×10⁶ the starting law, the γ = ½ law, the inner half only, and pocket births kept;
  - in a second run, the calibrated law (central, ±2 SE).
- **Shared threshold.** All finite rates share one Exp(1) threshold per path.
- **Births.** 3520 keV, drawn from the T-293 pool law (g₃ n²) with exact leg access per birth. T_i = 30 keV, T_e = 30 and 24 keV, τ★ ∝ 1/n(r).
- **Sample.** 4 × 65,536 births per temperature at 512 and 1024 steps per τ★, plus a ×2 angular-refinement unit per temperature.

**Calibration** (scripts/t307_calibrate.py; spec §1.3, reduced to the cap).
- **Launches.** The sealed T-293 tracer at 3.50, 1.00 and 0.30 MeV, Δt v = 0.10 m, ν_pk(E) from T-297's coefficients (0.147, 0.906 and 5.08 s⁻¹), no drag. Horizons are 1.0, 3.5 and 2.5 ms.
- **Starts.** 2048 starts × 2 signs per energy:
  - 512 non-pocket births in C⁻ and 256 in C⁺;
  - 384 on each C⁻ shoulder, sampled with the diffusive-supply weight;
  - 512 physical births, for validation only.
- **Fit.** The frozen-energy jump generator with a kill rate on C⁻, fitted by grouped exit-time likelihood on even start pairs. Odd pairs are held out. Jackknife errors come from 16 groups.
- **Energy law.** A power law through the three energies.
- **Not run.** The ν-off geometry copies and the isolated-well launches.

**Gates (spec order), all passed.**
- **Tables.** Refinement (×2 in shells, angle and s) moves the pocket and C masses by 0.004 point.
- **Equilibrium.** Detailed balance to 10⁻¹⁵. Frozen-speed equilibrium occupation agrees by shell within 4 SE.
- **Constant rate.** Survival under a constant rate matches exp(−κt) within 4 SE.
- **Analytic 5 T black-strip control.** The chain converges to the analytic √q flux (−6.6, −3.2, −1.6 and −0.8% at ×1, 2, 4, 8). Mean first passages are within 1.6% at ×1 and 0.2% at ×8. The kernel agrees with the chain within 4 SE, except one start at z = 3.2 (within the 4 SE gate).
- **Reproducibility.** Chunk size and resume reproduce exactly.
- **Closed passage against `exact_passage`.** Within T-297's tolerances at both temperatures: time 0.06–0.09%, heats within 0.25 point.
- **Birth strata against T-293** within 4 SE (largest z 2.3).
- **Ledgers.** They close in the mean for every mask (largest |z| 1.0).
- **Hard rate.** The ×10⁶ rate equals the black C⁻ strip to 0.0002 point.
- **Precision.** For 512 against 1024 steps and for angular refinement ×2, each shift plus 2 SE is at most 0.24 point (limit 0.5). The 95% half-width is 0.11 point.

**GPU time.** 775 s against the 20 min cap:
- stage 1: 466 s, including about 58 s of pilot units discarded after a mask-name bug in the pilot check;
- tracers: 175 s;
- calibrated run: 134 s.

## Caveats

- **The calibrated single rate is not validated.** It fails goodness-of-fit at all three energies (lag), so it is an effective description and not a measured hazard. The 0.3 MeV point barely sees past its delay.
- **The spec's stopping rule.** It says to reject a single local rate if the calibration uncertainty exceeds 3 points. This test cannot size that uncertainty: the ±2 SE bracket moves the answer by only 0.1 point, and the lag's effect is not bounded except through the rate curve above.
- **Missing physics.**
  - No passing-orbit loss (desk rank 1, up to 22.85 points of leverage).
  - No radial field.
  - No finite-orbit width.
  - No escape from secondary wells other than through the band.
  - Birth radius fixed.
  - Most of these can only lower retention. The radial field and radial motion after birth could move it either way.
- **Bin-level mismatches.**
  - The pitch tables pool all connected phases; merging the two legs assumes rapid phase mixing.
  - C⁺ losses are carried only by diffusion into C⁻.

Files:
- [JSON](t307_alpha_band.json)
- [driver](../scripts/t307_alpha_band.py), [calibration](../scripts/t307_calibrate.py), [scorer](../scripts/t307_score.py)
- [tests](../tests/test_t307_alpha_band.py), [tests](../tests/test_t307_calibrate.py)
- [spec](../notes/t307_alpha_band_spec.md)
[line withheld: private operations]
