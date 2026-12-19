# T-311: does the drift delay in the band save the figure-eight's alpha energy?

**Status: PRELIMINARY.** Same model limits as T-307: a bounce-pooled pitch jump process, each birth keeps its radius, no radial electric field, no passing-orbit loss. The band loss is now a drift threshold taken from orbit tracers. Two of T-307's four batches per temperature were run, to fit the GPU cap.

## In plain words

- **No memory law brings the figure-eight to 80%.** T-307 found that an alpha in the band reaches the wall only after a drift delay. T-311 replaces T-307's constant loss rate with a drift clock and a threshold measured on orbits, under three memory laws.

  | Law | 30 keV | 24 keV |
  |---|---|---|
  | (i) Cumulative: displacement adds up over all visits | 75.4% | 77.5% |
  | (ii) Random sign: each visit pushes in or out at random | 76.4% | 78.6% |
  | (iii) Reset: each visit starts from zero | 77.1% | 79.3% |

  - These are fractions of alpha birth energy kept, each ± 0.07.
  - T-307's constant rate gives 76.9% and 79.1% on the same paths.
- **Why the delay helps so little.** The delay does save the slow alphas, but the energy is lost by the fast ones.
  - **Slow alphas survive their visits.** Under the reset law, 99.75% / 99.76% of visits below 1 MeV end without loss at 30 / 24 keV (T-383). The 98.8% figure covers 0.3–1 MeV alone.
  - **Fast alphas do not.** Above 1 MeV pitch scattering is slow, so an alpha stays in the band longer than the drift delay. Only 31–69% of visits there end without loss.
  - **Loss at or above 1 MeV barely depends on the law.** T-383 restores exit energy above 3,600 keV omitted by the histogram. Band loss, excluding the prompt pocket, is 20.6–20.9 points at 30 keV and 18.5–18.7 at 24 keV; counting every exit adds another 0.92 point. Gross retention is unchanged.
  - **The memory law only moves the small part below 1 MeV:** 2.9 points under cumulative, 1.3 under reset.
- **The ceiling.** Suppose no alpha were lost below 1 MeV at all. Retention would then be at most 78.5% at 30 keV and 80.6% at 24 keV. The 30 keV case cannot reach 80% through any memory law.
- **By the desk's threshold, this connector parks on alpha performance.** Every main law is below 80% at both temperatures, so which law the orbits support does not matter. The orbit measurement was therefore not run: its result could not change the action.
  - One sensitivity variant reaches 80.0% (80.04 ± 0.07) at 24 keV: the reset law without hysteresis, the most optimistic choice. The same variant gives 77.9% at 30 keV.
  - Nothing comes near the 85% that would earn the passing-orbit test.
- **The delay scales close to 1/E on the band's passing half, but not on its trapped half at 3.5 MeV.**
  - **Passing half C⁻.** The first-visit wall-time quantiles, in time × E/3.5 MeV, are 0.13 / 0.12 / 0.11 ms (90% surviving) and 0.18 / 0.15 / 0.13 ms (median) at 3.5 / 1.0 / 0.3 MeV. A fitted power law gives delay ∝ E^−p with p = 0.96 (90% surviving), 0.92 (75%) and 0.87 (median).
  - **Trapped half C⁺.** At 3.5 MeV it takes twice as long (median 0.36 ms against 0.18 ms). At 1.0 and 0.3 MeV it matches C⁻ (0.16 and 0.12 ms).
  - **Neither choice moves the answer much.** Using either the 1.0 MeV or the 3.5 MeV curve at all energies changes retention by at most 0.6 point. Treating the two halves alike changes it by at most 0.1 point.

## Numbers

Retention f_g (% of alpha birth energy) with heat split and loss split. 2 × 65,536 births per temperature, 1024 steps per τ★. Same births, speed and pitch paths as T-307.

| Mask | 30 keV f_g | e / D / T % | lost MW | 24 keV f_g | e / D / T % | lost MW |
|---|---|---|---|---|---|---|
| (i) cumulative | 75.35 ± 0.07 | 49.1 / 15.3 / 10.4 | 148 | 77.48 ± 0.06 | 54.6 / 13.2 / 9.0 | 135 |
| (ii) random sign | 76.38 ± 0.07 | 49.2 / 15.7 / 10.7 | 142 | 78.57 ± 0.06 | 54.8 / 13.7 / 9.4 | 129 |
| (iii) reset | 77.14 ± 0.07 | 49.4 / 16.0 / 10.9 | 137 | 79.32 ± 0.06 | 54.9 / 14.0 / 9.6 | 124 |
| (iii′) reset, fresh threshold per visit | 76.94 ± 0.07 | 49.3 / 16.0 / 10.9 | 138 | 79.14 ± 0.07 | 54.9 / 13.9 / 9.5 | 125 |
| T-307 constant rate (k1, reproduced) | 76.88 ± 0.07 | 49.6 / 15.8 / 10.8 | 139 | 79.07 ± 0.07 | 55.2 / 13.7 / 9.4 | 126 |
| pocket births only | 99.08 | | 5.5 | 99.08 | | 5.5 |

- **Sensitivity at 30 / 24 keV, (i) / (ii) / (iii):**
  - no hysteresis: (ii) 76.74 / 78.93, (iii) 77.86 / 80.04;
  - equal halves: 75.29 / 76.30 / 77.05 and 77.42 / 78.49 / 79.23;
  - 1.0 MeV curve at all energies: 75.30 / 76.32 / 77.02 and 77.44 / 78.51 / 79.20;
  - 3.5 MeV curve at all energies: 75.74 / 76.95 / 77.76 and 77.91 / 79.14 / 79.93.
- **Loss split.** Birth-energy points lost, at 30 keV, for (i) / (ii) / (iii):
  - after entering from the passing side: 12.9 / 12.4 / 12.0;
  - after entering from the trapped side: 9.2 / 8.7 / 8.3;
  - born in the band: 1.6;
  - pocket births: 0.9.

  The mean energy at loss is 1.72 / 1.97 / 2.15 MeV.
- **Retention against energy at loss.** Points of birth energy lost, by energy at loss, at 30 keV (0.1–0.3 / 0.3–1 / 1–2 / 2–3 / 3–3.6 MeV):

  | Law | 0.1–0.3 | 0.3–1 | 1–2 | 2–3 | 3–3.6 MeV |
  |---|---|---|---|---|---|
  | (i) | 0.20 | 2.65 | 5.14 | 6.17 | 9.51 |
  | (ii) | 0.02 | 1.97 | 5.05 | 6.15 | 9.46 |
  | (iii) | 0.00 | 1.32 | 4.98 | 6.14 | 9.44 |

  At 24 keV, (iii) gives 0.00 / 1.30 / 4.55 / 5.46 / 8.43.
- **Band visits ending without loss.** By energy at entry, at 30 keV (< 0.1 / 0.1–0.3 / 0.3–1 / 1–2 / 2–3 / > 3 MeV):

  | Law | < 0.1 | 0.1–0.3 | 0.3–1 | 1–2 | 2–3 | > 3 MeV | All |
  |---|---|---|---|---|---|---|---|
  | (i) | 99.95 | 99.4 | 91.1 | 59.0 | 40.6 | 28.1 | 96.0 |
  | (ii) | 100.0 | 99.97 | 97.1 | 65.8 | 43.9 | 30.3 | 97.9 |
  | (iii) | 100 | 100.0 | 98.8 | 68.9 | 44.8 | 31.0 | 98.5 |

  An alpha makes 66 band visits on average from birth to handoff (149 without hysteresis).

## Method

- **Paths.** T-307 stage 1 exactly. The sealed `t307_alpha_band.py` is imported: births, Philox streams for speed and jumps, cells, shell tables and the T-297 speed update are all the same. The hazard in the kernel is replaced by drift clocks.
- **Thresholds.** They come from the T-307 stage-2 tracers (T-293 orbit kernel, pitch scattering on).
  - **What is measured.** For starts inside C, the Kaplan–Meier wall time of the first continuous band visit. A path is censored at band exit (its first pitch-class change) or at the horizon. Times are scaled by E/3.5 MeV and kept separately per half.
  - **Per-path threshold.** Each path's threshold is the C⁻ quantile at its fixed uniform u = exp(−θ), where θ is T-307's Exp(1) threshold. It is interpolated in ln E between the 3.5, 1.0 and 0.3 MeV curves.
  - **Weight on the trapped half.** C⁺ displacement counts with weight w(E) = median ratio, 0.50 / 0.97 / 1.07.
  - **Quantiles beyond a tracer horizon** take max(T₁MeV(u), horizon). This covers the 3.5 MeV tail (2%) and the 0.3 MeV tail (15%).
- **Clock and laws.**
  - **Clock.** Displacement grows as 10³ w (E/3.5 MeV) dt in ms of drift at 3.5 MeV.
  - **Visits.** A visit starts on entry into C. It ends one production cell outside C (λ outside [.24068, .25932)), which is the hysteresis.
  - **Loss tests** happen in every jump segment inside C and on entry.
  - **Law (ii)** draws its sign per visit by Philox (path, visit, 3,110,000 + 10b + clock).
  - **Law (iii′)** draws a fresh threshold per visit.
- **Gates.** All passed bit for bit, at both temperatures, on 16,384 paths.
  - **(a) Frozen speed.** With dq = 10⁻³ per step for 4,096 steps, every comparison holds:
    - a zero threshold under every law (and without hysteresis) equals T-307's black C strip;
    - an infinite threshold equals closed;
    - law (i) with the exponential threshold on C⁻ equals T-307's k1.
  - **(b) Full paths to handoff.** The same comparisons hold, with identical one-step velocities.
  - **First gate run (stated).** The first gate run had dropped T-307's frozen-speed branches from the copied kernel. Its full paths then differed by FP32 contraction: 94% equal kill steps, identical kill counts, 0.0002 point. Restoring T-307's exact structure made the kernels bitwise identical.
  - **In production**, k1_exp equals T-307's k1 on the same births with a paired shift of 0.000 point.
- **Step.** Halving the step from 512 to 1024 steps per τ★ moves every law by at most 0.003 point (shift + 2 SE ≤ 0.005) at 30 keV. 1024 is the finest step on T-297's noise grid. The 95% half-width is 0.13 point.
- **Orbit measurement.** The visit-correlation driver is `scripts/t311_orbits.py`: 1.0 MeV alphas, both shoulders, with the decision rule fixed beforehand. It was not run, because (i) and (iii) do not straddle 80% at either temperature.
- **GPU.** 762 s wall on the GPU slot over three launches, against a 900 s cap: 49 s for the failed first gate run, 615 s for gates and 4 units, 98 s for the step check. The dwell kernel takes about 115 s per unit against T-307's 20 s. That is why the sample was halved, and why the step check was run at 30 keV only.

## Limits

- **Single-visit thresholds.** The thresholds come from first visits of tracers started inside C. Later visits are assumed to need the same displacement, measured from wherever the law leaves the alpha.
- **The trapped-half weight is crude.** It is a single median ratio per energy.
- **Same model limits as T-307.** The pitch process is bounce-pooled, there is no radial field and no passing-orbit loss.

## Files

- [driver](../scripts/t311_alpha_dwell.py), [scorer](../scripts/t311_score.py), [orbit driver, not run](../scripts/t311_orbits.py), [tests](../tests/test_t311_alpha_dwell.py)
- [numbers](t311_alpha_dwell.json)
- Supersedes T-307's calibrated single rate as the band-loss estimate: [T-307](t307_alpha_band.md)
