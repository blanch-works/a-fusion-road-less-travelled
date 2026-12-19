# T-282. Part E pump rate against plug potential: resolved, and why it moves

**Verdict: MEASURED. Trust: VERIFIED for the implemented part-E model, PRELIMINARY as physics** (one model, the RF-off part E sampler; resolved statistically, not cross-checked by an independent method).
Data: [`t282_pump.json`](t282_pump.json). Driver: [`scripts/t282_pump.py`](../scripts/t282_pump.py). Sampler copy: [`scripts/t282_sampler.py`](../scripts/t282_sampler.py). Tests: [`tests/test_t282_pump.py`](../tests/test_t282_pump.py).

## Answer

The rise is real but small. Converged pump rate p (s⁻¹, delete-one-group jackknife over 144 seed groups, fixed-point iteration included):

| Plug | p | rel. SE | Paired ratio to 113 kV |
|---|---|---|---|
| 113 kV | 0.0743 ± 0.0007 | 0.9% | — |
| 157.5 kV | 0.0764 ± 0.0007 | 0.9% | 1.027 ± 0.013 |
| 180 kV | 0.0763 ± 0.0005 | 0.6% | 1.027 ± 0.010 |

T-280's +46% and +82% were sampling error. So was T-249's absolute value: 0.0556 is 25% below the resolved 113 kV rate of 0.0743 s⁻¹, which exceeds T-249's "upper" 0.0712.

**Mechanism.**
- **Trapped ions are not plug-sensitive.** About 96% of them return through the throat, about 4.5% are pumped, and the plug never touches them.
- **Plug height adds about 1–1.6% at fixed scatterers.** A higher plug reflects entering ions with W/T between 113/30 and about 6 that used to leave over it, and some of those get trapped.
- **Scatterer density adds about 1–1.7%.** Reflected ions spend twice as long in the barrier as ions that clear the plug, so the passing density rises. The elasticity is about 0.5, as the chair argued.

**Budget.** With the resolved p, the measured pumped-ion and direct exit energies, 70% deposition and φ = 1:
- 180 kV is positive: +49 MW after 40 MW (+31 MW with pumped ions at 1.5 T).
- 157.5 kV stays negative: −48 MW (−67 MW).

## 0. Where the variance of P_pumped comes from (code and T-280 units)

1. **Entries.** Each population has 20,000 strip ions (stratum A, the 5.0–5.4% of entries within the collisional reach of the loss-cone edge) plus 1,000 others (stratum B), per species. Every trapping in T-280 and T-282 happened in stratum A.
2. **Trapping events and pump weight.** There are 650–850 trapping parents per population. Pumping is a continuous hazard S(1 − e^(−t_b/τ)) on every trapped bounce, so every trapped parent pumps something; there are no discrete pump events.
   - **Weights:** strip weight f_T·width/q, coefficient of variation 1.37, self-normalised per stratum and scaled by s_A. Dyadic splitting divides the weight of a parent's copies (589 / 756 splits in the T-249 population), with about 26,000 / 35,000 macro steps.
   - **Concentration:** the pumped sum has an effective sample size of only 46 (D) and 55 (T) parents. The 10 largest parents carry 37% / 33% of Σ w·P.
   - **Pooled 144 groups:** effective sample size 5,500–6,700 and top-10 share 1.0–1.6%, so no single history dominates.
3. **"Upper".** It is P + 2 SE per species, using the stratified delta-method SE, summed linearly over species in p. That is a 2σ-per-species stress, not a combined 95% bound. The per-species relative SE was 13–15% per population; combined, about 10%.
4. **Seeds.** T-280 used the same seed per species at every voltage and every iteration.
   - The entering W draws were identical. Pitch draws used the same uniforms, but the strip width depends on f, so they differed slightly.
   - The kick streams fall out of step at the first inward pass: the number of inward kicks depends on how many ions the plug took. So the differences were not paired.
   - Here, sharing seeds across plugs leaves the replicate correlation at 0.06 (157.5 kV) and 0.22 (180 kV). This confirms the Astra desk's point.
5. **T-249's population was unlucky.** At its own density it sits about 3σ below the resolved rate. With an effective sample size near 50 and a right-skewed parent distribution, small samples usually come out low.

## 1. Precision (10 ms)

**Estimator.**
- **Pooled fixed point.** All groups of a run share one declared density. Each plug has two: T-280's converged f_b at that plug, and a control at the 113 kV value (the 180 kV value for the 113 kV plug). P_pumped(f) is a power law through the two, and the fixed point f = F(f) of `iterate_E`'s map is solved exactly. Per-group iteration was not used because at 1/G of the sample it is noisy and biased by the nonlinearity of F.
- **Jackknife.** It deletes a group from every run and re-solves, so the iteration is inside the error.
- **Interpolation, not extrapolation.** The fixed points fall between each plug's two densities. f*/f_main is 1.057 at 113 kV (control at 1.165), 0.987 at 157.5 kV (control 0.910) and 0.934 at 180 kV (control 0.859). The pre-declared "within 5% of the main density" flag failed at 113 and 180 kV, but no extrapolation was needed.

| Plug | f* = f_b | trapped/passing | P_pumped D | P_pumped T | β_D, β_T (d ln P / d ln f) | pumped W/T |
|---|---|---|---|---|---|---|
| 113 | 0.02607 | 0.272 | 1.214e-4 | 1.367e-4 | 0.54, 0.44 | 1.045 ± 0.007 |
| 157.5 | 0.02675 | 0.272 | 1.269e-4 | 1.377e-4 | 0.68, 0.65 | 1.103 ± 0.007 |
| 180 | 0.02684 | 0.271 | 1.259e-4 | 1.389e-4 | 0.39, 0.35 | 1.117 ± 0.007 |

**Astra desk batch estimator.** This is the ratio of batch means, SE = sd(x₂ − r x₁)/(√N mean x₁), over 144 groups at fixed densities:

| Ratio at fixed density | r ± SE |
|---|---|
| 157.5 / 113, both at f(113) (frozen scatterers) | 1.000 ± 0.012 |
| 180 / 113, both at f(113) | 1.023 ± 0.014 |
| 180 / 113, both at f(180) | 1.004 ± 0.011 |
| 157.5 at f(157.5) / 113 at f(113) (T-280's densities) | 1.065 ± 0.015 |
| 180 at f(180) / 113 at f(113) (T-280's densities) | 1.082 ± 0.012 |

The two rows at T-280's densities carry T-280's own density differences (+10% and +16% in f, from its noisy iteration) times the elasticity.

**Gate: frozen scatterers below threshold.** Histories with W/T < 113/30 cannot depend on the plug at fixed f. Their contribution must not change, and it doesn't:
- 157.5 / 113 at f(113): 0.984 ± 0.012
- 180 / 113 at f(113): 1.005 ± 0.013
- 180 / 113 at f(180): 0.986 ± 0.011

All are within 1.3 SE. **PASS.**

Energy bands sum back to P to 3×10⁻¹⁶. Each group's sampling error is 9–12% of p. Over 144 groups the paired-ratio SE is 1.25% (157.5 kV) and 0.95% (180 kV), below the 1.5% target.

## 2. Mechanism (main densities; D / T)

**(a) Where the pump weight comes from.** Shares of P_pumped by entry energy:

| Plug | W/T < 3.77 | 3.77–5.25 | 5.25–6 | > 6 |
|---|---|---|---|---|
| 113 | 99.4% | 0.6% | 0 | 0 |
| 157.5 | 97.9% | 2.0% | 0.2% | 0 |
| 180 | 97.7% | 2.0% | 0.3% | 0.1% |

- **Trapped-ion pump probability falls with energy.** Of trapped ions in the low band, 4.2–4.8% end pumped; in the higher bands it is 2.8–3.7%.
- **The extra energy band adds about 1.5% of P at fixed scatterers.** Per entry, P_E1 + P_E2 rises from 6.5e-7 to 2.6e-6 (D, at f(113)).
- **Pitch.** 77–78% of trapping and 74–77% of pumping start at η ≥ 0.99. The rest are in [0.9, 0.99); below 0.9 is under 0.3%.

**Share of the 113 → V rise by band**, as a fraction of the total rise in p (jackknife SE):

| Rise | Total rise in p | W/T < 113/30 | 113/30–5.25 | 5.25–6 | > 6 |
|---|---|---|---|---|---|
| 157.5 kV, full (density changes too) | 0.0047 ± 0.0010 | 0.73 ± 0.06 | 0.24 ± 0.05 | 0.03 | 0 |
| 180 kV, full | 0.0059 ± 0.0008 | 0.75 ± 0.03 | 0.19 ± 0.03 | 0.04 | 0.01 |
| 180 kV, frozen scatterers | 0.0016 ± 0.0010 | 0.23 ± 0.46 | 0.60 ± 0.36 | 0.13 | 0.04 |
| 157.5 kV, frozen scatterers | 0.00002 ± 0.0009 | — | — | — | — |

At 157.5 kV with frozen scatterers the total rise is consistent with zero, so its shares are undefined.

**(b) The trapping chain.** The rows below are pooled D / T at the main densities:

| | 113 kV | 157.5 kV | 180 kV |
|---|---|---|---|
| P_trapped per entry | 0.00280 / 0.00278 | 0.00296 / 0.00297 | 0.00306 / 0.00306 |
| plug loss per entry (all first pass) | 0.0996 / 0.1004 | 0.0288 / 0.0286 | 0.0148 / 0.0148 |
| trapped: pumped | 4.22% / 4.79% | 4.32% / 4.68% | 4.22% / 4.65% |
| trapped: returned through throat | 95.77% / 95.20% | 95.67% / 95.31% | 95.77% / 95.34% |
| trapped: over the plug | 8e-6 / 1e-5 | 7e-7 / 2e-6 | 1e-6 / 9e-7 |
| trapped: at horizon | 9e-5 / 1e-4 | 9e-5 / 1e-4 | 9e-5 / 1e-4 |
| bounces to pump / return | 1043 / 39 (D), 849 / 36 (T) | 1051 / 40, 857 / 36 | 1054 / 39, 859 / 36 |
| ms to pump / return | 5.40 / 0.20 (D), 5.40 / 0.23 (T) | 5.42 / 0.21, 5.35 / 0.23 | 5.41 / 0.20, 5.36 / 0.23 |

The fate of a trapped ion does not depend on the plug. Ions that will be pumped survive about 1,000 bounces (5.4 ms). Most trapped ions return within about 40 bounces (0.2 ms).

**(c) Passing ions (quadrature, `t_pass_mean` split; identical in shape for T, times are mass-scaled):**

| Plug | Clears the plug | t_pass, clears / reflected (D, μs) | Mean t_pass (D, μs) |
|---|---|---|---|
| 113 | 10.06% | 1.47 / 4.60 | 4.29 |
| 157.5 | 2.87% | 1.31 / 4.49 | 4.40 (+2.6%) |
| 180 | 1.48% | 1.25 / 4.46 | 4.41 (+3.0%) |

f_pass rises by the same factor. trapped/passing at the fixed point is 0.272 / 0.272 / 0.271: unchanged.

**(d) Split of the rise** (jackknife):

| | 157.5 kV | 180 kV |
|---|---|---|
| plug height at the 113 kV density | 1.0099 ± 0.0094 | 1.0157 ± 0.0095 |
| scatterer density at fixed plug | 1.0172 ± 0.0045 | 1.0109 ± 0.0021 |
| total | 1.027 ± 0.013 | 1.027 ± 0.010 |
| log share of the plug factor | 0.36 ± 0.19 | 0.59 ± 0.15 |

The converse order at 180 kV gives scatterers at the 113 kV plug 1.0144 ± 0.0030, then plug at the 180 kV density 1.0122 ± 0.0084 (log share of plug 0.46 ± 0.16).

d ln p / d ln f at fixed plug:

| Plug | d ln p / d ln f |
|---|---|
| 113 kV | 0.49 ± 0.09 |
| 157.5 kV | 0.66 ± 0.13 |
| 180 kV | 0.37 ± 0.07 |

The inverse-variance mean is 0.46, against the chair's 0.5.

## 3. Pump time at 157.5 kV (24 groups, two densities each)

| τ | p (s⁻¹) | f_b | trapped/passing | p / p(10 ms) |
|---|---|---|---|---|
| 3 ms | 0.109 ± 0.006 | 0.0235 | 0.117 | 1.38 ± 0.09 |
| 10 ms | 0.0789 ± 0.0019 | 0.0269 | 0.281 | 1 |
| 30 ms | 0.057 ± 0.006 | 0.0337 | 0.61 | 0.72 ± 0.07 |

- **Slope.** d ln p / d ln τ = −0.28 ± 0.04 (fit over the three points), and d ln f_tr / d ln τ = +0.72.
- **Extrapolated densities.** The 3 ms and 30 ms fixed points lie outside their two run densities: 9% below and 15% above. They rest on extrapolating the power law. The 30 ms D parents are also heavier-tailed (top parent 3.7%, top 10 9.3%).

## 4. Budget (T-280 variants, MW after 40 MW, φ = 1, direct ions at the measured exit energy)

Pumped ions at 1.5 T / at the measured mean (1.045, 1.103, 1.117 T, each ± 0.007). Brackets give p ± 2σ at 70% deposition.

| Plug | variant | 70% | 80% | 89.44% | 100% | zero-margin deposition |
|---|---|---|---|---|---|---|
| 113 | R_p 0.3 | −668 / −648 | −608 / −588 | −552 / −531 | −488 / −468 | 1.81 / 1.78 |
| 157.5 | (b) R_p 0.3 | **−67 [−74, −59] / −48 [−55, −41]** | −7 / +12 | +50 / +69 | +114 / +132 | 0.811 / 0.780 |
| 157.5 | (c) R_p 0.83 lifetimes, mixed | −15 / +4 | +45 / +64 | +102 / +120 | +165 / +184 | 0.725 / 0.694 |
| 180 | (b) R_p 0.3 | **+31 [+27, +36] / +49 [+45, +54]** | +91 / +109 | +148 / +166 | +211 / +229 | 0.648 / 0.618 |
| 180 | (c) R_p 0.83 lifetimes, mixed | +58 / +76 | +118 / +136 | +174 / +192 | +238 / +256 | 0.604 / 0.574 |

With φ = 0 add about 53 MW: at 70% deposition, 157.5 kV (b) is −13 / +6 and 180 kV (b) is +86 / +104. The full grid is in the JSON.

These margins hold the T-275 terms and leave out everything the Astra desk's T-281 note says is unpriced: plug support, ECRH, the sloshing beam, the pump drive and radial loss.

## Forecast scoring (lab record T-282)

**Chair's forecast:**

| Item | Result | Score |
|---|---|---|
| 157.5 kV rise +3 to +20% | +2.7 ± 1.3% | MISS (0.3 points under the edge) |
| 180 kV rise +5 to +25% | +2.7 ± 1.0% | MISS |
| Most of T-280's rise is sampling error | yes | HIT |
| Elasticity at fixed plug 0.4–0.7 | 0.49 / 0.66 / 0.37, mean 0.46 | HIT |
| Conditional on a rise above +30% | not triggered | — |
| 113 kV value inside T-249's nominal-to-upper range | 0.0743 against 0.0556–0.0712 | MISS |

**Astra desk's forecast** (filed in notes/t281_plug_support.md before any T-282 output):

| Item | Result | Score |
|---|---|---|
| p(157.5)/p(113) 1.032 (1.01–1.06) | 1.027 ± 0.013 | HIT |
| Frozen scatterers 1.017 at 157.5 kV | 1.010 ± 0.009 (batch 1.000 ± 0.012) | HIT, within 1σ |
| p(180)/p(113) 1.036 (1.01–1.07) | 1.027 ± 0.010 | HIT |
| Frozen scatterers 1.020 at 180 kV | 1.016 ± 0.010 (batch 1.023 ± 0.014) | HIT |
| Absolute p 0.074–0.078 at 113 kV | 0.0743 | HIT |
| Elasticity about 0.54 | 0.46 mean (0.37–0.66) | HIT, within errors |
| Pump time 3 ms gives 1.63 | 1.38 ± 0.09 | MISS |
| Pump time 30 ms gives 0.67 | 0.72 ± 0.07 | HIT |

## Odd and open

- **T-249's own pump rates are low by about 25% at 113 kV.** It came from one population with an effective sample size of about 50. Every earlier budget that used T-249's drain at 300 m (T-249, T-271, T-275, T-277, T-280) used too small a pump rate. That made the 113 kV point look better than it is: about 90 MW less margin at the resolved rate.
- **The pump-time fixed points are extrapolated** (§3). Treat the slope as ±0.05.
- **This is the RF-off part E model** with flat pass times, a filled Maxwellian at every entry and no energy diffusion. The Astra desk's transfer risks (T-281 §1A D) apply unchanged.
- **Run.**
  - First launch with 40 single-group units: stopped after 16 units to take up the Astra desk's audit; those units were deleted.
  - Production: 40 chunk units, 621 s CPU on the CPU slot (wall 17:24–17:35).
  - Two scoring fixes were made after the run (a name typo, and NaN for empty ending classes mapped to null). Neither touched any unit.
