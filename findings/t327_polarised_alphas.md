# T-327 · Alpha retention with spin-polarised fuel (preliminary)

**In plain words.** With D and T spin-polarised parallel to the field, the reaction sends its alphas out preferentially across the field rather than along it. We asked whether that alone lifts alpha retention in the layouts we have already scored.

We reweighted every alpha birth in the sealed runs by the polarised pitch law, so the paths, kicks and losses are the archived ones.
- **Open mirror (T-297, 3 T).** Retention goes from 84.9–87.9% to 94.9–97.0% with full polarisation.
- **Figure-eight connector (T-311).** It gains only about 5 points: 80.7–82.3% at 30 keV and 82.2–83.8% at 24 keV.
  - This is above D47's 80% cut at full polarisation, but below its 85% reopening mark under every dwell law.
  - At 80% polarisation the cumulative law at 30 keV falls back under 80% (79.6%).
  - Most of the figure-eight's loss is not a birth-cone loss. The alphas scatter into the trapped-passing band while they slow down, and 87–94% of the lost energy still leaves above 1 MeV.

Script [`scripts/t327_polarised_alphas.py`](../scripts/t327_polarised_alphas.py), tests [`tests/test_t327_polarised_alphas.py`](../tests/test_t327_polarised_alphas.py), data [`t327_polarised_alphas.json`](t327_polarised_alphas.json) (its `report` holds one compact row per system, T_e, mask and case).

## Method

**Angular law.** This is the chair's statement of Kulsrud, Furth, Valeo and Goldhaber (1982). Astra reviewer A is checking it in `notes/t329_polarised_fuel.md`. It sits in one swappable function, `pitch_density`.
- D has vector polarisation P_V and tensor polarisation P_T; T has P_T3; all are along B.
- The birth pitch density, with ξ = cos θ relative to the local field at the birth point, is
  g(ξ) = {1 − P_V P_T3/2 + (3/2) P_V P_T3 (1 − ξ²) + (1/4) P_T (1 − 3ξ²)} / (2(1 + P_V P_T3/2)).
- The cases set a fraction f of both fuels fully polarised parallel, P_V = P_T = P_T3 = f, for f = 1, 0.8, 0.5 and 0.
- Full polarisation gives (3/4)(1 − ξ²), and the reactivity factor is 1.5.
- The anti-parallel control is P_T3 = −1 at f = 1. It gives (1 + 3ξ²)/4 and a reactivity of 0.5.
- Fraction of births beyond the leg loss-cone pitch |ξ| > 0.866:

  | Case | Exact | Sampled on the saved births |
  |---|---:|---:|
  | f = 0 | 13.40% | 13.4–13.5% |
  | f = 0.5 | 8.6% | |
  | f = 0.8 | 4.9% | |
  | f = 1 | 2.58% | 2.56–2.62% |
  | Anti-parallel | 24.2% | |

**Re-weighting.** The archived unit files hold group sums only, not per-birth values.
- The sealed units were therefore rerun unedited on their own streams through their own drivers (`t297_alpha_te`, `t307_alpha_band`, `t311_alpha_dwell`), saving each birth's starting pitch, energy, loss energy, loss side and FP64 heats.
- Each rerun's summary equals the archived unit bit for bit. That is the f = 0 regression: 28 units, 32–144 fields each.
- Each birth then carries the weight w = g(ξ0)/(1/2):
  - T-297: ξ0 is the birth velocity's pitch to the mirror axis.
  - T-307 / T-311: ξ0 is the pool pitch `xi` of `birth_core`, relative to the local field.
- Retention is 1 − Σ w E_lost / Σ w E_0 (T-297's f_g and T-307's mask_stats).
- SEs come from 8,192-birth groups. "Paired" means the group SE of the difference from f = 0, on the same births and kicks.
- Data coverage:
  - T-297: 4 batches at 1024 steps per τ★, 262,144 births per T_e.
  - T-311: batches 0–1, 131,072 births, as archived.
  - T-307: 4 batches, 262,144 births.

**Weights.** g is bounded (w ≤ 1.5 at f = 1, ≤ 2 for the anti-parallel control).
- ESS over all births is 0.83 N at f = 1.
- ESS over the lost births is 33,000–116,000.
- The largest single weight's share of the lost-birth weight is at most 6.3 × 10⁻⁵.
- No number is flagged (ESS under 1,000 or a top share above 1%).
- No sampled GPU fallback was needed.

**Where the figure-eight births are.** The saved births lie mostly in the legs, with the rest in the ramps, S-bends and arc:

| Region | Share of births |
|---|---:|
| Flat 5 T legs | 79.7% |
| Ramps | 7.6% (3.8% up, 3.8% down) |
| S-bends | 5.2% |
| Arc | 7.4% |
| Isolated-pocket births | 0.92% |

The pitch in g is taken against the local field wherever the birth sits. **Polarisation is assumed to follow the field adiabatically everywhere. Spin survival, including through the ramps and bends, is not tested here.**

## Results

**Open mirror (T-297), retention by central field, T_e and f.** The f = 0 column at 1024 steps is T-297's archive (its ladder picks gave 84.9 / 85.7 / 86.7 / 87.9% at 3 T). Group SE ≤ 0.11 points; paired SE ≤ 0.05.

| Field | T_e (keV) | f = 0 | f = 0.5 | f = 0.8 | f = 1 | Anti-parallel |
|---|---:|---:|---:|---:|---:|---:|
| 3 T | 30 | 84.87 | 89.31 | 92.73 | **94.85** | 74.90 |
| 3 T | 25 | 85.74 | 90.07 | 93.42 | **95.49** | 76.00 |
| 3 T | 20 | 86.74 | 90.94 | 94.19 | **96.19** | 77.30 |
| 3 T | 15 | 87.92 | 91.94 | 95.04 | **96.96** | 78.88 |
| 4 T | 30 / 25 / 20 / 15 | 81.65 / 82.61 / 83.72 / 85.04 | 86.78 / 87.65 / 88.65 / 89.80 | 90.74 / 91.54 / 92.45 / 93.48 | 93.19 / 93.95 / 94.80 / 95.76 | 70.13 / 71.29 / 72.66 / 74.34 |
| 5 T | 30 / 25 / 20 / 15 | 78.53 / 79.57 / 80.77 / 82.22 | 84.24 / 85.21 / 86.32 / 87.62 | 88.65 / 89.57 / 90.60 / 91.80 | 91.37 / 92.26 / 93.25 / 94.39 | 65.71 / 66.89 / 68.31 / 70.06 |

At 3 T and 25 keV the loss, in points of birth energy, splits as follows. Polarisation removes most of the prompt cone loss and half the late loss, and the late escapes leave colder:

| Case | Prompt cone | Late escape | Mean late-exit energy |
|---|---:|---:|---:|
| f = 0 | 6.24 | 8.02 | 1,437 keV |
| f = 1 | 0.57 | 3.94 | 1,076 keV |

The heat split shifts as follows, in % of birth energy:

| Case | Electrons | D | T |
|---|---:|---:|---:|
| f = 0 | 57.7 | 16.1 | 11.0 |
| f = 1 | 63.7 | 18.2 | 12.5 |

**Figure-eight connector, retention (%) by law, T_e and f.** The f = 0 values are the archives: T-311 75.35 / 76.38 / 77.14 at 30 keV and 77.48 / 78.57 / 79.32 at 24 keV; T-307 k1 76.82 / 79.01. Group SE 0.05–0.08; paired SE 0.03–0.04.

| Law | T_e (keV) | f = 0 | f = 0.5 | f = 0.8 | f = 1 | f = 1 − f = 0 | Anti-parallel |
|---|---:|---:|---:|---:|---:|---:|---:|
| T-311 cumulative | 30 | 75.35 | 77.72 | 79.55 | **80.68** | +5.33 | 70.03 |
| T-311 random-sign | 30 | 76.38 | 78.70 | 80.50 | **81.61** | +5.23 | 71.16 |
| T-311 reset | 30 | 77.14 | 79.41 | 81.17 | **82.25** | +5.11 | 72.04 |
| T-311 cumulative | 24 | 77.48 | 79.59 | 81.23 | **82.24** | +4.76 | 72.74 |
| T-311 random-sign | 24 | 78.57 | 80.62 | 82.20 | **83.18** | +4.61 | 73.99 |
| T-311 reset | 24 | 79.32 | 81.29 | 82.82 | **83.76** | +4.44 | 74.89 |
| T-307 single rate, desk's starting rate (k1) | 30 | 76.82 | 79.03 | 80.74 | **81.79** | +4.97 | 71.85 |
| T-307 single rate, desk's starting rate (k1) | 24 | 79.01 | 80.94 | 82.43 | **83.35** | +4.34 | 74.67 |

T-307's calibrated single rate (75.7 / 77.9%) lives in a separate calibration run that was not rerun. Every law here moves by 4.3–5.3 points, so it would land near 80.5 / 82.3%; that value is inferred, not measured.

**Figure-eight loss split at 30 keV.** Values are points of birth energy at f = 1, with f = 0 in brackets.

| Law | Passing side | Trapped side | Born in band | Pocket births | Alphas lost | Mean energy at later loss | Lost energy above 1 MeV |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cumulative | 9.85 (12.90) | 6.28 (9.23) | 1.81 (1.59) | 1.38 (0.92) | 40.1% (50.5%) | 1,630 (1,683) keV | 87.6% (88.4%) |
| Reset | 9.08 (12.04) | 5.47 (8.31) | 1.81 (1.59) | 1.38 (0.92) | 27.9% (37.4%) | 2,177 (2,115) keV | 94.3% (94.2%) |

The heat split under the reset law at 30 keV, in % of birth energy:

| Case | Electrons | D | T |
|---|---:|---:|---:|
| f = 0 | 49.4 | 16.0 | 10.9 |
| f = 1 | 51.7 | 17.6 | 12.0 |

## Reading

- **Open mirror.** Polarisation removes almost all of the prompt cone loss and halves the late loss, a 9–10 point gain at every T_e.
  - 3 T reaches 95–97%.
  - Even the 5 T mask clears 91%.
- **Figure-eight.** The births avoid the field direction, but the loss there is dominated by pitch scattering into the trapped-passing band during slowing-down.
  - Both the passing-side and trapped-side inflows fall by only about 3 points.
  - Births at small |ξ| are trapped in the legs and still reach the band as they slow down. Their energy at loss and the share of lost energy above 1 MeV barely move.
  - Pocket births rise from 0.92 to 1.38 points, because the pockets are made of deeply trapped births.
- **Against D47.** At full polarisation every figure-eight law clears the 80% cut, by 0.7–3.8 points. None reaches the 85% reopening mark: the best is 83.76%, reset at 24 keV. At f = 0.8 the cumulative law at 30 keV stays under 80%.
- **The anti-parallel control** moves every number the other way by about as much, which is the sign check.

## Forecast (chair, D45)

| Item | Forecast | Result | Score |
|---|---|---|---|
| Births beyond the leg loss cone (\|ξ\| > 0.866) at full parallel polarisation | 13.4% → 2.6% | 13.40% → 2.58% (sampled 2.56–2.62%) | HIT |
| Open-mirror 3 T retention at f = 1 | 85–88% → 93–96% | 94.85 / 95.49 / 96.19 / 96.96% | HIT at 30, 25 and 20 keV; MISS by 0.96 at 15 keV |
| Figure-eight gain at 30 keV | +7 to +10 points | +5.1 to +5.3 | MISS |
| Figure-eight level at 30 keV | 83–87% | 80.7–82.3% | MISS |
| Above the 80% cut | yes | yes | HIT |
| Reset law at or above 85% | yes | 82.25% | MISS |

The breaking condition is met: pitch scattering during slowing-down refills the band faster than the births avoid it. Losses above 1 MeV still carry 88–94% of the lost energy, unchanged by polarisation.

## Limits

- Everything T-297 and T-311 assume is inherited:
  - the bounce-pooled jump process;
  - no radial field;
  - no passing-orbit loss;
  - the T-311 dwell thresholds.
- The angular law is the chair's from memory, pending Astra reviewer A's check. It is one function, so the rerun costs nothing.
- Spin survival is not tested. The result is an upper bound for a given f.
- The figure-eight gain is the same size under every dwell law, so the dwell-law uncertainty does not change the verdict.
- Active GPU time: 10.23 min (28 units) against a 30 min cap. All reruns matched their archives bit for bit.
