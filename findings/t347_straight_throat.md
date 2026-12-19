# T-347 · Straight-throat figure-eight: 3 T legs, 25 T straight plateaus, connectors at 7.5–15 T

**In plain words.** UNRESOLVED. T-383 found that the fixed 9.39% capture chance per upward crossing at 15 T drives losses up with pitch resolution and misses the direct traces. T-385’s rate fit failed the held-out timing test. The original mesh settles neither side of 85%. Moving the alphas' turning point onto a straight 25 T plateau removes the old band problem, but the connector between the two plateaus becomes a magnetic well, and alphas trapped in that well drift out of the curved bend in about 0.1 ms. The trap has two loss routes:

- **Births in the well.** Births in the connector with 1/25 T < λ-equivalent < 1/B_c are trapped: 19.3% of alpha births at 7.5 T, 14.3% at 10 T and 8.3% at 15 T. Followed orbits confirm they are lost (99–100% within 0.1–0.2 ms at 3.5 MeV).
- **Scattering into the well.** On the original pitch mesh, upward crossings into the connector well trigger a new capture draw. This costs 13.1, 13.3 and 13.1 points at 30 keV, almost independent of B_c. A lower split probability per crossing (21% → 16% → 9%) is offset by more crossings before the alpha slows.

Retained alpha birth energy on the original pitch mesh at T_e 30 keV (95% interval ±0.2–0.25):

| B_c | Retained | Lost above 1 MeV | In-well births | Scattered into well |
|---|---|---|---|---|
| 7.5 T | 67.65% | 30.1 pts | 19.3 | 13.1 |
| 10 T | 72.36% | 25.1 pts | 14.3 | 13.3 |
| 15 T | 78.70% | 18.6 pts | 8.3 | 13.1 |

On the same original mesh at 24 keV: 68.86, 73.66 and 80.03%, with 28.8, 23.8 and 17.2 points lost above 1 MeV.

On that mesh every B_c misses the mark: it is below 85% and also below the open mirror's 84.9–87.9%. The best, 15 T (the highest tried), beats the T-292 figure-eight under T-311's reset law by 1.6 points (77.14 → 78.70 at 30 keV). All the lost energy leaves in the bend. Followed orbits found no loss on the plateau flank or in the legs, and no loss of passing or leg-trapped alphas that had not first turned in the well.

**How the old pipeline treats the bend (asked for in two lines).** T-307 and T-311 carry the bend as λ-cell flags and clocks, not orbits:
- births with no leg access die at t = 0;
- the band C = [.2435, .2565) round 1/b_max = 0.25 carries an orbit-calibrated rate (T-307) or a dwell clock whose thresholds were measured on T-292 orbits (T-311);
- passing alphas are assumed confined.

In the straight throat the boundary 1/b_pk = 0.2 sits on a straight plateau, so C and its clocks no longer mean anything. A new connector well appears instead. So the tables were rebuilt for the new profile, the band clocks were dropped, and a split for passing alphas crossing into the well was added. The bend crossing was traced with T-293 followed orbits in five classes at 3.5 and 1.0 MeV. The orbits confirmed the prompt loss of the well and found no other loss channel, so the orbit hazards came out zero.

**Thermal pilot (15 T, D and T Maxwellian at 30 keV, D37 plasma, 20 ms).**
- **Zero field:** fuel is not held. Spread is 4.1 ± 0.7 (D) and 4.6 ± 0.9 m²/s (T) by 20 ms; 10–20 ms increments are 2.0 ± 0.7 and 1.3 ± 0.4. About 10% of the ions cross the plasma edge and 8% reach the wall: thermal ions are trapped in the connector well too.
- **+120 kV/m linear rotation:** 0.024 ± 0.003 (D) and 0.023 ± 0.007 m²/s (T) at 20 ms, with 10–20 ms increments of 0.039 ± 0.006 and 0.030 ± 0.009. These are under the 0.05 line, close to T-344's 0.022–0.028 in the T-292 tube, and no ion reaches the wall.

So rotation still holds thermal fuel in the straight throat. Alpha retention remains unresolved. The main figure-eight laws in T-307 and T-311 keep one calibrated threshold per particle and avoid repeated face draws. D47 stands.

**What this does not show.**
- **Alphas, no radial field.** The alpha runs carry no radial electric field, as in T-307 and T-311. Rotation is in the thermal pilot only.
- **No time spent in the well.** Connector-trapped births and well captures die at once. The orbits support this (median loss 0.07–0.14 ms at 3.5 MeV against slowing times of 0.1–1 s), but alphas that scatter back out of the well before reaching the wall are not credited.
- **Bounce-pooled pitch.** The pitch process is T-307's bounce-pooled jump chain. The split probability is the well's share of the conductance at the face, not a resolved bounce.
- **One ramp layout.** The layout is 8 m up-ramp, 2 m plateau, 6 m down-ramp. A longer plateau or a different connector length was not tried, and the well's share of phase space is set by connector length × trapped fraction.
- **One batch per row** (65,536 births, paired with T-311 batch 0).

## 1. Profile and method

- **Profile.** The T-292 centreline and Bishop frame are unchanged; only b(s) = |B|/5 T on the axis changes. On each of the four straight ends:
  - an 8 m up-ramp from 3 T (T-292's ramp form b = b_lo exp(A F(u)), F′ = (8/3) sin⁴ πu, A = ln of the ratio);
  - a 2 m plateau at 25 T;
  - a 6 m down-ramp to B_c, ending exactly where the S support (and curvature) begins.

  The S–arc–S connector is uniform B_c and fully curved. The legs (168 m in all) are uniform 3 T. The flux tube is T-292's (a = 0.504 in the flux coordinate X, so physical radius 0.65 m in the legs and 0.23 m on the plateaus). The wall is T-293's 1 m tube.
- **Tables.** T-307's quadrature is copied with the leg field as a parameter (`quadrature_p`).
  - The cell face sits at λ_f = 1/H_max: 0.199992, 0.199994 and 0.199997 at 7.5, 10 and 15 T. Off-axis, the ramp tops reach β 5.0002, 5.0001 and 5.0001.
  - Cells are .0025 wide within .03 of the face and .01 elsewhere, up to λ = 1/0.6.
  - Pocket (connector-well) fraction of n²-weighted births: 19.24, 14.21 and 8.29%.
  - p_split = K_well/K at the face: 0.2136, 0.1591 and 0.0939. It is flat across the four shells.
  - The level-2 quadrature moves the pocket fraction by < 1e-6 points and p_split by < 1e-4.
- **Births** (T-307 batch-0 streams, so every row is paired with T-311 batch 0): 19.27, 14.32 and 8.25% connector-trapped. 91–92% of them are born in the curved bend and 8% on the down-ramps.
- **Pitch and slowing.** T-307's band_step is copied as `throat_step`. A jump from the cell below the face to the cell above kills the path with probability p_split, using Philox u2 of the same jump draw. A summed-hazard mask carries the orbit-measured hazards; these were all zero, so `orbits` equals `bend`. The speed update and heat accounting are T-297's, run at 1024 steps per τ*.
- **Followed orbits.** T-293 tracer, imported:
  - α at 3.5 MeV (1.0 ms horizon) and 1.0 MeV (3.5 ms), step 0.10 m, pitch scattering at fixed energy as in T-307 stage 2;
  - 1,152 starts × 2 signs per energy and B_c, in five classes: 256 connector-trapped births, 256 passing births, 256 supply-weighted starts just below λ_f and 256 just above it, and 128 leg-trapped births;
  - a loss counts toward a hazard only if the path never turned between the plateaus.

## 2. Gates

1. **T-311 reproduced.** T-311 unit prod/30/1024/0 was rerun through `t311.run_dwell` on this script's old-profile tables and births: every field equals the archive. Combined with archived batch 1, the T-311 30 keV retentions are reproduced exactly: (i) 75.3513, (ii) 76.3787, (iii) 77.1404, reset-redraw 76.9449, pockets 99.0761.
2. **Builder returns the old case.** With T-292's parameters the builder returns:
   - g2.axis (400,038 points, all 13 channels, 0 mismatches);
   - T-293's fig8 table (val, der, reg, kind equal; connector lengths to 3e-14 m);
   - T-307's tables.json level 1 (M, K, pockets, weights, strata, all four shells);
   - T-307's batch-0 births (s, X, ξ, λ, β, H), all bit for bit.

   With the connectors raised to 25 T the well vanishes: pocket fraction 0.52%, from the curvature ripple of the curved 25 T connector, against T-307's 0.90%.
3. **Step and path halving.** At 15 T, 30 keV: rate 512 against 1024 moves retention by −0.001 points; half the paths by −0.003; the two halves differ by 0.006. All are well under 1 point.
4. **Energy ledger.** It closes in the mean in every row and mask: largest |z| 0.52.
- **Kernel copy.** With the split off, `throat_step` equals T-307's band_step bit for bit on 16,384 frozen paths and on 16,384 full paths (all five reference masks, including a black strip and two finite hazards). With p_split = 1 it equals a black cell above the face on all 2,151 paths born below it (status and step identical).

## 3. Followed orbits (3.5 MeV / 1.0 MeV)

| Class | 7.5 T | 10 T | 15 T |
|---|---|---|---|
| Connector-trapped births lost | 99.4 / 99.4% | 99.8 / 100% | 99.2 / 98.8% |
| Median loss time (3.5 MeV) | 0.065 ms | 0.087 ms | 0.139 ms |
| Passing births lost | 0.4 / 8.4% | 0.2 / 4.7% | 1.0 / 4.7% |
| Within .005 below face lost | 33 / 50% | 26 / 42% | 20 / 28% |
| Within .005 above face lost | 37 / 44% | 30 / 39% | 20 / 32% |
| Leg-trapped lost | 0 / 0.4% | 0.4 / 0.8% | 0 / 0.4% |

- **Where losses happen.** Every passing, face and leg-trapped loss turned between the plateaus first, i.e. it was captured by the well, which is the split channel. Every located loss leaves in the bend, apart from 2 of 511 on a 10 T down-ramp. Losses with no well turn: 8, 5 and 2 of 512 connector-trapped starts (lost before their first bounce), and none in any other class. So the orbit hazards are zero.
- **Passing excursion at 3.5 MeV,** as a fraction of the local tube radius (flux-coordinate Δr/a), for 7.5 / 10 / 15 T:
  - RMS change per connector transit: 0.21 / 0.18 / 0.15 (0.12 / 0.10 / 0.08 at 1.0 MeV);
  - 95th percentile of the per-path RMS: 0.26 / 0.23 / 0.20;
  - largest excursion over the run: median 0.20 / 0.17 / 0.13, 95th percentile 0.30 / 0.26 / 0.22.

  None of these reach the wall: of 1,024 passing paths per energy, the few lost had all been captured by the well first.
- **Energy drift** ≤ 1.1e-6; no bad metric on any path.

## 4. Alpha rows (mask `orbits` = `bend`; `pockets` = births only)

| Row | Retained (`pockets`) | Retained (`orbits`) | ±95% | Above 1 MeV | Bend birth | Bend scatter | Ledger z |
|---|---|---|---|---|---|---|---|
| 7.5 T, 30 keV | 80.73 | 67.65 | 0.20 | 30.06 | 19.27 | 13.08 | −0.01 |
| 10 T, 30 keV | 85.68 | 72.36 | 0.22 | 25.15 | 14.32 | 13.33 | 0.48 |
| 15 T, 30 keV | 91.75 | 78.70 | 0.22 | 18.56 | 8.25 | 13.05 | 0.48 |
| 7.5 T, 24 keV | 80.73 | 68.86 | 0.22 | 28.82 | 19.27 | 11.87 | −0.52 |
| 10 T, 24 keV | 85.68 | 73.66 | 0.22 | 23.81 | 14.32 | 12.02 | 0.30 |
| 15 T, 24 keV | 91.75 | 80.03 | 0.21 | 17.22 | 8.25 | 11.71 | 0.38 |

The plateau flank and the legs take 0 points in every row.

## 5. Thermal pilot (best B_c = 15 T)

T-344's fuel path (T-309 Maxwellian bins, T-323 merged tracer) runs on this table:
- 1,024 starts × 2 signs per species;
- D37 plasma (n 5e19 peak, 1 − x⁴);
- Philox case 89;
- 20 ms.

| Case | D at 20 ms | D at 10–20 ms | Energy-weighted 20 ms | Crossed a | At the wall |
|---|---|---|---|---|---|
| D, zero field | 4.13 ± 0.73 | 2.01 ± 0.66 | 5.40 | 9.6% | 7.7% |
| T, zero field | 4.57 ± 0.89 | 1.26 ± 0.45 | 5.75 | 9.8% | 8.5% |
| D, +120 kV/m | 0.024 ± 0.003 | 0.039 ± 0.006 | 0.040 | 2.6% | 0 |
| T, +120 kV/m | 0.023 ± 0.007 | 0.030 ± 0.009 | 0.040 | 1.7% | 0 |

(m²/s; ± is one SE.)

## 6. Verdict and forecast

**Verdict.** UNRESOLVED at both T_e (T-383, T-385). Original mesh only: best 78.70% retained at 30 keV, against the 85% fail line and the 88% pass mark, with 18.6 points lost above 1 MeV against ≤ 10. The straight throat removes the band but creates a connector well whose share of phase space grows as B_c falls. It holds 8–19% of births. On that mesh a further 12–13 points are lost to passing alphas scattered into the well during slowing-down, and this share does not fall with B_c.

**Forecast (chair, D45):**

| Call | Probability | Outcome | Score |
|---|---|---|---|
| Best B_c ≥ 88% / 80–88% / < 80% | 30 / 45 / 25% | < 80% (78.70) | MISS: 75% on ≥ 80 |
| ≤ 10 points above 1 MeV at the best B_c | 30% | No (18.6) | HIT |
| Best B_c is the lowest (7.5 T) | 55% | No: the highest (15 T) | MISS |
| Old band/dwell reduction unusable, followed orbits needed | 50% | Yes | HIT: band C has no meaning on the straight plateau; the orbits were needed to show the well's prompt loss and that no other channel exists |

## 7. Records

- Driver: `scripts/t347_straight_throat.py`; tests: `tests/test_t347_straight_throat.py` (16).
- Data: `findings/t347_straight_throat.json` (SHA-256 `3fd4cac9…`). Units, tracer arrays, prep pieces and births are in `logs/t347`.
- Streams: births, speed and jumps on T-307 batch 0 (3,070,000 / 3,071,000 / 3,072,000); tracers 3,470,000 + 10k + e; tracer starts [3,474,000, k]; pilot pools 3,474,900–3,474,922; gates 3,479,000+; pilot Philox case 89.
- Costs:
  - GPU 1,088 active seconds of the 1,800 cap (gates 154, tracers 338, chain rows 174, gate 3 23, pilot 399); nothing dropped.
  - CPU prep about 2 h wall: mostly level-2 sensitivity quadratures, excluding time suspended for other work.
