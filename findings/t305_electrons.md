# T-305 · Kinetic electron end-loss factor at x = 8 to 10, and on the three-face end cell

**Status: PRELIMINARY** (test electrons in a fixed Maxwellian bath, non-relativistic, the T-287 operator and estimator; F is the kinetic lifetime over Pastukhov's).

## What we learnt, in plain words

- **The kinetic factor keeps falling slowly past x = 7, about 7% per unit of barrier.** A smooth fit of ln F against x over x = 6–10 (the T-287 points plus the new ones) gives these values:

  | Mask | x = 8 | x = 9 | x = 10 | Fall per unit x |
  |---|---:|---:|---:|---:|
  | Dip face, R_p 0.3 | 0.206 | 0.193 | 0.180 | 6.7% |
  | Wall face, R_p 0.05 | 0.156 | 0.142 | 0.130 | 9.1% |
  | Coincident mirror | 0.694 | 0.664 | 0.636 | 4.4% |

  The fitted F at x = 8 is good to about 2% for the R_p masks and 6% for the coincident one. T-296's log-linear extrapolation past x = 7 was therefore in the right place.
- **The exit-energy excess stays flat.** It is about 0.5 T_e (R_p 0.3), 0.28 T_e (R_p 0.05) and 0.85 T_e (coincident) at every x from 5 to 10.
- **The three-face end cell confines electrons longer than the two-face wall mask, not shorter.** The outer-mirror face can only remove escape routes. On common paths every three-face exit comes at or after the two-face exit, so F rises.
  - At the 3 T ratios F is 1.26 / 1.35 / 1.56 times the two-face value at x = 7 / 8 / 9 for δ = 1.0 (30 keV). For δ = 1.25 (24 keV) it is 1.17 / 1.28 / 1.41.
  - The 5 T ratios are similar, 1.26–1.46.
  - Each exiting electron also carries 0.10–0.22 T_e more energy.
  - For the budget: at a fixed barrier, the three-face cell has an electron loss rate 64–85% of the two-face rate, with 1–3% more energy per escaping electron.
- **The individual points are noisier than their quoted errors.**
  - The same 5 T two-face mask, run on independent streams, disagrees with T-287 and part A by z = −2.5, +1.7 and −0.3.
  - Part A's points scatter about the smooth fit with χ²/dof 1.8 (R_p 0.3) and 2.7 (coincident).
  - The batch-jackknife error of the extrapolated (√h + h) fit therefore looks low by about 1.3–1.7. Use the smooth fit, not single points.

**Decision it changes.** T-296's electron line can use F(x) from the smooth fit up to x = 10 with no extrapolation. Two choices change it:
- Moving to the resolved three-face cell lowers the electron loss at a fixed barrier by 15–36%, partly offset by a 1–3% larger energy per electron.
- The choice of face (dip R_p 0.3, wall R_p 0.05, coincident) still moves F by a factor of 1.3–4. That is a geometry question, not a statistics one.

## Forecast scoring (Fable, recorded before launch)

| Claim | Measured (point ± jackknife SE) | Smooth fit | Score (points) |
|---|---|---|---|
| R_p 0.3 F = 0.205 / 0.195 / 0.185 (± 0.015) | 0.207 ± 0.009 / 0.178 ± 0.008 / 0.190 ± 0.008 | 0.206 / 0.193 / 0.180 | HIT, MISS (by 0.002), HIT |
| Coincident 0.66 / 0.63 / 0.60 (± 0.05) | 0.768 ± 0.054 / 0.687 ± 0.055 / not run | 0.694 / 0.664 / 0.636 | MISS, MISS (by 0.007), not run |
| R_p 0.05 0.160 / 0.150 / 0.142 (± 0.015) | 0.142 ± 0.009 / 0.143 ± 0.009 / 0.132 ± 0.007 | 0.156 / 0.142 / 0.130 | MISS (by 0.003), HIT, HIT |
| Three-face 3 T F = 0.72–0.95 of two-face, lower for δ = 1.0 than 1.25 | 1.17–1.56, higher for δ = 1.0 | — | MISS at x = 7, 8, 9 (the direction cannot hold on common paths) |
| Exit excess within 0.05 of the two-face value | +0.10 to +0.17 at 3 T | — | MISS |

On the smooth fit, every one of the eight run A values is within its tolerance; the coincident x = 10 forecast was not run.

## Part A · F and exit excess against x (R_T = 5; x = 5–7 from T-287)

| Mask | x | F | ± | Exit excess (T_e) | ± | Source |
|---|---:|---:|---:|---:|---:|---|
| Coincident | 5 / 6 / 7 | .798 / .778 / .694 | .022 / .022 / .020 | .832 / .857 / .824 | .02 | T-287 |
| Coincident | 8 | .768 | .054 | .953 | .070 | T-305 |
| Coincident | 9 | .687 | .055 | .860 | .071 | T-305 |
| R_p 0.3 | 5 / 6 / 7 | .267 / .237 / .220 | .009 / .005 / .005 | .461 / .475 / .486 | .01–.02 | T-287 |
| R_p 0.3 | 8 | .207 | .009 | .461 | .022 | T-305 |
| R_p 0.3 | 9 | .178 | .008 | .584 | .027 | T-305 |
| R_p 0.3 | 10 | .190 | .008 | .514 | .025 | T-305 |
| R_p 0.05 | 5 / 6 / 7 | .219 / .186 / .172 | .005 / .005 / .004 | .290 / .306 / .282 | .01 | T-287 |
| R_p 0.05 | 8 | .142 | .009 | .250 | .035 | T-305 |
| R_p 0.05 | 9 | .143 | .009 | .287 | .031 | T-305 |
| R_p 0.05 | 10 | .132 | .007 | .293 | .033 | T-305 |

**Sizing.** The 16–32 τ₀e window held, per step-size level:
- R_p 0.3 at x = 10: 3830–4060 escapes over 445 batches, 1.9×10⁴ in all;
- R_p 0.05: about 2070 per level;
- coincident at x = 9: about 1300 per level.

The prompt-loss fraction is within 2.2σ of the analytic cone everywhere. Exits are conserved in every unit.

## Part B · Three-face envelope y ≥ max{x + r_W k, (x − δ) + r_O k, R_T k}

F is normalised to Pastukhov at the mask's own R_T. The ratio uses common paths, with the jackknife over the pair.

| Ratios | x | F two-face | F, δ = 1.0 | F, δ = 1.25 | Ratio δ 1.0 | Ratio δ 1.25 | Exit, two-face | Exit gain δ 1.0 / 1.25 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 3 T (8.333, 2.667, .0833) | 7 | .205 | .257 | .240 | 1.26 ± .04 | 1.17 ± .02 | .354 | +.13 / +.10 |
| | 8 | .188 | .253 | .240 | 1.35 ± .06 | 1.28 ± .05 | .345 | +.17 / +.13 |
| | 9 | .182 | .284 | .256 | 1.56 ± .07 | 1.41 ± .06 | .318 | +.12 / +.13 |
| 5 T (5, 1.6, .05) | 7 | .155 | .210 | .196 | 1.35 ± .05 | 1.26 ± .06 | .333 | +.16 / +.12 |
| | 8 | .161 | .235 | .209 | 1.46 ± .06 | 1.29 ± .05 | .299 | +.22 / +.18 |
| | 9 | .138 | .212 | .193 | 1.53 ± .07 | 1.39 ± .06 | .295 | +.16 / +.15 |

The two-face column is lower at 3 T than the R_p masks at 5 T because the wall face there is r_W = 0.0833 and Pastukhov is evaluated at R_T = 8.333. The rise of the ratio with x is the outer face taking a larger share of the escape set as the barrier deepens.

## Gates and checks

- **A regression.** T-287's R_p 0.3, x = 7 units on T-287's own streams (batches 0–1, all five rates) are identical bit for bit.
- **B bit identity.** δ = 10⁶ and r_O = r_W both reproduce T-287's two-face sampler hits and exit energies bit for bit (3678 exits at x = 4, 8 τ₀e). This kernel's two-face slot is the same.
- **B prompt cone.**
  - 2²² host samples against the analytic three-face cone: |z| ≤ 0.75 at every ratio set, x and δ.
  - The analytic cone at δ = 10⁶ equals T-277's two-face removed fraction to 1e-16.
- **B ordering.** hit(two) ≤ hit(δ 1.25) ≤ hit(δ 1.0) on every path.
- **Consistency of the 5 T two-face mask.** B against T-287 / A gives z = −2.5 / +1.7 / −0.3 at x = 7 / 8 / 9 (see above). The per-level lifetimes at x = 7 agree within noise (1834–1986 against 1863–1931 τ₀e); the gap comes from the extrapolation.

## GPU and cap

| Item | Time |
|---|---:|
| Part A units | 41.6 min (wall 42.8 min) |
| Part B units | 7.8 min |
| Gates | 8 s |
| **Total** | **49.5 min** against the 45 min cap |

- **Why it overran.** The A timing unit measured 1.58 s per batch on an idle GPU. Production ran at 2.2 s per batch: GPU utilisation was about 28% because of per-unit overhead.
- **What was dropped.** Coincident x = 10 (541 batches) was dropped under the chair's rule before launch. R_p 0.05 at x = 10 was kept on the timing estimate. Dropping it mid-run would have sent A behind two queued jobs (T-304, T-302 resume).

## Interpretations

1. **Escape count.** "2×10⁴ escapes at x = 10" is read as the total over the five step-size levels (4000 per level).
2. **Three-face F.** The three-face F uses Pastukhov at the mask's R_T, the same normalisation as its two-face partner. The ratio is independent of the normalisation.
3. **What the two-face mask means.** The two-face mask of B is (R_T, r_W), the wall face, as in the brief. At 5 T this is T-287's R_p 0.05 mask.
4. **Smooth fit.** ln F = a + b(x − 8) is weighted by the jackknife SE, uses x ≥ 6, and has its SE inflated by √(χ²/dof) when that exceeds 1. It is a reading aid for T-296, not a new estimator.

## Reproduce

| Part | Script | Cache |
|---|---|---|
| A | `scripts/t305_electrons.py` (gates, run), streams 3,050,000 + 1000 family + batch | `logs/t305` |
| B | `scripts/t305_threeface.py` (gates, run), streams 3,060,000 + 1000 family + batch, gates 3,069,000+ | `logs/t305b` |
| Score | `scripts/t305_score.py` → [`t305_electrons.json`](t305_electrons.json) (`table` and `smooth_fit` for T-296's reader) | — |

[line withheld: private operations]
