# T-291 · Alpha energy kept in the central cell at lower central field

**VERIFIED for the stated model (T-276's: fixed Maxwellian background, axial loss only, dilute alphas) · Lowering the central field from 5 T to 4 T and 3 T, with the choke fixed at 25 T and the plug at 180 kV, raises the gross retained alpha energy from 78.6% to 81.8% and 85.0%.** The gains are +3.1 and +6.4 points, about 19 and 38 MW at 600 MW of alpha power. The share of alphas that slow all the way to 45 keV rises from 0.643 to 0.684 and 0.727.

About two thirds of the gain is the smaller prompt cone: 10.56%, 8.35% and 6.19% of births leave at birth, set by the throat alone. The rest comes from fewer later escapes.

The field at the potential peak hardly matters. Moving it from 4.15 T down to the 1.5 T barrier field changes f_g by 0.1 point and P_H by 1 point.

The hard-edge orbit screen (a = 1.644 m) takes away more as the field falls: 4.4 points at 5 T, 5.7 at 4 T and 7.7 at 3 T. On that screen the net gain from 5 T to 3 T is +3.1 points, not +6.4. The gain from 5 T to 4 T is +1.9 points.

## What changed and what did not

- **Masks only.** I read [`scripts/t276_alpha.py`](../scripts/t276_alpha.py) to check this. The collision table, the coefficients, the clock τ★ and the thermal handoff depend only on n₀, T, the masses and the Coulomb logarithms (all 20). They use a homogeneous, fixed bath. No magnetic field appears anywhere in the kernel. The field enters in only two places:
  - the mask ratios, R_T = 25/B₀ and R_p = 4.15/B₀ (χ = 12 for a 180 kV plug at 30 keV, Z = 2);
  - the hard-edge orbit screen `edge_weight`, where ρ ∝ 1/B at a fixed a = 1.644 m.
- The lifetime of the potential, the plug field and the transit are outside the model, as in T-276. Any field dependence of the Coulomb logarithm is ignored.
- **Code reused.** The T-276 kernel, births (mono 3.52 MeV, isotropic), tallies and the scorer's estimators and §7 decision rule were imported unchanged into [`scripts/t291_alpha_masks.py`](../scripts/t291_alpha_masks.py). The sampling is the same as T-276: 4 × 65,536 births, 32 matched groups of 8,192, and a paired 256/512/1024 ladder on one 1024 grid.
- **Masks on shared paths.** All use the separated surface: lost when U_z² − (R_T − 1)k ≥ 0 and U_z² − (R_p − 1)k ≥ 12.
  - B₀ = 5 T: (5, 0.83), the regression mask, which is T-276's x6_Rp0.83.
  - B₀ = 4 T: (6.25, 1.0375).
  - B₀ = 3 T: (8.33, 1.383).
  - Brackets, with the peak at the 1.5 T barrier field: (6.25, 0.375) and (8.33, 0.5).
  - I used the exact field ratios (4.15/4 and 4.15/3) rather than the rounded 1.04 and 1.38. This makes no visible difference, because the throat sets the prompt cone and R_p barely moves anything.
- **Streams.**
  - Gate units reuse T-276's open streams, 2,760,000 + batch.
  - Production uses a new family, 2,910,000 + batch, with the same Philox layout (particle, fine index, stream, 1024) and host directions `default_rng([stream, 0])`. Nothing else uses that range: T-276 2.760–2.764 M, T-279 2.790–2.803 M, T-286 2.860–2.874 M, T-287 2.870–2.887 M.
  - The gate sample is therefore a full second, independent replicate of every mask.

## Results (production sample, 1024 steps per τ★; the §7 rule picked the finest level everywhere)

| B₀ | (R_T, R_p) | f_g | f_heat | P_H | f_g − f_g(5 T) | P_H − P_H(5 T) |
|---|---|---:|---:|---:|---:|---:|
| 5 T | (5, 0.83) | 0.7863 ± 0.0020 | 0.7781 ± 0.0019 | 0.6427 ± 0.0036 | — | — |
| 4 T | (6.25, 1.0375) | 0.8177 ± 0.0018 | 0.8090 ± 0.0018 | 0.6836 ± 0.0032 | +0.0314 ± 0.0007 | +0.0410 ± 0.0017 |
| 3 T | (8.33, 1.383) | 0.8498 ± 0.0017 | 0.8405 ± 0.0016 | 0.7275 ± 0.0028 | +0.0635 ± 0.0009 | +0.0848 ± 0.0021 |
| 4 T, peak at 1.5 T | (6.25, 0.375) | 0.8167 ± 0.0019 | 0.8081 ± 0.0018 | 0.6740 ± 0.0035 | +0.0304 ± 0.0007 | +0.0313 ± 0.0013 |
| 3 T, peak at 1.5 T | (8.33, 0.5) | 0.8490 ± 0.0017 | 0.8398 ± 0.0017 | 0.7191 ± 0.0033 | +0.0626 ± 0.0009 | +0.0765 ± 0.0018 |

The ± is the §7 allowance: 2.04 SE plus the resolution term. On a difference it is the allowance of the paired difference. The step-size trend is 0.06 points from 256 to 1024 for every mask (f_g 0.7869 → 0.7866 → 0.7863 at 5 T). The f_heat differences from 5 T are +0.0309 ± 0.0007 and +0.0624 ± 0.0009. The independent gate sample gives f_g 0.7873, 0.8183 and 0.8500, so the gains are +3.10 and +6.27 points.

Where the energy goes, as fractions of birth energy:

| | 5 T | 4 T | 3 T |
|---|---:|---:|---:|
| Prompt loss at birth | 10.56% | 8.30% | 6.19% |
| Later fast exits | 10.81% (25.2% of alphas, mean 1511 keV) | 9.93% (23.3%, 1497 keV) | 8.83% (21.1%, 1475 keV) |
| Heat to e / D / T, of birth | 49.8 / 16.7 / 11.4% | 51.5 / 17.5 / 11.9% | 53.3 / 18.3 / 12.5% |
| Shares of the net heat, e / D / T | 64.0 / 21.4 / 14.6% | 63.7 / 21.6 / 14.7% | 63.4 / 21.7 / 14.8% |
| Mean stop time | 1.773 s | 1.848 s | 1.925 s |
| Median / 95th percentile stop time | 2.07 / 2.75 s | 2.11 / 2.77 s | 2.14 / 2.78 s |
| Fast-alpha pressure over thermal, a⟨∫E dt⟩/3T | 0.274 | 0.284 | 0.294 |
| n_fast / n | 0.0148 | 0.0154 | 0.0161 |

The device rate integrals agree with the endpoint heat estimator to within 1.2×10⁻⁴ of birth energy on every mask. The pressure ratio uses T-276's a = 0.008351 births per fuel ion per second.

## Hard-edge orbit screen (T-276 §8.2: a = 1.644 m, uniform guiding centres, birth orbit, retained energy weighted by the squared radial fraction)

| Mask | Field | Births excluded | Birth energy excluded | Points of f_g lost | Screened f_g | Screened gain over 5 T screened |
|---|---|---:|---:|---:|---:|---:|
| (5, 0.83) | 5 T | 5.09% | 30.6 MW | 4.44 | 0.7420 | — |
| (6.25, 1.0375) | 4 T | 6.34% | 38.1 MW | 5.68 | 0.7609 | +1.90 points |
| (8.33, 1.383) | 3 T | 8.41% | 50.4 MW | 7.72 | 0.7727 | +3.07 points |

At 3 T the screen cancels 52% of the 6.35-point axial gain. At 4 T it cancels 40% of the 3.14-point gain. This is a hard-edge sensitivity with no radial transport and a fixed plasma radius. It is not an orbit-loss calculation. If the plasma radius grows as the field falls, the screen shrinks.

**Pressure at lower field (hand arithmetic, not run).** The T-276 review gives a thermal β_pl of 4.83% at 5 T. Scaling it by (5/B₀)² at fixed pressure and adding the measured fast ratio gives about 6.2% (5 T), 9.7% (4 T) and 17.4% (3 T).

## Checks

- **Sealing.** The T-276 code hashes equal those in `findings/t276_alpha.json`. The T-276 preflight gates (RNG, coefficients, Stix, closed Maxwellian, kicks, no-escape slowing) passed for the present kernel's compute identity.
- **Mask gate.** 32 deterministic cases: host FP64, device FP32 and the stated inequality agree on all of them. A random fixture of 400,000 velocities shows 0 host–device mismatches off rounding ties and 0 nesting violations.
- **Regression, bit for bit.** On T-276's own streams, the (5, 0.83) mask equals T-276's x6_Rp0.83 records in all 12 units. All 32 grouped sum fields, the stop-time histogram and the extrema match. Its scored values are identical: f_g 0.787324, f_heat 0.779107, P_H 0.642765. The production sample (new streams) gives 0.7863 and 0.6427, within 1.1 and 0.1 independent SE of T-276.
- **Prompt loss against the throat cone 1 − √(1 − 1/R_T)** (10.557%, 8.348%, 6.192%). The production sample is within 0.91σ for every mask. The gate sample is 1.46–1.85σ low on every mask. That is the same shared fluctuation of the T-276 birth directions the review noted.
- **Unit checks.** Counts close, nothing unresolved, no nesting violations, the smallest plug residual at an escape is +2.9×10⁻⁶, heat closure holds to 1×10⁻¹⁴, and the maximum speed is u = 11.4 against the table edge at 20.
- **Tests.** [`tests/test_t291_alpha_masks.py`](../tests/test_t291_alpha_masks.py) was run through the launcher (6 passed). It covers the masks and nesting, prompt equal to the throat cone, streams, sealing and the mask gate. It also checks path sharing: the regression mask's records are identical whether it runs with T-276's six masks or this list of five.

## Forecasts (Fable before launch)

| Item | Forecast | Measured | |
|---|---|---:|---|
| f_g at 5 T (regression) | 78.7% | 78.63% (gate 78.73%) | HIT |
| f_g at 6.25 | 81.0 ± 1.0% | 81.77% | HIT |
| f_g at 8.33 | 83.5 ± 1.2% | 84.98% | MISS (0.28 points above) |
| P_H at 5 T | 0.64 | 0.643 | HIT |
| P_H at 6.25 | 0.70 ± 0.03 | 0.684 | HIT |
| P_H at 8.33 | 0.76 ± 0.03 | 0.727 | MISS (0.003 below) |
| Edge screen at 5 T | 4 to 5 points | 4.44 | HIT |
| Edge screen at 3 T | 7 to 9 points | 7.72 | HIT |
| Screen cancels most of the 3 T gain | more than half | 52% (+3.07 of +6.35 left) | HIT (narrow) |

## Not checked

- Radial transport, actual orbit loss and finite transit time.
- A depleted or non-Maxwellian background, and alpha–alpha collisions.
- The fast-pressure feedback at the much higher β of low field.
- A plasma radius that changes with B₀.
- No 3.50 MeV or thermal-source controls were run here. T-276 found both changes negligible for the normalised fraction.

## Cost and records

The GPU ran for 23.2 s in all (gate replicate 12.5 s, production 10.7 s), 26 s wall, through the launcher at idle priority. The launcher pre-empted the T-287 run for that time. Data: [`t291_alpha_masks.json`](t291_alpha_masks.json) (SHA-256 `13905459…6489ee84`). The units and the mask gate are in `logs/t291/`. JSON, units and gate are archived with SHA-256 readback.
