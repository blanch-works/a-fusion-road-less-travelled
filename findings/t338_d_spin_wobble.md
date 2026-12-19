# T-338 · The deuteron's near-gyro-resonant spin wobble: which fields keep D polarised?

**The rule: D keeps 99% of its projection while ρ/L stays below 0.029, and 90% while ρ/L stays below 0.095.**
- ρ is the gyroradius and L the scale over which the field direction turns across the field, for a simple shear.
- The worst orientation is a direction swing that turns with the gyration (curl or divergence pattern). There the limits are 0.014 and 0.050.
- In general form, the time-averaged loss of projection for a spin that starts along the local field is

  loss ≈ [a_co / (1 − 0.857)]² + [a_ctr / (1 + 0.857)]² + (Ω/ω_s)² δ_t² = 49 a_co² + 0.29 a_ctr² + 1.36 δ_t²

  where:
  - a_co and a_ctr are the parts of the field-direction swing over a gyro-orbit that turn with and against the gyration (both ρ/2L for a simple shear);
  - δ_t = v_∥ / (Ω R) is the transit term for a bend of radius R.
- Tritium is 1,900 times less sensitive (0.0065 (ρ/L)²) and loses under 0.06% even at ρ/L = 0.3.

**The hypothesis (R142) is confirmed to within a few per cent.**
- The deuteron's spin precesses at 0.857 of its gyro-frequency, at any field strength. A field-direction swing at the gyro-frequency therefore drives a near-resonant tilt.
- For a simple shear, the measured forced tilt is 3.48 ρ/L against 3.50 predicted. The mean loss is 12.30 (ρ/L)² against 12.30, and the peak tilt 7.52 ρ/L against 7.53. The beat is at 0.1431 Ω against 0.1430.
- The loss depends only on ρ/L. Runs at 1.5 T and 3 T are identical to every printed digit.
- It explains T-336's pre-crossing deuteron loss. In the 1.5 T guide-field Hill case, the 57,441 deuterons that had not crossed B_z = 0 lose 6.27% of their projection in 0.1 µs (reaction-weighted), against 6.57% from the rule with each ion's own ρ and field gradient (correlation 0.87). By decile the rule matches within 2% through the seventh decile, within 3–4% in the eighth and ninth, and over-predicts the top decile (the largest drives) by 11%. Tritium: 0.0122% measured, 0.0122% predicted.

**The loss is a bounded, reversible wobble in a static field, not a secular decay.**
- Over 200 gyro-periods the mean loss in the second half is 0.97–1.03 times the first half, and the peak tilt does not grow.
- Running the ion back returns the spin to its start within 4 × 10⁻¹² and the position within 1.3 × 10⁻¹¹ (relative).
- A permanent loss needs something that dephases the wobble: collisions (Kulsrud's gyro-collisional depolarisation, below) or abrupt changes such as B_z = 0 crossings.
- The convention here is a spin that starts along the local field, with the drive switched on at once. Its free part doubles the time-averaged deficit. An ion entering a sheared region slowly (over many beat periods, 7 gyro-periods each) should carry only the forced part, about half the deficit, and recover on leaving. That follows from the same algebra but was not run.

## Results

**Simple shear B₀(0, sin(x/L), cos(x/L)), deuteron, 3 T.**
- Constant magnitude; four gyrophases; 200 gyro-periods; 512 steps per period.
- Tilt is in units of δ = ρ/L. Co and ctr are the Fourier amplitudes of the tilt at the gyro-frequency, with and against the gyration.

| δ = ρ/L | mean loss | k = loss/δ² | mean tilt/δ | peak tilt/δ | co/δ | ctr/δ | beat/Ω |
|---|---|---|---|---|---|---|---|
| 0.003 | 1.11 × 10⁻⁴ | 12.34 | 4.48 | 7.53 | 3.497 | 0.269 | 0.1431 |
| 0.01 | 1.23 × 10⁻³ | 12.33 | 4.48 | 7.53 | 3.493 | 0.269 | 0.1431 |
| 0.03 | 1.10% | 12.24 | 4.47 | 7.50 | 3.458 | 0.266 | 0.1437 |
| 0.1 | 10.9% | 10.94 | 4.27 | 7.20 | – | – | 0.151 |
| 0.2 | 33.0% | 8.25 | 3.82 | 6.46 | – | – | 0.177 |
| 0.3 | 52.8% | 5.87 | 3.33 | 5.64 | – | – | 0.199 |

- **Prediction (small angle, gyrophase-averaged, free part included):** co 3.497, ctr 0.269, k 12.30, peak 7.53, beat 0.1430.
- **Where the small-angle law ends:** it breaks (k more than 10% off) at δ = 0.1. Above that the beat frequency rises and the loss saturates.
- **Why the large-δ Fourier columns are blank:** at δ ≥ 0.1 the line frequencies shift, so fixed-frequency Fourier amplitudes stop measuring the forced part.

**The contrast cases at 3 T, small-δ fits (δ ≤ 0.03):**

| Case | Species | Measured k | Predicted k | Measured forced tilt/δ | Predicted |
|---|---|---|---|---|---|
| Simple shear | D | 12.30 | 12.30 | 3.48 (co) | 3.50 |
| Simple shear | T | 0.00652 | 0.00653 | 0.0631 (co), 0.0503 (ctr) | 0.0631, 0.0504 |
| Co-rotating swing (curl, B₀(−y/L, x/L, 1)) | D | 48.2 (49.1 at δ = 0.003) | 48.9 | 6.99 at δ = 0.003 | 6.99 |
| Counter-rotating swing (strain, B₀(x/L, −y/L, 1)) | D | 0.290 | 0.290 | 0.538 (ctr) | 0.538 |
| Co-rotating swing | T | 0.0159 | 0.0159 | 0.126 | 0.126 |
| Bend, B₀R₀/r φ̂, δ = v_∥/(ΩR₀) | D | 1.358 | 1.361 | 1.166 (steady) | 1.167 |
| Bend | T | 0.01255 | 0.01257 | 0.112 (steady) | 0.112 |

- **Handedness:** it decides everything for D. The same field-gradient size costs 170 times more when the swing turns with the gyration than against it.
- **Bend:** the field direction turns at the transit rate, so the drive is off resonance. D loses 9 times less than in a simple shear of the same nominal δ, with 3 times less tilt.
- **Loss thresholds for D, interpolated from the measured curves:**

| Case | 1% loss at δ | 10% loss at δ |
|---|---|---|
| Simple shear | 0.0286 | 0.0954 |
| Co-rotating swing | 0.0144 | 0.0501 |
| Counter-rotating swing | 0.19 | not reached (2.3% at 0.3) |
| Bend | 0.088 | not reached (8.3% at 0.3) |

## Applied by hand

The inputs below are estimates. D and T are taken at the mirror line's T = 30 keV (E⊥ = 30 keV, E∥ = 15 keV) and at the FRC's 12 keV (the T-331 source). The loss is the time-averaged small-angle rule.

| Case | ρ_D | Drive | D loss | T loss |
|---|---|---|---|---|
| 3 T central cell, straight (uniform direction, ripple not included) | 11.8 mm | none | 0 | 0 |
| T-289 flare 3 → 25 T, r = 1 m, exponential, length 2 m | 11.8 mm | a_co = 6.3 × 10⁻³, δ_t = 2.3 × 10⁻³ | 0.19% | 1 × 10⁻⁶ |
| Same flare, length 5 m | 11.8 mm | a_co = 2.5 × 10⁻³, δ_t = 3.7 × 10⁻⁴ | 0.031% | 1.5 × 10⁻⁷ |
| Bend of 10 m radius at 3 T | 11.8 mm | δ_t = 8.3 × 10⁻⁴ | 1 × 10⁻⁶ | 1 × 10⁻⁸ |
| Hill FRC (3 T, B_t = 0) away from the null: the 38% of reaction weight where abs(B) ≥ 1 T | median δ 0.0042 | from the field | 0.17% (4.1% of that weight above 1%) | 1 × 10⁻⁶ |
| Same, the 4.9% of weight where abs(B) ≥ 2 T | median δ 0.0010 | from the field | 0.004% | 4 × 10⁻⁸ |
| T-336 guide field 1.5 T, non-crossing ions | median δ 0.075 (a_co 0.040, a_ctr 0.034) | from the field | 16% time-averaged; 6.6% at 0.1 µs (6.3% measured) | 0.012% |

**Flare formula.** The paraxial field gives b_⊥ ≈ −(r/2)(B′/B) r̂.
- The swing over a gyro-orbit is then a pure divergence pattern, b_⊥ ∝ position offset, which turns with the gyration. So a_co = ρ |B′| / (2B), whatever r is.
- The off-axis radius enters only through the field-line curvature r [(B′/2B)² − (B′/2B)′]. For an exponential flare this is r (B′/2B)², taken as the transit term δ_t = ρ_∥ × curvature.
- Evaluated at the 3 T end, where ρ is largest. The 3 → 25 T inlet length is not fixed in T-289 (the note leaves the inlet transition outside the pump model), so 2 m and 5 m are sensitivities.
- At r = 1 m the 2 m flare tilts the field by 0.53 rad, which stretches the paraxial form.
- The divergence-pattern drive was not run directly, because a mirror force would push the ion out of a linear flare. Its handedness follows from the same decomposition, which the curl and strain cases confirm.

**What the table says.** Field-direction gradients matter for D only where ρ/L reaches a few per cent. Straight solenoids, bends of metres and gentle flares are safe. A field built around a weak-field region, where ρ grows and the field direction turns over centimetres (an FRC near its null, a guide-field FRC, a cusp), is not.

## Prior art: Kulsrud 1986 §4.3

Kulsrud et al. 1986 (Nucl. Fusion 26 1443) §4.3 has the same resonance denominator. The extract is `notes/Kulsrud_1986_Spin_Polarized_Plasmas_NF26_1443.txt`.
- **Line 1374 (OCR):** "For deuterons in the state m = 1, c0 will oscillate by (1/2)√2 δθ0/(1−0.88) = 5δθ0", with δθ₀ = ρ |db/dx| (line 1423).
- **Line 1427:** "This oscillation is non-resonant with the precession frequency Ω_p".
- His c₀ is the m = 0 amplitude, about θ/√2 for a small tilt θ. Our peak tilt of 7.53 δ corresponds to c₀ ≈ 5.3 δ, against his 5 δθ₀.
- His 0.88 differs from γ_D B / Ω_D = 0.857 computed from the constants here. The measured beat (1 − 0.1431 = 0.8569) confirms 0.857.
- He does not treat the collisionless wobble as a loss. His permanent loss is the collisional dephasing of this oscillation (gyro-collisional depolarisation, Eqs. 33–38; Eq. 38 gives dP/dt ≈ −1.8 × 10⁻⁴ s⁻¹ for his reactor example).
- This test measures the collisionless amplitude his estimate starts from, and adds the handedness dependence and the bend contrast.

## Gates

- A uniform field gives a largest tilt of 7.5 × 10⁻¹⁶.
- Halving the step changes k by at most 0.013% (D) and 0.14% (T), and the forced coefficient by at most 0.39%.
- Reversal error for spin and position is at most 4 × 10⁻¹² and 1.3 × 10⁻¹¹.
- The 1.5 T and 3 T results are identical, as scale invariance requires.
- The Hill part's re-sampled sources match the T-336 positions bitwise.
- 7 tests pass: divergence-free fields, constant slab magnitude, handedness decomposition and its basis invariance, the prediction limits.

## Caveats

- Static fields, no collisions or E field.
- The model is scale-free and non-relativistic: L = R₀ = 1 m, and the speed sets δ, so the largest-δ cases use speeds no real ion has. The physics depends only on δ.
- The applied table uses estimated inputs and the small-angle rule.
- The divergence-pattern drive and slow entry into a sheared region were not run.

## Where it lives

- **Compute:** CPU, Warp FP64, 31 s for the full run, plus 0.6 s of tests.
- **Data:** [`t338_d_spin_wobble.json`](t338_d_spin_wobble.json).
- **Code:** [`scripts/t338_d_spin_wobble.py`](../scripts/t338_d_spin_wobble.py) on [`scripts/spin_push.py`](../scripts/spin_push.py); the Hill part reads T-336's saved units (`logs/t336/units`). Tests: [`tests/test_t338_d_spin_wobble.py`](../tests/test_t338_d_spin_wobble.py).
