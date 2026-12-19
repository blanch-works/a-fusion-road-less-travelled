# T-336 · How much toroidal (guide) field at the Hill null keeps D–T spin alignment?

**More than half the external field, and the extrapolation for a 0.3 s burn is far beyond it.** A spin-safe FRC on this evidence is not an FRC with a small guide field. Even a spheromak-like guide field of 1.5 T (half the 3 T external field) does not hold the alignment.
- **Smallest B_t that keeps G ≥ 1.4 at 20 µs: none in the scan.** The best is G = 1.377 ± 0.001 at B_t = 1.5 T, half the external field.
- **Smallest B_t that keeps G ≥ 1.4 at 100 µs: none in the scan.** At 1.5 T, G = 1.367 ± 0.001 at 100 µs.
- **B_t for losing at most 10% of d·t over 0.3 s: about 14 T.** This is an extrapolation of the fitted per-crossing Landau–Zener law, not a measurement. It is fragile, because at B_t ≥ 0.75 T the deuteron's loss is no longer Landau–Zener (see below). The measured trend says the same: at 1.5 T, d·t still falls from 0.753 at 20 µs to 0.733 at 100 µs.

**Tritium is easy to protect and deuterium is the obstacle.**
- Tritium follows the Landau–Zener law at each crossing. The fitted half-point is 0.107–0.109 T against the 0.107 T hand value. Its losses compound as an independent product over crossings. It keeps a projection of 0.957 or more to 20 µs from B_t = 0.5 T.
- Deuterium keeps losing alignment where Landau–Zener predicts almost none. At B_t ≥ 0.75 T the per-crossing loss has a residual floor of 1–4% at adiabaticity values where the law gives 10⁻³ or less. At 1.5 T it also loses 7% within 0.1 µs, before most ions have crossed at all.
- A candidate reason (a reading, not tested here): the deuteron's spin precession is 0.857 of its cyclotron frequency (γ_D B / Ω_D, independent of B). The field direction an ion sees swings at the gyro-frequency, so the D spin sits near resonance with that swing whatever the field strength. For tritium the ratio is 8.9 and the spin follows adiabatically.

**The field model is kinematic.** It is the T-331 Hill field plus B_φ = B_t (r_null / r) y inside the separatrix, with y = ψ / ψ_null. This makes B_φ = B_t on the null ring, zero on the axis and the separatrix, and of the form F(ψ)/r. No equilibrium consistency is claimed: the pressure law, the poloidal field and the orbits' poloidal field are T-331's. A √y profile was run at 0.3 and 1 T as a sensitivity check.

## Results (local-field preparation, fine mesh 0.1 ns, 95% half-widths over 16 scrambles)

G = 1 + ⟨d·t⟩/2. The table gives G at each time with ⟨d·t⟩ in brackets.

| B_t (T) | 0.1 µs | 1 µs | 5 µs | 20 µs | 100 µs |
|---|---|---|---|---|---|
| 0 | 1.2351 (0.470) | 1.1408 (0.282) | 1.0215 (0.043) | 1.0010 (0.002) | – |
| 0.05 | 1.2452 (0.491) | 1.1473 (0.295) | 1.0238 (0.048) | 1.0020 (0.004) | – |
| 0.1 | 1.2694 (0.539) | 1.1615 (0.323) | 1.0357 (0.071) | 1.0048 (0.010) | – |
| 0.2 | 1.3244 (0.649) | 1.2071 (0.414) | 1.0882 (0.176) | 1.0187 (0.038) | – |
| 0.3 | 1.3629 (0.726) | 1.2456 (0.491) | 1.1466 (0.293) | 1.0647 (0.130) | – |
| 0.5 | 1.4061 (0.812) | 1.2691 (0.538) | 1.1765 (0.353) | 1.1267 (0.254) | – |
| 0.75 | 1.4317 (0.863) | 1.2931 (0.586) | 1.2157 (0.432) | 1.1762 (0.352) | – |
| 1.0 | 1.4458 (0.892) | 1.3339 (0.668) | 1.2782 (0.557) | 1.2402 (0.480) | – |
| 1.5 | 1.4637 (0.927) | 1.4158 (0.832) | 1.3961 (0.792) | 1.3766 (0.753) | 1.3667 (0.733) |
| √y 0.3 | 1.3714 (0.743) | 1.2539 (0.508) | 1.1621 (0.324) | 1.0883 (0.177) | – |
| √y 1.0 | 1.4545 (0.909) | 1.3627 (0.725) | 1.3262 (0.652) | 1.2926 (0.585) | – |

- **Half-widths:** G is within ±0.0035 and ⟨d·t⟩ within ±0.007 everywhere.
- **Mesh shift:** the largest shift between the 0.2 and 0.1 ns meshes, over G and S, is 0.0038.
- **100 µs runs:** only 1.5 T had G(20 µs) above 1.25, so only that value was run to 100 µs.

**Projection on the local field at the reaction, 20 µs (D / T):**

| B_t (T) | D / T |
|---|---|
| 0 | 0.01 / 0.14 |
| 0.2 | 0.15 / 0.36 |
| 0.3 | 0.22 / 0.64 |
| 0.5 | 0.26 / 0.96 |
| 0.75 | 0.35 / 0.99 |
| 1.0 | 0.48 / 1.00 |
| 1.5 | 0.75 / 1.00 |

**Machine-axis (z) preparation is no help with a guide field.** It beats the local-field preparation only at 0.1 µs for B_t ≤ 0.2 T, and at 1 µs only at B_t = 0. At 0.1 µs its G falls as B_t grows (1.42 at 0 T, 1.13 at 1.5 T), and at 20 µs it is 0.998–1.009 for every B_t. The guide field tilts the local field away from z, so z-prepared spins precess.

**B_z = 0 crossings per ion are set by the poloidal orbit and hardly change with B_t.** Reaction-weighted, they are 46.8–47.5 for D and 34.5–35.2 for T over 20 µs, i.e. 2.35 and 1.73 per µs. At 1.5 T the 100 µs values are 238 and 176.

**S (indicative only).** S uses T-331's frozen L tables, but alpha orbits change with B_φ, so these numbers are indicative only. At 20 µs it is 0.909, 0.927, 0.972, 1.034, 1.084, 1.148 and 1.276 at 0, 0.2, 0.3, 0.5, 0.75, 1.0 and 1.5 T, against 1.134.

## Per-crossing loss

Measured on one scramble: 4,096 pairs, fine mesh, 20 µs, spin prepared along the local field. At each B_z sign change the diagnostic records three quantities:
- the transverse field b = (B_r² + B_φ²)^½;
- the crossing rate abs(dB_z/dt) along the orbit;
- the projection on the local field at the largest abs(B_z) on each side of the crossing.

The loss p = (1 − ratio)/2 is fitted to p = exp(−κ π γ b² / (2 abs(Ḃ))), using medians over 20 quantile bins. The half-point is quoted at Ḃ_ref = 8.49 v_th (the hand value's rate).

| B_t (T) | D crossings | D κ | D half-point (T) | T crossings | T κ | T half-point (T) |
|---|---|---|---|---|---|---|
| 0 | 69,987 | 0.82 | 0.345 | 60,349 | 0.99 | 0.108 |
| 0.1 | 67,312 | 0.87 | 0.335 | 59,249 | 0.98 | 0.108 |
| 0.3 | 64,906 | 0.90 | 0.330 | 82,957 | 1.00 | 0.107 |
| 0.5 | 63,556 | 0.80 | 0.350 | 93,411 | 0.96 | 0.109 |
| 0.75 | 60,167 | 0.70 | 0.373 | 84,874 | (no losses) | – |
| 1.0 | 62,407 | 0.64 | 0.390 | 83,271 | (no losses) | – |
| 1.5 | 83,972 | 0.53 | 0.428 | 86,181 | (no losses) | – |

- **Tritium:** the fit holds up to 0.5 T (κ = 0.96–1.00). From 0.75 T no tritium crossing loses anything, so the fit is not determined there.
- **Deuterium:** κ drifts down with B_t because a residual floor of loss is not Landau–Zener. At B_t = 0.75 T the binned p is still 0.02–0.04 at adiabaticity x = 6–17, where exp(−κx) is 10⁻²–10⁻⁵.

**Accumulation over many crossings.** The test bins ions by crossing count and compares the measured end projection with two models: the product of fitted per-crossing factors (incoherent, Markov) and the linear sum 1 − 2Σp.
- **Tritium: incoherent product at every B_t.** For example at 0.3 T with 16–47 crossings, the measured end projection is 0.568 against a product of 0.582. The linear sum (N·p) fails beyond a few crossings.
- **Deuterium: saturates.** From B_t = 0.1 T the measured end projection stays at 0.1–0.8 where the product falls to about zero. For example at 0.3 T with 8–15 crossings it is 0.41 measured against a product of 0.01. Successive D crossings of one ion are correlated: losses partly undo each other rather than compound.
- **Deuterium at B_t = 0:** measured and product are both near zero after four or more crossings.

## Gates

- **Regression at B_t = 0 against T-331:** G and ⟨d·t⟩ are identical at 0.1, 1 and 5 µs. At 20 µs they differ by 9 × 10⁻¹⁵ and 2 × 10⁻¹⁴ (summation order) against half-widths of 0.0025 and 0.005. Pass.
- **Field:** at B_t = 0 it is bitwise the Hill field. On the null ring abs(B) = B_t to 10⁻¹⁶ for both profiles. The guide field is zero outside the separatrix. div B ≤ 6 × 10⁻¹⁰.
- **Invariants over 1 µs at B_t = 1 T, 256 paths, both profiles:** speed² to 2.4 × 10⁻¹⁴, spin norm to 2.5 × 10⁻¹⁴, P_φ to 1.2 × 10⁻⁶ (B_φ is axisymmetric, so P_φ is still conserved).
- **Tests:** 7 pass, including the crossing diagnostic's count matching the pusher's flips exactly and its spin vector matching the pusher's rotation.
- **Sampling:** ESS 63,964 of 65,536 pairs, as in T-331.

## Forecast (chair, D45 threshold test)

| Forecast | Measured | Score |
|---|---|---|
| G at 20 µs below 1.10 at B_t ≤ 0.3 T | 1.001–1.065 | HIT |
| G at 20 µs first above 1.40 at 0.75 or 1.0 T | 1.176 at 0.75 T and 1.240 at 1.0 T; never above 1.40 up to 1.5 T | MISS |
| At 1.5 T, G above 1.45 through 100 µs | 1.464 at 0.1 µs, then 1.416, 1.396, 1.377 and 1.367 | MISS |
| Fitted half-points within 30% of 0.313 / 0.107 T | T 0.107–0.109 (B_t ≤ 0.5 T, where it is determined); D 0.330–0.390 (+5 to +25%) up to 1 T, 0.428 (+37%) at 1.5 T | HIT, except D at 1.5 T |
| 0.3 s requirement 1.5–2 T | About 14 T extrapolated, and 1.5 T already fails at 20 µs | MISS |
| Basis: about 3 crossings per µs, incoherent accumulation | 2.35 (D) and 1.73 (T) per µs; T incoherent, D saturating | Partly |

The basis missed because it treated each species' loss as pure Landau–Zener at the crossings. That holds for tritium. Deuterium carries a residual non-Landau–Zener loss (1–4% per crossing, plus a loss before the first crossing). That residual is what sets G once B_t is large, and it does not shrink as B_t² in the exponent.

## Caveats

- The guide field is kinematic: no Grad–Shafranov solution with B_φ exists behind it.
- S is indicative only.
- The 0.3 s number extrapolates a law that deuterium does not follow at large B_t.
- No collisions, RF or electric field. The source is the T-331 prescribed thermal ensemble.
- The D resonance reading is untested. A direct check would split D loss by gyro-phase or by ρ ∇b̂ along orbits that do not cross.

## Where it lives

- **Run:** GPU, Warp FP64 on the RTX 4060 Ti, 15.4 active GPU minutes (projected 14.6 plus 4.3 for each 100 µs config; cap 45).
- **Data:** [`t336_guide_field.json`](t336_guide_field.json). Units are in `logs/t336/units`.
- **Code:** [`scripts/t336_guide_field.py`](../scripts/t336_guide_field.py), imported from [`scripts/t331_hill_spin.py`](../scripts/t331_hill_spin.py) and [`scripts/spin_push.py`](../scripts/spin_push.py). Tests: [`tests/test_t336_guide_field.py`](../tests/test_t336_guide_field.py).
