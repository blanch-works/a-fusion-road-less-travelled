# T-287 · Kinetic electron end loss against the Cohen time (preliminary)

**In plain words.** Every budget so far has used the Cohen (Pastukhov) formula for how long a central electron stays behind the electron barrier. Here we followed test electrons through a 30 keV bath of electrons, deuterium and tritium on the GPU, with the full collision operator, and timed how long they take to escape.

- **Coincident case.** When the electron potential drop sits where the field is highest (mirror ratio 5), the electrons escape faster than Cohen predicts: the kinetic-to-Cohen lifetime ratio F falls from 0.84 at x = 4 to 0.69 at x = 7.
- **Low-field drop.** If the drop sits at low field, the time is much shorter:
  - about 0.35 of Cohen with the drop at the central field;
  - 0.22 to 0.27 at 0.3 of the central field;
  - 0.17 to 0.22 at 0.05 of it;
  - about 0.05 with a bare energy sphere.
- **Exit energy.** Escaping electrons carry less energy than the budget's (1 + x) T: x + 0.8 T coincident, x + 0.5 T at 0.3, x + 0.3 T at 0.05, x on the sphere.

**Budget.** At the 180 kV point on T-283's consolidated ledger, the electron barrier has to rise to hold the same electron current. This costs 8 to 9 MW if the geometry is coincident. If the drop is at low field (0.3 or 0.05) it costs 54 to 57 MW; the energy saving on each lost electron is already counted in both figures. The R_p 0.83 headline row, at φ = 1 with helium out at 45 keV, falls from +135.1 to about +80 MW after the 40 MW. We do not yet know which electron geometry is physical, so this is a bracket, not a value.

Script [`scripts/t287_electrons.py`](../scripts/t287_electrons.py), scorer [`scripts/t287_score.py`](../scripts/t287_score.py), tests [`tests/test_t287_electrons.py`](../tests/test_t287_electrons.py), data [`t287_electrons.json`](t287_electrons.json). The archive was read back.

## Method

The test electron uses the T-279 Itô kernel, `advance`, with the exit energy u² recorded at loss.

- **Bath and units.**
  - The bath is a fixed Maxwellian of electrons (weight 1) and D and T (n_e/2 each) at 30 keV, with log Λ = 20, non-relativistic.
  - The Rosenbluth coefficients A, C, B come from each species. They are tabulated in float32 at 1024 points up to u = 12.
  - Velocity is in √(2T/m_e) and time in τ₀e = tau_0(m_e, 1, n_e, T). So F = lifetime / pastukhov_time(τ₀e, 1, 5, x), Cohen's formula at R = 5 and Z = 1, in every case including the sphere.
- **Loss surface.** An electron is lost when u² ≥ R_T k and u² ≥ x + R_p k with R_T = 5, or when u² ≥ x for the sphere. This is tested at birth and after every step.
- **Lifetime.** The lifetime is 16 / ln(N₁₆/N₃₂), from the 16–32 τ₀e window.
  - **Ladder.** Five step levels, 1024, 2048, 4096, 8192 and 16384 steps per τ₀e.
  - **Headline fit.** a + b√Δt + cΔt, with the jackknife deleting one batch across all levels. It was declared before production; see the deviations.
  - **Path counts.** 32768 per batch, with batches sized so that every level has ≤ 1% relative SE; the worst level reached 0.96%.
- **Exit energy.** δ = ⟨u²⟩ − x over the exits in the same window, fitted a + b√Δt + cΔt with the same jackknife.

## Gates (all passed, compute identity `27f0e116…`)

| Gate | Result |
|---|---|
| Coefficients against independent quadrature (12 speeds, ions on/off) | worst relative error 1.1×10⁻¹⁵; float32 table 5.9×10⁻⁸; midpoint interpolation 4.7×10⁻⁴ above u = 0.05 |
| Known answer against the T-279 sampler (D, x = 113/30, R_p 0.3, 16384 paths) | identical hits; 4349 lost; minimum exit energy / x = 1.00044 |
| Closed Maxwellian (65536 paths, 4 τ₀e, no loss) | ⟨u²⟩ − 1.5 fitted in Δt extrapolates to 1.1×10⁻⁴ ± 3.2×10⁻³. Level values are 1.525, 1.514, 1.500, 1.503 and 1.505 (1024 to 16384), and ⟨u⁴⟩ lies within the limits on the three finest |
| One-step kick moments (u = 0.5, 1.5, 3; 256 and 4096 steps per τ₀e) | mean −A h u, parallel C h, perpendicular B h within 5 SE |
| Removed fraction at t = 0, every case | within 3σ of the quadrature reference |
| Particle conservation in every unit; late-window ratio | exact; late ratio within 2.2% of 1 at every level |

## Kinetic lifetime over Cohen at R_T = 5

τ in τ₀e. F = τ / Cohen. δ = exit energy − x, in T. ± is one jackknife SE.

| Geometry | x | τ | F | δ |
|---|---:|---:|---:|---:|
| Coincident (R_p = 5) | 4 | 247.7 ± 3.8 | 0.842 ± 0.013 | 0.774 ± 0.028 |
| | 5 | 812.6 ± 21.9 | 0.798 ± 0.021 | 0.832 ± 0.023 |
| | 6 | 2620 ± 76 | 0.778 ± 0.022 | 0.857 ± 0.021 |
| | 7 | 7489 ± 211 | 0.694 ± 0.020 | 0.824 ± 0.020 |
| R_p = 1 | 5 | 382.3 ± 11.2 | 0.375 ± 0.011 | 0.694 ± 0.016 |
| | 6 | 1200 ± 30 | 0.356 ± 0.009 | 0.730 ± 0.015 |
| | 7 | 3708 ± 94 | 0.344 ± 0.009 | 0.769 ± 0.018 |
| R_p = 0.3 | 5 | 271.5 ± 9.2 | 0.266 ± 0.009 | 0.461 ± 0.016 |
| | 6 | 797.1 ± 15.8 | 0.237 ± 0.005 | 0.475 ± 0.010 |
| | 7 | 2367 ± 53 | 0.219 ± 0.005 | 0.486 ± 0.016 |
| R_p = 0.05 | 5 | 223.4 ± 5.2 | 0.219 ± 0.005 | 0.290 ± 0.010 |
| | 6 | 626.8 ± 18.1 | 0.186 ± 0.005 | 0.306 ± 0.012 |
| | 7 | 1860 ± 39 | 0.172 ± 0.004 | 0.282 ± 0.010 |
| Sphere | 5 | 60.34 ± 0.63 | 0.0592 ± 0.0006 | 0.0000 ± 0.0001 |
| | 6 | 173.3 ± 3.1 | 0.0515 ± 0.0009 | 0.0002 ± 0.0002 |
| | 7 | 475.9 ± 11.3 | 0.0441 ± 0.0010 | −0.0003 ± 0.0002 |

**Physics anchor (report, not a pass mark).** At x = 5, coincident, switching ion scattering off gives τ = 1233 ± 30 τ₀e, against 812.6 ± 21.9 with ions on. That is a ratio of 1.52 ± 0.05. Cohen's G(ZR) factor gives 1.733 for the same change (Z = ½ against 1). So with ions off the kinetic time is 0.70 of Cohen's Z = ½ value, against 0.80 of the Z = 1 value with ions on.

**Step-size systematic.** The level lifetimes are flat to about ±2%, and the scatter is not monotone in Δt. Two effects compete: coarse steps miss boundary crossings (√Δt, longer lifetime), and an O(Δt) heating at coarse steps shortens it.
- The one-term fits (a + b√Δt, a + bΔt) sit 0.5–8% above the headline. In three of the four cases inspected they fit poorly, with χ² 9–13 on 3 degrees of freedom. The two-term headline fits with χ² 0.2–4.5 on 2.
- The headline is therefore the lower, more conservative value. Using the one-term fits instead would raise F by up to 8% (coincident x = 7) and soften the budget by at most about 4 MW.

## Budget bracket at the 180 kV point

**Ledger.** T-283's consolidated margin, every switch on, helium out at 45 keV, MW after the 40 MW support allowance.

**How the barrier is re-solved.** F(z) shape0(z) j = shape0(x0) d0.
- The right side is the fixed Cohen normalisation of T-275's reference pair. The kinetic loss rate at barrier z is the Cohen rate divided by F(z).
- F is interpolated log-linearly in x. Beyond x = 7 it is extrapolated, and such rows are flagged (★); every row except the coincident one at φ = 1 is extrapolated.
- The "with exit" column also replaces the end-electron energy (1 + x_e) T by (x_e + δ(x_e)) T.

The changes do not depend on the helium exit energy or on the deposition. At F = 1 the solve reproduces T-283's stored table exactly; the regression gave 0.0 MW.

**R_p 0.83 mixed (headline), φ = 1:** Cohen x_e = 6.673, margin +135.1 MW, j = 0.1006 s⁻¹.

| Electron geometry | kinetic x_e | Δx_e | ΔMW, F only | ΔMW with exit | margin after |
|---|---:|---:|---:|---:|---:|
| Coincident | 6.987 | +0.315 | −19.4 | −8.6 | +126.5 |
| R_p 1 ★ | 7.622 | +0.949 | −58.5 | −45.8 | +89.3 |
| R_p 0.3 ★ | 8.069 | +1.396 | −86.0 | −55.0 | +80.1 |
| R_p 0.05 ★ | 8.299 | +1.627 | −100.2 | −54.0 | +81.1 |
| Sphere ★ | 9.821 | +3.149 | −194.0 | −132.3 | +2.8 |

**R_p 0.83 mixed, φ = 0:** Cohen x_e = 6.830, margin +190.1 MW.

| Electron geometry | kinetic x_e | Δx_e | ΔMW, F only | ΔMW with exit | margin after |
|---|---:|---:|---:|---:|---:|
| Coincident ★ | 7.163 | +0.333 | −17.1 | −7.8 | +182.3 |
| R_p 1 ★ | 7.787 | +0.957 | −49.2 | −38.9 | +151.2 |
| R_p 0.3 ★ | 8.242 | +1.412 | −72.5 | −46.8 | +143.4 |
| R_p 0.05 ★ | 8.472 | +1.643 | −84.4 | −45.6 | +144.5 |
| Sphere ★ | 10.012 | +3.183 | −163.5 | −112.0 | +78.1 |

**R_p 0.3, φ = 1:** Cohen x_e = 6.644, margin +108.0 MW, j = 0.1040 s⁻¹.

| Electron geometry | kinetic x_e | Δx_e | ΔMW, F only | ΔMW with exit | margin after |
|---|---:|---:|---:|---:|---:|
| Coincident | 6.955 | +0.311 | −19.8 | −8.7 | +99.3 |
| R_p 1 ★ | 7.592 | +0.948 | −60.4 | −47.1 | +60.9 |
| R_p 0.3 ★ | 8.038 | +1.394 | −88.8 | −56.7 | +51.4 |
| R_p 0.05 ★ | 8.268 | +1.624 | −103.4 | −55.7 | +52.4 |
| Sphere ★ | 9.786 | +3.142 | −200.1 | −136.3 | −28.3 |

**R_p 0.3, φ = 0:** Cohen x_e = 6.795, margin +162.8 MW.

| Electron geometry | kinetic x_e | Δx_e | ΔMW, F only | ΔMW with exit | margin after |
|---|---:|---:|---:|---:|---:|
| Coincident ★ | 7.124 | +0.329 | −17.6 | −8.0 | +154.8 |
| R_p 1 ★ | 7.751 | +0.955 | −51.1 | −40.3 | +122.5 |
| R_p 0.3 ★ | 8.204 | +1.408 | −75.3 | −48.5 | +114.3 |
| R_p 0.05 ★ | 8.434 | +1.639 | −87.6 | −47.3 | +115.5 |
| Sphere ★ | 9.970 | +3.175 | −169.7 | −116.2 | +46.6 |

The lower exit energy gives back 30 to 60% of the barrier cost. In the two low-field cases, 0.3 and 0.05, the net figures agree within 2 MW: there the shorter lifetime and the smaller exit excess almost cancel.

## Forecasts

**Fable (row, before launch):**

| Item | Measured | Score |
|---|---|---|
| Coincident F 0.65–0.90 (x 5–7) | 0.798, 0.778, 0.694 | HIT |
| R_p 0.3 F 0.20–0.40 | 0.266, 0.237, 0.219 | HIT |
| R_p 0.05 F 0.15–0.35 | 0.219, 0.186, 0.172 | HIT |
| Sphere F 0.03–0.10 | 0.059, 0.051, 0.044 | HIT |
| Separated exit x + 0.3 to x + 0.8 | 7 of 9 in range; R_p 0.05 at x = 5 and 7 are 0.290 ± 0.010 and 0.282 ± 0.010 | MISS (narrow) |
| Separated barrier +0.9 to +1.7, budget −50 to −100 MW. Declared rule: electron R_p 0.3, the R_p 0.3 row, φ = 1, F only | +1.394, −88.8 MW (R_p 0.83 row: +1.396, −86.0) | HIT |

**Astra desk.** This is a blind forecast in [notes/t287_electron_geometry.md](../notes/t287_electron_geometry.md) §1. It was filed after the row was committed and before any result file existed. It is scored with the note's own tolerances: F ±0.10 coincident, ±0.07 at R_p 1, ±0.045 at 0.3 and 0.05, ±0.002 on the sphere; δ ±0.15 T.

| Item | Forecast x = 6 / 7 | Measured | Score |
|---|---|---|---|
| F coincident | 0.69 / 0.63 | 0.778 / 0.694 | HIT, HIT |
| F R_p 1 | 0.36 / 0.34 | 0.356 / 0.344 | HIT, HIT |
| F R_p 0.3 | 0.24 / 0.22 | 0.237 / 0.219 | HIT, HIT |
| F R_p 0.05 | 0.20 / 0.18 | 0.186 / 0.172 | HIT, HIT |
| F sphere | 0.052 / 0.045 | 0.0515 / 0.0441 | HIT, HIT |
| δ coincident, 1, 0.3, 0.05 | 0.90/0.91, 0.78/0.80, 0.48/0.51, 0.26/0.27 | 0.86/0.82, 0.73/0.77, 0.48/0.49, 0.31/0.28 | 8 of 8 HIT |
| δ sphere | 0 | 0.0002 / −0.0003 | no tolerance stated; consistent |
| Budget φ = 1 (R_p 0.83 row), with exit | coincident −15 to −25; 0.3 and 0.05: −45 to −65; sphere about −120 | −8.6; −55.0, −54.0; −132.3 | MISS; HIT, HIT; not scored (10% off) |

Astra's x_e table read 7.08, 8.08, 8.29 and 9.72 for coincident, 0.3, 0.05 and sphere. The measured values are 6.99, 8.07, 8.30 and 9.82. The coincident budget miss comes from the exit energy: x + 0.82 at x_e rather than the forecast x + 0.91, which is worth about 10 MW at K j = 61.6 MW.

## Deviations from the brief

1. **The ladder was shifted finer**, from 256–4096 to 1024–16384 steps per τ₀e. At 256 and 512 steps the closed Maxwellian heats to ⟨u²⟩ = 1.822 and 1.606 against 1.5. This is an O(Δt) bias, of order A²h² u² per step, with heavy-ion drag A ≈ 1/u³ at low speed.
2. **The closed gate was rewritten.** It now fits the drift in Δt to zero and requires the three finest levels within limits, because even 1024 steps sit 1.7% hot. Because of the same heating, the headline fit is a + b√Δt + cΔt rather than a + b√Δt. Both were declared before production.
3. **x = 8 was dropped** (coincident and R_p 0.3) for cost; the brief made it optional. Production took 23 GPU minutes. Coincident x = 8 alone would have needed about three times the x = 7 case.
4. **The budget base is T-283's consolidated ledger** (both rows) rather than T-280 + T-282, on the chair's instruction.
   - The first scorer replaced the barrier shape on both sides of the root equation, so a constant F cancelled.
   - This was corrected before production finished; the result file was written only by the corrected scorer.
   - Tests now hold F = 1 to T-283 within 10⁻⁹ MW, and check that a constant F = 0.5 moves x_e by shape0 × 2 and the margin by −K j Δx_e.

## Not checked

- **Random-stream overlap with T-286.**
  - T-287's streams (2,870,000 + 1000·family + batch, families 0–16) overlap T-286's closed-control streams (2,870,000 + 1000·family + species, families 0–4) on the same Philox layout.
  - So batches 0–1 of families 0–4 share kicks with T-286's 4 τ₀ closed-Maxwellian controls.
  - Neither headline depends on that independence, and no stream disjointness from T-286 is claimed.
- **F beyond x = 7** is extrapolated for every barrier above 7 (★ rows). The sphere rows reach x_e ≈ 10.
- **Fit-model systematic** of 0.5–8% on the lifetimes (see above), worth at most about 4 MW.
- **Model scope.** The calculation is non-relativistic, with a fixed bath, a test particle and a single loss surface.
  - Astra's note gives an unchecked relativistic illustration of a further 34–37 MW at x ≈ 8.
  - Which electron geometry is physical is open (Astra desk note §2 onwards).
- **The anchor ratio** of 1.52 ± 0.05, against Cohen's 1.73, is reported, not explained.
