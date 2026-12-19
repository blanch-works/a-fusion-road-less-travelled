# T-356 · Alpha-driven cyclotron waves as an ash exit (B3) and a fuel or electron heater (D2, C2)

**Sources.** [notes/council18_kill_round.md](../notes/council18_kill_round.md) row W · 13,18 (line 101); verdict rows 13 and 18 (lines 58, 63); header lines 1–5; §3 preamble line 75. Entries: B3 ([seat B](../notes/council18_seat_B.md) lines 46–57), D2 ([seat D](../notes/council18_seat_D.md) lines 44–72) and C2 ([seat C](../notes/council18_seat_C.md) rank 2). The follow-up row W follow (line 102, multibounce paths) was not built. T-355 computed B3's pitch-budget ceiling; this test answers the wave question only.

**Files.**
- Driver: [scripts/t356_alpha_waves.py](../scripts/t356_alpha_waves.py) on `src/opentrap/disp_em.py`, unchanged.
- Tests: [tests/test_t356_alpha_waves.py](../tests/test_t356_alpha_waves.py), 5 of 5 pass.
- Small JSON: [t356_alpha_waves.json](t356_alpha_waves.json), with the gates, hand numbers, flags and the best modes of each unit.
- Every root (17,862) and its physics: `t356_alpha_waves_full.json`, plus 92 unit checkpoints.

**Compute.** 13.6 CPU min for the run (92 units, about 49,000 complex root solves). A pilot, a growth probe and a sensitivity probe added about 1.5 min. CPU only, cap 18 min.

## Method

**Solver.** Full complex roots ω(k⊥, k∥) of the hot electromagnetic dispersion relation. D, T, alphas and electrons all enter the dielectric and the signed work, P_s/2W_E = Re[−iω e^H Q_s e], which is positive when species s absorbs. Electrons use the relativistic Jüttner n = 0 term, the hot-electron correction. On C2 the four fastest modes per unit were re-solved with the non-relativistic term cut at c for comparison.

**Hosts.**
- B3 and D2: 3 T, n₀ = 5×10¹⁹ m⁻³, T_i = 30 keV, T_e = 24 and 30 keV, mirror ratio R = 8.33.
- C2: 1.25 T, T_e = 90 keV, R = 20 (T-285).
- Densities: n_D = n_T = (n₀ − 2n_α)/2 and n_e = n₀. The alpha fraction is 0.01 and 0.005.

**Scan.**
- Harmonics n = 1–4 of Ω_α.
- k∥ = 0.5, 1 and 2 times the offset-bridging value n(Ω_α − Ω_D)/v_thD. This is 0.5424n m⁻¹ at 3 T (seat D's 0.54n reproduces) and 0.226n m⁻¹ at 1.25 T.
- k⊥ρ_D on 13 log points from 0.1 to 10, with ρ_D = √(2T_i/m_D)/Ω_D, which is 1.18 cm at 3 T.
- Ten fresh seeds per point plus continuation of up to six roots from the previous k⊥.
- A root is kept if it converged (singular-value ratio < 1e-10, balanced residual) and |Re ω/Ω_α − n| < 0.5.

**Alpha distributions.**
- Ring: a cold ring at 3.52 MeV with v∥ = 0, the upper case for drive.
- Shell: an isotropic birth shell with the Brysk width at T_i (σ_v/v_b = 0.058) and the mirror loss cone.
- Slowing-down: f ∝ 1/(v³ + v_c³) below the birth edge (E_c = 790 / 987 / 2,961 keV at T_e = 24 / 30 / 90), with the loss cone.
- The loss cone is a tanh edge in sin²θ of width 0.02. Grids are 300 × 461 points out to 1.15 v_b.

**Readings that are mine.**
1. *Absorbed shares* are the dissipated power at real ω = Re ω with the root's own eigenvector, ω·Im(e^H Q_s e), summed over D, T and e. The complex-root work also contains the reactive (sloshing) energy growth. Near Ω_D that growth is large, because Ω_α/Ω_D = 1.0064.
2. *Damping length* is |v_g|/(2|γ_abs|), a power e-fold, so it is the shorter reading. γ_abs is the D + T + e rate from the real-ω Hermitian eigenvalue (T-346 form). It is kept only where that reading holds: residual < 1e-3, positive wave energy, and v_g within 30% of dω/dk from the complex roots.
   - Cold-ring modes mostly fail this. They are reactive, negative-energy couplings with no damping length.
3. *Accessible* (D2) means the mode grows (self-excited). A driven but damped mode would have to be launched, which T-111 found does not reach.
4. *Exit energy* (D2) is R/(R−1)·m_α v_res²/2, with v_res = (Re ω − nΩ_α)/k∥. To first order the resonant alpha keeps K∥ while it drains K⊥ to the cone.

## Gates (all pass)

| Gate | Result |
|---|---|
| Known alpha-ring instability, sign and value | Qin & Fisch 2026 LAPD case (arXiv 2609.07732, in `papers/`; p 1×10¹⁷ m⁻³ at 5 eV, α ring 2×10¹⁵ at 24 keV, 0.05 T, k⊥ 252.7 m⁻¹). ω/Ω_p = 1.4983252 + 1.3283649×10⁻³ i, against 1.498325 + 1.328365×10⁻³ i; p share 0.99955. At physical c: 1.4983167 + 1.3136×10⁻³ i, still growing. |
| No growth on all-Maxwellian plasmas, every scanned point | Five controls, 3,660 roots, max γ/Ω_α = 1.3×10⁻¹⁷: a Maxwellian alpha at T_i on each of the three hosts; a gridded 300 keV Maxwellian through the same grid path; and the isotropic slowing-down without loss cone (Gardner-stable, same grid) at 3 T, T_e 30. |
| Cold limit | 1 eV D, T, e and α: hot S and D equal the cold Stix S and D to 2.2×10⁻¹⁶ at ω/Ω_D = 0.8, 1.2, 1.6, 2.5 and 3.5. |
| Root residuals | 17,862 roots: singular-value ratio ≤ 9.7×10⁻¹², Poynting closure ≤ 1.1×10⁻⁵ (99th percentile 1.4×10⁻¹¹) on every root with \|γ\| > 10⁻⁸. |
| Convergence and sensitivity (top modes) | A 1.5× finer grid moves γ < 0.5% and the shares not at all; v_max 1.3 v_b likewise. A loss-cone edge 2.5× and 5× softer cuts the electron-absorbed slowing-down modes by up to 6× but none stop growing. The fuel-absorbed modes move < 25%. |

**Hand numbers.** All the seats' numbers reproduce:
- Ω_α/Ω_D = 1.00640; 2Ω_α/3Ω_T = 1.0048 (within 0.5%).
- B3 gives 2.187 MeV (62.1%) to waves and carries out 1.333 MeV, which is 226 MW of helium at 596.6 MW of alpha power. Seat B has 2.17 MeV and 228 MW, both within 1%.
- 68.4% of isotropic births have K∥ ≥ 0.352 MeV, verdict 13's zero-plug bound.

## Growth and species split: fastest mode per harmonic (alpha fraction 0.01)

Columns:
- γ is γ/Ω_α.
- **fuel / e** is the dissipated D + T share and electron share of absorbed power.
- **R** marks a reactive (cold-ring-type) mode, i.e. one without a damping length.
- T_e = 24 keV gives the same picture within 10% at 3 T.

| Host | Distribution | n = 1 | n = 2 | n = 3 | n = 4 |
|---|---|---|---|---|---|
| 3 T, T_e 30 | ring | 3.9e-3 at 0.9999, k⊥ρ 0.46; fuel 0.83 / e 0.17, R | 4.4e-3 at 1.998; 0.98 / 0.02, R | 1.1e-2 at 2.992; 1.00 / 0.00 | 8.0e-2 at 3.956, k⊥ρ 1; 0.90 / 0.10, R |
| 3 T, T_e 30 | shell | 9.9e-6 at 1.021, k⊥ρ 10; no absorption | 1.4e-3 at 1.860, k⊥ρ 0.68; 0.00 / 1.00 | 8.2e-3 at 2.907, k⊥ρ 1; 0.97 / 0.03 | 4.1e-2 at 3.838, k⊥ρ 1; 0.01 / 0.99 |
| 3 T, T_e 30 | slowing-down | 1.4e-5 at 1.022, k⊥ρ 10; 0.99 / 0.01 | 9.1e-7 at 2.091, k⊥ρ 10; 0.00 / 1.00 | 2.7e-4 at 2.812, k⊥ρ 2.2; 0.00 / 1.00 | 5.0e-4 at 3.823, k⊥ρ 2.2; 0.00 / 1.00 |
| 1.25 T, T_e 90 | ring | 7.7e-3 at 0.995; 0.42 / 0.58, R | 3.2e-2 at 1.993; 0.99 / 0.01, R | 6.2e-3 at 3.001; 1.00 / 0.00, R | 3.0e-2 at 4.005; 1.00 / 0.00, R |
| 1.25 T, T_e 90 | shell | 8.3e-6 at 1.020; no absorption | 1.1e-2 at 1.995; 1.00 / 0.00, R | 5.8e-5 at 3.150; 0.00 / 1.00 | 7.9e-3 at 4.025; 1.00 / 0.00 (e-absorbed 6.3e-3 at 4.050, e 0.97) |
| 1.25 T, T_e 90 | slowing-down | 1.6e-5 at 1.034; 0.00 / 1.00 | 6.2e-6 at 2.087; 0.00 / 1.00 | 5.5e-5 at 3.062, k⊥ρ 10; 0.00 / 1.00 | 1.5e-5 at 4.173; 0.00 / 1.00 |

**Alpha fraction.** Halving it to 0.005 multiplies the shell and slowing-down growth by 0.36–0.57 (kinetic, roughly ∝ n_α). The ring growth falls to 0.5–0.7× (reactive). C2's slowing-down n = 2 then stops growing (γ 3×10⁻⁹).

**Where the drive comes from.**
- The slowing-down distribution grows only through its loss cone. The same distribution without the cone is stable at every point (Gardner).
- The shell grows through its speed inversion below v_b as well.
- Many slowing-down maxima sit at the scan's edge, k⊥ρ_D = 10, so shorter-wavelength (ion Bernstein) growth probably continues beyond it.

**Who absorbs.** The split depends on the harmonic and the root:
- On the slowing-down at 3 T, the fastest modes at n = 2–4 put 100% of the absorbed power on electrons.
- Separate, weaker roots at n = 1 and 3 (k⊥ρ_D = 10, ω/Ω_α ≈ 1.022 and 3.065) put 99% on deuterons.
- Counting all growing roots at 3 T, T_e = 30 keV and fraction 0.01, electrons take more than 30% in 7 of 31 ring roots, 12 of 21 shell roots and 8 of 11 slowing-down roots.

## B3 · Self-channelled helium exit: stage 1 passes

B3's kill line is "no harmonic has net growth after deuteron and electron damping". It is not met: there is net growth at every harmonic 1–4, for every distribution, at both T_e and both alpha fractions. γ/Ω_α reaches 8×10⁻² for the ring, 4×10⁻² for the shell and 5×10⁻⁴ for the slowing-down.

T-355 found a pitch-only ceiling of 67.5% at 3 T against the 70% B3 needs, with escape requiring pitch change or parallel work. Many growing modes sit below their harmonic, ω < nΩ_α, and these supply exactly that.
- On the quasilinear path dK∥/dK⊥ = (ω − nΩ_α)/(nΩ_α), so K∥ grows by ε = 0.03–0.07 of the K⊥ drained. The values: shell n = 2, 3, 4 give ε = 0.070, 0.031, 0.040; slowing-down n = 3, 4 give 0.063, 0.044.
- On a single first-order path to the T-291 exit (K∥ 371 keV at 0.4 MeV), this lowers the birth K∥ needed to (371 − 3,491ε)/(1 − ε) keV. The isotropic fraction then becomes 72% (ε 0.031), 75% (0.044) and 79% (0.063), against 70%. This is my arithmetic. One mode cannot keep an alpha resonant along the whole path, so a spectrum is needed.

The follow-up row is therefore earned. It is the first check of [R180](../records/LAB_RECORD.md).

## D2 · Deuteron receiver: the local mark is met; where the energy lands is not shown

The mark asks for an accessible (growing) mode with ≥ 50% of absorbed power on D + T, ≤ 30% on electrons, a damping length ≥ 0.14 m and an exit at ≥ 0.4 MeV. Modes meeting all four exist at 3 T on both physical distributions:

| Distribution, T_e 30 | Mode (ω/Ω_α, k⊥ρ_D, k∥) | γ/Ω_α | fuel / e | Damping length | Exit | Fuel uptake / alpha drive, locally |
|---|---|---|---|---|---|---|
| slowing-down, n = 1 | 1.0218, 10, 0.542 | 1.4e-5 | 0.99 / 0.008 | 4.1×10⁶ m | 0.80 MeV | 4×10⁻⁵ |
| slowing-down, n = 3 | 3.0646, 10, 1.627 | 3.9e-5 | 0.99 / 0.007 | 9.5×10⁵ m | 0.78 MeV | 6×10⁻⁵ |
| shell, n = 3 | 2.9073, 1, 1.627 | 8.2e-3 | 0.97 / 0.03 | 1.4×10⁵ m | 1.60 MeV | 1×10⁻⁵ |
| shell, n = 4 | 3.9138, 1.47, 2.170 | 1.3e-3 | 1.00 / 0.00 | 9.4 m | 0.78 MeV | 0.27 |

T_e = 24 keV gives the same rows within 15%.

On the literal mark D2 passes. Seat D's fail line, "electrons > 50% at every bridging k∥", is not reached.

What the local solve cannot show is delivery. On the slowing-down the fuel takes 4–6×10⁻⁵ of what the alphas put in, at the alpha's own location; damping lengths are 10⁵–10⁶ m and the growth is weak. The gain-10 lengths are 129–403 m, along a mostly parallel group velocity of 0.6–0.7×10⁶ m/s. The energy goes wherever the wave damps on its path. The seat's bet is the D resonance 0.64% higher in B, outside a uniform-field model. Electrons win wherever the mode reaches k⊥ρ_D ≈ 2 at k∥ ≈ 2–3 m⁻¹, and those modes grow 7–36× faster.

Only the shell, which is not a steady state, gives a local fuel absorber (n = 4, 9.4 m, uptake 0.27).

## C2 · Reverse-channelled hot-electron receiver: fails on the physical distribution

The wave mark asks for η_e ≥ 0.75 with γ/Ω_α ≥ 10⁻³, or a convective gain ≥ 10.

| Distribution | Result |
|---|---|
| Ring and shell (upper cases) | Met. Ring n = 2–4 with η_e 0.75–0.995 at γ 1.2–5.5×10⁻³ (reactive). Shell n = 4 with η_e 0.969 at γ 6.3×10⁻³, kinetic, gain-10 length 18 m. The cut-at-c electron term gives 0.73–0.996 against Jüttner's 0.75–0.99. |
| Slowing-down, the steady alpha population (the mark's case) | Not met. Every growing mode is electron-absorbed (η_e ≈ 1.00), but γ/Ω_α ≤ 5.5×10⁻⁵, 18× under 10⁻³. Gain 10 needs ≥ 132 m of uniform path, against T-285's 300 m cell in which B and the alpha distribution change. At an alpha fraction of 0.005, n = 2 is stable. |

The "L passes with computed coverage" part is not computed here.
- A local dispersion solve gives η_e, not the fraction f of retained alpha power the receiver diverts.
- T-350 leaves C2 open only at κ ≤ 0.07–0.23, with f = 1.
- At the η_e ≈ 0.97–1.0 found here, T-350's table would allow κ up to about 0.45–0.5 at f = 1. Its f thresholds at κ = 0 (0.76 at η 0.80, 0.67 at 0.85) fall as η rises, but f itself needs a path calculation.

## Forecast (chair, D45), scored on the side each probability leans

| Forecast | Prob. | Result | Score |
|---|---|---|---|
| Ring gives net growth at some harmonic at 3 T | 50% | Yes, at all four (γ/Ω_α to 8×10⁻²) | no lean, not scored |
| Shell or slowing-down does | 20% | Yes, both, at all four harmonics | MISS |
| D2's full mark is met | 6% | Met on the literal local mark (slowing-down n = 1, 3; shell n = 3, 4) | MISS |
| Where a mode grows, electrons take > 30% of absorbed power at T_e 30 | 60% | The fastest mode of each physical distribution: shell 0.99, slowing-down 1.00; ring 0.10 | HIT (2 of 3; 27 of 63 growing roots overall) |
| C2's mark is met | 3% | Not met on the slowing-down; coverage not computed | HIT |

Two scored hits, two misses. Calibration lines are in [notes/forecast_calibration.md](../notes/forecast_calibration.md).

## Limits

- Local, uniform-B, infinite homogeneous plasma; no mirror gradient, no radial profile, no ray path.
- Temporal growth at real k, with linear theory only (no saturation or quasilinear relaxation).
- Alpha distributions are model shapes. The loss-cone edge width is a choice; the sensitivity is stated above.
- Many slowing-down maxima sit at k⊥ρ_D = 10, the scan's upper edge.
- The B3 ceiling arithmetic is first-order and single-path.
