# Stage 3A′ S3b — Do the Single-Crossing Kicks Add Up? Fuel Ions Followed Through 80 Crossings (supporting record for `F-001` §6.5)

**Question (Gate G6b).** S3 showed that a thermal ion crossing the wave layer once gains on average `⟨ΔK⟩ ∝ E⁴` at the second-order resonance `2ω = jΩ_s` ([`stage3a_s3_testparticle.md`](./stage3a_s3_testparticle.md)). A confined ion comes back every half bounce. If it remembers the wave phase, the next crossing can take the energy back and nothing is heated. This record answers whether the heating survives many crossings, how sharp the resonance is, and what happens when several waves share the power.

| Statement | Status |
|---|---|
| Without collisions, above a threshold amplitude, the energy spread of the ions grows linearly at the single-crossing rate for 80 crossings (heating retained `0.9–1.1`); the mean energy gain is measured directly at `a = 1/2` | `VERIFIED` |
| Without collisions, below the threshold, most of the single-crossing heating is handed back (retained `0.0–0.15`); ion by ion the transition sits at a standard-map parameter of 3 in all four cases | `VERIFIED` |
| A deflection between crossings 3–19 times smaller than the Coulomb one restores the full rate at every amplitude (`0.99 ± 0.03` over 24 runs): in a real plasma the threshold does not limit the heating | `VERIFIED` (control up to `10⁻³` rad per crossing) |
| The single-crossing resonance has no knife edge: for boron the heating stays above half its nominal value over a band of `3.5–5×10⁻³` in frequency that includes frequencies *below* the half harmonic at the midplane | `VERIFIED` |
| Two waves of the same branch sharing the power heat the ions `1.44–1.50` times as much as one wave of that power, not half as much (they beat at the sum frequency) | `VERIFIED` for two waves; `2 − 1/N` for `N` waves is an extrapolation |
| With the loss cone empty, the heating that goes with the energy diffusion of the confined ions (the bulk term) is `0.85–0.89` (boron) and `0.58–0.76` (protons) of the S3 value | `VERIFIED` (first-crossing kicks by pitch class) |
| At mirror ratio 2 the edge of the loss cone takes back half of that for protons at `L = 5 m` and all of it at `10 m`: net heating over the bulk term `0.50 ± 0.25` and `−0.05 ± 0.26`. At mirror ratio 5 boron keeps all of it (`1.13 ± 0.18`, `1.10 ± 0.18`) | `VERIFIED` (mean first-crossing kick of the confined class at five amplitudes; model from the fitted kick `0.47–0.50`, `−0.02`, `1.00`; §3.5; raised by Neon in Council 6) |
| The dependence of the kick on the gyroradius follows second-order perturbation theory (`G_j(k_⊥ρ)`, §3.6) | `VERIFIED` (rank correlation with the measured kick by velocity sample 0.99 for boron, 0.83–0.93 for protons) |
| The test ions feel the prescribed wave only. The plasma's own field at the beat `(2ω, 2k_⊥)` cancels part of the kick: ion sink about 0.45–0.50 (boron) and 0.68 (protons) of the test-particle value | `HYPOTHESIS` (uniform-field estimate, §3.6; raised by Astra in Council 6) |
| Ion : electron power ratio at the amplitude the alpha power calls for, net heating of confined ions: 17 (boron) and 11 (protons) at `L = 5 m`, 141 and 0 at `L = 10 m`; with the estimate of the row above 11.5, 9.0, 94 and 0 | `PRELIMINARY` (arithmetic on the verified numbers, under the assumptions of §5) |
| The wave flattens the distribution of the ions it heats: 30% of the boron heating and half of the proton heating at 5 m lost at full alpha power | `HYPOTHESIS` (local estimate, §4) |
| Gate G6b | **Passed conditionally by one case of four, the boron branch at `L = 10 m`.** Boron at 5 m and the proton branch at mirror ratio 2 (both lengths) do not pass. Verdict and conditions: `records/COUNCIL_LEDGER.md`, Council 6 outcome |

Files: `src/opentrap/multibounce.py`, `scripts/check_multibounce_reference.py` → `findings/stage3a_multibounce_reference_checks.json`, `scripts/analyse_stage3a_multibounce.py` → `findings/stage3a_multibounce_reading.json`, `scripts/run_stage3a_multibounce_collisions.py` → `findings/stage3a_multibounce_collisions.json`, `scripts/run_stage3a_twomode.py` → `findings/stage3a_multibounce_twomode.json`, `scripts/estimate_stage3a_dressing.py` → `findings/stage3a_dressing_estimate.json`, `scripts/tabulate_branch_drive_ratios.py` → `findings/stage3a_branch_drive_ratios.json` (Fable); `scripts/run_stage3a_multibounce.py` → `findings/stage3a_multibounce.json` (Opus, to Fable's specification; runs by Fable on the graphics card). Raw per-ion histories: `findings_raw/stage3a_multibounce_raw/` (not in git; regenerate with the driver).

## 1. Method

Same model as S3 Part B: non-relativistic ions in the paraxial mirror `B = B₀(−xz/L², −yz/L², 1 + z²/L²)` and the prescribed wave `φ = (E₀/k_⊥) ψ(z) cos(k_⊥x + θ₀ − ωt)`, `ψ = exp(−z²/4σ_z²)` cut off at `7σ_z`; frequency, `k_⊥` and `σ_z` of the global mode; `a = E₀/E₀,sat`. No particle noise, no back-reaction on the wave.

- **Ions.** One-way flux-weighted Maxwellian at `T = 300 keV`, pitch `0.25 ≤ p = v_∥/v_⊥ ≤ 2` at the midplane (74% of the flux; turning points at `z = pL`, outside the wave layer), guiding centres on the axis. 256 velocity samples (Sobol) × 16 phases = 4096 ions per amplitude, the same ions at every amplitude. Each ion is followed through `M = 80` crossings; its energy is recorded each time it leaves the layer.
- **Integrator.** Boris with the rotation angle made exact (`tan(ΩΔt/2)` in place of `ΩΔt/2`), 140 steps per proton period for boron and 280 for protons. Plain Boris gyrates slow by `(ΩΔt)²/12`; over a half bounce that shifts the resonant phase `jφ − 2ωt` by more than a radian, so individual ions come out wrong after two crossings (§2). NVIDIA Warp, double precision; `1.0–1.5×10⁹` ion-steps per second on the RTX 4060 Ti, 30 times one processor core.
- **Measure.** `D_m = ⟨(K_m − K₀)²⟩ / (m ⟨(K₁ − K₀)²⟩)` is 1 for independent kicks. The heating that survives is the late slope `D_late = [Var(80) − Var(40)] / (40 Var₁)`: by the identity `⟨exp(−ΔK/T)⟩ = 1` the mean gain per crossing is the slope of the spread divided by `2T`. `D_late = 1` means the full single-crossing heating rate, 0 means none. Standard errors are computed over velocity samples.
- **Campaign.** Four cases (`B5`: boron, `2ω = 11Ω_B`; `P7`: protons, `2ω = 7Ω_p`; `L = 5` and `10 m`), nine amplitudes `a = 1/128 … 1/2`; controls in the same batches: half the time step (three amplitudes), twin ions displaced by `10⁻⁷` rad (four amplitudes), field raised by 1% (`a = 1/4`); a single-crossing scan over eleven field offsets from −1% to +2%. `3.35×10¹²` ion-steps in 85 minutes.

## 2. Verification

- **Without the wave:** energy conserved to `3×10⁻¹³` over the run, half-bounce time within `9×10⁻⁶` of `πL/v_⊥`, turning point within `10⁻¹⁰` of `z = pL`.
- **One crossing against S3:** with plain Boris the kernel reproduces Neon's verified `run_part_b` ion by ion to `6×10⁻⁶` of the rms kick.
- **Independent integration through the turning points** (adaptive 8th-order Runge–Kutta, tolerance `10⁻¹¹`, separate code; `stage3a_multibounce_reference_checks.json`). Difference per ion in `K_m − K₀`, as a fraction of the rms single-crossing kick:

| Case | Steps per proton period | Exact angle, crossings 1 → 4 | Plain Boris, crossings 1 → 4 |
|---|---|---|---|
| `B5-L5`, `a = 1/64`, 64 ions | 140 | `2×10⁻⁴ → 8×10⁻⁴` | `0.12 → 3.3` |
| | 280 | `7×10⁻⁵ → 3×10⁻⁴` | `0.03 → 1.1` |
| `P7-L5`, `a = 1/32`, 64 ions | 280 | `2×10⁻⁴ → 4×10⁻³` | `0.07 → 1.9` |
| | 1120 | up to `5×10⁻⁴` | |
| `B5-L10`, `a = 1/128`, 32 ions, 3 crossings | 140 | `2×10⁻⁴ → 8×10⁻⁴` | `0.20 → 3.1` |

- **Half the time step, same ions, 80 crossings:** the rms first kick agrees to `1×10⁻⁴`; `D₈₀` agrees within the standard errors at all twelve points, e.g. `P7-L5`: `0.23 ± 0.05` against `0.21 ± 0.05` (`a = 1/32`), `0.97 ± 0.06` against `1.00 ± 0.10` (`a = 1/8`); `B5-L10`: `0.38 ± 0.12` against `0.45 ± 0.15`, `1.04 ± 0.20` against `1.02 ± 0.13`. Above the threshold the motion is chaotic, so only the statistics can converge; they do.
- **Exact identity after 80 crossings:** `⟨exp(−(K₈₀ − K₀)/T)⟩ = 0.9995 … 1.0029` in 35 of the 36 runs and `0.989` in the last (`B5-L10`, `a = 1/2`, where the spread reaches `0.6 T` and the average is carried by few ions).
- **Mean gain measured directly** where it stands above the noise (`a = 1/2`, 80 crossings), against half the variance over `T`: `P7-L5` `(1.86 ± 0.51)×10⁻² T` against `2.20×10⁻² T`; `B5-L5` `(7.8 ± 1.2)×10⁻²` against `9.5×10⁻²`; `P7-L10` `(2.32 ± 0.56)×10⁻²` against `2.51×10⁻²`; `B5-L10` `(15.7 ± 1.8)×10⁻²` against `18.7×10⁻²`.
- **Processor against graphics card:** `K_m − K₀` agrees to `6×10⁻⁹ … 2×10⁻⁵` of the rms kick over three crossings with scattering on, with identical step counts.
- **Code review (Sol, one pass) and control.** No finding changes a number. Four defects were fixed (commit `2144f6b`): twin ions paired by position, which breaks if chunks are merged (they were not); the random shift of the phase lattice covered one lattice cell instead of the whole period (the lattice integrates the resonant harmonic exactly either way); random streams keyed by position in the batch; the series coefficients of the rotation angle divided in single precision (relative angle error `4×10⁻¹¹`). The campaign ran before these fixes, with the kernel of commit `0e2e478` (whose second-wave option is inactive in it). Control with the fixed code: the same first 64 velocity samples, new phases, five amplitudes in each case. The first-crossing variance on the same samples agrees to four decimals in all 20 comparisons; the difference in `D_late` from the campaign on the same samples, in units of its standard error, has mean `−0.18`, rms `0.97` and largest value `2.3` (`metadata.control_after_review_fixes` in the reading file).
- **Analytic benchmark of the kick.** Second-order perturbation theory in a uniform field gives the resonant coupling `G_j(k_⊥ρ)` of §3.6. Its square reproduces the dependence of the measured first-crossing kick variance on the gyroradius, velocity sample by velocity sample (256 samples per case): rank correlation 0.99 (boron), 0.93 and 0.83 (protons); in eight bins of `k_⊥ρ` the two differ by at most 0.08 of the mean for boron and 0.16 for protons (`cases.<case>.benchmark` in `stage3a_dressing_estimate.json`). The absolute size is not compared (it needs the resonance-crossing integral in the mirror).
- **Tests:** `tests/test_multibounce.py` (13), `tests/test_multibounce_driver.py` (5), `tests/test_multibounce_analysis.py` (7), `tests/test_dressing_estimate.py` (6), `tests/test_branch_drive_ratios.py` (1).

## 3. Results

### 3.1 Persistence without collisions

Share of the single-crossing heating rate that persists (`D_late`, ± standard error):

| `a` | `P7-L5` | `B5-L5` | `P7-L10` | `B5-L10` |
|---|---|---|---|---|
| 1/128 | `0.09 ± 0.07` | `0.11 ± 0.07` | `0.00 ± 0.01` | `−0.15 ± 0.14` |
| 1/32 | `0.15 ± 0.02` | `0.04 ± 0.01` | `0.82 ± 0.10` | `0.52 ± 0.10` |
| 3/64 | `0.55 ± 0.07` | `0.24 ± 0.06` | `0.91 ± 0.07` | `1.05 ± 0.12` |
| 1/16 | `1.04 ± 0.23` | `0.90 ± 0.32` | `1.10 ± 0.08` | `1.35 ± 0.23` |
| 3/32 | `0.98 ± 0.11` | `1.35 ± 0.21` | `1.03 ± 0.06` | `1.03 ± 0.15` |
| 1/8 | `0.97 ± 0.07` | `1.40 ± 0.26` | `1.02 ± 0.06` | `0.95 ± 0.11` |
| 3/16 | `1.04 ± 0.07` | `0.95 ± 0.06` | `1.01 ± 0.06` | `1.01 ± 0.09` |
| 1/4 | `1.02 ± 0.06` | `0.99 ± 0.09` | `1.02 ± 0.06` | `0.97 ± 0.12` |
| 1/2 | `0.87 ± 0.07` | `1.08 ± 0.16` | `0.78 ± 0.07` | `0.83 ± 0.14` |
| half retained at | `a = 0.044` | `a = 0.053` | `a = 0.018` | `a = 0.029` |
| S3 estimate | `0.048` | `0.021` | `0.032` | `0.012` |
| amplitude that carries all the alpha power (§4) | `0.11` | `0.16` | `0.14` | `0.15` |

The same ions sorted by their own standard-map parameter `K = |dΔΦ/dK| ×` kick amplitude (phase slip between crossings per unit energy times the kick of that velocity sample), all amplitudes pooled, `D₈₀`:

| Map parameter | `P7-L5` | `B5-L5` | `P7-L10` | `B5-L10` |
|---|---|---|---|---|
| 0–0.3 | 0.16 | 0.12 | 0.06 | 0.05 |
| 0.3–1 | 0.04 | 0.03 | 0.03 | 0.03 |
| 1–3 | 0.16 | 0.15 | 0.17 | 0.23 |
| 3–10 | 1.20 | 1.32 | 1.23 | 1.23 |
| 10–30 | 1.07 | 1.21 | 1.10 | 1.10 |
| above 30 | 0.95 | 1.01 | 0.96 | 0.95 |

- Above the threshold the spread grows linearly from the first crossings to the last, successive kicks are uncorrelated (lag-1 correlation `|r| < 0.02`) and twin ions separate exponentially, by `e^0.25 … e^1.1` per crossing at `a = 1/16`, `e^1.2 … e^2.4` at `1/8` and `e^2.7 … e^3.8` at `1/4`. Below it twins do not separate and the spread stops growing after 10–40 crossings.
- Values above 1 are within two standard errors of 1 and are not credited: the gate arithmetic caps `D_late` at 1. Between 3 and 30 in the map parameter the pooled values of 1.1–1.3 are the known overshoot of the standard map just above its threshold.
- At `a = 1/2` the cases fall to `0.8–0.9`: after 80 crossings the spread is a quarter to a half of the temperature and the kick is no longer independent of the energy gained. The operating amplitudes are three to four times lower.
- **Outcome of the estimate registered before the run.** Right in kind (bounded below, linear at the single-crossing rate above, operating amplitudes above threshold in all four cases), and right for protons at 5 m. Too low by 2.4–2.5 for boron and too high by 1.8 for protons at 10 m. The estimate put the threshold at overlap of neighbouring resonances with an ensemble-average kick; diffusion at the full rate needs a map parameter near 3, and the kick differs strongly from ion to ion.
- **The +1% field control is not a null in the mirror.** At `a = 1/4` the detuned rms kick is 11 and 79 times smaller for boron and only 1.3–1.5 times smaller for protons, whose resonance is about 1% wide in field (§3.3); it accumulates all the same (`D₈₀ = 0.7–1.1`).

### 3.2 With collisions

The resonant phase advances by thousands of radians per half bounce, so a deflection of `10⁻⁴` rad changes it by about a radian. Coulomb scattering turns the velocity during one half bounce by `3.2×10⁻³` rad (protons, 5 m), `4.6×10⁻³` (protons, 10 m), `1.3×10⁻²` and `1.9×10⁻²` rad (boron). `D_late` with a random turn of standard deviation `σ` after each crossing (energy unchanged; 1024 ions, 80 crossings):

| Case | `a` | `σ = 0` | `10⁻⁵` | `10⁻⁴` | `10⁻³` rad |
|---|---|---|---|---|---|
| `P7-L5` | 1/128 | −0.01 | 0.70 | 0.98 | 1.05 |
| | 1/32 | 0.24 | 0.21 | 0.69 | 0.78 |
| | 1/16 | 0.52 | 0.71 | 0.80 | 0.98 |
| `B5-L5` | 1/128 | 0.14 | 0.46 | 1.15 | 0.73 |
| | 1/32 | 0.01 | 0.05 | 0.56 | 0.89 |
| | 1/16 | 0.60 | 0.48 | 0.81 | 0.75 |
| `P7-L10` | 1/128 | −0.02 | 0.55 | 0.84 | 0.86 |
| | 1/32 | 0.97 | 0.74 | 0.89 | 1.04 |
| | 1/16 | 0.82 | 0.89 | 1.07 | 1.05 |
| `B5-L10` | 1/128 | −0.03 | 0.25 | 1.04 | 1.01 |
| | 1/32 | 0.56 | 0.41 | 0.71 | 1.01 |
| | 1/16 | 1.90 | 1.38 | 1.06 | 1.06 |

Standard errors are `0.07–0.27` at `σ ≥ 10⁻⁴` and up to `0.7` in the cells at the threshold without collisions. Averaged over the twelve rows the retained share rises from `0.47` (`σ = 0`) through `0.57` and `0.88` to `0.93 ± 0.04` at `10⁻³` rad. The same control run before the review fixes, with other phases and other random turns (commit `0e2e478`), gave `0.51`, `0.56`, `0.79` and `1.04 ± 0.05`. Together the 24 runs at `10⁻³` rad give `0.99 ± 0.03`. That deflection is 3–19 times below the Coulomb value, so with real collisions the ion heating is `c_ion a⁴` at all amplitudes and the collisionless threshold of §3.1 is not a limit.

### 3.3 Width of the resonance

Single-crossing kick variance relative to the nominal mode, against a field offset (raising the field by `x` lowers the offset `δ = 2ω/(jΩ_s) − 1` of the mode from the half harmonic by `x`):

| Field offset | −1% | −0.5% | −0.2% | −0.1% | 0 | +0.1% | +0.2% | +0.3% | +0.5% | +1% | +2% |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `B5-L5` (`δ = 1.95×10⁻³`) | 0.001 | 0.029 | 0.25 | 0.52 | 1 | 1.38 | 1.28 | 0.88 | 0.27 | 0.012 | 0.0001 |
| `B5-L10` (`1.34×10⁻³`) | 0.000 | 0.004 | 0.10 | 0.32 | 1 | 1.55 | 0.96 | 0.38 | 0.050 | 0.0005 | 0 |
| `P7-L5` (`4.68×10⁻³`) | 0.057 | 0.22 | 0.54 | 0.73 | 1 | 1.38 | 1.85 | 2.27 | 2.31 | 0.63 | 0.041 |
| `P7-L10` (`4.44×10⁻³`) | 0.006 | 0.077 | 0.35 | 0.59 | 1 | 1.74 | 3.13 | 5.30 | 5.28 | 0.43 | 0.004 |

- **No knife edge.** For boron at 5 m the heating stays above half its nominal value for `δ` between about `−2×10⁻³` and `+3×10⁻³` (`−1.5×10⁻³` to `+2×10⁻³` at 10 m). At `δ = −1×10⁻³` no point in the trap satisfies `2ω = 11Ω_B` and the heating is still 0.88 of nominal: the ion spends long enough near the midplane for the near-resonance to act. The S3 concern that the layer "exists only while the frequency stays above `5.5 Ω_B` at the midplane" is withdrawn.
- **Where the offset comes from.** `δ` is the sum of the mode's offset from the alpha harmonic and a part fixed by nuclear masses: for boron `+1.73×10⁻³ + 2.2×10⁻⁴` at 5 m and `+1.12×10⁻³ + 2.2×10⁻⁴` at 10 m (`10 Ω_α = 11.002 Ω_B`), for protons `−2.2×10⁻³ + 6.9×10⁻³` and `−2.4×10⁻³ + 6.9×10⁻³` (`14 Ω_α = 7.048 Ω_p`). The boron mode sits at 0.64–0.72 of its peak. The proton mode sits on the far shoulder (0.19–0.43 of the peak): the proton result leans on the tail of the assumed wave profile, as stated in S3, and would be 2–5 times stronger if the mode were `3–5×10⁻³` lower in frequency.

### 3.4 Two waves sharing the power

A single wave of amplitude `a` drives the ion at `2ω` with strength `a²`. Two waves of amplitude `a/√2` drive it at `2ω₁` and `2ω₂` with strength `a²/2` each, and at `ω₁ + ω₂` with strength `2·(a/√2)² = a²`. With independent phases the variances add: `¼ + ¼ + 1 = 1.5` times the single wave when the three resonances are equally strong, and `2 − 1/N` for `N` equal waves. Measured (single crossing, total power as one wave of `a = 1/8`, 4096 ions, the same ions in every run; kick variance relative to one wave; the prediction is `¼Var(ω₁) + ¼Var(ω₂) + Var((ω₁+ω₂)/2)` from three single-wave runs):

| Separation `(ω₂ − ω₁)/ω` | `P7-L5` | `B5-L5` | `P7-L10` | `B5-L10` | Without the beat |
|---|---|---|---|---|---|
| `+1×10⁻⁴` | `1.47 ± 0.04` (1.48) | `1.47 ± 0.06` (1.43) | `1.44 ± 0.04` (1.43) | `1.50 ± 0.10` (1.42) | 0.47–0.49 |
| `+3×10⁻⁴` | `1.44 ± 0.05` (1.44) | `1.41 ± 0.05` (1.36) | `1.36 ± 0.05` (1.37) | `1.34 ± 0.08` (1.27) | 0.43–0.48 |
| `+1×10⁻³` | `1.30 ± 0.04` (1.30) | `1.17 ± 0.07` (1.14) | `1.13 ± 0.04` (1.18) | `0.96 ± 0.07` (0.91) | 0.33–0.43 |
| `+3×10⁻³` | `1.00 ± 0.04` (0.95) | `0.61 ± 0.05` (0.64) | `0.76 ± 0.04` (0.76) | `0.45 ± 0.04` (0.44) | 0.26–0.35 |
| `−1×10⁻³` | `1.78 ± 0.07` (1.80) | `1.81 ± 0.10` (1.84) | `2.06 ± 0.08` (1.97) | `1.97 ± 0.16` (2.07) | 0.60–0.70 |
| `−3×10⁻³` | `2.60 ± 0.16` (2.46) | `1.98 ± 0.12` (1.87) | `3.68 ± 0.26` (3.97) | `1.80 ± 0.10` (1.63) | 0.34–1.60 |
| `+3×10⁻⁴`, `k₂/k₁ = 0.9` | `1.32 ± 0.05` | `1.05 ± 0.05` | `1.27 ± 0.05` | `1.02 ± 0.09` | 0.37–0.47 |
| `+3×10⁻⁴`, `k₂/k₁ = 1.1` | `1.34 ± 0.05` | `1.54 ± 0.09` | `1.25 ± 0.05` | `1.42 ± 0.09` | 0.45–0.54 |

- Predicted values in brackets; the measurement follows them at every separation and never falls to the value without the beat. Sharing the power among waves of the same branch does not cost a factor `1/N`; within the resonance width it gains up to a factor 2 in heating, `√2` in the ion : electron ratio. The S3 limit "with `N` modes the ratio per mode falls as `1/√N`" is withdrawn for waves of one branch.
- Power that goes to a branch without an ion resonance is still lost to electrons. Sum frequencies of two different branches reach a boron resonance only if the two alpha harmonic numbers add to a multiple of 10 (`5 + 5`; no other pair among the unstable branches), and a proton resonance only at `b = 1.007`, three `σ_z` from the midplane.
- **Many crossings without collisions, one wave against two** (separation `3×10⁻⁴`, 1024 ions): a second wave raises the retained share below the threshold at 5 m (`a = 1/32`: `0.24 ± 0.07 → 0.65 ± 0.12` for protons, `0.01 ± 0.03 → 0.25 ± 0.08` for boron) and changes nothing measurable at 10 m or at `a = 1/128`, where both stay near zero. It lowers the collisionless threshold a little; it does not remove it.

### 3.5 Confined ions only, and the edge of the loss cone

S3 filled the loss cone. Two things change when it is empty.

**The bulk term.** With the first-crossing kicks sorted by pitch (`a = 1/8`), half the kick variance over `T`, and the same conversion to power as in S3:

| Case | Mirror ratio, confined pitch | `c_ion` in the sampled pitch range `[W/m² per a⁴]` | of which confined (bulk term) | S3 value (loss cone filled) | bulk / S3 |
|---|---|---|---|---|---|
| `B5-L5` | 5, `p ≤ 2` | `(1.31 ± 0.20)×10¹⁰` | all | `1.54×10¹⁰` | 0.85 |
| `B5-L10` | 5, `p ≤ 2` | `(3.10 ± 0.46)×10¹⁰` | all | `3.49×10¹⁰` | 0.89 |
| `P7-L5` | 2, `p ≤ 1` | `(6.13 ± 0.45)×10¹⁰` | `(4.79 ± 0.47)×10¹⁰` | `6.30×10¹⁰` | 0.76 |
| `P7-L10` | 2, `p ≤ 1` | `(7.53 ± 0.56)×10¹⁰` | `(4.45 ± 0.52)×10¹⁰` | `7.74×10¹⁰` | 0.58 |

The sampled range leaves out `p < 0.25` (6% of the flux, confined, turning points near the wave layer). Within the confined proton class the persistence is the same as in §3.1 (`P7-L5`: `0.33 ± 0.07` at `a = 3/64`, `0.96–1.09` from `1/16` to `1/4`; `P7-L10`: `0.44 ± 0.08` at `1/32`, `0.89–1.15` from `3/64` to `1/4`).

**The boundary term.** Half the variance over `T` is the mean energy gain only for a full Maxwellian. The kick changes `K_⊥` at fixed `K_∥`, so the mean gain of an ion is `∂D̃/∂K_⊥` with `D̃ = ⟨ΔK²⟩/2`. Integrated over the confined class `K_⊥ ≥ K_lc = K_∥/(R − 1)` this gives the bulk term `(1/T)∫ f_M D̃` minus a term on the boundary, `∫ dK_∥ f_M(K_lc, K_∥) D̃(K_lc, K_∥)`: ions just inside the boundary are pushed across it and are not replaced from the empty side. An empty loss cone is a positive slope of the distribution, and the wave takes energy from it. Neon raised this in Council 6 from the pitch-class numbers; the chair's version of this record had used the bulk term alone.

Measured directly as the mean first-crossing kick of the class, averaged over the 16 phases, against half its kick variance over `T` (the ratio is 1 without a boundary term; `confined_ions.net` in the reading file):

| Case | Confined class | Ions inside the loss cone (`1 < p ≤ 2`) | Whole sampled range | Model from the fitted kick |
|---|---|---|---|---|
| `B5-L5` | `1.13 ± 0.18` | (none sampled) | `1.13 ± 0.18` | 1.00 |
| `B5-L10` | `1.10 ± 0.18` | (none sampled) | `1.10 ± 0.18` | 1.00 |
| `P7-L5` | `0.50 ± 0.25` | `2.57 ± 0.38` | `0.95 ± 0.22` | 0.47 (0.50 with `p < 0.25` included) |
| `P7-L10` | `−0.05 ± 0.26` | `2.15 ± 0.36` | `0.85 ± 0.22` | −0.02 (−0.02) |

- The ratio does not depend on the amplitude (`a = 1/16` to `1/4`: `0.499–0.508` and `−0.053` to `−0.035`), as it should for a property of the kick pattern. The whole sampled range is consistent with 1, which is the identity for a full Maxwellian; the ions in the loss cone gain more than twice their bulk share, the mirror image of what the confined class loses.
- The model fits the measured kick variance by velocity sample as `G_j²(k_⊥ρ)` times a smooth function of `K_∥` and evaluates the two integrals (`loss_cone_model` in `stage3a_dressing_estimate.json`; fit residual 0.25 and 0.53 in the logarithm for the two proton cases, so it supports the measurement and does not sharpen it).
- After 80 crossings at `a = 1/2` the confined proton class at 10 m shows the same: mean gain `(−0.10 ± 0.64)×10⁻² T` against half the variance `2.17×10⁻² T`, while the class inside the loss cone gains `(5.9 ± 0.9)×10⁻² T` against `3.0×10⁻² T`. At 5 m: `(1.2 ± 0.8)×10⁻² T` against `2.7×10⁻² T` (confined) and `(2.9 ± 0.6)×10⁻² T` against `1.5×10⁻² T` (loss cone) (`confined_ions.net.after_many_crossings_a_1_2`).
- Why protons and not boron: the proton branch lives at mirror ratio 2 (loss cone at `p > 1`, inside the range where the kick is strong, and more so at 10 m, where more of the kick sits at high pitch); the boron branch at mirror ratio 5 (`p > 2`), where the kick has died away. The model gives a boundary term of `2×10⁻⁴` of the total for boron.
- **Net coefficients used for the gate:** `1.31×10¹⁰` (`B5-L5`), `3.10×10¹⁰` (`B5-L10`), `2.41×10¹⁰` (`P7-L5`, 0.50 of the bulk term), **0** (`P7-L10`) `W/m² per a⁴`. For the proton branch at 10 m the measurement cannot tell zero from a few percent of the bulk term; a merit of 0.35 would need 0.02 with all the column's alpha power and 0.04 with half on the test-particle coefficient (`confined_ions.net.needed_for_merit_mark`), 0.03 and 0.06 with the estimate of §3.6 (`net_share_needed_for_merit_mark`).
- The ions pushed across the boundary leave through the mirror and take their energy with them. That wave-driven end loss of fuel ions is a cost of the proton branch at mirror ratio 2 that the ratios in §4 do not count.

### 3.6 The plasma's own field at the beat (estimate)

The test ions move in the prescribed wave alone. In a plasma the beat of the wave with itself also bunches the ions collectively, and that charge makes a field `φ₂` at `(2ω, 2k_⊥)`. It acts on every ion linearly, at the same resonance `2ω = jΩ_s` and at the same order `a²` as the second-order kick. The test particles give the direct term only. Astra raised this in Council 6; the estimate below is the chair's (`scripts/estimate_stage3a_dressing.py`, uniform field, Maxwellian, the beat's own axial spectrum).

- **Bare coupling.** For an ion in `φ₁ cos(k_⊥x − ωt)` the resonant second-order term is `G_j(z) cos(2k_⊥X + jφ − 2ωt)`, `z = k_⊥ρ`, with `G_j(z) = (1/z) Σ_{n+m=j} [m J_n′ J_m − n J_n J_m′] / (n − ω/Ω_s)`. It matches the measured kick (§2). Half of the bare heating sits at `K_⊥ = 1.8–3.6 T` for boron and `0.6–1.5 T` for protons.
- **Linear coupling** of the same ion to `φ₂`: `J_j(2z)`. The response of the absorbing species at the beat is large: its resonant susceptibility is `|χ_res| = 36–99` (boron) and `15–34` (protons) against `7–12` and `0.1–0.8` for everything else in the dielectric function. The species therefore screens the part of the bare pattern that is proportional to `J_j(2z)` almost completely (`|1 − χ_res/ε| = 0.11–0.14` for boron, `≤ 0.01` for protons).
- **What is left** is the part of `G_j` that is not proportional to `J_j(2z)` over the Maxwellian. Their correlation is `ρ_c = 0.75` (boron) and `0.57` (protons), so the ion sink falls to `1 − ρ_c² ≈` **0.45 (boron) and 0.68 (protons)** of the test-particle value. For the boron branch `φ₂` also heats protons at their fifth harmonic (`2ω = 5.04 Ω_p`), which brings the fuel-ion total to 0.47–0.50.
- **No new electron sink of consequence.** Electrons can take power from `φ₂` only where its parallel phase velocity is below `c`, that is in `2×10⁻¹³` to `2×10⁻³` of the beat's parallel spectrum; the nonlinear ion : electron ratio of this channel is above 6000 in all four cases. `(2ω, 2k_⊥)` is far from a normal mode (`|ε| = 15–110`), so no second-harmonic wave is launched.

This is an estimate, not a calculation in the mirror: uniform field, one axial profile for `φ₂`, sources of `φ₂` other than the resonant bunching dropped (they enter at relative order `|ε − χ_res|/|χ_res|`, about 0.1 for boron). A self-consistent version with the test-particle kernel is the next calculation (S3c).

## 4. Reading for Gate G6b

Steady state: `c_e a² + g c_ion a⁴ = P_ch`, ion : electron `= g c_ion a² / c_e`, with the net `c_ion` of the confined ions (§3.5), full persistence (§3.2), `g = 1` for one wave, the measured `1.44–1.50` for two (§3.4), `2` for many (extrapolated). `P_ch` is the alpha power channelled through the branch per unit area of flux tube; fusion power density `0.86 MW/m³`. Ion : electron for one / two / many waves, test-particle coefficient:

| Channelled power | `B5-L5` | `P7-L5` | `B5-L10` | `P7-L10` |
|---|---|---|---|---|
| all alpha power of a column `2L` long | 17.3 / 21.1 / 24.7 | 11.0 / 13.5 / 15.8 | 141 / 173 / 200 | 0 |
| half | 12.1 / 14.8 / 17.3 | 7.7 / 9.4 / 11.0 | 100 / 122 / 141 | 0 |
| a fifth | 7.5 / 9.2 / 10.8 | 4.7 / 5.8 / 6.8 | 63 / 77 / 89 | 0 |
| a twentieth | 3.5 / 4.4 / 5.2 | 2.1 / 2.7 / 3.2 | 31 / 38 / 44 | 0 |

With the estimate of §3.6 (ion coefficient × 0.45 for boron, × 0.68 for protons), one wave, and the merit `M = (w r − 4.8)/(1 + r)` of the branch in brackets (`w = 0.54` for boron, 1 for protons; from `M_wave = f_p + 0.54 f_B − 4.8 f_e`; `gate_one_wave` in `stage3a_dressing_estimate.json`):

| Channelled power | `B5-L5` | `P7-L5` | `B5-L10` | `P7-L10` |
|---|---|---|---|---|
| all alpha power of a column `2L` long | 11.5 (+0.11) | 9.0 (+0.42) | **94 (+0.48)** | 0 |
| half | 8.0 (−0.05) | 6.2 (+0.20) | **67 (+0.46)** | 0 |
| a fifth | 4.9 (−0.37) | 3.8 (−0.22) | 42 (+0.42) | 0 |
| a twentieth | 2.2 (−1.12) | 1.7 (−1.17) | 21 (+0.29) | 0 |

- **Boron branch at `L = 10 m`.** A ratio of 20 needs the alpha power of 0.42 m of column (0.93 m with the estimate of §3.6), out of 20 m. The merit is nearly flat in the ratio once it is large: it is already 0.46 at half the power and cannot exceed 0.54. The mark `M ≥ 0.35` corresponds to a ratio of 27 for boron and 8 for protons.
- **Boron branch at `L = 5 m`.** A ratio of 20 needs 13 m of column (29 m with the estimate), out of 10 m. Several waves of the branch reach 21–25 on the test-particle coefficient and 14–16 with the estimate.
- **Proton branch at mirror ratio 2.** At 5 m: 11.0 (9.0 with the estimate), half of what the bulk term alone gave; a ratio of 20 needs 32 m of column (47 m). At 10 m there is no net heating of confined protons within the error (§3.5), where the bulk term alone had given 59.
- The amplitudes are `a = 0.11–0.16`: fields of about `3×10⁵ V/m` (boron branch) and `6–7×10⁵ V/m` (proton branch at 5 m).
- **Flattening of the heated ions (estimate).** The heating is concentrated: half of it goes to 5% of the boron ions (`K = 2.5–4.4 T`) or 15% of the protons (`K = 0.9–2.1 T` at 5 m). At the full-power amplitude the wave diffuses those ions in energy at `57 T²/s` (boron) and `5.0 T²/s` (protons, 5 m), against `80` and `3.1 T²/s` by collisions (`4K²ν_∥`, NRL slowing-down rates; an earlier version of this record had the collisional figure twice too high, found by Neon in Council 6). Where the two are comparable the distribution flattens and the local heating falls by `D_c/(D_c + D_w)`; weighted by the heating this keeps `0.70` of the boron sink and `0.51` of the proton sink at 5 m at full power, less of a loss at lower power (`confined_ions.concentration` in the reading file). Combined with §3.6, full power: **79 for boron at 10 m (merit +0.47)**, 9.5 for boron at 5 m, 6.3 for protons at 5 m (`dressed_and_flattened_full_power`). Pitch-angle scattering refills the heated classes from the side and works against the flattening; it is not in the estimate, and neither is the change of the distribution itself. A steady-state calculation with both is the Fokker–Planck step in the work plan.

## 5. Limits, and what could still kill it

1. **Prescribed wave**: Gaussian axial profile, plane wave across the field, fixed amplitude. The proton result depends on the profile three `σ_z` out; the boron result does not.
2. **Which branch gets the alpha power** is not computed (Gate G6c). The gate arithmetic assumes it goes to the branch with the ion resonance. The existing axial-mode results say this is the weakest assumption (`scripts/tabulate_branch_drive_ratios.py` → `stage3a_branch_drive_ratios.json`; single-branch model, 2% alpha inventory, fastest mode of each harmonic; ratio of resonant alpha drive to resonant electron damping):

   | Mirror ratio, `L` | Branch with the ion resonance | Competitors |
   |---|---|---|
   | 5, 10 m | `n = 5`: `1.2×10⁴ – 8.1×10⁴` | `n = 13`: `9.1×10⁷`; `n = 3`: `450–1700` |
   | 5, 5 m | `n = 5`: `1.2×10³ – 1.9×10³` | `n = 13`: `5.2×10⁴`; `n = 3`: `82–111` |
   | 2, 10 m | `n = 7`: `8.4×10³ – 9.6×10⁴` | `n = 13`: `2.2×10⁸`; `n = 11`: `1.6×10⁷`; `n = 9`: `3.1×10⁵`; `n = 5`: `5.8×10⁴` |
   | 2, 5 m | `n = 7`: `3.1×10³ – 5.0×10³` | `n = 13`: `1.4×10⁵`; `n = 11`: `2.5×10⁴` |

   An ion sink of ratio `r` raises the damping of its branch to `γ_e(1 + r)`. If all branches drew on one alpha gradient, the branch with the highest ratio of drive to damping would hold the gradient at its own threshold, and that is `n = 13` in every row, by a factor of 30 to `3×10⁴` over the branch with the ion resonance (Neon, Council 6). The branches do not share one gradient (different harmonic, parallel velocity and place along the axis), and a branch with almost no electron damping is limited by something else, so the table is the statement of the risk and not its resolution. That needs a model of the alpha distribution with several branches at once.
3. **Collisions** enter only as a random turn of the velocity after each crossing, at up to a third of the Coulomb value; no energy exchange, no drag. The flattening of the heated ions (§4) is an estimate.
4. **Guiding centres on the axis**, no radial structure of the mode, no azimuthal drift (S4).
5. **`γ_e` and the wave energy per unit field** come from the single-branch axial eigenmode calculation (as in S3).
6. **Pitch `p < 0.25` not sampled** (6% of the flux).
7. **The `N`-wave factor is measured for `N = 2` only**, with equal amplitudes, the same axial profile and the same direction across the field. It has not been measured for waves running in different directions across the field; for waves that do not overlap in space there is no beat and the factor is `1/N` (Neon, Council 6).
8. **The plasma's own field at the beat is estimated, not computed** (§3.6): a factor of about 2 on the boron sink and 1.5 on the proton sink, against the concept.
9. **The local ratio is not the ratio of the whole wave spectrum** (Astra, Council 6). If a share `q` of the wave power goes through a branch with ratio `r` and the rest heats electrons, the overall ratio is `q r / [1 + (1 − q) r]`: with `r = 94`, an overall 20 needs `q ≥ 0.96`, and a positive merit `M_wave` needs `q > 0.91`. This is the content of G6c.
10. **The loss-cone term is measured on the first crossing with a sharp, empty loss cone** (§3.5). In steady state collisions set the profile of the ions next to the boundary; the integral of the boundary term does not depend on how sharp the edge is as long as the kick varies slowly across it, but the steady state with wave and collisions together has not been computed. The wave-driven end loss of the ions it pushes out is not counted.
11. **Near the collisionless threshold the retained share is noisy**: a few velocity samples carry most of the variance, and runs with 64 samples differ by up to two of their standard errors when the phases are redrawn. Nothing in §4 depends on those cells.

## 6. Reproduce

```
python scripts/run_stage3a_multibounce.py --device cuda:0        # 85 min on the RTX 4060 Ti; checkpointed, pausable
python scripts/run_stage3a_multibounce_collisions.py             # 17 min on the graphics card
python scripts/run_stage3a_twomode.py --part both --device cuda:0   # 12 min
python scripts/check_multibounce_reference.py --help             # independent integration, minutes per case
python scripts/analyse_stage3a_multibounce.py                    # seconds
python scripts/estimate_stage3a_dressing.py                      # seconds; the benchmark needs the raw files
python scripts/tabulate_branch_drive_ratios.py                   # seconds
```

Above the threshold individual ions are chaotic, so a rerun reproduces the statistics, not the trajectories.
