# Stage 3A′ S3 — Second-Order Cyclotron Heating of Fuel Ions by the Trapped Modes (supporting record for `F-001` §6.5)

**Question (Gate G6b).** Is there a deterministic, irreversible fuel-ion sink at least 20 times faster than the mode's electron Landau rate? The strongest alpha-driven modes sit at half-integer harmonics of the fuel ions, so the linear cyclotron resonance is not available to them. The candidate is the second-order resonance `2ω = jΩ_s`: boron at `j = 11` for the `n = 5` boron branch, protons at `j = 7` for `R2 n7`.

| Statement | Status |
|---|---|
| A thermal ion crossing the wave layer gains on average `⟨ΔK⟩ ∝ E⁴`; the gain is resonant (±1% in field removes it) and has the size tabulated below | `VERIFIED` |
| At the wave amplitude that the alpha power calls for, the wave power divides ion : electron ≈ 18–19 at `L = 5 m` and 78–150 at `L = 10 m` with the loss cone filled (S3b, net heating of confined ions only: 17 for boron and 11 for protons at 5 m, 141 for boron and 0 for protons at 10 m; the edge of the loss cone at mirror ratio 2 cancels the proton heating) | `PRELIMINARY` (arithmetic on the verified numbers, under the assumptions in §4) |
| The heating survives many bounces | `VERIFIED` in S3b: [`stage3a_s3b_multibounce.md`](./stage3a_s3b_multibounce.md) (80 crossings, with and without collisions) |
| Gate G6b | chair's position and council verdict: `records/COUNCIL_LEDGER.md` |

Files: `src/opentrap/testparticle.py`, `scripts/run_stage3a_testparticle.py` → `findings/stage3a_testparticle.json` (Neon; 191 records, 1.58 processor-hours); `scripts/check_testparticle_reference_uniform.py`, `scripts/check_testparticle_reference_mirror.py` → `findings/stage3a_testparticle_reference_checks.json` (Fable); `scripts/analyse_stage3a_testparticle.py` → `findings/stage3a_testparticle_reading.json` (Fable).

## 1. Method

Non-relativistic Boris integration of ions in a prescribed electrostatic wave `φ = (E₀/k_⊥) A cos(k_⊥x + k_∥z − ωt)`, no particle noise and no back-reaction. Plasma: `B₀ = 10 T`, `T = 300 keV`, `n_p = 8.5×10¹⁹`, `n_B = 1.5×10¹⁹ m⁻³`. Amplitudes are quoted as `a = E₀/E₀,sat` with the nominal fields `E₀,sat = 2×10⁶ V/m` (boron branch) and `5×10⁶ V/m` (proton branch).

- **Part A, uniform field** `B = b B₀`: the wave is switched on for 100 proton periods (20 up, 20 down); `R_end = ⟨ΔK⟩/(1.5 T)` after the pulse. Cases `B5` (boron, `ω = 2.51833 Ω_p`, resonant at `b = 1.000652`), `P7` (protons, `3.51717 Ω_p`, `b = 1.004906`), `P5` (protons at `2ω = 5Ω_p` in the boron-branch wave, `b = 1.007332`, a control).
- **Part B, paraxial mirror** `B = B₀(−xz/L², −yz/L², 1 + z²/L²)` with the wave confined to the midplane, `A = exp(−z²/4σ_z²)`, `k_∥ = 0`, frequency and `σ_z` of the global mode. Flux-weighted thermal ions cross the layer once. Absorbed power per unit area `P_ion = 2n(v_t/√(2π))⟨ΔK⟩`, compared with the electron Landau power of the same mode `P_e = 2γ_eΩ_pW_A`.

## 2. Verification

- **Code gates (Neon, in the result file):** energy conserved to `6×10⁻¹⁴` in a static field, second order in the time step (measured order 2.000); linear cyclotron damping of a first-harmonic wave within −1.7% and −3.9% of the analytic rate at two amplitudes (limit ±5%); in the mirror without wave, energy to `6×10⁻¹⁴` and magnetic moment to `3×10⁻⁹`; Part B with `L → 10⁶ m` reproduces Part A to `1.5×10⁻⁹`. Convergence: halving the time step changes the means by at most 1.6%, doubling the velocity samples by at most 6.1% (0.3 standard errors), doubling the phases by at most 1.5%.
- **One failed sub-check, accepted:** launching from `7σ_z` instead of `5σ_z` changes the `B5-L5` mean by −7.4% (limit 5%). The independent reference gives +3.9% for the same change on another sample and the uniform-field limit +2.4%: the sign is not systematic and the statistical error of the mean is ±16%.
- **Independent integration (Fable).** The same particles integrated with an adaptive 8th-order Runge–Kutta method (tolerance `10⁻¹⁰`) by separate code. The per-particle difference falls by 3.9–4.1 when the Boris step is halved, for both species, both geometries and amplitudes ¼ to 1; ensemble means at the production time step are within 0.02–1.0% (boron) and 0.2–4% (protons) of the reference. The proton case at full amplitude in the uniform field is not in the convergent range at 140 steps per proton period (+7.7%); the production runs use 280 (−2.8%), and 560 and 1120 steps give +0.6% and −0.01%.
- **Exact identity.** For a thermal ensemble under any Hamiltonian kick `⟨exp(−ΔK/T)⟩ = 1`, hence `⟨ΔK⟩ = ⟨ΔK²⟩/(2T)` for small kicks. Neon's mirror results satisfy it to 0.988–1.018 for all four cases at `a ≤ ½`, far inside their ±13–20% statistical error; the reference data give `⟨exp(−ΔK/T)⟩ = 1.0001 ± 0.0036` and `0.9994 ± 0.0079`. The mean heating is the drift that accompanies energy diffusion; the `E⁴` law is the square of a kick that is itself second order in the field.

## 3. Results

### 3.1 Uniform field (Part A)

| Case | `R_end` at `a = 1`, on resonance | Log-slope in amplitude (`1/16 → 1/8 → 1/4 → 1/2`) | `1/2 → 1` | Field detuned by −1% / +1% |
|---|---|---|---|---|
| `B5` boron `2ω = 11Ω_B` | `0.107 ± 0.010` | 4.00, 3.99, 3.92 | 2.97 | 850× / 1500× lower |
| `P7` protons `2ω = 7Ω_p` | `0.110 ± 0.010` | 4.00, 3.99, 3.82 | 1.91 | 3200× / 2700× lower |
| `P5` protons `2ω = 5Ω_p` (control) | `0.0067` | 4.00, 4.00, 3.96 | 3.44 | 2400× / 1450× lower |

The S3 pass criteria (log-slope 3.5–4.5, switch-off on detuning) are met below half the nominal field; above it the gain saturates when the field is held for 100 periods. In the same wave the proton resonance is 16 times weaker than the boron one.

The PIC runs showed `R_end = 4.9–6.4×10⁻⁴` in boron, 125–220 times less than a test particle held at the nominal field for 100 periods. The gain goes as amplitude⁴ × exposure and the PIC wave was near its peak only briefly, so the "first-saturation field" is not a physical operating amplitude. §3.2 replaces it.

### 3.2 Mirror, single crossing (Part B)

`⟨ΔK⟩/a⁴` is constant to 0.6% from `a = 1/8` to `1/2` and within 5–9% at `a = 1`; at `a = 2` it has fallen to 0.28–0.48 (boron) and 0.85–0.87 (protons) of the law.

| Case | `L` | `σ_z` | Resonance at | `⟨ΔK⟩/T` at `a = 1` | `P_ion` `[W/m²]` | `P_e` `[W/m²]` | ion : electron |
|---|---|---|---|---|---|---|---|
| `B5-L5` | 5 m | 0.138 m | `1.60 σ_z` | `(1.64 ± 0.27)×10⁻²` | `1.54×10¹⁰ a⁴` | `1.89×10⁷ a²` | `818 a²` |
| `B5-L10` | 10 m | 0.224 m | `1.63 σ_z` | `(3.55 ± 0.58)×10⁻²` | `3.49×10¹⁰ a⁴` | `5.14×10⁶ a²` | `6790 a²` |
| `P7-L5` | 5 m | 0.127 m | `2.69 σ_z` | `(3.87 ± 0.77)×10⁻³` | `6.30×10¹⁰ a⁴` | `3.95×10⁷ a²` | `1600 a²` |
| `P7-L10` | 10 m | 0.231 m | `2.88 σ_z` | `(4.83 ± 1.06)×10⁻³` | `7.74×10¹⁰ a⁴` | `1.47×10⁷ a²` | `5260 a²` |

**The amplitude is set by the power the wave has to carry.** In a steady state `P_e + P_ion = P_ch`, the alpha power channelled through the mode per unit cross-section of the flux tube. The fusion power density is `0.86 MW/m³`.

| Channelled power | `B5-L5` | `P7-L5` | `B5-L10` | `P7-L10` |
|---|---|---|---|---|
| all alpha power of a column `2L` long | `a = 0.15`, **19** | `a = 0.11`, **18** | `a = 0.15`, **150** | `a = 0.12`, **78** |
| half | 13 | 13 | 106 | 55 |
| a fifth | 8.2 | 7.9 | 67 | 35 |
| a twentieth | 3.8 | 3.7 | 33 | 17 |

(Numbers in bold: ion : electron power ratio.) The fields are `2–3×10⁵ V/m` (boron branch) and `4–6×10⁵ V/m` (proton branch), a tenth of the nominal ones. At `L = 5 m` the ratio of 20 needs the alpha power of 11–12 m of column in one mode; at `L = 10 m` it needs 0.4 m (boron) or 1.4 m (protons). A steady amplitude is the unfavourable case: the ratio grows as `a²`, so a bursting wave does better at the same mean power.

### 3.3 Is the heating irreversible? (estimate made before S3b, and what S3b measured)

Between two crossings the resonant phase advances by `ΔΦ = jΩ_s π (L/v_⊥)(δ − v_∥²/2v_⊥²)`, several thousand radians, and a kick `ΔK` changes it by `(3/2) ΔΦ ΔK/K_⊥`. Successive kicks are independent when `K_s = (3/2)|ΔΦ| rms(ΔK)/T > 1`:

| Case | `K_s` | Phase memory lost above (estimate) | `K_s` at full alpha power | Half of the heating retained above (S3b, no collisions) |
|---|---|---|---|---|
| `B5-L5` | `2230 a²` | `a = 0.021` | 51 | `a = 0.053` |
| `B5-L10` | `6710 a²` | `a = 0.012` | 148 | `a = 0.029` |
| `P7-L5` | `436 a²` | `a = 0.048` | 5 | `a = 0.044` |
| `P7-L10` | `966 a²` | `a = 0.032` | 14 | `a = 0.018` |

By the identity of §2 the mean heating after many crossings equals the growth of the energy spread divided by `2T`, so the decisive measurement is whether the spread grows linearly with the number of crossings. S3b made it: the spread grows at the single-crossing rate above the amplitudes in the last column and stays bounded below them; the estimate is too low for boron by a factor 2.4–2.5 (full diffusion needs a standard-map parameter near 3, not 1); the operating amplitudes are above the measured thresholds in all four cases; and Coulomb collisions remove the threshold altogether.

## 4. Limits, and what could still kill it

1. **Prescribed wave.** Gaussian axial profile, plane wave across the field, fixed frequency. For protons the resonance sits at `2.7–2.9 σ_z`, where a Gaussian tail is least trustworthy; the boron result at `1.6 σ_z` does not depend on the tail.
2. **The frequency offset from the half harmonic.** The mode sits `δ = 1.9×10⁻³` (`L = 5 m`) and `1.3×10⁻³` (`L = 10 m`) above `5.5 Ω_B` at the midplane. S3b measured the width of the resonance: there is no knife edge. For boron at 5 m the heating stays above half its nominal value for `δ` from about `−2×10⁻³` to `+3×10⁻³` (`−1.5×10⁻³` to `+2×10⁻³` at 10 m), including offsets below zero where no resonance point exists in the trap.
3. **Which waves carry the power.** Waves of one branch that share the power heat the ions more than one wave of the same total power, by `2 − 1/N` for `N` equal waves (measured for two in S3b), because they beat at the sum frequency. Power that goes to a branch without an ion resonance inside the mode is not available: eleven (`R = 2`) and nine (`R = 5`) branches are above `10⁻³ Ω_p`.
4. **`γ_e` and the wave energy per unit field** come from the single-branch axial eigenmode calculation.
5. **Thermal test ions** with the loss cone filled; no collisions; single crossing. S3b follows the ions through 80 crossings with and without collisions and gives the coefficients for confined ions alone: 0.85–0.89 of the values here for boron; for protons 0.58–0.76 before and 0.38 (5 m) and 0 (10 m) after the term at the edge of the loss cone is counted.
6. **The fraction of the alpha power that reaches the wave is not computed here** (Gate G6c).

## 5. Next

The multi-bounce calculation is done: [`stage3a_s3b_multibounce.md`](./stage3a_s3b_multibounce.md). Then the verdict council on G6b (`records/COUNCIL_LEDGER.md`).

## 6. Reproduce

```
python scripts/run_stage3a_testparticle.py            # 1.6 processor-hours, checkpointed, pausable
python scripts/check_testparticle_reference_uniform.py --case P7 --a 1 --b res --n-v 64 --steps 280 560 1120
python scripts/check_testparticle_reference_mirror.py --case B5-L5 --a 1 --n-v 8 --steps 140 280
python scripts/analyse_stage3a_testparticle.py        # seconds
```
