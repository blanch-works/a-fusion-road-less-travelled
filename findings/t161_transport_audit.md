# T-161 · Does transport still change at the same age after the peak?

This audit covers T-161 to T-187. For the practical marker decision, the temperature-gradient pairs and the two ion diagnostics see [what the tests tell us](direction_c_anomalous_heat_loss.md#what-the-tests-tell-us). The [count trial](../notes/marker_qualification.md) records the later controls.

**PRELIMINARY** · d = 0.2, τ = 1, β = 0.3, fixed 96² lattice unless specified. [N09](../council_exchange/to_neon/N09_transport_fundamentals.md) · [saved data analysis](../scripts/t161_transport_audit.py) · [results](t161_transport_audit.json) · [synthetic tests](../tests/test_t161_transport_audit.py)

## Timing and marker count

Each row uses its own recorded field-energy peak plus 30–130 Ωᵢ⁻¹. This window fits inside every original measurement interval. T-157 used a common absolute simulation time. The peak itself depends on the field diagnostic. These two windows test sensitivity to a time shift. Neither controls the initial modal amplitudes or the subsequent trajectories.

| Markers per cell per species | Peak Ωᵢt | D × 10³, T-157 | D × 10³, peak aligned | Qₑ × 10⁴, peak aligned | Qᵢ × 10⁴, peak aligned |
|---|---:|---:|---:|---:|---:|
| 64 | 81.85 | 0.661 | 0.680 | 1.282 | 0.821 |
| 128 | 84.72 | 0.719 | 0.758 | 1.665 | 0.840 |
| 256 | 93.63 | 1.045 | 1.049 | 2.490 | 1.251 |
| 512 | 94.78 | 1.225 | 1.232 | 3.071 | 1.483 |

D uses ρᵢ²Ωᵢ and Q uses nTᵢρᵢΩᵢ. At matched age D rises 38.4% from 128 to 256 and 17.5% from 256 to 512. The final doubling increases electron perpendicular energy flux by 23.3%. A difference in peak timing alone fails to explain the result. At 512, the aligned thirds of D × 10³ are 1.306, 1.200 and 1.200. The original own-window thirds end at 1.088. The choice of endpoint matters for a claim of steadiness.

## How much can the weight statistic explain?

For ε = (⟨wᵢ²⟩ + ⟨wₑ²⟩)/(2p), ordinary least squares on the original nine thirds at 128–512 reproduces D = 0.0014167 − 7.434 ε with R² = 0.9905. On the nine aligned thirds R² = 0.9839. Extrapolation to the original 64 last third gives −0.182 × 10⁻³ against +0.636 × 10⁻³ measured. Including all four marker counts in a fresh linear fit lowers R² to 0.7603 on original thirds. This falsifies the unrestricted linear extrapolation. Many curved responses could fit. A stochastic floor of any particular magnitude remains speculative.

The electron energy per net particle decreases strictly in ε order on all twelve original thirds. The quoted short-wave fit uses **twelve** points, giving 6.549 × 10⁻⁶ + 0.07767 ε and R² = 0.9720. The corresponding nine-point slope is 0.05218. Thirds share a trajectory and the marker loads share a Sobol sequence. Further, the flux itself drives weight evolution. These are descriptive correlations.

## Which potential is being measured?

[The field solve](../src/opentrap/lhd_box2d.py#L282) divides the sources by the square of the cloud-in-cell shape S to compensate for deposition and interpolation. [The stored potential and magnetic spectra](../src/opentrap/lhd_box2d.py#L2244) use the grid field. [Particle density reconstruction](../src/opentrap/lhd_box2d.py#L2261) uses the principal gathered harmonic Sφ. For power the corresponding factor is S². At the axial cut it is sinc(1/3)⁴ ≈ 0.468, using the normalised sinc. Preserve both conventions with explicit names. The stored W is a diagnostic proxy. The direct particle fluxes use the gathered fields, so rescaling the stored spectrum cannot rescale the measured D or Q. A changed peak detector could move the window.

For each radial bin, bound S² over all allowed lattice directions, keep T-157's fractional edge-bin weights and sum the bounds. The 144² to 96² high-k power ratio at 128 per cell changes from 0.473 on the grid to **0.602–0.644** for the gathered principal harmonic. This excludes interpolation convention alone as the cause of the entire difference. The interval covers unknown power placement inside the saved bins at fixed weights. Aliasing and the true partial-bin distribution require new diagnostics.

## Which balances are exact?

For the nonlinear collisionless marker equations, H(w) = −w − ln(1−w) where w < 1. Direct differentiation at τ = 1 and flat temperature gives

- d⟨Hₑ⟩/dt = d(Γₑ + κ_B Qₑ).
- d⟨Hᵢ⟩/dt = dΓᵢ + ⟨wᵢ E·v⟩.

Using w²/2 in place of H, differencing the first and last third means and averaging fluxes with weights 1,2,1 gives electron ratios 0.971, 1.036, 1.021, 1.048. The approximate ion residuals are +15.19, +8.73, +2.39, −1.96 × 10⁻⁶ in marker order. Higher moments, finite differencing and quadrature all enter those residuals. Their sign cannot establish stochastic ion heating.

The [ion kernel](../src/opentrap/lhd_box2d.py#L914) advances K = v²/2 with K̇ = E·v. The diagnostic slot for wK omits the term K ẇ if used as a work derivative. Exactly, (wK)̇ = w E·v + K(1−w)(d Eᵧ + E·v). The extra term must be measured or shown to vanish. The proposed field budget also needs a derivation with the field coupling, background source and discrete interpolation before using it as a gate.

**Independent orbit checks.** For constant s, flat T and unwrapped positions, integrate the marker equations. Electrons must satisfy −Δln(1−wₑ) = d(1+sκ_B) ΔX. For ions, the anchor x−ξ has derivative Eᵧ, so −Δln(1−wᵢ) = d Δ(x−ξ) + ΔK. Check both under timestep refinement and across periodic crossings. A shared field error can pass both. A manufactured single mode must check the field response separately.

**Zero-gradient control.** A finite scrambled state can exchange work with its own field even at d = 0. For example let wᵢ = a cos(ky) + b sin(ky) tanh(vᵧ) in an even Maxwellian with uniform electron markers. Density has only the cosine, so Eᵧ is sinusoidal. Mean ion particle flux vanishes by symmetry, yet mean wᵢ Eᵧ vᵧ is proportional to b⟨vᵧ tanh(vᵧ)⟩ and can have either sign. Use ensembles and time-integrated balances for the scrambled test. Requiring identically zero work in each realisation would reject a correct solver.

## T-162 · Manufactured work and orbit checks

**VERIFIED on the CPU test cases** · [Six checks](../tests/test_t162_marker_balances.py) through the nonlinear stage-2 kernels, single and double precision grid paths.

Use a pair at every node of a 16² mesh with vₓ = 0, vᵧ = ±1 and wᵢ = 0.01 cos(ky) ± b sin(ky), with the ± tied to velocity sign. Keep only the second y harmonic. The source charge is independent of b. With field amplitude E₀ from the two-row Fourier solve, the exact work is b E₀/2. Reversing b between ±0.005 produces work ±0.00151773 with |Γᵢ| < 10⁻⁹. Since both particles have K = ½ and opposite vᵧ, the exact weighted kinetic-energy derivative is half the work. The forward-step ratios are 0.50021 and 0.49978. This is a counterexample to both proposed equalities. It establishes no sign of heating in production.

In a separate d = 0.2 single-mode run with an ion crossing the boundary, halving Δt ω_LH from 0.2 to 0.1 at fixed duration lowers the maximum ion orbit residual from 1.77 × 10⁻¹⁰ to 1.17 × 10⁻¹¹ and the electron residual from 9.81 × 10⁻¹³ to 5.77 × 10⁻¹⁴. Both grid paths agree at the precision shown. These short identities test the marker updates. Long-time energy closure and field feedback remain open.

## T-163 · Does the extra ion signal grow as the weights spread?

**PRELIMINARY.** [Calculation](../scripts/t163_ion_residual.py) · [Output](t163_ion_residual.json) · [Test](../tests/test_t163_ion_residual.py)

Opus proposed Rᵢ = d⟨wᵢ²⟩/dt − 2d(Γᵢ − κ_B Qₑ). The time derivative acts on the mean square. Rᵢ mixes field work, the electron correction, higher weight moments and numerical errors. A noise-heating interpretation would require an independently closed budget. For each T-157 third, interpolate only its endpoints and subtract the trapezoidal source integral from the change in mean square. Divide by elapsed time. Also fit the slope of the cumulative residual over the same samples to check endpoint sensitivity.

| Markers | Rᵢ × 10⁵ first | Middle | Last | Last/first after subtracting 1.24 × 10⁻⁵ |
|---|---:|---:|---:|---:|
| 64 | 3.741 | 3.719 | 4.218 | 1.19 |
| 128 single | 2.997 | 2.557 | 2.729 | 0.85 |
| 256 | 2.242 | 1.889 | 2.006 | 0.76 |
| 512 | 1.177 | 1.469 | 1.482 | Crosses offset |

Subtracting 512 from 64 removes the proposed common offset. This difference grows by 6.7% with the endpoint estimate and 12.6% with the slope estimate. The common 60% growth forecast fails. The contrast remains positive throughout. The data do not establish a single proportionality between Rᵢ and accumulated marker variance. An ion heating rate still needs direct work and nonlinear weight terms.

**Flux definitions for the next controls.** The saved ion Qᵢ uses Eᵧ, the speed of the anchor x−ξ in the implemented orbit. It measures perpendicular energy carried with that anchor. Also record the particle moment ⟨wᵢ K vₓ⟩ and the difference ⟨wᵢ K ξ̇⟩. At zero density drive report signed Γ and Q directly, since D = Γ/d is undefined. A change of random seed must keep the old stochastic start recipe. A deliberately fixed modal start belongs to a second experiment.

## T-164 · Sensitivity to one independent draw

**PRELIMINARY.** At 256 markers per cell the [new row](t145_lhd_box.json) changes only the random seed. Both runs meet the box counting criteria and flag kᵧ = 0 noise growth above 0.1 γ. The [score](t164_seed_score.json) reproduces the T-161 baseline, then compares each run over 30–130 Ωᵢ⁻¹ after its field-energy peak.

| Matched-age quantity | Seed 1 | Seed 2 | Change from seed 1 |
|---|---:|---:|---:|
| D × 10³ | 1.04894 | 0.93144 | −11.20% |
| Qₑ × 10⁴ | 2.49019 | 2.19120 | −12.01% |
| Qᵢ anchor × 10⁴ | 1.25089 | 1.06613 | −14.77% |

Peaks at 93.628 and 96.500 give primary windows [123.628, 223.628] and [126.500, 226.500]. The T-157 interval begins at 123.457, before seed 2's saturated window opens at 125.180. Its absolute-time comparison is therefore unavailable. The block errors in the score describe variation within each run. Two draws cannot establish the between-seed distribution.

Both primary changes meet the 15% forecast and exceed 10%, triggering a third draw. Their size is material beside the original 256→512 increases of 17.5% and 23.3%. The second draw lowers the 256 result, widening that particular gap. This experiment changes the initial perturbation together with the marker draw. The contribution of subsequent noise feedback remains unresolved. The ion anchor is descriptive and the electron energy flux alone cannot close the heat budget.

## T-166 · Precision available from three starts

Use one matched-age mean per independent randomisation. For three values a, b, c the sample variance is (a−b)²/4 + (c−(a+b)/2)²/3. The smallest possible standard deviation is therefore half the first pair's separation. Even if seed 3 lands exactly at the midpoint, the nominal two-sided 95% Student half-width for the mean is at least 4.30265 × |a−b|/(2√3). The first two draws already imply floors of 13.91% of seed 1 for D and 14.91% for Qₑ.

These are algebraic bounds on the width of a particular interval. Its nominal coverage assumes independent Gaussian run means with fixed sample size. The third draw was triggered by the first two. Treat the interval as a sensitivity calculation and report individual values, range, sample standard deviation and leave-one-out means. The single 512 draw has unknown scatter. Keep the T-165 decision separate.

At τ = 1 form Qₑ−Γₑ sample by sample to retain covariance. The eight-block estimate excludes up to seven trailing samples. Check the full-window means as well. Neither the blocks nor the samples increase the number of independent starts. Do not add the within-run variance a second time to the observed across-run variance.

**T-165 and T-166 · PRELIMINARY.** The [third draw](t165_seed_score.json) peaked at 83.863, giving D = 0.97767 × 10⁻³, Qₑ = 2.34438 × 10⁻⁴ and Qᵢ anchor = 1.14545 × 10⁻⁴ at matched age. It falls inside the first pair on all three. Ranges divided by seed 1 are 11.20%, 12.01% and 14.77%. The T-165 rule selects matched starts. All carry the kᵧ = 0 noise flag. Seed 3 covers the T-157 absolute window, giving D = 0.94122 × 10⁻³ and Qₑ = 2.22796 × 10⁻⁴ there. Seed 2 precludes a three-way comparison on that interval.

| Matched-age quantity | Mean | Across-run sample SD | Nominal 95% Student interval |
|---|---:|---:|---:|
| D × 10³ | 0.9860 | 0.0592 | 0.8390–1.1331 |
| Qₑ × 10⁴ | 2.3419 | 0.1495 | 1.9705–2.7133 |
| Qᵢ anchor × 10⁴ | 1.1542 | 0.0927 | 0.9239–1.3844 |
| (Qₑ−Γₑ) × 10⁵ | 3.6969 | 0.3609 | 2.8004–4.5933 |

[All three T-166 checks passed](t166_seed_precision.json). Half-widths for D and Qₑ were 14.02% and 14.91% of seed 1. Including block remainders shifted D by at most 0.132% and Qₑ by at most 0.190%. Qₑ−Γₑ was positive in all three. Determining a thermal conductivity still requires independent temperature-gradient tests. The single 512 values exceed the upper endpoints for D and Qₑ, with their own sampling spread unknown.

## T-167 · Deposited start at fixed physical amplitude

This CPU control checks initialisation only. The T-165 gate still governs the next production run. Use the same electromagnetic 96² box at d = 0.2, 128 and 256 markers per cell and RNG seeds 1 and 2. Load each original state once. Retain marker coordinates, velocities, electron rings and phases. Replace only ion weights on copies. Turning off Gaussian draws in the loader would also change the electron random stream.

Compare the original weights, their rescaling by √(p/128), and prescribed weights ∑ 2a cos[2π(mx x/Lx + my y/Ly) + φ]. Use mx from −4 to 4, my from 5 to 15, with independent phases from NumPy PCG64(167), uniform on [0,2π) in ascending my then mx order. Set a = 10⁻³/√(128 × 96²), the rms modulus of a single unsmoothed random Fourier coefficient at 128. This controls the initial density in a chosen band. Total perturbation power, velocity moments and evolution can differ.

For periodic cloud-in-cell (CIC) deposition take the unnormalised forward FFT of the weighted grid divided by the marker count. The target at each positive-my mode is a exp(iφ) sinc²(mx/96) sinc²(my/96), with sinc(z) = sin(πz)/(πz). Compare before the field solve. Count both partners for power, with 0 < |m| ≤ 32. Report relative complex L2 errors on the 99 modes, maximum absolute wrapped phase residual, and retained power fraction outside those modes and their conjugates. For the paired random comparison divide the norm of the difference by the 128 norm. Equal rms power does not enforce equal phases. The offline check cannot certify a GPU launch or establish noise feedback.

**T-167 passed in the CPU reference.** The [four settings](t167_start_audit.json) compare the complex coefficients at 256 with 128 markers per cell. The denominator is the norm of the 128 vector.

| Randomisation | Original | Rescaled | Prescribed |
|---|---:|---:|---:|
| 1 | 1.17378 | 1.32968 | 0.00010149 |
| 2 | 1.19872 | 1.37885 | 0.00001368 |

The original 256-marker rms amplitudes were 0.649 and 0.689 times a after removing the CIC shape. Rescaling brought those to 0.917 and 0.974. The large complex mismatch persisted. Prescribing the waves held the worst relative target error to 5.285 × 10⁻⁵, worst phase error to 1.316 × 10⁻⁴ rad and leaked power fraction to 6.400 × 10⁻⁷. The largest absolute mass residual divided by the sum of absolute weights was 6.59 × 10⁻¹⁸. The non-weight arrays retained their hashes in all four settings. Recomputing the paired norms from both saved quadratures agreed to 3 × 10⁻¹⁶.

This establishes a way to control the initial density spectrum in the box. Equal rms forcing alone failed that check. Velocity moments, later marker feedback, the GPU reduction order and heat loss remain open.

## T-168 · Initial field check

Repeat T-167's four prescribed loads through the actual single-precision grid kernels on the CPU. Hold positions, velocities and the electron RNG stream fixed within each replacement. Compare all retained modes with an independent NumPy FP64 CIC deposit and a direct two-by-two solve at each mode using the model equations. Weight the real-FFT half-plane for both partners. Compare the real-space vector electric field as a whole. No particle steps. The T-165 gates retain priority over any later dynamic trial.

**T-168 passed at initialisation on CPU.** [All four settings](t168_start_fields.json) used the same non-weight marker states as T-167 and the intended replacement weights. Electron density and pressure sources were exactly zero. The independent and production masks agreed on 3,208 modes including conjugates. The reference used a direct two-equation solve per retained mode. The production path deposited to four single-precision stripes, reduced to double precision and used the production spectral solver.

| Relative L2 check | Largest error across four settings |
|---|---:|
| Deposited ion density vs FP64 CIC | 7.00 × 10⁻⁸ |
| Potential vs independent solve from FP64 CIC | 4.04 × 10⁻⁸ |
| Magnetic perturbation vs independent solve from FP64 CIC | 3.88 × 10⁻⁸ |
| Vector electric field vs inverse FFT from reference potential | 6.41 × 10⁻⁸ |

Passing the production density to the independent solver reduced both spectral discrepancies below 5.36 × 10⁻¹⁶. That localises the bulk of the initial spectral difference to the source calculation. This exercises the zero-electron-source case.

| 256 vs 128, relative to 128 | Potential | Magnetic perturbation | Vector electric field |
|---|---:|---:|---:|
| Seed 1 | 0.02787% | 0.01925% | 0.06994% |
| Seed 2 | 0.01073% | 0.00682% | 0.02921% |

The matched starts meet the 1% criterion before the first particle step. A production comparison must preserve the Gaussian draw consumption, replace only the ion weights and check the actual GPU initial fields. The CPU result leaves the later dynamics, initial velocity-space sampling and the finite-marker bias unresolved.

## T-169 · Matched initial fields, evolving particles

Use two pairs, in order 128 and 256 for seed 1 then 128 and 256 for seed 2. Preserve the original load, including Gaussian RNG consumption, and replace only the ion weight row with T-167's 99 modes. Require the T-168 hashes for non-weight state and ion weights. Check GPU fields against saved CPU arrays with relative L2 below 10⁻⁵ for φ, δB and vector E. Require actual 256 vs 128 GPU differences below 1% in each pair. Stop on missing or failed checks.

Preserve the production diagnostic and stopping rules. Score D and Qₑ separately at peak + 30–130. Forecast 256/128 ratios above 1.20 in each new pair. Both ratios within 10% of unity in both pairs would imply a small observed gap. Other outcomes are mixed. Report the anchor moment and paired reduced electron moment separately. The prescribed band changes the initial spectrum and total weight variance relative to the original random start. This tests marker dependence under one common perturbation. It cannot isolate the cause of a change between recipes.

**[Both matched pairs](t169_matched_score.json) · PRELIMINARY · Persistent sensitivity.** The largest relative L2 difference between any initial GPU field and the independent CPU result was 2.99 × 10⁻⁸. The 256 vs 128 differences for seeds 1 and 2 were respectively 0.0279% and 0.0107% in potential, 0.0193% and 0.00682% in magnetic perturbation, and 0.0699% and 0.0292% in vector E. All four initial field archives passed their hash checks. The seed 1 record matches its [interim score](t169_seed1_score.json) exactly.

| Seed | Markers per cell | Peak | Averaging interval | D × 10³ | Qₑ × 10⁴ | Qᵢ anchor × 10⁴ | (Qₑ−Γₑ) × 10⁵ |
|---|---:|---:|---|---:|---:|---:|---:|
| 1 | 128 | 96.500 | 126.500–226.500 | 0.77861 | 1.69721 | 0.88747 | 1.39723 |
| 1 | 256 | 106.265 | 136.265–236.265 | 0.98943 | 2.35263 | 1.13373 | 3.73483 |
| 2 | 128 | 94.777 | 124.777–224.777 | 0.74165 | 1.63603 | 0.79741 | 1.52428 |
| 2 | 256 | 110.573 | 140.573–240.573 | 0.98223 | 2.31102 | 1.15295 | 3.46259 |

All four runs passed the weight criterion and flagged kᵧ = 0 growth. Only 128 seed 2 covers the full T-157 absolute interval in saturation. The matched-age increases in D are 27.1% and 32.4%, and in Qₑ 38.6% and 41.3%. All four cross the forecast threshold. After subtracting ΔΓₑ, 35.7% and 28.7% of the electron energy increase remains. This is a moment decomposition at flat temperature. It leaves the heat-loss law open.

The effect survives matching the initial fields in two marker draws at one prescribed spectrum. The 256 runs peak later by 9.765 and 15.796 Ωᵢ⁻¹. Velocity sampling, evolving noise, and nonlinear differences between trajectories remain possible contributors. Two pairs cannot establish the scatter in the population or the limiting transport.

## T-170 · Clock and reduced energy sensitivity

The 128 and 256 runs can peak at different times even with matched initial fields. For each pair compare (a) the T-169 blocked estimates, (b) trapezoidal means using all samples and interpolated endpoints over each run's own peak + [30,130] interval and (c) the same integral over the intersection of those intervals. Changing (a) to (b) tests averaging. Changing (b) to (c) tests the choice of clock with a shorter common span. Report its duration and the mean of each third. Do not extrapolate. Keep both seeds separate.

Define Δ as 256 minus 128. At τ = 1, ΔQₑ = ΔΓₑ + Δ(Qₑ−Γₑ). Retain signs and calculate the terms from the same timestamps. The reduced moment measures how much of the energy difference remains after removing the reference-temperature particle contribution. The primary T-169 rule stands independently. T-170 was specified after the first seed's blocked means were known.

**[Two-pair score](t170_common_clock.json) · PRELIMINARY · MISS.** The four series are spaced by 0.287202 Ωᵢ⁻¹ apart from final short steps. Reject bracketing intervals above 1.5 times the median spacing. Independent midpoint integration of the clipped segments reproduced all five means in every window and third. The [first pair](t170_seed1_clock.json) reproduces exactly.

| Seed | 256/128 | Blocked | Full age interval | Common clock | Shift from full age |
|---|---|---:|---:|---:|---:|
| 1 | D | 1.2708 | 1.2670 | 1.3322 | +0.0652 |
| 1 | Qₑ | 1.3862 | 1.3843 | 1.4737 | +0.0895 |
| 2 | D | 1.3244 | 1.3273 | 1.4137 | +0.0864 |
| 2 | Qₑ | 1.4126 | 1.4169 | 1.5391 | **+0.1222** |

The common intervals are 136.265–226.500 and 140.573–224.777. Both gaps grow. Only seed 2's Qₑ shift exceeds the 0.10 limit. Changing the averaging method alone moves any ratio by at most 0.0044.

The clock effect has a simple explanation in these records. With seed 2 the intersection removes the first 15.796 Ωᵢ⁻¹ from the 128 run, where Qₑ averaged 2.040 × 10⁻⁴ against 1.554 × 10⁻⁴ in the overlap. It also removes the last 15.796 Ωᵢ⁻¹ from the 256 run, where Qₑ averaged 1.878 × 10⁻⁴ against 2.391 × 10⁻⁴ in the overlap. Both cuts raise the ratio. Each excluded mean follows from (100 × own mean − overlap duration × common mean) divided by the excluded duration.

| Seed | Common ΔQₑ × 10⁵ | ΔΓₑ × 10⁵ | Δ(Qₑ−Γₑ) × 10⁵ | Reduced share | Reduced increment in successive thirds × 10⁵ |
|---|---:|---:|---:|---:|---|
| 1 | 7.6764 | 4.9968 | 2.6796 | 34.9% | 2.9590, 2.6213, 2.4583 |
| 2 | 8.3761 | 5.9172 | 2.4589 | 29.4% | 2.6640, 2.8480, 1.8646 |

All three signed differences are positive in every common third. The thirds share the same trajectories. Preserve both clocks when reporting marker sensitivity.

## T-171 · Sampling the work balance

Use the unmodified T-162 single-wave load (16² mesh, 512 markers per species, side 0.5 ρᵢ, mode (0,2), amplitude 0.002, seed 1). Use d = 0.2, τ = 1, β = 0.3, σ = 0.645, electromagnetic fields and ion grad-B drift. Sample at every step on the CPU. Repeat 348 steps of Δt ω_LH = 0.2 as 696 half steps. Reconstruct ion work from diagnostic grid fields by independent periodic bilinear interpolation. Compare the interpolated ion flux with the solver's diagnostic. Both grid paths evaluate diagnostics in double precision, including when the particle push uses single-precision fields.

For each species take the change in mean H and subtract the trapezoidal integral of its T-162 source. Divide the magnitude of that residual by the every-step integral of the absolute value of the species-mean source. Keep this denominator fixed when decimating the same trajectory. The ordinary save interval corresponds to 87 baseline steps. This tests quadrature in a controlled transient. It cannot measure the bias in saturated fluxes or establish total field energy closure.

**[T-171 result](t171_work_cadence.json) · VERIFIED in this transient.** The standard spacing gives the wrong sign for integrated ion work on all four trajectories. In the finer run on the single-precision grid, the same trajectory gives +2.119 × 10⁻⁶ at every step and −1.307 × 10⁻⁶ at the ordinary spacing. The measured ion entropy change is +2.166 × 10⁻⁶. Adding the gradient source to the work gives +2.164 × 10⁻⁶ at every step and −1.232 × 10⁻⁶ at the ordinary spacing.

| Δt ω_LH | Sample spacing in baseline steps | Ion error | Electron error |
|---|---:|---:|---:|
| 0.2 | 1 | 0.1990% | 0.0405% |
| 0.2 | 87 | 78.89% | 10.21% |
| 0.1 | ½ | 0.0440% | 0.0208% |
| 0.1 | 1 | 0.1930% | 0.0512% |
| 0.1 | 3 | 1.6799% | 0.6742% |
| 0.1 | 29 | 56.20% | 37.09% |
| 0.1 | 87 | 78.74% | 10.20% |

Both grids give the same rounded errors. Independent Γᵢ matches the diagnostic to 3.4 × 10⁻²¹ absolute. The cadence dependence is non-monotone for electrons. Four coarse intervals are especially vulnerable to the phase at which the signal is sampled. Halving the timestep while keeping the same output spacing preserves the large errors. Both predictions pass.

This control separates a sampling error from time integration error. It uses a small box and the initial transient. Test production D, Qₑ and Qₑ−Γₑ by decimating a densely sampled saturated trajectory at every possible offset. The clock comparison in T-170 uses only samples already saved and cannot recover unresolved frequencies.

## T-172 · Production cadence test

Repeat the 128-marker T-169 seed 1 start. Record a restart near t = 130, then save every step through step 768 × 87. Keep a separate archive. Use steps 488 × 87 through 768 × 87 − 1 (about 140–221 Ωᵢ⁻¹). Before scoring, check a developed state by requiring at least exp(6) growth in W from an earlier minimum to the peak and a peak at least 30 Ωᵢ⁻¹ before the measurement starts. Locate this peak on the original 87-step sampling grid from step zero through the window start. Report the largest W in the measurement window too.

For every diagnostic use a rectangular mean over all 24,360 steps. Group into 280 rows of 87 consecutive steps and compare each column mean with the dense mean. Offset zero reproduces the regular save phase. The mean of the 87 estimates must equal the dense mean. Report the worst absolute offset difference relative to |dense mean| for D and Qₑ, relative to |dense Qₑ| for Qₑ−Γₑ, and the sign of the reduced mean at every offset. The ion anchor is descriptive. Offsets sample one trajectory. The spread includes endpoint timing on a drifting signal. These offsets cannot bound other realisations, higher marker counts or timestep error.

**[CPU restart check](../tests/test_t172_cadence_resume.py).** At the 87th step the small electromagnetic box writes a snapshot, then resumes at every-step cadence, pauses again at step 100 and finishes at step 174. The reader closes its archive before the next pause replaces the snapshot (W-4). All shared samples of W, potential rms, both particle and energy fluxes, weight variances, magnetic contributions and the tracked complex potential and magnetic mode agree bit for bit with the uninterrupted CPU run. GPU reductions can vary between runs. The phase comparison uses a single trajectory throughout its measurement window.

The [driver](../scripts/t172_dense_run.py) checks the T-169 fixed seed 1 and baseline 128 kernel references and captured configurations before running. It saves the first regular batch boundary at or after t = 130 and refuses a split past step 42,456. It keeps a separate read-only copy of that state with a SHA-256 digest. The [scorer](../scripts/t172_phase_score.py) checks the series hash, weight fingerprint, GPU field comparisons and the full step schedule. A mock evolution with the production settings exercised the file exchange. The GPU repeat completed at step 66,816 with 27,773 samples. Its largest initial field discrepancy against the CPU reference was 2.954 × 10⁻⁸ and its weight fingerprint matches T-169.

**[T-172 result](t172_phase_score.json) · HIT · VERIFIED for this trajectory.** The checkpoint at step 39,498 (t = 130.390), initial fields, series and solver all matched the recorded hashes. The console finished with 99 of 100 progress ticks because the final step fell between callbacks. The archive contains the end step and all 24,360 window steps. Peak W was 1.2790 × 10⁻⁴ at t = 89.894, 50.260 Ωᵢ⁻¹ before the window, with log growth 17.16. The largest W inside the window was 1.0547 × 10⁻⁴. Both weight variances stayed below 0.015.

| Moment | Dense mean | Normal save phase | Worst signed offset | Phase index |
|---|---:|---:|---:|---:|
| D | 7.64355 × 10⁻⁴ | −1.893% | −3.147% | 8 |
| Qₑ | 1.65045 × 10⁻⁴ | −1.204% | +2.784% | 71 |
| Qₑ−Γₑ, relative to Qₑ | 1.21520 × 10⁻⁵ | +0.550% | +0.560% | 1 |
| Qᵢ anchor | 8.70906 × 10⁻⁵ | −1.685% | +5.415% | 71 |

All 87 reduced means are positive. The largest reduced shift is 7.61% of the reduced mean itself. The ion anchor was descriptive. Direct selection by step modulo 87 with compensated sums independently reproduced every phase mean. This refutes H-59 on this record. The small D and Qₑ sampling shifts here cannot explain the scale of the T-169 gaps alone. The other trajectories and the fast work terms have separate sampling errors.

## T-173 · Local work balance at production amplitude

Use the first T-172 split state, before the T-172 averaging interval. Rebuild the immutable electron arrays from the exact production load. Check the T-168 non-weight fingerprint, the branch and series hashes and the marker arrays before advancing. Repeat the T-171 test over four ordinary save intervals (1.149 Ωᵢ⁻¹) from identical marker states at Δt ω_LH = 0.2 and 0.1. Keep the production grid, field solve, populations and drive fixed. Retain every-step species budgets, individual weight extrema and fluxes. Check Γᵢ against the solver to 10⁻¹² absolute. Compare the first sample with T-172 and report any drift between the baseline replay and the saved dense trajectory. Floating-point reductions may differ between GPU runs.

Predict a residual below 1% of the integral of the absolute species-mean source at every-step cadence for each species on both runs. Predict above 5% ion residual when the fine run is sampled at the ordinary spacing. Score these predictions separately. A sparse miss alone would limit how far the single-wave example transfers. A dense failure calls for a timestep, field gather and work audit before using the budget to diagnose noise. This check covers local marker balances. The field energy balance and long-time flux convergence remain open.

**[Replay check](../tests/test_t173_branch_work.py) · VERIFIED on CPU.** In the T-171 box the [replay code](../scripts/t173_branch_work.py) restored a real step-87 snapshot and followed 348 steps. Γᵢ, Γₑ and Qₑ agreed with an uninterrupted every-step run to within 10⁻¹⁷ absolute. Independent endpoint-weighted sums reproduced both source integrals to within 10⁻¹⁷.

**[Production result](t173_branch_work.json) · VERIFIED on the local replay · Both predictions HIT.** The two runs restored identical marker arrays. The largest initial absolute flux difference against T-172 was below 2 × 10⁻¹¹. Across the baseline replay the three saved fluxes agreed within 1.17 × 10⁻¹⁰ absolute. Independent Γᵢ agreed with the diagnostic within 1.69 × 10⁻¹⁸.

| Δt ω_LH | Ion error every step | Electron error every step | Ion error ordinary cadence | Electron error ordinary cadence | Ion work every step × 10⁵ | Ion work ordinary cadence × 10⁵ |
|---|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.01310% | 0.00213% | 16.36% | 2.60% | 1.33473 | 0.20249 |
| 0.1 | 0.00235% | 0.00073% | 16.32% | 2.59% | 1.33556 | 0.20454 |

The fine run's ordinary samples retain about 15.3% of the integrated ion work, with its sign intact. The denominator for the 16.32% residual includes the gradient source. It is the integral of the absolute total ion source. In this state the marker equations close locally with dense sampling. The reduced moment and integrated work need their own sampling checks even when T-172 passes for mean transport.

The archive hashes, state hashes and all integrals were checked independently by summing endpoints and interiors separately. Different rounding of the small residual led to a discrepancy of 2.53 × 10⁻¹⁶ in units of the source integral, just beyond the first comparison's absolute tolerance. A check scaled to the absolute source integral agreed within 32 machine epsilons throughout. The forecast limits were unchanged.

## T-174 · Same-seed repeat on the production clock

T-172's reported peak differs from the first T-169 run even though the prescribed start is the same. Compare the W series on the common grid through step 39,498 and locate each maximum with the T-172 rule. Compare all four T-169 trajectories and T-172 at steps 488 × 87 through 767 × 87 inclusive, without trimming. Use the original T-169 seed 1 at 128 as the repeat denominator. Check that its initial fields agree with T-172 within the T-169 CPU reference tolerance. Record the late change of cadence and restart in T-172 as differences between the histories. This single comparison can expose scatter and cannot bound its distribution.

**[T-174 result](t174_repeat.json) · PRELIMINARY · Both predictions HIT.** The ion weight fingerprints match. Relative L2 differences between initial fields are 1.37 × 10⁻⁸ in φ, 1.36 × 10⁻⁸ in δB and 3.11 × 10⁻⁸ in vector E. The relative difference in W first exceeded 1% at t = 71.801 and reached 10.13% at t = 119.189. The peaks fell at 96.500 and 89.894. These differences precede the T-172 restart at t = 130.390. Their origin remains open.

| Run | D × 10³ | Qₑ × 10⁴ | (Qₑ−Γₑ) × 10⁵ |
|---|---:|---:|---:|
| Seed 1, 128 | 0.74979 | 1.61513 | 1.15273 |
| Seed 1, 128 repeat | 0.74989 | 1.63058 | 1.30593 |
| Seed 1, 256 | 1.00935 | 2.40275 | 3.83718 |
| Seed 2, 128 | 0.72628 | 1.58119 | 1.28287 |
| Seed 2, 256 | 1.02007 | 2.42044 | 3.79973 |

All means use the same 280 times from 140.155 to 220.284 Ωᵢ⁻¹. Independent step selection and compensated sums reproduce the means. The repeat shifts D by +0.0135% and Qₑ by +0.9564%. The absolute shift in Qₑ−Γₑ is only 0.949% of the original Qₑ, yet 13.29% of the original reduced moment. Precision in total flux therefore gives a misleading impression of precision in the remainder.

For seeds 1 and 2, the original 256/128 ratios are 1.3462 and 1.4045 for D, 1.4876 and 1.5308 for Qₑ. Substituting the repeat at 128 gives 1.3460 and 1.4736 for seed 1. The change of marker count continues to dominate the observed repeat shift for these primary quantities.

**Post hoc timing check.** Seed 2 at 256 peaks 29.582 Ωᵢ⁻¹ before the fixed window. Removing the first two points from all five records gives every trajectory at least 30 Ωᵢ⁻¹ after its peak. The two D ratios become 1.3444 and 1.4035, and the Qₑ ratios 1.4857 and 1.5300. The frozen scores retain all 280 samples.

## T-175 · Which species carries the count dependence?

Complete a two-by-two experiment at seed 1. A is the original 128/128 T-169 run and B is its 256/256 partner, in ion/electron order. I uses 256/128 and E uses 128/256. Keep both physical species densities fixed. Load the entire ion state from its equal-count start and all electron positions, weights, magnetic moments, radii, ring counts and phases from theirs. Generating unequal counts directly would move the random stream seen by the electrons. Check each donor against T-168 and compare each initial GPU field with its same-ion-count reference to relative L2 below 10⁻⁵. First verify on a small CPU box that duplicating either species leaves the field and both normalised fluxes unchanged to relative scale 10⁻⁵.

Use the original 280 T-174 timestamps from step 42,456 to 66,729 inclusive. For X = D or Qₑ report fᵢ = (I−A)/(B−A), fₑ = (E−A)/(B−A) and interaction 1−fᵢ−fₑ, retaining signs. Report Qₑ−Γₑ and the ion anchor separately. Score whether fᵢ > fₑ for both primary quantities and, independently, whether neither species reaches 0.75 on both. The ion forecast is motivated by direct ion field work and the absence of ring averaging for ion charge. The threshold follows Opus RC-4 using the matched gap. A single draw can nominate a species for replication. It cannot establish a causal noise mechanism. Report peak + [30,130] as a secondary check with the T-169 block convention and the T-172 peak rule. Each new run stops at step 87,000, leaving room for the secondary interval.

**Start checks.** On a small oblique wave with finite flux, [duplicating either species](../tests/test_t175_start.py) at the original physical density changes Eₓ, Eᵧ, δB, Γᵢ, Γₑ, Qᵢ and Qₑ by at most 7.62 × 10⁻⁹ relative on the single-precision grid and 1.66 × 10⁻¹⁶ on the double grid. The first version used a pure y wave and failed the nonzero Eₓ prerequisite. The donor test catches a different electron sample from the direct unequal-count load in both directions. The [driver](../scripts/t175_species_run.py) reconstructs the donors and rechecks the starting arrays on restart. For I the largest relative field differences are 3.05 × 10⁻⁸ against T-169 and 2.88 × 10⁻⁸ against T-168. For E the maxima are 2.84 × 10⁻⁸ and 2.86 × 10⁻⁸ respectively.

**[Species split](t175_species_score.json) · PRELIMINARY.** Both predictions pass. I and E each reach 87,000 steps with 1,001 samples. Their peaks are 93.915 and 90.756 Ωᵢ⁻¹. Independent sums from the four archives reproduce both sets of means, the block errors and the signed fractions. The saved T-169 controls agree. The [interim](t175_ion_only.json) covers I alone.

| Quantity | I−A, fixed clock × 10⁶ | Fraction of B−A | I−A, matched age × 10⁶ | Fraction of B−A |
|---|---:|---:|---:|---:|
| D | +107.58 | 41.45% | +115.13 | 54.61% |
| Qₑ | +37.90 | 48.12% | +39.31 | 59.98% |
| Qₑ−Γₑ | +16.39 | 61.06% | +16.29 | 69.68% |
| Qᵢ anchor | +10.38 | 33.89% | +12.44 | 50.53% |

| Quantity | E−A, fixed clock × 10⁶ | Fraction of B−A | E−A, matched age × 10⁶ | Fraction of B−A |
|---|---:|---:|---:|---:|
| D | +36.68 | 14.13% | +69.07 | 32.76% |
| Qₑ | +12.07 | 15.33% | +20.58 | 31.40% |
| Qₑ−Γₑ | +4.74 | 17.64% | +6.77 | 28.95% |
| Qᵢ anchor | +4.62 | 15.10% | +8.92 | 36.20% |

The I−A increase in Qₑ splits into +57.41 electric and −19.51 magnetic on the common clock, +57.56 and −18.25 at matched age, in 10⁻⁶ box units. The rise in the apparent ion fraction at matched age is largely due to B−A shrinking from 78.76 to 65.54. For E−A the electric and magnetic changes are +18.56 and −6.49 on the fixed clock, +30.27 and −9.69 at matched age.

The [signed interaction](t175_components.json) B−I−E+A accounts for 44.42% of ΔD and 36.55% of ΔQₑ on the fixed clock, 12.63% and 8.62% at matched age. For Qₑ this is a drop from +28.79 to +5.65 in 10⁻⁶ units. The ordering survives the change of clock. Assigning a fixed physical share to each species would be premature.

**Descriptive checks chosen after I and before E.** On the common clock recompute each signed change after omitting the same 35 consecutive points in all runs, one of eight equal spans at a time. Report extrema as sensitivity to that interval. These are overlapping subsets of the same trajectories. On both clocks retain each conditional change, including B−E (more ions at high electron count) and B−I (more electrons at high ion count). Averaging the two possible orders of doubling assigns half the interaction to each species by construction. The two T-175 forecasts still use I−A and E−A alone.

**[Ion-only sensitivity](t175_ion_components.json).** Omitting each span in turn leaves I−A positive throughout. The eight estimates range from 92.38 to 126.74 for D, 33.73 to 42.51 for Qₑ and 15.26 to 17.17 for Qₑ−Γₑ, in 10⁻⁶ units. The controls reproduce the T-176 archive hashes and magnetic means. An independent calculation from eight separate 35-sample sums recovers every omission.

A post hoc comparison of the first and last 140 samples gives I−A of +165.66 then +49.50 for D, +51.92 then +23.88 for Qₑ, and +18.78 then +14.01 for Qₑ−Γₑ. By comparison B−A changes from +298.49 to +220.65 for D and +88.75 to +68.78 for Qₑ. The falling ion-only increment motivates T-181.

## T-176 · Electric and magnetic contributions to the gap

The [diagnostic](../src/opentrap/lhd_box2d.py#L1121) saves the part of the guiding-centre velocity from the magnetic perturbation separately in geb and qeb. For each sample form the electric part by subtraction. At τ = 1 form the reduced moment Qₑ−Γₑ separately for each part. These are contributions to particle-carried perpendicular energy on one electromagnetic trajectory. Field energy and a run with magnetic feedback disabled are separate questions.

On the T-174 grid take signed changes from 128 to 256 for each T-169 pair. Forecast ΔQₑ,electric / ΔQₑ > 0.5 in both pairs and, separately, |Δ(Qₑ−Γₑ)magnetic| < 0.5 |Δ(Qₑ−Γₑ)| in both. A zero total change makes the corresponding forecast inconclusive. The first forecast follows the direct electric drift common to both species. The second is less secure because the magnetic drift has additional radius weighting. Total fluxes and earlier saturation summaries were available before this test. Check the raw total and reduced means against T-174. Report the seed 1 substitution using T-172 and the spread over all 87 offsets as sensitivity checks only. No T-175 data enter these predictions.

**[Saved-series result](t176_drift_split.json) · PRELIMINARY.** Changes at 256 versus 128 per cell, in 10⁻⁶ box units. An independent sum of raw columns reproduces these differences and the original saturation-window magnetic diagnostics.

| Seed | Quantity | Electric | Magnetic | Net |
|---|---|---:|---:|---:|
| 1 | Qₑ | +111.66 | −32.90 | +78.76 |
| 2 | Qₑ | +118.92 | −35.00 | +83.93 |
| 1 | Qₑ−Γₑ | +52.80 | −25.95 | +26.84 |
| 2 | Qₑ−Γₑ | +52.77 | −27.60 | +25.17 |

**Electric forecast HIT.** The magnetic term offsets about 29.5% of the electric increase in Qₑ in each pair. **Reduced forecast MISS.** In Qₑ−Γₑ the cancellation reaches 49.2% and 52.3% of the electric increase. The absolute magnetic change is 0.967 and 1.097 times the net reduced change. Replacing the first low-count run with the T-172 repeat and cycling through its 87 offsets gives 1.013–1.084 against the fixed high-count run. Keep the components separate in convergence tests. Similar net values can conceal different cancellations.

## T-177 · Signed transport by harmonic

T-176's first independent sums show opposing terms. Test a diagnostic that retains their signs. Transpose the periodic cloud-in-cell gather onto the grid at frozen marker positions. Ion deposits use w and wK at the particle. For each electron ring point at angle θ deposit w/N and τsw/N against Eᵧ, then those same weights times τr sin θ / ρₑ² against δB. Normalise by the species marker count. Multiply each deposited transform by the conjugate of the matching field transform and take the real part. Sum signed contributions over kₓ and both signs of kᵧ. Retain kᵧ = 0. Compare to the six direct channels Γᵢ, Qᵢ, Γₑ,E, Qₑ,E, Γₑ,B and Qₑ,B on the identical CPU fields at T-172 step 39,498. The CPU solver rebuilds its grid from that snapshot. Compare with the saved GPU point separately.

**Predictions before evaluation.** On a uniform set of guiding centres with w = cos(k·X), Eᵧ = cos(k·x) and δB = sin(k·x), predict Γₑ,E = S J₀(kr)/2 and Γₑ,B = S τr kᵧ J₁(kr)/(2ρₑ²|k|), including the principal CIC factor S. Require <0.1% relative error on an oblique mode and its reverse in y. Require direct versus summed error <10⁻⁵ of each channel's sum of absolute contributions over the full Fourier lattice. On doubling the number of points per ring at fixed fields, expect each of Γₑ and Qₑ to shift by <1% of the sum of the magnitudes of its two original integrated components. This last check probes gather quadrature at one instant. Evolution, deposition feedback and time averages remain open.

**[One-state diagnostic](t177_signed_flux.json) · VERIFIED for this check.** All three predictions pass. The worst wave error is 2.81 × 10⁻⁵. An independent sum over the folded spectra gives errors below 5.6 × 10⁻¹⁶ for the ion channels and 2.01 × 10⁻⁷ for the electron channels, on their respective absolute spectral sums. The CPU direct channels differ from the saved GPU values by at most 2.44 × 10⁻⁷ on those scales. Doubling the ring points at fixed fields changes Γₑ by −0.00295% and Qₑ by −0.04086% of their component scales. This validates the signed diagnostic at one instant. It leaves self-consistent field feedback open.

The signed Γᵢ−Γₑ sum is −9.46 × 10⁻⁸. Summing the absolute mismatch after folding by |mᵧ| gives 1.03 × 10⁻⁶. The globally small mismatch therefore warrants a check by harmonic. At this instant the two largest |Qₑ| contributions are at |mᵧ| = 7 and 9. Time-resolved spectra are needed to identify persistent carriers.

## T-178 · Grid location at fixed physical cutoff

Use T-172 step 39,498 without advancing the state. For each square grid of side 96, 144 and 192 retain the original box, markers, ring data and physical cutoff. Require identical retained integer mode pairs. Translate both species together periodically by (0,0), (½,0), (0,½) and (½,½) in units of that grid's cell widths. Redeposit, solve and diagnose on the CPU at each translation. Use (1,1) as a whole-cell check against (0,0) separately. Check the 96² origin against T-177. Keep the two electron contributions and the reduced moment alongside the totals.

**Forecasts.** For Γₑ and Qₑ separately expect all whole-cell differences below 10⁻⁵ of the unshifted magnitude. Define span as (max−min)/|mean| over the four subcell positions. Expect each 96² span below 5% and each 192² span below half its 96² value. Expect each four-position mean at 192² within 5% of the 96² mean. Zero denominators are inconclusive. This samples mesh sensitivity for one physical state and a fixed number of markers per area. It gives no bound on time-accumulated sensitivity.

**[Frozen-state result](t178_mesh_translation.json) · VERIFIED on this snapshot.** All four forecasts pass. The origin reproduces T-177. All grids retain the same 1,636 half-plane entries. Whole-cell translations move Γₑ and Qₑ by less than 2.4 × 10⁻¹⁴ relative. Independent sums from the raw diagnostic slots reproduce all 15 settings and the verdicts.

| Side | Mean Γₑ × 10⁶ | Span | Mean Qₑ × 10⁶ | Span | Reduced span |
|---:|---:|---:|---:|---:|---:|
| 96 | 207.339 | 1.537% | 243.108 | 1.609% | 2.542% |
| 144 | 207.710 | 1.280% | 243.735 | 0.924% | 1.125% |
| 192 | 207.820 | 0.432% | 243.644 | 0.411% | 1.143% |

The 192² means change by +0.232% and +0.221% for Γₑ and Qₑ. At this instant grid placement has a much smaller effect than the time-averaged count dependence. The reduced span flattens between 144 and 192. A dynamical comparison at fixed cutoff remains open.

## T-179 · What does a spatially scrambled snapshot measure?

Following [C14-P04](../notes/etg_noise_precedent.md), keep the T-172 state at step 39,498 and the CPU path of T-178. Compare the unshifted state with 16 independent draws. For every ion and every electron draw independent uniform integer x and y offsets in [0,96) cells, wrapping periodically. Seed PCG64 separately with [179, draw] for draw = 1 to 16. Preserve the subcell location, velocities, weights, ring geometry and all single-marker velocity and weight moments. The operation destroys spatial correlations, including collective shielding. Do not advance time.

**Analytic check.** For each nonzero retained mode the random cell phase has zero mean. Distinct-marker cross terms vanish in expectation. An ion at fractional cell coordinates u,v contributes w² [1−4u(1−u) sin²(πmₓ/96)] [1−4v(1−v) sin²(πmᵧ/96)] / Nᵢ² to expected deposited ion density power. Include both signs on the full lattice. Predict the draw mean summed over retained modes within 5% of this exact value.

**Forecasts.** Split radial mode number at 4 and 20 (upper boundaries inclusive). Predict the draw mean grid Eᵧ power in 0 < |m| ≤ 4 exceeds twice the unshifted value because independent cell shifts remove charge correlations. Separately predict the root mean square of the signed Γₑ and Qₑ across draws is below 30% of the corresponding unshifted magnitude for both. Report both signs of the flux distribution and the electric and magnetic parts. This measures the instantaneous effect of artificial spatial decorrelation. It cannot determine the noise content of the evolving field or its effect on later wave growth.

**[16 draws](t179_scramble.json) · PRELIMINARY · all three HIT.** The conditional CIC prediction is 1.40897 × 10⁻⁵. An independent autocorrelation of the four-node ion clouds and full-plane Fourier sum gives the same value. The draw mean is 0.99551 times the prediction. The long-wave grid Eᵧ power rises by a factor of 2.545. This band originally holds only 0.44% of Eᵧ power. The middle and short bands fall to 31.5% and 78.6% of their original values, giving 43.0% overall.

| Signed moment | Original × 10⁶ | Draw mean × 10⁶ | RMS × 10⁶ | Positive / negative | RMS relative to original magnitude |
|---|---:|---:|---:|---:|---:|
| Γₑ | 208.97 | +2.87 | 6.05 | 12 / 4 | 2.90% |
| Qₑ | 245.08 | +0.53 | 8.54 | 9 / 7 | 3.49% |
| Qₑ,E | 332.67 | −0.18 | 10.64 | 9 / 7 | 3.20% |
| Qₑ,B | −87.60 | +0.71 | 3.01 | 9 / 7 | 3.44% |
| Qₑ−Γₑ | 36.11 | −2.34 | 7.45 | 5 / 11 | 20.64% |

**Why this matters.** The two linear field responses from ions and electrons give long-wave Eᵧ powers 0.03480 and 0.04104 with a cross term −0.07545. The cancellation removes 99.49% of their sum. After scrambling it removes 4.56% of the mean sum. The direct scrambled Qₑ is small, yet an artificial field can still perturb orbits. Subtracting the scrambled power from the live power would give negative long-wave power. A dynamic noise control needs to measure how the correlations and spectrum evolve.

## T-180 · Preserve each species pattern and change only the alignment

At T-172 step 39,498 translate every electron by the same vector of whole cells, leaving the ions fixed. Evaluate all 9,216 offsets, including zero. The field operator is linear and commutes with integer grid translations. For each signed channel the source and field from the same species translate together. Their product summed over the grid is constant. The other species contributes a circular cross-correlation. Compute this with Fourier transforms using the T-177 adjoint sources. The offset average keeps the same-species flux because the fields have zero mean. This separates contributions to an instantaneous flux and preserves both species’ internal structure. The offset ensemble represents artificial relative displacements and supplies no independent physical replicates.

**Checks and forecasts.** Verify against direct redeposition, field solve and gather at (x,y) offsets (0,0), (1,0), (0,1), (7,−13) and (−29,17). Require per-channel absolute differences below 10⁻⁵ of the maximum absolute value across all offsets for the six T-177 channels and Eᵧ power. After seeing T-179's cancellation, predict at most 1% of offsets give Eᵧ power as low as the original. Predict |mean Γₑ| below 1% of |original Γₑ| from approximate momentum balance. Energy weighting breaks this symmetry. Predict |mean Qₑ| above 10% of |original Qₑ|. Report the reduced moment separately. No plasma evolution.

**[All alignments](t180_alignment.json) · PRELIMINARY · three HIT.** At the five check points the worst error relative to each map's largest absolute value is 2.90 × 10⁻⁸. The original has the unique lowest Eᵧ power among 9,216 positions. The mean power over offsets is 26.59 times the original. It equals the sum of the two separate field powers in T-179. An independent pass over the saved maps checked the mean, rank, origin and all five direct comparisons.

| Moment × 10⁶ | Original | Offset mean | Original minus mean |
|---|---:|---:|---:|
| Γₑ | +208.97 | +0.17 | +208.80 |
| Qₑ,E | +332.67 | +433.52 | −100.85 |
| Qₑ,B | −87.60 | −145.99 | +58.39 |
| Qₑ | +245.08 | +287.54 | −42.46 |
| Qₑ−Γₑ | +36.11 | +287.36 | −251.26 |

The offset mean leaves 0.083% of the original Γₑ and 117.3% of Qₑ. Weighting the electrons by perpendicular energy changes which correlations cancel. The reduced moment is especially sensitive. Just 33 offsets have Qₑ−Γₑ at or below the original, including the original itself. That rank was inspected after scoring. The offsets break force balance, and the offset mean is a mathematical decomposition of the instantaneous flux. The result supplies neither a long-time transport coefficient nor a measure of plasma heating.

**Decision for the evolving runs.** Retain T-175's original gates on D and Qₑ. Inspect Qₑ−Γₑ and both drift terms alongside them on the same times. Any species attribution needs an independent draw before being used to choose a remedy. Preserve the physical alignment in the next causal control. The T-179 scramble and T-180 shifts each change the spectrum substantially.

## T-181 · Does the ion-only increment persist?

**Exposure.** The eight primary spans and both T-175 clocks were available for A, B and I. The earlier T-169 saturation summaries and T-175 post-peak means use some of the later samples. Only the time axes were checked for the remaining coverage before this forecast. E was running. These are related measurements on the same trajectories.

Use the untrimmed mean of all 89 samples immediately following the common-clock window, indices 768 to 856 inclusive at steps 87 times the index. A ends there. Verify every timestamp and archive against the T-175 component records. Retain the last 32 samples as a descriptive check. For each of D, Qₑ and Qₑ−Γₑ report the primary and late signed increments, retaining the components of both energy moments. Use the primary 280-point means as denominators.

**Forecasts for seed 1.** For D and Qₑ together expect (1) |I−A| below half of its own primary magnitude, (2) B−A above half its own positive primary value, (3) E−A above I−A in the 89-sample interval. Each forecast needs both quantities. A zero reference makes the corresponding ratio inconclusive. The third forecast awaits E. Preserve the original T-175 score regardless of the late result. A large reversal counts against the first forecast.

**[Result](t181_late.json) · PRELIMINARY.** The ion-only fading forecast misses for both quantities. The joint persistence forecast passes for both. The larger electron-only forecast misses on both. All figures are changes from A in 10⁻⁶ box units. A second analysis selected the same samples by integer step, checked archive hashes and reproduced every mean from the raw columns.

| Change | Primary | Following 89 | Late / primary | Last 32 |
|---|---:|---:|---:|---:|
| I−A, D | +107.58 | +121.22 | 1.127 | +90.67 |
| I−A, Qₑ | +37.90 | +35.19 | 0.928 | +27.65 |
| I−A, Qₑ−Γₑ | +16.39 | +10.94 | 0.667 | +9.51 |
| E−A, D | +36.68 | +23.62 | 0.644 | −49.45 |
| E−A, Qₑ | +12.07 | +7.52 | 0.623 | −6.35 |
| E−A, Qₑ−Γₑ | +4.74 | +2.80 | 0.592 | +3.54 |
| B−A, D | +259.57 | +168.30 | 0.648 | +116.47 |
| B−A, Qₑ | +78.76 | +55.18 | 0.701 | +38.73 |
| B−A, Qₑ−Γₑ | +26.84 | +21.55 | 0.803 | +15.46 |

The final 35 primary samples alone had I−A of −26.54 for D and +5.63 for Qₑ. The subsequent rebound refutes H-60 over the specified interval. Late I−A in Qₑ is +56.25 electric and −21.06 magnetic. The reduced increment falls further than Qₑ itself. The last 32 also show sensitivity to the choice of endpoint. They have no separate vote. E−A reverses sign in the last 32 for D and Qₑ. The reduced moment remains positive.

## T-182 · Does the species ordering repeat?

**Exposure and design.** The seed 1 factorial and T-181 and both seed 2 equal-count controls are known. Before either mixed run, freeze the T-175 procedure on the other T-169 marker draw. Retain the same prescribed phases, both donor fingerprints and the starting-field checks. Run I then E to 87,000 steps. Compare with A and B of seed 2 only. Keep indices 488–767 inclusive. B peaks 29.582 Ωᵢ⁻¹ before that interval, so show the development flag and preserve the secondary peak + [30,130] blocked means. Report both drift terms and Qₑ−Γₑ on both clocks.

**Three separate forecasts on the fixed clock.** Require fᵢ > fₑ for D and Qₑ. Expect neither species to reach 0.75 on both. Expect B−I−E+A strictly positive for both. Use signed fractions as in T-175. A zero joint gap makes fraction forecasts inconclusive. Keep draws separate. A reversal of ordering warrants checking timing and sampling before selecting any species-specific test. Agreement warrants an alignment-preserving test of feedback. Neither score by itself identifies a dissipative mechanism.

**[Seed 2 result](t182_species_score.json) · PRELIMINARY · HIT, HIT, MISS.** I and E each completed 87,000 steps in 51.2 and 74.1 minutes respectively. Both starts agree with the two field references within 3.01 × 10⁻⁸. Both sets of 1,001 samples and initial arrays pass their archive hashes. Peaks for I and E are at 101.095 and 87.309 Ωᵢ⁻¹. B retains the development flag. Independent sums reproduce the [interim I result](t182_ion_only.json), the four means, peak times, blocked errors, fractions and drift components on both clocks.

| Quantity | I−A, fixed × 10⁶ | Fraction of B−A | I−A, matched age × 10⁶ | Fraction of B−A |
|---|---:|---:|---:|---:|
| D | +201.30 | 68.52% | +186.53 | 77.53% |
| Qₑ | +55.59 | 66.24% | +50.37 | 74.62% |
| Qₑ−Γₑ | +15.33 | 60.89% | +13.06 | 67.38% |
| Qᵢ anchor | +30.85 | 75.57% | +29.19 | 82.10% |

| Quantity | E−A, fixed × 10⁶ | Fraction of B−A | E−A, matched age × 10⁶ | Fraction of B−A |
|---|---:|---:|---:|---:|
| D | +98.95 | 33.68% | +143.69 | 59.72% |
| Qₑ | +24.23 | 28.87% | +36.53 | 54.12% |
| Qₑ−Γₑ | +4.45 | 17.67% | +7.80 | 40.24% |
| Qᵢ anchor | +17.39 | 42.59% | +22.08 | 62.09% |

On the fixed clock, the electric and magnetic changes in Qₑ are +76.63 and −21.04 for I−A, +32.22 and −8.00 for E−A, in 10⁻⁶ units. The interaction B−I−E+A is −6.46 for D and +4.11 for Qₑ (−2.20% and +4.89% of the corresponding gaps). Omitting the same 35 samples in each run, one of eight spans at a time, gives ranges −22.29 to +4.18 and +1.91 to +6.60 respectively. These are sensitivity ranges. The matched-age interactions are −89.63 and −19.40. The sign of the Qₑ interaction depends on the window.

The ion-only change exceeds the electron-only change for D and Qₑ on both clocks in both draws. No species reaches 75% on both primary quantities. Even at matched age the seed 2 ion fraction for Qₑ is 74.62%. The near coincidence of the fixed-clock Qₑ−Γₑ ion fractions (61.06% and 60.89%) was noticed after inspection. The corresponding electron fractions move from 17.64% and 17.67% to 28.95% and 40.24% at matched age. Keep both clocks and both draws separate. These results qualify a controlled test of ion feedback. The sign of the error relative to a physical plasma remains open.

## T-183 · Perturb the weights and preserve the initial field

**Exposure.** T-172, T-173 and T-177 to T-181 are known. T-182 I is running. This is a feasibility check on the T-172 state at step 39,498. No evolution or choice of remedy.

For each ion cell project a fixed PCG64(183) random sign vector off the span of the original weight and the four bilinear corner shapes multiplied by each of 1, vₓ, vᵧ, K, K vₓ and K vᵧ, with K = v²/2. Normalise the resulting global vector u to half the original weight norm. Compare w, w+u and w−u on the same markers with every other coordinate and the entire electron state fixed. Reject any weight ≥1. Orthogonality to w gives ⟨(w±u)²⟩ = 1.25 ⟨w²⟩. Linear deposition should preserve density, current, energy and kinetic energy flux at every node. In particular the same density implies the same electromagnetic solve. The ion anchor uses energy times Eᵧ at the marker, so the energy constraint protects that diagnostic too.

**Forecasts.** Both ratios within 10⁻¹⁰ of 1.25 and relative L2 changes below 10⁻¹⁰ on each independently deposited FP64 grid. On the production CPU path expect relative L2 changes below 10⁻⁵ for vector E and δB, and fractional changes below 10⁻⁵ on each of the six T-177 channels for both signs. Check the unmodified state against T-177 first. The projection is a prescribed change to higher moments. It can change entropy and the subsequent collisionless response. Its amplitude has no calibration to a lost marker count.

**[Frozen result](t183_ion_projection.json) · VERIFIED for this construction.** Four HITs. The cell populations span 87 to 179. The rms change is 0.042631 against an original rms weight of 0.085261. Both mean-square ratios are 1.25. The worst relative shifts are 5.46 × 10⁻¹⁶ or less across six nodal moments, 2.26 × 10⁻⁷ in E, 8.89 × 10⁻⁸ in δB and 2.66 × 10⁻⁷ across the six fluxes. An independent sum over each cell and corner gives at most 5.17 × 10⁻¹⁵ relative residual across the constraints. It reproduces the field and flux shifts from the archives. A separate least-squares calculation checks the projected signs on a synthetic grid.

**Post hoc limitation.** The mean of −ln(1−w)−w increases by 25.62% and 25.60%. Response to this perturbation could include release of the added free energy. A co-located control can match the entire pooled initial weight distribution and cancel the perturbation in the represented distribution.

## T-184 · Can the solver carry the added variance invisibly?

**Analytic benchmark before a dynamic test.** Duplicate each ion at half its statistical mass. Assign one copy w+u, the other w−u, with u from T-183. The two copies have the same initial position, velocity and orbit coordinate. Each feels the same acceleration and their weights obey ẇ = (1−w)F along that orbit. Their mean therefore obeys the original equation. Linear charge deposition gives the original source. Each Runge–Kutta stage preserves this identity in exact arithmetic. The pooled weights at the start equal those of two separately evolving boxes given the opposite signs. Only the co-located case forces both signs to experience the same field history.

**Forecasts.** Use a small CPU electromagnetic box with an oblique seed, production timestep and cell size, 8² cells, 128 ions and electrons per cell. Run 87 steps on each grid precision. Compare the original, the co-located pair, and separate plus and minus runs. Use the L2 norm of each concatenated history across steps 0–87. Require co-located E and δB and each of Γᵢ, Qᵢ, Γₑ and Qₑ within 10⁻⁵ on the single grid and 10⁻¹⁰ on the double grid. Require equal initial pooled entropy to relative 10⁻¹² and mean-square ratio 1.25 within 10⁻¹⁰. Expect separate-sign E histories to differ from one another by over 1% of the original E norm on each precision despite matching E to the same precision tolerances at step zero. Report the even Qₑ response descriptively. No forecast for its sign.

**[Paired benchmark](t184_paired_ions.json) · VERIFIED on this small box.** All three forecasts pass on both grid paths. The initial twin weights equal the concatenated separate weights exactly, with 1.25 times the original mean square. The independent check recomputed the entropy, initial pairing, history norms and verdicts from all eight saved archives.

| Grid | Worst twin error over six histories | Worst initial E error, separate signs | E history separation / original norm | Even Qₑ response / original norm |
|---|---:|---:|---:|---:|
| Double | 3.78 × 10⁻¹⁶ | 2.46 × 10⁻¹⁶ | 12.476% | 0.05145% |
| Single | 1.00 × 10⁻⁷ | 8.04 × 10⁻⁸ | 12.476% | 0.05145% |

The even response is (Qₑ⁺ + Qₑ⁻)/2 − Qₑ⁰. It removes the part linear in the signed perturbation. Its mean here is +8.91 × 10⁻¹⁰ on both paths. The large field separation by itself says little about the average change in energy flux. Identical pooled squared weights can accompany very different fields because co-location determines how the sources cancel. This defeats any universal inference from the weight statistic alone. The test covers 0.287 Ωᵢ⁻¹ of a manufactured wave. A production test would require both signs, an unperturbed history and a repeatability check, with the decision on species held until T-182.

## T-185 · Does an initially invisible ion perturbation suppress transport?

**Conditional design.** The design was frozen with T-182 I and T-184 known, before the E result. Proceed if both draws retain the larger ion-only fraction on D and Qₑ on the fixed clock. If either ordering reverses, examine timing and sampling before choosing the species. The calibrated control here is cancellation at a given initial variance. No mapping from the perturbation to an effective marker count is assumed.

Restore the T-172 branch at step 39,498 with every electron and its ring preserved. Use the exact T-183 direction u. Run base (unaltered), twins (two co-located half-mass copies per ion with w±u), plus and minus (one sign each). Run the same production grid and step for 27,318 more steps, every-step diagnostics. Compare the initial E and δB to T-183 on the CPU and each of the six direct fluxes. Require relative errors below 10⁻⁵, mean-square ratios 1 for base and 1.25 otherwise within 10⁻¹⁰, exact pooled initial weight identity, and no weight ≥1 initially. A failed prerequisite stops the comparison.

**Primary window and forecasts before launch.** On absolute steps [42,456, 66,816), average all 24,360 samples at equal weight. For each of D and Qₑ call the five means R (original dense T-172), B (base), C (twins), P and M. Require finite positive R, B and C. Predict both control shifts, B/R−1 and C/B−1, below 3% in magnitude for both quantities. Define the signed even response as ((P+M)/2−B)/B and the odd response as (P−M)/(2B). Predict an even response below −5% in Qₑ and separately below −5% in D. The 5% screen is motivated by the size of the count effect and the 25% variance injection, not a fitted extrapolation. If the control test fails, label the two response predictions INCONCLUSIVE and report all shifts. Use strict thresholds. Report both signs individually, the half-difference, shifts against C, and both control shifts. A mean crossing −5% with just one sign below B requires replication before any attribution.

**Checks and interpretation.** Report Qₑ−Γₑ on the scale of B's Qₑ, the ion anchor, electric and magnetic components, and the two halves of the window descriptively. Record the early response separately. Preserve the per-step diagnostics, including the potential spectrum by |kᵧ|. These are one state and one perturbation direction. Agreement across signs would motivate another direction and an amplitude check. Failure would weigh against this specific feedback route. Neither outcome by itself settles the direction of the continuum bias or a physical heat-loss coefficient.

**Readiness.** The [start builder](../scripts/t185_start.py) reconstructs the four states from T-172 and the T-183 archive. The [driver](../scripts/t185_replay.py) and [scorer](../scripts/t185_score.py) passed a synthetic end-to-end record check. Independent sums over the stored T-172 reference give D = 0.00076435527 and Qₑ = 0.00016504528 on the primary window, agreeing with T-172. At the split, the ion and electron mean squares are 0.00726950 and 0.00724889. Both T-182 orderings qualified. The GPU replay started at 13:20 UK. The base start agrees with the reference fields and fluxes within 6.62 × 10⁻⁷. All four arms completed in 4,661 active seconds. Archive hashes, recorded starts, independently summed means and verdicts agree.

**[Result](t185_score.json) · PRELIMINARY.** Each entry is a percentage change. Both control comparisons pass on the full primary window. The last two columns use the average of the two separate signs.

| Quantity | Base vs original | Twins vs base | Plus vs base | Minus vs base | Mean vs base | Mean vs twins |
|---|---:|---:|---:|---:|---:|---:|
| Qₑ | −1.334 | −1.089 | −4.896 | −5.507 | −5.202 | −4.158 |
| D | −1.240 | −0.541 | −3.685 | −4.205 | −3.945 | −3.423 |

The −5% forecast hits for Qₑ by 0.202 percentage points and misses for D. Both signs lower both quantities. For Qₑ, the odd part is +0.306% and the even part combines −7.637% electric with +2.435% magnetic. The paired change in Qₑ−Γₑ is −1.543% of base Qₑ. Thus most of the change accompanies particle transport.

Qₑ shifts by −7.065% and −2.784% in the two halves. Twins vs base shifts by −3.703% and +2.304% in those same halves. Treat the apparent fading cautiously. Against twins the full response is below the 5% scale in magnitude. This one direction affects flux at fixed initial fields, with weak evidence for a specific size. No conversion to a marker-count correction or total heat loss follows. D35 puts the energy measurement ahead of extra perturbation scans.

## T-186 · Dynamic timestep and mesh sensitivity at fixed physical cutoff

**Exposure.** The T-172 reference, T-173 local work check, T-178 frozen grid results and T-182 split are known. The T-185 base start passed. No T-185 evolved means have been read. This check applies to the unperturbed trajectory whatever the result of the signed perturbation.

Replay the same T-172 state at step 39,498 through original step 66,816. Keep the 1,179,648 markers per species, both position and weight arrays, ring samples, box size, physical cutoff and retained integer modes fixed. Compare to the unperturbed T-185 base B and show the T-172 original R separately. Refine one setting per run.

| Arm | Grid | Δt ω_LH | Steps | Save every |
|---|---:|---:|---:|---:|
| B | 96² | 0.2 | 27,318 | 1 |
| time | 96² | 0.1 | 54,636 | 2 |
| mesh | 192² | 0.2 | 27,318 | 1 |

Use the original cell origin. At 192² the same markers give 32 per cell and the same number per physical area. Refinement changes CIC deposition, interpolation and shape correction even with the same modes. At each resolution require the six starting flux channels to match its own T-178 unshifted CPU solution within 10⁻⁵ relative, and E and δB to match the same-grid CPU fields within 10⁻⁵ relative L2. Check the marker and ring identities against B.

**Predictions before either refinement.** Compare 24,360 samples at the original timestamps [42,456, 66,816). Require positive R and B for D and Qₑ and both absolute B/R−1 shifts below 3%, else all four predictions are INCONCLUSIVE. For each arm and separately for Qₑ and D predict |arm/B−1| < 5%. A zero or negative refined value misses. The 5% scale matches the T-185 response threshold. Report signed changes, the two halves, early interval and comparisons against R. Include the ion anchor, Γₑ, Qₑ−Γₑ and both drift parts. Scale reduced changes by the corresponding reference Qₑ. A miss calls for checking that refinement on a second realisation before attributing a small response to feedback. Agreement on one evolved state leaves onset, cutoff dependence, realisation scatter and absolute convergence open.

**Starting checks.** Both [configurations](../scripts/t186_start.py) retain the same 1,636 stored mode pairs. Both CPU deposits reproduce all six T-178 origin channels exactly. The two ion hashes match the T-185 base start, as do both electron hashes including ring data. The [driver](../scripts/t186_replay.py) and [scorer](../scripts/t186_score.py) are covered by 65 targeted checks including the start tests. Independent sums match the T-185 and T-186 scorers on synthetic records. Both B/R checks passed.

**[Result](t186_score.json) · PRELIMINARY.** All four predictions HIT. B reproduced R within 1.24% for D and 1.34% for Qₑ. Separate sums of the archived arrays reproduce the means, components and decisions. Each comparison uses the same 24,360 instants, with identical markers, initial state and physical cutoff. Changes are relative to B. Electric and magnetic changes use B's total Qₑ as denominator.

| Refinement | D | Qₑ | Electric part | Magnetic part | Qₑ change in first / second half |
|---|---:|---:|---:|---:|---:|
| Half timestep | +0.33% | +0.36% | +2.31 pp | −1.95 pp | +0.27% / +0.48% |
| 192² grid | +3.83% | +4.90% | +6.58 pp | −1.68 pp | +4.42% / +5.53% |

The mesh shift clears 5% by just 0.098 percentage points on the specified full span. Its size is comparable with the T-185 even response. The finer mesh has 32 markers per cell per species at unchanged physical sampling. This one developed state leaves onset, cutoff sensitivity and the magnitude of the remaining bias open. Proceed to the [species count trial](../notes/marker_qualification.md).

## T-187 · Particle transport and the orbit-centre proxy

For the flat-temperature nonlinear ion push K = v²/2, ξ̇ = vₓ − Eᵧ and K̇ = E·v. Let P = ⟨wK vₓ⟩, A = ⟨wK Eᵧ⟩, H = ⟨ξ wK⟩, W = ⟨ξ w E·v⟩ and S = ⟨ξ K (1−w)(d Eᵧ + E·v)⟩. Then Ḣ = P − A + W + S. Compare the endpoint change to trapezoidal integration, normalising by the integral of the sum of the four absolute terms.

Before measurement, require the independent A to match the solver within 10⁻¹². Put vₓ = ±1, vᵧ = ξ = 0 at each grid node and w = 0.002 cos(4πy/Lᵧ) + b vₓ. For b = ±0.005 expect P = b/2 within 10⁻¹² and |A| < 10⁻⁹ at the start. Require <1% closure on both 16 full and 32 half steps for both signs, and separately on one full and two half steps from T-172 step 39,498. This measures an instantaneous frame difference. Secular heat transport still needs the energy balance over a developed window.

**[Result](t187_ion_flux.json) · PRELIMINARY.** The signed construction and both manufactured balances pass. The largest manufactured error is 0.000204%. The evolved balance misses the joint 1% requirement. The one-step residual is 2.162% of the stated scale, falling to 0.0630% with two half steps. Independent summation of the refined endpoints alone gives 1.685% on that same trajectory. Quadrature matters. These short intervals cannot establish an order of accuracy.

Direct summation of the archived ions gives P = 1.37120 × 10⁻⁴ at the split. The T-178 anchor is 1.98800 × 10⁻⁴. P is 31.03% lower at that instant. Over the two half steps P averages 1.32233 × 10⁻⁴ and A averages 2.00441 × 10⁻⁴. The fine residual is 1.20% of the integrated difference. A single interval of length 0.00330 Ωᵢ⁻¹ cannot measure secular heat loss. [T-200](t200_score.json) resolves both ion moments, storage and source terms on short dense replays. [T-202](t202_ion_windows.json) tests the sign disagreement in the parent histories. The full-window source integral remains unresolved at the saved cadence.
