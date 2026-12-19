# D39 · Which FRC idea earns the next test?

**Decision for the D–T programme.** [T-240 and T-241](../findings/direction_d_screens.md) leave every FRC route parked or blocked at the tested point. The live D–T comparison is the pumped tandem mirror. Reopen B with a retained multimode state, E with a full compressed history and C + D with a credible route to large size. Even perfect sharing leaves the 17 cm cell short on heat confinement.

This document records candidate tests only. All proposed tests are local, with time estimates for execution after preparation. Reconsider the next test when evidence changes. Keep this list outside the blind invention round.

## Two rankings

The columns reproduce the [Opus review](../records/COUNCIL_LEDGER.md) of [A–E](../findings/frc_options.md), [the hot module](../findings/frc_scale.md) and [Neon's five ideas](frc_inventions.md). Promise ranks the potential engineering payoff if the mechanism works. Ease ranks the cost of the first useful rejection test, including access to inputs. **1 is highest promise or easiest rejection.** These are judgements. The action column incorporates the evidence checks below. Two proposals share a row when they would consume the same test.

| Concept | Promise | Ease | Best evidence and first reason to stop | Action |
|---|---:|---:|---|---|
| Beaded Necklace · small FRCs in one mirror solenoid | 1 conditional | 6 | A shared field could catch alphas between cells. Even perfect sharing leaves the example short on thermal confinement. | Park T-239 for this host. Reopen only under the conditions below. |
| B · flow and toroidal field | 2 | 8 | Largest interesting simulation used only harmonics 0–1. Multimode R2 and R4 shed about 70% of plasma energy. | Park pending a sustained profile or a measured driven cycle. |
| E · compressed pulse, including Two-Stroke merger and recovery | 3 | 3 | Merger is demonstrated. The available kinetic energy rules out the cold merge-only shortcut at the reported speed. | T-240 misses Q10 at the specified plateau. Require a supported time history. |
| C + D · close shell and energetic ions | 4 | 9 | Several modes controlled at thermal S* = 18 with current maintained. The example at plant output needs about 173. | Direct orbit scaling needs 33–73 MeV deuterons. Park wall design. |
| Brushless Motor · odd-parity rotating magnetic field | 5 | 5 | Current drive studies exist. A conducting shell also screens the applied field. | Price delivered current at the null and available penetration for a surviving host. |
| Spin-Dryer · rotating liquid conductor | 6 | 4 | A rotating copper wall slowed a resistive instability in a different device. Return paths around both ends and fast internal tilt remain open. | Conditional shell option. Check current closure and relative mode speed before fluid work. |
| D · beams alone | 7 | 7 | Tilt simulation at S* = 16.1. Beam replacement can consume the heating allowance. | T-241 stops at beam energy. Reopen for a different stabilising mechanism. |
| A · hollow current profile | 8 | 10 | The static criterion lacks adequate support in three dimensions. | Retain as a shaping ingredient. Require multimode evidence to promote. |
| Hot modular C + D | 9 | 2 | At 20 keV the 17 cm cell needs at least 0.20 s even with all alphas heating fuel. | Fails the empirical screen. |
| Kapitza shaker · rapid field modulation | 10 | 1 | The simple torque model needs modulation beyond the no-reversal range. | Park that form. Require a different torque law to reopen. |
| C · passive shell alone | — | — | Internal distortions survive in the shell calculations. | Included in C + D. |
| Static elongated Hill reference | — | — | [T-237](../findings/t237_hill_stability.md) found no supported tilt control near S*/E ≈ 20. | Reference only. |

S* measures radius in ion inertial lengths. Compare the density convention and elongation E in the [scale table](../findings/frc_scale.md). No rank implies an engineering credit or a probability of success.

## Small cells and the necklace

**PRELIMINARY · fails on empirical energy confinement.** The [illustrative 20 keV, 4.13 T cell](../findings/frc_scale.md) has thermal energy 132 kJ, 2.9 MW fusion, 0.29 MW absorbed auxiliary allowance, about 0.58 MW alpha power and 0.038 MW bremsstrahlung. With 20% reserved, the required thermal energy confinement time is

τ_req(f) = 0.132 MJ / [0.8 (0.29 + 0.58 f − 0.038) MW].

Here f is the fraction of alpha birth energy deposited in useful fuel across the train. The endpoints are about 0.66 s at zero deposition and 0.20 s at full deposition. Perfect sharing can improve this requirement by at most 3.3 times. For identical cells the energy and available heating both scale with cell count. Moving heat between them leaves that sum unchanged. A train that also reduces thermal losses needs a separate mechanism and measurement.

* [FRX-C/LSM](https://www.osti.gov/servlets/purl/6932660#page=3) gives a fitted energy lifetime around 100 µs at 14–18 cm, about 2,000 times short even at full deposition. This is a size comparison with a much colder plasma.
* A separate pencil check uses the [LSX hot row](frc_measured_corner.md#L36) at 0.143 m, 0.76 T, 1 keV deuterium ions and 52–74 µs **energy** confinement. Hold the separatrix-to-coil radius ratio fixed in the [Hoffman–Slough cross-device fit, Fig. 10](frc_measured_corner.md#L217). With ρᵢ ∝ √(mᵢTᵢ)/B, the lifetime multiplier is [(0.172/0.143) √((4.13/0.76) √(2 × 1 / (2.5 × 20)))]¹·⁹⁷ ≈ 1.56. That gives **81–116 µs**. The field increase largely cancels the higher ion momentum. This extrapolation across shape, heating method and temperature is a prioritisation check. A physical upper bound remains unknown.
* The [C-2W programme](https://www.alcf.anl.gov/science/projects/validation-stability-simulations-and-predictive-scaling-toward-next-step-frc) is testing the extension of electron confinement trends. A system-wide thermal lifetime requires ion losses, absorbed drive, stored fast-particle energy and the profile. Pulse duration and particle lifetime cannot supply that number.

**T-239 deferred.** A credible host estimate within a factor of three of the full-deposition target (about 67 ms here) earns a review. For orbits, require an attainable thermal lifetime range in which the host fails with its own alphas and could pass with shared alphas. Recompute both limits for that host. If it already passes unaided, use the simpler layout.

1. First bound access between two cells at fixed energy and canonical angular momentum in a specified static axisymmetric field. Require a connected path through the throat to dense fuel clear of the wall. Give every eligible alpha its residual energy once. Stop if that optimistic extra power cannot cover the deficit. Estimated CPU under a minute once the field exists.
2. Only after that, adapt T-232 for the shared solenoid, mirror ends and material sinks. Count unique returns, energy entering adjacent fuel and losses per pass through the null. Verify the uniform-field orbit, energy, canonical momentum and step refinement. A collisionless return gives an upper bound on available energy. Require slowing in fuel to claim deposition. Estimate a 5–15 minute GPU pilot from T-232, subject to field cost and Opus review before booking. No seed repeat.
3. Competing use is the compression test below. The current host gives the same decision for every orbit outcome, so even the cheap access calculation waits.

## What can change the decision now?

**E and Two-Stroke · reopening conditions after T-240.** The [abstract of Slough, Votroubek and Pihl (Slough2011)](https://doi.org/10.1088/0029-5515/51/5/053008) reports a 600 km/s relative speed for the two merging FRCs and subsequent compression. For equal incoming masses, our estimate uses 300 km/s per stream in the centre-of-mass frame. For equal D–T we obtain ½ mᵢv² ≈ 1.17 keV per ion. Sharing that energy equally between electrons and ions gives a temperature increment of **0.39 keV**. Keep preheat, compression and magnetic release explicit.

* For scale, a uniform 20 keV equal mixture paid for once at 3 nᵢ kT per volume, with no losses during the hot interval, needs nᵢ Δt = 120 kT / (⟨σv⟩ E_fus) for integrated plasma Q = 10. Using [Bosch–Hale](https://doi.org/10.1088/0029-5515/33/12/513) at about 4.33 × 10⁻²² m³/s and 17.6 MeV gives 3.15 × 10²⁰ s/m³, or 315 µs at 10²⁴ m⁻³ and 31.5 µs at 10²⁵ m⁻³. These examples hold the hot state fixed. A real compression history changes the target.
* Next obtain one consistent history of n, T, volume, field, elongation, input energy, recoverable energy and mode growth through formation, compression and expansion. Use measured ranges or explicit bounds. Estimate 1–5 CPU minutes for quadrature and refinement. Reproduce the flat case and close the cycle energy balance. Integrate n_D n_T ⟨σv⟩ E_fus over volume and time until disruption. Compare integrated growth with ln(allowable amplitude / initial amplitude) for the specified mode. [Compression can amplify tilt](https://arxiv.org/abs/2506.20443). Missing growth data leaves stability open.
* A useful guard against mixing inputs is [Slough et al., NIAC Phase I, Fig. 7](https://www.nasa.gov/wp-content/uploads/2017/07/niac_2011_phasei_slough_fusionrocket_tagged.pdf#page=15). The anticipated axial-compression endpoint pairs 1.4 × 10²⁵ m⁻³ with **Tₑ + Tᵢ = 15 keV** and 410 T. With equal temperatures each species would be at 7.5 keV. The 20 keV timing example above cannot be assigned to that endpoint. The table is a design projection and supplies no measured hot dwell time.
* Reject that pulse if even optimistic pre-disruption yield misses ten times the externally delivered plasma energy. Separately divide the remaining electrical deficit after usable fusion conversion by the genuinely recoverable expansion energy, counting each joule once. A required recovery efficiency above unity rules out the cycle. A survivor earns a drive and repetition-rate budget. Avoid a pulse sweep without an anchored history.

**B · parked.** [Table I and Fig. 10](../findings/frc_options.md) quantify the shrinkage and flux losses. Reopen on a measured or simulated post-relaxation radius, density, pressure, flux and flow with mode coverage and elapsed time. Recompute size and fusion power at that state. For periodic recharge, replacing just 1% of the reference 70.70 MJ consumes 6.83 ms of the full 103.57 MW allowance. Use the actual state's absorbed drive and time-averaged fusion power for a verdict. Stop if required drive alone exceeds P_fus/10. Budget minutes for arithmetic once sourced. No new 3D code.

**D and C + D · reopening conditions after T-241.** Obtain required beam current fraction, orbit-averaged current per particle, energy, residence and loss times, and coupling. Maintaining the same relative beam orbit size at fixed temperature, beta, species and pitch costs about (173/18)² ≈ 92 times the directed energy per particle. Use the required inventory times energy divided by energy replacement time. Account for particle escape and thermalisation once, and distinguish absorbed heating from injector electrical draw. Compare the optimistic required absorbed power with that host's P_fus/10 after other demands. Stop on excess, otherwise require stability evidence at the new size. Allow 1–5 CPU minutes. An unknown current fraction leaves the power check open.

**Conditional extras.** The [rotating wall and odd-parity drive](frc_inventions.md) get a desk check on a surviving host. Check end-current paths and |ω − nΩ_wall| τ_wall for a slow resistive mode, then check how much applied rotating field reaches the required radius through that same conductor. Charge real losses to the plant. In the rigid shaker model θ″ = γ²[1 + h cos(ωt)]θ, stabilisation needs h > √2 ω/γ for ω ≫ γ. That excludes h ≤ 1. Any new mechanism needs a torque law and real dissipation budget.

**Boundary transport.** [T-238](../findings/c16_ion_transport.md) supplies zero guaranteed savings. The full strip and ion-current calculations await a surviving layout whose power allowance depends on them. No paid allocation proposed.

## T-242 · can the missing waves erase the profile benefit?

[T-242 passed](../findings/t242_resonance.md). This bounded D38 check would have parked the lever if the reduction fell to 10% or less. The 37.79% reduction at matched age retains the profile comparison for future design work. No guaranteed saving.

One paired draw at pressure slope 0.50. Keep T-210's grid spacing, radial width, particle counts per cell, physical cutoff and time grid. Select 180 cells in y for simultaneous resonances in the W mixed and H density-only profiles. The same 99 T-167 starter waves snap to the closest y bins in both arms. Neither target is directly seeded. Check field sums against a separate double precision solve. [Linear preflight](../findings/t242_modes.json) passed at 1.066 and 1.032 times the respective T-216 strip rates. The shorter box omits lower wavenumbers and other sidebands. This tests a specific pair of resonances, leaving the literal strip open.

W cleared the [lab row](../records/LAB_RECORD.md) gates and archive readback before H started. Growth of ion density at the target establishes activity in that spatial mode. Coupling from shorter waves can also populate it. Report signed flux by band and avoid attributing a particular frequency branch from spatial power alone. The comparison uses each arm's own peak + 30 to 130, with the fixed window and anchor alternative reported separately. Reference W/H about 0.61 is descriptive.

**Closed.** [Scorer](../scripts/t242_score.py) and [independent check](../scripts/t242_cross.py) agreed. Both arms have full coverage and verified archives. No extension, third arm or repeat.
