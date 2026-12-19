# D39 · Which field-reversed configurations deserve the next D–T check?

**PRELIMINARY · Desk review.** Park the five routes at the [campaign decisions](../notes/frc_test_campaign.md). B survives relaxation with large losses of energy and flux. C + D shows complementary mode control at much smaller size than the power budget suggests. See the [scale check](frc_scale.md) and [pulse and beam tests](direction_d_screens.md).

[The static Hill case](t237_hill_stability.md) remains blocked. Its 3.5 T example clears a conservative alpha deposition requirement under the assumed confinement time. The thermal ions have small orbits relative to the column, leaving inadequate evidence of kinetic tilt control at that scale. A field change moves both orbit sizes together. A fresh equilibrium needs its own stability, alpha deposition and heat accounts.

## The five options

### A · Hollow current around a weak-field core

**Park shaping alone.** [Cobb, Tajima and Barnes](../notes/Cobb_1993_IFSR-608_Profile_Stabilization_Tilt_Mode_FRC.txt#L661) found a favourable combination of a hollow current profile and high pressure at the last closed field line. That puts hot plasma on field lines with an escape route. The old static shape criterion lost its predictive value when [more plasma motions were allowed](../notes/lit_global_stability_digest.md#L20).

Keep the hollow profile as a possible ingredient. Reopen it as a standalone route when a force-balanced profile shows stability to three-dimensional perturbations with an affordable heat exhaust and current supply. The regular thin-shell family around a broad field-free core failed the T-334 screen. Other profiles remain open.

### B · Elongated plasma with flow and oppositely directed toroidal fields

**Park the relaxed case.** The often quoted S*/E = 16 example allowed only toroidal harmonics 0 and 1. [Omelchenko, Schaffer and Parks, Table I](../papers/Omelchenko_Schaffer_Parks_2001_Nonlinear_Stability_FRC.pdf#page=4) report s* changing from 4.5 to 1.6, 10 to 2.7, 5 to 2 and 12 to 2.8 in R1–R4. This lower-case s* counts ion gyroradii between the field null and separatrix. Converting it to our full-radius S* = a/dᵢ needs the relaxed geometry and density. [Fig. 10](../papers/Omelchenko_Schaffer_Parks_2001_Nonlinear_Stability_FRC.pdf#page=7) shows roughly 20% and 18% of the trapped flux remaining in R2 and R4, with about 30% of plasma energy in each, read by eye at their respective endpoints. These are simulation results. [Steinhauer, p. 13](https://doi.org/10.1063/1.3613680) distinguishes the mode sets.

The useful state to assess is the one **after** relaxation. Require pressure, persistent flow and fusion rate at the surviving flux. A one-off energy loss can amortise over a burn. Repeated drive needs a cadence and energy per event. [Ahmadi et al.](https://doi.org/10.1088/1741-4326/ae11c7) give a concrete driven alternative in 3D Hall MHD, using repeated merging to restore shear and heat ions. Charge the coupled energy once, including any useful heating, then account for injector losses separately at plant level. Park a driven version if its minimum replenishment alone exceeds the available auxiliary power.

### C · Short, broad plasma and a nearby conductor

**Use the shell to tackle the motion of the whole plasma.** In [Belova et al., Fig. 4](https://bp-pub.pppl.gov/pub_report/2001/PPPL-3500.pdf), two resistivity profiles gave critical midplane gaps of 6% and 5% of the separatrix radius in one model. That suggests 50–60 mm per metre of radius as an engineering warning. The combined case below needs its own gap. Internal distortions can persist even with a tight shell.

[MRX](https://mrx.pppl.gov/Publications/gerhardt07prl.pdf) sustained argon for about 15 poloidal flux confinement times. Lighter ions went unstable. The result matters for shaping and inductive drive. Its duration measures magnetic flux replacement, and fuel choice mattered.

### D · Directed fast ions

**Use beams where the troublesome motion is concentrated.** [Groenewald et al., Figs. 4–7](https://www.osti.gov/servlets/purl/2586639) show tilt suppression at S*/E = 4.3 in an elongated case. The [Hill reference](t237_hill_stability.md) sits around 20 at 3.5 T. The presence of fast alphas alone says little about the direction or distribution of current.

The beam energy inventory divided by its energy residence time sets a replacement power. For scale, the Hill example gives 70.70 MJ thermal and 103.57 MW of absorbed auxiliary power at plasma gain 10. An illustrative 40% beam share of combined energy would consume the entire allowance at 455 ms beam energy residence. The required share depends on where the beam current flows. Use the actual distribution for C + D.

### E · Pulsed magnetic compression

**Keep as a separate operating mode.** [Ma et al.](https://arxiv.org/abs/2506.20443) found faster tilt growth with a faster compression ramp in the cases studied. A shorter exposure can still help. Compare accumulated growth ∫γ dt with ln(allowable displacement / initial displacement) through compression and burn, then compare the fusion energy produced inside that window with the energy supplied. A pulse that ends before tilt destroys the plasma still needs to pay for formation, compression and reset. Account separately for recoverable magnetic energy and the repetition rate needed for useful average output.

## Why C + D remains interesting

[Belova et al., §3 and Figs. 2–3](https://www-pub.iaea.org/MTCD/Meetings/FEC2006/th_p3-16.pdf) and the [companion report](https://bp-pub.pppl.gov/pub_report/2006/PPPL-4150.pdf) give a direct comparison. With a close shell, the leading problem shifted from whole-plasma tilt to an internal kink near the magnetic null. Energetic ions concentrated current there. Together they stabilised modes 1 and 2. Modes 3 and 4 grew and saturated at small amplitude in the nonlinear calculation. **With current decay the plasma shrank away from the conductor and tilt returned.** That identifies a specific failure to check before buying orbit or turbulence runs.

The calculation used elongation 1.1, S* = 18, a peak beam density of 3% of electron density and directed speed around six Alfvén speeds. The current in the sustained case was maintained by assumption. A peak density fraction gives neither a volume average nor a power bill.

**Size is the catch.** As a geometric check, hold fusion power density and ellipsoidal volume fixed. Volume scales as elongation times radius cubed. Going from elongation 5 to 1.1 increases radius by a factor ∛(5/1.1) ≈ 1.66. At unchanged ion skin depth the Hill mixture's S* ≈ 105 becomes roughly 173, nearly ten times the simulated 18. This is a similarity warning only. The actual equilibrium changes the profiles. The published compact case and the Hill reference look much closer in S*/E alone. Comparing that ratio across these shapes hides the difference in absolute size relative to the ion skin depth.

**Can a smaller, denser machine close that gap?** At fixed temperature, mix, shape and normalised profiles, fusion power scales as n²a³, where n is the density scale and a is radius. Holding power fixed gives n ∝ a⁻³ᐟ² and S* ∝ a√n ∝ a¹ᐟ⁴. Halving the radius buys only a 16% reduction in S* and demands 2.83 times the density. This rules out modest resizing as a way of reproducing the published dimensionless scale at the same output. It leaves two useful questions. Does the combined mechanism work at larger S*, or is lower power per plasma acceptable? The published 18 is a demonstrated simulation point, with no established upper limit.

The decision if the scale gap can be bridged is whether a **single** compact design can satisfy all three checks below at useful output. Use a common fusion power target and report any loss of output if the machine must shrink.

1. The two 2006 accounts specify a close shell but I found no numerical clearance in their descriptions of the combined case. Recover the geometry and conductivity assumptions before setting a design gap. Fit plasma excursions, exhaust, plasma-facing protection and cooling. Check the effective conducting path through ports and joints. A conducting first wall may serve both jobs.
2. Bound the radial retreat over a current replenishment cycle. For a fixed wall at radius R and allowed fractional gap g, the plasma radius must stay above R/(1+g). For example, a 1 m plasma with a 40 mm initial gap and an illustrative 5% limit can retreat only 9.5 mm before crossing that limit. The 5% comes from the separate shell study above. Check the wall response over the growth time and current supply over the burn.
3. Require evidence that internal modes stay small at the proposed scale and price the beam and current drive together. Share any useful heating once. If the gap, current or power requirement is already untenable, park this combination.

## Boundary heat and invention

The [five FRC ideas](../notes/frc_inventions.md) include a rotating wall and a chain of small cells sharing alpha heating. Keep these exploratory options separate from the independent invention brief.

[T-238](c16_ion_transport.md) measured a split-gradient energy flux 0.487 times the electron-gradient reference at matched age in one small box. The field and flux evolved through the interval. [T-227](t227_branches.json) found growing waves on both lattices and the largest growth at the end of each sampled range. The nonlinear 64 × 512 pair remains unrun. Give no guaranteed heat reduction to a design.

First identify a candidate whose viability changes across plausible edge losses. Use its allowed power per area, attainable electron and ion profiles, geometry and existing spectra to identify the missing wavelengths. Only then consider a paired nonlinear calculation preserving the short wavelengths too. A boundary-specific discussion can examine how to realise those profiles. Keep the independent invention round solely for new concepts.
