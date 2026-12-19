# How much heat can a D–T cylinder lose through its side?

> **Fuel** · Unpolarised equimolar deuterium and tritium[^1]\
> **Geometry** · Cylindrical power balance with a finite outer shell. Separate Hill equilibrium for closed orbits.[^2]\
> **Operating point** · Reference 3 T, radius 1 m, length 10 m, Q = 10.[^3] Uniform baseline 12 keV, mean β = 0.75.[^1]\
> **Last decision** · We took closed-field linear D–T forward (D37) with zero assured transport saving.[^4]\
> **Status** · Conditional

## In plain words

We calculated how much heat a proposed straight D–T cylinder can afford to lose through its side when an outer shell occupies part of the fuel volume. At 2.5 T, the core fell short even with every bit of alpha heating retained. At 3 T, the budget cleared our assumed heat demand, but keeping electrons at uniform temperature still leaves an outward heat flow with no conduction path to carry it. The result remains conditional on actual heat transport.[^4]

A long cylinder makes the power balance easy to read per square metre of plasma surface along the side. Fusion occurs throughout the central volume, while heat escapes across the surrounding surface. A thick insulating layer sounds reassuring, except that it takes up room that could have held hot fuel; shrinking the active core therefore cuts the heat loss the design can afford per square metre.

In our calculations, the higher-field case covered the assumed loss if enough energy from fusion-born helium nuclei (alphas) stayed inside the core. The lower-field case ran short even with full alpha heating, and letting the outer shell burn added little extra power.

These numbers set a target for insulation; the actual rate of heat escape remains unknown. Closing the magnetic field also changes how alpha particles orbit. A preliminary orbit bound identified a magnetic field worth testing, but we parked the static elongated design because evidence for tilt control ran out at that size.[^5]

## Design

Plasma gain Q is the ratio of fusion power to absorbed auxiliary heating. Our power budget adds deposited alpha energy to auxiliary heating, subtracts bremsstrahlung (radiation from deflected electrons), and splits what remains between side loss and other demands. Ignition corresponds to removing auxiliary heating altogether.[^6] Our cooler stress case assumes 70% alpha deposition and holds back 20% of the remainder as reserve.[^7]

We denote the outer plasma radius by a and the edge of the active core by b. First we exclude the outer shell between b and a from fusion and radiation; next we let it burn with pressure dropping to 10% of its value at b.[^8] The balance at b sets how much heat the core can send into the shell, while the balance at a includes fusion inside the shell and spreads the total across a larger outer area.

## Variant cards

### D–T cylinder · Conditional

With uniform fuel and full alpha deposition, the reference cylinder needs an energy confinement time of 237 ms at the chosen gain, rising to 367 ms at ignition when external heating is removed.[^9] Magnetic field sets the pressure scale and therefore the density available at a given temperature, so raising the field boosts fusion power and neutron wall load together. The area that receives neutrons depends on wall placement and openings;[^10] our cylinder calculation uses the plasma surface for comparison.[^10] A side heat allowance alone leaves blanket geometry and electrical generation open.

### Radial heat allowance · Conditional

The largest local heat-flux demand does not necessarily sit at the outer edge. With heating distributed in proportion to fusion power, the integrated outward heat flow per unit area peaks at 4.42 MW/m² near radius 0.834 m.[^11] Any candidate transport law must therefore match the required heat flow across intermediate surfaces as well. For electrons at uniform temperature, diffusion with finite conductivity carries zero heat because there is no temperature gradient; an alternative mechanism such as particle transport would have to satisfy the particle balance simultaneously.

### Orbit retention · Conditional

Our separate Hill equilibrium (an analytical model of an elongated closed-field plasma) in [dossier 13](13_frc_static_and_shell.md) assumes a common confinement time of 0.578 s,[^12] with pressure dropping to zero at the last closed magnetic surface and alpha births weighted by pressure squared.[^2] Conservation of canonical angular momentum (a quantity combining particle rotation and magnetic flux)[^13] prevents some newly born orbits from reaching the edge immediately, though collisions can later scatter them onto escape paths. Our conservative estimate charges any possible escape as the alphas slow down — without a time cutoff or speed diffusion[^14] — and counts all remaining energy as lost at the end of the slowing calculation. Under those assumptions, it identifies a magnetic field worth checking for stability.

### Burning shell · Conditional

In the finite-shell model, density and either or both temperatures can fall outwards. At 3 T with 70% local deposition, the outer allowance spans 3.93–4.00 MW/m².[^15] Although the shell adds fusion power, it also expands the surface area over which heat spreads. Crediting that extra shell fusion inside the core would require evidence of inward energy transfer, and the assumed outer-edge pressure still needs a physical boundary condition outside the plasma. In a straight magnetic field, an alpha orbit can also cross the inner boundary b repeatedly before depositing its energy.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-217|How sensitive is the allowance to the profile?|Uniform full deposition against cooler fuel, 70% alpha deposition and 20% reserve.|At 2.5 T, the ceiling drops from 3.28 to 1.92 MW/m².[^1]|Computed|Preliminary ceiling|
|T-221,223|Can the core pay for the shell?|Inverted for required deposition, integrated layer fusion separately and refined radial quadrature.|Only the higher field keeps required deposition below all available alpha energy[^16]|Computed|Preliminary, prescribed demand|
|T-224|Where can a fast alpha go?|Straight axial field, absorbing outer side, exact access checked against circular orbits.|At 3 T, 15.9% of core births reach b and 2.13–2.14% reach a.[^17]|Computed|Preliminary access only|
|T-228,230|Can the electrons stay at uniform temperature?|Equal-temperature control with electrons taking 70–85% of deposited alpha power and half the auxiliary heat.[^18]|Uniform electron temperature leaves an unexplained outward heat flow[^19]|Computed|Preliminary, path open|
|T-231,232|Does closing the field force prompt loss?|Hill births weighted by pressure squared, canonical angular momentum bound and trajectory refinement.[^20]|By 5 µs, 36.8% at 3 T and 19.9% at 4 T reached the last closed surface.[^21]|Computed|Preliminary, return possible|
|T-235,236|Can a conservative slowing bound cover demand?|Drag and angular scattering, species cutoffs and uniform dilution at fixed pressure.|At 3.5 T with 5% helium and effective charge 1.2, the floor is 52.7% against 36.3% required.[^22]|Computed bound|Preliminary pass for that mixture|
|T-266|Can mirror data calibrate radial loss?|Compared the coefficient and table [Pratt2006, Eq. 3, Tables I–II] using mean D–T ion mass and a radial electron temperature scale length equal to the radius.[^23]|5.01 versus 140 MW in the mirror example.[^24]|Computed source check|Preliminary, both transfers excluded|

**Core deposition.** At radius b, the 2.5 T case requires 128% of alpha birth energy — more than all available alpha energy — whereas the 3 T case requires 47.4%. Allowing the shell to burn adds 1.83–3.23% of core fusion at 3 T.[^16]

**Electron transport.** Holding electrons at a uniform 7.8 keV across the outer annulus transfers 0.225 MW/m² into ions at radius b.[^25] Ordinary conduction carries nothing at uniform temperature. Electrons still have 2.07–2.45 MW/m² of outward heat flow to shed at radius a.[^26]

## What stopped it

**Local blocker, usable volume.** Excluding the outer layer at 2.5 T leaves a 25.0 MW shortfall even with full alpha deposition; the working heat-flux estimate would have to drop from 2.42 to 2.019 MW/m² or below.[^27] The assumed side losses come from a discussion estimate of turbulent transport, and the boundary calculation retains that earlier flux per unit area.[^28] At 3 T and 70% local deposition, the conditional allowance at b is 4.40 MW/m² against an assumed 3.49 MW/m².[^15] The actual transport law is still missing. Neither the volume penalty nor the calibration gap has its own killer number.

**Prescribed dilution.** Helium ash residence remains open under Killer 5.[^29] In our example mixture, dilution raises the Hill alpha-deposition requirement at 3 T by 21.6 percentage points,[^30] leaving a conservative floor of 40.6% against a 63.1% requirement.[^31] Because 40.6% is only a lower bound, actual deposition could still exceed demand, so the case remains unresolved.

**Killer 8, global tilt**.[^32] The static prolate (elongated) Hill extension reached a stability parameter of 20.9 against the simulation reference of 4.3.[^32] Our preliminary evidence screen (T-237) did not compute a tilt growth rate.[^33]

## What would reopen it

Reopening this design requires bounding the actual radial heat loss tightly enough to settle the 0.91 MW/m² margin between the 3 T allowance of 4.40 MW/m² and the assumed 3.49 MW/m².[^34] It also requires tracing returning alpha energy through the candidate magnetic field to see where it actually thermalises.[^35] The deferred alpha-return calculation (T-233) should be revisited only once a credible stability route depends on actual alpha deposition.[^36]

## Corrections along the way

- How the proposed energy lifetime is interpreted (T-217) depends on which losses it covers: the cooler full-radius 2.5 T cylinder needs 466 ms overall, or 582 ms for side loss alone once the reserve is included.[^37]
- The common-logarithm pure-fuel control gave 42.4% against 41.5% at 3 T,[^38] while species cutoffs alone gave 41.42% against 41.51%.[^39] The diluted case requires its own power budget.
- Separating the potential peak removes the 113 kV mirror allowance;[^40] [Dossier 02](02_sloshing_pumped_tandem.md) reports the revised low-density margins as unchecked hand estimates.[^41] The formula coefficient and table in [Pratt2006, Eq. 3, Tables I–II] still give different results in our calculation, 5.01 and 140 MW.[^24] Matching the table would require a coefficient near 1.68 instead of the printed 0.06, leaving the normalisation unresolved.[^42]

## Trace

D37, T-217, T-221–236 and T-266. The slab dossier covers T-222, T-225, T-227 and T-229, while T-226 and T-234 concern retrieval infrastructure. T-233 remains a parked hypothesis.[^43] Drivers under scripts/ include t217_allowance.py, t221_deposition.py, t223_layer.py, t224_orbits.py, t228_exchange.py, t230_balance.py, t231_equilibrium.py, t231_budget.py, t232_prompt.py, t235_escape.py and t236_composition.py. [Pratt2006, Eq. 3, Tables I–II][^44] supplies the disputed comparison.

[^1]: [records/LAB_RECORD.md, line 330](../../records/LAB_RECORD.md?plain=1#L330)
[^2]: [findings/t230_power_and_orbits.md, line 15](../../findings/t230_power_and_orbits.md?plain=1#L15)
[^3]: [findings/direction_c_engineering_lessons.md, line 5](../../findings/direction_c_engineering_lessons.md?plain=1#L5)
[^4]: [records/LAB_RECORD.md, line 1209](../../records/LAB_RECORD.md?plain=1#L1209), [findings/direction_c_engineering_lessons.md, lines 3–5](../../findings/direction_c_engineering_lessons.md?plain=1#L3-L5)
[^5]: [findings/t237_hill_stability.md, line 3](../../findings/t237_hill_stability.md?plain=1#L3)
[^6]: [findings/t217_power_allowance.md, line 19](../../findings/t217_power_allowance.md?plain=1#L19)
[^7]: [findings/t217_power_allowance.md, line 3](../../findings/t217_power_allowance.md?plain=1#L3)
[^8]: [findings/t223_finite_layer.md, line 7](../../findings/t223_finite_layer.md?plain=1#L7)
[^9]: [findings/t217_power_allowance.md, line 13](../../findings/t217_power_allowance.md?plain=1#L13)
[^10]: [findings/t217_power_allowance.md, line 37](../../findings/t217_power_allowance.md?plain=1#L37)
[^11]: [findings/t230_power_and_orbits.md, line 9](../../findings/t230_power_and_orbits.md?plain=1#L9)
[^12]: [findings/t230_power_and_orbits.md, line 17](../../findings/t230_power_and_orbits.md?plain=1#L17)
[^13]: [findings/t230_power_and_orbits.md, line 30](../../findings/t230_power_and_orbits.md?plain=1#L30)
[^14]: [findings/t230_power_and_orbits.md, line 53](../../findings/t230_power_and_orbits.md?plain=1#L53)
[^15]: [findings/t223_finite_layer.md, line 17](../../findings/t223_finite_layer.md?plain=1#L17)
[^16]: [records/LAB_RECORD.md, line 336](../../records/LAB_RECORD.md?plain=1#L336)
[^17]: [records/LAB_RECORD.md, line 337](../../records/LAB_RECORD.md?plain=1#L337)
[^18]: [findings/t230_power_and_orbits.md, line 7](../../findings/t230_power_and_orbits.md?plain=1#L7)
[^19]: [findings/t230_power_and_orbits.md, line 11](../../findings/t230_power_and_orbits.md?plain=1#L11), [records/LAB_RECORD.md, line 341](../../records/LAB_RECORD.md?plain=1#L341), [findings/t230_power_and_orbits.md, line 11](../../findings/t230_power_and_orbits.md?plain=1#L11)
[^20]: [findings/t230_power_and_orbits.md, line 15](../../findings/t230_power_and_orbits.md?plain=1#L15), [findings/t230_power_and_orbits.md, line 30](../../findings/t230_power_and_orbits.md?plain=1#L30)
[^21]: [findings/t230_power_and_orbits.md, line 34](../../findings/t230_power_and_orbits.md?plain=1#L34)
[^22]: [findings/t230_power_and_orbits.md, line 65](../../findings/t230_power_and_orbits.md?plain=1#L65), [findings/t230_power_and_orbits.md, line 71](../../findings/t230_power_and_orbits.md?plain=1#L71)
[^23]: [findings/direction_d_screens.md, line 149](../../findings/direction_d_screens.md?plain=1#L149), [findings/direction_d_screens.md, line 158](../../findings/direction_d_screens.md?plain=1#L158)
[^24]: [records/LAB_RECORD.md, line 379](../../records/LAB_RECORD.md?plain=1#L379)
[^25]: [findings/t230_power_and_orbits.md, line 11](../../findings/t230_power_and_orbits.md?plain=1#L11), [records/LAB_RECORD.md, line 341](../../records/LAB_RECORD.md?plain=1#L341)
[^26]: [findings/t230_power_and_orbits.md, line 11](../../findings/t230_power_and_orbits.md?plain=1#L11)
[^27]: [findings/t217_power_allowance.md, line 60](../../findings/t217_power_allowance.md?plain=1#L60)
[^28]: [findings/t217_power_allowance.md, line 54](../../findings/t217_power_allowance.md?plain=1#L54), [findings/t217_power_allowance.md, line 60](../../findings/t217_power_allowance.md?plain=1#L60), [findings/t223_finite_layer.md, line 7](../../findings/t223_finite_layer.md?plain=1#L7), [findings/t223_finite_layer.md, line 17](../../findings/t223_finite_layer.md?plain=1#L17)
[^29]: [report/killers.md, line 27](../killers.md?plain=1#L27)
[^30]: [findings/t230_power_and_orbits.md, line 77](../../findings/t230_power_and_orbits.md?plain=1#L77)
[^31]: [findings/t230_power_and_orbits.md, line 70](../../findings/t230_power_and_orbits.md?plain=1#L70)
[^32]: [report/killers.md, line 39](../killers.md?plain=1#L39), [report/killers.md, line 334](../killers.md?plain=1#L334)
[^33]: [findings/t237_hill_stability.md, line 5](../../findings/t237_hill_stability.md?plain=1#L5)
[^34]: [findings/t223_finite_layer.md, line 17](../../findings/t223_finite_layer.md?plain=1#L17), [findings/direction_c_engineering_lessons.md, line 92](../../findings/direction_c_engineering_lessons.md?plain=1#L92)
[^35]: [findings/t223_finite_layer.md, line 36](../../findings/t223_finite_layer.md?plain=1#L36)
[^36]: [findings/t230_power_and_orbits.md, line 83](../../findings/t230_power_and_orbits.md?plain=1#L83)
[^37]: [findings/t217_power_allowance.md, line 31](../../findings/t217_power_allowance.md?plain=1#L31)
[^38]: [findings/t230_power_and_orbits.md, line 46](../../findings/t230_power_and_orbits.md?plain=1#L46)
[^39]: [findings/t230_power_and_orbits.md, line 69](../../findings/t230_power_and_orbits.md?plain=1#L69)
[^40]: [notes/publication/supersession_audit.md, line 42](../../notes/publication/supersession_audit.md?plain=1#L42)
[^41]: [notes/publication/supersession_audit.md, line 35](../../notes/publication/supersession_audit.md?plain=1#L35)
[^42]: [findings/direction_d_screens.md, line 154](../../findings/direction_d_screens.md?plain=1#L154), [findings/direction_d_screens.md, line 161](../../findings/direction_d_screens.md?plain=1#L161)
[^43]: [records/LAB_RECORD.md, line 346](../../records/LAB_RECORD.md?plain=1#L346)
[^44]: [findings/direction_d_screens.md, line 149](../../findings/direction_d_screens.md?plain=1#L149)
