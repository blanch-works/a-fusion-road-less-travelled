# Can moving magnetic poles or controlling electrons keep more energy in the fuel?

> **Fuel** · Deuterium–tritium and, for the degenerate gas (low electron states filled), protons and boron-11[^1]\
> **Geometry** · Spherical jet target, bumpy torus, electrostatic focus and dense fuel mixture[^2]\
> **Operating point** · Spherical jet target [Langendorf2017, case 2] initially at 3.5 cm radius and 100 eV. We adopted the flux-averaged azimuthal field of 10.8 T as its shell root-mean-square field (RMS) [Langendorf2017, Eq. 17, p. 3 and Table I, p. 6].[^3] The other proposals have independent operating points.\
> **Last decision** · We closed the screening round and the prescribed twist.[^4] The relativistic electron ring design failed for freely escaping radiation and remains open on the escape fraction[^5]\
> **Status** · Conditional

## In plain words

We closed a proposed twist of magnetic poles in a spherical fuel shell and found separate limits on three ways of managing electrons, leaving the radiation-escape fraction of relativistic electron rings open.[^6] A spherical magnetic shell has thermal weak spots at its two poles; we rotated the polar axis through the shell to lengthen the heat path, yet too much heat still crossed the rest of the shell to cut thermal conductance in half.[^7]

The other three proposals gave electrons distinct roles. Fast electrons orbiting in rings were meant to carve out local magnetic wells inside a bumpy torus. A static cloud of excess electrons was meant to pull positive ions toward a common centre. In an ultra-dense fuel mixture, tightly packed ("degenerate") electrons were meant to have fewer empty quantum states available to absorb energy from passing helium nuclei.

Each electron scheme hit its own barrier. The fast electron rings radiated away too much power whenever their light escaped freely. The imploding positive ions cancelled the negative cloud meant to focus them. And even in the dense fuel, the electrons still siphoned off a large share of the fusion alpha energy.

## Design

In the proposed spherical jet target, neighbouring nested shells carry closed magnetic field lines. We prescribed a rotation of the polar axis[^8] and compared aligned poles against a quarter turn across the outer third of the shell,[^9] holding both faces at uniform temperatures. Near a magnetic pole, heat conductivity rises toward its unmagnetised value. Our calculation allowed temperature inside the shell to vary with angle so heat could take the path of least resistance.[^10] A published one-dimensional sensitivity study gives fusion gains of 22.0 and 2.41 when unmagnetised loss-area fractions are set to 0.005 and 0.010 [Langendorf2017, Table II, p. 8].[^11] The pole-rotation calculation and frozen-flux compression snapshots are ours.[^12]

In the proposed bumpy torus, canted coils would control particle drift and relativistic electron rings would create local magnetic wells.[^5] At 7 T, 18 keV and a density of 1.5 × 10²⁰ m⁻³, our hand estimate gave a core pressure ratio β (plasma pressure divided by magnetic pressure) of 0.044;[^13] reaching 0.08 required a density of at least 2.70 × 10²⁰ m⁻³.[^14] That estimate covers only the core pressure; our radiation screen granted the ring pressure needed to form the proposed well.

The proposed electrostatic focus relies on a uniform negative background throughout compression, and the dense-fuel proposal relies on weak electron drag throughout the burn. Both hinge on how electrons behave while the fuel compresses or burns.

## Variant cards

### Staggered spherical nulls · Closed

Rotating the poles at a fixed radius shifts the weak spots without altering the distribution of field strength, so a purely radial temperature profile gives the exact same conductance for twisted and aligned shells. Letting temperature vary with angle gave a twisted-to-aligned conductance ratio of 0.93–0.96 wherever our upper and lower bounds closed.[^15] At peak compression, the tiny polar regions grew harder to resolve, yet even the most optimistic ratio permitted by the bounds ruled out the target saving.[^16] A separate check confirmed that magnetic diffusion was slow enough to preserve the field during the proposed compression.[^7]

### Relativistic electron rings · Conditional

Creating the proposed magnetic well sets a minimum ring width, and the radiation budget then caps how many rings can be sustained around the torus. Our compact estimate assumed a 1 m radius and 0.1 m width, with axial length at least equal to the width.[^17] Even if all escaping radiation were recycled, overlapping the rings with the core plasma adds a separate power drain: at core density, collisional drag per ring electron was estimated at 8 times its synchrotron radiation loss.[^18]

### Electron sphere · Rejected by hand

A uniform negative cloud pulls ions inward with a restoring force proportional to radius, which in principle could bring ions from different starting radii to the centre together. That assumption becomes fragile as positive ions pile up in the middle. The proposed electron density implied a potential of 294 MV,[^19] whereas the intended well was 290 kV.[^19] Lowering the density to match the intended voltage also changes the oscillation frequency, and because our separate hand calculation of charge cancellation depends on the initial charge fraction, fixing the voltage leaves that objection standing.

### Degenerate gas · Failed at specified Fermi energy

We modelled a cold electron gas and integrated how a fusion alpha splits its energy between ions and electrons while slowing from 2.9 to 0.54 MeV.[^20] Electrons still drag on the alpha even when the alpha moves much slower than electrons near the Fermi surface. Scaling down electron drag across the whole slowing range raised the ion share, yet that share over the tracked interval only reached 0.78–0.83 near an electron density of 10³⁵ m⁻³, corresponding to a Fermi energy of 73 keV.[^21] That regime sits outside the proposed range and still leaves electron heating unresolved.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-351|Can the twist halve conductance?|Bound heat flow from above with temperature fields and below with conserved heat currents, at identical compression.|Twisted lower bound divided by aligned upper bound remained ≥0.772 against 0.5.[^7]|Computed|Verified bracket for prescribed fields|
|T-355|Can the rings meet their power budget?|Freely escaping (optically thin) synchrotron radiation at ring β 0.30 and perpendicular energy 300 keV[^5]|Computed emission is 176 MW/m³.[^22] 24 sectors require 266 MW and 36 require 399 MW,[^23] against 150 MW.[^5]|Computed first screen|Fails for freely escaping radiation, escape fraction open|
|Hand check|Can a fixed electron sphere focus the ions?|Uniform charge, radius 0.05 m and density 3.9 × 10¹⁹ m⁻³[^19]|The density implies 294 MV against the intended 290 kV.[^19]|Hand estimate only|Fixed background rejected|
|T-355|Does degeneracy send enough energy to ions?|Cold electrons and thermal ions at 300 keV[^24]|All stopping assumptions miss the required ion share of 0.8.[^25]|Computed first screen|Fails at stated density|

For the electron sphere, the potential difference enR²/(6ε₀) corresponds to an oscillation frequency of about 478 MHz for an ion mass of 2.5 u.[^19]

For the dense fuel, we tracked alphas from 2.9 to 0.54 MeV.[^20] At a Fermi energy (the upper edge of the filled electron states) of 30 keV, we assigned the remaining energy all to electrons or all to ions to bracket the ion share of birth energy.[^26]

|Electron stopping multiplier|Ion share of birth energy|
|---|---|
|1.00|0.420–0.606|
|0.85|0.451–0.637|
|0.70|0.487–0.673|

We verified the arithmetic inside each model, while the ring and dense-fuel assumptions remain preliminary.[^27] The pole-twist calculation used frozen compression snapshots; liner motion, magnetic-field relaxation and heat-flux limits remain untested.[^7]

## What stopped it

**Killer 1, charge balance**.[^28] A minority ion population starting at 1% of the electron charge cancels the fixed negative background once the radius shrinks by a factor of 4.64. By the proposed compression factor of 50, ion charge density exceeds the background by a factor of 1,250,[^19] eliminating the inward focusing force long before the ions reach the centre.

**Local limits without separate killer numbers.** The published sensitivity above shows why polar loss area matters. Our spherical target also exceeded its initial excess conducting-area limit, giving 0.0094–0.0095 against 0.005;[^29] in the published sensitivity, raising the assumed area fraction from 0.005 to 0.010 drops gain from 22.0 to 2.41 [Langendorf2017, Table II, p. 8]. For the electron rings, the power budget allowed 0.85 m³ against a minimum of 1.51 m³.[^5] In the dense fuel, if the same energy split holds below 540 keV, energy dumped into electrons matches the entire initial energy of the cold electron gas by 2.6–3.1% burn-up.[^30] Keeping the electrons cold through the assumed burn requires an energy balance the screen never established.

## What would reopen it

Reopening the electron rings requires showing that at most 56% of synchrotron emission escapes with 24 sectors, or 38% with 36 sectors,[^31] and keeping the rings clear of cold core electrons. The proposed orbit calculation depended on passing that power check first.[^32]

A charge-screened electrostatic focus would require a new dynamical model. The dense-fuel screen leaves stopping below the energy cutoff and rate calibration open.[^33] For the prescribed pole twist, our recorded bounds already settle the question, so no further calculation of that geometry was required.[^34]

## Corrections along the way

- The electron-sphere proposal mixed incompatible voltage and density scales: a 290 kV well at the specified radius needs about 3.85 × 10¹⁶ electrons/m³ and gives an ion oscillation frequency of about 15 MHz.[^19]
- The dense-gas proposal took the alpha speed as about 0.13 of the Fermi speed, whereas our calculation gives 0.120.[^35]
- A purely radial temperature trial is strictly invariant under the pole twist; angular heat redistribution explains the small reduction found in the full calculation.[^36]

## Trace

D53, C18-06/19/23/26, R144, R171, R175, T-351, T-355 and T-379.[^37] Drivers are scripts/t351_staggered_nulls.py and scripts/t355_council18_screens.py. The sphere proposal ended at the hand check. [Son2006, Eqs. 2 and 17],[^38] supplies the electron stopping expression. We added our own reduced-stopping bracket.[^39]

[^1]: [scripts/t351_staggered_nulls.py, line 29](../../scripts/t351_staggered_nulls.py?plain=1#L29), [records/LAB_RECORD.md, line 990](../../records/LAB_RECORD.md?plain=1#L990)
[^2]: [report/audit/evidence_for_release.md, line 303](../audit/evidence_for_release.md?plain=1#L303)
[^3]: [findings/t351_staggered_nulls.md, line 26](../../findings/t351_staggered_nulls.md?plain=1#L26)
[^4]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^5]: [records/LAB_RECORD.md, line 986](../../records/LAB_RECORD.md?plain=1#L986)
[^6]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 986](../../records/LAB_RECORD.md?plain=1#L986)
[^7]: [records/LAB_RECORD.md, line 462](../../records/LAB_RECORD.md?plain=1#L462)
[^8]: [findings/t351_staggered_nulls.md, line 24](../../findings/t351_staggered_nulls.md?plain=1#L24)
[^9]: [findings/t351_staggered_nulls.md, line 4](../../findings/t351_staggered_nulls.md?plain=1#L4)
[^10]: [findings/t351_staggered_nulls.md, line 25](../../findings/t351_staggered_nulls.md?plain=1#L25), [findings/t351_staggered_nulls.md, line 27](../../findings/t351_staggered_nulls.md?plain=1#L27)
[^11]: [notes/council18_kill_round.md, line 51](../../notes/council18_kill_round.md?plain=1#L51)
[^12]: [findings/t351_staggered_nulls.md, line 26](../../findings/t351_staggered_nulls.md?plain=1#L26), [notes/council18_kill_round.md, line 51](../../notes/council18_kill_round.md?plain=1#L51)
[^13]: [scripts/t355_council18_screens.py, line 552](../../scripts/t355_council18_screens.py?plain=1#L552)
[^14]: [scripts/t355_council18_screens.py, line 553](../../scripts/t355_council18_screens.py?plain=1#L553), [findings/t355_council18_screens.md, line 68](../../findings/t355_council18_screens.md?plain=1#L68)
[^15]: [findings/t351_staggered_nulls.md, line 5](../../findings/t351_staggered_nulls.md?plain=1#L5)
[^16]: [findings/t351_staggered_nulls.md, line 6](../../findings/t351_staggered_nulls.md?plain=1#L6)
[^17]: [findings/t355_council18_screens.md, line 164](../../findings/t355_council18_screens.md?plain=1#L164)
[^18]: [findings/t355_council18_screens.md, line 171](../../findings/t355_council18_screens.md?plain=1#L171)
[^19]: [notes/council18_kill_round.md, line 68](../../notes/council18_kill_round.md?plain=1#L68)
[^20]: [findings/t355_council18_screens.md, line 202](../../findings/t355_council18_screens.md?plain=1#L202)
[^21]: [findings/t355_council18_screens.md, line 212](../../findings/t355_council18_screens.md?plain=1#L212), [records/LAB_RECORD.md, line 990](../../records/LAB_RECORD.md?plain=1#L990)
[^22]: [findings/t379_loose_ends.md, line 37](../../findings/t379_loose_ends.md?plain=1#L37)
[^23]: [findings/t355_council18_screens.md, line 168](../../findings/t355_council18_screens.md?plain=1#L168), [findings/t355_council18_screens.md, line 169](../../findings/t355_council18_screens.md?plain=1#L169)
[^24]: [findings/t355_council18_screens.md, line 204](../../findings/t355_council18_screens.md?plain=1#L204), [findings/t355_council18_screens.md, line 210](../../findings/t355_council18_screens.md?plain=1#L210)
[^25]: [findings/t355_council18_screens.md, line 212](../../findings/t355_council18_screens.md?plain=1#L212)
[^26]: [findings/t386_review4_checks.md, line 94](../../findings/t386_review4_checks.md?plain=1#L94), [findings/t386_review4_checks.md, lines 98–100](../../findings/t386_review4_checks.md?plain=1#L98-L100), [findings/t355_council18_screens.md, line 212](../../findings/t355_council18_screens.md?plain=1#L212)
[^27]: [records/LAB_RECORD.md, line 466](../../records/LAB_RECORD.md?plain=1#L466)
[^28]: [report/killers.md, line 29](../killers.md?plain=1#L29), [report/killers.md, lines 256–258](../killers.md?plain=1#L256-L258)
[^29]: [findings/t351_staggered_nulls.md, line 7](../../findings/t351_staggered_nulls.md?plain=1#L7)
[^30]: [findings/t355_council18_screens.md, line 213](../../findings/t355_council18_screens.md?plain=1#L213)
[^31]: [findings/t355_council18_screens.md, line 39](../../findings/t355_council18_screens.md?plain=1#L39)
[^32]: [findings/t355_council18_screens.md, line 172](../../findings/t355_council18_screens.md?plain=1#L172)
[^33]: [findings/t386_review4_checks.md, line 102](../../findings/t386_review4_checks.md?plain=1#L102)
[^34]: [findings/t351_staggered_nulls.md, line 3](../../findings/t351_staggered_nulls.md?plain=1#L3)
[^35]: [findings/t355_council18_screens.md, line 56](../../findings/t355_council18_screens.md?plain=1#L56)
[^36]: [findings/t351_staggered_nulls.md, line 17](../../findings/t351_staggered_nulls.md?plain=1#L17)
[^37]: [report/audit/evidence_for_release.md, line 303](../audit/evidence_for_release.md?plain=1#L303), [records/LAB_RECORD.md, line 959](../../records/LAB_RECORD.md?plain=1#L959), [records/LAB_RECORD.md, line 986](../../records/LAB_RECORD.md?plain=1#L986), [records/LAB_RECORD.md, line 990](../../records/LAB_RECORD.md?plain=1#L990)
[^38]: [scripts/t355_council18_screens.py, line 698](../../scripts/t355_council18_screens.py?plain=1#L698)
[^39]: [findings/t355_council18_screens.md, line 210](../../findings/t355_council18_screens.md?plain=1#L210)
