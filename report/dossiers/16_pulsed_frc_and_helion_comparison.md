# Can a merging field-reversed pulse pay for its next shot?

> **Fuel** · D–T for the burn test, D–³He for the Helion comparison[^1]\
> **Geometry** · Merging field-reversed configurations (FRCs) followed by compression[^2]\
> **Operating point** · The NASA NIAC Phase I report [Slough2012, p. 14, Fig. 7] projects an axial endpoint with ion density 1.4 × 10²⁵ m⁻³ and Tᵢ + Tₑ = 15 keV[^3]\
> **Last decision** · We parked the tested D–T plateau (T-240, D39).[^4] We authorised a D–³He power comparison (D55). The pulse question remains open[^5]\
> **Status** · Parked

## In plain words

We checked how much heat two merging plasma rings could supply and how much fusion a short compressed pulse could produce. Merger heating fell short, and our equal-temperature D–T pulse calculation yielded less energy than its initial thermal fill, so we parked that plateau. The separate Helion D–³He comparison remains open because it still needs a pulse history.[^6]

The concept works in stages. You fire two magnetised plasma rings towards each other so that their collision turns directed motion into heat, then squeeze the merged ring to raise its density and temperature, let it burn, and try to recover electrical energy as it expands. In principle, a brief pulse lets you visit conditions that would be hard to maintain continuously.

Our estimate put merger heating alone well short of the cold-start target. In a separate calculation, we assumed that projected peak conditions lasted for the time a liner would take to cross the plasma diameter. With ions and electrons at equal temperature, the calculated fusion yield fell just short of the heat charged for the initial fill, whereas the project needed a substantial surplus.

In a separate critique of pulsed compression, both illustrative sizes require longer confinement than we extrapolate from published deuterium measurements, and the smaller example misses by a wide margin.[^7] Establishing the electrical return from a pulse still requires the time history of that pulse.

## Design

A field-reversed configuration (FRC) is a self-contained plasma ring whose internal current reverses the applied magnetic field inside it. The Two-Stroke concept separates forming the plasma from the final compression. Slough et al. report a relative merger speed of 600 km/s followed by compression in their merger experiment [Slough2011, abstract].[^8] We use that speed alone to bound the heat available from the incoming motion.

For our separate D–T calculation, we paired the final separatrix radius (the outer boundary of the closed-field plasma) of 8.8 mm from the axial compression column of [Slough2012, p. 14, Fig. 7] with the 2.5 km/s speed from the incoming liner column.[^3] Applying [Slough2012, p. 13, Eq. 4] gives our assumed 7.04 µs dwell at peak conditions.[^9] A thick liner could dwell longer [Slough2012, pp. 13–15].

We use two gain definitions. In the burn calculation, Q_fill is the fusion yield divided by the initial thermal energy charged once, holding temperature and volume fixed while allowing equal depletion of both reactants.[^10] For the electrical cycle, q is the fusion yield divided by the electrical energy actually cycled per shot. We can separate returned drive energy from fusion pickup using either a matched non-fusing pulse or a circuit energy balance.[^11]

## Variant cards

### Two-Stroke merger · Parked as sole heater

With equal incoming masses at the reported relative speed, each ring carries 300 km/s in the centre-of-mass frame.[^8] Stopping that bulk motion sets an upper bound on the heat available from that motion, and our sharing assumption spreads it over electrons as well as fuel ions. Preheated rings would enter with a different energy inventory, and compression or released magnetic energy could also contribute; each source needs its own energy budget. How far disturbances grow during the subsequent compression remains open.[^12]

### Compressed D–T plateau · Parked

Our assumed hot interval is set by the projected radius and incoming liner speed. Changing which energy is charged to the shot changes the gain even at the same endpoint: at 7.5 keV per species, dividing our calculated fusion yield by 560 kJ of liner energy gives 0.76 for a uniform cylinder and 0.51 for a uniform ellipsoid.[^13] Comparing against a measured shot would require its evolving burn volume and the work actually delivered to the plasma across the full compression stroke.

### Helion D–³He comparison · Open on pulse history

In our illustrative electrical cycle with no other electrical loads, cycling 50 MJ per shot at 10 Hz with 0.95 drive recovery and 0.6 fusion conversion requires q ≥ 0.25 to export 50 MWe.[^14] Here, recovery applies to energy already circulating in the drive, while conversion applies to new fusion yield. A measured electrical return from a magnet alone would leave the plasma contribution and other electrical loads unresolved.[^11] This example assigns no operating point, recovery performance or output to any machine.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-240|Can merger heat a cold fill?|Equal incoming masses and an equal D–T mixture|Even complete thermalisation falls short of the cold-start target[^15]|Hand energy bound|Preliminary, insufficient|
|T-240|Can the projected peak sustain the required burn?|Assumed 7.04 µs plateau, target Q_fill = 10[^16]|At 7.5 keV per species our Q_fill is 0.990,[^17] rising to 5.21 when all 15 keV is assigned to ions.[^18]|Computed depletion|Preliminary, plateau parked|
|T-368 → T-369|How much charged power at fixed temperatures?|Charged energy from D–³He and both D–D branches, identical pairs counted once[^19]|Charged power rises with ion temperature at the two tested points[^20]|Computed, rate check[^21]|Verified rate check, preliminary fixed states|
|T-369|How quickly do cold electrons heat?|Equal fuel densities, heat exchange calculated with the NRL Coulomb logarithm[^22]|Initial electron energy divided by the starting transfer rate gives 58 µs against an 18.5 ms confinement threshold.[^23]|Computed, independent unit check[^24]|Verified arithmetic, preliminary state|
|T-369|What drive return balances the bank?|Lab cycle with no other electrical loads, closure checked[^25]|With fusion yield equal to 1% of cycled energy and 60% conversion, break-even requires 99.4% drive recovery.[^26]|Computed sensitivity|Conditional|

**Merger heating.** At 600 km/s relative speed, converting all incoming motion in the centre-of-mass frame into heat and splitting it equally between ions and electrons adds an estimated 0.39 keV per species,[^8] well below the 20 keV cold-start target.[^2]

**Fixed-state comparison.** At 20 T, mean β (plasma pressure divided by magnetic pressure) = 1 and Tₑ/Tᵢ = 0.1, our model with equal D and ³He densities and electron pressure included gives 1.58 GW/m³ at 10 keV ions and 12.4 GW/m³ at 50 keV ions.[^20]

At 20 T, mean β = 1 and 50/5 keV ions/electrons, dividing the initial electron energy by our starting ion-to-electron heat transfer rate (using the NRL Coulomb logarithm, which governs small-angle collisions) gives 58 µs.[^27] At that same state, [Nicolas2026, p. 7, Eq. 28] — a Maxwellian approximation neglecting bremsstrahlung (radiation from deflected electrons) — gives an 18.5 ms confinement threshold.[^28] Initial heat transfer from ions to electrons therefore matters well before that confinement threshold, though it does not measure pulse duration.

### What the published point requires

We evaluated the published operating point [Nicolas2026, pp. 3–7] at fixed equal fuel densities, 20 T and 50/5 keV, crediting all charged fusion energy (T-388). The large and small published examples have radii of 0.5 and 0.075 m, with geometric β values (the pressure ratios for those geometries) of 0.875 and 0.955.[^29]

|Requirement|What the point allows|Ratio|Class by this lab’s accounting|
|---|---|---|---|
|Large, unit charged yield per thermal fill, 21.9 ms|Extrapolations span 2.234 ms (fixed geometry ratio with Figure 10) to 19.410 ms (Table III at the example ratio).[^30] Even the best endpoint lacks 2.52 ms|1.13–9.81×|Misses by this factor[^31]|
|Small, unit charged yield per thermal fill, 20.1 ms|Extrapolated total lifetime|75.7–394×|Out of reach[^32]|
|Large, losses of 7.37–7.39 GW/m³|9.53 GW/m³ charged heating|Electron density in Eq. 13|Meets this necessary test[^33]|
|Large, losses against charged heating|One species in Eq. 13 or printed Eq. 14|1.395–1.397× or 1.371–1.373×|Misses by these factors[^33]|
|Small, losses against charged heating|Electron density, one species or printed Eq. 14|40.654–40.656×, 78.492–78.494× or 77.049–77.051×|Out of reach[^34]|

In total loss we counted radiation once. Both extrapolations start from the 63 ± 11 µs hot deuterium energy lifetime measured in the LSX experiment.[^35] Across both [LSX extrapolations](13_frc_static_and_shell.md) [Hoffman1993, p. 35, Fig. 10 and Table III], the 52–74 µs anchor range, D-to-³He rigidity (resistance of particle orbits to bending) and both fixed and geometry-specific plasma-to-coil radius ratios, the small example remains out of reach.[^36] Extrapolating from LSX deuterium measurements to a compressed mixture remains preliminary.[^37]

For the large example, the heat balance depends on the density convention [Nicolas2026, Eqs. 13–14, 18]. At equal D and ³He densities, the electron density is three times either single-species density.[^38] Entering electron density into Eq. 13 yields 1.93 times the transport lifetime obtained with one fuel species, while the printed Eq. 14 coefficient lies close to the single-species convention.[^39] Each loss range spans equation 18 and a relativistic calculation of bremsstrahlung.[^40] Required transport lifetimes are 24.562–24.624 ms for the large example and 22.505–22.562 ms for the small one. At this fixed state, the smaller published example requires more charged heating than is available under both radiation laws and all three density conventions in our calculation.[^34] Which density calibration was intended remains open.[^41]

The illustrative electrical cycle [Nicolas2026, p. 9] moves 1 GJ at 10 Hz. Keeping circuit loss below 10 MJ requires a circuit return above 99%.[^42] By this lab’s accounting, delivering 100 MWe net before other loads at 60% conversion requires 33.3 MJ of fusion per shot at 99% total bank recovery on a zero-fusion pulse, or 16.7 MJ at perfect recovery.[^43] We verified the arithmetic.[^44] At the same total recovery, splitting losses differently between the circuit and other components can change the circuit result. Roughly 10 MJ of the 1 GJ moved by the circuit enters the plasma,[^45] and that plasma transfer by itself gives no independent fusion yield.[^46]

## What stopped it

**Killer 16, dwell and survival**.[^47] Reaching the fill target on our equal-temperature D–T plateau takes 72.8 µs,[^17] or 10.3 assumed liner transits.[^48] Even the formal cold-electron limit — assigning all 15 keV to ions — takes 13.7 µs.[^18] Because the merger experiment and the liner projection supply different inputs, combining them into one shot would assume a pulse history that neither supports.

**The D–³He pulse history remains open.** Nicolas et al. [Nicolas2026, pp. 3, 5–6, Eqs. 5–10, Table 1] assume equal fuel densities, total pressure and charged fusion energy. At mean β = 1 and Tₑ/Tᵢ = 0.1, they assume 20 T when comparing with [Kirtley2023, Fig. 15], which counts all fusion products.[^49]

|Power density in GW/m³|10 keV ions|50 keV ions|
|---|---|---|
|Our charged products with electron pressure|1.58|12.4[^20]|
|Nicolas [Nicolas2026, p. 6, Table 1]|2.2|16[^50]|
|Kirtley as read by Nicolas [Nicolas2026, p. 6, Table 1]|8.0|140[^50]|
|Our result including D–D neutrons|1.81|12.6[^51]|
|Our charged products omitting electron pressure|2.10|16.5[^52]|
|Bremsstrahlung, both printed columns [Nicolas2026, p. 6, Table 1]|12[^53]|—|
|Bremsstrahlung, our density, relativistic fit and [Nicolas2026, p. 4, Eq. 18]|15.0 and 14.9[^54]|—|
|Bremsstrahlung omitting electron pressure|19.9[^52]|—|

Our charged-product calculation differs from both published columns at 10 keV and lies within our 25% tolerance of Nicolas at 50 keV.[^20] Omitting electron pressure brings our charged-product figures close to Nicolas and raises our lower-temperature radiation estimate.[^52]

At 10 keV, the ratio of charged fusion power to radiated power is independent of density: 0.105 in our calculation and 0.183 from Nicolas’s column.[^55] Both the reaction rates and the energy accounting remain open questions. The rate comparison and the bank example carry no separate numbered killer.

## What would reopen it

Reopening the question requires a single self-consistent pulse history covering density, temperatures, volume, magnetic field, shape, drive and recoverable work. From that history, one would integrate fusion yield up to disruption, check disturbance growth against the allowable perturbation, and close the electrical cycle including repetition losses.[^12] For the power comparison, the next step is to digitise [Kirtley2023, Fig. 15] independently and check its magnetic-field and fusion-product conventions against [Nicolas2026, pp. 5–6, Table 1].[^56]

## Corrections along the way

- Our rate check (T-369) supersedes the earlier unchecked power estimates. The checked comparison separates agreement by temperature, radiation model and product convention.[^57]
- We evaluated an initial heating time and a confinement threshold, not a pulse dwell, which remains unmeasured in this comparison. Ion-to-electron heat exchange moves energy within the plasma; counting it again as a loss would overcharge the pulse.[^22]

## Trace

D39, D55, T-240, T-368 and T-369. We parked the separate ash-cleared D–³He proposal, which compresses magnetised fuel in pulses and clears helium between shots.[^58] Drivers are scripts/t240_pulse.py and scripts/t369_industry_power_checks.py with scripts/zero_d_advanced_fuels.py.[^59] References are [Bosch1992] for the reaction fits, [Nicolas2026, pp. 3–7], [Kirtley2023, Fig. 15], and the separate Slough merger abstract and NIAC Phase I projection cited above. The published-point check (T-388) uses scripts/t388_pulse_pinch_dipole.py and the two fits [Hoffman1993, p. 35].[^60]

[^1]: [records/LAB_RECORD.md, line 353](../../records/LAB_RECORD.md?plain=1#L353), [findings/t369_industry_power_checks.md, line 162](../../findings/t369_industry_power_checks.md?plain=1#L162)
[^2]: [records/LAB_RECORD.md, line 353](../../records/LAB_RECORD.md?plain=1#L353)
[^3]: [findings/direction_d_screens.md, line 7](../../findings/direction_d_screens.md?plain=1#L7)
[^4]: [records/LAB_RECORD.md, line 353](../../records/LAB_RECORD.md?plain=1#L353), [records/LAB_RECORD.md, line 1211](../../records/LAB_RECORD.md?plain=1#L1211)
[^5]: [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227), [records/LAB_RECORD.md, line 480](../../records/LAB_RECORD.md?plain=1#L480)
[^6]: [records/LAB_RECORD.md, line 353](../../records/LAB_RECORD.md?plain=1#L353), [records/LAB_RECORD.md, line 1211](../../records/LAB_RECORD.md?plain=1#L1211), [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227), [records/LAB_RECORD.md, line 480](../../records/LAB_RECORD.md?plain=1#L480)
[^7]: [findings/t388_pulse_pinch_dipole.md, lines 59–61](../../findings/t388_pulse_pinch_dipole.md?plain=1#L59-L61)
[^8]: [report/audit/evidence_for_release.md, line 17](../audit/evidence_for_release.md?plain=1#L17)
[^9]: [scripts/t240_pulse.py, line 11](../../scripts/t240_pulse.py?plain=1#L11), [findings/direction_d_screens.md, line 7](../../findings/direction_d_screens.md?plain=1#L7)
[^10]: [findings/direction_d_screens.md, line 9](../../findings/direction_d_screens.md?plain=1#L9)
[^11]: [report/audit/evidence_for_release.md, line 19](../audit/evidence_for_release.md?plain=1#L19)
[^12]: [report/audit/evidence_for_release.md, line 18](../audit/evidence_for_release.md?plain=1#L18)
[^13]: [findings/direction_d_screens.md, line 13](../../findings/direction_d_screens.md?plain=1#L13), [findings/direction_d_screens.md, line 16](../../findings/direction_d_screens.md?plain=1#L16)
[^14]: [findings/t369_industry_power_checks.md, line 219](../../findings/t369_industry_power_checks.md?plain=1#L219), [findings/t369_industry_power_checks.md, line 230](../../findings/t369_industry_power_checks.md?plain=1#L230)
[^15]: [report/audit/evidence_for_release.md, line 17](../audit/evidence_for_release.md?plain=1#L17), [records/LAB_RECORD.md, line 353](../../records/LAB_RECORD.md?plain=1#L353)
[^16]: [findings/direction_d_screens.md, line 11](../../findings/direction_d_screens.md?plain=1#L11)
[^17]: [findings/direction_d_screens.md, line 13](../../findings/direction_d_screens.md?plain=1#L13)
[^18]: [findings/direction_d_screens.md, line 14](../../findings/direction_d_screens.md?plain=1#L14)
[^19]: [findings/t369_industry_power_checks.md, line 162](../../findings/t369_industry_power_checks.md?plain=1#L162), [findings/t369_industry_power_checks.md, line 165](../../findings/t369_industry_power_checks.md?plain=1#L165)
[^20]: [findings/t369_industry_power_checks.md, line 193](../../findings/t369_industry_power_checks.md?plain=1#L193), [findings/t369_industry_power_checks.md, line 197](../../findings/t369_industry_power_checks.md?plain=1#L197), [findings/t369_industry_power_checks.md, line 198](../../findings/t369_industry_power_checks.md?plain=1#L198)
[^21]: [findings/t369_industry_power_checks.md, line 171](../../findings/t369_industry_power_checks.md?plain=1#L171)
[^22]: [findings/t369_industry_power_checks.md, line 176](../../findings/t369_industry_power_checks.md?plain=1#L176)
[^23]: [findings/t369_industry_power_checks.md, line 176](../../findings/t369_industry_power_checks.md?plain=1#L176), [findings/t369_industry_power_checks.md, line 186](../../findings/t369_industry_power_checks.md?plain=1#L186), [records/LAB_RECORD.md, line 480](../../records/LAB_RECORD.md?plain=1#L480), [findings/t369_industry_power_checks.md, line 186](../../findings/t369_industry_power_checks.md?plain=1#L186), [findings/t369_industry_power_checks.md, line 173](../../findings/t369_industry_power_checks.md?plain=1#L173)
[^24]: [findings/t369_industry_power_checks.md, line 173](../../findings/t369_industry_power_checks.md?plain=1#L173)
[^25]: [findings/t369_industry_power_checks.md, line 219](../../findings/t369_industry_power_checks.md?plain=1#L219), [findings/t369_industry_power_checks.md, line 174](../../findings/t369_industry_power_checks.md?plain=1#L174)
[^26]: [findings/t369_industry_power_checks.md, line 41](../../findings/t369_industry_power_checks.md?plain=1#L41)
[^27]: [findings/t369_industry_power_checks.md, line 186](../../findings/t369_industry_power_checks.md?plain=1#L186)
[^28]: [records/LAB_RECORD.md, line 480](../../records/LAB_RECORD.md?plain=1#L480), [findings/t369_industry_power_checks.md, line 186](../../findings/t369_industry_power_checks.md?plain=1#L186)
[^29]: [findings/t388_pulse_pinch_dipole.md, line 25](../../findings/t388_pulse_pinch_dipole.md?plain=1#L25), [findings/t388_pulse_pinch_dipole.md, line 44](../../findings/t388_pulse_pinch_dipole.md?plain=1#L44)
[^30]: [findings/t388_pulse_pinch_dipole.md, lines 50–53](../../findings/t388_pulse_pinch_dipole.md?plain=1#L50-L53)
[^31]: [findings/t388_pulse_pinch_dipole.md, line 59](../../findings/t388_pulse_pinch_dipole.md?plain=1#L59), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150)
[^32]: [findings/t388_pulse_pinch_dipole.md, line 59](../../findings/t388_pulse_pinch_dipole.md?plain=1#L59), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150), [findings/t388_pulse_pinch_dipole.md, lines 46–59](../../findings/t388_pulse_pinch_dipole.md?plain=1#L46-L59), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150)
[^33]: [findings/t388_pulse_pinch_dipole.md, line 148](../../findings/t388_pulse_pinch_dipole.md?plain=1#L148)
[^34]: [findings/t388_pulse_pinch_dipole.md, lines 36–40](../../findings/t388_pulse_pinch_dipole.md?plain=1#L36-L40), [findings/t388_pulse_pinch_dipole.md, line 148](../../findings/t388_pulse_pinch_dipole.md?plain=1#L148)
[^35]: [findings/t388_pulse_pinch_dipole.md, line 21](../../findings/t388_pulse_pinch_dipole.md?plain=1#L21), [findings/t388_pulse_pinch_dipole.md, line 46](../../findings/t388_pulse_pinch_dipole.md?plain=1#L46)
[^36]: [findings/t388_pulse_pinch_dipole.md, lines 46–59](../../findings/t388_pulse_pinch_dipole.md?plain=1#L46-L59), [findings/t388_pulse_pinch_dipole.md, line 150](../../findings/t388_pulse_pinch_dipole.md?plain=1#L150)
[^37]: [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3), [findings/t388_pulse_pinch_dipole.md, line 61](../../findings/t388_pulse_pinch_dipole.md?plain=1#L61)
[^38]: [findings/t388_pulse_pinch_dipole.md, line 25](../../findings/t388_pulse_pinch_dipole.md?plain=1#L25), [findings/t388_pulse_pinch_dipole.md, line 27](../../findings/t388_pulse_pinch_dipole.md?plain=1#L27)
[^39]: [findings/t388_pulse_pinch_dipole.md, line 27](../../findings/t388_pulse_pinch_dipole.md?plain=1#L27)
[^40]: [findings/t388_pulse_pinch_dipole.md, line 29](../../findings/t388_pulse_pinch_dipole.md?plain=1#L29), [findings/t388_pulse_pinch_dipole.md, line 40](../../findings/t388_pulse_pinch_dipole.md?plain=1#L40)
[^41]: [findings/t388_pulse_pinch_dipole.md, line 27](../../findings/t388_pulse_pinch_dipole.md?plain=1#L27), [findings/t388_pulse_pinch_dipole.md, lines 33–40](../../findings/t388_pulse_pinch_dipole.md?plain=1#L33-L40)
[^42]: [findings/t388_pulse_pinch_dipole.md, line 76](../../findings/t388_pulse_pinch_dipole.md?plain=1#L76), [findings/t388_pulse_pinch_dipole.md, line 152](../../findings/t388_pulse_pinch_dipole.md?plain=1#L152)
[^43]: [findings/t388_pulse_pinch_dipole.md, lines 76–83](../../findings/t388_pulse_pinch_dipole.md?plain=1#L76-L83), [findings/t388_pulse_pinch_dipole.md, line 152](../../findings/t388_pulse_pinch_dipole.md?plain=1#L152)
[^44]: [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3)
[^45]: [findings/t388_pulse_pinch_dipole.md, line 76](../../findings/t388_pulse_pinch_dipole.md?plain=1#L76)
[^46]: [findings/t388_pulse_pinch_dipole.md, line 78](../../findings/t388_pulse_pinch_dipole.md?plain=1#L78), [findings/t388_pulse_pinch_dipole.md, line 87](../../findings/t388_pulse_pinch_dipole.md?plain=1#L87)
[^47]: [report/audit/evidence_for_release.md, line 26](../audit/evidence_for_release.md?plain=1#L26)
[^48]: [findings/direction_d_screens.md, line 16](../../findings/direction_d_screens.md?plain=1#L16)
[^49]: [report/audit/evidence_for_release.md, line 24](../audit/evidence_for_release.md?plain=1#L24), [findings/t369_industry_power_checks.md, line 193](../../findings/t369_industry_power_checks.md?plain=1#L193)
[^50]: [findings/t369_industry_power_checks.md, line 197](../../findings/t369_industry_power_checks.md?plain=1#L197), [findings/t369_industry_power_checks.md, line 198](../../findings/t369_industry_power_checks.md?plain=1#L198)
[^51]: [findings/t369_industry_power_checks.md, line 203](../../findings/t369_industry_power_checks.md?plain=1#L203), [findings/t369_industry_power_checks.md, line 206](../../findings/t369_industry_power_checks.md?plain=1#L206)
[^52]: [findings/t369_industry_power_checks.md, line 204](../../findings/t369_industry_power_checks.md?plain=1#L204)
[^53]: [findings/t369_industry_power_checks.md, line 199](../../findings/t369_industry_power_checks.md?plain=1#L199)
[^54]: [findings/t369_industry_power_checks.md, line 199](../../findings/t369_industry_power_checks.md?plain=1#L199), [findings/t369_industry_power_checks.md, line 217](../../findings/t369_industry_power_checks.md?plain=1#L217)
[^55]: [findings/t369_industry_power_checks.md, line 209](../../findings/t369_industry_power_checks.md?plain=1#L209), [findings/t369_industry_power_checks.md, line 213](../../findings/t369_industry_power_checks.md?plain=1#L213), [findings/t369_industry_power_checks.md, line 214](../../findings/t369_industry_power_checks.md?plain=1#L214)
[^56]: [report/audit/evidence_for_release.md, line 24](../audit/evidence_for_release.md?plain=1#L24)
[^57]: [records/LAB_RECORD.md, line 479](../../records/LAB_RECORD.md?plain=1#L479), [records/LAB_RECORD.md, line 480](../../records/LAB_RECORD.md?plain=1#L480), [findings/t369_industry_power_checks.md, line 199](../../findings/t369_industry_power_checks.md?plain=1#L199)
[^58]: [records/LAB_RECORD.md, line 896](../../records/LAB_RECORD.md?plain=1#L896), [records/LAB_RECORD.md, line 896](../../records/LAB_RECORD.md?plain=1#L896)
[^59]: [findings/direction_d_screens.md, line 16](../../findings/direction_d_screens.md?plain=1#L16), [findings/t369_industry_power_checks.md, line 3](../../findings/t369_industry_power_checks.md?plain=1#L3), [findings/t369_industry_power_checks.md, line 164](../../findings/t369_industry_power_checks.md?plain=1#L164)
[^60]: [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3), [findings/t388_pulse_pinch_dipole.md, line 19](../../findings/t388_pulse_pinch_dipole.md?plain=1#L19), [findings/t388_pulse_pinch_dipole.md, line 46](../../findings/t388_pulse_pinch_dipole.md?plain=1#L46)
