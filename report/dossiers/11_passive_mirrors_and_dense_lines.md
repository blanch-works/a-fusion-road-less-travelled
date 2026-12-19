# Can passive ends hold a straight fuel column, and does a denser fill help?

> **Fuel** · Deuterium and tritium, including a spin-aligned fill[^1]\
> **Geometry** · Straight mirror with a hot plug or repeated magnetic throats, then a pulsed cylinder with a wall or detached field[^2]\
> **Operating point** · Dilute pitch check at 30 keV and 5 × 10¹⁹ m⁻³.[^3] Dense line at 10 keV and 10²³–5 × 10²³ m⁻³[^4]\
> **Last decision** · We closed the dense pulsed family for shots of 5 GJ or less (D53)[^5]\
> **Status** · Hot plug and dilute train rejected, dense pulses ≤5 GJ closed, detached design parked and earlier aligned stops open

## In plain words

We checked whether an electrostatic hill, a chain of magnetic throats or a denser pulsed fill could keep fuel inside a straight tube. The electric hill ran short of positive charge, and the dilute chain of mirrors gave escaping ions too little distance to scatter. Moving to a dense pulsed column ran straight into wall heating, coil stress and the cost of replacing fuel during the shot, closing the dense pulsed family for shots up to 5 GJ.[^5]

A straight magnetic tube leaks fuel out of both ends. One proposal heats electrons near each end to build a positive electric hill that turns fuel ions back. Another lines up a train of magnetic mirrors in the path of escaping ions. In our checks, the electric hill needed more positive charge than the connected fuel could supply. The mirror train relied on collisions to deflect ions between throats, yet at the original low density most escaping ions could fly through the whole train without turning.

Packing the fuel more tightly shortens the distance between collisions and speeds up fusion, at the price of a fierce heat pulse onto the wall. Holding the plasma clear of the wall with a magnetic field traded wall melting for coil stress, copper heating and the need to pump in replacement fuel mid-shot. Aligning the nuclear spins of the fuel improved the burn, yet even at the full 200 m length limit, all six aligned fills that met the gain and stored-energy targets still exceeded the wall’s melting allowance.[^6]

## Design

At a positive electric plug peak, the same electric field that turns fuel back also pushes away some of the positive ions needed to balance the electrons’ negative charge. Our hand check allowed the ions every accessible direction of travel while counting only incoming electrons.[^7] The multiple-mirror proposal relied instead on changes in pitch—the angle between an ion’s motion and the magnetic field. An ion that enters one throat nearly parallel to the field can pass through the next throat unless a collision deflects it far enough.[^8]

In the dense pulsed line, repeated magnetic field peaks form a corrugated channel. Our model spaced those peaks by the tritium scattering length and let the residence time grow with the square of the number of mirror cells at each end.[^9] Driver gain compares fusion energy output with the energy supplied to run the shot after magnetic field recovery. We tested both holding the density steady with in-shot refuelling and letting the initial fill run down.[^10] In some trials with steep temperature gradients, ion orbits grew too large for the approximation:[^11] the small-orbit criterion requires ion orbit radii below one fifth of the temperature gradient length, and they reached 0.80 times that length at worst.[^12]

## Variant cards

### Beamless hot plug · Rejected by hand

Dropping the ion beam removes a source of positive charge right where fuel ions have the hardest time reaching. An independent hand check found an incident electron density of 0.00363 times the central density,[^7] whereas connected fuel supplies at most 0.00248 times the central density, leaving excess negative charge.[^7] That small refinement leaves the charge deficit intact. The argument assumes a thermal source of incoming electrons and adiabatic access to the peak for the proposed connected populations. Electrons keep their total energy and magnetic moment and must clear every barrier on the way.[^13] A trapped positive population would need its own account of how it is supplied and lost.

### Passive multiple mirrors · Rejected by hand

Each magnetic throat reflects some ions, which means any ion that gets through one throat arrives at the next already aimed for transmission. Our pitch-scattering calculation gives a deflection length of 206 km for deuterium.[^14] A few particles hovering near the reflection boundary can turn much sooner, but heat retention depends on whether the bulk of the escaping energy turns inside the train. These computed lengths set the collision scale; evaluating the full proposed train would still require calculating scattering along each trajectory.

### Corrugated dense line · Parked

A dense case at plasma density 2 × 10²³ m⁻³ and radius 0.10 m shows how sharply the fuel supply governs the gain. With 90% magnetic field recovery, driver gain reaches 10.5 if density is held constant, and drops to 5.05 without refuelling.[^15] That gap matters before we even count stress and heating in the copper winding. Keeping density fixed maintains fresh fusion pairs throughout the pulse, whereas a fixed initial fill thins out as the shot burns.

### Isobaric wall fill · Rejected

This proposed pressure vessel or liquid wall holds the fuel at constant pressure—roughly 200 MPa and 12 keV.[^16] At fixed pressure, raising the temperature lowers the density, so the governing figure is the reaction rate coefficient divided by temperature. In the reactivity fit used here, that ratio peaks at 25.7 keV.[^17] Even at the best temperature and the upper pressure and duration limits, the burn fraction falls short of the target. This bound already grants the vessel zero heat loss for the whole pulse. We stopped before writing a cooling model.[^18]

### Aligned single fill · Failed at the sampled stopping times

Loading spin-aligned fuel before the shot pushes fuel preparation outside the brief burn window, and the faster reaction rate gave encouraging gains in the longest columns. In the smaller-radius group, peak stored energy reached 3.84 GJ.[^19] Unfortunately, the high-gain cases dumped 11.5–36.4 times the wall’s melting allowance.[^20] Even granting the full length limit and the assumed spin-alignment history leaves the wall exposed to that heat pulse. Finding the best gain under simultaneous side-wall, energy and length limits still requires optimising over the pulse shut-off time.[^21] The sampled results already stop the tested design, regardless of how fast spin-aligned fuel can be made.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-310|Can a hot plug dispense with the ion beam?|Incident electron lower bound against the maximum fuel population, independently repeated by hand|At 180 kV and electron temperature 24 keV, electrons ≥0.00364 n₀ against fuel ≤0.00248 n₀, with n₀ the central density, leaving excess negative charge.[^7]|Hand estimate|Eliminated at desk level|
|T-310, T-345|Will passive throats scatter passing fuel back?|Hand estimate of angular diffusion, followed by a computed check of the scattering lengths|Deuterium 206 km and tritium 236 km[^22] against 50 m per end.[^8]|Verified lengths, hand inference|Dilute train rejected|
|T-345|Can a cold wall hold the dense pulse?|Compare conduction alone with conduction, radiation and prompt helium heating|Combined heat exceeded melt in all 36 cases at the longer gradient length.[^23]|Computed, verified model|Rejected|
|T-345|Can a detached field buy enough time?|Independent burn integral, residence limit, field recovery and copper heating|No hardware pass.[^24]|Computed, verified model|Plasma result conditional|
|T-352|Can a constant-pressure vessel burn enough fuel?|Maximise thermal reactivity per unit temperature before allowing any cooling|All burn limits fell short of 10%.[^18]|Computed, verified bound|Hypothesis rejected|
|T-352|Can aligned fuel avoid refilling?|Single fill with spin decay, fuel depletion and a side-wall heat test excluding end losses.[^21]|None of the 192 parameter combinations passed at its sampled shut-off time.[^25]|Computed, verified model|Failed at sampled stops, earlier stops remain open.[^26]|

When the temperature fell over one plasma radius, heat conduction alone exceeded the wall melting limit in 20 of 36 cases; over a tenth of that distance, it exceeded melt in all 36.[^27] Combined heat loading at the longer gradient length exceeded melt in all 36 cases by factors of 5.1–114.[^28] A light liner (a wall specified by mass per unit area) needed at least 4.1 × 10⁴ kg/m² in the tested cases, against a limit of 200 kg/m².[^29]

At constant density with steady refuelling and full current penetration through the copper,[^30] 138 of 648 cases reached driver gain ≥10 and passed the residence check at 99% field recovery; at 90% recovery, 24 passed.[^31] None passed the hardware limits.[^32]

At 300 MPa for 5 ms, pressure alone caps the burn fraction at 5.16% for unpolarised fuel and 7.64% with ideal spin alignment. At fixed volume, the corresponding ceilings are 5.03% and 7.36%. All miss 10%.[^18]

At the sampled shut-off times, 0 of 192 cases passed. The best gain below the melting limit was 0.63, and it required 40.1 GJ against a 10 GJ limit. The joint optimum over earlier shut-off times remains open.[^21]

## What stopped it

**Killer 1, charge balance**.[^33] In the hand estimate, incoming electrons alone brought more negative charge than all the connected fuel could balance.[^34] Heating more electrons only leaves that positive-charge deficit unfilled.

**Killer 9, open orbits**.[^35] Our hand estimate calls for about 500 times more scattering to deflect ions across the escaping angles within the available end length.[^8] In the dense calculation, the local tritium scattering length drops to 3.19 m at 5 × 10²³ m⁻³.[^36]

**Killer 16, dwell and survival**.[^37] The lowest unsupported coil stress was 1.60 GPa against a 1 GPa limit, and the smallest surface temperature rise in a single copper sheet of the winding was 927 K against a 500 K limit.[^38] A single sheet carries its current inside one electromagnetic skin depth, whereas the full-penetration calculation spreads the current through 5 cm of copper.[^39] The constant-pressure (isobaric) burn ceiling is a separate local limit without a numbered killer.

**Killer 10, supply**.[^40] Dropping in-shot refuelling wiped out 92 of the 138 plasma passes at 99% recovery and all 24 at 90%.[^41] Among the spin-aligned single fills, every sampled case that met the other requirements exceeded the side-wall melting limit.[^6]

## What would reopen it

For the hot plug, a new proposal must specify the density, residence time, current and heating power of a positive-charge reservoir at the plug.[^7] For passive mirror ends, a different density or a new scattering mechanism would justify integrating pitch changes along the full proposed train.[^8] Before any orbit work on the detached dense line, we would need a priced fuel source, external coil support and a winding design that uses the full 5 cm copper thickness.[^42]

## Corrections along the way

- Our dense-line calculation (T-345) replaced the earlier hand scattering lengths of 213 / 232 km with the computed values above.[^43] A separate screen (T-355) using the Naval Research Laboratory (NRL) collision formula gave 165 km at 30 keV and 5 × 10¹⁹ m⁻³.[^44] Both estimates dwarf the 50 m end length.[^8]
- The pulse-batch calculation (T-352) found 2.22% burn in the reference pressure case, compared with the hand estimate of 2.3%.[^45]
- Reaching 10% burn requires a reactivity per unit temperature of 4.50 × 10⁻²³ m³/s/keV under the pressure-only bound, and 4.75 × 10⁻²³ m³/s/keV at fixed volume.[^46]
- In the single-fill model, the output labelled burnup also counts fuel lost out of the ends.[^47] The high-gain cases also sit right on the inclusive 200 m length limit.[^48]

## Trace

T-310 proposals R140–141, T-345, T-386, T-355, T-352 hypotheses R153–154, C18-01 and D53.[^49] Drivers are scripts/t345_dense_line.py, scripts/t352_pulse_batch.py and scripts/t355_council18_screens.py. The pressure bound uses the [Bosch1992] thermal reactivity fit.[^16] The rebounding liner is covered in dossier 22.[^50]

[^1]: [findings/t345_dense_line.md, line 5](../../findings/t345_dense_line.md?plain=1#L5), [records/LAB_RECORD.md, line 968](../../records/LAB_RECORD.md?plain=1#L968)
[^2]: [records/LAB_RECORD.md, line 423](../../records/LAB_RECORD.md?plain=1#L423), [records/LAB_RECORD.md, line 456](../../records/LAB_RECORD.md?plain=1#L456)
[^3]: [findings/t345_dense_line.md, line 33](../../findings/t345_dense_line.md?plain=1#L33)
[^4]: [records/LAB_RECORD.md, line 456](../../records/LAB_RECORD.md?plain=1#L456)
[^5]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^6]: [findings/t352_pulse_batch.md, lines 66–69](../../findings/t352_pulse_batch.md?plain=1#L66-L69)
[^7]: [records/LAB_RECORD.md, line 955](../../records/LAB_RECORD.md?plain=1#L955)
[^8]: [records/LAB_RECORD.md, line 956](../../records/LAB_RECORD.md?plain=1#L956)
[^9]: [findings/t345_dense_line.md, line 81](../../findings/t345_dense_line.md?plain=1#L81), [findings/t345_dense_line.md, line 82](../../findings/t345_dense_line.md?plain=1#L82)
[^10]: [findings/t345_dense_line.md, line 14](../../findings/t345_dense_line.md?plain=1#L14), [findings/t345_dense_line.md, line 22](../../findings/t345_dense_line.md?plain=1#L22), [findings/t345_dense_line.md, line 87](../../findings/t345_dense_line.md?plain=1#L87)
[^11]: [findings/t345_dense_line.md, line 24](../../findings/t345_dense_line.md?plain=1#L24)
[^12]: [findings/t345_dense_line.md, line 73](../../findings/t345_dense_line.md?plain=1#L73)
[^13]: [report/audit/evidence_for_release.md, line 344](../audit/evidence_for_release.md?plain=1#L344), [scripts/t284_screen.py, lines 88–95](../../scripts/t284_screen.py?plain=1#L88-L95)
[^14]: [findings/t345_dense_line.md, lines 33–34](../../findings/t345_dense_line.md?plain=1#L33-L34)
[^15]: [findings/t386_review4_checks.md, line 40](../../findings/t386_review4_checks.md?plain=1#L40)
[^16]: [records/LAB_RECORD.md, line 969](../../records/LAB_RECORD.md?plain=1#L969)
[^17]: [findings/t352_pulse_batch.md, line 26](../../findings/t352_pulse_batch.md?plain=1#L26)
[^18]: [findings/t352_pulse_batch.md, line 61](../../findings/t352_pulse_batch.md?plain=1#L61)
[^19]: [findings/t352_pulse_batch.md, line 68](../../findings/t352_pulse_batch.md?plain=1#L68)
[^20]: [findings/t352_pulse_batch.md, line 69](../../findings/t352_pulse_batch.md?plain=1#L69)
[^21]: [findings/t352_pulse_batch.md, line 27](../../findings/t352_pulse_batch.md?plain=1#L27)
[^22]: [findings/t345_dense_line.md, line 34](../../findings/t345_dense_line.md?plain=1#L34)
[^23]: [findings/t345_dense_line.md, line 11](../../findings/t345_dense_line.md?plain=1#L11), [findings/t345_dense_line.md, line 10](../../findings/t345_dense_line.md?plain=1#L10), [findings/t345_dense_line.md, line 12](../../findings/t345_dense_line.md?plain=1#L12)
[^24]: [findings/t345_dense_line.md, line 14](../../findings/t345_dense_line.md?plain=1#L14), [findings/t345_dense_line.md, line 15](../../findings/t345_dense_line.md?plain=1#L15)
[^25]: [findings/t352_pulse_batch.md, line 27](../../findings/t352_pulse_batch.md?plain=1#L27), [findings/t352_pulse_batch.md, line 27](../../findings/t352_pulse_batch.md?plain=1#L27), [findings/t352_pulse_batch.md, line 64](../../findings/t352_pulse_batch.md?plain=1#L64)
[^26]: [records/LAB_RECORD.md, line 463](../../records/LAB_RECORD.md?plain=1#L463)
[^27]: [findings/t345_dense_line.md, line 11](../../findings/t345_dense_line.md?plain=1#L11)
[^28]: [findings/t345_dense_line.md, line 10](../../findings/t345_dense_line.md?plain=1#L10)
[^29]: [findings/t345_dense_line.md, line 74](../../findings/t345_dense_line.md?plain=1#L74), [findings/t345_dense_line.md, line 12](../../findings/t345_dense_line.md?plain=1#L12)
[^30]: [findings/t345_dense_line.md, line 20](../../findings/t345_dense_line.md?plain=1#L20)
[^31]: [findings/t345_dense_line.md, line 14](../../findings/t345_dense_line.md?plain=1#L14)
[^32]: [findings/t345_dense_line.md, line 15](../../findings/t345_dense_line.md?plain=1#L15)
[^33]: [report/killers.md, line 29](../killers.md?plain=1#L29), [report/killers.md, lines 256–258](../killers.md?plain=1#L256-L258)
[^34]: [records/LAB_RECORD.md, line 954](../../records/LAB_RECORD.md?plain=1#L954)
[^35]: [report/killers.md, line 40](../killers.md?plain=1#L40), [report/killers.md, line 384](../killers.md?plain=1#L384)
[^36]: [findings/t345_dense_line.md, line 82](../../findings/t345_dense_line.md?plain=1#L82)
[^37]: [report/killers.md, line 43](../killers.md?plain=1#L43), [report/killers.md, line 386](../killers.md?plain=1#L386), [report/killers.md, line 409](../killers.md?plain=1#L409)
[^38]: [findings/t345_dense_line.md, line 16](../../findings/t345_dense_line.md?plain=1#L16), [findings/t345_dense_line.md, line 17](../../findings/t345_dense_line.md?plain=1#L17)
[^39]: [findings/t345_dense_line.md, line 51](../../findings/t345_dense_line.md?plain=1#L51), [findings/t345_dense_line.md, line 102](../../findings/t345_dense_line.md?plain=1#L102), [findings/t345_dense_line.md, line 128](../../findings/t345_dense_line.md?plain=1#L128), [findings/t345_dense_line.md, line 137](../../findings/t345_dense_line.md?plain=1#L137)
[^40]: [report/killers.md, line 41](../killers.md?plain=1#L41)
[^41]: [findings/t386_review4_checks.md, lines 37–38](../../findings/t386_review4_checks.md?plain=1#L37-L38), [findings/t345_dense_line.md, line 22](../../findings/t345_dense_line.md?plain=1#L22)
[^42]: [findings/t345_dense_line.md, line 19](../../findings/t345_dense_line.md?plain=1#L19), [findings/t345_dense_line.md, line 20](../../findings/t345_dense_line.md?plain=1#L20), [findings/t345_dense_line.md, line 21](../../findings/t345_dense_line.md?plain=1#L21), [findings/t345_dense_line.md, line 22](../../findings/t345_dense_line.md?plain=1#L22)
[^43]: [findings/t345_dense_line.md, lines 34–36](../../findings/t345_dense_line.md?plain=1#L34-L36)
[^44]: [findings/t355_council18_screens.md, line 55](../../findings/t355_council18_screens.md?plain=1#L55)
[^45]: [findings/t352_pulse_batch.md, line 37](../../findings/t352_pulse_batch.md?plain=1#L37)
[^46]: [findings/t352_pulse_batch.md, line 38](../../findings/t352_pulse_batch.md?plain=1#L38), [findings/t352_pulse_batch.md, line 26](../../findings/t352_pulse_batch.md?plain=1#L26)
[^47]: [findings/t352_pulse_batch.md, line 71](../../findings/t352_pulse_batch.md?plain=1#L71)
[^48]: [findings/t352_pulse_batch.md, line 66](../../findings/t352_pulse_batch.md?plain=1#L66), [findings/t352_pulse_batch.md, line 27](../../findings/t352_pulse_batch.md?plain=1#L27)
[^49]: [records/LAB_RECORD.md, line 423](../../records/LAB_RECORD.md?plain=1#L423), [records/LAB_RECORD.md, line 456](../../records/LAB_RECORD.md?plain=1#L456), [records/LAB_RECORD.md, line 463](../../records/LAB_RECORD.md?plain=1#L463), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^50]: [report/audit/evidence_for_release.md, line 301](../audit/evidence_for_release.md?plain=1#L301)
