# Can a chain of small field-reversed plasmas share enough heat?

> **Fuel** · Deuterium and tritium[^1]\
> **Geometry** · Separate magnetic wells in a common solenoid[^2]\
> **Operating point** · Illustrative module of radius 17 cm at 20 keV and 4.13 T, producing 2.9 MW of fusion power[^3]\
> **Last decision** · The preliminary host budget stopped orbit tracing before it began (T-239, D39) and the module review kept it parked (T-330)[^4]\
> **Status** · Parked

## In plain words

Putting a chain of small field-reversed plasma rings inside one long solenoid could let neighbouring rings catch heat from escaping fusion-born helium nuclei. Even when we credited the chain with every last joule of that helium energy, each small ring still needed 0.20 s of heat confinement against an unchecked extrapolation of 81–116 µs. That gap stopped the proposal before we ever traced an orbit.[^4]

Small rings are closer in size to the cases where a conducting wall and an ion beam helped control tilt. Their drawback is that fast helium nuclei (alpha particles) can readily escape a single small ring. Stringing several rings together inside a shared magnet raises the hope that a neighbour will absorb the heat that one ring loses.

Checking whether orbit tracing is worth the effort takes only a quick energy balance. Give the entire chain credit for all the alpha energy produced, then ask how long each ring must hold its thermal energy for that heating to keep the burn going. Even under that generous assumption, the small ring misses the target by a wide margin on the available confinement estimates.

Related proposals try to sustain the plasma current, delay tilt or coast a burning ring down a tube. Each faces its own separate hurdle before it could help a working chain.

## Design

Magnetic constrictions between neighbouring wells would keep the individual fuel rings apart. To heat a neighbour, a fast alpha particle has to pass through a constriction without hitting the wall, enter dense fuel and slow down there. Summing over identical cells scales the stored thermal energy and the available heating by the same factor, so each alpha’s energy can be counted only once, wherever it lands.[^5]

Our illustrative module stores 132 kJ of thermal energy. Its power budget allows 0.29 MW of absorbed auxiliary heating, about 0.58 MW of alpha heating and 0.038 MW of bremsstrahlung (radiation from deflected electrons), with 20% held in reserve.[^6] The estimates below test whether the host ring can hold that heat; the proposed intercell orbit calculation remains unbuilt.

## Variant cards

### Beaded necklace · Parked

This layout holds separate plasma rings in neighbouring magnetic wells. Because a fast alpha can explore a wider region than a thermal fuel ion, a chain could in principle capture heat that a single ring would lose. Even with perfect alpha heating, however, the small module still needs at least 200 ms of energy confinement.[^7] Our preliminary budget already grants perfect access between cells; a full test would still have to show a clear path through the magnetic throat away from the wall and show evidence that alphas slow down inside the neighbouring fuel.[^8]

### Odd-parity rotating drive · Conditional

This proposal drives plasma current with an antisymmetric rotating magnetic field[^9] [Hoffman2006, p. 1]. The catch is that the conducting shell needed to resist tilt can also shield the plasma from the rotating-field coils. In TCS, a rotating-field experiment, field penetration was estimated at roughly 0.2 of the separatrix radius, indicating the radial depth involved [Hoffman2006, p. 1]. Combining shell and drive requires its own calculation of field transfer through the wall at operating frequency, current delivered near the magnetic null and power lost per sustained ampere.[^10] The plasma and the coil cooling system each carry a different share of that power bill.

### Rotating conductor · Conditional

The proposal spins a liquid-metal wall around the plasma. In a separate short, wide (oblate) calculation with a stationary fitted shell, one case required a midplane gap of at most 6% of the plasma radius [Belova2001, Fig. 4].[^11] A rotating wall still needs its own check of how induced currents close around the exhaust ports at both ends.[^12] What matters is the speed of the disturbance relative to the metal: a mode that rotates with the wall loses the benefit of spinning it, and fast internal tilt (motion inside the plasma boundary) remains a separate threat.[^13]

### Rapid modulation · Rejected for scalar torque

This idea borrows from stabilising an inverted pendulum by shaking its pivot. In the rigid-body tilt equation, γ is the undriven growth rate, ω is the modulation frequency and h is the fractional swing in the torque coefficient. High-frequency averaging requires h > √2 ω/γ,[^12] and a direct sign argument rules out stabilisation whenever the torque coefficient stays positive.[^14] Reopening the idea would require a different torque law plus a budget for energy losses in the surrounding metal, the driving coils and the plasma itself.[^12]

### Translating ring · Open

A plasma ring coasting down a stationary conducting tube changes the magnetic flux linked by the wall, inducing currents that heat the metal and brake the ring. In our unchecked hand example, a 205 MJ fill producing 3 GW needs at least 0.683 s for a 10× energy return, which limits its speed over 50 m to 73 m/s before fuel depletion.[^15] The proposed check integrates wall heating during current decay and compares it with magnetic work, accepting passive coasting if wall heating over 50 m stays below 10% of the initial forward kinetic energy.[^16] Pushing the ring with a graded driving field requires a separate force and work balance.[^17]

## What was tested

|Tests or proposals|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-239|Can a neighbour use escaping alphas?|Proposed access bound followed by return paths if warranted|The preliminary thermal budget stopped the access calculation before it began.[^18]|Unrun|Parked|
|D39 host budget|Could ideal sharing suffice?|Compare no deposition with complete deposition|Required energy lifetime falls from about 0.66 s to 0.20 s.[^19]|Hand energy balance|Preliminary requirement|
|T-330 host review|Is that lifetime plausible?|Scale the hot LSX deuterium experiment at fixed separatrix-to-coil radius ratio|81–116 µs for the small module.[^7]|Unchecked hand extrapolation|Preliminary, host parked|
|Odd-parity drive|Can the applied field reach the current layer?|Compare with rotating-field penetration in TCS|Typical depth about 0.2 of separatrix radius in that comparison [Hoffman2006, p. 1].|Published estimate|Through-shell drive untested|
|Rotating conductor|Can image currents oppose the motion?|Check paths around ends and mode speed relative to wall|Current closure around the end ports remains open.[^20]|Design assumption|Untested|
|Rapid modulation|Can periodic torque suppress tilt?|Rigid scalar model, torque coefficient of fixed sign|A growing positive solution survives for h ≤ 1.[^14]|Unchecked hand argument|Rejected for this law|
|T-343 note|Can a hot ring coast down a tube?|Compare fill energy and forward kinetic energy for an assumed transit|Even a one-watt brake acting for half a second would take most of that energy.[^15] At 100 m/s the inferred thermal mass carries only 0.74 J of forward motion to overcome magnetic braking.[^15]|Unchecked hand estimate|Machine test open|

## What stopped it

**Killer 7, heat loss**.[^21] Even perfect heat sharing between rings reduces the required confinement time by at most a factor of 3.3.[^19] Our small-cell extrapolation starts from the tabulated LSX experiment energy lifetime of 52–74 µs at a derived deuterium ion temperature of 1 keV;[^22] the colder FRX-C/LSM experiment gave a fitted lifetime around 100 µs at radii of 14–18 cm.[^23] The LSX scaling is a guide to priorities rather than a proven physical ceiling, and the larger D–T extrapolation in dossier 13 uses a different radius and temperature.[^24]

**Killer 8, global tilt**.[^25] A rotating conductor still needs induced currents that close around the ends, and rapid modulation needs a genuine restoring torque—the simple scalar law fails before we even count coil power.[^12] Shielding of the rotating drive by the conducting shell and magnetic braking on a translating ring are local blockers without numbered killers.

## What would reopen it

A host ring with credible thermal confinement near 67 ms or better would trigger a fresh heat budget.[^26] The illustrative cell still needs 200 ms even with perfect sharing. The useful window is where a single cell fails alone yet could pass with shared heat. If a host enters that window, we would first bound alpha access between adjacent cells using conserved energy and canonical angular momentum (including the magnetic contribution), crediting every eligible particle with all of its remaining energy. If that bound still falls short, stop; otherwise track returning paths and material losses, then check slowing in the neighbouring fuel.[^8]

## Corrections along the way

- The host energy budget halted the proposed heat-sharing test before orbit tracing (T-239),[^27] and the later module review kept it parked (T-330).[^28]
- For the odd-parity rotating drive, the assumed rotating field of 0.3 of the main field came from an unchecked search summary; penetration and losses depend on the specific device.[^29]
- The modulation amplitude h applies to torque; translating it into a coil field swing requires a magnetic model.[^12]
- The translating-ring estimate uses energy confinement time as a guide to length, whereas paying back the energy cost of a fill sets a separate residence-time requirement.[^15]

## Trace

D39, T-239, T-330, R118 and the T-343 note. The sharing proposal would adapt scripts/t232_prompt.py.[^30] The proposed brake calculation uses the decaying part of the field in scripts/t335_long_ellipse.py.[^31] Neither has a dedicated completed driver. The lifetime fit is [Hoffman1993, Fig. 10].[^32] [Hoffman2006, p. 1] supplies the rotating-field comparison.[^33] See dossier 16 for merging and compression.

[^1]: [notes/frc_test_campaign.md, line 3](../../notes/frc_test_campaign.md?plain=1#L3)
[^2]: [notes/frc_test_campaign.md, line 13](../../notes/frc_test_campaign.md?plain=1#L13), [notes/frc_test_campaign.md, line 42](../../notes/frc_test_campaign.md?plain=1#L42)
[^3]: [findings/frc_scale.md, line 51](../../findings/frc_scale.md?plain=1#L51), [notes/frc_test_campaign.md, line 21](../../notes/frc_test_campaign.md?plain=1#L21), [notes/frc_test_campaign.md, line 30](../../notes/frc_test_campaign.md?plain=1#L30)
[^4]: [records/LAB_RECORD.md, line 352](../../records/LAB_RECORD.md?plain=1#L352), [notes/t330_frc_line_review.md, line 28](../../notes/t330_frc_line_review.md?plain=1#L28), [notes/t330_frc_line_review.md, line 29](../../notes/t330_frc_line_review.md?plain=1#L29)
[^5]: [notes/frc_test_campaign.md, line 34](../../notes/frc_test_campaign.md?plain=1#L34), [notes/frc_test_campaign.md, line 42](../../notes/frc_test_campaign.md?plain=1#L42), [notes/frc_test_campaign.md, line 43](../../notes/frc_test_campaign.md?plain=1#L43)
[^6]: [notes/frc_test_campaign.md, line 30](../../notes/frc_test_campaign.md?plain=1#L30)
[^7]: [notes/t330_frc_line_review.md, line 28](../../notes/t330_frc_line_review.md?plain=1#L28)
[^8]: [notes/frc_test_campaign.md, line 42](../../notes/frc_test_campaign.md?plain=1#L42), [notes/frc_test_campaign.md, line 43](../../notes/frc_test_campaign.md?plain=1#L43)
[^9]: [notes/frc_test_campaign.md, line 17](../../notes/frc_test_campaign.md?plain=1#L17)
[^10]: [notes/t330_frc_line_review.md, line 38](../../notes/t330_frc_line_review.md?plain=1#L38)
[^11]: [findings/frc_options.md, line 23](../../findings/frc_options.md?plain=1#L23)
[^12]: [notes/frc_test_campaign.md, line 59](../../notes/frc_test_campaign.md?plain=1#L59)
[^13]: [notes/frc_test_campaign.md, line 18](../../notes/frc_test_campaign.md?plain=1#L18)
[^14]: [notes/t330_frc_line_review.md, line 40](../../notes/t330_frc_line_review.md?plain=1#L40)
[^15]: [notes/t343_obscure_variants_triage.md, line 21](../../notes/t343_obscure_variants_triage.md?plain=1#L21)
[^16]: [notes/t343_obscure_variants_triage.md, line 23](../../notes/t343_obscure_variants_triage.md?plain=1#L23)
[^17]: [notes/t343_obscure_variants_triage.md, line 22](../../notes/t343_obscure_variants_triage.md?plain=1#L22), [notes/t343_obscure_variants_triage.md, line 23](../../notes/t343_obscure_variants_triage.md?plain=1#L23)
[^18]: [records/LAB_RECORD.md, line 352](../../records/LAB_RECORD.md?plain=1#L352), [notes/frc_test_campaign.md, line 44](../../notes/frc_test_campaign.md?plain=1#L44)
[^19]: [notes/frc_test_campaign.md, line 34](../../notes/frc_test_campaign.md?plain=1#L34)
[^20]: [notes/t330_frc_line_review.md, line 39](../../notes/t330_frc_line_review.md?plain=1#L39)
[^21]: [report/killers.md, line 38](../killers.md?plain=1#L38), [report/killers.md, line 352](../killers.md?plain=1#L352)
[^22]: [notes/frc_test_campaign.md, line 37](../../notes/frc_test_campaign.md?plain=1#L37), [notes/frc_measured_corner.md, line 36](../../notes/frc_measured_corner.md?plain=1#L36), [notes/frc_measured_corner.md, line 61](../../notes/frc_measured_corner.md?plain=1#L61)
[^23]: [notes/frc_test_campaign.md, line 36](../../notes/frc_test_campaign.md?plain=1#L36)
[^24]: [notes/t330_frc_line_review.md, line 78](../../notes/t330_frc_line_review.md?plain=1#L78)
[^25]: [report/killers.md, line 39](../killers.md?plain=1#L39), [report/killers.md, line 334](../killers.md?plain=1#L334)
[^26]: [notes/frc_test_campaign.md, line 40](../../notes/frc_test_campaign.md?plain=1#L40)
[^27]: [records/LAB_RECORD.md, line 352](../../records/LAB_RECORD.md?plain=1#L352)
[^28]: [notes/t330_frc_line_review.md, line 29](../../notes/t330_frc_line_review.md?plain=1#L29)
[^29]: [records/LAB_RECORD.md, line 933](../../records/LAB_RECORD.md?plain=1#L933), [notes/t330_frc_line_review.md, line 37](../../notes/t330_frc_line_review.md?plain=1#L37)
[^30]: [notes/frc_test_campaign.md, line 43](../../notes/frc_test_campaign.md?plain=1#L43), [notes/publication/test_map.csv, line 233](../../notes/publication/test_map.csv?plain=1#L233)
[^31]: [notes/t343_obscure_variants_triage.md, line 22](../../notes/t343_obscure_variants_triage.md?plain=1#L22)
[^32]: [notes/frc_test_campaign.md, line 37](../../notes/frc_test_campaign.md?plain=1#L37)
[^33]: [notes/t330_frc_line_review.md, line 37](../../notes/t330_frc_line_review.md?plain=1#L37)
