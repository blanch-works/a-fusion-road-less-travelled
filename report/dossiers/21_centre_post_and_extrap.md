# Can an electric centre post or an externally held pinch earn its current?

> **Fuel** · Deuterium and tritium[^1]\
> **Geometry** · Axial plasma conductor through a Hill field, or a straight pinch held by external rods (EXTRAP)[^2]\
> **Operating point** · Hill host at 3.5 T, scaled to 3 GW.[^3] Pinch length limited to 1 km[^4]\
> **Last decision** · We authorised the screens.[^5] The end-loss check left the pinch verdict unchanged[^6]\
> **Status** · Closed

## In plain words

An axial electric current can run through a plasma centre post threading a burning ring, or straight through the fuel itself in a linear pinch held by external rods. We sized the proposed centre post and found that a 13.1 MA force-free column (with zero magnetic force on the current) at 20 V cost 17 times its power allowance.[^7] In our scan, the straight pinch did not meet the rod-loading and length limits together.[^8] We closed both designs.

We sized the centre post by applying published current ratios and a magnetic-pressure stability limit to our scaled ring. At the resulting currents, electrical resistance alone consumes more power than the design can spare. A cheaper column still twists the magnetic field lines, but leaves stability unproven.

In the straight pinch, a narrow column puts too much neutron power onto the nearby rods, whereas widening it drops the reaction rate until the machine stretches for kilometres. Even an equilibrium in which the plasma gas stands still still lets the electric current carry heat straight to an electrode.

## Design

Our centre-post calculation superimposed the magnetic field of an axial current onto a field-reversed configuration, turning the field topology into a torus without re-solving the full equilibrium.[^9] PROTO-SPHERA is a published experimental design with a current-carrying plasma column down its axis [Alladio2006].[^10] We sized our column current in two ways: from the published PROTO-SPHERA ratio of torus current to column current, and from a published stability limit on plasma pressure relative to the column’s magnetic pressure.[^11] We also traced field lines to measure the safety factor q (the number of toroidal turns per poloidal circuit).[^12]

Our EXTRAP calculation balanced the pinch’s magnetic force against thermal pressure, taking equal ion and electron temperatures, omitting helium ash and comparing flat with centrally peaked density profiles.[^13] The joint targets were a gain of 10 against end loss, 80% radial alpha retention and at most 3 MW/m² of incident neutron load within the length limit.[^4] We chose the external rod spacings and credited all radially confined alphas with heating the fuel.[^14]

## Variant cards

### Electric centre post · Closed

A modest current can twist the field lines appreciably: reaching q = 1 in the larger host costs 62 MW in the force-free column at an assumed 20 V sheath drop and 166 MW at the predicted 77 V sheath drop,[^15] against a 90 MW allowance.[^16] However, sizing on twist alone leaves the ratio of plasma pressure to the column’s magnetic pressure far outside the published stability range.[^17] The lower-cost case therefore offers no demonstrated stability margin for this host; our field-line trace establishes only the twist in the imposed field.

### PROTO-SPHERA · Transfer rejected

The published PROTO-SPHERA design deliberately uses a kink in its central column to feed twisted magnetic flux (helicity) into the surrounding plasma,[^18] specifying a 60 kA column and 120–240 kA in the torus [Alladio2006].[^19] Scaling that current ratio up to a reactor-scale Hill ring was our own proposal. Voltage lost at the electrodes (electrode fall) also matters independently of column resistance: [Alladio2006, p. S619] uses test-bench data to predict a 77 V sheath drop,[^20] which pushes even our more favourable column higher in power. The published papers offer no reactor extrapolation for this Hill geometry.[^21]

### Externally held EXTRAP pinch · Closed within the scan

In the published EXTRAP equilibrium, a radial electric field cancels axial mass drift, yet electrons still carry current and energy along the column [Lehnert1982, pp. 772–776, Eq. 29].[^6] At the hot end of that example, our independently checked hand calculation estimated 1,270 MW/m² of incident neutron load on rods placed at 5 pinch radii.[^6] Allowing a cooler remainder still limits the full 30 m length to about 35 MW of fusion against 7.5–8.4 GW of unrecovered terminal input.[^6] That extra electrical comparison is an unchecked hand estimate using a different denominator from our original end-loss test.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-341|How much current is needed?|Published current ratios applied to geometrically similar Hill hosts|9–19 MA in the smaller host and 13–27 MA at reactor scale.[^22]|Computed|Zero-dimensional screen|
|T-341, T-379|Can the post stay within budget?|Current ratio and magnetic-pressure limit|Under both sizing rules, the best supported columns across both models cost 17–178 times the allowance at 20 V.[^23]|Computed, 0-D screen|Failed, orbit stage unrun|
|T-342|Do end confinement and rod loading overlap?|Axial drift or sonic outflow, radial orbits bounded by conserved axial momentum|Closest flat case (6.32 MA, 7.5 keV, radius 0.397 m) needs 5.48 km and puts 3.24 MW/m² on the rods.[^24]|Computed|Verified within screen, no window|
|T-342|Does the radius limit decide it?|Increased radius to meet rod loading|Even at 20 MA, the shortest length is 3.93 km.[^25]|Computed|Verified within screen|
|T-371|Does the published equilibrium remove the end loss?|Replaced drift loss with current-carried heat at our closest point, assuming a cold inlet, full temperature rise and unchanged net heating per metre|Equivalent length rises from 5.48 to 9.1 km.[^6]|Unchecked hand estimate|Decision unchanged|

At 13.1 MA and an electrode fall (sheath voltage drop) of 20 V,[^26] our force-free model omits radiation and still requires 1,560 MW, while the pressure-balance model includes radiation and requires 5,070 MW.[^27] Both include parallel resistance and share a 90 MW allowance.[^16]

## What stopped it

**Killer 6, current cost**.[^28] Even the favourable force-free column exceeded its reactor-scale allowance by 17 times.[^27] In pressure balance at 3.5 T, the best supported columns cost 56–178 times the allowance at 20 V, with the upper end rising to 213 times at 77 V.[^29] At supported temperatures, most of the force-free loss is resistive.[^30] Emitting area is a separate local obstacle: using the column cross-section loads the cathode at 64–187 times the design current density.[^31]

**Killer 9, open orbits**.[^32] At our closest pinch point, the estimated alpha drift range is 14.6 km — longer than the 5.48 km column[^24] — so part of the heating credited in the length calculation could escape. Rod loading adds a local limit with no separate killer number: at radii up to 1 cm, even the widest rod arrangement misses by at least a factor of 53 while keeping adequate radial retention.[^33]

## What would reopen it

Before running alpha orbit tracing, the centre post would need a power estimate within a factor of 3 of its allowance at a supported temperature under either the current-ratio or pressure criterion.[^3] EXTRAP would need evidence bringing the joint rod-loading and end-loss limits within a factor of 3.[^34] Stability evidence alone leaves those limits intact.

## Corrections along the way

Our centre-post check (T-341) corrected the volume check, Coulomb logarithm bound and inversion fixture in the test suite.[^35]

- We moved the high mean-pressure result into a separate force-free equilibrium family. The PROTO-SPHERA papers provide no alpha-driven current credit,[^36] and we separated the higher electrode fall from the best supported row for each host and rule.[^37]

- The published EXTRAP design supplies the external rod arrangement and assumes stability, while the spacing remains our own input [Lehnert1982, pp. 769–771, Fig. 1].[^38] The damaged scan prints 2.8 MA in the prose and 2.5 MA in the caption;[^6] either reading leaves our screening verdict unchanged.[^6]

## Trace

D52, T-341, T-342, T-371 and T-379. Drivers are scripts/t341_centre_post.py, scripts/t342_extrap_window.py and scripts/t379_loose_ends.py. The wider Hill stability problem is covered in dossier 13.[^39]

[Alladio2006, pp. S614 and S621–S622],[^40] [Alladio2024, p. 5],[^41] [Hsu2006, p. 7],[^42] and [Lehnert1982, Fig. 5 and Eq. 29].[^43] [Drake1984b] remains unavailable.[^44]

[^1]: [findings/t342_extrap_window.md, line 26](../../findings/t342_extrap_window.md?plain=1#L26)
[^2]: [records/LAB_RECORD.md, line 450](../../records/LAB_RECORD.md?plain=1#L450), [records/LAB_RECORD.md, line 453](../../records/LAB_RECORD.md?plain=1#L453)
[^3]: [records/LAB_RECORD.md, line 450](../../records/LAB_RECORD.md?plain=1#L450)
[^4]: [findings/t342_extrap_window.md, line 3](../../findings/t342_extrap_window.md?plain=1#L3)
[^5]: [records/LAB_RECORD.md, line 1224](../../records/LAB_RECORD.md?plain=1#L1224)
[^6]: [records/LAB_RECORD.md, line 482](../../records/LAB_RECORD.md?plain=1#L482)
[^7]: [report/killers.md, line 31](../killers.md?plain=1#L31), [report/killers.md, line 264](../killers.md?plain=1#L264), [report/killers.md, line 360](../killers.md?plain=1#L360), [findings/t341_centre_post.md, line 95](../../findings/t341_centre_post.md?plain=1#L95), [findings/t341_centre_post.md, line 9](../../findings/t341_centre_post.md?plain=1#L9), [findings/t379_loose_ends.md, line 33](../../findings/t379_loose_ends.md?plain=1#L33), [findings/t341_centre_post.md, line 99](../../findings/t341_centre_post.md?plain=1#L99), [findings/t341_centre_post.md, line 21](../../findings/t341_centre_post.md?plain=1#L21)
[^8]: [findings/t342_extrap_window.md, line 64](../../findings/t342_extrap_window.md?plain=1#L64), [records/LAB_RECORD.md, line 453](../../records/LAB_RECORD.md?plain=1#L453)
[^9]: [findings/t341_centre_post.md, line 126](../../findings/t341_centre_post.md?plain=1#L126)
[^10]: [findings/t341_centre_post.md, line 22](../../findings/t341_centre_post.md?plain=1#L22), [findings/t341_centre_post.md, line 28](../../findings/t341_centre_post.md?plain=1#L28)
[^11]: [findings/t341_centre_post.md, line 43](../../findings/t341_centre_post.md?plain=1#L43)
[^12]: [findings/t341_centre_post.md, line 61](../../findings/t341_centre_post.md?plain=1#L61)
[^13]: [findings/t342_extrap_window.md, line 26](../../findings/t342_extrap_window.md?plain=1#L26), [findings/t342_extrap_window.md, line 27](../../findings/t342_extrap_window.md?plain=1#L27)
[^14]: [findings/t342_extrap_window.md, line 19](../../findings/t342_extrap_window.md?plain=1#L19), [findings/t342_extrap_window.md, line 12](../../findings/t342_extrap_window.md?plain=1#L12)
[^15]: [findings/t341_centre_post.md, line 88](../../findings/t341_centre_post.md?plain=1#L88), [findings/t341_centre_post.md, line 97](../../findings/t341_centre_post.md?plain=1#L97)
[^16]: [findings/t341_centre_post.md, line 6](../../findings/t341_centre_post.md?plain=1#L6)
[^17]: [findings/t341_centre_post.md, line 74](../../findings/t341_centre_post.md?plain=1#L74)
[^18]: [findings/t341_centre_post.md, line 22](../../findings/t341_centre_post.md?plain=1#L22)
[^19]: [findings/t341_centre_post.md, line 28](../../findings/t341_centre_post.md?plain=1#L28)
[^20]: [findings/t341_centre_post.md, line 32](../../findings/t341_centre_post.md?plain=1#L32)
[^21]: [findings/t341_centre_post.md, line 46](../../findings/t341_centre_post.md?plain=1#L46)
[^22]: [findings/t341_centre_post.md, line 4](../../findings/t341_centre_post.md?plain=1#L4)
[^23]: [findings/t341_centre_post.md, line 3](../../findings/t341_centre_post.md?plain=1#L3), [findings/t379_loose_ends.md, line 31](../../findings/t379_loose_ends.md?plain=1#L31)
[^24]: [findings/t342_extrap_window.md, line 64](../../findings/t342_extrap_window.md?plain=1#L64)
[^25]: [records/LAB_RECORD.md, line 453](../../records/LAB_RECORD.md?plain=1#L453)
[^26]: [findings/t341_centre_post.md, line 88](../../findings/t341_centre_post.md?plain=1#L88)
[^27]: [findings/t341_centre_post.md, line 95](../../findings/t341_centre_post.md?plain=1#L95)
[^28]: [report/killers.md, line 31](../killers.md?plain=1#L31), [report/killers.md, line 264](../killers.md?plain=1#L264), [report/killers.md, line 360](../killers.md?plain=1#L360)
[^29]: [findings/t341_centre_post.md, line 9](../../findings/t341_centre_post.md?plain=1#L9), [findings/t379_loose_ends.md, line 33](../../findings/t379_loose_ends.md?plain=1#L33)
[^30]: [findings/t341_centre_post.md, line 99](../../findings/t341_centre_post.md?plain=1#L99)
[^31]: [findings/t341_centre_post.md, line 21](../../findings/t341_centre_post.md?plain=1#L21)
[^32]: [report/killers.md, line 40](../killers.md?plain=1#L40), [report/killers.md, line 384](../killers.md?plain=1#L384)
[^33]: [findings/t342_extrap_window.md, line 98](../../findings/t342_extrap_window.md?plain=1#L98)
[^34]: [findings/t342_extrap_window.md, line 15](../../findings/t342_extrap_window.md?plain=1#L15)
[^35]: [findings/t341_centre_post.md, lines 121–122](../../findings/t341_centre_post.md?plain=1#L121-L122)
[^36]: [findings/t341_centre_post.md, line 54](../../findings/t341_centre_post.md?plain=1#L54), [findings/t341_centre_post.md, line 55](../../findings/t341_centre_post.md?plain=1#L55)
[^37]: [findings/t379_loose_ends.md, lines 31–33](../../findings/t379_loose_ends.md?plain=1#L31-L33)
[^38]: [findings/t342_extrap_window.md, line 19](../../findings/t342_extrap_window.md?plain=1#L19)
[^39]: [report/audit/evidence_for_release.md, line 299](../audit/evidence_for_release.md?plain=1#L299)
[^40]: [findings/t341_centre_post.md, line 28](../../findings/t341_centre_post.md?plain=1#L28), [findings/t341_centre_post.md, line 43](../../findings/t341_centre_post.md?plain=1#L43)
[^41]: [findings/t341_centre_post.md, line 29](../../findings/t341_centre_post.md?plain=1#L29)
[^42]: [findings/t341_centre_post.md, line 41](../../findings/t341_centre_post.md?plain=1#L41)
[^43]: [notes/publication/references.csv, line 153](../../notes/publication/references.csv?plain=1#L153), [records/LAB_RECORD.md, line 482](../../records/LAB_RECORD.md?plain=1#L482)
[^44]: [notes/publication/references.csv, line 60](../../notes/publication/references.csv?plain=1#L60)
