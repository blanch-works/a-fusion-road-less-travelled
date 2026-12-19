# Can a reversed-field pinch or spheromak pay for a fresh pulse?

> **Fuel** · Deuterium and tritium[^1]\
> **Geometry** · Reversed-field pinch with scheduled dumps, or gun-formed spheromak inside a liquid-metal flux conserver[^2]\
> **Operating point** · Pinch at 15 keV, β_tot 0.150 and 0.154.[^3] Spheromak edge field 12 T[^4]\
> **Last decision** · We recorded a narrow preliminary miss for the reversed-field pinch under Chapman’s convention. The best gain was 9.9769 against 10. The margin lies within the model uncertainty, so cycle feasibility remains open. We stopped work on this pinch.[^5] The separate end-of-pulse expansion stroke passed only its energy screen.[^6] The spheromak failed its cycle test[^7]\
> **Status** · Conditional

## In plain words

Emptying helium ash along with the leftover fuel after each pulse avoids steady-state ash buildup, but every fresh cycle has to pay for a new hot fill and a rebuilt magnetic field. We tested whether two pulsed toroidal layouts could repay that cost: a reversed-field pinch (a torus whose toroidal magnetic field reverses near the wall) and a spheromak (a compact magnetic plasma ring formed by a plasma gun). The reversed-field pinch missed its gain target by a sliver smaller than our model uncertainty, so we stopped work on it while leaving cycle feasibility open.[^8] The spheromak failed its heated-cycle calculation.[^9]

In the reversed-field pinch, the cost of restoring the field depends on how much magnetic energy sits inside the plasma. The published experiment reported plasma pressure relative to the total magnetic field at the boundary. Under that convention, every magnetic profile we tested fell just short once we included the electrical heating needed to drive the plasma current—though the gap is smaller than the uncertainty in our model. A separate calculation credited mechanical work recovered by letting the hot gas expand before discharge, using an earlier field convention; whether external circuits can actually capture that work remains untested.

The spheromak ran into a different wall. A colder, longer burn could spread the energy cost of forming the magnetic ring over more fusion output, but heat leaked out too rapidly to sustain that burn cheaply.

## Design

The proposed reversed-field pinch burns between scheduled ash dumps.[^10] Our calculation holds temperature constant, tracks helium buildup and chooses the best dump time within the ash limit. Cycle gain Q divides fusion yield by the energy spent on the initial hot fill, the unrecovered share of the magnetic field and heating during the burn. The heater supplies any power shortfall after alpha-particle heating, and resistive (ohmic) heating from the plasma current sets a floor on input power even when that shortfall disappears.[^11]

Our screen asked for Q ≥ 10 with magnetic-field energy recovery ≤90%, helium ash ≤5% and a required energy confinement time ≤0.25 s.[^10] The pressure ratio β compares plasma pressure with magnetic pressure. The published experiment reports volume-averaged thermal pressure relative to the total boundary field, β_tot 15.4%, alongside poloidal β_θ 18.1% [Chapman2001, Table I, p. 205001-3 and p. 205001-4].[^12] We used their ratio to pick a Bessel magnetic profile, labelled by its dimensionless field twist μa.[^13]

In the proposed spheromak, a plasma gun creates the magnetic ring and a liquid-metal flux conserver (a conducting liquid shell) holds the magnetic flux while the plasma decays. Assuming a gun efficiency of 0.4, magnetic energy divided by fusion yield had to stay at or below 0.04 before counting heat losses.[^7]

## Variant cards

### Reversed-field pinch · Marginal miss

Flushing the pinch between pulses starts every burn with clean fuel, and the magnetic profile sets how much field energy must be replaced each cycle. We tested a family of Bessel-function profiles against the published boundary pressure ratio. Every profile fell short of the gain target once minimum resistive heating was charged, and even infinite confinement time cannot remove that floor.[^14] The miss sits inside the uncertainty of this preliminary cycle model. We did not take this version further.[^15]

### Last stroke · Open

At the end of a burn, the gas still holds useful pressure, so letting it expand against the magnetic field could return work before the fuel and ash are dumped. Under the earlier edge-poloidal reading,[^16] an ideal expansion stroke credits 14.4% of the input energy.[^17] However, the field recovery already counted in the pulse budget must still happen during that same expansion; treating gas pressure and magnetic field as independent pots of recoverable energy risks double-counting. This calculation sets an upper bound on available work, and whether connected circuits can collect it remains open.[^18]

### Liquid-conserver spheromak · Rejected

The liquid shell acts as a conducting boundary around a decaying magnetic ring. In the original geometry, even a flat 30 s burn leaves a magnetic-energy-to-yield ratio of 0.053.[^19] A revised case lowers the temperature and sets density to 3.0 × 10²¹ m⁻³:[^20] a constant 30 s burn at 6.2 keV brings that ratio down to 0.031, clearing the 0.04 formation limit[^21] by assuming the plasma stays hot throughout. The separate heated-cycle scan skipped that formation temperature,[^22] and even its best gains fell far short of the cycle target. Thickening the liquid wall addresses a separate requirement for magnetic stability.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-352 → T-379|Can the pinch burn until the dump?|Bessel profiles, full deposition, 90% recovery and 0.25 s confinement[^23]|Q 9.56–9.98 against 10 at β_tot 0.150 and 0.154.[^24]|Computed, preliminary|Marginal miss[^10]|
|T-363|Can expansion close the gap?|Earlier edge-poloidal profile μa = 2.55[^25]|At 0.25 s confinement, Q rose from 9.74 to 11.4 for a lossless stroke.[^26]|Computed, verified energy bound|First screen only|
|T-352|Can the spheromak pay for formation?|Cylindrical relaxed field checked by quadrature[^4]|Magnetic energy divided by yield was 0.176 at 25% burn.[^19]|Computed, verified model|Original fails, revised bound clears|
|T-352|Can the heated cycle sustain the burn across a separate temperature scan?|Include conduction at thermal diffusivity 2 m²/s and check shell thickness for tilt.[^27]|Cycle Q peaked at 1.85 at 10 and 12 keV,[^28] against a target of 10. Confinement time 0.096 s.[^7]|Computed, verified model|Rejected in this model|

Our initial pinch calculation tried both volume-averaged and edge-poloidal pressure conventions.[^29] Switching to the total boundary field, the profile that matches both published pressure ratios gives Q = 9.70 at μa = 2.78.[^24]

For the expansion-stroke check, we expanded the minor radius by a factor of 1.3 at fixed major radius. Crediting a fraction 0.975 of the calculated thermal expansion work against input power gave Q = 11.3 on the original grid[^26] (that 0.975 factor credits 97.5% of the thermal expansion work[^30]). Doubling the time grid reproduced both the baseline and lossless-stroke gains.[^31]

The spheromak heater calculation omits changes in particle inventory at fixed temperature.[^4] The revised constant-temperature burn at 6.2 keV for 30 s reached a formation ratio of 0.031,[^20] inside the 0.04 limit.[^7]

## What stopped it

**Killer 5, ash inventory**.[^32] The last-stroke case dumps at 0.81 s with 4.99% ash,[^33] capping how long the pulse has to earn back its initial fill. Making energy confinement arbitrarily long still leaves gain pinned at the resistive-heating floor.[^34]

**Killer 16, dwell and survival**.[^35] At μa 2.55 and β_tot 0.150, the heating-free gain bound is 10.1, which drops to Q 9.85 once the heater is charged.[^36] Even right at 5% ash, the highest resistive (ohmic) heating ceiling is 9.99.[^37] The assumed heating floor uses only the square of the mean axial current; at μa = 2.55, a hand estimate puts the force-free mean-square current about 3.5 times higher.[^37] The 0.2–4% shortfall sits well inside model uncertainty, so this marginal miss leaves cycle feasibility unsettled.[^15]

**Killer 8, global tilt**.[^38] Holding the spheromak's magnetic flux for 10 s requires an estimated 1.36 m shell of lithium or 6.8 m of lead–lithium.[^39] Even before that, the cycle fails on heat conduction, which carries no separate killer number here.

## What would reopen it

We stopped work on the marginal reversed-field pinch case.[^10] Assessing the open last-stroke option requires calculating linked magnetic flux, field reversal and circuit coupling; with the 0.975 work factor, reaching Q ≥ 10 needs field recovery ≥0.876 compared with the assumed 0.90.[^40] Reopening the spheromak requires clearing both the full heat balance and the tilt-shell requirement in the same geometry.[^7]

## Corrections along the way

- We replaced a hand estimate of 0.23 s for required confinement time with 0.192 s under the volume definition (the 0.23 s setting had given Q 13.3).[^41] Neither original pressure-ratio denominator matched the published total beta.[^42]
- A hand estimate of 0.50 GJ for the spheromak's magnetic energy understated the cylindrical field energy of 0.962 GJ.[^43]
- Because the original edge ceiling omitted heater input, we used the gain including resistive heating as the baseline for the expansion-stroke calculation.[^44]

## Trace

D53 and D54. C18-10 covers T-352 hypotheses R157 and R158. The revised calculation (T-379) applies [Chapman2001, Table I, p. 205001-3 and p. 205001-4].[^12] C19-20 covers T-363 hypothesis R198.[^45] Drivers are scripts/t352_pulse_batch.py, scripts/t379_loose_ends.py and scripts/t363_council19_screens.py.

[^1]: [findings/t352_pulse_batch.md, line 14](../../findings/t352_pulse_batch.md?plain=1#L14), [findings/t345_dense_line.md, line 5](../../findings/t345_dense_line.md?plain=1#L5)
[^2]: [records/LAB_RECORD.md, line 972](../../records/LAB_RECORD.md?plain=1#L972), [records/LAB_RECORD.md, line 973](../../records/LAB_RECORD.md?plain=1#L973)
[^3]: [findings/t352_pulse_batch.md, line 119](../../findings/t352_pulse_batch.md?plain=1#L119), [findings/t379_loose_ends.md, lines 13–20](../../findings/t379_loose_ends.md?plain=1#L13-L20)
[^4]: [findings/t352_pulse_batch.md, line 127](../../findings/t352_pulse_batch.md?plain=1#L127)
[^5]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 490](../../records/LAB_RECORD.md?plain=1#L490)
[^6]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 1013](../../records/LAB_RECORD.md?plain=1#L1013)
[^7]: [records/LAB_RECORD.md, line 973](../../records/LAB_RECORD.md?plain=1#L973)
[^8]: [findings/t352_pulse_batch.md, lines 120–124](../../findings/t352_pulse_batch.md?plain=1#L120-L124), [findings/t379_loose_ends.md, line 9](../../findings/t379_loose_ends.md?plain=1#L9), [records/LAB_RECORD.md, line 490](../../records/LAB_RECORD.md?plain=1#L490), [findings/t379_loose_ends.md, line 18](../../findings/t379_loose_ends.md?plain=1#L18), [records/LAB_RECORD.md, line 972](../../records/LAB_RECORD.md?plain=1#L972)
[^9]: [findings/t352_pulse_batch.md, line 31](../../findings/t352_pulse_batch.md?plain=1#L31), [findings/t352_pulse_batch.md, line 132](../../findings/t352_pulse_batch.md?plain=1#L132), [findings/t352_pulse_batch.md, line 134](../../findings/t352_pulse_batch.md?plain=1#L134), [records/LAB_RECORD.md, line 973](../../records/LAB_RECORD.md?plain=1#L973)
[^10]: [records/LAB_RECORD.md, line 972](../../records/LAB_RECORD.md?plain=1#L972)
[^11]: [scripts/t352_pulse_batch.py, line 694](../../scripts/t352_pulse_batch.py?plain=1#L694), [scripts/t352_pulse_batch.py, line 714](../../scripts/t352_pulse_batch.py?plain=1#L714), [scripts/t352_pulse_batch.py, line 720](../../scripts/t352_pulse_batch.py?plain=1#L720)
[^12]: [notes/publication/references.csv, line 37](../../notes/publication/references.csv?plain=1#L37)
[^13]: [findings/t379_loose_ends.md, line 7](../../findings/t379_loose_ends.md?plain=1#L7)
[^14]: [findings/t379_loose_ends.md, line 22](../../findings/t379_loose_ends.md?plain=1#L22)
[^15]: [records/LAB_RECORD.md, line 490](../../records/LAB_RECORD.md?plain=1#L490)
[^16]: [scripts/t363_council19_screens.py, lines 287–296](../../scripts/t363_council19_screens.py?plain=1#L287-L296)
[^17]: [findings/t363_council19_screens.md, line 125](../../findings/t363_council19_screens.md?plain=1#L125)
[^18]: [findings/t363_council19_screens.md, line 129](../../findings/t363_council19_screens.md?plain=1#L129)
[^19]: [findings/t352_pulse_batch.md, line 128](../../findings/t352_pulse_batch.md?plain=1#L128)
[^20]: [findings/t352_pulse_batch.md, line 129](../../findings/t352_pulse_batch.md?plain=1#L129)
[^21]: [findings/t352_pulse_batch.md, lines 128–129](../../findings/t352_pulse_batch.md?plain=1#L128-L129)
[^22]: [scripts/t352_pulse_batch.py, line 828](../../scripts/t352_pulse_batch.py?plain=1#L828)
[^23]: [findings/t379_loose_ends.md, line 9](../../findings/t379_loose_ends.md?plain=1#L9)
[^24]: [records/LAB_RECORD.md, line 490](../../records/LAB_RECORD.md?plain=1#L490), [findings/t379_loose_ends.md, line 18](../../findings/t379_loose_ends.md?plain=1#L18)
[^25]: [scripts/t363_council19_screens.py, lines 287–288](../../scripts/t363_council19_screens.py?plain=1#L287-L288)
[^26]: [scripts/t363_council19_screens.py, line 296](../../scripts/t363_council19_screens.py?plain=1#L296), [findings/t363_council19_screens.md, line 121](../../findings/t363_council19_screens.md?plain=1#L121), [findings/t363_council19_screens.md, line 125](../../findings/t363_council19_screens.md?plain=1#L125), [findings/t363_council19_screens.md, line 126](../../findings/t363_council19_screens.md?plain=1#L126)
[^27]: [findings/t352_pulse_batch.md, line 31](../../findings/t352_pulse_batch.md?plain=1#L31)
[^28]: [findings/t352_pulse_batch.md, line 132](../../findings/t352_pulse_batch.md?plain=1#L132), [findings/t352_pulse_batch.md, line 134](../../findings/t352_pulse_batch.md?plain=1#L134)
[^29]: [findings/t352_pulse_batch.md, lines 120–124](../../findings/t352_pulse_batch.md?plain=1#L120-L124)
[^30]: [findings/t363_council19_screens.md, lines 121–126](../../findings/t363_council19_screens.md?plain=1#L121-L126)
[^31]: [scripts/t363_council19_screens.py, line 288](../../scripts/t363_council19_screens.py?plain=1#L288), [findings/t363_council19_screens.json, line 391](../../findings/t363_council19_screens.json?plain=1#L391), [findings/t363_council19_screens.json, line 399](../../findings/t363_council19_screens.json?plain=1#L399)
[^32]: [report/killers.md, line 27](../killers.md?plain=1#L27)
[^33]: [findings/t363_council19_screens.md, line 121](../../findings/t363_council19_screens.md?plain=1#L121)
[^34]: [records/LAB_RECORD.md, line 1013](../../records/LAB_RECORD.md?plain=1#L1013)
[^35]: [report/killers.md, line 43](../killers.md?plain=1#L43), [report/killers.md, line 386](../killers.md?plain=1#L386), [report/killers.md, line 409](../killers.md?plain=1#L409)
[^36]: [findings/t379_loose_ends.md, line 13](../../findings/t379_loose_ends.md?plain=1#L13)
[^37]: [findings/t379_loose_ends.md, line 3](../../findings/t379_loose_ends.md?plain=1#L3)
[^38]: [report/killers.md, line 39](../killers.md?plain=1#L39), [report/killers.md, line 334](../killers.md?plain=1#L334)
[^39]: [findings/t352_pulse_batch.md, line 136](../../findings/t352_pulse_batch.md?plain=1#L136)
[^40]: [findings/t363_council19_screens.md, line 126](../../findings/t363_council19_screens.md?plain=1#L126), [findings/t363_council19_screens.md, line 129](../../findings/t363_council19_screens.md?plain=1#L129), [findings/t363_council19_screens.json, line 440](../../findings/t363_council19_screens.json?plain=1#L440)
[^41]: [findings/t352_pulse_batch.md, line 43](../../findings/t352_pulse_batch.md?plain=1#L43)
[^42]: [findings/t352_pulse_batch.md, line 120](../../findings/t352_pulse_batch.md?plain=1#L120)
[^43]: [findings/t352_pulse_batch.md, line 42](../../findings/t352_pulse_batch.md?plain=1#L42)
[^44]: [scripts/t352_pulse_batch.py, line 724](../../scripts/t352_pulse_batch.py?plain=1#L724), [findings/t363_council19_screens.md, line 121](../../findings/t363_council19_screens.md?plain=1#L121)
[^45]: [records/LAB_RECORD.md, line 972](../../records/LAB_RECORD.md?plain=1#L972), [records/LAB_RECORD.md, line 973](../../records/LAB_RECORD.md?plain=1#L973), [records/LAB_RECORD.md, line 1013](../../records/LAB_RECORD.md?plain=1#L1013)
