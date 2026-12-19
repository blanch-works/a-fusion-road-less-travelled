# Can a narrow Tormac cusp keep the cost of replacing hot plasma down?

> **Fuel** · Equal parts deuterium and tritium[^1]\
> **Geometry** · Closed toroidal core with an open bicusp boundary (two magnetic cusps), represented by an area model[^2]\
> **Operating point** · 3 T, 12 keV, plasma gain Q = 10, 70% alpha deposition, 20% reserve[^3]\
> **Last decision** · We required (D41) a price for net replenishment. The later shaker review retained the same limit for unchanged hot feed.[^4]\
> **Status** · Parked

## In plain words

Tormac stands for toroidal magnetic cusp [Pincosy1983, PDF p. 3, abstract]. The proposed design wraps a closed toroidal core in a thin skin of open magnetic field lines. We calculated how much heat escaping plasma could carry away through that skin. In our preliminary estimate, even slow replenishment cost twice the heat allowance if every incident ion–electron pair escaped with its share of core heat.[^5] The design stays parked until there is evidence of energy returning to the core.[^4]

In the concept, most of the fuel circulates on closed magnetic surfaces while only a thin outer skin touches field lines that lead out of the machine. A published gun experiment with cold plasma suggested that the exhaust could come from a very narrow region. If the magnetic field also reflected most particles in that skin, the core might lose heat slowly enough to sustain fusion.

The catch is that a narrow stream can still carry a great deal of power. The skin can look almost empty because the core keeps replacing escaping particles. Even our slow-replacement estimate overspent the heat allowance once each departing ion and electron took their share of the hot plasma’s thermal energy.

A proposed “shaker” would use radio-frequency power to heat the boundary. Whether that helps depends on how much energy actually returns to the core and how much the drive itself costs. The published cold experiment leaves both quantities open.

## Design

To model the area exposed to the cusps, we bent a reference cylinder into a torus of equal volume and side area. The inner and outer surface patches account for 30% and 70% of that area.[^2] Our calculation integrates the stored heat across each patch, accounting for how area changes with depth. It assigns the entire remaining side heat allowance to the skin and credits no fusion inside the skin itself.[^1]

With the poloidal field (the magnetic field component looping around the minor cross-section) also set to 3 T, a thermal ion gyroradius (orbit radius) spans 8.34 mm, and a skin at core pressure holds 1.67% of the core energy.[^6] Dividing stored energy by the available power allowance sets the minimum time that energy must stay. A local collision time provides a comparison if particles are magnetically trapped and the directions that lead to escape are sparsely occupied.[^7]

## Variant cards

### Cusp skin · Conditional

A lower-density skin holds less heat to lose and has a longer collision time. At half pressure, our collision-time estimate uses 51% of the heat allowance; halving both poloidal fields and widening the skin to 1.5 radii pushes that up to 153%.[^8] That sensitivity makes the skin-width convention important, because the same exhaust can imply different widths depending on the assumed ion temperature. The published gun experiment inferred a width from combined exhaust and an assumed ion temperature of 10 eV.[^9] Measuring how much hot material actually sits on each side would remove a major uncertainty in the required residence time.

### Shaker · Parked

A boundary drive only helps if it improves the energy balance across the core boundary. Simply heating newly supplied particles leaves the core still paying for the hot material it already lost. An unchecked hand estimate for a skin two radii thick at half pressure gives a required residence time of about 6.31 ms against a collision time of 6.20 ms.[^10] A periodic slab (a flat model without cusp exits) cannot determine what fraction of the incident energy comes back through a cusp,[^10] and the historical drive prescription remains unchecked.[^11] A colder recycling skin remains open.

### Hot feed · Parked

Erosion is the speed at which core plasma feeds the open skin; our assumed slow speed is 2.69 m/s. If every incident ion–electron pair is lost and there is no independent heat drain, the spending ceiling is 1.49 kT per net pair (the slow-feed limit in thermal energy units).[^5] At 12 keV, that is the same 17.8 keV ceiling per pair.[^5] Counting every outward crossing as permanent loss could overstate the bill if particles return carrying energy. Conversely, measuring only the net particle current could miss a large electron heat flow. Settling which branch applies — and what it costs — requires measuring both the returning energy and the outward current.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-267|Can plasma stream straight out?|Varied skin width, pressure and poloidal field, with independent volume checks.|Even the cheapest ballistic case costs 1,508 times the allowance.[^12]|Computed|Preliminary failure|
|T-267|Could trapping help?|Compared required residence time with the local ion collision time at fixed temperature for a skin one poloidal thermal ion gyroradius thick.|Full pressure needs 6.29 ms against 3.10 ms; half pressure needs 3.14 ms against 6.20 ms.[^13]|Computed sensitivity|Preliminary, trapping assumed|
|T-268|What can each replacement cost?|Applied slow and fast erosion rates to the same area, counting every incident pair as lost with no independent heat drain.[^14]|681 MW and 20.4 GW against a 337 MW allowance.[^5]|Computed proxy|Preliminary ceilings only|
|T-270|Can the cold gun fix a hot width or decay time?|Proposed comparison of density measurements along a chord (a straight line of sight through the plasma) and whole-volume inventory.|Parked before execution.[^15]|Plan only|Hypothesis|
|T-343 note|What would a shaker have to return?|Held incident pair flux fixed and granted free heating.|Required energy return ≥50.5% for slow feed or ≥98.35% for fast feed.[^10]|Unchecked hand estimate|Conditional|

## What stopped it

**Local blocker, open-skin heat drain.** This mechanism has no separate killer number. At the reference pressure, a particle transit takes 1.04 µs.[^16] Even if the rest of the skin were perfectly insulated, at most 0.0166% of its stored energy could escape per transit.[^12] That figure describes energy already sitting in the skin; it says nothing about what fraction of newly born ions point towards an exit.

**Local blocker, replenishment.** Our hot-inventory proxy overspends the heat allowance by factors of 2.02 and 60.6 for slow and fast erosion.[^5] The slow model assumes cool electrons, whereas the fast model requires field reversal, singular ion loss and a resistivity prescription.[^17] We could establish neither branch for the proposed hot skin. Any independent heat leak would tighten the budget per escaping pair even further.

## What would reopen it

Reopening the concept requires measuring the hot skin inventory alongside the escaping ion and electron power on both surfaces, so as to separate net replacement from the core, returning particles and heat carried without a net particle flow.[^18] If every incident pair escapes and there is no independent heat drain, the spending ceilings are 17.8 keV per net pair for slow feed and 0.59 keV per net pair for fast feed.[^5] Any shaker proposal must also count the radio-frequency drive power once and specify how incident flux translates into net loss.[^10]

## Corrections along the way

- A rounded coefficient and the mass convention spoiled our initial collision check (T-267). Re-running the rate with proton masses agreed within 0.09%.[^19]
- The cold-gun valve-setting comparison comes from the earlier report text, LBL-10453,[^20] where the temperature drop reflected a different operating condition (the valve at 8 instead of 7 psia).[^20] The revised report derives the 5 µs energy time from density and temperature decay [Pincosy1983, p. 27].[^21]
- Replacing the skin inventory once per collision time simply restates the residence assumption. Our erosion calculation instead supplies conditional spending limits.[^22]

## Trace

H-62 remains open.[^23] Decisions and tests are D39, D41, T-217, T-267–270 and the T-343 shaker note. Our separate tandem scan (T-269) was preliminary and inconclusive: only the 125 V point lay wholly in 2 ≤ x ≤ 4, where three were required.[^24] Drivers include scripts/t267_skin.py, scripts/t267_cross.py, scripts/t268_replenishment.py and scripts/t269_scan.py.

[Pincosy1983, pp. 25–26] infers the exhaust footprint assuming 10 eV ions.[^9] [Hammer1979, pp. 106–108][^25] relates erosion to electron heat balance. [Emmert1992, Fig. 2.12] reproduces the mirror scan.[^26]

[^1]: [findings/t267_skin.md, line 13](../../findings/t267_skin.md?plain=1#L13)
[^2]: [findings/t267_skin.md, line 15](../../findings/t267_skin.md?plain=1#L15)
[^3]: [findings/t267_skin.md, line 13](../../findings/t267_skin.md?plain=1#L13), [findings/t267_skin.md, line 21](../../findings/t267_skin.md?plain=1#L21)
[^4]: [records/LAB_RECORD.md, line 1213](../../records/LAB_RECORD.md?plain=1#L1213), [notes/t343_obscure_variants_triage.md, line 17](../../notes/t343_obscure_variants_triage.md?plain=1#L17)
[^5]: [records/LAB_RECORD.md, line 381](../../records/LAB_RECORD.md?plain=1#L381)
[^6]: [findings/t267_skin.md, line 21](../../findings/t267_skin.md?plain=1#L21)
[^7]: [findings/t267_skin.md, line 36](../../findings/t267_skin.md?plain=1#L36)
[^8]: [findings/t267_skin.md, line 32](../../findings/t267_skin.md?plain=1#L32)
[^9]: [findings/t267_skin.md, line 7](../../findings/t267_skin.md?plain=1#L7)
[^10]: [notes/t343_obscure_variants_triage.md, line 17](../../notes/t343_obscure_variants_triage.md?plain=1#L17)
[^11]: [notes/t343_obscure_variants_triage.md, line 123](../../notes/t343_obscure_variants_triage.md?plain=1#L123)
[^12]: [findings/t267_skin.md, line 34](../../findings/t267_skin.md?plain=1#L34)
[^13]: [records/LAB_RECORD.md, line 380](../../records/LAB_RECORD.md?plain=1#L380)
[^14]: [findings/t268_replenishment.json, line 7](../../findings/t268_replenishment.json?plain=1#L7), [findings/t268_replenishment.json, line 8](../../findings/t268_replenishment.json?plain=1#L8), [findings/t268_replenishment.json, line 24](../../findings/t268_replenishment.json?plain=1#L24), [findings/t268_replenishment.json, line 25](../../findings/t268_replenishment.json?plain=1#L25)
[^15]: [records/LAB_RECORD.md, line 383](../../records/LAB_RECORD.md?plain=1#L383)
[^16]: [findings/t267_skin.md, line 3](../../findings/t267_skin.md?plain=1#L3)
[^17]: [findings/t268_replenishment.json, line 4](../../findings/t268_replenishment.json?plain=1#L4), [findings/t268_replenishment.json, line 21](../../findings/t268_replenishment.json?plain=1#L21)
[^18]: [findings/c17_evidence.md, line 23](../../findings/c17_evidence.md?plain=1#L23)
[^19]: [findings/t267_skin.md, line 42](../../findings/t267_skin.md?plain=1#L42)
[^20]: [findings/c17_evidence.md, line 19](../../findings/c17_evidence.md?plain=1#L19)
[^21]: [findings/c17_evidence.md, line 21](../../findings/c17_evidence.md?plain=1#L21)
[^22]: [findings/c17_evidence.md, line 23](../../findings/c17_evidence.md?plain=1#L23), [records/LAB_RECORD.md, line 381](../../records/LAB_RECORD.md?plain=1#L381)
[^23]: [records/LAB_RECORD.md, line 1082](../../records/LAB_RECORD.md?plain=1#L1082)
[^24]: [records/LAB_RECORD.md, line 382](../../records/LAB_RECORD.md?plain=1#L382)
[^25]: [findings/t267_skin.md, line 38](../../findings/t267_skin.md?plain=1#L38)
[^26]: [findings/t269_scan.json, line 14](../../findings/t269_scan.json?plain=1#L14)
