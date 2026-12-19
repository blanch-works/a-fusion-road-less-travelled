# Can a levitated dipole store its heat and meet the published power balance?

> **Fuel** · Deuterium and tritium [Simpson2026a, p. 1], [Simpson2026b, p. 1]\
> **Geometry** · Plasma surrounding a levitated ring magnet, periodically docked for cooling [Simpson2026a, p. 15, Eq. 21][^1]\
> **Operating point** · The design study projects 667 MW of fusion power for plant A [Simpson2026a, p. 23, Table 9]. We separately considered 3 GW[^2]\
> **Last decision** · We left storage open.[^3] We commissioned the OpenStar comparison[^4]\
> **Status** · Open

## In plain words

In a levitated-dipole concept, plasma wraps around a floating superconducting ring magnet that stores absorbed heat during each operating flight and periodically docks to cool down. Checking our accounting against both editions of the published OpenStar plant study, we reproduced the duty cycle and net electrical output for plants A and B, but our reading of their published power flows yields different required energy confinement times.[^5] The minimum thermal-storage volumes fit inside the gross envelope limits, leaving the installed space and the power accounting open.[^6]

In our separate preliminary scaling of plant A to 3 GW over a 2 h flight, the hot thermal reservoir alone takes up nearly the volume of the entire reference magnet.[^7] A separate, unchecked hand force balance rules out having tritium pressure fall outward while helium pressure rises outward if all species share a steady circular rotation at the equator.[^8]

## Design

OpenStar’s published experiment Junior ran its first helium campaign using mechanical support [Chisholm2025, pp. 2 and 7]. Their preprint [Simpson2026a] and journal article [Simpson2026b] model two proposed power plants, A and B. In each plant, the plasma must retain heat long enough between input and loss, and the floating ring must store its absorbed heat between visits to the cooling dock.

Both published editions place all auxiliary plasma heating in the outer region and assign 15% of the alpha-particle power left after prompt shield losses to the inner region, where radiation balances it [Simpson2026a, p. 23], [Simpson2026b, p. 21].[^9] In Eq. 9, the authors compute confinement time by dividing stored plasma energy by deposited alpha power plus auxiliary heating minus radiation, so the inner-region contribution cancels [Simpson2026a, p. 11, Eqs. 9–11], [Simpson2026b, p. 11, Eqs. 9–11].[^10]

To obtain net electrical power, the authors subtract heater and refrigerator electrical input from converted thermal power and multiply by the duty fraction—flight time divided by flight plus dock time [Simpson2026a, pp. 14–15], [Simpson2026b, pp. 13–14, Eqs. 20–21].[^11]

In our separate mass-sorting check, F denotes the signed radial electromagnetic force on a singly charged positive ion, u the atomic mass unit, Ω the shared angular velocity and r the radius.[^8]

## Variant cards

### Levitated D–T dipole · Open

Because the floating ring receives energy on its plasma-facing surfaces, both how much alpha energy is retained and where losses land matter. Simpson et al. sampled 12,288 test particles per ASCOT5 particle-orbit simulation to estimate prompt alpha losses [Simpson2026a, p. 20], [Simpson2026b, p. 18].[^9] Even a favourable overall retention fraction could still concentrate heat onto a small cryogenic assembly. An independent orbit comparison requires both the collector boundaries and a magnetic field modified by plasma pressure.[^12] The power balance also leaves particle exhaust and magnet-winding lifetime open.

### Extended thermal storage · Open on mass

In our preliminary 3 GW, 2 h scaling of preprint plant A, the hot reservoir occupies 215 m³ and holds 718 t of solid aluminium–copper alloy at a 60% solid fraction,[^13] before counting the liquid phase and container hardware that add further suspended mass. From plant A’s outer radius and area, we estimate 229 m³ for the entire reference magnet torus,[^14] which must also house the superconducting winding, neutron shield and cold store. Sizing the smaller cold reservoir requires extrapolating neutron attenuation beyond the available shield data points.[^15]

### Biased sorting · Opposing gradients ruled out by unchecked hand balance

Consider applying a radial electric bias while all species rotate together at the equator. Because electric and magnetic forces scale with charge while centrifugal force scales with mass, doubly charged helium places a different condition on the radial force F than singly charged tritium. In steady circular flow, helium requires F above −2uΩ²r for its pressure to rise outward,[^8] which prevents tritium pressure from falling outward. This local hand balance applies only to those co-rotating pressure gradients; relative flows between species require a separate analysis, and actual helium removal would still need a radial transport mechanism.

### OpenStar flight and dock cycles · Conditional

Assuming a 5 min dock, the journal’s refrigeration efficiency and removal of the full flight’s cold-side heat during docking, we calculate an average refrigeration draw for plant A of 13.4 MWe during service and 1.33 MWe averaged over the whole cycle.[^16] The refrigeration plant must be sized to supply at least that service average while docked, with any transient peak set by the cooling schedule. Only the cycle average belongs in the net electricity balance; adding the service draw as well would count the same refrigeration work twice.[^17]

## What was tested

The published figures below come from Tables 2, 5, 6, 7 and 9 [Simpson2026a, pp. 14, 16–18 and 23], [Simpson2026b, pp. 13, 15–16 and 21]. Our enlarged 3 GW scaling uses only the preprint, including Table 3 and Eqs. 22–24 on p. 15 and Table 8 on p. 21.

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-343 note|Can tritium pressure fall outwards as helium pressure rises?|Steady common circular flow at the equator, arbitrary shear|F < −3uΩ²r for tritium and F > −2uΩ²r for helium.[^8]|Hand balance|Unchecked, incompatible gradients in this case|
|T-355|How long could A’s stores last at higher power?|Scale A’s printed 45.5 min inversely with fusion power at fixed envelope[^18]|At 3 GW the inverse-power estimate gives 10.1 min.[^19]|Computed scaling|Preliminary|
|T-355|How much storage for 2 h at 3 GW?[^20]|Scale nuclear heating, keep preprint electrical and conductive loads fixed, store 10% of our scaled shield neutron power[^21]|With these assumptions our hot store needs 291 GJ.[^22] At the original shield thickness of 0.475 m our cold store needs 473 MJ.[^23]|Computed sizing|Verified arithmetic, preliminary scaling, mass open|
|T-368 → T-369|Does duty reproduce?|Eq. 21 with each edition’s flight and dock times|Published A/B 90.1 / 90.2%, computed 90.10 / 90.22% in both editions.[^24]|Computed|Verified|
|T-369|Does electricity reproduce?|Eq. 20 with each edition’s thermal power, efficiencies, heating and refrigeration. Printed then calculated MWe|Preprint A 208 versus 208.59, B 74.5 versus 74.18. Journal A 208 versus 208.45, B 74.4 versus 74.04.[^25]|Computed|Verified within 2 MWe[^26]|
|T-369|Does the required confinement time follow?|Eq. 9 using Table 6 stored energy and our reading of Table 9 flows, with inner heat cancelled|A, 543 MJ over 136 MW gives 3.99 s against printed 3.5 s.[^27] B, 263 MJ over 46.5 MW gives 5.66 s against printed 5.9 s.[^28]|Computed both editions|Verified difference under this reading, interpretation open|
|T-369|Can a shared convention explain both?|Vary alpha regions, radiation and heater accounting[^29]|Of 64 lab choices, none fits both within 2%.[^30]|Computed enumeration|Verified within tested set|
|T-369|What must the dock handle?|Remove all heat accumulated during flight over the dock interval[^31]|For the journal cold loads we obtain average removal rates of 167 / 111 kW for A/B during a 5 min dock.[^32]|Computed sensitivity|Preliminary|

### What the published point requires

At the published operating point, under our accounting, both journal designs meet the necessary gross storage check (T-388). We sized the phase-change stores for the per-flight heat loads in Table 9, assuming a 60% solid fraction and fully usable latent heat [Simpson2026b, Tables 2–3, 5–7 and 9].[^33] The cold store uses neon slush and the hot store uses an aluminium–copper alloy.[^34]

|Requirement|What the point allows|Ratio|Class|
|---|---|---|---|
|A · ≥ 3.50234 m³ neon slush and 15.64128 m³ aluminium–copper[^35]|45.5 min at 18.4 kW cold and 7.76 MW net shield load[^36]|2.16% of core mass in solids, 8.37% of envelope volume[^37]|meets|
|B · ≥ 2.31425 m³ neon slush and 5.41185 m³ aluminium–copper[^35]|46.1 min at 12.0 kW cold and 2.65 MW net shield load[^36]|1.35% of core mass in solids, 6.21% of envelope volume[^37]|meets|

These volume shares use circular torus envelopes; any reduction in the usable fraction of latent heat increases the required storage volumes inversely.[^37] Installed capacities remain open.[^38]

If we hold those storage volumes fixed and apply the shield heat equation literally [Simpson2026b, Eq. 24], the hot loads become 10.6502 MW for A and 3.7836 MW for B, shortening flight times to 33.2 and 32.3 min and reducing duty to 86.9% and 86.6% respectively.[^39] The arithmetic is verified. Applying the shield equation at those fixed storage volumes remains preliminary. Reusing the Table 9 loads recovers the published flight times by construction.[^38]

## What stopped it

In a separate preliminary fixed-profile comparison, dipole A required a confinement time of 3.43 s at gain 10 (T-250).[^40]

**Confinement accounting · author query pending.** Using Table 6 stored energy and Table 9 power flows, our Eq. 9 confinement times differ from the printed figures by +14.1% for A and −4.1% for B.[^41] Substituting electrical heater input in our calculation gives 3.501 and 4.934 s,[^42] and omitting inner radiation gives 3.48 and 4.91 s[^43]—each adjustment closely matches A alone. At the tabulated losses, the printed confinement times would correspond to stored energies of 476 and 274 MJ.[^44] Varying the deposition split is a separate sensitivity check of ours.[^45]

In our fixed-profile journal case, imposing plant A’s printed 3.5 s confinement time adds 19.1 MW of plasma heating and yields 184–191 MWe with a 5 min dock, as recovery of that extra heat ranges from zero to full.[^46] The upper end credits conducted heat reaching the first wall as in Table 9.[^47]

**Storage and sorting.** In our 3 GW scaling, holding the radiated fraction and tile area fixed raises the estimated temperature of tiles facing plasma radiation to 2,840 K, compared with the 2,500 K design limit [Simpson2026a, p. 22].[^48] In the co-rotating sorting balance, the radial force requirements for tritium and helium do not overlap at any velocity shear.[^8] Neither these local limits nor the accounting question carries a dedicated numbered killer.

## What would reopen it

Clarifying the confinement-time difference requires confirming which region’s stored energy and which heating convention entered the authors’ optimiser and final power table; an independent check against the journal table images is also pending. For our larger 3 GW ring, a mass and area budget is needed to show that the magnet can levitate with both thermal stores installed.[^49] A full-orbit comparison needs the pressure-modified magnetic field and both absorbing surfaces.[^12] Exploring relative species flows or a different temperature profile requires a separate force balance and an explicit helium-removal mechanism.[^8]

## Corrections along the way

Because automated PDF extraction displaced entries in the journal layout, we read the raw table pages directly for the comparison.[^50]

- Our power calculation replaced earlier hand estimates built on rounded preprint entries. The journal edition updates cold-side loads and plant B’s net output while leaving the confinement inputs and printed flight times unchanged [Simpson2026a, pp. 17–18 and 23], [Simpson2026b, pp. 16 and 21].[^51]

- Our inverse-power flight-time estimate and our preprint reservoir sizing are separate calculations; the sizing keeps electrical and conductive heating fixed.[^52]

## Trace

T-343 is an unchecked triage note.[^8] T-355, cluster C18-03, and R172 sit under D53.[^53] T-368 and T-369 follow D55. Drivers are scripts/t355_council18_screens.py[^54] and scripts/t369_industry_power_checks.py.[^55] Sources are [Simpson2026a], [Simpson2026b] and Chisholm2025. The advanced-fuel dipole belongs in dossier [31](31_d3he_selective_plug.md). T-388 uses scripts/t388_pulse_pinch_dipole.py.[^56]

[^1]: [findings/t369_industry_power_checks.md, line 63](../../findings/t369_industry_power_checks.md?plain=1#L63)
[^2]: [findings/t355_council18_screens.md, line 175](../../findings/t355_council18_screens.md?plain=1#L175)
[^3]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^4]: [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227)
[^5]: [findings/t369_industry_power_checks.md, line 69](../../findings/t369_industry_power_checks.md?plain=1#L69), [findings/t369_industry_power_checks.md, line 70](../../findings/t369_industry_power_checks.md?plain=1#L70), [findings/t369_industry_power_checks.md, line 71](../../findings/t369_industry_power_checks.md?plain=1#L71), [findings/t369_industry_power_checks.md, line 74](../../findings/t369_industry_power_checks.md?plain=1#L74), [findings/t369_industry_power_checks.md, line 75](../../findings/t369_industry_power_checks.md?plain=1#L75)
[^6]: [findings/t369_industry_power_checks.md, line 69](../../findings/t369_industry_power_checks.md?plain=1#L69), [findings/t369_industry_power_checks.md, line 74](../../findings/t369_industry_power_checks.md?plain=1#L74), [findings/t369_industry_power_checks.md, line 75](../../findings/t369_industry_power_checks.md?plain=1#L75), [findings/t388_pulse_pinch_dipole.md, lines 125–127](../../findings/t388_pulse_pinch_dipole.md?plain=1#L125-L127)
[^7]: [findings/t355_council18_screens.json, line 14](../../findings/t355_council18_screens.json?plain=1#L14)
[^8]: [report/audit/evidence_for_release.md, line 20](../audit/evidence_for_release.md?plain=1#L20)
[^9]: [report/audit/evidence_for_release.md, line 25](../audit/evidence_for_release.md?plain=1#L25)
[^10]: [findings/t369_industry_power_checks.md, line 61](../../findings/t369_industry_power_checks.md?plain=1#L61)
[^11]: [findings/t369_industry_power_checks.md, line 62](../../findings/t369_industry_power_checks.md?plain=1#L62), [findings/t369_industry_power_checks.md, line 63](../../findings/t369_industry_power_checks.md?plain=1#L63)
[^12]: [report/audit/evidence_for_release.md, line 21](../audit/evidence_for_release.md?plain=1#L21)
[^13]: [findings/t355_council18_screens.json, line 14](../../findings/t355_council18_screens.json?plain=1#L14), [findings/t355_council18_screens.md, line 180](../../findings/t355_council18_screens.md?plain=1#L180), [scripts/t355_council18_screens.py, line 603](../../scripts/t355_council18_screens.py?plain=1#L603)
[^14]: [findings/t355_council18_screens.md, line 182](../../findings/t355_council18_screens.md?plain=1#L182)
[^15]: [findings/t355_council18_screens.md, line 181](../../findings/t355_council18_screens.md?plain=1#L181), [findings/t355_council18_screens.md, line 184](../../findings/t355_council18_screens.md?plain=1#L184)
[^16]: [findings/t369_industry_power_checks.md, line 147](../../findings/t369_industry_power_checks.md?plain=1#L147), [scripts/t369_industry_power_checks.py, line 271](../../scripts/t369_industry_power_checks.py?plain=1#L271)
[^17]: [findings/t369_industry_power_checks.md, line 145](../../findings/t369_industry_power_checks.md?plain=1#L145)
[^18]: [scripts/t355_council18_screens.py, line 579](../../scripts/t355_council18_screens.py?plain=1#L579), [scripts/t355_council18_screens.py, line 616](../../scripts/t355_council18_screens.py?plain=1#L616)
[^19]: [findings/t355_council18_screens.md, line 175](../../findings/t355_council18_screens.md?plain=1#L175), [findings/t355_council18_screens.md, line 176](../../findings/t355_council18_screens.md?plain=1#L176)
[^20]: [findings/t355_council18_screens.md, line 179](../../findings/t355_council18_screens.md?plain=1#L179)
[^21]: [scripts/t355_council18_screens.py, line 581](../../scripts/t355_council18_screens.py?plain=1#L581), [scripts/t355_council18_screens.py, line 586](../../scripts/t355_council18_screens.py?plain=1#L586), [scripts/t355_council18_screens.py, line 587](../../scripts/t355_council18_screens.py?plain=1#L587), [findings/t369_industry_power_checks.md, line 140](../../findings/t369_industry_power_checks.md?plain=1#L140), [findings/t369_industry_power_checks.md, line 52](../../findings/t369_industry_power_checks.md?plain=1#L52)
[^22]: [findings/t355_council18_screens.md, line 180](../../findings/t355_council18_screens.md?plain=1#L180)
[^23]: [findings/t355_council18_screens.md, line 181](../../findings/t355_council18_screens.md?plain=1#L181)
[^24]: [findings/t369_industry_power_checks.md, line 69](../../findings/t369_industry_power_checks.md?plain=1#L69)
[^25]: [findings/t369_industry_power_checks.md, line 70](../../findings/t369_industry_power_checks.md?plain=1#L70), [findings/t369_industry_power_checks.md, line 71](../../findings/t369_industry_power_checks.md?plain=1#L71)
[^26]: [findings/t369_industry_power_checks.md, line 71](../../findings/t369_industry_power_checks.md?plain=1#L71)
[^27]: [findings/t369_industry_power_checks.md, line 74](../../findings/t369_industry_power_checks.md?plain=1#L74)
[^28]: [findings/t369_industry_power_checks.md, line 75](../../findings/t369_industry_power_checks.md?plain=1#L75)
[^29]: [findings/t369_industry_power_checks.md, line 102](../../findings/t369_industry_power_checks.md?plain=1#L102), [findings/t369_industry_power_checks.md, line 104](../../findings/t369_industry_power_checks.md?plain=1#L104), [findings/t369_industry_power_checks.md, line 106](../../findings/t369_industry_power_checks.md?plain=1#L106)
[^30]: [findings/t369_industry_power_checks.md, line 108](../../findings/t369_industry_power_checks.md?plain=1#L108)
[^31]: [findings/t369_industry_power_checks.md, line 252](../../findings/t369_industry_power_checks.md?plain=1#L252)
[^32]: [findings/t369_industry_power_checks.md, line 147](../../findings/t369_industry_power_checks.md?plain=1#L147)
[^33]: [findings/t388_pulse_pinch_dipole.md, lines 112–122](../../findings/t388_pulse_pinch_dipole.md?plain=1#L112-L122), [findings/t388_pulse_pinch_dipole.md, line 106](../../findings/t388_pulse_pinch_dipole.md?plain=1#L106), [findings/t388_pulse_pinch_dipole.md, line 156](../../findings/t388_pulse_pinch_dipole.md?plain=1#L156)
[^34]: [findings/t388_pulse_pinch_dipole.md, line 106](../../findings/t388_pulse_pinch_dipole.md?plain=1#L106), [findings/t388_pulse_pinch_dipole.md, line 110](../../findings/t388_pulse_pinch_dipole.md?plain=1#L110)
[^35]: [findings/t388_pulse_pinch_dipole.md, line 106](../../findings/t388_pulse_pinch_dipole.md?plain=1#L106), [findings/t388_pulse_pinch_dipole.md, line 156](../../findings/t388_pulse_pinch_dipole.md?plain=1#L156)
[^36]: [findings/t388_pulse_pinch_dipole.md, lines 106–110](../../findings/t388_pulse_pinch_dipole.md?plain=1#L106-L110)
[^37]: [findings/t388_pulse_pinch_dipole.md, lines 125–127](../../findings/t388_pulse_pinch_dipole.md?plain=1#L125-L127)
[^38]: [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3), [findings/t388_pulse_pinch_dipole.md, lines 112–114](../../findings/t388_pulse_pinch_dipole.md?plain=1#L112-L114)
[^39]: [findings/t388_pulse_pinch_dipole.md, line 114](../../findings/t388_pulse_pinch_dipole.md?plain=1#L114)
[^40]: [records/LAB_RECORD.md, line 363](../../records/LAB_RECORD.md?plain=1#L363)
[^41]: [findings/t369_industry_power_checks.md, line 74](../../findings/t369_industry_power_checks.md?plain=1#L74), [findings/t369_industry_power_checks.md, line 75](../../findings/t369_industry_power_checks.md?plain=1#L75)
[^42]: [findings/t369_industry_power_checks.md, line 114](../../findings/t369_industry_power_checks.md?plain=1#L114)
[^43]: [findings/t369_industry_power_checks.md, line 113](../../findings/t369_industry_power_checks.md?plain=1#L113)
[^44]: [findings/t369_industry_power_checks.md, line 98](../../findings/t369_industry_power_checks.md?plain=1#L98)
[^45]: [findings/t369_industry_power_checks.md, line 149](../../findings/t369_industry_power_checks.md?plain=1#L149), [scripts/t369_industry_power_checks.py, line 200](../../scripts/t369_industry_power_checks.py?plain=1#L200)
[^46]: [findings/t369_industry_power_checks.md, line 123](../../findings/t369_industry_power_checks.md?plain=1#L123), [findings/t369_industry_power_checks.md, line 136](../../findings/t369_industry_power_checks.md?plain=1#L136)
[^47]: [findings/t369_industry_power_checks.md, line 126](../../findings/t369_industry_power_checks.md?plain=1#L126)
[^48]: [findings/t355_council18_screens.json, line 14](../../findings/t355_council18_screens.json?plain=1#L14), [scripts/t355_council18_screens.py, line 614](../../scripts/t355_council18_screens.py?plain=1#L614)
[^49]: [findings/t355_council18_screens.md, line 186](../../findings/t355_council18_screens.md?plain=1#L186)
[^50]: [findings/t369_industry_power_checks.md, line 79](../../findings/t369_industry_power_checks.md?plain=1#L79)
[^51]: [records/LAB_RECORD.md, line 480](../../records/LAB_RECORD.md?plain=1#L480), [findings/t369_industry_power_checks.md, line 7](../../findings/t369_industry_power_checks.md?plain=1#L7), [findings/t369_industry_power_checks.md, line 94](../../findings/t369_industry_power_checks.md?plain=1#L94)
[^52]: [scripts/t355_council18_screens.py, line 586](../../scripts/t355_council18_screens.py?plain=1#L586), [scripts/t355_council18_screens.py, line 616](../../scripts/t355_council18_screens.py?plain=1#L616)
[^53]: [findings/t355_council18_screens.md, line 40](../../findings/t355_council18_screens.md?plain=1#L40), [records/LAB_RECORD.md, line 987](../../records/LAB_RECORD.md?plain=1#L987)
[^54]: [findings/t355_council18_screens.md, line 21](../../findings/t355_council18_screens.md?plain=1#L21)
[^55]: [findings/t369_industry_power_checks.md, line 3](../../findings/t369_industry_power_checks.md?plain=1#L3)
[^56]: [findings/t388_pulse_pinch_dipole.md, line 3](../../findings/t388_pulse_pinch_dipole.md?plain=1#L3)
