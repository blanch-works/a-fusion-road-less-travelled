# Can aligned fuel raise fusion output and steer where the products go?

> **Fuel** · Spin-polarised deuterium and tritium[^1]\
> **Geometry** · Open mirror, figure-eight return, Hill field reversal and beam on a tritide target containing bound tritium[^2]\
> **Operating point** · Fixed plasma or fixed 3 GW fusion output in the 180 kV tandem comparison[^3]\
> **Last decision** · We parked steady polarised fuel and kept the neutron probe open. We required a helium exit for the plain tandem.[^4] We closed that host when the adverse purge exceeded budget under both ways of charging for stored fuel heat[^5]\
> **Status** · Parked

## In plain words

Aligning the nuclear spins of deuterium and tritium raises the fusion reaction rate and steers more fusion-born helium nuclei (alphas) across the magnetic field.[^6] Our calculations showed that an open mirror could then hold onto more alpha energy as the alphas slowed down and heated the fuel.[^7] We parked steady polarised operation because the fuel supply fell far short, while keeping a directional neutron probe open.[^8]

The catch starts with fuel that leaves without burning. Preparing fresh polarised fuel only replaces what fused; most of the fuel simply takes a lap around the machine and needs its spin alignment restored before going back in. Published deuterium feed rates to a polarised target cell fall far short of what a steady reactor would need. In a machine where the magnetic field reverses, ions can also lose their alignment inside the plasma itself.

One smaller application survives. Rotating the spin alignment of a deuterium beam could shift the neutron count at a fixed detector, offering a way to measure how much alignment survives inside a solid target.

## Design

The spin multiplier G compares the fusion rate of polarised fuel with unpolarised fuel in the same plasma. Fully parallel spins give G of 1.5, which in the ideal comparison matches the same fusion output at 0.816 of the original density.[^1] The birth-angle distribution enters separately: we reweighted individual alpha births by their angle to the local magnetic field, and reversed the tritium spin alignment as a control and recovered our archived unpolarised runs exactly.[^7]

Our fuel-supply calculation tracked the populations of individual nuclear spin states. Because aligned pairs fuse preferentially, the unburned ions returning from the pumps arrive biased against alignment. Separately, our orbit calculation traced reacting pairs backwards in time to record which magnetic-field reversals each ion had crossed.[^9]

## Variant cards

### Parallel D–T fuel · Parked

At fixed plasma conditions, the extra reactions raise both fusion output and neutron load — in our clean mirror comparison, the neutron load rose from 0.78 to 1.16 MW/m².[^3] Holding fusion output fixed instead permits lower density and cuts electron heat loss through the ends. Our calculation scales the pumping rate with density and re-solves the heat balance, while taking the separate end-plug cost from hand estimates. Even so, no saving in the heat budget produces the required stream of aligned nuclei.

### Directed births · Conditional

Aligning the spins cut the calculated fraction of alphas born on the passing side of the leg loss-cone boundary[^10] from 13.4% to 2.58%.[^7] That large drop occurs at birth. As alphas slow down, collisions scatter them between trapped and passing orbits and can nudge either group into the band lost in a curved bend — which is why the open mirror gained more than the figure-eight layout. Reversing tritium alignment lowered retention in both geometries, providing a useful check on the sign of our angular weighting. The calculation assumed nuclei stayed aligned until fusion.

### Magnetic nulls · Hill rescue closed

Starting every spin parallel to the machine axis buys time during the earliest field-reversal crossings, yet G still dropped to 1.006 by 5 µs.[^1] Adding a toroidal guide field helped tritium more than deuterium: because a deuteron’s spin precesses at nearly the same rate as its orbit around the field, slight changes in field direction over one orbit can drive a large tilt. Our static test measures a bounded wobble; predicting permanent depolarisation in a collisional plasma would need an additional model of how successive turns lose coherence.

### Recycling · Tested source rejected

A neutraliser can preserve most of the incoming alignment: at 0.1 T, our model retained 0.997 for deuterium and 0.887 for tritium.[^11] The bottleneck is preparing replacement atoms. Transferring spin from a polarised electron to an unpolarised nucleus behaves differently for the two isotopes, so the attainable deuterium polarisation caps the entire loop even with perfect collection. Our test covered a single transfer including preferential burn of aligned nuclei, with no credit for extra state selection.

### Polarised solids · Conditional

Preparing condensed polarised fuel moves alignment upstream of injection. Our power test simply grants the target plasma alignment, with κ setting how much beam current adds to electron end loss.[^12] The screen sets a 300 MW limit, and the source comparison uses the T-333 supply at polarisation 0.9.[^13] Even with coincident magnetic and electric peaks, the partial-current case misses the allowance by 0.7 MW,[^13] and the specified source comparison gives G of only 1.011.[^14] Any source delivering the assumed alignment must also show spin survival for at least 5 fuel lifetimes.[^13] Ultimately, the adverse helium purge exceeded budget under both heat-accounting conventions.[^15]

### Tensor neutron source · Open

Tensor alignment sets a preferred axis for deuteron spins. Rotating that axis between transverse directions changes the predicted count rate at a fixed detector without altering total neutron yield,[^16] aiming for a modulation of at least 1.5 at 10⁷ neutrons s⁻¹.[^17] A slowing beam samples a range of reaction energies. We compare our calculated tensor response with published forward D–T measurements [Hupin2018, Supplementary Fig. 7].[^18] The ideal modulation remains a testable prediction for a tritide target, with usefulness depending on how the signal behaves as the beam slows.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-327|Does steering retain alpha energy?|Reweighted births with scattering during slowing|Open mirror at 3 T and 30 keV rises from 84.9% to 94.9%.[^7]|Computed|Preliminary, alignment assumed|
|T-328|How much external power is saved?|Fixed output, density-dependent pumping, unpolarised regression|Stressed case at 24 keV drops from 301 to 162 MW.[^3]|Computed|Preliminary, frozen assumptions|
|T-329, T-330|Could alignment rescue the field reversal?|Heat requirement compared with a deposition floor|At 3 T, required deposited fraction was estimated at 0.253 against a floor of 0.305.[^19]|Unchecked hand estimate|Rescue closed|
|T-331|Do spins stay aligned near the null?|Full orbits with local and common starting axes, refined timestep|The score weights the reaction multiplier and directional heating correction over reacting pairs.[^20] Local preparation gives a reaction-weighted heating score of 0.909 at 20 µs against a computed threshold of 1.13425 and a replay target of 1.13426.[^21]|Computed|Full-orbit failure|
|T-332|Could mirror waves resonate with the spins?|Compared spin and wave frequencies|Deuteron spin line at 0.857 of orbital frequency sits inside the proposed wave band.[^22]|Unchecked hand estimate|Parked, wave test unbuilt|
|T-333|What if only fresh fuel is polarised?|Selective burn against random return|G falls to 1.0138 without realignment.[^23]|Computed|Preliminary|
|T-336, T-338|Does a guide field prevent spin loss?|Prescribed toroidal field and static shear controls|At 1.5 T guide field, G reaches 1.37 at 100 µs.[^24] Co-rotating swings cause 170 times the projection loss of counter-rotating swings.[^25]|Computed|Kinematic guide fails, wobble confirmed for static collisionless motion|
|T-355|Can a return loop or directional probe work?|Electron transfer and neutralisation, then normalised neutron angular law|Single-electron transfer gives deuterium polarisation 0.593 against 0.9 required.[^11] Our ideal angular law gives neutron modulation of 4:1.[^17]|Computed|Verified screens, preliminary physics|
|T-363|Can a solid source meet the plain tandem power limit?|Fixed fusion output, ideal G of 1.35[^26]|Coincident peaks require 269 MW at κ = 0 (unchanged on doubling resolution) and 300.7 MW at κ = 0.25 on the original grid.[^27]|Computed|Verified budget check, conditional source|

Separately, the 3.5 T, 3 GW state falls short of the required lifetime on both preliminary extrapolations of the same published LSX measurement [Hoffman1993, p. 35, Fig. 10 and Table III], with verified arithmetic for total and allocated losses in [dossier 13](13_frc_static_and_shell.md) (T-386, T-388).[^28]

## What stopped it

**Killer 10, supply**.[^29] At sampled return realignment fractions h = 0.70 and 0.90, steady operation needs an aligned feed of 4.8–6.0 × 10²¹ nuclei s⁻¹ per species.[^30] The cooled target sat inside the AmPS electron storage ring [Passchier1999, p. 2, §2]. [Passchier1999] reports an input of 4.6 × 10¹⁶ D atoms s⁻¹ from an atomic beam with spins preferentially aligned one way — a gross count ratio of 105,000–130,000.[^30] The companion PRL reports 3 × 10¹⁶ D atoms s⁻¹ in two hyperfine states at the feed tube, a ratio of 160,000–200,000 [Passchier1999PRL, p. 4989].[^30] Neither paper explains the difference or establishes a pure-state supply rate. Even with perfect preparation, achieving G of 1.25 requires realigning 66% of returning fuel, and G of 1.4 requires 88%.[^1]

**Killer 11, spin loss**.[^31] By 5 µs in the Hill field reversal, 99.2% of the reaction weight had crossed a field reversal.[^32] **Killer 3, pitch scattering**[^33] refills the figure-eight loss band: the best aligned reset case at 24 keV retains 83.8%, short of the 85% reopening mark.[^7] The missing angular measurements for the neutron probe carry no numbered killer.

## What would reopen it

Steady polarised operation would need a credible source delivering ≥ 10²¹ nuclei s⁻¹ per species plus realignment of at least two thirds of the exhaust. A single-fill pulse in a smooth magnetic field that stays appreciable everywhere is an alternative;[^1] that pulse question continues in dossier 22.[^34] The open neutron probe proposal requires measured angular response across centre-of-mass energies of 0–120 keV and evidence of retained alignment in the tritide target.[^17]

## Corrections along the way

- Our single-rate escape comparison used the starting rate; the calibrated run was separate, and its polarised result was inferred.[^35]
- A simple dilution model missed the preferential burning of aligned pairs.[^23]
- Assuming local alignment stayed intact overstated heating. Our wave check also flagged weak-field tips outside the proposed midplane band.[^36]
- Our loss review restricted the older shell estimate to advanced fuel,[^37] while the static test identified reversible spin wobble in a static field.[^38]
- The earlier 2/3 bound on single-electron spin transfer proved loose: the maximum attainable deuterium polarisation was 16/27 = 0.593.[^39]
- Initial alignment comparisons remain conditional. We tied the solid-fuel tandem pass to helium exhaust under Killer 5,[^40] and the adverse purge (T-377) was the final test for that host.[^41]

## Trace

The original validation plans for uniform fields, null passage, pitch diffusion and survival (T-001–004) remain parked with no outcome as written.[^42]

T-001–004, T-327–333, T-336, T-338, T-355 and T-363; D47, D51, D53, D54, D58 and the adverse purge miss in T-377 and T-381 (R213).[^43] Spin loss remains open for the original null geometry.[^44] R142, R164, R165 and R203 cover spin wobble, C18-09, C18-25 and C19-18 respectively.[^45]

Drivers under scripts/ include t327_polarised_alphas.py, t328_polarised_budget.py, spin_push.py, t331_hill_spin.py, t333_spin_supply.py, t336_guide_field.py, t338_d_spin_wobble.py, t355_council18_screens.py and t363_council19_screens.py. [Kulsrud1986, Eqs. 7 and 8a],[^19] [Heidbrink2024][^22] and [Hupin2018].[^46] [Passchier1999] and [Passchier1999PRL].[^47]

[^1]: [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223)
[^2]: [records/LAB_RECORD.md, line 439](../../records/LAB_RECORD.md?plain=1#L439), [records/LAB_RECORD.md, line 444](../../records/LAB_RECORD.md?plain=1#L444), [records/LAB_RECORD.md, line 979](../../records/LAB_RECORD.md?plain=1#L979)
[^3]: [records/LAB_RECORD.md, line 440](../../records/LAB_RECORD.md?plain=1#L440)
[^4]: [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^5]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230), [records/LAB_RECORD.md, line 1028](../../records/LAB_RECORD.md?plain=1#L1028)
[^6]: [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 439](../../records/LAB_RECORD.md?plain=1#L439)
[^7]: [records/LAB_RECORD.md, line 439](../../records/LAB_RECORD.md?plain=1#L439)
[^8]: [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226), [report/killers.md, line 41](../killers.md?plain=1#L41), [findings/t333_spin_supply.md, line 12](../../findings/t333_spin_supply.md?plain=1#L12), [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223)
[^9]: [records/LAB_RECORD.md, line 445](../../records/LAB_RECORD.md?plain=1#L445), [records/LAB_RECORD.md, line 444](../../records/LAB_RECORD.md?plain=1#L444)
[^10]: [findings/t327_polarised_alphas.md, line 23](../../findings/t327_polarised_alphas.md?plain=1#L23)
[^11]: [records/LAB_RECORD.md, line 980](../../records/LAB_RECORD.md?plain=1#L980)
[^12]: [findings/t350_plant_ledger.md, line 36](../../findings/t350_plant_ledger.md?plain=1#L36)
[^13]: [findings/t363_council19_screens.md, line 178](../../findings/t363_council19_screens.md?plain=1#L178)
[^14]: [records/LAB_RECORD.md, line 1018](../../records/LAB_RECORD.md?plain=1#L1018)
[^15]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^16]: [findings/t355_council18_screens.md, line 81](../../findings/t355_council18_screens.md?plain=1#L81)
[^17]: [records/LAB_RECORD.md, line 979](../../records/LAB_RECORD.md?plain=1#L979)
[^18]: [notes/publication/references.csv, line 114](../../notes/publication/references.csv?plain=1#L114), [findings/t355_council18_screens.md, line 86](../../findings/t355_council18_screens.md?plain=1#L86)
[^19]: [records/LAB_RECORD.md, line 441](../../records/LAB_RECORD.md?plain=1#L441)
[^20]: [records/LAB_RECORD.md, line 444](../../records/LAB_RECORD.md?plain=1#L444), [findings/t331_hill_spin.md, lines 55–57](../../findings/t331_hill_spin.md?plain=1#L55-L57)
[^21]: [findings/t378_replay_audit.md, line 21](../../findings/t378_replay_audit.md?plain=1#L21), [records/LAB_RECORD.md, line 444](../../records/LAB_RECORD.md?plain=1#L444)
[^22]: [records/LAB_RECORD.md, line 443](../../records/LAB_RECORD.md?plain=1#L443)
[^23]: [findings/t333_spin_supply.md, line 46](../../findings/t333_spin_supply.md?plain=1#L46)
[^24]: [records/LAB_RECORD.md, line 448](../../records/LAB_RECORD.md?plain=1#L448)
[^25]: [records/LAB_RECORD.md, line 957](../../records/LAB_RECORD.md?plain=1#L957)
[^26]: [findings/t363_council19_screens.md, line 171](../../findings/t363_council19_screens.md?plain=1#L171)
[^27]: [findings/t363_council19_screens.md, line 175](../../findings/t363_council19_screens.md?plain=1#L175), [scripts/t363_council19_screens.py, line 461](../../scripts/t363_council19_screens.py?plain=1#L461)
[^28]: [findings/t388_pulse_pinch_dipole.md, lines 65–72](../../findings/t388_pulse_pinch_dipole.md?plain=1#L65-L72)
[^29]: [report/killers.md, line 41](../killers.md?plain=1#L41)
[^30]: [findings/t333_spin_supply.md, line 12](../../findings/t333_spin_supply.md?plain=1#L12)
[^31]: [report/killers.md, line 42](../killers.md?plain=1#L42)
[^32]: [findings/t331_hill_spin.md, line 10](../../findings/t331_hill_spin.md?plain=1#L10)
[^33]: [report/killers.md, line 33](../killers.md?plain=1#L33)
[^34]: [report/audit/evidence_for_release.md, line 301](../audit/evidence_for_release.md?plain=1#L301)
[^35]: [findings/t327_polarised_alphas.md, line 105](../../findings/t327_polarised_alphas.md?plain=1#L105), [findings/t327_polarised_alphas.md, line 102](../../findings/t327_polarised_alphas.md?plain=1#L102)
[^36]: [records/LAB_RECORD.md, line 443](../../records/LAB_RECORD.md?plain=1#L443), [records/LAB_RECORD.md, line 444](../../records/LAB_RECORD.md?plain=1#L444)
[^37]: [records/LAB_RECORD.md, line 442](../../records/LAB_RECORD.md?plain=1#L442)
[^38]: [findings/t338_d_spin_wobble.md, line 21](../../findings/t338_d_spin_wobble.md?plain=1#L21)
[^39]: [findings/t355_council18_screens.md, line 52](../../findings/t355_council18_screens.md?plain=1#L52)
[^40]: [report/killers.md, line 27](../killers.md?plain=1#L27), [records/LAB_RECORD.md, line 1018](../../records/LAB_RECORD.md?plain=1#L1018)
[^41]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^42]: [records/LAB_RECORD.md, line 110](../../records/LAB_RECORD.md?plain=1#L110), [records/LAB_RECORD.md, line 111](../../records/LAB_RECORD.md?plain=1#L111), [records/LAB_RECORD.md, line 112](../../records/LAB_RECORD.md?plain=1#L112), [records/LAB_RECORD.md, line 113](../../records/LAB_RECORD.md?plain=1#L113)
[^43]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [records/LAB_RECORD.md, line 1028](../../records/LAB_RECORD.md?plain=1#L1028)
[^44]: [records/LAB_RECORD.md, line 791](../../records/LAB_RECORD.md?plain=1#L791)
[^45]: [records/LAB_RECORD.md, line 957](../../records/LAB_RECORD.md?plain=1#L957), [records/LAB_RECORD.md, line 979](../../records/LAB_RECORD.md?plain=1#L979), [records/LAB_RECORD.md, line 980](../../records/LAB_RECORD.md?plain=1#L980), [records/LAB_RECORD.md, line 1018](../../records/LAB_RECORD.md?plain=1#L1018)
[^46]: [notes/publication/references.csv, line 114](../../notes/publication/references.csv?plain=1#L114)
[^47]: [notes/publication/references.csv, lines 203–204](../../notes/publication/references.csv?plain=1#L203-L204)
