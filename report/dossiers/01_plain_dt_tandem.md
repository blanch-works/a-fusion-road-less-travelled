# Can a plain tandem mirror hold its fuel and let the helium out?

> **Fuel** · Deuterium and tritium (D–T)[^1]\
> **Geometry** · Straight central cell with a dense plasma plug at each end[^2]\
> **Operating point** · 3 GW fusion, 300 m, ions at 30 keV, fuel density 5 × 10¹⁹ m⁻³[^1]\
> **Last decision** · We closed the plain tandem on thermal helium accumulation after the purge test (T-377, D58)[^3]\
> **Status** · Closed

## In plain words

We closed the plain tandem mirror because the extra electron heating needed to clear helium ash pushed total input over the electricity export budget in the adverse case (D58).[^4] The machine holds hot D–T fuel in a 300 m straight tube between strong magnetic fields and electric hills built up by particle beams at both ends.[^1] Because each helium nucleus carries twice the electric charge of a fuel ion, those electric hills trap cooled helium until it crowds out the fuel. The trap works rather too well on the exhaust.

Ions travelling nearly straight down the tube can slip out of the magnetic field, so simply lowering the electric hills all the time lets too much fuel escape.

To work around that, we tried opening both ends briefly in pulses to flush out the ash. The flush did clear the helium, and if both plugs could be restored instantly the plant stayed within its electricity export budget. Our test required the plugs to refill gradually. That gradual refill passed our first grid check even with reduced alpha heating (heat from fusion-born helium) and current from plug discharge, but refining the velocity grid shifted the power bill by more than the remaining margin. Before running the deciding grid, we tightened the pass rule. Opening the ends let fuel out alongside the helium, and electrons followed to keep charge balanced; the electron heater then had to cover both the extra exhaust and a drop in beam heating. With a gradual refill, the adverse case missed the budget whether stored fuel heat carried across the cycle without loss or the heaters paid each deficit as it arose.[^5]

## Design

The machine's pinch point is the throat, where the magnetic field reaches its maximum. We measure the height of the electric hill by the barrier ratio x, which is a fuel ion's electric climb divided by the ion temperature expressed as energy. Our target gain (fusion power divided by external plasma input) was 10, leaving a 300 MW input budget.[^2]

In the **plain** design, the magnetic field at the throat is 20 times the central field.[^6] The neutral beams that build the end plugs create electron–ion pairs, and we use κ to count how many additional net electron–ion pairs leave through the ends per incoming beam atom. Three variants span where the electric peak sits and how much extra axial current the beams add:
- **Case P (coincident peaks):** puts the electric peak right at the magnetic throat, with κ = 0.[^7]
- **Case S (separated peaks, half extra current):** puts the electric peak farther out past the throat, with κ = 0.5.[^8]
- **Case F (separated peaks, full extra current):** puts the electric peak farther out, with κ = 1.[^9]

Ions and electrons each have their own heat account, so spare heat in the ions earns no credit against a shortfall in the electrons.[^10]

## Variant cards

### Coincident peaks · Closed

Putting the electric peak at the throat means an escaping ion hits the strongest magnetic field at the very top of the electric hill. In our model, Case P places the peak there while sizing the beam inventory in a weaker field; whether those two choices fit together, and what electron escape law applies, remain unchecked.[^11] With central current alone, the calculation credits electrons with all beam drag heating. Removing that credit pushes the minimum input power from 396 to 556 MW.[^12] Even with full credit, the same hill traps cooled helium so tightly that either the barrier must drop or a selective exhaust must take over.

### Separated peaks · Closed

Once an ion passes the throat and the magnetic field weakens, it regains motion along the tube, allowing more ions to climb over a downstream electric peak. In the plain design, the field at that separated peak was 3.07 times the central field.[^13] Turning up the voltage reins in fuel loss, but it also deepens the trap for cooled helium. Charging half the beam-created pairs to the ends gave a minimum power of 762 MW before any ash removal.[^14] That figure covers keeping both ion and electron temperatures up, and any commercial product still depended on an exhaust.

### Shallow reflector · Open requirement, ejector parked

We also looked at using a shallow electric hill to let more helium out while a travelling wave field turned escaping fuel back. On separated peaks at x = 2, with electrons at 45 keV and κ = 0, granting 78 s of fuel retention brought the input down to 122 MW before reducing alpha heating, whereas natural retention at that operating point cost 2,130 MW.[^15] Achieving that by simple reversal required a 0.997 return probability per deuteron crossing on mesh 1 (the middle of three velocity grids, numbered 0 to 2).[^16] Because ions bounce back and forth many times, even a tiny leak per crossing adds up fast. Grid refinement left the exact return requirement unresolved, and no wave calculation showed how to achieve it.[^17] We parked the ejector (D54).[^18]

### Beam electron accounting · Conditional limits

Two bounding assumptions bracket how beam-created electrons leave the machine. The central-current branch assumes the beam adds no extra electron–ion pairs to the end losses,[^19] though how to achieve that saving remains open. At the other extreme, every newly created pair exits through the ends. Between the two, the calculation assigns a fraction of the beam current to the ends and re-optimises the electron temperature and barrier height. On coincident peaks, before ash removal, the half-current case required 531 MW and the full-current case required 722 MW.[^20] Every case credits beam drag, and even the favourable branch still needed a way to dump surplus ion heat.

## What was tested

Earlier in the programme, separating the magnetic and electric peaks overturned the pumped design's 113 kV result (T-277, T-279), as [dossier 02](02_sloshing_pumped_tandem.md) explains.[^21] The table below summarises the main tests on the plain tandem.

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-285|Can plain plugs sustain both temperatures?|Separate heat accounts|Input about 0.49–0.57 GW with central current alone and about 0.81 GW with full extra axial current.[^2]|Hand estimate|Unchecked, gain missed|
|T-350|Can a product pay?|Plain plugs, vary temperature, barrier and beam current|Four product targets met assuming free ash removal.[^22]|Computed|Verified arithmetic, preliminary products conditional under D54[^18]|
|T-362|Can cooled helium leave?|Axial scattering on ions, grid refinement|On P the axial-only mean exit took 85 s.[^23]|Computed|Verified model, preliminary physics|
|T-364|Can waves eject fast helium?|Sampled spectrum, shallow separated case, ideal escape above 150 keV|Bound 0.978 over all valid lines before the power-share cuts[^24] against 0.88.[^25]|Computed|Verified controls, preliminary bound, ejector parked|
|T-376|Is separated x = 2 excluded?|Independent cut boundary, sphere control|Ash 0.0523[^26] against 0.05.[^27]|Computed|Model check passed, point excluded|
|T-377|Can P clear ash within budget?|Periodic opening, closed control, finite refill|Adverse ramp missed by 1.1 MW with stored heat carried over and 36.1 MW with instantaneous metering.[^28]|Computed|Model failed combined test|

### What the published point requires

We checked the revised published tandem design [Frank2026, p. 3, Table 1] on velocity grids cut cleanly at the escape boundary (T-375, T-388). For the corrected 633 MW point we get gain 7.03 against 7.0, and voltage step 69.1 against 70 kV.[^29] To keep the comparison generous to the published point, we assumed zero radial loss, full gas penetration into the fuel column, an average ion mass of 2.5 u, and no burn debit — meaning the feed allowance does not have to replace fuel burned by fusion.[^30] These results are preliminary.[^31] Where plasma pressure weakens the magnetic field, we scale the central and plug fields by √(1−β), using β (plasma pressure divided by magnetic pressure) of 0.70 in the centre and 0.60 in the plugs.[^32] A "favourable rounding corner" combines favourable allowed extremes of the published inputs, including a fuel feed of 11.5 mg/s.[^33]

|Requirement at the published point|What the point allows|Ratio or condition|Class by this lab’s accounting|
|---|---|---|---|
|End feed, separated peaks in vacuum, 27.86 mg/s|11 mg/s|2.53× at printed inputs, ≥2.15× under favourable rounding|Out of reach[^34]|
|End feed, separated peaks with pressure reduction, 23.5 mg/s|11 mg/s|2.14× at printed inputs, 1.881× at a favourable corner|Misses throughout, class depends on rounding[^35]|
|End feed, coincident peaks, 17.4 mg/s in vacuum or 13.7–14.2 mg/s with pressure reduction|11 mg/s|Collision-time convention|Depends on model, pressure interval unresolved[^36]|

In this check we replaced only the end-loss rate inside a uniform central cylinder.[^37] An unchecked hand calculation using [Frank2025, Eqs. 3.1–3.7] with an illustrative scattering time gives about 10.8 mg/s, consistent with the listed 11 mg/s.[^38] How far our kinetic end loss sits above that depends on where the voltage rises and which collision-time convention is used.[^39] By our lab's accounting, only the separated-peaks vacuum case stays out of reach across favourable rounding on the two finer cut grids, at least 2.15× the allowed supply.[^40] With pressure reduction, the separated-peaks case drops to 1.88× at one rounding corner, while with coincident peaks the pressure-reduced interval remains unresolved.[^41] The paper's exact scattering convention and radial weighting remain unchecked.[^39]

|Peaks and field|Central heat required against ≤216.60 MW|Fraction of entire beam power required|
|---|---|---|
|Separated, vacuum|352 MW|2.93[^42]|
|Separated, pressure reduced|298 MW|2.16[^42]|
|Coincident, vacuum|222 MW|1.08[^42]|
|Coincident, pressure reduced|176–182 MW|0.419–0.503[^42]|

For the heat table above, we pooled ion and electron heat in the same uniform cylinder on the fine cut grid including ion flight time; the final row's interval spans both finer grids with and without flight time.[^43] We assumed full alpha and radio-frequency heating, a 160 kV electron reference potential, and full beam return.[^44] At that voltage each escaping electron–ion pair carries off 322 keV, and full beam return credits all 70 MW of beam power as plasma heat.[^45] With coincident peaks, the vacuum heat balance flips sign depending on the grid treatment, and the pressure-reduced result remains unresolved.[^46]

We also checked whether the plugs' 500 keV beams can sustain the plug density. Representing each plug as a uniform ellipsoid and counting all injected beam power as useful,[^47] we compared the combined effect of density and beam slowing against that reference.[^48] At full beam capture, drag alone caps that density-weighted slowing integral at 1.341 times the vacuum reference or 0.848 times the pressure-reduced reference, and both ceilings drop in proportion if capture is less than full.[^49]

Finally, we checked helium ash at the published point. With separated peaks and all fusion-born alphas entering the thermal calculation at an isotropic 63 keV handoff (equally likely directions[^50]), keeping thermal helium at or below our 5% He/fuel cap requires extra uniform helium removal of at least 0.0709 s⁻¹ in vacuum or 0.0904 s⁻¹ in pressure-reduced fields. If fuel is removed at the same rate, that adds another 6.19 or 7.89 mg/s to the fuel bill; perfect helium selectivity saves only that extra fuel. As before, the fuel row's end-loss deficit depends on voltage placement and the collision-time convention, while the listed feed is consistent with the paper's confinement formula under our illustrative hand check.[^51] Under axial escape alone, the fraction of births allowed to reach the 63 keV thermal handoff is capped at 0.66935 in vacuum and 0.57827 with pressure reduction.[^52] With coincident peaks, the required removal rates remain unresolved at 0.13343–0.13494 s⁻¹ (vacuum) and 0.15042–0.15481 s⁻¹ (pressure reduced).[^53]

## What stopped it

**Killer 5, ash inventory**.[^54] Ash fraction is the number of thermal helium nuclei per remaining fuel ion. The original slowing estimate allowed about 8.17 s of helium dwell time to stay at 5% ash, whereas axial-only mean exit times came out to 85 s on P, 2,254 s on S, and 1,993 s on F.[^55] The fast-helium inventory passed energy closure and step-doubling checks, though drift in the thermal fraction had no pass criterion.[^56]

At the separated-peaks point x = 2, cutting the finest velocity grid cleanly at the escape boundary gave an axial-only exit time of 8.562164 s, compared with 8.4454 s extrapolated from the two coarser grids, nudging the ash fraction from 0.0516 to 0.0523.[^57] We therefore kept both existing barrier caps (T-376). With κ = 0 and electrons at 30 keV, the lowest input powers found before stabilisation were 1,326.4 MW at the coincident cap x = 1.65740 (two finer grids) and 1,602 MW at separated x = 1.985.[^58] Beam behaviour below x = 2 lacks validation. All four commercial targets — electricity export (H2), recirculation (B4), tritium supply (D3), and separately optimised steam (A5) — missed their marks.[^59] See dossier 06.

**Killer 6, current cost**.[^54] Trying to dump spare ion heat by letting fuel leak out the ends on Case P costs 2.29 MW of electron exhaust for every 1 MW of ion heat removed,[^60] and purge electrons leave through the ends as well. The electricity export target (H2) requires exporting more than 3 times the purchased electricity at a blanket multiplication ≤8 (the factor applied to the neutron share of fusion power[^61]), which caps total plasma input at <1,042.1 MW.[^62] In the purge cycle averages, the clean case includes a single charge of 50 MW for stabilisation, while the stressed (or adverse) case adds 20 MW of lost alpha heat and plug discharge as well.[^63]

- Opening both ends for 129 ms every 5 s with instant restoration cost 1,019.8 MW, but only finite refills counted; the tested density ramp lasted 55 ms.[^64]
- With stored fuel heat carried across the cycle without loss, the 55 ms ramp cost 1,028.7 MW on the coarse grid and 1,038.8 MW on the intermediate grid. That passed the original driver check, which compared the grid changes against the coarse margins.[^65]
- Because the 10.1 MW jump exceeded the margin left on the intermediate grid, we ruled the result unresolved. Before running the finest grid, we set a stricter pass rule: the finest mesh and both extrapolations had to stay below the limit, with the last shift smaller than the remaining margin.[^66]
- With lossless carry-over, the finest grid kept peak ash to 0.0416 but cost 1,043.2 MW, and both extrapolations missed at 1,046.8 and 1,047.7 MW. We closed the line after this failure (T-377, D58).[^67] Extra electron heating averaged 456 MW clean and 477 MW stressed across the cycle.[^68] Paying for the fuel's stored heat at each instant pushed the adverse bill to 1,078.2 MW against the 1,042.1 MW ceiling. The clean case passes with lossless carry-over,[^69] but under instantaneous metering it extrapolated to 1,041.8 and 1,042.7 MW, leaving it unresolved.[^28] This is a verified reprice of saved cycles, while the underlying physics remains preliminary.[^70] See dossier 04.

**Killer 12, species overlap**.[^54] Deuterium ions and helium nuclei differ in charge-to-mass ratio by only about 0.6%,[^71] so a wave that turns deuterium back can trap ash too. On the shallow separated operating point, our sampled-spectrum filter required each wave mode to put ≥65% of its positive local dissipation (combined across deuterium, tritium, and electrons) into electrons and <20% into fuel; together those cuts require >80% into electrons. The exit target counts alpha births escaping at 150 keV or more, and the "wave return" option lets the model credit externally returned wave energy.[^72] The resulting exit bound was 0.649 for self-sustaining waves and 0.745 with wave return, both short of the 0.88 target.[^73]

## What would reopen it

Reopening the plain tandem requires showing either fast helium exit before thermalisation for 0.930, 0.9973, or 0.9970 of alpha births on P, S, or F respectively, or selective thermal helium removal of about 0.11–0.12 s⁻¹. Any such proposal must charge replacement fuel, current, heating, and stabilisation on the same machine.[^74]

## Corrections along the way

- We replaced the early hand scaling (T-285, T-350) with calculated fuel lifetimes,[^75] then added the ash-exhaust charge (T-362) and repriced the tighter coincident barrier cap (T-376).[^76]
- In the pulsed purge test (T-377), we corrected double-counted refill and discharge terms before scoring.[^77]

## Trace

T-243–253, T-271, T-274–279, T-282–283, T-285–287, T-305, T-350, T-362, T-364, T-376–378, T-381, T-387. D54, D58, D59. R145–152, R184–187 and R213.[^78] Dossiers 02 and 03 cover pumped ends and electron pockets, and dossier 07 covers stabilisation.

T-244–248, T-250–253, T-279, T-286 and T-305 retain their original checks only. The replay audit (T-378) omitted the T-271/274 paths, T-279/286 comparisons, and T-362 fast inventory.[^79]

[Frank2024] and [Frank2025, Table 2] supplied the historical reference, and [Frank2025, p. 18] discusses drift pumping. [Frank2026, p. 3, Table 1] gives the revised design.[^80] [Cohen1980, p. 1424] supplies the single-well boundary, while the split calculation is the lab's extension.[^81] Closure applies to the lab's 300 m design.[^1] The corrected-point calculation uses scripts/t388_frank_tandem.py.[^31]

[^1]: [findings/t350_plant_ledger.md, line 29](../../findings/t350_plant_ledger.md?plain=1#L29)
[^2]: [report/audit/evidence_for_release.md, line 98](../audit/evidence_for_release.md?plain=1#L98)
[^3]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^4]: [findings/t377_pulsed_purge.md, line 16](../../findings/t377_pulsed_purge.md?plain=1#L16), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^5]: [findings/t377_pulsed_purge.md, line 16](../../findings/t377_pulsed_purge.md?plain=1#L16), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^6]: [findings/t350_plant_ledger.md, line 39](../../findings/t350_plant_ledger.md?plain=1#L39)
[^7]: [findings/t360_plain_tandem_alpha_exit.md, line 15](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L15)
[^8]: [findings/t360_plain_tandem_alpha_exit.md, line 16](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L16)
[^9]: [findings/t360_plain_tandem_alpha_exit.md, line 17](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L17)
[^10]: [findings/t350_plant_ledger.md, line 34](../../findings/t350_plant_ledger.md?plain=1#L34)
[^11]: [report/audit/evidence_for_release.md, line 99](../audit/evidence_for_release.md?plain=1#L99)
[^12]: [findings/t350_plant_ledger.md, line 93](../../findings/t350_plant_ledger.md?plain=1#L93)
[^13]: [findings/t350_plant_ledger.md, line 40](../../findings/t350_plant_ledger.md?plain=1#L40)
[^14]: [findings/t350_plant_ledger.md, line 95](../../findings/t350_plant_ledger.md?plain=1#L95)
[^15]: [findings/t364_exit_pocket_gate.md, line 12](../../findings/t364_exit_pocket_gate.md?plain=1#L12), [findings/t364_exit_pocket_gate.md, line 13](../../findings/t364_exit_pocket_gate.md?plain=1#L13), [findings/t364_exit_pocket_gate.md, line 77](../../findings/t364_exit_pocket_gate.md?plain=1#L77), [findings/t364_exit_pocket_gate.md, line 80](../../findings/t364_exit_pocket_gate.md?plain=1#L80)
[^16]: [findings/t350_plant_ledger.md, line 38](../../findings/t350_plant_ledger.md?plain=1#L38), [findings/t350_plant_ledger.md, line 206](../../findings/t350_plant_ledger.md?plain=1#L206), [findings/t350_plant_ledger.md, line 223](../../findings/t350_plant_ledger.md?plain=1#L223)
[^17]: [findings/t350_plant_ledger.md, line 206](../../findings/t350_plant_ledger.md?plain=1#L206), [findings/t350_plant_ledger.md, line 215](../../findings/t350_plant_ledger.md?plain=1#L215), [findings/t350_plant_ledger.md, line 223](../../findings/t350_plant_ledger.md?plain=1#L223), [findings/t350_plant_ledger.md, line 227](../../findings/t350_plant_ledger.md?plain=1#L227)
[^18]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^19]: [findings/t350_plant_ledger.md, line 36](../../findings/t350_plant_ledger.md?plain=1#L36)
[^20]: [findings/t350_plant_ledger.md, line 95](../../findings/t350_plant_ledger.md?plain=1#L95), [findings/t350_plant_ledger.md, line 96](../../findings/t350_plant_ledger.md?plain=1#L96)
[^21]: [findings/t277_split.md, line 3](../../findings/t277_split.md?plain=1#L3), [findings/t277_split.md, lines 7–10](../../findings/t277_split.md?plain=1#L7-L10), [records/LAB_RECORD.md, line 390](../../records/LAB_RECORD.md?plain=1#L390), [records/LAB_RECORD.md, line 392](../../records/LAB_RECORD.md?plain=1#L392)
[^22]: [findings/t350_plant_ledger.md, line 3](../../findings/t350_plant_ledger.md?plain=1#L3), [findings/t350_plant_ledger.md, line 15](../../findings/t350_plant_ledger.md?plain=1#L15)
[^23]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^24]: [findings/t364_exit_pocket_gate.md, line 50](../../findings/t364_exit_pocket_gate.md?plain=1#L50)
[^25]: [findings/t364_exit_pocket_gate.md, line 8](../../findings/t364_exit_pocket_gate.md?plain=1#L8)
[^26]: [findings/t376_helium_debt_checks.md, line 33](../../findings/t376_helium_debt_checks.md?plain=1#L33)
[^27]: [findings/t376_helium_debt_checks.md, line 3](../../findings/t376_helium_debt_checks.md?plain=1#L3)
[^28]: [findings/t377_pulsed_purge.md, line 3](../../findings/t377_pulsed_purge.md?plain=1#L3)
[^29]: [findings/t388_frank_tandem.md, line 9](../../findings/t388_frank_tandem.md?plain=1#L9)
[^30]: [findings/t388_frank_tandem.md, line 12](../../findings/t388_frank_tandem.md?plain=1#L12), [findings/t388_frank_tandem.md, line 16](../../findings/t388_frank_tandem.md?plain=1#L16), [findings/t388_frank_tandem.md, line 35](../../findings/t388_frank_tandem.md?plain=1#L35), [findings/t388_frank_tandem.md, line 16](../../findings/t388_frank_tandem.md?plain=1#L16), [findings/t388_frank_tandem.md, line 35](../../findings/t388_frank_tandem.md?plain=1#L35)
[^31]: [findings/t388_frank_tandem.md, line 3](../../findings/t388_frank_tandem.md?plain=1#L3)
[^32]: [findings/t388_frank_tandem.md, line 18](../../findings/t388_frank_tandem.md?plain=1#L18)
[^33]: [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37)
[^34]: [findings/t388_frank_tandem.md, lines 16–18](../../findings/t388_frank_tandem.md?plain=1#L16-L18), [findings/t388_frank_tandem.md, lines 26–33](../../findings/t388_frank_tandem.md?plain=1#L26-L33), [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 75](../../findings/t388_frank_tandem.md?plain=1#L75), [report/audit/code_review_6a_t388_tandem.md, line 150](../audit/code_review_6a_t388_tandem.md?plain=1#L150)
[^35]: [findings/t388_frank_tandem.md, lines 16–18](../../findings/t388_frank_tandem.md?plain=1#L16-L18), [findings/t388_frank_tandem.md, lines 26–33](../../findings/t388_frank_tandem.md?plain=1#L26-L33), [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43)
[^36]: [findings/t388_frank_tandem.md, lines 16–18](../../findings/t388_frank_tandem.md?plain=1#L16-L18), [findings/t388_frank_tandem.md, lines 26–33](../../findings/t388_frank_tandem.md?plain=1#L26-L33), [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43), [report/audit/code_review_6a_t388_tandem.md, lines 96–105](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L105)
[^37]: [findings/t388_frank_tandem.md, lines 16–18](../../findings/t388_frank_tandem.md?plain=1#L16-L18), [findings/t388_frank_tandem.md, lines 26–33](../../findings/t388_frank_tandem.md?plain=1#L26-L33)
[^38]: [findings/t388_frank_tandem.md, line 12](../../findings/t388_frank_tandem.md?plain=1#L12), [report/audit/code_review_6a_t388_tandem.md, lines 96–102](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L102)
[^39]: [report/audit/code_review_6a_t388_tandem.md, lines 96–105](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L105)
[^40]: [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 75](../../findings/t388_frank_tandem.md?plain=1#L75), [report/audit/code_review_6a_t388_tandem.md, line 150](../audit/code_review_6a_t388_tandem.md?plain=1#L150)
[^41]: [findings/t388_frank_tandem.md, line 37](../../findings/t388_frank_tandem.md?plain=1#L37), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43)
[^42]: [findings/t388_frank_tandem.md, line 20](../../findings/t388_frank_tandem.md?plain=1#L20), [findings/t388_frank_tandem.md, line 26](../../findings/t388_frank_tandem.md?plain=1#L26), [report/audit/code_review_6a_t388_tandem.md, line 151](../audit/code_review_6a_t388_tandem.md?plain=1#L151), [findings/t388_frank_tandem.md, lines 30–33](../../findings/t388_frank_tandem.md?plain=1#L30-L33), [findings/t388_frank_tandem.md, line 39](../../findings/t388_frank_tandem.md?plain=1#L39), [findings/t388_frank_tandem.md, line 77](../../findings/t388_frank_tandem.md?plain=1#L77), [findings/t388_frank_tandem.md, lines 30–33](../../findings/t388_frank_tandem.md?plain=1#L30-L33), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43)
[^43]: [findings/t388_frank_tandem.md, line 20](../../findings/t388_frank_tandem.md?plain=1#L20), [findings/t388_frank_tandem.md, line 26](../../findings/t388_frank_tandem.md?plain=1#L26), [report/audit/code_review_6a_t388_tandem.md, line 151](../audit/code_review_6a_t388_tandem.md?plain=1#L151)
[^44]: [findings/t388_frank_tandem.md, lines 30–33](../../findings/t388_frank_tandem.md?plain=1#L30-L33), [findings/t388_frank_tandem.md, line 39](../../findings/t388_frank_tandem.md?plain=1#L39), [findings/t388_frank_tandem.md, line 77](../../findings/t388_frank_tandem.md?plain=1#L77)
[^45]: [findings/t388_frank_tandem.md, line 39](../../findings/t388_frank_tandem.md?plain=1#L39)
[^46]: [findings/t388_frank_tandem.md, lines 30–33](../../findings/t388_frank_tandem.md?plain=1#L30-L33), [findings/t388_frank_tandem.md, line 43](../../findings/t388_frank_tandem.md?plain=1#L43)
[^47]: [findings/t388_frank_tandem.md, line 47](../../findings/t388_frank_tandem.md?plain=1#L47), [findings/t388_frank_tandem.md, line 54](../../findings/t388_frank_tandem.md?plain=1#L54)
[^48]: [findings/t388_frank_tandem.md, line 47](../../findings/t388_frank_tandem.md?plain=1#L47)
[^49]: [findings/t388_frank_tandem.md, lines 47–54](../../findings/t388_frank_tandem.md?plain=1#L47-L54), [findings/t388_frank_tandem.md, line 79](../../findings/t388_frank_tandem.md?plain=1#L79), [report/audit/code_review_6a_t388_tandem.md, line 134](../audit/code_review_6a_t388_tandem.md?plain=1#L134)
[^50]: [findings/t388_frank_tandem.md, line 58](../../findings/t388_frank_tandem.md?plain=1#L58)
[^51]: [report/audit/code_review_6a_t388_tandem.md, lines 96–105](../audit/code_review_6a_t388_tandem.md?plain=1#L96-L105), [findings/t388_frank_tandem.md, lines 58–67](../../findings/t388_frank_tandem.md?plain=1#L58-L67), [findings/t388_frank_tandem.md, line 81](../../findings/t388_frank_tandem.md?plain=1#L81), [report/audit/code_review_6a_t388_tandem.md, line 153](../audit/code_review_6a_t388_tandem.md?plain=1#L153)
[^52]: [findings/t388_frank_tandem.md, lines 62–63](../../findings/t388_frank_tandem.md?plain=1#L62-L63)
[^53]: [findings/t388_frank_tandem.md, lines 64–65](../../findings/t388_frank_tandem.md?plain=1#L64-L65)
[^54]: [report/audit/evidence_for_release.md, line 97](../audit/evidence_for_release.md?plain=1#L97)
[^55]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3), [findings/t362_helium_debt.md, line 22](../../findings/t362_helium_debt.md?plain=1#L22)
[^56]: [findings/t362_helium_debt.md, line 108](../../findings/t362_helium_debt.md?plain=1#L108), [findings/t362_helium_debt.md, line 109](../../findings/t362_helium_debt.md?plain=1#L109)
[^57]: [findings/t376_helium_debt_checks.md, line 33](../../findings/t376_helium_debt_checks.md?plain=1#L33), [records/LAB_RECORD.md, line 487](../../records/LAB_RECORD.md?plain=1#L487), [findings/t376_helium_debt_checks.md, line 34](../../findings/t376_helium_debt_checks.md?plain=1#L34)
[^58]: [findings/t376_helium_debt_checks.md, line 44](../../findings/t376_helium_debt_checks.md?plain=1#L44), [findings/t376_helium_debt_checks.md, line 49](../../findings/t376_helium_debt_checks.md?plain=1#L49), [findings/t362_helium_debt.md, line 70](../../findings/t362_helium_debt.md?plain=1#L70)
[^59]: [findings/t362_helium_debt.md, line 65](../../findings/t362_helium_debt.md?plain=1#L65), [findings/t362_helium_debt.md, line 73](../../findings/t362_helium_debt.md?plain=1#L73), [records/LAB_RECORD.md, line 487](../../records/LAB_RECORD.md?plain=1#L487)
[^60]: [findings/t362_helium_debt.md, line 87](../../findings/t362_helium_debt.md?plain=1#L87)
[^61]: [findings/t350_plant_ledger.md, line 106](../../findings/t350_plant_ledger.md?plain=1#L106), [findings/t350_plant_ledger.md, line 110](../../findings/t350_plant_ledger.md?plain=1#L110)
[^62]: [findings/t350_plant_ledger.md, line 110](../../findings/t350_plant_ledger.md?plain=1#L110), [findings/t377_pulsed_purge.md, line 3](../../findings/t377_pulsed_purge.md?plain=1#L3)
[^63]: [findings/t377_pulsed_purge.md, line 37](../../findings/t377_pulsed_purge.md?plain=1#L37), [scripts/t377_pulsed_purge.py, line 22](../../scripts/t377_pulsed_purge.py?plain=1#L22), [scripts/t377_pulsed_purge.py, line 546](../../scripts/t377_pulsed_purge.py?plain=1#L546), [findings/t377_pulsed_purge.md, lines 37–38](../../findings/t377_pulsed_purge.md?plain=1#L37-L38)
[^64]: [records/LAB_RECORD.md, line 488](../../records/LAB_RECORD.md?plain=1#L488), [findings/t377_pulsed_purge.md, line 51](../../findings/t377_pulsed_purge.md?plain=1#L51), [scripts/t377_pulsed_purge.py, line 792](../../scripts/t377_pulsed_purge.py?plain=1#L792)
[^65]: [findings/t377_pulsed_purge.md, line 6](../../findings/t377_pulsed_purge.md?plain=1#L6), [scripts/t377_pulsed_purge.py, line 798](../../scripts/t377_pulsed_purge.py?plain=1#L798), [scripts/t377_pulsed_purge.py, line 804](../../scripts/t377_pulsed_purge.py?plain=1#L804), [findings/t377_pulsed_purge.json, line 999](../../findings/t377_pulsed_purge.json?plain=1#L999)
[^66]: [findings/t377_pulsed_purge.md, line 62](../../findings/t377_pulsed_purge.md?plain=1#L62), [findings/t377_pulsed_purge.json, line 992](../../findings/t377_pulsed_purge.json?plain=1#L992), [scripts/t377_pulsed_purge.py, line 806](../../scripts/t377_pulsed_purge.py?plain=1#L806), [scripts/t377_pulsed_purge.py, line 704](../../scripts/t377_pulsed_purge.py?plain=1#L704), [scripts/t377_pulsed_purge.py, line 705](../../scripts/t377_pulsed_purge.py?plain=1#L705), [scripts/t377_pulsed_purge.py, line 706](../../scripts/t377_pulsed_purge.py?plain=1#L706)
[^67]: [findings/t377_pulsed_purge.md, line 54](../../findings/t377_pulsed_purge.md?plain=1#L54), [findings/t377_pulsed_purge.md, line 62](../../findings/t377_pulsed_purge.md?plain=1#L62), [findings/t377_pulsed_purge.json, line 1049](../../findings/t377_pulsed_purge.json?plain=1#L1049), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^68]: [findings/t377_pulsed_purge.md, line 73](../../findings/t377_pulsed_purge.md?plain=1#L73)
[^69]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^70]: [findings/t381_purge_stock_check.md, line 5](../../findings/t381_purge_stock_check.md?plain=1#L5), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^71]: [report/killers.md, line 28](../killers.md?plain=1#L28)
[^72]: [findings/t387_review5_checks.md, line 9](../../findings/t387_review5_checks.md?plain=1#L9)
[^73]: [findings/t387_review5_checks.md, line 23](../../findings/t387_review5_checks.md?plain=1#L23), [findings/t364_exit_pocket_gate.md, line 52](../../findings/t364_exit_pocket_gate.md?plain=1#L52), [findings/t364_exit_pocket_gate.md, line 9](../../findings/t364_exit_pocket_gate.md?plain=1#L9)
[^74]: [findings/t362_helium_debt.md, line 8](../../findings/t362_helium_debt.md?plain=1#L8), [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^75]: [findings/t350_plant_ledger.md, line 86](../../findings/t350_plant_ledger.md?plain=1#L86)
[^76]: [findings/t362_helium_debt.md, line 74](../../findings/t362_helium_debt.md?plain=1#L74)
[^77]: [findings/t377_pulsed_purge.md, line 39](../../findings/t377_pulsed_purge.md?plain=1#L39)
[^78]: [records/LAB_RECORD.md, line 960](../../records/LAB_RECORD.md?plain=1#L960), [records/LAB_RECORD.md, line 967](../../records/LAB_RECORD.md?plain=1#L967), [records/LAB_RECORD.md, line 999](../../records/LAB_RECORD.md?plain=1#L999), [records/LAB_RECORD.md, line 1002](../../records/LAB_RECORD.md?plain=1#L1002), [records/LAB_RECORD.md, line 1028](../../records/LAB_RECORD.md?plain=1#L1028)
[^79]: [report/audit/evidence_for_release.md, line 103](../audit/evidence_for_release.md?plain=1#L103)
[^80]: [findings/t388_frank_tandem.md, lines 9–12](../../findings/t388_frank_tandem.md?plain=1#L9-L12)
[^81]: [report/audit/evidence_for_release.md, line 111](../audit/evidence_for_release.md?plain=1#L111)
