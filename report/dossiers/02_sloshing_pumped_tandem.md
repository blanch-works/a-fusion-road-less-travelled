# Can a pumped tandem maintain the electric barrier that saves its fuel?

> **Fuel** · Deuterium and tritium[^1]\
> **Geometry** · 300 m central cell, magnetic throat and separate electric peak[^1]\
> **Operating point** · Central field 3 T, choke 25 T,[^2] peak +180 kV and dip −30 kV[^3]\
> **Last decision** · We closed the prescribed monotone profiles on local charge balance (D46)[^2]\
> **Status** · Closed

## In plain words

We closed the prescribed pumped-tandem profiles because the particle beam needed to hold up the electric peak piled more positive charge onto the inner slope than the available electrons could balance (D46).[^2] In this layout, an angled beam of bouncing deuterons builds an electric hill beyond the magnetic throat (the narrow high-field pinch), while a pump clears fuel ions that scatter into the neighbouring voltage dip. Raising the voltage did recover useful confinement, but it could not fix the charge imbalance.

![Figure E · Along the axis of a pumped mirror end](../figures/end_cell.svg)

**Figure E · Along the axis of a pumped mirror end.** In the pumped mirror the electric peak lies beyond the magnetic throat, where the field is strongest.[^4] In the plain tandem, case P puts both peaks at the throat and cases S and F put the electric peak farther out.[^5] A helium nucleus carries twice the charge of a fuel ion and meets twice the energy barrier across the same rise in voltage.[^6] On the inner flank, too few electrons were available to balance the positive charge of the turning beam ions.[^7]

Early estimates assumed the electric hill sat right at the strongest magnetic field. In the proposed machine the two peaks sit in different places, which let fuel escape far faster. Turning up the voltage restored direct confinement, and lowering the central magnetic field cut radiation losses.

A local problem stayed behind. Bouncing beam ions linger where they slow down and reverse direction. Supplying enough beam to hold up the electric peak put too much positive charge on its inner slope, leaving the electrons short. Adjusting the outer voltage let one beam current hit the density targets at both the dip and the peak, only to leave the slope between them overcharged.

## Design

The reference calculation holds fuel ions at 30 keV and balances electron heating on its own account.[^8] The plant has to replace fuel that escapes directly and fuel removed by the pump, supply the escaping electrons, sustain the end plug, and maintain a pressure profile that resists sideways interchange motion. The original 40 MW allowance for the ends was an assumption.[^9] Throughout this chapter, n₀ stands for the central fuel density. Local charge neutrality requires positive and negative charge to match everywhere along the end cell, not just at the chosen stations, while the same beam must hit the required densities at two fixed locations: the voltage dip and the electric peak.[^10]

## Variant cards

### Low potential · Rejected

At 113 kV, separating the magnetic throat from the electric peak means each barrier filters a different slice of the ion velocities.[^11] An ion that gets past the throat can regain motion along the tube as the magnetic field weakens, then meets the electric hill in a much weaker field. The calculated direct lifetime is roughly a quarter of the earlier analytical reference.[^12] Keep that analytical reference distinct from the coincident numerical control when carrying the result across geometries. The shorter lifetime applies to direct loss in the split layout.

### Raised potential · Conditional heat balance

Raising the electric peak to 180 kV brought direct confinement back,[^13] and better sampling showed that the pumping penalty barely moved with voltage. Lowering the central magnetic field also trimmed synchrotron radiation (light shed by spiralling electrons). When we balanced ion and electron heat separately,[^14] a cooler electron population could cover its own losses and leave room to heat the ions. That heat balance, however, simply prescribes the plug voltage from outside; the end cell still has to produce it using the available electrons and injected ions.

### Long flare · Conditional heat balance

The flare is the expanding section beyond the choke where the magnetic field drops off. A longer flare exposes fuel ions to scattering for more time along the path. With an 11 m profile,[^15] the heat margin sits at −129 MW at 5 T and −16 MW at 4 T, recovering to +105 MW at 3 T.[^16] The cost therefore hinges on the central field. Even the positive 3 T case still needs a valid equilibrium through the flare and leaves open whether a beam can supply the required density all the way along the expanding tube.

### Sloshing beam and pumped barrier · Closed

The pump is meant to remove ions that scatter into the dip and no longer reach the peak, keeping the useful bouncing ("sloshing") population intact. Even under ideal selective pumping, the peak residence time came out to 0.168 s against 0.219 s needed,[^17] a lifetime we later reproduced in the replay audit (T-378).[^18] One beam feeds both the dip and the peak. Adjusting the outer voltage allowed a single current to meet both station densities, but it left the beam turning on the inner flank. The resulting electron shortage persists even if an outside power source pays for the entire beam and its losses. Closure under D46 applies strictly to these prescribed voltages, profiles, and available particle populations.[^2]

## What was tested

The table below tracks how the pumped-tandem heat balance and end-cell charge checks evolved across tests.

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-249, T-251–253, T-275|Do the early budgets survive?|Change direct lifetime at fixed accounting|Nominal margin +111 → −538 MW.[^19]|Hand sensitivity on computed budgets|Earlier preliminary pass withdrawn|
|T-277–279, T-286|How much does peak location matter?|Velocity-space escape operator and independent paths|Here the fuel barrier ratio divides the electric climb by the ion temperature in energy units.[^20] The pure-sphere control counted ions as lost once their kinetic energy reached the barrier energy, whatever their direction.[^21] At 113 kV separated D/T lifetimes 99.9/85.1 in species collision units against coincident 320/285,[^11] with agreement at barrier ratios 5.25 and 6 within 0.72% at a peak field of 0.3 times central field.[^22] With throat and peak ratios of 5 and 0.3 at 113 kV, first-order extrapolation gave 97.98/83.43 for D/T and independent paths differed by +0.25/+0.55%. The model checks passed. The T-277 forecast of the lifetime ratio and the T-279 pure-sphere forecast missed.[^23] The preliminary T-278 scan required 151/155 kV for D/T to recover the earlier lifetimes at peak ratio 0.3.[^24]|Computed|Verified model, preliminary map|
|T-280–282|Does voltage raise pumping losses?|Flat barrier, 144 independent groups|At 113, 157.5 and 180 kV, rates 0.0743, 0.0764 and 0.0763 s⁻¹.[^25]|Computed, T-281 unchecked desk scenarios|Verified model, preliminary physics|
|T-276, T-291, T-297|How much alpha energy stays?|Slowing paths, field and electron temperature varied|Both gross retention estimates reproduced[^26]|Computed|Verified masks, colder extension preliminary|
|T-287|How long do electrons stay?|Electric drop at 0.3 of the central field[^27]|The lifetime fell below the analytical estimate [Cohen1980, p. 1428][^28]|Computed|Preliminary|
|T-283, T-290, T-295|Can a pooled heat budget close?|Add central radiation and kinetic electron escape|At 5 T, +108 became −4.0 MW.[^29]|Computed|Computed scalar balance, preliminary sensitivity|
|T-294, T-296, T-301|Where must heat go?|Separate species, then resolve the flare|At 5 T the species margin goes from +192 flat to +84.8 MW on the 6 m flare,[^15] rising at 3 T to +254 MW.[^29]|Desk hypothesis and computation|Verified arithmetic, preliminary balance|
|T-284, T-289, T-299–300|Can assumed populations hold the ends?|We checked the dip and peak stations then integrated pressure|Stored beam energy 35.9 MJ.[^30]|Hypotheses and computation|Preliminary, superseded on charge|
|T-298, T-302–303|How sensitive is fuel loss?|Resolved pump, added beam scattering, frozen-field refinement|Beam bath multiplies rate by 1.16 ± 0.021,[^31] with a time-step bound of 2.84% still unresolved.[^32]|Computed|Preliminary|
|T-304, T-308|Can selective pumping support both stations?|Track injected deuterons with and without beam self-scattering|As drawn, ideal pumping required 51 A at the dip and 435 A at the peak.[^33][^34]|Computed|Preliminary|
|T-319, T-322|Can adjusting the potential restore neutrality?|Fixed background distributions, coupled Monte Carlo profile searches|Inner-turn excess 0.117–0.129 n₀ for the four validation candidates and 0.115–0.131 n₀ across 28 trial evaluations in four searches.[^35]|Unchecked specification, computed search|Each search stopped after seven walks, each testing one voltage profile with 4,096 particle paths.[^36] Stalled, no root found before the walk limit[^37]|
|T-325|Could a different mixture of orbits work?|Non-negative weights on frozen backgrounds|Choke-side electron shortage up to 0.0479 n₀ against tolerance 0.005.[^38]|Computed sign certificate|Preliminary, decisive on frozen fuel|

With the outer mirror set to 0 kV, sustaining the prescribed profile cost 170 MW with beam self-scattering and 88 MW without, against 164 MW available. Matching the peak density exactly lowered those figures to 165 and 85.0 MW. The current estimates for the dip and peak were required to agree within 10%.[^39] Within the tolerances at both stations together a lower beam power is permitted, though we did not compute the minimum.[^40] We reproduced the pump units in the replay audit (T-378).[^41]

**Alpha retention.** At 113 kV with separated peaks,[^42] gross alpha-energy retention was 78.15 ± 0.22% and net heat retention was 77.42% on the fixed background with axial losses alone[^43] — reproduced.[^44] At 180 kV with a 25 T choke[^45] and a 3 T central field, retention rose to 0.850[^46] — also reproduced.[^47]

**Electron loss.** At barrier ratio 7, the computed electron lifetime was 0.219 of the analytical confinement estimate [Cohen1980, p. 1428].[^48] The replay audit (T-378) reproduced the electron-loss target and passed grid refinement, though carrying both fits back through the fixed 3 T heat budget remains outstanding.[^49]

### Beam trajectory check

We checked the orbit-averaged beam model against full resolved-motion tracking (T-304). At 16,384 particle births, the 25 µs difference in transmission through the outer mirror was 0.0048, inside the 0.01 threshold, though the separate resolution test of 3 standard errors missed by 0.0000027.[^50] Replaying the same settings reproduced the original result digit for digit.[^51] Doubling to 32,768 births passed all five checks, giving a signed difference at 25 µs of −0.00366 with standard error 0.00237.[^52] The finding remains **preliminary**. Long-time residence in the dip still failed its separate check.[^51]

## What stopped it

**Killer 1, charge balance**.[^53] At the inner turning point, the beam alone reached a density of 0.304 n₀ against only 0.199 n₀ of connected electrons.[^2] Even with zero fuel present and beam self-scattering included, neutrality capped the beam at 226.9 A against 347 A at the saved operating point.[^54] The saved peak current was 346.7 A, and the 10% station tolerance sets a floor at 90% of that value;[^55] even that 312 A minimum sat above the ceiling.[^2] The replay audit (T-378) reproduced this station check, with refinement nudging the limit to 226.8 A.[^41] On top of that, a separate non-negative orbit-weight test (T-325) proved a choke-side electron shortage with trapped fuel frozen; removing that frozen fuel removes the sign proof, and the exclusion applies only to the beam paths sampled.[^56]

**Killer 6, current cost**.[^57] At 5 T, the fitted fuel loss rate rose by 0.0198 ± 0.0007 s⁻¹ per metre of flare.[^58] We reproduced that slope in the replay audit (T-378), though the quoted fit uncertainty leaves out systematic error and grid refinement remains unresolved.[^59] **Killer 2, interchange**.[^60] Pressure-weighted magnetic curvature remained adverse (destabilising) at −3.80 MJ per end.[^30] See the anchors dossier.

## What would reopen it

Reopening this design (D46) requires either a concrete source of negative charge of order 0.1 n₀ across the 2.4–12 T slope — with its losses and heating priced — or a revised layout that moves the inner turning point off that slope.[^2] The next checks would then use the beam's own directional collision distribution alongside a specified stabiliser. The split-ridge and trapped-electron proposals have their own dossier.

## Corrections along the way

The low-voltage revisions below isolate direct end escape under the earlier charging rules. In those rules, "paired removal" charges each balancing electron locally alongside the pumped ion, whereas "axial removal" sends the balancing electron out over the end barrier.[^61] All entries are **unchecked hand sensitivities** at the old pump rates,[^62] and short machines require their own pump calculations.[^63]

|Test|What changed|Result under the old charging rules|
|---|---|---|
|T-243|Direct escape|Direct-only cost at 30 keV rose from 27.9% to about 105%, leaving pump-only eligibility intact.[^64] Eligibility required convergence and no more trapped than passing particles per unit volume.[^65] At 300 m the nominal 10 ms pump alone used 14.3% and 11.5% of available heat at 20 and 30 keV with full deposition[^66]|
|T-244|Current routing|Both routes lost every pass, including both routes under stress at 300 m.[^64] At 30 keV and 100 m the withdrawn nominal calculation with full deposition charged 62.3% paired and 123.3% axial[^67]|
|T-245|Heat margin|Heat margin at 1 GW fell from +53.8 to about −420 kW/m².[^68] At 3 GW the margin at the plasma radius fell from +93.2 to about −740 kW/m²[^69]|
|T-246|Deposition|Required deposition for upper drain with axial electrons rose from 57.9% to about 166% at 30 keV and 300 m.[^70] The separate preliminary coincident-peak geometry check with an absorbing edge left 71.45% of orbits intact at 3 GW and a 25 T throat[^71]|
|T-247|Steep gradient|At 3 GW and 70% deposition the broad and steep profiles went from +69.6 and +45.7 MW to about −575 and −600 MW respectively[^72]|
|T-249|Low density|Nominal/upper axial margins of +111/+31 became −538/−612 MW[^73]|
|T-251|Paired removal|Every paired pass failed, and at 50 m with 3 m and 1.5 m barriers, +17/+211 became about −661/−467 MW at 5/2.5 ms pump times under upper drain.[^74] The 30 m paired pass of +82 MW with a 1.5 m barrier and a 2.5 ms pump is also withdrawn[^75]|
|T-252|Pump rate|At 50 m with a 1.5 m barrier and 10 ms pumping, the preliminary trapped-to-passing ratio was 0.677.[^76] Under these conditions, nominal/upper margins changed from +280/+235 to about −398/−443 MW paired and +36/−85 to about −605/−720 MW axial[^77]|
|T-253|Axial deposition|The same conditions required about 171/191% deposition axially, formerly 64/84%.[^77] With upper drain and 70% deposition, the original local removal requirement was 28.5% of balancing electron current[^78]|

The machine dimensions and neutron loading remain unchanged:[^79] at 1 GW with a uniform density of 2 × 10²⁰ m⁻³ and 30 keV ions, the preliminary edge neutron load was 1.79 MW/m².[^80]

We also computed the low-density axial heat balance at 70% deposition after holding back a 40 MW reserve (T-277). That gave nominal and upper-drain margins of −538 and −612 MW,[^81] improving only to −358.9 and −433.2 MW at full deposition.[^82] The original 5 × 10¹⁹ m⁻³ upper-drain radial allowance of 0.0688 m²/s at 70% deposition after the reserve is withdrawn;[^83] that radial allowance sets how much cross-field heat diffusion the plant could afford once all other losses were paid.[^84]

Several comparator screens shifted in the same way:
- The paired comparator lost its advantage (T-257), dropping from +280 to about −398 MW, though the standalone result stands.[^85]
- The neutral-beam and drift-pumping optima went negative (T-258–259) while keeping their current routing intact:[^86] nominal and upper margins fell from +341 and +304 MW to about −337 and −374 MW for full neutral retention (assuming one useful charge exchange per incident atom), and from +139 and +40 MW to about −500 and −600 MW for ideal drift pumping (which selects the coldest arrivals).[^87]
- Shorter parity times — the confinement time needed to match the open machine[^88] — left the coil geometry intact (T-262).[^89] At 3 and 2 MW/m² average wall loads, comparator times fell from 0.911 and 1.128 s to about 0.41 and 0.50 s, while standalone targets remain 0.718 and 0.888 s.[^90]
- The already negative ideal margin worsened from −0.38 to about −620 MW (T-265),[^91] and the radial allowances lost their power basis (T-266).[^92]

- Earlier estimates (T-271, T-274–275) used coincident surfaces or assumed ash costs.[^93] The first grid test (T-271) missed both refinement tolerances with a 3.82% shift against 3%.[^94] For coincident peaks alone, the follow-up check (T-274) verified D/T grid lifetimes of 308.24 and 276.18 species collision times, with independent path estimates differing by +0.30% and +0.97%.[^95] The preliminary axial ash routing (T-275) added another 68–70 MW, and both the T-275 and T-276 budgets inherited the superseded loss rates.[^96] Independent geometrical and free-end tests are unaffected:[^97] in the preliminary bound (T-248) at 3 GW, 300 m, 30 keV, and 2 × 10²⁰ m⁻³, perfect ends and full deposition required an ion thermal diffusivity ≤0.483 m²/s with the temperature scale length set to the plasma radius.[^98]
- Single-group pump estimates (T-280) overstated how fast pumping rose with voltage,[^99] while an unchecked forecast (T-281) expected a small rise.[^9] We replaced those rates with the 144-group calculation (T-282):[^100] at 113 kV, the single-group estimate was 0.05561 s⁻¹ against 0.0743 s⁻¹ from 144 groups.[^101]
- We revised radiation, separate-species accounting, and pump geometry in turn (T-283, T-290, T-296, T-301), so their margins reflect different heat-balance definitions.[^29]
- A preliminary electron fit (T-305) backed the trend extrapolated from T-287 in T-296 and extended it through barrier ratio 10,[^102] though independent runs indicated the fitted errors were too small by a factor of about 1.3–1.7.[^103]
- Two-station estimates (T-284, T-289, T-299) gave way to whole-profile checks (T-300, T-322, T-325).[^104] The beam trajectory precision correction is covered above.

## Trace

D46, T-249–253, T-275–305, T-308, T-319, T-322, T-325 and T-378. T-250 covers independent families,[^97] T-285 the plain tandem, and T-288 and T-292–293 the figure-eight.[^105] Design hypotheses are T-289, T-294 and T-299.[^106] [Cohen1980, pp. 1424, 1428] places the turning boundary at the magnetic throat; the split geometry is the lab's extension.

Drivers include scripts/t277_split.py, scripts/t279_paths.py, scripts/t282_pump.py, scripts/t290_budget.py, scripts/t296_species.py, scripts/t298_pump_profile.py, scripts/t301_budget.py, scripts/t304_sloshing.py, scripts/t322_charge.py and scripts/t325_charge_fit.py.

[^1]: [findings/t277_split.md, line 3](../../findings/t277_split.md?plain=1#L3), [findings/t277_split.md, lines 7–10](../../findings/t277_split.md?plain=1#L7-L10), [records/LAB_RECORD.md, line 356](../../records/LAB_RECORD.md?plain=1#L356)
[^2]: [records/LAB_RECORD.md, line 1218](../../records/LAB_RECORD.md?plain=1#L1218)
[^3]: [records/LAB_RECORD.md, line 402](../../records/LAB_RECORD.md?plain=1#L402)
[^4]: [report/dossiers/02_sloshing_pumped_tandem.md, lines 11–17](02_sloshing_pumped_tandem.md?plain=1#L11-L17)
[^5]: [report/dossiers/01_plain_dt_tandem.md, lines 19–24](01_plain_dt_tandem.md?plain=1#L19-L24)
[^6]: [report/dossiers/01_plain_dt_tandem.md, line 11](01_plain_dt_tandem.md?plain=1#L11), [report/killers.md, line 104](../killers.md?plain=1#L104)
[^7]: [report/dossiers/02_sloshing_pumped_tandem.md, line 19](02_sloshing_pumped_tandem.md?plain=1#L19), [report/dossiers/02_sloshing_pumped_tandem.md, line 41](02_sloshing_pumped_tandem.md?plain=1#L41), [report/dossiers/03_split_ridge_and_rings.md, line 13](03_split_ridge_and_rings.md?plain=1#L13)
[^8]: [records/LAB_RECORD.md, line 409](../../records/LAB_RECORD.md?plain=1#L409)
[^9]: [records/LAB_RECORD.md, line 394](../../records/LAB_RECORD.md?plain=1#L394)
[^10]: [findings/t308_selective.md, line 6](../../findings/t308_selective.md?plain=1#L6), [findings/t308_selective.md, line 40](../../findings/t308_selective.md?plain=1#L40)
[^11]: [notes/publication/supersession_audit.md, line 23](../../notes/publication/supersession_audit.md?plain=1#L23)
[^12]: [findings/t277_split.md, line 3](../../findings/t277_split.md?plain=1#L3)
[^13]: [findings/t286_paths.md, line 5](../../findings/t286_paths.md?plain=1#L5)
[^14]: [findings/t296_species.md, line 9](../../findings/t296_species.md?plain=1#L9)
[^15]: [findings/t301_budget.md, line 12](../../findings/t301_budget.md?plain=1#L12)
[^16]: [findings/t301_budget.md, line 20](../../findings/t301_budget.md?plain=1#L20)
[^17]: [findings/t304_sloshing.md, line 6](../../findings/t304_sloshing.md?plain=1#L6)
[^18]: [findings/t378_replay_audit.md, line 18](../../findings/t378_replay_audit.md?plain=1#L18)
[^19]: [notes/publication/supersession_audit.md, line 35](../../notes/publication/supersession_audit.md?plain=1#L35)
[^20]: [findings/t286_paths.md, line 3](../../findings/t286_paths.md?plain=1#L3), [findings/t286_paths.md, line 5](../../findings/t286_paths.md?plain=1#L5), [findings/t287_electrons.md, line 37](../../findings/t287_electrons.md?plain=1#L37)
[^21]: [records/LAB_RECORD.md, line 392](../../records/LAB_RECORD.md?plain=1#L392)
[^22]: [findings/t286_paths.md, line 3](../../findings/t286_paths.md?plain=1#L3)
[^23]: [findings/t277_split.md, lines 9–10](../../findings/t277_split.md?plain=1#L9-L10), [findings/t277_split.md, line 31](../../findings/t277_split.md?plain=1#L31), [records/LAB_RECORD.md, line 390](../../records/LAB_RECORD.md?plain=1#L390), [records/LAB_RECORD.md, line 392](../../records/LAB_RECORD.md?plain=1#L392)
[^24]: [records/LAB_RECORD.md, line 391](../../records/LAB_RECORD.md?plain=1#L391)
[^25]: [records/LAB_RECORD.md, line 395](../../records/LAB_RECORD.md?plain=1#L395)
[^26]: [findings/t276_alpha.md, line 17](../../findings/t276_alpha.md?plain=1#L17), [findings/t276_alpha.md, line 32](../../findings/t276_alpha.md?plain=1#L32), [findings/t378_replay_audit.md, line 20](../../findings/t378_replay_audit.md?plain=1#L20), [findings/t291_alpha_masks.md, line 3](../../findings/t291_alpha_masks.md?plain=1#L3), [findings/t291_alpha_masks.md, line 35](../../findings/t291_alpha_masks.md?plain=1#L35), [findings/t378_replay_audit.md, line 19](../../findings/t378_replay_audit.md?plain=1#L19)
[^27]: [findings/t287_electrons.md, line 56](../../findings/t287_electrons.md?plain=1#L56)
[^28]: [findings/t287_electrons.md, line 45](../../findings/t287_electrons.md?plain=1#L45), [findings/t287_electrons.md, line 58](../../findings/t287_electrons.md?plain=1#L58), [findings/t378_replay_audit.md, line 26](../../findings/t378_replay_audit.md?plain=1#L26)
[^29]: [notes/publication/supersession_audit.md, line 50](../../notes/publication/supersession_audit.md?plain=1#L50)
[^30]: [findings/t300_veto_check.md, line 7](../../findings/t300_veto_check.md?plain=1#L7)
[^31]: [records/LAB_RECORD.md, line 415](../../records/LAB_RECORD.md?plain=1#L415)
[^32]: [records/LAB_RECORD.md, line 416](../../records/LAB_RECORD.md?plain=1#L416)
[^33]: [findings/t304_sloshing.md, line 8](../../findings/t304_sloshing.md?plain=1#L8)
[^34]: [findings/t304_sloshing.md, line 8](../../findings/t304_sloshing.md?plain=1#L8), [findings/t308_selective.md, line 7](../../findings/t308_selective.md?plain=1#L7), [findings/t378_replay_audit.md, line 23](../../findings/t378_replay_audit.md?plain=1#L23)
[^35]: [findings/t322_charge.md, line 21](../../findings/t322_charge.md?plain=1#L21)
[^36]: [findings/t322_charge.md, line 9](../../findings/t322_charge.md?plain=1#L9), [findings/t322_charge.md, line 15](../../findings/t322_charge.md?plain=1#L15), [findings/t322_charge.md, line 27](../../findings/t322_charge.md?plain=1#L27)
[^37]: [findings/t322_charge.md, line 27](../../findings/t322_charge.md?plain=1#L27)
[^38]: [findings/t325_charge_fit.md, line 8](../../findings/t325_charge_fit.md?plain=1#L8)
[^39]: [findings/t308_selective.md, line 6](../../findings/t308_selective.md?plain=1#L6), [findings/t308_selective.md, line 72](../../findings/t308_selective.md?plain=1#L72)
[^40]: [findings/t308_selective.md, line 7](../../findings/t308_selective.md?plain=1#L7)
[^41]: [findings/t378_replay_audit.md, line 23](../../findings/t378_replay_audit.md?plain=1#L23)
[^42]: [findings/t276_alpha.md, line 17](../../findings/t276_alpha.md?plain=1#L17)
[^43]: [records/LAB_RECORD.md, line 389](../../records/LAB_RECORD.md?plain=1#L389), [findings/t276_alpha.md, line 32](../../findings/t276_alpha.md?plain=1#L32)
[^44]: [findings/t378_replay_audit.md, line 20](../../findings/t378_replay_audit.md?plain=1#L20)
[^45]: [findings/t291_alpha_masks.md, line 3](../../findings/t291_alpha_masks.md?plain=1#L3)
[^46]: [findings/t291_alpha_masks.md, line 35](../../findings/t291_alpha_masks.md?plain=1#L35)
[^47]: [findings/t378_replay_audit.md, line 19](../../findings/t378_replay_audit.md?plain=1#L19)
[^48]: [findings/t287_electrons.md, line 45](../../findings/t287_electrons.md?plain=1#L45), [findings/t287_electrons.md, line 58](../../findings/t287_electrons.md?plain=1#L58)
[^49]: [findings/t378_replay_audit.md, line 26](../../findings/t378_replay_audit.md?plain=1#L26)
[^50]: [findings/t304_sloshing.md, line 44](../../findings/t304_sloshing.md?plain=1#L44)
[^51]: [findings/t304_sloshing.md, line 3](../../findings/t304_sloshing.md?plain=1#L3)
[^52]: [report/audit/evidence_for_release.md, line 13](../audit/evidence_for_release.md?plain=1#L13), [findings/t304_sloshing.md, line 44](../../findings/t304_sloshing.md?plain=1#L44)
[^53]: [report/killers.md, line 29](../killers.md?plain=1#L29), [report/killers.md, lines 256–258](../killers.md?plain=1#L256-L258)
[^54]: [records/LAB_RECORD.md, line 435](../../records/LAB_RECORD.md?plain=1#L435)
[^55]: [findings/t322_charge.md, line 29](../../findings/t322_charge.md?plain=1#L29), [findings/t322_charge.md, lines 38–39](../../findings/t322_charge.md?plain=1#L38-L39), [records/LAB_RECORD.md, line 1218](../../records/LAB_RECORD.md?plain=1#L1218)
[^56]: [findings/t325_charge_fit.md, line 8](../../findings/t325_charge_fit.md?plain=1#L8), [findings/t325_charge_fit.md, line 14](../../findings/t325_charge_fit.md?plain=1#L14)
[^57]: [report/killers.md, line 31](../killers.md?plain=1#L31), [report/killers.md, line 264](../killers.md?plain=1#L264), [report/killers.md, line 360](../killers.md?plain=1#L360)
[^58]: [findings/t298_pump_profile.md, line 15](../../findings/t298_pump_profile.md?plain=1#L15)
[^59]: [findings/t378_replay_audit.md, line 27](../../findings/t378_replay_audit.md?plain=1#L27), [findings/t298_pump_profile.md, line 15](../../findings/t298_pump_profile.md?plain=1#L15)
[^60]: [report/killers.md, line 30](../killers.md?plain=1#L30)
[^61]: [findings/direction_d_screens.md, line 53](../../findings/direction_d_screens.md?plain=1#L53)
[^62]: [notes/publication/supersession_audit.md, line 27](../../notes/publication/supersession_audit.md?plain=1#L27)
[^63]: [report/audit/evidence_for_release.md, line 102](../audit/evidence_for_release.md?plain=1#L102)
[^64]: [report/audit/evidence_for_release.md, line 100](../audit/evidence_for_release.md?plain=1#L100), [notes/publication/supersession_audit.md, line 31](../../notes/publication/supersession_audit.md?plain=1#L31), [notes/publication/supersession_audit.md, line 32](../../notes/publication/supersession_audit.md?plain=1#L32)
[^65]: [findings/direction_d_screens.md, line 42](../../findings/direction_d_screens.md?plain=1#L42)
[^66]: [findings/direction_d_screens.md, line 42](../../findings/direction_d_screens.md?plain=1#L42), [findings/direction_d_screens.md, lines 46–49](../../findings/direction_d_screens.md?plain=1#L46-L49)
[^67]: [findings/direction_d_screens.md, line 59](../../findings/direction_d_screens.md?plain=1#L59), [findings/direction_d_screens.md, line 62](../../findings/direction_d_screens.md?plain=1#L62)
[^68]: [report/audit/evidence_for_release.md, line 100](../audit/evidence_for_release.md?plain=1#L100), [notes/publication/supersession_audit.md, line 33](../../notes/publication/supersession_audit.md?plain=1#L33)
[^69]: [findings/direction_d_screens.md, line 68](../../findings/direction_d_screens.md?plain=1#L68), [findings/direction_d_screens.md, line 71](../../findings/direction_d_screens.md?plain=1#L71), [findings/direction_d_screens.md, line 73](../../findings/direction_d_screens.md?plain=1#L73), [report/audit/evidence_for_release.md, line 100](../audit/evidence_for_release.md?plain=1#L100)
[^70]: [report/audit/evidence_for_release.md, line 100](../audit/evidence_for_release.md?plain=1#L100), [notes/publication/supersession_audit.md, line 34](../../notes/publication/supersession_audit.md?plain=1#L34)
[^71]: [findings/direction_d_screens.md, line 87](../../findings/direction_d_screens.md?plain=1#L87)
[^72]: [findings/direction_d_screens.md, line 96](../../findings/direction_d_screens.md?plain=1#L96), [report/audit/evidence_for_release.md, line 100](../audit/evidence_for_release.md?plain=1#L100), [notes/publication/supersession_audit.md, line 34](../../notes/publication/supersession_audit.md?plain=1#L34)
[^73]: [report/audit/evidence_for_release.md, line 101](../audit/evidence_for_release.md?plain=1#L101), [notes/publication/supersession_audit.md, line 35](../../notes/publication/supersession_audit.md?plain=1#L35)
[^74]: [report/audit/evidence_for_release.md, line 102](../audit/evidence_for_release.md?plain=1#L102), [notes/publication/supersession_audit.md, line 36](../../notes/publication/supersession_audit.md?plain=1#L36)
[^75]: [findings/t251_short_mirror.md, line 23](../../findings/t251_short_mirror.md?plain=1#L23), [report/audit/evidence_for_release.md, line 102](../audit/evidence_for_release.md?plain=1#L102)
[^76]: [findings/t251_short_mirror.md, line 29](../../findings/t251_short_mirror.md?plain=1#L29)
[^77]: [report/audit/evidence_for_release.md, line 102](../audit/evidence_for_release.md?plain=1#L102), [notes/publication/supersession_audit.md, line 37](../../notes/publication/supersession_audit.md?plain=1#L37)
[^78]: [findings/t251_short_mirror.md, line 42](../../findings/t251_short_mirror.md?plain=1#L42)
[^79]: [notes/publication/supersession_audit.md, line 33](../../notes/publication/supersession_audit.md?plain=1#L33)
[^80]: [findings/direction_d_screens.md, line 30](../../findings/direction_d_screens.md?plain=1#L30), [findings/direction_d_screens.md, line 70](../../findings/direction_d_screens.md?plain=1#L70)
[^81]: [findings/t277_split.md, line 38](../../findings/t277_split.md?plain=1#L38), [findings/t277_split.md, line 44](../../findings/t277_split.md?plain=1#L44), [findings/t277_split.md, line 45](../../findings/t277_split.md?plain=1#L45)
[^82]: [findings/t277_split.md, line 40](../../findings/t277_split.md?plain=1#L40), [findings/t277_split.md, line 45](../../findings/t277_split.md?plain=1#L45), [records/LAB_RECORD.md, line 390](../../records/LAB_RECORD.md?plain=1#L390)
[^83]: [records/LAB_RECORD.md, line 362](../../records/LAB_RECORD.md?plain=1#L362), [findings/direction_d_screens.md, line 112](../../findings/direction_d_screens.md?plain=1#L112), [findings/direction_d_screens.md, line 116](../../findings/direction_d_screens.md?plain=1#L116)
[^84]: [findings/direction_d_screens.md, line 112](../../findings/direction_d_screens.md?plain=1#L112), [findings/direction_d_screens.md, line 116](../../findings/direction_d_screens.md?plain=1#L116)
[^85]: [notes/publication/supersession_audit.md, line 38](../../notes/publication/supersession_audit.md?plain=1#L38), [findings/t251_short_mirror.md, line 33](../../findings/t251_short_mirror.md?plain=1#L33), [report/audit/evidence_for_release.md, line 121](../audit/evidence_for_release.md?plain=1#L121)
[^86]: [notes/publication/supersession_audit.md, line 39](../../notes/publication/supersession_audit.md?plain=1#L39)
[^87]: [findings/t251_short_mirror.md, line 53](../../findings/t251_short_mirror.md?plain=1#L53), [findings/t251_short_mirror.md, line 72](../../findings/t251_short_mirror.md?plain=1#L72), [report/audit/evidence_for_release.md, line 121](../audit/evidence_for_release.md?plain=1#L121), [findings/t251_short_mirror.md, line 53](../../findings/t251_short_mirror.md?plain=1#L53), [findings/t251_short_mirror.md, line 72](../../findings/t251_short_mirror.md?plain=1#L72)
[^88]: [findings/linked_mirror_evidence.md, lines 42–47](../../findings/linked_mirror_evidence.md?plain=1#L42-L47)
[^89]: [notes/publication/supersession_audit.md, line 40](../../notes/publication/supersession_audit.md?plain=1#L40)
[^90]: [findings/linked_mirror_evidence.md, lines 46–47](../../findings/linked_mirror_evidence.md?plain=1#L46-L47), [report/audit/evidence_for_release.md, line 121](../audit/evidence_for_release.md?plain=1#L121)
[^91]: [report/audit/evidence_for_release.md, line 121](../audit/evidence_for_release.md?plain=1#L121), [notes/publication/supersession_audit.md, line 41](../../notes/publication/supersession_audit.md?plain=1#L41)
[^92]: [notes/publication/supersession_audit.md, line 42](../../notes/publication/supersession_audit.md?plain=1#L42)
[^93]: [notes/publication/supersession_audit.md, line 43](../../notes/publication/supersession_audit.md?plain=1#L43)
[^94]: [records/LAB_RECORD.md, line 384](../../records/LAB_RECORD.md?plain=1#L384)
[^95]: [records/LAB_RECORD.md, line 387](../../records/LAB_RECORD.md?plain=1#L387)
[^96]: [records/LAB_RECORD.md, line 388](../../records/LAB_RECORD.md?plain=1#L388), [findings/t276_alpha.md, line 96](../../findings/t276_alpha.md?plain=1#L96)
[^97]: [notes/publication/supersession_audit.md, line 46](../../notes/publication/supersession_audit.md?plain=1#L46)
[^98]: [findings/direction_d_screens.md, line 100](../../findings/direction_d_screens.md?plain=1#L100)
[^99]: [findings/t282_pump.md, line 16](../../findings/t282_pump.md?plain=1#L16)
[^100]: [notes/publication/supersession_audit.md, line 25](../../notes/publication/supersession_audit.md?plain=1#L25), [notes/publication/supersession_audit.md, line 44](../../notes/publication/supersession_audit.md?plain=1#L44)
[^101]: [findings/t280_reprice.md, line 50](../../findings/t280_reprice.md?plain=1#L50), [records/LAB_RECORD.md, line 394](../../records/LAB_RECORD.md?plain=1#L394)
[^102]: [findings/t305_electrons.md, line 15](../../findings/t305_electrons.md?plain=1#L15), [findings/t305_electrons.md, line 27](../../findings/t305_electrons.md?plain=1#L27)
[^103]: [findings/t305_electrons.md, line 23](../../findings/t305_electrons.md?plain=1#L23), [findings/t305_electrons.md, line 25](../../findings/t305_electrons.md?plain=1#L25)
[^104]: [notes/publication/supersession_audit.md, line 52](../../notes/publication/supersession_audit.md?plain=1#L52)
[^105]: [records/LAB_RECORD.md, line 398](../../records/LAB_RECORD.md?plain=1#L398), [records/LAB_RECORD.md, line 401](../../records/LAB_RECORD.md?plain=1#L401), [records/LAB_RECORD.md, line 405](../../records/LAB_RECORD.md?plain=1#L405), [records/LAB_RECORD.md, line 406](../../records/LAB_RECORD.md?plain=1#L406)
[^106]: [records/LAB_RECORD.md, line 402](../../records/LAB_RECORD.md?plain=1#L402), [records/LAB_RECORD.md, line 407](../../records/LAB_RECORD.md?plain=1#L407), [records/LAB_RECORD.md, line 412](../../records/LAB_RECORD.md?plain=1#L412)
