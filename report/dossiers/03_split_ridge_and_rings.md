# Can a split magnetic plug hold enough electrons where the fuel turns?

> **Fuel** · Deuterium and tritium with captive deuterons in the plug[^1]\
> **Geometry** · Pumped tandem mirror with a magnetic ridge before the plug peak[^2]\
> **Operating point** · Ridge 12 T, ion replacement time 0.2 s, combined allowance under 120 MW[^3]\
> **Last decision** · We withdrew the pocket rejection (D59). The local electron pocket remains parked pending a source and a converged price[^4]\
> **Status** · Parked

## In plain words

We tested a magnetic ridge and trapped electrons to fix the charge shortage in the pumped plug. The ridge alone shifted the problem. When we charged for trapped electrons, the conservative optimum used none on the two coarse grids, and its replacement cost crossed the 120 MW limit[^5] as we refined the grid. Two further refinements did not settle the price: the cost kept climbing, reaching 342 MW on the finest grid we ran.[^6] The budget is unresolved and the design stays parked.[^4]

An ion slows down along the magnetic field as it nears its turning point. Many ions turning in the same short stretch of tube leave a concentration of positive charge there. Electrons have to occupy that same stretch for the proposed electric field to hold. The original plug ran short of electrons near the magnetic throat (the high-field pinch).

A ridge in the magnetic field could trap some ions close to the peak and separate their motion from the rest of the plug. Hot electrons on their own trapped paths could then supply negative charge where it was needed. In our calculations, the ridge shifted some of the trouble into a fresh stretch of tube. Combining the ridge with trapped electron rings brought the cost below the allowance under favourable assumptions and above it under conservative ones.

The small well beside the ridge could hold enough electrons. Keeping them there costs so much at the conservative rate that the cheapest fit leaves the well empty on the two coarse grids and buys only part of the electrons on the two finer ones.[^7] The price crosses the budget as the grid is refined. How to supply those electrons remains unproven.

## Design

We started from the sloshing beam (ions bouncing back and forth in the plug) in dossier 02.[^8] A particle can visit several parts of the plug during each bounce. Putting more particles on a path changes the density everywhere along it, in proportion to the time spent there. A local adjustment to the magnetic field can split that path into separate closed intervals. Our calculation allowed each interval its own population.[^2]

The fit assigned non-negative weights to these paths and minimised the largest local charge error in units of the allowed error, where unity was the limit. The local tolerance was 5% of the local electron density, kept between 0.0005 and 0.005 n₀, where n₀ is the reference density.[^9] The fit also had to match the prescribed populations at the control stations to within 10%.[^10] We kept the prescribed electric potential fixed.[^11] The calculation either retained the previous trapped fuel distribution or removed it entirely.[^12]

A separate fit minimised replacement power. Ion cost depended on inventory and mean kinetic energy. Electron cost covered drag, escaping synchrotron radiation (energy radiated by fast electrons spiralling in a magnetic field) and scattering onto escaping paths. The favourable estimate credited reflected radiation and used the stronger magnetic turn for retention. The conservative estimate charged gross radiation and used the weaker magnetic turn. These cost laws are unchecked hand estimates.[^13] Each bin represents a short section along the tube.

## Variant cards

### Split ridge · hypothesis refuted

This proposed magnetic bottle would keep deuterons near the plug peak, and separate electrons near the throat would cover the earlier shortage. The new field created another region of excess positive charge just below the ridge. In bin 20, just below the ridge, that excess alone amounted to 14.3 times the tolerance.[^14] Even with upstream electrons included, the worst error reached 19.9 times tolerance on the finer grid.[^14] The extra freedom to place ions close to the peak left the fit short of negative charge further along the tube. With trapped fuel present, ring electrons cannot reach bin 2 near the throat to offset the excess positive charge.[^15]

### Ridge with a trapped hot ring · hypothesis open

Electrons turning beyond the throat can visit this new region of excess fuel. With the original trapped fuel retained, the base orbit set put the cost at 127–173 MW on 32 bins.[^16] Removing that fuel produced a cost range straddling the allowance.[^14] The pump determines how much fuel remains there. Its proposed self-consistent calculation would couple the trapped population to fuel removal and refit the plug. That specification remains on file, and no operating point has been demonstrated with the pump.[^17] Doubling the orbit set refines the sampling of possible particle paths, including the grid of electron energies and directions.[^18]

### Heated ring on a flank bump · hypothesis rejected

An 8 T magnetic bump on the inner flank[^19] was proposed to hold a ring heated at the electron cyclotron resonance (radio waves tuned to the electrons' spiral frequency). The charge fit worked with independent upstream electrons when trapped fuel remained. Even with that fuel removed, the ring required 243–406 MW across both ends against an allowance of 50 MW.[^20] The proposal also required a favourable stability contribution from the curvature of the magnetic field, but the calculation stopped at the power test and left the curvature integral unevaluated.[^20]

### Flank electrons on the original field · hypothesis rejected

The unchanged magnetic field already offered closed paths through the region needing negative charge. Each useful ring path also crossed the barrier and peak. The total hot electron inventory needed to produce the local density therefore extended over much more of the tube than the proposal allowed. We express particle inventory as the equivalent volume at reference density multiplied by n₀. The fit used 9.5–10.7 n₀ m³ against 0.82 n₀ m³.[^21] Power reached 259–333 MW per end against 40 MW, and peak density exceeded the intended limit even at the low end of the range.[^22] Peak density reached 0.19–0.32 n₀ against a target of at most 0.15 n₀.[^23]

### Local electron pocket · parked

Together, the two orbit sets gave an original bin-20 ceiling of 0.0507 n₀.[^24] At 1,024 pocket cells, the corrected ceiling was 0.0503 n₀, including 0.00409 n₀ below zero total electron energy, measured relative to an electron at rest at the central cell’s potential,[^25] and 0.000238 n₀ from zero to below 1 keV.[^26] Bin 20 needed 0.0219 n₀.[^24] The corrected steady calculation filled 37.5% of capacity overall and 52.2% in bin 20 on the 256-cell pocket mesh (52.4% on the 1,024-cell mesh).[^27] The fit can choose which orbits to fill, yet no source has demonstrated that distribution and the upstream charge shortage remains.[^28]

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-354|Does the original charge failure reproduce?|Recover the old populations before changing the field|Bin 2 near the throat missed by 0.0479 n₀, and the recovery fit moved 7.0% on grid refinement.[^2]|Computed|Verified recovery, grid test missed|
|T-354|Can geometry alone balance charge?|Frozen trapped fuel, ridge or flank bump on the finer grid|Worst errors were 21.7 and 18.2 times tolerance respectively.[^2]|Computed|Refuted in model|
|T-354|Can independent electron populations balance charge?|Fit upstream and ring paths separately and together|With both populations, the ridge reached 0.516 / 0.520 times tolerance (below 1 passes) on 32 / 64 bins.[^3]|Computed|Verified fit, preliminary physics|
|T-354|Does that fit leave power for pumping?|Double the orbit set and bracket the losses|With trapped fuel removed, the ridge cost 100–125 MW on the finer grid.[^29]|Computed optimum with hand costs|Open, unconverged|
|T-359|Can pumping maintain the assumed fuel distribution?|Coupled calculation specified|Unbuilt.[^17]|Specification only|Parked, unchecked|
|T-364|How much charge could a freely filled pocket hold?|Restore omitted paths, subtract connected states and reproduce the ridge with the pocket off|Connected states are paths already counted in the warm or cold electron supply.[^30] The doubled orbit set allowed a cheaper fit.[^31]|Computed|Verified recovery with pocket off, preliminary capacity[^32]|
|T-366, T-382, T-392|Can collisions sustain that population?|Correct the pitch spacing, repeat the doubled-orbit fit without upstream electrons, then double the charge grid twice more|At 32 / 64 bins, the conservative cost was 87.5 / 95.2 MW with free upkeep and 113.96 / 125.10 MW with upkeep charged.[^5] At 128 / 256 bins, it was 159.0 / 194.6 MW free and 215.53 / 342.09 MW charged, and all four pricing variants were above 120 MW.[^33] The last doubling raised the charged cost by 58.7% against a requirement below 5%.[^6]|Computed|Verified rerun, cost not converged, budget unresolved|

**Free filling.** With trapped fuel removed and the orbit set doubled, free filling cut the conservative cost at 64 bins from 125 to 80.1 MW.[^34] The original set with half as many orbits was infeasible there even with free filling.[^35]

## What stopped it

**Killer 1, local charge balance**.[^36] With trapped fuel frozen, positive charge near the throat needs electrons there. A ring turning further along the flank cannot reach this upstream deficit. The upstream population alone leaves a worst error of 11.1 times tolerance on the fine grid of the original field.[^2] Combining both populations makes the charge fit possible, though their sources remain unspecified.

The local replacement budget has no separate numbered killer. At 32 bins with trapped fuel removed, doubling the orbit set cut the minimum ridge power by 5.5% under optimistic assumptions and 9.5% under conservative ones.[^37] At 32 and 64 bins, the conservative price with upkeep charged straddles 120 MW; refining the grid moved it by 9.8% against a requirement below 5%. The optimiser buys no pocket electrons at that price. Even with free upkeep, the shift is 8.8%.[^38] Two further doublings of the charge grid (T-392) did not settle the price: it rose to 215.53 MW at 128 bins and 342.09 MW at 256 bins, each doubling adding more than the one before, and the optimiser began to buy pocket electrons (4.022 mA, then 27.96 A).[^39] On the coarse grids, a concentration of electrons at their turning point had offset a shortage in the neighbouring cell; refining the ridge interval alone accounts for 87.41% of the rise from 64 to 128 bins.[^40] The fit weights discrete orbits independently, which sets no minimum width for the layer where particles turn, so neither a converged price nor a sufficient grid can be read from this calculation.[^41] The 113.96 and 125.10 MW figures are therefore under-resolved, and the budget is unresolved with no demonstrated margin.[^42]

## What would reopen it

We would need to check whether electrons slowing inside the well remain trapped in lower energy classes (fixed energy intervals in the calculation); the existing calculation counts them as lost from their class and lacks energy diffusion.[^43] A useful result would have to survive grid refinement with replenishment charged. For that, the layer where particles turn needs a physical width, set by the spread of turning points in the energy and pitch (particle angle relative to the field) distribution, which the present independently weighted orbits do not supply.[^41] The combined ridge still needs converged power and a pump calculation that supplies the fitted fuel distribution.[^3]

## Corrections along the way

- We recovered the earlier charge obstruction and relaxed the restriction on available orbits (T-354). Independent trapped electrons changed which mixtures were feasible.[^44]
- The ridge inventory estimate used the lower central magnetic field; at 5 T, the hand check gave 8.20 MJ against 4.92 MJ at 3 T.[^2]
- The flank estimate understated synchrotron power and overstated perpendicular pressure relative to magnetic pressure (β⊥). The hand checks gave 15.8 MW and β⊥ of 0.037.[^19]
- Edge conductance relates the difference in filling between neighbouring direction intervals to the particle flow between them.[^45] The original calculation (T-366) divided each edge conductance by the pitch spacing twice; we removed the extra division (T-382) and withdrew the rejection based on low fill.[^5]

## Trace

T-354, T-359, T-364 P1, T-366 P2, T-382 and T-392. D53, D54 and D59.[^46] Hypotheses R160–R163 and R188 map to C18-08, C18-22 and C19-05.[^47]

Drivers are scripts/t354_split_plug.py, scripts/t364_exit_pocket_gate.py, scripts/t382_pocket_fill_recheck.py and scripts/t392_pocket_grid.py. The comparisons use internal orbit and charge calculations.[^48]

[^1]: [findings/t277_split.md, line 3](../../findings/t277_split.md?plain=1#L3), [findings/t277_split.md, lines 7–10](../../findings/t277_split.md?plain=1#L7-L10), [records/LAB_RECORD.md, line 356](../../records/LAB_RECORD.md?plain=1#L356), [records/LAB_RECORD.md, line 975](../../records/LAB_RECORD.md?plain=1#L975)
[^2]: [records/LAB_RECORD.md, line 465](../../records/LAB_RECORD.md?plain=1#L465)
[^3]: [records/LAB_RECORD.md, line 976](../../records/LAB_RECORD.md?plain=1#L976)
[^4]: [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231), [records/LAB_RECORD.md, line 1003](../../records/LAB_RECORD.md?plain=1#L1003)
[^5]: [records/LAB_RECORD.md, line 493](../../records/LAB_RECORD.md?plain=1#L493)
[^6]: [findings/t392_pocket_grid.md, line 3](../../findings/t392_pocket_grid.md?plain=1#L3)
[^7]: [findings/t392_pocket_grid.md, line 5](../../findings/t392_pocket_grid.md?plain=1#L5)
[^8]: [report/audit/evidence_for_release.md, line 287](../audit/evidence_for_release.md?plain=1#L287)
[^9]: [scripts/t325_charge_fit.py, line 448](../../scripts/t325_charge_fit.py?plain=1#L448)
[^10]: [records/LAB_RECORD.md, line 974](../../records/LAB_RECORD.md?plain=1#L974)
[^11]: [findings/t354_split_plug.md, line 107](../../findings/t354_split_plug.md?plain=1#L107)
[^12]: [findings/t354_split_plug.md, line 108](../../findings/t354_split_plug.md?plain=1#L108)
[^13]: [findings/t354_split_plug.md, line 117](../../findings/t354_split_plug.md?plain=1#L117), [findings/t354_split_plug.md, line 124](../../findings/t354_split_plug.md?plain=1#L124)
[^14]: [records/LAB_RECORD.md, line 975](../../records/LAB_RECORD.md?plain=1#L975)
[^15]: [findings/t354_split_plug.md, line 21](../../findings/t354_split_plug.md?plain=1#L21), [findings/t354_split_plug.md, line 43](../../findings/t354_split_plug.md?plain=1#L43), [findings/t354_split_plug.md, line 69](../../findings/t354_split_plug.md?plain=1#L69)
[^16]: [findings/t354_split_plug.md, line 113](../../findings/t354_split_plug.md?plain=1#L113)
[^17]: [records/LAB_RECORD.md, line 470](../../records/LAB_RECORD.md?plain=1#L470)
[^18]: [findings/t354_split_plug.md, line 75](../../findings/t354_split_plug.md?plain=1#L75)
[^19]: [records/LAB_RECORD.md, line 977](../../records/LAB_RECORD.md?plain=1#L977)
[^20]: [findings/t354_split_plug.md, line 114](../../findings/t354_split_plug.md?plain=1#L114)
[^21]: [records/LAB_RECORD.md, line 978](../../records/LAB_RECORD.md?plain=1#L978)
[^22]: [findings/t354_split_plug.md, line 115](../../findings/t354_split_plug.md?plain=1#L115)
[^23]: [findings/t354_split_plug.md, line 51](../../findings/t354_split_plug.md?plain=1#L51)
[^24]: [records/LAB_RECORD.md, line 1003](../../records/LAB_RECORD.md?plain=1#L1003)
[^25]: [findings/t382_pocket_fill_recheck.md, line 55](../../findings/t382_pocket_fill_recheck.md?plain=1#L55), [scripts/t298_geometry.py, lines 4–6](../../scripts/t298_geometry.py?plain=1#L4-L6)
[^26]: [findings/t382_pocket_fill_recheck.md, lines 34–39](../../findings/t382_pocket_fill_recheck.md?plain=1#L34-L39)
[^27]: [records/LAB_RECORD.md, line 493](../../records/LAB_RECORD.md?plain=1#L493), [findings/t382_pocket_fill_recheck.md, line 23](../../findings/t382_pocket_fill_recheck.md?plain=1#L23), [findings/t382_pocket_fill_recheck.md, line 41](../../findings/t382_pocket_fill_recheck.md?plain=1#L41)
[^28]: [findings/t382_pocket_fill_recheck.md, line 28](../../findings/t382_pocket_fill_recheck.md?plain=1#L28), [records/LAB_RECORD.md, line 1003](../../records/LAB_RECORD.md?plain=1#L1003)
[^29]: [findings/t354_split_plug.md, line 112](../../findings/t354_split_plug.md?plain=1#L112)
[^30]: [findings/t364_exit_pocket_gate.md, lines 118–120](../../findings/t364_exit_pocket_gate.md?plain=1#L118-L120)
[^31]: [findings/t364_exit_pocket_gate.md, line 101](../../findings/t364_exit_pocket_gate.md?plain=1#L101), [findings/t364_exit_pocket_gate.md, line 145](../../findings/t364_exit_pocket_gate.md?plain=1#L145), [findings/t364_exit_pocket_gate.md, line 147](../../findings/t364_exit_pocket_gate.md?plain=1#L147)
[^32]: [records/LAB_RECORD.md, line 475](../../records/LAB_RECORD.md?plain=1#L475)
[^33]: [findings/t392_pocket_grid.md, lines 33–34](../../findings/t392_pocket_grid.md?plain=1#L33-L34)
[^34]: [findings/t364_exit_pocket_gate.md, line 101](../../findings/t364_exit_pocket_gate.md?plain=1#L101), [findings/t364_exit_pocket_gate.md, line 145](../../findings/t364_exit_pocket_gate.md?plain=1#L145)
[^35]: [findings/t364_exit_pocket_gate.md, line 147](../../findings/t364_exit_pocket_gate.md?plain=1#L147)
[^36]: [report/killers.md, line 29](../killers.md?plain=1#L29), [report/killers.md, lines 256–258](../killers.md?plain=1#L256-L258)
[^37]: [findings/t354_split_plug.md, line 78](../../findings/t354_split_plug.md?plain=1#L78)
[^38]: [records/LAB_RECORD.md, line 493](../../records/LAB_RECORD.md?plain=1#L493), [findings/t382_pocket_fill_recheck.md, line 9](../../findings/t382_pocket_fill_recheck.md?plain=1#L9)
[^39]: [findings/t392_pocket_grid.md, line 3](../../findings/t392_pocket_grid.md?plain=1#L3), [findings/t392_pocket_grid.md, line 5](../../findings/t392_pocket_grid.md?plain=1#L5)
[^40]: [findings/t392_pocket_grid.md, line 110](../../findings/t392_pocket_grid.md?plain=1#L110), [findings/t392_pocket_grid.md, line 130](../../findings/t392_pocket_grid.md?plain=1#L130)
[^41]: [findings/t392_pocket_grid.md, line 134](../../findings/t392_pocket_grid.md?plain=1#L134)
[^42]: [findings/t392_pocket_grid.md, line 142](../../findings/t392_pocket_grid.md?plain=1#L142)
[^43]: [findings/t382_pocket_fill_recheck.md, line 70](../../findings/t382_pocket_fill_recheck.md?plain=1#L70)
[^44]: [findings/t354_split_plug.md, line 24](../../findings/t354_split_plug.md?plain=1#L24), [findings/t354_split_plug.md, line 29](../../findings/t354_split_plug.md?plain=1#L29)
[^45]: [findings/t382_pocket_fill_recheck.md, line 54](../../findings/t382_pocket_fill_recheck.md?plain=1#L54)
[^46]: [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^47]: [report/audit/evidence_for_release.md, line 289](../audit/evidence_for_release.md?plain=1#L289), [records/LAB_RECORD.md, lines 975–978](../../records/LAB_RECORD.md?plain=1#L975-L978), [records/LAB_RECORD.md, line 1003](../../records/LAB_RECORD.md?plain=1#L1003)
[^48]: [records/LAB_RECORD.md, line 465](../../records/LAB_RECORD.md?plain=1#L465), [records/LAB_RECORD.md, line 493](../../records/LAB_RECORD.md?plain=1#L493)
