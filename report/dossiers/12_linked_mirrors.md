# Can straight mirrors joined by bends keep the plasma centred?

> **Fuel** · Deuterium and tritium\
> **Geometry** · Parallel magnetic bottles joined into a closed circuit\
> **Operating point** · Our screening point at 3 GW fusion power, 30 keV, 159 m³ and 25 T maximum on axis[^1]\
> **Last decision** · We confirmed a vacuum magnetic well in one coil set. At 1.5 times the compact size, 58.3% of fusion alphas stayed inside without collisions against the 90% required to advance; the formal verdict is unresolved and the traced tube misses the clearance allowance. Our coil family stays parked and the published broad profile stays open.[^2]\
> **Status of the lab coil family** · Parked

## In plain words

Joining straight magnetic mirrors with bends gives escaping ions a route back into the fuel. Assuming sideways shift increases with pressure, we found that the published steep pressure profile exceeded our centring allowance, while the broad profile stays open.[^3] In our own coil designs, we found a magnetic well in one coil set and confirmed it with separate code.[^4] At 1.5 times the compact size, 58.3% of 2,048 simulated fusion alphas (fast helium nuclei born in fusion) stayed inside for 6.56 ms without collisions, against the 90% required to advance. Survival stayed below 80% wherever we placed the edge, yet moved enough with that choice to leave the formal verdict unresolved, and the traced tube came too close to a coil.[^5] We kept our coil family parked.[^2]

An ion that gets past the strong field at the end of a magnetic bottle can carry its heat straight out of the machine. Joining the bottles with bends gives that ion a route back into the fuel. Those bends have to guide it round the corner and help the plasma resist sideways movement.

Qiu and colleagues calculated how far the magnetic centre shifts as pressure rises. For a steep pressure profile, we could read one component of that shift at the mirror midpoint, and it exceeded the allowance we had set for our own bends. For a broader profile, the published text gives a point too far along the curve to settle the question.

We designed our own coils. In the four leading fits from our first search, the magnetic field lines wrapped around nested surfaces (closed shells), but all four missed the magnetic well we wanted near the edge to help resist sideways swaps between neighbouring tubes of plasma.[^6] We then tried a wider range of bend shapes and included well depth in the fit, and one coil set met every vacuum requirement.[^7] That let us test whether fast helium nuclei born in fusion stayed inside.[^8] This test covers one of our coil sets at one size. Qiu and colleagues report 93% survival for 100 eV ions at 0.1 T in their R = 8 design [Qiu2026, p. 8, Fig. 15].

## Design

The mirror ratio R compares the strongest magnetic field on the axis with the field at the middle of a straight section. At a fixed peak field, raising R weakens the field holding the fuel at that midpoint. The pressure ratio β compares the central plasma pressure with the magnetic pressure at that midpoint.[^9]

Qiu and colleagues define their equilibrium reference at an axis shift of half the minor radius a (the plasma cross-section radius), giving approximately 15% β for steep pressure and 25% for broad pressure [Qiu2026, pp. 5–6, Fig. 9 and adjacent text]. Decision D52 allowed a viability check against our D49 centring allowance of 0.10 a.[^10] Their calculation holds the outer surface fixed, so an internal axis shift alone cannot establish clearance to hardware [Qiu2026, pp. 4–5].

For a separate clearance check, we rescaled the truncated surface of SLAM-A (a published linked-mirror design) together with selected coil files from Rahul Gaur’s dataset [Gaur2026a, §§4–6, Figs. 6–9].[^11] Under decision D56, we designed a new coil family—round coils on the straight sections and twisting oval coils in the bends—without Qiu and colleagues’ field data or contact with the authors.[^12]

## Variant cards

### Linked straight mirrors · Broad open, steep parked

Closing the magnetic circuit could save the power spent pumping particles from open ends. A broad pressure distribution uses more of the fuel volume at high density and therefore needs less central pressure for the same fusion output; our preliminary compact estimate gave 2.63 MPa for the broad profile and 3.29 MPa for the steep one.[^13] The broad case still needs a magnetic field, a local neutron load and a steady energy balance.[^14] The fraction of test ions left after collisionless flight gives no measure of how quickly collisions feed fresh ions into escaping paths.[^15]

### SLAM-A · Preliminary clearance screen only

The nearest sampled winding was a modular coil, while sampled gaps to the round mirror-coil centrelines exceeded 4.6 m.[^16] The sampled minimum bounds the true minimum gap from above.[^17] A wall offset at a constant distance from the plasma runs into trouble where the surface curves sharply: near the lower mean neutron load, the calculated offset and the estimated fold limit (where an offset surface doubles back on itself) differ by only 5 mm.[^18] The actual shape there remains open. Increasing the size spreads the neutron heat over more area and increases the stored energy that the fuel has to retain.[^19]

### Lab coil family · Parked

In the first coil search, our leading fits hit the lower bound on target ellipticity (which controls cross-section elongation) and still missed the shape target.[^20] Before adding plasma pressure, the original coarse R = 4 vacuum trace placed the magnetic axis 0.47 a₀ outward from the intended axis, where a₀ is the target radius at the middle of a straight section.[^21] This vacuum offset is separate from the pressure-driven shift in the published equilibrium. Our second search produced a magnetic well in trial 303 at R = 4.[^22] At 1.5 times the compact size, a point near the edge of the traced tube lay 0.851 m from a coil filament—less than the 1.20 m required for the gap and wall, although the intended surface met that allowance.[^23] At this larger size, we traced 2,048 fusion alphas at their 3.52 MeV birth energy without collisions.[^24] We use u = (1 − pitch²) × 25 T / |B| to label directions, with u ≥ 1 on the side trapped between the nominal field maxima. Here pitch is the cosine of the angle between velocity and field, and |B| is the local field strength. Of the 854 alphas that left by 600 circuits, 511 started deep in the trapped range of pitch angles (u ≥ 1.3) and 612 crossed the edge in a straight section; the exit locations alone cannot tell us where the drift accumulated.[^25]

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-254, T-255|Can we fit the pressure and mean wall area?|Equal volume per unit flux, analytic pressure moments checked by numerical integration, round wall|At a 6.25 T midpoint field, broad and steep peak β were 16.9% and 21.2%,[^26] and at 3 MW/m² the minimum space per side before engineering build was 3.26 m.[^27]|Computed|Preliminary pressure and geometry|
|T-257|How long must the broad case keep its heat?|Integrated ion and electron energy, assuming 70% alpha deposition and 40 MW unavailable[^28]|The 40 MW is reserved for auxiliaries.[^19] Holding 419 MJ requires 0.639 s for a fusion gain of 10.[^29]|Computed|Preliminary requirement|
|T-258, T-259|How did the open-mirror comparator remove electrons?|Neutral charge-exchange balance and published collector currents|Axial electron current balances the edge scraper[^30]|Computed|Preliminary routing only|
|T-260, T-261|Can the wall clear SLAM-A’s coils?|Reconstructed coil field checked at 513 axis locations[^16]|At the lower mean load, the wall offset reaches the estimated fold[^18]|Computed|Preliminary clearance|
|T-262|What enlargement buys an illustrative 1 m behind that wall?[^17]|Uniform enlargement using archived volume weights|Both mean loads require enlargement[^31]|Computed|Preliminary bounds, orbits parked|
|T-340|Which published shift curve can we use?|Independent marker readings checked against the steep half-radius point|Only the midpoint curve passed the text check[^32]|Computed from plot|Plotted component verified, second station diagnostic only, both it and broad profile open|
|T-368, T-372|Can the published orbit test settle hot-fuel losses?|No machine-readable coil paths or currents were found in Qiu et al.’s version 1 source archive.[^33]|The published gyroradius (radius of the spiral around the magnetic field) leaves hot alpha retention open[^34] [Qiu2026, p. 8]|Desk and hand estimate|Unchecked scaling, both ratios open|
|T-373 stage 0|What fraction survives in the published vacuum field?|Qiu et al. tracked collisionless ions at 100 eV and 0.1 T and report 93% at R = 8 [Qiu2026, p. 8, Fig. 15].|Our plot readings at 99.8 ms were 87.2% at R = 4 and 92.8% at R = 8.[^35]|Computed from plot|Extraction passed, heat retention unknown|
|T-373 A|Do the coils match the intended surface?|Circular-loop benchmark and relative normal-field error[^36]|All 80 initial fits missed the 1% shape target; the best reached 1.76%.[^37]|Computed|None promoted|
|T-373 A continued|How close can each mirror-ratio group get?|Diagnostic continuation authorised before further trials, with extra shaping at the joins|Group leaders reached 1.59–1.97% under a diagnostic ceiling of 2.5%.[^38]|Computed|All unpromoted on original mark|
|T-373 B|What surfaces do the computed vacuum fields produce?|Direct Biot–Savart field-line traces with a return map and step refinement[^39]|All four formed nested surfaces beyond 90% of target flux, and none met the well requirement there.[^40]|Computed|Medium-high confidence in stage B verdict[^41]|
|T-391|Could a wider coil search produce a vacuum well?|Include well depth in the fit, check the quick estimate against the four earlier magnetic hills, then trace the highest-ranked qualifying design for 500 circuits[^42]|Of 397 trials, 288 met the constraints and 89 also reached +0.30% in the quick estimate. We promoted three and stopped after R = 4 trial 303 passed every vacuum check.[^43]|Computed|Preliminary vacuum pass|
|T-396|Could separate code confirm the well?|Same winding coordinates and currents; the replicator knew the claimed depth beforehand.[^44]|At 90% of target flux, the volume-and-flux fit gave +0.770015% and the weighted field-line integral gave +0.770012%, agreeing within 0.000003 percentage points.[^45]|Computed|All vacuum checks confirmed[^4]|
|T-397|Did fusion alphas stay inside at 1.5 times the compact size?|Collisionless tracking with all controls passed; full orbits, phase-shifted controls and guiding centres (centres of the fast spirals around the field) agreed on the same 62 exits in 256 births at 1 ms.[^46]|At both step sizes, 77.9%, 69.7%, 59.7% and 58.3% of 2,048 alphas remained inside after 50, 100, 300 and 600 circuits respectively.[^47]|Computed|Preliminary, unresolved because of edge sensitivity. No advance.[^48]|

**Open mirror comparison.** Charge exchange (a trapped ion taking an electron from a neutral beam atom) alone leaves the local free-electron count unchanged. In MARS, our open-mirror comparator, axial electron currents to the collectors balance a net +1.89 kA at the halo scraper (edge collector).[^30]

**Wall clearance.** At a mean load of 3 MW/m², a parallel wall leaves at most 0.768 m to the nearest sampled coil centreline. At 2 MW/m², the formal offset reaches the estimated fold where the offset wall doubles back.[^18]

**Space behind the wall.** Optimistic minimum increases in linear size were 8.0% and 24.5% at those mean loads respectively. Under the same heating assumptions, the corresponding gain-10 requirements were 0.718 and 0.888 s.[^31]

**Steep pressure profile.** For the steep profile, the plotted shift component Δx reached half the minor radius at β 0.153 at the midpoint (circuit angle φ_B = 0) and 0.127 at φ_B = π/2; only the midpoint passed the text check.[^32]

**Orbit scale.** At R = 8, our compact thin-tube estimate gives a full-speed alpha orbit scale of at least 0.051,[^34] defined as the full-speed orbit radius at the minimum field divided by the plasma radius.[^49] The paper quotes an ion gyroradius of 0.04 times the plasma radius [Qiu2026, p. 8]; treating that figure as the full-speed scale was an illustrative assumption on our part about pitch and field.

**First coil fit.** We fitted coil currents and checked a circular loop against its exact analytic field.[^50] We divided the field component perpendicular to the intended surface by the target field on axis at each station and took the root mean square.[^51] The second search also rewarded a deeper magnetic well and allowed a wider range of bend shapes, but included no fast-ion confinement target.[^52]

**Surface tracing.** We traced magnetic field lines directly and refined the step size. While the original nesting test specified cross-sectional area, we used enclosed flux as a fraction of target flux.[^39] For trial 303 in the wider search (T-391), we found 22 nested surfaces after 500 circuits: sixteen lay inside 90% of target flux, and the next surface took the count to 17 through that mark. The largest closure error was 0.004062 a₀ against a limit of 0.005 a₀. Field lines twist around the magnetic axis; this twist, called rotational transform, was 0.108085 on axis and 0.098013 at the outermost surface, in turns per circuit.[^53]

## What stopped it

**Local limits on centring and clearance have no numbered killer.** At β 0.0304, the first non-zero midpoint marker gave a relative shift Δx/a = 0.128 ± 0.0019.[^54] Assuming shift increases monotonically with pressure, we bracketed even our lowest steep case at 0.126–0.297 a and parked all our steep cases.[^55] Under the same assumption, the published value for the broad profile gives only a bracket of 0 to 0.5 a, spanning our limit.[^56]

**Killer 2, interchange**.[^57] Qiu and colleagues report a 0.2% magnetic well for their own coils under their definition [Qiu2026, p. 6, §II C and p. 9, Eq. 16]. We screened the four leading fits from our first search for a fall in volume per unit flux from the axis towards the edge.[^58] Stability under plasma pressure remains open for our coils.[^59] At 90% of target flux, the coarse wells for R = 8 and R = 6 were clear magnetic hills (the opposite of a well) at −1.45% and −0.97%; R = 3 also fell below the minimum twist per circuit, with an axis transform of 0.074 against 0.08.[^60]

In the first search, only R = 4 completed a full trace, passing the fixed-point, nesting, closure, no-crossing, twist and step-halving checks.[^61] Of 20 nested surfaces, 16 lay inside 90% of target flux, and the count of 17 includes the first surface beyond that mark.[^62] At that flux, the fitted well was −0.191% against a minimum of +0.20%.[^63]

The first-search trace (T-373) ran 500 circuits at 256 steps per period. Over the first 100 circuits, halving the step to 512 steps per period changed volume by 0.47% and transform by at most 1.3 × 10⁻⁵,[^64] and shifted the well by 2.06 × 10⁻⁵ as a fraction, about 0.00206 percentage points.[^65] At 90% of target flux the well stayed negative after 64, 100, 250 and 500 circuits, and its depth remained uncertain by about 0.1 percentage points against a tolerance of 0.05. We stopped the first search (T-373) before particle tracking.[^66] At 90% of target flux, our second search gave a well of +0.794% for trial 303, above the required +0.20%.[^22] The replicator knew our result beforehand and wrote separate code.[^67] That calculation gave +0.770%, about 0.024 percentage points lower, and a follow-up using smooth wires in place of straight segments left about 0.018 percentage points unexplained.[^68]

**Prompt alpha confinement.** Our test plan required at least 90% survival at 600 circuits to advance. If survival fell below 80%, the plan required a check with collisions and a 95% upper bound on retained energy before we could park the family on that evidence.[^69] Our formal verdict is **unresolved, with no advance**. Moving the assumed edge changed survival by 2.39 percentage points at 300 circuits and 2.20 at 600, above the 2-point limit. Survival stayed below 80% at every edge choice and reached only 59.0% at the outermost edge at 600 circuits.[^70] We skipped the confirmation because collisions over 6.56 ms could not bring back alphas that had left at birth energy and the family was already parked.[^71]

## What would reopen it

For the published broad case, we would need the shift curve at the mirror midpoint.[^72] For SLAM-A, an improved transition or a credible transport estimate would justify revisiting the geometry.[^73] For our own coils, we would search for fast-ion confinement and a vacuum well together, and at a stated size the traced tube must also clear the windings by at least 1.20 m.[^74] We would then test confinement with collisions and equilibrium under plasma pressure.[^75]

## Corrections along the way

- We tested nominal and upper pump rates (T-257–259) and borrowed one open-mirror comparison (T-262).[^76] In the verified model, separating the peaks (T-277) shortened the direct lifetimes for separated plugs, where the electric peak sits apart from the magnetic throat and direct lifetime measures loss of fuel ions through the ends.[^77] The revised pump calculation (T-282, verified calculation, preliminary physics) found that the old single-group pump estimate and even its upper allowance were low.[^78] A parity time is the thermal energy confinement time the linked mirror needs to match the open mirror’s power margin. Open-mirror margins and parity times must be recalculated for the chosen host, while the linked heat balances, current routing and geometric bounds still stand.[^79]
- We identified both curves in Fig. 9 [Qiu2026, pp. 5–6] as steep pressure at different locations (T-340); the broad half-radius value comes from the text.[^80]
- In the first coil search (T-373), we replaced a volume calculation prone to numerical cancellation, a coil-spacing comparison confounded by ripple and a continuation that had skipped the join adjustments.[^81] The four leading fits in that search missed the well. Adding the well to the objective and widening the bend shapes together overturned our reason for stopping, though we cannot separate the effects of those changes.[^82]
- A polar fit (representing radius around the axis with 12 angular harmonics[^83]) and an under-resolved trace gave unreliable surface counts. Refined tracing restored nested surfaces, and sampling at target flux replaced the coarse R = 4 estimate of +0.11%.[^84] We also replaced the earlier visual estimates of particle survival with readings from the plot.[^85]

## Trace

H-61 remains an open hypothesis.[^14] Decisions D49, D52, D55, D56, D57, D59, D65, D70 and D73.[^86] Tests T-254–255, T-257–262, T-340, T-368, T-372, T-373, T-391, T-396 and T-397.[^87] Drivers under scripts/ are t254_linked_pressure.py, t255_linked_wall.py, t257_linked_budget.py, t258_exchange.py, t259_drift.py, t260_archive.py, t260_slam.py, t261_clearance.py, t262_size.py, t340_qiu_centring.py, t373_fig15.py, t373_linked_mirror_search.py, t391_linked_mirror_well.py, t396_well_replication.py and t397_linked_mirror_alphas.py. The SLAM-A calculations use selected archive entries rescaled by us [Gaur2026b, DOI 10.5281/zenodo.23158823].[^88]

The saved Zenodo page shows version 1 under CC BY 4.0, whereas the catalogue lists dataset version 2; the discrepancy remains unresolved [Gaur2026b, DOI 10.5281/zenodo.23158823].

The following earlier tests retain their original trust labels and the qualification “not re-audited” for numerical correctness (T-255, T-257–259, T-262, T-368, T-372 and T-373).

The first coil search (T-373) used no GPU and took about 0.1 CPU minutes for extraction, about 3.5 for fitting, 5.0 for continuation and about 105 for tracing, including 27.7 on an interrupted R = 3 full trace;[^89] its axis twist was already below the floor, so we left it unfinished.[^90] The wider search (T-391) took 31.54 CPU minutes including its timing probe.[^91] The well replication (T-396) took about 10.3 CPU minutes including the follow-up check.[^92] The alpha-tracking run (T-397) took 2.53 CPU minutes for the map and 41.03 GPU minutes including pauses, about 34.56 minutes of active work.[^93]

[^1]: [records/LAB_RECORD.md, line 367](../../records/LAB_RECORD.md?plain=1#L367), [findings/linked_mirror_evidence.md, lines 55–62](../../findings/linked_mirror_evidence.md?plain=1#L55-L62), [findings/t340_qiu_centring.md, line 57](../../findings/t340_qiu_centring.md?plain=1#L57)
[^2]: [records/LAB_RECORD.md, line 1245](../../records/LAB_RECORD.md?plain=1#L1245)
[^3]: [findings/t340_qiu_centring.md, line 14](../../findings/t340_qiu_centring.md?plain=1#L14), [findings/t340_qiu_centring.md, line 42](../../findings/t340_qiu_centring.md?plain=1#L42), [findings/t340_qiu_centring.md, lines 53–64](../../findings/t340_qiu_centring.md?plain=1#L53-L64)
[^4]: [findings/t396_well_replication.md, line 80](../../findings/t396_well_replication.md?plain=1#L80)
[^5]: [findings/t397_linked_mirror_alphas.md, line 14](../../findings/t397_linked_mirror_alphas.md?plain=1#L14), [findings/t397_linked_mirror_alphas.md, line 33](../../findings/t397_linked_mirror_alphas.md?plain=1#L33), [findings/t397_linked_mirror_alphas.md, lines 55–66](../../findings/t397_linked_mirror_alphas.md?plain=1#L55-L66)
[^6]: [findings/t373_linked_mirror_search.md, lines 7–8](../../findings/t373_linked_mirror_search.md?plain=1#L7-L8), [findings/t373_linked_mirror_search.md, line 22](../../findings/t373_linked_mirror_search.md?plain=1#L22)
[^7]: [findings/t391_linked_mirror_well.md, line 3](../../findings/t391_linked_mirror_well.md?plain=1#L3)
[^8]: [findings/t397_linked_mirror_alphas.md, lines 55–66](../../findings/t397_linked_mirror_alphas.md?plain=1#L55-L66)
[^9]: [findings/linked_mirror_evidence.md, line 62](../../findings/linked_mirror_evidence.md?plain=1#L62), [findings/t340_qiu_centring.md, lines 23–25](../../findings/t340_qiu_centring.md?plain=1#L23-L25)
[^10]: [records/LAB_RECORD.md, line 1224](../../records/LAB_RECORD.md?plain=1#L1224), [findings/t340_qiu_centring.md, line 8](../../findings/t340_qiu_centring.md?plain=1#L8)
[^11]: [findings/linked_mirror_evidence.md, lines 13–26](../../findings/linked_mirror_evidence.md?plain=1#L13-L26)
[^12]: [records/LAB_RECORD.md, line 1228](../../records/LAB_RECORD.md?plain=1#L1228), [findings/t373_linked_mirror_search.md, lines 13–17](../../findings/t373_linked_mirror_search.md?plain=1#L13-L17)
[^13]: [findings/linked_mirror_evidence.md, lines 55–60](../../findings/linked_mirror_evidence.md?plain=1#L55-L60)
[^14]: [records/LAB_RECORD.md, line 1081](../../records/LAB_RECORD.md?plain=1#L1081)
[^15]: [findings/linked_mirror_evidence.md, lines 9–11](../../findings/linked_mirror_evidence.md?plain=1#L9-L11)
[^16]: [findings/linked_mirror_evidence.md, line 34](../../findings/linked_mirror_evidence.md?plain=1#L34)
[^17]: [findings/linked_mirror_evidence.md, line 40](../../findings/linked_mirror_evidence.md?plain=1#L40)
[^18]: [findings/linked_mirror_evidence.md, line 36](../../findings/linked_mirror_evidence.md?plain=1#L36)
[^19]: [findings/linked_mirror_evidence.md, line 42](../../findings/linked_mirror_evidence.md?plain=1#L42)
[^20]: [findings/t373_linked_mirror_search.md, lines 107–116](../../findings/t373_linked_mirror_search.md?plain=1#L107-L116)
[^21]: [findings/t373_linked_mirror_search.md, lines 52–53](../../findings/t373_linked_mirror_search.md?plain=1#L52-L53), [scripts/t373_linked_mirror_search.py, line 645](../../scripts/t373_linked_mirror_search.py?plain=1#L645), [findings/t373_linked_mirror_search.md, lines 152–154](../../findings/t373_linked_mirror_search.md?plain=1#L152-L154)
[^22]: [findings/t391_linked_mirror_well.md, lines 79–88](../../findings/t391_linked_mirror_well.md?plain=1#L79-L88)
[^23]: [findings/t391_linked_mirror_well.md, line 69](../../findings/t391_linked_mirror_well.md?plain=1#L69), [findings/t391_linked_mirror_well.md, line 100](../../findings/t391_linked_mirror_well.md?plain=1#L100), [findings/t397_linked_mirror_alphas.md, line 33](../../findings/t397_linked_mirror_alphas.md?plain=1#L33)
[^24]: [findings/t397_linked_mirror_alphas.md, line 7](../../findings/t397_linked_mirror_alphas.md?plain=1#L7), [findings/t397_linked_mirror_alphas.md, line 55](../../findings/t397_linked_mirror_alphas.md?plain=1#L55), [findings/t397_linked_mirror_alphas.md, line 70](../../findings/t397_linked_mirror_alphas.md?plain=1#L70)
[^25]: [findings/t397_linked_mirror_alphas.md, line 13](../../findings/t397_linked_mirror_alphas.md?plain=1#L13), [findings/t397_linked_mirror_alphas.md, lines 70–72](../../findings/t397_linked_mirror_alphas.md?plain=1#L70-L72), [findings/t397_linked_mirror_alphas.md, line 80](../../findings/t397_linked_mirror_alphas.md?plain=1#L80), [findings/t397_linked_mirror_alphas.md, line 95](../../findings/t397_linked_mirror_alphas.md?plain=1#L95)
[^26]: [findings/t340_qiu_centring.md, line 25](../../findings/t340_qiu_centring.md?plain=1#L25)
[^27]: [records/LAB_RECORD.md, line 368](../../records/LAB_RECORD.md?plain=1#L368)
[^28]: [findings/linked_mirror_evidence.md, lines 89–91](../../findings/linked_mirror_evidence.md?plain=1#L89-L91)
[^29]: [records/LAB_RECORD.md, line 370](../../records/LAB_RECORD.md?plain=1#L370)
[^30]: [findings/t251_short_mirror.md, line 49](../../findings/t251_short_mirror.md?plain=1#L49), [findings/t251_short_mirror.md, line 68](../../findings/t251_short_mirror.md?plain=1#L68)
[^31]: [findings/linked_mirror_evidence.md, lines 40–47](../../findings/linked_mirror_evidence.md?plain=1#L40-L47)
[^32]: [findings/t340_qiu_centring.md, lines 26–28](../../findings/t340_qiu_centring.md?plain=1#L26-L28)
[^33]: [findings/linked_mirror_evidence.md, line 11](../../findings/linked_mirror_evidence.md?plain=1#L11)
[^34]: [records/LAB_RECORD.md, line 483](../../records/LAB_RECORD.md?plain=1#L483)
[^35]: [findings/t373_linked_mirror_search.md, lines 40–45](../../findings/t373_linked_mirror_search.md?plain=1#L40-L45)
[^36]: [findings/t373_linked_mirror_search.md, lines 59–61](../../findings/t373_linked_mirror_search.md?plain=1#L59-L61), [scripts/t373_linked_mirror_search.py, lines 291–325](../../scripts/t373_linked_mirror_search.py?plain=1#L291-L325)
[^37]: [findings/t373_linked_mirror_search.md, lines 72–76](../../findings/t373_linked_mirror_search.md?plain=1#L72-L76)
[^38]: [findings/t373_linked_mirror_search.md, line 6](../../findings/t373_linked_mirror_search.md?plain=1#L6), [findings/t373_linked_mirror_search.md, lines 100–110](../../findings/t373_linked_mirror_search.md?plain=1#L100-L110)
[^39]: [records/LAB_RECORD.md, line 484](../../records/LAB_RECORD.md?plain=1#L484), [scripts/t373_linked_mirror_search.py, line 892](../../scripts/t373_linked_mirror_search.py?plain=1#L892)
[^40]: [findings/t373_linked_mirror_search.md, lines 7–8](../../findings/t373_linked_mirror_search.md?plain=1#L7-L8)
[^41]: [records/LAB_RECORD.md, line 484](../../records/LAB_RECORD.md?plain=1#L484)
[^42]: [findings/t391_linked_mirror_well.md, lines 50–59](../../findings/t391_linked_mirror_well.md?plain=1#L50-L59), [findings/t391_linked_mirror_well.md, lines 77–79](../../findings/t391_linked_mirror_well.md?plain=1#L77-L79)
[^43]: [findings/t391_linked_mirror_well.md, lines 65–71](../../findings/t391_linked_mirror_well.md?plain=1#L65-L71), [findings/t391_linked_mirror_well.md, lines 79–92](../../findings/t391_linked_mirror_well.md?plain=1#L79-L92)
[^44]: [findings/t396_well_replication.md, line 3](../../findings/t396_well_replication.md?plain=1#L3), [findings/t396_well_replication.md, line 18](../../findings/t396_well_replication.md?plain=1#L18), [findings/t396_well_replication.md, line 24](../../findings/t396_well_replication.md?plain=1#L24)
[^45]: [findings/t396_well_replication.md, lines 7–14](../../findings/t396_well_replication.md?plain=1#L7-L14), [findings/t396_well_replication.md, lines 54–60](../../findings/t396_well_replication.md?plain=1#L54-L60)
[^46]: [findings/t397_linked_mirror_alphas.md, lines 35–39](../../findings/t397_linked_mirror_alphas.md?plain=1#L35-L39), [findings/t397_linked_mirror_alphas.md, lines 47–51](../../findings/t397_linked_mirror_alphas.md?plain=1#L47-L51)
[^47]: [findings/t397_linked_mirror_alphas.md, lines 55–64](../../findings/t397_linked_mirror_alphas.md?plain=1#L55-L64)
[^48]: [findings/t397_linked_mirror_alphas.md, line 66](../../findings/t397_linked_mirror_alphas.md?plain=1#L66)
[^49]: [report/audit/evidence_for_release.md, line 345](../audit/evidence_for_release.md?plain=1#L345), [records/LAB_RECORD.md, line 483](../../records/LAB_RECORD.md?plain=1#L483)
[^50]: [findings/t373_linked_mirror_search.md, lines 59–61](../../findings/t373_linked_mirror_search.md?plain=1#L59-L61)
[^51]: [scripts/t373_linked_mirror_search.py, lines 291–325](../../scripts/t373_linked_mirror_search.py?plain=1#L291-L325)
[^52]: [findings/t391_linked_mirror_well.md, lines 11–12](../../findings/t391_linked_mirror_well.md?plain=1#L11-L12), [findings/t391_linked_mirror_well.md, lines 18–20](../../findings/t391_linked_mirror_well.md?plain=1#L18-L20)
[^53]: [findings/t396_well_replication.md, line 19](../../findings/t396_well_replication.md?plain=1#L19), [findings/t391_linked_mirror_well.md, lines 79–86](../../findings/t391_linked_mirror_well.md?plain=1#L79-L86)
[^54]: [findings/t340_qiu_centring.md, lines 31–36](../../findings/t340_qiu_centring.md?plain=1#L31-L36)
[^55]: [scripts/t340_qiu_centring.py, lines 100–108](../../scripts/t340_qiu_centring.py?plain=1#L100-L108), [findings/t340_qiu_centring.md, lines 53–64](../../findings/t340_qiu_centring.md?plain=1#L53-L64)
[^56]: [findings/t340_qiu_centring.md, line 14](../../findings/t340_qiu_centring.md?plain=1#L14)
[^57]: [report/killers.md, line 30](../killers.md?plain=1#L30)
[^58]: [findings/t373_linked_mirror_search.md, lines 144–145](../../findings/t373_linked_mirror_search.md?plain=1#L144-L145)
[^59]: [findings/t391_linked_mirror_well.md, line 98](../../findings/t391_linked_mirror_well.md?plain=1#L98)
[^60]: [findings/t373_linked_mirror_search.md, lines 152–160](../../findings/t373_linked_mirror_search.md?plain=1#L152-L160)
[^61]: [findings/t373_linked_mirror_search.md, lines 170–179](../../findings/t373_linked_mirror_search.md?plain=1#L170-L179)
[^62]: [findings/t373_linked_mirror_search.json, lines 24345–24368](../../findings/t373_linked_mirror_search.json?plain=1#L24345-L24368), [scripts/t373_linked_mirror_search.py, lines 1043–1049](../../scripts/t373_linked_mirror_search.py?plain=1#L1043-L1049), [findings/t373_linked_mirror_search.json, lines 23993–24052](../../findings/t373_linked_mirror_search.json?plain=1#L23993-L24052)
[^63]: [findings/t373_linked_mirror_search.md, line 181](../../findings/t373_linked_mirror_search.md?plain=1#L181), [findings/t391_linked_mirror_well.md, line 55](../../findings/t391_linked_mirror_well.md?plain=1#L55)
[^64]: [findings/t373_linked_mirror_search.md, line 147](../../findings/t373_linked_mirror_search.md?plain=1#L147), [findings/t373_linked_mirror_search.md, line 179](../../findings/t373_linked_mirror_search.md?plain=1#L179)
[^65]: [findings/t373_linked_mirror_search.json, lines 23159–23173](../../findings/t373_linked_mirror_search.json?plain=1#L23159-L23173), [scripts/t373_linked_mirror_search.py, line 923](../../scripts/t373_linked_mirror_search.py?plain=1#L923), [scripts/t373_linked_mirror_search.py, line 1130](../../scripts/t373_linked_mirror_search.py?plain=1#L1130)
[^66]: [findings/t373_linked_mirror_search.md, line 9](../../findings/t373_linked_mirror_search.md?plain=1#L9), [findings/t373_linked_mirror_search.md, lines 182–192](../../findings/t373_linked_mirror_search.md?plain=1#L182-L192)
[^67]: [findings/t396_well_replication.md, line 3](../../findings/t396_well_replication.md?plain=1#L3), [findings/t396_well_replication.md, line 24](../../findings/t396_well_replication.md?plain=1#L24)
[^68]: [findings/t396_well_replication.md, lines 9–14](../../findings/t396_well_replication.md?plain=1#L9-L14), [findings/t396_well_replication.md, lines 80–82](../../findings/t396_well_replication.md?plain=1#L80-L82)
[^69]: [findings/t397_linked_mirror_alphas.md, line 14](../../findings/t397_linked_mirror_alphas.md?plain=1#L14), [findings/t397_linked_mirror_alphas.md, line 66](../../findings/t397_linked_mirror_alphas.md?plain=1#L66)
[^70]: [findings/t397_linked_mirror_alphas.md, lines 57–66](../../findings/t397_linked_mirror_alphas.md?plain=1#L57-L66)
[^71]: [findings/t397_linked_mirror_alphas.md, line 55](../../findings/t397_linked_mirror_alphas.md?plain=1#L55), [findings/t397_linked_mirror_alphas.md, line 70](../../findings/t397_linked_mirror_alphas.md?plain=1#L70), [records/LAB_RECORD.md, line 1245](../../records/LAB_RECORD.md?plain=1#L1245)
[^72]: [findings/t340_qiu_centring.md, lines 14–15](../../findings/t340_qiu_centring.md?plain=1#L14-L15)
[^73]: [findings/linked_mirror_evidence.md, line 49](../../findings/linked_mirror_evidence.md?plain=1#L49)
[^74]: [findings/t391_linked_mirror_well.md, lines 11–12](../../findings/t391_linked_mirror_well.md?plain=1#L11-L12), [findings/t397_linked_mirror_alphas.md, line 33](../../findings/t397_linked_mirror_alphas.md?plain=1#L33), [findings/t397_linked_mirror_alphas.md, line 66](../../findings/t397_linked_mirror_alphas.md?plain=1#L66)
[^75]: [findings/t391_linked_mirror_well.md, line 98](../../findings/t391_linked_mirror_well.md?plain=1#L98), [records/LAB_RECORD.md, line 1242](../../records/LAB_RECORD.md?plain=1#L1242), [records/LAB_RECORD.md, line 1245](../../records/LAB_RECORD.md?plain=1#L1245)
[^76]: [findings/linked_mirror_evidence.md, lines 95–103](../../findings/linked_mirror_evidence.md?plain=1#L95-L103), [findings/t251_short_mirror.md, lines 57–60](../../findings/t251_short_mirror.md?plain=1#L57-L60), [findings/t251_short_mirror.md, lines 74–77](../../findings/t251_short_mirror.md?plain=1#L74-L77), [findings/linked_mirror_evidence.md, lines 42–47](../../findings/linked_mirror_evidence.md?plain=1#L42-L47)
[^77]: [records/LAB_RECORD.md, line 390](../../records/LAB_RECORD.md?plain=1#L390)
[^78]: [records/LAB_RECORD.md, line 395](../../records/LAB_RECORD.md?plain=1#L395), [findings/t282_pump.md, lines 1–16](../../findings/t282_pump.md?plain=1#L1-L16)
[^79]: [records/LAB_RECORD.md, lines 370–375](../../records/LAB_RECORD.md?plain=1#L370-L375)
[^80]: [findings/t340_qiu_centring.md, line 7](../../findings/t340_qiu_centring.md?plain=1#L7)
[^81]: [findings/t373_linked_mirror_search.md, lines 245–252](../../findings/t373_linked_mirror_search.md?plain=1#L245-L252)
[^82]: [findings/t391_linked_mirror_well.md, line 3](../../findings/t391_linked_mirror_well.md?plain=1#L3), [findings/t391_linked_mirror_well.md, line 98](../../findings/t391_linked_mirror_well.md?plain=1#L98), [findings/t396_well_replication.md, line 80](../../findings/t396_well_replication.md?plain=1#L80)
[^83]: [findings/t373_linked_mirror_search.md, line 257](../../findings/t373_linked_mirror_search.md?plain=1#L257)
[^84]: [findings/t373_linked_mirror_search.md, lines 257–260](../../findings/t373_linked_mirror_search.md?plain=1#L257-L260), [findings/t373_linked_mirror_search.md, line 192](../../findings/t373_linked_mirror_search.md?plain=1#L192)
[^85]: [records/LAB_RECORD.md, line 483](../../records/LAB_RECORD.md?plain=1#L483), [findings/t373_linked_mirror_search.md, lines 40–45](../../findings/t373_linked_mirror_search.md?plain=1#L40-L45)
[^86]: [records/LAB_RECORD.md, line 1237](../../records/LAB_RECORD.md?plain=1#L1237), [records/LAB_RECORD.md, line 1242](../../records/LAB_RECORD.md?plain=1#L1242), [records/LAB_RECORD.md, line 1245](../../records/LAB_RECORD.md?plain=1#L1245)
[^87]: [findings/t391_linked_mirror_well.md, line 3](../../findings/t391_linked_mirror_well.md?plain=1#L3), [findings/t391_linked_mirror_well.md, lines 5–14](../../findings/t391_linked_mirror_well.md?plain=1#L5-L14), [findings/t396_well_replication.md, line 5](../../findings/t396_well_replication.md?plain=1#L5), [findings/t396_well_replication.md, lines 50–61](../../findings/t396_well_replication.md?plain=1#L50-L61), [findings/t397_linked_mirror_alphas.md, line 3](../../findings/t397_linked_mirror_alphas.md?plain=1#L3), [findings/t397_linked_mirror_alphas.md, lines 5–13](../../findings/t397_linked_mirror_alphas.md?plain=1#L5-L13)
[^88]: [findings/linked_mirror_evidence.md, line 51](../../findings/linked_mirror_evidence.md?plain=1#L51)
[^89]: [findings/t373_linked_mirror_search.md, lines 224–238](../../findings/t373_linked_mirror_search.md?plain=1#L224-L238)
[^90]: [findings/t373_linked_mirror_search.md, lines 156–167](../../findings/t373_linked_mirror_search.md?plain=1#L156-L167)
[^91]: [findings/t391_linked_mirror_well.md, line 106](../../findings/t391_linked_mirror_well.md?plain=1#L106), [findings/t391_linked_mirror_well.md, line 112](../../findings/t391_linked_mirror_well.md?plain=1#L112)
[^92]: [findings/t396_well_replication.md, line 76](../../findings/t396_well_replication.md?plain=1#L76), [findings/t396_well_replication.md, line 82](../../findings/t396_well_replication.md?plain=1#L82)
[^93]: [findings/t397_linked_mirror_alphas.md, line 109](../../findings/t397_linked_mirror_alphas.md?plain=1#L109)
