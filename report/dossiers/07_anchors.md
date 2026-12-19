# What could hold a mirror plasma against a sideways displacement?

> **Fuel** · Deuterium and tritium[^1]\
> **Geometry** · Pumped mirror ends, a compensated return and separate plain tandem proposals[^2]\
> **Operating point** · Pumped end at 3 T,[^3] wave power target 100 MW[^4]\
> **Last decision** · We held the plain tandem wall and beam calculations behind helium removal (D54).[^5] We closed the plain tandem after the purge missed the power limit (D58)[^6]\
> **Status** · Conditional

## In plain words

We tested wave forces and mechanical stabilisers as anchors for the mirror plasma. Including electron motion flipped the wave force from restoring to destabilising in all 106 rising-wave cases tested,[^7] while falling waves require a resonator whose quality factor remains unproved, and the plain tandem's wall and beam proposals remain conditional on solving helium removal.[^8]

A magnetic mirror can stop ions escaping out the ends and still let the whole plasma column slip sideways. Neighbouring tubes of plasma can swap places with little bending of the magnetic field; wherever plasma pressure and magnetic curvature favour that swap, a small sideways nudge grows. An anchor's job is to push the displaced column back to the centre.

A standing radio wave looked promising because it can exert a steady force right where the column needs support. Early checks followed only the ions. Once we included the electrons, every promising wave that grew stronger toward the edge pushed the wrong way. Waves that weakened toward the edge could still push inward. They needed very low energy leakage from the cavity to meet the power budget.

The underlying mechanical question is what stays fixed when the column shifts. A wave pattern or pressure well that rides along with the plasma can exert a strong local force and still provide little centring.

## Design

We measure a plasma's tendency to slip sideways using the pressure-weighted curvature integral (in joules): its sign tells whether the assumed pressure profile helps restore or amplify a displacement,[^9] with a negative value adding to the destabilising drive.[^9] Any stabiliser must supply restoring work on that same equilibrium. Our open-end wave screen uses the pumped mirror end,[^10] while the closed-loop screen uses the compensated return.[^11] A "flute" is a sideways distortion stretching along the magnetic field. The plain tandem still lacks its own stability calculation. In the wave screen, we prescribe how wave intensity varies with radius and compute the cycle-averaged force; the external quality factor measures how slowly stored wave energy leaks out of the cavity.

## Variant cards

### Rising-intensity radio wave · Rejected

In this proposal, a standing wave grows stronger toward the plasma edge. Its oscillating electric field drives small particle jiggles that average over a cycle into a steady force, depending on the intensity gradient and the sense of field rotation. Linear polarisation nearly cancels the electron contribution,[^12] but the propagating wave is actually elliptically polarised. With the real polarisation included, the normalised overlap on the previously passing cases sits between −18.5 and −0.43.[^13] That wrong sign rules out these rising profiles before antenna efficiency or power supply limits even come into play.

### Falling wave · Conditional

At frequencies between the tritium and deuterium cyclotron resonances, a wave strongest inside the column can push back against a displacement. The best compensated-return case needs a peak electric field of 0.18 MV/m[^14] and has a calculated slip loss of only 8.3 MW[^15] — frictional heating caused when the wave drives different particle species at different velocities.[^16] With slip loss small, leakage of stored wave energy sets a demanding quality factor. Worse, the calculation simply imposes a steep intensity drop at the edge; a proposed cavity has to create that profile and hold it fixed relative to the conducting wall while the plasma shifts sideways.

### Mechanical anchors and rotation · Parked

A spindle cusp puts plasma into favourable magnetic curvature beyond the throat, but our hand estimate finds only 1.1–2.1 m³ of useful volume,[^17] and its weak connection leaves the add-on short; replacing the whole end would require a fresh confinement calculation. Local magnetic feedback — sensors and phased actuators beside the unstable zone — remains an unbuilt hypothesis.[^18] For the separate curved return, a shaped magnetic well and a sheared rotating rim were proposed,[^19] but the rotation calculation left that return parked on stability grounds.

### Conducting wall · Held hypothesis

When the plasma shifts sideways, it induces eddy currents in a nearby conducting wall that oppose the change in magnetic flux. Bringing the wall closer strengthens that restoring push, but it squeezes the clearance needed by fast particles: in our rigid-shift hand check, the available gap was 0.427 m against 0.432 m for twice the alpha gyroradius.[^20] The two proposals cover a rigid column shift and higher modes that deform the column's cross-section,[^20] so the second also needs stability against ripples around the circumference. A rigid-shift calculation can test the lowest mode first, while steady operation requires calculating how long current takes to diffuse through the proposed wall and checking those higher modes.

### Beam pressure · Held hypotheses

Three beam-pressure layouts — the round double crest, symmetric quadrupole, and opposed lobes — place beam turning points in regions of favourable curvature.[^21] The round plug has two density peaks either side of a dip.[^22] The symmetric design pairs quadrupoles at the plug midplane.[^23] The lobes reverse the field gradient across the turning zone so the tube becomes round again.[^24] On the double crest, a hand check showed that just an 18% drop in turning stress (the pressure where beam ions reverse) uses up the entire remaining margin after the inlet,[^21] so finite angular spread in the beam matters. The quadrupole and opposed-lobe layouts also need a smooth transition back to the round central column. Pressure through that transition, clearance for displaced orbits, and restoring work along every transverse axis all belong in the same viability check.

### Fast pressure · Open hypothesis

Fast fusion alphas could precess around the axis quickly enough that their pressure distribution stays behind when the fuel column shifts. Our hand check gives a precession rate of about 49,000 s⁻¹ with the proposed edge gradient already included[^25] at 1 MeV when all energy is perpendicular to the field,[^26] which must be compared against the instability growth rate on the same machine. The proposed test tracks mobile fast particles between the two limits of a fixed pressure shell and pressure moving rigidly with the fuel. One catch: any scheme that removes fast helium for another purpose will also drain part of the inventory credited here.

### Self-driven wave · Open hypothesis

A self-driven wave would tap fusion-alpha energy to maintain a standing wave anchored to the wall. Our hand estimate requires at least 16.3% overlap with the gain region at an external quality factor of 200,000 with no extra damping,[^27] whereas the ideal screen grants full overlap. A real mode must also avoid losing its drive to resonant fuel, carry positive energy, and deliver enough restoring force during a displacement. Because the plain tandem's restoring requirement is still uncalculated, the stored-energy ceiling alone leaves this option open.

### Flute saturation · Open hypothesis

Applying an electrical edge bias might let a growing flute saturate at a tolerable amplitude. The estimated differential current is 208 A at a power cost of 4.2 MW.[^28] That modest power figure can be misleading, because the current must charge the plasma's effective capacitance as fast as the disturbance grows. The proposed nonlinear calculation would compare biased and freely growing columns, measuring both displacement and cross-field heat loss.[^29] Failing to stop linear growth by itself leaves saturation open.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-300|Can the pumped end stabilise itself?|Curvature quadrature, remove beam pressure|The switch removes the separate beam term but leaves some beam pressure in the warm population.[^30] −3.80 MJ per end, still −2.20 MJ after full beam removal or −2.12 MJ with the warm tail left by the beam switch.[^9]|Computed|Preliminary|
|T-315|Can an inline cell help the return?|Pressure on a proposed turning orbit|At 4.2 T the contribution is about −0.007 MJ per MJ stored, worsening instability.[^31]|Hand estimate|Unchecked, adverse|
|T-320|Can a spindle cusp act through the throat?|Connected pressure at uniform temperature|Replacing the end requires 4.66 MJ and adding a cusp to the existing end requires 15.2 MJ.[^32] About 1 MJ against 4.66 or 15.2 MJ.[^33]|Hand estimate|Unchecked, add-on rejected|
|T-321|Does counter-rotation stabilise the return?|Incompressible cylindrical mode calculation|No stable spectrum through 421 kV.[^34]|Computed|Deterministic surrogate, return parked D49|
|T-346, T-349|Which intensity gradient restores?|Hot wave polarisation, ion and electron forces, grid comparison|Only falling intensity profiles survived conditionally[^35]|Computed|Sign verified, survivors preliminary|
|T-363|Can fusion alphas drive the wave?|Ideal overlap at the deuterium resonance|The deuterium resonance has angular frequency 6.0 × 10⁷ radians per second.[^36] Multiplying the assumed 100 MW wall-loss cap by the external quality factor of 200,000 gives the 20 TW limit on angular frequency times stored energy.[^37] This allows ≤0.33 MJ stored.[^36]|Computed bound|Open hypothesis|
|T-363|Can edge bias hold a growing displacement?|Differential sheath current charging the plasma|This is the fastest growth the bias current could oppose, and the actual growth rate remains unknown.[^38] At 20 kV the ideal limit is 41 s⁻¹, to be compared with the disturbance growth rate.[^39]|Computed bound|Open hypothesis|

**Wave direction.** Zero of 106 rising-wave cases kept a restoring sign. Out of 28 falling-wave cases with the right sign, 18 passed the power and motion screen conditionally,[^7] and checking phase alignment kept the exact same 18 rows.[^40]

## What stopped it

**Killer 2, interchange**.[^41] At 30 keV, the remote electron connection has a uniform-fill ceiling of 0.179 MJ and delivers only 0.076 MJ on the prescribed pumped-end profile,[^42] whereas this measure needs four times the magnitude of the adverse curvature integral — 15.2 MJ.[^43] Even orbit weighting left −3.74 MJ per end.[^9] On the curved return, strong local shear still left growing global modes.[^34] The plain tandem's own restoring requirement remains unmeasured.[^36]

**Killer 13, wave force**.[^44] At an external quality factor of 10⁶, the best imposed falling wave still needed 126 MW.[^4] Holding input to 100 MW demands a quality factor of at least 1,284,284 on the closed return or 3.56 × 10⁶ on the open end[^45] — cavity performance that neither machine has demonstrated. How the wave field responds when the column actually moves also remains unresolved.[^46]

## What would reopen it

Once selective helium removal is solved, the next step is to compute both free and conducting-wall displacements on the plain tandem's pressure profile and integrate beam pressure through both end transitions.[^47] Only a layout that clears that hurdle earns higher-mode and radial-loss checks.[^21] For radio-wave anchors, reopening requires demonstrating net restoring work with the wave tied to a real physical boundary and external losses included.[^44] Edge-bias saturation requires a driven nonlinear calculation alongside a zero-bias control.[^29]

## Corrections along the way

- Elliptical wave polarisation introduced an electron displacement force that the ion-only sum missed (T-346, T-349), reversing the rising and falling classifications.[^48]
- The higher-mode conducting-wall proposal uses the field inside the plasma.[^49] We divide plasma pressure by the sum of plasma pressure and internal magnetic pressure.[^50] Treating the field as a vacuum field changes that fraction.[^20]
- Under the proposed edge gradient, the hand estimate of fast-helium precession fell by about a factor of 4.[^26]
- Edge bias must use the differential current available for a voltage change; crediting the entire exhaust current overstated control.[^28]
- The alpha-driven mode carries its own stored-energy ceiling, so a loss estimate borrowed from a different mode cannot decide it.[^27]

## Trace

T-300, T-315, T-320–321, T-346, T-349, T-363. D49, D54, D58, R204, R207. C18-04, C19-02, C19-04, C19-12, C19-22 and C19-24.[^51] Drivers scripts/t300_veto_check.py, scripts/t321_shear_spectrum.py, scripts/t346_rf_anchor.py and scripts/t363_council19_screens.py. See the compensated bends dossier for the return geometry.

[^1]: [findings/t346_rf_anchor.md, line 1](../../findings/t346_rf_anchor.md?plain=1#L1)
[^2]: [scripts/t346_rf_anchor.py, line 8](../../scripts/t346_rf_anchor.py?plain=1#L8), [scripts/t346_rf_anchor.py, line 9](../../scripts/t346_rf_anchor.py?plain=1#L9), [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^3]: [findings/t300_veto_check.md, line 3](../../findings/t300_veto_check.md?plain=1#L3)
[^4]: [findings/t346_rf_anchor.md, line 8](../../findings/t346_rf_anchor.md?plain=1#L8)
[^5]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^6]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^7]: [records/LAB_RECORD.md, line 460](../../records/LAB_RECORD.md?plain=1#L460)
[^8]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^9]: [findings/t300_veto_check.md, line 14](../../findings/t300_veto_check.md?plain=1#L14)
[^10]: [scripts/t346_rf_anchor.py, line 8](../../scripts/t346_rf_anchor.py?plain=1#L8)
[^11]: [scripts/t346_rf_anchor.py, line 9](../../scripts/t346_rf_anchor.py?plain=1#L9)
[^12]: [findings/t346_rf_anchor.md, line 21](../../findings/t346_rf_anchor.md?plain=1#L21)
[^13]: [findings/t346_rf_anchor.md, line 4](../../findings/t346_rf_anchor.md?plain=1#L4)
[^14]: [findings/t346_rf_anchor.md, line 10](../../findings/t346_rf_anchor.md?plain=1#L10)
[^15]: [findings/t346_rf_anchor.md, line 11](../../findings/t346_rf_anchor.md?plain=1#L11)
[^16]: [scripts/t346_rf_anchor.py, lines 222–223](../../scripts/t346_rf_anchor.py?plain=1#L222-L223)
[^17]: [records/LAB_RECORD.md, line 433](../../records/LAB_RECORD.md?plain=1#L433)
[^18]: [notes/t320_open_end_ideas.md, line 106](../../notes/t320_open_end_ideas.md?plain=1#L106)
[^19]: [notes/t315_return_stability.md, line 3](../../notes/t315_return_stability.md?plain=1#L3), [notes/t315_return_stability.md, line 62](../../notes/t315_return_stability.md?plain=1#L62)
[^20]: [report/audit/evidence_for_release.md, line 8](../audit/evidence_for_release.md?plain=1#L8)
[^21]: [report/audit/evidence_for_release.md, line 9](../audit/evidence_for_release.md?plain=1#L9)
[^22]: [report/audit/evidence_for_release.md, line 338](../audit/evidence_for_release.md?plain=1#L338)
[^23]: [report/audit/evidence_for_release.md, line 339](../audit/evidence_for_release.md?plain=1#L339)
[^24]: [report/audit/evidence_for_release.md, line 340](../audit/evidence_for_release.md?plain=1#L340)
[^25]: [notes/council19_kill_round.md, line 113](../../notes/council19_kill_round.md?plain=1#L113)
[^26]: [report/audit/evidence_for_release.md, line 10](../audit/evidence_for_release.md?plain=1#L10)
[^27]: [report/audit/evidence_for_release.md, line 11](../audit/evidence_for_release.md?plain=1#L11)
[^28]: [findings/t363_council19_screens.md, line 185](../../findings/t363_council19_screens.md?plain=1#L185)
[^29]: [report/audit/evidence_for_release.md, line 12](../audit/evidence_for_release.md?plain=1#L12)
[^30]: [findings/t300_veto_check.md, line 14](../../findings/t300_veto_check.md?plain=1#L14), [findings/t300_veto_check.md, line 138](../../findings/t300_veto_check.md?plain=1#L138)
[^31]: [notes/t315_return_stability.md, line 61](../../notes/t315_return_stability.md?plain=1#L61)
[^32]: [notes/t320_open_end_ideas.md, line 45](../../notes/t320_open_end_ideas.md?plain=1#L45)
[^33]: [notes/t320_open_end_ideas.md, line 9](../../notes/t320_open_end_ideas.md?plain=1#L9)
[^34]: [records/LAB_RECORD.md, line 434](../../records/LAB_RECORD.md?plain=1#L434)
[^35]: [records/LAB_RECORD.md, line 460](../../records/LAB_RECORD.md?plain=1#L460), [records/LAB_RECORD.md, line 498](../../records/LAB_RECORD.md?plain=1#L498)
[^36]: [findings/t363_council19_screens.md, line 197](../../findings/t363_council19_screens.md?plain=1#L197)
[^37]: [report/audit/evidence_for_release.md, line 341](../audit/evidence_for_release.md?plain=1#L341)
[^38]: [findings/t363_council19_screens.md, line 35](../../findings/t363_council19_screens.md?plain=1#L35), [findings/t363_council19_screens.md, line 187](../../findings/t363_council19_screens.md?plain=1#L187)
[^39]: [findings/t363_council19_screens.md, line 187](../../findings/t363_council19_screens.md?plain=1#L187)
[^40]: [records/LAB_RECORD.md, line 498](../../records/LAB_RECORD.md?plain=1#L498)
[^41]: [report/killers.md, line 30](../killers.md?plain=1#L30)
[^42]: [findings/t300_veto_check.md, line 106](../../findings/t300_veto_check.md?plain=1#L106), [findings/t300_veto_check.md, line 108](../../findings/t300_veto_check.md?plain=1#L108), [findings/t300_veto_check.md, line 109](../../findings/t300_veto_check.md?plain=1#L109)
[^43]: [findings/t300_veto_check.md, line 110](../../findings/t300_veto_check.md?plain=1#L110)
[^44]: [report/killers.md, line 37](../killers.md?plain=1#L37), [report/killers.md, line 282](../killers.md?plain=1#L282)
[^45]: [findings/t346_rf_anchor.md, line 237](../../findings/t346_rf_anchor.md?plain=1#L237)
[^46]: [records/LAB_RECORD.md, line 457](../../records/LAB_RECORD.md?plain=1#L457)
[^47]: [report/audit/evidence_for_release.md, line 8](../audit/evidence_for_release.md?plain=1#L8), [report/audit/evidence_for_release.md, line 9](../audit/evidence_for_release.md?plain=1#L9)
[^48]: [findings/t346_rf_anchor.md, line 23](../../findings/t346_rf_anchor.md?plain=1#L23), [findings/t346_rf_anchor.md, line 24](../../findings/t346_rf_anchor.md?plain=1#L24)
[^49]: [notes/council19_kill_round.md, line 97](../../notes/council19_kill_round.md?plain=1#L97)
[^50]: [scripts/t350_plant_ledger.py, lines 173–178](../../scripts/t350_plant_ledger.py?plain=1#L173-L178)
[^51]: [report/audit/evidence_for_release.md, line 295](../audit/evidence_for_release.md?plain=1#L295)
