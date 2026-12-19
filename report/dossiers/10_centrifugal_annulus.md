# Can a spinning annulus hold the fuel and pay for helium removal?

> **Fuel** · Unpolarised deuterium and tritium\
> **Geometry** · Hollow rotating mirror with stationary feed\
> **Operating point** · 300 m cell at 3 T, 25 T neck, inner radius 2.50 m, outer radius 2.992 m[^1]\
> **Last decision** · We closed the static wiggler (D53).[^2] Stationary feed remains parked under D48.[^3] Batch exchange and wave torque remain unscheduled hypotheses.[^4]\
> **Status** · Parked

## In plain words

Spinning a hollow ring of plasma pushes ions outward, away from the narrow exit at each end of a magnetic mirror. The catch is helium removal: in our calculations, an ordinary helium collector swept up so much fuel along with the ash that spinning up the replacement fuel took far more power than the machine could afford. Stationary feed therefore remains parked, and the batch-exchange and wave-drive proposals have only been tested against ideal bounds.[^5]

When a plasma ring spins, centrifugal force keeps the ions at large radius. To leak out through the narrow magnetic neck at either end, an ion has to climb inward against that force, which costs energy and helps trap the fuel. Keeping the centre hollow removes the easy escape route along the axis, where rotation offers almost no barrier.

The helium collector breaks that tidy picture. Fusion fuel reaches the same collecting surface as the helium ash. Every load of spinning fuel lost there must be replaced from a stationary supply and accelerated back up to speed. Even at the cheapest viable position, an ordinary collector demanded far more drive power than the budget allowed.

A selective exhaust would still need an electrical circuit to maintain the voltage that drives the spin. Fusion-born helium (alpha particles) could in principle supply some of that work. Direct charging by escaping alphas fell short, and the proposed wave drive still has to tell helium apart from deuterium.

## Design

A radial electric field across the axial magnetic field sets the plasma spinning together. At a given angular speed, an ion’s rotational energy scales with its mass and the square of its radius, whereas the electric potential along the tube acts according to its charge. Deuterium, tritium, helium and electrons therefore each need their own escape calculation.

We varied the inner-edge deuterium rotation energy from 220 to 360 keV[^1] and moved the absorbing surface along the magnetic field to find where helium could escape fast enough. Our favourable model assumes that fuel hitting that surface can return to the plasma; an ordinary collector absorbs every ion on first contact. The torque balance tracks the angular momentum carried out in the exhaust, and the electrode currents must balance across both ends.[^3]

## Variant cards

### Centrifugal annulus · Stationary feed parked

Keeping an open bore down the centre of the mirror excludes the slowest-spinning material from the fuel volume, though it forces a wide bore even at the narrow neck. The inner radius alone was 2.50 m in the central cell.[^1] Even with a perfect fuel-retaining filter and the fuel-lifetime requirement applied, the favourable minimum drive power was 146.5 MW.[^6] That number prices torque only under those idealised exhaust assumptions; it leaves the filter, radial force balance and electron return circuit still to be designed together.

### Rotor charging · Hypotheses failed

Escaping alpha particles can charge the rotor, but they push in both directions. An alpha climbing the radial voltage transfers energy to the bias supply, while one born heading the other way drops toward the inner wall and takes energy back. We counted both directions in one calculation and tested a grounded outer wall alone in a second. At a 0.49 m gap and 3 T field, the grounded outer wall collected 15.3% of alpha births and delivered 47.1 MW.[^7] Lowering the field improved collection, yet removed a substantial part of the alpha heating supply, and the low-field torque requirement was never priced.[^8]

### Pure toroidal rotation · Hypothesis rejected by hand

In a separate comparison of rotation as a confinement scheme, the magnetic field runs around a doughnut (a torus) and the electric drift carries particles around its small cross-section to average out vertical drift. Plasma pressure still tries to expand the ring outward. Without a toroidal electric current, the electric field along the major radius needed to hold the ring overwhelms the field that keeps orbits closed. We applied [Ochs2017, Appendix A, Eqs. A2–4] to minor and major radii of 0.5 and 3 m, a pressure of 0.961 MPa and an electric field of 7.5 MV/m. The unchecked hand estimate gave a field ratio of 322, dropping only to 161 at half pressure.[^9] This force-balance check applies to the stated current-free geometry and comes before any particle tracing.

### Static wiggler · Hypothesis failed

A rotating ion sees a stationary multipole magnet (a ring of alternating poles) as an oscillating field, and this proposal uses the resulting average force as an end barrier. We tested quadrupole and hexapole fields (orders 2 and 3) at 0.5 and 1 MV,[^10] where the voltage sets the radial potential driving rotation.[^11] The estimated edge barrier was only 1–2.4 keV and vanished on the axis, while ions gained 7–70 keV along the field in the expanding end section.[^12] Full orbit calculations confirmed the failure for these launches: by the time ions reach the proposed barrier in the expansion region, they have already gained speed along the field.

### Batch swap · Hypothesis open

A batch swap would replace the entire rotating plasma before helium builds up, transferring the stored spin to the incoming fill. Assuming 95% spin-exchange efficiency, the estimated power cost was 252 MW for a 9.98 s batch and 278 MW for an 8.17 s batch.[^13] Even with favourable expansion work, the shorter cycle exceeds the power allowance at that efficiency, and dumping the fuel gives up the original residence-time requirement. This ideal exchange bound leaves switching losses and the changing moment of inertia during transfer unresolved.[^14]

### Alpha torque · Hypothesis open

We proposed a wave travelling against the plasma rotation to push positive charge outward as fast helium gives up energy. What matters is the net work delivered to the rotor after the fuel ions interact with the same wave. The proposed test compares accessible net work against the ideal 146.5 MW requirement.[^6] Our first screen assumed that only half the energy a wave extracts from helium reaches the rotor as useful work, so it asked for twice that—293 MW—from the sideways motion of newborn helium.[^15] The test includes a control with zero azimuthal wave number (no wave torque). Counting all of the alphas’ transverse energy assumes the wave misses the deuterium resonance completely; neither that selectivity nor the electrical return path has been shown.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-313|Is even ideal rotation too expensive?|Extrapolated lifetimes, checked against a coincident mirror|Minimum 126.6 MW with ideal selection.[^16]|Computed estimate|Preliminary, favourable case only|
|T-316|Do the lifetimes hold and what hits an ordinary collector?|Scattering paths, alternative electron baths, matched absorbing surfaces|Even the cheapest viable helium collection position exceeded the drive budget[^17]|Computed|Final in model, ordinary face rejected|
|T-317|Can the bias be supplied?|Signed current paths and leakage allowance|7.4–9.5 MV at the neck, with 6–18 A extra leakage consuming the margin.[^18]|Hand|Unchecked, circuit missing|
|T-320|Could charge tagging (making helium singly charged) provide a filter?|Open-throat transit versus stripping (losing the remaining electron)|On the 180 kV tandem end, a 45 keV tagged ion needs at least 7–14 µs for 10–20 m.[^19] Estimated singly charged lifetime 11 µs.[^20]|Hand|Unchecked, axial scheme rejected on a different host[^20]|
|T-355|Can alpha orbits charge the rotor?|Exact turning points checked against particle integration|Signed charging ≤21.6 MW against 126 MW.[^21]|Computed|Verified control, preliminary failure|
|Separate torus|Can poloidal rotation (around the minor cross-section) hold a pure toroidal configuration?|Radial force balance at zero toroidal current|Required field ratio 322 against ≪1 in the lab example.[^9]|Hand|Hypothesis fails as drawn|
|T-357|Can a stationary ripple reflect the fuel?|Full orbits, alternative launches and potentials, step halving|No reflections among 2,000 ions per fuel case, upper 95% bound 0.15% against 99% required.[^22]|Computed|Verified for tested ensemble, failed|
|T-363|Could a batch exchange or wave supply enough work?|Ideal exchange and perpendicular energy bounds|Holding 40 MW in reserve from the 300 MW ceiling[^23] leaves the 260 MW batch limit.[^24] The test assumes perfect spin exchange for these estimates, with cycles of 9.98 and 8.17 s respectively.[^14] Both ideal batch costs (209 / 224 MW) fell below 260 MW and the wave reservoir (398 MW) exceeded 293 MW.[^25]|Computed bounds|Verified arithmetic, preliminary hypotheses only|

**Ordinary collector.** Calculated helium lifetimes were 0.95–1.13 times the estimate.[^26] At the cheapest position that collected enough helium in each case, an ordinary collector required 1,563 to 5,024 MW of drive power.[^27]

## What stopped it

**Killers 5 and 6, ash inventory and current cost**.[^28] To keep the helium ash fraction down to 5%,[^29] the collector has to reach into the fuel distribution. At a rotation energy of 260 keV and an electron temperature of 24 keV, it intercepts 5,233 A of deuterium and 340 A of tritium in total currents.[^30] Keeping fuel in the cell for 78 s requires rejecting 99.81% of the extra fuel intercepted beyond unavoidable neck losses.[^31] Even the lowest ordinary-collector power exceeds the absolute 300 MW allowance.[^23]

**Killer 12, species overlap**.[^32] A wave that can exchange angular momentum with alpha particles can also couple to deuterium. Dividing wave absorption in proportion to perpendicular pressure leaves only 250 MW, short by a factor of 1.17.[^33]

**Local blockers without a numbered killer.** The high-voltage bias has no specified return circuit. Estimated electron escape at the throat exceeds the required current by 29–177 times.[^3] At the estimated 7.4–9.5 MV bias, just 6–18 A of extra leakage would eat the remaining power allowance.[^3] Separately, the pure toroidal proposal lacks hoop balance (the force opposing outward ring expansion), and the static wiggler barrier is too shallow for the parallel energy ions gain on approach.

## What would reopen it

Reopening stationary feed (D48) requires a specified ash filter or wave exhaust that rejects at least 98.5% of fuel and returns angular momentum, paired with a closed bias circuit through both ends and an identified power source.[^3] Rejection must be checked at the chosen operating point. The batch proposal needs a full cycle balance that includes the temporary loss of the centrifugal barrier during transfer, and the wave proposal needs a net work calculation after fuel absorption and orbit losses.[^4]

## Corrections along the way

- With a perfect filter (T-313, T-316, D48), the updated minimum drive power was 126.4 MW, but deuterium lasted only 36.2 s. We took 78 s from the mirror calculation as the minimum lifetime for each fuel species.[^34] This raised the minimum to 146.5 MW.[^35] Applying that figure to stationary feed assumed a perfect collector and left the bias supply unspecified.[^3]
- The broad lifetime agreement (T-316, D48) needs a species qualification: resolved tritium lifetimes reached 1.48 times the estimate.[^36]
- Counting outward climbs alone (T-355) overstates signed rotor charging because inward-moving alphas take energy back; the grounded outer wall is a separate boundary condition.[^37]
- The batch-exchange and wave checks (T-363) established ideal bounds only. The proposed calculations of batch switching[^38] and net wave work[^39] were never run.[^4]

## Trace

T-313, T-316–317, T-320, T-355, T-357, T-363. D48, D53, D54. Earlier proposal R80.[^40] Hypotheses R168–169, R179, R205–206. Clusters C18-05, C18-15, C18-16, C19-08 and C19-21.[^41]

Drivers under scripts/ include t313_centrifugal_veto.py, t316_rotor_ash.py, t355_council18_screens.py, t357_static_wiggler.py and t363_council19_screens.py. The exhaust lever arm is discussed in [Schwartz2023, §§2–4]. [Rubin2025, Eqs. 41–47, 59] supply the rigid rotation and magnetic barrier comparisons.[^42]

[^1]: [findings/t313_centrifugal_veto.md, line 23](../../findings/t313_centrifugal_veto.md?plain=1#L23)
[^2]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^3]: [records/LAB_RECORD.md, line 1220](../../records/LAB_RECORD.md?plain=1#L1220)
[^4]: [records/LAB_RECORD.md, lines 1020–1021](../../records/LAB_RECORD.md?plain=1#L1020-L1021)
[^5]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 1220](../../records/LAB_RECORD.md?plain=1#L1220), [records/LAB_RECORD.md, lines 1020–1021](../../records/LAB_RECORD.md?plain=1#L1020-L1021)
[^6]: [findings/t316_rotor_ash.md, line 81](../../findings/t316_rotor_ash.md?plain=1#L81)
[^7]: [records/LAB_RECORD.md, line 984](../../records/LAB_RECORD.md?plain=1#L984)
[^8]: [findings/t355_council18_screens.md, line 37](../../findings/t355_council18_screens.md?plain=1#L37)
[^9]: [notes/council18_kill_round.md, line 60](../../notes/council18_kill_round.md?plain=1#L60)
[^10]: [findings/t357_static_wiggler.md, line 6](../../findings/t357_static_wiggler.md?plain=1#L6)
[^11]: [findings/t357_static_wiggler.md, line 42](../../findings/t357_static_wiggler.md?plain=1#L42)
[^12]: [findings/t357_static_wiggler.md, line 8](../../findings/t357_static_wiggler.md?plain=1#L8)
[^13]: [findings/t363_council19_screens.md, lines 191–193](../../findings/t363_council19_screens.md?plain=1#L191-L193)
[^14]: [records/LAB_RECORD.md, line 1020](../../records/LAB_RECORD.md?plain=1#L1020)
[^15]: [notes/council19_kill_round.md, line 109](../../notes/council19_kill_round.md?plain=1#L109), [scripts/t363_council19_screens.py, line 491](../../scripts/t363_council19_screens.py?plain=1#L491)
[^16]: [records/LAB_RECORD.md, line 426](../../records/LAB_RECORD.md?plain=1#L426)
[^17]: [findings/t316_rotor_ash.md, line 7](../../findings/t316_rotor_ash.md?plain=1#L7), [findings/t316_rotor_ash.md, lines 105–111](../../findings/t316_rotor_ash.md?plain=1#L105-L111)
[^18]: [records/LAB_RECORD.md, line 430](../../records/LAB_RECORD.md?plain=1#L430)
[^19]: [notes/t320_open_end_ideas.md, lines 84–85](../../notes/t320_open_end_ideas.md?plain=1#L84-L85)
[^20]: [records/LAB_RECORD.md, line 433](../../records/LAB_RECORD.md?plain=1#L433)
[^21]: [records/LAB_RECORD.md, line 983](../../records/LAB_RECORD.md?plain=1#L983)
[^22]: [findings/t357_static_wiggler.md, line 5](../../findings/t357_static_wiggler.md?plain=1#L5)
[^23]: [findings/t316_rotor_ash.md, line 116](../../findings/t316_rotor_ash.md?plain=1#L116)
[^24]: [findings/t316_rotor_ash.md, line 116](../../findings/t316_rotor_ash.md?plain=1#L116), [findings/t363_council19_screens.md, lines 191–193](../../findings/t363_council19_screens.md?plain=1#L191-L193)
[^25]: [findings/t363_council19_screens.md, lines 36–37](../../findings/t363_council19_screens.md?plain=1#L36-L37)
[^26]: [findings/t316_rotor_ash.md, line 7](../../findings/t316_rotor_ash.md?plain=1#L7)
[^27]: [findings/t316_rotor_ash.md, lines 105–111](../../findings/t316_rotor_ash.md?plain=1#L105-L111)
[^28]: [report/killers.md, line 27](../killers.md?plain=1#L27), [report/killers.md, line 31](../killers.md?plain=1#L31)
[^29]: [records/LAB_RECORD.md, line 429](../../records/LAB_RECORD.md?plain=1#L429)
[^30]: [findings/t316_rotor_ash.md, lines 105–108](../../findings/t316_rotor_ash.md?plain=1#L105-L108)
[^31]: [findings/t316_rotor_ash.md, line 96](../../findings/t316_rotor_ash.md?plain=1#L96), [findings/t316_rotor_ash.md, lines 108–113](../../findings/t316_rotor_ash.md?plain=1#L108-L113)
[^32]: [report/killers.md, line 28](../killers.md?plain=1#L28)
[^33]: [findings/t363_council19_screens.md, line 195](../../findings/t363_council19_screens.md?plain=1#L195)
[^34]: [report/audit/evidence_for_release.md, line 343](../audit/evidence_for_release.md?plain=1#L343), [scripts/t316_rotor_ash.py, line 596](../../scripts/t316_rotor_ash.py?plain=1#L596)
[^35]: [findings/t316_rotor_ash.md, lines 78–81](../../findings/t316_rotor_ash.md?plain=1#L78-L81)
[^36]: [findings/t316_rotor_ash.md, line 9](../../findings/t316_rotor_ash.md?plain=1#L9)
[^37]: [records/LAB_RECORD.md, lines 983–984](../../records/LAB_RECORD.md?plain=1#L983-L984)
[^38]: [notes/council19_kill_round.md, line 127](../../notes/council19_kill_round.md?plain=1#L127)
[^39]: [notes/council19_kill_round.md, line 109](../../notes/council19_kill_round.md?plain=1#L109)
[^40]: [records/LAB_RECORD.md, line 895](../../records/LAB_RECORD.md?plain=1#L895)
[^41]: [records/LAB_RECORD.md, lines 983–984](../../records/LAB_RECORD.md?plain=1#L983-L984), [records/LAB_RECORD.md, line 994](../../records/LAB_RECORD.md?plain=1#L994), [records/LAB_RECORD.md, lines 1020–1021](../../records/LAB_RECORD.md?plain=1#L1020-L1021)
[^42]: [findings/t357_static_wiggler.md, line 13](../../findings/t357_static_wiggler.md?plain=1#L13)
