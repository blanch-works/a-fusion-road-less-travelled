# Can a longer field-reversed plasma be held by external coils?

> **Fuel** · Deuterium and tritium, with a separate polarised-fuel test[^1]\
> **Geometry** · Prolate Hill ellipse inside cylindrical or shaped windings[^2]\
> **Operating point** · Fixed peak pressure, 3 GW fusion. Candidate lengths 39.4–43.9 m at 3.517 T[^2]\
> **Last decision** · We parked the long ellipse (D59), closed the polarised rescue (D51) and reviewed the edge proposal (D53)[^3]\
> **Status** · Parked

## In plain words

We stretched a field-reversed plasma into a long cigar shape to resist tilting without giving up too much alpha heating. The tilt-size and heating windows overlapped, yet field errors at the tips depended heavily on how we smoothed the coil currents. At elongation 23, even a favourable unchecked extrapolation of heat confinement fell short,[^4] and the long ellipse stays parked. We also tested a hollow shell as another way to shape the magnetic field.[^3]

Making a plasma ring much longer could reduce its tendency to tip over. Holding fusion power fixed forces the waist to grow narrower, which brings fusion-born helium nuclei (alpha particles) closer to escaping. We wanted to know whether one shape could satisfy both demands and whether discrete coil windings could match the required external field.

Both criteria did overlap, and we found an exact exterior vacuum field that joins the plasma smoothly. Sparse coils left large ripple between turns, while finer windings using our preset smoothing rule still missed the accuracy target at the tips. Four trials did pass once we chose the smoothing after inspecting the tip errors,[^5] though the feasibility and cost of those coils remain open, and the available heat-confinement estimate still falls short.

Side proposals tackled other weak spots. Adding a toroidal guide field left deuterium spin alignment vulnerable, a central conductor still needs a matching plasma equilibrium, and pumping cold plasma back along the edge demanded too much power for the proposed confinement gain.

## Design

Elongation E is the half-length divided by the equatorial radius a, and S* is that radius measured in ion inertial lengths (the natural ion response scale). Our screening rules required S*/E ≤ 4 and a conservative lower bound on deposited alpha energy of at least 0.3633 of birth energy.[^2] At 3 GW fusion power and plasma gain 10, the 300 MW external heating allowance sets that required alpha share.[^6] These are screening gates only: passing them earns an external-field check, while full stability remains to be calculated.

We kept coil clearance at 0.2 a and capped the field at the windings at 10 T. To keep the fit honest, we chose the smoothing parameter using the body of the ellipse alone and held the tips back as an independent check.[^7] The hollow shell, spin, centre-rod and cold-edge checks apply to separate configurations.

## Variant cards

### Regular hollow shell · Closed for this family

This proposed shell pushes the magnetic field gradient out toward the boundary, leaving a wide weak-field interior. Its orbit check asks whether conservation laws bar an alpha particle from reaching a uniform throat. Branches with at least half the midplane area at weak field blocked only 0.56–0.87 of alpha births, against a requirement of 0.9.[^8] Crowding the current toward the edge also created thin layers with high electron drift. The assumed wall cleared the orbit swing across the scan, leaving alpha access to the throat as the limiting orbit test.[^8]

### Long ellipse · Parked

At elongation E = 20, the size ratio S*/E was still 4.69.[^2] Stretching further brought S*/E below 4 while steadily trimming the alpha heating margin. Because the calculation holds both peak pressure and fusion power fixed by adjusting radius and field together, comparing designs by length alone misses how the alpha orbits change. The most elongated passing shape had the smallest spare heating margin, and every shape still required its own smoothly matched exterior vacuum field.

### Winding current fit · Parked

Plasma current reached 147–164 MA across the passing shapes,[^2] while the external coils had to reproduce a vacuum field that joins the plasma boundary smoothly all the way round—even reversing sign past the ends. Sparse turns left heavy ripple beside the waist; dense turns pushed the difficulty onto the smoothing choice, which strongly affected the extrapolated field around the tips. These results apply to the specified thin circular loops, winding surfaces and clearance chosen for this boundary shape.[^9]

### Guide field · Closed as a spin rescue

Adding a toroidal guide field keeps the total magnetic field from hitting zero at the null. At the strongest tested setting, tritium kept virtually all of its spin projection along the field, whereas deuterium kept only 0.75 at 20 µs.[^1] We held the original pressure and poloidal field fixed during the calculation. Because a guide field also alters alpha orbits, the earlier alpha-heating tables give only an indication of the heating balance. The tracked spin histories settle the shortfall over the simulated time, with the field imposed throughout each trajectory.

### TS-3 centre rod · Open

Running a current-carrying rod down the central axis produces a toroidal field with a different radial profile from the guide-field test. [Horiuchi1998, pp. 3–4, Figs. 5–6] reports slower growth of large-scale instabilities alongside persistent local ballooning (outward pressure bulges),[^10] and Ono [OnoOSTI20261291, Fig. 3, §III] describes the TS-3 experiment converting a short, wide plasma into a spherical tokamak.[^10] For our separate 14.25 m example, an unchecked hand estimate spends the entire 300 MW allowance at a field fraction of 0.266 before counting the return conductor or neutron heating.[^11] The field fraction needed for stability is still unknown.

### Helical edge pump · Failed

This proposal uses a helical field to push plasma back along the open field lines outside the separatrix. Making the machine longer increases the edge inventory in step with the transit time along the tube, so the required replacement rate stays fixed for a given edge density and confinement multiplier M.[^12] Here M is the ratio of confinement time to free-streaming transit time along the open lines.[^12] At M = 20, replacement power reaches 1.3–1.8 GW.[^13] This calculation prices the assumed improvement in residence time; how much return flow a helical field would generate remains unresolved, and stretching the plasma gives no relief on this power bill.[^12]

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-334|Can a weak-field interior protect alpha births?|Regular pressure profiles, Hill solution as control, grid and quadrature refinement|None of 16 branches passed, with 12 resolved and the rest missing multiple criteria at their last 3 resolutions.[^8]|Computed|Verified within family, wall and current criteria assumed|
|T-335, shape|Do tilt and heating criteria overlap?|Reproduce T-236 and T-237 at reference radius, then preserve power and peak pressure|At E = 23, 25 and 27, S*/E was 3.89, 3.48 and 3.14 with floors 0.409, 0.390 and 0.372.[^2]|Computed|Verified screens|
|T-335, vacuum|Can the outer field join the inner solution?|Exact spheroidal solution, spherical limit and surface matching|Tangential field mismatch divided by the reference field ≤ 7.6 × 10⁻¹⁶.[^2]|Computed|Verified exterior|
|T-335, currents|Can loops make that field?|Thin circular loops on both surfaces, independent tip check|Only smoothing selected after inspecting the tips passed[^14]|Computed|Parked, hardware unpriced|
|T-336|Does a toroidal field preserve spin?|Prescribed field through the null, zero-field regression against T-331 and alternate radial profile|At 1.5 T the reaction-weighted spin multiplier was 1.38 at 20 µs and 1.37 at 100 µs.[^1]|Computed|Kinematic only|
|T-338|Why does deuterium lose projection?|Compare rotating directions of shear, curvature, reversed integration and step halving|At 0.1 µs, in the 1.5 T guide-field Hill case, surviving deuterons with no reversal of the axial field lost 6.27% of their reaction-weighted spin projection[^15] against 6.57% predicted.[^16]|Computed|Confirmed for static collisionless motion|
|T-343 note|Could a centre rod supply the field?|Warm copper, straight length only, assumed field at the radius of the zero-field ring|For a 14.25 m rod of radius 0.10 m, producing 0.2 of the reference field at the null radius needs 3.53 MA and 170 MW of copper heating before the return path.[^11]|Unchecked hand estimate|Equilibrium open|
|T-355|Can a helical pump maintain a cold jacket?|Axial loss against free streaming, prescribed confinement multiplier M|At M = 50, maintaining edge density at 0.10 of central density costs 0.53–0.74 GW against 80 MW.[^13]|Computed|Verified first screen, preliminary physics|

**Winding resolution.** The specified 16–128 coil loops miss the 1% accuracy target.[^17] At 512 loops, our preset smoothing rule gives a best tip error of 1.15%;[^9] choosing smoothing after inspecting the tips gave 0.86–1.00% in four trials.[^18]

## What stopped it

**Killer 8, global tilt**.[^19] The elongated plasma passed the S*/E size screen, but tilt stability itself remains untested. With 128 loops, the shaped winding surface still produced body errors of 12.5%–17.5% of the reference field,[^2] and finer windings left the tip error sensitive to the smoothing choice.[^9]

**Killer 7, heat loss**.[^20] At E = 23, a favourable unchecked extrapolation gave an energy confinement time of about 0.059 s—still a factor of 5 short even with full alpha heating.[^4]

**Killer 11, spin loss**.[^21] Here the spin multiplier is the fusion reaction rate relative to unpolarised fuel under the same plasma conditions. No guide field up to 1.5 T kept the spin multiplier at 1.4 by 20 µs.[^1] A deuteron sees the magnetic field direction rotate close to its own spin precession frequency; in static magnetic shear, the resulting spin wobble is bounded and reversible.[^16]

**Local limits.** The hollow shell’s alpha-orbit screen and the helical edge-pump power bill have no numbered killer. The edge pump missed its power budget by 7–9×,[^22] and the stabilising current a centre rod would need remains unknown.[^23]

## What would reopen it

Reopening the long ellipse requires a self-consistent elongated equilibrium, a feasible and priced coil set, a stability calculation and credible heat confinement.[^24] For the centre rod, we would first need an equilibrium with room for the conductor and a pressure profile stable against both local disturbances and global tilt at an affordable current.[^25] For the helical pump, we would need a flux law that delivers a confinement multiplier M ≈ 330–460 within 80 MW.[^26]

## Corrections along the way

- In the coil fit (T-335), we held the tips back while fitting currents; choosing smoothing after inspecting the tip errors gave four passes across three 512-loop rows,[^27] where each row fixes the target shape and elongation and tries several smoothing choices on that geometry.[^28]
- Treating crossings as independent (T-336, T-338) missed reversible deuteron spin motion that happens even away from crossings.[^29]
- The proposed 20–50× confinement multiplier corresponds to an edge density of 0.002–0.005 of central density, down from the initial estimate of about 0.15.[^30]
- We also revised the edge mean free path (T-355) from about 14 m to 16.4 m and the number of 1.5 m helical mirror cells per mean free path from nine to 10.9.[^31]

## Trace

D51, D53, D59, R142, R170, T-334–336, T-338, T-355 and the T-343 note. Drivers in scripts/ are t334_shell_equilibrium.py, t335_long_ellipse.py, t336_guide_field.py, spin_push.py, t338_d_spin_wobble.py and t355_council18_screens.py. Background includes [Belova2000b][^32] and [Kulsrud1986, §§4.2–4.3].[^16] See dossier 20 for fuel supply.

[^1]: [records/LAB_RECORD.md, line 448](../../records/LAB_RECORD.md?plain=1#L448)
[^2]: [records/LAB_RECORD.md, line 447](../../records/LAB_RECORD.md?plain=1#L447)
[^3]: [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231), [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 985](../../records/LAB_RECORD.md?plain=1#L985)
[^4]: [notes/t330_frc_line_review.md, line 105](../../notes/t330_frc_line_review.md?plain=1#L105)
[^5]: [findings/t335_long_ellipse.md, lines 120–121](../../findings/t335_long_ellipse.md?plain=1#L120-L121)
[^6]: [notes/t330_frc_line_review.md, line 71](../../notes/t330_frc_line_review.md?plain=1#L71), [notes/t330_frc_line_review.md, line 73](../../notes/t330_frc_line_review.md?plain=1#L73), [records/LAB_RECORD.md, line 447](../../records/LAB_RECORD.md?plain=1#L447)
[^7]: [findings/t335_long_ellipse.md, line 98](../../findings/t335_long_ellipse.md?plain=1#L98), [records/LAB_RECORD.md, line 447](../../records/LAB_RECORD.md?plain=1#L447)
[^8]: [records/LAB_RECORD.md, line 446](../../records/LAB_RECORD.md?plain=1#L446)
[^9]: [findings/t335_long_ellipse.md, line 120](../../findings/t335_long_ellipse.md?plain=1#L120)
[^10]: [notes/t343_obscure_variants_triage.md, line 10](../../notes/t343_obscure_variants_triage.md?plain=1#L10)
[^11]: [notes/t343_obscure_variants_triage.md, line 12](../../notes/t343_obscure_variants_triage.md?plain=1#L12)
[^12]: [findings/t355_council18_screens.md, line 152](../../findings/t355_council18_screens.md?plain=1#L152)
[^13]: [records/LAB_RECORD.md, line 985](../../records/LAB_RECORD.md?plain=1#L985)
[^14]: [findings/t335_long_ellipse.md, line 3](../../findings/t335_long_ellipse.md?plain=1#L3), [findings/t335_long_ellipse.md, line 120](../../findings/t335_long_ellipse.md?plain=1#L120), [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231)
[^15]: [findings/t338_d_spin_wobble.md, line 19](../../findings/t338_d_spin_wobble.md?plain=1#L19)
[^16]: [records/LAB_RECORD.md, line 449](../../records/LAB_RECORD.md?plain=1#L449)
[^17]: [findings/t335_long_ellipse.md, line 3](../../findings/t335_long_ellipse.md?plain=1#L3)
[^18]: [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231)
[^19]: [report/killers.md, line 39](../killers.md?plain=1#L39), [report/killers.md, line 334](../killers.md?plain=1#L334)
[^20]: [report/killers.md, line 38](../killers.md?plain=1#L38), [report/killers.md, line 352](../killers.md?plain=1#L352)
[^21]: [report/killers.md, line 42](../killers.md?plain=1#L42)
[^22]: [findings/t355_council18_screens.md, line 160](../../findings/t355_council18_screens.md?plain=1#L160)
[^23]: [notes/t343_obscure_variants_triage.md, line 11](../../notes/t343_obscure_variants_triage.md?plain=1#L11)
[^24]: [report/killers.md, line 38](../killers.md?plain=1#L38), [report/killers.md, line 352](../killers.md?plain=1#L352), [report/killers.md, line 39](../killers.md?plain=1#L39), [report/killers.md, line 334](../killers.md?plain=1#L334), [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231)
[^25]: [notes/t343_obscure_variants_triage.md, line 13](../../notes/t343_obscure_variants_triage.md?plain=1#L13)
[^26]: [findings/t355_council18_screens.md, line 159](../../findings/t355_council18_screens.md?plain=1#L159), [findings/t355_council18_screens.md, line 160](../../findings/t355_council18_screens.md?plain=1#L160)
[^27]: [findings/t335_long_ellipse.md, line 121](../../findings/t335_long_ellipse.md?plain=1#L121)
[^28]: [findings/t335_long_ellipse.md, lines 118–121](../../findings/t335_long_ellipse.md?plain=1#L118-L121)
[^29]: [records/LAB_RECORD.md, line 448](../../records/LAB_RECORD.md?plain=1#L448), [records/LAB_RECORD.md, line 449](../../records/LAB_RECORD.md?plain=1#L449)
[^30]: [findings/t355_council18_screens.md, line 61](../../findings/t355_council18_screens.md?plain=1#L61)
[^31]: [scripts/t355_council18_screens.py, line 512](../../scripts/t355_council18_screens.py?plain=1#L512), [findings/t355_council18_screens.md, line 54](../../findings/t355_council18_screens.md?plain=1#L54)
[^32]: [notes/t330_frc_line_review.md, line 103](../../notes/t330_frc_line_review.md?plain=1#L103)
