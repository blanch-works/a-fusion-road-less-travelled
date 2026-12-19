# Can a field-free bubble hold hot fuel long enough to burn?

> **Fuel** · Deuterium–helium-3 and catalysed deuterium–deuterium[^1]\
> **Geometry** · Linear magnetic mirror with a field-free core, then a hollow field-reversed configuration[^2]\
> **Operating point** · Open reference length 30 m, radius 1 m, mirror ratio 2, vacuum field 10 T, β 1 and thermal gain target 3.33[^3]\
> **Last decision** · We closed the regularised D–T shell family.[^4] We closed the open reference.[^1] The advanced-fuel shell remains parked on equilibrium and heat transport.[^5]\
> **Status** · Parked

## In plain words

A diamagnetic bubble uses plasma pressure to expel the magnetic field from its hot core, leaving a thin magnetised shell around the edge to reflect ions back inside. We found that even if every ion followed an orderly orbit, the open-ended bubble still leaked ions too fast.[^6] We closed both the open reference design and the tested D–T shell family, leaving the advanced-fuel shell parked on equilibrium and heat transport.[^7]

An ion on an orderly path can miss the end exit many times, but collisions steadily change its direction. Even granting every ion an orderly path, the trap emptied too quickly, and spinning the plasma to favour safer orbits left the outer boundary unstable.

Wrapping closed magnetic field lines around the core (a hollow field-reversed configuration) could narrow that exit. The original argument for complete protection assumed an outlet shrinking to a point, whereas a finite throat can admit some directions of motion; whether those ions then escape is a separate question. The shell must still hold its shape and insulate the hot core, and a later D–T test found no profile that satisfied all requirements at once.

## Design

In an axisymmetric machine, canonical angular momentum (combining mechanical motion and magnetic flux) limits how much magnetic flux an ion can reach. Because the exit width depends on the ion’s circling radius (gyroradius) in the vacuum field, simply thinning the current layer does not automatically narrow the exit.[^8]

End flow sets how fast ions transit the outlet, while collisions refill the escaping pool. Our comparison assumed an ion is lost promptly as soon as it meets the escape conditions.[^9]

We measure shell thickness by a length Δ. The thermal sizing parameter k divides Δ by twice the thermal ion gyroradius.[^10] An alternative rule sizes Δ from the fusion-proton orbit, giving 0.222 m—about 31 thermal ion gyroradii[^11]—though the physical gap depends on the magnetic field profile.

At 10 T with helium ash held for 8/3 of the energy confinement time, our initial deuterium–helium-3 balance required 0.586 s, rising to 0.717 s once confined fusion-product pressure was included.[^12] The collision-time comparison used the earlier figure.

## Variant cards

### Open diamagnetic bubble · Closed

A thinner current layer looked tempting because a narrower outlet would hold ions longer, yet the electron-scale proposal required edge current carriers moving at 0.66 of light speed at 10 T.[^13] Another proposal left the core untouched and placed an electrostatic plug at the exit ring: using the mixed-case flow coefficient at 3 GW, the calculation called for a barrier of 5.5 times the ion temperature in energy units,[^14] which clashed with helium removal. Higher mirror ratios, multiple mirrors, hotter fuel, direct conversion, radio-frequency plugging, and linked cells all failed their hand screens as well.[^15]

### Regular paths · Insufficient

A collision redirects an ion at some point along its straight chord across the field-free core, and our calculation sampled the collision position before testing whether the new velocity could reach the mirror throat. Here one deflection time equals about 0.85 ion collision times.[^16] Across the grid, increasing the machine radius relative to the gyroradius raised the fitted lifetime by at most a factor of 1.50.[^9] The fitted decay showed no separate long-lived tail, and repeated final snapshots add no independent evidence of persistence.[^9] Even under this optimistic regular-orbit limit, the margin was too small to justify the proposed detailed thermal-orbit study.[^1]

### Chaotic paths · Insufficient

In the chaotic-orbit control, ions scatter at a single speed[^17] and escape the moment angular momentum allows. Because many ions qualify right away, including prompt losses leaves a mean residence time of only 0.35–0.37 deflection times;[^9] the slower decay of the remaining ions measures a different statistic. That run isolates how fast collisions feed escaping orbits, while the kinetic-flow model accounts separately for transit through the outlet. Even the most favourable geometry in our initial ash-bearing gain survey reached only 0.59 of the required confinement time.[^3]

### Rotating bubble · Closed for rigid rotation

Spinning the plasma would bias ions towards the direction of circulation protected by angular momentum, but our initial estimate for the helium mixture demanded an edge speed of 5.9 × 10⁶ m/s.[^18] With no magnetic field inside the core, only the surrounding field can push back when the surface ripples; field-line bending helped only when length divided by radius fell below about 1.9.[^18] Shortening the column that far worsens end loss because ions reach the throats sooner.[^15] Any different rotating equilibrium would need its own stability and confinement evidence.

### Thin closed shell · Parked

A modest amount of reversed magnetic flux wraps closed field lines around the core. At a reversal radius of 0.47 m, our original hand estimate blocked direct proton access in the limit of a point-sized aperture.[^19] With a finite throat, access depends on outlet shape: in the separate D–T calculation, 1.92% of isotropic alpha births met the necessary access condition for a uniform throat at the external field,[^20] though whether those particles complete their escape remains unresolved. The original proton estimate also required wall clearance beyond 1.22 m for radial orbit excursions.[^19]

## What was tested

Throughout the table, one deflection time corresponds to 0.85 ion collision times.[^16]

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-134|How long do chaotic paths last?|Compare kinetic end flow and classical resistive flow at the open reference point|Without ash the kinetic law gives 1.65 ms against 0.449 s required, 272 times short, and the classical law 0.169 s.[^21] With ash held for 8/3 of the energy lifetime the kinetic law gives 1.68 ms against 0.586 s required, 348 times short, and the classical law 0.165 s.[^22]|Computed scenario|Preliminary, mixed|
|T-135|Required deuteron lifetime?|Mixed-ion momentum exchange at fixed gain and ash ratio over 3–10 T[^23]|99.1–105 deuteron collision times for the helium mixture.[^23]|Computed|Preliminary clock retained, escape argument withdrawn|
|T-136|Does orderly motion protect ions?|Scattering along straight paths across the core at one speed, mirror loss-cone control and step halving|At mirror ratio 2, regular decay times rose from 4.88 to 7.29 deflection times as radius in gyroradii rose from 50 to 600. Chaotic decay times across the grid were 0.94–0.99.[^9]|Computed Monte Carlo|Preliminary within prompt-loss model|
|T-137|Does the shell insulate?|Compare stored core heat with slab conduction and extrapolated transport at radius 1 m, field 5 T and k = 3.5[^12]|Offered over required time 1.32 for conduction including stored core heat, 0.151 for the boundary slab alone, 0.0021 and 0.00085 for the empirical prescriptions.[^12]|Computed with assumed laws|Preliminary, extrapolation only|
|T-138|Do published experiments cover the shell?|Common gyroradius convention for published gradients|No recorded gradient length above 5 ion gyroradii. Proton-sized Δ spans 31 thermal ion gyroradii.[^24]|Literature and computed normalisation|Preliminary, different length measures|
|T-141|Required thickness?|Uniform temperature, with and without imposed shear, unmagnetised ions, outer density 0.1 of core[^25]|The mixing-length rule needed 57 gyroradii without shear against 31.5 available. Imposing shear at 0.01 of the ion gyrofrequency reduced the requirement to 30 gyroradii.[^25]|Computed|Conditional on saturation|
|T-148|Published transport laws?|Same solver, mode coupling and empirical transport over the outer-density range|136–228 and 260–550 gyroradii respectively. The empirical range includes two readings of the published gyroradius convention.[^26]|Computed|Verified arithmetic, preliminary laws|
|T-142|Could fast protons carry the reversal current?|Literature review and the confined product inventory|Estimated directed share of current about 1–3%.[^27]|Hand estimate|Product-current hypothesis parked|
|T-330|Can a thin shell enclose the assumed flux?|Compare a step in the field with a linear ramp|The ramp enclosed only about 24% of the required outward flux at the step radius.[^28]|Hand estimate|Preliminary, geometry checked in T-334|
|T-334|Can a regularised D–T shell protect alpha births?|Fixed boundary, pressure profiles, comparison with the Hill solution and resolution checks|No pass in 16 branches, 12 resolved. Unresolved branches failed multiple tests at the last 3 resolutions.[^29]|Computed|Verified within the model, family closed|

## What stopped it

**Killers 9 and 3, open orbits and pitch scattering**.[^30] Even orderly orbits supplied only 4.9–10.2 deflection times—or 4.1–8.7 ion collision times, since one deflection time equals 0.85 ion collision times[^16]—against 71–280 collision times required across the fuel grid.[^31] End flow also fell short across the entire ash-bearing gain survey.[^3]

**Killer 2, interchange**.[^32] A rigidly rotating plasma column can flute along its circumference without bending a straight exterior magnetic field; our hand calculation gives a growth rate near 6 × 10⁶ s⁻¹ at radius 1 m.[^18]

**Killer 7, heat loss across the shell**.[^33] Empirical transport extrapolations for thermal sizing missed the target by about 500–1,200 times,[^34] though they project cold-experiment behaviour onto a hot boundary layer. The separate D–T estimate in dossier 13 carries a different target.[^28] Sustaining reversed flux and controlling global modes both remain open.[^35]

**Local equilibrium limit without a numbered killer.** D–T profiles that kept at least 50% low-field area barred only 56–87% of alpha births against a 90% target; barring 93.5% shrank the low-field area to just 33%.[^36]

## What would reopen it

Reopening the open bubble requires evidence of closed particle paths or enough scattering within the available end length.[^37] Reopening the closed shell requires near-scale heat-transport measurements and a flux-balanced equilibrium. Our early heat-diffusivity target of about 0.02 m²/s assumed a flux-equivalent width of 0.11 m at 5 T and radius 1 m.[^38] The proton-sized model uses a length Δ of 0.222 m,[^39] while the physical gap depends on the field profile: in the separate D–T example, a step and a linear ramp gave gaps of 0.074 and 0.147 m.[^40]

The product-current hypothesis remains parked. Any collisional orbit test must include the electron response, and sustaining reversed flux still leaves plasma formation unresolved.[^41]

## Corrections along the way

- **Radial action.** For the measure of radial orbital motion, we used the 1/π convention [Kotelnikov2020, Eq. 113] rather than the 1/(2π) prefactor printed in Eq. 119.[^9]
- Our collision calculation replaced earlier low hand estimates of the collision requirement and separated the flow prefactors used in the note and the kinetic table.[^23]
- Collisions fill the loss cone through the axis, and the relevant escaping ions travel nearly along the field, with 79–88% counter-rotating.[^42]
- **Throat flow.** The 0.004 flow fraction at 3 GW, mirror ratio 4, and radius 50 ion gyroradii mixed clean fusion power with the ash-bearing requirement. An unchecked hand sensitivity gave 0.0206 per GW with consistent ash and 0.0269 per GW including product pressure—multiply by fusion power and mirror ratio, then divide by radius in ion gyroradii.[^43]
- Finite-throat access depends on outlet geometry and does not prove that ions escape.[^44]
- Removing escaped fusion products from the ash inventory cut the confinement penalty at 40% escape from 25.8 to 2.12 times.[^12]
- We resolved the classical-conduction discrepancy by including stored core heat in the hollow geometry. The slab limit leaves out that stored heat.[^45]
- We traced the empirical confinement fit to a secondary source; the primary paper gives flux scaling without the energy coefficient, and the diffusivity prescription itself remains untraced.[^46]
- The early empirical coefficient understated shell thickness, and we corrected the scale factor in the mode-coupling law:[^47] the factor 2.4 multiplies the paper’s orbit and drift scales, giving 7.6 times the peak growth rate divided by squared wavenumber.[^48]
- We corrected an earlier blanket dismissal of pumped plugs for deuterium fuels, though the exit-ring proposal remains marginal.[^49]

## Trace

This chapter covers tests T-134–138, T-141–143, T-147–148, T-330 and T-334; hypotheses H-33 and H-37–39; entry C13-B6;[^25] decisions D27–31 and D51; and entries R99–105, R109–115, C12-B1–B4 and C12-N1–N3.[^50] Drivers under scripts/ are screen_high_beta_layouts.py, bubble_kinetic_ceiling.py, bubble_regular_orbit_mc.py, screen_closed_line_heirs.py, frc_measured_corner.py, t141_flux_matched_shell.py, t148_printed_laws.py and t334_shell_equilibrium.py.

[Beklemishev2016, Eqs. 39–40] and [Chernoshtanov2020, Eq. 17][^3] supply the open-bubble laws; [Khristo2024, Eq. 4.14][^8] covers throat flow; and [Kotelnikov2020, Eqs. 113 and 117–119][^9] supplies the radial action. Shell sources include [Ryzhkov1999, p. 2] and [Hoffman1993],[^34] followed by [Drake1984a, Eq. 48][^51] and [Steinhauer2010].[^52]

[^1]: [records/LAB_RECORD.md, line 1200](../../records/LAB_RECORD.md?plain=1#L1200)
[^2]: [records/LAB_RECORD.md, line 924](../../records/LAB_RECORD.md?plain=1#L924)
[^3]: [records/LAB_RECORD.md, line 243](../../records/LAB_RECORD.md?plain=1#L243)
[^4]: [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223)
[^5]: [records/LAB_RECORD.md, lines 1202–1203](../../records/LAB_RECORD.md?plain=1#L1202-L1203), [records/LAB_RECORD.md, line 442](../../records/LAB_RECORD.md?plain=1#L442)
[^6]: [report/killers.md, line 40](../killers.md?plain=1#L40), [report/killers.md, line 384](../killers.md?plain=1#L384), [report/killers.md, line 33](../killers.md?plain=1#L33), [records/LAB_RECORD.md, line 915](../../records/LAB_RECORD.md?plain=1#L915), [findings/bubble_confinement_law.md, line 38](../../findings/bubble_confinement_law.md?plain=1#L38), [records/LAB_RECORD.md, line 243](../../records/LAB_RECORD.md?plain=1#L243)
[^7]: [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 1200](../../records/LAB_RECORD.md?plain=1#L1200), [records/LAB_RECORD.md, lines 1202–1203](../../records/LAB_RECORD.md?plain=1#L1202-L1203), [records/LAB_RECORD.md, line 442](../../records/LAB_RECORD.md?plain=1#L442)
[^8]: [records/LAB_RECORD.md, line 914](../../records/LAB_RECORD.md?plain=1#L914)
[^9]: [records/LAB_RECORD.md, line 245](../../records/LAB_RECORD.md?plain=1#L245)
[^10]: [scripts/screen_closed_line_heirs.py, lines 29–34](../../scripts/screen_closed_line_heirs.py?plain=1#L29-L34)
[^11]: [records/LAB_RECORD.md, line 247](../../records/LAB_RECORD.md?plain=1#L247), [findings/t334_shell_equilibrium.md, line 118](../../findings/t334_shell_equilibrium.md?plain=1#L118)
[^12]: [records/LAB_RECORD.md, line 246](../../records/LAB_RECORD.md?plain=1#L246)
[^13]: [records/LAB_RECORD.md, line 918](../../records/LAB_RECORD.md?plain=1#L918)
[^14]: [scripts/screen_closed_line_heirs.py, lines 43–44](../../scripts/screen_closed_line_heirs.py?plain=1#L43-L44), [scripts/screen_closed_line_heirs.py, line 290](../../scripts/screen_closed_line_heirs.py?plain=1#L290), [records/LAB_RECORD.md, line 929](../../records/LAB_RECORD.md?plain=1#L929)
[^15]: [records/LAB_RECORD.md, line 930](../../records/LAB_RECORD.md?plain=1#L930)
[^16]: [findings/bubble_confinement_law.md, line 38](../../findings/bubble_confinement_law.md?plain=1#L38)
[^17]: [findings/bubble_confinement_law.md, line 40](../../findings/bubble_confinement_law.md?plain=1#L40)
[^18]: [records/LAB_RECORD.md, line 917](../../records/LAB_RECORD.md?plain=1#L917)
[^19]: [records/LAB_RECORD.md, line 925](../../records/LAB_RECORD.md?plain=1#L925)
[^20]: [scripts/t334_shell_equilibrium.py, lines 7–12](../../scripts/t334_shell_equilibrium.py?plain=1#L7-L12), [findings/t334_shell_equilibrium.md, line 123](../../findings/t334_shell_equilibrium.md?plain=1#L123)
[^21]: [findings/screen_high_beta_layouts.json, lines 19451–19456](../../findings/screen_high_beta_layouts.json?plain=1#L19451-L19456)
[^22]: [findings/screen_high_beta_layouts.json, lines 19743–19748](../../findings/screen_high_beta_layouts.json?plain=1#L19743-L19748), [records/LAB_RECORD.md, line 243](../../records/LAB_RECORD.md?plain=1#L243)
[^23]: [records/LAB_RECORD.md, line 244](../../records/LAB_RECORD.md?plain=1#L244)
[^24]: [records/LAB_RECORD.md, line 247](../../records/LAB_RECORD.md?plain=1#L247)
[^25]: [records/LAB_RECORD.md, line 250](../../records/LAB_RECORD.md?plain=1#L250)
[^26]: [records/LAB_RECORD.md, line 257](../../records/LAB_RECORD.md?plain=1#L257)
[^27]: [records/LAB_RECORD.md, line 251](../../records/LAB_RECORD.md?plain=1#L251)
[^28]: [records/LAB_RECORD.md, line 442](../../records/LAB_RECORD.md?plain=1#L442)
[^29]: [records/LAB_RECORD.md, line 446](../../records/LAB_RECORD.md?plain=1#L446)
[^30]: [report/killers.md, line 40](../killers.md?plain=1#L40), [report/killers.md, line 384](../killers.md?plain=1#L384), [report/killers.md, line 33](../killers.md?plain=1#L33)
[^31]: [records/LAB_RECORD.md, line 915](../../records/LAB_RECORD.md?plain=1#L915)
[^32]: [report/killers.md, line 30](../killers.md?plain=1#L30)
[^33]: [report/killers.md, line 38](../killers.md?plain=1#L38), [report/killers.md, line 352](../killers.md?plain=1#L352)
[^34]: [records/LAB_RECORD.md, line 927](../../records/LAB_RECORD.md?plain=1#L927)
[^35]: [records/LAB_RECORD.md, line 928](../../records/LAB_RECORD.md?plain=1#L928), [records/LAB_RECORD.md, line 739](../../records/LAB_RECORD.md?plain=1#L739)
[^36]: [findings/t334_shell_equilibrium.md, lines 6–11](../../findings/t334_shell_equilibrium.md?plain=1#L6-L11), [records/LAB_RECORD.md, line 446](../../records/LAB_RECORD.md?plain=1#L446)
[^37]: [report/killers.md, line 40](../killers.md?plain=1#L40), [report/killers.md, line 384](../killers.md?plain=1#L384)
[^38]: [records/LAB_RECORD.md, line 927](../../records/LAB_RECORD.md?plain=1#L927), [records/LAB_RECORD.md, line 925](../../records/LAB_RECORD.md?plain=1#L925)
[^39]: [findings/t334_shell_equilibrium.md, line 118](../../findings/t334_shell_equilibrium.md?plain=1#L118)
[^40]: [scripts/t334_shell_equilibrium.py, lines 6–12](../../scripts/t334_shell_equilibrium.py?plain=1#L6-L12), [findings/t334_shell_equilibrium.md, lines 119–121](../../findings/t334_shell_equilibrium.md?plain=1#L119-L121)
[^41]: [records/LAB_RECORD.md, line 251](../../records/LAB_RECORD.md?plain=1#L251), [records/LAB_RECORD.md, line 928](../../records/LAB_RECORD.md?plain=1#L928)
[^42]: [records/LAB_RECORD.md, line 245](../../records/LAB_RECORD.md?plain=1#L245), [records/LAB_RECORD.md, line 915](../../records/LAB_RECORD.md?plain=1#L915)
[^43]: [records/LAB_RECORD.md, line 916](../../records/LAB_RECORD.md?plain=1#L916)
[^44]: [scripts/t334_shell_equilibrium.py, lines 7–12](../../scripts/t334_shell_equilibrium.py?plain=1#L7-L12), [findings/t334_shell_equilibrium.md, lines 99–103](../../findings/t334_shell_equilibrium.md?plain=1#L99-L103)
[^45]: [records/LAB_RECORD.md, line 926](../../records/LAB_RECORD.md?plain=1#L926)
[^46]: [records/LAB_RECORD.md, line 247](../../records/LAB_RECORD.md?plain=1#L247), [records/LAB_RECORD.md, line 927](../../records/LAB_RECORD.md?plain=1#L927)
[^47]: [records/LAB_RECORD.md, line 256](../../records/LAB_RECORD.md?plain=1#L256), [records/LAB_RECORD.md, line 250](../../records/LAB_RECORD.md?plain=1#L250), [scripts/t148_printed_laws.py, lines 3–7](../../scripts/t148_printed_laws.py?plain=1#L3-L7)
[^48]: [records/LAB_RECORD.md, line 256](../../records/LAB_RECORD.md?plain=1#L256)
[^49]: [records/LAB_RECORD.md, line 919](../../records/LAB_RECORD.md?plain=1#L919), [records/LAB_RECORD.md, line 929](../../records/LAB_RECORD.md?plain=1#L929)
[^50]: [records/LAB_RECORD.md, line 739](../../records/LAB_RECORD.md?plain=1#L739), [records/LAB_RECORD.md, lines 927–928](../../records/LAB_RECORD.md?plain=1#L927-L928), [records/LAB_RECORD.md, lines 1200–1201](../../records/LAB_RECORD.md?plain=1#L1200-L1201), [records/LAB_RECORD.md, line 1199](../../records/LAB_RECORD.md?plain=1#L1199), [records/LAB_RECORD.md, line 1202](../../records/LAB_RECORD.md?plain=1#L1202)
[^51]: [scripts/t148_printed_laws.py, line 5](../../scripts/t148_printed_laws.py?plain=1#L5)
[^52]: [scripts/t148_printed_laws.py, lines 6–7](../../scripts/t148_printed_laws.py?plain=1#L6-L7), [records/LAB_RECORD.md, line 257](../../records/LAB_RECORD.md?plain=1#L257)
