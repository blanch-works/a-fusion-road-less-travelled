# Can a liner hold the fuel long enough to burn, and can it preserve spin alignment?

> **Fuel** · Equal deuterium and tritium in the liquid-liner model[^1]\
> **Geometry** · Cylindrical liquid piston, detached magnetic column and compressed polarised targets[^2]\
> **Operating point** · Liquid stroke up to 2 GJ and 500 m/s.[^3] Polarised gas judged at spin multiplier G ≥ 1.40[^4]\
> **Last decision** · We closed the liquid cycle.[^5] The preheat review left polarised MagLIF open[^6]\
> **Status** · Conditional

## In plain words

We closed the proposed liquid-liner cycle because the fuel expands too quickly to repay the energy put into the stroke.[^7] In this layout, a moving cylindrical liquid sleeve compresses the fuel gas and its trapped magnetic field, then rebounds to return some of its launch energy. In a separate assessment of fuel with aligned nuclear spins, the verdict remains open because it depends on what happens during laser preheating.[^8]

Everything in the liquid-liner design turns on how long the sleeve lingers near its smallest radius. Unfortunately for the heat balance, the sleeve reverses fastest precisely when the fuel is hot enough to burn well. Within affordable stroke energies, the fuel expands long before fusion output can repay the launch energy. Holding the gas off the wall with a magnetic field buys more burn time, but it shifts the burden onto a demanding coil and a rapid fuel supply.

Aligning the nuclear spins of the fuel beforehand could raise the fusion reaction rate during a short pulse. The open question is how much of that alignment survives when a laser first heats and disturbs the gas.

## Design

Our liquid-liner calculation follows an incompressible liquid annulus coasting inward under its own momentum, braked by the rising gas pressure and magnetic pressure inside. We set the initial magnetic field so that ideal compression would reach 55 T at the design radius.[^9] Every comparison starts from the same initial kinetic energy, E₀, so changing the heat losses can also shift the minimum turning radius.[^10] We measure the return on the stroke as fusion yield divided by E₀, and report recovered mechanical energy separately.

The proposed detached-line layout starts with fuel already hot at 10 keV, taking no credit for compression,[^11] and uses a corrugated magnetic field (a sequence of magnetic bottlenecks) to slow fuel escape along the bore. The fill gain used to choose the dwell time divides the depleted fusion yield by the initial thermal energy. Because the burn rate stays constant if density is held fixed, the refuelled calculation keeps that rate steady throughout the dwell.[^12] Driver gain accounts for the net cost of driving the pulse after energy recovery.

The question for magnetised liner inertial fusion (MagLIF, where a cylindrical metal liner crushes laser-preheated, magnetised fuel) is narrower. Here, G is the spin multiplier—the factor by which nuclear-spin alignment changes the reaction rate during burn. On its own, G says nothing about how much energy is returned to the driver.

## Variant cards

### Liquid piston liner · Closed as sized

Rebound returns some of the sleeve's kinetic energy for the next shot, reaching a recovery fraction of 0.934 in the leading sodium case.[^13] Even so, the unrecovered mechanical energy exceeded the electrical energy available from that shot.[^14] The sealed sodium stroke peaks at 6.02 keV and 2.48 TW,[^15] whereas the sealed lead–lithium stroke peaks after turnaround at 29.7 keV and 3.05 petawatts (PW).[^16] At 204 GJ, that lead–lithium stroke gives a gain of 6.77.[^17] In a capped-stress case, the leakage calculation gives a gain of 0.016 on stored energy.[^18] In these extreme regimes, the magnetic skin depth reaches 171 times the minimum radius and pressure reaches 3,510 times the liquid's bulk modulus, far outside the model's assumptions of thin magnetic diffusion and incompressible flow.[^19]

### Free or detached line · Hardware parked

Using a magnetic field to hold the plasma away from the liner keeps hot gas off the material surface, but transfers the pulse load to the coil. At 90% energy recovery, all 24 plasma passes rely on fuel replenishment,[^20] so maintaining density matters throughout the burn. Even with a wall that could survive the pulse, the layout would still need rapid refuelling, a way to stop electrical current crowding near the conductor surface, and external structural support against the magnetic pressure.

### Polarised MagLIF · Open

In the published D–T preheat simulation, the gas reached a mean temperature of 600 eV after 25 ns [Sefkow2014, p. 11, Fig. 13].[^6] That 25 ns interval measures temperature equilibration; how long the fuel spends hot inside a disturbed magnetic field is unknown. From the published state, we inferred a final stagnation field of about 18,800 T by hand.[^6] A final field that strong could keep late spin wobble small, but it cannot restore alignment already lost during preheating. The more detailed published gas history covers deuterium alone and plots magnetic field magnitude [Sefkow2014, pp. 6–10, Fig. 6]. What is missing is how rapidly the field direction turns along each reacting ion's path through the heated gas; a time history of field strength alone leaves that rotation undetermined.

### Compressed aligned target · Yield rejected as sized

This proposed jet- or liner-compressed target starts with spin-aligned fuel in a smooth axial magnetic field. As specified, the cylinder holds 1.02 × 10¹⁹ ions,[^21] so burning every ion in the cylinder still falls short of the proposed energy output. Steering the fusion alpha particles with spin alignment also cuts both ways: launching alphas across the field helps keep them from escaping out the ends, but can send more orbits through the cylindrical side. In our uniform-birth circle check, radial alpha retention dropped by 7.09 percentage points.[^21] A combined radial and axial trapping calculation has not yet been run.[^22]

## What was tested

Our [detached-line and wall tests](11_passive_mirrors_and_dense_lines.md) (T-345) ruled out bare walls and light sleeves, and even the magnetically separated designs that passed the plasma checks exceeded the hardware limits.[^23]

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-348|Can the moving liquid sustain the burn?|Free stroke with burn, end loss and heat conduction, checked against a stationary liner[^24]|Best gain 0.067 in the design limits and 0.48 up to 5 GJ.[^25] Required gain ≥ 2.[^26]|Computed|Verified model, failed|
|T-352|Does the small compressed target hold enough fuel?|Inventory and complete-burn ceiling checked against the proposed yield|0.0426 mg gives at most 14.4 MJ[^21] against 100 MJ requested.[^27]|Computed arithmetic|Verified sizing failure|
|T-352|Does polarisation survive laser preheating of MagLIF gas?|Assumed gas history with a change of spin-loss law in the collisional regime|G spans 1.24–1.50 with 40 of 48 at or above 1.40.[^28]|Computed surrogate|Numerical checks verified, physics unresolved|
|T-371|Does the published trajectory decide it?|Assume the gas spent all 25 ns at the final preheat state[^6]|For a field direction changing by one radian over 0.5 or 1 mm, the estimated preheat-only ceilings were G ≈ 1.31 and 1.45 respectively.[^6]|Unchecked hand estimates|Unresolved|

## What stopped it

**Killer 16, dwell and survival**.[^29] The 1.68 GJ sodium case spends only 0.036 ms near minimum radius, against 1.36 ms needed at constant turnaround power.[^30] Even switching off every modelled loss raises gain to only 0.21.[^31] For the detached line, the lowest unsupported coil stress is 1.60 GPa and the lowest single-sheet temperature rise is 927 K against a 500 K limit.[^32]

**Killer 11, spin loss**,[^33] remains unresolved for the gas fill because our trial histories straddle the required spin multiplier. The small compressed target hits a separate fuel-inventory limit with no killer number of its own: at 30% burn, the proposed yield requires 0.987 mg of fuel.[^34]

## What would reopen it

Reopening the liquid cycle requires showing dwell time, refuelling, wall survival and net energy recovery together on a repeatable pulse.[^29] Moving the detached line to orbit calculations requires a priced fuel supply, a graded winding and external structural support for 1.6–8 GPa.[^35]

Assessing polarised MagLIF requires tracking the surviving fuel through preheat and compression with density, ion temperature and magnetic field direction (or firm bounds on how sharply the field turns). A checked collisional spin-loss rate must then give a robust G ≥ 1.40 to pass, or G < 1.25 to stop.[^8]

## Corrections along the way

- The detached line's fixed-density gains rely on refuelling; without it, every plasma pass at 0.9 recovery disappears.[^36]
- Replacing an assumed 0.4 ms dwell with a moving-piston calculation cut the dwell to 0.03–0.04 ms at the proposed radius within the energy limit. Including the assumed mirror cells shortened the line by a factor of 3, which still left too little time to burn.[^37] At 5 cm radius and up to 2 GJ, the undriven rebound still capped gain at 0.07.[^38]
- We corrected the estimated stagnation deuteron orbit radius to 2.89 µm.[^39] Earlier, applying the collisionless wobble rule throughout had driven G down to 1.00 in regimes where collisions interrupt the orbit.[^40]
- The equilibration time reported in [Sefkow2014] does not on its own determine how long the gas is exposed to a turning magnetic field.[^6]

## Trace

D53, R159, T-345, T-348, T-352 and T-371. C18-21 groups the aligned gas and ice proposals.[^2] The separate dense single-fill and isobaric tests R153–154 belong to dossier 11.[^41] Drivers scripts/t345_dense_line.py, scripts/t348_liner_cycle.py and scripts/t352_pulse_batch.py.

[Slutz2009] supplies scaling contours.[^42] The preheat study [Sefkow2014, pp. 11 and 14, Fig. 13 and Table II] supplies the D–T gas snapshots.[^43] The solid-layer history includes a different fuel population [Sefkow2014, pp. 11–13, Figs. 14–17].

[^1]: [findings/t348_liner_cycle.md, line 52](../../findings/t348_liner_cycle.md?plain=1#L52)
[^2]: [report/audit/evidence_for_release.md, line 301](../audit/evidence_for_release.md?plain=1#L301)
[^3]: [findings/t348_liner_cycle.md, line 15](../../findings/t348_liner_cycle.md?plain=1#L15)
[^4]: [records/LAB_RECORD.md, line 974](../../records/LAB_RECORD.md?plain=1#L974)
[^5]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^6]: [records/LAB_RECORD.md, line 482](../../records/LAB_RECORD.md?plain=1#L482)
[^7]: [findings/t348_liner_cycle.md, line 35](../../findings/t348_liner_cycle.md?plain=1#L35), [findings/t348_liner_cycle.md, line 15](../../findings/t348_liner_cycle.md?plain=1#L15), [findings/t348_liner_cycle.md, line 16](../../findings/t348_liner_cycle.md?plain=1#L16), [findings/t348_liner_cycle.md, line 14](../../findings/t348_liner_cycle.md?plain=1#L14)
[^8]: [findings/t352_pulse_batch.md, line 32](../../findings/t352_pulse_batch.md?plain=1#L32), [records/LAB_RECORD.md, line 482](../../records/LAB_RECORD.md?plain=1#L482)
[^9]: [findings/t348_liner_cycle.md, line 49](../../findings/t348_liner_cycle.md?plain=1#L49)
[^10]: [findings/t348_liner_cycle.md, line 47](../../findings/t348_liner_cycle.md?plain=1#L47)
[^11]: [findings/t345_dense_line.md, line 5](../../findings/t345_dense_line.md?plain=1#L5)
[^12]: [findings/t345_dense_line.md, line 93](../../findings/t345_dense_line.md?plain=1#L93), [findings/t386_review4_checks.md, line 33](../../findings/t386_review4_checks.md?plain=1#L33)
[^13]: [findings/t348_liner_cycle.md, line 102](../../findings/t348_liner_cycle.md?plain=1#L102)
[^14]: [findings/t348_liner_cycle.md, line 129](../../findings/t348_liner_cycle.md?plain=1#L129)
[^15]: [findings/t348_liner_cycle.md, line 87](../../findings/t348_liner_cycle.md?plain=1#L87)
[^16]: [findings/t348_liner_cycle.md, line 87](../../findings/t348_liner_cycle.md?plain=1#L87), [findings/t386_review4_checks.md, line 57](../../findings/t386_review4_checks.md?plain=1#L57)
[^17]: [findings/t348_liner_cycle.md, line 92](../../findings/t348_liner_cycle.md?plain=1#L92)
[^18]: [findings/t348_liner_cycle.md, line 14](../../findings/t348_liner_cycle.md?plain=1#L14), [findings/t348_liner_cycle.md, line 25](../../findings/t348_liner_cycle.md?plain=1#L25), [findings/t348_liner_cycle.md, line 18](../../findings/t348_liner_cycle.md?plain=1#L18)
[^19]: [records/LAB_RECORD.md, line 497](../../records/LAB_RECORD.md?plain=1#L497), [findings/t386_review4_checks.md, line 70](../../findings/t386_review4_checks.md?plain=1#L70)
[^20]: [findings/t386_review4_checks.md, line 38](../../findings/t386_review4_checks.md?plain=1#L38)
[^21]: [findings/t352_pulse_batch.md, line 56](../../findings/t352_pulse_batch.md?plain=1#L56)
[^22]: [findings/t352_pulse_batch.md, line 160](../../findings/t352_pulse_batch.md?plain=1#L160)
[^23]: [findings/t345_dense_line.md, line 10](../../findings/t345_dense_line.md?plain=1#L10), [findings/t345_dense_line.md, line 74](../../findings/t345_dense_line.md?plain=1#L74), [findings/t345_dense_line.md, line 20](../../findings/t345_dense_line.md?plain=1#L20), [findings/t345_dense_line.md, line 22](../../findings/t345_dense_line.md?plain=1#L22), [findings/t345_dense_line.md, line 14](../../findings/t345_dense_line.md?plain=1#L14), [findings/t386_review4_checks.md, lines 37–38](../../findings/t386_review4_checks.md?plain=1#L37-L38)
[^24]: [findings/t348_liner_cycle.md, line 35](../../findings/t348_liner_cycle.md?plain=1#L35)
[^25]: [findings/t348_liner_cycle.md, line 15](../../findings/t348_liner_cycle.md?plain=1#L15), [findings/t348_liner_cycle.md, line 16](../../findings/t348_liner_cycle.md?plain=1#L16)
[^26]: [findings/t348_liner_cycle.md, line 14](../../findings/t348_liner_cycle.md?plain=1#L14)
[^27]: [scripts/t352_pulse_batch.py, line 137](../../scripts/t352_pulse_batch.py?plain=1#L137)
[^28]: [findings/t352_pulse_batch.md, line 32](../../findings/t352_pulse_batch.md?plain=1#L32)
[^29]: [report/killers.md, line 43](../killers.md?plain=1#L43), [report/killers.md, line 386](../killers.md?plain=1#L386), [report/killers.md, line 409](../killers.md?plain=1#L409)
[^30]: [findings/t348_liner_cycle.md, line 24](../../findings/t348_liner_cycle.md?plain=1#L24), [findings/t348_liner_cycle.md, line 102](../../findings/t348_liner_cycle.md?plain=1#L102)
[^31]: [findings/t348_liner_cycle.md, line 24](../../findings/t348_liner_cycle.md?plain=1#L24)
[^32]: [findings/t345_dense_line.md, line 16](../../findings/t345_dense_line.md?plain=1#L16), [findings/t345_dense_line.md, line 17](../../findings/t345_dense_line.md?plain=1#L17)
[^33]: [report/killers.md, line 42](../killers.md?plain=1#L42)
[^34]: [scripts/t352_pulse_batch.py, line 137](../../scripts/t352_pulse_batch.py?plain=1#L137), [findings/t352_pulse_batch.md, line 56](../../findings/t352_pulse_batch.md?plain=1#L56)
[^35]: [findings/t345_dense_line.md, line 20](../../findings/t345_dense_line.md?plain=1#L20), [findings/t345_dense_line.md, line 21](../../findings/t345_dense_line.md?plain=1#L21), [findings/t345_dense_line.md, line 22](../../findings/t345_dense_line.md?plain=1#L22)
[^36]: [findings/t345_dense_line.md, line 22](../../findings/t345_dense_line.md?plain=1#L22)
[^37]: [findings/t348_liner_cycle.md, line 143](../../findings/t348_liner_cycle.md?plain=1#L143), [findings/t348_liner_cycle.md, line 144](../../findings/t348_liner_cycle.md?plain=1#L144), [findings/t348_liner_cycle.md, line 145](../../findings/t348_liner_cycle.md?plain=1#L145)
[^38]: [findings/t348_liner_cycle.md, lines 143–145](../../findings/t348_liner_cycle.md?plain=1#L143-L145)
[^39]: [findings/t352_pulse_batch.md, line 39](../../findings/t352_pulse_batch.md?plain=1#L39)
[^40]: [findings/t352_pulse_batch.md, line 148](../../findings/t352_pulse_batch.md?plain=1#L148)
[^41]: [report/audit/evidence_for_release.md, line 297](../audit/evidence_for_release.md?plain=1#L297)
[^42]: [findings/t352_pulse_batch.md, line 141](../../findings/t352_pulse_batch.md?plain=1#L141)
[^43]: [notes/publication/references.csv, line 231](../../notes/publication/references.csv?plain=1#L231), [records/LAB_RECORD.md, line 482](../../records/LAB_RECORD.md?plain=1#L482)
