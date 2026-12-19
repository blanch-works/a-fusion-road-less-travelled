# Can a static field-reversed plasma hold its shape and heat?

> **Fuel** · Deuterium and tritium (D–T)[^1]\
> **Geometry** · Closed magnetic surfaces inside a prolate Hill ellipsoid, radius 1 m and half-length 5 m[^1]\
> **Operating point** · 3.5 T, ions and electrons at 12 keV, plasma gain 10, assumed energy lifetime 0.578 s and 20% reserve[^1]\
> **Last decision** · We parked direct beam transfer (T-241, D39).[^2] Leakage awaits review (D51). The orbit check (T-337) stopped at the published orbit example[^3]\
> **Status** · Parked

## In plain words

A field-reversed configuration (FRC) uses internal plasma current to fold the magnetic field back on itself into a self-contained cigar shape. We found a direct bind: raising the magnetic field enough to retain heating from fusion-born helium shrank the fuel-ion orbits and pushed the design past the available evidence for tilt stability. Scaling a stabilising particle beam to this size demanded prohibitive injection energy, and extrapolations of heat-confinement time fell short. The static design remains parked.[^4]

Because the field lines close inside the plasma, fuel can circulate without hitting an end plate. The layout is appealing: the centre stays free of hardware and the plasma can support high pressure relative to the external magnetic field.

Global tilt turns the long axis of the whole plasma. Wide fuel-ion orbits can help stiffen the plasma against tilting. Unfortunately, strengthening the magnetic field to trap energetic helium nuclei (alpha particles) also tightens the fuel orbits. By the time the reference design retained enough alpha heating, it had outgrown the evidence that it could resist tilting.

A close conducting wall and an injected ion beam could in principle tackle different parts of that motion. However, scaling the simulated beam orbits up to the larger proposed machine called for too much injection energy. Even if shape control were solved, how long the plasma can hold its heat remains a separate open obstacle.

## Design

The separatrix is the boundary surface that divides closed inner field lines from open outer ones. We track fast alpha particles that reach that boundary separately from the heat they deposit before slowing down. The reference fuel mixture contains 5% helium relative to electron density and enough fully stripped carbon[^5] to give an effective charge (Z_eff, a measure of mixture charge) of 1.2,[^6] with the remaining fuel split equally between deuterium and tritium.

Two dimensionless numbers describe the plasma’s size and shape: S* measures the plasma radius in ion inertial lengths (the natural ion response scale), and E is the half-length divided by the radius. The ratio S*/E helps us compare elongated FRCs. In a short, wide plasma, absolute S* also matters because the proposed beam must place its current near the magnetic null (the ring where the field vanishes).[^7]

## Variant cards

### Static Hill · Blocked

The Hill ellipsoid gives an exact analytical field and pressure profile for checking both alpha orbits and heating margins. At 3.5 T, a newborn alpha moving across the field has an orbit radius of 77.0 mm, compared with a reference thermal ion radius of 5.05 mm under the lower thermal-speed convention.[^8] Changing the magnetic field scales both radii by the same factor, so the field alone cannot trap alphas while keeping fuel orbits wide. Retaining the alpha heating margin at this temperature therefore requires an independent method for controlling tilt.

### Hollow current profile · Parked

[Cobb1993] linked a hollow current profile and high pressure at the separatrix with favourable stability.[^9] The snag is maintaining that high pressure right where field lines open toward the ends. The proposed sufficient condition, h·N ≤ 0.36, rested on a restricted set of plasma motions,[^10] where h measures the dip in current per unit radius at the null and N describes the end shape. A viable profile must sustain its edge heat and current and survive general disturbances in a full force-balanced calculation; the current shape alone settles neither point.

### Flow · Parked

Fast plasma flow along the poloidal field accompanied the most encouraging elongated example we considered. [Steinhauer2011, p. 13] reports flow near the Alfvén speed (the natural magnetic wave speed) at S*/E = 16, though only the two lowest wave harmonics (0 and 1) were allowed.[^11] Allowing higher harmonics let the plasma rearrange itself. Fusion output would therefore have to be evaluated using the density, radius and pressure that survive that rearrangement. A driven version would also need to specify the interval between replenishments and the absorbed energy needed to restore flow shear after each relaxation event (plasma rearrangement).[^12]

### Opposing toroidal fields · Parked

In the flowing case, the magnetic field running around the axis reversed direction across the midplane, so flow and opposing toroidal fields were tested together. From [Omelchenko2001, Table I, Fig. 10], we read visually that roughly 20% and 18% of trapped magnetic flux survived in simulation runs R2 and R4, with about 30% of plasma energy left in each.[^13] These are visual estimates from a published simulation. The post-relaxation field and fuel distribution would need to be checked before reusing our static heating calculation—especially the surviving trapped flux, which helps locate the new plasma boundary.

### Passive conducting shell · Parked

Eddy currents induced in a nearby conducting wall can push back against bulk motion of the plasma.[^14] For a short, wide (oblate) plasma, [Belova2001, Fig. 4] found critical midplane wall clearances of 6% and 5% of the plasma radius for different resistivity profiles,[^15] while internal distortions could still grow. The combined shell-and-beam study gives no corresponding numerical clearance.[^16] That narrow gap is a double bind in a proposed reactor: it has to house wall protection and cooling, and it widens as the plasma shrinks while its current decays. Ports and joints must also preserve conducting paths around the ends of the contracting plasma.

### Direct beam · Parked

[Groenewald2025, Figs. 4–7] compared 500 A of 25 keV beam injection against no beam and found that tilt stayed small in the simulated beam case.[^17] Our compact scaling check (T-241) started from a different published operating point and kept the relative orbit size fixed; the resulting injection energy alone ended the check. Because the fraction of current a stabilising beam must carry remains unknown, we left the proposed drag and beam-replacement power estimates unscored. The check therefore gives no power figure for sustaining that current.[^2]

### Modular shell and beam · Parked

[Belova2006a, §3, Figs. 2–3] and [Belova2006b] use a conducting shell to restrain bulk tilt and a beam near the null to control internal kinks. When the plasma current decayed, the plasma shrank away from the shell and tilt returned.[^18] The sustained simulation held the equilibrium current fixed at S* = 18,[^19] whereas matching our reference volume and pressure in a compact shape gave S* = 173.[^20] Splitting the reactor into small hot modules brings S* closer to the simulated value, yet even with full alpha heating the small module missed its preliminary thermal screen.[^21] See [dossier 15](15_frc_necklace.md).

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-231|Is the reference field usable?|Hill force balance and conserved quantities on reference orbits|Force error 8.1 × 10⁻¹⁰, energy drift 2.1 × 10⁻⁹.[^22]|Computed|Preliminary|
|T-232|How many alphas reach the separatrix promptly?|Full orbits, independent trajectories and step refinement|By 5 µs, 24,089 of 65,536 at 3 T and 13,033 of 65,536 at 4 T.[^23]|Computed|Preliminary crossings only|
|T-233|Where is the energy deposited?|Proposed slowing and exterior return calculation|Deferred pending a credible stability route.[^24]|Unrun|Parked hypothesis|
|T-235|Can a conservative lower bound decide the heating question?|Deterministic slowing, angular diffusion and independent quadrature, pure fuel|At 3 T the floor was 42.4% against 41.5% required.[^25]|Computed bound|Preliminary control only|
|T-236|Does dilution change the answer?|Species collision cutoffs, helium and carbon at fixed pressure, pure-fuel recovery|The required field depends on the mixture[^26]|Computed bound|Preliminary|
|T-237|Can the static plasma resist tilt?|Peak mixture density, matched size conventions and classical resistive decay|Initial decay time 48.7 s, dissipation 1.70 MW, tilt control unsupported.[^27]|Computed scales and literature comparison|Preliminary|
|T-241|Can the injector reproduce the compact beam orbits?|Relativistic momentum at fixed relative orbit size and pitch|33.0–73.5 MeV per deuteron against a 1 MeV reference.[^20]|Computed|Preliminary failure before drag calculation|
|T-337|Can an orbit model explain losses in LSX, the hot deuterium experiment?|First reproduce [Steinhauer2025, Fig. 4] with independent integrators and grid refinement|Calculated losses exceeded both published rates[^28]|Computed|Checks verified through stage 2, reproduction unresolved[^29]|

**Dilution.** With 5% helium and effective charge 1.2, 3 T is unresolved while 3.5 T clears. At 3 T with 10 helium nuclei per 100 electrons and effective charge 1.5, required alpha deposition reaches 102%—more than all the alpha birth energy.[^30] At 4 T, all admissible mixtures clear.[^6]

**Orbit reproduction.** Using pitch-dependent launch limits, our calculated loss rates after allowing one and six midplane cycles were 24.3 and 25.2 kHz,[^31] compared with published rates of 3.24 and 4.42 kHz for the same invariants (conserved orbit quantities).[^32] Our test plan required matching those published rates before adding collisions or applying the model to the LSX experiment.[^33]

### What the published point requires

We scaled the hot LSX deuterium experiment [Hoffman1993, pp. 29 and 35, Fig. 10 and Table III] to a proposed 3 GW D–T example at 3.5 T, radius 1.425 m and length 14.25 m,[^34] holding the plasma-to-coil radius ratio fixed (T-330, T-386, T-388). We set aside 20% of the heating power remaining after radiation for other losses, leaving 80% for the single loss channel under test.[^35] The arithmetic is verified, though the extrapolation is preliminary because it carries empirical fits across changes in heating, temperature and profile.[^36]

|Requirement|Extrapolated total lifetime|Required / extrapolated|Class|
|---|---|---|---|
|Total lifetime, Fig. 10|5.72–8.13 ms|28.1–69.4×|Misses by this factor[^36]|
|Total lifetime, Table III|9.64–13.7 ms|16.7–41.2×|Misses by this factor[^36]|
|One channel, 0.31–0.58 s, Fig. 10|5.72–8.13 ms|38.3–101×|Misses by this factor[^36]|
|One channel, 0.31–0.58 s, Table III|9.64–13.7 ms|22.7–60.0×|Misses by this factor[^36]|

## What stopped it

**Killer 8, global tilt**.[^37] At the reference field, S*/E reached 20.9 against 4.3 in the demonstrated beam simulation,[^27] leaving a gap in stability evidence. Scaling the injector to match orbits demanded 33.0–73.5 MeV per deuteron, exceeding our stop rule of 10× the 1 MeV reference everywhere.[^2]

**Killer 7, heat loss**.[^38] For the larger proposed D–T ring, both LSX extrapolations fall short by more than a factor of ten. Comparing the stricter single-channel allowance against the same extrapolated total lifetimes widens that gap further:[^39] the required lifetime is 22.7 to 101 times the extrapolated lifetime across the two fits.[^39] Our orbit-leakage check (T-337) used a frozen field with unresolved grid and field conventions,[^40] and stopped before adding collisions or comparing with the experiment.[^29]

## What would reopen it

Reopening the static Hill design requires evidence of sustained stability across several modes at the target size with affordable current drive.[^41] For orbit leakage, we need the launch convention, grid and input deck for the published orbit example.[^42] We should also seek near-scale thermal energy transport data at the same density and field.[^38] For a stabilising beam, we first need the required current fraction, current per orbit, coupling and replacement time, stopping if even the optimistic absorbed power exceeds the remaining allowance.[^43]

## Corrections along the way

- In the reference-field check (T-231), we rescaled crossing times using the time to travel one minor radius at the initial speed. The first calculation missed the absolute tolerance on the surface equation at the outward crossing.[^44]
- Using a single collision logarithm and pure fuel (T-235, T-236) had masked how sensitive the marginal field was to species cutoffs and fuel dilution.[^45]
- Restricting the allowed plasma displacements had made hollow current shaping look sufficient for stability.[^10]
- An earlier 200–500× shell estimate applied to advanced fuels and mixed energy-scaling fits; the D–T comparison here uses a separate LSX extrapolation.[^46]

## Trace

D39, D51, R112, H-47 and T-231–237, T-241, T-330, T-337. T-234 concerned internal controls.[^47] Drivers in scripts/ include t231_equilibrium.py, t231_budget.py, t232_prompt.py, t232_cross.py, t235_escape.py, t236_composition.py, t237_hill.py, t241_beam.py, t337_ion_leakage.py, t337_stage2.py and t337_orbits.py. T-337 uses [Slough1995, Table I].[^29] T-330 uses [Hoffman1993, Table I, Fig. 10].[^48] See dossier 14 for the regular hollow shell and dossier 15 for sharing heat between modules.

[^1]: [findings/t237_hill_stability.md, line 9](../../findings/t237_hill_stability.md?plain=1#L9)
[^2]: [records/LAB_RECORD.md, line 354](../../records/LAB_RECORD.md?plain=1#L354)
[^3]: [records/LAB_RECORD.md, line 1211](../../records/LAB_RECORD.md?plain=1#L1211), [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 454](../../records/LAB_RECORD.md?plain=1#L454)
[^4]: [records/LAB_RECORD.md, line 354](../../records/LAB_RECORD.md?plain=1#L354), [records/LAB_RECORD.md, line 1211](../../records/LAB_RECORD.md?plain=1#L1211), [records/LAB_RECORD.md, line 1223](../../records/LAB_RECORD.md?plain=1#L1223), [records/LAB_RECORD.md, line 454](../../records/LAB_RECORD.md?plain=1#L454)
[^5]: [scripts/t236_composition.py, lines 19–28](../../scripts/t236_composition.py?plain=1#L19-L28)
[^6]: [records/LAB_RECORD.md, line 349](../../records/LAB_RECORD.md?plain=1#L349)
[^7]: [findings/frc_options.md, line 39](../../findings/frc_options.md?plain=1#L39), [findings/frc_options.md, line 43](../../findings/frc_options.md?plain=1#L43)
[^8]: [findings/t237_hill_stability.md, line 17](../../findings/t237_hill_stability.md?plain=1#L17)
[^9]: [findings/frc_options.md, line 11](../../findings/frc_options.md?plain=1#L11)
[^10]: [records/LAB_RECORD.md, line 1067](../../records/LAB_RECORD.md?plain=1#L1067)
[^11]: [findings/t237_hill_stability.md, line 27](../../findings/t237_hill_stability.md?plain=1#L27)
[^12]: [notes/frc_test_campaign.md, line 55](../../notes/frc_test_campaign.md?plain=1#L55)
[^13]: [findings/frc_options.md, line 17](../../findings/frc_options.md?plain=1#L17)
[^14]: [notes/t330_frc_line_review.md, line 23](../../notes/t330_frc_line_review.md?plain=1#L23)
[^15]: [findings/frc_options.md, line 23](../../findings/frc_options.md?plain=1#L23)
[^16]: [findings/frc_options.md, line 49](../../findings/frc_options.md?plain=1#L49)
[^17]: [findings/t237_hill_stability.md, line 26](../../findings/t237_hill_stability.md?plain=1#L26)
[^18]: [findings/frc_options.md, line 39](../../findings/frc_options.md?plain=1#L39)
[^19]: [findings/frc_options.md, line 41](../../findings/frc_options.md?plain=1#L41)
[^20]: [findings/direction_d_screens.md, line 20](../../findings/direction_d_screens.md?plain=1#L20)
[^21]: [notes/t330_frc_line_review.md, line 28](../../notes/t330_frc_line_review.md?plain=1#L28)
[^22]: [records/LAB_RECORD.md, line 344](../../records/LAB_RECORD.md?plain=1#L344)
[^23]: [records/LAB_RECORD.md, line 345](../../records/LAB_RECORD.md?plain=1#L345)
[^24]: [records/LAB_RECORD.md, line 346](../../records/LAB_RECORD.md?plain=1#L346)
[^25]: [records/LAB_RECORD.md, line 348](../../records/LAB_RECORD.md?plain=1#L348)
[^26]: [notes/t330_frc_line_review.md, line 18](../../notes/t330_frc_line_review.md?plain=1#L18), [records/LAB_RECORD.md, line 349](../../records/LAB_RECORD.md?plain=1#L349)
[^27]: [records/LAB_RECORD.md, line 350](../../records/LAB_RECORD.md?plain=1#L350)
[^28]: [findings/t337_ion_leakage.md, line 31](../../findings/t337_ion_leakage.md?plain=1#L31), [findings/t337_ion_leakage.md, line 43](../../findings/t337_ion_leakage.md?plain=1#L43), [findings/t337_ion_leakage.md, line 9](../../findings/t337_ion_leakage.md?plain=1#L9), [findings/t337_ion_leakage.md, line 10](../../findings/t337_ion_leakage.md?plain=1#L10)
[^29]: [records/LAB_RECORD.md, line 454](../../records/LAB_RECORD.md?plain=1#L454)
[^30]: [notes/t330_frc_line_review.md, line 18](../../notes/t330_frc_line_review.md?plain=1#L18)
[^31]: [findings/t337_ion_leakage.md, line 31](../../findings/t337_ion_leakage.md?plain=1#L31), [findings/t337_ion_leakage.md, line 43](../../findings/t337_ion_leakage.md?plain=1#L43)
[^32]: [findings/t337_ion_leakage.md, line 9](../../findings/t337_ion_leakage.md?plain=1#L9), [findings/t337_ion_leakage.md, line 10](../../findings/t337_ion_leakage.md?plain=1#L10)
[^33]: [findings/t337_ion_leakage.md, lines 7–11](../../findings/t337_ion_leakage.md?plain=1#L7-L11)
[^34]: [records/LAB_RECORD.md, line 442](../../records/LAB_RECORD.md?plain=1#L442)
[^35]: [notes/t330_frc_line_review.md, line 71](../../notes/t330_frc_line_review.md?plain=1#L71), [notes/t330_frc_line_review.md, line 73](../../notes/t330_frc_line_review.md?plain=1#L73)
[^36]: [records/LAB_RECORD.md, line 442](../../records/LAB_RECORD.md?plain=1#L442), [findings/t388_pulse_pinch_dipole.md, lines 65–72](../../findings/t388_pulse_pinch_dipole.md?plain=1#L65-L72)
[^37]: [report/killers.md, line 39](../killers.md?plain=1#L39), [report/killers.md, line 334](../killers.md?plain=1#L334)
[^38]: [report/killers.md, line 38](../killers.md?plain=1#L38), [report/killers.md, line 352](../killers.md?plain=1#L352)
[^39]: [findings/t388_pulse_pinch_dipole.md, lines 65–72](../../findings/t388_pulse_pinch_dipole.md?plain=1#L65-L72)
[^40]: [findings/t337_ion_leakage.md, line 44](../../findings/t337_ion_leakage.md?plain=1#L44), [findings/t337_ion_leakage.md, line 45](../../findings/t337_ion_leakage.md?plain=1#L45)
[^41]: [findings/t237_hill_stability.md, line 5](../../findings/t237_hill_stability.md?plain=1#L5)
[^42]: [findings/t337_ion_leakage.md, line 11](../../findings/t337_ion_leakage.md?plain=1#L11)
[^43]: [notes/frc_test_campaign.md, line 57](../../notes/frc_test_campaign.md?plain=1#L57)
[^44]: [scripts/t231_equilibrium.py, line 213](../../scripts/t231_equilibrium.py?plain=1#L213), [scripts/t231_equilibrium.py, lines 228–232](../../scripts/t231_equilibrium.py?plain=1#L228-L232), [scripts/t231_equilibrium.py, lines 244–248](../../scripts/t231_equilibrium.py?plain=1#L244-L248), [tests/test_t231_equilibrium.py, lines 192–193](../../tests/test_t231_equilibrium.py?plain=1#L192-L193), [records/LAB_RECORD.md, line 344](../../records/LAB_RECORD.md?plain=1#L344)
[^45]: [notes/publication/supersession_audit.md, line 70](../../notes/publication/supersession_audit.md?plain=1#L70)
[^46]: [notes/t330_frc_line_review.md, line 88](../../notes/t330_frc_line_review.md?plain=1#L88), [notes/publication/supersession_audit.md, line 66](../../notes/publication/supersession_audit.md?plain=1#L66)
[^47]: [notes/publication/test_map.csv, line 235](../../notes/publication/test_map.csv?plain=1#L235)
[^48]: [notes/frc_measured_corner.md, line 36](../../notes/frc_measured_corner.md?plain=1#L36), [notes/frc_measured_corner.md, line 219](../../notes/frc_measured_corner.md?plain=1#L219)
