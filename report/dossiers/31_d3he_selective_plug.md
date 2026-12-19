# Can a selective plug or a levitated ring keep the fuel and shed the products?

> **Fuel** · Deuterium with helium-3, including helium bred from deuterium[^1]\
> **Geometry** · Shallow plugged mirror or levitated dipole[^1]\
> **Operating point** · Mirror comparison at 70 keV for equal fuel numbers and 50 keV for catalysed D–D, central ion density 2 × 10²⁰ m⁻³[^2]\
> **Last decision** · We commissioned a three-layout screen (D26), retained the dipole as a comparator (D27) and deferred it (D30)[^3]\
> **Status** · Conditional

## In plain words

A fusion machine that breeds its own helium-3 has a delicate sorting problem: it must keep the helium-3 fuel, dump spent helium ash, and catch freshly born tritium before too much of it burns. We tested a shallow plugged mirror and compared it with a levitated dipole (a floating magnetic ring). In our calculations, the mirror passed the looser pump-only lifetime test but missed the tighter limit on trapped particles.[^2] Selective tritium removal remains open, and we deferred the dipole.[^4]

The mirror offers an exit at each end, where an electrostatic barrier could reflect fuel ions and a wave could steer tritium towards the outlet. Our pump calculation gave the fuel several seconds of confinement, though it left both the selective wave and the power cost of holding up the barrier unresolved.

A levitated ring wraps the plasma on closed magnetic field lines around the coil. The idea was to sweep selected ions radially outward by matching the frequency at which they drift around the ring. At high plasma pressure, however, even the direction of that drift depends on the particle’s orbit, so the fraction a pump could reach depends on particle paths through the full ring field.[^5]

## Design

In the mirror, collisions can knock passing fuel ions into the dilute barrier region served by the pump. The ratio of trapped to passing ions sets how slowly that pump can run, and our calculation tracks how long the drain takes to deplete each species. Because the loss per escaping ion includes the energy required to climb over the electrostatic plug, the energy confinement time, τ_E, needs its own power balance.[^2] At a plant gain of 3.33, 30% of the generated electricity is recirculated.[^6]

In the dipole, the proposed pump sweeps the frequency of a magnetic disturbance to push selected ions outward. An ion’s natural drift rate depends on its energy and its pitch (the angle between its velocity and the magnetic field). We first asked whether the pressure of fast fusion products alone would drive a wave strong enough to clear the trap unaided.[^7] Throughout, β denotes the ratio of plasma pressure to magnetic pressure.[^8]

## Variant cards

### Selective shallow plug · Conditional

Helium-3 fuel drained first in every case we sampled, while deuterium lasted 1.1–1.9 times as long.[^2] Any serious design therefore has to quote the helium-3 lifetime, even when deuterium makes up most of the inventory. A proposed wave would pick out tritons by their motion in the magnetic field, but our pump test did not demonstrate that selection. The strongest result so far is the fuel lifetime against pumping under the looser barrier-population limit, which still leaves open how much heat escapes alongside the fuel.

### High-field spherical tokamak · Dropped by remit

We kept this proposal on record for its fuel ideas,[^1] which paired self-bred helium-3 with a high-field spherical tokamak. We dropped the layout itself because our remit focuses on less-explored geometries.[^9] Its accompanying suggestions—spin-polarised fuel and energy transfer via nuclear elastic scattering (direct collisions between nuclei)—can be considered separately from vessel shape. We record the proposal here for completeness without assigning any machine assessment, performance threshold, or failure margin.

### Advanced-fuel dipole · Deferred

In our local estimate, a 1 MeV triton drifts at frequencies anywhere from −2.9 to +11.4 kHz, with about 45% of each product population drifting backwards.[^10] How much of that population a frequency sweep would miss remains unknown.[^11] Because a single frequency selects a mixture of pitch and energy, knowing the birth energy alone is not enough—a pump designer also needs the pitch distribution around the ring. The weak natural wave barely shifts ions radially. The driven sweep remains open pending a field calculation that includes plasma pressure and the physical size of the ring shield.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-129|Will the products eject themselves?|Local straight pinch standing in for the ring near peak pressure, with kinetic species and no bounce averaging[^12]|The marginal proton mode saturates after about 0.5–1.5 cm of radial motion, too little for local self-ejection.[^10]|Hand estimate|Preliminary, self-ejection refuted locally|
|T-131|Does the pump leave enough fuel?|Spherical pitch scattering with barrier density iterated, 300 m cell and 6 m barrier[^2]|At trapped/passing ≤1.0, best D–³He and catalysed lifetimes 4.96 and 5.68 s against 2 s required.[^2]|Computed by lab|Preliminary pass, pump only|
|T-132–133|What energy time would the plant need?|Thermal conversion, 10 T, β 0.4, wall reflectivity 0.95, gain 3.33[^13]|D–³He needs 1.28 s clean and 15.8 s with ash held for five energy confinement times (5 τ_E).[^13]|Computed by lab|Verified balance, conditional plant|
|T-134|How much does field matter?|Uniform clean D–³He at β 1 with zero internal field, gain 3.33[^14]|At 10 T and 5 T the requirements were 0.449 and 1.80 s respectively. At a radius of 1 m the corresponding fusion powers per wall area were 84 and 5.25 MW/m².[^14]|Computed by lab|Preliminary scenario grid|
|T-137|How does the ring compare?|Local-field synchrotron losses and confined product pressure|We took 5.1 s from the helium-catalysed D–D dipole design [Kesner2003, Table 2][^15] as an input to separate local comparisons.[^16] It covered 0.11 of the D–³He requirement at β 0.5 and 3 T, and 1.28 times it at β 3.2 and 2.4 T.[^8]|Computed comparison|Preliminary|

The ring comparison assumes a confinement time rather than proving it can be reached. The separate diamagnetic bubble comparison sits in dossier 33.

## What stopped it

**Killer 5, ash inventory.** Slow exhaust can eat away nearly the entire heating benefit of retaining fusion products: at the reference plant point, the ash-retention case above lost ignition altogether.[^17] The mirror plug also missed the stricter barrier-population test: at the shortest pump time of 0.01 s, the trapped-to-passing ratios were 0.69 and 0.60 against a 0.3 limit, making the pump-only lifetimes of 3.9 and 4.8 s at that limit extrapolations.[^2]

**Local dipole blockers, unnumbered.** At the design density, a triton slows to 400 keV in about 0.19 s. The proposed intervention needs about 0.05–0.1 s,[^5] and the pump frequency band overlaps a bulk resonance near 9 kHz.[^10] Using [Kesner2003, Table 3], we estimated just 0.12 m of clearance between the ring shield and the inner edge of the shell producing 80% of fusion power, compared with fusion-proton gyroradii (circling radii) of 0.12–0.26 m[^18] for the 14.7 MeV protons born in deuterium–helium-3 fusion.[^19] The resulting 20–40 MW heat load on the ring remains a hypothesis.[^20]

## What would reopen it

For the mirror, we would add tritons to the wave model and solve for modes that can scatter them selectively,[^21] while keeping the barrier-population limit and charging both plug power and radial losses to the balance.[^2] For the dipole, the first step is a full ring magnetic equilibrium, used to bounce-average particle drifts and count first-orbit strikes before tracing ions through the proposed frequency sweep.[^22]

## Corrections along the way

- We replaced a single vacuum drift frequency with a pitch-dependent range, and noted that the levitated ring lacks the assumed end loss cone.[^10]
- Our deuterium-fuel review reversed an accidental closure inherited from the proton–boron mirror; the D-fuel pump screen still stands.[^23]
- Fixing the electron temperature in advance hid conditional boron solutions; our revised search also recovered the D–³He gain point missed with retained ash.[^24]
- Comparing product escape against the matching plant shows an increase in the required break-even time of 8.5–9.3%.[^13]

## Trace

This chapter covers tests T-129–134 and T-137; decisions D23, D25–27 and D30; and entries C11-V1–V5, R77–79, R83–84, R86, R88–89 and R95–98.[^25] Drivers include scripts/check_stage3a_door.py, scripts/zero_d_advanced_fuels.py, scripts/screen_high_beta_layouts.py and scripts/screen_closed_line_heirs.py. Drift-pumping precedents include [Mynick1994, abstract] and [Khvesyuk2002, p. 254], with the design comparison in [Khvesyuk2002, p. 258, Table 1].[^5] The fuel inventory itself is covered in dossier 32.

[^1]: [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195)
[^2]: [records/LAB_RECORD.md, line 240](../../records/LAB_RECORD.md?plain=1#L240)
[^3]: [records/LAB_RECORD.md, line 1198](../../records/LAB_RECORD.md?plain=1#L1198), [records/LAB_RECORD.md, line 1199](../../records/LAB_RECORD.md?plain=1#L1199), [records/LAB_RECORD.md, line 1202](../../records/LAB_RECORD.md?plain=1#L1202)
[^4]: [records/LAB_RECORD.md, line 1198](../../records/LAB_RECORD.md?plain=1#L1198), [records/LAB_RECORD.md, line 1199](../../records/LAB_RECORD.md?plain=1#L1199), [records/LAB_RECORD.md, line 1202](../../records/LAB_RECORD.md?plain=1#L1202), [records/LAB_RECORD.md, line 899](../../records/LAB_RECORD.md?plain=1#L899), [records/LAB_RECORD.md, line 240](../../records/LAB_RECORD.md?plain=1#L240), [findings/gate_gb_dipole_products_T129.md, line 61](../../findings/gate_gb_dipole_products_T129.md?plain=1#L61), [findings/gate_gb_dipole_products_T129.md, line 69](../../findings/gate_gb_dipole_products_T129.md?plain=1#L69)
[^5]: [records/LAB_RECORD.md, line 898](../../records/LAB_RECORD.md?plain=1#L898)
[^6]: [records/LAB_RECORD.md, line 241](../../records/LAB_RECORD.md?plain=1#L241)
[^7]: [records/LAB_RECORD.md, line 898](../../records/LAB_RECORD.md?plain=1#L898), [records/LAB_RECORD.md, line 904](../../records/LAB_RECORD.md?plain=1#L904)
[^8]: [records/LAB_RECORD.md, line 246](../../records/LAB_RECORD.md?plain=1#L246)
[^9]: [records/LAB_RECORD.md, line 1197](../../records/LAB_RECORD.md?plain=1#L1197)
[^10]: [records/LAB_RECORD.md, line 238](../../records/LAB_RECORD.md?plain=1#L238)
[^11]: [findings/gate_gb_dipole_products_T129.md, line 69](../../findings/gate_gb_dipole_products_T129.md?plain=1#L69)
[^12]: [findings/gate_gb_dipole_products_T129.md, line 15](../../findings/gate_gb_dipole_products_T129.md?plain=1#L15)
[^13]: [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242)
[^14]: [records/LAB_RECORD.md, line 243](../../records/LAB_RECORD.md?plain=1#L243)
[^15]: [notes/fuel_and_structure_survey.md, line 99](../../notes/fuel_and_structure_survey.md?plain=1#L99)
[^16]: [scripts/screen_closed_line_heirs.py, line 93](../../scripts/screen_closed_line_heirs.py?plain=1#L93), [scripts/screen_closed_line_heirs.py, line 104](../../scripts/screen_closed_line_heirs.py?plain=1#L104)
[^17]: [records/LAB_RECORD.md, line 911](../../records/LAB_RECORD.md?plain=1#L911)
[^18]: [findings/gate_gb_dipole_products_T129.md, line 32](../../findings/gate_gb_dipole_products_T129.md?plain=1#L32)
[^19]: [findings/gate_gb_dipole_products_T129.md, line 24](../../findings/gate_gb_dipole_products_T129.md?plain=1#L24), [findings/gate_gb_dipole_products_T129.md, line 32](../../findings/gate_gb_dipole_products_T129.md?plain=1#L32)
[^20]: [records/LAB_RECORD.md, line 910](../../records/LAB_RECORD.md?plain=1#L910)
[^21]: [records/LAB_RECORD.md, line 899](../../records/LAB_RECORD.md?plain=1#L899)
[^22]: [findings/gate_gb_dipole_products_T129.md, line 61](../../findings/gate_gb_dipole_products_T129.md?plain=1#L61), [findings/gate_gb_dipole_products_T129.md, line 69](../../findings/gate_gb_dipole_products_T129.md?plain=1#L69)
[^23]: [records/LAB_RECORD.md, line 894](../../records/LAB_RECORD.md?plain=1#L894)
[^24]: [findings/zero_d_audit_T132.md, line 89](../../findings/zero_d_audit_T132.md?plain=1#L89), [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242)
[^25]: [records/LAB_RECORD.md, line 728](../../records/LAB_RECORD.md?plain=1#L728), [records/LAB_RECORD.md, line 732](../../records/LAB_RECORD.md?plain=1#L732), [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195), [records/LAB_RECORD.md, line 1198](../../records/LAB_RECORD.md?plain=1#L1198)
