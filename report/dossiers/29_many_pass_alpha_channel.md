# Can successive wave crossings deliver alpha energy to the fuel?

> **Fuel** · Protons and boron-11[^1]\
> **Geometry** · Magnetic mirror, ratio 5, half-length 10 m[^2]\
> **Operating point** · 10 T, 300 keV, proton density 8.5 × 10¹⁹ and boron density 1.5 × 10¹⁹ m⁻³[^2]\
> **Last decision** · We closed this route on the receiver and helium selection[^3]\
> **Status** · Closed

## In plain words

We tested whether a fuel ion bouncing back and forth in a magnetic mirror can collect energy over repeated crossings of a wave driven by fusion alphas. Our calculations showed that later crossings could undo earlier gains, while competing waves diverted much of the available power to electrons.[^4] We closed this plant route because too little power reached the fuel and helium removal remained unresolved.[^5]

Orbit calculations showed that ions could keep some of the energy they picked up, but some ions handed much of it right back on later passes. Worse, waves drawing from the same fast alphas competed for power. With the escape cone open, the strongest competitor sent its power to electrons, which can radiate it away. Very little went to the branch that had looked promising on its own. Holding helium behind an end plug weakened the wave drive itself.[^6]

We also checked launching a wave from outside the plasma. One promising frequency reached energetic protons in the calculation, but whether a complete wave field would deliver enough power to the right particles remained open when we closed the plant route.

## Design

This scheme needs three parts: a donor (fast fusion alphas), a carrier (a wave driven by those alphas), and a receiver (the fuel ions that keep the energy). The chosen boron branch, at the fifth harmonic of the alpha circling frequency, had conditionally passed our isolated heating screen.[^7] The next question was whether the alphas would feed that branch instead of another.

An ion leaving the wave zone can remember the wave phase from its previous crossing and undo its own kick when it returns—a bit like pushing a swing out of time. Changing its pitch (the angle between its velocity and the magnetic field) alters its return time. We therefore tracked individual crossings before claiming any steady heating rate. Near the escape boundary, missing escaping orbits can even tip the remaining particles into handing energy back to the wave. Throughout this chapter, “net over bulk” means the signed heating including the escape boundary divided by the bulk-only heating.

## Variant cards

### Many-pass alpha channel · Conditional

We first traced individual alphas crossing a prescribed wave. Even when the spread in ion energies grows, the average kick across all starting phases can still be zero; an absorbing escape boundary then changes which orbits survive for the next pass. With a pair of waves, alphas transferred 0.16–0.32 of their birth energy.[^8] An alpha that escapes has not necessarily surrendered all its energy to the wave, so its remaining kinetic energy must be charged to the exhaust before counting any wave heating.

### Fuel sink · Conditional

The boron branch looked promising because a passing thermal ion can return with its phase scrambled and keep its earlier kick. Restricted to confined boron, our calculation gave a net-over-bulk heating ratio of 1.10 ± 0.18 at 10 m.[^9] Protons behaved differently near the escape boundary, where losing orbits on one side of the resonance can flip the sign of the average work. A valid receiver calculation must therefore track both the returning particles and the energy lost on the previous pass at the same wave amplitude.

### Dressing · Hypothesis

An electric field oscillating at a beat frequency (the difference between two wave frequencies) pushes charged particles around, and their motion creates a secondary field that can partially cancel the imposed one. This screening effect is called dressing. Our uniform-plasma estimate left about 0.68 of the proton heating found for independent particles.[^10] Because the response depends on the spatial shape of the beat and which ions stay resonant, and we never completed the full calculation in the proposed mirror geometry, any design that only passes with independent-particle heating has no established margin here.

### Sidebands and beats · Conditional

The strongest interaction we calculated appeared at a difference frequency: harmonics 13 and 3 produced a beat at 11.002 times the boron gyrofrequency.[^11] Ions could therefore interact strongly with the pair even when each wave alone gave a much smaller response, and the lower harmonic took a share of the energy given up by the higher one.[^11] The imposed waves shared the same direction across the field and we left the angle test open.[^12] This calculation did not establish a freely evolving spectrum of sidebands.

### Receiver access · Open

Sending a wave in from the wall requires a clear path to the resonant layer. At 10 T, the tested even alpha harmonics (4, 6 and 8) reflected at 0.38–0.53 m before reaching the layer at 0.15 m, while odd harmonics 5 and 7 reached the axis without absorption in this model.[^13] The fundamental harmonic avoided that reflection, and the protons absorbing inside its layer had perpendicular energies of 1.2–1.35 MeV.[^14] Those are already very energetic particles. Reaching the layer only settles access; a full calculation of the wave field and competing absorbers is still needed to find the net power delivered to fast protons.

## What was tested

### What survives repeated crossings?

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-050–055|Do kicks accumulate?|80 crossings,[^15] detuning, random turns and independent orbit comparison|At 10⁻³ rad random turn the repeated sample retained 0.99 ± 0.03.[^16] Confined proton net over bulk at 10 m was −0.05 ± 0.26.[^9]|Computed|Verified for prescribed waves|
|T-056–057|How much remains after plasma screening?|Uniform plasma response at the beat frequency and single-branch power balance|Estimated boron heating factor 0.45.[^10] With all column alpha power in the long boron branch, ion-to-electron ratio 141 before screening, 94 with it.[^17]|Computed estimate|Screening hypothesis, preliminary balance|
|T-058–060,077|Can alphas supply the power?|Analytic kick, shared trajectories and escape control|The kernel variance ratio was 0.99994–1.00036.[^18] Single-wave net gain 0.000 ± 0.010.[^19] Paired waves ejected 57–76% in 20 ms.[^8]|Computed|Verified for sampled paths|

### Which waves and particles take the power?

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-061–062,078|Which wave wins?|Single waves versus simultaneous fields, half-step check and coupled power model|Boron heating about 150 times the single-wave result.[^11] Harmonic 3 took 85% of channelled power in the balance.[^20]|Computed|Beat verified, balance preliminary|
|T-063,066–072,092|Can slow helium take power back?|High-energy cutoff, temperature, wave width, wall and field profiles|Narrow waves gave 18% drag.[^21] Transit integration gave 9.0–10.1% for the shelf (flat field region).[^22] Distributed births gave a channelled fraction of 0.42 of alpha power in the parabolic field.[^23]|Computed|Preliminary, shelf claim refuted|
|T-064–065,094|Can a minority ion suppress the competitor?|Linear damping versus a distribution reshaped by heating|Oxygen at 0.003% stopped growth in the fixed distribution.[^24] After heating reshaped the distribution, damping fell to 5 × 10⁻⁴ of linear.[^25]|Computed|Linear damping verified, saturation preliminary|
|T-073–074|Can another mode or radial motion help?|Extended root search and orbit estimate|No unstable harmonic 15.[^26] Transferring 3 MeV moved an alpha 5 cm at radius 0.2 m.[^27]|Computed search, hand displacement|Verified search, preliminary displacement|
|T-075–076|Can an external pump feed the beat?|Resonance position and field threshold|The pump estimate needed about 1.5 × 10⁶ V/m of fast wave.[^28]|Hand|Preliminary|
|T-079–080|Does the proton edge absorb?|Empty-cone distribution and electron damping cross-check|Waves sit 0.8–0.9% above the midplane second-order proton resonance.[^29] Net over bulk −0.94 for harmonic 13, signed convergence untested.[^29]|Computed|Verified one-pass calculation|
|T-109–110,118–119,121,125|Does the low-energy boundary feed the waves?|Open cone, all births in it lost, matched windows and parabolic bounce averaging|In the parabolic well the shares to waves and exhaust were 39.6% and 59.5% without the parallel-energy window, and 67.7% and 30.4% with it.[^30]|Computed|Preliminary open-cone split, [cold-helium door](30_cold_helium_door.md) withdrawn|

### Can we reach the receiver from outside?

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-111,120,122|Can an imposed wave reach protons?|Radial propagation, relativistic resonance and fundamental control|The values 0.12 and 0.16 are parallel refractive indices, the parallel wavenumber times light speed divided by angular frequency.[^31] At parallel refractive index (along the field) 0.12 the fourth-harmonic absorption ratio fell to 1.4 × 10⁻⁶.[^32] Fundamental reached the axis with 2.2 e-foldings of power attenuation at 0.16.[^14] Each e-folding divides power by e, leaving a fraction exp(−2.2) at the axis.[^14]|Computed|Preliminary exception|
|T-123|Do the proposed dimensions fit?|Envelope length against cell length|30.6 m of field in a 20 m cell.[^33]|Hand audit|Preliminary audit, geometry rejected|

## What stopped it

**Beat-wave fuel receiver.** The preliminary open-cone balance (T-062) gave an ion-to-electron power ratio of 0.2 against 27 and a heating merit score (measuring how heating splits between ions and electrons) of −4.0 against +0.35.[^34] The targets are 27 for the ion-to-electron power ratio and +0.35 for the heating merit.[^34] We verified the [Ochs2024] thermal benchmark,[^35] and the merit score remains the result of the original open-cone balance.[^20] That model omitted the proton edge contribution and used a single beat coupling.[^36] In the preliminary plugged case with helium retained, harmonics 5 and 13 stopped growing and harmonic 3 grew only weakly.[^6] We stopped extrapolating from the open cone to a reactor.[^37]

**Killer 5, ash inventory.** Slowing-down drag consumed 7.0–9.2% of the power alphas delivered to the waves, against a 3.6% allowance in the longer-residence case.[^38] At 92–128 ms residence time, drag returns power to electrons whose 3.6% allowance covers every loss route combined.[^39] Helium removal therefore controls the sign of the net transfer. **Killer 17, perpendicular cooling**, captures how an ion can give up cross-field energy yet still carry parallel energy out the ends: the parabolic midplane case sent 33.8% to the waves and lost 66.0% with escaping helium.[^30] The receiver access failure has no numbered killer of its own.

## What would reopen it

The most direct unresolved receiver test is a full-wave calculation at the fundamental layer that includes competing alpha absorption.[^40] Even a positive result there would still need a signed power balance with collisions replenishing the proton boundary and a working helium outlet.[^41] The earlier isolated boron calculation cannot settle those points.

## Corrections along the way

**Repeated kicks.** We raised the predicted boron phase-memory threshold—the wave amplitude at which half the energy gain survives 80 crossings[^15]—after finding our first estimate was low by 2.4–2.5×.[^15] We express the field amplitude a as a fraction of the model’s saturation field.[^42] We estimated plasma screening but left the self-consistent beat field uncomputed.[^43] Letting waves share ion orbits changed the escape fraction and overturned the assumption that a single wave would empty the trap.[^44]

**Power division.** We revised the power balance using the calculated beat coupling.[^45] A thermal (Maxwellian) damping rate did not hold once the minority absorber heated up.[^25]

**Field shape.** We withdrew the flat-shelf estimate (T-092) and integrated the full transit through the shelf. A perfectly reflecting wall was a separate assumption.[^46] Distributing alpha births along the column showed that launching only at the midplane overstated the available wave share.[^47]

**Coil geometry.** The coil check left out scattering, and the required field envelope exceeded the available cell length.[^48]

**Escape boundary.** We replaced a single midplane energy cutoff with a local limit inside each wave zone[^49] and isolated the benefit of the parallel-energy window.[^50] A parabolic field reduced the energy transfer, and our attempt to return alphas born inside the escape cone stalled.[^30]

**Access.** The axial estimate omitted relativistic detuning, and our blanket conclusion on wave access missed the fundamental harmonic.[^51] That earlier conclusion was too sweeping across harmonics, because the fundamental did reach the axis.[^14]

## Trace

This chapter covers tests T-010, T-050–092, T-094, T-100, T-107–111, T-118–123 and T-125; decisions D1–14 and D21; hypotheses H-05 and H-07–15; and proposals R1–33, R51–58 and R62–66.[^52] Tests T-081–085 remained unfinished, T-086–091 were support work, and T-108 lacks reviewed, tracked evidence.[^53]

Drivers under scripts/ include run_stage3a_multibounce.py, estimate_stage3a_dressing.py, run_stage3a_alpha_channel.py, run_stage3a_fuel_sink.py, estimate_stage3a_cross_beat.py, model_stage3a_branch_competition.py, model_stage3a_minority_saturation.py and check_stage3a_compressional_wave.py. References include [Qin2026] for the starting wave hypothesis[^54] and [Ochs2022] with [Ochs2024] for the balance.[^55]

[^1]: [records/LAB_RECORD.md, line 120](../../records/LAB_RECORD.md?plain=1#L120), [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^2]: [findings/stage3a_s6a_alpha_channel.md, line 38](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L38)
[^3]: [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^4]: [records/LAB_RECORD.md, line 159](../../records/LAB_RECORD.md?plain=1#L159), [records/LAB_RECORD.md, line 160](../../records/LAB_RECORD.md?plain=1#L160), [records/LAB_RECORD.md, line 163](../../records/LAB_RECORD.md?plain=1#L163), [records/LAB_RECORD.md, line 187](../../records/LAB_RECORD.md?plain=1#L187), [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171)
[^5]: [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193), [findings/stage3a_s6a_alpha_channel.md, line 20](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L20), [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171), [records/LAB_RECORD.md, line 119](../../records/LAB_RECORD.md?plain=1#L119), [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171), [findings/stage3a_s6a_alpha_channel.md, line 617](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L617), [findings/stage3a_s6a_alpha_channel.md, line 622](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L622), [records/LAB_RECORD.md, line 209](../../records/LAB_RECORD.md?plain=1#L209), [records/LAB_RECORD.md, line 1174](../../records/LAB_RECORD.md?plain=1#L1174)
[^6]: [records/LAB_RECORD.md, line 209](../../records/LAB_RECORD.md?plain=1#L209)
[^7]: [findings/stage3a_s6a_alpha_channel.md, line 3](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L3)
[^8]: [records/LAB_RECORD.md, line 186](../../records/LAB_RECORD.md?plain=1#L186)
[^9]: [records/LAB_RECORD.md, line 163](../../records/LAB_RECORD.md?plain=1#L163)
[^10]: [records/LAB_RECORD.md, line 165](../../records/LAB_RECORD.md?plain=1#L165)
[^11]: [records/LAB_RECORD.md, line 187](../../records/LAB_RECORD.md?plain=1#L187)
[^12]: [records/LAB_RECORD.md, line 194](../../records/LAB_RECORD.md?plain=1#L194)
[^13]: [records/LAB_RECORD.md, line 220](../../records/LAB_RECORD.md?plain=1#L220)
[^14]: [records/LAB_RECORD.md, line 231](../../records/LAB_RECORD.md?plain=1#L231)
[^15]: [records/LAB_RECORD.md, line 159](../../records/LAB_RECORD.md?plain=1#L159)
[^16]: [records/LAB_RECORD.md, line 160](../../records/LAB_RECORD.md?plain=1#L160)
[^17]: [records/LAB_RECORD.md, line 166](../../records/LAB_RECORD.md?plain=1#L166)
[^18]: [records/LAB_RECORD.md, line 167](../../records/LAB_RECORD.md?plain=1#L167)
[^19]: [records/LAB_RECORD.md, line 169](../../records/LAB_RECORD.md?plain=1#L169)
[^20]: [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171)
[^21]: [records/LAB_RECORD.md, line 177](../../records/LAB_RECORD.md?plain=1#L177)
[^22]: [records/LAB_RECORD.md, line 180](../../records/LAB_RECORD.md?plain=1#L180), [records/LAB_RECORD.md, line 201](../../records/LAB_RECORD.md?plain=1#L201)
[^23]: [records/LAB_RECORD.md, line 181](../../records/LAB_RECORD.md?plain=1#L181)
[^24]: [records/LAB_RECORD.md, line 174](../../records/LAB_RECORD.md?plain=1#L174)
[^25]: [records/LAB_RECORD.md, line 203](../../records/LAB_RECORD.md?plain=1#L203)
[^26]: [records/LAB_RECORD.md, line 182](../../records/LAB_RECORD.md?plain=1#L182)
[^27]: [records/LAB_RECORD.md, line 183](../../records/LAB_RECORD.md?plain=1#L183)
[^28]: [records/LAB_RECORD.md, line 185](../../records/LAB_RECORD.md?plain=1#L185)
[^29]: [records/LAB_RECORD.md, line 188](../../records/LAB_RECORD.md?plain=1#L188)
[^30]: [records/LAB_RECORD.md, line 234](../../records/LAB_RECORD.md?plain=1#L234)
[^31]: [records/LAB_RECORD.md, line 229](../../records/LAB_RECORD.md?plain=1#L229), [records/LAB_RECORD.md, line 231](../../records/LAB_RECORD.md?plain=1#L231)
[^32]: [records/LAB_RECORD.md, line 229](../../records/LAB_RECORD.md?plain=1#L229)
[^33]: [records/LAB_RECORD.md, line 232](../../records/LAB_RECORD.md?plain=1#L232)
[^34]: [findings/stage3a_s6a_alpha_channel.md, line 20](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L20), [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171)
[^35]: [records/LAB_RECORD.md, line 119](../../records/LAB_RECORD.md?plain=1#L119)
[^36]: [findings/stage3a_s6a_alpha_channel.md, line 617](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L617), [findings/stage3a_s6a_alpha_channel.md, line 622](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L622)
[^37]: [records/LAB_RECORD.md, line 1174](../../records/LAB_RECORD.md?plain=1#L1174)
[^38]: [records/LAB_RECORD.md, line 172](../../records/LAB_RECORD.md?plain=1#L172)
[^39]: [findings/stage3a_s6a_alpha_channel.md, line 23](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L23)
[^40]: [findings/stage3a_s6a_alpha_channel.md, line 530](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L530)
[^41]: [findings/stage3a_s6a_alpha_channel.md, line 602](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L602), [records/LAB_RECORD.md, line 1183](../../records/LAB_RECORD.md?plain=1#L1183), [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^42]: [findings/stage3a_s3b_multibounce.md, line 24](../../findings/stage3a_s3b_multibounce.md?plain=1#L24), [src/opentrap/multibounce.py, line 459](../../src/opentrap/multibounce.py?plain=1#L459)
[^43]: [records/LAB_RECORD.md, line 190](../../records/LAB_RECORD.md?plain=1#L190)
[^44]: [records/LAB_RECORD.md, line 169](../../records/LAB_RECORD.md?plain=1#L169), [records/LAB_RECORD.md, line 186](../../records/LAB_RECORD.md?plain=1#L186)
[^45]: [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171), [records/LAB_RECORD.md, line 187](../../records/LAB_RECORD.md?plain=1#L187)
[^46]: [records/LAB_RECORD.md, line 180](../../records/LAB_RECORD.md?plain=1#L180), [records/LAB_RECORD.md, line 201](../../records/LAB_RECORD.md?plain=1#L201), [records/LAB_RECORD.md, line 179](../../records/LAB_RECORD.md?plain=1#L179)
[^47]: [findings/stage3a_s6a_alpha_channel.md, line 625](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L625)
[^48]: [records/LAB_RECORD.md, line 227](../../records/LAB_RECORD.md?plain=1#L227), [records/LAB_RECORD.md, line 232](../../records/LAB_RECORD.md?plain=1#L232)
[^49]: [records/LAB_RECORD.md, line 219](../../records/LAB_RECORD.md?plain=1#L219), [records/LAB_RECORD.md, line 228](../../records/LAB_RECORD.md?plain=1#L228)
[^50]: [records/LAB_RECORD.md, line 230](../../records/LAB_RECORD.md?plain=1#L230)
[^51]: [records/LAB_RECORD.md, line 229](../../records/LAB_RECORD.md?plain=1#L229), [records/LAB_RECORD.md, line 231](../../records/LAB_RECORD.md?plain=1#L231)
[^52]: [records/LAB_RECORD.md, line 805](../../records/LAB_RECORD.md?plain=1#L805), [records/LAB_RECORD.md, line 815](../../records/LAB_RECORD.md?plain=1#L815), [records/LAB_RECORD.md, line 816](../../records/LAB_RECORD.md?plain=1#L816), [records/LAB_RECORD.md, line 848](../../records/LAB_RECORD.md?plain=1#L848), [records/LAB_RECORD.md, line 866](../../records/LAB_RECORD.md?plain=1#L866), [records/LAB_RECORD.md, line 881](../../records/LAB_RECORD.md?plain=1#L881)
[^53]: [records/LAB_RECORD.md, line 217](../../records/LAB_RECORD.md?plain=1#L217)
[^54]: [records/LAB_RECORD.md, line 790](../../records/LAB_RECORD.md?plain=1#L790)
[^55]: [findings/MINOR_FINDINGS.md, line 60](../../findings/MINOR_FINDINGS.md?plain=1#L60)
