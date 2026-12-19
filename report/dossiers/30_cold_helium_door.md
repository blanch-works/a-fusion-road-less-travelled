# Can a cold helium outlet remove ash and keep the fuel?

> **Fuel** · Protons and boron-11[^1]\
> **Geometry** · Tandem mirror with a pumped thermal barrier[^2]\
> **Operating point** · Barrier field 3 T, central cell 300 m, barrier 6 m in the reference drain comparison[^3]\
> **Last decision** · We closed the route on helium selection and the receiver[^4]\
> **Status** · Closed

## In plain words

We tested whether a radio-frequency coil could steer cooled helium ash into a pump while leaving the fuel ions behind. In our calculations, switching the coil off changed fuel drainage by only about 10% or less:[^5] ordinary collisions were already scattering fuel into the pump.[^6] We closed this route because we had neither a selective helium outlet nor a demonstrated receiver for the wave power.[^4]

Keeping the pump selective turned out to be the central obstacle. Although the coil could favour helium in an idealised calculation, everyday collisions still knocked fuel ions into trapped orbits that the pump then emptied. Dialling the pump down did not rescue it, because trapped particles built up in the barrier and drove the collision rate higher.

Stretching the machine bought more fuel lifetime, yet even at the reference length the lifetime against pumping alone missed the target used for self-heating. Electrical break-even carries a different target. Our closure rested on the missing selective outlet and the lack of a demonstrated wave receiver.

## Design

In an open mirror, helium can escape out the ends once waves strip away its perpendicular energy, but fuel ions escape through the same loss cone. Adding a positive electrostatic plug at each end reflects positive ions travelling along the field; because helium carries twice the charge of a proton, the plug hinders the escape of helium ash.

A tandem mirror places a pumped thermal barrier behind the mirror throat. There, a resonant radio-frequency kick raises a helium ion’s perpendicular speed so that, as it moves back towards the stronger field, it mirrors into the pump region. The same pump must also keep the barrier density low enough for the plug to work, so we separated those two roles in our analysis.[^7]

Our specification demanded helium removal below 0.75 MeV within 10–14 ms, favouring helium over fuel by 3 × 10³–10⁴.[^8] That target depends on how far down in energy the waves act: in a preliminary hand estimate with waves reaching 0.05 MeV, the waves collected 70% of alpha birth power at 10 ms, 65% at 14 ms, and 47% at 30 ms,[^9] assuming the outlet works.

## Variant cards

### Cold helium door · Rejected

This concept needs an exhaust channel that clears cooled helium while barely touching the fuel. An apparent pass was withdrawn once we checked the dimensions: the assumed Gaussian field profile required 30.6 m of uniform field inside a 20 m cell.[^10] That meant the field shape used in the selection calculation spilled into the throat ramp, where the uniform field no longer existed. The strongest evidence came from the pump calculation. Even with an accurately tuned coil, the pump could still collect substantial fuel scattered into trapped orbits by collisions.

### Open cone · Closed

Without an electrostatic plug, particles moving mostly along the magnetic field escape freely out the ends. That helps preserve the velocity distribution that drives the plasma waves, but it lets fuel leak through the same exit, leaving an estimated energy confinement time of 0.03–0.10 s.[^11] Even with energy recovery, the machine would still have to replace the lost fuel and sustain the wave-driving population. We therefore stopped extrapolating to a reactor using an empty loss cone as a permanent boundary.[^12]

### Selective radio-frequency kick · Rejected

A helium ion flying past the coil feels a brief pulse of oscillating electric field, and the spatial envelope of that field sets how strongly the pulse also kicks boron. The favourable Gaussian case needed the field at the boron resonance to sit 130–150 dB below the helium line.[^13] Because the orbit comparison used a different envelope, crediting the proposed coil with that ideal spectral rejection would assume a selectivity never shown in the stated geometry.

### Pumped fuel barrier · Insufficient

The thermal barrier must stay dilute: if pumping is too slow, trapped ions build up and scatter even more passing fuel into the trapped pool. In our corrected sweep, only 13 of 18 density iterations converged.[^14] The upper pump-only lifetime at the relaxed population limit is especially uncertain, since the reported 32.9 s at a ratio of 1.0 came from an unconverged point.[^14] Any pump setting should be judged on a converged barrier density as well as the calculated drain time for each fuel species.

### Fast-ion balance · Conditional

Maintaining a population of fast protons can lift the fusion rate if a wave receiver supplies their energy. Our historical balance assumed direct-converter efficiencies of 50–60%,[^15] and the preliminary ignition target comes from the fast-proton balance (T-106);[^16] our separate benchmark records no replay of that calculation.[^17] Recirculating part of a plant’s electrical output to heat the plasma shifts the break-even threshold, because net power export depends on what remains after internal loads are paid. The receiver, the energy carried out by helium, and the cost of maintaining the plug all belong in the same balance.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-099–100|Can the ends stay open, or simply be plugged?|Electron escape balanced against scattered fuel, then wave growth with helium retained|Open ends cost 150–530 times alpha power.[^18] At ≥0.2 MV with helium held 2.4 s, harmonics 5 and 13 stopped growing.[^19]|Computed estimates|Preliminary|
|T-104,107|When does transfer reverse?|Prescribed low-energy removal and coil transit integral|Below 0.5 MeV at 3 / 10 / 30 / 100 ms, signed wave shares were +71 / +45 / −15 / −192%.[^20]|Computed and hand|Preliminary|
|T-106|What does ignition need?|Fast-proton balance with different receivers and recovery efficiencies|75–280 s at 50–70% transfer to fast protons.[^21]|Computed estimate|Preliminary|
|T-109,118,123|Can the coil select helium?|Orbit kicks, repeated passages, scattering and an envelope fit check|Gaussian field length 30.6 m in a 20 m cell.[^10] No physical pass in 120 cases.[^22]|Computed and hand audit|Preliminary screens, design rejected|
|T-098,115–116|Can heavy ions reach the charge states needed to absorb waves?|Charge ladder with relativistic corrections|Resonant shares were 1.7% for xenon and 0.8% for tungsten.[^23] We checked selected charge states by hand.[^24]|Rates and hand check|Preliminary, rough estimate rejected[^25]|
|T-118|Does switching off help?|Scattering with the radio-frequency field on and off|Fuel drain agreed within about 10% with the coil on and off.[^26] At a pump time of 1 s, short-cell pump drain time 3.3–4.8 s.[^10]|Computed and inferred|Preliminary failure|
|T-126–127|Does length save the pumped barrier?|Spherical pitch scattering, density iteration and independent closed form|At trapped-to-passing ratio ≤0.3, pump drain time on best qualifying row 19.5 s, interpolated 28 s against analytic 27 s.[^14]|Computed and analytic|Preliminary failure at reference length|
|T-132–133|When does the plant break even electrically?|Fixed β, vacuum field for synchrotron loss|Required energy confinement times depend on wall reflectivity.[^27]|Computed|Verified under stated assumptions|

A negative wave share means slow helium drained net power back out of the waves.[^20] [Dossier 29](29_many_pass_alpha_channel.md) covers both the preliminary gain from the parallel-energy window in the parabolic well (with all cone births lost) and wave access to protons at the fundamental frequency.[^28]

Following the case order from our earlier audit,[^29] electrical break-even required the energy confinement times below.[^27]

|Plasma to magnetic pressure ratio β|Wall reflectivity 0.99|Wall reflectivity 0.95|
|---|---|---|
|1|18.0 s|30.3 s|
|0.4|49.5 s|No solution with the vacuum field, 76 s with the internal field|

## What stopped it

**Killer 5, ash inventory.** First, the proposed coil simply did not fit inside its cell.[^10] Second, Coulomb scattering fed fuel directly into the pump without any resonant kick: in short-cell estimates with the barrier at 3% of central density and a 10 ms pump time, protons drained in 0.38–0.49 s and boron in 0.35–0.46 s.[^30]

**Killer 6, current cost through loss of charged fuel.** At the reference length, even the interpolated pump drain time of 28 s[^14] sits below the 75 s lower ignition target.[^15] Stretching the central cell to 1000 m lifted the pump-only interpolation to about 93 s,[^14] though moving scatterers and the collision logarithm were estimated to shorten confinement further.[^31] The cost of replacing lost fuel current remains unpriced.

**Killer 17, perpendicular cooling.** With the loss cone open and the energy window applied, helium still carried away 30.4% against a 25% maximum[^32]—stripping sideways motion leaves plenty of energy along the field lines. A plug can reflect particles born inside the cone, so their initial birth fraction is not a universal floor on exhaust loss.[^7]

## What would reopen it

Reopening this route starts with a drain curve at the trapped-to-passing limit itself, using at least five independent runs with different random seeds as specified in the audit,[^33] reporting charge and lifetime together. Any proposed outlet must then meet the removal time and selectivity targets with collisions included, keep its field envelope inside the cell, and preserve the fuel inventory.[^34] The wave receiver also remains unresolved.[^35]

## Corrections along the way

- We replaced a target assuming all alpha power reached fast protons with a partial-transfer range.[^15]
- Both the transit estimate and the collisionless pass missed scattering; only the sinusoidal envelope received a full-orbit check.[^10]
- Restoring the wave magnetic force omitted from the transit integral left a 0.04% discrepancy.[^13]
- The lowest assumed barrier density clashed with the incoming flux: passing ions alone gave 2.2% of central density in the short-cell comparison.[^10] The short-cell pitch walk also omitted spherical drift, and adding it increased fuel removal.[^36]
- At fixed density, drain time scaled inversely with the square root of barrier length;[^36] iterating density self-consistently changed that scaling to inverse length.[^31]
- We replaced the midplane upper energy cutoff with a local limit in each wave zone.[^37] The narrow parallel-energy window improved transfer,[^38] whereas the square-well model overstated transfer and the plugged return calculation stalled.[^39]
- Relativistic detuning reduced axial absorption, though the fundamental harmonic remained accessible.[^40]
- Our rough charge-state estimate overstated the useful xenon and tungsten populations.[^25]
- The first random walk scattered pitch in one dimension; our rerun scattered velocity directions on a sphere.[^14] The earlier pump setting reached a trapped-to-passing ratio of 0.364, exceeding the 0.3 limit,[^14] and the audit also found exceptions to boron draining first.[^33]
- Fixing the electron temperature in advance hid conditional plant solutions.[^27] We separately verified the [Ochs2024] thermal benchmark.[^17]

## Trace

This chapter covers tests T-109–128, along with upstream T-010, T-098, T-099–100, T-104, T-106–107 and later T-132–133; decisions D8–21; hypotheses H-16–19; blockers B7a–e and C9-A/B; and proposals R36, R55–58 and R67–72.[^41] Tests T-112–114 were not run, T-117 concerned record integrity, and T-128 covers alternative fuel cycles.[^42]

Drivers include scripts/estimate_stage3a_sink_spec.py, scripts/check_stage3a_door.py, scripts/check_stage3a_cold_end_2d.py, scripts/check_stage3a_plugged_drive.py, scripts/pb0d_fast.py and scripts/zero_d_advanced_fuels.py.

The held-helium input follows [Ochs2025b, Eq. 18].[^43] Reference keys include [Ochs2022] and its erratum [Ochs2024].[^44] For comparison, [Ochs2023b, p. 5, Fig. 6] reports reactor break-even times of 11.8 s for the base case and 1.4 s with combined improvements [Ochs2023b, p. 5]; using those published base efficiencies, we obtained 11.77 s.[^45]

[^1]: [records/LAB_RECORD.md, line 120](../../records/LAB_RECORD.md?plain=1#L120), [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^2]: [records/LAB_RECORD.md, line 1184](../../records/LAB_RECORD.md?plain=1#L1184)
[^3]: [findings/stage3a_s6a_alpha_channel.md, line 555](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L555), [records/LAB_RECORD.md, line 236](../../records/LAB_RECORD.md?plain=1#L236)
[^4]: [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^5]: [records/LAB_RECORD.md, line 227](../../records/LAB_RECORD.md?plain=1#L227), [records/LAB_RECORD.md, line 232](../../records/LAB_RECORD.md?plain=1#L232)
[^6]: [records/LAB_RECORD.md, line 232](../../records/LAB_RECORD.md?plain=1#L232), [findings/stage3a_s6a_alpha_channel.md, line 548](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L548)
[^7]: [records/LAB_RECORD.md, line 1186](../../records/LAB_RECORD.md?plain=1#L1186)
[^8]: [records/LAB_RECORD.md, line 1183](../../records/LAB_RECORD.md?plain=1#L1183)
[^9]: [findings/stage3a_s6a_alpha_channel.md, line 502](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L502)
[^10]: [records/LAB_RECORD.md, line 232](../../records/LAB_RECORD.md?plain=1#L232)
[^11]: [findings/stage3a_s6a_alpha_channel.md, line 377](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L377)
[^12]: [records/LAB_RECORD.md, line 1174](../../records/LAB_RECORD.md?plain=1#L1174)
[^13]: [records/LAB_RECORD.md, line 218](../../records/LAB_RECORD.md?plain=1#L218)
[^14]: [records/LAB_RECORD.md, line 236](../../records/LAB_RECORD.md?plain=1#L236)
[^15]: [records/LAB_RECORD.md, line 1180](../../records/LAB_RECORD.md?plain=1#L1180)
[^16]: [records/LAB_RECORD.md, line 215](../../records/LAB_RECORD.md?plain=1#L215)
[^17]: [records/LAB_RECORD.md, line 119](../../records/LAB_RECORD.md?plain=1#L119)
[^18]: [records/LAB_RECORD.md, line 208](../../records/LAB_RECORD.md?plain=1#L208)
[^19]: [records/LAB_RECORD.md, line 209](../../records/LAB_RECORD.md?plain=1#L209)
[^20]: [records/LAB_RECORD.md, line 213](../../records/LAB_RECORD.md?plain=1#L213)
[^21]: [records/LAB_RECORD.md, line 215](../../records/LAB_RECORD.md?plain=1#L215), [records/LAB_RECORD.md, line 1180](../../records/LAB_RECORD.md?plain=1#L1180)
[^22]: [findings/stage3a_s6a_alpha_channel.md, lines 536–539](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L536-L539)
[^23]: [records/LAB_RECORD.md, line 207](../../records/LAB_RECORD.md?plain=1#L207)
[^24]: [records/LAB_RECORD.md, line 224](../../records/LAB_RECORD.md?plain=1#L224)
[^25]: [records/LAB_RECORD.md, line 225](../../records/LAB_RECORD.md?plain=1#L225)
[^26]: [records/LAB_RECORD.md, line 227](../../records/LAB_RECORD.md?plain=1#L227)
[^27]: [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242)
[^28]: [records/LAB_RECORD.md, line 234](../../records/LAB_RECORD.md?plain=1#L234), [records/LAB_RECORD.md, line 231](../../records/LAB_RECORD.md?plain=1#L231)
[^29]: [findings/zero_d_audit_T132.md, line 40](../../findings/zero_d_audit_T132.md?plain=1#L40), [findings/zero_d_audit_T132.md, line 41](../../findings/zero_d_audit_T132.md?plain=1#L41), [findings/zero_d_audit_T132.md, line 42](../../findings/zero_d_audit_T132.md?plain=1#L42), [findings/zero_d_audit_T132.md, line 43](../../findings/zero_d_audit_T132.md?plain=1#L43)
[^30]: [findings/stage3a_s6a_alpha_channel.md, line 548](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L548)
[^31]: [findings/stage3a_s6a_alpha_channel.md, line 562](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L562)
[^32]: [records/LAB_RECORD.md, line 234](../../records/LAB_RECORD.md?plain=1#L234)
[^33]: [records/LAB_RECORD.md, line 235](../../records/LAB_RECORD.md?plain=1#L235)
[^34]: [records/LAB_RECORD.md, line 1183](../../records/LAB_RECORD.md?plain=1#L1183), [findings/stage3a_s6a_alpha_channel.md, lines 536–539](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L536-L539)
[^35]: [findings/stage3a_s6a_alpha_channel.md, line 530](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L530)
[^36]: [findings/stage3a_s6a_alpha_channel.md, line 553](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L553)
[^37]: [records/LAB_RECORD.md, line 219](../../records/LAB_RECORD.md?plain=1#L219), [records/LAB_RECORD.md, line 228](../../records/LAB_RECORD.md?plain=1#L228)
[^38]: [records/LAB_RECORD.md, line 230](../../records/LAB_RECORD.md?plain=1#L230), [records/LAB_RECORD.md, line 234](../../records/LAB_RECORD.md?plain=1#L234)
[^39]: [records/LAB_RECORD.md, line 234](../../records/LAB_RECORD.md?plain=1#L234), [findings/stage3a_s6a_alpha_channel.md, line 584](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L584)
[^40]: [records/LAB_RECORD.md, line 229](../../records/LAB_RECORD.md?plain=1#L229), [records/LAB_RECORD.md, line 231](../../records/LAB_RECORD.md?plain=1#L231)
[^41]: [records/LAB_RECORD.md, line 851](../../records/LAB_RECORD.md?plain=1#L851), [records/LAB_RECORD.md, line 870](../../records/LAB_RECORD.md?plain=1#L870), [records/LAB_RECORD.md, line 882](../../records/LAB_RECORD.md?plain=1#L882), [records/LAB_RECORD.md, line 887](../../records/LAB_RECORD.md?plain=1#L887)
[^42]: [records/LAB_RECORD.md, line 237](../../records/LAB_RECORD.md?plain=1#L237)
[^43]: [findings/stage3a_s6a_alpha_channel.md, line 431](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L431)
[^44]: [findings/MINOR_FINDINGS.md, line 60](../../findings/MINOR_FINDINGS.md?plain=1#L60)
[^45]: [findings/zero_d_audit_T132.md, line 18](../../findings/zero_d_audit_T132.md?plain=1#L18)
