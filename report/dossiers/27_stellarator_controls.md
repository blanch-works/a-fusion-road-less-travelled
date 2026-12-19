# Can the orbit tools recognise both confinement and prompt escape?

> **Fuel** · D–T thermal ions and fusion alpha particles[^1]\
> **Geometry** · Analytic quasi-helical field and our scaled vacuum reconstruction of the Wendelstein 7-X (W7-X) stellarator in its standard configuration[^2]\
> **Operating point** · In our first analytic control, minor radius a = 1.7 m and reference field Bc = 5.7 T.[^3] Our Bader-profile and scaled-coil controls use 444 m³ and volume-mean field 5.86 T[^4]\
> **Last decision** · We authorised the tool check. The comparison leaves the identity of escaping particles unresolved[^5]\
> **Status** · Conditional

## In plain words

We used stellarator magnetic fields as positive controls to test whether our particle-orbit solvers can recognise both well-confined orbits and prompt particle escape. Our analytic symmetric field passed both checks.[^6] In a scaled vacuum field reconstructed from public Wendelstein 7-X (W7-X) coil shapes, our two orbit methods produced similar overall loss counts, but halving the integration step changed which individual particles escaped, leaving that comparison open.[^7]

We began with a mathematical field whose quasi-helical symmetry restricts how far a particle can drift radially. Our solver recognised confined orbits and independently caught edge exits. Turning on collisions gave high retention in that field, and thermal spreading stayed below its limit, though a few tritium paths carried too much statistical weight to settle how well rare paths were sampled.

We then rebuilt a vacuum magnetic field from public W7-X coil geometry and scaled it up. Tracking only the centre of each ion’s spiral ("guiding centre") gave a similar overall escape fraction to tracking the complete spiral ("full orbit"). However, halving the step size changed which individual ions each method flagged as lost. That comparison remains open, and the calculation covers only prompt escape from the reconstructed core.

## Design

We excluded stellarators from our design programme and withdrew the proposed test (T-326) before running it,[^8] so that withdrawn test supplies no physical evidence.[^8] We authorised a positive control for our own orbit tools,[^9] and later permitted the industry-field comparison alone.[^10]

The radial coordinate s is the enclosed fraction of magnetic flux (running from the magnetic axis to the edge). In exact quasi-helical symmetry, a conserved quantity bounds how far a guiding centre can wander radially; adding a magnetic ripple breaks that symmetry.[^11] We used an analytic field rather than the full published Landreman–Paul and Bader equilibria, estimating the field-strength variation from the scale of a published figure without fitting radial harmonics.[^12]

For their published quasi-helical configuration, Landreman and Paul report zero losses among 5,000 isotropic 3.5 MeV alphas launched at s = 0.25 and traced collisionlessly to 0.2 s with loss at s = 1 [Landreman2022, preprint pp. 3–4, Figs. 5 and 6(a)].[^12] In the second published study, Bader et al. [Bader2021, abstract and preprint pp. 4–7, Eq. 1 and Fig. 3] report collisional energy loss below 3% in the best optimised fields.[^13] The first benchmark tests whether an orbit reaches the edge at all; the second tests how much birth energy escapes before the alpha slows down.

## Variant cards

### Analytic quasi-helical control · Orbit checks passed, thermal tail open

A solver that mistakenly kept every particle inside would still pass a test with only confined orbits. To guard against that, we chose edge launches with 64 known hits and 64 closed paths in our analytic field, using an independent integrator to supply the labels and predicted crossing times.[^14] That gave a way to catch missed crossings between steps. For interior particles, confinement follows from symmetry, and that bound holds only until an added magnetic term breaks the symmetry.[^11]

### Bader-profile control · Conditional

In their published study, Bader et al. used volume weighting from the ARIES-CS compact stellarator study, counted losses past each equilibrium’s penultimate surface and stopped tracking at thermal energy [Bader2021, preprint pp. 4–7, Eq. 1 and Fig. 3].[^13] We applied their plasma profiles inside our analytic field with our own volume weights, counting losses at s ≥ 0.99 and handing particles off at 1.5 times the local ion temperature in energy units.[^15] This checks whether a highly symmetric field returns high energy retention with collisions enabled; a separate check of collision timing and numerical bias remains outstanding.[^16]

### W7-X standard scaled vacuum copy · Interior only

In our vacuum reconstruction of W7-X, we scaled lengths by 2.50 and magnetic field strength by 2.10;[^17] the scaling, launch surfaces and core boundary are all ours. A particle that crosses the core boundary may still travel further before striking a wall, whereas our calculation stops at that crossing. Each reported fraction gives collisionless guiding-centre losses from a single launch surface over 1 ms.[^18] Our full-orbit check leaves both individual particle losses and the difference between launch surfaces unresolved.[^19] Estimating a reactor wall heat load would require both a source distribution and a destination for the escaping energy.[^20]

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-339|Does exact symmetry confine the benchmark launches?|Lab analytic field at a = 1.7 m, Bc = 5.7 T[^3]|Symmetry bounds all 5,000 launches in our field.[^21] Of a separate set of 128 starts traced to 0.2 ms, none escaped.[^22]|Computed bound and traces|Verified for analytic field|
|T-339|Can the tracer detect exits and match earlier tools?|Independent edge integration and a common interval in pitch, the angle between velocity and magnetic field|128 of 128 edge labels correct.[^14] On the common interval, loss probabilities from direct streaming were within 0.007 of the separate calculation of loss probabilities (the generator).[^23]|Computed|Verified for these checks|
|T-339|Does energy stay in the Bader-profile control?|Lab analytic field and volume weights, loss at s ≥ 0.99, handoff at 1.5 times local ion temperature in energy units[^24]|With these substitutions, all 4,096 reached handover with 100% nominal birth-energy retention.[^25] Lower retention bound 99.85%.[^26]|Computed|Control passes|
|T-339|Is thermal spreading small and well sampled?|Paired thermal paths with step refinement|Late upper bound 0.0074 against 0.05 m²/s.[^27] Tritium failed the tail rule in 3 of 6 windows.[^28]|Computed|Spread passes, tail open|
|T-339|How sensitive is lab alpha retention?|Exact symmetry then a four-period mirror ripple, same starts with birth weights adjusted[^29]|Symmetric lower bounds on retained energy were 99.0% and 99.7% at electron temperatures of 30 and 24 keV respectively.[^30] The pilot covered only 30 keV and gave 79.0% retention at ripple amplitude 0.003 of Bc.[^31]|Computed|Symmetric case passes, ripple preliminary|
|T-368 → T-370|Does the coil field give usable surfaces?|Direct coil sum against field interpolation|The reconstructed centre line matched the library to half a millimetre.[^32] We found 26 nested interior references.[^33]|Computed|Verified for interior only|
|T-370 → T-384|Do the orbit methods agree?|Same 256 births to 1 ms on the scaled vacuum copy[^34]|Counts agree within paired intervals.[^35]|Computed, verified comparisons|Identity unresolved|
|T-370|Which births reach the core boundary?|Collisionless 3.5 MeV alphas, paired stratified starts, first crossing of s = 1[^36]|Guiding-centre losses by 1 ms were 17.0% at s = 0.25 and 21.6% at s = 0.5.[^37]|Computed guiding centres|Medium confidence, full orbits unconfirmed[^38]|

Near the edge of our scaled vacuum field, a chain of magnetic islands interrupts the nested flux surfaces, preventing independent edge identification.[^39] On the same 256 full orbits traced over two transits, interpolated and directly summed coil fields agreed to within 3.1 × 10⁻⁵ a in gyrocentre effective radius and 1.9 mm in three-dimensional position.[^40]

In our original 1 ms comparison from the same 256 launches, guiding centres and full orbits recorded 56 and 54 core exits respectively.[^41] After discovering that velocity lagged position by half a step in the original full-orbit run, we synchronised them.[^42] At the original gyrophase (starting angle around the spiral), full orbits lost 54 and 55 particles at step sizes of 4 and 2 mm, while guiding centres lost 56 and 54 at step sizes of 0.30 and 0.15 m.[^35]

For the two launch surfaces, the individual-birth binomial 95% reference intervals were 15.9–18.2% and 20.3–22.8% respectively,[^36] with paired standard errors of 0.8 and 0.9 percentage points.[^37]

## What stopped it

These are local validation limits with no numbered design killer. Each thermal-spreading window allowed a single path to contribute at most 5%, whereas one tritium path contributed 9.0%;[^28] the late spread bound still holds, but sampling of the rare tail remains incomplete.

In our coil reconstruction, the edge-mapping error was 0.0127 in s against a declared target of 0.005. We accepted a boundary sensitivity band of 0.975–1.025.[^43] Shifting the boundary across that band changed the loss fraction by at most 0.6 percentage points, and halving the step changed it by at most 0.37 points.[^20]

We measure path identity as the intersection of the two lost-particle lists divided by their union. At the original gyrophase, that overlap was 0.787–0.833 against a target of 0.85.[^44] Halving the step altered three full-orbit labels and six guiding-centre labels against a limit of one,[^45] so neither list was stable enough to judge the overlap.[^46] Meanwhile, the smaller full-orbit sample cannot distinguish the two launch surfaces.[^38]

## What would reopen it

Closing the thermal tail check requires a larger tritium sample.[^47] In the ripple test, the retention threshold is 85% of birth energy;[^48] pinpointing the ripple amplitude where retention drops below that level needs smaller amplitudes and independent confirmation.[^49] We stopped the vacuum screen before its planned 10 ms extension.[^50] Settling path identity requires step refinement to change at most one label and preserve the decision against both guiding-centre lists;[^51] passing requires overlap ≥ 0.85 and paired 95% intervals for the difference in loss counts containing zero.[^51] Assessing reactor-level alpha retention would require a pressure-loaded equilibrium, volume-wide births and collisional slowing, and estimating wall loads would also require tracing trajectories to material surfaces.[^52]

## Corrections along the way

- An early comparison read a checkpoint containing unfinished paths; the table reports final lower bounds, counting any remaining energy on unfinished paths as lost.[^53]
- The analytic field passed the thermal spread check,[^54] while tritium missed the separate tail-sampling rule;[^28] the ripple pilot started before our alpha result was scored.[^55]
- For acceptance we used the true-axis offset of 0.0009 a; starting from the supplied fit instead gave a return offset of 0.0027 a.[^56]
- An initial 0.002 a per-path criterion was withdrawn before production runs and replaced with separate field and ensemble checks.[^20]
- Averaging particle positions at different bounce times produced an apparent 0.2 a outlier; comparing effective radii at matched phase gave a worst deviation of 0.012 a for that trapped orbit.[^57]

## Trace

D50, D52 and D55 govern T-326, T-339, T-368 and T-370. D59 records the synchronised comparison T-384, using scripts/t384_w7x_synchronised_orbits.py.[^58] Analytic drivers include scripts/t339_qh_control.py, scripts/t339_collisional.py and scripts/t339_lab_extend.py.[^1] Coil drivers are scripts/t370_w7x_field.py and scripts/t370_w7x_orbits.py.[^59] The analytic references are [Landreman2022] and Bader2021. [Landreman2021] describes the SIMSOPT software. The reconstruction uses the separately pinned standard coil file W7-X.dat distributed with SIMSOPT.[^60]

[^1]: [records/LAB_RECORD.md, line 451](../../records/LAB_RECORD.md?plain=1#L451)
[^2]: [findings/t339_qh_control.md, line 21](../../findings/t339_qh_control.md?plain=1#L21), [findings/t370_w7x_real_field.md, line 5](../../findings/t370_w7x_real_field.md?plain=1#L5)
[^3]: [findings/t339_qh_control.md, line 23](../../findings/t339_qh_control.md?plain=1#L23)
[^4]: [findings/t339_qh_control.md, line 179](../../findings/t339_qh_control.md?plain=1#L179), [findings/t370_w7x_real_field.md, line 5](../../findings/t370_w7x_real_field.md?plain=1#L5)
[^5]: [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227), [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231)
[^6]: [findings/t339_qh_control.md, line 23](../../findings/t339_qh_control.md?plain=1#L23), [findings/t339_qh_control.md, line 65](../../findings/t339_qh_control.md?plain=1#L65), [findings/t339_qh_control.md, line 66](../../findings/t339_qh_control.md?plain=1#L66), [findings/t339_qh_control.md, line 69](../../findings/t339_qh_control.md?plain=1#L69), [findings/t339_qh_control.md, line 7](../../findings/t339_qh_control.md?plain=1#L7), [findings/t339_qh_control.md, line 101](../../findings/t339_qh_control.md?plain=1#L101)
[^7]: [findings/t384_w7x_synchronised_orbits.md, line 3](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L3), [findings/t384_w7x_synchronised_orbits.md, line 9](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L9), [findings/t384_w7x_synchronised_orbits.md, line 7](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L7), [findings/t384_w7x_synchronised_orbits.md, line 3](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L3), [findings/t384_w7x_synchronised_orbits.md, line 66](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L66), [findings/t384_w7x_synchronised_orbits.md, line 68](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L68), [findings/t384_w7x_synchronised_orbits.md, line 70](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L70), [findings/t370_w7x_real_field.md, line 84](../../findings/t370_w7x_real_field.md?plain=1#L84)
[^8]: [records/LAB_RECORD.md, line 1222](../../records/LAB_RECORD.md?plain=1#L1222)
[^9]: [records/LAB_RECORD.md, line 1224](../../records/LAB_RECORD.md?plain=1#L1224)
[^10]: [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227)
[^11]: [findings/t339_qh_control.md, line 21](../../findings/t339_qh_control.md?plain=1#L21), [findings/t339_qh_control.md, line 65](../../findings/t339_qh_control.md?plain=1#L65)
[^12]: [report/audit/evidence_for_release.md, line 22](../audit/evidence_for_release.md?plain=1#L22)
[^13]: [report/audit/evidence_for_release.md, line 23](../audit/evidence_for_release.md?plain=1#L23)
[^14]: [findings/t339_qh_control.md, line 69](../../findings/t339_qh_control.md?plain=1#L69)
[^15]: [findings/t339_qh_control.md, line 179](../../findings/t339_qh_control.md?plain=1#L179), [findings/t339_qh_control.md, line 182](../../findings/t339_qh_control.md?plain=1#L182)
[^16]: [findings/t339_qh_control.md, line 354](../../findings/t339_qh_control.md?plain=1#L354)
[^17]: [findings/t370_w7x_real_field.md, line 5](../../findings/t370_w7x_real_field.md?plain=1#L5)
[^18]: [findings/t370_w7x_real_field.md, line 77](../../findings/t370_w7x_real_field.md?plain=1#L77)
[^19]: [findings/t384_w7x_synchronised_orbits.md, line 72](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L72), [findings/t370_w7x_real_field.md, line 84](../../findings/t370_w7x_real_field.md?plain=1#L84)
[^20]: [records/LAB_RECORD.md, line 481](../../records/LAB_RECORD.md?plain=1#L481)
[^21]: [findings/t339_qh_control.md, line 65](../../findings/t339_qh_control.md?plain=1#L65)
[^22]: [findings/t339_qh_control.md, line 66](../../findings/t339_qh_control.md?plain=1#L66)
[^23]: [findings/t339_qh_control.md, line 7](../../findings/t339_qh_control.md?plain=1#L7), [findings/t339_qh_control.md, line 101](../../findings/t339_qh_control.md?plain=1#L101)
[^24]: [findings/t339_qh_control.md, line 182](../../findings/t339_qh_control.md?plain=1#L182)
[^25]: [findings/t339_qh_control.md, line 189](../../findings/t339_qh_control.md?plain=1#L189)
[^26]: [findings/t339_qh_control.md, line 190](../../findings/t339_qh_control.md?plain=1#L190)
[^27]: [findings/t339_qh_control.md, line 224](../../findings/t339_qh_control.md?plain=1#L224)
[^28]: [findings/t339_qh_control.md, line 228](../../findings/t339_qh_control.md?plain=1#L228)
[^29]: [findings/t339_qh_control.md, line 285](../../findings/t339_qh_control.md?plain=1#L285), [findings/t339_qh_control.md, line 286](../../findings/t339_qh_control.md?plain=1#L286)
[^30]: [findings/t339_qh_control.md, line 263](../../findings/t339_qh_control.md?plain=1#L263), [findings/t339_qh_control.md, line 264](../../findings/t339_qh_control.md?plain=1#L264)
[^31]: [findings/t339_qh_control.md, line 285](../../findings/t339_qh_control.md?plain=1#L285), [findings/t339_qh_control.md, line 292](../../findings/t339_qh_control.md?plain=1#L292)
[^32]: [findings/t370_w7x_real_field.md, line 10](../../findings/t370_w7x_real_field.md?plain=1#L10)
[^33]: [findings/t370_w7x_real_field.md, line 46](../../findings/t370_w7x_real_field.md?plain=1#L46)
[^34]: [findings/t384_w7x_synchronised_orbits.md, line 3](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L3), [findings/t384_w7x_synchronised_orbits.md, line 9](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L9)
[^35]: [findings/t384_w7x_synchronised_orbits.md, line 3](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L3)
[^36]: [findings/t370_w7x_real_field.md, line 77](../../findings/t370_w7x_real_field.md?plain=1#L77), [findings/t370_w7x_real_field.md, line 79](../../findings/t370_w7x_real_field.md?plain=1#L79), [scripts/t370_w7x_orbits.py, line 1324](../../scripts/t370_w7x_orbits.py?plain=1#L1324)
[^37]: [findings/t370_w7x_real_field.md, line 81](../../findings/t370_w7x_real_field.md?plain=1#L81), [findings/t370_w7x_real_field.md, line 82](../../findings/t370_w7x_real_field.md?plain=1#L82)
[^38]: [findings/t370_w7x_real_field.md, line 84](../../findings/t370_w7x_real_field.md?plain=1#L84)
[^39]: [findings/t370_w7x_real_field.md, line 47](../../findings/t370_w7x_real_field.md?plain=1#L47)
[^40]: [findings/t370_w7x_real_field.md, line 59](../../findings/t370_w7x_real_field.md?plain=1#L59)
[^41]: [findings/t370_w7x_real_field.md, line 63](../../findings/t370_w7x_real_field.md?plain=1#L63), [findings/t370_w7x_real_field.md, line 65](../../findings/t370_w7x_real_field.md?plain=1#L65)
[^42]: [findings/t384_w7x_synchronised_orbits.md, line 7](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L7)
[^43]: [findings/t370_w7x_real_field.md, line 49](../../findings/t370_w7x_real_field.md?plain=1#L49)
[^44]: [findings/t384_w7x_synchronised_orbits.md, line 66](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L66)
[^45]: [findings/t384_w7x_synchronised_orbits.md, line 68](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L68)
[^46]: [findings/t384_w7x_synchronised_orbits.md, line 70](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L70)
[^47]: [findings/t339_qh_control.md, line 353](../../findings/t339_qh_control.md?plain=1#L353)
[^48]: [findings/t339_qh_control.md, lines 263–264](../../findings/t339_qh_control.md?plain=1#L263-L264), [findings/t339_qh_control.md, line 351](../../findings/t339_qh_control.md?plain=1#L351)
[^49]: [findings/t339_qh_control.md, line 351](../../findings/t339_qh_control.md?plain=1#L351)
[^50]: [findings/t370_w7x_real_field.md, line 21](../../findings/t370_w7x_real_field.md?plain=1#L21)
[^51]: [findings/t384_w7x_synchronised_orbits.md, line 61](../../findings/t384_w7x_synchronised_orbits.md?plain=1#L61)
[^52]: [findings/t370_w7x_real_field.md, line 89](../../findings/t370_w7x_real_field.md?plain=1#L89), [findings/t370_w7x_real_field.md, line 90](../../findings/t370_w7x_real_field.md?plain=1#L90), [findings/t370_w7x_real_field.md, line 91](../../findings/t370_w7x_real_field.md?plain=1#L91), [records/LAB_RECORD.md, line 481](../../records/LAB_RECORD.md?plain=1#L481)
[^53]: [findings/t339_qh_control.md, line 248](../../findings/t339_qh_control.md?plain=1#L248), [findings/t339_qh_control.md, line 263](../../findings/t339_qh_control.md?plain=1#L263), [findings/t339_qh_control.md, line 264](../../findings/t339_qh_control.md?plain=1#L264), [findings/t339_qh_control.md, line 344](../../findings/t339_qh_control.md?plain=1#L344)
[^54]: [findings/t339_qh_control.md, line 3](../../findings/t339_qh_control.md?plain=1#L3)
[^55]: [findings/t339_qh_control.md, line 251](../../findings/t339_qh_control.md?plain=1#L251)
[^56]: [findings/t370_w7x_real_field.md, line 45](../../findings/t370_w7x_real_field.md?plain=1#L45)
[^57]: [findings/t370_w7x_real_field.md, line 73](../../findings/t370_w7x_real_field.md?plain=1#L73)
[^58]: [records/LAB_RECORD.md, line 495](../../records/LAB_RECORD.md?plain=1#L495), [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231)
[^59]: [findings/t370_w7x_real_field.md, line 3](../../findings/t370_w7x_real_field.md?plain=1#L3)
[^60]: [findings/t370_w7x_real_field.md, line 33](../../findings/t370_w7x_real_field.md?plain=1#L33), [findings/t370_w7x_real_field.md, line 34](../../findings/t370_w7x_real_field.md?plain=1#L34)
