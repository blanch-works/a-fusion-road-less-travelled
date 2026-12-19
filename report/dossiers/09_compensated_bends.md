# Can each return bend cancel its own current and centre the plasma?

> **Fuel** · Deuterium and tritium\
> **Geometry** · Straight legs joined by locally compensated returns\
> **Operating point** · 150 m legs at 3 T, half-turns at 12 T,[^1] normalised to 3 GW[^2]\
> **Last decision** · We rejected the short filled bends (D54).[^3] We parked the bare return (D49).[^4]\
> **Status** · Parked

## In plain words

We arranged opposing bends so each return would cancel its own electric current before the plasma entered the next straight leg. The bare return left the plasma centreline too far off axis and remains parked. Shortening the arcs brought the centreline back into tolerance, but particles trapped inside single arcs broke the current balance and ruled out the short filled bends.[^5]

A curved magnetic tube pushes different parts of a plasma sideways. Electric current must then flow along the tube to stop charge from piling up. Building a return from bends that face different ways can cancel that accumulated current before the next straight section begins. The idea works much like balancing forces on a beam.

The spacing of those forces matters too. In our calculations, the plasma axis left the bare bend pointing in the right direction, yet shifted far enough sideways to miss the centring limit. Shortening the arcs brought the shift back within tolerance. Unfortunately, magnetic geometry rarely gives a free lunch: some particles bounce back and forth inside a single arc and never visit the other arcs needed to finish the cancellation.

The straight legs also need a restoring force against sideways motion. Shaped coils ran out of physical clearance, and spinning neighbouring plasma layers in opposite directions still left growing disturbances.

## Design

The reference return uses successive semicircles turned about axes spaced by 120° in a frame carried along the tube.[^6] Summing the curvature along the bend sets the change of slope in our displacement model. Weighting that same curvature by distance along the tube gives the moment that controls the sideways shift. Both conditions come from the historical DRAKON layout of opposing semicircles.[^7]

We write a for the plasma radius. The pressure profile must sit on nested magnetic surfaces (closed shells of field lines), and the shifted plasma must stay inside the wall. A magnetic well must supply a restoring force if neighbouring plasma tubes try to swap places. We analysed this with a near-axis field map.[^8] Its current, clearance and stability checks are separate necessary conditions, and the bend calculations give no transport credit to a bare return.

## Variant cards

### Compensated bends · Parked

Local bend compensation cuts the current carried from each return into the next straight leg, but it does not make the bend cheap. Inside a turn, the accumulated current still reaches 0.42 MA/m² when mapped to the straight leg’s cross-sectional area.[^9] Adding extra arcs can improve the moment balance, yet the longer centring control radiated 236–276 MW.[^4] Any proposed design must therefore check the internal field, the bend length and the radiation from plasma sitting in the turn. Even with the straight legs held at the specified pressure, the current leaving the bend says nothing about those costs.

### DRAKON · Bare return parked, taper open

The historical DRAKON design already included centring and proposed shaped magnetic surfaces made with helical conductors. Our winding scan used our own geometry. The original paper gave no achieved well depth or winding current for that connector [Arsenin1982, pp. 165–168]. One desk proposal remains open: varying the magnetic field strength along the return. Its first check would require a tangent reversal accurate to 0.01 rad and less than 150 MW of radiation from both bends.[^10] Passing both would still leave the magnetic well to design and the resulting pressure profile to check for stability.

### Tilted racetrack · Bare version parked

Tilting the straight legs changes how successive bends act on a particle, but it does not settle the missing restoring force. In [Feng2021, pp. 10–11, Fig. 11], more than 95% of simulated 1 keV particles remained confined after about 0.17 s. Those particles were launched equally in all directions on the middle magnetic surface, with the loss boundary at 0.99 of the coil radius [Feng2021, pp. 10–11, Fig. 11]. Losses clustered near the boundary between trapped particles (which bounce locally) and passing particles (which circulate around the loop). Our desk review applied the bare return’s current and centring requirements to the tilted layout. No alpha-particle retention figure from the crossed machine transfers to this geometry. The shaped linked mirrors have their own pressure and clearance tests in dossier 12.

### Arsenin insert · Smooth profile open

An opposing coil loop would create a magnetic null (a point of zero field) beside the main tube. In [Arsenin2001], the equatorial curvature is adverse. A favourable stabilising term depends on the square of the variation in particle bounce action (a conserved quantity of bouncing motion), and a sharp pressure edge fails in the low-pressure model [Arsenin2001, pp. 635–639, Eqs. 8–15]. Our proposed check for an insert coupled to neighbouring cells starts with a 3 T bore and rejects axis reversal or fields above 25 T on the hot tube.[^11] It would trace the magnetic surfaces out to the null and test a smooth pressure profile over the full period.

### ELMO bumpy square · Failed as drawn

Round corners in an untwisted flat square fail periodic current closure because the same curvature component adds at every corner. Raising the mirror ratio (the ratio of peak to minimum field strength) shrinks the integral but leaves its sign unchanged. The dimensionless integral sums curvature around the loop, weighted by the inverse three-halves power of relative field strength.[^12] Our hand estimate gives 0.785 at ratio 4 and 0.428 at ratio 6,[^12] whereas periodic current closure requires zero. [Tolliver1987, p. 877] compared electric potential asymmetries in bumpy configurations, while our screening calculation applies to our own simple corner geometry. On these round magnetic surfaces, changing potential asymmetry alone would leave the missing current balance unsolved.

### Filled short arcs · Hypotheses refuted in the model

Shortening the bends brought the plasma within the centring tolerance, but trapped particles spoiled the current balance. At a bend radius of 6.9 m and 18 T, the axis offset fell to 0.0908 a with clear coil envelopes, yet the trapped-particle residual rose from 4.3% to 4.4% when we doubled the numerical integration resolution.[^13] A second proposed design at 5 m and 15 T also reached 0.0908 a, and doubling the integration resolution gave a residual of 5.6%.[^14] Both confirmed the mechanical advantage of shortening the lever arm between opposing forces. The limiting current comes from particles trapped between the joins of a single arc in the assumed vacuum field.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-312|Does each end close?|Transported frame, symmetry and parent geometry check|Fractional field distortion from internal current 0.072 against 0.10,[^15] arc radiation 102–120 MW.[^4]|Computed|Deterministic double precision, geometry only|
|T-314|Does rotation limit radial spread?|Guiding centres (orbit centres), reversed radial field and shear|Late 10–20 ms rates under rotation 0.20–0.33 m²/s against 0.10,[^16] reproduced in replay (T-378).[^17]|Computed|Preliminary, shear error unbounded|
|T-315|What restoring force is missing?|Pressure and curvature integral, rigid displacement|Adverse moment about −2.99 MJ.[^7]|Hand|Unchecked estimate|
|T-318|Can the legs be centred?|Forced displacement, common matching and shaped windings|Best full-pressure offset 0.256 a against 0.1 a.[^18]|Computed|Deterministic double precision, uncorrected case fails|
|T-321|Does counter-rotation stabilise the tube?|Mode spectrum with alternative boundary conditions|Growing branches at every azimuthal mode (angular wave pattern) from 1 to 40.[^4]|Computed|Deterministic double precision, fails|
|T-343 note|Which related designs inherit the failure?|Moment and force checks on specified shapes|Planar square residual 0.199 even at mirror ratio 10.[^12]|Hand|Unchecked, untwisted square fails|
|T-365|Can shorter filled arcs meet all conditions?|Off-axis bounce domains, doubled quadrature (integration grid), swept envelopes|The rule checks travel along the arc in both directions, and doubling refines the numerical integration.[^19] With either direction treated alike, all 21 main and 8 refined cases missed the 1% single-arc limit, at 3.07–6.12%.[^20]|Computed|Verified controls, preliminary vacuum-field model|

## What stopped it

**Local blockers without a numbered killer.** A steering field of 0.04–0.07 T could address centring alone. However, shaped solutions that also provided magnetic wells needed 9.7–16.2 T of sextupole field (a six-pole shaping field) and stuck out 6–25 cm past the wall.[^4] Shortening the lever arm still left a current imbalance from trapped particles even where every envelope cleared.

**Killer 2, interchange**.[^21] Interchange instability—where high-pressure and low-pressure plasma tubes swap places—survived every counter-rotation test. Even raising the flow shear to 4× the proposed amplitude left every tested mode unstable.[^4] The curvature integral measures this stability deficit, though it does not specify the electrical power an anchor would need.

**Killer 4, bend spreading**.[^22] Under rotation, a handful of energetic passing trajectories dominated the radial-spread estimate, giving effective sample sizes of 14–56 against the 100 required.[^23] A replay check (T-378) extended the step-size comparison through 10–20 ms for deuterium at +20 kV/m alone, using steps of 0.10 m and 0.05 m;[^17] both runs agreed within noise.[^17] In the sheared-flow case, the collision rate stayed fixed at the launch speed even though 26–28% of trajectories changed kinetic energy by more than 20%, leaving the resulting error unbounded.[^23] These late-time estimates support parking this field prescription, but they cannot establish a confinement time.

## What would reopen it

Reopening the bare return (D49) requires one equilibrium that delivers a magnetic well, current closure, coil clearance and centring within 0.1 a together.[^4] Any new attempt should start from the curvature moments and include every class of trapped particle. For the varying-field taper, we would first check the printed equation against its defining relation—comparing equation 17 with equation 3[^24]—and include the field ramps. For the smooth Arsenin insert, we would check the magnetic flux and pressure profile before tracing particle orbits.

## Corrections along the way

- Our rigid-displacement analysis (T-315) identified the published semicircle construction and the missing centring condition.[^7]
- Leading-order current cancellation turned out to be only a geometric property (T-312, T-314, T-318, T-321, D49); the axis offset, unstable mode spectrum and radial spread ruled out any feasibility claim.[^4]
- The short-bend calculation (T-365) showed that the earlier current-closure finding held only on the axis: the original bend of radius 12 m has a 3.3% single-arc residual off axis.[^25] No radius passed the cut for the proposed G2 calculation of alpha retention and fuel spread.[^26]

## Trace

T-312, T-314–315, T-318, T-321, T-323, T-343 note, T-365, T-378, T-383. D49, D54. C19-03 hypotheses R209 and R210.[^27] The pumped parent is in dossier 08. In the tracer verification check (T-323), the merged and binned tracers matched all six saved arrays on the regression cases, a verified implementation check.[^28]

Drivers under scripts/ include t312_return_geometry.py, t314_return_transport.py, t314_score.py, t318_return_centring.py, t321_shear_spectrum.py, t323_confirm.py, t323_tracer.py and t365_short_bends.py.

Sources include [Tolliver1987, p. 877], [Feng2021, p. 10], [Qiu2026, p. 1], [Arsenin2001, pp. 635–639, Eqs. 8–15] and [Skovoroda2000, PDF pp. 3–4]. Arsenin et al. give the moment conditions [Arsenin1982, pp. 162–165] and discuss helical conductors [Arsenin1982, pp. 165–168].

[^1]: [findings/t314_return_transport.md, line 3](../../findings/t314_return_transport.md?plain=1#L3)
[^2]: [findings/t312_return_geometry.md, line 59](../../findings/t312_return_geometry.md?plain=1#L59)
[^3]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^4]: [records/LAB_RECORD.md, line 1221](../../records/LAB_RECORD.md?plain=1#L1221)
[^5]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 1221](../../records/LAB_RECORD.md?plain=1#L1221)
[^6]: [findings/t312_return_geometry.md, line 13](../../findings/t312_return_geometry.md?plain=1#L13)
[^7]: [records/LAB_RECORD.md, line 428](../../records/LAB_RECORD.md?plain=1#L428)
[^8]: [findings/t312_return_geometry.md, line 9](../../findings/t312_return_geometry.md?plain=1#L9)
[^9]: [findings/t312_return_geometry.md, lines 19–20](../../findings/t312_return_geometry.md?plain=1#L19-L20)
[^10]: [notes/t343_obscure_variants_triage.md, line 34](../../notes/t343_obscure_variants_triage.md?plain=1#L34)
[^11]: [notes/t343_obscure_variants_triage.md, line 46](../../notes/t343_obscure_variants_triage.md?plain=1#L46)
[^12]: [notes/t343_obscure_variants_triage.md, line 27](../../notes/t343_obscure_variants_triage.md?plain=1#L27)
[^13]: [records/LAB_RECORD.md, line 1024](../../records/LAB_RECORD.md?plain=1#L1024)
[^14]: [records/LAB_RECORD.md, line 1025](../../records/LAB_RECORD.md?plain=1#L1025)
[^15]: [findings/t312_return_geometry.md, line 16](../../findings/t312_return_geometry.md?plain=1#L16)
[^16]: [records/LAB_RECORD.md, line 1221](../../records/LAB_RECORD.md?plain=1#L1221), [findings/t314_return_transport.md, line 3](../../findings/t314_return_transport.md?plain=1#L3)
[^17]: [findings/t378_replay_audit.md, line 24](../../findings/t378_replay_audit.md?plain=1#L24)
[^18]: [findings/t318_return_centring.md, line 15](../../findings/t318_return_centring.md?plain=1#L15)
[^19]: [records/LAB_RECORD.md, line 494](../../records/LAB_RECORD.md?plain=1#L494)
[^20]: [findings/t365_short_bends.md, line 5](../../findings/t365_short_bends.md?plain=1#L5), [records/LAB_RECORD.md, line 494](../../records/LAB_RECORD.md?plain=1#L494)
[^21]: [report/killers.md, line 30](../killers.md?plain=1#L30)
[^22]: [report/killers.md, line 35](../killers.md?plain=1#L35), [report/killers.md, lines 310–312](../killers.md?plain=1#L310-L312)
[^23]: [findings/t314_return_transport.md, line 7](../../findings/t314_return_transport.md?plain=1#L7)
[^24]: [notes/t343_obscure_variants_triage.md, line 33](../../notes/t343_obscure_variants_triage.md?plain=1#L33)
[^25]: [findings/t365_short_bends.md, line 92](../../findings/t365_short_bends.md?plain=1#L92)
[^26]: [findings/t365_short_bends.md, line 7](../../findings/t365_short_bends.md?plain=1#L7), [notes/council19_kill_round.md, line 96](../../notes/council19_kill_round.md?plain=1#L96)
[^27]: [records/LAB_RECORD.md, lines 1024–1025](../../records/LAB_RECORD.md?plain=1#L1024-L1025)
[^28]: [records/LAB_RECORD.md, line 436](../../records/LAB_RECORD.md?plain=1#L436)
