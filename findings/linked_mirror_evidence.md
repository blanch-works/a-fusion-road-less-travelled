# Can linked mirrors earn their bends?

**T-254 · PRELIMINARY.** At 3 GW of fusion power, the broad pressure profile clears our 25 T on-axis field screen in the assumed volume. The steep profile needs roughly twice that volume at 25 T. The broad R = 4 case needs a reproducible field before we can test particle losses. Give it zero confinement credit so far. D40 limits further work here to cheap falsification or transferable methods. No replication programme or contact.

## What the authors have already done

[Qiu et al., 24 October 2026](https://arxiv.org/abs/2610.33529) explicitly target fusion reactors. Their [paper](../papers/Qiu_2026_Novel_Linked_Mirror_2610.33529.pdf) covers a 3D equilibrium with a magnetic well, a 56-coil solution and collisionless test ions. Fig. 15 gives about 87% remaining at mirror ratio R = 4 and 93% at R = 8 after 0.1 s. The test uses 10,000 ions at 100 eV and 0.1 T, with gyroradius about 4% of the plasma radius. Losses concentrate near the boundary between reflected and circulating particles. The authors identify stability, neoclassical losses and coil simplification as future work.

The useful question for us is whether the **energy and power cost of closing the ends** beats the [50 m pumped mirror](t251_short_mirror.md) at equal fusion power, field limits and wall loading. Closing the field removes the open machine's end-loss geometry. Charge the new device for losses through the bends, radial transport, exhaust and control. Scattering continually repopulates the narrow set of vulnerable orbits. Count the energy that escapes over a slowing time and where the rest is deposited. The open machine's 544 A and 84.33% thresholds belong to its own budget.

**Public field check.** [Qiu et al.'s v1 source archive](https://arxiv.org/src/2610.33529v1) has 27 entries including the directory. The manuscript, bibliography, metadata and plots contain no machine-readable coil paths, currents or equilibrium file. The authors prescribe the functions B₀, ξ and Δ in the near-axis expansion. Their summary parameters leave the profiles underdetermined. Fig. 15 uses the vacuum coil field. Keep the hot-particle calculation gated on reproducing the geometry and that low-energy loss curve. The source archive SHA-256 is `67d5b6d53fb705d98493ec71cfd08e44ea61e40b59538be355c5f0ec328864be`.

**A separate public geometry.** [Gaur et al., SLAM Part 1](https://arxiv.org/abs/2610.06085) link axisymmetric mirrors using a stellarator. Their [Zenodo record](https://doi.org/10.5281/zenodo.23158823) supplies actual coil files. The ZIP directory lists 656 entries. We fetched the directory and the `GVEC_f67/coils/` block by byte range, checking HDF5 signatures, lengths and the three entry CRCs. The full 1.42 GB ZIP was not downloaded. SLAM and SLNAM files contain DESC Fourier coil and current labels. T-260–262 check the SLAM-A boundary and axial field. These fields belong only to their own designs.

| File in the coils folder | SHA-256 |
|---|---|
| `SLAM-field-09-09-26_2.h5` | `22e1777fa06adbd7436e3c0a7d34fbef90ad6578d32ad62d5960cc3eb213e2b8` |
| `SLNAM-field-09-09-26.h5` | `95b6fbb828701ac596185905af545d344f90c74ef3479f163060b18d2f487496` |

## T-260–262 · How much room does SLAM-A leave?

**PRELIMINARY. Park SLAM-A orbit work.** The archived vacuum design has a tight bend, a magnetic hill at the edge and a large ripple penalty. Enlarging it buys room at the cost of longer required energy confinement. These results apply to Gaur et al.'s SLAM-A only. Qiu's R = 4 option remains a separate lead.

### T-260 · Published boundary and pressure

[Gaur et al. §§4–6 and Figs. 6–9](https://arxiv.org/pdf/2610.06085v2) truncate the SLAM equilibrium to keep the mirror section round. We use that specific surface. Its Fourier volume is 0.14248450 m³ against 0.14248453 m³ in their GVEC archive. At 159.25 m³ the linear scale factor is 10.378. The plasma spans roughly 43.8 × 20.4 × 9.8 m with 520 m² of surface. A 3 GW source gives 2.403 GW of neutrons. The area requirement for a **wall** at 3 or 2 MW/m² average is 801 or 1,202 m².

The archived axis field ranges from 3.600 to 5.151 T, a ratio of 1.431. Scaling the maximum on axis to 25 T implies a 17.47 T minimum. The illustrative T-254 broad pressure of 2.633 MPa requires peak β of 2.17% there. This prices a pressure requirement in a vacuum field. It gives no finite-pressure equilibrium or conductor limit.

The archive's edge well metric changes from +0.740% for the parent stellarator to −0.681% for SLAM-A. At normalised radius 0.8, effective ripple rises from 0.00479 to 0.07083, a factor of 14.8. The paper also reports increased local turbulent heat flux near the transition coils. The ripple ratio is a geometry comparison. A heat-loss prediction needs the collisionality regime and radial electric field.

### T-261 · Wall and coil clearance

A periodic Biot–Savart sum over 66 filament windings recovers all 513 archived magnitudes along the supplied magnetic axis within 1.4 × 10⁻¹⁰ relative error. This checks the coil conventions on that curve. The nearest winding is a modular stellarator coil. The sampled minimum plasma-to-centreline distance is 1.156 m at the reference volume. The corresponding circular mirror-coil distances exceed 4.6 m.

For a smooth parallel offset t before folding or self-contact, the toroidal surface area is A + Ct, where C is twice the integrated mean curvature. The integrated Gaussian curvature vanishes for a torus. In scaled units A = 519.75 m² and C ≈ 724.2 m. At 3 MW/m² a 0.389 m offset leaves **at most 0.768 m** from wall to filament. This must cover blanket, shield, structure, insulation and part of the winding. At 2 MW/m² the formal offset of 0.942 m already reaches a sampled curvature limit near 0.937 m. That 5 mm difference is too small to settle the real wall shape. Neither figure addresses local neutron peaks.

### T-262 · Enlarge the machine at fixed output

Allow an illustrative 1 m between wall and nearest coil centreline. For size multiplier k relative to T-260, let g be its reference sampled clearance. Solve A k² + C k(gk − 1 m) = required area. Smallest distances estimated from samples are upper bounds, so the implied sizes are optimistic. The wall alone is a parallel surface. We impose a distance to the coil behind it. We do not assume every layer can be a regular parallel offset.

Keep 30 keV, 50:50 D–T, 70% deposited alpha power and 40 MW of auxiliary power unavailable. Integrate 1 − s² and its square against Gaur's tabulated vacuum volume, with s = ρ². Volume-weighted means are 0.66614 and 0.53270. At fixed output density falls as k⁻³ᐟ² and the stored thermal energy grows as k³ᐟ². Q10 allows 655.69 MW of nonradiative losses. The open comparison and parity times below are superseded by T-277 and T-282. Historically, matching the [best nominal selective drift pump](t251_short_mirror.md#t-259--where-does-the-current-go) allows 516.38 MW.

| Wall average | Extra linear size | Wall offset | Plasma volume | Peak pressure | Stored energy | Time for Q10 | Historical open parity |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 MW/m² | 8.0% | 0.249 m | 201 m³ | 2.35 MPa | 471 MJ | 0.718 s | 0.911 s |
| 2 MW/m² | 24.5% | 0.439 m | 307 m³ | 1.90 MPa | 582 MJ | 0.888 s | 1.128 s |

In that historical comparison at a hypothetical 1 s the first case leads the open ceiling by 45.8 MW. The second trails by 65.9 MW. Reopen for a credible transport estimate, an improved transition design or a decision that requires this comparator. No guaranteed boundary heat savings.

**Verification and reproduction.** [Archive reader](../scripts/t260_archive.py) lists byte ranges of [Zenodo 23158823](https://doi.org/10.5281/zenodo.23158823). The coil member is `SLAM-A-post-process-final/GVEC_f67/coils/SLAM-field-09-09-26_2.h5`, stored locally as `logs/t259_SLAM-field-09-09-26_2.h5`. Selected entries were CRC-checked. We read numerical arrays with pickling disabled and h5py 3.16 in an isolated local directory. No archived code was executed. [T-260](../scripts/t260_slam.py) checks an analytic torus in both orientations, curvature closure, triangles versus spectral quadrature and the [GVEC comparison](t260_slam.json). [T-261](../scripts/t261_clearance.py) checks a circular loop and [four resolutions](t261_clearance.json). The last two sampled gaps differ by 3 mm. Resampling interpolates one published grid. [T-262](../scripts/t262_size.py) checks the [size solutions](t262_size.json) by root finding and coarsens the volume table. Independent finite-difference offsets reproduced both wall areas within 0.05%. Integration over normalised volume reproduced both energy inventories within 1 J. All runs used the local CPU.

## Equal-output pressure check

Use the T-251 active volume 159.247 m³, isothermal pure 50:50 D–T at 30 keV, equal electron and total ion densities. The uniform reference at 2 × 10²⁰ m⁻³ has pressure 1.923 MPa. At fixed temperature fusion rate scales with pressure squared. For the published profiles p = p₀(1 − s²)ᵐ, assume equal volume per unit normalised toroidal flux s. Equating integrated power gives p₀/p_uniform = 1/√I with I = ∫₀¹(1 − s²)²ᵐ ds. The product of 2j/(2j + 1) from j = 1 to 2m agrees with independent numerical quadrature within 10⁻¹³.

| Profile | I | Peak pressure | β₀ at 5 T | β₀ at 6.25 T | Fig. 9 shift reference | Maximum on-axis field at reference |
|---|---|---|---|---|---|---|
| Broad, m = 1 | 8/15 | 2.633 MPa | 26.47% | 16.94% | ≈25% | 20.6 T |
| Steep, m = 3 | 1024/3003 | 3.292 MPa | 33.10% | 21.18% | ≈15% | 29.7 T |

Both predictions held. At 5 T in the middle of the straight, both exceed the respective half-minor-radius magnetic-axis displacement reference. At 6.25 T only the steep profile exceeds it. For R = 4 the maximum on-axis field is four times the midpoint field. The conductor field requires a coil model. The displacement reference measures equilibrium distortion. It sets no proven stability or heating limit.

At fixed power and similar profiles, volume scales as 1/p₀². At 25 T the steep case needs 1.994 times the reference volume to reach the displacement line. At 20 T the broad case needs 1.121 times. A real dV/ds, temperature gradients and dilution can move these estimates. [Calculation](../scripts/t254_linked_pressure.py) · [inputs, checks and results](t254_linked_pressure.json).

## T-255 · First wall around the bends

**PRELIMINARY · geometric screen clears.** Keep Qiu's proportions for the next public geometry check. Their [preprint, §§II and IV](https://arxiv.org/pdf/2610.33529) supplies the axis, shaping and magnetic configuration. The scaling to 3 GW, circular wall, neutron limits and pumped-mirror comparison are our assumptions. The 25 T screen uses the maximum field on axis. Magnet engineering still needs the winding field.

Take two 4.8 m straights joined by semicircles of radius 1.2 m, with a 0.2 m reference plasma radius at the field minimum. Let f be the length average of Bmin/B along the axis. First-order magnetic flux conservation gives a cross-sectional area proportional to 1/B. For R = 4, ¼ ≤ f ≤ 1. Both endpoints are deliberately extreme bounds. Scale all lengths by k so that π(0.2 m)² × (9.6 + 2.4π) m × f × k³ equals 159.247 m³. The axis circuit then spans 71.9–114.2 m, each straight 20.1–32.0 m and each bend radius 5.04–8.00 m.

For a circular tube of radius w around the axis of length L, area = 2πwL for w below the bend radius. Spread 2,403 MW of neutrons over this area. Use the larger of the required wall radius and a first-order plasma envelope of 0.2k √[(1 + 0.41)/(1 − 0.41)] metres, taking the paper's ξ₀ as the maximum ellipticity parameter. This conservatively combines the largest assumed ellipticity with the weakest field within the first-order construction.

| Mean load limit | f | Wall radius used | Bend radius less wall radius | Bare wall length × width |
|---|---|---|---|---|
| 2 MW/m² | 1 | 2.66 m | 2.38 m | 35.5 × 15.4 m |
| 2 MW/m² | ¼ | 2.06 m | 5.94 m | 52.1 × 20.1 m |
| 3 MW/m² | 1 | 1.77 m | 3.26 m | 33.8 × 13.6 m |
| 3 MW/m² | ¼ | 2.06 m | 5.94 m | 52.1 × 20.1 m |

The geometric space shrinks monotonically with f. At f = 1 and fixed straight length, the zero-build lower limits on bend radius are 3.18 and 2.32 m at 2 and 3 MW/m² respectively. These solve 2πd(2L_straight + 2πd) = required area, subject to d exceeding the plasma envelope. Changing d requires a fresh magnetic solution. Axis length alone cannot give conductor length.

The gap is the space per side before the two inboard assemblies meet. Allow for plasma displacement, extra stand-off, blanket, shield, coils and supports within it. The zero-gap construction at f = ¼ puts the wall at the estimated plasma envelope. Actual local neutron peaks, higher-order shaping and coil clearances remain unknown. A clash would rule out that packaging choice. Require public field and coil coordinates before treating the available space as usable. [Script](../scripts/t255_linked_wall.py) · [Area and volume checks](t255_linked_wall.json).

## T-257 · When does closing the ends pay?

**PRELIMINARY · T-277 and T-282 supersede the open margins and parity times.** For the broad R = 4 profile, 0.64 s of thermal energy confinement would just cover our Q = 10 heat balance. In the historical comparison about 0.68 s would match the 50 m mirror if its balancing electrons have to escape over the end barrier. Matching its favourable local electron removal case takes about 1.12 s. Only the standalone linked balance remains current. We have no measured or simulated confinement time for the hot linked plasma.

The comparison uses the same 3 GW fusion output, 30 keV, 159.25 m³, pure D–T, 70% alpha deposition and 40 MW of auxiliary power unavailable for heating the fuel. Both geometries must allow the neutron wall area. Their local loads and magnet costs remain open. The historical open reference uses [T-252](t251_short_mirror.md#t-252--change-only-the-pump-clock), including its estimate of classical side loss. Other open-machine losses would reduce its advantage. [T-258](t251_short_mirror.md#t-258--can-a-neutral-pump-keep-the-fuel) replaces the open machine’s generic power deduction with explicit neutral-beam and electron costs for one proposed pump.

At equal output in T-254, the linked profile has the same volume integral of density squared as the uniform open case. That fixes bremsstrahlung at 21.92 MW for both. The thermal inventory scales with the integral of density. Its ratio to uniform is (2/3)/√(8/15) = √(5/6), giving 419.24 MJ including both species. Define τ here as that energy divided by **all nonradiative thermal losses combined** through bends, sides and exhaust. Ignore any partition between those paths for this bound. With f the fraction of alpha power deposited and U the unreturned part of the 300 MW auxiliary allowance, the linked margin in MW is

    300 − U + 596.59 f − 21.92 − 419.24 / τ[s].

Subtract the target margin from the available heating to get the loss cap. The rows below use U = 40 MW and f = 0.70. In the superseded open rows an upper pump rate stresses the open case. Paired means electrons leave locally at the assumed low energy cost.

| Target | Target margin MW | Linked loss cap MW | τ to match, s |
|---|---:|---:|---:|
| Q = 10 thermal balance | 0 | 655.69 | 0.639 |
| Nominal pump, end electrons | +35.95 | 619.74 | 0.676 |
| Nominal pump, paired | +279.77 | 375.92 | 1.115 |
| Upper pump, end electrons | −85.49 | 741.18 | 0.566 |
| Upper pump, paired | +235.50 | 420.19 | 0.998 |

Matching a negative margin still fails Q = 10. At the illustrative one second the linked margin is +236.45 MW. In the historical comparison it clears the nominal end case by 200.50 MW and misses nominal paired by 43.32 MW. With all auxiliary power returned to the linked plasma, the latter gap falls to 3.32 MW. The upper paired case is within 1 MW at equal U. Treat those near ties as unresolved. At one second and U = 40 MW, matching nominal paired needs 77.26% linked alpha deposition if the open case retains 70%.

**Decision.** [T-259](t251_short_mirror.md#t-259--where-does-the-current-go) puts the MARS-style drift pump on the end-electron branch. At the superseded rates even the most favourable nominal open case is matched at 0.812 s in this linked model. For a linked loss estimate, ask whether the total thermal drain clears the relevant cap after allowing for exhaust and control power. Qiu's surviving particle fraction supplies neither τ nor f. No new orbit run. The [calculation](../scripts/t257_linked_budget.py) checks the integrated pressure and squared density against analytic values, rebuilds each open margin from ion and electron losses, and substitutes each threshold back into the balance. [Saved results](t257_linked_budget.json).

## T-256 · What GAMMA 10 can test

**GAMMA 10, plug response.** [Yatsu et al., EX4/6, §II and Figs. 1–3](../papers/Yatsu_1998_IAEA_GAMMA10_Confinement_EX4_6.pdf#page=3) report switching on electron cyclotron heating at one end, then compare with heating both ends. During the one-ended pulse the driven end loses fewer ions, the opposite end loses more, and central line density shows no gain. With both plugs the two end currents fall and central line density rises. Use driven and opposite labels because the text and figure disagree on east versus west.

For a first external test, normalise each current to its pre-pulse level. Fix the incoming ion distribution, source, field, potential history, charge exchange, radial losses and detector acceptance from independent information. The plug potential itself was inferred from an escaping-ion spectrum. If necessary use that spectrum to set the driven barrier, then withhold the opposite current and the two-plug response. Never feed in radial loss inferred from those same currents. Predict the sign and size of the redistribution before scoring. Failure to reproduce the opposite-end rise would expose a missing path. Require a time-dependent particle balance to score the density trace. Our symmetric steady calculation alone cannot do this. Check the availability of inputs and uncertainty bands before commissioning code.

**Input audit · stop at qualitative response.** Yatsu §3 gives a central ion temperature near 4 keV, perpendicular to parallel temperature ratio around ten and an escaping population near 0.35 keV. Charge exchange depletes the hot ions. Fig. 1 gives sampled current densities. The reported 9% and below 3% radial loss estimates use changes at the two ends. Reusing those estimates to predict the opposite end would put the answer into the inputs. The public traces in this check lack an independently matched incoming distribution, losses and detector mapping. The [part E model](../scripts/check_stage3a_door.py) uses Maxwellian entries and a specified removal time. A successful sign check would test reflection and redistribution only.

**Steady end drain.** [Nakashima et al. (1999), Fig. 10 and accompanying text](https://www.jstage.jst.go.jp/article/jspf/75/10/75_10_1211/_pdf#page=7) infer central particle confinement of 40 ms at 85 ms and 15 ms at 120 ms, from source and particle balance. Their Pastukhov estimates are 38 and 12 ms respectively. Only the later point is steady. The central potential uses a beam probe and the plug contribution uses escaping ions. The earlier [GAMMA 10 experiment](https://doi.org/10.1103/PhysRevLett.55.939) also reports agreement with the axial-loss scaling. This supports the mechanism behind the [direct loss term](../scripts/t243_budget.py). It leaves the pumped fraction, electron return energy and total heat loss untested. Reopen on shot-matched parallel temperatures, independently constrained barriers, absolute loss currents and pump accounting. No transient solver commissioned.

**Validation candidate.** [Inutake et al. (1985)](https://doi.org/10.1103/PhysRevLett.55.939), reproduced in [FPA-92-11, Fig. 2.12](https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fpa92-11.pdf#page=27), offers a barrier scan. The [original Fig. 3 and independent source review](c17_evidence.md#experimental-checks) identify shared analyser inputs and collisional contributions. Only attempt a retrospective shape check if both effects can be bounded. No calibration of pump losses or radial heat.

**Tormac, boundary loss.** [Pincosy et al.](https://digital.library.unt.edu/ark:/67531/metadc830226/) measured the outgoing cusp distribution. Converting it to 1–1.5 ion gyroradii per boundary assumes an ion temperature and divides the width between two boundaries. The periodic box cannot predict that probe signal directly. A boundary model must account for the open field and probe response and predict the energy decay separately.

These are candidate comparisons. No experimental validation has been claimed. The three manual downloads provide numerical or theoretical checks, described in the [archive review](../notes/obscure_concepts_review.md) and [FRC options](frc_options.md).
