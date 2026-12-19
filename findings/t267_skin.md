# T-267 · How long must a Tormac skin hold heat?

**PRELIMINARY · Park free streaming. Keep one question about replenishment.** At 3 T, a skin one thermal ion radius thick at the core pressure must hold its heat for **6.29 ms**. Emptying it every 1.04 µs transit would spend the available power 6,032 times over. At half pressure, 3.14 ms would suffice. A mirror that retains heat for one local ion collision time would clear the latter target. The hot energy residence time remains unmeasured.

## What a narrow footprint buys

[Pincosy et al.](https://digital.library.unt.edu/ark:/67531/metadc830226/) inferred about one to one and a half poloidal ion radii per boundary from the combined exhaust in a cold gun experiment. The inference assumed 10 eV ions. See the [archive review](../notes/obscure_concepts_review.md#best-boundary-question--tormac-3). Here those widths serve as trial values. [Council 17 checks](c17_evidence.md#tormac--which-measurements-are-independent) distinguish measured density and temperature from inferred energy decay.

[Levine et al., pp. 81–82](https://info.fusion.ciemat.es/IAEA/IAEA_1978_VOL2.pdf#page=97) proposed a mirror-trapped boundary population. [Hammer, introduction and conclusions](https://escholarship.org/content/qt18q2g8fr/qt18q2g8fr.pdf#page=8) distinguishes the transit of untrapped particles from the collision clock for emptying a trapped sheath. The historical power argument assumes comparable energy and particle confinement. We test how long the energy actually has to stay.

## Area and power accounting

Use the three [T-217](t217_power_allowance.md) uniform, pure 50:50 D–T cores at 12 keV, Q = 10, 70% alpha deposition and a 20% reserve after bremsstrahlung. Allocate the entire remaining side budget to open-field heat. The assumed alpha fraction, mean pressure and magnetic field come from the cylinder screen. The skin gets no fusion credit.

Bend each reference cylinder of length L and radius a into a circular torus of major radius R = L/(2π). This preserves core volume and side area. It is an area proxy for a bicusp. Split the outside of the core into inboard and outboard halves. Each area is 2πa(πR ∓ 2a), giving 30% and 70% at 3 T. Integrate the shell volume element 2πr(R + r cos θ) dr dθ over each half from a to a + δ. This counts each patch once, including the curvature correction. At equal δ the total is 2π²R(2aδ + δ²).

For each patch use δ = (1 or 1.5) √(2mᵢ kTᵢ)/(e Bₚ), with the mean D–T ion mass. Vary Bₚ independently as a sensitivity. Hold both temperatures fixed and vary pressure by density. For a common residence time, τ_required = Σ(1.5 p_skin V_skin) / P_side. Different residence times require Σ(Uⱼ/τⱼ) ≤ P_side. The two descriptions use the same power once.

## Collision-clock sensitivity

At 3 T and Bₚ = 3 T the one-radius skin spans 8.34 mm and stores 0.634 + 1.485 MJ at full pressure. It has 337.10 MW available over 62.83 m², or 5.365 MW/m². The core inventory divided by that allowance is 0.375 s. The open skin holds only 1.67% as much energy as the core.

| Reference field | Bₚ inboard / outboard | Width per side in ion radii | Required ms at full pressure | Ion collision ms at full pressure | Largest skin/core pressure if τ_energy = τᵢᵢ |
|---|---|---:|---:|---:|---:|
| 2 T | 2 / 2 T | 1 | 21.26 | 6.98 | 57.3% |
| 2.5 T | 2.5 / 2.5 T | 1 | 13.61 | 4.46 | 57.3% |
| 3 T | 3 / 3 T | 1 | 6.29 | 3.10 | 70.2% |
| 3 T | 1.5 / 3 T | 1 | 8.17 | 3.10 | 61.6% |
| 3 T | 3 / 3 T | 1.5 | 9.45 | 3.10 | 57.3% |
| 3 T | 1.5 / 1.5 T | 1.5 | 19.01 | 3.10 | 40.4% |

At fixed temperature reducing density to a fraction f reduces stored energy to f of its original value and lengthens the ion collision time by 1/f. Hence power on the collision clock scales as f². At 3 T, f = 0.5 and one radius, the 6.20 ms collision clock would use 51% of the allowance. With both poloidal fields halved and 1.5 radii, the same estimate costs 153%. Cooling the sheath at fixed density changes both clocks and requires a separate energy balance.

Use a/√(2kTᵢ/mᵢ) for the ballistic path estimate. Even the lowest ballistic power in the 54 cases costs 1,508 times budget. At the full-pressure 3 T reference, at most 0.0166% of the instantaneous skin energy can drain on each transit if the remainder is lossless. That fraction refers to stored energy. A birth loss cone has a different denominator.

All ion collision times greatly exceed the transit time. The weakly collisional mirror comparison presupposes trapped orbits, a depleted loss cone and an isolated core. The [NRL ion rate](https://homepage.physics.uiowa.edu/~ghowes/teach/2021phys7729/docs/NRL_FORMULARY_2018.pdf#page=29) with ln Λ = 20 sets a characteristic scale. Mirror ratio, electrostatic potential, electron losses and cross-field replenishment determine how it relates to energy escape.

**Decision.** Measure the skin energy inventory and total escaping ion and electron power together, resolving both boundaries and the feed from the core. A low inventory can also arise through rapid replacement. [Hammer, pp. 106–108](https://escholarship.org/content/qt18q2g8fr/qt18q2g8fr.pdf#page=113) ties the erosion rate to electron heat balance. Check that independent constraint before investing in orbit work.

## Verification and cost

[Generator](../scripts/t267_skin.py) · [54 rows](t267_skin.json) · [independent check](../scripts/t267_cross.py). Rebuilt the allowance from full-deposition ignition rows. Midpoint integration of each half at 32, 128 and 512 points per coordinate gave maximum relative volume errors 2.73 × 10⁻⁴, 1.71 × 10⁻⁵ and 1.07 × 10⁻⁶. The first check missed the 0.5% tolerance using a rounded time coefficient and mass in atomic units. The published rate uses proton masses and agrees within 0.09%. All 54 classifications passed. CPU seconds. This rules out the ballistic shortcut without GPU work.
