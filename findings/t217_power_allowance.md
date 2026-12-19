# Direction D · How much power can the plasma afford to lose?

**T-217 · PRELIMINARY · Both forecasts passed.** For the 2.5 T cylinder, the nominal Q = 10 case allows **3.28 MW/m²** across the cylindrical side. A cooler profile, 70% alpha deposition and 20% reserved for other losses reduce that to **1.92 MW/m²**. For ignition the corresponding values are **2.12 and 1.04 MW/m²**. These are ceilings for a transport calculation. The next question is whether a physically possible boundary fits inside the available radius at those losses.

## Check of the discussion memo

The cylinders are hypotheses from the owner’s discussion with Neon. Use an equimolar, unpolarised, pure D–T plasma with equal ion and electron temperatures of 12 keV and mean pressure 0.75 B²/(2 μ₀). The field sets the pressure scale. The calculation assumes a cylinder filled to radius a and length L. A finite boundary, hollow region, internal field or shortened plasma can change the available volume.

| B, a, L | Mean ion density (10²⁰ m⁻³) | Fusion power (MW) | Q = 10 time, memo → calculated (ms) | Ignition time (ms) | Q = 10 side ceiling (MW/m²) | Ignition side ceiling (MW/m²) |
|---|---:|---:|---:|---:|---:|---:|
| 2 T, 1 m, 15 m | 3.10 | 559 | 530 → 533 | 825 | 1.68 | 1.09 |
| 2.5 T, 0.8 m, 12 m | 4.85 | 699 | 339 → 341 | 528 | 3.28 | 2.12 |
| 3 T, 1 m, 10 m | 6.98 | 1,888 | 235 → 237 | 367 | 8.50 | 5.49 |

All three times fall within 0.86% of the memo, inside the 5% forecast. The memo also estimated what confinement a given layer could deliver. That is a separate question. [T-216](../notes/marker_qualification.md#t-216--which-waves-fit) shows why the favourable T-209 and T-210 profile responses earn zero guaranteed credit here. A linear growth rate divided by a squared wavenumber has the units of diffusivity. Turning it into a heat flux would require the saturated amplitude, phase and energy carried per particle.

## Where the margin goes

For the 2.5 T uniform case the thermal inventory is 67.50 MJ. At Q = 10, 139.05 MW of alpha power and 69.92 MW of deposited auxiliary heat are available. Bremsstrahlung takes 11.20 MW. The remainder is 197.78 MW over 60.32 m² of side area. Ignition removes the 69.92 MW auxiliary contribution.

| 2.5 T, Q = 10 | Fusion (MW) | Bremsstrahlung (MW) | Required time (ms) | Side ceiling (MW/m²) |
|---|---:|---:|---:|---:|
| Uniform, full alpha deposition | 699.2 | 11.20 | 341 | 3.28 |
| Peaked pressure, isothermal | 713.8 | 11.43 | 334 | 3.35 |
| Peaked pressure, cooler edge | 667.6 | 14.73 | 365 | 3.06 |
| Cooler edge, 70% deposition | 667.6 | 14.73 | 466 | 2.40 |
| Also reserve 20% for other losses | 667.6 | 14.73 | 466 | 1.92 |

The last row leaves 58.64% of the uniform budget, below the forecast ceiling of 75%. The reserve divides an existing allowance between channels. It leaves the required total confinement time unchanged. For comparison, reducing deposition alone in the uniform case gives 2.59 MW/m². The largest single deduction in the cooler case comes from the unconfined alpha energy.

The 2.5 T memo offered 462 ms. Even granting that estimate temporarily, the cooler case needs 466 ms before any extra depletion of the fuel or change of active volume. If 462 ms describes only side transport, the reserved case needs 67.50 MJ / (0.8 × 144.98 MW) = **582 ms** for that channel. Check what a quoted time includes before applying it. The earlier margin is too narrow to choose the geometry.

## Engineering checks that change the decision

**Power conversion.** Assume the thermal system recovers 90% of neutron power, all deposited alpha heat and all absorbed auxiliary heat. Allow no thermal credit for escaping alphas or neutron multiplication. For the 2.5 T cooler, 70%-deposition Q = 10 case, the electric margin before magnets, pumping, fuel handling and any additional sustaining loads is **122.9 MW** at 40% thermal conversion and 50% wall-to-plasma heater efficiency. It falls to **1.83 MW** at 35% and 30%. Those efficiencies are sensitivity inputs. Net export requires the remaining loads to fit. Auxiliary power used for sustainment counts once, and any additional power absorbed in the plasma changes Q.

**Neutrons.** Dividing all neutron power by the plasma side area gives 4.76, 9.29 and 24.07 MW/m² in increasing field order. The memo quotes 3.4, 6.5 and 18.2 MW/m². Under the same side-only convention the latter imply receiving radii of roughly 1.40, 1.14 and 1.32 m. Actual wall loads depend on first-wall position, end losses, openings and angular distribution. Keep lifetime and breeding judgements open until the receiving geometry is specified. Raising field at fixed β and temperature increases both the side allowance and neutron power per side area in proportion to B⁴a.

## T-221 · How much alpha energy must stay in the plasma?

**[Conditional screen](t221_deposition.json) · PRELIMINARY.** Of the three cooler profiles, start with **3 T for Q = 10** when testing the memo’s side-loss estimate. At 2.5 T the result depends critically on how much of the layer produces fusion power. At 2 T even the full-radius side case misses the target. These are requirements on energy deposition. The actual deposited fraction depends on birth locations, orbits and slowing down.

The table gives the minimum percentage of born alpha **energy** that must thermalise in the plasma. The pressure shape and cooler edge are as in T-217. Each field has a different radius and length. Read across a row to isolate the effect of the assumptions.

| Field and gain | Offered time | All nonradiative loss | Side only, full radius | Side only, reduced radius |
|---|---:|---:|---:|---:|
| 2 T, Q = 10 | 578 ms | 98.2% | 132.6% | 169.3% |
| 2.5 T, Q = 10 | 462 ms | 70.8% | 98.4% | 127.8% |
| 3 T, Q = 10 | 578 ms | 21.9% | 37.2% | 47.4% |
| 2 T, ignition | 578 ms | 148.5% | 182.9% | 219.6% |
| 2.5 T, ignition | 462 ms | 121.1% | 148.6% | 178.1% |
| 3 T, ignition | 578 ms | 72.2% | 87.4% | 97.7% |

Values above 100% rule out that combination of losses, geometry and gain. The offered times and radial widths are inputs from the discussion memo. Their underlying estimate of turbulent transport remains unverified. No profile benefit from Direction C enters these numbers.

**How to read the time.** With thermal inventory U, quoted time τ, alpha birth power Pα, bremsstrahlung Pᵦ and absorbed auxiliary power Pₐ, the fraction required is [U/(τ(1 − r)) + Pᵦ − Pₐ]/Pα. Use r = 0 for the total nonradiative time. For side transport alone take r = 0.20, leaving 80% for the side. Power already counted as bremsstrahlung stays outside this reserve.

**What radius costs.** In the last column the active radius shrinks by 17.6, 14.1 or 11.8 cm respectively. The excluded annulus contributes no power or thermal inventory in this stress test. Rescale the profiles to the active radius at unchanged mean pressure and hold the assumed loss per active side area fixed. For radius fraction f, inventory, fusion and radiation scale as f² and side area as f. The implied side time becomes fτ. A real layer may produce fusion, radiate, change the flux and deplete alphas. Its width cannot simply be subtracted from every proposed design.

At **2.5 T** the active radius falls from 0.800 to 0.659 m. The cooler case retains 67.86% of the original active volume. Fusion falls from 667.6 to 453.0 MW and the implied side time falls from 462 to 381 ms. Even with complete deposition, the total nonradiative requirement exceeds the available power by 25.0 MW. The side flux would have to drop from 2.422 to **2.019 MW/m²** or below, a 16.6% reduction at full deposition. That is a useful target for a finite-layer calculation.

At **3 T** the reduced-radius case can meet Q = 10 with 70% deposition under the assumed losses. Ignition leaves only 6.53 MW of margin even with full deposition. Prioritise the energy-weighted alpha loss and the radial energy balance at Q = 10. Neutron loading and the feasibility of the field configuration still matter.

**Verification.** The [calculation](../scripts/t221_deposition.py) reproduced all 72 T-217 rows and reintegrated the reduced profiles. A separate interpolation or extrapolation between T-217’s 70% and 100% deposition budgets, scaling their surface ceilings by f, recovered all 54 thresholds within 1.2 × 10⁻¹⁵ absolute. Both [tests](../tests/test_t221_deposition.py) passed. All three [forecasts](../records/LAB_RECORD.md) passed.

**Next decision.** Carry the side allowance through a boundary with separate n, Tᵢ and Tₑ gradients, checking radial power conservation. Debit end and sustainment losses once. A loss above the optimistic ceiling rules out that particular profile at that gain. A loss below the tighter ceiling earns equilibrium, stability and plant checks. Between the two, measure the uncertain term capable of changing the choice.

## Definitions and reproducibility

- With u = (r/a)², volume averages are integrals over 0 ≤ u ≤ 1. The shaped pressure is (1.25 − 0.50u) times the mean. The cooler temperature is 12(1 − 0.35u) keV. Density follows nᵢ = nₑ = p/(2 kT). The shapes probe sensitivity at fixed average pressure and central temperature. They do not solve radial equilibrium or the transition to vacuum.
- Fusion power integrates nᵢ² ⟨σv⟩ × 17.6 MeV / 4, using the [Bosch–Hale Maxwellian fit](https://inis.iaea.org/records/4crxt-2ed10). The [existing fuel routines](../scripts/zero_d_advanced_fuels.py) supply reactivity and the Putvinski bremsstrahlung model at effective charge one. The alpha fraction is 3.5/17.6. The remaining neutron energy supplies no plasma self-heating.
- Define Q using absorbed auxiliary heat. Subtract bremsstrahlung once from deposited alpha plus auxiliary power to obtain the allowable non-radiative power P. The required transport time is ∫1.5p dV / P. The side ceiling is (1 − reserve) P/(2πaL). Other radiation, flows and end leakage must fit the reserve or reduce the side ceiling further. The 70% deposition and 20% reserve are assumed stress cases. Neither is a measured bound.
- [Wurzel and Hsu, Table III](https://arxiv.org/pdf/2105.10954#page=11) quote 2.9 × 10²¹ keV s m⁻³ at 14 keV for D–T ignition. With their nonrelativistic bremsstrahlung convention the calculation gives 2.969 × 10²¹, within the 3% check. The production cases use the fuller bremsstrahlung expression.
- The [calculator](../scripts/t217_allowance.py) and [independent radial integration](../scripts/t217_cross.py) agreed across 1,080 values in [72 cases](t217_allowance.json), worst relative difference 3.81 × 10⁻¹⁴ or less. Changing from 16 to 32 quadrature points changed the integrated terms by less than 4 × 10⁻¹⁶ relative. [Eight tests](../tests/test_t217_allowance.py) cover geometry, power and energy closure, the analytic pressure profile, invalid inputs, the benchmark and pause handling. These checks test arithmetic and implementation. The assumed profiles and efficiencies dominate the practical uncertainty.
