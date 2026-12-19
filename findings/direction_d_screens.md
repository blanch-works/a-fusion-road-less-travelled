# Direction D · Which D–T configuration earns a coupled power balance?

**PRELIMINARY.** The two FRC shortcuts below miss their targets. The [other FRC routes](../notes/frc_test_campaign.md) need missing evidence or a stronger host. Switch the next budget check to a tandem mirror burning equal parts deuterium and tritium. The original proton–boron receiver stays closed. Assign zero guaranteed saving for profile shaping throughout.

## T-240 · Compressed pulse

[Slough et al. (Slough2012), NIAC Phase I, pp. 13–14, Eq. 4 and Fig. 7](https://www.nasa.gov/wp-content/uploads/2017/07/niac_2011_phasei_slough_fusionrocket_tagged.pdf#page=15) give the dwell estimate and projected compression states. We use the axial endpoint nᵢ = 1.4 × 10²⁵ m⁻³, Tᵢ + Tₑ = 15 keV, and take the projected axial separatrix radius of 8.8 mm as r₀. We take the incoming liner speed of 2.5 km/s from the Merged FRC column. Applying the approximation below Eq. 4 gives our **assumed 7.04 µs dwell**. The same design assumptions (560 kJ, 0.18 kg) give 2.494 km/s as an arithmetic cross-check. A measured time history could change the answer.

Charge the full initial thermal inventory 1.5 nᵢ (Tᵢ + Tₑ) once, temperatures in energy units. Hold temperature and volume fixed with equal reactant depletion. The fraction consumed is x/(1+x), x = nᵢ ⟨σv⟩ t/2 using [Bosch–Hale](https://doi.org/10.1088/0029-5515/33/12/513). Divide the fusion energy by this inventory to get Q_fill.

| Tᵢ and Tₑ in keV | Q_fill at 7.04 µs | Time to Q_fill = 10 |
|---|---:|---:|
| 7.5 and 7.5 | 0.990 | 72.77 µs |
| 15 and 0, formal ion limit | 5.211 | 13.68 µs |

Both shortfall forecasts hit. Equal temperatures need 10.34 transit times. At the projected 35 mm length, using the report’s assumed 560 kJ liner kinetic energy as the denominator gives 0.76 for a uniform cylinder and 0.51 for a uniform ellipsoid at equal temperatures. Geometry and the chosen denominator matter when comparing published gain claims. Park this plateau. A full cycle would require a supported burn history, compression work, mode growth, alpha heating and recovery. [Calculation](../scripts/t240_pulse.py) · [results](t240_pulse.json) · [independent depletion and beam tests](../tests/test_t240_241.py).

## T-241 · Beam-supported compact FRC

Take the [Belova et al. operating point](https://www-pub.iaea.org/MTCD/Meetings/FEC2006/th_p3-16.pdf) at S* = 18, elongation 1.1 and beam speeds 4–6 times the Alfvén speed. Hold the orbit scale p/(qBa) at 4/18 to 6/18 with the same pitch and species convention. The equal-volume, equal-peak-pressure compact example has radius 1.657 m, half-length 1.822 m, field 3.202 T and mixture S* = 173.1. The implied rigidities give **33.0–73.5 MeV per deuteron** using relativistic momentum. [ITER's design](https://www.iter.org/machine/supporting-systems/external-heating-systems) supplies the 1 MeV neutral beam comparison.

Both exceed the preset tenfold stop. At that field a 1 MeV beam preserves those relative orbits only up to radii 0.287 and 0.191 m respectively. Park direct transfer of this mechanism. Required current, power and drag forecasts remain unscored. A different orbit distribution needs stability evidence at the new scale. [Calculation](../scripts/t241_beam.py) · [results](t241_beam.json).

## T-242 · Boundary transport

The [two resonances](t242_modes.json) reach 106.6% and 103.2% of the corresponding strip growth maxima. [Both grew in the nonlinear pair](t242_resonance.md). At equal pressure slope the mixed profile carried 37.79% less energy at matched age and 26.29% less over the fixed interval. This preserves a lead. Longer wavelengths remain outside this box. Zero guaranteed design saving.

## T-243 · Pumped mirror

Compare [pump drain](../scripts/t243_pump.py) and [direct end escape](t243_budget.json) separately. Reuse T-131's 10 T central field, 50 T throat, 3 T barrier over 6 m and ion potential 3.767 Tᵢ/e. These are demanding inherited assumptions. Use equal temperatures, pure 50:50 D–T at nᵢ = 2 × 10²⁰ m⁻³. Available heat per volume at plasma Q10 is fusion power times (0.1 + deposited fraction × 3.5/17.6), less bremsstrahlung. All sampled temperatures and thresholds were filed before the particle run.

Charge 3 kT per removed ion and replacement electron as an inventory proxy. This gives required nτ_N = 3 nᵢ² kT / available heat. The species drain rates enter as a number-weighted mean. In the separate direct-only model the electron escape current balances the ion current, giving an electron barrier of about 7.74 kT and considerably higher energy per escaping pair. Introducing a pump changes that balance. Adding the two percentages as independent costs would require a joint model.

| keV | Required pump nτ_N at full deposition, 10²⁰ s/m³ | Coincident direct end loss as share of heat allowance | Electron barrier, kV |
|---:|---:|---:|---:|
| 15 | 1.2994 | 97.7% | 116 |
| 20 | 1.0853 | 53.0% | 155 |
| 30 | 1.0501 | 27.9% | 232 |

The 15 keV direct-only forecast missed. The coincident calculation spends nearly the whole 15 keV budget at full deposition. The [unchecked T-277 split estimates](../notes/t277_check.md) spend ≈369/200/105% at 15/20/30 keV. Pump-only eligibility is unchanged. The comparison includes no margin for side transport or plug sustainment. [A modern tandem study](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/E449D8C02AB9115173939B5C4649BD5E/S002237782510055Xa_hi.pdf#page=32) uses a different plug and temperatures. Its projected gain and beam powers belong to that configuration.

The [36 scored rows](t243_pump.json) reuse twelve population solutions across three lengths. The particle stage uses the T-131 RF-off pitch-scattering model, 20,000 and 1,000 samples, a 2% density iteration tolerance and eight iterations at most. Require convergence and trapped/passing density ≤ 1. Only the 10 ms pump at 20 and 30 keV qualified, with ratios 0.966 and 0.799. At 15 keV even the fastest pump gave 1.492. The slowest two 20 keV settings also missed convergence. Retain the other rows for audit only.

| keV | Pump nτ_N at 300 m, 10²⁰ s/m³ | 30 m | 100 m | 300 m |
|---:|---:|---:|---:|---:|
| 20 | 7.579 | 143.2% | 43.0% | 14.3% |
| 30 | 9.162 | 114.6% | 34.4% | 11.5% |

Percentages use the nominal pump rate and full deposition. Both pump predictions hit. [Independent check](../scripts/t243_check.py) rebuilt rates from entry probabilities, eligibility, all shares and direct balance from the saved powers and lifetimes. Maximum closure or RF-off energy error 5.11 × 10⁻¹⁵. Largest probability still circulating at the horizon 6.21 × 10⁻⁶. These checks cover arithmetic and bookkeeping. The absolute rate inherits the sampling and model uncertainty of the parent run.

## T-244 · Balancing electrons

Keep the direct ion rate fixed. Charge 1.5 kT per pumped ion. In the paired case the corresponding electron leaves locally carrying 1.5 kT. In the end case solve the electron Pastukhov barrier for the **sum** of the two ion currents and charge each escaping electron (1+xₑ) kT. The [two paths](../scripts/t244_charge.py) bracket different assumed current circuits. Neither determines the actual collector power or self-consistent potential. A pump which modifies the direct ion rate needs a new solution.

| keV and length (coincident control) | Paired / end, nominal pump and full deposition | Paired / end, upper pump and 70% deposition |
|---|---:|---:|
| 20, 100 m | 95.9 / 175.3% | 136.0 / 261.2% |
| 20, 300 m | 67.3 / 95.8% | 89.8 / 135.2% |
| 30, 100 m | 62.3 / 123.3% | 91.3 / 188.2% |
| 30, 300 m | 39.4 / 61.7% | 53.8 / 89.6% |

[Both predictions hit](t244_charge.json). The two 30 m cases fail even on pump inventory alone. The upper rate combines each species' one-sided estimate as a stress test. In the coincident control only **30 keV at 300 m** survives both routes under stress. Its end case needs at least 57.90% deposition before radial or auxiliary costs. The electron barrier drops to 6.674 kT. The subsequent tests used that end case. The unchecked split estimates fail both routes even at nominal drain and full deposition.

## T-245 · Plant size

At fixed n and 30 keV, fusion produces 18.84 MW/m³ in a uniform cylinder. [Set radius by power](t245_size.json), and spread 14.1/17.6 of fusion power over the lateral surface. These are area averages. The 2 and 3 MW/m² screens are study choices. At radius a they cap output at 1.25 and 2.81 GW respectively.

| Fusion | Radius | Neutrons at a | Neutrons at a 1 m wall | Heat at a, coincident / split (unchecked estimate) |
|---|---:|---:|---:|---:|
| 1 GW | 0.237 m | 1.79 MW/m² | 0.425 MW/m² | 53.8 / ≈−420 kW/m² |
| 3 GW | 0.411 m | 3.10 MW/m² | 1.275 MW/m² | 93.2 / ≈−740 kW/m² |

All forecasts hit. A first wall at radius ≥0.4251 m clears the 3 MW/m² average at 3 GW. Three 1 GW modules cut the load per surface and triple the active length and end count. [Orbit geometry](t245_gyro.json) exposes a penalty. With isotropic births at 10 T, 40.3% of the smaller module's births are within two maximum alpha gyroradii of its edge, versus 24.5% for the larger. Treating 10 T as vacuum and including pressure depression gives 9.755 T and 41.1 / 25.1%. This warrants checking the wall assumption.

## T-246 · Field and transport

[WHAM](https://wham.physics.wisc.edu/) reports 17 T magnets. [Frank et al., Table 2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/E449D8C02AB9115173939B5C4649BD5E/S002237782510055Xa_hi.pdf#page=31) model 25 T throats. We use 20 and 25 T design sensitivities. Scale actual central, throat and barrier fields together. The entry factor, passing dilution and RF-off pitch equations in [part E](../scripts/check_stage3a_door.py) use field ratios at fixed potentials, temperatures and density. Magnetic moment scales inversely with field so μB stays fixed. That preserves the reduced pump arithmetic. Finite orbits, end gradients, equilibrium and stability require separate evidence.

For a uniform circular source and fixed pitch the set of guiding centres whose circle stays inside the plasma has radius a−ρ and lies inside the translated birth disk. Average (1−ρ/a)² over absolute pitch cosine from zero to √[1−(1−2eφ/Eα)/5], with 113 kV ion plug and 3.5 MeV alpha. This assumes adiabatic motion to a coincident field and potential maximum. A 1 m absorbing wall clears every central gyro-circle here and leaves 90.16% outside the model loss cone. The plasma-edge column assumes immediate removal on any crossing. Surviving orbits still have to slow down and deposit their energy.

| Fusion | Cell / throat T | a/ρ_α | Intact at plasma edge | χ limit | Classical ion | Gyro-Bohm | Bohm |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 GW | 4 / 20 | 3.52 | 52.50% | 0.0133 | 0.00228 | 221 | 469 |
| 1 GW | 5 / 25 | 4.40 | 59.19% | 0.0133 | 0.00146 | 141 | 375 |
| 1 GW | 10 / 50 | 8.81 | 73.83% | 0.0133 | 0.000365 | 35.3 | 188 |
| 3 GW | 4 / 20 | 6.10 | 67.13% | 0.0399 | 0.00228 | 128 | 469 |
| 3 GW | 5 / 25 | 7.63 | 71.45% | 0.0399 | 0.00146 | 81.6 | 375 |
| 3 GW | 10 / 50 | 15.26 | 80.52% | 0.0399 | 0.000365 | 20.4 | 188 |

The unchecked split estimate requires ≈166% deposition, so every field case fails. Coincident control: [calculated diffusivities](t246_field.json) in m²/s. Assign the entire residual at 70% deposition to qᵢ = nᵢ χᵢ kTᵢ/L_T with L_T = a. Divide the limit by ten at L_T = a/10. This local gradient sensitivity sits on a flat inventory. Any real profile must be reintegrated. The [Braginskii](https://www-thphys.physics.ox.ac.uk/people/AlexanderSchekochihin/notes/PlasmaClassics/braginskii65.pdf) single effective ion estimate uses 2ρᵢ²/τᵢ, lnΛ=20, v=√(kTᵢ/mᵢ) and a mean D–T mass. The other scales are ρᵢ²v/a and kTᵢ/(16eB). None is a measurement of this plasma. [All three forecasts hit](../scripts/t246_field.py). The 1 GW machine at 20 T fails under immediate edge absorption. Its wall location matters.

## T-247 · What can the plugs cost?

The Q10 allocation already credits the central plasma with all P_fus/10. Any portion spent elsewhere without returning as central heat reduces the residual one for one. [Compute both ends together](t247_headroom.json) at a 25 T throat, using the 30 and 40 MW beam totals from Frank et al. only as cost probes. Their different design cannot establish our drive requirement. Flux conservation gives throat / depressed barrier radii of 0.106 / 0.433 m at 1 GW and 0.184 / 0.750 m at 3 GW.

In the coincident control at 70% deposition, 1 GW leaves 21.4 MW at L_T=a and a deficit of 2.4 MW at a/10 after classical ion conduction. With immediate edge absorption at the 59.19% ceiling the broad case lands within 0.08 MW of zero. The sign there is unresolved by the physical approximations. At 3 GW, 69.6 or 45.7 MW remains. Diverting 40 MW leaves room for **12.16 or 1.22 times** the respective classical ion heat losses, before any other costs. The steep case then needs at least **69.04%** deposition. All forecasts hit. The unchecked split estimates before drive are ≈−194/−217 MW at 1 GW and ≈−575/−600 MW at 3 GW (broad/steep). No plug power delivery has been demonstrated.

## T-248 · Length and evidence

For L_T=a the [perfect-plug limit](t248_bound.json) is χᵢ ≤ P_available/(2π L nᵢ kTᵢ). At fixed 3 GW, 30 keV and 2 × 10²⁰ m⁻³, with full deposition and zero end losses, the limits at 300, 600 and 1,000 m are 0.483, 0.241 and 0.145 m²/s. The forecast hit. The ceiling falls even if the actual pump share improves. Density remains a separate lever.

- **GDT experiments.** The [7 m device](https://ufn.ru/ufn17/ufn17_5/ufn175d.pdf#page=10) uses expanders and vortex control. [Beam experiments](https://nucleus.iaea.org/sites/fusion-portal/Shared%20Documents/PDF_FEC/FEC2010.pdf#page=126) reached local β near 0.6 with distinct fast and warm populations. A [review of vortex operation](https://www.physics.uci.edu/sites/physics.uci.edu/files/P3-Talk-Relevance-of-Advanced-Nuclear-Fusion-Research-Breakthroughs-and-Obstructions_0.pdf#page=27) reports transverse losses around 10–15% of axial losses. A [later limiter study](https://doi.org/10.25205/2541-9447-2023-18-1-5-13) leaves a substantial unresolved power imbalance. Neither result identifies thermal ion χ at the required conditions.
- **Tandem evidence.** [GAMMA 10](https://doi.org/10.13182/FST01-A11963454) fitted a particle diffusivity of 0.57 m²/s to density profiles, about 14 or 143 times the 3 GW ion heat allowance in the two gradient examples before plug costs. The size is discouraging. A particle coefficient cannot be converted to χᵢ without species heat fluxes and gradients. [TMX-U](https://doi.org/10.1103/PhysRevLett.60.1390) isolated nonambipolar radial losses associated with both central and end processes.
- **Kinetic risk.** [WHAM-like hybrid simulations](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/18F6C59DF101A42FE06C92D0FB6580F9/S0022377825000480a.pdf#page=1) show drift-cyclotron loss-cone scattering can destroy classical axial confinement. A cool population improved retention, with other modes still active. Those results use sloshing beams. At 5 T our thermal a/ρᵢ is about 42 or 74. The actual distribution and edge slope needed to demonstrate stability there remain open.

**Decision.** Block design credit on radial transport and end stability. A measured or validated kinetic heat flux, at specified slopes and a credible plug population, could reopen it. The GDT and tandem evidence reviewed here supplies no matching thermal transport coefficient. A field and wall model is also required before orbit tracking earns compute.

## T-249 · Density

The upper bound improves as 1/n at fixed fusion output and temperature. The pump needs new samples because scattering depends on the actual barrier density. [Two additional density points](t249_density.json) at 30 keV, 300 m, 3 GW and 10 ms converged in five and two iterations. Trapped/passing fell to 0.401 and 0.203. With fixed Coulomb logarithms and unchanged potentials, direct nτ stays fixed. The sampled upper pump nτ changed little. Both forecasts hit.

| nᵢ, 10²⁰ m⁻³ | Radius m | Upper pump nτ, 10²⁰ s/m³ | χ before / after 40 MW, upper and 70% | χ after 40 MW, nominal and 70% | χ after 40 MW, nominal and full |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.411 | 7.044 | 0.0399 / 0.0178 | 0.064 | 0.164 |
| 1 | 0.822 | 7.068 | 0.0810 / 0.0369 | 0.128 | 0.325 |
| 0.5 | 1.644 | 7.024 | 0.1571 / 0.0688 (historical) | 0.245 (historical) | 0.640 |

End route, L_T = a, units m²/s. Divide by ten for a/10. At the lowest density, classical χᵢ at 5 T falls to 0.000365 m²/s. In the original balance at a/10 the stress case allowed about 19 times classical. Increasing radius fourfold increases the enclosed volume sixteenfold. The central 5 T field alone stores B²V/(2μ₀) ≈ 25.3 GJ, about 62% of the [41 GJ in ITER's toroidal field coils](https://www.iter.org/node/20687/toroidal-field-coil-manufacturing-gains-momentum). End fields, external volume and mechanical loads still have to be added. The illustrative 40 MW charge has no demonstrated scaling to this bore.

**Low-density case.** Unchecked hand sensitivities with the separated potential peak give −538 MW nominal and −612 MW upper-drain after reserve. Recompute pump and geometry before setting any radial target. Separately check the loss-cone distribution used for axial confinement. A species-resolved GDT heat balance with measured gradients or a validated kinetic mirror calculation is more informative than another particle-only fit. The sources above leave this open.

| Pump path | Evidence | What the cost comparison supports |
|---|---|---|
| Neutral beam removal of trapped ions | [TMX-U and GAMMA 10 history](https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fpa92-11.pdf#page=62) describes use of beams and a large power burden. | No demonstrated 10 ms removal efficiency at this scale. |
| Wave or drift removal | The same report distinguishes proposed methods from beam experience. | No delivered power or efficiency credited. The simulated sink supplies a removal probability only. |
| Modern tandem beam heating | Frank et al. model 15 or 20 MW per plug with different plasma conditions. | In the withdrawn balance at low density and 70% deposition the stressed end path leaves 71.2 MW before radial losses. Diverting 40 MW leaves 31.2 MW. This is a sensitivity to unreturned power, with the electrical conversion still open. |

The original allowances are withdrawn. [Independent checks](../tests/test_t249_density.py) recover all eight balances and check population closure. Neither measured pump cost nor a demonstrated radial heat limit has been substituted for the assumed values.

## T-266 · Can the low-density mirror afford radial heat loss?

**PRELIMINARY. Historical 300 m comparison only.** At 70% alpha deposition and 40 MW unavailable, T-249 originally left **31.17 MW** in the upper-drain case and **111.09 MW** nominally. These total radial allowances have lost their 113 kV basis. Spread across 3,099 m², the two targets are **10.06 and 35.84 kW/m²**. Any positive electron loss consumes part of the allowance previously expressed entirely as an ion diffusivity. [Independent transport review](c17_evidence.md#electron-heat-beyond-mf-005) finds no usable absolute coefficient.

### What the public evidence measures

| Evidence beyond T-248 | Quantity available | Can it settle the budget? |
|---|---|---|
| [GDT energy balance, 2024](https://doi.org/10.1017/S0022377824000254) | Thermal response of the radial limiters, separate axial and charge-exchange diagnostics | The public abstract describes an integrated balance. I could not extract separate radial ion heat flux and temperature gradient at a common radius. |
| [Large Plasma Device, §3.2](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/turbulence-and-transport-in-mirror-geometries-in-the-large-plasmadevice/86136A094B5C1EC81FD249FCA5C199F0) | Fluctuation-driven particle flux falls as mirror ratio rises. Temperature profiles and fluctuations came from separate runs. | Useful for the sign of a particle response. No heat per particle or hot D–T extrapolation follows. |
| [Frank et al., pp. 12, 16](https://arxiv.org/pdf/2411.06644#page=16) | Model of classical plug transport. Central-cell gradient turbulence was left outside the calculation. | An operating point cannot independently validate the omitted loss. |
| [Pratt & Horton, 2006](https://w3fusion.ph.utexas.edu/old-site/ifs/ifsreports/1126_Horton.pdf#page=3) | Electron-temperature-gradient transport prescription with coefficients tied to L97 and NSTX in Appendix B | Tests sensitivity to a closure. No mirror heat-flux calibration. |

The assumed 30 keV D–T plasma at 5 T has βₑ = 0.0242, compared with 0.27 for the last paper's reactor example. The paper also uses hotter electrons than ions, with a different balance between radial and end losses. The targeted pass found no transferable upper or lower bound at the T-249 point.

### Rejected calibration · arithmetic sensitivity only

[MF-005](MINOR_FINDINGS.md#mf-005) records the inconsistent mass and coefficient paths. Exclude these numerical estimates from design decisions. The table below preserves the original two readings for reproducibility. They provide no credible interval or pass/fail test. The independent heat allowances stand.

[Original page 042513-3](../papers/Pratt_Horton_2006_PoP13_042513.pdf#page=3), Eq. (3) and Tables I–II. Apply the rightmost expression with electron-temperature scale length Lₑ, sound radius ρₛ = √(mᵢ kTₑ)/(eB), and βₑ = 2μ₀nₑ kTₑ/B². Use the mean of the D and T ion masses throughout.

    χₑ = c × [mₑ/(mᵢ βₑ)] × (ρₛ/Lₑ) × kTₑ/(eB)
    Pₑ = 2πaL nₑ χₑ kTₑ/Lₑ

The printed reactor coefficient c = 0.06 gives 0.0084 m²/s with their rounded ρₛ and βₑ, or 0.00857 m²/s with consistent SI inputs at Lₑ = a. The table lists 0.24 m²/s. Recovering that number in SI needs c ≈ 1.68. I could not reconcile the normalisation. Treat the following as alternatives for a sensitivity calculation only.

| Electron gradient | Printed c, MW | Scaled from table, MW | Total χ allowance, upper / nominal m²/s |
|---|---:|---:|---:|
| Lₑ = a | 5.01 | 140.27 | historical 0.0688 / 0.2452 |
| Lₑ = a/10 | 501 | 14,027 | historical 0.00688 / 0.02452 |

Use the sum χₑ + χᵢ only for equal temperatures, densities and gradient lengths, with no other radial channel. At Lₑ = a the two readings land on opposite sides of **both** historical budgets. Both exceed the budget for a steep edge, where using a full core density and temperature in a local gradient estimate is especially uncertain. Holding a profile fixed can demand more heating than the plasma has. Neither result predicts a steady profile.

[Calculation](../scripts/t266_radial.py) · [values and input hashes](t266_radial.json). The calculation recovers the parent allowances from power and area, checks cancellation of B algebraically and at doubled B, and separately obtains the table scaling χ ∝ √Tₑ/(nₑ Lₑ). An independent whole-cylinder calculation recovered all four powers within 1 W and checked their signs against both allowances. Shortening Lₑ tenfold raises this model's loss a hundredfold. The 5 and 140 MW figures are model sensitivities. No measured coefficient was inserted into a design.

**Decision and value.** A few local CPU seconds exposed a change of verdict under two readings of the same source. No GPU or seed repeat. Reopen with a species-resolved heat balance or validated prediction at applicable gradients and loss-cone conditions. Move to the [Tormac boundary question](../notes/obscure_concepts_review.md#best-boundary-question--tormac-3), where the open volume itself changes.

## T-250 · Other families

[Desk arithmetic](t250_families.json) applies only to the stated points. The predictions were recorded after reading the source parameters and before the calculation.

- **Levitated dipole.** A [2026 D–T design](https://doi.org/10.1016/j.fusengdes.2026.115864) directly addresses neutron shielding. The [open manuscript](https://arxiv.org/pdf/2602.20564) gives a 475 mm shield, 90 MW shield heating and a projected 1.2 years for the sacrificial conductor in design A. Keep this route open. Tables 6 and 9 give a concrete audit question. Dividing 543 MJ by 136 MW conducted gives 3.99 s vs 3.5 s tabulated. Design B gives 263/46.5 = 5.66 s vs 5.9 s. Check the inventory and regional definitions before treating the differences as errors. The first estimate omitted the good-curvature radiation term. Using the Table 9 balance, which offsets that alpha heat with radiation per §4.4, and varying only auxiliary input to Q10 gives 3.43 and 4.83 s respectively. Those are required times.
- **Spheromak.** [SSPX](https://e-bib-fe.extra.cea.fr/Default/doc/SYRACUSE/847683/spheromak-formation-studies-in-sspx) sustained discharges up to 2 ms in the cited study. The same 15–30 keV reference D–T budgets imply 0.525–0.650 s, or 263–325 such intervals. Discharge duration and ion energy confinement are different observables. This comparison only identifies the scale of the extrapolation. No measured reactor scaling was assumed.
- **Sheared-flow pinch.** [FuZE's published pulse](https://arxiv.org/abs/1806.05894) used hydrogen and deuterium. Give a hypothetical equal D–T substitution the full 16 µs quiet interval, 10²³ m⁻³ and 2 keV each. The T-240 burn calculation gives Q_fill = 0.000349 and 0.461 s to Q_fill = 10 at those conditions. Park this point. Other currents, densities and compression histories need their own measurement.

The three arithmetic forecasts hit. Keep the dipole as a reference. Keep the open invention round separate.

## Reproduction

The [ledger](../records/LAB_RECORD.md) gives the pre-run tests and execution evidence. The byte-preserving snapshot includes original JSON line endings and the shared driver inputs for the mirror screens. Use it for byte-hash checks after a fresh Git checkout, which normalises CRLF to LF. T-242 has its own completed archives for both arms.
