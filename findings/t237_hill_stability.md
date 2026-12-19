# T-237 · Can the elongated Hill plasma stay upright?

**PRELIMINARY · Blocked on global stability.** The static 1 m radius, 10 m long field-reversed configuration has no demonstrated way to keep the plasma from tipping at the scale needed for D–T. Park further orbit and edge calculations on this design. A global tilt can ruin confinement far faster than the thermal inventory turns over. A calculation with a fixed field cannot see it.

The cheapest way to reopen this case is evidence of a sustained, multimode equilibrium near the scale below, with a credible current and power supply. A measured or computed evolution into a different equilibrium would need its own power and alpha budgets. The conclusion applies to the specified static prolate Hill interior. No growth rate or disruption time has been measured for it.

## Why turning up the field works against us

For [T-231](t230_power_and_orbits.md) take a = 1 m, half-length c = 5 m, E = c/a = 5, both species at 12 keV. The [T-236 example](t236_composition.json) has five helium nuclei per hundred electrons, Z_eff = 1.2 with fully stripped carbon, equimolar remaining fuel, Q = 10, 20% reserve and assumed energy confinement time 0.578 s. Its first sampled field to clear the conservative deposition requirement is 3.5 T. The 3 T bound leaves actual deposition unresolved.

| Equatorial field | Alpha floor / required | s̄ at √(mT) / √(2mT) | S*/E, pure / mixture at peak | Mixture at mean density |
|---:|---:|---:|---:|---:|
| 3 T | 40.61% / 63.14% | 21.21 / 14.99 | 17.05 / 17.91 | 12.11 |
| 3.5 T | 52.71% / 36.33% | 24.74 / 17.49 | 19.89 / 20.90 | 14.13 |
| 4 T | 64.60% / 18.93% | 28.27 / 19.99 | 22.73 / 23.88 | 16.15 |

A stronger field makes the alpha orbit smaller. It also shrinks the fuel-ion orbits which can slow the tilt. At 3.5 T the perpendicular birth alpha radius is 77.0 mm and the reference D–T ion radius is 5.05 mm or 7.15 mm depending on thermal speed. Their ratio is 15.23 or 10.77 at **every field** here. Scaling radius and field together cannot tune them independently at fixed temperature and shape.

[Belova et al.](https://bp-pub.pppl.gov/pub_report/2000/PPPL-3456.pdf) weight the local inverse gyroradius by r/a from the midplane null to the separatrix. With x = r/a and Bz/B₀ = 2x² − 1, the integral of x(2x² − 1) from 1/√2 to 1 is 1/8. Hence s̄ = a/(8ρᵢ₀). The first convention uses ρᵢ₀ = √(mT)/(eB₀) and the mean D–T ion mass. E divides s̄ by five. **S*** uses the ion skin depth instead. Use the O-point density following [Groenewald et al. 2026, footnote 10](https://doi.org/10.1088/1741-4326/ae96c0). The mixture uses inverse depth squared μ₀e²Σ nⱼZⱼ²/mⱼ. The mean-density column tests sensitivity to density convention.

For our pure, single-mass reference only, S* = 2√4.04 s̄. Thus S*/E of 3–4, 4.3 and 16 map to Hill-equivalent s̄ of 3.73–4.98, 5.35 and 19.90 respectively (2.64–3.52, 3.78 and 14.07 with √2). These are scale comparisons at E = 5. Converting another experiment's actual s̄ requires its field and density profiles.

## What comes closest?

- **Passive stabilisation.** [Belova et al., PPPL-4150](https://bp-pub.pppl.gov/pub_report/2006/PPPL-4150.pdf) report benign saturation for S* below 20 at E near 6, and an experimental range around S*/E ≤ 3–4. The 3.5 T Hill example has S* about 100. The [wall, rotation and shaping review](../notes/lit_global_stability_digest.md) gives close-shell results for flattened configurations, strong rotational shear and profile-specific hollow-current results. None covers this prolate, stationary, Jφ proportional to radius case.
- **Directed fast ions.** [Groenewald et al. 2025, Figs. 4–7](https://www.osti.gov/servlets/purl/2586639) compare 500 A of 25 keV injection with beams off at radius 0.4 m, length 3 m, S* = 16.1, E = 3.75, S*/E = 4.3. The beam case keeps tilt small over the simulated interval. The [2026 C-2W comparison](https://doi.org/10.1088/1741-4326/ae96c0) is relevant to beam drive, fuelling and bias. Its beam-termination study also cautions that loss of heating can extinguish the plasma. Beam-off decay alone cannot establish tilt. [Hoffman et al.](https://doi.org/10.1088/0029-5515/49/5/055018) propose rotating fields and tangential beams for reactor extrapolation. I found no corresponding demonstration at the Hill target.
- **Strongest counterexample.** [Steinhauer 2011, p. 13](https://doi.org/10.1063/1.3613680) reviews [Omelchenko's simulations](https://doi.org/10.1063/1.873963) up to S*/E = 16. They had opposite toroidal fields across the midplane and poloidal ion flows near the Alfvén speed. Keeping only n = 0, 1 showed no clear tilt. Permitting n through 4 in later work led to major restructuring with survival. This is a genuine lead for a different state. The [intermittent merging simulations](https://doi.org/10.1088/1741-4326/ae11c7) also rely on driven flow. Carrying the static Hill orbit result across that change would assume the answer.

## Can the fusion products or a beam pay for control?

At 3.5 T the thermal inventory is 70.70 MJ, alpha births supply 205.95 MW, and the entire Q10 auxiliary allowance is 103.57 MW. Illustratively, 30 ms **energy residence** gives 6.18 MJ of fast alphas, or 8.74% of thermal energy. For an isotropic population this is also the volume-integrated pressure ratio. They have zero mean directed current at birth. Orbit selection could change that, but the resulting current and its contribution to stability remain unknown.

For comparison, one rotating-beam example summarised by [Belova et al.](../notes/Belova_2000_PoP7_Tilt_Stability_Prolate_FRC.txt#L112) used roughly 40% of combined energy. Reaching that inventory here would take 47.13 MJ, equivalent to **229 ms** at full alpha birth power or **455 ms** at full auxiliary power with ideal coupling. This comparison supplies a scale, never a universal stabilisation threshold. The design gets zero stabilisation credit from the alphas.

## Flux sustainment

The [calculation](../scripts/t237_hill.py) uses the [NRL transverse Spitzer resistivity](https://homepage.physics.uiowa.edu/~ghowes/teach/phys4731/resources/NRL_Plasma_Formulary_2023.pdf#page=30), 1.03 × 10⁻⁴ Z_eff lnΛ / Tₑ[eV]³ᐟ² Ω m, with lnΛ = 17. At 3.5 T, Jφ in magnitude is B₀(4/a² + 1/c²)r/μ₀. Integrating over the half-ellipse gives 37.51 MA. Integrating ηJ² over the volume gives **1.70 MW**, 1.64% of the Q10 allowance. Dissipation scales linearly with effective resistivity. At 61 times this value it would consume the full allowance even at perfect coupling. Actual current-drive efficiency, formation and control power are unresolved.

With edge flux held fixed, divide 2π times the magnitude of ψ at the null by the resistive loop voltage there. The initial scale is 2.75 Wb / 0.0565 V = **48.65 s**, about 84 energy confinement times. This estimates an initial rate. A burn duration or a self-consistent resistive evolution would require boundary conditions and a current source. In particular the profile still demands 11.25 MA/m² as density falls to zero. On the outer midplane J/(enₑ) reaches √(Tₑ/mₑ) about 0.144 mm inside the ideal edge and diverges. Treat that distance as a warning about current closure. The local fluid estimate has already run below an ion orbit scale.

[Numbers](t237_hill.json) · [Independent quadrature and scaling checks](../tests/test_t237_hill.py). The checks cover the equilibrium integrals and arithmetic. Stability remains a literature screen.
