# D–T heat flow and the closed-field orbit test

**PRELIMINARY.** Two different geometries answer two different questions. No reduction in loss from the small turbulence box is credited.

## T-230 · Can the electron temperature stay flat?

The cylindrical calculation assigns heating locally in proportion to fusion power, with equal auxiliary shares, Q = 10, 70% alpha deposition, 70–85% of deposited alpha power heating electrons and a 20% reserve on net heating before internal exchange. For each species integrate the net source over the enclosed volume and divide by the side area at that radius. Positive flow is outward.

All five profiles have the same core. The sampled total peaks at 4.415 MW/m² near 0.834 m, reaching 4.396 at the inner face of the layer (0.882 m). The assumed demand there is 3.485. The [profiles](t230_balance.json) reproduce the T-223 power and T-228 exchange integrals on the shared cases. Halving radial spacing and doubling quadrature order change the common samples by less than the test tolerances.

In the ion-gradient case (electron temperature fixed at 7.8 keV in the outer layer) 12.48 MW flows from electrons to ions within the layer. Yet at 1 m, the electrons still need to carry **2.066–2.446 MW/m²** out of **3.933 MW/m²**. A purely diffusive electron heat law with finite conductivity gives zero at zero temperature gradient. Any claim of a sustained flat electron temperature needs another energy path, such as particle flow, and a consistent particle balance. These numbers describe a required steady flux under the assumed heating. They do not establish a steady solution.

## T-231 · How much alpha power must stay inside?

The Hill model has a 1 m equatorial radius and 5 m half-length. Pressure vanishes at the outer magnetic surface. At uniform 12 keV and equal D and T, fusion births follow pressure squared. The [field and orbit checks](t231_equilibrium.json) include force balance, an independent volume quadrature, axial motion, turning radii and the conserved energy and canonical angular momentum of individual particles.

Use a common assumed energy confinement time of 0.578 s, Q = 10 and a 20% reserve. Required deposition is (thermal energy / time / 0.8 + bremsstrahlung − fusion power / 10) divided by alpha power. Direct two-dimensional quadrature checked the pressure moments used for the [budget](t231_budget.json).

| Equatorial field | Thermal energy | Fusion power | Minimum deposited | Time needed at 70% deposition |
|---|---:|---:|---:|---:|
| 3 T | 51.94 MJ | 674.6 MW | 41.51% | 0.431 s |
| 4 T | 92.34 MJ | 2,132 MW | 4.87% | 0.243 s |

Increasing the field at fixed shape and temperature raises density as B² and fusion power as B⁴. Auxiliary power at Q = 10 rises with fusion power. That explains the sharp change in the fraction required at fixed confinement time. The confinement time itself still needs physical justification in this geometry. The cylinder's 47.37% belongs to its reduced core and assumed side loss.

## T-232 · Prompt access

A particle that reaches the last closed magnetic surface can return. Even if every crossing counts as immediate loss, the 3 T case needs over 58.49% crossing within 5 µs to fail this screen at 0.578 s. **The collisionless model rules out that outcome before tracking any orbits.**

At the surface the magnetic flux ψ vanishes. Conservation of canonical angular momentum Pφ = mr vφ + qψ and speed therefore requires |Pφ| ≤ mva at birth for any orbit that can reach it. Here a is the maximum surface radius. For a birth at radius r and ellipsoid coordinate s = (r/a)² + (z/c)², write R = r/a and ρ = mv/(qB₀). Then Pφ/(mva) = R(vφ/v) − R²(1 − s)a/(2ρ). The directional cosine vφ/v is uniform on [−1,1]. Integrate the fraction of that interval satisfying the inequality over pressure-squared births.

The [independent CPU check](../scripts/t232_cross.py) with `--preflight` gives ceilings of **48.829% at 3 T and 24.652% at 4 T**. Increasing Gauss–Jacobi order from 256 to 512 changes either estimate by under 0.0001 percentage points. On the actual 65,536 pilot births, allowing 0.001 mva of numerical drift gives ceilings of 48.941% and 24.702%. Exceeding a sample ceiling calls for a code check.

The [local pilot](t232_prompt.json) recorded 24,089 of 65,536 crossings by 5 µs at 3 T (36.76%) and 13,033 at 4 T (19.89%). The largest timestep or sample refinement shift was 0.176 percentage points, short reference position error below 8 µm, relative energy drift below 7.2 × 10⁻¹⁴ and normalised angular momentum drift below 4.63 × 10⁻⁵. Independent raw checks and archive readback passed. A crossing permits return. Drag and scattering change angular momentum and speed, so prompt access alone gives no deposition guarantee.

At 0.1 ns the 4060 Ti achieved 1.83 and 2.32 billion collisionless steps/s respectively. A hypothetical 10,000 particles tracked for 30 ms at 0.1 ns cost 3 × 10¹² pushes, about 27 minutes at the 3 T rate before scattering and random-number overhead. At 0.2 ns the estimate is 14 minutes. Neither the slowing time nor the long-time accuracy is established by this pilot.

[Farengo, Zarco and Ferrari, IAEA FEC 2010, pp. 1–3](https://www-pub.iaea.org/MTCD/meetings/PDFplus/2010/cn180/cn180_papers/thw_p7-07.pdf) follow full orbits including drag and pitch scattering in different equilibria. Their deposited fractions concern the later energy calculation. The prompt orbit check uses analytic limits and independent trajectories.

## T-235 · How much energy can escape during slowing?

**PRELIMINARY.** The 3 T pure-fuel Hill control with a common Coulomb logarithm clears a deliberately pessimistic calculation by **0.89 percentage points**. This is a numerical estimate of a bound in one collision model. Species cutoffs and dilution leave 3 T unresolved (T-236). A change to the slowing model, thermal profiles or assumed 0.578 s confinement could consume the margin.

| Field | Required | Estimated deposition floor | Independent integration of the same bound |
|---|---:|---:|---:|
| 3 T | 41.507% | 42.393% | 42.402% |
| 4 T | 4.871% | 66.453% | 66.465% |

At 3 T, write off every birth with immediate kinematic access. That leaves 51.171% of birth power. A further loss of 9.664 percentage points would exhaust the margin. That is equivalent to the remaining population each leaving at 0.661 MeV after depositing the balance. The [calculation](../scripts/t235_escape.py) charges another 8.778 points for possible later escapes and residual energy. It credits energy lost to the plasma anywhere inside the surface.

### Why the estimate is conservative within this model

Use the static T-231 field and equal D–T mixture at 12 keV. Take the [NRL Plasma Formulary, p. 32](https://www.ece.ualberta.ca/~rfed/NRL_FORMULARY_04.pdf#page=32) Maxwellian energy-loss and total transverse diffusion rates. Prescribe deterministic speed loss A = ν_ε/2 and isotropic angular diffusion with direction decorrelation D = ν_⊥/2. With a common Coulomb logarithm, the density cancels from D/A. At 100 keV charge all remaining energy as escaped. Assume each particle either leaves or slows to that energy. There is no time deadline, energy diffusion, electric field, instability or loss of axial symmetry in this test.

Let w = v/v₀, u = r vφ/(a v), Z = −Pφ/(mav₀) − w. Any crossing requires Z ≤ 0. Magnetic motion conserves speed and Pφ. Drag and angular diffusion give Z drift w[A + (A + D)u] ≥ −wD since u ≥ −1. The variance rate of its random increment is w²D[(r/a)² − u²] ≤ w²D. These inequalities hold until first access. Integrate b = ∫wD dt and q = ∫w²D dt using d(−ln w) = A dt. They depend only on the energy reached.

For initial Z = z > b, a crossing by that energy requires a downward random excursion of at least z − b. A continuous martingale run on its quadratic-variation clock is Brownian motion up to that clock. Reflection up to clock q therefore bounds the probability by erfc((z − b)/√(2q)). Charge probability one when z ≤ b. This counts first passage, including rare excursions beyond a single RMS deflection.

Average over birth position and direction and integrate that probability over remaining energy divided by birth energy. Charge each bin at its higher escape energy. The [results](t235_escape.json) include angular and energy refinement. At 3 T the final energy integration bracket spans 0.028 percentage points. The [independent numerical check](../tests/test_t235_escape.py) uses all 65,536 T-231 births, a separate rate expression, adaptive integration in energy and direct Gaussian tails. It also checks the zero-scattering limit. Both integrations use the same physical assumptions.

This calculation depends on the common Coulomb logarithm and pure fuel. T-236 tests both assumptions.

## T-236 · How much field does a diluted plasma need?

**PRELIMINARY.** Use **3.5 T as the first field to screen for stability** at 5% helium ash and effective charge 1.2. This is the lowest of the three sampled fields to clear the conservative alpha screen for that mixture. At 3 T the bound leaves actual deposition unresolved. A requirement above 100% rules out the assumed power balance even with perfect deposition.

| Field | Helium ions per 100 electrons | Effective charge | Required | Estimated floor | Reading |
|---|---:|---:|---:|---:|---|
| 3 T | 0 | 1.0 | 41.51% | 41.42% | Within 0.1 percentage point |
| 3 T | 5 | 1.2 | 63.14% | 40.61% | Unresolved |
| 3.5 T | 5 | 1.2 | 36.33% | 52.71% | Clears |
| 4 T | 5 | 1.2 | 18.93% | 64.60% | Clears |
| 3 T | 10 | 1.5 | 102.26% | 39.49% | Power shortfall even at full deposition |
| 3.5 T | 10 | 1.5 | 67.55% | 51.51% | Unresolved |
| 4 T | 10 | 1.5 | 45.02% | 63.40% | Clears |

The [full grid](t236_composition.json) clears zero, six and seven of the seven admissible mixtures at 3, 3.5 and 4 T respectively. The biggest effect is **fuel dilution**. At 3 T moving from pure fuel to the 5% example raises the requirement by 21.63 percentage points. The estimated floor shifts by 0.81 points. Measuring the floor more precisely would leave most of the underlying change untouched.

The [screen](../scripts/t236_composition.py) holds Hill pressure, 12 keV temperatures, 0.578 s, Q = 10 and the 20% reserve fixed. Helium and fully stripped carbon are uniformly mixed examples. For helium fraction h per electron and carbon fraction c, charge balance gives Z_eff = 1 + 2h + 30c. The two positive ash cases at Z_eff = 1 would require negative carbon. Equal D and T share the remaining fuel. Recompute electron density from total pressure, fusion from n_D n_T, and bremsstrahlung from n_e and Z_eff. Line radiation, other radiation, ash removal and sustainment remain open.

Use the [NRL impact parameter definition, p. 35](https://www.ece.ualberta.ca/~rfed/NRL_FORMULARY_04.pdf#page=35) with electron Debye screening and relative speed squared approximated as v² + 3kT/m for each background. Take the larger of the classical and quantum short-distance cutoffs. At peak density in the 3 T pure case the logarithms at birth are 17.43, 23.41 and 23.65 for electrons, D and T. Each grows by the same additive amount as density falls. D/A is a ratio of affine functions of that amount. Use its larger endpoint at each energy to bound the drift and variance integrals. These are sensitivity assumptions.

[Independent checks](../tests/test_t236_composition.py) solve the density equations, integrate over the ellipsoid, close the power budget and check scattering against the existing rates at three densities. [T-237](t237_hill_stability.md) blocks the static prolate design on tilt. Reopen T-233 only if a credible equilibrium depends on resolving actual deposition.
