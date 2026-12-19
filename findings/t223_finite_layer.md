# A burning edge and the first alpha orbit check

**PRELIMINARY · T-223 and T-224.** Keep 3 T first. At the assumed transport demand the 3 T core needs 47.37% of its alpha energy deposited there. The additional fusion in the layer is small. The straight-field estimate lets about one in six core alphas enter that layer. Following the energy as they slow, including returns to the core, matters more than refining the layer source integral. Closed ends and magnetic reversal could change the orbits substantially.

## T-223 · What can the layer supply?

The [T-221](t217_power_allowance.md) cool core ends at radius b = a − Δ. Keep its mean pressure, temperatures, density and length. Use the same assumed power per unit area at b as T-221. In the layer take x = (r − b)/Δ and n/n_b = exp(−kx). Set Tᵢ/7.8 keV and Tₑ/7.8 keV to the density ratio raised to ηᵢ and ηₑ respectively. Use (0,0), (0,0.5), (0.5,0) and (0.5,0.5). Solve for k so outer pressure is 10% of p(b). This chosen endpoint still needs connection to an exterior. The profiles are prescribed, with no transport solution or guaranteed suppression.

Integrate fusion, bremsstrahlung and stored thermal energy over cylindrical shells. Inside each surface allocate auxiliary heating at one tenth of fusion power, take a local fraction of birth alpha power and subtract radiation once. Reserve 20% of the remainder. Divide the rest by the area at that surface. The last column compares the same total power demand as at b, spread over the larger area at a. It shows the whole-cylinder requirement if heat could be redistributed. Power born outside b cannot meet a deficit inside b without inward transfer.

| Field | b / a in m | Layer fusion as % of core | Required alpha fraction inside b | Whole cylinder at same demand |
|---|---|---:|---:|---:|
| 2 T | 0.824 / 1 | 2.95–5.25% | 169.29% | 159.19–163.98% |
| 2.5 T | 0.659 / 0.8 | 2.96–5.26% | 127.79% | 119.75–123.66% |
| 3 T | 0.882 / 1 | 1.83–3.23% | 47.37% | 44.85–46.23% |

At 3 T and 70% local deposition the side allowance is 4.396 MW/m² at b and 3.933–3.995 MW/m² at a. The larger area lowers the flux density despite extra power. The assumed 3.485 MW/m² at b remains unverified. At 2.5 T even complete deposition misses this case's assumed demand. A different geometry or actual transport could change the decision.

All three predictions passed. The core reproduces T-217 area scaling. Layer quadrature at 32 and 64 points agrees within 10⁻¹⁰ relative. Independent adaptive integration in squared radius checked each profile and surface at both deposition fractions. [Calculation](../scripts/t223_layer.py) · [Data](t223_layer.json)

## T-224 · Which alphas can reach the side?

Isolate radial access in a straight section. Use B_z(r) = √(B_ext² − 2μ₀p(r)), everywhere positive, with no ends, field reversal, electric field, collisions or slowing. Treat a as absorbing. Weight births by r times fusion emissivity. The nonrelativistic 3.5 MeV alphas start isotropically. Reaching b only counts a crossing into the layer.

For birth radius r and target R, define ψ(R) − ψ(r) = ∫ᵣᴿ s B_z(s) ds. With momentum magnitude pα, charge q, pitch θ and vφ = v sin θ cos φ, canonical angular momentum conservation gives the access condition

**(q/pα)[ψ(R) − ψ(r)] ≤ sin θ (R + r cos φ).**

The upper accessible angular momentum qψ(s) + s p⊥ grows with s. The lower limit qψ(s) − s p⊥ is convex because B_z is positive and nondecreasing. Checking both endpoints therefore covers the intervening radii. This proof relies on the assumed field geometry.

| Field | Core births reaching b | Core births reaching a | Layer births reaching a | All births reaching a |
|---|---:|---:|---:|---:|
| 2.5 T | 30.10% | 3.76–3.79% | 38.61–43.49% | 4.76–5.74% |
| 3 T | 15.85% | 2.13–2.14% | 37.71–42.51% | 2.76–3.39% |

Both 3 T predictions passed. These percentages measure collisionless access. They give no guarantee of heating inside b. A particle can cross b many times. Actual loss and heating require the field topology, pitch evolution, path length and slowing-down distribution. The next useful test follows energy in a candidate closed field and compares the fraction deposited inside b with 47.37%. Continue to test the assumed side demand separately.

The RTX 4060 Ti used 128 then 256 radial bins per region, 256² then 512² directions and 16 then 32 magnetic flux quadrature points. Largest integrated change 0.0000175 in fraction. Analytic pitch integration with 4,096 azimuth points agreed within 0.0000041. Uniform-field circular orbits and adaptive flux integrals provide separate checks. [Calculation](../scripts/t224_orbits.py) · [Data](t224_orbits.json) · [Tests](../tests/test_t223_layer.py)
