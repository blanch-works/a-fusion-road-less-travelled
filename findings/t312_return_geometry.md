# T-312 · Does a locally compensated return close its own current?

Deterministic CPU geometry, 82 s.
- Data: [`t312_return_geometry.json`](t312_return_geometry.json).
- Code: `scripts/t312_return_geometry.py`. It is importable for the follow-on tracer, which gets the axis table through `table()`.
- Tests: `tests/test_t312_return_geometry.py`, 8 passing.
- Specification: [`notes/t310_options.md`](../notes/t310_options.md) §2.1.

The field model is T-292's paraxial map, used unchanged with the new axis. No Biot–Savart solve was done.

## What it says

**The shape works as a geometry.** Each end has three consecutive π-turns at 12 T, about axes 120° apart. Each end then closes its own leading current, and the circuit closes in position and frame. Both cancellations are exact by symmetry and hold to rounding (about 1e-16). All gates pass, and none of the T-310 park cuts is met:
- the V′ contours are closed and nested;
- reshaping is 0.0013 a against the 0.1 a cut;
- internal δB/B is 0.072 against the 0.10 cut.

**What it costs:**
- **The current inside each turn is unchanged.** The current is cancelled between the turns, not inside them. The worst prefix of ∫κ ds/b^1.5 is π/8 = 0.393 in every turn, which gives:
  - j∥ 0.42 MA/m² leg-referred;
  - 1.66 MA/m² locally at the 3 GW density;
  - a local field scale of 0.86 T, or 7.2% of 12 T.
- **Interchange.** V′ still grows outwards (C = 0.313 /m). The flux-tube entropy test fails by a factor of 150 at half radius. A magnetic well of at least −0.31 /m is needed to change the sign. The drive scale is γ ≈ 3.5e4 /s.
- **Synchrotron stress.** Under the T-300 thick-cylinder rule at 24 keV, the 244 m of 12 T arcs radiate 120 MW at full n₀ (102 MW with the profile at n_pk). The 25 T control radiates 432 MW.

## Gates (T-310 "Outputs and cuts")

| Gate | Value | Limit | |
|---|---|---|---|
| T-292 regression: ∫κ ds/b^1.5 per connector | ∓0.42714 | ±0.4271 within 0.001 | PASS |
| T-292 regression: circuit c11 − c22 | 0.030711 /m | 0.0307 within 0.001 | PASS |
| Closure, position (every join, cyclic) | 5.0e-14 m | < 1e-6 m | PASS |
| Closure, frame (every join; return map) | 4.0e-16 / 3.6e-16 rad | < 1e-8 rad | PASS |
| ∫κ ds/b^1.5, each bend | 1.4e-16, 6.2e-17 | < 1e-7 | PASS |
| abs(C11 − C22), abs(C12), circuit | 0, 1.6e-17 /m | < 1e-6 /m | PASS |
| min h, b·D, b·g3 over the plasma, abs(X) ≤ a | 0.933, 0.933, 0.871 | > 0.5 | PASS |
| min h, b·D, b·g3 out to the wall | 0.894, 0.894, 0.800 | > 0.5 | PASS |
| Swept tubes (wall a/√b + 0.5 m, + 1 m per side) | no overlap; see below | no overlap | PASS |
| Bishop relations (central differences) | 3.8e-10 | < 1e-6 | PASS |
| ∫k ds per arc − π | −8.9e-16 | | PASS |

**Swept tubes.**
- The envelope radius is 2.32 m in the turns and 3.14 m in the legs. The curvature radius is never below 12 m, so the tube is locally embedded.
- Off-diagonal local minima of the axis self-distance (where two tube sections face each other), refined to 0.05 m: the nearest such pair is the two legs, 63.54 m apart (57.2 m clearance).
- Points more than 24 m apart along the axis: the smallest clearance is 15.7 m.
- The closest non-neighbouring segments are arc 1 and the ramp entering the same turn: 24.0 m between centres, about 19 m clearance.

## Numbers

| Quantity | Value | T-310 hand value |
|---|---|---|
| D (smoothed), leg-to-leg offset | (20.798, −60.038, 0) m; legs 63.54 m apart | (√3, −5, 0) × 12 m; 63.5 m |
| Arc chord, longitudinal advance per arc | 24.015 m, 0 (−6e-17) | 24 m, 0 |
| Circuit length; one turn group | 608.19 m; 122.10 m (three arcs of 40.70 m) | ~608 m |
| ∫ds/b (legs + ramps + turns) | 398.45 m = 300 + 37.40 + 61.05 | 300 + 61 + 30–40 |
| C, isotropic (bends / ramps) | 0.313 /m (0.097 / 0.216) | ≈ 0.3; bends ≈ 0.10 |
| Ramp shape (16 m, same smoothed step F): ramp part of C, 0.75∫b′²/b⁴ ds over four ramps, and total C | log-B (baseline) 0.216 and 0.313 /m; linear in 1/b 0.205 and 0.302 /m (−5%); 1/b exactly linear with kinked ends (the variational minimum) 0.105 | Neon: about 0.105–0.125 for linear 1/b, unchecked |
| Volume (exact g3 / leading πa²∫ds/b) | 3,386.8 / 3,383.2 m³ | |
| n_pk for 3 GW (∫n² dV = n₀² πa² 300 m) | **5.94e19 m⁻³**; p_pk = 0.653 MPa | 5.96e19 |
| Worst current prefix (over azimuth and s) | 0.3927 = π/8, at each arc boundary | π/8 |
| j∥ leg-referred / local, at the edge, 0.55 MPa | 0.350 / 1.40 MA/m² | 0.35 / 1.40 |
| Same at n_pk | **0.416 / 1.66 MA/m²** | |
| Local field scale μ₀(a/√b) j_loc/2 and δB/B, 0.55 MPa | 0.72 T, 0.060 | 0.72 T, 6% |
| Same at n_pk | 0.86 T, **0.072** | 0.07 (0.05–0.10) |
| Residual j∥ back in the leg | 1.5e-14 MA/m² | 0 |
| Synchrotron, 12 T, 24 keV, full n₀: arcs / ramps / legs | **119.6** / 14.5 / 13.0 MW | 120 (arcs) |
| Same with the profile at n_pk | 102.4 / 12.4 / 11.1 MW | |
| 25 T control, full n₀: arcs / ramps / legs | 432.2 / 44.1 / 13.0 MW | 432 (arcs) |
| Thick over thin emission in the turns (12 T, 25 T) | 0.021, 0.036 (no thin cap) | |

How these were measured:
- **Leg synchrotron.** The 13 MW in the legs is the 300 m central cell's own synchrotron (23.29 MW × the 24 keV factor). It is not new.
- **Profile factor.** ∫√(n/n_pk) dA/(πa²) × √(n_pk/n₀) = 0.856.
- **Current.** The leg-referred j∥ is T-292's 2 × prefix × p′(a)/B_L. The local value scales by b and the radius by 1/√b.
- **δB/B is a local scale, not a Biot–Savart field.**
- **Ramp shape.** This is an option in the module (`axis(s, ramp="inv_b")`); every gate and table above uses the log-B baseline. The smoothed step costs ∫F′² du = 35/18 times a uniform slope. Swapping log B for 1/b therefore buys only 5% of C. Most of the remaining factor of two needs a near-uniform 1/b slope, which means sharper ramp ends.

### V′ and the reshaping

V′ = ∮g3 ds was taken at 32 and 64 azimuths; the two agree to 6e-11 relative. Harmonics m = 1, 2 and 6 are below 1e-14 m, so only m = 3 survives.

| r/a | V′ − V′(0) (m) | m = 3 amplitude (m) | max abs(∂V′/∂θ) (m) | ∂V′/∂r (m/m) | shift to put p on V′ contours |
|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.0529 | 3.5e-5 | 1.0e-4 | 0.257 | 0.14 mm (8e-5 a) |
| 0.5 | 0.2118 | 2.8e-4 | 8.4e-4 | 0.516 | 0.54 mm (3e-4 a) |
| 0.8 | 0.5431 | 1.14e-3 | 3.4e-3 | 0.828 | 1.4 mm (8e-4 a) |
| 0.95 | 0.7668 | 1.91e-3 | 5.7e-3 | 0.986 | 1.9 mm (1.2e-3 a) |
| 1 | 0.8500 | 2.23e-3 | 6.7e-3 | 1.039 | **2.1 mm (1.3e-3 a)** |

- **Contours.** V′ rises with radius on every one of 32 rays at 25 radii, so the contours are closed and nested.
- **Quadratic coefficients.** The numerical coefficients at the axis are 0.31304 /m, against C = 0.31304 analytically.
- **Reading.** The m = 3 term is about (r/a)³ × 2.2 mm of V′ against a 0.85 m mean rise. The round profile needs a 2 mm shift at the edge.

### Stability debt (at a/2 = 0.822 m, p_pk 0.653 MPa)

- **Entropy test fails.** (5/3) d ln V′/dr = 0.00215 /m (d ln V′/dr = 0.00129 analytic, 0.00129 numerical) against abs(d ln p/dr) = 0.324 /m.
- **Fix with a well.** An isotropic quadratic well of at least −0.313 /m changes the sign of dV′/dr.
- **Fix without a well.** Passing the test with V′ still rising outwards would need C ≈ +47 /m.
- **Drive scale.** γ = √(abs(p′) d ln V′/dr / ρ_m) = 3.5e4 /s, with ρ_m = 2.09e-7 kg/m³. This is a scale, not a mode.
- **Shear available.** The r⁴ potential at 20 kV/m gives r Ω′ = 4,055 /s.

## Rotation response for the follow-on (T-310 §6.1, CPU seed)

R = ∫(κ₁ + iκ₂)(1 − λb/2)/[√b √(1 − λb)] e^(−iΩt) ds along a thin passing line, with dt = ds/[v√(1 − λb)], 30 keV thermal speeds and Ω = −E_a/(aB_L). E_a > 0 is an outward field at r = a with rigid rotation. R is in units of the leg Larmor radius (1.18 cm for D, 1.44 cm for T at 3 T), up to a constant phase. The JSON tabulates both directions, p = 4λ = 0 to 0.99, D and T, connector 1, connector 2 and one circuit, on a 2 kV/m grid over ±120 kV/m.

- **R = 0 at Ω = 0** to rounding for each connector and for the circuit, at every pitch.
- **Mirror symmetries.**
  - The two connectors turn their curvature in opposite senses, so one is co-rotating and the other counter-rotating.
  - Connector 1 forward equals connector 2 backward. abs(R(−E)) for one connector running forward equals abs(R(+E)) running backward.
  - The one-circuit sum is the same in both directions.
- **Circuit-frequency fields** (2π/T_circuit × aB_L): 86 (D) and 71 (T) kV/m at p = 0, down to 18 and 14 kV/m at p = 0.99.
- **Peaks of abs(R) for one circuit (both connectors), 0 to 120 kV/m:**

| p | D: E at peak (kV/m), abs(R) | T: E at peak, abs(R) | D abs(R) at 20 / 60 kV/m |
|---:|---|---|---|
| 0 | 110, 2.5 | 90, 2.5 | 0.19 / 1.39 |
| 0.5 | 90, 3.0 | 73, 3.0 | 0.34 / 2.24 |
| 0.75 | 72, 4.0 | 120 (edge), 5.2 | 0.69 / 3.70 |
| 0.9 | 119, 7.9 | 97, 7.9 | 1.93 / 6.03 |
| 0.96 | 120 (edge), 11.5 | 99, 11.6 | 5.62 / 6.77 |
| 0.99 | 21, 21.6 | 17, 21.6 | 21.5 / 14.2 |

- **Single connectors at low pitch.** These peak beyond 120 kV/m, so the scan edge holds the maximum. The per-arc phase step 2π/3 is reached near 430 kV/m for deep-passing D.
- **Near-turning lines (p ≥ 0.9).** Responses of 8 to 22 Larmor radii per circuit fall inside 0 to 120 kV/m, and at p = 0.99 the peak sits at the circuit frequency.
- **Multi-circuit coherence is not included** (single pass). The full peak table is in the JSON.

## Forecasts scored

- **Chair: closure and both cancellation identities hold to tolerance.** HIT: all at about 1e-16.
- **Chair: internal δB/B 0.07 (0.05–0.10).** HIT: 0.072 at n_pk (0.060 at 0.55 MPa).
- **Chair: profile reshaping 0.01–0.05 a.** MISS, low: 0.0013 a at the edge, 8 times below the range.
- **Chair's breaking conditions** (m = 3 term not small, or tubes overlapping): neither occurred.
- **Astra desk §7, δB/B 0.07 (0.05–0.10):** HIT.

## Readings and what is unchecked

- **Pressure ruler.** 0.55 MPa is read as the peak pressure at n_pk = n₀ = 5e19. The 3 GW renormalisation scales it by n_pk/n₀ at fixed temperatures.
- **Flux coordinates are leg-referred**, so abs(X) = r in the legs.
- **The m = 3 term of V′ comes from T-292's paraxial map.** V′ is exact for the model field B = B_L∇X₁ × ∇X₂ that the map defines. But the map is complete only to second order in κU, so its cubic content, which is all of m = 3, is model-dependent. A full third-order (or numerical vacuum) field could change the 2 mm reshaping by order one. It is unlikely to move it towards 0.1 a, given the (a/√b)/R ≈ 0.07 ordering.
- **Model current not removed.** The model field is not curl-free. T-292's model current was not evaluated for this axis.
- **Internal δB/B is a local estimate**, μ₀ r j/2 at the local radius. The Biot–Savart field of the bend currents is UNCHECKED.
- **Synchrotron uses T-300's thick-cylinder rule** with a flat 24 keV temperature. Wall reflectivity is folded into the 3.17 MW/m reference. The fill of the turns (a filled Maxwellian is isotropic at the top) is assumed, not checked.
- **Stability numbers are scales.** No mode, well winding or shear profile is computed.
- **Construction.** The memo's construction worked as written: three rotations in the incoming Bishop frame, the reflection rule for the second turn, and the final frame equal to I. I imported T-292's kernel, pattern, panel quadrature, ramp (rescaled to 16 m) and map functions instead of copying them.
