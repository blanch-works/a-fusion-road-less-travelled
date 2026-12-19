# T-335 · Can an external field hold a long elliptical FRC (elongation 20–27) at 3 GW? (PARKED, D59)

**In plain words.** The screens pass at E = 23, 25 and 27 and the exact exterior field passes its gates. The 16–128-loop fits miss 1%. At 512 loops the non-tip selection gives 1.15% at best, but four saved smoothing trials pass retrospectively (best 0.86%). Hardware feasibility is unpriced (D59).

At fixed peak pressure, composition and 3 GW, stretching the ellipse shrinks its radius. Two things follow:
- The tilt measure S\*/E falls fast with elongation.
- The share of alpha heat that is surely deposited falls more slowly.

Both screens pass together at E = 23, 25 and 27. At E = 20 the tilt measure is still too large (S\*/E = 4.69 against 4). At E = 27 the alpha floor clears its requirement by less than one point (37.2% against 36.3%).

Every hand value the note gave at E = 23 reproduces: radius, length, field, S\*, S\*/E, B·a, alpha floor, current and dissipation.

The price of the overlap is a long, thin plasma: 39–44 m long, 0.81–0.86 m in radius, carrying 147–164 MA. Its tips have a radius of curvature of only 30–37 mm. Those tips are what the coil fit must still resolve.

The exact outside field for E = 23, 25 and 27 is built and passes every gate (Hill sphere limit, div, curl, continuity of ψ and of the tangential field, all below 1e-8). The field the coils must make is not a plain solenoid field: its order-3 part reverses it on axis beyond the tips (about +3.5 T beside the midplane, about −1.45 T on axis at 1.2 c).

**What this does not show.** It does not show that no coil set can hold that shape; it covers two coil surfaces at one clearance. The coil fits use thin loops, one clearance (0.2 a) and two coil surfaces, with an estimated winding field. The screens themselves carry the old limits:
- static Hill equilibrium;
- the T-235 first-passage envelope, which charges every accessible birth;
- the Spitzer dissipation at the initial edge current.

## 1. Regression (stage 1)

The T-235, T-236 and T-237 screens are generalised from a = 1 m to any a, c and B. The escape envelope is solved at B·a: the Hill drift is in units of a, and the gyroradius enters as ρ/a. The collision bath uses the true peak density.

At a = 1 m, c = 5 m, 5 He per 100 electrons and Z_eff 1.2, the archived values are reproduced exactly (relative difference 0):

| B | Floor | Requirement | S\*/E (mix) | Peak nₑ |
|---|---:|---:|---:|---:|
| 3 T | 0.406115 | 0.631395 | 17.913 | 9.730 × 10²⁰ m⁻³ |
| 3.5 T | 0.527094 | 0.363311 | 20.899 | 1.3244 × 10²¹ m⁻³ |

## 2. Elongation scan (stage 2)

Rule: a = 1.425 (5/E)^(1/3) m and B = 3.5 √[4.04/(4 + E⁻²)] T. This keeps the peak pressure and volume fixed (60.7 m³, 3 GW). The requirement stays 0.3633 at every E, because it is volume-independent at fixed pressure.

| E | a (m) | Length (m) | B (T) | B·a (T m) | S\* | S\*/E | K = a/ρ_α | Floor | Floor ≥ 0.3633 | S\*/E ≤ 4 | I_φ (MA) | Ohmic (MW) | Tip a/E (mm) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:-:|:-:|---:|---:|---:|
| 5 | 1.425 | 14.25 | 3.500 | 4.988 | 148.9 | 29.78 | 18.51 | 0.796 | yes | no | 53.4 | 2.42 | 285 |
| 10 | 1.131 | 22.62 | 3.513 | 3.973 | 118.2 | 11.82 | 14.75 | 0.640 | yes | no | 84.5 | 3.81 | 113 |
| 15 | 0.988 | 29.64 | 3.516 | 3.473 | 103.2 | 6.88 | 12.89 | 0.521 | yes | no | 110.7 | 4.98 | 66 |
| 20 | 0.898 | 35.91 | 3.516 | 3.157 | 93.8 | 4.69 | 11.72 | 0.444 | yes | no | 134.1 | 6.03 | 45 |
| 23 | 0.857 | 39.41 | 3.517 | 3.013 | 89.5 | 3.89 | 11.18 | 0.409 | yes | **yes** | 147.1 | 6.62 | 37 |
| 25 | 0.833 | 41.67 | 3.517 | 2.931 | 87.1 | 3.48 | 10.88 | 0.390 | yes | **yes** | 155.5 | 7.00 | 33 |
| 27 | 0.812 | 43.86 | 3.517 | 2.857 | 84.9 | 3.14 | 10.60 | 0.372 | yes | **yes** | 163.7 | 7.37 | 30 |

**Note's hand values at E = 23**, all reproduced:

| Quantity | Note | Computed |
|---|---|---|
| a | ≈ 0.857 m | 0.8568 m |
| Length | ≈ 39.4 m | 39.41 m |
| B | ≈ 3.52 T | 3.517 T |
| S\* | ≈ 90 | 89.5 |
| S\*/E | ≈ 3.9 | 3.893 |
| B·a | ≈ 3.01 T m | 3.013 T m |
| Floor | near 41% | 40.9% |
| Current | ≈ 147 MA | 147.1 MA |
| Dissipation | 6.6 MW | 6.62 MW |

## 3. Exact exterior vacuum field (stage 3)

Outside the separatrix the field is a vacuum potential with Legendre orders 1 and 3 only, in prolate spheroidal coordinates (focal half-length f = √(c² − a²), surface ξ₀ = c/f). Each order has a growing part A_l P_l(ξ), which the coils must make, and a decaying part B_l Q_l(ξ). The two are fixed by two conditions on the surface:
- the potential equals the Hill separatrix value, V = −B₀c[η − (1 − E⁻²)η³/3], which carries the interior tangential field;
- the normal field is zero.

Q_l is taken from its closed form for ξ ≤ 2 and from its hypergeometric series in 1/ξ² above that, so the E → 1 limit has no cancellation. The flux function is ψ = −f(ξ² − 1)(1 − η²)R′(ξ)P_l′(η)/[l(l + 1)], which is zero on the surface because R′(ξ₀) = 0.

**Gates** (all to 1e-8, relative to B₀ or B₀a²; derivatives by fourth-order differences at step 1e-4 a, on ten gap points per row from ξ₀ + (ξ₀ − 1) to ξ₀ + 0.3(ξ₀ + 1) and η up to 0.99; continuity on 41 surface points with |η| ≤ 0.995):

| Gate | E → 1 (sphere) | E = 23 | E = 25 | E = 27 |
|---|---:|---:|---:|---:|
| Hill exterior, V = −(2/3)B₀(R + a³/2R²)cos θ, at E = 1 + 1e-9 | 4.1e-9 | | | |
| div B (× a/B₀) | | 1.8e-11 | 8.7e-12 | 2.0e-11 |
| curl B (× a/B₀) | | 2.0e-11 | 8.8e-12 | 3.3e-11 |
| B from ψ against B | | 5.1e-10 | 3.5e-10 | 7.9e-10 |
| Tangential B jump against T-231 interior | | 7.6e-16 | 6.3e-16 | 6.3e-16 |
| Exterior normal B on surface | | 9.2e-15 | 9.4e-15 | 1.0e-14 |
| ψ jump against T-231 interior (× 1/B₀a²) | | 1.2e-13 | 6.8e-14 | 1.3e-13 |

All pass. The sphere-limit residual is the size expected from the E − 1 = 1e-9 offset itself.

**The field the coils must make** (growing part only):

| E | ξ₀ | f (m) | A₁ (T m) | A₃ (T m) | Bz at r = 1.2 a, z = 0 (T) | Bz on axis at z = 1.2 c (T) |
|---:|---:|---:|---:|---:|---:|---:|
| 23 | 1.000947 | 19.688 | −55.12 | 8.961 | +3.487 | −1.442 |
| 25 | 1.000801 | 20.817 | −58.32 | 9.511 | +3.491 | −1.456 |
| 27 | 1.000687 | 21.915 | −61.43 | 10.044 | +3.494 | −1.466 |

The decaying coefficients are B₁ = −B₃ = −0.105, −0.094 and −0.085 T m. The order-3 part grows as ξ³ and reverses the source field on axis beyond the tips: about +3.5 T beside the midplane, about −1.45 T on axis at 1.2 c. A coil set has to make that reversal near the tips.

## 4. Coil fits (stage 4)

Circular loops with elliptic-integral Green functions are fitted to the coil (growing) part of the exterior field on the separatrix, both components, by regularised least squares. The setup:
- **Cases.** Fixed cylinder at radius 1.2 a, loops evenly spaced over |z| ≤ 1.25 c. Shaped: loops on the separatrix offset 0.2 a along the outward normal, evenly spaced in the angle θ (η = cos θ), so they crowd toward the tips.
- **Points.** From 801 surface points fit only those with |η| ≤ 0.95. Check on a separate dense grid of 2001 points.
- **Held-out tips.** The tips (|η| > 0.95, the last 1 m of each end) are excluded from the fit and from the choice of the regularisation λ. λ is picked from a ladder (0 and 1e-12 to 1e-2 of the largest singular value squared) as the one with the smallest residual on the dense non-tip grid, among those with winding field ≤ 10 T.
- **Winding field.** Estimated at each loop as the field of all other loops plus the plasma (decaying part), plus the local sheet field μ₀I/(2 × spacing).
- **Axial force.** F_z = −2πR I B_ρ on each loop.
- **Pass.** Largest residual below 1% of B₀ on the dense grid, tips included, with winding field ≤ 10 T.

The loop kernel is checked against the on-axis formula to 1e-9 and has zero divergence and curl by finite differences (test).

Largest residual |ΔB|/B₀ (non-tip / held-out tips) at the chosen λ:

| Loops | Cylinder E = 23 | Cylinder E = 25 | Cylinder E = 27 | Shaped E = 23 | Shaped E = 25 | Shaped E = 27 |
|---:|---|---|---|---|---|---|
| 16 | 0.85 / 0.82 | 0.87 / 0.86 | 0.88 / 0.85 | 0.89 / 0.20 | 0.91 / 0.20 | 0.92 / 0.22 |
| 32 | 0.60 / 0.04 | 0.64 / 0.03 | 0.67 / 0.02 | 0.70 / 0.08 | 0.73 / 0.10 | 0.75 / 0.12 |
| 64 | 0.30 / 0.20 | 0.33 / 0.26 | 0.37 / 0.31 | 0.39 / 0.77 | 0.43 / 0.98 | 0.46 / 1.18 |
| 128 | 0.071 / 0.35 | 0.089 / 0.58 | 0.108 / 0.90 | 0.125 / 0.041 | 0.150 / 0.053 | 0.175 / 0.069 |
| 256 (beyond spec) | 0.0042 / 0.062 | 0.0066 / 0.149 | 0.0097 / 0.337 | 0.013 / 1.44 | 0.019 / 0.041 | 0.025 / 0.066 |
| 512 (beyond spec) | 0.00003 / 0.0148 | 0.00004 / 0.0167 | 0.0001 / 0.085 | 0.0002 / 0.95 | 0.0003 / 0.053 | 0.0006 / 0.0115 |

At 128 loops the largest loop current is 1.1–3.6 MA (cylinder) and 1.3–1.5 MA (shaped). The winding field is 2.9–8.2 T, so it is not binding. The upper-half axial force is 0.9–1.9 MN; the net force is zero to 1e-7 N. At 512 loops the currents are 0.27–0.38 MA, the winding field 3.3–4.5 T and the half-set force −0.4 to −0.7 MN (pulled toward the midplane).

**PARKED (D59).** No fit selected by the non-tip objective passes. Four trials outside the specified loop count meet both coded cuts when scored retrospectively.
- **16–128 loops (the spec):** the residual is set by the body, not the tips. With 0.2 a standoff, discrete loops spaced more than about 0.3 a apart leave a ripple of 7–90% of B₀ beside the midplane.
- **256–512 loops:** under the non-tip choice of λ the body fits (residual 3e-5 to 0.025), and then the held-out tips set the result: 1.15% at best (shaped, E = 27, 512 loops), 1.5% for the cylinder at E = 23, and 4–144% in other rows. The tip residual swings widely with λ: extrapolating the field into a tip of 30–37 mm radius from fits that do not see it is ill-conditioned.
- **Racetrack question:** the tips never trained the currents. Choosing λ after inspecting tip errors gives four passing trials in three 512-loop rows, including the E = 23 cylinder at λ = 10⁻¹² (0.8592%, estimated winding field 3.377 T). This selection uses the held-out results ([review 4](../publication_draft/audit/code_review_4_pulse_frc_heat_spin.md), item 2).

## 5. Not yet run

- Clearances other than 0.2 a, coil surfaces other than these two, finite-size conductors and a computed stress model (here, loop forces only).

## Data

- Script `scripts/t335_long_ellipse.py` (modes `screen`, `exterior`, `coils`; SHA-256 `653cdc30…ef35fc37`). Tests: `tests/test_t335_long_ellipse.py` (9).
- Output `findings/t335_long_ellipse.json` (SHA-256 `de6ba491…11dbd3f2`).
- CPU: about 10 s for the screens, including the regression; about 2 s for the exterior field and its gates; about 12 s for the 36 coil fits.
