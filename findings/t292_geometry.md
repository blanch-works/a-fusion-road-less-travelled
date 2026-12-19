# T-292 · Does the smoothed figure-eight geometry close, and how large are the uncompensated connector currents and the bounce-action variation?

**In plain words.** The smoothed figure-eight of the T-288 note closes to machine precision, keeps 5 m between the crossing legs and never bends tighter than 10 m. Its field map stays regular out to the 1 m wall. The desk numbers for the Dracon problem are confirmed:
- Each connector leaves an uncompensated partial gradient of 0.854, with opposite signs in the two connectors.
- The implied parallel-current difference is 0.40 MA/m² at half radius and 3.2 MA/m² at the formal edge.
- The round pressure profile fails the solvability test.

Smoothing barely touches the connector gradient (−0.5%). It raises the V′ quadratic-coefficient difference from 0.0265 to 0.0307 m⁻¹, because it removes more vertical than horizontal curvature.

The bounce-action map confirms the note's pocket clocks. The fastest bend-pocket orbits cross the plasma radius in 1.7–1.8 ms (D or T) and 29–31 µs (alphas). It also shows two classes the note only sketched:
- **Near-threshold leg orbits** that turn inside a connector drift radially at 135–220 m/s (a radius in 2.3–3.7 ms).
- **Passing orbits near the p ≈ 0.85 saddle** have estimated orbit widths comparable to the plasma radius.

**What this does not show.** It shows no particle loss, no transport coefficient and no confinement time. These are single-particle, collisionless, bounce-averaged quantities in a prescribed vacuum-like field. The orbit widths are a crude contour estimate. The orbit pilot T-293 tests them.

Script `scripts/t292_geometry.py` (CPU, 7 minutes through the launcher), tests `tests/test_t292_geometry.py` (10). Data `findings/t292_geometry.json` (SHA-256 `abad4e88…c734530f`); the per-line adaptive action rows are in `logs/t292/action_adaptive.json`.

## 1. Geometry (note §2.1, §6.4 item 1)

| Quantity | Smoothed | Sharp (note) |
|---|---:|---:|
| S half-angle q_s (rad) | 0.5052 | 0.505 |
| α (rad) | 0.1378 | 0.147 |
| S length, horizontal run (m) | 13.10, 12.69 | ≈13, 9.68 (excluding shoulders) |
| Horizontal arc length (m) | 37.17 | ≈37 |
| Axis length (m) | 358.76 | ≈358 |
| ∫ds/b (m), plasma radius a (m) at 200 m³ | 250.39, 0.5042 | ≈250, 0.505 |
| Curved volume fraction | 12.66% | 12.6% |

Two scalar roots set the S pattern for the 2.5 m drop and α for closure in y. The patterns are convolved with the 8 cos⁴ kernel (σ = 1.5 m), their supports just touch, and the ramps end where a support starts.

| §6.4 item 1 gate | Result | Limit |
|---|---:|---|
| Position closure | 2.6 × 10⁻¹⁴ m | < 10⁻⁶ m |
| Tangent and Bishop frame at every join, cyclic | 3.9 × 10⁻¹⁶ rad | < 10⁻⁸ rad |
| Bishop relations by finite difference | < 10⁻⁶ | — |
| Minimum nonlocal separation (> 20 m apart along the axis) | 5.001 m on a 0.25 m grid (the leg crossing) | > 4 m |
| Minimum curvature radius | 10.000 m | ≥ 10 m |
| g₃·b, h, D·b through \|U\| = 1.05 m, every s | ≥ 0.808, 0.899, 0.899 | positive |
| Volume by independent quadrature of g₃ over \|X\| ≤ a | 200.050 m³ (+0.025%) | within 0.2% |
| Hermite interpolation at 0.01 m against direct evaluation | ≤ 3.6 × 10⁻¹¹ (b), ≤ 5.6 × 10⁻⁸ (b‴) | periodic, joins exact |
| Divergence of B by Cartesian finite differences through the inverse map | 4.9 × 10⁻⁵ → 7.7 × 10⁻⁷ T/m for steps 0.04 → 0.005 m (h², to zero) | converging to zero |

B·∇Xᵢ = 0 holds by construction, since B = B_L r_s/g₃.

**Model currents.** The near-axis order of |∇×B|/μ₀ has log–log slope 2.00 on constant-curvature plateaus. On the ramps and kernel transitions it has slope 3.00. That is the claimed order: the map is locally vacuum through terms linear in the transverse displacement. The largest model current is 23 kA/m² at a/2 (S_L2) and 94 kA/m² at a (S_R2). That is 6% and 3% of the pressure-driven connector current in §2.

## 2. Connector integrals (note §5.2)

| Per connector, and the circuit | R | L | Circuit |
|---|---:|---:|---:|
| ∫κ/b^(3/2) ds (horizontal, vertical) | (−0.4271, 0) | (+0.4271, 0) | (0, 0) |
| Partial gradient of ∫g₃ ds | +0.8543 | −0.8543 | 0 |
| V′ coefficient of X₁², X₂² (analytic) (m⁻¹) | 0.2557, 0.2403 | the same | 0.5113, 0.4806 |
| Difference (m⁻¹) | 0.0154 | 0.0154 | **0.0307** |
| Ramp part of each coefficient, ¾∫b′²/b⁴ ds (m⁻¹) | 0.2161 | 0.2161 | 0.4322 |

C₁ and C₂ (∫κ₁², ∫κ₂² over the circuit) are 0.6738 and 0.3462 m⁻¹ smoothed, against 0.687 and 0.404 sharp. Coefficients by second differences at 0.02 m agree with the analytic ones to 3 × 10⁻⁶. The gradient equals 2Θ/R^(3/2) exactly, because the smoothed arc keeps its turning angle inside the 20 T section. The sharp value at the sharp α is 0.8587, so smoothing changes it by −0.52%.

For p = p_pk(1 − r⁴/a⁴) with p_pk = 2.35 MPa, the implied leg-to-leg parallel-current difference is:

| | r (m) | \|Δj∥\| (MA/m²) | Shared halves (MA/m²) | μ₀ r Δj/2 (T) | Solvability residual per circuit (MA/m²) |
|---|---:|---:|---:|---:|---:|
| a/2 | 0.252 | **0.398** | 0.199 | 0.063 (1.3% of B_L) | 0.0036 |
| a | 0.504 | **3.18** | 1.59 | 1.01 (20% of B_L) | 0.058 |

The residual p₁∂₂V′ − p₂∂₁V′ is non-zero, so a round pressure profile cannot be in scalar-pressure equilibrium on these closed lines.

## 3. Passing-orbit Hessian of ℒ (note §3a)

| p = 4λ | A₁ | A₂ | sign A₁A₂ |
|---|---:|---:|---|
| 0 | 0.1972 | 0.1767 | + (ellipse) |
| 0.5 | 0.1815 | 0.1670 | + |
| 0.8 | 0.0466 | 0.0923 | + |
| **0.85** | **−0.0622** | **+0.0347** | **− (saddle)** |
| 0.9 | −0.3331 | −0.1064 | + (both negative) |

Units are m⁻¹. Coefficients come from second differences of the line action at 0.02 and 0.04 m with Richardson extrapolation. The note's §3a formula, including A_ramp (0.123 at p = 0, falling to 0.078 at p = 0.9), reproduces every coefficient to 3 × 10⁻⁹ m⁻¹.

At p = 0.85 the e-folding rate 2ρ_L√(−A₁A₂) is 6.6 × 10⁻⁴ per circuit for 30 keV D, about 1,500 circuits. This confirms the saddle window the note forecast near p = 0.85.

## 4. Bounce-action map ℒ(λ, X)

The map covers radii 0.25, 0.5, 0.8 and 0.95 a at 16 angles. The common λ grid has 112 points: 57 of them across the band 0.243–0.257 that contains every connector |B| maximum, plus λ = (1 ± 10⁻²…10⁻⁵)/β at each |B| extremum of each line. That is 24–38 extrema per line.

- Turning points come from bisection.
- Integrals use s = s₋ + (s₊ − s₋) sin²u.
- Gradients of ℒ are central differences of 10⁻⁵ m along the local radial and angular directions. Each gradient is taken **within one well**, matched by the well that contains the base well's |B| minimum.

Per transit, the radial drift in X is ρ_L g_t with g_t = (1/r)∂ℒ/∂θ. The drift speed is v ρ_L |g_t|/Tb. At equal energy and charge, D and T have the same speed.

| Well class | Present at | Largest radial drift speed in X (D or T / α) | Plasma-radius crossing (D or T / α) |
|---|---|---:|---:|
| Straight-trapped, complete leg bounce | all 16 angles | ℒ independent of angle to 2 × 10⁻¹⁵; width < 10⁻¹⁰ m | none |
| Bend pockets, arcs | ≤ 12 of 16 angles (outer side) | 277–300 m/s / 1.6–1.75 × 10⁴ m/s | **1.68–1.82 ms / 29–31 µs** |
| Bend pockets, S pieces | ≤ 9 of 16 | 277–297 m/s / 1.6–1.73 × 10⁴ m/s | 1.70–1.82 ms / 29–31 µs |
| Leg well turning inside a connector, near threshold | all 16 | 135–136 m/s / 7.9–8.0 × 10³ m/s | 3.7 ms / 63–64 µs |
| Well spanning both legs and one connector | ≤ 3 of 16 | 198–221 m/s / 1.2–1.3 × 10⁴ m/s | 2.3–2.5 ms / 39–44 µs |
| Passing | all 16 | 95–103 m/s at λ ≈ 0.244–0.249 / 5.5–6.0 × 10³ m/s | 4.9–5.3 ms / 84–91 µs |

The pocket figures reproduce the note's 1.68 ms and 29 µs (§3c) without any parameter from it.

Passing ℒ varies around the surface by 0.21% at 0.25a, 0.41% at 0.5a, 0.47% at 0.8a and 0.68% at 0.95a. Spread divided by the mean radial gradient gives contour-width estimates at λ = 0.21 (p = 0.84, next to the saddle): 0.19, 0.39, 0.62 and 0.74 m. These are not bounded orbit widths. The estimate fails where the radial gradient passes through zero. They mark the near-saddle passing class as a candidate for collisionless edge crossing, which T-293 must look for.

A 16-angle Fourier derivative disagrees with the within-well finite difference by up to 0.07–0.75 in g_t for passing orbits at the outer radii. Sixteen angles under-resolve the angular structure near threshold, so the finite difference is the value used.

## 5. Forecast scored

| Prediction (before launch) | Result | Verdict |
|---|---|---|
| Quadratic-coefficient difference in V′ about 0.026 m⁻¹ before smoothing | 0.0265 (sharp geometry); 0.0307 smoothed | HIT (before smoothing); smoothing raises it 16% |
| Partial gradient about 0.855 per connector, opposite signs | ±0.8543 | HIT |
| Parallel-current difference about 0.40 MA/m² at a/2 | 0.398 | HIT |
| About 3.2 MA/m² at the formal edge | 3.18 | HIT |
| Round pressure profile fails the solvability test | residual 0.0036 / 0.058 MA/m² at a/2 / a | HIT |
| Fable: smoothing changes the connector gradient by less than 20% | −0.52% | HIT |

"About" is scored as within 10%.

## 6. What would change for another connector

The geometry code is specific to this axis: `geometry()`, the segment list and `connector_mask`. Everything downstream takes only the axis functions b(s), κ₁(s), κ₂(s) and their derivatives (`axis()`):
- the map and metric;
- the curl;
- the §5.2 integrals;
- the Hessian;
- the action map.

A compensated connector needs a new segment list, or any periodic table of those eight channels, with region names for the per-connector integrals. The checks then run unchanged.
