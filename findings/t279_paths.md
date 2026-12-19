# T-279 · GPU path cross-check of the separated throat and plug

**VERIFIED for the stated model · An independent GPU path Monte Carlo reproduces the T-277 lifetimes for the separated throat and plug: 98.22 ± 0.15 τ₀ for D and 83.89 ± 0.15 τ₀ for T.** These are 0.25% and 0.55% above the T-277 finite-volume values (97.98 and 83.43 τ₀). The two methods share only the collision operator and the loss set; the discretisations and the random draws are independent. A pure energy sphere at the same barrier gives 19.84 ± 0.07 τ₀ for D.

## What was computed

- The T-271 Warp kernel ([`scripts/t271_paths.py`](../scripts/t271_paths.py), imported unchanged) with its loss test generalised in [`scripts/t279_paths.py`](../scripts/t279_paths.py). With k = u_x² + u_y² and u² the full squared speed, a path is lost when u² ≥ R_T k and u² ≥ x + R_p k. A flag gives the pure energy sphere, u² ≥ x. Equality counts as lost. The test runs at birth and after every step.
- Units as in T-271: velocity in √(2T/m), time in τ₀, fixed Maxwellian D/T background.
- 32 batches of 65,536 paths per level and case, run to 32 τ₀. The paths start on new streams (2,790,000 + 1000·family + 2·batch + species) that share nothing with T-271 or T-274.
- Lifetime 16/ln[N(16)/N(32)]. Headline τ = a + b√Δt, a weighted fit over all levels with a jackknife over the 32 batches. These estimators are imported from `t274_ladder`.
- The path count is unchanged from T-274. Near 100 τ₀ the 16–32 τ₀ window loses about 15% of the paths, and the relative SE per level is 0.20% or less without adding paths.

## Design point: x = 113/30, R_T = 5, R_p = 0.3

| Steps per τ₀ | D τ (τ₀) | T τ (τ₀) |
|---:|---:|---:|
| 256 | 105.25 ± 0.21 | 89.98 ± 0.17 |
| 512 | 103.06 ± 0.20 | 88.35 ± 0.17 |
| 1024 | 101.61 ± 0.20 | 87.15 ± 0.16 |
| 2048 | 100.91 ± 0.20 | 86.08 ± 0.16 |
| 4096 | 99.86 ± 0.20 | 85.32 ± 0.16 |
| **a + b√Δt, five levels** | **98.22 ± 0.15** (χ²/dof 0.68) | **83.89 ± 0.15** (χ²/dof 0.76) |
| T-277 CPU, first order | 97.98 | 83.43 |
| GPU over CPU | **+0.25%** | **+0.55%** |
| T-277 CPU, Richardson check | 99.05 (GPU −0.84%) | 84.32 (GPU −0.50%) |
| Over Cohen (R = 5) | 0.251 | 0.232 |
| Over T-274 coincident GPU headline | 0.318 | 0.301 |

Both species converge from above, monotone in Δt, as in T-274. The diagnostic fits bracket the headline:

| Fit | D | T |
|---|---:|---:|
| √Δt without 256 | 98.32 | 83.71 |
| √Δt plus Δt | 98.37 | 83.33 |
| √Δt on the rate | 98.36 | 84.03 |
| Linear in Δt | 100.03 (χ²/dof 4.1) | 85.52 (χ²/dof 9.4) |
| Free power | 98.41, power 0.53 ± 0.13 | 82.25, power 0.33 ± 0.11 |

Every fit except the poor linear one lies within 1.4% of T-277.

## Spot points, D only, levels 1024 / 2048 / 4096

| Point | 1024 | 2048 | 4096 | a + b√Δt |
|---|---:|---:|---:|---:|
| x = 5.25, R_T = 5, R_p = 0.3 | 521.5 ± 2.1 | 523.2 ± 2.1 | 516.6 ± 2.1 | 513.8 ± 4.3 (χ²/dof 3.0) |
| x = 113/30, R_T = 5, R_p = 1 | 143.15 ± 0.32 | 141.81 ± 0.32 | 141.29 ± 0.32 | 139.30 ± 0.76 |
| Pure sphere, x = 113/30 | 20.22 ± 0.03 | 20.14 ± 0.03 | 20.02 ± 0.03 | 19.84 ± 0.07 |

At x = 5.25 the step-size trend (about 1%) is no larger than the sampling noise. Only 3% of the paths are lost in the 16–32 τ₀ window there, and the levels are not monotone, so that extrapolation is good to about 1%, not 0.2%. The [T-278 CPU map](../records/LAB_RECORD.md) had not landed when this was scored, so these numbers stand alone for now.

## Checks

- **Gate 1, regression.** With R_T = R_p = 5 on the T-271 streams, all 128 units at 256 and 512 steps per τ₀ (D and T, 32 batches each) reproduce T-274 bit for bit: per-batch survivor counts, exits, updates and the closed-Maxwellian control. In the coincident limit the kernel is the T-271 kernel. A test also matches `t271_paths.sample` path by path, including the final velocities.
- **Gate 2, removed fraction at t = 0.** Sampled 5.358×10⁻³ (D) and 5.383×10⁻³ (T), against 5.388×10⁻³ from the T-277 quadrature: 0.59σ and 0.08σ, with σ = √(p(1−p)/N). The spot points are also within 3σ of their quadratures (worst 1.72σ for the sphere, against Q(3/2, x) = 0.05671).
- Exit conservation holds in every batch. Closed-Maxwellian moments pass at every level of every case. The largest relative SE per level is 0.40% (x = 5.25), and late windows lie within 0.51% of the 16–32 τ₀ window.
- Tests in [`tests/test_t279_paths.py`](../tests/test_t279_paths.py) cover the mask algebra on hand-picked velocities (host FP64, the exact statement and the device), equality, the coincident limit, nesting (sphere ⊃ separated ⊃ coincident) and the sphere flag.

## What this does and does not establish

It establishes that the T-277 lifetimes are a property of the model and not of the finite-volume discretisation. Two methods with independent discretisation errors converge to within 0.6%, inside their combined extrapolation uncertainty (the CPU first-order and Richardson values bracket the GPU headline).

It inherits every model limit of T-277: a fixed Maxwellian background, a fixed potential, no population between the throat and the plug, and an instantaneous loss. It does not test the T-278 map beyond the three spot points.

## Cost and records

GPU 2.3 minutes in all, through the launcher at idle priority: gate 7.6 s, design D 27.8 s, design T 27.8 s, spot points 24.6 s, 24.9 s and 23.9 s (sums of unit times). Data: [`t279_paths.json`](t279_paths.json). Units are in `logs/t279/`. JSON and units are archived with SHA-256 readback.
