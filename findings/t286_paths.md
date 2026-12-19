# T-286 · GPU path cross-check of the direct fuel-ion lifetimes at the raised barriers

**VERIFIED for the stated model · An independent GPU path Monte Carlo reproduces the finite-volume direct lifetimes to within 0.72% for both species at x = 5.25 (R_p = 0.3) and 6 (R_p = 0.3 and 0.83).** Every difference at those barriers is under 1.8σ of the GPU error. At x = 7, compared with CPU values in T-283 after scoring, the GPU gives 3407 ± 16 τ₀ (D) and 2612 ± 12 τ₀ (T) at R_p = 0.3, and 5086 ± 24 τ₀ (D) and 3911 ± 21 τ₀ (T) at R_p = 0.83.

For the budget this means the CPU lifetimes at 157.5 kV and 180 kV can be used as they stand. At 180 kV, R_p = 0.3, the GPU value is 0.5% above the CPU value for D and 0.6% below it for T. That is about 0.5 MW on the roughly 95 MW direct-loss line. The CPU three-mesh first-order values are the right ones to use. The finest single mesh (448 × 640) is 2–3% long at x = 6, and the two-mesh value is 1–2% long.

## What was computed

- The T-279 kernel, sampler, tally, closed control and regression gate ([`scripts/t279_paths.py`](../scripts/t279_paths.py)) were imported unchanged into [`scripts/t286_paths.py`](../scripts/t286_paths.py). The T-274 estimators were imported as well. A path is lost when u² ≥ R_T k and u² ≥ x + R_p k (equality lost), with R_T = 5. The test runs at birth and after every step.
- The run covers five levels from 256 to 4096 steps per τ₀ and runs to 32 τ₀. The lifetime is 16/ln[N(16)/N(32)]. The headline is τ = a + b√Δt, a weighted fit with a jackknife over the batches of each case.
- Batches hold 65,536 paths. The number of batches per case was sized so that 40,000 to 77,000 paths are lost in the 16–32 τ₀ window at each level, which gives a relative SE per level of 0.36–0.50%. That is 32/32 batches (x = 5.25), 48/40 (x = 6) and 160/120 (x = 7) at R_p = 0.3, and 72/56 (x = 6) and 224/176 (x = 7) at R_p = 0.83 (D/T). In all, 960 batches (62.9 million paths) per level. No relaxation to 1% was needed.
- New streams are 2,860,000 + 1000 family + 2 batch + species (seed = stream), with families 0–4 in the case order above. Closed controls use 2,860,000 + 1000 (10 + family) + species. None of these collide with T-271/T-274 (below 300), T-276 (2,760,000–2,763,999) or T-279 (2,790,000–2,803,001).

## Results (τ in τ₀; ± is the SE)

| Case | 256 | 512 | 1024 | 2048 | 4096 | a + b√Δt | χ²/dof | CPU | GPU − CPU |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| x 5.25, R_p 0.3, D | 535.6 ± 2.2 | 528.0 ± 2.2 | 522.7 ± 2.1 | 516.3 ± 2.1 | 515.8 ± 2.1 | **508.1 ± 2.0** | 0.31 | 506.7 (3 meshes) | +0.27% (0.7σ) |
| x 5.25, R_p 0.3, T | 431.3 ± 1.6 | 427.9 ± 1.6 | 418.9 ± 1.5 | 416.6 ± 1.5 | 412.0 ± 1.5 | **406.5 ± 1.6** | 1.70 | 403.6 (3 meshes) | +0.72% (1.8σ) |
| x 6, R_p 0.3, D | 1211.1 ± 6.0 | 1187.8 ± 5.8 | 1168.1 ± 5.7 | 1175.2 ± 5.7 | 1167.0 ± 5.7 | **1149.7 ± 6.5** | 1.67 | 1144.1 (3 meshes) | +0.49% (0.9σ) |
| x 6, R_p 0.3, T | 963.9 ± 4.7 | 939.9 ± 4.5 | 925.2 ± 4.4 | 910.2 ± 4.3 | 909.2 ± 4.3 | **887.0 ± 4.0** | 0.46 | 892.3 (3 meshes) | −0.59% (1.3σ) |
| x 6, R_p 0.83, D | 1736.9 ± 8.4 | 1707.2 ± 8.2 | 1696.3 ± 8.1 | 1687.9 ± 8.0 | 1662.9 ± 7.9 | **1648.4 ± 7.7** | 0.80 | 1654.0 (2 meshes) | −0.34% (0.7σ) |
| x 6, R_p 0.83, T | 1384.2 ± 6.8 | 1350.3 ± 6.5 | 1338.6 ± 6.5 | 1327.1 ± 6.4 | 1320.2 ± 6.3 | **1297.4 ± 7.2** | 0.41 | 1298.0 (2 meshes) | −0.04% (0.1σ) |
| x 7, R_p 0.3, D | 3513.9 ± 16.1 | 3503.3 ± 16.1 | 3444.4 ± 15.7 | 3459.8 ± 15.8 | 3430.5 ± 15.6 | **3407.0 ± 16.2** | 1.15 | 3377.0 (T-283) | +0.9% |
| x 7, R_p 0.3, T | 2727.8 ± 12.8 | 2710.0 ± 12.6 | 2673.3 ± 12.4 | 2651.5 ± 12.2 | 2641.1 ± 12.2 | **2611.6 ± 12.1** | 0.40 | 2584.5 (T-283) | +1.0% |
| x 7, R_p 0.83, D | 5222.6 ± 24.7 | 5219.5 ± 24.7 | 5192.7 ± 24.5 | 5116.6 ± 23.9 | 5119.4 ± 24.0 | **5085.6 ± 24.1** | 1.33 | 5131.1 (T-283) | −0.9% |
| x 7, R_p 0.83, T | 4124.4 ± 19.6 | 4042.6 ± 19.0 | 4006.3 ± 18.7 | 4006.2 ± 18.7 | 3954.0 ± 18.4 | **3911.4 ± 21.4** | 0.83 | 3960.1 (T-283) | −1.2% |

Against single CPU meshes at x = 6, R_p = 0.3, the GPU is 2.1% (D) and 3.3% (T) below the 448 × 640 finest mesh (1174.5 / 916.9). It is 1.2% and 2.2% below the T-278 two-mesh value (1163.7 / 906.9). The CPU three-mesh first-order extrapolation is therefore the value the independent method supports.

The step-size trend from 256 to 4096 is 2–5% and lies on √Δt within the noise (χ²/dof 0.31–1.70). Three cases are not strictly monotone (x = 6 R_p 0.3 D, both x = 7 D). In each the reversal is within 1.3σ of the neighbouring level. The diagnostic fits bracket the headline:

| Case | √Δt without 256 | √Δt plus Δt | linear in Δt | √Δt on the rate |
|---|---:|---:|---:|---:|
| x 5.25, 0.3, D / T | 507.7 / 403.9 | 507.5 / 400.8 | 515.3 / 413.6 | 508.5 / 407.1 |
| x 6, 0.3, D / T | 1157.2 / 888.7 | 1173.1 / 893.2 | 1163.8 / 906.5 | 1150.5 / 888.8 |
| x 6, 0.83, D / T | 1648.3 / 1303.9 | 1638.9 / 1312.1 | 1671.8 / 1318.5 | 1650.0 / 1298.8 |
| x 7, 0.3, D / T | 3397.1 / 2599.9 | 3394.6 / 2587.5 | 3436.9 / 2644.5 | 3408.4 / 2613.5 |
| x 7, 0.83, D / T | 5049.5 / 3925.4 | 4994.1 / 3934.9 | 5129.8 / 3964.0 | 5087.8 / 3914.7 |

The widest spread is at x = 6, R_p = 0.3, D, where the fits run from 1150 to 1173 (2%) because the 1024 level sits low. Even there the linear-in-Δt fit, which ignores the √Δt term, stays within 2% of the CPU. The free-power fit is ill-conditioned at the five levels. At x = 7, R_p = 0.83, D it runs off to power 0, and it carries no weight.

## Checks

- **Gate 1, regression.** T-279's gate was rerun through `t279_paths.solve` and `t279_paths.gate1`. All 128 coincident units (R_T = R_p = 5, T-271 streams, D and T, 256 and 512, 32 batches) equal T-274 bit for bit: counts, exits, updates and the closed control. The sealing check also confirmed that `t279_paths.py` is the file T-279 scored and that the T-271 code is the code T-271 scored.
- **Gate 2, removed fraction at t = 0**, computed on the host from the production seeds before any production unit ran. Each case sits within 3σ of the T-277 quadrature: worst 2.05σ (x = 7, R_p 0.3, D: 2.406×10⁻⁴ against 2.506×10⁻⁴), next 1.19σ, all others ≤ 0.49σ. The device run reproduces the host count exactly at every level.
- Exit conservation holds in every batch. The closed-Maxwellian moments pass at every level of every case. The largest relative SE per level is 0.50% (x = 6, R_p 0.3, D at 256).
- **Late ratio**, the lifetime from 24–32 τ₀ over the lifetime from 16–32 τ₀, per level. It lies between 0.9885 and 1.0077 in every case (largest deviation 1.15%, x = 6, R_p 0.3, D at 1024), with no trend with x or level. Each of these ratios rests on half the window's losses, so its noise is about 1%. The CPU late ratios are within 2×10⁻⁴ of 1. The windowed estimator is in its asymptotic regime at these barriers.
- Tests in [`tests/test_t286_paths.py`](../tests/test_t286_paths.py) run through the launcher: stream disjointness, the key count, sealing, the x = 7 loss set on hand-picked velocities (host FP64, exact statement and device), the host gate 2, and the variable-batch analysis on synthetic exponential data. The T-279 tests were rerun at the same time (12 passed).

## What this does and does not establish

It establishes that the finite-volume direct lifetimes at x = 5.25 and 6 are a property of the model and not of the mesh. It holds at R_p = 0.3 for both barriers and at 0.83 for x = 6, for both species, to within 0.72%. The x = 6 meshes have an observed order of 0.44–0.49 and are not in their asymptotic range, but the first-order three-mesh extrapolation still lands on the GPU value. The x = 6, R_p = 0.83 two-mesh values agree to within 0.34%. They are not 0.3–2.5% long, as the T-278 map uncertainty allowed. At x = 7 the later [T-283 comparison](t283_budget.md) gives differences of −1.2% to +1.0%. No CPU value existed when this was scored (`findings/t283_budget.json` was absent). The R_p = 0.3 values fall inside the forecast bands.

It inherits every model limit of T-277 and T-279: a fixed Maxwellian background, a fixed potential, no population between the throat and the plug, and instantaneous loss. Only R_T = 5 was run.

## Cost and records

The GPU computed for 15.3 minutes, summed over unit times: gate 6.5 s, the x = 7 cases 639 s, the rest 274 s. The wall time was 17 minutes from 17:47 to 18:04, through the launcher at idle priority. The job yielded four times (about 15 s in all) to the T-287 tests and gates on the same slot. Data: [`t286_paths.json`](t286_paths.json) (SHA-256 `0383895a…7e06fe89`). The 4928 units and gate 2 are in `logs/t286/`. The JSON and units are archived with SHA-256 readback.
