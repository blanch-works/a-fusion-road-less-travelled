# T-278 · Direct fuel-ion lifetime against barrier height, plug field and throat ratio

**PRELIMINARY · At the design barrier x = 113/30 no plug-field or throat choice in the grid recovers the old budget's lifetime; raising the barrier does.** With the plug at 0.3 of the central field and the throat at 5, the old budget's lifetime (Cohen at R = 5, 392 τ₀ for D and 362 τ₀ for T) needs x = 5.02 (D) and 5.15 (T), a plug of 151 to 155 kV at 30 keV. With the plug peak at the central field it needs x = 4.68 to 4.78 (140 to 143 kV).

The lifetime rises steadily with the field at the plug potential peak, R_p:

| R_p | Lifetime over the coincident value |
|---|---|
| 1 | 0.40–0.49 |
| 0.3 | 0.27–0.34 |

Quadrupling the throat ratio from 5 to 20 only doubles the lifetime (×1.84–2.02). The pure energy sphere gives 21.8 τ₀ for D at x = 113/30, about 10% high from grid placement; the GPU gives 19.84.

At x = 113/30 every separated layout leaves the T-275 nominal 70% margin between −150 and −910 MW. The 0.3/5 design point is at −598 to −647 MW. The map is CPU finite volumes, with an uncertainty of about ±3% (more for the coincident column; see below). It is cross-checked against independent GPU paths at three points, within 1.7% away from the sphere.

## Question and loss set

[T-277](t277_split.md) found that separating the plug potential from the throat cuts the direct ion lifetime to about 0.31 of the coincident value. This map asks how that depends on the three design levers:

- the barrier x = eφ/T;
- the field at the potential peak over the central field, R_p;
- the throat ratio R_T.

An ion with speed u (in √(2T/m)) and perpendicular energy k = u²(1 − μ²) is lost if u² ≥ R_T·k and u² ≥ x + R_p·k. R_p = R_T is the coincident T-274 surface. R_T = 1 with R_p = 0 is the pure energy sphere u² ≥ x.

## How

- The T-277 operator in the T-274 stepping, D and T in a fixed Maxwellian background.
- Meshes 112×160 (8 steps per τ₀) and 224×320 (16), with a first-order extrapolation from that pair.
- Window 16–32 τ₀, or 32–64 τ₀ where the lifetime exceeds 2,000 τ₀. No point had a late-window ratio off by more than 2×10⁻⁴.
- x = 7 was trimmed because the full grid was estimated at about 16 min.
- Speed cut: at x = 7 and R_p = 5, moving the speed limit from 5 to 6.25 at fixed cell width changes the lifetime by 3×10⁻⁹. It does not matter.

## Lifetime at R_T = 5 (τ₀, extrapolated), D / T

| x \ R_p | 0.3 | 0.6 | 1 | 2 | 5 (coincident) |
|---|---:|---:|---:|---:|---:|
| 3 | 41.3 / 37.1 | 47.5 / 42.5 | 55.3 / 49.3 | 74.1 / 66.8 | 120.9 / 111.7 |
| 113/30 | 95.5 / 81.6 | 114.2 / 97.0 | 137.4 / 116.8 | 195.4 / 168.8 | 321.4 / 286.2 |
| 4.5 | 218.3 / 179.2 | 260.1 / 213.0 | 317.9 / 261.6 | 470.3 / 395.0 | 748.0 / 650.2 |
| 5.25 | 505.3 / 402.2 | 619.0 / 492.3 | 789.5 / 632.5 | 1121.9 / 925.1 | 1721.1 / 1489.9 |
| 6 | 1163.7 / 906.9 | 1436.3 / 1122.6 | 1830.2 / 1442.4 | 2637.8 / 2145.3 | 3773.2 / 3201.7 |

Ratio to the coincident case at the same x, D / T:

| x \ R_p | 0.3 | 0.6 | 1 | 2 |
|---|---:|---:|---:|---:|
| 3 | 0.342 / 0.332 | 0.393 / 0.380 | 0.457 / 0.441 | 0.613 / 0.598 |
| 113/30 | 0.297 / 0.285 | 0.355 / 0.339 | 0.427 / 0.408 | 0.608 / 0.590 |
| 4.5 | 0.292 / 0.276 | 0.348 / 0.328 | 0.425 / 0.402 | 0.629 / 0.608 |
| 5.25 | 0.294 / 0.270 | 0.360 / 0.330 | 0.459 / 0.425 | 0.652 / 0.621 |
| 6 | 0.308 / 0.283 | 0.381 / 0.351 | 0.485 / 0.450 | 0.699 / 0.670 |

Coincident lifetime over Cohen at R = 5 (the only cells where Cohen's formula is in its range):

| x | D | T |
|---|---:|---:|
| 3 | 0.854 | 0.855 |
| 113/30 | 0.820 | 0.791 |
| 4.5 | 0.755 | 0.710 |
| 5.25 | 0.694 | 0.651 |
| 6 | 0.623 | 0.573 |

Away from R_p = R_T the formula is outside its stated range (it assumes the potential peak at the field maximum). Evaluated anyway, the separated lifetimes are 0.15–0.52 of Cohen at R = R_T and 0.18–0.62 at R = R_p. Neither choice of R fixes it.

## Throat ratio at R_p = 0.3, and the energy sphere (τ₀, D / T)

| | x = 113/30 | x = 5.25 | Throat-cone fraction 1 − √(1 − 1/R_T) |
|---|---:|---:|---:|
| R_T = 3 | 73.6 / 61.3 | 398.0 / 309.1 | 0.184 |
| R_T = 5 | 95.5 / 81.6 | 505.3 / 402.2 | 0.106 |
| R_T = 10 | 135.2 / 118.6 | 718.5 / 589.3 | 0.051 |
| R_T = 20 | 175.9 / 158.1 | 966.7 / 811.2 | 0.025 |
| sphere | 21.8 / 16.9 | 110.6 / 79.3 | 1 |

From R_T = 5 to 20 the lifetime grows by 1.84 / 1.94 at x = 113/30 and 1.91 / 2.02 at x = 5.25. That is the cone fraction to the power 0.43 to 0.49.

## Closed form for R_T = 5

ln τ − x = c₀ + c₁L + c₂L² + a·ln x, with L = ln R_p, fitted by least squares over the 25 points:

| Species | c₀ | c₁ | c₂ | a | max error | rms error |
|---|---:|---:|---:|---:|---:|---:|
| D | 0.317 | 0.407 | 0.055 | 0.655 | 9.0% | 3.8% |
| T | 0.383 | 0.424 | 0.066 | 0.485 | 10.6% | 4.2% |

Letting the exponent vary with ln R_p lowers the maximum error to 8.9% (D) and 8.7% (T). The fit is good to about 4% rms, not to the map's own accuracy.

## Barrier needed to recover the old budget's lifetime (R_T = 5)

| | D (target 392.0 τ₀) | T (target 362.0 τ₀) |
|---|---|---|
| R_p = 0.3 | x = 5.02, 151 kV | x = 5.15, 155 kV |
| R_p = 1 | x = 4.67, 140 kV | x = 4.78, 143 kV |

Found by monotone interpolation of ln τ in x. The plug potential in kV is 30·x at 30 keV.

## T-275 closure at x = 113/30, nominal drain, local electrons 1.5T (MW after 40 MW)

| Layout | Multipliers D, T | 70%, φ = 0 | 70%, φ = 1 | Full, φ = 0 | Full, φ = 1 | Deposition for zero, φ = 0 / 1 |
|---|---|---:|---:|---:|---:|---:|
| R_p 0.3, R_T 3 | 0.188, 0.169 | −863.7 | −911.0 | −683.6 | −730.8 | 214% / 222% |
| R_p 0.3, R_T 5 | 0.244, 0.225 | −597.9 | −646.7 | −417.7 | −466.6 | 170% / 178% |
| R_p 0.3, R_T 10 | 0.345, 0.328 | −337.4 | −388.2 | −157.3 | −208.1 | 126% / 135% |
| R_p 0.3, R_T 20 | 0.449, 0.437 | −191.0 | −243.1 | −10.9 | −63.0 | 102% / 110% |
| R_p 0.6, R_T 5 | 0.291, 0.268 | −459.8 | −509.7 | −279.7 | −329.5 | 147% / 155% |
| R_p 1, R_T 5 | 0.350, 0.323 | −336.9 | −387.7 | −156.8 | −207.6 | 126% / 135% |
| R_p 2, R_T 5 | 0.498, 0.466 | −152.7 | −205.1 | +27.5 | −25.0 | 95% / 104% |
| R_p 5, R_T 5 (coincident) | 0.820, 0.791 | +20.6 | −33.8 | +200.7 | +146.4 | 67% / 76% |
| energy sphere | 0.056, 0.047 | −3497 | −3536 | −3317 | −3356 | — |

Multipliers are the map's two-mesh lifetimes over Cohen at R = 5, x = 113/30. For R_p = 0.3, R_T = 5 that is about 2.5% below the T-277 three-mesh value, so this row is about 20 MW lower than T-277's. The barrier was not varied in the repricing, because x also enters the ion loss energy and the plug power.

## Uncertainty and what this does not establish

Four calibration points carry a third mesh, 448×640 with 32 steps per τ₀: x = 113/30 and 5.25 at R_p = 0.3 and 1. There the two-mesh extrapolation lies 0.3–2.5% below the three-mesh first-order value (map uncertainty 2.5%). The finest-mesh lifetime lies 2.4–4.4% above the two-mesh value. Three things widen that:

- **x = 5.25, R_p = 1 is not in the asymptotic range.** The three meshes fall by equal steps (814.0, 801.7, 789.0 for D), so the observed order is near zero and the true value could be lower by a few per cent more.
- **The coincident column converges more slowly.** At x = 113/30 the two-mesh value (321.4 τ₀ for D) is 4.3% above the four-mesh T-274 headline (308.2). At x = 6 the extrapolation step from the finest mesh is 5% at R_p = 2 and 17% at R_p = 5. The coincident ratios and the high-x, high-R_p corner carry 5–15% uncertainty, so the ratio table is uncertain by several per cent where R_p ≥ 2.
- **The sphere extrapolation is about 10% high.** Its lifetimes rise with refinement, and its staircase in speed gives a t = 0 removed fraction 4×10⁻³ off the quadrature (every other point is within 1.6×10⁻⁴). The reason is grid placement at the kill surface: the first dead cell centre sets an effective radius that moves outward on refinement. The GPU value is 19.84 ± 0.07 τ₀ for D, and the Astra desk's continuum estimate is 19.7–21.4 τ₀ D and 15.4–16.9 τ₀ T, against the CPU's 21.8 and 16.9.

**Spot comparison with the independent GPU paths ([T-279](t279_paths.md)), D:**

| Point | GPU | CPU map | CPU over GPU |
|---|---:|---:|---:|
| x = 5.25, R_p = 0.3 | 513.8 ± 4.3 | 505.3 | −1.7% |
| x = 113/30, R_p = 1 | 139.30 ± 0.76 | 137.4 | −1.4% |
| sphere, x = 113/30 | 19.84 ± 0.07 | 21.8 | +10% |

The map is therefore cross-checked at three points and remains PRELIMINARY elsewhere.

The model limits are those of T-277:
- a fixed Maxwellian background;
- the plug potential held fixed;
- no time spent or collisions between throat and plug.

## Verification and cost

[Generator](../scripts/t278_map.py) · [data](t278_map.json) · [tests](../tests/test_t278_map.py).

- At x = 113/30 the coincident points reproduce T-274 levels 1–2 exactly, and the R_p = 0.3 points reproduce T-277 levels 1–2 exactly (difference 0).
- Boundary-flux closure holds to 2×10⁻¹⁰.
- Survival falls strictly everywhere.
- The lifetime rises with R_p at every x for both species.

The run took 669 s of CPU in one checkpointed job (11.2 min wall) and no GPU time. The JSON is archived with a SHA-256 readback.
