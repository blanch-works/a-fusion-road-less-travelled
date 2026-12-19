# T-340 · Qiu linked mirror: does the plotted finite-β axis shift meet D49's 0.10 a centring at our pressures?

**Status: SCORED, viability reading only (D52 a).** 2026-12-15. Spec: [notes/t339_t340_validation_specs.md §2.3](../notes/t339_t340_validation_specs.md) (Astra desk 1). Driver: [scripts/t340_qiu_centring.py](../scripts/t340_qiu_centring.py). JSON: [t340_qiu_centring.json](t340_qiu_centring.json).

## In plain words

- **What Fig. 9 actually plots.** Only the **steep** pressure profile, p₀(1−s²)³. It shows it at two stations (φ_B = 0, the mirror midpoint, and φ_B = π/2). The broad profile, whose 25% half-radius β the text quotes, is not plotted.
- **Steep profile.** At the calibrated mirror midpoint (φ_B = 0), the axis has already moved more than 0.10 of the minor radius by the first non-zero plotted marker, β ≈ 3.0%. Every steep pressure row we care about is above that, so every one **parks** under D49:
  - the compact 3 GW point, at 21%;
  - the sixteen-times-larger low-density point, at 5.3%;
  - the same with colder electrons, at 4.8%;
  - even a literal 5×10¹⁹ peak density, at 3.09%.
  - Meeting 0.10 a needs β below 3.05% (the central read is 2.4%). The compact steep point would then need a peak field of at least 66 T at its volume, or at least 7,700 m³ at 25 T.
- **Broad profile.** Every broad row is **OPEN**: no curve, so no reading. The text's single broad anchor (0.5 a at 25%) brackets every broad row between 0 and 0.5 a, which spans the 0.10 a mark.
- **What this means for Qiu.** At D49's centring standard the plotted finite-β response kills the steep-profile linked mirror at any reactor-relevant pressure. The broad profile stays unread until a broad curve or data exist. The paper's own 0.5 a criterion is five times looser than ours.

## Source and gates

| Item | Value | Gate |
|---|---|---|
| Source tar SHA-256 | 67d5b6d5…64be (matches spec) | pass |
| Figure | `\includegraphics{./png/dx_beta.png}` (TeX line 354), read in memory from the tar; raster 1250 × 938, SHA-256 6e548699…c960. The original raster was used instead of a PDF re-render. | — |
| Axes | β = p₀/(B₀²(φ = 0)/2μ₀) at the mirror midpoint (text); ordinate "normalized Δ_x", normalised to the minor radius (the Fig. 8 convention; critical β defined at half the minor radius) | units confirmed |
| Calibration | x: 5 labelled ticks (frame 0, gridlines .04–.16), 1.860e-4 β/px; y: 7 labelled ticks (frame 0, gridlines .1–.5, frame .6), 7.968e-4 /px. Linear residual 3.7e-5 β and below 1e-15 a; a log fit misses by 0.105 | ≤ .002 β, ≤ .005 a: pass; linear: pass |
| T-254 pressures | p₀ 2.633 / 3.292 MPa reproduced; β 16.94% / 21.18% at 6.25 T | within 0.1%: pass |
| Text half-radius anchor (steep 15%) | φ_B = 0 crosses 0.5 at β 0.1526; φ_B = π/2 at 0.1265 | φ_B = 0 pass; **φ_B = π/2 fails** (0.023 > 0.02), so its reads are OPEN-labelled (reported, not used) |
| Two reads near the cut (area centroid vs glyph-box centre) | 0.0005 a (φ_B = 0), 0.0017 a (π/2) | ≤ 0.01: pass |
| Curve identity | both curves steep; **no broad curve** | broad rows OPEN |
| Origin check | red origin marker reads (0.0001, 0.0024); the blue origin is hidden under it and taken as (0, 0) | — |

## Digitised points (read B; uncertainty = read difference + 2 px line half-width + tick residual)

| β (φ_B = 0) | Δx/a | ± | β (φ_B = π/2) | Δx/a | ± |
|---|---|---|---|---|---|
| 0 (hidden) | 0 | .0016 | 0.0001 | 0.0024 | .0033 |
| 0.03042 | 0.1283 | .0019 | 0.03042 | 0.1426 | .0017 |
| 0.06204 | 0.2948 | .0021 | 0.06204 | 0.3211 | .0021 |
| 0.09532 | 0.3825 | .0028 | 0.09532 | 0.4175 | .0020 |
| 0.12991 | 0.4629 | .0037 | 0.12991 | 0.5092 | .0028 |
| 0.16655 | 0.5227 | .0038 | 0.16655 | 0.5833 | .0038 |

β uncertainty per marker is 0.4–1.4e-4. Both curves rise monotonically, which establishes the loading branch.

## β at 0.10 a (inversion)

| Curve | Conservative bracket | Linear | PCHIP |
|---|---|---|---|
| φ_B = 0 (primary) | (0, 0.0305] | 0.0237 | 0.0242 |
| φ_B = π/2 (anchor fails) | (0, 0.0305] | 0.0212 | 0.0218 |

The lower end of the bracket is 0, because the plot has no marker between β = 0 and 0.030. Per the spec, no secant fills that interval.

## Rows (decision on φ_B = 0; spec rule: upper ≤ 0.10 a clears, lower > 0.10 a parks, spanning is OPEN)

| Row | f_fast | β broad / steep | Broad | Steep Δx/a bracket (linear) | Steep verdict | Steep requirement at 0.10 a |
|---|---|---|---|---|---|---|
| Compact 159.247 m³ | 0 | 16.94% / 21.18% | OPEN | ≥ 0.519 (past the last marker) | **PARK** | B_peak ≥ 65.9 T or V ≥ 7,680 m³ (linear 74.7 T, 12,710 m³) |
| Compact | 0.29 | 21.85% / 27.33% | OPEN | ≥ 0.519 | **PARK** | B_peak ≥ 74.8 T or V ≥ 12,780 m³ |
| n_rms 5e19, 2,548 m³ | 0 | 4.235% / 5.296% | OPEN | 0.126–0.297 (0.247) | **PARK** | V ≥ 7,680 m³ at 25 T |
| n_rms 5e19 | 0.29 | 5.463% / 6.832% | OPEN | 0.293–0.385 (0.311) | **PARK** | V ≥ 12,780 m³ |
| Same, 24 keV electrons | 0 | 3.811% / 4.766% | OPEN | 0.126–0.297 (0.219) | **PARK** | V ≥ 6,220 m³ |
| Same, 24 keV electrons | 0.29 | 4.916% / 6.149% | OPEN | 0.126–0.297 (0.292) | **PARK** | V ≥ 10,350 m³ |
| Literal peak 5e19 (4,777 / 7,473 m³) | 0 | 3.093% / 3.093% | OPEN | 0.126–0.297 (0.131) | **PARK** (marginal in β: 0.00047 above the first marker's upper edge, about 2.5 px) | B_peak ≥ 25.2 T or V ≥ 7,680 m³ |
| Literal peak 5e19 | 0.29 | 3.989% / 3.989% | OPEN | 0.126–0.297 (0.173) | **PARK** | V ≥ 12,780 m³ |

The φ_B = π/2 station reads higher at every row: its lower bounds are 0.141–0.579. It is reported only, because its anchor gate fails.

Volumes scale as (β_row/β₁₀)² from each row's own volume. The upper ends of the requirements are unbounded, because the β₁₀ bracket reaches 0. The τ_req broad ruler is not applicable: there is no broad curve.

## Scope and departures

- **Scope.** This is the plotted centring check only. It makes no field, flute, α-orbit, thermal or engineering inference, and it is no replication.
- **The ordinate is one component (Δx) at one or two stations.** A miss suffices to park; nothing cleared.
- **Departures from the spec:**
  - The source raster was read directly instead of a 600/1200 dpi crop of PDF p. 6. It is the same image at its native resolution.
  - The hidden blue origin marker is taken at (0, 0).
  - The script is 188 lines against the spec's 80–140.
- **Cost.** CPU under 0.2 min (tests and run); GPU 0.
