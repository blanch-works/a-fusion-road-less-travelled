# T-293 · Guiding-centre pilot in the prescribed figure-eight tube: which orbits leak, how fast, and what short-window radial scale do thermal ions show?

**In plain words.** All the orbit checks pass, so the code follows the T-288 equations in the T-292 geometry. In 5 ms of collisional orbits no thermal D or T ion reaches the 1 m wall. About 1–3% cross the plasma radius a = 0.504 m.

Without a radial electric field the thermal radial spread does not settle to a diffusion coefficient. ⟨Δr²⟩/(2t) grows with the window:
- D: 0.085 m²/s at 0.25 ms to 1.05 ± 0.11 m²/s at 5 ms.
- T: 0.10 to 1.49 ± 0.20 m²/s.

That is a secular drift, not a random walk. Its largest share (46%) comes from the connector band itself (λ between 0.2435 and 0.2565). The near-threshold strata on either side give about 30%.

A radial field of ±10 kV/m removes the growth. The scale is then flat at 0.06–0.11 m²/s over every window, 0.062–0.075 m²/s at 5 ms, the same for both signs within errors.

Alphas launched mid-pocket all reach the wall, with a median of 0.11 ms. In the isotropic alpha sample 2.9% are lost within 1 ms; these are almost all from the connector band (87% of that stratum).

Of the desk forecast:
- **Hits:** the arc and straight checks; the pocket alphas; thermal particles leaving the well before wall contact; strong window dependence; a factor of two or more between potential cases.
- **Misses:** the 0.04–0.12 m²/s scale at zero field and the near-threshold origin. Fable's 0.03–0.15 band also misses at zero field.

The script's risk class is "above 0.1 m²/s in the longest block: demotion level if it persists". That is driven by the zero-field cases only. With either field sign the class would be "between 0.05 and 0.1 m²/s".

**What this does not show.** It gives no confinement time, no Q and no diffusion coefficient. The zero-field number is a window-dependent secular drift.
- The field is prescribed and vacuum-like. There is no self-consistent equilibrium, no pressure-driven current, no ambipolar or self-generated potential. The ±10 kV/m field is a fixed linear profile, not a solution.
- Collisions are Lorentz pitch scattering at fixed energy. There is no energy scattering and no gyrocentre shift at scattering.
- Windows end at 5 ms for thermal ions (1 ms for alphas), far shorter than any slowing-down or confinement time.
- The run used half the planned starts: 1024 paired starts, 2048 guiding centres per species and case. At zero field the 5 ms block has a heavy tail from the band stratum. The 0.10 against 0.05 m resolution check passes there only because its error bar is large: D changes by −0.68 ± 0.62 m²/s.
- Nothing here tests another connector layout.

Script `scripts/t293_orbits.py` (GPU, Warp FP64; last change 980cba1), tests `tests/test_t293_orbits.py` (7, through the launcher). Data `findings/t293_orbits.json` (SHA-256 `f55eb9e3…0b7293`). Per-unit rows and particle arrays are in `logs/t293/units`. Philox streams 2,930,000–2,939,999.

## 1. Gates (note §6.4 items 2 and 3), in order: all pass

| Gate | Result | Limit |
|---|---|---|
| Uniform tube | ΔX = 0, ΔE = 0 | exact |
| Single arc kick, 30 and 3 keV, p 0/0.5/0.9, X₀ 0.005/0.0025 m | worst relative error 3.5 × 10⁻⁴ | 0.5% |
| Reflected pair | 7.0 × 10⁻⁴ (0.07%) | 0.1% |
| Reversal | same direction | same direction |
| Ramp turn, 54 turns over 5 ms | max Δr 4.3 × 10⁻¹⁴ m, ΔE 2.3 × 10⁻⁹ | 5.0 × 10⁻⁵ m, 10⁻⁵ |
| Unpaired-pocket drift | D −299.93 against 300.01 m/s, α −17,496 against 17,500 m/s (2.5 × 10⁻⁴) | sign and size |
| One-circuit map, sign of A₁A₂ against T-292 | + at p = 0.5, − at p = 0.85 | same signs |
| Time reversal | 0 | exact |
| P₁, P₂ decay at ν = 10⁵ s⁻¹, Δt 0.2 and 0.05 m | within tolerance | — |
| Isotropy ⟨ξ²⟩ | 0.33180 ± 0.00116 | 1/3 |
| Narrow-interval escape, √Δt extrapolation | 1.0020 × 10⁻⁵ s against 1.0 × 10⁻⁵ (SE 1.5 × 10⁻⁷) | — |
| Resolution at E = 0, 0.10 against 0.05 m, all species (same starts, separate Philox streams: see §6) | pass (loss change < max(3 SE, 0.2 pp), every block < max(3 SE, 10%)) | — |

The measured map's A₁ matches T-292 to 4 × 10⁻⁴ (0.18144 against 0.18151 at p = 0.5; −0.062197 against −0.062196 at p = 0.85). The raw A₂ differs: 0.1135 against 0.1670, and 0.0191 against 0.0347. The whole difference is a constant ΔX₁ offset per circuit (−1.52 × 10⁻⁵ m at p = 0.5, −4.41 × 10⁻⁶ m at p = 0.85). Removing it gives 0.167 and 0.0347. The offset is the circuit's net first-order drift, which the T-292 Hessian does not contain.

In every production unit:
- Energy drift is ≤ 2.4 × 10⁻⁶ at Δt = 0.2 m and ≤ 2.4 × 10⁻⁸ at 0.05 m.
- B*∥ never left its range.
- g₃ never went bad.

## 2. Pocket launches (note §6.4 item 5): 512 per species, right-arc middle, |X| = a/2, |ξ| < 0.05

| | D | T | α |
|---|---:|---:|---:|
| Left the well before wall contact (pitch-class change or spatial exit) | 94.7% | 92.6% | 0 |
| Strike the wall first | 0 | 0 | 100% |
| Neither within the window (5 ms; α 1 ms) | 5.3% | 7.4% | 0 |
| α at the wall by 0.2 ms, median time | — | — | 100%, 0.11 ms |

## 3. Thermal radial scale ⟨Δr²⟩/(2t), stratified estimate (m²/s, Δt = 0.05 m)

| Window | D, E = 0 | D, +10 kV/m | D, −10 kV/m | T, E = 0 | T, +10 kV/m | T, −10 kV/m |
|---|---:|---:|---:|---:|---:|---:|
| 0.25 ms | 0.085 ± 0.005 | 0.082 ± 0.004 | 0.090 ± 0.005 | 0.101 ± 0.004 | 0.106 ± 0.004 | 0.110 ± 0.006 |
| 0.5 ms | 0.104 ± 0.007 | 0.088 ± 0.008 | 0.105 ± 0.009 | 0.125 ± 0.011 | 0.094 ± 0.008 | 0.119 ± 0.009 |
| 1 ms | 0.148 ± 0.012 | 0.073 ± 0.006 | 0.084 ± 0.005 | 0.179 ± 0.016 | 0.087 ± 0.014 | 0.101 ± 0.008 |
| 2 ms | 0.32 ± 0.04 | 0.062 ± 0.008 | 0.066 ± 0.006 | 0.34 ± 0.03 | 0.066 ± 0.004 | 0.072 ± 0.006 |
| 5 ms | **1.05 ± 0.11** | **0.069 ± 0.010** | **0.075 ± 0.010** | **1.49 ± 0.20** | **0.075 ± 0.010** | **0.062 ± 0.007** |

The direct isotropic control (256 starts) agrees: 1.82 (D) and 1.65 (T) at 5 ms and E = 0; 0.05–0.12 with a field.

At 5 ms and E = 0 the strata contribute as follows (probability × stratum value, D):

| Stratum | Probability | Value | Share |
|---|---:|---:|---:|
| Band C | 2.8% | 17.1 | 46% |
| Near-threshold passing B | 4.6% | 5.5 | 24% |
| Near-threshold trapped D | 1.8% | 4.3 | 7% |
| Passing A | 18% | 1.2 | 21% |
| Deep trapped E | 72% | 0.03 | 2% |

T is the same, with the band at 24.5.

With a field the band value drops to 0.32–0.40 and no stratum dominates.

Losses at E = 0, Δt = 0.05 m:
- **Wall:** no D or T reaches the 1 m wall (gyro-envelope or centre).
- **Radius a:** 1.3 ± 0.2% of D and 2.9 ± 0.5% of T cross it. In the band the figure is 15–21%.
- **With a field:** 0.8–1.8% cross a.

Connector kicks:
- Each thermal ion makes about 14 transits in 5 ms (7 per connector, R and L equal).
- Interrupted transits are about 1.5 times as many as completed ones.
- Successive kicks are anti-correlated: lag-one correlation −0.49 to −0.57 at E = 0, −0.35 to −0.43 with a field.
- About 74% of thermal ions change class at least once in 5 ms.

Field cases at Δt 0.10 against 0.05 m agree within errors (D at +10 kV/m: 0.069 against 0.069 at 5 ms). They were not gated; the gate is the E = 0 one.

## 4. Alphas (isotropic n²-weighted births, 1 ms)

| | E = 0 | +10 kV/m | −10 kV/m |
|---|---:|---:|---:|
| Lost at the wall by 1 ms | 2.89 ± 0.07% | 2.85 ± 0.10% | 3.09 ± 0.04% |
| Cross a | 4.4% | 4.3% | 4.5% |
| ⟨Δr²⟩/(2t), m²/s, at 0.05 / 0.1 / 0.2 / 0.5 / 1 ms | 55 / 124 / 136 / 72 / 42 | 54 / 115 / 124 / 70 / 43 | 57 / 130 / 144 / 78 / 46 |

The alpha loss is the connector band: 87% of band births reach the wall, against 7% of near-threshold passing and 4% of near-threshold trapped births. It is prompt, so the apparent scale peaks near 0.2 ms and then falls as the lost alphas stop moving. The field has no effect on alphas at this strength. Lag-one kick correlation is −0.95.

## 5. Forecast scoring (rules recorded before launch)

| Item | Result | Score |
|---|---|---|
| Astra: arc and straight checks pass | all pass | HIT |
| Astra: mid-pocket alphas at a/2, \|ξ\| < 0.05, mostly at the wall within 0.2 ms | 100%, median 0.11 ms | HIT |
| Astra: most thermal particles leave the well in pitch before wall impact | 95% (D), 93% (T) left the well before wall contact | Original HIT on combined exits, pitch-only fraction unresolved |
| Astra: largest thermal covariance from near-threshold interrupted pairs and recapture | the band itself leads (46%); near-threshold B + D give 31% | MISS |
| Astra: apparent scale 0.04–0.12 m²/s at zero field (longest block) | 1.05 (D), 1.49 (T); 0.085 and 0.10 at the shortest block | MISS |
| Astra: strong window dependence | 12× (D), 15× (T) from 0.25 to 5 ms at E = 0 | HIT |
| Astra: at least a factor of two among the three potential cases | 15× (D), 24× (T) at 5 ms | HIT |
| Fable: thermal scale 0.03–0.15 m²/s, not cleanly below 0.05 | 1.05 and 1.49 at E = 0; 0.062–0.075 with a field | MISS at E = 0 |

Bend-turning orbits drifting out in milliseconds (Fable's forecast) is what the band stratum does at E = 0. Passing orbits do not fully cancel: the passing stratum gives 21% of the 5 ms value.

## 6. Run notes

- **GPU time.** The pilot ran under its 15 GPU-minute cap. The budget counted 895 s, including:
  - 43 s of units from two earlier launches that were not reused;
  - 268 s during which the launcher had frozen this run for three short T-298 jobs (19:23:07–19:24:00, 19:24:28–19:24:42, 19:25:15–19:28:36).

  Actual T-293 GPU time is about 630 s (10.5 min), plus the 67 s first compile and about 10 s of tests.
- **Sizing, three launches.**
  - The first launch (819d26f) timed a 512-particle batch: 1.05 M steps/s, which under-filled the GPU. It sized the pilot from that, ran one 1/8-scale unit (E = 0, Δt = 0.2 m, D, 21 s) and was paused through its own run control.
  - The second launch (b160cb7) timed a 4096-particle batch: 8.3 M steps/s, the same 2,000 steps per second per particle. Halving starts therefore saves no time, because a unit's wall time is set by its step count. Its planner nonetheless fell to 1/16 scale. It ran one unit (21 s, with the launcher's freezes) before I paused it.
  - Neither launch's units were reused. Their 43 s are in the counted budget above.

  The production units of each phase now run side by side on separate CUDA streams, at 16.7 M steps/s for twelve batches. A test checks that the grouped results equal single units bit for bit. The budget plan then chose half the planned starts.
- **Resolution check streams.** The 0.10 and 0.05 m units at E = 0 used the same starts but different Philox streams (`stream_of` takes the case index, and each step size is its own case). The kernel's design lets the levels share noise, but here the comparison was paired on starts only. Its standard errors therefore include independent collision noise, which makes the check less sensitive and easier to pass. T-306 ran its resolution pair on one stream.
- **Caches.** The gate results from the first launch were reused. The code above the campaign marker and `t292_geometry.py` were byte-identical, and the script checks this by hash.

## 7. Pointing the kernel at another connector

The device kernel, collisions, gates 2–3 on synthetic tables, sampling and summaries take any closed axis given as a periodic Hermite table of 8 channels: b, κ₁, κ₂, their derivatives, and the region and kind tags. Only three things are figure-eight specific:
- **`fig8_table()`:** it calls `t292_geometry` for the axis, the regions (legs, ramps, S, arcs) and `conn_len`.
- **The pocket launch site:** the right-arc middle in `pocket_starts`.
- **The λ strata:** the band 0.2435–0.2565 is the T-292 threshold for this layout.

A new connector needs:
- an axis builder that produces the same table;
- its own region tags (the kick counters key on the connector regions);
- a new λ band from its own bounce-action map;
- a new pocket site;
- the §6.4 item 1 geometry gates rerun on it.
