# T-344 · Does the E×B transit resonance of the figure-eight make a helium-ash sieve?

**In plain words.** No. The resonance does pick helium by speed, but it acts as a lower cut-off, not a window:
- Helium below a threshold speed barely moves (0.01–0.04 m²/s, like the fuel).
- Above the threshold it spreads at 0.2–0.4 m²/s, and stays there all the way up to 2 MeV.
- Newly born 3.5 MeV alphas move fastest of all (0.8–1.9 m²/s).

The threshold sits where it was predicted. The E×B rotation turns half a revolution per connector-to-connector transit when the helium's parallel speed is v∥ = f_E L. That gives full-speed thresholds of 0.15, 0.21 and 0.27 MeV at 120, 140 and 160 kV/m. The measured steps lie between 0.10 and 0.15, between 0.15 and 0.20, and between 0.20 and 0.30 MeV.

But the condition is on the parallel speed. An isotropic population at any speed above the threshold always contains pitches that resonate.

So helium does not wait until it has cooled:
- In the slowing-down estimate, 83–90% of the helium leaves while still above 0.6 MeV, only 2–3% leaves between 0.15 and 0.6 MeV, and 8–14% is still inside at 0.1 MeV.
- The helium that leaves carries 2.4–2.8 MeV each (69–80% of its birth energy).
- The plasma loses 59–74% of the alpha heat.

Pass mark (a) fails at every field, and by a wide margin.

The fuel side is better than forecast. With a 30 keV Maxwellian at 120–160 kV/m, D and T spread at 0.022–0.028 m²/s by 20 ms. The energy-weighted values are 0.029–0.049. Pass mark (b) is met at all three fields.

The r⁴ profile at 140 kV/m keeps both within a factor 2, so pass mark (c) is met, but only with the fuel judged at 5 ms (the cut order of the brief).

Selectivity (helium in the 0.15–0.6 MeV band over the larger fuel value at 20 ms) is 9.3, 9.4 and 7.5 at 120, 140 and 160 kV/m. Under the shear at 140 kV/m it falls from 5.2 to 2.6 (both at 5 ms).

R143 is refuted in this model. There is no selective ash exit here: the same field throws out the hot alphas first.

**What this does not show.**
- **Model:** the field is the prescribed rigid-rotation (or r⁴) profile in the vacuum-like T-292 map, not a self-consistent one.
- **Collisions:** only pitch scattering at fixed energy, with each particle's rate set at its launch kinetic energy. The potential changes helium energy by up to 2e × 40 kV at 160 kV/m, a large fraction at 0.05–0.2 MeV.
- **Windows:** 5 ms for helium and 20 ms for fuel (5 ms in the shear case).
- **Extrapolation:** the convolution stretches 5 ms values into a diffusive first passage over seconds in a 1.644 m cylinder. That cylinder is the D37 row's radius, not the 0.504 m tube in which the values were measured (the tube radius only makes the failure worse).
- **Samples:** reduced to 1,024 helium paths per energy and 2,048 fuel paths per species. +100 and +200 kV/m were dropped by the timed cut order.
- **Zero field:** no zero-field helium run was made, so how much of the hot-helium transport is field-independent (the T-293 alpha band and curvature drift) is not separated here. Without the band stratum, hot helium still spreads at 0.14–0.27 m²/s.

Driver `scripts/t344_ash_sieve.py`. Tests: `tests/test_t344_ash_sieve.py` (9, CPU).

The driver imports and never edits:
- the sealed T-293 kernel, through T-323's per-particle path;
- T-306 summaries;
- T-309 Maxwellian bins and r⁴ patch;
- t276 collision and slowing-down functions.

Data: `findings/t344_ash_sieve.json` (SHA-256 `c7ed382f…2547ff`). Per-unit rows and radii are in `logs/t344/units`.

Streams:
- Philox 2,938,000–2,938,090 (helium, one per energy, common to every field and to the shear case);
- 2,938,100–2,938,151 (fuel bins, likewise common);
- 2,938,800–2,938,801 (gate and timing);
- numpy seeds 2,938,900–2,938,999.

## 1. Checks

- **Regression.** T-306 units rerun to 5 ms through the merged per-particle path, against the archive:
  - E60_0.05_T: radii at the five common snapshots and the 5 ms value (0.22309) are bit for bit.
  - E120_0.05_D: all six arrays and the 5 ms value (0.01933) are bit for bit.
- **Rotation.** In a uniform tube through the per-particle modules, the linear profile and the r⁴ profile (at this test's normalisation, E_r = E x³) agree with E_r/(rB) to ≤ 4.6 × 10⁻¹⁵, both turning the same way.
- **Helium path.** The merged helium path equals the sealed binned tracer bit for bit (0.3 MeV, +140 kV/m, 32 paths, 400 steps).
- **Collision rate.** ν_D(E) equals an independent quadrature to ≤ 4.4 × 10⁻¹⁶. At the T-293 design density it gives 0.147 s⁻¹ at 3.5 MeV, against T-293's 0.15.
- **Convolution.** It closes (left + remaining = 1 exactly). The slowing time from 3.5 to 0.1 MeV, 2.18 s, matches the t276 closed form (host tests).
- **Every unit:**
  - g₃ never went bad.
  - B∥* deviation is ≤ 7.8 × 10⁻⁶.
  - Energy drift is ≤ 6.7 × 10⁻⁷ for helium at 0.1 MeV and above (≤ 3.1 × 10⁻⁵ at 0.05 MeV) and ≤ 1.0 × 10⁻⁵ for fuel.
- **Tails.** Effective sample size and largest single path:
  - Helium at 5 ms: ESS 22–223, largest single path 1–17%.
  - Fuel at 20 ms: ESS 43–113, largest single path 3–13%.
- **GPU.** 1,340 s counted against the 25-minute cap. That includes about 74 s of CPU compile of the per-particle r⁴ kernel inside the gates step, so the GPU work was about 21 minutes.
  - The first-chunk timing (17.3 M path steps/s; 0.49 ms per step for a 1,024-path tail) projected 997 s for three fields plus 144 s for the shear case with its fuel at 5 ms.
  - All five fields would have needed 1,661 + 461 s.
  - The launcher froze the run for 24 s while a T-337 job used the GPU.

## 2. Helium: ⟨Δr²⟩/(2t) at 5 ms by launch energy and field (m²/s, linear profile)

| Energy (MeV) | ν_D (s⁻¹) | +120 kV/m | +140 kV/m | +160 kV/m |
|---|---:|---:|---:|---:|
| 0.05 | 10.4 | 0.013 ± 0.001 | 0.025 ± 0.003 | 0.028 ± 0.004 |
| 0.10 | 4.52 | 0.024 ± 0.005 | 0.025 ± 0.004 | 0.031 ± 0.004 |
| 0.15 | 2.68 | **0.16 ± 0.05** | 0.037 ± 0.004 | 0.038 ± 0.005 |
| 0.20 | 1.82 | 0.25 ± 0.04 | **0.20 ± 0.03** | 0.055 ± 0.008 |
| 0.30 | 1.04 | 0.25 ± 0.03 | 0.32 ± 0.06 | **0.26 ± 0.04** |
| 0.45 | 0.587 | 0.38 ± 0.09 | 0.30 ± 0.03 | 0.34 ± 0.05 |
| 0.60 | 0.389 | 0.26 ± 0.02 | 0.30 ± 0.04 | 0.31 ± 0.04 |
| 1.0 | 0.186 | 0.26 ± 0.02 | 0.32 ± 0.02 | 0.37 ± 0.02 |
| 2.0 | 0.068 | 0.41 ± 0.02 | 0.38 ± 0.03 | 0.39 ± 0.02 |
| 3.5 | 0.030 | 1.91 ± 0.11 | 1.21 ± 0.07 | 0.83 ± 0.07 |
| Threshold v∥ = f_E L (full speed) | | 0.153 MeV | 0.209 MeV | 0.273 MeV |

Bold marks the first energy above the step. f_E = E/(2π a B) uses a = 0.504 m, B = 5 T and L = 358.8 m.

How the transport evolves and where it sits:
- **Window.** Above the step the 1 ms value is 0.85–1.7 (3.0–6.8 at 3.5 MeV). The 2–5 ms increment is 0.35–0.57 (0.62–0.77 at 3.5 MeV). The spreading is not a bounded excursion that dies out by 5 ms.
- **Below the step:**
  - 0.2–1.0% of helium crosses a by 5 ms; nothing reaches the wall.
  - The 2–5 ms increment is 0.016–0.063.
- **Above the step:**
  - 6–9% crosses a.
  - Wall losses appear only at 2 MeV (0.06–0.25%) and 3.5 MeV (0.9–2.0%).
- **Who carries it:**
  - Just above the step, passing helium carries 58–87% of the value.
  - From 1 MeV up the connector band takes over (30–89% share; band-stratum values 3.9–60).
  - With the band removed, hot helium still spreads at 0.14–0.27.
- **Kicks.** The lag-one correlation of connector kicks rises from about −0.1 at the step to +0.4–+0.5 by 1 MeV.

## 3. Fuel: D and T, 30 keV Maxwellian (T-309 bins, n 5e19), linear profile

| Field | D particle, 20 ms | D energy-weighted | T particle, 20 ms | T energy-weighted | D, T at 5 ms | Late 10–20 ms, D / T |
|---|---:|---:|---:|---:|---|---|
| +120 kV/m | 0.028 ± 0.002 | 0.049 ± 0.004 | 0.024 ± 0.002 | 0.035 ± 0.004 | 0.067, 0.041 | 0.049 ± 0.005 / 0.037 ± 0.007 |
| +140 kV/m | 0.025 ± 0.003 | 0.044 ± 0.006 | 0.025 ± 0.003 | 0.034 ± 0.006 | 0.037, 0.044 | 0.038 ± 0.009 / 0.028 ± 0.003 |
| +160 kV/m | 0.027 ± 0.004 | 0.048 ± 0.010 | 0.022 ± 0.003 | 0.029 ± 0.004 | 0.046, 0.037 | 0.041 ± 0.007 / 0.029 ± 0.006 |

How the fuel values behave:
- **Energy-weighted over particle value:** 1.74–1.80 (D) and 1.30–1.46 (T) at 20 ms, 1.45–2.21 at 5 ms. Each Δr² is weighted by its launch energy over 1.5 T, not renormalised; the stratified mean weight is 0.93 (D) and 0.97 (T).
- **Losses:** 1.6–3.1% of fuel crosses a by 20 ms, and none reaches the wall.
- **Late rate:** the cumulative value is still falling at 20 ms. The late 10–20 ms rate for D at +120 kV/m (0.049) is above the 0.04 mark, which the mark does not use.

By launch-energy band at 20 ms. The share columns are the share of the particle value and of the energy-weighted value; ranges run over the three fields and both species.

| Band (E/T) | Population | Value (m²/s) | Share, particle | Share, energy |
|---|---:|---:|---:|---:|
| below 1 | 42–45% | 0.007–0.018 | 13–31% | 3–11% |
| 1–2 | 31–33% | 0.016–0.030 | 18–44% | 10–36% |
| 2–4 | 21–22% | 0.027–0.076 | 26–56% | 27–63% |
| above 4 | 2.8–3.4% | 0.049–0.24 | 6–31% | 15–54% |

The fuel tail is where the fuel loss comes from, through the same threshold. For D at 140 kV/m the threshold sits at 3.5 T, and for T at 5.2 T. Ions above 4 T spread 4–31 times faster than those below 1 T.

## 4. Selectivity

Selectivity is the helium band value (mean over 0.15–0.6 MeV at 5 ms) over the larger of D and T at 20 ms:

| Field | Helium band value | Selectivity (D, T) |
|---|---:|---|
| +120 kV/m | 0.261 | 9.3 (9.3, 10.8) |
| +140 kV/m | 0.230 | 9.4 (9.4, 9.4) |
| +160 kV/m | 0.201 | 7.5 (7.5, 9.0) |

The +140 kV/m case is the best, so the shear case ran there.

## 5. Slowing-down convolution

Inputs:
- **Slowing:** Stix slowing-down from t276 (n 5e19, T_e 30 keV, ln Λ 20): t_s = 3.26 s, E_c = 0.985 MeV.
  - Time from 3.5 to 0.1 MeV: 2.18 s.
  - Time in each band: 3.5–2 MeV 0.74 s, 2–1 MeV 0.71 s, 1–0.6 MeV 0.34 s, 0.6–0.15 MeV 0.36 s, 0.15–0.1 MeV 0.03 s.
- **Diffusion model:** births ∝ n² with n ∝ 1 − x⁴, an absorbing wall at the plasma radius, and a 400-mode Bessel series. D(E) is interpolated log-log between the measured energies.

| Case (field) | Leaves above 0.6 MeV | Leaves 0.15–0.6 MeV | Leaves 0.1–0.15 | Still in at 0.1 MeV | Mean exit energy | Heat forgone |
|---|---:|---:|---:|---:|---:|---:|
| 1.644 m, 5 ms values, +120 | 89.7% | 2.1% | 0.0% | 8.2% | 2.81 MeV (80%) | 74% |
| same, +140 | 85.4% | 2.8% | 0.0% | 11.8% | 2.59 MeV (74%) | 65% |
| same, +160 | 82.8% | 3.0% | 0.0% | 14.1% | 2.42 MeV (69%) | 59% |
| 2–5 ms increments instead, +120 / +140 / +160 | 86–90% | 2.8–3.8% | 0.0–0.1% | 7.6–10.4% | 2.30–2.37 MeV | 60–63% |
| 0.504 m tube radius, any field | 100% | 0.0% | 0 | 0 | 3.37–3.44 MeV | 96–98% |
| 1 ms values, any field | 99.9–100% | 0.0–0.1% | 0 | 0 | 3.11–3.31 MeV | 89–95% |

The mean exit energy is that of the helium that leaves, with the share of the birth energy in brackets. Heat forgone is the energy carried out over the birth energy, for all helium.

Even helium that did reach 0.6 MeV would mostly stay put:
- The band gives it 0.36 s at 0.2–0.4 m²/s.
- That accumulates τ = ∫D dt of about 0.1 m², against R² = 2.7 m².

By hand, 75% leaving in the band would need:
- about 2 m²/s inside the band;
- below about 0.015 m²/s above it.

The measured values are about 8 times too low in the band and 20 times too high above it. These are hand numbers from the first Bessel mode, not checked by machine.

## 6. Shear (r⁴ potential, E_r = E x³, +140 kV/m, same starts and streams)

| Quantity | Linear | r⁴ | Ratio |
|---|---:|---:|---:|
| Helium band value (5 ms) | 0.230 | 0.190 | 0.82 |
| Helium 0.15 MeV | 0.037 | 0.110 | 2.9 |
| Helium 0.2 / 0.3 / 0.45 / 0.6 MeV | 0.198 / 0.320 / 0.297 / 0.300 | 0.173 / 0.168 / 0.236 / 0.261 | 0.87 / 0.53 / 0.79 / 0.87 |
| D particle / energy-weighted, 5 ms | 0.037 / 0.082 | 0.062 / 0.099 | 1.66 / 1.20 |
| T particle / energy-weighted, 5 ms | 0.044 / 0.072 | 0.074 / 0.131 | 1.68 / 1.82 |
| Selectivity at 5 ms | 5.2 | 2.6 | 0.49 |

The shear smears the step downward:
- 0.15 MeV helium, which sits below the step in the linear case, now resonates.
- The rotation rate varies across radius, so the threshold varies too.

Fuel rises by about 1.7. The shear case's band value in the convolution leaves 2.2% in the band.

## 7. Pass marks and forecast

| Mark (set before the run) | Result | Verdict |
|---|---|---|
| (a) at some E at least 75% of helium leaves between 0.15 and 0.60 MeV carrying at most 15% of the birth energy on average | 2.1–3.0% leave in the band. The leavers carry 69–80% of the birth energy. Every sensitivity case is 3.8% or less. | **FAIL** at every field |
| (b) at that E the fuel particle value is at most 0.04 m²/s and the energy-weighted value at most 0.06 at 20 ms | 0.022–0.028 and 0.029–0.049 | PASS at all three fields, but there is no E where (a) holds |
| (c) both survive the r⁴ profile within a factor 2 | helium × 0.82, fuel × 1.20–1.82 | PASS at +140 kV/m (fuel window 5 ms by the cut order) |
| All three together | | **not met**: the sieve fails on (a) |

| Chair's forecast (D45) | Result | Score |
|---|---|---|
| Helium shows a clear peak at 0.2–0.6 MeV at 120–160 kV/m with 1–10 m²/s (selectivity 20–100) | No peak. There is a step at 0.10–0.15, 0.15–0.20 and 0.20–0.30 MeV, then a plateau of 0.25–0.41 m²/s to 2 MeV, and the largest value is at 3.5 MeV. 1 ms values are 0.85–1.7. Selectivity is 7.5–9.4. | MISS |
| Maxwellian fuel 0.03–0.12 m²/s at these fields | 0.022–0.028 at 20 ms (0.037–0.067 at 5 ms) | MISS (low, narrowly) |
| Energy-weighted 1.5–3 times the particle value | D 1.74–1.80, T 1.30–1.46 at 20 ms | PARTLY (D yes, T no) |
| 30–70% of helium leaves in the band | 2.1–3.0% | MISS |
| All three pass marks together, 20% | not met | consistent |

## 8. What would change the picture

A resonance on v∥ cannot pick an energy band from an isotropic population. For a sieve, the response would have to fall again above the threshold, for example through a second, cancelling resonance at higher v∥, or through a pitch-selective element in the connector.

Nothing in this geometry does that. The full-turn trough that protects the 30 keV fuel does survive a Maxwellian spread (0.022–0.028 m²/s at 20 ms), which is new against T-306 and T-309 (0.10–0.16 at 60–90 kV/m). But the same fields expel the fast alphas, which D47 already parked this connector for.
