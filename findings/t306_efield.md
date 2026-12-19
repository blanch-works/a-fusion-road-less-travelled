# T-306 · Radial-field scan in the figure-eight tube: what thermal radial transport scale do realistic fields give, and does it hold to 20 ms?

**In plain words.** A radial electric field does not simply quench the zero-field drift of T-293. The scale has a peak. Here are the 5 ms values of ⟨Δr²⟩/(2t) for D and T at each edge field:

| Edge field | D (m²/s) | T (m²/s) |
|---|---:|---:|
| +10 kV/m | 0.065 | 0.060 |
| +30 kV/m | 0.067 | 0.093 |
| +60 kV/m | 0.17 | 0.22 |
| −60 kV/m | 0.21 | 0.16 |
| +120 kV/m | 0.019 | 0.033 |

At ±60 kV/m, roughly the natural ambipolar field of a 30 keV plasma of this radius, the scale stays high to 20 ms:
- The cumulative value at 20 ms is 0.138 (D) and 0.135 (T) m²/s.
- The late rate between 10 and 20 ms is 0.17–0.18 m²/s.
- 12–14% of the ions cross the plasma radius within 20 ms.

That is above the chair's 0.1 m²/s line, which by the recorded rule parks this layout.

At +10 kV/m the rate is flat from 5 to 20 ms at 0.05–0.07 m²/s. At +120 kV/m it is 0.02–0.04.

The excess at ±60 kV/m comes from passing ions, not from the connector band:
- At ±60 kV/m, removing the band changes the value by under 5% at every window.
- Elsewhere it lowers the 5 ms value by 7–19%, most at +10 kV/m, and by 5–6% at 20 ms. Successive connector kicks turn positively correlated there (+0.24 to +0.61, against −0.44 to −0.48 at +10 kV/m).

These signs, together with the frequencies, point to a resonance:
- At 60 kV/m the E×B rotation (3.8 kHz for rigid rotation at the 5 T leg field) matches the passing transit frequency around the 359 m circuit (4.7 kHz for D, 3.9 kHz for T).
- So the plasma turns half a revolution between the two opposite-signed connectors and their kicks add.
- At 120 kV/m it turns a full revolution and they cancel.

This is the breaking assumption the chair named.

No thermal ion reaches the 1 m wall in any case. Alphas at +60 kV/m lose 2.44 ± 0.04% within 1 ms, against 2.89 ± 0.07% at zero field in T-293.

**What this does not show.** It gives no confinement time, no Q and no self-consistent field.
- The field is a prescribed linear profile (rigid rotation). A real ambipolar profile is not linear, so its rotation shear would spread or move the resonance. Where the resonance sits for a real profile is the open question.
- Collisions are pitch scattering at fixed energy only, and the field model is the vacuum-like T-292 map.
- Windows end at 20 ms (+10 and +60 kV/m) and 5 ms (the others).
- The late-rate numbers are increments between snapshots, not a fitted asymptote.
- The resonance reading rests on frequency estimates (the rotation rate uses B = 5 T; the arcs are stronger). The run did not scan the field finely enough to map the resonance's width.

Driver `scripts/t306_efield.py` and scorer `scripts/t306_score.py`; the sealed T-293 kernel is unchanged. Tests are in `tests/test_t306_efield.py` (4).

Data:
- `findings/t306_efield.json` (SHA-256 `6fb7263c…e32a74`)
- `findings/t306_score.json` (late-window increments, `b8ae3ca4…5d17f`)

Per-unit rows and radii are in `logs/t306/units`.

Streams:
- Philox 2,932,000–2,932,999 (T-293 cases 20–29). The resolution pair at +60 kV/m shares one stream, so its two step sizes share noise.
- numpy seeds 2,934,000–2,934,099.

## 1. Checks

- **Regression.** T-293 unit Ep_0.1_T (2048 guiding centres, stream 2,930,310) rerun through this driver reproduces all six saved arrays bit for bit: radii, start radii, events, counters, kicks, status.
- **Resolution at +60 kV/m.** 0.10 against 0.05 m on the same starts and noise passes for D and T. The largest change at 5 ms is −0.004 ± 0.012 (D, on 0.170) and +0.010 ± 0.006 (T, on 0.223). No wall losses at either step size.
- **Every unit:**
  - B*∥ never left its range and g₃ never went bad.
  - Energy drift is ≤ 1.2 × 10⁻⁷ at Δt = 0.05 m. The exception is +120 kV/m, at ≤ 5.2 × 10⁻⁷: there the potential drop across the radius is 30 kV.
- **GPU time.** 1098 s active (18.3 min) against a 45-minute cap, with nothing cut. The plan estimate was 1131 s. Another 225 s, when the launcher had frozen this run for T-308 and T-307 jobs, were kept out of the cap.

## 2. Scale against field and window (stratified ⟨Δr²⟩/(2t), m²/s, Δt = 0.05 m, 4096 per species)

| Window | +10 D | +10 T | +30 D | +30 T | +60 D | +60 T | −60 D | −60 T | +120 D | +120 T |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 ms | 0.093 | 0.117 | 0.114 | 0.148 | 0.126 | 0.147 | 0.139 | 0.138 | 0.031 | 0.045 |
| 1 ms | 0.086 | 0.089 | 0.070 | 0.109 | 0.230 | 0.278 | 0.227 | 0.223 | 0.025 | 0.036 |
| 2 ms | 0.089 | 0.076 | 0.073 | 0.108 | 0.237 | 0.325 | 0.223 | 0.208 | 0.021 | 0.034 |
| 5 ms | 0.065 ± 0.005 | 0.060 ± 0.005 | 0.067 ± 0.002 | 0.093 ± 0.006 | 0.170 ± 0.012 | 0.223 ± 0.024 | 0.205 ± 0.019 | 0.156 ± 0.013 | 0.019 ± 0.001 | 0.033 ± 0.003 |
| 10 ms | 0.063 ± 0.008 | 0.060 ± 0.005 | | | 0.173 ± 0.011 | 0.176 ± 0.021 | | | | |
| 20 ms | **0.053 ± 0.004** | **0.061 ± 0.005** | | | **0.138 ± 0.008** | **0.135 ± 0.007** | | | | |

Late-window increments ⟨(r(t₂) − r(t₁))²⟩/(2(t₂ − t₁)) from the same particles (`t306_score.json`):

| Interval | +10 D | +10 T | +60 D | +60 T | Others, 2–5 ms (D, T) |
|---|---:|---:|---:|---:|---|
| 2–5 ms | 0.068 ± 0.007 | 0.059 ± 0.006 | 0.195 ± 0.016 | 0.275 ± 0.023 | +30: 0.070, 0.100; −60: 0.212, 0.232; +120: 0.021, 0.038 |
| 5–10 ms | 0.067 ± 0.009 | 0.069 ± 0.007 | 0.227 ± 0.021 | 0.225 ± 0.022 | — |
| 10–20 ms | 0.058 ± 0.005 | 0.067 ± 0.007 | 0.176 ± 0.019 | 0.172 ± 0.016 | — |
| 5–20 ms | 0.054 ± 0.003 | 0.068 ± 0.006 | 0.161 ± 0.011 | 0.144 ± 0.012 | — |

At +60 kV/m the cumulative value falls from its 1–2 ms peak (0.23–0.33) to 0.135–0.138 at 20 ms. The rate over 10–20 ms is still 0.17–0.18, and over 5–20 ms 0.14–0.16. Successive increments are anti-correlated, which is a bounded excursion riding on a steady rate. Neither measure points below 0.1 m²/s.

## 3. With and without the connector band; where the scale comes from

At zero field (T-293) the band (λ 0.2435–0.2565, 2.8% of ions) gave 46% of the 5 ms value. With a field it matters only at early windows and weak fields:

| Case | Band share at 0.25 / 1 / 5 / 20 ms | Value without the band at 5 ms (20 ms) |
|---|---|---|
| +10 D | 54% / 45% / 15% / 8% | 0.057 (0.051) |
| +10 T | 47% / 51% / 21% / 8% | 0.048 (0.057) |
| +30 D, T | 25%, 22% / 24%, 20% / 10%, 12% | 0.062, 0.085 |
| ±60 D, T | 2–7% at every window | within 5% of the full value |
| +120 D, T | 7–13% | 0.018, 0.031 |

At ±60 kV/m the passing stratum carries the scale:
- Its value at 5 ms is 0.58–0.69 (D) and 0.69–1.03 (T), against 0.3–0.4 for the band.
- With an 18% weight it gives 60–83% of the total.
- The near-threshold strata on either side run 0.17–0.44.

Connector kicks, lag-one correlation:

| Field | D | T |
|---|---:|---:|
| +10 kV/m | −0.48 | −0.44 |
| +30 kV/m | +0.18 | +0.38 |
| +60 kV/m | +0.61 | +0.45 |
| −60 kV/m | +0.50 | +0.24 |
| +120 kV/m | −0.39 | −0.16 |

## 4. Losses

| Case | Cross a, D | Cross a, T | Window | 1 m wall |
|---|---:|---:|---|---|
| +10 kV/m | 2.8% | 2.8% | 20 ms | none |
| +30 kV/m | 1.1% | 1.4% | 5 ms | none |
| +60 kV/m | 12.2% | 13.6% | 20 ms | none |
| +60 kV/m, 0.10 m step | 3.6% | 4.0% | 5 ms | none |
| −60 kV/m | 1.9% | 0.8% | 5 ms | none |
| +120 kV/m | 0.4% | 0.4% | 5 ms | none |

The outward field (+) pushes ions outward and the inward one holds them. That shows in the mean radial velocity, which is positive at +60 kV/m (0.2–3 m/s) and negative for T at −60 kV/m.

**Alphas at +60 kV/m, 1 ms:**
- Wall loss is 2.44 ± 0.04%, against 2.89 ± 0.07% at zero field (T-293).
- The loss is still the band: 78% of band births reach the wall, and 0.23% of the rest.
- The scale peaks at 86 m²/s at 0.2 ms, against 136 at zero field.
- Kick correlation is −0.72, against −0.95.

## 5. Tail diagnostics

For the cumulative blocks:
- The effective sample size of the weighted contributions is 72–840 (of 4096; the stratified weights alone cut it), and 95–233 at 5 ms and later.
- The largest single contribution is at most 5.7% of any block (+60 T at 10 ms), and mostly 1–4%.

For the late increments, the sample size is 76–182 and the largest contribution at most 6.3%. No block is carried by a few particles.

## 6. Forecast (chair, recorded before launch)

| Item | Result | Score |
|---|---|---|
| The scale falls roughly as 1/E between 10 and 60 kV/m | it rises: D(10)/D(60) = 0.38 (D), 0.27 (T) at 5 ms | MISS |
| 0.02–0.04 m²/s at ±60 kV/m | 0.17, 0.21 (D), 0.22, 0.16 (T) at 5 ms; 0.138, 0.135 at 20 ms | MISS |
| Flat in window to 20 ms | +10: flat from 5 ms (0.053–0.068), though 20 ms / 1 ms = 0.60–0.62 under the recorded rule; +60: a 1–2 ms peak, then 0.135–0.138 | MISS |
| Alphas unchanged | 2.44% against 2.89% (−0.45 pp, 5σ), small but resolved | MISS (narrow) |
| Breaking assumption: a resonance between E×B rotation and bounce or transit motion | the scale peaks near 60 kV/m, carried by passing ions, kicks positively correlated, frequencies match the half-turn condition | occurred |
| Threshold: above 0.1 m²/s at 60 kV/m and 20 ms parks the layout; below 0.045 clears thermal ions | 0.138 (D), 0.135 (T) at 20 ms; late rate 0.17–0.18 | **parks this layout** by the recorded rule |

The outcome turns on where a real field sits relative to the resonance. With rigid rotation, 120 kV/m gives 0.02–0.04 and 10 kV/m gives 0.05–0.07.

## 7. What would change the picture

Two things decide whether the resonance is a property of this layout or only of a linear profile:
- a self-consistent or at least sheared radial-field profile;
- a finer field scan (for example 40–90 kV/m) with the transit and rotation frequencies resolved per orbit.

The same driver can run either. The field profile enters only through `phi` in the sealed kernel, so a non-linear profile needs a kernel change and is not a driver option.
