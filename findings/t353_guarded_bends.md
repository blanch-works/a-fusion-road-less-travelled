# T-353 · Guarded, deliberately empty bends, and the transit-phase ash maps on B5 and C3

**In plain words.** No to both. On the T-312 return, an empty bend would centre the legs at 15 T, but the plasma fills the bend on its own. The pressure-weighted proxy for keeping it empty gives 0.3–0.8 TW, against a budget of 100 MW. On the T-292 figure-eight the legs fail to centre even with the bend completely empty. The bend's own drift does empty it about halfway, but that drains 4.5–8.6 GW.

The transit-phase ash maps on B5 (the T-312 return) and C3 (weak ripple 1.3 and 1.5) behave as T-344 did: diffusion rises with energy above a cut-off, so there is no window. Helium is lost above the 0.15–0.60 MeV band, before it has given up its heat. Part 2 (the A2 orbit map on the GPU) was not earned and was not run.

Driver [t353_guarded_bends.py](../scripts/t353_guarded_bends.py) (CPU only; it imports t292, t312, t318, t344, t347 and t276 unchanged). [Tests](../tests/test_t353_guarded_bends.py): 11 pass. Run times: Part 1 48 s, Part 3 139 s, inside the 8 and 3 CPU-minute caps. Data: [t353_guarded_bends.json](t353_guarded_bends.json). Its Part 1 power scans are thinned to every 8th row; the full driver-written file (sha256 2d6bb146…) is archived separately.

## 1. Gates

| Gate | Result |
|---|---|
| T-318 0.256 a at u = 1 on the original arcs | 0.25598537049522607: module, archive and the generic string agree bitwise. PASS |
| The desk's 0.094 / 0.102 a at 12 / 10 T (T-318 β, three arcs, F(12/B)^1.5) | 0.09354 / 0.10191 (−0.5% / −0.1%). PASS. The hand formula agrees to 5e-6. 15 T gives 0.0847, 7.5 T 0.1171 |
| 3 GW normalisation | V₀ 398.445 m³ and lead peak density 5.9408e19 m⁻³ recovered exactly |
| F against pitch quadrature | ≤ 4e-10 |
| Parallel force balance (CGL) of the truncated population | relative residual 1.1–1.2e-6 |
| Pocket solver | exact even power series to 7e-7 to 1.1e-5; particle conservation ≤ 3e-11; halving the grid moves u by ≤ 3.5e-6 |
| Helium pitch-scattering rate against t344 | 1.0000000000000007 |

## 2. Part 1 · Guarded bends (G · 07)

**Set-up.**
- Guards are 25 T on 2 m straight plateaus. Each guard has an 8 m up-ramp before it and a 6 m down-ramp into the bend; the bend is flat at B_bend.
- The flux radius at the bend is recomputed from flux conservation: 1.04 / 0.90 / 0.822 / 0.735 m on T-312 (3 T leg, a = 1.644 m) and 0.412 / 0.357 / 0.325 / 0.291 m on T-292 (T-347 profile, a_leg 0.651 m).
- The curvature drive is weighted by F + u(1 − F), with F = 1 − (3q + q³)/4 and q = √(1 − B_bend/25).
- β is re-derived from the 3 GW normalisation at each row's density fraction.
- Both current moments are carried: passing and trapped. Each is closed against its own divergence. The per-return current jump and the periodic solvability are reported.
- The pocket's refill u comes from a bounce-averaged Lorentz equation in the bend pitch with D, T and e baths. It has one of two sinks: an adjustable sink, or the natural bounce-averaged curvature drift (T-292 only). The exhaust is charge-matched (Γ_e = Γ_D + Γ_T).

**The two hosts differ structurally.**
- The T-312 return turns through zero net angle per return (K = ∫κ ds = 0). Its bend-trapped orbits are therefore drift-closed, and nothing removes them: the plasma fills the pocket completely (u = 1).
- The T-292 connector turns through π + 2α (K = 3.417). Trapped ions there drift out in 1.0–1.6 ms, which empties the pocket about halfway.

### T-312 return (K = 0)

| | 7.5 T | 10 T | 12 T | 15 T |
|---|---|---|---|---|
| offset/a, bend empty (u = 0) | 0.131 | 0.113 | 0.104 | **0.094** |
| offset/a at u = 0.04 | 0.148 | 0.124 | 0.111 | 0.098 |
| offset/a at the refill the plasma produces (u = 1) | 0.504 | 0.338 | 0.261 | 0.190 |
| u after removing 100 MW (charge-matched) | 0.955 | 0.952 | 0.951 | 0.952 |
| offset/a at 100 MW | 0.492 | 0.329 | 0.255 | 0.186 |
| pressure-weighted power proxy for 0.1 a | unreachable (min 0.145 at 1.1–1.3 TW) | unreachable (0.123) | unreachable (0.111) | 779 GW full collision density, 286 GW passing-only density |

**Closure.**
- Trapped and passing residuals are ≤ 1e-16.
- The per-return current jump is zero, so the periodic problem is solvable at every u.

**What sets the price.** The 286 and 779 GW estimates mix number-weighted density refill with energy-weighted refill in the volume calculation. Both proxies exceed the allowance by thousands of times. A consistent reprice has not been run. With the exhaust charge-matched, the pocket fills with electrons first (u_e = 0.9992 at 100 MW). If electrons could be drained at no cost (an ions-only bound), 15 T would still need 4.5 GW with full collision density and 1.65 GW with passing-only density. Even then, 100 MW leaves the offset at 0.175 / 0.156 a.

**Thermal fuel loss into the pocket.**
- At 100 MW the ion part is about 49 MW. That corresponds to τ_p 17.6 s and τ_E 20.7 s, against the 3.45 s required (W 2.07 GJ, 600 MW alpha). This loss is harmless, but it buys nothing.
- At the 15 T, 0.1 a point: τ_E 2.7 ms and τ_p 1.4 ms, against 3.45 s.
- Passing-side depletion is ≈ 0.25%.

### T-292 centreline (T-347 profile, K = 3.417)

| | 7.5 T | 10 T | 12 T | 15 T |
|---|---|---|---|---|
| offset/a, bend empty | 0.618 | 0.537 | 0.492 | 0.444 |
| offset/a at u = 1 | 2.41 | 1.61 | 1.24 | 0.90 |
| natural refill u (curvature-drift sink) | 0.470 | 0.487 | 0.501 | 0.524 |
| u_D, u_e there | 0.064, 0.88 | 0.084, 0.90 | 0.10, 0.91 | 0.13, 0.93 |
| offset/a at the natural refill | 1.55 | 1.10 | 0.89 | 0.70 |
| enthalpy drained at the natural refill (ion part) | 8.6 GW (3.3) | 6.7 GW (2.55) | 5.6 GW (2.15) | 4.5 GW (1.7) |
| trapped closure residual at the natural refill | 0.40 | 0.34 | 0.30 | 0.24 |
| offset/a at 100 MW (u 0.92–0.93) | 2.30 | 1.54 | 1.19 | 0.87 |
| the same, scaled to T-318's β | 0.80 | 0.52 | 0.40 | 0.29 |

**Results on this host.**
- 0.1 a is never reached; the minimum offsets over all powers are 0.90 / 0.72 / 0.63 / 0.54.
- At the natural refill, τ_E is 0.063–0.12 s and τ_p 0.068–0.135 s, against 0.91 s required.
- Passing-side depletion is ≤ 1.6%.
- The anisotropy proxy F is adequate: offsets from the curvature-weighted refill and from the density refill differ by ≤ 0.026 a.

### Alpha side (T-292 centreline, from T-347; 12 T interpolated and flagged)

| | 7.5 T | 10 T | 12 T | 15 T |
|---|---|---|---|---|
| T-347 retained | 67.65 | 72.36 | 74.89 | 78.70 |
| bend empty of births, additive | 86.92 | 86.67 | 86.78 | 86.95 |
| bend empty of births, renormalised | 83.80 | 84.45 | 84.98 | 85.77 |
| births weighted by pocket density² at the natural refill | 78.19 | 79.72 | 80.63 | 82.22 |
| T-347 split probability | 0.214 | 0.159 | — | 0.094 |

- The desk's "about 87% at 15 T" reproduces as 86.95 (additive).
- At the refill the drift actually leaves, retention is 78–82%: still below 85%, and below the open mirror's 84.9–87.9%.

### Part 1 verdict

No row meets the mark (offset ≤ 0.1 a, both residuals ≤ 1%, ≤ 100 MW). The only centring row is T-312 at 15 T, and only with the bend held at u ≲ 0.04, which costs 0.3–0.8 TW. Part 2 (A2 orbit map, 30 GPU minutes) is not earned and was not run.

## 3. Part 3 · Transit-phase kick maps (G · 14)

**Model.**
- The per-pass kick is C = (v/2Ω_leg) Σ κ (1 + ξ_s²)/(√b ξ_s) e^{−iΩ t(s)} ds. It is averaged over both directions and summed over the passing pitches, with Ω = E_r/(a B_leg) (rigid rotation, or an r⁴ profile for shear).
- The diffusion coefficient follows from summing successive passes: D(ξ) = |C|²/(4T) × sinh γ/(cosh γ − cos ΩT), with the decorrelation γ = γ₀ + ν(1 − ξ²) T (k dτ/dξ)²/2. Harmonics m = 1–3 enter through ΩT = 2πm.
- The slowing-down convolution uses t344.
- The C3 hosts are the T-292 circuit with b → b^(ln r / ln 4) (r = 1.3, 1.5). B5 is the T-312 axis.

**Calibration against T-344 first (on T-292).**
- Helium: A_He 0.139, γ₀ 0.234 and a flat background 0.026 m²/s were fitted to T-344's 140 kV/m curve (RMS log error 0.33).
- Checks: 0.44 at 120 kV/m and 0.32 at 160 kV/m. The sheared (r⁴) 140 kV/m case is under-predicted 2–3× (RMS log error 1.13).
- One amplitude cannot fit both species. T-306's resonant +60 kV/m tritium value needs A_fuel = 1.12, 8× A_He. With A_fuel the model gives 0.195 m²/s for deuterium at +120 kV/m, against T-306's 0.0193. With A_He the 120–160 kV/m troughs land on T-344's 20 ms values: D 0.013–0.024 against 0.025–0.028, T 0.007–0.019 against 0.022–0.025.
- So the model's resonance contrast is about 8× too low. Fuel is therefore quoted as a bracket: A_He plus background (lower) and A_fuel (upper).
- The T-292 control gives 1.1–2.5% of helium leaving in band, against T-344's 2.1–3.0%.

**Resonance positions** (full speed, ΩT = 2πm).
- C3: m = 1 helium lies at 0.106 / 0.153 / 0.208 / 0.272 / 0.425 / 0.665 / 0.957 MeV for 100 / 120 / 140 / 160 / 200 / 250 / 300 kV/m. Seat C's 140 kV/m "≈ 215 keV" coincidence reproduces (0.208 MeV).
- B5: m = 1 helium lies at 0.080–0.719 MeV over 100–300 kV/m.
- Deuterium m = 2 and m = 3 sit at 10–120 keV and 4–54 keV across the scan. Seat B's warning that thermal D lands on the second harmonic reproduces near 170 kV/m.
- The coincidence is there, but by the row's own rule it earns nothing.

**Results** (rigid / r⁴ shear; all 7 fields 100–300 kV/m; t344 background with and without):

| Host | He leaving at 0.15–0.60 MeV | He leaving above 0.60 MeV | heat retained | D(2 MeV)/D(band max) | fuel D, T, lower bracket (m²/s) | fuel, upper bracket | B5: wall time at 0.2–0.8 MeV |
|---|---|---|---|---|---|---|---|
| C3 1.3 | 0.000 / 0.000 | 1.00 | 0.7–2.6% / 2.4–7.3% | 3.3–46 (≥ 2.6 at every γ₀) | 0.08–0.27 / 0.14–0.24 | 0.6–2.1 | — |
| C3 1.5 | 0.000 / ≤ 0.001 | 1.00 | 1.0–4.6% / 3.8–11% | 3.0–55 (≥ 2.5) | 0.06–0.20 / 0.095–0.18 | 0.4–1.6 | — |
| B5 | 0.000–0.009 / 0.009–0.020 | 0.92–1.00 / 0.61–0.92 | 7–28% / 28–58% | 3.0–12 (≥ 2.75) | D 0.041–0.053, T 0.052–0.076 / D 0.020–0.037, T 0.030–0.047 | 0.11–0.53 | 0.5–7.5 s / 1.6–19 s against < 50 ms |
| T-292 control (120–160) | 0.011–0.025 / 0.012–0.021 | 0.80–0.94 / 0.52–0.57 | 27–42% / 60–64% | 2.1–4.6 (≥ 1.7) | 0.018–0.033 | 0.06–0.20 | — |

**Verdicts.**
- **C3 fails every term.** It sends 0% of helium out in the band against ≥ 75%, keeps ≤ 11% of the heat against ≥ 85%, and lets fuel through at 0.06–0.27 m²/s against 0.04 even on the lower bracket. A weaker ripple widens the passing range, so the kick reaches more alphas at high energy and they are lost early.
- **B5 fails on the wall time (0.5–19 s against < 50 ms).**
  - Fuel straddles the mark. On the lower bracket, the r⁴ profile keeps D and T ≤ 0.047 and rigid rotation gives T up to 0.076. On the upper bracket every row is above 0.10, the hard fail.
  - The fuel question is left open by the 8× calibration gap. It is not needed for the verdict.
- **No window on any host.** D(2 MeV) exceeds the band maximum by ≥ 1.7× on every host, field and profile, at every γ₀ tried (WINDOW_DROP 3 required). The response is a high-pass: passing alphas near the trapped boundary have arbitrarily long transit times, so some always resonate at any energy above threshold. This is T-344's lower cut-off.
- No changed map passes, so no new GPU sieve run is earned. The t314 pilot (needed only on a surviving host) is not earned either.

## 4. Kill-round numbers checked

**Verdict row 07.**

| Number | Checked against | Result |
|---|---|---|
| F 0.365 / 0.303 | F_of(q) | Reproduced: 0.3654 / 0.3029 |
| 0.094 / 0.102 a | gates above | Reproduced |
| "At 12 T only 4% refill is affordable" | T-318's β | Reproduced, u = 0.040 |
| The same, with the normalisation recomputed as the row asks | Part 1 table | Fails: 12 T is at 0.104 a even empty |
| D1's 0.36 m bend radius against 0.90 m for a 1.644 m, 3 T leg | flux radius at 10 T | Reproduced: 0.357 / 0.90 m |

**Seat A.**
- The minimum passing pitch cosine of 0.721 at 12 T reproduces as √(1 − 12/25) = 0.721.
- The 27.9% isotropic density share reproduces (1 − q).
- "Electron pressure or collisional refill probably stuffs the bend" is confirmed. Under charge matching, electrons fill the pocket first. On the return, nothing empties it.

**Seat C rank 3.** The 140 kV/m resonance at ≈ 215 keV reproduces as 0.208 MeV. "D_He ~ 20–50 m²/s, τ_ash 10–50 ms across the band" fails: band D is 0.4–4.5 m²/s on C3, and almost no helium survives to the band.

**Seat B §5.** "Helium removed 66–76%, retention 78–82%" fails: B5 sends 0.2–2% out in the band and keeps 7–58% of the heat.

## 5. What this does not show

**Part 1.**
- The thin-string centring is T-318's model with a weighted drive. Finite-β equilibrium in the bend is not solved.
- The pocket is a flat bend between two 6 m ramps; other ramp lengths were not tried.
- The baths are frozen at 30 keV.
- The natural sink is the bounce-averaged curvature drift over 0.849 a_leg; there is no radial electric field in the pocket.
- The charge-matched exhaust is one choice of electron sink. An ions-only bound is quoted beside it.

**Part 3.**
- The transit map is a reduced resonance model, not followed orbits.
- Its contrast is about 8× too low against T-306, and shear is under-predicted 2–3×, so fuel stays a bracket.
- The helium verdict does not hang on either limit. Helium leaves above the band at every γ₀ and amplitude, because the response is a high-pass.
- C3 is modelled as the T-292 circuit with a reduced mirror ratio, not as a designed weak-ripple machine.
