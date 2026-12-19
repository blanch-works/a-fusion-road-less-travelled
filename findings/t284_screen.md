# T-284 · Can any assumed end-cell population hold the raised plug?

**PRELIMINARY: a screen of assumed populations, not an equilibrium.**

## In plain words

The question was whether any assumed mix of electrons and sloshing ions can support a 157.5 or 180 kV plug with the −30 kV dip. Each mix had to hold consistently in charge, pressure and orbits, and its support power had to fit the budget.

**What is rejected, and by which constraint:**

- **Every flat-flank case, R_p = 0.3.** Here the plug peak sits at the barrier field, so nothing can turn on that flank: neither a sloshing beam nor hot barrier electrons. All 288 of these rows fail on orbits (beam and turning).
- **Every MARS-ratio case, R_p = 0.39.** This field and charge check fails in all 288 rows:
  - Hot barrier electrons at 820 keV need a field ratio of at least 1.354 (157.5 kV) or 1.400 (180 kV) to turn, against the 1.30 available.
  - Without hot electrons, every row fails on pressure or on too small a parallel spread.
- **The full on-ray normalisation of the warm plug electrons**, filled at the dip amplitude e⁻¹, at 5 T centre. Peak pressure at 120 keV is 11.5 MPa (157.5 kV) and 13.1 MPa (180 kV), against 6.85 MPa of vacuum field pressure. Every full on-ray row fails on pressure at 5 T. At 10 T most fail on pressure, turning or a spread below 1 keV, but 4 full rows pass. 18 clipped on-ray rows also pass, at either field. All 22 on-ray rows that pass absorb 220 to 2,400 MW, mostly above the whole 300 MW heating input.
- **Warm electrons at 60 keV.** Kinematically possible, but the support scales to 440–1,070 MW in every row.

**What survives, and on what condition.** Only the mixed R_p = 0.83 geometry survives, at both voltages and both field levels.
- The plug's warm electrons need the integrated normalisation (0.0333 n₀ at the dip) and T_ep of 120 or 240 keV.
- **61 rows** pass charge, pressure and turning. Their support power fits inside the worst-branch room with no useful return at all. That room is 65 MW (157.5 kV) and 135 MW (180 kV) after 40 MW; in the worst branch φ = 1, helium leaves at (1+2x)T, and p is 2 SE high.
- The survivors rest on these conditions:
  - **The pump is borrowed.** The mixed geometry imports the flat-cell T-282 pump into the R_p = 0.83 field. A matched pump has not been computed. The risk is small: T-282 found 98% of the pump weight below W/T = 113/30 and a frozen-scatterer change of only 1.0–1.6% between 113 and 180 kV, so moving the plug test from 0.3 to 0.83 of the central field should move the pump rate by well under 1% (Astra desk estimate 0.2%; not run).
  - **The normalisation decides.** The integrated normalisation is a choice the screen cannot justify. The on-ray normalisation fails or costs hundreds of MW.
  - **Beam residence.** The sloshing beam must stay at least U_s/(room − support), which is 0.06 to 43 s across the survivors. No beam lifetime has been established.
  - **Radial loss is zero.** It is set to zero and is unchecked.
  - **The scale is borrowed too.** The support power comes from the MARS-scaled collisional transfer. The note's own volume exchange (27–39 MW) and thin cyclotron radiation (18–113 MW at the peak) are reported as magnitude checks, not added.

**Why the room is larger than the note assumed.** T-282's pump rate (0.0764 s⁻¹ at 157.5 kV and 0.0763 s⁻¹ at 180 kV) replaces T-280's rising one (0.081 and 0.101 s⁻¹). Under the decision branch, the margin after 40 MW at deposition f_g for (φ = 1, nominal p, 1.5T pump convention) becomes:

| Point | Margin after 40 MW |
|---|---|
| 157.5 kV, R_p 0.3 | −15.8 MW |
| 180 kV, R_p 0.3 | +82.9 MW |
| 157.5 kV, R_p 0.83 | +36.5 MW |
| 180 kV, R_p 0.83 | +110.0 MW |

The note's §6 had −39.6, −43.2, +12.6 and −16.5 MW for these.

## Acceptance checks (all passed before writing)

| Check | Result |
|---|---|
| Flat passing fuel f_pass at 113/157.5/180 kV against T-280 (2×10⁻⁴ rel) | 3.7, 3.4, 3.4 ×10⁻⁵ |
| T-282 f_pass = f − 0.075 p against T-280 f_pass | equal to 3×10⁻¹⁶ |
| All-reflected quadrature against the erfcx closed form (10⁻⁷) | 1.2×10⁻¹⁶ |
| d = 0: ion and electron reflected densities = 1 − √0.94 | 2×10⁻¹⁷, 0 |
| f_trapped/(7.5 × 0.010) = p (10⁻⁶), T-282 and T-280 | ≤ 4×10⁻¹⁶ (see deviations) |
| F = 1 with caps removed; C₀ = C₁ = 1 with both escape energies infinite | 1×10⁻¹⁶ |
| P_V = 0 at λ = 1; gross radiation × 4 on doubling B | exact |
| T-282 saved margins, every row and deposition (0.01 MW) | 3×10⁻¹³ MW |
| T-280 saved 80% margins (0.01 MW) | 2×10⁻¹³ MW |
| Note §6 room table with T-280 p (0.2 MW) | 0.07 MW |
| Direct deposition f_g against the §6 linear interpolation | 2×10⁻¹³ MW |
| Tight quadrature rerun (10⁻¹³ against 10⁻¹¹): densities (10⁻⁶ n₀) and MW (0.05) | 4×10⁻¹⁵ n₀, 6×10⁻¹¹ MW |

Hand numbers of the note are reproduced in the tests:
- f_e,conn 0.0333 and mean incident energy 1.52 T.
- Convexity floor 0.0266 and f_i,both 0.0212.
- Cohen ratios 9.54 and 11.51, and Eq. 26 33.1 and 47.7.
- Beam floors 219 and 246 keV; hot turning ratios 1.354 and 1.400.
- F ≈ 0.022 and 0.020; P_V ≈ 35 MW.

## Dip charge (both voltages)

| | 157.5 kV | 180 kV |
|---|---|---|
| Fuel at b, T-282 (f_pass + 0.075 p) | 0.02675 n₀ | 0.02684 n₀ |
| Connected electrons, elastic return | 0.03326 n₀ | 0.03326 n₀ |
| Convexity floor (weaker test) | 0.02656 n₀ | 0.02656 n₀ |
| Passing fuel at b recomputed for R_p = 0.83 | 0.021066 (flat 0.021023) | 0.021138 (flat 0.021114) |

Bare fuel is short of elastic charge balance by about 0.0065 n₀ at each voltage. It passes the weaker convexity test by only 0.0002 n₀. Because the sloshing requirement at b stays positive in every row, charge never rejects a row. It sets the beam density instead.

## Headline rows: Cohen ν = ½, integrated normalisation, T_ep = 120 keV, R_p = 0.83

Densities are in n₀ and powers are MW for both ends. "Support" is the collisional MARS-scaled ECRH (peak + barrier). The bracketed value uses the radiative barrier transfer, the other branch. Room is 104.3 / 65.4 MW at 157.5 kV and 177.0 / 134.7 MW at 180 kV (decision / worst branch).

| kV | Centre field | Hot at b | Warm pop. | Warm n at p | n_s,b | n_s,p | Compression | E_∥,p,eff keV | Peak MPa (vacuum) | Support MW | Passes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 157.5 | 5 T | 0 | full | 0.317 | 0.0065 | 0.340 | 52.6 | 1.03 | 1.09 (6.85) | 29.4 | yes, survives |
| 157.5 | 5 T | 0 | clipped | 0.239 | 0.0065 | 0.262 | 40.5 | 1.73 | 0.76 | 16.6 | yes, survives |
| 157.5 | 5 T | 0.02 | full | 0.317 | 0.0265 | 0.340 | 12.9 | 17.2 | 1.09 | 37.9 (48.6) | yes, survives |
| 157.5 | 5 T | 0.02 | clipped | 0.239 | 0.0265 | 0.262 | 9.9 | 29.0 | 0.76 | 25.2 (35.9) | yes, survives |
| 157.5 | 10 T | 0.02 | clipped | 0.239 | 0.0265 | 0.262 | 9.9 | 29.0 | 0.76 (27.4) | 25.2 (93.5) | yes; radiative branch exceeds worst room |
| 180 | 5 T | 0 | full | 0.383 | 0.0064 | 0.406 | 63.4 | 0.72 | 1.23 | 42.7 | no: spread below 1 keV |
| 180 | 5 T | 0 | clipped | 0.306 | 0.0064 | 0.328 | 51.3 | 1.10 | 0.91 | 27.2 | yes, survives |
| 180 | 5 T | 0.02 | full | 0.383 | 0.0264 | 0.406 | 15.4 | 12.3 | 1.23 | 51.2 (61.9) | yes, survives |
| 180 | 5 T | 0.02 | clipped | 0.306 | 0.0264 | 0.328 | 12.4 | 18.8 | 0.91 | 35.8 (46.4) | yes, survives |
| 180 | 10 T | 0.02 | clipped | 0.306 | 0.0264 | 0.328 | 12.4 | 18.8 | 0.91 (27.4) | 35.8 (104.1) | yes, survives |
| 180 | 10 T | 0.05 | clipped | 0.306 | 0.0564 | 0.328 | 5.8 | 85.6 | 0.91 | 60.6 (219.4) | yes; radiative branch exceeds worst room |

The 475 keV beam needs these values at b:

| | 157.5 kV | 180 kV |
|---|---|---|
| Pitch θ_b | 27.9° | 26.7° |
| Floor | 219 keV | 246 keV |
| E_∥,b | 371 keV | 379 keV |

Stored beam energy is 13–36 MJ for these rows.

The full table (864 rows) is in [t284_screen.json](t284_screen.json). The row keys are kV, R_p, centre field, T_ep, Cohen ratio (ν = ½ or Eq. 26), normalisation (integrated or on-ray), hot density at b (0, 0.02, 0.05) and warm population (full or clipped). Each row gives:
- the residuals, beam floor, pitch, compression and effective spread;
- the pressures with their vacuum limits, the depressed field ratio and the hot-electron turning test;
- F, P_V and thin radiation by zone;
- the three ECRH scales and stored beam energy;
- room, required return, minimum beam residence and maximum photon escape fraction.

## Budget room (MW after 40, at deposition f_g; T-282 pump; T-280 direct lifetimes and exit energies)

| Point | f_g / P_H | After 40, φ = 1, p | Measured pumped energy | Alpha/ash at 45 keV / (1+2x)T | Room (= M_allow): decision / worst / best |
|---|---|---|---|---|---|
| 157.5, R_p 0.3 | 0.7846 / 0.616 | −15.8 | +18.6 | +9.2 / −22.3 | 52.0 / 13.7 / 112.6 |
| 180, R_p 0.3 | 0.7861 / 0.632 | +82.9 | +17.9 | +9.1 / −28.0 | 149.9 / 108.3 / 209.3 |
| 157.5, R_p 0.83 mixed | 0.7856 / 0.626 | +36.5 | +18.6 | +9.2 / −22.9 | 104.3 / 65.4 / 165.5 |
| 180, R_p 0.83 mixed | 0.7873 / 0.643 | +110.0 | +17.9 | +9.0 / −28.8 | 177.0 / 134.7 / 236.6 |

Room = 40 + margin after 40 at deposition f_g (1.5T pump convention) + measured pumped energy + corrected alpha/ash proxy, with P_radial = 0.
- **Decision branch:** φ = 1, nominal p, helium out at 45 keV.
- **Worst:** φ = 1, (1+2x)T, p + 2 SE.
- **Best:** φ = 0, 45 keV, p − 2 SE.

## Forecasts

| Item | Result | |
|---|---|---|
| Astra: bare part-E fuel short of charge balance under elastic return at each voltage | 0.02675 / 0.02684 against 0.03326 n₀ | HIT |
| Astra: both repairs pass the weaker convexity test at the dip | 0.02675 / 0.02684 against 0.02656 n₀ | HIT |
| Astra: 120 keV integrated proxy, 0.02 hot, R_p 0.83: spreads of order 10–20 keV or wider after clipping, order 1 keV without hot charge | full 17.2 / 12.3 keV, clipped 29.0 / 18.8; without hot 1.03 / 0.72 keV | HIT |
| Astra: full on-ray normalisation gives 11–13 MPa against 6.85 at 5 T and fails | 11.5 / 13.1 MPa, fails | MISS (narrow: 180 kV is 0.1 MPa above 13) |
| Astra: no fixed 40 MW prediction survives all branches | 61 rows survive all budget and transfer branches at zero return | HIT (chair's ruling: no single support figure holds across the admissible branches, 25 to 51 MW on the headline rows against 440 to 1,070 MW at 60 keV; rows fitting inside 40 MW do not make 40 MW a prediction) |
| Fable: the full proxy fails pressure at 5 T | fails at both voltages | HIT |
| Fable: at least one clipped row at 180 kV, R_p 0.83, 10 T passes charge, pressure and turning, with required useful return 20–50% | 17 such rows pass; two need 45% and 49% | HIT on the letter, not supported in spirit (chair's ruling) |

**Scoring rules, set here because the forecasts were loose:**
- **Astra item 3.**
  - With 0.02 hot: the full row must lie in 5–40 keV, and the clipped row at least as wide.
  - Without hot: the full row must lie in 0.3–3 keV.
  - Kinematic admission requires positive residuals, the beam floor and a valid pitch.
- **Astra item 5.**
  - A row survives if it passes charge, pressure, turning and a 1 keV spread, and if its support fits the worst-branch room under both barrier transfers with no return.
  - The budget branches are φ, the helium exit and p ± 2 SE. Assumed populations are not branches.
  - The survivors stay conditional on beam residence, photon escape, radial loss and a matched pump. The machine score in the JSON uses this row-wise rule (61 survivors). The chair ruled the item a HIT: the claim is that no single support figure holds across the admissible branches.
- **Fable item 2.**
  - The two rows needing 45% and 49% use the on-ray normalisation at 240 keV. They absorb 322 and 347 MW, above the 300 MW limit on total heating.
  - The cheaper integrated rows at the same point need no return.
  - The chair recorded it as a HIT on the letter, not supported in spirit.

## Choices where the specification was ambiguous

- **Pump inputs come from T-282, as the chair instructed.** T-280 supplies only the direct lifetimes, exit energies and budget function.
  - T-282 derives its trapped-to-passing ratio from p, so the f_trapped/(7.5 × 0.010) = p identity holds by construction (4×10⁻¹⁶). It is not an independent check.
  - The same identity on T-280's archived drain also holds exactly.
  - The "saved 80% margins" check was done against every T-282 budget row, and separately against T-280's rows.
- **Margins are evaluated directly at deposition f_g,** not by the §6 linear interpolation. The two agree to 2×10⁻¹³ MW because the budget is linear in deposition.
- **R_e in Cohen Eq. 26 is B_b/B_peak.** The note's table header "R_e = 0.3/0.83" reproduces its 33.1 and 47.7 only as that ratio.
- **Dip fuel at R_p = 0.83** is the recomputed passing fuel plus the flat archived T-282 trapped fuel (flagged). The residual with the flat total is also stored (`n_s_b_flat_fuel`).
- **Clipped rows use the local warm density** (C₀ n_t) in the exchange, radiation and ECRH scatterer terms.
- **Support power is the collisional MARS-scaled ECRH,** peak plus barrier. The radiative barrier transfer is a separate branch and is never added to it.
  - Beam power is not priced. It enters as stored energy U_s and a minimum residence U_s/(room − support), with the whole beam unreturned.
  - The maximum photon escape fraction uses zero other non-radiative costs.
  - The volume exchange P_V and thin radiation are reported, not added.
- **A row counts as kinematically admitted** when E_∥,p,eff ≥ 1 keV, the smallest illustrative spread. The admitted spreads of 1, 5 and 20 keV are listed per row.
- **Thin radiation is isotropic.** Multiply the barrier value by 1.5 for a perpendicular ring.
- **The script is longer than the note's 135–149 line target** (about 420 lines). The extra length is the acceptance block, the tight-quadrature rerun and the per-row record.

## Not checked

- A matched R_p = 0.83 pump.
- Radial loss.
- Beam lifetime and capture.
- Photon escape.
- A self-consistent electron distribution through choke, dip, peak and outer mirror.
- The outer saddle (−200 kV, R_out 6) is a sensitivity only.
- Relativistic warm electrons.
- Force balance beyond the long-column field-depression estimate.

As the note says, the normalisation decides these rows. The next piece of physics is a two-sided electron distribution, not more digits here.

## Cost and records

The script ran in about 2 s on the CPU slot through the launcher, plus 2.5 s for tests. Files:
- [Script](../scripts/t284_screen.py)
- [Tests](../tests/test_t284_screen.py)
- [Data](t284_screen.json), archived with SHA-256 readback.
- [Specification](../notes/t281_plug_support.md) §8.
