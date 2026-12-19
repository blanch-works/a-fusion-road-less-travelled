# T-346 · Phaedrus-style RF radial anchor: can an ion-cyclotron standing wave hold the flute in a hot D–T mirror?

**Only the falling-envelope rows still restore, at external Q ≥ 1.3×10⁶.** Counting the electron force (T-349 stage 0) withdraws all 106 rising-envelope passes. B4 as specified summed the ponderomotive potential over D and T only. On the mostly-E₋ fast wave the electron displacement term e(|E₊|² − |E₋|²)/(4Bω) does not cancel, and it reverses the force on every one of those 106 rows.
- Overlap on those rows, in units e E₀²/(4B₀ω): ion-only +0.50 to +17.8; all-species −18.5 to −0.43.
- **Falling envelopes between Ω_T and Ω_D now restore.** All 28 surviving falling-envelope rows (g = 1 − x^s, q 0.857–0.95) gain a restoring all-species overlap (+0.10 to +20).
- **18 of them pass B5**, all at k∥ 0.05 and 0.2: closed 13 (10 on both field models), open 5 (all sharp f). [T-387 B](t387_review5_checks.md) aligned adjacent eigenvector phases before interpolation. All 18 identities survive. A sign-flipped unaligned control introduced six false passes. Refinement gates cover field squared and real power only.
  - All are conditional on a prescribed envelope.
  - None reaches ≤ 100 MW at Q_ext 10⁶; the best needs 126 MW there.
- **Best closed row:** sharp f, g = 1 − x³², q = 0.95, k∥ 0.05.
  - E₀ 0.18 MV/m, quiver 0.059.
  - Slip 8.3 MW; absorption zero.
  - ωU = 118 TW (U ≈ 0.86 MJ at 21.7 MHz), so Q_ext ≥ 1,284,284 for 100 MW and 4.0×10⁵ for 300 MW.
- **Best smooth-profile row:** closed 1 − x⁴, 1 − x³², q 0.95. E₀ 0.45 MV/m, quiver 0.15, slip 27 MW, ωU 498 TW, Q_ext ≥ 6.8×10⁶.
- **Best open row:** sharp, 1 − x³², q 0.95. Slip 16 MW, ωU 298 TW, Q_ext ≥ 3.6×10⁶ for 100 MW and 1.05×10⁶ for 300 MW.
- At k∥ ≥ 1 no row passes: electron absorption is 0.27–121 GW.

**Plain words.**
- **The force exists in the cold ruler.**
  - The hand numbers of §B reproduce. At q = 1.005 the deuterium quiver is 4.7 Mm/s against a thermal speed of 1.70, so that wave breaks the linear ordering.
  - Steep envelopes (g = x^s with s 16–32) cut the field needed by the overlap factor. 135 of 416 rows then pass the quiver and excursion cuts, with cold D–T slip from 0.01 to 500 MW.
  - The cold ruler's linear polarisation lets the electron term cancel, to 8×10⁻⁴ of the ion term.
- **The propagating wave is elliptical, mostly E₋, and that decides the sign.**
  1. **Ion force.** With the true eigenvector the ion-only overlap reverses on the falling-envelope rows (ratio −0.09 to −0.57) and keeps its sign on the rising ones.
  2. **Electron force.** The electron term is −e(1 − 2w₊)|E⊥|²/(4Bω) per particle, with w₊ = |E₊|²/|E⊥|² only 0.001–0.09 at the edge. It outweighs the ion term and flips both families.
     - Cold core coefficient C_ions → C_all: +0.56 → −0.39 at q 0.75, +0.47 → −0.52 at 1.1, +0.41 → −0.42 at 1.6.
     - After the flip, only the falling envelopes restore.
- **Absorption only matters at k∥ ≥ 1.**
  - At k∥ = 1 the fields lose 0.27–0.30 GW to 24 keV electrons on the closed host and 2.3 GW on the open host (transit-time and Landau damping).
  - At k∥ = 10 and 20 the losses rise to 10–121 GW, plus ion absorption up to 0.5–1.1 GW.
  - At k∥ ≤ 0.2, ζ = ω/(k∥v_te) is 5–50 and kinetic absorption is exp(−ζ²)-small.
- **What is left is a large stored wave.**
  - Falling envelopes fill the core with field. The surviving rows store ωU = 118 TW–1.0 PW (U ≈ 0.9–8 MJ) and pay 8–67 MW of slip before any external loss.
  - The external circuit would need Q ≥ 1.3×10⁶. That is above the 1.3–2.0×10⁵ copper ruler in the T-349 desk note, which I have not checked.
- **Not modelled:** the antenna, the wall currents of the k∥ < ω/c vacuum region, the k∥ spectrum, magnetisation and translation (T-349 §1b).

**k∥ trend on the reference rows** (1 − x⁴, x³², q = 1.6, the rising rows with the lowest cold slip; uniform / field-depression values).
- These B5 verdicts use the ion-only B4 force as the spec wrote it.
- With electrons the all-species overlap on every cell is −1.37 to −2.35 units, so every row in this table has **no restoring force**.

| Host | k∥ (rad/m) | Ion-only overlap ratio | E₀ (MV/m) | Slip | P_abs (e; D, T) | ωU | Q_ext for 100 / 300 MW (ion-only) | Atten. (power e-folds) | Transmissive | Ferron margin | B5 ion-only / all-species |
|---|---|---|---|---|---|---|---|---|---|---|---|
| closed | 0.05 | 0.55 / 0.53 | 0.69 / 0.71 | 6.2 kW | 0 (≤ 10⁻²³ W) | 5.5 / 5.6 TW | 5.5×10⁴ / 1.8×10⁴ | 0 | yes | 1439 / 1233 | pass / no force |
| closed | 0.2 | 0.55 / 0.53 | 0.69 / 0.71 | 6.3 kW | 0 | 5.5 / 5.6 TW | 5.5×10⁴ / 1.8×10⁴ | 0 | yes | 360 / 308 | pass / no force |
| closed | 1 | 0.53 / 0.51 | 0.70 / 0.72 | 9.2 / 8.9 kW | 299 / 271 MW (fine 274 / 248) | 5.7 / 5.8 TW | none / 6.3×10⁶ and 2.0×10⁵ | 0.011 | yes | 72 / 62 | fail / no force |
| closed | 10 | 0.44 / 0.45 | 0.77 | 54 / 66 kW | 10 / 46 GW; T 0.01 / 1.1 GW | 12 / 18 TW | none | 0.53 / 0.52 | no | 7.2 / 6.2 | robust miss / no force |
| closed | 20 | 0.44 | 0.77 | 25 / 68 kW | 16 / 42 GW; D 0.05 / 0.53 GW | 43 / 46 TW | none | 0.19 | no | 3.6 / 3.1 | robust miss / no force |
| open | 0.05 | 0.55 / 0.53 | 1.20 / 1.22 | 11 kW | 0 | 13.9 / 14.2 TW | 1.4×10⁵ / 4.6×10⁴ | 0 | yes | 1439 / 1240 | pass / no force |
| open | 0.2 | 0.55 / 0.53 | 1.20 / 1.22 | 11 / 12 kW | 0 | 13.9 / 14.2 TW | 1.4×10⁵ / 4.6×10⁴ | 0 | yes | 360 / 310 | pass / no force |
| open | 1 | 0.53 / 0.51 | 1.22 / 1.25 | 17 kW | 2.5 / 2.3 GW | 14.5 / 14.8 TW | none | 0.034 | yes | 72 / 62 | robust miss / no force |
| open | 10 | 0.45 / 0.44 | 1.32 / 1.34 | 120 / 95 kW | 121 / 92 GW; T 0.05 / 0.86 GW | 48 / 46 TW | none | 0.46 / 0.45 | no | 7.2 / 6.2 | robust miss / no force |
| open | 20 | 0.44 | 1.34 | 36 / 94 kW | 32 / 84 GW; D 0.06 / 0.50 GW | 127 / 133 TW | none | 0.12 / 0.11 | no | 3.6 / 3.1 | robust miss / no force |

Notes on the trend table:
- "Ferron margin" is |ω − Ω_s|/(k∥ √(T_s/m_s)), minimised over D, T and the radius. The transit condition k∥v∥ < |ω − Ω| holds when it exceeds 1, and it holds on every row.
- At k∥ = 10 and 20 the branch is not continuous to the core, and refinement moves the result by 9–68%.

**Rows with real input ≤ 100 MW at each external Q** (B5 pass: cuts, transmission and 10% refinement stability). Each cell gives uniform B / both field models.

| External Q | Closed, ion-only B4 | Closed, all species | Open, ion-only B4 | Open, all species |
|---|---|---|---|---|
| 10⁴ | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 10⁶ | 41 / 33 | 0 / 0 | 23 / 22 | 0 / 0 |
| 10⁸ | 64 / 53 | 13 / 10 | 42 / 38 | 5 / 5 |
| ∞ (real power only) | 64 / 53 | 13 / 10 | 42 / 38 | 5 / 5 |

**What remains conditional (the 18 all-species rows).**
- **Prescribed envelope, all 18.** Every one uses a falling g = 1 − x^s with s ≥ 8.
- **Sharp f:** 12 rows (closed 7, open 5).
- **One field model:** 3 closed 1 − x⁴ rows pass only with uniform B.
- **One detuning:** open, sharp, 1 − x⁸ passes only at q 0.95. Every other family passes at two or three of q 0.857, 0.9 and 0.95.
- **A clean k∥ spectrum.** Every pass is at k∥ 0.05 and 0.2.
- **The q = 1.005 row** (closed, sharp, x³²) no longer passes: all-species overlap −17.1 against ion-only +14.9 at k∥ 0.05. At k∥ 0.2 it is resonant.

**Checks on the all-species passes.**
- Ferron margin ≥ 30.
- Refinement changes E² and real power by ≤ 0.23%.
- Q_ext moves by < 2.2% between k∥ 0.05 and 0.2.
- At the antinodes the quiver reaches ≤ 0.28 and the excursion ≤ 0.49 of the cut.

**Standing wave in the 300 m driven length.**
- λ∥ = 2π/k∥ is 31.4 m at k∥ = 0.2 and 126 m at 0.05: 19.1 and 4.8 half-wavelengths.
- The nearest fixed-end modes are k∥ = 19π/L = 0.199 and 5π/L = 0.052, and the results move by < 3% between the two, so the wave fits.
- At both k∥ values n∥ = ck∥/ω < 1 (ω/c = 0.35–0.77 rad/m), so the vacuum gap propagates radially and the external Q must include the wall.

**Forecasts** (chair, before each run), scored on the side each probability leans toward. These reflect the all-species result.
- **Original run:**
  - No row at ≤ 100 MW for a finite Q_ext, 90%: **MISS.** 18 falling-envelope rows pass at Q_ext ≥ 1.3×10⁶. It was a HIT only on the eight capped tuples.
  - At least one row clears the 300 MW ceiling, 25%: **MISS.** 18 rows clear it.
  - The binding cost on the best row is slip or kinetic absorption rather than the reactive term, 70%: **MISS.**
    - At k∥ ≤ 0.2 absorption is zero.
    - Slip is 8.3 MW on the best row, and ωU/Q_ext exceeds it below Q_ext ≈ 1.4×10⁷.
  - All q = 1.005 rows fail the quiver ordering, 95%: **MISS.** Closed, sharp, x³² passes the cold cut at 0.401. It has no restoring force with electrons.
- **Extension:**
  - Electron absorption on the best closed row falls below 10 MW at k∥ ≤ 0.2, 80%: **HIT.** ≤ 10⁻²³ W.
  - Some closed row reaches ≤ 100 MW at Q_ext 10⁶, 55%: **MISS.** None does with electrons; the ion-only B4 gave 41.
  - The same at Q_ext 10⁴, 10%: **HIT.** None.
  - Some open row does so at Q_ext 10⁶, 30%: **HIT.** None does with electrons; the ion-only B4 gave 23.
  - Every such pass is conditional on the prescribed x³²-type edge envelope, 85%: **VOID.** No row passes at Q_ext 10⁶. The 18 remaining passes all sit on prescribed falling envelopes.
- **T-349 stage 0** is scored in its lab row.

## B0 · gates (all pass)

| Check | Machine | Target |
|---|---|---|
| T-300 open debt J per end | −3.8015 MJ | −3.80 (1%) |
| T-312 C, P_pk = 2 p_pk | 0.313035 /m, 1.30655 MPa | 0.313035, 1.30655 (1%) |
| D open / closed | 1.0408 / 0.40900 MPa/m | 1.04 / 0.409 |
| K_bad/(ρ_pk I ∫2xf) with f = 1 − x⁴, I = 343.22 m (T-318) | γ₁ = 69,321 /s | 69,300 (1%) |
| T-321 normalisation (machine reloaded) | C, I, p_pk, n_pk, ρ_pk equal to T-312/T-318 | — |
| Overlaps ∫(−f′)x g′: s (sharp), 4s/(s + 4) (1 − x⁴), negative for falling g; 64 and 128 nodes | error ≤ 1e-12 | 1e-5 |
| Pair symmetry m_D n_D ν_DT = m_T n_T ν_TD; equal q/m zero heating; common E×B drift zero friction | 0, 0, 0 | 1e-8 |
| Hot tensor at 1 eV against cold S and D (q 0.8, 1.2, 1.6) | ≤ 2e-16 | 1% |

**§B item 4, every UNCHECKED hand number reproduced** (sharp f, g = x², open unless stated):

| Item | Hand | Machine |
|---|---|---|
| E₀ at q 1.005 / 1.20 | 0.141 / 0.83 MV/m | 0.1414 / 0.8281 |
| E₀ closed at q 1.005 / 1.20 | 0.081 / 0.48 MV/m | 0.0814 / 0.4763 |
| U_osc at q 1.005 / 1.20 | 1.2 GJ / 28 MJ | 1.183 GJ / 28.1 MJ |
| ωU | 170 / 4.9 PW | 171 / 4.86 PW |
| U v_A/L (v_A 5.86 Mm/s) | 23 / 0.55 TW | 23.1 / 0.550 TW |
| Q needed for 100 MW | 1.7×10⁹ / 4.9×10⁷ | 1.71×10⁹ / 4.86×10⁷ |
| D quiver at q 1.005 / 1.20 | 4.7 / 0.69 Mm/s | 4.715 / 0.690 |
| D–T slip at q 1.20, lnΛ 20 | ≈ 100 MW | 101.8 MW |
| Ψ̄(1) open / closed | 585 / 194 eV | 585.3 / 193.6 |
| Slip drop for s = 16 | 36× | 36.0× |

## B1–B2 · cold ruler, 416 rows

The grid is 2 hosts × 2 profiles (sharp, 1 − x⁴) × 8 envelopes (x^s and 1 − x^s, s 2, 8, 16, 32) × 13 q.

| Verdict | Open | Closed |
|---|---|---|
| No restoring force (wrong sign of Ψ̄′ for that envelope and q) | 104 | 104 |
| Fails quiver ordering (≤ 0.5 of each ion's own √(2T/m)) | 50 | 19 |
| Fails excursion (< 0.1 a/s) | 2 | 1 |
| Cold slip > 300 MW even at half friction | 1 | 0 |
| Survives B1–B2 | 51 | 84 |

Lowest cold slip rows (both rising g = x³², q 1.6):
- Closed, 1 − x⁴: E₀ 0.51 MV/m, quiver 0.10, slip 14 kW, ωU 5.0 TW (Q_ext ≥ 5×10⁴ for 100 MW).
- Open, 1 − x⁴: E₀ 0.89 MV/m, quiver 0.18, slip 27 kW, ωU 12.7 TW.

Further cold-ruler notes:
- The electron transverse term changes E₀ by 3×10⁻⁴ (sensitivity only).
- Halving L raises E by √2 and leaves every power unchanged. The best row's quiver at half L is 0.15.

## B3–B5 · hot propagation and decision

**Setup.**
- Maxwellian D, T, e in `opentrap.disp_em`, with the p–B entries and the last-entry exclusion of T-111 removed.
- x = 0.05–0.995 on 24 then 48 nodes; k⊥ = 4×10⁻³/ρ_D to 4/ρ_D on 64 then 128 nodes; Brent refinement.
- The inward fast branch is tracked from outside by eigenvector overlap. Continuity is judged on k/k_cold.

**Tuples, in two passes.**
1. **The capped screen: 8 tuples.**
   - Order: round-robin over (host, gradient sign), then ascending cold friction, then k∥ in the order 1, 3, 0.2, 0.05, 10, 20.
   - Spent on k∥ = 1 and 3, plus two field-depression twins (B² = B₀² + 2μ₀p_pk(1 − f), p_pk 0.630/0.653 MPa).
2. **The extension, with the cap lifted by the chair: 115 tuples.** No row was left unresolved.
   - k∥ = 0.2 and 0.05 for every B1 survivor, with both field models on 1 − x⁴. Sharp f is solved once, since both models agree inside a flat profile.
   - k∥ = 10 and 20 on the reference rows (closed and open, 1 − x⁴, q = 1.6).
   - Taken in ascending cold slip.
   - 3 tuples are resonant under the cold-ion-force test |ω − Ω_s| > 3 max(k∥, 1/30 m)√(T_s/m_s): closed 1 − x⁴ depressed at q 0.72 and 1.05, and closed sharp at q 1.005, all at k∥ 0.2.

**Quality.**
- Every k∥ ≤ 3 branch is continuous from 0.995 to 0.05 on both grids, except 8 field-depression tuples: closed q 0.857, 0.9 and 1.35, and open q 1.35, at both low k∥. κ/k⊥ ≤ 0.02.
- Root residual below the 10⁻⁷ scaled test; doubling the harmonic cap moves no root.
- −2 Im ω U = P_abs locally to 3×10⁻¹⁶, and U > 0.
- Refinement changes E² and real power by at most 0.9% on every pass. On the k∥ = 1 reference row the change is 8.4%.

**Fail verdicts.** The 29 survivors that fail at every k∥:
- Falling envelopes between Ω_T and Ω_D: no restoring force with the eigenvector polarisation at q 0.9–0.95 (both profiles) and at q 0.857 (1 − x⁴, field depression).
- The q = 0.857 rows with a sharp profile, or with 1 − x⁴ and uniform B: real input above 100 MW at every finite Q_ext, or above 300 MW.
- Open sharp x² q 1.35: real input above 100 MW.

**Field and spin layer.** The spin layer (ω = 0.857 Ω_D(B)) lies inside no solved tuple. The edge B₁ is mostly B₋ (B₋/B₊ ≈ 3.5).

**B5 per host, ion-only B4 as specified** (superseded for the force sign by the T-349 section below).
- **Closed:** 64 conditional passes, best Q_ext 2.7×10⁴; 53 on both field models.
- **Open:** 42 conditional passes, best Q_ext 1.1×10⁵; 38 on both field models.
- All were rising envelopes; none survives the electron term.

## T-349 stage 0 · the electron force

**What changed.**
- B4 now optionally sums Σ_j n_j/n · q_j²/(4m_j) · [|E₊|²/(ω(ω−Ω_j)) + |E₋|²/(ω(ω+Ω_j)) + |E_z|²/ω²] over D, T and electrons.
- It keeps signed Ω, B4's circular basis and the intensities-only differentiation.
- Every saved hot tuple is rescored from its stored eigenvectors: 434 entries. 8 entries are resonant tuples with no vector; none needed regenerating.
- 8.5 CPU-s.

**Gates.**

| Check | Machine | Target |
|---|---|---|
| K_bad smooth closed / open | 0.27266 / 0.69389 MPa/m | 0.2727 / 0.6939 (1%) |
| Closed γ₁ | 69,321 /s | 69,321 (1%) |
| All-species overlap at linear polarisation against B1's linear electron check | ≤ 6×10⁻¹⁵ | 1e-10 |
| Same against ion-only | 8.2×10⁻⁴ at real m_e; 8×10⁻¹⁰ at m_e × 10⁻⁶ | chair asked 1e-10; met only in the m_e → 0 limit (the residual is the electron inertia term) |
| Electron term at w₊ = 1 / 0 against ±e/(4Bω) | within 2×10⁻³ | — |
| Desk's §1a core table, q 0.75 / 1.1 / 1.6: w₊ | 0.0240 / 0.0071 / 0.0835 | 0.025 / 0.007 / 0.083 (5%) |
| Same: C_ions → C_all | +0.558 → −0.394 / +0.465 → −0.521 / +0.411 → −0.422 | +.56 → −.39 / +.47 → −.52 / +.41 → −.42 (5%) |
| Same from the exact cold Stix tensor with electron inertia | agrees with the hand chain to ≤ 0.001 | — |
| Ion-only overlap recomputed against the stored B4 value | identical | — |

The cold core table is the same for both hosts to the digits shown.

**The desk's three saved reference cases**, in units e E₀²/(4B₀ω). Every computed overlap lies below the desk's upper bound:

| Case | k∥ | Edge w₊ (desk) | O ion-only | O all species (fine grid) | Desk bound | Within the 0.02 allowance |
|---|---|---|---|---|---|---|
| closed 1 − x⁴, x³², q 0.75, depressed B | 0.2 | 0.00113 (0.00113) | +1.814 | −1.476 (−1.476) | ≤ −1.41 | yes (below) |
| same | 0.05 | 0.00116 | +1.815 | −1.474 (−1.474) | ≤ −1.41 | yes (below) |
| open 1 − x⁴, x³², q 1.1, uniform | 0.05 / 0.2 | 0.00780 / 0.00769 (0.00780) | +1.667 / +1.665 | −1.834 / −1.837 | ≈ −1.81 | below; 0.024–0.027 more negative than the bound |
| closed 1 − x⁴, x³², q 1.6, uniform | 0.05 / 0.2 | 0.0935 / 0.0928 (0.0928) | +1.491 / +1.489 | −1.399 / −1.406 | ≈ −1.29 | below; 0.11–0.12 more negative |

Further checks on the reference cases:
- Eigenvector norm to 10⁻¹⁵.
- Spline intensities stay positive (smallest |E₊|² 1.1×10⁻³ on these rows, 1.7×10⁻⁷ over all tuples).
- Coarse and fine grids agree in sign on all 434 entries.
- No entry lies within 0.05 units of zero.

**Counts.**
- **The 106 ion-only passes:** none keeps a restoring sign with electrons; all-species overlap −18.5 to −0.43.
- **Falling-envelope rows with hot tuples:** 28 of 28 gain a restoring overlap (q 0.857, 0.9, 0.95; +0.10 to +20.1). 90 entries restore.
- **Of those 28 rows:**
  - 18 pass B5: closed 13, open 5.
  - The others fail because:
    - real input is above 100 MW at every finite Q_ext (20 entries);
    - real input is above 300 MW (14);
    - the depressed field breaks the quiver ordering (8);
    - with the depressed field there is no transmissive branch (6).
- **No rising-envelope row restores** at any k∥.

**The 18 all-species passes:**
- Slip 8.3–67 MW; ωU 118 TW–1.0 PW.
- Q_ext ≥ 1,284,284 (closed) and 3.56×10⁶ (open) for 100 MW, and ≥ 4.0×10⁵ for 300 MW.
- Per entry, `all_species` in the JSON holds the full B4 and B5; `T349_stage0.survivors` lists every restoring entry.

## Readings (mine, labelled)

- **T_e and p_pk.** "Tₑ = 30/24 keV" and "p_pk = .630/.653 MPa" are read as open/closed, by the note's slash convention.
- **Quiver cut.** v★ is each ion's own √(2T_i/m_s), and the cut uses the peak speed |v₊| + |v₋| (+√2|v∥| in B4).
- **Excursion cut.** "max abs(v_s±)/ω < .1a/s" is read as 0.1 a / s, with s the envelope exponent.
- **Edge sign.** For sharp f the edge derivative is taken at the inner limit with constant intensities (one-sided analytic).
- **Field-depression twins.** For sharp f they equal the uniform model inside the plasma, so they are not solved twice.
- **B4 quivers.** The rms phasors i q E±/(√2 m(ω ∓ Ω)) are the circular speed amplitudes. ⟨v²⟩ = Σ|v|² reproduces B2 for linear polarisation.
- **Standing wave.** The force, slip, absorption and U use the axial mean intensity. The antinode check multiplies quiver and excursion by √2.
- **Spectrum condition.** The k∥ content limits come from linear scaling of the single-k∥ solves, not from a spectral calculation.

## Cost and files

**Cost.** 262 s of CPU in total: 17 s for the capped screen, 236 s for the 115 extension tuples (cap 10 min, 2–4 s per tuple) and 8.5 s for the T-349 electron rescoring. Before the reported screen there was one earlier run. It used a k⊥ grid floor of 5.3 /m and a raw-k jump rule, which faked an edge gap and broke tracking across the 1 − x⁴ edge. Both were fixed before the screen.

**Files.** [Script](../scripts/t346_rf_anchor.py) (modes `run`, `extend`, `slim`, `electrons`) · [Tests](../tests/test_t346_rf_anchor.py) · [Data](./t346_rf_anchor.json) (per-tuple summaries; the `extension` key holds the ion-only counts, trend and passing rows, `T349_stage0` the electron rescoring, and each row has `final` (ion-only) and `final_all_species`; full radial paths and eigenvectors only in the full archive, `t346_rf_anchor_full.json`)
