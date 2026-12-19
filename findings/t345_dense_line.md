# T-345 · Dense pulsed corrugated line: wall, detached magnetic line, driver ledger

**Spec:** [notes/t343_obscure_variants_triage.md](../notes/t343_obscure_variants_triage.md) entry 10 and §A, blocks A0–A5 built literally. **Driver:** [scripts/t345_dense_line.py](../scripts/t345_dense_line.py), **tests:** [tests/test_t345_dense_line.py](../tests/test_t345_dense_line.py) (7 pass), **JSON:** [t345_dense_line.json](t345_dense_line.json). CPU about 25 s, GPU 0. The rows checkpoint to `logs/t345/rows.jsonl`.

The plasma is pure equal D–T at Tᵢ = Tₑ = 10 keV with a flat profile. There is no compression gain. α energy is 0.2 Y.

## Verdict

- **A1, direct cold wall: DEAD.**
  - The bare wall fails the 48√t MJ/m² melt mark in all 36 rows. It takes conduction (L_T = a) plus brems plus prompt α, and needs 5.1–114× suppression.
  - Conduction alone fails in 20 of 36 rows; the conduction-only suppression needed spans 0.15–19.7×. At L_T = a/10 it fails in all 36.
  - The light liner (Σ ≤ 200 kg/m²) fails in all 36 rows. Holding drift to ≤ 0.1a needs Σ = 4.1×10⁴ to 1.24×10⁶ kg/m².
- **A5, detached magnetic line: the plasma-only window is RETAINED under the literal rule. Hardware does NOT advance.**
  - **Plasma.** With yield consistent with steady refuelling, 138 of 648 rows clear τ_N and Y/E_driver ≥ 10 at 99% recovery and 24 at 90%. Best gains are 19.2133 and 12.6147 respectively ([T-386 B](t386_review4_checks.md)). The archived tables below use depleted yield in a fixed-density ledger (120 and 21 passes).
  - **Hardware.** No row passes the gates together:
    - unsupported stress is above 1 GPa in every row (minimum 1.60 GPa);
    - the single-sheet skin ΔT is above 500 K in every row (minimum 927 K);
    - bore ≤ 100 T holds in 216 of 648 rows.
  - **Pre-orbit conditions** (the chair's ruling under the A5 stop clause). The pass leans on:
    - a graded coil, i.e. full 5 cm copper penetration;
    - external support for 1.6–8 GPa;
    - a fixed-density refuelled reference. The no-refuel sensitivity flips 92 of the 138 rows, and all 24 at η_rec 0.9. Per §A this is unresolved until a source is priced.
  - The original 120 passes were insensitive to:
    - the gradient: all 120 rows survive L_T = r/10, including cases outside the small-orbit ordering;
    - α deposition: the circle-safe f_dep gives the same ratios.

## A0 · reproduction (every §A hand number within 5%)

**Burn.** The T-240 burn and an independent integrated pair-rate and energy integral agree to 9×10⁻¹⁵ (gate 10⁻⁶) at all n and Q.

**T-246 τᵢ** is recovered to machine precision.

**Pitch length** at 5×10¹⁹ m⁻³, 30 keV, lnΛ 20, with b⊥(1) = 0.671 for D and 0.586 for T:
- λ = 205.82 km (D) and 235.78 km (T);
- these match T-293 to −0.02% and +0.02%;
- entry 10's hand 213/232 km are +3.5% and −1.6% off.

**Hand table, fixed logs** (all values pass; worst row first):

| Item | 10²³ computed (hand) | 5×10²³ computed (hand) |
|---|---|---|
| λ_D, λ_T at lnΛ 20 | 11.43 (11.8, −3.1%), 13.10 (12.9) m | 2.287 (2.37, −3.5%), 2.62 (2.58) m |
| L at N = 23, D length | 526 (540, −2.6%) m | 105.2 (109, −3.5%) m |
| W, W_B at N = 23, a = 0.15, β 1 | 12.6 (13), 82.1 (85, −3.5%) GJ | — |
| t₁₀, line energy | 6.213 ms, 33.98 MJ/m | 1.243 ms, 169.9 MJ/m |
| B and Ba at β 10; B_min, 2B_min, B_v,max at β 1 | 8.974 T, 1.346; 28.38, 56.76, 63.46 T | 20.07 T, 3.01; 63.46, 126.9, 141.9 T |
| q⊥t₁₀ at L_T = a, a/10 (lnΛ 17) | 2.324, 23.24 MJ/m² (+1.0%) | same |
| Brems per side vs W melt | 7.87 vs 3.78 MJ/m² | 39.3 vs 1.69 MJ/m² |
| α circle fraction, prompt α | 0.2877, 20.7 MJ/m² | 0.1352, 48.8 MJ/m² |
| Areal mass, 1 cm W liner time to 0.1a | 4.12×10⁵ kg/m², 0.134 ms | 8.25×10⁴ kg/m², 0.060 ms |
| ΔT at one skin depth, skins for 500 K, peak magnetic pressure | 929 K, 1.363, 1.60 GPa | 4644 K, 3.048, 8.01 GPa |

**Other hand numbers:**
- ⟨σv⟩ = 1.136×10⁻²²;
- f(Q10) = 0.03409;
- nt = 6.213×10²⁰;
- W_B/W at β 1 = 6.493 (hand 6.50);
- the lossless 90% recovery needs Q_fill = 16.49 (hand 16.5);
- N needed = 23.06 per half (hand ≈ 23).

**Local logs** (used from here on):
- at 10²³: lnΛᵢ = 17.24 (T-135), lnΛₑ = 13.64;
- at 5×10²³: lnΛᵢ = 16.44, lnΛₑ = 12.84.

## A1 · direct wall (36 rows: n 1, 2, 5 ×10²³; a 0.05–0.30 m; β_int 5, 10, 50)

| Case | Rows over melt | Suppression needed |
|---|---|---|
| Bare: conduction at L_T = a, plus brems, plus prompt α (surface fraction 1) | 36 / 36 | 5.1–114× |
| Conduction only at L_T = a (fraction 0) | 20 / 36 | 0.15–19.7× |
| Conduction only at L_T = a/10 | 36 / 36 | 1.5–197× |

- **Checks.** Every row has Ωτ > 10 for both species. ρᵢ/L_T < 0.2 holds at L_T = a in every row, but fails at a/10 in 9 rows (worst 0.80).
- **Light liner.** It fails everywhere: the required Σ is 4.1×10⁴–1.24×10⁶ kg/m², against 200.
- **Hoop.** The hoop requirement is > p (0.32–1.60 GPa).
- **Scope.** This verdict covers the cold solid and the light liner only, per §A.

## A2–A4 · detached corrugated line (648 rows: n × a × β_int 0.25, 0.5, 1 × N 12–64 per half × Q_fill 10, 15, 20)

**Rows and lengths.**
- 360 rows clear the dwell (t ≤ τ_N = N²ℓ/v★D). With τ_N at 0.25×, 0.25τ_N(64) = τ_N(32), so N = 64 rows survive where N = 32 ones fail.
- ℓ = λ_T at the local log: 15.19 m at 10²³, 3.19 m at 5×10²³.
- The Lichtenberg diffusive time on the full length is 8ℓ/λ_D ≈ 9.2× the GOL scale. It is reported only, with no credit taken.
- No row is flagged for ℓ/a < 10 or Ωτ ≤ 10.

**Closure and resolution.**
- Energy closure of the reference ledger is ≤ 8×10⁻¹⁵ of W. The no-refuel ODE closes its independent input integral to 2×10⁻¹⁵.
- Going from 32 to 64 nodes per period shifts results by ≤ 9×10⁻¹⁶.
- τ_N → ∞ recovers T-240 to 10⁻⁶ (test).

**Geometry checks** at 32 nodes: ⟨b⁻¹⟩ = 1/√2 and ⟨b²⟩ = 19/8 to 10⁻¹².

**Archived depleted-yield ratio.** T-386 B keeps the dwell selected by Q_fill but uses Y = (n/2)²⟨σv⟩Vt E_f and recalculates E_heat for the refuelled case. The following ratios use the original depleted yield. At β_int = 1 in the leading rows the α credit (0.2 × 0.7 × Y = 2.8 W at Q20) exceeds side, brems and end losses, so E_heat = 0. The ratio becomes Q_fill / (1 + (1 − η_rec) W_B/W + W_R/W), where:
- W_B/W = 6.49;
- W_R/W is 0.05 at the best row and up to 1.6 at a = 0.05 m and 10²³ m⁻³ (5 cm sheet).

Consequences:
- Q_fill 10 never reaches 10.
- At η_rec 0 the best ratio is 2.65.
- Larger a lowers W_R/W.

### Archived best five configurations (reference: f_dep 0.7, 5T, L_T = r, τ_N 1×, 5 cm sheet; smallest dwell-clearing N; ratios at η_rec 0 / 0.9 / 0.99)

| n (m⁻³), a (m), β_int, N, Q | L (m), t vs τ_N (ms) | Y/E_driver | η_rec for 10 | Skin sheet | τ_N 0.25× | No refuel | B_v,max, stress | Binds |
|---|---|---|---|---|---|---|---|---|
| 5e23, 0.30, 1, 32, 20 | 204, 2.58 vs 3.33 | 2.65 / **11.75** / 17.90 | 0.854 | 2.53 / 9.72 / 13.58 | dwell fails at N 32 (passes at N 64, 408 m) | 1.39 / 6.15 / 9.36 | 141.8 T, 8.0 GPa | bore > 100 T, stress, skin ΔT 4635 K |
| 5e23, 0.15, 1, 32, 20 | 204, 2.58 vs 3.33 | 2.63 / 11.40 / 17.10 | 0.862 | 2.41 / 8.12 / 10.64 | as above | 1.38 / 5.97 / 8.95 | 141.8 T, 8.0 GPa | bore, stress, skin |
| 2e23, 0.30, 1, 32, 20 | 496, 6.44 vs 8.11 | 2.62 / 11.24 / 16.73 | 0.866 | 2.46 / 8.72 / 11.70 | as above | 1.35 / 5.79 / 8.62 | 89.7 T, 3.2 GPa | stress, skin ΔT 1854 K |
| 5e23, 0.10, 1, 32, 20 | 204, 2.58 vs 3.33 | 2.61 / 11.08 / 16.37 | 0.870 | 2.29 / 6.96 / 8.74 | as above | 1.37 / 5.79 / 8.56 | 141.8 T, 8.0 GPa | bore, stress, skin |
| 1e23, 0.30, 1, 32, 20 | 972, 12.9 vs 15.9 | 2.58 / 10.47 / 15.08 | 0.886 | 2.38 / 7.81 / 10.12 | as above | 1.31 / 5.33 / 7.68 | 63.4 T, 1.60 GPa | stress, skin ΔT 927 K |

**Ranking ties.** Ratios do not depend on N once the dwell clears and E_heat = 0. The raw ranking (`best5` in the JSON) therefore repeats the first configuration at N 32, 48 and 64. `best5_distinct` keeps the smallest N.

**First binding gate in the archived ledger.** Gates are checked in this order: dwell, Y/E at 0.99, Y/E at 0.9, ℓ/a and Ωτ, bore 100 T, stress, ΔT on the 5 cm sheet, single-sheet skin.

| First binding gate | Rows |
|---|---|
| Dwell (t > τ_N) | 288 |
| Y/E < 10 at η_rec 0.99 | 240 |
| Y/E < 10 at 0.9 but ≥ 10 at 0.99 | 99 |
| Bore > 100 T | 12 |
| Stress > 1 GPa | 9 |

Every one of the original 21 rows that pass the plasma test at η_rec 0.9 is then stopped by stress, and by the skin gate.

### Minimum conductor grading (500 K, reusable sheet, local peak K)

The required thickness in skin depths is √(B_v,max²/(500 μ₀ C_v)). It does not depend on t, a or N.

| n (m⁻³) | β_int 1 | β_int 0.5 | β_int 0.25 | d_min at Q 10 / 15 / 20 |
|---|---|---|---|---|
| 1e23 | 1.36 skins (63.4 T) | 1.83 (85.0 T) | 2.51 (116.9 T) | β 1: 13.5 / 16.7 / 19.5 mm |
| 2e23 | 1.93 (89.7 T) | 2.58 (120.3 T) | 3.55 (165.3 T) | β 0.5: 18.2 / 22.4 / 26.2 mm |
| 5e23 | 3.04 (141.8 T) | 4.08 (190.2 T) | 5.61 (261.3 T) | β 0.25: 25.0 / 30.8 / 35.9 mm |

**Implications.**
- A reusable winding therefore needs current graded over at least 1.36 skin depths, or independently driven copper layers, at the gentlest point (10²³, β_int 1). It needs 3.04 at 5×10²³.
- d_min is independent of n because δ ∝ √t and t ∝ 1/n.
- With the 5 cm sheet fully penetrated, ΔT is 76 K at Q20 and β 1, so the temperature gate passes in all 648 rows. That pass is the "full copper penetration" assumption A5 allows for the plasma window.

## Chair additions (separate from A5)

These use the archived depleted-yield variant. The recirculating fraction is E_driver / (0.4 (Y + E_driver)). The full lists are in the JSON under `A2_A5.extra_i`.

| Threshold | Rows (of 648) | Rows clearing the dwell | Recirculating fraction, dwell-clearing rows |
|---|---|---|---|
| Y/E ≥ 5 at η_rec 0.9 | 235 | 186 | 0.196–0.414 |
| Y/E ≥ 5 at η_rec 0.99 | 398 | 329 | 0.132–0.417 |
| Y/E ≥ 2 at η_rec 0.9 | 565 | 356 | 0.196–0.776 |
| Y/E ≥ 2 at η_rec 0.99 | 626 | 360 | 0.132–0.657 |

**Best three distinct configurations, at 3 GW of fusion power** (`extra_ii`):

| Configuration | Y per shot | Shot rate | Fill per species per shot | Feed per species | Burned T |
|---|---|---|---|---|---|
| 5e23, a 0.30, N 32, Q20 | 1.96 TJ | 1.53×10⁻³ Hz (one shot per 11 min) | 1.02×10²⁵ D and the same of T | 1.56×10²² /s | 1.06×10²¹ /s |
| 5e23, a 0.15, N 32, Q20 | 0.49 TJ | 6.1×10⁻³ Hz | 2.55×10²⁴ | 1.56×10²² /s | 1.06×10²¹ /s |
| 2e23, a 0.30, N 32, Q20 | 1.91 TJ | 1.57×10⁻³ Hz | 9.92×10²⁴ | 1.56×10²² /s | 1.06×10²¹ /s |

**Against the 4.6×10¹⁶ /s source:**
- The feed per species, 3 GW / (6 Q_fill T), is set by Q_fill alone: 3.4×10⁵ times the source.
- The burn alone is 2.3×10⁴ times the source.

## Caveats

- **Peak field sampling.** The midpoint nodes sample b up to 1.9976, not 2, so B_v,max reads about 0.1% low.
- **What is left out**, per §A:
  - compressional dynamics, start and end damage;
  - Nernst flux, sheath and parallel electron heat;
  - stability, α slowing and mix.
- **Scope of the copper ledger.** It prices the sheet's resistive and field energy only, with no winding lifetime.
- **No-refuel sensitivity.** The no-refuel losses scale as n² (side, brems) or n (ends) at a fixed log.
