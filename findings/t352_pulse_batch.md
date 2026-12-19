# T-352 · Council 18 pulsed batch: H1, C1, A8, B8, A6, C6, D4

**Sources.** [notes/council18_kill_round.md](../notes/council18_kill_round.md) rows P · 01, P · 12, P · 17, P · 10 and P · 21 (lines 91, 93–96), verdict rows 01, 10, 12, 17 and 21 (lines 46, 55, 57, 62, 66), the §3 rules (line 75) and the chair's brief. The proposals:
- H1: [chair position §1](../notes/council18_chair_position.md).
- A6 and A8: [seat A §§6, 8](../notes/council18_seat_A.md).
- B8: [seat B §8](../notes/council18_seat_B.md).
- C1 and C6: [seat C ranks 1, 6](../notes/council18_seat_C.md).
- D4: [seat D §4](../notes/council18_seat_D.md).

B1 (line 92) was answered by T-348.

**Files.**
- Driver: [scripts/t352_pulse_batch.py](../scripts/t352_pulse_batch.py). It has one switchable block per proposal (`--blocks desk,p01c1,p01h1,p12,p17,p10,p21`) and checkpoints each block to `logs/t352/<block>.json`. It honours PAUSE.
  - It imports the T-240 pulse, the T-345 burn and pair rates, `t342_extrap_window.speeds`, and the T-338 loss table and R142 rule.
  - Tests: [tests/test_t352_pulse_batch.py](../tests/test_t352_pulse_batch.py), 7 of 7 pass.
- JSON: [t352_pulse_batch.json](t352_pulse_batch.json), holding the verdict table, gates, desk non-reproductions and forecast score. The full per-row block output stays in `logs/t352/`.

**Compute.** CPU only.
- Final blocks: 87 CPU s. All runs including reruns: about 2.7 CPU min, inside the 8-minute cap.
- No GPU. The chair's rule for P · 21 is R142, which gives G = 1.00. That is outside the 1.25–1.40 band that would call for orbits. Collisionless orbits would also not test the collisional preheat regime that decides the question.

## Verdict table

| Proposal | Mark | Verdict | Deciding number | What binds |
|---|---|---|---|---|
| **C1** isobaric wall cylinder (P · 01) | First bound: burn ≥ 10% at ≤ 300 MPa, ≤ 5 ms from peak ⟨σv⟩/T | **DEAD at the bound** (stopped there) | Pressure ceilings **5.16%** and 7.64% at G 1.5 (fixed volume 5.03% and 7.36%). Fixed volume 3.41% at 200 MPa | Peak ⟨σv⟩/T = 2.263×10⁻²³ m³/s/keV (25.67 keV); 10% at fixed volume needs 4.75×10⁻²³ |
| **H1** single polarised dense fill (P · 01) | Q_driver > 10, peak < 10 GJ, L ≤ 200 m as coded, with wall gate | **FAIL** at sampled stops | **0 of 192** rows pass with the wall gate. The **0.63** melt-screen winner exceeds the energy cap (40.06 GJ). The joint maximum is unknown | Side heat against melt, excluding end losses. The six rows that pass without the gate run at 11.5–36× melt |
| **A8** double-ended theta pinch (P · 12) | Q_driver ≥ 10, travel ≤ 0.05 L per side | **OPEN** | Reference: Q **15.14** at 90% field recovery alone (16.22 with 90% outgoing piston recovery too), **8.97** with none, falling to **0.52 / 0.34** if confinement ends at burn-through. Heavy piston (σ 841 kg/m²): **14.52 / 8.37** (14.58 joint), travel 0.0027 L, piston survives. Joint recovery needed for Q 10: 21% (ref), 35% (heavy) | Joint recovery; and 543 kg/m² per side of ablated piston D (about 460× the column fuel) parked between piston and column, unmodelled (§3: missing input) |
| **B8** liquid-jet hard-core pinch (P · 17) | Y/stored ≥ 2, surface below boiling, I ≤ 10 MA | **OPEN** (current definition and drift law) | Total current ≤ 10 MA: best **1.92** (burn-weighted drift current), bracket 1.54–3.41. Jet current = 10 MA (total 15–18.7 MA): 16 rows pass, best below boiling **9.84** | Drift to the electrodes at the enclosed current. Seat's flat annulus impossible (needs 24.6 MA). Y/(stored + jet + field) ≤ 0.60 in every passing row |
| **A6** RFP with ash dumps (P · 10) | Q_cycle ≥ 10 at ≤ 90% recovery, ash ≤ 5%, τ_E,req ≤ 0.25 s | **FAILS MARK** (T-379, PRELIMINARY, marginal) | Earlier readings only: β = 0.15 on ⟨B²⟩: τ_req **0.192 s**, ash 4.99%, Q bound 13.5, **pass**. β on edge poloidal field: Q bound **5.48** (μa 3.2), **9.96** (μa 2.55), **fail** | Field energy per unit plasma energy: W_B/W 25.6 (μa 3.2) or 9.6 (μa 2.55) on the edge reading |
| **C6** pulsed spheromak, liquid conserver (P · 10) | W_mag/Y ≤ 0.04 first; then Q_cycle ≥ 10, β ≤ 0.08, χ 2 m²/s, tilt > 10 s | **DEAD** | Named pulse W/Y **0.176** at 25% burn (fails). Revived bound passes (**0.031** at 6.2 keV, 30 s flat burn). Full model Q_cycle max **1.85** | Conduction at χ = 2 m²/s (τ_E 0.096 s, ignition ratio 0.33–0.62). The 10 s tilt needs a 1.36 m Li or 6.8 m PbLi wall |
| **D4** polarised fill in a magnetised liner (P · 21) | Blast G ≥ 1.40 (< 1.25 hard stop); a real trajectory for any positive result | **UNRESOLVED** (surrogate) | The driver reads the T-338 table without an input hash. Literal R142: G **1.00** in all 48 rows (hard stop). Regime-switched rule: **1.236–1.498**, median 1.465, 40 of 48 ≥ 1.40. No published trajectory obtained | Preheat and compression are collisional (Ωτ_i ≈ 0.03), outside R142's validity. The answer rests on the collisional rule and on a real trajectory |

## Desk check (every number U in the note)

**49 of 52** hand numbers reproduce within 3%. These do not:
- **C1 at 12 keV, 5 ms, "≈ 2.3%":** we get 2.22% (−3.4%).
- **C1 "10% needs ⟨σv⟩/T ≥ 4.50×10⁻²³":** that is the pressure-only figure (1 − e⁻ˣ, which we reproduce to 0.03%). At fixed volume with x/(1+x) it is 4.75×10⁻²³ (+5.5%). The conclusion stands: about 2× the thermal peak.
- **D4 stagnation ρ_D "≈ 3 µm":** we get 2.89 µm (−3.7%).

Two seat numbers outside the desk list also do not reproduce:
- **C6's U_mag = 0.50 GJ:** the cylindrical Taylor state at a 12 T edge holds 0.962 GJ.
- **A6's τ_E ≈ 0.23 s:** on the ⟨B²⟩ reading we need 0.192 s. The seat's 0.23 s gives Q 13.3.

Reproduced to < 3% include:

| Item | Reproduced values |
|---|---|
| Q10 fill | 1.2426 ms; 0.828 ms polarised |
| B1 | 0.3398 GJ thermal / 0.2836 GJ magnetic; Q_fill 1.986 and 1.0825 |
| A6 | Q_fill 19.556; fill plus field debit 1.444 W_th; 8.97 T |
| C6 named pulse | 1.552×10²² ions; 5.47 GJ at 25%; Q 4.38; β 0.1007; flat 10 s burn 0.622 |
| T-240 | 72.771 µs |
| A8 | 33.65 GPa; 290.8 T; 42.06 kg/m²; 40 km/s; 67.3 GJ/m²; 1.009 TJ/m²; Q_fill 13.61; spare 0.294; field 0.667 W_th |
| B8 | 20 T; 10 km/s; 2 / 4 ms; Q_fill 1.657 / 3.295; seat gain 1.576 |
| C8 | 1.021×10¹⁹ ions; 0.0426 mg; 14.40 MJ; 0.987 mg; circle change −7.09 points |
| D4 | 1.197×10²⁰ per species; source multiples 260 / 2,603; 337.7 MW |

## Per block

**C1 (bound only).** x = p·t·(⟨σv⟩/T)/(4 keV), maximised over T at 0.2–100 keV for Tᵢ = Tₑ. At 300 MPa and 5 ms the peak bounds burn by 1 − exp(−x) = 5.16% (7.64% at G 1.5). Fixed volume gives x/(1+x) = 5.03% (7.36% at G 1.5), [T-386 D](t386_review4_checks.md). 10% is out of reach before any cooling term, so the PDE was not built (brief: stop at a failed bound).

**H1.**
- Setup: the T-345 dense line with the T-240 pulse and the chair's single fill. 192 rows: density, radius, length, polarisation and δ.
- Gates: T-240 against T-345 pair rate 1.1×10⁻¹⁵; rtol tightening 1.5×10⁻¹⁰; energy closure 6.3×10⁻¹⁵; particle closure 1.2×10⁻¹⁵. Each row maximises cumulative yield before checking melt. The maximum over earlier stops remains OPEN. [Review 4](../publication_draft/audit/code_review_4_pulse_frc_heat_spin.md) estimates an unchecked ceiling of about 6.85 from escaped-alpha heating alone under the isotropic model.
- Six rows meet Q_driver > 10, peak < 10 GJ and L ≤ 200 m without the wall gate. All are polarised, at L = 200 m:
  - 3×10²³, a 0.1: Q 15.1 / 14.3 / 12.1 at δ 0.002 / 0.01 / 0.02; peak 9.31 GJ.
  - 5×10²³, a 0.05: Q 32.8 / 25.4 / 14.7; peak 3.84 GJ.
- Their wall loads are 11.5–36.4× melt.
- Unpolarised rows reach Q 10 only above the 10 GJ peak.
- The "burnup" column counts end loss as well as burn (fuel gone).

**A8.**
- Model: a 1-D isobaric Lagrangian column between two pistons, starting from the exact parabolic piston solution. Physics:
  - flux-limited Spitzer conduction (f 0.1) and bremsstrahlung;
  - exact per-cell depletion;
  - magnetic work W_B = p·l·f_B, booked both ways, with the same recovery η on field energy and outgoing piston kinetic energy;
  - piston σz̈ = −p (midpoint).
- Gates:
  - adiabatic stop against analytic 6.2×10⁻⁷; kinetic energy out/in 1.0007;
  - T-240 fixed-volume Q_fill 4.8×10⁻⁶;
  - step halving 7.7×10⁻⁴ (Q) and 9.4×10⁻⁴ (wall); mesh doubling 6.3×10⁻⁴ and 5.7×10⁻⁴;
  - closure ≤ 8.9×10⁻¹⁰.
- Ablation (h_abl 45 eV per D atom): conducted heat ablates **14.7×** the reference piston's own mass. If confinement ends at burn-through (4.8 µs), Q falls to 0.52 / 0.34. A 20× heavier piston survives (0.65 σ ablated) with Q 14.58 at joint η 0.9 (14.52 field alone) and 8.37 at η 0, so the mark is met at 90% recovery with the burn-through bracket closed.
- Without recovery at L = 20 m, no row passes (8.4–9.0).
- At L = 100 m, τ 500 µs, the no-recovery bracket straddles: 9.1 (burn-through) to 23.1.
- Other variants (Q at joint η 0.9):

| Variant | Q at joint η 0.9 |
|---|---|
| f_fl 0.03 | 39.5 |
| f_dep 0.7 | 5.17 |
| T 10 keV, same p | 5.77 |
| L 100 m | 96.5 |
| no conduction | 34.3 |

- Why OPEN rather than PASS: every passing row stores hundreds of kg/m² of ablated deuterium next to a 1.2 kg/m² column. Its volume, mixing and radiation are not in the model. This is a missing input under §3, so it is unresolved, not a pass.
- Fix during scoring: the pass flag had compared travel with each variant's own piston amplitude rather than the mark's 0.05 L. Corrected and P · 12 rerun (7 CPU s); heavy20 now passes.

**B8.**
- Setup:
  - Hard-core profile p = p_j (r_j/r)^{10/3}, marginal for interchange, with radial pressure balance enforced.
  - Drift times are distributed (Gauss–Laguerre over E⊥ ~ Exp(1) and E∥ ~ Γ(½), ⟨w⟩ = 2). The drift law substitutes enclosed current into a vacuum formula and omits its radial derivative. Near-threshold gains remain conditional. Some jet losses use a shorter pulse than the heat integral, and field energy uses total current at every radius.
  - Collisionless and collisional limits; 2.5 T carried per leaving ion in the collisional limit.
  - α deposition by slowing length.
  - Jet surface: ohmic skin plus conducted flux, against Li boiling (Clausius–Clapeyron, T_c 3,223 K above 68.9 MPa).
- Gates: nt halving 5.5×10⁻⁴; closure ≤ 2.9×10⁻¹⁴; quadrature moments exact.
- Seat B's flat annulus: β at the jet is 1.007 (B² inside the annulus −2.67 T²), and holding it needs 24.6 MA total.
- **Total current ≤ 10 MA:** no row passes with the archived drift law.
  - Best 1.92 (collisional, r_j 3 cm, L 160 m, 10 keV, β_s 1, I_jet 5.36 MA, surface 1,615 K).
  - Drifting on the jet current alone gives 1.54. Drifting on the total current gives 3.41 (surface 1,872 K).
  - §3: a bracket straddling the cut stays open. The effect of the omitted field gradient remains OPEN.
- **Jet current = 10 MA** (as the seat's "10 MA gives 20 T" reads): 16 rows pass.
  - Total current is 15–18.7 MA.
  - The best below boiling is 9.84 (collisionless, β_s 0.5, surface 2,456 K). The overall best, 26.6, boils (11,022 K).
- Counting the jet's ohmic loss and the field energy, Y/(stored + jet + field) is ≤ 0.60 in every passing row. Even the passing rows are not a plant.

**A6.**
- Setup: fixed 15 keV, ash accumulating with no exhaust, heater = max(losses − α, ohmic), Q_cycle = Y/(W₀ + (1 − η)W_B + H).
- Chapman2001, p. 205001-4 and Table I: β_tot 15.4% uses volume-averaged thermal pressure and the total field at the plasma boundary (β_θ 18.1%). Neither original β = 0.15 reading below uses that denominator:
  - ⟨B²⟩ reading: passes (τ_req 0.192 s; f_dep 0.7 needs 0.267 s and fails).
  - Edge poloidal field (Bessel-function model, ⟨B²⟩/B_θa² = 5.77 at μa 3.2, 2.16 at μa 2.55): the Q bound is 5.48 and 9.96, both below 10.
- No recovery fails on either reading (Q bound 3.59).
- [T-379](t379_loose_ends.md) gives Q 9.56–9.98 at β_tot 0.150 and 0.154, including 9.70 at μa 2.776 for the measured beta ratio. **FAILS MARK** against 10. PRELIMINARY: the 0.2–4% margin lies within the Bessel-cycle model uncertainty. The screen alone cannot rule out the cycle. Not pursued.

**C6.**
- Cylindrical Taylor state (R 1.4 m, L 2.1 m, 12 T edge, ⟨B²⟩/B_edge² 1.299). Gate: quadrature 8×10⁻¹². The heater omits the fixed-temperature change in particle inventory.
- The named pulse fails W/Y ≤ 0.04 at every burn fraction: 0.293 at 15%, 0.176 at 25%, 0.071 / 0.053 flat 10 / 30 s.
- At 15 keV no field passes (F would need 1.065). A revived 6.2 keV, 3.0×10²¹ m⁻³, 30 s flat burn passes the first inequality (0.031; window 3.9–11 keV).
- The full model at χ = 2 m²/s gives Q_cycle of:

| T (keV) | 6 | 8 | 10 | 12 | 15 |
|---|---|---|---|---|---|
| Q_cycle | 1.29 | 1.69 | 1.85 | 1.85 | 1.69 |

- Tilt: holding it 10 s takes a 1.36 m Li or 6.8 m PbLi wall. Dead.

**D4.**
- Trajectory: no published 1-D R(t), T(t), B(t) with preheat was found.
  - `papers/`: the AMPS 2025 paper and Kirkpatrick 2014 have none.
  - Fetched: Slutz et al. 2009, SAND2009-5351C, OSTI 1142276. Its slides show scaling contours only, plus a Nernst note of 60% flux loss at B 10 T, CR 20, 30 MA. Now filed in `papers/`.
  - OSTI 21371208 (Slutz 2010) is a citation record without full text.
- So a labelled surrogate was run (it can fail, not pass):
  - preheat 8 ns at 1 mm, 15 T, 0.2 keV;
  - quadratic convergence over 60 ns to CR 25, flux kept at φ_s = 0.4;
  - stagnation 2 ns at 5 keV.
- Gates: npts halving 8×10⁻⁶; small-δ k 12.34.
- Literal R142 everywhere gives G = 1.00 in all 48 rows. But at preheat Ωτ_i ≈ 0.03 (ν 2.1×10¹⁰ s⁻¹, δ 0.385), where R142 does not apply.
  - At stagnation Ωτ ≈ 1.38: R142 does apply there (Γ 9.6×10⁷ s⁻¹ over 2 ns).
- Switching to the collisional (gas-cell) rule where Ωτ < 1 gives G 1.236–1.498: 40 rows ≥ 1.40, 6 in 1.25–1.40, 2 below 1.25.
- Variants:
  - blast-length mode: 1.00;
  - φ_s 1: 1.48;
  - T_stag 8 keV: 1.45;
  - CR 20: 1.42.
- Nothing here can pass D4. A real trajectory and a checked collisional depolarisation rate in dense magnetised plasma are both needed.
- Trajectory sources:
  - Still wanted: Slutz et al., Phys. Plasmas 17, 056303 (2010), 10.1063/1.3333505;
  - Sefkow et al., Phys. Plasmas 21, 072711 (2014), 10.1063/1.4890298, has preheat snapshots but lacks field-direction histories along the fuel (T-371).
- Not covered: P · 21's C8 trapping clause and the H1 time history. H1 failed at the sampled stops. The wall-constrained maximum remains open.

## Forecast score (chair, in the lab row before the run)

| Forecast | p | Score |
|---|---|---|
| None of P · 01, P · 12, P · 17 meets its mark | 85% | OPEN: P · 01 fails; P · 12 and P · 17 each have a passing reading |
| A6 reaches Q_cycle ≥ 10 at ≤ 90% recovery | 12% | Not reached under Chapman’s convention (T-379, PRELIMINARY) |
| C6 fails its first inequality | 90% | MISS: the named pulse fails, the revived bound passes (0.031); C6 then dies on Q_cycle |
| P · 21 G ≥ 1.40 | 25% | HIT (not reached) |
| P · 21 G < 1.25, hard stop | 50% | HIT on the literal rule (1.00), which is outside its validity in preheat |
| A real trajectory is obtained | 60% | MISS |
