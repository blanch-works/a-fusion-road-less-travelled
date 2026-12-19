# T-348 · Rippled liquid-liner pulse: 0-D compress–burn–rebound cycle

**Sources.** Council 18 seat B entry 1 ([notes/council18_seat_B.md](../notes/council18_seat_B.md) lines 5–29) and the chair's brief.

**Files.**
- Driver: [scripts/t348_liner_cycle.py](../scripts/t348_liner_cycle.py). It imports the T-345 burn, collision clocks, conduction, bremsstrahlung, pitch length and end clock. Those T-345 functions now take a temperature argument; at their 10 keV default they are bitwise unchanged.
- Tests: [tests/test_t348_liner_cycle.py](../tests/test_t348_liner_cycle.py), 6 pass, and the T-345 tests still pass.
- JSON: [t348_liner_cycle.json](t348_liner_cycle.json). It holds summaries and a per-row table (δ/R_min, gains, E₀, speed and more for all 1,944 rows), with no trajectories.

**Compute.** About 3.7 CPU minutes for 1,944 rows × 12 variants, plus the step-halving pass. No GPU.

## Verdict: KILL on the seat's own mark

- **No row reaches gain on stored energy Y/E₀ ≥ 2 with E₀ ≤ 5 GJ, at any χ** (1×, 3× or 10× classical).
- The best row inside the pass box (E₀ ≤ 2 GJ, liner ≤ 500 m/s) has gain **0.067**.
- The best row with E₀ ≤ 5 GJ has gain **0.48**.
- Gain ≥ 2 does appear in 24 rows, but all are Pb–17Li lines at R_min = 10 cm, n_peak 3–5×10²³ m⁻³ and T₀ = 1 keV, with **E₀ = 29–363 GJ** and lines of order a kilometre (0.9–2.3 km in the best five). The best is gain 6.77 at E₀ = 204 GJ.
- The 99%-capped flux-loss stress case gives 0.016 against 6.77 sealed. Its diffusion depth reaches 171 times the minimum radius and pressure reaches 3,510 bulk moduli, beyond both physical approximations ([T-386 C](t386_review4_checks.md)).

**What binds the best rows** (one loss switched off at a time):

| Row | Binds | Evidence |
|---|---|---|
| Inside the pass box (gain 0.067) and at E₀ ≤ 5 GJ (gain 0.48) | **Liner dwell against burn time** | With every loss switched off, gain only reaches 0.21 and 1.43. The time spent within 10% of R_min is 0.036 / 0.094 ms, against 1.36 / 0.53 ms for gain 2 at constant turnaround power. |
| Overall best (gain 6.77, 204 GJ) | **Flux diffusion into the liner** | Capped stress case: gain 6.77 → 0.016. The sealed δ/R_min is 1.02. |
| Overall best, next | End loss | With no end loss, gain is 10.1. |
| Overall best, last | Radial heat | With no conduction, gain is 6.96. |

## Gates (before any plasma number)

| Gate | Result |
|---|---|
| (a) Vacuum-field stroke | E_k + E_B conserved to 1.0×10⁻¹⁴; turns at R₀/√(1 + E_k0/E_B0) to 8×10⁻¹²; energy returned to 4.5×10⁻⁷ |
| (b) Adiabatic plasma-only stroke (losses and burn off) | T·R^(4/3) constant to 1.6×10⁻¹³ along the stroke; recovery 1 to 7.6×10⁻⁸ |
| (c) Liner frozen at R = a, T held at 10 keV, no ash, fixed logs, uniform B_min | Reproduces the T-345 no-refuel ledger (row 5e23, a = 0.30, β_int 1, N 32, Q 20) to 7×10⁻¹⁵ in Y, n_final and E_heat, at f_dep 0.7 and 0 |
| (d) Step halving | Under 0.5% in every row with gain ≥ 0.01: maximum 0.14%, and 0.017% for gain ≥ 1. 16 rows with gain < 0.01 shift up to 1.7%; none of them touches a mark. |

**Other numerics:**
- energy closure over every trajectory is ≤ 2×10⁻⁸ of E₀;
- E₀ is shot so the reference turns at the design R_min, to 1.9×10⁻⁶ in ln R.

## Model, as specified, with the choices the brief left open

- **Liner.**
  - Incompressible annulus with R_o² − R² = S, where S is set by thickness 0.3 or 1 m at R₀.
  - E_k = πρ(RṘ)² ln(R_o/R), integrated in Lagrange form, so that dE_k/dt = 2πRṘp_w exactly. There is no drive during the stroke.
  - E₀ is found by secant shooting on the reference variant, starting from the adiabatic work W₀(C^(4/3) − 1) + E_B0(C² − 1). All twelve physics variants of a row use that same E₀.
- **Field.**
  - B = B₀(R₀/R)², with B₀ = 55 T/C², so that the vacuum-compressed field at the design R_min is 55 T, the seat's example. The brief set no B₀.
  - Flux-loss estimate: lost fraction = k · 2δ/R with δ = √(η t/μ₀), for k = 0, 1, 2. It is monotone, capped at 0.99, and the lost field energy is counted as a loss.
- **Plasma.**
  - Equal D–T plus α ash, with Tᵢ = Tₑ and W = 1.5(2N_fuel + 3N_α)T.
  - Energy equation: dW/dt = −p dV/dt + f_dep·0.2·P_fus − P_br − P_cond − P_end, with p_w = p + B²/2μ₀.
  - Burned pairs' thermal energy stays in the ash.
  - The T-345 logs are evaluated locally: the T-135 ion log and the NRL electron log, both exactly log-linear and anchored on the scalar calls.
  - ⟨σv⟩ is Bosch–Hale from 0.2 to 100 keV and continues below 0.2 keV with its Gamow form.
- **Conduction** is q = nTχ/L_T at the compressed vacuum B, with χ at 1, 3 and 10× the T-345 classical value and L_T = R or R/10.
  - Classical χ at B₀ ≈ 0.4–0.9 T and T₀ ≈ 0.3–1 keV is hundreds of m²/s, so this sink is stiff early in the stroke.
  - It and bremsstrahlung therefore advance in an exponential Strang-split substep. That keeps energy closure exact; gate (d) checks the splitting.
- **End loss.**
  - 8T per escaping ion–electron pair (seat B), on τ = N²ℓ/v★D at the local temperature, and on 0.25× that.
  - ℓ = max(λ_D, λ_T) at the design peak (n_peak, T₀C^(4/3)) with the local ion log, and L = 2Nℓ.
  - The mirror ratio (3) does not enter the T-345 clock.
  - Note: ℓ follows the chair's definition, the pitch length. Seat B's 1.3 m cells were λ/3, so the seat's lines are about 3× shorter for the same N.
- **Rotation** is an energy tax only. A free vortex is sized so that the centripetal acceleration at R_min equals the peak liner deceleration. It is reported as its energy at R₀ (to be supplied) and at R_min.
- **Recirculating fraction** = D / (0.4 (Y + D)), where D = (E₀ − E_returned) + W₀ + (E_B0 − E_B,end) + E_rot,0.
  - D counts the driver energy per shot that is not returned mechanically.
  - In the high-gain rows the liner returns more than E₀: recovery is 1.6–2.0 there, because α heating pushes it back. D is then negative and so is the fraction. That reads as net mechanical output, not as a recirculating fraction.

### Liquid metals

The values are typical liquid values near operating temperature, quoted from memory of the standard tables listed below, not re-read for this run.

| | ρ (kg/m³) | η (Ω m) | c_p (J/kg/K) | L_vap (MJ/kg) | K = ρc_s² (GPa) |
|---|---|---|---|---|---|
| Li | 512 | 2.4×10⁻⁷ | 4,200 | 21.2 | 10.6 |
| Pb–17Li | 9,800 | 1.2×10⁻⁶ | 190 | 1.0 | 28 |
| Na | 900 | 1.3×10⁻⁷ | 1,340 | 4.24 | 5.6 |

**Sources:**
- CRC Handbook of Chemistry and Physics, for the Li and Na heats of vaporisation (147 and 97 kJ/mol) and densities.
- IAEA, *Thermophysical Properties of Materials for Nuclear Engineering* (2008), for Li and Na resistivity, c_p and sound speed.
- Mas de les Valls et al., J. Nucl. Mater. 376 (2008) 353, the lead–lithium eutectic database, for Pb–17Li density, resistivity, c_p and sound speed.
- The Pb–17Li latent heat is a mole-weighted estimate from Pb (178 kJ/mol) and Li.

## Best rows
The best sealed Pb–17Li stroke peaks at 29.650 keV and 3.050 PW (turn sample 26.095 keV and 2.945 PW). Sealed sodium peaks at 6.022 keV and 2.481 TW. [T-386 C](t386_review4_checks.md).
### Overall best five (reference: χ 3×, L_T = R, f_dep 1, no flux loss, end clock 1×)

| Material, thickness, n_peak, R_min, C, T₀, N | E₀ (GJ), L (km) | Gain, recovery | v_max (m/s), p_w/K | Turn T (keV), β | Dwell vs t(gain 2 at turn power) (ms) | Gain with flux estimate / f_dep 0.7 / no end / no cond / no losses | Binds |
|---|---|---|---|---|---|---|---|
| PbLi, 1.0 m, 5e23, 10 cm, 12, 1 keV, 32 | 204, 1.41 | **6.77**, 1.96 | 256, 0.17 | 26.1, 2.8 | 0.234 vs 0.139 | 0.016 / 5.62 / 10.1 / 6.96 / 10.4 | flux diffusion (δ/R_min 1.02) |
| PbLi, 0.3 m, 5e23, 10 cm, 12, 1 keV, 32 | 256, 1.41 | 5.89, 1.86 | 334, 0.21 | 33.0, 3.8 | 0.182 vs 0.127 | 0.12 / 5.34 / 7.45 / 5.90 / 7.49 | flux diffusion (0.80) |
| PbLi, 0.3 m, 5e23, 10 cm, 10, 1 keV, 32 | 119, 0.88 | 5.17, 1.66 | 286, 0.15 | 21.5, 2.4 | 0.213 vs 0.154 | 0.09 / 4.15 / 7.90 / 5.36 / 8.31 | flux diffusion (0.74) |
| PbLi, 0.3 m, 5e23, 10 cm, 12, 1 keV, 24 | 146, 1.06 | 4.82, 1.57 | 276, 0.15 | 23.3, 2.4 | 0.217 vs 0.169 | 0.05 / 3.99 / 8.18 / 4.96 / 8.41 | flux diffusion (0.86) |
| PbLi, 1.0 m, 3e23, 10 cm, 12, 1 keV, 32 | 275, 2.32 | 4.27, 1.62 | 216, 0.13 | 29.1, 2.0 | 0.264 vs 0.253 | 0.02 / 3.73 / 5.87 / 4.44 / 6.15 | flux diffusion (1.07) |

### Inside the pass box (E₀ ≤ 2 GJ, v ≤ 500 m/s; 432 rows)

| Row | E₀ (GJ) | Gain | Recovery | v (m/s) | Turn T (keV), β | Dwell vs t(gain 2 at turn power) | No-loss gain | Binds |
|---|---|---|---|---|---|---|---|---|
| Na, 1.0 m, 5e23, 3 cm, C 10, 0.5 keV, N 32 | 1.68 | **0.067** | 0.934 | 425 | 6.0, 0.73 | 0.036 vs 1.36 ms | 0.21 | liner dwell |
| Na, 0.3 m, 5e23, 3 cm, C 10, 0.5 keV, N 24 | 1.28 | 0.063 | 0.920 | 499 | 6.4, 0.74 | 0.031 vs 1.25 ms | 0.18 | liner dwell |
| Na, 1.0 m, 5e23, 3 cm, C 12, 0.5 keV, N 24 | 1.99 | 0.061 | 0.922 | 418 | 6.0, 0.69 | 0.037 vs 1.51 ms | 0.27 | liner dwell |

### Inside E₀ ≤ 5 GJ (878 rows)

| Row | E₀ (GJ) | Gain | Recovery | v (m/s) | Dwell vs t(gain 2) | No-loss gain |
|---|---|---|---|---|---|---|
| PbLi, 0.3 m, 5e23, 3 cm, C 8, 1 keV, N 32 | 4.34 | 0.48 | 0.947 | 168 | 0.094 vs 0.53 ms | 1.43 |
| Na, 1.0 m, 5e23, 3 cm, C 8, 1 keV, N 24 | 4.12 | 0.34 | 0.985 | 530 | 0.029 vs 0.26 ms | 0.49 |
| Na, 0.3 m, 5e23, 3 cm, C 8, 1 keV, N 24 | 4.35 | 0.33 | 0.995 | 642 | 0.025 vs 0.23 ms | 0.43 |

## Flux-loss, vapour and other columns

- **δ/R_min at turnaround** is 0.11–2.99 across the sealed reference rows; it is listed for every row in the JSON table.
  - Under the 2δ/R estimate only 3 rows keep gain ≥ 2, all at E₀ ≫ 5 GJ.
  - With f_dep 0.7, 14 rows keep gain ≥ 2, also all above 5 GJ.
  - No row survives either change inside the mark, because none passes the mark in the first place.
- **Liner speed.** Every gain ≥ 2 row runs at ≤ 334 m/s; none needs more than 500 m/s.
- **Reference wall pressure** reaches 1.05 × the liquid's bulk modulus at most. The incompressible model is out of range (p_w/K > 0.1) in 1,317 rows, > 0.5 in 94 and > 1 in 2. Pb–17Li stays at ≤ 0.21 in the best rows.
- **Wall fluence** (conduction + bremsstrahlung + undeposited α) at R_min is 12–24 MJ/m² on the best five rows and 2.3 MJ/m² on the best in-box row.
- **Vaporised-liner upper bound** (all wall heat to latent heat, at R_min) relative to the compressed plasma's areal mass:
  - 220× to 2.9×10⁵× across rows;
  - 1.9×10⁴× on the best in-box row;
  - 2.9×10⁵× on the overall best.
- **Rotation tax** for an RT-stable inner surface: 43 GJ at R₀ for the overall best (0.21 E₀), and 0.54 GJ (0.32 E₀) for the best in-box row.
- **Recirculating fraction:**
  - Best in-box row: 2.17. The driver energy not returned exceeds the electricity the shot could make.
  - Gain ≥ 2 rows: negative, because the liner returns more than E₀.
- **Polarised single-fill feed at 3 GW.**

  | Rows | Fill per species per shot | Shot rate | Feed per species |
  |---|---|---|---|
  | Overall best three (gain 6.8 / 5.9 / 5.2) | 1.1×10²⁵ / 1.1×10²⁵ / 6.9×10²⁴ | 2.2 / 2.0 / 4.9 ×10⁻³ Hz | 2.4 / 2.2 / 3.4 ×10²² /s |
  | Best three at E₀ ≤ 5 GJ (gain 0.3–0.5) | 2.7–3.5×10²³ | 1.5–2.1 Hz | 5.1–5.7×10²³ /s |

  Both are about 5×10⁵ to 10⁷ times the 4.6×10¹⁶ /s source. The seat's "polarised fuel is not rescued" is confirmed.

## Caveats

- **The seat's hand example does not survive.**
  - Seat B: 55 T, 5 cm, 0.6–0.95 GJ, yield 2.2× stored, dwell about 0.4 ms.
  - Here, at 5 cm and ≤ 2 GJ: dwell is 0.03–0.04 ms and gain ≤ 0.07.
  - The seat's dwell figure is about 10× long for a free, undriven rebound, and its 1.3 m cells shorten L by 3×.
- **This is 0-D.** It has no profile, no compressional shock and no liner instability growth, and it assumes classical χ at the vacuum-compressed B, although β is about 0.5–4 at peak.
- **Flux loss** is the chair's crude 2δ/R estimate. Bremsstrahlung holds effective charge at one even though ash enters pressure and electron density. Restart treats any cached row as a complete material/thickness block, without an input hash. Check block completeness before reuse.
- **Plasma–liner coupling.** The plasma pressure reaches the liner directly (a wall-confined case).
- **Field choice.** B₀ = 55 T/C² is a choice. A stronger seed field would cut early conduction, but it adds field energy to E₀.
