# T-341 · PROTO-SPHERA / plasma centre-post: does a screw-pinch column through the Hill FRC pay its way?

**Under rules (i) and (ii), the best supported columns at 20 V cost 17 to 178 times the allowance across both models.**
- **Current needed.** Our transfer of the published criteria gives a column current of 9–19 MA in the 1 m Hill FRC and 13–27 MA in the 3 GW state. That is a quarter to a half of the FRC's own toroidal current, which is 37.5 / 53.5 MA.
- **Power at that current.** At the column temperatures the papers support (16 eV to a few hundred eV), the column dissipates 1–5 GW in ohmic heating alone. The electrode falls add 0.2–2 GW more at 20–77 V.
- **The pass mark.** It allows 31 MW at 1 m and 90 MW at 3 GW (30% of the auxiliary budget).
- **Range of the miss.**
  - Even with a force-free column that does not radiate, rules (i) and (ii) miss by 36–138 times at 1 m and 17–66 times at 3 GW.
  - In pressure balance at 3.5 T, the best supported columns cost 56 to 178 times the allowance at 20 V, rising to 213 times at the upper end at 77 V.
- **Stage 2 is not triggered.** The best rule (i) or (ii) row at a supported temperature is 56 times over (17 times for a force-free column).
- **The papers' authors saw this.** Hsu & Tang (2006, p. 7) say a plasma centre column "for a 1 GW reactor would probably be on the order of 100 MW" even at a few hundred eV. The Hill host is worse, because it needs MA-class current through an 11–15 m column.

**What a current that fits buys.**
- With a force-free column at 0.3 keV, the largest I_e inside the pass mark is:
  - 1 m: 1.0 MA at a 20 V fall and 0.38 MA at the papers' 77 V sheath, giving q = 0.78 and 0.30 on ψ/ψ_null = 0.5;
  - 3 GW: 2.4 MA and 1.1 MA, giving q = 1.30 and 0.58.
- These currents put I_ST/I_e at 23–100, far from the papers' design range of 2–4. The papers' vacuum-toroidal-beta stability statement is then violated by a factor of about 50 (β_T0 ≈ 43 at q = 1, against 0.72–0.84).
- So a column cheap enough to afford gives a little q and none of the stability the papers claim.

**The cathode and the column itself also fail.**
- The required currents through an electrode of the column's cross-section load it at 51–149 MA/m², against PROTO-SPHERA's design emission of 0.8 MA/m² (80 A/cm²; 1 MA/m² demonstrated). That is 64–187 times over. Holding 80 A/cm² at 9.4 MA needs 11.7 m² of emitter.
- The column's own kink safety factor is q_col ≈ 0.02–0.04. PROTO-SPHERA runs its 60–70 kA column kink-unstable on purpose, to inject helicity, and has no reactor-current analogue.

## Stage 0 · what the papers say

| Item | Value | Where |
|---|---|---|
| Design ratio I_ST/I_e | 2–4: I_e = 60 kA, I_ST = 120–240 kA | Alladio 2006, p. S614 |
| Design ratio I_ST/I_e | 4: I_CP = 70 kA, I_ST = 280 kA | Alladio 2024, p. 5 |
| Design ratio, sustained | 4: I_ST = 4I_e = 240 kA | Alladio 2006, p. S621 |
| Electrode voltage | 200 V | Alladio 2006, abstract p. S613 and p. S614 |
| Cathode fall | sheath 77 V (from the PROTO-PINCH testbench): 0.65 MW at 8.5 kA, 4.6 MW at 60 kA | Alladio 2006, pp. S619–S620 |
| Total electrode drop | 170–220 V | Alladio 2006, p. S620 |
| Breakdown voltage | 80–300 V | Alladio 2024, p. 4 |
| Flat-top voltage | 200 V (argon), 220 V (hydrogen) at 10 kA in Phase 1 | Alladio 2024, pp. 5–6 |
| Emission density | 100 A/cm² demonstrated; design je ≤ 80 A/cm² over a ribbon of radius 0.4 m and width 3 cm, so I_e ≈ 60 kA | Alladio 2006, p. S614 |
| Column radius and temperature | ρ_pinch(0) = 0.277 m, T_e = 3.8 eV, ohmic 80 kW at 8.5 kA, over a 4 m connection length, Z_eff 2, ln Λ 8 | Alladio 2006, p. S619 |
| Column radius and temperature | T_e = 16–36 eV, ρ_pinch(0) = 0.11–0.04 m, ohmic 2.4–5.4 MW at 60 kA | Alladio 2006, p. S620 |
| Column radius | midplane diameter 7 cm | Alladio 2006, p. S614 |
| Column temperature, ST-PCC | 100–200 eV targeted | Hsu & Tang 2006, PDF p. 4 |
| Column temperature, reactor | "a few hundred eV" | Hsu & Tang 2006, PDF p. 7 |
| Stability: the column | kink-stable at q_SP > 2 (8.5 kA); unstable at 60 kA (q_SP ≪ 1) by design | Alladio 2006, pp. S615, S619 |
| Stability: the torus | "The most relevant parameter appears to be the current ratio I_ST/I_e". The ⟨β⟩ limit falls from 25–30% at I_ST/I_e ≈ 1 to 14–16% at 4. The vacuum toroidal beta limit (B_T0 from I_e on the geometric axis) is 25–30% at 0.5 and 72–84% at 4. Pressure-driven modes appear for I_ST/I_e < 3; above that, the column kink drives the ST tilt. | Alladio 2006, pp. S621–S622 |
| Stability, 2024 restatement | 21–26% at ratio 1 to 14–16% at ratio 4; β_T0 28–29% at 0.5, 72–84% at 4 | Alladio 2024, p. 5 |
| Stability, ST-PCC | q > 1 throughout needs elongation 2–3; above 1.67 stability needs λ below the n = 1 eigenvalue | Hsu & Tang 2006, PDF p. 5 |
| Reactor extrapolation | none in either Alladio paper. Hsu & Tang: concept-exploration column of "several hundred kA" and "tens of MW" (PDF p. 6); "~100 MW" for a 1 GW reactor even at a few hundred eV (PDF p. 7) | Hsu & Tang 2006 |

**Page conventions.**
- Alladio 2006: journal page = PDF page + S612.
- Alladio 2024 version of record: journal page = PDF page − 1, because of the IOP cover.
- Hsu & Tang: PDF pages of the arXiv v1.

**Neon's lead, checked against the papers.**
- **"Ideal MHD stability up to ⟨β⟩ ~ 1 without a close-fitting shell."** The ⟨β⟩_vol = 1 result is for un-relaxed Chandrasekhar–Kendall–Furth force-free equilibria (Alladio 2024, p. 3 and Appendix C), not for PROTO-SPHERA. PROTO-SPHERA's own ⟨β⟩ limit is 14–30%.
- **"Promptly lost alphas drive part of the poloidal current."** This is not in either Alladio paper on file: the text has no alpha or reactor discussion. Unsupported.
- **"⟨β⟩_ST ≈ 102%."** Not found.
- **Citation.** The 2024 paper is Plasma Phys. Control. Fusion 66 035011, not 025008.

## Stage 1 · required current

The Hill field is the T-231 form, and the column field is B_φ = μ₀I_e/(2πr). ⟨p⟩ = 2.25 MPa in both hosts. q is per poloidal turn on ψ/ψ_null = 0.5 by field-line integration, and is 0.779 per MA at 1 m and 0.547 per MA at 3 GW.

| Rule | I_e, 1 m (MA) | I_e, 3 GW (MA) | q on ψ/ψ_null = 0.5 | I_ST/I_e |
|---|---|---|---|---|
| (i) ratio 2 | 18.75 | 26.72 | 14.6 | 2 |
| (i) ratio 3 | 12.50 | 17.82 | 9.7 | 3 |
| (i) ratio 4 | 9.38 | 13.36 | 7.3 | 4 |
| (ii) β_T0 ≤ 0.84 (ratio 4) | 9.17 | 13.07 | 7.1 | 4.09 (self-consistent) |
| (ii) β_T0 ≤ 0.72 (ratio 4) | 9.91 | 14.12 | 7.7 | 3.79 |
| (ii) β_T0 ≤ 0.29 (ratio 0.5) | 15.61 | 22.25 | 12.2 | 2.40 (not self-consistent: ratio 0.5 would need 75 / 107 MA) |
| (iii) q = 1 | 1.28 | 1.83 | 1 | 29.2 |
| (iii) q = 2 | 2.57 | 3.66 | 2 | 14.6 |

The papers' stability statement and their design ratio meet at about I_ST/I_e = 4, which gives q ≈ 7 on the half-flux surface of the Hill FRC. q = 1–2 needs only 1.3–3.7 MA, but at that current β_T0 ≈ 10–43, far outside the papers' stable range.

## Stage 1 · column power against the pass mark

The column runs over 2c plus two 0.5 m gaps: 11 m at 1 m and 15.25 m at 3 GW.

**Model.**
- Spitzer parallel resistivity from the NRL formulary: η⊥ = 1.03 × 10⁻⁴ Z ln Λ T_eV^−1.5 Ω m, η∥ = η⊥/1.96.
- Z_eff = 1.2 and ln Λ = 24 − ln(√n_cm⁻³ / T_eV). This gives ln Λ = 10.5 at 0.3 keV and 15.7 at 10 keV under pressure balance.
- Density from pressure balance n(T_e + T_i) = B₀²/2μ₀ with the axial Hill field.
- Bremsstrahlung 5.34 × 10⁻³⁷ Z_eff n² √T_keV W/m³; electrode power I_e × V.
- Best case over column radius 0.05, 0.1, 0.2 a; temperature 16, 36 eV and 0.1, 0.3 (supported) or 1, 10 keV (not supported); fall 20, 50, 77, 100, 170, 200 V.
- The force-free columns omit bremsstrahlung, since PROTO-SPHERA's column is modelled force-free with p ≈ 0 (Alladio 2006, p. S617).

| Host / rule | I_e (MA) | Best supported, pressure balance | Force-free, supported, 20 V | Force-free, 77 V | Best at 10 keV, 20 V (unsupported) |
|---|---|---|---|---|---|
| 1 m, (i) ratio 4 | 9.38 | 2,413 MW (78×): ohmic 978, brems 1,247, electrode 188 | 1,166 MW (38×) | 1,700 MW (55×) | 202 MW (6.5×) |
| 1 m, (ii) β_T0 0.84 | 9.17 | 2,367 MW (76×) | 1,120 MW (36×) | 1,643 MW (53×) | 197 MW (6.3×) |
| 1 m, (i) ratio 2 | 18.75 | 5,535 MW (178×) | 4,288 MW (138×) | 5,357 MW (172×) | 412 MW (13×) |
| 1 m, (iii) q = 1 | 1.28 | 397 MW (13×) | 44 MW (1.4×) | 117 MW (3.8×) | 28 MW (0.9×) |
| 3 GW, (i) ratio 4 | 13.36 | 5,135 MW (57×): ohmic 1,356, brems 3,511, electrode 267 | 1,623 MW (18×) | 2,385 MW (26×) | 296 MW (3.3×) |
| 3 GW, (ii) β_T0 0.84 | 13.07 | 5,071 MW (56×) | 1,560 MW (17×) | 2,305 MW (26×) | 290 MW (3.2×) |
| 3 GW, (i) ratio 2 | 26.72 | 9,470 MW (105×) | 5,959 MW (66×) | 7,482 MW (83×) | 595 MW (6.6×) |
| 3 GW, (iii) q = 1 | 1.83 | 663 MW (7.4×) | 62 MW (0.69×) | 166 MW (1.85×) | 41 MW (0.46×) |

- **Which term dominates.** At supported temperatures, ohmic dissipation dominates the force-free column. Electrode power dominates only in an unsupported 10 keV column.
- **Rule (iii).** The only rows that reach the pass mark are rule (iii) q = 1–2 rows, with a force-free column or at 10 keV. Those currents are outside the papers' stability statement, and the pass mark is set on rules (i) and (ii).

**Largest I_e inside the pass mark, and the q it buys on ψ/ψ_null = 0.5.**

| Column | 1 m | 3 GW |
|---|---|---|
| Pressure balance, ≤ 0.3 keV | none: the column's bremsstrahlung alone is over the budget | none |
| Force-free, 36 eV, 20 / 77 V | 0.36 / 0.25 MA, q 0.28 / 0.20 | 0.77 / 0.59 MA, q 0.42 / 0.32 |
| Force-free, 0.3 keV, 20 / 77 / 200 V | 1.00 / 0.38 / 0.15 MA, q 0.78 / 0.30 / 0.12 | 2.37 / 1.06 / 0.44 MA, q 1.30 / 0.58 / 0.24 |
| 10 keV (unsupported), 20 / 77 V | 1.54 / 0.40 MA, q 1.20 / 0.31 | 4.44 / 1.17 MA, q 2.43 / 0.64 |

## Gates

- The Hill form matches T-331's field to 3.6 × 10⁻¹⁵.
- I_φ by quadrature: −3.5 × 10⁻⁶ relative.
- ⟨p⟩ by quadrature: −8.6 × 10⁻⁹ relative.
- q: zero at zero current; exactly linear in I_e; 1.5 × 10⁻¹⁰ change on doubling the field-line resolution.
- A separate test confirms the field-line q against a contour quadrature of μ₀I_e/(4π²)∮dl/(r²B_p) to 0.1%.
- 7 tests pass.

**Slips during the build (all in checks, none in results).**
- The first gate run used c² for the ellipsoid volume in the ⟨p⟩ check and failed. Fixed.
- Two test bounds were wrong: ln Λ at 10²⁰ m⁻³ and 1 keV is 14.8, not above 15; and the inversion case first picked a column whose bremsstrahlung alone exceeds the budget. Fixed.

## Caveats

- This is a 0-D screen. The column field is kinematic, no equilibrium with a centre column is solved, and a column on the axis changes the topology from a Hill vortex to a torus.
- Pressure balance with the axial Hill field is one choice of column density. The force-free columns bracket it from the other side.
- Spitzer η∥ uses the Z = 1 parallel factor 1.96 with Z_eff 1.2.
- Stage 2 (alpha orbits with the column field) was not run, because it was not triggered.

## Where it lives

- **Data:** [`t341_centre_post.json`](t341_centre_post.json).
- **Code:** [`scripts/t341_centre_post.py`](../scripts/t341_centre_post.py), with tests in [`tests/test_t341_centre_post.py`](../tests/test_t341_centre_post.py).
- **Papers:**
  - Alladio 2006: `papers/Alladio_2006_NF46_S613_Proto_Sphera_Design_Multi_Pinch.pdf`
  - Alladio 2024, version of record: `papers/Alladio_2024_PPCF66_035011_Proto_Sphera_Jet_Torus_VoR.pdf`
  - Alladio 2024, accepted manuscript: `papers/Alladio_2024_Proto_Sphera_Jet_Torus.pdf`
  - Hsu & Tang 2006: `papers/Hsu_Tang_2006_Spherical_Tokamak_Plasma_Center_Column.pdf`
  - Text extracts with the same names are in `notes/`.
- **Compute:** CPU only; 3 s for the run and 14 s for the tests.
