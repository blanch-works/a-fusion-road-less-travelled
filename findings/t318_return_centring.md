# T-318 · Does the three-semicircle return centre its legs, and can a shaped winding pay its debt?

Deterministic CPU, 80 s.
- Data: [`t318_return_centring.json`](t318_return_centring.json).
- Code: `scripts/t318_return_centring.py`. It imports the T-312 module unchanged.
- Tests: `tests/test_t318_return_centring.py`, 9 passing.
- Specification: [`notes/t315_return_stability.md`](../notes/t315_return_stability.md) (Astra reviewer A): §1, §2, the #1 paragraphs of §2.1, §3 items 1–4 and §7 rows 0–1.

The field model is T-292's paraxial map on the T-312 axis, with T-312's 3 GW normalisation (p_pk 0.653 MPa, n_pk 5.94e19, β_leg 0.182). The thin string and the winding propagation are the note's leading-order screens. No Biot–Savart solve, finite-β equilibrium or fixed-wall m = 1 surface solve was done.

## What it says

**The interchange debt is as the note tabulates.** By segment, in the T-315 convention, G = −a⁴C and J = P G at P = 1.307 MPa. An independent check from the field-line curvature integral on the paraxial map agrees to 6e-6 in every segment, including the joins. The rigid-mode quotient gives 69,300 /s.

**The uncorrected return does not centre its legs, so it is parked.** Each return has M1 = 221.46 m (field-weighted 27.68 m), and the returns have opposite signs. At full pressure each return therefore shifts the axis by 0.84 m in leg labels, or 0.51 a. Even the best common matching leaves 0.256 a in both legs (0.128 a at half pressure), against the 0.1 a cut.
- Cancelling the shift locally inside a return needs a peak transverse field of 0.072 T at 12 T.
- A constant tilt over the return needs 0.041 T.
- The five-semicircle control centres the legs to 1e-14. It costs a 871.6 m circuit (+263 m at 12 T), C 0.378 /m and +129 MW of radiation (+110 MW with the profile).

**No shaped-winding row passes the rejection rule.** Five of the 18 rows reach the buffered well (C ≤ −0.147 /m). All five put the edge 6–25 cm outside the 1.322 m wall, and all need 9.7–16.2 T of sextupole at the 2.32 m winding radius. No row within the 5 T harmonic flag gets below 0.088 /m. The trial fails on size, not symmetry:
- each pulse map resets to 1e-12 at first order and 1e-13 at second order;
- the angular cancellation holds to 2e-14.

The restrained helical variant (§7 row 1) is therefore not triggered.

## (i) Debt by segment (T-312 return, log-B ramps)

| Segment | U₀, m | C, /m | G, m³ | J, MJ | G leg-trapped, m³ | J leg-trapped, MJ | G field-line, m³ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Each leg | 150 | 0 | 0 | 0 | 0 | 0 | 0 |
| Each of four ramps | 9.349 | 0.05403 | −0.3947 | −0.516 | −0.3578 | −0.467 | −0.3947 |
| Each of six semicircles | 10.175 | 0.01615 | −0.1180 | −0.154 | 0 | 0 | −0.1180 |
| Four ramps | 37.396 | 0.21612 | −1.5787 | −2.063 | −1.431 | −1.870 | −1.5787 |
| Six semicircles | 61.049 | 0.09692 | −0.7080 | −0.925 | 0 | 0 | −0.7080 |
| **Total** | **398.445** | **0.31304** | **−2.2867** | **−2.988** | **−1.431** | **−1.870** | **−2.2866** |

How the columns were computed:
- **Leg-trapped.** Weight f(q) = (3q + q³)/4, q = √(1 − b/4). The by-parts form (weight (3q + 1/q)/4) and the direct form agree to 1e-6. The trapped share of the ramp debt is 0.906; the note said about −1.45 of −1.58.
- **Field-line column.** (a⁴/r)⟨∫ g₃ κ_line·R_r ds⟩_θ at r = 0.01 and 0.02 m, extrapolated to r = 0. It differs from −a⁴C by at most 6e-6 relative (ramps), and by 7e-7 in the turns.

**Growth rulers.** Machine inertia I = ∫ds/b² = 343.2 m, ρ_pk = 2.48e-7 kg/m³:

| Ruler | Value |
|---|---:|
| Rigid quotient γ₁ (closed form and r-quadrature agree) | 69,321 /s |
| Local quotient γ_loc at 0.5 a | 35,797 /s |
| Local quotient γ_loc at 0.8 a | 115,479 /s |

The T-312 proxy (35,060 /s) is a different number with a similar value at a/2. It uses three different inputs:
- V₀ = 398 m for the inertia instead of I (a factor 1.161);
- n₀ instead of n_pk in ρ (a factor 0.842);
- no 1/(1 − x⁴) factor (1.067).

The ratio of the local quotient to the proxy is 1.021.

## (ii) Centring

**Curvature moments.**
- Per pulse: M0 = π u_i and M1 = 0 to rounding.
- Per return: M0 = 0 (1e-15). M1 = (−110.73, +191.79) m (|M1| = 221.460 = π d √3, d = 12π + 3) in return 1, and exactly the negative in return 2.
- Field-weighted (κ/b^1.5): |M1| = 27.683 m.

**Thin string.** The screen is Y = √b Δx with Y″ = −β_leg κ/(6 b^1.5), periodic round the circuit, with the common constants A + B s.
- B comes out at 1e-16, so neither leg is tilted.
- A is chosen by the smallest enclosing circle of the leg offsets ("best matching").
- "Edge displacement" is the shift of the edge that this uniform matching causes. The pressure part of the shift has a (1 − x⁴) profile in the turns, so it moves the axis and not the edge.

| Construction | Pressure | Shift per return / a | Best leg offset / a | No correction (leg 2) / a | Edge displacement / a | Peak local steering, T | Constant tilt over return, T | Constant tilt over a 3 T leg, T | In-turn excursion, m |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Three semicircles | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Three semicircles | ½ | 0.256 | **0.128** | 0.256 | 0.128 | 0.036 | 0.021 | 0.0084 | 0.21 |
| Three semicircles | full | 0.512 | **0.256** | 0.512 | 0.256 | 0.072 | 0.041 | 0.017 | 0.42 |
| Five semicircles | full | 1e-14 | **1e-14** | 1e-14 | 1e-14 | — | — | — | 0.36 |

Under the cut, the uncorrected perturbative construction is **parked** at both ½ and full pressure. The physical veto still needs the fixed-wall m = 1 surface solve that the note asks for. The peak local steering field (0.072 T) is the same number as T-312's δB/B scale at n_pk (0.0716). This is an algebraic identity: both are 2μ₀ p_pk P_prefix/9 in these units.

**Five-semicircle control.**
- **Shape.** The pulse curvature directions are 144°, −72°, 0°, 72° and −144°. The centre spacings are d, φd, φd, d, so there is a 12 T insert of 25.15 m between pulses 2–3 and between 3–4.
- **Closure.** Built with the same machinery, it closes with its reflected partner (reflection line 90°): 6e-14 m, frame 5e-16 rad.
- **Cancellation identities.** Σe^{iψ} and Σe^{2iψ} are both 2e-16, as are |∫κ/b^1.5| per return and the C anisotropy.
- **Size.** The return is 253.8 m, the circuit 871.6 m, and the legs are 94.5 m apart.
- **Clearance.** No overlap: every pair of points more than 24 m apart along the circuit clears both envelopes by at least 15.7 m.
- **Debt.** C = 0.3776 /m (bends 0.1615, ramps 0.2161), G −2.759 m³, J −3.604 MJ. That is 21% more debt than the three-semicircle return.
- **Radiation** at 24 keV under the T-312 rule: 276.2 MW at full n₀ against 147.1 MW, or 236.4 MW against 125.9 MW with T-312's frozen profile.

A gate checks the builder: with T-312's three pulses it reproduces T-312's frame to 3e-16 and its axis to 8e-17.

## (iii) Shaped-winding grid (2 m slope-cap ramps, 12 T turns)

**Ramp.** The slope-cap ramp gives C = 0.11776 /m for the four ramps, against 0.21612 for the log-B baseline. Quadrature and the closed form agree, with ∫F² = 0.41953. The caps raise the field derivatives: max b″ is 1.02 /m² (log-B 0.17) and max b‴ is 2.57 /m³ (log-B 0.11). The coil-clearance check of these caps was not done.

**Verification.**
- With the propagation at K = 0, d_q = 0, the round C (bends) matches T-312's to 1.4e-12, and the linear-only internal δB/B is T-312's 0.0716.
- Halving the RK4 step (0.02 to 0.01 m) changes C by at most 1.2e-11.
- The angular cancellation (|C₁₁ − C₂₂|, |C₁₂|) is at most 1.9e-14, and the prefix at the end of each return at most 8e-14.

**Row columns.**
- **Centring and reshaping** are the second-order map residuals in the legs. They are 1e-13 or smaller for every row, so the leg offset is the §(ii) pressure shift, which the winding does not change at this order.
- **δB/B** uses T-312's edge formula with the worst prefix plus a·|traceless partial quadratic|. The m = 1 and m = 2 partial currents are added, so this is an upper bound for the peak.
- **R_max** is the largest physical radius of the |X| = a edge anywhere in the turns, against the 1.322 m wall.
- **Harmonics** are the peak ideal quadrupole B|σ′|r and sextupole B|c + t/4|r²/2 at r = 2.32 m.
- **Single-valuedness**: every row's map is single-valued, with a minimum Jacobian ratio of at least 0.50.

**Rows.** The rows that reach the well, the best, and the K = 0.2 rows that stay inside the 5 T flag:

| d_q | K, /m | C total, /m | C bends, /m | δB/B | R_max, m (wall 1.322) | Quadrupole, T | Sextupole, T | Fails |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.2147 | 0.0969 | 0.075 | 0.843 | 0 | 0.60 | well |
| 0.25 | 1.0 | −0.084 | −0.202 | 0.067 | 1.304 | 2.3 | 16.2 | well |
| 0.40 | 0.2 | 0.103 | −0.015 | 0.056 | 1.253 | 3.7 | 3.2 | well |
| 0.40 | 0.6 | −0.083 | −0.201 | 0.059 | 1.336 | 3.7 | 9.7 | well, wall |
| 0.40 | 0.8 | −0.175 | −0.293 | 0.060 | 1.387 | 3.7 | 12.9 | wall |
| 0.40 | 1.0 | −0.268 | −0.386 | 0.061 | 1.442 | 3.7 | 16.2 | wall |
| 0.50 | 0.2 | 0.088 | −0.030 | 0.054 | 1.381 | 4.6 | 3.2 | well, wall |
| 0.50 | 0.6 | −0.157 | −0.275 | 0.060 | 1.457 | 4.6 | 9.7 | wall |
| 0.50 | 0.8 | −0.280 | −0.398 | 0.063 | 1.504 | 4.6 | 12.9 | wall |
| 0.50 | 1.0 | **−0.403** | −0.520 | 0.067 | 1.573 | 4.6 | 16.2 | wall |

- **Best C**: d_q 0.5, K 1.0. Regaining the 0.5 m gap would put the winding at 3.07 m, where the sextupole is 28 T.
- **Cheapest row that passes**: none.
- **Cheapest row that reaches the well**: d_q 0.5, K 0.6. It has a 9.7 T sextupole and its edge sits 13.5 cm outside the wall.
- **K = 0** (a pure quadrupole squeeze) lowers the bends' C from 0.097 to 0.070 at d_q 0.25; at d_q 0.5 the stretch cost takes it back to 0.093.

**Inward shift per unit sextupole strength.** At the pulse centre, the measured θ-mean inward shift per unit K is the thin-lens (a/2)² sinh(2d_q)/2 to 1e-12 in every row: 0.300 m² at d_q 0.4. The chair's break condition (more than twice thin-lens) is not met.

## Against the note

**Reproduced as written:**
- the §1 table;
- I ≈ 343 m and the growth rulers;
- M1 = 221.5 m at (−111, +192) m, with −H M1 = −M1;
- 0.42 m at 12 T, 0.84 m in leg labels, about 0.25 a per leg;
- steering "0.05–0.1 T": 0.072 T peak local, 0.041 T constant tilt;
- the five-semicircle construction, its +263 m and its +129 / +110 MW;
- C_total 0.2147 /m with the slope-cap ramps;
- the thin-lens 0.300 K m at d_q 0.4;
- the major semi-axis 0.822 e^0.4 = 1.230 m at K = 0;
- the buffered-well demand K ≈ 0.74 /m at d_q 0.4 (note: 0.77).

**Close but not exact:** the leg-trapped ramp debt is −1.431 m³, against the note's "about −1.45".

**Not done:**
- the fixed-wall m = 1 surface solve, so the centring park is not a physical veto;
- the coil clearance of the slope caps;
- the check of the cumulative current by independent field-line differences.

**Definitions not fixed by the note:** "edge distortion" is read here as the edge shift of the uniform matching, and the grid's δB/B adds the m = 2 partial current to T-312's m = 1 scale.
