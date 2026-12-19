# T-364: three Council 19 first screens (W2 ejector, P1 electron pocket, B4 Alfvén gate)

Spec: [council19_kill_round.md](../notes/council19_kill_round.md), section-2 rows W2 (cluster 13), P1 (cluster 05) and B4 (cluster 11). Driver: [t364_exit_pocket_gate.py](../scripts/t364_exit_pocket_gate.py). Data: [t364_exit_pocket_gate.json](t364_exit_pocket_gate.json). Tests: [test_t364_exit_pocket_gate.py](../tests/test_t364_exit_pocket_gate.py).

## W2: shallow-plug alpha-wave ejector (seat C concept 1, cluster 13)

**Verdict: for the sampled spectrum, not killed, but it does not earn the next step.**
- Not killed: escape above 150 keV with a perfect exit at every contact of every valid line is 0.978, against the 0.88 kill mark.
- No next step. The corrected return set reaches 0.744634 against 0.88 ([T-387 A](t387_review5_checks.md)). Each line needs ≥65% electron and <20% fuel share of positive local D, T and electron dissipation, hence >80% electron share for a resolved denominator. These cuts measure neither delivered power nor the split across a mixture.

### Host
- T-350 archive row `/reflector_ideal/R20_separated/rows/0`: the x = 2 plain-tandem row of A7.
- Parameters: T_e 45 keV, eΦ_i 60 keV, choke ratio 20, plug ratio 3.07, 1.25 T, κ 0.
- The row assumes the fuel return is capped at 78 s (d = 0.01282 /s).
- The ledger reproduces the row's P_ext of 121.59 MW exactly.
- Alpha fraction, computed with the T-360 proxy: 2.365% of n0. The fast-alpha pressure is 0.217 MPa, and the proxy and the stored β_c agree to 1e-4. No seat value was supplied, so this one is used.

### Step 1: waves (`t356_alpha_waves.py t364`, 12 units, 107 s of CPU)
- Growing lines: 10, all kinetic and alpha-driven. Six have resolved electron shares ≥75%. The archived eight include two round-off ratios at phase speed 1.813c. The return filter replaces those two with the two zero-fuel lines previously excluded (T-387).
- Controls: zero growing lines in both the Maxwellian and the isotropic slowing-down controls.
- Largest growth rate: γ = 2.07e-4 Ω_α (line n = 3, k⊥ρ_D = 10).
- Two lines are funded, meaning 2γ exceeds the leakage rate ν_out:

| Line (n, ω/Ω_α) | k⊥ρ_D | 2γ/ν_out | η_e | η_DT |
|---|---|---|---|---|
| (3, 3.0587) | 10 | 2.04 | 0.34 | 0.66 |
| (3, 3.0941) | 6.81 | 1.01 | 1.00 | 1e-7 |

- Closure is at most 8.4e-13 on the growing roots.
  - The 2.25 figure under `closure_max` comes from a non-growing root and plays no part here.

### Step 2: first contact with the natural exits (T-358/T-360 machinery)
Setup:
- Mask: two-face, rt 20, rp 3.07, eΦ_i 60 kV, Z 2.
- Geometry and field: 300 m, 1.25 T.
- Slowing time 3.21 s.
- Scores are computed on the 160² and 320² grids.
- The variants are base, double width, and the κ = 3.2 sidelobe stress.

The stress saturates here, as it did in T-360: kicks reach 1.3e5 keV and nearly every cell becomes a kick cell. It is given no weight, so the bound used is the larger of base and double at 320², plus the 160→320 drift, plus 0.02.

The score is escape above 150 keV:
- Upper variant: a contact leaves carrying its whole energy.
- Lower variant: K⊥ is drained to the escape boundary first.
- Natural exits count if they leave above 150 keV.

| Line set | Base | Double | Bound | Clears 0.88 |
|---|---|---|---|---|
| none (natural exits only) | 0.279 | 0.279 | — | — |
| all 10 valid lines (kill test) | 0.887 | 0.957 | **0.978** | yes, even at base width |
| 2 funded lines | 0.844 | 0.899 | 0.921 | upper bound only, width-dependent |
| funded lines passing the shares: (3, 3.0941) | 0.567 | 0.627 | 0.649 | no |
| corrected 6 passing local cuts (5 need return, T-387) | 0.618 | 0.723 | **0.744634** | no |

- The lower (drained) variant agrees with the upper to 1e-4 on every original set: contacts sit at high K∥, so the drained energy stays above 150 keV.
- The any-exit score is 0.002–0.006 above escape-above-150 keV.

### Helium mark
- Original axial-only τ_He from the T-362 operator at this mask and x = 2:
  - mean first exit 8.445 s (meshes 1 and 2 give 9.26 and 8.85 s, then first-order extrapolation);
  - principal lifetime 8.42 s.
- T-362 originally gave ash 0.0516 without an ejector. T-376 supersedes this point with 8.562 s and 0.0523, 4.7% above 0.05.
- At 8.445 s, 1 − 0.05/(a τ_He) = 0.291, so the mark is max(0.88, 0.291) = **0.88**.
  - Recheck the ash term and the original natural exit fraction (0.30 before 45 keV) before reuse. The share-limited 0.744634 still misses 0.88.

### Plant price at x = 2 (T-350 ledger)
How the heating cut is priced:
- The ejector carries extra birth energy out: ΔE_out, as a fraction of 3,520 keV, measured against the natural-exit control.
- That alpha heating, ΔH = D · 3,520 keV · ΔE_out, is removed from the ledger.
- The removed heating is split h_e to electrons and 1 − h_e to ions. Nothing else changes.
- ΔE_out for all lines is 0.787 (upper) and 0.252 (lower, drained). The drained remainder goes to the wave and from there to the bath.

The prices below are minimum P_ext over T_e (30–180 keV) and κ (0–1). The four product marks are those of T-362's reopt:

| Fuel loss | Heating cut | Min P_ext (MW) | At the row (T_e 45, κ 0) | Product marks kept |
|---|---|---|---|---|
| A7 return (78 s cap) | none | 102.3 | 121.6 | H2, B4, A5, D3 (all at κ = 1) |
| A7 return | lower, 0.252 | 131.2 | 138.1 | all four |
| A7 return | upper, 0.787 | 235.2 | 304.4 | all four (A5 best 2.35) |
| host's own fuel lifetime | none | 1,573 | 2,130 | none (A5 best 0.59) |
| host's own fuel lifetime | lower | 1,725 | 2,282 | none |
| host's own fuel lifetime | upper | 2,046 | 2,603 | none |

- Side by side, T-362's re-optimisation inside the separated ash cap (x ≤ 1.985, host's own fuel lifetime): min P_ext 1,602 MW, no product mark.
- Even at the upper heating cut, the ejector does not move the verdict. The price rests entirely on A7's ideal fuel return.
- The estimated ash relief at an exit fraction of 0.29 used the original axial-only lifetime. It needs reassessment at the T-376 lifetime.

### Reading
- For the sampled spectrum the ejector reaches 0.88 only by counting lines that assign about two thirds of local positive dissipation to fuel ions, or lines that are not funded.
- Under the shares condition it reaches 0.744634 (0.795972 even crediting the two unresolved lines).
- Ash is not the binding constraint at this corner; the 0.88 mark is.
- The combination keeps all four product marks only on A7's 78 s fuel return. On the host's own fuel lifetime it keeps none.

### Gates and cost
- Regression: the T-356 refactor (row table, tag, cap) and the new T-358 `w2` target kind leave T-356, T-358 and T-360 unchanged; their 12 tests pass. The `exit` kind's boundary data equal the old ones (test).
- CPU: step 1 107 s, step 2 60 s (final run; the first run without the share subsets took 46 s), against a 12-minute cap.

## P1: local electron pocket (seat A concept 1, cluster 05)

**Verdict: ideal capacity passes. T-366 withdrawn. Paid budget unresolved and supply unshown (T-382).**
- On the conservative zero-fill fit, free full occupancy of the admitted pocket orbits lowers the least power from 125.10 to **80.09 MW** at 64 bins (doubled orbit sets), a 45 MW saving against the 5.1 MW mark.
- At 32 bins it lowers 113.96 to 71.48 MW.
- The pocket cannot touch the frozen-fuel case: with trapped fuel kept, the minimax stays at 9.572 (32 bins) and 12.367 (64 bins) with or without the pocket. Upstream bin 2 is not reachable from it, as the kill round said.
- Everything here is on frozen baths. Occupancy is free and unreplenished (P2 pitch flux tested separately in T-366), and there is no pump solve (T-359 stays parked).

### Method
The T-354 ridge field is rebuilt with the archived code: 12 T ridge on b→p, drawn Φ, doubled orbit sets and the regular ones.

The new pocket columns in `pocket_columns` cover the two sets that `electron_columns` drops:
- **A:** closed runs from the K∞ ≥ 1 keV rows whose T-side turning cell is past bin 15.
- **B:** every closed run from new rows with K∞ between −max eΦ and 1 keV, with K_local ≥ 0. Each row is normalised by its largest p∥²c², a positive fixed normaliser. It cancels in the time-fraction columns.

The ceiling on each column:
- It is the T-322 warm bath, extended as a Maxwellian in total energy: 120 keV, uncut N_T_WARM e^{(Φ−180)/120}, so f ∝ e^{−K∞/T}.
- It is filled over the column's (W, κ) cell, using the relativistic phase space 2π Δκ ΔW E/(p∥c) per face and the tube volume 2π a² B_c dz/B.
- The NR limit reduces to the Maxwellian measure (1/√π) T^{−3/2} e^{−K/T} dK⊥ dK∥/√K∥.

Phase space T-322 already counts as connected is then subtracted:
- the run's time share on faces where that (W, μ) lies in the warm bath's counted band C < ε − H < D (b..O);
- or where it lies above the cold bath's running barrier from the T end.

Size of the new sets:
- Doubled orbit sets: 128,808 columns (100,592 in A, 28,216 in B). Ceiling 9.77 n0·m³ before subtraction, 5.61 n0·m³ after; on average 37% of a column was already counted.
- Regular orbit sets: 32,268 columns, with nearly the same totals.

The refit is T-354's ridge row (finite ions in both families plus ring electrons, no upstream electrons) with the pocket block added at zero cost and capped columns:
- minimax t, the gate t with stations at 10%, and the finite-column gate;
- least power in both electron brackets;
- 32 and 64 bins, trapped fuel at scale 1 and 0.

### Gate
With the branch off, the archived code reproduces the T-354 ridge figures exactly:

| Run | t | Least power, conservative / optimistic (MW) |
|---|---|---|
| doubled, 32 bins | 0.51617 | 113.961 / 91.493 |
| doubled, 64 bins | 0.51975 | 125.104 / 99.969 |
| regular, 32 bins | 0.51617 | 125.874 / 96.843 |
| regular, 64 bins | 0.51975 | (finite gate 1.105, no power) |

### Results (zero trapped fuel)
| Orbit sets, bins | Least power without pocket (MW) | With free full occupancy (MW) | Pocket inventory used | Peak pocket density |
|---|---|---|---|---|
| doubled, 32 | 113.96 | 71.48 | 0.505 n0·m³ (9.0% of ceiling) | 0.046 n0 at bin 20 |
| doubled, 64 | **125.10** | **80.09** | 0.474 n0·m³ (8.4%) | 0.049 n0 at half-bin 41 |
| regular, 32 | 125.87 | 78.01 | 0.495 n0·m³ (8.8%) | 0.046 n0 at bin 20 |
| regular, 64 | none (finite gate 1.105) | infeasible (finite gate still 1.105) | — | — |

- With the pocket the two electron brackets coincide: the optimum uses no priced ring electrons, so the remaining power is the ions' replacement cost.
- The minimax and gate t do not move. The pocket removes the priced ring electrons; it does not repair the charge-fit bins that bind t.

### Desk check (bin 20, 32 bins)
| Quantity | Value |
|---|---|
| Needed at bin 20 | 0.02190 n0 (kill round: 0.0219) |
| Φ at bin 20 | 32.1 kV |
| Whole negative-energy ball (hand bound), at 32.1 kV | 0.00992 n0 |
| Whole negative-energy ball (hand bound), at 33 kV | 0.01037 n0 (kill round: ≈ 0.010) |
| Set B at bin 20 after subtraction (T-382, 1,024) | 0.00409 n0 below zero + 0.00024 n0 from 0 to 1 keV |

- The hand bound is right for the negative-energy part: on its own it cannot supply bin 20.
- Set A contains positive-energy closed runs turning past bin 15, between the dip and the ridge. The original bin-20 ceiling of 0.0507 n0 after subtraction covers sets A and B together.
- The kill round's point value could not see this part, as its own row warned.

### Reading
- The bound is generous on three counts: occupancy is free, it is held at the warm bath's own phase-space value, and nothing replenishes it.
- What it shows is that the pocket's phase space is large enough, about 2.3 times the bin-20 need, that the 120 MW cut is not decided by volume.
- T-366’s 2.3% overall and 3.4% at bin 20 are withdrawn. [T-382](t382_pocket_fill_recheck.md) gives 37.5% and 52.2%. Conservative paid fits use no pocket electrons and straddle 120 MW.
- CPU: 290 s against a 6-minute cap.

## B4: Alfvén-gate access (seat B concept 4, cluster 11), dispersion only

**Verdict: the hot dispersion raises the floor.**
- At the band top (0.22 Ω_D) the resonant alpha energy is **1.51 MeV** at k⊥ρ_D = 0.1 and **1.73 MeV** at 0.3. The cold value is 1.14 MeV, against seat B's 1.08.
- At the 2.2 MeV gate, the share of alphas above the floor, 1 − √(E_floor/2.2), falls from 30% (cold) to **17% (k⊥ρ_D 0.1) and 11% (0.3)**.

### Setup
- Host: row S (`PT_S`): 1.25 T, T_e 88.61 keV, T_i 30 keV, alpha fraction 3.549% (T-362 L3), loss-cone slowing-down alphas.
- Method: T-356 `wave_at` at real ω. The left-hand branch is found as the zero of det(Hermitian part) within 0.5–2 times the cold Stix-L k∥. It is the only root in that bracket.
- Hermitian residual ≤ 1e-12 and wave energy is positive at every point.
- Resonances:
  - alpha: v∥ = (Ω_α − ω)/k∥;
  - triton: v∥ = (Ω_T − ω)/k∥, with energy ½ m_T v∥² in units of T_i.
- Damping shares are each species' γ_s over Σ|γ_s|. Negative means the species absorbs; positive means it drives.

### Results
| ω/Ω_D | k⊥ρ_D | k∥ hot / cold (1/m) | v∥α hot (cold) (Mm/s) | E∥α hot (cold) (MeV) | Triton E∥/T_i hot (cold) | Shares D / T / e / α | Σ|γ|/ω |
|---|---|---|---|---|---|---|---|
| 0.165 | 0.1 | 4.04 / 4.53 | 12.5 (11.1) | 3.23 (2.56) | 28.9 (23.0) | −0.49 / −0.21 / −0.03 / +0.26 | 0.046 |
| 0.19 | 0.1 | 4.78 / 5.33 | 10.2 (9.2) | 2.17 (1.74) | 18.7 (15.0) | −0.54 / −0.25 / −0.03 / −0.19 | 0.096 |
| 0.22 | 0.1 | 5.52 / 6.34 | 8.54 (7.43) | **1.51** (1.14) | 12.3 (9.3) | −0.49 / −0.22 / −0.02 / −0.27 | 0.160 |
| 0.165 | 0.3 | 3.81 / 4.53 | 13.2 (11.1) | 3.63 (2.56) | 32.6 (23.0) | −0.51 / −0.19 / −0.21 / +0.10 | 0.021 |
| 0.19 | 0.3 | 4.48 / 5.33 | 10.9 (9.2) | 2.47 (1.74) | 21.2 (15.0) | −0.52 / −0.20 / −0.16 / −0.12 | 0.029 |
| 0.22 | 0.3 | 5.15 / 6.34 | 9.14 (7.43) | **1.73** (1.14) | 14.1 (9.3) | −0.38 / −0.15 / −0.10 / −0.38 | 0.049 |

- The cold column reproduces seat B to about 4%: 11.1 → 7.4 Mm/s against 10.7 → 7.2, and a floor of 1.14 against 1.08 MeV. The small difference is the species mix.
- The hot k∥ is 11–19% below cold. Kinetic ions and the 88 keV electrons stiffen the branch, so the resonant speed rises and the floor moves up.

### Reading
- The triton cyclotron resonance stays far out at both edges: 12–14 T_i hot at the floor, against seat B's ≥ 9. Seat B's claim holds and strengthens.
- The ions damp the branch through the n = 0 resonance, not the cyclotron one. D and T together take 52–79% of Σ|γ|: ω/k∥ is 1.4–1.5 times v_th,D across the band.
- Damping is strong near-parallel at the top of the band (0.16 ω at k⊥ρ_D 0.1). At 0.3 it is 0.05 ω, with the alphas taking 38% there.
- The alphas drive at 0.165 Ω_D and absorb from 0.19 up.
- Kill-round row arithmetic: turning by 2 Mm/s at a wave speed of 2 Mm/s changes the lab energy by about 0.166 MeV. With the floor now at 1.5–1.7 MeV, the gate reaches only the top 11–17% of a 2.2 MeV population.
- CPU: 0.6 s.

## Forecast (chair, D45)
| Claim | Chair | Outcome | Score |
|---|---|---|---|
| W2 perfect-exit bound clears 0.88 | 35% | yes, 0.978 | miss |
| W2 clears the ash-derived mark (with the shares) | 20% | no, 0.744634 | hit |
| Shallow-plug row keeps at least H2 | 15% | yes on A7's 78 s return; no on the host's own fuel lifetime | miss (on the row as named) |
| P1 free occupancy saves ≥ 5.1 MW | 20% | yes, 45 MW | miss |
| B4 hot floor ≤ 1.2 MeV | 55% | no, 1.51–1.73 MeV | miss |

1 of 5 hits. Calibration lines are in [forecast_calibration.md](../notes/forecast_calibration.md).
