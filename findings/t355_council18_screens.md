# T-355 · First screens for the nine Council 18 clusters below the kill-round cut

**Sources.** [notes/council18_kill_round.md](../notes/council18_kill_round.md):
- §2 verdict rows 03, 05, 09, 13, 19, 20, 24, 25 and 26 (lines 44–71);
- §3 rows S · 09, S · 25, R · 05, J · 20, K · 19, D · 03, M · 24 and Z · 26 (lines 99–109), and the §3 rules (line 75);
- the chair's brief.

Entries (§1 table):

| Entry | Source |
|---|---|
| H3, H5 | [chair position](../notes/council18_chair_position.md) §§3, 5 |
| A4 | [seat A](../notes/council18_seat_A.md) §4 |
| B2, B3 | [seat B](../notes/council18_seat_B.md) §§2, 3 |
| C4, C5, C12 | [seat C](../notes/council18_seat_C.md) ranks 4, 5, 12 |
| D2, D6, D7, D8 | [seat D](../notes/council18_seat_D.md) §§2, 6, 7, 8 |

The owner asked for every idea from the round to be tested. These are the cheapest deciding calculations only; no conditional second stage was built.

**Files.**
- Driver: [scripts/t355_council18_screens.py](../scripts/t355_council18_screens.py). It has one switchable block per cluster, checkpoints each to `logs/t355/<block>.json`, and honours PAUSE.
  - It imports `t327_polarised_alphas.pitch_density` and the `t333_spin_supply` balance.
  - It applies the T-291 mask law in closed form, with a Monte Carlo check.
- Tests: [tests/test_t355_council18_screens.py](../tests/test_t355_council18_screens.py), 6 of 6 pass.
- JSON: [t355_council18_screens.json](t355_council18_screens.json), holding the verdict table, desk reproduction, gates and forecast score.
- Paper fetched and filed: Son & Fisch 2006 (Phys. Lett. A 356, 65), for the degenerate stopping in block 26.

**Compute.** 42 CPU s for all nine blocks, plus a 1 s rerun of block 26 with one more stopping bracket. No GPU.

## Verdict table

| Cluster (entries) | First inequality of the mark | Verdict | Deciding number | What binds / missing |
|---|---|---|---|---|
| **09** modulated neutron probe (A4) | ≥ 1.5 modulation at ≥ 10⁷ /s | **PASSES FIRST SCREEN**; OPEN on data | T-327 law with unpolarised T: **4:1** at P_zz = −2, 2:1 at −1. 1.5 needs effective −P_zz ≥ **4/7**. 0.125 µA gives 10⁷ /s | Measured D–T tensor analysing power A_zz(θ, E) over E_cm 0–120 keV. Hupin et al. 2019: only θ_cm = 0 is measured in this range |
| **25** spin-preserving return (D6) | source P ≥ 0.9 for both species | **FAILS MARK** | One polarised electron gives D at most **d = 16/27 = 0.593** (T reaches 1.0). G ≤ **1.21** with these sources even at perfect return | Single-transfer D polarisation, and the returned fraction (ideal 0.9 sources need about 0.97). Retentions pass at ≥ 0.1 T |
| **13** channelled ash, pitch budget (B3, D2) | ≥ 70% of births leave above 0.4 MeV by ⊥ removal | **FAILS MARK** (B3) | Ceiling **67.5%** (plug), 68.4% (zero plug) at 3 T; best mask 69.8%. D2's gain is **115 MW**, not 180 | Fixed K∥ needs ≥ 371 keV of 3,520 at birth. Escape needs pitch change or parallel work |
| **05** orbit-charged rotor (H5, B2) | signed charging ≥ 126 MW, both walls, 3 GW volume | **FAILS MARK** | Signed ≤ **21.6 MW** anywhere in 0.13–0.49 m × 0.8–3 T. Outer wall only ≤ 121 MW (K_D 220) and 128 (K_D 260, against 146) | Inner-wall descents cancel outer-wall climbs. The outer-only near-miss loses 150–170 MW of alpha heat, at 1 T where the torque is unpriced |
| **20** cold FRC jacket (C5) | n_s/n₀ ≥ 0.10 at ≤ 80 MW | **FAILS MARK** | The seat's 20–50× gives 0.002–0.005. Holding 0.10 costs **0.53–0.74 GW** at M 50. 80 MW needs **M 330–460**, at any FRC length | Helical-pump flux law (missing) |
| **19** bumpy torus (C4) | ring synchrotron ≤ 150 MW for the β_core 0.08 well | **FAILS MARK** (optically thin) | **176.3 MW/m³**, so 0.85 m³ is allowed. The most compact ring is **1.51 m³** (24 sectors, 0.1 m square), 2.26 m³ at 36 | Escape fraction: reopens only if ≤ 56% (24 sectors) or ≤ 38% (36) of ring emission escapes, with no cold-electron drag |
| **03** dipole thermal store (H3) | both stores > 2 h at 3 GW | **OPEN** (space and mass) | 10 min float in OpenStar A's envelope. 2 h needs **291 GJ hot (215 m³, 718 t of solid Al–Cu at 60% solid fraction)**, about A's whole 229 m³ core-magnet torus, plus 9.5–33 m³ of slush. Tiles reach 2,840 K at A's area | Area and mass budget of a larger magnet (t246 second stage). Shield 0.53–0.54 m is extrapolated on one attenuation length |
| **24** muon return (C12, D8) | C12 X ≥ 400 at 0.12%; D8 X ≥ 1,000 and R ≥ 0.75 | C12 **FAILS MARK**; D8 **DEAD** | The on-file reference cycle rate is **1.37×10⁸ /s**: X 222 (C12) and 243 (D8, 0.08% residual sticking). C12 needs 3.5×10⁸ (1.5×10⁹ with delay). D8 is capped at **X 444** by its own R 0.75 with 0.9% initial sticking | Cycle rate; D8's reactivation (R ≥ 0.89 at infinite rate, 2.3×10⁹ /s at 0.08% residual sticking) |
| **26** degenerate p–¹¹B (D7) | ion share ≥ 0.8 at E_F ≤ 30 keV, T_i ≤ 300 keV | **FAILS MARK** | Whole-alpha ion share **0.420–0.673** at n_e 2.46×10³⁴. The sea-heating estimate assumes a split for the residual energy | Finite low-speed electron stopping at v_α/v_F = 0.12 |

One block passes its first screen (09), and only at the ideal limit. One is open on a missing input (03). Seven fail their own first inequality; one of the two entries in 24 (D8) is dead outright.

## Desk check (every note number U)

**45 of 51** checked numbers reproduce within 3%. Not reproduced:

| Block | Claim | Computed |
|---|---|---|
| 25 | One-electron bound on D vector polarisation, d ≤ 2/3 | The bound holds, but the attainable maximum is **16/27 = 0.593**: at zero field, t ≈ 173 ns, both F_z = ±½ pairs transfer 8/9 together. At the −3.9 mT crossing one pair transfers fully but the other does not |
| 05 | B2: 14% collected at 0.49 m, 3 T | 15.3% at the outer wall (B2's 48 MW reproduces: 47.1 MW) |
| 20 | SOL ion mean free path ≈ 14 m, nine cells | 16.4 m (NRL lnΛ 15.4), 10.9 cells. Plausible; not decisive |
| 20 | R141's 213 km at 30 keV, 5×10¹⁹ | 165 km with the same NRL formula (R141 not re-derived) |
| 26 | Seat D: v_α/v_F ≈ 0.13 | 0.120 |

Seat numbers the desk had already corrected, now machine-checked:
- **D2:** seat D's "≈ 180 MW" is 0.307 × 596.6 = 183 MW, which is the existing ion heating. The gain from 0.307 to 0.50 is **115.1 MW**.
- **D8:** X ≥ 1,000 at ω_s 0.08% needs λ_c **2.28×10⁹ /s**, not 4.6×10⁸.
- **C5:** the 20–50× multiplier raises n_s/n₀ to 0.002–0.005, not ≈ 0.15.

Everything else reproduces, including:
- **09:** the 2:1 ratio and 4/7; 0.2 W; 8×10⁷ /s; E_cm 119.9 keV.
- **25:** 0.515 (desk 0.52); h ≥ 0.927; 1.064×10²¹ /s.
- **13:** 67.53% and 68.38%; K∥ 371.08 keV; B3's 2.19 / 1.33 MeV; 596.6 MW.
- **05:** 0.370 MV; 2.64 MV; 71.2 MW; 29% volume; 7.41 MV.
- **19:** β 0.0444; 2.70×10²⁰; 176.3 MW/m³ computed (desk estimate 177 MW/m³, [T-379](t379_loose_ends.md#L37)); 0.851 m³.
- **03:** 473 MJ; 33.0 m³; 291 GJ; 0.267 y.
- **24:** all six ledger numbers.
- **26:** 2.46×10³⁴; 54.4 keV; 12.1%; 8.2×10⁴ g/cm³.

## Per block

**09.**
- Law: T-327's angular law with P_V = P_T3 = 0 gives g(ξ) ∝ 1 + ¼P_zz(1 − 3ξ²).
- Rotating the alignment between two axes, both transverse to the beam (one along the detector line), modulates the detector signal by (1 − P_zz/2)/(1 + P_zz/4):
  - 2 at P_zz = −1;
  - 4 at the pure m = 0 limit, P_zz = −2;
  - 1.5 needs P_zz ≤ −4/7.
- The integral of the law is unchanged at every P_zz (normalisation 1 to machine precision). By symmetry about the beam axis, the integrated source does not vary between the two transverse axes. Hupin et al. put the unpolarised anisotropy at ≤ 1.6%.
- Lab kinematics at 200 keV: the 90° lab detector sits 1.9° from the transverse axis in the centre-of-mass frame, which moves the ratio by under 0.1%.
- Yield: 8×10⁷ /s per µA on a fresh target (Dalton & Woodley), so 10⁷ /s needs 0.125 µA. 0.1 mA polarised beams are quoted by the seat (U).
- What is missing:
  - The effective alignment is diluted by partial waves other than the J = 3/2⁺ S-wave as the beam slows from 120 keV (centre of mass). The dilution must stay ≥ 0.29 at P_zz = −2, or ≥ 0.57 at −1.
  - The only D–T tensor analysing power measured in this energy region is at θ_cm = 0. The angular form over the slowing interval is computed (Hupin et al.), not measured.
  - The beam's tensor polarisation retained in a tritide target is also unmeasured here.

**25.**
- Method: Breit–Rabi evolution, using the hyperfine constants and nuclear g-factors of D and T and the free-electron g, from a fully polarised electron and a random nucleus. The field was scanned over ±40 mT (D) and ±120 mT (T); the maximum is taken over time.
- Gates: tritium at zero field transfers fully at the peak and averages 0.75 / 0.25. The D maximum never exceeds 2/3.
- Results:
  - D reaches d = 0.593 (populations 0.630 / 0.333 / 0.037).
  - T reaches t = 1.000 at 29 ns, zero field.
- Return matrices: a neutraliser at field B with a random captured electron, time-averaged.

| B (T) | 0.01 | 0.03 | 0.1 | 0.3 | 1 | 3 |
|---|---|---|---|---|---|---|
| D vector retention | 0.904 | 0.976 | 0.997 | 0.9997 | 1.0000 | 1.0000 |
| T vector retention | 0.517 | 0.618 | 0.887 | 0.984 | 0.9985 | 0.9998 |

  So the ≥ 0.8 retention clause passes at ≥ 0.1 T, as seat D required.
- Balance: the T-333 six-substate balance with the reset replaced by ν[h R N + (1 − h) uniform] (h = returned fraction through R).
  - Gates: T-333 recovered to 2×10⁻¹⁶; the identity return is independent of ν (4×10⁻¹⁵); the random return equals T-333 at h = 0.
- G, with selective burn included:

| Sources | h 0.8 | h 0.9 | h 0.95 | h 1.0 |
|---|---|---|---|---|
| Ideal 0.9, 3 T | 1.083 | 1.140 | 1.199 | 1.316 |
| One-electron (photolysis), 3 T | 1.059 | 1.097 | 1.135 | 1.209 |

- The desk's 0.927 (no selective burn) rises to about 0.97 with it.
- Fails on the source (D ≤ 0.593 < 0.9) and on G at any h a real loop could plausibly reach. A second transfer or state selection is outside this entry.

**13.**
- Escape condition (T-291 separated surface): K∥ ≥ (R_T − 1)K⊥ and K∥ ≥ (R_p − 1)K⊥ + 360 keV.
- At fixed midplane K∥, the escape threshold rises with energy, so the binding exit is at 0.4 MeV: K∥ ≥ 371.08 keV, and the ceiling is 1 − √(371.08/3520).

| Field (T-291 mask) | With plug | Zero plug |
|---|---|---|
| 3 T | 67.53% | 68.38% |
| 4 T | 67.96% | 69.10% |
| 5 T | 68.68% | 69.85% |

- Monte Carlo (4×10⁵ isotropic births) agrees to 0.03 points.
- All are below B3's 70%. Perpendicular drain alone cannot pass; the W stage would have to change pitch or do parallel work.
- B3's own 2.17 MeV to waves and 1.33 MeV exit reproduce (2.19 / 1.33). The uncapped cone mean admits exits above birth energy. Only the pitch ceiling sets this verdict.
- D2: lifting the ion share of alpha births from 0.307 (T-297, 3 T, 30 keV) to 0.50 adds 115.1 MW of ion heating.

**05.**
- Model: uniform B along z with rigid E×B rotation (Φ = ΩBr²/2, K_D 220 keV at r_i). Each alpha's transverse turning points follow exactly from H and P_φ (a quadratic in r²). The first wall reached is taken from the sign of the birth v_r.
- Births are uniform in r², corotating, isotropic at 3.52 MeV. 2×10⁵ per point.
- 3 GW volume restored by length at r_i = 2.5 m (and by radius as a check; same result within 1 MW).
- Gates:
  - a full Lorentz integration keeps H and P_φ to 1.4×10⁻¹⁴ and lands on the analytic turning radii to 3×10⁻⁸;
  - Ω(−ΔL_mech) = 2eΔΦ to 4×10⁻¹⁵ per wall hit.
- Signed charging with both walls is 2–22 MW across 0.13–0.49 m and 0.8–3 T. Alphas born near the inner wall descend as far as those near the outer wall climb. The auxiliary wall kinetic energy omits axial motion. The gate uses signed charging.
- Outer wall only (B2's grounded outer wall, no inner wall):

| Point | Charging | Torque needed |
|---|---|---|
| 0.49 m, 3 T | 47 MW | 126 MW |
| 0.49 m, 1 T (best) | 121 MW | 126 MW |
| 0.13 m, 3 T | 107 MW | 126 MW |
| K_D 260 | 128 MW | 146 MW |

  - At the best point 43% of alphas hit the wall: about 153 MW of alpha heat at P_H 0.6.
  - The 126–187 MW torque rows were priced at 3 T with a 25 T neck, so the 1 T near-miss is against an unpriced torque.
- No point charges ≥ 126 MW. The chair's both-wall case fails by a factor of six.

**20.**
- The axial loss with confinement multiplier M over free streaming gives a required source of 2 n_s A_SOL c_s / M. This is independent of the FRC length, because the stored inventory and the transit time both scale with the line. Use the power table below in place of the stale verdict string in the output.
- At n_s = 0.132×10²¹, d = 0.25 m and 0.4 keV, power is 5–7 T_s per pair:

| M | 20 | 50 | 200 | 1,000 |
|---|---|---|---|---|
| SOL power (GW) | 1.3–1.8 | 0.53–0.74 | 0.13–0.18 | 0.026–0.037 |

- 80 MW needs M ≈ 330–460. The pressure ratio at the target is 0.0033. The rotation energy carried out is 0.4 MW.
- The flux law is missing, but at the seat's own multiplier the mark fails by 7–9× in power.

**19.**
- Ring: β_ring 0.30 at 300 keV perpendicular (γ = 1.587, p⊥ = 244.6 keV per electron) gives n_ring = 1.49×10²⁰. Synchrotron power is 2σ_T c U_B(γ² − 1) = 1.18×10⁻¹² W per electron, so 176 MW/m³.
- Ring volume at the seat's Δ_ring = 0.1 m (which it ties to β_core 0.08–0.12), radius 1 m, axial length ≥ Δ:

| Sectors | Ring volume | Synchrotron |
|---|---|---|
| 24 | ≥ 1.51 m³ | 266 MW |
| 36 | ≥ 2.26 m³ | 399 MW |

- Drag on cold electrons, at the core density, would be 8× the synchrotron per ring electron.
- Optically thin, the mark fails. It reopens only if the escape fraction is ≤ 0.56 (or ≤ 0.38) and the ring sits clear of cold electrons. That is the K · 19 accounting stage.

**03.**
- Lab sensitivity scaling OpenStar A from 667 MW to 3 GW (×4.498):
  - float time inversely proportional to fusion power, 45.5 → 10.1 min;
  - coil lifetime 1.2 → 0.27 y;
  - tile temperature 1,950 → 2,840 K, above the 2,500 K limit (area must grow ×1.66 to 533 m²).
- 2 h stores at 3 GW, lab sizing using Eqs 22–24 and Table 3, scaling nuclear heat and holding electrical and conductive heating fixed at 2.3 kW combined:
  - **Hot:** 0.1 of 405 MW of shield heat, 291 GJ, which is 215 m³ of reservoir at 60% solid fraction (718 t of solid Al–Cu).
  - **Cold:** 136 MJ (9.5 m³ of neon slush) with a shield thick enough for a one-year coil, or 473 MJ (33 m³) at A's 0.475 m.
- OpenStar A's own stores are at least 18 m³ (hot) and 3.1 m³ (cold). Its core magnet torus, from R_cm 7.1 m and 320 m², is about 229 m³.
- Shield for a one-year sacrificial coil: 0.531 / 0.541 / 0.544 m from the coil-flux fit, the cryo fit and the paper's four-orders figure (λ 42–52 mm).
  - Below 1 m, but each value extrapolates on a single attenuation length beyond the two rows, which §3 forbids as a pass.
- Winding: neon slush at 24.6 K, operation at 30 K, so ≤ 40 K holds. Dock duty at 2 h: 96%.
- Whether a core magnet roughly twice A's volume can carry the stores and still levitate is the missing input.

**24.**
- Ledger: X = 1/(ω_eff + λ₀/λ_c), with λ₀ = 4.552×10⁵ /s.
- The on-file Kou & Chen 2026 collision-only case (S₀ 0.857%, R_col 0.35, S_eff 0.557%, 112.6 fusions per muon) implies λ_c = 1.37×10⁸ /s. Their ordinary formation rate is 1.1×10⁸ /s; the 10¹⁰ /s resonant peak is a peak, not a cycle average.

| Entry | Needs | X at the reference rate |
|---|---|---|
| C12 (0.12%) | 3.50×10⁸ /s; 1.50×10⁹ with the 300 ns return delay (0.0078 × (1 − e^−0.137) = 0.0010 per cycle) | 222 |
| D8 | R 0.75 with 0.9% initial sticking caps X at 444 at any rate; X ≥ 1,000 needs R ≥ 0.889 at infinite rate, λ_c ≥ 2.28×10⁹ /s at 0.08% residual sticking | 243 at 0.08% residual sticking, 1.37×10⁸ /s |

- The desk's 0.0078 is 0.9% − 0.12%, the stuck fraction that is stripped and returned.

**26.**
- Density: E_F = 30 keV needs n_e = 2.46×10³⁴ (relativistic), which is 8.2×10⁴ g/cm³ for equal p and ¹¹B.
- Cold-sea energy: 54.4 keV per fuel ion, against 450 keV of ion energy at 300 keV.
- Ion share of energy lost from 2.9 to 0.54 MeV. The source normalisation differs by 42.55%, so the multipliers span a sensitivity range:
  - Electron side: Lindhard low-velocity stopping with C(χ) (Son & Fisch Eq. 2), at T_e = 0, which bounds electron stopping from above.
  - Ion side: Maxwellian p and ¹¹B at 300 keV, with Thomas–Fermi screening for lnΛ.

| Electron stopping | Ion share at n_e 2.46×10³⁴ |
|---|---|
| Lindhard, T_e = 0 | 0.516 |
| −15% (Son & Fisch's relativistic reduction) | 0.554 |
| ×0.70 (our ν_ie is 1.43× Son & Fisch's quoted 3.47×10¹³ /s at 10²⁸ cm⁻³) | 0.598 |

- For the full birth energy, assigning the residual to electrons or ions bounds the shares at 0.420–0.606, 0.451–0.637 and 0.487–0.673 respectively ([T-386 E](t386_review4_checks.md)). All miss 0.8. The 0.78–0.83 near n_e = 10³⁵ covers only the slowing interval.
- Assuming the same split below 540 keV, the electrons gain the cold sea's whole energy by 2.6–3.1% burn-up (8.68 MeV of alphas per two fuel ions), a conditional heating estimate.

## Forecast score (chair, in the lab row before the run)

| Forecast | p | Score |
|---|---|---|
| At most one block passes its first screen | 80% | HIT (09 only) |
| Block 2 (25) fails P ≥ 0.9 | 90% | HIT (D ≤ 0.593) |
| Block 3 (13) ceiling under 70% | 85% | HIT (67.5%) |
| Block 4 (05) charging ≥ torque with the heat ledger closed | 3% | HIT (none; ≤ 21.6 MW signed) |
| Block 7 (03) both stores at 2 h with shield under 1 m | 15% | HIT (not shown; open on space) |
| Blocks 5, 6, 8, 9 (20, 19, 24, 26) all fail or dead | 85% | HIT (19 fails optically thin; it reopens only on an escape fraction ≤ 0.56) |
| Block 1 (09) passes the ideal limit, open on data | 70% | HIT |
| ≥ 25 desk numbers reproduce within 3% | 75% | HIT (45 of 51) |

No misses, so no calibration lines.
