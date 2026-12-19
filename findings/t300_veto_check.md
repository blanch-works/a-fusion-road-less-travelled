# T-300 · Machine check of the T-299 hand integrals

**Status: PRELIMINARY** (deterministic FP64 quadrature on the prescribed T-289 fields at 3 T; collisionless closures; the pressure profile is the desk's surrogate, not an equilibrium).

## What we learnt, in plain words

- **The desk's arithmetic holds.** Every hand number checked lands within its stated spread, most within a few per cent: the inlet charge bounds, the sloshing-ion inventory (10.5 m, 35.9 MJ, 120 MW at 0.3 s), the curvature weights by segment, the pressure-weighted curvature (−3.80 MJ per end against the hand −3.7), the electron-connection shortfall (30 keV: 0.18 MJ uniform-fill bound, 0.076 MJ with the profile, against 15.2 MJ needed) and the choke radiation (18.9 MW at 30 keV, 10.5 MW at 24 keV).
- **The prescribed inlet sag fails by more than the desk said.** With the full collisionless ion density and no returns through the choke, the fuel at 14 T is 1.006 n₀ against at most 0.817 n₀ of electrons at 30 keV. That is a miss of 0.19 n₀, not the 0.12 n₀ of the desk's lower bound.
- **A shallower matching curve of the same shape would balance.**
  - Quasineutrality is possible between the two closures for sag depths up to δ = 0.077 at 30 keV (2.3 kV) and 0.067 at 24 keV (2.0 kV), where δ is the depth at 14 T.
  - The station near the uniform cell (6 T) is the binding one. At 14 T alone the limit is 0.091 (2.7 kV); near the choke (21 T) it is 0.26.
  - With fuel-only electrons the window includes zero sag at every station.
  - If the fast-alpha charge is mapped as a loss-cone-free trapped population against the full n_ec = 1.0322 electrons, zero sag sits just outside the window. It needs δ ≥ 0.002–0.016, depending on the station.
- **The curvature drive stays bad whatever one pressure piece is removed.** The least negative case is −2.20 MJ per end with the entire beam removed. The surrogate switch alone gives −2.12 because the warm term retains the beam tail. Replacing the desk's beam surrogate with the orbit-weighted beam from the inventory calculation changes the total only from −3.80 to −3.74 MJ per end.
- **What this does not settle.** The window assumes collisionless ions, with orbits trapped in the sag left empty; filling them would shrink it. It also uses the filled-Maxwellian electron bound. The curvature numbers use the desk's pressure interpolation, not a solved equilibrium, on a tube that fails the paraxial check (ε₂ ≈ 1.4 at the dip).

**Decision it changes.** The T-299 veto stands for the drawn sag and is stronger than stated. The chair's ruling holds: the veto binds only the upstream matching sag, and a same-shape sag of 2 kV or less at 14 T passes the charge test on this model. The standing existence questions (stabiliser, sloshing inventory and pump selectivity, connector charge) are confirmed numerically on the desk's own model.

## Forecast scoring (Fable, recorded before launch)

| Claim | Machine | Score |
|---|---|---|
| Charge bounds as tabulated | Fuel lower bound 0.9431 (δ = 0.2340) and 0.9359 (0.2128). Electron upper bound 0.840 / 0.817 / 0.779 / 0.771 / 0.727 / 0.646 at 34–15 keV; the note's 0.780 at 25 keV is a rounding of 0.7794. | HIT |
| L_eff 9.5 to 11.5 m | 10.53 m | HIT |
| Curvature −3 to −4.5 MJ per end on the surrogate | −3.80 MJ per end | HIT |
| Still negative with any one pressure component removed | −2.20 to −4.01 MJ per end (−2.20 to −3.86 with the orbit beam) | HIT |
| Sag compatible with charge balance up to d = 0.11 ± 0.03 at 30 keV (about 3 kV) | At 14 T, the largest δ with the ion lower bound under the electron upper bound (n_ec = 1.0322): 0.132 (note's bound), 0.111 (exact turning pitch), 0.108 (full ion density, no returns); 3.2–4.0 kV. The full window over all three stations ends at δ = 0.077 (2.3 kV). | HIT at 14 T; the three-station window is 0.003 below the range |
| A quasineutral window including d = 0 at every station | Yes, with fuel-only electrons, where zero sag is the equality point. No by a hair with n_ec = 1.0322 and mapped alpha charge (δ ≥ 0.002–0.016). | HIT (fuel-only convention) |
| The inlet failure is repaired by a shallower matching curve | Same shape with δ ≤ 0.077 at 30 keV, or ≤ 0.067 at 24 keV | HIT (collisionless closures) |

## Item 1 · Inlet charge on C→T (14 T unless stated)

The sag keeps the T-299 shape, d(r) = δ·4(R − r)(r − 1)/(R − 1)², with r = B/3 and R = 25/3. On C→T the ion effective potential rk − d(r) is convex, so the end-point maxima are exact. An outward ray is reached from C if ξ² ≥ 1 − r_s(1 − d_s/y). It turns before T if ξ² < 1 − (r_s/R)(1 − d_s/y). A brute-force check of these maxima on an 801-point grid disagrees on fewer than 0.3% of grid rays, all at the boundaries.

| Quantity (in n₀) | δ = 0.2340 | δ = 0.2128 | Note |
|---|---:|---:|---|
| Note's lower bound | 0.9431 | 0.9359 | .943 / .936 |
| Same subset, exact turning pitch | 0.9933 | 0.9828 | — |
| Full ion density, none return through T | 1.0060 | 0.9939 | — |
| Full ion density, all return | 1.1473 | 1.1369 | — |
| Electron upper bound at 30 keV (n_ec 1.0322 / 1.1322) | 0.817 / 0.895 | 0.834 / 0.915 | .817 / .895, —/.915 |

**Largest δ at 14 T with the ion bound still below the electron bound** (n_ec = 1.0322):

| Tₑ keV | 34 | 30 | 25 | 24 | 20 | 15 |
|---|---:|---:|---:|---:|---:|---:|
| Note's lower bound | .1435 | .1320 | .1164 | .1131 | .0991 | .0797 |
| Exact turning pitch | .1189 | .1107 | .0993 | .0968 | .0862 | .0709 |
| Full density, none return | .1158 | .1082 | .0973 | .0950 | .0848 | .0700 |

**Quasineutral window** (n_none ≤ n_e ≤ n_all; n_e is the filled bound n_ec·exp(−d·T_i/Tₑ); δ is the depth at 14 T; local d and kV at the station's upper edge):

| Station | Tₑ | Fuel-only electrons (n_ec = 1) | Local upper d, kV | n_ec 1.0322 with mapped alpha charge |
|---|---:|---|---|---|
| r = 2 (6 T) | 30 | 0 to .0769 | .0362, −1.09 | .0024 to .0784 |
| | 24 | 0 to .0670 | .0316, −0.95 | .0022 to .0682 |
| r = 4.667 (14 T) | 30 | 0 to .0906 | .0906, −2.72 | .0048 to .0945 |
| | 24 | 0 to .0798 | .0798, −2.39 | .0042 to .0831 |
| r = 7 (21 T) | 30 | 0 to .2565 | .1527, −4.58 | .0159 to .2704 |
| | 24 | 0 to .2276 | .1354, −4.06 | .0141 to .2394 |

The δ scans at every 0.01 are in the JSON.

## Item 2 · Sloshing-ion inventory (per end; ε = 13–25 keV, uniform orbit flux)

| Quantity | Machine | Note |
|---|---:|---:|
| L_eff, T→b / b→p / p→outer turn | 4.73 / 4.01 / 1.80 m | 4.7 / 4.0 / 1.7 |
| L_eff | 10.53 m | ≈10.4 (10–11) |
| U_inj (both ends, 3.41 MJ/m) | 35.9 MJ | ≈35.5 |
| MW at 0.3 s | 119.8 | 118 |
| Kinetic storage with 445 − Φ | 30.1 MJ | — |
| Density at b / p | .0264 / .3335 | .0264 / ≈.33 |
| Orbit beam at 6.12 T: n, P | .205, .947 MPa | §3.1 .206; surrogate .237, 1.04 |
| Orbit beam at p: P | .758 MPa | .70–.80 |

- **Turns.** The inner turns are at 7.69–8.07 T (z = 2.62–2.69 m). The outer turns are 0.12–0.27 m past the peak, at 4.39–4.72 T.
- **Disconnected outer branch.** F > 0 again from 5.96–6.41 T up to O, over 2.7–2.9 m. It is not counted.
- **Convergence.** Node doubling, 16 × 32 to 32 × 64, changes L_eff, the kinetic storage and the orbit-weighted G·P by less than 1e-13.
- **Independent check.** The z-integral of the fixed-z ε profile reproduces L_eff to 0.3% in the tests.

## Item 3 · Curvature weights and the pressure-weighted drive (per end)

| Segment | ∫G du, m³ | Note | ∫G·P, surrogate, MJ | Note | With orbit beam, MJ |
|---|---:|---:|---:|---:|---:|
| C→T | −0.924 | −.92 | −1.164 (−0.889 thermal only) | −1.16 (−.89) | −1.164 |
| T→b | −5.083 | ≈−5.1 | −1.443 (cold −.118, beam −.891, hot −.434) | ≈−1.4 (−.1, −.9, −.4) | −1.409 |
| b→p | −4.573 | ≈−4.6 | −1.315 (beam −.791, cold −.192, hot −.416, warm +.084) | ≈−1.3 | −1.335 |
| p→O | +0.544 | ≈+.5 | +0.120 | ≈+.13 | +0.172 |
| O→W | +8.643 | +8.65 | 0 (no pressure) | 10⁻⁵–10⁻⁴ | 0 |
| **Total** | | | **−3.80** | **−3.7** | **−3.74** |

- **C→T identity.** The direct quadrature equals the note's integration-by-parts identity to 1e-8. O→W equals the exact (a_O⁴/40)(62 + 1922/7).
- **Station G values.** On b→O at u = 0, 1/16, … they reproduce the note's −36.9, −31.9, …

**Each component switched off in turn** (total per end, surrogate / orbit beam, full beam removal in both columns; the archived surrogate switch gives −2.12 MJ with the warm tail retained):

| Removed | Core thermal | Core fast | Cold | Beam | Hot | Warm |
|---|---:|---:|---:|---:|---:|---:|
| MJ | −2.91 / −2.85 | −3.53 / −3.46 | −3.49 / −3.43 | −2.20 / −2.20 | −2.95 / −2.89 | −4.01 / −3.86 |

Using 18.8 keV for the parallel stress where E_∥ < 18.8 changes the total by +0.004 MJ.

**Electron-connection measure (§2.4).**

| | 30 keV | 24 keV | Note |
|---|---:|---:|---:|
| Bound, filled at −180 kV throughout | 0.179 MJ | 0.032 MJ | .18 / .032 |
| With the actual −180 to −210 kV profile | 0.076 MJ | 0.011 MJ | — |
| Needed, 4 × 3.80 MJ | 15.2 MJ | 15.2 MJ | 14.8 |
| Shortfall | 85× | 475× | ≥82× / ≥460× |

∫_O^W a² dz = 291.9 m³ (note 292).

## Item 4 · Choke radiation (rank 4, first half)

| Case | Equivalent metres, both ends | MW | Note |
|---|---:|---:|---:|
| 30 keV | 5.97 (T→C 1.68, T→b 1.30 per end) | 18.9 | 5.94, 18.9 |
| 24 keV | 5.91 | 10.5 | ≈10.3 |
| 20 keV | 5.84 | 6.4 | ≈6.4 |
| 30 keV, full density | 6.82 | 21.6 | 6.8, 22 |

The coefficient is 23.29/300 × (25/3)^1.75 = 3.173 MW/m. The thin-emission cap never binds: the thick rule is at most 5% of the thin limit at full density.

## Interpretations of the note's formulas

1. **Sag scan.** The depth is scanned with the T-299 shape held fixed; δ is the depth at r_m (14 T). The old amplitude is 1/4.7 = 0.21277 (the brief's 0.2128).
2. **Closures and electrons.**
   - Ion orbits that cannot be reached from C, trapped in the sag, are empty in both closures.
   - "All return" occupies both signs of every orbit reached from C. "None return" keeps the inward sign only for rays that turn before T.
   - Electrons use the filled bound at every station. It is exact up to r_m and an upper bound beyond.
3. **Window and alpha charge.**
   - The window needs the filled electron density to lie between the two ion closures.
   - Two electron normalisations are reported. In the fuel-only one, n_ec = 1 and the alpha charge and its electrons are both dropped.
   - In the other, n_ec = 1.0322 against fuel plus fast-alpha charge. The alpha charge is mapped as an isotropic trapped population with an empty loss cone, 0.0322·√(1 − r/R)/√(1 − 1/R).
4. **Sloshing reference ray.** E_⊥b = 265 × 1.5/4.15 = 95.78 keV and E_∥b = 379.2 keV are unrounded. With them n_s(b) = 0.0264 exactly and the reference ray turns exactly at p; the rounded 95.8 would zero the beam just before p.
5. **p→O pressure.** The note's 1.1·exp[−(z − z_p)/0.28] is its total on p→O, beam included. It is counted as "warm" in the switch-off table. In the orbit-beam version it becomes 0.39·exp[·] (the warm part) plus the orbit-weighted beam.
6. **Core pressure and other choices.**
   - Core pressure on C→T is split into 0.962 thermal and 0.298 fast.
   - The hot band (s < 4/3) is applied on both flanks.
   - O→W carries no pressure.
7. **Electron-connection requirement.** It is 4|J| from the machine surrogate total.
8. **Choke radiation.**
   - Density on C→T is exp(−30d/Tₑ) with the prescribed δ = 0.234.
   - T→b uses the §3.1 filled connected electron density.
   - Rank 4's second half (ledger) and rank 5 were not run.

## Reproduce

- **Script.** `scripts/t300_veto_check.py`, 3.1 s on the CPU slot. Output: [`t300_veto_check.json`](t300_veto_check.json).
- **Tests.** `tests/test_t300_veto_check.py`, 9 passed in 1.7 s. They cover:
  - geometry joins and station radii;
  - unity without potentials;
  - the nested bounds;
  - closed-form pitch sets against brute-force maxima;
  - the electron table;
  - the C→T identity and the O→W exact value;
  - the Fubini check of the sloshing inventory.
[line withheld: private operations]
