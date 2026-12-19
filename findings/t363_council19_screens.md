# T-363 · Council 19 first screens

**Date** 2026-12-15 · **Script** [t363_council19_screens.py](../scripts/t363_council19_screens.py) · **Tests** [test_t363_council19_screens.py](../tests/test_t363_council19_screens.py) (11 pass) · **JSON** [t363_council19_screens.json](t363_council19_screens.json) · **Brief** [kill round](../notes/council19_kill_round.md) · **CPU** 26.5 s across all runs, no GPU.

**Helium condition.** [T-362](t362_helium_debt.md) gives axial-only thermal helium lifetimes of 85 / 2,254 / 1,993 s on the plain-tandem rows P / S / F, against the 8.17 s allowed at T-350’s earlier slowing fraction. Every plain-tandem verdict below is scored against its own mark as written and is **conditional on a helium exhaust (T-362)**.

## Parents recovered

Every parent was recovered at a difference of 0:
- T-350 rows P (396.377), S (762.090) and F (895.564 MW), re-solved from the archived optimum;
- C7 at κ 0 (210.442 MW, 8.957 M USD/kg);
- heavy20 (E_wall 1.170240 TJ/m², Q_driver 14.575 / 8.367, closure 2.2e-14);
- the a6 heater floor, Q 9.7389 (μa 2.55). The own copy with a zero credit matches it at τ_E 0.25 to 0.

The T-333 supply gain was recovered to 5.1e-5 (`balance(0, .8, .8)`, 1.0087). Charge and power closures on all three rows are below 1e-15.

## Results

| Cluster | Entry | Screen | Deciding number vs mark | Verdict |
|---|---|---|---|---|
| 01 | A2 | All charge on F cut at 600 kV | ceiling 643 MWe vs 522 (1,072 A, all species ≥ 660 kV) | PASSES FIRST SCREEN, owes η ≥ 0.811 and needs the κ 1 beam branch (without it, 431 MW: FAILS ×1.21) |
| 01 | D3 | Fuel only on S at 403 kV | 140.8 MWe vs 66.4 (349 A) | PASSES FIRST SCREEN, owes η ≥ 0.639 (0.471 on the seat convention) |
| 01 | H1 | Collector as the injector rail on S | displaceable 185.3 MW vs 406 | FAILS ×2.19 (×1.09 even on the full 371 MW) |
| 01 | B3 | Graded rings on S, B4 and A5 rescored at 0.60 | 608 MW collected vs 86 (B4) and 161 (A5) | PASSES FIRST SCREEN |
| 17 | C7 | Compact tritium at κ 0.5 | 13.43 M USD/kg vs 12 (P_ext 289.2 vs 264.1 allowed) | FAILS ×1.119 |
| 23 | H2 | Gamma multiplication with direct recovery on P | 595 MW ceiling vs 164.5 MWe at M 1.8 (184.0 at M 1.75) | PASSES FIRST SCREEN, owes the neutron balance and η ≥ 0.28 |
| 14 | C3 | Fission fleet credit | — | HELD for the owner, not built |
| 19 | D4 | Synchrotron reflection on S | needs R_wall ≥ 0.9109; ideal R = 1 saves 63.0 MW vs 22.62 | OPEN: in-service wall reflectivity |
| 20 | D5 | Last-stroke gas work at τ_E 0.25 s | Q 11.37 (1.3 stroke, lossless) vs 10 | PASSES FIRST SCREEN (energy only), owes field recovery ≥ 0.876 |
| 15 | C5 | Frozen D–T cap | Q 0.020 at exposure vs 10; cap 2.5 vs 543 kg/m² | FAILS ×504 (cap ×217) |
| 15 | D6 | Sideways vapour | needs ≥ 93.5% of the conducted heat diverted | OPEN: radiative escape fraction of the vapour |
| 07 | A6 | Neutral heat drain on P | needs ⟨σv⟩_ion ≤ 8.2e-14 m³/s against ⟨σv⟩_cx 8.5e-14 | OPEN: ionisation rate coefficient |
| 06 | A5 | Spent-beam fuelling on S | 351 A vs 340 (upper scattering rate, 30 keV end) | PASSES FIRST SCREEN, marginal |
| 18 | C8 | Polarised solid supply, ideal G 1.35 | 268.6 MW vs 300 (κ 0, P host) | PASSES FIRST SCREEN, owes a named source |
| 24 | H4 | Ideal bound J4 | maximum γ 41 /s vs the J0 growth rate | OPEN: J0 growth rate |
| 21 | D7 | Ideal bound V3 | 208.5 / 224.3 MW vs 260 | ideal bound PASSES; HYPOTHESIS, full screen not scheduled (chair ruling) |
| 08 | A7 | Ideal bound W4 | 397.7 MW vs 293 | ideal bound PASSES (250 if D shares the absorption); HYPOTHESIS, full screen not scheduled (chair ruling) |
| 22 | D8 | Ideal bound W5 | U ≤ 0.33 MJ vs the J0 debt | OPEN: J0 restoring-work debt |
| 16 | C6 | Hydrogen blanket | 2.17 at κ 0, 1.50 at κ 0.5 vs 1.8 | FAILS ×1.20 (dead as priced) |

## 01 · E1 end collector

**Method.** For each row, the species currents come from the ledger:

| Current | Formula |
|---|---|
| fuel | d·enV |
| helium | 2a·enV |
| beam | κ·P_beam/E_B |

They sum to j2·enV to 0. Energy per charge at the wall is φ = y2·T_e plus:
- fuel (1+x)T_i;
- helium (1+2x)T_i/2;
- beam x·T_i.

| Row | Fuel / He / beam (A) | Total (A) | φ (kV) | Minimum E/q (kV) |
|---|---|---|---|---|
| P | 1,647 / 341 / 0 | 1,988 | 251.7 | 332.1 |
| S | 349 / 341 / 230 | 920 | 507.4 | 644.2 |
| F | 377 / 341 / 355 | 1,072 | 524.9 | 659.8 |

So no species is reflected by a 403 or 600 kV retarding stage.

**Space-charge limit.** Child–Langmuir is taken for the current-weighted mixture (√μ = Σ f_s √(m_s/q_s)):
- reference gap 2 m;
- footprint π a_c² b_c / 0.02 T = 531 m² per end;
- both ends share the current.

It binds nowhere on S or F: the highest current density is 1.01 A/m² against 4.31 on A2. The largest gap that still carries the whole current is 3.3 to 5.2 m.

On P (H2 below) it binds: 1,792 of 1,988 A at 332 kV.

The kill round's 1.87 A/m² for B3 is not reproduced. Its footprint convention is not stated; this screen uses two ends and a_c from `machine()`.

**Recovered power.** It leaves the heat stream once.
- **D3** is scored on the seat convention (steam loses 0.35·X), which reproduces the seat's 66.4 MWe. The strict version, debiting the full electrical work extracted at the 403 kV stage (140.8 MW of the 235.6 MW incident fuel power; the remainder still counts as heat), needs η ≥ 0.639.
- **B3** uses mean wall energy per species (ideal grading, the most favourable case). At 0.60, the B4 cap is 789.47 + 0.263·W, so W ≥ 85.9 MW. A5 needs W ≥ 160.6 MW.
- **H1's 406 MWe** is 0.2 × the recirculation of 2,030 MWe, which reproduces the kill round. The rail can displace only the 185.3 MW beam load.

**Owed:**
- conversion efficiencies (the lab has none);
- returning electrons and virtual-electrode formation in the retarding gap (not modelled);
- C4's cusp orbit test (not in this batch).

## 17, 23, 14 · E4 non-fission parts

**C7.** The optimum was found with `c7_point` logic: the same scan as T-350 `c7`, then a refinement in 2.5 keV steps. The resolution was doubled with steps of T_e 2.5 keV and x 0.1 at T_i ± 1.25. The optimum at κ 0.5:

| Quantity | Value |
|---|---|
| T_i / T_e / x | 30 keV / 103.5 keV / 3.71 |
| a_m | 0.222 m |
| β_c | 0.60 |
| P_ext | 289.25 MW (289.21 doubled) |

The price is 13.43 M USD/kg against 12, a FAIL that holds when the resolution is doubled. The 12 M USD/kg ceiling allows at most P_ext 264.1 MW. The 6-month payback needs a capital figure the lab does not have.

**H2 on P.** With P_abs 446.4, the mark needs W ≥ 164.5 MWe at M 1.8 and 184.0 MWe at M 1.75. The space-charge-limited ceiling at 332 kV is 595 MW, so the current is adequate and the kill condition is not met. It owes:
- the independent neutron balance: M, with breeding ≥ 1.05;
- collector efficiency ≥ 0.28.

**C3.** HELD for the owner; nothing built.

## 19 · E5 synchrotron reflection on S

The S row was re-solved with T-350's own `sync_W_m3` at a raised wall reflectivity. The raised reflectivity also applies to the plug's own synchrotron term.

| Case | Required R |
|---|---|
| Fixed T_e and x | 0.9178 |
| Re-optimised | 0.9106 (doubled grid: 22.62 MW, unchanged) |

The kill round's 0.944 used a √(1−R) scaling. The lab function needs less.

Black area: both mirror throats are a_m²/(a_c L) = 2.7e-4 of the bore wall, so the wall itself must reach R ≥ 0.9109. A 0.985 coupon would leave room for 7.5% black view. A perfect wall saves 63.0 MW.

**OPEN.** The lab has no in-service reflectivity, and no port geometry is filed.

## 20 · V2 last-stroke gas work

The floor holds at τ_E 0.25 s because the ohmic floor sets the heater (Q 9.7389, the same as τ_E → ∞, dump at 0.81 s, ash 4.99%).

| Credit subtracted once from the input | Q |
|---|---|
| Thermal energy at the dump × (1 − 1.3^(−4/3)) = 14.4% of the input | 11.371 |
| Seat's 0.975 factor | 11.323 |
| All thermal energy (absolute bound) | 18.95 |

A doubled time grid gives identical values for the baseline, lossless stroke and all-thermal bound. The energy-only bound **passes**, but Q 10 needs magnetic field recovery ≥ 0.8763 for the 0.975 work factor (0.8755 lossless) against the 0.90 assumed (the kill round's "2.5-point miss" confirmed). The linked-flux, reversal and two-circuit stage (130 lines) was not built.

## 15 · V1 cold-mass piston face

heavy20 was re-run exactly; at half the time step, Q moves to 14.606 and E_wall by +0.25%.

**C5.** A 2.5 kg/m² frozen cap is ablated through at 0.15 µs of the 102.9 µs pulse. This uses T-352's own burn-through trigger with the cap's areal mass. By then Q is 0.020 at η 0.9 (0.019 doubled), so the miss is ×504.
- Keeping the face covered needs the whole 543 kg/m² ablated (×217).
- Heating that mass to 7.5 keV would cost 471 TJ/m², 59 times the 8.01 TJ/m² yield. The fill is 0.58 kg/m².
- **FAILS.**

**D6.** One metre of 10 eV vapour at the column pressure holds 35.1 kg/m² (43.4 at peak pressure). So at least 93.5% of the conducted heat (92.0% at peak pressure) must go sideways. Perfect 100 eV blackbody escape (1.03e17 W/m²) would need 0.103 bore areas over the pulse. If the diversion works, Q is 14.58 / 8.37 at zero buffer.

**OPEN:** the radiative escape fraction of the vapour layer. The lab has no opacity.

## 07 · E3 neutral heat drain on P

T-304 `sigma_cx` uses the ground-state protium fit of Janev & Smith (1993), vol. 4, §2.3.1, p. 78 (HCX1), at equal speed as a proxy for D/T. For a cold atom in the 30 keV D/T Maxwellian our lab calculates these moments:
- ⟨σv⟩_cx = 8.50e-14 m³/s;
- the CX-weighted mean energy of the hot neutral is 36.1 keV, not 45.

Removing F_i = 74.5 MW needs 2,062 swaps per second (in amperes) against 1,988 A of allowed ionisations, so 1.037 swaps per failed atom. At 45 / 30 keV this is 0.833 / 1.249. Even with every hot neutral escaping, the ionisation rate coefficient must stay ≤ 8.2e-14 m³/s.

**OPEN:** the lab has no ionisation rate.

## 06 · E2 spent-beam fuelling on S

- Beam current: 459.8 A (P_beam/E_B); the mark is 340 A (0.739).
- Monte Carlo pitch diffusion: Lorentz operator, ν = 2β(E_c/E)^1.5/τ_s with β = 0.600 (D into D–T) and E_c = 1,463 keV.
- The ions slow from 403 keV with injection at 50°. The absorbing boundary is |ξ| = √0.776; the diffusion reaches it before √0.846, so every ion that scatters out leaves inward. Capture is taken as perfect.
- The first-draw window is 0.0194, as in the kill round.

| End energy | Captured | Resolution doubled |
|---|---|---|
| 30 keV | 351 A (0.763) | 352 A |
| 45 keV | 328 A | 330 A |
| 30 keV at half the scattering rate | 268 A | — |

**PASSES FIRST SCREEN, marginal.** It holds only with the faster scattering normalisation and the 30 keV end. Collisions are taken with a cold bulk, which overstates scattering on the plug's hot ions. It owes the capture itself and the 789.5 MW heat ledger.

## 18 · S1 polarised solid supply

The ledger is re-solved at fixed P_f and volume with n = N0/√G (G 1.35, ideal source). Fuel clocks scale with n; at G = 1 the machine reproduces P to 0.

| Host | κ 0 | κ 0.25 |
|---|---|---|
| Coincident | 268.6 MW (268.6 with resolution doubled) | 300.7 MW |
| Separated | 391.3 MW | 450.6 MW |

The mark is ≤ 300 MW at κ ≤ 0.25. It **passes at κ 0** on the coincident host and misses by 0.7 MW at κ 0.25. The named-source part fails today: T-333's supply gives G 1.011 (P 0.9). It owes a named source and τ_spin ≥ 5 τ_fuel.

## Item 7 · ideal-limit kill bounds

These are bounds only; nothing further was built for any of them.

**J4 (24).**
- Maxwellian differential current: 920 × 20 / 88.6 = 207.7 A, costing 4.2 MW against the 50 MW limit.
- Polarisation capacitance: 2π ρ L / B² = 2.5e-4 F, with ln(r₂/r₁) = 1.
- That current holds 20 kV only for growth rates γ ≤ 41 /s.
- **OPEN:** the lab has no J0 growth rate.

**V3 (21).**
- At D7's own 0.60 handoff the batch is 9.98 s. Perfect spin exchange and 60% expansion work give 208.5 MW.
- At T-350's 0.733 handoff the batch is 8.17 s and the bound is 224.3 MW.
- Both are within 260, so the ideal bound passes. The seat's own 95% case is 252.1 / 277.5 MW.

**W4 (08).** The perpendicular alpha reservoir is 397.7 MW against 293 required. That passes only if the wave avoids absorption at the D fundamental (Doppler selection). Shared by perpendicular pressure (0.203 / 0.323), only 250 MW is available, ×1.17 short.

**W5 (22).** At the D fundamental (6.0e7 rad/s), the 20 TW cap allows U ≤ 0.33 MJ. An overlap of 1 meets the 0.163 required. **OPEN:** the lab has no J0 restoring-work debt.

## 16 · hydrogen blanket

Net purchase is 2P_abs + 150 − 0.38(414.6 + 600 + P_abs):

| Case | Ratio | Mark |
|---|---|---|
| κ 0 | 2.168 | 1.8 |
| κ 0.5, coincident (P_ext 530.9) | 1.499 | 1.8 |

**FAILS ×1.20.** It is dead as priced, as the kill round said.

## Interpretations made

1. **E1 and the conversion efficiency.** E1 is scored at the space-charge-limited ceiling at η = 1, with the required η reported. The lab has no collector efficiency, so A2, D3 and H2 owe one.
2. **E1 gap and returning electrons.** E1 uses the kill round's 2 m gap and 0.02 T, with ions only. The returning electrons and the virtual-electrode check are owed.
3. **B3 grading.** B3 is credited with the mean wall energy per species, the most favourable grading.
4. **E2 scattering and end energy.** E2's scattering normalisation is the faster of two textbook conventions. Its end energy is T_i, the more favourable choice.
5. **E5 and the plug.** E5 lets the plug's synchrotron term share the wall reflectivity.
6. **V1 scope.** V1 is a bound on the T-352 heavy20 run, not a new Lagrangian cold-mass solver. C5 uses T-352's own burn-through trigger.
7. **W4 bound.** W4's most favourable bound assumes no absorption at the D fundamental.
8. **V3 seat budget.** V3 takes the seat's own budget terms and scales them by batch time.
