# T-322 · Does the sloshing-ion end cell have a charge-neutral root in the monotone potential class?

GPU, Warp on the RTX 4060 Ti: 13.06 active GPU minutes (clamped 13.01) against a projection of 12.8 and a cap of 90; host linear programming 0.83 min. One detached launch, run 01:03–01:18 on 2026-12-15 after T-314 released the slot.
- Data: [`t322_charge.json`](t322_charge.json); per-walk units in `logs/t322/units`.
- Code: `scripts/t322_charge.py` (driver, gates, walker copy), `scripts/t322_score.py` (validation, toggles, verdict). It imports the T-298, T-304 and T-308 modules unchanged.
- Tests: `tests/test_t322_charge.py`, 6 passing.
- Specification: [`notes/t319_beam_selfbath_spec.md`](../notes/t319_beam_selfbath_spec.md) (Astra reviewer A), charge half only (§1, §4, §5, §8), by the chair's ruling.

**Model.** The sealed T-308 orbit walker (`K8.sel_walk`) runs on trial potentials. The trial class is the original outer-0 Φ plus corrections at 32 knots, one at each charge bin's middle face. The corrections are piecewise linear in r on each leg and zero at T, b, p, O and the faces either side of p. Monotonicity is imposed on the total Φ at every face: falling T→b, rising b→p, and non-positive, non-increasing slopes p→O.

On every trial the §4.1 populations are rebuilt by κ quadrature on that trial's own Φ: passing fuel, and connected cold, warm and hot electrons. The frozen T-298 trapped fuel is kept. The self bath is the T-308 walker's legacy isotropic term, on (from outer 0) and off, as the two self brackets.

The charge residual in each region is ρ = (Q_c,p05 · R / R_p05 − Q_c) / V, scored against δ = max(0.0005, min(0.005, 0.05 n_e)). Q is the largest abs(ρ)/δ over 32 bins, 64 half bins and both stations.

The solver is sequential linear programming on the 32 knots: a 20 kV trust region halved when the rewalk's charge grows, Broyden secants on R, damping ½ over 2 kV, and backtracking. Four chains (self on and off × original and flatter start), 4,096 paths per walk, at most 7 walks each. Each candidate is then validated afresh on 8,192 paths with a delete-one-group jackknife. Scenario: outer mirror 0 kV, ε_c −5 keV, λ_low 30 /s.

## What it says

**No charge-neutral root found before the walk limit: positive charge at the inner turn is the obstruction, on both self brackets and from both starts.** The worst region in every walk of every chain is half bin 19 (z 2.71–2.94 m, B 6.4–7.6 T), the inner turning flank in bin 9. There the validated residual is +0.30 to +0.32 n₀, and Q is 60–64 against the required 1.

**The inner-turn bound excess is roughly four times the rule's 0.03 n₀.** On the free slab in bin 9, beam charge plus frozen trapped fuel exceeds the connected-electron ceiling β e^(−d★) by +0.117–0.129 n₀ for the four validation candidates (jackknife SE 0.001) and 0.114750–0.130516 n₀ across the 28 walks. With the trapped fuel removed the excess is still about +0.09 n₀.

**Moving the potential does not shift it.** The chains moved Φ by up to 5 kV (original start) and 14–19 kV (flatter start). Bin 9's residual moved by at most 0.03 n₀, and Q never fell by more than the walk-to-walk scatter (about ±0.7).

The linear model's own optimum inside a 20 kV trust region was already Q 47–51 at the first step of every chain. Within reach of this class, a local step cannot neutralise the inner turn.

**Verdict (chair's ruling, 2026-12-15): no root found in the monotone class; solver stalled; not a proof.** A stall is not a converged start, so the NO ROOT rule's wording ("at both converged starts on both brackets") is not met. All four chains stopped at the 7-walk cap with the trust radius collapsed to 0.3–1.25 kV and no improvement beyond the scatter after walk 1. G8 (settling) failed: walk-to-walk charge changes of 0.02–0.07 n₀ for 1–7 kV moves. Three gates were met only by deviations from the brief: the manufactured gate needed central differences and in-step trust shrinking; G1 classed FP32 saddle ties and gated the p05 slice on its aggregate; and G7's late-residence share was built wrongly and not evaluated (see below). The closure does not rest on the solver. The inner-turn bound is a necessary condition evaluated on each walked state, and it is exceeded by 0.114750–0.130516 n₀ across all 28 walks, above the 0.03 margin. The linear model's best step inside 20 kV still leaves Q at 47–51 against 1. Stage 0 gives the same sign analytically, and T-325 found the same conflict independently on the frozen fields. On that evidence the plug is closed on charge for this profile class (D46). Still open: a potential far outside the trust path, a non-monotone profile, or a new negative-charge reservoir on the inner flank.

**The station currents are not the problem.** Every validated candidate has I_b/I_p within 10%: 0.917, 0.928, 1.012 and 1.016. The failure is the charge balance alone.

## Stage 0: the inner-turn bound on the saved T-308 units (CPU)

| | self on (`outer0_100`) | self off (`outer0_noself`) |
|---|---|---|
| bin 9 beam density | 0.3036 n₀ | 0.3037 n₀ |
| connected-electron ceiling, bin 9 | 0.1987 n₀ | 0.1987 n₀ |
| excess, zero fuel / frozen trapped fuel | +0.105 / +0.135 n₀ | +0.105 / +0.135 n₀ |
| I_p at the saved point | 346.7 A | 179.0 A |
| current limit, zero fuel / frozen fuel | 226.9 / 192.7 A | 117.1 / 99.5 A |
| missing negative charge | 0.410 n₀ m³ = 3.28 C | |
| §1 comparison reproduced (SEC1) | yes | yes |

## Gates

| Gate | Result |
|---|---|
| G0 C_base replay (T-304 groups 100–103) | bitwise identical, 48 s |
| G0 outer0_100 replay (T-308 groups 0–3, 37 arrays) | bitwise identical, 45 s |
| Walker copy against `T8.run_sel` (512 paths) | bitwise identical, every tally |
| Pause / resume (paused after 7 launches) | bitwise identical |
| G1 turns and classification (1,576 and 1,832 probe points, 257 and doubled faces) | 0 wrong outside 2e-5 in y; flight error ≤ 0.067%; b05 slice ≤ 4e-6 |
| G1 saddle choice | in the Warp CPU smoke, 6 (original) and 28 (flat) FP32 picks differ from the exhaustive maximum, all by ≤ 2.1e-6 in y (below the 2e-5 tie band), classified as ties |
| G1 p05 slice | ≤ 4.2e-5 per orbit, except, in the smoke, 71–72 orbits that turn inside the slice (0.7–1.7%, the sealed walker's FP32 turn point); slice aggregate −0.05% |
| G1 frozen q at b, p, bin 22 | 0.02378889, 0.32341618, 0.19283613 recovered |
| G1 κ integrals against independent quadratures (2,048 nodes) | fuel 5e-5, cold 5.6e-5, warm 1.5e-5 n₀; hot identical |
| G1 manufactured neutral profile, 4 kV and 1 kV | recovered to 1.7e-5 and 2.9e-5 n₀ (14 and 24 steps) |
| Admissibility (LP, FP32 monotone, saddle emulation) | original and flatter start admissible (flatter start up to 19.0 kV) |
| G7 ledgers, every walk | probability 1e-14; energy ledger 4e-5 keV; generator − bias within 3 SE; no fatal, missed-phase or negative-k paths; residence identity ≤ 6e-11; live at 10 s 1e-43 to 1e-63. **Late-residence share not evaluated correctly** (see below) |
| G8 settling | not met: walk-to-walk charge changes 0.02–0.07 n₀ for 1–7 kV moves |
| G9 precision (validation, 16 groups) | met: ESS 1,519–5,371, top share ≤ 0.41%, group ≤ 7.0% |
| G10 off bracket (off_orig): Δt 50, 25 µs, doubled mesh, seed and N | all met: currents ≤ 1.0%, residuals ≤ 0.003 n₀ |
| G10 on bracket (on_flat) | currents within 5% (Δt 50: −4.0%, Δt 25: −2.8%); residual shifts 0.0033–0.0038 n₀ against 0.003 at Δt 50, Δt 25 and seed (mesh met) |
| G10 stations 0.05 → 0.025 m | met on all four: I_p ≤ 0.9%, ratio ≤ 0.8% |

Every G10 shift is at most 0.005 n₀. That is under a twentieth of the bound violation, so the verdict is unchanged under every refinement.

## Per chain (validated, 8,192 paths)

| Chain (from walk) | Q (adverse) | half 19 | bin 9 | bin 22 | bin 25 | bound, bin 9 | I_b/I_p | I_p | max ΔΦ | P₃₀₈ (one-sided) | 0.475 I_p (one-sided) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| self on, original (c0_w1) | 64.3 (64.7) | +0.322 | +0.258 | −0.090 | −0.216 | +0.124 | 0.917 | 340.2 ± 3.0 A | 5.0 kV at 2.71 m | 170.6 (168.1–173.1) MW | 161.6 (159.2–164.0) MW |
| self on, flatter (c1_w1) | 64.1 (64.5) | +0.321 | +0.251 | −0.083 | −0.204 | +0.117 | 0.928 | 371.2 ± 3.5 A | 14.3 kV at 8.23 m | 186.1 ± 1.8 MW | 176.3 MW |
| self off, original (c2_w0) | 59.9 (60.2) | +0.300 | +0.272 | −0.097 | −0.222 | +0.129 | 1.012 | 175.7 ± 1.1 A | 0 | 88.1 (87.2–89.0) MW | 83.5 (82.6–84.3) MW |
| self off, flatter (c3_w3) | 60.2 (60.5) | +0.301 | +0.265 | −0.085 | −0.207 | +0.122 | 1.016 | 192.5 ± 1.9 A | 19.1 kV at 8.23 m | 96.5 ± 1.0 MW | 91.4 MW |

Residuals are in n₀. The bound is beam plus frozen trapped fuel minus the connected-electron ceiling. ΔΦ is measured from the original outer-0 Φ; the flatter start alone moves up to 19 kV.

The current limit with the frozen fuel / with zero fuel is:
- 196 / 231 A (on, original);
- 219 / 258 A (on, flatter);
- 99 / 117 A (off, original);
- 112 / 132 A (off, flatter).

Missing negative charge is 0.36–0.39 n₀ m³.

Power is conditional on a root, which none of these candidates is. The figures are therefore what each ruler gives at the candidate, not a power at a neutral point.

At the worst cell (half 19, Φ −18.7 to −17.2 kV with self on), the charges are:
- beam 0.351 n₀;
- passing fuel 0.113 n₀;
- connected cold electrons 0.172 n₀;
- half the trapped fuel 0.030 n₀;
- no warm or hot electrons.

The ceiling there is 0.183 n₀.

## Sensitivities (item 6 toggles, on each validated potential)

| Toggle | bin 9 change | I_p change | Q |
|---|---|---|---|
| trapped fuel removed | −0.030 n₀ | +0.01 A | 54.0–58.4 |
| trapped fuel doubled | +0.030 n₀ | −0.01 A | 65.9–70.3 |
| transmitted cold electrons removed | +0.041 to +0.051 n₀ | −5 to −11 A | 69.2–71.5 |

The trapped fuel moves bin 9 by ±0.03 n₀. That is a quarter of the excess, so even with no trapped fuel the inner turn stays about 0.09 n₀ over its ceiling.

This agrees with T-325's frozen-profile fit:
- its choke-side sign problem (bins 0–4) is a trapped-fuel effect;
- the binding conflict is the inner flank, bins 8–12, which is where every T-322 chain stalls.

## What did not work as written

- **Manufactured gate.** With forward-difference Jacobians, the 4 kV manufactured profile stalled at max abs(ρ) 0.0055 n₀. The half bins next to T are strongly nonlinear for sub-kilovolt steps. With central differences (±0.1 kV) and the trust radius allowed to shrink inside a step (down to 1/4,096), both the 4 kV and a 1 kV profile recover. The gate requires both.
- **G1 tolerances on the sealed walker.** The brief's per-orbit 0.2% slice tolerance cannot be met by orbits that turn inside the p05 slice, because the sealed kernel's turn point is FP32. These were gated on the slice aggregate (−0.05%) instead. FP32 saddle choices within the 2e-5 tie band were classified as ties. The sealed arithmetic is unchanged.
- **G7 late-residence share.** The sealed walker tallies ages only for scenario 0, which has no pump. My check divided that scenario's late residence in b10 and p05 by the pumped scenario's b05 and p05 residence. That gives 5.6–6.4 (b) and 0.06 (p) and fails by construction.

  A correct check needs ages on the production scenario, which the sealed kernel does not record. Production live mass at 10 s is 1e-43 to 1e-63, so the last-2-s share is negligible. Even a large error there could not move Q from 60 to 1.
- **Convergence.** The four chains stalled at the 7-walk cap rather than converging. By the chair's ruling a stall is not a converged start, so the result is "no root found", not a proof (see the verdict).
- **Knots and baths.** Knots sit at each bin's middle face. The legacy self bath is frozen at its outer-0 values (smode 1 or 0) rather than recomputed. No pruning. The GPU cap is counted on raw launch wall time.
