# T-362: the helium debt on the plain tandem

**Verdict.** Seat B's helium debt (H5) is confirmed in the T-350 model. Thermal He²⁺ behind twice the fuel barrier lives 85 s (P), 2,254 s (S) and 1,993 s (F), against the 8.17 s that 5% ash allows. These are axial lifetimes: the model has no radial loss term. Granting a classical radial time of about 49 s (Council 20 kill round §2 "06", hand estimate) lowers the extra helium sink needed only to about 0.096 / 0.101 / 0.100 s⁻¹, so the debt stands.

Without a helium exhaust:
- **Ash caps the barrier.** The cap is x ≤ 1.66 on the coincident host and x ≤ 1.99 on the separated host. Both are below T-350's x ≥ 2 box.
- **No product survives.** Re-optimised inside the cap, none of H2, B4, A5 or D3 keeps its mark. The least absorbed input is 1,326 MW (coincident, at the refined cap 1.657; T-376) and 1,602 MW (separated), against 1,042 MW for the loosest mark.
- **T-350's passes now carry an ash condition.** Either an exhaust removes alphas fast before they thermalise, or a selective helium sink removes 0.11–0.12 s⁻¹. The fast-exit share needed is 0.930 (P), 0.9973 (S) and 0.9970 (F). T-360's first-contact upper bounds are 0.83 / 0.92 / 0.88 at base width and 0.89 / 0.98 / 0.93 at doubled width, so none reaches it.

**H4.** L2 reproduces the desk's price for dumping the ion surplus as extra fuel loss: 2.29 / 2.83 / 2.98 MW of electron exhaust per MW of surplus.

**H1.** The fast-alpha inventory the GPU run measures (2.25 / 3.55 / 3.67% of n0) and the 0.73 handoff both stand, within 2% and 0.04 of T-350's proxies.

Spec: [notes/council19_kill_round.md](../notes/council19_kill_round.md) §0 (lines 7–51).

## L1: helium lifetime and the ash cap (CPU)

**Method:**
- **Operator.** T-313's helium tensor (D/T bath, helium test mass) runs in the T-277 operator on both T-350 masks: R 20 coincident (plug ratio 20) and R 20 separated (plug ratio 3.07). There is no rotor potential.
- **Barrier.** The helium barrier is 2x in T_i units.
- **Clock.** 0.0815 √(4.0015/2.0136)/4 = 0.02872 s.
- **Two lifetimes.** The principal lifetime is 1/λ_min. The mean first exit is for isotropic injection at 45 keV, from the integrated survival solve K g = g₀, τ = v·g. Both use meshes 1–2 extrapolated, as T-350 does.
- **Ash.** a P_H τ, with a = 0.008351 s⁻¹ and T-350's P_H(x) ≈ 0.73.

**Gates:**
- **Knots.** T-350's D and T knots at x = 2 and 6, on meshes 0 and 1 and both masks, are reproduced to rounding (largest relative difference 2.55e-15), not bit for bit. Both runs use the same operator, so this checks the plumbing, not the D and T lifetimes; there is no independent validation of the knots at low x.
- **Mesh rule.** At the coincident cap bracket, mesh 1→2 moved x = 1.75 by 11.7%. It stayed on the same side, but this is over the 10% rule, so I added mesh 3 (896 × 1,280) there. Meshes 2→3 move the bracket points by 4.0% and 3.0%, and the cap moves from x = 1.679 to 1.657. Every other bracket point and row moved ≤ 9.1% from mesh 1 to 2, and none changed side.

**Rows as they stand.** The mean first exit and the principal lifetime agree within 0.1%.

| Row | Host, x | Axial He lifetime (s, no radial loss term), mesh 1 / 2 / extrapolated | Ash at T-350's P_H | Largest P_H for 5% ash | Fast exit needed | Selective sink needed (s⁻¹), T-350 P_H / L3 P_H |
|---|---|---|---|---|---|---|
| P | coincident, 2.678 | 104.1 / 94.6 / **85.1** | 0.52 | 0.0704 | **0.930** | 0.111 / 0.116 |
| S | separated, 4.561 | 2,492 / 2,373 / **2,254** | 13.8 | 0.00266 | **0.9973** | 0.122 / 0.122 |
| F | separated, 4.496 | 2,124 / 2,058 / **1,993** | 12.2 | 0.00300 | **0.9970** | 0.122 / 0.121 |

The desk estimated:
- **P:** at least 59 s, with about 98 s from log interpolation. Measured 85 s (axial).
- **S and F:** about 3,300 and 2,850 s extrapolated. Measured 2,254 and 1,993 s (axial).

The desk's lower bounds hold: at x = 2 it gave ≥ 10.6 s coincident and ≥ 5.2 s separated, and the measured values are 16.9 s and 8.45 s (8.56 s separated on T-376's independent, converged boundary assembly).

**Helium lifetime against x** (mean first exit, s, meshes 1–2 extrapolated):

| x | 1.0 | 1.25 | 1.5 | 1.75 | 2.0 | 2.25 | 2.5 |
|---|---|---|---|---|---|---|---|
| Coincident | 1.77 | 3.15 | 5.78 | 9.39 | 16.9 | 31.9 | 58.9 |
| Separated | 0.94 | 1.66 | 2.84 | 4.97 | 8.45 | 15.0 | 25.2 |

**Ash cap** (largest x with ash ≤ 0.05):
- **Coincident:** 1.657 (meshes 2–3; 1.679 on meshes 1–2).
- **Separated:** 1.985.

The separated host misses x = 2 narrowly: at x = 2 its ash is 0.0516 on the extrapolated lifetime (8.45 s). T-376 rebuilt the boundary independently (cut cells at the analytic edge of the loss region, meshes 1–3): the lifetime converges to 8.56 s (mesh movement 0.03%), ash 0.0523, 4.7% above the allowance, so x = 2 is excluded. The first-order extrapolation from the staircase meshes 1–2 had understated the lifetime by 1.4%; the caps below rest on the same extrapolation and are not recomputed.

**T-350 re-optimised under the cap (output iii):**
- **Box.** T_e 30–180 keV, x from 1 up to the cap, κ 0–1, with no extra pump power.
- **New fuel knots.** I added knots below x = 2 at x = 1 and 1.5 (meshes 1–2 extrapolated, clocks):

| Host | D at x = 1 / 1.5 | T at x = 1 / 1.5 |
|---|---|---|
| Coincident | 14.6 / 27.8 | 15.9 / 29.3 |
| Separated | 9.5 / 17.5 | 10.2 / 18.2 |

- **Validation.** No beam validation covers x < 2.

| Host (cap used) | Least P_ext (MW), where | H2 (< 1,042 / 992) | B4 (≤ 789.5 / 739.5) | A5 (≥ 1.10), best ratio | D3 (≤ 750) |
|---|---|---|---|---|---|
| Coincident (x ≤ 1.657) | 1,326 at κ 0, T_e 30 keV, x at the cap | fails | fails | 0.70 / 0.68 | fails |
| Separated (x ≤ 1.985) | 1,602 at κ 0, T_e 30 keV, x at the cap | fails | fails | 0.58 / 0.57 | fails |

- **Anchors.** The two figures in the H2, B4 and A5 columns are for anchor 0 and 50 MW.
- **Box edges.** Every least-input optimum sits on two edges of the box: the ash cap in x, and T-350's T_e floor of 30 keV (T_e = T_i). The A5 optima do not: the best ratios 0.70064 (coincident) and 0.58341 (separated) sit at T_e 31.71 and 35.24 keV, still at the cap in x.
- **Coincident cap.** The row is priced at the refined cap 1.657 (meshes 2–3; T-376). At the mesh 1–2 cap of 1.679 the same search gives 1,281 MW and A5 0.714 / 0.696.

## L2: the ion surplus as extra axial fuel loss

`t350_plant_ledger.surplus_as_fuel_loss` is a new function. No existing function changed: the regression on the three archived rows is 0.0 MW, and the T-350 tests pass.

**Method:**
- **Fuel loss.** Δd = −F_i / [K(1+x)] is added once to d, and so to j and j′.
- **Voltages.** Both electron voltages are re-solved by the Cohen shape at fixed T_e, x, κ and beam.
- **Gates.** The surplus goes to 0.000 MW, and current closure holds to 0.

| Row | Extra current (A) | y′ → y_new | Added electron MW, frozen → solved | Solved MW per MW | New absorbed MW with 50 MW anchor |
|---|---|---|---|---|---|
| P | 675.3 (desk 675) | 6.029 → 5.781 (5.78) | 198.2 → 170.7 (198 → 171) | **2.290** (2.29) | **617.0** (617) |
| S | 2,027.4 (2,027) | 5.726 → 4.760 (4.76) | 1,208.3 → 956.1 (1,208 → 957) | **2.827** (2.83) | **1,768.2** (1,769) |
| F | 2,097.3 (2,098) | 5.505 → 4.612 (4.61) | 1,300.9 → 1,031.0 (1,301 → 1,030) | **2.982** (2.98) | **1,976.6** (1,976) |

The desk's table is confirmed to within rounding.

## L3: fast-alpha inventory and handoff on the plain-tandem masks (GPU)

**Method:**
- **Kernel.** T-297's kernel (`t297_alpha_te.run_paths`, imported unchanged), with one mask per row:
  - choke ratio 20;
  - plug ratio 20 (P) or 3.07 (S, F);
  - barrier χ = 2x: 5.357 / 9.121 / 8.992.
- **Electrons and fuel.** Electrons at the row's T_e. The D and T weights are 0.5, as in T-297.
- **Births and handoff.** Births are mono 3,520 keV and isotropic; the handoff is at 45 keV.
- **Paths.** 262,144 per row and rate, in 32 groups.
- **Step doubling.** Paired step doubling, rates 256 and 512, on the same Philox stream.
- **Exact quantities.** The inventory, P_H, first exits and heat come from the kernel's stop steps and FP64 sums.
- **Sampled quantities.** The pressure split and the pitch histogram come from samples of the live population every 2 τ*.

**Gates:**
- **Energy closure.** ≤ 0.08%.
- **Step doubling.** Shifts the inventory by ≤ 0.05% and P_H by up to 0.001045 (P row). The gate tests only the inventory (5%) and energy closure (0.5%); the P_H shift is reported, not gated.
- **Unresolved paths.** None at the 640 τ* horizon.
- **Pilot.** An 8,192-path pilot showed 0.57% closure on F; this was noise, and with 32× the paths it falls to 0.02%.

**Results.** Rate 256; rate 512 agrees within the gates.

| Row | Fast-alpha fraction a⟨t > 45 keV⟩ | T-350 proxy | Handoff P_H | First exits (prompt) | Mean exit energy, share ≥ 400 keV | p_scalar MPa (proxy) | p⊥ / p∥ (MPa) | Heat to e / D / T (share of birth energy) |
|---|---|---|---|---|---|---|---|---|
| P | **2.251% ± 0.001** | 2.26% | **0.767** | 0.233 (0.024) | 1.50 MeV, 0.80 | 0.209 (0.202) | 0.223 / 0.183 | 0.48 / 0.25 / 0.17 |
| S | **3.549% ± 0.002** | 3.62% | **0.730** | 0.270 (0.025) | 1.69 MeV, 0.90 | 0.375 (0.365) | 0.403 / 0.320 | 0.27 / 0.35 / 0.24 |
| F | **3.669% ± 0.002** | 3.74% | **0.725** | 0.275 (0.025) | 1.70 MeV, 0.90 | 0.392 (0.381) | 0.421 / 0.333 | 0.25 / 0.36 / 0.25 |

- **Mean time above 45 keV.** 2.70 / 4.25 / 4.39 s.
- **Pressure anisotropy.** The population is perpendicular-heavy: 71–72% of its energy is in K⊥, so p⊥/p∥ is 1.21–1.27.
- **Pitch histogram.** In the JSON.
- **Cross-check with T-360.** The collision-only first exits match T-360's contact-off baselines (0.226 / 0.265 / 0.269), which come from an independent adjoint solve.

## Readings and limits

1. **Which lifetime sets the ash.** The ash decision uses the source-weighted mean first exit, which equals the principal lifetime within 0.1% here. Ash = a P_H τ is a trace, ion-only, one-rate model. It omits hot-electron scattering of helium, any ambipolar or radial helium loss, and finite-orbit effects. Any of these would shorten τ. At separated x = 2 the independent axial-only rebuild (T-376) gives 8.562 s and ash 0.0523, 4.7% over the cap. A 4.45% shorter lifetime reverses the verdict.
2. **Re-optimisation box.** The re-optimisation stays in T-350's box apart from extending x below 2, where it has new fuel knots and no beam validation. Only the least-input optima sit on the T_e = 30 keV floor. The A5 steam optima sit at 31.71 keV coincident and 35.24 keV separated. Colder electrons below 30 keV are outside the model.
3. **What L3 does not include.** No waves, no ash dilution of the fuel (D and T stay at 0.5 n0 each, as in T-297), and the electron density is not raised by the alphas. The desk's note that 3.6% fast alphas at fixed electron density cost about 14% of fusion stands as written; L3 does not test it.
4. **Interpretations:**
   - (iv)'s "fast-exit fraction" is 1 − the largest P_H allowed, compared directly with T-360's exit shares.
   - The sink rate uses the desk's one-rate formula, max(0, a P_H/0.05 − 1/τ).
   - Mesh 3 was added only where the 10% rule asked for it.

## Forecast (chair, D45)

| Forecast | P | Result | Score |
|---|---|---|---|
| He lifetime ≥ 5 × 8.17 s on all of P, S, F | 85% | 85 / 2,254 / 1,993 s (axial) | HIT |
| Natural-ash point inside the box (x ≥ 2) on either host | 15% | caps 1.657 and 1.985 | HIT (none) |
| With the ash cap and no pump, one of H2, B4, A5, D3 keeps its mark | 15% | none (P_ext ≥ 1,326 MW, A5 ≤ 0.70) | HIT (none) |
| L3 fast-alpha fraction on S within 20% of 3.6% | 70% | 3.549% | HIT |
| L3 handoff within 0.05 of 0.73 | 50% | 0.767 / 0.730 / 0.725, all within | no lean at 50%; outcome yes |

No calibration line is needed.

## Compute

| Job | Cost | Cap |
|---|---|---|
| L1 and L2 | 129 CPU s | |
| Mesh-3 refinement | 47 CPU s | |
| Timing pilot | 5 CPU s | |
| **CPU total** | **181 CPU s** | 480 |
| L3 pilot | 7 GPU s | |
| L3 full run | 69 GPU s | |
| **GPU total** | **76 GPU s** | 600 |
| Tests | 2.3 s | |

**Code and data:**
- [`scripts/t362_helium_debt.py`](../scripts/t362_helium_debt.py), modes `l1`, `refine`, `l3`.
- [`scripts/t350_plant_ledger.py`](../scripts/t350_plant_ledger.py), `surplus_as_fuel_loss`.
- [`tests/test_t362_helium_debt.py`](../tests/test_t362_helium_debt.py).
- [`t362_helium_debt.json`](t362_helium_debt.json).
