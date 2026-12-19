# T-298 · Fuel pump on the resolved end-cell profile

**PRELIMINARY.** The kernel has not yet been reviewed by the Astra desk. Gate 1 fails one sub-check and gate 6 does not resolve its 2% bound (see Gates). Data: [`t298_pump_profile.json`](t298_pump_profile.json). Specification: [`notes/t289_end_cell_profile.md`](../notes/t289_end_cell_profile.md) §1–§4.4, with the chair's rulings. Code: `scripts/t298_pump_profile.py` (driver), `scripts/t298_kernel.py` (GPU kernel), `scripts/t298_geometry.py` (profile and host quadratures), `scripts/t298_gates.py`, `scripts/t298_score.py`. Tests: `tests/test_t298_geometry.py`.

## What it says

On the T-289 end-cell profile at 180 kV and 5 T, with a 10 ms pump on closed time and D and T fuel as the only scatterers, the fuel pump rate is:

- S: **0.0843 ± 0.0023 s⁻¹**
- M: **0.1209 ± 0.0031 s⁻¹**
- Lg: **0.2203 ± 0.0039 s⁻¹**

M is 58% above the flat T-282 value of 0.0763 used by every budget since T-283. The rate is proportional to the flare length L (choke T to dip b) within 2.2%: p/L is 0.0205, 0.0201 and 0.0200 s⁻¹ per metre.

A weighted straight-line fit gives **0.0198 ± 0.0007 s⁻¹ per metre of flare**. On the 5 MW per 0.001 s⁻¹ ruler that is **99 ± 3 MW per metre of flare** at 5 T. T-378 replayed the slope. Refinement remains unresolved and the ±3 excludes systematic error. Per metre of the T-to-p span (6.00, 8.74 and 16.03 m) it is 68 MW. Both are linearised costs: the budget has not been re-solved.

The pump scales with the central field (p ∝ B0, exact in this model):

| Case | L (m) | 5 T | 4 T | 3 T |
|---|---:|---:|---:|---:|
| S | 4.12 | 0.0843 | 0.0674 | 0.0506 |
| M | 6.00 | 0.1209 | 0.0967 | 0.0725 |
| Lg | 11.00 | 0.2203 | 0.1762 | 0.1322 |

The per-metre cost falls with the field in the same way: 79 MW per metre at 4 T and 59 MW per metre at 3 T. Against the old field-scaled flat rates (0.0611 and 0.0458 s⁻¹ at 4 and 3 T), M adds about 0.036 and 0.027 s⁻¹, roughly 180 and 130 MW on the ruler.

What this changes: the pump debit in the T-290 to T-296 budgets is understated for any flare of about 4 m or longer. The budget needs re-solving with these rates before any margin is quoted.

**Forecasts** (lab row T-298):

- The chair (Fable) placed all three cases too low: S 0.063 (0.048–0.080), M 0.092 (0.070–0.115), Lg 0.168 (0.125–0.21) are all **MISS**, and the forecast slope of 0.0153 per metre is low by 23%.
- Fable's other calls:
  - proportional to L within 8%: **HIT** (2.2%);
  - bridge within 10%: **HIT**;
  - warm over cold angular 0.78–0.92: **HIT** (0.821);
  - speed diffusion and drag −3% to +10%: **MISS** (+12.5%).
- The Astra desk's T-289 forecast puts all three inside its ranges: S 0.071 (0.045–0.11), M 0.104 (0.066–0.16) and Lg 0.190 (0.12–0.29) are all **HIT**. Its central values are 14–16% low. Its note gave about 86 MW per metre of flare; we measure 99.

## The ladder (M, 5 T, 24 groups)

| Step | p (s⁻¹) | Factor | Astra running p, factor |
|---|---:|---:|---:|
| Flat T-282, self-consistent | 0.0763 | | 0.0763 |
| Cold: full profile, cold pitch, uniform f = 0.02684 | 0.0896 ± 0.0011 | | (thermal step 0.0649, 0.85) |
| (i) T→b ramp, absorbing step at b, warm angular, uniform f | 0.0517 ± 0.0006 | 0.677 of flat | 0.0454 (0.85 × 0.70) |
| (ii) Full profile, warm angular, uniform f | 0.0735 ± 0.0012 | 1.424 over (i); 0.821 of cold | 0.0681 (1.50) |
| (iv) Mapped f_pass, closed trapped density, warm angular | 0.1075 ± 0.0019 | 1.462 | 0.0967 (1.42) |
| (iii) Full warm operator (speed diffusion and drag), re-closed | 0.1209 ± 0.0031 | 1.125 | 0.104 (1.07) |

The Astra desk got the ladder shape right; its two closing factors were each a few per cent short. The largest step is (iv): mapping the passing density, which rises steeply toward the choke, and closing the trapped density adds 46%. Speed diffusion and drag add a further 12.5%, above both forecasts.

## Plateau bridge

The bridge is a 0.05 m ramp, then a 6 m plateau at (r, φ) = (0.30, −1), with an absorbing step where y − 0.30k > 6. It uses cold pitch, uniform f = 0.02684, kicks on the plateau only, and the pump on closed time.

- p = **0.0768 ± 0.0011 s⁻¹**, 1.006 times T-282's 0.0763: **PASS** (within 10%). No lumped mode was needed.
- Gate-3 layer formula: p_layer = 0.0783 (D 1.29 × 10⁻⁴, T 1.42 × 10⁻⁴ s⁻¹ per entry). Ratio 0.981.
- At 0.95 f: p = 0.0746 ± 0.0012, so d ln p / d ln f = 0.56. T-282 found 0.37–0.66, mean 0.46.
- Flat closure: f = f_pass,b + 0.075 p with f_pass,b = 0.021115 on the plateau. It closes at f = 0.02688 and p = 0.0768, which reproduces T-282's 0.02684 and 0.0763.

## Per-species detail (5 T)

All three (iii) values below are from the last closure iteration.

| Case | P_pump D, T (per entry) | Pumped entry W/T, D and T | Removal W/T, D and T | Ever closed, D and T | Residual / P | ESS D, T (top-ten share) ¹ |
|---|---|---|---|---|---|---|
| S (iii) | 1.42, 1.46 × 10⁻⁴ | 1.07, 1.13 | 1.04, 1.11 | 0.54%, 0.51% | 0.19%, 0.17% | 1125 (2.8%), 2313 (1.4%) |
| M (iii) | 2.07, 2.12 × 10⁻⁴ | 1.07, 1.11 | 1.04, 1.09 | 0.65%, 0.61% | 0.20%, 0.19% | **435 (6.5%)**, 2446 (2.1%) |
| Lg (iii) | 3.77, 3.86 × 10⁻⁴ | 1.08, 1.13 | 1.05, 1.11 | 0.88%, 0.83% | 0.20%, 0.18% | 1083 (3.3%), 3488 (1.2%) |

- Entry rates per unit density are 637.8 (D) and 521.2 (T) s⁻¹. p = Σ_j ½ ν_j P_j.
- About 98.9% of entries return to the centre and 1.1% escape outward over O. The mean time to removal is 5.0–5.2 ms.
- ¹ Top-ten shares: M (iii) is exact, the ten largest parents pooled across groups (T-303 reran the 24 groups at the final field bit for bit and kept each group's ten). S and Lg give the largest single group's ten, which is only a lower bound on the pooled share.
- The D sample in M (iii) is dominated by a few heavy histories: effective sample size 435, top ten carrying 6.5%, one parent alone 4.4% of D and 2.4% of p (group 4, η < 0.90, w < 113/30). The T-282 standard was 3,000 and under 5%. The group jackknife includes their effect. [T-303](t303_pump_precision.md) settles it: with 96 groups the D effective sample size is 3,020 and p at the frozen field is 0.1199 ± 0.0014, and resampling the broad η < 0.90 band with 8 times the parents gives 0.1212 ± 0.0011.
- The occupancy identity 2 Σ V′ Σ_j ½ f_tr/(L_c τ) = p holds in every closed case (JSON `occupancy_identity`). Each record carries f_tr and f_pass per bin.

## Closure and uncertainty

The note's stop rule needs two successive |Δp|/p < 0.005, with the L1 residual < 0.02 and the 95%-weight bins changing by < 0.02. At 24 groups the sampled density map is rough at the 1% level, so that rule is met only by chance.

- M (iv) did not meet it in 8 iterations: p wandered between 0.1053 and 0.1086 after iteration 1.
- The estimator for every closed case is therefore the mean of p over post-burn-in iterations:
  - M (iv): iterations 3–7, from zero trapped density;
  - M (iii), S and Lg: 4 iterations at most, starting from the averaged field of the case before, with half mixing from the second update.
- The stop rule was met by M (iii) and Lg, but not by S or M (iv).
- The quoted SE combines two terms:
  - the group jackknife at the frozen density (delete one of 24 groups, mean over the averaged iterations; labelled as such in the JSON);
  - the scatter of the iterates, as their SD. It is not divided by their number, because successive iterates share sampling noise.
- Closure SDs are 0.0010 (M iv), 0.0004 (M iii), 0.0011 (S) and 0.0005 (Lg). Every case has SE/p under 3%, so no extra groups were run.
- The FP64 replay jackknife was not run.

## Gates

**Gate 1, deterministic orbit and source: FAIL on one sub-check.**

- Passes:
  - Philox key vector.
  - b two-sign density formula to 1.3 × 10⁻¹⁶, and one-sign values to 3.8 × 10⁻⁵ relative.
  - Envelope: analytic against resolved to 1.8 × 10⁻¹⁵ T.
  - Collisionless run, 131,072 rays: y and k bitwise unchanged; 1 fate mismatch against the FP64 host oracle, a D ray launched on the choke knife edge (y − 5k = 1.2 × 10⁻⁷ after the FP32 source guard) that turned back 3,639 times just short of the choke face and ran to the 5τ horizon as residual where the host returns it (T-303 replay; collisions move such rays off the edge, and its stratum weight is 4.9 × 10⁻⁸); no stalled particles.
  - Profile quadrature against a 16× refined profile: worst 0.27%, excluding rays within 10⁻³ of T or of the envelope; target < 0.5%.
  - Bitwise determinism across two launch schedules (30 and 230 launches).
- **Failed:** my flight-time check, FP32 device against FP64 host on the same face profile. Worst error 4.9 × 10⁻⁴; median 3.4 × 10⁻⁷; 1.8% of rays above 10⁻⁵.
  - This is stricter than the note's ν optical-depth check, which was not run separately.
  - The error is FP32 rounding in the face-crossing times of near-grazing rays. Its effect on p was not measured; the FP64 replay that would bound it was not run.
- Unresolved, with no pass mark: open occupancy against f_pass with kicks off gives z_max 3.05 and χ² 95 on 64 correlated bins (one group). D is about +1.5% near T and T about −0.7%.

**Gate 5, conservation and closed ensembles: PASS.**

- Fates sum to 1 within 1.5 × 10⁻¹³. Energy closure: worst 9.5 × 10⁻⁷ T, mean 4 × 10⁻⁸ T.
- Pump-only survival and residence within 1.3 × 10⁻⁹.
- Maxwellian after one τ₀: ⟨u²⟩ 1.4995 and 1.5012, ⟨u⁴⟩ 3.746 and 3.751.
- One-step moments: worst z 2.4.
- Pitch decay: |z| ≤ 0.44.
- Spatial equilibrium with reflecting ends: χ² 42.1 on 22 dof, p = 0.006, above the predeclared 0.001. Currents |z| < 3.5.

**Gate 6, profile convergence: FAIL (statistically unresolved).** M (iii), 12 groups, paired against production groups 0–11 at the same field. The pass mark is a paired 95% upper bound on |Δp/p| below 2% (0.5% for the horizon).

| Change | Ratio to base | SE | 95% upper bound | Verdict |
|---|---:|---:|---:|---|
| Δz halved | 0.992 | 0.016 | 4.0% | FAIL (unresolved) |
| Δt halved | 0.986 | 0.018 | 4.9% | FAIL (unresolved) |
| Density bins doubled, re-closed | 0.998 (last iterate); 1.009 (iterate means) | 0.012 | 2.5% | FAIL (unresolved) |
| Horizon 5τ → 8τ (same runs) | 1.0019 | 0.0003 | 0.24% | PASS |

- Every point estimate is within 1.5% of the base. The bounds fail because pairing across a changed mesh or tick decorrelates the paths.
- Resolving 2% would take about 4 to 6 times the groups for each refinement, or 10 to 25 GPU minutes each.
- Removal energies are stable within 0.017 T (target 0.03): PASS. Surviving unassigned mass is at most 0.19% of P (target 0.5%): PASS.

Gates 2, 3 and 4 were replaced by the chair's rulings: the bridge for 2 and 3, and no slope sweep for 4.

## What is not in the model (note §6)

1. **Charge.** The prescribed φ is not matched to passing, trapped, sloshing and electron populations. T-300 found the drawn inlet sag misses charge balance by 0.19 n0.
2. **Energy.** Beam turnover, exchange, end currents and radiation in the end cell are not included.
3. **Drift pumping.** The 10 ms hazard on closed time stands in for a removal system with no resonance, selectivity or drive efficiency.
4. **Radial transport.** On-axis only. Edge fields, finite orbit width, outward drift, stability and the 3 m bulge are absent.
5. **Reservoir.** The inlet is a filled Maxwellian at fixed density, with no depletion of the supplied flux and no coupling to the returned particles.

Also absent:
- beam and alpha scatterers (fuel bath only);
- electron drag;
- any change of the potential with the pump.

The B0 transfer assumes a fixed 25 T choke and fixed physical profiles.

## Deviations from the note and the rulings

- **Faces clustered toward T.** The first segment uses ¾ cosine plus ¼ uniform clustering. The FP32 source draw backs k off by one ulp when needed. Without these, grazing rays stalled at T.
- **Closure estimator.** Closed cases report the mean over post-burn-in iterates, because the stop rule is unattainable at 24 groups. The stop rule is reported, met or not.
- **Closure starts.** S and Lg start from the averaged M (iii) field and M (iii) from the averaged M (iv) field, at most 4 iterations each.
- **Gate 6 setup.**
  - It ran at 12 groups, not 24.
  - The doubled-bin case started from the M (iii) field repeated per bin, with 3 iterations.
  - The FP64 replay was not run.
- **Uncertainty.** The replay jackknife was not run; the group jackknife only.
- **Gate 1 coverage.**
  - The flight-time check is my FP32-against-FP64 test, which fails. The note's ν optical-depth comparison was not run separately.
  - The note's "10⁴ rays per face family" is covered only by the 131,072-ray collisionless run as a whole, not counted per family.
- **No lumped mode.** It was not needed, since the bridge passed.
- **Unit cache.** Production units written by the driver of commit 5fbffcc are reused through a compatibility check. The current driver is byte-identical up to the closure loop, apart from that check's own clause.

## Cost

About 35 GPU minutes of the 60-minute cap:

- 1,901 s over 156 production, bridge and gate-6 units;
- 51 s for the last gates run;
- 11 s for the pilot;
- about 110 s for three earlier gate starts that failed or were superseded.

The kernel averaged **7.0 × 10⁷ active ticks per second** (1.33 × 10¹¹ ticks) on the RTX 4060 Ti, in FP32 with FP64 tallies.
