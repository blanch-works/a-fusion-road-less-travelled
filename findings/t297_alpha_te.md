# T-297 · Alpha deposition with colder electrons (preliminary)

**In plain words.** Every alpha result so far assumed the electrons and the ions share one temperature, 30 keV. The T-294 audit showed that the budget then needs heat taken from the ions and given to the electrons. The steady state would therefore have colder electrons. We reran the T-291 alpha calculation with the electrons at 25, 20 and 15 keV and the ions held at 30 keV.

Colder electrons drag the alpha harder: their drag grows as T_e^−3/2. So the alpha slows down sooner, spends less time where it can leak out of the ends, and hands more of its energy to the electrons. At the 3 T central-field mask:

| T_e | Retained energy | Electrons' share of birth energy | Ions' share | Stop time | Fast-alpha pressure ratio |
|---|---:|---:|---:|---:|---:|
| 30 keV | 84.9% | 53.3% | 30.7% | 1.92 s | 0.29 |
| 15 keV | 87.9% | 68.5% | 18.4% | 1.03 s | 0.18 |

The 5 T and 4 T masks move by nearly the same amounts. The retained energy rises by only about one point per 5 keV of electron cooling. The big change is the split: the electrons gain 15 points of birth energy and the ions lose 12. That works in the same direction as the T-294 imbalance and with Coulomb exchange.

Script [`scripts/t297_alpha_te.py`](../scripts/t297_alpha_te.py), scorer [`scripts/t297_score.py`](../scripts/t297_score.py), tests [`tests/test_t297_alpha_te.py`](../tests/test_t297_alpha_te.py). Data [`t297_alpha_te.json`](t297_alpha_te.json): its `table` holds one record per (field, T_e) for the budget code (T-296). The archive was read back.

## Method

The T-276 alpha kernel and the T-291 mask driver are imported unedited. The kernel was copied with one physics change: each bath species has its own temperature.

**Collision coefficients.**
- Electrons are at T_e and D, T at T_i = 30 keV.
- For bath j, set θ_j = T_j/T_i and q̃_j² = (m_j/m_α)/θ_j, so q̃_j u is the alpha speed over the bath's own thermal speed. Then:
  - c_j = w_j P(3/2, q̃²u²)/(q̃²u³)
  - b_j = w_j erf(q̃u)/u − c_j/2
  - a_j = (1 + m_j/m_α) c_j/θ_j
- These are the Rosenbluth forms of a Maxwellian at T_j. The friction keeps its 1 + m_α/m_j factor.
- At θ = 1 they are T-276's coefficients bit for bit.

**Unchanged from T-276.**
- Units are U = v/√(2T_i/m_α), with energy in units of T_i.
- The clock τ★ is T-276's at T_i (0.02873 s). T_e enters only the electron bath's table.
- Births are mono 3520 keV and isotropic (the reacting pair is ionic). The thermal handoff is at 45 keV.
- log Λ = 20 throughout. It is a constant in the kernel, not a function of temperature, so it was not varied.
- The three T-291 masks at χ = 12 are kept: (R_T, R_p) = (5, 0.83), (6.25, 1.0375), (8.33, 1.383), for 5, 4 and 3 T central field at a 25 T choke and 4.15 T peak.
- So are the ladder (256, 512, 1024 steps per τ★), the 32 groups of 8,192 births, and T-276's decision rule. Every pick was "finest".
- The births and the Philox kicks are shared by all four temperatures, so the differences between temperatures are paired.

**Heat split.** The heat to each bath is the pre-step rate integral T_i Σ h(2a_j y − c_j − 2b_j), summed in FP64.
- T-276's endpoint estimator is exact only for a common temperature and was not used.
- The FP64 sums read a second copy of the tables, so T-276's FP32 accumulators and trajectories are untouched.
- The kernel also sums the scheme's own energy bias A²h²y per step. The per-path ledger E0 − E_stop − ΣQ + bias therefore has zero mean, and its group sums are the energy check.

**Streams.**
- The gate units rerun T-291's production streams (2,910,000 + batch).
- Production and controls use 2,970,000 + 1000·family + index (production batches 0–3).
- These are disjoint from T-276 (2,760,000–2,763,999), T-279 (2,790,000–2,803,001), T-286 (2,860,000–2,874,001), T-287 (2,870,000–2,886,999), T-291 (2,910,000–2,910,003) and T-293 (2,930,000–2,939,999, checked after the run). T-271 to T-278 use small integers, and T-282, T-283, T-292, T-295 and T-296 use no Philox streams.

## Gates (all passed)

| Gate | Result |
|---|---|
| Coefficients against an independent route (NRL rates, ψ by quadrature), 4 temperatures | worst relative 2.6×10⁻¹⁵ |
| θ = 1 table against T-276 | bitwise equal |
| A Maxwellian at a bath's own temperature exchanges no heat with it | ≤ 4×10⁻¹⁶ relative |
| GPU interpolation | ≤ 2.0×10⁻⁷ |
| Exact passage integral at θ = 1 against T-276's exact time and heats | 79.98698 τ★, equal to 10⁻¹⁵; heats to 10⁻⁶ keV; heats sum to 3475 keV at every T_e |
| T_e = 30 on T-291's streams | bit for bit: 114 fields per unit × 12 units (sums, histograms, extrema of all three masks) |
| The same units: FP64 rate estimator against T-291's endpoint estimator (electron share at 1024) | difference −0.006 to −0.012 ± 0.019 points |
| Kick moments (4 states, 25/20/15 keV) | pass |
| Prompt loss against the analytic cone | pass (0.106, 0.083, 0.062) |

**Closed ensemble** (escape and handoff off; start Maxwellian at T_i, relax 16 τ★, measure 16 τ★ at 512 steps per τ★, 131,072 alphas):

| T_e | Mean alpha energy, sampled | Exact stationary | Heat to electrons, keV/τ★ (exact) | Heat to D + T, keV/τ★ |
|---|---:|---:|---:|---:|
| 30 | 45.02 | 45.00 | 0.0004 (0) | +0.004 |
| 25 | 44.64 | 44.65 | 0.165 (0.166) | −0.151 |
| 20 | 44.10 | 44.06 | 0.456 (0.455) | −0.427 |
| 15 | 43.04 | 42.96 | 1.023 (1.019) | −0.994 |

The steady thermal alpha sits between 1.5 T_e and 1.5 T_i, close to the ion end. When T_e < T_i it carries heat from the ions to the electrons, 36 keV/s per thermal alpha at 15 keV.

**No-escape slowing from 3520 keV to 45 keV** (65,536 alphas at 512 and 1024 steps per τ★):

| T_e | Exact time | Sampled (1024) | Stix | Heat e / D / T (exact, keV) | Ledger, keV per birth |
|---|---:|---:|---:|---:|---:|
| 30 | 79.99 τ★ = 2.298 s | +0.10% | 2.216 s (−3.6%) | 2143 / 790 / 541 | −2.5 ± 1.8 |
| 25 | 68.08 τ★ = 1.956 s | +0.06% | 1.883 s | 2308 / 691 / 475 | −1.0 ± 1.7 |
| 20 | 55.26 τ★ = 1.588 s | +0.09% | 1.525 s | 2493 / 581 / 401 | −1.4 ± 1.6 |
| 15 | 41.56 τ★ = 1.194 s | +0.05% | 1.143 s | 2701 / 457 / 317 | +0.3 ± 1.4 |

The sampled heats are within 0.07 points of the exact values. Stix is 4–5% short on time and within 0.4 points on every heat fraction.

## Results

Values come from the decision rule: the 1024 level, with allowances 0.0017–0.0023 on f_g and 0.003–0.004 on P_H. Heat is given as fractions of the 3520 keV birth energy. The stop time, the pressure ratio, the late-exit numbers and the edge screen are taken at 1024.

| Field | T_e | f_g | P_H | Heat e | Heat D | Heat T | e share of heat | Stop time (s) | p_fast/p_th | Late exits | Mean late exit (keV) | Edge points lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 T | 30 | 0.7853 | 0.6404 | 0.4972 | 0.1665 | 0.1136 | 0.640 | 1.771 | 0.274 | 0.254 | 1512 | 4.43 |
| | 25 | 0.7957 | 0.6591 | 0.5393 | 0.1472 | 0.1008 | 0.685 | 1.520 | 0.246 | 0.235 | 1477 | 4.48 |
| | 20 | 0.8077 | 0.6825 | 0.5873 | 0.1255 | 0.0863 | 0.735 | 1.248 | 0.210 | 0.212 | 1440 | 4.54 |
| | 15 | 0.8222 | 0.7133 | 0.6430 | 0.1005 | 0.0697 | 0.791 | 0.952 | 0.166 | 0.181 | 1404 | 4.60 |
| 4 T | 30 | 0.8165 | 0.6814 | 0.5149 | 0.1742 | 0.1190 | 0.637 | 1.845 | 0.284 | 0.235 | 1493 | 5.67 |
| | 25 | 0.8261 | 0.6985 | 0.5580 | 0.1539 | 0.1054 | 0.683 | 1.583 | 0.254 | 0.218 | 1455 | 5.72 |
| | 20 | 0.8372 | 0.7207 | 0.6072 | 0.1310 | 0.0902 | 0.733 | 1.298 | 0.217 | 0.195 | 1420 | 5.79 |
| | 15 | 0.8504 | 0.7493 | 0.6638 | 0.1047 | 0.0726 | 0.789 | 0.988 | 0.171 | 0.167 | 1385 | 5.86 |
| 3 T | 30 | 0.8487 | 0.7254 | 0.5328 | 0.1823 | 0.1246 | 0.635 | 1.922 | 0.293 | 0.212 | 1474 | 7.71 |
| | 25 | 0.8574 | 0.7411 | 0.5770 | 0.1609 | 0.1102 | 0.680 | 1.647 | 0.263 | 0.196 | 1437 | 7.77 |
| | 20 | 0.8674 | 0.7616 | 0.6271 | 0.1367 | 0.0941 | 0.731 | 1.349 | 0.225 | 0.176 | 1404 | 7.84 |
| | 15 | 0.8792 | 0.7869 | 0.6848 | 0.1089 | 0.0755 | 0.788 | 1.025 | 0.177 | 0.151 | 1364 | 7.92 |

**Notes on the table.**
- The pressure ratio uses the thermal pressure n(T_e + T_i), so cooling the electrons also lowers the denominator.
- **Edge points lost** is the hard-edge birth-orbit screen at the matching field (5, 4, 3 T). It changes little with T_e because it acts on the birth orbit.
- **The T_e = 30 production** runs on new streams, so it is an independent replicate of T-291. It agrees within 2 SE on f_g, f_heat and P_H at all three masks; the differences are −0.10 to −0.12 points in f_g.
- **The energy ledger closes** in all 36 (T_e, mask, rate) sets:
  - pooled |z| ≤ 0.41 and the largest of 1152 group z-scores 2.89;
  - closure ≤ 1.0×10⁻⁴ of birth energy, against a scheme bias of 0.2–1.0×10⁻⁴.
- **The FP32 accumulators of T-276** agree with the FP64 sums to 3×10⁻⁹ points. The summation was never a material error.

## Forecasts (Fable, row T-297, rules fixed before launch)

| Item at the 3 T mask | Forecast | Measured | Score |
|---|---|---|---|
| f_g at 25 / 20 / 15 keV | 87.0 ± 1.0 / 89.0 ± 1.2 / 91.0 ± 1.5% | 85.7 / 86.7 / 87.9% | MISS, MISS, MISS |
| Electron share at 25 / 20 / 15 | 58 / 64 / 70 ± 3% | 57.7 / 62.7 / 68.5% | HIT, HIT, HIT |
| Stop time at 25 / 20 / 15 | 1.4–1.6 / 1.0–1.3 / 0.7–1.0 s | 1.65 / 1.35 / 1.03 s | MISS, MISS, MISS |
| Pressure ratio in proportion to the stop time (0.9–1.1) | | 1.05 / 1.09 / 1.13 | MISS (15 keV) |
| 5 T and 4 T masks shift as the 3 T mask, within a point (f_g and electron share) | | largest difference 0.64 points (f_g, 5 T, 15 keV) | HIT |

**Why the misses.** The retained fraction rises about half as fast as forecast, because faster slowing shortens only the late-loss window. Prompt loss is fixed by the births, and the 1.4–1.5 MeV late exits barely change. The stop time follows the no-escape slowing time: both fall to 0.52–0.53 of their 30 keV values at 15 keV, roughly as T_e^0.9 rather than the T_e^1.5 of the electron drag alone, since the ion drag is unchanged. The pressure ratio falls more slowly than the stop time at 15 keV, because its thermal denominator falls from 60 to 45 keV.

## Deviations from the brief

1. **Kernel copy.** The kernel is a copy of `t276_alpha.alpha_step`, adding FP64 sums read from a second set of tables. This keeps T-276's arithmetic unchanged; a test and the gate prove it bit for bit at θ = 1.
   - The FP64 sums take FP32 per-step increments.
   - The ledger also carries the scheme's A²h²y energy bias, summed on the device.
2. **Exact references.** The slowing and closed-ensemble references are exact one-dimensional integrals of the speed process at each T_e: the first-passage time and heats, and the stationary density. At θ = 1 they reproduce T-276's closed forms. Stix is reported alongside them, as in T-276.
3. **Closed ensemble.** It ran at one rate, 512 steps per τ★, from a T_i Maxwellian, for 16 τ★ of relaxation and a 16 τ★ window.
4. **Kick gate.** It ran at 25, 20 and 15 keV only; the 30 keV table is T-276's.

## Not checked

- **Temperature-dependent Coulomb logarithms.** The kernel's logarithm is a fixed 20 for every species. At T_e = 15 keV the electron logarithm would be about 0.35 lower, a roughly 2% weaker electron drag, which was not applied.
- **Bath model.** The bath is fixed and homogeneous, with no field dependence in the operator; the masks and the edge screen are as T-291.
- **Births.** Mono 3520 keV births only; T-276's thermal-birth source was not rerun at the lower T_e.
- **Relativity.** There are no relativistic terms.
- **Self-consistency.** The temperatures themselves are T-296's to solve.
