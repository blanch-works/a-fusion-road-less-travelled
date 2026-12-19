# T-325 · Can any positive orbit mixture make the end cell charge-neutral?

**Status: PRELIMINARY.** The method is deterministic on the CPU. The populations are frozen: the T-322 §4.1 κ integrals on each potential, and the T-298 M_iii trapped fuel. Positive columns are exact face-model flight times. The question is necessary-condition only (no source, power or self-consistent potential). Script: `scripts/t325_charge_fit.py`, tests in `tests/test_t325_charge_fit.py`. Data: [`t325_charge_fit.json`](t325_charge_fit.json). Specifications: [T-320 §5](../notes/t320_open_end_ideas.md) (Astra reviewer B) and [T-324 §4.1](../notes/t324_direction_memo.md) (Astra reviewer A). Where they differ, the chair's ruling applies: 4.1 for the orbit family and tolerance, reviewer B for the variations.

## What we learnt, in plain words

- **No non-negative mixture of closed positive D orbits fits the end cell, on either profile, in any variation.** The stop rule asks for 0.005 n₀ throughout and 10% at both stations. The best achievable worst-bin residual stays at 0.057–0.067 n₀ under refinement: 0.0573 drawn / 0.0585 outer 0 kV with the doubled and refined orbit set, and 0.065 / 0.067 with 64 bins. In δ-normalised units the optimum is 13.8–15.3 against a pass mark of 1, and the station errors at it are −11 to −15% (b05) and +21 to +22% (p05). **The stop condition is met.**
- **Part of it is proved, not sampled.** Bins 0–4 (z 0–1.0 m, next to the choke) fail the sign test on both profiles. Electrons there fall short of the fuel by up to 0.0479 n₀ (bin 2) against δ 0.005. A single-bin certificate c = e_j holds for any positive population, so the whole-cell infeasibility is proved for these frozen backgrounds. The deficit is the frozen T-298 trapped fuel. With ftr removed, no bin fails the sign test.
- **The beam side fails on its own, and not where reviewer B expected.** Even with bins 0–4 excluded (or with ftr removed), the best fit leaves 0.046–0.066 n₀.
  - The binding pair is the hole below the peak, bins 22–23 (8.06–8.74 m). It needs 0.19–0.26 n₀ of positive charge.
  - Against it stands the inner flank, bins 8–12 (2.1–4.4 m, B ≈ 2.4–12 T). Electrons there allow only 0.008–0.04 n₀.
  - Every closed orbit that dwells near the peak must turn on the inner flank at a comparable field. Filling the hole therefore overloads the inner turn. This is T-319's inner-turn surplus, now shown for any orbit mixture (W from 60 keV to infinity, every pitch).
  - Bin 19 binds only when the flank is moved toward p.
  - That infeasibility is a **sampled no**. The interval proof of its dual certificate covered 98.6% (drawn) and 98.4% (outer 0 kV) of the (t, λ) family within its 150 s budget each. No counterexample was found, but the proof is incomplete.
- **The variations do not rescue it.**
  - Flank displacement up to ±0.52 m moves the worst residual within 0.058–0.062 n₀. Moving the rise toward p adds bins 20–21 to the sign test.
  - Relaxing the warm-electron pitch clipping makes it worse: 0.081 (b cap removed) and 0.097 (uncut), because more warm electrons raise the need below the peak. Removing the O cap changes nothing on the drawn profile.
  - A 2 kV upstream sag deepens bins 0–2 to −0.068 n₀ (1 kV: −0.050).
  - Doubling the trapped fuel gives 0.286. Without the whole-tube transmitted cold sign, outer 0 kV goes to 0.253 n₀ (drawn unchanged).
  - A filled trapped cold-electron reservoir on T→b (one global amplitude, conditional) is used at 23% and still leaves t 12.4.

## Reproduction

The T-308 n_req is reproduced exactly in all 32 bins: max deviation 0 against `findings/t308_selective.json` (base and outer-0 blocks). The T-304 station targets are also exact: b 0.023789, p 0.323416 n₀. The vectorised flight-time columns reproduce the T-304 template: f_b05 0.0047449257 and f_p05 0.0217114630, within 1e-10 of `H.template`; bins within 3e-9; template densities 0.026365 and 0.33372 n₀. Against the sealed face oracle the columns agree to 1e-7 per orbit (the oracle's own turn-point rounding), and they reproduce a positive synthetic mixture to t < 1e-7.

| Bin | z (m) | n_req z-average (T-308) | Volume average, sealed baths | Volume average, κ baths, drawn | Same, outer 0 kV | Template alone at I_p (volume) |
|---|---|---|---|---|---|---|
| 0 | 0–0.12 | −0.00593 | −0.00592 | −0.00592 | −0.00594 | +0.0059 |
| 1 | | −0.02667 | −0.02661 | −0.02661 | −0.02663 | +0.0266 |
| 2 | 0.27–0.48 | −0.04799 | −0.04786 | −0.04786 | −0.04788 | +0.0479 |
| 3 | | −0.04476 | −0.04464 | −0.04463 | −0.04464 | +0.0446 |
| 4 | | −0.01011 | −0.01013 | −0.01012 | −0.01013 | +0.0101 |
| 9 | 2.49–2.94 | +0.02682 | +0.02618 | +0.02619 | +0.02618 | **+0.2919** |
| 12 | 3.90–4.41 | +0.00780 | +0.00765 | +0.00764 | +0.00764 | +0.0435 |
| 19 | 7.03–7.37 | +0.00049 | +0.00065 | +0.00065 | −0.00054 | +0.0343 |
| 22 | 8.06–8.40 | +0.19284 | +0.19160 | +0.19160 | +0.19106 | −0.0920 |
| 23 | 8.40–8.74 | +0.25760 | +0.25665 | +0.25665 | +0.25606 | −0.0576 |
| b05 / p05 | windows | 0.023789 / 0.323416 (faces, T-304) | 0.023773 / 0.316812 | 0.023797 / 0.316816 | 0.023796 / 0.316216 | |

The two averaging conventions differ by at most 0.0008 n₀ (bin 7). The station face values exceed the p05 window volume average by 2%. All 32 bins of every column are in the JSON (`reproduction`). Reviewer B's hand value checks: bin 19 with the template beam fitted to the peak is +0.034 n₀ (hand 0.04). The same beam leaves +0.29 n₀ at the inner turn (bin 9).

## Method

- **Inputs.** The potential (kV on the 257 T-322 faces), the face table and regions (T-322 `mesh`) and the populations (T-322 `populations`, `contents`) are inputs. The fit can therefore be rerun on T-322's converged fields. Tonight it ran on the frozen drawn and outer-0 kV profiles.
- **Charge targets.** Q_j = ∫(n_e − n_fuel) dV over each region: 32 bins or 64 half bins, plus the b05 and p05 windows as overlapping constraints. Tolerance δ_j = max(0.0005, min(0.005, 0.05 n_e/n₀)), as in T-322. Electrons are never fitted bin by bin.
- **Orbit family (4.1).** t = 30 keV/W in [0, 0.5], λ = k/y from max(0.2, outer closure) to min((1+t)/0.3, 5). Every orbit is closed and contains b.
  - Base grid: 64 × 128 interior points, plus the face-turn lines, the limit lines 1e-9 inside both edges and the 32-node source band (W 445 keV, ε 13–25 keV); 21,837 orbits drawn.
  - Doubled grid: 128 × 256 plus local 5 × 5 refinement around the optimum's support and the 16 lowest reduced costs; about 60,000 orbits.
  - A_jl is the exact face-model time fraction.
- **Linear programmes.** Minimax LPs with x ≥ 0 (scipy HiGHS) in two forms: δ-normalised, and absolute (n₀). Each runs on all regions and on the "beam side", the regions the sign test leaves.
- **Dual certificate (4.1).** c with c·Q + Σ|c_j|V_jδ_j < 0 and c·A ≥ 0. The LP certificates are checked on every sampled column (minimum c·A ≥ −2e-14).
  - For the mixed-sign beam-side certificate, c is shifted by a small positive multiple of the bin vector, so the margin stays 6.2–6.4 and c·A ≥ 0.37 on samples. It is then checked on (t, λ) boxes by interval bounds on the face-model flight times, with 150 s per profile.

## Variations (worst residual n₀ · normalised t · beam side t)

| Case | Drawn (−180 kV at O) | Outer 0 kV |
|---|---|---|
| Base grid, 32 bins | 0.0622 · 14.61 · 14.23 | 0.0601 · 14.25 · 13.99 |
| Doubled and refined | 0.0573 · 13.76 · 13.29 | 0.0585 · 13.95 · 13.61 |
| 64 bins (doubled grid) | 0.0648 · 15.02 · 14.68 | 0.0666 · 15.29 · 14.98 |
| Upstream sag 1 / 2 kV | 0.0622 / 0.0680 · 14.61 | 0.0601 / 0.0680 · 14.25 |
| Warm: O cap removed / b cap removed / uncut | 0.0622 / 0.0805 / 0.0972 | 0.0603 / 0.0744 / 0.0952 |
| Flank −0.6 / −0.3 / +0.3 / +0.6 (shift up to 0.52 m; − toward p) | 0.0608 / 0.0598 / 0.0615 / 0.0597 | 0.0576 / 0.0579 / 0.0599 / 0.0583 |
| Trapped fuel removed / doubled | 0.0478 / 0.2857 | 0.0463 / 0.2857 |
| Transmitted cold sign removed | 0.0622 | 0.2527 |
| Trapped cold reservoir (conditional; amplitude used) | t 12.40 (a 0.23) | t 12.64 (a 0.23) |

## What remains uncertain

- The beam-side no is sampled. 1.4–1.6% of the (t, λ) rectangle was not resolved by interval bounds within the cap.
- Everything rests on the frozen backgrounds: the T-298 trapped fuel, connected cold electrons at 24 keV, the warm population anchored at 0.38282 n₀ and 120 keV, and the hot band at b. A different negative-charge population on the inner flank is the breaking assumption (T-324 rank 1).
- A feasible mixture would only have been a candidate. It would still owe a source, power and a self-consistent potential.

**Decision it changes.** The stop rule's condition is met on both frozen profiles. The chair decides on the prescribed branch.

## For T-322

The binding bins are two groups.
1. **Bins 0–4 (z 0–1.0 m, next to the choke):** negative charge is missing, 0.006–0.048 n₀ (bin 2 −0.0479). No positive population can help. The deficit is the frozen trapped fuel: removing ftr clears it, and a 2 kV upstream sag deepens it to −0.068 n₀.
2. **Beam side:** the hole below the peak, bins 22–23 (8.06–8.74 m), lacks 0.066 n₀ of positive charge (needs 0.19–0.26). At the same time the inner flank, bins 8–12 (2.1–4.4 m), carries 0.04–0.066 n₀ of excess positive charge, that is, missing negative charge. Any orbit that fills the hole turns there.

Potential changes:
- Moving the b→p rise toward b (+0.3 to +0.6) helped marginally (0.0622 → 0.0597).
- Moving it toward p shifts the conflict onto bins 19–21: bin 19 +0.024, and bins 20–21 fail the sign test.
- The outer mirror at 0 kV is neutral (0.0601) unless the transmitted cold sign is removed (0.253).
- More warm electrons (relaxed clipping) hurt.

A root needs about 0.04–0.07 n₀ more negative charge on the inner flank at B ≈ 2.4–12 T, or a potential that moves the inner turn of peak-reaching orbits off the electron-poor flank. Shuffling the positive population alone cannot do it.

## On T-322's moved fields (t324 §4.1, last item)

- **What was run.** `t325_charge_fit.py t322` repeats the fit on the final walked potential of each T-322 chain: its last walk, knots through `t322_charge.phi_of`, which matches the stored Φ to 0 kV.
  - Thermal populations are recomputed on each potential with `t322_charge.populations`.
  - Sign test first, then the minimax fit and the beam-side dual-certificate search, at 75 s per chain (five minutes for the four).
  - Each chain's validated candidate (T-322's smallest-Q walk, v0–v3) was also fitted, at the base grid.
- **Answer.** No field admits a feasible mixture. The choke-side deficit is proved on every field. Moving the potential deepens it: bin 2 goes from −0.048 n₀ on the frozen profile to −0.085 to −0.099 n₀ on the three chains that moved.
- **Beam side.** On every field the binding pair is bin 22 (8.06–8.40 m, positive charge missing 0.067–0.071 n₀) against bin 12 (3.90–4.41 m, inner flank, excess 0.038–0.040 n₀). The normalised optimum is 13.4–14.3 against 1. It is sampled only: the interval proof covers 98.0–98.4% of the (t, λ) family in 75 s, with no counterexample.

**Final walked fields** (32 bins, doubled and refined grid):

| Chain | Unit | Max knot (kV) | Sign test (proved) | Worst-bin residual (n₀) | Binding | 64 bins (n₀) | Beam-side t | Proof area |
|---|---|---|---|---|---|---|---|---|
| self on, original start | c0_w6 | 5.6 | bins 0–5, bin 2 −0.099 | 0.099 | bin 2 | 0.127 | 13.4 | 98.3% |
| self on, flatter start | c1_w6 | 14.0 | bins 0–4, bin 2 −0.085 | 0.085 | bin 2 | 0.102 | 14.0 | 98.1% |
| self off, original start | c2_w6 | 0.3 | bins 2–4, bin 3 −0.048 | 0.059 | bins 11–12 / 22–23 | 0.067 | 13.8 | 98.4% |
| self off, flatter start | c3_w6 | 18.5 | bins 0–4, bin 2 −0.088 | 0.088 | bin 2 | 0.117 | 14.3 | 98.0% |

- **Candidates (v0–v3, base grid).** Worst-bin residual 0.069 / 0.069 / 0.060 / 0.060 n₀, beam-side t 13.7–14.4. Candidate v2 is the unmoved start.
- **Frozen outer-0 kV profile, for comparison:** 0.0585 refined.

All residuals are 12 to 25 times the 0.005 mark. The T-325 verdict stands on the moved fields, and the stop condition of T-320 §5 is met on each.
