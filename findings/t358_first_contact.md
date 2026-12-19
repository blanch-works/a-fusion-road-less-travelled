# T-358 stage 0 · First contact of the steady alpha-wave spectrum (B3 multibounce, R180)

**Verdict: HOLD.** The line passes only if the waves are perfectly retained. Taking every growing steady line of a bath as if no wave energy leaked, even the generous first-contact bound gives R180 0.85 (0.95 with doubled width). For the sampled spectrum, with only the lines whose growth pays their own leakage, the bound is 0.694 against 0.70 for R180 and 0.689 against 0.75 for the sieve band. That is just under, so the screen closes. Spec §2.2 0d for this case: quote the required reflectivity and hold. No GPU pilot is earned.

**Sources.** [notes/t358_b3_multibounce_spec.md](../notes/t358_b3_multibounce_spec.md) §2.2 orders 0a–0d (Astra reviewer A, commit d7ca543), with the parts it cites:
- §1 and §2.1;
- §3.1 eigenmode checks, §3.3 trapping cap and §3.4 return formula;
- §4.4 collision operator, §4.5–4.6 transit integral and kicks.

Nothing from §4 onward was built: no walker, no pusher, no GPU.

**Files.**
- Driver: [scripts/t358_first_contact.py](../scripts/t358_first_contact.py), with modes `run` and `d0`. The exit mask is a parameter (choke ratio, plug ratio, plug potential, exit energy). Only the T-291 / T-297 two-face mask at 3 T was run.
- Tests: [tests/test_t358_first_contact.py](../tests/test_t358_first_contact.py), 3 of 3 pass.
- Data: [t358_first_contact.json](t358_first_contact.json) holds every line, the grids' scores, raw contact-cell counts, the 0d results and the required returns.

**Compute.** 124 s for the run; 0d 21 s, then 30 s again with the funded-line 320² check folded in; an 8 s scratch check gave identical numbers. That is 183 CPU s against the 270 s cap. Tests took 1.6 s. CPU only.

## Controls (spec §2.2, all pass)

| Control | Target | Result |
|---|---|---|
| Contact disabled, all axial losses, T-297 densities and mask, 30 keV | 0.275 ± 0.025 | 0.2704 (160²), 0.2735 (320²); 24 keV: 0.2507 / 0.2537 |
| Pure perpendicular removal, two-face mask, exit at 0.4 MeV | 0.6753 ± 0.001 | 0.67531 (K∥ ≥ 371.08 keV); zero plug 0.6838 |
| Refinement 160² → 320² | ≤ 0.015 | ≤ 0.0019 on every screen score; ≤ 0.0022 on 0d |
| Eigenvector recovery (§3.1) | σ ratio < 1e-9, closure < 1e-4, shares within 0.01 | 44 of 44 rows: σ ≤ 3.0×10⁻¹⁸, closure ≤ 3.0×10⁻¹¹, every share within 0.01, all kinetic, alpha-emitting, positive energy |
| C* refinement 256² → 512² | < 2% | ≤ 0.33% |

## 0a · Rows read from the T-356 archive

The growing counts are 3 / 1 / 5 / 2 at n = 1–4 in every bath (T_e 30 and 24 keV, fractions 0.01 and 0.005), matching the spec's expectation, so there was no data stop. That is 44 rows, all valid. The 30 keV, 0.01 bath:

| n | w = ω/Ω_α | g = γ/Ω_α | k⊥ρ_D | k∥ (/m) | v_r (Mm/s) | K_r (MeV) | ε | 2γ (/s) | ν_out (/s) | funded | absorption (/s), e share |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.02087 | 2.1e-6 | 10 | 0.271 | +11.13 | 2.569 | −0.021 | 605 | 17,726 | no | 0, — |
| 1 | 1.03543 | 5.4e-6 | 6.81 | 0.542 | +9.45 | 1.852 | −0.035 | 1,572 | 28,018 | no | 6e-5, 1.00 |
| 1 | 1.02182 | 1.39e-5 | 10 | 0.542 | +5.82 | 0.703 | −0.022 | 4,008 | 34,146 | no | 0.17, 0.008 |
| 2 | 2.09131 | 9.1e-7 | 10 | 1.085 | +12.18 | 3.075 | −0.046 | 263 | 43,006 | no | 4e-5, 1.00 |
| 3 | 3.06200 | 6.6e-6 | 10 | 0.814 | +11.02 | 2.520 | −0.021 | 1,908 | 22,167 | no | 0, 1.00 |
| 3 | 2.86389 | 1.76e-4 | 1.47 | 1.627 | −12.10 | 3.037 | +0.045 | 50,988 | 107,648 | no (return 0.56) | 1.5, 1.00 |
| 3 | 3.10292 | 1.51e-5 | 6.81 | 1.627 | +9.15 | 1.736 | −0.034 | 4,380 | 34,631 | no | 2e-4, 1.00 |
| 3 | 3.06459 | 3.85e-5 | 10 | 1.627 | +5.74 | 0.684 | −0.022 | 11,152 | 36,449 | no | 0.66, 0.007 |
| **3** | **2.81221** | **2.73e-4** | **2.15** | **3.254** | **−8.35** | **1.445** | **+0.063** | **78,898** | **52,577** | **yes** | **40,284, 1.00** |
| **4** | **3.82285** | **5.04e-4** | **2.15** | **2.170** | **−11.81** | **2.894** | **+0.044** | **145,806** | **167,112** | **no (return 0.14)** | **2.0, 1.00** |
| 4 | 4.18054 | 2.4e-6 | 10 | 2.170 | +12.04 | 3.005 | −0.045 | 682 | 52,159 | no | 8e-5, 1.00 |

Definitions:
- v_r = (w − n)Ω_α/k∥, K_r = m_α v_r²/2, ε = 1 − w/n.
- ν_out = |v⊥g|/a + |v∥g|/(3L/8), with a = 1.644 m, L = 60 m, and complex-root group speeds.
- "Return" is §3.4's required radial power return.
- C* is 1.035 and 1.269 Mm/s for the two headline lines. The κ = 1 trapping cap is then 1.20 and 10.2 kV/m.

**Astra's §2.1 hand numbers (UNCHECKED) against the archive read: all confirmed.**
- Resonant parallel energies: 1.445 and 2.894 MeV against 1.44 and 2.89. Line 3 is 3.037 against 3.04; the blue lines are 0.684 and 0.703 against 0.68 and 0.70.
- v_r: −8.35, −11.81, −12.10, +5.74 and +5.82 Mm/s, all matching.
- ε: +0.0626, +0.0443, +0.0454, −0.0215 and −0.0218, all matching.
- Leakage: 52.6 and 167.1 thousand per second against 52.6 and 167; growth 2γ 78.9 and 145.8 thousand per second against 79 and 146.
- Absorption: 40,284 and 2.0 per second against 40,000 and 2.
- Electron shares: both headline lines ≥ 0.99998.

The fifth n = 3 row, which Astra could not check, is w = 3.10292, g = 1.51e-5, k⊥ρ_D 6.81, K_r 1.74 MeV, electron-absorbed. At every temperature and fraction only the n = 3, w ≈ 2.812 line pays its leakage, and only at fraction 0.01. At 0.005 no line does.

## 0b–0c · Union screen (all valid lines of a temperature, both fractions, leaky lines included)

How it was set up:
- Contact is |ω − ℓΩ − k∥v∥| ≤ 6.4γ + 4π|v∥|/L + 4|k∥|σ_v + ℓΩE/(m_αc²), for ℓ = 0–6 and both signs of v∥.
- The backward hitting problem uses the adjoint of T-297 (`triples_te` coefficients, copied; τ★ units). h = 1 at contact or 1.3 u_birth, 0 at 45 keV, and the actual 0/1 on the two-face escape set; contact wins ties.
- Sparse direct solves, one factorisation per variant serving both scores.
- The score is the mean of h over ξ at u_birth.

| Temperature | Grid | Base R180 / sieve | Doubled width | Sidelobe stress | Contact cells (base / doubled / stress) |
|---|---|---|---|---|---|
| 30 keV | 160² | 0.8530 / 0.8530 | 0.9541 / 0.9541 | 0.9345 / 0.9345 | 11,879 / 14,422 / 13,341 of 25,760 |
| 30 keV | 320² | 0.8517 / 0.8517 | 0.9535 / 0.9535 | 0.9357 / 0.9357 | 47,219 / 57,384 / 53,165 of 102,720 |
| 24 keV | 160² | 0.8275 / 0.8275 | 0.9370 / 0.9370 | 0.9157 / 0.9157 | 11,898 / 14,438 / 13,359 |
| 24 keV | 320² | 0.8256 / 0.8256 | 0.9365 / 0.9365 | 0.9173 / 0.9173 | 47,277 / 57,450 / 53,254 |

The union does not close. The bound (largest + drift + 0.02) is 0.975 at 30 keV and 0.958 at 24 keV.

R180 and sieve are identical here because every prompt-loss cell and every collisional exit the births reach lies behind a contact cell. Contact covers 46% of the (u, ξ) grid. Most of it comes from the leaky k⊥ρ_D = 10 lines at k∥ = 0.27–1.1 m⁻¹. With k∥L of only 16–65 rad, the transit width 4π|v∥|/(Lk∥) is 0.19–0.77 v∥.

## 0d · Per bath, 160², with the 320² check on the funded line

| Bath | Funded lines only (2γ > ν_out): base / doubled / stress, R180 (sieve) | Perfect retention (all lines of the bath): base / doubled / stress, R180 |
|---|---|---|
| 30 keV, 0.01 | 0.506 / 0.554 / 0.672 (0.384 / 0.450 / 0.666); 320²: 0.504 / 0.553 / 0.673, drift ≤ 0.0016 | 0.852 / 0.954 / 0.933 |
| 24 keV, 0.01 | 0.487 / 0.536 / 0.660 (0.374 / 0.438 / 0.655); 320²: 0.485 / 0.534 / 0.661, drift ≤ 0.0022 | 0.827 / 0.936 / 0.914 |
| 30 keV, 0.005 | no funded line | 0.851 / 0.952 / 0.864 |
| 24 keV, 0.005 | no funded line | 0.825 / 0.935 / 0.839 |

Funded-only bounds:

| Host | R180 (+ drift + 0.02) | Sieve |
|---|---|---|
| 30 keV | 0.6727 + 0.0016 + 0.02 = **0.694** < 0.70 | 0.6669 + 0.0016 + 0.02 = 0.689 < 0.75 |
| 24 keV | 0.683 | 0.678 |

The sidelobe stress alone takes the funded line from 0.506 to 0.672. Its √N-random-phase kicks at the κ = 3.2 trapping amplitude exceed 1 keV on 29% of the grid. Without the stress the funded bound is 0.58.

**Required reflectivity** (§3.4 radial power return; a value above 1 means axial return is needed too). Of the 10–11 leaky lines per bath, 8 need more than 1, with a median of 2.4–2.9 and a maximum of 10.8. The lowest are the fastest line (n = 4, w 3.823) at 0.14 and the n = 3, w 2.864 line at 0.56 (30 keV, 0.01). The k⊥ρ_D = 10 lines that make most of the union's contact have 2γ of only 260–11,000 per second against leakage of 17,700–52,200. They exist only if the plasma returns their wave energy radially and axially.

## Forecast (chair, D45)

| Forecast | Prob. | Result | Score |
|---|---|---|---|
| The stage-0 upper score clears 0.70 for R180 and earns a GPU pilot | 15% | The union clears (0.85) only through leaky lines. The funded spectrum closes (0.694 < 0.70), so the rule is hold: no pilot | HIT |
| The archive read confirms both headline resonant energies above 1 MeV | 90% | 1.445 and 2.894 MeV | HIT |
| The run stops on a data problem | 10% | No stop: counts 3/1/5/2 everywhere, 44 of 44 vectors recovered | HIT |

No calibration line.

## Readings that are mine

1. A cell counts as in contact if the resonance band meets the cell's v∥ interval rather than its centre. This is conservative for an upper bound.
2. "Twice the contact width" doubles the whole right-hand side.
3. **Sidelobe stress:**
   - The kick uses the total line amplitude at the κ = 3.2 trapping cap, with no power cut, and the decreasing Hann envelope min(1, π²/[y(y² − π²)]).
   - The number of passes is max(1, 2.30|v∥|/600 m).
   - Loss and contact boundaries are inflated by 2 keV in K⊥ and K∥.
   - The birth half-packet impulse is bounded by 4/|Δ| (the incomplete integral) and applied to the L/300 = 0.2 of births inside the packet, as the best h within the impulse box.
4. The union screen uses the fraction-0.005 bath densities (0.495 n₀ each); 0d uses each bath's own. The contact-off control uses T-297's 0.5 n₀.
5. The 0d reflectivity rule was read as: the perfect-retention boundary passes while the funded spectrum does not, so hold.
6. Both exit definitions were scored on the two-face mask: R180 is W ≥ 400 keV; the sieve is 150–600 keV.

## Limits

First contact gives every contacted alpha a perfect exit, so these are upper scores. The model is a centre-only collision operator with no wall, no packet geometry and no residence-time weighting. The contact width is set by the spec's formula, which at small k∥L is very broad, and only the T-356 steady roots are included.
