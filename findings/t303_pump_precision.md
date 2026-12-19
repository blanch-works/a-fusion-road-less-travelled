# T-303 · Do the unresolved T-298 gates hold at 2%?

**PRELIMINARY**, as T-298. The Astra desk's review ([`notes/t298_review.md`](../notes/t298_review.md)) found no factor error in the kernel. Data: [`t303_pump_precision.json`](t303_pump_precision.json). Code: `scripts/t303_precision.py` (part 1), `scripts/t303_broadband.py` (part 2), `scripts/t303_score.py`. No new physics code: the sealed T-298 driver, kernel and geometry run unchanged. M (iii) is held at T-298's converged trapped density (the input field of its last closure iteration).

## What it says

The T-298 M rate holds at the ±1% level:
- With four times the groups (96), p at the frozen field is **0.1199 ± 0.0014 s⁻¹**, 0.9% below the 24-group 0.1212 of the same field and within 1% of the quoted 0.1209.
- Resampling the broad source band (η < 0.90), which carried T-298's heaviest history, with eight times the parents gives **0.1212 ± 0.0011 s⁻¹**.
- Within its own sampling, that band supplies 3.0% of p, against 1.9% estimated from the original sampling.

The deuterium sample size passes T-282's 3,000 standard at 96 groups (3,020).

Halving the mesh resolves within 2%: ratio 0.999, 95% bound 1.8%. Halving the time step does not quite resolve: 0.999 ± 0.010 (bound 2.03%) on the 48 paired groups, and 0.991 ± 0.010 (bound 2.8%) once the broad band's own paired shift is included. Both point estimates are within 1% of 1. Neither shows a step-size bias at the 1% level, but the gate as set (2%) is still open for Δt.

## Precision of M (iii) at the frozen field

| Groups | p (s⁻¹) | SE | D effective size | D top ten | T effective size | T top ten |
|---:|---:|---:|---:|---:|---:|---:|
| 24 (T-298) | 0.1212 | 0.0033 | 435 | **6.5%** (exact; one parent 4.4%) | 2,446 | 2.1% (exact) |
| 48 | 0.1185 | 0.0020 | 1,415 | 3.4–9.4% | 5,226 | 1.1–6.8% |
| 96 | 0.1199 | 0.0014 | 3,020 | 2.9–6.3% | 9,171 | 0.9–4.2% |

- The 24-group top-ten shares are exact. The 24 T-298 groups were rerun at the final field; the rerun matched the cached units bit for bit, and each group's ten largest parent weights were kept and merged.
- At 48 and 96 groups only per-group summaries exist, so the shares are bracketed:
  - lower bound: the ten largest group maxima;
  - upper bound: the ten largest per-group tens.
- T-298 reported the largest single group's ten over the pooled sum (5.5% for D, 1.7% for T), which understates the pooled share. The review's correction is confirmed: D 6.5%, T 2.1%.
- Removal energies stay at 1.04–1.07 (D) and 1.09 (T) T.

## Gate 6 at 48 paired groups

| Change | Ratio | SE | 95% bound | 2% gate |
|---|---:|---:|---:|---|
| Δz halved | 0.9994 | 0.0091 | 1.84% | PASS |
| Δt halved | 0.9993 | 0.0100 | 2.03% | FAIL (unresolved by 0.03 points) |
| Δt halved, with the resampled broad band (part 2) | 0.9911 | 0.0099 | 2.84% | FAIL (unresolved) |

- Groups 0–11 are T-298's gate-6 units; groups 12–47 are new.
- The base is the same frozen field at 16 ticks.

## Part 2: the broad band η < 0.90 (Astra review §5.1)

**Design.**
- 24 replicate groups × 32,768 parents per species, about 786,000 per species (8 times T-298's broad count).
- Fresh parents on the new stream namespace 3,030,000.
- Split into 4 w bands (0, 1, 113/30, 6, ∞) and 4 η bands (0, .5, .8, .88, .9), with exact masses. Low w and η near 0.90 are oversampled.
- 16 and 32 ticks on the same parents and kick counters.

**Results.**
- **Broad-band contribution to p: 0.00367 ± 0.00066 s⁻¹** (D 7.6 × 10⁻⁶ and T 4.7 × 10⁻⁶ per entry). The same band from T-298's sampling on 96 groups gives 0.00233 ± 0.00100.
- The stop rule is met: broad-band SE / p is 0.54%, under 1%.
- Every pumped broad-band history has w < 1 (below 30 keV); the w ≥ 1 cells pump nothing.
- The band is extremely heavy-tailed even at 786,000 parents: its effective sample size is 16 (D) and 15 (T), and the ten largest parents carry 61% and 73% of it. Its SE is therefore itself rough.
- Combined p at 16 ticks: the broad band plus the other three strata from 96 groups (0.11754 ± 0.00088) gives **0.1212 ± 0.0011 s⁻¹**.
- Paired Δt/2 shift:
  - broad band −0.00089 ± 0.00060 s⁻¹ (24 groups);
  - other strata −0.00017 ± 0.00103 (48 groups);
  - p32/p16 = 0.991 ± 0.010.
- The broad band's shift is not significant (1.5 SE). It no longer drives the Δt result as the single T-298 parent did.
- No reclosure is needed: p moved by less than 2%.

## Diagnostics the review asked for

**Gate-1 ray with no recorded fate.** Replayed: one D ray of 131,072, local parent 64,253 of group 950.
- It was launched with η = 1 − 6 × 10⁻⁸. After the FP32 source guard, y − 5k = 1.2 × 10⁻⁷, a knife edge at the choke.
- With collisions off it turned back just short of the choke face 3,639 times, shuttled between there and the plug hill, and ended at the 5τ horizon as residual (T_RES = 1).
- The FP64 host replay of the same face profile returns it.
- In production, kicks move such rays off the edge within a tick, and its stratum weight is 4.9 × 10⁻⁸ per parent. The exact FP32 step that turns it is not isolated.

**Holds and finite checks.** Not repaired here, because part 2 deliberately reuses the sealed kernel so that its broad band combines with the kept strata. These are recorded as known issues in T-302.

## Forecasts (Fable, before launch)

| Forecast | Measured | Score |
|---|---|---|
| M (iii) at 96 groups stays within 3% of 0.1209 s⁻¹ | 0.1199 | **HIT** |
| The Δz and Δt ratios resolve to within 2% of 1 | Δz bound 1.84%; Δt bound 2.03% (2.84% with the broad band) | **HIT** (Δz), **MISS** (Δt) |
| D's effective sample size passes 1,500 at 96 groups but not 3,000 | 3,020 | **MISS** (passes 3,000) |

## Cost

10.1 GPU minutes in total, within the 25 + 8 minute caps:
- part 1: 505 s over 36 units, 7.9 × 10⁷ active ticks per second;
- part 2 broad band: 29 s;
- top-ten rerun and ray replay: 69 s.

Nothing was cut.
