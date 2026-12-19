# T-333 · Six-substate fuel balance: how much repolarising does a steady polarised burn need?

**PRELIMINARY.** This is a zero-dimensional balance. The burn and loss rates are T-329's: k = 0.01670 /s per fuel ion at 3 GW, and ν = 0.078 /s to the pump. Spin survival inside the plasma enters only as the optional decay Γ.

**Plain words: the answer.**
- **G ≥ 1.25 (fixed plasma, no in-plasma decay).**
  - A perfect source (every fresh or repolarised ion fully aligned) must repolarise **h ≈ 0.66** of the returning ions.
  - At 80% source purity it needs h ≈ 0.90.
  - At 70% purity it is never reached: the best is G = 1.23 at h = 1.
- **G ≥ 1.4.** Only a perfect source gets there, at **h ≈ 0.88**. At 80% purity the ceiling is G = 1.30.
- **If T is prepared only 0.65 times as well as D,** G ≥ 1.25 needs a perfect D source with h ≈ 0.90, and G ≥ 1.4 is out of reach.
- **Feed rate.** The polarised stream (make-up plus repolarised returns) is **4.8–6.0 × 10²¹ nuclei/s per species** at sampled h = 0.70 and 0.90 (interpolated thresholds 0.663 and 0.880). That is about **105,000–130,000 times** the 4.6 × 10¹⁶ D atoms/s reported ABS input to the cooled, vector-polarised AmPS target (Passchier1999, §2), or **160,000–200,000 times** the 3 × 10¹⁶ D atoms/s in two hyperfine states at the 75 K cell feed tube ([Passchier1999PRL, p. 4989](../notes/Passchier_1999_PRL82_4988_Neutron_Charge_Form_Factor.txt#L120)). These compare gross counts. The papers leave the flux difference unexplained and give no pure-state delivery rate. The comparison with 10¹⁷ atoms/s is 48,000–60,000 times.
  - The fixed-3 GW case needs 4.1–5.1 × 10²¹ /s, about 90,000–110,000 times the reported proceedings ABS input (Passchier1999, §2).
  - Without repolarising (h = 0) the gain is only 1.014.
- **Tritium-lean option.** It reaches 30% T burn-up only with a perfect source and about 80% of the returns repolarised: 30.1% at h = 0.8 and 31.8% at h = 0.9.
  - At 80% source purity the best is 29.2% at h = 1. At 70% purity the best is 27.3%.
  - The simple branch needs G ≥ 1.334 for 30%.

## Model

- **Code.** `scripts/t333_spin_supply.py` covers the six states D m = −1, 0, +1 and T s = ±1.
- **Burn.**
  - A D in state m burns at k(1 + m·t/2); a T in state s burns at k(1 + s·d/2), with d = N₊ − N₋ and t = N↑ − N↓.
  - This is the pair weight N_m N_s (1 + ms/2). It is normalised so that unpolarised fuel burns at k, and G = 1 + d·t/2.
- **Loss and return.**
  - Loss is ν = 0.078 /s per ion in every state, and every lost ion returns.
  - A fraction h of returns is repolarised to source purity P, meaning a fraction P is fully aligned and the rest is random (d = q = P for D, t = P for T). The other returns come back random.
  - Burned ions are replaced by fresh make-up at purity P, and each species' density is held fixed.
- **Spin decay Γ.** The vector decays at Γ and the D rank-two part at 3Γ.
- **Case A** holds the plasma fixed, so the yield rises by G.
- **Case B** holds 3 GW: the per-ion burn rate and the ion count are scaled by G^−½, and ν is held at 0.078 /s as the brief specified. T-328 instead scaled the pump with density.
- **Steady state.** For a given partner polarisation each species is a linear system; the two are iterated to a fixed point.
- **Grid.**
  - h from 0 to 1 in steps of 0.05.
  - P_D = 1, 0.8 and 0.7, with P_T = P_D or 0.65 P_D.
  - Γ = 0, 0.0031, 0.0075 and 0.03 /s.
  - Both cases A and B: 1,008 rows in all.

## Gates (all pass)

| Gate | Machine | Reference |
|---|---|---|
| Burn fraction, unpolarised | 0.17637 | 17.6% (+0.2%) |
| Injection per species | 966.4 particle A | about 970 (−0.4%) |
| No burn preference, h = 0, perfect source | d = t = b = 0.176369, G = 1.015553 | P = b + (1 − b)h exactly; G ≈ 1.0155 (+0.005%) |
| Six-state with burn preference, same inputs | d 0.168, t 0.164, G 1.0138 | 0.0018 below the dilution estimate |
| f = 0 (P = 0) | G = 1 exactly (d 6e−17) | 1 |
| Population sums | worst 2.2e−16 | 1e−12 |
| h = 1, perfect source | G = 1.5, d = t = 1 | 1.5 |

**Why the six-state answer is lower.** Aligned ions burn faster: weight 1.5 against 1 for the random states. So the burn takes the polarised population preferentially, and the dilution estimate is optimistic.
- At h = 0 the effect is small (−0.0018 in G).
- At the G = 1.25 threshold the perfect-source repolarised fraction rises from the note's 0.645 to 0.663.

## Headline rows (case A, P_T = P_D, Γ = 0)

| P_D | h | d / t | G | Burn fraction D = T | Polarised feed per species (/s) | Over measured / state of the art | T throughput (kg/day) |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 0.168 / 0.164 | 1.014 | 0.178 | 1.08e21 | 23,000 / 10,800 | 2.62 |
| 1 | 0.5 | 0.574 / 0.566 | 1.162 | 0.199 | 3.72e21 | 81,000 / 37,000 | 2.68 |
| 1 | 0.8 | 0.827 / 0.822 | 1.340 | 0.223 | 5.40e21 | 117,000 / 54,000 | 2.77 |
| 1 | 1 | 1 / 1 | 1.500 | 0.243 | 6.56e21 | 143,000 / 66,000 | 2.84 |
| 0.8 | 1 | 0.779 / 0.774 | 1.301 | 0.218 | 6.35e21 | 138,000 / 64,000 | 2.75 |
| 0.7 | 1 | 0.675 / 0.668 | 1.226 | 0.208 | 6.27e21 | 136,000 / 63,000 | 2.71 |

- **Case B (fixed 3 GW).** The rows give nearly the same G. The burn fraction at full alignment is 0.208, and T throughput falls to 2.22 kg/day at G = 1.5.
- **Spin decay.** Γ costs gain. At h = 1 and a perfect source, G is 1.467 / 1.426 / 1.282 for Γ = 0.0031 / 0.0075 / 0.03 /s; at 80% purity it is 1.283 / 1.259 / 1.174.

**Required repolarised fraction h** (case A; interpolated in h on the 0.05 grid; "—" means not reached at h = 1):

| P_T / P_D | Γ (/s) | P_D = 1: G ≥ 1.25 / ≥ 1.4 | P_D = 0.8: G ≥ 1.25 / ≥ 1.4 | P_D = 0.7: G ≥ 1.25 / ≥ 1.4 |
|---|---|---|---|---|
| 1 | 0 | 0.663 / 0.880 | 0.896 / — (max 1.301) | — / — (max 1.226) |
| 1 | 0.0031 | 0.690 / 0.915 | 0.930 / — | — / — |
| 1 | 0.0075 | 0.730 / 0.964 | 0.979 / — | — / — |
| 1 | 0.03 | 0.932 / — | — / — (max 1.174) | — / — |
| 0.65 | 0 | 0.902 / — (max 1.298) | — / — (max 1.184) | — / — (max 1.139) |

The same thresholds for case B with P_T = P_D and Γ = 0 are 0.667 / 0.882 (P_D = 1) and 0.894 / — (P_D = 0.8).

## Tritium-lean branch (T-329 §4.4)

- **Simple branch.** At fixed hot density and reaction rate, 4G·x_T(1 − x_T) = 1, and losses are equal:

| G | x_T | T burn fraction | D–D rate multiplier |
|---|---|---|---|
| 1.0155 | 0.438 | 19.6% | 1.26 |
| 1.25 | 0.276 | 27.9% | 2.09 |
| 1.32 | 0.254 | 29.7% | 2.23 |
| 1.334 | 0.250 | 30.0% | 2.25 |
| 1.5 | 0.211 | 33.6% | 2.49 |

- **Self-consistent branch.** The T-lean six-state balance is solved with x_T root-found. Per-D burn is 2x_T·k(1 + m·t/2) and per-T burn is 2(1 − x_T)·k(1 + s·d/2). In this branch t ends a little above d, because the scarcer tritons burn faster and are refreshed more often.

| P | h | x_T | G | T burn | D burn | T throughput (kg/day) | D–D × |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 0.442 | 1.014 | 19.5% | 16.1% | 2.36 | 1.25 |
| 1 | 0.8 | 0.249 | 1.339 | **30.1%** | 12.5% | 1.53 | 2.26 |
| 1 | 0.9 | 0.229 | 1.415 | **31.8%** | 12.2% | 1.45 | 2.38 |
| 1 | 1 | 0.211 | 1.5 | **33.6%** | 12.0% | 1.37 | 2.49 |
| 0.8 | 1 | 0.260 | 1.301 | 29.2% | 12.6% | 1.58 | 2.19 |
| 0.7 | 1 | 0.286 | 1.225 | 27.3% | 13.0% | 1.69 | 2.04 |

- The lean option roughly halves the tritium processed: 2.62 kg/day falls to 1.37–1.53 kg/day.
- It does not change the tritons burnt per GW.
- The D–D neutrons roughly double.

## The note's arithmetic, checked

- **Reproduced:**
  - G ≈ 1.0155 at b = 0.176 without repolarising;
  - 17.6% burn fraction, about 970 particle A and 6.0e21 nuclei/s per species, 2.62 kg/day of T;
  - 24.3% burn fraction at full alignment;
  - x_T = 0.211, 34% T burn and D–D ×2.49 at G = 1.5;
  - x_T = 0.254 and 29.7% at G = 1.32.
- **Not reproduced as stated.**
  - The note's "h ≥ 0.645 at the original b" for G ≥ 1.25 is 0.663 in the six-state balance (burn preference).
  - The note's "for 80% vectors h ≥ 0.757" holds for steady vectors of 0.8. With an 80%-pure source the machine needs h = 0.896.
  - The note's rank-3 "0.8 vectors, G = 1.32" needs a perfect source with h ≈ 0.77–0.8. An 80% source tops out at G = 1.30 and T burn-up 29.2%.

## What this does not include

- Spin survival in the plasma beyond a uniform Γ (T-331 and T-332).
- The power cost of separating and repolarising.
- Unequal D and T losses.
- The measured alpha pitch response.
- D–D neutron accounting.
- The ion count is per species and the stream is the ideal one, with no delivery losses.

## Files

[Script](../scripts/t333_spin_supply.py) · [Tests](../tests/test_t333_spin_supply.py) · [Data](./t333_spin_supply.json)
