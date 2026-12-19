# T-366: pocket fill (Council 19 kill round P2)

Spec: kill-round row 05 continued (P2) in [council19_kill_round.md](../notes/council19_kill_round.md), on the T-364 P1 pocket ([T-364](t364_exit_pocket_gate.md)). Driver: mode `p2` of [t364_exit_pocket_gate.py](../scripts/t364_exit_pocket_gate.py). Data: [t366_pocket_fill.json](t366_pocket_fill.json). Tests: [test_t366_pocket_fill.py](../tests/test_t366_pocket_fill.py).

## Verdict: WITHDRAWN (superseded by T-382, unresolved)

The solver divided edge conductances by Δκ twice. Corrected fill is 37.5% overall and 52.2% at bin 20. Free upkeep gives 87.5 / 95.2 MW at 32 / 64 bins. Conservative paid minima 113.96 / 125.10 MW straddle 120 MW (9.8% shift). The optimiser buys no pocket electrons at that rate. No source is demonstrated. See [T-382](t382_pocket_fill_recheck.md).

### Legacy calculation and withdrawn rejection

- With a finite source, the pocket fills to **2.3%** of its ceiling (2.9% on the positive-energy set, 3.4% at bin 20). The P1 optimum used 8–9%.
- On the conservative 64-bin zero-fill fit, the pocket capped at that steady occupancy gives **122.18 MW even with free sustainment**, so the kill condition (steady occupancy below what the 120 MW fit needs) is met.
- Once the sustaining cost is charged, the conservative optimum drops the pocket entirely and returns to T-354's 113.96 / 125.10 MW. There is **no margin under 120 MW at 64 bins** to give the parked T-359 pump solve.
- This holds under the balance as the brief frames it: slowing removes an electron from its pocket class. The caveats below say where that is generous or strict.

## Legacy · Method

Each P1 pocket column is a closed run at one (W, κ) cell of the doubled orbit sets. The balance is a bounce-averaged pitch-angle flux balance along κ within each energy row.

- **Neighbours.** Columns at neighbouring κ levels whose runs overlap exchange electrons.
  - Conductance: J D / Δκ².
  - J is the ceiling inventory per unit κ.
  - D = ⟨2 ν_d κ p∥²c² / r⟩, bounce-averaged with the T-354 `electron_rates` deflection rate on the T-322 baths.
- **Boundary.** A column whose lower-κ neighbour run is open (connected) sees f = 1, the warm-bath value the ceiling is built on. A column whose lower-κ neighbour is a closed non-pocket run (T-354 ring or upstream) sees f_b:
  - f_b = 1, the generous bracket, used for every refit;
  - f_b = 0, no feed.
- **Loss.** Slowing at ν_s = ⟨drag⟩/⟨K⟩ removes electrons from the class.
- **Solve.** The steady f comes from one sparse solve over all 128,808 columns.
  - Boundaries: 27 columns border open phase space and 129 border closed non-pocket runs.
  - 274 columns have no lower neighbour in their row.
  - The rest link pocket to pocket.
- **Pricing.** Sustaining cost per unit inventory:
  - conservative: entry energy K ν_s plus T-354's ring price (drag, synchrotron without credit, pitch escape on the weaker turn). This is the brief's literal sum, so it counts drag twice;
  - optimistic: T-354's optimistic ring price alone, with the entry energy counted once as the drag it feeds.
- **Refit.** As in P1: ridge row, finite ions and ring electrons, no upstream electrons (as T-354's 125.1 MW fit), pocket columns capped at f·ceiling. Three variants: free, steady-capped free, and steady-capped with the sustaining cost.

## Legacy · Results (doubled orbit sets, boundary f_b = 1)

**Steady occupancy:**

| Quantity | Value |
|---|---|
| All pocket columns | 2.27% of ceiling |
| Positive-energy set | 2.90% |
| Bin 20 | 3.42% |
| Replenishment current to hold the whole steady pocket | 17.3 A |
| Sustaining power, conservative / optimistic | 52.0 / 7.9 MW |

With f_b = 0 the occupancy is 0.004% and the fit returns to T-354's.

**Refits:**

| Bins | Fit | Conservative (MW) | Optimistic (MW) | Pocket used |
|---|---|---|---|---|
| 32 | P1 free ceiling (regression) | 71.48 | 71.48 | 9.0% of ceiling |
| 32 | steady cap, free | **109.62** | 89.97 | 1.09% of ceiling (all it has at bin 20: 0.0017 n0) |
| 32 | steady cap, paid | 113.96 (pocket unused) | 91.33 (0.71 MW pocket, 0.89 A) | — |
| 64 | P1 free ceiling (regression) | 80.09 | 80.09 | 8.4% |
| 64 | steady cap, free | **122.18** | 99.02 | 1.09% |
| 64 | steady cap, paid | 125.10 (pocket unused) | 99.85 (0.29 MW, 0.21 A) | — |

- With frozen trapped fuel the minimax stays at 9.572 / 12.367, so there is no feasible power fit, as in P1.
- The regression is exact: P1's free figures are recovered with the balance off. The tests also check that the rates leave the P1 columns and ceilings bit-identical.

**Marks:**

| Mark | Outcome |
|---|---|
| Conservative fit under 120 MW | fails at 64 bins (122.18 with free sustainment, 125.10 paid) |
| t ≤ 1 with both stations within 10% | holds: t_gate 0.516 / 0.520, unchanged |
| Under 5% shift between grids | fails: 109.62 → 122.18 is 11% |
| Finite replenishment | holds: 17.3 A for the whole steady pocket |
| Kill: steady occupancy below the 120 MW fit's need | **met** (2.3–3.4% against 8–9%; 122.18 MW at 64 bins with the steady pocket free) |
| Margin under 120 MW for T-359 | none at 64 bins; 6.0 MW at 32 bins (113.96, pocket unused once paid) |

## Legacy · Why the fill is low

- The pocket's pitch boundary with connected phase space is narrow: only 156 of 128,808 columns border a non-pocket neighbour.
- The rest are fed by pitch diffusion along long κ chains.
- Slowing on the 0.1–0.4 n0 local bath has a rate comparable to deflection. An electron that enters at the boundary slows before it diffuses deep into the chain, so f falls quickly away from the boundary.
- Holding the whole steady pocket (0.128 n0·m³) costs 52 MW in the conservative bracket. Given that price, the conservative optimum supplies the same charge more cheaply with T-354's ring electrons and uses none of the pocket.

## Legacy · Caveats (each could move the answer, none was run)

- **Energy cascade not credited.** Slowing is counted as loss from the class, as the brief frames it. An electron that slows at roughly fixed pitch stays in the electrostatic well at lower energy, so it may stay pocketed. Crediting that cascade needs energy transfer between rows, which the drag-only rates of `electron_rates` cannot bound (no energy diffusion). It is the one change that could raise the occupancy substantially.
- **Only the lower-κ neighbour can be a source.** A closed non-pocket run at higher κ is not coupled as a source. Under f_b = 1 this is strict.
- **Regular orbit set not run.** The 6-minute CPU cap was reached after the doubled set. The 64-bin f_b = 0 refit was also cut. On the regular set, P1's 64-bin case was infeasible with or without the pocket (finite gate 1.105), so only its 32-bin case was outstanding.
- **Upstream electrons not in the refit.** The bill keeps T-354's prices for ions and ring electrons. Upstream electrons are not in the refit, as in the 125.1 MW fit.

## Legacy · Gates and cost

- Tests: 16 pass, including the T-364 and T-354 tests and the hand-chain flux-balance identity (boundary inflow equals total slowing loss).
- CPU: 364 s, stopped at the 6-minute cap.

## Legacy · Forecast (chair, D45)

| Claim | Chair | Outcome | Score |
|---|---|---|---|
| P2 passes all marks | 20% | no | hit |
| Steady occupancy reaches the 8–9% of ceiling the optimum used | 60% | no (2.3–3.4%) | miss |
| Sustaining power is the deciding term (> 20 MW) | 40% | no; occupancy decides (122.18 MW at 64 bins even free) | hit |

2 of 3.
