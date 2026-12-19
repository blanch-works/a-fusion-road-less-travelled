# T-377 · Pulsed purge of thermal helium on the plain tandem (Council 20 batch P)

**Verdict: not passed.** The thermal helium is purged in every case: peak ash is 0.014 to 0.043 against the 0.05 limit. The two-end C3 ramp passed the driver's original coarse-margin check on meshes 0 and 1. The chair ruled it unresolved because the 10.07 MW shift exceeded the remaining mesh 1 margin. After those results and before mesh 2, the chair required mesh 2 and both extrapolations to fall below H2 (1,042.1 MW), with the last shift smaller than the remaining margin. All three values exceeded H2 [findings/t377_pulsed_purge.json:992] [findings/t377_pulsed_purge.json:1049–1052]. [T-381](t381_purge_stock_check.md) repriced the saved cycles with the change in fuel kinetic energy charged before clipping the ion heater at zero. Adverse C3 gives 1,062.5 / 1,073.3 / 1,078.2 MW, extrapolating to 1,082.2 and 1,083.1 MW. The finest adverse miss is 1.1 MW with lossless carry-over of stored fuel heat (as filed) and 36.1 MW with instantaneous metering. The latter gives 1,037.8 MW clean, unresolved at 1,041.8 and 1,042.7 MW extrapolated.

- **A2** (seat A: one end opened 55 ms every 1.5 s) fails by 357 MW as filed. T-381 withheld the instantaneous A2 reprice because its starting-stock sensitivity exceeded the gate. The binding sink is the fuel-current electron bill: 716 MW extra with no stress, 749 MW at the worst bracket.
- **C3** (seat C: both ends opened 129 ms every 5 s) in the filed carry-over case closes in on the mark from below as the mesh is refined, then crosses it: 1,028.7 / 1,038.8 / 1,043.2 MW on meshes 0 / 1 / 2. The Richardson limit is 1,046.8 MW (observed order 1.17) to 1,047.7 MW (first order), about 5 MW over the mark.
- **The other marks.** B4 (789.5 MW) and D3 (800 MW) fail in every case, so even a C3 pass would have been an H2-only pass on the optimistic row P.

Under D58 this closes the plain tandem for the killer list: helium debt, with the pulsed purge as the last door tried.

**In plain words.** The plain tandem keeps its fuel in with two electric "plugs", one at each end. Helium ash, the burnt fuel, is held in just as well and builds up until it chokes the burn. The idea tested here is to drop a plug for a moment every second or few, let the ash out, and put the plug back.

- **The hand estimates were wrong in both directions.**
  - **The ash comes out more easily than estimated.** The moment a plug drops, the particles sitting at the edge of the escape region leave in a burst. The constant rates matching the opening endpoints are 2.35 times the hand rate for A2 and 2.21 times for finest C3 (T-381). Every timing tried keeps the ash under the limit, including seat C's, which the hand sums said would miss.
  - **The fuel comes out much faster than estimated.** The fuel is lighter and quicker than the helium, and a dropped plug does not tell them apart. In A2 0.316685 of the fuel leaves during the 55 ms opening alone (T-381). That is a mean current of 117.5 kA of fuel ions, three times seat A's hand figure of 36.7 kA. In C3, two thirds of the fuel leaves per pulse through the two ends.
  - **Why the fuel loss costs so much.** Every fuel ion that leaves takes an electron with it to keep the plasma neutral. In the clean pulse, excess electron exhaust energy averages about 150 keV per outgoing unit of ion charge. The separate cycle bill (about 720 MW extra electron heating for A2) averages positive heating deficits across the whole cycle, including reduced beam heating.
- **The hardware it would need (C3, finest mesh).**
  - With plug discharge on, each opened end receives a peak load of about 137 GW during the opening burst, and about 1.5 GJ per pulse through the end hardware.
  - Peak rail charge current including plug discharge is about 1.18 MA per opened end.
  - Rebuilding each plug's 157 MJ of fast beam in 55 ms means 2.85 GW of beam per end while the ramp lasts.
- **What the model still grants for free.** The plasma temperatures stay fixed through the pulse. Refuelling is instantaneous. No switch hardware is costed. There is no anchor beyond the 50 MW allowance. Both openings use one distribution folded in absolute pitch per species. Even with all of that given away, C3 ends up a few MW over the mark, and A2 hundreds of MW over.
- **What this does not show.** It does not show that pulsing could never work on some other machine. It shows that on this one, the price of letting helium out through a dropped plug is the fuel that goes with it.

## What was tested

Spec: [kill round §4](../notes/council20_kill_round.md) rows P0–P2, §2 "03 · Pulsing", §0c. The cases are [seat A](../notes/council20_seat_A.md) A2 and [seat C](../notes/council20_seat_C.md) concept 3, with A2 at half and double open time as a bracket. Every input comes from the T-350 / T-362 JSON and scripts. The operating point is T-350 row P: R20 coincident, x = 2.678, T_e = 41.76 keV, P_ext 396.38 MW, reproduced exactly.

- **Kinetics (P1).** The T-277 / T-278 lifetime operator on the speed–pitch grid, for D, T and thermal He²⁺. He uses the T-362 tensor context and sees twice the barrier. Each species runs on its own clock (0.0815 / 0.0997 / 0.0287 s).
  - The plug drops to the central density (1/6.85 of its closed value) for the open time. The barrier then returns as a linear ramp in plug density over 55 ms, quantised to 8 levels (16 as a check).
  - Cells newly inside the loss cone at opening are removed as one lump.
  - Fuel is held at N = 1 by an isotropic Maxwellian feed. He is born at 45 keV at rate a·P_H, with P_H 0.7672 (T-362 L3).
  - The time stepper is Crank–Nicolson. The cycle is iterated to its periodic state, with one-mode extrapolation, until the projected peak change is below 2×10⁻⁴.
  - Meshes 0 and 1 (112 × 160, 224 × 320) for the two finalists. Mesh 2 (448 × 640, 32 steps per clock) for C3 ramp only, by chair decision after the first report.
- **Price (P2).** The fuel loss enters as increments on the filed row P (simulated minus the simulated closed steady state). Thermal He is rebased in full.
  - The electron current j includes filed fuel loss plus simulated excess over closed, twice the rate of alpha escape before thermal handover, twice the thermal He outflow and the selected plug discharge.
  - The Cohen y is solved at each instant, which sets the electron power K·(T_e/T_i)·j·(1+y). F_e and F_i are metered as positive parts.
  - Beam and drag scale with ρ² per opened end. Refill is ΔU per opened end over the ramp (square: an impulse averaged over the period). The anchor is 50 MW.
  - Stress brackets: 0 / 20 MW of fast-alpha heat, and plug discharge 0 / ΔU at 403 kV over the open interval. Release spread is 0.25 / 0.5 ms and the opposite-sign delay 0 / 0.5 ms. Broadening the release changes average power by about 0.67 MW on finest C3 and 2.5–2.9 MW on A2 (T-381).
- **Plug inventory.** T-350's `V2` = 4π/3·a_m²·r·L_p is the volume of both plugs: 7.67 m³ at the T-285 reference, against T-285 §3's 3.83 m³ per plug. So the ledger's U = 366.8 MJ is the pair. One end holds 183.4 MJ, and ΔU = 156.6 MJ per opened end, as in the kill round. The first priced run used the pair's inventory per end, which doubled refill and discharge. That run was caught before scoring and corrected (commit 8725550). The test pins 183 / 156.
  - T-350 itself is consistent. Its turnover law P_F (40 MW at the reference, sized for both plugs in T-285 §3), drag and plug radiation are all pair totals on `V2`. Nothing per end is drawn from it, so nothing there is double-counted or halved.

## Results

The worst bracket is stress 20 MW plus plug discharge on; the best is neither. The tabulated totals use 0.25 ms release and zero delay, on mesh 0 unless marked. Peak load, pulse energy and peak rail charge current are per opened end over opening and refill, each maximised across release timings with plug discharge on. The peaks include the lump spike.

| Case | Peak ash | Worst MW | Best MW | vs H2 1,042.1 | Peak end GW | MJ per pulse | Peak rail kA |
|---|---|---|---|---|---|---|---|
| A2 square (ideal) | 0.0202 | 1,366.7 | 1,313.3 | fail | 254.4 | | 2,109 |
| **A2 ramp** | 0.0199 | 1,399.0 | 1,345.7 | **fail, −357** | 254.3 | 1,468 | 2,107 |
| A2 ramp, mesh 1 | 0.0196 | 1,419.3 | | fail, −377 | | | |
| C3 square (ideal) | 0.0428 | 1,019.8 | 979.3 | ideal only, not counted | 132.0 | 1,452 | 1,111 |
| **C3 ramp** | 0.0426 | 1,028.7 | 988.2 | | 131.9 | 1,495 | 1,110 |
| C3 ramp, mesh 1 | 0.0419 | 1,038.8 | | | | | |
| **C3 ramp, mesh 2** | 0.0416 | **1,043.2** | | **fail, −1.1** | 137.3 | 1,533 | 1,183 |
| A2 half ramp (27.5 ms) | 0.0295 | 1,101.1 | 1,049.3 | fail, −59 | 262.4 | | 2,169 |
| A2 double ramp (110 ms) | 0.0138 | 1,950.5 | 1,896.0 | fail, −908 | 250.0 | | 2,072 |

**C3 ramp, three meshes** (the chair's rule, fixed before the mesh 2 run):

| | Mesh 0 | Mesh 1 | Mesh 2 | Differences | Observed order | Richardson (observed / first order) | Verdict |
|---|---|---|---|---|---|---|---|
| Worst-bracket MW | 1,028.72 | 1,038.78 | 1,043.25 | +10.07, +4.46 | 1.17 | 1,046.8 / 1,047.7 | mesh 2 and both extrapolations above 1,042.1: **not passed** |
| Peak ash | 0.04255 | 0.04191 | 0.04158 | −0.00064, −0.00033 | 0.97 | 0.04124 / 0.04125 | clears 0.05 |

Ramp quantisation moves C3 by 0.45 MW (8 → 16 levels on mesh 0). The extrapolations do not straddle the mark; all three numbers sit above it. The coarse meshes looked like a pass only because they under-resolve the fuel loss through the open end. The closed-state fuel loss itself moves 13% between meshes 0 and 1 (D 0.0676 → 0.0765 s⁻¹).

**Sinks** (MW, cycle average above the filed row P):

| Case | Electron bill (clean / worst) | Ion deficit | Refill | Beam change |
|---|---|---|---|---|
| A2 ramp | 716.2 / 749.5 | 90.3 | 104.4 | −11.6 |
| C3 ramp | 443.9 / 464.4 | 47.9 | 62.6 | −12.7 |
| C3 ramp, mesh 2 | 456.3 / 476.7 | 50.2 | 62.6 | −12.7 |

**Why the electron bill is about three times seat A's hand figure.** Seat A put it at 242 MW, from an open-phase fuel current of 36.7 kA (1.82 s⁻¹) at y ≈ 3.6. Measured per A2 pulse:

- 0.330 of the fuel inventory leaves during opening and refill (A2 square: 0.317 in the 55 ms open phase alone).
- Of that, 0.022 leaves as the opening lump and 0.040 in the first 2 ms.
- The mean open-phase fuel current is 117.5 kA from the opening-only integral (T-381).
- y falls to 1.05, and the clean ratio is about 148 keV. Despite the field name `keV_per_extra_electron`, only the numerator subtracts the closed reference. It integrates excess electron exhaust power over opening and refill. The denominator counts all fuel ions lost plus twice the number of thermal helium ions lost over that window.
- The extra electron energy is 1,056 MJ per pulse.

For C3 on mesh 2, 0.656 of the fuel leaves per pulse through the two ends, with 2,219 MJ of excess electron exhaust energy, or 152 keV per outgoing unit of ion charge over opening and refill in the clean case. Helium removed per pulse is 0.0095 (A2) and 0.0306 (C3), against 0.0096 and 0.0320 born per cycle. The rest leaves through the closed plugs.

The ash estimate erred the other way. The kill round's peak ash (A2 0.039, C3 0.065) used a steady purge rate of 4.5 to 4.8 s⁻¹. The 1/√t transient as the exposed region empties gives endpoint-equivalent opening rates 2.35 times the hand rate for A2 and 2.21 times for finest C3 (T-381).

## What stays optimistic (all of it favours the pulse)

- The heat bath is held: T_e and T_i are fixed through the pulse. About 1.5 GJ per pulse leaving the ends does not cool the core.
- Refuelling is instantaneous and free beyond the cold-feed energy, although 33% (A2) or 66% (C3) of the fuel must be replaced every pulse.
- No switch hardware is costed. That would mean dumping 157 MJ per end in 55 to 129 ms, rebuilding the plug at 2.85 GW per end, and carrying 1.1 to 2.1 MA rails and 130 to 260 GW peak end loads.
- There is no anchor beyond the flat 50 MW, and no MHD or stability check during the open phase.
- A2 and C3 each evolve one folded fuel distribution in absolute pitch per species. Opening both ends shares that distribution across the two ends.
- T-362's helium lifetimes are axial only.

## Numerics and controls (P0, all PASS)

| Control | Got | Reference |
|---|---|---|
| Closed D lifetime x = 2 / 3, mesh 1 (τ₀) | 62.6603 / 238.699 | 62.6603 / 238.699 (T-278) |
| Closed T lifetime x = 2 / 3, mesh 1 | 63.0345 / 226.959 | 63.0345 / 226.959 |
| He at row P, mesh 1 (τ₀_He) | 3,621.09 | 3,621.09 (T-362) |
| Zero-barrier cone, meshes 0 and 1 | 0.0250 | 0.02532 (within one pitch bin) |
| Stepper, principal-mode survival after one lifetime | 0.36790 | 0.36790 |
| Loss + survivors + feed, switch sequence, mesh 0 / 1 | 4.6×10⁻¹³ / 1.5×10⁻¹² | 0 |
| Face sinks against the operator's boundary flux | 4.2×10⁻¹¹ | 0 |
| Vectorised Cohen y against the ledger's solve | 3.6×10⁻⁸ | 0 |
| T-350 row P ledger (P_ext, d) | 396.377 MW | 396.377 |

Every P1 unit converged (3 to 6 cycles). The residuals below cover thermal helium alone. They give absolute particle imbalance divided by helium supplied, then absolute energy imbalance divided by helium energy out. Fuel balances by construction. Neither residual bounds the plant-power error.

- A2 family: about 10⁻¹¹ or better.
- C3 ramp: 0.43% / 0.69% (mesh 0), 0.31% / 0.47% (mesh 1) and 0.25% / 0.37% (mesh 2). C3 converged without extrapolation.

The mesh 2 unit kept one species' LU factors at a time (1.4 GB) and stayed under its 25 CPU-minute cap. Tests: 11 passed (tests/test_t377_pulsed_purge.py). Total CPU time was about 30 to 35 minutes, under the 40-minute stop.

## Forecasts (chair, sealed): 3 of 4 HIT

| # | Claim | p | Outcome | Brier |
|---|---|---|---|---|
| 1 | A finite-ramp case passes the stated rule | 0.15 | Final ruling: not passed (HIT). C3 passed the original coarse-margin check, was ruled unresolved and failed the stricter rule set before mesh 2 [findings/t377_pulsed_purge.json:1049–1052] | 0.0225 |
| 2 | A2's ideal square pulse holds peak ash ≤ 0.05 | 0.50 | Yes, 0.0202 (HIT) | 0.25 |
| 3 | C3's filed timing misses the ash peak (> 0.05) | 0.80 | No, 0.0428 (MISS) | 0.64 |
| 4 | If the batch fails, the refill and electron bill bind first, not the ash peak | 0.60 | Yes: ash never binds; the electron bill is the largest sink in every case (HIT) | 0.16 |

The forecast 3 miss is in [calibration](../notes/forecast_calibration.md): the opening burst was missing from the hand purge rate.

## Files

- [Driver](../scripts/t377_pulsed_purge.py) (modes p0, p1, p1m2, p2)
- [Tests](../tests/test_t377_pulsed_purge.py)
- [JSON](t377_pulsed_purge.json)
- Units in `logs/t377/units/`
- Parents: [T-350](t350_plant_ledger.md), [T-362](t362_helium_debt.md), [kill round](../notes/council20_kill_round.md); R213, D58
