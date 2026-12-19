# T-350 · One plant ledger for the change-the-product proposals

**Result.** With free ash removal, each of the four products below meets its own mark at some κ ≤ 0.5 on each lifetime host. The table below gives 0 and 50 MW anchor cases for H2, B4 and A5. D3 includes 50 MW. On S at κ = 0.5 with the 50 MW anchor, only H2 passes.
- **H2**, the fission-multiplied driver, needs M 2.9–7.2.
- **B4**, the "driver, not reactor" entry, meets its mark.
- **A5**, the steam seller, makes 1.13–1.52 times its electricity in steam.
- **D3**, the tritium start-up factory, holds both baths at ≤ 800 MW including a 50 MW anchor.

The rest are mixed:
- **C7**, the 50 m subcritical hybrid, is killed at Q 1.0 against 2.65 needed.
- **C10**, the D–D tritium breeder, is killed: Q_DD 0.029 for the plain tandem (0.033 with 7% in-flight re-burn) and ≤ 0.24 even for a no-plug bound, against 0.40.
- **C2**, the hot-electron receiver, reaches ≤ 300 MW on energy alone only at κ ≤ 0.07–0.23. It misses at κ = 0.3, and no current path is named.
- **A7**, the travelling-wave tail reflector, passes its ideal mark. Its bidirectional stage turns that into requirements nobody has shown: a per-crossing return of ≥ 92–97% (deep pitch kick) to ≥ 99% (reversal), a wave phase speed ≤ 0.3–0.5 v_th, and helium left alone at D's cyclotron frequency.

**Ash condition ([T-362](t362_helium_debt.md)).** These passes assume every thermal helium leaves. It does not on its own: with axial losses alone He²⁺ behind 2x lives 85 s (P), 2,254 s (S) and 1,993 s (F) against 8.17 s for 5% ash at the earlier slowing fraction P_H ≈ 0.73. Natural ash caps x at 1.66 (coincident) and 1.99 (separated), and inside that cap no product keeps its mark. Each pass therefore needs a helium exhaust that delivers fast exit ≥ 0.930 (P) or ≥ 0.997 (S, F), or a selective helium sink of 0.11–0.12 s⁻¹.

Every pass leaves unpriced:
- the ion surplus, 74–350 MW to sink at fixed T_i;
- the net beam current κ;
- the beam turnover price;
- finite-orbit and radial loss.

M and the breeding ratio stay inputs.

Test: [`scripts/t350_plant_ledger.py`](../scripts/t350_plant_ledger.py), [`tests/test_t350_plant_ledger.py`](../tests/test_t350_plant_ledger.py) (5 pass). Data: [`t350_plant_ledger.json`](t350_plant_ledger.json); the full document is archived separately. Sources: kill round batch L, rows L · 02, L · 02 products, L · 02 C10, L · 18 and L · 11, plus verdict rows 02, 11 and 18 ([notes/council18_kill_round.md](../notes/council18_kill_round.md)); the parked desk is [notes/t285_plain_tandem.md](../notes/t285_plain_tandem.md). Cost: 388 CPU-s, GPU 0.

## What was built

**Ledger.** The ledger is T-285 §§2–5 on the lab functions, at 3 GW D–T, T_i 30 keV, n 5×10¹⁹ m⁻³ and L 300 m. It uses:
- `t275_closure`: the Cohen shape and the reference row;
- `t228_exchange`;
- `zero_d_advanced_fuels`: Bosch–Hale, Putvinski bremsstrahlung, capped Trubnikov synchrotron and the Stix share;
- `t283_budget` constants;
- the `t296_species` and `t301_budget` two-bath convention, where input = beam + [F_e′]₊ + [F_i]₊ and no surplus is credited.

Electron end loss carries the beam pair current j′ = j + κP T_i/(K E) and the plug climb κP x T_i/E. The beam is max(P_F, P_drag) with full drag return to electrons; the optimistic convention is the desk's. Plug radiation is counted on V₂. The anchor is priced separately in every product.

**Lifetimes.** New fuel-ion lifetimes come from the sealed T-277/T-278 operator, with the fundamental eigenvalue on T-278 meshes 0, 1 and 2, extrapolated from 1–2. They cover x = 2–6 at three hosts:
- R_T = 20, R_p = 20 (coincident; the optimistic first sweep);
- R_T = 20, R_p = 3.07 (separated);
- Frank's R_T = 11.93, R_p = 1.83 (for C7).

**Optimiser.** It minimises over T_e from 30 to 180 keV and x from 2 to 6, at κ = 0 to 1 in steps of 0.05.

## Gates

| Gate | Result |
|---|---|
| Desk mode, 90/30 keV, x 4.5, R 20, κ = 0 / 0.5 / 1 | **550.8 / 694.9 / 834.8 MW** against 551 / 695 / 836 (−0.04 / −0.02 / −0.15%); Q 5.45 / 4.32 / 3.59; "ion surplus convertible" column 191 / 335 / 475 |
| Desk chain | d 0.0119, j 0.0286, y 6.09, P_e 372.8, exchange 89.1, H 526.0, A 51.2, h_e 0.311, brems 52.6, sync 50.3, F_e 401.2, F_i −360.2, P_F 169.7, drag 42.2, plug radiation 22.1 MW; β_c 0.68, β_p 0.67 (all as the desk) |
| Desk re-optimisation | κ = 0: 461.5 MW at 46 keV, x 3.08 (desk §4.2: 461 at 45 keV, x 3). κ = 1: 806.8 MW at 84 keV, x 4.0 (desk §5.1: 807 at 82.5 keV, x 4) |
| C_R | 495.9 / 428.1 / 371.6 s⁻¹ at R 5 / 10 / 20 (desk 496 / 428 / 372) |
| t283 constants, t296 exchange | D, share 49.75 keV, E_pair 113.74 keV, a 0.008351 s⁻¹ exact; exchange equals `t296_species.exchange_MW` to 0 |
| Eigenvalue against stored T-278 lifetimes | 2.1×10⁻⁴ (x 4.5 coincident R_T 5; x 113/30 and 5.25 at R_p 0.3, R_T 20) |
| Bidirectional operator | ρ = 0 equals `t277_split.operator` exactly; full same-cell return closes the box (λ 3×10⁻¹³); λ = outflow − return to 10⁻⁶ |
| Mesh, meshes 1→2 | separated 3.5%, Frank 2.3%, **coincident R 20 up to 10.8%** (0–1 and 1–2 extrapolations differ ≤ 8% at x ≤ 3, up to 52% at x ≥ 4.5). Treat coincident lifetimes at x ≥ 4.5 as ±25%. |

## Hand numbers in the kill-round verdict rows

All reproduce:

| Row | Desk claim | Computed |
|---|---|---|
| A5 | 2,652 / 2,400 = 1.105 | 1.1052 |
| H2 | Q > 2.88 at M 8 | 2.879 |
| B4 | P_abs ≤ 789 MW at M 6 | 789.5 |
| D3 | neutral at Q 5.30; 35 kg/y | 5.296; 35.3 kg/y |
| C7 | 22% needs Q ≥ 2.65 | 2.650 |
| C10 | mark 0.272; 6.7 kg/y | 0.2703 (12 M USD/kg at 50 USD/MWh, η 0.5; the desk rounded); 6.76 kg/y |
| Row 11 | d ≈ 0.24 /s at x 2, R 20; 94.6% | 0.2401; 94.66% |
| Row 18 | 365 MW at h_e 0.80, κ 0.25 | 366.2 exact (365.3 linear) |

Seat claims that do **not** reproduce:
- C7's 95 MW input at 50 m: 347 MW computed.
- C10's Q_DD 0.50: 0.029 plain, 0.033 with 7% in-flight re-burn.

## New lifetimes, x = 2–6 (τ₀ units, D / T)

| Host | x 2 | 3 | 3.77 | 4.5 | 5.25 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| R 20, R_p 20 | 59 / 60 | 210 / 201 | 523 / 490 | 1250 / 1152 | 3028 / 2747 | 7207 / 6494 |
| R 20, R_p 3.07 | 32.5 / 32.4 | 108 / 101 | 272 / 242 | 650 / 562 | 1557 / 1322 | 3583 / 3005 |
| R 11.93, R_p 1.83 | 25.4 / 25.2 | 85 / 78 | 212 / 186 | 497 / 423 | 1163 / 969 | 2716 / 2228 |

Comparisons at x = 4.5:
- **Desk.** Cohen-corrected R = 5 times G-scaling gives 1001 τ₀ (D). The measured coincident R = 20 is 25% longer and the separated host 35% shorter.
- **τ₀ clocks.** D is 0.0815 s and T is 0.0997 s, at 30 keV and 5×10¹⁹ m⁻³.

## Two-bath minimum input, 3 GW, R 20 (MW, Q, [T_e keV, x])

| κ | Desk lifetimes | R_p 20 (optimistic) | R_p 3.07 | R_p 20, no drag credit | R_p 20, 80% capture |
|---|---|---|---|---|---|
| 0 | 461.5, 6.50 [46, 3.08] | **396.4, 7.57** [41.8, 2.68] | 562.7, 5.33 [53, 3.73] | 556.0, 5.40 [82, 4.29] | 495.5, 6.05 |
| 0.25 | 524.6, 5.72 | 449.1, 6.68 | 655.5, 4.58 | 627.2, 4.78 | 561.3, 5.34 |
| 0.5 | 622.7, 4.82 | 530.9, 5.65 | 762.1, 3.94 [89, 4.56] | 688.1, 4.36 | 655.2, 4.58 |
| 1 | 806.8, 3.72 [84, 4.01] | 721.9, 4.16 | 895.6, 3.35 [95, 4.50] | 792.0, 3.79 | 787.7, 3.81 |

**The optimistic trough.** At κ ≤ 0.5 the R_p 20 trough sits at T_e ≈ 42 keV, x ≈ 2.7–2.9. There drag ≥ the turnover price, so the whole beam is drag and is credited back to electrons; the electron deficit closes (F_e′ = 0) and the beam is the only input. This is the desk's §4.2 caveat: a D leaving over its hole gives up at most ~68%. Without drag credit the same host needs 556–792 MW.

**Ion surplus.** At the optimum the ion surplus to sink is 74–106 MW (R_p 20) and up to 348 MW (separated and no-drag rows at 80–95 keV).

**Pressure and field.** β_c is 0.56–0.69, β_p from 0.651 (F) and 0.675 (S) up to 0.77 and B₀p 6.3–8.0 T, all inside the 25 T choke.

## Products at their own marks (kill-round row "L · 02 products")

With η_t 0.40 and η_aux 0.50 the power boundary is **(0.2 + 0.8M) P_f / 19**. H2 requires export/bought > 3, so P_abs must be strictly below the boundary (1,042.105 MW at M 8, rounded). B4 allows bought/gross ≤ 0.25, so P_abs may equal the boundary (789.474 MW at M 6, rounded). "κ needed" is the largest κ at which the mark holds (≥ 1 means it holds at every κ).

| Product, mark | R_p 20: at κ = 0 / 0.5 / 1, anchor 0 (50) | κ needed, R_p 20 | R_p 3.07: at κ = 0 / 1 | κ needed, R_p 3.07 |
|---|---|---|---|---|
| **H2**, export/bought > 3 at M ≤ 8 | M needed 2.89 (3.28) / 3.95 (4.35) / 5.47 (5.86); export/bought at M 8: 9.2 / 6.7 / 4.7 | ≥ 1 | M needed 4.20 (4.60) / 6.84 (7.24); 6.2 / 3.6 | ≥ 1 |
| **B4**, bought/gross ≤ 0.25 at M ≤ 6 | 0.129 (0.144) / 0.171 (0.186) / 0.230 (0.245) | ≥ 1 | 0.181 (0.196) / 0.282 (0.296) | 0.59 (0.43) |
| **A5**, steam/bought ≥ 1.10, seat A prices (beam 25%, other heating 40%, 150 MW auxiliaries; 90% of neutron heat, 35% of the rest) | 1.52 (1.42) / 1.31 (1.24) / 1.18 (1.13), at 80–87 keV, x 3.8–4.1 | ≥ 1 | 1.33 (1.26) / 1.04 (1.00) | 0.70 (0.49) |
| **D3**, both baths at ≤ 800 MW including 50 | 446 / 581 / 772 MW | ≥ 1 | 613 / 946 MW | 0.46 |

**D3 net electricity** (seat D prices, with the 50 MW anchor):
- R_p 20: −258, −145, +31 and +442 MWe at κ 0, 0.25, 0.5 and 1 (negative means export).
- R_p 3.07: +99 to +815 MWe.
- Tritium is 35.3 kg/y, conditional on breeding ratio 1.3 and 70% availability (an input, not credited).

**Robustness** (same product functions on the minimum-input rows):
- No drag credit: H2, B4, A5 and D3 hold to κ 0.5 with either anchor. A5 is 1.25–1.40 there, a lower bound since it is not re-optimised for seat A's prices. At κ = 1 only H2 and A5 hold.
- 80% capture: H2, B4 and D3 hold to κ 0.5.
- H2 holds in every variant at every κ (M needed ≤ 7.24).

**Seat B's kill line** ("checked input above ~1.2 GW") is not reached anywhere; the maximum is 0.90 GW.

## C7 · 50 m, 350 MW, R 11.93, R_p 1.83, M 10 (kill)

Setup:
- The density is set at β_c = 0.6 (thermal plus the T-285 fast-alpha proxy).
- The throat must satisfy a ≤ 0.35 m.
- The optimiser searches T_i from 20 to 100 keV.

Results:
- **κ = 1:** best Q **1.01**, from 347 MW at T_i 32.5 keV, T_e 104 keV, x 3.27, n 8.7×10¹⁹ m⁻³, a_m 0.22 m. Recirculation at M 10 is 54% (61% with the 50 MW anchor).
- **κ = 0:** Q 1.66 (210 MW), recirculation 34% (42%).
- **Mark:** Q ≥ 2.65 at κ = 1 (22% recirculation). **Kill.**
- **Frank's own plasma** (T_i 57 keV) does worse: Q 0.92 at κ = 1. Shortening to 50 m raises the beam-to-fusion ratio and the direct loss at R 11.93.

## C10 · pure-D tritium breeder at ≤ 50 m, ≤ 25 T (kill)

Setup:
- R 20; density at β_c 0.6; a_c 0.86 m (Q depends on a_c only through synchrotron).
- DDp → T + p, DDn → He3 + n; T removed on thermalisation.
- Charged products at their prompt-ceiling retention and Stix split.
- Exchange is scaled ×1.2 for pure D.
- D lifetimes are taken from the D–T-background operator (pure-D background UNCHECKED).

| Branch | R_p 20 | R_p 3.07 |
|---|---|---|
| Plain tandem, κ = 0 (T_i 80, T_e 104 keV, x 2 at the scan edge) | Q_DD **0.029** | 0.023 |
| Plain tandem, κ = 1 | 0.018 | 0.015 |
| κ = 0 with 7% in-flight re-burn (R82) | 0.033 | 0.027 |
| No-plug bound: x = 2 lifetimes with no beam, two baths (T_i 100 keV, the Bosch–Hale edge) | 0.19 | 0.12 |
| Same, pooled | 0.24 | 0.13 |

**Mark.** Q_DD ≥ 0.40 and Q_DD × (net T per reaction) > 0.270. The no-plug bound overstates a real open mirror, which has no ion-confining potential. **Kill.**

**Net T per reaction:**
- 1.0 at the seat's perfect recovery and full blanket;
- 0.87 at 70% recovery, 7% re-burn and full blanket;
- 0.30 with no blanket.

## C2 / L · 18 · hot-electron receiver

The receiver sets h_e = h₀(T_e) + f(η_e − h₀), with h₀ the Stix share. T_e and x are re-optimised at every point.

Input in MW at κ = 0 / 0.1 / 0.2 / 0.3, with f = 1:

| η_e | R_p 20 | κ max at 300 MW | R_p 3.07 |
|---|---|---|---|
| 0.75 | 274 / 311 / 343 / 372 | 0.07 | 355 / … / 465 |
| 0.80 | 248 / 285 / 317 / 346 | 0.15 | 328 / … / 438 |
| 0.85 | 224 / 258 / 290 / 319 | 0.23 | 302 / … / 412 |
| 1 (ideal) | 160 / 182 / 212 / 241 | ≥ 0.5 | 224 / … / 337 (κ max 0.19) |

**κ = 0.** The optimum moves to T_e 72–79 keV and x 4.2–4.3:
- Beam drag (71–104 MW) and the receiver close the electron bath.
- The input is the beam alone.
- 79–125 MW of ion surplus has to be sunk.
- At κ = 0 the receiver must divert **f ≥ 0.76** (η 0.80) or **0.67** (η 0.85) of retained alpha power. The kill round's fixed-row estimate was 0.88.

**Where it misses.**
- At κ = 0.3, no η ≤ 0.85 reaches 300 MW.
- On the separated host nothing reaches 300 MW below η = 1.
- The mark asks for ≤ 300 MW at κ ≤ 0.3 with a named current path. It is met on energy alone only below κ ≈ 0.23, on the optimistic host, and no current path exists.
- T-062's 0.85 is the p–¹¹B branch fraction; a D–T alpha-to-electron receiver is not shown. Alpha retention uses the T-285 scaling (conditional).

## A7 / L · 11 · travelling-wave tail reflector

**Ideal stage** (x = 2, T_e 45 keV, lossless fuel return to 78 s, transparent helium):
- Natural lifetimes are D 4.84 s and T 5.97 s (R_p 20), and 2.65 / 3.23 s (R_p 3.07).
- The net return needed is 93.8 / 92.3% and 96.6 / 95.9%. The desk's 94.6% at d 0.24 /s reproduces.
- The input is the beam alone, **121.6 MW** at κ ≤ 0.5, with an electron surplus of 5–62 MW and an ion surplus of 257 MW. It is 171.5 MW at κ = 1.
- Room for wave work is 178 MW (κ ≤ 0.5) and 129 MW (κ = 1).
- τ_E is 3.55 s, so the helium limit (3τ_E) is 10.7 s; this is granted.
- **The ideal mark passes**, so the conditional stage ran.

**Bidirectional stage.**

*How it is modelled.* The same operator returns a fraction ρ of each boundary face's outflow:
- **deep pitch kick (q = 0):** v∥ → 0;
- **half kick (q = 0.5):** v∥ → v∥/2, outward;
- **specular reversal (q = 1):** v∥ → −v∥, the same cell in the |μ| mesh.

Recrossings are counted. Wave-frame energy conservation gives the work per return, ΔE = m v_ph Δv∥, at phase speed u_ph = v_ph/√(2T_i/m). The root is found on mesh 1 at x = 2, R_T 20.

| Host, kick | ρ per crossing for 78 s, D / T | Returns per net loss (D) | Wave power per unit inward u_ph | Inward u_ph max at κ = 0 / 1 |
|---|---|---|---|---|
| R_p 20, deep | 0.933 / 0.917 | 14 | 323 MW | 0.55 / 0.40 |
| R_p 20, half | 0.935 / 0.919 | 14 | 166 MW | 1.08 / 0.78 |
| R_p 20, reversal | 0.990 / 0.988 | 100 | 4,919 MW | 0.036 / 0.026 |
| R_p 3.07, deep | 0.963 / 0.955 | 26 | 578 MW | 0.31 / 0.22 |
| R_p 3.07, half | 0.964 / 0.956 | 27 | 301 MW | 0.59 / 0.43 |
| R_p 3.07, reversal | 0.997 / 0.996 | 338 | 15,394 MW | 0.012 / 0.008 |

*What the table shows:*
- A deep kick works at about the net return (no recrossing penalty).
- Reversal recrosses 100–340 times per net loss.
- An inward wave heats the returned ions, and that power counts against the 300 MW.
- An outward wave takes energy from them. That needs a recovering antenna, which is not credited.

*Mesh.* On mesh 0, the lifetime at the mesh-1 root is 1.05–1.2× the target for kicks and 2× for reversal, so the reversal rows are under-resolved.

*Helium.* He²⁺ has q/m 0.4997 against D⁺ 0.4966, so a D-resonant cyclotron return also returns helium unless the Doppler shift separates them. The "He < 3τ_E" leg stays a grant.

**Verdict: OPEN, with the requirements now quantified.** No wave kernel shows such a return.

## Forecast (chair, D45; scored on the side each probability leans)

| Call | p | Outcome | Score |
|---|---|---|---|
| T-285's three desk numbers within 3% | 70% | −0.04 / −0.02 / −0.15% | HIT |
| At least one product meets its own mark at some κ ≤ 0.5 | 45% | four do (H2, B4, A5, D3) on every host | MISS |
| The fission hybrid at M ≤ 8 is one of them | 40% | yes, M needed ≤ 6.2 at κ ≤ 0.5 on every host | MISS |
| Steam and tritium supply both miss | 65% | both pass at κ ≤ 0.46–0.49 even separated with the anchor | MISS |
| D–D breeder (C10) misses | 95% | Q_DD ≤ 0.03 (≤ 0.24 bound) | HIT |
| Receiver ≤ 300 MW on energy alone | 20% | yes at κ ≤ 0.07–0.23 (R_p 20, η 0.75–0.85) | MISS |
| Tail reflector passes its ideal mark | 25% | yes, 122–171 MW | MISS |

**2 of 7.** Calibration lines are in [notes/forecast_calibration.md](../notes/forecast_calibration.md).

## What a pass here does not settle

These items are the same for every product:
- **Ion surplus.** It has to be sunk at fixed T_i, and no route is named; T-285 §4.3.
- **Net beam current κ.** No closure path is shown.
- **Beam turnover.** The desk's independent estimate is 1.9 P_F, about +150–320 MW.
- **Electron transit time.** The relativistic correction adds about 42 MW.
- **Orbits and transport.** Finite-orbit and radial alpha loss are 15–100+ MW.
- **Anchor.** The −3.80 MJ per end is for the pumped host (T-300). The plain host lacks a restoring-work calculation and growth rate (T-363). The priced anchor allowance is 50 MW.
- **Pure D re-burn (C10).** At 7% re-burn the product charge is understated by about 1.6% of reaction charge. The pair debit uses D–T weighting. No change to a rounded result has been established.
- **Plug kinetics and peak position.**
- **Lifetimes.** The slowly converging coincident R = 20 lifetimes.
- **Inputs.** Blanket multiplication M, the breeding ratio and the prices are inputs, never feasibility.
