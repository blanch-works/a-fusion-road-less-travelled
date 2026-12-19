# T-369 · Industry look, two power audits (T-368 queue rows 1 and 2)

**Date** 2026-12-15 · **Script** [t369_industry_power_checks.py](../scripts/t369_industry_power_checks.py) (modes `openstar` for v1, `openstar_journal`, `helion`) · **Tests** [test_t369_industry_power_checks.py](../tests/test_t369_industry_power_checks.py) (7 pass) · **JSON** [t369_industry_power_checks.json](t369_industry_power_checks.json) · **Scope** [T-368 desk note](../notes/t368_industry_look_scope.md) · **Sources** [Simpson et al. v1 extract](../notes/Simpson_2026_DT_Levitated_Dipole_Power_Plants_2602.20564.txt), [journal version, Fusion Eng. Des. 230 (2026) 115864](../papers/Simpson_2026_FED230_115864_DT_Levitated_Dipole_Power_Plants.pdf) with its [layout extract](../notes/Simpson_2026_FED230_115864_DT_Levitated_Dipole_Power_Plants.txt) and [raw table pages](../notes/Simpson_2026_FED230_115864_tables_raw.txt), [Nicolas extract](../notes/Nicolas_2026_JFE_Challenge_Adiabatic_FRC_DHe3.txt) · **CPU** under 1 minute in total (driver runs of 0.3 s compute or less, about 2 s wall each; 7 tests 1.5 s per pass).

This checks published arithmetic. It is not a verdict on either company. OpenStar numbers are given for both the arXiv v1 text and the journal version (Fusion Eng. Des. 230, 115864); where only one figure is shown it is the same in both.

**Outcome on the journal version: mismatch unchanged.** The journal changes only the cold-side figures: shield conduction heat 1 → 3 kW, core magnet heat load 16.4 → 18.4 kW (A) and 9.97 → 12.0 kW (B), cryogenic electric 1.31 → 1.47 MW and 0.798 → 0.96 MW, and net B 74.5 → 74.4 MWe. Every Eq. 9 input (Up, Pbrem, the table 9 plasma rows) and the printed 3.5 s and 5.9 s are unchanged, and so are Eqs 9–11 and 20–24 and the section 2.1.5 definition of the confinement time.

## In plain words

**OpenStar (levitated dipole, D–T).**
- The paper's two plants are about 208 and 74.5 MW net electric. We rebuilt both from the paper's own power table:
  - The net electric comes out at 208.6 and 74.2 MW.
  - The time the magnet spends flying rather than docked comes out at 90.1% and 90.2%.
  - Both agree with the printed values.
- **The one number that does not follow is the required energy confinement time.** This is how long the plasma must hold its heat.
  - The paper's own formula (Eq. 9), applied to its own power table, gives 4.0 s for plant A and 5.7 s for plant B.
  - The paper prints 3.5 s and 5.9 s.
  - At fixed stored energy, A’s printed time is shorter than our Eq. 9 result and B’s is longer.
- We tried 64 simple bookkeeping choices: which heating is counted, which radiation is subtracted, and whether the heater's wall-plug or plasma power is used.
  - Some choices give 3.5 s for A, and one odd choice gives 5.9 s for B.
  - **No single choice gives both.**
- **In our fixed-profile sensitivity at 3.5 s for A,** the heaters supply 19 MW more to the plasma, which is 27 MW more from the grid.
  - Net output drops from 208 to 184 MW if that extra heat is thrown away.
  - It drops to 191 MW if it is recovered, as the paper's table does for conducted heat.
- **Docking service.**
  - Over each 45.5-minute flight, the magnet's shield stores about 21 GJ of heat at high temperature and about 45 MJ at cryogenic temperature.
  - Emptying those stores in a 5-minute dock means pulling about 71 MW of hot heat and about 150 kW of 4 K-class cold heat.
  - At the paper's cold efficiency (1.25%), that cold heat takes 12 MW of electric fridge power during the dock. Averaged over the whole cycle it is 1.2 MW.
  - A 15-minute dock cuts the net to 174 MW (A, as printed).
- **The journal version** raises the magnet's cold heat load by 2 kW per plant and lowers B's printed net to 74.4 MW. Our nets move with it (208.5 and 74.0 MW, both still within 2 MW of print). The confinement-time numbers do not change at all, so the mismatch stands in the published version.

**Helion (pulsed FRC, D–³He).** Nicolas Table 1 compares a charged-power calculation at 20 T with readings of Kirtley & Milroy Fig. 15. The graph includes neutrons. Nicolas assumes 20 T for that graph.
- **Rate gap.** We recomputed with the lab's standard reaction rates for Nicolas's stated mix and pressure. Our numbers sit below both columns, much closer to Nicolas.
  - At 50 keV we land 22% under his value.
  - At 10 keV we land 28% under his value.
  - Nicolas’s all-product graph readings are 5 to 11 times ours.
- **Fixed-state clocks.** At 50/5 keV the initial electron energy divided by ion-to-electron exchange power gives 58 μs (52 μs at lnΛ 15). Our approximate confinement threshold from Nicolas Eq. 28 is 18.5 ms at 20 T, neglecting bremsstrahlung.
  - These are frozen snapshots of a plasma state, not a pulse simulation.
- **Bank recovery.** The recovery fraction r is the share of the magnet bank's energy returned each pulse.
  - To break even with fusion giving back 1% of the bank energy (at 60% conversion), 99.4% must come back.
  - To make 50 MW net from a 50 MJ bank at 10 Hz, more than 100% must come back unless fusion returns at least 17% of the bank energy each pulse.
  - At a 95% recovery, it must return 25%.

## OpenStar (row 1)

**Inputs.** Every input is parsed by its row label, from the v1 extract (lines below) and, for the journal, from the raw table pages; the JSON records each line number:

| Inputs | Source | Extract lines |
|---|---|---|
| ηth 0.4, ηaux 0.7, ηcryo 0.0125, tdock 5 min | table 2 | 1435–1443 |
| fr 0.1 | table 3 | 1523 |
| Pnet, Paux, fd | table 5 | 1611–1614 |
| Pbrem, Up, τe | table 6 | 1719–1723 |
| tfloat | table 7 | 1832 |
| Pns, fb | table 8 | 2175–2176 |
| all power flows | table 9 | 2354–2382 |
| inner (good-curvature) deposition of 15% | text | 2329 |

**Formulas.**
- Eq. 9: τe = Up / (fsh fα Pfus + Paux − Prad), with Prad = Pbrem + fgcr fα Pfus.
- Eq. 20: Pnet = fd [ηth Pth − Paux/ηaux − Pcm/ηcryo].
- Eq. 21: fd = tfloat / (tfloat + tdock).

The table 9 plasma rows close to 0.00 MW for both plants (113 + 20.0 + 44.5 − 41.5 − 136 = 0).

| Check | Published v1 | Ours v1 | Published journal | Ours journal | Gate | Result (both) |
|---|---|---|---|---|---|---|
| Duty A / B (Eq. 21) | 90.1 / 90.2% | 90.10 / 90.22% | 90.1 / 90.2% | 90.10 / 90.22% | 0.3 point | PASS |
| Net A (Eq. 20) | 208 MWe | 208.59 | 208 MWe | 208.45 | 2 MWe | PASS |
| Net B (Eq. 20) | 74.5 MWe | 74.18 | 74.4 MWe | 74.04 | 2 MWe | PASS |
| Cryogenic electric A / B | 1.31 / 0.798 MW | 1.312 / 0.798 | 1.47 / 0.96 MW | 1.472 / 0.960 | n/a | agrees |
| Thermal A / B (first wall + shield) | 741 / 264 MW | 740.76 / 263.65 | same | same | n/a | agrees |
| τe A, Eq. 9 on table 9 (543 MJ / 136 MW) | 3.5 s | 3.993 s (+14.1%) | 3.5 s | 3.993 s (+14.1%) | 2% | FAIL |
| τe B, Eq. 9 on table 9 (263 MJ / 46.5 MW) | 5.9 s | 5.656 s (−4.1%) | 5.9 s | 5.656 s (−4.1%) | 2% | FAIL |

The cross-check fails in opposite directions for the two plants, in both versions. The convention enumeration, required loss power, stored energy and inner-deposition share below are identical for the journal, because none of their inputs changed.

**Journal against v1, every parsed input and the defining text.** The journal layout extract garbles tables 2, 6 and 7 and shifts the table 9 plasma values by a line, so the journal values are read from the PDF pages re-extracted with `pdftotext -raw` ([raw table pages](../notes/Simpson_2026_FED230_115864_tables_raw.txt), pages 13–16, 19, 21); the layout-extract line is given alongside.

| Item | v1 (line) | Journal (raw line / layout-extract line) |
|---|---|---|
| Shield conduction heating Pκ,cryo, table 2 | 1 kW (1442) | 3 kW (131 / 864) |
| Core magnet heat load, table 9 | 16.4 / 9.97 kW (2371) | 18.4 / 12.0 kW (823 / 1513); its "Conductive heating" row 1 → 3 kW |
| Cryogenic cooling, table 9 | −1.31 / −0.798 MW (2380) | −1.47 / −0.96 MW (832 / 1528) |
| Net electric B, tables 5 and 9 | 74.5 MWe (1611, 2382) | 74.4 MWe (415 / 1070, 834 / 1530) |
| fd name, table 5 and Eq. 20 text | "Core magnet duty cycle" (1614, 1475) | "Plasma duty cycle" (raw 421 / 1076); same value 90.1 / 90.2% |
| Eq. 21 paragraph | "short docked times of tdock = 5 min." | adds "as described in Section 2.2.7" |
| Results paragraph (v1 1699–1702: Up = 543 MJ, Eq. 9 gives 3.5 s, B 5.9 s) | — | unchanged (extract 1110–1113); adds a following sentence that A's confinement time is "very similar to that of ITER" and "about five times larger than ARC" |
| Section 2.1.5, energy confinement time (v1 367–399) | — | unchanged apart from an added citation [40] (word diff) |
| Eqs 9–11 and their text, Eqs 20–24 | — | unchanged in form (Greek symbols are lost in the journal extract; term by term the same) |
| Every other input the mode parses (tables 2, 3, 5, 6, 7, 8, 9) and the other table 2 and 3 rows | — | unchanged |

The journal keeps the float times of 45.5 and 46.1 min while raising the cold load by 12% (A) and 20% (B). Neither version prints which reservoir limits the float, so we keep the printed float time and do not test this further.

**What would make the printed times come out:**
- **Loss power.** A needs 155.1 MW in place of 136; B needs 44.6 MW in place of 46.5.
- **Stored energy at the table 9 loss.** A needs 476 MJ (−12.3%); B needs 274 MJ (+4.3%).
- **Inner-deposition share fgcr.** Both editions use 15% in good curvature after prompt loss for both plants. In our sensitivity the deposited alpha power is re-split, so the good-curvature radiation term moves with it. Matching the printed times this way gives fgcr = 0.006 for A and 0.19 for B.

**Conventions.** The enumeration varies five things:
- bad-curvature alpha in or out;
- good-curvature alpha in or out;
- heater power as none, plasma, × ηaux, or wall-plug (÷ ηaux);
- bremsstrahlung subtracted or not;
- good-curvature alpha subtracted as radiation or not.

That gives 64 combinations (four binary switches and four heater treatments). Six reproduce A within 2%, one reproduces B within 2%, and **none reproduces both**.

| Convention | τ A (s) | τ B (s) |
|---|---|---|
| Eq. 9 on table 9 | 3.993 | 5.656 |
| Good-curvature radiation dropped (Prad = Pbrem) | 3.481 | 4.907 |
| Heater wall-plug power (63.6 / 22.6 MW) in place of plasma power | 3.501 | 4.934 |
| Bad-curvature alpha only, heater × ηaux, good-curvature alpha subtracted, no bremsstrahlung | 4.374 | 5.956 |
| No auxiliary heating | 5.934 | 8.567 |
| Auxiliary × ηaux | 4.427 | 6.298 |
| Printed | 3.5 | 5.9 |

Two plain readings each hit A's 3.5 s: drop the good-curvature radiation, or use the heater's wall-plug power. Both readings put B at 4.9 s, 17% below the printed 5.9. The only reading that hits B is not a natural one, and it misses A by 25%. B's printed time is close to fgcr = 0.20 (5.958 s, +1%), and A's is close to fgcr = 0. These are lab sensitivities. Both editions specify the same 15% share after prompt loss.

**Holding the printed times.**
- **A at 3.5 s.** The plasma needs 19.14 MW of extra heating (27.35 MW at the wall), so Q falls from 15 to 10.5.
- **B at 5.9 s.** The heating could be cut by 1.92 MW.

The extra heat leaves the plasma by conduction to the first wall. The paper's table books conducted heat into Pth, so 100% recovery is the paper-consistent case.

| Dock (min) | Duty A | Net A as printed | A held, 0% recovery | A held, 100% recovery | Duty B | Net B as printed | B held, 100% recovery |
|---|---|---|---|---|---|---|---|
| 5 | 0.9010 | 208.6 | 184.0 | 190.9 | 0.9022 | 74.2 | 76.0 |
| 10 | 0.8198 | 189.8 | 167.4 | 173.7 | 0.8217 | 67.6 | 69.2 |
| 15 | 0.7521 | 174.1 | 153.6 | 159.3 | 0.7545 | 62.0 | 63.5 |

All nets are MWe.

With the journal's cold load every net in this table moves down by 0.12–0.14 MWe: A held at 3.5 s nets 183.81 (0% recovery) to 190.71 MWe (100%) at a 5-minute dock, and 153.4 to 159.2 MWe at 15 minutes; B as printed gives 74.04, 67.44 and 61.92 MWe.

**Dock service.** Heat is stored on board during the flight and removed during the dock.

| Plant | Hot store | Cold store | Hot rate at 5 / 10 / 15 min | Paper's 10%-of-Pns rule | Cold rate at 5 min | Fridge electric during the dock | Fridge electric, cycle average |
|---|---|---|---|---|---|---|---|
| A | 7.76 MW × 45.5 min = 21.2 GJ | 16.4 kW × 45.5 min = 44.8 MJ | 70.6 / 35.3 / 23.5 MW | 81.9 MW | 149 kW | 11.9 MWe | 1.18 MWe |
| B | 7.33 GJ | 27.6 MJ | 24.4 / 12.2 / 8.1 MW | 27.7 MW | 92 kW | 7.4 MWe | 0.72 MWe |

Eq. 20 charges the fridge as the cycle average. That holds only if a cold store or the fridge runs through the flight; a fridge sized to the dock alone is about 10 times larger.

With the journal's cold load (18.4 / 12.0 kW) the cold store per flight is 50.2 / 33.2 MJ, the cold rate over a 5-minute dock is 167 / 111 kW, and the fridge draws 13.4 / 8.9 MWe during the dock or 1.33 / 0.87 MWe as a cycle average.

**Sensitivity to the 15% inner deposition.**

| fgcr | 0 | 0.10 | 0.15 | 0.20 | 0.30 |
|---|---|---|---|---|---|
| τe A (s) | 3.481 | 3.805 | 3.991 | 4.196 | 4.677 |
| τe B (s) | 4.907 | 5.382 | 5.655 | 5.958 | 6.673 |
| Black-body load on the A shield (MW) | 86.5 | 89.1 | 90.4 | 91.7 | 94.3 |

Over the whole range, tile temperature changes by −1.1% to +1.0% (scaling as P^¼). Radiation reaching the shield is taken as 19.4% of Prad, which is 8.05/41.5 from table 9. The confinement requirement is the sensitive quantity here, not the tiles.

## Helion (row 2): fixed-state slices, not a pulse result

**Plasma state.**
- 20 T, ⟨β⟩ = 1, equal D and ³He, nD = n³He = n, ne = 3n, Zeff = 5/3.
- Pressure: n = B²/[2μ0 (2Ti + 3Te)].
- Reaction rates and radiation come from [zero_d_advanced_fuels](../scripts/zero_d_advanced_fuels.py), the T-133 module, and are imported unchanged.
- Charged power: n²[18.3⟨σv⟩D3He + (4.03⟨σv⟩DDp + 0.82⟨σv⟩DDn)/2] MeV, with D–D neutrons excluded.

**Gates.**

| Gate | Requirement | Result | Verdict |
|---|---|---|---|
| Bosch–Hale against published points (10/30/50 keV, D³He, DDp, DDn) | 1% | worst 2.0×10⁻⁴ | PASS |
| Depletion ODE against T-240 `burn` (D–T, 10²¹ m⁻³, 20 keV, 2 ms) | 1% | 4.6×10⁻¹⁴ | PASS |
| Exchange: T-228 SI form (D–³He mixture) against NRL cgs, every Te < Ti grid point | 2% | −1.2% to −1.4% | PASS |
| Bank cycle closure | 10⁻⁶ of D | 1.5×10⁻¹⁶ | PASS |

**Grid** (charged and bremsstrahlung in GW/m³; bremsstrahlung uses the relativistic Putvinski fit; clock = electron energy / ion→electron exchange at NRL lnΛ; τ from eq. 28 at 20 T):

| Ti (keV) | Te/Ti | n (10²¹ m⁻³) | Charged | Bremsstrahlung | Ratio | Exchange clock | τ (eq. 28) |
|---|---|---|---|---|---|---|---|
| 10 | 0.1 | 43.2 | 1.58 | 15.0 | 0.105 | 1.3 μs | 18.5 ms |
| 10 | 0.3 | 34.3 | 1.00 | 16.5 | 0.060 | 28 μs | 29.4 ms |
| 10 | 1 | 19.9 | 0.34 | 10.4 | 0.032 | n/a | 87.5 ms |
| 30 | 0.1 | 14.4 | 8.67 | 2.91 | 2.98 | 17 μs | 18.5 ms |
| 30 | 0.3 | 11.4 | 5.45 | 3.24 | 1.68 | 0.39 ms | 29.4 ms |
| 30 | 1 | 6.62 | 1.83 | 2.16 | 0.85 | n/a | 87.5 ms |
| 50 | 0.1 | 8.64 | 12.44 | 1.36 | 9.13 | 58 μs (52 μs at lnΛ 15) | 18.5 ms |
| 50 | 0.3 | 6.85 | 7.83 | 1.54 | 5.08 | 1.3 ms | 29.4 ms |
| 50 | 1 | 3.97 | 2.63 | 1.09 | 2.41 | n/a | 87.5 ms |
| 70 | 0.1 | 6.17 | 12.33 | 0.83 | 14.9 | 0.13 ms | 18.5 ms |
| 70 | 0.3 | 4.89 | 7.76 | 0.95 | 8.15 | 3.0 ms | 29.4 ms |
| 70 | 1 | 2.84 | 2.61 | 0.72 | 3.63 | n/a | 87.5 ms |

**Nicolas Table 1 entries** (⟨β⟩ 1, Te/Ti 0.1, 20 T). An entry counts as a match within 25%, and "neither" is reported if neither column is within 25%. The numerical comparison uses different fusion numerators. Nicolas assumes 20 T for Fig. 15:

| Entry | Kirtley & Milroy Fig. 15 via Nicolas (all products) | Nicolas (charged) | Ours (charged) | Ours vs K&M | Ours vs Nicolas | Match |
|---|---|---|---|---|---|---|
| Fusion, 10 keV | 8.0 | 2.2 | 1.58 | −80% | −28% | neither |
| Fusion, 50 keV | 140 | 16 | 12.44 | −91% | −22% | Nicolas |
| Bremsstrahlung, 10 keV | 12 | 12 | 15.0 (Putvinski) / 14.9 (non-relativistic) | +25.3% / +24.5% | +25.3% / +24.5% | neither on the default model (non-discriminating: both columns print 12) |

All values are GW/m³.

**Reading variants** (fusion at 10 and 50 keV; bremsstrahlung at 10 keV; all GW/m³):
- **Te left out of the pressure:** 2.10 and 16.46 match Nicolas within 5% and 3%, but bremsstrahlung goes to 19.9 (+66%).
- **D–D without the ½:** 2.01 and 12.7.
- **D–D neutron added:** 1.81 and 12.6.
- **⟨β⟩ = 0.875:** 1.21 and 9.5, with bremsstrahlung at 11.5 (−4%).

No single variant reproduces all three Nicolas entries. A density-free check confirms this. Fusion power over bremsstrahlung at 10/1 keV does not depend on density, and it is:

| Source | Fusion (charged unless specified) / bremsstrahlung |
|---|---|
| Ours | 0.105 |
| Nicolas | 0.183 |
| Kirtley & Milroy Fig. 15 via Nicolas (all products) | 0.667 |

Nicolas's own eq. 18 (8.0×10⁻³⁶ n² √Te[keV]) at our state gives 14.9 GW/m³, agreeing with our non-relativistic model to −0.1%. His table bremsstrahlung therefore implies a density 0.897 times ours. At that density his fusion entry is 1.73 times our rate at 10 keV and 1.60 times at 50 keV. **The remaining disagreement is in the reactivity or power bookkeeping, not the pressure.** We do not attribute a cause.

**Bank recovery.** The required recovery is r = 1 + b + Ptarget/(νD) − ηf q, with D = 50 MJ and ν = 10 Hz, so Ptarget/(νD) = 0.1 at 50 MWe. The table is at b = 0; b = 0.01 adds 0.01 to every entry.

| Ptarget | ηf | q 0.01 | q 0.05 | q 0.10 | q 0.25 |
|---|---|---|---|---|---|
| 0 | 0.4 | 0.996 | 0.980 | 0.960 | 0.900 |
| 0 | 0.6 | 0.994 | 0.970 | 0.940 | 0.850 |
| 0 | 0.8 | 0.992 | 0.960 | 0.920 | 0.800 |
| 50 MWe | 0.4 | 1.096 | 1.080 | 1.060 | 1.000 |
| 50 MWe | 0.6 | 1.094 | 1.070 | 1.040 | 0.950 |
| 50 MWe | 0.8 | 1.092 | 1.060 | 1.020 | 0.900 |

- At r = 0.95 and ηf = 0.6, break-even needs q ≥ 0.083, and 50 MWe needs q ≥ 0.25.
- Any r above 1 is impossible.
- Making 50 MWe at all needs q ≥ (0.1 + b)/ηf, which is 0.167 at ηf = 0.6.

## Forecasts (chair, D45, sealed in the planned row)

| Forecast | Odds | Outcome | Score |
|---|---|---|---|
| (a) Eq. 9 on table 9: A 3.95–4.05 s, B 5.6–5.7 s | 90% | 3.993 s, 5.656 s | HIT |
| (b) No single stated convention reconciles A and B within 2% | 65% | 0 of 64 (6 hit A, 1 hits B) | HIT |
| (c) A held to 3.5 s nets 184–192 MWe | 65% | v1: 183.95 (0% recovery) to 190.85 (100%, the paper's own bookkeeping); journal: 183.81 to 190.71 | HIT, edge: the no-recovery bound is 0.05 (v1) or 0.19 MWe (journal) under the floor |
| (d) Helion 50 keV charged power 12–21 GW/m³, Nicolas's side | 70% | 12.44, −22% from Nicolas, −91% from K&M | HIT |
| (e) 10 keV point within 25% of 2.2 | 65% | 1.58 (−28%) | MISS, one line in [forecast calibration](../notes/forecast_calibration.md) |

The desk's row 1 forecast (70% the mismatch persists, 20% resolved by another published convention or version, 10% insufficient detail) scores on the persists branch: the journal version leaves every Eq. 9 input and the printed times unchanged, and no convention resolves it. On row 2, the desk's "75% closer to Nicolas within tolerance" holds at 50 keV but not at 10 keV.

## Status

- **VERIFIED:** duty, net and thermal bookkeeping reproduce the v1 and journal tables; v1 results are bit for bit those of the first run (only the recorded line numbers were corrected, see the lab row). The Eq. 9 mismatch is robust to every convention enumerated. The Bosch–Hale, T-240 and exchange gates pass.
- **PRELIMINARY:**
  - Helion slices are fixed states at ⟨β⟩ 1 with no profile or pulse history.
  - Exchange uses the NRL Coulomb logarithm, with lnΛ 15 alongside.
  - The dock service assumes all shield and magnet heat is stored over the flight and removed during the dock.
