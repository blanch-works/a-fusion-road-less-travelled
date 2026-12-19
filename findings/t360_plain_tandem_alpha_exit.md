# T-360: alpha waves and first contact on the plain tandem (the three T-350 rows)

**Verdict.** On all three plain-tandem rows the steady alpha waves grow and pay for their own leakage. Giving every alpha that touches a funded line a perfect exit clears the **0.70** ash mark by a wide margin: 0.83 (P), 0.92 (S) and 0.88 (F) at base width, against a collision-only fast loss of 0.23–0.27.

For the sampled spectrum, no row clears seat B's strict mark (**0.94 on P, 0.998 on S and F**) at base or doubled width. On the funded lines alone, the stress-free bounds are 0.912, 0.9978 and 0.956. The sidelobe stress variant would carry all three over, but on these rows it saturates: kicks of 1–2 × 10⁵ keV mark almost the whole grid as contact. I read it as outside its model, not as evidence.

Seat B's wave mark passes on every row. Electron-absorbed lines reach a gain-10 length of 38–41 m, but no root reaches γ ≥ 1e-3 Ω_α; the largest is 2.5e-4. On S and F the fastest lines are damped under the alternative electron model (`cutoff_c`), so their growth depends on how hot electrons are treated.

**Scope.** This is a first-contact screen, not a transport result. Each alpha that reaches contact is counted as leaving, and the scores are upper bounds within that model. Nothing beyond spec §2.2 was built.

## Hosts and inputs

| Row | T-350 archive row | T_e (keV) | eΦ_i (keV), archive | Plug | Fast-alpha pressure (MPa) | Mean energy (MeV), loss-cone grid / isotropic | Alpha fraction: mine / seat B / used |
|---|---|---|---|---|---|---|---|
| P | `R20_coincident`, κ 0 | 41.757 | 80.35 | ratio 20 (plug at the choke) | 0.2023 | 1.693 / 1.677 | 2.24% / 2.3% / 2.3% |
| S | `R20_separated`, κ 0.5 | 88.613 | 136.82 | ratio 3.07 | 0.3650 | 1.911 / 1.886 | 3.58% / 3.6% / 3.6% |
| F | `R20_separated`, κ 1 | 95.358 | 134.88 | ratio 3.07 | 0.3812 | 1.929 / 1.902 | 3.70% / 3.7% / 3.7% |

- **Pressure.** The fast-alpha pressure is T-350's proxy, `t350_plant_ledger` lines 172–173. Inverting the stored β_c gives the same value to within 1e-6.
- **Fraction.** n_α/n0 = 1.5 p / ⟨E⟩. My values agree with seat B's within 3%, so seat B's are used. The chair's 3.6% check on S (0.365 MPa at 1.89 MeV) is reproduced: 0.3650 MPa at 1.886 MeV gives 3.62%.
- **Common host.** All rows use 1.25 T, n0 5e19, T_i 30 keV, and D and T each at (1 − 2f)/2 n0.
- **Alpha distribution.** Steady slowing-down with the R 20 loss cone, plus the Brysk birth edge (T-356 `grid_dist`).
- **Archive checks.** The chair's eΦ_i of 80.3 / 137 / 135 keV and T_e of 41.76 / 88.61 / 95.36 keV match the archive.
- **Geometry correction.** Row P is the coincident host in T-350, with its plug at the choke (r_p 20), not 3.07. I ran P on its archive geometry and also, as a labelled variant, with the brief's 3.07.

## Step 1: waves (T-356 extension, mode `t360`)

**Gates:**
- Qin–Fisch and the cold limit pass.
- The Maxwellian (T_i alphas) and filled-cone (isotropic slowing-down) controls give 0 growing roots in all 24 control units.
- 36 units ran in 327 CPU s against the 900 s cap, with none skipped.

**Counts.** Growing roots per row at n = 1–4 are 4/1/4/1 on P and 3/1/4/1 on S and F. All are kinetic and alpha-driven, with σ ≤ 2e-18 and closure ≤ 2e-12. The largest closure over all roots (2–3) belongs to strongly damped roots, which are not used.

**Mode table**, every growing line:
- **Units:** γ in units of Ω_α; k⊥ρ_D; k∥ in m⁻¹; K_r is the resonant parallel energy (MeV); 2γ and ν_out in s⁻¹; group speeds in km/s.
- **"Funded"** means 2γ > ν_out = \|v⊥g\|/a + \|v∥g\|/(3L/8), with a = 1.644 m and L = 300 m. An unfunded line shows its required radial return instead; a value above 1 means it needs axial return as well.
- **γ cutoff_c** is the root re-solved with the non-relativistic electron Landau term and a cut-off at c, instead of the default hot-electron correction.

| Row | n, w | γ | k⊥ρ_D | k∥ | K_r | η_e (η_DT) | \|v⊥g\| / \|v∥g\| | Gain-10 (m) | 2γ / ν_out | Funded | γ cutoff_c |
|---|---|---|---|---|---|---|---|---|---|---|---|
| P | 3, 3.05845 | 2.05e-4 | 10 | 0.678 | 0.560 | 0.13 (0.87) | 13 / 489 | 45.5 | 24,755 / 12,108 | **yes** | 1.71e-4 |
| P | 3, 3.09375 | 1.60e-4 | 6.8 | 0.678 | 1.441 | 1.00 | 28 / 314 | 37.6 | 19,314 / 19,694 | return 0.022 | 1.16e-4 |
| P | 3, 3.05645 | 7.3e-5 | 10 | 0.339 | 2.089 | 1.00 | 13 / 223 | 58.3 | 8,831 / 10,013 | return 0.15 | 7.3e-5 |
| P | 4, 4.16400 | 6.6e-5 | 10 | 0.904 | 2.480 | 1.00 | 33 / 305 | 89 | 7,921 / 22,619 | return 0.74 | −1.3e-5 |
| P | 1, 1.01962 | 6.0e-5 | 10 | 0.226 | 0.568 | 0.14 (0.86) | 4 / 527 | 169 | 7,202 / 7,335 | return 0.05 | 4.8e-5 |
| P | five weaker lines (n 1, 1, 2, 3, 1) | 4.6e-5 to 1.1e-6 | | | 1.5–3.9 | 1.00 | | 124–4,141 | | return 0.64–1.14 | |
| S | 3, 3.06106 | 2.54e-4 | 10 | 0.678 | 0.611 | 0.9994 | 13 / 633 | 47.5 | 30,657 / 13,617 | **yes** | −7.5e-5 |
| S | 3, 3.09726 | 2.45e-4 | 6.8 | 0.678 | 1.551 | 1.00 | 28 / 522 | 40.8 | 29,543 / 21,902 | **yes** | −2.2e-4 |
| S | 3, 3.05873 | 1.29e-4 | 10 | 0.339 | 2.262 | 1.00 | 13 / 255 | 37.7 | 15,592 / 10,474 | **yes** | 1.29e-4 |
| S | 4, 4.17096 | 1.00e-4 | 10 | 0.904 | 2.695 | 1.00 | 34 / 641 | 123 | 12,049 / 26,311 | return 0.69 | −7.7e-4 |
| S | 1, 1.03323 | 7.4e-5 | 6.8 | 0.226 | 1.629 | 1.00 | 10 / 620 | 160 | 8,912 / 11,727 | return 0.45 | −1.0e-4 |
| S | 1, 1.02053 | 7.3e-5 | 10 | 0.226 | 0.622 | 0.9994 | 5 / 671 | 176 | 8,781 / 8,707 | **yes** | −4.3e-5 |
| S | three weaker lines (n 2, 1, 3) | 4.4e-5 to 1.7e-5 | | | 2.3–3.6 | 1.00 or none | | 127–367 | | return 0.07–1.07 | |
| F | 3, 3.06135 | 2.47e-4 | 10 | 0.678 | 0.617 | 0.9997 | 13 / 618 | 47.8 | 29,763 / 13,514 | **yes** | −1.2e-4 |
| F | 3, 3.09765 | 2.42e-4 | 6.8 | 0.678 | 1.563 | 1.00 | 28 / 507 | 40.2 | 29,125 / 21,811 | **yes** | −2.8e-4 |
| F | 3, 3.05898 | 1.34e-4 | 10 | 0.339 | 2.281 | 1.00 | 14 / 258 | 36.8 | 16,135 / 10,517 | **yes** | 1.34e-4 |
| F | 4, 4.17174 | 9.3e-5 | 10 | 0.904 | 2.720 | 1.00 | 34 / 636 | 131 | 11,181 / 26,343 | return 0.73 | −8.8e-4 |
| F | five weaker lines (n 1, 1, 1, 2, 3) | 7.3e-5 to 1.2e-5 | | | 0.6–3.7 | 1.00 or 0 (DT 1.0) | | 124–521 | | return 0.02–1.10 | |

**What the mode table shows:**
- **Above the harmonic.** Every line sits just above its harmonic: ε = 1 − w/n runs from −0.019 to −0.051. A resonant alpha therefore loses a little K∥ along with most of its K⊥. T-356's 3 T B3 lines sat below the harmonic.
- **Grid edge.** The fastest lines sit at k⊥ρ_D = 10, the top of T-356's k⊥ grid, as on the 3 T host. Growth beyond the grid is unexplored.
- **Fuel-absorbed lines on P.** The fastest line on P and P's only funded line are fuel-absorbed: η_DT 0.87, with an absorption rate of only 4 s⁻¹. That line is convective rather than an electron heater.

**Seat B's wave marks, applied per row.** The test is an electron-absorbed root (η_e ≥ 0.75) with a gain-10 length ≤ 50 m or γ ≥ 1e-3.
- **P passes:** n3 3.09375, 37.6 m.
- **S passes:** 3.09726 at 40.8 m and 3.05873 at 37.7 m.
- **F passes:** 3.09765 at 40.2 m and 3.05898 at 36.8 m.
- **Kill rule:** no row meets it. All passes come from the length test; the γ test is not met anywhere (max 2.54e-4).

**Electron model.** The run uses `juttner_1d`, T-356's hot-electron correction, as the primary model. Under `cutoff_c`:
- On S and F every line turns damped except the k∥ 0.339 n = 3 line and the k∥ 0.113 n = 1 line, whose growth is unchanged.
- On P (T_e 42 keV) the two fastest lines keep 70–85% of their growth.

At T_e ≈ 90 keV, then, the funded spectrum on S and F rests on the electron Landau model.

## Step 2: first contact (T-358 driver, mode `t360`)

**Set-up:**
- **Orders.** 0a–0d per row:
  - 0a rereads the archive and recovers each eigenvector: 28 of 28 lines valid, shares within 0.01, C* refinement ≤ 0.3%.
  - The screens use the funded lines alone, and all lines of the row (the perfect-retention boundary).
- **Geometry.** B 1.25 T, a 1.644 m, L 300 m. L sets both the packet length and the transit width.
- **Slowing time.** The no-loss slowing time (T_SLOW) is T-297's 2.30 s scaled by the deterministic slowing integral: 3.07 / 5.04 / 5.24 s.
- **Collisions.** T-297 `triples_te` at each row's T_e, with D and T at 0.5 − f.
- **Mask.** W ≥ max[20 K⊥, r_p K⊥ + 2eΦ_i].
- **Score.** The share of births leaving axially before the 45 keV handoff.
- **Heat side.** The share of birth energy carried out by the leavers, as a range:
  - Upper: a contact leaves with its whole energy.
  - Lower: K⊥ is drained at fixed K∥ to the escape boundary, with at least 2eΦ_i.

**Exit share, 320² (160² first-contact checks within 0.002, P collision-only 0.220 → 0.226):**

| Row | Contact off (collision-only fast loss) | Funded: base / double / stress | All lines: base / double / stress | Funded bound, no stress / with stress | Clears 0.70 | Clears strict mark (P 0.94, S/F 0.998), no stress / with stress |
|---|---|---|---|---|---|---|
| P (r_p 20, archive) | 0.226 (160²: 0.220) | 0.832 / 0.891 / 0.975 | 0.879 / 0.953 / 0.998 | 0.912 / 0.997 | yes, base 0.832 − 0.022 | no / yes |
| P (brief's r_p 3.07) | 0.271 | 0.837 / 0.893 / 0.975 | 0.882 / 0.953 / 0.998 | 0.915 / 0.997 | yes | no / yes |
| S | 0.265 | 0.920 / 0.977 / 0.99993 | 0.920 / 0.977 / 0.99997 | **0.9978** / 1.02 | yes | no (short by 0.0002) / yes |
| F | 0.269 | 0.883 / 0.934 / 0.9965 | 0.922 / 0.978 / 0.99998 | 0.956 / 1.02 | yes | no / yes |

- **Required returns.** Funded lines per row are 1 (P), 4 (S) and 3 (F). Unfunded lines need radial return of 0.02–1.14; one (P) or two (S, F) per row need more than 1.
- **All-lines (perfect retention) no-stress bounds.** P 0.974 and F 0.9986 would clear their strict marks; S 0.9978 would not.
- **Against the helium requirement (T-362).** The share of all births that must exit before 45 keV at the ash cap is 0.929608 (P), 0.997344 (S) and 0.996995 (F). The S no-stress bound of 0.9978 is above its requirement by about 0.00045 with the 0.02 allowance and largest grid shift across variants, so the 0.998 strict mark does not exclude S on helium grounds; seat B's 0.998 is the stricter of the two. The crossing depends on pooling grid shifts. This is a padded upper bound, not a demonstrated exit: the funded base and doubled-width shares (0.920 / 0.977 on S) miss on every row. A 15% longer helium lifetime on S would put the requirement back near 0.9977.

**Heat side.** Share of alpha birth energy leaving with the fast exits, funded-only, at 320²:

| Row | Contact off | Base: lower to upper | Double | Stress |
|---|---|---|---|---|
| P | 0.097 | 0.21 to 0.58 | 0.24 to 0.68 | 0.36 to 0.91 |
| S | 0.126 | 0.37 to 0.86 | 0.36 to 0.92 | 0.38 to 0.99 |
| F | 0.128 | 0.37 to 0.82 | 0.37 to 0.87 | 0.38 to 0.96 |

With collisions alone the alphas give 87–90% of their birth energy to the plasma. Once contact opens the exit they give 14–79%, depending on whether the drained K⊥ stays in the plasma (the lower column) or leaves with the alpha (the upper column).

The drained K⊥ goes to the wave. That wave is electron-absorbed on S and F, but on P its only funded line deposits on fuel ions. On rows where the electrons are already short of heat, this energy is the price of the fast exit.

## Readings and limits

1. **Perfect exit at contact.** This is the same upper-bound model as T-358: contact ends the alpha's career as a leaver. No walker, no trapping or phase physics, and no wave saturation are modelled. The 0.70 result is a first-contact pass, not a demonstrated exit.
2. **Sidelobe stress saturates on these rows.** At the κ = 3.2 trapping cap (my hand estimate for S's fastest line is about 20 kV/m), over L = 300 m and a 5 s slowing time, the √N random-phase kick reaches 1.2–2.3 × 10⁵ keV, and kick cells cover 45–70% of the grid. The weak random-phase map behind the stress is invalid there, and I give no weight to the "with stress" columns.
3. **Electron model.** S and F's fastest funded lines turn damped under `cutoff_c` (see step 1). The hot-electron correction is the better-founded model, but the S and F result needs an independent check of electron Landau damping at 90 keV before anything is built on it.
4. **Plug ratio barely matters for alphas.** Moving P's plug from ratio 20 to 3.07 changes:
   - the collision-only exit by +0.045 (0.226 → 0.271);
   - the funded first-contact exit by +0.005.
   For MeV alphas the 20 K⊥ choke face sets the exit.
5. **Time scale.** At 1.25 T and L 300 m the slowing time is 3–5 s and axial leakage is 5× slower than at L 60 m. Most lines therefore fund themselves, the opposite of T-358's 3 T host, where only one line did.
6. **Interpretations I made:**
   - The brief's "0.94 on P and 0.998 on S and F" are applied to the same bound arithmetic as T-358 (largest variant + 160→320 shift + 0.02). They are also reported without the stress variant.
   - The packet fills the 300 m cell, so the birth half-packet stress applies to every birth.
   - T_SLOW is scaled from T-297's 2.30 s by the deterministic integral, not rerun stochastically.

## Forecast (chair, D45) and compute

| Forecast | P | Result | Score |
|---|---|---|---|
| At least one line funds itself on every row | 70% | P 1, S 4, F 3 | HIT |
| Funded-only bound clears 0.70 on at least one row | 45% | all three, at base width already | MISS |
| Funded-only bound clears 0.94 on P | 10% | 0.997 with the stress variant (saturated); 0.912 without | MISS on the stated bound |
| Fastest growing root at 3.6% is electron-absorbed (≥ 0.75) | 60% | S n3 3.06106, η_e 0.9994 | HIT |

- **Step 1:** 327 CPU s (cap 900).
- **Step 2:** 121 CPU s, run twice (cap 480). The first run's JSON lost the funded-line list to a key clash; the rerun from fixed code gave the same scores. Total 243 CPU s.
- **Tests:** 2.6 s per run.
- **GPU:** none.

Code:
- [`scripts/t356_alpha_waves.py`](../scripts/t356_alpha_waves.py), mode `t360`;
- [`scripts/t358_first_contact.py`](../scripts/t358_first_contact.py), mode `t360`;
- [`tests/test_t360_plain_tandem.py`](../tests/test_t360_plain_tandem.py).

Data:
- [`t360_plain_tandem_alpha_exit.json`](t360_plain_tandem_alpha_exit.json), which holds step 2 and the step 1 summary;
- the full wave archive, `t360_waves_full.json`.
