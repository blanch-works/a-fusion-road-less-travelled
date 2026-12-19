# T-301 · The two-temperature budget with the measured profile pump, the pump ceilings and the desk's stressed ledger

**Status: PRELIMINARY.**
- The pump is T-298's, which is itself PRELIMINARY: its kernel has not been reviewed by the Astra desk, gate 6 is unresolved at 2%, and the bath holds fuel only.
- Everything else inherits T-296: ions at 30 keV, plug and dip fixed in kV, the T-290 / T-295 budget.
- The stressed ledger's extra lines are the desk's assumptions (notes/t299_veto.md §6), not measurements.

Data: [t301_budget.json](t301_budget.json). Script: [t301_budget.py](../scripts/t301_budget.py) (imports the sealed `t296_species` and uses its solver unchanged). Tests: [test_t301_budget.py](../tests/test_t301_budget.py).

## Plain words

Every budget so far used one flat fuel-pump rate: 0.0763 s⁻¹ at 5 T. T-298 measured the pump on the resolved end-cell profile. It found 0.0843 (S flare, 4.1 m), 0.1209 (M, 6 m) and 0.2203 s⁻¹ (Lg, 11 m) at 5 T, scaling with the central field. A faster pump costs twice:
- more fuel ions leave hot;
- a larger end current drags more electrons out.

Here T-296's species-resolved budget is re-scored with those rates.

- **The S flare costs little.** It is only 10% above the flat rate. With the low-field electron drop and helium at 45 keV, it leaves **+172 MW after the 40 MW at 5 T, +242 at 4 T, and the full +260 at 3 T and 2.5 T**.
- **The M flare costs a lot at high field.** Its rate is 58% above flat. It leaves **+85 MW at 5 T, +167 at 4 T, +254 at 3 T and +260 at 2.5 T**. The electron balance then closes colder (18.6 keV at 5 T, 23.2 at 3 T), and the ions take the remaining heat.
- **The Lg flare fails at 5 T and 4 T** (−129 and −16 MW). It leaves +105 at 3 T.

**How much pump a field can carry.** Measured in that field's own units, the pump rate a field tolerates barely depends on the field: 0.114–0.136 s⁻¹ for +100 MW with ion heating. The pump itself grows with the field, though, so the flare a field can carry grows as the field falls:

| Central field | Flare for +100 MW, ion heating | Flare for +100 MW, electron-only heating |
|---|---:|---:|
| 5 T | 5.7 m | 3.9 m |
| 3 T | 11.2 m | 8.4 m |

**Under the desk's stress lines at 3 T:**
- With the measured M pump at the desk's 24 keV, the total external absorption is **301 MW** (303 with T-300's machine values), so the room is about zero.
- Letting the electrons settle where the stressed total is least (21.6 keV) brings it to **256 MW, +44 MW of room**.
- The S pump leaves **+105 MW** either way.

## What is measured and what is assumed

| Line | Source |
|---|---|
| Pump rates S / M / Lg, removal energy | T-298 measurement (PRELIMINARY), scaled by B0/5 T (exact in T-298's model) |
| Pump at other voltages (T-295 threshold rows) | **inherited**: T-295's voltage ratio of the flat pump (0.974 at 135 kV), since T-298 ran only at 180 kV |
| Budget lines, alpha vs T_e, exchange | T-296 / T-297 (sealed), unchanged |
| Choke radiation (machine column) | T-300 machine values: 6.44 / 10.46 / 18.93 MW at 20 / 24 / 30 keV, through the desk's formula with T-300's L₂₅ |
| Beam at 0.3 s (machine column) | T-300: 119.76 MW |
| Edge cut by species, relativistic first iterate, helium at 390 keV, peak and barrier 28 MW, anchor 11 MW, zero credited returns | **desk stress assumptions** (t299 §6) |
| Flare length of a ceiling | T-298's straight line in L (slope 0.01976 s⁻¹/m, intercept 0.0027 s⁻¹ at 5 T); past 11 m it is an extrapolation |

## Checks

- **Flat pump regresses to T-296 exactly:** 24 cases, margin and T_e for (a), (b) and electron-only heating, all differences 0.0.
- **Pump identity:** for S, M and Lg, p = Σ ½ ν_j P_j over D and T matches T-298's last-iteration rate to machine precision. The entry rates are ν = 637.8 (D) and 521.1 (T) s⁻¹.
- **Voltage ratio** is 1 at every 180 kV row.
- **Choke function** reproduces T-300 at 20, 24 and 30 keV exactly (coefficient 3.173).
- **Ceiling shortcut:** the root uses max(0, D_i) where D_e = 0 for (a), and max(0, D_e) where D_i = 0 for electron-only heating. It matches the full solver to 1.2×10⁻⁵ MW.
  - T-296's electron-only solution sits on a 0.05 keV grid and lands up to 1.7 MW below the continuous value.
  - The first run compared against that grid value and flagged it. The check now compares against the continuous D_i = 0 solution (b) and reports the grid gap beside it.
- **In-memory cache:** the script wraps two pure file reads of the sealed `t296_species` (`heat_shares`, `edge_delta`) in `functools.lru_cache` inside its own process; the sealed file is unchanged and the values are identical, only read once.
- **Tests:** 6 passed. **CPU:** 29 s.

## Clean margins at 180 kV (low-field electron drop R_p 0.3, helium 45 keV)

Columns:
- **(a)** is the margin after 40 MW for solution (a), with T_e in brackets.
- **(b)** is the margin at D_i = 0. Electron-only heating is within about 2 MW of (b) everywhere.
- **Pooled** is the signed T-290 number at T_e = T_i.
- **Wall** is the electron wall potential at (a).

When the electrons close their balance, the ions take any remaining heat. Where the heating is zero, (a) shows the zero-heating band and the ion surplus needing a sink.

| Field | Pump (s⁻¹) | (a) | (b) | Pooled | Wall (kV) |
|---|---|---:|---:|---:|---:|
| 5 T | flat 0.0763 | +191.5 (21.4) | +113.7 | −4.0 | 183 |
| | S 0.0843 | +171.7 (20.8) | +68.5 | −46.5 | 177 |
| | M 0.1209 | **+84.8** (18.6) | −148.9 | −237.2 | 156 |
| | Lg 0.2203 | −128.7 (15.1) | −853.6 | −731.3 | 124 |
| 4 T | flat 0.0611 | +258.5 (23.6) | +257.1 | +142.5 | 202 |
| | S 0.0674 | +241.5 (22.9) | +223.4 | +107.9 | 196 |
| | M 0.0967 | +166.9 (20.5) | +64.7 | −47.9 | 173 |
| | Lg 0.1762 | −15.5 (16.6) | −418.1 | −452.1 | 137 |
| 3 T | flat 0.0458 | +260 (22.6–26.5; sink 69) | +260 | +280.3 | 228 |
| | S 0.0506 | +260 (22.8–25.8; sink 56) | +260 | +253.7 | 221 |
| | M 0.0725 | **+253.9** (23.2) | +248.5 | +134.0 | 197 |
| | Lg 0.1322 | +105.1 (18.8) | −73.8 | −177.7 | 157 |
| 2.5 T | flat 0.0382 | +260 (22.3–28.1; sink 98) | +260 | +335.0 | 243 |
| | S 0.0422 | +260 (22.4–27.4; sink 86) | +260 | +312.6 | 236 |
| | M 0.0604 | +260 (23.0–24.7; sink 33) | +260 | +211.4 | 211 |
| | Lg 0.1102 | +161.7 (20.2) | +59.5 | −52.7 | 169 |

Other cases, (a) margin after 40 for flat / S / M / Lg:

| Field | Helium over the plug (R_p 0.3) | Coincident electrons (helium 45 keV) |
|---|---|---|
| 5 T | +151.6 / +131.7 / +44.0 / −170.7 | +209.0 / +190.3 / +107.7 / −96.1 |
| 4 T | +216.9 / +199.7 / +124.6 / −59.1 | +260 / +258.5 / +187.6 / +13.6 |
| 3 T | +260 / +260 / +209.8 / +59.8 | +260 / +260 / +260 / +130.3 |
| 2.5 T | +260 / +260 / +248.4 / +116.8 | +260 / +260 / +260 / +184.6 |

**At each field's T-295 threshold voltage** (R_p 0.3, helium 45 keV; pump voltage ratio inherited), (a) for flat / S / M / Lg:
- 4 T at 166.2 kV: +239.9 / +223.1 / +149.3 / −31.7.
- 3 T at 135 kV: +211.1 / +198.7 / +144.0 / +8.0.
- 2.5 T at 135 kV: +247.9 / +237.0 / +189.1 / +70.5.
- 5 T has no threshold row: +100 MW was not reached by 210 kV.

**T-298's removal energy.** Weighted by entry rate it is 1.070 T (S), 1.063 T (M) and 1.078 T (Lg), against 1.117 T in the budgets. Using it adds:
- +2 to +5 MW to (a), for example 3 T M +256.4 and 5 T M +88.8;
- up to +29 MW to (b) at the largest pumps.

## Pump ceilings at 180 kV (R_p 0.3, helium 45 keV)

Pump rate in the field's own units, then in 5 T units, then the M-family flare length from T-298's straight line, then the multiple of the measured M rate. The other three electron and helium cases are in the JSON. Coincident electrons allow about 0.01 s⁻¹ more and helium over the plug about 0.02 s⁻¹ less.

| Field | (a) for +100 MW | (a) for 0 MW | Electron-only for +100 MW | Electron-only for 0 MW |
|---|---|---|---|---|
| 5 T | 0.1143 · 5.65 m · 0.95× M | 0.1588 · 7.90 m · 1.31× | 0.0788 · 3.85 m · 0.65× | 0.0961 · 4.73 m · 0.80× |
| 4 T | 0.1247 (0.1558) · 7.75 m · 1.29× | 0.1691 (0.2114) · 10.56 m · 1.75× | 0.0903 (0.1129) · 5.57 m · 0.93× | 0.1082 (0.1353) · 6.70 m · 1.12× |
| 3 T | **0.1344** (0.2239) · **11.19 m** · 1.85× | 0.1789 (0.2981) · 14.95 m · 2.47× | **0.1008** (0.1680) · **8.36 m** · 1.39× | 0.1191 (0.1985) · 9.91 m · 1.64× |
| 2.5 T | 0.1359 (0.2717) · 13.61 m · 2.25× | 0.1803 (0.3607) · 18.11 m · 2.98× | 0.1026 (0.2053) · 10.25 m · 1.70× | 0.1210 (0.2420) · 12.11 m · 2.00× |

At the (a) ceilings the electrons settle at 17–19 keV, and ions take the heat. Flare lengths past 11 m extrapolate T-298's line.

## The desk's stressed 3 T ledger

### Reproduction with the desk's stated lines

3 T, 180 kV, R_p 0.3. Desk value in brackets, MW.

| Line | 30 flat | 30 desk-M 0.0624 | 24 flat | 24 desk-M |
|---|---:|---:|---:|---:|
| Electron escape | 371.4 (371) | 451.5 (451) | 307.8 (308) | 374.5 (375) |
| Free-free / synchrotron | 24.0 / 23.3 (24 / 23) | 24.0 / 23.3 | 20.5 / 13.0 (21 / 13) | 20.5 / 13.0 |
| Electron alpha / exchange | −324.5 / 0 | −324.5 / 0 | −357.5 / −59.7 (−357 / −60) | −357.5 / −59.7 |
| **D_e clean** | 94.2 (94) | 174.2 (174) | −75.9 (−75) | −9.2 (−8) |
| Direct / pumped | 21.8 / 31.3 (22 / 31) | 21.8 / 42.7 (22 / 43) | 21.8 / 31.3 | 21.8 / 42.7 |
| Net ion alpha / exchange | −167.6 / 0 (−168) | −167.6 / 0 | −141.0 / +59.7 (−141 / 60) | −141.0 / +59.7 |
| **D_i clean** | −114.5 (−115) | −103.1 (−103) | −28.2 (−28) | −16.8 (−16) |
| Edge e / relativistic / choke | 29.8 / 23.1 / 19 (29 / 23 / 19) | 29.8 / 28.1 / 19 (29 / 28 / 19) | 32.8 / 16.3 / 10 (33 / 16 / 10) | 32.8 / 19.9 / 10 (33 / 20 / 10) |
| Edge i / hot He | 17.2 / 42.8 (17 / 43) | 17.2 / 42.8 | 14.7 / 43.9 (15 / 44) | 14.7 / 43.9 |
| **Stressed D_e / D_i** | 166.0 / −54.5 (165 / −55) | 251.1 / −43.2 (250 / −43) | −16.8 / 30.5 (−16 / 31) | 53.4 / 41.8 (55 / 43) |
| Support 28 + 118 + 11 | 157 | 157 | 157 | 157 |
| **Total** | **323.0 (322)** | **408.1 (407)** | **187.5 (188)** | **252.2 (255)** |
| Room under 300 | −23.0 | −108.1 | +112.5 | +47.8 |

Every total is within 2.8 MW. The largest gap, −2.8 MW at 24 desk-M, is the sum of rounded lines, none off by more than 1.2 MW:
- D_e clean −9.2 against −8;
- pumped 42.7 against 43;
- edge i 14.7 against 15;
- hot He 43.9 against 44;
- electron escape 374.5 against 375.

The desk's own note allows 1–2 MW for rounding.

### With the measured pump

3 T: M 0.0725 s⁻¹, S 0.0506 s⁻¹.

| Case | T_e (keV) | Stressed D_e / D_i | Total | Room |
|---|---:|---:|---:|---:|
| M at 24 keV, desk lines | 24.0 | +95.4 / +48.7 | **301.2** | **−1.2** |
| M at 24 keV, T-300 machine values | 24.0 | +95.9 / +48.7 | 303.4 | −3.4 |
| M at least total, machine values | **21.6** | 0 / +97.3 | **256.0** | **+44.0** |
| M at least total, W_rem 1.063 T | 21.6 | 0 / +94.9 | 253.6 | +46.4 |
| S at 24 keV, desk lines | 24.0 | +3.6 / +33.7 | 194.3 | **+105.7** |
| S at least total, machine values | 23.9 | 0 / +35.9 | 194.6 | +105.4 |
| Flat at least total, machine values | 24.5 | 0 / +21.8 | 180.6 | +119.4 |
| Desk-M 0.0624 at least total, machine values | 22.6 | 0 / +69.5 | 228.2 | +71.8 |
| Lg at least total, machine values | 17.8 | 0 / +247.2 | 406.0 | −106.0 |

The least stressed total always sits where the stressed electron balance closes (D_e = 0), so all external heat goes to the ions. With M, the cooler electrons save 47 MW against 24 keV:
- the electron escape falls by 35 MW;
- the exchange to electrons grows by 37 MW;
- the electron share of alpha heat grows by 15 MW;
- the choke and synchrotron fall by 6 MW.

The ions then need 97 MW. The wall potential falls to 186 kV.

## Forecast scoring

Fable before launch:

| Forecast | Result | Score |
|---|---|---|
| Clean 3 T M T_e 20–22.5 keV | 23.17 keV | MISS (0.7 keV warm) |
| Clean 3 T M +215 MW (180–250) | +253.9 MW | MISS (3.9 MW above) |
| Clean 5 T M +20 to +70 MW | +84.8 MW | MISS |
| 3 T ceiling for +100 MW 0.090–0.105 s⁻¹ (7.5–8.7 m) | (a) 0.1344 s⁻¹ (11.2 m); electron-only 0.1008 s⁻¹ (8.4 m) | MISS for (a); the electron-only ceiling falls inside the range |
| Stressed 3 T M total 285–305 MW at 24 keV | 301.2 MW (desk lines); 303.4 MW (machine) | HIT |
| Room −5 to +15 MW | −1.2 / −3.4 MW | HIT |
| 10–30 MW better at the least-total T_e | 47 MW better (21.6 keV) | MISS |
| S room +75 to +110 MW | +105.7 MW (24 keV); +105.4 MW (least) | HIT |

## Anything to watch

- **Who takes the heat at (a).** T-296's solver ends on the D_e = 0 kink with D_e a fraction of a MW positive, so its raw taker label reads "both". The JSON also gives `taker_0p5MW`, a label with a 0.5 MW tolerance: at every (a) point with heating, the ions take it.
- **The ceilings barely depend on the field** in field units (0.114–0.136 s⁻¹ for +100 MW). The measured pump scales with B0, so the allowable flare grows roughly as 1/B0. That is why 3 T carries an 11 m flare and 5 T only 5.7 m.
- **Lower electron temperatures.** At a high pump, (a) moves T_e to 15–19 keV, near T-297's 15 keV floor. 5 T Lg sits at 15.05 keV, just inside the table.
- **The wall potential** falls to 156 kV (5 T M) and 124 kV (5 T Lg). The plug is still held at 180 kV.
- **The 2.5 T rows** use the 3 T alpha mask (flagged since T-295).
