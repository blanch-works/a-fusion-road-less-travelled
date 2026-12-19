# T-296 · Species-resolved budget: the electron temperature of a 30 keV-ion tandem

**Status: PRELIMINARY.** It inherits the T-290 / T-295 budget: mixed geometry, electron F extrapolated past x = 7, no end-cell equilibrium, support unpriced. It adds a two-temperature model: T_i is held at 30 keV, the electron collision time scales as T_e^1.5 with the Coulomb logarithm held, and the plug and dip potentials stay fixed in kV. Data: [t296_species.json](t296_species.json). Script: [t296_species.py](../scripts/t296_species.py). Tests: [test_t296_species.py](../tests/test_t296_species.py).

**Alpha input used:** T-297's measured table ([t297_alpha_te.json](t297_alpha_te.json); T-297 had already finished). For each field it is applied as the change from its own T_e = 30 keV record, so that T_e = T_i reproduces T-290 exactly. It is linear in T_e between 15 and 30 keV and extrapolated outside that range (flagged). The chair's placeholder appears only as a sensitivity column.

## Plain words

Every budget so far pooled electron and ion heat at one temperature. Balanced separately at 30 keV, the electrons are short of heat (332 MW at 5 T, 94 MW at 3 T) while the ions have heat to spare (68 and 115 MW). At equal temperatures the two species exchange nothing, so this is not a steady state: the electrons must sit colder than the ions.

Letting the electrons cool, with the ions held at 30 keV, helps strongly. The electron end loss scales with T_e, because the end current is fixed by the ion losses. Synchrotron falls steeply, the alphas give the electrons a larger share of their heat, and the ions pass heat to the electrons by collisions, about 7.2 MW per keV of temperature gap.

The best operating point is where the electron balance just closes. There the electrons need no outside heat, and any heating needed goes to the ions:

| Point (low-field electron drop, helium at 45 keV) | Electron temperature | Margin after 40 MW, species-resolved | Pooled at 30 keV (T-290) |
|---|---:|---:|---:|
| 5 T, 180 kV | 21.4 keV (ions need 68 MW) | **+191 MW** | −4 MW |
| 4 T, 180 kV | 23.6 keV | **+258 MW** | +143 MW |
| 3 T, 180 kV | 22.6–26.5 keV, no heating at all | **+260 MW**: the maximum, with an ion surplus of up to 69 MW needing a sink | +280 MW |

Two things limit this good news:
- **Electron-only heating** (ECRH) costs much more. The electrons then have to stay warm enough that the ions have no surplus. At 5 T the margin falls to +113 MW, and to +15 MW with helium over the plug.
- **The wall potential falls with T_e:** to about 183 kV at 5 T, from 242 kV at 30 keV. The plug and dip potentials are held fixed in kV here, which is a modelling choice, not a solved equilibrium (see "Anything to watch").

## Electron and ion demand against T_e: 3 T, 180 kV (low-field drop, helium at 45 keV)

Positive means the species needs external heat; negative is a surplus needing a sink. MW.

| T_e (keV) | D_e | D_i | End electrons | Synchrotron | Bremsstrahlung | Electron alpha heat | Exchange i→e | Wall potential (kV) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | +192.3 | −155.9 | 412.4 | 32.4 | 26.4 | 303.0 | −24.0 | 281 |
| 30 | +94.2 | −114.5 | 371.4 | 23.3 | 24.0 | 324.5 | 0 | 253 |
| 25 | −44.1 | −45.9 | 318.6 | 14.4 | 21.1 | 351.4 | 46.9 | 218 |
| 20 | −221.3 | +61.2 | 263.9 | 8.1 | 18.1 | 381.9 | 129.4 | 181 |
| 15 | −485.5 | +253.9 | 206.6 | 3.8 | 15.0 | 417.0 | 294.0 | 142 |
| 12 | −738.8 | +463.6 | 170.7 | 2.2 | 13.1 | 438.0 | 486.8 | 117 |

The same table for 5 T, 180 kV:

| T_e (keV) | D_e | D_i | End electrons | Synchrotron | Electron alpha heat | Exchange |
|---:|---:|---:|---:|---:|---:|---:|
| 34 | +469.6 | −107.7 | 585.5 | 116.2 | 282.3 | −24.0 |
| 30 | +332.2 | −68.1 | 527.7 | 83.4 | 302.8 | 0 |
| 25 | +150.5 | −1.8 | 453.2 | 51.7 | 328.4 | 46.9 |
| 20 | −64.3 | +102.8 | 375.8 | 28.9 | 357.6 | 129.4 |
| 15 | −362.0 | +292.7 | 294.8 | 13.7 | 391.5 | 294.0 |
| 12 | −634.0 | +500.7 | 243.8 | 7.7 | 411.8 | 486.8 |

## Regressions

- **Equal-temperature closure:** at T_e = T_i, D_e + D_i equals 300 minus T-290's stored room before support. Across 5, 4, 3 T × both geometries × both helium exits, the worst difference is 4.5×10⁻¹³ MW.
- **Audit split** (5 T / 3 T, low-field drop, helium at 45 keV): D_e = 332.16 / 94.17 MW against the audit's 331.9 / 94.4; D_i = −68.11 / −114.48 against −67.9 / −114.6. All within 0.26 MW. The audit used rounded heat shares (0.498 / 0.533) and rounded component powers; this file uses T-291's unrounded shares.
- **Exchange:** 7.20 MW per keV near equality (audit 7.3), and 59.7 MW at T_e = 24 keV (audit about 60).

## Solutions per row

Column definitions:
- **(a) Minimum external heating** is H = max(0, D_e) + max(0, D_i). Margin after 40 MW = 260 − H, so 260 MW is the most possible, and a negative demand is a sink requirement, not extra margin. Where H = 0 over a range of T_e, the range is given, and the point needing the smallest sink is reported.
- **(b) No ion sink** is D_i = 0, with D_e taken there.
- **ECRH** is external heat to electrons only.
- **Signed** is the pooled 260 − (D_e + D_i) at solution (a), reported separately.

| Row | Electrons | He | Pooled at 30 keV | (a) T_e keV | (a) D_e / D_i | (a) margin | Signed | Wall kV | (b) T_e | (b) D_e | (b) margin | ECRH margin |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 T 180 kV | drop | 45 | −4.0 | 21.4 | 0 / +68.5 | **+191.5** | +191.5 | 183 | 24.9 | +146.3 | +113.7 | +113.4 |
| 5 T 180 kV | drop | plug | −41.8 | 21.4 | 0 / +108.4 | +151.6 | +151.6 | 183 | 27.5 | +244.5 | +15.5 | +14.7 |
| 5 T 180 kV | coin | 45 | +42.4 | 22.2 | 0 / +51.0 | +209.0 | +209.0 | 165 | 24.9 | +107.4 | +152.6 | +152.3 |
| 5 T 180 kV | coin | plug | +4.6 | 22.2 | 0 / +90.7 | +169.3 | +169.3 | 165 | 27.5 | +201.7 | +58.3 | +57.5 |
| 4 T 180 kV | drop | 45 | +142.5 | 23.6 | 0 / +1.5 | +258.5 | +258.5 | 202 | 23.7 | +2.9 | +257.1 | +255.7 |
| 4 T 180 kV | drop | plug | +102.3 | 23.6 | 0 / +43.1 | +216.9 | +216.9 | 202 | 26.1 | +87.9 | +172.1 | +171.1 |
| 4 T 180 kV | coin | 45 | +181.6 | 24.4 (zero 23.7–24.4) | −0.9 / −14.3 | +260.0 | +275.1 | 182 | 23.7 | −28.2 | +260.0 | +260.0 |
| 4 T 180 kV | coin | plug | +141.4 | 24.5 | 0 / +26.6 | +233.4 | +233.4 | 182 | 26.1 | +53.6 | +206.4 | +205.4 |
| 3 T 180 kV | drop | 45 | +280.3 | 26.5 (zero 22.6–26.5) | −0.1 / −69.1 | +260.0 | +329.2 | 228 | 22.6 | −124.1 | +260.0 | +260.0 |
| 3 T 180 kV | drop | plug | +237.5 | 26.5 (zero 24.9–26.5) | −0.1 / −25.7 | +260.0 | +285.8 | 228 | 24.9 | −48.0 | +260.0 | +260.0 |
| 3 T 180 kV | coin | 45 | +312.0 | 27.5 (zero 22.6–27.5) | −1.3 / −83.2 | +260.0 | +344.4 | 206 | 22.6 | −148.3 | +260.0 | +260.0 |
| 3 T 180 kV | coin | plug | +269.2 | 27.5 (zero 24.9–27.5) | −1.3 / −39.9 | +260.0 | +301.2 | 206 | 24.9 | −74.5 | +260.0 | +260.0 |
| 4 T 166.2 kV (T-295 +100, drop) | drop | 45 | +114.2 | 23.2 | 0 / +20.1 | +239.9 | +239.9 | 199 | 24.3 | +40.0 | +220.0 | +220.0 |
| 4 T 166.2 kV | drop | plug | +77.8 | 23.2 | 0 / +57.9 | +202.1 | +202.1 | 199 | 26.6 | +120.2 | +139.8 | +139.7 |
| 4 T 154.6 kV (T-295 +100, coin) | coin | 45 | +109.3 | 23.5 | 0 / +34.2 | +225.8 | +225.8 | 174 | 25.5 | +69.3 | +190.7 | +190.1 |
| 4 T 154.6 kV | coin | plug | +75.9 | 23.5 | 0 / +68.7 | +191.3 | +191.3 | 174 | 27.9 | +145.4 | +114.6 | +113.1 |
| 3 T 135 kV (T-295 floor) | drop | 45 | +102.0 | 23.6 | 0 / +48.9 | +211.1 | +211.1 | 201 | 26.5 | +98.7 | +161.3 | +160.1 |
| 3 T 135 kV | drop | plug | +71.8 | 23.6 | 0 / +80.0 | +180.0 | +180.0 | 201 | 28.8 | +167.3 | +92.7 | +91.6 |
| 3 T 135 kV | coin | 45 | +144.0 | 24.6 | 0 / +31.0 | +229.0 | +229.0 | 181 | 26.5 | +61.5 | +198.5 | +197.4 |
| 3 T 135 kV | coin | plug | +113.8 | 24.6 | 0 / +61.9 | +198.1 | +198.1 | 181 | 28.8 | +127.0 | +133.0 | +132.0 |
| 2.5 T 135 kV (T-295 floor) | drop | 45 | +171.4 | 24.9 | 0 / +12.1 | +247.9 | +247.9 | 213 | 25.7 | +23.4 | +236.6 | +235.1 |
| 2.5 T 135 kV | drop | plug | +141.2 | 24.9 | 0 / +43.0 | +217.0 | +217.0 | 213 | 27.8 | +85.7 | +174.3 | +173.4 |
| 2.5 T 135 kV | coin | 45 | +208.8 | 25.9 (zero 25.7–25.9) | −0.1 / −4.6 | +260.0 | +264.7 | 192 | 25.7 | −8.8 | +260.0 | +260.0 |
| 2.5 T 135 kV | coin | plug | +178.6 | 26.0 | 0 / +26.1 | +233.9 | +233.9 | 192 | 27.8 | +50.9 | +209.1 | +208.2 |

**Threshold rows.** At 5 T, T-295 reaches no +100 MW threshold by 210 kV, so there is no 5 T threshold row. The 4 T rows interpolate T-295's inputs linearly in x between the bracketing grid voltages. Their pooled margins are 109–114 MW rather than exactly 100, because the margin is not linear in those inputs. The 3 T and 2.5 T thresholds are at or below 135 kV, so those rows use the 135 kV grid point. At 2.5 T the alpha inputs and heat shares come from the 3 T masks (flagged).

**Pattern.** In every row (a) sits where D_e reaches zero. While both demands are positive, the exchange X cancels from their sum, and the sum falls as T_e drops until D_e reaches zero. Below that point the electrons have a surplus, and the ions demand more than the electrons save. The electrons-only (ECRH) optimum equals (b), because ions cannot be heated there, so T_e cannot fall below the D_i = 0 point.

## Sensitivities: margin at solution (a), MW

| Row (helium 45 keV) | Base | Relativistic electron time | T-291 hard edge, split by heat shares | Chair's placeholder alpha |
|---|---:|---:|---:|---:|
| 5 T 180 kV, drop | +191.5 | +181.1 | +173.5 | +195.9 |
| 5 T 180 kV, coin | +209.0 | +199.5 | +191.0 | +213.1 |
| 4 T 180 kV, drop | +258.5 | +248.1 | +235.2 | +260.0 |
| 3 T 180 kV, drop | +260.0 | +260.0 | +260.0 | +260.0 |
| 3 T 135 kV, drop | +211.1 | +199.8 | +179.1 | +217.1 |
| 4 T 166.2 kV, drop | +239.9 | +229.4 | +216.6 | +244.9 |

- **Relativistic electron time.** The factor (estimate_stage3a_axial_potential's flag) is 0.56–0.61 on the electron time at these points, which raises the barrier. It costs 9–12 MW at (a) and 21–31 MW at (b). With helium over the plug and the relativistic factor, the 5 T drop margin at (b) is −15 MW.
- **Hard edge.** The lost alpha heat is split by the measured shares: 64% to electrons at 5 T and 30 keV. This costs 18–32 MW at (a) where the margin is not capped.
- **Chair's placeholder alpha** gives 2–6 MW more than the measured T-297 table, because its retention rises a little faster.
- **ECRH only:** in the main table.

T_e lies within 15–30 keV for every (a) solution. Only the hard-edge (b) solutions at 3 T, 135 kV, coincident and drop with helium over the plug, reach 30.2 keV, just outside the T-297 table (flagged).

## Anything to watch

- **Fixed volts.** The ion plug (+180 kV) and dip (−30 kV) are held fixed relative to the core, as briefed, so x_i is unchanged. The electron wall potential z T_e falls from 242 to 183 kV at 5 T and from 253 to 228 kV at 3 T. The Astra desk (notes/t299_veto.md §0) points out three consequences:
  - Referencing the plug to a grounded collector instead would shift the ion barrier by tens of kV.
  - The dip's electron suppression exp(−30 kV / T_e) changes.
  - The plug populations and ECRH would need recomputing.

  None of these is in this model.
- **Heat placement.** The species-resolved margins are larger than the pooled ones because electrons at 30 keV are not a steady state. The gain rests on the heating reaching the ions. Ions can be heated by neutral beams or ICRH, and the alpha ion share is already counted. ECRH alone gives the (b) margins.
- **Ion surplus at 3 T and 180 kV.** At this point the electron and ion demands are both negative across 22.6–26.5 keV. The plasma then has more heat than it can use, and the 69 MW ion surplus needs a destination: radial loss, a lower plug voltage, or less heating. The +260 MW is the cap on the external allowance, not a measure of the surplus.
- **Exchange density.** Exchange uses n = 5×10¹⁹; the fast-alpha electrons (+3%) are not added. The Coulomb logarithm is held in the electron time.
- **Inputs.** The T-287 electron F is extrapolated past x = 7, since z is 6.8–9.8 in the scan. The 2.5 T alpha inputs come from the 3 T mask.

## Forecast scoring

**Fable:**

| Forecast | Result | Score |
|---|---|---|
| Equal-temperature split reproduces the audit (332 / 94 and 68 / 115 MW) | 332.2 / 94.2 and 68.1 / 114.5 | HIT |
| Minimum-heating T_e 21–25 keV at 3 T | Zero-heating band 22.6–26.5 keV; least-sink point 26.5 | MIXED: overlaps the band, but the representative point is outside |
| Minimum-heating T_e 19–23 keV at 5 T | 21.4 | HIT |
| Mechanism: end loss and synchrotron fall faster than alpha electron heating | End −130, synchrotron about −48, alpha electron heat about +47 MW from 30 to 21.4 keV at 5 T | HIT |
| 3 T margin +290 to +360 MW, not below the pooled +280 | +260 by positive parts, below the pooled +280; the signed +329 is inside the range | MISS |
| 5 T margin +40 to +110 MW | +191.5; electrons-only gives +113 | MISS |

**Astra desk audit §2.2:**

| Forecast | Result | Score |
|---|---|---|
| At fixed temperatures 5 T fails the electron balance before any support | D_e 332 > 300 MW | HIT |
| 3 T has 166 MW of electron headroom | 260 − 94.2 = 165.8 | HIT |

**Astra desk, blind** (notes/t299_veto.md §0):

| Forecast | Result | Score |
|---|---|---|
| 3 T minimum near 24 keV, broad zero 23–26.5 keV | Zero band 22.6–26.5 | HIT |
| D_e / D_i ≈ −80 / −20 MW at 24 keV (±20) | −75.9 / −28.2 | HIT |
| +260 MW room after 40 | +260.0 | HIT |
| Warmest zero of D_e at about 26.5 keV, 0 / −65 | 26.5 keV, −0.1 / −69.1 | HIT |
| 5 T at 21.2 ± 1 keV | 21.4 | HIT |
| 5 T D_e / D_i 0 / +75 MW | 0 / +68.5 | HIT |
| 5 T +185 ± 25 MW | +191.5 | HIT |

Its T-297 forecast belongs to T-297's own scoring and is not scored here.

CPU about 3.5 min (19:32–19:36, scoring only, idle priority).
