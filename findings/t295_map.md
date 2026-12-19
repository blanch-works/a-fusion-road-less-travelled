# T-295 · Voltage–field map: how small a plug the low-field corner needs

**Status: PRELIMINARY.** The pump, the lifetimes and the synchrotron line are measured. The budget is mixed geometry: the pump uses the flat-cell model with the plug test at the barrier field, while the lifetimes and alpha masks use the 4.15 T peak. The electron correction F is extrapolated past x = 7. No end-cell equilibrium has been shown, and the support cost is unpriced. Data: [t295_map.json](t295_map.json). Script: [t295_map.py](../scripts/t295_map.py). Tests: [test_t295_map.py](../tests/test_t295_map.py).

## Plain words

The question is how low a plug voltage can go and still leave at least 100 MW after the 40 MW set aside. The choke stays at 25 T, the barrier minimum at 1.5 T and the potential peak at 4.15 T. Results below use the low-field electron drop (R_p 0.3), helium out at 45 keV and φ = 1:
- **5 T:** never reaches +100 MW. The margin is +31 MW at 210 kV and −4 MW at 180 kV. With helium out over the plug it is still −15 MW at 210 kV.
- **4 T:** +100 MW needs **166 kV** (179 kV with helium over the plug). +200 MW is not reached by 210 kV.
- **3 T:** 135 kV already gives +102 MW, so the +100 MW threshold is **at or below 135 kV** (141 kV with helium over the plug). +200 MW needs **154 kV** (165 kV with helium over the plug).
- **2.5 T:** +100 MW is reached at or below 135 kV in every case. +200 MW needs **141 kV** (148 kV with helium over the plug).

The coincident electron geometry gives 27–60 MW more at each point and moves each threshold 7–15 kV lower. Holding these margins at low field costs β: 18% at 3 T and 25% at 2.5 T, with the fast alphas included. Radial transport, MHD stability and the end-cell equilibrium remain unpriced.

## Margin after 40 MW (room before it in brackets), φ = 1

Low-field electron drop at R_p 0.3:

| B0 | Helium | 135 kV | 157.5 kV | 180 kV | 210 kV |
|---|---|---:|---:|---:|---:|
| 5 T | 45 keV | −239.9 (−199.9) | −83.0 (−43.0) | −4.0 (36.0) | +31.2 (71.2) |
| 4 T | 45 keV | −61.8 (−21.8) | +73.4 (113.4) | +142.5 (182.5) | +173.6 (213.6) |
| 3 T | 45 keV | +102.0 (142.0) | +219.1 (259.1) | +280.3 (320.3) | +306.6 (346.6) |
| 2.5 T | 45 keV | +171.4 (211.4) | +282.2 (322.2) | +335.0 (375.0) | +360.9 (400.9) |
| 5 T | over plug | −266.4 | −115.0 | −41.8 | −14.7 |
| 4 T | over plug | −90.1 | +39.3 | +102.3 | +124.8 |
| 3 T | over plug | +71.8 | +182.8 | +237.5 | +254.8 |
| 2.5 T | over plug | +141.2 | +245.9 | +292.2 | +309.2 |

Coincident electrons:

| B0 | Helium | 135 kV | 157.5 kV | 180 kV | 210 kV |
|---|---|---:|---:|---:|---:|
| 5 T | 45 keV | −179.7 (−139.7) | −32.1 (7.9) | +42.4 (82.4) | +76.2 (116.2) |
| 4 T | 45 keV | −10.9 (29.1) | +116.3 (156.3) | +181.6 (221.6) | +211.4 (251.4) |
| 3 T | 45 keV | +144.0 (184.0) | +254.2 (294.2) | +312.0 (352.0) | +337.2 (377.2) |
| 2.5 T | 45 keV | +208.8 (248.8) | +313.2 (353.2) | +363.1 (403.1) | +387.9 (427.9) |
| 5 T | over plug | −206.2 | −64.1 | +4.6 | +30.3 |
| 4 T | over plug | −39.2 | +82.2 | +141.4 | +162.7 |
| 3 T | over plug | +113.8 | +217.8 | +269.2 | +285.4 |
| 2.5 T | over plug | +178.6 | +276.8 | +320.3 | +336.1 |

Cohen electrons (reference): 5 T −169.9 / −23.1 / +51.0 / +84.6; 3 T +152.1 / +261.5 / +318.9 / +344.0. The x = 6 rows reproduce T-290 to 6×10⁻¹⁴ MW.

## Lowest plug voltage per field (kV)

Thresholds are linear in x between grid voltages (kV = 30x). A monotone cubic through the same points gives values 0.7–5.4 kV lower. A result at or below the 135 kV floor, or above the 210 kV top, is not extrapolated.

| B0 | Target | Drop, 45 keV | Drop, over plug | Coincident, 45 keV | Coincident, over plug |
|---|---|---:|---:|---:|---:|
| 5 T | +100 | > 210 | > 210 | > 210 | > 210 |
| 4 T | +100 | 166.2 | 179.2 | 154.6 | 164.3 |
| 3 T | +100 | ≤ 135 | 140.7 | ≤ 135 | ≤ 135 |
| 2.5 T | +100 | ≤ 135 | ≤ 135 | ≤ 135 | ≤ 135 |
| 5 T | +200 | > 210 | > 210 | > 210 | > 210 |
| 4 T | +200 | > 210 | > 210 | 198.6 | > 210 |
| 3 T | +200 | 153.8 | 164.6 | 146.4 | 153.6 |
| 2.5 T | +200 | 140.8 | 147.6 | ≤ 135 | 139.9 |

**With the 4.5 m barrier lever** (flagged): T-283's paired ratio 0.754 is applied to the pump rate and the pumped-ion energy, multiplicatively at every voltage and field. +100 MW then needs:
- 5 T: 182.0 kV with the drop and 169.5 kV coincident (helium 45 keV); 210 kV still falls short with the drop and helium over the plug.
- 4 T: 148.6 kV with the drop and 141.9 kV coincident.
- 3 T and 2.5 T: at or below 135 kV.

+200 MW needs:
- 4 T: 171.9 kV with the drop and 160.5 kV coincident.
- 3 T: 142.2 kV with the drop.
- 2.5 T: at or below 135 kV, except 136.8 kV with the drop and helium over the plug.
- 5 T: never reached.

## Context per field (no pass mark)

| | 5 T | 4 T | 3 T | 2.5 T |
|---|---:|---:|---:|---:|
| Synchrotron, R_w 0.8, MW | 83.4 | 47.8 | 23.3 | 14.8 |
| β thermal / with fast alphas | 4.8 / 6.2% | 7.6 / 9.8% | 13.4 / 17.6% | 19.3 / 25.3% |
| ρ_α/a | 0.033 | 0.041 | 0.055 | 0.066 |
| T-291 hard-edge alpha exposure, MW | −27.0 | −34.6 | −47.0 | −47.0 (3 T value, a lower bound) |
| Classical / gyro-Bohm χ, m²/s | 3.7×10⁻⁴ / 20.4 | 5.7×10⁻⁴ / 31.9 | 1.0×10⁻³ / 56.7 | 1.5×10⁻³ / 81.6 |
| Allowed χ at the +100 MW voltage ÷ classical | 604 | 387 | 217 | 151 |
| Allowed χ ÷ gyro-Bohm | 1.1% | 0.69% | 0.39% | 0.27% |

The allowed radial diffusivity is the χ that would consume the margin left at the threshold voltage. It is 0.22 m²/s for 100 MW and 0.44 m²/s for 200 MW at every field, from T-248's χ = P/(2π L n kT) at n = 5×10¹⁹, L = 300 m. Only the classical and gyro-Bohm values beside it change with field. The Pastukhov electron mirror factor relative to 5 T (1.049 / 1.115 / 1.158) is not applied.

## Inputs

- **Lifetimes.** Finite-volume direct lifetimes come from the two T-278 map meshes plus the third. The headline is the three-mesh first order, with exit energy taken on the third mesh. Of the 96 lifetime units, 22 were reused at the identical point: T-290 at x = 6 for 5, 4 and 3 T, and the T-280 (x = 5.25) and T-283 (x = 7) map units at 5 T. 74 are new. Three regression units were also run: the 2.5 T pump chunk, and recomputed copies of a T-290 map unit and an exit-energy unit. All three match bit for bit.

  Three-mesh D lifetime (τ₀):

  | B0 | 135 kV | 157.5 kV | 180 kV | 210 kV |
  |---|---:|---:|---:|---:|
  | 5 T | 301.5 | 707.7 | 1651.5 | 5011.5 |
  | 4 T | 352.8 | 820.5 | 1927.5 | 5878.2 |
  | 3 T | 415.0 | 962.1 | 2329.7 | 6925.5 |
  | 2.5 T | 454.7 | 1082.3 | 2493.7 | 7755.8 |

  The T lifetime is 0.77–0.84 of the D value. The exit energy is x + 0.61 to 0.76.
- **Pump.** The pump is T-282's 5 T value times 5/R_T, which is exact (T-290). Per voltage:
  - 135 kV uses T-282's 113 kV value (ratio 1.000, the below-threshold argument).
  - 157.5 kV and 180 kV use T-282's own values, 1.0273 and 1.0267 times the 113 kV value.
  - 210 kV uses T-283's paired kv210 ratio 1.0236 on the 180 kV value, i.e. 1.0509 times the 113 kV value.

  The pumped-ion energy comes from the same source. Using 157.5 kV's pump value at 135 kV instead costs 6–13 MW there, and would move the 3 T drop threshold from 135 to about 136 kV.
- **Alpha.** f_g and P_H come from T-291's mask for each field. 2.5 T has no mask and uses 3 T's, which understates f_g. They are shifted in x by T-276's measured difference between x = 5.25 and x = 6 at R_p 0.83. That shift is −1.8 MW at 135 kV, −0.9 at 157.5 kV and +1.2 at 210 kV; it is extrapolated at 135 and 210 kV (flagged).
- **Electron correction.** It comes from T-287: the coincident case and the R_p 0.3 low-field drop. The electron barrier x_e lies at 7.8–8.6, so F (0.19–0.21 for the drop) is extrapolated past T-287's x ≤ 7.

## Mesh convergence

Convergence was slow at some points, but the slow points do not move any threshold.
- **3 T at 157.5 kV:** the mesh differences grow, from 24 to 33 τ₀, so the sequence is not yet asymptotic. The three-mesh value is 962 and the two-mesh value 1002 (−4%).
- **3 T at 180 kV:** observed order 4.2, as in T-290.
- **4 T at 135 kV:** order 3.4.
- **5 T at 210 kV:** order 0.14, which is slow. The three-mesh value is 5012 and the two-mesh value 5131.
- **2.5 T corner** (highest R_T and R_p): orders 0.65–2.2, with the differences shrinking.

Replacing every three-mesh headline by its two-mesh value moves no threshold by more than 0.9 kV. The 5 kV fourth-mesh trigger declared before launch therefore did not fire, and no fourth mesh was run.

## Forecast scoring

**Fable** (low-field drop, helium at 45 keV):

| Forecast | Result | Score |
|---|---|---|
| 3 T: +200 to +240 MW at 157.5 kV | +219.1 | HIT |
| 3 T: +50 to +110 MW at 135 kV | +102.0 | HIT |
| 3 T: +100 MW needs about 140 kV | at or below 135 kV (135 kV clears it by 2 MW) | MISS (narrow) |
| 4 T: +60 to +100 MW at 157.5 kV | +73.4 | HIT |
| 4 T: +100 MW needs about 165 kV | 166.2 kV | HIT |
| 5 T: no voltage up to 210 kV reaches +100 MW | none does | HIT |
| 5 T: about +30 MW at 210 kV | +31.2 | HIT |
| 2.5 T at 180 kV: +310 to +360 MW | +335.0 | HIT |

For the 3 T threshold: with 157.5 kV's pump value at 135 kV it would be about 136 kV, and the two-mesh lifetimes give 135.5 kV.

CPU 2493 s (41.7 min wall, 18:43–19:25), idle priority.
