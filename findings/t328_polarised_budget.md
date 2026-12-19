# T-328 · Spin-polarised D-T fuel on the species power ledger

**PRELIMINARY.** This is arithmetic on the sealed T-296 / T-301 budget, and every input the ledger had stays frozen. The polarisation factor is a parameter, and alpha retention is an input until T-327 reports.

**Plain words.**
- **Fuel model.** Polarising a fraction f of both D and T along B multiplies the D-T reactivity by 1 + f²/2 (×1.5 at f = 1; Kulsrud et al. 1982).
- **Spent as more fusion from the same plasma**, at f = 1:
  - The stressed 3 T M ledger at 24 keV goes from room −1.2 MW to **+285 MW** at Q 10.
  - The plug-beam room goes from 117 MW to 403 MW.
  - Most 3 T rows need no external heating.
- **Spent as the same 3 GW from 0.816 of the density**, at f = 1, both stressed 3 T M rows need no species heating. Only small sinks remain (17 and 5 MW, electrons).
  - The room for an end plug's beam rises from 164 MW to **256–261 MW**.
  - That clears T-308's 170 MW plug template even if the plug's own power did not fall with density.
- **What moved most.** The electron and ion loss lines scale as n². In (b) they fall by 1/1.5 while the alpha heat stays at its 3 GW value. At 3 T M the end-electron line falls from 402 to 327 MW and the exchange from 71 to 18 MW.
- **D-He3 (F-002 headline, gain 3.33).** With the D-He3 reactivity ×1.5 and D-D unchanged, the required τ_E falls from 1.28 s to **0.77 s** (×0.60).

## Method

- **Code.** `scripts/t328_polarised_budget.py` imports `t301_budget` and `t296_species` and never edits them. Two runtime hooks act in this process only:
  - the module density `tc.N` is set for each call;
  - a retention shift is applied on top of T-297's `alpha_at`.
- **(a) Same plasma.** The alpha birth rate and the ash rate (c["D"], c["a"]) scale by m = 1 + f²/2. So does the fast-alpha fraction r = n_fast/n. T_e and the exchange are re-solved by T-301's own solvers.
- **(b) Same 3 GW.** The density is n → s·n with s = m^−1/2, at fixed temperatures and geometry. Each density path is changed in the sealed code itself, not in the archived totals:

| Term | How it scales in (b) |
|---|---|
| `tc.N` (bremsstrahlung, synchrotron, exchange) | × s |
| K = nTV through ref["nt"] (direct, pumped and end-electron lines) | × s |
| Ion lifetimes | / s |
| Electron-closure target shape(x0)·d0 (an electron collision rate) | × s |
| Pump rate p | × s (flagged; p held is a sensitivity) |
| Burn rate per ion | × √m |
| r | × m (birth rate at 3 GW over n_e, per ion) |
| Thermal β | × s |

- **Pump scaling assumption.** T-298's entry rate v*/(√π R_T L_c) does not depend on density. The trapping probability per entry is taken as proportional to the collision rate.
- **Stressed-ledger terms with no density path.** The choke radiation is scaled ×s. The 28 MW peak and barrier and the 11 MW anchor are held (they are the desk's numbers).
- **Alpha inputs.** T-297's archived retention and its electron/ion split are the base. The sensitivity adds +5 and +10 points of f_g, with the extra heat split by the row's own h_e : h_i.
- **Allowance and room.** Allowance at Q 10 is 300·m MW in (a) and 300 MW in (b).
  - Clean rows: room = allowance − 40 − heating; Q = fusion/(40 + heating).
  - Stressed rows: room = allowance − total; room for the plug beam = allowance − (total − beam); Q = fusion/total.
  - The stressed total counts only positive species needs. Sinks are listed separately.
- **Neutron wall load.** 14.1/17.6 of fusion over the plasma side area 2V/a = 3100 m² (T-217's side-only convention; L = 300.08 m, a = 1.644 m).

**Regression.** At f = 0 the run reproduces T-301 bit for bit:
- 384 clean values (min-heating, D_i = 0 and electrons-only margins, T_e, D_e and D_i; 5/4/3/2.5 T × flat/S/M/Lg × R_p 0.3/coincident, helium 45 keV), worst difference 0;
- desk 24/M total 301.18 and machine least/M total 256.04 at T_e 21.615 keV, difference 0.

## (a) Same plasma, more fusion: stressed 3 T M rows (T-297 retention)

| f | Row | T_e (keV) | Fusion (MW) | Alpha heat (MW) | Heat e / i (MW) | Sink (MW) | Total (MW) | Allowance (MW) | Room (MW) | Plug-beam room (MW) | Q |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 24 keV desk | 24 | 3000 | 498.5 | 95.4 / 48.7 | 0 | 301.2 | 300 | −1.2 | 116.8 | 9.96 |
| 0.5 | 24 keV desk | 24 | 3375 | 560.8 | 63.6 / 38.5 | 0 | 259.1 | 337.5 | 78.4 | 196.4 | 13.0 |
| 0.8 | 24 keV desk | 24 | 3960 | 658.0 | 14.0 / 22.4 | 0 | 193.4 | 396 | 202.6 | 320.6 | 20.5 |
| 1 | 24 keV desk | 24 | 4500 | 747.7 | 0 / 7.6 | 31.9 e | 164.6 | 450 | **285.4** | 403.4 | 27.3 |
| 0 | least total | 21.61 | 3000 | 501.3 | 0 / 97.3 | 0 | 256.0 | 300 | 44.0 | 163.7 | 11.7 |
| 0.5 | least total | 22.42 | 3375 | 562.9 | 0 / 70.4 | 0 | 229.1 | 337.5 | 108.4 | 228.1 | 14.7 |
| 0.8 | least total | 23.65 | 3960 | 658.5 | 0 / 29.4 | 0 | 188.2 | 396 | 207.8 | 327.6 | 21.0 |
| 1 | least total | 24.5–24.75 | 4500 | 746.4 | 0 / 0 | 7.6 e | 158.8 | 450 | 291.2 | 411.0 | 28.3 |

Retention sensitivity at f = 1:
- +5 points: room 293.0 / 291.2 MW.
- +10 points: the same rooms, because the total is already at its support floor (157 / 158.8 MW). The sinks grow to 70–74 MW at +5 and 116–126 MW at +10.
- At f = 0, +10 points alone gives room +59.7 / +84.3 MW.

**Clean T-301 rows (R_p 0.3, helium 45 keV, min-heating solution), species heating (MW) at f = 0 → 1:**

| Pump | 5 T | 4 T | 3 T | 2.5 T |
|---|---|---|---|---|
| flat | 68.5 → 0 | 1.5 → 0 | 0 → 0 | 0 → 0 |
| S | 88.3 → 0 | 18.5 → 0 | 0 → 0 | 0 → 0 |
| M | 175.2 → 44.7 | 93.1 → 0 | 6.1 → 0 | 0 → 0 |
| Lg | 388.7 → 253.4 | 275.5 → 135.7 | 154.9 → 10.4 | 98.3 → 0 |

- All the heat goes to ions; the electrons are in surplus on this solution.
- At f = 1, the rows that still need external heating are 5 T M and 5 T Lg, plus Lg at 4 T and 3 T. Every other row needs none.
- Room at Q 10 for a row needing no heat: 410 MW at f = 1 against 260 MW at f = 0.
- Neutron wall load: 0.78 → 1.16 MW/m² at f = 1.
- T_e rises 1–4 keV, for example 3 T M from 23.2 to 27.1 keV.

## (b) Same 3 GW, density × (1 + f²/2)^−1/2: stressed 3 T M rows

| f | s | Row | T_e (keV) | Heat e / i (MW) | Sink (MW) | Exchange e (MW) | Total (MW) | Room (MW) | Plug-beam room (MW) | Template 170 hand n² / n (MW) | Template 88 self-off n² / n (MW) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 1 | 24 keV desk | 24 | 95.4 / 48.7 | 0 | −59.7 | 301.2 | −1.2 | 116.8 | 170 / 170 | 88 / 88 |
| 0.5 | 0.943 | 24 keV desk | 24 | 58.1 / 34.3 | 0 | −53.1 | 249.4 | 50.6 | 168.6 | 151 / 160 | 78 / 83 |
| 0.8 | 0.871 | 24 keV desk | 24 | 13.8 / 17.1 | 0 | −45.4 | 188.0 | 112.0 | 230.0 | 129 / 148 | 67 / 77 |
| 1 | 0.816 | 24 keV desk | 24 | 0 / 5.3 | 16.9 e | −40.0 | 162.3 | 137.7 | **255.7** | 113 / 139 | 59 / 72 |
| 0 | 1 | least total | 21.61 | 0 / 97.3 | 0 | −97.0 | 256.0 | 44.0 | 163.7 | 170 / 170 | 88 / 88 |
| 0.5 | 0.943 | least total | 22.38 | 0 / 63.3 | 0 | −74.6 | 222.1 | 77.9 | 197.7 | 151 / 160 | 78 / 83 |
| 0.8 | 0.871 | least total | 23.5–23.55 | 0 / 24.0 | 0 | −50.1 | 182.8 | 117.2 | 237.0 | 129 / 148 | 67 / 77 |
| 1 | 0.816 | least total | 24.44–24.5 | 0 / 0 | 4.6 e | −36.1 | 158.8 | 141.2 | **261.0** | 113 / 139 | 59 / 72 |

- **Plug columns are hand arithmetic.** They are not re-walked: T-308 is a GPU walker.
  - The n² column assumes plug density ∝ central density, with every collision bath ∝ density.
  - The n column holds τ_p.
- **Sensitivities at f = 1:**
  - Pump rate held (not ×s): plug-beam room 221.2 / 235.6 MW (T_e 24 / 23.1 keV).
  - Retention +5 / +10 points: 261.0 MW for both rows; the total sits on the support floor.
- **Other quantities at f = 1:**
  - Thermal β ×0.816 at fixed 24 keV, ×0.87 on clean 3 T M once the T_e rise is included.
  - Neutron wall load unchanged at 0.78 MW/m².
  - Clean 3 T M (R_p 0.3): T_e 26.9 keV, no external heat, end electrons 327 MW (402 at f = 0), exchange 17.9 MW (71.5), direct 14.6 (21.8), pumped 33.1 (49.6).

## One-liners

- **Plain density tandem (`notes/t285_plain_tandem.md`), 490–810 MW input at 3 GW (Q 3.7–6.1).** HAND ARITHMETIC: T-285's sum has no routine.
  - (a) Same plasma at f = 1: Q 5.6–9.2 on the same input, before crediting the extra alpha heat.
  - (b) Same 3 GW at 0.816 density: the input falls to 327–540 MW if every term scales as n², or 400–661 MW if as n.
  - So Q is 4.5–9.2 at best. Q 10 is still not reached on either way.
- **D-He3 (F-002 headline).** The routine was run: `zero_d_advanced_fuels.headline_unit("DHe3_50_50", "clean", "gain3.33")`, with `_sv_all`'s D-He3 entry ×1.5 at runtime and D-D unchanged.
  - Required τ_E at gain 3.33: 1.276 s → **0.765 s** (×0.600).
  - T_i optimum: 64.7 → 62.6 keV.

## What this does NOT touch

- the flute stabiliser;
- charge consistency of the plug (T-322 / T-325: no root in the monotone class; no positive-orbit mixture fits);
- thermal-ion transport in bends;
- ash;
- whether polarisation survives in the plasma at all: depolarisation by fluctuations, wall recycling and fuelling, which `notes/t329_polarised_fuel.md` is checking;
- the alpha retention change from the polarised birth pitch (T-327). Here it is only the +5 / +10 point sensitivity.

The rooms assume the stressed ledger's desk lines, T-300's beam, and the choke and support numbers as stated above.

## Files

[Script](../scripts/t328_polarised_budget.py) · [Tests](../tests/test_t328_polarised_budget.py) · [Data](./t328_polarised_budget.json)
