# Can neutron heat or isotope sales pay for a plain tandem mirror?

> **Fuel** · Deuterium and tritium, with a pure deuterium breeder comparison[^1]\
> **Geometry** · Plain tandem mirror with coincident or separated magnetic and electric peaks[^1]\
> **Operating point** · Fusion power 3 GW, length 300 m, ions at 30 keV[^2]\
> **Last decision** · We parked the on-site hybrid (D55).[^3] We closed the plain tandem (T-377, D58) after the pulsed helium purge failed[^4]\
> **Status** · Conditional

## In plain words

None of the four original blanket products — electricity export, recirculated power, process steam, or start-up tritium — survived once we lowered the electric barrier to let helium ash out. We closed the plain tandem host and parked the on-site fusion–fission hybrid, whose reference case required more fission heat than an ordinary critical reactor for the same net electricity in our unchecked hand comparison.[^5]

Most of the saleable output in these concepts starts as fusion neutron energy. A blanket wrapped around the plasma could turn that energy into process heat, breed tritium for another plant, or multiply heat through subcritical fission. Each product sets its own ceiling on what the mirror can afford to spend on heating and beams.

Our earliest budgets assumed spent helium could leave on demand. In the model, the electric plug holds helium especially tightly because each helium nucleus carries twice the charge of a fuel ion.[^6] Lowering the plug lets helium out, but it lets so much fuel escape with it that the replacement and heating bills break every product in the original set.

A simpler neutron driver could still feed a fission blanket to export electricity. Even so, at equal net electrical output, the reference critical reactor needed less fission heat — and turning up the blanket's fission multiplication left that gap unchanged.

## Design

Our plant model keeps ion and electron heat accounts separate, giving no credit for spare ion heat. The barrier ratio x is a fuel ion's electric climb divided by its thermal energy, and κ counts extra electron–ion pairs leaving through the ends per incoming beam atom.[^7] Case P puts the electric and magnetic peaks together at κ = 0, while Cases S and F separate them at κ = 0.5 and 1 respectively.[^8]

For the fusion–fission hybrid hand estimate, let P_beam be the launched beam power, Q the fusion power divided by P_beam, η the beam drive efficiency, w the other electrical site load divided by P_beam, and r the share of beam heat available to the turbine. With common site loads and an equal 0.40 thermal-to-electric efficiency, the hybrid's excess fission heat over a critical reactor is **P_beam[(1/η + w)/0.40 − r − Q]**.[^9] The blanket multiplication factor M (which includes the original neutron heat) cancels out completely once both plants deliver the same net electricity.

|Product test|Requirement|
|---|---|
|Electricity export|Above 3 times purchases at M ≤ 8[^10]|
|Recirculation|Purchases ≤0.25 of gross generation at M ≤ 6[^11]|
|Process steam|Steam heat to purchased electricity ≥1.10[^12]|
|Start-up tritium|Absorbed heating including stability ≤800 MW[^13]|

## Variant cards

### Fission multiplication · Hypotheses parked

The electricity-export target required exporting more than 3 times purchased power at M ≤ 8,[^10] while the recirculation target capped purchases at 0.25 of gross generation at M ≤ 6.[^11] Both assumed the blanket could actually deliver that multiplication, and both passed on selected power balances before ash removal was charged. A compact hybrid missed its own target too: at full beam current cost, its gain was 1.01 against 2.65 required.[^1] The equal-output fission-heat comparison gives an independent reason to park on-site hybrid power generation.

### Process steam · Conditional hypothesis

The steam product values high-temperature heat from the neutron blanket above cooler waste heat recovered elsewhere, and it applies different electrical efficiencies to beams and other heaters. Because of that, the plasma temperature that maximises steam sales differs from the one that minimises absorbed input power. The target ratio of steam heat to purchased electricity was 1.10.[^12] At the refined coincident ash cap, the best ratios came out to 0.701 without the stability allowance and 0.684 with it[^14] — falling short even when optimised specifically for steam.

### Tritium start-up supply · Conditional hypothesis

A breeding blanket first has to replace the tritium burned on site; only the surplus can be sold to start other plants. The quoted 35.3 kg/y output assumes a tritium breeding ratio of 1.3 and 70% plant availability as inputs to the sale calculation.[^15] The proposal capped total absorbed ion and electron heating at 800 MW including stability.[^13] Even meeting that cap can still leave the site buying grid electricity, because beam injectors and heaters draw more electrical power than they deposit in the plasma.[^16]

### Pure deuterium breeder · Hypothesis rejected

An alternative breeder would make tritium from pure deuterium reactions. Burning some of that newly bred tritium in the plasma lifts fusion energy but leaves less to sell. On coincident peaks at κ = 0, fusion gain Q reached only 0.029 before re-burn and 0.033 with 7% re-burn[^17] against the proposed 0.40.[^18] That calculation borrowed deuterium lifetimes from a D–T background: at 7% re-burn it understates product charge by about 1.6% of reaction charge and weights the pair debit (the charge for extra electron loss current and plug-climb energy[^19]) as D–T, with an unknown effect on the rounded result,[^20] while a pure deuterium background remains unchecked.[^21] Even a more generous upper bound that removed plug costs altogether and pooled ion and electron heat topped out at Q = 0.24[^22] — failing before any isotope-recovery efficiency is even charged.

### Compact tritium sale · hypothesis rejected

A separate proposal for a shorter, 50 m driver credited both net tritium breeding and reaction heat, setting its sale-price target at κ = 0.5.[^23] The attractive initial price had come from the favourable end of the beam-current range. Re-running the optimisation at the specified κ = 0.5 gave 289.25 MW against 264 MW allowed (289.21 MW on a doubled grid),[^23] putting the estimated minimum sale price at 13.4 million USD/kg against a 12 million USD/kg ceiling.[^23] The assumed breeding ratio with structural material present still needs independent evidence.[^24]

### Hydrogen · hypothesis rejected

This proposed blanket splits heat by temperature, routing high-temperature blanket heat to hydrogen production and cooler heat to on-site electricity generation. Comparing hydrogen chemical energy with net purchased electricity gave a ratio of 2.17 at κ = 0, falling to 1.50 at κ = 0.5 against a 1.8 target.[^25] Electricity already recycled on site can only be counted once. Reopening this option requires either a better measured price or an explicitly revised product.[^24]

### Off-site fleet credit · hypothesis held

A thorium fuel factory could claim credit for electricity generated later in off-site reactors burning its fuel. That unchecked hand estimate relied on crediting multiple downstream fuel generations; restricting credit to the first generation cut the claimed output from 3063 to approximately 919 MWe,[^26] while the fusion site itself remained a net importer of grid power. Any fleet comparison requires independent evidence for downstream generation and accounting that prevents double counting. We did not build the calculation, and decision D55 assigned it low priority.[^27]

### Capture heat without fission · hypothesis open

Exothermic neutron captures could boost thermal power alongside direct electrical recovery from escaping ions, with a proposed cap on recirculated electricity of 35%.[^28] The available exhaust current on Case P passed the first screen, requiring at least 0.28 direct-conversion efficiency and the neutron budget must still support a tritium breeding ratio of at least 1.05.[^28] Every neutron lost to structure cannot also drive the intended capture, and the current ceiling leaves both the neutron balance and helium exhaust unresolved.

### Simple neutron driver · Parked

Published gas-dynamic trap and multiple-mirror models [Yurov2016, pp. 1–4, Table 1, Figs. 2–3] give gains of 0.040 and 0.160 at 20 m and 100 MW.[^29] A short high-field mirror looked stronger: from the simulation's neutron output and launched beam power [Forest2024, Figs. 6–7], we estimated Q ≈ 0.75 by hand.[^30] The paper itself quotes gain using only absorbed beam power in the denominator and prints differing deposition figures in its text and caption.[^30] Keeping everything on the launched-power basis, even this favourable case still misses fission-fuel parity.

### Waste burning · Unpursued

Destroying nuclear waste could carry value separate from electricity sales. At Q = 0.75, 10 MW launched power, M = 40, and 0.50 drive efficiency,[^31] the reference hybrid required 234 MWth (megawatts of thermal power) of fission heat against 202 MWth for a critical reactor delivering the same net electricity.[^32] That hand comparison sizes the extra fission heat without estimating a destruction rate for any specific waste stream. Decision D55 noted the possible service and parked the hybrid;[^3] our records contain no priced waste-burning case or demonstrated benefit to offset the extra fuel burn.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-350|Can a different product pay for the tandem?|Recover the earlier balance, vary beam current and optimise temperature and barrier|All four product tests passed at selected settings assuming free helium removal.[^1]|Computed|Verified arithmetic, preliminary products|
|T-362|Can helium leave naturally?|Axial escape of trace helium with ion scattering, mesh refinement|Axial lifetimes on P/S/F were 85 / 2,254 / 1,993 s against 8.17 s for 5% ash.[^6]|Computed|Verified in model, preliminary physics|
|T-362|Can excess ion heat leave cheaply, and how much helium slows down?|Rebalance current with extra fuel loss, then double slowing steps|The handoff counts the fraction of birth alphas reaching 45 keV.[^33] P cost 2.29 MW of electron exhaust per MW dumped, and thermal handoff on S was 0.730.[^34]|Computed|Verified heat accounting, handoff drift reported without a pass criterion[^35]|
|T-376|Does the separated boundary survive refinement?|Independent axial operator, exact edge cuts against staircase and sphere controls|At x = 2 ash was 0.052331[^36] against 0.05, a 4.7% excess.[^37]|Computed|Excluded in axial model|
|T-376|What does the refined coincident limit cost?|Recover the old price, substitute the existing refined cap at κ = 0[^38]|The previous cap was x = 1.67912 and the stabilising power allowances were 0 and 50 MW.[^39] At x = 1.65740 least input was 1,326.4 MW and all four tests failed at both anchor settings.[^14]|Computed|Model result|
|T-363|Can direct recovery support heat from neutron capture without fission or improve sales?|Current ceiling, compact price optimisation and hydrogen balance|Capture heat needed 165 MWe at M = 1.8 and compact tritium missed by a factor of 1.12.[^40]|Computed|Verified first screen, preliminary products|
|T-367|Can a simpler driver save fission fuel?|Equal net electricity, all beam heat recovered (r = 1), no extra loads (w = 0)[^41]|Fuel parity needs Q ≥ 4 at 50% drive efficiency or 9 at 25%.[^3]|Hand estimate|Unchecked, parked|

## What stopped it

**Killer 5, ash inventory**.[^42] Once the barrier is lowered enough for natural axial helium escape, even the separated-peaks minimum requires 1,602 MW against 1,042 MW for the loosest product input ceiling.[^43] Those minima sit at the electron-temperature floor with κ = 0,[^34] and the beam model remains unvalidated below x = 2.[^34]

**Killer 6, current cost**.[^44] On Case S with a 50 MW stability allowance, only the electricity-export test passed even before enforcing the ash cap.[^45] Equal-output fission fuel burn and individual sale prices do not have separate numbered killers.

## What would reopen it

Reopening the tandem product cases requires demonstrating selective helium removal of 0.11–0.12 s⁻¹ with replacement fuel, current, and heating all paid.[^46] Because the adverse pulsed purge missed the power limit under both fuel-heat conventions,[^47] we closed the plain tandem (D58),[^4] leaving its products conditional until a working host exists.[^48] The fusion–fission hybrid would reopen for an independent subcritical value case or better fuel utilisation.[^49]

## Corrections along the way

- In the plant ledger check (T-350), we replaced the compact hybrid's assumed 95 MW input[^50] with 347 MW at κ = 1 and 210 MW at κ = 0,[^51] and rejected the proposed pure-deuterium gain.[^52]
- The helium-debt calculation (T-362, D54) made every earlier product pass conditional on ash removal.[^48]
- The cut-boundary check (T-376) replaced the earlier 0.0516 separated ash estimate, showing the earlier extrapolation understated axial lifetime by 1.4%.[^37] A follow-up check (T-381) corrected the cell average to 8.56 s without changing the midpoint, staircase, or repriced bill;[^53] here the staircase method puts zero at the next cell centre while the midpoint method samples coefficients halfway to the true boundary.[^54]
- The earlier 1,281 MW power price used the looser coincident barrier cap.[^34] We repriced the existing refined cap at x = 1.65740 (T-376), while the independent boundary calculation tested the separated point without recomputing either cap.[^55]

## Trace

T-350, T-362, T-363, T-367 and T-376. D54, D55 and D58. Hypotheses C18-02 and C19-14/16/17/23, R194–R196 and R208.[^56]

Drivers under scripts/ are t350_plant_ledger.py, t362_helium_debt.py, t363_council19_screens.py and t376_helium_debt_checks.py. The driver comparison (T-367) used [Yurov2016, pp. 1–4, Table 1, Figs. 2–3],[^57] and [Forest2024, Figs. 6–7].[^58]

[^1]: [records/LAB_RECORD.md, line 461](../../records/LAB_RECORD.md?plain=1#L461)
[^2]: [findings/t350_plant_ledger.md, line 29](../../findings/t350_plant_ledger.md?plain=1#L29)
[^3]: [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227)
[^4]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^5]: [notes/t367_simple_driver_hybrid_spec.md, line 41](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L41), [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^6]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^7]: [findings/t350_plant_ledger.md, line 34](../../findings/t350_plant_ledger.md?plain=1#L34), [findings/t350_plant_ledger.md, line 36](../../findings/t350_plant_ledger.md?plain=1#L36), [notes/t285_plain_tandem.md, line 12](../../notes/t285_plain_tandem.md?plain=1#L12), [notes/t285_plain_tandem.md, line 205](../../notes/t285_plain_tandem.md?plain=1#L205)
[^8]: [findings/t362_helium_debt.md, line 33](../../findings/t362_helium_debt.md?plain=1#L33), [findings/t362_helium_debt.md, line 34](../../findings/t362_helium_debt.md?plain=1#L34), [findings/t362_helium_debt.md, line 35](../../findings/t362_helium_debt.md?plain=1#L35), [scripts/t362_helium_debt.py, lines 53–54](../../scripts/t362_helium_debt.py?plain=1#L53-L54)
[^9]: [records/LAB_RECORD.md, line 478](../../records/LAB_RECORD.md?plain=1#L478), [notes/t367_simple_driver_hybrid_spec.md, line 39](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L39), [notes/t367_simple_driver_hybrid_spec.md, line 41](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L41)
[^10]: [findings/t350_plant_ledger.md, line 110](../../findings/t350_plant_ledger.md?plain=1#L110)
[^11]: [findings/t350_plant_ledger.md, line 111](../../findings/t350_plant_ledger.md?plain=1#L111)
[^12]: [findings/t350_plant_ledger.md, line 112](../../findings/t350_plant_ledger.md?plain=1#L112)
[^13]: [findings/t350_plant_ledger.md, line 113](../../findings/t350_plant_ledger.md?plain=1#L113)
[^14]: [findings/t376_helium_debt_checks.md, line 49](../../findings/t376_helium_debt_checks.md?plain=1#L49)
[^15]: [findings/t350_plant_ledger.md, line 118](../../findings/t350_plant_ledger.md?plain=1#L118)
[^16]: [findings/t350_plant_ledger.md, line 115](../../findings/t350_plant_ledger.md?plain=1#L115), [findings/t350_plant_ledger.md, line 116](../../findings/t350_plant_ledger.md?plain=1#L116)
[^17]: [findings/t350_plant_ledger.md, line 149](../../findings/t350_plant_ledger.md?plain=1#L149), [findings/t350_plant_ledger.md, line 151](../../findings/t350_plant_ledger.md?plain=1#L151), [findings/t350_plant_ledger.md, line 153](../../findings/t350_plant_ledger.md?plain=1#L153)
[^18]: [findings/t350_plant_ledger.md, line 157](../../findings/t350_plant_ledger.md?plain=1#L157)
[^19]: [findings/t350_plant_ledger.md, line 36](../../findings/t350_plant_ledger.md?plain=1#L36), [findings/t350_plant_ledger.md, line 252](../../findings/t350_plant_ledger.md?plain=1#L252)
[^20]: [findings/t350_plant_ledger.md, line 252](../../findings/t350_plant_ledger.md?plain=1#L252)
[^21]: [findings/t350_plant_ledger.md, line 147](../../findings/t350_plant_ledger.md?plain=1#L147)
[^22]: [findings/t350_plant_ledger.md, line 11](../../findings/t350_plant_ledger.md?plain=1#L11)
[^23]: [records/LAB_RECORD.md, line 1009](../../records/LAB_RECORD.md?plain=1#L1009)
[^24]: [report/audit/evidence_for_release.md, line 7](../audit/evidence_for_release.md?plain=1#L7)
[^25]: [records/LAB_RECORD.md, line 1023](../../records/LAB_RECORD.md?plain=1#L1023)
[^26]: [report/audit/evidence_for_release.md, line 6](../audit/evidence_for_release.md?plain=1#L6)
[^27]: [records/LAB_RECORD.md, line 1011](../../records/LAB_RECORD.md?plain=1#L1011), [records/LAB_RECORD.md, line 1227](../../records/LAB_RECORD.md?plain=1#L1227)
[^28]: [records/LAB_RECORD.md, line 1010](../../records/LAB_RECORD.md?plain=1#L1010)
[^29]: [records/LAB_RECORD.md, line 478](../../records/LAB_RECORD.md?plain=1#L478), [notes/t367_simple_driver_hybrid_spec.md, line 9](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L9), [notes/t367_simple_driver_hybrid_spec.md, line 14](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L14), [notes/t367_simple_driver_hybrid_spec.md, line 15](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L15)
[^30]: [notes/t367_simple_driver_hybrid_spec.md, line 21](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L21)
[^31]: [records/LAB_RECORD.md, line 478](../../records/LAB_RECORD.md?plain=1#L478)
[^32]: [notes/t367_simple_driver_hybrid_spec.md, line 41](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L41)
[^33]: [findings/t362_helium_debt.md, lines 93–101](../../findings/t362_helium_debt.md?plain=1#L93-L101), [findings/t362_helium_debt.md, line 144](../../findings/t362_helium_debt.md?plain=1#L144)
[^34]: [records/LAB_RECORD.md, line 473](../../records/LAB_RECORD.md?plain=1#L473)
[^35]: [findings/t362_helium_debt.md, line 109](../../findings/t362_helium_debt.md?plain=1#L109)
[^36]: [findings/t376_helium_debt_checks.md, line 33](../../findings/t376_helium_debt_checks.md?plain=1#L33)
[^37]: [findings/t376_helium_debt_checks.md, line 3](../../findings/t376_helium_debt_checks.md?plain=1#L3)
[^38]: [findings/t376_helium_debt_checks.md, line 44](../../findings/t376_helium_debt_checks.md?plain=1#L44)
[^39]: [findings/t376_helium_debt_checks.md, line 44](../../findings/t376_helium_debt_checks.md?plain=1#L44), [findings/t376_helium_debt_checks.md, line 46](../../findings/t376_helium_debt_checks.md?plain=1#L46)
[^40]: [records/LAB_RECORD.md, line 476](../../records/LAB_RECORD.md?plain=1#L476)
[^41]: [notes/t367_simple_driver_hybrid_spec.md, line 39](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L39), [notes/t367_simple_driver_hybrid_spec.md, line 41](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L41)
[^42]: [report/killers.md, line 27](../killers.md?plain=1#L27)
[^43]: [findings/t362_helium_debt.md, line 7](../../findings/t362_helium_debt.md?plain=1#L7)
[^44]: [report/killers.md, line 31](../killers.md?plain=1#L31), [report/killers.md, line 264](../killers.md?plain=1#L264), [report/killers.md, line 360](../killers.md?plain=1#L360)
[^45]: [findings/t350_plant_ledger.md, line 3](../../findings/t350_plant_ledger.md?plain=1#L3), [findings/t350_plant_ledger.md, lines 108–113](../../findings/t350_plant_ledger.md?plain=1#L108-L113)
[^46]: [findings/t362_helium_debt.md, line 8](../../findings/t362_helium_debt.md?plain=1#L8), [report/killers.md, line 27](../killers.md?plain=1#L27)
[^47]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [findings/t377_pulsed_purge.md, line 62](../../findings/t377_pulsed_purge.md?plain=1#L62)
[^48]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^49]: [notes/t367_simple_driver_hybrid_spec.md, line 41](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L41), [notes/t367_simple_driver_hybrid_spec.md, line 73](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L73)
[^50]: [findings/t350_plant_ledger.md, line 74](../../findings/t350_plant_ledger.md?plain=1#L74)
[^51]: [findings/t350_plant_ledger.md, line 135](../../findings/t350_plant_ledger.md?plain=1#L135), [findings/t350_plant_ledger.md, line 136](../../findings/t350_plant_ledger.md?plain=1#L136)
[^52]: [findings/t350_plant_ledger.md, line 75](../../findings/t350_plant_ledger.md?plain=1#L75)
[^53]: [findings/t376_helium_debt_checks.md, line 12](../../findings/t376_helium_debt_checks.md?plain=1#L12)
[^54]: [findings/t376_helium_debt_checks.md, lines 10–12](../../findings/t376_helium_debt_checks.md?plain=1#L10-L12)
[^55]: [records/LAB_RECORD.md, line 487](../../records/LAB_RECORD.md?plain=1#L487)
[^56]: [report/audit/evidence_for_release.md, line 293](../audit/evidence_for_release.md?plain=1#L293), [records/LAB_RECORD.md, line 1009](../../records/LAB_RECORD.md?plain=1#L1009), [records/LAB_RECORD.md, line 1011](../../records/LAB_RECORD.md?plain=1#L1011), [records/LAB_RECORD.md, line 1023](../../records/LAB_RECORD.md?plain=1#L1023)
[^57]: [notes/t367_simple_driver_hybrid_spec.md, line 9](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L9)
[^58]: [notes/t367_simple_driver_hybrid_spec.md, line 19](../../notes/t367_simple_driver_hybrid_spec.md?plain=1#L19)
