# Can deuterium supply its own helium fuel?

> **Fuel** · Deuterium with internally produced helium-3 and tritium[^1]\
> **Geometry** · Plant balance independent of layout, with mirror and dipole checks[^2]\
> **Operating point** · Reference field 10 T, plasma to magnetic pressure ratio β 0.4, wall reflectivity 0.95[^3]\
> **Last decision** · We carried the cycle into layout checks with the storage choice open.[^4] We later selected D–T[^5]\
> **Status** · Conditional

## In plain words

Deuterium–deuterium (D–D) fusion makes helium-3 in two ways: directly in one reaction branch, and indirectly as tritium from the other branch decays. We compared three ways to handle that tritium: store it until it decays into helium-3, export it elsewhere, or burn it straight away inside the reactor. Storing tritium returns only 25% of its eventual helium-3 flow after five years,[^6] whereas burning it in place sends 38% of fusion power into neutrons.[^1] We left the cycle choice open.[^7]

The catch with storage is the wait: a plant sized around the eventual helium-3 flow from decay starts life with almost none of it. Exporting the tritium avoids building a large store, but leaves less fusion energy per deuterium reaction. Burning it in the machine delivers energy right away at the cost of a larger neutron share.

Even a machine able to catch every cold triton (a tritium nucleus) still misses those that fuse while slowing down from birth energy. The exhaust must separate the remaining tritium from valuable helium-3 fuel while clearing spent ash. Our calculations put numbers on those duties, and we left the choice of cycle open.

## Design

In the equal-branch approximation, D–D fusion produces either a 2.45 MeV neutron plus helium-3, or a proton plus tritium; any subsequent D–T reaction produces a 14.1 MeV neutron [Wurzel2021, p. 3, Eqs. 1–3]. That higher neutron energy is why early tritium removal matters. The percentage of tritons burned and the percentage of fusion power carried by neutrons describe different quantities.

Our plant balance asks how long the plasma must hold its thermal energy, τ_E. At plant gain 1, the machine exports no net electricity; at gain 3.33, 30% of generated electricity recirculates inside the plant.[^8] Clean cases assume instant ash removal, and the storage case also assumes an established return flow of decay helium-3 with negligible thermal tritium burn.[^9]

|Tritium choice|Fusion power in neutrons|What the comparison assumes|
|---|---|---|
|Store for decay|5.6% ideal [Kesner2003, pp. 194 and 198, Eq. (1) and text accompanying Table 2], 8.08% with in-flight burn[^10]|Decay helium returns [Kesner2003, p. 198, Table 2 and accompanying text].|
|Export for other use|9.6% ideal, 12.7% with in-flight burn[^11]|Only the direct helium branch remains.|
|Burn in the machine|38%[^1]|The plant keeps the tritium for fusion.|

## Variant cards

### Full catalysis · Conditional

A fully catalysed D–D cycle burns both the tritium and the helium-3 it breeds, giving a strict benchmark for confinement calculations. We reproduced [Nevins1998] with full catalysis, equal ion and electron temperatures, no synchrotron radiation loss, and helium ash alone.[^12] Our corrected clean comparison gives a fusion triple product (density × temperature × energy confinement time) of 1.11 × 10²³ keV·s/m³ at 54 keV.[^13] That isolates the fuel choice under uniform rules, though any plant that also retains fusion protons has to carry their pressure too, so the ash convention must always be stated alongside the benchmark.

### Decay storage · Open

Extracting tritium and returning its decay helium-3 gives an ideal neutron share of 5.6% if no tritium burns before removal, whereas the published design study gives 7.9% once burn during slowing down is included [Kesner2003, p. 198, Table 2 and accompanying text]. Outside the machine, there is a long wait as well: the supply study estimates a 20-year lag before the helium-3 return rate reaches 66% of the tritium production rate [Stott2005, p. 1335]. That lag shapes both the initial fuel mix and the store size, leaving the plant heavily reliant on the direct helium-3 branch during early operation even with a store sized for eventual annual throughput.

### Discard or external use · Open

Exporting collected tritium leaves only the direct D–D branch to supply helium-3. Our preliminary energy check gives 12.8 MeV per D–D reaction compared with 22.0 MeV when decay helium returns,[^14] though the exported tritium remains usable elsewhere. That ratio measures the fuel energy foregone inside the plant, while turning it into a confinement target still requires the full radiation and heating balance. The original comparison gave 9.6% of power in neutrons for ideal removal;[^1] our audit’s higher share accounts for tritium that burns before collection.

### Burn in the machine · Conditional

Burning tritium in place skips the wait for decay helium, but the original comparison puts 38% of fusion power into neutrons,[^1] changing both where the power lands and how much heat is available from charged products. In our clean plant comparison, burning also demands longer confinement than storage. With ash retained for 5 τ_E at the reference point, even electrical break-even needs 1.85 s for burning against 1.52 s for storage,[^3] and neither figure exports net electricity.

### Lean self-supply · Conditional

A self-supplying machine has to match helium-3 burn to helium-3 production from deuterium. [Nicolas2026] notes a possible helium fraction limit of 0.16 for self-supply while assuming an equal mixture in its optimistic calculation [Nicolas2026, p. 1]. That fraction and the helium-to-deuterium ratio in our slowing calculation use different denominators. The comparison cannot isolate a composition effect on its own. Whatever mixture is chosen still has to be sustained by the fuel source, and we ruled out mixture tuning as a fix for self-supply.[^15]

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-128|How much tritium burns before collection?|[Bosch1992] D–T rate during slowing, different fuel mixtures, densities and temperatures|Burn fractions 9.7% in D alone, 7.2% at ³He:D of 0.15 and 3.3% for equal numbers at 60 keV.[^14]|Lab arithmetic|Preliminary, case comparison|
|T-129|How much time is available in the ring?|Local slowing estimate at the [Kesner2003] density|About 0.19 s to reach 400 keV.[^16]|Hand estimate|Preliminary, dipole only|
|T-131|Does the pump retain the catalysed fuel?|300 m mirror, 6 m barrier, trapped/passing ≤1.0[^17]|Best fuel drain time 5.68 s, lower 95% bound 4.95 s.[^17]|Computed by lab|Preliminary, pump only|
|T-132|How much neutron power remains?|Include 7% in-flight burn at 40 keV from [Kesner2003][^10]|Neutrons carry 8.08% of fusion power with storage and 12.7% with export.[^10]|Hand check of balance|Verified audit, conditional shares|
|T-133|How do storage and burning compare?|Clean thermal plant at the reference point|Gain 3.33 needs 1.73 s stored and 2.14 s burned. Ignition needs 2.15 and 2.78 s respectively.[^3]|Computed by lab|Verified balance|
|T-134|Can the stored cycle tolerate retained ash?|Idealised β = 1, 10 T, zero internal field, ash held for 8/3 of the energy lifetime[^18]|Ignition at 1.02 s and gain 3.33 at 0.793 s.[^18]|Computed by lab|Preliminary scenario only|
|T-137|What does confined product pressure cost?|Same stored cycle, field and ash residence as the zero-internal-field case|Including product pressure raised the confinement time required for the same gain from 0.793 to 0.891 s.[^19]|Computed by lab|Preliminary|

## What stopped it

**Killer 10, supply.** Our original hand estimate puts the stored tritium inventory at about 400 kg per GW of fusion power, assuming 21 kg produced per GW-year.[^1] The audit’s alternative estimate uses about 19 kg per GW-year and gives about 340 kg.[^20] Only 25% of the eventual helium-3 return arrives after 5 years,[^21] and the store has no agreed acceptance limit.

**Killer 12, species overlap.** Tritium and helium-3 have the same mass number and different charges. Thermal tritium burns in about 1.6 s compared with about 25 s for helium-3 fuel. Our hand estimate calls for roughly 100-fold preferential removal of tritium.[^22] Moreover, in the preliminary D-only and lean-helium cases, 53–54% of in-flight tritium burn happens above 400 keV,[^14] and 0.62 in the equal mixture[^23]—well beyond what a thermal exhaust can catch.

**Killer 5, ash inventory.** At the reference point with ash held for 5 τ_E, neither the stored nor the burned cycle reached gain 3.33 in our corrected search.[^3] The more favourable high-pressure screen changes both the internal field and the ash assumption, and omitted confined product pressure.[^18]

## What would reopen it

We left acceptance of the tritium store to a future machine-level decision.[^1] The immediate separation check is whether a triton pump can act within 0.1–0.3 s of birth for the general proposal.[^24] The dipole faces a tighter window; both its drift calculation and the mirror wave test sit in dossier 31, and either approach must retain helium-3 fuel across repeated passes.

## Corrections along the way

- Our original term “discard” meant removing tritium for external use, and its neutron share omitted in-flight burn; use the audit shares above when in-flight burn is included.[^25]
- We initially estimated that tritons slowed down in milliseconds, whereas in the D-only and lean-helium cases reaching 400 keV took 0.39–0.53 s.[^14] The equal-mixture comparison also shifted the deuterium density and both temperatures.[^26]
- Proposed centrifugal separation by rotation cut the trace density by only a factor of 1.8–4.2 once electric charge was accounted for.[^27]
- Our earlier search missed narrow solutions: with ash held for 5 τ_E and 0.5% oxygen, the corrected gain-1 confinement times are 2.02 s stored and 2.85 s burned.[^3]
- In the [Nevins1998] comparison, the maximum helium-ash confinement time for ignition depends on impurities: our audit found 2.12 τ_E with impurities and helium ash alone, and 4.0 τ_E without impurities.[^28]

## Trace

This chapter covers tests T-128–134 and T-137; decisions D22–23 and D37; and entries C11-V1–V3, R78–79, R82–85 and R91–97.[^29] Drivers include scripts/check_council11_round2.py, scripts/check_stage3a_door.py, scripts/zero_d_advanced_fuels.py, scripts/screen_high_beta_layouts.py and scripts/screen_closed_line_heirs.py. See [Kesner2003, p. 198, Table 2], [Nevins1998][^30] and [Stott2005, p. 1335].

[^1]: [records/LAB_RECORD.md, line 1194](../../records/LAB_RECORD.md?plain=1#L1194)
[^2]: [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195)
[^3]: [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242)
[^4]: [records/LAB_RECORD.md, line 1194](../../records/LAB_RECORD.md?plain=1#L1194), [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195)
[^5]: [records/LAB_RECORD.md, line 1209](../../records/LAB_RECORD.md?plain=1#L1209)
[^6]: [records/LAB_RECORD.md, line 1194](../../records/LAB_RECORD.md?plain=1#L1194), [findings/zero_d_audit_T132.md, line 62](../../findings/zero_d_audit_T132.md?plain=1#L62), [records/LAB_RECORD.md, line 912](../../records/LAB_RECORD.md?plain=1#L912)
[^7]: [records/LAB_RECORD.md, line 1194](../../records/LAB_RECORD.md?plain=1#L1194), [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195), [records/LAB_RECORD.md, line 1209](../../records/LAB_RECORD.md?plain=1#L1209)
[^8]: [records/LAB_RECORD.md, line 241](../../records/LAB_RECORD.md?plain=1#L241)
[^9]: [findings/zero_d_audit_T132.md, line 61](../../findings/zero_d_audit_T132.md?plain=1#L61), [findings/zero_d_audit_T132.md, line 62](../../findings/zero_d_audit_T132.md?plain=1#L62)
[^10]: [findings/zero_d_audit_T132.md, line 60](../../findings/zero_d_audit_T132.md?plain=1#L60)
[^11]: [records/LAB_RECORD.md, line 237](../../records/LAB_RECORD.md?plain=1#L237), [records/LAB_RECORD.md, line 1194](../../records/LAB_RECORD.md?plain=1#L1194), [findings/zero_d_audit_T132.md, line 60](../../findings/zero_d_audit_T132.md?plain=1#L60)
[^12]: [findings/zero_d_audit_T132.md, line 70](../../findings/zero_d_audit_T132.md?plain=1#L70)
[^13]: [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242), [findings/README.md, line 216](../../findings/README.md?plain=1#L216)
[^14]: [records/LAB_RECORD.md, line 237](../../records/LAB_RECORD.md?plain=1#L237)
[^15]: [records/LAB_RECORD.md, line 906](../../records/LAB_RECORD.md?plain=1#L906)
[^16]: [records/LAB_RECORD.md, line 238](../../records/LAB_RECORD.md?plain=1#L238)
[^17]: [records/LAB_RECORD.md, line 240](../../records/LAB_RECORD.md?plain=1#L240)
[^18]: [records/LAB_RECORD.md, line 243](../../records/LAB_RECORD.md?plain=1#L243)
[^19]: [records/LAB_RECORD.md, line 246](../../records/LAB_RECORD.md?plain=1#L246)
[^20]: [findings/zero_d_audit_T132.md, line 62](../../findings/zero_d_audit_T132.md?plain=1#L62)
[^21]: [records/LAB_RECORD.md, line 912](../../records/LAB_RECORD.md?plain=1#L912)
[^22]: [findings/zero_d_audit_T132.md, line 61](../../findings/zero_d_audit_T132.md?plain=1#L61)
[^23]: [findings/council11_round2_checks.json, line 81](../../findings/council11_round2_checks.json?plain=1#L81)
[^24]: [records/LAB_RECORD.md, line 729](../../records/LAB_RECORD.md?plain=1#L729)
[^25]: [records/LAB_RECORD.md, line 1194](../../records/LAB_RECORD.md?plain=1#L1194), [findings/zero_d_audit_T132.md, line 60](../../findings/zero_d_audit_T132.md?plain=1#L60)
[^26]: [findings/council11_round2_checks.json, line 37](../../findings/council11_round2_checks.json?plain=1#L37), [findings/council11_round2_checks.json, line 39](../../findings/council11_round2_checks.json?plain=1#L39), [findings/council11_round2_checks.json, line 40](../../findings/council11_round2_checks.json?plain=1#L40), [findings/council11_round2_checks.json, line 66](../../findings/council11_round2_checks.json?plain=1#L66), [findings/council11_round2_checks.json, line 68](../../findings/council11_round2_checks.json?plain=1#L68), [findings/council11_round2_checks.json, line 69](../../findings/council11_round2_checks.json?plain=1#L69)
[^27]: [records/LAB_RECORD.md, line 900](../../records/LAB_RECORD.md?plain=1#L900)
[^28]: [findings/zero_d_audit_T132.md, line 78](../../findings/zero_d_audit_T132.md?plain=1#L78), [findings/zero_d_audit_T132.md, line 81](../../findings/zero_d_audit_T132.md?plain=1#L81)
[^29]: [records/LAB_RECORD.md, line 728](../../records/LAB_RECORD.md?plain=1#L728), [records/LAB_RECORD.md, line 730](../../records/LAB_RECORD.md?plain=1#L730), [records/LAB_RECORD.md, line 897](../../records/LAB_RECORD.md?plain=1#L897), [records/LAB_RECORD.md, line 912](../../records/LAB_RECORD.md?plain=1#L912)
[^30]: [records/LAB_RECORD.md, line 908](../../records/LAB_RECORD.md?plain=1#L908)
