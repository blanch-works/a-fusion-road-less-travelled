# How much electricity could a tandem mirror recover from its exhaust?

> **Fuel** · Deuterium and tritium[^1]\
> **Geometry** · Plain tandem with coincident (P) or separated (S, F) peaks[^2]\
> **Operating point** · S fuel current 349 A at a collector bias of 403 kV[^3]\
> **Last decision** · We retained direct collection and rejected the injector rail (D54).[^4] We closed the plain tandem (T-377, D58) after the pulsed helium purge failed[^5]\
> **Status** · Conditional

## In plain words

Direct electrical recovery from escaping fuel ions still clears the plant's electrical target on paper, but helium accumulation closed the host tandem, leaving the collector a conditional subsystem without a working machine.[^6] For Case S, collecting the escaping fuel alone requires at least 47.1% or 63.9% conversion efficiency depending on how we charge lost steam output,[^7] whereas wiring a collector rail straight to the beam injector cannot absorb the claimed saving.

Ions leaving a mirror still carry plenty of kinetic energy. Making them climb an electric retarding field on the way to a collector plate slows them down and delivers electric current at high voltage. The simplest promising layout collects only the escaping fuel and meets the electrical mark on paper even with conversion losses.

Where that recovered current goes matters. A collector wired straight to a beam injector can save no more power than the injector actually draws, and the proposed saving was larger than the entire injector load. Recycling spent beam ions back into the central cell likewise depends on how often collisions scatter them inward before they slow down.

Every recovery scheme also presumes a running plasma. Because the same electric barrier that holds fuel in traps thermal helium ash, we tried brief plug openings and cleared the ash; with a gradual refill, the adverse case exceeded budget under both ways of charging for stored fuel heat.[^8] Direct collection therefore remains a conditional subsystem until a viable host exists.[^6]

## Design

We first reproduced the baseline absorbed powers of 396 MW on P, 762 MW on S, and 896 MW on F,[^9] then split the exhaust into three streams: escaping fuel, helium charge, and surviving beam current.[^10] Each stream's usable voltage is set by its energy per unit charge, and the retarding gap must pass the full current without reflecting incoming ions. We split the collector footprint between both ends and applied a multi-species Child–Langmuir space-charge limit — the maximum current density before built-up ion charge repels new arrivals.[^11] On the thermal side, our two steam accounts deduct heat either for the electricity actually recovered or for the full electrical work taken out at the retarding stage, while whatever kinetic energy remains still goes to heat.[^12]

## Variant cards

### Fuel-only end conversion · Conditional hypothesis

Escaping fuel ions arrive with enough energy per charge to climb the proposed retarding stage. On Case S, collecting that fuel stream alone supplies the collector, and a 2 m reference gap[^13] carries the calculated current under the assumed magnetic expansion. Relying only on fuel makes the scheme relatively insensitive to what happens to the spent beam. What remains open is how returning electrons alter the electric field inside the gap — whether a virtual barrier forms there — and how much net electrical power reaches the terminals under a steady load.

### All-charge conversion · Conditional hypothesis

On Case F, the appeal of a single common terminal is its large total current: the calculation credits 1,072 A.[^14] That figure includes surviving beam ions whose fate also feeds into the plasma power balance, so the two budgets either include or omit the outgoing beam contribution at κ = 1.[^14] Dropping the beam contribution pushes the electrical return below target. A useful validation would track those beam ions all the way to the collector and account for their remaining energy; full current can be credited only on the branch that actually delivers them to the plate.

### Graded rings and magnetic stripping · Open hypotheses

Because different species arrive with different energies per charge, a set of stepped electrodes at graded voltages could harvest current at several levels and leave less waste heat on final impact. Our ring calculation assigns each species its mean wall energy.[^15] A separate magnetic-stripper concept would first split particle trajectories in a cusp (a magnetic separator) before sending them to staged plates, aiming to keep electrons leaking into the positive collector below 2% of the electron current.[^16] So far, the collector model does not track particles through the cusp and leaves the plasma potential under graded bias unresolved.[^16]

### Collector rail · Refuted hypothesis

Wiring the collector straight to the beam injector saves power according to how closely supply and demand match at the same voltage. Even all 920 A at 403 kV produces only 371 MW gross — a factor of 1.09 short of the 406 MWe target[^17] — and an injector drawing less than that leaves spare current stranded on the rail. Counting the whole stream as displaced grid purchases requires another load to take the surplus. Even granting ideal substitution at the injector, the rail misses its target, leaving the separate fuel collector to serve a different load.

### Spent-beam fuelling · Marginal hypothesis

An injected deuteron can scatter into the narrow cone of directions that leads back into the central cell. Our simulation removes the ion on first entry, granting perfect capture.[^18] Stopping the slowing calculation at 45 keV yields 328 A, or 330 A with doubled resolution[^19] — both short of the required 340 A inward current. Only combining the faster scattering rate with slowing down to 30 keV cleared the bar,[^20] and the assumed cold background already favours scattering over a hot plug. Even then, captured ions must remain confined and their deposited energy must fit the central heat balance.

### Neutral drain · Open hypothesis

A cold neutral atom can hand its electron to a hot fuel ion, turning the ion into a fast neutral that can cross the magnetic field and carry surplus heat away. Competing ionisation, however, creates an extra charged particle that the machine must handle. On Case P, the proposed drain must remove 74.5 MW.[^21] Even assuming every useful neutral escapes cleanly, that requires 1.037 successful charge-exchange swaps for every atom lost to ionisation.[^21] Any re-ionisation on the way to the wall returns energy to the plasma and tightens that ratio further; comparing rates for the proposed neutral supply remains outstanding.

### Synchrotron reflection · Open hypothesis

Bouncing synchrotron radiation back into the plasma could cut electron heating demand. Our model grants the end plugs the same reflective gain as the central cell.[^22] Holding temperature and barrier fixed requires a wall reflectivity of 0.918,[^23] though re-optimising the operating point relaxes that slightly. Because the magnetic throats occupy only a tiny slice of the radiating view, closing them leaves the main wall finish decisive. A shiny lab coupon is only part of the story: port geometry and surface performance in service would determine how much radiation returns.

## What was tested

Alongside direct electrical recovery, we tested the two thermal workarounds above: neutral atoms carrying off spare ion heat, and reflective walls trimming electron heating demand.

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-362|Can the host run at the ash cap?|Axial thermal helium escape through the fuel geometry|S axial lifetime 2,254 s against 8.17 s for 5% ash.[^24]|Computed|Verified model check, preliminary plant implication|
|T-363|Can F sell the entire exhaust?|Common cut at 600 kV|643 MWe ceiling against 522, requiring efficiency ≥0.811.[^14]|Computed|Open hypothesis|
|T-363|Can graded rings serve separate loads?|Ideal species grading on S at conversion efficiency 0.60|The lower requirement is for B4 electricity recirculation and the higher for A5 steam sales.[^15] 608 MW of ion kinetic power collected before conversion against requirements of 85.9 and 161 MW.[^25]|Computed|Open hypothesis|
|T-363|Can S collect fuel alone?|Retarding stage with two steam accounts|The required efficiency depends on the steam debit[^7]|Computed|Open hypothesis|
|T-363|Can the injector absorb the saving?|Direct electrical substitution|185.3 MW displaceable against 406 MWe.[^26]|Computed|Hypothesis refuted|
|T-363|Does spent beam reach the inward window?|Pitch diffusion with perfect capture|351 A against 340 A only with faster scattering and slowing to 30 keV, falling to 268 A at half scattering.[^27]|Computed|Marginal hypothesis|
|T-363|Can neutrals cool P?|Energy-weighted charge exchange, perfect escape|Ionisation coefficient must be ≤8.2 × 10⁻¹⁴ m³/s.[^21]|Computed bound|Open hypothesis|
|T-363|Can reflected radiation heat S?|Re-optimised radiation model with black throats|The target is a saving in heating power.[^28] Wall reflectivity ≥0.911 for 22.6 MW.[^29]|Computed|Open hypothesis|

We verified the end-conversion arithmetic against recovered baselines (T-363),[^30] though engineering performance remains preliminary and the magnetic stripper with staged plates is still an untested hypothesis.[^31]

**Fuel-only collection on S.** The gross electrical ceiling is 141 MWe. Deducting steam only for the electricity actually recovered sets a 66.4 MWe target (efficiency ≥0.471), whereas debiting steam for the full electrical work of the 403 kV stage raises the requirement to efficiency ≥0.639.[^7]

## What stopped it

**Killer 6, current cost**.[^32] The direct injector rail misses by a factor of 2.19 (406 MWe required against 185.3 MW displaceable).[^33] The all-charge collector also hinges on crediting the outgoing beam branch; without it, available power drops to 431 MW against 522 MWe — short by a factor of 1.21.[^14] Gap stability, neutral survival, and wall reflectivity do not have separate numbered killers.

**Killer 5, ash inventory**.[^34] Even Case P has an axial helium lifetime of 85 s,[^24] so any plant comparison requires a selective exhaust with its fuel and heating costs included. Because the adverse pulsed purge failed the power test under both fuel-heat conventions,[^35] we closed the host tandem (D58).[^5] See the helium exits dossier.

## What would reopen it

Advancing direct collection requires modelling returning electrons and virtual electrodes (voltage barriers created by accumulated charge) inside a finite gap, then measuring net electrical recovery with the displaced steam heat counted.[^36] Spent-beam fuelling needs proof of retained inward current and a closed signed heat balance within 789.5 MW — the B4 absorbed-power limit for electricity recirculation.[^37] The neutral drain and wall reflection cases need ionisation data and in-service reflectivity respectively.[^38]

## Corrections along the way

- The ash-inventory check (T-362) made all earlier power passes conditional on helium removal.[^39]
- Graded rings lost their claim to clear every product target; the preliminary 1.87 A/m² collector footprint estimate was not reproduced once both ends were included.[^40]
- The fuel-only collector's 0.471 efficiency figure came from the lighter steam debit.[^7]
- The original collector-rail estimate confused gross voltage times current with the actual injector load displaced.[^17]
- The neutral drain's assumed 45 keV removed per charge-exchange swap fell to 36.1 keV after energy weighting.[^41]
- The wall reflection model's square-root estimate of 0.944 was replaced by the host's radiation law.[^42]

## Trace

D54, D58, T-362–363, R190–193, R197, R201–202. C19-01, C19-06, C19-07 and C19-19.[^43] Drivers scripts/t362_helium_debt.py and scripts/t363_council19_screens.py. The charge-exchange input comes through T-304.[^44]

[^1]: [findings/t363_council19_screens.md, line 157](../../findings/t363_council19_screens.md?plain=1#L157)
[^2]: [findings/t362_helium_debt.md, line 33](../../findings/t362_helium_debt.md?plain=1#L33), [findings/t362_helium_debt.md, line 34](../../findings/t362_helium_debt.md?plain=1#L34), [findings/t362_helium_debt.md, line 35](../../findings/t362_helium_debt.md?plain=1#L35)
[^3]: [findings/t363_council19_screens.md, line 22](../../findings/t363_council19_screens.md?plain=1#L22)
[^4]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226)
[^5]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^6]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^7]: [findings/t363_council19_screens.md, line 22](../../findings/t363_council19_screens.md?plain=1#L22), [report/audit/code_review_1_rates_ledger.md, line 50](../audit/code_review_1_rates_ledger.md?plain=1#L50)
[^8]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [records/LAB_RECORD.md, line 488](../../records/LAB_RECORD.md?plain=1#L488)
[^9]: [findings/t363_council19_screens.md, line 10](../../findings/t363_council19_screens.md?plain=1#L10)
[^10]: [findings/t363_council19_screens.md, line 47](../../findings/t363_council19_screens.md?plain=1#L47), [findings/t363_council19_screens.md, line 48](../../findings/t363_council19_screens.md?plain=1#L48), [findings/t363_council19_screens.md, line 49](../../findings/t363_council19_screens.md?plain=1#L49)
[^11]: [findings/t363_council19_screens.md, line 64](../../findings/t363_council19_screens.md?plain=1#L64), [findings/t363_council19_screens.md, line 67](../../findings/t363_council19_screens.md?plain=1#L67)
[^12]: [report/audit/code_review_1_rates_ledger.md, line 72](../audit/code_review_1_rates_ledger.md?plain=1#L72)
[^13]: [findings/t363_council19_screens.md, line 65](../../findings/t363_council19_screens.md?plain=1#L65)
[^14]: [findings/t363_council19_screens.md, line 21](../../findings/t363_council19_screens.md?plain=1#L21)
[^15]: [findings/t363_council19_screens.md, line 77](../../findings/t363_council19_screens.md?plain=1#L77)
[^16]: [report/audit/evidence_for_release.md, line 5](../audit/evidence_for_release.md?plain=1#L5)
[^17]: [records/LAB_RECORD.md, line 1008](../../records/LAB_RECORD.md?plain=1#L1008)
[^18]: [findings/t363_council19_screens.md, line 158](../../findings/t363_council19_screens.md?plain=1#L158)
[^19]: [findings/t363_council19_screens.md, line 164](../../findings/t363_council19_screens.md?plain=1#L164)
[^20]: [findings/t363_council19_screens.md, line 167](../../findings/t363_council19_screens.md?plain=1#L167)
[^21]: [findings/t363_council19_screens.md, line 150](../../findings/t363_council19_screens.md?plain=1#L150)
[^22]: [findings/t363_council19_screens.md, line 106](../../findings/t363_council19_screens.md?plain=1#L106)
[^23]: [findings/t363_council19_screens.md, line 110](../../findings/t363_council19_screens.md?plain=1#L110)
[^24]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^25]: [findings/t363_council19_screens.md, line 24](../../findings/t363_council19_screens.md?plain=1#L24), [findings/t363_council19_screens.md, line 77](../../findings/t363_council19_screens.md?plain=1#L77)
[^26]: [findings/t363_council19_screens.md, line 78](../../findings/t363_council19_screens.md?plain=1#L78)
[^27]: [findings/t363_council19_screens.md, line 33](../../findings/t363_council19_screens.md?plain=1#L33), [findings/t363_council19_screens.md, line 165](../../findings/t363_council19_screens.md?plain=1#L165)
[^28]: [findings/t363_council19_screens.md, line 28](../../findings/t363_council19_screens.md?plain=1#L28), [findings/t363_council19_screens.md, line 111](../../findings/t363_council19_screens.md?plain=1#L111)
[^29]: [findings/t363_council19_screens.md, line 111](../../findings/t363_council19_screens.md?plain=1#L111), [findings/t363_council19_screens.md, line 115](../../findings/t363_council19_screens.md?plain=1#L115)
[^30]: [findings/t363_council19_screens.md, line 9](../../findings/t363_council19_screens.md?plain=1#L9), [findings/t363_council19_screens.md, line 15](../../findings/t363_council19_screens.md?plain=1#L15)
[^31]: [findings/t363_council19_screens.md, line 83](../../findings/t363_council19_screens.md?plain=1#L83)
[^32]: [report/killers.md, line 31](../killers.md?plain=1#L31), [report/killers.md, line 264](../killers.md?plain=1#L264), [report/killers.md, line 360](../killers.md?plain=1#L360)
[^33]: [records/LAB_RECORD.md, line 1008](../../records/LAB_RECORD.md?plain=1#L1008), [findings/t363_council19_screens.md, line 23](../../findings/t363_council19_screens.md?plain=1#L23)
[^34]: [report/killers.md, line 27](../killers.md?plain=1#L27)
[^35]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492), [findings/t377_pulsed_purge.md, line 62](../../findings/t377_pulsed_purge.md?plain=1#L62)
[^36]: [findings/t363_council19_screens.md, line 82](../../findings/t363_council19_screens.md?plain=1#L82)
[^37]: [findings/t363_council19_screens.md, line 167](../../findings/t363_council19_screens.md?plain=1#L167), [findings/t363_council19_screens.md, line 77](../../findings/t363_council19_screens.md?plain=1#L77), [findings/t363_council19_screens.md, line 167](../../findings/t363_council19_screens.md?plain=1#L167)
[^38]: [findings/t363_council19_screens.md, line 32](../../findings/t363_council19_screens.md?plain=1#L32), [findings/t363_council19_screens.md, line 117](../../findings/t363_council19_screens.md?plain=1#L117)
[^39]: [notes/publication/supersession_audit.md, line 54](../../notes/publication/supersession_audit.md?plain=1#L54)
[^40]: [findings/t363_council19_screens.md, line 73](../../findings/t363_council19_screens.md?plain=1#L73)
[^41]: [findings/t363_council19_screens.md, line 148](../../findings/t363_council19_screens.md?plain=1#L148)
[^42]: [findings/t363_council19_screens.md, line 113](../../findings/t363_council19_screens.md?plain=1#L113)
[^43]: [report/audit/evidence_for_release.md, line 291](../audit/evidence_for_release.md?plain=1#L291), [records/LAB_RECORD.md, line 1012](../../records/LAB_RECORD.md?plain=1#L1012)
[^44]: [findings/t363_council19_screens.md, line 146](../../findings/t363_council19_screens.md?plain=1#L146)
