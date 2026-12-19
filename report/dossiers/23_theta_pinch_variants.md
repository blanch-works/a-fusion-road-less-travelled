# Can a piston or liquid jet survive a pinch long enough to earn back the drive energy?

> **Fuel** · Deuterium and tritium, with deuterium ablated from the pistons[^1]\
> **Geometry** · Straight theta pinch between moving end masses, or an annular pinch around a lithium jet[^2]\
> **Operating point** · Piston reference 20 m at 7.5 keV.[^3] Jet proposal 10 MA[^4]\
> **Last decision** · We closed the follow-up round. The ice face failed and vapour escape remains open. We left the jet current unresolved[^5]\
> **Status** · Open

## In plain words

We examined two ways to plug or reshape a magnetic pinch—a tube of hot plasma squeezed sideways by magnetic pressure, which naturally leaks out of its open ends: heavy moving end pistons, and a replaceable liquid-metal conductor running down the centre. In our calculations, a heavy piston survived the mechanical stroke, but a frozen-fuel coating on its face vanished almost at once.[^6] Two questions remain open: whether a cold vapour buffer can radiate heat out sideways, and where the current limit applies in the liquid-jet design.[^7]

A heavy enough piston could complete the pulse and stay inside its allowed travel. Even so, heat conducted along the magnetic field lines stripped enough material off each piston face to swamp the original fuel supply if it mixed into the core. A thin frozen-fuel shield disappeared almost immediately. A cold vapour cushion would have to shed most of the arriving heat sideways by radiation.

The liquid-jet design places a fresh liquid-lithium conductor down the axis of an annular pinch. Its best calculated result depended on letting the plasma carry a large extra current outside the jet. Once total current is capped, the assumptions about how fast particles drift toward the electrodes can tip the verdict either way.

## Design

In the proposed theta pinch, an axial magnetic field squeezes the column from the sides, while moving pistons cap the ends. Recomputing the hand estimate for the end masses gave 42.1 kg/m² per piston moving at 40 km/s.[^8] Our screen asked for a gain Q (fusion yield divided by net driver energy) of at least 10, while keeping each piston's travel to at most 0.05 of the column length.[^9] Joint energy recovery credits the same recovery fraction to both the magnetic field energy and the outgoing piston kinetic energy.[^10] Heat conducted along the field stripped material from the piston faces, and the calculation kept that ablated material separate from the hot burning column.[^11]

In the proposed annular pinch, a central liquid-lithium jet acts as the "hard core" conductor. The hand estimate gave a mean time of 2 ms for particles with uniformly distributed starting points to drift to an electrode.[^12] Current in the central jet sets up the azimuthal magnetic field around it, but the surrounding plasma also carries current, so the field driving electrode drift varies with radius. The calculation used a falling pressure profile assumed marginal against interchange (a flute-like motion that swaps neighbouring magnetic flux tubes) and scored gain as fusion yield divided by initial thermal energy.[^13]

## Variant cards

### Double-ended theta pinch · Open

The pistons launch inward so that plasma pressure can reverse them during the burn. The light piston face burns through at 4.8 µs.[^14] Adding mass allows the piston to finish its mechanical stroke, and lengthening the column shifts the balance between fuel inventory and end losses. At 100 m with no energy recovery of either kind, calculated gains span 9.1 to 23.1 depending on when confinement ends.[^15] The optimistic end of that range still relies on ablated material sitting politely beside the hot fuel without mixing in and cooling it.

### Frozen fuel face · Refuted

Coating the piston with a sacrificial layer of frozen fuel was meant to ensure that any ablated material is fuel rather than impurity. Our calculation assumes conducted heat removes frozen fuel at the same mass per unit energy as the original deuterium face, then compares the stripped mass against the coating available before the underlying piston is laid bare. By the time the piston face is exposed, the pulse misses its gain target by a factor of 504.[^16] With a thicker frozen layer, the extra mass still has to go somewhere, and the energy needed to heat all that material to burn temperature rules out treating it as free hot fuel.

### Radiating vapour · Open

A cold vapour buffer might radiate arriving heat out through the side walls before it reaches the piston. At column pressure, a 1 m layer of 10 eV vapour holds 35.1 kg/m²,[^17] and that storage capacity sets how much of the conducted heat must escape sideways. Our emitting-area estimate assumes every photon headed for the outlet escapes cleanly; any light reabsorbed inside the vapour leaves heat that still must be removed. Settling this variant therefore requires calculating the escaping radiative power over the pulse, the depth of the cold layer and how much vapour mixes into the burning fuel.

### Liquid-jet hard core · Open

A fresh liquid-lithium jet replaces the central conductor between shots, but during a shot its surface skin must carry current and absorb conducted heat without boiling. Setting the stated current in the jet alone raises the combined jet-and-plasma current to 15–18.7 MA.[^18] The best case that stays below boiling reaches a gain of 9.84 on initial thermal energy; the higher figure of 26.6 comes with a surface temperature of 11,000 K and fails the surface survival check.[^19] Both the extra current and the energy spent building the magnetic field matter when comparing this layout with the piston driver.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-352|Does the fuel stay compressed long enough?|Uniform pressure, checked against analytic stopping motion|At piston failure Q was 0.52 with field recovery alone.[^20]|Computed, verified model|Light face fails|
|T-352|Does more mass suffice?|Same travel limit|At 841 kg/m², travel was 0.0027 of the length.[^9]|Computed, verified model|Open on ablated mass|
|T-363|Can ice protect the face?|Original deuterium ablation rule.[^21] Refined Q at exposure 0.019.[^22]|The 2.5 kg/m² cap lasted 0.15 µs of 103 µs. Q reached 0.020 at 90% field recovery[^23] against 10.[^24]|Computed, preliminary bound|Hypothesis refuted|
|T-363|Could radiation remove the heat?|Vapour storage at column pressure and perfect sideways escape|This area assumes all radiation escapes without reabsorption by the vapour.[^25] At 100 eV the area needed with perfect photon escape is 0.103 times the bore area.[^17]|Computed, preliminary bound|Open|
|T-352|Can the jet stay liquid and hold the fuel?|Distributed drift times, radial balance, resistive heating and boiling|Setting the jet alone to 10 MA instead gives 15–18.7 MA through jet and plasma together.[^18] With a 10 MA total cap, nominal gain peaked at 1.92.[^26]|Computed, conditional drift estimate|Open on current cap and drift|

In the piston reference calculation, halving the timestep shifted Q by a relative 7.7 × 10⁻⁴.[^27] All full-stroke comparisons used the same travel limit.[^28]

|Piston|Q without recovery|Q with 90% field recovery|Q with 90% joint recovery|
|---|---|---|---|
|Reference|8.97|15.1|16.2[^20]|
|841 kg/m²|8.37|14.5|14.6[^9]|

For the liquid jet, changing which current enters the drift estimate gave gains of 1.54–3.41, straddling the target of 2.[^26] When 10 MA was assigned to the jet alone, total current rose to 15–18.7 MA[^18] and 16 rows passed.[^29]

## What stopped it

**Killer 16, dwell and survival**.[^30] At the assumed ablation energy of 45 eV per atom, conducted heat would strip 14.7 times the light piston's mass.[^14] The heavy piston needs at least 35% joint energy recovery.[^31] Even then, keeping the piston face covered with frozen fuel requires 543 kg/m² per side—217 times the proposed coating[^32]—and heating that mass to column temperature would take 59 times the fusion yield.[^33]

**Killer 9, open orbits**.[^34] Our drift estimate substitutes the enclosed current into a vacuum formula and neglects how that current varies with radius, leaving electrode-loss rates unresolved.[^35] Under the total-current cap, evaluating drift with the jet current alone gives a gain of 1.54, whereas using the total current gives 3.41.[^26] The current convention itself carries no numbered killer, but including jet resistive heating and magnetic-field energy in the denominator brings every passing case down to 0.60 or less, below break-even.[^36]

## What would reopen it

For the piston layout, we need to calculate how much radiation truly escapes the vapour layer. The specified check tracks pressure balance, photons returned into the hot column, and whether the gain target is reached before the cold layer grows 1 m into the column or mixing hits 5%.[^37] We currently lack opacity data on how strongly the vapour reabsorbs its own light and hold only a bound on the heavy case.[^38] For the liquid jet, we need to define where the current cap applies and recalculate particle drift with the radial gradient of enclosed current included.[^39]

## Corrections along the way

- We first applied each piston's own stopping amplitude as the travel cut; rerunning with the common limit of 0.05 times column length[^9] let the heavy piston clear the travel check.[^40]
- The flat-annulus hand proposal needed 24.6 MA for radial force balance. The drift screen used the marginal pressure profile.[^41]
- We replaced the hand estimate of ≥ 93.6% heat diversion[^42] with a requirement to radiate ≥ 93.5% of conducted heat sideways at column pressure.[^17] The frozen cap was scored at exposure, before paying the energy cost of heating the stripped mass.[^22]

## Trace

D53 and D54. Hypotheses R155–156 and R199–200. C18-12 and C18-17 map to T-352, C19-15 to T-363.[^43] Drivers are scripts/t352_pulse_batch.py and scripts/t363_council19_screens.py. The screens use lab models. No external piston or jet measurement is claimed.

[^1]: [scripts/t352_pulse_batch.py, line 39](../../scripts/t352_pulse_batch.py?plain=1#L39), [scripts/t352_pulse_batch.py, line 53](../../scripts/t352_pulse_batch.py?plain=1#L53), [scripts/t352_pulse_batch.py, line 361](../../scripts/t352_pulse_batch.py?plain=1#L361), [scripts/t348_liner_cycle.py, line 63](../../scripts/t348_liner_cycle.py?plain=1#L63), [scripts/t348_liner_cycle.py, lines 71–74](../../scripts/t348_liner_cycle.py?plain=1#L71-L74), [records/LAB_RECORD.md, line 970](../../records/LAB_RECORD.md?plain=1#L970)
[^2]: [records/LAB_RECORD.md, line 970](../../records/LAB_RECORD.md?plain=1#L970), [records/LAB_RECORD.md, line 971](../../records/LAB_RECORD.md?plain=1#L971)
[^3]: [scripts/t352_pulse_batch.py, line 460](../../scripts/t352_pulse_batch.py?plain=1#L460)
[^4]: [records/LAB_RECORD.md, line 971](../../records/LAB_RECORD.md?plain=1#L971)
[^5]: [records/LAB_RECORD.md, line 1226](../../records/LAB_RECORD.md?plain=1#L1226), [records/LAB_RECORD.md, line 1014](../../records/LAB_RECORD.md?plain=1#L1014), [records/LAB_RECORD.md, line 1015](../../records/LAB_RECORD.md?plain=1#L1015), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^6]: [findings/t352_pulse_batch.md, line 28](../../findings/t352_pulse_batch.md?plain=1#L28), [findings/t352_pulse_batch.md, line 84](../../findings/t352_pulse_batch.md?plain=1#L84), [findings/t363_council19_screens.md, line 217](../../findings/t363_council19_screens.md?plain=1#L217), [findings/t363_council19_screens.md, line 135](../../findings/t363_council19_screens.md?plain=1#L135), [scripts/t352_pulse_batch.py, lines 447–450](../../scripts/t352_pulse_batch.py?plain=1#L447-L450), [scripts/t363_council19_screens.py, line 340](../../scripts/t363_council19_screens.py?plain=1#L340), [findings/t363_council19_screens.md, line 135](../../findings/t363_council19_screens.md?plain=1#L135), [findings/t363_council19_screens.md, line 30](../../findings/t363_council19_screens.md?plain=1#L30)
[^7]: [findings/t363_council19_screens.md, line 140](../../findings/t363_council19_screens.md?plain=1#L140), [findings/t352_pulse_batch.md, line 111](../../findings/t352_pulse_batch.md?plain=1#L111), [findings/t352_pulse_batch.md, line 29](../../findings/t352_pulse_batch.md?plain=1#L29)
[^8]: [findings/t352_pulse_batch.md, line 54](../../findings/t352_pulse_batch.md?plain=1#L54)
[^9]: [findings/t352_pulse_batch.md, line 28](../../findings/t352_pulse_batch.md?plain=1#L28)
[^10]: [findings/t352_pulse_batch.md, line 77](../../findings/t352_pulse_batch.md?plain=1#L77)
[^11]: [findings/t352_pulse_batch.md, line 74](../../findings/t352_pulse_batch.md?plain=1#L74), [findings/t352_pulse_batch.md, line 77](../../findings/t352_pulse_batch.md?plain=1#L77), [findings/t352_pulse_batch.md, line 97](../../findings/t352_pulse_batch.md?plain=1#L97)
[^12]: [findings/t352_pulse_batch.md, line 55](../../findings/t352_pulse_batch.md?plain=1#L55)
[^13]: [scripts/t352_pulse_batch.py, line 558](../../scripts/t352_pulse_batch.py?plain=1#L558), [scripts/t352_pulse_batch.py, line 632](../../scripts/t352_pulse_batch.py?plain=1#L632), [findings/t352_pulse_batch.md, line 102](../../findings/t352_pulse_batch.md?plain=1#L102), [findings/t352_pulse_batch.md, line 29](../../findings/t352_pulse_batch.md?plain=1#L29)
[^14]: [findings/t352_pulse_batch.md, line 84](../../findings/t352_pulse_batch.md?plain=1#L84)
[^15]: [findings/t352_pulse_batch.md, line 86](../../findings/t352_pulse_batch.md?plain=1#L86)
[^16]: [findings/t363_council19_screens.md, line 30](../../findings/t363_council19_screens.md?plain=1#L30)
[^17]: [findings/t363_council19_screens.md, line 140](../../findings/t363_council19_screens.md?plain=1#L140)
[^18]: [findings/t352_pulse_batch.md, line 114](../../findings/t352_pulse_batch.md?plain=1#L114)
[^19]: [findings/t352_pulse_batch.md, line 115](../../findings/t352_pulse_batch.md?plain=1#L115)
[^20]: [scripts/t352_pulse_batch.py, line 487](../../scripts/t352_pulse_batch.py?plain=1#L487)
[^21]: [findings/t352_pulse_batch.md, line 84](../../findings/t352_pulse_batch.md?plain=1#L84), [findings/t363_council19_screens.md, line 217](../../findings/t363_council19_screens.md?plain=1#L217)
[^22]: [findings/t363_council19_screens.md, line 135](../../findings/t363_council19_screens.md?plain=1#L135)
[^23]: [scripts/t352_pulse_batch.py, lines 447–450](../../scripts/t352_pulse_batch.py?plain=1#L447-L450), [scripts/t363_council19_screens.py, line 340](../../scripts/t363_council19_screens.py?plain=1#L340)
[^24]: [findings/t363_council19_screens.md, line 135](../../findings/t363_council19_screens.md?plain=1#L135), [findings/t363_council19_screens.md, line 30](../../findings/t363_council19_screens.md?plain=1#L30)
[^25]: [findings/t363_council19_screens.md, line 140](../../findings/t363_council19_screens.md?plain=1#L140), [findings/t363_council19_screens.md, line 142](../../findings/t363_council19_screens.md?plain=1#L142)
[^26]: [findings/t352_pulse_batch.md, line 111](../../findings/t352_pulse_batch.md?plain=1#L111)
[^27]: [findings/t352_pulse_batch.md, line 82](../../findings/t352_pulse_batch.md?plain=1#L82)
[^28]: [scripts/t352_pulse_batch.py, line 487](../../scripts/t352_pulse_batch.py?plain=1#L487), [findings/t352_pulse_batch.md, line 28](../../findings/t352_pulse_batch.md?plain=1#L28)
[^29]: [findings/t352_pulse_batch.md, line 29](../../findings/t352_pulse_batch.md?plain=1#L29)
[^30]: [report/killers.md, line 43](../killers.md?plain=1#L43), [report/killers.md, line 386](../killers.md?plain=1#L386), [report/killers.md, line 409](../killers.md?plain=1#L409)
[^31]: [records/LAB_RECORD.md, line 970](../../records/LAB_RECORD.md?plain=1#L970)
[^32]: [findings/t363_council19_screens.md, line 136](../../findings/t363_council19_screens.md?plain=1#L136)
[^33]: [findings/t363_council19_screens.md, line 137](../../findings/t363_council19_screens.md?plain=1#L137)
[^34]: [report/killers.md, line 40](../killers.md?plain=1#L40), [report/killers.md, line 384](../killers.md?plain=1#L384)
[^35]: [findings/t352_pulse_batch.md, line 103](../../findings/t352_pulse_batch.md?plain=1#L103), [findings/t352_pulse_batch.md, line 112](../../findings/t352_pulse_batch.md?plain=1#L112)
[^36]: [findings/t352_pulse_batch.md, line 116](../../findings/t352_pulse_batch.md?plain=1#L116)
[^37]: [notes/council19_kill_round.md, line 121](../../notes/council19_kill_round.md?plain=1#L121), [scripts/t363_council19_screens.py, line 349](../../scripts/t363_council19_screens.py?plain=1#L349)
[^38]: [findings/t363_council19_screens.md, line 142](../../findings/t363_council19_screens.md?plain=1#L142), [findings/t363_council19_screens.md, line 217](../../findings/t363_council19_screens.md?plain=1#L217)
[^39]: [findings/t352_pulse_batch.md, line 103](../../findings/t352_pulse_batch.md?plain=1#L103), [records/LAB_RECORD.md, line 971](../../records/LAB_RECORD.md?plain=1#L971), [findings/t352_pulse_batch.md, line 29](../../findings/t352_pulse_batch.md?plain=1#L29)
[^40]: [findings/t352_pulse_batch.md, line 98](../../findings/t352_pulse_batch.md?plain=1#L98)
[^41]: [findings/t352_pulse_batch.md, line 108](../../findings/t352_pulse_batch.md?plain=1#L108), [findings/t352_pulse_batch.md, line 102](../../findings/t352_pulse_batch.md?plain=1#L102)
[^42]: [notes/council19_kill_round.md, line 121](../../notes/council19_kill_round.md?plain=1#L121)
[^43]: [records/LAB_RECORD.md, line 463](../../records/LAB_RECORD.md?plain=1#L463), [records/LAB_RECORD.md, line 476](../../records/LAB_RECORD.md?plain=1#L476)
