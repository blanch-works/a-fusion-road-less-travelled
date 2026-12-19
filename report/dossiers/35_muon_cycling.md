# Can a recovered muon catalyse enough extra fusions before it decays?

> **Fuel** · Deuterium and tritium with negative muons[^1]\
> **Geometry** · Cold target with stripping in the medium or cyclotron reacceleration between targets[^2]\
> **Operating point** · Reference cycle rate 1.37 × 10⁸ s⁻¹ inferred from a collision-only calculation[^3]\
> **Last decision** · We closed the screening round. Gap reacceleration failed at the reference rate and reduced stopping failed its sticking limit[^4]\
> **Status** · Closed

## In plain words

Both proposed ways to recover more muons fell short at the reference cycle rate, so we closed the screening round.[^5] A negative muon (a heavy, short-lived cousin of the electron) can pull deuterium and tritium nuclei close enough to fuse in cold fuel, then repeat the reaction if it comes free. We tested two routes to free more muons before they decayed: slowing the energy loss of helium ions carrying muons inside the target, and reaccelerating those ions in gaps between thin targets.

Sometimes a muon leaves a reaction stuck to the newly formed helium nucleus. A later collision can knock it loose, and both proposals tried to lengthen the window for that collision—either by slowing how fast the ion loses energy in the target, or by putting energy back into it between targets.

The decay clock never pauses. Even a muon freed at once can decay while waiting for its next reaction. Both proposals fell short at the reference cycle rate under their assumed residual sticking. A separate check held the in-target recovery fraction fixed and showed that too many muons stayed stuck to reach the proposed yield, even if cycling were infinitely fast.

## Design

We separated recovery efficiency from waiting time by writing the reciprocal of X (the average number of fusions per muon) as the sum of two terms: the probability of permanent sticking per reaction, and the muon decay rate divided by the cycle rate.[^6] The decay rate is 4.55 × 10⁵ per second, giving a mean lifetime of about 2.2 µs.[^6]

For a baseline, we took the collision-only calculation in [Kou2026, pp. 5–6], which starts with 0.857% initial sticking. Collisions strip loose a fraction 0.35 of those stuck muons, leaving 0.557% effective sticking and a reported yield of 112.6 fusions per muon.[^3] From that published yield we inferred an average cycle rate, held it fixed, and substituted each proposal’s sticking assumption. The paper provides the reference case; the resulting yields are our own calculated scenarios.

For the return-delay check, we used a separate initial sticking of 0.9%.[^7] Only muons that stick and later return pay the extra transit time; charging that delay to every muon would penalise the ones freed straight away.

## Variant cards

### Muon cycling · Reference only

The survey proposed a slowing-and-stripping calculation in compressed solid fuel.[^1] A full cycle includes the time needed to bring a freed muon back into another fusion reaction, so a rapid molecular formation step only covers part of that interval. [Kou2026, p. 6] reports an ordinary formation rate of 1.1 × 10⁸ s⁻¹ and a resonant peak of 10¹⁰ s⁻¹.[^3] Applying the resonant peak to the whole cycle would assume the muon spends its entire working life at resonance. Instead, we calibrated the average cycle rate to the collision-only yield; carrying that rate over to another medium remains preliminary.

### Stripping by reduced electronic stopping · Rejected at proposed recovery

A moving helium nucleus carrying a bound muon slows down by losing energy to electrons in the target. Reducing that drag is meant to give collisions more time to knock the muon loose. In our first screen we bypassed the uncertain collision history, simply granting the proposed reactivation fraction and checking how many cycles could follow. At 0.75 recovery,[^8] permanent sticking alone cuts too many chains short. This check needs no detailed slowing model, though it leaves the true stripping probability in the proposed material unmeasured.

### Cyclotron reacceleration · Failed at reference rate

In this proposal, thin targets let a helium nucleus carrying a muon escape into a gap, where an oscillating electric field would add kinetic energy before it hits the next fuel layer. That encounter might strip the muon so it can catalyse another fusion. The assumed effective sticking of 0.12%[^9] already assumes substantial recovery. Even with instant return, decay during ordinary cycling keeps the yield below the target, and adding the gap transit time makes the required cycle rate particularly sensitive to how the return is timed.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-355|What rate reproduces the reference yield?|Invert the yield relation with decay rate 4.55 × 10⁵ s⁻¹[^6]|1.37 × 10⁸ s⁻¹.[^3]|Computed from published input|Verified arithmetic, preliminary reference|
|T-355|Can reacceleration between thin targets reach 400?[^9]|Fix effective sticking at 0.12%, then include a separate return delay[^10]|222 without delay at the reference rate. Required rate rises from 3.50 × 10⁸ to 1.50 × 10⁹ s⁻¹ with 300 ns delay.[^10]|Computed rate balance|Hypothesis fails at reference rate|
|T-355|Can reduced stopping reach 1,000?[^8]|Vary residual sticking and recovery separately|At 0.08% residual sticking the reference rate gives 243 fusions per muon.[^11] Separately, with 0.9% initial sticking and 0.75 recovery, the ceiling is 444 even at infinite cycle rate.[^12]|Computed and analytic|Hypothesis rejected at stated recovery|

## What stopped it

**Killer 10, supply**.[^13] The yield per muon sets how often a proposed plant must replace muons. Permanent sticking and radioactive decay are the local limits here, without separate killer numbers. Our screen stopped at fusions per supplied muon, before the energy cost of generating muons and powering the reacceleration gaps even entered a plant balance.

For gap recovery, the returned fraction per fusion was 0.0078,[^7] and decay during the proposed excursion alone added 0.0010 loss per cycle.[^10] That penalty applies when the quoted effective sticking leaves out decay on the return trip.[^14]

For stripping in the medium, reaching 1,000 fusions with 0.9% initial sticking requires a recovery fraction of at least 0.889 even at infinite cycle rate.[^15] At the proposed residual sticking of 0.08%, the required cycle rate is 2.28 × 10⁹ s⁻¹.[^16] Speeding up the cycle on its own cannot deliver that lower residual sticking.

## What would reopen it

Reopening either route requires formation and stripping rates for the same target material, tracking decay, loss and return at each encounter. For gap reacceleration, a check would need return within 300 ns at no more than 15 MV/m,[^17] with the transit delay included wherever it adds to sticking losses.[^9] For reduced stopping, it would need the residual sticking after recovery and the cycle rate achieved together in the same medium.[^18] We stopped before modelling the full target-and-gap sequence.[^19]

## Corrections along the way

- Our earlier reduced-stopping estimate understated the required cycle rate: 4.6 × 10⁸ s⁻¹ rose to 2.28 × 10⁹ s⁻¹ at the specified residual sticking.[^16]
- Gap reacceleration must use the delayed threshold whenever return losses come on top of sticking.[^14]

## Trace

T-093, EXO-01 (survey in dossier 36), T-355, C18-24, R173–174 and D53.[^20] Drivers are scripts/build_approach_sweep.py and scripts/t355_council18_screens.py. [Kou2026, p. 1] is the external yield reference. The preliminary survey ranked the idea among 61 approaches.[^21]

[^1]: [sweep/approaches_crosscut.json, line 315](../../sweep/approaches_crosscut.json?plain=1#L315)
[^2]: [records/LAB_RECORD.md, lines 988–989](../../records/LAB_RECORD.md?plain=1#L988-L989)
[^3]: [findings/t355_council18_screens.md, line 190](../../findings/t355_council18_screens.md?plain=1#L190)
[^4]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 988](../../records/LAB_RECORD.md?plain=1#L988), [records/LAB_RECORD.md, line 989](../../records/LAB_RECORD.md?plain=1#L989)
[^5]: [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225), [records/LAB_RECORD.md, line 988](../../records/LAB_RECORD.md?plain=1#L988), [records/LAB_RECORD.md, line 989](../../records/LAB_RECORD.md?plain=1#L989), [records/LAB_RECORD.md, line 988](../../records/LAB_RECORD.md?plain=1#L988), [findings/t355_council18_screens.md, line 194](../../findings/t355_council18_screens.md?plain=1#L194), [records/LAB_RECORD.md, line 989](../../records/LAB_RECORD.md?plain=1#L989), [scripts/t355_council18_screens.py, lines 658–663](../../scripts/t355_council18_screens.py?plain=1#L658-L663), [findings/t355_council18_screens.md, line 195](../../findings/t355_council18_screens.md?plain=1#L195), [scripts/t355_council18_screens.py, lines 651–664](../../scripts/t355_council18_screens.py?plain=1#L651-L664)
[^6]: [findings/t355_council18_screens.md, line 189](../../findings/t355_council18_screens.md?plain=1#L189)
[^7]: [findings/t355_council18_screens.md, line 197](../../findings/t355_council18_screens.md?plain=1#L197)
[^8]: [records/LAB_RECORD.md, line 989](../../records/LAB_RECORD.md?plain=1#L989)
[^9]: [records/LAB_RECORD.md, line 988](../../records/LAB_RECORD.md?plain=1#L988)
[^10]: [findings/t355_council18_screens.md, line 194](../../findings/t355_council18_screens.md?plain=1#L194)
[^11]: [scripts/t355_council18_screens.py, lines 658–663](../../scripts/t355_council18_screens.py?plain=1#L658-L663), [findings/t355_council18_screens.md, line 195](../../findings/t355_council18_screens.md?plain=1#L195)
[^12]: [scripts/t355_council18_screens.py, lines 651–664](../../scripts/t355_council18_screens.py?plain=1#L651-L664)
[^13]: [report/killers.md, line 41](../killers.md?plain=1#L41)
[^14]: [scripts/t355_council18_screens.py, line 662](../../scripts/t355_council18_screens.py?plain=1#L662)
[^15]: [findings/t355_council18_screens.md, line 195](../../findings/t355_council18_screens.md?plain=1#L195), [scripts/t355_council18_screens.py, lines 651–652](../../scripts/t355_council18_screens.py?plain=1#L651-L652)
[^16]: [findings/t355_council18_screens.md, line 60](../../findings/t355_council18_screens.md?plain=1#L60)
[^17]: [notes/council18_kill_round.md, line 108](../../notes/council18_kill_round.md?plain=1#L108)
[^18]: [scripts/t355_council18_screens.py, lines 650–658](../../scripts/t355_council18_screens.py?plain=1#L650-L658)
[^19]: [findings/t355_council18_screens.md, line 18](../../findings/t355_council18_screens.md?plain=1#L18)
[^20]: [report/dossiers/36_landscape.md, lines 167–169](36_landscape.md?plain=1#L167-L169), [records/LAB_RECORD.md, line 466](../../records/LAB_RECORD.md?plain=1#L466), [records/LAB_RECORD.md, line 1225](../../records/LAB_RECORD.md?plain=1#L1225)
[^21]: [records/LAB_RECORD.md, line 202](../../records/LAB_RECORD.md?plain=1#L202), [report/dossiers/36_landscape.md, lines 167–169](36_landscape.md?plain=1#L167-L169)
