# Did another fuel or a better use of product energy change the shortlist?

> **Fuel** · Proton–lithium, helium-3–helium-3, deuterium–lithium and proton–boron [Xie2024, p. 12, Fig. 2.5] [Xie2024, p. 144, Fig. A.1]\
> **Geometry** · Fuel survey across confinement systems, with a separate open-mirror decision[^1]\
> **Operating point** · No common machine. The clean D–³He comparator uses β 1 and 5 T.[^2]\
> **Last decision** · We closed the alternative-fuel shortlist and selected deuterium-based proposals for further checks[^3]\
> **Status** · Parked

## In plain words

We compared lithium, helium-3 and boron reactions with the deuterium cycles, set the lithium and pure helium-3 alternatives aside, and kept deuterium-based proposals for further checks.[^3] Proton–boron retained conditional heat-balance solutions, but radiation losses, spent helium ash and power delivery remain unresolved.[^4]

Charged fusion products can heat the fuel, drive plasma waves or feed an electrical converter. Even so, the energy released by a single successful collision tells only part of the story. Reactions must happen often enough to pay for heat escaping from the plasma, and some attractive fuels have side branches that still release neutrons. Pure helium-3 fuel adds a separate headache: where the next charge of fuel comes from.

## Design

The survey compared each fuel on five points: reaction energy, reaction probability at useful temperatures, radiation, neutron production and fuel supply. Reaction probability at a given collision energy is measured as a cross section, given here in barns (b), a tiny unit of effective target area. Because a hot plasma contains particles across a spread of energies, a high peak cross section on its own cannot give the power density.

We had no common machine design for the survey. Instead, it used indicative confinement times to compare beam-driven field-reversed configurations (compact closed-field plasma rings) against ignition requirements. Comparing those published experiments still depends on their density, field and heating assumptions. The plant calculation below uses a specified electrical gain.

|Fuel|Reaction or plant comparison|Constraint|
|---|---|---|
|Proton–⁶Li|Peak cross section 0.22 b [Xie2024, p. 144, Fig. A.1]|Low rate|
|Proton–⁷Li|Charged branch 17.35 MeV [Xie2024, p. 144, Fig. A.1]|Low rate and neutron channel|
|³He–³He|Charged products 12.861 MeV [Xie2024, p. 12, Fig. 2.5]|Temperature and fuel supply|
|D–⁶Li|Charged branch 22.374 MeV [Xie2024, p. 12, Fig. 2.5]|Competing neutron channels|
|Proton–boron|Peak cross section 1.2 b [Xie2024, p. 144, Fig. A.1]|Radiation and helium inventory[^4]|

## Variant cards

### Proton–⁶Li · Survey only, parked

Proton–⁶Li looked worth checking because lithium carries a lower nuclear charge than boron, which can reduce radiation losses. The main reaction produces helium-3 fuel alongside an alpha particle. It releases 4.02 MeV and its cross section peaks at a collision energy of 1,500 keV [Xie2024, p. 144, Fig. A.1] [Xie2024, p. 144, Fig. A.1]. Even with that, the survey judged the reaction rate too small, and any follow-on reactions of the produced helium-3 too limited, to change the shortlist. It reported no thermal plant balance for this mixture and gave no credit for collecting the helium-3.

### ³He–³He · Survey only, parked

The primary helium-3 fusion reaction avoids a neutron and produces charged particles, releasing 12.861 MeV into an alpha particle and two protons [Xie2024, p. 12, Fig. 2.5] [Xie2024, p. 12]. The survey judged the required temperature high, leaving a difficult thermal reaction before fuel supply is even considered. An external source would have to supply both reacting nuclei. Any supply calculation has to include neutrons produced during breeding. A deuterium-based supply system would bring neutron-producing reactions right back into the accounting.

### D–⁶Li · Survey only, parked

Deuterium–⁶Li is appealing because its charged alpha-particle branch releases a large amount of energy, but competing outcomes matter for the plant. The survey lists a neutron-and-beryllium branch releasing 3.380 MeV and a second neutron channel that produces helium [Xie2024, p. 12, Fig. 2.5] [Xie2024, p. 12] [Xie2024, p. 12]. Deuterons in the same plasma can also fuse with one another. The survey therefore kept neutron production as a design concern alongside the low reaction rate. Energy per reaction alone does not say how often each branch occurs, and the survey gave no branch-weighted neutron power fraction at a specific operating temperature.

### Proton–⁷Li · Survey only, parked

The charged branch of proton–⁷Li releases 17.35 MeV [Xie2024, p. 144, Fig. A.1], but its low-energy nuclear reaction strength is the obstacle. The survey gives an astrophysical S-factor of 80 keV·b, a measure of the nuclear contribution once the strong energy dependence of pushing through the electrical repulsion between nuclei is factored out [Xie2024, p. 144, Fig. A.1]. The survey also flags a neutron channel at higher collision energies, so the same fuel raises separate questions on useful rate and neutron output. We ran no temperature scan for this mixture; the decision rests on the literature comparison, with no calculated plant margin assigned.

### Proton–boron outside open mirrors · Conditional

A proton–boron heat balance hinges on how much radiation bounces back from the wall and on the magnetic field felt by the electrons. Our earlier audit identifies the β 1 cases (where β is the ratio of plasma pressure to magnetic pressure) by wall reflectivity, 0.99 and 0.95.[^5] Holding β fixed at each state gave break-even confinement times of 18.0 and 30.3 s respectively.[^6] Those are conditional thermal calculations; a separate benchmark correction is logged under T-010.[^7] A heat balance alone does not determine the rate of transport across the confining field, and any proposed machine would still need to hold the ion–electron temperature split and remove helium ash at the same operating point.

### Product recycling · Survey with mirror check, parked

Recycling charged-product energy through plasma waves or direct electrical collection requires different paths for the particles. Wave heating needs a plasma species able to absorb the wave power, while an electrical collector needs particles to reach it with useful energy left. A published small-plasma converter experiment measured 48 ± 2% conversion [Barr1983, p. 110], which the survey distinguishes from projections for fast fusion protons. Our mirror check looked at whether products could reach a collector in the first place. Even a good converter can only work on the particles that arrive at its terminals, which left the prompt-export proposal short.

## What was tested

|Tests or survey|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|Fuel survey|Does lithium offer a stronger proton reaction?|[Xie2024, Appendix A], peak cross sections|Proton–⁶Li peaks at 0.22 b against 1.2 b for proton–boron [Xie2024, p. 144, Fig. A.1].|Literature survey|Survey only|
|Fuel survey|Can helium-3 or deuterium mixtures avoid neutrons?|Reaction branches and fuel demand|³He–³He releases 12.861 MeV. D–⁶Li has a 22.374 MeV charged branch and competing neutron channels [Xie2024, p. 12, Fig. 2.5].|Literature survey|Survey only|
|Recycling survey|What would selective heating buy?|ARIES-III conceptual D–³He study at fixed pressure|Diverting 75% of charged product power to 350 keV deuterium more than doubled fusion power density, with bulk-ion heating treated separately in Table VII [Fisch1994, p. 1554, Tables V–VII].|Published theory|Assumed transfer|
|T-128|Can the mirror export products promptly?|Isotropic birth directions and magnetic escape cone|Prompt share 0.106 at mirror ratio 5 and 0.29 at ratio 2.[^8]|Lab arithmetic|Preliminary, prompt export for direct conversion rejected for mirror|
|T-132–133|Can a boron plant break even with synchrotron loss?|Solve electron heat balance at fixed β, change field convention|At β = 0.4 the reduced internal field cuts the modelled synchrotron power to 0.53 of its vacuum-field value.[^9] At β 0.4 and reflectivity 0.95, no vacuum-field solution found, required confinement time 76 s with the internal field.[^6]|Computed by lab|Verified model result, conditional on calibration|
|T-134|What did a shortlisted fuel require?|Clean D–³He, β 1, thermal conversion, gain 3.33[^2]|At 5 T the model required 1.80 s.[^2]|Computed by lab|Preliminary comparator only|

Dossier 31 covers dipole products and the mirror pump, and Dossier 32 covers the self-supply calculation. Neither set of checks tested a lithium or pure helium-3 plasma.

## What stopped it

**Local reaction and radiation limits, unnumbered.** For each lithium choice, the survey found low reaction rates or competing reactions, without supplying a common plant threshold for those fuels [Xie2024, p. 12, Fig. 2.5] [Xie2024, p. 144, Fig. A.1]. For proton–boron, the cited ignition study describes marginal ignition near an optimum ion temperature of 300 keV, solving the electron power balance at each ion temperature while leaving out helium impurity, synchrotron radiation (emission from electrons spiralling in the magnetic field) and electron conduction losses [Putvinski2019, pp. 3–4, Eq. 8 and Fig. 4]. In our own proton–boron calculation, we extrapolated the radiation fit to 100–141 keV from its 20–50 keV test range.[^10]

**Killer 10, supply**. Pure helium-3 fusion requires helium-3 for both reacting nuclei [Xie2024, p. 12, Fig. 2.5], and the survey gives no independent plant supply balance for it.

**Killer 5, ash inventory**. The cited ash study examines how plasma pressure and radiation rise as helium ash accumulates [Ochs2025b, p. 1]. Our open-mirror route closed on selective exhaust and the wave receiver;[^1] other geometries need their own exhaust evidence.

## What would reopen it

The survey gives no quantitative reopening threshold for the discarded fuel pairs. For product recycling, the open question is how much charged-product energy reaches the fuel ions: observing cyclotron emission (radiation from particles spiralling in the field) alone leaves net energy delivery to fuel ions unmeasured.[^11]

## Corrections along the way

- We clarified the supply constraint. Internally produced tritium remained eligible.[^12]
- The open-mirror closure distinguishes ignition from plant break-even. The survey’s transfer of the mirror lifetime requirement to other geometries goes beyond the scope of that closure.[^1]
- Holding electron temperature fixed hid finite solutions, and holding β fixed throughout the search also shifted the minima.[^13]
- For a single proton–boron fill, we included the change in stored energy during batch heating. Fuel depletion limited the gain: the reference peak was 0.725 at 12 s and the best parameter set reached 1.007 at 18 s.[^6]
- Our comparison of escaping products with the matching plant showed that the confinement time for gain 1 rose by 8.5–9.3%.[^6] The prompt fraction available for direct conversion stays a separate geometric result.[^14]
- We applied [Ochs2024] to [Ochs2022, Eq. 16]. At a proton temperature of 300 keV with 0.075 boron ions per proton and all alpha power directed to protons, the share of fusion power left after bremsstrahlung turned negative.[^15] The benchmark could not resolve the shift in optimum temperature.[^7]

## Trace

D20–23, T-128–134, benchmark T-010, C11-V1–V5, R74–78 and R88.[^16] Drivers include scripts/check_council11_round2.py, scripts/pb0d_check.py, scripts/zero_d_advanced_fuels.py and scripts/screen_high_beta_layouts.py. Survey references include [Wurzel2021, Appendix D], [Xie2024, p. 144, Fig. A.1], [Fisch1994, p. 1554], [Putvinski2019, p. 4] and [Barr1983, p. 110].

[^1]: [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^2]: [records/LAB_RECORD.md, line 243](../../records/LAB_RECORD.md?plain=1#L243)
[^3]: [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195)
[^4]: [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242), [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^5]: [findings/zero_d_audit_T132.md, line 40](../../findings/zero_d_audit_T132.md?plain=1#L40), [findings/zero_d_audit_T132.md, line 41](../../findings/zero_d_audit_T132.md?plain=1#L41)
[^6]: [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242)
[^7]: [records/LAB_RECORD.md, line 119](../../records/LAB_RECORD.md?plain=1#L119)
[^8]: [records/LAB_RECORD.md, line 237](../../records/LAB_RECORD.md?plain=1#L237)
[^9]: [findings/zero_d_audit_T132.md, line 27](../../findings/zero_d_audit_T132.md?plain=1#L27)
[^10]: [findings/zero_d_audit_T132.md, line 26](../../findings/zero_d_audit_T132.md?plain=1#L26)
[^11]: [notes/fuel_and_structure_survey.md, line 70](../../notes/fuel_and_structure_survey.md?plain=1#L70), [records/LAB_RECORD.md, line 731](../../records/LAB_RECORD.md?plain=1#L731)
[^12]: [records/LAB_RECORD.md, line 1192](../../records/LAB_RECORD.md?plain=1#L1192)
[^13]: [records/LAB_RECORD.md, line 241](../../records/LAB_RECORD.md?plain=1#L241), [records/LAB_RECORD.md, line 242](../../records/LAB_RECORD.md?plain=1#L242)
[^14]: [records/LAB_RECORD.md, line 903](../../records/LAB_RECORD.md?plain=1#L903)
[^15]: [scripts/pb0d_check.py, lines 241–245](../../scripts/pb0d_check.py?plain=1#L241-L245), [scripts/pb0d_check.py, lines 317–321](../../scripts/pb0d_check.py?plain=1#L317-L321), [records/LAB_RECORD.md, line 119](../../records/LAB_RECORD.md?plain=1#L119)
[^16]: [records/LAB_RECORD.md, line 1192](../../records/LAB_RECORD.md?plain=1#L1192), [records/LAB_RECORD.md, line 1195](../../records/LAB_RECORD.md?plain=1#L1195), [records/LAB_RECORD.md, line 728](../../records/LAB_RECORD.md?plain=1#L728), [records/LAB_RECORD.md, line 732](../../records/LAB_RECORD.md?plain=1#L732), [records/LAB_RECORD.md, line 903](../../records/LAB_RECORD.md?plain=1#L903)
