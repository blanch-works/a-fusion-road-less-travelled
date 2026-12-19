# Can a tandem mirror let the helium out and keep the fuel?

> **Fuel** · Deuterium and tritium (D–T)[^1]\
> **Geometry** · Straight magnetic mirror with an electric plug at each end[^2]\
> **Operating point** · 3 GW fusion, 300 m, ions at 30 keV, fuel density 5 × 10¹⁹ m⁻³[^1]\
> **Last decision** · We closed the plain tandem after the helium purge test (T-377, D58)[^3]\
> **Status** · Closed

## In plain words

We closed the plain tandem mirror because gradual refill after the two-end purge pushed the adverse case over the plant's power limit.[^3] The electric plugs that keep D–T fuel in the tube trap cooled helium ash even more tightly. We tested both wave-driven escape and brief openings of the plugs; the two-end purge did clear the ash, but refilling the plugs gradually pushed the adverse case over the electricity export limit.

Fusion-born helium nuclei (alpha particles) start fast and heat the plasma as they slow down. Once cooled, those that stay behind become ash, sit behind the electric plugs, and crowd out the fuel.

In our calculations, some plasma waves grew in the presence of fast alpha particles. We tested whether those waves could steer them out before they cooled.[^4] Even when we granted instant escape on first contact with a suitable wave, too few alphas escaped for the sampled wave spectrum at the assumed resonance width. Once helium cools, electromagnetic forces push helium and deuterium almost identically, making them hard to separate.

Opening both ends briefly cleared the ash, and instant plug restoration stayed inside the export budget. The required gradual refill passed our first grid check, but refining the velocity grid shifted the power bill by more than the margin left. Before running the deciding grid, we tightened the pass rule. Opening the ends let fuel out alongside the ash, pulling electrons out to keep charge balanced; the electron heater then had to cover both that extra exhaust and a dip in beam heating. With gradual refill, the adverse case missed the budget whether stored fuel heat carried across the cycle without loss or the heaters paid each deficit as it arose.[^5] Decision D58 closed this tandem.

## Design

Case P places the electric peak right at the magnetic throat (where the magnetic field is strongest), whereas Cases S and F place it farther out. The parameter κ counts the net additional axial electron–ion pairs leaving per incoming beam atom: 0 for P, 0.5 for S, and 1 for F.[^6] Case P combines a high-field peak with a beam inventory sized in a weaker field, and whether those two fit together remains unproved.[^7] Measured in units of ion temperature, a fuel ion climbs a barrier of height x, while a doubly charged helium nucleus faces twice that height.[^8]

**Ash inventory (killer 5).** Ash fraction is the ratio of thermal helium nuclei to remaining fuel ions. The original slowing estimate allowed about 8.17 s of helium dwell time to hold ash at 5%. We extrapolated the axial-only exit times from meshes 1 and 2 (224 × 320 and 448 × 640 cells respectively[^9]), and the final column below adds a hand allowance of about 49 s for radial escape.[^10]

|Case|Mean axial exit|Birth fraction needing fast exit alone|Extra removal from simulated slowing|Still needed with radial escape|
|---|---|---|---|---|
|P|85 s|0.930|0.116 s⁻¹|0.096 s⁻¹[^11]|
|S|2,254 s|0.9973|0.122 s⁻¹|0.101 s⁻¹[^12]|
|F|1,993 s|0.9970|0.121 s⁻¹|0.100 s⁻¹[^13]|

**Species overlap (killer 12).** Helium and deuterium carry almost identical charge per unit mass: 0.4997 against 0.4966 elementary charges per atomic mass unit.[^14] Applying a common non-negative velocity filter to equal-temperature Maxwellian distributions sets three-dimensional hand ceilings on selectivity of 2.83 against deuterium and 1.54 against tritium; depletion or differing particle orbits break that premise.[^15]

**Current cost (killer 6).** Whenever an exhaust channel is poorly selective, it drags out unburnt fuel and raises the power bill. Writing f for the burn fraction, c for the ash ratio, P_H for the fraction of alphas that thermalise, and Σ for the total fractional loss ratio of helium to unburnt fuel, an unchecked steady hand balance gives

f/(1−f) = 2cΣ/P_H ≤ 0.1Σ/P_H.

Keeping the original burn fraction on P, S, and F requires Σ = 1.59, 7.12, and 6.57 respectively.[^16] At the ash cap, gross unburnt fuel loss is (2.62 / 2.49 / 2.47) × E_pair/Σ MW — a lower bound below the cap at fixed Σ and P_H — where E_pair is the flux-weighted energy in keV carried away by each escaping fuel ion and its balancing electron.[^17]

On Case P, adding a radial exhaust channel with unit selectivity (no preference for helium over fuel) puts total input power at 563–747 MW with local electron pairing and 1,038–1,113 MW with axial electron escape. Local pairing assumes the balancing electrons leave radially alongside the ions instead of climbing out the ends.[^18] Both ranges include stabilisation and omit drive power, heat conduction, and extra fast-particle losses. Until local closure is actually demonstrated, we assume axial electron loss.[^18]

## Variant cards

### Self-driven alpha waves · parked, contact only

Draining only the alphas' perpendicular energy fell short of the exit target (killer 17). For the sampled wave spectrum at 3 T, assuming perfect wave retention gave exit bounds of 0.83–0.95, and only one wave mode paid for its own leakage at an alpha fraction of 0.01; testing a broader resonance gave 0.694.[^19] On the plain tandem, that broader resonance saturated the calculation and was discarded. Our upper estimate adds 0.02 plus the largest grid-refinement shift seen across the variants.[^20] Only Case S, once both adjustments were added, produced a self-sustaining bound (0.9978) above its 0.997344 requirement; base and doubled resonance widths gave 0.920 and 0.977. Under the alternative electron model, the fastest waves on S and F damp away.[^21]

### Fuel heating · local pass

This concept routes alpha-driven wave energy to deuterons where the magnetic field is slightly stronger. At 3 T, a growing wave mode puts 0.99 of its local absorption into fuel, though that share measures only the split of the small fraction absorbed nearby: the fuel takes just 4–6 × 10⁻⁵ of the alpha drive near the source, while faster modes heat electrons. Where the rest of the wave energy ends up depends on damping along the wave's path, which requires a propagation calculation through the changing magnetic field including electron damping and the wave amplitude at saturation.[^22]

### Electron heating · steady case failed

At 1.25 T with 90 keV electrons, steady wave growth relative to the alpha rotation frequency was at most 5.5 × 10⁻⁵ — a factor of 18 short — with nearly all local absorption going to electrons, so tenfold amplification would need at least 132 m of uniform plasma. Ideal birth rings and shells (narrow alpha velocity distributions at birth) pass locally,[^23] but how much of the alpha population ever encounters those waves remains unknown. Even assuming full coverage on coincident peaks, routing 0.75, 0.80, or 0.85 of alpha energy to electrons allows κ up to 0.07, 0.15, or 0.23 at 300 MW input, while the separated host misses at all three shares.[^24]

### Shallow fuel reflector · open requirement, ejector parked

Simple reversal of escaping fuel at a shallow barrier requires a 0.988–0.997 return probability per crossing across both geometries. Because ions bounce back and forth repeatedly, even a small leak per encounter adds up quickly. Grid refinement did not resolve that exact requirement, and no wave calculation demonstrated the return.[^25] Our four plant benchmarks cover electricity export, recirculating power, tritium supply, and steam production.[^26] At separated x = 2, only granting 78 s of fuel retention kept all four marks; natural retention cost 1,573–2,046 MW after re-optimisation.[^27] For the sampled wave spectrum, ideal escape above 150 keV gave 0.978 against 0.88.[^28] Filtering each wave mode ("line"[^29]) so that electrons take ≥65% and fuel <20% of the positive local dissipation in deuterium, tritium, and electrons combined — which together requires >80% to electrons — gave an exit bound of 0.649 for self-sustaining waves and 0.745 with wave return, both short of 0.88.[^30]

### Travelling ripple · complete lift rejected by hand

A moving magnetic ripple would push alphas along the field lines into wave resonance. An earlier 14 MW estimate used another host's 0.371 MeV threshold. On this machine, lifting every deficient alpha to 1.08 MeV of parallel energy would cost about 68 MW against 30 MW available; even leaving the flattest 6% behind still costs about 57 MW. Particles with almost no initial motion along the field take the most work. Selective lifting only to the first reachable resonance remains untested and would need to leave ≤6% thermalised for ≤30 MW.[^31]

### Alfvén gate · parked

A travelling Alfvén wave would tip alphas into escape directions. Solving the wave dispersion on Case S at two transverse wave numbers (T-364) showed that hot-plasma effects raised the parallel energy floor from the cold estimate's 1.14 MeV to 1.51 or 1.73 MeV. Only 17% or 11% of a 2.2 MeV population qualified against the 30% proposed. Tritons avoided the intended resonance, yet fuel still damped the wave through a different interaction.[^32] What fraction actually exits through the ends remains unknown.

### Final charge round · desk rulings

Out of 20 exhaust proposals reviewed in the final round, only brief plug openings reached a new simulation.[^33] The desk rulings below rely on unchecked hand estimates unless a test number is named.

**Radial exit.** Conditional. Clearing uniform births on P needs a radial diffusivity of about 0.039 m²/s and any sector used must swap magnetic flux tubes; the hand estimate puts the average over the limit if 0.4% of the volume holds 0.377 ash per fuel ion against 0.0487 elsewhere.[^34] Other radial routes need a beat-wave source, mixing control, or field penetration.[^35]

**Trap slow ions.** Slow drain ruled out by hand. On P, using 18 m at each end at eight times the central field, the local bleed rate was 0.8 s⁻¹ against 6.75 s⁻¹ needed, removing only 0.0138 s⁻¹ of the whole thermal helium inventory against 0.116 s⁻¹ needed — a required pumping rate of **6.75/0.8 times** the assumed local bleed.[^36] The separate shelf proposal puts 11.5 m at 20 T between two 25 T crests at each end.[^37] An unbiased shelf with full electrons failed on charge deficit, missing by 0.18 against the 0.005 tolerance (the shelf scores 0.820 on a scale where charge balance is one).[^38] Faster pumping, cold capture, and a solved bias all still need finite throughput, charge closure, and a power cost.[^38]

**Whole-inventory restart.** By 16.4 s, ash reaches ≥0.073 even from a clean start, so shorter burns require a fast reset.[^39]

**Electron capture and radio waves.** Conditional. Capturing an electron lowers helium's charge to He⁺, while stripping removes that electron again. With 30 keV above the outer mirror threshold and a 395 keV kick at 12.5 T, the 25 T guard requires ≤−365 kV for persistent He⁺ or ≤−183 kV if stripped immediately at zero volts.[^40]

**Voltage dip.** Conditional. At 0.007–0.009 useful tags (charge changes) per metre, a single metre costs ≥1,320 MW. The alternative proposal still requires passage through the outer mirror after stripping.[^40]

**Counterflow.** A flat disc failed with a mean exit time of about 106 s; a thin annulus requires a new host and radial leakage ≤0.000203 m²/s.[^41]

**Closed return.** Even short bends (T-365) exceeded 1% residual current under a direction-symmetric arc rule, which takes the highest barrier encountered toward each join and checks both directions.[^42] The straight-throat model (T-347) reproduced, but assuming a fixed capture chance per crossing causes total loss to grow with pitch-angle resolution and misses direct particle traces (which follow individual particles and count survivors near the throat face).[^43] The replacement rate misses the timing. Three delay models calibrated on straight-throat traces failed on held-out traces.[^44] A direct trace with collisions then put the loss of alpha energy to the wall at 1 MeV or above over the 10-point limit for this layout (T-399). Total retention against 85% remains unresolved.[^45] The ash sieve (T-344) leaves thermal residence time unknown.[^46]

**Moving wells.** Conditional on overcoming electron shielding and filling ≥0.187 of wave phases against 0.20 assumed.[^47]

**Relativistic frequency shift.** Needs an internal wave: the shift is only 67 parts per million, and edge-launched drive barely penetrates.[^48]

**Static ripple.** Needs static field penetration and fuel survival. A stationary magnetic variation tips resonant particles toward escape, exposing the fast tails of both fuel species:[^49] a ripple boundary at 180 keV for deuterium also catches tritium at 120 keV (correcting an earlier 53 keV figure).[^49]

### Pulsed purge · failed

The filed power bills carry stored fuel heat across each cycle without loss, using a 0.25 ms release and zero delay. Stretching the release to 0.5 ms adds 0.67 MW on the finest two-end ramp (C3) and 2.5–2.9 MW on the one-end ramp (A2).[^50] On Case P (x = 2.678, 41.76 keV electrons), we modelled opening either one end for 55 ms every 1.5 s or both ends for 129 ms every 5 s,[^51] with balancing electrons leaving axially. Worst-case cycle averages add 50 MW for stabilisation (counted once), 20 MW of lost alpha heat, and plug discharge.[^52]

The product limits are total absorbed input <1,042.1 MW for electricity export (H2), ≤789.5 MW for recirculation (B4), and ≤800 MW for tritium supply (D3); B4 and D3 missed throughout.[^53] Steam production (A5) separately optimises steam-to-purchased-power ≥1.10 with its own efficiencies.[^54]

**Instant controls.** Restoring both plugs instantly cleared H2 at 1,019.8 MW with peak ash 0.0428, whereas the one-end control came in at 1,366.7 MW and 0.0202 ash.[^55] Only finite refills counted.[^56]

**Eligible ramps.** Plug density returned linearly over 55 ms in 8 steps (checked at 16 steps).[^57] Meshes 0, 1, and 2 had 112 × 160, 224 × 320, and 448 × 640 cells, and only the two-end ramp was carried to mesh 2.[^58]

|Opening|Mesh|Peak ash|Worst total MW|
|---|---|---|---|
|One end|0 / 1|0.0199 / 0.0196|1,399.0 / 1,419.3[^59]|
|One end, half duration|0|0.0295|1,101.1[^60]|
|One end, double duration|0|0.0138|1,950.5[^61]|
|Both ends|0 / 1|0.0426 / 0.0419|1,028.7 / 1,038.8[^62]|

The two-end ramp stayed below H2 on both meshes 0 and 1, and its grid and ramp-step shifts passed the original driver check, which compared them against the **coarse** margins.[^63]

Because the 10.1 MW jump from mesh 0 to mesh 1 exceeded the margin left on mesh 1, we ruled the result unresolved. **After seeing those results and before running mesh 2**, we tightened the pass rule: mesh 2 and both extrapolations had to stay below H2, with the final shift smaller than the remaining margin.[^64]

On mesh 2, peak ash held at 0.0416, but total power hit **1,043.2 MW** — 1.1 MW over H2 — and Richardson extrapolations landed at 1,046.8 MW (observed order 1.17) and 1,047.7 MW (first order).[^65] Paying for stored fuel heat at each instant pushed the adverse bill to 1,078.2 MW against 1,042.1 MW. The clean case passes with lossless carry-over,[^66] but under instantaneous metering its extrapolations span 1,041.8 and 1,042.7 MW, leaving it unresolved.[^67] This is a verified reprice of saved cycles while the underlying physics remains preliminary.[^68] After this purge failure, we closed the plain tandem (T-377, D58).[^69]

The open-end windows drained helium fast, at endpoint-equivalent escape rates 2.35 times the steady hand rate for one end (A2) and 2.21 times for both ends (finest C3); the A2 opening averaged 118 kA of fuel current against 36.7 kA by hand.[^70] Across opening and refill, the mesh-2 two-end ramp lost 0.656 of its fuel. Over that window, the clean electron exhaust energy above the closed reference reached 2,219 MJ across both ends. Dividing by the gross outgoing elementary charges from fuel and thermal helium (counting each fuel ion once and each thermal helium nucleus twice, with only the energy subtracted against the closed reference) gives **152 keV per charge**.[^71] Here the anchor is the 50 MW stabilisation allowance;[^72] the clean case includes the anchor but omits the fast-particle penalty and extra discharge current. Reduced beam heating also adds to the cycle debit.[^73] Over the full cycle, the positive electron heating deficit above Case P averaged 456 MW clean and 477 MW adverse, compared with the 62.6 MW needed for refill itself.[^74] These runs assume fixed temperatures, instant refuelling, independent ends, and free switches; plasma stability during the pulse remains unchecked.[^75]

## What was tested

|Test|Question and control|Result|Basis|Standing|
|---|---|---|---|---|
|T-350|Separate heat accounts, variable beam current|Four product passes assuming free ash removal.[^76]|Computed|Verified arithmetic, preliminary products|
|T-355|Perpendicular cooling, fixed parallel speed, random births|3 T ceiling 67.5% of births leaving above 0.4 MeV against 70%.[^77]|Computed|Verified ceiling, preliminary physics, fails|
|T-356|Damping and thermal controls|Growth at harmonics 1–4.[^78]|Computed|Verified local growth, preliminary physics, delivery untested|
|T-358|First contact at 3 T, waves disabled for control|All collision-only axial exits, 0.274 at 30 keV on the 320² grid.[^79]|Computed|Verified bound, preliminary physics, wave proposal parked|
|T-360|Sampled spectrum, natural exits plus first contact with self-sustaining waves|Birth fraction escaping before 45 keV at base width 0.83 / 0.92 / 0.88.[^80]|Computed|Verified contact bounds, preliminary physics|
|T-361|Follow repeated encounters|No trajectory result.[^81]|Unbuilt|Unchecked, parked|
|T-362|Trace ash on ions, voltage re-solved, slowing steps doubled|Extra fuel loss increased electron exhaust[^82]|Computed|Verified model, preliminary physics, dilution cost open|
|T-363|Fuel collection on S|See [dossier 05](05_end_conversion.md).[^83]|Computed|Conditional on exhaust|
|T-364|Filter by heating shares, compare hot and cold waves|Shallow return bound for the sampled spectrum 0.745 against 0.88.[^84]|Computed|Verified controls, preliminary bounds, ejector and gate parked|
|T-364, T-366, T-382, T-392|Electron pocket|See [dossier 03](03_split_ridge_and_rings.md).[^85]|Computed|Rejection withdrawn, cost not converged, budget unresolved|
|T-376|Independent cut boundary, sphere control|Separated x = 2, mesh 3, axial-only mean exit 8.562164 s against 8.18 s allowed, with ash 0.0523[^86] against 0.05.[^87]|Computed|Model check passed, point excluded|
|T-377|Periodic speed and direction, closed-plug control|Particle and energy checks leave plant power uncertainty open[^88]|Computed|Model failed combined test[^89]|

**Extra exhaust on P, S and F.** Dumping surplus ion heat through extra axial fuel loss costs 2.29, 2.83, and 2.98 MW of electron exhaust per MW of ion surplus on P, S, and F respectively, while fast-alpha stock sits at 2.25%, 3.55%, and 3.67% of fuel density.[^82]

**Cycle closure.** On the finest two-end ramp (checking thermal helium alone), the particle imbalance was 0.25% of helium supplied and the energy residual was 0.37% of its energy outflow. Those closure checks do not by themselves put an error bar on plant power.[^88]

## What stopped it

Simply lowering the electric barrier to let ash out lost too much fuel. With κ = 0 and 30 keV electrons, the lowest inputs found before stabilisation were 1,326.4 MW at coincident x = 1.65740 and 1,602 MW at separated x = 1.985.[^90] Even the coincident case missed H2 by 284 MW, and all four commercial products failed, including separately optimised steam, while beam behaviour below x = 2 remains unvalidated.[^91] In the pulsed purge, extra electron heating accounted for most of the rise in the adverse bill, which went over budget under both ways of charging for stored fuel heat.[^92] Wave leakage and limited resonance access have no separate numbered killer.

## What would reopen it

Reopening the search requires demonstrating fast or selective thermal helium removal with replacement fuel, current, stabilisation, and heating all paid on the same balance. The self-driven wave route also needs a wave return path. Decision D58 ended the search.[^93]

## Corrections along the way

- In the perpendicular cooling check (T-355), 183 MW was counted as heat the ions already had; the actual additional heating was 115 MW,[^94] because raising the ion share of alpha heating from 0.307 to 0.50 adds only the difference.[^94]
- The ash-inventory calculation (T-362) dropped the free-exhaust assumption and replaced the provisional thresholds with the actual inventory requirement.[^95]
- Re-solving the electron voltage trimmed incremental heating from 198 to 171 MW on P, 1,210 to 956 MW on S, and 1,300 to 1,030 MW on F.[^96]
- The cut-grid check (T-376) showed the separated axial-only extrapolation of 8.4454 s[^97] was 1.4% low. We repriced the existing refined coincident cap without recomputing either cap; the archived 1,281 MW used the looser coincident cap.[^98]
- We lowered the hand ceiling on velocity-based helium separation from tritium from 2.08 to 1.54.[^15]
- In the pulsed purge test (T-377), we fixed double-counted refill and discharge terms before scoring; each opened end requires 157 MJ to restore.[^99]

## Trace

D54, D58, D59. T-378, T-381–383, T-385 and T-387. R180–189, R211–220. C18-11/13/18, C19-09–11/13. See 01 (host), 02 (pumped), 06 (products), 30 (proton–boron). The wave-growth check (T-356) reproduced the unstable root for the 24 keV reference ring in [Qin2026, pp. 5 and 7, Eq. (30)].[^100] Mechanisms.[^101]

Driver stems in scripts/ include t350_plant_ledger, t355_council18_screens, t356_alpha_waves and t358_first_contact (also T-360), t362_helium_debt, t363_council19_screens, t364_exit_pocket_gate (also T-366), t344_ash_sieve, t347_straight_throat, t365_short_bends, t376_helium_debt_checks, t377_pulsed_purge.

[^1]: [findings/t350_plant_ledger.md, line 29](../../findings/t350_plant_ledger.md?plain=1#L29)
[^2]: [findings/t377_pulsed_purge.md, line 11](../../findings/t377_pulsed_purge.md?plain=1#L11)
[^3]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230), [records/LAB_RECORD.md, line 488](../../records/LAB_RECORD.md?plain=1#L488)
[^4]: [records/LAB_RECORD.md, line 997](../../records/LAB_RECORD.md?plain=1#L997), [findings/t364_exit_pocket_gate.md, line 9](../../findings/t364_exit_pocket_gate.md?plain=1#L9)
[^5]: [findings/t377_pulsed_purge.md, line 16](../../findings/t377_pulsed_purge.md?plain=1#L16), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^6]: [findings/t360_plain_tandem_alpha_exit.md, line 15](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L15), [findings/t360_plain_tandem_alpha_exit.md, line 16](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L16), [findings/t360_plain_tandem_alpha_exit.md, line 17](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L17)
[^7]: [report/audit/evidence_for_release.md, line 99](../audit/evidence_for_release.md?plain=1#L99)
[^8]: [findings/t362_helium_debt.md, line 20](../../findings/t362_helium_debt.md?plain=1#L20)
[^9]: [findings/t376_helium_debt_checks.md, line 14](../../findings/t376_helium_debt_checks.md?plain=1#L14)
[^10]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3), [findings/t362_helium_debt.md, line 22](../../findings/t362_helium_debt.md?plain=1#L22), [findings/t362_helium_debt.md, line 23](../../findings/t362_helium_debt.md?plain=1#L23), [findings/t362_helium_debt.md, line 33](../../findings/t362_helium_debt.md?plain=1#L33), [findings/t362_helium_debt.md, line 34](../../findings/t362_helium_debt.md?plain=1#L34), [findings/t362_helium_debt.md, line 35](../../findings/t362_helium_debt.md?plain=1#L35), [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^11]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3), [findings/t362_helium_debt.md, line 22](../../findings/t362_helium_debt.md?plain=1#L22), [findings/t362_helium_debt.md, line 23](../../findings/t362_helium_debt.md?plain=1#L23), [findings/t362_helium_debt.md, line 33](../../findings/t362_helium_debt.md?plain=1#L33), [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^12]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3), [findings/t362_helium_debt.md, line 22](../../findings/t362_helium_debt.md?plain=1#L22), [findings/t362_helium_debt.md, line 23](../../findings/t362_helium_debt.md?plain=1#L23), [findings/t362_helium_debt.md, line 34](../../findings/t362_helium_debt.md?plain=1#L34), [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^13]: [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3), [findings/t362_helium_debt.md, line 22](../../findings/t362_helium_debt.md?plain=1#L22), [findings/t362_helium_debt.md, line 23](../../findings/t362_helium_debt.md?plain=1#L23), [findings/t362_helium_debt.md, line 35](../../findings/t362_helium_debt.md?plain=1#L35), [findings/t362_helium_debt.md, line 3](../../findings/t362_helium_debt.md?plain=1#L3)
[^14]: [findings/t350_plant_ledger.md, line 225](../../findings/t350_plant_ledger.md?plain=1#L225)
[^15]: [report/audit/evidence_for_release.md, line 104](../audit/evidence_for_release.md?plain=1#L104)
[^16]: [report/audit/evidence_for_release.md, line 105](../audit/evidence_for_release.md?plain=1#L105)
[^17]: [report/audit/evidence_for_release.md, line 106](../audit/evidence_for_release.md?plain=1#L106)
[^18]: [report/audit/evidence_for_release.md, line 107](../audit/evidence_for_release.md?plain=1#L107)
[^19]: [records/LAB_RECORD.md, line 995](../../records/LAB_RECORD.md?plain=1#L995)
[^20]: [findings/t360_plain_tandem_alpha_exit.md, line 104](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L104)
[^21]: [findings/t360_plain_tandem_alpha_exit.md, line 5](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L5), [findings/t360_plain_tandem_alpha_exit.md, line 7](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L7), [findings/t360_plain_tandem_alpha_exit.md, line 104](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L104)
[^22]: [findings/t356_alpha_waves.md, line 69](../../findings/t356_alpha_waves.md?plain=1#L69), [findings/t356_alpha_waves.md, line 111](../../findings/t356_alpha_waves.md?plain=1#L111), [records/LAB_RECORD.md, line 996](../../records/LAB_RECORD.md?plain=1#L996)
[^23]: [records/LAB_RECORD.md, line 997](../../records/LAB_RECORD.md?plain=1#L997)
[^24]: [findings/t350_plant_ledger.md, line 172](../../findings/t350_plant_ledger.md?plain=1#L172), [findings/t350_plant_ledger.md, line 173](../../findings/t350_plant_ledger.md?plain=1#L173), [findings/t350_plant_ledger.md, line 174](../../findings/t350_plant_ledger.md?plain=1#L174)
[^25]: [findings/t350_plant_ledger.md, lines 212–215](../../findings/t350_plant_ledger.md?plain=1#L212-L215), [findings/t350_plant_ledger.md, line 223](../../findings/t350_plant_ledger.md?plain=1#L223), [findings/t350_plant_ledger.md, line 227](../../findings/t350_plant_ledger.md?plain=1#L227)
[^26]: [findings/t377_pulsed_purge.md, line 3](../../findings/t377_pulsed_purge.md?plain=1#L3), [findings/t377_pulsed_purge.md, line 7](../../findings/t377_pulsed_purge.md?plain=1#L7), [findings/t350_plant_ledger.md, line 112](../../findings/t350_plant_ledger.md?plain=1#L112)
[^27]: [records/LAB_RECORD.md, line 999](../../records/LAB_RECORD.md?plain=1#L999)
[^28]: [findings/t364_exit_pocket_gate.md, line 8](../../findings/t364_exit_pocket_gate.md?plain=1#L8)
[^29]: [findings/t364_exit_pocket_gate.md, line 19](../../findings/t364_exit_pocket_gate.md?plain=1#L19), [findings/t364_exit_pocket_gate.md, line 22](../../findings/t364_exit_pocket_gate.md?plain=1#L22)
[^30]: [findings/t387_review5_checks.md, line 23](../../findings/t387_review5_checks.md?plain=1#L23), [findings/t364_exit_pocket_gate.md, line 52](../../findings/t364_exit_pocket_gate.md?plain=1#L52), [findings/t364_exit_pocket_gate.md, line 9](../../findings/t364_exit_pocket_gate.md?plain=1#L9)
[^31]: [report/audit/evidence_for_release.md, line 108](../audit/evidence_for_release.md?plain=1#L108)
[^32]: [records/LAB_RECORD.md, line 1004](../../records/LAB_RECORD.md?plain=1#L1004)
[^33]: [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^34]: [report/audit/evidence_for_release.md, line 336](../audit/evidence_for_release.md?plain=1#L336)
[^35]: [records/LAB_RECORD.md, line 1026](../../records/LAB_RECORD.md?plain=1#L1026)
[^36]: [records/LAB_RECORD.md, line 1027](../../records/LAB_RECORD.md?plain=1#L1027), [report/audit/evidence_for_release.md, line 109](../audit/evidence_for_release.md?plain=1#L109)
[^37]: [report/audit/evidence_for_release.md, line 337](../audit/evidence_for_release.md?plain=1#L337)
[^38]: [records/LAB_RECORD.md, line 1027](../../records/LAB_RECORD.md?plain=1#L1027)
[^39]: [records/LAB_RECORD.md, line 1028](../../records/LAB_RECORD.md?plain=1#L1028)
[^40]: [report/audit/evidence_for_release.md, line 110](../audit/evidence_for_release.md?plain=1#L110)
[^41]: [records/LAB_RECORD.md, line 1031](../../records/LAB_RECORD.md?plain=1#L1031)
[^42]: [records/LAB_RECORD.md, line 494](../../records/LAB_RECORD.md?plain=1#L494), [records/LAB_RECORD.md, line 494](../../records/LAB_RECORD.md?plain=1#L494)
[^43]: [records/LAB_RECORD.md, line 494](../../records/LAB_RECORD.md?plain=1#L494)
[^44]: [findings/t378_replay_audit.md, line 25](../../findings/t378_replay_audit.md?plain=1#L25), [records/LAB_RECORD.md, line 1231](../../records/LAB_RECORD.md?plain=1#L1231), [records/LAB_RECORD.md, line 1240](../../records/LAB_RECORD.md?plain=1#L1240)
[^45]: [findings/t399_capped_trace.md, line 5](../../findings/t399_capped_trace.md?plain=1#L5)
[^46]: [records/LAB_RECORD.md, line 1032](../../records/LAB_RECORD.md?plain=1#L1032)
[^47]: [records/LAB_RECORD.md, line 1033](../../records/LAB_RECORD.md?plain=1#L1033)
[^48]: [records/LAB_RECORD.md, line 1034](../../records/LAB_RECORD.md?plain=1#L1034)
[^49]: [records/LAB_RECORD.md, line 1035](../../records/LAB_RECORD.md?plain=1#L1035)
[^50]: [findings/t377_pulsed_purge.md, line 44](../../findings/t377_pulsed_purge.md?plain=1#L44), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^51]: [findings/t377_pulsed_purge.md, line 26](../../findings/t377_pulsed_purge.md?plain=1#L26), [records/LAB_RECORD.md, line 488](../../records/LAB_RECORD.md?plain=1#L488)
[^52]: [findings/t377_pulsed_purge.md, line 37](../../findings/t377_pulsed_purge.md?plain=1#L37), [scripts/t377_pulsed_purge.py, line 22](../../scripts/t377_pulsed_purge.py?plain=1#L22), [scripts/t377_pulsed_purge.py, line 546](../../scripts/t377_pulsed_purge.py?plain=1#L546)
[^53]: [findings/t377_pulsed_purge.md, line 3](../../findings/t377_pulsed_purge.md?plain=1#L3), [findings/t377_pulsed_purge.md, line 7](../../findings/t377_pulsed_purge.md?plain=1#L7)
[^54]: [findings/t350_plant_ledger.md, line 112](../../findings/t350_plant_ledger.md?plain=1#L112)
[^55]: [findings/t377_pulsed_purge.md, line 51](../../findings/t377_pulsed_purge.md?plain=1#L51), [findings/t377_pulsed_purge.md, line 48](../../findings/t377_pulsed_purge.md?plain=1#L48)
[^56]: [scripts/t377_pulsed_purge.py, line 792](../../scripts/t377_pulsed_purge.py?plain=1#L792)
[^57]: [findings/t377_pulsed_purge.md, line 29](../../findings/t377_pulsed_purge.md?plain=1#L29)
[^58]: [findings/t377_pulsed_purge.md, line 33](../../findings/t377_pulsed_purge.md?plain=1#L33)
[^59]: [findings/t377_pulsed_purge.md, line 49](../../findings/t377_pulsed_purge.md?plain=1#L49), [findings/t377_pulsed_purge.md, line 50](../../findings/t377_pulsed_purge.md?plain=1#L50)
[^60]: [findings/t377_pulsed_purge.md, line 55](../../findings/t377_pulsed_purge.md?plain=1#L55)
[^61]: [findings/t377_pulsed_purge.md, line 56](../../findings/t377_pulsed_purge.md?plain=1#L56)
[^62]: [findings/t377_pulsed_purge.md, line 52](../../findings/t377_pulsed_purge.md?plain=1#L52), [findings/t377_pulsed_purge.md, line 53](../../findings/t377_pulsed_purge.md?plain=1#L53)
[^63]: [scripts/t377_pulsed_purge.py, line 798](../../scripts/t377_pulsed_purge.py?plain=1#L798), [scripts/t377_pulsed_purge.py, line 804](../../scripts/t377_pulsed_purge.py?plain=1#L804), [findings/t377_pulsed_purge.json, line 999](../../findings/t377_pulsed_purge.json?plain=1#L999)
[^64]: [findings/t377_pulsed_purge.json, line 992](../../findings/t377_pulsed_purge.json?plain=1#L992), [scripts/t377_pulsed_purge.py, line 806](../../scripts/t377_pulsed_purge.py?plain=1#L806), [scripts/t377_pulsed_purge.py, line 704](../../scripts/t377_pulsed_purge.py?plain=1#L704), [scripts/t377_pulsed_purge.py, line 705](../../scripts/t377_pulsed_purge.py?plain=1#L705), [scripts/t377_pulsed_purge.py, line 706](../../scripts/t377_pulsed_purge.py?plain=1#L706), [findings/t377_pulsed_purge.md, line 62](../../findings/t377_pulsed_purge.md?plain=1#L62)
[^65]: [findings/t377_pulsed_purge.md, line 54](../../findings/t377_pulsed_purge.md?plain=1#L54), [findings/t377_pulsed_purge.md, line 62](../../findings/t377_pulsed_purge.md?plain=1#L62)
[^66]: [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^67]: [findings/t377_pulsed_purge.md, line 3](../../findings/t377_pulsed_purge.md?plain=1#L3)
[^68]: [findings/t381_purge_stock_check.md, line 5](../../findings/t381_purge_stock_check.md?plain=1#L5), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^69]: [findings/t377_pulsed_purge.json, line 1049](../../findings/t377_pulsed_purge.json?plain=1#L1049), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^70]: [findings/t377_pulsed_purge.md, line 14](../../findings/t377_pulsed_purge.md?plain=1#L14), [findings/t377_pulsed_purge.md, line 15](../../findings/t377_pulsed_purge.md?plain=1#L15)
[^71]: [findings/t377_pulsed_purge.md, line 83](../../findings/t377_pulsed_purge.md?plain=1#L83), [scripts/t377_pulsed_purge.py, line 522](../../scripts/t377_pulsed_purge.py?plain=1#L522), [scripts/t377_pulsed_purge.py, line 552](../../scripts/t377_pulsed_purge.py?plain=1#L552), [scripts/t377_pulsed_purge.py, line 559](../../scripts/t377_pulsed_purge.py?plain=1#L559), [scripts/t377_pulsed_purge.py, line 564](../../scripts/t377_pulsed_purge.py?plain=1#L564), [scripts/t377_pulsed_purge.py, line 567](../../scripts/t377_pulsed_purge.py?plain=1#L567), [scripts/t377_pulsed_purge.py, line 568](../../scripts/t377_pulsed_purge.py?plain=1#L568), [scripts/t377_pulsed_purge.py, line 592](../../scripts/t377_pulsed_purge.py?plain=1#L592)
[^72]: [findings/t377_pulsed_purge.md, line 37](../../findings/t377_pulsed_purge.md?plain=1#L37)
[^73]: [findings/t377_pulsed_purge.md, line 16](../../findings/t377_pulsed_purge.md?plain=1#L16)
[^74]: [findings/t377_pulsed_purge.md, line 37](../../findings/t377_pulsed_purge.md?plain=1#L37), [findings/t377_pulsed_purge.md, line 38](../../findings/t377_pulsed_purge.md?plain=1#L38), [findings/t377_pulsed_purge.md, line 73](../../findings/t377_pulsed_purge.md?plain=1#L73), [scripts/t377_pulsed_purge.py, line 555](../../scripts/t377_pulsed_purge.py?plain=1#L555)
[^75]: [findings/t377_pulsed_purge.md, line 21](../../findings/t377_pulsed_purge.md?plain=1#L21), [findings/t377_pulsed_purge.md, line 92](../../findings/t377_pulsed_purge.md?plain=1#L92)
[^76]: [findings/t350_plant_ledger.md, line 3](../../findings/t350_plant_ledger.md?plain=1#L3), [findings/t350_plant_ledger.md, line 15](../../findings/t350_plant_ledger.md?plain=1#L15)
[^77]: [findings/t355_council18_screens.md, line 36](../../findings/t355_council18_screens.md?plain=1#L36), [findings/t355_council18_screens.md, line 121](../../findings/t355_council18_screens.md?plain=1#L121)
[^78]: [findings/t356_alpha_waves.md, line 88](../../findings/t356_alpha_waves.md?plain=1#L88)
[^79]: [findings/t358_first_contact.md, line 13](../../findings/t358_first_contact.md?plain=1#L13), [findings/t358_first_contact.md, line 23](../../findings/t358_first_contact.md?plain=1#L23)
[^80]: [findings/t360_plain_tandem_alpha_exit.md, line 3](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L3), [findings/t360_plain_tandem_alpha_exit.md, line 88](../../findings/t360_plain_tandem_alpha_exit.md?plain=1#L88)
[^81]: [records/LAB_RECORD.md, line 472](../../records/LAB_RECORD.md?plain=1#L472)
[^82]: [records/LAB_RECORD.md, line 473](../../records/LAB_RECORD.md?plain=1#L473)
[^83]: [findings/t363_council19_screens.md, line 22](../../findings/t363_council19_screens.md?plain=1#L22), [report/audit/code_review_1_rates_ledger.md, line 50](../audit/code_review_1_rates_ledger.md?plain=1#L50)
[^84]: [findings/t364_exit_pocket_gate.md, line 9](../../findings/t364_exit_pocket_gate.md?plain=1#L9)
[^85]: [records/LAB_RECORD.md, line 493](../../records/LAB_RECORD.md?plain=1#L493), [records/LAB_RECORD.md, line 493](../../records/LAB_RECORD.md?plain=1#L493)
[^86]: [findings/t376_helium_debt_checks.md, line 33](../../findings/t376_helium_debt_checks.md?plain=1#L33)
[^87]: [records/LAB_RECORD.md, line 487](../../records/LAB_RECORD.md?plain=1#L487), [findings/t376_helium_debt_checks.md, line 14](../../findings/t376_helium_debt_checks.md?plain=1#L14)
[^88]: [findings/t377_pulsed_purge.md, line 113](../../findings/t377_pulsed_purge.md?plain=1#L113), [scripts/t377_pulsed_purge.py, line 619](../../scripts/t377_pulsed_purge.py?plain=1#L619), [scripts/t377_pulsed_purge.py, line 627](../../scripts/t377_pulsed_purge.py?plain=1#L627)
[^89]: [records/LAB_RECORD.md, line 488](../../records/LAB_RECORD.md?plain=1#L488)
[^90]: [findings/t376_helium_debt_checks.md, line 44](../../findings/t376_helium_debt_checks.md?plain=1#L44), [findings/t376_helium_debt_checks.md, line 49](../../findings/t376_helium_debt_checks.md?plain=1#L49), [findings/t362_helium_debt.md, line 70](../../findings/t362_helium_debt.md?plain=1#L70)
[^91]: [findings/t376_helium_debt_checks.md, line 51](../../findings/t376_helium_debt_checks.md?plain=1#L51), [findings/t362_helium_debt.md, line 73](../../findings/t362_helium_debt.md?plain=1#L73), [findings/t362_helium_debt.md, line 65](../../findings/t362_helium_debt.md?plain=1#L65), [findings/t362_helium_debt.md, line 7](../../findings/t362_helium_debt.md?plain=1#L7)
[^92]: [findings/t377_pulsed_purge.md, line 73](../../findings/t377_pulsed_purge.md?plain=1#L73), [records/LAB_RECORD.md, line 492](../../records/LAB_RECORD.md?plain=1#L492)
[^93]: [records/LAB_RECORD.md, line 995](../../records/LAB_RECORD.md?plain=1#L995), [records/LAB_RECORD.md, line 1230](../../records/LAB_RECORD.md?plain=1#L1230)
[^94]: [findings/t355_council18_screens.md, line 59](../../findings/t355_council18_screens.md?plain=1#L59)
[^95]: [findings/t362_helium_debt.md, line 8](../../findings/t362_helium_debt.md?plain=1#L8)
[^96]: [findings/t362_helium_debt.md, line 87](../../findings/t362_helium_debt.md?plain=1#L87), [findings/t362_helium_debt.md, line 88](../../findings/t362_helium_debt.md?plain=1#L88), [findings/t362_helium_debt.md, line 89](../../findings/t362_helium_debt.md?plain=1#L89)
[^97]: [findings/t376_helium_debt_checks.md, line 34](../../findings/t376_helium_debt_checks.md?plain=1#L34)
[^98]: [records/LAB_RECORD.md, line 487](../../records/LAB_RECORD.md?plain=1#L487), [findings/t376_helium_debt_checks.md, line 44](../../findings/t376_helium_debt_checks.md?plain=1#L44)
[^99]: [findings/t377_pulsed_purge.md, line 39](../../findings/t377_pulsed_purge.md?plain=1#L39)
[^100]: [findings/t356_alpha_waves.md, line 46](../../findings/t356_alpha_waves.md?plain=1#L46), [report/audit/evidence_for_release.md, line 112](../audit/evidence_for_release.md?plain=1#L112)
[^101]: [report/audit/evidence_for_release.md, line 97](../audit/evidence_for_release.md?plain=1#L97)
