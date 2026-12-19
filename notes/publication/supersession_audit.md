# Supersession and correctness audit

**Release recommendation — hold quantitative sign-off.** The highest-value repairs are the 113 kV comparisons, the stale INTEREX cache and the early dashboards. The largest live physics uncertainty is whether a single end model can pay for charge balance, ash and heat together. No calculation or test was run for this audit.

## How to read test_map.csv

The original snapshot fa1486c had 369 lab test rows plus two explicit placeholders. The map now extends through T-387. The review counts below describe the original snapshot. T-326 uses D50's withdrawal date ([lab record §6, D50](../../records/LAB_RECORD.md#6-decisions-and-gate-verdicts)). T-343 uses the commit date of notes/t343_obscure_variants_triage.md:1–5, referenced by T-345/346 at records/LAB_RECORD.md:447–448. T-370 completed with unresolved path identity (T-384) and a 1 ms vacuum guiding-centre screen. Reconcile missing outputs and Council 20 at freeze. Keep T-108 private pending retrieval and review of its untracked files.

Read verdict and trust from the right, including the short T-360/362/364/366 rows and five rows with extra pipes. Labels compress narrative verdicts. COMPOUND means consult the full row. VERIFIED/PRELIMINARY separates a checked calculation from its interpretation. HIT and MISS score forecasts. T-277 is a verified model result and a forecast miss.

Driver paths include known test entry points and companion scorers. Blank means no standalone driver traced. Upstream IDs are direct code, archived input, control or design links traced in rows, findings, script imports and input filenames. Some shared scripts gained modes later. These are review leads, not a proven historical execution graph. Blank means none established. Rebuild manifests from the actual run revision. Cross-check dependency_closure.md:13–47 for 17 claims with clean-clone input gaps. T-259 supplies archive provenance to T-260/340, not the same coil geometry. T-300 hashes N/t289 and N/t299 (S/t300_veto_check.py:636–637). Newer IDs can supply a comparison added at scoring.

In the original snapshot 82 rows have a replacement or narrower scope, including parked designs and unrun plans. That count cannot measure coding errors. X removes the quantitative claim from public use. Preserve its ID and withdrawal reason. L retains source status plus “not re-audited”. R and P identify the planned checks. T-378 reproduced all twelve selected ranks, including T-298’s unresolved refinement. Rank 13 was skipped. T-380 completed five reviews and T-381–387 checked the decision-sensitive items. See D59. Every published number still needs its own units, case and source.

The yes field names materially exposed outputs from publication_plan §4 and §3. T-362a/b = lifetime / capped price. T-369a/b/c = duty and power / Eq. 9 / D–³He. A/B/C are the register gates, K1–K17 the original mechanisms. A parent can warrant stronger review than a child. “No” means no selected quantity directly depends on this row in this review. Auxiliary comparisons and incidental imports alone get no credit.

## Changes by quantity, ranked by decision risk

Paths below are relative to the snapshot. F = findings/, N = notes/, S = scripts/. “Stale” identifies wording or saved values that would mislead if exported as current. Deliberate old controls and explicitly withdrawn passages can stay in the private evidence chain. All estimates marked U require derivation or replay.

### 1. Separated plug and the open-machine comparator

T-271/274 → T-277/279. At 113 kV moving the potential peak from the throat to the low-field plug changes D/T lifetimes on the finest common mesh (448×640) from 319.64/285.49 to 99.88/85.11 in τ₀. Ratios 0.312/0.298 are relative to coincident. The roughly one-quarter comparison uses Cohen. F/t277_split.md:38–67 and N/t277_check.md:113–143. Never scale pump-only advanced-fuel lifetimes by this ratio.

T-249/280 → T-282. One-group pump rates 0.05561/≈0.081/≈0.101 s⁻¹ at 113/157.5/180 kV become 0.0743/0.0764/0.0763 across 144 groups. Apparent +46/+82% becomes ≈+2.7% at either raised voltage. The old upper 0.0712 missed the 113 kV estimate. F/t280_reprice.md:3–5,50 flags it. F/t282_pump.md:12–16 resolves it. F/t284_screen.md:28 agrees at both raised voltages.

**Stale downstream comparisons.** The following U deltas from N/t277_check.md:119–143 isolate the direct-lifetime change using the old charging conventions. They are sensitivity estimates. Recompute each retained case with its own pump and geometry. T-282's 300 m sampler cannot replace a short-machine calculation.

|Rows and source lines|Former → replacement or disposition|
|---|---|
|243 F/direction_d_screens.md:28–49|Direct-only fraction 97.7/53.0/27.9% → U ≈369/200/105% at 15/20/30 keV. Separate pump-only gate survives.|
|244 same:51–62|Nominal and dual-route passes → U all fail under split surface.|
|245 same:64–73|1/3 GW heat headroom +53.8/+93.2 → U ≈−420/−740 kW/m². Keep dimensions and neutron loads.|
|246–247 same:75–96|Required deposition 57.9 → U ≈166%. 3 GW spare +69.6/+45.7 → U ≈−575/−600 MW. Keep prompt geometry.|
|249 same:108–128|Low-density nominal/upper margin after reserve +111/+31 → U −538/−612 MW. Remove “conditional physics lead” at line 128.|
|251 F/t251_short_mirror.md:3,15–25|Paired +17/+211 → U ≈−661/−467 MW.|
|252–253 same:27–47|Paired +280/+235 → U ≈−398/−443 MW. End +36/−85 → ≈−605/−720 MW. Required deposition 64/84 → ≈171/191%.|
|257 F/linked_mirror_evidence.md:85–107|Standalone +236 MW at 1 s retained. Paired comparator +280 → U ≈−398 MW reverses ranking.|
|258–259 F/t251_short_mirror.md:49–81|Neutral optimum +341/+304 → U ≈−337/−374 MW. Ideal drift +139/+40 → ≈−500/−600 MW. Retain measured current routing.|
|262 F/linked_mirror_evidence.md:38–50, especially 46–47|Open parity 0.911/1.128 → U ≈0.41/0.50 s. Keep coil gap, size and standalone 0.718/0.888 s.|
|265 F/t251_short_mirror.md:113–128|Nominal ideal −0.38 → U about −620 MW. Already parked.|
|266 F/direction_d_screens.md:130–165, especially 158–159|Positive targets 0.0688/0.2452 m²/s lose their 113 kV basis. Preserve MF-005 arithmetic 5.01 vs 140.27 MW and evidence gap.|
|271/274/275 N/t271_analysis.md:95,102 (untracked), F/t275_closure.md:7–29,45–55|Historical coincident and assumed ash budgets only. F/t277_split.md:60 and T-282 put the 113 kV machine in deficit.|
|281 N/t281_plug_support.md:121,159–170,335,358 and N/t277_check.md:162|Single-group rates or scenarios conditioned on them. Keep as forecasts or controls only.|

No corresponding change to T-248's free-end ceiling, T-250 independent families, T-254–256 geometry/experiment, T-260/261 clearance or T-263/264 geometric tests. T-280 direct lifetimes remain usable. Do not drop an entire file because one output changed.

### 2. Raised potential, charge, waves and helium

- T-283 → 290 → 298/301 → D46. At 180 kV, 5 T, Rₚ 0.3, 45 keV ash, +108.0 MW after reserve becomes −4.0 MW including central radiation and kinetic electrons. Lowering to 3 T gives +280.3 under that scalar model. F/t283_budget.md:3–5 and records/LAB_RECORD.md:12 retain the intermediate results. F/t290_budget.md:5–12 gives their limits. At 5 T the flat 0.0763/s becomes M-profile 0.1209/s. In the species calculation 5 T flat +191.5 → M +84.8 MW, 3 T M +253.9. F/t298_pump_profile.md:44–49 and F/t301_budget.md:12–20. Do not present these distinct heat balances as one sequence of independent debits.
- T-287/296 → 305. Replace extrapolation beyond x = 7 by measured fits through 10. Dip-face factors 0.206/0.193/0.180 at 8/9/10. F/t305_electrons.md:7–27 finds roughly 1.3–1.7× error underestimation. Check T-290/295/296/301 deep rows individually, retain their original assumptions. The extension supports the trend.
- T-300/322 → 325 → D46. A positive budget still needs local neutralisation. 0.304 n₀ beam vs 0.199 connected ceiling and 227 vs 347 A. The fit changes the question from a sampled beam to nonnegative mixtures, leaving a 0.0479 n₀ frozen-fuel deficit in bin 2. T-354 changes the baths. T-364 P1 free capacity 71.48/80.09 MW at 32/64 bins stands. T-366 → T-382: WITHDRAWN for double division by Δκ. Fill 37.5% overall and 52.2% in bin 20. Free upkeep 87.5/95.2 MW. Paid 113.96/125.10 MW straddles 120 MW, unresolved. R188 parked.
- T-346 → 349. Rising RF envelope 106 ion-only passes → zero with electron displacement. T-387 preserves all 18 conditional falling passes after phase alignment, minimum closed external Q 1,284,284 at 100 MW. F/t346_rf_anchor.md:3–12,179 explicitly distinguishes the earlier sign. No live reversal of that correction found.
- T-350 → 362/D54. Four power-only passes → zero at natural 5% ash. Axial-only lifetimes 85/2254/1993 s vs 8.17 s, capped minima 1326.40/1602 MW (T-376 refined coincident cap). F/t350_plant_ledger.md:15 and F/t363_council19_screens.md:5 already condition the old passes. T-363's 140.8 MWe fuel-only ceiling survives as a subsystem result. T-376/377 → T-381: corrected cut average 8.562164 s leaves the exclusion and price unchanged. Adverse purge miss 1.1 or 36.1 MW depending on stored heat accounting. D58 stands.
- T-358 → 360 → 362/364. 0.694 vs 0.70 concerns R180. Plain-host funded base bounds 0.83/0.92/0.88 exceed 0.70, but H5 requires 0.930/0.9973/0.9970. Different hosts. F/t360_plain_tandem_alpha_exit.md:3–5 records the older strict marks 0.94/0.998/0.998. Use F/t362_helium_debt.md:3–8 for the ash requirement. F/t364_exit_pocket_gate.md:52–53 gives 0.744634 including five unfunded lines (T-387) vs 0.649 funded under the share cut. Neither reaches 0.88. These are bounds for the sampled spectrum. The cuts concern positive local dissipation per line.
- T-368 → 369. Retain Eq. 9 discrepancies 3.993/5.656 vs 3.5/5.9 s in both editions. The journal B net changes 74.5 → 74.4 MWe printed. F/README.md:113 heading names v1 only although the body includes both. Verify both sources again before publishing.

### 3. Early code, assumptions and archived values

- T-017/020/023 → 026/027. Axial absorption 97–99% then 94–98% boron and a 52–68% proton exception assumed travelling waves. Trapped rms half-widths 13–17 cm at 5 m and 22–26 cm at 10 m change the observable. The quoted 7–19× velocity reduction spans −4.5 to 13.6 on matched pairs, only one of 18 in that band. See F/F001_boron_capture_ibw_channeling.md:123–126. F/g4_boron_capture_dashboard.html:301,305,313,325,338 and F/stage2_em_pic_dashboard.html:260–264 retain old arguments. S/build_stage2_dashboard.py:136,328 regenerates them. Preserve T-011's distinct local species work.
- T-022 → 028/029. Raw 82–88% load and 70–88% corrected reversible claim withdrawn. Proton share 42→28→18→8% and extracted energy 107→78→61→21 J/m² with particle count. **Stale** STAGE2_COUNCIL_BRIEF.md:74,87, F/F001_boron_capture_ibw_channeling.md:99 (withdrawal 108,132–134), F/stage2_em_pic_dashboard.html:101,236,268 and S/build_stage2_dashboard.py:247,300,332. Drop generated dashboards and generators together. Historical quotations in N/council5_round1_brief.md:123 and records/COUNCIL_LEDGER.md:60,1012 need withdrawal context.
- T-065 → 094. Oxygen 0.003% stops n = 3 for a Maxwellian. Reshaping leaves ≈0.0005 of linear damping. T-092/071 shelf approximation 1.3–2.0% drag → 9.0–10.1% via transit integration. T-070's ideal reflecting wall is distinct. F/stage3a_s6a_alpha_channel.md:353 carries the withdrawal.
- T-107/109 → 118/123. Collisionless Gaussian pass at 3 T, 12 m, 3 kV/m loses fuel with scattering. F/stage3a_s6a_alpha_channel.md:539,555,612 separates the short-cell failure and reactor extrapolation. T-111 → 120/122. At 0.12 the n = 4 absorption ratio to nonrelativistic falls to 1.4 × 10⁻⁶. n = 2 reaches the axis with 2.2 power e-foldings at 0.16. Restrict opacity to tested higher harmonics.
- T-124 → 126/127. At trapped/passing ≤0.3, 300 m, 6 m barrier, 40 s → 19.5 s qualifying or 28 s interpolated. Spherical pitch kicks push the old pump row to 0.364. The 28 s in F/stage3a_s6a_alpha_channel.md:612 is labelled as interpolated. Preserve T-131 pump-only times.
- T-130 → 132/133. Fixed electron temperature “no breakeven” → finite conditional roots including 18.4/32.8/60.5 s with iterated field and 18.0/30.3/49.5 s at held β. F/zero_d_audit_T132.md:11 already flags the artefact. Test reused rate functions separately from the old optimiser.
- T-135 → 136. Required D clock 99.1–104.8 ion collision times in one advanced-fuel grid survives. The axial escape-cone argument fails. Regular-orbit survival is only 4.1–8.7 ion collision times (T-136). T-137/138 → 330. R112's 200–500× advanced shell gap cannot transfer to D–T. The separate LSX extrapolation gives 38–101× allocated-channel (28.10–69.41× total loss, T-386). N/t330_frc_line_review.md:71–88 distinguishes them. T-337 stopped before validation. T-335 → D59: PARKED. Four 512-loop trials pass retrospectively (0.86% best vs 1.15% selected). The 16–128-loop fits miss and winding hardware remains unpriced.
- T-143 → 147. “2.4 γ/k²” → 0.0198 d²ρᵢ²Ωᵢ for D, 7.6 times the source's own γ/k². Old sensitivity range in N/council13_round2_outcome.md:11, corrected N/saturation_law_measured.md:17,122. Preserve T-141 as conditional, favour T-148 for printed laws.
- **T-151 → 152, confirmed stale cache.** At 3 mTorr, η = 0, kρₑ = 0.194, F/t151_interex_points.json:11046–11052,19595–19601 records zero and complete, 20809–20813 repeats zero in the comparison. F/t151_interex_points_diagnostic.json:7–24 gives γ/Ωᵢ = 1.713664. Commit 5ab4cee precedes 3083e23. Regenerate without old checkpoint, including derived comparisons. T-152 reports one changed growth in 300 and 40 additional damped counts. S/t156_council14_kernel_checks.py:335–341 reads nominal-η peak only. No affected downstream peak located. T-139/144/149 outside the alias regime per T-152. Check S/t141_flux_matched_shell.py:32 and S/t144_eta_scan.py:99 against the exact T-139 hash given its dirty working copy.
- T-145 → 154/155. At d = 0.2 the single precision reference 7.38 × 10⁻⁴ rises to 1.021 × 10⁻³ at 256 and 1.197 × 10⁻³ at 512 markers in ρᵢ²Ωᵢ. No converged absolute flux. T-156 changes the fastest harmonic at d = 0.1, T-188 limits the laser comparison. T-215's 38.96% matched-age reduction remains box-specific after T-216/242. D37 assigns zero assured savings.
- T-235 → 236. Original 3 T floor 42.393% vs 41.507% required becomes unresolved with species cutoffs and dilution. 3.5 T clears the 5% helium case. Preserve the old undiluted control separately.
- T-307 → 311/D47. Single-rate 75.7/77.9% → clock laws 75.4–77.1/77.5–79.3% at 30/24 keV. F/t307_alpha_band.md:9–12, F/README.md:21–23 and N/t310_options.md:130 mark the old result. **Stale comment** S/t327_polarised_alphas.py:49 calls k1 calibrated. It is the starting rate, 76.82/79.01%, correctly labelled in F/t327_polarised_alphas.md:102–105 and N/t329_polarised_fuel.md:106. Preserve the measured drift delay. Reopen D47 on halved traced loss above 1 MeV or ≥85% retention.
- D48/49 narrow scope. Keep rotor torque calculations and compensated-return geometry. Axis offset 0.256 a vs 0.1 a. T-365 reaches 0.05–0.09 a in variants but trapped-current residual 3.1–6.1% vs 1% fails. Require well, current closure, clearance and centring on one field. F/t365_short_bends.md:5–9. T-383 restores single-arc reversal symmetry. All 21 main and 8 doubled rows still fail. No bare return earns transport credit.
- T-311 → T-383: restore histogram overflow (20.6–20.9 / 18.5–18.7 points at 30 / 24 keV) and pool safe reset visits below 1 MeV (99.75% / 99.76%). Gross retention and D47 stand.
- T-347 → T-383 → T-385: original retention unconverged. The replacement rate misses held-out timing. The 85% test is unresolved.
- T-370 → T-384: counts agree, membership UNRESOLVED because both solvers exceed one label change. T-373 supersedes the stage A stop with a completed stage B failure on the vacuum well. Circuit resolution remains open. Stage C did not run. The broad published profile remains open under D59.
- T-345/348/352/355 → T-386. Consistent refill gives 138/24 plasma passes, 92/24 reversals and zero hardware passes. Sealed Pb–17Li peaks at 29.650 keV and 3.050 PW, with 0.016 confined to the capped stress case. A8 field-only gains 15.14/14.52, joint 16.22/14.58. C1 pressure ceilings 5.16/7.64%. B26 whole-alpha ion shares span 0.420–0.673. H1 timing and B8 drift remain open.

## Independent review order

Rank by distinct exposed headlines plus mechanisms, counting a target once per family across yes cells. H and K overlap across families. These are selected material links, not exhaustive reachability counts. Assign T-364's P1 contribution to T-366 to Charge and its W2 to Contact. Assign T-362's price and hybrid links to Ledger, its remaining links to Axial. Times below are shared across grouped checks.

|Rank and family|H / K|Confidence now and first independent check|
|---|---|---|
|1 Rates|11 / 3|Moderate. Reconstruct Bosch–Hale units, branch energies, identical-reactant half factor, density split and fixed-β versus iterated-field conventions. Compare T-133, T-240 and T-369 without calling shared rate code.|
|1 Ledger|10 / 4|High for algebra, low for integrated feasibility. Audit T-275/296/301/350 current signs, particle A versus charge A, MW versus MWe, electron floor, drag credit, extra fuel loss and product-specific optimisation. Verify all host keys and both ends.|
|3 Axial|10 / 3|Moderate, strongest on T-277 D/T. Derive τ₀ mass/charge scaling and absorbing union for T-362 helium independently. Compare survival slope and first exit, boundary-cell quadrature, interpolation near x = 1.985 and mesh convergence.|
|4 Bend|4 / 5|Moderate on tested trajectories, low on extrapolation. Reverse field/charge, check guiding-centre signs, first wall crossing, per-arc residual before summation, seed weights and late-time slope. Recover T-311 calibration NPZs (S/t311_alpha_dwell.py:6).|
|5 Pump|4 / 4|Moderate to low. Check spherical drift, independent seed groups versus paired differences, cold/warm entry, removal weights, trapped fractions and 5 T to 3 T scaling. T-298 gates changed (F/t298_pump_profile.md:130).|
|6 Heat|5 / 2|Moderate on balances. Close cylindrical areas, exchange signs and ash branches. Reconstruct MF-005 with two mass conventions and preserve coefficient uncertainty.|
|7 FRC|4 / 2|Moderate for prescribed geometry, low on transport. Check skin-depth mass weighting, peak versus mean, tip fit and field normalisation. Never substitute confinement clocks.|
|7 Pulse|4 / 2|Moderate on reduced equations. Integrate depletion independently. Recheck assumed plateau, two ends, energy recovery order and dwell criterion.|
|9 Alpha|3 / 2|Moderate for stated masks. Count prompt and delayed escape once, separate gross from deposited energy, double time resolution, compare common random numbers and independent groups. Test drift memory and first-contact event order.|
|10 Anchor|2 / 2|Moderate. Check pressure sign, MJ interpretation, complex circular basis, electron inertia, envelope derivative and loaded versus external Q.|
|11 Spin|1 / 2|Moderate kinematics, low on source transfer. Check gyromagnetic sign, near-zero initialisation, residence distribution, burn preference and particles/s per species.|
|11 Contact|2 / 1|Low outside the bound. Recompute Landau sign, group-velocity power leakage, grid edge, funding test, harmonic overlap, contact widths and share filter. S/t356_alpha_waves.py:29–30,52–53 and S/t364_exit_pocket_gate.py:130 need private spectra or regeneration.|
|11 Industry|3 / 0|High table arithmetic, low on interpretation. Two independent page readings per edition, pressure convention, regional stored energy and loss definitions. No proprietary pulse inference.|
|14 Bubble|1 / 1|Moderate. Deflection clock, survivor normalisation, fit window and bootstrap unit.|
|14 Evidence|1 / 1|Low on extrapolation. Verify LSX reference radius, exponent, temperature convention and scale range against primary tables.|
|14 Linked|2 / 0|Moderate. Check coil order and signs, periodic copies, current units, minimum gap and pixel-to-axis calibration. Separate SLAM-A and Qiu inputs.|
|14 Charge|1 / 1|Low near 120 MW. Repeat with both resolutions, fixed populations, constrained fits and free versus paid sustainment. Check no cached column was drawn from the wrong potential.|
|18 Waves|1 / 0|Moderate for local response. Rebuild root identity across harmonics and check sign of species work.|
|18 Collision|1 / 0|Moderate. Validate Legendre eigenvalues, spherical Jacobian, Eq. 7 versus Eq. 8 domain and normalisation.|
|18 Channel|1 / 0|Moderate to low. Restore raw member weights, paired phase and signed net over bulk. Test step halving at a fixed number of transits.|
|18 Roots|1 / 0|High on diagnosed failure. Independently count both phase turns using spacing below one eighth period, vary box boundaries and verify no stale checkpoint reuse.|
|18 Survey|0 / 1|Moderate on K17 arithmetic only. Recalculate angular measure above 371 keV parallel and compare against the limit with the same exit surface.|

Zero selected targets for Box, PIC, Minority, Operations, Rotor and Pinch. Retain failed controls and limits. Require a new gate before promoting any to headline. For all families compare saved input hashes with generating revisions, use fresh output names, require analytic or limiting control, conservation where applicable, and a converged observable with uncertainty smaller than the decision margin.

## Before D33

Use records/LAB_RECORD.md:80–81 and D33, not row order alone. All 19 selected early IDs below are dated before 12 December. Some later-numbered work overlapped Council 14. No other selected claim parent falls on that boundary.

1. R T-133 carries the rate library. Test corrected balances and trace constants into every named driver. P T-127 carries the pitch-kick repair through part E. Distinguish shared code from reusing the 28 s answer.
2. R T-151/152 carry the search-defect claim. Rebuild the cold cell and all cached summaries. P T-137/138 carry the advanced-fuel comparison and the empirical-source audit. Check against independent R T-330 desk arithmetic. P T-136 carries the regular bubble clock.
3. R T-107 and P T-104 supply the p–B side of K5. Verify the inferred 10–14 ms at the stated energy and fuel tolerance. D22/R94 separately supply K10's U ≈400 kg/GW decay inventory. Check stock versus annual production before release.
4. P T-005/006/007/008/011 support the G4 controls and local work. P T-045/050/054/058/079 support the fuel-sink result. Restore the untracked S3b/S6a arrays or publish a narrower reproducible detuning claim. The old PIC partition is excluded.

## Cost and decision

Estimates for the selected quantities only. Local CPU and GPU slot minutes. No jobs launched. These are forward costs for independent checks, excluding map preparation, general porting, new science and a complete repeat of each historical sweep.

|Class|IDs|Agent hours|CPU min|GPU min|Stop rule|
|---|---:|---:|---:|---:|---|
|R|39|19–27|180–330|75–120|31 scripted rows plus eight desk derivations. Cold-start critical quantities and their controls. Stop on any changed sign, decision, unit or missing input.|
|P|60|10–16|90–180|55–115|Replay archived inputs and add one paired resolution point per distinct operator family. Stop on a failed tolerance or an untraceable parent.|
|L|230|1–2|0|0|Check public status wording and cross-links only.|
|X|42|0.5–1|0|0|Exclude quantitative claims and preserve withdrawal reasons.|
|Total|371|30.5–46|270–510|130–235|Hold affected descendants until a fresh estimate and independent review.|

Basis for R includes T-298/304/308/322 at about 35 + 9.4 + 10.7 + 13.1 active GPU minutes, T-362 L3 at 76 seconds and room for checks. CPU anchors include T-283 812 s, T-350 388 s, T-356 ≈14 min, T-360 ≈10 min and T-366 364 s. P assumes small representative refinements, not repeating T-309's 67.2 minutes or T-154's 298. Raw-data regeneration beyond these limits is uncosted. Check the T-350 full archive (S/t363_council19_screens.py:29), T-356 spectra, pocket columns and S3b inputs before allocating a slot. Reclassify a blocked claim as withheld, never silently count it as passed.

**Confidence by period.** Through D33, moderate for isolated analytical checks and low for old aggregate claims because withdrawals survive in exported-looking files. D33–D45, moderate for operator tests, low for absolute transport and transplanted budget values. After D45, stronger lineage for controlled arithmetic but weak evidence for host feasibility. No defensible all-tests correctness figure follows from verdict counts.

**Most likely remaining errors, ranked by likelihood and consequence**
1. **Wrong host or stale input in a later balance.** T-350 sources multiple generations of closure and T-364 reads private wave output. A correct regression can reproduce the same stale input. Rebuild the P/S/F and A7 manifests from raw keys before reading optimiser results.
2. **A boundary or interpolation choice decides the ash or pocket threshold.** T-381 confirms separated x = 2 is excluded. T-382’s conservative paid pocket price changes sides across two grids.
3. **Correlated samples or time-window selection shrink errors.** T-280's apparent trend vanished, T-305 found optimistic errors and T-311 reuses T-307 paths. Resample whole independent groups and compare common windows. These are risk judgements, not three newly demonstrated defects.
