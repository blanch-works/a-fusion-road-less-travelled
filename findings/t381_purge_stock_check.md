# T-381 · Fuel energy during a pulsed purge and the helium boundary quadrature

**Question.** Does the direction of the T-377 adverse miss survive paying for the change in stored fuel kinetic energy before clipping the ion heater at zero? Does the T-376 cell-average error alter its separated x=2 result?

**Yes for C3.** The corrected adverse input on the finest recorded mesh is **1078.189 MW**, 36.089 MW above the 1042.1 MW mark. The last movement is +4.881 MW. The two extrapolations give 1082.179 and 1083.070 MW. Even the most favourable release timing tested misses under stress. The clean extrapolations straddle the mark. This is a reprice of T-377's saved cycles. The direction is clear for the specified adverse ledger. Physical feasibility remains preliminary.

**T-376 stays excluded in the axial trace model.** The corrected finest cut average gives 8.562164 s and ash .05233131, against 8.180728 s and .05. Coincident capped input stays 1326.40 MW.

**A2 stock stop.** The conservative starting-stock sensitivity for A2 was .228685 MW, above the .1 MW gate. Its corrected fuel bill is withheld. A2's count-based opening measurements and the original timing comparison do not use that stock. No kinetic repeat was started.

## A · Saved-cycle reprice

[Driver](../scripts/t381_purge_stock_check.py) · [scored JSON](t381_purge_stock_check.json) · [T-377 reference](t377_pulsed_purge.json) · [tests](../tests/test_t381_purge_stock_check.py). The four ramp units under `logs/t377/units` are C3 meshes 0, 1 and 2 and A2 mesh 0. The JSON records the input and script hashes. The launcher's CPU slot ran all jobs serially. The original T-377 driver and both archived result files retain their original hashes.

### Method and gates

1. Read each last-cycle record and the opening lumps. Rebuild the original ramp meter from the filed P host on the exact T-377 bins. Independently call the unchanged T-377 price function. Require both calculations to reproduce every archived adverse total within .001 MW before altering any price. C3 recovered 1028.717753, 1038.784280 and 1043.245319 MW. A2 recovered 1399.049935 MW. Largest discrepancy 2.28×10⁻¹³ MW.
2. Form the union of the pricing boundaries, all species' step endpoints and all release boundaries. Use constant integrated rates per saved step and linear interpolation of stocks. Halve every resulting bin for a control. The timing used for the main comparison stays .25 ms with zero delay. The clean bill includes the 50 MW anchor. Adverse adds discharge current and the flat 20 MW stress. Retain the original changes in beam, drag, plug light, refill and thermal helium bath heat.
3. **Arm 1, scored.** For each fuel species, column 6 (zero-based) holds the post-feed energy in Tᵢ units per species inventory. Use half the sum for equal species. Start with the final recorded energy as the periodic estimate. Subtract the exposed energy to obtain the opening survivor state. Interpolate from that state and spread the negative inventory jump with exactly the same release weights as its outgoing flux. Thus the jump offsets the departing stored energy once. Retain the original escape flux. In each bin pay max(0, Fᵢ Δt + ΔW_fuel), with ΔW_fuel in MJ from K times the half-weighted changes. There is no second Maxwellian feed bill. The sum over signed changes telescopes, whereas the heater has no credit for surpluses.
4. **Arm 2, diagnostic only.** Infer the thermal He starting number from the first end number plus loss and exposed lump less injection. Its actual change over the cycle is retained. With two electrons per thermal He at fixed Tₑ, ΔWₑ=3K(Tₑ/Tᵢ)ΔN_He. Meter this before electron clipping. The separate electron-only column applies this to the original meter. The combined diagnostic applies it on top of arm 1. Neither diagnostic determines the verdict.
5. The saved fuel records omit the previous cycle's terminal energies. For each species vary the starting value over the range of its final two collision clocks in the closed phase. The sum of the maximum absolute displacements times K/(2 period) bounds the bill change over that range since positive-part clipping has slope at most one. This is an empirical sensitivity range. It cannot prove that the preceding state lies inside it. On C3 the bounds are .0000457, .0000466 and .0000469 MW. A2 gave .12346 MW from D and .10522 from T. The first run stopped on the pooled starting-stock gate. The report retains that failed gate, withholds the A2 fuel result and evaluates the C3 sequence on its own three units. No tolerance was changed.
6. All other controls passed. Worst normalised charge mismatch 4.30×10⁻¹² against 10⁻¹⁰. Worst stock telescoping residual 4.54×10⁻¹⁴ MJ against 10⁻⁶ MJ, including the measured helium endpoint change. Largest half-bin movement .00000267 MW against .05 MW. These checks cover pricing of the recorded step histories. They give no estimate of kinetic integration error inside a step.

### C3 results

Cycle-average absorbed MW with no release delay. The reference column uses the union grid without stock changes. The original T-377 bins on mesh 2 gave 1043.245319 MW adverse. The union grid alone shifts it by −.007061 MW.

|Mesh|Bracket|Reference|Arm 1 fuel|Arm 2 electron only|Both, diagnostic|
|---|---|---:|---:|---:|---:|
|0|Clean|988.208|1021.952|973.005|1006.749|
|1|Clean|998.354|1032.885|983.228|1017.759|
|2|Clean|1002.851|1037.801|987.772|1022.723|
|0|Adverse|1028.713|1062.457|1013.510|1047.254|
|1|Adverse|1038.777|1073.308|1023.652|1058.182|
|2|Adverse|1043.238|1078.189|1028.160|1063.111|

Use T-377's three-mesh function. For successive differences d₁ and d₂, observed order p=log₂(d₁/d₂), observed limit w₂+d₂/(2ᵖ−1), first-order limit w₂+d₂. The T-377 power pass requires all three estimates below the mark and the last move smaller than the remaining margin. The thermal helium trajectories are unchanged.

|Arm 1 series|Last move MW|p|Observed limit MW|First-order limit MW|1042.1 MW check|
|---|---:|---:|---:|---:|---|
|Adverse, original timing|+4.881|1.153|1082.179|1083.070|Miss|
|Clean, original timing|+4.917|1.153|1041.820|1042.718|Unresolved|
|Adverse, maximum over timings|+4.784|1.168|1082.691|1083.638|Miss|

On mesh 2 the fuel stock rises **180.819 MJ** over the 129 ms opening and remains 126.064 MJ above its start after refill. The paid increment over opening and refill is 174.755 MJ per cycle or **+34.951 MW**. The closed interval's incremental purchase is zero. The stock falls back when ion heating is already clipped. The inferred helium-associated electron stock falls 75.241 MJ during opening and refill. It ends the cycle .2014 MJ above its start. The adverse diagnostic changes by **−15.078 MW**, giving 1063.111 MW with both terms. An unbuffered, fixed-temperature bath and one that carries heat between phases would give different purchase requirements.

### I5 · Release timing

Direct T-377 prices in MW, **zero** extra stress throughout this table, so the discharge effect is separate. At C3 both signs release together. The opposite-sign delay only affects A2. Add 20 MW to the discharge-on columns for the adverse bracket.

|Ramp|.25 ms off|.50 ms off|.25 ms on|.50 ms on|Change off / on|
|---|---:|---:|---:|---:|---:|
|C3 m0|988.213|989.083|1008.718|1009.580|+.871 / +.863|
|C3 m1|998.361|999.128|1018.784|1019.545|+.767 / +.761|
|C3 m2|1002.858|1003.527|1023.245|1023.910|+.669 / +.665|
|A2 m0, zero delay|1345.730|1348.589|1379.050|1381.876|+2.859 / +2.826|
|A2 m0, .50 ms delay|1348.589|1351.163|1381.876|1384.409|+2.574 / +2.533|

A conserved opening charge changes the integral of the nonlinear electron price when its delivery is spread out. Arm 1's adverse maxima across timings are 1063.319, 1074.069 and 1078.854 MW on C3 meshes 0–2. All occur at .50 ms width.

### I9 · Charge and the opening-only rates

The current integral equals adjusted fuel exits + 2(a−q)T + 2 thermal exits + plug charge, where q=aP_H. Independently, 2aT−2ΔN_He replaces the two helium terms when the stock drift is retained. Mesh 2 C3 with discharge gives 1.04562362 + .01944168 + .06391056 + .03808131 = 1.16705717 in units of initial fuel charge. The observed thermal helium drift is +.000078774 per fuel ion. The thermal stream is counted once. The end rail diagnostic in T-377 includes raw fuel, twice thermal helium and any plug discharge. The adjusted fuel offset and fast stream enter the electron calculation.

For the opening alone, integrate the exposed lump and all losses through the final open step, excluding the entire refill. Fuel current is eN times the half-weighted D/T loss divided by the opening length. Fit a constant hazard k to the actual He endpoints with the council's source term, c_end = c_start exp(−kt) + q[1−exp(−kt)]/k. The steady references are the two **hand assumptions** in [Council 20 §2](../notes/council20_kill_round.md#L103). This definition includes the burst and the rest of the opening.

|Case|Time ms|Gross fuel fraction|Mean fuel kA, both ends combined|He before → after|Gross He removed|Effective k, s⁻¹|Reference, s⁻¹|Ratio|
|---|---:|---:|---:|---|---:|---:|---:|---:|
|A2 m0|55|.316685|117.527|.019932 → .010970|.009314|11.298|4.80|2.354|
|C3 m0|129|.614742|97.269|.042415 → .012524|.030717|9.753|4.52|2.158|
|C3 m1|129|.632223|100.035|.041811 → .012091|.030547|9.923|4.52|2.195|
|C3 m2|129|.641067|101.434|.041502 → .011877|.030451|10.008|4.52|2.214|

A2 supports **118 kA** rounded. Replace the blanket “about 2.5 times” with **2.35 times for A2 and 2.21 times for finest C3** under the endpoint-equivalent definition. A frequency over the first few milliseconds would answer a different question.

## B · T-376 boundary and price

[Corrected driver](../scripts/t376_helium_debt_checks.py) · [moment and verdict tests](../tests/test_t376_helium_debt_checks.py) · [archived result](t376_helium_debt_checks.json) · [fresh rerun](t381_t376_rerun.json).

No later script or findings JSON pinned the original T-376 source hash. The 3-point Gauss rule now uses nodes 0 and ±√.6/2 in cell units. Its weighted moments of degrees 0, 1, 2 and 4 agree with 1, 0, 1/12 and 1/80 within 10⁻¹⁴. A single estimate now yields unresolved. The comparison includes the two finest cut estimates and both valid staircase extrapolations. The rerun used the T-376 sphere, mesh 1–3 and reprice modes with an isolated cache under `logs/t381/t376`.

|Method|Mesh 1 old → new, s|Mesh 2 old → new, s|Mesh 3 old → new, s|Finest ash old → new|
|---|---:|---:|---:|---:|
|Cut average|8.560351 → 8.565223|8.563135 → 8.564353|8.561859 → 8.562164|.05232945 → .05233131|
|Cut midpoint|8.566849 → 8.566849|8.564760 → 8.564760|8.562265 → 8.562265|.05233193 → .05233193|
|Staircase|9.263629 → 9.263629|8.854532 → 8.854532|8.699752 → 8.699752|.05317224 → .05317224|

The finest change is +.00030451 s. The staircase limits remain 8.544972 and 8.605552 s. Both cut sphere controls passed 1%, and all source-flux errors were below 10⁻⁷. At the inherited coincident cap x=1.65740, κ=0 and Tₑ=30 keV the input before stabilisation was **1326.402127 → 1326.402127 MW**. The separated boundary calculation does not update either fitted cap.

## Verdict, forecast and limits

The chair got the sign and clipping mechanism for arm 1. The +.5 to +6 MW forecast missed the +34.951 MW measured effect. Arm 2 missed its −5 to −15 MW range by .078 MW on the finest mesh. The forecast for the finest T-376 shift and both unchanged controls held.

The C3 result is conditional on the saved fuel kinetics, periodic fuel-stock estimate, instantaneous electron closure, positive-part heating, fixed background, free surplus rejection and specified discharge. No new kinetic convergence run, real switching circuit, transient electron distribution or heat-storage system was tested. A2 fuel-stock sensitivity remains for the chair. The helium rate ratios depend on the named steady estimates.

The Rule W CPU runs used `scripts/t381_purge_stock_check.py --rerun-t376` for part B and the same driver without arguments for A. Measured process CPU time was 113.203 s for B, .250 s for the first A report and .234 s for the case-specific report, totalling **113.688 CPU s** excluding interpreter startup and pytest. The requested two test modules gave **13 passed in 2.95 s** of pytest wall time. No GPU was used.
