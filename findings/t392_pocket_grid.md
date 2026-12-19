# T-392 · Does the split-plug electron pocket clear 120 MW on finer charge grids?

**Budget objection still unresolved.** The conservative paid minimum reached **215.527556 MW at 128 bins and 342.087050 MW at 256**. Both exceed 120 MW. The last rise of **58.720795%** fails the strict 5% gate. Each doubling added more MW than the previous one. The fitted order is negative, so there is no converging observed-order estimate. The [reopening test](../notes/t390_t392_reopening_tests.md) gives no basis for booking pump headroom or quoting a settled overrun.

At the conservative rate the optimiser bought zero pocket electrons on the [T-382](t382_pocket_fill_recheck.md) grids. At 128 bins it selected **4.022 mA** costing **0.015024 MW**. At 256 it selected **27.960693 A** costing **58.305267 MW**. Only 5.120629% of the available ceiling was selected in the last fit. The source remains unproved and the ridge moved part of the charge shortage elsewhere (T-354).

## Frozen scoring plan

1. Replay the corrected T-382 four steady prices at each of 32 and 64 bins at its original 256 turning cells. Require exact equality to the archived MW. At 1,024 cells check both conservative paid prices (113.96073542387684 and 125.10384822478608 MW), the 64-bin conservative free price (95.18389444600832 MW) and the shared overall and bin-20 fills exactly against the archived cells_x4 rows. Stop on a failed replay. Use only the 1,024-cell results in the grid series.
2. Keep the drawn potential, ridge, doubled basis, no upstream electrons, trapped fuel off, f_b = 1, both stations and all charge tolerances. Split each original bin of eight field cells into two, four and eight equal **cell counts**. Check conservation of volume, target charge and each orbit's time across splits. Report steady fill separately from inventory selected in each of the four fits. Positive selected inventory means pocket use. Retain the T-382 numerical checks.
3. Use the nested 32, 64, 128, 256 series. This gives two overlapping triples for estimating the local order. The optional 96 and 192 grids cut field cells and supply no further doubling triple, so omit them. Report signed shifts 100 × (fine / coarse − 1). For consecutive doublings with differences d₁, d₂ of like sign use T-381's p = log₂(d₁/d₂). For p > 0 the observed limit is fine + d₂/(2ᵖ − 1). The first-order limit is fine + d₂. A reversal, zero difference or nonpositive order leaves the observed limit unavailable.
4. Score conservative paid only. Require absolute 128 → 256 shift **under 5%**, both prices and both limits from 64/128/256 on the same side of 120 MW. All ≤120 removes the objection, all >120 makes it a robust overrun. Otherwise report unresolved and specify the next refinement. A missing grid or missing limit also leaves it unresolved. Stop after this gate.
5. Use the Rule W CPU slot, one solver worker, 0 CU, cap 240 CPU minutes including checks. Checkpoint each fit and publish each grid. Time 128 before committing to 256. The existing prices cannot settle the crossing. Skip further diagnostic grids to leave the slot to the other reopening tests.

The chair assigned 80% to 128 above the mark, 55% to robust overrun, 5% to removal, 40% to unresolved and 90% to continued zero conservative purchase.

## Method and replay

The [driver](../scripts/t392_pocket_grid.py) imports the [T-382 balance, turning integral and optimiser](../scripts/t382_pocket_fill_recheck.py). T-354's original row selector returns the 64-bin rows for any request other than 32. T-392 explicitly indexes the new regions in both the field and pocket calculations. Each new boundary lies on a field face. The 256 field cells have unequal lengths. Each contains four pocket turning cells. The two station windows stay fixed. The charge allowance is the local electron density times 5%, limited to 0.0005–0.005 n₀, with each station also limited to 10% of its target charge.

All **11 archived prices** matched at full precision. In order of conservative free, conservative paid, optimistic free and optimistic paid, the 256-turning-cell replay gave 87.471357, 113.960735, 79.765573 and 89.374235 MW at 32 bins and 95.182190, 125.103848, 87.901892 and 97.257459 MW at 64. The three archived 1,024-cell prices matched as specified above. Both fill measures matched on each turning mesh. Changing the turning mesh alone raised the optimistic paid prices by 1.162388 and 1.363060 MW. The conservative paid prices stayed fixed.

The steady reservoir holds **37.518331%** of the available ceiling at every charge resolution. In original bin 20 it holds **52.390848%**, or 0.02637314 n₀. Sustaining the whole reservoir would take 228.980 A. The optimiser may select a subset. The model assumes a fully supplied lower-pitch boundary and independently selectable caps for the orbits.

## Four prices and pocket selection

Both ends combined, 1,024 pocket turning cells. C and O denote the conservative and optimistic cost assumptions. Each price includes the rest of the charge fit. The last column shows the replacement current for the selected pocket inventory in the same order as the four prices. A zero means no pocket electrons selected.

| Charge bins | C free MW | C paid MW | O free MW | O paid MW | Fill % | Pocket current A, C free / C paid / O free / O paid |
|---:|---:|---:|---:|---:|---:|---|
| 32 | 87.475368 | 113.960735 | 79.767646 | 90.536622 | 37.518331 | 44.786296 / 0 / 41.151730 / 11.937973 |
| 64 | 95.183894 | 125.103848 | 87.902701 | 98.620519 | 37.518331 | 40.259997 / 0 / 36.468174 / 10.338016 |
| 128 | 159.004667 | 215.527556 | 138.909008 | 154.063348 | 37.518331 | 49.897513 / 0.004022 / 52.012211 / 33.728295 |
| 256 | 194.623860 | 342.087050 | 168.567846 | 230.257662 | 37.518331 | 95.063119 / 27.960693 / 94.819037 / 66.341666 |

Even free upkeep exceeds 120 MW in both brackets on both finer grids. At 256 bins charging conservative upkeep raises the optimum by 147.463190 MW. Direct upkeep accounts for 58.305267 MW and the change in the rest of the fit accounts for 89.157923 MW. Finer bins restrict how far a charge surplus in one part of a bin can cancel a shortage elsewhere. The reservoir fill is unchanged.

## Shifts and limits

All price sequences increase. The two orders use 32/64/128 and 64/128/256 respectively. The limits use the second triple. A dash marks a growing difference and hence no observed-order limit.

| Fit | 32 → 64 % | 64 → 128 % | 128 → 256 % | Earlier p | Final p | Observed MW | First-order MW |
|---|---:|---:|---:|---:|---:|---:|---:|
| C free | +8.812225 | +67.049970 | +22.401350 | −3.049499 | 0.841371 | 239.611652 | 230.243052 |
| C paid | +9.778028 | +72.278918 | +58.720795 | −3.020549 | −0.485043 | — | 468.646543 |
| O free | +10.198439 | +58.025870 | +21.351270 | −2.648452 | 0.782214 | 209.773978 | 198.226683 |
| O paid | +8.928869 | +56.218351 | +49.456483 | −2.777878 | −0.458682 | — | 306.451975 |

The conservative paid steps were +11.143113, +90.423708 and +126.559494 MW. Blind substitution of p = −0.485043 into the observed-order formula gives **−101.166227 MW** using unrounded inputs. This is the intercept of a divergent fit. The corresponding optimistic paid intercept is −49.508998 MW. Neither is a physical limit. The conservative paid prices pass the same-side check, the last shift fails, and only the first-order extrapolation supplies a value above the mark.

**Next grid if reopened.** Try 512 charge bins by bisecting each field cell for integration only, retaining the same face-linear field and orbit basis, original ring weights and 1,024 pocket turning cells. Check that each pair recovers its parent. With the current 128 and 256 prices the 512 price must rise by strictly between 0 and 5% (342.087050 to 359.191402 MW, endpoints rounded) for a positive fitted order and a pass on this triple. A larger rise or a reversal leaves the gate open and calls for 1,024 bins to form the next triple. No further grid was run.

## Checks, forecast and cost

The [tests](../tests/test_t392_pocket_grid.py) include a uniform density with an exact minimum of 0.995 times the two-end volume at unit price, a corrupted residence column, and the strict shift boundary. All 16 tests across T-382 and T-392 passed. On the four production grids the largest child-sum errors were 0 m³ in volume, 1.11 × 10⁻¹⁶ n₀ m³ in target charge and 5.55 × 10⁻¹⁶ in residence fraction. Net feed and slowing balanced to 1.14 × 10⁻¹⁰ relative, and the normalised absolute residual was 3.91 × 10⁻¹⁰, both below 10⁻⁸. The worst absolute charge excess was 1.95 × 10⁻¹⁵ n₀ m³, the largest station residual 8.661% against 10%, and the maximum cap violation zero.

The chair's 80% call at 128 bins held. The 40% unresolved outcome occurred. The leading 55% robust-overrun call and the 90% zero-purchase call missed. The latter breaks as the finer charge constraints make selected pocket orbits worth paying for. No assumption about a supply mechanism was tested. Field resolution, the finite orbit basis and the physical upkeep model remain fixed.

[Full results and input hashes](t392_pocket_grid.json) · [frozen plan](../notes/t390_t392_reopening_tests.md). Rule W CPU only, one solver worker. Run the driver with `--through 64`, then `--through 128`, then `--through 256` using the self-reporting launcher. Measured process time was 184.344, 152.156 and 378.578 s respectively, **715.078 s (11.918 CPU min)** against 240 min. Pytest took 2.73 s elapsed. Test and launcher CPU were unmetered. No GPU or paid units. Checkpoint and final JSON matched on both drives. The test resolved the purchase question and exposed the sensitivity of all four prices. It left the budget gate open.

## Why the price grows · T-392 follow-up

### Price terms

Each entry is MW for both ends. The first two columns of charges replace the positive ion reservoir on a 0.2 s clock. The b family crosses the dip. Other ions include the remaining finite columns. Frozen trapped fuel is switched off. R is the ring electron population, P the pocket, and light is unrecovered synchrotron power. Entry means the separate source energy charge. Zeros in a free pocket column mean the price is set to zero. Current and selected inventory can still be positive.

| Bins | Fit | b ions | Other ions | R drag | R light | R pitch | P entry | P drag | P light | P pitch | Total |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | C free | 15.910 | 58.181 | 1.152 | 1.298 | 10.935 | 0 | 0 | 0 | 0 | 87.475 |
| 32 | C paid | 14.422 | 58.537 | 3.423 | 3.601 | 33.978 | 0 | 0 | 0 | 0 | 113.961 |
| 32 | O free | 11.967 | 60.209 | 1.340 | 0.675 | 5.576 | 0 | 0 | 0 | 0 | 79.768 |
| 32 | O paid | 11.939 | 60.240 | 2.523 | 1.271 | 10.496 | 0 | 0.889 | 0.067002 | 3.112 | 90.537 |
| 64 | C free | 16.764 | 65.081 | 1.148 | 1.293 | 10.898 | 0 | 0 | 0 | 0 | 95.184 |
| 64 | C paid | 15.595 | 65.514 | 3.665 | 3.577 | 36.753 | 0 | 0 | 0 | 0 | 125.104 |
| 64 | O free | 15.195 | 65.535 | 1.266 | 0.638 | 5.269 | 0 | 0 | 0 | 0 | 87.903 |
| 64 | O paid | 15.015 | 65.514 | 2.412 | 1.132 | 9.472 | 0 | 0.905 | 0.095834 | 4.074 | 98.621 |
| 128 | C free | 25.501 | 79.791 | 12.863 | 9.129 | 31.721 | 0 | 0 | 0 | 0 | 159.005 |
| 128 | C paid | 30.719 | 79.552 | 19.938 | 17.665 | 67.638 | 0.000320 | 0.000320 | 0.000025 | 0.014359 | 215.528 |
| 128 | O free | 22.856 | 80.813 | 13.167 | 5.134 | 16.939 | 0 | 0 | 0 | 0 | 138.909 |
| 128 | O paid | 22.769 | 80.774 | 14.301 | 5.764 | 20.129 | 0 | 2.286 | 0.192 | 7.848 | 154.063 |
| 256 | C free | 23.098 | 104.329 | 15.682 | 10.490 | 41.025 | 0 | 0 | 0 | 0 | 194.624 |
| 256 | C paid | 26.707 | 118.734 | 24.693 | 23.592 | 90.056 | 8.513 | 8.513 | 7.149 | 34.130 | 342.087 |
| 256 | O free | 23.162 | 104.324 | 15.501 | 5.699 | 19.882 | 0 | 0 | 0 | 0 | 168.568 |
| 256 | O paid | 23.028 | 114.226 | 16.414 | 5.945 | 21.624 | 0 | 12.049 | 3.990 | 32.982 | 230.258 |

The **64 → 128** conservative paid rise of **90.424 MW** splits into +29.161 MW ions, +61.247 MW ring and +0.015 MW pocket. The **128 → 256** rise of **126.559 MW** splits into +35.170 MW ions, +33.100 MW ring and +58.290 MW pocket. The ring inventory moves from 0.660 through 2.433 to 3.321 n₀ m³ over those three grids. Its average cost per unit inventory actually falls from 66.70 through 43.25 to 41.66 MW per n₀ m³. Most of the first jump buys extra ring electrons.

### Growth with bin count

Local exponents α = log₂(P₂ₙ/Pₙ) for the three doublings, in order. These describe the **price** itself. The convergence order above describes successive **changes** in price. Exponents with a zero endpoint are undefined. The [JSON](t392_pocket_grid.json) gives the same calculation for every component in `diagnosis.doubling_exponents`.

| Fit | Ion α | Ring α | Pocket α | Total α |
|---|---|---|---|---|
| C free | 0.144 / 0.363 / 0.275 | −0.005 / 2.010 / 0.323 | — / — / — | 0.122 / 0.740 / 0.292 |
| C paid | 0.153 / 0.443 / 0.399 | 0.102 / 1.258 / 0.395 | — / — / 11.922 | 0.135 / 0.785 / 0.666 |
| O free | 0.162 / 0.361 / 0.298 | −0.082 / 2.297 / 0.221 | — / — / — | 0.140 / 0.660 / 0.279 |
| O paid | 0.158 / 0.363 / 0.407 | −0.135 / 1.627 / 0.130 | 0.319 / 1.025 / 2.247 | 0.123 / 0.644 / 0.580 |

There is no common power law. The large final pocket exponent reflects a jump off a 0.015 MW starting value. The free fits also rise sharply.

### Formula audit

- [T-382 price](../scripts/t382_pocket_fill_recheck.py#L237) uses the [T-364 objective](../scripts/t364_exit_pocket_gate.py#L390). Orbit weight x is an integrated inventory in n₀ m³. The ion charge in MW is n₀ Σ x K Jₖ / (10⁶ τ), with Jₖ the joules per keV and K the orbit-mean kinetic energy. The trapped fuel scale enters the [target charge](../scripts/t322_charge.py#L368) at zero.
- [Ring and pocket electron costs](../scripts/t354_split_plug.py#L354) multiply n₀ x / 10⁶ by drag, escaping synchrotron and K Jₖ νᴅ / log₁₀(max(R, 1.05)). Conservative uses the weaker turn and gross light. Optimistic uses the stronger turn and √0.2 of the light. [Pocket upkeep](../scripts/t364_exit_pocket_gate.py#L623) adds K Jₖ νₛ per conservative electron, exactly the drag again because [νₛ = drag / (K Jₖ)](../scripts/t382_pocket_fill_recheck.py#L232). This deliberate double charge is part of the bracket. Optimistic counts the energy once. The reported replacement current e n₀ Σ x νₛ times its current-weighted mean entry voltage gives that entry power. There is no further current, boundary or turning-cell fee.
- [Pocket quadrature](../scripts/t382_pocket_fill_recheck.py#L222) puts Δκ and ΔK into the inventory once. The [balance](../scripts/t382_pocket_fill_recheck.py#L41) converts inventory to density in κ before multiplying by diffusivity and dividing the fill difference by centre spacing. This differs from the old T-364 spacing error. [Residence](../scripts/t354_split_plug.py#L202) is time in a region divided by full orbit time. [Target charge and tolerance](../scripts/t325_charge_fit.py#L444) both use the region volume. Adjacent time fractions, volumes and charges add back to the parent as checked above. The local density tolerance is recomputed for each child.
- Each fit has **208,681** variable columns after dropping infinite-energy and fixed-zero columns. Within each pricing convention the objective and inventory bounds have identical SHA-256 hashes across all four grids. Only the charge rows change. The first conservative pocket purchase is a change of selected orbits under tighter local constraints. No bin-count correction is warranted.

### Where the coarse fit fails

**Both 113.96 and 125.10 MW were under-resolved in the same region.** The coarse charge constraints let a concentration of electrons at their turn offset a shortage in an adjacent cell. The sharpest price response comes from the rising flank of the ridge on the first large jump. The final jump also depends on positive ion coverage beyond the crest. Each orbit has a single weight that must work everywhere it travels.

Reapplying the next grid's charge tests to each unchanged conservative paid solution gives 45/64, 92/128 and 180/256 failing spatial bins. At 128 bins, row 83 (7.628–7.713 m) sees the old 64-bin excess at 26.70 times the allowance. At 256 bins the 128-bin solution misses cell 165 by 41.73 allowances and cell 176 by 5.60. The latter is more expensive to repair. The same rows 83 and 176 lead the two respective splits for all four fits when ranked by the fine constraint multiplier times the change in net charge. These signed contributions can cancel. The [diagnostic rows](t392_pocket_grid.json) under `coarse_on_fine` also give the station and reduced-cost terms in the identity ΔP = yᵀAΔx + (c − Aᵀy)ᵀΔx, where y is the fine optimum's signed charge multiplier.

For example, two adjacent cells 164 and 165 require net added charge densities −0.02190 and −0.01995 n₀. The 128-bin optimum supplies −0.07225 and **+0.03925** n₀. The pair passes its volume-integrated test. The 256-bin fit supplies −0.02061 and −0.01853 n₀. The 32- and 64-bin fits both gave the wrong sign in cell 165 (+0.03597 and +0.02931 n₀). These are projections of the recovered solutions onto the original field cells, indexed from zero.

### Controlled splits

In the [mixed-grid controls](../scripts/t392_pocket_grid.py#L480), replace whole parent regions inside or outside field cells 160–183 (7.370584–8.398521 m). This interval brackets the ridge and aligns with every grid. Keep each objective coefficient, inventory bound, station and field face fixed. Labels give the equivalent uniform bin count in each region. The actual number of charge constraints excludes the two extra station windows. All prices are conservative paid MW.

| Outside | Inside | Actual bins | Ions | Ring | Pocket | Total |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 256 | 53 | 96.079 | 119.514 | 4.724 | 220.317 |
| 64 | 128 | 70 | 100.076 | 104.070 | 0 | 204.146 |
| 128 | 64 | 122 | 86.704 | 43.894 | 0 | 130.597 |
| 64 | 256 | 82 | 103.707 | 126.713 | 7.232 | 237.652 |
| 256 | 64 | 238 | 95.180 | 46.409 | 0.083 | 141.672 |
| 128 | 256 | 140 | 114.170 | 133.652 | 20.241 | 268.063 |
| 256 | 128 | 244 | 121.742 | 111.535 | 0.102 | 233.379 |

For 64 → 128, refining the ridge interval alone adds 79.042 MW (87.41% of the full rise), the outside alone 5.494 MW, and their interaction 5.888 MW. Both isolated changes still buy zero pocket inventory. For 128 → 256 those numbers are 52.535, 17.852 and **56.173 MW**. The interaction is the full increase less the two isolated increases. Starting at 64, refining only cells 160–171 to 256 spacing gives **227.136 MW**, of which 124.634 MW is ring power. Doing only cells 172–183 gives **137.030 MW**, of which 43.558 MW is ring power. Each control has 73 bins. That 90.106 MW disparity at equal bin count isolates the importance of where the extra constraints fall.

### Width and scope

The [prescribed ridge](../scripts/t354_split_plug.py#L98) is a cosine-squared bump with 0.30 m half-width centred at 7.88455 m. The turning points set a finer scale. Near a simple turn the parallel speed goes as √distance, so the time per metre rises as 1/√distance. A finite set of discrete orbits can concentrate residence sharply in a single cell. The charge bins here span 342.65, 171.32, 85.66 and 42.83 mm near the ridge. Even the last step exposes opposite charge errors within one former bin. A 256-bin grid separates the demonstrated pair. The width of a physical layer would depend on the spread of the turning points in the actual energy and pitch distribution. The independent orbit weights impose no minimum spread. A converged physical width or a sufficient final grid cannot be inferred from this test. That would require independent refinement of the field and orbit distribution as well as charge resolution. The chair declined a further charge-only doubling.

### Reproduction and limits of the diagnosis

The original [rows](t392_pocket_grid.json) preserve aggregate prices, current and pocket inventory. To recover the missing split, the [diagnosis](../scripts/t392_pocket_grid.py#L258) rebuilt the common basis once and used HiGHS with two-sided constraints, presolve off and fixed-zero columns removed. Maximum replay discrepancies were 1.84 × 10⁻¹¹ MW total, 5.65 × 10⁻¹² MW pocket, 1.58 × 10⁻¹² A and 4.39 × 10⁻¹⁴ n₀ m³ (rounded up). These checks recover the recorded observables. Uniqueness of individual orbit weights is unproved. All 25 solves had absolute primal–dual gap below 5.1 × 10⁻¹² MW, worst charge excess below 1.5 × 10⁻¹³ n₀ m³, and negative reduced cost on uncapped columns below 4.6 × 10⁻⁸ MW per n₀ m³.

The original driver hash in `sources` is the production version at `fdf2d63`. The two supplementary driver hashes are in `diagnosis.identity` and `localisation.identity`. With the original JSON from `f9d651c` and fresh diagnostic checkpoints, use `--diagnose` at `2450c22` then `--localise` at `6fb7ddc`, through the Rule W self-reporting CPU launcher. The profile files under `logs/t392` contain net charge in region order, including 256 field cells at positions 226–481. Divide by the corresponding volume in the 256-bin profile to recover the example. Profile hashes are in the JSON. Diagnosis and mixed grids used 262.984 and 118.781 process seconds, **381.766 s (6.363 CPU min)** of the 10-minute allowance. Two test launches took 2.80 and 4.69 s of pytest wall time, with 19 tests passing in the final suite. Test and launcher CPU were unmetered. No GPU or paid units.

**Dossier 03.** The 32- and 64-bin prices of 113.96 and 125.10 MW averaged away local charge errors around the ridge, and the conservative paid cost rose to 215.53 and 342.09 MW at 128 and 256 bins, leaving the 120 MW budget unresolved with no demonstrated margin.
