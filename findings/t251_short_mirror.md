# Can the pumped mirror fit in 50 m?

**PRELIMINARY · T-251–253, T-258–259 and T-263–265.** Every paired pass below fails in the [unchecked T-277 split sensitivities](../notes/t277_check.md). The historical coincident 50 m case depends on achieving the assumed 1.5 m of effective scattering. The inherited profile and a simple one-metre-clearance coil family both exceed it. At 3 m effective length, even 90.16% alpha deposition and optimally cold ion removal leave a nominal 59 MW deficit with 40 MW unavailable. Park the end-loss scans. The historical comparison assumes 1.5 m. A selective drift pump sends balancing electrons through the ends. At 70% alpha deposition, even free pumping of the coldest available ions leaves at most 139 MW nominal or 40 MW under the upper drain. A [linked mirror](linked_mirror_evidence.md#t-257--when-does-closing-the-ends-pay) with 0.812 s of total thermal energy confinement would match even the more favourable ceiling. The ability to reach that time remains open. Keep the [lower-density 300 m case](direction_d_screens.md#t-249--density) as a reference.

Hold 3 GW fusion, 30 keV equal D–T, nᵢ = 2 × 10²⁰ m⁻³, cell / throat / barrier fields 5 / 25 / 1.5 T in the ratio-preserving approximation of T-246. The shorter candidate restores the original density. L denotes central length, excluding both end assemblies. Charge 40 MW unreturned to the centre out of the Q10 allowance, 70% alpha deposition and classical ion conduction at L_T = a/10. These choices leave out other radial loss mechanisms. The retained power is a thermal margin.

## T-251 · Recover a short-barrier experiment from the archives

In the RF-off [part E model](../scripts/check_stage3a_door.py), fix species, temperatures, field ratios, potentials and Coulomb logarithms. Replace density n by n/k, effective barrier length b by kb and pump time τ by kτ. Then

- Angular scatter per pass has variance proportional to n b times the relative barrier density. The passing fraction depends on transit time divided by b.
- Pump hazard integrated over a bounce depends on b/τ. The integration horizon scales with τ. Trapped/passing depends on τ times the removal probability divided by the passing time.
- All three relations leave the self-consistent relative density and removal probability per entry invariant. The entry rate per ion into the two ends scales as 1/L. Recompute it using the new L. Recompute the power balance at the actual density.

This lets the 6 m, 10 ms trajectories at half and quarter density represent 3 m, 5 ms and 1.5 m, 2.5 ms respectively. [Tests](../tests/test_t251_short_mirror.py) check the parent variance and transit-time formulae. This symmetry applies to the reduced pitch model. Magnetic gradients, finite gyro-orbits, coils and a physical pump can break it. The stored 3 T barrier in part E corresponds to the original 10 / 50 / 3 T representation. Its legacy RF length offset cancels in the RF-off transit calculation.

[Upper pump results](t251_short_mirror.json), coincident residual MW after costs. Paired assumes 1.5 kT for a locally removed electron. End sends all balancing electrons over the recomputed barrier.

| Effective barrier / pump | 30 m paired | 30 m end | 50 m paired | 50 m end |
|---|---:|---:|---:|---:|
| 6 m / 10 ms | −895 | −2,796 | −375 | −1,608 |
| 3 m / 5 ms | −241 | −1,291 | +17 | −655 |
| 1.5 m / 2.5 ms | +82 | −492 | +211 | −151 |

The 50 m forecast hit. The 30 m paired case cleared only in the coincident control. Its radius is 1.30 m and the area-average neutron loading there is 9.81 MW/m². A 3 MW/m² average requires a wall radius of at least 4.25 m. At 50 m these numbers are 1.01 m, 7.60 MW/m² and 2.55 m. Real wall loads require a neutron calculation. A short central region can still require a bloody big magnet.

## T-252 · Change only the pump clock

In the coincident control at 50 m the end route requires a drain below 0.30582 per ion per second. Keep the 1.5 m effective barrier and let trapped ions scatter back for longer with the original 10 ms pump. [One new point](t252_barrier.json) on one local CPU worker, 20,000 + 1,000 samples per species per iteration. Both ion populations passed closure. The density iteration converged in five steps to trapped/passing 0.677. The rate prediction hit. The prespecified upper-rate viability screen missed.

| Estimate | Pump drain /s | Paired MW, control / split estimate | End MW, control / split estimate |
|---|---:|---:|---:|
| Nominal | 0.27751 | +280 / ≈−398 | +36 / ≈−605 |
| Upper | 0.37391 | +235 / ≈−443 | −85 / ≈−720 |

The upper combines individual species' upper estimates. This is a stress test. Physical uncertainty in the source, current path and scattering remains outside it. No extra draw.

## T-253 · What could change the decision?

[Invert the balances](t253_requirements.json) using the upper pump estimate. Both thresholds below apply only to the coincident control. With split peaks even local charge switching fails at full deposition.

1. **Coincident, at 70% alpha deposition** the pump removes ions equivalent to 1,908 A. Electrons balancing at least 28.5% of that rate must leave at the assumed local cost, about **544 A across both ends**. The electron barrier adjusts to the remaining outgoing ion charge. This is an equivalent charge flow. A neutral beam exchanging one ion for another does not automatically supply it.
2. **Coincident, with all electrons leaving through the ends** at least **84.33%** alpha deposition is needed. The unchecked split estimates require ≈171/191% (nominal/upper). T-246's uniform birth and adiabatic throat approximation gives 82.25% on intact central circles inside the plasma and 90.16% outside the loss cone with the larger wall. Even if all intact alphas deposit fully, another 26.3% of the energy in the edge-crossing, magnetically reflected group must return to the plasma. Neither geometric fraction measures deposited heat.

Both forecasts hit. Check the physical current circuit and attainable barrier shape first. A 1.5 m effective scattering length sits in a flux tube of radius about 1.84 m in the barrier and 0.45 m at the throat. The effective length is a residence-time assumption. A credible axial profile must recover the pitch-weighted scattering and pumping integrals. No new orbit campaign until those inputs exist. The [dipole study](direction_d_screens.md#t-250--other-families) stays a reference for comparison.

## T-258 · Can a neutral pump keep the fuel?

**The distinction is where the new ion finishes.** A neutral beam atom gives a bound electron to a trapped ion. The original ion escapes as a neutral in this model. The beam atom becomes a positive ion. This exchange leaves the free electron count unchanged. A replacement that escapes through a plug still requires a balancing electron to leave. A replacement that joins the central thermal population can replace the lost fuel without that extra electron loss. Crossing into the centre once gives no such guarantee.

[Wisconsin's trapping-current analysis](https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm466.pdf) treats charge exchange as a source of passing ions. The [1992 mirror review](https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fpa92-11.pdf#page=62) describes beam pumping in TMX-U and GAMMA 10. The [MARS reactor study, §2](https://qedfusion.org/LIB/REPORT/OTHER/MARS/MARS.final.2.pdf#page=23) projected a reduction from over 100 MW to a few MW by switching to drift pumping. That estimate belongs to its design. Our [part E](../scripts/check_stage3a_door.py) prescribes a removal time and supplies neither a beam nor a drift-pump circuit.

**Historical coincident limit. The unchecked split estimate takes even full retention from +341/+304 to ≈−337/−374 MW.** Freeze the T-252 rate and 45 keV thermal loss per original fuel ion. Exchange at −30 kV relative to the centre. Grant one useful exchange per incident neutral, independently optimised parallel injection for each destination, and no exhaust recovery. To clear the +113 kV plug directly requires at least 143 keV. For retention, a beam ion can give back at most its incident energy minus 30 keV as central heat. Thus even perfect retention costs at least 30 keV apiece. At higher energy check the gross beam power separately against 300 MW.

For pump current I and retained fraction r the minimum beam debit is I × [30 + 113(1−r)] kV. Recompute the electron barrier for 602.23 A of direct loss plus (1−r)I. Charge the beam debit once against Q = 10, replacing T-252's generic 40 MW deduction. The last column reserves a further 40 MW for other duties. The [linked comparison](linked_mirror_evidence.md#t-257--when-does-closing-the-ends-pay) keeps its 40 MW deduction and uses a hypothetical 1 s, giving +236.45 MW.

| Both ends (margins and parity superseded by T-277 and T-282) | Pump current | Outward beam floor | Outward margin | All retained margin | Retention for Q10 / linked parity | With 40 MW extra |
|---|---:|---:|---:|---:|---:|---:|
| Nominal | 1,416 A | 202.5 MW | −126.6 MW | +341.0 MW | 27.9% / 78.5% | 36.6% / 86.8% |
| Upper | 1,908 A | 272.8 MW | −318.3 MW | +304.1 MW | 52.4% / 89.7% | 58.9% / 95.8% |

[Calculation](../scripts/t258_exchange.py) and [thresholds](t258_exchange.json). Cross-check from T-252 in watts. Outward margin equals end margin + 40 million − 143,000 I. Full retention equals paired margin + 40 million + (45,000 − 30,000) I because the cheap electron no longer leaves. Both endpoints and the eight threshold power balances agree within 0.001 W using the saved electron potentials.

**Decision.** Drop direct outward replacement at the well bottom under these assumptions. Give the short mirror no paired-electron credit from charge exchange alone. Reopen the beam route with evidence for central thermalisation, beam utilisation and actual exchange locations.

## T-259 · Where does the current go?

**Use the end-electron balance for MARS-style selective drift pumping.** In the [MARS reactor study, UCRL-53563, Table 9 and Fig. 19](https://www.osti.gov/servlets/purl/5981974#page=41) coils act near ion bounce frequencies. The pumped ions move radially into the surrounding plasma and reach the halo scraper. Electrons move along field lines to biased collectors. In the design, the net scraper current (2.01 − 0.12 = +1.89 kA) closes through the two collector regions (0.03 − 0.32 = −0.29 kA and 0.15 − 1.75 = −1.60 kA). The 120 A of electrons at the scraper gives no identified path from our core at 45 keV per electron. Recovered collector electricity belongs in the plant balance. The core has already lost the escaping electron energy.

**Experimental check on direction.** [Drake et al., TMX (1982)](https://research.ucc.ie/en/publications/radial-transport-in-the-central-cell-of-the-tandem-mirror-experim/) measured net negative current of 80 ± 40 A at the end wall within 30 cm radius, alongside 100 A of axial ion loss. They inferred the excess electron flow balanced radial ion loss. TMX supports the current path. The rates, energies and pumping performance below come from our model.

**Historical coincident drift limit. The unchecked split estimate takes the free cold selector from +139/+40 to ≈−500/−600 MW.** Freeze T-252's removal probabilities, ion plug, direct drain and classical side loss. Recalculate the electron barrier from the total positive charge lost. Give each species a fictitious perfect selector that takes its coldest incoming fraction p. Its RF-off flux distribution in x = entry energy / kT is x exp(−x). The mean of the bottom p is the integral of x² exp(−x) up to the p quantile, divided by p. This bounds the cost from below for whole-ion removal with no heat recovery. It excludes pumps that return fuel, change the drain or put heat back into the core.

| T-252 rates (margins and parity superseded by T-277 and T-282) | End electron current | Energy per escaping electron | Electron loss | Lowest mean pumped ion energy | Best margin, free pump | Best margin, 40 MW charged | Linked time to match free pump |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nominal | 2,018 A | 230.63 keV | 465.48 MW | 254 eV | +139.31 MW | +99.31 MW | 0.812 s |
| Upper | 2,510 A | 224.99 keV | 564.79 MW | 295 eV | +39.81 MW | −0.19 MW | 0.681 s |

In the coincident control the upper case at 40 MW would need ≤196 eV per removed ion. Even the coarse bound from x exp(−x) ≤ x gives a minimum mean of (2/3)√(2p) kT, at least 287 eV using the smaller upper probability. The 0.19 MW miss is too small to settle engineering feasibility. The useful separation is the **97 MW** lead over the best nominal ceiling if the linked machine reaches 1 s, even with its own 40 MW charged. Both use 3 GW, Q = 10 and 70% alpha deposition. Different deposition fractions can change the ranking.

[Calculation](../scripts/t259_drift.py) · [results](t259_drift.json). Direct quadrature checks the cold tail. The saved T-252 end margins plus 40 MW and the difference between 45 keV and the minimum energy per pumped ion reproduce both free-pump ceilings. Cheap electron removal alone cannot restore the paired margin in the split estimate. Stop refining pump coil losses for this comparison.

## T-263 · Can we reuse the old throat?

**No.** The archived part C axial shape, translated literally, gives at least **1.787 m** of equivalent outward pitch diffusion over just 0.5–7.5 m beyond the throat. T-252 assumes 1.5 m for the whole one-way trip. This removes a shortcut to the orbit calculation. We still need a physical field and potential for the 50 m machine.

**What the length measures.** Work on axis, RF off, in the weak-scattering limit of [parts C–E](../scripts/check_stage3a_door.py). Keep their collisionless passing population, full loss-cone feed, adiabatic motion, constant Coulomb logarithm and fast-ion pitch rate proportional to local scatterer density n divided by speed cubed. Let W be entry energy, y = μBₜ/W the pitch variable conserved along an unscattered trajectory, b = B/Bₜ, b₀ = 0.06, K = W − eφ and K₀ = W + 30 keV. Use 0 < y ≤ 1. The throat return boundary is y = 1. Require −30 ≤ φ ≤ 0 kV and b₀ ≤ b ≤ 1 throughout the counted segment.

From y = K sin²θ/(W b), multiply (dy/dθ)² by the local angular variance rate and divide by parallel speed. Relative to a metre in the flat barrier the y variance per metre is

    (n/n_flat) (b₀/b) t √[(1 − u b)/(1 − u b₀/t)],    t = K₀/K,    u = y W/K.

Here n_flat is the actual last scattering input, 0.0348833 of central density, slightly above the converged output. For u ≤ 1 the squared factor t²/(1 − u b₀/t) increases for t ≥ 1 since 2t > 3u b₀. At t = 1 the remaining ratio decreases with u. Hence the last two factors together are at least √[(1 − b)/(1 − b₀)]. This comparison concerns the variance of the return variable. Integrating the raw local pitch rate alone would miss the magnetic mapping.

**Fuel already in transit.** Each species supplies flux per central particle density √[T/(2πm)]/5 into one end. Multiply by B/B_cell for flux compression and divide by local parallel speed for density. Even the fastest allowed speed is ≤ √[2(W + T)/m] at T = 30 keV. The flux distribution x exp(−x), x = W/T, has mean x = 2. Convexity of inverse square root gives an outgoing density fraction ≥ (b/b₀) × 0.3/(5√(12π)). This cancels b₀/b above. The same factor applies to D and T. Ignore all returning and trapped scatterers.

**Application.** The old RF offset gives a formal plug centre 9 + (1.5 − 8) + 6 = 8.5 m. This is a test of reusing part C's shape, not a length prescribed by part E. Use 25 T at the throat falling to 1.5 T, and the rescaled −30 to +113 kV potential. Set the tiny positive plug tail at the throat to zero for the entry condition. Throughout the counted interval the potential lies between −30 and 0 kV. The square root becomes tanh(z/1.5 m). Its integral is 6.379 m against a maximum of 5.355 m on outgoing fuel alone. Keeping this shape, the nonpositive potential segment starting at 0.5 m must end by 6.48 m to have any chance of fitting the flat assumption.

[Code](../scripts/t263_flare.py) · [results](t263_flare.json). The analytic log-cosh integral agrees with adaptive quadrature. Centred pitch derivatives check the mapping for five energies and four pitches. Refining the z grid from 128 to 512 intervals brings the integral within 10 µm. This local diffusion bound gives no removal probability or power correction.

## T-264 · How close must a simple winding come?

**PRELIMINARY.** For coaxial circular vacuum windings carrying current in the same sense, at least one winding must have radius **≤ 1.342 m** to fit 1.5 m in the specified model. A 0.45 m throat flux radius plus an illustrative metre to the first filament gives 1.45 m. At that radius even the lower bound is **1.621 m**. This is a necessary on-axis test. It leaves open what a redesigned end can achieve.

Take the 1.5 T field minimum stationary, with the entire flare from 25 T to that minimum upstream of the positive plug. For a loop of radius R, axial field is proportional to f(x) = (1 + x²)⁻³ᐟ² with x axial distance from the loop divided by R. Then f″/f = 3(4x² − 1)/(1 + x²)² ≤ 12/5. A positive sum obeys B″ ≤ (12/5) B/R_min². Starting at the minimum with zero slope, integration against the positive sinh kernel bounds the upstream field by 1.5 cosh(√(12/5) z/R_min) tesla, with z now measured from that minimum. Reaching 25 T needs ≥ 2.26289 R_min. The integral of the T-263 square-root weight needs ≥ 1.92542 R_min even before any plateau.

Count the entering stream and only the returning part with W < 113 keV, which must turn at the plug in this collisionless background. Use the maximum speed again, integrating x exp(−x)/√(x + 1) over each stream. At b₀ their minimum density fractions are 0.010512 and 0.009740. The weighted width times their sum divided by 0.0348833 gives the length floor. Outgoing alone would permit up to 2.585 m winding radius. The 1.45 m exclusion depends on retaining more than 84.5% of the calculated minimum return contribution. Scattering, depletion or different profiles require new accounting.

[Code](../scripts/t264_coils.py) · [results](t264_coils.json). Finite differences reproduce the loop curvature maximum and incomplete gamma functions reproduce both flux integrals. The initial coarse quadrature missed tolerance. With the same tolerance and 512, 1,024 and 2,048 intervals, the final weighted width agrees with adaptive integration within 10⁻⁷ per unit radius.

**Decision.** Hold hot orbits. A field reversal in the winding currents, a positive potential overlapping the flare, plasma currents or a tighter winding could change the bound. Each needs its own field and charge balance. The assumed metre is an engineering sensitivity. No minimum shield dimension has been established.

## T-265 · How much does a longer region cost?

**PRELIMINARY. Park the 3 m case.** We doubled the equivalent scattering length from 1.5 to 3 m while keeping the pump time at 10 ms. This is a sensitivity point. T-264 sets a lower bound of 1.621 m in one winding class and leaves the intervening range open.

The [single new case](t265_longer.json) uses the same 50 m central cell and T-252 settings. Passing and trapped densities converged in three iterations, with 0.675 trapped per passing ion. The nominal removal rate rose from 0.278 to **0.553 per ion per second**. The corresponding 2,824 A of ion charge must be balanced. The electron exhaust plus direct ion loss alone takes 830 MW. That is the dominant cost.

Each row assumes the end-electron path and 40 MW unavailable. Margins in MW include 4.41 MW of classical cross-field conduction at temperature scale length a/10. The cold rows grant perfect selection of the lowest-energy incoming ions at the required removal probability. The 90.16% column uses the ideal reflected fraction as a deposition scenario.

| Drain estimate | Energy per removed ion | 70% deposited | 90.16% deposited | 100% deposited | Required deposition |
|---|---:|---:|---:|---:|---:|
| Nominal | 45 keV | −305 | −185 | −126 | 121.2% |
| Nominal | 359 eV | −179 | −59 | −0.38 | 100.06% |
| Upper | 45 keV | −507 | −387 | −328 | 155.0% |
| Upper | 410 eV | −343 | −222 | −164 | 127.4% |

At 90.16% even the nominal cold case has a deficit of 54.7 MW **before any radial loss**. With perfect deposition it allows an ion-equivalent χ of 0.00134 m²/s against classical 0.00146 m²/s. The resulting 0.38 MW shortfall is too small to settle viability. The substantial deficits at lower deposition drive the decision. Negative signed allowances in the file mean the ends alone exceed the budget.

Both adverse predictions hit. The inherited scorer's MISS refers to the upper-drain viability criterion. This was one change of physical length and no seed repeat. [Driver](../scripts/t265_longer.py) used one CPU worker for about 10 s. Probability closure was within 2.3 × 10⁻¹⁵, RF-off energy drift was zero and both species passed the sampling checks. A separate calculation reconstructed currents from the selected probabilities and cylinder volume, integrated the cold tail by bisection and quadrature, and recovered all 16 margins and signed allowances within 0.01 W using the saved electron barrier.

**Where the 50 m proposal stands.** A credible shorter field or a different charge return path could reopen the end balance. Even then, the [radial evidence gap](direction_d_screens.md#t-248--length-and-evidence) remains. No more end scans or alpha trajectories until a specific design can change that decision.
