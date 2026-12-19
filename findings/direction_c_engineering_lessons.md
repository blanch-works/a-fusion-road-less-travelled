# Direction C · What the plasma boundary has to do

**Engineering decision · PRELIMINARY · D37**

Start the next design calculation with the **3 T, 1 m radius, 10 m long closed-field D–T cylinder at plasma gain Q = 10**. Keep 2.5 T as a demanding comparison. Model the density, electron temperature and ion temperature profiles separately, and charge the boundary for the hot volume it occupies. Assume **zero guaranteed reduction** in heat loss from profile shaping.

For the 3 T stress case below, the plasma can afford **4.40 MW/m²** across the active side if 70% of alpha energy heats it. The working estimate for the incoming design is **3.48 MW/m²**. The difference, **0.91 MW/m²** using unrounded values, is the margin to test. A credible lower bound above 5.60 MW/m² would rule out that particular geometry and loss allocation even with all alpha energy deposited. None of those three fluxes is an observed reactor heat load.

Direction C has done enough to start making that comparison. We know which profiles to distinguish, how a simulation can fool us and how large a discrepancy would matter. **The absolute anomalous heat loss, the cause of the historical confinement deficit and the required layer thickness are unresolved.** Keep those three quantities open on the drawing.

## 1. How the design problem changed

The original question was whether turbulence driven by the sharp pressure drop at the boundary could explain the poor confinement of field-reversed plasmas. If so, spreading the gradient over a wider layer might buy insulation. If losses are distributed through the plasma or driven by large-scale motion, widening the edge may simply sacrifice fusion volume.

Historical machines measured confinement, magnetic decay and fluctuation levels in different conditions. Inferring heat across a particular surface from those observations requires a model. The [historical review](direction_c_anomalous_heat_loss.md#2-what-the-literature-says) leaves both a boundary loss and a more distributed loss in play. The earlier open-ended bubble also had a separate end-loss problem. The present study assumes a closed field configuration and still charges it for other losses.

**Keep two lengths on the drawing.** The density scale length Lₙ is the inverse local logarithmic density gradient. The simulation input d = ρᵢ/Lₙ compares one ion gyroradius with this length. At fixed local gyroradius a 20% reduction in d needs 25% more Lₙ. The full boundary thickness depends on how far the profiles must fall and on the changing field and temperature. Equating a single Lₙ to the whole wall would give spurious precision.

## 2. What the numerical experiments established

The comparison model is a local periodic, collisionless, two-dimensional slab with no parallel variation. It uses deuterium-mass ions, equal reference ion and electron temperatures, β = 0.30 and a reduced electromagnetic field model. Each profile changes a local gradient. The box has no reactor wall, fusion source, ends or global field reversal. The useful outputs are **changes between controlled cases**.

### Count what crosses the surface

- **Particle flux** counts particles crossing a surface. Fewer particles can carry more energy. At fixed density gradient, driving the electron temperature gradient reduced electron particle flux on both draws and increased electron energy flux by 15.80% and 13.82% at fixed time ([T-198](t198_seed1.json), [draw 2](t198_seed2.json)).
- **Energy transport** in these tests is S, the model electron perpendicular energy flux Qₑ plus the ion kinetic energy flux measured at the particle position. We also compute the ion contribution at the centre of its orbit. R = Qₑ − Γₑ removes the reference energy carried with electron particles in these units. R/Γₑ measures the excess per transported electron.
- **Storage and work** affect short comparisons. In [T-200](t200_score.json) the particle measurement rose about 21% as the orbit-centre measurement fell about 16%. The dense balance accounted for the difference to within 0.030% over a short replay. Integrating every 87th sample gave errors above 24% in both half-step cases. [T-202](t202_ion_windows.json) found both ion responses fell over the full window.
- **Irreversible heating** requires an energy and thermalisation account. The archived flux histories cannot supply that account. A proposed shortcut for a field term missed two instantaneous checks by 24.6% and 27.7% ([T-206](t206_field_cross.md)). We apply no blanket correction to S.

### Which change gave the saving?

At equal reference temperatures, the dimensionless pressure slope is d(2 + ηₑ + ηᵢ), with η the temperature gradient divided by the density gradient in logarithmic units. At slope 0.50 the comparison moves from d = 0.25 and flat temperatures to d = 0.20 and ηₑ = 0.5. The intermediate flat case at d = 0.20 shows which change matters.

| Change in S | Small box, draw 1 | Small box, draw 2 | Wide box, draw 1 |
|---|---:|---:|---:|
| Weaken density drive alone, matched age | −41.26% | −41.03% | — |
| Add electron gradient at the weaker drive, relative to that intermediate case | +4.79% | +2.42% | — |
| Combined change at equal pressure slope, matched age | −38.45% | −39.61% | −38.96% |
| Same combined change at a common fixed time | −27.44% | −31.11% | −27.28% |

[The two steps](t219_density_steps.json) use different denominators, so their ratios multiply. They reuse existing runs. The wide column reports only the matched pressure pair [T-215](t215_seed1.json). At a gentler slope of 0.40 the [extended comparison](t209_seed1.json) gave −44.32%. Weakening density drive alone gave −42.15% in a separate [local comparison](t211_seed1.json). This points to a practical lever worth testing in an actual radial profile. The small additional effect of electron temperature is sensitive to numerical sampling.

**Timing moved the estimate more than doubling the domain.** Matched age starts 30 ion time units after each run's field-energy peak and follows it to 130 units after the peak, trimmed to equal blocks. Fixed time uses the same 280 samples in each run. The wide case peaks moved from 57.15 to 115.74. The two timing choices move its estimate by 11.68 percentage points. Doubling both sides at fixed cell size moved the matched result by 0.51 points on draw 1. The orbit-centre diagnostic gave a 38.21% reduction in the wide box. These are sensitivities on the cases examined, with different hardware between sizes.

### The surprise worth keeping

At d = 0.20 and the same pressure slope, moving the temperature gradient from electrons to ions was expected to **raise** S by more than 10%. The only draw with adequate coverage gave **2.05% of the electron case's flux**. Both electron and ion energy contributions were small and positive.

The [first draw](t214_seed1.json) ended before the comparison could start. The [second draw](t218_seed2.json) used twice the duration specified in advance. Its peak came at 284.33, compared with 106.84 in the electron case. The [last 344 samples](t220_ion_tail.json) still averaged only 1.56% of the electron case's matched-age mean. Field energy was rising again. These are two windows on one covered ion trajectory. There is no estimate of repeatability or a demonstrated steady state.

**Engineering use.** Preserve separate ion and electron gradients in the radial calculation. In each of the species comparisons one temperature was flat. A D–T layer with both falling together may behave quite differently. Assigning a 98% saving to it would overwhelm every other design choice on the strength of one draw.

## 3. Which checks are sufficient?

| Risk | Evidence | Working rule |
|---|---|---|
| Artificial transport or suppression from finite marker sampling | At fixed time Qₑ rose 15.76% and 16.37% going from 256/256 to 512/256. Doubling electrons next raised it 11.67% and 12.49% on the A100. The small total response to electron drive changed materially with count. | Use 512 ion and 512 electron markers per cell for screening at the tested resolution. No tested count establishes ±10% absolute accuracy. Carry the cell size, cutoff and averaging rule with it. |
| Solver resolution | In [T-186](t186_score.json) halving the timestep moved Qₑ by +0.36%. Doubling mesh resolution at fixed physical cutoff and total markers moved it +4.90%. | Those are one-state replay sensitivities. The ion-gradient outlier has no corresponding convergence bound. |
| Missing long waves | [T-216](t216_lattice.json) found faster first-harmonic growth on the proposed long strip for both gentler profiles. At d = 0.20 the ion and electron cases even swap growth-rate order between the small lattice and strip. | [T-242](t242_resonance.md) resolved the two selected harmonics at slope 0.50. Both grew and the mixed profile still carried 37.79% less energy at matched age. The full nonlinear strip remains unrun. Require a matched pair resolving the relevant band if a design depends on the saving. |
| A convincing answer from the wrong observable | Particle and energy trends diverge, magnetic contributions cancel part of electric transport, and transient storage moves short-window sums. | Compare signed, integrated energy through the same physical surface. Record work and source terms densely enough to close the balance. |

The [marker investigation](../notes/marker_qualification.md) closes with an unresolved absolute error. To claim a sustained value, the [standing criteria](direction_c_anomalous_heat_loss.md#practical-priorities-and-stopping-rules-d35) require particle diffusivity and both energy fluxes to stay within 10% under marker and window changes, with the additional controls specified there. The [paper audit](../notes/d36_literature_audit.md) found a documented change in a tokamak turbulence benchmark and a separate mass-ratio issue in lower-hybrid modelling. It found no matched replication demonstrating that marker count alone overturned a lower-hybrid heat-loss conclusion used here. Treat older amplitudes as scale checks. Our marker counts cannot be transferred directly to other algorithms.

## 4. What the experiments can settle

**NASA MMS.** [Graham and colleagues](https://www.nature.com/articles/s41467-022-30561-8) observed cross-field electron transport. [T-212](t212_mms_flow.json) reproduced the signed peak flow of −20.486 km/s from their processed data for 6 December 2015. The reported value was −20.5 km/s. [T-222](../notes/digest_graham_2022.md#t-222--can-this-crossing-calibrate-the-box) paired that peak with the four spacecraft's [burst ion and electron measurements](https://lasp.colorado.edu/mms/sdc/public/datasets/fpi/). The median proton gyroradius was 85.8 km against an inferred density length of 63.4 km. The resulting d ≈ 1.35, temperature ratio ≈ 0.143 and perpendicular β ≈ 3.09 lie far from our d = 0.16–0.25, ratio 1 and β = 0.30. Shifting the comparison by 150 ms either way preserves the mismatch. Keep the particle-flow reconstruction as a check. This event cannot supply the missing energy flux.

**Cold theta pinches.** INTEREX saw a strong collapse of density fluctuations at gentler gradients. Collisions, temperature gradients and pressure changed together. In [T-188 and T-189](t188_interex_receiver.md) an unknown velocity shift could move an entire narrow line below the receiver threshold under both ion conventions. The real 5 mTorr shot had some power in the lowest channel, so that explanation alone is insufficient. Reopen if a signed pattern speed, linewidth and calibrated channel response distinguish wave suppression from lost visibility. Defer a multi-day reconstruction.

**Modern field-reversed plasmas.** [Sporer et al. (2025)](https://www.prc.tsukuba.ac.jp/OS2025/abstract/P1.pdf) report a favourable confinement trend with thermal ion temperature in beam-driven C-2W. The abstract gives no fitted exponent, uncertainty or shot table. Fast ions contribute comparable pressure. Obtain separated thermal and beam energy inventories, losses and conditions before using the trend to extrapolate to D–T.

## 5. The power test for Direction D

Use the [T-217 power budget and T-221 sensitivity analysis](t217_power_allowance.md). Assume pure, equal-parts, unpolarised D–T, equal ion and electron temperatures, mean pressure 0.75 times magnetic pressure, 12 keV on axis and 7.8 keV at the edge. Q = 10 means absorbed auxiliary heating equals one tenth of fusion power. Reserve 20% of the nonradiative budget for other losses.

> Allowable side power = 0.80 × (deposited alpha power + absorbed auxiliary heating − bremsstrahlung). Divide by the active cylindrical side area to get the surface ceiling.

The following stress test excludes the entire proposed layer from the active inventory, fusion and radiation, and rescales the profiles to the remaining radius. The assumed outward flux density stays fixed as the radius shrinks. A real layer can burn fuel and radiate. Its contribution must be integrated explicitly.

| Field, outer radius, length | Excluded width and share of radius | Assumed side flux | Ceiling at 70% alpha deposition | Ceiling at full deposition | Required deposition |
|---|---:|---:|---:|---:|---:|
| 2 T, 1 m, 15 m | 17.6 cm · 17.6% | 1.55 | 0.81 | 1.03 | 169.3% |
| 2.5 T, 0.8 m, 12 m | 14.1 cm · 17.6% | 2.42 | 1.58 | 2.02 | 127.8% |
| 3 T, 1 m, 10 m | 11.8 cm · 11.8% | 3.48 | 4.40 | 5.60 | 47.4% |

Fluxes in MW/m² at the active plasma surface. The assumed column comes from the proposed confinement times, which still need physical validation. The ceilings scale with active radius at fixed profile shape because heating scales with volume and the side area scales with radius. Multiply the [full-radius ceiling](t217_allowance.json) by the active radius fraction, 0.824, 0.82375 or 0.882 respectively. These figures describe the cross-field loss allowance. The first wall sees a separate neutron load that depends on its position and openings.

**What changes the decision?** At 2.5 T the 14.1 cm exclusion removes 32.1% of the active volume. Even full deposition needs a 16.6% cut in assumed surface flux or enough power generated in the layer to cover the deficit. At 3 T and 70% deposition the required total nonradiative time is 323 ms, or 404 ms for the side alone with the reserve. The working estimate after excluding 11.8 cm is 510 ms. Ignition in that geometry needs 97.7% alpha deposition at the assumed losses. Start with the Q = 10 case.

## 6. Cheapest decisions that could change the design

1. **Does a radial profile fit?** Integrate the 3 T cylinder from axis to edge with separate density and species temperatures. Include fusion and radiation inside the layer, preserve radial power balance and calculate the flux required at each radius. Start with a bracket on transport. For the 70% stress case, a combined uncertainty smaller than the 0.91 MW/m² margin around the assumed value would distinguish which side of the ceiling it lies on. If the estimated flux changes, use its actual distance to the ceiling.
2. **Can enough alpha energy stay?** In a viable candidate field, weight orbit losses by fusion birth position and energy deposited before escape. Compare the resulting interval with the 47.4% threshold, recomputed for that profile. A gyroradius alone gives no deposition fraction.
3. **Would the transport mechanism change the verdict?** If the design needs a profile saving, compare two physically matched layers including simultaneous gradients, with resolved long waves, enough independent starts and a count step on the actual energy observable. Require uncertainty narrow enough to separate the competing power budgets. Otherwise retain the uncertainty and move on.
4. **Can the hardware and field survive?** For any survivor, check equilibrium, global tilt, end losses and power needed to sustain flux. Map neutron power onto actual receiving surfaces and check shielding, blanket clearance and openings before detailed breeding or lifetime work. Plasma Q alone says nothing about electricity exported.

The [test index](direction_c_anomalous_heat_loss.md#test-index) and [laboratory record](../records/LAB_RECORD.md) retain the forecasts, misses and open blockers. Reopen Direction C when a specific uncertainty can reverse one of these decisions.
