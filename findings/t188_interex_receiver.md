# T-188 · What could the INTEREX receiver see?

**Scope.** Calibrate a synthetic six-channel measurement on signals of known power. [Instrument evidence](../notes/council14_round2_verification.md) from Fahrbach et al. pp. 264–268 is known, including the 10 MHz lower edge and unresolved rotation. No new plasma data enter the calibration.

**Before running.** Use signed complex Fourier histories at one member of each conjugate pair. Positive frequency means exp(+2πift). Shift the signed frequencies into the lab frame, then fold to absolute frequency. Integrate power in half-open bands with edges 10, 20, 40, 65, 95, 145, 245 MHz. Treat the response as flat within each band. Use a 1 μs rectangular record at 1,024 and 2,048 samples per μs. Require less than 5% error in every resolved channel of a simultaneous six-tone injection at each cadence. Sweep 8–12 MHz in 1 MHz steps. Test a sub-bin offset separately to expose leakage.

**Instrument and source assumptions.** Model the central chord at 10 mrad. Use separate rectangular and triangular power responses at ±1,500 m⁻¹ longitudinal and ±130 m⁻¹ transverse, plus a triangular response with ±260 m⁻¹ transverse. Retain k_z = 0. The source is a synthetic Gaussian in wavevector with standard deviations 350 and 900 m⁻¹, centred at (0, k₀ + 300 m⁻¹), k₀ = 4π sin(0.005) / (10.6 μm).

Compare +18 and −18 MHz histories of identical spatial power at every mode. Apply a synthetic shift of +8 k_y/k₀ MHz to both. The negative tone crosses the lower edge at k₀. Predict distinct integrated accepted powers. The exact negative-to-positive ratio under these assumptions is the fraction of weighted power at k_y ≤ k₀. Compare with independent continuous quadrature. Integrate the aperture on midpoint lattices of 16² and 32² cells. Require relative changes below 10% on doubling cadence and separately doubling lattice resolution for each response. Also report an illustrative 1,530 m⁻¹ square lattice with two transverse offsets. The refined cells are quadrature points. They do not add modes to archived simulations.

**Interpretation.** These are checks of recoverability. The assumed velocity, synthetic spectra, filter shapes and exact passband edges are calibration inputs. They give no correction factor for any fill. A physical comparison requires complex density data, rotation bounds and the same receiver applied to competing plasma models.

## [Calibration](t188_receiver.json) · VERIFIED on synthetic signals

All four forecasts pass. The largest fractional error on the resolved six-tone powers is 1.67 × 10⁻¹⁵. Cadence doubling leaves the integrated ratios unchanged to displayed precision. Under an independent analytical integration of the weighted Gaussian the expected ratios are 0.39128 for the box and 0.42249 for both tents. The transverse integral cancels for this separable source and purely longitudinal shift.

| Assumed response | Negative / positive power, 16² | 32² | Relative change | Illustrative coarse grid |
|---|---:|---:|---:|---:|
| Rectangular | 0.39098 | 0.39121 | 0.057% | 0.16137 |
| Triangular, either width | 0.42185 | 0.42233 | 0.113% | 0.02335 |

The illustrative coarse grid has x and y spacing 1,530 m⁻¹ with a point at kₓ = 0. Shifting it transversely by half a spacing removes all samples from every assumed aperture. The ratio then has no denominator. This illustrates the cost of replacing an integral by the nearest modes.

The 9.5 MHz and 10.5 MHz tones yield 50.5% and 91.0% accepted power at the first cadence. The rectangular record smears both tones across the edge, as confirmed by the discrete geometric sum. An instrument with a different record or filter can give a different response. Saved IX marginal powers lack the information to reconstruct the accepted fractions.

## T-189 · Can the 5 mTorr pole fall below the receiver floor?

**Forecast before conversion.** T-158 normalised frequencies and T-188 calibration are known. In both T-158 density conventions expect the kernel-frame centre below 10 MHz and a growing part of the accepted band above 10 MHz. Expect a common, non-empty interval of signed velocity offsets that puts the entire continued line in both conventions below the floor. Expect the ion-rest reference outside that interval. This tests the line-centre geometry of one collisionless pole. No amplitude, linewidth or measured rotation is assigned.

Sample the on-axis interval k₀ ± 1,500 m⁻¹ with 64 then 128 subintervals. Require the two limits of the common interval to move by less than 0.05 km/s, residuals below 10⁻⁹ and T-158 centre agreement within 10⁻⁷ Ωᵢ. Use signed lab offset V defined by f_lab = (ω_kernel + k_y V)/(2π). Intersect the open intervals for |f_lab| < 10 MHz. Report the E×B and ion-rest frame transformations separately. Use the T-156 deuterium mass convention and B = 0.77 T.

### [Result](t189_interex_frame.json) · PRELIMINARY · four forecasts pass

At 5 mTorr the kernel-frame optical centre lies below the monitor boundary under either convention. The higher-k side of the same line reaches the lowest signal channel and has growing modes there. At zero offset the strongest growth need not be visible. The T-158 fast reference sits at 15,257 m⁻¹, outside this longitudinal acceptance.

| Ion density convention | Centre in kernel frame (MHz) | Signed range in kernel frame (MHz) | Centre in ion rest frame (MHz) | V for all sampled centres below 10 MHz (km/s) |
|---|---:|---:|---:|---:|
| Straight | 7.317 | 2.841 to 14.266 | 24.579 | −17.926 to −3.609 |
| Shifted | 7.998 | 3.164 to 15.378 | 25.260 | −18.485 to −4.549 |

Both models can put the entire sampled line below 10 MHz with the same signed offset in the open interval (−17.926, −4.549) km/s. For example, at −10 km/s the highest absolute frequency is 4.205 MHz. The E×B and ion-rest transformations correspond to −57.18 and +18.30 km/s from the kernel frame. Neither sets the lab offset. Positive k follows the T-156 electron diamagnetic convention.

The interval limits changed by at most 0.00031 km/s on refinement. The largest determinant residual was below 4 × 10⁻¹⁵. An independent solve of the maximum absolute frequency against the threshold reproduces both endpoints. Using the physical deuteron mass in place of 3,670.48 electron masses changes either by less than 0.00002 km/s. Replacing the cyclotron factor by T-156's rounded 7.62 MHz/T moves either endpoint by less than 0.011 km/s.

**Physical decision.** A common-frame explanation survives this geometric test. The actual 5 mTorr record has signal in the lowest channel. Hiding all power in a zero-width line cannot by itself reproduce it. The next experimental constraint is the signed pattern speed or an independently constrained shift together with a linewidth and channel shape. The calculation gives no fraction of turbulent energy hidden, and the measured density fluctuation alone cannot determine the associated heat leak.
