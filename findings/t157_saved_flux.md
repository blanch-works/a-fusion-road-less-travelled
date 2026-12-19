# Marker count and energy carried across the layer

**PRELIMINARY · T-155, T-157, T-160 · Council 14 B1, B2, B7**

At d = ρᵢ/Lₙ = 0.2, β = 0.3 and τ = 1, doubling 256 to 512 markers per cell per species raises particle diffusivity 17.2%, electron perpendicular energy flux 23.4% and ion perpendicular energy flux 18.0% at common age. All three exceed the [10% stability criterion](../notes/council14_round2_verdict.md). A second seed is the first control. The asymptote and the sign of the bias remain open.

## Forecasts and controls

The [original forecast](../notes/t153_prediction.md) uses each run's own saturated window. P155-1 passed at 0.675 × 10⁻³. P155-2 missed at 1.197 × 10⁻³, above the printed 1.17 × 10⁻³ ceiling and 17.3% above 256. The excess over that ceiling is smaller than one block standard error. P155-3 and P155-4 passed. At 256 the 8 and 3 mTorr electron density ripples are 0.009085 and 0.019903, respectively 1.166 and 1.055 times the originals. These are annular model diagnostics. The instrument comparison needs the receiver response.

D below is in 10⁻³ ρᵢ²Ωᵢ. The common window is 123.457–227.100 Ωᵢ⁻¹, the intersection of the seven saturated windows and T-154's time range. Energy columns give Q⊥/(TΓ) for each species, as ratios of means. The final column is the fraction of nonzonal potential power with 0 < |kᵧ|ρᵢ ≤ 14. Errors describe sampling within one history. Common-window fluxes use eight full blocks, dropping trailing partial samples, with paired linearised errors on the ratios. Spectra use the whole selection.

| Run | D own | D common | Electrons | Ions | Long waves |
|---|---:|---:|---:|---:|---:|
| 64 single | 0.675 ± 0.021 | 0.661 ± 0.020 | 0.920 ± 0.017 | 0.599 ± 0.010 | 59.7% |
| 128 single | 0.738 ± 0.048 | 0.719 ± 0.035 | 1.080 ± 0.017 | 0.554 ± 0.014 | 64.7% |
| 256 single | 1.021 ± 0.043 | 1.045 ± 0.036 | 1.184 ± 0.013 | 0.596 ± 0.011 | 66.9% |
| 512 single | 1.197 ± 0.037 | 1.225 ± 0.029 | 1.246 ± 0.008 | 0.601 ± 0.003 | 65.8% |
| 128 double | 0.780 ± 0.043 | 0.743 ± 0.034 | 1.075 ± 0.018 | 0.567 ± 0.014 | 65.0% |
| 128 larger box | 0.746 ± 0.050 | 0.722 ± 0.039 | 1.074 ± 0.018 | 0.569 ± 0.005 | 64.0% |
| 128 finer grid | 0.881 ± 0.053 | 0.853 ± 0.043 | 1.054 ± 0.016 | 0.576 ± 0.006 | 72.5% |

The 512 run passes the driver's last-third steadiness check and flags early kᵧ = 0 noise growth. Its own thirds fall through 1.278, 1.222 and 1.088. On the common thirds 256 gives 1.135, 1.055, 0.941 and 512 gives 1.303, 1.198, 1.173. At 512 the two species' mean particle fluxes agree to 0.02%. That check leaves the late drift and seed scatter to resolve.

## Energy and spectral checks

Both T-157 predictions pass on the point estimates. At 512 the electron ratio is only 0.004 inside the 1.25 ceiling. At 256 and 512 the paired electron Q⊥ − TΓ is respectively (3.84 ± 0.39) and (6.03 ± 0.30) × 10⁻⁵ nTᵢρᵢΩᵢ. The corresponding ion values are (−8.43 ± 0.32) and (−9.78 ± 0.17) × 10⁻⁵. Both raw energy fluxes are outward. The subtraction measures excess over the mean perpendicular energy per particle in this two-dimensional model. Flat temperatures leave thermal conductivity undetermined. Test separate temperature gradients and close work and field terms before converting this into a heat loss.

From 128 single to 256, D rose 45.4% and long-wave share rose just 3.4% relative, below the 30% branch trigger. From 256 to 512 the weight proxy ½(⟨wᵢ²⟩ + ⟨wₑ²⟩)/ppc falls from 5.03 to 2.65 × 10⁻⁵. The potential power at kρₑ = 0.70–1.00 divided by that proxy rises from 0.203 to 0.355. Treating that whole band as noise proportional to the proxy would require calibration.

T-160 (P55) uses each original saturated window, sums potential power over kₓ and folds both signs of kᵧ. The first and zero bins take 10.41% and 5.05% at 64, 11.91% and 6.14% in the original 3 mTorr run. Neither reaches the 30% first-bin trigger. A spectral peak alone gives little information about the total held there.

[Source rows](t145_lhd_box.json) · [Analysis](../scripts/t157_saved_flux.py) · [Machine-readable results](t157_saved_flux.json) · [Tests](../tests/test_t157_saved_flux.py). Reanalysis uses local time histories in `logs/t145_series`. The JSON preserves the summary statistics.

## Historical scope

**VERIFIED method distinction, H-56.** [Drake, Guzdar, Hassam & Huba (1984)](../papers/Drake_Guzdar_Hassam_Huba_1984_PhysFluids27_Nonlinear_Mode_Coupling_LHDI.pdf), printed pp. 1152–53, evolve two coupled fields, Eqs. 30–31, with a pseudospectral method. They evaluate the nonlinear product in real space, step the Fourier modes, truncate for alias control and describe timestep, three-wave and 64² checks. Their mesh has no sampled δf marker weights. Accumulation of marker-weight variance cannot account for their transport coefficient. The electron damping model and spectral truncation are separate questions. A historical particle calculation would need its own evidence of the relevant algorithm and bias.
