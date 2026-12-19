# Can changing the boundary profile reduce heat loss across the magnetic field?

> **Fuel** · Deuterium-mass ions in the slab. Unpolarised D–T in the application.[^1]\
> **Geometry** · Local periodic slab perpendicular to the magnetic field, with no variation along it[^2]\
> **Operating point** · Equal reference temperatures, β = 0.30.[^2] Main comparison at pressure slope 0.50.[^3]\
> **Last decision** · We credited zero assured saving.[^4] We kept the planned pair of long-strip simulations parked.[^5]\
> **Status** · Closed

## In plain words

Plasma waves can carry energy across a magnetic boundary. We tested whether reshaping how density and temperature share the pressure drop across a simulated boundary patch could cut that outward energy flow. A gentler density gradient did reduce outward energy flow.[^6] However, the calculated flow still shifted with the number of simulated particles, and the patch excluded longer waves, so we closed the engineering study with the absolute energy flux unresolved and zero assured saving.[^7]

Inside the simulated patch, weakening the density gradient cut outward energy flow. Shifting part of the pressure drop into the electron temperature kept much of that reduction. Moving the temperature drop onto the ions cut the summed energy flow much further in the single run long enough to compare, while splitting the temperature drop between ions and electrons landed in between.

## Design

Here β is plasma pressure divided by magnetic pressure. The ion cyclotron frequency Ωᵢ (the rate at which ions orbit the magnetic field) sets the scale for the wave growth rate γ, while kρᵢ multiplies the wave’s wavenumber k by the ion gyroradius ρᵢ (the orbit radius). The input parameter d compares the ion gyroradius with the local density scale length; a full boundary can span many such lengths.[^8] Our main comparison replaces a density-only profile (H) at d = 0.25 with an electron-slope profile (W) at d = 0.20, where the electron temperature slope is half the logarithmic density slope.[^3] The ion-slope profile (J) moves that temperature slope onto the ions, and the split case divides it equally between species.[^9]

In our particle-in-cell simulations (which track numerical sample particles on a grid), markers represent samples of the particle distribution. We varied both the marker count and how often we sampled the flows.[^10]

Our summed flux S combines perpendicular electron energy flow with ion kinetic energy flow evaluated at the particle position; an alternative evaluates the ion term at the ion orbit centre.[^11] Comparing runs at “matched age” averages each run after its own field-energy peak, whereas a common clock tests sensitivity to different onset times. Neither diagnostic by itself establishes irreversible heating.[^12]

## Variant cards

### Local slab · Closed for engineering

The slab tracks waves across the magnetic field inside a repeating flat patch, stripping away machine ends, curvature and the need to sustain a burning core so that local gradients can be varied independently. Halving the timestep shifted electron energy flow by +0.36% in a replay.[^13] Because that check applies to one starting state — and a new profile can alter both onset timing and dominant wavelengths — each profile needs its own resolution check. The ion-gradient case still lacks one.[^13]

### Gradient mixtures · Conditional

At unchanged density gradient, adding an electron temperature slope raised electron energy flux by 15.8% and 13.8% at fixed time even while particle transport fell,[^14] because each escaping electron can carry more energy. To hold the same total pressure drop, however, adding a temperature slope allows a gentler density gradient, and most of the drop in total energy flow came from weakening that density drive. The small residual effect of the electron slope itself depends on sampling, with each step measured against the immediately preceding profile.[^15]

### Finite box · Conditional

Only whole wavelengths fit inside a periodic box, which means the box itself acts as a wavelength filter. Doubling both sides shifted matched-age electron energy flux by −1.54% in the flat-temperature control.[^16] For the wide pressure-matched pair, changing the timing convention shifted the estimated reduction in summed energy flux by 11.7 percentage points, while doubling both sides shifted the matched-age estimate by 0.51 points on the first draw (with hardware also changing).[^17] Because both grids can miss the same growing wavelength band, we mapped the allowed wavelengths to guide a resonance test at a fixed physical cutoff.[^18]

### Long strip · Parked

For the flat profile at d = 0.20, the accessible linear growth rate rose from 0.00410 Ωᵢ in the wide box to 0.0332 Ωᵢ in the proposed long strip.[^19] The shorter resonance test deliberately admitted selected wave peaks while leaving out longer waves that could interact with them. Our parked proposal would first check whether that newly admitted band warrants following the mixed profile, and requires a use for the result before running; its density-only partner would provide the comparison at the same pressure slope.[^20]

### Electron and ion heat partition · Open

In its final window, the ion-gradient run still carried only 1.56% of the electron-gradient case’s matched-age mean.[^21] Its field energy was rising again. Because that late window reuses the same trajectory, it gives no independent measure of repeatability. The split-slope case kept much more transport. Moreover, any proposed boundary with a flat electron temperature still needs a mechanism to remove the power deposited in electrons; heat exchange with ions handles only part of that load, as quantified in our cylinder balance.[^22]

## What was tested

### Which gradients reduced energy flow?

|Tests|Check|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-198,203–205,209–211,219|Which gradient matters?|Inserted a density-only intermediate profile.|Summed flux S changed by −41.3% and −41.0% on the density step, then +4.79% and +2.42% on the electron step.[^6]|Computed|Preliminary, matched age|
|T-196–197,215,227,242|Do missing waves erase the effect?|Enlarged the domain and admitted selected resonances.|With both active, W carried 37.8% less than H at matched age.[^18]|Computed|Preliminary, one matched draw|
|T-214,218,220,225|What if ions take the slope?|Matched age after peak.|The ratio of matched-age summed energy flows for ion-gradient to electron-gradient runs (J/W) was 0.0205; electrostatic energy ratio 0.0516.[^23]|Computed|Preliminary, first run inconclusive,[^24] one later history covered|
|T-229,238|What if both species cool?|Extended the identical saved trajectory beyond its peak.|The ratio of matched-age summed energy flows for split-gradient to electron-gradient runs (split/W) was 0.487 over 344 samples.[^25]|Computed|Preliminary extension, first window inconclusive|
|T-221,223–224,228|Can the prescribed ion profile pay for thermal exchange?|Integrated the finite D–T shell with equal temperatures as control.|In the outer annulus with electrons held at 7.8 keV,[^22] exchange into ions takes 6.46% of assumed side power.[^26]|Computed|Preliminary, cylinder dossier|
|T-207–208,216|Which waves fit?|Tested rectangular meshes and mapped permitted modes.|Flat temperatures at d = 0.20 gave strip growth 0.0332 Ωᵢ.[^19]|Computed|Engineering and linear checks only|
|T-272–273|Would still longer waves change the decision?|Proposed paired strip runs.|Written, unrun.[^20]|Plan|Parked hypothesis|

### Linear waves and layer thickness

|Tests|Check|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-139|Which length matters?|Checked local dispersion relation against analytic limits.|Use local density scale length; shell-width interpretation withdrawn.[^27]|Computed|Model-specific|
|T-140|External benchmark?|Hydrogen compared against [Farengo1988, Fig. 1].|At β = 1.67, the straight-ion peak was 1.02 Ωᵢ against 1.0 Ωᵢ.[^28]|Computed|Verified for straight ions only. No matching finite-β benchmark for magnetised ions|
|T-144|Can ion temperature gradients suppress growth?|Extended the wavelength range.|H-38 failed at the one point tested: with magnetised ions, long waves survived at d = 0.22, β = 0.3.[^29]|Computed|Preliminary[^30]|
|T-149|Width of the growing band|Resolved cyclotron harmonics at β = 0.3.|Flat temperatures, d = 0.22: first band spans 10.6% in wavenumber at half height.[^31]|Computed|Verified local linear bands only|
|T-141–143,146–148|Can a prescribed loss law size the layer?|Matched flux through a uniform-temperature shell and varied outer density.|At outer fraction 0.01, the printed mode-coupling law needs 191 reference ion radii against 96 on the lab rule.[^32]|Computed and literature|Verified arithmetic, preliminary laws. Global stability open[^33]|

### Can observations calibrate the patch?

We checked whether the receiver in the published INTEREX laser experiment [Fahrbach1981] could hide a wave signal.[^34] We also compared the density scale length in published NASA MMS spacecraft observations [Graham2022] against our simulated range.[^35] In the MMS crossing, the proton orbit radius exceeded the density scale length, unlike our simulated profiles.[^35]

|Tests|Check|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-151–152|Search for growing waves|Refined INTEREX contours.|Cached zero at 3 mTorr missed growth.[^36]|Computed|Verified search defect|
|T-153,156,158,189|Receiver cutoff alone?|Varied ion gradients and shifted a narrow line below threshold.|The real 5 mTorr signal kept power in the lowest channel, ruling out cutoff alone.[^34]|Observation and calculation|Preliminary interpretation|
|T-188|Does propagation direction matter?|Passed synthetic signals of equal spatial power through the receiver.|Negative-to-positive accepted power ratio was 0.391–0.422.[^37]|Computed|Verified synthetic response|
|T-159,212,222|Can spacecraft data calibrate the slab?|Reconstructed signed electron flow and aligned local plasma measurements.|Peak −20.5 km/s, median d ≈ 1.35 against slab 0.16–0.25.[^35]|Computed from observations|Preliminary, different regime|

### How much did the numerical choices matter?

**Particle counts.** We repeated random draws, matched initial fields and perturbed ion weights. Seed scatter alone could not isolate sampling bias; in a preliminary check with matched starts, particle diffusivity rose 27.1% and 32.4%, leaving the cause open.[^38] We then removed cell-moment changes from the ion weight perturbations and compared field and flux histories for paired particles.[^39] Projecting those perturbations and comparing twin runs kept the worst error ≤ 1.01 × 10⁻⁷, verified only for frozen and small-box controls.[^40]

We also varied timestep, mesh and marker counts for each species. Doubling electron markers at fixed ion count raised fixed-time electron energy flux by 11.7% and 12.5% in screening runs.[^41] In the local comparison, doubling electron markers raised fixed-time electron energy flux by 13.3% on the first draw, with the second draw parked.[^42] These results remain preliminary.

**Sampling and energy balance.** On one trajectory, dense replay and signed sums shifted diffusivity by at most 3.15% and electron energy flux by 2.78%, a verified pass on the sampling-cadence check for both quantities on that trajectory alone.[^43] We accounted for changing particle weights and allowed for work on ions even at zero particle flow. The orbit-centre ion measure shifted by up to 5.42%.[^44] We tested whether the shift from varying ion sampling alone faded faster than the shift from varying both species;[^45] the tested history ruled out earlier fading of the ion-only increment.[^46]

Replaying the work integral gave errors within 0.030% under dense sampling and up to 26.1% under sparse sampling.[^47] The cross term averages the product of the transverse electric field and the magnetic perturbation, scaled by 2 divided by ion beta;[^48] an approximate field cross term missed by 24.6% and 27.7%.[^48] Both checks remain preliminary. We compared changes in stored ion energy with independently summed particle contributions over the same interval.[^49] Direct sums at two timesteps gave a half-step balance error of 0.0341% with the gradient — a CPU diagnostic only.[^49]

## What stopped it

**Local blockers, absolute scale and missing wavelengths.** Neither blocker has a separate killer number. For sustained transport we required particle diffusivity and both energy fluxes to stay within 10% under marker and window changes.[^50] At the last marker doubling in the original series, they rose by 17.2%, 23.4% and 18.0% respectively at common age,[^51] and we kept 512 markers of each species per cell for screening.[^52] Meanwhile, even the larger box still excludes longer wavelengths, and nonlinear coupling can excite the observed modes.[^53]

## What would reopen it

Reopening this line of work requires a design decision sensitive to the missing heat flux — for the reference cylinder, the working margin is 0.91 MW/m².[^54] If a design relies on profile shaping, we would need to resolve the relevant long-wave band in a matched pair of runs.[^55] Reopening the laser comparison would require signed pattern speed, linewidth and a calibrated channel response.[^34]

## Corrections along the way

**Length scale.** Local β uses plasma and magnetic pressures at the separatrix (the surface dividing closed and open field lines).[^56] Our earlier machine map understated local drift by a factor of about 1.6 (or 1.26 using local separatrix β), and the shell-width estimate fails on a linear ramp;[^56] the coarse map also held the density parameter fixed as β varied.[^57]

**Wave growth.** At d = 0.22, the coarse second harmonic gave γ/Ωᵢ = 0.060 at kρᵢ = 9.28, whereas the resolved peak was 0.0855 at 9.93.[^31] At d = 0.05 with flat temperatures, stabilisation by the parallel field perturbation held only when ion magnetic-gradient drift was omitted; putting it back restored wave growth.[^31]

**Layer thickness.** Our earlier reading of 2.4 γ/k² understated the diffusivity law; we moved to the printed diffusivity law [Drake1984a, Eq. 48].[^58] Our deuterium conversion gives 0.0198 d²ρᵢ²Ωᵢ, or 7.6 times the paper’s peak γ/k².[^59] The layer estimate (T-141) remains conditional.

**Receiver comparison.** Contour undersampling left a cached zero at 3 mTorr where the diagnostic actually gives γ/Ωᵢ = 1.71; the cached comparison also needs regeneration.[^36]

**Sampling.** At d = 0.2, single-precision diffusivity rose from 7.38 × 10⁻⁴ to 1.20 × 10⁻³ in ρᵢ²Ωᵢ units, and box checks left marker convergence open.[^60] At d = 0.1, the second harmonic outran the tracked fundamental.[^61] INTEREX measured density fluctuations, and the electron-collision explanation covers the 8 mTorr fill while missing the 5 mTorr case.[^62] Marker sensitivity and receiver bandwidth invalidate direct ripple comparisons. The proposed saturation limit at gentle gradients remains untested, the assumed ion temperature profile is back in contention, and the electron-collision explanation applies only at high fill.[^63]

**Pressure matching.** Holding the density slope fixed changed the pressure drive. The first pressure-matched record ended early,[^64] though covered runs retained the reduction.[^65] The 39.0% reduction belongs to the wide pressure-matched box and depends on timing,[^66] while selected resonances still leave longer waves out.[^67]
The comparison is the summed energy flow for split slopes divided by that for the electron slope in the second draw;[^25] the fixed-time ratio 0.169 preceded the peak, and only the extension covered the comparison.[^25]

## Trace

D30–37, D42 and D43; T-139–216, T-218–229, T-238, T-242, T-272–273. T-150, T-195 and T-226 cover performance and infrastructure. R121–139,[^68] H-36–38[^69] and H-51–60.[^70]

Selected drivers under scripts/ include t139_stability_map.py, t145_lhd_box.py, t148_printed_laws.py, t151_interex_points.py, t169_start.py, t188_receiver.py, t191_counts.py, t210_density.py, t216_lattice.py, t218_ion.py, t238_extend.py and t242_resonance.py. Sources include [Farengo1988, Fig. 1],[^28] [Drake1984a], [Steinhauer2010],[^32] [Fahrbach1981][^71] and [Graham2022].[^35]

[^1]: [findings/direction_c_engineering_lessons.md, line 21](../../findings/direction_c_engineering_lessons.md?plain=1#L21), [records/LAB_RECORD.md, line 330](../../records/LAB_RECORD.md?plain=1#L330)
[^2]: [findings/direction_c_engineering_lessons.md, line 21](../../findings/direction_c_engineering_lessons.md?plain=1#L21)
[^3]: [findings/direction_c_engineering_lessons.md, line 32](../../findings/direction_c_engineering_lessons.md?plain=1#L32)
[^4]: [findings/direction_c_engineering_lessons.md, lines 3–5](../../findings/direction_c_engineering_lessons.md?plain=1#L3-L5)
[^5]: [records/LAB_RECORD.md, line 1214](../../records/LAB_RECORD.md?plain=1#L1214), [records/LAB_RECORD.md, line 1215](../../records/LAB_RECORD.md?plain=1#L1215)
[^6]: [records/LAB_RECORD.md, line 332](../../records/LAB_RECORD.md?plain=1#L332)
[^7]: [findings/direction_c_engineering_lessons.md, line 62](../../findings/direction_c_engineering_lessons.md?plain=1#L62), [records/LAB_RECORD.md, line 266](../../records/LAB_RECORD.md?plain=1#L266), [findings/direction_c_engineering_lessons.md, line 57](../../findings/direction_c_engineering_lessons.md?plain=1#L57), [findings/t242_resonance.md, line 3](../../findings/t242_resonance.md?plain=1#L3), [findings/t242_resonance.md, line 7](../../findings/t242_resonance.md?plain=1#L7), [findings/direction_c_engineering_lessons.md, lines 3–5](../../findings/direction_c_engineering_lessons.md?plain=1#L3-L5)
[^8]: [findings/direction_c_engineering_lessons.md, line 17](../../findings/direction_c_engineering_lessons.md?plain=1#L17)
[^9]: [records/LAB_RECORD.md, line 340](../../records/LAB_RECORD.md?plain=1#L340)
[^10]: [records/LAB_RECORD.md, line 281](../../records/LAB_RECORD.md?plain=1#L281), [records/LAB_RECORD.md, line 303](../../records/LAB_RECORD.md?plain=1#L303), [findings/direction_c_engineering_lessons.md, line 62](../../findings/direction_c_engineering_lessons.md?plain=1#L62), [records/LAB_RECORD.md, line 266](../../records/LAB_RECORD.md?plain=1#L266), [findings/direction_c_engineering_lessons.md, line 57](../../findings/direction_c_engineering_lessons.md?plain=1#L57)
[^11]: [findings/direction_c_engineering_lessons.md, line 26](../../findings/direction_c_engineering_lessons.md?plain=1#L26)
[^12]: [findings/direction_c_engineering_lessons.md, line 28](../../findings/direction_c_engineering_lessons.md?plain=1#L28)
[^13]: [findings/direction_c_engineering_lessons.md, line 58](../../findings/direction_c_engineering_lessons.md?plain=1#L58)
[^14]: [records/LAB_RECORD.md, line 307](../../records/LAB_RECORD.md?plain=1#L307)
[^15]: [findings/direction_c_engineering_lessons.md, line 41](../../findings/direction_c_engineering_lessons.md?plain=1#L41)
[^16]: [findings/direction_c_anomalous_heat_loss.md, line 163](../../findings/direction_c_anomalous_heat_loss.md?plain=1#L163)
[^17]: [findings/direction_c_engineering_lessons.md, line 43](../../findings/direction_c_engineering_lessons.md?plain=1#L43)
[^18]: [findings/t242_resonance.md, line 3](../../findings/t242_resonance.md?plain=1#L3)
[^19]: [records/LAB_RECORD.md, line 329](../../records/LAB_RECORD.md?plain=1#L329)
[^20]: [records/LAB_RECORD.md, line 385](../../records/LAB_RECORD.md?plain=1#L385), [records/LAB_RECORD.md, line 386](../../records/LAB_RECORD.md?plain=1#L386)
[^21]: [findings/direction_c_engineering_lessons.md, line 49](../../findings/direction_c_engineering_lessons.md?plain=1#L49)
[^22]: [findings/t230_power_and_orbits.md, line 11](../../findings/t230_power_and_orbits.md?plain=1#L11)
[^23]: [records/LAB_RECORD.md, line 338](../../records/LAB_RECORD.md?plain=1#L338)
[^24]: [records/LAB_RECORD.md, line 327](../../records/LAB_RECORD.md?plain=1#L327)
[^25]: [records/LAB_RECORD.md, line 351](../../records/LAB_RECORD.md?plain=1#L351)
[^26]: [records/LAB_RECORD.md, line 341](../../records/LAB_RECORD.md?plain=1#L341)
[^27]: [records/LAB_RECORD.md, line 248](../../records/LAB_RECORD.md?plain=1#L248), [records/LAB_RECORD.md, line 936](../../records/LAB_RECORD.md?plain=1#L936)
[^28]: [records/LAB_RECORD.md, line 249](../../records/LAB_RECORD.md?plain=1#L249)
[^29]: [records/LAB_RECORD.md, line 253](../../records/LAB_RECORD.md?plain=1#L253), [records/LAB_RECORD.md, line 1058](../../records/LAB_RECORD.md?plain=1#L1058)
[^30]: [notes/publication/test_map.csv, line 145](../../notes/publication/test_map.csv?plain=1#L145)
[^31]: [records/LAB_RECORD.md, line 258](../../records/LAB_RECORD.md?plain=1#L258)
[^32]: [records/LAB_RECORD.md, line 257](../../records/LAB_RECORD.md?plain=1#L257)
[^33]: [records/LAB_RECORD.md, line 251](../../records/LAB_RECORD.md?plain=1#L251)
[^34]: [findings/direction_c_engineering_lessons.md, line 68](../../findings/direction_c_engineering_lessons.md?plain=1#L68)
[^35]: [findings/direction_c_engineering_lessons.md, line 66](../../findings/direction_c_engineering_lessons.md?plain=1#L66)
[^36]: [notes/publication/supersession_audit.md, line 68](../../notes/publication/supersession_audit.md?plain=1#L68)
[^37]: [records/LAB_RECORD.md, line 297](../../records/LAB_RECORD.md?plain=1#L297), [findings/t188_interex_receiver.md, line 9](../../findings/t188_interex_receiver.md?plain=1#L9)
[^38]: [records/LAB_RECORD.md, line 278](../../records/LAB_RECORD.md?plain=1#L278)
[^39]: [records/LAB_RECORD.md, lines 292–293](../../records/LAB_RECORD.md?plain=1#L292-L293)
[^40]: [records/LAB_RECORD.md, line 293](../../records/LAB_RECORD.md?plain=1#L293), [records/LAB_RECORD.md, line 292](../../records/LAB_RECORD.md?plain=1#L292)
[^41]: [records/LAB_RECORD.md, line 303](../../records/LAB_RECORD.md?plain=1#L303)
[^42]: [records/LAB_RECORD.md, line 301](../../records/LAB_RECORD.md?plain=1#L301)
[^43]: [records/LAB_RECORD.md, line 281](../../records/LAB_RECORD.md?plain=1#L281)
[^44]: [records/LAB_RECORD.md, line 1079](../../records/LAB_RECORD.md?plain=1#L1079)
[^45]: [records/LAB_RECORD.md, line 1080](../../records/LAB_RECORD.md?plain=1#L1080)
[^46]: [records/LAB_RECORD.md, line 1077](../../records/LAB_RECORD.md?plain=1#L1077), [records/LAB_RECORD.md, line 1078](../../records/LAB_RECORD.md?plain=1#L1078), [records/LAB_RECORD.md, line 1080](../../records/LAB_RECORD.md?plain=1#L1080)
[^47]: [records/LAB_RECORD.md, line 309](../../records/LAB_RECORD.md?plain=1#L309)
[^48]: [records/LAB_RECORD.md, line 315](../../records/LAB_RECORD.md?plain=1#L315)
[^49]: [records/LAB_RECORD.md, line 326](../../records/LAB_RECORD.md?plain=1#L326)
[^50]: [findings/direction_c_engineering_lessons.md, line 62](../../findings/direction_c_engineering_lessons.md?plain=1#L62)
[^51]: [records/LAB_RECORD.md, line 266](../../records/LAB_RECORD.md?plain=1#L266)
[^52]: [findings/direction_c_engineering_lessons.md, line 57](../../findings/direction_c_engineering_lessons.md?plain=1#L57)
[^53]: [findings/t242_resonance.md, line 3](../../findings/t242_resonance.md?plain=1#L3), [findings/t242_resonance.md, line 7](../../findings/t242_resonance.md?plain=1#L7)
[^54]: [findings/direction_c_engineering_lessons.md, line 92](../../findings/direction_c_engineering_lessons.md?plain=1#L92)
[^55]: [findings/direction_c_engineering_lessons.md, line 59](../../findings/direction_c_engineering_lessons.md?plain=1#L59)
[^56]: [records/LAB_RECORD.md, line 936](../../records/LAB_RECORD.md?plain=1#L936)
[^57]: [records/LAB_RECORD.md, line 248](../../records/LAB_RECORD.md?plain=1#L248)
[^58]: [records/LAB_RECORD.md, line 256](../../records/LAB_RECORD.md?plain=1#L256)
[^59]: [notes/saturation_law_measured.md, line 17](../../notes/saturation_law_measured.md?plain=1#L17)
[^60]: [notes/publication/supersession_audit.md, line 69](../../notes/publication/supersession_audit.md?plain=1#L69)
[^61]: [records/LAB_RECORD.md, line 265](../../records/LAB_RECORD.md?plain=1#L265)
[^62]: [findings/direction_c_anomalous_heat_loss.md, line 85](../../findings/direction_c_anomalous_heat_loss.md?plain=1#L85), [findings/direction_c_engineering_lessons.md, line 68](../../findings/direction_c_engineering_lessons.md?plain=1#L68)
[^63]: [findings/direction_c_anomalous_heat_loss.md, line 85](../../findings/direction_c_anomalous_heat_loss.md?plain=1#L85)
[^64]: [records/LAB_RECORD.md, line 314](../../records/LAB_RECORD.md?plain=1#L314)
[^65]: [findings/direction_c_engineering_lessons.md, line 38](../../findings/direction_c_engineering_lessons.md?plain=1#L38)
[^66]: [findings/direction_c_engineering_lessons.md, line 38](../../findings/direction_c_engineering_lessons.md?plain=1#L38), [findings/direction_c_engineering_lessons.md, line 43](../../findings/direction_c_engineering_lessons.md?plain=1#L43)
[^67]: [notes/publication/supersession_audit.md, line 69](../../notes/publication/supersession_audit.md?plain=1#L69), [findings/t242_resonance.md, line 3](../../findings/t242_resonance.md?plain=1#L3)
[^68]: [records/LAB_RECORD.md, line 936](../../records/LAB_RECORD.md?plain=1#L936), [records/LAB_RECORD.md, line 954](../../records/LAB_RECORD.md?plain=1#L954)
[^69]: [records/LAB_RECORD.md, lines 1056–1058](../../records/LAB_RECORD.md?plain=1#L1056-L1058)
[^70]: [records/LAB_RECORD.md, line 1071](../../records/LAB_RECORD.md?plain=1#L1071), [records/LAB_RECORD.md, line 1080](../../records/LAB_RECORD.md?plain=1#L1080), [findings/direction_c_anomalous_heat_loss.md, line 85](../../findings/direction_c_anomalous_heat_loss.md?plain=1#L85)
[^71]: [notes/publication/references.csv, line 64](../../notes/publication/references.csv?plain=1#L64)
