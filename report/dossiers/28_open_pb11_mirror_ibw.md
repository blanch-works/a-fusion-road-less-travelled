# Where does the energy go in an open proton–boron mirror?

> **Fuel** · Protons and boron-11[^1]\
> **Geometry** · Open magnetic mirror, mirror ratios 2 and 5[^2]\
> **Operating point** · 10 T, 300 keV, boron to proton number ratio 0.176[^3]\
> **Last decision** · We closed the plant route on helium selection and the receiver[^4]\
> **Status** · Closed

## In plain words

We checked whether fast helium nuclei (alphas) from proton–boron fusion can excite plasma waves that heat the fuel ions directly, leaving less energy in electrons that lose heat by radiation. Our calculations found growing waves and a strong boron response.[^5] However, the predicted heating split shifted as we increased the simulated particle count, so we withdrew it.[^6] We closed the plant route with helium removal and useful power delivery still unresolved.[^4]

The waves did grow in our calculations, and boron ions moved strongly in step with the electric field. The harder question was how much of that organised motion would stay behind as heat once the wave faded. A compressed spring stores work and hands it right back; here, sloshing ions can return energy to the electric field.

A particle simulation at first seemed to settle that split, but its answer kept drifting as we added more simulated particles. A separate calculation showed that the waves could stay trapped near the middle of the machine rather than travelling to the regions meant to absorb them. We kept the wave-growth result, withdrew the heating split, and closed the wider plant study without resolving where the useful power would go.

## Design

An open magnetic mirror pinches the magnetic field at both ends; the mirror ratio is the peak throat field divided by the central field. Ions moving mostly across the field can bounce back before the throat, while those moving nearly along it can escape. That creates a gap in the distribution of directions, called the loss cone. Fusion keeps feeding fast alphas into the plasma, and their uneven directional spread can drive an ion Bernstein wave—an electric oscillation tied to ions circling the magnetic field lines.

We set out to test whether the cold-ring example in [Qin2026] still holds in hot fuel containing boron. In that reference case, the coherent proton response was 99.96%.[^7] We verified the onset of wave growth first, then varied the fuel species, velocity distribution, and field shape around the operating point above. Our thermal check verified the corrected thermal benchmark, though it could not resolve the reported shift in optimum temperature.[^8]

A harmonic is an integer multiple of the frequency at which an alpha circles the magnetic field. Our calculations keep three quantities strictly separate: growth (how fast a wave builds), coherent work (how much energy each species trades back and forth with the growing field), and useful heating (a transfer that survives after the wave and particles move on). Only the third one belongs in a steady plant heat balance, however tempting it is to count the second.

## Variant cards

### Ion Bernstein capture · Verified

Here, capture means ions oscillating in step with the electric field. At the third harmonic, protons accounted for only 5.0–5.1% of the response.[^9] Boron dominated even when we changed the alpha birth spectrum. That matters because a burning proton–boron mixture forces the wave to interact with an abundant second fuel species. Any future experiment testing this effect would first need to tell ordered oscillation at the wave frequency apart from a lasting change in the spread in ion energies.

### Electromagnetic modes · Verified locally

Letting the magnetic disturbance move alongside the electric field shifted which wave branch was favoured. At mirror ratio 2, the source-normalised seventh harmonic gave a proton share of 81%.[^10] That makes it an interesting local exception, though it is only useful if the wave fits across the column and survives the changing magnetic field along the axis. Changing the column length can tip the balance between resonant protons damping the wave and alphas driving it, flipping even the sign of growth.

### Particle-in-cell partition · Withdrawn

A particle-in-cell simulation represents many physical particles with a smaller set of computational markers. Random noise in the charge deposited by those markers can feed energy into a numerical load even with no driving alphas present; that no-alpha control drained 7–11 J/m².[^11] Subtracting this background would only work if the driven simulation had settled, and ours kept shifting as we raised the marker count. The early linear growth check remains useful for assessing the field solver, but the later split between heat and recoverable power carries no quantitative weight.

## What was tested

|Tests|Question|Model and main control|Result|Basis|Current status|
|---|---|---|---|---|---|
|T-005–007,043|Does the solver locate onset?|Special functions and finite parallel wavelength against [Qin2026, Fig. 1]|For normalised alpha density nα/nα₀, onset at 2.88 and first printed point above it at 2.90 [Qin2026, p. 3][^12]|Computed|Verified|
|T-008–009|Does scattering give a usable alpha distribution?|Angular eigenfunctions and zero-flux check against [Dame2025]|At zero potential the approximate lowest angular eigenvalues exceeded the spherical values by 15% to 112%.[^13] At dimensionless speed x = 0.233 the low-speed approximation in Eq. 8 changes sign. The full Eq. 7 stays positive.[^14]|Computed|Verified within comparison|
|T-010|Does the thermal benchmark reproduce the corrected equation?|[Ochs2022] with [Ochs2024, Eq. 16][^8]|The lean boundary case changed from ignition to no ignition.[^8]|Computed|Verified benchmark only|
|T-011–015|Which species responds?|Slowing-down distribution, birth spectra and finite electron pressure|Boron 94.2–94.7% at harmonic 3 and 83.0–86.7% at harmonic 5.[^9]|Computed|Verified locally|
|T-016|Can a wave keep extracting energy?|Overlapping waves without a loss-cone sink|Alphas absorbed wave energy, giving extraction ΔW/W = −82%.[^15]|Computed|Verified control|
|T-018–019,030|Does electromagnetic coupling remove the instability?|Full tensor, polarisation and harmonic truncation checks|All 11 modes survived, electron share ≤0.3%.[^16]|Computed|Verified locally|
|T-021,028–029|Does the particle-in-cell calculation settle?|Linear growth benchmark, no-alpha control and particle-count scan|At mirror ratio 2 on the seventh harmonic, proton share 42 → 28 → 18 → 8% as particle count rose.[^6]|Computed|Split withdrawn|
|T-023–027|Can the wave run along the column?|Matched wave speeds, audited solvers and axial eigenfunctions|Root-mean-square half-width 13–17 cm at 5 m and 22–26 cm at 10 m.[^17]|Computed|Trapping verified|
|T-031–032|Can geometry change absorption?|Transverse propagation and even-harmonic axial modes|Growth lengths 2–13 mm.[^18] At 20 m the sixth harmonic sent 48.8% to protons.[^19]|Computed|Restricted to those modes|
|T-033–035,044|Does the fusion source sustain the assumed population?|Source-normalised inventory, drift and repeat root search|Alpha abundance 0.68% at mirror ratio 2 and 1.22% at ratio 5.[^2] Search found 186 and 158 unstable roots.[^10]|Computed|Verified for scan|
|T-045–049|Can a traversing ion retain energy?|Prescribed field, detuning and independent integrator|Logarithmic slopes of ion energy gain against wave amplitude were 4.00, 3.99, 3.92 against 3.5–4.5.[^20] Changing the launch position gave −7.4% against a 5% limit.[^21]|Computed|Verified with exception|

## What stopped it

The local wave-growth result holds up, but the particle simulation leaves no converged heating margin. Extracted energy fell from 107 to 21 J/m² across the particle-count scan.[^6] Any proposed wall pickup would also have to couple through an external field whose decay length is only 0.7–2.2 mm.[^22] In our simulation, an artificial numerical load drew energy from the field so we could measure it; a proposed pickup would face that steep decay.

The later plant decision also hit **killer 5**, ash inventory: helium must leave within 10–14 ms below 0.75 MeV,[^23] and the initial wave calculation offered no way to clear it. In the preliminary open-cone balance for the [wave receiver in dossier 29](29_many_pass_alpha_channel.md), a single beat coupling with no proton contribution gave an ion-to-electron power ratio of 0.2 against 27.[^24] Holding helium behind an end plug weakened the wave drive in the plugged case (T-100).[^25] The merit thresholds remain those of the original balance.[^26] Reversible wave motion has no separate entry on our killer list.

## What would reopen it

Our recorded gates require three things: a mode that survives radial structure and drift, a repeatable irreversible ion energy sink at least 20× the electron rate, and a steady balance that cuts the required confinement time by at least 20%.[^27] The cheapest missing check is the unfinished test of whether the wave fits across the column (T-036).[^28] Passing it would justify the next wave calculation, though reopening the machine itself still requires the receiver and helium evidence named in the closure decision.[^4] Dossier 29 examines the proposed beat-wave fuel receiver.[^26]

## Corrections along the way

- Imposing a 2% alpha fraction overstated wave growth;[^29] the weak proton branch vanished below about 1.3%.[^30]
- Cylindrical weighting inflated the ring mean energy from 2.90 to 3.81 MeV.[^31] We use the slowing-down distribution for the design instead.
- Travelling-wave absorption assumed the wave reached each layer, whereas the axial modes stay localised.[^17] We also withdrew the proton absorption estimate for the low-wavenumber thirteenth harmonic.[^32]
- The claimed universal speed correction did not hold: the claim that the electrostatic approximation overestimated axial wave speed by a factor of 7–19[^33] matched only 1 of 18 paired modes.[^33]
- The former proton window depends on column length: the axial mode was stable at 5 m and unstable at 10 m.[^34]
- The spectral fraction beyond the light line (where wave speed equals light speed) overstated dissipation; the electron heating share was 0.8–1.1% in the cited axial case.[^35]
- Resolution-dependent particle noise invalidated the particle-in-cell proton heating split.[^36]
- The absence of linear ion absorption applies to the odd harmonic targets; even modes changed stability with length.[^37]

## Trace

This chapter covers tests T-005–049, findings F-001a/b/c,[^38] hypotheses H-01 and H-03–06,[^39] and decision D21.[^4] Blockers E-1–10 include the rejected external pickup proposal.[^40] The many-pass work continues the resonance proposal H-05.[^41] Numerical and diagnostic faults were corrected in (T-024/025),[^42] implementation checks (T-039–042) supply no design result,[^43] and the radial checks (T-036–038) remained unfinished.[^44]

Drivers include scripts/run_boron_capture_map.py, scripts/run_stage2a_em_check.py, scripts/run_stage2b_pic.py, scripts/run_stage3a_axial_modes.py, scripts/run_stage3a_pic_convergence.py, scripts/run_stage3a_root_inventory.py and scripts/run_stage3a_testparticle.py.

References include [Qin2026, Figs. 1, 2 and 5].[^12] The scattering study uses a drift-free random walk [Dame2025, Eqs. 12–14].[^45] The eigenvalue comparison used the approximation in Eqs. 22 and 32.[^46] We solved the spherical angular problem[^47] and compared Eqs. 7 and 8 for the low-speed sign.[^14] [Ochs2022] is read with [Ochs2024].[^48]

[^1]: [records/LAB_RECORD.md, line 120](../../records/LAB_RECORD.md?plain=1#L120), [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^2]: [records/LAB_RECORD.md, line 142](../../records/LAB_RECORD.md?plain=1#L142)
[^3]: [findings/F001_boron_capture_ibw_channeling.md, line 40](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L40)
[^4]: [records/LAB_RECORD.md, line 1193](../../records/LAB_RECORD.md?plain=1#L1193)
[^5]: [records/LAB_RECORD.md, line 120](../../records/LAB_RECORD.md?plain=1#L120), [records/LAB_RECORD.md, line 127](../../records/LAB_RECORD.md?plain=1#L127)
[^6]: [records/LAB_RECORD.md, line 138](../../records/LAB_RECORD.md?plain=1#L138)
[^7]: [records/LAB_RECORD.md, line 790](../../records/LAB_RECORD.md?plain=1#L790)
[^8]: [records/LAB_RECORD.md, line 119](../../records/LAB_RECORD.md?plain=1#L119)
[^9]: [records/LAB_RECORD.md, line 120](../../records/LAB_RECORD.md?plain=1#L120)
[^10]: [records/LAB_RECORD.md, line 153](../../records/LAB_RECORD.md?plain=1#L153)
[^11]: [records/LAB_RECORD.md, line 137](../../records/LAB_RECORD.md?plain=1#L137)
[^12]: [findings/MINOR_FINDINGS.md, line 66](../../findings/MINOR_FINDINGS.md?plain=1#L66)
[^13]: [findings/MINOR_FINDINGS.md, line 15](../../findings/MINOR_FINDINGS.md?plain=1#L15), [records/LAB_RECORD.md, line 117](../../records/LAB_RECORD.md?plain=1#L117)
[^14]: [records/LAB_RECORD.md, line 118](../../records/LAB_RECORD.md?plain=1#L118)
[^15]: [records/LAB_RECORD.md, line 125](../../records/LAB_RECORD.md?plain=1#L125)
[^16]: [records/LAB_RECORD.md, line 127](../../records/LAB_RECORD.md?plain=1#L127)
[^17]: [findings/F001_boron_capture_ibw_channeling.md, line 124](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L124)
[^18]: [records/LAB_RECORD.md, line 140](../../records/LAB_RECORD.md?plain=1#L140)
[^19]: [records/LAB_RECORD.md, line 141](../../records/LAB_RECORD.md?plain=1#L141)
[^20]: [records/LAB_RECORD.md, line 154](../../records/LAB_RECORD.md?plain=1#L154)
[^21]: [records/LAB_RECORD.md, line 156](../../records/LAB_RECORD.md?plain=1#L156)
[^22]: [findings/F001_boron_capture_ibw_channeling.md, line 151](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L151)
[^23]: [records/LAB_RECORD.md, line 1183](../../records/LAB_RECORD.md?plain=1#L1183)
[^24]: [findings/stage3a_s6a_alpha_channel.md, line 20](../../findings/stage3a_s6a_alpha_channel.md?plain=1#L20)
[^25]: [records/LAB_RECORD.md, line 209](../../records/LAB_RECORD.md?plain=1#L209)
[^26]: [records/LAB_RECORD.md, line 171](../../records/LAB_RECORD.md?plain=1#L171)
[^27]: [findings/F001_boron_capture_ibw_channeling.md, line 154](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L154)
[^28]: [records/LAB_RECORD.md, line 145](../../records/LAB_RECORD.md?plain=1#L145)
[^29]: [findings/F001_boron_capture_ibw_channeling.md, line 155](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L155)
[^30]: [records/LAB_RECORD.md, line 143](../../records/LAB_RECORD.md?plain=1#L143)
[^31]: [records/LAB_RECORD.md, line 124](../../records/LAB_RECORD.md?plain=1#L124)
[^32]: [findings/F001_boron_capture_ibw_channeling.md, line 104](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L104)
[^33]: [records/LAB_RECORD.md, line 135](../../records/LAB_RECORD.md?plain=1#L135)
[^34]: [findings/F001_boron_capture_ibw_channeling.md, line 126](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L126)
[^35]: [findings/F001_boron_capture_ibw_channeling.md, line 125](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L125)
[^36]: [findings/F001_boron_capture_ibw_channeling.md, line 144](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L144)
[^37]: [findings/F001_boron_capture_ibw_channeling.md, line 152](../../findings/F001_boron_capture_ibw_channeling.md?plain=1#L152)
[^38]: [records/LAB_RECORD.md, line 768](../../records/LAB_RECORD.md?plain=1#L768), [records/LAB_RECORD.md, line 769](../../records/LAB_RECORD.md?plain=1#L769), [records/LAB_RECORD.md, line 770](../../records/LAB_RECORD.md?plain=1#L770)
[^39]: [records/LAB_RECORD.md, line 790](../../records/LAB_RECORD.md?plain=1#L790), [records/LAB_RECORD.md, line 803](../../records/LAB_RECORD.md?plain=1#L803), [records/LAB_RECORD.md, line 806](../../records/LAB_RECORD.md?plain=1#L806)
[^40]: [records/LAB_RECORD.md, line 806](../../records/LAB_RECORD.md?plain=1#L806)
[^41]: [records/LAB_RECORD.md, line 805](../../records/LAB_RECORD.md?plain=1#L805)
[^42]: [records/LAB_RECORD.md, lines 133–134](../../records/LAB_RECORD.md?plain=1#L133-L134)
[^43]: [records/LAB_RECORD.md, lines 148–151](../../records/LAB_RECORD.md?plain=1#L148-L151)
[^44]: [records/LAB_RECORD.md, line 151](../../records/LAB_RECORD.md?plain=1#L151)
[^45]: [findings/MINOR_FINDINGS.md, line 14](../../findings/MINOR_FINDINGS.md?plain=1#L14)
[^46]: [findings/MINOR_FINDINGS.md, line 15](../../findings/MINOR_FINDINGS.md?plain=1#L15)
[^47]: [findings/MINOR_FINDINGS.md, line 9](../../findings/MINOR_FINDINGS.md?plain=1#L9), [findings/MINOR_FINDINGS.md, line 13](../../findings/MINOR_FINDINGS.md?plain=1#L13)
[^48]: [findings/MINOR_FINDINGS.md, line 60](../../findings/MINOR_FINDINGS.md?plain=1#L60)
