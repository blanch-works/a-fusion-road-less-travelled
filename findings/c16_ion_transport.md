# What the ion temperature gradient changed

**PRELIMINARY.** In one covered simulation the outward energy flux fell by a factor of 49 when the same temperature slope moved from electrons to ions. The calculation assumes a prescribed profile in a small, periodic, perpendicular deuterium plasma. The engineering question is whether a boundary with both species cooling outwards could retain part of that effect. The 3 T power allowance includes zero guaranteed reduction.

## T-225 · The waves were weak

The [archive calculation](../scripts/t225_activity.py) checks the T-218 digests and rebuilds each of the three 344-sample means after its own peak. S combines the guiding-centre electron energy flux and particle ion kinetic flux. The field diagnostic E is the solver's electrostatic energy measure. Each column uses the same normalisation across rows.

| Profile on draw 2 | S × 10⁶ | E × 10⁶ | S/E | Effective rise of field amplitude, Ωᵢ |
|---|---:|---:|---:|---:|
| H · steeper density | 789.92 | 173.87 | 4.54 | 0.268 |
| W · electron gradient | 477.06 | 110.72 | 4.31 | 0.155 |
| J · ion gradient | 9.79 | 5.72 | 1.71 | 0.0357 |

Both predictions passed. [J/W](t225_activity.json) = 0.05164 × 0.39753 = 0.02053. The first factor is mean field energy, the second the ratio of S/E. This identity separates two effects in the records. It cannot identify a cause. The effective rise uses first crossings of E = 10⁻⁹ and 10⁻⁶ after its pre-peak minimum, interpolated in log E. Minimum-to-peak rates also order J below W. J still carries energy out late in the record and the field grows over the late blocks. Draw 1 lacks coverage. Reusing time blocks cannot supply an independent draw.

## T-227 · The first harmonic missed other growing waves

[T-216](../notes/marker_qualification.md#t-216--which-waves-fit) targeted the first harmonic, with frame frequencies −1 ± 0.30. The saved strip spectrum for J contains a root at mᵧ = 27 with γ = 0.01268 Ωᵢ and frequency −1.426, outside that interval. [T-227](../scripts/t227_branches.py) retains every growing root returned by that contour method at selected additional wavenumbers. It uses the existing magnetic approximation, perpendicular mₓ = 0, 96² mᵧ 2–6 and strip mᵧ 26–32, 40 and 48.

| Largest sampled growth in Ωᵢ | Small | Strip |
|---|---:|---:|
| J | 0.02936 | 0.02966 |
| W | 0.06466 | 0.06680 |
| Equal slopes at ηᵢ = ηₑ = 0.25 | 0.01986 | 0.01951 |

The first two forecasts passed. J reached 0.02689 through strip bin 32 and also exceeded 0.015 in the small box. The split fell below both other profiles in this sample, missing the third prediction. [All six maxima](t227_branches.json) occurred at the highest sampled wavenumber in each set (kᵧρᵢ ≈ 11.8). The search ends there. Each was checked with double the ion quadrature. It remains open which modes dominate at higher k, oblique angles and finite parallel wavenumber. Linear rates cannot establish saturated flux. A nonlinear strip comparison needs common physical cutoff, adequate sampling and a paired control.

## T-228 · A hot electron population heats the cooler ions

The imposed slope and local temperature ratio are separate inputs. For the [T-223 profiles](t223_finite_layer.md), both species start at 7.8 keV at b. By the outer edge of the J-like profile ions fall to 2.97 keV and electrons remain at 7.8 keV. The 11.8 cm annulus has a declining density. This is a prescribed plasma surface, with no material-wall solution.

The [calculation](../scripts/t228_exchange.py) uses the nonrelativistic Maxwellian energy relaxation rate for stationary species in the [NRL Plasma Formulary, Thermal Equilibration](https://library.psfc.mit.edu/catalog/online_pubs/NRL_FORMULARY_07.pdf#page=34). Sum over equal D and T numbers with masses 2 and 3 proton masses. Use the local electron Coulomb logarithm. Multiply the rate by 1.5 nₑ k_B (Tₑ − Tᵢ) and integrate in cylindrical volume. Compare with the high-electron-speed cgs expression and with twice the quadrature order.

* [Electron relaxation time](t228_exchange.json) at b is 41 ms holding ions fixed. The local transfer at b is zero because the temperatures coincide there. A freely relaxing temperature difference with equal heat capacities initially decays twice as fast.
* The J-like layer (uniform 7.8 keV electrons in the annulus) transfers 12.48 MW from electrons to ions. Per unit area at b this is 0.225 MW/m², or 6.46% of the **assumed** side power. W-like gives 23.43 MW in the opposite direction. Both equal-temperature cases give zero. Both forecasts passed.
* The electron equation loses exactly what the ion equation gains. Counting that transfer as a separate wall loss would charge it twice. A steady solution must still transport the power delivered to each species or remove it by a measured sink. The calculation does not determine the external power required.

## Decision for the 3 T concept

[Run T-229](../scripts/t229_split.py) tested ηᵢ = ηₑ = 0.25 at d = 0.2 in the same reduced box. This preserves the total pressure slope and permits equal temperatures throughout. A one-unit binary64 rounding difference in κ_B arises from two half increments. The Windows donor and the A100 histories differ at raw precision. The [T-229 score](t229_seed2.json) passed initial-field and source checks. Field energy peaked at sample 1378, leaving just 35.04 time units of the 130 required. Both forecasts are inconclusive. The fixed-clock ratio 0.169 (anchor 0.160) predates the peak.

**[T-238](t238_seed2.json) · PRELIMINARY.** Sharing the temperature gradient equally between ions and electrons reduced the mean energy flux by **51.34%** relative to putting the temperature gradient entirely on electrons (W). Both carry the same total pressure slope. The extreme ion-only result did not carry over in full. The [one continuation](../scripts/t238_extend.py) added 31,320 steps to the saved trajectory on the 4060 Ti. The original peak held through t = 534.20. Each case was averaged from 30 to 130 time units after its own field-energy peak, trimmed to eight equal blocks. Split used samples 1483–1826.

The [scorer](../scripts/t238_score.py) measured S = Qₑ plus ion particle energy flux of 232.14 millionths against 477.06 for W and 9.79 for ion-only J. Split/W = 0.486615 passed both strict predictions, below 0.50 and above 0.05. The anchor alternative gave 0.477743. The ratio of means in the first and last four blocks was 0.498 and 0.474 respectively. The split flux itself fell from 266 to 173 millionths between the third and last blocks. This window supports a reduction, with little clearance on the half-flux forecast and no settled long-time level.

The [independent check](../scripts/t238_cross.py) recovered the same ratio from the raw records. All 1,501 original samples matched byte for byte, and the D mirror passed readback. Logs are `logs/t238_scored.log` and `logs/t238_independent.log`. This is one cross-device comparison in the 96² model. [T-237](t237_hill_stability.md) blocks further GPU work on the static Hill design.

For engineering, solve the two species' balances and test deposition in an actual closed field. The 47.37% threshold assumes the T-221 demand and local source distribution. Electric and magnetic flux components partially cancel. Ion currents in the perturbed magnetic equation, 3D geometry, collisions and an outer boundary are potential changes to the answer. A small result in a 2D box alone earns no credit in the design.
