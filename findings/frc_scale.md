# D39 · How large does the plasma need to be?

**PRELIMINARY · Analytic screen from existing records.** Park B on the large losses measured in the multimode calculation. Keep C + D conditional on a credible path to larger size or better alpha retention. A static closed shell alone remains parked. Evaluate pulsed operation on the burn it can achieve during the stable interval. The question common to these branches is whether stability and adequate alpha heating occur in the **same** plasma.

## A bound before any orbit runs

Use S* = a/dᵢ with a the separatrix radius and dᵢ the ion skin depth at the magnetic null. For the mixture, dᵢ⁻² = μ₀e²Σ nⱼZⱼ²/mⱼ. Use the 3.5 MeV alpha speed with the equatorial reference field B₀ to define ρᵅ = mᵅv/(2eB₀). This reference orbit radius stays finite even though the field vanishes at the null.

[The saved 3.5 T values](t237_hill.json) give ρᵅ = 0.07697 m at a = 1 m, hence ρᵅ/dᵢ = 8.04 in the example mixture or 7.65 with the pure mean-mass convention. For a Hill equilibrium, peak pressure scales as B₀²(4 + E⁻²), with E the half-length divided by radius. At fixed temperatures and composition, changing E from 5 to 1.1 multiplies ρᵅ/dᵢ by √[(4 + 1/1.1²)/4.04]. The mixture value becomes **8.79**. Changes in beta, temperature, pressure shape and species change this factor.

Use a compact Hill **surrogate** at E = 1.1. Match the [3.5 T reference](t237_hill_stability.md) in peak pressure, normalised pressure profile, 12 keV temperature, mixture, Q10, 0.578 s confinement time and 20% reserve. This takes B₀ ≈ 3.20 T. Thermal energy, radiation and fusion power all scale with volume, so [T-236](../scripts/t236_composition.py) still requires **36.33%** of alpha birth power deposited. This assumes equivalent confinement despite changed geometry. The published beam equilibrium has its own pressure, current and field profiles.

Let K = a/ρᵅ = S*/8.79, x = r/a and s = x² + (z/c)² for half-length c. With isotropic births the toroidal component of the unit velocity is uniform on [−1,1]. The fraction protected from immediate access to the separatrix by canonical angular momentum at that point is

    clip([Kx²(1−s)/2 + x − 1]/(2x), 0, 1).

This is the zero-scattering limit of [the T-235 integrand](../scripts/t235_escape.py). Take zero on the axis. Since s ≥ x² and 0 < x ≤ 1, an upper bound is the positive part of (1−x)(Kx−1)/2. For K ≤ 1 it vanishes. For K > 1 the maximum occurs at x = (K+1)/(2K) and equals (K−1)²/(8K), capped at one. Spatial averaging cannot increase the maximum. T-235 charges all accessible births as lost at birth energy, then charges additional possible leakage. Its guaranteed deposited fraction therefore cannot exceed this bound.

- **At S* = 18**, K ≈ 2.05. Even the best birth location protects at most about **6.7%** by this argument. The conservative method cannot certify 36.33%. Actual orbits can return or never reach the boundary.
- **Below S* ≈ 41**, this certificate cannot reach 36.33% even before spatial averaging and scattering. Inverting the maximum for required fraction f gives K ≥ 1 + 4f + √[(1 + 4f)² − 1]. This is a necessary condition for the method at this operating point. It gives no physical minimum size for a D–T machine.
- **At S* ≈ 114**, choosing the same aB₀ as the 3.5 T reference restores its K. The scaled spatial weights, peak density, Coulomb logarithms and T-235 scattering envelope are unchanged, so the saved **52.71%** floor transfers within this surrogate. No new calculation of a transition point was run.

The two endpoints already resolve whether the cheap screen could certify an S* = 18 copy. A further search for the exact threshold within this surrogate would leave the same engineering decision.

## Evidence on the same radius convention

| Case | Evidence and size | What it supports |
|---|---|---|
| C-2W 119701, 20 ms | Experiment with [equilibrium reconstruction, Fig. 2](https://sun.ps.uci.edu/zlin/bib/dettrick21.pdf#page=3). S* roughly **below 5.2** for this shot from the plot scales. | Beams carry a large share of current. This is an upper estimate for one reconstruction. |
| C-2 | [Experimental trajectories, Fig. 5](https://doi.org/10.1038/ncomms7897) plotted on S* = 0–8, using average density. | Beam-driven evolution with elongation. An exact peak-density conversion requires the profiles. |
| D | [Hybrid simulation](https://www.osti.gov/servlets/purl/2586639), S* = **16.1**, E = 3.75. | The quoted 4.3 is S*/E. Tilt stays small over the beam-on calculation. |
| C + D | [Hybrid simulations, §3](https://www-pub.iaea.org/MTCD/Meetings/FEC2006/th_p3-16.pdf), thermal S* = **18**, E = 1.1. | The shell and beam controlled several modes with equilibrium current maintained. |
| B | [Omelchenko, Table 1](https://fusion.gat.com/pubs-ext/PhysOfPlasma/A23234.pdf#page=24), larger case **about 46** by the paper's size label converted to full radius. | Only harmonics 0 and 1 retained. The larger case is interesting even though the actual surviving state remains uncertain. |
| B, more modes | [Omelchenko, Schaffer and Parks, Table I and Fig. 10](frc_options.md#b--elongated-plasma-with-flow-and-oppositely-directed-toroidal-fields). Post-relaxation s* = 1.6–2.8 across four simulations. | R2 and R4 retain roughly 30% of their plasma energy. The paper's s* covers only the null-to-separatrix interval. Full-radius S*, pressure and fusion rate in a sustained state remain unresolved. |

**C-2W check.** Use the reconstructed separatrix radius 0.31 m, distinct from the excluded-flux proxy 0.35 m. With thermal deuterium and fast hydrogen, the effective proton density for dᵢ is approximately (nₑ + n_fast)/2. Taking the displayed upper scales 2.5 × 10¹⁹ and 3.2 × 10¹⁸ m⁻³ gives dᵢ ≳ 0.0606 m. The density peak lies outside the separatrix. This estimate deliberately avoids assigning that peak to the null or claiming a machine record.

**B check.** The [primary report, pp. 4, 13, 21](https://fusion.gat.com/pubs-ext/PhysOfPlasma/A23234.pdf) defines its lower-case s* using the width from the null to the separatrix. The two cases give 3 and 12 multiplied by 11.5/(11.5−8.5), or about 11.5 and 46. The larger tabulated density 8 × 10²¹ m⁻³ gives about 45 for hydrogen and 32 for deuterium. The quoted Alfvén speed and field favour the hydrogen conversion. The [review's S*/E = 16](../notes/Steinhauer_2011_PoP_Review_FRC.txt#L1305) and E ≈ 2 would imply about 32. Keep the convention discrepancy visible. Neither conversion establishes the scale after the later multimode relaxation. The compact Hill bound of 41 cannot be applied directly to this field.

## Can hotter modules bring C + D back into range?

**Desk estimate.** Keep elongation 1.1, the Hill profile, fuel fractions, thermal pressure balance, equal ion and electron temperatures, Q10 and the 20% reserve. Use S* = 18 as a size comparison only. The published compact equilibrium includes energetic ions. Their pressure, dilution, heating and current would need a new equilibrium and energy account. The following estimate gives them no pressure credit and assigns all available external heating to useful plasma power.

For the same K, the required S* scales as 1/√T. Moving from 12 to 25 keV cuts it by 31%. At fixed radius and field the alpha orbit scale K stays unchanged. The number of thermal ions and the fusion rate change. To see the effect use the tabulated 20 keV point. [Bosch and Hale, Table VIII](https://doi.org/10.1088/0029-5515/33/12/513) give 1.747 and 4.330 in units of 10⁻²² m³/s at 12 and 20 keV.

Set t = 20/12 and h = new density divided by old density. In equal volumes the thermal energy factor is ht, the thermal fusion power factor is 2.479h² and the [bremsstrahlung factor](../scripts/zero_d_advanced_fuels.py#L251) is about 1.34h². Use [T-236](t236_composition.json) and [T-237](t237_hill.json) for the reference ratios. At 0.578 s, W/(0.8τ P_fus) = 0.1476 and P_brem/P_fus = 0.0246. The required alpha fraction becomes

    [(0.1476 ht + 0.0246 × 1.34 h²)/(2.479 h²) − 0.1] / (3.5/17.6).

- **Same pressure**, h = 0.60. Fusion power density falls to 89% and the required fraction rises from 36.3% to about 40%. Keeping S* at 18 would require a larger radius.
- **Same density**, h = 1. The reference field rises from 3.20 to 4.13 T. Fusion power density rises by a factor of 2.48 and the required fraction falls to about 6%. At radius 18/104.5 m and half-length 1.1 times radius, volume is about 0.00112 of the T-237 reference. This gives roughly 2.9 MW fusion, 0.29 MW absorbed auxiliary allowance, 38 kW bremsstrahlung and 132 kJ thermal energy per unit. Even with all alpha energy deposited, the required confinement time is about **0.20 s**, from W/[0.8(P_fus/10 + P_alpha − P_brem)]. With no alpha heating it is about 0.66 s. The assumed 0.578 s in a 17 cm radius plasma is an unverified input.

**Can the conservative method certify even the 6% case?** At 20 keV and S* = 18, K ≈ 2.64. A tighter bound follows by using the actual birth weights. Replacing s by x² and rounding K upwards to 2.65 bounds the protected angular share by the positive part of

    g(x) = 2.65 x(1−x²)/4 − (1−x)/(2x).

For x ≤ 0.6 this is zero since 2.65 x²(1+x)/2 < 1. The function g is concave and its tangent at 5/6 stays below 0.070 on [0.6, 1]. Integrating pressure squared in z gives the cylindrical variable u = x² a density proportional to u²(1−u)⁵ᐟ². Its probability above u = 0.36 is 0.64³ᐟ² × 0.64² × (1 + 3.5 × 0.36 + 7.875 × 0.36²) ≈ 0.69. So the method can certify at most **4.9%** even before scattering. The actual deposited fraction can be much higher.

**Decision.** The hotter 17 cm module fails the [empirical energy confinement screen](../notes/frc_test_campaign.md#small-cells-and-the-necklace). Park its orbit work, including shared alpha heating. A different host needs its own equilibrium and budget. Neither the old 36% requirement nor the 0.578 s reference supplies a universal stop rule. Wall diffusion must be assessed against mode growth and control response. A direct comparison of shell L/R with energy confinement time cannot establish stability.

## What earns more work?

1. **B parked.** The multimode calculation quantifies the erosion. For a driven alternative, [Ahmadi et al.](https://doi.org/10.1088/1741-4326/ae11c7) report recurring shear, flux and ion heating from merging. Require energy per injection, spacing, and time-averaged fusion power before adopting this route. A plasma can survive by cooling and shrinking into a different operating regime.
2. **C + D waits on scale.** Keeping beam orbit radius divided by machine radius fixed at matched species, temperature, beta and pitch costs roughly (173/18)² ≈ 92 times the directed energy per ion under nonrelativistic similarity. The required population, deposition and residence time remain unknown. This factor cannot multiply the power bill directly. The [455 ms reference](t237_hill_stability.md) used a different illustrative beam inventory. No detailed wall or orbit study until a mechanism can bridge the scale gap.
3. **E needs a pulse history.** At the steady Hill reference, 70.70 MJ divided by 103.57 MW gives 0.683 s to pay for a full thermal inventory using the Q10 allowance. At an Alfvén speed around 10⁶ m/s a 10 m transit takes about 10 μs. A bare pulse at those steady conditions has a serious timing problem. Compressed density, temperature, drive, recoverable energy and integrated tilt growth determine the actual pulse verdict.
4. **A remains parked** on profile shaping alone. For all branches keep [boundary heat savings](c16_ion_transport.md) at zero guaranteed credit. The next useful result must join a sustained, multimode state to a power balance at its own scale.
