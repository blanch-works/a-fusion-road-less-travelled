# T-285 · Can a density plug buy its way out of the pump bill?

**Desk screen for the chair · hand arithmetic, 3 GW fusion, 300 MW total external plasma input at Q = 10.** All new numbers are rounded estimates. UNCHECKED means no independent result for that assumption or extrapolation. No runs, fits to new data or code changes. Read §1 for the calibration, §§2–5 for the price and §6 for the decision comparison. The two ends together get one line in the budget.

**Result in brief.** No sampled plain tandem sustains both prescribed temperatures at Q10 with the available heating channels. The favourable 300 m screen needs about **0.49–0.57 GW** (Q ≈ 5.3–6.1). Charging one additional axial pair per ionised beam atom gives about **0.81 GW** (Q ≈ 3.7) near the new minimum. The decisive unknowns are net beam current and whether several hundred MW of excess ion heat can be removed usefully. A pooled heat sum alone admits apparent Q10 solutions. The pumped 180 kV candidate has a smaller gap and still needs a self-consistent end cell. These are conditional power requirements. The lab has no demonstrated operating point on either branch.

## 1. Recover the published reference first

The lab has `papers/Frank_2024_HTS_Axisymmetric_Tandem_Mirror_2411.06644.pdf`. I checked the [Frank et al. (Frank2024), arXiv:2411.06644v2, Table 2, p. 27](https://arxiv.org/pdf/2411.06644v2#page=27) and the [journal text, §§3–4, equations and Table 2](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/confinement-performance-predictions-for-a-high-field-axisymmetric-tandem-mirror/E449D8C02AB9115173939B5C4649BD5E). The historical calibration uses the preprint’s **Optimum Consistent Tₑ** column. The other column has 11 keV plug and 100 keV central electrons.

- Each D plug has 403 keV injection at 50°, 20 MW NBI, 4.5 m throat to throat, 25 T chokes of plasma radius 0.25 m, 6 T vacuum midplane, radius 0.59 m, average density 1.60×10²⁰ m⁻³, β = 0.59 and a₀/ρᵢ = 29. Central 50:50 D–T at 7×10¹⁹ m⁻³, 57/120 keV ions/electrons, 50 m long, radius 0.86 m, 3.125 T vacuum, β = 0.55. The quoted gain is reproduced at tabulated precision by 350 MW fusion divided by 40 MW of total end-plug NBI, **350 MW / (2 × 20 MW) = 8.75**. Table 2 lists no separate RF power. Our linear replication to 3 GW costs 343 MW.
- Write b for field in the plasma, B for vacuum field, R = Bₘ/b_c for the *central* mirror ratio, r = Bₘ/b_p for the local plug mirror ratio. Frank (3.3–3.6) gives x = eΦᵢ/Tᵢ = (Tₑ/Tᵢ) ln(n_p/n_c), G(z) = w ln[(w+1)/(w−1)], w = √(1+1/z), τ_P/τᵢᵢ = (√π/2) G(R) x exp(x)/(1+1/(2x)−1/(4x²)), τ_f = √π R L exp(x)/√(Tᵢ/(2mᵢ)). The speed as printed is half the lab's √(2Tᵢ/mᵢ). Equation 3.2 puts τ_P + τ_f in parallel with τ_ρ = (a_c/ρᵢ)² τᵢᵢ/4.
- Thus eΦᵢ = 120 ln(16/7) = **99.2 keV**, x = 1.740, b_c = 3.125√0.45 = 2.096 T, R = 11.93, G = 4.07, τ_P ≈ 29.7 τᵢᵢ and τ_f ≈ 5.8 ms. Flux gives 0.25√11.93 = 0.864 m. Equation 3.8 gives y exp(y) ≈ √4590 (57/120)¹⋅⁵ × 1.740 exp(1.740) ≈ 220, y ≈ 4.01, eΦₑ ≈ 481 keV. The plug midplane has b_p ≈ 3.84 T, r ≈ 6.51, R_p = b_p/b_c ≈ **1.83**. The vacuum central ratio is 8.
- Equations 3.1 and 3.9–3.12 balance the two temperatures separately. On summing, exchange cancels. End power is the radial integral of (n_c/τ_c)[(1+x)Tᵢ+(1+y)Tₑ], plus radiation for the total loss. Full alpha power is divided between the baths. The lab has extra helium, retention and burn terms. A uniform cylinder of volume π 0.86² × 50 = 116 m³ needs ⟨σv⟩ ≈ 350×10⁶/[116 (3.5×10¹⁹)² × 2.82×10⁻¹²] = 8.7×10⁻²² m³/s to give the quoted fusion power. Thermal p ≈ 1.99 MPa, β ≈ 0.51. These are sensible scales.
- **Limit of the recovery.** The published radial POPCON is UNCHECKED. With flat profiles and the lab radiation units below I get ≈31 MW synchrotron and 3.3 MW nonrelativistic bremsstrahlung. Even 70 MW alpha heating then allows only ≈36 MW end loss, requiring τ_c ≳ 1.30 MJ/keV × (156+601) keV / 36 MW ≈ 27 s or τᵢᵢ ≳ 0.92 s in this reduction. The lab D clock scaled to this point is 0.0815 × (57/30)¹⋅⁵ × 5/7 ≈ 0.152 s. Frank calls τᵢᵢ a pitch scattering time. Identifying the clocks by name would be a substantial error. Equations 3.12b,c also require a density/unit conversion before use in SI. A reproduction needs the code's clock, radial functions, field and radiation units. The quoted Q, geometry, potential, dimensionless time and beam normalization are the available anchors.

### The geometry matters twice

Frank §4.1 uses a low-field coil between **two** high-field coils and neglects recycled edge neutrals in an opaque plasma. A trapped beam population needs a well. A field maximum restricts access to the very ions that must hold up the density. Across a flux tube a Boltzmann potential follows the **density** maximum, which could be near the middle or at beam turning points. A peak at a choke is an optimistic special case. Its real position and height are UNCHECKED. If both peaks coincide, use T-274/T-278 as requested. If a flat central potential reaches the first choke and the rise occurs at b_p, the two conditions are μ² ≥ 1−1/R and u²[1−R_p(1−μ²)] ≥ x, with R_p ≈ R/r. More generally maximise e[Φ(z)−Φ_c]/Tᵢ + u²(1−μ²)b(z)/b_c over the whole path including the outer choke and compare to u². A potential rise already on the first throat can substantially help. A full 403 keV D beam at 50° turns near b_p/sin²50° ≈ 6.55 T in the flat-potential limit, well inside 25 T. A second bias comes from setting R equal to the vacuum ratio when β is appreciable.

## 2. Common central-cell ledger

I hold Tᵢ = 30 keV and fuel density n = 5×10¹⁹ m⁻³ fixed throughout the scan. This keeps the reaction, measured clocks and inventory on the same footing as the pumped case. Let t = Tₑ/30 keV. The T-249 eligible row gives V = 3000/1.17742 ≈ 2548 m³, L = 300 m, a_c = 1.644 m, K = nVTᵢ = 612.3 MJ, 1 MW per 1/0.17045 keV per birth and α birth rate per fuel ion a = 0.008351 s⁻¹ (`findings/t249_density.json:424–464`, `scripts/t275_closure.py:79–112`). Q counts the two beams and all central or end auxiliary heating once. I replace the 40 MW reserve with explicitly priced auxiliaries. If it is a separate unavoidable service, add 40 MW to both designs. No credit for direct electrical recovery. Engineering efficiency, neutron multiplication, start-up and recirculating electricity are outside both Qs.

### 2.1 Direct fuel and ambipolar current

Use τ₀D = 0.0815 s, τ₀T = 0.0997 s, total-density clocks, lnΛ = 20. Multiply the D and T entries in `findings/t278_map.md:34–64` by their clocks and take d = ½/τ_D + ½/τ_T. Use the converged T-274 pair at 113 kV, .7886 and .7703 times 31.94 and 36.10 s (`findings/t274_ladder.json:288,567`, `notes/t271_analysis.md:56–64`, `scripts/t271_mirror.py:30–34`). Log-interpolate d between the knots. The Cohen correction at x = 6 reaches **0.623 D and 0.573 T**.

| x | Φᵢ kV | d at R = 5, s⁻¹ | d at R = 10 | d at R = 20 |
|---:|---:|---:|---:|---:|
| 3 | 90 | .0956 | .0824 | .0713 |
| 3.767 | 113 | .0378 | .0326 | .0282 |
| 4.5 | 135 | .0159 | .0137 | .0119 |
| 5.25 | 157.5 | .00694 | .00598 | .00518 |
| 6 | 180 | .00319 | .00275 | .00238 |

The last two columns use τ(R)/τ(5) ≈ G(ZR)/G(5Z) ≈ 1.16, 1.34 for Z_D = 0.600 and Z_T = 0.400. **UNCHECKED** for coincident peaks at these R. The lab operator absorbs instantly. Even adding Frank's printed τ_f at R = 20 and x = 4.5 gives 1.25 s against 84 s, worth about 2 MW in electron loss. A finite-density end-cell treatment could do more. The ion cost is Kd(1+x), the lab coincident convention. At x = 4.5 it is 54 / 46 / 40 MW. A half-T error moves the last by only 3.6 MW.

With all ash electrons going out the ends, j = d + p + 2a per second. Set p = 0 for a plain tandem. The two charges include the fast exits. They give 341 A, irrespective of the fraction reaching thermal energy. Solve again at every point. With S(y) = y exp(y)/[1 + ½√(π/y) erfcx(√y)],

```text
S(y) = C_R / (j t^1.5)
C_R = S(7.7421164) × (½/31.94253 + ½/36.09724) × G(5)/G(R)
    ≈ 496, 428, 372 s⁻¹ at R = 5, 10, 20
Pₑ = 612.3 t j (1+y) MW,     eΦₑ = 30 t y keV above the terminal.
```

This is T-275's nonrelativistic Cohen solve at fixed Coulomb log and Z_eff = 1 (`scripts/t275_closure.py:46–47,104–123`, `scripts/estimate_stage3a_axial_potential.py:118–158,298–306`). The plug peak is another xTᵢ above the centre. Beam-created charge is added separately in §5. For R = 20, x = 4.5, t = 3, j = .0286, S ≈ 2500, y ≈ 6.09, eΦₑ ≈ 548 keV and Pₑ ≈ 372 MW. Even d → 0 leaves y ≈ 6.56 and ≈232 MW for the ash electrons alone. The optional relativistic time factor (1+15θ/8)/(1+2yθ), θ = Tₑ/511, is ≈0.42 here. Inserting it into the solve adds roughly 0.8 to y and **42 MW**. Its accuracy here is UNCHECKED. I leave it off to match T-275.

### 2.2 Alpha heat, ash and two temperatures

Use `findings/t276_alpha.md:32–60`, `findings/t276_alpha.json:395–405,921–935` and `notes/t276_review.md:117–138`. Gross retention at 113 kV, R = 5 is 0.8069, handoff probability 0.6767. Scale both by √[1−(1−60x/3520)/R] / 0.902, holding late losses per prompt survivor constant. At x = 4.5 the approximate pairs are .808/.678, .853/.715, .874/.733. Higher Tₑ, R, separated peaks and finite orbits are **UNCHECKED**. The absolute prompt-only ceilings here are .903, .953, .977. Another ten retained points buy ≈61 MW in the total ledger.

```text
D = 3000/17600 = 0.17045 MW per keV per birth
H = D[(3520 + 49.75) f_g − 45 P_H]                heat, both baths
A = D[113.74 + (E_He − 45) P_H]                   ion debit
H − A = D[3569.75 f_g − 113.74 − E_He P_H]       net fusion credit
```

H ≈ 486 / 514 / 526 MW. Take E_He = (1+2x)30 keV for axial thermal helium unless flagged. At 135 kV A ≈ 49 / 50 / 51 MW. A 45 keV local outlet cuts A to 19.4 MW and needs a route for the corresponding charge. No second end-potential charge on the departing fast alphas. A steady thermal ash density and removal mechanism are UNCHECKED. A very long He²⁺ lifetime in this well could invalidate the fixed composition.

The high-speed Stix partition has E_c ≈ 985t keV and differential electron share E^1.5/(E^1.5+E_c^1.5). Integrate from 0 to 3520 and divide by 3520 (`notes/t276_alpha_spec.md:223–243`). I get ≈.609, .50, .413, .30, .22 for t = 1, 1.5, 2, 3, 4. Multiply by .50745/.7983/.609 ≈ 1.04 to recover the T-276 heat share at t = 1. Use hₑ ≈ .636, .52, .43, .31, .23 of H. This transfer is UNCHECKED. At 90 keV even putting the whole birth spectrum through a closed Stix slowdown gives only ≈180 MW to electrons. Moving hₑ by five points changes the electron bill by 26 MW.

At fixed temperatures the exchange **into ions** from `scripts/t228_exchange.py:14–26` is approximately 612.3 × .385 × (t−1)t⁻¹⋅⁵ × (18.54+ln t)/20 MW. The .385 follows from 4.8×10⁻⁹ × 20 × (5×10¹³) × (1/2+1/3)/2 / 30000¹⋅⁵. Get 0 / 61 / 80 / 89 / 88 MW. I use the following signed deficits before beam effects.

```text
Fₑ = Pₑ + P_brem + P_syn + P_exchange − hₑ H
Fᵢ = K d(1+x) + P_pumped + A − (1−hₑ)H − P_exchange
```

Example at 90/30 keV, x = 4.5, R = 20 gives Fₑ ≈ 372+53+50+89−163 = **401 MW**, Fᵢ ≈ 40+51−363−89 = **−361 MW**. The sum is only 40 MW. A device holding the specified temperatures must supply the first and dispose of the second. A scheme returning the surplus as useful electron heat has to specify the conversion. The sign of Coulomb exchange is against it.

### 2.3 Radiation and pressure

Use the lab Putvinski bremsstrahlung and capped Trubnikov cylinder (`scripts/zero_d_advanced_fuels.py:251–267`) with Frank's R_w = 0.8, b_c = 25/R T. In MW the synchrotron term below the thin cap is 4.14×10⁻⁷ V √[n₂₀(1−R_w)/a_c] (1+2.5 Tₑ/511)(b_c Tₑ)²⋅⁵. The dimensions are metres, tesla and keV. Reflectivity and finite ends are UNCHECKED.

| Tₑ keV | Brems MW | Synch MW at R = 5 / 10 / 20 | Exchange MW | hₑ |
|---:|---:|---:|---:|---:|
| 30 | 21.9 | 82 / 14.5 / 2.6 | 0 | .636 |
| 45 | 29 | 241 / 43 / 7.5 | 61 | .52 |
| 60 | 36.5 | 525 / 93 / 16 | 80 | .43 |
| 90 | 53 | 1610 / 285 / 50 | 89 | .31 |
| 120 | 71 | 3640 / 644 / 114 | 88 | .23 |

At 90 keV a perfect wall saves 50 MW at R = 20. Halving R with Bₘ unchanged multiplies this loss by 5.66. Raising a 25 T throat to 50 T at fixed R does the same. These numbers exclude fast-ion loading of nₑ and Z_eff. The 30 keV fixed-fuel correction adds ≈9% to bremsstrahlung and 1.5% to synchrotron (`notes/t276_review.md:91–115`).

Fast-alpha pressure starts at ≈0.2795 × 0.481 = **0.134 MPa** coincident. A hand estimate for hot electrons uses ∫E dt ≈ (τ_s/2) Qₑ,α per birth from dE/dt|ₑ ≈ −2E/τ_s, τ_s ∝ t¹⋅⁵. Relative to 30 keV this gives 0.134 t¹⋅⁵ hₑ/.636 × H/486 MPa. At R = 20, 90 keV it gives ≈0.37 MPa on top of 0.961 MPa thermal. At 120 keV ≈0.42 on 1.20 MPa. These proxies omit the diffusion term, hot-alpha dilution, anisotropy and additional late losses. Absolute values **UNCHECKED**. A no-loss Stix time (3.26t¹⋅⁵/3) ln[1+(3520/985t)¹⋅⁵] ≈ 4.7 s at t = 3 suggests 2aτ ≈ 8% extra electrons before exits, enough for an order 10 MW bremsstrahlung correction. Holding total charge density fixed instead reduces fusion at fixed size.

## 3. Size both plugs before crediting a free end

### 3.1 Fields, bores and stability

Fix Bₘ = 25 T, r = 6.51 and L_p = 4.5 m each unless varied. In the following table β means transverse pressure divided by **vacuum** magnetic pressure. At 90 keV use p_c ≈ 1.30–1.33 MPa including fast alphas. B₀c² = b_c² + 2μ₀p_c. For flux conservation a_m = a_c/√R and a_p = a_m√r. Each pair volume is V₂ = (4π/3) a_m² r L_p using [Frank §4.1, just before Eq. 4.4](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/confinement-performance-predictions-for-a-high-field-axisymmetric-tandem-mirror/E449D8C02AB9115173939B5C4649BD5E).

| R | b_c T | β_c at 30 → 90 keV | B₀c at 90, T | Bₘ/B₀c | plasma diameter at choke, m | a_p, m | V₂, m³ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5 | .058 → .12 | 5.32 | 4.7 | 1.47 | 1.88 | 66.4 |
| 10 | 2.5 | .20 → .35 | 3.09 | 8.1 | 1.04 | 1.33 | 33.2 |
| 20 | 1.25 | .50 → .68 | 2.22 | 11.3 | .735 | .94 | 16.6 |

Frank §3.2 stopped at a **vacuum** ratio of 8 for trapped-particle interchange control. The cheapest 25 T branch exceeds it. Their §4.1 reference warm bore is about 1 m. R = 5 and 10 exceed that in plasma alone. R = 20 leaves only 13 cm radially for clearance, wall, blanket, shield and cryostat inside a 1 m opening. Even an illustrative 0.5 m radial build requires 1.74 m. No shield thickness or stable equilibrium is established. At R = 20 the vacuum-ratio-8 condition requires b_c² ≤ 2μ₀p_c/5.25, hence Bₘ ≲ 16 T near 90 keV. That would reduce the 50 MW central synchrotron term to ≈16 MW but, at fixed r and n_p, pushes β_p from .67 to .83. Check β and bore together.

### 3.2 Required beam, density and pressure

Let N = n_p/(10²⁰ m⁻³) = 0.5 exp(x/t). Approximate the charge at the plug peak by one D⁺ per electron. At x = 4.5 an unsupplemented thermal fuel population would have Boltzmann density only exp(−4.5) n ≈ .011 n. Even supplying the entire central density at the peak for free would cut the x = 4.5, t = 3 beam fraction from 1 to .777. Such a separate positive population would need its own balance. A 403 keV monoenergetic ring at 50° gives p⊥,i/n_p = E sin²50° = 236.5 keV, so

```text
B₀p² = b_p² + .04027 N (Tₑ + 236.5)  in T²,      β_p = 1 − b_p²/B₀p².
```

This gives B₀p = 6.14 T and β_p = .61 at Frank's N = 1.6, close to 6 T and .59. It is a pressure proxy. The true distribution and parallel pressure are UNCHECKED. At x = 4.5 the beam-to-outside loss condition is E[r sin²θ−1] > e(Φₑ+Φᵢ) if y is measured from the centre. Frank (4.3) uses the plug-referenced electron drop in the hole energy. For a centre-referenced calculation I include the additional rise once. The 403 keV beam has 1135 keV clearance in this expression before subtracting the hill. Scattered ions close to threshold have much less.

| Tₑ keV | n_p/n | N | B₀p T | β_p | hole keV, R = 20 | P_F at R = 20 MW | drag MW |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 90.0 | 45.0 | 22.3 | .970 | 128 | 68,500 | 118,000 |
| 45 | 20.1 | 10.0 | 11.3 | .885 | 160 | 3,410 | 3,000 |
| 60 | 9.49 | 4.74 | 8.45 | .793 | 189 | 760 | 406 |
| 90 | 4.48 | 2.24 | 6.65 | .666 | 242 | 170 | 42 |
| 120 | 3.08 | 1.54 | 6.08 | .600 | 292 | 80 | 11 |

Cold rows far outside the calibration show the cost of demanding the charge density. At the actual pumped 180 kV (x = 6), N = 202, 10.0, 3.69, 2.24 for Tₑ = 30, 60, 90, 120. At 30 keV even the required B₀p ≈ 47 T exceeds the 25 T choke. At 90 keV the beam bill alone rises to ≈460 MW.

### 3.3 What the beam price includes

1. **Kinetic-point scaling, favourable.** At fixed shape use the D simple-mirror scaling in Frank just above (4.6), N τ_p ≈ .25 (E/100)¹⋅⁵ log₁₀r in seconds. Normalise to the published two-beam input. This gives

   P_F = 40 (a_m/.25)² (N/1.60)² (L_p/4.5) √(403/E) (r/6.51) ln(6.51)/ln r MW.

   Thus at R = 20, P_F ≈ 33.8 N² = **8.45 exp(2x/t) MW**. At R = 10 and 5 multiply both power columns above by 2 and 4. The extrapolation of capture and confinement is UNCHECKED. It holds the injected energy and pitch fixed and gives each plug the same fractional performance as the quoted point. Raising E from 403 to 600 keV buys 18% in this law and raises the ring pressure contribution 49%. Frank's tritium alternative gives order 20% confinement improvement in §4.1. Neither is a factor of three.

2. **Independent turnover scale, higher.** Direct use of (4.6), U/τ_p, at the reference gives V_p ≈ 3.83 m³, U ≈ 39.6 MJ per plug, τ_p ≈ .25 × 4.03¹⋅⁵ × log₁₀6.51/1.60 = 1.03 s and about **38.5 MW per end**. Twenty MW would require 1.98 s at this volume and full capture. Even using the vacuum 25/6 in volume and logarithm gives ≈32 MW. The paper uses this law as a constraint estimate. I carry 1.9 P_F as a sensitivity. The effective hot volume, time and capture in a kinetic solution determine which price applies. At N = 2.24, R = 20 the inventory is 240 MJ and the two prices are ≈170 and 327 MW.

3. **Electron drag and charge exchange.** At full beam energy U ≈ 107 N (20/R) MJ. The Stix speed time is 3.26 × (2/1) × (.5/N)t¹⋅⁵ s for D. Thus P_drag ≈ 2U (1−1.5Tₑ/E)/τ_s. This is a conditional replacement floor for a continuously maintained monoenergetic component. Take at least max(P_F,P_drag) when using it. Drag deposited in the shared electrons is useful once. Adding it to a turnover law already covering drag would double charge it. At 90 keV it supplies ≈42 MW for a 170 MW beam. Even an improbable 100% useful return gives only 170 MW. At 30 keV high densities invalidate the simple extrapolation spectacularly.
   
   Minimum **additional** recycled-neutral CX loss is zero in the published opaque limit. For a volume-averaged extra fast-ion removal rate ν_CX = ⟨n₀σ_CX v⟩ use Uν_CX for complete loss. At 240 MJ, .01/.1/1 s⁻¹ costs 2.4/24/240 MW. For 403 keV D, v ≈ 6.2×10⁶ m/s. A 10 MW tolerance needs ⟨n₀σ_CX⟩ ≲ 6.7×10⁻⁹ m⁻¹. Neutral profile, capture fractions, beam CX and radial escape are UNCHECKED. Ionisation creates an extra electron, pure resonant swap can replace an ion without adding one. Keep those currents separate. If only 80% of a required absorbed beam is captured, 170 MW absorbed takes 213 MW incident. Avoid applying a capture penalty twice to the empirical input.

4. **Local ratio sensitivity.** At R = 20, 90 keV, x = 4.5, vary r itself over 5 / 6.51 / 10 / 20. Then b_p = 5 / 3.84 / 2.5 / 1.25 T, R_p = 4 / 3.07 / 2 / 1, β_p ≈ .54 / .67 / .83 / .95, hole ≈ 353 / 242 / 140 / 64 keV, P_F ≈ 152 / 170 / 212 / 327 MW. Drag scales as r, giving 32 / 42 / 65 / 129 MW. A 403 keV beam at r = 5 and 120 keV electrons fails the 823/1.93 ≈ 426 keV hole test. The scaled a₀/ρ relative to Frank's 29 is roughly (a_m/.25)√(6.51/r) at fixed Bₘ and E. At R = 20, r = 20 this gives 24, near the paper's 25 criterion. All these are necessary screens. Loss-cone stability, NBI stopping and the actual density peak still need a kinetic plug result.

## 4. Temperature, mirror ratio and voltage scan

### 4.1 Same 135 kV rise across the grid

These are hand roots of §2, using the cleanest coincident geometry and **only** the central charge source first. The beam column uses P = max(P_F,P_drag). Last column is P + max(0,Fₑ) + max(0,Fᵢ), before any useful beam return, beam-associated electrons or plug radiation. At x = 4.5, Fᵢ is negative in every row. Rounding to a few MW suffices. Pairs in the last four columns are MW, grouped by R in triplets.

| Tₑ keV | y at 5 / 10 / 20 | Pₑ | Fₑ | P | Combined input |
|---:|---:|---:|---:|---:|---:|
| 30 | 7.65 / 7.59 / 7.52 | 173 / 160 / 149 | −32 / −131 / −162 | 472k / 236k / 118k | ≥472k / 236k / 118k |
| 45 | 7.12 / 7.05 / 6.99 | 243 / 225 / 210 | 321 / 91 / 34 | 13,640 / 6,820 / 3,410 | 13,960 / 6,910 / 3,440 |
| 60 | 6.75 / 6.68 / 6.61 | 309 / 286 / 266 | 741 / 274 / 173 | 3,040 / 1,520 / 760 | 3,780 / 1,790 / 933 |
| 90 | 6.22 / 6.15 / 6.09 | 433 / 400 / 372 | 2,034 / 668 / 401 | 680 / 340 / 170 | 2,714 / 1,008 / 571 |
| 120 | 5.85 / 5.79 / 5.73 | 547 / 506 / 471 | 4,234 / 1,191 / 623 | 320 / 160 / 80 | 4,554 / 1,351 / 703 |

Here k means thousands of MW. The cold corners are algebraic warnings about pressure and density. They are well beyond experimental or numerical validation. Cold electrons make density unaffordable and sufficiently hot electrons make current and synchrotron unaffordable. At fixed Bₘ, R = 20 is favourable on area, central synchrotron, prompt loss and axial lifetime in this reduction. The stability, radial and finite-orbit penalties run the other way.

The measured lifetime correction matters even here. Restoring Cohen alone at 90 keV, x = 4.5 and R = 20 would reduce d to roughly .0119 × .73 ≈ .0087 s⁻¹ and Pₑ to about 335 MW. The correction adds ≈37 MW electron and 11 MW ion power. The missing fast-alpha energy relative to full retention costs another ≈77 MW gross. These corrections are already in the ledger.

### 4.2 Let the voltage move

Selected hand brackets near the trough, R = 20, r = 6.51. Scan 3 ≤ x ≤ 6 where the kinetic correction is measured at R = 5. No numerical optimiser or claim of a global minimum. T-278 itself notes 5–15% uncertainty in the high-x corner (`findings/t278_map.md:119–120`). At x = 4.5 a 15% increase in d adds about 20 MW. With t = 2.5 use hₑ ≈ .36, P_exchange ≈ 87, P_rad ≈ 75 MW. At t = 2.75 use ≈.335, 89, 87. All raw MW are rounded.

| Tₑ keV | x | n_p/n | β_p | y | Pₑ | P_F | Fₑ | P_F + positive deficits | With useful drag credit only |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 45 | 3 | 7.39 | .74 | 6.01 | 567 | 461 | 391 | 852 | 461 |
| 60 | 3 | 4.48 | .64 | 5.65 | 717 | 170 | 623 | 793 | 703 |
| 60 | 3.5 | 5.75 | .70 | 5.99 | 478 | 280 | 384 | 664 | 515 |
| 60 | 3.767 | 6.58 | .73 | 6.22 | 397 | 365 | 303 | 668 | 473 |
| 60 | 4 | 7.39 | .75 | 6.37 | 344 | 461 | 250 | 711 | 466 |
| 75 | 4 | 4.95 | .68 | 6.06 | 412 | 207 | 385 | 592 | 519 |
| 75 | 4.25 | 5.47 | .70 | 6.19 | 359 | 253 | 332 | 585 | 496 |
| 82.5 | 4.4 | 4.95 | .68 | 6.17 | 363 | 207 | 363 | 570 | 509 |
| 90 | 3.767 | 3.51 | .61 | 5.71 | 553 | 104 | 582 | 686 | 660 |
| 90 | 4 | 3.79 | .63 | 5.85 | 480 | 122 | 509 | 631 | 601 |
| 90 | 4.5 | 4.48 | .67 | 6.09 | 372 | 170 | 401 | 571 | 529 |
| 90 | 4.75 | 4.87 | .68 | 6.18 | 339 | 201 | 368 | 569 | 519 |
| 90 | 5.25 | 5.75 | .72 | 6.32 | 294 | 280 | 323 | 603 | 534 |
| 90 | 6 | 7.39 | .77 | 6.44 | 261 | 461 | 290 | 751 | 637 |
| 120 | 5.25 | 3.72 | .64 | 5.96 | 373 | 117 | 525 | 642 | 626 |
| 120 | 6 | 4.48 | .69 | 6.08 | 331 | 170 | 483 | 653 | 630 |

**The optimistic trough needs an extra check.** At 45 keV P_drag/P_F ≈ .88, so this particular estimate credits nearly the whole beam as electron heat. A D leaving above its ≈128 keV hole in that row could give up at most 1−128/403 ≈ 68% at the injection pitch. Pitch changes alter that bound. At 60 keV, P_drag/P_F ≈ .53. The apparent 460–475 MW low point depends on the assumed mean beam energy and electron return. Either way, with no explicit beam electron cost this gives Q ≈ 6.4–6.5, and the ≈570 MW case gives Q ≈ 5.3.

There is also a simple way to check gaps between the hand rows. In this reduced model, at fixed t, P_F increases with x and Fₑ decreases with x to a floor set by the ash current. Raising t decreases P_F but raises Fₑ in this range. With **zero** beam heat return and R = 20, the following loose intervals already screen Q10.

- t ≤ 1.5 requires P_F ≥ 461 MW for x ≥ 3.
- 1.5–2 requires P_F ≥ 300 for x ≥ 3.57. Below that, P_F ≥ 170 and Fₑ ≳ 140 even using t = 1.5 and x = 3.57 for Fₑ.
- 2–2.5 gives P_F ≥ 309 above x = 4.5. On x = 4–4.5 the separate minima are ≈207 and 173. Below x = 4 they are ≈93 and 250.
- 2.5–3 gives P_F ≥ 309 above x = 5.4. On x = 4.5–5.4 the separate minima are ≈170 and 210. Below x = 4.5 they are ≈62 and 290.
- 3–4 already needs Fₑ ≳ 400 below x = 4.5 and ≳260 in the zero-direct-loss limit above it, where P_F ≥ 80. This argument concerns the specified closure and interpolants. It is not a device-independent bound.

Near the cold end the drag-credit column benefits from going below x = 3. A guard point outside the measured range is t = 1.5, x = 2.7. Extrapolating the first log slope gives d ≈ .103, j ≈ .120, y ≈ 5.76, Pₑ ≈ 744, Fₑ ≈ 568 and P_F ≈ 309 MW. Even full beam heat return falls short there. If x ≤ 3 and t ≤ 1.5, satisfying the 300 MW beam cap alone needs x ≤ 1.785t. At t = 1 that is x ≤ 1.79, with an even larger fuel flux. Small-x transport is UNCHECKED.

### 4.3 What the pooled sum misses

At 90/30, x = 4.5, R = 20 a pooled sum gives **170+40 ≈ 210 MW** or an apparent Q ≈ 14. At that point, even a lossless beam returning 170 MW to the electrons leaves 401−170 = 231 MW central auxiliary, hence at least 401 MW total at fixed temperatures with no ion-to-electron converter. The 170 MW beam alone leaves room for 130 MW other input at Q10. With the 42 MW drag credit it still needs **229 MW** from the ≈361 MW ion surplus, a conversion of 63% before additional end losses.

Can Tₑ exceed Tᵢ? Yes, with selective heating or a much larger ion sink. Alpha heating at 30 keV initially favours electrons. At Tₑ ≈ 45 keV the shares almost meet. At 90 keV the high critical energy diverts most fusion heat straight into ions and collisions heat them further. At the fixed point the ion energy is 1.5K = 918 MJ. A 361 MW surplus initially raises Tᵢ at ≈12 keV/s. A rise from 30 to 57 keV at fixed 135 kV gives x = 2.37. Even allowing the (57/30)¹⋅⁵ ≈ 2.62 clock improvement, extrapolating d by exp[1.15(4.5−2.37)]/2.62 ≈ 4.4 would take it to ≈.052 s⁻¹. Meanwhile the reactivity scale from §1 is only 8.7/6.68 ≈ 1.30 times the 30 keV value. At fixed power and density this would shrink V by about 23%. Keeping x = 4.5 at 57 keV needs 256.5 kV, n_p/n ≈ 17.3 at Tₑ = 90 and about (17.3/4.48)² × .77 ≈ 11.5 times the beam bill. These are sensitivities, **UNCHECKED** for a freely evolving temperature, reaction profile and ion tail. No optimum Tᵢ is inferred.

## 5. Whole-machine input, ranked uncertainties and length

### 5.1 The extra current can cost more than the damn beam

This is the main open ledger item for a plain tandem. A deuterium neutral ionised in a plug supplies a positive ion and an electron. At steady state both must leave somewhere. Frank (3.1, 3.8) gives a central-cell balance. The printed table alone does not establish how much **additional** end current the beam makes in a coupled machine. Beam turnover through charge exchange, fuelling of the centre by beam ions, an inward ion stream, a biased collector, or replacement of another electron source can all change the following price. Separate the current and energy ledgers before taking credit for any of them.

Let κ be the number of **additional net** electron–ion pairs exhausted via the ends per incident beam atom. For κ = 1, all beams ionise and all the resulting charge exhausts axially in addition to the central flows. For κ = 0 use the central-current ledger alone. The latter is a favourable accounting limit. A real route to it is UNCHECKED. For equal beams use P in MW for the pair, E in keV, hence I_NBI = P/E in kA. A simple connected-electron model gives

```text
j′ = j + κ P/(612.3 E/30)            extra current divided by fuel inventory charge
S(y′) = C_R/(j′ t^1.5)
Pₑ′ = 612.3 t j′(1+y′)
Fₑ′ = Fₑ + Pₑ′ − Pₑ + κ P x Tᵢ/E + P_rad,plugs − P_drag,returned
P_ext = P + max(Fₑ′,0) + max(Fᵢ,0)       before any separate auxiliaries
```

The extra xTᵢ per **new plug electron** is the climb from the plug to the central reference. Equivalently an escaping beam ion gains e(Φₑ+Φᵢ) on its way out and the balancing electron comes out with about Tₑ. Count the potential transfer once. There is no extra xTᵢ on the pre-existing central-electron line. At the printed Frank point the full fresh pair would carry (481+99+120)/403 ≈ 1.74 times the injected energy in electron loss alone, before solving for the new y. That is a useful question for the authors. A kinetic current match must include plug electron loss cones, sources and radial return. The common-reservoir rate law above is a **scenario**, UNCHECKED as a physical current closure. As a scale check, (N/.5)² V₂/V ≈ .13 in the 90 keV example and the local electron barrier rises by another x/t = 1.5. For a Maxwellian plug the extra independent loss conductance would then be only order .13 exp(−1.5) ≈ .03 of the central value, subject to the mirror factors and double counting of connecting orbits.

Estimate thermal plug radiation using §2.3 with V₂, N, a_p and b_p. Relative to central brems and synch at R = 20 the factors are .00652(2N)² and .00652√(2N × 1.644/.94)(3.84/1.25)²⋅⁵ ≈ .202√N. At 90 keV, x = 4.5 the pair adds ≈7+15 = **22 MW**. Radiation transport in a short plug and synchrotron anisotropy are UNCHECKED.

**Worked comparison at 90 keV, R = 20, x = 4.5**. P = 170, P_drag returned = 42, Fₑ = 401, Fᵢ = −361 MW. The pair injects 422 A, more than the 341 A fusion charge. The fuel inventory charge is about 20.4 kC. Re-solve the electron barrier as that current changes.

| κ | j′ s⁻¹ | y′ | Pₑ′ MW | Plug climb MW | Fixed-temperature external MW | Q | If ion surplus convertible at 100%, MW |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | .0286 | 6.09 | 372 | 0 | 551 | 5.4 | 190 |
| .5 | .0389 | 5.83 | 488 | 28 | 695 | 4.3 | 334 |
| 1 | .0493 | 5.63 | 600 | 57 | 836 | 3.6 | 475 |

The best possible pooled ledger here needs κ ≲ (300−190)/(475−190) ≈ **.39** even with complete ion heat recovery. Any thermal-ion converter must also pay for its efficiency and the 361 MW it handles. If the electron return is 100% of beam input at κ = 1, the fixed-temperature figure still exceeds 700 MW. The upper simple-mirror turnover price of 327 MW at κ = 1 gives j′ ≈ .0684, y′ ≈ 5.36, Pₑ′ ≈ 800, climb ≈110 and total ≈1.25 GW.

**Reoptimising the charged case matters.** At 82.5 keV, x = 4, R = 20, n_p/n ≈ 4.28, β_p ≈ .65, P_F ≈ 155, drag ≈ 46, j′ ≈ .057, y′ ≈ 5.62, Pₑ′ ≈ 634, climb ≈ 46, central radiation ≈88, plug radiation ≈17. Input ≈155+634+46+88+89−176+17−46 = **807 MW**, Q ≈ 3.7. At 90 keV x = 4.25 gives ≈144+608+46+103+89−163+20−36 ≈811 MW. These are realistic **current** scenarios with favourable confinement, zero added CX, full drag return and coincident peaks. The no-fresh-charge case at 60 keV, x = 3.77 has ≈473 MW before plug radiation and ≈490 MW with it. Taking E_He = 45 keV saves ≈30 MW in pooled power at x = 4.5 and changes little in the electron-limited rows.

### 5.2 Which effects can overturn the screen?

Ranked by scale near the trough. Shifts overlap and should not be added blindly.

1. **Species balance and current closure, ≈360 and 285 MW.** At 90/30 the ion surplus can make an apparent Q14 out of the 570 MW row. The extra pair current then costs as much as the entire Q10 allowance. A model returning all the beam to the plasma and simultaneously keeping the injected 403 keV ions intact until exit spends the same energy twice. The central charge solve above already grants the fuel an ideal cold source. The pair replacement channel, return paths and terminal potentials need to be shown.
2. **Beam turnover and geometry, ≈160 MW in the bare beam alone or ≈410 MW coupled.** The empirical and independent estimates differ by a factor ≈1.9. In addition, a plug midplane at R_p = R/6.51 is the natural first check. At R = 5 and x = 4.5 even R_p = 1 gives 318/262 against 748/650 τ₀, so d rises from .0159 to .0384 s⁻¹. At 90 keV j ≈ .0551 gives y ≈ 5.78 and Pₑ ≈ 686 MW versus 433, a ≈250 MW penalty before repricing ion exit energy. At R = 20, R_p ≈ 3.07 is **unmeasured**. As a sensitivity, multiplying d by 1.5 / 2 gives j ≈ .0345 / .0405, y ≈ 5.93 / 5.80 and Pₑ ≈ 439 / 506, up 67 / 134 MW. The measured R = 20, R_p = .3 row at x = 5.25 already implies d ≈ .0125 against our coincident proxy .00518 (`findings/t278_map.md:66–76`). Actual attenuation at 3.07 is UNCHECKED. A separated prompt cone at R = 20 differs by only ≈0.2 retained points at 135 kV.
3. **Radial exposure and usable field, roughly 15–100 MW or more.** At 1.25 T, 30 keV and 2.5 u, ρ ≈ .032 m using √(2T/m), or .016 m with Frank's printed speed. In (3.7) with a .09 s illustrative ion clock, τ_ρ ≈ 60–240 s and local pair energy 1.5K(1+t)/τ_ρ ≈ 15–61 MW at 90 keV. This is a sensitivity to clocks and radial convection. Cross-field heat transport is UNCHECKED. T-276 loses 4.41 retained points at 5 T on the hard-edge screen (`notes/t276_review.md:115`). Linear 1/b extrapolation to 1.25 T would put ≈18 points or 107 MW at risk. The 3.52 MeV alpha gyroradius is about .27/1.25 = .216 m at 90° against 1.64 m radius. A real radial source and orbit distribution are essential.
4. **Electron physics, tens of MW per change.** Relativistic time correction about +42 MW, brems and charge loading order 10 MW, changing R_w from .8 to .95 saves 25 MW at 90 keV and R = 20. The ash charge alone is important. At that same point switching all ash electrons to a free local 1.5Tₑ route gives j ≈ .0119, y ≈ 6.84 and end plus local power ≈171+46 ≈217 MW, a ≈155 MW saving. A circuit that closes that current and exhausts helium without a pump has yet to be supplied. In all comparisons I keep φ = 1.

### 5.3 Can it be shorter?

At fixed n, Tᵢ and 3 GW, V is fixed. Reducing L from 300 to 150 m gives √2 times the radius, twice the plug volume and replacement power, 2⁻¹ᐟ⁴ ≈ .84 times the central synchrotron and √2 times the neutron wall load. At R = 20 the choke diameter goes from .735 to 1.04 m, P_F from 170 to 340 MW for the 90 keV example, and synchrotron falls only 8 MW. At 50 m it takes a 1.80 m plasma aperture, ≈1.02 GW beam input and ≈1.90 MW/m² neutron load. One metre **plasma only** at the throat demands L ≥ 300(.735)² ≈ 162 m at R = 20, 324 m at R = 10 and 648 m at R = 5. With 10 cm radial clearance on each side these limits grow by 1/.8², giving ≈253 m even at R = 20. The wall flux is relatively forgiving. The beam power and bore kill shortening first. Raising n to shrink the bore at fixed L leaves n_p² a_m² approximately invariant at fixed density ratio and fusion power. It does raise pressure. No shorter Q10 point is supported by this scan.

Frank §4.3 also says the optimisation stopped at a_m = .25 m for engineering feasibility. Matching that *plasma* radius at R = 20 requires L ≈ 300(.368/.25)² ≈ 650 m at this density, or n ≈ 7.35×10¹⁹ m⁻³ at 300 m. The 300 m branch already needs 1.47 times their plasma radius. The same section gives a₀/ρᵢ > 27 at the published optimum, a stricter check than the initial ≳25 in (4.4). Our r = 20 estimate of 24 misses both. Neither threshold has been recalculated for this distribution.

## 6. Compare with 180 kV on the same accounting

The pumped rows use 5/25 T, 30/30 keV, the T-282 nominal 0.0763 s⁻¹ and 1.117T measured pumped energy, the measured direct energies and the T-276 repair masks. All use φ = 1, axial helium, no radial heat loss, a central R_w = .8, and no arbitrary charge on top of actual support. The plain point is held at 90/30 to expose each difference cleanly. The T-284 results became available during this review.

| Quantity, both ends in total | Pumped 180, R_p = .3 | Pumped 180, R_p = .83 | Plain 135, R = 20 coincident |
|---|---:|---:|---:|
| Standing of geometry | T-284 fails turning | mixed, pump borrowed | optimistic, peak at choke |
| d / p s⁻¹ | .0110 / .0763 | .00758 / .0763 | .0119 / 0 |
| End j before new beam current, s⁻¹ | .1040 | .1006 | .0286 |
| Electron barrier y / kV | 6.64 / 199 | 6.67 / 200 | 6.09 / 548 |
| Direct + pumped fuel MW | 43 + 52 | 31 + 52 | 40 + 0 |
| Electron end MW before beam | 487 | 473 | 372 |
| Brems + central synch MW, base | 22 + 82 | 22 + 82 | 53 + 50 |
| f_g / P_H | .7861 / .632 | .7873 / .643 | .874 / .733 proxy |
| Net credit H − A, MW | 417 | 417 | 475 |
| Pooled central requirement, MW | ≈269 | ≈243 | ≈40 |
| Separate electron / ion deficits, MW | ≈288 / −19 | ≈274 / −31 | ≈401 / −361 |
| Conditional end costs | no turning | e.g. 36–46 MW support plus beam and drive | 170 beam + 22 radiation − 42 return + 0–285 beam current |
| Room at Q10 after pooled central costs, before end costs | ≈31 MW | ≈57 MW | ≈260 MW |
| Room at Q10 with fixed baths, before end costs | ≈12 MW | ≈26 MW | ≈−101 MW |

**Audit of the pumped comparison.** The pooled rows above must also close by the independent T-284 allowance identity. Use `findings/t280_reprice.md:69–89`, `findings/t282_pump.md:8–16,157–171`, `findings/t276_alpha.md:52–61`, `findings/t284_screen.md:111–120` and `scripts/t284_screen.py:181–195`. At R_p = .3 the support room is 40+82.9+17.9−28.0 = **112.8 MW before synchrotron**. At .83 it is 40+110+17.9−28.8 = **139.1 MW before synchrotron**. The reserve is already restored. Thus after 82 MW central synchrotron the pooled room is **31 / 57 MW**. Adding the fast-charge radiation proxy cuts a further ≈3 MW. At the T-284 worst .83 point with p two SE high this gives 134.7−82−3 ≈ **50 MW**. A separate fixed 40 MW service would reduce this to ≈10 MW. At 10 T central the same synch model instead costs ≈465 MW.

The .83 example with 2% hot electrons, clipped and integrated warm population, costs 35.8–46.4 MW by the two T-284 scalings. On the pessimistic pooled branch this leaves **4–14 MW** for beam turnover, pump drive and radial heat. The pumped current is 20.4 kC × .0763 s⁻¹ ≈ 1.56 kA. Even if everything left went to drift drive that is 2.6–9 keV per pumped ion. No universal drift work follows from the removal time (`notes/t281_plug_support.md:356–374`). A 45 keV thermal helium route instead adds about 38 MW to the pooled .83 room. The independent pressure and orbits test excludes the flat case, and the full on-ray alternative costs hundreds of MW or fails, per `findings/t284_screen.md:11–26,74–90`.

The fixed-bath test uses ≈303 MW alpha heat to electrons from the separated T-276 share (.498 × 608.5, `findings/t276_alpha.json:967–969`). Transferring that split to the repair masks is UNCHECKED. Even 100% useful return of 36 MW support would pay part of the electron heating already needed. Treat that as overlap before summing external inputs. A 20–30 MW species mismatch is much easier to move by changing temperatures or sinks than the plain tandem's 360 MW. The pumped electron and beam sources, charge closure, stability and radial loss remain unestablished.

### Score and next discriminants, cheapest first

**Chair's forecast.** Hit on the absence of a Q10 row with both temperatures held and on the dominant loads. The 400–700 MW range covers the favourable beam-return and small-to-moderate net beam-current cases, Q roughly 4.3–6.5. The central-only 570 MW row is a good forecast hit. Full fresh-pair exhaust gives about **0.81 GW, Q ≈ 3.7** even after moving the voltage, so the upper estimate is optimistic in that case. The pooled, zero-extra-current sum can pass Q10 on paper. It has no demonstrated route for converting the ion surplus or closing the current. The screen supplies no universal impossibility proof and no net-electric Q.

| Rank | Cheapest discriminant and missing evidence | Scale that changes the decision | Cost and stop |
|---|---|---|---|
| 1 | Reconcile the published Frank implementation or a run deck with Table 2. Trace τᵢᵢ, radial profiles, radiation units, NBI ionisation/CX, source-electron energy and collector current. For the pumped point trace support returned to each bath. | Resolve ≈285 MW plain current and ≈360 MW excess ion heat. The .83 pumped case has ≈20 MW fixed-bath room before useful support return. | 1–3 desk hours if inputs accessible. Stop at an absent deck and record the missing currents. No further tuning of x can establish them. |
| 2 | Scalar two-bath current and power audit with both plug and central sources, scanned Tᵢ, Tₑ, R, r, x, Bₘ, κ and return. Reproduce §§1–2 and T-284 room to 1%, enforce bore, hole and both signed heat balances. | Look for ≤300 MW with explicit disposal of ion surplus and no made-up conversion. Demand that a pumped survivor can still afford the beam and drive after radiation. | ≈100–150 lines plus existing functions, estimated seconds to a minute local CPU, UNCHECKED. Stop the plain branch if all attainable routes fail even with optimistic capture. |
| 3 | For a survivor only, construct the axial density/field/potential path and apply the max-over-z test. Match the pumped .83 electron distribution to its dip, peak and external exhaust. | Plain split costs roughly 70–135 MW for 1.5–2× fuel flux. Pumped on-ray versus integrated normalisation changes required support by hundreds of MW. | ≈½–1 desk day for an invariant-density check, then a few T-278 points, estimated 1–3 min CPU, UNCHECKED. Reject impossible turning or unneutralisable profiles first. |
| 4 | Only then match hot alpha slowing, finite orbits, NBI capture/residence, interchange stability and radial transport. | 5 heat-share points ≈26 MW, orbit exposure up to order 100 MW. The pumped example can be lost to a few MW of beam turnover. | One adapted alpha check likely minutes locally, UNCHECKED. Independent kinetic equilibrium and stability costs UNCHECKED. No week-long commitment justified by a pooled surplus. |

**Figure-eight.** Put the 2–4 hour straight-leg invariant and clearance check ahead of further plain-tandem simulation. It removes the need for an axial electron collector if it works.  
Stop if a populated trapped class samples only one bend and drifts through the build in substantially less than ≈0.64 s, the first-pass target in `notes/t281_plug_support.md:400–402`.
