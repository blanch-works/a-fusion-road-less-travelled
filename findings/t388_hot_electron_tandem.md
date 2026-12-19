# T-388 · What the electric hot-plug examples require

**VERIFIED for the arithmetic and fixed-bath calculations. Physical transfer remains PRELIMINARY.** At peak field the filled fuel subset alone requires more than twice the available charge density in each example. Where the density minimum sits and which rays reach it determine whether that comparison applies.

The [scope](../notes/t388_industry_viability_scope.md) fixes the decision rule and the three comparisons. The [CPU driver](../scripts/t388_hot_electron_tandem.py), [tests](../tests/test_t388_hot_electron_tandem.py) and [deposit](t388_hot_electron_tandem.json) give the inputs, controls and separate results for each density ratio. A burden is demand divided by allowance. O requires at least twice the allowance throughout the stated range, D crosses unity with an unknown input and M meets that one mark throughout. A smaller outright miss keeps its factor.

## What the published examples specify

Pages count the cover in [Scheffel et al. (2025)](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt). The [abstract](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L34) aims at fusion power divided by heating power Q ≥ 30 with three forces. [Page 6, Eqs 14–18](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L300) gives 3nT of thermal stock, the ¼ factor for equal D and T, and 17.6 MeV per fusion. The [page 3](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L66) hydrogen example lends only the density scale 10²⁰ m⁻³. The clocks use the lab Coulomb logarithm 20. Neither the 5 m example nor the [page 10 sketch](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L578) sets the plug volume here.

[Pages 10–11, Eqs 36–43](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L581) discuss near-Maxwellian confinement, mirror ratio 10 and the **combined** electric and wave barrier. Eq. 43 gives central Q ≈ 340 at 20 keV for a total barrier of 5. [Eqs 38, 44–46](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L664) give the separate **electric** example. Take equal peak densities, Tᵢc = Tₑc = 20 keV, e(φₚ−φ_c)/Tᵢc = 5, k = nₚ₀/n_M = 10 or 100 and λ = Tₑp/Tₑc = 1 + 5/(1 + ln k). Page 12 also gives n ≤ 0.15n₀ for electron isolation at λ ≈ 1.9. Each charge test keeps its own Eq. 46 density.

## 1 · How much fuel charge reaches the density minimum?

**Reproduction.** [T-375](t375_industry_audits.md) gives 91.774 and 2,236.068 ion clocks at combined barriers 2.5 and 5, rounding to the printed 92 and 2.2 × 10³. The two ratios 2.513966 and 1.892034 give the printed 2.5 and 1.9. The isolation example gives exp(−1.9) = 0.14957. At 157.5 kV, Rₚ = 0.3 and H = 5/0.3, [T-284](t284_screen.json#L358) returns 0.0210237423 passing and 0.0212036376 fully reflected. The latter agrees with the new integral extended to infinite energy. With zero drop and H = 1 that extension gives 1 for two legs and ½ for one.

**Construction.** Use the sin² pitch relation in [page 4, Eqs 3–4](../notes/Scheffel_2025_NF65_066011_Novatron_Axial_Confinement.txt#L154). The extracted Eq. 5 shows arcsin(1/R_M) without the square root implied by Eq. 4. Count only stationary, collisionless central Maxwellian rays with w = E/Tᵢ < 5 and η = 10 sin²θ₀ ≤ 1 on the same tube, with no earlier uphill potential. They clear the magnetic throat and return from the electric peak. Omitted fast, accelerated, trapped and plug ions add positive charge. Extra electrons would change the assumed density ratio.

Let d = e(φ_c−φ_sample)/Tᵢ and H = B_max/B_sample. Sample area divided by central area is H/10. The incident 1/10 flux fraction cancels the contraction at H = 1. Integrating over η with both transit times gives

    C_H = (2/√π) ∫₀⁵ exp(−w) [√(w+d) − √(w(1−1/H)+d)] dw .

The independent velocity integral uses q = |v∥|/v_th, y = q²−d and 0 ≤ (v⊥/v_th)² ≤ min(5−y, y/(H−1)), dropping the second bound at H = 1. The densities agree, and the signed outward and return fluxes cancel after conversion to the same area. All checks pass within 10⁻⁶ relative.

The cold isothermal drop is ln k. With falling density and nondecreasing electron temperature between the two cell values, the pressure law before Eq. 38 bounds d above by λ ln k. The temperature derivative reduces the drop. C_H decreases with both d and H, directly from the integrand. Endpoints therefore bound the entire comparison. The table gives the two-leg density C₁ in central units, B = k C₁ and the maximum occupied fraction f* = 1/B at the throat. With filled rays, H₂ and H₁ solve k C_H = 2 and 1 respectively. The burden falls below 2 for H > H₂ and meets the mark for H ≥ H₁. All columns are dimensionless. Parentheses flag algebraic continuations outside H = 1–10.

| k | d | C₁ | B | f* | H₂ | H₁ | k C₁₀ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0 | 0.981434 | 9.8143 | 0.101892 | 2.7319 | 5.1706 | 0.5036 |
| 10 | 2.30259 | 0.308423 | 3.0842 | 0.324230 | 1.4738 | 2.8366 | 0.2763 |
| 10 | 5.78862 | 0.210236 | 2.1024 | 0.475657 | 1.0478 | 2.0338 | 0.1988 |
| 100 | 0 | 0.981434 | 98.1434 | 0.010189 | (24.7884) | (49.3230) | 5.0364 |
| 100 | 4.60517 | 0.232234 | 23.2234 | 0.043060 | (10.8557) | (21.6474) | 2.1723 |
| 100 | 8.71314 | 0.174954 | 17.4954 | 0.057158 | 8.4132 | (16.7861) | 1.6814 |

**Peak field, filled.** Both are O. The scope’s loose floors 0.165 and 0.146 reproduce as 0.164824 and 0.146196. Keeping the actual parallel speed increases the minima to 0.210236 and 0.174954. The k = 10 case crosses the 2× decision line. With only the incoming leg, k = 10 misses by at least 1.0512× and k = 100 remains O at ≥8.7477×. The first needs another 4.87% removed even at the largest drop.

**Filtering, D for each k.** Over f = 0–1 the most permissive throat needs at least 52.43% or 94.28% depletion. Equal attenuation on each leg requires rt ≥ 0.7431 or 2.8619, tightening the second hand estimate of 2.67 at f = 0.069. Otherwise weight each ray inside the integral by [exp(−rt_out) + exp(−rt_back)]/2 with both times from launch. Common dilution cancels in the ratio. A global refill rate requires the missing transit history.

**Location, filled.** Over H = 1–10 and the full drop bracket, k = 10 is D and k = 100 misses by at least 1.681×, above the loose 1.46× floor. The latter needs f ≤ 0.59476 even at H = 10 and the largest drop. At the cold drop alone k = 100 is O throughout H = 1–10. At H = 10 its burden falls below 2 for d > 5.70306. The corresponding crossing for k = 10 with one leg at peak field is d = 1.11974.

**Unchecked.** The field at the density minimum, occupation and same-tube potential profile. A disconnected tube, an earlier ion hill or upstream RF selection changes the calculation. Pages 6, 9 and 12–13 discuss nonadiabatic motion, waves and electron anisotropy. This comparison covers the electric example alone.

## 4 · How much connected overlap can the hot plugs afford?

**Reproduction.** T-375 gives 33.3333 MW per GW of fusion at Q = 30. The [T-284 integrated, full bath](t284_screen.json#L516) at 157.5 kV, Rₚ = 0.3 and 60 keV gives 1.070617 n₀, F = 0.00781772 and 39.3687 MW over both ends. Removing the angular caps gives F = 1. Equal temperatures or a missing bath give zero transfer. Changing the density scale leaves the coefficient unchanged.

Use the [T-281 connected-electron term](../notes/t281_plug_support.md#L266). The two factors λ³ᐟ² cancel between the distribution and the hot collision time. The reference time is 0.366063 ms. Bosch–Hale at 20 keV gives 4.330202 × 10⁻¹⁶ cm³/s × 10⁻⁶ = 4.330202 × 10⁻²² m³/s. With ΔT in joules and E_f the energy per fusion,

    A = ∫both plugs n_source n_hot exp(−d) F dV / ∫centre n_c² dV
    P_V/P_f = C A,   C = (4/√π) ΔT / (t_ref n_ref ⟨σv⟩ E_f/4)
    A* = (1−b)/(30 C).

Here d retards cold electrons from their connected supply, F is their angular collision fraction and n_hot is the actual bath density. Vary A/(1+A) from 0 up to 1 exclusive. The power increases from zero without bound. Other heating spends fraction b of the external allowance. At b = 1 only A = 0 reaches the boundary. The second budget below spends an additional 2.9412 MW/GW on the Eq. 43 central debit. Include that debit only if transferred heat has not already displaced it.

| k | Tₑp (keV) | C | A* at b = 0 | A* at b = 30/340 | Class |
|---:|---:|---:|---:|---:|:---|
| 10 | 50.2793 | 979.749 | 3.40223 × 10⁻⁵ | 3.10204 × 10⁻⁵ | D |
| 100 | 37.8407 | 577.271 | 5.77429 × 10⁻⁵ | 5.26480 × 10⁻⁵ | D |

The hand estimates of 980 and 580 and both overlap limits agree to rounding. Perfect isolation gives zero transfer. At fixed overlap, zero common fuel loss leaves the most heating available. Paid replacement at rate r adds 30 × 3NT_c r/P_f to b. A value above one exhausts the budget even before the overlap term.

**Unchecked.** The overlap is a weighted density integral. Its value requires the connected population and its spatial profile. The lab’s high-speed, linearised Maxwellian exchange estimate leaves wave work, reflected hot electrons and finite-temperature corrections open. Internal alpha heating can reduce the external bill. No plug volume fraction follows.

## 5 · Can thermal helium leave across the electric peak?

**Reproduction.** The [T-376 sphere](t376_helium_debt_checks.md#L19) at speed 2 gives 17.202349 clocks by nested integration. The finite-volume results at 256, 512 and 1,024 radial cells are 17.201660, 17.202192 and 17.202304. T-362 and T-376 diffusion agree. The source conserves particle number and mean speed. The [corrected half-cell Gauss weights](t381_t376_rerun.json) integrate the second moment to 1/12.

**Favourable comparison.** Hand thermal helium to the 20 keV D–T bath at 30 keV, u₀ = √1.5. He²⁺ needs 200 keV to cross the 100 kV rise. Absorb every pitch at u = √10 with no magnetic restriction, travel delay or return. This gives a lower residence bound for that electric route in the fixed bath. Wave work and bypasses change the threshold. The clock is 7.81741 ms. All times scale as 10²⁰ m⁻³/n at fixed Coulomb logarithm, with rates scaling inversely.

Use S for fusion births per second and N for central fuel ions. S/N = n⟨σv⟩/4 = 0.0108255 s⁻¹. The lab’s thermal inventory ceiling gives a₅ = 0.05 N/S = 4.618722 s. For a thermal arrival fraction h and an added constant helium hazard r, solve

    [L + r t₀ diag(m)] z = s,   τ(r) = t₀ mᵀz,   B = h τ(r)/a₅ .

Here L sums radial face fluxes with conductance from u² exp(−u²) D∥/2, m is the cell average of u² exp(−u²), and s splits a unit launch between adjacent centres. The inner face reflects. The outer value vanishes half a cell beyond the last centre. The lifetime integrates survival weighted by exp(−rt), so it decreases with r. The boundary is h* = a₅/τ(r), with r* = 0 below the zero-hazard arrival limit and a unique root up to h/a₅ above it. The deposit includes intermediate arrivals.

| Cells | τ(0) (s) | h*(0) | r*(1) (s⁻¹) | Axial fraction at r*(1) |
|---:|---:|---:|---:|---:|
| 256 | 47.011391 | 0.098247 | 0.195392 | 0.097539 |
| 512 | 47.020326 | 0.098228 | 0.195396 | 0.097520 |
| 1,024 | 47.022602 | 0.098223 | 0.195397 | 0.097516 |

The nested integral gives 47.023369 s. The final step changes residence by 0.00484% and the removal threshold by 0.00053%. The axial and added removal fractions sum to one within 6 × 10⁻¹⁰ on the displayed meshes. The largest inventory shift is well below half the decision margin.

**Both density ratios.** The electric height is the same in each example. The thermal-only ceiling counts helium per fuel ion. Full arrival with axial escape alone gives 0.50904 against 0.05, O by 10.181× at k = 10 and O by 10.181× at k = 100. This is a required removal calculation at fixed bath composition. The bath would change well before that extrapolated inventory. Varying arrival and removal gives D in each case. At h = 0 this thermal term alone meets the ceiling. At h = ½ the required extra hazard is 0.087057 s⁻¹.

**Matched fuel at full arrival.** The scope’s 4.62 s agrees. Its negligible-axial-loss estimate gives 0.217 s⁻¹, 20 lost fuel ions per birth and about 68 MW/GW. At the solved crossover, 9.7516% still leave axially. The remaining 90.2484% require 0.195397 s⁻¹. Equal transport removes 18.0497 fuel ions per birth, or 6.4010 × 10²¹ ions/s per GW. Adding 2S for burn gives 20.0497 fresh ions per birth, or 7.1102 × 10²¹ ions/s per GW. Replacing the lost stock at 3T_c per pair costs 61.533 MW/GW. Paying also to heat the burn replacements adds 6.818 MW/GW. The resulting 68.351 MW/GW resembles the hand estimate for a different reason.

| Budget at either k | Fuel rate ceiling (s⁻¹) | Minimum He/fuel rate ratio | Equal-rate exhaust | Including paid burn replacement |
|---|---:|---:|---|---|
| Q = 30 external only | 0.105849 | 1.8460 | 1.8460× miss | O at 2.0505× |
| Plus 0.20 P_f alpha heat | 0.740946 | 0.2637 | M at 0.2637× | M at 0.2929× |

The rate ceiling P_f/(30 × 3NT_c) spends the whole external allowance on exhaust. Matching the rates fits this budget for h ≤ 0.58673. Paying for burn as well lowers that to 0.48681 and raises required full-arrival selectivity to 2.3207. The 2.0505× miss applies across the full refinement interval for that paid, equal-rate, full-arrival case. Granting all alpha heat to replacement brings the available heat to 233.333 MW/GW. Any joule spent here is unavailable elsewhere. A shared rate with paid exhaust alone would consume b = 1.846 at full arrival, leaving no external overlap allowance.

**Unchecked.** Pre-thermal removal sets h. Directed helium extraction can spare the fuel, cold edge losses can reduce the debit and RF work can change escape differently for each species. The model prices neither that drive nor the fast inventory. The helium and overlap tests each use a stated heating budget. Their most generous allowances cannot be spent twice.

## Publication wording

**1 · Charge.** At the published operating point, by this lab's accounting, the electric-only k = 10 example requires room for at least 0.21023 central densities of returning and incident fuel at a peak-field throat allowing 0.10, a 2.102× miss. This is out of reach by this lab's accounting across d = 0–5.78862 with filled rays. At the published operating point, by this lab's accounting, the electric-only k = 100 example requires room for at least 0.17495 central densities at a peak-field throat allowing 0.01, a 17.495× miss. This is out of reach by this lab's accounting across d = 0–8.71314 with filled rays. At the published operating point, by this lab's accounting, the throat density requires the occupied fraction of those fuel rays to stay at or below 47.566% or 5.716% respectively even at the most favourable drop, set by the unreported ion filtering.

**4 · Heating.** At the published operating point, by this lab's accounting, external maintenance requires two-plug weighted overlap A ≤ 3.4022 × 10⁻⁵ at k = 10 and A ≤ 5.7743 × 10⁻⁵ at k = 100 for b = 0. These limits fall to 3.1020 × 10⁻⁵ and 5.2648 × 10⁻⁵ for b = 30/340, with isolation and wave demand unreported.

**5 · Helium.** At the published operating point, by this lab's accounting, electric-only axial exhaust at either k requires 47.02 s of thermal residence even with every pitch open above the barrier, 10.18× our 5% allowance at full arrival. This is out of reach by this lab's accounting across the 256–1,024 cell refinements and the independent integral at full arrival with no added removal. At the published operating point, by this lab's accounting, our 5% ceiling at either k requires the unreported thermal arrival fraction h ≤ 0.09822 with axial escape alone or added helium removal ≥ 0.19540 s⁻¹ at full arrival, costing 6.401 × 10²¹ fuel ions/s per GW at equal transport.
