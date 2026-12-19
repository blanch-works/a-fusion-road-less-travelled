# T-316 · Can helium reach a cheap enough extraction radius on the rotating line?

**Status: all gates pass; the conclusions hold only within the stated model.** This is a GPU path Monte Carlo of [notes/t310_options.md](../notes/t310_options.md) §6.2, scored as the favourable torque case: zero viscosity and charge exchange, corotating exits costing 2K/b, and a perfect helium sink at b_a. The real-collector rescoring follows the [T-317 audit](../notes/t317_rotor_audit.md) §5 and §7 priority 1. Data: [t316_rotor_ash.json](t316_rotor_ash.json). Script: [`scripts/t316_rotor_ash.py`](../scripts/t316_rotor_ash.py).

## Plain words

- **The T-313 rulers hold.** Measured helium lifetimes at b_a 1.25–2.0 are 0.95–1.13 times the T-313 rulers (ladder fits, 0.4–8% SE).
  - Measured D lifetimes at the neck are 0.89–1.30 times the ruler, out to x_D 7.
  - T at the neck is 1.06–1.48 times the ruler where hits allow a fit; elsewhere only a lower bound exists.
  - Electrons at T_e (the two-temperature bath) move the helium crossing rate by no more than the statistical scatter. With and without electrons, on the same row, the lifetimes agree within 0–13% at 1–13% SE.
- **With a perfect helium filter, the rotor stays provisional, as in T-313.**
  - The minimum favourable torque power is **126 MW** (K_D 220, T_e 24, b_a 2.0, P_H 0.6).
  - With fuel held to 78 s or more it is **146 MW** (K_D 260, T_e 24, b_a 1.75, P_H 0.6).
  - At K_D 220 the effective D lifetime is 36 s (T_e 24) and 47.5 s (T_e 21.6), so neither K_D 220 row meets the 78 s floor.
  - Stop rule: an accessible b_a exists at every setting and every minimum is below 260 MW, so **no park; provisional**.
- **A real collector kills it.** A non-selective solid face at the ash radius takes D on first hit:
  - 5.0–10.2 kA of D and 0.34–1.04 kA of T at the cheapest ash-accessible b_a of each row;
  - **1,563–5,024 MW** (lower estimates 1.5–4.9 GW) of favourable torque power;
  - the lower power exceeds 300 MW absolute in every row, and the measured lifetimes prove it rather than bound it.
  - To stay under 260 MW the collector must refuse 90–98% of the extra D and T it would otherwise take (power-only rule), and 98.5–99.8% where the 78 s rule can be met at all.
  - By the audit's stop rule **the ordinary collector is dropped**. The rotor needs a named ash filter with that fuel rejection.
- **The electron line is not closed.** At the neck x_e = V/T_e is 4.0–7.8.
  - Through the throat alone the Cohen times T-305 estimate lets out 30–180 times the electron current the ion losses need, so an extra end drop is required.
  - The zero-bias two-face control (T-305's 3 T two-face mask, which does match) needs x ≈ 10.0–12.5, or 223–299 kV. That lies beyond T-305's measured x 7–9, so it is extrapolated.
  - The rotor's own mask (throat face carrying V/T_e) matches no T-305 mask. **Every row needs a fresh electron solve.**

## Model

- **Paths.** Each family runs 8 × 65,536 paths for 32 own τ₀ at 256, 512 and 1024 steps per τ₀.
  - The kernel is T-279's `advance` line for line. It equals `t279_paths.sample` bit for bit on the GPU: 65,536 paths, 1745 hits, identical hit steps and final velocities.
  - Six nested coincident masks u² ≥ x_s(b) + b k at b = 1.25, 1.5, 1.75, 2, 2.5 and 8.33 share common noise. x_s is taken from T-313 with 5% ash.
  - The envelope x_s(b) ≤ x_s(b_a) for b ≤ b_a holds for every family. Zero nesting violations in 1248 units.
- **Helium (He²⁺).** It uses the T-297 two-temperature table (D and T at 30 keV, electrons at T_e) with no 45 keV handoff. Births come from the exact stationary speed density with isotropic pitch. The clock is τ★ = 0.02870 s (T-313's τ₀ for helium is within 0.02%).
- **Fuel.** D and T use the T-271 tables with a D/T background and no electron terms; the neglected electron corrections are flagged. Births are Maxwellian, as in T-279.
- **Settings and shells.**
  - Inner K_D 220/260/320 keV at T_e 24, and 220/260 at T_e 21.6.
  - The inner, middle and outer of T-313's 16 equal-area shells (indices 0, 8, 15).
  - ln(measured/ruler) is interpolated linearly in r² onto all 16 shells and applied to the T-313 ruler. Where no ruler exists (fuel at b_a < 8.33), ln τ itself is interpolated.
  - Predicting the middle shell from the inner and outer shells misses by 0.3–13% for helium at b_a ≤ 2.5.
- **Lifetimes.** The T-274 ladder: 16–32 τ₀ window, a + b√Δt fit, batch jackknife.
  - 2048 steps per τ₀ were added on the nine families whose lifetime sat within 10% of the 5% ash line or the 78 s line: K_D 220/24 helium (three shells), and K_D 260/24 helium and D (six).
  - Rows with fewer than 100 hits per level in the window get a one-sided 95% upper rate from the 8–32 τ₀ exposure, which gives a lower lifetime bound.
  - Rows that empty before 32 τ₀ (D at b_a 1.25) use the decay rate of the latest window that still ends with ≥1000 alive.
- **Torque.** As T-313: neutrons at birth; thermal helium at b_a; fast alphas and fuel at the neck. The ash inventory is 0.00835 P_H ⟨τ_He⟩ ≤ 0.05 n₀.
- **Active GPU time.** 156 s, against the trial projection of 187 s and the 30-minute cap. No frozen time.

## Gates

| Gate | Result |
|---|---|
| Zero-depth cone 1 − √(1 − 1/b), both samplers, 6 b each | 12 comparisons, none beyond 3 SE (smallest p 0.23): pass |
| Analytic birth fraction at finite x, every family and mask | 277 comparisons; 2 beyond 3 SE (k260/24 middle D at 8.33, p 0.0025; k220/21.6 outer T at b 1.25, p 0.0014); 0.75 expected by chance; family-wise min p × N = 0.40: pass |
| Closed He moments, all baths at T_i | 2nd 1.4932 / 1.5058, 4th 3.705 / 3.783 at 256 / 1024 (limits 1.5 ± 0.03, 3.75 ± 0.17): pass |
| Two-temperature stationary density, closed, 8 τ★ | T_e 24: mean y 1.4751 ± 0.0035 at 1024 against exact 1.4854 (2.9 SE); T_e 21.6: 1.4738 ± 0.0053 against 1.4764; y² within 4 SE; grid density equals the exact mean to 10⁻⁸: pass |
| T-286 fuel regression (x 6, R_T 5, R_p 0.3, D, 24 batches) | 1126.9 ± 17.7 τ₀ against 1149.7 (−2.0%, tolerance 3%): pass |
| Classwise particle and energy sums | 1248 units, every path in exactly one class per mask, energy class sums exact: pass |
| Boundary convergence (deciding rows) | Window change ≤ 3.8%, refinement change (2048 level against the fit) ≤ 4.4%, both under 5%: pass. This gate failed on the first in-run score, before 2048 was added. |

**Checks.** The electron-free helium row (K_D 320, T_e 24, middle shell) against T-313's finite-volume ruler, which uses the same tensor: ratios 1.01, 0.97, 0.96, 0.84 ± 0.05, 1.07 at b_a 1.25–2.5. The b_a 2 point is 3 SE low; the rest agree within their errors.

## Measured against ruler

| Mask | Rows (ladder) | Ratio range | x range |
|---|---|---|---|
| He at b_a 1.25 | 15 | 0.96–1.01 | 1.3–2.8 |
| He at b_a 1.5 | 15 | 0.97–1.02 | 2.3–4.9 |
| He at b_a 1.75 | 15 | 0.97–1.05 | 3.0–6.5 |
| He at b_a 2.0 | 15 | 0.95–1.13 | 3.5–7.6 |
| He at b_a 2.5 | 14 (+1 bound) | 0.93–1.28 | 4.3–8.0 |
| He at 8.33 | 5 (+10 bounds) | 1.02–1.27 | 6.5–8.3 |
| D at 8.33 | 15 | 0.89–1.30 | 3.3–7.1 |
| T at 8.33 | 6 (+9 bounds) | 1.06–1.48 | 6.6–8.2 |

The ratios scatter more at x above 7, where SE is 8–23%. A lower-bound row's ratio is only a floor. The full per-shell table is in the JSON under `settings[].ratios`.

## Torque, ash and fuel by setting (favourable case, perfect helium filter)

| K_D / T_e | τ_D eff (s) | I_D (A) | Accessible b_a (P_H .6 / .75 / 1) | Minimum MW (b_a, P_H) | With 78 s fuel |
|---|---|---|---|---|---|
| 220 / 24 | 36.2 | 282 | ≤2.0 / ≤1.75 / ≤1.75 | **126.4** (2.0, .6) | none (D 36 s) |
| 260 / 24 | 84.1 | 121 | ≤1.75 / ≤1.5 / ≤1.5 | **146.5** (1.75, .6) | **146.5** |
| 320 / 24 | 310.9 | 32.8 | ≤1.5 / ≤1.5 / 1.25 | **187.4** (1.5, .6) | **187.4** |
| 220 / 21.6 | 47.5 | 215 | ≤1.75 at every P_H | **129.9** (1.75, .6) | none (D 47.5 s) |
| 260 / 21.6 | 116.0 | 88.0 | ≤1.5 at every P_H | **156.3** (1.5, .6) | **156.3** |

- **Lifetimes.** T lifetimes at the neck are lower bounds of 2,500–70,000 s. The thermal helium lifetime at the minimising point is 3.2–9.3 s.
- **Exit energies.** The mean excess over the barrier at exit is 0.83–0.89 T_i for every species and mask, so a corotating thermal exit carries about 25 keV of random energy.
- **Levers.** At 2× and 4× the fuel lever arm the same points cost 143–190 and 170–196 MW.
- **Currents in each row.** Diverted helium charge at the absorber is 2 P_H × 170.45 A, i.e. 205–341 A.
- **Pooled selectivity diagnostic.** `fuel_reaching_A` in the torque rows pools D and T. Use the per-species table below.

## Real collector (T-317 audit, priority 1)

**Model.** A non-selective solid face at b_a absorbs every ion on first hit. D and T currents to the face are rebuilt separately from the three sampled shells with the same interpolation.
- The masks are nested, so every neck loss crosses b_a first. The face therefore replaces the neck: the neck current is the overlap and is subtracted, and fast alphas leaving axially also land on the face.
- The optimistic fractional-diversion case lets the face take a fraction f of the extra first-hit fuel current (face minus neck), with the same f for D and T. Neck losses are unchanged.
- The lower power raises every lifetime by 2 SE.
- Identities hold in every row:
  - the face current is at least the neck current for each species;
  - neck plus extra equals the face current;
  - the full-face torque equals selective torque − neck fuel − neck fast He + face fuel + face fast He;
  - the ordered kinetic flux times 2 equals the torque power.
- None of the deciding currents rests on a bound.

| K_D / T_e | b_a, P_H (cheapest ash-accessible) | D to face (A) | T to face (A) | Non-selective MW (lower) | Fuel must be refused, power only | …with 78 s fuel |
|---|---|---|---|---|---|---|
| 220 / 24 | 2.0, .6 | 5,019 | 335 | 1,563 (1,536) | 90.1% | impossible (D neck 282 A > 131 A) |
| 260 / 24 | 1.75, .6 | 5,233 | 340 | 2,180 (2,154) | 94.2% | 99.81% |
| 320 / 24 | 1.5, .6 | 6,594 | 464 | 3,898 (3,820) | 98.0% | 98.5% |
| 220 / 21.6 | 1.75, .6 | 7,299 | 655 | 2,602 (2,539) | 94.6% | impossible (D neck 215 A > 131 A) |
| 260 / 21.6 | 1.5, .6 | 10,248 | 1,042 | 5,024 (4,913) | 97.8% | 99.58% |

- **Fraction allowed.** The fraction the face may take is 1 minus the table entry, a share of the extra first-hit D + T current. At K_D 260 / T_e 24 that is about 316 A on power alone and about 10 A of D under the 78 s rule. The audit's hand values were 315 A and "≲0.4%".
- **Smaller b_a.** At b_a 1.25 the face takes 26–51 kA of D (20–28 GW), so the refusal needed rises to 99.6–99.9%.
- **Energy at the face (K_D 260 / T_e 24).** D carries about 125 MW of random energy and 915 MW of ordered rotation energy to the face; the ordered part is half the torque power.
- **Stop rule, as the audit writes it.** In every row the favourable lower power exceeds 260 MW with reserve and 300 MW absolute, at measured (not bounded) currents. **The ordinary collector is dropped.** The surviving option is a named ash filter that refuses ≥90–98% of the fuel reaching it (≥98.5–99.8% to keep 78 s fuel). That filter also has to keep its own fuel and helium torque within the 260 MW room.

## Electron line

- **Required current.** Electrons must leave through the throat at Γ_e = Γ_D + Γ_T + 2Γ_He,fast: 33–423 A over the rows and P_H values.
- **Diverted current.** The thermal helium charge, 2 P_H I_pair = 205–341 A, is booked as diverted electron current at the absorber.
- **Throat alone.** The coincident face at R 8.33 with x_e = V/T_e = 4.0–7.8 over the shells, Cohen time × T-305's coincident F (fitted at R_T 5, a mask mismatch), lets out 4.9–42 kA. That is 29–177 times the requirement. The Maxwellian closure therefore needs a further end drop; the potential is not closed by quasineutrality alone.
- **Zero-bias two-face control.** This is T-305 part B's 3 T two-face mask, R_T 25/3 and r_W 0.25/3, which matches. It needs x = 10.0–12.5 (223–299 kV) to bring the electron current down to the requirement. That is above T-305's measured x 7–9, so the value is extrapolated.
- **Status.** The rotor's mask carries the throat potential and a wall face, and no T-305 mask has both. Every row needs a fresh electron solve. No electron credit is taken in the torque.

## Forecast (D45)

| Forecast | Measured | Score |
|---|---|---|
| Astra: largest b_a holding 5% thermal He at K_D 320 / T_e 24 / P_H .75 is 1.5 (1.3–1.9) | 1.5 | HIT |
| Chair: He lifetimes at b_a 1.5–2.0 within 0.7–1.4 of the ruler | 0.95–1.13 | HIT |
| Chair: minimum favourable torque with ≥78 s fuel 140–200 MW | 146.5 MW | HIT |
| Breaks if the T-271 ruler fails at R 8.33 and x > 6, or the two-temperature bath moves the He crossing rate by more than the ladder | Ruler within 0.89–1.48 at R 8.33 to x 8.2, with bounds beyond; electron effect within the ladder scatter | Not met |

## Limits

- **Favourable case only.** Viscosity, charge exchange, leakage, radial transport, finite alpha orbits and pickup ions are all omitted.
- **Fuel physics.** The fuel tables omit electron drag and diffusion.
- **Potential.** The potential uses the upstream Maxwellian closure with 5% ash and fixed fuel. The electron solve above shows that closure is not self-consistent at the throat.
- **Helium sink.** The helium sink is a perfect absorbing face at b_a. The [T-317 audit](../notes/t317_rotor_audit.md) lists what a real one adds.
- **Collector definitions.** First-hit currents are replenishment currents for a perfect absorber; they are not crossing counts for a partial filter.
