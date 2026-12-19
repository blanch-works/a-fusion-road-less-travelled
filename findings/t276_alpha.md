# T-276 · Alpha energy kept in the central cell

**VERIFIED for the stated model (fixed Maxwellian background, axial loss only, no radial orbit loss, dilute alphas) · A 3.52 MeV alpha leaves 78.2 ± 0.2% of its birth energy in the central cell with the plug apart from the throat (part E), and 80.7 ± 0.2% with the two coincident.** The separated surface is 2.5 points lower. Only 57% of the alphas there slow all the way to 45 keV; the rest leave over the ends, 10.4% at birth and 32% later, at a mean of 1.25 MeV. Net heat to the electrons and ions is 77.4% (separated) and 79.8% (coincident) of the birth energy. Against the T-275 closure at the coincident T-274 fuel lifetimes (superseded for part E by T-277), the nominal-drain margins are positive and the upper-drain ones mostly negative. Electron route and helium exhaust energy decide the sign of the close cases. The Astra desk's [review](../notes/t276_review.md) found no defect and estimates P_H = 0.569 independently. The dilute assumption is strained: the fast-alpha pressure is 0.27 of the thermal pressure.

## Model

The calculation follows the Astra desk's [specification](../notes/t276_alpha_spec.md):

- A dilute test alpha in a fixed, uniform plasma: Maxwellian electrons, D and T at 30 keV and 5×10¹⁹ m⁻³, all Coulomb logarithms 20.
- The clock is τ★ = 0.0287 s.
- Collisions use the full three-bath operator in Itô form.
- The run stops at the first axial escape (birth included) or at the first fall to E ≤ 45 keV (thermal handoff, y ≤ 1.5).
- Six loss surfaces run on the same paths. With k the perpendicular and U_z² the parallel squared velocity in √(2T/m_α) units, and χ = 2eφ/T:

| Mask | Lost when | Role |
|---|---|---|
| (b) separated | U_z² − 4k ≥ 0 and U_z² + 0.7k ≥ χ, χ = 7.533 (113 kV), R_p = 0.3 | part E; scored forecast |
| (a) coincident | U_z² − 4k ≥ χ, χ = 7.533 | T-271 comparison; scored forecast |
| x5.25, R_p 0.3 | separated, χ = 10.5 (157.5 kV), R_p = 0.3 | repair candidate for T-280 |
| x6, R_p 0.3 | separated, χ = 12 (180 kV), R_p = 0.3 | repair candidate |
| x5.25, R_p 0.83 | separated, χ = 10.5, R_p = 0.83 | repair candidate |
| x6, R_p 0.83 | separated, χ = 12, R_p = 0.83 | repair candidate |

Sampling was 4×65,536 isotropic births at 3.52 MeV, in 32 matched groups of 8,192, run at 256, 512 and 1024 steps per τ★ on one paired Brownian grid. Two matched controls share the same directions and kicks: 3.50 MeV births at 1024, and thermally broadened births (pair centre of mass, Bosch–Hale weight) at 512 and 1024. Errors are a delete-one-group jackknife and carry all the pairing. Every survivor reached a stop well inside the 256 τ★ horizon.

## Headline: three levels, extrapolations and the §7 pick

The per-level SE is 0.0007 for f_g and f_heat and 0.0009–0.0010 for P_H. Because the levels share births, the differences between levels are known to 2×10⁻⁵ (f_g) and 1×10⁻⁴ (P_H).

| | 256 | 512 | 1024 | R₁₂ | R₂₃ | Pick (rule) |
|---|---:|---:|---:|---:|---:|---|
| **(b) f_g** | 0.7822 | 0.7818 | 0.7815 | 0.7810 | 0.7808 | **0.7815 ± 0.0022** finest |
| (b) f_heat | 0.7748 | 0.7745 | 0.7742 | 0.7737 | 0.7735 | 0.7742 ± 0.0022 finest |
| (b) P_H | 0.5764 | 0.5751 | 0.5741 | 0.5721 | 0.5716 | 0.5741 ± 0.0050 finest |
| **(a) f_g** | 0.8075 | 0.8071 | 0.8069 | 0.8063 | 0.8064 | **0.8069 ± 0.0020** finest |
| (a) f_heat | 0.7988 | 0.7985 | 0.7983 | 0.7977 | 0.7978 | 0.7983 ± 0.0019 finest |
| (a) P_H | 0.6782 | 0.6773 | 0.6767 | 0.6752 | 0.6753 | 0.6767 ± 0.0034 finest |
| (a) − (b), f_g | | | +0.0254 | | +0.0256 | **+0.0254 ± 0.0007** |
| (a) − (b), P_H | | | +0.1026 | | +0.1037 | +0.1026 ± 0.0028 |

The ± is the §7 allowance: 2.04 SE plus the resolution term [|f₃ − f₂| + 2.04 SE(f₃ − f₂)]/(√2 − 1). The rule picked the finest level for every quantity on every mask. Allowances run from 0.0019 to 0.0050; the largest is P_H on (b), at 0.00496. The step-size trend is small and of one sign, with |D₁₂₃| ≤ 2.1×10⁻⁴.

Where the energy goes, separated (b) / coincident (a), as fractions of birth energy:

| | (b) | (a) |
|---|---:|---:|
| Prompt loss at birth | 10.45% | 9.74% |
| Later fast exits | 11.40% (32.1% of alphas, mean 1248 keV) | 9.57% (22.6%, mean 1491 keV) |
| Thermal helium inventory, 45 keV × P_H | 0.73% | 0.87% |
| Net heat to e, D, T | 77.42% | 79.83% |

## Repair masks (deposition numbers for T-280)

| Mask | f_g | f_heat | P_H | f_g − f_g(b) | P_H − P_H(b) |
|---|---:|---:|---:|---:|---:|
| x5.25, R_p 0.3 | 0.7846 ± 0.0022 | 0.7768 ± 0.0021 | 0.6160 ± 0.0039 | +0.0031 ± 0.0001 | +0.0419 ± 0.0019 |
| x6, R_p 0.3 | 0.7861 ± 0.0022 | 0.7781 ± 0.0021 | 0.6318 ± 0.0036 | +0.0046 ± 0.0002 | +0.0577 ± 0.0022 |
| x5.25, R_p 0.83 | 0.7856 ± 0.0022 | 0.7776 ± 0.0021 | 0.6263 ± 0.0038 | +0.0041 ± 0.0001 | +0.0522 ± 0.0020 |
| x6, R_p 0.83 | 0.7873 ± 0.0021 | 0.7791 ± 0.0021 | 0.6428 ± 0.0034 | +0.0058 ± 0.0002 | +0.0687 ± 0.0022 |

All values are at 1024 (picked by the rule); the ± on a difference is its own allowance. Prompt loss is the same for all four as for (b): 10.56% analytic, 10.45% sampled. At 3.52 MeV the throat, not the plug, sets it. A higher plug therefore buys only 0.3–0.6 points of f_g, but 4–7 points of P_H. The transferred 3.50 MeV and thermal-source values for every mask are in the [JSON](t276_alpha.json) under `masks.<name>.selected`.

## Controls

- **3.50 MeV, matched, at 1024.** f_g is lower by 0.030 ± 0.002 points on (b) and 0.017 ± 0.002 on (a); the transferred f_g is 0.7812 (b) and 0.8067 (a). P_H is unchanged within 2×10⁻⁴.
- **Thermally broadened births.** The source passes its checks: mean K 44.98 ± 0.08 against 45 keV, E_r 68.70 ± 0.07 against 68.74, E₀ 3569.1 ± 1.0 against 3569.7, Var E₀ 169,552 ± 482 against 170,520 keV² (2.0σ), ⟨μ⟩ at 0.4σ and ⟨μ²⟩ at 2.0σ, the kinetic identity to 4×10⁻¹² keV, and the prompt residuals at about 2σ, each inside its tolerance.
  - The paired change of f_g is +0.097 ± 0.012 points (b) and +0.083 ± 0.011 (a), the same at 512 and 1024 to 6×10⁻⁵. The 95% bound, 0.13 points, is far below 1% of f_g, so broadening changes the normalised fraction negligibly.
  - In energy it adds 41.8 ± 0.8 keV per birth retained (b), out of the 49.7 keV mean thermal increment.
  - Resolved per birth: R_g 2792.8 ± 9.7 keV, net heat 2767.0 ± 9.9 keV, P_H 0.5738 (b); 2882.9, 2852.4, 0.6766 (a).

## Heat split (endpoint estimator, 1024)

| Of birth energy | e | D | T | Shares of the net heat |
|---|---:|---:|---:|---|
| (b) | 49.80% | 16.43% | 11.19% | 64.3 / 21.2 / 14.5% |
| (a) | 50.74% | 17.29% | 11.80% | 63.6 / 21.7 / 14.8% |
| No escape, Stix to 45 keV | 60.9% | 22.7% | 15.1% | 61.7 / 23.0 / 15.3% |

Losing fast alphas mostly removes the low-energy, ion-heating end of the slowing, so the electron share rises. The device pre-step rate integrals agree with the endpoint estimator to 2×10⁻⁴ of birth energy (0.02 points) at every level, and the D and T differences shrink with the step. These splits are ensemble means of a stopped martingale, not per-particle heat.

## Budget against the T-275 closure (T-274 lifetimes 0.79/0.76, local electrons 1.5T, margins after 40 MW in MW)

P_base is the T-275 margin with the alpha heating, the burn debit and the ash heat taken out, so a margin is P_base + D·(retained keV − pair keV − P_H × helium exit keV) with D = 0.1705 MW per keV per birth. φ is T-275's share of the ash charge carried out over the ends (0 local, 1 all at the ends). P_base is recovered from `t275_closure.closure` and agrees with a direct line sum to 2×10⁻¹³ MW. The archived T-275 70% rows are reproduced exactly. "Repro" is unchanged T-275 with deposition = f_g(3500). "Mono 3520" is the corrected mono proxy, helium leaving at 45 or 256 keV per thermal alpha. "Thermal" is the resolved thermal source. Its two forms (retained-energy form and heat-channel form) agree to 6×10⁻¹² MW. The ± is the scoring allowance (2.04 SE plus resolution).

| Drain, φ, surface | P_base | Repro | Mono 3520, 45 | Mono 3520, 256 | Thermal, 45 | Thermal, 256 |
|---|---:|---:|---:|---:|---:|---:|
| nominal, φ 0, (b) | −382.9 | +59.2 ± 1.4 | +68.9 ± 1.4 | +48.2 ± 1.6 | +69.4 ± 1.7 | +48.7 ± 1.9 |
| nominal, φ 1, (b) | −437.1 | +5.0 ± 1.4 | +14.7 ± 1.4 | **−6.0 ± 1.6** | +15.2 ± 1.7 | **−5.5 ± 1.9** |
| upper, φ 0, (b) | −462.1 | −20.1 ± 1.4 | −10.3 ± 1.4 | −31.0 ± 1.6 | −9.8 ± 1.7 | −30.5 ± 1.9 |
| upper, φ 1, (b) | −515.1 | −73.0 ± 1.4 | −63.3 ± 1.4 | −84.0 ± 1.6 | −62.8 ± 1.7 | −83.4 ± 1.9 |
| nominal, φ 0, (a) | −382.9 | +74.5 ± 1.2 | +83.5 ± 1.2 | +59.2 ± 1.3 | +83.9 ± 1.5 | +59.6 ± 1.7 |
| nominal, φ 1, (a) | −437.1 | +20.3 ± 1.2 | +29.3 ± 1.2 | +5.0 ± 1.3 | +29.7 ± 1.5 | +5.4 ± 1.7 |
| upper, φ 0, (a) | −462.1 | −4.7 ± 1.2 | +4.3 ± 1.2 | −20.0 ± 1.3 | +4.7 ± 1.5 | −19.6 ± 1.7 |
| upper, φ 1, (a) | −515.1 | −57.7 ± 1.2 | −48.7 ± 1.2 | −73.0 ± 1.3 | −48.2 ± 1.5 | −72.6 ± 1.7 |

On the separated surface, the nominal φ = 1 case changes sign with the helium exit energy. It holds +15 MW if thermal helium leaves at 45 keV and loses 6 MW if it leaves over the plug at 256 keV. The break-even P_H for a 256 keV exit is 0.44, against the measured 0.574. The upper drain is negative in every form for (b). Per the chair's instruction, the T-277 separated-lifetime rows at 113 kV are skipped, because that point is rejected.

## Free diagnostics

- **Edge exclusion (§8.2, hard edge at a = 1.644 m, uniform guiding centres).**
  - At 5 T, as in the spec, the excluded weight is 5.10% of births, or 30.6 MW of birth energy. Weighted f_g falls to 0.7375 (b) and 0.7616 (a), 4.4 and 4.5 points.
  - At the part E central field of 10 T it is 2.57%, or 15.4 MW, and 2.2 points.
- **Residence and fast inventory (§8.3).**
  - Mean time to the first stop is 1.76 s (b) and 1.83 s (a). Quartiles for (b) are 1.46, 2.06 and 2.35 s, and the 95th percentile is 2.73 s.
  - ⟨∫E dt⟩ is 2955 keV·s (b) and 3012 (a), a time-weighted mean of 1.68 MeV.
  - With a = 0.008351 s⁻¹ this gives n_fast/n = 0.0147 and **p_fast/(p_e + p_fuel) = 0.27** (b), 0.0153 and 0.28 (a).
  - A fast-alpha pressure of about a quarter of the thermal pressure strains the dilute, fixed-background assumption of this test and of the budget's β.

## Consequences (from the Astra desk review)

These figures are the desk's hand arithmetic on the T-276 results in [the review](../notes/t276_review.md) §4–5. They are copied here with their conditions and were not recomputed by execution.

- **Fast-alpha pressure.**
  - At n = 5×10¹⁹ m⁻³ and 30 keV, the thermal pressure is 0.48065 MPa. The fast alphas on the separated surface add p_fast ≈ 0.1318 MPa (**132 kPa**, a 27% correction).
  - At 3 GW and V ≈ 2548 m³, the fast kinetic inventory is **≈ 504 MJ**, against 1,837 MJ in both thermal species. This stock is already supplied by fusion; it is not an extra steady loss.
  - With the T-249 density and the in-plasma field b of `t246_field.py`, β_pl rises:
    - at 5 T from **4.83% to 6.16%**;
    - at the part E field of 10 T from 1.208% to 1.539%.
  - The fast pressure tensor is unchecked. The fully transverse ceiling would put β_pl near 6.82% at 5 T.
- **Electrons and radiation.** Holding the fuel density fixed and adding the neutralising electrons:
  - n_e/n ≈ 1.02942, about **2.9% more electrons**, and Z_eff ≈ 1.02858.
  - The extra thermal electron pressure is 7.07 kPa.
  - The bremsstrahlung proxy multiplier is about 1.087 on T-249's 21.92 MW, ≈ **+1.9 MW**.
  - Holding n_e fixed instead displaces fuel. That case is not additive to this one.
- **Helium ledger, separated surface (b).** Mono 3520 keV, 600 MW incident alpha power, D = 0.1704545 MW per keV per birth:

  | Line | MW |
  |---|---:|
  | Prompt exit | **62.68** |
  | Later fast exit | **68.40** |
  | Gross retained | 468.93 |
  | Handoff stock entering the thermal bath | 4.40 |
  | Heat to e + D + T | **464.52** |

  - Exhausting the thermal helium costs **4.40 MW at 45 keV or 25.05 MW at 256 keV**, against gross retention.
  - The 1248 keV mean of the late exits already includes the 226 keV climb. Charging it again would double count 16.41 MW.
- **Charge.**
  - Of the **340.91 A** of helium charge, fast exits carry **≈ 145.2 A** (35.6 A prompt, 109.6 A later) and the thermal cohort ≈ 195.7 A.
  - Every fusion still leaves two electron charges to exhaust. Replacing 2a by 2aP_H in the electron solve would drop those 145 A and falsely credit about 29 MW at the T-275 all-end cost.
## Forecasts

| Item | Forecast | Measured | |
|---|---|---|---|
| Fable, f_g coincident | 83 ± 4% | 80.7% | HIT |
| Fable, f_g separated | 81 ± 4% | 78.2% | HIT |
| Fable, separated lower by 1–3 points | 1 to 3 | 2.54 | HIT |
| Fable, P_H separated | 0.74 ± 0.06 | 0.574 | MISS |
| Astra, f_g coincident | 82 ± 3% | 80.7% | HIT |
| Astra, f_g separated | 80 ± 3% | 78.2% | HIT |

## Gates (all passed before production)

- **RNG and coefficients.**
  - Philox known answer.
  - Collision coefficients match an independent quadrature route to 9×10⁻¹⁶ relative, including both sides of the series switch.
  - GPU table interpolation is within 2×10⁻⁷ of the analytic values.
  - F_j agrees with direct quadrature to 1×10⁻⁸ in y and sums to y within 2×10⁻¹².
- **Stix checks.**
  - t_s = 3.260 s and E_c = 985.0 keV, within 0.03% and 0.2% of the IPP normalisations.
  - The closed forms match direct integration to 10⁻⁶.
  - No-escape fractions to 45 keV are 60.9 / 22.7 / 15.1% (e/D/T) with 1.28% inventory.
  - The kernel run is within 3.6% of the Stix time and 0.25 points of each Stix fraction.
- **Mask predicates.** 40 deterministic cases, on the host and the device, for all six masks; a throat-equality case; and a random velocity sample with no host–device mismatch off rounding ties and no nesting violation.
- **Closed Maxwellian.** 131,072 paths over 4 τ★ at 1/512: ⟨y⟩ = 1.4990 and ⟨y²⟩ = 3.7406, both inside their limits.
- **One-step kicks.** At u = 0, √1.5, 10.83 and a tilted birth state, mean and covariance in the velocity frame are within limits; the antithetic average matches the drift to 6×10⁻⁷.
- **No-escape slowing (65,536 births).** Mean stop time 79.96 τ★ against the exact 79.99 (−0.03%, SE 0.05%); rate-integrated bath heats within 0.06 points of exact; the 3475 keV total is exact.
- **Unit checks.**
  - Counts close; nothing unresolved; zero nesting violations among all six masks.
  - The smallest plug residual at an escape is 0.
  - Heat closure holds to 7×10⁻¹⁴; maximum speed u = 13.8 against the table edge at 20.
  - Prompt fractions are within tolerance: (b) 10.45% against 10.56%, (a) 9.74% against 9.84%, and the difference 0.708 against 0.715 points. This is about 1.8σ low on the shared direction sample.
- **Checks added after the review.**
  - Hit records are bitwise identical for launches of 128 and 127 steps, at 256 and 1024 per τ★ on 8,192 common births. This covers status, first-hit step, raw stop y, plug residual, fatal flags and maximum speed. FP64 heat snapshots regroup FP32 partial sums by launch and are not required to match.
  - The scorer now refuses to write the JSON, and leaves an earlier result untouched, if any final check fails: preflight gates, unit, prompt, thermal source or budget checks. An unresolved ladder pick is listed, not refused.
  - A rescore with this release gate changed only the new release block and the scorer hash.

## Choices made where the spec left room, and what is not checked

- The rate-integral heat control ran on every birth, not on a 16,384 subset. The GPU cost was negligible.
- The one-step kick gate used h = 1/256, which sums four fine normals and so exercises the pairing.
- The equality case uses χ = 1 with exactly representable numbers, because 7.533 cannot be hit exactly in FP32. Points 10⁻⁴ either side of χ are also tested.
- The edge screen is reported at 5 T (spec) and at 10 T (the part E central field, `check_stage3a_door.py` B0 = 10).
- The 3.50 MeV and thermal values are transferred as the selected 3.52 value plus the paired difference at 1024. For the thermal source, the change of that difference between 512 and 1024 is added to its allowance.
- Only the T-274 chair pair (0.79/0.76) is used for lifetimes. No electron-log sensitivity was run (as instructed).
- Not checked:
  - Any radial transport, orbit loss or finite transit time.
  - A depleted or non-Maxwellian background.
  - Alpha–alpha collisions and the fast-pressure feedback.

## Cost and records

GPU time was about 30 s for the 24 production units, plus about 7 s for the gates (host checks included) and 4 s for the pilot, all through the launcher at idle priority. The pilot units from an earlier code version (before the thermal source) were moved to `logs/t276_superseded/`, not overwritten. [Generator](../scripts/t276_alpha.py) · [scorer](../scripts/t276_score.py) · [tests](../tests/test_t276_alpha.py) · [data](t276_alpha.json). Units and gates are in `logs/t276/`. The JSON, gates and units are archived with SHA-256 readback.
