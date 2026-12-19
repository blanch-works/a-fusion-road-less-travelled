# Audit of the 0-D power balance for advanced fuels (T-132)

_The delegate's report as returned on 2026-12-08, kept verbatim as the proof behind the lab-record row. Fable 5.2 xhigh, audit of Opus's G-a build (T-130). Its numeric targets were reproduced by the builder in T-133 (`findings/zero_d_advanced_fuels.json`); where T-133 refines them (fixed-β minima, bracketing near existence edges) T-133 governs. See LAB_RECORD T-132, T-133._

---

**Start 22:12 · End 22:23**

## Verdict
The code is sound and the benchmarks hold, but two headline claims do not stand as written.
- **p-B11 "no breakeven with synchrotron" is an artefact** of holding T_e at 141 keV. Solved self-consistently, breakeven exists in three of the builder's four cases.
- **The D-fuel τ_E values are lower bounds.** They assume ash removed at once, no impurities, and "gain 1", which is zero net power.

The pulsed p-B11 cap is physical, with one small energy bug. I used no web lookups, and the workspace is unchanged.

## 1. Plant accounting: correct
- **[reasoned]** I re-derived the gain formula from P_H = P_L + P_rad − P_dep and P_out = A + η_L·P_L; it matches the code. Heating waste heat (1 − η_h) is not recovered and confinement power is zero, as in Ochs & Fisch Eq. 3.
- **[ran]** The generic model at the Ochs & Fisch base point with their efficiencies gives 11.77 s, against 11.72 s from the four-population solve and 11.8 s in the paper. The tests give 24 passed, 2 xfailed.
- **[ran]** Gain 1 in the best efficiency set has plasma Q of only 0.39–0.40. The 0.14 s and 0.23 s come from recirculating heating at η_L·η_h = 0.92 × 0.8, applied to all transport loss including electron heat.
- **[ran]** At 30% recirculation (G = 3.33), D-He3 needs 1.28 s (thermal set) or 0.94 s (best set). Stored-tritium D-D needs 1.73 s or 1.31 s. That is 60–80% of the ignition value.
- **[read]** The "20% charged escape" sensitivity is misattributed. It compares plant B against the plant A baseline. Against plant B's own rows (0.373, 0.573, 0.732 s), escape raises τ_E by 8–9%.

## 2. Synchrotron: form right, p-B11 verdict wrong
- **[reasoned]** The coefficient 4.14e-7 follows from Trubnikov's transparency 60·t^1.5/√p_a times thin emission 6.21e-17·B²·n_e·T_e; I reproduce it to 0.3%. **[read]** It matches Xie Eq. 4.9 exactly.
- **[ran]** The cap never binds: thin emission is 12–34 times higher at the p-B11 point.
- **[read]** Ochs 2022 (notes l.1345) says the fit was tested only at 20–50 keV. D fuels at 40–63 keV sit at the edge; p-B11 at 100–141 keV is extrapolation.
- **[reasoned]** B is the vacuum field. In a mirror the internal field is B√(1−β), which cuts P_S to 0.53× at β 0.4 and towards zero as β approaches 1. Profiles are not modelled.
- **[ran]** For D fuels at the headline point synchrotron is not decisive:

| Change | Effect on τ_E |
|---|---|
| Internal field | −3% to −8% |
| P_S doubled | +6% to +18% |
| P_S removed | −6% to −16% |

- **[ran]** At the frozen point, breakeven needs P_S/P_fus below 0.937; the builder's best case is 0.944, a 0.7% miss. I added P_S to the electron equation of the four-population model and re-optimised, iterating B to hold β:

| β | R_w | Builder | Self-consistent τ_E | Intermediate T_e (keV) |
|---|---|---|---|---|
| 1 | 0.99 | none | 18 s intermediate → 18.0 s (T-133 fixed β) | 118 |
| 1 | 0.95 | none | 33 s intermediate → 30.3 s (T-133 fixed β) | 108 |
| 0.4 | 0.99 | none | 61 s (25 s internal) intermediate → 49.5 s (23.5 s internal) (T-133 fixed β) | 103 |
| 0.4 | 0.95 | none | none on intermediate grid → none (76 s internal) (T-133 fixed β) | n/a |

- **[read]** Prior art for the qualitative point:
  - Ochs 2022 (notes l.1325–1400) gives this formula and its β scaling for p-B11.
  - Putvinski 2019 neglects synchrotron explicitly (l.273).
  - Nevins 1998 §7 treats only D-T and D-He3, compare-only, and rules out p-B11 on bremsstrahlung alone.
  - I found no self-consistent number in the papers I searched.

## 3. Pulsed p-B11: cap is physical
- **[ran]** One fill holds at most 2.55 times its initial thermal energy in fusion yield (1.55 times at 30 s, 61% burn-up). Bremsstrahlung over fusion energy rises from 1.11 to 1.65 by 30 s.
- **[reasoned]** "Ash builds" is the wrong reason. Turning boron into three alphas lowers Σ n·Z² from 26 to 12 per reaction. The loss is fuel depletion.
- **[ran]** Bug: `batch_gain` omits dW/dt from P_H. The ion count rises 15% in 30 s and that energy is credited at the dump for free. Corrected, 0.744 becomes 0.723, and the best-set peak 1.044 becomes 1.005 (intermediate, T-133 peak 1.007 at 18 s).
- **[read]** "At most 0.74" holds for the two η_th 0.4 sets only. The JSON has the best set at 1.00–1.01 with τ_E of 512–912 s.
- **[read]** Reheat is counted once; the short-burn limit 0.618 matches η_h·(η_rec + η_th·(1 − η_rec)) = 0.616.
- **[reasoned]** Temperatures and mix are frozen at the steady optimum and there is no refuelling.

## 4. Helium-catalysed D-D bookkeeping: correct, with two unmodelled assumptions
- **[reasoned]** Hand-computed neutron shares match the JSON: 8.08% stored, 12.65% discarded; Kesner has 7.9%. **[read]** The 7% in-flight burn is Kesner's value at 40 keV (notes l.282).
- **[reasoned]** Stored and discarded options assume zero thermal D-T burn. The thermal triton burn time is about 1.6 s against τ_E of 2.1–3.3 s, while He-3 (burn time about 25 s) must recycle about 12 times. That needs roughly 100-fold selectivity between two mass-3 species.
- **[reasoned]** The stored option is an asymptote. Tritium output is about 19 kg per GW-year of fusion, giving an equilibrium store of about 340 kg. Only 25% of the He-3 has come back after 5 years, so early life is the discarded case: 3.3 s, not 2.2 s.

## 5. Electron balance: equations right, T_e set by an assumption
- **[reasoned]** The NRL exchange coefficient re-derives to 4.87e-9 (code 4.8e-9). **[ran]** The relativistic factor is 1.015–1.08 over 40–141 keV, so it is minor.
- **[reasoned]** Hand check at the D-He3 gain-1 point: electron heating 24.6 + 4.5 MW/m³ against losses 7.7 + 3.2 + 18.3. Transport is 63% of electron loss, so T_e follows the assumed loss partition, not radiation.
- **[read]** Optimistic defaults: all heating to ions, and the lowest-τ root is picked. Conservative omission: nuclear elastic scattering.
- **[ran]** `optimise_Ti` can miss narrow solution windows. For stored-tritium D-D with ash at 5 τ_E and 0.5% oxygen it returns none, but 2.11 s exists at T_i 60 keV. Report "none" as "none found".

## 6. Nevins 1998: the model agrees
**[ran]** Under his assumptions (T_e = T_i, no synchrotron, full catalysis, alpha-only ash):

| Case | Model | Nevins |
|---|---|---|
| D-He3 clean | 6.70e22 at 68 keV, brems 23% | 6.7e22, 68 keV, 23% |
| Catalysed D-D clean | 1.11e23 at 55 keV (intermediate, T-133: 54 keV), brems 32% | 1.1e23, 54 keV, 33% |
| D-He3, his impurities, τ*He/τ_E = 5 | 2.41e23 at 76 keV, ash 11.9% | 2.4e23, 85 keV, 12% |
| Catalysed D-D, his impurities: ignition limit | τ*He/τ_E = 2.12 | 2.2 |

- His impurity mix is one species (Z 7.6, 0.858% of n_e) matching both Σ n·Z and Σ n·Z².
- Without impurities the limit is 4.0, so his 2.2 includes the impurity mix.
- The model's own ash also counts protons, which is harsher: 2.5–3 clean, 1–2 with impurities.

## 7. Choices that move τ_E by more than 20%
**[ran]** Headline point, self-consistent T_e, ignition / gain 1 / G 3.33, in seconds:

| Fuel | Clean | Ash 5 τ_E | Ash 5 τ_E + 0.5% O | Ash 10 τ_E + 0.5% O |
|---|---|---|---|---|
| D-He3 50:50 | 1.61 / 0.74 / 1.28 | none / 1.13 / 15.8 (T-133) | none / 1.41 / none | none |
| D-D, tritium stored | 2.15 / 1.04 / 1.73 | none / 1.52 / none | none / 2.02 (T-133, intermediate 2.1) / none | none |
| D-D, tritium burned | 2.78 / 1.22 / 2.14 | none / 1.85 / none | none / 2.85 / none (T-133, intermediate search empty) | none |

- The gain target (item 1) and the stored-tritium asymptote (item 4) are the other two.
- **[reasoned]** Power density at the headline point is 22–50 MW/m³, about 11–25 MW/m² through the wall at a = 1 m. A lower field raises τ_E roughly as 1/(βB²).

## Suggested fixes
1. Put P_S in the four-population electron equation and replace the p-B11 verdict with the table.
2. Add dW/dt to the batch heating.
3. Quote headlines at ash ≥ 1 τ_E and G ≥ 3 beside the clean gain-1 values.
4. Compare the escape sensitivity against plant B.
5. Refine the T_i grid near existence boundaries.

Scratch scripts used (`audit_pb_sync.py`, `audit_generic.py`, `audit_more.py`, `audit_solver.py`).
