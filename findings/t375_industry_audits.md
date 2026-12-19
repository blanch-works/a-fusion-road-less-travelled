# T-375 · Six cheap industry audits

**Headline.** The six audits check the published arithmetic and whether each paper addresses one item. None of them is a verdict on a company. Pacific Fusion's two demonstration-shot numbers stand, with their assumptions. The other five are narrow statements about what the lab's tools give from each paper's printed inputs. An independent reading ([notes/t375_fairness_check.md](../notes/t375_fairness_check.md)) set the wording.

## In plain words

- **Realta (tandem mirror, corrected design point).** Fusion makes helium, and helium left in the plasma dilutes the fuel. The lab keeps ash under 5% of the fuel. At the corrected design point that allows an average thermal helium stay of 4.68 s if every alpha thermalises. That 5% cap is the lab's, not the paper's. Our axial-only model gives thermal helium a stay of 7.10 s or 12.42 s, depending on which of two assumed field placements is used. Both exceed that allowance. The model has no radial or driven exhaust, which could cover some or all of the gap. The paper recognises that alphas accumulate and proposes drift pumping, without sizing it.
- **Pacific Fusion (pulsed magnetic implosion).** The paper's two simulated demonstration shots store 80 MJ and yield 109 MJ and 380 MJ. These assumptions are the lab's, not the paper's: 40% conversion to electricity, no blanket gain, ideal recharging of the bank, nothing recovered from the shot. On them the shots leave −36.4 MJ and +72 MJ of electricity per shot before any other loads. The paper's separate 65 MA scaling (816 MJ, gain ≳ 7) gives no stored energy, so no plant balance follows from it.
- **Novatron (mirror with hot-electron plugs).** The paper's confinement and temperature examples reproduce. Meeting its Q ≥ 30 aim leaves 33.3 MW of heating per GW of fusion for everything. The actual plug and wave demand remains open. The [electric examples](t388_hot_electron_tandem.md#L102) bound the weighted electron overlap for external heating.
- **FuZE (Fusion Z-pinch Experiment).** The paper's printed density law and dimensions go into its Eq. 1, which we evaluate at one temperature over the full 50 cm column, integrating radius from zero to infinity. From the count uncertainty this gives 0.63–0.70 keV, below the printed ion temperature of 1.1–1.3 keV. The paper gives no radial integration limit or temperature profile. A small hot region, or a different joint history of density and temperature over the neutron plateau, could account for the difference.
- **TAE (beam-driven FRC).** The paper relates peak stored energy to injected neutral beam power (figure 4). At 13 kJ under the quoted ceiling of about 20 MW, stored energy over power is at least about 0.65 ms. That is a lower scale, not a confinement time. Pairing each bin of figure 8 with an absolute absorbed power is blocked on input, because the figure is normalised.
- **General Fusion (piston-compressed plasma).** The final-to-initial electron temperature ratios from Table 2 are 57% (LMC-9) and 68% (LMC-11) of our ideal compression ratios. We calculate the latter from nearby core-density measurements, whose sampling and timing do not match the temperature data.

## Method

Every input carries paper, page and table or equation (`scripts/t375_industry_audits.py`, listed per audit in the JSON). Where the paper prints a derived number, the audit reproduces it in the authors' convention first. TAE prints none, so only a nominal comparison is made there. Then the lab check runs, and the result is stated against the paper's own claim with the one assumption that would flip it.

## Results

| Audit | Control (printed → ours) | Lab check and result | Assumption that would flip it | Status |
|---|---|---|---|---|
| Realta | Q 7.0 → 7.03 (P_fus/(2P_NBI+P_RF), corrigendum table 1, p. 3); plug step 70 → 69.07 kV (Eq. 3.4 with table averages) | Lab axial-only, trace, ion-only helium estimate in two assumed vacuum field placements (R_p 4.01 or 15.43), helium clock 0.04665 s, χ_He 3.33, meshes 1–2 extrapolated: 7.10 s and 12.42 s (mesh shifts 0.8% / 5.3%), against the lab's 4.68 s thermal allowance if every alpha thermalises. The thermal-only cap permits arrival fractions up to 0.659 / 0.377. If every birth is retained to handoff, fast helium (3.40 s to slow) leaves 1.29 s | radial or driven exhaust (absent from the model, not sized in the paper), or fewer alphas reaching the thermal population | done |
| Pacific Fusion | facility gain 1.36 / 4.75 → 1.3625 / 4.75 (yield / 80 MJ stored, AMPS table 1, p. 15) | 0.4 M Y − (1 − r) 80 MJ / η_charger at the lab's 40%, M = 1, ideal recharge, r = 0: **−36.4 / +72.0 MJ electric per shot before other loads**; charger 0.8 takes another 20 MJ each | ≥ 45.5% bank-equivalent recovery, or conversion × blanket ≥ 0.734 (109 MJ case) | done |
| Novatron | Eq. 46: 2.5 / 1.9 → 2.514 / 1.892; Eq. 41/42: 92 / 2.2e3 τ_ii → 91.8 / 2,236 (p. 11–12) | Q ≥ 30 (an aim, p. 2) leaves 33.3 MW per GW of fusion for all heating; plug and wave demand unresolved | plug and wave demand together below that allowance | [T-388](t388_hot_electron_tandem.md#L102) bounds the two-plug weighted electron overlap for external heating. The actual profile and drive power remain open |
| FuZE | Eq. 1 at the printed law n_i0/[1 + (r/r0)²], n_i0 1e17 cm⁻³, n_D 0.2 n_i, r0 0.3 cm, l 50 cm, τ 5 μs, Y (1.25 ± 0.45) × 10⁵ (pp. 1 and 3, mean and 36% uncertainty on p. 4), our uniform-temperature full column with radius integrated from zero to infinity: **0.63–0.70 keV**, against the printed ion temperature 1.1–1.3 keV | Quadrature check (below): the same result from a direct radial integral and the tabulated reactivity | the emitting integral (radial limit, temperature profile, joint density and temperature history), which the measurements leave open | done |
| TAE | no printed derived number; 8 × 140 A × 15 kV = 16.8 MW against the stated ~13 MW (nominal, ratio 0.77) | W/P ≥ 0.65 ms at 13 kJ under the ~20 MW injected-neutral ceiling (1.0 ms at 13 MW); a lower scale, injected neutral power, not electrical or absorbed | 13 kJ reached well below the 20 MW ceiling | per-bin pairing **blocked on input**: absolute absorbed power per figure 8(a) bin (§3.3) |
| General Fusion | max T_e ratio 3.18 → "more than three-fold" (table 2, p. 25) | T_e ratios 2.28 (LMC-9) and 3.18 (LMC-11) against the ideal (n₂/n₁)^{2/3} = 4.00 / 4.64 from core density ×8 / ×10 (p. 20): **57% and 68% of the ideal**; sampling and timing unmatched (−0.17 / +0.11 ms) | a smaller density rise where the AXUV ratios sample (×3.45 / ×5.66 would close the gaps) | done |

**FuZE quadrature check** (mode `zapq`). The printed profile is frozen. We integrate n_D² directly over our chosen radial range [0, ∞) and solve for temperature at the low, central and high counts.

| Profile | Area integral, quadrature vs analytic | T (Bosch–Hale fit) | T (Bosch–Hale table VIII, ln⟨σv⟩ linear in T^(−1/3)) |
|---|---|---|---|
| Printed, p = 1, b = 3 mm | −2e-15 | 0.627 / 0.671 / 0.704 keV | 0.628 / 0.672 / 0.705 keV |
| Fixed half-width (3 mm), p = 2, b = 4.66 mm | −2e-15 | 0.648 / 0.694 / 0.728 keV | 0.649 / 0.695 / 0.730 keV |

The fit agrees with the table to within 0.03% at 0.5–2 keV.

**What each paper does not address.**
- **Realta.** Frank 2025 (§3, p. 18) proposes drift pumping for accumulated alphas without a rate, inventory or power. The corrigendum has no helium item. What the corrigendum did change:
  - a root-finding error in the POPCONs had produced invalid points;
  - all central heating is now electron-directed;
  - the T_e ≈ 100 keV point is gone;
  - the new design point is a_m 0.3 m, plug B₀ 6.5 T, P_NBI 35 MW, Q 7.0, P_fus 633 MW.
  - [T-388 at the corrected point](t388_frank_tandem.md) gives the uniform cylinder’s fuel and heat requirements, the plug drag threshold and the added removal needed to hold the thermal helium cap.
- **Pacific Fusion.** There is no per-shot electricity balance, thermal efficiency, blanket gain or recovery fraction. Partial recapture (p. 8) and recovery (p. 25) are mentioned without numbers. The ~90% pulse fraction (§2.3) is separate from charger efficiency.
  - [T-388 recharge thresholds](t388_pulse_pinch_dipole.md#L129) give the bank return or share of simulated yield needed before other loads.
- **Novatron.** Plug heating and wave barrier power are not sized. The paper allows extra wave support and discusses electrostatic isolation (p. 12).
  - [T-388](t388_hot_electron_tandem.md#L100) also gives the throat occupation and thermal helium removal limits. For Scheffel’s electric examples, spending the entire Q ≥ 30 external allowance on exchange limits the two-plug weighted electron overlap to 3.4022 × 10⁻⁵ and 5.7743 × 10⁻⁵ at plug-to-minimum density ratios of 10 and 100 respectively [findings/t388_hot_electron_tandem.md:9,11,48–59,63,102]. The connected population and wave demand remain open [findings/t388_hot_electron_tandem.md:63].
- **FuZE.** The paper gives no radial limit or temperature profile for Eq. 1, and no shot-matched density and temperature history for the yield ensemble.
  - [T-388 hot-pass limits](t388_pulse_pinch_dipole.md#L89) use Shumlak’s separate instantaneous pinch example. The neutron pulse here supplies no residence time for that comparison.
- **TAE.** There is no absorbed-power pairing for figure 8 and no energy confinement time.
- **General Fusion.** The ideal compression ratio is not set against the measured ratio. The paper's model (§4.5) already includes compression, Ohmic heating, exchange and transport.

## Forecasts (chair, sealed)

| Forecast | Odds | Outcome |
|---|---|---|
| Realta thermal helium residence exceeds the allowed 4.68 s | 80% | **HIT**, as the lab's axial-only estimate (7.10 / 12.42 s in two assumed placements) against the lab's thermal allowance if every alpha thermalises |
| Pacific Fusion net electricity per shot is negative at the lower yield | 85% | **HIT** (−36.4 MJ, before other loads, on the stated assumptions) |
| General Fusion heating is below the adiabatic requirement, from the paper's own tables | 60% | **HIT**, descriptive: the reported ratios are 57% and 68% of the ideal; no significance is attached |
| At least one of the six is blocked on input | 70% | **HIT** (Novatron plug data; TAE per-bin power) |

Files:
- `scripts/t375_industry_audits.py`
- `tests/test_t375_industry_audits.py` (5 tests pass)
- `findings/t375_industry_audits.json`
- AMPS page-marked text extract in `logs/t375_amps_paged.txt`
