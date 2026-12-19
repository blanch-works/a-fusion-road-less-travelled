# T-275 · Does the 300 m mirror survive its own ash?

**PRELIMINARY · With the coincident fuel lifetimes (superseded for part E by T-277), at 70% deposition the nominal margin survives only if most of the ash electrons leave by a cheap local route; the upper drain fails for every route.** At the 0.79 / 0.76 lifetime pair the nominal margin after 40 MW is −43.8 MW with every ash electron over the end barrier and reaches zero only when at least 81% of them leave locally at 1.5T. The upper-drain margin is −69 to −122 MW for every split. Full deposition stays at least +58 MW positive in every case.

## Question

The [T-249](direction_d_screens.md) and [T-271](../notes/t271_analysis.md#4-what-the-300-m-power-account-actually-prices) budgets count direct and pumped fuel loss and the electrons that balance them. In steady state the helium ash must leave too, and two electrons per fusion must leave with it. Each fusion also removes the kinetic energy of the two ions that burned. This test prices those terms exactly at the T-249 row: 5×10¹⁹ m⁻³, 30 keV, 113 kV plug, 300 m, 3 GW.

## What was computed

One control volume, the central-cell plasma. Every charge and every joule that leaves it gets one destination.

- **Ash charge.** Alphas are born at a = P_fus/(17.6 MeV·nV) = 0.008351 per fuel ion per second, an electron current of 340.9 A. A fraction φ of those electrons leaves over the end barrier, so the end electron current per fuel ion is j = d + p + 2aφ and the barrier x_e is solved again for each φ. The rest leaves by a local route at 1.5T each (also 2.5T).
- **Ash heat.** Helium leaving at the fuel temperature carries 1.5T each: 7.67 MW. It is shown separately, because whether the 70% deposition figure is already net of it is not established.
- **Burn debit.** The mean kinetic energy of a reacting pair at 30 keV, from the Bosch–Hale cross-section, is 3.79T: 1.5T of centre-of-mass motion and 2.29T of relative energy. Four fifths of it is charged as leaving with the neutron, and the alpha's fifth returns only as far as alphas deposit: 16.67 MW at 70%, 15.51 MW at full deposition. The thermal lower bound of 3T gives 13.19 / 12.27 MW.
- Everything else is the T-249 accounting: direct ions at (1 + 113/30)T, pumped ions at 1.5T, end electrons at (1 + x_e)T, available power at 70% and full deposition, and the 40 MW charge.

## Margins after 40 MW, 70% deposition, local ash electrons at 1.5T

| Lifetime pair (D, T) | Drain | T-249 style | φ = 0 | φ = 0.5 | φ = 1 | φ at zero margin | Deposition for zero, φ = 1 / φ = 0 |
|---|---|---:|---:|---:|---:|---|---:|
| 1.0, 1.0 | nominal | +111.1 | +71.4 | +43.7 | +16.5 | positive for every φ | 67.3% / 58.1% |
| 1.0, 1.0 | upper | +31.2 | −8.5 | −35.5 | −62.1 | negative for every φ | 80.4% / 71.4% |
| 0.8, 0.8 | nominal | +58.3 | +18.6 | −8.7 | −35.7 | 0.34 | 75.9% / 66.9% |
| 0.8, 0.8 | upper | −21.0 | −60.7 | −87.3 | −113.7 | negative for every φ | 88.9% / 80.1% |
| 0.79, 0.76 | nominal | +50.1 | +10.4 | −16.9 | −43.8 | 0.19 | 77.3% / 68.3% |
| 0.79, 0.76 | upper | −29.2 | −68.8 | −95.5 | −121.8 | negative for every φ | 90.3% / 81.5% |

Margins are in MW. φ = 1 means every ash electron leaves over the end barrier. Sending every ash electron over the end barrier costs 68 to 70 MW more in end electrons than the T-249 accounting; the lower barrier claws back only a little of it. Leaving out the ash heat raises every margin by 7.67 MW and moves the zero crossings to φ = 0.48 (0.8 pair) and 0.33 (0.79 / 0.76 pair). With local electrons at 2.5T they move down to φ = 0.19 and 0.003, so at 2.5T the 0.79 / 0.76 nominal case needs essentially every ash electron to leave locally. T-274 had not written its ladder file at run time, so its headline pairs are not in this table.

Device-independent cost of the ash electrons, as a fraction of alpha power: 2(1 + x_e)T/3.5 MeV for the end route and 2·e_loc·T/3.5 MeV for a local route.

| T | x_e = 5 | 6 | 7 | 8 | local 1.5T | local 2.5T |
|---|---:|---:|---:|---:|---:|---:|
| 10 keV | 3.4% | 4.0% | 4.6% | 5.1% | 0.9% | 1.4% |
| 20 keV | 6.9% | 8.0% | 9.1% | 10.3% | 1.7% | 2.9% |
| 30 keV | 10.3% | 12.0% | 13.7% | 15.4% | 2.6% | 4.3% |

## What this establishes and what it does not

It establishes that the ash and burn terms are not small at this point. Even with every ash electron leaving locally, they take about 40 MW off every 70% margin. At the 0.8 and 0.79 / 0.76 lifetimes the nominal 70% case survives only if a local electron route carries most of the ash charge, and no such route has been shown to exist. The upper drain fails at 70% whatever route the electrons take. At full deposition every case stays positive.

It does not establish where the helium leaves or what a local route costs. Three accounting choices remain open:

- **Helium exit.** The 1.5T ash heat assumes the helium leaves like a pumped ion. Over the 113 kV plug a doubly charged ion would carry (1 + 2·113/30)T = 8.53T, which is 43.6 MW instead of 7.7 MW.
- **Current path.** With φ < 1 the ash's positive charge and its electrons leave by different routes. Up to 341 A then has to close through an outside circuit (end walls to a local collector), and that circuit's potential work is not priced here.
- **Burn-debit split.** Charging four fifths of the whole pair energy to the neutron is right for the relative energy, but the centre-of-mass motion is shared by mass, so the alpha takes four fifths of that part. Splitting it that way lowers the debit by 3.2 MW at 70% and 4.6 MW at full deposition.

The 70% deposition figure itself and the electron loss energy of (1 + x_e)T are inherited unchecked from T-249 and T-271.

## Verification and cost

[Generator](../scripts/t275_closure.py) · [all 120 cases, zero crossings and variants](t275_closure.json) · [tests](../tests/test_t275_closure.py). The script refuses to write unless every check passes:

- With no ash it reproduces all 20 archived T-271 sensitivity margins to 10⁻⁶ MW.
- Charge closes to 10⁻¹².
- The loss lines sum to available power minus margin minus 40 MW within 1 W.
- a and the ash current match the hand values within 1%.
- Every margin falls as φ rises.

The cross-section is the Bosch–Hale fit in `scripts/check_council11_round2.py`. Integrated over a Maxwellian, it gives reactivities within 0.5%, 0.7% and 0.7% of the repository's Bosch–Hale reactivity at 10, 20 and 30 keV. The run took 2 s of CPU and zero GPU time. The JSON is archived with a SHA-256 readback.
