# T-382 · What does the split-ridge electron pocket buy after the pitch-flux repair?

**Budget objection unresolved.** The conservative paid minimum is **113.96 MW at 32 bins and 125.10 MW at 64**. It crosses 120 MW and shifts by **9.78%**, beyond the <5% mark. The optimiser takes zero pocket electrons at either resolution. There is no demonstrated 64-bin margin for the pump solve. The chair's 35% unresolved outcome occurred. The chair's leading prediction of removal (40%) missed.

The T-366 claim that too few electrons can enter the pocket to reach 120 MW even with free upkeep fails this recheck. On the same host, free upkeep gives **87.47 and 95.18 MW** with the steady cap. Both fit under 120 MW. Their grid shift is still too large. The cost assigned to sustaining those orbits drives the conservative paid fit back to the pocket-off answer.

## Replay and corrected results

All prices are MW for both ends. Shift is 100 × (64-bin price / 32-bin price − 1). The gate requires both conservative paid prices at or below 120 MW and an absolute shift under 5%. An overrun on both grids with a shift under 5% would retain the objection. A crossing or excessive shift leaves it unresolved.

| Fit | Legacy 32 | Legacy 64 | Corrected 32 | Corrected 64 | Corrected shift |
|---|---:|---:|---:|---:|---:|
| Pocket off, conservative, common control | 113.961 | 125.104 | 113.961 | 125.104 | 9.78% |
| P1 ceiling, free, conservative | 71.484 | 80.088 | 71.484 | 80.089 | 12.04% |
| Steady, free, conservative | 109.621 | 122.182 | 87.471 | 95.182 | 8.82% |
| Steady, paid, conservative | 113.961 | 125.104 | 113.961 | 125.104 | 9.78% |
| Steady, free, optimistic | 89.968 | 99.020 | 79.766 | 87.902 | 10.20% |
| Steady, paid, optimistic | 91.325 | 99.851 | 89.374 | 97.257 | 8.82% |

| Steady reservoir | Legacy | Corrected |
|---|---:|---:|
| Total fill relative to the available ceiling | 2.2739% | 37.5109% |
| Bin-20 fill relative to its available ceiling | 3.4168% | 52.2052% |
| Bin-20 steady density in n₀ | 0.0017334 | 0.0263778 |
| Current to sustain the whole steady reservoir, A | 17.29 | 228.57 |
| Whole-reservoir upkeep, conservative / optimistic MW | 51.96 / 7.92 | 619.34 / 260.80 |

The current and upkeep above assume every orbit is held at its computed cap. The 64-bin free optimum uses 6.50% of the whole available ceiling, with a modelled replacement current of 40.26 A. Paying the conservative rate drives selected pocket current to zero. A separate source sustaining an arbitrary subset of the steady profile has yet to be demonstrated.

## Turning cells and low energy

The old 0.00459 n₀ covered **all K∞ below 1 keV**. The uppermost of the 192 low-energy midpoints is positive. On the finest spatial check, K∞ < 0 supplies **0.004094 n₀** and 0 ≤ K∞ < 1 keV supplies **0.000238 n₀**. Together they supply **0.004332 n₀**. The change from the archived combined figure exceeds 0.0001 n₀. The 80.09 MW P1 power quotation survives.

| Pocket cells | Bin-20 ceiling, n₀ | K∞ < 0, n₀ | 0 to <1 keV, n₀ | Combined low, n₀ | P1 free 64, MW | Steady free 64, MW |
|---|---:|---:|---:|---:|---:|---:|
| Legacy 256 | 0.050732 | 0.004350 | 0.000243 | 0.004593 | 80.0880 | 122.1818 |
| Corrected 256 | 0.050527 | 0.004213 | 0.000241 | 0.004454 | 80.0890 | 95.1822 |
| 512 | 0.050402 | 0.004139 | 0.000239 | 0.004378 | 80.0899 | 95.1836 |
| 1,024 | 0.050339 | 0.004094 | 0.000238 | 0.004332 | 80.0901 | 95.1839 |

The first subdivision moved the total by 0.000125 n₀. The next moved it by 0.0000629 n₀ and the combined low component by 0.0000460 n₀. The last changes in the two free powers were 0.000258 and 0.000339 MW. These meet the 0.0001 n₀ and 0.1 MW stopping marks. The last mesh gave 37.5183% overall and 52.3908% in bin 20. The conservative paid fit remained at 113.961 / 125.104 MW. Whole-reservoir conservative upkeep rose from 619 to 667 to 695 MW as cells were split. No convergence claim attaches to that quantity.

## What went wrong

The code counted a pitch interval twice. Each orbit already carries the particles in its interval. With a second division by the spacing, a change of units alone can make that orbit look starved of electrons. A separate shortcut replaced forbidden squared momentum with a fixed negative number. That moved the interpolated turn and let the collision calculation sample places the electron could never reach.

Both permanent tests failed on the original routines. In the two-level example the original fill went from ½ to 1/11 on multiplying κ by ten. The corrected result is ½ at both scales. In a 1 m cell with r = 1, κ = 1 keV² and local kinetic energy rising from −1 to +1 keV, the old routine assigned 35.32% of a symmetric two-cell orbit's total residence to the forbidden first half of one cell and sampled zero kinetic energy. The corrected calculation gives 0.5 m of accessible length and zero residence on the forbidden side. All rate samples are inside the turn. The absolute tolerance for both analytic checks is 10⁻¹². A third test checks an internal edge with unequal inventories and a closed feed.

## Calculation

The [T-366 archive](t366_pocket_fill.json) pins the [T-364 driver](../scripts/t364_exit_pocket_gate.py) at SHA-256 prefix `4f617cd928d367bd`. The [new driver](../scripts/t382_pocket_fill_recheck.py) imports it, uses the old routines with `legacy=True` for the replay, then switches to the corrected functions. The archive contains the P1 reference and the timeout. Its [written finding](t366_pocket_fill.md) supplies the P2 regression targets. The driver saves and checks each row in both copies before solving the next.

- Use the drawn potential, ridge, doubled orbit sets (128 × 256 family, 256 × 1,024 generic, 192 × 4 electron grid), no upstream electrons, zero trapped fuel and f_b = 1. Keep the original finite ion and ring columns, two-end volumes, charge tolerances and 10% station limits. Change only the pocket. The two charge grids constrain the same reservoir, so the fill is common to both.
- Let N be the full cell inventory and J = N/δκ its density in κ. For neighbouring overlapping runs in one energy row the integrated exchange is mean(J) mean(Dκ) (fᵢ − fⱼ)/Δκ. Each edge enters the two equations with opposite signs. A lower open or prescribed boundary uses the local JDκ. Balance these fluxes against νₛNf, check the unclipped residual and cap each fit column at f times the ceiling left after subtracting the connected baths. Re-express κ and both widths in MeV² by multiplying by 10⁻⁶ and Dκ by 10⁻¹².
- With K = K∞ + eΦ, interpolate signed P = K(K + 2mₑc²) − κr between faces. Clip each orbit and station interval to P > 0. Integrate the face-linear total energy times dz/√P, using two Gauss nodes in √P for the rate moments. Recover the local kinetic energy for rates from P + κr. Subdivide the original 256 cells, interpolate the field, voltage and bath, and recompute P and access masks on the new faces. Hold the energy and κ nodes fixed. This checks spatial quadrature of the pocket.
- The P1 fit allows the full ceiling at zero pocket cost. The steady free fit caps each column at its steady value. The paid fit charges the inventory it actually selects. The conservative bracket retains entry energy plus drag, gross synchrotron and weaker-turn pitch loss. Entry and drag count the same energy twice. The optimistic bracket counts it once, credits synchrotron recovery and uses the stronger turn. Both are the original pricing rules.

## Trace and numerical checks

All ten replay checks passed before the first corrected calculation. Pocket-off power was 113.9607 / 125.1038 MW (tolerance 0.01 MW). The two replay fills were 2.27387% / 3.41675% (0.01 percentage point). Both conservative steady-free prices and both fine paid prices met 0.02 MW. P1 at 64 bins gave 80.0880 MW (0.1 MW) and the K∞ < 1 keV part of the bin-20 ceiling was 0.00459336 n₀ (0.0001 n₀).

The first replay stopped when the new sign check found a negative price. The replay now preserves and counts those coefficients. Six old orbits had non-positive mean kinetic energies, down to −0.2832 keV. All six had zero available inventory under the steady cap. They contributed 0 MW on each grid in both paid brackets. The corrected calculation rejects negative prices. Its 128,808 columns have positive mean kinetic energy, and the lowest sampled local kinetic energy on the original mesh was 0.00123 keV.

The median κ spacing was 639.92 keV². 97.15% of the spacings entering the balance exceeded 1 keV². The chair's 85% forecast that fill would rise above 2.27% was borne out. The base corrected steady solution spans 0 to 0.9999934 before clipping. Its absolute residual summed over all rows and divided by net boundary influx is 3.52 × 10⁻¹⁰. Its relative imbalance between influx and slowing is 1.44 × 10⁻¹⁰. Both are below 10⁻⁸.

The unit change moved individual fills by at most 2.685 × 10⁻¹⁰ (mark <10⁻⁸) and the eight repriced optima by at most 1.92 × 10⁻¹¹ MW (mark 0.01 MW). The rescaled sparse residual was 3.85 × 10⁻¹⁰. On the two conservative paid fits the largest charge residual divided by its allowance was 1.000000000000013. The two station residuals were 8.66% / 1.58% at 32 bins and 4.76% / 1.58% at 64 bins. The summed residence fractions on each grid differed from unity by less than 10⁻¹⁵ throughout.

## Scope

The assumed f_b = 1 feed may be expensive or unavailable. This model supplies only lower-κ neighbours, removes each slowed electron from its energy row and omits energy diffusion, transfer between rows and a self-consistent source. The drag, synchrotron and pitch prices remain assumed. Upkeep for the entire filled reservoir changes with the turn mesh. The optimiser can select a subset of the column caps independently, without proving that this subset solves a new steady transport problem.

The test refines the pocket on a fixed field, bath and doubled energy–pitch basis. A continuous orbit distribution, the sharp connected-bath subtraction, unresolved turns between original nodes, the original ring-rate quadrature and a full field and basis refinement remain unchecked. The low-energy split uses the sampled K∞ at each energy node. The upstream charge shortage with trapped fuel remains outside the pocket's reach. This result supplies no pump allowance.

## Reproducibility

[Saved rows and input hashes](t382_pocket_fill_recheck.json) · [permanent tests](../tests/test_t382_pocket_fill_recheck.py) · [review checks A and C](../publication_draft/audit/code_review_3_pump_charge_axial.md)

The final three-file suite passed all 13 tests. The CPU-slot calculation used 491.59 process seconds (8.19 min), including the 56.66 s stopped replay. The four test launches took about 22 s of additional elapsed running time excluding queues. Test CPU time was not metered separately. The 25 CPU-minute cap was respected. The checkpoint, final JSON and backup have identical SHA-256 digests.
