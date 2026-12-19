# T-370 · A real coil set on our tracer: Wendelstein 7-X standard, scaled vacuum copy (T-368 queue rows 3 and 4)

**Date** 2026-12-15 · **Scripts** [t370_w7x_field.py](../scripts/t370_w7x_field.py) (stage A: coil data, vacuum field, axis, surfaces, edge) and [t370_w7x_orbits.py](../scripts/t370_w7x_orbits.py) (stage B: s-map, guiding-centre step, full-orbit gates, production, scoring) · **Tests** [test_t370_w7x_field.py](../tests/test_t370_w7x_field.py) (11 pass), [test_t370_w7x_orbits.py](../tests/test_t370_w7x_orbits.py) (9 pass) · **JSON** [t370_w7x_real_field.json](t370_w7x_real_field.json) (keys `stage_a`, `stage_b`) · **Scope** [T-368 desk note §3](../notes/t368_industry_look_scope.md#L75), queue rows 3 and 4 · **Lab row** T-370

**Every stage B number below is for a scaled vacuum copy of W7-X standard** (lengths × 2.496 so the edge encloses 444 m³, field × 2.102 so the volume-mean |B| is 5.86 T, as T-339). It is the real coil geometry at reactor size. It is not a published plant, not a plasma-loaded equilibrium, and not a wall load. **Production loss numbers are a guiding-centre screen, not confirmed by full orbits** (ruling 3: path identity is UNRESOLVED, see §4). The full-orbit 256 are the original reference. Both original full-orbit pushers combine the new position with a half-step-old velocity. [T-384](t384_w7x_synchronised_orbits.md) finds agreement in loss counts. Step halving changes three full-orbit and six guiding-centre labels at the original phase against a limit of one, leaving identity UNRESOLVED.

## In plain words

- **What was done.** We took the published coil shapes of Wendelstein 7-X, the large German stellarator, in its standard setting, from an open-source code library. We rebuilt the magnetic field they make with no plasma in it, scaled the whole machine up to power-plant size, and released 3.5 MeV fusion alphas at two depths in the core. Then we counted how many reach the edge of the core region within 1 millisecond.
- **The field rebuild works.** The rebuilt field matches the library's own centre line to half a millimetre. Its symmetry checks agree to machine precision, and the plasma volume (28.6 m³ at real size) agrees two independent ways to 3 parts in 100,000.
  - The inner surfaces are clean and nested.
  - The outermost surface could not be pinned down independently. There is a thin chain of magnetic islands just inside the edge, so we treat the edge as a core boundary with a ±2.5% band, not as a wall.
- **The tracking is checked against the slow, exact method.** Before trusting the fast method (it follows only the centre of each alpha's little circle), we ran 256 alphas the slow, exact way: every gyration, in both the raw coil field and our stored copy of it.
  - Over two transits the largest gyrocentre effective-radius difference per full orbit between the direct and stored fields has median 1.3×10⁻⁶ a and worst 3.1×10⁻⁵ a. The worst 3-D displacement is 1.9 mm.
  - On 256 alphas run to 1 ms, the fast and exact methods lose the same share: 56 against 54.
  - They do not always lose *the same alphas*. Only 80% of the lost alphas are common to both, against a mark of 85%.
  - **The exact method does not repeat itself either.** Rerun with each alpha starting a half-turn further round its circle, the exact method keeps only 75% of its own lost list. Which individual alpha escapes is sensitive to tiny details. How many escape is not.
- **The result.** About **17% of alphas born a quarter of the way out** (by enclosed magnetic flux), and **22% of those born halfway out**, reach the core boundary within 1 ms. Almost all are alphas moving mostly across the field rather than along it: the ones that get trapped between the strong-field regions of each of the five machine sections.
  - The exact-method reference agrees: 21% overall (16 to 27%).
  - These alphas leave with nearly all of their 3.5 MeV, because slowing down takes far longer than 1 ms.
- **What this run is.** It is a real coil set in vacuum, scaled up, with no collisions, run for 1 ms (the plan said 10 ms; the unresolved path-identity gate limited it to 1 ms). A real alpha takes of the order of a second to give its energy to the plasma. So this run can show **prompt losses**, and it does: they are large. It **cannot give an 85% retention score**, for four reasons:
  - It covers two birth depths, not the plant's birth profile.
  - There is no plasma pressure. W7-X was designed to hold fast particles better once plasma pressure is present.
  - It ignores everything that happens after 1 ms.
  - The boundary is the edge of the core, not a wall.
- **It is a direction check, nothing more.** Gauss Fusion's GIGA study reports that its scaled W7-X comparator loses about 25% of alpha power, with a plasma loaded and over the full slowing-down. Our prompt numbers point the same way. They are not a reproduction of that study.
- **What went wrong on our side.** My first comparison of the fast and exact methods flagged one alpha as 0.2 core radii off. That was a measuring error, not physics: I averaged positions from eight exact runs that were at different points of a long bounce. The per-phase effective-radius deviation has median 0.006 a and worst 0.012 a.

## 1. Data (stage A)

| Item | Value |
|---|---|
| Source | SIMSOPT `src/simsopt/configs/W7-X.dat`, MIT licence; only commit touching the file 4dc3a3a300fc1212ff373cb7ebb0d403113bd63b (2023-02-14), fetched from master 05258a65 with identical digest |
| SHA-256 | W7-X.dat 7c17c0c589026915414676fe47c10cd0aefa581c23dccbb390b08f8b73580de6; LICENSE c4c5baf2…; zoo.py 1c836910… (full digests in the JSON) |
| Stored | `logs/t370_ext/` (gitignored, T-259/T-261 precedent; digests pinned in the script) |
| Coils | 5 non-planar + 2 planar Fourier curves (modes 0–48), 108 × 15 kA on the non-planar, planar at 0; nfp 5 with stellarator reflection (x, y, z) → (x, −y, −z) and current negated: 70 coils, 50 energised |
| Field | T-261 periodic Biot–Savart (spectral tangent), symmetry 1.2×10⁻¹⁵, period 1.4×10⁻¹⁵; quadrature 128/256/512 passed at 10⁻⁵ (128 used) |
| Grid | cubic B-spline, φ × R × Z = 128 × 105 × 105 per period, 2.5 cm; interpolation B 2.2×10⁻⁷, gradient 1.2×10⁻⁵ |

## 2. Field gates (stage A)

| Gate | Result |
|---|---|
| Axis tangent | 0.5 mrad |
| Axis | true axis within 0.452 mm (0.0009 a) of the supplied fit; literal one-circuit return from the supplied fit 1.373 mm (0.0027 a). Ruling 1: the true-axis error is the gate. ι_axis 0.858, B_axis 2.67–2.91 T, mirror term 4.3% |
| Surfaces | 26 nested, closed interior reference surfaces; interior non-closed line at 0.20 m start (island, ι 0.911) excluded |
| Edge | last closed line r_start 0.25407 m (flux 2.187 Wb, ι 0.974), located to a 0.0024 a band, but a thin island chain inside the band fails the declared two-of-three rule: **interior only** (ruling 2) |
| Geometry | V 28.55 m³ two ways (relative 2.8×10⁻⁵), a 0.512 m, R0 5.51 m, ⟨B⟩ 2.79 T |
| s-map | fifth grid field, 26 surfaces, 0 nesting violations; error s 0.25 0.0043, s 0.5 0.0028, edge 0.0127 (declared 0.005; accepted with the 0.975–1.025 band) |

Outcome: **interior only** (chair forecast interior and edge 60% MISS, interior only 25%).

## 3. Guiding-centre step and controls (stage B)

General vacuum guiding centre (scope §3c) in FP64: implicit midpoint with the Gonzalez discrete gradient of |B|, step 0.3 m of path, fixed-point tolerance 10⁻¹² m. Controls: uniform field exact (3.3×10⁻¹⁶ m), straight-wire drift second order (ratio 4.00), energy 6×10⁻¹⁵; production energy drift ≤ 1.4×10⁻¹¹, no step failures.

## 4. Ruling 3 gates

**(i) Field gate: PASS.** Same 256 full orbits (32 references × 8 gyrophases), same two transits (172.8 m of path, Boris step 4 mm, about 85 steps per gyration), direct coil sum against the interpolated field. Per path max |Δr_eff| of the gyrocentre: **median 1.3×10⁻⁶ a, 90th percentile 8.0×10⁻⁶ a, worst 3.1×10⁻⁵ a** (marks 0.002 a and 0.01 a); 3-D median 0.09 mm, worst 1.9 mm. Speed conserved to 2×10⁻¹⁴. The interpolated field is not the problem.

**(ii) Ensemble gate: UNRESOLVED (path identity, T-384).** 256 production births (64 pairs per shell at evenly spaced ranks of |ξ|, so the deeply trapped end is included; one seeded gyrophase each), interpolated-field full orbits to 1 ms (3.25×10⁶ steps) against the guiding centre on the same paths. Loss is first reach of s = 1 by the gyrocentre (checked every 3.2 cm of path).

| | n | full orbit lost | guiding centre lost | only FO | only GC | difference (paired 95%) | overlap (∩/∪) |
|---|---|---|---|---|---|---|---|
| all | 256 | 54 (21.1%, 16.3–26.6) | 56 (21.9%, 17.0–27.4) | 5 | 7 | −0.8 points (−3.3, +2.1) | **0.80** |
| s 0.25 | 128 | 28 (21.9%) | 30 (23.4%) | 2 | 4 | −1.6 (−4.3, +2.6) | 0.81 |
| s 0.5 | 128 | 26 (20.3%) | 26 (20.3%) | 3 | 3 | 0 (−3.6, +3.6) | 0.79 |

Fractions agree (interval contains zero); overlap 0.80 < 0.85, so production stopped at 1 ms with the label. The lost-energy fraction equals the lost fraction (collisionless, every lost path carries 3.5 MeV). The 12 discordant paths have |ξ| 0.02–0.32; in every case the method that kept the path never reached even s = 0.975, so the discordance is in orbit identity, not a band-edge timing effect.

**Diagnostic beside the gate (not a gate).** The same 256 full orbits with the gyrophase turned by π lose 53 (54 before); the full-orbit lost lists overlap at **0.75** (∩/∪), and the guiding centre overlaps the new full-orbit list at 0.76. This archived phase comparison cannot establish an intrinsic limit. See T-384 for the synchronised phase checks.

**Deeply trapped outlier (ξ 0.05, shell s 0.25).** The 0.2 a deviation reported at stage B was a **metric slip of mine**: the stage B reference metric took r_eff of the mean 3-D gyrocentre position over the 8 gyrophases. This orbit's turning points are about 136 m of path apart, and the 8 phases reach them at different times (one or two reversals in the window), so the mean point lies off every orbit. Recomputed from the same records, that metric gives 0.2045 a again. Measured per phase, the guiding centre stays within 0.006 a (median) and 0.012 a (worst) of each direct full orbit, and within 0.0020 a of the 8-phase mean r_eff. The orbit is neither a ripple well nor a trapped–passing transition. It is a particle trapped in the **period-scale mirror well**: v_∥ reverses every ~136 m of path while spanning about 0.7 of a field period toroidally, r_eff 0.49–0.53 a, and the guiding centre and all eight phases bounce alike. The class a prompt-loss screen measures is this period-scale trapped class (§5: every lost path has |ξ| < 0.45). Over all 32 references the guiding centre lies within **0.0032 a** of the phase-mean r_eff (median per-phase deviation 0.0043 a, about an eighth of a gyroradius, ρ/a 0.036). The second stage B outlier (ξ −0.25, s 0.5, 0.075 a by the old metric) is passing, with the largest gyrophase spread of the set (0.038 a); guiding centre to phase-mean 0.0021 a.

## 5. Production: guiding-centre screen, not confirmed by full orbits (1 ms)

8,192 paired collisionless 3.5 MeV alpha births (4,096 per shell, isotropic, ξ and −ξ at one point, stratified |ξ|, volume weight dl/B along the shell line), scaled copy, 1 ms.

| Shell | lost by 1 ms (s = 1) | fraction | Clopper–Pearson 95% | pair-cluster SE | band s 0.975 / 1.025 | median loss time | lost with abs(ξ) < 0.45 |
|---|---|---|---|---|---|---|---|
| s 0.25 | 697 / 4,096 | **17.0%** | 15.9–18.2% | 0.8 points | 17.1 / 17.0% | 0.25 ms | 697 (all) |
| s 0.5 | 883 / 4,096 | **21.6%** | 20.3–22.8% | 0.9 points | 21.9 / 21.3% | 0.23 ms | 883 (all) |

Halving (all 8,192 at h/2): 17.2% and 21.9%, largest change 0.37 points (mark < 1 point): pass. Full-orbit reference (§4, 128 per shell): s 0.25 21.9% (15.1–30.0), s 0.5 20.3% (13.7–28.3), which cannot separate the two shells. The lower 95% bound exceeds 15% on both shells, so each shell is reported on its own (scope row 4 stop rule) and never extrapolated to total alpha heat.

**What a 1 ms collisionless screen can and cannot say about the 85% mark.**
- *It can say* that on these two birth surfaces of the scaled vacuum copy, the trapped class leaves the core within a quarter of a millisecond, carrying its full birth energy. That is more than 15% of the alphas born there, with both lower bounds above 15%.
- *It cannot give an 85% score*, for five reasons:
  - The two shells are not the plant's birth profile.
  - A vacuum field leaves out the finite-β improvement that W7-X's design relies on for fast ions.
  - s = 1 is a core boundary with a ±2.5% band, not a wall, because the edge was not independently identified.
  - Losses after 1 ms are not counted. T-339 showed that symmetry-breaking losses come late, and a slowing-down takes of the order of a second.
  - The per-path identity of losses was not confirmed by full orbits.

## 6. Forecasts (sealed in the planned row)

| Forecast | Chair | Result | Score |
|---|---|---|---|
| Stage A interior and edge usable | 60% (interior only 25%) | interior only | MISS |
| Axis error < 0.002 a given success | 80% | 0.0009 a true axis (literal return 0.0027 a) | HIT (ruling 1 reading) |
| > 1% of alpha energy lost by 10 ms on at least one shell | 55% | 17.0% and 21.6% by 1 ms; first reach is cumulative, so above 1% by 10 ms | HIT (scored from the 1 ms horizon; GC screen, FO reference 21%) |
| Loss higher at s 0.5 than s 0.25 | 80% | GC 21.6% vs 17.0%, intervals disjoint, at 1 ms; FO reference 20.3% vs 21.9% (n 128 each, cannot separate) | HIT on the guiding-centre screen at 1 ms, not confirmed by full orbits |
| Stage B fits 40 GPU minutes | 60% | 25.7 min total for T-370 (all GPU work was stage B) | HIT as run (a 10 ms production and half-step run would have added about 15 min) |

## 7. Cost

GPU (launcher wall): first gates launch and the failed controls launch 12.8 min; full-orbit probe 2.4 min (139 s of it kernel compile); field and ensemble gates 8.3 min (178 s compile); gyrophase diagnostic 0.7 min; production 1 ms with halving 1.5 min. **Total 25.7 of 50 GPU minutes.** CPU: stage A about 8 min, stage B about 6.5 min (caps 15 each).

Speed note: the stage B reference run launched 256 full orbits as one 256-thread block, which put them all on one multiprocessor (63 direct steps/s per path, 689 s). One warp per block spreads them over the multiprocessors: 180 steps/s per path at 16 and at 256 paths. Interpolated-field full orbits run at about 10⁵ steps/s per path.

## 8. Slips disclosed

1. Two bare interpreter version checks (`python.exe -V`, `pythonw.exe -V`) during stage A, against Rule W (chair ruling 5).
2. The stage B reference metric averaged 3-D positions across gyrophases (§4). It produced the 0.2 a outlier that drove ruling 3's question.
3. My cost estimate for the direct full orbits (about 1 minute) missed by more than ten times (689 s), because of the one-block launch.
4. `run_gc` stored four snapshot columns, so the first outlier pass lacked the guiding-centre v_∥. A one-second GPU unit (`gc_snaps`) reran the reference guiding centres with it.
5. The wire-control drift gate was re-declared from 10⁻⁵ to an order ratio of 3–5 after it showed the expected second-order error (stage B commit).
