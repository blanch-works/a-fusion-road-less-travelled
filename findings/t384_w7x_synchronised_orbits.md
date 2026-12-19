# T-384 · Which alphas are lost in the scaled W7-X vacuum field?

**The loss counts agree within the paired intervals. The 0.85 overlap rule remains unresolved.** On the 256 archived starts, the synchronised full orbits lost 54 particles at a 4 mm step and 55 at 2 mm for the original gyrophase ψ. The guiding-centre runs lost 56 at 0.30 m and 54 at 0.15 m. Halving the full-orbit step changed three loss labels at ψ. Halving the guiding-centre step changed six. The limit was one changed label per refinement.

## What was compared

[T-370](t370_w7x_real_field.md) traced collisionless 3.5 MeV alphas in a scaled vacuum copy of W7-X. Its full-orbit update paired the new position with a velocity staggered by half a step. The [T-384 driver](../scripts/t384_w7x_synchronised_orbits.py) drifts half a step, rotates the velocity in the field at the midpoint and drifts the remaining half step. Position and velocity now refer to the same time when reconstructing the gyrocentre.

The field, launch set and loss rule are unchanged. Count the first recorded reach of s ≥ 1 by 1 ms. Full orbits use the reconstructed gyrocentre. Guiding-centre runs use their tracked position. Steps and check spacings are distances along the path at the birth speed. Each synchronised trajectory supplies both the 32 mm and 16 mm checks. The initial gyrophase ψ sets the verdict. A half-turn to ψ + π tests sensitivity.

J is the number of IDs lost by both methods divided by the number lost by either. Each interval below is the exact conditional paired 95% interval for the full-orbit loss fraction minus the guiding-centre loss fraction, in percentage points. It uses the discordant pairs among the same 256 starts. The interval concerns the difference in loss fractions. J has no interval in this analysis.

## Archived comparison reproduced from T-370

| Phase | Step (mm) | Check (mm) | Full-orbit losses | J vs 0.30 m | 95% interval (points) | J vs 0.15 m | 95% interval (points) |
|---|---:|---:|---:|---:|---:|---:|---:|
| ψ | 4 | 32 | 54 | 49/61 = 0.803 | [−3.27, 2.09] | 49/59 = 0.831 | [−2.44, 2.44] |
| ψ + π | 4 | 32 | 53 | 47/62 = 0.758 | [−3.94, 2.08] | 47/60 = 0.783 | [−3.13, 2.53] |

At ψ and 0.30 m, 49 losses were common, five were unique to the full orbit and seven were unique to the guiding centre. At 0.15 m the two counts were both 54, with ten IDs classified differently. The often quoted 0.80–0.83 range applies to ψ. The opposite phase gave 0.758–0.783.

## Synchronised full orbits

| Phase | Step (mm) | Check (mm) | Full-orbit losses | J vs 0.30 m | 95% interval (points) | J vs 0.15 m | 95% interval (points) |
|---|---:|---:|---:|---:|---:|---:|---:|
| ψ | 4 | 32 | 54 | 50/60 = 0.833 | [−2.96, 1.86] | 48/60 = 0.800 | [−2.71, 2.71] |
| ψ | 4 | 16 | 54 | 50/60 = 0.833 | [−2.96, 1.86] | 48/60 = 0.800 | [−2.71, 2.71] |
| ψ | 2 | 32 | 55 | 50/61 = 0.820 | [−2.86, 2.29] | 48/61 = 0.787 | [−2.53, 3.13] |
| ψ | 2 | 16 | 55 | 50/61 = 0.820 | [−2.86, 2.29] | 48/61 = 0.787 | [−2.53, 3.13] |
| ψ + π | 4 | 32 | 53 | 50/59 = 0.847 | [−2.99, 1.41] | 48/59 = 0.814 | [−2.86, 2.29] |
| ψ + π | 4 | 16 | 53 | 50/59 = 0.847 | [−2.99, 1.41] | 48/59 = 0.814 | [−2.86, 2.29] |
| ψ + π | 2 | 32 | 55 | 52/59 = 0.881 | [−2.19, 1.73] | 50/59 = 0.847 | [−2.02, 2.55] |
| ψ + π | 2 | 16 | 55 | 52/59 = 0.881 | [−2.19, 1.73] | 50/59 = 0.847 | [−2.02, 2.55] |

Every paired interval contains zero. At ψ, all eight comparisons fall below 0.85. At ψ + π the 2 mm result reaches 0.881 against the 0.30 m list and 0.847 against the 0.15 m list. Only the first clears 0.85, at either check spacing. Halving the check spacing changes zero labels in all four runs.

## Which labels moved?

A changed label means one birth ID switches between lost and retained. The two “only” columns count losses unique to the first and second lists respectively. Here the paired interval is for the first loss fraction minus the second, in percentage points. The refinement and phase comparisons are identical at both check spacings. The direct test of synchronisation holds the step at 4 mm and the check spacing at 32 mm.

| First → second | Losses | First only | Second only | Changed IDs | J | 95% interval (points) |
|---|---:|---:|---:|---:|---:|---:|
| Guiding centre, 0.30 → 0.15 m | 56 → 54 | 4 | 2 | 6 | 52/58 = 0.897 | [−1.30, 2.14] |
| Full orbit, ψ, 4 → 2 mm | 54 → 55 | 1 | 2 | 3 | 53/56 = 0.946 | [−1.15, 0.95] |
| Full orbit, ψ + π, 4 → 2 mm | 53 → 55 | 0 | 2 | 2 | 53/55 = 0.964 | [−0.78, 0.53] |
| Archived, ψ → ψ + π | 54 → 53 | 8 | 7 | 15 | 46/61 = 0.754 | [−2.74, 3.37] |
| Synchronised 4 mm, ψ → ψ + π | 54 → 53 | 3 | 2 | 5 | 51/56 = 0.911 | [−1.38, 1.75] |
| Synchronised 2 mm, ψ → ψ + π | 55 → 55 | 4 | 4 | 8 | 51/59 = 0.864 | [−2.14, 2.14] |
| 4 mm, ψ, archived → synchronised | 54 → 54 | 6 | 6 | 12 | 48/60 = 0.800 | [−2.71, 2.71] |
| 4 mm, ψ + π, archived → synchronised | 53 → 53 | 5 | 5 | 10 | 48/58 = 0.828 | [−2.44, 2.44] |

- The 0.30 m guiding-centre list alone lost IDs 634, 635, 5168 and 8006. The 0.15 m list alone lost 5854 and 5855.
- At ψ the 4 mm full-orbit list alone lost 919. The 2 mm list alone lost 5097 and 7102. At ψ + π the finer step added 5547 and 7102.

**Effect of the timing correction.** At the matched 4 mm step both phase counts stayed exactly the same. The correction changed 12 labels at ψ and ten at ψ + π, more than either step refinement. At ψ the overlap rose by 0.030 against the coarser guiding-centre list and fell by 0.031 against the finer one. That shift is comparable to changing the reference list. There is no consistent gain beyond the variation with resolution at the deciding phase. At ψ + π the gain was larger against the coarser list (+0.089) than against the finer one (+0.030). Agreement between the phases also improved, from 0.754 to 0.911 at 4 mm. The diagnostic improvement does not establish a pass against both guiding-centre lists.

## Gate and verdict

The [saved result](t384_w7x_synchronised_orbits.json) specifies the gate in these words.

> psi only, Jaccard >= 0.85 and paired 95% interval includes zero, both GC lists. Require identical decisions and at most one changed ID per refinement.

| Clause at ψ | Result |
|---|---|
| Paired interval includes zero | **Pass** in all eight comparisons |
| J ≥ 0.85 against both guiding-centre lists | **Below threshold** in all eight comparisons, J = 0.787–0.833 |
| Same decision across resolutions | **Pass** for the original phase |
| At most one changed ID per refinement | **Fail** with three full-orbit and six guiding-centre changes. Check spacing alone passes. |

**UNRESOLVED.** The label changes prevent a stable judgement on particle identity. The chair's 15% branch for material churn occurred. Both the 60% forecast of a continuing miss with at most two moved labels and the 25% forecast of a stable pass missed.

**Publication wording for T-370.** Full-orbit and guiding-centre loss counts agree within the paired intervals, but the identity of the lost particles changes with step size, leaving the 0.85 overlap rule unresolved at this resolution.

## Numerical checks and limits

All four stages completed with zero failed or off-grid rows. The largest relative speed error was 3.54 × 10⁻¹³ at ψ + π and 2 mm. The recorded stage times total 321.5 s. The [CPU controls](../tests/test_t384_w7x_synchronised_orbits.py) cover the uniform-field centre ripple, synchronised advance, crossing checks and restart.

This score uses the saved JSON. It does not independently replay the trajectories. Finer orbit and guiding-centre steps, a wider sample of gyrophases, collisions and a plasma-loaded equilibrium remain unchecked. The residual disagreement cannot yet be apportioned between the physical orbit approximation and numerical resolution.
