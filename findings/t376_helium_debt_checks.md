# T-376 · Helium-debt audit follow-ups (independent check of T-350 / T-362)

**Verdict.** On the separated host, x = 2 is **excluded**. An independent rebuild of the helium boundary converges to a lifetime of 8.56 s against the 8.18 s allowance, so ash is 0.0523 of the fuel, 4.7% above the 0.05 limit. T-362's own figure was 0.0516: its first-order extrapolation had understated the lifetime by 1.4%. At the refined coincident cap the least input is 1,326 MW (it was 1,281 MW at the older cap). All four products still fail on both anchors. Check 2 was not needed.

**In plain words.** T-362 said helium ash on the separated host sits just over the limit at x = 2, close enough that a 3% change in lifetime would flip it. We rebuilt the edge of the loss region a different way: the edge is placed where the physics puts it, instead of rounding it to the nearest grid cell. With that, the answer stops moving with grid size, to 0.03%. It lands 4.7% over the limit, a little further from the line than T-362 had it. Separately, T-362 had tightened the coincident host's ash cap but never priced the tighter cap. Priced now, it costs 45 MW more. That changes no conclusion, because every product already failed.

## Check 1 · Separated x = 2, independent boundary assembly

**Method.** `scripts/t376_helium_debt_checks.py` builds its own finite-volume operator on T-362's (u, μ) grid and physics, with its own diffusion coefficients (checked against `t362.he_diffusion` in the tests). None of T-362's assembly code is called. It uses three boundary treatments:
- `staircase_mid` is T-362's rule: a dead cell centre sits at zero a full step away. This is the control.
- `cut_mid` puts the zero at the analytic edge of the loss region, using a cut-face conductance coef/(Δ²θ), with the coefficients taken at the half-way point.
- `cut_avg` is the same, plus cell-averaged mass and cell-averaged pitch coefficients (3-point Gauss). The [archive](t376_helium_debt_checks.json) used nodes over ±one full cell width. The driver now uses half-widths with a moment test. The [T-381 rerun](t381_t376_rerun.json) changes the finest average from 8.561859 to 8.562164 s and ash from 0.052329 to 0.052331. Midpoint, staircase and the 1,326.40 MW reprice are unchanged.

Meshes 1, 2 and 3 are 224×320, 448×640 and 896×1,280 cells (1.13 M live cells on mesh 3, about 22 CPU s each). The clock is 0.028723 s, P_H is 0.731881, and τ_allow = 0.05/(aP_H) = 8.18073 s.

**Controls.**
- **Staircase.** The staircase reproduces T-362's archived mean exits on meshes 1 and 2 to 3.5e-11 and 5.6e-11 (relative).
- **Particle flux.** Flux out per injected particle is 1 within 7e-10 on every run.
- **Sphere test.** The loss region is u ≥ 2, checked against the 1-D integral (17.2023 clocks):

| Treatment | Mesh 1 | Mesh 2 |
|---|---|---|
| `cut_mid` | −0.035% | −0.008% |
| `cut_avg` (archived, both corrected errors <1%) | −0.041% | −0.009% |
| `staircase_mid` | +8.4% | +1.35% |

The cut treatments pass the 1% mark. The staircase does not: its boundary error is first order.

| Treatment | Mesh 1 (s) | Mesh 2 (s) | Mesh 3 (s) | Extrapolated (s) | Ash at the finest / extrapolated value |
|---|---|---|---|---|---|
| `staircase_mid` (T-362 rule) | 9.2636 | 8.8545 | 8.6998 | first order 8.5450; observed order 1.40, Richardson 8.6056 | 0.05317 / 0.0522–0.0526 |
| `cut_mid` | 8.5668 | 8.5648 | 8.5623 | (converged: steps −0.024%, −0.029%) | 0.05233 |
| `cut_avg` (T-381) | 8.565223 | 8.564353 | 8.562164 | converged within 1% | 0.052331 |
| T-362 archive (staircase, meshes 1–2) | 9.2636 | 8.8545 | — | first order 8.4454 | 0.0516 |

- **Verdict by the audit's pass mark.** The independent values (cut, mesh 3) and the extrapolated values (staircase with mesh 3) span 8.545–8.606 s. They agree within 0.71% and are all at least 4.4% above τ_allow, so x = 2 is **excluded**. The verdict would flip only if the lifetime were 4.45% shorter, against 3.13% in T-362.
- **Principal lifetime** (cut, mesh 3): 297.04 clocks = 8.532 s, 0.35% under the mean exit.
- **Why T-362 read low.** The staircase converges at observed order about 1.4, so the first-order step 2τ₂ − τ₁ over-corrects. T-362's 8.4454 s is 1.4% under the converged 8.56 s.
- **What is not recomputed.** T-362's caps (coincident 1.657, separated 1.985) rest on the same first-order extrapolation at x = 1.5, 1.75 and 2. If x = 1.75 is understated by the same 1.4%, the separated cap moves down by about 0.006 (hand estimate, U).
- **Scope.** Same model as T-362: axial loss only, trace ions only, one rate, no electron scattering of helium.

## Check 3 · Coincident capped row repriced at the refined cap

The method is T-350's ledger with T-362's coincident host and fuel knots (x = 1, 1.5 added), κ = 0 (the most favourable setting for every price). The least P_ext search runs on a grid that includes the cap endpoint, followed by Nelder–Mead. A5 is optimised separately for each anchor. As a control, at the original cap of 1.67912 the search gives 1,281.10 MW, against T-362's 1,281.11 MW (−0.015 MW, from the added endpoint), and A5 0.713895 / 0.696431 to 4e-11.

| Cap x_max | Least P_ext (MW) | H2 (< 1,042.1 / 992.1) | B4 (≤ 789.5 / 739.5) | D3 (≤ 750) | A5 (≥ 1.10), anchor 0 / 50 |
|---|---|---|---|---|---|
| 1.67912 (mesh 1–2, before) | 1,281.10 at T_e 30, x at the cap | fails / fails | fails / fails | fails / fails | 0.7139 (T_e 32.07) / 0.6964 (32.10): fail |
| 1.65740 (mesh 2–3, after) | **1,326.40** at T_e 30, x at the cap | fails / fails | fails / fails | fails / fails | 0.7006 (T_e 31.71) / 0.6840 (31.74): fail |

The tighter cap costs 45.3 MW. The nearest mark, H2 at anchor 0, is missed by 284 MW. A5 is missed by about 0.40.

## Check 2 · Matched-handoff L3 at x = 2

Not run. Check 1 landed 4.7% from the limit, outside the 3% trigger.

## Forecasts (chair, sealed)

| Forecast | Odds | Outcome |
|---|---|---|
| Separated x = 2 stays excluded (ash above 0.05 at the finer mesh) | 55% | **HIT** (0.0523) |
| All four products still fail after the reprice | 95% | **HIT** |

## Wording corrected in place (audit W items)

- `findings/t350_plant_ledger.md`: plug β now runs from 0.651 (F) and 0.675 (S) up to 0.77.
- `findings/t362_helium_debt.md`:
  - knot gate reproduced to rounding (2.55e-15), not bit for bit;
  - A5 optima are off the 30 keV floor;
  - the step-doubling P_H shift is 0.001045 and is reported, not gated;
  - coincident price, table row, cap note and forecast line now at 1,326 MW and the refined cap;
  - x = 2 paragraph carries this test's value.
- `findings/t360_plain_tandem_alpha_exit.md`: the S no-stress bound 0.9978 is set against the T-362 requirement 0.997344.
- T-362 lab row (464): the same items.

Files:
- `scripts/t376_helium_debt_checks.py`
- `tests/test_t376_helium_debt_checks.py` (5 tests pass)
- `findings/t376_helium_debt_checks.json`
- per-unit cache in `logs/t376/`
