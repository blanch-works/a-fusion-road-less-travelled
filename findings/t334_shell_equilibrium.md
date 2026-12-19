# T-334 · Does a regularised hollow ("thin shell") FRC equilibrium exist with the promised orbit protection?

**No branch passes (0 of 16).** By the rule set before the run, the family's orbit-protection claim stops.

**Plain words.**
- **The two key conditions exclude each other.**
  - A wide low-field interior needs a flat pressure plateau: large j or small δ.
  - A flat plateau carries the pressure, and so the alpha births, out to near the separatrix. There the flux is close to zero, and a 3.5 MeV alpha can reach the +B₀ throat.
  - Peaking the pressure at the null bars the births, but it brings back field in the interior.
  - Barring reaches ≥ 90% only at j = 2, δ = 0.05 (93.5%). That branch has only 33% low-field area.
  - Every branch with ≥ 50% low-field area bars only 56–87% of births.
- **The current-sheet and drift tests fail together from j = 4 upward.** The current gathers into a layer at the separatrix 0.8–9.6 mm wide, under 2 thermal ion Larmor radii (10 mm). There, at 1% of peak density, J/(e n_e) is 1.2–9.4 times the electron thermal speed.
- **Two conditions never fail.**
  - Every branch has one null: a single O-point near r = a/√2 (x = 0.7069–0.7071), with no negative-y or off-midplane minimum.
  - The wall (my flux-conserver assumption) lies well outside the 1.154 m equatorial swing.
- **Elongation hardly matters.** E = 5 and E = 10 agree to a few per cent on every condition.
- **Even the unresolved rows are denied.** Four branches miss a resolution criterion at N ≤ 40, but each fails barring, current sheet and drift at every one of its last three N.

**Forecast (chair, before the run).**
- A regular one-null solution with |B| ≤ 0.05 B₀ over half the midplane area somewhere in the grid, 60%: **HIT**. All δ = 0.01 rows with j ≥ 4 have it; it is resolved at j = 4, and at j = 8 for E = 5.
- All conditions together, 30%: **no pass**.
- Most likely failure, birth barring: **HIT**. It fails in 14 of 16 branches, including every branch with the low-field area.
- Next most likely, the wall swing: **MISS**. The wall never fails. The second failure is the current sheet, together with the electron drift, from j = 4 up.

## Method

**Domain.** The solve covers only the inside of the separatrix, on the fixed Hill ellipse ψ = 0, with a = 1 m, c = E a and B₀ = 3.5 T. It uses scaled coordinates x = r/a and s = z/c on the half disc, even in s.

**Basis.**
- ψ = x²(1 − x² − s²) Σ c_lk Re((x + is)^{2l}) P_k^{(0,2l)}(2ρ² − 1), with l + k ≤ N.
- This Zernike-type basis spans the same space as the briefed x^{2m}s^{2n} with m + n ≤ N, and Hill is its first element.
- I first tried the Chebyshev product form. It was too ill-conditioned on the disc to factor at N = 12.
- The Zernike stiffness condition number is 3.6e5 at N = 12 and 1.5e7 at N = 24.

**Discretisation.**
- Ritz–Galerkin with weight 1/r: the stiffness is symmetric positive definite, and Δ* acts exactly on the polynomials.
- Polar Gauss–Legendre quadrature with (4N + 48)² nodes on the quarter disc.

**Nonlinear solve.**
- Newton on (c, λ), with Δ*ψ = λ r² P′(y), y = ψ/ψ_null and B_z(a, 0) = B₀.
- The eigenvalue gives p₀ = λ(−ψ_null)/μ₀.
- The null is stationary, so ∂ψ_null/∂c = φ(null).
- Picard with under-relaxation failed. At δ = 0.01, j = 2 the change was still 0.245 after 4000 iterations, with 7 spurious nulls.

**Continuation.** At N = 16 I used the homotopy P = (1 − t)P_{j0} + tP_{j1}. It runs from Hill (j = 1, exact for any δ) through j = 2, 4, 8, 16, and each step converged in 3 homotopy steps.

**Resolution ladder.**
- N = 16, 18, …, 40, until every retained diagnostic changes by < 1% from N − 2 and the strong residual is ≤ 1%.
- Then quadrature doubling at the final N.

| Gate | Result |
|---|---|
| Linear profile (δ = 1) returns c₀₀ only and T-231's ψ | **PASS** at E = 5 and 10. ψ to 4e-13 (N 12) and 2.5e-12 (N 24); other coefficients ≤ 8.5e-13; p₀ against T-231 p_max to 5e-12, in T-231's CODATA μ₀ (my 4π×10⁻⁷ differs by 1.3e-10). |
| Basis derivatives against finite differences; stiffness symmetric and positive definite | **PASS** (tests). |
| Quadrature doubling at the final N | ≤ 7.7e-7 change in every retained diagnostic. Exception: E 10, δ .05, j 16, where the doubled-quadrature Newton did not converge. |
| N → N + 2 < 1% and strong residual ≤ 1% | 12 of 16 resolved (see the table). |
| Strong residual < 1e-8 (brief) | Met only at E 5, δ .05, j 2 (2.7e-9). Other j = 2 rows: 1.1e-8 to 2.5e-7. j ≥ 4: 4e-3 to 5e-2 at N ≤ 40, because a thin edge layer converges only algebraically in N. |

## Pass conditions per branch

Column key:
- **Res.**: strong-form residual.
- **ΔN**: largest change from N − 2.
- **Low B**: midplane area fraction with |B| ≤ 0.05 B₀.
- **Layer**: narrowest midplane half-maximum |J| layer; the test is ≥ 2ρ_i = 10.1 mm.
- **Wall**: swing radius / wall radius (m).
- **v_d/v_te**: maximum down to 1% density.
- **B_t/B₀**: tangential field on the separatrix, min–max.

The one-null condition passes in every branch (nulls = 1), so it has no column.

| E | δ | j | N | Res. | ΔN | Low B ≥ 0.5 | Layer | Barred ≥ 0.9 | Wall | v_d/v_te < 1 | B_t/B₀ | Status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | .01 | 2 | 18 | 1.6e-8 | 0.0% | 0.4999 ✗ | 28.1 mm ✓ | 0.872 ✗ | 1.154 / 2.47 ✓ | 0.60 ✓ | 0.002–1.000 | resolved, fail |
| 5 | .01 | 4 | 22 | 7.6e-3 | 0.2% | 0.664 ✓ | 5.2 mm ✗ | 0.664 ✗ | 1.154 / 4.25 ✓ | 1.62 ✗ | 0.006–1.000 | resolved, fail |
| 5 | .01 | 8 | 32 | 9.9e-3 | 0.8% | 0.634 ✓ | 1.8 mm ✗ | 0.592 ✗ | 1.154 / 7.42 ✓ | 5.23 ✗ | 0.012–1.000 | resolved, fail |
| 5 | .01 | 16 | 40 | 3.3e-2 | 1.7% | 0.556 ✓ | 0.8 mm ✗ | 0.559 ✗ | 1.154 / none ✓ | 9.33 ✗ | 0.021–1.000 | unresolved; barred, sheet and drift fail at the last 3 N |
| 5 | .05 | 2 | 18 | 2.7e-9 | 0.0% | 0.326 ✗ | 38.3 mm ✓ | 0.935 ✓ | 1.154 / 2.11 ✓ | 0.45 ✓ | 0.001–1.000 | resolved, fail (low B only) |
| 5 | .05 | 4 | 18 | 4.1e-3 | 0.2% | 0.301 ✗ | 9.6 mm ✗ | 0.786 ✗ | 1.154 / 3.03 ✓ | 1.19 ✗ | 0.004–1.000 | resolved, fail |
| 5 | .05 | 8 | 26 | 7.6e-3 | 0.5% | 0.258 ✗ | 3.6 mm ✗ | 0.701 ✗ | 1.154 / 3.88 ✓ | 1.62 ✗ | 0.007–1.000 | resolved, fail |
| 5 | .05 | 16 | 36 | 8.1e-3 | 0.2% | 0.239 ✗ | 1.5 mm ✗ | 0.655 ✗ | 1.154 / 4.80 ✓ | 5.26 ✗ | 0.012–1.000 | resolved, fail |
| 10 | .01 | 2 | 18 | 2.5e-7 | 0.0% | 0.500 ✓ (at the threshold) | 28.1 mm ✓ | 0.873 ✗ | 1.154 / 2.45 ✓ | 0.60 ✓ | 0.001–1.000 | resolved, fail (barred only) |
| 10 | .01 | 4 | 22 | 7.7e-3 | 0.4% | 0.663 ✓ | 5.2 mm ✗ | 0.664 ✗ | 1.154 / 4.21 ✓ | 1.62 ✗ | 0.004–1.000 | resolved, fail |
| 10 | .01 | 8 | 28 | 2.1e-2 | 2.1% | 0.619 ✓ | 1.8 mm ✗ | 0.593 ✗ | 1.154 / 12.5 ✓ | 5.21 ✗ | 0.009–1.000 | unresolved; barred, sheet and drift fail at the last 3 N |
| 10 | .01 | 16 | 32 | 5.4e-2 | 2.5% | 0.535 ✓ | 0.8 mm ✗ | 0.561 ✗ | 1.154 / none ✓ | 9.36 ✗ | 0.017–1.000 | unresolved; same |
| 10 | .05 | 2 | 18 | 1.1e-8 | 0.0% | 0.326 ✗ | 38.3 mm ✓ | 0.935 ✓ | 1.154 / 2.10 ✓ | 0.45 ✓ | 0.001–1.000 | resolved, fail (low B only) |
| 10 | .05 | 4 | 18 | 4.1e-3 | 0.1% | 0.300 ✗ | 9.6 mm ✗ | 0.787 ✗ | 1.154 / 3.00 ✓ | 1.19 ✗ | 0.002–1.000 | resolved, fail |
| 10 | .05 | 8 | 26 | 7.6e-3 | 0.4% | 0.257 ✗ | 3.6 mm ✗ | 0.702 ✗ | 1.154 / 3.84 ✓ | 1.62 ✗ | 0.004–1.000 | resolved, fail |
| 10 | .05 | 16 | 34 | 1.0e-2 | 0.9% | 0.239 ✗ | 1.5 mm ✗ | 0.656 ✗ | 1.154 / 4.91 ✓ | 5.24 ✗ | 0.009–1.000 | unresolved (quadrature doubling did not converge); same |

**Notes on the table.**
- **The j = 2, δ = 0.01 rows sit on the low-field threshold** (0.49991 at E = 5, just at 0.500 at E = 10). Read both as "at the threshold"; both fail barring anyway.
- **Two rows have no wall radius.** In the two j = 16, δ = 0.01 rows (still unresolved) the midplane ⟨β⟩ is 1.015 and 1.055, so the flux-conserver relation gives no radius. The wall condition then counts as met (wall at infinity).
- **Peak pressure.** p₀/(B₀²/2μ₀) is 1.000–1.006 in every resolved branch and 1.011–1.064 in the unresolved ones.
- **Tangential field on the separatrix.** In every branch it runs from B₀ at the waist (the normalisation) to 0.1–2% of B₀ at the tips. A non-Hill interior changes the profile in between. The brief asked only for the minimum and maximum, so an external coil set would have to be fitted per branch.

## Assumptions (mine, labelled)

- **Exterior.** Uniform +B₀ outside the separatrix on the midplane, ψ = B₀(r² − a²)/2. This is the note's throat convention, used for the swing and the throat test.
- **Wall.** A flux conserver at r_w = a/x_s, with x_s² = 2(1 − ⟨β⟩) and ⟨β⟩ the midplane-area average of p/(B₀²/2μ₀). This is the Steinhauer Eq 9 relation. Hill gives 1.22 m.
- **Current sheet.** A midplane half-maximum layer of |J_φ| narrower than 2 thermal ion Larmor radii (2.5 amu, 12 keV, B₀; 5.0 mm each). Resolution is judged separately, by the residual.
- **Drift.** J_φ/(e n_e), with n_e = p/(2T) and T_e = T_i = 12 keV, over points with p ≥ 1% p₀, on the midplane and on a 301 × 602 grid.
- **Barring.** Births are isotropic and weighted by p² dV. A birth is accessible iff u = v_φ/v ≥ (−ρ_t/2 − ψ/(B₀ρ_t))/r, with ρ_t = ρ_α(3.5 MeV, B₀) = 0.0770 m.
- **Swing.** u = +1 births on the midplane with p ≥ 1% p₀.
- **Null count.**
  - Method: cells of the 301 × 602 full-disc grid where both B_r and B_z change sign, clustered.
  - What would count as failures: ψ > 0 inside would be a negative-y region, and y > 1 would be a deeper off-midplane minimum.
  - Neither occurs: y ≤ 1 − 7e-7 everywhere.

## Cost

- **Production:** 30 CPU-minutes (1812 s process time, 2 BLAS threads), about 26 min wall on the idle CPU slot.
- **Lost run:** an earlier full run was lost to the 5-hour cut-off before its first per-family checkpoint. Checkpoints are now per branch.

## Stage 1 (cylinder, the note's hand numbers; unchanged)

Gates in `t334_stage1.json`:
- proton-row Δ 0.2225 m;
- alpha r₁ 0.3924 m and Δ 0.1539 m;
- step and ramp gaps 0.074 and 0.147 m;
- 24.4% of the needed outward flux inside the step radius;
- swing 0.227 m;
- throat share 1.92%.

The regularised cylinder has one null and 63–66% low-field area.

## Files

[Script](../scripts/t334_shell_equilibrium.py) (`stage1`, `stage2` modes) · [Tests](../tests/test_t334_shell_equilibrium.py) · [Data](./t334_shell_equilibrium.json) · [Stage 1 data](./t334_stage1.json)
