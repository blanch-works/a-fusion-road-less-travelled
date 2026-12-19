# T-206 · Field product in two saved states

**PRELIMINARY.** Both instantaneous field identities passed. Both predictions for the shortcut missed. The result places no bound on its time average. Adding the raw product to the existing particle moments would require a derivation in consistent energy variables.

## What was tested

Restore the two T-200 checkpoints separately, with the recorded positions, velocities and weights plus the independently regenerated and fingerprinted electron rings. Check all six fluxes and five ion moments against the archived A100 sample at the same step. Use the production diagnostic grids reconstructed in double precision. Neither state advances. The snapshots are 174 steps apart and come from different histories. They do not form a time-matched gradient contrast.

For the solver's τ = 1 and βᵢ = βₑ = 0.15, define X = (2/βᵢ) times the grid average of Eᵧ δb. With the forward Fourier transform divided by the grid size, Eᵧ = −i kᵧ φ, G = Γ₀ − Γ₁ and C the CIC transfer function, the [pressure equation](../src/opentrap/lhd_box2d.py#L282) gives

    (1 + βₑ G) δb = (βₑ/2) [G φ − P̄ₑ/C²]
    X = −Σₖ Re(Eᵧ* P̄ₑ) / [C² (1 + βₑ G)].

The real part of Eᵧ* φ vanishes mode by mode. The expression uses the deposited disc moment P̄ₑ with its shape factor still present. The measured electric electron energy flux uses a ring average. In the continuous gyroangle limit their weights contain 2J₁(x)/x and J₀(x), respectively. They agree at x = 0 and can differ in the resolved band. The pressure equation alone therefore gives no universal multiple of Qₑ,E.

## [Results](t206_field_cross.json)

| State | Step | X on the grid | Qₑ,E | X / Qₑ,E | Relative error of −0.88 Qₑ,E |
|---|---:|---:|---:|---:|---:|
| Flat T-194 | 56,637 | −5.38072 × 10⁻⁴ | 4.61291 × 10⁻⁴ | −1.16645 | 24.56% |
| Gradient T-198 | 56,463 | −6.94557 × 10⁻⁴ | 5.70640 × 10⁻⁴ | −1.21715 | 27.70% |

Direct grid average, half-plane Parseval sum and pressure equation agree within 8 × 10⁻¹⁶ relative. An independent check evaluated G by angular quadrature, reconstructed the entire field from the pressure source on a full Fourier grid, then used a real-space dot product. All three synthetic wave tests passed. Spectra and independent code are mirrored under the T-206 backup on D.

As a check on compression bookkeeping, the isolated term 2 Σₖ G Re(Eᵧ* δb) divided by instantaneous Qₑ gives −0.18772 flat and −0.26082 with the gradient. Adding that term to Σₖ Re(Eᵧ* P̄ₑ)/C² and X closes the pressure equation. Summing absolute mode residuals and dividing by the sum of absolute X contributions gives 1.93 × 10⁻¹⁵ and 2.13 × 10⁻¹⁵. This checks the algebra in the solver. Inferring a net energy correction from that isolated term would require an independent particle energy transformation at finite orbit size.

Removing the C⁻² multiplier in the reconstruction gives −4.72354 × 10⁻⁴ and −6.09837 × 10⁻⁴. This identifies a dependence on the field convention. It does not identify the physically correct surface flux. The model uses an electrostatic E field with a pressure-balance δb and omits the ion electromagnetic current. A lab-frame energy statement needs either a consistent energy identity including magnetisation and storage or a comparison to a model which supplies the missing terms. The existing 1,001-sample files keep derived densities and folded moments. The full δb spectrum was available here through particle-state restoration.
