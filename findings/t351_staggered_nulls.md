# T-351 · Staggered-null magnetic insulation: does turning the pole axis with depth halve the radial heat conductance?

**Kill.** At every compression snapshot the twisted field's lower bound on conductance is above half the aligned field's upper bound.
- Turning the pole axis through a quarter turn across the outer third cuts the radial heat conductance by only **2–8%**. The target was a factor of two.
- Where the bounds close (C = 1–4), twisted/aligned = 0.93–0.96.
- At C = 12.5 the bounds are still 21–27% apart, but they already exclude a factor of two (twisted lower / aligned upper = 0.77).
- At the uncompressed Langendorf & Hsu target the equivalent excess conducting area is 0.0094–0.0095, which also fails the desk's 0.005 mark.

Two of the desk's marks are met:
- Magnetic diffusion is slow enough at every snapshot: τ_η is 59–7,760 times the compression time.
- The desk's exact claim holds: with a radial temperature the conductance bound is identical for both fields (difference 0 to the last bit).

**Plain words.**
- On every sphere the field B = b n × r is tangent to the sphere and vanishes only at the two poles, where r lies along n. There the plasma conducts as if unmagnetised.
- Away from the poles, κ⊥(|B|) varies smoothly with sin θ. Most of the radial heat therefore crosses the field everywhere at roughly the shell-averaged κ⊥, and the poles carry a small extra share.
- That share is all the twist can remove. In the aligned field the poles make straight radial pipes. Twisting them makes the pipes curved, and heat still follows them.
- The bound with a purely radial temperature, which only sees the shell-averaged κ⊥, is the same for both fields. It lies within 0–8% of the converged answer.

## Setup

- **Shell.** 2R/3 < r < R, isothermal faces.
- **Field.** B = b n(r) × r with constant b, normalised to B_rms over the shell.
  - Aligned: n = ẑ.
  - Twisted: n turns linearly from ẑ at the inner face to x̂ at the outer face (a quarter turn).
- **Conduction.** K = κ⊥I + (κ∥ − κ⊥)B̂B̂, no Hall term. Braginskii electrons plus ions (Z = 1, NRL lnΛ, mass 2.5 u), with κ⊥ set by the local |B|, so the poles conduct at κ∥.
- **Snapshots.** Langendorf & Hsu case 2 (Table I, p. 6): R₀ 3.5 cm, Tᵢ = Tₑ = 100 eV, 0.06 kg/m³. We adopt their flux-averaged azimuthal field of 10.8 T (Eq. 17, p. 3) as our shell RMS field and impose frozen flux B ∝ C², T ∝ C², ρ ∝ C³, R ∝ 1/C at C = 1, 2, 4, 8, 12.5.
- **Upper bound.** G ≤ ∫∇T·K∇T at unit ΔT. The trial is the isotropic profile T₀(r) plus 8 radial bubbles × real Y_ℓm.
- **Lower bound.** 1/G ≤ ∫j·K⁻¹j at unit flux. The trial is r̂/(4πr²) plus A(θ, φ) r̂/r² plus poloidal and toroidal divergence-free fields (8 radial functions each, ℓ ≥ 1).
- **Trial spaces.** Enlarged over ℓ = 0, 1, 2, 4, 8, 12, 16. At ℓ = 16 there are 2,312 unknowns for the upper bound and 4,896 for the lower.
- **Quadrature.** At each of 12 radial Gauss nodes the angular grid is aligned with n(r), so the poles sit on the grid's own poles. θ uses composite Gauss panels graded down to 10⁻⁴ rad at both poles; φ uses 48 points. The bounds therefore resolve pole widths down to 1/x_e ≈ 10⁻³ at C = 12.5.
- **Diffusion.** τ_η = ∫B²/2μ₀ dV / ∫η⊥J² dV, with J = (b/μ₀)[2n + r n′ − r(n′·r̂)r̂], so ∂ᵣn is in curl B. η⊥ = 1.03×10⁻⁴ lnΛ/T_eV^1.5 Ω m. Compared with the compression time R/(55 km/s).

## Gates (all pass)

| Check | Result | Target |
|---|---|---|
| Isotropic κ, aligned and twisted: both bounds against 4πκ/(1/rᵢ − 1/R) | ≤ 9×10⁻¹⁶ | 1e-10 |
| Null limit κ⊥ → κ∥ (twisted field present) | ≤ 1×10⁻¹⁵ | 1e-10 |
| Rigid rotation of the whole field by 0.7 rad, aligned / twisted, ℓ ≤ 8 | 0 / ≤ 1.9×10⁻⁹ | 1e-8 |
| Upper ≥ lower | every case | — |
| Quadrature doubled (24 radial, 16 per θ panel, 72 φ), ℓ ≤ 8 | ≤ 3×10⁻⁹ | — |
| Radial basis 8 → 12, ℓ ≤ 8 | upper 1×10⁻⁶, lower 8×10⁻⁵ | — |
| Desk claim: radial-T upper bound twisted / aligned − 1 | 0 at every C | exact |
| Tests | 3 pass: harmonic orthonormality and gradients against finite differences, isotropic exact and bound ordering, radial-T invariance | — |

## Results at ℓ = 16

G in W/K; the bracket is [lower, upper].

| C | R (mm) | T (eV) | x_e at B_rms | Aligned G | Twisted G | Twisted / aligned (where closed) | Twisted lower / aligned upper | Excess area, twisted | τ_η / t_comp (twisted) | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 35 | 100 | 6.9 | [1.620, 1.634]×10²⁶ | [1.512, 1.517]×10²⁶ | 0.93 | 0.925 | 0.0094–0.0095 | 59 | kill (factor two and area) |
| 2 | 17.5 | 400 | 26 | [7.70, 7.80]×10²⁶ | [7.39, 7.45]×10²⁶ | 0.96 | 0.947 | 0.0031–0.0033 | 225 | kill (factor two) |
| 4 | 8.75 | 1,600 | 100 | [2.368, 2.413]×10²⁷ | [2.264, 2.308]×10²⁷ | 0.96 | 0.938 | 0.0013 | 855 | kill (factor two) |
| 8 | 4.4 | 6,400 | 381 | [4.23, 4.56]×10²⁷ | [4.00, 4.41]×10²⁷ | (gap 8% / 10%) | 0.878 | 0.0002–0.0003 | 3,270 | kill (factor two) |
| 12.5 | 2.8 | 15,600 | 905 | [4.97, 6.01]×10²⁷ | [4.64, 5.89]×10²⁷ | (gap 21% / 27%) | 0.772 | 5×10⁻⁵–7×10⁻⁵ | 7,760 | kill (factor two) |

Notes on the table:
- The aligned τ_η is 3.7 times the twisted value: the twist adds current.
- The excess area is (G − G_ref)/G_unmag. G_ref = 4πκ⊥(B_rms)/(1/rᵢ − 1/R) is the no-null reference and G_unmag = 4πκ∥/(1/rᵢ − 1/R).
- At C = 1 the field is only weakly magnetising (x_e 6.9), so the excess area fails the desk's 0.005 mark on both fields (aligned 0.013–0.014).

**How the bounds converge.**
- The upper bound barely moves with ℓ. The radial-T value is within 0–8% of the ℓ = 16 value, and the twist enters the upper bound only through ℓ ≥ 2.
- The lower bound starts at the series (harmonic-mean) value and climbs. It is slowest where the poles are narrow (C = 8, 12.5): resolving a pole of width 1/x_e needs ℓ ≫ 16.
- The open gap at high C does not touch the verdict.

## Pass and kill marks (desk, kill round row "N · 06")

- **Pass** needs, at every snapshot: upper twisted ≤ ½ lower aligned, excess area ≤ 0.005, and τ_η > R/(55 km/s). The factor-two test fails at every C and the area test fails at C = 1.
- **Kill** if lower twisted > ½ upper aligned, or if the area or diffusion test fails.
  - The factor-two kill holds at all five snapshots (0.77–0.95 against 0.5).
  - The area kill holds at C = 1.
  - Diffusion passes everywhere.
- **Deferred** only if the bounds still straddle the cut at ℓ = 16. They do not.

**Forecasts** (chair, before the run):
- Twisted upper ≤ half the aligned lower, 10%: **HIT.** The ratio is 0.94–1.18 against 0.5.
- Twisted and aligned conductance agree within 25% once the bounds close, 60%: **HIT.** 4–7% at C = 1–4.
- Bounds still overlap at ℓ = 16, 30%: **HIT.** The verdict is decided at every snapshot. The twisted and aligned intervals overlap each other only at C = 8 and 12.5, where the gaps are 8–27%.
- The desk's exact-invariance claim for the radial-temperature trial holds to rounding, 90%: **HIT.** The difference is exactly 0.

## Readings (mine, labelled)

- **Twist profile.** "Smooth quarter-turn" is read as a constant twist rate (linear in r), which spreads the turn evenly over the shell. A smoothstep profile was not run.
- **Ions included.** The row does not name species. Ions are unmagnetised at C = 1 (x_i ≈ 0.15) and add a nearly isotropic floor of about 7% of κ_e∥ (my estimate). This floor does not depend on the nulls, so it can only shrink the twisted/aligned contrast.
- **b normalisation.** B_rms is over the shell volume. The 10.8 T is applied to the shell, not to the full 3.5 cm target.
- **T-240.** The row says "extend `t240_pulse.py`", but that script holds only the 0-D burn and dwell, so the solver is standalone. Its compression ladder is the row's frozen-flux rule.
- **Not tested:** relaxation or reconnection of the field during compression, flux-limited conduction (the row asks for that check separately before any yield claim), and the jet-liner hydrodynamics.

## Cost and files

174 CPU-s: 27 s of gates and 29 s per snapshot, inside the 4 CPU-minute cap. One 56 s timing smoke run with scipy's harmonics came first and was replaced by a vectorised recurrence; the numbers agree to 2×10⁻⁶.

[Script](../scripts/t351_staggered_nulls.py) · [Tests](../tests/test_t351_staggered_nulls.py) · [Data](./t351_staggered_nulls.json) · [Seat A](../notes/council18_seat_A.md) · [Kill round](../notes/council18_kill_round.md)
