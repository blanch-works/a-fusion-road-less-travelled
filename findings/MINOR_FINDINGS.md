# Minor Findings, Literature Errata & Benchmark Catches

A structured ledger of smaller analytical catches, published-paper approximations/errata, and boundary traps discovered while auditing primary fusion literature and building verification benchmarks.

---

## MF-001 — Omitted Spherical `cot(θ)` Drift in `Mesa Dame, Ochs & Fisch (2025)` Eqs. (12)–(14) {#mf-001}

- **Status:** `VERIFIED` *(2026-12-06 — independently verified to `< 10⁻¹²` via Shen Legendre-Galerkin conformal map `μ = tanh(s)` in [`src/opentrap/falpha_semi.py`](../src/opentrap/falpha_semi.py), audited by Sol High, and locked in automated Gate G3 regression tests [`tests/test_legendre_falpha.py`](../tests/test_legendre_falpha.py): `test_g3_exact_analytical_R_3_over_2`, `test_g3_mf001_8digit_references_and_wkb_discrepancy`, `test_g3_baldwin_large_R_monotone_convergence`.)*
- **Date Logged:** 2026-12-06
- **Source Paper:** A. Mesa Dame, I. E. Ochs, and N. J. Fisch, *"Energy spectrum of lost alpha particles in magnetic mirror confinement,"* *Physics Letters A* **552**, 130631 (2025). Local copy: [`papers/MesaDame_Fisch_2025_Mirror_DT_Spectrum_PPPL.pdf`](../papers/MesaDame_Fisch_2025_Mirror_DT_Spectrum_PPPL.pdf).
- **The Catch:**
  - Starting from the exact spherical pitch-angle diffusion operator `L_μ = (∂/∂μ)[(1 - μ²) ∂f/∂μ]` (`μ = cos θ`), transforming to polar angle `θ` yields the spherical Laplacian `(1/sin θ) ∂/∂θ [sin θ ∂f/∂θ] = ∂²f/∂θ² + cot(θ) ∂f/∂θ`.
  - In **Eq. (12)**, Mesa Dame et al. drop the `cot(θ) ∂f/∂θ` geometric drift term and treat Eq. (12) as a flat 1D heat equation `∂f/∂t = ν(x) ∂²f/∂θ²`, leading to the drift-free Monte-Carlo random walk `dθ ~ N(0, 2ν dt)` in **Eq. (14)**.
  - Their geometric-optics WKB approximation (**Eq. 22 & Eq. 32**, `λ_k = (k + 1/2)² π² / (arcsin μ_b)²`) makes the *exact same* flat-angle approximation—so their Monte Carlo and WKB curves agree tightly in Figs. 7–8 while both systematically overestimating the true lowest Dirichlet eigenvalue `λ_0` of Eq. (10)!
- **Verified Quantitative Discrepancy (Zero-Potential Loss Cone `μ_b = √(1 - 1/R)`):**

| Mirror Ratio `R` | Exact Legendre `λ_0` (`opentrap`) | Mesa Dame WKB `λ_0` | Relative Error | `λ_0 ln(R)/2` (Exact → `1⁺`) |
|---:|---:|---:|---:|---:|
| `3/2` *(exact analytic `1 - 3μ²`)* | `6.00000000` | `6.57973627` | **+9.7%** | `1.2164` |
| `2` | `3.47673320` | `4.00000000` | **+15.1%** | `1.2050` |
| `5` | `1.45744868` | `2.01287260` | **+38.1%** | `1.1728` |
| `6` | `1.30285103` | `1.86480963` | **+43.1%** | `1.1672` |
| `50` | `0.57097113` | `1.20906244` | **+111.8%** | `1.1168` |
| `10⁴` | `0.23039` | `1.0128` | **+339.6%** | `1.0610` |

- **Analytical Backing from `Baldwin (1977)`:** Baldwin (1977) derives the exact large-`R` asymptotic limit `λ_0 → 2 / ln(R)`. Using the conformal map `μ = tanh(s)`, `-d²ψ/ds² = λ sech²(s) ψ` on `[-s_b, s_b]` proves `λ_0 ~ 1/s_b = 2/ln(4R) → 2/ln(R)` in two lines, and `opentrap` confirms `λ_0 ln(R)/2` decreases strictly monotonically toward `1⁺` from `R = 10` through `R = 10⁶`, while Mesa Dame's WKB diverges linearly with `ln(R)`.
- **Practical Consequence:** A mathematically correct Fokker–Planck PDE solver (or proper Itô SDE `dμ = -2νμ dt + √(2ν(1 - μ²)) dW`) will NOT match Mesa Dame Figs. 7–8 at moderate-to-high mirror ratios (`R ≥ 5`). Our `opentrap` benchmark suite validates against exact Dirichlet Legendre eigenvalues.

---

## MF-002 — Asymptotic `p-B¹¹` Anti-Diffusion Sign Flip (`Z_⊥ < 0`) in `Mesa Dame (2025)` Eq. (8) {#mf-002}

- **Status:** `VERIFIED` *(2026-12-06 — Mesa Dame Table 1 reproduced to printed precision for both `p-B¹¹` and `D-T`, Eq. (8) sign flip verified at `x = 0.233`, and full Rosenbluth–Landau Eq. (7) verified strictly positive with exact Chang–Cooper Maxwellian zero-flux `< 10⁻¹²` in [`tests/test_legendre_falpha.py`](../tests/test_legendre_falpha.py): `test_g3_n16_mesa_dame_table1_reproduction`, `test_g3_mf002_eq8_antidiffusion_vs_eq7_positive`, `test_g3_n16_maxwellian_zero_flux_and_conservation`.)*
- **Date Logged:** 2026-12-06
- **Source Paper:** Mesa Dame, Ochs & Fisch (2025), Table 1 & Eq. (8).
- **The Catch:**
  - The asymptotic trace-alpha expansion (`x_i ≫ 1, x_e ≪ 1`) gives `Z_⊥(x) = Z_i⊥ + Z_e⊥ x - 1/(2 x²)`.
  - For D–T, `Z_⊥(x)` stays positive down to `x = 0.0595`. For **`p-B¹¹`** (Table 1: `Z_i⊥ = 9.1924`, `Z_e⊥ = 0.1222`, reproduced only with integer mass ratios `1:11:4` and `m_e/m_p = 1/1836.15`), `Z_⊥(x)` turns **negative (`ν(x) < 0` — unstable anti-diffusion!) below `x = 0.233`**.
  - Furthermore, for `p-B¹¹` (`T_p = 300 keV, T_a = 2.9 MeV`), thermal protons reach `x_p = 1` at `x = 0.643` (so even at birth `x = 1`, `x_p = 1.55`, violating `x_i ≫ 1`).
- **Practical Consequence:** Any `p-B¹¹` mirror Fokker–Planck solver MUST implement the full Rosenbluth–Landau `erf`/`slp` operator (**Eq. 7**), never the asymptotic Eq. (8).

---

## MF-003 — Mirror Loss-Cone Clipping of Spin-Polarised Alpha Inversion (`Parisi, Diallo & Cook 2026`) {#mf-003}

- **Status:** `PRELIMINARY` *(spotted by Opus 5.5; N-8 parked under D21)*
- **Date Logged:** 2026-12-06
- **Source Paper:** J. F. Parisi, A. Diallo, and J. W. S. Cook, *"Enhanced alpha channeling with spin-polarized fuel,"* `arXiv:2607.25313` (July 2026). Local copy: [`papers/Parisi_Cook_2026_Alpha_Channeling_Spin_Polarized_2607.25313.pdf`](../papers/Parisi_Cook_2026_Alpha_Channeling_Spin_Polarized_2607.25313.pdf).
- **The Catch:**
  - In a D–T tokamak, vector-aligned spin-polarised fuel produces a broad steady-state `∂f/∂v_⊥ > 0` inversion at outer pitch `|ξ| ≳ 0.76` (Eq. 13: `2ξ²/(1 - ξ²) > 3v³/(v³ + v_c³)`).
  - In a simple magnetic mirror with loss cone `μ_b0 = √(1 - 1/R)`, **the entire `|ξ| ≳ 0.76` inversion band falls inside the loss cone for `R ≤ 2.37`**, and even at `R = 5` (`μ_b0 = 0.894`) only the narrow sliver `0.76 < |ξ| < 0.894` remains trapped!
- **Practical Consequence:** Tokamak SPF alpha-channeling gains do not naively transfer to low-`R` magnetic mirrors; mirror calculations must solve the actual trapped-region distribution (though the mirror loss cone itself creates a complementary perpendicular ring inversion!).

---

## MF-004 — Published Formula Typos in `Ochs et al. (2022)` & Discrete-Grid Threshold Provenance in `Qin & Fisch (2026)` {#mf-004}

- **Status:** `VERIFIED` *(2026-12-06 — extracted from 300-dpi PDF renders by Fable 5.2 in [`notes/STAGE1_SUPPORT_DIGEST.md`](../notes/STAGE1_SUPPORT_DIGEST.md), independently verified by Neon in [`scripts/pb0d_check.py`](../scripts/pb0d_check.py), [`tests/test_pb0d.py`](../tests/test_pb0d.py), and [`tests/test_qin_fisch.py`](../tests/test_qin_fisch.py), and cross-checked by Sol High.)*
- **Ochs, Kolmes, Mlodik, Rubin & Fisch (2022, *Phys. Rev. E* 106, 055215; Erratum PRE 109, 049901 [2024]):**
  - **Eq. (A3):** Prints `m_f^(+1/2)` instead of the exact NRL/Landau `m_f^(-1/2)` (nil for protons, **factor of 4 error for alphas** in Eq. C1 collisional slowing-down partition!).
  - **Eq. (A7):** Prints `exp[(-√(1+t²) - 1)/x]` instead of `exp[-(√(1+t²) - 1)/x]` (as printed, `R(x)` fails to approach `1` as `x → 0`).
  - **Eq. (22) & Eq. (A5):** Print `α_f0` (should be `α_p0`) and `2/√φ` (should be `2/√π`).
  - **Independent `pb0d_check.py` Verification (`N-11` & `N-12`):** Erratum default (T-010): `T_b/T_e = 309.9/163.9 keV` at 300 keV, 15% B `τ_E* = 546 s` unchanneled, `245 s` at `η=0.5`, `155.9 s` at `η=1→p`. No ignition at `n_B/n_p ≤ 0.075`. Electron heating costs **`10.2×–16.3×`** as much per percent as boron heating. As first published: `161.6 s` at `η=1→p`, penalty `10.3×–16.6×`.** more damaging per percent than boron heating across the core burn window `[0.125, 0.225]`!
- **Qin & Fisch (2026, `arXiv:2609.07732v3`):**
  - Exact continuum bifurcation thresholds for Figs. 1, 2, and 5 (with converged Bessel sum `n_max ≥ 160` and integer masses `m_p = u, m_D = 2u, m_α = 4u`) are **`2.8817`** (Fig. 1, `iv = (5, 6) Ω_α`), **`0.214`** (Fig. 2, `iv = (7, 8) Ω_α`, matching plotted `Im = 0.0722` at `n_D/n_α = 0.20`), and **`0.6101`** (Fig. 5, `k_⊥ = 252.7 m⁻¹`). The printed thresholds `2.90`, `0.23`, and `0.62` correspond to the authors' first discrete sample grid point past each exact bifurcation.

<a id="mf-005"></a>
## MF-005 — Pratt & Horton (2006) · electron heat diffusivity in a tandem mirror

**VERIFIED arithmetic discrepancy under the stated conventions. Cause unresolved. Exclude the numerical calibration from design decisions.** [Original, pp. 3–4 and Appendix B](https://w3fusion.ph.utexas.edu/old-site/ifs/ifsreports/1126_Horton.pdf#page=3) · [T-266 input and saved arithmetic](t266_radial.json) · [consequences for the 300 m case](direction_d_screens.md#t-266--can-the-low-density-mirror-afford-radial-heat-loss).

Version check. The [journal copy](../papers/Pratt_Horton_2006_PoP13_042513.pdf#page=3) and logs/t266_pratt.pdf share SHA-256 43381b7716a784324f3be9a6dbf9ff20fe126d1e502aaba855680f746e82e3ba. The Eq. (3) factors and Table II entries on page 042513-3 match the UT-hosted copy above.

The fusion reactor column has n = 10²⁰ m⁻³, B = 3 T, Tₑ = 60 keV, a = Lₜₑ = 1.5 m, ρₛ ≈ 13 mm and βₑ ≈ 0.27. All diffusivities below are in m²/s.

| Path through the paper | Result |
|---|---:|
| Eq. (3), right side, c = 0.06, mean D–T mass throughout | 0.00840 using rounded inputs, 0.00857 in consistent SI |
| Eq. (3), left side, tabulated gyro-Bohm 24.3 multiplied by mₑ/(mᵢ βₑ), mean D–T mass | ≈0.0196 |
| Retain the D–T sound radius and substitute the proton mass only in the right-side prefactor | ≈0.0214 |
| Table II, electron-temperature-gradient entry | 0.24 |

The two forms of Eq. (3) need the same definition of the unscaled gyro-Bohm factor. Table II quotes distinct coefficients. Applying its gyro-Bohm coefficient of 2.8 to (0.013/1.5) × 20,000 gives about 485, also inconsistent with 24.3 on that reading. The smaller machine's Eq. (4) coefficient of 0.023 is reproduced with a proton prefactor and the listed deuterium radius. This is a clue to a convention, insufficient to establish the intended reactor mass or a decimal correction. The ratio 28 falls to about 11.2 under the mixed convention.

**Separate calibration check.** Section II B quotes about 1.5 keV for 3.3 MW radial heating. With uniform density, cylindrical area 2πaL and gradient Tₑ/a, Eq. (5) implies χ ≈ 0.73 at that point. Holding the Eq. (6) coefficient and profile convention fixed to 60 keV would give about 4.6. This conditional extrapolation tests internal consistency. It has no standing as a measured diffusivity or a proposed fix. Appendix B explicitly describes fitting Bohm and gyro-Bohm laws to L97 at an NSTX power point. It supplies no unique repair of the reactor ETG row. The empirical input is tokamak confinement, with an assumed equivalent current in Appendix A.

**Use.** Retain the raw audit. Discard both transferred losses as design inputs. Keep the independent power ceilings. Before adopting any part of the model require a bounded review of independent theory, regimes, radial heat measurements and what the extra work can decide. No claim about the rest of the paper follows.

## Other source checks

- [T-250 dipole](direction_d_screens.md), Tables 6 and 9. Simple inventory over conduction gives 3.99 vs 3.5 s and 5.66 vs 5.9 s. Regional definitions unresolved. Keep as an audit question.
- [Drake Fig. 3](../notes/council14_r1_opus.md), [Farengo Fig. 2](../notes/council13_round1_verdict.md) and [Carlson Eqs. 11–14](../notes/saturation_law_measured.md) have checks in their original records. See also the [classics](../notes/CLASSICS_DIGEST.md) and [Stage 1](../notes/STAGE1_SUPPORT_DIGEST.md) digests for source-specific issues. These pointers carry the confidence of the linked checks.
