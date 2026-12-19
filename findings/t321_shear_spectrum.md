# T-321 · Can sheared counter-rotation stabilise the compensated return's interchange spectrum?

Deterministic CPU, about 45 minutes in total: a first launch was stopped after 18 of 52 variants, and the resumed run took 1,010 s.
- Data: [`t321_shear_spectrum.json`](t321_shear_spectrum.json).
- Code: `scripts/t321_shear_spectrum.py`. It imports the T-312 and T-318 modules unchanged.
- Tests: `tests/test_t321_shear_spectrum.py`, 5 passing.
- Specification: [`notes/t315_return_stability.md`](../notes/t315_return_stability.md) (Astra desk 1): §4, "U check" and the hydrodynamic equations, and §7 row 3.

**Model.** Incompressible cylindrical flute in conservative vorticity form for m = 1–40, using the note's equations:
- the rotation Ω(r), its vorticity gradient (W = 2Ω + rΩ′), the centrifugal density term rΩ²δρ and the curvature drive (2Cr/I)δp, with C 0.313 /m and I 343.2 m;
- p and ρ ∝ 1 − x⁴ (n_pk 5.94e19, p_pk 0.653 MPa);
- a free outer boundary with the Lagrangian total pressure across a thin finite-density edge layer (density floor 0.01 ρ_pk, 0.05 a thick), and a conducting wall at 1.304 a as the comparison case.

The equations do not display gyroviscosity. It is modelled as gyroviscous cancellation: the inertia advects at Ω + κΩ*_i, with Ω*_i = p_i′/(e n B r) and p_i = p/2, for κ = 0, 0.5, 1 and 2.

A branch counts as resolved when the 128-cell eigenvalue, re-found at 64 and 256 cells, moves by under 5% in both λ and γ. Branches that fail this are flagged as continuum.

## What it says

**The note's profile is rejected under its own rule: a resolved growing branch survives at every m from 1 to 40.** This holds at every gyroviscous coefficient and with either boundary.

**With a free boundary, rotation creates a faster edge mode.** It is a centrifugal surface mode in the rotating edge layer, with growth of about Ω_edge√(m − 1). It reaches 578,000 /s at m = 40 for the note's Ω₀, and it scales with Ω₀. Changing the floor density from 0.005 to 0.02 ρ_pk moves it by 0.01%.

**Inside the plasma, shear feeds Kelvin–Helmholtz modes.** Even with the wall (no surface mode), m = 1–19 stay unstable at 92,000–100,000 /s with the work done mainly by the shear.

**More shear only makes it worse.** No scale from 0.5 to 4 times Ω₀ stabilises any m at any κ ("none up to 4x" in every cell of the scan).

**FLR alone (no flow) is not enough.** At nominal κ, no flow leaves m = 1–15 unstable at up to 113,500 /s, against 269,600 /s (m 1–40) without FLR.

## Verification

| Check | Result |
|---|---|
| Rigid trial quotient (T-318 69,321 /s) | 69,327 /s (+7.5e-5) |
| Local quotient at 0.5 a / 0.8 a (35,797 / 115,479 /s) | 35,785 / 115,358 /s (−3.4e-4 / −1.0e-3) |
| Zero-flow eigenvalue, m = 1 / 2 / 40 | 68,121 / 95,775 / 355,148 /s (m = 1 is 1.7% below the rigid quotient: edge layer and free boundary included) |
| Neutral advection, force-free control (Ω 1e5 /s) | growth 1.1e-9 /s, frequency error 8e-15 |
| Free-surface control, γ = Ω√(m − 1), N 128 / 256 | m 2: 1.2e-10 / 7e-12; m 5: 5.7e-5 / 1.4e-5; m 10: 3.0e-4 / 7.6e-5; m 20: 1.4e-3 / 3.4e-4 |
| Resolution (64 → 128 → 256) | every reported branch drifts under 5%; flagged continuum candidates are listed per variant in the JSON |

## Fastest resolved branch per case (free boundary, edge floor 0.01)

| Case | κ | γ, /s | m | Mechanism (where) | Unstable m |
|---|---:|---:|---:|---|---|
| (a) no flow | 0 / 0.5 / 1 / 2 | 269,572 / 145,666 / 113,525 / 88,020 | 18 / 7 / 4 / 3 | flute (0.97 / 0.89 / 0.84 / 0.77 a) | 1–40 / 1–31 / 1–15 / 1–7 |
| (b) Ω₀(x² − 8/15), + | 0 / 0.5 / 1 / 2 | 580,742 / 578,094 / 578,121 / 578,143 | 40 | centrifugal surface (edge) | 1–40 at every κ |
| (b) same, − sign | 0 / 0.5 / 1 / 2 | 580,742 / 578,531 / 578,275 / 578,214 | 40 | centrifugal surface | 1–40 |
| (b) half amplitude | 0 / 0.5 / 1 / 2 | 290,117 / 289,057 / 289,070 / 289,078 | 40 | centrifugal surface | 1–40 |
| (c) quartic, 150 kV/m | 0 / 0.5 / 1 / 2 | 396,874 / 395,480 / 395,439 / 395,420 | 40 | centrifugal surface | 1–40 |
| (c) quartic, 450 kV/m | 0 / 0.5 / 1 / 2 | 1,192,645 / 1,187,829 / 1,186,689 / 1,186,399 | 40 | centrifugal surface | 1–40 |
| (d) 2 × Ω₀ | 0 / 0.5 / 1 / 2 | 1,161,839 / 1,156,190 / 1,156,200 / 1,156,246 | 40 | centrifugal surface | 1–40 |
| (d) 4 × Ω₀ | 0 / 0.5 / 1 / 2 | 2,323,866 / 2,312,664 / 2,312,398 / 2,312,406 | 40 | centrifugal surface | 1–40 |

The note's profile at nominal FLR, below the surface mode: m = 1–4 grow at 57,800–90,000 /s at 0.90–0.94 a, with Kelvin–Helmholtz supplying 76–84% of the energy. From m = 5 the surface mode takes over.

## With the conducting wall at 1.304 a

| Case | κ 0 | κ 1 |
|---|---|---|
| (a) no flow | 177,554 /s, m 7, flute, m 1–40 | 113,907 /s, m 4, flute, m 1–15 |
| (b) + | 179,269 /s, m 11, flute 0.70 / centrifugal 0.67 / KH −0.36, m 1–11 | 99,774 /s, m 3, KH 0.76, m 1–19 |
| (b) − | 179,269 /s, m 11, m 1–11 | 161,496 /s, m 9, centrifugal, m 1–14 |
| (b) half | 172,733 /s, m 8, flute, m 1–8 | 92,193 /s, m 3, flute 0.54 / KH 0.40, m 1–19 |
| (c) 150 kV/m | 201,934 /s, m 7, flute, m 1–7 | 173,697 /s, m 7, flute, m 1–11 |
| (c) 450 kV/m | 344,224 /s, m 7, centrifugal, m 2–7 | 437,141 /s, m 12, centrifugal, m 1–17 |

**Edge-floor sensitivity.** Changing the floor to 0.005 or 0.02 ρ_pk:
- (a), κ 0: 263,332 and 276,414 /s (against 269,572);
- (a), κ 1: 113,901 and 112,768 /s;
- (b), κ 0 and 1: within 0.2%.

## Flow cost (per profile)

Power scales with the momentum diffusivity ν_M in m²/s.

| Profile | Peak to trough, kV | Edge field, kV/m | Edge speed, km/s | Stored, MJ | Viscous, MW | RF pair, MW | ν_M for 30 MW | Net L, kg m²/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (b) Ω₀ | 105.2 | 420 | 140 | 0.398 | 12.8 ν_M | 26.4 ν_M | 1.14 | 0 |
| (b) half | 52.6 | 210 | 70 | 0.099 | 3.2 ν_M | 6.6 ν_M | 4.55 | 0 |
| (c) 150 kV/m | 123.3 | 300 | 100 | 0.301 | 1.43 ν_M | 5.5 ν_M | 5.46 | −15.8 |
| (c) 450 kV/m | 369.9 | 900 | 300 | 2.71 | 12.8 ν_M | 49.4 ν_M | 0.61 | −47.5 |
| (d) 2 × Ω₀ | 210.5 | 840 | 280 | 1.59 | 51.3 ν_M | 105.5 ν_M | 0.28 | 0 |
| (d) 4 × Ω₀ | 420.9 | 1,680 | 560 | 6.36 | 205.4 ν_M | 422.0 ν_M | 0.07 | 0 |

The RF pair power uses a wave phase speed |ω/m| equal to the profile's largest |Ω| (1e5 /s at Ω₀).

Shear over twice the local growth rate at the note's Ω₀ is 1.27, 1.11, 1.01 and 0.77 at 0.5, 0.73, 0.8 and 0.9 a. At 2 × Ω₀ it is 2.5, 2.2, 2.0 and 1.5, and the spectrum is still unstable.

**Where aB|Ω| equals the T-312 circuit-frequency fields.** These are 86.4 → 17.6 kV/m for D (4λ 0 → 0.99) and 70.6 → 14.3 kV/m for T.
- (b) Ω₀: two bands around the null at 0.73 a, from 0.661–0.793 a (D, 4λ = 0) closing to 0.717–0.744 a (4λ = 0.99). T gives 0.675–0.782 a, closing to 0.719–0.741 a.
- (b) half: 0.584–0.852 a, closing to 0.703–0.757 a.
- (d) 2 × Ω₀: 0.697–0.762 a, closing to 0.724–0.737 a.
- (c) 150 / 450 kV/m: a single radius each, 0.537 → 0.242 a and 0.310 → 0.140 a for D.

## Rejection rule (T-315 §4)

The note's rule is: "Reject a resolved growing branch, missing torque source or external input above the available room." It is met on the first count at every gyroviscous coefficient and on both boundaries:
- resolved branches at m 1–40 with nominal FLR and m 1–40 without it;
- no closed-tube torque source is specified;
- the RF pair at the note's profile costs 26.4 ν_M MW, which fits the 30 MW room only for ν_M ≤ 1.14 m²/s.

## Forecast (chair, written before the run)

"At the note's profile a resolved growing branch survives (most likely m = 1 near the shear null at 0.73 a, or the edge where the local drive diverges); stabilising every m needs more than 2x the note's Omega0, over 200 kV. Breaks if differential rotation above about twice the local growth rate is sufficient everywhere, including the null."

**HIT.**
- A branch survives at every m. The fastest is at the edge, a centrifugal surface mode, and m = 1 grows at 57,800 /s at 0.90 a by Kelvin–Helmholtz.
- No scale up to 4 × Ω₀ (421 kV) stabilises any m.
- The breaking condition is not met. At 2 × Ω₀, shear above twice the local rate from 0.5 to 0.8 a leaves the spectrum unstable.

## Limits

- This is a low-β incompressible surrogate. It has no parallel dynamics, no kinetic ion response and no true gyroviscous stress; the cancellation model only shifts the inertia's advection frequency.
- The free-surface mode belongs to a sharp density drop that rotates. A real edge with a gradual density fall and line-tying would change it, but the wall comparison shows the interior spectrum is unstable without it.
- No torque source is modelled; the viscous and RF powers are per unit ν_M.
