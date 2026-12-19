# T-277 · Fuel-ion end loss with the plug apart from the throat

**VERIFIED for the stated model (theory check pending) · Separating the plug from the throat cuts the direct fuel-ion lifetime to about 0.31 of the coincident value, 0.25 (D) and 0.23 (T) of Cohen's.** At those lifetimes every 300 m budget is several hundred MW negative. At 70% deposition the old-style nominal margin after 40 MW is −538 MW; with the T-275 ash and burn terms it is −578 to −627 MW. Even full deposition leaves the nominal margin at −359 MW, so no deposition fraction up to 100% closes it. This is a CPU finite-volume result on three meshes. The independent GPU path calculation [T-279](t279_paths.md) reproduces it within 0.6% (98.22 ± 0.15 τ₀ D, 83.89 ± 0.15 τ₀ T).

## Question

[T-271 and T-274](t274_ladder.json) removed an ion when u²(Rμ² − R + 1) ≥ x. That puts the potential peak at the field maximum: the throat and the plug coincide, and the mirror force adds (R − 1)k to the barrier for an ion with perpendicular energy k (in units of T). The pumped layout of part E (`scripts/check_stage3a_door.py`, B₀ = 10 T, B_T = 50 T) separates the two surfaces:

- the **throat** is at 50 T and zero potential (field ratio 5);
- the **plug** is at 113 kV and 3 T (ratio 0.3).

An ion is lost only if it passes both: u² ≥ 5k and u² ≥ x + 0.3k. In speed and pitch cosine (u, μ) that means μ² ≥ 0.8 and u²(0.7 + 0.3μ²) ≥ x, with x = 113/30.

At the plug the field is lower than in the centre, so the mirror force no longer protects the plug: the parallel barrier there is x − 0.7k rather than x + 4k. The opening has zero measure exactly at u² = x. It widens with energy and reaches the full throat cone, 1 − √0.8 = 10.557% of pitch, at u² = x/0.94 = 4.007, which is 7.2 keV above the barrier. In the coincident model the cone at u² = x + 1 is still limited to k ≤ 0.20, against 0.95 here. The coincident lost set lies inside this one.

## What was computed

- The T-274 CPU finite volumes and Crank–Nicolson stepping (`t271_mirror.solve_cpu`, unchanged), D and T in a fixed Maxwellian D/T background.
- The sealed operator is reproduced in `scripts/t277_split.py` with the live mask as a parameter.
- Three meshes: 112×160 with 8 steps per τ₀, 224×320 with 16, and 448×640 with 32.
- The first two meshes run to 64 τ₀.
- Lifetime estimator 16/ln[S(16)/S(32)] in τ₀. The headline is the first-order extrapolation from the finest pair.

## Lifetimes (τ₀)

| Mesh | D separated | D coincident | ratio | T separated | T coincident | ratio |
|---|---:|---:|---:|---:|---:|---:|
| 112×160 / 8 | 108.04 | 346.89 | 0.311 | 92.03 | 308.97 | 0.298 |
| 224×320 / 16 | 101.79 | 334.13 | 0.305 | 86.79 | 297.60 | 0.292 |
| 448×640 / 32 | 99.88 | 319.64 | 0.312 | 85.11 | 285.49 | 0.298 |
| First order, finest pair | **97.98** | 308.24 | **0.318** | **83.43** | 276.18 | **0.302** |
| Previous pair | 95.53 | | | 81.55 | | |
| Observed order, Richardson | 1.72, 99.05 | | | 1.64, 84.32 | | |
| Over Cohen (392.02 / 362.00) | **0.250** | 0.786 | | **0.230** | 0.763 | |

The observed order is about 1.7, so the first-order headline sits about 1% below the Richardson value and 2% below the finest mesh. The separated-to-coincident ratio hardly moves with the mesh. The decay is dominated by one mode. Lifetimes from every window to 64 τ₀ agree with 16–32 to within 1.0×10⁻⁴ (worst 9.93×10⁻⁵, coarse D, 48–64 τ₀). The 24–32 window alone agrees to 7×10⁻⁵.

## Margins after 40 MW at the headline multipliers (0.250, 0.230)

Old-style (`t271_mirror.reprice`, T-249 accounting):

| Drain | 70% | Full |
|---|---:|---:|
| nominal | −537.9 | −358.9 |
| upper | −612.2 | −433.2 |

With the [T-275 closure](t275_closure.md) (ash charge, ash heat, burn debit; local ash electrons at 1.5T):

| Drain, deposition | φ = 0 | φ = 0, local at 2.5T | φ = 1 | Deposition for zero, φ = 0 / φ = 1 |
|---|---:|---:|---:|---:|
| nominal, 70% | −577.6 | −587.8 | −626.6 | 166% / 174% |
| nominal, full | −397.4 | −407.6 | −446.4 | |
| upper, 70% | −651.9 | −662.1 | −700.2 | 179% / 187% |
| upper, full | −471.8 | −482.0 | −520.1 | |

Margins are in MW. The deposition roots are linear extrapolations beyond 100%, so no physical deposition fraction closes any case. At the previous-pair multipliers (0.244, 0.225) every margin is about 20 MW lower still.

## What this establishes and what it does not

It establishes that, in this model, where the plug sits relative to the throat sets the direct fuel-ion loss by a factor of about three. The coincident-surface lifetimes behind T-249, T-271, T-274 and T-275 are therefore not a bound for the part E layout but an overestimate by a factor of about 3.2. At the separated-surface lifetime the 300 m point is short by roughly 400 to 700 MW, whatever the electron route or deposition.

It does not establish the following:

- **Fixed Maxwellian background.** The background is not depleted.
- **Fixed potential.** The plug potential x stays at 113/30; only the electron barrier is re-solved when repricing.
- **No barrier-cell population.** Ions that pass the throat but are reflected by the plug are counted as confined, with no time spent or collisions between throat and plug.
- **Inherited accounting.** The 70% deposition figure and the T-249 loss energies are carried over unchecked.

## Verification and cost

[Generator](../scripts/t277_split.py) · [data](t277_split.json) · [tests](../tests/test_t277_split.py). All checks passed:

- The operator copy equals `t271_mirror.operator` bit for bit at plug ratio 5 (test).
- With the plug ratio set to 5, the separated mask equals the coincident mask exactly on all three meshes. The coincident runs reproduce the T-274 levels 1–2 survival exactly (difference 0).
- The separated lost set contains the coincident one.
- The removed fraction at t = 0 agrees with the quadrature ∫e⁻ᵏ erfc(√max[4k, x − 0.7k]) dk = 0.005388 to 4.5×10⁻⁵ (limit 3×10⁻⁴). That quadrature equals a direct 2-D integral to 10⁻⁸ and gives the T-271 coincident value to 10⁻¹⁸.
- Boundary-flux closure holds to 1.1×10⁻¹¹.
- Survival falls strictly to 64 τ₀.
- One archived T-275 case is reproduced exactly through the imported closure.

The run took 115 s of CPU (448×640: 46 s for D, 41 s for T) and no GPU time. The JSON is archived with a SHA-256 readback.
