# T-342 · EXTRAP: is there any reactor window for a linear Z-pinch held by an external octupole? (no window)

**In plain words.** No. There is no current, temperature, radius and length at which a straight Z-pinch reaches Q = 10 against loss out of its ends, keeps 80% of its alphas, keeps the neutron load on its rods at or below 3 MW/m², and is no more than 1 km long.

The conditions fight each other:
- **Short and dense** (radius 1 cm or less): enough current to hold the alphas puts 50 to 5000 times the allowed neutron load on the rods.
- **Wide** (radius 10 cm or more): the ions drift out of the ends along the axis. Q = 10 then needs a pinch 7 to 17 km long if the ends lose plasma only by this drift, and 190 to 940 km long if plasma flows out at the sound speed.
- **Nearest miss:** 6.3 MA, 7.5 keV, 0.40 m radius, rods at five pinch radii. The length is 5.5 times too long (5.5 km) and the rod load 1.08 times too high.
- **Without the 0.5 m radius cap:** the best case up to 20 MA is 3.9 km, at 1.9 m radius. The length falls only as current^(−1/3).

Two further problems make this optimistic:
- The alphas drift along the axis by 0.7 to 2.7 times the pinch length while they slow down, so many leave before heating the plasma. The ruler counts every radially confined alpha as heating, so every length here is an underestimate.
- Every near-miss case has 16 to 143 ion Larmor radii across the pinch. The EXTRAP stability claim (abstract level only; no paper could be obtained) rests on only a few Larmor radii.

There is no window and no miss within a factor 3, so Stage 2 is not indicated.

**What this does not show.**
- It is a 0-D ruler with uniform temperature, two density profiles and no axial field. End loss is one of two rulers, the pinch's own axial drift or sonic outflow.
- The octupole geometry is not from the papers: rod current, rod size and the cryogenic or ohmic load are not set, and the alpha confinement edge is taken at the rods, which is optimistic.
- It does not test the stability claim itself.
- T-371 read Lehnert 1982 and left the window closed (Drake 1984 still wanted, request 12; reading in [`notes/t342_extrap_reading.md`](../notes/t342_extrap_reading.md)).

## 1. Ruler and gates

The ruler, with every formula, is in the docstring of `scripts/t342_extrap_window.py`:
- Equimolar D–T, T_e = T_i = T, Z_eff = 1, ash removed.
- Bennett relation μ₀I²/(8π) = N k(T_e + T_i). Flat profile, and the Bennett profile with ∫n² dA one third of flat at the same a.
- Fusion, alpha and bremsstrahlung rates from `zero_d_advanced_fuels.state`.
- Q = 10 confinement time τ = W′/(f_α P_α′ + P_fus′/10 − P_brems′), the lab's T-221 form, with f_α the confined alpha fraction.
- End-loss length L = 2vτ, with v either the sound speed c_s = √(2kT/m_i) or the axial drift v_d = 2kT/(eB_θ a) at the edge field. The drift equals 4πkT/(eμ₀I): it does not depend on a.
- Alpha confinement by conservation of canonical axial momentum, edge at the rods, births weighted by n².
- Rod wall load 0.8 P_fus′/(2πb).

| Gate | Result |
|---|---|
| Bennett on FuZE (200 kA, T_e + T_i = 3 keV, radius 3 mm; Zhang et al. 2019 p. 1–2) | n = 1.47 × 10²³ m⁻³ against the measured peak 1.1 × 10²³ (ratio 1.34) |
| v_d/v_th = 2ρ_i/a (v_th = √(kT/m_i), B_θ at the edge) | exact to 2e-16 |
| Pease–Braginskii current (Spitzer ohmic = bremsstrahlung, ln Λ = 15) | 1.377 MA |
| Alpha confinement rises monotonically to 1 with I | yes (1.000 at 1 GA) |
| D–T fusion power at 10 keV against the Bosch–Hale hand value | relative difference 6e-4 |
| Shumlak et al. 2020 poster point (2 MA, 32 keV, a = 120 µm, L = 0.75 m, P_f 3.1 TW) | 3.12 TW flat profile, 1.04 TW Bennett profile |

Tests: `tests/test_t342_extrap_window.py` (5): the gates, W′ = 3NkT for both profiles, v_d and a/ρ_i independent of a, P_fus′ ∝ 1/a² with the 1/3 Bennett factor, and the analytic half-confinement current for the flat profile at b = 2a.

## 2. Alpha confinement by the pinch field (canonical-momentum bound, edge at the rods)

| Profile, rods | Half confined (MA) | 80% confined (MA) |
|---|---:|---:|
| flat, b = 2a | 1.43 | 2.29 |
| flat, b = 3a | 1.00 | 1.60 |
| flat, b = 5a | 0.72 | 1.16 |
| Bennett, b = 2a | 2.09 | 3.34 |
| Bennett, b = 3a | 1.37 | 2.19 |
| Bennett, b = 5a | 0.92 | 1.47 |

## 3. The window map: nearest miss per case

Scan: I = 0.5–20 MA (17 points), T = 5–30 keV (8), a = 1 mm–0.5 m (28). The nearest miss has the smallest product of the failure factors: end loss = L/1 km, alpha = 0.8/f_α, wall = load/(3 MW/m²), each at least 1.

| Case | I (MA) | T (keV) | a (m) | L for Q = 10 (km) | f_α | Rod load (MW/m²) | End | Alpha | Wall | Product | a/ρ_i | Alpha drift range (km) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| flat, 2a, drift | 5.01 | 7.5 | 0.397 | 10.9 | 1.000 | 3.22 | 10.9 | 1 | 1.07 | 11.7 | 72 | 28.7 |
| flat, 3a, drift | 6.32 | 7.5 | 0.500 | 8.69 | 1.000 | 2.71 | 8.69 | 1 | 1 | 8.69 | 90 | 22.8 |
| **flat, 5a, drift** | **6.32** | **7.5** | **0.397** | **5.48** | **1.000** | **3.24** | **5.48** | **1** | **1.08** | **5.92** | **90** | **14.6** |
| Bennett, 2a, drift | 7.95 | 7.5 | 0.500 | 13.2 | 0.982 | 3.40 | 13.2 | 1 | 1.13 | 15.0 | 114 | 11.6 |
| Bennett, 3a, drift | 10.0 | 7.5 | 0.500 | 6.54 | 0.999 | 5.70 | 6.54 | 1 | 1.90 | 12.4 | 143 | 5.9 |
| Bennett, 5a, drift | 10.0 | 7.5 | 0.500 | 6.54 | 1.000 | 3.42 | 6.54 | 1 | 1.14 | 7.46 | 143 | 5.9 |
| flat, 2a, sonic | 2.51 | 7.5 | 0.158 | 392 | 0.866 | 3.20 | 392 | 1 | 1.07 | 419 | 36 | 36.8 |
| flat, 3a, sonic | 1.58 | 10 | 0.079 | 226 | 0.793 | 3.33 | 226 | 1.01 | 1.11 | 252 | 20 | 74.8 |
| flat, 5a, sonic | 1.26 | 10 | 0.050 | 134 | 0.868 | 3.16 | 134 | 1 | 1.05 | 141 | 16 | 60.4 |
| Bennett, 2a, sonic | 3.98 | 7.5 | 0.199 | 723 | 0.895 | 3.39 | 723 | 1 | 1.13 | 816 | 57 | 14.9 |
| Bennett, 3a, sonic | 2.51 | 7.5 | 0.100 | 453 | 0.904 | 2.83 | 453 | 1 | 1 | 453 | 36 | 15.1 |
| Bennett, 5a, sonic | 1.58 | 10 | 0.050 | 255 | 0.860 | 2.65 | 255 | 1 | 1 | 255 | 20 | 30.7 |

No grid point passes all four conditions in any case (window count 0).

At the overall nearest miss (flat, 5a, drift):
- N = 8.3 × 10²⁰ m⁻¹ and n = 1.7 × 10²¹ m⁻³.
- P_fus′ = 50 MW/m, so 3 GW takes 60 m against the 5.5 km needed for Q = 10.
- τ = 0.23 s.
- v_d = 1.2 × 10⁴ m/s against c_s = 7.6 × 10⁵ m/s.
- Edge field 3.2 T; the pinch field at the rods is 0.64 T.
- I/I_PB = 4.5.
- Pulsed flow-through at the sound speed would need 900 km for a gain of 10 per pass.

**Grid edge.** Several drift optima sit at a = 0.5 m. With a raised to the 3 MW/m² rod-load limit and no cap, at T = 7.5 keV the length falls as about I^(−1/3):

| Case | 3.2 MA | 6.3 MA | 10 MA | 20 MA (a at 20 MA) |
|---|---:|---:|---:|---:|
| flat, 2a | 13.7 km | 10.6 | 9.1 | 7.2 (2.6 m) |
| flat, 3a | 10.2 | 8.1 | 7.0 | 5.5 (2.2 m) |
| flat, 5a | 7.3 | 5.8 | 5.0 | 3.9 (1.9 m) |
| Bennett, 5a | 10.5 | 8.3 | 7.1 | 5.7 (1.3 m) |

Reaching 1 km from 3.9 km at this slope would take about 60 times the current.

**Radius bands** (forecast check):
- a ≤ 1 cm: the smallest rod-load factor with f_α ≥ 0.8 is 53–64 (b = 5a), 560–670 (b = 3a) and 2500–5300 (b = 2a). Without the alpha condition it is 0.5–4, but those low-current points hold no alphas.
- a ≥ 10 cm with the alpha and wall conditions met, the smallest end-loss factor is 6.9–16.8 on the drift ruler and 192–944 on the sonic ruler.

## 4. Things this ruler leaves out, all of which make it worse

- **Alphas leave axially.** The alpha axial drift range in slowing down is 0.7–2.7 times the required length in the uncapped scan at 3 MA and above, and 5.9–75 km at the nearest misses.
- **No rod engineering.** Rods 0.8–2.5 m from the axis at the drift-ruler nearest misses must sit behind a neutron shield, and their current ratio, size and cooling are unknown.
- **Stability regime.** a/ρ_i = eμ₀I/(2π√(kT m_i)) is 16–143 at every near miss. It depends only on I and T (about 12 at 1 MA and 10 keV), so the few-Larmor-radius regime of the EXTRAP stability claim sits at currents too low to hold alphas or to reach the end-loss lengths above.

## Data

- Script `scripts/t342_extrap_window.py` (mode `window`; SHA-256 `f650c509…0f3a8002`). Tests `tests/test_t342_extrap_window.py` (5).
- Output `findings/t342_extrap_window.json` (SHA-256 `c67f15be…c94f6b00`): gates, rates, alpha currents, nearest points with all fields, regimes, edge check.
- CPU: about 3 s per run through the launcher.
