# T-308 · A pump that removes only the sloshing ions that no longer reach the peak (M profile, 3 T, 24 keV)

**PRELIMINARY.** This is the T-304 walker with a new pump law, and its baths are frozen, including the isotropic beam self-bath that the control below shows to be decisive. The kernel copy reproduces T-304 bit for bit, path by path, under T-304's own pump law.

**Plain words.**
- **The two stations can be charged by one current.** A pump that acts only on ions whose outer turn falls short of the peak (ε < ε_c) brings the dip and peak currents within ±10% of each other. On the drawn profile this holds for λ_low ≈ 10 to 50 s⁻¹ at ε_c = 0. With the outer mirror at 0 kV it holds for any λ_low from 20 to 3000 s⁻¹. T-304's uniform pump could not do this short of s = 1.
- **Template beam price against T-301’s 164 MW room.** The 170 / 88 MW template debits with / without self-scattering correspond to 164.684 / 85.035 MW at the exact peak. Simultaneous station tolerances permit less. The charge obstruction stands.
  - **Drawn profile.** The cheapest compatible row is ε_c = 0, λ_low = 10 s⁻¹: τ_p = 0.099 s, **362 MW**. At λ_low = 20–50 s⁻¹ it is 409–478 MW.
  - **Outer mirror at 0 kV.** The cheapest is ε_c = −5 keV, λ_low = 30 s⁻¹: τ_p = 0.211 s, **170 ± 1 MW** on the template, 4% over the room. At ε_c = 0 the cheapest is 182 MW (λ_low = 20).
  - The original threshold used template powers. The station tolerance alone does not establish a power exclusion.
- **Why the pump is expensive.** A deuteron's ε random-walks across the edge many times before it leaves. So the "non-reaching" ions are not a separate population: they are the same ions at another moment. Pumping them removes much of their later time at the peak. At the compatible rows 30% (drawn) and 55% (outer 0 kV) of injected ions end in the pump.
- **The pumped ions are a new loss line.** Each pumped ion carries about 403 keV of kinetic energy.
  - Drawn profile, λ = 10 s⁻¹: 220 A to the pump scraper, 88 MW (24% of the beam).
  - Outer 0 kV, best row: 191 A, 77 MW (45%).
- **The charge between the stations falls short.** At the peak-holding current, every compatible row leaves the bin just inside the peak short by 0.08–0.10 n₀. That bin is z = 8.06–8.40 m, and it needs 0.19 n₀, so it gets about half its requirement. With no pump the same bin region is overfilled by +0.35 to +0.45 n₀.
- **Without the beam self-bath the answer changes.** τ_p doubles (×1.93 to ×1.94).
  - Outer 0 kV, best row: **88 MW** on the template with the stations within 1%.
  - Drawn profile: 187 MW.
  - The template price is sensitive to the frozen isotropic self-bath. T-304 named that the breaking assumption.
- **The time step is resolved where the pump sets τ_b.** At 25 µs against 100 µs on the same births, τ_b and τ_p move by at most 1.5% ± 2.6% on every pumped row. The unpumped τ_b(∞) moves −4% ± 8%, not T-304's +25%.

## Model (what was run)

- **Walker.** The sealed T-304 walker (`scripts/t304_kernel.py` avg_walk) is copied into `scripts/t308_kernel.py` (sel_walk). The trajectory, phase draw, kick and boundary code are unchanged. Only the survival weights generalise: 17 scenarios ride as weights on one trajectory set per profile. The T-304 host, baths, stations, template and births are imported (`scripts/t304_host.py`, `scripts/t304_sloshing.py`).
- **Pump law.**
  - λ = λ_low while ε = W − 180 − 4.15 μ < ε_c (outer turn short of the peak), and 0 otherwise.
  - The test uses the pre-kick orbit and the hazard is left-frozen over each step, as in T-304.
  - Scenarios:
    - ∞;
    - T-304's uniform s = 30;
    - ε_c = 0 with λ_low = 10, 20, 30, 50, 100, 200, 300, 1000, 3000 s⁻¹;
    - ε_c = +5 and −5 keV with λ_low = 30, 100, 300 s⁻¹.
- **Runs.**
  - T_e = 24 keV, 8192 paths (groups 0–15 of the T-308 stream block 3,080,000–3,089,999), 100 µs, horizon 10 s.
  - Two profiles: the drawn profile, and the outer mirror at 0 kV (T-304's outer0: saddle 53.5 keV, base baths and targets).
  - No-self-bath control: both profiles, 8192 paired births.
  - Δt check: drawn profile, 25 µs, 2048 paired births (groups 0–3).
- **Per row.**
  - τ_p and τ_b on the 0.05 m slices; P = 35.9 MJ/τ_p.
  - Required currents I = e V n_req n₀/R at b and p on one normalisation, and their ratio (paired jackknife SE).
  - The residual charge per fuel bin at the peak-holding current: n_beam − n_req, with n_req the face-averaged connected + warm + hot electrons minus passing fuel minus the bin's trapped fuel; worst bin between b (bin 16) and p (bin 24).
  - Fates, pumped current and kinetic power, heat by receiver, and live mass at 10 s.
- **Threshold quantity.** The beam power, which already includes replacing every pumped ion. The pumped-ion power is the part of it that leaves at the pump scraper, so it is not added a second time.

## Results (24 keV; P = 35.9/τ_p; ratio = I_b/I_p; residual = worst intervening bin at I_p, n₀ units; pumped = kinetic power to the pump)

| Profile | ε_c (keV) | λ_low (s⁻¹) | τ_p (s) | P (MW) | Ratio | Residual | Pumped MW (share) | Pumped A |
|---|---|---|---|---|---|---|---|---|
| drawn | — | 0 (∞) | 0.176 | 204 | 0.115 | +0.447 | 0 | 0 |
| drawn | uniform | 3.33 (s = 30) | 0.092 | 390 | 0.681 | +0.051 | 121 (31%) | 300 |
| drawn | 0 | 10 | 0.099 | **362** | **0.902** | −0.079 | 88 (24%) | 220 |
| drawn | 0 | 20 | 0.088 | 409 | **1.012** | −0.095 | 111 (27%) | 276 |
| drawn | 0 | 30 | 0.082 | 439 | **1.059** | −0.100 | 126 (29%) | 312 |
| drawn | 0 | 50 | 0.075 | 478 | **1.099** | −0.105 | 145 (30%) | 359 |
| drawn | 0 | 100 | 0.068 | 531 | 1.127 | −0.107 | 170 (32%) | 422 |
| drawn | 0 | 300 | 0.059 | 609 | 1.129 | −0.108 | 207 (34%) | 514 |
| drawn | 0 | 1000 | 0.053 | 676 | 1.110 | −0.107 | 239 (35%) | 593 |
| drawn | 0 | 3000 | 0.050 | 718 | **1.093** | −0.106 | 259 (36%) | 643 |
| drawn | +5 | 30 / 100 / 300 | 0.069 / 0.052 / 0.042 | 522 / 694 / 861 | **1.050 / 1.078 / 1.042** | −0.100 to −0.104 | 167 / 251 / 334 | 415 / 625 / 830 |
| drawn | −5 | 30 / 100 / 300 | 0.093 / 0.082 / 0.075 | 386 / 439 / 479 | **1.043** / 1.133 / 1.164 | −0.098 to −0.110 | 100 / 126 / 145 | 248 / 313 / 360 |
| outer 0 kV | — | 0 (∞) | 0.484 | 74 | 0.140 | +0.347 | 0 | 0 |
| outer 0 kV | uniform | 3.33 (s = 30) | 0.168 | 213 | 0.678 | +0.051 | 124 (58%) | 309 |
| outer 0 kV | 0 | 10 | 0.227 | 158 | 0.838 | −0.075 | 69 (43%) | 171 |
| outer 0 kV | 0 | 20 | 0.197 | **182** | **0.905** | −0.087 | 85 (47%) | 211 |
| outer 0 kV | 0 | 30 | 0.183 | 196 | **0.930** | −0.091 | 95 (48%) | 235 |
| outer 0 kV | 0 | 100 | 0.150 | 239 | **0.956** | −0.095 | 124 (52%) | 308 |
| outer 0 kV | 0 | 300 | 0.131 | 273 | **0.948** | −0.095 | 147 (54%) | 366 |
| outer 0 kV | 0 | 3000 | 0.113 | 319 | **0.918** | −0.092 | 178 (56%) | 442 |
| outer 0 kV | +5 | 30 / 100 / 300 | 0.152 / 0.115 / 0.094 | 236 / 313 / 381 | **0.916 / 0.914** / 0.882 | −0.088 to −0.091 | 123 / 175 / 222 | 305 / 437 / 554 |
| outer 0 kV | −5 | 30 / 100 / 300 | 0.211 / 0.183 / 0.167 | **170** / 196 / 215 | **0.927 / 0.972 / 0.982** | −0.090 to −0.098 | 77 / 95 / 108 | 191 / 235 / 268 |

Bold ratios are within ±10%. Statistical errors:
- P: ±1 to ±5 MW;
- ratio: ±0.002 to ±0.005;
- rows at 50 and 200 s⁻¹: in the JSON.

**Smallest compatible λ_low (ε_c = 0).**
- **Drawn profile: 10 s⁻¹** (ratio 0.902 ± 0.004, at the edge of the band).
  - The ratio crosses 1 at λ_low ≈ 18.5 s⁻¹.
  - It leaves the band above about 50 s⁻¹ (1.10 at 50, 1.13 at 100–300), where the dip falls short.
  - It re-enters at 3000 s⁻¹.
- **Outer 0 kV: 20 s⁻¹** (interpolated entry 19 s⁻¹).
  - The ratio peaks at 0.956 near 100 s⁻¹ and never reaches 1.

**Fates.** Drawn, λ = 10: outer saddle 70%, pumped 30%. Outer 0 kV, best row: outer 45%, pumped 55%. Unpumped:

| Profile | Outer | Choke | Handoff | Live at 10 s |
|---|---|---|---|---|
| drawn | 93.2% | 0.9% | 1.7% | 4.2% |
| outer 0 kV | 84.0% | 1.9% | 4.1% | 10.0% |

The pumped ions leave with K ≈ 402–403 keV on every row.

**Heat to baths.** Each receiver takes at most about 0.5% of the injected energy on any pumped row, which is under 1 MW at the peak-holding current.
- Drawn, λ = 10 s⁻¹ (% of 475 keV): connected electrons 0.18, self-bath 0.21, D 0.085, T 0.054, warm 0.007.
- Outer 0 kV, best row: connected electrons 0.40, self 0.46, D 0.18, T 0.12, warm 0.018.

**Censoring.**
- Unpumped rows: the live mass at 10 s is 4.2% (drawn) and 10.0% (outer 0 kV), all on peak-reaching orbits. τ_p(∞) and τ_b(∞) are therefore lower bounds.
- Every pumped row has a live mass below 10⁻¹⁵.

**No-self-bath control** (8192 paired births; τ_p ratio without/with self-bath):

| Row | τ_p ratio | P without self-bath | Ratio I_b/I_p |
|---|---|---|---|
| Drawn, best row (ε_c 0, λ 10) | 1.93 ± 0.02 | 187 MW | 1.035 |
| Outer 0 kV, best row (ε_c −5, λ 30) | 1.94 ± 0.02 | 88 MW | 0.991 |
| Outer 0 kV, ε_c 0, λ 20 | 1.85 ± 0.02 | 98 MW | 0.972 |

The unpumped ratio is 1.93 (T-304: 2.03).

**Δt check** (drawn profile, 2048 paired births, 25 µs over 100 µs). This repeats the τ_b check that T-304 failed (+25%):

| Row | τ_b ratio | τ_p ratio |
|---|---|---|
| ∞ | 0.957 ± 0.081 | 1.016 ± 0.044 |
| s = 30 | 0.985 ± 0.028 | 0.982 ± 0.027 |
| ε_c 0, λ 30 / 100 / 300 / 1000 | 0.999 / 1.006 / 1.011 / 1.013 (± 0.025) | 1.007 / 1.010 / 1.013 / 1.016 (± 0.027) |
| ε_c ±5, λ 100 | 1.003 / 1.015 | 1.006 / 1.021 |

Where the pump sets τ_b (0.045–0.07 s), the step is resolved to about 2.5%.

## Checks

- **Regression.** Run under T-304's uniform s = 30 law on T-304's streams (C_base, groups 100–103, 2048 paths, 100 µs, 10 s). It reproduces T-304 bit for bit on every path: t_f, R_b05 and R_p05 at ∞ and at s = 30; τ_p 0.170865 / 0.091122 s. The first attempt differed by one unit in the last place on R_p05(∞). The cause was the compiler's fused-or-separate multiply-add choice where T-304 shares e0·pw with the age tallies. The scenario-0 window term is now written in T-304's form.
- **CPU smoke** (Warp CPU, both profiles). sel_walk equals avg_walk on every tally: residence bins, windows, fates, heat by receiver and zone, path and generator heat, the finite-step term, and the age histograms. The pump-only law decays exactly as exp(−λ_low t) on short orbits and leaves reaching orbits alone.
- **Ledgers and diagnostics.**
  - Fates plus live mass sum to 1 within 7×10⁻¹⁵ per path.
  - The energy ledger closes within 4×10⁻⁵ keV.
  - Path heat minus generator heat: −0.01 ± 0.82 keV (drawn) and +1.9 ± 1.3 keV (outer 0 kV), against a predicted −0.0002 / −0.0006 keV.
  - No fatal, sampler-miss or negative-μ events.
- **Comparison with T-304.** On fresh births the drawn-profile τ_p(∞) is 0.176 ± 0.003 s, against T-304's 0.168 ± 0.003 (1.9σ). τ_b(∞) is 1.42 s against 1.33 s; both are lower bounds.

## Forecast (chair, recorded before launch)

| Item | Forecast | Result | Score |
|---|---|---|---|
| λ_low window (drawn profile) | stations meet within ±10% for some λ_low in 30–300 s⁻¹ | 30 and 50 qualify (the compatible band starts at 10) | HIT |
| τ_p (drawn) | 0.13 s (0.10–0.16) | 0.075–0.099 | MISS |
| Power (drawn) | 275 MW (225–360) | 362–478 | MISS |
| τ_p (outer 0 kV) | 0.33 s (0.25–0.42) | 0.11–0.21 | MISS |
| Power (outer 0 kV) | 110 MW (85–145) | 170–319 | MISS |
| Pumped-ion power share | 15–40% | 24–36% drawn (HIT); 43–58% outer 0 kV (MISS) | split |
| Threshold | — | no self-on template at or under 164 MW | original template screen only (outer-0 kV best row 4% over; 88 MW without the self-bath) |

The failed assumption: the pump was taken to trim a separate low-ε tail. In fact the ε walk crosses the edge repeatedly, so the pump removes ions that would later return to the peak.

## Files

- Data: [t308_selective.json](t308_selective.json); units and per-path arrays in `logs/t308/units`.
- Code: [driver](../scripts/t308_selective.py), [kernel](../scripts/t308_kernel.py), [scorer](../scripts/t308_score.py), [tests](../tests/test_t308_selective.py).
- GPU: 10.7 active minutes, including both regression attempts and one discarded base unit (6 more minutes frozen by other jobs' pre-emption).
