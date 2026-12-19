# T-339 · Stellarator positive control of our own screens: stages 1–6 of 6 (field, tracer, controls, legacy bridges, Bader, thermal, lab alphas, dial pilot)

**Stages 1–6 of 6.** Build-order rows 1–6 of the [spec](../notes/t339_t340_validation_specs.md) §1.6, all the same day. Rows 1–2: gate orders 0–2 (sections 1–5). Rows 3–4: the Bader collisional positive and the thermal pairs (section 6). Rows 5–6: the lab alphas and the dial pilot in one packed launch (section 7). **Headline:** the exactly quasi-helical field passes the following checks: analytic launch bounds for the Landreman–Paul comparison, Bader (0 of 4,096 lost), lab alphas (lower 99.0% and 99.7% against 85%) and thermal spread (≤ 0.0074 against 0.05 m²/s). The tritium tail sampling rule remains open (missed in 3 of 6 late windows). The old alpha reduction agrees with followed orbits. A single symmetry-breaking mirror term of 0.3% of B_c already drops alpha retention to 79% (75–82%), so the 85% crossing lies below δ = 0.003.

**In plain words.** The new guiding-centre tracer for an exactly quasi-helical field passes every gate in orders 0, 1 and 2.
- **Order 1.** For the Landreman–Paul comparison, exact symmetry in our analytic field bounds all 5,000 launches. Short traces lost none of a separate 128 launches to 0.2 ms or their 16 sentinels to 2 ms. It also gets every one of 128 independent edge loss labels right.
- **Order 2.** It agrees with the old reduced alpha model (T-307 / T-311) wherever both can be run. On a narrow pitch strip at s = 0.5, three routes agree on the loss probability within 0.007, with no persistent sign: the generator exponential, the actual T-307 jump kernel, and direct mirror streaming of followed orbits. The two older dwell and hazard routes (T-311 dwell, T-307 hazard) agree with the generator too.

Nothing here challenges the old alpha reduction. Throughput is 23 M steps/s at 2,048 paths and saturates near 95 M steps/s from 8,192 paths. **Correction (stage 3–4):** throughput is not the binding cost. Each path is a serial chain of steps run by one thread at 6,000–12,000 steps/s, so a launch takes as long as its longest path. Section 3's reforecast divided total steps by throughput and is superseded by section 7.

**Code and data.**
- Driver: [t339_qh_control.py](../scripts/t339_qh_control.py). It imports t271, t276, t293, t297, t307, t309 and t311 unchanged.
- Throughput probe: [t339_throughput.py](../scripts/t339_throughput.py).
- [Tests](../tests/test_t339_qh_control.py): 6 pass.
- Data: [t339_qh_control.json](t339_qh_control.json). It is the gate record with long per-path lists reduced to n, min, max and mean, plus the code and legacy digests and the probe. The full record, logs/t339/gates.json, is archived.
- GPU: 235 s for the final gate pass (the legacy T-307 / T-311 units, 172 s of it, were cached from the first order-2 run under identical legacy digests). In all, about 6 active minutes this turn against the 15-minute ceiling. CPU: under 1 minute.

## 1. Field, units and tracer

**Field.**
- Boozer field with I = 0: B = Bc(1 + h x + δ cos kζ), where x = √s cos χ and χ = θ − Nζ.
- N = 4, ι = 1.24, D = 2.76, h = 0.12, k = 4. The dial is δ.
- Landreman–Paul normalisation: a = 1.7 m, Bc = 5.7 T, R = 13.6 m.
- Lab normalisation, frozen at δ = 0: V = 444 m³, ⟨B⟩ = 5.86 T, giving Bc 5.90265 T, a 1.40631 m and R 11.2505 m.

**Tracer.** The state is (x, y, ζ, p) with p = Ds + (m/qψₐ) G u/B, and the step is the spec's divided-difference midpoint.
- It is iterated to a scaled residual of 3e-14, with at most 10 iterations, then the step is halved.
- ΔH cancels algebraically.
- The wall is tested at both endpoints and at a Hermite maximum on outward-to-inward turns above s 0.9. The crossing is located by time bisection to 1e-5 in s.
- Kernels are in Warp, FP64. Philox streams are 3,390,000–3,399,999.

## 2. Gates

### Order 0 · conventions and resources: PASS

| Gate | Mark | Result |
|---|---|---|
| J₂ analytic vs quadrature, V, ⟨B⟩, flux inverse | 1e-8 | 4e-15, 4e-15, 1e-15, 1e-16 |
| Analytic field derivatives (host Hamiltonian, finite difference) | 1e-7 | 6.9e-10 |
| Torque on the device (Richardson), sign | 1e-7 | 2.9e-8, sign correct |
| Uniform tube radial change | 1e-10 a | 7.2e-13 a |
| 64-path restart twin, launch-chunk twin, speed-process twin | bitwise | bitwise |
| Dial changes at δ 0.01 / 0.03 / 0.1 (reported) | – | J₂ +1.5e-4 / +1.4e-3 / +1.6e-2; ⟨B⟩ −1.0e-4 / −9.3e-4 / −1.03e-2 |

**Instrumentation** at production precision: lab alphas at 3.52 MeV, δ 0.03, wall on.

| Paths | Steps | M steps/s | Iterations/step | Retries |
|---:|---:|---:|---:|---:|
| 128 | 10⁴ | 3.1 | 5.8 | 0 |
| 512 | 10⁴ | 6.1 | 5.8 | 0 |
| 2,048 | 10⁴ | 23.9 | 5.8 | 0 |
| 2,048 (probe) | 5 × 10⁴ | 23.0 | 5.82 | 0 |
| 8,192 (probe) | 2 × 10⁴ | 90.8 | 5.78 | 0 |
| 32,768 (probe) | 10⁴ | 96.9 | 5.78 | 0 |

- No step failed anywhere.
- The paths lost in these runs (12% by 50,000 steps) are ripple losses at δ 0.03, not a gate.
- The 10⁴-step windows at 128–2,048 paths last only 0.4–0.8 s, so those three rates carry roughly ±15%.
- The probe rows are reproducible to the step: the accepted-step and loss counts are identical on a rerun.

### Order 1 · Landreman–Paul and nonzero loss: PASS

| Gate | Mark | Result |
|---|---|---|
| Exact-symmetry certificate, 5,000 at s = 0.25, 3.5 MeV | zero certified escapes | 5,000 of 5,000 certified. Generic Δs ≤ 0.3663 (s ≤ 0.6163); per-path maximum 0.604 |
| Separate 128 stratified, traced to 0.2 ms | 0 lost | 0 lost; max s 0.367; dH/E 1.5e-13; 26 mirror turners; 5.28 iterations, 0 retries |
| 16 sentinels to 2 ms (57,742 steps) | dH/E < 1e-7, Δμ = 0, ΔP/(qψₐ) < 1e-11 | 6.4e-13, 0, 0.0; 0 lost |
| Forward and back, 100 steps | < 1e-8 scaled | 8.0e-14 |
| Item 5 edge control: 64 hits and 64 closed from s 0.96–0.999, labels by quadrature | all 128 labels correct, hit times within 0.5% | 128 of 128 correct; hit time error max 0.286%, mean 0.044% |
| DOP853 two-transit runs, 16 at δ 0 and 16 at δ 0.03 (regular points) | max Δs < 0.002 after refinement; falls ≥ 3× per halving | 2.87e-4 / 7.18e-5 / 1.80e-5 at steps 0.45 / 0.225 / 0.1125 m; falls 3.99× and 4.00× |
| Phase volume: 4,096 invariant lab launches, 0.2 ms | each change ≤ 0.002 + 4 SE, no loss | s −2.3e-5 (SE 4.7e-4), s² −4.9e-4 (5.2e-4), ξ² −2.2e-4 (7.2e-4), x −3.0e-3 (9.1e-3); 0 lost |

### Order 2 · legacy bridges: PASS

**9a, the existing gates through the adapter.**
- **T-307:** bit, equilibrium, constant-κ, black at 5 T, and the archived tables. All green.
- **T-311 path gates at Te 30 and 24 keV:** frozen and full histories are bitwise identical on 16,384 paths in every law.

**Common speed process.**

| Check | Mark | Result |
|---|---|---|
| New routine against legacy t297, one step | ≤ 2 FP32 ulps | bitwise identical, 0 ulps |
| Closed heat split (D / T / e), 30 keV at 1,024 against exact quadrature 60.89 / 22.46 / 15.38 | 0.5 point | 61.05 / 22.52 / 15.43 |
| Closed heat split, 24 keV, against 66.58 / 19.05 / 13.10 | 0.5 point | 66.52 / 19.03 / 13.09 |
| Mean passage time | 1% | +0.30%, +0.20%, −0.06% and −0.02% (30 and 24 keV, 1,024 and 512 cells) |

**9b, narrow-orbit pitch strip.**
- Fixed s = 0.5, LP normalisation, 3.5 MeV, δ = Φ = 0.
- The loss boundary is λc = 0.843568, with the strip at λc ± 0.01.
- Rates come from t307.rates_from on b⁻²-weighted cell masses.

Loss probability (SE in brackets):

| q (collision clock) | Generator, 512 cells (256) | T-307 jump kernel | Mirror streaming ν = 200 | Streaming ν = 100 |
|---|---|---|---|---|
| 0.01 | 0.1984 (0.1959) | 0.1967 (0.0016) | 0.2039 (0.0045) | 0.2030 (0.0044) |
| 0.03 | 0.2963 (0.2940) | 0.2960 (0.0018) | 0.2952 (0.0050) | 0.2981 (0.0051) |
| 0.10 | 0.4656 (0.4637) | 0.4654 (0.0019) | 0.4725 (0.0055) | 0.4633 (0.0055) |

- **Streaming minus generator:** +0.0054 / −0.0011 / +0.0070 at ν 200 and +0.0046 / +0.0018 / −0.0023 at ν 100.
  - All are inside 0.02 + 3 SE, every SE is below 0.01, and there is no persistent sign.
  - The cadence change is ≤ 0.014 at ν 200 and ≤ 0.003 at ν 100. The last change, 0.003, is inside 0.01 + 2 SE.
- **Hazard twin** (rate 50, loss at q 0.01 / 0.03 / 0.1), also gated against the generator:
  - generator 0.02426 / 0.06590 / 0.18099;
  - T-311 dwell 0.02425 / 0.06645 / 0.18079;
  - T-307 hazard 0.02420 / 0.06711 / 0.18300;
  - streaming 0.0238–0.0254 / 0.0626–0.0698 / 0.1740–0.1873.

**Item 10, Lorentz operator.**
- The new pitch operator and the old t293 tracer in a uniform tube were run for D and T at two kick sizes.
- Legendre P₁ and P₂ decay errors are at most 0.006 in absolute value. The largest, the old routine's P₁ for D at dq 1e-3, is −0.0060, inside 0.005 + 3 SE.
- The old routine's speed is unchanged to 1e-14.

## 3. Throughput and the reforecast of rows 3–6 (superseded by section 7)

**Cost per 10¹⁰ accepted collisionless orbit steps.**

| Paths per launch | Cost |
|---:|---:|
| 512 | 27 min |
| 2,048 | 7.3 min |
| ≥ 8,192 | 1.8 min |

The card is badly under-filled below about 8,192 paths, so **every production launch should pack its rows, twins and temperatures to at least 8,192 paths**. That is a layout choice, not a physics change.

**Unmeasured costs.**
- The collision step (speed process, pitch kick, Philox) is not in these numbers. Taking it at 1.3–2× the orbit cost (U):

| Row | Spec, expected / ceiling (min) | Reforecast, packed (min) |
|---|---|---|
| 3 Bader (0.025 × D37 per path; 1,024 → 4,096 if borderline) | 3–12 / 18 | 1–4 (launch-bound below 8,192 paths) |
| 4 Thermal pairs, 5 and 20 ms | 4–12 / 18 | 2–8 (U: path count per species not yet fixed) |
| 5 D37 α, one 512-path row = 1.14e10 steps | 20–55 / 69 | 2.7–4 per 512-path row packed; about 20–35 for two temperatures with the collision and 0.225 m orbit twins at 512 paths each. 2,048 paths per temperature is about 4× that (90–135), over the ceiling, so 512 per temperature unless a row is borderline |
| 6 Dial, at most 6 amplitudes | 15–50 / 60 | 15–25 for six 512-path rows in one packed launch |

- Rows 3–6 forecast at 35–75 GPU minutes in total, against the spec's 180-minute cap. The spread is the collision cost and the twin layout.
- One 512-path row run unpacked would instead cost about 31 minutes.
- The share of paths still alive falls as alphas are lost or thermalise, so late-time occupancy drops. Long runs should refill or compact.

## 4. Interpretations of the spec

1. **9b normalisation.** The pitch strip uses the LP normalisation at 3.5 MeV (the spec names no normalisation for 9b). The streaming runs use fixed s; that is the narrow-orbit limit the test asks for.
2. **Item 10 collision rate.** The Legendre gate uses an accelerated collision clock (dq 1e-3 and 4e-3 per kick) so that the decay is resolved in a short run. The physical ν(z) table on T-309's 18 quantiles at n0 is reported separately (D: 78.9 s⁻¹ at z 0.355 … 0.705 s⁻¹ at z 2.53).
3. **DOP853 reference.** The reference has no wall, so the candidates are screened for regular orbits (DOP853 s < 0.95 over the window); 1 candidate was rejected as irregular.
   - "Two-transit" is taken as 2 × 2πR/v.
   - DOP853 is run on the finest time grid and the coarser steps are strided from it.
4. **"Away from grazes" in item 5.** A hit must cross s = 1 with Y²(1) > 0.002. An inward start needs a resolved lower turning point. A closed orbit needs 1 − s_turn > 0.002.
   - 173 candidates were drawn for 128 accepted.
   - scipy quad warned (roundoff, subdivision limit) on some candidates. Every accepted label and time was checked against the traced orbit, inside the marks.
5. **Certificate.** It is applied per path (|Δs| ≤ mh G(|w₀| + v/Bmin)/D) as well as through the generic bound.
6. **Flux inverse.** It is defined through the volume fraction (V(s)/V inverted by brentq).
7. **Hazard twin.** It is gated as well, with the T-311 dwell and the T-307 hazard each checked against the generator. The spec only asks for the black jump and streaming routes.
8. **Checkpoints on legacy units.** The legacy T-311 units run about 75 s each inside legacy functions that cannot checkpoint internally. They honour PAUSE through check() hooks between calls and are cached per unit (by legacy digest), so a pause loses at most one unit.
9. **Instrumentation windows.** These are short (spec: 10⁴ steps), hence the extra probe for the reforecast.

## 5. Not done in stage 1–2

Rows 3–6 were not run at stage 1–2, by brief, and nothing in the old modules was edited.

## 6. Stage 3–4: the Bader collisional positive and the thermal pairs

**Code.**
- Driver: [t339_collisional.py](../scripts/t339_collisional.py). It imports the stage 1–2 driver, T-276, T-293 and T-309 unchanged.
- [Tests](../tests/test_t339_collisional.py): 6 pass, and the 6 stage 1–2 tests still pass.
- Records: logs/t339/stage36.json and the final checkpoints (bader.ckpt.npz, thermal.ckpt.npz). The slimmed record is in the data file under `stage3_6`.

**Collision law (spec item 7) on the GPU.** The exact T-276 / T-297 coefficients are evaluated in FP64 for each bath (e, D, T), with local density and temperature along the orbit:
- T-276's 9-term series below Q²e = 0.05, erf and exp above;
- no table and no clamp;
- clocks A₁ = ∫a dl, C₁ and B₁ integrated over every orbit step between kicks;
- the speed update V′ = (1 − A₁)V + √B₁ g + (√C₁ − √B₁)V(g·V)/e;
- the pitch operator with Δq = B₁/e on ξ just before the kick, then u, μ and P reset at fixed position;
- per-bath rate heat 30 keV × (2a_j e − c_j − 2b_j) dl.

### 6.1 Order 3: Bader collisional positive (PASS)

**Set-up.**
- 4,096 alphas at 3.50 MeV (16 groups of 128 sign pairs) at δ = 0, with the lab normalisation (V 444 m³, ⟨B⟩ 5.86 T).
- T = 11.5(1 − s) keV for all species. n_e = 4.8 and n_D = n_T = 2.25 × 10²⁰ (1 − s⁵) m⁻³, keeping the extra electrons.
- Births ∝ n_D n_T T^−2/3 exp(−19.94 T^−1/3) dV/ds.
- Loss at s ≥ 0.99; handoff at E ≤ 1.5 T_i(s).

| Gate | Mark | Result |
|---|---|---|
| Coefficients against direct scipy evaluation (64 speeds × 8 radii × 3 baths, plus lab baths; 5,760 values) | < 2e-5 | 6.5e-15. T-276's own 30 keV triples: 4.6e-15 |
| Heat telescopes per path (sum of kinetic before − after, plus residual, = birth) | 1e-7 | 3.2e-14 |
| Summed rate heat against actual | 0.005 + 3 SE + bias | +0.00047 (SE 0.0016), inside without any bias allowance |
| Bader nominal retention | ≥ 97% | **100%** (0 of 4,096 lost; all 4,096 handed off) |
| Adverse lower bound | ≥ 95% | **99.85%**. Zero events: iid pair bound 1 − 0.05^(1/2,048) = 0.146%, charged at full birth energy |

**Reported alongside the gates.**
- The 0.98 shadow surface and flat dV/ds reweighting change nothing: no path reached s 0.98, so the shifts are 0.0.
- Time series f = 100% at 0.1, 1, 10 and 100 ms.
- Heat split: e 85.2%, D 8.8%, T 6.0% (T_e is 11.5 keV at the axis, so electrons take most of it).
- 72,000 kicks per path; dH/H between kicks ≤ 2.0e-13; 5.27 iterations per step, 0 retries; 869 parallel-velocity sign changes per path on average.
- The longest path took 1.83 × 10⁶ steps; the run took 238 s.
- **Collision cost on the first 10⁴ steps:** 5,830 steps/s per thread with collisions against 12,800 orbit-only on the same 4,096-path deck, so 2.2×. Almost all of that is evaluating the three baths at every step, because temperature varies along the orbit.

**Reading.**
- A perfectly quasi-helical field loses nothing collisionally in the Bader plasma. This is consistent with Bader's < 3% for their best fields, whose losses come from residual asymmetry.
- As the spec says, this is a class control, not a reproduction of their equilibria.

### 6.2 Order 4, thermal half: OPEN on the tail criterion only

**Set-up.**
- D and T at 30 keV, 2,048 paths per unit (16 groups of 64 sign pairs).
- Births ∝ n_e dV; T-309's 18 Maxwellian speed quantiles.
- Fields 0 and ±20 kV/m with Φ = −E_a a s/2.
- Steps of 0.10 and 0.05 m at birth speed with coupled noise, plus a collisionless trace at 0 kV/m.
- 20 ms, 28,672 paths in one launch, 272 s.

Late window (10–20 ms) diffusion, ⟨Δr²⟩/2Δt with no mean subtracted (m²/s); the 95% upper bound is in brackets:

| | 0 kV/m | +20 kV/m | −20 kV/m | Collisionless, 0 kV/m |
|---|---|---|---|---|
| D, 0.10 m | 0.00375 (0.00416) | 0.00412 (0.00457) | 0.00440 (0.00506) | 0.00160 |
| D, 0.05 m | 0.00383 (0.00451) | 0.00384 (0.00429) | 0.00382 (0.00419) | |
| T, 0.10 m | 0.00595 (0.00636) | 0.00623 (0.00737) | 0.00538 (0.00611) | 0.00265 |
| T, 0.05 m | 0.00583 (0.00690) | 0.00552 (0.00608) | 0.00533 (0.00608) | |

| Gate | Mark | Result |
|---|---|---|
| Late upper bound, both species, 0 and ±20 kV/m | ≤ 0.05 m²/s | ≤ 0.0074. PASS |
| Loss by 20 ms | upper < 1% | 1 T ion at +20 kV/m (the same coupled particle at both steps), upper 0.13%; otherwise 0 (pair bound 0.29%). PASS |
| Paired step shift, 0.10 against 0.05 m | ≤ 0.01 + 2 SE | ≤ 0.0007 (SE ≤ 0.0006). PASS |
| Field rotation sign at h = 0 | E×B | χ̇ = −2,409.36 s⁻¹ = −E_a/(a B_c) exactly. PASS |
| Tail: ESS ≥ 100 and largest share ≤ 5%, per deciding species | – | D meets it in every late window (ESS 160–206, share ≤ 3.4%). **T misses it in 3 of 6** (ESS 76, 93, 107; largest share 9.0%, 7.4%, 7.6%). OPEN |

- The early windows are 0.0057–0.0064 (D) and 0.0078–0.0083 (T) m²/s.
- Energy drift is ≤ 6e-12, the solver needed 4.2–4.7 iterations per step, and there were no table clamps or failures.
- The collisionless trace (0.0016 D, 0.0027 T) shows that bounded orbit width is about half the late signal.

**Reading.**
- The chair's banana estimate of about 0.005 m²/s is borne out, an order of magnitude under the 0.05 mark.
- The tail miss is one or two high-quantile T ions carrying 7–9% of a window. Trimming them can only lower the value, so the upper bounds stand as upper bounds.
- The gate as written asks for more T paths. A 4× T rerun would be about 12 GPU minutes (latency-bound by the fastest 0.05 m paths); it was not run.

## 7. Rows 5 and 6: lab alphas and the dial pilot (one packed launch)

**Cost: why one long launch.**
- Each path is a serial chain of steps on one thread, so a launch lasts as long as its longest path; the packed lab launch measured 7,800 steps/s per thread.
- From the drag law at peak density, an alpha travels 1.88 × 10⁷ m from 3.52 MeV to 45 keV at T_e = 30 keV (4.2 × 10⁷ steps at 0.45 m), or 1.50 × 10⁷ m at 24 keV. The spec assumed 10⁷ m.
- The chair ruled against both a new acceleration kernel and a reinterpreted twin. The run was brute force:
  - one packed launch of 8 rows × 512 paths, 4,096 in all;
  - 0.45 m step, cadence 512, the real slowing clock and no shortcuts;
  - capped first at 120 and then at 150 GPU minutes.
- It ran 6,900 s, stopped itself, and was continued from its checkpoint with [t339_lab_extend.py](../scripts/t339_lab_extend.py) for 1,990 s. The first continuation attempt died on its first checkpoint (an open file handle, about 1 minute lost).
- 100.5 million steps on the longest path, at 10,600–13,600 steps/s per thread late in the run.
- 52 of 4,096 paths were still alive at the cap and are censored, each bounded by its current energy.
- **The dial rows were launched before row 5 was scored** (chair's ruling, relaxing the spec's "dial only after order 4 passes").
- The k = 12 twin was left out. The spec's step rule (k vBΔt/G ≤ 0.2) needs 0.19 m at k = 12, which would make its paths 2.4× the longest δ = 0 path and break the cap.

### 7.1 Row 5 (order 4, alpha half): PASS

**Set-up.**
- D37 plasma: n₀ 5 × 10¹⁹ m⁻³, n_e(s) = n₀(1 − s²), T_i 30 keV.
- 3.52 MeV births ∝ n_e² dV; loss at s ≥ 1, handoff at 45 keV.
- 512 paths per row in 16 groups, δ = 0.

| Row | f | Lower 95% (adverse) | Censored paths (energy, points) | Lost | Mark | Result |
|---|---|---|---|---|---|---|
| T_e 30 keV | 100% | **99.03%** | 12 (0.59) | 0 | lower ≥ 85% | PASS |
| T_e 24 keV | 100% | **99.71%** | 2 (0.12) | 0 | lower ≥ 85% | PASS |
| Collision twin (512 → 1,024), paired shift | 0.000 nominal; −0.00004 (30 keV) and −0.0001 (24 keV) adverse | | | | < 1 point + 2 SE | PASS |
| 0.45 → 0.225 m orbit twin | not run | | | | | see below |

- Heat telescoping ≤ 3.2e-14.
- Rate minus actual heat is +0.004 to +0.006 (SE 0.006–0.007).
- Heat split e / D / T is 61.8 / 22.7 / 15.6% at 30 keV and 67.5 / 19.3 / 13.3% at 24 keV, against the exact closed split of 60.9 / 22.5 / 15.4% at 30 keV.
- dH/H between kicks ≤ 8.5e-13; 0 retries.

**The orbit twin is not run, by the chair's rule.** It runs only for a row within its error of a mark it decides, and neither δ = 0 row is: both are ≥ 14 points clear of 85%. The orbit-step evidence that exists:
- order 1 DOP853 convergence is fourth order, with Δs 7.2e-5 at 0.225 m;
- the thermal paired step shift is ≤ 0.0007 m²/s;
- the collision twin shift is zero.

**Reading.**
- An exactly quasi-helical field loses nothing in the lab plasma either. The lab screen passes it with 14 points to spare.
- The chair's 3–8 points of expected loss did not appear: the δ = 0 orbits born outside s 0.55 stay confined.

### 7.2 Row 6 pilot (order 5): the screen fails already at δ = 0.003

**Set-up.**
- T_e = 30 keV, k = 4.
- Same starts and streams as the δ = 0 row; births reweighted by the b⁻² ratio.
- The δ = 0 constants are frozen.

| δ (ripple RMS δ/√2) | f | Two-sided 95% | Δf against δ = 0 (paired) | Energy lost above 1 MeV (points) | Lost / handoff / censored | f at 1, 10, 100 ms |
|---|---|---|---|---|---|---|
| 0 | 100% | 99.0–100% | – | 0 | 0 / 500 / 12 | 100, 100, 100% |
| 0.003 (0.0021) | 79.0% | 75.4–82.1% | −21.0 ± 1.5 | 18.9 | 205 / 299 / 8 | 99.6, 98.8, 96.0% |
| 0.01 (0.0071) | 71.1% | 66.5–75.6% | −28.9 ± 2.1 | 25.9 | 294 / 213 / 5 | 98.2, 96.1, 92.3% |
| 0.03 (0.021) | 61.7% | 56.4–66.9% | −38.3 ± 2.4 | 35.0 | 363 / 144 / 5 | 95.2, 92.5, 83.3% |
| 0.10 (0.071) | 49.3% | 43.2–55.3% | −50.8 ± 2.8 | 47.8 | 419 / 90 / 3 | 78.8, 71.3, 65.4% |

Censored energy is ≤ 0.4 points in every dial row.

**First observed straddles** (opposing two-sided 95% bounds; this is a pilot):

| Mark | Bracket (δ) | Inside the bracket, unresolved |
|---|---|---|
| 0.85 | **0 to 0.003** | none |
| 0.80 | **0 to 0.01** | δ = 0.003 (75.4–82.1%) |
| 0.75 | **0.003 to 0.03** | δ = 0.01 (66.5–75.6%) |

- The 75–79% interval is not resolved: no row is confirmed inside it, and the δ = 0.003 half-width is 3.4 points.
- The brackets are pilot-selected and need fresh confirmation groups at fixed endpoints (spec 1.5). No orbit twin is required by the chair's rule: no bracket edge lies within its error of the mark it decides. δ = 0.003 is 2.7 SE above 0.75 and 4.1 SE below 0.85.

**Reading.**
- Breaking the symmetry with a single m = 0, n = 4 mirror term of 0.3% of B_c (RMS 0.21%) costs 21 points of alpha energy, almost all of it above 1 MeV (18.9 points).
- The loss is late, over the slowing-down, not prompt: 4% by 100 ms, 21% by the end.
- Lost alphas are born across the core (median s 0.35).
- The lab's 85% screen is therefore far more sensitive to symmetry breaking than the spec's planned pilot range (0.003–0.10) assumed. The 0.85 crossing sits below δ = 0.003, and resolving it needs amplitudes of 10⁻³ and below.
- For scale, T-311 lost 20.6–20.9 points (T-383) at or above 1 MeV at 30 keV. At δ = 0.003 this field already loses 18.9.
- As the spec warns, the transferable lesson is not a universal δ. It is that energy-weighted first passage above 1 MeV is set by slow, collisional symmetry-breaking transport over the whole slowing-down time.

**Numerics at δ > 0.**
- dH/H between kicks is 3.5e-10 (δ 0.003) to 1.3e-8 (δ 0.10), against ≤ 1e-12 at δ = 0.
- The iteration needs 5.7–6.9 iterations per step and halves the step on 0.6–49 million occasions over the run (retries are 0 at δ = 0). That is about 1% of steps at δ 0.10, converging after halving.
- Heat telescoping ≤ 2.4e-14; rate minus actual inside its SE.
- These rows are solved to the same tolerance, but they use the step-halving branch that the δ = 0 gates never exercised.

## 8. Interpretations of the spec (stages 3–6)

1. **Coefficients.** They are evaluated exactly on the device rather than from tables; the spec allows "evaluate the exact expressions".
2. **Clocks.** They are integrated over every orbit step, so there is no midpoint-only sampling and the 128-path midpoint check does not apply.
   - A kick interval closes when ∫g dl ≥ 1/R, with g = (n_e/n₀) max_j θ_j^−3/2, or after 60 µs × 512/R.
   - The first interval is jittered by a uniform fraction.
   - Cadence-512 kicks use the summed pair of cadence-1,024 normals.
3. **Bader orbit-step cap.** dt ≤ τ★/(R g(s_reach)), with s_reach = s + the exact δ = 0 excursion bound, recomputed at each kick. This is "limit each interval by the fastest bath encountered".
4. **Bader set-up details.**
   - τ★ at n₀ = 4.8 × 10²⁰ with lnΛ 20, as T-276.
   - Births limited to s < 0.99; beyond that is the loss region, with negligible weight.
   - Shadow: the first step ending at s ≥ 0.98 counts as a loss at that energy.
   - Flat dV/ds: births reweighted by (1 − h²s)^3/2.
   - 4,096 paths rather than 1,024; the run is latency-bound, so the extra paths are free.
5. **Zero-event bounds.** They use the iid pair bound and charge full birth energy.
6. **Thermal step order.** Lie splitting (orbit step, then kick at fixed kinetic energy and position) replaces half-flight, kick, half-flight; the sequences differ only by half a step at the ends. ν is taken at the local kinetic energy, so Φ changes it.
7. **Thermal speeds.** Each pair draws a Latin-hypercube quantile and takes its bin's representative speed, as T-309's bins_for does. The ordinary population is used; λ/λ_c strata are not drawn.
8. **Thermal scorer.** The T-314 window estimator is reimplemented with 16-group t intervals, because its loaders are tied to T-314's files; the tail statistic is t306.tail's. Radius is the flux proxy r = a√s.
9. **Thermal noise.** D and T use separate keys. The field units share starts and noise, so they are paired across fields.
10. **Rows 5–6.**
    - Censored paths count as retained in the nominal f, and as lost at their current energy in the adverse f, the lower bound and the two-sided interval.
    - Straddles use opposing two-sided 95% bounds; rows whose interval contains the mark are reported as unresolved inside the bracket.
    - Dial Δf is paired on the same starts and streams.
    - The δ = 0 constants are frozen.

## 9. Not done

- **Dial confirmation.** Fresh confirmation groups at the bracket endpoints, amplitudes below 0.003 (needed to place the 0.85 crossing), the 24 keV dial and the k = 12 twin. These are the chair's call.
- **Orbit twin.** The 0.225 m orbit twin was not required by the chair's rule.
- **Thermal tail rule.** The 4× T rerun was not run (chair: leave OPEN).
- **Bader extras.** The Bader collision-cadence twin and an Euler-bias measurement were not run.
