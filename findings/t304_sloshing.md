# T-304 · How long a 475 keV sloshing deuteron keeps the plug charged (M profile, 3 T)

**PRELIMINARY.** The kernel is new and has had no review. Its gates pass: G0–G4; G6 for the peak residence, but not for the long-time residence at the dip. G5 passes at 32,768 births (T-378 replay, `logs/prg01_304_32k/g5b_32k.json`): every item is true, and the 25 µs outer-transmission difference is −0.00366 ± 0.00237 (3 SE 0.0071, below the 0.01 mark). At 16,384 paths it had been "difference passes, resolution marginally unmet": the difference (0.0048) passed, but the resolution item missed by 0.0000027 (3 × 0.003334 = 0.0100027), and T-378's same-settings replay reproduces that unit digit for digit. The baths are frozen, including the isotropic beam self-bath.

**Plain words.**
- **Residence and power.** With a perfectly selective pump (s = ∞), an injected deuteron spends the equivalent of **0.168 s** supporting the peak at 24 keV, and 0.169 s at 30 keV. That is **213 MW** of beam (212 MW at 30 keV), about 50 MW more than the 164 MW the T-301 least-total ledger leaves. Even s = ∞ does not reach the 0.219 s that ledger needs.
- **Pump at 30× rejection.** The residence falls to **0.089 s (404 MW)**, which is over the 300 MW gross limit. The beam stays within 300 MW only for s ≥ 91, and within 261 MW for s ≥ 203.
- **One current cannot charge both stations.** At s = ∞ the dip needs 51 A and the peak 435 A. So the current that holds the peak puts at least 8.5 times the required positive charge into the dip; τ_b is a lower bound, so the overfill could be larger. At s = 30 the overfill is 1.46 times. The two currents fall within ±10% of each other only near s = 1, which costs 3.5 GW.
- **Why the dip overfills.** Most ions are lost within a few hundred milliseconds over the outer saddle. Those that diffuse to ε < 0 stop reaching the peak but stay trapped between T and b for seconds, and they fill the dip.
- **Outer potential at 0 kV.** Moving the outer mirror to 0 kV moves the saddle from 32 to 53.5 keV. That makes the peak residence **2.74 times** longer: 0.469 s, 77 MW at s = ∞; 0.164 s, 218 MW at s = 30. The least s for 164 MW becomes 56. It does not fix the charge test: the ratio of dip current to peak current is still 0.14 at s = ∞ and 0.67 at s = 30.
- **Where the energy goes.** 94% of injected ions leave over the outer saddle with W ≈ 442 keV. Only 3.4% of the injected energy reaches any bath while the ions are trapped. Connected electrons take 1.3%, and the clipped warm well 0.03%.

## Model (what was run)

The full specification is [notes/t304_sloshing_spec.md](../notes/t304_sloshing_spec.md) (Astra desk). This run built priorities 1–5 of its §7, without the finite-flight layer, injector attenuation or gyro-integral table.

- **Geometry and source.** The sealed T-298 M faces at 3 T, with two-end area 2π·1.644²·3/B. Deuterons are born at b with W = 445 keV and ε uniform in [13, 25] keV, stratified within groups of 512.
- **Walker.** Bounce-averaged with a random phase:
  - exact face-model turning points and flight times;
  - a phase drawn uniformly in flight time;
  - one Itô kick per step, with every bath taken at that point;
  - Kahan-compensated updates of (y, k).
- **Boundary.** Instantaneous, tagged T-only (choke), O-only (outer), both, disconnected, or handoff at W ≤ 60 keV.
- **Frozen baths:**
  - fuel: the T-298 M (iii) field with passing density on the faces;
  - connected cold electrons, launched from T;
  - the clipped 120 keV warm well (N_t 0.38282);
  - the 820 keV hot shell;
  - a Maxwellian beam self-bath at T_s = 2(445 − Φ)/3 on a 5 mm lookup.
- **Pump.** s = ∞ / 30 / 1 enter as survival weights on one set of trajectories.
- **Residence and currents.** Residence is measured on slices 0.10 / 0.05 / 0.025 m wide at b and p, against the static template on the same slices: f⁰_p05 = 0.02171, f⁰_b05 = 0.004745; the template densities are 0.3337 and 0.02636 n₀. Then τ_i = R_i/f⁰_i, P = 35.9/τ_p MW, and I_req,i = e·V_i·n_req,i/R_i on one normalisation.
- **Charge targets** come from the actual face profile: n_req = 0.0238 (b) and 0.3234 (p) at 24 keV, and 0.0271 / 0.3283 at 30 keV. With T-300's frozen 0.0264 / 0.3284, the current ratio at s = ∞ becomes 0.129 instead of 0.118.
- **Run size.** The primary runs used 8,192 paths (16 groups) at 100 µs with a 10 s horizon. Streams are 3,040,000–3,049,999. GPU time: 552 s of job wall, including the gates, an 18 s kernel compile and a 37 s yield to T-306, plus 12 s for the G5 refinement; about 9.4 minutes in all. The production walker ran at 4.8×10⁶ kicks per second.

## Gates

| Gate | Result |
|---|---|
| G0 | τ_D 0.08148 s and v★ 1.6956×10⁶ m/s. The table agrees with the host triple to 4×10⁻⁸ on its nodes, and the triple agrees with the independent quadrature to 7×10⁻¹⁶. Small-speed limit exact. Frozen field is 2 × 32, and the face passing averages equal the stored bins exactly. Warm C₀ = 0.79830 and n_w,p = 0.30561; zero at b and at O. n_conn at b is 0.03328 (30 keV) and 0.03001 (24 keV); at p (endpoint-only, 30 keV) 0.023689, the same as the actual profile, so the intermediate maximum shifts nothing. RNG known-answer test passes; counter families are disjoint. **PASS** |
| G1 | L_eff 10.538 m; legs 4.728 / 4.007 / 1.802 m; slices within 0.2% of T-300's analytic profile; template n_p 0.3337, n_b 0.02636. Going from 16 to 32 nodes shifts L_eff by 0.02%; doubling the faces shifts L_eff by −0.05% and f_p05 by +0.13%. ∫n_s² dV changes 0.13% between 5 and 2.5 mm. Turns lie within 1.4 mm of analytic (inner 7.69–8.07 T, outer 4.39–4.72 T). Kick-free device: (y, k) bitwise unchanged with no fates; residence fractions within 0.1% of FP64; phase sampler legs within 4 binomial SE on 409,600 samples per ε. Resolved walker legs within 0.5% over 2,000 bounces. Classification near the saddle (31.5–33.5 keV) matches the face oracle. **PASS** |
| G2 | OU with paired normals at 30 / 24 keV: ⟨K(t_s/2)⟩ = 203.57 ± 0.66 / 197.10 ± 0.59 keV, against 203.19 / 197.50. Fitted t_s = 6.578 / 4.684 s, against 6.562 / 4.696. Step shift 0.02%; drag only 174.70 keV, against 174.74. First passage to 90 keV with the full triple: 5.934 ± 0.020 / 4.183 ± 0.013 s, against the backward equation's 5.875 / 4.150 (+1.0% / +0.8%; halving the step moves it −0.4% toward the reference). **PASS** |
| G3 | Pitch-band exit extrapolated from 4 / 1 / 0.25 µs: 3.449 ms, against 3.425 ms; successive extrapolations differ by 0.1%. Upper-edge probability 0.499, against 0.495. **PASS** |
| G4 | Pump-only S and R agree with their exact forms to 9×10⁻¹⁴. With a constant CX rate, the pump/CX branching is exactly 2/3. Fates plus live sum to 1 within 2×10⁻¹⁵. Path heat plus W closes to 4×10⁻⁵ keV on the worst path (2×10⁻⁸ signed). Chunk sizes 37 vs 256/1/1000 give bitwise-equal paths. Path minus generator heat is −0.49 ± 0.78 keV, against a predicted −0.0002. **PASS** |
| G5 | Resolved against averaged on the same births, 24 keV. At 0.25 and 1 ms every item passes: ΔW, variance of ε, p residence and transmissions. At 10 ms with 2,048 paths the outer transmission **fails the 0.01 mark**: resolved 0.105, averaged 0.116 (100 µs) and 0.093 (50 µs), with an SE of the difference of 0.009. Refined to 16,384 fresh births: resolved 0.1038, averaged 0.1007 / 0.1042 / 0.0989 at 100 / 50 / 25 µs, differences ≤ 0.005 ± 0.0033. p residence agrees to 0.6% (25 µs) and the variance and ΔW pass. 16 against 32 ticks per L shifts the p residence by 0.13%. At 16,384 paths the 25 µs difference is 0.0048 against the 0.01 mark, but the resolution item (3 SE of the difference below 0.01) fails by 0.0000027: 3 × 0.003334 = 0.0100027 (`logs/t304/units/g5b.json`, `outer_resolved_at_3se: false`, `all_ok: false`). **Passes at 32,768 births** (T-378, `logs/prg01_304_32k/g5b_32k.json`, 13.7 s): resolved 0.1046, averaged 0.0975 / 0.1037 / 0.1009 at 100 / 50 / 25 µs, differences −0.00708 ± 0.00235 / −0.00092 ± 0.00239 / −0.00366 ± 0.00237 (3 SE at 25 µs 0.0071); all five items true. |
| G6 | See below. **τ_p passes; τ_b(∞) fails the step gate.** |

**G6 detail.** Paired ratios on groups 0–3 (2,048 paths), relative to 100 µs at 24 keV. The 30 keV doubled-face long-time dip ratio depends on the wall-clock limit (0.832 archived, 1.083 on [replay](t378_replay_audit.md)). Neither run agrees with 24 keV within 0.3 points. The peak decision is unchanged.

| | p05, s = ∞ | p05, s = 30 | p05, s = 1 | b05, s = ∞ | b05, s = 30 |
|---|---|---|---|---|---|
| 50 µs | 1.013 ± 0.027 | 0.992 ± 0.020 | 0.993 ± 0.010 | 1.116 ± 0.052 | 1.041 ± 0.020 |
| 25 µs | 0.995 ± 0.026 | 0.977 ± 0.014 | 0.990 ± 0.012 | **1.246 ± 0.019** | 1.032 ± 0.020 |
| Faces ×2 at 50 µs | 1.009 ± 0.031 | 0.992 ± 0.019 | 0.994 ± 0.010 | 1.035 ± 0.053 | 1.042 ± 0.020 |

- **Peak residence.** All raw shifts are below 5%, and removing the coarsest level changes no sign. The √Δt extrapolation from 50 and 25 µs gives 0.95 (∞), 0.94 (30) and 0.98 (1). Its uncertainty is about ±7%, so it is unresolved. Taken at face value it would raise the powers by about 5%: 224 MW at ∞ and 430 MW at 30.
- **Dip residence at s = ∞.** This depends on the time step. At 25 µs, 5.2% of ions are still alive at 10 s, against 3.9% at 100 µs, and τ_b(∞) is 25% longer. The cause is not diagnosed. The shift goes in the direction that makes the dip more overfull.
- **Faces ×2 units.** These hit their wall allotment with 92 (24 keV) and 122 (30 keV) of 2,048 paths still alive at 6–9 s. Only s = ∞ is affected.
- **Statistics, s = ∞, 24 keV.** τ_p has an effective sample size of 2,456 of 8,192, a pooled top-ten share of 1.95% and a largest group of 7.4%. τ_b has an effective size of 888 and a top-ten share of 2.6%. The τ_p group SE is 1.5% (95% half-width 2.9%).

## Residence and power (s is the pump rejection; 0.05 m slices)

| T_e | s | τ_p (s) | P = 35.9/τ_p (MW) | τ_b (s) | I_req b / p (A) | I_b / I_p | Both within ±10% |
|---|---|---|---|---|---|---|---|
| 24 | ∞ | **0.168 ± 0.003** | **213** | ≥ 1.33 ± 0.04 | 51 / 435 | 0.12 | no |
| 24 | 30 | **0.0890 ± 0.0008** | **404** | 0.121 | 563 / 823 | 0.68 | no |
| 24 | 1 | 0.0100 | 3,574 | 0.0091 | 7,510 / 7,291 | 1.03 | yes |
| 30 | ∞ | **0.169 ± 0.003** | **212** | ≥ 1.31 ± 0.04 | 59 / 439 | 0.13 | no |
| 30 | 30 | **0.0890 ± 0.0008** | **403** | 0.121 | 642 / 835 | 0.77 | no |
| 30 | 1 | 0.0100 | 3,575 | 0.0091 | 8,544 / 7,404 | 1.15 | yes |

- **Least s.** No pump rejection meets 164 MW at either temperature. 300 MW needs s ≥ 91 at 24 keV (90 at 30 keV), and 261 MW needs s ≥ 203 (199). These come from reweighting the p05 age histogram; the reweighted values match the exact s = 30 and 1 accumulations to 0.1%.
- **Slice choice.** Going from 0.05 to 0.025 m changes τ_p by +0.2% (∞) and +0.3% (30), so the 0.05 m slice is scored. The 0.10 m slice is 1% lower.
- **Charge at the peak current.** At s = ∞ the peak current gives the dip 8.5 times its required positive charge.
- **Censoring.**
  - At s = 30 and 1 every history ends (S_live below 10⁻¹⁵).
  - At s = ∞, 3.9% are alive at 10 s (W ≈ 327 keV, mostly at ε < 0). Of τ_p(∞), 17% accrues after 1 s and 6.5% after 3.16 s.
  - τ_p(∞) is therefore a restricted lower bound. Reaching 0.219 s would need the survivors at 10 s to add 30% more peak occupancy.
  - The restricted physical mean is 0.89 s. Survival is 0.90 at 10 ms, 0.42 at 0.1 s, 0.25 at 0.3 s, 0.146 at 1 s, 0.090 at 3 s and 0.039 at 10 s (the live fraction at the horizon).
- **Charge target at T_e.** At 21.6 keV the residence is unchanged (control iii below), so the beam cost is the same 211–213 MW against T-301's 163.7 MW room.

## Controls (24 keV, 2,048 paths, groups 100–103; paired ratios against the baseline on the same births)

The baseline on these births gives τ_p = 0.171 / 0.091 / 0.0102 s at s = ∞ / 30 / 1.

| Control | τ_p ratio, ∞ | τ_p ratio, 30 | P at ∞ / 30 (MW) | I_b/I_p at ∞ / 30 | Least s for 164 MW |
|---|---|---|---|---|---|
| (ii) Outer mirror at 0 kV (saddle ε* 53.5 keV) | **2.74 ± 0.05** | 1.80 ± 0.01 | 77 / 218 | 0.14 / 0.67 | 56 |
| (i) No beam self-bath | 2.03 ± 0.05 | 1.59 ± 0.01 | 103 / 247 | 0.17 / 0.84 | 91 |
| (i) Shell self-bath (1% spread) | 0.998 ± 0.015 | 0.984 ± 0.008 | 211 / 400 | 0.12 / 0.66 | none |
| (iii) T_e = 21.6 keV | 0.996 ± 0.002 | 1.001 ± 0.001 | 211 / 394 | 0.11 / 0.62 | none |
| (iv) 0.5° rms source spread (mono 475 keV) | 0.911 ± 0.023 | 0.914 ± 0.004 | 231 / 431 | 0.12 / 0.65 | none |
| (v) CX at 10¹⁴ m⁻³ | 0.969 ± 0.003 | 0.994 ± 0.000 | 217 / 396 | 0.16 / 0.68 | none |
| Hot shell ×0 / ×2 | 0.999 / 0.996 | 1.000 / 0.998 | 210 / 211 | 0.12 | none |

- **(ii) Outer mirror at 0 kV.**
  - Only the beam's potential beyond p and its self-bath are changed. The fuel, electron, warm and hot baths and the station targets stay at the base profile.
  - 9.8% of ions are still alive at 10 s, and 30% of τ_p(∞) accrues after 1 s, so 0.469 s is a lower bound.
  - It halves the beam power at s = ∞ and lets s ≥ 56 meet 164 MW. The dip is still overfilled about 7 times.
- **(i) Self-bath controls.**
  - With no self-bath the power moves by 110 MW, which exceeds the specification's 20 MW threshold. The result is therefore **UNCHECKED for the physical (gyrotropic) beam**, which was not built.
  - A beam that carries the charge cannot have zero density, so "no self-bath" measures leverage, not a bound.
  - The isotropic shell, at the same density, changes nothing.
  - With no self-bath the two stations would just meet within ±10% at s = 30 (0.84), at 239–247 MW.
- **(iv) 0.5° source spread.** 6.6% of ions are lost promptly (forecast about 7%).

## Where the energy goes (s = ∞, 24 keV; percent of the 475 keV injected)

**Fates.** Fractions of injected ions, with the mean W at the fate:

| Fate | s = ∞ | s = 30 |
|---|---|---|
| Out over the outer saddle | 93.9% (W 442 keV) | 63.7% (W 446 keV) |
| Pumped | — | 36.3% (W 437 keV, K 402 keV) |
| Choke (T) | 0.71% (W 140 keV) | — |
| Handoff at W ≤ 60 keV | 1.5% | — |
| Alive at 10 s | 3.9% (W 327 keV) | — |

At s = 1, 90% are pumped.

**Heat to baths** (generator), with zones (T→b / b→p / p→turn):

| Receiver | s = ∞ | Zones at s = ∞ | s = 30 |
|---|---|---|---|
| Connected cold electrons | 1.28% | 1.05 / 0.22 / 0.01; 0.99% at 30 keV | 0.20% |
| Fuel D + T | 1.50% | — | 0.16% |
| Beam self-bath (artificial reservoir, no credit) | 0.55% | — | 0.21% |
| Clipped warm well | 0.032% | — | 0.007% |
| Hot shell | −0.003% | — | — |

- **Total generator heat** is 3.35%; the path estimator gives 3.25%.
- **Heating zones.** The barrier zone (|z − z_b| ≤ 0.75 m) receives 0.40% in all; the peak zone (|z − z_p| ≤ 0.28 m) receives 0.22%, almost all of it beam self-exchange.
- **Bottom line.** The beam's energy leaves mainly as fast ions over the outer saddle; the electrons that could return heat get about 1%.

## Forecast scoring

| Who | Forecast | Measured | Score |
|---|---|---|---|
| Chair | τ_p 0.14 s (0.09–0.20) | 0.168 | **HIT** |
| Chair | P 255 MW (180–400) | 213 | **HIT** |
| Chair | τ_p below 0.219 s | 0.168 | **HIT** |
| Chair | τ_p 2.5–5 times longer with the outer mirror at 0 kV | 2.74 | **HIT** |
| Desk (peak range ×0.55–1.8) | τ_p 0.17 / 0.18 s at 24 / 30 keV, s = ∞ | 0.168 / 0.169 | **HIT** |
| Desk | τ_p 0.083 / 0.085 s at s = 30 | 0.089 / 0.089 | **HIT** |
| Desk | Physical time 1.1 / 1.2 s (×0.4–2.5) | Restricted mean 0.89 / 0.88 | **HIT** |
| Desk | Physical time 0.11 s at s = 30 (×0.65–1.45) | 0.109 | **HIT** |
| Desk | Outer exits 80–95% at ∞, 50–75% at 30 | 94% / 64% | **HIT** |
| Desk | Few chokes | 0.7% | **HIT** |
| Desk | Band stay about 4 ms (1–10) | Mean 4.3, median 2.7 ms | **HIT** |
| Desk | s = 1: about 0.009 s, several GW | 0.0090 s, 3.6 GW | **HIT** |
| Desk | Electron heat 0.2–1.5% | Connected 1.28% / 0.99%; warm 0.03% (forecast 0.08, within ×0.2–5); hot −0.003% | **HIT** |

## Deviations and open items

- **Outer-potential control.** It changes only the beam's potential and self-bath; the other baths and the charge targets stay at the base profile.
- **Station targets** are face values on the actual profile, not T-300's frozen 0.0264 / 0.3284. The frozen targets change the current ratio by under 10%.
- **G5** needed added units after the 2,048-path 10 ms transmission failed its 0.01 mark by sampling. At 16,384 paths (`g5b`) the difference passed but the 3-SE resolution item missed by 0.0000027; at 32,768 births (T-378) every item passes (25 µs difference −0.00366 ± 0.00237).
- **G6 fails for τ_b(∞)**: +25% at 25 µs, cause not diagnosed. The √Δt extrapolation of τ_p is unresolved (about −5% ± 7%).
- **Checks not done:**
  - G1's T-298 near-grazing sub-check;
  - G3's repeat with ν from a frozen table row;
  - the G5 shallow-ε and near-separatrix tagged comparisons;
  - a split restart across processes (chunk-size determinism only);
  - the I-weighted source sensitivity.
- **Not built (chair's ruling):** the finite-flight layer, injector attenuation and the gyrotropic self-bath table. The self-scattering leverage (factor 2.0) leaves the result UNCHECKED for the physical beam.

## Files

[Data](t304_sloshing.json) · [Driver](../scripts/t304_sloshing.py) · [Host module](../scripts/t304_host.py) · [Kernel](../scripts/t304_kernel.py) · [Scorer](../scripts/t304_score.py) · [Tests](../tests/test_t304_sloshing.py) · [Specification](../notes/t304_sloshing_spec.md). Units are in `logs/t304/units`.
