# T-314 · Do locally closed returns still throw thermal ions out under rotation?

**Plain words.** Yes. On the T-312 circuit (two 150 m legs at 3 T, each end closed by three 12 T half-turns), thermal D and T ions spread radially at about 0.2–0.3 m²/s in the 10–20 ms window at ±20 kV/m and in the 150 kV/m r⁴ shear case. That is two to six times the lab's 0.05 advance line and above its 0.10 park line. All three deciding cases meet the park rule on their 95% intervals. At zero field the picture is worse in a different way: ions that turn back inside the 12 T connectors drift straight to the wall (1.0% of D and 1.2% of T lost in 5 ms; a coherent drift, not diffusion). Rotation stops that loss, but it leaves a spread carried by fast passing ions.

**What kind of test this is.** A kinematic screen only. The round vacuum tube has no stabiliser and an uncorrected axis offset of 0.256 a against 0.1 a (T-318) (Astra, [`notes/t315_return_stability.md`](../notes/t315_return_stability.md)). A fail parks this geometry under this field prescription; a pass would have earned no design credit. The 150 kV/m shear case carries a 123 kV bias with no energy or charge source for it, so it has no stability standing either. A 20 ms survivor would not have been a confinement time.

**Trust: PRELIMINARY.** The park numbers are clear, but §6.1's decision-quality test fails for every deciding row. The 10–20 ms increments are heavy-tailed (ESS 14–56 against the required 100; largest single path 7–23% against 5%). The original twins ran to 5 ms only. T-378 checked 10–20 ms for D at +20 kV/m alone. The 0.10 and 0.05 m estimates agree within noise (0.290 ± 0.075 and 0.218 ± 0.030 m²/s, paired SE 0.090). The robustness bounds below say how far the park survives the tail. The collision rate in the shear case is frozen at birth speed while 26–28% of paths change kinetic energy by more than 20%, so that case is an unbounded estimate.

## Setup

- **Kernel.** The sealed T-293 guiding-centre kernel, read as text and compiled as its own module (sealed files untouched), with these changes:
  - T-312 axis, geometry and metric, with B_L = 3 T;
  - n_pk 5.94e19 with the 1 − x⁴ profile (T-312's 3 GW normalisation), which sets the collision rate;
  - wall at a/√b + 0.5 m, tested at both step ends;
  - a = 1.644 m.
- **Pitch band.** Measured from the local |B| maxima of both connectors over 313 field lines of the plasma section: λ 0.2333–0.2500 (p 0.933–1.0). Strata B and D are 0.031 wide on either side.
- **Launch.**
  - Births weighted g₃ n, with pitch assigned at the local kinetic energy.
  - T-309's 18 Maxwellian speed quantiles at T_i 30 keV.
  - 1,024 sign pairs per species and field.
  - Δs 0.10 m on a 0.05 m noise grid; collision rate at each bin's speed.
- **Fields.** E_a is the edge field of rigid rotation; E_a > 0 is outward.
  - 0, ±10 and the response-peak pair: 5 ms.
  - ±20 kV/m and the shear case: 20 ms.
  - Response peak −42 kV/m (|R| 20.2 on D forward p 0.99, the second circuit harmonic of the 21 kV/m resonance; +42 ties it to 3e-7 and served as the control).
  - Shear case: Φ = −E_eq a x⁴/2 at +150 kV/m, the sign of the ±20 pair with the smaller worst-species 5 ms scale (+20: 0.32; −20: 0.40 m²/s).
  - 0.05 m twins of ±20 and the shear case on identical starts and noise, 5 ms.
- **Streams.** Philox cases 50–57 (2,935,000–2,935,799); numpy seeds 2,937,000+.

## Gates (all pass)

| Gate | Result |
|---|---|
| T-306 E60_0.1_T on the old axis through the patched source (binned runner, one-warp blocks) | R, r0, ev, cnt, kick, status bit for bit; passed in both full jobs |
| Uniform tube at 3 T | dX 0, dE 0 |
| T-293 analytic arc kicks (b = 4, 3 keV, X 2.5 mm) | worst rel. error 3.5e-4 (limit 5e-3); pair cancellation 7.0e-4 (limit 1e-3); reversal same direction |
| Straight-tube E×B rotation, linear and r⁴, three radii | rel. error ≤ 7e-16, same direction |
| Time reversal on the T-312 circuit (200 m) | 2.5e-10 m |
| Lorentz operator (Legendre decay, isotropy, narrow escape) | pass |
| Monitors, gate runs (128 D, 128 T, 2 ms at 20 kV/m) | energy drift ≤ 1.6e-8; μ exact; B∥* deviation ≤ 1.3e-6; no bad steps |
| Monitors, all production units | energy drift ≤ 3.9e-5; B∥* deviation ≤ 6.7e-6; no g₃ or B∥* failures |

## Results

The rate is mean (Δ|X|)²/(2Δt) in m²/s with 95% interval (8-group jackknife). "Late" is the 10–20 ms increment; "0–5" is the 5 ms scale. Wall is the weighted fraction of the envelope that reached the wall over the run.

| Case | Window | D: rate (95%) | T: rate (95%) | Heat-weighted D / T | Wall D / T |
|---|---|---|---|---|---|
| E0 | 0–5 | 2.90 (2.48–3.32) | 3.17 (2.74–3.60) | 4.76 / 5.47 | 1.00% / 1.19% (5 ms) |
| +10 | 0–5 | 0.46 (0.35–0.57) | 0.63 (0.48–0.79) | 0.88 / 1.16 | 0.11% / 0.17% |
| −10 | 0–5 | 0.85 (0.69–1.01) | 1.16 (0.79–1.52) | 2.21 / 3.01 | 0.17% / 0.26% |
| **+20** | **late** | **0.29 (0.14–0.44)** | **0.33 (0.22–0.43)** | 0.67 / 0.59 | 0.03% / 0.12% (20 ms) |
| **−20** | **late** | **0.22 (0.16–0.27)** | **0.27 (0.22–0.33)** | 0.43 / 0.44 | 0.03% / 0.04% |
| **shear +150** | **late** | **0.20 (0.16–0.24)** | **0.24 (0.20–0.28)** | 0.36 / 0.35 | 0 / 0 |
| −42 (response peak) | 0–5 | 0.23 (0.19–0.27) | 0.37 (0.31–0.44) | 0.38 / 0.70 | 0 / 0 |
| +42 (control) | 0–5 | 0.20 (0.18–0.23) | 0.38 (0.28–0.47) | 0.34 / 0.62 | 0 / 0 |

- **±20 over time.** The 0–5 ms scales were 0.26 / 0.32 (+20) and 0.40 / 0.40 (−20). The 5–10 ms increments were 0.24 / 0.31 and 0.44 / 0.43. No case has a rising late increment, a dropping mean-square, or growing wall flux.
- **Coherent mean drift.** Flagged at zero field, ±10, +20 D, the shear case and +42 (both species); not at −20, +20 T or −42.
- **Connector kicks** are uncorrelated pulse to pulse: lag-1 correlation −0.08 to −0.04 at ±20 and in the shear case, +0.14 to +0.22 at ±42.

**Who carries it.** In the strata: A/B passing, C band, D near-trapped (λ 0.250–0.281, turning back inside the connectors), E deep (leg-trapped, 70% of the ions).

- **Zero field.** Ballistic growth: half the mean square goes ×2.5, ×3.7, ×3.9 per time doubling. It is carried by the near-trapped (55%) and band (29%) ions. 19–20 of the 21 largest paths reach the wall within 5 ms after 1–2 transits. Leg-trapped ions contribute nothing.
- **±20 and shear, late window.** Mostly passing ions: particle share 0.67 D / 0.37 T at +20, 0.52 / 0.41 at −20, 0.69 / 0.58 shear. The rest is near-trapped and leg-born (strata D and E together, 0.18–0.54) and band (0.09–0.20). The top 1% of paths (21 of 2,048) carry 43–67% of the rate:
  - 10–17 of them are passing;
  - mean energy 2.3–3.3 T against 1.5 T;
  - full connector transits above average (36–85 per path against 32–46);
  - only at ±20 are interrupted visits slightly above average (47–73 against 45–60);
  - 0–1 of them reach the wall.

  So the forecast's break condition ("near-threshold partial transits carry most of the weighted variance") does not hold. The variance belongs to energetic passing ions making full circuits.

**How far the park survives the heavy tail.** The increments are non-negative, so zeroing the largest contributions gives a lower bound on the mean. Each cell gives the trimmed rate and its lower 95%, D / T:

| Paths zeroed | +20 | −20 | shear |
|---|---|---|---|
| top 0.5% (10) | 0.12 (0.09) / 0.14 (0.11) | 0.13 (0.11) / 0.17 (0.14) | 0.13 (0.12) / 0.16 (0.14) |
| top 1% (21) | 0.10 (0.08) / 0.11 (0.10) | 0.11 (0.10) / 0.14 (0.11) | 0.11 (0.10) / 0.14 (0.12) |
| top 2% (41) | 0.07 (0.06) / 0.09 (0.08) | 0.08 (0.07) / 0.10 (0.08) | 0.09 (0.07) / 0.11 (0.10) |
| top 5% (103) | 0.04 / 0.05 | 0.04 / 0.05 | 0.05 / 0.07 |

The park rule (some species with lower 95% above 0.10) survives zeroing the top 0.5% in all three cases. At 1% it survives at −20 and in the shear case but not at +20, and at 2% it fails everywhere. With the top 5% zeroed, the remaining 95% of paths still spread at 0.04–0.07 m²/s, about the advance line.

**Resolution (0.10 against 0.05 m, identical starts and noise, 0–5 ms).** All six agree within max(0.01, 2 paired SE):

| Unit | Difference | Tolerance |
|---|---|---|
| +20 D | 0.023 | 0.042 |
| +20 T | 0.011 | 0.067 |
| −20 D | 0.118 | 0.138 |
| −20 T | 0.016 | 0.062 |
| shear D | 0.021 | 0.036 |
| shear T | 0.004 | 0.029 |

The late-window check was not run (twins trimmed to 5 ms).

**Shear case collision error.** 26% of D and 28% of T paths changed kinetic energy by more than 20% across the 123 kV potential (90th percentile 54–68%). The collision rate frozen at the birth speed is therefore wrong for about a quarter of them, and its error is not bounded here (§6.1 asked for re-binning or a bound). In the linear-field cases at most 3% exceed 20% (none at ±10 or zero field).

## Verdict against the §6.1 rules

- **Park rule: met.** For +20, −20 and the shear case, each has a species with lower 95% above 0.10 m²/s (lower 95% for D / T: 0.14 / 0.22, 0.16 / 0.22 and 0.16 / 0.20).
- **Advance rule: far out of reach.** Every upper 95% is at least 0.23; the advance needs below 0.05.
- **Decision quality: not met.** ESS is below 100 and the largest share above 5% in all six deciding rows; the late-window resolution check was trimmed. The park holds against zeroing the top 0.5% of paths in every deciding case, and the top 1% at −20 and in the shear case.

The chair decides. On the numbers this geometry parks under rigid rotation at ±20 kV/m and under the r⁴ shear prescription.

**Power on the memo's ruler** (815 MW per m²/s conductive, 2,040 convective, larger species):

| Case | Rate | Conductive | Convective | Heat-weighted conductive |
|---|---|---|---|---|
| +20 | 0.33 (T) | 265 MW | 664 MW | 542 MW (D) |
| −20 | 0.27 (T) | 223 MW | 558 MW | 358 MW |
| shear | 0.24 (T) | 195 MW | 487 MW | 292 MW |

Against the 163.7 MW the T-310 memo leaves for the whole beam at 21.6 keV, every deciding case exceeds the remainder on the conductive ruler alone. The top-5%-trimmed floor (0.04–0.07) would still cost 33–53 MW.

## Forecasts (written before launch)

- **Astra** (smaller of ±20, larger species, 10–20 ms: 0.05, range 0.01–0.25): measured −20 T 0.27. **Miss**, 5.5× the central value, just above the range.
- **Chair**, four calls:
  - Zero field under 0.02: measured 2.9 / 3.2 on the 0–5 ms scale (a ballistic loss of connector-trapped ions; zero field was not run to 20 ms). **Miss.**
  - ±20 in 0.03–0.15: measured 0.22–0.33. **Miss**, high.
  - Response peak above 0.10: 0.23 / 0.37 on the 0–5 ms scale (trimmed to 5 ms). **Hit** on that scale.
  - Shear in 0.02–0.08: measured 0.20 / 0.24. **Miss**, high.
- **Break condition** (near-threshold partial transits carry most of the weighted variance): did not occur; fast passing ions carry it.

## Compute

- **Active GPU time: 17.4 min** against the 30 min cap.
  - First attempt (gates and E0 timing, binned, 256-thread blocks): 181 s, after removing 153 s of kernel compilation that had been inside its clock.
  - Full job: 864 s, of which 178 s was the gates and E0 from the previous job, reused from cache.
  - Kernel compilation was moved outside the clock (172 s, CPU).
- **Projection.** E0 timing projected 38.7 min for the fully trimmed plan (3.6e6 path-steps/s). That is 2.2× high: the runs are bound by the fastest speed bin's sequential steps (u ≈ 2.5, about 8.4e5 steps per 20 ms), not by total work, so concurrent units overlap almost free. The production job therefore ran under the cap guard (the chair's fallback), not under a projection that fitted.
- **Changes made after the first timing:**
  - one-warp blocks per bin tracer (2.8e6 to 3.6e6 path-steps/s);
  - CUDA_DEVICE_MAX_CONNECTIONS 32;
  - the shear case started mid-run once ±20 had passed 5 ms;
  - ±10 kept, since 5 ms units cost almost nothing in a tail-bound group.
- **T-323.** Its gates passed after a rerun, but its own timing on this setup gives the merged tracer only 4.28e6 against 3.72e6 binned (block 256; slower at 32 and 64). The merged path also cannot start the shear case mid-run, so the binned layout was used.
- **Run order.** Low fields first (with their twins and the shear case), the response peak last.

## Files

- [`scripts/t314_return_transport.py`](../scripts/t314_return_transport.py) (driver; plan, timing and all modes)
- [`scripts/t314_score.py`](../scripts/t314_score.py)
- [`tests/test_t314_return_transport.py`](../tests/test_t314_return_transport.py) (13 tests)
- [`findings/t314_return_transport.json`](t314_return_transport.json)
- Unit arrays in `logs/t314/units`.
- Plan: band and response peak in `logs/t314/plan.json`.
