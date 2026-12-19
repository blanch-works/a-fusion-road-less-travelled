# T-331 · Does reaction-weighted D–T spin alignment survive the 3 T Hill FRC null?

**No. Alignment is gone within about 5 µs, and the §4.1 heat-screen reversal is lost already by 0.1 µs.**
- With both fuels fully aligned along the local field, the reaction gain G is 1.5 at the reaction.
- Traced back 0.1 µs it is 1.235, 1 µs 1.141, 5 µs 1.022 and 20 µs 1.001.
- The screen score S starts at 1.367 and is 1.103 at 0.1 µs against the 1.134 it needs. It is 0.926 at 5 µs and 0.909 at 20 µs, the unpolarised value.

**The rule that decides it is simple: an ion keeps its spin direction relative to the field until its orbit crosses the B_z = 0 surface, and then loses it.**
- At 0.1 µs, pairs where neither partner has crossed keep d·t = 0.97. Pairs where one has crossed are at −0.44.
- By 5 µs, 99.2% of the reaction weight has crossed. The rest keep 0.92.
- The reaction weight (p²) sits on the null, so almost every reacting ion swings through the reversal surface within a few gyro-orbits.

**Deuterium lets go first, as expected.** Projection on the local field at the reaction (D / T):

| Time | D | T |
|---|---|---|
| 0.1 µs | 0.61 | 0.80 |
| 1 µs | 0.38 | 0.58 |
| 5 µs | 0.10 | 0.32 |
| 20 µs | 0.01 | 0.14 |

**A common fixed axis does no better beyond the first microsecond.**
- Along the machine axis z: G 1.423 at 0.1 µs, 1.153 at 1 µs, 1.006 at 5 µs.
- A common transverse axis x precesses away at once: G 1.006 at 0.1 µs.

The verdict is the note's shelve rule: the upper 95% S is below the desk mark 1.13426 (computed threshold 1.13425) at 5 and 20 µs under both back-hit assumptions. This is a sufficient-bound rescue that fails. Actual deposition could still exceed the floor.

GPU, Warp FP64 on the RTX 4060 Ti: 0.92 active GPU minutes for the production run (projected 1.0; cap 25), plus a 0.03 s timing chunk.
- Data: [`t331_hill_spin.json`](t331_hill_spin.json); units in `logs/t331/units`.
- Code: [`scripts/spin_push.py`](../scripts/spin_push.py) (geometry-free kernel, commit d259c13) and `scripts/t331_hill_spin.py`. It imports T-231, T-235 and T-236 unchanged.
- Tests: `tests/test_spin_push.py`, 14 passing (the midplane S_z control added after d259c13).
- Specification: [`notes/t329_polarised_fuel.md`](../notes/t329_polarised_fuel.md) §5, with §2 and §4.1.

## Model

**Field.** The Hill vortex is the T-231 field: a = 1 m, c = 5 m, B₀ = 3 T, null ring at r = a/√2. There is no electric field, RF, collisions or spin force, and orbits stop on h ≥ 1.

**Events.** Each fusion event is drawn at one location from 0.9 p²/∫p² + 0.1/V.
- The relative energy is drawn from E σ_DT exp(−E/T) on 0–60 T at 12 keV. Its mean, 44.508 keV, matches T-275 to 1e-12.
- The relative velocity is isotropic and the centre of mass Maxwellian.

**Spin transport.** D and T are pushed backwards from the event: drift–Boris–drift, with the spin rotated by −γ|B|dt about the same midpoint field. The rotation is a unit quaternion and is exact at B = 0.

**Preparations.**
- Local field at the backtraced position.
- Common machine axis z.
- Common transverse axis x.

**Back-hits** are treated as random or freshly aligned at the boundary. Hits are 0.12% (D) and 0.20% (T) of the weight by 20 µs, so the choice moves nothing.

**Ensembles.**
- Prescribed thermal: weight p(x)²/(q_x∫p²).
- Freely evolving: p(x_D⁻)p(x_T⁻)/(q_x∫p²).

**Score.**
- G = 1 + d·t/2 and A = 1.5 d_φt_φ − 0.5 d·t + 0.5 Q_φφ, with the deuteron tensor transported by the same rotation.
- S = ⟨G(L₀ + C) − A L₂⟩, with C = 0.50286, scored against F + C = 1.134252 (T-236: 3 T, Z_eff 1.2, 5 He per 100 e).
- L is the T-235 first-passage envelope with the T-236 mixture rates. It is integrated per event in u = v_φ/v from the summed 1-D response, split at the clip.

**Sampling.** 65,536 pairs in 16 independent scrambles, at steps of 0.2 and 0.1 ns.

## Results (fine mesh 0.1 ns, prescribed thermal ensemble, back-hits random; 95% half-widths over 16 scrambles)

| Preparation | t (µs) | G | ⟨d·t⟩ | S |
|---|---|---|---|---|
| local B, f = 1 | 0 | 1.5000 | 1.000 | 1.3673 |
| | 0.1 | 1.2351 ± 0.0017 | 0.470 ± 0.003 | 1.1028 ± 0.0018 |
| | 1 | 1.1408 ± 0.0024 | 0.282 ± 0.005 | 1.0247 ± 0.0024 |
| | 5 | 1.0215 ± 0.0016 | 0.043 ± 0.003 | 0.9261 ± 0.0018 |
| | 20 | 1.0010 ± 0.0025 | 0.002 ± 0.005 | 0.9088 ± 0.0022 |
| local B, f = 0.8 | 0 / 0.1 / 1 / 5 / 20 | 1.320 / 1.151 / 1.090 / 1.014 / 1.001 | | 1.2025 / 1.0332 / 0.9832 / 0.9199 / 0.9088 |
| machine axis z, f = 1 | 0 / 0.1 / 1 / 5 / 20 | 1.500 / 1.423 / 1.153 / 1.006 / 1.009 | 1.00 / 0.85 / 0.31 / 0.01 / 0.02 | 1.3673 / 1.2975 / 1.0450 / 0.9160 / 0.9171 |
| machine axis z, f = 0.8 | 0.1 / 1 / 5 / 20 | 1.271 / 1.098 / 1.004 / 1.006 | | 1.1577 / 0.9962 / 0.9134 / 0.9140 |
| transverse axis x, f = 1 | 0 / 0.1 / 1 / 5 / 20 | 1.500 / 1.006 / 0.999 / 0.998 / 1.000 | | 1.3615 / 0.9132 / 0.9072 / 0.9073 / 0.9092 |

- **Freshly aligned back-hits:** every entry moves by at most 0.0014.
- **Freely evolving ensemble** (local B, f = 1):
  - S is 1.0968, 1.0105, 0.9124 and 0.8953 at 0.1, 1, 5 and 20 µs.
  - The raw unpolarised rate relative to t = 0 is 0.9895, 0.9870, 0.9865 and 0.9861, a drift of −1.4%, inside the 5% flag.

**Decision rows (local B, f = 1, 95% bounds):**

| Back-hits | 5 µs | 20 µs |
|---|---|---|
| random | 0.9261 (0.9243–0.9279) | 0.9088 (0.9066–0.9110) |
| fresh | 0.9263 | 0.9090 |

All are below 1.13425: **SHELVE**.

### Where the alignment survives (local B, f = 1; ψ/ψ_null in eighths, separatrix side first, null last)

| | 0–⅛ | ⅛–¼ | ¼–⅜ | ⅜–½ | ½–⅝ | ⅝–¾ | ¾–⅞ | ⅞–1 |
|---|---|---|---|---|---|---|---|---|
| reaction-weight share | 0.003 | 0.017 | 0.043 | 0.079 | 0.123 | 0.179 | 0.243 | 0.314 |
| ⟨d·t⟩ at 0.1 µs | 0.675 | 0.841 | 0.863 | 0.828 | 0.788 | 0.709 | 0.532 | −0.003 |
| ⟨d·t⟩ at 1 µs | 0.433 | 0.539 | 0.569 | 0.542 | 0.508 | 0.433 | 0.228 | 0.028 |
| ⟨d·t⟩ at 5 µs | 0.010 | 0.005 | 0.039 | 0.077 | 0.129 | 0.083 | 0.015 | 0.003 |
| ⟨d·t⟩ at 20 µs | 0.013 | 0.011 | 0.011 | 0.007 | 0.001 | 0.008 | 0.002 | −0.003 |

The last two bins lie within about 0.18 a of the null at the midplane and hold 56% of the reaction weight. They go first: the innermost eighth is at zero by 0.1 µs. Every surface follows within 5 µs.

| By B_z = 0 crossing (either partner) | 0.1 µs | 1 µs | 5 µs | 20 µs |
|---|---|---|---|---|
| crossed: weight share, ⟨d·t⟩ | 0.355, −0.438 | 0.747, 0.044 | 0.992, 0.036 | 1.000, 0.002 |
| not crossed: weight share, ⟨d·t⟩ | 0.645, 0.971 | 0.253, 0.983 | 0.008, 0.921 | 0, — |

Encounters: the reaction weight where either partner has met |B| below each threshold, at 0.1 µs and at 20 µs:

| Threshold | 0.1 µs | 20 µs |
|---|---|---|
| 0.313 T | 50% | 100% |
| 0.107 T | 25% | 48% |
| 0.03 T | 6.7% | 23% |
| 0.01 T | 2.3% | 21% |

Minima at the axial tips carry 0.03–0.09% of the weight; the ring dominates.

### Every common fixed axis, and path classes (second pass from the saved rotations, `notes/t330_frc_line_review.md` §4)

The per-pair heat score for any common preparation axis e is s₀ + eᵀMe, with:
- s₀ = L₀ + C + L₂/4;
- M = ½(L₀ + C + L₂) sym(U_DᵀU_T) − 1.5 L₂ sym(uvᵀ) − 0.75 L₂ uuᵀ.

Both are averaged with absolute weights. The z entries reproduce the direct axial scores to 4e-15. The zero-time identity (S_z + 2S_x)/3 is 1.363473, equal to 1.5(⟨L₀⟩ + C) for this sample and to the note's 1.36346.

**The best common fixed axis**, held across times (largest eigenvector of M averaged over 0.1–20 µs), is the machine axis to within 0.005 rad. With it, S is:

| Time | S (random back-hits) |
|---|---|
| 0.1 µs | 1.2975 ± 0.0007 |
| 1 µs | 1.0450 ± 0.0017 |
| 5 µs | 0.9161 ± 0.0018 |
| 20 µs | 0.9171 ± 0.0020 |

Fresh back-hits are the same within 0.0004, and the 0.2 ns mesh within 0.0014. No fixed axis clears 1.13425 from 1 µs on. The best axis chosen separately at each time does no better: 1.2975, 1.0450, 0.9163, 0.9171.

**Pair classes by the larger of the two partners' B_z = 0 crossing counts** (share of reaction weight, ⟨d·t⟩, local-B preparation):

| Crossings | 0.1 µs | 1 µs | 5 µs | 20 µs |
|---|---|---|---|---|
| none | 0.645, 0.973 | 0.253, 0.988 | 0.008, 0.991 | 0.0001, 0.998 |
| one | 0.354, −0.440 | 0.056, −0.032 | 0.0015, 0.20 | 0.00004, −0.10 |
| two or more | 0.001, 0.21 | 0.691, 0.050 | 0.991, 0.036 | 0.9999, 0.002 |

**First-crossing transfer per species** (projection on the local field at the reaction, for ions that have crossed exactly once):
- D: −0.64 at 0.1 µs, −0.58 at 1 µs.
- T: −0.15 at 0.1 µs, +0.47 at 1 µs.

One crossing partly reverses a deuteron; repeated crossings average both species to near zero (D 0.06 and T 0.16 at 1 µs; D 0.01 and T 0.14 at 20 µs). Ions that never cross keep 0.97–0.99.

**By the pair's smallest abs(B)** at 0.1 µs: pairs that stayed above 0.313 T (50% of the weight) keep d·t 0.998. Pairs that went below 0.107 T reach −0.38 to −0.75. By 20 µs, only 0.01% of the weight has stayed above 0.313 T.

Minima at an axial tip carry 0.03–0.09% of the weight, so ring encounters decide it.

The chair's forecast band of 0.16 a was too narrow; reviewer A notes that every closed surface has a tip below 0.212 T. The measured exposure agrees: 99% of the weight has met abs(B) below 0.313 T by 5 µs. The losses come from ring crossings, not tips.

## Gates

| Gate | Result |
|---|---|
| Uniform-B phase, 10⁶ periods (D, T) | error 4.2e-10 rad (limit 1e-4) |
| Resonant circular RF π pulse (D, T) | projection −1 + 5.2e-6 (limit 0.001) |
| Landau–Zener sweeps p 0.1–0.9, T flip and D sublevels, base and refined | worst relative error 0.29% (D), 0.14% (T), limit 1% |
| Impact-scale slope over a decade of gradient (D, T) | within −0.50 ± 0.05 (test passes) |
| 32 paths of 40 ns against DOP853 orbit + spin | 0.43 µm, 5.0 µrad (limits 0.1 mm, 1 mrad) |
| Invariants over 1 µs, 256 paths | speed² 2.6e-14, quaternion norm 2.0e-14, abs(ΔP_φ)/(m v a) 6.1e-7 |
| Reversal and alignment controls | returned within 1e-9 m with no hit; G = 1.5, 1.5, 1 |
| Midplane exact control (z = v_z = 0, 20 µs betatron orbits crossing B_z = 0, D and T) | S_z conserved within 1e-9 (test passes) |
| Zero-time identity (S_z + 2S_x)/3 | 1.363473 = 1.5(⟨L₀⟩ + C) of the sample; note 1.36346 |
| Energy sampler mean against T-275 | 44.508 keV, relative error 1e-12 (limit 0.2%) |
| ⟨L₀⟩ on the initial pressure law | 0.406115 against T-236's 0.406115; 256 bins / 64 nodes 0.40579 |
| Threshold F + C | 1.134252 (1.13425 to five places, desk mark 1.13426) |
| W non-negativity, poloidal marginal ¾(1 + u²) | minimum W ≥ 0 everywhere; marginal exact to 2e-16 |
| ESS, largest weight | 63,964 (> 5,000), 1.6e-5 (< 0.1%) |
| Mesh 0.2 → 0.1 ns | G and S shift at most 0.0018 and 0.0017 (< 0.01) |
| 95% half-widths over scrambles | at most 0.0025 on G and S (< 0.01) |
| Raw-rate drift (free ensemble) | −1.4% (flag at 5%) |
| Events on exactly zero field | 0 |
| L table refinement 256/64 → 512/128 | per event at most 4.9e-4 |

## What did not work as written, and what was changed

- **Score loader bug.** The first scoring paired the wrong particles: it concatenated each group's [D, T] particle blocks and then split the whole array in half. The t = 0 control showed it (local-B d·t 0.136 instead of 1). The loader was fixed before any inference and the run was not repeated. The first scoring's numbers are void.
- **Spatial table replaced.** The 96 × 96 spatial table was replaced by direct per-event integration in u of the 1-D summed response. The note allows this route.
- **Landau–Zener and slope tests.** The sweep tests move a charge-free spin through B = (B_min, 0, Ḃt). The impact-scale slope uses a straight passage through G(x, 0, −z). D sublevels come from the coherent-state projection, which is exact for the transported m = +1 state.
- **Sampling layout.** "16,384 pairs → 65,536" was run as 65,536 pairs in 16 scrambles of 4,096, with no separate pilot. The 0.05 ns mesh was not needed.
- **Exposure thresholds.** The thresholds are 0.313, 0.107, 0.03 and 0.01 T: the note's D and T half-point fields, then two finer ones.
- **The note's formulas passed their own gates**, so nothing was patched around them.
- **Weak check.** The azimuth-averaged W check against the full angular law is a binned Monte Carlo, error 0.0077 within 0.01.
