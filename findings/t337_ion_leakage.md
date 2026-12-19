# T-337 · Can ordinary Coulomb scattering feed the measured LSX exhaust?

**Status: STOPPED at gate 2, "publication unresolved" (spec §3.1 step 5). No experimental verdict.** 2026-12-15. Spec: [notes/t337_ion_leakage_spec.md](../notes/t337_ion_leakage_spec.md) (Astra reviewer B), built literally in its blocking order. JSON: [t337_ion_leakage.json](t337_ion_leakage.json).

## In plain words

- **Does ordinary scattering explain the measured LSX loss?** Not answered. The test stopped before any collisional run, so it says neither yes nor no.
- **Why it stopped.** The spec makes us first reproduce a published collisionless calculation (Steinhauer & Nicks 2025, Fig. 4 example) before trusting our orbit machinery on LSX. Our implementation of their field passes all its own checks: separatrix radius and length, the A4 identity, the field against its flux, two integrators and five grids. Yet it loses ions about 6–7 times faster than the paper reports.
  - One-cycle loss rate: 24.3 kHz against their 3.24 kHz.
  - Six-cycle loss rate: 25.2 kHz against their 4.42 kHz.
- **The spec's ruling on this.** It says: stop, label it publication unresolved, ask for the exact launch convention, grid and input deck, and do no tuning.
- **What it does to the 38–101× allocated-channel (28.10–69.41× total-loss, T-386) gap.** Nothing yet. The old empirical warning stands unchanged.

Stage 0 did confirm the value of asking:
- If leakage carried all the nonradiative power with a collision-dependent scaling, the reactor projections clear the §1.3 bar on both rows. At p = 1 they come to 0.19 s (hot) and 2.0 s (cold), against the 0.031–0.058 s threshold.
- The end sheath can carry the measured particle flux with a modest ion energy per pair, 1.1–3.6 Tᵢ.
- So the question is still worth an answer once the benchmark is settled.

## Stage results

| Stage | Gate | Numbers | Result |
|---|---|---|---|
| 0 · value and provenance | copied inputs exact; §1 values within 5%; SDE ratio; §1.3 | Table I numbers match the Slough 1995 text exactly. Values against the printed ones (all within 5%): N 1.082e20 / 6.702e20, P_nr 178 / 110.33 MW, ε_req 2157 / 719 eV, τ_ii (T-135) 25.4 / 3.23 µs, A₂ 1.42 / 5.72, τ_E,leak for p = 0, 1, 2: .0099 / .195 / 3.82 s (hot) and .272 / 2.05 / 15.4 s (cold). τ₀/τ_ii = 2√2/(3√π) to 1e-12. Shared p = 1 and p = 2 clear .0311, .0474 and .0578 s on both anchors, as do the T-236 mixture stresses and the halved ruler; p = 0 fails on the hot anchor (.0099 s). | PASS |
| 0 · charge and pair power (needs stage 1 end density) | Γ_sat ≥ Γ_meas; ε_i required | Base: Γ_sat 3.27e25 / 1.20e26 s⁻¹ against Γ_meas = N/τ_N 5.15e23 / 9.57e23, so u_s 4.15 / 4.83. Maximum pair power over ε_i/Tᵢ = 1.5, 2.5, 4 and the four electron rules: 258 / 174 MW against P_nr 178 / 110. Required ε_i/Tᵢ: 2.2–3.2 (hot), 1.1–3.6 (cold). Across all eight scenarios u_s is 3.5–4.8 and no case is charge-unphysical. | PASS |
| 1 · compatible profiles | §5 gate 1 list | Both rows and all eight scenarios admitted. B_e .607 / .427 T (spec .61 / .43), c .797 / 2.13 m (.80 / 2.13); shape case c .664 / 1.78 m. s_ψ 2.00 / 5.10 against 1.8 / 4.7 (+11%, +8%). Midplane-mean n / ⟨n⟩ 1.05 / 1.10. Against the 2.5 / 8 mTorr neighbours: a +20% / +2%, B_e −19% / +4%, 2c +6% / +12%. 128²→256² shifts ≤ 1e-9; volume, W and β errors ≤ 1e-14; midplane pressure closure 6e-16. One O ring at a/√2 and two X points at ±c. Max div B ·a/B_e 1.6e-6 and curl E 0, by independent differences. Join jumps ≤ 1.1e-8 (natural units). n/n_m ≤ 1; the substitution check is exact. | PASS |
| 2 · pusher controls | < 1e-8 over 1000 steps | Helix 3e-15 (phase per step 2 atan(ωΔt/2)), parabola 7e-15, free 3e-14, LSX reversal 1.6e-14 | PASS |
| 2 · Warp field = host field | < 1e-10 | worst 2.3e-14 (natural units) over 16 LSX cases and the QeQ | PASS |
| 2 · LSX flights vs DOP853 (rtol 1e-11), 32 per row, 1 µs | position < .001a, velocity < .005v★ | position 2.8e-5 / 1.4e-5 a, velocity 1.3e-4 / 2.1e-4 v★ | PASS |
| 2 · 256 through-window rays per row and case | ΔH, ΔP < .003; improve on halving; no closed-set violation | 15 of 16 pass at 1 ns (worst ΔP 1.1e-3). Hot "open" misses at 1 ns (ΔP 3.18e-3). Halved per spec §4.1 step 4, it passes: 5.4e-4 at 0.5 ns, 2.6e-4 at 0.25 ns. Zero closed-set violations. | PASS (hot open at 0.5 ns) |
| 2 · QeQ geometry | R_s .4, Z_s 1 to 5%; A4; discriminant | R_s .3997 m, Z_s 1.033 m, A4 spread 4e-15, discriminant ≥ .178, vacuum ratio 2.5 with ΔB_M .1053 T, mirror maximum at z = 3. Ω₀ = eB_e(0)/m with B_e(0) .0986 T; actual B_z(R_w, 0) .0986 T. | PASS |
| 2 · published example | rates within 25%, ratio within 20%, 32²→64² ≤ 10%, censor+wall ≤ 3%, one Fig. 4 node | 64², Ω₀Δt .0125: ν₁ 24.27 kHz (+649%), ν₆ 25.22 kHz (+471%), ratio 1.039 against 1.364 (−24%). 32²→64² shift 0.45%, censor+wall 0, one Fig. 4 node (2α/π = .945). Coarse RK4 .2/Ω₀ on 8²: 22.36 / 23.39 kHz; Boris .025 on 8²: 22.76 / 23.77; Boris .0125 on 8²: 22.22 / 23.27. RK4 H drift 3.9e-4 (the paper quotes 8e-4 at the same step). Escape fraction F₁ .76, F₆ 1.00. ν·τ_fs .37 against the paper's ≈ .05–.07. | **FAIL, clean numerics: publication unresolved** |
| 3–8 | — | not run (blocked by gate 2) | — |

**Torque ledger, two-row result against the measured τ_N, τ_E and the power marks, decision-rule verdict:** none. Those stages were not reached.

## What was checked and what was not

- **The discrepancy is not numerical.**
  - Two integrators (the paper's RK4 at .2/Ω₀ and Boris at .025 and .0125/Ω₀) and five grids (8² to 64²) agree within 10%.
  - Energy is conserved to 1e-13 by Boris, and P to 2.5e-5.
  - The flux, the field and the Warp port agree with each other.
- **What remains uncertain is the reconstruction**, labelled U in the spec:
  - the launch convention. The spec uses per-pitch turning roots, because the paper's whole-energy roots with an independent pitch can make v_r imaginary;
  - the meaning of the 8 × 8 grid nodes;
  - whether "M_vac 2.5" fixes the vacuum ratio, as the spec has it, or the ratio to the midplane-wall field. The paper's Fig. 2 QeQ quotes B_w0 .09 T, where ours is .0986 T.
- **Requested from the authors:**
  - the exact launch convention for (α₀, β₀);
  - the grid node placement;
  - the input deck for the Fig. 4 QeQ (ΔB_M, and the reference field for ω_c0).
- **No alternative convention was tried.** The spec forbids tuning toward agreement.
- **Preliminary observation, ungated and not a result.** In the collisionless 256-ray sets, most of the thermal core inventory is absolutely closed on (H, P) grounds:
  - 219–238 of 256 rays on the hot row and 236–251 on the cold row;
  - the magnetic trap at the end planes sits near H < abs(P) ω_c, about 190 Tᵢ for a cold-row ion with P = eψ_O.
  - Only 0–18 of 256 rays reach an end or the wall within the late-window horizon.
  - Without collisions the exhaust is far too small, which the test was designed to expect. The real question, how fast collisions refill the open set, was not reached.

## Kernels used (reuse, not copies)

| Piece | Source |
|---|---|
| D self collision time, NRL mixed log | T-135, `scripts/bubble_kinetic_ceiling.py` `collision_time` |
| Electron log | `scripts/zero_d_advanced_fuels.py` line 270 |
| Field-callable Boris factory (spin omitted) | `scripts/spin_push.py` pattern (`make_pusher`, module "unique") |
| Chunked GPU advance, launcher, RunReporter, PAUSE | `scripts/t232_prompt.py` pattern |
| Adaptive Lorentz reference | DOP853 as `scripts/t231_equilibrium.py` `trace`, re-written for E and B |
| Collision operators (T-298, T-304, T-297) | not reached |

## Cost

| | CPU minutes | GPU minutes (slot) |
|---|---|---|
| Stages 0–1 (two runs) and tests | about 4.5 | 0 |
| Stage 2 (host closures, DOP853 and RK4 inside the GPU job) | 8.2 | 8.1 + 0.4 halved rays |
| **Total** | **≈ 12.7 of 25** | **≈ 8.5 of 120** |

Stage 2 went past its own 5-minute column in the spec's size table (8.5 against 5). This is because the through-window rays were run for all eight scenarios on both rows, at two steps each. The overrun is well inside the hard total.

## Departures from the spec

1. Gate 0's Γ_sat and pair-power check needs the end-plane density, so it runs inside stage 1 (the spec's caps table already groups stages 0–1).
2. Hard closure refines only the grid local minima within 0.1% of the grid minimum, not every local minimum. The grid has 4001 points on each face.
3. The 4 ms extension for censored paths is done by running every path to 4 ms and scoring the 2 ms cap from the same paths. This is equivalent for the n = 1, 6 rates; no path was censored.
4. Hot "open" rays use Δt 0.5 ns, under §4.1 step 4.
5. The ray and flight launches use the control namespace (fourth Philox/Sobol word 338), so the production draws stay untouched.
