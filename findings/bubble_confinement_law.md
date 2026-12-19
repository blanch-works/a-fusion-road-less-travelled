# Diamagnetic bubble: the confinement law, and why the bubble is closed for D-He3 and catalysed D-D

Written by the seat (Fable 5.2) on 2026-12-09 after reading the five bubble papers; rewritten the same day after Council 12 Round 1 (`notes/council12_round1_verdict.md`), which kept the conclusion and replaced part of the reasoning.
Status: checked by three blind council members and one Monte Carlo (T-136, `findings/bubble_regular_orbit_mc.json`); the requirement side reproduced independently to 1 %. Not replicated outside this lab. Registry row F-003 in `findings/README.md`.
Scope: the diamagnetic bubble (F2 in the sweep) as a layout for D-He3 and catalysed D-D (D26, T-134), with and without rotation.

## 1. Sources

| Source | Read | What it gives |
|---|---|---|
| Beklemishev 2016 (text in `notes/`) | whole | Fluid (MHD) equilibrium and law: τ_n = (a/λ) τ_GDT, λ the resistive skin depth. His own point 4 (lines 883-913): the fluid picture "is not quite applicable"; the layer is about one ion gyroradius wide; ions crossing core and skin are "confined in the kinetic rather than in the gas-dynamic regime". |
| Kotelnikov 2020 (`notes/`) | whole | Collisionless kinetic layer with cold electrons: width 6.4 ρ_i (single energy) to about 8 ρ_i (Maxwellian). The adiabatic invariant that replaces the magnetic moment: I = I_0 + I_1, with I_0 = (m V_perp a / 2π)[2 cos α - (π - 2 abs(α)) abs(sin α)] (eq. 117). Absolute confinement: only for ions turning about the axis in the cyclotron sense, with energy below abs(p_θ) Ω_max (eq. 134). |
| Chernoshtanov 2020 (`notes/`) | whole | Same absolute-confinement rule (r_min > ρ/(2 R_v)); invariant kept only for ions steep to the axis (eq. 5), broken by blunt ends and coil ripple (eq. 14); chaotic ions leave in τ ≈ R_v τ_b (a - r_min)/ρ (eq. 15); for a Maxwellian τ ≈ τ_GDT a/ρ_i (eq. 17). Line 130: selective loss of counter-rotating ions spins the plasma up. |
| Khristo and Beklemishev 2024 (`notes/`) | abstract, intro, sections 2 start, 4.2, 8 items x-xi, 9 | End loss from the core for an isotropic plasma: Φ = (3/4) n v_Ti · 2π a ρ_i / R (eq. 4.14). "the non-adiabatic loss turns out to be dominant in all considered regimes". Not modelled: rotation, electrostatic potential, ion-ion angular scattering, anomalous transport in the layer. |
| Chernoshtanov 2025 (`notes/`) | intro, section 4.3, conclusion | Beam ions on near-circular co-rotating orbits stay regular up to β ≈ 1. Collisionless only. |
| T-134, T-135, T-136 (this lab) | result files | Requirement side (`findings/screen_high_beta_layouts.json`); collision times and scales (`findings/bubble_kinetic_ceiling.json`); Monte Carlo of the scattering term (`findings/bubble_regular_orbit_mc.json`). |
| Classical mirror law (Bing and Roberts; Post) | named by council members, not read by the seat | n τ = 2.5e16 E^1.5 log10(R); the constant C_k ≈ 2 in τ ≈ C_k τ_ii log10(R). |
| Prior art on rotating field-free columns and thin sheaths | council members, part from search summaries | Rostoker's colliding-beam reactor (1997) with the rebuttals by Nevins and by Lampe and Manheimer; Morozov and Solov'ev (1966) on absolute confinement; θ-pinch sheaths no thinner than about 3 c/ω_pi. |

## 2. The law

**(a) The exit is the skin flux tube.** An ion that rides a field line out through the throat is magnetised there, so its canonical angular momentum equals, to within a gyroradius correction, its charge times the flux inside that line over 2π. In the field-free core the canonical angular momentum is just m r v_θ. So an ion can leave only on the line whose flux matches its own m r v_θ, and only ions turning against the cyclotron sense have the right sign. The largest value in the core is m a v, which sets the flux that core ions can reach:

    ψ_reach = 2π a ρ_v B_v        (ρ_v the gyroradius in the vacuum field B_v)

That is a ring one gyroradius wide around the bubble, whatever the profile of the skin. Ions turning in the cyclotron sense match no line; they pass the throat only if abs(r v_θ) < v ρ_v / (2 R_v), which is Kotelnikov's and Chernoshtanov's absolute confinement.

**(b) Flow term: the ring emptied at the ion thermal speed.**

    τ_flow = c_f R_v (L / v_Ti) (a / ρ_i),   c_f = 2/3 (Khristo and Beklemishev eq. 4.14) to 1 (Chernoshtanov eq. 17)

This is the loss when the escape set in velocity space is full. It holds for regular and chaotic orbits alike: every outward-going ion at the throat on a core-connected line leaves, and phase-space density is carried unchanged along any orbit back into the core, so a full escape set gives the same throat flux whether the map back is orderly or mixed. Regularity changes only how fast the escape set refills. T-136's model escape set is 3.3 to 13.6 times smaller than the filled flux of eq. 4.14, because the model leaves out ions that live wholly in the skin; that factor is an upper bound on what regular orbits could add to the flow term. T-134's "chaotic kinetic law" column is this term with c_f = 1.

**(c) Scattering term: what regular orbits add.** If every orbit keeps its invariant and only ion-ion collisions refill the escape set, the escape set is the ions that are not absolutely confined and have I_0 + I_1 below ρ/(2 R_v a) in the model's units: nearly field-aligned ions (perpendicular speed a few per cent of v or less), 79 to 88 % of them counter-rotating. T-136, a Monte Carlo in invariant space with Lorentz scattering, gives the asymptotic lifetime:

    τ_scatt = -0.29 + 0.98 ln(a/ρ_i) + 1.81 ln(R_v)   deflection times,   a/ρ_i 50 to 600, R_v 2 to 10

- That is 4.9 to 10.2 deflection times, or 4.1 to 8.7 τ_ii (a deflection takes 0.85 τ_ii).
- It is the classical mirror law, τ ≈ C_k τ_ii log10(R_eff), with C_k ≈ 2 and an effective mirror ratio of about (a/ρ_i) R_v^1.85.
- The chaotic mask removes unconfined orbits promptly. T-136 continues pitch scattering thereafter (0.94–0.99 deflection times for particle decay at one speed), leaving collisionless refill unmeasured.

**(d) Composite.**

    τ_n ≈ τ_flow + (0 if orbits are chaotic; 4 to 9 τ_ii if regular)
    τ_E = (3/8) τ_n  if each lost ion-electron pair carries 8 T (gas-dynamic ends);  about 0.6 τ_n at 5 T per pair

## 3. The requirement, in the same units

Both the required τ_E and τ_ii scale as 1/n, and n scales as B² at fixed β and temperature, so their ratio does not depend on the field. For D-He3 50:50, gain 3.33, thermal set, ash at 8/3 τ_E, β 1 (T-134: 10 T, T_i 66.8 keV, n_e 2.25e21 per m³, τ_E 0.586 s), from T-135 (momentum-exchange time on all ion species, Coulomb logarithm 21 to 22.6):

| Ion | τ_ii at 10 T | Required τ_E / τ_ii |
|---|---|---|
| D | 5.91 ms | 99 (99 to 105 over 3 to 10 T) |
| He3 | 2.09 ms | 281 (281 to 298) |

Over all fuels and targets the deuteron ratio runs from 71 (clean D-He3) to 280; for catalysed D-D at gain 3.33 with ash at 8/3 τ_E it is 147 to 212. A council member rebuilt these numbers independently to 1 %, and found them good to ±30 % under his sensitivity runs provided the fusion products deposit their energy.

## 4. Consequences

1. **The scattering term is short by 14 times or more.** It offers 4.1 to 8.7 τ_ii in τ_n, so 1.5 to 5.2 τ_ii in τ_E, against 71 to 280: offered over required is at most 0.05 to 0.07. A logarithm cannot close that gap, whatever the size, field or end shape.
2. **The flow term is tied to total fusion power.** Offered goes as R_v L (a/ρ_i)/v_Ti and required as 1/n, while fusion power goes as n² a² L; at fixed a/ρ_i the field cancels:

       offered / required = C R_v P_fus[GW] / (a/ρ_i)      (ion-scale exit, c_f 1, D-He3, C unchecked, R101)

   The T-134 comparison mixed clean power (15.8 GW) with ash-bearing need. Its C = 0.017, 0.004 at 3 GW and unity near 740 GW are historical only. R101 gives unchecked C = 0.0206 (0.0269 with fast-ion pressure), unity near 610 (465) GW for R_v 4 and a/ρ_i 50. A filled escape set gives no independent regular-flow multiplier. The ring does not shrink with length, so only volume beats it, and volume is power.
3. **The thermal-ion orbit kill test planned on 2026-12-08 stays withdrawn.** T-136 is its ideal limit: perfect regularity is worth 5 to 10 deflection times.
4. **Verdict (Council 12 Round 1): the bubble is closed for D-He3 and catalysed D-D,** by ten times or more at any credible plant power.
5. For D-T the same law gives about half of Lawson at the inventor's 30 m by 1 m, 10 T example (against his fluid estimate of ten times Lawson). Our fuels are 170 to 290 times harder at the same field and size: 6.5 times the n τ, 2.6 times the ion speed, 2.6 times the gyroradius, and 4 to 6.6 times less density at the same field because the plasma is hotter.
6. **Fusion products (carried forward to any layout with a field-free core).** Half the 14.7 MeV protons are born counter-rotating. If their orbits are chaotic they leave about 220 times faster than a thermal deuteron, against a slowing-down time near 1 s. A council member's 0-D reruns (not repeated by the seat): gain 3.33 costs +19 % in τ_E with 10 % of product energy escaped, +85 % with 26 %, and has no solution above 28 %. With regular orbits 4 to 13 % escape.
7. **Two facts for any successor.** The bubble spins itself up to M ≈ 1 by losing counter-rotating ions (Chernoshtanov 2020), so "non-rotating" is not a steady state. The side wall sees only photons and neutrons, 37 % of D-He3 power, so 5 MW/m² allows 6.6 T at a = 1 m, not the 5 T that T-134's all-power-on-the-wall figure gives.

## 5. The levers after Council 12 Round 1

- **L1, co-rotating bubble: closed.**
  - *What is real.* By 2(a), a plasma turning in the cyclotron sense at edge speed M v_Ti loses only the ions that collisions bring to counter-rotation in the laboratory frame. The profile is n(r) = n(a) exp[-(M²/2)(1 - r²/a²)] at T_e = T_i (e-fold length a/M² at the edge), and the loss falls as exp(-M²) (collisional flux, going as n²) or exp(-M²/2) (counter-rotating inventory); the council did not settle which, and it no longer matters.
  - *What it costs.* Fusion power per volume falls as 1/M²; the burn-weighted density is half the edge density; electrons have no absolute confinement and each lost pair still carries about 8 T. Re-based, the need is M of 2.8 to 4.4.
  - *What kills it.* A rigidly rotating field-free column on a straight field wall is flute-unstable for every m ≥ 2, growing at Ω (m-1)^0.5, about 6e6 per second at a = 1 m: for no variation along the axis a curl-free field in the gap is uniform and gives no restoring force (derived independently by the chair and by a member). Line bending stabilises only L/a below about 1.9. The hollow profile is worse; free-streaming ions leave no shear; the FRC n = 2 mode sets in at Ω of 1.0 to 1.2 ω*_i, far below the M needed; the known cure (multipoles) breaks the axisymmetry the confinement rests on.
  - *Prior art.* Rostoker's colliding-beam reactor and its rebuttals; Morozov and Solov'ev.
- **L2, electron-scale exit: closed.** At a skin of c/ω_pe (44 to 47 times thinner than ρ_i) the skin current needs a drift equal to the electron Alfvén speed, 1.4 v_Te or 0.66 c at 10 T, and the layer would be 2.8 Debye lengths thick and not quasineutral. Measured θ-pinch sheaths are no thinner than about 3 c/ω_pi; the best cusp apertures are at the hybrid scale, 7.8 times thinner than ρ_i, in cold short-lived plasmas (from search summaries).
- **L3, electrostatic end plugs: not examined for the bubble.** A barrier of about 4.5 T_i is 300 kV for deuterons; without a pumped thermal barrier the plug density is e^4.5 times the core's, impossible at β 1. With a pumped thermal barrier, this lab's plug model failed the ignition bar for p-B11 at 1.1 MV (T-124, T-127: 28 s at 300 m against 75 to 280 s) but passed its mark at D-fuel conditions on a magnetised centre cell (T-131: fuel ions held 5.0 to 5.7 s at 300 m and n_i 2e20; ions only, radial transport and plug power not counted), with ash capping the plug depth at 2 to 2.5 T_i (R79). The chair's position and the Round 2 brief wrongly called this line closed. A bubble centre cell behind such a plug, where the plug need cover only the exit ring, is the chair's late proposal C12-F5 for Round 2.
- **L4, closed field lines: to Council 12 Round 2.** The only lever that removes the end loss instead of fencing it.

## 6. Open

- Whether MeV fusion-product orbits are regular in a field-free or weak-field core; it decides item 6 of section 4 for any successor.
- Not checked by the seat: the product-loss reruns and the sensitivity runs of the requirement side (one member's work); literature figures that members marked as search summaries; the kinetic part of the flute argument in L1.
- The requirement side (T-134) is a single build, reproduced once.

## 7. What the first version of this note got wrong

- Section 2(b) said regular orbits leave an escape cone of effective mirror ratio 1e4 to 1e6 (ions through the axis) with C_k ≈ 0.84. That cone is filled by collisions and irrelevant; the operative escape set is the nearly field-aligned counter-rotating ions of 2(c). The number (a few τ_ii) survived; the reasoning did not. T-135's pass mark tested the wrong formula; its numbers stand.
- "About 44 times harder than D-T" left out the density ratio at fixed field.
- The hollow-profile e-fold length was given as a/(2M²), which is for cold electrons.
- The closure was argued from the wall load; total fusion power is the right basis.
- Prediction P1 of T-136 (1.5 to 6 deflection times) missed; the result was 4.9 to 10.2.
