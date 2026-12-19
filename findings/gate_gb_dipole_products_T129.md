# Gate G-b (T-129): fusion products in a levitated dipole

_The delegate's report as returned on 2026-12-08, kept verbatim as the proof behind the lab-record row. Fable 5.2 xhigh, by hand (no code). Checked by the chair; see LAB_RECORD T-129 and ledger Part B._

---

# Gate G-b report: fusion products at Kesner's design point

Start 21:34, end 22:12. No workspace files touched (the changes in `git status` are other sessions'), 0 web lookups.

## Verdict

The products do not throw themselves out. Only the 14.7 MeV proton reaches a threshold, and only marginally: it pushes the bulk's interchange oscillation by between −1.0% and +1.1% of its frequency. A mode that weak moves resonant particles about a centimetre. T-129's prediction holds in its first half (one species marginal) and fails in its second (the products do not leave).

All "ran" numbers come from a local model: a straight-pinch stand-in for the dipole near the pressure peak (field lines as circles round the ring, r = 1.3 m, B = 2.1 T), all species kinetic, electrostatic potential plus compressional field. It has no bounce averaging and no real ring geometry, so treat margins as good to a factor of about 2.

## 1. Per product and mode

| Product | β_hot | (a) flute with hot pressure: share of the excess in d | (b) drift-resonant: growth ÷ frequency | (c) anisotropy modes |
|---|---|---|---|---|
| T 1.01 MeV | 0.0041 | +0.001 | −0.2 to 0.0%, stable | stable |
| p 3.02 MeV | 0.0120 | +0.004 | −0.05 to +0.65%, marginal | stable |
| He-3 0.82 MeV | 0.0008 | +0.0003 | 0.0%, stable | stable |
| p 14.7 MeV | 0.156 | +0.095 to +0.127 | −1.0 to +1.1%, marginal | stable |
| α 3.6 MeV | 0.020 | +0.010 to +0.016 | −0.2 to +0.14%, neutral | stable |

- **(a) Fluid (MHD) reading** [ran]: with the thermal plasma at Kesner's marginal slope, d = −dln p/dln U is 1.78–1.82 for the total pressure against 5/3. That is 7–9% over, nearly all from the 14.7 MeV protons. The convective clamp absorbs it if the thermal slope sits at 1.51–1.55.
- **(a) Collisionless reading** [by hand two ways; kernel agrees to 0.1%]: with separate parallel and perpendicular pressures the flute limit is −dln p/dln r < (14+5β)/(4(1+β)) = 1.76. The actual value is 0.88, so it is stable by a factor of 2.0. At low β this reduces to the 7/2 limit I recall from the Z-pinch literature (not looked up).
- **(b) Reactive branch** (the hot-electron-interchange analogue) [ran]: no product-driven root for k⊥² from 0.03 to 30 m⁻². The hot response is about (β_hot/β)(r/L_hot) ≈ 0.13 of the bulk's, roughly 8× short. The cold-background threshold formula gives the wrong answer here, because it ignores the bulk's stiffness at β ≈ 3.
- **(b) Resonant branch** [ran]: all products together give −0.3% to +0.65% of the frequency. It is weakly unstable only for radial scales under about 1 m (k⊥² ≥ 10 m⁻²): at m = 1, 5–9 kHz with growth 110–300 /s. At k⊥² of 0.3–1 the root is damped; in the other cases no growing root was found.
- **(c) Anisotropy** [reasoned]: stable for lack of a source. A levitated ring has no loss cone: field-aligned products circulate round the ring and never hit it. Births are isotropic and uniform on a flux surface, so the population stays isotropic. Ion-cyclotron drive would need T⊥/T∥ − 1 above 0.2 for tritons (0.03 for 14.7 MeV protons); mirror would need above 5 at β_hot 0.19.
- **Ring loss, corrected premise** [reasoned, order of magnitude]: the ring is a scrape-off layer one gyroradius wide that takes high-v⊥ particles. Kesner's Table 3 leaves only 0.12 m between the shield and the 80%-power shell, against 0.12–0.26 m gyroradii, so perhaps 5–10% of 14.7 MeV protons strike the ring promptly (20–40 MW). This needs a first-orbit count.

## 2. Profiles and β_hot used [ran unless marked]

- **Reactivities**: Bosch–Hale at 41 keV, checked at 10 keV against the published table.
- **Composition**: n_e 5.7e20, n_D 3.56e20, He-3/D 0.238 (steady state), 1% oxygen.
- **Births** per m³ per s: T and p 4.7e17, He-3 5.4e17, α and 14.7 MeV p 1.01e18; 3.57 MW/m³.
- **Hot pressure**: 0.34 MPa, β_hot 0.19, which is 6.0% of thermal (5.67 MPa, β 3.23). The 14.7 MeV protons hold 81% of it. This is well below the 23% in C11-V5, which I take to be for a hotter case.
- **Thermalisation times**: T 0.24 s, p(3.02) 0.38 s, He-3 0.05 s, p(14.7) 0.66 s, α 0.19 s. At Kesner's own density the triton clock runs 2.85× faster than check 37 assumed (n_e 2e20): τ_s is 1.0 s and it reaches 400 keV at about 0.19 s [scaled from check 37].
- **Slopes** d_h = −dln p_h/dln U: D-D products 2.3–2.9, D-He3 products 3.4–4.5, against 5/3. Scale lengths are 0.6–1.1 m against 1.6 m for the thermal pressure. The range covers T_e clamped at 30 keV versus T_e following T_i.
- **Field gradient**: self-consistently B rises outward just outside the peak (dln B/dln r = +0.51). This is the finding with the widest consequences; see section 4.

## 3. Would a mode eject them?

No [ran + reasoned].

- **Their own mode**: growth times are 3–9 ms at m = 1, short against slowing-down. But a mode at 0.5% of its frequency saturates after flattening the resonant slice over about 2 × 0.005 × 0.5 m, roughly 0.5–1.5 cm. That removes neither tritium nor ash and costs no heating.
- **The bulk's own low-frequency mode**: the marginal profile already carries an entropy-type mode in this model. The products make it grow 1.4–1.7× faster, almost all from the 14.7 MeV protons. It resonates only with slow drifters: 4–8% of T, p and α particles, 0.5–4% of their energy.
- **Kesner's convective cells**: 85–93% of tritons, protons and alphas drift faster than 2e4 m/s, the cell speed Kesner quotes, and average over the cells. Tritons join the convection only once nearly thermal, after most of the in-flight burn.

## 4. What it means for R83

- **Self-excited cousin**: it exists (the 5–9 kHz × m oscillation above) but is too weak to help or hurt. The pump gets no free help and nothing pre-flattens the distribution.
- **My Round 2 drift frequencies do not hold at β ≈ 3** [ran]. They used the point-dipole formula. Here the m = 1 drift of a 1 MeV triton runs from −2.9 kHz (deeply trapped, drifting backwards) through zero to +11.4 kHz (field-aligned), not 2.14 kHz. About 45% of every product population drifts backwards. One pump frequency therefore picks a curve in energy and pitch, and by E/Z it also catches alphas near 2 MeV and protons near 1 MeV.
- **The pump band sits on a bulk resonance**: the bulk oscillation has phase speed 1.87e6/k⊥ m/s, so about 9 kHz at m = 1 for a 1 m radial half-wavelength. Coupling would be strong, but the whole bulk would slosh.
- **Net**: R83 is neither rescued nor killed by self-excitation. It is needed if tritons are to leave before 0.2 s, and its resonance condition must be redone with reversed drifts before G-c.

## 5. Cheapest firm-up

Repeat the dispersion solve with bounce-averaged drifts in a real ring equilibrium.

- **Equilibrium**: Grad–Shafranov with p ∝ U^(−5/3); ring 9.0 m, 35.9 MA; peak 5.4 MPa at 10.3 m; 400 Pa at 30 m.
- **Species**: as in section 2, with thermal-ion gyro-averaging added.
- **Scan**: k⊥² = 1, 3, 10, 30 m⁻², products on and off.
- **Pass**: product-driven growth stays under 1% of frequency and no new root appears.
- **Fail**: any root above 3%.
- **Cost**: about 2 h agent time, about 10 min CPU.
- **For G-c**: the same equilibrium gives the drift frequency against pitch and energy that the Monte Carlo needs, plus the ring first-orbit count.

## Kernel checks and process

- **Fluid limit**: within 0.1% of the hand formula in four cases, including a low-β unstable one.
- **Entropy-mode threshold**: by hand, R/L_n (1 − η) > 2/π. The solver puts it between 0.68 and 0.76 at η = 0 (0.64 by hand) and between 0.94 and 1.04 at η = 0.3 (0.91 by hand); growth below the scan's floor of 100 m/s is not detected.
- **Numerical noise** on growth ÷ frequency is about ±0.2%. The product boost to the bulk mode moved by ±20% between resolutions.
- **Budget overrun**: one scan ran about 10 minutes at idle priority and held roughly 12 GB of RAM by my sizing, because I had not chunked an array. I fixed that; total CPU was about 15 minutes, over the "minutes" you set.

Scratch files used for the checks:
- gb_products.py
- gb_disp.py
- gb_checks.py
- gb_checks_lib.py
- gb_final.py
- stage1.json
- stage2.json
- stage2.log
