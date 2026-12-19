# T-365 · Short filled bends, test G1 (Council 19 cluster 03, seats A4 and D2)

**Date** 2026-12-15 · **Script** [t365_short_bends.py](../scripts/t365_short_bends.py) · **Tests** [test_t365_short_bends.py](../tests/test_t365_short_bends.py) (4 pass) · **JSON** [t365_short_bends.json](t365_short_bends.json) · **Parent** [T-353](t353_guarded_bends.md) · **Brief** [kill round row 03](../notes/council19_kill_round.md) · **CPU** 36.4 s for the run, no GPU.

**Verdict: FAILS. G1 kills every radius.** The original single-arc rule broke reversal symmetry. T-383’s symmetric rule keeps all 21 main and 8 doubled rows above 1% (largest change 0.011 point).

The offset is not what kills it. D2's and A4's rows reach 0.091 a, as both seats estimated, and several rows reach 0.05–0.09 a with every envelope clear. What kills every row is the particles trapped inside a single half-turn: their current residual is 3.1–6.1% against the 1% mark at every radius from 4 to 12 m and every field from 15 to 20 T. The 12 m T-353 host itself scores 3.3%. G2 is not built, and there is no row to carry to it.

## Method

The host is the T-353 compensated return, built from T-312's geometry:
- three equal half-turns per end, with directions 120° apart;
- a 3 m smoothing allowance;
- 3 T legs and 25 T guards;
- the bend field B on the arcs;
- the pockets left full (u = 1, zero extraction).

To change the half-turn radius R, the script resets T-312's block constants and clears its caches; it restores 12 m afterwards. Each row is renormalised to 3 GW with T-353's `normalise` (u_n = 1), so the effective length, density and pressure are recomputed exactly as T-353 does.

**Gate.** At 12 m, 15 T and u = 1, the offset is 0.19026812328476775 a, which reproduces the archived T-353 value exactly (difference 0).

**Per row.** The script computes:
- **Offset:** the T-353 thin string at u = 1.
- **Geometric closure:** |Σ ∫κ ds| / ∫|κ| ds per bend, plus T-353's moment residuals.
- **Bounce-class current residuals:** computed on off-axis field lines. For a leg position X, the bend position is X/√b and the field is |B| = b / (1 − κ·X). The classes are:

  | Class | Definition | Pressure share |
  |---|---|---|
  | **all three** | mirror field above the highest arc field in the pocket: samples every arc; includes circuit passing | F(q_all) |
  | **single arc** | mirror field below that arc's lower join barrier; the guard side of an end arc is not a barrier | 1 − F(q_i) |
  | **two arcs** | the remainder | — |

  Each class's current source is (ẑ×κ)·∇p̂ / |B|^1.5, with a radial pressure gradient. The source is normalised by ∫|κ|/|B|^1.5 over the pocket, as T-353 does. A single-arc class must close inside its own arc, so its residual is the sum over arcs of |source|.

  The cross-section average is weighted by r², which is area times |∇p| for a parabolic profile. The worse of the two pockets is reported. F is T-353's `F_of`.
- **Clearance:**
  - **overlap:** T-312's swept-tube check with the arcs at B and a local band of 2R;
  - **wall strike:** the offset mapped to the bend, against the 0.5 m wall gap;
  - **coil:** field on the winding's inner surface, B / (1 − (a_bend + 0.5 m)/R), against 25 T, with room for the 1 m filament allowance inside R. Seat A's plasma inner-edge field is also reported.
- **Curvature squared:** ∫κ² ds against the 12 m row.
- **Radiation:** synchrotron on T-312's uniform-density ruler (3.17 MW/m at 25 T, (B/25)^1.75, 24 keV), at fixed density.

**Doubling.** The deciding quadrature (axis panels 0.25 → 0.125 m, cross-section grid 6×24 → 12×48) was doubled on every radius at 18 T and on the D2 and A4 rows. The offset is unchanged to 1e-15. The single-arc residual rises by 0.0012–0.0021, so every kill holds.

## Results

Residuals are cross-section means, in percent. Offset strike is the offset mapped to the bend (m). Coil fields are in T: B_plasma is the plasma inner edge, B_coil the winding inner surface.

| R (m) | B (T) | offset/a | single-arc | all three | two arcs | overlap clearance (m) | offset strike (m) | B_plasma | B_coil | ∫κ²/12 m | sync (MW) | fails |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 15 | 0.076 | 6.12 | 1.12 | 3.30 | 3.57 | 0.056 | 18.4 | 21.7 | 2.92 | 146 | passing, single |
| 4 | 18 | 0.058 | 5.80 | 1.10 | 3.17 | 3.70 | 0.039 | 21.6 | 25.5 | 2.92 | 175 | passing, single, coil |
| 4 | 20 | 0.050 | 5.63 | 1.09 | 3.09 | 3.77 | 0.032 | 23.8 | 27.9 | 2.92 | 197 | passing, single, coil |
| 5 | 15 | **0.0908** | 5.38 | 1.09 | 3.00 | 20.3 | 0.067 | 17.6 | 19.9 | 2.36 | 160 | passing, single |
| 5 | 18 | 0.069 | 5.11 | 1.07 | 2.88 | 20.3 | 0.047 | 20.8 | 23.5 | 2.36 | 194 | passing, single |
| 5 | 20 | 0.060 | 4.95 | 1.05 | 2.81 | 20.3 | 0.038 | 22.9 | 25.9 | 2.36 | 219 | passing, single, coil |
| 6 | 15 | 0.105 | 4.85 | 1.05 | 2.77 | 7.56 | 0.078 | 17.1 | 18.9 | 1.97 | 173 | offset, passing, single |
| 6 | 18 | 0.081 | 4.61 | 1.03 | 2.65 | 7.69 | 0.054 | 20.3 | 22.4 | 1.97 | 213 | passing, single |
| 6 | 20 | 0.069 | 4.46 | 1.01 | 2.58 | 7.76 | 0.044 | 22.4 | 24.7 | 1.97 | 242 | passing, single |
| 6.9 | 15 | 0.119 | 4.49 | 1.02 | 2.60 | 9.36 | 0.087 | 16.8 | 18.3 | 1.72 | 185 | offset, passing, single |
| 6.9 | 18 | **0.0908** | 4.26 | 0.99 | 2.49 | 9.48 | 0.061 | 19.9 | 21.7 | 1.72 | 229 | single |
| 6.9 | 20 | 0.078 | 4.14 | 0.97 | 2.43 | 9.55 | 0.050 | 22.0 | 23.9 | 1.72 | 262 | single |
| 8 | 15 | 0.134 | 4.13 | 0.98 | 2.43 | 11.6 | 0.099 | 16.5 | 17.7 | 1.49 | 200 | offset, single |
| 8 | 18 | 0.103 | 3.93 | 0.95 | 2.33 | 11.7 | 0.069 | 19.6 | 21.1 | 1.49 | 250 | offset, single |
| 8 | 20 | 0.088 | 3.82 | 0.93 | 2.27 | 11.8 | 0.056 | 21.7 | 23.3 | 1.49 | 287 | single |
| 10 | 15 | 0.163 | 3.66 | 0.91 | 2.19 | 46.7 | 0.120 | 16.2 | 17.1 | 1.20 | 228 | offset, single |
| 10 | 18 | 0.125 | 3.48 | 0.88 | 2.10 | 46.7 | 0.084 | 19.3 | 20.4 | 1.20 | 288 | offset, single |
| 10 | 20 | 0.107 | 3.39 | 0.86 | 2.04 | 46.7 | 0.068 | 21.4 | 22.6 | 1.20 | 332 | offset, single |
| 12 | 15 | **0.1903** | 3.32 | 0.85 | 2.01 | 57.3 | 0.140 | 16.0 | 16.7 | 1.00 | 255 | offset, single |
| 12 | 18 | 0.146 | 3.16 | 0.82 | 1.92 | 57.3 | 0.098 | 19.1 | 19.9 | 1.00 | 325 | offset, single |
| 12 | 20 | 0.126 | 3.07 | 0.81 | 1.88 | 57.3 | 0.080 | 21.1 | 22.1 | 1.00 | 377 | offset, single |

**Common to every row:**
- the geometric closure of the three curvature vectors is ≤ 1.7e-16;
- T-353's own (on-axis) moment residuals are ≤ 1.4e-16;
- no row overlaps or strikes the wall;
- the peak density is 6.17–6.49e19 m⁻³ and the peak pressure 0.68–0.71 MPa.

## Answers to the brief

**D2 (5 m, 15 T).** Offset 0.09076 a, against the hand value 0.091 (ratio 0.997), at 6.40e19 m⁻³ and 0.704 MPa; seat D's numbers are reproduced. All envelopes clear: overlap clearance 20.3 m, coil 19.9 T. The single-arc residual is 5.4% (5.6% doubled), and the all-three residual is 1.09%. **Killed.**

**A4 (6.9 m, 18 T).** Offset 0.0908 a after renormalising to 3 GW, against the seat's 0.088 before it. The plasma inner-edge field is 19.94 T, as seat A gives. The coil is 21.7 T on the winding, and the all-three residual is 0.99% (1.09% doubled). The single-arc residual is 4.3% (4.4% doubled). **Killed.**

**What kills it.** The single-arc trapped particles carry 5.5–10% of the pocket pressure (the share is 0.055 at 12 m, 20 T and 0.101 at 4 m, 15 T). Their curvature drift cannot be cancelled by the other two arcs, because they never reach them.
- The residual scales about as (a_bend/R)^0.56: from 3.07% at a_bend/R = 0.053 to 6.12% at 0.184.
- Reaching 1% would need a_bend/R ≈ 0.007, a half-turn radius of about 90 m at 20 T, where the offset is far past 0.10 a.
- No radius in this family closes the single-arc class, so shortening only makes it worse.

**Passing class.** The all-three class sits at the 1% line. It is 0.81–1.12%, lower at long radius and high field; 6.9 m and 18 T gives 0.99%, or 1.09% when doubled.

**For T-353.** T-353 tested closure only with the on-axis pocket class, where it is ≤ 1e-16. Off axis, its 12 m, 15 T host carries the same 3.3% single-arc residual. The compensated return's closure therefore holds only for orbits that sample all three arcs, which is the seat A killer the kill round named.

**G2.** Not built, and there is no row to carry: no row passes G1.

## Interpretations made

1. **Field model.** The off-axis field is the vacuum 1/(1 − κ·X) law with b from the T-353 profile, without diamagnetic correction. Field lines keep their transverse position in the axis frame, scaled by 1/√b.
2. **Single-arc class.** A particle is in it if it reflects before crossing a join, where κ = 0 at the edge of the arc's support. The guard side of an end arc does not count as an escape.
3. **Residual.** It uses the contracted source (b×κ)·∇p for a radial gradient, normalised as T-353 does. For a single-arc class it is the sum over arcs, because each arc must close on its own.
4. **Coil.** The coil mark is set at 25 T on the winding's inner surface, the guard technology, with the 1 m filament allowance outside it.
5. **Envelope.** The swept-tube envelope ramps in T-312's log-B form up to the bend field, not the guard plateau, which is conservative.
6. **Radiation.** It is on T-312's uniform-density ruler, without the profile factor; the ruler does not depend on curvature.
