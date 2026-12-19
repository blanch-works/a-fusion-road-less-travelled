# T-354 · Split plug: captive positive reservoir and trapped hot-electron ballast

**Status: PRELIMINARY, frozen baths.** CPU only: two runs, 2.3 + 5.6 minutes, under the 10-minute cap. The method is deterministic. All populations are frozen:
- T-322 §4.1 κ integrals recomputed on each field, with the drawn potential unchanged;
- T-298 M_iii trapped fuel kept frozen or removed.

Every neutral row below therefore **needs a new pump solve** before it counts as a pass.

Script: [`scripts/t354_split_plug.py`](../scripts/t354_split_plug.py), tests in [`tests/test_t354_split_plug.py`](../tests/test_t354_split_plug.py) (7 pass). Data: [`t354_split_plug.json`](t354_split_plug.json); the full document is `t354_split_plug_full.json`.

Specification: [kill round](../notes/council18_kill_round.md) rows Q · 08,22 and Q · 22 change (lines 97–98), verdict rows 08 and 22 (lines 53, 67). Ideas:
- A3: [seat A](../notes/council18_seat_A.md) lines 47–64;
- C9: [seat C](../notes/council18_seat_C.md) rank 9;
- D5: [seat D](../notes/council18_seat_D.md) lines 133–159.

`t325_charge_fit.py` and `t322_charge.py` are imported, not edited.

## What we learnt, in plain words

- **A neutral end cell exists once electrons can be placed independently.** Two electron populations do it:
  - "upstream" electrons, whose turning point is next to the 25 T choke (bins 0–4);
  - "ring" electrons, whose turning point is on the rest of the inner flank (bins 5–15).

  Both ride closed relativistic orbits. With them, the charge-fit LP closes **exactly** (residual 0) on the drawn field and on the 8 T bump, at 32 and at 64 bins, with both stations exact:
  - with the frozen trapped fuel, upstream and ring electrons are both needed;
  - with the trapped fuel removed, ring electrons alone suffice.

  On the 12 T ridge the same rows reach a minimax of 0.52, which passes. T-325's obstruction was therefore the restriction to positive orbits. Charge alone does not forbid the split plug; power is now the question.
- **The geometry change alone does nothing, or makes things worse.**
  - The 12 T ridge raises the frozen-fuel minimax from 14.61 to 19.21 (21.73 at 64 bins). It creates a new fuel-excess bin just below itself: bin 20 needs −0.022 n₀, a sign-test ratio of 14.3. This is seat A's own goblin: "the new ridge may simply move the charge deficit into a fresh bin".
  - The 8 T bump leaves the minimax at 14.61 (18.19 at 64 bins).
  - Its disconnected ions (12,404 closed runs in the pocket) are essentially unused by any optimum.
- **Each fix on its own, on frozen fuel** (T-325's setting, minimax in δ units):

  | Switched on | 32 bins | 64 bins |
  |---|---|---|
  | Nothing (T-325) | 14.61 | 15.63 |
  | Upstream electrons | 5.90 | 11.12 |
  | Ring electrons | 9.57 | 12.37 |
  | Ridge | 19.21 | 21.73 |
  | Bump | 14.61 | 18.19 |

  Upstream electrons move it most, but none of these passes alone. With ring electrons but no upstream ones, every field stops at exactly 9.572. That is the bin-2 sign-test ratio, as kill-round row 22 said: a ring has no support at bin 2.
- **The price is what kills the electron ballast.** At least power (both ends, two pricing brackets):

  | Field | Trapped fuel removed | Frozen trapped fuel | Ring electrons alone |
  |---|---|---|---|
  | Drawn field (D5's version) | 837–1016 MW | 1032–1269 MW | 518–666 MW, i.e. 259–333 MW per end |
  | 8 T bump (C9's version) | 493–724 MW | 605–879 MW | 243–406 MW |

  - The ring has to hold 9.5–10.7 n₀ m³ on the drawn field, against D5's 0.82 n₀ m³ for both ends. Its peak density is 0.19–0.32 n₀ (D5's mark is ≤ 0.15; its fail line is 0.25).
  - The ring must cancel the sloshing beam's inner-turn surplus. Every ring orbit also crosses b and the peak, where it adds negative charge that more ions must then fill.
- **Seat A's bottle with a ring added is the only cheap row.** On the ridge, with trapped fuel removed and the orbit sets doubled, the least power is:
  - 91.5–114.0 MW at 32 bins;
  - 100.0–125.1 MW at 64 bins.

  The 64-bin bracket straddles A3's 120 MW mark. The parts:
  - bottle ions: 5.1 n₀ m³ at a mean 325 keV, 60–66 MW (A3 sized 5.1 n₀ m³ at 200 keV, so 25 MW);
  - b-orbit ions: 12–16 MW;
  - ring electrons: 19–44 MW, sitting at bin 20 below the ridge, not on the inner flank.

  With the frozen trapped fuel, the ridge row costs 127–173 MW on the base orbit set, above the mark in both brackets. The upstream electrons alone cost 35–53 MW (0.2 n₀ m³ near the choke).

## Gates

- **T-325 recovered exactly.**
  - Drawn profile: minimax 14.6058 (stored 14.6058) and 0.062174 n₀ (stored 0.062174).
  - Outer 0 kV: 14.2524 and 0.060087, both equal to the stored values.
  - Sign test: bins 0–4, with bin 2 at −0.04786 n₀, ratio 9.572.
  - On the drawn field the generalised family adds no closed run: 0 disconnected runs. Convexity guarantees this, because Φ is linear in r on T→b and monotone on b→p. The "all intervals" control therefore equals T-325.
- **Bin doubling (32 → 64), < 5%.**
  - Holds on every passing row: 0.0% on the exact rows, 0.7% on the ridge rows.
  - **Fails on the T-325 recovery row itself:** 14.61 → 15.63, +7.0% on T-325's base orbit set. T-325 reported 15.02, +2.8%, with the doubled orbit set.
  - Non-passing rows move by 8–107%. The 32-bin near-misses with one electron class are resolution-dependent (for example 4.84 → 9.99).
- **Orbit-set doubling (ridge rows only, the one decision near a mark).** The doubled set is (128, 256) T-325 points, a (256, 1024) generic grid and 192 electron energies with 4 κ per face interval.
  - The minimax is unchanged.
  - The finite-energy charge gate at 64 bins moves from 1.105 (fail) to 0.520 (pass). The base set lacked the ~3 MeV bottle orbits.
  - The least power drops 5.5% (optimistic) and 9.5% (conservative) at 32 bins. **The power has not converged to 5%**, which is one more reason the A3 bracket stays open.
- **Electron sampling.** The first run spread κ uniformly per energy and sampled only 41 upstream orbits. That made the frozen-fuel rows look unsolvable at 64 bins (minimax 8.77). The production run samples κ inside every interval between face turning values, giving 2,174 upstream and 17,680–23,626 ring orbits, and those rows close exactly. The 41-orbit result is not used.

## Minimax per variant (δ-normalised t; 32 / 64 bins)

| Field | Upstream e | Ring e | Frozen trapped fuel | Trapped fuel removed |
|---|---|---|---|---|
| drawn | off | off | 14.61 / 15.63 (T-325) | 11.61 / 12.88 |
| drawn | on | off | 5.90 / 11.12 | 4.84 / 9.99 |
| drawn | off | on | 9.57 / 12.37 | **0 / 0** |
| drawn | on | on | **0 / 0** | **0 / 0** |
| 12 T ridge | off | off | 19.21 / 21.73 | 18.05 / 19.50 |
| 12 T ridge | on | off | 17.26 / 19.87 | 18.05 / 19.50 |
| 12 T ridge | off | on | 9.57 / 12.37 | **0.516 / 0.520** |
| 12 T ridge | on | on | **0.516 / 0.520** | **0.516 / 0.520** |
| 8 T bump | off | off | 14.61 / 18.19 | 13.10 / 16.37 |
| 8 T bump | on | off | 6.65 / 10.25 | 5.45 / 9.83 |
| 8 T bump | off | on | 9.57 / 12.37 | **0 / 0** |
| 8 T bump | on | on | **0 / 0** | **0 / 0** |

Bold rows pass the charge gate on both bin counts, with both stations within 10%:
- the exact rows are exact at both stations;
- the ridge rows are at −4.5 to −5.5% (b05) and ±0.8% (p05).

The ridge rows need W = ∞ columns (t = 0, inherited from T-325's family) at 64 bins on the base orbit set. They pass with finite energies on the doubled set (W ≤ 3.1 MeV used).

## Marks and verdicts

- **Row Q · 08,22, charge gate: met**, but only with independently supplied electrons and only on frozen baths. Each of these needs a new pump solve:
  - the potential is the drawn profile on every field;
  - the trapped fuel is frozen or removed;
  - the electrons are free inventories with no source model.
- **A3 as proposed (bottle plus upstream electrons): REFUTED.** Minimax 17.26 / 19.87.
- **A3 with ring electrons: OPEN** at the power mark.
  - Trapped fuel removed: 91.5–114.0 MW at 32 bins and 100.0–125.1 MW at 64 bins (doubled orbit sets). The conservative bracket is above 120 MW at 64 bins, and the power is not converged under refinement.
  - Frozen trapped fuel: 127–173 MW at 32 bins on the base set.
- **C9: KILLED.** The ring needs 243–406 MW of ECRH (both ends; 301–469 MW with frozen fuel) against ≤ 50 MW, so the mark fails on its power term by 5–8×. The curvature integral J was not computed: one term of a simultaneous mark already fails 5×, so J cannot change the verdict (same action either way).
- **D5: KILLED.** 259–333 MW per end against ≤ 40 MW. The peak ring density is 0.19–0.32 n₀ against 0.15; D5's own fail line (> 0.25 n₀) is crossed in 3 of the 4 pricings.

## Power model (UNCHECKED hand forms; both brackets reported)

- **Ions:** inventory × orbit-mean kinetic energy W − e⟨Φ⟩ over A3's 0.2 s replacement. W = ∞ columns are dropped.
- **Electrons:** per electron, the sum of three terms, time-averaged over the orbit:
  - drag on the bath electrons: 4π r_e² m c³ n lnΛ / β;
  - escaping synchrotron: 2σ_T c (B²/2μ₀)(p⊥/mc)², either gross or with C9's wall credit √(1 − 0.8);
  - pitch escape: kinetic energy × ν_d / log₁₀ R_m, with ν_d = 2·4π r_e² c n lnΛ / (γ²β³), and R_m taken from the stronger or the weaker turn.
- **Optimistic bracket** = wall credit plus the stronger turn. **Conservative** = gross synchrotron plus the weaker turn (floor 1.05).
- The least-power LP then solves for the cheapest neutral mixture, with the gate tolerances and the stations held to 10%.

## Hand numbers (kill round and seats; reproduced)

| Claim | Source | Here |
|---|---|---|
| K⊥,min = 210/(12/4.15 − 1) | verdict 08 | 111.0 keV (full descent). With the actual Φ at the ridge (85.4 kV at 7.88 m): 50.0 keV against 4.15 T, 33.3 keV against the bottle's real minimum of 3.12 T |
| Two 1 m bottles at 0.25 n₀, 200 keV | verdict 08 | 8.20 MJ / 41.0 MW at 5 T; 4.92 MJ / 24.6 MW at the lab's 3 T reference (A3's 4.9 MJ and 25 MW hold) |
| Minimax ratio ≥ 9.58 without upstream support | verdict 22 | 9.572 (0.04786 / 0.005), and every ring-only frozen-fuel row stops exactly there |
| 0.410 n₀ m³ = 3.28 C | D5, C9 | 3.284 C, 2.05 × 10¹⁹ electrons; 0.657 MJ per end at 200 keV; 6.6–66 MW per end at 100–10 ms |
| ≈ 15 MW/end at 200 keV, 7 T, perpendicular | verdict 22 | 14.9 MW per end |
| ≈ 16 MW both ends at 4 T, 300 keV, 0.12 n₀ (C9: 10.5 MW) | verdict 22 | 15.8 MW; C9's 10.5 is low by 1.5× |
| β⊥ ≈ 0.037 (C9: 0.3) | verdict 22 | 0.0369 relativistic (0.045 non-relativistic); C9's 0.3 is 8× high |
| 4.1 × 10¹⁹ electrons store 2.0 MJ, τ_e ≈ 0.21 s | C9 | 1.97 MJ; 0.21 s is drag on a 0.073 n₀ bath. The 6.8 m³ at 0.12 n₀ fills 27% of the 25.7 m³ in bins 8–12 |

Every hand number reproduces except C9's synchrotron and β⊥ figures, which the kill round had already corrected. The decisive numbers are the measured ring inventories, which are 12× D5's.

## Method

- **Fields.** Drawn B plus a cos² bump, with the face potential unchanged.
  - Ridge: centre 7.88 m (bin 21), half width 0.30 m, amplitude 9.32 T, face maximum 12.00 T.
  - Bump: centre 4.35 m, half width 0.80 m, amplitude 5.53 T. Face maximum 7.99 T, pocket minimum 4.02 T, pocket 3.59–4.35 m.

  The anchors (25 / 1.5 / 4.15 / 8 T) are unchanged. Region volumes and weights are recomputed exactly as T-322 builds them; on the unchanged field they reproduce T-322 to 1e-13. Passing fuel and the connected, warm and hot electrons are recomputed with T-322 `populations`.
- **Ions.** F = 1 − λr − tφ on the faces. Every maximal run of F > 0 that touches neither T nor O is its own column, as an exact face-model time fraction.
  - Columns come from T-325's family (b-containing runs, 21.6–21.8k) plus a (128, 512) generic grid.
  - The generic grid supplies every other closed run: 3,402 disconnected bottle runs on the ridge, 12,404 pocket runs on the bump, and b-runs that the ridge closes outside T-325's λ window.
  - On the drawn field the columns reproduce T-325's to 1e-12.
- **Electrons.** p∥²c² = (W + eΦ)² − m²c⁴ − 2mμBc², with W including the rest energy. The face model takes p∥² linear across each cell, with the time weight (W + eΦ)dz/(p∥c²) at the cell's mean energy.
  - 96 energies span 1 keV – 3 MeV at Φ = 0.
  - κ is sampled at 2 points inside every interval between face turning values.
  - Runs are classified by the bin of the T-side turning cell: bins 0–4 are upstream, 5–15 ring. Runs that turn beyond b on both sides are not proposed by any seat and are dropped.
  - On the drawn T→b leg no closed electron run ends before b (p∥² is convex in r there): every upstream or ring electron also crosses b, the peak and the hill.
- **LP.** T-325's minimax with electron columns entering as non-negative negative charge.
  - The gate takes t ≤ 1, with the stations re-solved at min(δ, 10%) so that both hold at once.
  - A finite-energy gate drops the t = 0 columns.
  - The least-power LP runs on every passing row.

## Limits

- **Frozen baths.**
  - The potential is not re-solved for the added charges or for the new field.
  - The trapped fuel is the original M_iii density, or zero. The bump's pocket may trap extra thermal fuel, as C9 itself warns, and that is not modelled.
  - Every pass needs the pump solve the brief requires.
- **Electron supply.** The electrons are inventories on closed orbits, with no source or heating model. The orbits the LP picks (ring 87–2326 keV, upstream 103–144 keV) are not shown to be reachable by ECRH.
- **Power model.** The power forms are hand estimates. Two choices matter:
  - the 0.2 s ion replacement is applied to every ion, which affects A3's row only;
  - the drag heat is charged as a loss, against D5's argument.
- **Not computed.**
  - The curvature integral J: C9 fails first on power.
  - An independent A3 bottle-fuelling or replacement model.
- **The ridge's power is not converged** under orbit-set doubling (5.5–9.5%).

## Forecast (chair, D45)

| Item | Chair | Result | Score |
|---|---|---|---|
| Some variant meets the charge gate | 15% | Met: nine variants, each on 32 and 64 bins (three per field, one per field on frozen fuel) | MISS |
| The geometry change alone meets it | 3% | No: ridge 18.05–21.73, bump 13.10–18.19 | HIT |
| Independent upstream electrons move the minimax most | 70% | Yes on frozen fuel: alone 14.61 → 5.90 and 15.63 → 11.12, against the ring's 9.57 / 12.37 and worse or flat for both geometries. On the zero-fuel bracket the ring moves it more (→ 0) | HIT |
| If the gate is met, A3's < 120 MW holds | 40% | Open: 100.0–125.1 MW at 64 bins with trapped fuel removed, straddling the cut and not converged; 127–173 MW with frozen fuel | not scored |
| C9 or D5 mark met | 4% | No: power 5–8× over both marks | HIT |

3 of 4 scored items hit; one is open.
