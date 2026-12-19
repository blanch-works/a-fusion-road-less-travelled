# Fusion approach landscape sweep (2026-12-07)

A sweep of 61 fusion approaches and enabling topics: magnetic toroidal, open/linear, pinch and magneto-inertial, inertial, beam and electrostatic, exotic nuclear, and cross-cutting physics. Each one is scored on where a one-PC computational lab could still find something new. It includes the eleven candidates the 2026-12-05 council scored (`COUNCIL_REPORT.md`) and the active F-001 line.

- **Workbook:** [`fusion_approach_sweep.xlsx`](./fusion_approach_sweep.xlsx), also published as the Claude Sheet "Fusion Approaches Sweep". Sheets: Approaches (one row per approach; the score is a live formula), Top picks, Papers, Scoring (editable weights and scale definitions).
- **Source data:** `approaches_mcf_icf.json` (toroidal, open, pinch/MIF, inertial/beam/electrostatic) and `approaches_crosscut.json` (cross-cutting enablers, exotic nuclear), plus `top_picks.json` and `papers.json`. Rebuild the workbook with `.venv\Scripts\python.exe scripts\build_approach_sweep.py`.
- **Method:** five literature agents (web search, 2025-26 status) gathered the facts. The 1-5 scores and research notes are the orchestrator's judgement. Opportunity = 2 × weighted geometric mean of scope for discovery (0.25), payoff (0.20), physics credibility (0.15), PC compute fit (0.15), tool alignment (0.15) and excitement (0.10). Tool alignment rewards reuse of opentrap, so the ranking deliberately favours mirror and wave-particle topics; set that weight to 0 on the Scoring sheet for a tool-neutral view.
- **Caveat:** company performance claims (Helion, Zap, LPPFusion, Avalanche, General Fusion, OpenStar) are self-reported unless marked otherwise in the notes. Publication-volume figures are order-of-magnitude estimates.

## Headline

Nothing in the sweep outranks the current F-001 line (S3). The strongest new directions reuse the same kernels:

1. **OPN-08**: electromagnetic finite-β DCLC/AIC stability of sloshing-ion mirrors. This is the same ion-Bernstein family as F-001, it is the gating physics for WHAM and Anvil, and most existing theory is electrostatic.
2. **OPN-07**: collisional orbit loss in omnigenity-optimised 3D mirrors (needs a new 3D field kernel).
3. **TOR-09**: odd-parity RMF stochastic ion heating with collisions (the S3b problem in another geometry).
4. **F2 / S4b / OPN-03**: the diamagnetic bubble, spin depolarisation by channeling waves, and kinetic stability of rotating loss-cone plasmas.
5. **Audits of funded claims:** Helion D-He3 power balance (PIN-08), Pacific Fusion AMPS magnetised alphas (PIN-05), and the non-thermal p-B11 bookkeeping behind the laser-avalanche, Orbitron and Polywell claims (ICF-10).

Full reasoning, kill criteria and costs are in the Top picks sheet.
