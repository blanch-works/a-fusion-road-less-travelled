# Fuel and structure survey: non-D-T fuels, machines, fusion-product energy recycling (2026-12-08)

For the AI reader (council brief, direction choice). Tags on every number: **[R]** read in the cited source (text in `notes/<name>.txt` where held), **[2H]** second hand (abstract, search snippet, secondary report or a review quoting it), **[C]** computed here (script in session scratchpad; formulas stated), **[Co]** company claim, not independently verified. "Lab" = this repository's own results (LAB_RECORD).

Key sources held (`papers/`): Wurzel & Hsu 2021 arXiv:2105.10954 (W&H21), Wurzel & Hsu 2025 arXiv:2505.03834 (W&H25), Xie 2024 arXiv:2410.18054 (Xie), Kesner 2004 NF 44 193 (Kesner04), Parisi, Diallo & Meschini 2025 arXiv:2504.09869 (PDM25), Parisi, Diallo & Cook 2026 arXiv:2607.25313 (PDC26), Zhang & Diallo 2026 arXiv:2610.36310 (ZD26), Nicolas 2026 doi:10.1007/s10894-026-00565-z (Nic26), Fisch & Herrmann 1994 NF 34(12) (FH94), Putvinski 2019 doi:10.1088/1741-4326/ab1a60 (Put19), Ochs & Fisch 2023 arXiv:2310.18508 (OF23), Ochs, Kolmes & Fisch 2025 arXiv:2502.13300 (OKF25), Li 2024 arXiv:2406.15495 (Li24), Liu 2024 ENN roadmap arXiv:2401.11338 (ENN24), Cai 2022 arXiv:2201.12818 (Cai22), Magee 2023 doi:10.1038/s41467-023-36655-1 (Mag23), Liu 2026 arXiv:2603.02728 (LiuIBW26), Ball 2025 arXiv:2505.23047 (CMFX25).

---

## 0. Verdict in five lines

1. Only two non-D-T families have ignition triple products within ~20–40× of D-T: **D-He3** (18×) and **catalysed D-D** (13–38× depending on the model). p-B11 is 240–280× with radiation ignored and unignitable at T_e = T_i with the old reactivity (§1).
2. D-He3 at 50:50 has **no fuel**: ~54 kg He-3 per GW(fusion)·yr [C] against ~1 kg/yr US production [2H]. The only scalable D-He3 is **He-3 self-bred from D-D**, which is then *helium-catalysed D-D* (Kesner04) by another name. Fuel supply pushes both candidate families into one: **D-D with He-3 recycled and tritium removed**.
3. In that family most power is born in **charged products that mostly heat electrons**. The 14.7 MeV proton gives only ~9% of its energy to ions at T_e = 60 keV [R, PDC26 App. C]. Rerouting it by waves is the same lever the lab built for p-B11 alphas, and the literature on it is **one preprint appendix (PDC26) plus FH94**. No experiment exists.
4. p-B11 is not dead only in open mirrors, but outside them it needs closed, high-β, τ_E of tens of seconds, wall reflectivity of 0.95 or more, and ash pumped faster than τ_E (§4). Every published positive case assumes at least one of these. No published case closes all of them together.
5. Recommended for the council: (A) channeling of D-He3/D-D products in a closed high-β machine (FRC or dipole), (B) selective removal of the 1 MeV tritons in He-catalysed D-D (q/m = 1/3, unique among species present), (C) spin-polarised D-He3 with channeling, but only as a check on the Princeton group's model, because they are publishing fast.

---

## 1. Fuel table (question A)

Reactions and products [R, W&H21 eqs 1–5; Xie App. A]: D+He3 → α(3.6) + p(14.7), Q = 18.35 MeV. D+D → He3(0.82) + n(2.45) | T(1.01) + p(3.02), 50/50. D+T → α(3.5) + n(14.1). p+B11 → 3α (8.7 total). p+Li6 → α + He3 (4.02). p+Li7 → 2α (17.35; S₀ = 80 keV·b). He3+He3 → α + 2p (12.86; E_G = 154 keV). D+Li6 → 2α (22.4) plus n-producing branches (Xie Table, [R]).

| Fuel (mix) | T_op (keV) | Ignition n_iTτ_E (m⁻³ keV s) and × D-T | n-power share | Brems/synchrotron at operating point | Supply |
|---|---|---|---|---|---|
| D-T (ref, excluded) | 14 | 2.9e21 [R, W&H21 Tab. III] | 80% | negligible | Li-6 breeding (excluded by owner, D20) |
| **D-He3 50:50** | 60–70 | 5.2e22 at 68 keV, **18×** [R, W&H21 App. D; Xie Tab. 2.4 gives 5.1e22 at 58 keV, 18×] | 1/70–1/175 of P_fus for T_i 30–100 keV (0.6–1.4%) [R, Nic26]; thermal at 10 keV barely neutron-lean (90–95% of D-T n/W) [R abstract, ZD26] | P_br/P_fus ≈ 0.28 at 60 keV, 0.38 at 50 keV (T_e = T_i, e-i relativistic factor only; e-e adds ~10–30%) [C: Bosch–Hale, P_br = 5.35e-37 Z_eff n_e² √T_e]. P_sync/P_fus ≈ 0.13–0.27 at B = 5 T, a = 1 m, R_w 0.95–0.8 [C: Xie eq. 4.9]. Tokamaks at β ~10%: "excessive synchrotron loss" [2H, ANS FST abstract] | ~54 kg He-3 per GW_fus·yr [C: 1 GW·yr / 18.35 MeV]. US production ~8000 L/yr ≈ 1.1 kg/yr; DOE stock 47,600 L ≈ 6.4 kg (c. 2010) [2H, DOE fact sheet/CRS R41419]; world < 4 kg/yr [2H]; "easily extractable" terrestrial ~500 kg [R, Xie Tab. 2.3]. Lunar regolith 2.4–26 ppb [2H, Belfer] |
| **Cat. D-D** (T and He3 burned in situ) | 40–55 | 1.1e23 at 52 keV, **38×** [R, W&H21 Tab. III]; Xie gives 3.5e22, **13×** [R, Xie Tab. 2.4]. The discrepancy is unresolved; Xie's row reuses the D-D T_i of 15.8 keV, so W&H21 is the safer figure | 38% [C: 2D-D + D-He3 + D-T: 16.5/43.2 MeV] | Kesner04 dipole case: P_br 430 MW of P_fus 610 MW (70%), T_e clamped at 30 keV, Z_eff 1.5, synchrotron *ignored*, high wall reflectivity assumed [R] | Deuterium only. Adding water (H→D by n capture) raises specific energy up to +65% [2H, Ball arXiv:1908.00834] |
| **He-catalysed D-D** (T removed, decays to He3, He3 reinjected) | 35–45 | Below cat-D-D at 40 keV for τ_E/τ_p = 5 [R, Kesner04 Fig. 1, curve only] | 5.6% if all T removed [R, Kesner04; C agrees: 2.45/44.0 MeV]; +14 MeV n from T burning while it slows: ≈7% of 1 MeV tritons fuse at 40 keV [R, Kesner04]. Design case: 34 MW (2.45) + 14 MW (14.1) of 610 MW = 7.9% [R] | As cat-D-D; ~80% of fusion power ends in electrons [R, Kesner04] | Needs a 12.3 yr tritium hold-up inventory [R, PDM25 §He-3] |
| **D-He3 He3-lean / self-sufficient** | 50–70 | Between the two rows above | Grows toward the He-cat-D-D value | n/a | He3 fraction ≤ 0.16 in a self-sustained cycle [R, Nic26 citing Slough]; low He3 can even maximise fusion power at fixed n_e [R, PDM25] |
| **p-B11** (lab reference) | 150–300 (T_e 100–150) | Unignitable at T_e = T_i with Nevins reactivity [R, W&H21 App. D]. Ignoring radiation: 6.6–7.6e23, **239–275×** [R, Xie Tab. 2.4]. Marginal ignition with +30% reactivity (+20% cross section, +10% kinetic tail) [R, Put19]. Plant breakeven n_iτ_E ≈ 1.2e21 m⁻³ s with thermal engines, a further ×10 lower with channeling, direct conversion and efficient heating [R abstract, OF23] | ~0 (secondary α+B11 → n+N14, ~0.1–0.2% [2H, general]) | Fusion power exits as bremsstrahlung in Put19's own balance [R]. Lab bar τ_E 75–280 s (D8) | Abundant |
| p-Li6 | ≳ 70 | σ_max 0.22 b at 1.5 MeV vs 1.2 b for p-B11 [R, Xie App. A]; ideal ignition ~66 keV [2H, Wikipedia]. Secondary He3+Li6 helps but is small | Low (He3+Li6 side channel, n via D/Li) | Z = 3 radiates less than B, but reactivity is too low | Li-6 is 3.75% of natural Li [R, Xie] |
| He3-He3 | ≫ 100 | E_G = 154 keV, comparable to p-B11 (150 keV) but S₀ only 5.4e3 keV·b; thermally hopeless | 0 | — | Needs twice the He3 |
| D-Li6 | high | Low reactivity; n-producing branches and D-D side reactions [R, Xie Tab.] | Substantial | — | Li-6 |
| p-Li7 | — | S₀ 80 keV·b [R, Xie], about 2500× below p-B11; p+Li7 → n+Be7 above 1.88 MeV | — | — | Abundant |

Takeaway: p-Li6, He3-He3, D-Li6 and p-Li7 are dominated by D-He3, cat-D-D or p-B11 on every axis. Drop them.

### 1b. He-3 supply and self-breeding (detail)
- **Demand.** 1 GW_fus·yr = 1.07e28 D-He3 reactions = **53.7 kg He-3** [C]. UW-FTI quotes 52.5 kg per plant-year [2H].
- **Terrestrial supply.** Tritium decay: US ≈ 8000 L/yr ≈ 1.1 kg/yr; world estimates 10,000–20,000 L/yr in 2009 [2H, DOE/CRS]. Federal demand now < 6000 L/yr after rationing [2H, isotopes.gov]. Supply enough for **experiments and pilots (tens of MW·yr per year), not power plants**.
- **Lunar.** DOE agreed (May 2025) to buy **3 L** from Interlune, delivery ≤ Apr 2029, ~$3000/L (≈ $20M/kg) [2H/Co, press release]. TAE–Black Moon He-3 supply agreement, Aug 2026 [2H/Co]. 10–20 ppb means ~1000 t/h of regolith for a few tens of kg/yr [2H, Belfer].
- **Self-breeding.** D-D gives one He3 per two reactions directly and one more via T (t½ 12.3 yr). Helion holds a patent on reinjecting decay He3 (US 11,469,003, filed 2015, granted 2022; assignee Helion) [2H]. Kesner04 removes tritons and reinjects decay He3, the He-catalysed cycle [R]. Implication: **a self-sufficient "D-He3" reactor is a D-D-dominated reactor**, with a neutron share of 5–8% (He-cat) and up to 38% if T burns.
- Breeding He3 from n capture (Li-6, or H → D → T) is suggested by PDM25 [R], at the price of a tritium inventory, which the owner excludes in spirit.

### 1c. Who pursues each fuel (2024–26) and the best results demonstrated
| Fuel | Players (machine) | Best demonstrated | Source |
|---|---|---|---|
| D-He3 | Helion (Trenta → Polaris, pulsed merging/compression FRC, inductive recovery) | Polaris 150 MK (~13 keV) and measured D-T fusion, Feb 2026; **no D-He3 data published**. Trenta T_i ~9 keV | [Co, Helion press; sweep PIN-08] |
| D-He3 | PPPL/PSS PFRC (odd-parity RMF, small FRC) | 300 ms pulses, electrons > 200 eV; no fusion-grade ions | [2H, sweep TOR-09] |
| D-He3 | Princeton spin-polarised fuel theory (Parisi, Diallo, Cook, Zhang); DIII-D SPF experiment (UVA He3 pellets ≤ 85% → ~65% polarisation, JLab D, ORNL injector, UCI) | Phase II funded 2026; **no injection yet** | [2H, APS DPP 2025 abstracts; ANS news Apr 2026] |
| D-He3 (option) | TAE (He-3 deal Aug 2026), Interlune (supply) | — | [Co] |
| Cat./He-cat. D-D | OpenStar (dipole; Kesner04 basis); CMFX/Terra (D-D now); no dedicated reactor programme | CMFX D-D 1.5e7 n/s; dipoles: no keV ions | [R, CMFX25; sweep] |
| p-B11 | TAE (beam-driven FRC), ENN (ST: EXL-50U → EHL-2), HB11, Marvel (laser) | First p-B11 alphas in magnetic confinement: LHD, NBI protons + boron powder, beam-target [R, Mag23]. EXL-50U 1.2 T, boron powder injection, 2025 [2H, IAEA FEC 2025] | |

---

## 2. Recycling fusion-product energy (question B)

### 2a. Literature by mechanism
| Mechanism | Group / year | Fuel | Claim | Status |
|---|---|---|---|---|
| α channeling (concept) | Fisch & Rax 1992 onward; FH94 | D-T, **D-He3** | Diverting 75% of product power (α + 14.7 MeV p) to 350 keV D or bulk ions on an ARIES-III basis (T_i 55 keV): electron–ion energy density equilibration rate ν = 0.86 → 1.38 (tail D) or 1.40 (bulk) s⁻¹. Tail D more than doubles fusion power density at fixed pressure [R, FH94 Tabs V–VII] | Theory |
| α channeling in D-He3, spin-polarised | Parisi, Diallo & Cook 2026 (PDC26 App. C) | D-He3 | 14.7 MeV p: E_crit 0.64 MeV at T_e 60 keV, ion share f_i ≈ 0.09; α: E_crit 2.6 MeV, f_i 0.65; power-weighted ion share ≈ 0.2 over **all** fusion power. Channeling takes it to 1. At τ₀ = 8 s, n_e 4e20, B 5 T, P_aux 1 MW/m³: unpolarised fuel needs η_ch ≥ 0.74 to reach the hot branch (T_i 65–90 keV), vector-aligned fuel only η_ch ≥ 0.08. **Channeling matters for access to self-heating, little once burning** (reactivity flat-topped near 100 keV). "Main new difficulty: confining the large-orbit 14.7 MeV proton" | Preprint, 0-D model, D-D polarisation dependence assumed nil [R] |
| Non-thermal hot tail + polarisation | Zhang & Diallo 2026 (ZD26) | D-He3 | Reactivity ×10 at 10 keV for hot-tail fraction F = 0.1, ×100 at F = 0.6, ×1.5 from polarisation; ignition 3.2–9.5 keV ideal; neutron share 0.4–2.4%; ARTEMIS-anchored wall load 0.008–0.043 vs 1.45 MW/m² for D-T | Preprint; **no Rider-type cost of sustaining the tail** in the abstract [R abstract] |
| Spin polarisation, D-He3 power | PDM25 | D-He3 | P_fus up to > ×3 vs unpolarised under optimistic assumptions; MIF case net electric ~×10 | Preprint [R] |
| p-B11 channeling / hybrid / breakeven | Ochs & Fisch 2022–2025; Kolmes; Qin & Fisch 2026 (thresholdless IBW) | p-B11 | n_iτ_E lowered; ash must be pulled or stored in a separate region (OKF25) | Theory; lab tested the mirror variant: failed (LAB_RECORD) |
| Beam → IBW → protons | Liu et al. 2026 (ZJU + ENN) | p-B11 | Fully kinetic PIC: proton-beam-driven IBWs at proton harmonics. In the nonlinear stage an inverse cascade to lower k sends energy mainly to background protons [R abstract] | **Direct prior art for the lab's PIC + dispersion toolkit** |
| Hot-ion mode, p-B11 | Xie 2023 book; Li24 | p-B11 | With fusion heating only, T_i/T_e < 1.5 at T_i = 150 keV. Holding T_i/T_e = 4 needs ion-only heating of ~20× P_fus [R, Li24] | Kills ENN's T_i/T_e = 4 premise unless the ions are heated by something other than fusion power |
| Direct conversion | Barr & Moir 1983 (venetian blind, measured 48 ± 2%) [R]; Momota TWDEC for 14.7 MeV p: 70–80% projected, simulator experiments only [2H, FST 1999 abstracts]; Helion inductive recovery [Co]; Realta DEC demo Jul 2026 [2H, sweep] | D-He3, p-B11 | 14.7 MeV p is the classic TWDEC target | Only low-energy (keV) DEC demonstrated |
| Product-driven ICE | JT-60U: ICE from D-D 3He, **H (3 MeV p)** and T observed; ICE(H) attributed to bump-on-tail [2H, Ichimura NF 48 035012 (2008); Sato PFR 5 S2067 (2010); Sumida IAEA 2019] | D-D products | **The only experimental evidence that D-D products drive cyclotron waves**; no energy transfer measured | Experiment (emission only) |

### 2b. What is demonstrated in experiment
- **No channeling of fusion-product energy in any fuel.** Precedents: TFTR IBW-driven fast-ion losses (Darrow, Fisch, Herrmann), PLT D-He3 minority-heating proton measurements (Chrien & Strachan) [2H].
- Spin-polarisation survival in plasma: none measured. DIII-D experiment in construction [2H].
- Direct conversion: 48% in a small plasma DEC [R, Barr & Moir]. Nothing at MeV.
- Hot-ion mode: tokamak supershots/JT-60U T_i up to 45 keV with T_e 10.6 keV (NBI-driven, not fusion-driven) [R, W&H21 table: JT-60U E26939].

### 2c. Channeling the products of D-He3 and catalysed D-D: what is open
1. **Wave path from a 14.7 MeV proton to cold ions.** Birth gyroradius 0.11 m at 5 T [C]. The α is 0.055 m [C]. The proton's Ω is 2× the α's, so their harmonics interleave (PDC26). Nobody has computed a dispersion inventory with a 14.7 MeV proton ring/shell plus a 3.6 MeV α shell plus D and He3²⁺ (q/m: p 1, He3²⁺ 2/3, D 1/2 = α 1/2, T 1/3). The lab's solver does exactly this.
2. **Which species receives the energy.** D and He3 differ in q/m (1/2 vs 2/3), so a wave can target one. The lab's p-B11 failure was that the receiver ended up being electrons (B1). In D-He3 the open question is whether a launched or unstable wave can damp on D at a few hundred keV (FH94's "350 keV D" case) without Landau damping on 60 keV electrons. Electrons are hotter relative to the wave than in p-B11, so this is harder.
3. **Payoff window.** PDC26 finds channeling pays mainly for *access* to the self-heated branch. The cheapest kill is a 0-D check: with η_ch = 1, does the required τ_E drop below what the candidate machine can reach (FRC ms–tens of ms; dipole s; mirror 0.1 s)?
4. **Catalysed D-D products** (3 MeV p, 1 MeV T, 0.82 MeV He3, 2.45 MeV n). Published channeling: none found. **Selective triton expulsion** is the analogue of ash removal: the triton has q/m 1/3, unique in the plasma, so the D/α q/m collision that killed resonant ash removal for D fuels in the lab's S2b work does not apply to it. It is also worth more than the ash: Kesner04 shows ~7% of tritons fuse while slowing at 40 keV [R], which sets the 14 MeV neutron share.
5. **Spin-polarisation survival under channeling waves.** PDC26 assumes no depolarisation; the sweep (S4b) flagged this as untested.

---

## 3. Machines against requirements (question C)

Requirement at ignition: D-He3 n_iTτ_E ≈ 5e22 at 60–70 keV; cat-D-D ≈ 1e23 at ~50 keV (W&H21) [R]. At n_i ~ 2e20 this means **τ_E ≈ 4 s (D-He3) and 10 s (cat-D-D)**, and β ≳ 0.4 at 5 T for D-He3 at 60 keV [C]. High β is structurally needed, both for synchrotron and for power density.

| Concept | Best achieved (T_i keV; n_iTτ_E m⁻³ keV s) | Source | Fit for D-He3 / cat-D-D | Notes |
|---|---|---|---|---|
| Tokamak (conventional) | JT-60U 1996: T_i 45, T_e 10.6, n_iTτ* 5.1e20; JET D-T 2021–23 ~2e20 | [R, W&H21, W&H25 tables] | Poor: β ~ 0.1 brings excessive synchrotron [2H, ANS FST abstract]; Apollo D-He3 designs 1989–92 [2H] | Only machine that has demonstrated T_i in the D-He3 range |
| Spherical tokamak | ST40 2022: T_i 9.6, n_iTτ 6.3e18; MAST, NSTX ~5e18 | [R, W&H25] | Medium: β_T ~ 0.4; ENN p-B11 roadmap (R₀ 4 m, B₀ 6 T, T_i0 150 keV, I_p 30 MA, T_i/T_e = 4, Q > 10) [R, ENN24]; Li24 says T_i/T_e = 4 is inaccessible [R] | EHL-2 (R₀ 1.05 m, B₀ 3 T, T_i0 30 keV, T_i/T_e ≥ 2): construction 2026–27 [R ENN24; 2H FEC2025] |
| Stellarator | W7-X 2017: T_i 3.5, 6.2e19; LHD 2008: 5.2e19; 2025 W7-X long-pulse triple-product record (43 s) | [R, W&H25; sweep TOR-04] | Poor to medium: β ≲ 0.05; D-He3 helical design slides (β_N ~ 6) only [2H, Mitarai 2003] | Steady state helps the He-3 / T inventory loop |
| FRC, beam-driven (TAE) | C-2W 2021: T_i 3.5, n_iTτ 2.3e17; T_e ≈ 1 keV (2023); NBI-only formation (Norm, 2025) | [R, W&H25; R Roche 2025] | Medium: β ≈ 1, low B so little synchrotron; large-orbit ions native; **τ_E 1–5 ms** | Fuel option widening (He-3 deal) [Co] |
| FRC, pulsed compression (Helion) | Polaris ~13 keV, D-T measured | [Co] | Nic26: D-He3 needs τ > 30 ms at T_i 30 keV, 1–2 orders above observed FRC τ; realistic scaling never nets energy even at B_e = 50 T; collected energy ~ plasma energy ~1% of magnetic energy [R] | Most-funded D-He3 effort (> $1B) |
| FRC, RMF (PFRC) | Electrons > 200 eV | [2H] | Small, D-He3 propulsion niche | Thin community |
| Levitated dipole | LDX/RT-1: β_local ≳ 1 (hot electrons); no keV ions; Junior first plasma late 2024; Tahi target nTτ > 1e19 | [R Chisholm25; 2H APS abstract; Co] | Kesner04 He-cat-D-D design: T_i 41 keV, β_peak 3.1, τ_E 5.1 s, 610 MW, R_p 10.3 m [R]. Simpson 2026 D-T dipole plants need gyro-Bohm-better-than-LDX scaling [R] | Closest published match to He-cat-D-D; ~5 papers/yr |
| Centrifugal mirror | CMFX: T_i,avg 0.7, n_iTτ 1.9e17 (0-D inferred) | [R, CMFX25] | Open-field-line τ (lab: ~0.1 s bare mirror, B7) | Lab S2b: D/α q/m collision |
| Simple/tandem/HTS mirror | GDT 2018: 0.45, 3.0e15; GOL-3 2007: 2, 1.3e18; GAMMA-10 T_i ~10 (ICRF); WHAM 17 T, no T_i/τ published | [R W&H25; 2H sweep] | Fails τ for every non-D-T fuel (lab: open mirror at 0.03–0.10 s vs 75–280 s needed for p-B11; D-He3 needs ~4 s) | Lab's tested ground; plug results T-124/126/127 |
| MIF (MagLIF, Z-pinch) | MagLIF z3289 (2018): n_iTτ 1.1e21; FuZE 2022: T 2.4, 1.2e18 | [R, W&H25] | D-He3 MIF case only in PDM25 [R] | No product-channeling role (τ ≪ slowing-down) |

Synthesis for C: no non-tokamak concept has reached T_i > ~10 keV (company Polaris claim aside) or n_iTτ above 2.3e17 outside tokamaks, stellarators and MagLIF. The plausible D-He3 / He-cat-D-D homes on paper are **FRC (β ≈ 1, needs τ ×100)** and **dipole (β > 1, needs ion heating and transport at fusion T, never shown)**. Tokamaks have the confinement but the wrong β for synchrotron.

---

## 4. p-B11 outside open mirrors (question D)

| Limiter | Evidence | Source |
|---|---|---|
| Bremsstrahlung | P_br > P_c whenever T_e ≳ T_i/3 (old reactivity) | [R, W&H21 App. D] |
| Reactivity revision | +20% cross section +10% kinetic tail = +30%. Ignition "marginal" near T_i 300 keV, T_e solved at each T_i (150 keV reference), n_B/n_i 15%, **no He ash, no synchrotron** | [R, Put19] |
| Later reactivity work | Wang 2026: new fit with the 4.7 MeV resonance; "not precluded by bremsstrahlung" | [R abstract, arXiv:2601.00241] |
| Ash poisoning | If τ_α = τ_E, pressure rises and bremsstrahlung **dwarfs** fusion; remedy is a separate α storage region | [R, OKF25] |
| Synchrotron | ST/tokamak systems code: Q > 1 only with synchrotron neglected. At R_w = 0.9 three high-confinement cases fail; H = 20 needs R_w > 0.96 ("unrealistic"). He τ_p must be < τ_E | [R abstract, Cai22; 2H detail] |
| 0-D window | Exists only with T_e/T_i ≈ 0.4, R_w 0.95, B ≈ 10 T, β > 0.4, τ_E ≈ 50 s; disappears at R_w 0.99 in the T_e = T_i case. "Extremely narrow" | [R, Xie §4.1.2] |
| Hot-ion mode access | T_i/T_e < 1.5 at T_i 150 keV with fusion heating only | [R, Li24] |
| Breakeven, not ignition | n_iτ_E 1.2e21 m⁻³ s (12 s at 1e20) with thermal engines; ×10 lower with improvements; ash neglected | [R, OF23] |
| ICF | Breakeven needs areal density ~100× and pressure ~1000× current state of the art | [2H abstract, Ochs 2025, arXiv:2511.10885] |
| Experiment | Beam-target α only (LHD 2023) | [R, Mag23] |

**For "dead in general"**: radiation, ash and synchrotron each close the window alone unless removed by a separate assumption, and no machine has shown τ_E > ~1 s at β > 0.3. **Against**: with the 2019 and 2026 reactivity, high-β closed geometry (FRC or ST at β ~ 1, where the synchrotron problem shrinks), ash storage (OKF25) and channeling plus direct conversion (OF23), a 0-D Q > 1 plant exists on paper. **Verdict**: D21 closes open traps on helium selection and the receiver. The pumped plug fails the ignition requirement (75–280 s). Plant break-even has a lower bar (11.8 s, 1.4 s with all improvements). Other geometries require separate balances.

---

## 5. Crowding and the first calculation for this lab (question E)

Publication volume, last ~5 years (OpenAlex title/abstract search from 2021-12, noisy, order of magnitude only [C]): helium-3/deuterium fusion ~70; catalysed deuterium fusion ~30; proton-boron fusion plasma ~160; spin-polarised fusion fuel ~30; field-reversed configuration ~280; levitated dipole ~35; rotating mirror fusion ~30; "alpha channeling" hits (~390) are inflated by stemming. The true count is ~10–20/yr (sweep S3).

| # | Combination | Crowding (papers / players) | Most obvious open question with this toolkit | Cheapest kill calculation |
|---|---|---|---|---|
| **A** | D-He3 / He3-lean D-D in a closed high-β machine (FRC or dipole) + **channeling of 14.7 MeV p and 3.6 MeV α** | Very thin: PDC26 App. C, FH94, LiuIBW26 (p-B11 analogue). Princeton group only | Is there an unstable or launchable cyclotron-harmonic wave whose diffusion path runs from the 14.7 MeV proton (and α) to D or He3²⁺ at 100s of keV, with electron Landau damping at T_e 50–70 keV below the ion share? (disp_em with p + α shells + D/He3, then a falpha_semi-type slowing-down with diffusion) | 0-D: D-He3 + D-D side channels, η_ch = 1, P_br and P_sync per §1. If the required τ_E stays above 10× the machine's best (FRC ms, dipole s), kill. ~1 day |
| **B** | **He-catalysed D-D** (tritons removed, He3 recycled) in a dipole or FRC; wave-driven **selective triton expulsion** plus channeling | Very thin: Kesner04, Sheffield & Sawan 2008 (FST, ICRF tritium pumping proposed) [2H], Xie §4.2 | Can a wave at the triton harmonics (q/m = 1/3, no other species shares it) push 1 MeV tritons out across the field before they slow to D-T resonance energies, without moving D/He3? Sets the 14 MeV neutron share (Kesner: 7% of tritons burn) | Test-particle Monte Carlo of 1 MeV tritons slowing at 40 keV with a prescribed wave: fraction expelled vs fraction fused vs wave power, compared with the triton energy given up. Reuses the S3b kernel. ~2–3 days |
| **C** | Spin-polarised D-He3 + channeling (+ hot tail) | Thin but **fast-moving**: 4 Princeton preprints 2025–26 (PDM25, PDC26, ZD26, Parisi 2026 high-gain); DIII-D experiment funded | Do the channeling waves depolarise D/He3 (resonant spin-flip at Ω-harmonics)? And the Rider cost of keeping ZD26's hot tail | Depolarisation rate from the lab's wave spectra (Kulsrud86 formula) vs τ_E; and Rider-type power cost of an F = 0.1 tail vs its reactivity gain. ~1–2 days each |
| D | Audit: Helion D-He3 power balance | Done by Nic26 (negative); Lackner 2026 comment | Little left beyond Nic26 | — |
| E | p-B11 FRC / ST with channeling | Moderate: TAE, ENN, Fisch group, ~30/yr, ENN + ZJU already on beam-IBW PIC (LiuIBW26) | Lab's G6c power balance pointed at FRC τ_E | Already known to fail on τ_E unless ×10³ |
| F | Cat-D-D (tritium burned) | Thin, but the 38% neutron share makes it D-T-like in materials | — | Owner's no-breeding rule holds but the neutron load does not improve; low priority |

**Recommendation:** A and B are one programme. He-catalysed D-D is the fuel-supply-consistent form of D-He3, and its charged-product power (14.7 MeV p, 3 MeV p, 3.6 MeV α) is where channeling has the largest lever (ion share 0.2 → 1 on ~90% of the power) with almost no literature. Start with the 0-D kill (A), then the triton expulsion Monte Carlo (B). Run C only as a short side check.

---

## 6. Updates to `sweep/` entries (not edited; for the orchestrator)
- **XC-02:** catalysed D-D is 38× D-T in W&H21 but 13× in Xie Table 2.4. Add the He-3 numbers of §1b, and Kesner04's design values (P_br 70% of P_fus; n share 7.9%).
- **TOR-08:** TAE–Black Moon He-3 agreement (Aug 2026) [Co]; C-2W triple-product record 2.3e17 (2021) [R W&H25].
- **TOR-02:** add ENN EHL-2 targets and Li24's hot-ion-mode objection.
- **S3:** add prior art LiuIBW26 (beam → IBW → protons PIC in p-B11) and the D-He3 appendix of PDC26.
- **S4b:** add ZD26 (hot tail + polarisation, neutron-lean D-He3).
- **XC-06:** JT-60U ICE from D-D 3 MeV protons and tritons is experimental precedent for product-driven cyclotron waves.
- **XC-01:** Mag23, the first p-B11 in magnetic confinement (beam-target, LHD).
