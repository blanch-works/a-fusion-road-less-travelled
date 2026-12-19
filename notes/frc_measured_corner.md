# T-138: the corner in which FRC confinement has been measured, and the reactor shell beside it

Compiled 2026-12-09 from papers on file only (no web, no simulation). Prediction filed first: `notes/t138_prediction.md`.
Extended the same day from the papers the user obtained: LSX (Hoffman and Slough 1993, Slough 1992, Slough 1995),
TRX-2 (Carlson 1987), FRX-B (Tuszewski and Linford 1982); Tuszewski 1988's tables were checked and add no row.
Data with a source and locator for every number: `findings/frc_measured_corner.json`.
`scripts/frc_measured_corner.py --check` recomputes every derived value; `--md` rebuilds the two generated blocks below.
Tests: `tests/test_frc_measured_corner.py`.

Definitions are the prediction file's: rho_i = sqrt(T_i m_i)/(e B_e) in the external field (no factor 2),
drift = rho_i/L_n, beta_e,s = n_s T_e/(B_e^2/2 mu0), tau_sonic = l_s/(2 c_s) with c_s = sqrt((T_e + T_i)/m_i).
Where a source quotes L_n/rho_i with its own gyroradius the quoted ratio is used and the definition noted in the JSON
(FRX-C and the Steinhauer compendium use the same definition as here; Chrien's LSM ratio agrees with a_n divided by
this rho_i: 3.3 to 3.6 against the quoted 3 to 4). Hoffman and Slough 1993 print the same gyroradius,
rho_i[cm] = 0.46 T_i^(1/2)[keV]/B[T]; Carlson 1987 uses the same v_i = (T_i/m_i)^(1/2) but does not name the field,
so his TRX-2 drift parameter is carried both as written and at 0.6 times (if his field is B_s = 0.6 B_e).

## Main table (generated)

<!-- TABLE START -->
| Machine, regime | B_e (T) | T_i (eV) | T_e (eV) | T_e/T_i | r_s (m) | l_s (m) | s (source def.) | rho_i (mm) | L_n/rho_i | rho_i/L_n | beta_e,s | tau_N (us) | tau_E (us) | tau_sonic (us) | tau_N/tau_sonic |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| FRX-B, 17 mTorr | 0.65 | 200 | 110 | 0.55 d | 0.05 | not on file | not on file | 3.14 d | not on file | not on file | 0.193 to 0.259 d | 39 | not on file | not on file | not on file |
| FRX-C, 5 mTorr | 0.8 | 625 | 175 | 0.28 d | 0.09 | 1.3 | not on file | 4.51 d | 4 to 5 | 0.2 to 0.25 d | 0.11 to 0.148 d | 42 to 92 | 35 | 3.32 d | 12.7 to 27.7 d |
| FRX-C, 20 mTorr | 0.7 | 150 | 100 | 0.667 d | 0.1 | 1.5 | not on file | 2.53 d | 4 to 5 | 0.2 to 0.25 d | 0.216 to 0.29 d | 129 to 179 | 80 | 6.85 d | 18.8 to 26.1 d |
| FRX-C/LSM, 3 mTorr best | 0.42 to 0.46 | 316 d | 140 | 0.443 d | 0.145 to 0.163 | 1.8 | 1.2 to 1.4 | 5.58 to 6.12 d | 3 to 4 | 0.25 to 0.333 d | 0.111 to 0.176 d | 250 | 100 | 6.09 d | 41.1 d |
| FRX-C/LSM, compression | 1.8 | 1500 | 400 | 0.267 d | not on file | not on file | not on file | 3.11 d | not on file | not on file | not on file | 33 to 140 | 30 | not on file | not on file |
| TRX (TRX-2), high s, H | not on file | 100 | not on file | not on file | not on file | not on file | 2 to 6 | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| TRX-2, Carlson 1987, 10-15 mTorr D | 0.6 to 1 | 150 to 400 | 100 i | 0.25 to 0.667 d | 0.04 to 0.06 | 0.4 to 0.8 | not on file | 1.77 to 4.81 d | 1.67 to 2 d | 0.5 to 0.6 | 0.0725 to 0.403 d | 40 to 120 d | not on file | 1.29 to 3.66 d | 10.9 to 92.9 d |
| Elongated FRCs (compendium), all, as summarised | not on file | not on file | not on file | 0.5 | not on file | not on file | 1 to 2 | not on file | 2 to 4 | 0.25 to 0.5 d | not on file | not on file | not on file | not on file | not on file |
| FRX (FRX-B, FRX-C), compendium figs | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | 50 to 150 f | not on file | not on file | not on file |
| FRX-C/LSM, compendium figs | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | 40 to 280 f | not on file | not on file | not on file |
| TRX (TRX-1, TRX-2), compendium figs | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| Japanese machines (group), compendium figs | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| LSX, compendium figs | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | 160 to 650 f | not on file | not on file | not on file |
| LSX, Z-PI 0.7 mTorr, hot | 0.76 | 1000 d | 500 | 0.5 d | 0.143 | 1.35 | 1.17 | 6.01 d | not on file | not on file | 0.165 to 0.221 d | 85 to 140 | 52 to 74 | 2.52 d | 33.8 to 55.6 d |
| LSX, Z-PI 2.5 mTorr, s~2 | 0.75 | 650 d | 300 | 0.462 d | 0.15 | 1.5 | 1.64 | 4.91 d | not on file | not on file | 0.158 to 0.212 d | 190 to 290 | 85 to 110 | 3.51 d | 54 to 82.5 d |
| LSX, Z-PI 5 mTorr | 0.57 | 255 d | 175 | 0.686 d | 0.14 | 2.6 | 1.72 | 4.05 d | not on file | not on file | 0.205 to 0.276 d | 280 | 155 | 9.06 d | 30.9 d |
| LSX, Theta-PI 8 mTorr, s 4.7 | 0.41 | 150 d | 130 i | 0.867 d | 0.24 | 3.8 | 4.69 | 4.32 d | not on file | not on file | 0.213 to 0.286 d | 685 | 345 | 16.4 d | 41.8 d |
| LSX, asymmetric, s up to 8 | not on file | not on file | not on file | not on file | not on file | not on file | 5 to 8 | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| Translation-trapping FRCs (group), compendium figs | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| FRX-L, high density | not on file | not on file | not on file | not on file | 0.015 to 0.025 | 0.21 to 0.5 d | not on file | not on file | not on file | not on file | not on file | not on file | not on file | 0.573 to 2.55 d | not on file |
| FIX, translated | not on file | not on file | not on file | not on file | 0.15 to 0.2 | 2.1 to 6 d | not on file | not on file | not on file | not on file | not on file | 265 to 290 f | not on file | 8.76 to 30.6 d | 8.65 to 33.1 d |
| NUCTE-III, theta pinch | not on file | not on file | not on file | not on file | 0.05 to 0.07 | 0.5 to 1.4 d | not on file | not on file | not on file | not on file | not on file | 35 to 50 f | not on file | 2.08 to 7.15 d | 4.89 to 24 d |
| TCS, TCS-U, RMF | not on file | not on file | not on file | not on file | 0.35 to 0.37 | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| C-2, FRC only 2008 | not on file | not on file | not on file | not on file | not on file | 3 | not on file | not on file | not on file | not on file | not on file | 350 to 400 f | 190 f | 6.85 to 8.19 d | 42.7 to 58.4 d |
| C-2, HPF (HPF14) | 0.05 to 0.14 | 300 to 600 | 80 to 130 | 0.147 to 0.222 d | 0.35 to 0.45 | 3 | 1 | 17.9 to 70.8 d | 1.67 to 5 d | 0.2 to 0.6 d | 0.0262 to 0.0725 d | 1850 to 2150 f | 760 to 840 f | 8.02 to 11.1 d | 166 to 268 d |
| C-2U, 10 MW NBI | 0.1 | not on file | 95 to 130 f | not on file | 0.35 | 3 | not on file | not on file | not on file | not on file | not on file | more than 10 times the conventional FRC scaling (no number given) | not on file | not on file | not on file |
| C-2W, 2019-2021 | 0.1 to 0.3 | not on file | 200 to 300 | not on file | 0.4 to 0.45 | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| C-2W, best 2024 | 0.1 to 0.13 | not on file | 750 to 1000 | not on file | 0.45 to 0.5 | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file |
| C-2 (simulation input), simulation input | not on file | not on file | not on file | not on file | not on file | not on file | not on file | not on file | 9.73 d | 0.103 d | not on file | not on file | not on file | not on file | not on file |

Reactor shell rows (T-137 model, `findings/screen_closed_line_heirs.json`, B1_thin_shell); Delta is the shell thickness. The rho_i/Delta column is rho_i0/Delta, rho_i0 the gyroradius in the vacuum field: it compares with the measured rho_i/delta_n only for an FRC-like profile cut at the separatrix (there rho_i/delta_n = 0.94 rho_i0/Delta), and it is not the local drift rho_i/L_n = 2 rho_i0 (du/dx)/(1 - u^2), u = B/B_v, in which the thresholds are stated; on T-137's linear ramp that is 2.5 to 8.7 times rho_i0/Delta and of order 1 at the edge (lab record R121; `notes/council13_round1_verdict.md` points 2 and 8):

| Shell | B (T) | T_i (keV) | T_e (keV) | T_e/T_i | rho_i (mm) | Delta (mm) | rho_i/Delta | Delta/rho_i | mean beta (model) | mean beta_e (n_e T_e, B) |
|---|---|---|---|---|---|---|---|---|---|---|
| a 1 m, 5 T, k 3.5 | 5 | 61.1 | 60.3 | 0.987 d | 7.14 d | 70.8 | 0.101 d | 9.92 d | 0.868 | 0.433 d |
| a 1 m, 5 T, proton | 5 | 59.9 | 58.6 | 0.979 d | 7.07 d | 222 | 0.0318 d | 31.5 d | 0.636 | 0.32 d |
| a 3 m, 5.38 T, proton | 5.38 | 61.2 | 60.4 | 0.988 d | 6.64 d | 207 | 0.0321 d | 31.1 d | 0.871 | 0.434 d |

Marks: d = derived (formula and inputs in the JSON), f = read from a figure, a = assumed (stated in the JSON), i = T_e not measured in that regime (inferred by the authors or carried over from other discharges). Ranges are kept as ranges.
<!-- TABLE END -->

Rows that carry only compendium figure values (Steinhauer 2011 Figs. 15 and 16: tau_sonic as the author computed it,
tau_par, chi_N,s) show "not on file" in most columns; those figure values are in the JSON and listed below.

| Group (Steinhauer 2011 figs.) | author's tau_sonic (us) | tau_par end loss (us) | chi_N,s (m^2/s) | measured tau_N (us), Binderbauer 2015 Fig. 28 |
|---|---|---|---|---|
| FRX | 2.2 to 5.3 | 3.7 to 7.9 | 2.7 to 8.7 | FRX-C 50 to 150 |
| LSM | 3.4 to 6.9 | 5.0 to 17 | 5.3 to 11.3 | 40 to 280 |
| TRX | 0.54 to 3.0 | 2.6 to 10.8 | 1.7 to 6.2 | not on file |
| Japan | 1.9 to 3.4 | 4.2 to 17.6 | 1.75 to 6.9 | NUCTE about 40 |
| LSX | 1.6 to 12.4 | 9 to 40 | 2.5 to 17.9 | 160 to 650 |
| translation | 0.84 to 30 | 3.6 to 83 | 3.0 to 26.6 | FIX 265 to 290 |
| FRX-L | 0.31 to 0.60 | 0.64 to 1.6 | 1.8 to 4.7 | not on file |

All figure readings (marked f in the JSON) are from rendered pages, with a log-axis pixel mapping; expect 10 percent.

## Deciding numbers (generated)

<!-- NUMBERS START -->
- Drift parameter rho_i/L_n over measured rows with a gradient length: lowest 0.2 (FRX-C_5mTorr), highest 0.6 (TRX-2_Carlson).
- Drift parameter, TRX-2_Carlson, if the source's gyroradius is in the separatrix field: 0.3 to 0.36.
- T_e/T_i over measured rows: lowest 0.147 (C-2_HPF), highest 0.867 (LSX_Theta_8mTorr).
- T_e/T_i over measured rows whose T_e was measured in that regime (not inferred or carried over): highest 0.686 (LSX_Z_5mTorr).
- Alternative T_e/T_i reading (second or third source for the same regime): highest 1 (FRX-C_20mTorr).
- L_n/rho_i over measured rows: largest 5 (FRX-C_5mTorr).
- Highest T_e in a measured row with T_e/T_i reaching 0.6 or more: 175 eV (LSX_Z_5mTorr, T_e/T_i 0.686).
- s as the sources define it: highest 8 (LSX_high_s_asym).
- tau_N/tau_sonic, FRX-C_5mTorr: 12.7 to 27.7.
- tau_N/tau_sonic, FRX-C_20mTorr: 18.8 to 26.1.
- tau_N/tau_sonic, FRX-C/LSM_3mTorr: 41.1.
- tau_N/tau_sonic, TRX-2_Carlson: 10.9 to 92.9.
- tau_N/tau_sonic, LSX_Z_0.7mTorr: 33.8 to 55.6.
- tau_N/tau_sonic, LSX_Z_2.5mTorr: 54 to 82.5.
- tau_N/tau_sonic, LSX_Z_5mTorr: 30.9.
- tau_N/tau_sonic, LSX_Theta_8mTorr: 41.8.
- tau_N/tau_sonic, FIX: 8.65 to 33.1.
- tau_N/tau_sonic, NUCTE-III: 4.89 to 24.
- tau_N/tau_sonic, C-2_FRC_only: 42.7 to 58.4.
- tau_N/tau_sonic, C-2_HPF: 166 to 268.
- tau_N/tau_sonic, C-2_HPF, HPF12: 135 to 212.
- tau_N/tau_sonic, C-2_HPF, alternative length: 250 to 536.
- beta_e at the separatrix, FRX-B_17mTorr (theta-pinch): 0.193 to 0.259.
- beta_e at the separatrix, FRX-C_5mTorr (theta-pinch): 0.11 to 0.148.
- beta_e at the separatrix, FRX-C_20mTorr (theta-pinch): 0.216 to 0.29.
- beta_e at the separatrix, FRX-C_20mTorr, alternative reading: 0.27 to 0.362.
- beta_e at the separatrix, FRX-C/LSM_3mTorr (theta-pinch): 0.111 to 0.176.
- beta_e at the separatrix, TRX-2_Carlson (theta-pinch): 0.0725 to 0.403.
- beta_e at the separatrix, TRX-2_Carlson, alternative reading: 0.128 to 0.256.
- beta_e at the separatrix, LSX_Z_0.7mTorr (theta-pinch): 0.165 to 0.221.
- beta_e at the separatrix, LSX_Z_2.5mTorr (theta-pinch): 0.158 to 0.212.
- beta_e at the separatrix, LSX_Z_5mTorr (theta-pinch): 0.205 to 0.276.
- beta_e at the separatrix, LSX_Theta_8mTorr (theta-pinch): 0.213 to 0.286.
- beta_e at the separatrix, C-2_HPF (collision-merging of two theta-pinch-formed CTs): 0.0262 to 0.0725.
- Shell shell_a1_5T_k3.5: rho_i0/Delta 0.101 (not the local drift, R121), lowest measured / shell = 1.98; T_e/T_i 0.987, shell / highest measured = 1.14 (/ highest with measured T_e 0.686: 1.44; / alternative 1: 0.987).
- Shell shell_a1_5T_proton: rho_i0/Delta 0.0318 (not the local drift, R121), lowest measured / shell = 6.29; T_e/T_i 0.979, shell / highest measured = 1.13 (/ highest with measured T_e 0.686: 1.43; / alternative 1: 0.979).
- Shell shell_a3_5.38T_proton: rho_i0/Delta 0.0321 (not the local drift, R121), lowest measured / shell = 6.23; T_e/T_i 0.988, shell / highest measured = 1.14 (/ highest with measured T_e 0.686: 1.44; / alternative 1: 0.988).
<!-- NUMBERS END -->

## Scoring of the predictions

**P1, drift 0.2 to 2 in every row with a gradient length: HIT, at the floor.** Every measured row with a gradient
length lies in 0.2 to 0.6: FRX-C 0.20 to 0.25 (Siemon 1985 w = 4 to 5), LSM 0.25 to 0.33 (Chrien 1990 w = 3 to 4),
the elongated-FRC compendium 0.25 to 0.5 (Steinhauer 2011 L_n/rho_i0 = 2 to 4), C-2 HPF 0.2 to 0.6 (Schmitz 2016
rho* = 0.1 times R/L_n = 2 to 6), TRX-2 0.5 to 0.6 (Carlson 1987, the single TRX-2 measurement, his ref. 32; 0.30 to
0.36 if his gyroradius is in the separatrix field). FRX-C sits exactly on the lower bound. LSX adds no gradient length:
Slough 1995's edge width w about 3 is "inferred from previous experiments". The only row below 0.2 is the Lau 2019
gyrokinetic input for C-2 (0.10 at R = 53 cm, deep in the SOL), which is a simulation input, not a measurement.
The authors' own drift parameter V*/c_s is 0.6 to 0.8 at the separatrix (Steinhauer 2011), kept apart.

**P2, T_e/T_i at most 0.6 everywhere (best C-2W may reach 1): MISS, by more than first scored.** With a T_e measured
in the regime: LSX 5 mTorr 175/255 = 0.69 (Hoffman and Slough 1993 Table I), FRX-C 20 mTorr 100/150 = 0.67 (Siemon
1985, Thomson), and Slough 1992 condition 2 at 2 to 3 mTorr 265/370 = 0.72 (second source for the LSX s about 2
regime). With T_e inferred or calculated: LSX 8 mTorr 130/150 = 0.87 (authors' T_e inferred from their Fig. 5),
Slough 1995 s = 4.7 135/145 = 0.93 (2-D calculation), Slough 1992 condition 1 "T_e ~ T_i = 150 eV" (s = 4.1), and
Hoffman and Slough state that "ion and electron temperatures are nearly equal for the high s cases" (PDF p.11).
TRX-2 reaches 0.67 at the cold-ion end with T_e not measured on those discharges. Rows that obey the bound: LSX
0.7 mTorr 0.50 (T_e 500 eV), LSX 2.5 mTorr 0.46, FRX-B 0.55 (0.35 in Tuszewski and Linford, estimated T_e), FRX-C 5
mTorr 0.28, LSM 3 mTorr 0.44, LSM compression 0.27, compendium "T_i about 2 T_e", C-2 HPF 0.15 to 0.22. C-2U and
C-2W cannot be scored: no thermal T_i is on file (the pressure-balance T_tot includes fast ions).

**P3, s at most 4 everywhere except LSX (at most 8): MISS on TRX; the LSX half HITS, at the bound.** TRX operated at
s = 2 to 6 in hydrogen with measured flux lifetimes of 40 to 110 us that showed no clear dependence on s (Siemon
1988, PDF p.4 and p.7); well-formed only up to s about 4, so the miss rests on FRCs the authors would not call
well-formed. LSX: symmetric, good-flux-surface FRCs up to s = 4 and occasionally about 5 (Hoffman and Slough 1993,
Table I highest 4.69; Slough 1995 4.7); asymmetric FRCs with poor flux surfaces up to s = 8, lifetimes about 100 us
(Hoffman and Slough PDF p.3), tilt-stable at s as large as 8 with a marginal formation technique and fills up to 20
mTorr (Slough 1992 PDF p.4). No LSX s above 8 is on file, so LSX meets the ceiling exactly, and only with poorly
formed FRCs. Everything else is s = 1 to 2.2.

**P4, tau_N/tau_sonic between 5 and 200: MISS at the top, on C-2 HPF14; LSX and TRX-2 now testable and inside.** C-2
HPF14: with l_s = 3 m (Binderbauer 2015 text, Guo 2015), T_i 300 to 600 eV and T_e 80 to 130 eV, tau_sonic is 8.0 to
11.1 us and tau_N = 2.0 ms gives 166 to 268; the shorter 2 Z_s = 1.5 to 2 m from Binderbauer 2015 Fig. 20 gives 250
to 540; HPF12 gives 135 to 212. New rows: LSX 0.7 mTorr 34 to 56, 2.5 mTorr 54 to 83, 5 mTorr 31, 8 mTorr 42 (all
from Table I with T_i = T_tot - T_e); TRX-2 11 to 93 (tau_N from Carlson's "similar to TRX-1" tau_N/r_s = 10 to 20
us/cm, not a TRX-2 inventory measurement). The rest: FRX-C 5 mTorr 13 to 28, FRX-C 20 mTorr 19 to 26, LSM 41, C-2
FRC-only 43 to 58, FIX 8.6 to 33; NUCTE-III 4.9 to 24 touches the lower bound only at the corner of its box;
deuterium is assumed for FIX and NUCTE-III.

**P5, beta_e,s at most 0.3 in theta-pinch-formed machines: HIT on the primary numbers, marginal.** FRX-C 20 mTorr
0.22 to 0.29, FRX-C 5 mTorr 0.11 to 0.15, FRX-B 0.19 to 0.26, LSM 0.11 to 0.18, LSX 0.16 to 0.29 (8 mTorr 0.21 to
0.29 with the inferred T_e; FRX-C density ratios assumed for FRX-B and LSX). Every one uses the core T_e, which
overstates the separatrix value. TRX-2's box, 0.07 to 0.40, crosses 0.3 only at the corner of highest density
(6e21 m^-3) with lowest field (0.6 T), which pressure balance excludes: <beta> about 0.9 there needs T_e + T_i about
134 eV, below the 250 eV floor of the box. Carlson's own separatrix approximation (B_s = 0.6 B_e, so beta_s = 0.64
in B_e) gives beta_e,s = 0.64 T_e/(T_e + T_i) = 0.13 to 0.26. Under the Rej and Tuszewski T_e = T_i reading, FRX-C
20 mTorr reaches 0.27 to 0.36 and crosses 0.3. C-2 HPF, from the measured profile at the separatrix, is 0.03 to 0.07.

**P6, shell drift at least 2 times below the lowest measured AND shell T_e/T_i at least 1.5 times above the highest
measured: MISS, by more on the T_e/T_i half.** Drift half, unchanged: the lowest measured drift is still 0.20 (FRX-C;
TRX-2 is 0.5 to 0.6, or 0.30 to 0.36); the k = 3.5 shell is 0.101, a factor 1.98; the proton-sized shells are 0.032,
a factor 6.2 to 6.3, which passes. These shell figures are rho_i0/Delta and compare with the measured
rho_i/delta_n only for an FRC-like profile cut at the separatrix (there rho_i/delta_n = 0.94 rho_i0/Delta); the drift
of the kernel and of the theory is the local rho_i/L_n = 2 rho_i0 (du/dx)/(1 - u^2), u = B/B_v, which on T-137's
linear ramp is 2.5 to 8.7 times rho_i0/Delta and of order 1 at the edge (`notes/council13_round1_verdict.md`,
points 2 and 8). T_e/T_i half: the shells are 0.979 to 0.988. Against the highest row with a
measured T_e (LSX 5 mTorr, 0.686) the factor is 1.43 to 1.44 (it was 1.47 to 1.48 against FRX-C's 0.667); against
the highest row overall (LSX 8 mTorr, 0.867 with the inferred T_e) it is 1.13 to 1.14; against Slough 1995's 0.93,
Slough 1992's "T_e ~ T_i" and the FRX-C T_e = T_i reading it is 0.98 to 1.06. The T_e/T_i condition fails for every
shell row on every reading. In plain terms: LSX at s about 4 to 5 already ran with T_e close to T_i and showed the
anomalous laws (flux diffusivity 5 to 8 m^2/s against a classical 0.5), but cold (T_e 130 to 150 eV), and with no
gradient length on file; no filed machine has a measured drift parameter below 0.2 together with T_e near T_i.

## Anything on confinement with T_e near T_i, or with L_n above 5 rho_i

- T_e near T_i, now measured on LSX: the high-s ringing-theta FRCs (8 mTorr row with Slough 1995 s = 4.7 and Slough
  1992 condition 1: T_tot 280 eV, T_e 130 to 150 eV, T_e/T_i 0.87 to about 1) had LSX's best confinement: tau_N 685 to 800 us, tau_E 300 to 345
  us, tau_phi 450 to 535 us, tau_N/tau_sonic 42. Hoffman and Slough 1993 find the resistivity "completely anomalous",
  with little or no T_e dependence (flux diffusivity 5 to 8 m^2/s against a classical 0.5 m^2/s at 150 eV), and fit
  all LSX and TRX lifetimes with r_s/sqrt(rho_i) laws (next section). So an anomalous FRC law has been measured at
  T_e near T_i, but cold, collisional and at x_s 0.4 to 0.55, not with hot electrons.
- Highest T_e with T_e/T_i at 0.6 or more: 175 eV (LSX 5 mTorr, 0.69, measured; tau_N 280 us, tau_E 155 us); on the
  second-source reading, 265 eV at 0.72 (Slough 1992 condition 2, tau_N 0.20 ms, tau_E 0.10 ms). Hot electrons
  with T_e below T_i: LSX 0.7 mTorr T_e 500 eV at 0.5 (tau_N 85 to 140 us, tau_N/tau_sonic 34 to 56), and the LSX
  low-fill endpoint T_e 0.6 keV with T_i 1.5 keV (Slough 1992, 0.6 mTorr). FRX-C 20 mTorr (100/150 eV; T_e = T_i in
  Rej and Tuszewski) remains the cold collisional case it was. C-2W reaches T_e of 0.5 to 1 keV but its thermal T_i
  is not on file.
- L_n above 5 rho_i at the separatrix: no measured case on file. The widest are FRX-C (L_n = 4 to 5 rho_i) and the
  low-gradient end of C-2 HPF (R/L_n = 2 gives L_n = 5 rho_i with rho* = 0.1). TRX-2 is the narrowest measured,
  L_n = 1.7 to 2 rho_i, and it is where Carlson found no lower-hybrid-drift fluctuations above 1e-4. The only wider
  case is the Lau 2019 simulation input, 9.7 rho_i at R = 53 cm in the SOL. Schmitz 2016 shows that in C-2 the
  ion-scale fluctuation level near and outside the separatrix rises only above a critical gradient (R/L_n about 3.5
  just inside, 3.8 to 4 in the SOL).

## LSX empirical laws as printed, and T-137's second-hand forms

Printed in Hoffman and Slough 1993 (deuterium, symmetric FRCs, s up to about 4 to 5, T_i 0.1 to 1.5 keV; "not known
whether the moderate s empirical scaling will extend to higher s", PDF p.12):

- rho_i[cm] = 0.46 T_i^(1/2)[keV]/B[T] = 0.5/n^(1/2)[1e15 cm^-3] (PDF p.11): the prediction-file gyroradius; the
  second form assumes high-beta pressure balance with T_e = T_i.
- tau_phi[s] = 0.02 x_s^(1/2) n^0.53[1e15 cm^-3] r_s^2.14[m] (PDF p.11); equivalently tau_phi[ms] = 9 x_s^0.5
  (r_s[m]/sqrt(rho_i[cm]))^2.14 (PDF p.9, Fig. 6).
- (eta/mu0)[m^2/s] = 3/(x_s^(1/2) n^0.53[1e15 cm^-3] r_s^0.14[m]) (PDF p.12): flux diffusivity, completely
  anomalous, 5 (high density) to 8 m^2/s (low density); tau_N about tau_phi, implying uniform resistivity.
- Fits without printed coefficients: LSX alone tau_phi ~ (r_s/sqrt rho_i)^2.77, tau_N ^3.17, tau_E ^2.70 (TRX 2.80,
  3.32, 2.98; Figs. 5, 7, 9); all devices tau_N/(2 r_s/r_c) ~ (r_s/4 sqrt rho_i)^2.11 (Fig. 8) and
  tau_E/(2 r_s/r_c)^(3/4) ~ (r_s/sqrt rho_i)^1.97 (Fig. 10); Table III regression tau_phi ~ x_s^0.52 r_s^2.19/rho_i^1.23,
  tau_E ~ x_s^0.43 r_s^2.16/rho_i^1.48, tau_N ~ x_s^0.64 r_s^2.32/rho_i^1.62. Read from the drawn lines: Fig. 8 about
  0.010 ms, Fig. 10 about 0.005 ms (+- 15 percent).
- Slough 1995 Eq. 2: tau_N = (1/8 D_s)(r_s^3/(<beta> r_c))(1 + w/2s), D_s = eta/mu0 falling as s^(-1/2), about 2 m^2/s
  at large s; w about 3 from previous experiments. Slough 1992: tau_N ~ s^1.4 on LSX.

T-137's forms, checked against the print:

- tau_E[s] = 1.3e-5 r_s^2/rho_i0^1.35: NOT printed. No tau_E coefficient is printed anywhere. 1.35 is half the LSX-only
  Fig. 9 exponent, but that fit is (r_s/sqrt rho_i)^2.70, i.e. r_s^2.70; the all-device fits are r_s^1.97 rho_i^-0.985
  (Fig. 10) and r_s^2.16 rho_i^-1.48 (Table III). At the LSX 5 to 6 mTorr row the Fig. 10 form gives about 0.23 ms
  against 245 us measured, the T-137 form 0.48 ms with T-137's sqrt 2 gyroradius and 0.77 ms with this file's. At
  r_s = 1 m, rho_i = 7 mm: Fig. 10 form about 4 ms, T-137 form about 6.4 ms.
- D_perp = 12.5 rho_ie[cm] m^2/s: NOT printed. The printed coefficient is the flux diffusivity above; with
  rho_i = 0.5/n^(1/2) it is about 6.25 rho_i^1.06/(x_s^(1/2) r_s^0.14), which is 12.5 rho_i[cm] only at x_s = 0.25 with
  r_s^0.14 dropped. The paper's rho_i is the ion gyroradius at T_i without sqrt 2; T-137 used sqrt(2T/m) at T_e.

## Carlson 1987: the TRX-2 fluctuation bound

- Measured: n_e~/n_s below 1e-4 at every k from 30 to 240 cm^-1 and f from 10 to 300 MHz for a narrow spectrum
  (4 times lower if xi_eff = 4); (0.3 to 1)e-3 for a broad spectrum; per discharge set 3e-5 to 3e-3 (Table II:
  T_e + T_i 200 to 500 eV, B_e 6 to 10 kG, <n> 2.5 to 9.5e15 cm^-3, -2 to +2 cm about the separatrix). PDF p.2
  summary, PDF p.10 text and Table II, PDF p.11 Fig. 5.
- Predicted for TRX-2 (PDF p.6): k_m 90 to 240 cm^-1, f_m 50 to 220 MHz (saturated peak 50 to 150 cm^-1, 25 to 110
  MHz); saturated level 9e-3 to 2e-2 by mode coupling (Eq. 15), 4e-4 to 2e-2 by ion trapping (Eq. 16).
- Level needed for the observed particle loss: 6e-3 to 2e-2 (Eq. 17, with tau_N/r_s = 10 to 20 us/cm, v_d = 3 to 11
  cm/us).
- Carlson's reasons (PDF pp.11 to 13): the bound is at least two orders below mode-coupling saturation and below the
  transport level, so "LHD is actually stabilized rather than simply saturated" and another anomalous loss must be
  active. Stabilization candidates: electron collisional damping, judged most likely (nu_e/nu_ec 0.13 to 2.7, higher
  if T_e drops at the separatrix); temperature gradients (eta_i above 1.6); finite length (l_s 40 to 80 cm against
  l_cr 3 to 30 cm, probably not); coupling to another mode. Alternative loss mechanisms at T_e/T_i = 0.3 to 0.7:
  universal drift (stable for beta above 0.15), ion-cyclotron electrostatic drift, drift dissipative electromagnetic
  mode (beta above 0.05), Hsiao-Miley orbit loss. Reactor remark (PDF p.12): delta_n about 0.02 r_s and v_d/v_i about
  0.3 for rho_i = 0.5 cm, r_s = 80 cm.

## Reactor shell rows: what is a model assumption

From T-137 (`findings/screen_closed_line_heirs.json`, B1_thin_shell; `scripts/screen_closed_line_heirs.py`,
docstring lines 29 to 37):

- Assumptions (layout choices): a, B (5 T, or B_wall = 5.38 T at a = 3 m), the linear field rise over the shell
  Delta = r_1^2/a, and the sizing rule: k = 3.5 (Delta = 7 T-137 gyroradii) or proton sizing (r_1^2 = 2 a rho_p for the
  14.7 MeV proton, Delta = 2 rho_p).
- Model outputs: T_i (optimised for the least required tau_E at gain 3.33), T_e (0-D electron power balance with no
  anomalous electron loss; this is why T_e/T_i is about 0.98), n_e, the required tau_E.
- Convention: deuteron ions; T-137's own gyroradius is sqrt(2 T/m) m/(eB), sqrt 2 larger than the prediction
  definition. The digest's "7 rho_i" for the k = 3.5 shell is 9.9 rho_i in this file's definition, and the drift
  0.03 to 0.14 quoted there becomes 0.032 to 0.101.
- beta_e at the separatrix: not defined by the model, which has no density or temperature profile across the
  shell. The table gives the mean n_e T_e referred to the external field (0.32 to 0.43) and the model's mean total
  beta (0.64 to 0.87) instead.

## Not on file

- LSX: any density gradient length or edge width (Slough 1995's w about 3 is from earlier machines); B_e, T and n for
  the asymmetric s up to 8 FRCs; printed coefficients for the tau_N and tau_E fits (Figs. 8 and 10 give slopes; the
  coefficients quoted here are read from the drawn lines); whether Hoffman's n_e is peak or average.
- TRX: B_e, T_e and tau_N for the high-s hydrogen series; every TRX-1 parameter; a T_e measured on the Carlson
  discharges (100 eV carried over from earlier shots); a TRX-2 tau_N other than Carlson's TRX-1-like tau_N/r_s.
- Tuszewski 1988 review: Table II gives coil size, maximum field, fill and configuration lifetime per device but no
  temperature or density, so it adds no row; Tables VII and VIII are scaling-law exponents.
- FRX-B at 9, 29 and 41 mTorr: Tuszewski and Linford give T_i, an estimated T_e and model tau, but no field or radius
  measured with them; not added as rows.
- FIX and NUCTE-III: B_e, T_i and T_e separately, ion species (deuterium assumed), separatrix length (derived from
  the Table II elongation).
- FRX-B: separatrix length, ion species, the density ratio n_s/n_M (taken from FRX-C).
- FRX-C: s (only the general "s about 1 to 2" statements); the fill pressure at which w = 4 to 5 was measured.
- C-2U and C-2W: thermal T_i (only T_tot from pressure balance, which includes fast ions), tau_N as a number, L_n.
- TCS and TCS-U: B_e, confinement times; Hoffman and Guo 2006 is an RMF resistivity paper.
- Fluctuation levels for every pre-C-2 machine; ion-ion collision times as numbers (only qualitative
  collisionality statements: TRX "relatively collisional", LSM "similar to FRX-C 5 mTorr", C-2 ion mean free path
  far above the FRC size, LSM compression equipartition time above 20 us).
- Steinhauer's c_s convention for his tau_sonic figure.

## Where sources disagree

- FRX-C 20 mTorr: T_e/T_i 0.67 (Siemon 1985) against T_e = T_i (Rej and Tuszewski 1982); tau_N 154 +- 25 us against
  187 us; tau_phi 180 against 155 us (calculated, k_n = 4).
- FRX-C 5 mTorr: tau_phi 250 us (Siemon 1985) against 150 us (Rej and Tuszewski 1982); tau_N 67 +- 25 us end-on
  against about 100 us side-on (both Siemon 1985).
- LSM s: 1.2 to 1.4 (Chrien 1990, a = r_s/4 over the internal-field gyroradius) against 1.8 to 2.2 (Siemon 1988,
  "typical range" over 2 to 4 mTorr). Both kept; the table shows Chrien.
- C-2 length: half-length Z_s about 1.5 m (Binderbauer 2015 text) and 3 m (Guo 2015) against 2 Z_s = 1.5 to 2 m read
  from Binderbauer 2015 Fig. 20. Both carried; the second makes the P4 miss larger.
- Binderbauer 2015 Fig. 27: the tau_Ee axis is labelled ms but the values (80 to 300) must be microseconds (Gota 2017
  Fig. 8 gives 0.05 to 0.25 ms for the same quantity).
- Steinhauer 2011 Fig. 16 tau_sonic is mostly shorter than tau_sonic computed here from his own Table II for FRX-L (0.57 to
  2.6 us against 0.31 to 0.60 us read; the ranges touch only at one end) and from Siemon 1985 for FRX-C 20 mTorr (6.9 us against at most 5.3 us for
  the FRX group). His c_s is not defined in the text; a c_s including a factor such as gamma or using 2 T would
  explain it. This is why the prediction-file tau_sonic, not the figure value, is used for P4.
- C-2W ion gyroradius: about 3 cm (external field) and about 6 cm (reconstructed field) in Gota 2021, both quoted.
- FRX-B 17 mTorr: T_i 200, T_e 110 eV (Siemon 1985 Table I) against T_i 430 eV from C V line broadening and T_e 150
  eV estimated (Tuszewski and Linford 1982 Table I); tau_N 39 us measured against 28 us from their model.
- LSX s about 2: Hoffman and Slough 2.5 mTorr Z row T_e/T_i 300/650 = 0.46, s 1.64, tau_N 190 to 290 us; Slough
  1992 condition 2 265/370 = 0.72, s 2.2, tau_N 0.20 ms; Slough 1995 253/547 = 0.46, s 1.8, tau_N 0.21 ms. Which
  table row the later papers' columns come from is not said.
- LSX s about 4.7: T_e 130 eV (Hoffman and Slough, inferred) against 135 eV (Slough 1995, 2-D calculation) against
  "T_e ~ T_i = 150 eV" (Slough 1992, s = 4.1); n 1.3, 1.25 and 1.8e21 m^-3; tau_N 685, 700 and 800 us; tau_E 345
  and 300 us; tau_phi 535, 530 and 450 us.
- Hoffman and Slough 1993 Table I footnote says the bracketed T_e are inferred from Fig. 5; the text cites Fig. 4.
- LSX coil: 4.5 m long (Hoffman and Slough PDF p.2, Slough 1995) against 500 cm (Tuszewski 1988 Table II). TRX-2
  coil radius: 11.5 cm (Carlson), 12 cm (Tuszewski 1988, d_c 24 cm), 12.5 cm (Hoffman and Slough PDF p.3).
- T-137's LSX tau_E and D_perp forms against the printed laws: see the LSX section above.

## How unclear readings were resolved

- Scanned LANL reports (Siemon 1985, 1988; Rej and Tuszewski 1982; Chrien 1990) and the TAE facsimiles (Binderbauer
  2015, Gupta and Barnes 2016) have no usable text layer; pages were rendered to PNG at high zoom (scratch, not the
  repo) and read directly, with crops where digits were faint.
- Siemon 1988 s range: the lower end prints as "1.8(?)" with the first digit blurred; kept as 1.8 and flagged.
- Log-axis figures (Steinhauer Figs. 15, 16; Binderbauer Figs. 2, 28) were read with a pixel-to-log mapping from the
  axis ticks; the FRX-L points in Fig. 16 were re-read after a first reading was off.
- Siemon 1985 Table I/III densities are not labelled peak or average; treated as the average and converted to the
  separatrix with the FRX-C ratios n_s = 0.5 to 0.6 n_M and average = 0.90 +- 0.05 n_M.
- LSM T_i: no direct T_i for the 3 mTorr series; T_e/T_i taken from the ion and electron thermal energies of Siemon
  1988 Table I (6.1 and 2.7 kJ, same volume) and T_i = 140/0.443 = 316 eV, which sits inside the quoted
  (T_i + T_e)/2 = 170 to 400 eV.
- FRX-C w = 4 to 5 does not name a fill pressure; it is entered for both FRX-C regimes.
- C-2 HPF drift is the authors' rho* = 0.1 times the measured R/L_n; their gyroradius definition is not stated, so the
  row is good to a factor of order sqrt 2.
- Hoffman and Slough 1993 Table I, the Slough 1992 and 1995 tables, Carlson 1987, Tuszewski and Linford 1982 and
  Tuszewski 1988 Table II were read from rendered pages. LSX T_i is T_tot - T_e; the tabulated r_s/2 sqrt(rho_i) is
  reproduced from it within 2 percent (tested at the 0.7 and 8 mTorr rows). Hoffman's n_e is not labelled peak or
  average; treated as the average with the FRX-C density ratios for beta_e,s.
- Carlson's drift parameter names no field: carried as written (0.5 to 0.6) and at 0.6 times (separatrix field).
- The LSX asymmetric regime is entered as s = 5 to 8 (above the symmetric limit, up to the stated 8); pairing Slough
  1992's 20 mTorr endpoint (T_i = T_e = 0.1 keV) with it is my reading, since he says the s up to 8 FRCs used fills up
  to 20 mTorr.
