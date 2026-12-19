# T-389 · Do the release drivers reproduce the cited numbers?

**VERIFIED at the cited precision.** We ran all 14 groups from the release files at `7c5d7b5`. 250 of 264 values matched the archived numbers exactly. Twelve T-350 values differ in the last few digits and two T-325 proof coverage figures changed under the time limit. All 264 agree at the precision used in the report. No cited decision changed.

The original model assumptions, sampling limits and convergence findings still apply.

## Run record

All 27 driver steps ran from release bytes. No driver needed a working-tree fallback. The private export builder wrote a fresh snapshot under `build/t389/release/`. Each group used a separate scratch copy. The harness verified the copy against the build receipt and checked every shipped source file before each step. It redirected the fixed checkpoint mirror to scratch in memory, restored the workstation pause path and left the driver files untouched. It used the workstation environment and launcher. Across the 27 steps, 654 imported module checks covered 55 distinct files and matched the build receipt. Only the newly calculated sections of a multi-part finding enter the comparison.

The comparisons used recorded inputs for independent stages. T-362, the T-360 waves and T-364 W2 use the shipped full T-350 ledger. The two T-362 jobs use separate copies. The measured sink uses the new CPU lifetimes and new GPU handovers. T-354 uses the saved T-325 cases and T-364 P1 the saved T-354 cases. T-325 uses the new T-304 host gates. T-358 takes the full wave file from rank 9. Rank 13 tests the saved designs independently of the rank 11 search.

Slot times count the interval from launcher start to exit, including setup and excluding the queue. CPU and GPU can overlap. Each step is charged once. Build and verification are separate. The logs are local. The table reports elapsed times including suspensions. Subtracting about 1,167 s frozen during the long trace gives about 2 h 18 min 41 s of active CPU slot time and 34 min 59 s of GPU slot time. The suspension estimate uses timestamps from the first yield to the next running entry, to the nearest second. The snapshot build and verification took another 29 s on the CPU slot.

| Rank | Calculation | CPU s | GPU s | Verdict | Launcher logs under `build/t389/` |
|---:|---|---:|---:|---|---|
| 1 | T-364 B4 · resonant energy | 6.3 | 0.0 | exact | `364b.log` |
| 2 | T-362 L1/L2 · helium balance and prices | 273.5 | 0.0 | exact | `362l.log`, `362r.log` |
| 3 | T-362 L3 · fast helium | 0.0 | 118.6 | exact | `362g.log` |
| 4 | T-350 · power and products | 533.5 | 0.0 | mismatch | `350.log` |
| 5 | T-354 · split plug | 533.7 | 0.0 | exact | `354.log` |
| 6 | T-364 W2 · ejector | 212.9 | 0.0 | exact | `364w.log`, `364x.log` |
| 7 | T-360 · self-sustaining waves | 584.6 | 0.0 | exact | `360w.log`, `360x.log` |
| 8 | T-364 P1 · free filling | 376.4 | 0.0 | exact | `364p.log` |
| 9 | T-356 · wave growth | 1076.3 | 0.0 | exact | `356.log` |
| 10 | T-325 · charge fit | 399.0 | 0.0 | timed difference | `325.log` |
| 11 | T-373 A · coil fits | 490.5 | 0.0 | exact | `373a.log`, `373c.log`, `373j.log` |
| 12 | T-358 · first contact | 167.3 | 0.0 | exact | `358.log` |
| 13 | T-373 B · vacuum surfaces | 4630.5 | 0.0 | exact | `373b.log`, `373v.log` |
| 14 | T-322 · charge search | 203.3 | 1980.6 | exact | `304h.log`, `304g.log`, `308r.log`, `308g.log`, `322z.log`, `322h.log`, `322g.log`, `322s.log` |
| | **Total** | 9487.7 | 2099.2 | | |

## Comparisons

The difference is the rerun minus the archive. Each slash separates cases in the order named. Exact means equality before display rounding. The T-350 mismatch label applies to the full stored precision. T-325’s timed differences have no specified replay tolerance. The [data table](t389_release_reruns.json) retains full precision, source fields and individual job timings. A gate on model resolution or numerical convergence does not grant a tolerance for a deterministic repeat.

### 1 · T-364 B4 · resonant energy

The two wave scales are k⊥ρ_D = 0.1 and 0.3 at 0.22 Ω_D. The fractions apply to the 2.2 MeV gate.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Cold resonance at 0.1, 0.3 | MeV | 1.14330097 / 1.14330097 | 1.14330097 / 1.14330097 | 0 / 0 | exact |
| Warm resonance at 0.1, 0.3 | MeV | 1.51170472 / 1.73280861 | 1.51170472 / 1.73280861 | 0 / 0 | exact |
| Accessible at 2.2 MeV at 0.1, 0.3 | fraction | 0.171061819 / 0.112508998 | 0.171061819 / 0.112508998 | 0 / 0 | exact |

### 2 · T-362 L1/L2 · helium balance and prices

The original time allowance is about 8.17 s. Using the individual host handover fractions gives 8.178 s on P and 8.171–8.172 s on S and F. The tighter coincident price belongs to T-376.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Mean axial exit P/S/F | s | 85.0571357 / 2254.31345 / 1992.58043 | 85.0571357 / 2254.31345 / 1992.58043 | 0 / 0 / 0 | exact |
| 5% ash allowance P/S/F | s | 8.1782441 / 8.17136373 / 8.17160051 | 8.1782441 / 8.17136373 / 8.17160051 | 0 / 0 / 0 | exact |
| Early escape P/S/F | fraction | 0.92960823 / 0.99734406 / 0.996995192 | 0.92960823 / 0.99734406 / 0.996995192 | 0 / 0 / 0 | exact |
| Selective sink with original handover P/S/F | s⁻¹ | 0.110518833 / 0.121934999 / 0.121873186 | 0.110518833 / 0.121934999 / 0.121873186 | 0 / 0 / 0 | exact |
| Coincident refined, separated cap | x | 1.65739726 / 1.9850155 | 1.65739726 / 1.9850155 | 0 / 0 | exact |
| Separated minimum | MW | 1602.32678 | 1602.32678 | 0 | exact |
| Any product passes, separated | 0=no | 0 | 0 | 0 | exact |
| Extra electron exhaust P/S/F | MW/MW | 2.29014112 / 2.82688723 / 2.98153657 | 2.29014112 / 2.82688723 / 2.98153657 | 0 / 0 / 0 | exact |
| Added heat, frozen P/S/F | MW | 198.190053 / 1208.28836 / 1300.92238 | 198.190053 / 1208.28836 / 1300.92238 | 0 / 0 / 0 | exact |
| Added heat, adjusted P/S/F | MW | 170.653359 / 956.107825 / 1031.01475 | 170.653359 / 956.107825 / 1031.01475 | 0 / 0 / 0 | exact |

### 3 · T-362 L3 · fast helium

The published handover and inventory use rate 256. Rate 512 checks the step. T-362 lines 108–109 gate the relative inventory change at 5% and closure at 0.5%. The largest archived closure rounded to 0.08%. The handover shift has no gate. The measured sink combines these handovers with rank 2 lifetimes.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Handover P/S/F at 256 | fraction | 0.767192841 / 0.730297089 / 0.725460052 | 0.767192841 / 0.730297089 / 0.725460052 | 0 / 0 / 0 | exact |
| Fast inventory P/S/F at 256 | fraction | 0.0225083975 / 0.035493191 / 0.0366899895 | 0.0225083975 / 0.035493191 / 0.0366899895 | 0 / 0 / 0 | exact |
| Closure error P/S/F at 256 | fraction | 0.000757160036 / 0.000281863091 / 0.000161742394 | 0.000757160036 / 0.000281863091 / 0.000161742394 | 0 / 0 / 0 | exact |
| Handover P/S/F at 512 | fraction | 0.766147614 / 0.729496002 / 0.724632263 | 0.766147614 / 0.729496002 / 0.724632263 | 0 / 0 / 0 | exact |
| Fast inventory P/S/F at 512 | fraction | 0.0224976979 / 0.035478733 / 0.0366753143 | 0.0224976979 / 0.035478733 / 0.0366753143 | 0 / 0 / 0 | exact |
| Closure error P/S/F at 512 | fraction | 0.000748938365 / 0.000299853843 / 0.000180053414 | 0.000748938365 / 0.000299853843 / 0.000180053414 | 0 / 0 / 0 | exact |
| inventory shift P/S/F | fraction | 0.000475358848 / 0.000407347932 / 0.000399979213 | 0.000475358848 / 0.000407347932 / 0.000399979213 | 0 / 0 / 0 | exact |
| handoff shift P/S/F | fraction | 0.00104522705 / 0.000801086426 / 0.000827789307 | 0.00104522705 / 0.000801086426 / 0.000827789307 | 0 / 0 / 0 | exact |
| Selective sink with measured handover P/S/F | s⁻¹ | 0.116379415 / 0.121530312 / 0.120664164 | 0.116379415 / 0.121530312 / 0.120664164 | 0 / 0 / 0 | exact |
| Inventory and closure gates | 1=pass | 1 | 1 | 0 | exact |

### 4 · T-350 · power and products

The four products assume free ash removal. The tritium figure assumes 1.3 breeding and 70% availability. The reversal probability remains under-resolved. Twelve of 37 full-precision values differ. The largest power difference is 4.55 × 10⁻¹³ MW. The largest D–D gain difference is 3.61 × 10⁻¹⁶. T-350 gives no repeatability tolerance for those outputs, so these count as exact-match failures. Every cited value rounds as before and all product decisions agree.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| P_ext P/S/F | MW | 396.37676668123936 / 762.0898961542077 / 895.5644010581942 | 396.3767666812397 / 762.0898961542075 / 895.5644010581939 | 3.41060513e-13 / -2.27373675e-13 / -3.41060513e-13 | mismatch |
| T_e P/S/F | keV | 41.7568343 / 88.6134432 / 95.3581354 | 41.7568343 / 88.6134432 / 95.3581354 | 0 / 0 / 0 | exact |
| x P/S/F | ratio | 2.6782827 / 4.5607064 / 4.49584697 | 2.6782827 / 4.5607064 / 4.49584697 | 0 / 0 / 0 | exact |
| Coincident half/full current | MW | 530.8941401970017 / 721.89357317452 | 530.8941401970019 / 721.8935731745203 | 2.27373675e-13 / 2.27373675e-13 | mismatch |
| No drag credit zero/full current | MW | 556.0146612540808 / 792.0408922143487 | 556.0146612540805 / 792.0408922143482 | -3.41060513e-13 / -4.54747351e-13 | mismatch |
| R20_coincident H2/B4/A5/D3 limits | κ | 1 / 1 / 1 / 1 | 1 / 1 / 1 / 1 | 0 / 0 / 0 / 0 | exact |
| R20_coincident D/T reversal | fraction | 0.990143189 / 0.987705035 | 0.990143189 / 0.987705035 | 0 / 0 | exact |
| R20_coincident at 300 MW, η = 0.75/0.80/0.85 | κ, −1=none | 0.0705055437 / 0.148291342 / 0.233641202 | 0.0705055437 / 0.148291342 / 0.233641202 | 0 / 0 / 0 | exact |
| R20_separated H2/B4/A5/D3 limits | κ | 1 / 0.593096521 / 0.70122556 / 0.460679037 | 1 / 0.593096521 / 0.70122556 / 0.460679037 | 0 / 0 / 0 / 0 | exact |
| R20_separated D/T reversal | fraction | 0.997049398 / 0.9962867 | 0.997049398 / 0.9962867 | 0 / 0 | exact |
| R20_separated at 300 MW, η = 0.75/0.80/0.85 | κ, −1=none | -1 / -1 / -1 | -1 / -1 / -1 | 0 / 0 / 0 | exact |
| Conditional tritium | kg/y | 35.3109444 | 35.3109444 | 0 | exact |
| D–D baseline, 7% re-burn, upper bound | Q | 0.028537185987905368 / 0.03300855769802563 / 0.23796931035529773 | 0.028537185987905354 / 0.03300855769802562 / 0.23796931035529736 | -1.38777878e-17 / -1.38777878e-17 / -3.60822483e-16 | mismatch |
| Compact full/zero current | MW | 347.46704593191237 / 210.4417526247487 | 347.4670459319123 / 210.44175262474874 | -5.68434189e-14 / 5.68434189e-14 | mismatch |

### 5 · T-354 · split plug

The two power brackets refer to the same charge screen. The original inventory proposal used 0.82 n₀ m³. The change on doubling still matters for the 5% convergence test.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| base charge minimax, trapped 1, 32/64 | ratio | 0 / 0 | 0 / 0 | 0 / 0 | exact |
| base charge minimax, trapped 0, 32/64 | ratio | 0 / 0 | 0 / 0 | 0 / 0 | exact |
| bump charge minimax, trapped 1, 32/64 | ratio | 0 / 0 | 0 / 0 | 0 / 0 | exact |
| bump charge minimax, trapped 0, 32/64 | ratio | 0 / 0 | 0 / 0 | 0 / 0 | exact |
| Frozen ridge 32 low/high | MW | 126.922916 / 172.694905 | 126.922916 / 172.694905 | 0 / 0 | exact |
| Doubled ridge 64, trapped removed low/high | MW | 99.968667 / 125.103848 | 99.968667 / 125.103848 | 0 / 0 | exact |
| Ridge 32 cost drop low/high | % | 5.52450658 / 9.46476795 | 5.52450658 / 9.46476795 | 0 / 0 | exact |
| bump ring power 32/64 low/high | MW | 242.568448 / 270.275533 / 373.970146 / 405.623203 | 242.568448 / 270.275533 / 373.970146 / 405.623203 | 0 / 0 / 0 / 0 | exact |
| base ring power 32/64 low/high | MW/end | 258.846699 / 298.239555 / 287.949845 / 333.04032 | 258.846699 / 298.239555 / 287.949845 / 333.04032 | 0 / 0 / 0 / 0 | exact |
| Ring inventory 32/64 low/high | n₀ m³ | 9.52313864 / 10.1264172 / 10.4670308 / 10.6770909 | 9.52313864 / 10.1264172 / 10.4670308 / 10.6770909 | 0 / 0 / 0 / 0 | exact |

### 6 · T-364 W2 · ejector

The independent T-387 comparison specifies 10⁻⁶ for its four raw controls. W2 still uses the old selector. The corrected 0.744634 against 0.88 comes from T-387 and is outside this rerun.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Return and natural at same point | MW | 121.587334 / 2130.39721 | 121.587334 / 2130.39721 | 0 / 0 | exact |
| Re-optimised natural zero/low/high | MW | 1573.37804 / 1724.80361 / 2045.74341 | 1573.37804 / 1724.80361 / 2045.74341 | 0 / 0 / 0 | exact |
| Products retained return/natural | count | 4 / 0 | 4 / 0 | 0 / 0 | exact |
| Old return, filtered funded, funded, all | fraction | 0.79597112 / 0.648743098 / 0.921272224 / 0.978099898 | 0.79597112 / 0.648743098 / 0.921272224 / 0.978099898 | 0 / 0 / 0 / 0 | exact |

### 7 · T-360 · self-sustaining waves

The comparison uses the archived P geometry and excludes the saturated stress case. The S requirement comes from the rank 2 early-escape calculation. The alternative electron model damps the fastest S and F waves.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Funded lines P/S/F | count | 1 / 4 / 3 | 1 / 4 / 3 | 0 / 0 / 0 | exact |
| Funded exit P/S/F base | fraction | 0.832107464 / 0.9204902 / 0.882912292 | 0.832107464 / 0.9204902 / 0.882912292 | 0 / 0 / 0 | exact |
| Funded exit P/S/F double | fraction | 0.890725176 / 0.976796655 / 0.934080713 | 0.890725176 / 0.976796655 / 0.934080713 | 0 / 0 / 0 | exact |
| Funded padded P/S/F | fraction | 0.912461008 / 0.997795563 / 0.955848069 | 0.912461008 / 0.997795563 / 0.955848069 | 0 / 0 / 0 | exact |

### 8 · T-364 P1 · free filling

The regular 64-bin solution must remain infeasible. The independent filled-pocket proposal uses different assumptions.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Doubled 64 fixed/free filling | MW | 125.103848 / 80.0880254 | 125.103848 / 80.0880254 | 0 / 0 | exact |
| Regular 64 finite gate | ratio | 1.10455655 | 1.10455655 | 0 | exact |
| Regular 64 free fill infeasible | 1=yes | 1 | 1 | 0 | exact |

### 9 · T-356 · wave growth

The ring control concerns normalised frequency. Local absorption and the share of the initial drive are different quantities. This calculation does not show delivery to fuel.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Ring control real, imaginary | ω/Ωp | 1.49832525 / 0.00132836491 | 1.49832525 / 0.00132836491 | 0 / 0 | exact |
| Growing harmonics ring | n | 1 / 2 / 3 / 4 | 1 / 2 / 3 / 4 | 0 / 0 / 0 / 0 | exact |
| Growing harmonics shell | n | 1 / 2 / 3 / 4 | 1 / 2 / 3 / 4 | 0 / 0 / 0 / 0 | exact |
| Growing harmonics slowing | n | 1 / 2 / 3 / 4 | 1 / 2 / 3 / 4 | 0 / 0 / 0 / 0 | exact |
| Local fuel split n=1,3 | fraction | 0.991526171 / 0.993391065 | 0.991526171 / 0.993391065 | 0 / 0 | exact |
| Fuel share of drive n=1,3 | fraction | 0.0000417943124 / 0.0000584517039 | 0.0000417943124 / 0.0000584517039 | 0 / 0 | exact |
| Steady peak growth | γ/Ωα | 0.0000547141015 | 0.0000547141015 | 0 | exact |
| Steady shortest electron gain length | m | 131.500438 | 131.500438 | 0 | exact |

### 10 · T-325 · charge fit

Each interval proof has a 150 s limit. The area reached depends on processor time. The sampled fit and the sign certificate can be checked independently of the area reached. Coverage still rounds to 98.6% and 98.4%. Differences here are percentage points. Both proofs remain incomplete and the sign and feasibility results match exactly. The T-304 host step is charged to rank 14.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| drawn bin 2 signed charge, tolerance | n₀ | -0.0478603995 / 0.005 | -0.0478603995 / 0.005 | 0 / 0 | exact |
| drawn sign failures with and without trapped fuel | bins | 5 / 0 | 5 / 0 | 0 / 0 | exact |
| drawn sampled fit without trapped fuel | 1=yes | 0 | 0 | 0 | exact |
| drawn interval proof coverage | % | 98.61391484743652 | 98.61220866450574 | -0.00170618293 | timed difference |
| drawn proof unresolved | 1=yes | 1 | 1 | 0 | exact |
| outer0 bin 2 signed charge, tolerance | n₀ | -0.0478763416 / 0.005 | -0.0478763416 / 0.005 | 0 / 0 | exact |
| outer0 sign failures with and without trapped fuel | bins | 5 / 0 | 5 / 0 | 0 / 0 | exact |
| outer0 sampled fit without trapped fuel | 1=yes | 0 | 0 | 0 | exact |
| outer0 interval proof coverage | % | 98.42640236031271 | 98.4264023603281 | 1.53903557e-11 | timed difference |
| outer0 proof unresolved | 1=yes | 1 | 1 | 0 | exact |

### 11 · T-373 A · coil fits

The initial 1% mark and the 2.5% diagnostic ceiling are separate. The continuation uses A2 followed by A2x. The historical continuation hash was written after a mid-run file edit. The four promoted parameter sets also agree exactly, including the join adjustments.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Fits and misses at 1% | count | 80 / 80 | 80 / 80 | 0 / 0 | exact |
| Lowest initial normal RMS | fraction | 0.0175920288 | 0.0175920288 | 0 | exact |
| Continued R3/4/6/8 normal RMS | fraction | 0.0196644483 / 0.0176427819 / 0.0162645085 / 0.0158746152 | 0.0196644483 / 0.0176427819 / 0.0162645085 / 0.0158746152 | 0 / 0 / 0 / 0 | exact |
| Diagnostic promotions at 2.5% | count | 4 | 4 | 0 | exact |

### 12 · T-358 · first contact

Use the recorded 0.0016 grid allowance plus 0.02 on the broadened 320² score (T-358 line 95). The target is 0.70.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Collision only 30 keV, 160/320 | fraction | 0.270391363 / 0.273501421 | 0.270391363 / 0.273501421 | 0 / 0 | exact |
| Perfect retention minimum/maximum | fraction | 0.824681331 / 0.95365507 | 0.824681331 / 0.95365507 | 0 / 0 | exact |
| Funded at 30 keV, 1% | count | 1 | 1 | 0 | exact |
| Broadened 160/320 | fraction | 0.671522554 / 0.672688258 | 0.671522554 / 0.672688258 | 0 / 0 | exact |
| Padded broadened limit | fraction | 0.694288258 | 0.694288258 | 0 | exact |

### 13 · T-373 B · vacuum surfaces

Stage B starts with the four archived promoted geometries. R4 is the only full trace. The well target is +0.2% at 90% flux. The circuit check tests the sign and leaves the depth uncertain. The full trace gave −0.190943% at 90% flux. All four circuit cuts remained negative. The launcher froze this job for about 1,167 s across 75 intervals for other work.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Outermost nested flux R3/4/6/8 | fraction | 1.69354365 / 1.68278973 / 1.37325283 / 1.32879747 | 1.69354365 / 1.68278973 / 1.37325283 / 1.32879747 | 0 / 0 / 0 / 0 | exact |
| Axis transform R3/4/6/8 | fraction | 0.0740831095 / 0.0838842334 / 0.101553407 / 0.101580243 | 0.0740831095 / 0.0838842334 / 0.101553407 / 0.101580243 | 0 / 0 / 0 / 0 | exact |
| Coarse well at 90% R3/4/6/8 | fraction | -0.00195227544 / 0.00106893961 / -0.00974357727 / -0.0144697846 | -0.00195227544 / 0.00106893961 / -0.00974357727 / -0.0144697846 | 0 / 0 / 0 / 0 | exact |
| Coarse R4 outward axis offset | a₀ | 0.471327218 | 0.471327218 | 0 | exact |
| Completed full traces, passes | count | 1 / 0 | 1 / 0 | 0 / 0 | exact |
| R4 circuits, steps per period | count | 500 / 256 | 500 / 256 | 0 / 0 | exact |
| R4 well at 90% | fraction | -0.00190943264 | -0.00190943264 | 0 | exact |
| R4 halving, volume and transform | fraction | 0.00471088239 / 0.0000129648029 | 0.00471088239 / 0.0000129648029 | 0 / 0 | exact |
| R4 well at 64/100/250/500 circuits | fraction | -0.00048103648 / -0.00112858759 / -0.00110230217 / -0.00190943264 | -0.00048103648 / -0.00112858759 / -0.00110230217 / -0.00190943264 | 0 / 0 / 0 / 0 | exact |

### 14 · T-322 · charge search

T-304 host and production, T-308 regression and production, T-322 stage zero, host, search and scoring run in order. A stalled search cannot prove exclusion. The charge allowance is 0.03 n₀ and the station tolerance is 10%. Both reference replays, the copy check and the restart check passed. The four chains exhausted their walk budgets.

| Quantity | Unit | Recorded | Rerun | Difference | Verdict |
|---|---|---:|---:|---:|---|
| Validation excess on original/flat, off original/flat | n₀ | 0.124223465 / 0.117150152 / 0.129448427 / 0.122039722 | 0.124223465 / 0.117150152 / 0.129448427 / 0.122039722 | 0 / 0 / 0 / 0 | exact |
| Beam / station current on original/flat, off original/flat | ratio | 0.916674282 / 0.927601139 / 1.01213368 / 1.01563358 | 0.916674282 / 0.927601139 / 1.01213368 / 1.01563358 | 0 / 0 / 0 / 0 | exact |
| on orig walks 1–7 | n₀ | 0.129971458 / 0.119455555 / 0.118211654 / 0.124920694 / 0.12150666 / 0.121725489 / 0.125004883 | 0.129971458 / 0.119455555 / 0.118211654 / 0.124920694 / 0.12150666 / 0.121725489 / 0.125004883 | 0 / 0 / 0 / 0 / 0 / 0 / 0 | exact |
| on flat walks 1–7 | n₀ | 0.12362533 / 0.119621393 / 0.114774506 / 0.115726075 / 0.120013891 / 0.116613744 / 0.117800522 | 0.12362533 / 0.119621393 / 0.114774506 / 0.115726075 / 0.120013891 / 0.116613744 / 0.117800522 | 0 / 0 / 0 / 0 / 0 / 0 / 0 | exact |
| off orig walks 1–7 | n₀ | 0.129485723 / 0.12413842 / 0.130516487 / 0.122072254 / 0.126687428 / 0.128591863 / 0.129691157 | 0.129485723 / 0.12413842 / 0.130516487 / 0.122072254 / 0.126687428 / 0.128591863 / 0.129691157 | 0 / 0 / 0 / 0 / 0 / 0 / 0 | exact |
| off flat walks 1–7 | n₀ | 0.12060814 / 0.114749905 / 0.116986168 / 0.118790405 / 0.120969149 / 0.118816361 / 0.118307559 | 0.12060814 / 0.114749905 / 0.116986168 / 0.118790405 / 0.120969149 / 0.118816361 / 0.118307559 | 0 / 0 / 0 / 0 / 0 / 0 / 0 | exact |
| Walk count | count | 28 | 28 | 0 | exact |
| Walk excess minimum/maximum | n₀ | 0.114749905 / 0.130516487 | 0.114749905 / 0.130516487 | 0 / 0 | exact |
| Searches hitting walk limit | count | 4 | 4 | 0 | exact |
| Validated feasible chains | count | 0 | 0 | 0 | exact |
