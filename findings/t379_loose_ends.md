# T-379 · Boundary beta, centre-post power and ring emission

**R157 fails the T-352 screen at every tested boundary beta and profile.** The closest case reaches Q = 9.9769. Even dumping at exactly 5% ash and charging only the ohmic minimum caps it at 9.9883. The favourable ohmic floor uses the squared mean axial current. At μa = 2.55 the force-free mean square is about 3.5 times larger (hand estimate). The screen already misses at the floor. **PRELIMINARY** for the Bessel model.

## A6 · What Chapman measured

Chapman et al. (2001), p. 205001-4 and Table I, use the total boundary field. In the Bessel model βθ/βtot = 1 + (J₀/J₁)². At μa 2.55 and 3.2 this gives 1.022669 and 2.501025. The first reversed-field solution for 18.1/15.4 = 1.175325 is 2.775540. Rounding the target to 1.175 gives 2.775248 (t379_loose_ends.json → a6).

At τE = 0.25 s, 90% recovery and full deposition, Δ = Q − 10. Bound omits heating. The last two columns change deposition or recovery separately (a6.rows → gate, at.Q_inf_bound, Q_margin).

| β | μa | Bound | Q | Δ | Q at 70% deposition | Q at zero recovery (bound) |
|---|---|---:|---:|---:|---:|---:|
| .150 | 2.55 | 10.0673 | 9.8484 | −.1516 | 7.3761 | 1.8700 (1.8778) |
| .154 | 2.55 | 10.1957 | 9.9769 | −.0231 | 7.4447 | 1.9150 (1.9229) |
| .150 | 3.2 | 9.6460 | 9.5627 | −.4373 | 7.1473 | 1.7336 (1.7363) |
| .154 | 3.2 | 9.7745 | 9.6912 | −.3088 | 7.2176 | 1.7756 (1.7784) |
| .150 | 2.775540 | 9.7518 | 9.5725 | −.4275 | 7.2053 | 1.7649 (1.7709) |
| .154 | 2.775540 | 9.8803 | 9.7009 | −.2991 | 7.2752 | 1.8076 (1.8137) |
| .150 | 2.775248 | 9.7521 | 9.5727 | −.4273 | 7.2055 | 1.7650 (1.7710) |
| .154 | 2.775248 | 9.8806 | 9.7012 | −.2988 | 7.2754 | 1.8077 (1.8138) |

No τE reaches 10, so ash at Q = 10 is undefined. The limiting dump has 4.99417% ash at 0.810 s (a6.rows → at, τE = 10⁶ s). For burn fraction b, t = 2b/[(1−b)n₀⟨σv⟩]. The ohmic-only upper bound increases through b = 0.10 (scripts/t379_loose_ends.py, ash_ceiling). This checks the dump grid independently.

## T-341 · Which rows set the range?

Rules (i) and (ii), supported temperatures, multiples of allowance (t341.ranges, from t341_centre_post.json → hosts → required → grid).

| Selection | Force-free | Pressure balance | Both |
|---|---:|---:|---:|
| Full grid | 17.33–95,011.71 | 56.34–95,215.40 | 17.33–95,215.40 |
| Best per host and rule | 17.33–137.99 | 56.34–178.13 | 17.33–178.13 |

Both minima use 3 GW, (ii) β_T0 0.84, 0.285 m, 300 eV, 20 V. Both maxima use 1 m, (i) ratio 2. The grid maxima use 0.05 m, 16 eV, 200 V. The best-case maxima use 0.2 m, 300 eV, 20 V. Changing that fall to 77 V gives 212.536× in pressure balance, hence 213× or 210× to two significant figures (t341.ranges.best77_pressure.max). Proposed wording is in t341.line3 and t341.line9.

## T-355 · Ring power

The 177 MW/m³ in verdicts[5].deciding quotes the desk estimate (council18_kill_round.md:64). The driver passes 177 as claim and PV as ours (t355_council18_screens.py:65–67,542–554). The saved calculation gives 176.346344 MW/m³, rounding to 176.3 or 176 (logs/t355/b19.json → desk[2], P_per_V_MW). No rerun.
