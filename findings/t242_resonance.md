# T-242 · Do the two missing resonances change transport?

**PRELIMINARY · HIT.** At equal total pressure slope 0.50, sharing the gradient between density and electron temperature reduced the simulated outward energy flux by **37.79%** at matched age. Both target modes grew. The [pair score](t242_pair.json) clears the preset W/H < 0.90 threshold on one matched draw. The [plan](../notes/frc_test_campaign.md#t-242--can-the-missing-waves-erase-the-profile-benefit) fixes the pressure slope, the initial draw and the physical cutoff. This 96 × 180 box admits the two selected modes. It leaves out longer wavelengths available in the full strip.

## Mixed density and electron-temperature gradient W

The [score](t242_W.json) gives a first global field-energy peak at step 35,322 (t = 116.604), with log growth 18.008. The record covers peak + 30 to + 130. The primary window uses 344 of 348 samples in eight equal blocks. At kₓ = 0, mᵧ = +5, the largest five-sample average ion density power before or at the peak was 3.1793 × 10⁻⁷ against an early 2.5596 × 10⁻¹⁶. The large ratio reflects the tiny starting power. It establishes activity at this wavenumber. Nonlinear coupling can also excite the mode.

| Window | S with particle moment | S with anchor | Signed m4 | Signed m5 | Signed m6 and higher |
|---|---:|---:|---:|---:|---:|
| Matched age | 480.616 | 480.930 | 3.594 | 4.760 | 470.349 |
| Fixed | 496.424 | 494.753 | 3.291 | 4.512 | 484.820 |

All values are in millionths of the simulation flux unit. Bands sum over kₓ and both signs of mᵧ for qₑ + qᵢ (anchor). Smaller bands are omitted here. The matched-age m5 share was 0.99%, and m4 plus m5 carried 1.74%. A small direct share can coexist with an indirect change in the other bands.

## Density gradient alone H

H peaked earlier, at step 18,357 (t = 60.600), with log growth 17.931. The primary window spans steps 27,492–57,333 after trimming to 344 of 348 samples. The kₓ = 0, mᵧ = +4 five-sample maximum ending by the peak was 3.7872 × 10⁻⁷ against an early 6.8917 × 10⁻¹⁷, a factor of 5.50 × 10⁹. This shows spatial activity. Identifying a specific wave branch would require frequency information.

| Window | S with particle moment | S with anchor | Signed m4 | Signed m5 | Signed m6 and higher |
|---|---:|---:|---:|---:|---:|
| Matched age | 772.557 | 755.680 | 1.693 | 2.217 | 750.911 |
| Fixed | 673.449 | 670.143 | 1.797 | 1.656 | 665.551 |

## What changed

- **Primary.** W/H = 0.62211 using the particle moment and 0.63642 using the anchor. At matched age the signed m4 and m5 shares of the anchor are respectively +0.75% and +0.99% in W, +0.22% and +0.29% in H. Modes m6 and above carry 97.80% and 99.37%. Their net change of −280.56 millionths accounts for more than the full −274.75 millionths anchor change. Lower modes partially offset it.
- **Fixed time.** W/H = 0.73714 and 0.73828 respectively over steps 42,456–66,729. Signed m4 and m5 shares are +0.67% and +0.91% in W, +0.27% and +0.25% in H. The reduction persists. Its size depends on when we measure it because H peaked about 56 time units earlier.
- **Decision.** Keep profile shaping as a candidate. The two selected wavelengths did not erase the benefit seen in T-210 and T-215. Other wavelengths, different layer conditions and the heat path in a real device remain open. Give reactor budgets zero guaranteed reduction. Close this pair with no extension or third arm.

## Integrity and cost

One W trajectory with a pause and resume. The original matched start, source hashes and seven final files were verified against the records and the completed archive. The [independent calculation](../scripts/t242_cross.py) reproduced column 160, growth, visibility, coverage, and both flux measures on both clocks. The solver recorded 19,163 seconds across two calls (5.32 hours). H ran once for 18,112 seconds (5.03 hours). Both used the local 4060 Ti. Their ion, electron and weight hashes match. Only d and ηₑ differ in the run configurations, giving (0.20, 0.50) in W and (0.25, 0) in H. Their field archives differ as expected. The independent check verified the seven H files and their archived copies, source hashes, column 128, both windows, growth and the verdict. The original W review still matches its saved score.

**Compute value.** The 10.35 local GPU hours addressed a specific missing-wave objection with one matched pair. A miss would have parked the lever. The observed small direct shares and surviving benefit end this screen. A full strip needs a design decision that depends on the missing wavelengths.
