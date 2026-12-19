# T-396 · R 4 trial 303 vacuum well

**Exposure.** I came in with no prior exposure to this result or its code. The permitted T-396 brief disclosed the claimed +0.794% and the earlier hill before I coded the calculation. The chair supplied the missing reference flux, transform convention and segmentation, and authorised the T-373 constructor definitions. An initial attempt to capture the filament array raised an argument error showing a constructor response call in a traceback. A constants search also displayed gate constants and the T-373 command dispatcher. I saw no T-373 or T-391 tracing or scoring implementation, no other result in the search JSON and no original finding before sealing the numbers. This is an independent calculation with the headline known.

**Verdict.** All frozen marks pass. Enclosed volume per unit flux falls outwards on this family of nested surfaces. I would stake the vacuum-well conclusion for the frozen filament set on this calculation alone.

| W in percent | s = 0.5 | s = 0.9 |
|---|---:|---:|
| Volume and flux, local fit | +0.447617 ± 0.0000102 | +0.770015 ± 0.0000338 |
| Volume and flux, finite differences | +0.447566 ± 0.0000679 | +0.769781 ± 0.000258 |
| ∫dℓ/B, weighted mean | +0.447617 ± 0.00235 | +0.770012 ± 0.00549 |
| ∫dℓ/B, arithmetic mean | +0.445282 ± 0.0147 | +0.775443 ± 0.0146 |

The allowances are empirical numerical sensitivities in percentage points. They apply to these 64-segment filaments. Both routes share the trajectories and measured flux labels. Only the geometric route differentiates a volume table.

## Winding and conventions

- [Frozen winding](t396_trial303_filaments.csv) SHA-256 `e71f8a1d7998ea93fa821bb010f5884ce01b26ecfff4afd15405ea3eca5b4c1e`. 56 coils, 3,584 directed straight segments, endpoints in metres and signed currents in amperes. I extracted only trial303.P and used the constructor at 64 segments. I scaled both compact lengths and currents by k = 5.489739514 to preserve teslas. Every subsequent calculation reads the CSV, verifies the hash and recovers k from the pitch.
- The x = 0 cut in the first straight has outward coordinate u = −y − 1.2k and vertical coordinate z. For θ = atan2(z − zₐ, u − uₐ), positive rotation is from outboard towards +z along the field. Transforms are turns per full circuit, including both periods.
- Φ = ∫ Bₓ dA over this cut, s = Φ / Φᵣ, Φᵣ = π(0.2k)² × 1 T = 3.7871572626 Wb. The target minimum sets Φᵣ. The measured minimum sets the mirror ratio. W = 1 − (dV/dΦ)/(dV/dΦ)₀. Differentiating in s gives the same ratio.

## Calculation and checks

The [driver](../scripts/t396_well_replication.py) sums each finite wire analytically in double precision. With endpoint-to-observer vectors **a**, **b** of lengths a, b, each contribution is 10⁻⁷ I (**a** × **b**)(1/a + 1/b)/(ab + **a**·**b**). A solenoidal test field with exactly circular surfaces checks the orbit and its line integral. Other [tests](../tests/test_t396_well_replication.py) check an axial loop field, a finite straight wire, the interpolation basis and the flux and volume of a displaced tube.

For racetrack arclength l, curvature κ and tangent field Bₜ, I integrated (du, dz, dJ)/dl = (Bᵤ, B_z, 1)(1 + κu)/Bₜ. Here J accumulates physical path length divided by field magnitude. I split every straight–bend join and used the fixed-step eighth-order DOP853 main formula. The 320- and 640-step full circuits have 40 and 80 steps per half straight and 80 and 160 per bend, respectively. The numerical tolerance on direct validation trajectories is 10⁻⁶ for the maximum component change under halving, in metres and m/T. The interpolation tolerance is 10⁻⁸ in those units.

The CSV verifies π rotational symmetry. I traced 26 Chebyshev nodes along each of 40 signed diameters on a midplane ellipse, keeping the entire trajectories. Chebyshev and Fourier interpolation of the initial coordinates gives the transported coordinates and J at each plane. The full return map composes two such half turns. Against 98 additional direct trajectories the worst interpolation errors (u, z, J) were 4.307e-10, 5.371e-10, 3.777e-10. The corresponding maximum step changes were 2.100e-8, 1.454e-8, 2.415e-8.

Newton solves the full return map to 2 × 10⁻¹² m using centred 10 µm differences. The on-axis transform uses the signed eigenangle of the linear map. Off axis I unwrapped θ and averaged the increments. The mean line integral and the angular increments use weights proportional to sin⁴(π(j + ½)/N) to suppress endpoint phase. The plain arithmetic mean is included separately.

I launched 28 lines outboard at fixed z from the axis and used 500 and 1,000 circuits. Each section is a 24-harmonic least-squares radius in θ. The closure diagnostic fits the first half of the crossings and checks the second half. I tested ordering on 4,096 angles, subtracting both neighbouring closure errors from each gap. At 160 angular samples I integrated Bₓ along radial fans with 12 Gauss points. I also measured the flux after transporting the entire rim once around the machine.

For volume I transported each rim through both periods and applied Green’s theorem at each plane. The volume per unit reference length is ∮(u + κu²/2) dz. This retains the outboard path-length correction in the bends. Composite Simpson integration runs separately over each straight and bend. No J enters this estimate. I differentiated local quartic fits on the seven nearest flux points, including (0, 0) at the axis. The finite-difference estimate uses three-point finite differences on unequal spacing, one-sided on axis, with linear interpolation of the resulting slopes. I used the same local quartic interpolation for the line means and the actual axis J for their denominator.

## Resolution and nesting

- At the first straight the axis is (u, z) = (0.753281565, 0.095415298) m. Its full return residual is 8.350e-16 m and the linearised determinant is 0.9999999992. The axis field runs from 0.9928925 to 4.0021206 T, giving a mirror ratio of 4.0307693 (4.0303593 at the longer step).
- On axis the geometric dV/dΦ is 43.1327945 m/T and the direct integral is 43.1327949 m/T. The maximum fractional flux change after a circuit is 8.964e-11. Step halving moves the volumes by at most 6.596e-6 fractionally and ι by at most 5.355e-8.
- All 28 sections close. The worst split-sample radial error is 1.747e-5 m (1.591e-5 a₀, limit 0.005 a₀). The smallest adjacent gap is 14.7070 mm, with 14.6755 mm left after closure allowances. No crossings. 24 sections lie below s = 0.9. The next reaches 0.904969 with ι = +0.1025976. The outermost launch reaches s = 1.027715.

| Absolute change, percentage points | V fit at 0.5 | V fit at 0.9 | Line mean at 0.5 | Line mean at 0.9 |
|---|---:|---:|---:|---:|
| Halve the step | 2.901e-6 | 6.396e-6 | 6.209e-9 | 2.631e-8 |
| 500 → 1,000 circuits | 9.750e-7 | 7.662e-6 | 1.130e-7 | 2.182e-8 |
| Refine sections and flux quadrature | 2.250e-6 | 1.424e-5 | 2.514e-8 | 3.374e-7 |

I added the absolute changes for step, circuit count and section quadrature (18 harmonics, 96 angles, 8 radial points versus 24, 160, 12). For the volume methods I also included the longitudinal quadrature change on fixed trajectories and the change from a quintic on eight neighbours for the fit, or the fit gap for finite differences. For line means I included the linear-versus-quartic interpolation shift and, for the weighted estimate, the gap to the arithmetic mean. This deliberately counts some shared errors twice. [Full tables and individual shifts](t396_well_replication.json) include every launch, s, Φ, V, ι, line mean, closure residual and separation. The derivative arrays start with the axis.

## Frozen marks

| Mark | Measured | Verdict |
|---|---:|---|
| W(0.5) > 0 | +0.447617% | PASS |
| W(0.9) ≥ +0.20% | +0.770015% | PASS |
| Routes within 0.10 point at 0.9 | 2.640e-6 point | PASS |
| Axis absolute transform 0.08–0.32 | +0.10790906 | PASS |
| Edge absolute transform 0.08–0.32 | +0.10166981 | PASS |
| ≥12 nested through 0.9 | 25 through the first ≥0.9 | PASS |
| Within 0.15 point of disclosed +0.794% | 0.023985 point | PASS |
| Contradiction if below +0.20% | Above by 0.570015 point | Clear |

## Reproduction

Use the project CPU launcher for each command below, one at a time, writing logs under logs/t396. Both build commands need --self-reporting and --detach. They checkpoint every eight steps and honour PAUSE. Start with the checked-in CSV. The optional freeze command is only for a checkout without the CSV. The report command protects an existing result against overwrite.

```text
scripts/t396_well_replication.py build 26 40 40
scripts/t396_well_replication.py score 26 40 40
scripts/t396_well_replication.py build 26 40 80
scripts/t396_well_replication.py score 26 40 80
scripts/t396_well_replication.py report
-m pytest -q tests/test_t396_well_replication.py
```

Six analytic and numerical tests passed. About 9.4 CPU minutes of the 60-minute cap were used locally, 0 CU. The trace, pilot and analysis processes logged 545.5 CPU seconds. I estimated another 17 seconds for the short extraction, benchmarking and test processes from their active launch times. Queue time is excluded.

## Comparison after sealing d7c9138

[Stage B′ of T-391](t391_linked_mirror_well.md) and this run agree on every frozen pass mark. Its +0.462443% and +0.794146% exceed my fitted wells by 0.014826 and 0.024131 point. The latter sits inside the 0.15-point agreement band. The 0.10-point two-route test belongs to T-396. Both runs found ordered, closed sections (17 versus 25 through the first s ≥ 0.9) and acceptable axis and edge transforms. T-391’s edge 0.098013 is at s = 1.489178, beyond my last launch. At its s = 0.897700 the comparison is 0.102821 versus my interpolated 0.102651. Axis ι is 0.108085 versus 0.107909, mirror ratio 4.029749 versus 4.030769.

**Separate post-seal diagnostic, compare mode.** T-391 reports roundoff-level differences between 64 and 128 samples. I tested smooth Fourier curves through the same CSV vertices, with tangent quadrature at those vertices, a 20 × 28 map and 256 steps per circuit. This recovers axis ι = 0.108084993 and gives weighted W(0.5, 0.9) = (+0.450160%, +0.775673%) at both 500 and 1,000 circuits to six decimals. The wire model likely explains the axis difference and about 0.00566 point of the outer-well gap. The remaining 0.01847 point is unresolved. Finite-circuit phase and radial fitting are plausible given the original 0.01267-point shift from 250 to 500 circuits and my arithmetic mean’s 0.01324-point shift from 500 to 1,000. The diagnostic used 55.9 CPU seconds, bringing the total to about 10.3 CPU minutes. The sealed CSV, JSON and primary estimates are unchanged.
