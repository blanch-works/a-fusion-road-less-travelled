# T-323 · One tracer per species for a Maxwellian launch (speed work)

**In plain words.** The T-293 orbit kernel can now run a Maxwellian launch as one tracer per species instead of one per speed bin. Each particle carries its own time step, collision rate, random stream, step count and noise sub-steps. The paths are bit-identical to the binned layout, so nothing about the physics changes. The speed gain is smaller and less steady than T-309's slip suggested.

On the real T-314 layout, the T-312 return table at +20 kV/m with 18 speed bins × 1,024 sign pairs × 2 species and Δs = 0.10 m, run to 2 ms (1.42 × 10⁸ path steps), the measured rates were:

| Layout | Pass 1 (M path steps/s) | Pass 2 (M path steps/s) |
|---|---:|---:|
| Binned: T-314's own module and runner, 36 tracers on 36 streams, 32-thread blocks | 3.72 | 3.81 |
| Merged, 32-thread blocks | 1.85 | 8.38 |
| Merged, 64-thread blocks | 2.02 | 8.03 |
| Merged, 256-thread blocks | 4.28 | 4.14 |

- **Binned is steady**, and it agrees with T-314's own projection (3.63 M).
- **Merged with small blocks** gave 8.0–8.4 M in the second pass, 2.2 times binned. In the first pass it gave 1.9–2.0 M, half of binned.
  - No other launcher job held the GPU then, and binned and the 256-thread merged runs on either side were normal.
  - The cause is not known. Outside GPU load on this shared PC is possible but not shown.
- **Merged with 256-thread blocks** is steady at 1.1 times binned.

The script's median-based ratio is 1.36, but that median mixes the two passes. A short confirmation pass that alternates the layouts (`scripts/t323_confirm.py`, about 4 GPU minutes) is ready. It has not run: its first launch was sized under 600 s, so it pre-empted T-314, and I paused it after 16 s (see Slips).

A single tracer with few paths is slow. The T-309 gate ran 554 paths at 0.78 M steps/s. The gain needs thousands of paths per tracer, or several merged tracers side by side.

## Gates (all bit for bit)

- **T-306 E60_0.1_T** (mono-energetic, one bin, Δt 0.10 m on the 0.05 m noise grid, so two noise sub-steps; stream 2,932,110) through the merged path. All six archived arrays are identical: R, r0, ev, cnt, kick, status.
- **T-309 a_E60_T, bins 0, 12 and 17** of the production unit (554 paths; streams 2,933,240, 2,933,252, 2,933,257).
  - These cover the slowest bin (u = 0.36), a variable-step bin (Δt 0.0595 m) and the partly filled top bin.
  - All six arrays are identical to the archived production rows.
  - The energy and B*∥ monitors, in ev columns 6 and 7, are part of those arrays: largest energy drift 1.8 × 10⁻⁶, largest B*∥ deviation 5.9 × 10⁻⁷.
- **T-312 table (T-314 new-mode source)**: every merged run matched the binned run bit for bit, at all three block sizes.
- **Tests**: `tests/test_t323_tracer.py` (7, CPU).
  - The rewrite is checked on the sealed source, T-309's log and r⁴ sources, and T-314's old and new (r⁴) sources. Only the push body changes, and reversing the renames and insertions gives back the original.
  - A second rewrite is refused, and the per-particle columns are checked.

## How it works

`per_particle(src)` edits only the push kernel's body.
- It renames `dt`, `nu_pk` and `fac` to per-particle values and points the Philox call at a per-particle stream and index.
- It stops each particle at its own last step. The kernel signature is unchanged; the scalar arguments are ignored.

`merge_parts(parts, mod)` takes the binned parts that `t309_resonance.build_unit` or `t314_return_transport.build_unit` return. It builds one tracer with the bins' launch state (columns 0–3 of `lim`, checked equal) and six added columns:
4 dt, 5 ν, 6 stream, 7 Philox index within the bin, 8 last step, 9 fac.

`run_merged` runs merged units on one stream each. `assemble` counts path steps actually taken.

## Data

- Script `scripts/t323_tracer.py` (SHA-256 `fcb9f380…42a7562`). Confirmation script `scripts/t323_confirm.py` (not run to completion).
- Output `findings/t323_tracer.json` (SHA-256 `150915bd…8f3ed9d4`). Per-unit rows are in `logs/t323/units`.
[line withheld: private operations]
- No new random streams: every path reuses its T-306, T-309 or T-314 (case 50) stream.
- GPU time:
  - 690 s active in the completed job (gates 365 s, throughput 326 s);
  - about 400 s more in two failed attempts, which stopped on bookkeeping errors in my gate code, after the T-306 gate and after the T-309 gate respectively;
  - 16 s in the paused confirmation launch.

## Slips

- **Two failed launches.** The T-309 gate first passed only T's pools to `units_for`, which needs both species. It then compared the archive's per-start `eT` array by path rows. Each failure re-spent the gates before it, because the cache key includes the script hash.
- **Pre-emption of T-314.** The confirmation launch's `--expect-seconds 360` made it a short job, so it pre-empted the T-314 production run. I paused it through its run control after 16 s, and T-314 carried on. Any rerun must be sized over 600 s so that it queues.
