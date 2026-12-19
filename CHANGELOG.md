# Release history

## 1.0.0 — 2026-12-19

First release of *A Fusion Road Less Travelled*. It brings together the report, figures, calculations, tests and research archive. The [file index](TIERS.tsv) identifies the verified and archive tiers.

### Known errata

The comment on line 168 of [the fuel model](scripts/zero_d_advanced_fuels.py) says Bosch and Hale Table IV. The coefficients come from Table VII. The original comment preserves the file digest recorded by the calculations. See [the rate review](report/audit/code_review_1_rates_ledger.md).

### Reading the records

A recorded source hash usually identifies the exact file used for a calculation. Some drivers grew as the research progressed. In other cases the recorded bytes survive only in a checkpoint or no matching version was found. The [source history](report/audit/recorded_hash_history.tsv) gives the evidence for each difference it covers. A difference in bytes alone cannot tell you whether a number changed.

The release copy edits comments in the T-346 and T-363 drivers for privacy. The [published inputs](PUBLISHED_INPUTS.tsv) identify the laboratory’s readings from published figures and the assumptions used alongside them. The [omissions table](WITHHELD.tsv) lists excluded files. Some archive scripts also refer to storage outside the release. The original T-348 and T-369 results use `Infinity` for unbounded times or deviations. The compressional wave and T-145 results use `NaN` for unavailable values. Strict JSON readers will reject those literals. Python’s standard JSON reader accepts them.
