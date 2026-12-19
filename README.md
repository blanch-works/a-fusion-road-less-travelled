# A Fusion Road Less Travelled

Under an engineer’s direction, a team of AI models ran calculations to screen unusual ways of keeping fusion fuel hot and confined. The team built no machine and made no experimental measurements. No plant case met all the requirements we tested together, and the report explains what stopped each design and what evidence would justify another look.

## How to read the report

Start with the [overview](report/overview.md) and the [map of the dossiers](report/figures/dossier_map.svg). Then read [Project killers](report/killers.md) with the [chart of shortfalls](report/figures/gap_scoreboard.svg) to see which limits recur across designs. The [glossary](report/glossary.md) explains unfamiliar terms. See the [figure captions and data](report/figures/captions.md) for the sources behind the drawings.

Open a dossier, such as [the plain tandem mirror](report/dossiers/01_plain_dt_tandem.md), for the assumptions, calculations and evidence behind a particular decision. The [survey map](report/figures/concept_map.svg) shows the ground covered. The [magnetic trap](report/figures/end_cell.svg) and [helium purge](report/figures/pulsed_purge.svg) figures show why opening an escape route for helium can also cost fuel and heat. A catalogue of the approaches and problems will be available at https://blanch.org/fusion/ after the website refresh.

## Who did the work?

Rob Blanch, an engineer, set the question, directed the search and retained the final say over scope, resources, appointments and the go-ahead for release. The engineer takes responsibility for the work. Within that remit, AI models proposed ideas, chose tests, wrote and ran the calculations, challenged the results and drafted the report. The model chairing the work could stop a line of enquiry and draw conclusions independently.

In the final arrangement, Anthropic’s Claude Fable 5.2 brought the physics together and wrote the more delicate solver code. Claude Opus 5.5 maintained the programs, tests and records and supervised calculations. OpenAI’s GPT-6.3 Astra analysed proposals and contributed code and documentation. GPT-6.2 Sol reviewed specific changes. Google’s Gemini 4 Neon proposed ideas, examined performance and worked on the prose. The [method chapter](report/method.md) and [workflow figure](report/figures/workflow.svg) explain how decisions and checks worked.

## Reproduce a result in under a minute

Fusion produces helium. If too much stays in the trap, it displaces fuel. The [T-362 calculation](findings/t362_helium_debt.md) asks how long helium takes on average to escape through the ends of the trap. To keep helium at 5% in this model, the target was 8.17 seconds. Even the quickest case took about 85 seconds. The calculation leaves out losses through the sides.

In a fresh Python environment, run these commands from the repository root. Installation time is separate. The replay took 15.48 seconds on the test machine using only the CPU.

- `python -m pip install .`
- `python scripts/reproduce.py T-362 --from archived --out build/T-362`

The letters identify three settings of the trap. The first time in each row is the new calculation and the second is the stored result. The reference run printed these lines.

- `P  85.057135719 s  archived 85.057135719 s`
- `S  2254.313447648 s  archived 2254.313447648 s`
- `F  1992.580429263 s  archived 1992.580429263 s`
- `PASS build/T-362/T-362.json 15.48 s`

The elapsed time and path separators can vary. The replay accepts a relative difference of one part per million. That tolerance measures numerical agreement. The physics has its own uncertainties. Choose a fresh output directory for another run.

## Which files were checked?

The [file index](TIERS.tsv) gives the tier for each source file.

- **Verified** covers the code and evidence used to check the headline claims, together with the report and supporting files. A successful replay checks the specified calculation under its stated assumptions.
- **Archive, shipped as run, not re-verified** covers the wider research record. These files preserve earlier work without a fresh reproduction of every calculation from a clean copy. Some runs need specialist hardware, external inputs or storage that is absent here. Privacy edits and changes made during the research can affect file hashes.

[SHA256SUMS](SHA256SUMS) lists the digest of every other file in the release. From a clean copy, run `sha256sum -c SHA256SUMS` to check the bytes.

## Known test failures

Three tests in the original research environment had known failures before preparation for release. None affects a reported number.

| Test | Why it was left |
|---|---|
| `tests/test_t194_bridge.py::test_archive[1]` | The first archived run contains an older launcher. Updating it would change the record of a completed calculation. |
| `tests/test_t194_bridge.py::test_archive[2]` | The second run preserves the same older launcher. Both archives agree with the current run-control module. The external bundles are absent here. |
| `tests/test_t272_score.py::test_live_grid_indices_and_low_share` | A syntax error in the parked T-272 driver stops the import. The driver and this test are held out. |

## Errata and source history

The [release notes](CHANGELOG.md#known-errata) identify a wrong table number in a fuel model comment. The [recorded-hash history](report/audit/recorded_hash_history.tsv) traces differences between the source files recorded by earlier runs and the versions available here. Some earlier versions could not be recovered. The [omissions table](WITHHELD.tsv) gives the reason for each withheld file. The [external input list](EXTERNAL_INPUTS.tsv) names the data needed by individual readers.

## Limits

These are calculations. They provide no experimental confirmation or design endorsement. The chapters describe what each simplified model leaves out. Comparisons with published designs use the information available in print, and cannot establish how a particular machine performs. The work has not been peer reviewed.

## Licences

| Material | Licence |
|---|---|
| Original code | [MIT](LICENSES/MIT.txt) |
| Original text, figures and project-owned data | [CC BY 4.0](LICENSES/CC-BY-4.0.txt) |
| Factual metadata | [CC0 1.0](LICENSES/CC0-1.0.txt) |

See the [licence map](LICENSES/README.md) and [third-party notices](NOTICE.md) for details and excluded inputs.

## How to cite

Use the creator, title, version and release date in [CITATION.cff](CITATION.cff). For a particular calculation, include its test identifier and the relevant chapter.

## Corrections

Open a repository issue with the release version, chapter or file, the statement in question and the evidence for the correction. For a calculation, include the command, inputs and observed output.
