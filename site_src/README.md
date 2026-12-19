# Static fusion catalogue

Run the site generator from the root of the release using Python.
It reads the report and figures locally and makes no network requests.

```powershell
# Use the date of the report revision you are building.
# Keep the input tree separate from the generated site.
python scripts/build_site.py --input . --date 2026-12-19
```

Open `build/site/index.html` directly. The builder compares two complete renders,
checks the delivered HTML and assets, then replaces its own previous output.
The manifest records SHA-256 digests for the inputs of each page and the output files.

- `--date` is the required report revision date in ISO calendar format.
- Pass `--input .` from the repository root to read the report chapters,
  figures, README, bibliography and evidence. The default input is
  `build/public_export/`, for use with a separate copy.
  The input directory must contain all referenced files.
- `--content` defaults to `site_src/catalogue.md`.
  The site manifest includes its SHA-256 digest.
- `--pictures placeholder` uses all four SVGs for each slug in `site_src/pictures/approved.txt` (one per line) and caption panels elsewhere. It is the preview default.
  `--pictures real` enables the illustration files and is the release default.
  Report figures embedded in chapters are separate from catalogue illustrations.
- `--base-url` defaults to `https://example.org/fusion/`. It supplies the absolute
  metadata and sitemap addresses. Page navigation uses relative HTML file paths.
- `--repo-url` accepts a GitHub root (files on `main`) or an HTTPS browsing prefix
  ending in e.g. `/blob/v1.0.0/` for a tag. Omit it to hide internal evidence pointers.

The generic scanner always runs. Optional local checks read `build/site_private_terms.txt`
as UTF-8, one literal term per line, ignoring case and empty lines. Keep that file private.
The build reports its scan mode. PNG checks validate chunk types and checksums and scan text.
SVG checks retain local paths and glyph references and convert plotting styles to attributes.

Edit interface wording in `strings.json`. The code page extracts the replay example,
licences and citation guidance from the export README.
The browser, Open Graph and Twitter titles append `title_separator` and `report_name`
to the page heading, except on the home page and the report itself. The separator includes its spaces.

## Check the build

The checksum file covers the original release files.
Check them before editing or rebuilding any figures.



```sh
sha256sum -c SHA256SUMS
```

After a successful build, open `build/site/index.html`.
The site manifest records the inputs used for each page.
The generator checks the pages and their links offline.
A second render checks that the output is reproducible.
The host configuration files are suggestions for review.
Review them before deployment.

The installer normally swaps directories. If a mirror holds the output directory
open, the log reports an in-place fallback. It replaces changed files, adds new
ones, removes obsolete generated files and checks the complete file inventory
and bytes. Persistent locks or mismatches fail the build with the affected paths
and trigger an attempt to restore the previous files.

The site generator reads the release tree and catalogue directly.
Keep generated files separate from the sources.
Only the generated output belongs on the web host.

## Catalogue input

Use UTF-8 plain text. Start a block with `@kind` and, where indicated, a
lower-case hyphenated slug. Put one `key: value` on each subsequent line.
Blank lines are optional. Numbered home alternatives from 2 onwards are
editorial only. In the industry block, `unsourced:` introduces unpublished
name and slug pairs. The `@notes` block is also editorial. None of these
items enters the rendered copy. Unknown keys and blocks fail in both modes.

A release validates all required fields, links, word limits and pins.
A preview applies the same requirements to blocks marked `status: complete`.
For unfinished blocks, content faults are warnings. The build records each
line, block, key and fault in `preview.catalogue_faults` in
`build/site/site_manifest.json`. Missing destinations are omitted from links.
A successful preview with warnings still needs a content audit.

- `@home` takes `title`, `top` (up to 60 words) and `method`.
- `@family <slug>` takes `name` and `gloss`. List the families in display order.
  Use a dedicated `@family validation` for the stellarator check. It appears last.
- `@approach <slug>` and `@problem <slug>` take `name`, `gloss`, `pages`,
  `picture`, `picture_brief`, `caption`, `card`, `how` and `mode`. Approaches
  also take `family` and `aka` (may be empty). Use at most 12 words for the
  approach gloss, 22 for the card and 90 for how (70 for a problem).
- `mode` takes `shortfall`, `open` or `check`. A check needs a pinned `scope`.
  Preview warns on a missing mode and uses shortfall. Release requires a mode.
- For the full argument add `found` (110 words), `detail` (350), `facts`
  and `change` (80). A `status: complete` block requires these in both modes.
  Preview also warns about missing card, caption and how. Release requires
  all three even on short entries. Use `related` for comma-separated problem slugs.
- Separate paragraphs within method, detail or change with ` ¶ `. Separate four
  to six facts the same way, each written as `label | value [pin]`.
- `pages` lists comma-separated chapter stems with underscores changed to
  hyphens. A problem with its own illustration can have an empty list.
  Claim every chapter or include it under `pages` in an `@retired` block.
- `@industry` takes repeated `row` keys. Each row has four fields separated by
  vertical bars, in order organisation or machine, approach slug, clause (up to
  12 words) and pins. For work outside the archive, replace the slug with
  `none: ` followed by a plain approach name, for example
  `row: Example | none: spherical tokamak | Operates a spherical tokamak | [Key]`.
  Linked rows appear first. Plain names follow under “Approaches this archive
  does not cover”. Both groups keep their input order and numbered sources.

Pin top, method, every gloss, scope, caption, card, how, found, detail, change,
each fact and every industry row. Use one or more trailing brackets, e.g.
`[report/overview.md:3]`, a line range or a bibliography key
from `notes/publication/references.csv`. The build resolves them against the
input. The audit checks what each source actually supports.

The front page puts the builders table after the cards, followed by common
problems, the method and the long read. All sections remain open on every page.
All approaches currently lists
catalogue entries by family. The full coverage table still needs a reviewed
family, name, coverage category, optional link slug and source per survey row.
Study pages put the names of builders directly below the machine explanation.
### Tests and sources

Approaches and problems may repeat `test: <id> | <link path> | <sentence with pins>`.
A block with any such lines uses all of them in file order in place of its
chapters' test tables. Other blocks keep their original questions and results.
Papers and chapter links follow the tests in both cases.

```text
test: T-42 | records/LAB_RECORD.md | The coil held. [Key]
test: Heat check | report/a.md#what-was-tested | Heat escaped. [report/a.md:1]
```

These are illustrative rows. Use a test number or short name as the label.
The sentence needs at least one resolved pin and at most 30 words, excluding
the pins and label. Both checks apply in previews too. Supply a repository-relative
path, optionally with a heading or line anchor such as `?plain=1#L17`.
For a test spanning several records, separate paths with spaces. The parser
checks the syntax of each path and uses the first for the label's link.
The bare lab record path automatically links a recognised test number to its row.
Without `--repo-url`, repository labels appear as plain text. A local report
anchor such as `report/#comparison` links to the long read in either mode.

## Pictures

Set `picture` to the block slug. In `site_src/pictures/`, supply
`<slug>.svg` and `<slug>.dark.svg` for the explanatory drawing and
`<slug>.card.svg` and `<slug>.card.dark.svg` for its text-free card.
The labelled drawing can fill in for a missing card. The first chapter's
schematic can fill in for a missing drawing. The catalogue caption supplies
both the description and the visible caption on study pages. The illustrator
brief stays out of the HTML. The builder reads no picture text sidecars.
An optional pinned `picture_note:` on an approach or problem appears in italics directly below the drawing caption, on the study page only.

Match view boxes across themes. Use explicit colours, local paths and plain
text. Keep each schematic below 60,000 bytes. Dark sources apply to screens.
Print uses the light drawing.

## Tests and hosting

Run the site tests with pytest from the repository root.
`python -m pytest tests/test_build_site.py -m 'not external' -q`.
The integration checks use the local preview if available. The host configuration
files are suggestions for review. The robots directive belongs in the host's root file.
