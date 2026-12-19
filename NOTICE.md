# Third-party notices

The [licence map](LICENSES/README.md) covers the project’s own material. The papers, source archives, software packages and original images named below remain with their authors. Reading a file may require obtaining it separately from its source.

## Coil and field data

The W7-X field calculation reads the CurveXYZFourier layout used by SIMSOPT. The coil file entered `hiddenSymmetries/simsopt` at `4dc3a3a`. The study fetched it at `05258a6` with the same digest. The project implements its own reader and supplies calculated field and orbit results. The original coil file and upstream code are omitted. The [archived MIT licence](LICENSES/SIMSOPT-MIT.txt) matches the digest recorded for the fetched version. The upstream software notice follows.

```text
MIT License

Copyright (c) 2023 Simsopt contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

Gaur et al., *SLAM-A*, version 1, 5 October 2026, [doi:10.5281/zenodo.23158823](https://doi.org/10.5281/zenodo.23158823), [CC BY 4.0](LICENSES/CC-BY-4.0.txt). The calculations sampled coil geometry and magnetic fields and computed summaries and clearances. The field input matches the archive member `GVEC_f67/coils/SLAM-field-09-09-26_2.h5`. The original archive, individual members and field and equilibrium files are held out.

## Literature inputs and limits on reuse

Nine readers identify the external input on their first line. Ten readers have recorded checksums, so changing a comment would break a byte check. The [external input table](EXTERNAL_INPUTS.tsv) gives those ten notices, sources and terms. It also credits the dataset behind two derived results. Obtain the inputs separately.

The [published input table](PUBLISHED_INPUTS.tsv) identifies numerical inputs by file, field, value, [source key](notes/publication/references.csv) and locator. For figure readings the value column counts distinct documented readings. The same readings can appear in both a driver and a result. JSON fields use slash-separated paths with array indices starting at zero. The MARS driver uses line number and position among the six currents, starting at zero. A value reused in a calculation is listed at its input. The archived dipole comparison retains short labels beside its input values. The papers, full text extracts, figure images and source tarballs are omitted.

| Source | Use and disposition |
|---|---|
| [H. Qiu et al. (2026), A Novel Linked-Mirror Device for Fusion](https://arxiv.org/abs/2610.33529v1), Figs. 9 and 15 | T-340 reports marker positions and reading uncertainty. T-373 samples two survival curves. The preprint carries [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). The original images are omitted. |
| [I. E. Ochs et al. (2022), Phys. Rev. E 106, 055215](https://doi.org/10.1103/PhysRevE.106.055215), Fig. 3 | The thermal routine normalises the shape to 300 keV and extends the tail with a Sikora–Weller / Nevins–Swain ratio. |
| [R. Farengo, P. N. Guzdar and Y. C. Lee (1988)](https://doi.org/10.1063/1.866943), Figs. 1–2 | T-139 stores approximate comparison values in its driver and result. The 53 calculated rows are the laboratory’s own. |
| [Graham et al. (2022)](https://doi.org/10.1038/s41467-022-30561-8), figures 3 and 5b | Daniel B. Graham, danbgraham/anomres: Initial release, v1.0.0 (2022), [Zenodo 6370048](https://doi.org/10.5281/zenodo.6370048). T-159 and T-212 report this laboratory’s calculations from Figure5data.mat and Figure3data.mat respectively. The record is marked Other (Open). The dataset itself is not redistributed. |
| Simpson et al. (2026), first manuscript and journal version, tables 2–3 and 5–9 and equation 9 | The journal article carries CC BY-NC-ND terms. The comparison uses cited numerical inputs. The article and table images are held out. |
| Bosch and Hale (1992), table VII, and the rate fits cited in the fuel model | The code uses published coefficients. See the [table reference correction](CHANGELOG.md#known-errata). |
| Fahrbach et al. (1981), INTEREX tables II and III, Slough (1995), table I, and the sources cited alongside individual numerical inputs | The calculations use selected parameters. Citations identify the source of each value. |

Other external inputs include the Pratt and Horton paper, linked-mirror papers and reports on plasma loss and decay. The original PDFs and local text conversions are held out. References to published designs identify the calculation being examined. They imply no endorsement by the original authors.

## Citation metadata

The release checks use the unmodified [Citation File Format 1.2.0 schema](https://github.com/citation-file-format/citation-file-format/blob/1.2.0/schema.json) by [Stephan Druskat and colleagues](https://doi.org/10.5281/zenodo.5171937). Copyright © 2016ff. The Citation File Format Contributors. Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The schema is kept with the private tests and is omitted from this distribution.

## Catalogue drawings

The laboratory drew the catalogue illustrations. The levitated dipole follows the plant layout described by Simpson et al. in Figures 1 and 9 and section 2.2.7, with dimensions from Figure 13 of the preprint. The [drawing code](scripts/dipole_section.py) describes the simplifications. No published figure is reproduced.

## Dependencies

Some illustration proofs use Pillow and Inkscape, installed separately.

Install NumPy, SciPy, Matplotlib, h5py, psutil and NVIDIA Warp separately as needed. Their distributions carry their own notices. The research record identifies h5py 3.16.0 as BSD-3-Clause and NVIDIA Warp as Apache-2.0. No dependency distribution or external source tree is bundled. The reference kernels used by the tests are copies of this project’s own code.
