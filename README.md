# A Fusion Road Less Travelled

In the age of AI, with Millennium Prize problems dropping like it's duck hunting season, I kept hearing that we should be more audacious in our goals. As a mechanical engineer who follows fusion research, I was aware there are lots of alternative (not flaky) approaches in literature, many from well before the PC era, which could benefit from a second look using modern tools. And so, as an experienced AI wrangler, I decided to venture down those lesser trodden roads and see if I might find any gems. 

Test suites and simulations were built and run locally on my home PC, and using Google Colab units, with the immediate question on each approach - what is the quickest way to disprove the implementation? As such we were able to rapidly, in just a week or two, sweep the field and draw conclusions. The end result - sadly, if perhaps not unexpectedly, all roads were dead ends, and alas I was not able to find a solution to the global energy crisis! But I think the project is still a valuable contribution to the subject. Ultimately, physics remains uncooperative, and appeals to management have been unsuccessful. 

Once all open alternative approaches were exhausted, I turned the project to look at existing commercial implementations that matched the test capabilities we had built up - but staying clear of tokamaks, and only briefly touching on stellarators. These implementations have been strip mined for PhDs over decades, and I felt there was little we could add. However, approaches by companies like Helion, Pacific Fusion, Realta, etc were fair game. Literature review was carried out in parallel throughout the project, with 269 papers covered, and significant errata found. 

Of the remaining approaches then, ignoring those like lasers etc we didn't look at, I'd tip the hat to OpenStar as most likely to light fusion first, and perhaps even produce a useful reactor - above even stellarators and tokamaks. Fable 5.2 agrees, after some discussion. OpenStar's approach is the simplest, that is to say the engineering is the least insane, and though the magnetic doughnuts do not scale up well to higher power levels, you could presumably just build more units. The chamber is simple in shape, the size and spread out plasma make it relatively neutron gentle against the walls, not compact and ultra-harsh, and the magnets become a consumable over time, relatively easy to swap albeit with a question mark over its costing. Of course the actual fusion plasma needs empirically proving, but that is not a unique problem. Go Kiwis!! That OpenStar has only received tens of $millions in funding, whereas companies with seemingly much less promising tech have raised $billions, seems to me a gross misallocation of capital. 

Full writeup is available, more easily browsable, at https://blanch.org/fusion/



## Approaches Tested, by family
- **Magnetic mirrors**
   - Tandem mirror: plain, pumped with sloshing ions, split-ridge plug (Realta Fusion, Novatron, GAMMA 10)
   - Centrifugal or rotating mirror (CMFX)
   - Multiple-mirror and dense linear traps (GDT and GDMT)
   - Figure-eight mirror
   - DRAKON and compensated-bend mirrors
   - Linked mirrors (SLAM, the Qiu linked-mirror design)
   - Diamagnetic "bubble" mirror · proton–boron mirror with alpha channelling

- **Field-reversed configurations and cusps**
    - FRC: static, hollow shell, long ellipse, chain of FRCs (TAE, Princeton Fusion Systems PFRC, LSX, TS-3)
    - Pulsed and merging FRCs (Helion, MSNW)
    - Tormac toroidal cusp

- **Pinches and compact toroids**
    - Reversed-field pinch
    - Spheromak
    - Plasma centre-post torus
    - EXTRAP linear pinch
    - Theta pinch (end-piston and liquid-jet versions)
    - Sheared-flow Z-pinch

- **Liners and pulsed compression**
    - Magnetised liners and MagLIF, including liquid liners (Sandia Z Facility, Pacific Fusion, General Fusion LM26)
    - Plasma-jet targets
    - Electron-assisted traps: ELMO bumpy torus, electrostatic focus, degenerate gas

- **Levitated dipole**
    - OpenStar
    - LDX

- **Unusual fuels**
    - Deuterium–helium-3 and catalysed D–D
    - Proton–boron, the lithium fuels and pure helium-3 (ENN, HB11 Energy)
    - Muon-catalysed fusion (MuFusE)

- A check of our own code, Stellarator: our particle tracking run on the published Wendelstein 7-X coils

## Published designs checked on their own numbers

- **Realta Fusion** (high-field tandem): fuel feed to replace end losses · central heating · helium ash removal · published gain and voltage reproduced.
- **Novatron** (hot-electron plugs): confinement examples reproduced · plug heating budget · room for fuel at the throat · helium exhaust.
- **Helion** (pulsed D–³He): fusion power against radiation loss · electron heating time · energy recovery needed to break even · plasma lifetime needed to repay one fill.
- **Zap Energy, FuZE** (sheared-flow Z-pinch): ion temperature implied by neutron yield · published power example reproduced · time fuel must stay in the hot column.
- **Pacific Fusion** (magnetic implosion): electricity per shot · bank recharge and recovery needed.
- **General Fusion** (compressed magnetised plasma): measured compression heating against ideal.
- **TAE, C-2W** (beam-driven FRC): stored energy against injected beam power.
- **OpenStar** (levitated dipole): duty cycle and net electricity reproduced for both plants · required confinement time · heat storage in the floating magnet · cooling at the dock.
- **Qiu linked mirror / SLAM**: published shift and coil clearance · our own coil set · stabilising magnetic well found and independently confirmed · fusion alphas tracked through it.
- **Wendelstein 7-X** (stellarator, control case): field rebuilt from public coil shapes · particle escape by two tracking methods.

## Why designs fail
Nearly every design we looked at fails for one of a handful of reasons, and usually not the one its inventors worried about. 
- First, helium ash: burning fuel leaves helium behind, and any trap good enough to hold the fuel holds the ash too, until it chokes the reaction.
- Second, the running costs of the trap itself: topping up escaping particles and keeping the electric charge balanced often eats more power than the plant makes.
- Third, the plasma will not sit still: it slips sideways, tilts or swaps places with the emptier space around it.
- Fourth, heat leaks across the magnetic field faster than fusion replaces it.
- Fifth, anything with bends loses its fastest particles at the corners, and those are the ones carrying the heat meant to keep the fuel burning.
- Sixth, pulsed machines either spend too little time at full squeeze to earn back the energy of each shot, or they wreck their own walls doing it.
- Last come the supply problems, such as making enough specially prepared fuel, or turning the exhaust back into useful electricity.



## Simulation methods

- **Wave and instability solvers.** Hot-plasma kinetic dispersion, electrostatic and full electromagnetic, including non-thermal particle populations; a separate solver for edge drift instabilities.
- **Particle-in-cell simulation** on the graphics card (1D in space, 3D in velocity), plus a 2D turbulence box for how edge instabilities saturate.
- **Particle tracking.** Individual ions followed through 3D magnetic fields built directly from coil shapes, both the full spiral and the guiding-centre shortcut, with collisions. Used for fusion alphas in the figure-eight, the linked mirror and W7-X.
- **Slowing-down and diffusion solvers** for how fast particles lose energy and how waves push them around.
- **Coil design searches.** Fitting coil sets (up to 512 loops) to a target field, and hunting for a stabilising magnetic well.
- **Power and plant accounting.** Fuel burn, end losses, helium build-up, and electricity in against electricity out.
- **Recalculating published tables** from companies' and labs' own papers.
- **Hand arithmetic** for first screens in the idea rounds.

Test primarily run on PC with 4060 Ti 16gb GPU, i3-10320 CPU. Google Colab A100 40/80Gb recruited when more GPU memory was required.

## Checking methods

- Every calculation needed a known-answer benchmark, a conservation check, and a finer-grid repeat.
- Forecasts written down before big runs, then scored.
- Councils: several AI models answer the same frozen question blind, then a "kill round" looks for the cheapest fatal objection. 20 councils.
- 7 independent code reviews, 332 separate verdicts.
- 12 of 12 selected calculations reproduced from scratch; 14 release reruns agreed in all 264 comparisons.
- 2,924 source references in the draft checked line by line; 72 needed fixing.
- 2,921 automated tests.
- One record of all 400 numbered tests and 94 decisions, failures included.


## How AI was used

Claude Fable 5.2 and Opus 5.5, GPT Astra 6.3, and Gemini 4 Neon were used together as a team. I can highly recommend this approach - the different models cover each other's blind spots, and they work great as a council. Council was called at major project thresholds - often used with a first pass, critique the work done, try to poke holes in it. Second pass, fresh sub-agent, creative problem solving. All work was done in T3 Code, a most excellent piece of software. Code was double-checked, as were conclusions. 
Different agents had different strengths and weaknesses:
- Fable 5.2: excellent all around, a magnificent project administrator / orchestrator, highly reliable. Awful at writing.
- Astra 6.3: incredible on the pure academic side, for understanding, critiquing and suggesting paths forward. Also, unimaginably bad project administrator, dreadful at prioritisation, with all the test discipline of a golden retriever. 
- Neon: great for creative problem solving, excellent scientific understanding, but a higher rate of mistakes, and overly optimistic in its predictions.
- Opus 5.5: a diligent dogsbody, cheaper but still accurate agent for mechanical code work and summarising academic papers. 

For further detail, see [method chapter](report/method.md) and [workflow figure](report/figures/workflow.svg)


## How to read the report

Start with the [overview](report/overview.md) and the [map of the dossiers](report/figures/dossier_map.svg). Then read [Project killers](report/killers.md) with the [chart of shortfalls](report/figures/gap_scoreboard.svg) to see which limits recur across designs. The [glossary](report/glossary.md) explains unfamiliar terms. See the [figure captions and data](report/figures/captions.md) for the sources behind the drawings.

Open a dossier, such as [the plain tandem mirror](report/dossiers/01_plain_dt_tandem.md), for the assumptions, calculations and evidence behind a particular decision. The [survey map](report/figures/concept_map.svg) shows the ground covered. The [magnetic trap](report/figures/end_cell.svg) and [helium purge](report/figures/pulsed_purge.svg) figures show why opening an escape route for helium can also cost fuel and heat. 

**Everything traces.** 9,839 claims point at a specific file and line, and every file has a checksum.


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


## Errata and source history

The [release notes](CHANGELOG.md#known-errata) identify a wrong table number in a fuel model comment. The [recorded-hash history](report/audit/recorded_hash_history.tsv) traces differences between the source files recorded by earlier runs and the versions available here. Some earlier versions could not be recovered. The [omissions table](WITHHELD.tsv) gives the reason for each withheld file. The [external input list](EXTERNAL_INPUTS.tsv) names the data needed by individual readers.


## Limits

These are calculations. They provide no experimental confirmation or design endorsement. The chapters describe what each simplified model leaves out. Comparisons with published designs use the information available in print, and cannot establish how a particular machine performs. The work has not been peer reviewed.


## Known test failures

Three tests in the original research environment had known failures before preparation for release. None affects a reported number.

| Test | Why it was left |
|---|---|
| `tests/test_t194_bridge.py::test_archive[1]` | The first archived run contains an older launcher. Updating it would change the record of a completed calculation. |
| `tests/test_t194_bridge.py::test_archive[2]` | The second run preserves the same older launcher. Both archives agree with the current run-control module. The external bundles are absent here. |
| `tests/test_t272_score.py::test_live_grid_indices_and_low_share` | A syntax error in the parked T-272 driver stops the import. The driver and this test are held out. |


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
