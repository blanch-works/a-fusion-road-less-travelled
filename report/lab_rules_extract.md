# Laboratory rules cited in the method chapter

## Roles

- **Fable chairs under D42** […] keep going without waiting for prompts and report to the owner in chat. The chair schedules and decides tests alone […].
- **You own:** Physics direction, scheduling, governing derivations, literature reading […], primary physics/math audits, verification, Gate pass/fail verdicts […]. **You also write the numerically delicate physics kernels yourself** (dispersion tensors, pole/continuation handling, anything where a subtle error would poison a finding).
- **Astra 6.3** […] advises only and never schedules or decides. It chaired from about 2026-12-11 to 2026-12-14; the owner's assessment was that it is brilliant at physics and a poor orchestrator. The chair keeps one persistent Astra thread as its analysis desk for work that needs intelligence or many tokens […].
- **Opus 5.5** […] is the workhorse for mechanical work: drivers, plumbing, tests, tooling, record and ledger updates from the chair's packet of facts, commits and pushes, launching and minding runs. The owner's caution: Opus code is often inefficient, so larger or performance-relevant code written by Opus gets a Neon speed check afterwards. […] mechanical coding, records and documentation go to Astra […] instead […].
- **Neon** […] Uses: speed review of code that already exists, short performance-critical coding tasks, writing where that is the cheap option. Speed work follows measurement […].
- **The owner's explainer and discussion desk** is Neon in the […] web UI, prompted by hand and reading the project through the archive […]. Anything Neon writes back lands in the archive and is treated as a delegate's report.
- **Sol** […] on explicit diffs ONLY […]. **Single pass, findings triaged MUST-FIX / SHOULD-FIX / OPTIONAL** […] the orchestrator decides when review is done.

## Choosing and recording tests

- **Before committing a card**, write down the best action from existing evidence, what would change for each plausible outcome, cheaper options including existing results and checkpoints, the strongest competing use of that time, why this test goes first and the stopping point. Check that the proposed setup can resolve the actual uncertainty. If the same engineering action follows either way, defer the refinement. An exploratory exception needs a specific potential application or exceptional payoff, a time limit and a stop rule.
- A different random seed at fixed parameters is a repeat. Score before committing another seed. **At review**, report scientific outcome and spending value separately.
- Never trust a simulation without an exact analytical benchmark, a conservation check (particle/energy/momentum/Poynting closure), and a grid/timestep convergence check.
- **`records/LAB_RECORD.md` is the index of all of it (user, 2026-12-08: every test, blocker and hypothesis is to be documented, passed or failed):** one row per test, blocker, hypothesis or proposal, and decision. Add the row when a test is planned, with the prediction made before the run; fill in result and verdict when it finishes; change a status in place. Rows are not deleted […].

## Independent review

- Give independent reviewers a frozen brief and ask them to disclose prior exposure. Share checked evidence when resolving discrepancies.
- Fable forms its own recommendation before consulting a delegate or council. Use blind briefs for independent forecasts and first critiques. Freeze the available data and record any exposure. Once a discrepancy is identified, share the evidence for targeted resolution.
- **Brief:** Fable writes one self-contained brief […] the decision to be made, verified numbers with file paths, the specific questions, and what would change the decision. **Fable commits its own position in writing first**, before reading any delegate answer (prevents anchoring in both directions). **Blind:** Astra and Neon get the same brief in parallel […] with no sight of each other or of Fable's position.
- **Verification:** every decision-relevant factual claim is checked (code, paper, or a quick calculation) before it counts. Fable then reduces the round to the **verified blockers**: the obstacles and failed gate cases that survived the check, each with its numbers and file keys.
- **When:** whenever Round 1 leaves a verified blocker or a failed gate. **Simple knob changes:** the same machine at a different operating point (mirror ratio, length, boron-to-proton ratio, beta, field shape and flatness). **Practical engineering workarounds** (for example weak RF pilot seeding, tailored beam pitch injection, trim coils, cavity or edge hardware). **Blue-sky "what if" proposals: at least one per blocker is mandatory** […].
- **Discipline:** every Round 2 proposal is tagged `HYPOTHESIS` and carries one sentence naming the cheapest first check that could support or kill it. **Afterwards:** Fable records every proposal in the council's section of the ledger (blocker, proposal, class, proposer, first check), ranks them by the cost of the first check against what they would unlock, and puts the checks it chooses in the work plan. A proposal stays `HYPOTHESIS` until its check has been run.
- […] a 0–3 rating (0 = noise or net-negative, 1 = restated the brief, 2 = useful independent confirmation or a real catch, 3 = changed the decision) […].

## Computing

- The local workstation is the user's everyday PC (4 cores / 8 threads, one GPU). […] **RTX 4060 Ti 16 GB** […].
- **Rule W: every compute start goes through the launcher** […]. **Never start Python compute directly**, pytest included. It starts the job with no window, at idle priority from creation, with thread caps of 2, registers it in the Run Console […]. **One CPU job and one GPU job at most**, machine-wide.
- […] with half the logical CPUs as workers […] four on this machine. In the Run Console the user sets one PC-wide level, Light (2 workers), Normal (4) or Full (all 8), always at lowest priority […].
- **Long runs checkpoint as they go and can be resumed.** Every finished unit of work […] is written to disk at once […]. **Nothing starts while PAUSE is set** […]. A running launched job is frozen while PAUSE is set and carries on when it is cleared; a self-reporting one saves and exits as before.
- Paid compute is closed (D40) until the owner reopens it. Have the job and retrieval path ready before allocation. As soon as each card’s useful work ends, promptly secure and verify its required outputs off the VM, release that runtime immediately and verify the remaining assignments and spend rate. The VM requests release after final verified retrieval or after 15 idle minutes without relay contact.
