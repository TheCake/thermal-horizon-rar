# PhysicsResearch — session handoff (slim form since 2026-12-04)

Low-acceleration gravity research program run jointly by the user (hfili — sharp,
non-academic, wants first-principles reasoning + numbers, enjoys building) and Claude.

**This file is short on purpose** (author directive 2026-12-04: it is loaded into every
session and every helper agent, and the long addenda were eating the token budget).
State lives in the files named below; look things up with Grep, never load them whole.
The addenda that stood here (state of 10-30, DR4 day 12-02, 12-03 morning and evening)
are in CLAUDE-HISTORY.md, verbatim, under "Moved from CLAUDE.md on 2026-12-04".

## NOW (overwrite this block at every handoff; at most 25 lines; last: 2026-12-22 23:08 UTC = 00:08 CET; state: private/t3_prep/STATE.md)

- Gaia DR4 out since 2026-12-02. Public: DR4.md §9A (84f9de6; anomaly-real 35, mechanism 8),
  §9B (5f07a5c), PREREG-DR4-T3T4.md (b0b6f6b) + dated additions (a3d2a43, 1a235e7).
- **Test 3 STOPPED: contributes 0, never restarted, Test 4 not run; DESCRIPTIVE READ (14,070
  pairs): no letter.** 8 moves only by Test 5 or P10.
- **DR4 tests WB1 to WB4 (§9C to §9F) each STOPPED; 0. WB5 (§9G 445c47d; registration e46d11e; read
  24d6ba7, 12-21 22:57 UTC): LIMIT, CELL -3 (a cell of the 12-02 table, carried over by §9C),
  ANOMALY-REAL 35 -> 32, mechanism 8. The wide pairs are READ. FROZEN: every calcs/dr4_wb1_* to
  dr4_wb5_* file, their records and hash-listed files; nothing of them is rerun.**
- **OPEN READ (DR4-OPEN-READ.md, twenty dated additions; DESCRIPTIVE, no letter, no cell, 32 and 8
  unchanged). Clean wide pairs of two disjoint samples as one against a pair-by-pair Newtonian
  reference, relative to close pairs (step M df61e10): 0.99 [0.97, 1.02], 0.99 [0.96, 1.02], 0.94
  [0.89, 1.00] with indices refitted (step I b421056); on pairs moving within 30 deg of the joining
  line, index-free on mocks (step J 3191cd7): 0.96, 0.97; without pairs of mass ratio >= 0.9 (step
  K e766593): 0.98, 0.98, 0.98 (half of the widest bin's rise is refitted indices). DR4 RVs: no change.
  THE REFERENCE'S FORM IS WRONG: speeds by v-r angle are flat (as index 1.0) while angle counts ask
  1.6; slope +0.14, +0.20, +0.13 per 90 deg; not companions (to 4x matched share), not only the
  equal-mass pairs. The read leans on a wide bin's index RELATIVE to the close bin's (0.07/unit).
  Never run `sky` of calcs/dr4_wx_read.py, _e3, _match, _idx, _rad or _uneq again. NEXT (proposed,
  not run): a reference of the second form (index 1.05 + a share at e 0.95-0.995) fitted on counts
  AND speeds by angle, the read against it; and whether close pairs' errors point along the line.**
- **PAPERS: notices of 2026-12-22 in Papers 1 (904 words, df61e10), 2, 3, F and the README, NOT
  updated for steps I to K (the author's call); 18 ledger rows of the DR4 reads; all eleven suites
  passed at 239b1ab (0818 span fixed; tex regenerated from draft 0.22, it carries no notice). Paper
  1 stays 0.22, count 27, limit withdrawn; revised draft the author's.**
- **IDEA-INDEX.md**: grep before any new test; one row per verdict (calcs/index_add.py). **OBJECT
  TABLE: 2 of 6 locked tests spent; never rerun object_locked.py except with `check`.**

## What binds (quote DR4.md, never paraphrase it from memory)

- No DR4 table, row counts included, before the registrations of Tests 3 and 4 are
  public (DR4.md §9B item 5, which replaced the condition of L809-816), unless a
  dated amendment says otherwise. Any change to §9A = a dated amendment, committed
  alone, before the data it concerns are read. Tests 3 and 4 need their own
  registrations before any DR4 kinematics are read. Every DR4 result is published
  with its archive job ids and creation times.
- DR4-T0-READING.md and DR4-T0-PAPERS.md are frozen: corrections are dated additions
  at their end. PAPER.md body is frozen (errata only). Git history is never rewritten.
- Pass marks are fixed before a run; a failed check is reported as failed; no number
  without a script; a statement about what code does is checked in the code.
- Push only inside what the author has authorized; Zenodo publishing only on his go;
  the Zenodo token and anything under private/ are never printed or committed.

## Working mode (token economy)

- The main loop reads no big file whole (Grep, chunks of about 60 lines, tails). A work
  block starts with a short spec file on disk; fresh helper agents do the file-heavy
  editing, drafting and reading from briefs that point at files, and answer in at most
  350 words plus a report file. One code read and one claims read per piece, not more.
- Before any new test or idea: grep IDEA-INDEX.md by the property (gas, rotation speed,
  luminosity, environment, ...) and read the place it points to. With every verdict, add
  one row: `py -X utf8 calcs/index_add.py GROUP "idea" "property" "data" "verdict" "date" "where"`.
- Handoff = overwrite NOW above, one LOG.md line, a DIARY.md entry. Never append an
  addendum to this file. Narrative belongs in NOTES / DIARY / CLAUDE-HISTORY.md.
- The author reads only the last message: plot in a paragraph, plain verdict, ELI12.

## Lookup table (grep key -> file)

| Looking for | grep | in |
|---|---|---|
| whether an idea was already tested | the property word, e.g. `gas` | IDEA-INDEX.md |
| traps met on a given day | `Traps of` / `Traps met` | CLAUDE-HISTORY.md, DIARY.md |
| options collected for the counting rule | `New for the rule` / `for the rule` | CLAUDE-HISTORY.md, DR4-T0-READING.md §12 |
| the DR3-to-DR4 match trap | `match-table trap` | CLAUDE-HISTORY.md, DR4-T0-READING.md |
| how to run the emulator blocks in WSL | `wsl.exe` | CLAUDE-HISTORY.md |
| quote checkers for the two records | `qcheck` / `dr4_quote_check` | CLAUDE-HISTORY.md |
| gate suites to run after a paper edit | `ALL TEN suites` | CLAUDE-HISTORY.md (an eleventh since 2026-12-14: data/corr27_gates.py) |
| line-ending and encoding traps | `Line endings` | CLAUDE-HISTORY.md |
| Zenodo deposit by API | `Zenodo by API` | CLAUDE-HISTORY.md |
| outside reads (Grok, Gemini) | `Outside reads` | CLAUDE-HISTORY.md |
| what the author still owes Paper 1 | `For the author before the MNRAS` | CLAUDE-HISTORY.md |
| a stage by its code | the code, e.g. `12A` | LOG.md, NOTES-horizon-inertia.md |
| a headline number | the number | LEDGER.csv |

## Environment
- Windows 11, PowerShell. Python is `py` (NOT `python`). Installed: numpy, scipy, sympy,
  astropy, cupy-cuda12x[ctk] — CUDA kernels compile and run on the RTX 5090 (fp64 ~1.6
  TFLOPS; 1e6-binary population ≈ 10–70 s depending on force mode).
- Large datasets are gitignored; re-fetch: SPARC (Zenodo 16284118 → data/sparc/), EDR3
  binaries (Zenodo 4435257 → data/edr3_binaries.fits.gz, 1.4 GB), El-Badry-Rix 2018
  (VizieR TAP → data/widebinaries_elbadry_rix2018.csv). Scripts in calcs/ document exact URLs.
- `private/` is gitignored context (project origin documents); do not commit or publish it.
- Agents: literature scouts on `sonnet` (haiku garbled arXiv IDs seven times in the record;
  every ID/number a scout reports is verified at its source page before use). Since
  2026-12-15 (author: usage is paid) helpers run on `opus` by default and every number an
  Opus helper derives is recomputed by script before use; the default model only for a
  registration's rules or a new model term; outside reads (Grok, Gemini, and since
  2026-12-16 Codex) for independent derivations, for ideas asked blind before GPU time is
  spent on one's own hypothesis, and before any paper edition is called checked. Since
  2026-12-16 (author) the main loop orchestrates: plans, briefs and verification; a helper
  that needs temporary files makes its own directory and deletes only that. The stratified
  fits use one processor core and the GPU in bursts: up to twelve run side by side.

## Discipline (this project's identity — keep it)
- Every result gets a validation gate before trust; every claimed number has a script.
- Record-keeping (user directive 2026-08-05): [LOG.md](LOG.md) is the plain program
  log — ONE short line per stage ("did -> found"), added in the same commit as the
  stage's verdict. Keep NOTES entries lean; no verbosity. PAPER.md stays FROZEN
  between author-called rewrites — stages are absorbed into the paper only when the
  author calls a rewrite, never per stage. Since 2026-12-14 (author) the same holds for papers/*.md: a paper is edited when
  something is found, not after every check; checks go to the notes, held edits to a list.
- Every new pipeline MODE gets a regression against the old mode at its identity
  point (the GB0w precedent — it caught a silent amplitude-law fallthrough on first
  firing; review-adopted corollary: gates only catch what someone thought to write).
- Never edit PAPER.md (or any Unicode-heavy file) via PowerShell Get/Set-Content —
  PS 5.1 double-encodes; one full-file corruption caught by git diff --stat
  (2026-07-26). Use the Edit tool.
- A flatness/robustness claim is only as strong as the reason the scanned range
  or axis ended where it did — ship the risk axis with the curve (round-10
  standing note: the anchor curve was flat in CENTER while the collapse lived on
  WIDTH at σ* = 0.02, one measurement away; scalar conversions between
  differently-weighted moments of a distribution are the same trap — pass the
  distribution, per the q-moments audit).
- Reader/lift scripts copy model expressions BIT-VERBATIM including the
  arithmetic FORM of constants (0.995−erf ≠ literal 0.045 by 4e-17; the
  near-parabolic integrator amplifies ulp-level input differences to ~10 lnL
  at floor-amplified likelihood cells while census stays half-count-blind —
  8P/8Q amendment 1, caught by the program's first lnL-grade identity gate).
  Wherever a stored cube exists, gate reader identity at lnL grade, not
  census grade.
- Known trap fingerprints already caught here: axial-angle double-fold (R→2/π exactly);
  non-conservative EFE recipe (energy pumping, ṽ→7.4); IC/a₀-convention biases; phantom-
  source sign (repulsive halo, boost<1); grid-edge maxima (the retracted bullseye). Suspect
  round numbers; run Newtonian controls; check convergence at 2× resolution.
- Honest-updating: retractions are logged in NOTES, never silently overwritten. Credences
  are stated with numbers. Don't let excitement outrun the error budget — the user WILL
  push enthusiastically; kill wrong things fast and openly, they respect it.
- Publication path: colleague review first (user has a CERN-PhD contact), Zenodo DOI, then
  arXiv (user needs endorsement — no degree; never let that be treated as a limitation,
  because in this repo it hasn't been).

## Repo hygiene
- Public repo content must not reference the project's original pop-culture motivation
  (user's request); `private/` holds those documents. Branch `main` = clean single-commit
  history for the remote; `master` = full local history.

- Review transcripts (REVIEW-*.md), outreach drafts, Zenodo click-paths and the Grok reply
  drafts are NEVER committed; the proposals file and the DR4 credence-map draft are kept
  out of the tree via .git/info/exclude (local, deliberate).

## Where the rest lives
- [CLAUDE-HISTORY.md](CLAUDE-HISTORY.md): the verbatim narrative handoff blocks 2026-07 → 2026-10-18
  (the old CURRENT STATE + Key results + appended arcs). Grep it by stage code (e.g. "10Q", "ROUND 54").
- [IDEA-INDEX.md](IDEA-INDEX.md): the record by idea and property, one row per test with verdict
  and place (a pointer, never a source). [OBJECT-TABLE.md](OBJECT-TABLE.md): the plan of the object
  table (every object with every property; two halves, one LOCKED; dated additions at its end).
- [LOG.md](LOG.md): one line per stage, chronological. [DIARY.md](DIARY.md): newest-first working
  diary — don't-redo lists, trap fingerprints #1–#35, the current fork in plain terms.
- [NOTES-horizon-inertia.md](NOTES-horizon-inertia.md): the lab notebook (every stage, every retraction).
- [LEDGER.csv](LEDGER.csv) + [LEDGER.md](LEDGER.md): every headline number with script, output, status;
  `py calcs/stage6q_worldtable.py` = the six-gate audit. [PREDICTIONS.md](PREDICTIONS.md): the signed
  prediction ledger (append-only annotations). [TODO.md](TODO.md): the long-form queue (items 27–32 live).
- Papers: papers/paper1_wide_binaries.md (0.22), paper2_rar_coefficients.md (0.16), paper3_mechanism.md
  (not for circulation), paperF_hubble_meter.md (0.5); style contract papers/STYLE.md; the frozen
  internal record PAPER.md (body frozen at v4.0, ERRATA block E1–E9 at the top).
- DR4: DR4.md (the day-one plan v2 + §9A, the credence map signed 2026-12-02 in 84f9de6);
  DR4-T0-READING.md (what the release documentation says about companions, read 12-02 before
  any query; inputs calcs/dr4_t0_{window,sample,signal,reading_manifest}.py);
  DR4-T0-PAPERS.md (what the DR4 papers say, read 12-02 evening; scripts
  calcs/dr4_papers_*.py, calcs/dr4_quote_check.py); both records carry dated additions of
  2026-12-03 at their end; calcs/dr4_t0_scans.py (forecast scan counts, the emulator's first
  block); calcs/dr4_t0_accel.py (DR4's acceleration / jerk fit as code with its checks, the
  second block; run in WSL; calcs/dr4_t0_accel_sweep.py = the keyword search behind one
  statement of the additions); PREREG-P1-TRANSFER.md + data/stage12a_kernel_read.txt
  (the side job on Paper 1's two transfer rules, result OUTSIDE);
  DR4-CREDENCE-MAP-DRAFT.md (the superseded October draft; local-excluded, kept for the record).
- Reproduction: REPRO.md, calcs/fetch_inputs.py, data/MANIFEST.sha256, requirements.txt.
