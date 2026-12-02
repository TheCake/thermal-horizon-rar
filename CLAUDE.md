# PhysicsResearch — session handoff

Low-acceleration gravity research program run jointly by the user (hfili — sharp,
non-academic, wants first-principles reasoning + numbers, enjoys building) and Claude.
Read [NOTES-horizon-inertia.md](NOTES-horizon-inertia.md) (the lab notebook, chronological
with retractions), [TODO.md](TODO.md) (priority queue), [PAPER-DRAFT.md](PAPER-DRAFT.md).

## CURRENT STATE (2026-12-02, DR4 day — read this, then LOG.md, then the DIARY.md head)

**The day in one line:** the DR4 credence map was signed and made public before
the release: DR4.md §9A, commit **84f9de6**, signed 10:11 CET, pushed 10:12 CET,
release announced for 12:00 CET, no DR4 data read. anomaly-real **35**
(re-anchored from 53 on the author's delegated call: "whatever you think is
correct"), mechanism **8**. main = origin/main: Paper 1 0.20, Paper 2 0.13 (the
0.19 / 0.12 analyses with the credence sentence set to the signed 35) and
corrections #22–#24 are public on GitHub. The signed plan is on Zenodo as its
own record (**24745744**, DOI 10.5281/zenodo.24745744, created 11:19:59 CET, 40
min before the release). The PAPERS record is NOT updated yet (22837688 v1.3
still shows Paper 1 draft 0.13).

**What §9A binds (read it before touching DR4).**
- Any change to §9A is a dated amendment committed alone, before the DR4 data
  it concerns are read. Signed is signed.
- **No DR4 table is queried, row counts included, before the Test 0 counting
  rule is committed AND pushed** (window numbers, efficiency floor, flag list,
  efficiency correction, conversion to the model's axis, the list of published
  DR4 companion statistics already read). Written from the DR4 documentation;
  due **2026-12-31**; without it Test 0 = POWER-FAIL.
- Test 0 keeps the August bars (0.20 / 0.26) and is read in two conventions
  (host rate; the model's companion-fraction axis); a letter needs both. The
  rule withholds the DOWNWARD letter in the outcome we expect (host 0.29–0.32),
  so **both readings are reported side by side**, the August wording alone
  included (it would pay −9).
- First reading = DR4 companion labels on the frozen 14,071 pairs (28,142
  stars), no DR4 kinematics: LOW +2 / HIGH −9 / otherwise 0. Forecast on record:
  LOW 0.07, HIGH 0.05, UNRESOLVED-CARRIED 0.48, POWER-FAIL 0.40.
- Chain (Tests 0/3/4) from 35: DETECTION +15/+10/+6 (Test 4 supports),
  +10/+6/+6 (silent), 0 (contradicts); LIMIT −3/−3/−10; NULL −18; a small
  resolved amplitude, an unnamed outcome, a STOP = 0. DETECTION = Paper 1's
  registered threshold (α ≥ 0.5 and 25 units, pooled clean strata, each
  quartile nonzero). Test 3 always carries an undetected-companion parameter.
- The +2 advance lapses **2027-06-30** unless Test 3 has returned a letter on
  DR4 kinematics. Tests 3 and 4 need their own registrations before any DR4
  kinematics are read.
- Every DR4 result is published with its archive job ids and creation times.

**Independent timestamps of the signed text.** Software Heritage
swh:1:snp:5f338b3f5f442ba16bc21f116d06b827ea2b059a (visit 09:12:44 UTC);
Wayback 20261202091241 (raw DR4.md at the commit) and 20261202091252 (commit
page); the August text before the push: Wayback 20261202084520. Zenodo record
24745744 (created 10:19:59 UTC; its file has the sha256 of `git show
84f9de6:DR4.md`, 23923516…911a; local copy
colleague_package/DR4_preregistration_2026-12-02.md).

**Zenodo by API (new today).** The author created a personal access token
(private/zenodo_token.txt, git-ignored; never print it, never commit it) and
asked Claude to deposit. Tool: private/zenodo_deposit.py (`--dry-run`, draft,
`--publish`, `--discard`; its state file is private/zenodo_deposit_state.json and
holds the plan record). It is written for the plan record; v1.5 of the papers
record needs a "new version" variant. Publishing is permanent: draft, read back,
then publish, and only on the author's go.

**THE QUEUE NOW (supersedes the 10-30 queue below; items 1, 2, 3, 6 there are done).**
1. DONE 12-02 11:20 CET: the standalone Zenodo record of the signed plan
   (24745744; ZENODO-STEPS.md Section 10 carries the verification).
2. Read the DR4 documentation, data model, known issues → write, commit, push
   the counting rule → only then the 28,142-id lookup → Test 0 in both readings.
3. Papers: DONE 12-02 the credence sentence (P1 §10.3 → draft 0.20, P2 §10.4 →
   draft 0.13; cold read adopted, eight suites pass, MNRAS tex regenerated).
   Still owed: Zenodo v1.5 of the papers record (ZENODO-STEPS §9; needs the
   author's go to publish) and CITATION.cff → v1.2.0.
4. MNRAS submission (MNRAS-SUBMIT.md), the author's call on timing.
5. Owed: literature sweep at source (Brodie's Zenodo deposit; Tuveri & Cadoni
   arXiv:1904.08209; the arXiv export API returns 403 here). (The §5.4
   annotation's odd-looking "86-86% / 83-83%" was checked 12-02 against
   data/stage11g_censusmatched.txt: band 85.8–85.9%, overshoot 82.6–82.7%;
   correct to rounding, no amendment needed.)

**Traps met today.** Keeping a bar's number while changing the quantity it is
applied to is moving the bar (trap #36 again). A "can only withhold" rule has a
direction: state it. The grok CLI login had expired in the morning (an
Opus-model agent ran the attack on the map instead; never describe that as a
Grok read); the author re-authorized it at about 11:15 CET (grok 1.0.98, login
checked from an empty directory), offered for validation: first use = the
attack on the counting rule before it is committed. Never put the author's
email in a request header. Signed text with a loose sentence stays as signed:
§9A.3 says the two-convention condition makes both letters hard to reach,
§9A.7 says LOW is as reachable as before; 9A.7 is the accurate one, the rule
is unambiguous, no amendment.

## STATE AT 2026-10-30 (the science below stands; credence, clocks and queue are superseded above)

**The day in one line:** the author returned after twelve days to a repo frozen at
the P1 0.18 seal; this session re-reviewed the whole program with seven agent
lanes, found and corrected a convention error in the perpendicular census
(**correction #24**, pre-registered before the fix), re-anchored the DR4 plan,
and left every outward step staged for the author's clicks. Nothing pushed.

**Clocks.** Gaia DR4 = **2026-12-02 12:00 CET** (ESA, re-verified 10-30; archive
down 11-25 → 12-02; the draft data model is public, the known-issues page is
not). DR4 pre-sign session proposed **Fri/Sat 2026-11-13/14**; Zenodo protocol
deposit by 11-20. MNRAS submission waits only for the author's read + clicks.

**Where the science stands.** anomaly-real **53 (HELD, re-anchoring pending —
the author's call, three parked decisions in DR4-CREDENCE-MAP-DRAFT.md R5)**;
bath-mechanism conditional **8**. Binary leg (P1 0.19): full-sample amplitude
0.52/0.59 at +8.0/+8.8 as two-realization means (0.44–0.70 individually),
trading against the companion fraction (zero at face-value 0.35; 0.70–0.91 at
0.10); clean strata exclude α ≥ 0.5 by 13–34 as the companion-prior MARGINAL of
a ladder (2.6–20 at the 0.10 node; 21–44 at 0.20; 35–67 at 0.35; full
amplitude preferred with no companions — stage11h); the perpendicular census is
now a MILD BAND EXCESS (9 observed vs ≈4.2–4.3 expected at s ≥ 6 kAU, P ≈ 0.03,
overshoot as expected, companion-conditional in the direction opposite to the
amplitude trade — stage11g; the (band, cliff) pair, its curve and the 8-series
census legs RETRACTED). Galaxy side (P2 0.12) unchanged in substance: c₁
bootstrap 0.335 +0.344/−0.314 (P(λ>0) 0.86), hier a₀ 1.054–1.134e-10, the
dissident dwarfs stand; Alcock 2026 cited as a rising-a₀(z) corroboration
(re-analysis of the same MUSE-DARK bins). F 0.5 unchanged (Zenodo 22923373).

**Correction #24 (today).** The 7K-b census compared the wide-only count (s ≥ 6
kAU: 9 band / 2 overshoot, data/ceiling_pairs.csv) with a model expectation
summed over ALL FOUR separation bins (78–86% of it from the excluded bins); the
mismatch was in the 2026-07-27 pre-registration itself and survived rounds 54
and earlier because they reproduced arithmetic, not convention. Found by this
session's fresh re-computing review of P1 (a fork), confirmed at code level,
PREREG-FIX24.md committed before any fix code (1017cfb), stage11g implemented
and committed before the run, amendments A1 (identity reference: the committed
7kb output predates the A8 CS=2.0 wave by seven hours) and A2 (a verifier
cancellation defect, trap #23 again) each committed alone; run 3 = the record.
P1 → **draft 0.19**; ledger surgery + six-gate audit; DR4.md §5.4 annotated;
PAPER.md errata E5 (#22/#23, which the 0.18 pass had owed) and E6 (#24).

**Also today.** P2 0.11 → **0.12** (converged 4z/5m numbers, P1 cross-references
to the corrected world, Alcock, the register queue; paper2_figures.py repaired —
it had failed on every clone since 10-13 and its Fig 5 control row was
mislabeled). calcs/render_paper.py = the general P1/P2 PDF renderer with a
fidelity gate (Edge 156 prints detached: the script polls for the file).
NOTES caught up (six missing entries 09-22 → 10-18). Repo hygiene (.gitignore
+ .git/info/exclude; untracked count 423 → ~95, the remainder = archival cubes
and stage outputs for the author's call). README refreshed to the corrected
world and cold-read-adopted. Literature delta #6: nothing scooped; Pasquini+
2026b (65 bound Newtonian orbits; their unfit pairs read as disrupted) and
Chae 2026 (rebuttal of Saad & Ting) entered P1; Flynn corpus v2 corrected
(our use was structural); ≥9 Zenodo "DR4 prediction" deposits now key to
Boufourou's zones. CLAUDE.md split: this file = state + rules; the verbatim
narrative moved to CLAUDE-HISTORY.md (hash-verified).

**THE AUTHOR'S QUEUE (in order; each a click or a one-reading decision):**
1. **Read P1 0.19** (abstract; §6.1; §6.3 ladder; §8 census rewrite) and P2 0.12.
2. **The credence call** (DR4-CREDENCE-MAP-DRAFT.md R5: accept R43's
   HOLD-53-RE-ANCHORED; set the post-#22/#23 binary-leg adjustment, direction
   down, "none" allowed; the #24 effect = small anomaly-down). P1 §10.3 now says
   the number is held pending re-anchoring; edit it if the number moves.
3. **Push** (main is 70+ commits ahead of origin/main; the public code still shows
   the pre-correction model — the honesty rule argues for pushing promptly).
4. **Zenodo v1.5** (ZENODO-STEPS.md §9: render both PDFs with calcs/render_paper.py,
   hashes machine-to-machine, "New version" on record 22837688, CITATION.cff →
   v1.2.0).
5. **MNRAS submission** (MNRAS-SUBMIT.md: ScholarOne click-path; cover letter v5
   cold-read-adopted; the APC waiver via OUP's form in the same sitting; confirm
   the model ids in REPRO.md §5 first — corrected 2026-11-06, it now names Fable 5
   for 2026-07..10, Fable 5.1 from 10-30, Opus-class reviewers; OUP requires versions).
6. **The DR4 pre-sign session** (draft map v2 → the author's pass → Grok attack →
   sign; checklist inside the draft; hard deadline 12-02).
Parked by the author: outreach (spent until a journal stamp), Boufourou letter,
Chae letter, Paper 3 circulation.

**Standing rules added today.** Never sign a census-style comparison without a
like-for-like check of the DATA and MODEL selection ranges (trap #36: the
convention of a registered statistic is a gate, not a comment). On this Windows
11 box `wmic` is gone: find processes with `Get-CimInstance Win32_Process`;
never launch a second run while the first still holds the output file (two runs
collided today and both were killed). Edge headless (156+) returns before the
print finishes: poll for the file. A verifier that computes an upper tail as
1 − lower sum fails at 1e-8 tails (trap #23, fifth appearance).

## Environment
- Windows 11, PowerShell. Python is `py` (NOT `python`). Installed: numpy, scipy, sympy,
  astropy, cupy-cuda12x[ctk] — CUDA kernels compile and run on the RTX 5090 (fp64 ~1.6
  TFLOPS; 1e6-binary population ≈ 10–70 s depending on force mode).
- Large datasets are gitignored; re-fetch: SPARC (Zenodo 16284118 → data/sparc/), EDR3
  binaries (Zenodo 4435257 → data/edr3_binaries.fits.gz, 1.4 GB), El-Badry-Rix 2018
  (VizieR TAP → data/widebinaries_elbadry_rix2018.csv). Scripts in calcs/ document exact URLs.
- `private/` is gitignored context (project origin documents); do not commit or publish it.
- Agents: literature scouts on `sonnet` (haiku garbled arXiv IDs seven times in the record;
  every ID/number a scout reports is verified at its source page before use); heavy
  reviews and re-derivations on the default model; the physics/code stays in the main loop.

## Discipline (this project's identity — keep it)
- Every result gets a validation gate before trust; every claimed number has a script.
- Record-keeping (user directive 2026-08-05): [LOG.md](LOG.md) is the plain program
  log — ONE short line per stage ("did -> found"), added in the same commit as the
  stage's verdict. Keep NOTES entries lean; no verbosity. PAPER.md stays FROZEN
  between author-called rewrites — stages are absorbed into the paper only when the
  author calls a rewrite, never per stage.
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
- [LOG.md](LOG.md): one line per stage, chronological. [DIARY.md](DIARY.md): newest-first working
  diary — don't-redo lists, trap fingerprints #1–#35, the current fork in plain terms.
- [NOTES-horizon-inertia.md](NOTES-horizon-inertia.md): the lab notebook (every stage, every retraction).
- [LEDGER.csv](LEDGER.csv) + [LEDGER.md](LEDGER.md): every headline number with script, output, status;
  `py calcs/stage6q_worldtable.py` = the six-gate audit. [PREDICTIONS.md](PREDICTIONS.md): the signed
  prediction ledger (append-only annotations). [TODO.md](TODO.md): the long-form queue (items 27–32 live).
- Papers: papers/paper1_wide_binaries.md (0.20), paper2_rar_coefficients.md (0.13), paper3_mechanism.md
  (not for circulation), paperF_hubble_meter.md (0.5); style contract papers/STYLE.md; the frozen
  internal record PAPER.md (body frozen at v4.0, ERRATA block E1–E5 at the top).
- DR4: DR4.md (the day-one plan v2 + §9A, the credence map signed 2026-12-02 in 84f9de6);
  DR4-CREDENCE-MAP-DRAFT.md (the superseded October draft; local-excluded, kept for the record).
- Reproduction: REPRO.md, calcs/fetch_inputs.py, data/MANIFEST.sha256, requirements.txt.
