# PhysicsResearch — session handoff

Low-acceleration gravity research program run jointly by the user (hfili — sharp,
non-academic, wants first-principles reasoning + numbers, enjoys building) and Claude.
Read [NOTES-horizon-inertia.md](NOTES-horizon-inertia.md) (the lab notebook, chronological
with retractions), [TODO.md](TODO.md) (priority queue), [PAPER-DRAFT.md](PAPER-DRAFT.md).

## EVENING ADDENDUM (2026-12-02, updated 22:45 UTC — the PC may be moved at any time; read FIRST)

Public on origin/main, in order: **c7090bc** (the stage 12A result, 21:56 UTC),
**d23997d** (the DR4 papers record, 22:39 UTC), **119d3a6** (the forecast scan
counts, 22:43 UTC), then the handoff commit that carries this text. Nothing of
today's work is left uncommitted. Still no DR4 table queried. Nothing is running on
the GPU and no agent is running; the PC can be switched off without losing anything.
**Two lines of work, do not mix them up when reporting:** the DR4 MAIN LINE (papers
record → emulator → counting rule PREREG-DR4-T0.md, due 12-31 → lookup of the
28,142 stars → Test 0) and the SIDE JOB on old EDR3 data (stage 12A → correction
number 25 in Paper 1, which blocks only the MNRAS submission, nothing on DR4).
**NEXT, main line:** the emulator's second block (the linear acceleration / jerk
fit, which decides 69% of the model's wobble variance), then the orbit fit with
BIC, route 2's gate and filters, the options under rule 7; then the rule.
- **Stage 12A is DONE and public (c7090bc): OUTSIDE** [B1 FAIL; B2 pass; B3 FAIL;
  B4 FAIL; B5 pass]. Side job on OLD EDR3 data, NOT DR4: Paper 1's full-sample fits
  under the newer transfer rule (PREREG-P1-TRANSFER.md, 5f4d3d3; run 18:10:47 to
  21:54:31 UTC; data/stage12a_kernel_read.txt). Amplitude / margin over Newton, means
  over the two realizations, older → newer: simple 0.521 / +8.05 → 0.642 / +9.95
  (shift +0.121 against a bar of 0.11), occupation 0.594 / +8.77 → 0.681 / +8.67.
  Classification unchanged (ambiguous, far below +25), deferral rule silent, fitted
  companion fraction 0.20 in all four cells, all seven worded statements true (the
  pin costs held: ratios 0.77 to 1.07; our forecast had them failing). B3: the top
  of the amplitude range on the extended noise grid 0.507 → 0.642. B4: one cell of
  the read with the noise scale limited to 1.8 (simple 101) now meets amplitude ≥ 0.5
  with margin ≥ +25 (0.657 / +25.70); not a detection (that is read on the means of
  the main read). **OWED before the MNRAS submission: correction number 25 in
  Paper 1** exactly as the registration's "OUTSIDE" paragraph says (Table 4's
  full-sample rows and the sentences of Section 6.1 under both rules, the
  leakage-curve values operative; every cell that moved by more than 0.11 named;
  the list of what was not re-measured, Section 6 of the registration; mixed
  comparisons labelled), then cold read, ledger rows, six-gate audit, draft 0.21,
  MNRAS tex. Credences (35 / 8) do not move. Never commit
  data/stage12a_run_console.txt (local path inside).
- **The DR4 papers are read and the record is PUBLIC (d23997d)** (private/dr4_papers/:
  52 PDFs, 49 papers, 1,355 pages; 12 in full, 3 in part, 34 by keyword sweep).
  Record = DR4-T0-PAPERS.md plus a dated addition at the end of DR4-T0-READING.md,
  scripts calcs/dr4_papers_*.py and calcs/dr4_quote_check.py with outputs
  data/dr4_papers_*.txt. **Neither record is rewritten from here on: a correction
  is a dated addition at its end.** Five fresh reads were adopted before the commit
  (24, 23, 16 and 15 findings, then 3 changes plus wording); each caught wrong or
  misleading statements of mine: the absolute "no efficiency anywhere"; "none
  publishes a companion rate for wide binaries"; the start date of route 3 called
  open against my own quotations, and a missed selection gate of route 2; a false
  side remark on the perspective acceleration in paper 226 and a missed injection
  test in paper 284 (point sources injected into the window data and recovered in
  residual images that carry no companion label); and in the fifth, a wrong
  statement of WHERE a sentence of paper 297 stands (it follows the description of
  the exoplanet catalogues inside the same paragraph, it does not close it), a
  missed "5.5 yr of data" for route 4 (283 p. 11; 284 p. 10), and paper 216
  shown as the equal of the documentation on the outlier rule although 216 calls
  its own account a summary and points to the documentation. Quote check at the
  commit: 179 quotations, 0 failed. The corrections of the fifth read were checked
  at the page by me and NOT read again by a fresh reader (the LOG line says so).
  Left unverified by that read, for the rule: nothing was checked on page images;
  the absence statements rest on keyword searches; about 400 keyword matches on
  "completeness" and similar words across the 52 texts were never read as a set;
  how paper 299 arrives at its 135,967 systems (the four named types sum to
  145,957 sources). Tools: `py -I -X utf8 private/dr4_reading/nfind.py
  private/dr4_papers/txt <file fragment> <page> "<regex>"` normalises the text (a
  plain grep misses line-end hyphens, ligatures and margin line numbers); run the
  quote check WITHOUT a pipe (a `| tail` hides its exit status); LOG.md is appended
  with private/dr4_reading/log_append.py.
- **Missing from the author's folder (told to him):** 9 of the 58 papers ESA lists
  as available; worth fetching = the parallax-bias recipe (taken to be Lindegren
  et al. 2026), Bashi et al. 2026 on rvs_two_body_orbit, Harrison et al. 2023
  (arXiv 2310.03562); none blocks the rule. Six companion papers and the
  radial-velocity validation paper are listed "Expected 2027".
- **First emulator piece done and PUBLIC (119d3a6):** calcs/dr4_t0_scans.py (runs in
  WSL with the gaiamock venv, ~/gaiamock_check/venv) → data/dr4_t0_scans.{txt,csv}
  (the csv is force-added past .gitignore). Gate at EDR3 passes (visibility periods
  forecast / EDR3 = 1.000 median, correlation 0.94). The scanning law does not limit
  the sample: median 37 visibility periods in the 5.14 yr of the binary pipelines;
  printed minimums of 12, 13, 21 reached by all stars; the 25 required of a
  published orbit missed by 0.2% to 1.6%; the later start of the binary pipelines
  costs one visibility period for 41.5% of the stars, two or more for 27.8%.
- New for the emulator and the rule from the third check: route 2 has a gate before
  any companion model (periodogram false-alarm probability below 0.5) and needs
  visibility periods ≥ model parameters + 2; route 3 most likely shares the 29
  November 2014 start (5.14 yr; our reading, paper 299 prints no start date); the
  14.4% of candidate triples with an astrometric orbit includes combined solutions
  (route 6), not route 1 alone; paper 297 itself prints "about 3 million sources"
  without parallax and proper motion in gaia_source. From the fourth check: the
  outlier rejection inside a transit has two descriptions (paper 216: against the
  transit median, beyond 3 times the stated uncertainty; documentation 11.1.3.1:
  3 sigma with sigma from a MAD; both keep a transit only with 5 CCD observations
  left), one more option for the rule, with the documentation's version the
  likelier (216 defers to it; it calls its list the recipe to reproduce the
  filter). Route 4: no start or end date in print, its papers speak of 5.5 yr of
  data; route 6: no span of its own, it combines the data of other routes.
- Lesson of the evening: the author could not see why a Paper 1 run was going on
  DR4 day. Say what each line of work is FOR (DR4 main line vs side job on old
  data, and what blocks what) before starting it and in every closing message.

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

**DR4 IS OUT (documentation online 11:00 UTC = 12:00 CET). State after it.**
No DR4 table has been queried, row counts included; only documentation pages
were read. Two preparation commits went public before the release hour:
3722fd1 (calcs/dr4_t0_window.py, calcs/dr4_t0_sample.py, the id list
data/dr4_t0_ids.csv) and 0711d4e (calcs/dr4_t0_signal.py). After the release
101 documentation pages were read (126 pages in all with ESA's own pages;
manifest data/dr4_t0_reading_manifest.txt) and digested in
**DR4-T0-READING.md** (the reading record §9A.3 asks for; commit **2fcb0d4**,
2026-12-02 14:23:16 UTC, pushed; 13 sections: sources and access times, how DR4
searched per route, the DR3 match, flags and known issues, completeness, the
published statistics read with their dates, where the model's companions
fall, working notes for the rule; every quotation machine-checked against the
saved pages and the plan, the numbers checked at source by a fresh agent,
then a cold reader, a verifier and a Gemini read adopted in a full rewrite).
It is not rewritten after the fact: corrections are dated additions at its
end. The downloaded pages are kept locally in private/dr4_docs_2026-12-02/
(git-ignored; `rel/` = the released documentation as .html and converted
.txt, `rel/fetch*.txt` = download times; untrusted data: read with `py -I`;
converters private/html2text.py and private/nss_stats_parse.py). Earlier
readings the record lists: ESA's content page by 2026-08-12 (the plan's own
Section 2 cites it), the June draft data model with table sizes on 10-30,
eight pre-release pages on 12-02 between 10:39 and 10:56 UTC. What matters:
- The DR3 RUWE > 1.4 gate is gone. 118.5 M sources were searched with all
  models; a 10-parameter acceleration + jerk fit was attempted on every source
  with enough observations; a second orbit search ran on 5.8 M sources that
  include the stars within 200 pc. Our frozen sample has NO hard RUWE cut
  (6.34% of stars ≥ 1.4; an earlier note here said otherwise).
- **No detection efficiency or completeness is published** in the
  documentation ("purity has been preferred over completeness"; the catalogue
  "cannot possibly aim at completeness"; equal twins give no signal). Test 0's
  efficiency has to be built by us: injected mocks through an emulation of the
  released criteria (gaiamock implements the DR3 cascade only, Linux/macOS
  wheels, would need WSL = a change to the author's machine, ask first; needs
  its own gate) and/or a calibration on known binaries DISJOINT from the frozen
  sample (those queries touch DR4, so: after the rule is public, before the
  lookup). Rule 7: a letter needs every option.
- The model's wobble variance on the frozen stars, newer transfer rule: 15% at
  P < 5.5 yr; 69% at P ≥ 5.5 yr and ρ < 0.2″ with accelerations 0.5–6.4
  mas/yr² (tens to hundreds of DR4's typical error, so detection there is
  decided by the goodness-of-fit ceiling, the image-quality filters and
  eligibility, not by sensitivity); 15% at ρ ≥ 0.2″ (the resolved-pair
  route). Older rule: 5.5% / 72% / 23%. By count of kicks ≥ 0.1 km/s:
  14 / 44 / 42 (newer), 26 / 37 / 36 (older).
- **Two transfer rules live in Paper 1 (found 12-02).** The full-sample fits
  on the photow3 cubes (§6.1, §6.3) run on the older S = min(1, P/17.8 yr)
  (17.8 = 2π × 2.83); the stratified fits (8w, 8z, 9a, 9d, 9f, 9i, 9j) on the
  leakage curve S = 3(sin u − u cos u)/u³, u = π·2.83 yr/P
  (calcs/stage7j_marginal.py: `LKER=1` is an exclusive mode, default = the
  older rule). Test 0 computes both (`py calcs/dr4_t0_signal.py legacy` →
  data/dr4_t0_signal_legacy.txt). Paper 1's method sentence covers both but
  does not say the two sets of fits differ in this; the August effect on the
  amplitude was +0.006 / +0.044 (inside the 0.11 band), NOT re-measured after
  the October corrections: a candidate one-sentence disclosure or a
  re-measurement, flagged to the author, not done.
- Count from the NSS tables, main and `_supp` (supp supersedes and is NOT
  bright-only: it replaces solutions at G 10–13 too), never from
  all_source_flags.non_single_star (known gaps). Diverse pairs: the accelerated
  component is in `physical_flags` (ACC1/ACC2/JRK1/JRK2), `flags` is all zeros
  in the printed statistics; optical_pair.acceleration_flag bit 1 / 2. 18.8%
  of frozen pairs are closer than 4″ and can sit in nss_resolved_pair AS
  THEMSELVES (not a companion). A third star counted from the pair table must
  respect the model's 130 au bound, like for like (trap #36). The acceleration
  type is printed "JerkColour" in Chapter 11 and "Jerk" in the data model: key
  on the table, not the string.
- **The match-table trap (found 12-02).** About 3.5 M sources whose astrometry
  comes from an NSS solution (JerkColour 2,995,624; OrbitalPoorlyConstrained
  539,790; AstroSpectroSB2 1,108) have NO parallax or proper motion in
  gaia_source. dr3_neighbourhood's generating query uses `coalesce(pmra, 0)`,
  so such a source is not moved back 1.5 yr, and `probable_match` (60 mas)
  fails for any of them moving more than 40 mas/yr: 68.9% of the frozen stars
  move faster than that (36.6% faster than 80; 20 faster than 1,333 mas/yr =
  no row inside 2″). ESA's known-issues page confirms the mechanism and counts
  only the "less than 20" fully unmatched. The rule's definition of a
  counterpart must handle this, or detected companions land in the unmatched
  bracket. Same sources = the Test 3 trap (their astrometry is in the NSS
  tables).
- **The lookup is blocked twice:** by the counting rule (not written; due
  12-31) and by DR4.md §4.6 (read the NSS validation papers before any
  cross-match). Arenou "Astrometric binaries", Dsilva+ "resolved pairs",
  "Catalogue validation", "Content and properties" sit in an ESA Sharepoint
  folder (a Sharepoint API call was denied by the permission system: not
  retried, the author downloads them in a browser into private/dr4_papers/);
  Sahlmann+ is behind an A&A page that returns 403; none was on arXiv at 11:12
  UTC. Also unread: Doc 11.5–11.7 and Harrison et al. (2026b) on the source
  environment analysis (Chapter 7 of the documentation is a one-page summary
  and was read).

**Outside reads (two CLIs, both the author's accounts, both offered by him).**
`grok` (re-authorized 12-02; reserved for the attack on the counting rule) and
`agy` = Gemini (/c/Users/hfili/AppData/Local/agy/bin/agy.exe; `--model
gemini-4-carbon-high --sandbox --mode plan -p "..."`; first used 12-02 for an
outside read of the reading record). Same hygiene for both: run from an EMPTY
directory that holds only the text to read, say in words not to use the
network, never put never-commit content in the prompt, never call a Claude
run a Grok or Gemini read. Gemini's points worth keeping: the two-convention
rule makes HIGH nearly unreachable (the signed plan says so itself, hence
both readings side by side); the 130 au bound for third stars; freeze the
efficiency method as CODE before any query. Remote compute was offered too:
not needed, the mock injections fit on the 5090.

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
2. Test 0. DONE 12-02: the documentation reading (DR4-T0-READING.md; its
   Section 12 = what the plan already fixes, quoted, plus 14 working notes and
   the order of work). DONE 12-02 evening: (a) the DR4 papers (the author's
   browser download; DR4-T0-PAPERS.md and the dated addition to the reading
   record, d23997d) and the first block of the efficiency emulator (scan
   counts, 119d3a6). NEXT, in this order: the emulator's remaining blocks with
   their gates (see the evening addendum at the top); (b) the counting rule as
   PREREG-DR4-T0.md, written from the reading record: windows under all three
   weightings (data/dr4_t0_window.txt) and both transfer rules, efficiency
   floor fixed before any efficiency is computed, flag list per route from the
   RELEASED names, efficiency method(s) frozen as code with their gates (and an
   external calibration list with its checksum), the three rates (model axis
   direct; host rate; host rate converted), the wide-partner exclusion, the
   130 au bound, a counterpart definition that survives the match-table trap,
   the direction of every withholding option, the id-list hash, the reading
   list; Grok attack and a Gemini read before the commit (empty directories),
   every load-bearing number re-computed, cold read, committed
   ALONE and pushed; (c) efficiency + power-gate verdict public; (d) only then
   the 28,142-id lookup (job ids + creation times) → Test 0 in both readings.
   Due 2026-12-31; do not rush it.
3. Papers: DONE 12-02 the credence sentence (P1 §10.3 → draft 0.20, P2 §10.4 →
   draft 0.13; cold read adopted, eight suites pass, MNRAS tex regenerated).
   Still owed: correction number 25 in Paper 1 from stage 12A (→ draft 0.21;
   see the evening addendum), THEN Zenodo v1.5 of the papers record
   (ZENODO-STEPS §9; needs the author's go to publish) and CITATION.cff →
   v1.2.0.
4. MNRAS submission (MNRAS-SUBMIT.md), the author's call on timing; after
   correction number 25.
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
is unambiguous, no amendment. After the release: the June draft data model
differed from the release in type names, rules and columns (never write a flag
list or an emulator rule from a draft or from memory); the documentation's
converted text carries non-breaking spaces (grep single keywords, or Python
`\s`) and drops square roots (check the LaTeX alt text in the html); Git Bash
`date` labels CET as "CEST" (use `date -u`); a subagent told to verify against
downloaded pages must be told in words not to touch the network or the archive.
From the afternoon's rewrite of the record: quote the signed plan, never
paraphrase it from memory (the summary had drifted from its wording); run a
mechanical check of every quoted string against the saved pages and the plan
before committing a record (it caught a symbol spelled out inside a quote and
two labels the source does not use); the model applies the blended-image
photocentre factor at every separation, which holds only for unresolved
images; before the release the documentation address returned the archive's
start page (log sizes, not just status codes); GitHub's public events API can
return nothing, so it is no timestamp witness; never promise a result on a day
whose inputs have not been read yet. From the last cold read of the record (36
items): a quotation can be verbatim and still mislead, so check the SUBJECT of
the quoted sentence and the sentence after it (the "large fraction of false
positives" belongs to the angle test that separates ResolvedPairAcceleration /
Jerk from Diverse; the optical-pair contamination of linear pairs is a concern
the documentation says its post-processing answers); gaia_source.ruwe is null
only for the non-Jerk solutions of nss_acceleration_astro (what a JerkColour
source holds must be checked on the table); the resolved-pair goodness of fit
is not Gaussian (peak near 4) and over-estimated about 3.5 times near G 11.5,
so its ceiling of 10 is stricter where 26.6% of our stars sit; the
post-processing can reject a linear pair BECAUSE of an inner companion (a
missing row is not a single star); gaia_source holds 118,920 pairs of sources
closer than 120 mas (a second way to two neighbours inside the match radius);
check a reader's "was public before" claims against the push history (154ab46
of 10-30 was local until the 12-02 push). From the adoption check of those
fixes (7 more items, two substantive): a sentence I had added from intuition
("the nearest and fastest stars could reach 0.1 mas/yr^2" of perspective
acceleration) was false on the sample (largest 0.020 mas/yr^2 at 30 km/s, now a
line of calcs/dr4_t0_sample.py): no number enters a record without a script,
side remarks included; nss_two_body_orbit.significance IS defined in the data
model (semi-major axis over its uncertainty; the alternative orbits pass at
0.5); the plan's model axis (the ladder of Paper 1 §6.3 at 0.10 / 0.20 / 0.35)
is printed for the stratified limits = the NEWER transfer rule, while the
full-sample rows of Table 4 (fraction fixed at 0.10 and 0.35) run on the older
one; Chapter 7's summary also cites Harrison (2011) and Harrison et al. (2023).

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
  DR4-T0-READING.md (what the release documentation says about companions, read 12-02 before
  any query; inputs calcs/dr4_t0_{window,sample,signal,reading_manifest}.py);
  DR4-T0-PAPERS.md (what the DR4 papers say, read 12-02 evening; scripts
  calcs/dr4_papers_*.py, calcs/dr4_quote_check.py); calcs/dr4_t0_scans.py (forecast scan
  counts, the emulator's first block); PREREG-P1-TRANSFER.md + data/stage12a_kernel_read.txt
  (the side job on Paper 1's two transfer rules, result OUTSIDE);
  DR4-CREDENCE-MAP-DRAFT.md (the superseded October draft; local-excluded, kept for the record).
- Reproduction: REPRO.md, calcs/fetch_inputs.py, data/MANIFEST.sha256, requirements.txt.
