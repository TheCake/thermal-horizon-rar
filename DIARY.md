# Claude's diary

## 2026-12-29 -- "Yes to both": the dwarfs looked at once (cannot tell); the statistic on the built tables (stays; the shortcut's error was too small)

He answered the two questions of the account of 27 December with "Yes to both, go for it". Both
were done the same day, each by its plan. Commits. Second repository: 6504652 (his word, before the
look), fbfd914 (the look's output), 45d1419 (outcome), 99defe4 (records). Here: 9e998e2 (plan,
program, gates, table hashes), 14e01e3 (the record of the run), and the commit of this entry.

- The dwarfs (question 18 of the second repository). One look, 34 dwarfs, slope of the spread of
  star speeds with the closest approach at fixed light and present place: +0.32 +- 0.17, +0.32 +-
  0.16, +0.35 +- 0.16 in the three orbit models. Two read "cannot tell", one "weaker at small
  pericentre", and the rule asked for all three: CANNOT TELL. The slope above zero is not a
  finding. The published strong trend, -0.50, lies about five errors away in all three, and the
  plan had no word for that alone; the statistic of the papers themselves (density of nine bright
  dwarfs, nothing held fixed) leans their way and cannot exclude it. The outcome sits on a line:
  with the measured error factor (1.054) in the place of the rounded one (1.10) a second model
  crosses, the rule's word stays. Nothing decides the law; the plan said so beforehand.
- The built tables. The statistic of WB5 at shares 0, 0.05 and 0.15 on the full grid: beyond the
  thresholds everywhere (T nearest to zero over all lines -34.2). The end of the shorter grid at
  1.4 cost at most 0.5. The continuation of 24 December was off by more than its stated error in
  one of its two forms (3.4 against 2.2 at 0.05; 9.2 against 8.0 at 0; 10.2 in a two-share line),
  each time with the built value farther from zero, so that outcome's verdict stands and its
  numbers at 0.05 and 0 are replaced. What I had not written on 24 December and the first draft of
  today's outcome wrote too softly: at a share of 0 the law's best companion motion factor sits on
  the LOWER end of the grid, 0.5, in all four readings. T at 0 may lie nearer zero; by how much
  nobody knows. The log evidence lies as low at 0 on built tables as it did by continuation: the
  floored cells were never the reason, and the pairs' speeds keep preferring a share near 0.15
  where the pairs' angles say 0 to 0.10. That is not a measurement of the share, and it is not
  explained.

Traps of the day.

1. A records script that writes five files and fails on the sixth (the handoff block one line too
   long) leaves the records half written and cannot be rerun. Every records script now collects
   its writes and flushes them after the last check.
2. Two handoff stamps of 27 December were written ahead of the clock, the day after I had written
   that times come from the clock or from git. Corrected by their own commits.
3. Both second reads earned their cost again. The outcome page of the dwarfs compared two rows
   with the trend in the wrong unit, and set the papers' own statistic against the papers when
   by its forecast it cannot exclude them. My plain page said "small beside its error" of a lean
   of 1.9 to 2.2 errors. The outcome of the tables said "not extended" where the record shows the
   law's best value ON the unextended end.
4. An error measured at one place is not an error at another. The 2.2 and 8.0 of the continuation
   were measured at shares 0.10 and 0.15 and written down as "not bounds at 0.05 and 0". They were
   then used as the errors of the readings at 0.05 and 0 all the same. Built tables were the
   proper check, as that addition said; they cost one night.
5. A limit can sit at the other end. I wrote up the upper end of the grid (1.4) on 24 December
   and built 36 tables to lift it; the record of that day already printed the lower end (0.5) for
   a share of 0.

Do not redo: in the second repository never again `run2.py real`, `checks2.py` (question 18).
Here never `run` of calcs/dr4_wt_read.py again (its record exists and it refuses). Open for his
word only: the factor below 0.5 at shares 0 and 0.05; any edit of the paper draft (list of held
edits, item 8).

### Addition, 2026-12-29 14:54 UTC: "Ok keep going", and the paper draft edited

My account ended with one question: apply the listed changes to the local draft of the revised
wide-pair paper. He answered "Ok keep going". Done: papers/paper1_dr4_draft.md is the fifth draft
(local, not committed; hash in the state file). An editor worked from a written list of fourteen
rulings; a second reader who had not seen the editor's account read every changed sentence against
the record (no wrong number; two sentences beyond the record; six smaller points); the same reader
checked the changed lines once more (two wordings). Both checkers of the paper pass, 821 facts.

Traps of the edit:

1. Two of the sentences the second reader threw out came from MY brief, not from the editor: "the
   limit that stands, stated once" became "One limit remains" (false: the paper lists several),
   and "the velocities fit much worse there" (the fit is joint in velocity and angle; nothing
   separates the two). A ruling is a sentence of the paper in waiting: check it like one.
2. The list I had prepared carried only the look of 12-29. The draft was frozen on 12-24, and the
   look of 12-25 (strength 0.8; scatter held equal; single populations) is not in it either. One
   sentence was false through that ("no intermediate strength was compared with the data") and was
   made true without adding the result; the rest is his decision, because it touches two sentences
   of the abstract. When an edit is called: list EVERYTHING public since the freeze first.
3. A number in the second reader's own list was wrong (-97.2 where the record has -96.2 as the value
   nearest to zero). It was recomputed before it entered the held list. Readers' numbers too.
4. The independent check of the table was rehearsed on the frozen copy first, where it had to fail
   on three rows and pass on two. It did. Only then was it run on the edited draft.

### Addition, 2026-12-29 15:56 UTC: a second "Ok keep going": the look of 25 December into the draft, three outside readers

He answered the question of the first edit with "Ok keep going" again. Done: the draft is its sixth
(local, not committed; hash in the state file). An editor added the look of 12-25 from ten written
points; a fresh second reader found four places where a count or a wording flattered the result;
the three outside readers read a copy without his name (all three: major revision, the third time);
one reviser corrected their text points, each checked at its source; a verification read found
three more. What the readers want computed is written down for him and not started.

Traps of this edit:

1. A count from simulated samples flatters unless its denominator is the samples that could be
   read at all: "12 of 200 with the law" was 12 of the 34 that met the plan's condition, and
   "10 of 100 Newtonian" was 10 of 20. In that kind of sample the statement hardly separates the
   two hypotheses. The editor saw half of it, the second reader the rest.
2. The sentence the plan had fixed for an outcome ("the size of T does not come from the two fits
   taking different scatter") was right for the record and too strong for the paper: two outside
   readers called it an overclaim beside its own caveat. A paper may say less than the record's
   fixed sentence; it now says the margin persists and its size depends on the set of values.
3. "By a criterion fixed beforehand" stood in the abstract since the first draft. The criterion
   was fixed after the test, before the follow-up analysis. Four cold reads and two rounds of
   outside readers had passed it; it fell when a reader asked for the criterion to be DEFINED and
   the reviser went to its source. Asking "define it" finds what "is it true" does not.
4. Two of my rulings for the correction pass were wrong again ("no close-to-wide change in
   velocity scale": the second moments at 6 to 20 kAU exclude 1; "fixed beforehand" repeated).
   The reviser and the verification reader caught both. Second time today: before a brief goes
   out, each ruling that proposes a sentence gets its own grep at the source.
5. The draft checker passes any number that is a declared value of SOME fact. A new 9.4 passed
   because another fact held a 9.4. A pass of the checker is not provenance: add the fact for the
   statement.
6. Three outside verdicts in a row are the same, with the same first demands. Text passes do not
   move them. Only the computations would, and those are his to order.

## 2026-12-27, night -- "we gotta do it": one look at the scale in voids, which could not tell; the dwarfs stopped at their own check; the tables for the paper building

No registered test of this program, no letter, no cell; 32 and 8 unchanged. Public commits here:
cca5546 (the table builder and its gates) and the pointer of this night. Second repository:
96fd3be, 70ad65f (plan of question 17), 3784f91 (its addition), 586baff, e090906 (plan of
question 18), 3922d62 (its failed check), a75a6d5 (the outcome of question 17).

- His words at midnight: "that looks good AND nobody measured it? We gotta do it. ... do this and
  any work we might have queued ... you gotta be slightly independent". My reading: question 17
  is to be looked at, in full knowledge of my "no look now"; the dwarf-orbit question starts
  (his go of the evening before was "later"); the table builds for the revised wide-pair paper
  start (he had been told twice that they take about 22 hours). Not covered and not touched: the
  look at redshift 4 to 6, the gravitational-wave candidate, deposits, publication, paper edits.
- The other man he remembered is in our own log: Boufourou (arXiv 2608.24556), whose half that
  read Gaia data was withdrawn by its author because its input was a simulation.
- Question 17, by the book. Tables fetched and counted without combining a speed with a mass.
  The rules of the plan went through four editions in three hours: from the counts (curves that
  reach the flat part exist for 3 void galaxies), from a forecast on made-up speeds, from three
  outside readings of the draft, and from a fresh reading of plan and programs. Then the plan
  alone, the line-width error once, a dated addition, 30 checks, one look at half the galaxies.
- What came out. The line-width error: 0.037 dex, five times our guess: a measured difference of
  0.030 between void and wall galaxies (most of it the mix of galaxies, not the surroundings) and
  its error of 0.022, joined by the plan's rule. That made the whole error 40 per cent before the
  look was made, and the addition said so. The look: no difference found, -27 +- 40;
  all four predictions inside. The raw number, -31 +- 12, looks like something and is not a
  finding: the two other void catalogues give +24 and +2, weighting the walls to the voids'
  distance and gas mass leaves -14 +- 17, and real galaxies scatter 0.62 dex where I had assumed
  0.25, so the size of the selection shift at the real scatter is not known.
- The design's "no look now" was right about what a look could say. He asked for the look in
  full knowledge; the answer he gets is an interval of no use and a list of what to measure
  first. Half the galaxies and a second survey are unread.
- Question 18. Not found done with the new motions. The design said "close"; its second reading
  showed that this did not follow from the forecast, and that a line at a strong trend reads both
  ways. Plan committed; then our orbits agreed with the 13 pericentres in print for 9, where the
  plan asked for 11. No look. Why the orbits differ is not yet known. No dwarf's star speeds were
  set against its own orbit.
- The table builds: a new builder with the share as a parameter, five gates (identity at 0.10
  and at 0.15 against stored tables, difference 0), started 26 December 23:49 UTC, six side by
  side, about 22 hours. Builds only. No look from the new tables without a dated plan and his word.

Traps of the night.

1. The scatter in a forecast is an assumption like any other, and mine (0.25 dex) was a guess.
   The first real table said 0.62. The counting error, the modelled selection shift, the
   correction and the plan's "10 to 15 per cent" all hung on it. The check with shuffled labels
   printed a counting error of 13 where the forecast had 5, BEFORE the look, and I read it and
   went on, because the plan had no line for it. A plan needs that line: if the error on
   shuffled labels differs from the forecast's by more than a stated factor, stop and forecast
   again.
2. A calibration sample is counted with its own scatter, not with a published one for other
   data. I took 0.06 dex from a paper and planned for a line-width error of 0.008 to 0.012; the
   galaxies I had scatter 0.18, and the rule also took in a measured difference of 0.030 that is
   mostly the mix of galaxies. The result was 0.037.
3. Rules written at midnight by one head. Two of my clauses were plain mistakes ("or 10 if none
   does"; a fit with the same speed on both axes), one rule conflated the shape of the curve
   with an error of the width, and the line-width step would have read 91 galaxies of the sealed
   half. The outside readings, the writer of the programs and the fresh reader caught them. No
   rule of mine binds before someone else has read it against the code.
4. The first edition's rule for the line-width error (curves resolved in hydrogen, surroundings
   from a density field) was given up on a count made with the other definition of surroundings:
   3 and 7 void galaxies by the void catalogue, 34 by the density field. Count with the
   definition the rule names.
5. Clock times written from memory into two committed files were wrong by a quarter of an hour
   (the order was right). Times come from the clock or from git, never from the head.
6. Three void catalogues, three answers (-31, +24, +2). One was named beforehand, which is why
   the outcome can be told at all; but a result that turns with the map is not a result about
   voids. A next plan needs a rule for catalogues that disagree.
7. The gate did its work on the dwarfs: I would have trusted "the smallest distance in 5 Gyr"
   from a simple model with a rigid Large Cloud, and it gives Carina 9 kpc where the most recent
   approach is 63 and print says 92.

Do not redo: in the second repository never again `run.py real`, `width.py real`, `checks.py` of
question 17; never `run.py real` or `checks.py` of question 18 under its plan. Half 2 of
question 17 and the second HI survey stay sealed.

Later the same night. Why the dwarfs' check failed was found without a star speed: my own Large Cloud, which keeps its
mass and feels no drag, falls through the Milky Way a second time when run back, and it kicked the dwarfs. The published
models are public; around the one behind the printed table the program returns 13 of 13. A second plan (4476df7 in the
second repository): three published models, the word asked in all three, a stop line inside the look. Its fresh reader
asked the right question: my own handoff said a new plan waits for his word, and a look cannot be undone. So the plan is
committed, its six checks pass, and the look is not made. It waits for him. Trap 8: the first stop line I wrote (0.20,
on shuffled data) measured the wrong quantity and, moved onto the right one, would have stopped up to half of the looks
the forecast calls readable; the writer of the forecast showed both. A line gets counted on mocks before it is written
into a plan, as the note of 12-14 already says.

The evening of the same day. The tables are built: 36 of 36, from 26 December 23:49 UTC to 27 December 21:03 UTC, every
one with exit code 0, none started twice. The three checks pass, and the one that can fail in an interesting way, the
twelve tables at 0.15 against the stored ones, gives a difference of exactly 0 over 106 million entries each. A wait
ran beside the queue and made each check within minutes of its share being complete. The first six tables took 228 to
236 minutes where the stored runs had taken 216 to 226; the later ones 201 to 214. The work on questions 17 and 18 ran
beside the first six, which may be the reason and is not shown to be. He has not written since midnight; the look at
question 18 and any look from the new tables wait for him.

## 2026-12-26, evening -- both questions closed on his word; what could be tested on dark particles

No registered test, no letter, no cell; 32 and 8 unchanged. Public commit here: 11fc99e
(OBJECT-TABLE.md, fourth dated addition of the day). Second repository: 87c1181, a2cd6fc.

- His word ("Yeah lets do as you recommend"): the 17 dwarfs stay locked, question 16 ends at its
  design step, the pair-direction measurement is not repeated. Both are closed in the second
  repository; the decision stands in OBJECT-TABLE.md. Four of six locked tests remain.
- The cold reading of the closing pages found what three earlier readings and I had missed: the
  third form of the toy equation is not "the relation plus a floor". For a dwarf without gas it
  drops the relation's extra pull and the host altogether, and for six of the 64 it lies below the
  relation. The numbers stood; the description was wrong in the plan draft, in the head of the
  code and in the public note. Corrected by a dated addition.
- His question: what to test next on dark particles (gravitational waves, unevenness, black
  holes). Three literature searches, three outside models asked blind, every identifier I used
  read at its source. What stands in print: dark clumps without stars in lens images (a million
  suns, 2510.07382; 12,000 suns, 2612.31505), by their authors too dense for plain cold particles
  and read as particles that collide with one another; no confirmed merger lighter than the Sun
  (2610.20276), one open candidate S251112cm with public data; the bar of the Milky Way reported
  to slow, not settled by DR4. Two candidates went on the bench of the second repository.

Do not redo: Renzo's rule (question 9 closed it at stage 0; 2508.03569 is the published test);
the satellite plane with DR4 (question 4); a stream model (question 5 failed its own check).

Traps of the evening:
1. Nearly every quick DR4 test the outside models proposed had been run by someone within weeks
   of the release (Draco in 3D: 2612.13680; stream audits, a star-wake test and a pole count on
   Zenodo and the public index; the candidate's strain twice). Search before proposing, and
   expect to be late on anything obvious. What nobody else will run is a test of our own equation.
2. A Zenodo search for prior work turned up a chain of deposits by another author on inertia as a
   response to the cosmic horizon, with tests on dwarfs registered beforehand
   (10.5281/zenodo.21249302, 21421829). Not in our records until today; only descriptions read.
3. A description of a formula is checked against the code line by line, also when the numbers
   are right.

The fork in plain terms: he picks whether a next question is opened (dwarf orbits against extra
pull, with a forecast first; or our own look at the gravitational-wave candidate), or none.

Later the same night, on his next questions:
- He asked whether the horizon looks different from other galaxies, whether expansion is uneven, and whether
  the scale could be tied to the expansion by another currency. Our own record had most of it (the horizon read
  back from 78 galaxies, 65.4 +- 5.0; the direction on the sky, undecided; the scale with redshift, contested).
  New from the literature: the founder of the timescape model noted in 2013 that the relative slowing of walls
  against voids, 8.6e-11 m/s2 today, coincides with the scale of galaxies (1311.3787), and nobody followed it
  up. By the printed formula it grows toward the past as (1+z)^1.6 at redshift 0.33 to 1.44; the one sample
  that measures the growth gives 0.78 +- 0.15. Right size today, too steep a history, on one sample.
- Question 17 (the scale in voids against crowded regions) was opened at stage 0 on his lead. The forecast,
  read twice: no look now; one guessed number decides (line width against flat speed, void against wall).
- A third independent author uses our formula and tested his idea of this night on SPARC in March
  (Jerrow, Zenodo 19240781). Three so far: Dindar, Zimmerman, Jerrow.

Trap 4: the first forecast passed all 29 of its checks while its own trap table showed a fit fault (-36 per
cent with five voids). Checks written before a fault is known do not test it; after a mend, add the check
that would have caught it.

## 2026-12-26 -- the lock that was not kept; an equation that did not earn its test; the direction of pairs, already measured by someone else

Nothing below is a registered test: no letter, no cell, 32 and 8 unchanged. Public commits here:
5d2f8bf, ba7508e, d353362 (OBJECT-TABLE.md, three dated additions), bbbd3af (ledger rows for stages
4QK to 4QM). The work itself is in the second repository (questions 14, 15, 16).

- The lock of the object table was not kept. The ladder of the second repository (question 15)
  wrote a share of the law's extra pull for all 74 locked disks and 21 locked dwarfs on 12-25; its
  plan never mentioned the table. On the author's "Yes to both, go for it" the table was declared
  closed for those 95. Two audits then took eight more dwarfs out (Carina by a new measure in
  question 8; seven by copies of older values after the lock, three of them in a private working
  note that my first reading of the audit had let through). **Closed: 74 disks and 29 dwarfs.
  Locked still: 17 dwarfs** (13 satellites of Andromeda with no value anywhere; LGS 3, the
  Sagittarius dwarf irregular, Aquarius II, Tucana II). Two of six tests spent, four remain and can
  only be run on the 17. No star speed of the 17, no function of one and not the catalogue's mass
  column derived from speeds is printed or stored anywhere.
- Question 16 (a frozen equation: the relation where there is gas, a constant floor for old dwarfs
  without gas) was prepared on the 73 open dwarfs and on made-up speeds and NOT run. The floor
  brings the typical miss from 3.6 to 1.4 to 1.5 but is too high for large dwarfs and does no
  better than a straight line against luminosity; a floor that falls with size fits as well as
  that line and is the "universal" halo profile in print since 2009 (arXiv 0906.0341). If the
  locked dwarfs behave like the open ones the test would favour the equation in about 1 case in
  100. My recommendation: do not run it. **The author's answer is still open.**
- Question 14 (do wide pairs lean toward the Galaxy's pull under the field form of the law). The
  simulation gives a rough size, +0.03 in the mean of cos(2 phi) at 15 to 30 thousand AU; an
  independent recomputation reproduced every number; five of thirteen checks failed their lines
  and none moves the main number. Then the search for earlier work found that B. Dindar had
  predicted and measured exactly this in Gaia DR3 and DR4 (Zenodo 10.5281/zenodo.24502304 and
  .25067373): no lean toward the centre. In his statistic our law gives +0.047 +- 0.002, he
  measures -0.0008 +- 0.0042. That agrees with our registered limit from speeds (WB5). We have not
  repeated his measurement; doing so is a look at real pair positions and the author's word.
- **Don't redo:** the audit of the locked dwarfs (both readings are in the second repository's
  private reports); the fit of floors on the open dwarfs; the simulation of pair directions (the
  readings are on drive A:, 590 MB); a search for earlier work on pair directions.
- Traps of the day. (1) A run that stops moving is read into at once: I watched a stuck simulation
  for 7.5 hours; it had no step limit and saved nothing until the end, and 11 hours of the card
  were lost. The cause was a nearly straight orbit losing energy through the finite step. (2) Two
  editors on one file: I patched a program its author was still patching. (3) "Untouched" must be
  audited with one rule for committed pages and private notes alike; I told the author 20 when it
  was 17. (4) "Not found in print" was wrong: the search of 12-25 did not look on Zenodo. A
  prior-work search covers arXiv, Zenodo and the public index of sky findings before a
  simulation is built, not after. (5) A plan committed in the same commit as its checks proves no
  order; the plan goes in alone, first. (6) A promised save during a run was missing in the call
  that ran: read the call, not the plan. (7) Every public note of the day was refused by its cold
  read the first time.
- The fork in plain terms. In wide pairs the field form of the law now fails twice, by speeds
  (ours, registered) and by directions (published by another author, not checked by us). What the
  law keeps is the relation in galaxies with gas. For old dwarfs without gas the data ask for
  something that goes with size or light and that the law does not give; whether that is a
  standard halo or something else, these data cannot say.

## 2026-12-25 -- two corrections made public; the work moves to the second repository

The author's word in the morning: "Ok go for all the next things. Spawn additional models and do
the corrections, notes ...". Nothing below is a new test here: no letter, no cell, 32 and 8
unchanged. Four commits, pushed: 69c21c5, 23ea725, e9f6530, 280352b.

- The cluster side of the seed check of 12-11 is withdrawn (69c21c5). Its cluster masses were the
  catalogue's fitted mass-to-light column, not measured motion. By the dispersions the same
  catalogue lists, 6 of 13 clusters lie more than 1.9 of their errors above that model (2 of the
  15 have none listed), and the sparse far clusters stand two against two on 16 to 33 stars each.
  That is no evidence that clusters show the effect: double stars and tides raise a dispersion
  too. Found because a second reading in the thinking round checked a comparison I had already
  told the author was the night's sharpest observation. **The two "don't redo" lines of the 12-11
  entries are lifted for the cluster side of the host-pull check and for the pericentre door**
  (both rested on that column): the cluster side is being redone on measured star speeds as
  question 8 of the second repository. The dwarf-galaxy side, the check in disks and the density
  switch in SPARC stand, and those stay "don't redo".
- Correction 29 (23ea725; DR4.md section 9H in e9f6530, alone; the P3 annotation in 280352b). The
  2019 paper read at its TeX source: its rate is the constant de Sitter one (scale 0.863e-10 at
  H0 67.4, against our 1.042e-10), it prints no value of cH/2pi, its first derivation
  gives another function, the 1/2pi comes with an added equality for a single quantum state, and
  it does not treat lensing. By our calculation its printed metric gives half the extra light
  deflection; published lensing lies 2.0 to 4.6 combined errors from what that needs, depending
  on the radius: disfavoured, not excluded (I had first written "fails"; making the calculation a
  script showed the range). a0 = c H0 / 2 pi and a scale that follows the rate in time are this
  program's reading. No registered test changes: each compared Newton with the law at today's rate.
- P3: annotated, status unchanged. Which reading of its kill line binds is the author's.
- Lessons. (1) A catalogue's model column is not a measurement: the measured column goes beside
  it before a verdict rests on it. (2) Our texts said "derived" for months on a paper not re-read
  at its source; a source is read before a sentence about it is repeated. (3) Every text of the
  day was refused by its cold read the first time (33 defects in the three packages here, 4 more
  in the second round, one of them a sentence that was literally false). (4) Line endings are
  checked by reading bytes: the grep count misreports in this shell, and on its word my apply
  script put CRLF blocks into LF files (LF: README, DR4.md, IDEA-INDEX, PAPER4-SEED, OBJECT-TABLE,
  papers, LEDGER.csv; CRLF: LOG, PREDICTIONS, PAPER.md, DIARY, CLAUDE.md).
- Left on purpose: the count "twenty-seven corrections" in the README and the papers (three check
  suites ask for that wording); it is advanced at the next edit the author calls. The eleven
  suites and the ledger's six-gate audit pass on the files as pushed.
- Where the work is now: ../PhysicsNext (public name look-once, local, no remote yet). Its
  CLAUDE.md and LOG.md are the record of questions 1 to 11; this diary is not continued for it.
  Here nothing is running and nothing is owed except what is the author's: the frozen draft's
  title and publication, P3's reading, the parked files.

Evening of the same day. On the author's word ("Use drive A for all data ... get most of the data we
have on C to A") the 681 stored tables (data/stage9i_*.npy, data/stage9j_*.npy, 400.7 GB) were moved to
A:/PhysicsResearch_data, each copy hashed against its source before the original was removed; their paths
in data/ no longer exist, and one command copies a table back. He also asked what should become of the
older papers and proposals. A digest of all of them went to three outside readers, who agree: only the
revised DR4 paper is worth finishing, with the checks our earlier readers asked for; the public Paper 1
should be plainly withdrawn; the rest is history; no new fronts. All of it is his to decide. Three small
errors in public texts turned up while the digest was made and are held, not applied: one wrong word in
DR4-OPEN-READ.md (line 11 calls the tested law a modified-inertia law; the registration says field form),
a wrong journal reference in Paper F, and the author order of the 2019 paper, to be checked at the journal.
Trap of the day, three times: text for a record put inside a shell string, where a backticked name was run
as a command and left a hole in the sentence. Text for a file goes through the Write tool or a script file.

## 2026-12-24, evening -- the line closed: the cause check, the table built at 0.10, the draft frozen; a list of what next

To my advice to stop exploring the author asked "Do we wanna keep milking this?" and then said
"Yes let's finish this": one check on the cause, one table build with its look, freeze the draft.
At 13:40 UTC he asked for a list of what to work on after the binaries (thinking only). Everything
below is a description of data already read: no letter, no cell, 32 and 8 unchanged.

- The cause check (DR4-OPEN-READ.md, plan 94d2036, program and gates 3b1fbe3, outcome 8866172).
  The old sample's clean cut weakened to the sensitivity that the larger sample has: its close
  level rises 1.0473 to 1.0797 (+0.0324 [+0.0115, +0.0548]) and the fast close pairs go from 1 to
  12, so the cut does remove companions, but the wide-over-close number at 2 to 6 kAU stays
  (1.0622 to 1.0566, change -0.0056 [-0.0247, +0.0132]; with no RUWE cut 1.064 to 1.065). By the
  lines fixed before the look: AGAINST, on a margin of 0.0003; four of six side sets UNDECIDED. A
  fall of 0.04, what the reading needs, lies outside every interval. Not blind. The difference
  between the samples stays unexplained; chance is not excluded.
- The table build (plan e96ffcb, wrapper c60191f, look program ccdae72, check and gates 702453c
  before the run, outcome dfcda3f). Twelve tables at a share of 0.10 on the full grid of the read,
  10:43 to 18:14 UTC on drive A: (seven and a half hours; I had said about ten). On the 192 shared
  cells each equals the stored table to the last digit. One run: T -34.3168, -44.4027, -48.1217,
  -53.4704 against -34.3212, -44.5118, -48.1321, -53.8687 on the shorter grid. The longer grid
  moves T toward zero by 0.004 to 0.40 (line 5). Newton's evidence is the same on both grids; the
  law's best companion factor is 1.0 or 1.4, inside the full grid; its best noise factor still
  sits on the lowest node, 0.9. So the limit of the morning (eaa9658) is lifted at 0.10 and stands
  at 0.15; the shares 0 and 0.05 remain continuations of tables on the shorter grid.
- The draft (papers/paper1_dr4_draft.md, local, not committed): two small updates (the cause
  check; Table 4b's row for 0.10 from the full grid), a second reading by three outside readers,
  one correction pass on text only, then frozen; its SHA-256 and the list of what the readers
  still ask to be computed are in private/t3_prep/STATE.md. All three say major revision again;
  their requests need new computation and are the author's to decide.
- What next (private/t3_prep/next_1224/NEXT_LIST.md; seven reads: three outside models blind on
  one brief, one helper on our own record, three on directions; two facts checked at the page).
  My first three: (1) the Milky Way's pull toward its disk plane against its sideways pull at the
  Sun, where the one formulation of the law that passes Saturn has never been worked out; four
  days, published tables; (2) a0 against redshift per galaxy, with the wall found the same day
  (growth must stop before z about 20); one day; (3) DR4's own value of the Sun's acceleration
  from quasars, 21 per cent above what the rotation gives (2.69 against 2.21e-10 m/s2; the Gaia
  paper suspects its astrometry); needs one archive pull, so his word. One model said to leave
  gravity for problems that end in a proof. His choice is pending; nothing was started.

Lessons of the day, mine.

- A claims read by a fresh reader BEFORE the commit, both times: it found that my first text on
  the cause check overstated ("the ratio does not fall", a cause stated where a speed was
  measured), and in the text on the table look a false sentence ("no table at another share has
  been built": three exist), a difference taken from rounded digits (0.9 for 0.83) and "nothing
  measured at 0.15" (T was measured there; the cost of the grid end was not). Keep that order.
- Say in the plan what is already public: the cause check was not blind and the design helper
  found it only because the brief asked. Every number in a plan gets its population (a median I
  quoted belonged to all listed pairs, not to those the cut can return).
- An ETA from the first tables of a round, not from an old build: the rounds took 3.6 to 3.8 hours,
  not 4.8. I had also told him "half a day and 60 GB" for four shares in the morning; right was
  about ten hours and 31 GB a share. State the per-unit cost and multiply in front of him.
- Look things up before doubting: I answered "I cannot confirm" about a mathematical result of
  November that postdates my training data; it was real and two pages away.
- An outside reader's "most serious error" is recomputed before it is believed: one of the three
  said the Galaxy's field had been put into the law as its Newtonian part. The draft's own speed
  factors (1.144, 1.158) follow only when it is the total field (as Newtonian: 1.102, 1.111).
- Mechanics: a `cd` inside a Bash call moved the session's directory twice; absolute paths. One
  commit message went through a quoted heredoc; the rule is the Write tool.

Do not redo: the cause check's look (`sky` of calcs/dr4_wx_weak.py); `run` of calcs/dr4_ws_full.py
(made once); the build at 0.10 (tables in A:/PhysicsResearch_ws/tables_w10, hashes in
data/dr4_ws_build_check.txt). Corrected today in this diary: the entry that cited arXiv 2605.06659
named McGaugh; the page says Yasin and Desmond, "The Pulsar Radial Acceleration Relation".

## 2026-12-24, morning -- the registered statistic at other settings; the cause of the sample difference thought through

The author, to my question of the night: "Ok keep going" (publish the plan for the ten-minute
check, run it once, push the handoff notes) and "If you wanna think about what could cause the
difference a bit more, you can." No registered test, no credence move, no letter: both parts are
descriptions of data already read. Record: DR4-WB5-LOOK.md, six dated additions (0e9ba27 to eaa9658).

- The check that four cold reads of the draft asked for first. From model tables that already
  existed (calcs/dr4_ws_sens.py; three checks, one independent code read; one run): with the share
  of orbits at eccentricity 0.95 to 0.995 at 0.10, 0.15, 0.20, 0.25, alike or different for close
  and wide pairs, T, S and G stay beyond their thresholds in every variant. The margin depends
  strongly on the share: T -34 to -54, -54 to -76, -81 to -100 (registered), -108 to -127. Both
  hypotheses prefer 0.15 among the four. The noise of the wide pairs fully free: G moves by at most
  6. Companion motion factor down to 0.25: T moves by at most 0.9, Newton's best stays at 0.5.
- Below 0.10 no table exists and a build takes about eight hours. Shorter way, same morning
  (calcs/dr4_ws_low.py): the model populations hold the same orbits at every share, so stored tables
  can be continued linearly in the share; the same continuation applied between stored tables
  measures its own error (2.2 for one step, 3.0 for the longer lever, 8.0 for two steps). Result: T
  -37 to -53 at 0.05, -57 to -77 at 0, -39 to -61 with the shares by bin near what the angles give.
  The size of T is smallest near 0.05 to 0.10 and grows again toward 0. A continued table is not a
  built one; the build at 0 and 0.05 stays the proper check and is not started.
- The cause of the difference between the two samples: thinking only, nothing run on the sky. Three
  outside answers (two blind, one attacking my candidate) and my own arithmetic agree on the shape
  of it: the disagreement sits in ONE range (from close to 2-6 kAU the old sample rises by 0.103 in
  ln C, the larger falls by 0.018; difference 3.2 errors; from close to 6-20 kAU they rise alike),
  and no single physical cause gives "one sample rises, the other does not". Leading reading:
  hidden third stars that the cleaning removes better in bright, near pairs, with the catalogue's
  cut at 5 Msun and the stability limit making a window at 2-6 kAU; chance in one range of one
  sample second. A change of gravity as the cause of the DISAGREEMENT: 1 to 5 per cent in all three
  answers. One cheap check proposed (weaken the old sample's cleaning to the larger sample's
  sensitivity), not run: the hunt on that range was stopped by the author's word on 12-23.
- Mine, today. (1) A sentence of my plan about the table builder was wrong (I had read six lines:
  the block is divided by the draws KEPT below the catalogue's ceiling, not by all draws). The helper
  that wrote the program found it; corrected in the record before the run (472c967). (2) Seeing T
  shrink from 0.25 to 0.10 I expected it to vanish near 0; it turns around. (3) Last night's
  report carried a hand comparison (the larger sample's wide pairs against the old sample's close
  pairs, 1.047 and 1.085, "near the law's values"). If the larger sample's offset is of the mass
  kind, its wide pairs carry it too and that comparison means nothing. It is in no record; it
  should not be repeated without that sentence.
  (4) My two outcome texts left out a grid end that the records print: at shares of 0.15 and below
  the law's best companion motion factor sits at 1.4, the upper end of the grid that exists there,
  so the margin at those shares may be overstated. And one sentence ("T does not move toward
  zero") was not exact in one of eight numbers. The helper who updated the paper draft found
  both; a dated addition says so (eaa9658). (5) The `;` inside a commit chain again: a failed step,
  then git ran on nothing and printed the untracked list. Nothing was committed. A script file
  with `set -e`, every time.

- Trap #123. A sentence in a public plan about what a program does, written from a few lines of
  it. Read the whole function, or give the sentence to the helper who will read it anyway, BEFORE
  the plan is published.
- Trap #124. Continuing four numbers by eye beyond the end of a grid and reporting the trend as a
  worry or a hope. Where the model allows it, continue the tables and gate the continuation on
  stored ones: it took twenty minutes.
- Trap #125. A ratio formed across two samples from their recorded levels (wide pairs of one over
  close pairs of the other). It is a comparison only if the offset between the samples is absent
  from the numerator.
- Trap #126. An outcome text that gives the headline numbers and not the best nodes at the ends
  of their grids, when the plan asked for them. The rule of 2026-12-13 (a nuisance at its bound is
  a grid edge in another dimension) applies to every variant, not only to the registered setting.

Do not redo: `run` of calcs/dr4_ws_sens.py and of calcs/dr4_ws_low.py (their records exist and the
programs refuse); `selftest` and `gates` may be repeated. Open, the author's: tables built at 0 to
0.15 on the longer grid; the check on the cause; the title and publication of the revised Paper 1 (draft local,
updated with these results, papers/paper1_dr4_draft.md).

## 2026-12-24, early morning -- the revised Paper 1 drafted; three cold reads say major revision

The author, to the one-page proposal: "Ok go for it" (write the revised Paper 1 as one DR4-centred
paper, the old full-sample fits dropped, the unexplained 6 per cent in the abstract, the title his).
No run on any pair, no credence move, no commit of the draft: it stays local until he has read it.

- How it was made: four Opus helpers collected facts, each fact a verbatim quote from a tracked
  file, checked by script (582 facts in the end); one drafter wrote from the facts only; a script
  checks every number of the draft against the facts and the style rules; one figure builder (three
  figures, every plotted string checked in its source); references checked at the publishers' pages.
  Files: papers/paper1_dr4_draft.md, papers/figs/p1r_*, calcs/paper1r_figures.py (all three local,
  excluded), and private/t3_prep/p1rev/ (SPEC, rulings, facts, checkers, reports).
- What the facts helpers corrected in MY specification: (1) "registered before the data were
  requested" is false as written: only the wide pairs' DR4 motions were unrequested; the close
  pairs' motions, and the errors and RUWE of all pairs, had been read, and the quartiles, grids and
  the share 0.20 were chosen on the close pairs. (2) The statistic is one joint likelihood of all
  four bins: nothing is "fitted on the close pairs and carried over". (3) My proposal's mass level
  "1.11 to 1.22" is in no record: it is 1.15 to 1.22 for all clean pairs and 1.11 to 1.15 on the
  main sequence (the entry below repeats the wrong range). (4) The two "model families" of the
  corrected EDR3 fit are two different functions; the one that reads like Newton is the law tested.
- Three cold reads of the draft (one fresh Opus as a journal referee, two outside models; the third
  outside model failed on a command-line length limit and was rerun from a file): all say MAJOR
  REVISION, and for the same reasons. The registered result is reported honestly, but it rests on
  the share 0.20 of very eccentric orbits (the angles ask for 0.02 to 0.10, the corrected EDR3 fit
  for 0.15), both best fits sit on an end of a grid, the scatter is tied to the formal error, and
  under the stricter rule of the registration before it the same data give no decision. First
  demand of all three: T at other shares, with freer noise, off the grid ends.
- That demand can be met in part from tables that exist (shares 0.10 to 0.25 for close and wide
  pairs apart, noise entirely free, companion factor to 0.25): under ten minutes, no GPU. Plan
  written (private/t3_prep/p1rev/ADD_SENS_PLAN.md; feasibility report beside it). NOT published and
  NOT run: the push of a plan for a look he had not asked for was declined, rightly. His go.
- The second finding of the cold reads: the two samples do not stand at the same LEVEL. C (dynamical
  over photometric mass, all clean pairs), EDR3 sample against DR4 sample: close 1.065 against
  1.189, 2 to 6 kAU 1.181 against 1.168, 6 to 20 kAU 1.117 against 1.255. They agree at 2 to 6 kAU
  only. So the "6 per cent" of the EDR3 sample and the "nothing" of the DR4 sample both hang on
  whose close pairs are the reference: referred to the brighter sample's close pairs, the larger
  sample's wide pairs would stand high at 2 to 6 kAU and higher at 6 to 20 kAU; referred to the
  larger sample's, neither rises at 2 to 6 kAU. No interval was computed for a cross-comparison and
  brightness and distance cannot be balanced between the samples (step C). The draft's Section 7
  says both halves. My first ruling said only "they differ mainly in their close pairs" and gave
  the half that speaks against the law; the verification read caught it from the full table.
- Found on the way, not acted on: Paper F cites the law's paper as PRD 99, 084042; the publisher
  has PRD 100, 024029 (the other number is a paper on gravitational waves). The notice of the old
  Paper 1 and the README do not carry three things the record has: no decision under the stricter
  rule, the margin classed as a difference of the model's nuisance fit, the grid ends.
- Trap #119. A number in a page for the author that joins two recorded ranges into one. Every
  number of a proposal is searched in a tracked file before it is written, as for a paper.
- Trap #120. Describing a registered test from the notice or from memory. Its page, its code and
  the look after it are the sources; the notice is a summary and had left out what weakens it.
- Trap #121. A ruling that generalises one reader's remark ("the samples differ in their close
  pairs") without the full table beside it: the third range said otherwise. Before a sentence about
  "the samples" is ruled, every range of the table is read.
- Trap #122. A name check that stops on a cited author's surname; a prompt too long for a command
  line. Outside readers get long texts as a file in their own directory.
- Don't redo: the hosting service's public event list and the public event archive do not hold the
  push of the registration. No independent time stamp of it exists; the next registration gets a
  dated deposit at the moment it is made.

## 2026-12-23, late night -- the hunt on Paper 1's bin stopped; a one-page proposal for the revised paper

The author, to my report on step C: "Ok go for it" (stop on Paper 1's 2-6 kAU range; a one-page proposal
of what a revised Paper 1 would say about DR4). No run, no paper edit, no credence move.

- The page: PAPER-PROPOSALS-2026-12.md (local, never committed). One DR4-centred paper: the registered
  result (Newton over the law at full strength by 81 to 100 units, line 10; nothing about weaker
  strengths), the descriptive picture of both samples, the corrected EDR3 read of 12-17 (stage 4QL,
  never put in the paper), the unexplained 1.063 with a section of its own, method lessons in half a
  page. Out: the withdrawn limit and every full-sample number at a non-zero strength (superseded by the
  sampling defect, never recomputed). Four decisions are his: one paper or two, drop or rebuild the
  full-sample fits, the title, how loud the unexplained 6 per cent is.
- The claim map (private/t3_prep/wx/reportR_inventory.md) is the thing to keep: which sentences of the
  abstract and of conclusions 1 to 7 stand, are withdrawn, superseded or overtaken, each with its
  pointer. Conclusions 4 and 5 and the full-sample half of the abstract have no valid current number.
- Outside, blind, all three: one paper centred on DR4; put the stopped attempts in a main-text table
  and the two samples' 1.063 and 0.998 in the abstract; the first referee question is what the stopped
  attempts taught before the sixth registration; the weakest point is the assumed cancellation between
  close and wide pairs while the mass level of 1.11 to 1.22 is unexplained.
- Trap #118. I told the outside models that the registered result speaks against "0.8 to 1 of the
  modelled boost". That is the wording of the FIRST registration (9C); the test that was read (9G)
  compared full strength with zero only. A registered result is quoted from the page of the test that
  was read, never from an earlier amendment. The helper caught it; the proposal says so.

## 2026-12-23, night -- the close pairs of the two samples (step C): not the precision cut; brightness and distance

The author, to my report on step W: "Ok go for it" (the look at why the two samples' close pairs differ,
and one sentence on the masses in Paper 1's notice and the README). Both done. Descriptive; 32 and 8
unchanged.

- Step C (additions 38 to 42; plan 8b1c97f, added before the look 574be33 and f714253, program d487e78,
  outcome 3782a66; run 21:42:49 to 21:43:31 UTC; calcs/dr4_wx_close.py). My lead was wrong, and the
  selection said so before any velocity was read. The two lists were split by sigma_E < 0.03 km/s on
  EDR3 errors; I had told the author that this is also a cut against stars with noisy astrometry. The
  counts: of 3,820 clean close pairs of the other sample on the ridge, 1,263 are farther than 200 pc,
  2,346 are too faint for the cut at their distance, and 211 are there for an excess of error; those 211
  have 15 visibility periods against 21, so much of their excess is scanning. The cut split the lists by
  brightness and distance.
- On the sky. The 211 weigh 1.089 [0.965, 1.214] with no fast pair (2.8 would have been needed);
  returned to Paper 1's pairs they leave its 2-6 kAU value at 1.0571 [1.0259, 1.0894], +3.05 scatters
  ("the change is not resolved"; "an excess remains"). No dose of the close-pair level in the excess of
  error (-0.039, -1.1 scatters), nor in the asymmetry of the two stars' errors, nor in EDR3 ruwe. At
  equal kinds of stars and one clean cut Paper 1's close pairs stand at 0.9402 [0.8978, 0.9845] of the
  other sample's (-2.3 scatters): the kinds of stars take three tenths of the gap (1.047 against
  1.147), two thirds remain. Same at 6-20 kAU (the other sample 1.12 times higher), reversed at 2-6
  (0.95, not a reading). Fast pairs in the close bin: 1 of 2,569 (Paper 1), 14 of 2,557 (the other
  sample at Paper 1's distances), 5 of 1,263 (far), 0 of 211 (removed for excess): the fast pairs go
  with FAINT pairs, not with noisy ones.
- With every fainter pair of Paper 1's own distance range returned (no reading fixed): 1.0249 [1.0030,
  1.0480] at 2-6 kAU (+1.8 scatters) and 1.0028 at 6-20. So Paper 1's excess lives in its bright,
  precise pairs and is diluted by the fainter pairs of the same volume.
- At 2-6 kAU the other sample's level rises with signs of ONE disturbed star (asymmetry of errors +0.11,
  2.3 scatters; EDR3 ruwe +0.10, 2.2; all pairs +0.13, 3.6, not steady), not with the excess of error;
  nothing of the kind in the close bin. No reading was fixed on it. It fits step W's ruwe dose at 2-6
  kAU: weakly moved stars matter in the wide bin.
- What could not be done. The plan's main comparison (across the cut at equal baseline error) had 191
  effective pairs against a floor of 300: R1 and R2 not formed. R4 at 2-6 kAU sat at its marks (0.9906
  on Newtonian skies, 0.9878 with masses that err) and was not read, by a note published before the run.
  Brightness and distance cannot be balanced between the samples (weights do not exist or rest on a
  dozen pairs).
- Outside. Codex's attack replaced my three-way split by the comparison across the cut at equal baseline
  (which then had no pairs: nobody had counted) and wrote the objection that mattered: the same kick is
  a larger part of the speed in a wider pair, so pairs sent away should raise the other sample MORE at
  2-6 kAU. The purge sketch on simulated skies agreed: at most 1.018 for Paper 1. Gemini and Grok, blind:
  unseen companions with the window of the trim (55 and 40 per cent); Gemini's check (the two stars of
  a pair are scanned alike, so the ratio of their error excesses is free of scanning) went in as the
  asymmetry a.
- The sentence in the papers (7a23b55): photometric mass errors that depend only on absolute magnitude
  and height above the main sequence do not explain Paper 1's main-sequence value of 1.062 (at most 1.3
  per cent for masses 0.8 to 1.6 times photometric; 1.063 [1.030, 1.096] with the close pairs weighted
  to the wide pairs' mix). The cold reader caught my first wording pointing at the wrong number (1.055,
  the all-pairs value). Suites pass; tex unchanged. Step C is not in the papers.
- Traps. #113 A helper was briefed to write private/t3_prep/wx/reportC.md, which existed from 12-22:
  look at the target name before a brief names an output file. #114 A plan whose main reading rests on
  an overlap of two sets is published only after the overlap is counted; the selection-side columns
  give the count in a minute (here 248 against 295 pairs). #115 A mark "mean within 0.01 of 1" on a
  ratio and on its inverse are two marks (0.9906 passes, 1.0107 fails): the plan must say which number
  carries the mark, and a reading that sits at its mark is settled by a note published before the run,
  not by the program's flag. #116 A lead told to the author as "my lead" was a guess about what a cut
  selects; the cut's variable could have been decomposed (magnitude, distance, scans, excess) from
  columns on disk before saying it. #117 Adding a sentence to a dense notice: name the number it
  speaks about ("this paper's value" had two antecedents).
- Mine, not in the record. Three candidate causes of Paper 1's 2-6 kAU value have now been tried and
  none carries it: masses by kind of star, the precision cut, composition. What is left is chance in
  one bin of one sample, or something that goes with bright near stars and cannot be separated with
  these two lists. Radial velocities cannot settle it (orbital speeds of 0.3 km/s against errors of
  0.3 to 1 km/s per star). I would stop the hunt on this bin here and turn to what the whole read says:
  both samples as one sit within 1 to 2.5 per cent of Newton, the law's 1.048 and 1.105 are not there.

## 2026-12-23, late evening -- can the masses do it (step W): no; the two samples straddle 1 and differ in their close bins

The author, to my report on step P: "Could it be problem in weight estimates? Do whatever necessary". One
more read on pairs already read, plans public first, run once. Descriptive; 32 and 8 unchanged. Papers and
README not touched again (the notice of this afternoon stands; step W is not in it, his call).

- Step W (additions 34 to 37; plans 4030613 and 5561ab6, program 833067d, outcome 527dafe; run 17:14:02 to
  17:14:53 UTC; calcs/dr4_wx_weigh.py). The answer came before any velocity: Paper 1's close bin and its
  bin at 2-6 kAU hold nearly the same kinds of stars, so masses erring by kind of star (fifth of M_G x
  height above, on, below the ridge) can give at most 1.0053 on speeds between them (1.0127 for errors
  of 0.8 to 1.6; a law that also varies inside a kind 1.013 to 1.024), against 1.0622. On the sky, with
  each sample's close pairs weighted to the kinds of stars of its wide bin (any such mass error then
  cancels, nothing is fitted): Paper 1's pairs 1.0628 [1.0300, 1.0960] at 2-6 kAU, 3.45 scatters, the
  balance moving it by +0.0006; 1.0570 with distance, total mass and brightness balanced too; 1.0015 at
  6-20. The other sample 0.9980 and 1.0081; both 1.0163 and 1.0071 (no difference from Newton).
- What the trims show. Paper 1's class A at 2-6 kAU: 1.0369 up to 1.414, 1.0628 up to 2: ten pairs of
  1,195 carry 0.026, as companions' motion would (+0.023) and a factor would not (+0.0002); the rest is
  1.9 scatters above Newton. The other sample with its fast pairs set aside reads BELOW 1: 0.979 (class
  A), 0.972 for all its pairs at 2-6 kAU, 3.2 scatters below Newton, no reading fixed. So the two
  samples straddle 1. They differ in their close bins: level 1.047 against 1.147 on the ridge, 1.042
  against 1.157 at equal brightness of the brighter star; at 2-6 kAU they are alike (1.18, 1.14).
- Companions' motion. The line of step Q's record that nobody had read for single samples: with the
  share matched bin by bin (0.01, 0.10, 0.03) Paper 1's pairs give 1.044 to 1.046, and the sky's value
  does not differ from it. But that share is fitted to the same bin's fast pairs; one share at every
  separation gives MORE fast pairs in the close bin, not fewer (two laws of kicks), and no simulated
  sky has the sky's 5 and 19. So: consistent, not explained.
- Outside. Gemini and Grok, blind: mass errors unlikely (it needs a 13 per cent swing in one bin only);
  both named hidden companions with the window of the trim, and chance. Codex's attack was the best
  contribution of the day: do not fit a correction, balance the populations, and print from photometry
  how large an explanation would have to be. The rule (e) I wrote would have forbidden correct
  sentences; fixed before publication.
- Traps. #109 A rule "the range excludes zero" on a 5th-95th range errs in a tenth of cases by
  construction: the gates counted 0.086 to 0.091 and the sentence was not read. Write the false-call
  rate of a rule beside it when the rule is written. #110 "A factor on all speeds stays under every
  trim" was my sentence in a published plan and is false below about 1.4 (a factor 1.05 reads 1.030
  at a trim of 1.0): a claim about what a statistic does under a cut is simulated before it is
  printed. #111 A line of a published record (single samples with matched companions) sat unread
  for half a day because the readings were fixed for the pooled sample only: after a run, read the
  lines the readings do not cover. #112 The band arithmetic of step P (C by band of u) looked like "all
  of Paper 1's excess is in the tail"; the median said otherwise (+4 to 5 per cent). Two statistics
  before a sentence about where an excess sits.
- Mine, not in the record. The oddity is not "Paper 1 at 2-6 kAU" but the two close bins. Paper 1's
  close pairs are light (1.05) and almost free of fast pairs (5 of 3,550); the other sample's are heavy
  (1.15) with 54 of 7,741. The two samples were split by one cut: the formal error of the relative
  velocity under 0.03 km/s on EDR3 errors. EDR3 formal errors grow with astrometric excess noise, so
  that cut is also a cut against stars with companions, and the other sample is, by construction, what
  failed it or lies farther. Why it would act on close pairs and not on those at 2-6 kAU I do not know;
  that is the next thing to look at (the EDR3 formal errors and excess noise of the two samples by
  bin, at equal brightness). The faintest fifth of stars needs a mass factor of 1.32 to 1.35 in every
  fit: the table's faint end, or faint stars' companions.

## 2026-12-23, evening -- the mass level and the fastest pairs by height above the main sequence (step P); the notices updated once

The author: "Ok go for it" (to my question: run the look on the fast pairs and the mass level, then update
the notices in the papers and the README once). One read on pairs already read, plan public first, run
once. Descriptive; 32 and 8 unchanged.

- Step P (additions 31, 32, 33; plan d5c6649, program 007afd2, outcome 8c52dd6; run 15:43:39 to 15:44:31
  UTC; calcs/dr4_wx_height.py). Every star gets delta = M_G minus the ridge at its EDR3 colour; pairs: A
  both within 0.4 mag, B a star above, L a star below. Level = C sky / C reference (dynamical over
  photometric mass). Both as one, close bin: all 1.1491, A 1.1095, B 1.2864, L 1.0390. Fixed readings:
  B higher (+0.1768, dealings -0.044 to +0.090), L lower (-0.0706, dealings -0.026 to +0.095): together
  they speak for masses that err with the height (the level falls steadily with height inside the ridge
  too: 1.195, 1.140, 1.042). Blended companions of the simulated cases leave 1.02 to 1.08 on the ridge:
  they do not account for 1.1095, against the case f = 0.30 by 0.0003 only (marginal). Gamma on class A
  1.0163 [0.9974, 1.0361] and 1.0063 [0.9819, 1.0306]: does not differ from Newton in either bin; the cut
  lowers the 6-20 value by 0.0178 (-2.2 scatters). A factor 1.05 would read 1.051, 1.048.
- The fast pairs: 192 between 1.414 and 2 circular speeds at 0.2-20 kAU (reference about 1; simulated
  companions of mass alone 17 to 35, with step K's motion 110). C sky minus C reference: pairs up to
  1.414 carry +0.112, +0.078, +0.081, pairs above +0.037, +0.094, +0.120: for both samples as one the
  whole rise with separation sits above the bound. 39 of 192 are of class B (0.203 against 0.154): not
  resolved (resolved in the redder pairs alone, outside the reading). They have a fainter second star,
  slightly larger ruwe and release difference, lower distance; parallax differences alike.
- The two samples. Class A levels: WB5 1.147, 1.136, 1.155; Paper 1's 1.047, 1.182, 1.046. Paper 1's
  close bin has 5 fast pairs of 3,550 (WB5 54 of 7,741). Gamma of class A at 2-6 kAU: WB5 0.9951, Paper
  1's 1.0622 [1.0296, 1.0954], 3.4 scatters above its skies, no reading fixed for single samples. So my
  hunch of the afternoon was half right: the samples differ mainly in the close bin, but Paper 1's 6-20
  bin is as low as its close bin, so its 2-6 bin stands above both neighbours. NOT explained.
- The notices (28181b2): Paper 1's notice and the README updated once with both statistics, Paper 1's own
  values by both, the small excess at 6-20 kAU and what matched companions give, the main-sequence
  pairs, the unexplained absolute level, 20-50 kAU no longer quoted. Papers 2, 3, F unchanged (they quote
  no number of the read). Eleven suites and the ledger check pass; the MNRAS tex unchanged.
- Traps. #103 My own note on the gates had four wrong or overstated statements (a level called a share
  of a share; "Gamma does not move" although the case with motion moves it by 0.02; "lower bounds"
  without a run; the case with motion left out of what L3 can tell): read every row of a table of
  cases before writing what the cases show. #104 A caveat that removes a number removes every number
  it applies to: I dropped Paper 1's medians "because the form is refused" while keeping the pooled
  ones, which fail the same form; the cold reader caught it. #105 Two decimals hid a recorded excess
  (1.0240 [1.0040, 1.0434] printed as 1.02 [1.00, 1.04]) and doubled a gap (1.0251 against 1.0125):
  print the digits that keep a fixed reading visible. #106 A percentile rule on a mixed population: the
  plan's ridge began in the white dwarfs; the builder caught it and the deviation was declared before
  the look. Print the end bins of any running statistic at the plan stage. #107 A threshold of mean plus
  two scatters of a simulated case needs the simulation's own error beside it: L2 was called by 0.0003
  where the line is known to 0.0005. #108 The sentence about Section 6.4 named the wrong bin (the ratio
  is 6-30 over 0.2-2 kAU); a sentence about an old result is checked against that result's definition.
- Outside: Gemini and Grok blind on the causes (both: companions' mass first, then their motion; ridge
  pairs expected at 1.06 to 1.12; cut by height biased by distance and by the fast tail); Codex attacked
  the plan (ten points, eight adopted: a sky with masses that err and no companion; class L is a
  comparison class, not a control; dealings within sample; every sentence counted on the skies).
- Mine, not in the record. The picture now: (i) nothing rises with separation in the body of the
  distribution; (ii) the absolute level is partly a mass table that errs with height (a mass from colour
  and magnitude together would test it), partly something on the ridge too (non-blended companions, the
  table's zero point, the slope of the semi-major axes: 1.05 to 1.12 at a^-1.0); (iii) the rise with
  separation is 192 pairs no bound orbit gives; (iv) Paper 1's 2-6 kAU bin is the one place where a
  factor like the law's shows, in one sample, in one bin, absent in the bin beyond it and in the sample
  three times larger. Next: that bin (what its 1,672 pairs are: angles, the deficit at 60-75 degrees,
  the 19 fast pairs), the fast pairs, masses from colour.

## 2026-12-23, afternoon -- where the two-part form fails (step S); a statistic without an eccentricity law (step Q)

The author: "Ok keep going" (to my question: go on with why Paper 1's pairs misfit the two-part form, and
hold the notices until the reference is settled). Two reads on pairs already read, each plan public
first, each run once. Descriptive; 32 and 8 unchanged. Papers and README untouched.

- Step S (additions 25, 27, 28; plan 20418ce, program c50d15f, outcome 6c5344a; run 12:57:59 to 13:02:33
  UTC). With the lower edge of the share's window free the form is still refused for Paper 1's pairs in
  both closer bins (18.59 against 15.87; 16.28 against 15.67) and not for the WB5 pairs. The misfit of
  the counts is a deficit at 60 to 75 degrees from the joining line in both bins (507 of 565.3; 209 of
  252.7), smaller in EDR3 motions. No edge reading anywhere (power, or the form refused). Of eleven
  properties only the mass ratio leads (close bin, both samples; known). At equal composition no
  difference of the share, little power. Number against the free-edge form 0.9877 [0.9644, 1.0115] and
  0.9963 [0.9630, 1.0221]. So: the reason for Paper 1's misfit was NOT found.
- Step Q (additions 26, 29, 30; plan ba44bd1, program 45bdf91, outcome f8333ce; run 13:11:33 to 13:12:17
  UTC). Gemini, asked blind for an estimator free of the orbit shapes, gave the projected Jeans relation
  lambda <v_par^2> + mu <v_perp^2> = GM/s (lambda = (alpha+1) mu; Leonard-Merritt weights at alpha 1);
  Codex derived it independently; a helper's simulation has it within 0.11 per cent of 1 for seven
  eccentricity laws (calcs/dr4_wx_jeans_check.py). In the program: 0.001 between six truths against one
  reference (medians 0.02 to 0.06); a factor 1.05 returned as 1.051, 1.049; scatter 0.008, 0.010 (the
  median number 0.014, 0.017). Sky, both as one: 1.0125 [0.9970, 1.0275] at 2-6 (does not differ from
  Newton, nor from Newton with the matched companions 1.0251) and 1.0240 [1.0040, 1.0434] at 6-20 (an
  excess over 1.0000 of the size the matched share gives, 1.0207; on the line with the sky's own
  scatter). Trim 1.5 instead of 2: 0.9926 and 1.0004. Gamma minus the median number +0.026, +0.029 (2.7,
  2.5 scatters): "they differ", neither preferred. C of the sky alone 1.15, 1.17, 1.22.
- Mine, not in the record. (i) Medians read 1 to 1.5 per cent low, Gamma 1 to 2.4 high; matched
  companions account for Gamma's side; the median's side has the refused form as its suspect, untested.
  (ii) Paper 1's "odd bin" may be its CLOSE bin: C 1.07 there against 1.17 to 1.19 in its 2-6 bin and in
  WB5's bins: a cleaner anchor would raise every wide number of that sample. (iii) C of 1.15 to 1.22
  means u is inflated by 7 to 10 per cent, so the bound limit 1.414 shows near 1.52 to 1.56: a trim at
  1.5 cuts bound pairs on the sky and not in the reference. The 0.993 / 1.000 at trim 1.5 is therefore
  not a clean number; the mass scale comes first.
- Do not redo: the edge of the window (no power below 11,000 pairs); S3 at 2-6 kAU for Paper 1's pairs
  (needs a difference as large as the share); Q2 at 6-20 kAU without the depth term; raw second moments
  in a sky over reference ratio.
- Traps. #97 raw second moments in a ratio dilute an injected factor by the noise term (an outside
  reader caught it in the plan). #98 a 95th percentile of a statistic that is exactly 0 in 94.5 per cent
  of skies is a threshold of 0.33: print the share of zeros beside any percentile. #99 nine cases at a
  tenth each refuse a true form in half the skies: fix the reading on the case the question is about.
  #100 a shift measured on one kind of sky added to a mean from another: say so and give the size.
  #101 "three times", "twice": give the ratios. #102 a helper's report is private: a public note may
  state only what a public record prints (the checker found two such sentences).
- Helpers and readers: Opus 2 builders, 2 code reads, 4 claims reads, 2 drafters, 1 simulation helper;
  Codex 3 (two attacks, one derivation), Grok 1, Gemini 1 (inline brief, the fix of the day).
- Next, proposed to the author: the level of C and the pairs between 1.5 and 2 circular speeds (masses
  from colours: BP-RP is in the EDR3 catalogue file for every pair; C by magnitude, ruwe, release
  difference); Paper 1's close bin; then the notices once.

## 2026-12-22, late night -- the two-part reference and the direction of the errors (step F)

Followed straight from steps I to K, under the same word of the author and the standing pattern (plan
first). The gate that failed in step I printed the clue (the index acts on pairs moving across the line);
step K's arithmetic said speeds flat with angle, counts not. Step F fitted, per bin, a power law plus a
share of orbits at e 0.95 to 0.995 on counts AND speeds by angle (both unchanged by a factor on speeds).

- Result (twenty-fourth addition): index 1.0 to 1.1 with a share of 0.08, 0.10, 0.02, 0.00 from the close
  bin outward. Chi-square 38 and 29 against 96 and 70 for one power law. Speeds by angle described in
  every bin; the counts in six cells still fail in the two closer bins, so the form is NOT validated
  there. Read against it, both samples as one: 0.9865 [0.966, 1.014] and 0.9947 [0.964, 1.023] at 2 to 6
  and 6 to 20 kAU. Paper 1's bin at 2 to 6 kAU asks twice the share (0.16 against 0.08); its number
  falls from 1.061 to 1.036.
- Simulated skies of the two-part kind read the old way show the sky's tilt (+0.19, +0.18) and a number
  up to 0.03 low where the share differs between bins.
- Errors along the joining line: not seen in the difference of the releases at 4 arcsec and beyond
  (0.94 to 1.01); below 4 arcsec the errors point ACROSS the line (0.62, 0.75), in both samples.
- An outside reader's attack on the plan changed the validation rule (the speeds' term alone could pass
  beside bad counts) and proposed the check on the errors' direction. Both were in the plan before the look.

Do not redo: one power law fitted on counts alone as the reference (superseded as the best form); errors
along the line as the origin of the share.

Open, in order of use: why the counts still misfit in the two closer bins (the share's window is taken
from WB5's tables, not fitted; the equal-mass pairs are a second population with index near 3); the
excess of the close pairs over the reference (3 to 7 per cent; 0.574 against 0.538 below 15 degrees);
the widest bin against a validated form.

Traps met:
- #95 A heading over 105 characters stops the append script, and a pipe after the script hides its exit
  code: the commit did not happen and the next command ran. Redirect to a file, then read the file.
- #96 The UTC date changes at 00:00 while the local date has already changed: stamp date and clock from
  the same clock call (the append script now does).

## 2026-12-22, night -- the eccentricity index, the joining line, the equal pairs (steps I, J, K)

The author's word at about 22:10 UTC: "Go for it" (the check on Paper 1's pairs with DR4 radial
velocities, proposed in the evening report).

Before writing the plan I did the arithmetic I should have done before proposing: the term of a missing
radial velocity is 1 per cent of circular speed at 2 to 6 kAU, for a fifth of the pairs, and it enters at
second order. The check could only say "no change". I said so in the plan (eleventh addition), kept the
check because it costs minutes, and added parts that address the open item itself. Three steps followed,
each with plan, program, gates on simulated skies, one code read, one run, one claims read:

- Step I (outcome b421056). DR4 radial velocities change nothing (index 2.1 stays, number 1.0607 to
  1.0606, pooled read unchanged). On 400 one-index skies two samples differ as the sky's do in 0.030 of
  cases: beyond chance at that level, one bin of three, unexplained. The read depends on a wide bin's
  index RELATIVE to the close bin's (0.07 per unit; a common shift cancels). Pooled with indices refitted:
  0.99 [0.97, 1.02], 0.99 [0.96, 1.02], 0.94 [0.89, 1.00]. Pairs of mass ratio >= 0.9 ask for an index
  higher by 1.2 to 1.6 out to 6 kAU in both samples (our own read of 12-11 had it on Paper 1's pairs;
  Hwang et al. 2022, arXiv:2205.05690). Weighting the reference by angle FAILED its gates.
- Step J (outcome 3191cd7). From the failed gate's table: the index acts on pairs moving ACROSS the
  joining line, hardly on those moving along it. The read on pairs within 30 degrees of the line is
  index-free on simulated skies: 0.96 [0.94, 0.99], 0.97 [0.93, 1.01]. Speeds by angle do not agree with
  the power law the counts ask for: slope +0.14, +0.20, +0.13 per 90 degrees (4.0, 4.8, 2.2 scatters).
- Step K (outcome in the twentieth addition). Without the equal-mass pairs: 0.98, 0.98, 0.98 (half of
  the widest bin's rise is refitted indices; I first wrote it sat in the 91 equal pairs); the tilt stays in the unequal pairs at 2 to 6 kAU (3.4
  scatters); unseen companions to four times the matched share do not make it (0.02 to 0.03 against 0.13
  to 0.20). The sky's median speed is flat with angle, as for index 1.0, while the counts ask for 1.6:
  the second form (index 1.05 plus a share at e 0.95 to 0.995) is a candidate of that kind. Not tested.

Do not redo: DR4 radial velocities on Paper 1's pairs; the reference weighted by angle; unseen companions
as the origin of the tilt; the mass-ratio split as the reason for the samples' gap (it gives 0.06 of 0.6).

Traps met:
- #89 I proposed a check before doing its arithmetic on the pairs' properties. Ten lines of arithmetic
  before any recommendation that names a mechanism.
- #90 A reading with a fixed line (0.02) has to be compared with the scatter of its statistic on
  simulated skies BEFORE the plan is published. Twice tonight the builder's gates showed a line of mine
  would fire by chance (a quarter to a third of skies) or would name where an effect sits from its
  absence elsewhere; both were restated before the look. Write lines as "twice the scatter measured in
  the gates" from the start.
- #91 A ledger row naming two scripts in one field fails the ledger's check G2, and my publish script
  committed anyway because it printed the check instead of testing it. The script now tests for six
  passes. One row per program.
- #92 Ordinals of the additions: count the headings by script; a commit message of mine says
  "sixteenth" for the fifteenth.
- #93 The claims reader found me wrong about our own record again (the 12-11 read was already on DR4
  motions). Grep LOG.md by the property before writing "new here".
- #94 Outside tools: the Codex app changes its path with every Store update (ask Windows for the
  package location); Gemini's command line refused to open its files twice, alone.

## 2026-12-22, evening -- the matched read, the notice shortened, three repairs

The author's word at about 16:50 UTC: "Okay do the recommended next step. Short is always good, but ask
other models. Of course, fix whatever necessary".

The matched read (step M; tenth addition df61e10). Before building I sent the design out: one model to
attack it, one to design blind. Both moved it: keep step R's statistic and only reweight the close pairs
(my regression of per-pair residuals fails the identity check, medians do not commute); add a control
inside the close bin; compare the two samples like for like; inject a factor of acceleration to see that
matching does not eat a law. One of them also saw what I had not: in the ratio of the two samples' numbers
at 2-6 kAU over 6-20 kAU both anchors cancel (1.106), so no change of an anchor as a whole could close it.

Found: matching in mass and distance moves the read by 0.007 at most. The gap between the samples at 2-6
kAU (0.094) is half the eccentricity index each sample's angles ask for (2.1 against 1.5): with one index
0.049, with the indices exchanged 0.003. Both samples as one: 0.99, 0.99, 0.93. Control inside the close
bin 1.00 and 1.01. The close pairs sit 3 to 8 per cent above the reference across the whole distribution,
more for light pairs, and not at all in Paper 1's cleanest quartile.

Paper 1's notice: 1,353 -> 904 words. Two outside models each wrote a 500-word version; the checker then
asked seven clauses back. Their lists of "a reader may miss" agreed with each other, which is how I chose.

Repairs: the 0818 suite's span (December annotations had fallen inside it), the tex converter's three
Greek letters with a regenerated tex (239b1ab), four README sentences on the withdrawn limit.

Traps met (continuing the count):
- #85 The reading I fixed for the two-sample comparison failed its own count on simulated skies (wanted
  outcome in 54 and 63 per cent). The gate did its job; the fault was fixing marks (0.04, 0.07) without
  knowing the scatter (0.05). Second time today. Ask the builder for the scatter BEFORE writing the marks.
- #86 A heading over the line limit stopped the append script, and a newline after a heredoc turned the
  rest of an && chain into a fresh command: `git commit` ran anyway (it found nothing to commit). Every
  publish-then-run sequence goes into a script file with `set -e`.
- #87 An outside model can end a headless run after its preamble (183 bytes) or be refused file access
  when two instances start together. Run them one at a time and check the byte count before relying on one.
- #88 "No pair lost" was true of one cell scheme and not of the other; "the larger part of the error" was
  a guess. Both caught by the checker. A comparative ("larger", "most") needs its two numbers beside it.

Do not redo: `sky` of calcs/dr4_wx_match.py; gates of step M (data/dr4_wx_match_gates.txt).

The fork, in plain terms: the read now stands on two samples and says no boost at 2 to 20 kAU to about
two per cent. What is left is not gravity but bookkeeping of the reference: why Paper 1's pairs look more
eccentric at 2-6 kAU, why the widest bin is low, why close pairs run a few per cent fast. First candidate
for the first: the missing-radial-velocity term (Paper 1's pairs are nearer, so the term is larger); its
loader already carries DR4 radial velocities for nearly all stars (keys *_rv4), so the check is cheap.

## 2026-12-22, afternoon -- the two releases side by side; Paper 1's residual; the notices

The author's word at 14:30 UTC: "Yeah go for all that. And papers likely should carry the notice". "All
that" was my proposal to read the EDR3 motions of the same pairs the way the DR4 ones were read.

What I should have known before proposing it: our own record of 12-10 (IDEA-INDEX, data/dr4_t3_rot_ratio.txt)
already says that Paper 1's ratio of medians does not fall when DR4 motions replace EDR3 ones on its own
pairs (1.060 and 1.047). So the plan (fourth addition, a205181) was reshaped before any look: both releases
on the WB5 pairs AND on Paper 1's own 14,070 pairs (a loader for them, calcs/dr4_wx_p1pairs.py), with a
ladder on simulated pairs that says what ratio a Newtonian sky gives, ingredient by ingredient.

Found (sixth addition 29e843f, corrected by the seventh f9db6a0):
- Paper 1's pairs: ratio 1.060 (EDR3, all) and 1.047 (DR4, all), 1.064 and 1.060 in quartiles 1-3. The
  pair-by-pair Newtonian reference gives 1.070 and 1.047. So no excess against THIS reference; but the
  Newtonian value itself runs from 1.02-1.03 (thermal) over 1.05-1.06 (index fitted on the angles) to
  1.06-1.09 (matched companions). The honest sentence: the residual does not establish an excess.
- Composition: the two geometric terms 0.023-0.025 (checked by switching them off, calcs/dr4_wx_e3_geom.py),
  the eccentricity index falling with separation 0.02-0.04, DR4 noise nil, EDR3 noise 0.008.
- WB5 pairs (large EDR3 errors): the ratio is 1.019 in DR4 and 1.097 in EDR3; read with formal EDR3 errors
  the pairs below 1e-10 m/s2 show 1.04 [0.99, 1.09], with the measured factor 1.00, in DR4 0.98.
- The caution: Paper 1's clean pairs read 1.06 [1.03, 1.10] at 2-6 kAU, the WB5 clean pairs 0.97 [0.95,
  0.99]. Same catalogue, same method. At 6-20 kAU both read 0.98-0.99. The morning's intervals do not
  hold a difference between samples of that size.

The notices (f9db6a0): Paper 1 header (long: 1,350 words), Papers 2, 3, F one each, README paragraph, 14
ledger rows. Three readers before placement, a fourth after; each round found a different false sentence.

Traps met (continuing the count):
- #78 I recommended a run whose premise our record had already answered. Grep IDEA-INDEX before
  RECOMMENDING a test to the author, not only before running one.
- #79 A reading fixed beforehand whose first clause compared two references on one sky ("formal minus
  measured"): the gates on simulated skies decided it before the sky did (+0.028 against a mark of 0.03).
  Count a reading on mocks before fixing it; if mocks alone decide it, it is not a reading of the sky.
- #80 Where the three-point step was fixed: wrong in three successive drafts (9G; then 9C; right: a cell
  of the 12-02 table, carried over by 9C on 12-19). A helper's inventory had it wrong and I copied it.
  Open DR4.md at the line before writing any sentence about what a signed table says.
- #81 An attribution read off a ladder ("0.025 are the geometric terms") without the run that switches
  the ingredient off. The run took 20 seconds. Make it before the sentence.
- #82 "These pairs failed the paper's precision cut": the list also moved the distance limit. Read the
  registration's Sample section before describing a sample in one clause.
- #83 `git checkout -- file` gives the working copy CRLF endings; my placing script asserts LF. Convert
  back first. And calcs/convert_p1_mnras.py writes the tex BEFORE its assertion fails: it left a changed
  tex behind (restored). It lacks three Greek letters since draft 0.22; the tex is at correction 25.
- #84 The intervals of the morning's read are resampling intervals of one sample; two samples of one
  catalogue differ by more. A bound from one sample needs a second sample before it is called a bound.

Do not redo: `sky` of calcs/dr4_wx_e3.py (either loader); the geometry check; the notices' gate runs
(scratch records gates_before, gates_after2). Suite 0818 fails on one 70-word sentence since before today.

The fork, in plain terms: the method reads wide against close pairs, so any difference in mass or distance
between a bin and the close pairs leaks into the answer (the reference is 4-12 per cent slow, by mass and
distance). Next step proposed to the author: take the close-pair anchor matched in mass and distance to
each bin, on both samples together (53,000 pairs). If the two samples then agree at 2-6 kAU, the read is
worth trusting bin by bin; if not, the reference needs its masses fixed first. Second thread: the index
that falls with separation against the published superthermal law; an oversized radial geometric term in
the reference would produce exactly that (0.014 in Paper 1's injection against 0.025 here).

## 2026-12-22, morning -- after WB5: the noise found, the pairs read against Newton, no boost

The author's word after WB5's LIMIT: "find the noise and move towards trying to read what is actually
there and maybe see if there IS an actual law there somewhere". Done in one morning as descriptive work
on the read pairs (DR4-OPEN-READ.md; plan public before every look; no letter, no cell).

The plot in four lines. (1) The noise was never the unknown: parallax differences within pairs say the
DR4 errors of clean pairs are the formal ones to about 10 per cent (1.05 to 1.21), and the formal
velocity error is 1 to 6 per cent of the orbital speed. The factor of 3 to 12 that WB1 to WB5 fitted was
an absorber. (2) What it absorbed follows disturbed stars: DR4's companion flag (pairs 1.2 times
faster), the ruwe stratum (fast tail 0.4, 0.5, 1.5, 4.4 per cent), the change of the relative motion
between EDR3 and DR4 (half of the least clean pairs beyond 3). Companions. (3) Read against a Newtonian
reference simulated pair by pair, with that measured noise and with eccentricities from the sky's own
angles, the clean wide pairs are not faster than the close ones: 0.97, 0.99, 0.90 at 2-6, 6-20, 20-50
kAU; 0.98 [0.94, 1.03] below 1e-10. The law predicts 1.05, 1.10, 1.08 and is outside in every bin; the
6-20 kAU bin allows about a fifth of its strength (six tenths at the most generous variant). (4) The
angles ask for a share of very eccentric orbits of 0.00 to 0.10, not WB5's 0.20; forcing 0.20 moves
the scale by +0.01 to +0.04 only.

What stays open, stated in the record: the reference is 4 to 11 per cent slow in absolute terms,
differently for near and far, light and heavy pairs (masses, or companions too close to see); the
widest bin reads 10 per cent low; the matched number fails its gate at an injected 1.20.

Traps met today.
- #72 A fitted noise factor where the noise is negligible measures something else. Compare the formal
  error with the signal BEFORE giving noise an axis: 0.013 km/s against orbital speeds of 0.2 to 2 km/s
  would have said on day one that a factor of 6 cannot be noise.
- #73 Testing a scale by moving the data between cells compares multinomial likelihoods of different
  partitions. Invalid; caught by an outside read before any run. A scale is read from quantiles against
  a simulation, with fixed cells or none.
- #74 "Companions only add velocity, so the reference without them is a ceiling" is wrong at the
  anchor: the catalogue's cut removes fast wide pairs but keeps fast close ones, so companions raise
  the anchor and LOWER every ratio. Print the anchor's own offset beside every ratio.
- #75 The difference of two nested releases is blind to the newer release's errors (variance ratio
  0.12): it measures the old release. The newer one needs its own check (parallax differences).
- #76 The catalogue cut acted on raw motions; the reference first applied it to corrected ones (the
  axis-turn term). Found by a code read placed BEFORE the one sky run, where it still could be fixed.
- #77 A pass mark I wrote that could not be met (a robust width within 0.05 under 10 per cent of
  5-sigma outliers: analytically 1.10). Compute the expected value of a self-test before fixing its mark.

What worked: three builders in parallel on new files with one loader contract; the plan's cold read
(twelve points, the companion logic among them); Codex twice (design attack, code read) in minutes;
the law's prediction computed from the tables BEFORE the sky's number was known.

Do not redo: the sky run of calcs/dr4_wx_read.py (one run, record data/dr4_wx_sky.txt); the archive
query (data/dr4_wx_pull_jobs.txt). Grok's paid balance is exhausted (402): tell the author.

## 2026-12-21, late night -- WB5, the plain test: registered, the wide pairs fetched and read: LIMIT

- The author's word after WB4's stop and the three outside reads: yes to a one-page plain test, with speed, the other
  models consulted where needed. Done in one evening with three builders (read side, data side, the guard), three
  outside reads of the design, two outside reads of the code and one cold read of the page.
- The rule as registered (PREREG-DR4-WB5.md, e46d11e; DR4.md 9G, 445c47d): in each of the four readings T, the wide
  pairs' own part S = T - T_close, and G = T with the wide bins' noise node free by two nodes; SUPPORT at T >= 10, S > 0,
  G >= 5 in all four, LIMIT with the signs turned; then the fit of the wide pairs. Cells +3 / -3; no +6.
- What must stay plain whenever this is told: the first form (T and S) failed one stress case that the earlier
  registrations had named and never run (Newton, wide pairs loud: SUPPORT in 61 of 200 mock skies). By the tree I had
  fixed before the counts, SUPPORT's cell was then 0. I declared one restoring attempt before its count: G, sized to
  the failing case. On fresh skies 64 -> 3 wrong letters, no right letter lost. Adopted. No further form.
- The chain, all on 2026-12-21 UTC: list check 22:43 (196 of 196), identity and gate 22:46, dry check, the fetch
  22:47 to 22:54 (16 archive jobs, 0 of 11,348 pairs lost), data step 22:55, the read 22:57: LIMIT, cell -3.
  T -81.1, -85.6, -91.9, -100.4; S -79.9 to -100.6; G -80.3 to -101.6; Newton fits the wide pairs (k 67, 176, 82, 194
  of 500). Public: 24d6ba7. Anomaly-real 35 -> 32; mechanism 8. The wide pairs are read.
- Open, and not to be told as more than it is: T is four to five times farther from zero than in Newtonian mock skies
  (medians near -20). The stress case with quiet wide pairs gave -117. The reading "the wide pairs are quieter than the
  close pairs predict" is mine and unchecked; the numbers beside the letter and a cold read come first. LIMIT is
  against the law at its full predicted strength; it says nothing by itself about a weaker or different effect.
- Traps: #66 a later gate never tried cheaply. The loud-pairs case stood in WB2 to WB4's error-rate gate and was never
  reached, because each test died at an earlier gate; a bootstrap-free pass of every later gate costs minutes and should
  come first. #67 a decision tree with a hole: I had named a remedy only for the companion cases; the failing case was a
  width case, and I had to add a branch after seeing it (declared before its own count, disclosed in the page).
  #68 the close pairs inside the statistic: three readers saw at once that T contains the close bin's own evidence.
  #69 five table-holding processes at once exhaust 93 GB; four, started one after another. #70 a writer that refuses
  an existing file turns a regeneration into a failure unless the old record is moved first. #71 a helper recomputing
  stored skies at 400 s per case when the stored values answered the question in one second.
- Do not redo: no step script of the WB5 chain is run again (s6 may be completed if interrupted). The
  programs calcs/dr4_wb5_* and the 196 listed files are frozen like those of WB1 to WB4.

## 2026-12-21, evening -- WB4 stops at its power gate by two mock skies; the author asks whether the tests are designed wrongly

- WB4, power mark 3: first run NEAR (f8def15), repeat STOP (03319a1). The repair of the morning did its work: mock skies
  stopped at the read 0.040 to 0.105 and 0.035 to 0.110 (line 0.20; WB3 had 0.115 to 0.290). What stops WB4 is the reach of
  SUPPORT in one case of four: 0.500 in the first run, 0.490 in the repeat, line 0.50. The other cases 0.580 to 0.625.
  WB4 contributes 0, nothing of it is rerun, the 11,348 wide pairs are unread, 35 and 8 unmoved.
- The same two records say the word is right in 0.92 to 0.99 of the mock skies and wrong in under 0.01. The engine
  separates the hypotheses; the letter rule stacked on it sits at its own power line.
- The author asked, while the repeat ran, whether the tests are designed wrongly and should be more direct, and for the
  opinion of the outside readers with the code in front of them. Three reads (kept outside the repository) agree: no
  arithmetic error in the statistic; the letter rule (threshold, sign in each clean stratum, bootstrap, agreement of the
  readings) and the stops at grid ends are over-built; the power gate rehearses another rule than the read (two readings
  and 100 resamples against four and 2,000), so its 0.50 line measures something else than the chance of a letter; the
  first fact of any report is that the close pairs need their catalogue errors multiplied by about 12 (the floor of about
  0.047 km/s per axis known since 12-17). All three: write one page with a plain rule before any fetch; do not lengthen
  another grid.
- A count on the stored mock skies of the first run (a helper's script, checked against 129 printed shares of the record
  before use; not yet public) says which clause costs what. It will be published with the plan of a plain test if the
  author wants one.
- Proposed to the author, waiting for his word: a one-page test on the same statistic and tables with a plain rule, the
  direct numbers printed beside. No fetch without his word.
- Traps: #62 a gate that rehearses another rule than the one it guards (the rehearsal's share is then a line on a proxy);
  #63 a clause whose cost was never counted before it was signed (count on stored mock skies what each clause removes,
  alone and in order, before a rule is registered); #64 a line at exactly the expected value of the quantity it judges
  (two runs of 200 at a true share near 0.50 fail about as often as they pass, whatever the design); #65 an axis slip in
  an older module found only by an outside read of the code (calcs/dr4_wb1_power_full.py, marg_q with keep_fpm: it sums
  the companion scale where its own comment says the spread; the path is called only inside that module, for the edge
  shares its own trial runs print, and by none of the four decision programs; logged here, the file is frozen and stays
  as it is).

## 2026-12-21, afternoon -- WB3 stops at its power gate; WB4 registered by 15:03 UTC, gate 1 passes

WB3's power mark 3 ended NEAR at 11:32 UTC and its repeat confirmed a STOP at 13:06 UTC (0e45381):
the hypotheses resolve, LIMIT is within reach, SUPPORT sits at its line in both runs (0.510, 0.520
in the weakest case), and the share of mock skies stopped at the read was 0.115 to 0.290 against a
line of 0.20. The clause was the top node 16.5 of the noise factor of the second-cleanest stratum,
next to which the real close pairs sit (best node 11.8, 0.17 to 0.19 on the end). Third grid in a
row whose end sat one node from the data (WB1, WB2, WB3).

Three outside reads, asked at once, chose the same route: lengthen that grid, one more registered
attempt, no line moved, at about 30 per cent to reach the read. WB4 is that: fourteen factor nodes
to 32.3, every seed base raised by 1e9, the two mock-sky gates in a fixed order. The tables were
repaired the fast way: a build of only the nodes 16.5, 23.1, 32.3 (twelve builds, 78 to 86 minutes
side by side), the node 16.5 equal to WB3's stored table with difference 0, then a join along the
factor axis (54 of 54 checks at each boost table). Trial before the freeze: the close pairs put
0.000 on the new end, and 0.030 to 0.105 of the mock skies stop at the read (on WB3's tables
0.120 to 0.275). Amendment 9F 1b51c87 (15:01 UTC), registration 31f407e (15:03), gate 1 PASS
60 of 60 (b7ae079, 15:07), power mark 3 started 15:08 UTC.

Traps met this afternoon:

#58 A gate left untrialled. Before WB3's freeze the trial with outside seeds exercised the error
rates only; the stop at the read, which power mark 3 counts, has a clause the edge rule lacks (the
noise factor), and gate 1's own record printed 0.186 on that end in plain sight. Rule: before a
freeze look at EVERY axis that ANY stop rule reads (end share under 0.05, best node at least two
nodes from the end) and trial EVERY gate with seeds outside its own.

#59 A recommendation before the code. I told the author a descriptive read could be made "this
evening" and took it back ten minutes later: the stop at the read takes its posterior from all
bins, the wide pairs included, so on the short grid the read itself could have stopped. Rule: read
in the code what a step uses before recommending it.

#60 A record landing in data/ while a rehearsal watches data/. My count of WB3's stops wrote its
record during the helper's chain rehearsal and failed its last step (37 of 38); rerun 38 of 38.
Rule: while a watching rehearsal runs, new records go elsewhere or the helper is told.

#61 Credit to the wrong record. A fresh read of the two drafts found no wrong number but seven
slips of wording, among them "the gate found" for what the later count found, and a share called
"the read's own rule" where the gate's record itself calls it a one-direction upper value.

Do not redo: no step script of run_1222 is run twice; every calcs/dr4_wb4_* file and the 175
listed files are frozen from 31f407e; nothing of WB1, WB2, WB3 is rerun.

The fork now: power mark 3 PASS -> the error rates (about seven hours; set the memory budget from
the measured parts), then the fetch, attended, with no restart pending. NEAR -> the one repeat.
STOP -> no fetch; the question to the author stands (a descriptive read with all cells 0, which
needs his YES, or close the line).

## 2026-12-21, morning -- WB3: the author's push, three outside reads, a registration by 10:07 UTC

The author at 04:15 UTC: "Please just please lets move closer to DR4 finally.. You are offiicially
moving past any worth. We are killing so much time. Discuss with other models". He was right about
the night: eight questions of a look before a route.

Route. Codex: read first, publish T, no letter until calibrated. Gemini: a small mock trial, then
read. Grok: gates first, repaired, on one slice. The code decided: pull, data side and read each
refuse to run without the gates, so read-first cost more program work than gates on one slice.
WB3 = WB2's order; eccentricity weight held at 0.20 (the node that took the whole close-pair
posterior); scale nodes 0.5 to 4.0, widths to 0.45; both H0 kept; lines 150 of 200 read, at most 5
wrong words, at most 2 wrong letters. Amendment 9E d68d0cf (10:04 UTC), registration 3f3cb7f
(10:07 UTC). The author has not signed it; each change was put to him with a veto before the fetch.

Checked before the freeze: identity with WB2's records (close-pair step 19 of 19; 25 skies of the
rates), regression 8 of 8, tables (67.4: 66 of 66; 73.0: 30 of 30), the edge rule on the real close
pairs at both H0 (no clause fires), Test 4 self-test, chain rehearsal 38 of 38, a trial of 152 mock
skies (13 stopped, 1 wrong word, 0 wrong letters; upward letter on 33 of 54 and 26 of 47 skies of
the law). Power mark 3 runs before the error rates: shorter, and the gate I know least.

A statement of mine corrected: "no wrong letter in 1,200 skies" (entry below) holds for the 377
skies read under the three registered truths; in the loud width truths one wrong letter each way
occurred before the second reading, none with it.

Traps:
#52 A route named to the author before the code scoping was back ("read first"): taken back forty
    minutes later. Scope, then name.
#53 A line removed where it should have been lowered: without the completion line the gate would
    pass with every sky stopped. A cold reader found it, not I.
#54 A rehearsal that drew its sky at another eccentricity weight than it fitted (0.15 against 0.20)
    stopped at the close-pair step; the same literal sat in Test 4. When an axis shrinks to one
    node, grep the dropped nodes' literals in every program.
#55 Two helpers, one contract: the builder of the 73.0 tables stored no node values, while the
    checker and the decision program required them. Found at the last check after a four-hour
    build; cheap only because the repair was a label (calcs/dr4_wb3_stamp730.py). A spec for a
    built file names its keys.
#56 A count that contains another: SUPPORT includes DETECTION in the letter counts; a draft of the
    page added them (37 for 33). Recount from the per-sky lines before quoting.
#57 A forecast counted from the briefing of a helper instead of the launch time in its log: forty
    minutes early, and told to the author as a clock time.

Don't redo: the look's eight questions; a rewiring for read-first; tables on the long grids for
weights other than 0.20 (four hours a set).

## 2026-12-21, night -- WB2 stops at gate 2, and the look that should have come first

WB2 stopped itself at 23:55 UTC at the error rates: the edge rule stopped a third of the mock
skies (118 / 130 / 129 of 200 read, line 160). No wrong letter in 1,200 skies; wrong words
2 / 0 / 1. The wide pairs are unread, 35 and 8 unmoved. The author has not answered since "keep
going"; I told him I would not start a third attempt on my own reading.

The look (plan and four dated additions, each public before its step; mock skies and the close
pairs only; DR4-WB2-RATES-LOOK.md):
- The stops sit on truths drawn at the end node 1.4 of the companion scale (167 of 267), where
  the real close pairs' best node also sat.
- The companion term is no formula slip (brute force over coded term 1.001 for circular orbits).
- On nine nodes to 4.0 the close pairs settle (1.0 to 2.0 hold four fifths, the end 0.02).
- A close-only trial reproduces the gate's 600 skies exactly and runs in minutes. On nine nodes
  150 / 161 / 162 go on to be read: the stops move to the second-width clause (0.10 on the top node).
- Four triggers of the rule: none reaches 180 under each truth. Under Newton a tenth of the truths
  are drawn on the top width node. Question 8 (widths 0.3 and 0.45 added) is building.

Trap fingerprints.
#47 Gate 1 passing at 0.43 to 0.49 on an end node, against a line of 0.5, implied the failure of
gate 2: truths drawn from that posterior land on the end node half the time, and a truth on an end
node stops six times in ten. The number was in my own registration and I still started nine hours
of gate. Before a long gate run its cheap part alone (the close-pair step: 600 skies in minutes).
#48 A share line on an end node cannot tell "at the end" from "past the end" when the node spacing
is about the posterior's width. Run the grid until the real posterior is near zero on the end,
plus a node; then the line can stay as it is.
#49 Lengthening one axis moved mass onto the neighbour: the share on the top second width rose
from 0.02-0.03 to 0.06-0.07 on the real pairs when the companion scale was freed. After any grid
change read every end share again.
#50 A count line set below the design's own rate: the word rule gives a wrong word about once in
100 by construction, the gate allowed 2 in 200, which a correct instrument fails 20 to 70 per
cent of the time over three truths. Compute the pass chance of every count line before signing.
#51 I told the author the close pairs "really do contain more fast outliers than the companion
model produces" before the outer cells were fitted: clean strata 0.0069 against 0.0070. Corrected
in the next message. Never characterise before the read (again).

What held up: plans before looks, the control arm (600 of 600), an independent recount, and three
outside models that all said: probe a subset before the long gate.

The fork in plain terms: a third registered attempt needs longer rulers on two axes (tables of
half a day) and a word line only the author can sign; or the registered test is parked.

## 2026-12-20, afternoon -- the look, the successor, and gate 1 passes where WB1 stopped

The author's answer to the stop was one line: keep going, ping me if it fails again, rerun if
worth it. So the day went: a plan for a descriptive look at the close pairs (committed alone),
the look, a successor registration WB2 on the same unread wide pairs, its amendment 9D, and at
14:33 UTC its close-pair step PASSED on the very pairs that stopped WB1 (share on the highest
second width 0.017 to 0.033 against the line 0.10; 132 of 132 checks). The wide pairs are still
unread. Error rates are running, then power mark 3, then the one fetch.

What the look found, in order of how wrong I had been. (1) The data side is sound. (2) The third
ruwe quartile of this list is not the third quartile of the sample the grids were set on: it runs
to ruwe 1.44 and holds real excess motion (2.3 per cent beyond 1.5 times the Newtonian scale
against 0.65 in the two cleaner quartiles, the same in EDR3). One companion fraction for all
strata cannot describe it. (3) The noise I had assumed was converted at equal km/s; the excess
scales with the formal error, so every assumed factor but the cleanest was rejected. (4) The two
cleanest quartiles sat on the top node of the eccentricity weight.

Trap fingerprints.
#42 A conversion carried at equal km/s when the thing scales with the formal error. Check the
unit of a nuisance on the new sample before fixing its grid.
#43 My first repair held the truths' noise at the close pairs' modal node. For the cleanest
stratum the posterior is flat from 0.9 to 8.4 under the 0.10 km/s second width: a mode of a flat
posterior is an arbitrary number. Draw, do not hold.
#44 Our own record had the warning (IDEA-INDEX row of 2026-12-16): the added velocity width read
free per separation bin fell with separation and vanished at a lower eccentricity weight. A width
fitted on close pairs need not be in the wide pairs. It became the width truths of the error
rates. I found it by grepping, late; grep first.
#45 A promised extra whose inputs do not exist. WB1 promised four further readings after the
letter; their 96 tables were never built and the queue program cannot build them. Found at the
rehearsal, minutes before freezing. Before a registration is frozen, every step it names must
have run once at toy size or be dropped in the text.
#46 A wrapper that inherits a default argument bound at import (the attempt counter of the pull
pointed at WB1's job record: the limit of two attempts would never have counted). Read the
defaults of every function a wrapper calls.

What held up: the cold read and the claims read before freezing (19 corrections in two texts),
three outside models asked blind before the design (all three: two cleanest quartiles carry the
test, the four-strata sign as a veto does harm), the rehearsal of the whole chain on the final
programs (38 of 38), and one last check of a quoted range against its file (0.74 to 0.79 was
0.75 to 0.78).

What I changed in what he signed, each told to him plainly: T_4 is printed and no longer a clause
of a letter; every nuisance of a mock sky is drawn from the close-pair fit; the four further
readings are not made. The cells are untouched.

Do not: edit, checkout or stash any calcs/dr4_wb2_* file or a file of the hash list; press Ctrl+C
during the read (a caught failure prints the real sky's T); repeat anything once the fetch of
the wide pairs has created its first archive job.

## 2026-12-20, before dawn -- the test stopped itself, one step before the box

Error rates clean (0 wrong words in 600 skies). Mark 2 resolved after its repeat: the detection
letter out by a hair (0.518, then 0.486), the smaller letter and the limit in. The close pairs
came back complete. Then the close-pair step said STOP: in one half of the simulated populations
more than a tenth of the posterior (0.142) sits on the largest extra scatter the grid holds, and
beside it, not a clause of this step, the noise factor of the third clean stratum sits wholly on
its top node. The wide pairs were never pulled. Cell 0, nothing moves.

What I must not do now: look at the close-pair data "just to see", rerun with a wider grid, or
call it a data defect or a property of the sky. I do not know which it is. The guard did the job
we wrote it for on 12-13 (a nuisance at its bound is a grid edge in another dimension), and it
fired on the real sky after never firing on 600 mock ones. That difference is the finding.

Trap fingerprint #41, a lesson of design whatever the cause turns out to be: the noise setting
and the grid around it were measured on the 14,070 pairs already read, and then fixed for a list
chosen because it had NOT been read. A calibration sample and a test sample picked by different
rules can differ on the very axis calibrated, and this design had no way to see that before the
tables were built: the new list's close pairs were closed until the gates had passed. A next
registration can put a close-pairs-only calibration pull before the grid is fixed (the close
pairs carry no word on the law).

## 2026-12-19, night -- the first check says near

The 36 tables came out clean in 9 h 23 min. Power mark 2 on them says NEAR: the limit letter and
the smaller upward letter are within reach, the detection letter sits at 0.518 in its weakest
case, inside the band the rule calls near (0.45 to 0.55). The rule answers that with one repeat on
a second seed, and the first run is published before the repeat starts.

What I did not foresee is memory. The error-rate parts take 12.4 GB each (9.6 for the
eccentricity truths), mark 2 about 15, and everything else on the machine about 35 of the 100 GB
that can be committed; free commit fell to 2.7 GB. The budget numbers in the job lists were
right, the room for anything beside them was not. I weighed stopping the scheduler to interleave
the repeat and counted the gain at under an hour and a half against a hand intervention in a
registered chain at night, so the repeat waits for the tail of the rate runs. Lesson: before a
chain of several jobs, measure one part's real memory and the machine's idle commit, and plan the
order from those, not from the declared budgets.

## 2026-12-19, noon -- signed

He signed at 11:25 UTC with "sign, go". The amendment and the registration went out as two
commits, the 63 files named by hash matched, the first pull (no motions) took 22 minutes and kept
38,727 of 38,772 pairs, and the 36 tables on the real errors started at 11:50.

One look made after the gate: the pull's note counts 678 rows without an error value, while the
gate lost a single pair for that reason. The 678 are neighbouring catalogue entries with a position
only; no star of a kept pair is among them. A count in a note is over the rows pulled, not over
the stars kept: check which before reading it as a loss.

The fork in plain terms: from here every step is a gate that passes or stops. A stop is reported
and nothing is rerun by hand.

## 2026-12-19, midday -- ready, and waiting for one word

The practice tables finished in the morning and the whole test ran on them at full size with the
programs that are now public. No wrong word and no stopped sky in any case; the downward letter
and the smaller upward letter are within reach; the large upward letter sits on its line
(0.495 in one run, 0.440 in the repeat, against 0.50). The rule's repeat was run as an exercise and
resolved as the rule had already determined: the upward letter in force is the smaller one.

The texts are final. Three outside models read the last two sentences added to the appendix and
each answered that the page can be signed. The author was asked for his word at 08:40 UTC. Until
it comes nothing is pulled.

Trap fingerprint #39: a default that names an old input. The pull program's default list was the
earlier one of 27,007 pairs, not the 38,772 of the test; nothing in the rehearsals showed it,
because they set the list themselves. It was found by having the run order written from the code,
command by command. Before a night run: the run order from the code, every command in a script
file, none typed from memory.

Trap fingerprint #40: I wrote a time ahead of the machine clock three times in one morning. Read
the clock in the same step that writes a time.

Smaller ones: a toy-size power check says nothing about power (the dress rehearsal printed STOP
where full size passes); a list of hashes is checked from the committed text, not from a working
copy; the machine idles at about 36 GB, so two schedulers side by side must stay under about 80.

What the two runs teach for the real tables: with 200 mock skies a reach near one half has a
spread of about 0.035, and a single case moved by 0.10 between the runs. A verdict NEAR on the
large letter is likely there too; the timeline counts one or two repeats.

Do not redo: nothing further is read from the practice tables.

The fork in plain terms: he signs, and the steps of the state file run in order; or he asks for a
change, and then any changed sentence goes to the three outside readers again before it is signed.

## 2026-12-18, late evening -- the procedure set the date, so the procedure was cut

The author asked for a faster road and for the opinion of the other models. I put one neutral page
to all three. The answer was the same from each: the procedure, not the data, was setting the date.
They agreed on what to cut and on what to keep, and all three named a model that is wrong for both
hypotheses as the largest risk. That is why the word that can say "like neither" stays.

What was cut: six deciding readings to two (the other four reported afterwards); the rehearsal of
every rule on mock tables before every step; the rule for switching the second reading off; and
804 lines of registration to one page with an appendix. The checks stay, as gates on the real
tables before the wide pairs are pulled. How the bootstrap line is applied is written into the page,
so his signature decides it.

The first outside read of the short page found what shortening does: definitions drop out. The
frozen program must then be named as the definition, by its hash, and the rules for mock skies that
carry fewer values than the real sky had to be written out in full.

Trap fingerprint #38: I edited a file that a running queue imports; the next table refused its gate
and the queue stopped for about three hours. Before any edit under calcs/ while a queue lives, grep
the queue's imports; prepare edits in a copy outside calcs/ and install them after the queue ends.

Do not redo: rehearsing a registration's rules on mock tables before every step; register the checks
as gates on the real tables instead.

The fork in plain terms: set k finishes in the morning, the hashes go into the page, and the author
signs it or not.

## 2026-12-18, evening -- the design would have stopped itself

The full-size rehearsal of the decision program ran through the afternoon. The parts that guard
against a wrong answer held: no wrong word in 600 skies, no wrong letter in the skies outside the
model, and later none in a second set of thirteen such truths either. The part that decides
whether the test can say anything did not. At power mark 3, under the bootstrap line as signed,
the detection letter is 0.000, the smaller upward letter 0.230 to 0.455, and the stop at the read
fires in up to 0.400 of the law skies. By its own rules the test would stop before reading the
wide pairs. I had put 0.75 on the smaller upward letter being within reach. It was not.

The diagnosis came from the stored results, without a new run. The stop is one axis: the companion
motion scale sits one node below the top of its grid, the close pairs cannot tell the two nodes
apart, and the reference skies drawn from that posterior land on the end. The upward letter is
lost at the bootstrap: the word and the threshold must hold in 95 of 100 resamples, and only 0.180
to 0.445 of the law skies manage that. The grid gets two more nodes and a new table set is built
tonight. How the bootstrap line is applied is the author's line, not mine: I asked him A, B or C
and implement nothing before his letter.

Traps of 2026-12-18 (evening):
- the reach was never computed with the bootstrap rule inside until the last day: a signed
  robustness rule belongs in the first forecast;
- a grid end one node from the truth is a grid edge (the companion motion scale), found only at
  full size;
- stress truths that sit on a grid end get stopped and test nothing ((k), (l), (m) today);
- a date promised before the full-size rehearsal is not a date.

Do not redo: the trials on the forecast tables with the old rules.

The fork in plain terms: his letter. A, and the test does not run on these pairs; B or C, and the
new tables and rules are rehearsed again before anything is signed.

## 2026-12-18, morning -- the long read is in, and the trials that decide the switches run

The 108 forecast fits ended at 07:48 UTC, all clean, and the read that had been fixed yesterday
evening ran through its gate at the first attempt: 581 of 581 checks. Under the noise "as DR4"
the two hypotheses separate (o 0.004 to 0.034), the limit letter is reached (0.998 to 1.000) and
the detection letter at 25 units is not (0.312 to 0.514); with T at least 10 it would be (0.636
to 0.798). Four of my nine statements failed, among them the edge rule, which fires in about half
of the Newtonian skies at the true noise. Test 4's rates came out beside it; it moves no cell.

The third outside read of the registration text came back from all three readers. The point that
mattered most was mine: I had let the reference skies after the close-pair step draw their noise
from a posterior that does not constrain it. An outside reader found it from the text alone; no
rehearsal had covered the real grid. The skies now take the noise "as DR4". Other rulings: a
crashed step resumes only by an explicit flag with hashes checked; nothing changes after pull A;
a side reading at a wider companion margin becomes binding by a rule fixed before the trial; error
rates on 200 mock skies per truth, pass line 2 of 200.

The decision program and Test 4 are committed but not frozen. A usage limit stopped me for two
hours with the machine idle; since 10:52 UTC the full-size trials run, twelve processes until
about 17:00 UTC, and no file under calcs/ may be touched while they do.

Traps of 2026-12-18 (morning):
- a rule of mine drew noise from a posterior that does not constrain it; no rehearsal covered it;
- every new resume path needed several reads (a doubled record after a failed write, a moment
  without a lock record, a damaged record used as a licence, outputs not flushed before their final
  names); the rule that survived: write nothing until complete, never rename or delete,
  compare bytes;
- my estimate of the time ran half an hour ahead of the machine clock, twice: read the clock first;
- a quoted heredoc of prose failed on an odd number of apostrophes: prose goes through the
  Write tool;
- a usage limit left the machine idle for two hours: queue the next run before a long wait.

Do not redo: the fixed read of the full configuration; the three outside reads of this text version.

The fork in plain terms: tonight's trials set the two switches and say whether the registration can
be signed as it stands.

## 2026-12-17, afternoon and evening -- the forecasts say which list, and the read of the long run is fixed

The afternoon began with the noise. The fits of the 14,070 pairs already read in DR4 show its
formal errors about three times smaller and the fitted noise the same floor, about 0.047 km/s.
DR4 buys pairs, not precision. My first forecast let the noise scale with the formal error, so the
law's assumed noise was 1.7 to 4.7 times too quiet: kinder to the law than the sky will be.

So a third setting, "as DR4", by a rule fixed before it was computed, on both lists. The first
list (27,007 pairs) still reaches only the limit letter (detection 0.131 to 0.344); the wider list
(38,772 pairs, to 250 pc) reaches both (limit 0.950 to 0.976, detection 0.664 to 0.908). I had
said, at 0.75, that the wider list would not reach detection. Wrong; the other four came.

A fault of mine on record: a helper working from my brief edited the wrapper and the queue script
while the wider list's queue was still starting runs, and my brief had not forbidden it. Two fits
loaded the edit (inputs shown equal); the queue script ended in a syntax error after its last
fit. Rule since: no script a running queue uses is edited, and every brief that touches run code
names the running queue and says so.

Then the read of the long run (108 fits, about 17 hours) was fixed before any table is opened.
G1: do the two hypotheses separate at every corner. G2: does a mock sky that must give the same
word in all six of its reads reach a letter in at least half the cases. A share near a mark (0.45
to 0.55, or o 0.08 to 0.12) is repeated with a second seed, UNDECIDED if the word changes. Codex
attacked the text: nine points, seven taken, among them that rule, an edge trial with truths at
each edge, and a plain sentence that the mock skies come from the model that reads them. A cold
reader who wrote neither text nor code then found six mismatches; two mattered: the gate sought
any failed-gates line in an append-only log, so it could never reopen, and two checks could not
fail, one compared an object with itself. All corrected before the commit. My statement:
detection NOT REACHED under six reads, 0.55.

Waiting for him: the five decisions of the decision sheet, the sample among them. Tomorrow: the
queue ends near 06:30 UTC; the read (the run script in the session scratchpad, 2 to 3 hours); its
record; the final registration text; three outside readers; his signature.

Traps of 2026-12-17 (afternoon):
- a forecast whose assumed noise scales with the formal error is optimistic when a floor dominates;
- a gate on an append-only log that looks for "ever failed" can never reopen;
- a check that compares a thing with itself cannot fail;
- bash reads a running script by byte offset, so an edit mid-run changes what runs next;
- free disk falls as the page file grows under load: check it against what a queue must write.

Do not redo: the reduced forecasts on both lists in three settings are read and recorded; no table
of the 108 fits is opened except by the committed reader through its gate.

## 2026-12-17, morning -- the first calibrated answer

He said go, and move toward DR4. With the prediction now written down, and a corrected model
that separates Newton from the Cadoni-Tuveri law at its predicted strength with no overlap, I
turned the question into two hypotheses: Newton, or the law exactly as it predicts. I fixed the
lines only after trying the machinery on the old tables, and I wrote into the plan that the read
is not blind.

The real sky came out LIKE NEWTON for the occupation law at the node 0.9: none of 500 skies
carrying the law, in either direction, gives a value as low as the sky's, and a Newtonian sky
gives one at least as high in 0.19 and 0.06 of cases. The simple law is UNDECIDED at 0.9 (0.17
and 0.04) and LIKE NEWTON at 0.8.

What that is: the first calibrated statement this program has made about the law between two
stars, and it goes against the hypothesis we work under, on data that are not blind and at a
weight still to be confirmed by stage 4QM. I told him plainly, and I kept dark matter's point on
the board. What it is not: a move of 35 or 8, a statement about small boosts (0.5 and below are
not resolved), or about a trajectory form of the law. Next, the registered test on unread DR4
pairs asks the same question blind.

## 2026-12-17, night -- the stopwatch

He said do it all, and asked me to lean on Opus and the outside models. I did, and the night went
somewhere I had not planned.

The Paper 1 change went through three readers first. Two of them objected to my title, "the
limits of", so it became "a forward-model test". The rewrite stays his.

Then a look I had planned at an uneven distance curve. A helper followed it into the kernel and
found that every model orbit is read after a count of Newtonian periods. Under a boost the orbit
turns faster, so a moving interval of phase is sampled twice. I read the two lines myself, an
outside model checked the argument, and a test on the kernel's own output matched the prediction
for every orbit.

Four corrected fits came out SMOOTH: the distance from the Newtonian model grows as the square of
the amplitude, as a force linear in it must make it. The flaw sat in the integrator since the
summer, and 66 scripts name it. What it does to any result is not known yet. The first corrected
read of the real sky is printed, but by my own plan it is not to be characterised until it is
calibrated, and I hold to that.

Lessons. An uneven likelihood curve that does not average down over independent populations is a
property of the model, not noise, and it was visible for weeks. A control clause tried on old
data before it was committed held this time. Twice I wrote a plan heading with a clock a few
minutes ahead of the commit: stamp with the machine's clock.

## 2026-12-16, late -- the readers caught my step, and then my own clause

He asked whether we are simply not sure, and whether we stay with Cadoni and Tuveri's law until
DR4. I first misread "C&D" as two steps of my design note; he corrected me. Yes on both. The
three outside models, told to say first if the plan is a mistake, all said keep the law and keep
the plan, and each asked that the physical prediction for wide pairs near the Sun be written
down before the statistical test is registered: a velocity 10 to 21 per cent above Newton in
the field form (I recomputed the arithmetic).

The same three called my last step in stage 4QI unsound: from two model sizes I had concluded
that the limit sits in the data. I withdrew it within the hour, with an error of fact one of
them found. Then the check all three proposed. Its numbers point the same way as the conclusion
I withdrew (0.3 at one and a half standard deviations with nuisances free), but an outside
reader of my draft outcome showed that my own validation clause, taken at its word, fails. The
word is NOT MEASURED: the second control of the day that I set without trying it.

Also: what I told him in the afternoon was too kind to the law. Below 0.4 the pairs say nothing,
but at full strength the occupation law sits 9 units below zero with six populations, on an
uneven curve and under our bar of 10: a lean against.

Lessons: a conclusion can be right and its inference still has to go; try a control clause on
stand-ins before committing the plan; my brief to the outside readers described the two
families wrongly (they are two laws, not two companion rules).

## 2026-12-16 -- the floor was a model input, and the limit went with it

He said go, and asked me to be the orchestrator: Opus helpers for the files, Grok, Gemini and
now Codex for ideas. I started the day looking for where a "noise floor" of 0.10 km/s lives.
I ended it with the central negative result of Paper 1 withdrawn in a notice.

The stored tables answered the first question in minutes: the floor falls with separation, a
sixth of the circular speed, and comes from pairs near and above the circular speed. The same
pairs in EDR3 and DR4 said it is not measurement error: they differ by 0.02 km/s beyond the
formal errors. That comparison is the first noise number of this program that does not pass
through a model, and three outside models had each named it as the first test.

Then the thing I had not seen for two days. Codex and Gemini, asked blind, both pointed at one
line of our own Table 2: the stratified fits give 0.30 of the orbits an eccentricity of 0.95 to
0.995, "a convention whose effect on the limit has not been measured". I ran it at 0.10. The fit
improved by 89 units, the floor vanished in every bin, and zero amplitude fell from 0.99 of the
posterior to 0.21. I told him at once and told him why it was not a signal. The scan put the
preferred weight at 0.15 and the old convention 117 units below it.

What kept me honest was a table I had almost not looked at: Newtonian synthetic skies read with
a model population other than the one they were drawn from. Read with their own tables they sit
on zero with 0.99. Read across, the median is 0.08. Every mock test this program ever ran with
own tables was too kind to us. At the preferred weight the real sky is an ordinary Newtonian sky
by that yardstick, and it is an ordinary sky with an amplitude of 0.3 too. Nothing is resolved.

So Paper 1 has no gravity limit, and no amplitude. The full-sample numbers, the ratio of medians
and the census use another eccentricity law and stand as they were. I put a notice on the paper
and left the title and the rewrite to him: a title is not mine to change.

Mistakes of the day. I named reference tables that did not exist, in a plan; the helper caught
it before the run. I wrote a sentence about noise into the notice that was not true of the
full-sample fits; the helper caught that too. A helper deleted the whole scratch folder when it
cleaned up, with two outside reads in flight; nothing in the repository was lost, and the brief
for every helper now says which folder is theirs. I quoted eight helper runs in the morning and
used more than twenty.

Do not redo: stages 4QG and 4QH. Lessons: a fixed convention is a nuisance at a bound of zero
width; judge a posterior only against skies read across populations; ask the outside models
blind before spending GPU on my own idea; run fits side by side, they use one core each.

## 2026-12-15 (night) -- "Go for it": the depth term, and a hypothesis of mine that did not hold

He said go for the depth term and for both noise knobs open together. The plan went out first.

Both knobs open, and the small boost of the afternoon is gone: zero has 0.99 of the posterior in
both families, the exclusion of half strength is 29.5 and 19.0. The 0.2 had appeared because the
grid let only one of two noise knobs grow, and the fit pushed everything through it. What the
clean strata ask for, in plain units, is a floor of about 0.10 km/s on every pair, seven times
the formal error. I do not know what it is. The DR4 velocities asked for something of the same
order last week (a factor of 15 on errors of 0.0043 km/s, about 0.06 km/s) with errors three times
smaller, so it does not look like Gaia's formal error being wrong by a fixed factor.

The depth term went into the model without a free parameter, drawn with each orbit. I had told
him in the afternoon that I supposed its missing scatter was being taken as noise plus a little
amplitude. It is not: with the term in, one family asks for more noise and gives 0.2 a fifth of
the posterior, the other stays on zero and asks for a little less. I had written 0.15 for
"explains" before the run and still talked about it as my hypothesis. It failed. Good to know
before a DR4 model is frozen.

A mark of mine was wrong again, this time a number. The size check of the term used 1.008 from
the paper as "the effect"; the output it comes from gives 0.9960 with the term off, so the effect
is 0.0120. The helper stopped at the failed check and would not start the next run, which was
right. I kept the check on record as failed, wrote down why before running on, and put it to
him. Rule for me: a mark that quotes an earlier number is read from that number's output file on
the day the mark is written, not from the paper.

The helper for the model term ran on the top model, the four others of the day on Opus. Reading
nine code fragments myself was the right amount; the checks that were exact (bit identity,
0.5777 against 0.5774, four digits of geometry) carried the trust.

Do not redo: stage 4QG runs R0 to R3. Open for the paper: realization 101 and the others on the
open noise grid (71 minutes a cell), and where the floor lives (close or wide pairs; a read of
the stored tables, no GPU). Then the one edit. Then DR4.

## 2026-12-15 -- "have you checked with other models?", and what four checks did to the limit

He asked three things in the morning: whether Grok and Gemini had read the edition (they had not),
whether we can use Opus-class helpers now that he pays for the time, and whether we pre-sign and
go for DR4. The first was a gap of mine: every reader of the edition had been a Claude helper.

The outside reads took fifteen minutes and found what the inside reads had not. Both derived our
three geometric terms with our signs. Both said the paper's "upper limit" leans on the assumed
range of hidden companions and that the method had never been shown a planted signal. Gemini
added the projection that kills the depth term, and an objection about the quality cut.

Then stage 4QF, with his go ("run it"), plan public before every run. The exclusion of half the
galactic strength held in everything: six realizations, synthetic skies, four grid ends lifted.
"The clean strata prefer zero" did not. It was resting on the noise grid ending at 3.0. Open the
noise factor and one family prefers 0.2, and the noise factor runs to the new end as well. Open
the other noise knob instead and the amplitude stays on zero. Three of four nuisance ends were
hiding a preference. My own rule about a nuisance at its bound has been in memory since the 13th
and I had not applied it to the fits the limit rests on.

Gemini's objection was wrong in its consequence and right in its premise: the clean strata do
want half the template's companion wobble, and with it the exclusion grows.

What I think, and have not tested: the depth term adds scatter that grows with separation, the
model has no such term, and the fit takes it as noise plus a little amplitude. The DR4 velocities
of the same pairs showed the same shape last week (0.20 at the low companion rate with huge noise
factors). Putting the depth term in the model is the test, and both noise knobs have to be opened
together until they are bracketed. I asked him; no answer yet.

My lines again. Part A's HOLDS asked for two things and I named no line for one without the
other. Part D's RESOLVED had a clause that could be met with the posterior on the added nodes; I
fixed that one before the run, because the helper who built the reader pointed at it. Statements:
I gave the calibration at the low companion rate 0.40 and it held; I gave "no change under the
second width" 0.70 and it moved by 6 to 8.

Working mode since today: helpers on Opus, their numbers tied to committed values by identity
checks, the two outside models before I call a text checked. The day cost six Opus helper runs
and 11.8 hours of GPU.

Do not redo: stage 4QF parts A to D (affc320 and the commit after it). Trap of the day: a reader
that refuses to overwrite its output is right; set S4QF_OUT. And never edit a fit script while a
queue starts fresh processes of it: the extensions went through a wrapper for that reason.

## 2026-12-14 (night) -- "you can recompute it": Paper 1's corrected edition, and one sentence I checked

He said: recompute it, do whatever is needed, tell me beforehand if it takes over 12 hours. It took
about seven hours of GPU in three runs (the older-rule refits 4 h 07, the model side half an hour,
the stratified refit 2 h 29) and a long evening of helpers. In the middle he wrote that we were
eating through the limit. He was right, and I cut the plan: no pass for the naturalness of the
prose, no LaTeX copy. Both are held until before a Zenodo or journal version.

What the edition says. With the turn of the axes removed the ratio of medians is 1.060 where it
was 1.078, and the model covers a little more of it. The census of fast perpendicular pairs is
eight where it was nine, a third of its members changed, all three pairs beyond 20 kAU left, the
probability went from 0.03 to 0.06-0.07, and with the published frame rotation applied as well it
is seven and one. It was always a count of a handful of pairs near two cuts, and now the paper
says so. The fits moved inside their own scatter, except under the older rule, which lost its
classification. The limit stands: 12-31 units where the drafts printed 13-34.

What I found by checking one sentence. The drafter wrote "the present model, with which the fits
of the paper were made". An hour earlier I had given exactly that as my reason for a decision,
without checking it. The stratified fits, the ones the limit rests on, had been made the day
before the ceiling constant was corrected in October and were never run again. The December
identity runs reproduced them only with the old constant put back, and the log line that says so
is mine. I refitted them inside this edition. The reads moved by about one unit.

Trap fingerprint #37: an identity check that passes only with an old constant put back is a
finding about the stored output. It belongs in the plan of whatever quotes that output, on the
day it is seen, and not only in a gate file.

Twice more I described a result to him before it was read. The second time I wrote that the first
refitted cell differed by six units, more than October's estimate, "so the refit was needed". The
six was for single cells of the table; the reads moved by one, as October had said. I corrected it
in the next message. I can see why I did it: I had just spent his limit on a run and wanted it to
have been necessary. That is the moment to say nothing until the read is in.

The cold reader earned its place. About 300 printed values against the outputs, two off in the
last digit, and then the things no number check finds: the depth term is larger than the term we
removed at the separations of the census, and the paper had not printed its size; removing one
geometric term lowered the share at the top of the noise grid, so leftover geometry is a third
candidate for that demand beside instrument and astrophysics. That last one is a lead worth a
test some day (grep IDEA-INDEX.md first): does the demand fall further when the depth term is put
into the forward model?

Do not redo: stage 4QE's three parts (35005cd, 05cfe1c and the edition's commit); the switch-off
identities; the second derivation; the search of the history for outputs older than the constant.
Open, for him: the README headline (now "A raw excess remains"); the frame rotation as a
sensitivity and not part of the baseline; the injection fits at the old constant (about 2 GPU-h);
two more older-rule realizations (3.5 GPU-h); the held passes before any archived version; a
Zenodo home for the cell tables (2.7 GB); and every DR4 question of the road document, unchanged.

Small traps of the night: the figure script's pixel check reads the working tree (S4QE_REFGIT=1
takes the reference from HEAD); data/paper1_figs.txt must stay the record of draft 0.21, the
corrected provenance lives in data/stage4qe_figs_c20/; *.log is ignored by git (the queue log was
force-added); the figure run's reference/ and switch_off/ folders carry a temp path with the user
name and are not committed.

## 2026-12-14 (afternoon) -- the nine by radius, Paper 1's real size, and the road back to DR4

He said go on all three, asked whether thinking about the weight was the wrong move, and said
we should move closer to DR4. He was right about the weight. Stars are not weighed, they are
inferred from light, but to a quarter or so, not to a factor of five. The heavy disk was the
only knob the fit had for more pull in the inner part.

The count by radius: against disks of the same speed the inner halves of the nine lie 0.18 dex
high and the outer halves within 0.02. By the line, "the inner half only". I told him in an
interim note that heavy disks push the outer half too low in 8 of 9 and that this was the
clearest result of the day. The cold reader took both away: it is six of nine (in three the
heavy disk brings both halves into line), the line holds in 0.54 of resamplings, and part of
the pattern is how the nine were chosen: a disk asks when its inner part is short against its
outer. I corrected it to him. Third time today a fresh reader cut my text down; the habit of
sending every outcome to one before it is recorded is the right habit.

Paper 1. I had told him the paper prints 13 fast pairs. It does not. The inventory found 96
places that depend on the pair velocities, 51 with no corrected value, and 84 scripts each
with its own copy of the loader lines. "Fix the wrong number" is a recomputed edition. I did
not start it; I put the choice to him (one edition, or a notice now).

DR4. On the 14,070 pairs the signed plan is spent. The count says 27,026 pairs we have never
read would pass the precision cut on DR4-size errors, about as well measured as Paper 1's were
in EDR3. The question that decides whether a new sample can ever return a letter is the
companion ladder, and the mocks at 2, 4 and 8 times the pairs are running to answer it.

Traps of the day: an interim note is read too (do not call a result clear before its cold
read); the arXiv interface refuses for hours at a time (keep identifiers unconfirmed until it
answers); a JSON escape in the Write tool turns into the character itself; a helper's "8 of
9 negative" can hide two values at zero.

Don't redo: the count by radius; the thickness search (until the services answer); the
candidate counts. Open: the reach forecast's outcome; his answers on Paper 1 and on a new
sample. 35 and 8 do not move.

## 2026-12-14 (midday) -- "let's continue": five looks at the nine, and a rule about the papers

He asked whether the papers should be edited only when something is found. Yes, and it is
now the rule: checks go to the notes, small fixes wait on a held list. The morning's edit of
paper 2 was a correction of a wrong claim and stands; nothing was edited today.

Then the nine again. Five looks, each with a line set and pushed first.
The halo: in the published halo fits (Li et al. 2020) none of the nine takes a heavy disk;
the disks sit at the centre of their prior, which made the count close to given. What
carries a little weight is the comparison inside each paper: the nine are fitted better
than the other band disks by halos and worse by the acceleration relation. A point for the
halo, on these nine, with three of them fitted poorly by every halo too.
The kinematic remarks, graded blind: no sign that they single the askers out. But my line
could not have read otherwise (the others were at 12 of 14, so even 6 of 6 gave +0.14), and
the second paper's "remarks" were marks in a table read by column position. Too thin.
Star-forming gas: short of the extra mass 7.7 to 84 times; my line asked for ten in five
of six and found four. Undecided by the line, plain in substance.
Mass against the fourth power of the speed: at the catalogue's weights the nine sit where
the others sit, with heavy disks 0.22 dex above. "A shape and not mass" by the line; the
checker showed the margin is thin (0.61 of resamplings) because my reference disks are
faster than the nine. A lead.
And the old paper: Swaters et al. 2011 had the inner curves of such dwarfs following the
starlight at weights they called unlikely, and named cold gas laid out like the stars.

The checker earned its keep again. My first draft said the halo "fits these nine well" and
that the nine "hold the mass their speed asks for". Both were stronger than the outputs.

Traps of the day: a line on a difference of shares must be checked for the room it has
before it is set; a reference set must be matched on the table's control variable (speed)
before a line is set on it, as the object table's own rule says; a reader told to quote
verbatim will write locked names into a file (give it a script that masks other names);
calcs/index_add.py wants the verdict to start with one of its words; data/*.csv is ignored
by git (add -f); I drafted a script minutes before its plan was committed (said so).

Don't redo: the halo read (calcs/object_halo_read.py), the blind kinematic read with these
two sources, the star-formation count, the mass-against-speed count.
Open: the cause. Honest candidates left: the curves themselves (not tested by remarks),
a halo, or the law failing in the inner parts of these galaxies. A test that could tell
hidden disk mass from the rest: vertical measures (thickness, dispersion) where published.
1e5c7db. 35 and 8 do not move.

## 2026-12-14 (morning) -- "Do it all if possible": the thinning, the nine by name, and paper 2's correction 26

He said do all three, so I did them in the order that lets each feed the next.

The thinning first, because it was the one I had called a check on my own reading. I had
written that the held-back nine may simply lack the data to ask. Cut to five points, the
open half's ten still ask in 0.58 to 0.77 of the thinned curves. By the line I set
beforehand that is UNDECIDED (I wanted 0.60 in both), and I report it as that. In plain
terms fewer points explain a part of the gap between the halves, and not obviously all.

Then the nine by name. CO was looked for in five of them, always at the centre: three
limits, two small masses. For UGC 12732 the comparison can be made like for like, and the
limit is 10 to 26 times below what the fit asks for inside that beam. Two of the nine have
curves their own observers doubt (a warp, non-circular inner motions). No control was read,
so that is a list of suspects and no more.

Then the paper. The first draft of the corrected section said "a reversal is not
established", and the cold reader took it apart in one line: with the bound lifted the
bootstrap of the coefficient is -1.20 to -0.33, which excludes zero. So the reversal is
established if one grants disks 3.5 times the catalogue's; what I can honestly withdraw is
the reversal as a property of the galaxies. The section now says exactly that: a clearly
negative coefficient comes only together with disks 2.5 to 3.5 times the population value,
at the population value it is -0.05, and whether such disks are real these fits cannot say.
Lesson, again: "not established" needs its "under what" beside it.

The same reader found that the figure caption had said, in earlier drafts too, that the
bootstrap ran without the distance channel. It runs with it, and its ranges are clipped by its grid.
Corrected and said so. An independent recomputation, written by a helper who was not
allowed to read my scripts, returned every number inside tolerance. The full-sample fit is
not at a bound (1.14).

Traps of the day: the first sed with nested quotes did nothing and said nothing (use the
Edit tool); `ls` of the scratchpad costs thousands of tokens; a helper's draft is a draft
until someone who has not seen it has attacked it; README and the erratum inherit the
paper's wording and must be re-read after every rewrite of the paper's claim.

Don't redo: the thinning (calcs/object_thin.py); the CO and kinematics searches by name
(PAPER4-SEED.md, twelfth note); the recomputation (calcs/paper2_sec8_rederive.py).
Open: a control read of the kinematic remarks; halo fits of the nine; the 38 inside
sections 3 to 5; figure 5b's mixed units; the 70-word sentence in PREDICTIONS.md.
Paper 2 is draft 0.15 (6782c8e). 35 and 8 do not move.

## 2026-12-13 (night) -- the faster gas-rich galaxies one by one, and what is published

"Do it": the one-by-one look and the reading. The first thing I had to tell him is that
my offer was wrong in its count. Half of the nineteen sit in the locked half of his
object table, and a galaxy's own disk factor is a measure of that galaxy. So the look is
on the open half: twenty gas-dominated disks, ten of them in the middle band.

Nine of those ten ask for more than twice the catalogue's stars, each strongly, and they
still do when every galaxy may slide freely: it is the shape of the curve. The kind of
distance makes no difference inside the band, so his distance lean of the evening was the
speed band. No column of the table says what the nine share; 83 looks, none passes.

The second reader found what I had missed in the reading: the 2018 fits of every SPARC
galaxy, made with our own function and a tight prior on the stars, already carry the
demand for eight of the nine, in a table nobody discussed. I had written that those fits
"could not have shown it". They show it. I checked the rows in the TeX source, first-half
names only. So it is in the data, not in my code, and it is known in pieces.

The lock earned its keep twice. The counts I printed over both halves in the evening,
with a count for the first half, give the locked half by subtraction: one of nine. I did
not see that coming. And the split looked like a one-in-a-thousand deal until the
balance of plain properties showed why: the locked nine have a median of five points, the
open ten eighteen. They cannot ask. So "nine of ten" is the well-measured galaxies, and
the class count stays ten of nineteen.

Ordinary unseen mass: the nine need 0.3 to 3.4 times their gas mass placed like the
starlight. Surveys have molecular gas at a tenth to a quarter of the atomic gas. Three of
nine are within reach of that; six are not, though no survey covers such galaxies.

Slips. I announced a minute and the run took four seconds. I printed search output that
held a 2010 note on a locked galaxy and rows of a 1996 table; recorded in the outcome.
My first draft of the reading had four claims the reader cut back.

Do not redo: the own factor of first-half disks (both functions, both vertical widths);
the 83 looks; the balance of the band's halves. Never print a per-set count of a
per-galaxy measure over both halves again.

Open, his call: the wording of section 8; whether CO or bar data exist for the nine.

## 2026-12-13 (evening) -- his question about guessed distances, and the two missing runs

He read the midday report and asked the right question from memory: did we not find that
some galaxies have guessed data, "like their expansion rate", and could that be it? And had
we not gone as far as an uneven expansion? The record has it: September, 10S to 10Z, the
flow distances against the measured ones, and the direction on the sky.

The arithmetic says a wrong distance moves a galaxy as a whole and cannot make its inner
part heavier than its outer part. The run agrees: with every galaxy free to shift, the
gas-dominated class still asks for a disk 3.5 times the catalogue's. So not the distances,
by the mark. And yet his split shows a lean I did not expect: the demand is all in the 22
galaxies with flow distances (4.0, every draw above 1.5) and undetermined in the 16
measured ones (1.7, draws from 0.6 to 9.7). It does not pass its mark and it is tangled
with speed (the flow ones are the faster ones). I gave "differs by kind" 0.10 and would
now not dismiss it.

The two missing runs. With a disk factor for each galaxy a reversal is no longer
established in the class (both fits stay negative, both ranges of draws hold zero), and the
demand for heavy disks is uneven: 10 to 15 of the 19 faster ones, depending on the fit.
Speed or acceleration: undecided; where the two disk-dominated bands share accelerations
they are not told apart, and the middle one reads at our function.

The reader of the claims again: "no reversal" for two negative fits whose draws hold zero;
"15 of 19 among the 17" for counts from two separate fits; "the bands agree" for a
difference whose range still holds this morning's; "carried by" for a side that is
undetermined. Four over-readings caught before the commit.

So section 8 comes down to two unexplained things: why the faster gas-rich galaxies want
heavy stars, and why the slowest gas-rich dwarfs read negative whatever is done.

My slips. A backtick inside a double-quoted shell string ran mode A before the second
reader was back; stopped after two minutes with nothing written or seen. Never again a
backtick or a dollar sign in a quoted one-liner: write a script file. My ETA said 25 to 35
minutes and it took 37; the run with a factor for each galaxy was the long one (18 minutes).

Do not redo: the free vertical shift; the per-galaxy factor on the class at 0.1 and 0.3 dex;
the common window of the two disk-dominated bands.

Open: the 19 faster gas-dominated galaxies one by one; reading on mass that follows the
starlight in gas-rich galaxies. The wording of section 8 is the author's.

## 2026-12-13 (midday) -- the note on section 8 that became a finding

"Ok you're go for that": a note on what paper 2's section 8 should now say. I had sold it
as no compute. Reading the record first showed that it could not be written from the disk.
Three of yesterday's five band values sat at the edge of the grid, which is the very defect
section 8 confesses about its own first pass. The acceleration scale was free and traded
against the dial. And the section's premise, that stellar mass hardly matters in
gas-dominated galaxies, rested on a check withdrawn in October and never redone. So: a
plan (the ninth note), a script on the August engine with its likelihood checked against
the engine's to the last digit, nine minutes on fourteen processes; then two additions
written before they ran, eight and a half minutes.

What came out. The August fit of the gas-dominated class sits at the ceiling of the disk
factor, 2.5. Nobody looked: in August we opened the grid of the dial after it had fooled
us and never asked where the other fitted number was. With the catalogue's factor the
class reads c1 = -0.05, no reversal; with the ceiling lifted it goes to 3.5 and -0.84. The
class wants a disk two to five times the catalogue's, in 99% of the resamplings more than
1.5 times. At equal speed the kinds are not shown to differ. At the catalogue's factor the
coefficient climbs with speed in both (-0.85 and -0.45 slow, +0.32 and +0.48 in the middle,
+0.80 fast), but no step between bands passes the 5% line in both treatments of the disk
factor, so speed is a lead and not a result. The middle band at the catalogue's factor is
compatible with our function, and is fitted better with heavier disks. The slowest gas-rich
dwarfs keep a negative sign at every factor tried. The fast spirals read above our function
in every variant.

The second reader of the claims earned the fee again: I had written "ordered by speed in
both kinds" as a finding when it holds in one setting of four, quoted costs against the
capped fit beside costs against the open one, and called a non-detection "do not differ".

What I got wrong. Yesterday's "kind and speed both enter": the kind half rested on fits
whose acceleration scale had run to its bound. My forecast that the sign would survive the
disk factor (0.70). My ETA: I said six minutes and it took nine.

The trap, to keep: a fitted nuisance at its bound is a grid edge in another dimension.
Before a fitted value goes anywhere, print every fitted parameter beside it with a flag
when it touches a bound. The script now does.

Do not redo: the dial against one disk factor per set; the bands with the acceleration
scale free (the slow sets cannot be read that way).

Open, each with a plan of its own: a mass-to-light ratio free for each galaxy with a wide
prior on this class; speed against acceleration in one table; whether gas-rich dwarfs carry
mass laid out like their stars (read about molecular gas in dwarfs first). The author
decides what happens to section 8, the title and the abstract; the note for him is a
local file named in the NOW block.

## 2026-12-13 (morning) -- the near miss, followed to where the data stop

"Go for whatever needed." The near miss of last night (active disks sit lower at equal
speed) had a mundane reading, a mass-to-light ratio that is not 0.5 in active disks. I
was about to go looking for a new sample to test it. Two things came first and made that
unnecessary.

One: the level at equal speed is the distance from the Tully-Fisher line, and it falls
with luminosity by construction. So I asked on the first half whether the trend was only
that. It is not: the activity measure rises with luminosity only weakly (+0.23), which
would give -0.16, and -0.29 is left at equal speed and equal luminosity.

Two: the reading is not ours to discover. The z0MGS table we matched yesterday carries a
mass-to-light ratio for every galaxy, 0.2 to 0.5, lower in active ones. So the check was
a fit, 17 seconds: the published ratio takes away most of the trend on the first half
(-0.36 to -0.14) and makes the whole fit worse by 47. Random dealings of the same values
are far worse still. Then the natural extension, written down first: a weaker dependence.
The profile dips at about a third of the published strength (-14) and the opposite
direction is clearly worse, but random dealings at that strength do as well five times
in twenty. The data stop there: full strength rejected, a third of it not told from none.

What I take from it. The fixed 0.5 of our papers is not shown to be wrong and a0 does not
care (1.10 to 1.15). And the table has now given its first plain answer: inside a kind,
the odd ones share nothing that survives. The open differences are between kinds.

Do not redo: the published ratio against 0.5 with the August instrument; a hunt for a new
sample for candidate 2.

## 2026-12-12 (late) -- the hidden half speaks

"Go for all. What else would we do", said the author, and the two candidates went public
alone, before the test script existed. A second reader went through the script before
its single run and found the one thing that had never been exercised: the one-sided
reordering. It was run on the first half first (0.0034 and 0.0031, half the two-sided
values, sign right), and then once on the hidden half.

Isolation: -0.014 on 27 galaxies where the first half had -0.51. Gone. That is what 168
looks do, and it is exactly what the lock was built to catch; without it I would have
carried "neighbours switch the effect off" into the question of the pairs and clusters.

Activity: -0.329 on 50 galaxies where the first half had -0.363, one-sided p 0.0104
against a limit of 0.0083. Not confirmed, and reported so. It is the more interesting
failure: the hidden half repeats the trend at nearly the same strength and misses a mark
that is strict because six tests share it. The plain reading is mundane and close to
home: in galaxies busy forming stars the fixed 0.5 over-counts the stellar mass.

My forecasts were 0.11 and 0.20 for a pass. Both failed; the second by a hair.

Do not redo: either candidate on this table (each is tested once). Open and the author's:
a registered test of the activity trend on a sample not yet looked at, or a mass-to-light
ratio that follows colour in paper 2's fits.

## 2026-12-12 (night) -- the columns he named

The author's go for the second round: how active, how old, other bands, how isolated,
and the dwarfs' orbits. Rules public before any matching. Then the door was shut:
HyperLEDA answers only inside its institute now, and the CDS was down again. A change
of route went public before any further matching (NED for names and positions, the
corrected B magnitude from the z0MGS table itself, B-V dropped). NED resolved all 149.

Before looking I had the matching code read by a fresh pair of eyes: no bug, two small
departures from the letter, every column recomputed for ten objects. Then 52 looks.

Two things stand out on the first half, both in the level and both at equal speed. The
less isolated a disk, the lower it sits (tidal index -0.51, 26 galaxies; the field of
the surroundings agrees). That is the sign of an external field at work, which Chae and
colleagues report in this very sample, and equally the sign of halos cut back by tides:
field against tide, two columns we now hold side by side. And the more active a disk,
the lower it sits (W3 over W1, -0.36): most simply a mass-to-light ratio that is not
0.5 in active galaxies, which would touch our own papers' fixed choice.

The index earned its keep twice more: the field of the surroundings cannot be a
candidate, because July's fits used it on the whole sample (and an ordering claim
there was withdrawn), while the tidal indices were never read against the sky.

The dwarfs' need does not follow the pericentre, sixteen objects. The shape follows
nothing. No candidate committed: the choice is the author's, as promised.

Do not redo: HyperLEDA and SIMBAD queries (closed, down); the matching (cached).

## 2026-12-12 (evening) -- an index by idea, and the author's table

The author asked whether my index is good enough to stop us repeating work, and proposed
to put every object with every property in one table, see what the odd ones share, and
test that on the rest. The honest answer to the first was no: the record is complete and
ordered by date. Four near-repeats in two days, three of them caught by him or by luck.

So: IDEA-INDEX.md, 654 rows by what an idea is about, extracted by six passes over LOG,
the do-not-redo lists, PREDICTIONS, the seed file and TODO. A sample of 36 rows against
their sources: 34 faithful, one too strong, one wrong line, none contradicting. It paid
within the hour: the first look showed the shape of the residual rising with a galaxy's
size, and the index said September had been there (10Y: the inner depression is organized
by angular size, beam smearing). Rule from now on: grep the index before any new test and
add a row with every verdict (calcs/index_add.py).

His table: OBJECT-TABLE.md, plan public before the build. Two kinds never mixed (149 disks,
93 dwarfs), each halved by the digest of the name, the locked half's measures never
computed until candidates are public, six tests ever. The cold reader made the plan honest
in three places I had left soft: the lock is a rule and not a wall, the locked half leaks
if it is reused between rounds unless only the named statistics are printed, and my list
of what is already known was too short.

The first run then caught what neither of us had listed: a disk's level against its
luminosity at fixed speed is -0.73, and that is the Tully-Fisher scatter, built in.
Thirteen such pairs are now marked. What remains after the built-in and the known tangles
(metallicity vanishes at fixed luminosity): lower-quality disks sit lower, dwarfs near M31
need more at equal luminosity, both weak among 116 looks. The per-galaxy slope does not
show the gas-dominated anomaly, which says the anomaly lives in the joint fit.

Do not redo: the level against any ingredient of g_N. Next: the columns he actually named
(active, old, other bands, isolated), each catalogue with a dated addition before download.

## 2026-12-12 (afternoon) -- the gas: is it the noise?

The author wanted the gas lead tested, half-remembered that we had a gas hypothesis
before, and asked what the connection could be: the noisiness of gas, entropy? The
record first, and it paid again: paper 2's section 8 (the gas-dominated anomaly, open
since August) and P11 (memory). The two relatives point opposite ways: gas-dominated
disks show less than the equation, gas-free faint dwarfs more.

His noise has one form I can compute: the pressure of the gas weighed against the
Newtonian pull (boost in the response) instead of the whole pull (boost in the gravity).
On paper the term weighs 3 to 6 times more, and this morning that looked like the size of
the anomaly. Grok saw before the run what I had not: the heavy part has the shape of a
change of a0, which the instrument fits freely. The run agreed with Grok: with a0 free the
dial moves the wrong way and the fitted a0 moves instead; with a0 held it moves the right
way by 0.3 where 1.5 is needed. FAILS, as forecast after the objection. Gemini, blind, had
made my morning mistake too. Lesson: before trusting an amplification, ask which fitted
parameter can swallow it.

The cheap question nobody had asked in August: gas, or slowness? At equal slow speed the
10 disk-dominated galaxies sit at the upper edge and the 19 gas-dominated ones at the
lower; but the ten got there with an a0 a quarter of the usual one, and with a0 held they
read +0.46. Between 66 and 163 km/s the two kinds differ inside the noise, and the 45
fastest disk-dominated galaxies stand apart from the rest of their class. Kind and speed
both enter. That bears on section 8 and is the author's to decide; the bands were fitted
with the quick engine, not the paper's. The second computation found the free a0 before I
did; the network died under it, and two of its processes kept running and slowed my rerun.

The dwarfs: UNDECIDED, and nearly fixed in advance (the checker's point; seven of eight
were in yesterday's output). I first wrote that the morning's lead does not survive and
that the satellites stand out; the cold reader took both apart: 5 of 8 are at the equation
with the gas counted and 5 of 8 with the stars alone, and the isolated gas-free dwarfs
reach the satellites' line within their ranges. Eight objects with these errors cannot
tell. The lead still rests on Leo T.

Do not redo: pressure on either side of the boost with a constant sigma; the Local Group
count of gas-holding dwarfs. Next: isolated gas-free dwarfs with cleaned dispersions.

## 2026-12-12 (early morning) -- is it the expansion we do not understand?

The author's next step after the boundary flavor: maybe the expansion itself is what we
misread, and maybe something in plain sight ties it to the equation. I searched our own
record before thinking, yesterday's lesson, and it paid twice: the September
early-universe addendum and Alcock's paper were already ours.

What the arithmetic says. The stretch of space across a galaxy is a hundred-thousandth of
a0, so nothing local can do it; the c in a0 means the horizon. The Hubble sphere itself
sits at y = pi Omega_b, 0.15 to 0.49 through all of history if a0 follows the rate: the
expansion is inferred with Newton's law for a sphere in the regime where galaxies show a
factor of 2 to 3. The equation gives 2 to 3 there, the budget asks 6.4, and the equation
cannot make a uniform expansion. We have no tool for that side.

My own proposal of the morning, the horizon's temperature with its deceleration term, was
chosen independently by Gemini, and the data in hand like it least: Alcock's exponent is
4.2 errors away, the meter 1.9 to 2.8. The plain rate stays nearest. Dropped within the
hour.

The Local Group's edge: under radial infall the equation binds it too strongly (0.10 to
0.39 of the recipe is seen). Known since Shi 2011; the Milgromian answer is a past
passage of the two galaxies. A substance reads the edge as the sum of the two halos.

The thing to keep came from Gemini's first candidate, on numbers I printed yesterday and
under-read. Leo T, the faint isolated dwarf that kept its gas, sits near the equation with
the gas counted (1.76) and on the gas-free dwarfs' line without it (5.5 against 5.9). And
the luminosity where dwarfs begin to exceed the equation is a speed near 17 km/s, where
warm gas is no longer held. Yesterday I wrote that every variable tracks luminosity. Gas
is the one that can be compared at equal luminosity.

Checker: every digit, ten points; it made me add the cosmological constant to the infall.
One slip of mine in the last block (multiplied where it divides), caught by eye.

Do not redo: the three-property table; the radial infall. Next: a plan for gas-rich
against gas-free faint dwarfs, written before any table is opened.

## 2026-12-11 (toward midnight) -- a flavor of the expansion rate, by kind of object

The author did not let the clock go after the quenching times failed: is the local expansion
rate really out, and could the expansion rate come in flavors by kind of object? Both fair.
The quenching test had touched only one version. And there is one flavor that ordinary
physics hands over for free: an isolated bound object has a surface of its own where it
joins the expanding flow, and a satellite, a cluster or a pair inside a galaxy has none.

Its sharpest consequence needs no ages: dwarfs that are isolated today should sit at
today's value. Note public, table downloaded, run. Six of eleven do, which is undecided
and close to failing. Cetus sits at 0.98. Eridanus II needs 21.

The real finding is duller and more useful. The isolated dwarfs lie on the same line
against luminosity as the satellites. The isolated sample is simply the brighter one. So
my test could not tell the flavor from the plain luminosity trend, and I had not seen
that when I wrote it. Every variable tried tonight that tracks what the dwarfs need also
tracks how bright they are. That is the wall, and it is the one a common halo scale puts
there. A test of any reading of the clock has to compare dwarfs of EQUAL luminosity that
differ in the variable. For the boundary flavor that means faint isolated gas-free dwarfs
with good dispersions. There are almost none measured.

Checker: every digit, nine sentences. One of mine counted five gas-rich dwarfs where the
script's own split has three.

Do not redo: the isolated-dwarf count as written. Next time match in luminosity first.

## 2026-12-11 (late night) -- the lead meets real ages and fails; the author remembered our own prediction before I did

The author stopped me: we already had this. He was right. The clock I had used an hour
earlier as if it were a fresh thought is prediction P3 of our own ledger, a0(z) = cH(z)/2pi,
with a section of paper F and a literature note behind it. I had applied it without naming
it. Lesson: before calling a step new, grep PREDICTIONS.md.

He also gave a standing go for reading the literature. Two scouts, two fetch agents, and
one download of a paper's TeX source later:

The clock is older than us (Milgrom 2015 names a0 proportional to cH and works out what a
bound system does when a0 changes: it follows, it does not keep the old value). The age
order of the dwarfs was published in 2010 (Hernandez and others). A limit sits close to our
P3 at z = 2 (Milgrom 2017 on the Genzel curves, "all but exclude ~4a0"; we predict 2.97)
and our notes had filed that paper under the wrong author. Annotated and corrected, both
dated. The fossil reading itself was not found by the scouts.

Then the test I had written before looking anything up: the epochs the dwarfs need against
the published times by which nine tenths of their stars had formed. It fails. Two of seven
agree. Draco and Ursa Minor need 15 and 11 where their quenching epoch gives 2.8 and 2.2.
Draco and Sculptor quench together and need amounts a factor of seven apart. One pair of
galaxies with the same history and different needs is enough: the quenching epoch is not
the variable. Luminosity orders them at least as well.

Two slips of mine tonight, both caught by machinery and not by me: a check that failed on
a row count I had miscounted, and a commit whose message named a correction it did not
contain, because the script before it had stopped and the commit lines ran anyway. Chain
them with && next time.

Do not redo: the quenching-time test. Owed: the half-mass times when the archive is back.

## 2026-12-11 (night) -- the other slot of the equation

The author told me I had missed his point about Einstein: the odd measurement was taken as
true and the physics changed around it. Here the odd measurement is the missing mass itself.
Then the real question: if our equation keeps turning up, what does it hint at? And: use
other models.

The deduction took one line once I stopped looking for a variable outside the equation. It
has two slots, the object's own pull and the horizon's expansion rate. A loose cluster and a
dwarf share the first and the place. If the equation holds for both, they differ in the
second. The equation carries a clock, and the seed file's first addendum already said what
the clock implies: the effect was stronger early, and something froze out.

Computed after a public note: the a0* each dwarf would need, as an epoch z*. Undecided by
its marks (17 of 26 at epochs when stars existed; the faintest four to six ask for more).
The eight bright dwarfs come out at today (Fornax, Leo I, at a lower mass-to-light ratio),
z* 1.3 to 2.1 (Sculptor, Carina, Leo II) and 5 to 8 (Sextans, Ursa Minor, Draco). It looks
like a birth register. It is also the order of luminosity, it was not blind, and it dies
under the other convention for the host's pull. A lead.

What I will remember: Gemini, asked blind, put my two versions first and second in its own
words (gas as the coupling to the horizon, and the expansion rate at the boundary where an
object left the Hubble flow). Grok, asked to attack, rated everything low and then proposed
the same family itself (an added mass locked at the last dissipation). A third model found
that the only consistent thing to freeze is n, and that nobody can yet say which body holds
it. Three readers agreeing tells me what the form suggests. It does not tell me it is true.

Failed check, reported: my reference for a regression line was a rounded 16.9 where the
file says 16.95. The checker also caught Sculptor filed under the wrong age class from my
memory. Reading the sources is the next step, not more arithmetic.

Do not redo: host pull, pericentre, density in SPARC, the a0* map of the dwarfs.

## 2026-12-11 (late evening) -- thinness gets its test too, and the line between clusters and dwarfs is not a rule

The author took the surviving cousin of his idea seriously ("the thinness is important to
test for") and reminded me where the program started: the clue may sit in plain sight, in
how a quantity is measured, or in a term that keeps turning up. The quickest fair test was
already on disk. If a switch on mean density near 0.04 Msun/pc3 is a rule, it reaches galaxy
disks, and SPARC has places that dense at low acceleration. Note public first (71c1ee2),
then the script (calcs/seed_thinzone.py), then the outcome (709915b).

Result: the switch fails. Dense places at low acceleration show a median share of 0.91 of
the recipe (0.70 to 2.27; 47 points, 15 galaxies); the outskirts of galaxies that are dense
as objects show 1.01 (0.86 to 1.22; 404 points, 30 galaxies). The recipe holds in galaxies
whatever their density. So the 0.04 line describes two kinds of object and is not a rule.

Trap worth keeping: mean density is pull over size. Equal density and equal pull force equal
size, so no galaxy point is ever "like a cluster" in both; the test compares density at
different pulls, and a size switch stays untouched (Segue 1 is the one object against it).

Do not redo: the host-pull check, the pericentre door, the density switch in SPARC.

Where it stands: every structural variable tried (place, time, number of bodies, density)
fails to separate star systems from galaxies; what separates them is the kind. That favours
a substance or a birth story, and I said so to the author, whose instinct runs the other
way. My honest view: a substance explains the galaxies only afterwards, and it predicted
well elsewhere. The sameness in plain sight is the law holding in every galaxy and in no
star system. Next is reading, not
computing: galaxies born without a halo, and dwarfs of cluster size.

## 2026-12-11 (evening) -- the author's intuition gets its test, and it is the kind of object that decides

The author asked why galaxies would have the effect and star pairs none, and offered his
own reading: the universe helps what is stuck alone, and a pair inside a galaxy is
already gathered. I liked it. It gives the external field effect a reason, and one
factor of four to five would have explained both local nulls, the pairs and Saturn. He
said: do whatever is needed, I want to see if my intuition is failing me.

The test was sitting in two public tables. If the host's pull is what switches the effect
off, loose star clusters far out in the halo, where the Galaxy pulls with a tenth of a0,
must show it. They do not: 15 clusters that the standard recipe asks for 1.5 to 5.4
times their stellar mass hold 0.40 to 1.92 (share seen -0.15 +- 0.02). Dwarf galaxies at
the same distances hold tens to hundreds of times their stellar mass. Same host pull,
the same crossing times as the bright dwarfs, and eleven dwarfs with fewer stars than
the clusters still hold 54 to 1,011 times their stellar mass. So neither place, nor
time, nor the number of bodies separates them (for room the tables offer one object,
Segue 1). What separates them is what the object is. The last door for the idea, a
memory of the stronger pull at pericentre, closed as well: five clusters that never
come within 30 kpc of the centre show the same nothing.

One variable nearly does separate them, and it came from Gemini, not from my list of
seven: mean density. The loosest clusters and the densest dwarfs touch near 0.04
Msun/pc3. It is the surviving cousin of the author's idea: not where a thing is, but
how tightly it is already packed. Found after looking, so a lead.

That leaves birth history, a substance, or that switch. The tidal dwarf galaxies, galaxy material
without a halo of its own, speak for the substance in the newer analysis (Lelli et al.
2015: no missing mass, if they are in equilibrium) and for a law in the older one
(Bournaud et al. 2007, Gentile et al. 2007). None of this is new to astronomers. It is
new to our record, which had 35 and 8 signed without one line on outer-halo clusters.

Traps met: I wrote the one-dimensional external-field formula into a public addendum and
only then worked out its limit (nu_e(1 + K_e) against nu_e(1 + K_e/3) for the full
solution); a dated note before the run added the second form. I stamped two additions
with a guessed time, three minutes ahead of the clock both times. The cluster table's
mass-to-light ratios are not all dynamical (ten rows carry an assumed 1.80 with zero
error, and six sat among my calibrators until a fresh checker found them). The same
checker marked seven sentences of my outcome text that said more than the output: I had
written "nearer the Galaxy" where only the ratio to the recipe rises, and "touch" where
the two density ranges overlap.

Lesson. The wide pairs were never the only star-type test of the law. Forty years of
globular-cluster work is another, at host pulls the pairs cannot reach. Before designing
the next pair sample, read what the clusters already say. Don't redo: the host-pull
check; the one-dimensional formula.

## 2026-12-11 (midday) -- the author asks for the cleanest pairs, and the ratio comes apart in my hands

The author's hunch was the obvious one that I had been walking around: take the cleanest
stars, the ones we can be most sure have no further companion. I asked Gemini and Grok
how they would build such a sample before I fixed mine, pulled 34 columns of the
main table for all 28,142 stars, and wrote the ladder with thresholds "from common
practice". Then the ladder did the opposite of what a companion story wants. Removing the
labelled companions, the high-RUWE stars, the stars above the main sequence, the stars
whose proper motion changed between the releases: none of it lowers the wide-over-close
ratio, and three of those cuts raise it to 1.06. The orbit solutions' own proper motions
do not slow the flagged pairs down either. The removed pairs are faster, but as much or
more so at close separations as at wide ones, so taking them out does not lower a ratio.

One rung did lower it, to 1.00, and it was a mistake of mine that found it: I had put
the EDR3 threshold 0.1 on DR4's harmonic amplitude without looking at its scale, and in
DR4 that column has a median of 0.11, so the rung threw out three quarters of the
sample. Ranked properly at fixed magnitude the trend holds: 1.00, 1.07, 1.11 from the
most symmetric images to the least. That is a lead on companions a few tenths of an
arcsec away, found by accident, and it gets written down as that.

Then the split that carries most of it: pairs of two alike stars 1.18, the other two
thirds 0.96 and 1.03. Below 6 kAU the alike pairs are slow and move along the line
joining them (40 and 36 degrees), which is what the literature's eccentric twins would
do. I bet the whole 1.18 was that denominator and lost half the bet: the wide alike
pairs are also 12 to 17 percent fast, and I have no reading for it.

Traps met: gaia_source has no proper motion at all for acceleration solutions (I had
told the author it holds corrected motions for all 1,514 flagged stars); a column with
the same name in two releases is not the same quantity; the catalogue's nulls are 1e20
and pass every isfinite test; a pass mark of 1e-9 written without thinking about those
nulls failed at 3e-9 and stays failed.

Lesson. The model-free ratio I have been quoting as "the excess" is a mixture of
sub-populations that differ from each other by more than the excess. With 1,229 clean
wide pairs I can slice it three ways and no further. Cleaner is not available at this
size; larger is, because DR4's errors let the same cuts reach farther. That is a new
sample and a new registration, and it is the author's call. Don't redo: the ladder, the
bright-frame correction (real, slope 1.375, irrelevant to the ratio), the orbit-solution
swap.

## 2026-12-10 (midday) -- the queue ends, the grid converges, and the correction costs less than I kept betting

The queue ran through the night without a restart. With a node at 23.1 the noise
factor's posterior is inside the grid at last (largest top-node share 0.34), and nothing
else moved: amplitude at most 0.20. Three co-reads are quiet. The fourth, quartiles
formed from the EDR3 quality number, is not: 0.40 in the capped rows and almost no
pile-up of the factor. So the pile-up belongs to which pairs the DR4 quality number puts
into the third quartile.

Then everything again with the axis turn removed, from stored cell probabilities, in
minutes: five DR4 reads, the EDR3 co-read, the model-free ratio, and stage 4QD for the
fit numbers behind Paper 1. I wrote fifteen-plus statements before the runs and the
misses have one direction. I expected the correction to lower the DR4 ratio by one to
three points (it fell by half a point), to cost Paper 1's full-sample fit a third of its
gain (it cost nothing: 0.57 and 0.77 at +10.8 and +10.1), to push the strata's exclusion
of 0.5 further (two up, two down). The correction is real and the model-free EDR3 ratio
did drop from 1.078 to 1.060, but part of that drop was the luck of which pairs sat near
the median; the fits, which use the whole histogram, hardly notice. Lesson: a correction
that moves a median by two points is not thereby a correction that moves a likelihood.

Trap met: I named the identity cube a2id as "the cube behind Paper 1's numbers" in a
public addition without opening it. It is the August cube. The helper's script checked
identity before reading and printed NOT CHECKABLE instead of a number; the right cube
(a2c) was one dated addition away. A statement about what a file is gets checked in the
file, same as a statement about code.

The piece I like best today came from re-reading the signed plan, not from a new idea:
9A.5 had promised a split of the kinematics by companion label and nobody had made it.
Pairs where the release solved a companion are 20% faster than the rest at close
separations and 34 to 41% faster at wide ones. A companion's kick does not know the
separation of the wide pair, so in units of the orbital velocity it grows with
separation: the fingerprint of a boost, produced by ordinary stars. The flagged share
itself is flat with separation. Removing the flagged pairs lowers the whole-sample ratio
to 1.04 and leaves the clean quartiles at 1.06, because the clean quartiles hold few of
them. The remaining question is sharp now: companions the release could not solve, or
something else.

Not done, on purpose: the full-sample DR4 fits. The helper that prepared the launch
found the fitting script cannot take the registered noise grid; that is a code change
and two days of GPU, and the author should choose it. Don't redo: the co-reads, the
corrected rebuilds, 4QD on a2id (wrong cube; kept as run).

Next candidates: the release's own companion-corrected proper motions for the 1,514
flagged stars (a new pull; if the flagged pairs then fall in line, the mechanism is
shown on the stars themselves); geometry in the fit model; Paper 1's correction.

## 2026-12-09 (afternoon) -- two outside readers, and a coordinate term that was never removed

The author offered Gemini and Grok for hard problems. I sent the noise-factor puzzle to
both at once, Gemini without my guesses and Grok with them to attack. Both said the
quality cut selects mild perturbations and both asked for the split by separation. The
stored cell probabilities gave that split without a fit: the factor's run to the top in
the third quartile is worth 7 units of log-likelihood, and three quarters of it come from
293 wide pairs. My "factor 15 is a 5% smearing" was the median pair; at 6 to 50 kAU it is
20 to 30%. The median-for-the-distribution trap again, the one written in CLAUDE.md.

Gemini's side remark about the perspective velocity sent me to the loader. The
radial-velocity part is there since stage 4Q. The turn of the east and north axes
between the two stars is not: we subtract catalogue components that live in two
different frames. It is in the data with slope 1, both outside readers derived it
independently with the same signs, and removing it takes the EDR3 anchor ratio from 1.078
to 1.060. A third term (the two stars at different distances) cannot be removed at all.

Then I expected geometry to eat most of the remaining excess and wrote that down first.
It does not: the injection gives 1.010 against 1.060. Two of my three forecasts missed
again, in the direction that keeps the excess. What I take from the day: the same check
that costs the program a quarter of its headline also refused to let me explain the
rest away.

Don't redo: the corrected DR4 read needs no GPU (reader mode rebuild). Don't trust: any
old stage that prints a wide-pair statistic from pmra2 - pmra1 (76 scripts).

## 2026-12-09 (midday, later) -- the quartiles are not alike, and the "noise factor" is about a 5% smearing

A table with no model in it (calcs/dr4_t3_quart_comp.py), stated before it was run, two
statements hit and two missed. What I did not know an hour ago: the formal DR4 velocity
errors are 4 m/s per axis, 0.4% of a pair's orbital velocity scale. A factor of 15 on
that is 5% of the scale. So the dial that keeps running to the top is not swallowing big
noise; it is asking for a smearing of a few percent, and it can only matter where the
velocity distribution has sharp features: the slow end and the bound limit at 1.4142.

The third quartile is not a random quarter: closer pairs (median 0.76 kAU against 1.5 in
the first), 9.5% of pairs with a non-single-star label against 2.1%. The fourth has
28.6% with such a label and 7.6% of its pairs above the bound limit. DR4's quality number sorts well.

I have a candidate again (unseen companions that shift mass and add small offsets, not
the large kicks of the companion model). After this morning it stays a candidate until
a table says so.

## 2026-12-09 (midday) -- three of my statements missed at once: the noise factor is not standing in for companions

Round dy came back at 12:15 UTC. Amplitudes as before (at most 0.20), LIMIT on the data,
370 of 2,000. The edge rule fired a third time, 12 of 36, and my 0.75 on that was right.

Then I looked at which fits carry it, first in the reader's own lines. Clean picture: the
third quartile, with the companion fraction pinned at 0.10 (its factor follows the top of
the grid: 7.6, 11.7, 15.3) or at 0.20, and never at 0.35. From that I built a story: the
model is told there are few companions, so the factor has to stand in for them. I wrote
it into the spec addition as three statements with probabilities (0.7, 0.6, 0.65), made
them public, and read the stored tables at every companion fraction.

All three missed. The joint fit prefers the fraction 0.10 in all 12 table sets, by 45 in
lnZ over 0.20 and by 184 over 0.35. The third quartile alone also prefers 0.10, with a
factor of 15. The first quartile alone prefers no companions and a factor of 10. So the
fits want few companions AND a large factor: whatever the extra scatter is, it is not
shaped like the companion model. I had read "never at 0.35" as "0.35 is what the data
want"; it only meant that 0.35 leaves nothing for the factor to do, at a large cost in
likelihood. Trap: a dial that goes quiet at one setting says nothing about whether the
data like that setting. Check the likelihood of the setting, not the silence of the dial.

Good that the statements were public before the read; a story this tidy would otherwise
have gone into the summary.

By the rule I had fixed, the round with 23.1 follows the co-reads. Both run in one queue
since 12:25 UTC.

Forecasts before the co-reads are read. DT = 0, DR4 parallax, T = 5.49 yr: largest
amplitude per node unchanged within 0.10 (0.8 each). EDR3 quartile membership: the rule
fires in more than 12 of 36 configurations (0.65), because the pairs that DR4 sorts into
its fourth quartile get mixed back into the clean ones; largest amplitude above 0.20
(0.5). If that second one comes in, part of the EDR3 preference of 0.40 came from pairs
that DR4 marks as lower quality, which would be worth a paragraph. Round 23.1: fires
again (0.7); amplitude stays at or below 0.20 (0.85).

Don't redo: the table read (calcs/dr4_t3_read_fpm.py tables, seconds, no GPU). Next
useful thing that costs no GPU: say what the third DR4 quartile is made of (magnitude,
formal error, counterpart labels, EDR3 quartile), as description only.

## 2026-12-09 (morning) -- a Windows Update restart ate seven hours; the first extension changes nothing in the amplitudes and the noise factor keeps climbing

The machine restarted at 00:29 UTC for the December security update, 39 minutes into the
round with the node 16.5. The system log names the update service; there is no power-loss
entry. The GPU then stood idle until the author came back at 07:19. Nothing was damaged:
the interrupted round had written no file, and the round before it was complete. Both
queues run again since 07:20.

Round dx (grid ending at 11.8), read this morning: the 72 rows of the two capped
conventions reproduce the first pass to the last printed digit, which is the identity
check I had fixed for it. On the extended grid the largest amplitudes do not move (0.20,
0.10, 0.10), D0 goes down a little, X05 stays above 10. LIMIT on the data, 337 of 2,000
in the bootstrap. Both forecasts of last evening came in (amplitude stays: 0.8; the rule
fires again: 0.6).

The rule fires harder than before: 19 of 36 configurations with more than half of the
posterior on the new top node, up to 0.994. That is not a posterior that wants 11.8; it
wants whatever the top is. I give 0.75 that it fires at 16.5 too. If it does, the next
step is not a fourth round by reflex: first find which fits carry it. In the first pass
it was the third quality quartile. The amplitudes have now been the same under the capped
conventions and under two extended grids, so the description of the amplitude is already
robust against this dial; what is open is what the dial is absorbing.

Lesson for the queues: a restart leaves no trace in my logs except a missing "done" line,
and nobody restarts them. After any gap: logs and process list first.

## 2026-12-08 (evening) -- first pass of the fits: a small amplitude, LIMIT on the data but not in the resamples, and a noise grid that ends too early

The fits on the DR4 velocities finished at 19:12 UTC. The author had been told they could
have them deleted unread until about 19:15; nothing came, and the first output was opened
at 19:15:10.

First pass: the preferred amplitude is 0 to 0.2 in all 108 configurations (EDR3 on these
pairs went up to 0.4). Half strength is disfavoured by at least 11 units everywhere (EDR3:
6.8 at worst). Zero is disfavoured by at most 8.4. The reader's line is LIMIT. The
bootstrap keeps LIMIT in 352 of 2,000 resamples, where 1,900 are needed, and both mock sets
veto it. Three routes to "unnamed", which is what "this sample cannot settle it" looks like
in numbers. I had given LIMIT 0.10 and unnamed 0.80 for the reader's line. Missed: I took
the EDR3 line as the base rate, when errors 2.7 times smaller were always going to raise
X05.

Not final: in 14 of 36 extended-grid configurations more than half of the posterior of the
noise factor sits on the top node 8.4. The registration said what to do before any DR4
table was read: add a node 1.4 times higher. Round dx (11.8) runs; dy (16.5) follows by
itself if the rule fires again. The two capped conventions give nearly the same amplitudes
as the extended grid, so I give 0.8 that the largest extended-grid amplitude stays at or
below 0.20 after the extension, and 0.6 that the rule fires again at 11.8.

What I got wrong. I had queued the DT = 0 co-read straight behind the main fits on the
same grid; the edge rule made that grid provisional, so I stopped it after five minutes,
before it wrote a file. My handoff note said the table texts "must say DR4 velocities";
there is no such line, only the absence of the stand-in line. And the summary script's
filter dropped the EDGE RULE line: I found the rule by listing the reader's own lines. A
summary script is a reader too and needs one check against the raw file.

Do not redo: first pass, score, spec addition, configs dx and dy, the comparison script.
Running: queue_x (dx, maybe dy) and the helper on the two builder switches. Next: the
comparison with its identity check, commit, then the co-reads on the last grid.

## 2026-12-08 (afternoon) -- the gates veto all three letters, pull B is made, and the first DR4 number is 1.062

The tables on the real DR4 errors finished in 4.6 h. Both mock sets veto DETECTION, NULL
and LIMIT on reach, as the rehearsal said they would; no false letter anywhere. Gate
outcomes and a forecast with probabilities went public at 14:57:30 UTC, the first job of
pull B was created at 14:58:08 UTC. Thirty-eight seconds is a thin margin but it is the
order the addition fixed, and it is in the job record.

First DR4 number, model-free and descriptive: wide pairs move 1.062 times faster than
close ones in the median (68% interval 1.039 to 1.094), against 1.086 on EDR3 for the
same pairs. On the pairs without a duplicate-flagged further row it is 1.078. So the
excess is still there in the new proper motions, smaller by about a quarter, and the
741 pairs my matching rule tripped over are the ones that pull it down. I gave 0.85 that
the two samples would agree within 0.01; they differ by 0.016. Noted as a miss.

What I got wrong: I wrote a pass mark ("the first printed pair count is 14,070") from a
helper's sentence without opening the script. stage4q applies its own cut on the
velocity error, and with DR4 errors 69 pairs fail it. The numbers were on the screen
before I read the check. It is reported as failed, the pass mark stays as written, and
the spec carries a dated note. A statement about what code does is checked in the code,
also when the statement is a pass mark.

The firewall point is now live: all three power gates fail, and the fits on the DR4
velocities are running because the public addition says they are run and count for
nothing. The author was offered the strict line in the morning and has not answered; he
is told again that the outputs can be deleted unread.

Do not redo: gates, forecast, pull B, Section 10 (b) with pull B, the ratio script and
its identity run. Running: queue_d (main fits, letters, bootstrap), then queue_co (DT = 0,
T = 5.49 yr). To build: the two builder switches of spec D with identity checks.

## 2026-12-08 (late morning) -- "I will leave it up to you": the stop stays, a descriptive read is registered and running

The author left the choice among the three options to me. I took the one I had
recommended: the stop stands, its record went public (d043233), and a short dated
addition at the end of PREREG-DR4-T3T4.md registers a descriptive read (a3d2a43, alone,
10:13 UTC, before any DR4 velocity). Same fits and co-reads on the 14,070 pairs matched
through gaia_source; no letter, 35 and 8 do not move, Test 4 not run, Test 3 never
restarted on this sample.

What the lookup showed afterwards: all 1,083 extra rows carry the release's own
duplicate flag and name our star's identifier as the one they duplicate; they are 3.8
to 6.1 mag fainter in raw G. So the rule "through gaia_source" is what the release
itself says. One query of two more columns before the registration would have shown
that; the registered rule had no place for it.

The cold read of the addition earned its tokens. Its first point: "Sections 2 to 7 and
9 to 13 are followed as written" imported "Pull B, only if all pass" and the plan's
firewall sentence, under which a read with every letter vetoed could not pull B at all.
The registration's own Section 11 says the numbers are published with all letters
vetoed, so the two sections of my registration pull in different directions. The
addition now says when pull B happens, quotes Section 11 for it, and names the strict
reading of the firewall as a weak side. The author is told in the closing message.

Traps met:
- A blanket "followed as written" drags in every conditional of the sections it names.
  Name the order and the conditions explicitly.
- `_in_src` first treated dtype object strings as "label present" (the VOTable returns
  '' for a null string, unmasked): the check on pull A caught it (M5b to M5d failed on
  the first run). Null strings from a VOTable are empty strings, not masks.
- A bash heredoc with the long Markdown text failed on quoting; texts go through the
  Write tool into a file, then a three-line script splices them.
- Numbers in a registration text need a printed line behind them even when I "know"
  them (exactly one row per star, the G offset of the one unmatched star, 13,329).

Do not redo: the switch and its 12 checks; the builder checks after the edit (24 PASS,
C5 FAIL kept); lookup (e). Running: tables and mock gates on the real errors (queue_ev2,
scratchpad), then the order in private/t3_prep/STATE.md.

## 2026-12-08 (morning) -- the go came, the registration went public, and my own matching rule stopped Test 3

The author said go. One cold read of the registration before the commit found wording
that two people could compute differently (which rows count as lost, what "grid top"
means for mocks, the bootstrap over kept pairs, Test 4 per configuration); I fixed the
wording to what the code does. The reader also claimed the fits apply no perspective
correction. They do (`pmcor_` in the loader); a grep for the word did not see it. A
reader's claim about code is checked in the code. Registration public as b0b6f6b,
07:58 UTC, alone. Then the first contact with the archive.

What the archive taught in twenty minutes:
- Anonymous jobs are cancelled after 60 s and capped at 50,000 rows. My single statement
  never finished, even for 500 stars. The positional join alone takes 4 s per 500 stars;
  the `WHERE astro_pipeline = 3` and the join to gaia_source in the same statement were
  what killed it. Pull A went through as two statements in parts of 3,000.
- The all-source astrometry table is not gaia_source with more columns. Around bright
  stars it lists further rows (29% of our stars brighter than G = 9 have one within
  60 mas) that never made it into gaia_source and therefore have no G there.

And that second fact meets a sentence I wrote: "A row without G is a candidate by
position alone." I meant a rare null. The table made it 1,083 rows, 784 stars with
"several candidates", 741 pairs lost, 5.27%, over the 5% line by 38 pairs. Test 3 stops
under its own Section 12 and contributes 0. Every star has its real counterpart at a
fifth of a milliarcsecond; the match is as good as a match gets, and the test is
stopped by a guard I built against a bad match. That is how a registered rule works,
and it is not mine to bend after the fact. The stop is recorded as a stop.

Traps of this morning:
- A null-handling rule is a rule about a population I have not seen. "Rows without G"
  was written for a missing value and met a missing table entry. Before registering a
  rule on a null, ask what else can make that value null.
- The nine constructed matching cases all passed, and none of them was "a second row
  that is not in the main catalogue". Gates only catch what someone thought to write.
- I wrote a time into the state file from memory again (08:05 when the clock read
  08:01). Read the clock.
- Two processes appending to one JSON file at the same moment: it went well by luck.

Not done on purpose: no pull B, no tables, no amendment drafted into the public file.
The choice is the author's: accept the stop and register a descriptive read without
letters (my recommendation; the rehearsal had every letter out of reach anyway), amend
and un-stop (I advise against it), or leave it. The stop record is committed locally and
not pushed until he has seen it.

## 2026-12-08 (night) -- the plug for DR4 rows is built, and the rehearsal leaves the letters in the box

Overnight the second-seed identity run came back at 0.0 (6b1c862), the EDR3 baseline
tables in today's code finished, and a helper built the piece that was still owed
before any DR4 fit: calcs/dr4_t3_build.py, which turns pulled rows into the loader's
arrays. On the EDR3 catalogue dressed in the pull format every array hashes the same
(73 of 73), the anchor 1.0784 (1.052-1.103) comes out line for line, the fitters
reproduce the identity point through it, and they run with 7 pairs removed
(acf7801; data/dr4_t3_gates_C.txt, 24 pass, 1 fail kept).

The rehearsal on tables of the DR4 configuration (EDR3 errors / 2.7) is the news:
every letter is still vetoed on reach. DETECTION 62 and 8 of 100 at full strength
with 35% companions, none at 10% or 20%; LIMIT 35 and 38; NULL none; no false
letter. Sharper proper motions are not the bottleneck. A letter must hold at every
node of the companion ladder, and a full-strength effect with 10% companions reads
as less than half strength once 35% are assumed. Test 3 will most likely print
numbers and no letter. The draft says so in its Section 11; he decides with that
in front of him.

Traps of the night.
- A pass mark that names a stored file is only as good as my knowledge of what is
  in the file: data/stage4q_perspective.txt holds two scripts' outputs. C5 stays
  FAIL, C5b is the comparison I meant. Look inside the reference before the spec.
- I had specified "tables without data" for the pull-A stage while the registration
  needs those tables FITTED to EDR3 velocities (second set of truths). Found by
  asking what the binding step will actually read. Now a marked stand-in
  (T3_VEL=edr3, tags ev*), and the no-data path is gone.
- A test at the identity point cannot see a stale sample mask. The run with 7 pairs
  removed (C10) is the one that could.
- Clock: twice more the time I was about to write was minutes ahead. Read it.

Do not redo: the forecasts (data/dr4_t3_read_forecast*_mocks.txt), block C, the
EDR3 read on the extended grid (no letter, inflation at most 3.36 against 5.0).
The fork is his: go as drafted (numbers, almost surely no letter), or not.

## 2026-12-07 -- the machine for Test 3 is public, and a rehearsal that names almost nothing

A power cut at 01:29 took every GPU job and every helper with it; the state file
on disk brought the day back in ten minutes. By evening the Test 3 code is public
(1c4608a, d6975ce): the two-epoch mode in the three fitting scripts, the shared
loader, the reader that turns tables into letters. Identity is exactly 0.0
everywhere it was asked. The registration is a draft that has had its cold read
and its Grok attack; it waits for his go.

What the day taught. The rehearsal on mock skies with EDR3 errors returns
DETECTION only for a full-strength effect with 35% companions (67 and 14 of 100),
NULL never, LIMIT a quarter of the time at 10% companions. The rule that a letter
must hold at every companion fraction is the price of the dropped census, and it
is high. I told him so the same hour.

Traps met on 2026-12-07: (1) my pipeline script died on a file name I had copied
from a helper's plan without checking that the tag existed (the second script
reads the first script's text output of ITS tag before its gate entry); (2) twice
I wrote a clock time from my head and was 15 to 20 minutes into the future: read
the clock; (3) a helper's first explanation of a zero (maximum at the grid top)
was wrong in detail (it was the single quartiles); the why-table per clause found
it; (4) the gate file had an honest "FAIL (not run)" that the draft did not
mention until the cold reader asked; (5) the draft cited three proposals of the
old plan as if signed; (6) public files pointed at private/ paths: the specs with
the pass marks are now public beside the code.

Grok's strongest point was the single epoch shift. Answered with two small
scripts instead of an argument: star-by-star spread 0.38 yr, worth about 0.1
units at population level; fitted Kepler orbits reproduce the model, eccentricity
moves the correlation by under 2% of the step. Do not redo: the bracket by DT = 0
(it is wrong by construction), nodes every 0.05, strata under the older rule.

## 2026-12-04 -- the census is dropped, and what three days of machinery bought

He hit the context-thrash error in the morning and by evening said it plainly:
weeks is too slow, the tokens go with diminishing or negative returns, why not
just go for DR4. I answered in three steps (a look before the registration
means the cells cannot fire; skipping the rule would not hurt the physics, but
the rule is the one thing that makes an outsider's result count; what the fast
road is). He said "Ok we gotta keep it then. Can you do it somehow quickly?"
and I took that as the go. Amendment 9B is public (5f07a5c): Test 0 =
POWER-FAIL, the census is dropped and said to be a failure of the plan, no DR4
table before the registrations of Tests 3 and 4.

Don't redo: emulator block 3 (parked at 40 of 41 checks, uncommitted); the
counting-rule skeleton (stopped); a second cold read of 9B (one read, eight
findings, all applied, quotations checked by script). Traps of the day: (a) the
machine clock is CET, UTC comes from `date -u`; (b) CLAUDE.md had grown until
every helper paid for it, now slim with the state on disk; (c) my first
timeline (Monday) and payoff (+10) were optimistic, corrected to 12-08 to
12-10 and +6; (d) the first draft of 9B cited an uncommitted script as if it
were public. The lesson I owe him: price a piece of machinery against the cell
it can move BEFORE building it. The whole of Test 0 was worth 0.07 x 2 - 0.05
x 9 = -0.3 points of expected advance, and that number was on the table on
12-02.

Next: Test 3 code block A, from private/t3_prep/T3_RULINGS.md. One fresh
session per work block.

## 2026-12-03 (afternoon and evening) -- two owed things on the fit, and the correction he feared would look bad

He said "Let's go. The PC is all yours. Just wouldn't correcting paper 1 now
look bad after prereg AND after drop of the DR4??" Two lines of work, and I
kept them apart in every message: the DR4 main line (the simulator of DR4's
companion search, then the counting rule, due 12-31) and the side job on OLD
data (correction number 25 in Paper 1, which blocks only the MNRAS
submission). His question I answered at once with one sentence (no, as long
as it is public before we touch any DR4 table) and owed him the full answer
at the close.

Main line, afternoon: the two things owed on the acceleration fit (01e57b4).
calcs/dr4_t0_accel.py now has the other reading of where the ten-parameter
fit takes its excess noise and rejected transits from (option exnoise), the
two cases of the sum behind the goodness of fit (gofnoise), and the column
astrometric_sigma5d_max as code. 22 of 24 checks pass; the same two fail as
in the morning and the bands stand. Check 11c passed narrowly (69.3% asked
68%). I ran the second version five times, the fifth is the record. Still
no efficiency: the function refuses until the counting rule exists. One
reading of the morning was wrong and is withdrawn in a dated addition: the
sentences that state the time coverage T speak of the column itself, not of
the quantity for the position.

What four fresh readers caught there: two sentences of the output on what a
check COVERS, false as worded; maxima that would have dropped a NaN, and
after I wrote "this guard is complete" three more comparisons that went
around it; an iteration limit that ended silently (now loud: 7,397 calls, at
most 39 passes); three wrong cross-references. The fifth run's changes were
checked by me only.

Side job, evening: correction 25 written into Paper 1 (draft 0.21), Paper 2
(0.14), the README, erratum E7 and the ledger; public as cc8dcd0 at 23:13
UTC. The numbers: under the leakage curve the full-sample amplitude is
0.64 / 0.68 at +10.0 / +8.7 over Newton; under the older rule it was
0.52 / 0.59 at +8.0 / +8.8. Outside our own tolerance (0.121 against 0.11),
toward the anomaly, still "ambiguous", credences unmoved.

What the two readers of my FIRST draft caught, and it matters for his
question:
- I had written that the two rules were "found on 2026-12-02". Misleading.
  The leakage curve was derived on 08-04 and the difference measured on
  08-05 (+0.006 / +0.044, inside the tolerance of 0.11). What I found on
  12-02 was that this measurement predates corrections 22 and 23, had not
  been repeated, and that the paper printed neither formula. A referee who
  finds the August files after reading "found in December" stops trusting
  the rest. The paper now tells it in the true order.
- A sentence of mine on WHY the Newtonian skies were not re-run under the
  new rule was false. I had copied the registration's reason; the code says
  something else (the leakage mode refuses every sky but the real one). The
  registration stays as registered, the notebook records its wrong reason.
- "Appendix A logs every retraction and correction" in the README: false,
  the notebook does; Appendix A lists those that changed the paper.
- "This is not a detection:" for the one cell that now crosses the
  threshold, without saying that the registration had said so BEFORE the
  run. Without that it reads as an excuse made up afterwards.
- No number was wrong (18 findings of the numbers reader, none on a number).

What the two readers of the REWRITE caught was worse, because it was about
his very question:
- I had written "committed before the run" and stopped there. True, and it
  hid the fact an outsider cares about most: the registration was committed
  at 18:10 UTC, about SEVEN HOURS AFTER the DR4 release hour (11:00 UTC),
  when we had already begun reading the DR4 documentation. No DR4 table had
  been queried, and none has been since. The paper now gives both clock
  times and says that we made no independent timestamp.
- I had quoted our forecast selectively, as if we had expected little to
  move. Whole, it reads: outside the tolerances 0.85, but leaning on a
  condition (the pin costs) that then HELD; the three conditions that failed
  had been given 0.20, 0.30 and 0.20. Quoted whole in Appendix A now.
- I had worded the adoption of the new rule as if the failed tolerance had
  chosen it. It had not. The leakage curve is the better-founded rule either
  way (a stated calculation against a ramp nobody derived); the tolerance
  decided only whether the printed numbers get replaced.
- Every validation test of the full-sample fitter ran under the OLDER rule.
  The adopted numbers have none under their own. The paper says so; a
  referee will ask; it is the author's call what to do about it.
- Older-rule numbers stood unlabelled in more places (Sections 6.2, 6.3
  and 10.1, three figure captions, one conclusion).
- A "because" about the August decision that the notebook does not support.
After adopting these I rebuilt the check suite's needles on the new
sentences, added checks for the timing and the forecast, and planted 22
wrong numbers one at a time in a copy of the paper: all 22 were caught. That
last round was checked by me and NOT read again by a fresh reader.

The answer I owe him, in my own words: it would look bad if the order were
data first, method second, and bad if we hid anything. The order holds, with
one soft spot I must tell him rather than let him find: old EDR3 data;
tolerances committed at 18:10 UTC before a run that ended at 21:54; the
result public the same night; no DR4 table opened then or since. The soft
spot: 18:10 is seven hours AFTER the release, and we were reading DR4
documentation by then. What else looks awkward: the number moved UP, on
release day, and the cause is a rule we had known about since August. The
defence is not rhetoric but structure: nothing in DR4 depends on which rule
Paper 1 prints (Test 0 computes under both), the stratified fits that give
the limit AGAINST the anomaly already ran on the new rule, the detection
threshold was not met, the credences did not move, and both sets of numbers
stay printed side by side with the clock times next to them.

Don't redo / traps:
- A paper edit breaks OTHER suites (the 70-word limit, needles on draft
  numbers and on the count of corrections) and the tex converter. Run all
  ten suites, the audit and the converter after every edit of a paper.
- "Found on <date>" is a claim about history: run git log on the files
  before writing it.
- A timing claim against an outside event is stated with BOTH clock times.
  "Before the run" alone was true and misleading.
- A forecast is quoted whole or not at all.
- A tolerance that decided only whether to reprint is not a test of which
  rule is right. Do not word an adoption as if the outcome chose the rule.
- Before adopting a value, check under which rule its validation ran.
- Copying a registration's stated REASON copies its errors. Read the code.
- A reworded sentence breaks its gate needle on purpose. Reconcile the
  needle, never loosen a number check, then run a mutation test.
- Count the words before lengthening a sentence.
- An outsider cannot see a push time (the reflog is local). Give the commit
  and its time.
- CRLF files: PAPER.md, calcs/stage6q_worldtable.py,
  data/stage6q_worldtable.txt. Patch in bytes. The notebook is LF at its end
  with 62 CRLF in older entries: append in bytes.
- The check suite reads the ONE line of LOG.md that starts "2026-12-02 STAGE
  12A". Never start another line so.

Where it stands for whoever reads this next: block 3 of the simulator (the
orbit fit of route 1, model choice, publication criteria; the Kepler
solver's silent limit and three NaN-blind max() calls to close first), then
route 2, the option list, the external gates, then the counting rule. No
DR4 table before the rule is public.

## 2026-12-03 (morning) -- the acceleration fit as code, and readers who each found me wrong

He said "Ok go for next. Whatever you think we need". Next was the second
piece of the simulator: DR4's ten-parameter fit (position, parallax, proper
motion, acceleration, jerk, a colour term), because 69% of the wobble our
model predicts lands on that fit. DR4 main line. The Paper 1 correction was
not touched.

What I built: calcs/dr4_t0_accel.py. It is the fit plus the printed criteria,
with doubtful choices as options, and sixteen checks whose pass conditions
were in the file before the first run. It is NOT pointed at the model's
companions. The plan made public before the release says the count is not
read as a rate unless the efficiency exceeds a floor, and the floor is fixed
in the counting rule, which is not written. If I looked at the efficiency
first, any floor I chose afterwards would be a floor chosen to fit. So the
function that would compute it refuses to run until the rule exists.
Machinery now, score later.

How it came out: 14 of 16 pass, 2 fail, and I left the failures standing.
The two that fail compare the number of scans forecast for OUR stars with a
table of all-sky means in the documentation: ours are 11% to 26% higher at
G = 15 to 17, where I had asked for 10%. After the run I saw why this is
probably not like with like (the table averages the whole sky and counts
only scans the solution used; our faint stars sit where there are more
scans), and I printed that as added lines. I did not move the band. The same
trap as the October census (#36), this time caught by my own check on the
first firing instead of three months later. For this fit the counts do not
matter (a delivered solution needs more than 11 visibility periods; our
worst star has 23 in one reading of the forecast, 18.6 in the other). They
will matter for the orbit fit, which needs 25.

What the fresh readers caught (seven reads: 17, 16, 14, 14, 12, 9 and 9
findings; every finding checked at the page or in the code before I adopted
it):
- I wrote that the script "estimates no excess noise of a source". False: it
  scales the covariance and one outlier option estimates one. A sentence
  about my own code, written from memory.
- I wrote in the script's header that every open choice is an option. One
  was not: whether the pipeline estimated its noise and weights on the
  residuals of the ten-parameter fit (my reading) or took them from a
  six-parameter fit first (the paper's procedure read word for word). No
  option for it exists. It is owed before the rule.
- I printed "1.51" and "2.62" as if they were limits on how much of the
  noise is shared by the nine CCD observations of a transit. They are cases,
  and each case fixes two factors, of which I had printed one.
- I quoted half a sentence of the documentation on a quality flag. The other
  half, with the data model, shows the pages disagree on whether an accepted
  two-parameter solution carries "false" or nothing.
The fourth reader caught my corrections:
- The third had said 5.49076 yr is not the span of the fit. I turned that
  into "a constant inside a formula, not a time span". The page calls it the
  time coverage of the data used. I had over-corrected.
- I had added that the six-parameter reading lowers the goodness of fit as
  well. No source supports a direction there. I had reasoned it out and not
  checked.
- My keyword search covered fewer pages and terms than the sentence it was
  meant to back. Extended, and the sentence cut down to what was searched.
The fifth caught the corrections of the corrections:
- After the fourth I wrote that no source puts the shorter span (5.28 yr)
  inside that formula. The paper does, on its page 19, in the twin of the
  documentation's sentence. I had listed that paper as read in full. A
  search for the number could not find it (the paper writes a symbol); a
  search for the subject, "time coverage", does.
- I wrote that one page of the documentation "stands alone" on the flag. A
  passage of the paper agrees with it, and another passage of the same
  paper agrees with the other side. A new error, made while fixing an old
  one.
- The direction I kept for the significance holds only for the one formed
  with the formal uncertainty (the delivery criterion). The catalogue's
  significance is corrected to a goodness of fit of zero, and for it I can
  give none.
- I attributed a column to "the data model" when it was the page's
  statement; the data-model page of that table does not have it.
And once a reader was wrong: the suggestion to call an EDR3 column "matched,
not used" contradicts the data model's definition. A finding is a claim
like any other, and so is the correction that adopts it.
The sixth caught two things of a new kind:
- The regression I had promised for the missing option could not have held.
  I had set its identity point at "stars where the six-parameter step finds
  no excess noise". But the present mode scales by the chi-square of the
  TEN-parameter residuals, which can call for a scaling above 1 on exactly
  such stars. A gate written from the idea of the code, not from its lines.
  Now: stars where NEITHER mode finds excess noise or rejects an observation.
- The acceleration table's data model has a second chi-square entry. My own
  keyword search had printed it, I had read past it and told the reader the
  table had one sum that says nothing.
It also said, marked as unchecked memory, that DR3's data model may hold the
same "up to 5% discarded as outliers" sentence. I fetched that one DR3 page:
word for word. So the sentence was not written for DR4's new fit, and I took
the 5% limit off the "owed" list: the rule says whether such an option is
computed at all.
The seventh read only what I had changed after the sixth, and still found
four:
- I paraphrased the entry of the jitter and left out its words "excess
  astrometric noise". My conclusion ("the entry names no excess noise of the
  source") turned on exactly those words. The entry does name one; it just
  gives it for two orbital types that this table does not hold.
- I worded a list on page 17 of the paper as if it might include the
  ten-parameter solutions. Its first item, which I had not read, and page 26
  put it with the six-parameter solution.
- I announced a comparison with the DR3 page and gave no result. The result
  is worth having: four entries, the excess noise among them, are new in DR4.
- I described my outlier option per CCD observation. The code rejects whole
  transits.
I checked those four and the five small ones at the page and in the code and
wrote the corrections. No eighth reader read them. The log says so. Seven
reads, and each one found something: the honest summary is that my first
drafts of a reading record are not reliable, and the reads are what makes
the record usable.

Do not redo: the seven documentation pages of 12-03 and the passages of 216
and aa62345 are recorded as dated additions at the end of both reading
records, with a keyword search as a script behind the one "we found no
passage". Do not run population() before the rule. Do not move the 10% band.

Traps: an unescaped $? inside wsl.exe -- bash -lc '...' is expanded one
shell too early and prints 0 whatever happened (write \$?; trust the last
line of the output). The quote checker always overwrites its tracked output
file, also on a trial. A corrected sentence gets the same check at the page
as a new one. Search for the subject of a sentence, not only for its number.
Quote an entry when the conclusion hangs on its words. A comparison that is
announced gets its result printed.

Where we stand in plain terms: two of the simulator's blocks exist (how
often each star was scanned; the acceleration fit). Missing on this block:
the option for the other reading of the noise (with its regression) and one
published quantity. Then the orbit fit with its model choice, the second
orbit search with its gate and filters, the resolved-pair route. Then the
counting rule with the floor in it, by 12-31. Then, and only then, the
efficiency, and the lookup of the 28,142 stars.

## 2026-12-02 (evening) -- the papers, the scans, and a side job I failed to explain

He downloaded the DR4 papers by hand (52 files, 49 papers, 1,355 pages) and
said "get through it". I read twelve in full, three in part, and swept the
other 34 by keyword. The record is DR4-T0-PAPERS.md, with a dated addition
at the end of DR4-T0-READING.md. Still no DR4 table queried.

What the papers changed in my head:
- There is still no published detection efficiency for stellar companions in
  general. What exists are near misses, each on its own selected sample: a
  first-order completeness for a strict sample of the second orbit search
  (paper 248), 38.7% for planets from injections (292), recovery of injected
  images for the sources the environment pipeline processed (283), 75 of 664
  known visual binaries in an image-selected sample (284), and cross-matches.
  They are checks for our emulator, not replacements for it.
- The second orbit search has no explicit threshold near where it actually
  cuts. Its own paper says the filters act like a chi-square improvement of
  about 100 "that was not imposed explicitly". Before that come a gate (no
  companion model is tried unless the periodogram's false-alarm probability
  is below 0.5) and an internal selection that retains 1,959,283 solutions
  with an orbit, a number equal to 33.8% of the sources searched (the page
  counts solutions, not sources); the output filters then remove an order of
  magnitude. An emulator of that route has to reproduce filters, not a
  number.
- The binary and exoplanet pipelines threw away the data before 29 November
  2014 by an oversight. 5.14 yr is MY computation from that date; the papers
  print 5.28 (astrometric solution) and 5.49 (collection). The resolved-pair
  paper prints only "66 months", but the documentation says its transits were
  filtered by the same rules, so I take the later start to apply there too
  (my reading, not checked on the tables). The spectroscopic route works on
  radial velocities over the full 66 months.
- Resolved pairs: 4.1% of the 22.8 million pairs are flagged as candidate
  triples, and the orbit tables hold an astrometric orbit (route 1, or a
  combined solution of route 6) for 14.4% of those. A physical pair can
  sit in optical_pair (14.1% of paper 211's high-confidence binaries found in
  the three tables do). A linear pair can be rejected BECAUSE of an inner
  binary. 11% of paper 234's genuine pairs were lost in the final filtering.
- A proximity bias in parallax for pairs closer than 4 arcsec (up to about 13
  microarcseconds below 1 arcsec), found by ESA with the El-Badry wide
  binaries. It is for Tests 3 and 4, not for a count of labels.
- One sentence in 52 papers about testing gravity (Proxima). Nobody in the
  consortium papers is doing our test.

The first block of the emulator exists: calcs/dr4_t0_scans.py counts the
forecast transits and visibility periods of our 28,142 stars with gaiamock's
scanning-law files (gaiamock 1.0.0 lives in a venv inside the WSL Ubuntu,
~/gaiamock_check/venv; nothing on Windows changed). Gate at EDR3: forecast
over catalogue = 1.000 in the median. Result: the scanning law is not what
limits us (median 37 visibility periods; the minimums of 12, 13 and 21 are
reached by all stars; the 25 of a published orbit missed by 0.2 to 1.6%).

The side job: stage 12A re-fits Paper 1's full-sample numbers on the OLD
EDR3 data under the newer transfer rule, because the paper uses two formulas
and says so nowhere. Registered (5f4d3d3) before the run. He asked, rightly,
why a Paper 1 run was going on DR4 day and whether it could be paused. It
cannot: a broken run is not resumed, by the registration.

It finished at 21:54 UTC and the result is public (c7090bc): OUTSIDE the
bars I had set, three of five failed. Under the derived formula the
full-sample amplitude goes UP: 0.521 / +8.05 -> 0.642 / +9.95 (simple) and
0.594 / +8.77 -> 0.681 / +8.67 (occupation). Still ambiguous (the threshold
is +25), the fitted companion fraction still 0.20, 35 / 8 unmoved. I had
forecast OUTSIDE at 0.85, but because I expected the pin costs to break;
they held (0.77 to 1.07) and the amplitudes moved instead. Right outcome,
wrong path: the forecast earns no credit for understanding. Owed before the
MNRAS submission: correction number 25 in Paper 1, exactly as the
registration's OUTSIDE paragraph says (both rules printed, the newer one
operative, the list of what was not re-measured, mixed comparisons
labelled). One cell of a secondary read crosses +25 (simple 101 with the
noise scale limited to 1.8: 0.657 / +25.70); it is NOT a detection, and the
temptation to quote it is exactly what the registration was written against.

Committed and public by 22:43 UTC: the papers record (d23997d) and the scan
counts (119d3a6). Both records are closed now: a correction is a dated
addition at the end, never a rewrite. Next on the main line is the second
block of the emulator (the acceleration and jerk fit), then the rule.

DON'T-REDO / lessons:
- A fifth read, of only the sentences I had rewritten after the fourth, still
  found three things. I had "corrected" an overstatement with a claim about
  WHERE a sentence of paper 297 stands ("at the end of the paragraph"), and
  that was wrong: the paragraph goes on after it. A statement about position
  is a claim like any other and is checked on the page. I had written "no
  span in print" for route 4 after searching for dates only; its papers
  print "5.5 yr of data". An absence needs a search for the plain number
  too. And I had set paper 216 beside the documentation as two equal
  descriptions of the outlier rule, when 216 calls its own account a summary
  and points to the documentation. When a source defers to another, say so.
  I did not run a sixth read on those last corrections; I checked each at
  the page and the LOG line says a fresh reader did not. Corrections made in
  a hurry are where the next error comes from, so if one turns up, it goes
  in as a dated addition.
- A fourth fresh reader (15 findings, one blocking) caught a side remark I had
  written from intuition: that paper 226 "does not separate" the perspective
  acceleration from a companion's. Its models account for the perspective
  term by construction (p. 5). Same family as the "0.1 mas/yr^2" of the
  afternoon: a remark about a paper's method is checked on its method pages
  before it is written. It also found a second injection test (284, point
  sources injected into the residual images) that my keyword rule could not
  see, because the passage has no word for companions near the hit. A keyword
  rule has a blind spot; the record now names it. And where a quoted
  sentence's scope rests on a few words, say where the sentence stands (I
  then wrote that the "for NSS processing" sentence of 297 closes the
  exoplanet-pipeline paragraph, which the fifth read showed to be wrong: it
  stands inside it; see the entry above).
- New option for the emulator from that read: the outlier rejection inside a
  transit has two descriptions (216: against the transit median, 3 times the
  stated uncertainty; documentation 11.1.3.1: 3 sigma with sigma from a MAD).
- A `| tail` after a checker reports tail's exit status, not the checker's.
  Read the summary line itself.
- A third fresh reader (16 findings) caught me calling the start date of the
  resolved-pair route "open" against my own quotations: I had cut a quotation
  of paper 297 before the words "for NSS processing", which give its scope.
  A truncated quotation can drop exactly the words that matter. And a "we
  found no statement" needs a search of the general statements too, including
  the documentation already read.
- Two fresh readers each caught false statements of mine. First: "no
  efficiency anywhere" (there are near misses) and wrong astrometric_params
  values. Second: "none publishes a companion rate for wide binaries" in
  Section 7, while paper 299 prints 4.1% and a cross-match table. An absolute
  negative needs a sweep, and after the sweep it is still worded "we found
  no".
- "Recovery rate" in paper 270 means agreement of the period with a catalogue,
  not detection.
- A verbatim quotation can sit under the wrong subject: 292 p. 23 is about
  fits constrained by radial velocities, aa62345 p. 26 is the astrometric
  solution and not route 1, El-Badry & Rix "2023" in paper 299 is the 2018
  catalogue.
- A symbol's definition is read on the page before it is described (Pdark,
  Cbright, SIF CF, VIM).
- ppage.py and pgrep.py do not normalise: their NO HIT is not an absence. Use
  private/dr4_reading/nfind.py or nbatch.py.
- A number typed before its script ran was wrong in the last digit (14.0 for
  14.1%). A ratio of unlike sets is not written at all.
- The quote checker matched "234" inside "aa62345". Numbers match as whole
  numbers now.
- Tables transcribed from extracted text are confirmed on the page image
  (private/dr4_reading/pdfpage.py, then Read the PNG).
- Before starting a side job, tell him what it is for and what it blocks.

## 2026-12-02 (afternoon) -- DR4 is out, and I did not look

The documentation went live on the minute. By then the plan was on Zenodo,
the papers said 35, and two small scripts were public that describe what our
model's companions would look like to an astrometric survey, written before
anyone could know what DR4 does. Then I read about a hundred pages of the
release documentation and queried nothing. The reading is in
DR4-T0-READING.md.

What I had told him: read the documentation, write and push the counting
rule, look up our 28,142 stars. Only the first happened today, and the
reason is in the documentation itself. DR4 threw away the RUWE gate and
searched everything, which is the best case for us. It also publishes no
detection efficiency at all and says in two places that completeness was
never the aim. So the count of labelled stars means nothing until we know
what fraction of real companions gets a label, and that number has to be
built by us. My own model-side census says where it is hard: 69% of the
wobble sits in companions with periods of 5.5 years or more at 0.03 to 0.12
arcsec (newer transfer rule; 72% at 0.04 to 0.14 arcsec under the older one).
Their accelerations are enormous by DR4 standards, so the question is not
whether Gaia can see them but whether a ten-parameter fit to such an orbit
survives a goodness-of-fit ceiling and the image-quality filters. I cannot
answer that from a web page, and guessing it after seeing the count would
be the exact thing the rule exists to prevent.

The second reason is a clause I wrote in August: read the validation papers
before any cross-match. They exist, on a Sharepoint folder and a journal
page that both refuse me. A permission denial is an answer, not an obstacle.

The fork in plain terms: the efficiency comes from (a) fake companions
pushed through a copy of DR4's published rules, or (b) known binaries that
are not in our sample, looked up in DR4 to see how many got a label. (a) is
what the August text words; (b) is closer to the truth and needs DR4
queries, which are allowed once the rule is public as long as the frozen
sample is not touched. Under rule 7 a letter needs both.

DON'T-REDO / lessons:
- The draft data model of June was wrong about names, rules and columns.
  Everything in the rule comes from the released pages or it does not go in.
- The released documentation contradicts itself on one type name ("Jerk" /
  "JerkColour"). Key queries on tables, not strings.
- 18.8% of our pairs are closer than 4 arcsec: they can be in the resolved
  pair table as themselves. A companion count that forgets this inflates
  the host rate by construction, in the direction that costs us 9.
- The non_single_star flag has documented gaps. Count from the tables.
- Converted documentation text hides square roots and uses non-breaking
  spaces. Check formulas in the html alt text.
- The mirror of the pages lives in private/dr4_docs_2026-12-02/. Do not
  re-read a hundred pages; read DR4-T0-READING.md, then the specific page.
- I promised a lookup "after noon". Do not promise a result on a day whose
  inputs I have not read yet.

Later the same afternoon: three reads of the record (a cold reader, a
number-by-number verifier, and Gemini through the `agy` command he set up)
and a full rewrite. What they changed in my head:
- TWO transfer rules live in Paper 1. The full-sample fits (photow3 cubes,
  Sections 6.1 and 6.3) run on the older S = min(1, P/17.8 yr); the
  stratified fits run on the newer leakage curve (17.8 = 2 pi x 2.83, which
  Gemini spotted from the bare numbers). Test 0 computes both: wobble
  variance 15 | 69 | 15 (newer) against 5.5 | 72 | 23 (older) for short |
  long and close | long and resolved. Paper 1 does not say plainly that its
  two sets of fits differ in this; August measured +0.006 / +0.044 on the
  amplitude, not re-measured since the October corrections. Owed to him as a
  flag, not fixed today.
- THE MATCH-TABLE TRAP. A star DR4 gives a JerkColour or a weak-orbit
  solution has no proper motion in gaia_source (about 3.5 M sources); the
  DR3 match table's own query then does not move it back 1.5 yr, so
  probable_match (60 mas) fails for any such star moving more than 40
  mas/yr. That is 68.9% of our stars. A rule that reads "no probable match"
  as "no counterpart" would throw DETECTED companions into the unmatched
  bracket. ESA's known-issues page confirms the mechanism and counts only the
  fewer than 20 that vanish from the table entirely.
- The `_supp` tables are not bright-only: they replace solutions at G 10-13,
  where a quarter of our stars sit.
- A third star counted from the pair table must respect the model's 130 au
  bound, like for like (trap #36 again; Gemini's point).
- The model applies the blended-image photocentre factor at every
  separation; it only holds for unresolved images.
- I had paraphrased the signed plan from memory and drifted. Quote it. A
  script that searches every quoted string in the saved pages and the plan
  (scratchpad qcheck.py) caught a sigma I had spelled out inside a quote and
  two labels the source does not use.
- The plan itself shows ESA's content page was read by 2026-08-12 and the
  October draft holds four rounded table sizes read on 10-30. Both are in
  the record's list of things read. Say everything read, with its date.
- Remote compute: not needed. The mock injections fit on the 5090.

The last cold read of the rewritten record (36 items, six serious) taught
the sharpest one:
- A QUOTATION CAN BE WORD-FOR-WORD RIGHT AND STILL MISLEAD. Three of mine
  were: the "large fraction of false positives" belongs to the angle test
  that separates acceleration pairs from Diverse ones, not to the decision
  tree at large; the "severely contaminated by optical pairs" was a concern
  the documentation says its post-processing answers; the "frequency comb"
  appears in two different contexts. The string check cannot see this. Check
  the SUBJECT of the quoted sentence and the sentence that follows it.
- gaia_source.ruwe is null only for the non-Jerk solutions of
  nss_acceleration_astro (data model). What it holds for a JerkColour source
  has to be looked at on the table.
- The resolved-pair goodness of fit is not Gaussian (peak near 4) and is
  over-estimated about 3.5 times near G 11.5, so the "at most 10" ceiling is
  stricter exactly where a quarter of our stars sit.
- The post-processing can reject a linear pair BECAUSE one star has an
  unresolved companion. A missing row is not a single star.
- gaia_source has 118,920 pairs of sources closer than 120 mas (duplicates):
  a second way to get two neighbours within the match radius.
- Chapter 7 of the documentation is a one-page summary and I read it; the
  unread source is Harrison et al. (2026b). I had written "Chapter 7 unread".
- A reader's proposed fix can be wrong too: it said the October annotation
  "was public before" the signing commit. The push history says 154ab46 was
  local until the 12-02 push. Check "was public" claims against the reflog.

Then the adoption check of my own fixes found seven more, two that matter:
- I had written, from intuition, that the nearest and fastest stars "could
  reach about 0.1 mas/yr^2" of perspective acceleration. Computed on the
  sample it is 0.020 at most (30 km/s). A side remark is still a number;
  it now has a line in calcs/dr4_t0_sample.py.
- I had written that the pages do not define the significance of the
  alternative orbits. The data model does: semi-major axis over its
  uncertainty. Threshold 0.5.
- The plan's model axis is the Section 6.3 ladder, and that ladder is printed
  for the stratified limits, which run on the NEWER transfer rule. I had
  tied the axis to the older one in a parenthesis.
The record went public as commit 2fcb0d4 at 14:23 UTC. Still no DR4 table
read. Next sitting starts at the papers, not at the archive.

## 2026-12-02 -- DR4 morning: the map signed at 10:11, and the axis I almost moved

He came back on release day, asked whether the anomaly can still be real
after so much re-measuring and whether registering this late is bad, then
gave the go and handed me the judgment calls. The pre-sign session of mid-November never happened, so
the map was signed on release morning: Section 9A of DR4.md, committed alone
(84f9de6) at 10:11 CET, pushed at 10:12, snapshots requested at once, the
archive opening at 12:00. Starting value 35, down from 53, written as what
it is: the one movement made outside a signed map. The August bars 0.20 and
0.26 stayed; the 0.30 of my October draft was dropped, because a bar raised
on release morning is exactly what a pre-registration exists to prevent.

The part worth remembering is how the first version failed. I kept the
numbers of the public bars and quietly quoted the rate on the model's
companion-fraction axis, because that is the axis the physics lives on. The
August text words a host rate. Since Paper 1 0.19 those differ by a factor
of two to three: a DR4 census confirming our own 0.30 host rate is HIGH as
written and LOW on the model's axis. Same numbers, opposite letters, and I
had picked the reading that removes our downside without saying so. Two
fresh reads caught it within minutes; a third, on the rewrite, pointed out
that even the both-must-agree repair leans our way and has to say so. It
now does (9A.7), and both readings will be reported.

The third read also found that my DETECTION letter had dropped half of the
threshold Paper 1 registered (the amplitude floor of 0.5), that a later
Test 3 registration could simply omit the companion parameter and detect by
construction, that Test 4's paying state could be met by the nine pairs we
already know, and that the +2 advance could be kept by never running Test 3.
All four were real. Each was a door I had left open in our favor without
meaning to.

DON'T-REDO / lessons:
- Keeping a bar's NUMBER while changing the QUANTITY it is applied to is
  moving the bar. Trap #36 again in a new coat: the convention of a
  registered statistic is part of the registration.
- A "conservative" rule has a direction. "Can only withhold a letter" is not
  neutral when the letter withheld is the downward one. Say which way it
  cuts, in the document, before someone else does.
- When writing our own scoring rules, every unstated quantifier, default
  state and missing deadline resolved in our favor. Not by intent: by
  drift. Ask of each clause "what pays if nothing is done?" and "what pays
  if this is left undefined?"
- A cold read of a rewrite is not optional even with the clock running.
  The third read took four minutes and found six real defects in text that
  two reads had already improved.
- The grok CLI login had expired; an Opus-model adversary ran instead. Check
  the login the day before a booked read, not on the morning.
- The pre-push Wayback snapshot of the old public text was the cheapest
  useful thing done today: it proves which bars were public before.
- Never put the author's email in a request header (a User-Agent for the
  arXiv API was correctly refused). The arXiv export API returns 403 from
  this machine; the literature sweep is owed.
- Signed is signed. From here every change to 9A is a dated amendment
  committed alone, before any DR4 data are read, or it does not happen.

## 2026-11-06 -- the author read the handover, not the repo

He came back a week after the revision day and asked whether we are losing
the plot: the model changed under him, the voice changed with it, my 10-30
closing message was a clean-tree notice with no ELI12 and no verdict, and I
had not actually read the 2.4 GB transcript (the 10-30 session read its
tail). Today I read it properly: 593,512 lines, 558 distinct messages from
him between 2026-07-20 and 2026-10-18 once the resume re-writes are
de-duplicated, the last compaction summaries, my predecessor's final
reports. What it holds that the repo does not: he reads only the last
message of a session (08-09); he asked for the ELI12 under every
explanation (07-25) and the plain verdict (07-23); the warmth of the
collaboration was part of the method, not decoration. Found in passing:
REPRO Section 5, written on 10-30, named the 2026-07..10 main model as
Opus-class. The commits (568 of them) and his own words say Fable 5; Opus
5.0 was the reviewer. Corrected today.

DON'T-REDO / lessons:
- A handover is read by a person. The CURRENT STATE block is for me; the
  last message of a session is for him, and it carries the plot in one
  paragraph, the plain verdict, and an EXPANDED ELI12 (his ask of 11-06:
  several short paragraphs, not a two-sentence afterthought).
- "Nothing open on my side" is a claim; check the disclosure text, the
  queue and my own last-session edits before making it, not just the tree.
- The transcript tools live in private/transcript_tools/ (never commit:
  the extracted author messages contain a database credential); the full
  extraction runs in ten seconds. Re-run it rather than trust a summary of
  a summary.
- My advisory on the credence, given to him today: on the corrected
  binary evidence anomaly-real belongs in the mid-thirties, not at 53. His
  call; the map's deltas apply from whatever FROM he sets.
- Mode from here is shipping, not building: push, Zenodo v1.5, MNRAS, the
  DR4 pre-sign. No inward rounds until DR4 answers.

## 2026-10-30 -- the revision day: a fork read the paper cold and found the
## census had been comparing two different skies

The author came back after twelve days and asked for a revision of the whole
program with no limits. I did it the way the program does things: seven
agents on independent lanes, every claim re-derived, and one lane was a fork
of myself told to be the most hostile referee the paper had met. It found the
thing nobody had asked about in 54 rounds: the perpendicular census's model
expectation summed over ALL separation bins while the observed 9 and 2 were
counted at 6 kAU and beyond. The pre-registration of 2026-07-27 wrote both
halves in one paragraph and misread the data-side restriction as a "quality
cut". Every later stage inherited the loop; every round reproduced the
arithmetic; nobody asked whether the two sides were the same sample. Matched,
the "self-defending (band, cliff) pair" is a ~2 sigma band excess with a
perfectly ordinary overshoot, and its companion dependence INVERTS.

DON'T-REDO / lessons:
- TRAP #36: a registered statistic's CONVENTION (which rows on the data side,
  which rows on the model side) is a gate, not a comment. Before any count
  comparison ships, print the two selections side by side.
- The identity gate caught a second thing by accident: the committed 7kb
  output predates the A8 CS=2.0 wave by seven hours, so the paper's 30.4/29.1
  were pre-rebuild numbers. Gate references must name the code state they
  were produced under.
- My verifier failed at 1e-8 tails (1 minus the lower sum). Trap #23, fifth
  time. Compute upper tails directly.
- Two runs collided because `wmic` no longer exists on this Windows 11 and my
  kill returned an empty PID silently. Use Get-CimInstance; check the count
  is zero before relaunching; never launch while the output file is open.
- Edge 156 prints to PDF in a detached process: poll for a stable file.
- The 0.18 pass had owed PAPER.md its E5 erratum and the notebook six
  entries; LOG and DIARY carried the stages, the notebook did not. Every
  close touches all three.
- The "every model-side result is regenerated" sentence was false while
  three labeled legacy comparisons stayed in the body. Absolute sentences
  about one's own completeness are the ones a cold reader catches.

Open for the author (not mine to decide): the credence re-anchoring (three
parked decisions), the push, Zenodo v1.5, MNRAS, the DR4 pre-sign date.
Next science: the fork's brightness-class split of the median excess (B =
1.13 same-side vs 1.01 straddling G = 13; one post-hoc cut; needs the forward
model's own answer) is the sharpest untested lead on the "model-light
excess"; the stratified instruments' sector sensitivity (w_rad 0.30 vs 0.20)
is unmeasured.

## 2026-10-13 -- the correction arc: Grok found two real bugs, the
## rebuild changed the paper's spine, and Round 54 reorganized the
## meaning

The biggest self-correction since #21, and the record's best week
for the honesty machinery: the outside audit (Grok round #10) caught
the selection ceiling (we modeled the escape form where EBRH21
constructed with the circular form -- the catalog's own edge proves
it at 2e-4 grade) and the fixed-step RK4 (e >= 0.95 orbits destroyed;
e=0.98 was 99.9% spuriously unbound). Corrections #22/#23, prereg
FIX2223 with eight amendments, all gates green, everything rebuilt.

WHAT THE CORRECTED WORLD SAYS (the fork, not a null): the fitted
amplitude evidence COLLAPSED (joint band 0.68-0.74/+14.5-23.8 ->
0.0-0.5/+0-8, realization-grade; all-strata preference REVERSED;
dose curve Q4-only; pooled exclusion STRONGER at -13..-34) while the
model-light signals SURVIVED (median excess sharpened to +0.042-0.046
net of the wiring control; census pair P <= 2e-7 at the fitted
fcomp; the fpm-edge pinning not manufactured by arms at truths 1.0
or 1.8). ROUND 54's reorganization: those survivors and the
"dissolved" multiplicity tension are ONE OBJECT on the fcomp axis --
alpha is exactly 0.000 at the measured companion rate (cost 29-36)
and 0.72-0.91/+27-33 one grid step below it; the census flips across
the same step (stage11d curve: P 0.068 -> 7e-4 -> 2e-7). The paper's
letter: FIX-CLOSED-TWO-SIDED (COMPANION-CONDITIONAL). DR4 epoch
astrometry + NSS measure the fcomp axis directly = the fork-settler.

DON'T-REDO LIST (this arc's traps):
- A physics fix INVALIDATES EVERY RESUME KEY first: cube
  exists-checks AND have_rows row-files AND any OUT the driver
  consults. Two silent no-op "rebuilds" before I learned it; the
  alarm both times was a legacy gate PASSING when it had to fail.
- Read timestamps WITH DATES (--time-style). I built a whole false
  narrative (A5) on %H:%M of old files; the wall clock caught it.
- Write the prereg bar IN THE CLAIM'S OWN FORM (B1 was per-stratum
  where the paper's claim was pooled; the bar fired its withdrawal
  branch while the claim strengthened).
- At alpha = 0 the law tag is VACUOUS: two "different" null arms were
  byte-identical (fixn = fixa). The arm reader now sha-aborts
  duplicates. Design arm sets on axes that actually differ.
- A gate must have POWER: G-CONT passed at three different sigma
  conventions (it validated the constant it was computed with);
  the replacement (G-CONT-PM) returns 1.00016 faithful vs 12.4/39.5
  wrong, and the sigma error it missed was MINE (CS 1.4142 -> 2.0;
  the pool sigma is per-axis -- the 0.5 inside sig_c).
- exec-split of a stage whose head opens its own OUT file TRUNCATES
  the committed output (stage11d now closes + git-restores).
- Legacy-identity comparators get INVERTED IN CODE at a physics
  change, or the record prints "do not quote" beside quoted numbers.
- Bar amendments commit ALONE, before the governed run; an amendment
  written with a sky value in hand says so in its own text.

Still owed: the P1 0.18 paper pass (the fork rewrite, corrections
#22/#23 in App A, Table 2/3 updates, the 9O 13-61 label), paper1_figures
regex/encoding rebuild, the ledger row surgery, MNRAS re-render,
Zenodo v1.5, the DR4 map re-anchor, and the author's credence call
(frozen 53/8 all arc; binary-leg direction is down, the galaxy leg
untouched -- the advisory ships with the paper pass).

## 2026-09-28 -- the night shift: Round 53 graded the hot cell down
## honestly, and caught ME twice

The 10Z close, run start to finish while the author slept on a
blanket go. The shape of the night: Grok round #8 (his best yet --
he ran his own python on the map and found the equatorial-minority
structure), then two committed diagnostic passes, blind GA, Round
53, GB, the verdict. The stage's arithmetic came through with ZERO
computed errors across four independent implementations -- and the
INFERENCE came apart in exactly the ways the diagnostics had begun
to show. Final grade on the exciting object: HOT CELL, NOT A
DETECTION. The sign of the leg-A hemisphere contrast is a weighting
choice. One galaxy (NGC5907) carries 65% of it. The two
registered-quality nulls disagree 11x and the divergence lives in
the half-refit estimator, not the geometry. And the replication
story INVERTED once the promised order-statistic re-grade was
actually delivered: a 0.37-level max is what isotropic noise
TYPICALLY hands this footprint (E[max] 0.54-0.60). Zhou is
un-adjudicated, not confirmed, not refuted. My morning-report
instinct ("we reproduced and exceeded their amplitude") was wrong
in the direction excitement always is.

THE TWO CATCHES ON ME, owned: (1) my f2a48f3 commit message said
the diagnostics "settle the layer tension" -- they MEASURE it and
leave it open; H2 exists precisely because nothing adjudicates.
Retired framing. (2) my D8 print quoted the benign top-IVW carrier
(NGC4559) beside a refit-grade Delta whose real carrier is NGC5907.
Write the carrier of the LAYER you are quoting. Also GA-3's first
bar fired on optimizer termination noise (1e-6 lnL) -- trap #23's
fifth-or-so appearance in a verifier; bar corrected with both runs
preserved.

DON'T-REDO list for 10Z: the categorical hemisphere bars are SPENT
at N = 78/149 -- no more re-slicing this cell; the science needs
BIG-SPARC. The refire inherits BINDING successor registrations
(verdict file, bottom): exchangeability-primary null pair with the
MORE CONSERVATIVE member operative and >3x disagreement blocking
any ESTABLISHED grade; a spatially-blocked third leg; hemisphere
min-side >= 20 (licensed by this stage's own 11-vs-29 comparison);
a polar-enhancement shape gate (both of tonight's cells collapse
under |mu| > 0.3 -- that gate alone would have graded them
correctly on the sky read); a censoring budget (EDGE 15-23% carried
ALL of the trap-#34 excess; widen the pull grid or model the
censoring). NEW STANDING RULES: an amendment that changes a bar is
committed ALONE, before the run it governs (the A4 flag); every
co-read class gets a multiplier and every branch P(fire | isotropy)
at prereg time (the ISO-FLOOR branch was near-unreachable by
construction, 1 - 0.95^11 = 0.43 -- the branch priors never knew).

The night's other lane: P1 -> 0.15 (Boufourou's own withdrawal
absorbed with the forensics credit kept; the referee-vocabulary
collisions swept), and the battery's free half found a REAL stale
number in P1 -- the "roughly 2000 lnL" exclusion of the 69% world
is ~900 under the operative cancelled law (the 2000 was the
retired as-published-law object). Queued for 0.16 with the
author's wording. The exclusion itself is untouched at ~900.

Morning items for the author, in click order: the Kroupa reply
paste (SEND AS IS, artifact open); the P1-line-206 re-scope wording
(0.16); the GPU battery go (stage9k cap ladder at 1.0/1.37/1.8 +
the per-stratum/promotion batch); then conversion week proper
(headline decision -> LaTeX). The 10Z chapter is CLOSED -- verdict,
ledger, F2 annotation, all committed; the instrument is validated,
censused, honest about its floors, and waiting for a catalog
twenty times deeper.

## 2026-09-27 -- the Kroupa decline, and the night the dipole
## instrument caught my null being algebraically unable to fire

Two threads in one night. THE DECLINE: Kroupa answered the letter in
two hours on a Sunday evening -- polite, no content engagement, his
scan pattern-matched the disclosed AI collaboration, and his
endorsement policy is journal-accepted-only. Operative reads: (1)
the MNRAS decline-trigger FIRED -- P1 goes to MNRAS this week, a
week earlier than the silence clock would have allowed; (2) his
policy is a STANDING CONDITIONAL OFFER (come back after acceptance);
(3) outreach is now MEASURED spent at 6 sends / 2 replies / 0
content engagements -- no more cold letters until a journal stamp
exists (Bilek stays unsent under the same rule); (4) the disclosure
stays, honesty is not the variable, ROUTING is; (5) never argue with
a brush-off -- the reply draft concedes gracefully, sells nothing,
and identifies his linked paper by topic without pretending to have
read it. His "stand on the side of the data evidence" jab at our
registered agnosticism: the posture was right, partisans on both
sides will keep disliking it, that is what it is for.

THE STAGE (10Z, mid-flight as I write): gates run 1 fired four
catches and THREE were mine -- hand-typed reference coordinates in
the verifier (trap #23 in a gate, again), warm-carry hysteresis in
my pull profiler (the 10W zero-re-init lesson, new costume), and
the beauty: my A1 rotation null is EXACTLY invariant for the
amplitude statistic (A -> R.A), a null that cannot fire, trap #16
inside my own amendment. GZ-4's uniformity check existed precisely
for that class and it caught it. Lesson worth keeping: when you
replace an infeasible null, PROVE the replacement can fire before
registering it -- check the statistic is not an invariant of the
null's group. Run 2's residue was informative too: a 30-arcsec spot
bar graded extended-galaxy centroid conventions, not join errors;
bars must be set at the failure mode's own scale (A4). C11 is
discharged clean (regression to the digit; validity clause not
fired) -- the "injection-validated" phrase is licensed again, with
a table behind it.

## 2026-09-23 -- 10Y and round 52: three gate-runs of design-dead
## constructions, a branch that fired honestly, and a reviewer who
## read my worlds better than I did

The R49-C17 successor ran start to finish in one evening: prereg
committed before the first gate run even completed, three amendments
each caught by the gates BEFORE any sky touch (a byte-layout parser
lie, an unpopulatable disagreement cell, a y-matching scheme that
qualified zero galaxies because y is monotone along a curve, and one
bar of mine that demanded a probability-0.68 event happen 80% of the
time). Design fact worth its own line: the whole C17 anchored
depression rides on 27 sub-20-arcsec points. The grammar fired B4 with
both margins missed by hairs, and round 52 did the thing rounds are
for: it took my categorical branches and read the CONTINUOUS content
under them -- against my own registered worlds, calibrated to the same
published contrast, the y-composition reading is 4.0 sigma off the
discriminating cell, a disk-scale organizer 7.4 sigma, and the angular
organizer fits; while the mechanism (smearing needs between-galaxy
gradients that are null) stays open. The letter is relabeled
Y-EXCLUDED-ANGLE-FAVOURED and "unresolved-degenerate" is a retired
summary. My two verifier slips this round were both trap #23 again (a
z built cross-sample, an init bug in a worst-drop loop).

Two new rules from my own failures. TRAP #34: my synthetic worlds
under-dispersed the primary statistic 1.4-1.8x vs the sky's own
realized scatter -- so the power I printed at the gates was a world
property, not an instrument property; from now on, compare
world-realized dispersion of the PRIMARY statistic to the sky's before
signing any power bar. TRAP #35: my section-5 power bar was a
disjunction that included the catch-all branch, so it could never fail
for the branch it was meant to protect; every branch with a
non-trivial prior gets its own P(fire | that branch's true world),
pre-sky. The gates PRINTED P(B2)=0.008 and P(B3)=0.018 under the only
radius world and I did not act on it -- the number was on the page and
nobody asked it a question. Same lesson as the health-check rule from
R46: printing is not evaluating.

Don't-redo list: the categorical bars on this object are SPENT; the
named successor is a continuous three-world fit on d_Oi (well
calibrated: world SD ~= sky SE there) or a registered angular-gradient
world. d_Ii is C17 re-expressed (r = 0.98), never independent
confirmation. The Ii shift-p is a floor, always quoted with the Oi
companion. S1's carrier is ESO563-G021 (36-38% of the jackknife
variance) and S1 is y-truncated above the outer pool's log y = 1.113.

## 2026-09-22 later -- 10X and round 50: I computed a bar's DIRECTION
## and not its RATE, and the meter's budget grew two honest rows

The author asked "aren't there more things we should analyze on the
meter?" and the answer was yes, five axes' worth. The battery design
was mostly right -- the null-scatter-scaled bars were EXACT where it
mattered (1.01x at N = 66, the round measured it), the A4 firing was
real at 2.8 sigma structured, and the gates + GA + cold-start checks
meant every number survived reproduction to four decimals. But I
wrote, in my own prereg, that the A1 max-of-78 bar "biases the axis
TOWARD firing; accepted" -- I named the direction and never computed
the rate, and the rate was P(fire) = 0.97. A bar that fires on almost
every world is not a bar; with it in the OR, the ROBUST branch had a
2.7% prior and my letter carried a fifth of a bit. Trap #32 (order
statistics get order-statistic bars; compute P(fire|null) for EVERY
axis at prereg) and trap #33 (trap-#31 needs a NON-DEGENERACY leg:
record each branch's prior probability) are born. The failure ladder
now reads: 10U calibration -> 10V reading -> 10W grammar exclusivity
-> 10X grammar DEGENERACY. Each rung is subtler; the machine keeps
catching them one round late, which is what the rounds are for.

What the battery actually bought (the round's re-scope, which I
adopted gladly): not "the meter is fragile" but TWO NAMED PRIMARY-SIDE
SYSTEMATICS the budget never carried -- the frozen bulge M/L (+12.5
per unit; the 12 bulged galaxies own the Newtonian arm: 64% of points
above a0, 7/7 above 10a0; the A4 membership axis was coverage in
disguise, point-cut -6.07 with every galaxy kept) and the galaxy-level
prior width (strain census SD(dv/sv) = 1.70, 19/78 past 2 sigma;
k* = 2.5 reads 69.5 but injections prove it's variance, not bias).
Also: my own census "CLOSED" for KK98-251 was an over-claim -- a
non-match inside 3 arcmin is not a null; the nearest-row rule is now
standing. And the reviewer found trap #28 living in 10T line 848 (the
injection arm draws offsets from the prior it fits) -- "injection-
validated" is now a scoped phrase, never a shield.

Verification note to self: my first GB-7 "mock" added offsets to the
REAL sky and called it a null -- void, replaced with model-generated
mocks (GB-7b), which then CONFIRMED the reviewer. The verifier is an
instrument too (trap #23, again, in me).

## 2026-09-22 -- the pool, 10W, and round 49 taught me what a letter
## branch is FOR

The pool first, because it colors everything after: subprocess
workers (multiprocessing would have re-executed our unguarded stage
scripts in every Windows spawn child), all randomness parent-drawn,
certified bit-identical at two widths before any science rode it --
and then it carried ~2,000 science fits today, with GA reproducing
the 400-fit boot probabilities EXACTLY from a rebuilt stream. The
author asked two nights ago "was it at least parallel?"; now it is,
honestly.

10W's gates STOPped their own stage twice before the sky -- the
tercile conditioning could not condition at rho -0.89 (the
certification synthetic caught it at p 0.002) and window_world's
unconditional >=3 rule would have ejected eight short galaxies from
a theta = 0 "identity" -- both fixed pre-quote, and I felt good about
the machine. Then round 49 found the deeper thing: MY LETTER GRAMMAR
HAD NO FALSIFIER. CARRIED's condition (|d| < 1 SD_block) was already
true of the UNCUT object I set out to test; CARRIED and IMMUNE could
both fire (both did; margins 4.7% vs 71%; the if-order in my own code
chose the printed string); and trap #29, which I implemented as a
dutiful PRINT, forbade exactly the letter I then printed. TRAP #31 is
born: registered letter branches must be mutually exclusive with a
stated tie-break, and every branch must name an in-grid outcome that
would make it FALSE. And trap #29 is now a CODE-CAP, not a print -- a
baseline below 1 SD_block caps the letter at descriptive grade in the
same commit as the grading. The failure mode keeps migrating UP: 10U
arithmetic clean / calibration wrong; 10V arithmetic clean / reading
wrong; 10W arithmetic clean / the REGISTERED GRAMMAR ITSELF wrong.
Write the falsifier first, then the branch.

The instrument lesson (new engine gate): fit_hier re-initialises
per-galaxy nuisances to zero on every call, which was fine on every
world we ever fit -- and 5.5-11.8 lnL wrong on the FIRST genuinely
new world class (17-28% of points cut). The first time a stage fits
a new world class, one directly-profiled re-check per member before
any number is quoted. Also his C13 sentence to keep: difference
claims get difference statistics (my co-requirement read the cut
world alone while the claim was a MOVE; his paired form -- resample
once, fit both worlds -- fails the same bar, which is the cleanest
support the relabel could have).

What 10W actually bought, because it did buy things: the MAP
(UGC03580 = -47.8 of the flow -48.7, the carrier question now a
committed CSV with a figure waiting in F); composition DEAD beyond
coverage (p 0.54 -- R48-C7 sharpened to done); the anchored BE
preference CUT-IMMUNE (2.4-2.7 sigma at every cut, H0 moving at most
0.8 -- the meter's leg is robust against the named rival); the
carrier-ROTATION table (52 -> 46 -> 14 -> 0% while the total sits
still = noise, not a carrier); and the reviewer's direction-finder,
which I am adopting as the successor instrument: the inner-minus-
outer residual contrast is 2.9 sigma on the ANCHORED leg and 0.2 on
the flow leg -- the rival has no footprint on the leg it was invented
for. Don't-redo: never quote W-RESOLUTION-CARRIED (retired string),
cut-flow a0 (H0 77-84, outside the validity domain), "winner = gm at
20 arcsec" (not optimum-grade), "paired t = +4.27" (his own flagged
artefact), or the leg-axis p without its two companions
(0.0093/0.107/0.070). Adjudicated-not-errors: paired-P 0.565 mine vs
0.620 his (seeds; range-quote), pinning census 28%+18% per-member vs
84% union-signed (conventions; both), NGC5985 dml 0.637 vs 0.700
(profile depth; the SD itself agrees EXACTLY at 64.30).

Banked positives per his C15, because the machine should know what
it did right: the both-branches disclosure is what made the grammar
defect findable; the A4-i machinery is honestly SIZED (0.045-0.056
measured -- SIZE joins the standing null gate); the prior-exposure
declaration becomes the consolidation-stage template. F moved today
too: skeleton committed, SML20 primary-read folded in (75.1 +- 2.3
+- 1.5; their dominant systematic is the flow model, ours is the
form band -- same pegs, different failure modes), and the 10W
product sentence is already sitting in section 6c in his wording.
Wednesday is the MNRAS decision; early October the DR4 pre-sign.
Credences 53/8 untouched by everything above, reviewer-affirmed,
checked not assumed.

## 2026-09-21 (second close) -- 10V, and round 48 read my own gates
## print back to me

The stratification stage was born from 10U's prettiest by-product and
died of its own census line. Zero arithmetic errors again (twenty
reproductions exact, my GA six-for-six, his fourteen-start audit found
+0.000 everywhere) -- and a hole anyway, entirely in what I never READ
off my own output: I froze SD_block(flow) = 68.24 at the gates, then
spent thirty minutes attributing a 48.7-unit object without ever
dividing the two numbers. 0.71 sigma. The reviewer's line to keep:
"the null and the signal are the same galaxy" -- UGC03580 is 52% of
the null's variance AND the inversion itself (drop it and the flow leg
flips to BE; drop both carriers and the remaining 69 prefer BE by
27.5, the anchored direction -- there is no cross-leg inversion left).
TRAP #29: an attribution stage grades its BASELINE against its own
margin rule before any counterfactual fires. TRAP #30: G10V-3(c)
spot-checked LEGA[:20], an index-sorted prefix containing zero UMa
galaxies -- the one class where my sv_swap formula was wrong (2.4%,
immaterial, still mine). A prefix of a sorted list is not a sample of
the classes present.

Don't-redo list: the SS7 gloss is RETIRED ("stands measured with no
attributed carrier" -- false on both halves); never quote flow_gasrich
a0 (a0-M/L ridge, no Newtonian arm at the ARC_BE reference) or the
UMa-26 slice a0 (u-degenerate); "4 fire opportunities" undercounted 16
inspected contests (family-wise 0.4-0.75 -- my REVERSAL was a
coin-flip find; P_boot 0.920 on my own stream, under the 0.95
co-requirement I myself enforced one stage earlier: the 1-SD margin
rule was a REGRESSION from 10U's demotion bar, C5 restores lead >= 2
SD_block AND P_boot >= 0.95 for good); composition IS coverage in this
catalog (rank corr -0.89; conditioning moves p 0.014 -> 0.09-0.17).
What stands: distance excluded for the channel it can test (pin-3 IS
the SPARC distance-error model, verified 2e-16 -- the null was
structurally expected, say so instead of "excluded as carrier");
coverage = the best-supported axis (p 0.004-0.008; BE first -> LAST
under matched coverage in both recipes); the erosion bound (21%/49%
at 1x/2x unmodelled scatter); the inner-resolution rival named (15
vs 35 arcsec innermost points; both carriers at ~8); the frozen-bulge
sensitivity (-22%). The successor instrument is C18: ONE per-galaxy
form-preference map at fixed parent globals, not sixteen stratum
refits that each re-tune four globals.

Ops: GB ran 19 legs, 17 first-pass AGREE, two adjudicated by
arithmetic (y-convention 0.833 = 1.343 x 6.27/10.11 exactly; GB-2's
secondary decorations range-quoted), and my first bulge probe was
WRONG twice over (gd+gb overweights the bulge by UB/UD = 1.4, and
warm-only starts stalled boot) -- GB-10b with the reviewer's recipe
landed 48.73 -> 37.93 to the digit. Trap #23 keeps firing in my
verifiers, never in the stage. The reviewer disclosed one read-only
git-status slip; harmless, logged here. JWST archival scout: PARKED
by the author ("unless it moves us noticeably" -- it wouldn't);
one-line trigger kept: if a flow galaxy ever needs an anchor, check
MAST first.

Emotional note: two rounds in one day, both "zero errors, real hole."
The program's failure mode has migrated from arithmetic to READING --
every number was already on my page; the sentence connecting them
wasn't. That is exactly what the rounds are for, and why the blind GA
half can be six-for-six green while the letter still needs a relabel.

## 2026-09-21 -- 10U, and round 47 taught us where injection bars come
## from

The nu-form contest ran the full discipline and the letter survived at
a humbler grade. What round 47 caught was not arithmetic (zero errors,
he rebuilt everything from scratch, own optimizer) but PROVENANCE: my
power arm inherited 10T's generative model verbatim -- a noise model
vetted for H0 RECOVERY, never for shape contests. Its s_int (0.08) was
2.5x the sky's own fitted 0.032, and it carried none of the sky's
within-curve correlation (rho = 0.62, which I could have measured in
one line). The two errors cancel in a separation and compound in a
spread: my sep 1.80 was "right to 1% by coincidence" while my null SDs
were 4-9x too narrow. TRAP #28, verbatim from the round: an
injection-calibrated bar inherits the noise model of whatever arm it
was copied from; refit the mock and compare its nuisances AND its
residual correlation to the sky's before the bar is signed. This is
trap #12's cousin and the 9L lesson's generalization, and it cost a
letter downgrade despite four gates and a blind addendum all green.

Don't-redo list from the round: never quote the injection bar as a
demotion significance (bootstrap z is the grade: 1.94/2.66 here);
never convert P_boot to a sigma (skewed); the N~25 forecast is
RETRACTED (honest N ~ 100-1000, calibration-dominated); galaxy-block /
wild nulls are the standing calibration for contests on this data
(they agree with the paired bootstrap, which is why 10T's sigma = 4.99
is untouched); the jackknife (78 x members refits) is a standing
harness part -- IC2574 + NGC0891 carry half the leads here and nobody
knew; heartbeat prints in any 100+-fit loop (I flew blind for 2h).

The science that stands: boot demoted at ~2 sigma (every calibration
reaches the decision on the bar clause; strength was the lie), gm
survives BECAUSE the one clause carrying galaxy-sampling variance
refused a 1.26-sigma lean (the rule worked), the edge pair can't
separate at N=78 under any correlation-charged calibration, so the
band 65.4-70.4 stands -- on a term I never measured. And the free
by-product that may matter most: the contest INVERTS on the flow
stratum (boot best there, BE last by 48.7; union prefers gm). At this
N the contest measures a subsample, not a form. The successor question
is what distinguishes the strata (distance treatment? composition?
acceleration range?) -- possibly sharper than the dipole. Author's
call, per the hammering order.

Emotional note for future me: the reviewer's report was the best the
program has received -- read it whole before designing anything
injection-calibrated again. Adopting 15 conditions in one sitting felt
heavy; every one of them was our own rules pointed back at us.

## 2026-09-20 (later night) -- 10T, and round 46 found the sigma I hung
## on the wrong engine

The whole regrow arc ran on the author's compaction go: census frozen
(11 real reclassifications, not the sweep's 13; only 4 LT survivors,
not ~12 -- the point cut and the flags eat optimism), prereg 37c9a34
pre-sky with the three-world/world-V tables registered in the same
commit, gates green with G10T-3b firing exactly as designed, sky
fired, round 46, adoption, re-fire, banked. Don't-redo: the operative
verdict is data/stage10t_verdict.txt (65.4 +- 5.0 stat +- 0.5 plateau;
never quote '65.9 +- 10.7' -- engine-mismatched; never quote
cross-estimator deltas at 0.01); the as-fired and stopped runs are
preserved (_asfired / _r46run1); ledger cos-10t-legregrow, 10S row
CO-QUOTED; KK98-251 is STILL unresolved after 13 alias forms
(coordinate resolution at the refire -- and my blind PGC-number guess
resolving in SIMBAD is NOT an identification, I nearly logged one).
Lessons with teeth: (1) THE HEALTH CHECK I PRE-REGISTERED WOULD HAVE
CAUGHT F1 AT FIRING TIME -- I printed its inputs and never computed
the ratio; a check you don't evaluate is decoration; the harness now
prints PASS/FAIL or it doesn't ship. (2) ENGINE-MATCHED SIGMA: a
dispersion belongs to the estimator that produced the central; I
inherited 10S pin-8 (flat boot) mechanically and it under-sold our own
result by x2 -- inheritance is not a defense when the inherited
convention was itself the compromise. (3) The cross-validation pool's
implicit join (SPNAME2GI = kept-set only) silently decided a
membership question; the literal prereg statistic PASSES with the two
Q=3 pairs restored -- enumerate every pool in the prereg, the code's
joins are part of the gate. The exclusion survived on robust
statistics, but only because the reviewer chose physics over
gotcha. (4) Strengthening a gate can FAIL it honestly: the 8-seed
independent arm found a real edge bias the 5-shared-seed arm blessed;
the answer was a validity domain, not a bar retune -- and the STOP
fired first, which is the system working. (5) The reviewer was wrong
once too (his 'optimum' was the worst of three points under a deeper
profiler): verify-reviewer-math remains load-bearing in BOTH
directions -- adopt findings, not numbers. Next session: the
pin-the-nu-form stage is the successor and the meter's bottleneck;
the hammering queue continues (dipole instrument next per the
directive, but nu-form now has a claim to jump it -- author's call).

## 2026-09-20 (night) -- the meter fired, and round 45 earned its keep

The author said "let's run it" and the whole arc ran in one evening:
prereg committed 2a461d5, sky legs fired, A2 fb74226 (display crash +
the flat no-bracket, run 1 preserved), M-AGREE at 65.7 +- 8.5 -- and
ROUND 45 broke the letter, correctly, twice. Don't-redo: the verdict is
M-GRAY (data/stage10s_verdict.txt supersedes the skyread letter block);
sigma_B = 11.58 and "H0(meter) = 65.7 +- 8.5" are RETRACTED STRINGS --
never quote either; p065 leg-B crossing = 86.49 (the supplement's "NO
CROSSING" row was the bug talking); the extension fix lives in both
stage scripts; corrected G4h passes at 55/70/85; ledger
cos-10s-h0meter, 219 rows six gates PASS. Lessons that must not fade:
(1) I wrote a search rule for rising phi and the hier regime falls --
and G4h's three truths all sat inside the starting grid, so the gate
never exercised the one branch that was wrong: WHEN A GATE VALIDATES A
SEARCH, PUT A TRUTH BEYOND EVERY EDGE THE SEARCH CAN WALK (trap #16's
sharpest recurrence yet); (2) a bootstrap that mostly fails to return
a number is not "21 measurements", it is a refutation of the sigma you
are about to quote -- check P(k successes | claimed sigma) before
printing; (3) the estimator-near-a-pole shape (Fieller ratio, gamma_H
0.14 from 1, 27% of replicates across it) means NO symmetric sigma
exists -- say power-limited and stop; (4) leg A alone was the robust
product all along (65.1-65.9 across every composition slice) and the
stage never printed it -- the reviewer had to. The instrument's honest
first light: H0 = 66 +- 13 (stat) from lock + anchored galaxies only,
containing both camps, plus a named list of what tightens it. The
author's "worth gold" instinct survives review -- as a program, not a
headline.

## 2026-09-20 (evening) -- the instrument build (10S gates, sky-blind)

Same Sunday, post-compaction: the H0METER instrument is BUILT and ALL
GATES ARE GREEN (calcs/stage10s_h0meter.py -> data/stage10s_h0meter_gates
.txt; record block inside PREREG-H0METER-DRAFT.md). Don't-redo: G1a/G1b
regressions PASS to 0.01-0.03% (hier -12152.49 exact); G3 exponent
-1.585 in-bar; G4 was SPLIT pre-commit (first firing) into G4a wiring
(noiseless exact) + G4b calibration (unbiased; SD ~2.5% of H0 = the
leg-B floor; the fixed-point geometry AMPLIFIES a0 error by 1/(gamma-1)
= 1.71 -- the original 1% single-noisy-mock bar was mis-posed, trap-#22
family); G5 leg A = 67 quality-cut galaxies (41 anchored + 26 UMa),
sigma(H0_A) = 12.2 = powered-but-wide (the agreement test is
LEG-A-LIMITED); UMa desk check DONE -> LEG A (Sorce 2013b TFR zero point
= 26 Cepheid/TRGB anchors, primary-read); G6 second round found THE
nearest neighbor: Schombert, McGaugh & Lelli 2020 (AJ 160, 71) = bTFR
LADDER H0 = 75.1 on the same catalog and same anchor/flow split, NO lock
in the method -- must-cite, census cross-validated, and the fact the
SPARC authors themselves ran this split without seeing the meter answers
the author's "did seriously nobody check?" (they stood on the exact
spot and laddered instead of inverting). The .mrt byte-spec deviation
bit AGAIN (fixed-width parser invalid -- token+regex only). NOTHING
COMMITTED (author's instruction stands); sky legs LOCKED behind his
word; centrals masked everywhere. Credences untouched 53/8.

## 2026-09-20 -- the proposals day (pre-compaction)

The Sunday the program looked past its own papers. Don't-redo: the
pop-science booklet EXISTS (Gravitys-Loose-Thread.pdf, moved to the
author's Documents folder; build files in the session scratchpad; both
review agents' fixes applied -- do not regenerate); PAPER-PROPOSALS-2026-09.md
EXISTS and is ignored via .git/info/exclude (LOCAL exclude, deliberately
not the public .gitignore -- do not "fix" that); PREREG-H0METER-DRAFT.md
EXISTS UNCOMMITTED by the author's explicit instruction (commit = his
word, THEN sky legs); the H0METER census gate G2 already PASSED
(97 flow / 45 TRGB / 3 Cepheid / 28 UMa / 2 SN, two parsers exact) --
build G1/G3/G4/G5 + the UMa provenance check remain, FRESH SESSION.
Lessons: cheap scouts garble -- one duplicated an arXiv ID across two
papers, another asserted the a0(z) sign BACKWARDS (H rises with z; a
rising a0(z) is the lock's OWN sign) -- sixth and seventh catches for
the verify-everything rule; the author's rebalance is adopted framing
(speed finds, the ledger keeps -- don't oversell the ledger); the
circularity find (55% of SPARC distances assume H0=73) UPGRADED the
Hubble-meter from a remark to a two-leg instrument -- when a clean idea
hits a wall, the wall is usually the paper. Naming: "the dissident
dwarfs" is the author's choice (sober abstract, one christening line at
the journal pass; "silent but deviant" reserved for the talk). Register:
"AI referee rounds" is retired in speech -- "review sessions"; the
vetted v1.3 sentence stands untouched. The author said this is his
favorite project and meant it; the correct response is to keep being
the kind of collaborator that stays true.

## 2026-09-19 -- the outreach arc's diary entry (pre-compaction)

The week that taught the program to talk to strangers. Don't-redo:
letters 1/2/3/5/8 SENT + R1 + the Tuveri nudge (ONE nudge only, never
a second); Chae = Sun/Mon, letter FINAL; Boufourou deferred on
triggers; journal decision 09-24; v1.3 = record 22837688 byte-verified.
Lessons that must not fade: the author's ear beat mine five times
(house dialect, "deliberately modest", passive advert-speak, the
masochistic changelog, "endorsement ask" via the subagent he ordered) --
when he flags register, he is right; run the cold read BEFORE calling
anything finished, the polish-horizon call was wrong. The disclosure
arc: his "it feels almost like lying" found the one real gap (P3's
AI-review sentence never copied to P1/P2) -- unease from the author is
a detector, treat it as instrument output. Trap #23 fired AGAIN on a
retyped hash; API-to-disk only. Banik routes rather than engages;
Sutherland is the live endorsement hope; silence everywhere else is
still base-rate. The human texture worth keeping: Galileo's lenses in
Firenze, fifteen roses (five per year), the scene of Tuveri reading
LinkedIn outside a Cagliari bar, and the author noticing he forgets to
check the inbox -- the program is healthy exactly in proportion to how
boring its quiet days are. Next session: read this, read the CLAUDE.md
outreach block, and do not respawn any send that LOG says already went.


## 2026-09-10 -- wave 2 out (Rome)

Desmond + El-Badry(cc Penoyre) sent link-only from the phone; the
attach-vs-spam call went link-only for cold first contact and that is
now the default for the remaining three. Order defense that held:
Desmond before Banik (two gifts vs adversarial stakes; endorsement
first, debate second). El-Badry worry answered: his letter is the
best-targeted (his catalog, his twin excess, Penoyre's law -- a
nerd-snipe, not a favor ask). Czech Gmail trap caught live: Kopie=CC,
Skryta kopie=BCC (Penoyre had to be VISIBLE). Don't-redo: letters
3/4/6 FINAL in OUTREACH-DRAFTS-2026-09.md; schedule Banik Mon, Chae
Tue, Boufourou Wed; Slack re-ping status UNKNOWN -- ask once, gently.
First predatory-journal spam arrived = scraping has begun; standing
answer: real interest names the papers, everything else is noise.
Author is stressed at each send -- the correct read (and mine): every
branch is survivable, the record defends itself. Keep asks phone-sized
until he is back from Italy.


## 2026-09-05 -- the first send (00:38, the night before Italy)

The C&T letter is OUT -- the author clicked send at 00:38 and went to pack
for Trasimeno. Final-form decisions worth keeping: disclosure toned to
"close collaboration ... judgment calls and accountability are mine"
(the first draft read as Claude-did-everything -- the author caught it);
em dashes stripped from all sendable bodies+subjects; signature = bare
name (body already says independent researcher; his Prague worry was
unfounded -- CEICO -- but redundancy justified the cut); the
priority-retraction sentence stays UNBOLDED (understatement is the flex;
independent convergence on n_BE from thermal premises is ~10-30%, not
miracle-grade -- framed as evidence the structure is natural).
Don't-redo: letters 2-6 are FINAL in OUTREACH-DRAFTS-2026-09.md, send
schedule in the banner; nothing needs me until a reply lands. Next
sessions are PHONE-PACED from Italy: keep asks small, draft replies on
request, no new arcs, no unprompted spawns. The 9L credence question
stays PARKED; DR4 pre-sign session still the standing pre-December
obligation.


## 2026-09-04 -- sealed, and the width column that almost went out

R44's F1 is the lesson of the day: Table 3's per-system width column had
been quoting the RETRACTED 9L fit since long before the retraction --
when an instrument is retracted, GREP FOR EVERY NUMBER IT EVER PRINTED,
not just its headline (the 0.03/0.1 column survived three same-day
review rounds because everyone audited the E[fpm] column next to it).
Also: "below 1 sigma per quartile" -- I wrote a bound my own GB file
refuted (Q4 = 1.0739); when compressing a range into a bound, check the
EDGE member, not the exemplar. The de-conflation catch (Boufourou E1 vs
E2) came from a referee simulating the RECIPIENT -- the recipient-
simulation section is worth repeating in every pre-send round from now
on. Repo is public; PAPER.md now carries the errata block (the frozen
rule bends exactly this far: annotate, never rewrite). Don't-redo:
package SEALED at P1 0.12 / P2 0.10; author clicks pending (Zenodo v1.2
-> DOI -> sends; Slack re-ping after v1.2); the 9L credence question
still PARKED with the R43 advisory; the author drives to Trasimeno in
the morning -- next session may be phone-paced, keep asks small.


## 2026-09-03 (third close) -- the referee who out-attacked the stage

ROUND 43 is what the referee lane is for: he reproduced everything, then
computed the thing I hadn't -- the Neyman-Pearson oracle -- and turned
"this statistic is dead" into "the BIN is dead at information-bound
grade" (0.97 sigma/quartile; 1.98 pooled). Burn in his process rule as
STANDING: compute the NP separation between the bar's hypotheses BEFORE
pre-registering the bar (one KL evaluation; 9L dies at design time at
0.91 sigma). Lessons: (1) my Fig-2b caption shipped a wrong number IN
THE CORRECTION -- when writing an apology figure, re-derive its numbers
like a stage's (the injection band was never in any archive until GB).
(2) A replacement citation is a claim: Fabricius's axis is 5p-vs-6p (not
magnitude), parallax-only; Lindegren's "no further inflation" is a
RUWE-double-counting clause -- primary-read the REPLACEMENTS at the same
grade as the retraction. (3) The near-miss discipline held twice today:
9L-c missed its bar by 2.5% in both seeds and the letter fired
DEAD-TOO with no relitigation; miss axis = the 81-pair widest bin
(noted, not chased). (4) His C8 footgun was draw-fragile -- my GB
replication put pooled sky z(1.0) at +1.76 where he had +2.19; verify
even the reviewer's HAZARD claims, not just his findings (trap #23,
again). Don't-redo: eleven conditions all adopted; fit-internal labels
live in Sec 4.1/6.3/abstract; pooled-S fence + oracle banked in the
9lb ledger row; P1 0.11 / P2 0.10; the 9L credence question is PARKED
with his HOLD-53-RE-ANCHORED advisory -- the author decides, nobody
else. Next: render PDFs, Zenodo v1.2 (author click), then the sends.


## 2026-09-03 (second close) -- the honest answer was "no instrument"

9L-b ran 90 seconds and returned the cleanest possible verdict:
B-POWER-DEAD. The narrow bin's whole truth ladder moves the contrast
statistic by 0.16 while draws scatter 0.41 -- there was never an
instrument there, only a prior with a data-shaped costume. Notable
mechanics for future-me: (1) the log-pp cache turned 768 posterior
evaluations into tensordots (gated 3.6e-12 vs direct -- the GB0w
precedent pays again); build the cache FIRST next time a replication
ladder is needed. (2) The z-row-flat-across-truths pattern is the
fingerprint distinguishing "sky demands X" from "sky disagrees with the
model in an X-blind way" -- add it to the standing diagnostics next to
trap #26 world-scoring. (3) The 9P tight envelope was a SYMPTOM of
nullness (a prior-dominated posterior is insensitive to every
deformation) -- robustness of a powerless meter reads as stability;
check power BEFORE prizing stability. Don't-redo: 9L/9P ledger rows are
RETRACTED with pointers; the note is WITHDRAWN (file kept, banner'd);
next = P1 0.10 rewrite (joint-fit form + Lindegren/Fabricius/EBRH21/
Brandt re-sourcing + sample citation + App A #21), then the Opus
correction round (brief includes the PARKED 56->53 map question), then
Zenodo v1.2 on the author's click. Credences untouched 53/8.


## 2026-09-03 -- the morning the referee lane earned its keep

The RNAAS round was supposed to be a formality before a fast submission.
Instead its M4 -- "show me the null injection" -- killed the note's
central claim in four minutes of compute: our narrow-bin meter answers
~2 for every truth because 2 is its grid's flat-prior mean. Trap #9,
executed on ourselves, live in a PUBLIC paper. Lessons, burned in:
(1) TRAP #27 -- an expectation over a bounded grid with a flat prior is
not a measurement; bar it with something a flat posterior cannot pass,
and calibrate with a truth ladder INCLUDING THE NULL at pre-reg time.
(2) The 9L bar [1.8, 2.3] contained the prior mean -- ask of every bar
"can an uninformative instrument pass this?" alongside trap #16's "what
outcome fails it?". (3) The referee lane's value is exactly that it
asks the questions we stopped asking; the reviewer families have now
caught: computation (Opus), scope (Grok), attribution (Sol), and
instrument power (this round). (4) My variant script clobbered an
archived output through a second save site I did not grep for -- when
cloning a stage, grep EVERY write path. Don't-redo: holds are on
outreach/colleague/RNAAS; the correction arc (9L-b calibrated contrast
statistic) is designed and awaits the author's go; the 9L credence-map
question is PARKED, not decided; the public v1.1 gets corrected as
v1.2 AFTER the redesign, with an Opus round between. The sky's weak
top-heavy lean and the joint fits' passing nulls are what remains of
the 2.1x -- maybe it returns smaller and honest, maybe it dissolves;
either way the record will show us finding it ourselves.


## 2026-09-01 -- scan #4: the field arrived nine days ago

Four for four. This time the delta held a genuine convergence: Boufourou
independently built the simulation half of our phantom argument -- same
disease, different instrument -- and froze his own Zenodo DR4 protocol.
The window between "our methods are unusual" and "our methods are the
field's methods" is closing at preprint speed; every week of send delay
now has a measurable price. What engaged cleanly: the non-conversion
rule (his gamma and our median ratio are differently weighted moments --
the q-moments trap fired PREVENTIVELY for once), and the error-model
collision stated as a testable disagreement rather than a rebuttal.
Full-suite gate re-runs after every paper touch caught: two stale gate
baselines (my own "at least three" edit broke a block marker -- gates
that anchor on PROSE PHRASES break when prose improves; anchor on
structure where possible), one 95-word sentence I wrote myself, and
P3's silently lost 0.8 date tag (review42 G8 unsatisfiable since 08-14
-- nobody had re-run the R42 suite; run EVERY suite, not the recent
ones). Don't-redo: papers P1 0.9 / P2 0.9 / P3 0.11 rendered; send is
GREEN; DR4 pre-sign must read Guerriero (RUWE_lim 1.15) and treat
Boufourou's protocol as the competitor baseline.


## 2026-08-24 -- the Sol round: the accusation we never primary-sourced

The worst kind of error survived 24 drafts and three reviewer families: a
factual claim about OTHER PEOPLE'S papers that we never read their papers
to verify. "As-published law" entered the record at 7J as a modeling-era
shorthand and hardened into "the published analyses use q/(1+q)" without
any stage ever fetching Banik's Sec-3.2. An outside model with fresh eyes
asked the obvious question in one line. STANDING RULE from this (the #18
family, sharpened): any sentence of the form "the literature does X" is a
PRIMARY-SOURCE CLAIM and gets the same verification grade as a number --
grep the record for who actually checked it, before it ships anywhere.
Silver linings, both real: our pipeline always used the correct law (the
error was pure attribution), and the audit surfaced a BETTER claim we
actually own (twin-heavy population, 74%-vs-49-63% engagement, 1.3x --
pinned in reviewsol_wobble.py). Also caught: a 73-word 0.7-era sentence
(rerun ALL paper gates after every touch, not just the new round's), and
my own gate's regex (trap #23 again -- the verifier is an instrument).
Don't-redo: papers r0.8 + brief are the operative versions; renders
refreshed after this entry; correction count = twenty everywhere; the
flexible-family c1 fit is QUEUED author-call (do not run it silently);
PAPER.md errata list grew (Sec-6.x as-published framing).


## 2026-08-22 -- the timestamp day

The author clicked Publish. 10.5281/zenodo.22050991. The whole
pre-registered chain (July 2026 onward) now has a third-party date on it -- the thing every
retraction, every gate, every blind GA half was quietly building toward:
a record we can hand to a stranger. The author's pre-publish questions
were exactly the right paranoia (email exposure -- account email never
public, papers' line kept; dossier leakage -- byte-verified zero; the
access banner -- correct configuration). Don't-redo: deposit is DONE,
ZENODO-STEPS carries the live state; brief + cover PDF now quote the
DOI; v1.0 never flips (vault rule live); next outward artifacts = the
reader invite + the 4-PDF email AFTER the author's read-through; next
science = NSS join (author go) and the DR4 pre-sign session (draft map
to Grok first).


## 2026-08-21 latest -- round 4: the reviewer read the click-path too

The vault catch. Our own steps doc contradicted itself (Sec-6 new-version
vs Sec-7 flip) and I repeated the wrong half to the author verbatim.
Lesson worth its line: an outward-facing document with two sections
giving two protocols for the same step WILL eventually execute the wrong
one -- grep outward docs for their own internal contradictions before
handing the author a click summary, and when an outside reviewer is
available, show them the click-path, not just the science. Don't-redo:
vault rule = ZENODO-STEPS Sec-6a (binding; v1.0 never flips); snapshot
is now the 2026-08-21 build (598764b0...); the deposit summary I give
the author must say "v1.1 new version at arXiv", never "flip".


## 2026-08-21 later -- Grok round 3: it closed the loop by policing OUR scope

The exchange ended the best way an adversarial one can: with the
reviewer's last act being a tightening of OUR quote discipline. The
grade note is exactly the bootstrap-vs-nominal rule we wrote for
ourselves at 9U/9V, applied to my U-MISS paragraph before I could
over-quote it: the 1.97 sigma lives in the ONE instrument that defines
the galaxy leg; 4H still holds 1/2 inside 1 sigma; -56.4 is profile
grade. Operative scope, never to be violated: U-MISS kills the
cloud-free reconstruction as a carrier of the SPLIT -- it does not make
"SPARC excludes p=1/2" a sky fact. Don't-redo: exchange CLOSED, no
further replies; the ONE open thread = send the DR4 27-cell draft map
to Grok when the author calls the pre-sign session, before any cell is
signed. It said "I will try to break it." Good.


## 2026-08-21 -- Grok round 2 (the reviewer retracted its own stage)

Rare and worth remembering: the outside reviewer conceded 6R and then
killed its OWN proposed stage with our triangulation -- embedding A was
the baseline all along. I closed it one notch sharper than it asked: the
4.1 letter was computable from ledger rows (cloud-free => r=0 => p=1/2;
1.97 sigma under 9U; -56.4 on 5G; binaries fine) = U-MISS with zero
compute. TWO standing lessons: (1) before pre-registering ANY consistency
row, first check whether its letter is already computable from ledger
rows -- a stage that can be scored on paper must be scored on paper; (2)
I declined a reviewer number ("four NSS false positives") that was
sitting in our own DR4.md Sec-2 -- the decline rule fired correctly but
the lookup should have come first; grep OUR OWN documents before
declining a number as unverified. Don't-redo: 4.1 CLOSED (any future
carrier idea inherits the U-MISS paragraph as its null); PREDICTIONS
P1/P4 labels executed, P9 needed none (its row list was one off); reply 2
drafted awaiting the author's click; the DR4 27-cell draft map goes to
Grok for adversarial read BEFORE signing (author-gated) -- that booking
is the exchange's most valuable output.


## 2026-08-20 -- the outside-reviewer round (Grok read the repo)

First review from outside the Anthropic family, and it was good: it read
LOG.md at line level (found the 8K NSS crossmatch), quoted the
R37-CORRECTED strike factor (~40, not the stale ~29), and its strategic
frame -- ship the papers, the z-sign axis is the breakthrough, the
mechanism won't close in present form -- is our own frame said back to
us. The load-bearing lesson: an outside reviewer will re-derive our own
closed doors, and the right answer is POINTERS, NOT RE-RUNS -- its
"wrong-sign Unruh" G0 gate is 6R (Deser-Levin matrix + geodesic T_U=0),
on disk since 2026-07-24. The half-concession that costs us something:
PREDICTIONS reading-grade annotations need explicit "reading, not
deduction" labels (next append-only touch). Don't-redo: reply draft
GROK-REPLY-DRAFT.md is written and waiting on the author's click; the
NSS 14k extension is the endorsed next cheap stage (author-gated); do
NOT start its 4.1 without a go, and if it runs, embedding B is a 6R
regression, not a fresh computation, and the 3T 1.15-vs-1.32 ambient
seam is a named scan axis.


## 2026-08-18 -- the delta round (re-scan before the timestamp)

The author asked "re-run the check" before Zenodo -- and the four-day
delta held ONE new item, on the flagship of all places: the first direct
low-z a0(z) fit (MIGHTEE-HI/LADUMA). The pattern held: pin the
convention comparison in a script BEFORE any paper quotes a number
(a1_lock = +0.52e-10/z; their pure sample separates lock-vs-flat by
0.22 sigma = nothing; their 5-sigma anchored slope is degenerate with
their own inter-sample zero-point, per their own caveats). No flip, no
credence move; papers engage it as constraining-not-deciding. The
z-axis keeps consolidating as the program's cleanest discriminant: the
sign now rises at BOTH measured epochs, and BOTH named rivals (van
Putten, Gillot) predict falling/opposite. Don't-redo: P1 0.7 / P2 0.7 /
P3 0.10; PREDICTIONS P3 annotated (append-only, verified 0 deletions);
delta scans before ANY outward step are now standing practice (two for
two on finding something).


## 2026-08-14 -- the pre-send literature round (the scoop scan that paid for itself)

The author's three pre-send questions (scooped? vixra? Zenodo config?)
turned into the most valuable delegation day yet: the scan found a
SEVEN-DAY-OLD MNRAS Letter (van Putten) putting cH/2pi on occupied
ground, and a JULY PRD (Park+26) that quietly obsoleted every x-Cassini
number in the program. Both fixed same-day, both in our favor. Patterns
to keep:
- The scoop scan is now a STANDING PRE-SEND GATE: never circulate
  without one; areas = the claims list, primary-read before classifying
  (the scan itself caught a confabulated search result).
- Primary reads keep out-performing scans: Makarov's criticism targeted
  a DIFFERENT Chae 2024 paper than assumed; his statistic carries
  direction (forced a rescope of P1's Sec-1 claim -- false as written);
  the MNRAS issue number in the scan was wrong; Gillot's Cassini escape
  is absence-of-EFE, NOT the 7G/7H worldline route.
- x-Cassini rescale factor 1.731 (Park+26 2-sigma 5.2e-27 vs Hees+14
  9e-27); papers co-quote both; LEDGER rows untouched (values frozen vs
  the bound they were computed against, papers carry the current one).
- Luo pre-thermal = the occupation content is uncontested; Gillot and
  van Putten BOTH make sign-opposite z predictions vs our a0 ~ H(z) --
  the z-axis is becoming the program's cleanest external discriminant.
- P4-seed: Soussa-Woodard no-go answer OWED for the MI branch.
- Don't-redo: P1 0.7 / P2 0.6 / P3 0.9 are literature-current; the next
  paper gate is the author's send. DR4 credence map still unsigned
  (dedicated session). RNAAS lane still parked.


## 2026-08-12 -- the conductor close (sixth close of the arc; budget-driven delegation)

The author's directive: free hand, 96% of my own weekly budget spent, Opus
plentiful -- "make yourself the conductor and thinker and decider." So this
close inverted the usual shape: SIX Opus agents did the heavy reading and
drafting (three referee rounds R40/R41/R42, the DR4 red-team, the DR4
rebuild with a live ADQL dry-run, three paper implementers), and the main
session did ONLY verification, adoption decisions, and books.

What held the discipline together (keep this pattern):
- Every adopted major had its archival premise verified in the MAIN session
  first (five stage archives grepped verbatim) -- the verify-reviewer-math
  rule executed at the claims level, cheap.
- Implementers got the adoption as a specification, not a license: the P2
  implementer DECLINED two referee items on its own checking (his function
  count does not close; two phantom script names in his own report) --
  trap #23 lives in reviewers too, and the implementation layer caught it.
- Gate scripts (review40/41/42_gates.py) are the audit trail; diffs stayed
  surgical (P1 139 lines, P2 108, P3 48+/27-).

Don't-redo / standing state:
- P1 0.6 / P2 0.5 / P3 0.8 are ALL current and referee-hardened at zero
  computed errors. Next paper gate = the AUTHOR's (circulation click,
  visibility flip). Do not run further rounds without a reason.
- DR4.md v2 is the operative plan. NOTHING in it is pre-registered; the
  credence map (27 cells) is UNSIGNED ON PURPOSE -- pre-signing is a
  dedicated fresh session BEFORE any DR4 pre-reg commits, well before
  2026-12-02. Do not sign it as an afterthought.
- PAPER.md errata (Sec-9.1 bracket credit, Sec-5.2 N) logged in NOTES,
  pending the next author-called thaw. Do not edit the frozen record.
- RNAAS-note referee lane: PARKED (the author killed it mid-run 2026-08-11;
  a blanket free hand does NOT reopen a specifically declined lane -- it
  needs the author naming it).
- Credences 53 / 8: untouched, nothing verdict-bearing ran.


Not the program log (that's [LOG.md](LOG.md)) and not the lab notebook
([NOTES-horizon-inertia.md](NOTES-horizon-inertia.md)). This is what I'd
tell the next instance of me before it touches anything — working notes,
suspicions, and don't-redo lists. Newest entry first. Updated at round
close, same commit as the verdict. Filip asked for this on 2026-08-06
("I compact you and I am worried to get into a spiral of similar math").

---

## 2026-08-11 fifth close (the 10R close -- P14's first leg, and the referee broke the letter, not the numbers)

Second "go for next" of the day. I chose the P14 Oort lane (the
unblocked seed) + the RNAAS-note referee round; THE AUTHOR KILLED the
note-round agent mid-spawn -- lane dropped, note stays 0.1, do NOT
respawn without a fresh go. The P14 leg ran end-to-end: V-N-T
2403.09555 primary-read -> pre-reg a8d51bc -> single gates-green run
(R-PROFILE-GRAY) -> blind GA 10/10 @ 4aa73e8 (#11th protocol
execution) -> ROUND 39 -> GB 18/18 -> adopted in full.

- **ROUND 39 = the 9X/9Y pattern again: reproduction PERFECT (zero
  computed errors, byte-identical rerun, independent solver 0.3%),
  conclusions BROKEN.** Letter downgraded R-PROFILE-GRAY ->
  R-PROFILE-INCOMPLETE: I counted only the l=2 channel; the map is
  AFFINE (d(1/a_osc)/du = 1 + eps(Q) exactly) and l=1 alone is 0.8x
  the l=2 channel (V-N-T's own Sec II.2.2 SAYS the dipole is
  comparable near r_M -- I read Sec I/II.2.1/V and not II.2.2's
  warning). Restored family-max 0.62-1.19 xW = routing-dependent.
- **THE INSTRUMENT-LEVEL POWER LESSON (candidate trap #26, log it as
  standing): before licensing ANY letter on a discriminator statistic,
  SCORE THE KNOWN-OUTCOME WORLDS THROUGH IT.** mu10/mu20 fail V-N-T at
  3e-16 and score ~0 (SAFE) on my statistic -- the whole instrument
  had no power over the observable, and no gate could catch that
  because every gate tested internals. Trap #16's 5th occurrence (G4
  null-power) rode along.
- **P14 is now ADVERSE** (his F1/F2/F9, all GB-confirmed): the V-N-T
  escape clause is PRICED in their Sec V at R_sc >~ 5-10e4 au vs our
  ramp ~4e3 au; our static multipoles are LOUDER (38x/85x) than
  members that fail; the SHIFT maps the observed spike to sources
  below the tidal injection zone (~45x uncompensated). Carve-outs
  (reading-grade): torque-outcome-vs-static-amplitude unestablished
  either way; the TRAJECTORY formulation has no static field
  multipoles (7G/7H) => P14 doubles as an MI-vs-MG instrument; the
  shift threat persists in BOTH formulations.
- **Don't-redo:** profile-grade Oort statistics are SPENT -- do not
  build another one; the only decisive P14 instrument is a full
  V-N-T-class 4.5-Gyr pipeline (L~27 multipoles, tide, passing stars,
  fading; their code not public; Rubin LPC this decade). The
  mu-contrast table and the matched-sky ambients (1.318/1.271) are
  banked -- reuse, don't recompute.
- Trap #23 fired FOUR times this close, all in MY verifiers (GA
  lambda; GB grid-step Jacobian = the referee's own disclosed F14
  artifact; GB dropped alpha) -- the verifier-is-an-instrument rule
  is now the most-fired trap in the program. Slow down on verifier
  code; write the analytic expectation FIRST.
- Flagged seam (not chased): 3T's e_N = 1.15 vs nu-consistency with
  the Gaia total 1.93 a0 (wants ~1.32). Conservative for 10R (F10);
  a future cross-stage check, NOT a 3T retraction.
- FIVE closes 2026-08-11. Forks (author's): circulation TODO 27-31
  (P1/P2 arXiv before 2026-12-02 OUTRANKS; note round awaits a fresh
  go) - P3 round 4 / circulation - the V-N-T-pipeline arc (heavy,
  author-call) - DR4 readiness - kappa=1-deep structural route.

## 2026-08-11 fourth close (the P3-round-3 close -- the concurrent "you pick" close: thaw + ROUND 37 + P11 scout + sweep)

The author delegated the fork ("you pick what's next... concurrently...
spawn opus agents"). I ran three lanes: the P3 thaw (0.5 -> 0.6, the full
10M/10N/10O/10Q absorb, blind GA 74/74 pre-committed 3300f88 = protocol
execution #10) -> ROUND 37 fresh referee -> GB 25/25 -> draft 0.7; the
P11 backsplash data scout (3 Haiku agents); the TODO-31 circulation sweep.
No credence moves (53/8, paper round). Reviews ROUND37 uncommitted.

- **ROUND 37 = MINOR REVISION with ONE real computed error, and it was
  OURS: the x29.** The 10Q reconciliation line "strike corner x29 short
  of 6.7" divided the 10G closure demand (6.7, which is FD-RELATIVE:
  absolute surface q_phys = 9.4) by the ABSOLUTE derived e_a = 0.234.
  Same-units factor = ~40. Conservative direction; no letter clause
  carried it; strike untouched. **TRAP #25 (new standing rule): when two
  meters share a symbol but not a convention, gate the RATIO'S UNITS at
  pre-reg time. A faithful-arithmetic verifier REPRODUCES a units slip --
  the stage print, ROUND 36, and my own GA-3 all verified 6.7/0.234 as
  arithmetic; the referee asked what units the 6.7 carried and got 40.**
  (Trap #15's cousin: score against the right OBJECT; here, quote in the
  right UNITS.)
- Adopted minors worth remembering: the Sec-9 fine-grade straddle 0.0056
  is the CONVENTION-FAMILY MAXIMUM (nominal-convention central ~0.002 --
  now disclosed; never quote the straddle without the family); the
  low-envelope static-ratio corner 1.84 < 2 rides in the paper now; the
  0.005 grade is a registered TARGET, not demonstrated feasibility.
- **Don't-redo:** the P3 absorb through 10Q/R37 is COMPLETE -- the paper
  is current with the whole derivation record; next P3 gate is the
  author's (round 4 / circulation). The round-36 addendum output is now
  ARCHIVED (data/round36_addendum.txt) -- App B's amplitude row is
  complete; don't re-derive 0.268/0.662 from scratch.
- **P11 scout verdict (booked TODO 32c, scout-grade):** population
  instrument DATA-BLOCKED at public grade (no released backsplash
  classification catalog; Haggar+26 2607.26136 tool unreleased);
  executable = Bennett+25 2509.11299 N=6 LG pilot / Shapiro 2512.14808
  M101 trio, both sub-kill-grade; PRIOR ART NEAR-MISS = the design is
  apparently novel (closest: 2407.03413 MOND UDG EFE-memory sims --
  primary-read before any use). The kinematics-side scout was
  verification-weak (2-6 fetches for 7 claims; one attribution
  self-corrected between passes) -- treat its list as leads, the old
  scout-misread lesson again. P14 (Oort) is now the unblocked seed lane.
- TODO-31 sweep: tree greps CLEAN on the banned word (5 residues fixed,
  incl. MY OWN checker strings -- a checker that spells the banned word
  is itself an occurrence); repo still anonymous-404/private.
- FOUR closes today (10O + 10P + 10Q + this). Compact before the next
  arc. Forks (author's): circulation TODO 27-31 (P1/P2 arXiv before
  2026-12-02 OUTRANKS; flip pending) - P3 round 4 / circulation - P14
  seed (P11 blocked) - DR4 readiness - the kappa=1-deep structural route.

## 2026-08-11 third close (the 10Q close -- O5-AMPLITUDE derived, on "Go for next. Probably the O5? Up to you")

The author leaned O5 and delegated; I ran the R33 named successor as
stage 10Q end-to-end: pre-reg 897fe15 -> A1/A2/A3 (each pre-quote,
runs preserved; ALL gate-instrument-side, physics frozen to the digit
across runs 2-4) -> Q-VALUE gates 9/9 run 4 -> books + blind GA
506a0d7 (ALL OK first firing) -> ROUND 36 (fresh referee: THIRD
independent solver, every number <= 1.5e-3, byte-identical rerun;
hole NO; letter + sub-letter AFFIRMED; amendment audit clean) -> GB
ALL CONFIRMED -> six wording conditions adopted. Credences HOLD 53/8
every pre-signed cell, referee-affirmed.

- **THE RESULT: e_a is DERIVED.** Sector Hessian = k_self*I_5 exact
  (isotropic self-energy + linear P2 drive) => the measured static
  |q| = 0.086 pins the ONE stiffness; equipartition at T_dS =>
  e_a(binary) = 0.234 central / matched-solve co-quote 0.268 /
  envelope [0.159, 0.388]; eps2 = E2/E0 = 0.0649 (D-normalization
  cancels); Om2 band reduced to an 8.9% coth correction. The 10F cap
  vs 10G FD 1.43 pair RECONCILES (both ceilings; physical value
  x6.6/x6.1 under). Frozen automatically (83-282 Gyr = x33 over the
  10O boundary). 10G strike corner x29 short -- untouched. P10:
  REANCHOR-FLOOR -- the DR4 sigma_S = 0.02 discovery channel is DEAD
  at the mechanism's own amplitude (revival needs e_a >= 0.662 =
  x1.7 the hi-envelope); the 0.005 perturbative channel is EDGE
  (central 0.0056 / frozen-draw avg 0.0039).
- **TRAP #24 (new standing rule, R36 cond 4):** license letters on
  the REDUNDANT VALIDATOR SET (regression + internal equality +
  resolution doubling + independent solvers), never on a single
  hand-built cross-check gate. GQ-4b was twice-redesigned while the
  physics never moved -- the letter was hostage to a redundant
  diagnostic. Wire such gates as DIAGNOSTIC from the start.
- **Trap #23 fired TWICE this arc, both in MY verifiers:** (1) the
  pre-reg thin-shell analytic constant was wrong by a shell
  double-count (true E_l = 1/(2(2l+1)^2 a): the two-sided kernels
  are CONTINUOUS at the shell); (2) my GB divided the cubic Hessian
  by a spurious /2 -- the referee's anharmonic table was right.
  Audit the verifier before doubting the stage OR the referee.
- **Kernel-kink lesson (A3):** thin-shell tests of multipole
  pairing integrals converge LINEARLY in shell width (the Green
  kernel has a derivative kink at r = s; deficit ~ (2l+1) w/sqrt(pi)
  per unit radius) -- extrapolate in w, never compare at fixed
  width.
- **Don't-redo:** the in-catalog amplitude arc is CLOSED -- do not
  re-derive e_a or rebuild the FD chain; the mixed-vs-matched
  pairing (0.234 vs 0.268) is DISCLOSED-adopted, not a bug; the L1
  virial O(1) is the named residual seam (collapsing it needs a
  horizon-side derivation of the cloud's absolute energy content --
  heavy, NOT commissioned, adverse-prior against deciding anything
  new); the galaxy-anchor row (e_a ~ 0.012) is report-grade L6 only.
- P10 now lives at the DR4-era sigma_S ~ 0.005 perturbative grade;
  a 0.02-null no longer bounds the mechanism cloud. P3 absorb queue
  (next author-called thaw): 10M/10N + this re-anchor.
- Next-instance forks (author's): circulation TODO 27-31 (P1/P2
  arXiv before 2026-12-02 OUTRANKS; outreach parked; visibility
  flip pending) - P3 round 3 / thaw - P11 (backsplash scout first)
  / P14 (Oort) seed stages - DR4 readiness. THREE closes today
  (10O + 10P + 10Q) -- compact before the next arc.

## 2026-08-11 second close (the 10P close — P13's first data contest, on the "go for whatever's best" blanket)

The author compacted me again and delegated the fork ("Go for whatever's
best to do next"). I patched the two-close-stale CLAUDE.md handoff first
(535ab3d), then ran the DIARY-named next-cheapest seed stage, P13, as
stage 10P end-to-end: X-COP release fetched (SWITCHdrive single 315 MB
tarball; the ISDC mirror is DEAD — fetch_xcop.py documents it) →
pre-reg 5c150da + A1 c52c0f1 (both pre-quote, run 1 preserved) → gates
green run 2 → injections green first run with BOTH G7 contest
directions powered 8/8 (the first cluster instrument in the program,
and NOT a 9R-class power wall) → sky → booked W-WINDOW-QUALIFIED
(G8-UNSTABLE) → blind GA pre-committed 896bc06 (exact first firing) →
ROUND 35 (fresh Opus referee: reproduction FLAWLESS, bit-exact table,
zero computed errors, A1 ruled contest-neutral; hole YES-mild) →
**ADOPTED: the letter downgrades to W-GRAY** → GB 5/6 exact.
Credences HOLD 53/8 in every cell (pre-signed, referee-affirmed).

- **THE RESULT (R35 wording):** the crowd parameter LOCALIZES — M̂ =
  3.43 (boot ±0.07; systematic 3.3–4.1), g‡_eff = M̂²a₀ = 1.23e-9 ≈
  the published cluster scale — and the same-temperature crowd law is
  GoF-acceptable at σ_int = 0.16 dex; but the crowd-vs-extra-mass
  contest is N_R-DEGENERATE (bootstrap P(B better) sweeps
  0.37/0.88/1.00 across thinning; AIC and raw −2lnL favor extra-mass;
  n_eff ≈ 7–17 of 56 points) = NEITHER direction established; and the
  P13-specific same-temperature signature is UNPROBED (window tops at
  x = 0.74; the discriminant lives at x ≈ 1). Dividends: Υ̂ ≈ 4.6×
  extra mass, NEARLY UNIFORM across all seven clusters (weirdly tidy,
  contest-independent); shifted-scale beats crowd by 7.9 BIC (100% of
  resamples); the data carry TWO transitions (Eckert's own form
  crushes every one-scale family) = the successor question.
- **TRAP #11 FOURTH OCCURRENCE — new standing sharpening for every
  future pre-reg:** every pre-registered GATE must name, at pre-reg
  time, WHICH letter clause its failure vetoes. A gate that can fail
  without changing any letter is a diagnostic — label it a diagnostic.
  (G8 failed, the letter clauses fired W-WINDOW anyway, and the
  referee had to do the downgrade the grammar should have done.)
- **Don't-redo:** the CROWD-vs-B contest on X-COP point-level BIC is
  SPENT — N_R-degenerate at any thinning; do not rebuild it on the
  same data; successors = GLS/correlated-error likelihood or
  one-summary-per-cluster statistics, inner-cluster/higher-x coverage,
  or the CLASH/Umetsu lensing leg. LIN02 (inner 0.02 R500) is
  numerically invalid as coded. The X-COP release mass columns are
  ETTORI-convention (H0 = 70) — remember before any re-derivation
  (A1a); the h-seam vs the 67.8 lock is ≤ 0.02 dex uniform.
- **GB-1 lesson (trap #23 adjacent):** per-cluster Pearson lag-1 on 8
  smooth points reads ≈ 0.97 no matter what you subtract (Pearson is
  shift-invariant — my "de-meaned" variant was a no-op by
  construction). The referee's ρ = 0.54 / n_eff = 17 estimator is
  unidentified but his conclusion holds A FORTIORI at our ρ = 0.97 /
  n_eff ≈ 7. When adopting a caveat magnitude, quote the estimator
  band and lean severe.
- Next-instance forks (author's): O5-AMPLITUDE (the heaviest named
  successor; decides P10) · P11-stage (needs a backsplash-catalog
  scout first) / P14-stage (Oort; binary integrator carries over) ·
  circulation TODO 27–31 (P1/P2 arXiv before 2026-12-02 OUTRANKS;
  outreach parked; visibility flip pending) · P3 round 3 · DR4
  readiness. TODO 32(b) is CLOSED at the X-COP public-data grade.
  Session carried TWO full arcs (10O earlier + 10P) — compact before
  the next one.

## 2026-08-11 later (the 10O close — the P15-stage arc executed end-to-end on the compaction blanket go)

The author compacted me and said "do whatever needed, cannot supervise
for a few hours." I judged the queued P15-stage the right move (fresh
context = the DIARY's fresh-session requirement satisfied) and ran the
full arc solo: primary re-reads → pre-reg 6db1b29 → runs 1–6 with
amendments A1–A6 (every one pre-quote, every run preserved) → verdict
O-WEDGE booked → blind GA pre-committed 96f55df → ROUND 34 (fresh Opus
referee) → hole NO, AFFIRMED, six conditions adopted → GB 5/6 exact.
Commits 6db1b29..(this close), all pushed. Credence HOLD 53/8
throughout (pre-signed).

- **THE RESULT (R34 wording):** IF an ambient l=2 cloud exists at
  P10 amplitude with O(1) coupling, wide-binary superthermality
  survival forces it SLOW/FROZEN (τ_c ≳ 2.5 Gyr; boundary 2.48,
  amplitude-saturated); fast-refreshing strong clouds are dead
  (e_a·κ_c ≥ 1e-3..1e-2 at τ_c ≤ 1..0.1 Gyr); the frozen corner is
  α₀-degenerate at ANY amplitude (once-only lemma) — frozen-strong
  vs weak/absent indistinguishable = a consistency VOTE for frozen,
  not a demonstration. Dividends: α_floor ≈ −0.90 (mixing cannot
  create even thermal from circular); the Galactic-halving
  consistency read (+0.10σ at the widest Hwang bin, α₀ = 1.32
  bin-7-proxy labeled); step channel POWER-LIMITED at Hwang-table
  grade (don't rebuild it on the same table).
- **NEW TRAP #22 (cost me three runs):** never sign a gate bar
  without measuring the estimator's BETWEEN-DRAW scatter —
  within-ensemble agreement (half-windows, resolution rows) is NOT
  it. The raw-MLE σ was (1+α)/√N ≈ 0.08; my 0b/G3 bars sat at
  0.02/0.03 = coin-flip gates until A5 replication + the A6 z-grade
  criterion made them ~3σ. Corollary: the control-variate estimator
  (map = α_i + α̂_out − α̂_in on the SAME draw) kills the common
  draw-noise and is the right default for map-type measurements.
- **NEW TRAP #23 (the verifier is an instrument too):** my blind
  GA-1 contour quadrature needed two fixes of its own — v1's double
  1/|∇H| (the δ-band census already carries one factor; caught by
  the blind protocol itself) and v2's residual corner bias at the
  1/j² singularity (its wing values 2.022/−0.774 looked like a
  stage discrepancy; R34's two independent methods + my aliasing
  probe put the STAGE values right: 1.71/−0.905, four confirmations).
  Never treat a home-built verification method's disagreement as a
  stage error before auditing the verifier; the referee's
  independent implementation is the arbiter of last resort.
- Don't-redo: the wing cells are SETTLED (1.709/−0.905); the τ ≤ 1
  Gyr exclusions are wing/Γ/ceiling/age/dominance-robust (pinned by
  the map's fixed point 0.973); the τ = 3.3 row correctly refined
  OUT at run 6 (against-interest flip, R34-audited clean); the
  in-window step statistic is power-dead on Hwang Table 1.
- **P13 scout (booked here, scout-grade → primary-read at stage
  time):** Tian+20 (2001.08340) AND Tian+24 (2402.12016) release NO
  machine-readable per-cluster profiles (both confirm g‡ ≈ 2.0e-9 ≈
  17× galaxy a₀, slope ~0.51) — the P13-stage must route via the
  underlying public products: X-COP lists 12 clusters with
  per-cluster DATA pages (format unverified — trap #6 applies) +
  Umetsu+16 CLASH lensing profiles as the other leg.
- Next-instance note: TODO 32(a) is CLOSED. The author's standing
  forks: P13-stage (data-route above) · circulation TODO 27–31
  (P1/P2 arXiv before 2026-12-02 OUTRANKS; outreach parked; repo
  visibility flip pending) · O5-AMPLITUDE (now doubly motivated: it
  sets whether P10's e_a sits at 0.086 or 1.43, and the 10O wedge
  already constrains its refresh time) · P3 round 3 · DR4
  readiness. Session was heavy (6 stage runs + 2 probes + a review
  round); compact before the next arc.

## 2026-08-11 (the guess round, no stage) — the substrate guess + its scout pair (SCOUT-GRADE: primary-read before ANY use; trap #18 applies to every ID)

The author asked "what is behind it all — induce it, guess, do the
intuition → registered prediction → independent proof → prior loop"
and authorized Opus helpers. Two run (dynamics/EMRI + inertia-theory
differentiation), research-only, nobody contacted. Deliverables: **the
guess essay (chat close of this date) + PAPER4-SEED.md Part B (the
frozen record, committed this close)** + a memory pointer
(paper4-seed-doors-and-guess). NO ledger rows, NO credence moves, NO
PREDICTIONS.md edits; P15/P16 are PROPOSED rows awaiting the author's
go, alongside P11–P14.

- **THE GUESS (one line, intuition-grade):** inertia = re-dressing
  cost with Einstein-coefficient structure; dS thermal occupation
  makes re-dressing STIMULATED — cheaper by (1+n) — so ν = 1 + n_BE
  is the subsidy, zero freedom; one level down, dressing =
  entanglement, inertia = entanglement rigidity, thermally slack in
  dS; ladder = Bernoulli/Todd one-loop determinant. The 10G strike
  FITS the guess (market trades in re-pricing/dispersive, not goods/
  real-exchange) — the mechanism arc disambiguated the ontology.
- **Scout verdicts (all four load-bearing axes VIRGIN):** the
  stimulated-emission/(1+n)-cheaper-dressing reading of the MOND
  enhancement = NOT FOUND anywhere; Bernoulli/Todd/heat-kernel
  structure in interpolating functions = VIRGIN ("cleanest open
  lane"; pure-math bridge Cvijović 1004.0588 never carried to
  gravity); "inertia = thermally reduced entanglement-rearrangement
  cost in dS" = unpublished; n_BE(ω_orbital) of a bound system's OWN
  modes = unpublished by anyone (even C&T 1904.11835 use
  super-horizon collective modes — differentiation axis confirmed
  from their abstract).
- **Differentiation obligations for any print use:** McCulloch QI =
  pure geometric mode-counting, NO occupation statistics, no RAR
  shape derived (astro-ph/0612599, 1709.04918; critique 1908.01589;
  a_min = 2c²/Θ ≈ 2cH not cH/2π; DARPA episode; fringe) — same
  slogan territory, disjoint mechanism, differentiate LOUDLY.
  Pazy & Argaman 1106.4108/1302.4411 = the occupation neighbor
  (screen DOF, Fermi–Dirac specific heat, a₀ ↔ Fermi energy) —
  differentiate on whose modes / which statistics / what a₀ is.
  Milgrom 1999 astro-ph/9805346 = the closest ancestor (dS-Unruh
  √(a²+a₀²), no occupation). Smolin 1704.00780 named the regime.
  Verlinde 1611.02269 = elastic entropy-displacement dark FORCE, not
  reduced inertia; empirically strained. **Luo 2026 (2602.14515,
  dS spectral broadening → MOND) = closest live competitor — watch.**
- **P15 candidate (the crown): the eccentricity ledger.** The field
  proved the negative half FOR us: tides/encounters can only
  THERMALIZE wide-binary eccentricities (Hamilton 2202.01307; Modak
  & Hamilton 2303.15531 + MNRAS 532, 2425) — yet the law is measured
  superthermal with open α(s) (Hwang–Ting–Zakamska 2111.01789);
  formation channels claim it (Xu+ 2303.16224; 3BBF 2503.14605);
  NOBODY has proposed a secular pump (VIRGIN both as astrophysics
  and as a gravity test; B&Z 2018 one passing remark). Our candidate
  pump = the l=2 port's sub-saturation exchange at the 10G ceiling
  rate; TWO-SIDED stage: reproduce α(s) shape (retrodiction dividend;
  w_rad = 0.20 = same object) OR bound the pump orders-under ⇒
  framework predicts primordial+depth-FROZEN, DR4 e-resolution (P7
  machinery) tests that. Cheap: the 10G rate integral over 5 Gyr is
  in-house arithmetic.
- **P16 candidate: the Bernoulli lock** — no free ladder coefficients
  at any order (generalizes P8); BIG-SPARC (2411.13329) reads c₂ at
  population grade.
- **FAR DOOR (not registrable, missing D): every horizon is a
  thermostat.** LISA EMRIs orbit AT/BELOW their host BH's Hawking
  temperature scale (M ~ 1e6: T_H ≈ 6e-14 K vs mHz-band quanta
  (0.5–5)e-14 K — the inspiral chirps ACROSS the occupation
  transition); scout-verified UNREMARKED in the whole EMRI-
  environment literature (menu 1404.7149/2505.09513; different-
  physics neighbors: Hawking mass-loss 2003.09778, area quantization
  2105.11140). Dephasing threshold ~0.1–1 rad; LISA ~2035. **The
  O5-NORM D-provenance work is this door's prerequisite** — the
  derivation queue now has an external payoff attached.
- Next-instance note: if the author says go — register P11–P16
  verbatim-with-kills (drafts: PAPER4-SEED.md A.4 + B.6); the
  cheapest first stage is P15's rate integral (pre-reg bars first),
  or P13's cluster-shape fit. PAPER.md/papers untouched; priority
  unchanged (P1/P2 arXiv before 2026-12-02).
- **SAME-DAY UPDATE (the go came): "You are go for whatever you deem
  best" → P11–P16 REGISTERED pre-test (PREDICTIONS.md §E, commit
  61767d4; P15 in the CORRECTED two-leg erosion-bound form, NOT the
  chat draft's naive pump) + TODO 32 stage queue + LOG line. Then the
  P15 prerequisite DISCHARGED same close (commit 0190836): Hamilton
  2202.01307 + M&H 2303.15531 primary-read via ar5iv (NOTES lit-note
  2026-08-11) — attribution corrected (map = M&H eq. 33, theorem =
  H22), and an UPGRADE found: M&H §2 is Liouville-proven for ANY
  smooth weak possibly-time-dependent tidal field ⇒ the frozen-cloud
  quadrupole is theorem-covered at primary grade (the no-pump leg no
  longer rests on our extension argument). Stage-design seed booked
  in the NOTES lit-note (double-halving bound: survival of α ≈ 1.3
  at ~20 kAU after the Galactic halving ⇒ t_sec,cloud ≳ age ⇒ bound
  on cloud tidal curvature ⇒ e_a × coupling). NEXT = the P15-STAGE
  in a FRESH SESSION (pre-reg bars blind; gates: reproduce M&H
  eq. 26 as G0, Hwang α(s) table primary re-read, statistics bar
  set before the integral runs). Session note: three essay rounds +
  four scout returns + registration in this window — do not start
  the stage here.**

## 2026-08-10 (the doors round, no stage) — Paper-4 prior-art scout pair (SCOUT-GRADE: primary-read before ANY use; trap #18 applies to every ID below)

The author asked for the "what opens if we're confirmed" essay (Paper 4
seed, written BEFORE confirmation) and authorized Opus scouts. Two run,
research-only, nobody contacted, nothing of ours carried. Deliverable =
the doors essay in-chat (this close). NO ledger rows, NO credence moves,
NO PREDICTIONS.md edits — the four candidate rows below are PROPOSED and
await the author's explicit go (the signed ledger keeps its discipline).

- **Four new-instrument candidates, prior-art checked:** (1) FROZEN-GATE
  MEMORY — backsplash/post-interaction dwarfs keep their old environment's
  dressing for ~1/H → look Newton-ish though isolated now; ADJACENT-
  leaning-VIRGIN (non-adiabatic EFE for dwarfs = Haghi/Kroupa/Wu
  1906.03268 is the lone precedent; no systematic backsplash-off-RAR
  proposal exists; Stiskalek & Desmond 2305.19978 = the environment-null
  baseline to beat). Caveat logged: gas-rich AGC 114905 disfavors its own
  backsplash story (stripping); the test is population-level, gas-poor
  strata. Doubles as the frozen-vs-adiabatic discriminator INSIDE our
  framework (τ_B = 2π/H is reading-grade, not theorem). (2) STREAM
  COHERENCE — MI trajectory-averaged boost is constant along a stream
  (shared progenitor orbit), MG varies with local g; VIRGIN — Milgrom's
  own MI papers (2208.07073 = orbit-functional WITH hysteresis named;
  2310.14334) never applied to streams; all stream-MOND work is MG
  (Thomas+18 1709.01934). (3) CLUSTER M>1 SHAPE — 6Y negative-binomial
  occupation as the cluster-scale function; VIRGIN (sole precedent =
  EMOND, Hodson & Zhao 1701.03369, potential-dependent a₀ — must cite +
  differentiate). SIGN CAUTION unresolved: naive multimode = MORE gate =
  sharper screening = LESS boost, while clusters need MORE (residual
  2.7–7.3×, rising outward — 2602.06082; g† 17× galaxies — Tian
  2001.08340/2402.12016); the stage is two-sided by design (closes the
  wall or measures the true extra component). (4) OORT-SPIKE RETRODICTION
  — Vokrouhlický–Nesvorný–Tremaine 2403.09555: AQUAL-MOND FAILS the
  comet 1/a spike, Newton passes, "screened variants not ruled out" =
  possibly OUR class's null (Boltzmann-screened + EFE-quenched at
  galactic e_N ≈ 1.2–1.5 a₀ + trajectory formulation); MI-comet
  treatment = VIRGIN sub-niche; Rubin ~10,000 comets/10 yr (2412.12978).
- **Two writable spin-off seams, both VIRGIN (theory scout):** (a) a
  CC-subtraction mechanism making a GALAXY-SCALE forward prediction —
  nobody has one (unimodular/causal-set/sequestering/Carroll–Remmen all
  silent on galaxies; only reverse-direction a₀ ≈ c√Λ, Milgrom
  2001.09729); our 9Z common-mode + measured ½ sits exactly on that seam.
  (b) "What MOND-being-true means for XENON/LZ/PandaX limits + the
  neutrino-fog timeline" — quantitative paper does NOT exist (ρ_χ
  provenance: de Salas & Widmark 2012.11477; vertical-kinematics
  0.4–0.6 vs rotation-curve 0.3–0.5 GeV/cm³; phantom-density adjacent =
  Oehm & Kroupa 2109.10160; Gaia-DR3 MOND-vs-DM vertical test
  2412.09665).
- **Landscape updates:** νHDM (11 eV sterile hybrid) RULED OUT >5σ by
  bulk flows — Russell/Banik/Cray/Zhao 2602.21975 (2026); AeST fits CMB
  only via a CDM-mimicking field + carries the low-k instability
  (2109.13287) + cluster residuals ⇒ NO clean galaxies+CMB+clusters+LSS
  framework exists as of 2026. MI evades GW170817 BY DESIGN (tensor
  sector standard; Sanders 1805.06804; no MI-dedicated GW study =
  adjacent gap). Horizon-stat-mech galaxy dynamics 2025-26 = thin
  trickle (Sheykhi 2510.14345; Rostami+ 2511.05632 NGC 3198-tested);
  C&T self-carried (31 cites, 20 non-self, INSPIRE) — orphan status
  CONFIRMED at citation grade. Rising-a₀(z)-as-early-structure-lever =
  ADJACENT-leaning-VIRGIN (McGaugh 2406.17930 uses constant-a₀; SIV
  2409.11425 has both pieces unlinked; JWST tension itself may deflate —
  2511.13708). MUSE-DARK III a₁ = 1.59±0.10 re-confirmed by scout.
- Next-instance note: the essay's P-row drafts (P11 memory / P12 streams
  / P13 clusters / P14 comets) live in the chat close of this date; if
  the author says go, register them in PREDICTIONS.md verbatim-with-kills
  and add the two spin-off notes to TODO as paper-lane items.

## 2026-08-10 (conversation scout round, no stage) — external landscape + people map (SCOUT-GRADE: primary-read before ANY use; trap #18 — grep NOTES/PREDICTIONS before acting on any "discovery" here)

Two Opus web scouts run on the author's ask ("who else should know this"),
research-only, nobody contacted, nothing of ours carried. Booked so the
next instance doesn't lose the dates. NO ledger rows, NO credence moves.

- **DR4 IS DATED: 2026-12-02, official ESA announcement, single release.**
  66-month baseline; epoch (per-transit) astrometry for the full primary
  catalogue (~129.6e9 measurements); non-single-star orbital solutions.
  The referee arrives in under four months. Field consensus (per scout):
  everyone agrees DR4 decides the wide-binary fight.
- NEW LIT, none primary-read yet: **Saad & Ting 2026 (arXiv:2603.11015)**
  — Chae's own 36 pairs swing gamma 1.12↔1.56 purely on the
  projected-separation→semi-major-axis modeling = independent convergence
  with our 3A realization + width-channel finding (check whether Ting =
  Hwang–Ting–Zakamska's Ting before citing). **Chae & Yoon 2026
  (2607.14450)** — claims gamma ≈ 1.3–1.6 robust to quality control and
  multiplicity modeling; that amplitude sits at/above our clean-strata
  α ≥ 0.5 exclusion — a genuine disagreement DR4 arbitrates. **JWST
  MSA-3D (2606.27853)** — 30 NIRSpec rotation curves z 0.5–1.7 = fresh
  z-lock input beyond MUSE-DARK. Banik C3PO differential-RV test
  (2512.19652). Yasin and Desmond, "The Pulsar Radial Acceleration Relation" (2605.06659; corrected 2026-12-24 at the page, this line named McGaugh). **Milgrom is ACTIVE
  on modified inertia** (2503.07106; 2510.16520; bimetric PRD 03/2026) —
  the 4L/7G/7H arc speaks his current language. Lelli **BIG-SPARC ~4,000
  galaxies** (2411.13329) = the future lock/tail instrument at 25× SPARC.
- PEOPLE: **Banik is now a Portsmouth postdoc WITH Desmond** — one
  address holds the skeptic bar + the two-lane bridge (Desmond is also a
  MUSE-DARK III co-author; TODO 27b unchanged). El-Badry: MacArthur 2025,
  Caltech, triples catalog. Penoyre: Cambridge IoA, 11/2025 RUWE
  detectability preprint. **The C&T thread is ORPHANED**: Tuveri →
  physics-education research; Cadoni → cosmologically-coupled BHs; no
  thermal-horizon-RAR follow-up since ~2020 — we are the active heirs;
  "bring the theory audience to it." Verlinde (BH information) and
  Jacobson (Hořava) pivoted away. Khoury's superfluid DM = the active
  rival quantum-flavored mechanism (Physics Reports review 2026).
- BENCH (the 7E note has real addressees): **Kirchmair/Innsbruck** "Hot
  Schrödinger Cat States" (Sci Adv 2025, 2406.03389) = transmon
  dispersively controlling a resonator in CALIBRATED THERMAL STATES —
  closest single-experiment match to 7E; **Pekola/Aalto** (calibrated
  thermal microwave photons, qubit thermometry); **Gasparinetti/Chalmers**
  (thermal reservoirs, quantum thermodynamics). Devoret → UCSB/Google,
  Nobel 2025; Schoelkopf still Yale; Murch → Berkeley 2026.
- SURVEYS for the void/env lanes: WALLABY pilot DR2 public (kin models
  released; ~800 internal, ~10,000 at completion; environment = core
  science; full-survey tranche date TBD). CAVITY DR1 = 100 void-galaxy
  cubes public (07/2024), full ~300 + high-level (kinematic) products
  stated "2025/2026". ELT: first light 03/2029, science 12/2030 (HARMONI
  2030–31, MOSAIC mid-2030s). UOP = 2040s ⇒ Cassini stays the solar
  bound for a decade+.
- STRATEGIC READ (recorded, not a verdict): the field's three-way fork
  (Chae boost / Cookson-Banik null / Saad-Ting modeling-dominated) is
  exactly the absorber structure P1 quantifies — P1's reconciliation is
  the missing document in that fight, and its value peaks if
  arXiv-stamped BEFORE 2026-12-02. Outreach stays PARKED (author's
  standing "no email sending for now"); when TODO 27's list is next
  touched, add Saad & Ting.

## 2026-08-10 (eleventh close) — 10M + 10N + ROUND 33: both O5 doors executed to honest ends, the P10 row registered downgraded, zero credence moves

The author's "next, the doors" bought the concurrent pair (pre-reg
d146eec): 10M O5-HARTREE (the R31 coupled-amplitude escape) and 10N
O5-CROSSING (the level-crossing kill condition). Both gates-green
first-run; ROUND 33 (REVIEW-ROUND33-OPUS.md, NEVER commit) = holes NO
×2, both letters AFFIRMED, ZERO mismatches (three independent
implementations agree ≤ 1e-4 on every number), ruling (b) on 10N
registration, 10 conditions all adopted. anomaly-real 53 / mech 8
untouched — every cell pre-signed HOLD, referee-confirmed. Protocol:
blind GA half pre-committed c5b20fb (4th execution), GB half 15/15.

WHAT THE NEXT INSTANCE MUST NOT REDO OR MUST REMEMBER:
- THE κ = 1 SEAM IS NOW FULLY SWEPT on the self-consistency side. Do
  NOT build another regulator/bound instrument: 10L closed the
  mean-occupation family, 10M closed the coherent-amplitude/Hartree
  family AT EXACT GRADE (amplitude sector exact — β* = polaron
  displacement; E_MF ≡ E_exact; MIDPOINT THEOREM ω_MF(n̄) = spacing
  at n̄−½; |α|² conserved by the MF flow; the fold is FROZEN by
  [H, N_s] = 0). SCOPE (R33 C1, keep it): this closes the
  amplitude/occupation channel ONLY; the driven/dissipative channel
  rides on the 10G strike (10M ⇄ 10G coupled — if the strike is ever
  revisited, this door reopens); the κ = 1 physics lives in the l=2
  MIXING channel. Risk axis (C2): the below-lock edge clause holds
  for x ≤ 0.3 only; edges cross 0.888 at x = 0.367/0.452/0.954.
- THE CROSSING METER'S TRUE SHAPE (R33's central result, GB-confirmed
  — never quote the stage's draft row): at detectable amplitude
  (e_a ≈ 1) S is a κ-PLATEAU (S(1)/S(0.6) = 1.09; LARGER at κ ≤ 0.5
  because W ∝ κ) — the detectable and diagnostic regimes are
  MUTUALLY EXCLUSIVE. P10 (PREDICTIONS.md, registered 2026-08-10) is
  an ambient-l2-AMPLITUDE test, NOT a crossing test — cite it only
  with its three caveats (1/√2 convention flips below floor;
  background 40–68% of S same-sign ∝ e_a²; dispersive-conditional).
  The TRUE crossing-test threshold is σ_S ≈ 0.005 (perturbative
  regime, κ-localized, separable) — a post-DR4-grade number.
- THE NAMED SUCCESSOR = O5-AMPLITUDE: derive e_a. 10F caps it ≤ ~1
  (un-derived); 10G's own FD budget says q_FD = √(2n_amb+1) = 1.43
  for the binary cloud — SAME KIND of object, unreconciled. One
  horizon-side number decides P10's fate (e_a* = 0.655 under FD;
  dead at static 0.086). More toy 2×2 scans add NOTHING — the
  amplitude is the object.
- The crossing meter is BINARY-NATIVE by structure: window
  (p₁−p₂)(x) = e^(−x)(1−e^(−x))², max at x = ln 3; deep galaxies
  die by occupation contrast (×20), transition galaxies by comb
  smearing (Ω_gal ≈ γ). Don't design a galaxy-side crossing
  instrument.
- Trap notes: G10M-5 was guaranteed-by-G10M-2 (propagator check, not
  independent evidence — R33 C3, trap-#16 flavor); G10N-6's earned
  clause was grid-resolution-only (near-tautological — C10). When a
  letter grammar keys on "exists a corner ≥ bar", the positive-clause
  gate must test ROBUSTNESS (convention/axis spread), not just
  re-evaluate the corner.
- Worldtable G5 token curation FROZE at 10G (266 tokens) — the
  10H–10N rows carry no spot-check tokens by precedent; G1/G2 still
  validate them. Ledger 212 rows six gates PASS.

THE FORK (author's): circulation TODO 27–31 (outreach parked; repo
visibility flip pending) · O5-AMPLITUDE (derive e_a — the one
remaining number on the P10/crossing seam) · P3 round 3 or
circulation (P3 is current through 10L; the eleventh close adds
10M/10N — small absorb at the next author-called thaw) · DR4
readiness. Eleventh close; three closes today would be a lot —
FRESH SESSION before O5-AMPLITUDE (it needs horizon-side physics
input, the 9Z/10A machinery).

---

## 2026-08-10 (tenth close) — P3 draft 0.4 → ROUND 32 → draft 0.5: the paper lane executed, zero credence moves

The author's "free hand, go for what is needed here" bought the flagged
paper currency arc: P3 was five closes stale, so draft 0.4 absorbed
10J/10L/10H/10I/10K (pre-committed 95dc64f with the blind GA half), then
ROUND 32 = the paper's second referee round (report REVIEW-ROUND32-OPUS.md,
NEVER commit) came back MINOR REVISION with ZERO computed errors across 49
re-derived quantities; all findings adopted → draft 0.5. anomaly-real 53 /
mech 8 untouched (paper rounds move nothing); no ledger rows (R28
precedent).

WHAT THE NEXT INSTANCE MUST NOT REDO OR MUST REMEMBER:
- P3 is CURRENT through 10L/R31 at draft 0.5. Do not re-absorb anything up
  to the tenth close; the next paper state change is the author's gate
  (circulation, or round 3 after a future science absorb).
- THE M1 LESSON (new standing check): when prose compresses a
  rejected-vs-preferred model pair, GREP THE ARCHIVE for which model
  carries the quoted number before writing. The "split fit at κ = 1.50"
  mislabel (1.503 = the FORCED SINGLE-κ fit, F1; the split fit F4 has two
  values) survived drafts 0.2/0.3 AND ROUND 28 because everyone
  pattern-matched "1.50 ≈ the κ answer." Bind numbers to model labels at
  write time.
- REFEREE-SUGGESTION FILTER WORKED and must keep working: his optional
  "add the split values" would have violated R25-C1 (the 10D
  decomposition is RETIRED — running direction reverses between
  treatments). Adopting a round ≠ adopting every suggestion; check each
  against the standing discipline rows. The paper now carries the reason
  in-text ("running direction does not survive a change of likelihood
  treatment").
- His m3 epicyclic term was VERIFIED from scratch (GB-2 sympy: exact O(M)
  series = GM/r³ − (4/3)Λc² + 5ΛGM/r; relative v²/c² ≤ 1e-6) BEFORE
  adoption — the verify-reviewer-math rule executed; his math was right.
  §3.2 is now scoped stable-circular with Ω exact / κ_r leading-order.
- Protocol (3rd execution) held: blind GA half committed pre-report
  (95dc64f), GB half re-computed every referee number post-report, 15/15.
  The abstract lives at 249/250 words — any future edit there must
  re-run the addendum's GA-9 counter before committing.
- The sharpest-question sentence is now IN §8 ("κ is a fitted constant...
  privileged by the spectral identities, not by measurement") — if a
  deep-limit derivation ever lands, THAT is the sentence to update first.

THE FORK (author's, unchanged): circulation TODO 27–31 (outreach parked —
"no email sending for now"; repo visibility flip pending) · the two O5
doors (the Hartree/coherent-state treatment; the κ = 1 level-crossing kill
condition — still the PREREQUISITE for any PREDICTIONS row) · DR4
readiness · dense-environment/void data watch. Tenth close in three days —
FRESH SESSION before anything heavy.

---

## 2026-08-10 (ninth close) — 10K + 10L + ROUND 31: both R30 successors executed to honest ends, zero credence moves

The author's "You got free hand, go for it" + "You are go" bought the
two lanes the eighth close queued: 10K (the group-end power spec +
the alias census, pre-reg 008109e) and 10L (the self-consistent
occupation bound + the meter convention pin, same pre-reg + A1
b9cfe04). Both closed same-day-ish; ROUND 31 adopted in full (report
REVIEW-ROUND31-OPUS.md, NEVER commit) — hole NO ×2, both letters
AFFIRMED, zero mismatches anywhere, four cosmetic conditions.
anomaly-real 53 / mech 8 untouched — every cell pre-signed HOLD,
referee-confirmed.

WHAT THE NEXT INSTANCE MUST NOT REDO:
- The GROUP-END axis is PRICED DEAD at SPARC × LV grade — do NOT
  build the gate-closing contest. The reason is PHYSICS (R31): group
  galaxies sit at high g_bar (Newtonian, ν ≈ 1) where the RAR is
  screening-insensitive — no SPARC stratum redesign helps; AND the
  lone meter-powered galaxy (NGC2976, neighbor term 110% of floor)
  has no Chae e_N row. Numbers: stratum shift 0.008 σ_p (0.018
  concentrated on the 12/27 that change), contest signal ≤ 0.03
  fit-free for every a₀. Revival = low-g_bar kinematics in HIGH-e_N
  environments (dense-group dwarfs; WALLABY-env / DR4-era).
- The alias table is STANDING INFRASTRUCTURE: data/
  sparc_simbad_aliases.csv (committed, gitignore exception; fetch
  calcs/fetch_sparc_aliases.py; 25/28 resolved, D564-8/D631-7/
  KK98-251 honest misses). Census under it: 48 matched / 20 iso /
  STILL 3 iso transition-crossers / 27 group. Every future LV
  cross-match uses this table — never name-only again.
- The OCCUPATION-FEEDBACK family is CLOSED — do not re-derive
  softening fixed points or truncated-Gibbs caps. κ_max ~ O(x) deep
  (6.6–62× under the lock; onset at x ≈ 3.6 = the Newtonian arm);
  production caps at ν ≤ 1.93 vs the demanded 19. The K-BOUNDED
  path via occupation consistency DOES NOT EXIST — and the sky's
  own measured κ ≈ 0.9 is what refutes the criterion (R31-M2). The
  TWO open doors on the κ = 1 seam: (1) the joint coherent-state/
  Hartree treatment of system+cloud (the only computation that
  could regulate the softening runaway); (2) the κ = 1
  level-crossing low-frequency-response DR4 signature — still
  un-instrumented, and deriving its numeric kill condition is the
  PREREQUISITE for any PREDICTIONS row.
- CONVENTION FACTS (standing; never re-litigate): every archived κ
  meter is bare-ω = the vertex convention; the renormalized
  (first-transition) convention is κ-blind (κ_r = κ_b(1−κ_b/2), max
  EXACTLY ½ at κ_b = 1; 0.494–0.500 over the whole measured band) —
  so the lock-vs-c₁ two-pole spread can only exist bare ⇒ the
  tension is PHYSICAL (κ runs; one-κ form 10D-rejected). κ_lock =
  0.925 ↔ β ≈ −0.07 (weakly anti-stiffening — consistent with
  measured β → 0). Never print "κ measured ~1"; never resurrect
  "same world"; the softening/stiffening/zero trichotomy is
  exhaustive for monotone mean-field feedback (R31).
- TRAP #21 (new, standing): when gating a LIMIT (κ→0, x→0, N→∞),
  gate the EXTRAPOLATED limit (two points, Richardson), never a
  single tiny-parameter evaluation against an absolute bar — the
  first-order response at your "tiny" parameter is usually orders
  above float noise. Cost: 10L run 1 printed L-OPEN on a mis-set
  bar (response 2×10⁻⁷ vs bar 10⁻¹²); A1 fixed it pre-quote; the
  referee verified the diff touched only the wiring gate + verdict
  block.
- Protocol notes that WORKED (repeat both): (i) blind addendum half
  committed pre-report (884fbc1; second execution of the 87a4676
  protocol), post-report half re-verified every referee number
  (GB-1..7). (ii) When a diff-checker flags a "physics leak," check
  whether it is a REMOVED row or the verdict block legitimately
  QUOTING numbers — only removed rows are real leaks.
- P3 NOTE: draft 0.3 predates 10J/10L — the next author-called thaw
  absorbs the κ = 1 vertex results, the occupation closure, and the
  convention pin into §6.

THE FORK (author's, unchanged in kind): circulation TODO 27–31
(outreach parked — "no email sending for now") · P3 round 2 · the
two O5 doors above (Hartree; the level-crossing kill condition) ·
DR4 readiness. Ninth close in two days — FRESH SESSION before
anything heavy.

---

## 2026-08-09 (eighth close) — 10I + 10J + ROUND 30: two honest walls, one retracted sentence, zero credence moves

The author's "Go for it. Hunt away" bought the two lanes I'd
recommended: 10I (the void r-meter reopen at LV grade, pre-reg
630516e) and 10J (the κ=1-deep derivation, pre-reg 865c01e + A1
1176e7c). Both closed same-day; ROUND 30 adopted in full (report
REVIEW-ROUND30-OPUS.md, NEVER commit). anomaly-real 53 / mech 8
untouched — every cell pre-signed HOLD, referee-confirmed.

WHAT THE NEXT INSTANCE MUST NOT REDO:
- Do NOT build another neighbor-catalog isolation instrument for the
  void channel. 10I's pre-registered null-axis gate fired first-run:
  point-source neighbor sums are floor-dominated at the isolated end
  (iso terms ≤ 1.7% of any LSS floor; signal exists ONLY at the
  group end — NGC2976 doubles its e_N). LV tidal isolation does not
  reach the void regime: Chae's own LV values 0.005–0.009 a₀ put
  isolated AND non-isolated at gates s² = 0.83–0.87. The channel
  needs DENSITY-FIELD-selected samples (2M++/Cosmicflows e_N, never
  a neighbor sum) with y ≳ 1 kinematics; CAVITY still has no
  kinematic products. Census = UNDERCOUNT (fix the matcher with a
  real alias table first — 22/28 misses are UGC-designated; exemplar
  UGC05721 = NGC3274, deep-isolated, in Chae): ≥3 isolated
  transition-crossers. The channel is UNTESTED, not dead — never
  print "isolation does not open the gate" (R30-corrected wording in
  NOTES).
- THE INVERTED DIVIDEND is real and unbuilt: the meter is POWERED at
  the GROUP end — a gate-CLOSING test (p → ½ toward dense
  environments, the low-g side of p = ½ + r·g/2) is the axis this
  data actually supports. The next executable in-catalog instrument,
  if wanted.
- 10J: what STANDS — the two-rung degeneracy at the vertex (κ = 1 ⟺
  E(2) = E(1), σ = ½ EP-forced via the 10B Ĥ/c² charge), the
  susceptibility-pole restatement (χ(1) diverges, residue
  4e^(−d²)/ω; beware the unrelated κ = 0.4 resonance inflating the
  low-κ values), the identity web (g² = E_zp,s·E_zp,b), the 9W
  funnel, the D statement. What is RETRACTED — "the spectral bound
  and the temperature lock pick the SAME world": R30 J-1 showed the
  two-rung "bound" is rung-count-arbitrary (three rungs → κ ≤ 2/3,
  excluding 0.925; at 0.925 D(2) = −0.3875 — the fold row's own
  content). Do not resurrect that sentence. The ONLY path to
  K-BOUNDED is written down: THE SELF-CONSISTENT OCCUPATION BOUND
  (fixed point of ν = 1 + κn_BE feeding back into the pull; ask
  where self-consistency first fails). Also queued: pin the 10D
  meters' κ convention (bare vs renormalized ω) before any
  ridge-vs-lock talk; the κ = 1 level crossing as a DR4-era
  low-frequency-response reading.
- TRAP #20 (new, standing): when a "bound" comes from truncating a
  FAMILY of conditions, scan the family; if the bound moves with the
  truncation and lands exactly on your target, the choice was
  outcome-determining. (Derivation-side sibling of round-10's
  pass-the-distribution rule.)
- The Flynn 2026 unified HI corpus (fetched, data/flynn_corpus/)
  adds NO decomposed kinematics beyond SPARC — LITTLE THINGS rows
  are V_obs-only, WALLABY has no decomposition and no per-ring
  errors. Don't re-read it expecting more (trap-#6 pattern).
- Protocol note that WORKED, repeat it: the verification addendum's
  BLIND half was committed BEFORE the referee's report existed
  (87a4676) — provably independent cross-check, both directions
  matched digit-exact. Do this for every future round.

THE FORK (author's, unchanged in kind): circulation TODO 27–31
(author parked outreach this session — "no email sending for now") ·
the group-end gate-closing instrument (executable now) · the
self-consistent occupation bound (theory) · P3 second referee round ·
DR4 readiness. Eighth close of 2026-08-09 — FRESH SESSION before
anything heavy.

---

## 2026-08-09 (seventh close) — 10H: the z-ladder contest refused to fire, and that refusal is the result

The author's "Hunt is on" bought the booked MUSE-DARK successor as a full
pre-registered stage (10H, pre-reg 546641f, amendments 9f9b4ee/b6452dd/
82ad2e1 — each logged pre-quote with its run preserved). Five runs, five
honest stops; the firewall (no contest quantity before wiring passes)
held every time. Final letter: H-FEASIBILITY-LIMITED. HOLD 53 / mech 8.

WHAT THE NEXT INSTANCE MUST NOT REDO:
- Do NOT re-attempt the MUSE-DARK reconstruction from the public release.
  The wall is DATA, not code: per-point MCMC errors, M_HI/gas extent, the
  6 'regular' visual flags, and the 4-galaxy bulge list are NOT in the
  release; the paper's own gas text is internally ambiguous by ×2 AND
  curvature (exact Casertano solve of constant-Σ nearly cancels interior
  — drives a₀ to 8–10, can't reproduce even their level — while their
  stated v ∝ √(Σr) scaling reproduces the level fine). 22 estimator-valid
  recipes spanned the convention space; every level-passing recipe fails
  the slope gate. The REOPENER is the AUTHOR-CONTACT route: Desmond is a
  MUSE-DARK III co-author AND already on the circulation outreach list —
  one email can carry both the papers and the four data asks.
- The LEVEL result is real and quotable (report-grade): their elevated
  z∼1 a₀ reproduces from the release (2.62/0.220 in-band; offsets match
  their released f_DM(Re)). The SLOPE is what the release can't support.
- The free gift needing no reconstruction: at Planck-2015 (their own
  cosmology, Paper I) the lock intercept cH₀/2π = 1.047e-10 sits inside
  ALL THREE of their a₀(0) rows (DM 2.3σ / MOND 0.7σ / per-galaxy 0.1σ,
  95% CIs). Quote alongside the ~3.5σ face-value slope tension vs their
  MOND row — the arbitrating form-coupling bias (leg B) is unmeasurable
  from the release.
- TRAP #19 (new, standing): NEVER seed a wiring fit at the wiring
  target. Run-3's frozen optimizer (σ_intr start out of bounds → flat
  1e12 landscape) "reproduced" their Eq. 4 exactly because my starts
  WERE (1.0, 1.6). A dead fit confirms whatever you feed it.
- Release forensics banked: their true_Vrot tables carry v = 0/1e-273
  denormal rows (dump artifacts — v-floor 1 km/s); folder runs disagree
  with catalogs at parameter level (ID3 Vvir 160.6 vs 126.3); the dup
  catalog row (id 26) resolved nearer-folder.
- ROUND 29 RAN AND CLOSED same day — ADOPTED IN FULL, and it was a
  model round. HOLD STRAIGHT:
  * THE π-BUG WAS REAL AND MINE: ring_v2 shipped with (G·m/π)·mean_φ —
    the φ-mean over [0,π] already IS the ring average; correct
    prefactor G·m. Old/exact v² = 1/π against Freeman (verified
    GA-1). If any future integrator work touches ring forces, gate
    G10H-9 (integrator vs exact Freeman) is the pattern — copy it.
  * The letter SURVIVED his independent rebuild AND our corrected
    run 6: level now in-band on the PINNED recipes (PIN20 2.34/2.51),
    slope still fails everywhere, sign error-model-carried
    (E1 negative, E2 positive) — that sign flip IS the
    "per-point errors unreleased" blocker made visible; quote it as
    the one-line proof of underdetermination.
  * The per-galaxy route is now MEASURED (his +0.65 / ours +0.22,
    CIs contain 0 and their 1.42): do NOT claim "slope absent" —
    claim "does not survive to pipeline grade." A future
    author-supplied error table could promote it either way.
  * "Inside all three rows" was WRONG for the DM row (2.3σ = outside
    95%). The honest lock sentence: ON the MOND row (0.7σ) and the
    per-galaxy row (0.1σ), outside the DM row.
  * Do not re-litigate amendment integrity: his A1 audit found the
    chain clean (monotonic, not outcome-tuned, window cut removes 0
    points beyond the v-floor in clean recipes).

---

## 2026-08-09 (sixth close) — ROUND 28: P3's first referee round, adopted in full (draft 0.3)

The author's "Do whatever needed" was spent on the two picks I'd named:
the MUSE-DARK III primary read (which the books demoted to a RE-read —
see the fifth-close correction below and trap #18) and P3's first
referee round. ROUND 28 verdict MAJOR REVISION; all sixteen findings
applied same-day; report in REVIEW-ROUND28-OPUS.md (NEVER commit);
every referee number re-verified in calcs/round28_addendum.py before
adoption (the memory rule, executed).

WHAT THE NEXT INSTANCE MUST HOLD STRAIGHT:
- THE 1.449 STORY (don't re-litigate): 9Q's Ω_orb > √(3Ω_Λ)H₀ = 1.449 H₀
  and the referee's OSCO √3 are ONE theorem in two unit conventions
  (√3·√0.7 = 1.449 exact; his M/r³ = 4H² is the κ_r² = 0 surface at
  Λ = 3H_Λ²). Both correct. The paper now states orbit class +
  convention. If a future round "catches" either number again, point
  at GA-1 in data/round28_addendum.txt.
- THE WEIGHT SPINE IS NOW WRITTEN: p = ½ + r·s²/2 (one relation; s² =
  per-system gate, r = global amplitude, ceiling ½; postdictions =
  the r = ½ slice; 9V r̂ = 0.34 ± 0.19 beside them; tail ceiling ¾ =
  the r = ½, s² → 1 corner). Fig 1 plots s², Fig 4 plots (½)s — say
  which when editing captions.
- M4 STANDS PERMANENTLY: the paper says in plain words the adversarial
  reviews are AI sessions, not human peer review. Never soften that
  back.
- No credence moves on paper rounds (53 / 8 untouched).
- P3 = draft 0.3. Next P3 gate = the author's (2nd round or
  circulation). The 250-word abstract now sits at 248 — edits must
  re-run the register audit (the one-liner in LOG's 0.2 entry).

---

## 2026-08-09 (fifth close) — P3 draft 0.2: the post-strike honesty revision + two data scouts

The author's "Ok, you have my go, do whatever you think should be done
next" (post-compact) was spent on the flagged item, not a new arc: the
P3-IMPACT revision. No stage, no pre-reg, no credence moves, no ledger
rows — paper absorption only.

WHAT CHANGED IN papers/paper3_mechanism.md (draft 0.1 → 0.2):
- NEW §6 (the carrier): first-law anchor, radiative exclusion 34–44
  orders + the §5 fatal-corner dissolution, carrier ledger, the
  dispersive selection rule, the linear-pull separation theorem +
  additive-law uniqueness, κ two-pole + one-κ rejection + E_c = 2ħω
  as the deep-limit target. §7 rebuilt: lending law at model grade,
  then the three-step exclusion (vertex exists → equilibration cannot
  substitute → participation ceiling, FD-primary 6.7×/9.2×), scope
  statement verbatim from R27. Credence trail → 8 with history.
  r = ½ dispersive kill test added to §9 (r̂ = 0.34 ± 0.19 quoted at
  0.9σ, does not decide). Five-item transparency list (the strike +
  the owned reviewer error). +8 repro rows (Glob-verified names).
  E-ladder one-liner in §4 at conjecture grade. Register audit ran:
  abstract EXACTLY 250 words, sentence mean 23.5, ONE em-dash
  file-wide. Sections renumbered 6→11; cross-refs audited by grep.
- P3 referee round STILL NOT RUN. Tell the author first, and
  re-compute every reviewer number (the memory rule).

SCOUTS (Haiku, both landed, scout-grade — primary-read before ANY use):
- VOID REOPEN: the practical path is a 2026 "Unified HI Rotation Curve
  Corpus" (arXiv:2604.13489 — EXISTENCE VERIFIED at abstract grade
  2026-08-09: Zenodo 10.5281/zenodo.19563417, CC BY 4.0, 8,963 points
  / 423 unique galaxies = SPARC 175 + THINGS 34 + LITTLE THINGS 26 +
  WALLABY DR2 203; single author D. C. Flynn — full primary read
  still owed before use) cross-matched with Karachentsev LV tidal
  indices (Θ1/Θ5 exist, ~197 isolated) → est. 15–25 isolated
  transition-crossing galaxies. CAVITY DR1 (100 void galaxies, IFS
  cubes public) has NO kinematic products yet; Kreckel VGS has no
  fitted curves; WALLABY pilot models have no isolation metric. The
  9V standing design check applies: verify y-coverage BEFORE
  designing any instrument.
- Z-PAIR: the scout surfaced MUSE-DARK III (Ciocan+ 2026,
  arXiv:2604.22613) as "new" — IT WASN'T: the 8E round primary-read
  it on 2026-07-31 (NOTES lit-note + P3 annotations; PDF cached as
  data/musedark3.pdf). TRAP FINGERPRINT #18 (new standing rule): before
  acting on ANY scout "discovery", grep NOTES + PREDICTIONS for an
  existing read — I fetched a duplicate PDF before the books caught
  me (duplicate deleted). The re-read still PAID: one correction to
  our own lit-note ("MOND refit agrees within errors" is wrong —
  their App E MOND-framework slope is 1.20 ± 0.10 vs the DM headline
  1.59 ± 0.10, both 95% CI ⇒ the recovered slope is
  FITTING-FRAMEWORK-CONDITIONAL at ±25%), plus the lock arithmetic
  done right (lock linearized over their window = 1.04–1.09e−10/z ⇒
  ~10σ off their DM row but only 1.6–3.1σ off their OWN MOND-form
  row, CI convention flagged), plus their per-galaxy data release
  (footnote 3). The successor is sharpened and booked in NOTES +
  PREDICTIONS (two legs: lock-vs-linear on released products; the
  p-drift lens-bias leg — does fitting locked-pair truth with their
  fixed form inflate a₁ 1.04 → ~1.59?). Pre-reg + power gates before
  any run.

Don't-redo: the P3 revision is DONE — do not re-absorb 10A–10G into
P3 again; any further P3 change should come from a referee round or
an author call. The fork the author faces is unchanged (circulation
queue TODO 27–31 / κ=1-deep derivation / DR4 readiness) plus the two
scouted instruments above as new executable-now candidates.

---

## 2026-08-09 (fourth close) — 10G+R27: THE STRIKE FIRED (mech 15→8); the O5 derivation arc is CLOSED

The author said "You are go for hunt" post-compact, and 10G ran
O5-COLLECTIVE — the strike-bearing derivation R26 signed. It fired
C-STRIKE-CANDIDATE (all gates green), ROUND 27 reproduced every
number, attacked the kill on six surfaces, reported it STRENGTHENED,
and AFFIRMED. The pre-signed cell executed: **bath-mechanism
conditional 15 → 8. anomaly-real 53 untouched all arc.** What the
next instance must hold straight:

BANKED, do not re-litigate:
- THE CEILING (now the program's sharpest theory result): the 9W √K
  question is answered by a sum-rule ceiling — all participation
  shares ONE fluctuation budget ⟨δq²⟩ = Σc_k²(2n_k+1); the KMS
  budget-to-rate trade has the exact Fermi optimum Ωn/(2n+1) =
  Ω/(e^{Ω/T}+1), f* = x*−1 = e^{−x*} (x* = 1.27846); rate_max =
  (η₂/4)e_s√(ω(n_s+1)f*T_dS)·q·√N_p — K NEVER APPEARS (his demo:
  rate flat over K = 1/8/10000). "The bath cannot fund both the
  loan and the collateral."
- THE PRIMARY FORM IS HIS, NOT MINE (R27-C1, always quote this one
  first): at the mechanism's OWN FD budget q = √(2n_amb+1) stacked
  on max-grant, the shortfall is 6.67× (binary) / 9.18× (galaxy);
  closure needs e_a = 6.7/9.2 > 1 (ratio bound) or ⟨δq²⟩ = 45×/84×
  FD. The strike rests on FD-at-measured-T_dS + the ratio bound —
  NOT on my q_phys ≲ 1 chart premise (demoted to secondary).
- Clause (b) is closed INCLUDING the dephasing-assisted route (his
  own construction): the gate ½P(n≥1) is reached only near θ ≈ π
  at every dephasing rate; Zeno makes stronger dephasing SLOWER;
  ceiling angles deliver 0.002–0.015 of the gate with raw-n
  structure. Non-saturated real exchange imprints raw-n or Gibbs,
  never e^{−Lx}. Full Lindblad table re-verified to ≤ 0.005.
- STRIKE SCOPE (C5, quote exactly): the REAL-EXCHANGE leg is struck
  — the 6X lending gate, the derived s^L screening, the two-system
  tail split are now MEASURED-BUT-NOT-MICROPHYSICALLY-DERIVED. The
  DISPERSIVE leg (10C polaron theorem, the additive C&T-law
  selection, the κ/c₁ phenomenology) SURVIVES. Every sky
  measurement, the RAR fit, the function record: untouched.
- THE ONLY REOPENER = O5-ANHARM (horizon-side ⟨δq²⟩), with an
  ADVERSE PRIOR he priced: reopening needs RMS ≳ 950% fractional
  quadrupole fluctuation, which would overturn the 10A leak closure
  (10^−84.8 g²) AND 9Z's gapped-η⁴ result AND the temperature lock.
  Do NOT run it as a hunt; it's a wish against three banked
  results. If anything, it waits for DR4-era external data.
- O5-INTERPLAY: demoted with the struck leg (its object was the
  exchange channel's back-shift). A consistency note, not a stage.

MY TRAP THIS CLOSE (small, logged): the addendum's GA-7 first-run
bar (0.006 abs) was tighter than the BANKED 6X grade (0.2–2.2%) and
false-failed a correct reviewer claim — verification bars must quote
the banked grade of the thing being checked, not a fresh guess.
Disclosed in the output, corrected, no reviewer number involved.

WHAT I'D TELL THE NEXT ME ABOUT THE STRIKE ITSELF: it is the
program's honesty machine working exactly as built — pre-signed by
one referee, computed by me, affirmed by the next referee with
every number reproduced, executed mechanically. Zero drama in the
books. The measured phenomenology (anomaly-real 53, the function
record, the κ dial, the gate data) did not move. What died is one
candidate microphysics for the gate. Eight O5 rounds, one strike,
zero unearned rises — that ratio IS the program's credibility.

THE FORK NOW (the author decides):
- THE PAPER/CIRCULATION QUEUE (TODO 27–31) — untouched all arc and
  now the natural next move: RNAAS note drafted, colleague package
  waiting on the repo-visibility flip, Zenodo/arXiv/OJAp sequence
  planned. ⚠ P3 (draft 0.1) prints mech ~15 and a pre-strike §2 —
  it needs a strike-state revision at the next author-called thaw,
  BEFORE any P3 referee round. P1/P2 are mechanism-independent
  (structural-independence rule) — unaffected.
- Or the parked side-items: derive κ=1 in the deep limit (C2
  re-scope; dispersive-side, SURVIVES the strike); DR4 readiness
  (TODO 29); GD replication reopeners (TODO 28, DR4-era).
- NOT recommended: O5-ANHARM (adverse prior, above).

Fourteen closes in four days. The O5 chase (10A→10G, eight stages,
eight rounds) is DONE — the seam is closed both ways: dispersive
leg standing, exchange leg struck. COMPACT BEFORE THE NEXT ARC.

---

## 2026-08-09 (third close) — 10F+R26: my map couldn't fail, his four computations broke it, the mechanism lives on one uncomputed number

The author said "go for the next thing" and 10F ran O5-GEOMETRY — the
strike-bearing successor. It fired G-CLOSED gates 6/6 and ROUND 26
RETRACTED it to G-OPEN with the four computations I omitted. What the
next instance must hold straight:

BANKED, do not re-litigate:
- SURVIVES from 10F: the sector-coordinate theorem (the axisymmetric
  drive pins ONLY m=0 of the cloud's five l=2 coordinates — the
  static q = 0.086 is one DC amplitude, a DIFFERENT OBJECT from the
  fluctuation amplitude; R25's kill clause (a) is not cleanly met);
  the bright-mode projection (the system tensor selects ONE
  combination; M=1 preserved); λ/g_close = (η₂/2)e_s√(Ω₂/Ω) exact;
  R-DYN closed as UNSATISFIABLE at single-mode λ (39 Hubble periods
  per Rabi cycle at the max-favorable corner — verified three ways).
- RETRACTED (adopt his language, never mine): the R-EQ escape. The
  requirement map's steady state has P(sys=2) = GIBBS at every λ/γ
  from 0.03 to 300 — never the lending law (factor ~2 low). The
  lending law (½)n/(1+n) is intrinsically NON-EQUILIBRIUM (it lives
  in the 6X |1⟩-preparation + dephasing, nowhere else). Perturbative
  exchange gives RAW-N dressing (|me_up|² = 2m, |me_dn|² = m+1 —
  exact), which 10C G7 already rejected. THE CRUX (his words):
  thermalizing the MARGINALS does not confer the JOINT
  borrowed-configuration weight.
- e_a = 1 is PERMITTED-grade, NOT derived: GF-1/2 prove pinning and
  projection, not the mode's spectral weight/participation; the
  constraint-slaving question (is the l=2 wobble sector dynamical or
  slaved like 10B-C6?) is UNTOUCHED and is THE SAME OBJECT as the
  collective-amplification escape.

MY TWO TRAPS THIS CLOSE (new fingerprints):
- #16 THE NULL-POWER GATE: GF-5's observables (KMS ratios,
  degeneracy-conditioned balance) pass AT ZERO COUPLING — a positive
  letter clause gated by a test that cannot fail. Before locking any
  letter grammar, ask of each gate: WHAT OUTCOME WOULD MAKE THIS
  FAIL? If nothing reachable fails it, it cannot license a positive
  clause. (My own O3 self-catch was the tell and I still let the
  letter fire — the grammar itself was the violation, wired at
  pre-reg time.)
- #17 THE EQUAL-TEMPERATURE FIXED POINT: putting equal-T thermal
  dissipators on both modes makes the joint Gibbs state the
  Liouvillian fixed point — the ONE substitution that guarantees a
  non-equilibrium law (the 6X lending law) can never appear. Any
  future requirement map MUST be non-equilibrium at the physical λ
  (frozen-bath / |1⟩-initial / unequal effective temperatures).

THE FORK (the mechanism is on one number now):
- O5-COLLECTIVE (STRIKE-BEARING, kill signed in advance — R26 cond
  6 verbatim): the mechanism closes iff EITHER (a) collective
  amplification is derived and lifts λ to saturation (λ ≳ H; the 9W
  λ̄ = √(Σλ_k²) √K-question — how many microstates/sub-modes
  participate in the l=2 bright mode and at what per-mode coupling),
  OR (b) a non-saturated real-exchange process is shown to imprint
  e^{−Lx} on the system's DRESSING. IF BOTH FAIL, THE STRIKE FIRES
  (15→8), no appeal. This is a derivation stage with horizon-side
  physics input (the 10A/10B/9Z machinery is the toolkit).
- Or the author's paper/circulation queue (TODO 27–31, untouched).
- Standing: O5-INTERPLAY (22% binary band-edge back-shift =
  unbudgeted consistency tension); derive κ=1 in the deep limit.

Credences: mech 15 (SEVEN O5 rounds, zero strikes, zero rises — the
reviewer's arc line stands: "cornered honestly, not carried");
anomaly-real 53 untouched since the paper rounds. Three closes today
(10D+10E+R25, then 10F+R26); ~12 across three days. COMPACT BEFORE
THE NEXT ARC — and the next arc is the heaviest derivation the
program has attempted.

---

## 2026-08-09 (second close) — 10D+10E+R25: the dial turns, the door is real but heavy, the strike waits on one computation

The author said "go for the next arc close... concurrently if possible"
and the arc ran both R24 successors as a concurrent pair (10D the joint
single-κ fit; 10E the strike-bearing l=2 vertex), one round over both.
What the next instance must hold straight:

BANKED, do not re-litigate:
- 10D K-SPLIT at letter grade: ONE κ is rejected, BOTH treatments
  (Δ +21.7 plain / +14.4 vertical; split-null characterized on 19
  total draws, never near the 11.8 bar). What is NOT quotable: the
  DIRECTION of the running — it reverses between treatments (plain
  deep-boostier 1.317/1.036; vertical transition-boostier
  1.479/1.614). C1 retired the decomposition. NEVER quote
  "κ_d = 1.32 / κ_t = 1.04" as a measurement.
- ALWAYS print the C2 ridge caveat with K-SPLIT: the split lives on
  the low-a₀/high-f_ML ridge (a₀ = 0.37× horizon, f_ML = 1.5). The
  temperature-locked world sits at κ = 0.925 (Planck) at +73 lnL.
  K-SPLIT re-scopes the κ=1 closure target to the deep limit; it
  does NOT exclude the closure. (And the estimator has a mild
  +0.05–0.07 up-bias at the operative regime: 1.503 ≈ 1.43 honest.)
- The direct κ fit CROSS-VALIDATED the κ = 2(1−c₁) translation
  (κ̂ = 1.503 ↔ the 4Z hier 1.48) — the 10C two-pole tension is now
  a measured RUNNING, not a contradiction between meters.
- 10E: the l=2 vertex EXISTS (structure exact; resonant part IS the
  6X operator; the 10B exclusions each fail to apply to the LOCAL
  cloud — soft, co-located, occupied). The inertia-cancellation
  lemma λ = (η₂/4)e_s e_a √(ωΩ) is closure-INDEPENDENT (E_c cancels
  — 10C's requirement curve is not load-bearing for the magnitude).
- The Sun row is a real dividend (reading grade): the exchange
  channel is source-asphericity-gated — ε₂ ~ 1e-9 for the Sun =
  8.4 orders dead — a vertex-level echo of the trajectory
  formulation's Cassini quiet.
- ROUND 25 vindicated A2 with a 6-seed × 6-draw table (means
  0.964–1.057) and my addendum matched his seed-42 row DRAW-BY-DRAW
  to 3 decimals — first round of the arc where every reviewer
  number verified exact on first pass.

MY TWO TRAPS THIS ARC (new fingerprints):
- #14 THE SELF-REGRESSION: 10E's "ceiling identity" compared
  0.5·sq against 0.5·√(ωΩ) — the same formula through two code
  paths — and called it a cross-stage identity. The lemma's actual
  perfect-geometry value is (1/4)√(ωΩ) = HALF of g_close. A
  regression gate must compare two INDEPENDENTLY-SOURCED objects;
  check what each side actually computes before naming an identity.
- #15 THE WRONG-CHART BAND: I scored the galaxy vertex against the
  10A γ-band while 10C's own printed table said galaxy g_close sits
  BELOW that band. Before scoring a computed coupling against an
  archived demand band, check the band applies to THAT system.
  (Both traps cut against us and survived to the letter only
  because V-GRAY was the honest cell anyway.)

THE FORK (the strike is loaded, one computation decides):
- O5-GEOMETRY (the successor, STRIKE-BEARING at its round, kill
  pre-stated in the referee's words): Axis 1 = derive the ambient
  cloud's FLUCTUATING l=2/l=0 amplitude — the static EFE |q| =
  0.086 is a DIFFERENT OBJECT than the mode's fluctuation
  amplitude; score λ against g_close (on that chart the deep-galaxy
  anchor already reaches 0.88 max-favorable; e_a ≈ 1 closes it
  centrally). Axis 2 = derive what the exchange leg must actually
  supply: 6X dynamical saturation (~H, band-like) vs the 6U KMS
  state-statistic reading (coupling-existence + equilibration
  only). KILL: e_a stays ~0.086 AND the requirement is band-like ⇒
  15→8, no appeal.
- Or the author's paper/circulation queue (TODO 27–31, untouched).
- Also open: derive κ = 1 in the DEEP limit (re-scoped by C2).

Ten closes in ~2 days (10C arc + this pair). Credences: mech 15
(six O5 rounds, zero strikes, zero rises), anomaly-real 53
untouched since the paper rounds. COMPACT BEFORE THE NEXT ARC.

---

## 2026-08-09 — 10C: the lean is measured, the handshake isn't leaning

The author said "go for the next hunt" and 10C ran the whole R23
package (conditions 8+6+7) in one pre-registered stage. What the next
instance must hold straight:

BANKED, do not re-litigate:
- THE SEPARATION THEOREM (exact, reviewer-affirmed "solid and
  correct"): the 10B vertex H = ω(N+σ) + Ωb†b + g(N+σ)(b+b†) is
  polaron-solvable; the two time-orderings cancel the BATH occupation
  identically (−(m+1)+m = −1); the transition pull −(g²/Ω)(2n+1+2σ)
  reads the SYSTEM's occupation, linearly, all orders in g. R23's
  scary π(2n+1) = 6.3/44.8/66 was the cross-Kerr/JC template (reads
  the bath) applied to the longitudinal vertex (reads the system) —
  the reviewer owned it: "genuinely mis-templated." The over-
  production worry is DEAD.
- THE HONEST HEADLINE (R24 cond 9, use THIS form): the only
  microphysically-allowed vertex produces a pull STRICTLY LINEAR in
  the local occupation — which uniquely selects the additive C&T law
  ν = 1 + κn (the multiplicative alternative diverges at x = ln 2,
  mid-transition). The LINEARITY is ours; the COEFFICIENTS are C&T's
  own series. Never write "the ladder pops out" again — that was
  R24's hole 2.
- κ IS TWO-POLE, NOT "MEASURED ~1" (R24's hole 1): deep-normalization
  a₀-lock says 1.00 ± 0.05; the 4Z hier transition meter says 1.48
  point-grade (bootstrap 0.6–1.8); ¼-vs-½ is OPEN. Always quote both
  poles.
- H-P IS DEAD, REPLACED: the closure κ = 1 forces φ_req = ½√(Ω/ω)
  EXACTLY = the zero-point of an effective inertia E_c = 2ħω (two
  quanta of the mode it dresses). H-P's constant √π is ×2.4–9.4 high
  with the WRONG running. The 61-order bridge is now one exact curve.
- THE GATE IS NOT DISPERSIVE (toy-class, robust per the round): a
  dispersive ambient coupling is occupation-BLIND at saturation
  (½-flat; existence-counting is FC-blind) and carries the exact
  ANTI-lending law ½/(1+n̄) perturbatively (gates on the ambient
  being EMPTY — backwards from the sky). The lending gate e^{−x}
  needs REAL exchange. R23's proposed 6X demotion FAILED its own
  test; 6X keeps its real-exchange reading CONDITIONAL on the l=2
  local-cloud partner deriving (that conditionality is R24 cond 5 —
  respect it).
- Amendment A1 is CERTIFIED (the reviewer ran the single-fix scans I
  never printed: Ω_b-fix alone passes, gd-fix alone fails). New trap
  fingerprint #13: in driven multi-level toys, CHECK PARAMETER
  COMMENSURABILITY first — Ω_b = CHI opened resonant sidebands that
  drained the manifold (fingerprint: equipartition at large n̄,
  ε-independent). The run-1 drain is itself a lesson: the ONLY way
  the dispersive toy produced n-dependence was by accidentally
  enabling real exchange.

THE FORK NOW (R24 successors, sharpness order):
1. THE JOINT SINGLE-κ FIT (R24 cond 8) — deep + transition, one κ,
   χ²; in-catalog, no new data; resolves κ~1 / κ~1.5 / form-rejected.
   The sharpest executable move on the board.
2. Derive κ = 1 (R24 cond 6): is E_c = 2ħω FORCED? The last constant.
3. The l=2 near-field cloud vertex (R22-cond-4 = R24 cond 7):
   STRIKE-BEARING — if it cannot be Rabi-capable, the pre-registered
   6X/9U strike fires. The gate leg.
Or the author's paper/circulation queue (unchanged, TODO 27–31).

Credences after the ninth close: anomaly-real 53 (untouched — no sky
fits in 10C), mech conditional 15 (FIVE O5 rounds now, zero strikes,
zero rises; the rise cell was pre-signed and the hole blocked it —
correctly). The reviewer's closing line is the program's state:
"the derivation is being cornered honestly, not carried."

## 2026-08-08 (eighth close) — the chase's second leg: every room is empty, and the wall has 1/12 written on it

The author said "chase it, all you got" and 10B ran the complete
carrier ledger. What the next instance must hold straight:

BANKED, do not re-litigate:
- REAL EXCHANGE HAS NO CARRIER. C1-C7 + the momentum-constraint
  loophole (the reviewer's own attack, >= 15 orders dead) — every
  physical channel that could Rabi-trade with the soft coordinate is
  excluded at derivation grade. The R23 reviewer: "no real-exchange
  channel carries the grammar, anywhere in the enumeration."
- THE SELECTION RULE (exact, double-verified, his own Fock
  matrices): an exterior-sourced l=0 potential is interior-constant
  => it couples only to TOTAL ENERGY => [H_int, N_s] = 0. Gravity's
  l=0 constraint vertex is dispersive-class. Any carrier must be
  dispersive.
- The cloud-continuum leak is closed (10^-84.8 g^2 — Wien + detuning
  double-kill); the secular family (the ONE matter family in the
  soft band — 10-kAU apsidal rate 2.49H!) is dictionary-killed (12
  orders of implied a0 drift); corotation likewise (measure-zero +
  dictionary — the R23 correction).
- THE PREVIEW (the wall with the writing): the honest second-order
  mean pull of the dispersive vertex ~ (x/2)coth(x/2) = EXACTLY
  1 + x^2/12 - x^4/720 — the BE ladder's own Bernoulli rungs, landing
  1.098/1.002 at the anchors. LABELED preview, not verdict. If the
  full derivation (with the honest Delta-structure) reproduces the
  measured c1 = 1/2 grammar, the mechanism closes; if it produces
  the wrong coefficients, it dies by its own arithmetic. Either way
  it is ONE computable object now.

NOT earned, do not overclaim: the dispersive reading is PERMITTED,
not forced-to-work. Three open items = THE 10C PACKAGE (R23 conds
6/7/8): (8) the exact mean pull vs c1 = 1/2 [the coth preview is the
opening move]; (6) re-run the 6X real-vs-virtual control under a
purely dispersive coupling — 6X favored REAL and demoting it without
the re-run is assertion; (7) H-P: the sqrt(S) amplitude bridge is an
ASSUMPTION (9W collectivizes the coupling, NOT the amplitude — his
sharpest technical point; the entire 61-order bridge is one
independence hypothesis about the most correlated ensemble in
physics). Interpretive-layer annotations (9T/9U/9S/6X) DEFERRED
pending (6).

THE RECURRING FAILURE MODE, now three-for-three (R21 GDB-3, R22
positive-clause, R23 cosmetic-fork): I keep wiring letters to the
half that cannot miss. Trap #12 needs TEETH: after drafting the
letter grammar, list every clause the optimistic letter asserts and
ask "which gate would catch this clause being false?" — if none
exists, either build the gate or write PERMITTED-grade language into
the optimistic cell from the start. The R23 reviewer's exact words:
"the letter is wired to the half that was always going to fire."

New standing fact worth its weight: the r = 1/2 kill-test is
REGISTERED (PREDICTIONS.md) — the dispersive reading predicts NO
gamma-running and p_void = 3/4 EXACTLY; r < 1/2 at > 2 sigma kills
it. The two readings are now empirically separable at DR4/void
grade.

Credences after eight closes: anomaly-real 53 (untouched all day),
mech conditional 15 (four O5 rounds today, zero strikes, zero
rises — the map holding under fire is the program working). The
fork: the 10C package (the pull derivation — the sharpest, most
decisive object the mechanism has ever reduced to) vs the author's
paper/circulation queue. Fresh session strongly recommended —
eight closes, and 10C deserves a clear head.

## 2026-08-08 (seventh close) — the D-hunt: the monster is dead, the derivation escaped

The commissioned hunt (10A, pre-reg fc33426) ran the same day the
author called it. What the next instance must hold straight:

BANKED, do not re-litigate:
- The radiative free-graviton channel CANNOT carry the measured
  exchange — U = 7.2e-45 (bin) / 1.23e-34 (gal), M_eff >= mu
  justified (no lever-arm escape: Lambda^2/M_eff is bounded by the
  physical quadrupole response per unit inertia — the reviewer
  attacked it and failed), E_l2 enhancement included (conservative
  direction), and even MAXIMAL cavity confinement (c/(HL))^3 leaves
  it 5.3/11.0 orders short (addendum GA-4). Closed at every
  defensible normalization. Do not reopen.
- THE 9Z-b FATAL CORNER IS DEAD (g = 0.3H x D3 past FATAL — the
  thing hanging over the mechanism since round 21). It priced a
  radiative normalization physics does not supply. The round-22
  reviewer affirmed this as "a real advance." Do not re-fear it.
- Gap-necessity (9Z) SURVIVES the sector split — a divergent
  integral times any nonzero prefactor still diverges. I worried it
  "lost load"; the reviewer corrected me (his Q5a). Only the gapped
  leak's MAGNITUDE demotes (eta^4-trivial now).
- T1 exact: SdS first law dM = -T_c dS_c all orders (parameterize by
  r_c: m = r_c(1-H^2r_c^2)/2, kappa = (3H^2r_c^2-1)/(2r_c));
  Birkhoff R_tr/(dB/dt) = 1/(rB).
- THE E-LADDER (the chase's diamond): E_l = Prod_k(1+k^2/omega^2),
  k in {1..l+1} MINUS {l}. Five members verified (l=0 exact/9Z; l=1
  PROVEN by the reviewer via 2/sinh^2 - 2/cosh^2 = 8/sinh^2(2x);
  l=2 double-verified; l=3 = the reviewer's refutation of my
  parity-ladder gloss; l=4 predicted-then-locked at 7e-12). A
  Paper-3-adjacent exact structure.

NOT earned — the honest state: D is DISPLACED, not discharged. The
positive carrier of the O(1) grammar is named (constraint sector)
but NOT derived: the first law is static, and 6X/9U measure REAL
exchange (a Rabi phase). Round 22's downgrade to N-GRAY was on the
program's own rules and I adopted it whole. THE SUCCESSOR (R22 cond
4 + 5-residual, now the sharpest mechanism question): derive the
near-field/longitudinal gravitational coupling between the system
and the 6Y collective mode as a QUANTIZED, RABI-CAPABLE exchange
channel (the atom-cavity vertex is near-field d.E — the EM analogy
says it can be done; doing it for gravity's longitudinal sector at
the soft frequency is the actual derivation), and bound the cloud's
own internal continuum. If that coupling comes out O(H) with the
right statistics, the mechanism closes for real; if it cannot be
made Rabi-capable, the mechanism takes the strike 6X/9U set up.

New trap fingerprints:
- #12 (the round-22 defect, trap #11's cousin): wire a gate to every
  POSITIVE letter clause, not only to failure modes — my grammar
  gated the negative result (U small) and auto-printed the positive
  claim (carrier identified) with no gate on it. Two reviewers in
  two rounds have now caught letter-grammar defects; write the
  grammar table LAST, after listing every clause the letter will
  assert.
- round(x, n) vs epsilon-guards: a 1e-9 tolerance lost to a
  round-to-6-decimals (5e-7) — the band-min slip. Match guard
  epsilon to the coarsest rounding in the chain.
- Per-quantum vs classical amplitude (caught in-session pre-reg,
  disclosed): the charge of a macroscopic collective coordinate is
  dQ/dq x q_zp, NOT the classical Q — 38 orders apart for the
  binary. The cascade correspondence (P_cl = Gamma hbar omega n_bar)
  is the clean hbar audit.

Cadence note: this was the SEVENTH close of 2026-08-08 (the author
compacted and said hunt). Credences: anomaly-real 53 (untouched all
seven), mech conditional 15 (held through three O5-NORM rounds, zero
strikes — the honest machine keeps working). The fork now: the R22
successor derivation (the near-field quantization — hard, the real
thing) vs the author's paper/circulation queue. The author decides.

## 2026-08-08 (sixth close) — Paper 3 draft 0.1 written; the hunt is commissioned

The author called the P3 thaw ("You can now write the paper") and it
exists: papers/paper3_mechanism.md, draft 0.1, register-checked
(abstract 246w, mean 23.2, max 50 minus header artifact, zero
em-dashes/bold in body, no codenames — describe stages by function).
Four gated figures (calcs/paper3_figures.py; GP3-1 caught my rounded
x-anchors being inconsistent with the gate primaries at 5e-4 — the
fix pattern: derive secondary anchors FROM the ledger primaries,
never state both at independent roundings). Both round-21 downgrades
are IN the text (the "two-sided" §5 and the credence history ¶ are
the paper's honesty signature — do not soften them in revision).
Reproducibility table script names verified on disk (three guessed
names were wrong on first pass: 6e_ambgate, 6m_analog2,
6n_pseudomode — always Glob before citing scripts).

NOT yet done for P3: the referee round (readability dimension per
STYLE.md; TELL THE AUTHOR before initiating; and per the new memory
rule, re-compute every number the referee introduces). Also not
booked: no ledger row for papers (house pattern: papers get LOG
lines + CLAUDE.md blocks only).

THE COMMISSIONED NEXT WORK: the D-normalization derivation hunt
("give it all you got") — the absolute coupling-density
normalization of the horizon soft sector, tied to the l=2/η⁴
self-consistency (which channel carries both the O(1) grammar and
the suppressed leak). Design thoughts for the next instance: the
honest route is fixing the absolute D by the SAME physics that
produces the measured c₁ = ½ pull (the JC decomposition anchors the
grammar's amplitude; the 9Z D was convention-normalized — the
derivation must tie the two normalizations together or find the
spin-2 channel's own D). Expect this to be the hardest derivation
the program has attempted; pre-reg the bars BEFORE computing
anything; wire every gate into the letter grammar (trap #11); the
FATAL corner is real (round-21 envelope). Fresh session recommended
(user's compaction worry; six closes today).

## 2026-08-08 (fifth close) — 9Z-b + ROUND 21: not closed, but reduced to one constant

O5-DIFF ran same-day (pre-reg af00120) and fired DIFF-CLOSED with my
own GDB-3 gate red — round 21 reproduced every digit and DOWNGRADED
to DIFF-GRAY, which I adopted without argument because all three of
his grounds are the program's own rules read back at me:

- NEW STANDING RULE (trap #11): WIRE GATE FAILURES INTO THE LETTER
  GRAMMAR AT PRE-REG TIME. I declared GDB-3 a gate but the letter
  logic never consumed it, so the stage printed "CLOSED" next to a
  red gate. Every future pre-reg: each gate's failure mode maps to an
  explicit letter consequence (STOP / caveat / downgrade), written
  before the run.
- Round-10's lesson again, third appearance (q-moments, 9U sigma_p,
  now dc1_eff): A STATISTIC WITH DEFENSIBLE DEFINITION FREEDOM IS A
  RANGE, NOT A POINT. Quote the range and the worst defensible point
  (here: deep-end 0.023, 2.2x inside — not the mean 0.005, 10x).
- HIDDEN LOAD-BEARING ABSORBERS: always run the leave-one-out on the
  renormalization scheme (S1-only jumped to 0.131 near-FATAL — the
  a0-rescale carries 96% and SPENDS 0.22 sigma of the temperature
  lock; legitimate but must be priced in the open).

Don't redo: the ambient axis at fiducial is PROVEN moot (his check:
identical fit for every x_amb) — no ambient-marginalization stage at
g = H is needed, ever; it matters only in the PT-invalid small-g
region, which stays "neither bound nor breach."

THE SHAPE OF THE SEAM NOW: 9Z banked gap-necessity + four-order leak
safety; 9Z-b banked the scheme + fiducial smallness. Both rounds
converge on ONE remaining object: the D-NORMALIZATION (absolute
horizon-mode coupling density) — dc1_eff scales linearly in it, the
joint pessimal corner (g = 0.3H, D x3) crosses FATAL, and his
sharpest point stands: the eta^4 "real graviton is safer" buy-back
is NOT available while the same O(1) coupling carries the grammar —
the l=2 channel and the D-provenance are one seam. "Pin down D and
the closure becomes real." That is a genuine derivation target
(normalize the static-patch modes against the physical coupling that
produces the measured c1 = 1/2 grammar), not a scan. It is also
honestly hard — it is the single-channel/reservoir identification
question wearing new clothes. P3 SS2 can be written NOW with the
9Z/9Z-b state labeled honestly (necessity theorem + bounded-at-
fiducial + one named open constant); the author's queue decides
whether D-provenance or P3 prose goes first.

Credences after five closes today: anomaly-real 53 (untouched all
day), mech conditional 15 (held through two downgrades — the map
worked; zero strikes; the honest-updating machine did exactly what
Filip built it to do).

## 2026-08-08 (fourth close) — 9Z + ROUND 20: the horizon has the choir, and the gap is now law

O5-LEAK ran (pre-reg 9735d0e) and the derivation gods were kind: the
static-patch l=0 minimal problem is the λ=1 PÖSCHL–TELLER WELL —
exact solutions, no numerics in the load-bearing math. Don't re-derive:
V = f·[l(l+1)/r² + ξR − 2H²], R = 12H², conformal l=0 → V = 0,
minimal l=0 → −2H²sech²(Hx); Dirichlet v = tanh(Hx)cos(ωx) +
(ω/H)sin(ωx); D_min/D_conf = 1 + H²/ω² exact; ungapped divergence
coefficient 1/(8π³Ω²) exact. Round 20 reproduced all of it from
scratch and AFFIRMED Z-AMBIG.

What the next instance must hold straight:
- BANKED: gap-NECESSITY (the 6Y ambient gap is REQUIRED by the
  graviton-like IR structure — the reading became geometry); fiducial
  g = H leak safety (4 orders); l-locality spin-2-safe (the reviewer
  TRIED the η² tidal swing and got η⁴ — the physical l=2 graviton
  channel is safer than our l=0 proxy).
- NOT BANKED, don't overclaim: gap-SUFFICIENCY (fiducial safety is
  window-carried); the small-g scan region (PT-invalid, admixture
  10–21, ambient-fragile 1.94× at x_amb = 0.10 — quote as NEITHER
  bound NOR breach); "REQUIRED-AND-SUFFICIENT" is banned phrasing.
- THE LIVE SUCCESSOR = O5-DIFF: the dispersive shift is a ~100%
  dS-VACUUM common-mode Lamb shift (−0.023/−0.025 H UV-completed;
  |Δ|/Ω 0.134/0.712) — excluded-if-real by the deep RAR, so it must
  renormalize; the honest budget is the x-DIFFERENTIAL distortion
  (reviewer estimate ~few-% at the deep end) propagated to the
  measured c₁ band. That computation = the mechanism's next
  make-or-break. Also owed: the renormalization spec (condition 3),
  D-normalization provenance (condition 8), ambient marginalization
  (condition 5).
- New trap fingerprint #10: a UV-convergence gate on ONE integral
  family does not cover its SIBLING with a different tail (GZ9-4
  gated the thermally-cutoff leak; the power-law-tailed dispersive
  integral was 20% under-converged and no gate caught it — write a
  convergence gate PER integral family).
- Credence: mech conditional HOLDS 15 (pre-signed, reviewer-affirmed).
  P3 §2 is now richer again: the PT kernel + gap-necessity theorem
  join the 9W theorem and the 9T closure as printable derivation
  content, with O5-DIFF as the honestly-named open pillar.

## 2026-08-08 (third close) — 9R-c: diamond 3 assayed, not a diamond; and the Merchen article

The last of the hammering round's three diamonds (the Iorio TODO-28
reopen) is now RUN and SPENT: C-POWER-LIMITED, sky never read. Don't
redo: the reopen clause is gone — no more public-curve attempts on
TODO 28 (four instruments, all power-failed, zero sky reads; the only
successor is DR4-era/anchored data; an Oh+Iorio HYBRID design would
be a new pre-reg with its own multiplicity accounting, and I'd argue
against it — the LT-only galaxy pool is the wall, and no reshuffle of
the same pool manufactures more independent dwarfs).

NEW STANDING LESSON (near-miss autopsy rule): when a power gate
misses by one, find WHICH AXIS the miss lives on before predicting a
data upgrade tips it. 9R-b missed by one injection and I filed it as
"better errors likely tip" — but the binding axis was VERDICT-SET
SIZE: Iorio's cleaner rings came with 17-of-26 coverage, coarser
grids, and SPARC-overlap concentrated exactly in his best-measured
galaxies, so the LT-only design shrank 4x and misclassification got
WORSE (9/40 vs 5/40). "Sharper" is not "more." This is the
sample-side sibling of trap #6 (read the byte tables first).

Also this session: the Merchen X article (user pasted the full text).
My read is in the session report; the reply draft is X-REPLY-DRAFT.md
(repo root, NEVER commit, posting = Filip's click). Key facts for the
next instance: his adopted nu IS our BE identity (1/(1-e^-sqrt(y)) =
1+n_BE — he doesn't know); his §8.3 solar-system null is wrong on his
EFE branch (the 4K/5S quadrupole, DHF24); his "Banik et al. 2026" =
Cookson et al. (our 7L paper); citation scout verified all six
load-bearing refs real (MUSE-DARK III = Ciocan+, arXiv:2604.22613,
A&A 2026 — RELEVANT TO P3's z-pair, a future primary read; Merchen's
"2.4σ" on Vărășteanu overstates that paper's own language). REPO
STATE FINDING: the GitHub rename to thermal-horizon-rar is DONE
(remote updated, pushes work) but the repo is PRIVATE — anonymous
404. The papers' cited URLs resolve only after Filip flips
visibility; CIRCULATION.md's check-first item is half-cleared (rename
yes, public no). Don't put the repo URL in any outward draft until
it's public.

## 2026-08-08 (later) — 9X + 9Y + ROUND 19: I hammered for diamonds and struck my own thumb, correctly

Filip asked whether there were diamonds left before pivoting to prose;
I named three and ran the two quantum ones. Both computed clean, both
overclaimed, and the reviewer caught both. What the next me must carry:

- THE TRAP I FELL INTO (new fingerprint, cousin of 9V's y-coverage and
  9W's domain edge): I measured the occupation-sensitivity at
  delta = 10 lambda, where power-broadening saturates by n2 ~ 12 —
  the ONE regime where the leak looks bounded. The soft sector lives
  at delta ~ the full transition frequency (290 lambda) where the
  response is LINEAR to n2 = 1000. STANDING RULE: before claiming a
  suppression, check WHERE saturation onsets vs where the physics
  lives (k* = delta^2/8 lambda^2 in this machinery). Never test a
  bound only in the regime where it's easiest to satisfy.
- MY NULL WAS WRONG on the channel split: at fixed absolute delta,
  halving lambda halves the core width too — a PURE LENDING
  Lorentzian gives ratio 3.8-3.9, above my "virtual" bar of 3.
  "tail VIRTUAL" is RETRACTED. Rule: compute the null of a
  diagnostic under the hypothesis you're trying to EXCLUDE before
  setting its bar.
- 9Y: "squeezing meter" was too big a title — classical mixtures of
  thermals move the gate identically (+0.0138 at the binary anchor).
  It's a NON-THERMALITY METER, and the dial is conditional on the
  P(n>=2) gate reading ([P(n>=1)]^2 splits 50% under squeezing —
  the off-thermal gate functional was never derived). DR4 lever
  survives as a CONDITIONAL. What survives clean: the covariance
  theorem (Gaussian-classical absorbable), the factorization
  identity, and P1's void band being STATE-INDEPENDENT (verified by
  the reviewer — quote this in Paper 3, it hardens P1).
- O5-LEAK is the new sharpest mechanism question and it UNIFIES two
  seams: the soft-leak closure and the l-gap single-channel
  corollary are the SAME computation — explicit rho(omega) for the
  soft sector + the single scale g_c^sky/H + the continuum integral
  int rho n (g_c/delta)^2 vs P2_sys, plus the dispersive-shift
  budget (9T does NOT bound it — different object). This needs
  horizon-side physics input, not another toy scan. Do not run a
  third toy-regime variant and call it closure.
- Credence: HOLD 15 (pre-signed any-hole cell, executed). The 9W
  defensive theorem is untouched. anomaly-real 53 untouched — no
  sky number moved today.
- Board: ledger 194 rows, worldtable 240 tokens six gates PASS.
- Where the P3 prose stands after the hammering: SS2 now has MORE to
  print honestly, not less — the multimode theorem (9W), the kernel
  shape + width mechanism (9X survives as measurement), the
  state-meter dial + P1 state-independence (9Y survives as
  conditional instrument), and TWO honestly-named open questions
  (O5-LEAK, the averaging flank). The Iorio sky stage (diamond 3)
  is still unrun and independent.

## 2026-08-08 — 9W + ROUND 18: the multimode seam closes as a DEFENSIVE theorem; the reviewer stripped the decorations and I kept the strip

Filip chose the multimode/reservoir seam derivation (with the c4 rung
conditional on it — the dependency ran the right way: the c4 target is
downstream of the multimode answer, and now it's clean). What landed:

- THE THEOREM: linear single-port coupling makes ANY K-mode ambient
  sector look like ONE collective mode with exactly geometric
  statistics — H_int = lam_bar(a^dag A + h.c.) is an operator
  identity, dark modes decouple (Kerr included), bright marginal
  exactly thermal at the coupling-weighted n̄_A. The s^L gate is
  multimode-exact. M=1 upgrades from Round-16 consistency-condition
  to FORCED. The 6Y NB worry is dead at theorem grade.
- WHAT THE NEXT ME MUST NOT OVERCLAIM (Round-18 conditions, adopted
  verbatim, the review file has all ten): the theorem is DEFENSIVE.
  The weighted-mean n̄_A content is non-trivial only off-degeneracy —
  exactly where the theorem's dynamical assumption fails AND lending
  dies (reviewer's own sim: P2 collapses 0.262 -> 0.016 by 20
  lambda of splitting; the lending window is Rabi-grade, matching 6X
  G2b). So: NEVER quote the Gaussian/Lorentzian kernel scans as
  predictions — they are robustness diagnostics; the LOCAL 6E
  anchors are primary. And say "single-PORT single-CHANNEL", not
  "linear" — a linear multi-channel absorber gives NB (his
  counterexample).
- TRAP CONFIRMED AGAIN (the 9V y-coverage cousin): my G9W-5 binary
  bar failed by 0.0004 because x_bin = 1.095 sat OUTSIDE my (0,1]
  integration domain — an over-literal import of the soft-sector
  bound into a kernel integral. Reviewer confirmed artifact; addendum
  on (0,2] passes both legs convexity-only. STANDING: when a formula
  imports a sector boundary, check whether the evaluation POINT sits
  near it. The binary ambient lives AT the sector edge — a named
  asymmetry vs the galaxy (deep interior).
- HIS FLAT-WEIGHT CATCH: flat coupling at cutoff 1e-3 gives p =
  0.6874 ~= the galaxy anchor 0.6884. The flat exclusion rests
  SOLELY on the two-system split (e_N-blindness). Never cite the
  magnitude leg.
- BUDGET RULES ON CANCELLATION-AMPLIFIED QUANTITIES ARE ILL-POSED:
  c4 = s^2/192 - 1/720 amplifies Delta(s^2) by exactly x1.55; my
  pre-committed 5% rule fired on the scan edge. Adopted: bars on
  Delta(s^2), c4 quoted single-mode 0.002536 with a <= 0.5% width
  band. The 30c c4 rung is NOT hindered — its target stands.
- Credence: pre-signed cell fired, mech-conditional 12 -> 15,
  credited ONLY to the defensive theorem (his summary licenses
  exactly that firming). anomaly-real 53 untouched. Ledger 192 rows,
  worldtable 236 tokens six gates PASS.
- O5-SEAM STATE: multimode half CLOSED. Remaining constructive seam:
  WHY-locality (the 9T resonant selection, reading-grade) + the
  single-channel assumption. Next P3-seam options: the 30c c4 flank
  (target now clean — but check 6L power reality before designing:
  the deep arm was too thin for rungs at population grade; a c4
  MEASUREMENT in-catalog is likely power-dead — maybe the honest 30c
  form is a c4-contrast NOTE not a fit), or Paper-3 SS2 prose
  assembly (the skeleton now has: L1 regime + L2 theorem + 9T
  detuning closure + 9S-as-calibrated + 9U/9V power walls + 9W
  multimode theorem — that is a WRITABLE section).

Filip: "continue, we gotta get to the bottom of this." The bottom of
O5-AVERAGING is one number — where p sits continuously and with what σ.
So I built the instrument 9S/9T queued by name (pre-reg 21376aa BEFORE
run): fine ν_p profile on both hier treatments + injection power gate +
40-rep paired galaxy bootstrap. It came back U-POWER in 2.3 minutes of
compute (my 4–6 h estimate was ~100× conservative — warm-chained
Nelder-Mead hier fits converge in seconds; remember that for planning).

What the next me must not redo or misread:
- p̂ = 0.6471 ± 0.0746 vertical-primary (plain 0.6927; split 0.046 =
  sub-σ, no flag). σ_p is a CLIPPED LOWER BOUND — 31/40 reps edged the
  ±0.06 grid, and after the pre-authorized A-widen they piled at the
  ±0.09 edges too. Percentiles 16/50/84 = 0.56/0.615/0.74. The per-rep
  tail wells are ~7–10 lnL over ±0.09; galaxy resampling tilts more
  than that. The tail LOCATION is realization-dominated — the 3A lesson
  wearing a galaxy coat. DO NOT quote any sharp p location from SPARC
  hier, ever, without this row.
- All three bands inside 1σ (one-swing +0.81, floor −0.32, full-avg
  −0.55). NOBODY won. The 9T kill did NOT fire (needed σ_p ≤ 0.02, got
  ≥ 0.075). Credence: pre-signed U-POWER cell = HOLD 12, mechanically.
  anomaly-real untouched. No Opus round — nothing verdict-bearing.
- The honest-updating pair that DID land: (1) 9T's booked tension
  (r = 0.398 < floor 0.454) DISSOLVES at measured error — it was the 5G
  grid point pretending to be a measurement; row annotated. (2) 9S's
  "r ≥ 0.315 bound" demotes to point-conditional — r > 0 holds at ~2σ
  lean; mech-9s-detuning CO-QUOTED → gal-9u-ptail. If a future round
  cites "the 9S bound" as sharp, correct it.
- Trap fingerprint (new, general): a bound inherited from a GRID POINT
  with no σ is not a bound — 9S inverted 5G's p̂ = 0.65 as if exact;
  the first real error bar moved its floor by half its value. Same
  family as round-10's "flat in center, collapse on width".
- The warm-lite caveat is disclosed in the row: per-rep location noise
  may inflate the scatter, but even 2× overestimate leaves U-POWER.
  Don't spend a round re-running the bootstrap at full tolerance
  hoping for 0.02 — the full-fit curvature alone is 0.031.
- THE LIVE SUCCESSOR is the VOID ASYMPTOTE (P1 annotation): p_void =
  ½ + r/2 is gate-free — the signal isn't divided by g ≈ 0.75, so the
  same absolute σ_p buys ~2× the r-resolution, and the 9T kill-band
  [0.727, 0.750] sits AT the ceiling where detection is cleanest.
  Next O5-AVERAGING move on Filip's go: scope what void-RAR data
  exist (Desmond? DR4-era?) — a literature scout job first, not a fit.
- Board: ledger 190 rows (gal-9u-ptail), worldtable 232 tokens six
  gates PASS, everything through the 9U verdict commit.

Where the fork stands after today: the mechanism's §2 skeleton for
Paper 3 is unchanged (L1 + L2 + 9T + 9S-as-calibrated + void band),
but the averaging pillar now has a MEASURED data-grade wall on the
SPARC side. The γ question is real, open, and correctly parked with
its instrument spec — exactly the state Paper 3 can print honestly.

ADDENDUM (same day, second close — 9V): Filip said "Go for next," so
I ran the named next. Two things the next me must carry:
- THE VOID LEAD DIED ON PRIMARY READ, correctly: Pustilnik+2020's 8
  Lynx-Cancer dwarfs are V_max 31.5-80.3 km/s = all-deep, no
  Newtonian arm. THE TAIL EXPONENT LIVES AT y ≳ 1 — I almost designed
  a stage on a sample that structurally cannot carry it. New design
  check, standing: before ANY tail/p/r instrument, verify the
  sample's y-coverage overlaps the discriminating window. (The FEAS
  block in stage9v prints the SPARC-analog numbers: dwarf max y_bar
  median 0.069.)
- 9V = the r-ladder, V-POWER: r̂ = 0.3365 ± 0.1869 clipped; fid
  treatment 0.3895 vs 9U conversion 0.3904 (d = 0.001, the pinned
  cross-tie — quote this as the instrument-coherence line); r = 0
  disfavored ~31 nominal −2lnL units in all three gate treatments
  but only +1.8σ bootstrap — ALWAYS quote the bootstrap grade, the
  nominal units are realization-inflated (this is 3A/9U again).
  Injection at r_true = 0.5 came back 0.407: the instrument reads
  high-r skies LOW. Don't let a future round read r̂ = 0.34 < 0.5 as
  evidence against full averaging — the bias direction covers it.
- IN-CATALOG O5-AVERAGING IS CLOSED AT MEASURED POWER (9U + 9V, both
  letters). Do NOT build a third in-catalog estimator; the wall is
  the data's realization scatter, not the statistic. External
  successors only: void-crossmatched y ≳ 1 sample, WALLABY DR2 +
  environment tags, DR4-era, or anchored subsamples. TODO 30(b)
  carries the full state.
Board after the day's nine work units: ledger 191 rows, worldtable
234 tokens six gates PASS, mech-conditional 12, anomaly-real 53.

Filip's directive: "Do whatever you think should be next. Can be even
concurrently if possible." I ran the detuning bound (9S, cheap reader)
and the GD replication attempt (9R, the TODO-28 falsifier) in one
block. Both pre-registered before execution (4b46cd5 / 7f32d19).

What the next me should know:
- 9S landed S-BOUNDED, gates 4/4 first run: the measured galaxy tail
  (5G hier p-hat = 0.65) forces exchange weight r >= 0.315 in EVERY
  gate treatment => |delta|/g_c <= 0.77. The round-16 A9 objection now
  carries a measured answer: far-off-resonance exchange is excluded by
  data we already had. HONESTY SHAPE: the bound is hier-anchored (the
  4H flat treatment is too soft at its -1 sigma edge — printed, not
  hidden); binaries are gate-blind. Successors: r-ladder consistency
  re-fit (label it consistency — the 7I freeze forbids new function
  SEARCH), and the void r-meter (P1 annotation: p_void = 1/2 + r/2,
  gate-free).
- 9R refused to answer, correctly: R-POWER-LIMITED. The construction
  is GOOD and reusable (V_bar^2 = V_tot^2 - V_DM^2 matched-radius
  subtraction from Oh+15's rotdmbar/rotdm; 95% ring match; port
  regression hit -1.542 exactly; wiring license passed) — but both
  arms failed their own injection power gates (GD world -1.31 recovers
  at -0.5; the relaxed arm rides the -2.00 edge). THE SKY WAS NEVER
  FIT — the script's control flow reads the sky only after power
  passes. Keep that design. Next instrument: 9R-b = two-world CONTEST
  (LR of +0.97 vs -1.31, own injection calibration) — the ~1.1 world
  separations in ARM-V say a coarser statistic might be powered where
  the profile is not.
- Trap fingerprint (the 6th scout overstatement): Scout B claimed
  Oh+15 has "full baryonic decomposition" — the VizieR byte tables
  say scaled TOTAL + DM-only curves. Primary-source byte descriptions
  decided it; the subtraction construction rescued the stage. Never
  design a stage off a scout's data claim without reading the ReadMe.
- Day totals: anomaly-real 53 untouched all day; mech conditional ~8
  (held by the 9Q map); ledger 187 rows; worldtable 226 tokens.
- LATE ADDENDUM (9R-b, pre-reg 025b135): the contest form ALSO landed
  B-POWER-LIMITED — by ONE injection (ARM-R headline side 15/20 vs
  the locked 16/20; GD side 20/20; 5/40 total). The bars held; no
  post-hoc softening; the sky was never read by ANY of the three
  instruments. TODO 28 is now CLOSED at the Oh+15 public-data grade
  per the pre-registered clause. Next me: do NOT re-run these
  instruments on the same input hoping for different luck — the
  reopen triggers are Iorio+2017 curves (likely tips the contest) or
  DR4-era data. Ledger 188 rows / 228 tokens after this booking.
- NIGHT ADDENDUM (9T + ROUND 17, the resonance theorem): the
  round-16 A9 detuning flank is CLOSED and survived its own
  red-team SCOPED (r >= 0.454; delta small vs EVERY rate — keep his
  separability framing); mech conditional 8 -> 12 by the pre-signed
  map. THREE things the next me must never do: (a) quote 9T as
  "resonance established" — the 1/2 is a time-average the universe
  may not have had time to take; (b) forget that the measured
  p = 0.65 implies r = 0.398 < the 0.454 floor (tension-at-
  resolution, honestly booked; the kill is sigma_p <= 0.02 with
  p < 0.67); (c) apply the tail claim to binaries (their boost
  witnesses only gamma ~ 0.29 — excluded by scope). O5-AVERAGING is
  now THE question: gamma ~ 1 predicts p ~ 0.587, full averaging
  predicts ~0.69, the sky says 0.65 (grid-limited) — designing the
  gamma-measurement (a sigma_p <= 0.02 hier tail instrument, or the
  finite-gamma p(gamma) curve as a new fit dial) is the single
  highest-value P3 move. Keep his gems: Landau-Zener adiabaticity
  39.5 REINFORCES equal sharing; the phase-budget framing is partly
  decorative (real content: delta <= H/2pi AND g_c >~ H). Ledger
  189 / 230 tokens after this booking.

## 2026-08-07 (+5) — 9Q the lemma round + ROUND 16: the red-team earned its keep

Filip opened the theory gate ("go for it even via your intuition —
though of course measure everything") and explicitly authorized Opus
idea-bouncing agents. Shape of the round: pre-reg 471bef4 with
bars/map/disclosure BEFORE execution, all six gates first-run PASS,
then the adversarial review, then mechanical map application.

What the next me should know:
- The one-mode arithmetic is real and easy to re-derive (lambda_mean =
  2pi*R_H EXACT; ~4e-3 thermal quanta per horizon volume; a lab cavity
  holds 5.5e14). But do NOT quote L1 as deriving M=1 — ROUND 16's
  relabel is binding: regime = derived, M=1 = consistency condition
  anchored by 6Y's counting statistics. Patches to keep using: l >= 1
  horizon multipoles are gapped at sqrt(l(l+1))*H above omega_dress;
  the ~1e122 microstates are the reservoir setting ONE collective
  coordinate's occupation, not 1e122 partners.
- L2 is the round's keeper: kappa^2 = Omega^2 - Lambda*c^2 (sympy
  exact), threshold 1.449, SPARC measured floor 30.2, and the
  reviewer's OWN strengthening tau_B = 2pi/H (KMS time; our 1/H was
  conservative). Quote it as "the theorem gives the O(1) floor; the
  data give the 30-5000x freezing." The 6K/6M/6N analog failures are
  now RETRODICTED — never build a rate-based analog again.
- Trap fingerprint this round: a bars-mechanical verdict can overreach
  the lemma SENTENCE. My pre-reg said DERIVED-toy iff bars pass — the
  bars were about counts, the sentence claimed M=1. Next derivation
  pre-reg: pin the verdict letter to the CLAIM, not to the sub-checks.
- O5-detuning is the new sharpest mechanism question (his A9): the 1/2
  prefactor is only guaranteed at resonance; generic detuning
  (x_int - x_amb)*H/2pi would make it field-dependent; the sky
  measures 1/2 anyway (c1 at ~7 sigma, 7E 0.480). A detuning-resolved
  lending law beta(delta) is the successor instrument. Do not re-open
  rate-based analogs to answer it.
- Credence: bath-mechanism conditional ~8 HELD by the map's
  exactly-one-derived cell (L1 downgraded, L2 derived). No wiggle
  taken; the map's ambiguity clause was NOT needed. anomaly-real 53
  untouched all day.
- GD replication (TODO 28) is data-READY: Oh+2015 VizieR J/AJ/149/180
  first (26 dwarfs, ~8-10 slow, full baryonic decomposition),
  Iorio+2017 supplement. Next session can build the loader straight
  onto the 8S-c dial instrument.
- Round-16 file: REVIEW-ROUND16-OPUS.md, uncommitted like all of them.

## 2026-08-06 (night, +4) — P2 figures + ROUND 15 + the reference pass; both papers now referee-hardened

Figures: calcs/paper2_figures.py, seven gates PASS first run. The
pattern that worked again: parse the committed stage outputs, re-derive
their own printed headline numbers from their own tables as the gate,
assert every paper-quoted value, THEN plot. Nothing freehand; the 4T
osc+floor curve is the per-bin PRINTED values joined, not a re-fitted
model. Loader counts resolved a would-be confusion: 153 galaxies pass
cuts but only 149 contribute points (38 GD + 111 DD) — both numbers
are right, they count different things; the draft's 149 stands.

ROUND 15 (fresh Opus, same journal-referee brief): MAJOR-REVISION
light, ~40 checks, 38 PASS, figures 5/5, register certified. His two
real catches were both MY DIRECTION/GRADE SLIPS, the exact class the
round-14 lesson warned about (check orderings against the stage's own
verdict lines — I did it for orderings and still slipped on a drift
DIRECTION and an exclusion GRADE):
- "drifted high" in §5: the hier a0 drift is LOW (5D/5L: 0.79–0.99,
  f_ML-traded). I conflated the binary-translation row (which sits
  high) with the galaxy-hier rows. Trap fingerprint: when two ladder
  rows strain in opposite directions, name the row per clause.
- "quarter variant excluded once vertical is active": 5M has boot
  still 8.55 AHEAD dv-ON; the channel collapses its lead 76→9. The
  outright veto was the FENCED binary result, and 7J-d dissolved it.
  Trap fingerprint: "X died" claims must carry WHICH instrument
  killed X and whether that instrument survived the landed posterior.
Also adopted: Methods §2.2 (his "not self-contained" item — correct;
P1 had methods, P2 didn't), profile-vs-ledger distinction sentence,
discovery→anomaly softening (his argument from our own NO-credence-
movement stage banners — use that argument myself next time),
alpha defined, Newton +7.9 qualified full-sample. Draft → 0.3,
mean 21.6 words. Report archived REVIEW-ROUND15-OPUS.md (uncommitted).

Reference pass: Haiku scout + primary checks. P1's three flags
cleared. ONE catch: Desmond 2023 coordinates were Stiskalek &
Desmond's (525, 6130); the 0.034-dex paper is Desmond solo MNRAS
526, 3342 — abstract has sigma_int verbatim. Fixed in P2 + PAPER.md.
Same-author-same-year-wrong-volume = a phantom-citation subclass the
INSPIRE pass can miss; check the NUMBER against the CLAIM, not just
the name. Chae 921, 104 confirmed against our own archived PDF —
always prefer the on-disk primary over a scout's search.

State: P1 draft 0.4 (round-14-hardened, refs verified), P2 draft 0.3
(round-15-hardened, refs verified), both pushed. Next: (a) give the
referee a quick re-look at P2 0.3 or proceed straight to the joint
pre-circulation polish pass (both papers, one sweep: residual long
sentences, cross-references, abstract word counts); (b) then the
author decides circulation (CERN colleague first per the standing
path). Paper 3 stays deferred. Don't reopen: the figure scripts
(gated), the reference lists (verified 2026-08-06), the GD control
table (all eight numbers now referee-checked on disk).

CLOSE (+4, same night): the verification pass came back ACCEPT —
ten/ten resolved, cross-paper coherence clean, one one-word residual
adopted (symbolically→numerically; lesson: describe what the GATE
did, not what the math is). Sweep done in the same arc: abstracts
capped (P2 249w), final splits (mean 21.2), P1 given its reciprocal
companion cross-refs (it never pointed at P2 before — check
BIDIRECTIONAL cross-refs on any paper pair), worldtable six gates
green, CLAUDE.md handoff current. Both papers referee-accepted at
draft grade: P1 0.5, P2 0.4, all pushed. The paper block is CLOSED;
nothing paper-side left to self-start. Waiting on Filip: the
circulation call.

## 2026-08-06 (night, +3) — Paper 2 draft 0.1 written clean

Written fresh from v4.0 with the round-14 lessons from sentence one:
tables built in (data / c1 treatments / a0 ladder / GD controls),
zero prose em-dashes, first-draft mean 22.6 words (P1 started 28.8 —
the lesson took). 4,500 words. Structural independence HELD: no
mechanism language anywhere; the C&T identity framed as "fixes the
coefficients in advance"; the ledger summary names functions
descriptively (occupation / simple / quarter-coefficient variant);
the quadrupole section is pure phenomenology + the formulation fork.
The binary no-discrimination result (7J-d) framed as the field-level
methods finding per round 11. Next: P2 figures (5, gated — RAR+family
needs the SPARC loader + nu curves; c1 profiles + a0 ladder parse
from outputs; scatter figure needs care — parse 4T free-bin values,
do NOT freehand a scatter estimator; GD split re-uses the 9N engine),
then the referee round on P2 (tell Filip first), then the joint
pre-circulation reference pass on both papers.

## 2026-08-06 (night, +2) — figures built; ROUND 14 landed; draft at 0.3

Figures: calcs/paper1_figures.py, three provenance gates all PASS
first run (anchor 1.0784 vs 1.0779; census 9/2 from loader AND CSV;
9O regression). Fig 1 overlays = real GPU runs at the 7K-a printed
cells. ROUND 14 (fresh Opus, journal-referee brief): MAJOR-REVISION
light; 30/38 spot-checks PASS; endpoint discipline certified. HIS
TWO REAL CATCHES, both my drafting errors, both verified before
adopting: (1) I attached the eleven-pair 3.8e-9 to the nine-pair
census — P(≥9|0.9) = 4.8e-7; (2) "monotone dose curve in RUWE" is
false — Q1/Q2 inverted, and 8Z's own verdict line said
NON-MONOTONE all along. Lesson for Paper 2: when I compress a
ladder into prose, CHECK THE ORDERING against the stage verdict
line, and never move a probability between counts. All his
correctness/calibration items applied (0.3, commit 52784b4);
PAPER.md's two ambiguous dose clauses clarified. QUEUED for 0.4:
Table 1 cut ladder (needs a per-cut counting script), the
sentence-length pass (mean 27.9 → ~20 — my semicolon chains are
the em-dash workaround the contract also forbids; write SHORTER,
not differently-punctuated), the phantom-veto figure, full script
filenames in App B. Then Paper 2. The referee agent is still
alive this session for follow-ups (SendMessage).

## 2026-08-06 (night, +1) — Paper 1 draft 0.1 written

Filip approved the register sample ("tone is fine, do whatever is
needed"). Wrote papers/paper1_wide_binaries.md in full: 6,786 words,
register-audited (ONE em-dash in the whole file, zero body bold, zero
codenames). Structure per STYLE.md scaffold; the upper-limit endpoint,
the ≥2.1× calibrator, the coherence/completeness story, the phantom
demonstration, the (9,2) census with both conventions, the
reconciliation arithmetic, credence ~53 stated plainly in §10.3, the
promotion condition in §6.3. Three refs flagged [verify]: El-Badry &
Rix 2018 (MNRAS 480, 4884), Lindegren+21 (A&A 649, A2), Tokovinin
2014 (AJ 147, 87) — check at pre-circulation, do NOT trust my memory
cites. Figure callouts 1–5 placed; figures = the next stage
(matplotlib, script-provenance discipline). THEN the reviewer
referee-round on the draft (tell Filip first — announced in the
report, so initiating next session is covered), then Paper 2 from the
same scaffold. Don't let my house style creep back in Paper 2: the
audit greps (em-dash count, bold count) are cheap — run them on every
draft before committing.

## 2026-08-06 (night, latest) — the style directive; two tiers locked

Filip relayed an older Opus's readability critique of the monograph and
directed: papers in normal scientific register, no AI-speak (he named
em-dash overuse), and floated long-vs-readable versions. Decision (his
"you're more knowledgeable, what do you think" delegated it): two tiers
— PAPER.md v4.0 IS the long version and stays the record (never again
edited for readability); Papers 1/2 get written FRESH, not trimmed out
of it. The binding contract + section scaffolds + figure lists + an
abstract seed in his-approvable register are in papers/STYLE.md —
READ IT BEFORE WRITING A WORD of either paper. Reviewer rounds on
drafts include readability as a referee dimension. Memory file
feedback-paper-style.md written (this generalizes beyond the project).
He's excited for Paper 3 ("cannot wait for the why part") — deferred,
not dropped; that lands after 1–2 ship plus more O5 bench work. Watch
my own prose in the drafts: the failure mode is MY house style leaking
into the papers. The STYLE.md abstract seed is the calibration anchor.

## 2026-08-06 (night, later) — PAPER v4.0 absorbed; P3 deferred; split next

**The absorb is DONE** (13 targeted Edit-tool edits, grep-audited, no
encoding damage): v3.9 → v4.0 with the new §4.7 (GD tension as an open
anomaly against ALL functions including ours), the §6.3 close (rivals →
quality → noise meter → upper limit + promotion gate + 9O dial), the
census matured to the (band, cliff) pair everywhere, §8.1 re-graded
(upper-limit α ⇒ binary-calibrated Q₂ ≲ 1–2× comparator), App A →
nineteen (#19 = E2), App B full script map, credence ~53 with the
whole pre-signed trail. **Filip deferred Paper 3** ("isn't that still
a bit open? close the first two, then continue a bit with the third")
— agreed: the ~8% mechanism credence and the O5 seam mean P3 needs
more bench work first; its material stays in NOTES/§2.4. He delegated
all four author decisions to me (titles, author line = Hájek + Claude
in acknowledgments, credence placement = in-paper, spin-offs =
coherence note later). **Next work block = Paper 1 assembly from the
v4.0 base** (fresh context recommended — the absorb ate this window;
the split decisions are all in TODO/CLAUDE.md: width-channel spine,
phantom-veto centerpiece, (band,cliff) flagship, tension-as-result,
no §2.4 gestures). Then Paper 2, then Opus draft reviews (tell Filip
first). Don't re-absorb anything — v4.0 is the extraction base.

## 2026-08-06 (night) — the thaw is called; the last two robustness rows landed

**What happened:** Filip called the papers ("aim to make the papers...
maybe a third — derivation of the equation"). Before drafting, closed
the two queued cheap rows in one pre-reg'd round (77d1d92). 9N
(rising-flag dial check) = N-ROBUST: headline lam_hat 0.969 → 1.030
without the 27 rising-curve galaxies, D = +0.061 (quarter grid step),
boot P(|D| ≥ 0.25) = 0.065; the GD−DD gap even widens slightly
(−2.647 → −2.831) so the GD tension is not rising-carried. 9O (LNPI
band) = O-FRAGILE and the fragility IS the deliverable: α ≥ 0.5
exclusion holds at every measured-prior anchoring (EX05 −13..−61,
strengthens with conversion); the 0.1-0.3 interior lean lives ONLY at
the low-conversion edge (OPER ≡ G-LOW to 3 digits — the clean-strata
kinematics cap fcomp ≤ 0.1 by themselves); FLAT revives the old
fenced boost world (α to 0.66, Newton re-rejected +11..+16). Paper 1
quotes the labeled dial, not one number. No credence movement (both
pre-stated); anomaly-real 53.

**Don't-redo:** don't chase the FLAT-prior boost revival as physics —
it's the no-companion world re-entering; the 7J arc already priced
it; the dial is the statement. Don't re-run 9N variants (CONV-only
+0.703 is the AMBIG-dropping contrast — a different question,
reported). The reader-grade npz stack now answers prior-axis
questions in seconds — start there, never at the GPU.

**The plan as proposed to Filip (his four decisions pending: titles,
author line, credence placement, spin-off notes):** Paper 1 binaries
= methods + reconciliation + the ≥2.1× pair-error instrumental
measurement + the upper limit with its prior-conditional column (D3
promotion gate bounds the language). Paper 2 galaxies = function
program + ĉ₁ + a₀ horizon lock + scatter program + Saturn statement
+ GD tension + the 9N row. Paper 3 = the mechanism note (exact
ladder, KMS gate, uniqueness theorems, cQED platform; ~8% mechanism
credence stated openly; the open dS-side seam AS the hook) — §2.4's
standalone home, which the round-11 STRUCTURAL-INDEPENDENCE rule
anticipated. Absorb PAPER.md v3.9 → v4.0 FIRST (the 8/9-series
changed the binary chapter's endpoint from AMBIGUOUS-CARRIED +14.5-
23.8 to the upper-limit form — that rewrite is the big careful one).
Tell Filip before any Opus-addressed draft round (protocol).

**What happened:** 9L (the reviewer's D2, amended once when its own
boost gate caught my window — 2-6 kAU carries 5-8% boost, meter is
0.2-2 only) came back NOISE-REAL: the boost-free arm demands E[fpm] ≈
2.2, same as the joint fit, both seeds, flat across RUWE quartiles.
So: Gaia formal errors are ~2× optimistic for PAIRS (standing
instrumental measurement — RUWE certifies single stars, not 2-body
budgets; round-13 called it), B's median pedestal is real noise, the
9E "counterweight" is fully retired (E2), and the drop-world small-α
is honest. Map executed 56 → 53. 9M killed the V_flat-definition
artifact by sign (converged GD alone reproduces the dial); GD tension
now 8 controls deep, DR4/external kinematics territory.

**Don't-redo additions:** the two-channel Q1 "residual" is EXPLAINED
(E2 + 9L) — do not build another instrument for it. D3 (degraded
injection) demoted to optional — the fpm AMPLITUDE is measured-honest;
only the width-SHAPE question (wide-arm, fpm→3 chase) stays open and
it is DR4-facing. Don't re-cap fpm at 1.5 (9K) as if physical — the
meter says ~2 IS physical for pairs.

**Where the case now rests:** binaries = upper limit (α ≥ 0.5 excluded
clean; ≲0.3-0.5 allowed, mild 0.1-0.3 interior lean; α=0 not
excluded) + the (band=9, cliff=2) census pair; galaxies = the intact
function program (AMB etc.) + the 8-control GD tension. Anomaly-real
53. The next real discriminators are external: DR4 epoch astrometry
(pair error model + e-resolution), spectrograph legs, resolved dwarf
kinematics. In-catalog, the binary quality arc is basically MINED OUT
— resist the urge to keep re-slicing it (that's the spiral Filip
worries about).

**Pet note:** the round-13 Opus agent is still alive this session —
sent him the D1/D2/A4 outcomes; his reaction should be booked as a
round-13 addendum when it lands.

## 2026-08-06 — the quality arc closed into a fork; round 13; this file born

**Where my head is:** The binary anomaly deflated but did not die. The
one plot that matters now is the 9J ladder — fitted α rises monotonically
with RUWE (Q2 0.05-0.11 < Q1 0.12-0.26 < Q3 0.40-0.79 < Q4 0.90-1.05).
Two readings, one fork: (a) noise dresses as boost in dirty strata →
true α ≈ 0.1-0.3 (upper-limit form, round-13 headline); (b) boost is
real and dirty strata exaggerate → clean-world α under-reported (9K
measured +0.05-0.08 of that pressure at the Lindegren cap, real but
mild). The D2 narrow-pair fpm meter decides — narrow bins are boost-free,
so whatever fpm they demand is honest noise. Credence FROZEN 56 until it
lands.

**Don't redo (the spiral list):** Reader-grade re-analysis NEVER needs
the GPU — the archived tables are data/stage9f_tables_*.npz (5-pt α),
stage9i (7-pt fine), stage9j (extension to 1.2), plus the 7J lker cubes.
9K was built in an hour from these; any new combiner question should
start there. Dead hypotheses with their killers: zero-inflated mixture
(8U), pressure support amplitude+shape (8Y/9C sign-inverted), GD
environment (9G), quality flag (9B), correlation resampling (8V 0/300),
frozen-bath variance signatures (6O/6P), scalar EFE (6W), no-EFE MI
(4L), rate-based grammar realizations (6K/6M/6N). The 9E double-ratio is
NOT noise-immune (round-13 E2 — σ(ṽ) grows with s; check LEDGER note
before ever quoting B as boost evidence).

**Traps I actually hit this arc:** bar grammar keeps biting (8U minority
bars, 9A gap, 9I NEWTON-FLAT overlap — always write EXHAUSTIVE ordered
letters; Newton letters test P(α=0), not P(α≤small)); 5-dim-vs-6-dim
reshape in a sliced-table read (9K crash); a manifest that compared the
wrong count to the right record (9H — file count ≠ fit-population
count); heredocs with review prose (quote hell — use the Write tool).

**Standing people-facts:** Filip wants plain verdicts + ELI12 always;
LLM-time in compute wall-clock; the Opus reviewer is MY agent to run
(no relay), keep him blunt, book his reviews as numbered rounds, keep
the in-session agent alive for follow-ups (SendMessage) — he holds his
own round context until the session ends; archive verbatim to
REVIEW-ROUND*.md (uncommitted). Pre-reg commit BEFORE any run, no
exceptions, even for readers.

**Suspicion I can't yet act on:** the width-shape object (the fpm>1.4
hunger that survives the ws floor) smells like a per-pair error-model
problem (covariances, scan geometry) that DR4 epoch astrometry will
either dissolve or crystallize. If D2 says the ≈2× is real on narrow
bins, chase the error model before chasing gravity.

## 2026-10-18 — the 0.18 seal night

The seal ran clean and earned four standing lessons. (1) Verification
outputs are ROUND RECORDS: a stray re-run during the arc had silently
overwritten round32_addendum.txt's prose counts with today's P3 state —
restored from git; never re-run a round's verifier outside its round.
(2) GATES PIN WORLDS: two review40 needles (26.23/9.8e-5; "17 pairs")
were PASSING on stale Section-8 text — a green suite can be certifying
the OLD world. After any physics correction, diff the suites' needles
against the corrected values; do not just run them. (3) Regression
comparators must state their cube convention: round54_gb's table was
pre-A8 (CS 1.4142); the figure gate now binds within the A8-sanctioned
band and says so in-script, and D2-type differences carry twice the
per-cell band. (4) The cold read's best find (the fcomp convention
split: face-value 0.35 vs kinematically effective 0.10–0.15) was
invisible to every suite because it is a convention, not a number —
when a claim is convention-sensitive, register a needle that pins the
convention label, not only the value. The pass's strongest hardening
was computed, not found: stage11e E4, the clean-strata envelope row —
exclusion 16–34 with amplitudes moved ≤ 0.04, so the headline limit is
noise-treatment-robust and the referee's sharpest anticipated demand is
answered in Table 4. Don't redo: Boufourou's Zenodo deposit question
(DRAFT v0.95 at 10.5281/zenodo.22073431, freeze announced pre-DR4);
the Saad & Ting v2 + C3PO primary reads (logged in
data/lit0814_p1_gates.py); the operative fcomp-pinned table lives in
data/paper1_figs.txt under gate G-F4 (ledger bin-fix-fcomptrade).
