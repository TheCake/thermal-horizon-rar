# Stage 4QG: the depth term in the stratified model, with both noise axes open (plan, written before any run)

Written 2026-12-15 in the evening, before any script of this stage exists. EDR3 only: the 14,071
pairs of Paper 1 on velocities with the turn of the axes removed, the stratified fits of stage 4QE
(tag c20, ceiling term 2.0). No DR4 table is read, no archive is asked, nothing here is a
registered test of the DR4 plan and no credence moves by it.

## Why

Stage 4QF found that the statement "the clean strata prefer zero amplitude" rested on the end of
the noise grid. With the noise factor FPM free above 3.0 one family prefers an amplitude of 0.2
and FPM piles on the new end 4.2; with the second noise width WS free instead, the amplitude stays
on zero and WS piles on its new end 0.10. Both axes free together has not been run, and neither
has found its upper end. Separately, the forward model lacks the depth term: the two stars of a
pair lie at different distances while one distance is used for both, which adds to the relative
velocity a vector along the pair's systemic motion that grows with separation. A model without it
can only take such scatter as noise or as amplitude.

Expectation stated honestly beforehand: the depth term is 0.001 to 0.003 of the velocity scale at
0.2 to 2 kAU, where 9,950 of the 14,071 pairs lie, and 0.02 to 0.15 at 6 to 50 kAU. It cannot be
what the noise factor asks for in the close pairs. It can matter for the amplitude, which acts
at wide separations.

## The model term (fixed now)

For a simulated pair k, matched as now to a real pair i of the same stratum and separation bin
for its observational properties:
- zeta_k = z_k / s_k, the line-of-sight offset of star 2 from star 1 over the projected separation,
  from the simulated orbit itself, so that depth and orbital velocity are drawn jointly under the
  gravity law of that grid node.
- kappa_k = q_i * s_k^1.5, with q_i = kappa_i / s_i^1.5 of the real pair and
  kappa_i = (systemic tangential velocity * angular separation) / (velocity scale), all three of
  the real pair, the systemic proper motion being the mean of the two stars in the common frame.
- psi_i, the angle from the separation vector to the systemic proper motion of the real pair.
- The scaled relative velocity of the simulated pair gets the added vector
  -zeta_k * kappa_k * (cos psi_i, sin psi_i) in the frame (along the separation, across it),
  before the noise is added and before the histogram and its selection weights are formed.
The term has no free parameter. Not included, and said so in every output: the turn of the axes
and the radial-velocity term inside the model's selection step (the catalogue was cut on the plain
difference), and the radial-velocity term of the pairs without a catalogue radial velocity.

## Checks before any read (each must pass, or the stage stops there)

- G1: with the switch off, on the joint grid of this stage, the tables restricted to the old nodes
  equal the c20 tables in every bit.
- G2: with the switch on and the term multiplied by zero, the tables equal those with the switch
  off in every bit (on a reduced grid, to keep the run short).
- G3: size. On the Newtonian node of the model, the ratio of medians of the scaled velocity, 6-30
  kAU over 0.2-2 kAU, with the term on over off, is +0.008 within 0.004 (the value the injection
  of stage 4QC gave for the depth term alone; the paper prints 1.008).
- G4: the median of |zeta| over the simulated pairs of the Newtonian node lies between 0.5 and 0.7
  (0.58 for isotropic orientations), and the mean of the signed added component along the
  separation is zero within its Monte Carlo error.
- G5: the real pairs' kappa as the model computes it has medians within 10 percent of those of
  data/stage4qc_geometry.txt near 9, 16 and 30 kAU (0.031, 0.078, 0.26).

## The runs

Joint noise grid: FPM with 4.2 and 6.0 added above 3.0; WS with 0.10 and 0.20 added above 0.045;
everything else as in tag c20; eccentricity cell pinned as in stage 4QF. Realization 31.
- R0: simple family, depth term off.
- R1: simple family, depth term on.
- R2, R3: the same for the occupation family. Run only if the line of the simple family is
  GEOMETRY EXPLAINS or PARTLY; if it is DOES NOT EXPLAIN the occupation family is not run.
Cost: not measured; from the single-axis runs of stage 4QF about 1.3 hours per run, so 2.6 hours
for R0 and R1 and 2.6 more for R2 and R3. The first run gives the rate.

## What is read, and the lines (fixed now)

Read on corrected velocities with the readers of Paper 1: E, E10 and A as in stage 4QF, the
posterior of the amplitude and of the companion fraction, the posterior of FPM per clean stratum
in the joint fit and of WS, each for R0 and R1.
R0 by itself (both noise axes open, no depth term), with the lines of stage 4QF part D per axis:
RESOLVED, BRACKETED or CARRIED; and whether the result WEAKENS (E below 5 or A above 0.05).
R1 against R0:
- GEOMETRY EXPLAINS: in R1, A is at most 0.05 and the largest share of the amplitude posterior is
  on zero, where in R0 A was above 0.05; or, if A is at most 0.05 already in R0: the posterior
  mean of FPM of the first and of the third quartile falls by at least 0.5 from R0 to R1.
- DOES NOT EXPLAIN: A changes by less than 0.03 and the posterior means of FPM of the first and
  third quartiles change by less than 0.2.
- PARTLY otherwise.
- In every read: FAILS if E is below 0.
My statements, with probabilities: in R0 A is above 0.05, 0.50; in R0 both noise axes are
RESOLVED or BRACKETED (neither CARRIED), 0.55; GEOMETRY EXPLAINS 0.15, PARTLY 0.40, DOES NOT
EXPLAIN 0.45; E is at least 5 in every read of this stage, 0.90.

## What each outcome means

- R0 with both axes bracketed gives the stratified numbers on a noise grid that no longer cuts the
  posterior: these, with their spread over realizations from stage 4QF, are what Paper 1 can print.
- GEOMETRY EXPLAINS or PARTLY: the depth term belongs in the model of the paper and of any later
  test; the occupation family is run, and the paper's numbers are those with the term on.
- DOES NOT EXPLAIN: the term is reported as tried and small; the small amplitude at free noise is
  then a property of the fit that geometry does not remove, and the paper says so.

## Addition, 2026-12-15 22:18 UTC: the checks, the read of R0, and why R1 is run although G3 failed (written before R1)

The checks (data/stage4qg_gates.txt, which is not rewritten). G1 PASS: R0 restricted to the old
nodes equals the c20 tables, largest difference exactly 0 in 20 arrays. G2 PASS: with the term
multiplied by zero the tables are identical byte for byte to those with the switch off. G4 PASS:
the median of |zeta| over the simulated pairs is 0.5777 (0.5774 for isotropic orientations). G5
PASS: the real pairs' kappa medians are 0.03132, 0.07849 and 0.26067 against 0.03132, 0.07849 and
0.2607 of stage 4QC. G3 FAIL: the ratio of medians with the term on over off is +0.0144, against
the mark +0.008 within 0.004.

The mark of G3 was centred on the wrong number, by my misreading of stage 4QC. Its output of
2026-12-09 (data/stage4qc_geometry.txt) gives the ratio 0.9960 with both terms off and 1.0080 with
the depth term alone: the effect of the term, on over off, is +0.0120 there, and the 1.008 that
the paper prints and that I took as the mark is a ratio to the median of the template. Against
+0.0120 the model's term is 1.20 times as large pooled over the strata (+0.0144) and 1.08 times
weighted by the real pairs (+0.0130). The model draws the depth from its own orbits and the
injection from an assumed law, whose own settings differ by a fifth among themselves. The
ingredients of the term are exact (G4, G5) and so is its plumbing (G1, G2).

A mark cannot be moved after its number is seen and the check then called passed. So: G3 stays on
record as FAILED against its mark as written. R1 is run all the same, for the reason above; the
rule of this plan that each check must pass is set aside for G3 alone, by this addition, before
R1 is run; every read of a run with the term on carries that sentence; and it is put to the
author, whose judgement that the stage should have stopped would void those reads.

The read of R0 (both noise axes open, no depth term; simple family; data/stage4qg_read.txt): E
29.47, E10 29.47, A 0.0017. The amplitude posterior has 0.991 on zero. The companion fraction is
wholly on 0.10. The posterior means of FPM in the joint fit are 2.65, 1.99 and 3.06 (first to
third quartile), with 0.19, 0.10 and 0.35 of the posterior on the added nodes; in the third
quartile it has two humps, 0.195 on 6.0 and 0.185 on 2.1. WS has 0.81 on 0.10 and nothing on
0.20. Lines: WS BRACKETED; FPM CARRIED by the letter, since the largest share of the third
quartile is on the outermost node, by 0.01; the result neither WEAKENS nor FAILS. My statements:
A above 0.05 in R0 (0.50), no; neither noise axis CARRIED (0.55), no by the letter.
With both noise axes open the amplitude of the simple family is back on zero. The preference for
0.2 of stage 4QF part D appeared when all further width had to pass through the noise factor.

A change to the runs, made before they are run: R2 (occupation family, joint noise grid, no depth
term) is run whatever the simple family reads, because the stratified numbers of the paper need
both families on this noise grid. R3 follows the rule of the plan. Durations so far: R0 45 and 26
minutes.

## Addition, 2026-12-16 01:47 UTC: the outcome (four runs, realization 31)

Runs: R0 2026-12-15 20:38 to 21:49 UTC; R1 22:18:54 to 23:27; R2 23:27 to 2026-12-16 00:34:56
(its identity on the old nodes exactly 0); R3 00:36 to 01:44:41. About 71 minutes each. Output:
data/stage4qg_read_all.txt (13 of 13 checks; the reader returns the committed c20 values to every
digit when R0 is cut to the old nodes). Every read of R1 and R3 is made with check G3 on record as
failed against its mark as written (addition above).

| run | E | A | amplitude posterior on 0 / on 0.2 | FPM mean, joint fit, Q1 / Q2 / Q3 | WS on 0.10 |
|---|---|---|---|---|---|
| R0 simple, no depth term | 29.47 | 0.0017 | 0.991 / 0.009 | 2.65 / 1.99 / 3.06 | 0.81 |
| R1 simple, depth term | 30.77 | 0.0422 | 0.789 / 0.209 | 3.06 / 2.34 / 3.28 | 0.62 |
| R2 occupation, no depth term | 18.97 | 0.0018 | 0.991 / 0.004 | 2.65 / 1.99 / 3.06 | 0.81 |
| R3 occupation, depth term | 20.74 | 0.0017 | 0.993 / 0.002 | 2.53 / 2.03 / 2.58 | 0.78 |

In all four the companion fraction is on 0.10 (0.9997 or more), so E10 equals E; nothing of the
posterior of WS is on 0.20; and the amplitude posterior has at most 0.004 on 0.3 or above.

The noise axes (lines of stage 4QF part D). WS: BRACKETED in all four runs, with its largest
share on 0.10 and the rest on 0.045 (with the depth term 0.05 to 0.06 also on 0). FPM: its posterior in the joint fit is broad from 1.2 to 2.4
with a second hump on the outermost node 6.0 (0.17 to 0.34 of the first and third quartiles);
by the letter CARRIED in R0, R1 and R2, where that hump is the largest single share of a quartile
(by 0.01 in R0 and R2), and BRACKETED in R3. None of the runs WEAKENS or FAILS.
In the code the second width is a floor added in quadrature to the scaled formal error of each
pair, in km/s (calcs/stage9i_finealpha.py, lines 663-668): the clean strata ask for a floor near
0.10 km/s.

The depth term. Lines, applied mechanically: R1 against R0 PARTLY (A changes by 0.040, the FPM
means of the first and third quartile rise by 0.41 and 0.22); R3 against R2 PARTLY (A unchanged,
the FPM mean of the third quartile falls by 0.48 and of the first by 0.11). The two families do
not move the same way: with the term the simple family gets a fifth of its amplitude posterior on
0.2 and asks for more noise, the occupation family stays on zero and asks for less in one
quartile. E rises by 1.3 and 1.8. What I had supposed before the stage, that the model without
the term was taking its scatter as noise and as a small amplitude, is not what the runs show: the
term removes neither.

My statements: in R0 A above 0.05 (0.50), no; in R0 neither noise axis CARRIED (0.55), no by the
letter; R1 against R0 PARTLY (0.40), met, and I had given DOES NOT EXPLAIN 0.45; E at least 5 in
every read (0.90), yes, the smallest is 18.97.

What this means, by the plan's own section, with stage 4QF. With both noise axes open, both
families of realization 31 prefer zero amplitude and exclude 0.5 by 19 to 31 units; the preference
for 0.2 of stage 4QF part D belonged to a grid on which only the noise factor could grow. By the
plan the depth term belongs in the model (PARTLY), with the caution that its size check failed as
written and that its effect is smaller than the spread between realizations measured in stage 4QF
(standard deviation 3.5 and 5.9 in E). Not run: the other realizations on this noise grid; where
in separation the floor of 0.10 km/s comes from.

## Addition, 2026-12-16 07:22 UTC: three further reads, fixed before any of them (the author: "Ok go for it")

The author has read the outcome above, with the failed size check, and gave the go for the two
steps I had asked for: a second realization on the open noise grid, and where the floor of about
0.10 km/s comes from. He gave no word to void the two runs with the depth term; they stay on
record with the failed check beside them. A third read is added here because it costs no GPU
and can undo the floor as a finding. EDR3 only; no DR4 table is read; moves no credence.

### Part H: realization 101 on the open noise grid (GPU, two runs of about 71 minutes)

R4 = simple family, realization 101, no depth term; R5 = occupation family, realization 101, no
depth term. Same joint noise grid as R0 and R2, same wrapper, corrected velocities, ceiling 2.0.

Check H1, before any read of a run: its tables restricted to the old nodes of the noise factor
and of the second width equal the tables of the same realization and family from stage 4QF
(tags c20r101s and c20r101b) exactly (largest absolute difference 0). A run that fails H1 is not
read.

Lines, each on its own quantity, so that every outcome has a name:
- Z, zero preferred. REPRODUCED if the share of the amplitude posterior on the node 0 is at least
  0.90 in both runs; PARTLY if it is at least 0.50 in both and below 0.90 in at least one; NOT
  REPRODUCED if it is below 0.50 in at least one.
- X, the exclusion of an amplitude of 0.5. HOLDS if E is at least 5 in both runs; WEAKENED if E
  is at least 0 in both and below 5 in at least one; FAILS if E is below 0 in at least one.
- F, the floor. REPRODUCED if the second width is BRACKETED (line of stage 4QF part D) with its
  largest share on 0.10 in both runs; MOVED otherwise, and the posterior is printed.
The companion-fraction posterior and the noise factor are printed without a line.

On the capped grid this realization gave E 30.74 (simple) and 25.90 (occupation), A 0.000 and
0.008. My statements: Z REPRODUCED 0.70; X HOLDS 0.95; F REPRODUCED 0.75; E above the values of
realization 31 (29.47 and 18.97) in both runs 0.60.

### Part S: where the floor comes from (stored tables, no GPU)

The stored tables keep the model log-probabilities of every separation bin apart (0.2 to 2, 2 to
6, 6 to 20 and 20 to 50 kAU), and the likelihood is a product over the bins. So the fits can be
read again with the second width taking its own value in each separation bin, every other axis
shared and marginalized exactly as in the reader of this stage, with the reader's prior on the
second width applied in each bin. Read for R0 and R2 (lines), and printed for R1, R3 and, when
they exist, R4 and R5.

Check S0, before any read: with the four values forced equal, the new reader returns E, A, the
amplitude posterior and the posterior of the second width of data/stage4qg_read_all.txt to
every printed digit. A reader that fails S0 is not used.

Lines:
- S1, where. A separation bin asks for the floor if its share of the posterior on a second width
  of 0.10 km/s or more is at least 0.50. ALL SEPARATIONS if all four bins ask in both runs; CLOSE
  ONLY if, in both runs, both bins below 6 kAU ask and neither bin above 6 kAU asks; WIDE ONLY if,
  in both runs, both bins above 6 kAU ask and neither bin below asks; MIXED in every other case,
  with the table printed.
- S2, zero preferred when the floor is free in each bin: HOLDS, PARTLY, MOVES by the thresholds
  of line Z (0.90 and 0.50) on R0 and R2.
- S3, the exclusion when the floor is free in each bin: HOLDS, WEAKENED, FAILS by the thresholds
  of line X on R0 and R2.
Printed without a line: the same split for the noise factor with the second width shared, and
for both together; the companion-fraction posterior in each read; and, at the best node of the
shared fit, how much of the difference in log-likelihood between the amplitudes 0 and 0.5 comes
from each separation bin.

What each outcome means for Paper 1 (fixed now). I expect the amplitude to act mostly in the two
bins above 6 kAU (the last printed quantity says whether it does; the words CLOSE and WIDE below
are read with it). ALL SEPARATIONS with S2 HOLDS: the floor behaves as a term of every pair, and
the paper may say that zero is preferred with the floor free. CLOSE ONLY: the demand comes from
pairs in which the amplitude has no leverage; if S2 HOLDS, zero is preferred without the floor
in the wide pairs, which is stronger than what R0 and R2 show; if S2 is PARTLY or MOVES, the paper
must say that the preference for zero rests on giving wide pairs the floor found in close pairs.
WIDE ONLY: the floor competes with the amplitude in the bins that carry the test, the paper says
so, and what it may claim is what line S3 leaves. In every case the exclusion is quoted from S3
beside the value of the shared fit.

My statements: S1 ALL SEPARATIONS 0.35, MIXED 0.30, CLOSE ONLY 0.25, WIDE ONLY 0.10; S2 HOLDS
0.55; S3 HOLDS 0.90.

### Part T: can the difference between realizations make the floor? (stored tables, no GPU; after Part H)

Stage 4QF part C found that a sky drawn from one realization and read with the tables of the
other loses 5 to 10 units of E and returns an amplitude of 0.10 to 0.17. The same could happen
on the axis of the second width: model histograms that differ in their fine structure from the
sky are helped by broadening. Test, per family: draw 200 skies from the tables of realization
31 (R0, R2) at amplitude 0 and at the best node of the real sky in the joint fit for every
other axis (the shared axes at their joint best values, the two axes fitted per stratum at that
stratum's best values), but with the second width set to 0.045 km/s (truth below the floor); read each sky with the tables of the same realization (own read) and with those of
realization 101 (R4, R5; cross read), with the reader of this stage. Quantity: per sky, the
share of the posterior of the second width on 0.10 km/s or more; its median over the 200 skies.

Lines. The own read is the control: if its median exceeds 0.20 the test is VOID. Otherwise, by
the median of the cross read in both families: MADE BY THE TEMPLATES if it is at least 0.50 in
both; NOT MADE BY THE TEMPLATES if it is at most 0.20 in both; UNDECIDED in every other case.
Printed without a line: the same with truth 0 for the second width; the amplitude and E of the
cross reads; the reverse direction (drawn from 101, read with 31).

What it means: MADE BY THE TEMPLATES withdraws the floor as a property of the sky (it is then a
property of comparing a sky with a finite model population, and the paper says that); NOT MADE
leaves the floor to the sky and to what parts H and S say about it.

My statements: NOT MADE BY THE TEMPLATES 0.50; UNDECIDED 0.25; MADE 0.25.

## Addition, 2026-12-16 07:37 UTC: the outcome of Part S, and two further reads fixed before they are made

### Correction to Part H, written before its runs

The addition of 07:22 UTC names the reference of check H1 as "tags c20r101s and c20r101b" of
stage 4QF. Those tags do not exist: realization 101 is one of the two realizations of the paper
and was never run under a tag of its own; its tables on the capped grid are the cells 101 simple
and 101 BE of tag c20 (stage 4QE), which stage 4QF read and printed (E 30.74 and 25.90). Check
H1 compares against those cells. Nothing else of Part H changes. The mistake was mine and was
found by the helper who prepared the runs, before any run.

### Part S, outcome (calcs/stage4qg_split.py -> data/stage4qg_split.txt; 12 of 12 checks; no GPU)

Checks S0 and S0b pass (the sum over the separation bins returns the reader's table to 1e-11;
with the four values forced equal the split reader returns E, A and both posteriors of
data/stage4qg_read_all.txt to every printed digit, for R0 to R3).

With the second width free in each separation bin (R0 simple, R2 occupation; the two agree to
the third digit), its posterior sits on:

| separation | 0.2 to 2 kAU | 2 to 6 kAU | 6 to 20 kAU | 20 to 50 kAU |
|---|---|---|---|---|
| second width, km/s | 0.20 (1.000), the end of the grid | 0.10 (0.997) | 0.045 (0.95), 0 (0.05) | 0 (0.53), 0.045 (0.47) |

Lines: S1 CLOSE ONLY. S2 HOLDS (share of the amplitude posterior on zero 0.994 and 0.988). S3
HOLDS (E 29.60 and 16.72; in the shared fit 29.47 and 18.97). The companion fraction stays on
0.10. Of the difference in log-likelihood between the amplitudes 0 and 0.5 at the best node,
25.6 of 34.6 (R0) and 16.3 of 24.0 (R2) come from the bin of 6 to 20 kAU, 0.5 and 0.1 from the
closest bin: the amplitude is tested above 6 kAU, as expected. Median formal error of a pair's
velocity: 0.0135 to 0.0150 km/s in every stratum and bin.

So, by the plan's own section: the demand for a floor comes from pairs in which the amplitude
has no leverage, and zero amplitude is preferred without the floor in the wide pairs. The floor
of "about 0.10 km/s on every pair" of the outcome above was the average of a demand that falls
with separation. In the closest bin it sits on the end of its grid (and, when the noise factor
is split instead, that factor sits on its end, 6.0), so its size there is not measured. Read
against the orbital speed of each bin, the demanded width is a roughly constant share of it; a
statement of that kind has no script yet and is printed by the read below before it is used.

My statements: S1 CLOSE ONLY had 0.25 (ALL SEPARATIONS 0.35); S2 HOLDS 0.55, met; S3 HOLDS
0.90, met.

Three outside readers were asked, without my list or with it, what the floor could be (their
texts are kept out of the repository). Two things they proposed are taken up here because they
cost no GPU.

### Part S2: further prints from the stored tables (no lines; no GPU)

For R0 and R2 (and R1, R3 for comparison), printed without a line:
(a) the joint posterior of the noise factor and the second width in the shared fit, per clean
    stratum: one reader pointed out that 6.0 times the formal error with 0.045 km/s, and 1.5
    times with 0.10 km/s, give the same total width of 0.10 km/s, so the second hump of the
    noise factor on its last node may be the same demand written twice;
(b) per separation bin, at the best node of the split read: the observed counts and the model's
    expected counts per velocity bin (summed over the angle groups), once with the second width
    at 0 and once at the bin's preferred value, and the gain in log-likelihood per velocity bin:
    whether the floor is asked for by the slowest pairs of a bin (the model predicts more slow
    pairs than are seen) or by its tail;
(c) per separation bin, the median circular speed of the pairs and the ratio of the preferred
    second width to it.

### Part U: the same pairs in the two releases (no GPU; stored pulls; no new archive query)

Why. If the floor is noise of the proper motions, a pair's velocity differs between EDR3 (34
months) and DR4 (66 months) by about that much. If it is a property of the orbits in the model
(too many slow pairs), or a motion that is constant over years, it does not: the two releases
then agree to within their formal errors. This needs no model.

This part reads the DR4 proper motions already pulled for the pairs of the descriptive read of
this month (14,070 pairs; the pulls and their archive job identifiers are on record and are
printed with the result). It reads no pair that has not been read, forms no statistic of the
amplitude, fires no letter and moves no credence.

Pairs: those of the three clean strata of the stage 4QG fits for which both stars have a DR4
proper motion in the stored pulls (the pairs lost for that reason are counted). Per pair: the
relative velocity from the EDR3 proper motions and from the DR4 proper motions, both with the
turn of the axes removed, both converted with the same distance (the one the paper's velocities
use), in km/s; d = the first minus the second, two components.

Per separation bin, pooled over the clean strata:
- S_d, the spread of d per component (1.4826 times the median absolute deviation, the two
  components pooled);
- S_f, the same statistic expected from the formal errors alone when the DR4 solution contains
  the EDR3 data (variance per pair and component: EDR3 squared minus DR4 squared), from 1000
  draws with the pairs' own errors; beside it the value for independent errors (the sum);
- X = sqrt(S_d^2 - S_f^2), zero if negative, with the 16th to 84th percentile over 1000
  resamplings of the pairs.

Lines, on the two bins below 6 kAU, where the fits ask for a floor W of 0.20 (0.2 to 2 kAU) and
0.10 km/s (2 to 6 kAU):
- CHANGES BETWEEN THE RELEASES if X is at least 0.6 W in both bins;
- THE SAME IN BOTH RELEASES if X is at most 0.3 W in both bins;
- BETWEEN in every other case, with the table.
Printed without a line: X in the two bins above 6 kAU; X in each bin by thirds of distance, by
thirds of angular separation, and for pairs with a star brighter than G = 13 against the rest;
the share of pairs with |d| above five times its formal error.

What each outcome means (fixed now). CHANGES: the floor is in the measured proper motions:
random error of the releases beyond the formal one, or companions with periods of years, whose
pull on a proper motion differs between a 34-month and a 66-month baseline; the split by
distance then says whether it is angular (X growing with distance) or a speed. THE SAME: the
floor is not random error of either release and not companions with periods of a few years;
what remains is the orbit population of the model (for instance too many pairs near the slow
end of very eccentric orbits), a motion constant over years (companions with long periods), or
an error common to both releases (two close images disturbing each other in the same way in
both). The last is separated from the first two by the split in angular separation of part S2
and here. Neither outcome changes lines S2 and S3.

My statements: THE SAME 0.50; BETWEEN 0.25; CHANGES 0.25.
