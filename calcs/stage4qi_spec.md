# Stage 4QI: does a larger model population resolve the amplitude? (plan, written before any run)

2026-12-16, about 13:15 UTC. EDR3 only; no DR4 table is read; moves no credence. Committed alone
and pushed before the first run. Additions are dated and precede the runs they concern.

## Why

Stage 4QH (calcs/stage4qh_spec.md, outcome): with the weight of the near-parabolic eccentricity
component fitted (0.15, bracketed), the clean strata neither exclude half the galactic strength
nor show an amplitude. Two model populations of 500,000 orbits put the amplitude in different
places (0.3 to 0.4, and 0.1), the curve of the likelihood over the amplitude nodes is uneven by
up to 12 units between neighbours, and Newtonian synthetic skies read with a population other
than the one they were drawn from leave a median of only 0.08 to 0.10 of the posterior on zero.
Combining two populations cell by cell moved the share on zero to one half and smoothed the
curve. Whether Paper 1 must say "not resolved by these data" or "not resolved by a model of
this size" depends on what a larger model does, and so does the design of any DR4 test.

## The runs

Weight 0.15; the wobble factor on the nodes 0.25, 0.35, 0.5, 0.7 (free below 0.7, as stage 4QH
found it wants to be); the open joint noise grid; no depth term; corrected velocities. Model
populations 31, 101, 202, 303, 404, 505 (the six of stage 4QF), both families: twelve runs, each
one process of the fit pair through the wrappers of stages 4QG and 4QH, started side by side.
About two hours a run when twelve run together. Nothing in the fit scripts changes.

Checks before a run is read: its stored tables carry the weight 0.15 and the four wobble nodes,
with the shapes of the reference run; for population 31 the tables at the wobble node 0.7 equal
those of the stage 4QH run at the weight 0.15 with the standard grid exactly. A run that fails is
not read.

## What is read, and the lines (fixed now)

Tables are combined by averaging the model probability of every histogram cell over populations
before the logarithm is taken (stage 4QH, item W6 b; identity: a population combined with itself
returns its own read exactly).

- I1, calibration by halves. The six populations are split into halves A = {31, 202, 404} and
  B = {101, 303, 505} (fixed now). Per family, 200 Newtonian synthetic skies are drawn from the
  combined tables of A (amplitude 0; every other axis at the node that fits the real sky best
  among the nodes of amplitude 0) and read with the combined tables of B, and 200 skies drawn at
  an amplitude of 0.3 likewise; the reverse direction is printed. Quantities: the median share
  of the posterior on zero of the Newtonian skies (z0), and the share of the skies carrying 0.3
  whose largest posterior is on 0.3 or 0.4 (r3). RESOLVING if z0 is at least 0.50 and r3 at
  least 0.75 in both families; NOT RESOLVING if z0 is below 0.25 or r3 below 0.50 in at least one
  family; BETWEEN in every other case. Control: the same skies read with the tables they were
  drawn from must give z0 of at least 0.90, else the test is VOID. For comparison the same two
  numbers are printed for single populations (31 read with 101).
- I2, the real sky with all six populations combined, per family: the amplitude posterior, the
  share on zero, E, D0 (as in stage 4QH), the curve over the amplitude nodes and its roughness,
  and the same for each half. The outcome words of stage 4QH line W2 are applied (zero PREFERRED
  / PARTLY / NOT PREFERRED; the exclusion HOLDS / WEAKENED / FAILS; zero DISFAVOURED / BETWEEN /
  NOT DISFAVOURED), and they are read as statements about the sky only if I1 is RESOLVING; if I1
  is BETWEEN or NOT RESOLVING they are printed as description.
- I3, agreement of the halves on the real sky: AGREE if the two halves put their largest
  posterior share on the same or on neighbouring amplitude nodes and their shares on zero differ
  by less than 0.30, in both families; DISAGREE otherwise.

Printed without a line: every single population's read; the companion fraction and the wobble
factor in each; the roughness against the number of populations combined (1, 2, 3, 6).

## What each outcome means

RESOLVING with the halves in agreement: a model of three million orbits tells an amplitude of
0.3 from zero, and I2 is the statement of Paper 1 about the clean strata, whichever way it
reads, with its conditions (the companion sector; one eccentricity law for all separations).
NOT RESOLVING: three times the orbits do not help enough; the paper says the clean strata do not
resolve the amplitude with this method, and the number of orbits needed is estimated from the
trend of z0 and of the roughness. BETWEEN: the trend is reported and more populations are a
question of cost. In no case does a credence move: the signed map moves by its registered tests.

## My statements, before the runs

I1: RESOLVING 0.25, BETWEEN 0.40, NOT RESOLVING 0.35; z0 above its single-population value in
both families 0.85. I2, as description: share on zero with six populations at least 0.50 in both
families 0.50; E at least 5 in both 0.60; D0 at least 10 in both 0.03. I3: AGREE 0.50.

## Addition, 2026-12-16 17:24 UTC: the outcome

Twelve runs, started side by side between 13:20 and 13:22 UTC, ended between 16:44 and 17:21 UTC
(about three and a half to four hours each with twelve together, where I had said two). Every
check on record as PASS. Output: data/stage4qi_read.txt (140 of 140 checks).

### I1, the calibration by halves: VOID

The control failed: skies drawn from the combined tables of a half and read with those same
tables leave a median of 0.678 (simple) and 0.699 (occupation) of the posterior on zero (0.742
and 0.740 in the reverse direction), below the 0.90 the plan asked for. The line therefore has no
outcome word.

The mark was mine and it was set wrongly. I took 0.90 from the own reads of single populations
(0.97 and 0.92 in this configuration; 0.99 in stage 4QH). Those are high for a reason that does
not carry over: a sky drawn from one population and read with the same population is recognised
by the sampling pattern of each amplitude node, not only by the physics. With three populations
averaged that pattern is diluted, and the own read shows what these data can do at best in this
model: a Newtonian sky leaves a median of about 0.7 on zero, and a sky carrying an amplitude of
0.3 is recognised as such in 0.71 to 0.83 of cases.

The numbers, as description:

| drawn from, read with | Newtonian skies, median share on zero | skies carrying 0.3, largest share on 0.3 or 0.4 |
|---|---|---|
| half A, half A (own) | 0.68 / 0.70 | 0.73 / 0.71 |
| half A, half B | 0.28 / 0.32 | 0.43 / 0.53 |
| half B, half A | 0.36 / 0.29 | 0.39 / 0.46 |
| population 31, population 31 (own) | 0.97 / 0.92 | |
| population 31, population 101 | 0.16 / 0.15 | 0.40 / 0.47 |

(simple / occupation.) Had the control passed, the word would have been NOT RESOLVING (0.43 in
the simple family is below 0.50). My statement that the share on zero across halves would exceed
its single-population value in both families (0.85) is met: 0.28 against 0.16, 0.32 against 0.15.

### I2, the real sky with six populations combined (description, since I1 is void)

| | share on zero | largest shares | E | D0 |
|---|---|---|---|---|
| simple | 0.086 | 0.49 on 0.3, 0.36 on 0.1 | 9.37 | 1.74 |
| occupation | 0.203 | 0.56 on 0.1 | 4.49 | 1.01 |

Words of stage 4QH line W2: zero NOT PREFERRED, the exclusion WEAKENED, zero NOT DISFAVOURED.
Single populations (simple family): share on zero 0.71, 0.004, 0.024, 0.004, 0.157, 0.140, the
largest share on 0, 0.1, 0.4, 0.1, 0.3, 0.3, E from 4.1 to 13.5. The roughness of the curve does
not fall with the number of populations combined (3.7 to 9.7 for single ones, 4.2 for six, simple
family; 2.4 to 9.9 and 2.6, occupation).

### I3, the halves on the real sky: DISAGREE

Simple: the largest share on 0.3 (half A) and on 0.1 (half B), shares on zero 0.167 and 0.024.
Occupation: on 0 and on 0.1, shares on zero 0.339 and 0.030.

### What it means

By the plan the calibration is void and nothing here is a statement about the sky. As
description: three million model orbits do not resolve the amplitude. Reading across model
populations comes closer to reading with the generating one as populations are added (0.15 to
0.30 on zero for Newtonian skies, while the own read falls from 0.95 to 0.70), and the two would
meet somewhere near one half to two thirds. So the larger part of what stage 4QH called the limit
of the model population is a limit of the data in this model: with the eccentricity weight, the
companion motion and the noise all free, about 1,170 clean pairs beyond 6 kAU carry little
information on amplitudes below 0.4, whatever the size of the model. The real sky's share on
zero (0.09 and 0.20 with six populations; 0.02 to 0.34 in the halves) lies inside what Newtonian
skies give across halves (16th to 84th percentile 0.04 to 0.74, simple family) and inside what
skies carrying 0.3 give (0.01 to 0.37). An amplitude of 0.5 is disfavoured by 9.4 and 4.5 units. This agrees
with the notice placed on Paper 1 and adds to it that a larger model alone will not restore a
limit or produce an amplitude from these pairs.

My statements: I1 RESOLVING 0.25, BETWEEN 0.40, NOT RESOLVING 0.35: the outcome, VOID, was not
among them. I2: share on zero at least 0.50 in both (0.50): no; E at least 5 in both (0.60): no
(4.49); D0 at least 10 (0.03): no. I3 AGREE (0.50): no.

Paper 1 is not edited by this stage. No credence moves.

## Addition, 2026-12-16 22:05 UTC: a correction of the outcome, and the plan of one computation

Written before the computation it plans; committed alone and pushed first. EDR3 only, stored
tables only, no fit and no GPU; moves no credence.

### The correction

The outcome above was read the same evening by three outside models (Codex, Gemini, Grok), each
given this file, calcs/stage4qh_spec.md and the notice on Paper 1, and asked to judge the tables
before reading "What it means". All three agree with the tables and with the withdrawal of the
limit. All three call one step of "What it means" unsound, and one found an error of fact.

1. Error of fact. "With the eccentricity weight, the companion motion and the noise all free" is
   wrong for this stage: the weight was fixed at 0.15 in all twelve runs. Free were the companion
   fractions, the companion motion scale and the two noise axes.
2. The step withdrawn. "The two would meet somewhere near one half to two thirds. So the larger
   part ... is a limit of the data in this model" and "a larger model alone will not restore a
   limit or produce an amplitude from these pairs" are withdrawn as stated. The reasons, which I
   accept: two model sizes fix neither the rate nor the meeting point of the own read and the
   cross read; the share of the posterior on zero over thirteen nodes with a flat prior is a poor
   yardstick (a flat posterior already leaves 0.08 on zero, and with the amplitudes 0 and 0.3
   separated by three standard deviations the node at 0.1 would still take a third to a half of
   a Newtonian sky's posterior); the own read rewards the sampling pattern of its tables.
3. What stands: the line I1 is void; the tables; the real sky's numbers; the disagreement of the
   halves; the roughness that does not fall with the number of populations. In words: three
   million model orbits, read in this way, do not resolve the amplitude. Whether the pairs or
   the sampling noise of the model tables set that limit is NOT SHOWN by this stage.

The same over-reading stands in the message of commit f23fcf5, in the LOG line, in the index row
and in the handoff block of that commit. History is not rewritten; the LOG, the index and the
handoff are corrected in the commit that carries the outcome of the computation below.

### The computation: the expected separation from the tables themselves

All three readers proposed the same kind of check: compute from the model histograms how far
apart two amplitudes are for a sky of the real size, without any synthetic sky and without a
posterior over nodes. The stored tables hold, for every stratum, separation bin, histogram cell
and grid node, the logarithm of the model probability p; the real sky gives the pair counts N
per stratum and separation bin.

Reference node: per family, the node of amplitude 0 that fits the real sky best with the six
populations combined (the node the synthetic skies of I1 were drawn at). Directions from it: the
amplitude, as the step from 0 to a for a = 0.1, 0.3, 0.5; and ten nuisance directions (companion
fractions of the close and of the far star, companion motion scale, second noise width, each
shared; first noise factor and the scale of the wide noise component, each per stratum), each
as the central difference of p between the two neighbouring nodes (one-sided at a grid end,
which is printed).

For two disjoint sets of populations X and Y, with d_i the change of p along direction i and
pbar the mean of the reference tables of X and Y:

    F_ij(X, Y) = sum over strata, bins, cells of  N * d_i(X) * d_j(Y) / pbar   (symmetrized)

Because X and Y share no orbit, the sampling noise of the tables does not add a positive term to
F, as it does when one table is squared with itself. S(a) = F_aa is the squared distance between
amplitude 0 and a with the nuisances held; S_free(a) = F_aa - F_an (F_nn)^-1 F_na is the same
with the ten nuisance directions free (to first order); the expected log-likelihood difference
is half of either, and the separation in standard deviations is its square root. Printed for
the ten ways of splitting the six populations into three and three, with the mean and the
spread over splits, per family, in total and per separation bin; and with the same quantities
from one table squared with itself (own), which shows the size of the sampling term.

Also printed, without a line: the expected log-likelihood difference of a Newtonian sky drawn
from X and read with Y, at the reference node and maximized over the nuisance nodes; N times
the divergence between the reference tables of X and of Y (the size of the tables' sampling
noise in the units of the fit); the share R2 of the amplitude's information that the nuisance
directions take, and which directions take most; and, if it can be done by slicing stored tables
of populations 31 and 101 with no new assumption, the same with the eccentricity weight added as
an eleventh direction (tables at weights 0.10 and 0.15 exist for both).

Validation before the stored tables are read (a new estimator needs a gate): on stand-in
histograms with a known answer (an analytic family with one signal and two nuisance parameters,
tables built from finite samples of the size of ours, sky of the size of ours) the cross
estimate must recover the known S_free within its spread over splits, and the own estimate must
come out higher by about the expected sampling term. Identity: with X = Y the code returns the
own value exactly.

### The lines (fixed now), on sqrt(S_free(0.3)), mean over the ten splits, per family

- NOT MEASURED, read first: if the spread over the ten splits is more than half of the mean in
  either family, or the stand-in validation fails, the tables do not carry the answer and no
  other word is given.
- DATA-LIMITED: below 2 in both families. A model of this kind without sampling noise could not
  tell 0.3 from zero at two standard deviations with these pairs.
- RESOLVABLE IN PRINCIPLE: at least 3 in both families. The pairs carry the information; the
  lack of resolution found in stages 4QH and 4QI is then the tables' sampling noise (or the
  reading), and smoother or larger tables are worth their cost.
- BETWEEN: every other case.

Limits of the computation, stated beforehand: it is first order in the nuisances, whose grid
steps are coarse; it holds the eccentricity weight at 0.15 (except in the printed eleventh
direction); it describes this forward model, not the sky. It does not replace a calibration on
synthetic skies; it says whether one is worth building.

My statements: NOT MEASURED 0.10, DATA-LIMITED 0.30, BETWEEN 0.45, RESOLVABLE IN PRINCIPLE 0.15.
Nuisances held, sqrt(S(0.3)) at least 3 in both families: 0.60. The nuisance directions take
more than half of the information (R2 above 0.5) in both families: 0.50.

## Addition, 2026-12-16 22:20 UTC: the outcome of the computation

Script calcs/stage4qi_sep.py (written and run by a helper), output data/stage4qi_sep.txt (its 82
checks pass; half a minute of processor time). The numbers that decide were recomputed with
separate code by me over all ten splits: calcs/stage4qi_sep_check.py,
data/stage4qi_sep_check.txt (12 of 12). A first draft of this outcome was read against the
output by an outside model (Codex); its corrections are taken below, the word of the line among
them. In this file "occupation" is the Bose-Einstein law of Cadoni and Tuveri and "simple" the
simple interpolating law; at amplitude 0 the two share their tables. The plan above is headed
22:05 UTC; it was committed at 21:58 UTC (cd68e74), before the run of 22:08 UTC.

### The line: NOT MEASURED, by the validation clause as I wrote it

The plan asked that on stand-ins "the cross estimate must recover the known S_free within its
spread over splits", and reads NOT MEASURED first if "the stand-in validation fails". Taken at
its word, that clause fails: with large stand-in tables the estimate is 7.437 against a truth of
7.447, a difference of 0.0102 against a mean spread over splits of 0.0096, and in single
repetitions the truth lies within the spread in 1 of 20 (8 of 20 with small tables).

The clause was badly designed, and it is the second control of this stage that I set without
trying it first. The ten splits share the same six tables, so their spread is not an error bar:
on the stand-ins it understates the scatter between repetitions by a factor 1.4 to 6.6. In my
brief to the helper I had replaced the clause by another (the mean over 20 repetitions within
three standard errors or 5 per cent of the truth; one table squared with itself above the truth
by the expected sampling term within a factor 1.5; the identity). That is not the plan's. The
helper ran both, kept mine as gates and printed the plan's as description. Under the gates of the
brief everything passes and the word would have been DATA-LIMITED. By the plan, which binds, no
word is given.

What the stand-ins do show: the estimator recovers a known answer to 0.14 per cent when the
tables are large, and reads 20 per cent low (5.99 against 7.45, inside two standard errors) when
the sampling term is four times the true distance; one table squared with itself overstates by
the expected sampling term. On the real tables the sampling term is 0.4 to 0.5 times the
distance.

### The numbers, as description

| | simple | occupation |
|---|---|---|
| sqrt(S_free(0.3)), ten nuisances free, mean and spread over the ten splits | 1.74, 0.05 | 1.47, 0.07 |
| sqrt(S(0.3)), nuisances held | 2.97, 0.03 | 2.45, 0.04 |
| the same from one table squared with itself (six populations): held, free | 3.51, 2.54 | 3.03, 2.30 |
| R2 = 1 - S_free / S at 0.3 | 0.66 | 0.64 |

- Both families lie below the 2 of the plan's line and well below its 3. If the spread carried
  the largest factor seen on the stand-ins, the simple family's value would be uncertain by about
  0.3.
- The cross-estimated matrix of the nuisances is not positive definite in any split (smallest
  eigenvalue -0.005 to -0.020 beside a largest of 132), so S_free is there not strictly a
  projection. With that matrix taken from the six-population own table S_free(0.3) is 3.01 and
  2.21 against 3.03 and 2.17.
- Alone, at 0.3, the second noise width overlaps the amplitude with 0.63 and 0.62, the first
  noise factor of each stratum with 0.20 to 0.29, the companion fraction of the close star with
  0.28 and 0.21, the companion motion scale with less than 0.001. These are overlaps of single
  directions, not what holding one would return. For groups (calcs/stage4qi_sep_check.py, part
  2, added after the outcome had been seen): S(0.3) is 8.80 (simple) and 6.01 (occupation) with
  everything held, 3.03 and 2.17 with everything free, 4.52 and 3.50 with the seven noise
  directions held and the three companion directions free, 3.24 and 2.25 with the companions held
  and the noise free. Neither group alone returns most of what is lost: the noise a quarter to a
  third, the companions almost nothing while the noise is free.
- The eccentricity weight as an eleventh direction (populations 31 and 101 only; the whole matrix
  of that item computed with the wobble factor moved from 0.5 to 0.7, a grid end and the only
  node the tables at the two weights share): S_free(0.3) goes from 4.38 to 4.16 and from 2.96 to
  2.85.
- At 0.5, half of S is 28 and 16 units with the nuisances held and 8.7 and 5.0 with them free.
  Without the first-order step, a Newtonian sky of expected counts drawn from one half and read
  with the other, every nuisance node free, gives 12.7 and 13.6 units (simple) and 6.7 and 7.7
  (occupation) at 0.5, and 2.4 to 2.6 and 1.8 to 1.9 at 0.3. These are values at expected counts,
  not the distribution over random skies and not a probability of exclusion. The real sky gives
  9.4 and 4.5 at 0.5 (data/stage4qi_read.txt).
- sqrt(S) is 1.64, 2.97, 7.54 at 0.1, 0.3, 0.5 (simple): not in proportion to the amplitude. The
  spread over splits is under 3 per cent but understates the scatter; the cause was not examined.

### What stands, and what does not

- The withdrawal in the addition above stands: the step from two model sizes was unsound.
- No planned word supports "a limit of the data". As description, the cross products put an
  amplitude of 0.3 at about one and a half standard deviations from zero with the nuisances free
  and at two and a half to three with them held, at this reference node and to first order. That
  points the same way as the conclusion I withdrew. It does not apportion what stages 4QH and 4QI
  found between the pairs and the tables, and it says nothing beyond the amplitudes computed.
- Limits: first order in the nuisances on coarse grid steps; two axes at a grid end at the
  reference node; the companion prior is not in F; the reference node is the six-population best
  node of amplitude 0 (the skies of I1 had been drawn at each half's own best node, which differs
  in the noise axes); a trial run wrote to a file outside the repository before the run of
  record, with the same numbers.

My statements: NOT MEASURED (0.10) is the word, and by a clause of mine, not by the tables.
sqrt(S(0.3)) at least 3 with the nuisances held in both families (0.60): no, 2.97 and 2.45. R2
above 0.5 in both (0.50): yes.

For a test on DR4, as questions and not results: whether the noise widths and the companion
fraction can both be fixed outside the fit (each alone returns little); why the distance grows
unevenly with the amplitude; and a control clause is to be tried on stand-ins before the plan
that carries it is committed.

Paper 1 is not edited by this addition. No credence moves.

## Addition, 2026-12-16 22:29 UTC: plan of a look at the uneven growth of the distance (description, no line)

Written before the look; committed alone. Stored tables of the twelve runs only; no fit, no GPU;
moves no credence. The outcome above found sqrt(S) at 1.64, 2.97, 7.54 for the amplitudes 0.1,
0.3, 0.5 (simple law), not in proportion to the amplitude, with the cause not examined. Before
any amplitude grid is used again the cause has to be known. Four questions, fixed now, answered
as description with the cross products of the outcome above (ten splits):

1. Where S comes from: its shares per separation bin, per velocity bin and per angle group at
   0.1, 0.3 and 0.5, both laws.
2. Whether the growth is continuous: S from zero to every node up to 1.2, and S between
   neighbouring nodes.
3. Whether a hard edge of the model moves across a histogram edge: the cut on scaled speed in
   the fit scripts, read in the code, against the velocity bin edges; and the amplitude at which
   probability first appears in cells that hold next to none at amplitude 0.
4. Whether the unevenness lives in nearly empty cells, where the squared-difference form weighs
   too much: S again with the cells below a probability of 1e-4 and of 1e-3 at the reference
   left out, and the expected log-likelihood difference without the squared form beside it.

No word is attached. If the answer to 3 or 4 is yes, the squared distance is not the right
measure at 0.5 and the outcome above is to be read with that; if the growth is uneven in well
filled cells as well, the amplitude nodes of the model differ by more than the amplitude, and
that is a question about how the tables are built.

## Addition, 2026-12-16 22:53 UTC: the outcome of the look, and the defect it led to

The look planned above was run by a helper at 22:33 UTC: calcs/stage4qi_look.py, output
data/stage4qi_look.txt (19 s, stored tables only). Identity: S at 0.1, 0.3, 0.5, nuisances held,
reproduces data/stage4qi_sep.txt to 4.9e-5 (bar 5e-4). Description; no word.

1. Where S comes from. Velocity bin v15 (scaled speed 1.084-1.442) carries 0.40, 0.62, 0.52 of S
   at 0.1, 0.3, 0.5 (simple; occupation 0.42, 0.65, 0.52), v14 (0.815-1.084) 0.26, 0.12, 0.17;
   2-6 and 6-20 kAU carry 0.89-0.94, angles 0-30 deg 0.46-0.58. Of S(0,0.5) - S(0,0.3) = 48.1
   (simple), v15 gives 24.3, v14 8.3, v09-v12 8.7. Half of S(0,0.5) sits in 30 (simple) and 32
   (occupation) of 1440 cells, each holding about 1 per cent of the probability.
2. The growth. S(0,a) for a = 0.1 to 1.2, simple: 2.68, 5.25, 8.80, 20.8, 56.9, 105.6, 78.9,
   68.0, 83.5, 127.7, 198.1, 296.9; occupation: 2.23, 3.62, 6.01, 13.4, 31.6, 68.7, 93.4, 67.8,
   62.5, 75.1, 109.2, 157.6 (spread over splits 0.10-0.26). Steps between neighbours, simple:
   2.68, 0.64, 1.28, 4.15, 10.37, 12.38, 4.06, 2.70, 2.33, 5.60, 10.19, 14.56. Not continuous in
   the sense of smooth growth: the first step is 4 times the second (8 for occupation); S rises
   to 0.6 (simple), lies lower at 0.7 to 0.9 and rises again; the occupation law peaks at 0.7.
3. A hard edge. The selection ceiling (stage9i_finealpha.py:440-441, :672-673; the same in 9J)
   holds no amplitude in its threshold. Before noise it lies at scaled speed 1.443 to 2.887; its
   lowest value is 0.1 per cent above the v15/v16 edge 1.4417, so it acts only from v16 up, where
   probability is present at amplitude 0 already (7.1e-3 to 4.7e-2 per separation bin); no cell
   crosses 1e-4 between 0.3 and 0.5. Answer: no.
4. Nearly empty cells. Without the 199 cells below 1e-4 (5 real pairs) S(0.5) goes from 56.86 to
   56.82 (simple) and 31.55 to 31.57; without the 502 below 1e-3 (131 pairs) to 56.36 and 31.39.
   The expected log-likelihood difference has the same pattern, 7-13 per cent below S/2 at 0.3 to
   0.5. Answer: no.

Deviations listed by the look: in 3, "first appears" read as totals per separation bin, the
per-cell reading printed beside it; "above sqrt(2)" read as bins with lower edge at least sqrt(2)
(v16-v20), v15-v20 beside; 1.5 is no edge; in 2, a weight at the lower node printed beside the
planned one (no pattern changes); items not asked printed and marked.

### What followed (not in the plan of the look; description)

A helper read the code that builds the tables and made one computation on them
(calcs/stage4qi_nodes.py, data/stage4qi_nodes.txt, 22:39 UTC; identity with the look 2.1e-5).
The defect: in calcs/stage2b_population.py the step is set from the Newtonian period,
P = sqrt(a^3/M) (line 28), and the number of steps is (8 + u) x 2500 (line 51), from
pericentre, u uniform: every model orbit is read after (8 + u) Newtonian periods. Under a boosted
force with the turning points held, the radial period is shorter by a factor r, so the phase at
the read is the fractional part of (8 + u) r: an interval of phase of width r - 1 starting at the
fractional part of 8 (r - 1) is sampled at twice the density, and it moves with the amplitude
and differs from orbit to orbit. The same random draws are used at every amplitude node and
nothing random is shared between populations.
Supporting numbers. Cross products between populations of the second differences between
neighbouring nodes, a = 0.1 to 1.1, simple: 0.35, 0.25, 1.01, 1.17, 2.80, 6.95, 1.55, 0.74,
0.96, 0.59, 1.30 (spread 0.08-0.17); occupation: 0.35, -0.03, 0.62, 0.70, 1.15, 1.17, 3.56,
1.20, 0.37, 0.44, 0.20 (0.09-0.17). As correlations between single populations the common part
is 0.36 and 0.23 at the spikes (0.6 simple, 0.7 occupation), 0.00-0.18 elsewhere. The boundary
between the 9I tables (0-0.6) and the 9J tables (0.7-1.2) is not the cause: same code, same
draws, and the step across it, 4.06 (simple) and 4.29, lies between its neighbours (12.38 and
2.70; 8.53 and 3.73). Share of reads within 0.1 of pericentre in phase, 8000 orbits of
population 31 at 2-20 kAU, against 0.200 for uniform phase (0.2035 at amplitude 0 by sampling):
simple 0.2065 at 0.1, 0.190 at 0.3-0.4, 0.221 at 0.6, 0.182 at 0.8, 0.214 at 1.2; occupation
0.211 at 0.1, 0.190 at 0.4, 0.217 at 0.6, 0.183 at 1.0: highs and lows where those of S fall.
An outside model (Codex) called the phase argument correct with qualifications: step rounding
ignored, each orbit is read once, the strip wraps round, an integer ratio gives a uniform phase
(a shorter period alone does not guarantee a bias); and "alike in independent populations"
overstates a partial agreement.
Not established: that this defect is the whole cause of the unevenness (a prediction until
corrected tables exist), and how much any fitted amplitude changes.

Reach, without size: the Newtonian tables (amplitude 0) are not affected; every model table at
non-zero amplitude built with this integrator is. That includes the stratified fits of stages
4QE to 4QI (calcs/stage9i_finealpha.py, calcs/stage9j_stdext.py) and Paper 1's full-sample fits:
Section 6.4 (calcs/stage7ka_median.py), 7 (calcs/stage9lb_contrast.py on the cubes of
calcs/stage7j_marginal.py), 8 (calcs/stage7kb_census.py), 9 (calcs/stage7l_step.py and the 7J
cubes); each calls run(..., uph, 8, 2500, ...). 66 scripts in calcs/ name the integrator.
For this file: the distances of the 22:20 addition and of the look describe the tables as built,
defect included. Next: a corrected reading time (each orbit read at a time uniform over its own
radial period), tested in a stage of its own with its plan committed first (stage 4QK).

No paper is edited by this addition. No credence moves.
