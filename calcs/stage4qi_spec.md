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
