# Stage 4QL: the corrected model for the four further populations (plan of the runs, written before any run)

2026-12-17, 01:01 UTC (the machine's clock at writing). EDR3 only; no DR4 table is read; moves no credence.
Committed alone and pushed before the first run. Additions are dated and precede what they concern.

## Why

Stage 4QK (calcs/stage4qk_spec.md, outcome): with every model orbit read at a time uniform over
its own radial period, the model's response to the amplitude is smooth, and every number read at
a non-zero amplitude from the old tables is superseded. Its plan asks that the wider rebuild be
planned in its own file with its cost stated first. Two corrected populations exist (31 and
101). A calibration on synthetic skies read across populations needs more, and the six of stage
4QI are the natural set.

## Part 1, this plan: the runs only

Eight fits, side by side (calcs/stage4ql.sh start): populations 202, 303, 404, 505, both laws,
with the wrapper of stage 4QK unchanged (calcs/stage4qk_run.py, corrected read time), weight
0.15, wobble nodes 0.25, 0.35, 0.5, 0.7, joint noise grid, depth term off: the configuration of
the stage 4QI runs of the same populations in every other respect. Tags c20j0sk<pop>p15 and
c20j0bk<pop>p15. Cost: about three hours of wall clock for the eight together (2.5 to 3.2), no
other use of the GPU meanwhile.

Checks after each run, as in stage 4QK (calcs/stage4qk_checks.py, log data/stage4ql.log): W0
(weight, shapes, wobble nodes), I0 (the amplitude-0 tables equal those of the stage 4QI run of
the same population and law bit for bit), D0 (every non-zero node differs). A run that fails one
is not read.

## What is NOT done by this plan

Nothing is read from these eight runs, and nothing further from the four of stage 4QK, until an
addition to this file fixes what is read and its lines: the calibration on synthetic skies
across populations, with every control clause tried beforehand on tables that already exist
(the old six populations as stand-ins for the machinery, the two corrected populations of stage
4QK for its sizes), and the read of the real sky that the calibration then allows. The runs are
started now only because the GPU is otherwise idle and their configuration does not depend on
that design.

## Not covered here

The fits of Paper 1 on the full sample, the older stages of the record that used the same
integrator, and the eccentricity weight (held at 0.15, the value the old tables preferred; with
corrected tables that preference has to be measured again) each need their own plan.

## Addition, 2026-12-17 04:55 UTC: what is read, and its lines (written before any read of the twelve corrected runs beyond stage 4QK's own)

Committed alone and pushed before the read. The eight runs of part 1 ended on 2026-12-17 between
03:00 and 04:00 UTC with every check on record as PASS (data/stage4ql.log). With the four runs of
stage 4QK, six corrected populations exist: 31, 101, 202, 303, 404, 505, both laws, weight 0.15.

### What this read is, and what it is not

A calibrated read of the EDR3 clean strata as a test of two hypotheses: Newtonian gravity, and
the Cadoni-Tuveri law at the strength it predicts. In the units of these tables that strength is
an amplitude of 0.84 to 0.93 (calcs/dr4_prediction_note.md), so the node 0.9 is the primary
reading and 0.8 the second. It is the rehearsal of the test to be registered on DR4 pairs.

It is not blind. The design below was fixed after stage 4QK had printed the real sky's curve
with two corrected populations (at 0.9: -21.6 for the simple law and -15.7 for the occupation
law) and after the trials named below had shown where synthetic skies fall. The clean strata
have been read many times. What this read adds is the calibration: how often a Newtonian sky and
a sky carrying the law give the value the real sky gives. It holds the eccentricity weight at
0.15, the value preferred on the old tables; stage 4QM (running) measures that preference again,
and until it is read every statement here is conditional on the weight. No credence moves: the
signed map moves by its registered tests on unread pairs.

### The machinery and its trials (made before this addition, on tables the plan allowed)

Reader calcs/stage4ql_read.py. Halves A = {31, 202, 404} and B = {101, 303, 505}; populations
combined by averaging the model probability of each cell; synthetic skies of the real size drawn
from one half and read with the other; 500 skies per case; seed 20261217. Statistic per sky and
law: T = c(0.9), the logarithm of the evidence of the amplitude node 0.9 against the node 0 with
every nuisance marginalized as in the reads of stage 4QI; second reading c(0.8); c(0.5) as
description. Each truth is drawn at the node that fits the real sky best among the nodes of that
amplitude in the tables of the drawing half.

Trial on the OLD six populations (tables with the read-time defect; a trial of the machinery):
its six-population read reproduces data/stage4qi_read.txt; under truth 0 and truth 0.9 the
medians of T across halves were -20.4 and +11.8, -21.5 and +12.1 (simple), -13.6 and +9.9, -15.9
and +9.4 (occupation); every line gave a word. Trial on the corrected tables of populations 31
and 101, synthetic skies only: medians -30.3 and +17.2, -35.3 and +17.8 (simple), -20.7 and
+16.5, -24.8 and +12.6 (occupation). The trial outputs are data/stage4ql_trial_standin.txt and
data/stage4ql_trial_synthonly.txt.

### The lines (fixed now)

- L1, whether the method tells the law from Newton, per law and direction, from the cross reads
  of truth 0 and truth 0.9: t* is the midpoint of the two medians of T, and o the share of the
  truth-0 skies with T at or above t* plus the share of the truth-0.9 skies with T below t*.
  WRONG WAY if the median under truth 0.9 is not above the median under truth 0 in any law or
  direction; otherwise RESOLVING if o is at most 0.10 in both laws and both directions; NOT
  RESOLVING if o is at least 0.50 in any; BETWEEN otherwise. The same with truth 0.8 and c(0.8),
  and with truth 0.5 and c(0.5), each with its own word.
- L2, the real sky, per law. The real sky read with half B is set against the skies drawn from A
  and read with B, and the real sky read with half A against the skies drawn from B and read
  with A. p_N is the share of the truth-0 skies with T at or above the real sky's T; p_L the
  share of the truth-0.9 skies with T at or below it. Shares are counts out of 500, so the
  finest step is 0.002. LIKE NEWTON if p_N is at least 0.05 and p_L at most 0.01 in both
  directions; LIKE THE LAW if p_L is at least 0.05 and p_N at most 0.01 in both; LIKE NEITHER if
  both are at most 0.01 in both directions; UNDECIDED otherwise.
  A reading of L2 is a statement only if the L1 of the same amplitude is RESOLVING; otherwise it
  is printed as description. The second reading (0.8) and the descriptive one (0.5) are printed
  beside the primary; the word of the stage is that of the primary reading.
- An infinite value of T is counted and enters the shares as the extreme it is; the count is
  printed.

Printed as description: for each truth the share of skies
whose largest posterior sits on each node and the median share on zero, with the real sky's
values beside; the real sky read with all six populations combined (amplitude posterior, share
on zero, E, D0, curve); the same skies read with the tables they were drawn from.

### What each outcome means

LIKE NEWTON, for the occupation law at 0.9: on the EDR3 clean strata, in this forward model with
the corrected read time and the weight 0.15, a sky carrying the Cadoni-Tuveri law at its
predicted strength (field form, angle-averaged) gives the real sky's value in at most one case
in a hundred, and a Newtonian sky gives it in at least one case in twenty. That would be a point
for Newtonian gravity between two stars, where dark matter does not act, on a sample that is
not blind. LIKE THE LAW: the reverse. LIKE NEITHER: the model does not describe the real sky
under either hypothesis, and the misfit is looked for before anything else. UNDECIDED: the
shares are reported and nothing more is said. In every case the registered test on unread DR4
pairs remains the one that can move the signed numbers.

### My statements, before the read

L1 at 0.9 RESOLVING: 0.95. L2, occupation law: LIKE NEWTON 0.55, UNDECIDED 0.30, LIKE NEITHER
0.10, LIKE THE LAW 0.05. L2, simple law: LIKE NEWTON 0.45, UNDECIDED 0.40, LIKE NEITHER 0.10,
LIKE THE LAW 0.05.

## Addition, 2026-12-17 05:05 UTC: the outcome of the read

Times. Lines committed in 24482aa at 04:55:54 UTC, the reader in 3bc17ab at 04:55:56 UTC; the read
started at 04:55:59 UTC, data/stage4ql_read.txt written at 05:01:55 UTC (102 of 102 checks PASS).
The eight runs: 01:01:56 to 03:59:48 UTC, every W0, I0 and D0 check PASS (data/stage4ql.log).

L1: RESOLVING at 0.9 and 0.8, BETWEEN at 0.5 (median T, truth 0 and the truth; o; own reads beside).
     law     direction  node   T, truth 0   T, truth   o      | own: truth 0   truth    o
     simple  A->B       0.9    -29.97       +17.01     0.000  |      -32.85    +18.40   0.000
     simple  B->A       0.9    -33.20       +15.45     0.000  |      -34.15    +17.72   0.000
     occup.  A->B       0.9    -20.61       +15.09     0.000  |      -23.67    +15.83   0.000
     occup.  B->A       0.9    -24.26       +13.89     0.000  |      -24.17    +16.29   0.000
     simple  A->B       0.8    -23.35       +18.36     0.000  |      -26.76    +19.29   0.000
     simple  B->A       0.8    -26.92       +13.60     0.000  |      -27.12    +16.24   0.000
     occup.  A->B       0.8    -15.56       +12.47     0.008  |      -18.67    +13.91   0.002
     occup.  B->A       0.8    -18.92       +10.82     0.000  |      -18.57    +13.28   0.000
     simple  A->B       0.5     -8.24        +6.18     0.090  |       -9.99     +7.77   0.050
     simple  B->A       0.5     -9.29        +5.85     0.060  |      -10.27     +8.02   0.030
     occup.  A->B       0.5     -5.36        +5.09     0.170  |       -7.29     +5.82   0.084
     occup.  B->A       0.5     -6.71        +4.56     0.106  |       -7.69     +6.25   0.058

L2, the real sky. Real sky read with B against skies A->B | read with A against skies B->A.
     law     node   T        p_N     p_L    |  T        p_N     p_L     word
     simple  0.9    -22.80   0.168   0.000  |  -20.67   0.040   0.000   UNDECIDED (statement)
     occup.  0.9    -15.12   0.186   0.000  |  -14.16   0.058   0.000   LIKE NEWTON (statement)
     simple  0.8    -18.25   0.218   0.000  |  -16.59   0.070   0.000   LIKE NEWTON (statement)
     occup.  0.8    -12.51   0.300   0.000  |  -10.81   0.076   0.000   LIKE NEWTON (statement)
     simple  0.5     -5.69   0.260   0.000  |   -2.76   0.068   0.022   UNDECIDED (description)
     occup.  0.5     -3.99   0.362   0.006  |   -2.76   0.142   0.016   UNDECIDED (description)
The word of the stage is that of the primary reading (0.9): occupation law LIKE NEWTON, simple
law UNDECIDED (its p_N in one direction is 0.040, below 0.05).

The statement, in the words of "What each outcome means": on the EDR3 clean strata, in this
forward model with the corrected read time and the weight 0.15, none of the 500 skies per
direction carrying the Cadoni-Tuveri law at the node 0.9 (field form, angle-averaged) gives a
value as low as the real sky's (p_L below 0.002 in each direction), and a Newtonian sky gives a
value at least as high in 0.186 and 0.058 of cases (occupation law). That is a point for
Newtonian gravity between two stars, where dark matter does not act, on a sample that is not blind.

Conditions.
- Not blind: the lines were fixed after stage 4QK had printed the real sky's curve and after the
  trials had shown where synthetic skies fall (addition of 04:55 UTC).
- The eccentricity weight is held at 0.15; stage 4QM measures it again on corrected tables.
- Field formulation, angle-averaged, at the tables' a0 and external field (the prediction, 0.84 to
  0.93, is read at the nodes 0.8 and 0.9); a trajectory formulation of the law is not tested.
- Amplitudes of 0.5 and below are not resolved by this test (at 0.5: p_N 0.260 and 0.068, p_L
  0.000 and 0.022, simple; p_N 0.362 and 0.142, p_L 0.006 and 0.016, occupation).
- In one direction (read with A) the real sky is also uncommon for a Newtonian sky: p_N 0.058
  (occupation) and 0.040 (simple) at 0.9.

Description. The real sky with all six corrected populations: simple, share on zero 0.202,
largest posterior on 0.1, E 4.51, D0 0.83 (on 0.1); occupation, 0.187, on 0.2, E 3.47, D0 0.55
(on 0.2). Synthetic skies: under truth 0 the largest posterior sits on 0 in 0.46 / 0.61 (simple)
and 0.44 / 0.54 (occupation) of skies; under truth 0.9 on 0.8 or 0.9 in 0.54 / 0.46 and 0.48 / 0.42.

My statements. L1 at 0.9 RESOLVING 0.95: yes. Occupation law LIKE NEWTON 0.55: came. Simple law
LIKE NEWTON 0.45: no; UNDECIDED 0.40: came.

No paper is edited by this addition. No credence moves: the signed map moves by its registered
tests on unread pairs.

## Addition, 2026-12-17 07:38 UTC: the condition on the weight

The outcome of this stage was stated conditional on the eccentricity weight 0.15, pending stage
4QM. Stage 4QM (calcs/stage4qm_spec.md, outcome) read BRACKETED AT 0.15 on corrected tables: for
the pair of populations 31 and 101, 0.10 lower by 29.0 (simple) and 27.9 (occupation), 0.20 lower
by 10.9 and 10.4. The condition is met at the level of a three-point scan for two populations.
The other conditions of the outcome stand unchanged: not blind; field formulation; amplitudes of
0.5 and below not resolved.
