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
