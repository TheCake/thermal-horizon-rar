# Stage 4QM: the eccentricity weight measured again with the corrected model (plan, written before any run)

2026-12-17, 04:49 UTC (the machine's clock at writing). EDR3 only; no DR4 table is read; moves no credence.
Committed alone and pushed before the first run. Additions are dated and precede what they concern.

## Why

Stage 4QH (calcs/stage4qh_spec.md, line W1) found that the clean strata prefer a weight of 0.15
for the near-parabolic eccentricity component, against the 0.30 the stratified fits had fixed.
That scan was made on tables with the read-time defect of the model (calcs/stage4qi_spec.md, last
addition; corrected in calcs/stage4qk_spec.md). The corrected runs so far all hold the weight at
0.15. Before a calibration at that weight is read as more than conditional, and before a test on
DR4 treats the weight as a fitted axis, the preference has to be measured on corrected tables.

## The runs

Eight fits, side by side (calcs/stage4qm.sh start): weights 0.10 and 0.20, populations 31 and
101, both laws, corrected read time (calcs/stage4qm_run.py, which uses the wrapper of stage 4QK
unchanged and only admits the two further weights), wobble nodes 0.25, 0.35, 0.5, 0.7, joint
noise grid, depth term off. Tags c20j0skp10, c20j0bkp10, c20j0sk101p10, c20j0bk101p10 and the
same with p20. With the four runs of stage 4QK this gives the weights 0.10, 0.15, 0.20 for two
populations. Cost: about three hours of wall clock for the eight together.

Checks after each run (calcs/stage4qm_checks.py, log data/stage4qm.log): W0 (the weight and eta
in the stored tables, four wobble nodes, shapes of the stage 4QK run). I0, the amplitude-0
tables bit for bit against an uncorrected run of the same weight, population, law and wobble
grid, is possible only for population 31 at 0.10 (the runs of stage 4QH with the wobble factor
free); the other six runs have no such reference, their line says so, and they are read. The
identity of the corrected wrapper with the uncorrected one at amplitude 0 rests on the twelve
passes of stages 4QK and 4QL and on the wrapper's source check.

## What is read, and the line (fixed now)

As line W1 of stage 4QH, on the corrected tables: per law, the logarithm of the evidence at each
weight, the amplitude marginalized flat over its nodes and every other axis as in the reads of
stage 4QI, with the two populations combined cell by cell.

- BRACKETED AT 0.15: the evidence at 0.15 exceeds that at 0.10 and at 0.20 in both laws.
- LOWER: 0.10 has the highest evidence in at least one law and 0.20 in none. A weight of 0.05 is
  then run before the weight is used.
- HIGHER: 0.20 has the highest evidence in at least one law and 0.10 in none. A weight of 0.30 is
  then run.
- MIXED: one law is highest at 0.10 and the other at 0.20.

Printed without a line: the same per population and per separation bin; the evidence of the
Newtonian model alone (amplitude 0, which the correction does not touch) at the three weights;
the differences found in stage 4QH on the old tables beside them (0.10 lower by 27.8 and 28.9,
0.20 lower by 9.3 and 9.9, population 31). Nothing else is read from these runs by this plan:
no amplitude posterior of the real sky is printed. The reader is committed before any of the
runs is read.

## What each outcome means

BRACKETED AT 0.15: the calibration at 0.15 (stage 4QL) stands as planned, and a DR4 test takes
the three weights as its grid. LOWER or HIGHER: the grid is extended first, and reads at 0.15
are conditional on a weight the data do not prefer. MIXED: the weight depends on the law, and it
becomes a fitted axis in every read.

## My statements, before the runs

BRACKETED AT 0.15: 0.75. LOWER 0.10, HIGHER 0.10, MIXED 0.05. The evidence differences between
the weights within 30 per cent of those of stage 4QH: 0.60.
