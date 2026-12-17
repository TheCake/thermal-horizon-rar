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
