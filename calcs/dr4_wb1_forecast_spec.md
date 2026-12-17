# The wide-binary test on DR4 (working name WB1): model tables on forecast errors (plan of the runs)

2026-12-17, 08:26 UTC (the machine's clock at writing). Preparation of a test that is NOT yet registered. No
Gaia DR4 table is read; no velocity of a candidate pair, from EDR3 or DR4, is read or used; moves
no credence. Committed alone and pushed before the first run.

## Why

A test of two hypotheses on unread DR4 pairs is being prepared: Newtonian gravity against the
Cadoni-Tuveri law at the strength it predicts (calcs/dr4_prediction_note.md). Stage 4QL showed
on the EDR3 clean strata that this form of test separates the two hypotheses on synthetic skies
read across independent model populations. Before a registration can state its thresholds and
its power, the same has to be computed for the candidate sample with the errors DR4 is expected
to give. That needs model tables for that sample. This plan covers the tables only.

## The sample used for the forecast

The candidate list data/dr4_t3b_sample_candidates.csv, built from the EDR3 catalogue alone by
calcs/dr4_t3b_sample.py: pairs that pass the cuts of Paper 1 except the precision cut on EDR3
errors, and pass it once each star's errors are scaled to the size expected in DR4 (the median
ratio per magnitude bin, as printed in data/dr4_road_counts.txt); the 14,071 pairs of Paper 1,
which have been read in DR4, are excluded, and no star of the list is in a pair already read.
27,007 pairs, 2,417 of them beyond 6 thousand AU; SHA-256 of the sorted identifier pairs
9f6b2fccf9fbb8c2d7bcbce64d6603a0a43eeb445ac41489219693b89e70057c. The file holds no velocity.
This is the list for the forecast. The registered sample is fixed at signing, by the author.

## The runs

Thirty-six fits of two amplitude nodes each (0 = Newton, 1 = the prediction), through
calcs/dr4_wb1_run.py, which edits no fit script: six model populations (31, 101, 202, 303, 404,
505) x eccentricity weights 0.10, 0.15, 0.20 (the grid stage 4QM bracketed) x the two boost
tables of calcs/dr4_boost_tables.py (a0 = c H0 / 2 pi for H0 = 67.4 and 73.0), with the
corrected read time of stage 4QK. The candidate pairs enter through a blinded catalogue in which
every proper motion reads as zero and every radial velocity as missing; the per-pair error is
the forecast DR4 error; the data side of the fit is a constant stand-in; quality strata are
quartiles of the EDR3 astrometric excess (RUWE). At most twelve side by side
(calcs/dr4_wb1.sh start): about two hours in all, about 7 GB of disk.

Choices made to start, each a switch, to be revisited with the author's decisions: the depth
term is in the model and drawn from the development pairs (the term needs each pair's systemic
proper motion, which for the candidates is not read); one treatment of the error correlation
(nested); the selection-side inflation at 3.0; the joint noise grid of stage 4QK.

Checks made before this plan (calcs/dr4_wb1_checks.py; data/dr4_wb1_checks_*.txt): with every
switch at its default the wrapper's source is that of calcs/stage4qk_run.py; on the EDR3 clean
strata the tables of the nodes 0 and 1.0 equal those of the stage 4QK run c20j0bkp15 bit for
bit; the model tables of the candidate configuration are bit for bit the same under two
different stand-in data sides, so no table depends on the data side.

## What is NOT done by this plan

Nothing is read from these tables until a dated addition fixes the power mark and its lines (the
line L1 of stage 4QL, at the least favourable corner of the registered ranges of the companion
sector and the eccentricity weight), with every clause tried beforehand on tables that already
exist. No DR4 pull is made. The registration, the amendment of the signed map and the freeze of
the sample are the author's and come after the forecast.
