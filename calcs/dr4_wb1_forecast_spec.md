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

## Addition, 2026-12-17 09:16 UTC: what is read from the forecast tables, and its lines (written before any read)

Committed alone and pushed before the read. Reader calcs/dr4_wb1_power.py, tried beforehand on
existing tables only (the corrected EDR3 tables of stages 4QK, 4QL and 4QM in the place of the
forecast tables; output data/dr4_wb1_power_trial_standin.txt). On that trial, which is the EDR3
sample with the stored boost table and says nothing of the candidate sample, every line gave a
word.

### What is computed

The statistic of the test in preparation: per synthetic sky, T = ln Z(1) - ln Z(0) on the three
cleaner strata, Z summed over every nuisance node with its prior: the noise axes, the companion
motion scale, the far-star fraction, the eccentricity weight (0.10, 0.15, 0.20, flat), and the
companion fraction with an offset between the close bin (0.2 to 2 thousand AU) and the wide
bins (the three others): the wide bins at the close bin's fraction plus -0.10, 0 or +0.10 where
that lands on a grid node. Halves A = {31, 202, 404} and B = {101, 303, 505}; skies of the
candidate sample's size drawn from one half and read with the other; both boost tables (H0 67.4
and 73.0). Truths: Newton (amplitude 0) and the law (amplitude 1) at the centre (close fraction
0.20, no offset, weight 0.15) and at the corners that exist on the grid of these tables. The
remaining nuisances of a truth are an assumption of a forecast and are run in two settings: "as
EDR3" (the nodes the EDR3 clean strata prefer in data/stage4ql_read.txt) and "pessimistic" (the
first noise factor one node higher in every stratum and the second noise width one node higher).

### The lines (fixed now)

- F1, the power mark in its forecast form, per setting: t* is the midpoint of the medians of T
  under the two central truths; o the share of Newtonian skies at or above t* plus the share of
  law skies below it, taken at the least favourable pair of corners; RESOLVING if o is at most
  0.10 in both directions and for both boost tables and the law's median is above Newton's
  everywhere; NOT RESOLVING otherwise.
- F2, the reach of the two letters, per setting: the share of central law skies that return the
  word LIKE THE LAW with T at least 25, and the share of central Newtonian skies that return
  the word LIKE NEWTON with -T at least 10 (the words as in line L2 of stage 4QL, the shares
  p_N and p_L taken as the largest over the truths of each hypothesis). A letter is REACHED if
  its share is at least 0.50 in both directions and for both boost tables; NOT REACHED
  otherwise. By construction a sky is compared with a set that contains its own truth, which
  caps these shares near 0.95.

### What the forecast cannot give, stated beforehand

The tables hold the fit scripts' coarse companion grid, so only the corners at a close fraction
of 0.10 exist; one treatment of the error correlation; no truth at 0.8 of the law; the noise
truths are assumed, not fitted to DR4; strata are quartiles of the EDR3 astrometric excess; the
noise grid ends at 6.0. Each of these is closed in the tables built on real errors after a
registration, where the mark is read again. The forecast decides only whether the test is worth
registering in this form.

### What each outcome means

F1 RESOLVING and both letters REACHED in the setting "as EDR3": the registration goes to the
author as drafted. The detection letter NOT REACHED: the signed grade of 25 units is out of
reach for this sample, and the test is registered as what it can do (the limit letter only) or
the sample is widened, which is the author's decision. F1 NOT RESOLVING in the setting "as EDR3":
the test is not registered in this form. An outcome that holds "as EDR3" and fails
"pessimistic" is reported as depending on the noise DR4 actually has, which the first pull
(errors only) will show.

### My statements, before the read

F1 RESOLVING as EDR3: 0.85; pessimistic: 0.55. The limit letter REACHED as EDR3: 0.85. The
detection letter REACHED as EDR3: 0.45.
