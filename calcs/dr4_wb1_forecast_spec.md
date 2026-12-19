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

## Addition, 2026-12-17 10:58 UTC: the outcome of the forecast

Times. Plan f54dc34 08:26:30 UTC, pushed first; the first forecast run started at 08:26:49 and
the code commit 07a01e8 followed at 08:27:04 (a first attempt failed on an ignored path; 07a01e8
says so). Lines 808dd31 09:16:44; reader 0a02350 09:16:46, its header freed of a pointer to a
local draft file in fb9c91f 09:17:03. 36 runs, all exit 0, 24 to 46 min each; the last ended at
10:20:08. Read started 10:20:25, data/dr4_wb1_power.txt written 10:55:47; 102 of 102 checks
PASS, NSKY 1000.

F1: RESOLVING for both boost tables in both settings. Central medians of T (Newton, law); o at
the centre and at the least favourable corners:
     table  setting      dir    H_N      H_CT     o centre  o worst
     h674   as EDR3      A->B   -23.37   +21.95   0.003     0.004
     h674   as EDR3      B->A   -26.54   +20.05   0.002     0.003
     h674   pessimistic  A->B   -12.01   +19.15   0.009     0.014
     h674   pessimistic  B->A   -12.76   +18.09   0.008     0.012
     h730   as EDR3      A->B   -28.46   +25.42   0.000     0.001
     h730   as EDR3      B->A   -30.64   +23.67   0.001     0.002
     h730   pessimistic  A->B   -13.69   +21.74   0.004     0.005
     h730   pessimistic  B->A   -14.77   +19.91   0.006     0.009

F2: the limit letter REACHED, the detection letter NOT REACHED (A->B / B->A):
     table  setting      limit          detection      LIKE THE LAW   and T >= 25
     h674   as EDR3      0.969 / 0.976  0.307 / 0.233  0.970 / 0.953  0.324 / 0.241
     h674   pessimistic  0.643 / 0.692  0.150 / 0.112  0.955 / 0.970  0.153 / 0.113
     h730   as EDR3      0.950 / 0.957  0.485 / 0.400  0.964 / 0.963  0.524 / 0.423
     h730   pessimistic  0.737 / 0.783  0.289 / 0.193  0.959 / 0.953  0.301 / 0.202
The detection fails on its threshold, not on the word: LIKE THE LAW is returned in 0.95 to 0.97
of the law skies, T at least 25 in 0.11 to 0.52. Words: the right word in 0.95 to 0.98 of central
skies of either hypothesis, the wrong word in at most 0.001. Half the pairs (h674, description):
medians -11.58 / +9.98 and -12.85 / +9.38 as EDR3, -5.42 / +8.84 and -5.79 / +8.67 pessimistic.

My statements. F1 as EDR3 0.85: yes. Pessimistic 0.55: yes. Limit REACHED 0.85: yes. Detection
REACHED 0.45: no.

By the plan: the signed grade of 25 units is out of reach for this sample at the mark of one
half; the test is registered as what it can do (the limit letter only) or the sample is widened,
which is the author's decision. As it stands the test could lower the signed number and could
not raise it.
Not included (the plan's list): the fine companion grid (only corners at a close fraction of
0.10); one error correlation; no truth at 0.8 of the law; assumed noise truths; RUWE quartiles of
EDR3; the noise grid ends at 6.0.

Forecast on mock skies; no data read; moves no credence.

## Addition, 2026-12-17 11:21 UTC: the forecast repeated on a wider candidate list (plan of the runs and of the read)

Committed alone and pushed before the first run. Mock skies only; no DR4 table and no velocity of
a candidate pair is read; moves no credence.

### Why

The forecast above: the test resolves and its limit letter is reached, but the detection letter
at the signed grade of 25 units is reached in 0.23 to 0.49 of the skies that carry the law, so
that under the signed rules the test could lower the number and could not raise it. Two ways
out are being weighed, and both are the author's to decide: a wider sample, and a second,
smaller tier stated in the statistic of this test (the word LIKE THE LAW with T of at least 10,
the mirror of the limit letter), which three outside readers proposed independently. This
addition supplies the numbers for both.

### The wider list

data/dr4_t3b_sample_candidates_v4.csv (calcs/dr4_t3b_sample_v4.py): the cuts of the first list
with the parallax limit moved from 5 to 4 mas (250 pc) and the precision cut on forecast errors
unchanged at 0.03 km/s; 38,772 pairs, 3,999 beyond 6 thousand AU; SHA-256 of the sorted
identifier pairs df46c118e218d09a6bccd09747f1599ba088d0be91a8a65f7baef3a1acb1eae7; every pair
of the first list is in it; no pair or star in common with the pairs already read. The counts of
this and six other variants are in data/dr4_t3b_sample_options.txt; relaxing the precision cut
alone gives less. The price of this list is distance: fainter stars, whose hidden companions
are harder to see. It is a candidate for the forecast, not the registered sample.

### The runs and the read

The thirty-six fits of the first forecast, unchanged in every setting, on the wider list
(calcs/dr4_wb1.sh startv4; tags wb1g...; about two hours). The wrapper takes the list by a
switch whose default leaves the first list's runs bit for bit as they were
(data/dr4_wb1_checks_compare.txt). The read is the one fixed in the addition above, lines F1 and
F2 with their words, by the same reader pointed at the new tables. Added, for both lists, as
description and under no line of the signed rules: the share of central law skies that return
the word LIKE THE LAW with T of at least 10, and the share of central Newtonian skies that
return LIKE NEWTON with -T of at least 10 (the limit letter), per boost table, direction and
noise setting. The reader's change is committed before the read.

### What each outcome means

The detection letter REACHED on the wider list: a sample exists on which the signed rules are
two-sided as they stand, at the price named above. NOT REACHED: widening by distance does not
do it, and the choice is between the smaller tier and a test that can only lower the number.
Either way the author decides the sample and any change of the rules, and signs both.

### My statements, before the runs

F1 RESOLVING on the wider list, as EDR3: 0.95. The detection letter REACHED there, as EDR3, for
both boost tables: 0.50; for the table of H0 = 73.0 alone: 0.80. The share with LIKE THE LAW and
T of at least 10 on the first list, as EDR3, at least 0.80 everywhere: 0.75.

## Addition, 2026-12-17 12:55 UTC: the assumed noise checked against DR4 on the pairs already read, and a third noise setting (written before it is computed)

Committed alone and pushed before the third setting is computed on any table. Mock skies only; no
DR4 table and no velocity of a candidate pair is read; moves no credence.

### What was checked, and what it shows

calcs/dr4_wb1_noise_check.py, data/dr4_wb1_noise_check.txt (8 checks, all pass). The forecast
above took its noise truths from the nodes the EDR3 fits prefer. The 14,070 pairs already read
have DR4 fits (the round of the descriptive read whose noise grid ends at 23.1), and those say
what noise DR4 actually showed. In km/s per axis, as sqrt((factor x formal error)^2 + second
width^2), for the three cleaner strata:

- DR4 on the pairs already read, at the companion fraction those fits prefer (0.10, in 12 of 12
  table sets): 0.048, 0.047, 0.074. The formal DR4 errors there are 0.0043, 0.0042, 0.0039; the
  second width takes 0.95 of the posterior at 0.045. The noise is a floor near 0.045 and not the
  formal error.
- Forecast truths "as EDR3": Newton 0.060, 0.051, 0.051; the law 0.028, 0.016, 0.016.
- Forecast truths "pessimistic": Newton 0.114, 0.104, 0.104; the law 0.055, 0.049, 0.049.

So the Newtonian truth "as EDR3" was close to what DR4 showed in the two cleanest strata (DR4
over forecast 0.80 and 0.93; 1.46 in the third), and the law's truth "as EDR3" was 1.7 to 4.7
times quieter than that. The law's truth of that setting is the law's own best account of the
EDR3 sky, in which the boost stands in for the floor. In the registered test the noise will be
fitted on the close pairs, where the law predicts almost no boost, and will therefore be the
same under both hypotheses. For the law, the column called pessimistic (DR4 over forecast 0.87,
0.96, 1.51) is the one near what DR4 showed, and the reach of the detection letter given above
for "as EDR3" (0.23 to 0.49) is too favourable.

Cautions, as in the header of the script: in those DR4 fits the second width had two nodes and
sits on the upper one, so the floor may be higher; they were made with the model before the
correction of the read time (stage 4QK) and without the axis-turn correction; the strata of the
two samples are cut on different releases; the candidates' forecast errors are 3.04 times the
DR4 errors of the pairs already read (they are the pairs that failed the older precision cut;
the forecast formula itself reproduces the real DR4 errors of the pairs already read, ratio
1.00 to 1.03), so the candidates sit lower on the factor axis, at and below its first node.

### The third setting, "as DR4" (fixed before it was computed; the rule is printed in the output)

Per clean stratum the noise factor is the grid node nearest in logarithm to [the factor of the
DR4 fits of the pairs already read at companion fraction 0.20, the forecast's central fraction]
x [their median DR4 error] / [the candidates' median forecast error]: 1.2, 1.2, 3.0 (unrounded
1.26, 0.89, 3.28; the first two are the lowest node of the grid). Second width 0.045. The same
noise nodes for Newton and for the law; every other nuisance of a truth as in the Newtonian
truth "as EDR3", for both hypotheses, for the reason given above. Total noise 0.048, 0.048,
0.060. At fraction 0.20 the DR4 fits put 0.42 of the posterior on the second width 0.045, so
this setting is, if anything, slightly noisier than those fits at that fraction.

### The read

The reader of the forecast with this third setting added and nothing else changed, on the
tables of both lists: lines F1 and F2 with their words, and the description of the tier at 10
units, as for the two other settings. The reader's change is committed before the read. The
read of the wider list fixed in the addition above is made first, with the reader as committed
at 3cfc86e.

### What each outcome means

The limit letter NOT REACHED under "as DR4": the test as designed fires no letter under the
noise DR4 showed, and is not registered in this form. The detection letter NOT REACHED under
"as DR4" on both lists: the grade of 25 units is out of reach on the samples at hand, and the
choice left to the author is between the smaller tier and a test that can only lower the number.
REACHED on the wider list: that list makes the signed rules two-sided as they stand.

### My statements, before the read

Under "as DR4": F1 RESOLVING on both lists 0.90. The limit letter REACHED on both lists 0.90.
The detection letter NOT REACHED on the first list 0.92, NOT REACHED on the wider list 0.75.
The share of law skies with LIKE THE LAW and T of at least 10 at least 0.80 everywhere on the
first list 0.75.

## Addition, 2026-12-17 13:22 UTC: the forecast in the full configuration of the draft registration (plan of the runs; the read is fixed later, before any table of the set is opened)

Committed alone and pushed before the first run. Mock skies only; no DR4 table and no velocity of
a candidate pair is read; moves no credence.

### Why

The forecasts above use a reduced configuration: two amplitude nodes, the fit scripts' coarse
companion grid, one treatment of the correlation between the errors of the two releases, a noise
grid from 1.2 to 6.0. The test in preparation has more, and the reduced tables cannot hold the
truths it needs: a close-pair companion fraction of 0.35, a law at 0.8 of its predicted strength
(standing for the unmodelled reduction when both stars carry mass), and three treatments of the
error correlation. This set is the rehearsal of that configuration on forecast errors. It shows
whether the code and the reader work from end to end, and what the power mark is at those corners.
The same set is built again on the real errors after a registration and the first pull.

### The runs

108 fits (calcs/dr4_wb1.sh startfull, tags wb1h...): six populations, two boost tables (H0 67.4
and 73.0), three eccentricity weights (0.10, 0.15, 0.20), three treatments of the error
correlation (nested, 0, 1). Amplitude nodes 0, 0.8 and 1. Companion fractions 0.05 apart from 0
to 0.50, and 0.70. Noise factors 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, in units of the
candidates' own forecast errors: the noise check above places the candidates at and below the
old grid's first node, and 8.4 corresponds to about 25 on the grid of the descriptive read, whose
errors were three times smaller. Everything else as in the reduced forecast. Checks made before
the start: data/dr4_wb1_checks_dryh_v4.txt (11 of 11), and the comparisons that show the inputs
of the reduced runs unchanged by the new switches.

The sample is the wider candidate list (38,772 pairs). The set is started before the reduced
forecast on that list has been read, because the graphics card would otherwise stand idle. This
does not choose the sample: the sample is the author's to sign; the rehearsal serves the code and
the reader on either list; the reduced forecast exists for both lists; and the tables on real
errors are built on the signed list in any case.

Cost, stated before the start: about 16 hours with twelve fits side by side (13 to 23), about 76
GB of disk of 96 free. The estimate is scaled from a timed run of the earlier grid by the number
of noise nodes (ten for eight); this exact grid has not been timed. The first wave is watched.

### What is not fixed yet

The read of these tables. Its lines, truths and noise settings are fixed in a later addition,
committed before any table of this set is opened, after the reader has been tried on stand-ins
(the reduced tables of both lists and, for the handling of shapes only, the single-node table of
the earlier timed run).

### My statements, before the runs

All 108 end without error: 0.85. Wall-clock below 20 hours: 0.75.

## Addition, 2026-12-17 14:00 UTC: the outcome on the wider list

Times. Plan of the runs and of the read c1464ec (11:21 UTC); the 36 fits (tags wb1g...) from
11:22:13 to 13:21:22 UTC, 36 of 36 with exit 0 (data/dr4_wb1.log, lines " end g"); reader 3cfc86e
12:37:11 UTC; read started 13:22:01 UTC, data/dr4_wb1_power_v4.txt written 13:56:44 UTC; 102 of
102 checks PASS; 500 skies per case (by the reader's own rule, see (c)).

F1: RESOLVING for both boost tables in both settings. Central medians of T (Newton, law), o worst:
     table  setting      dir    H_N      H_CT     o worst   | first list: H_N    H_CT
     h674   as EDR3      A->B   -36.92   +38.29   0.002     |   -23.37   +21.95
     h674   as EDR3      B->A   -46.85   +31.36   0.000     |   -26.54   +20.05
     h674   pessimistic  A->B   -20.08   +32.92   0.004     |   -12.01   +19.15
     h674   pessimistic  B->A   -23.57   +28.59   0.002     |   -12.76   +18.09
     h730   as EDR3      A->B   -46.58   +43.35   0.000     |   -28.46   +25.42
     h730   as EDR3      B->A   -56.16   +37.82   0.000     |   -30.64   +23.67
     h730   pessimistic  A->B   -23.16   +37.02   0.004     |   -13.69   +21.74
     h730   pessimistic  B->A   -26.77   +32.66   0.000     |   -14.77   +19.91

F2 (A->B / B->A). The line names the word LIKE THE LAW with T of at least 25 ("T >= 25"); the
reader also prints the stricter whole conjunction (and T_q > 0 in Q1-Q3 and T_4 > 0, "DETECTION"),
on which its printed verdict rests. On each list the verdict is the same by either share:
REACHED on the wider list, NOT REACHED on the first (there h730 as EDR3 has 0.524 by T >= 25 in
one direction, 0.423 in the other).
     wider  setting      limit          T >= 25        DETECTION
     h674   as EDR3      0.950 / 0.962  0.950 / 0.772  0.912 / 0.714
     h674   pessimistic  0.916 / 0.968  0.842 / 0.676  0.794 / 0.652
     h730   as EDR3      0.966 / 0.968  0.966 / 0.912  0.930 / 0.874
     h730   pessimistic  0.952 / 0.982  0.924 / 0.800  0.878 / 0.780
     first  setting      limit          T >= 25        DETECTION
     h674   as EDR3      0.969 / 0.976  0.324 / 0.241  0.307 / 0.233
     h674   pessimistic  0.643 / 0.692  0.153 / 0.113  0.150 / 0.112
     h730   as EDR3      0.950 / 0.957  0.524 / 0.423  0.485 / 0.400
     h730   pessimistic  0.737 / 0.783  0.301 / 0.202  0.289 / 0.193
Tier at 10 units (LIKE THE LAW and T of at least 10, central law skies; description, under no
line of the signed rules): wider list 0.966 to 0.978 as EDR3, 0.964 to 0.990 pessimistic; first
list 0.932 to 0.964 and 0.895 to 0.959 (data/dr4_wb1_power_tier10.txt; that repeat of the first
read has one check on record as FAIL, made before its closing line was printed; the comparison of
the finished files reads IDENTICAL, data/dr4_wb1_power_tier10_cmp.txt).

(a) By the line as fixed the detection letter is REACHED on the wider list in both settings, so
on that list the signed rules are two-sided as they stand.
(b) The noise check (addition of 12:55 UTC) says the law's column "as EDR3" is too quiet and the
column "pessimistic" is the one near what DR4 showed: for the law the pessimistic shares are the
ones to quote (T >= 25 0.676 to 0.924; DETECTION 0.652 to 0.878).
The third setting "as DR4" is still to be read.
(c) 500 skies per case against 1,000 for the first list, by the reader's own rule: its pilot ran
at 41 to 44 ms per sky (23.7 on the first list) because other processes ran.
(d) Two of the 36 fits (g730w20p404, g730w20p505) loaded a wrapper edited while the queue ran;
their inputs are shown equal to those of the committed wrapper (7ba80de;
data/dr4_wb1_checks_midrun.txt, g730w20p303 as control). The queue script, edited while it ran,
ended with a syntax error after all 36 fits had ended, 36 of 36 with exit 0 (the error was
printed on the console of the session and is in no file of the repository; it started nothing).
(e) What this forecast cannot give is unchanged from the list of the addition of 09:16 UTC: the
coarse companion grid, one treatment of the error correlation, no truth at 0.8. The full
configuration is running (plan: addition of 13:22 UTC).
(f) The price of the wider list (distance to 250 pc, fainter stars) is not in the forecast.
(g) The sample and any change of the rules remain the author's.

My statements. F1 RESOLVING on the wider list, 0.95: came. Detection REACHED for both tables as
EDR3, 0.50: came (DETECTION 0.714 to 0.930). For H0 73.0, 0.80: came (0.874 and 0.930), and
not for it alone. Tier 10 on the first list at least 0.80 everywhere as EDR3, 0.75: came
(0.932 to 0.964).

Mock skies only; no data read; moves no credence.

## Addition, 2026-12-17 16:16 UTC: the outcome of the third noise setting

Run: the reader as committed at d7df247 (before the setting was computed on any forecast table),
on both lists, with the seed (20261218) and number of skies of each list's first read: first list
1,000 per case (data/dr4_wb1_power_asdr4.txt), wider list 500 (data/dr4_wb1_power_v4_asdr4.txt).
Both started 13:59 UTC. Checks 106 of 106 in each; the two earlier settings reproduce each list's
first read line for line (ID-first-all PASS, 231 lines; with the identity 108 of 108).

Under "as DR4" (over both boost tables and directions):
     list   F1 (o worst)             limit        detection    T >= 25 alone  T >= 10
     first  RESOLVING (0.002-0.003)  0.960-0.980  0.131-0.344  0.133-0.348    0.894-0.965
     wider  RESOLVING (0.000)        0.950-0.976  0.664-0.908  0.698-0.956    0.950-0.980
Limit REACHED on both lists; detection NOT REACHED on the first list, REACHED on the wider.
Detection (whole conjunction), A->B / B->A: first list h674 0.192 / 0.131, h730 0.344 / 0.220;
wider list h674 0.828 / 0.664, h730 0.908 / 0.770.

My statements. F1 RESOLVING on both lists, 0.90: came. Limit REACHED on both, 0.90: came.
Detection NOT REACHED on the first list, 0.92: came. Detection NOT REACHED on the wider list,
0.75: wrong; it is REACHED. LIKE THE LAW with T of at least 10 at least 0.80 everywhere on the
first list, 0.75: came (lowest 0.894).

What it means: with the noise set near what DR4 showed on the pairs already read, the first list
still reaches only the limit letter and the wider list reaches both. The tier at 10 units is
within reach on both lists.

Not in it: the price of the larger distance (fainter stars, harder-to-see companions); the harder
corners and the six reads, which are in the full configuration still running; forecast errors,
not real ones.

Mock skies only; moves no credence; the sample is the author's to sign.

## Addition, 2026-12-17 17:55 UTC: the read of the full configuration, fixed before any table of the set is opened

The 108 fits of the addition of 13:22 UTC are still running. No table, console or output of that
set has been opened; the queue log has been read for counts of start and end lines only. The
reader is calcs/dr4_wb1_power_full.py, committed before this addition (a7dd1d8). It has been
tried on stand-ins only: the tables of the first candidate list, one table of a single
amplitude node written during the dry trials of the wrapper (before the noise switch, not one
of the 108), and synthetic tables of the full shape. Everything below is fixed now. Mock skies
only; the read moves no credence and does not choose the sample.

### Tables and the gate

The 108 ids: per boost table (H0 67.4, 73.0), eccentricity weight (0.10, 0.15, 0.20), treatment
of the error correlation r (nested, 0, 1) and population (31, 101, 202, 303, 404, 505).
Amplitude nodes 0, 0.8, 1. Companion fractions 0, 0.05, ..., 0.50 and 0.70. Noise factors 0.9,
1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, in units of the candidates' forecast errors. Second
width 0, 0.045, 0.10, 0.20 km/s. Halves A = {31, 202, 404} and B = {101, 303, 505}; a sky drawn
from one half is read with the other, never with its own. A unit is one boost table with one r:
six units.

The reader refuses to start unless, in the queue log, the last end line of each of the 108 ids
has exit 0 and no id has a line of failed gates. An id that ended with an error is run again by
the queue, which skips finished ids. An id with failed gates is not run again by the queue and
keeps the read shut: what is done about it is written in a dated addition before any read.
Nothing below changes in either case.

### The statistic

Per sky and per unit: T = ln Z(1) - ln Z(0) on the three cleaner strata. Z is the likelihood
summed with flat weights over every nuisance node: per stratum the noise factor and the width
of the per-pair spread of the velocity scale (the axis SQ of the tables: 0, 0.1, 0.2, 0.3); the
second width, the companion motion scale, the far-star fraction, the three eccentricity weights, and
the 18 pairs of close-bin companion fraction f_c in {0.10, 0.15, ..., 0.35} and offset delta in
{-0.10, 0, +0.10}, with the wide bins at f_w = f_c + delta (every pair lands on a node; the
measured prior stored in the tables is not used). T_q per clean stratum and T_4 on the four
strata as in the reduced reader. The amplitude node 0.8 is never a hypothesis of the read; it
only supplies truths. The separate statistics of the close and the wide bins, which the reduced
reader printed as description, are not computed here.

### Truths and noise settings

Truths: the centre (f_c 0.20, delta 0, weight 0.15) and the 8 corners f_c in {0.10, 0.35} x
delta in {-0.10, +0.10} x weight in {0.10, 0.20}. H_N: amplitude 0 at these 9. H_CT: the same 9
at amplitude 1 and the same 9 at amplitude 0.8 (18 truths).

The lines use the noise setting "as DR4", by the rule of the addition of 12:55 UTC applied to
this grid: per clean stratum the node nearest in logarithm to 1.26, 0.89, 3.28, that is 1.2,
0.9, 3.0 (the node 0.9 exists here, so the second stratum differs from the 1.2 of the reduced
read); second width 0.045; the same for Newton and for the law at both amplitudes; every other
nuisance, the fourth stratum's factor (6.0) included, as the Newtonian truth "as EDR3".

Two further settings, as description and for the central truths only. "As EDR3": per hypothesis
the best node of the corrected EDR3 fit at that amplitude (0, 1, and 0.8 for the law at 0.8),
carried over by value. "Pessimistic": one node higher in the second width and in every noise
factor on this grid (the fourth stratum then moves to 8.4, where the reduced read kept 6.0; a
node already at the top of its axis stays there, with a printed note).
Their reference sets hold the central truths only, so their p values are largest values over 1
truth (H_N) and 2 truths (H_CT) and not over 9 and 18: less strict than the lines, and printed
with that remark.

### Reference skies and mock real skies

Reference skies: per unit, direction, setting and truth, 500 skies drawn from that unit's tables
at the truth (the per-cell average of the three populations of one half; counts per cell drawn
from the model probabilities) and read with the same unit and the other half. Seed per case:
20261218 + 1e6 x boost table (0, 1) + 3e6 x r (0, 1, 2 for nested, 0, 1) + 1e5 x setting (0, 1,
2 for as DR4, as EDR3, pessimistic) + 1e4 x direction + 1000 x amplitude (0, 1, 2 for 0, 1, 0.8)
+ 10 x truth. The skies of the edge trial below have seeds of their own: 20261218 + 1e7 + 1e6 x
boost table + 1e4 x direction + 10 x edge (0, 1, 2). In the degenerate configuration of the
identity check the formula is that of the reduced reader. Medians are the ordinary sample
median.

Mock real skies: the reference skies of the three central truths (H_N; H_CT at amplitude 1;
H_CT at amplitude 0.8) of the two units with r = nested. Each is read in all six units. In its
own unit it is judged against the reference sets of that unit with itself left out, as in the
reduced reader; in the five other units against that unit's reference sets of the same
direction and setting. For each of the six reads, p_N is the largest, over the 9 H_N truths, of
the share of reference skies with T at or above the sky's T, and p_L the largest, over the 18
H_CT truths, of the share with T at or below it. Words per read: LIKE NEWTON (p_N >= 0.05 and
p_L <= 0.01), LIKE THE LAW (p_L >= 0.05 and p_N <= 0.01), LIKE NEITHER (both <= 0.01),
UNDECIDED otherwise. Two limits of this construction, stated and not corrected: the shares are
plain shares, over 499 skies in the sky's own unit and 500 in the others (kept so that the
reader stays identical to the reduced one); and the largest value is taken over the listed
truths only, so nuisance values between and beyond them are not covered.

### Lines (setting "as DR4")

- G1, the power mark. Per unit and direction: t* the midpoint of the medians of T of the
  reference skies under the two central truths (H_N; H_CT at amplitude 1); o the largest, over
  the 9 H_N truths, of the share of skies at or above t*, plus the largest, over the 9 H_CT
  truths at amplitude 1, of the share below it. RESOLVING if o <= 0.10 and the central H_CT
  median is above the central H_N median in every unit and direction; NOT RESOLVING otherwise.
  G1 says that the two hypotheses separate; it is not the chance of a letter, which is G2.
- G2, the reach. DETECTION for a mock real sky: in each of the six reads the word LIKE THE LAW,
  T >= 25, T_q > 0 in each clean stratum and T_4 > 0. LIMIT: in each of the six reads the word
  LIKE NEWTON and -T >= 10. A letter is REACHED if its share (DETECTION among the mock real
  H_CT skies at amplitude 1, LIMIT among the mock real H_N skies) is at least 0.50 for both
  boost tables as truth and both directions; NOT REACHED otherwise.
- Near the mark. Each share is printed with its binomial standard error for the number of skies
  of its case (which leaves out the error of the reference sets, shared by all skies of a
  case). If the share that decides a word of G2 (the smallest of its four) lies between 0.45
  and 0.55, or the o that decides G1 (the largest over units and directions) between 0.08 and
  0.12, the word is printed with the remark NEAR THE MARK and the
  whole read is repeated once with the seed 20261219 (output
  data/dr4_wb1_power_full_s20261219.txt); the word stands if the repeat gives the same word and
  is UNDECIDED if it does not.

### Description, under no line

- G1 with the 9 H_CT truths at amplitude 0.8 in place of those at 1 (t* then the midpoint of
  the central medians of H_N and of the law at 0.8).
- G2 with T >= 10 in place of 25; G2 with one read only, the sky's own unit (what the reduced
  forecast printed); G2 under the two other noise settings; G2 for mock real skies taken from
  the units with r = 0 and with r = 1.
- The law at 0.8 as the sky: the words and the DETECTION share of its mock real skies.
- Wrong words: the share of mock real H_N skies with LIKE THE LAW in any of the six reads, and
  of mock real H_CT skies (amplitude 1) with LIKE NEWTON in any.
- A trial of a rule of the draft registration, on the mock real skies of the lines (all three
  central truths), in the sky's own unit: the posterior of the noise nodes from the close bins
  alone (normalized under each of the two read amplitudes, then averaged with equal weight);
  the share of skies in which, for any clean stratum, more than 0.10 falls on the highest noise factor, or on the
  highest second width (one axis shared by the strata), or on the corner of least noise (the
  lowest factor together with second width 0). With the truth inside the grid this is the
  share of false alarms of the rule. For the other side, the same share for central H_N skies
  of the units with r = nested whose noise truth is moved to an edge, one edge at a time: the
  three clean strata at the highest factor (8.4, second width 0.045); the second width at its
  highest node (0.20, factors as in "as DR4"); the three clean strata at the lowest factor with second width 0. There
  the rule ought to fire. A truth beyond the grid cannot be drawn from the tables, so this
  bounds the rule's sensitivity and does not measure it.

### Checks inside the read

The gate above. Each table stores the amplitude nodes and the noise factors named above, four
strata, and the lengths of the other axes. The tables do not store the values of the companion
nodes: their order is read from the wrapper (calcs/dr4_wb1_run.py), which is checked to be the
file committed at 7ba80de, and each table is checked for their number. Probabilities are
finite, not negative, and sum to 1 per stratum and bin. For each weight, r and population the amplitude-0 rows of the two boost tables are equal bit
for bit. Every mock real sky is read exactly six times, and its own unit's reference set
leaves out that sky and no other (recomputed for every 25th sky).

The read stops, and prints no line, if a table cannot be read as described (a wrong axis length, a missing amplitude node, a missing bin, pair counts or
stored priors that differ between populations or weights), if the nodes of the setting "as
DR4" are not those named above, or if the record of the corrected EDR3 fit that supplies "as
EDR3" is incomplete. Any other failed check is printed as failed and counted; the lines are
printed all the same with the remark CHECK FAILED, and their words are not used until the
failure is explained in a dated addition.

Before the read, in a degenerate configuration (amplitude nodes 0 and 1, the coarse companion
grid, one r, one read per sky) on the tables of the first candidate list, the
reader reproduces every central line of the first forecast (data/dr4_wb1_power.txt) exactly,
with the same seeds and number of skies: data/dr4_wb1_power_full_trial.txt, committed with the
reader.

### Size

500 skies per case, fixed: 198,000 reference reads and 270,000 further reads of the mock real
skies, about 90 ms each, and 6,000 skies of the edge trial. Six processes, one per unit, in
three steps (reference skies, mock real skies, the combination); no graphics card; about 12 hours of processor time in all, 2 to 3
hours by the clock, about 7 GB of memory per process, started after the last fit has ended.
Work files in a directory that is not committed. Output: data/dr4_wb1_power_full.txt.

### What the read does not contain

A sky that the model does not describe: the mock skies are drawn from the same tables that read
them (from the other half of the simulated populations), so the forecast holds only as far as
the model of orbits, companions, selection and noise holds; the reads across units (the other
boost table, another r) and the law at 0.8 as the sky are the only mismatches in it. The price
of the larger distance of the wider list. The real DR4 errors of the candidates (forecast
errors here). Any DR4 table or any velocity of a candidate pair.

### My statements, before the read

Under "as DR4" on the wider list, with six reads per sky and the corners at f_c 0.35: G1
RESOLVING 0.85. G1 with the law at 0.8 (description) within o <= 0.10 everywhere 0.55. The limit
letter REACHED 0.75. The detection letter NOT REACHED 0.55 (the single read of the reduced
forecast gave 0.66 to 0.91; six reads and nine Newtonian truths lower it, the law truths at 0.8
and the lower noise node of the second stratum can raise it). The detection share with one read
only at least 0.50 everywhere 0.80. The rule of the edge firing in at most 0.05 of the skies of
the lines 0.60, and in at least 0.80 of the skies at each of the three edges 0.60. No word NEAR
THE MARK 0.60. Every check passing and the gate opening at the first attempt 0.75.

## Addition, 2026-12-18 08:01 UTC: Test 4's rates on the tables of the full configuration, fixed before the run

The 108 fits of the addition of 2026-12-17 13:22 UTC ended at 07:48 UTC, all with exit 0 and no
line of failed gates. The fixed read of the addition of 17:55 UTC has been running since 07:50 UTC
(six processes); its outcome will be recorded in an addition of its own. The run below uses the
same tables and starts while the fixed read is still running, because the processor would otherwise
stand idle: the fixed read was fixed and its program committed yesterday, nothing here can change
it, and the output of this run is not opened before the outcome of the fixed read has been
recorded. Mock skies only; moves no credence; does not choose the sample.

Test 4 is the count of pairs in one band of scaled speed, read beside the main test. Its rates on
mock skies of the same tables are computed by calcs/dr4_wb1_test4_rates.py (committed in 5dd074d),
which imports the Test 4 program unchanged. 250 mock skies per truth (Newton, and the law at its
predicted strength, for each of the two boost tables), drawn with the noise "as DR4" from one half
of the simulated populations. Each sky is read twelve times (two boost tables, three treatments of
the error correlation, two halves) and for three assumed densities of pairs inside a velocity cell
(flat in ln v, steep, smooth). Printed: the shares of skies that Test 4 would call supporting,
silent or contradicting. Description only: in the registration in preparation Test 4 moves no cell
of the map, because a line fixed before an earlier run (the law contradicted in at most 0.15 of the
skies drawn under the law) was crossed. Seed 20261241; about 1.2 hours of processor time.

Stated before the run: the law contradicted in 0.15 to 0.30 of the skies drawn under the law for
the flat and for the smooth density, and in 0.30 to 0.50 for the steep one: 0.70 each; the line
0.15 crossed again under the steep density: 0.90.

## Addition, 2026-12-18 10:51 UTC: the trials on the tables of the full configuration, fixed before any of them is run

The 108 fits of the addition of 2026-12-17 13:22 UTC ended at 07:48 UTC, all with exit 0 and no
line of failed gates. The fixed read of the addition of 17:55 UTC ran from 07:48 to 09:02 UTC (581
of 581 checks passing); its outcome is recorded in an addition of its own. The trials below use
the same 108 tables and the decision program of the test itself, calcs/dr4_wb1_decide.py, as
committed in db21a50. They are started before that addition is written, because the processor
stands idle: the fixed read was fixed and its program committed yesterday, nothing in the trials
can change it, and no output of a trial is opened before the outcome of the fixed read has been
recorded. Mock skies only. The trials give
numbers that the registration of the test will quote; they move no credence and do not choose the
sample. The rules they try are those of the registration in preparation; what binds the test is the
registration, not this addition.

### 1. Error rates from end to end

One unit (H0 67.4, r nested). Per truth (Newton; the law at its predicted strength; the law at 0.8
of it): 200 mock skies drawn under the noise setting "as DR4", the offset of the wide-bin companion
fraction against the close-bin one cycling through -0.10, 0 and +0.10 by the index of the sky. Each
sky goes the way of the real one: the fit of its close pairs, the rule on the edges of the grids,
200 reference skies for each of nine truths (three hypotheses, three offsets) drawn from the sky's
own close-pair posterior with the noise factor held at "as DR4", and the word. Each sky is read in
one direction only, with the half of the simulated populations it was not drawn from (the drawing
half alternates with the index of the sky), as the mock skies of the power marks are. Not in the
trial: the bootstrap. The goodness of fit of the close bin is run on the first 50 skies of each
truth, and its stops are counted apart. A "letter" in this trial is the letter's conjunction read
on the sky in its one direction (the word, the threshold on T, the sign clauses).

Pass line, per truth: the word of the wrong hypothesis holds in at most 2 of the 200 skies, and at
least 160 of the 200 skies are not stopped by the rule on the edges. The real sky needs its word
in both directions, so one direction is the harder test. A true rate of 3.1 per cent or more fails
the first part 19 times in 20. Printed per truth: the skies stopped by each stopping clause. If a
truth fails its line, the registration is not signed as it stands.

### 2. Skies outside what the test assumes

Five further truths of 50 skies each, under no pass line, because these skies are outside the model
that the test registers:

- (a) Newton with the wide-bin companion fraction 0.20 above the close-bin one;
- (b) the law, and (c) the law at 0.8, with it 0.20 below;
- (d) Newton, and (e) the law, with the mock sky drawn under the noise setting "pessimistic" while
  the reference skies stay "as DR4".

For every sky of (a) to (c), and for the first 50 skies of each truth of part 1, the word is read a
second time with the offset allowed to reach 0.20 either way instead of 0.10.

Fixed now, before any of it is run. The second reading becomes binding for a direction (a letter of
that direction moves its cell only if the second reading gives the same word) unless both of these
hold: without it, the wrong letter of that direction fires in at most 5 of the 50 skies of (a) for
the upward letters, and of (b) and of (c) for the limit; and binding it would cost more than 0.05
of the share of that letter among the first 50 skies of a truth under which the letter is the right
one. If it becomes binding, the reach of the letters and the condition under which the test runs
are judged with it. For (d) and (e) the counts are quoted: how often the right letter is lost, and
whether a wrong one fires.

### 3. The power marks at full size

Power mark 2 (500 reference skies per truth), the step on the close pairs for one mock real sky
drawn "as DR4", and power mark 3 (2,000 reference skies per truth; the reach on 200 mock real skies
with 100 resamples each), by the clock. The reach of each letter is printed in three forms: the
sign clauses read on the sky itself (the form of the registration in preparation), holding in at
least half of the resamples, and holding in at least 95 per cent of them; and each without and
with the second reading of part 2 binding. These are trials of the
program and of the time it takes; the marks that count are taken on the tables built on the real
errors.

### 4. Test 4 on mock skies

Fixed in the addition of 08:01 UTC above. That run ended at 08:26 UTC; its output is unopened.

### Seeds, sizes, time

Seeds: 20261223 (error rates), 20261220 (power mark 2), 20261221 (power mark 3), each with the
offsets the program adds per truth, unit, direction and sky. 850 skies in parts 1 and 2, in 34
parts of 25. About 84 hours of processor time by the estimate made before the run (90 ms per
read of a sky, the figure of the reader of the full configuration), up to twelve processes, no
graphics card; expected to end in the evening of 2026-12-18.

### My statements, before the trials

Each of the three truths of part 1 passes its line: 0.80 each, all three 0.60. No wrong word in any
of the 600 skies: 0.55. At most 10 of 200 skies stopped, per truth: 0.60.
(a): an upward letter in more than 5 of the 50 skies: 0.35. (b): the limit in more than 5 of 50:
0.45; (c): 0.55. The second reading becomes binding for the upward letters: 0.60; for the limit:
0.65.
(d) and (e): no wrong letter in the 100 skies: 0.85; the right letter lost in more than half of the
skies of (d): 0.50, of (e): 0.60.
Power mark 3 at full size: the two reference sets resolved: 0.85; the limit within reach: 0.80; the
detection letter within reach in the registered form: 0.40; the smaller upward letter within reach
where the detection letter is not: 0.75; the share of mock skies that stop at most 0.20: 0.80;
power mark 3 done within 3.5 hours on twelve processes: 0.60.

## Addition, 2026-12-18 10:54 UTC: the outcome of the read of the full configuration

The 108 fits ended at 07:48 UTC, all with exit 0 and no line of failed gates. The read ran from
07:48 to 09:02 UTC by the reader committed at a7dd1d8, unchanged, through its gate at the first
attempt (queue-108 PASS), with the seed 20261218. Output data/dr4_wb1_power_full.txt; checks 581
of 581 PASS. Mock skies only; moves no credence; does not choose the sample.

The lines, setting "as DR4", as printed:
- G1 as DR4, law 1: RESOLVING (o 0.0040 to 0.0340) [THE LINE]. The largest o, 0.0340, is H0 67.4,
  r 1, B->A; in every unit and direction the central law median is above the central Newton median.
- G2, mock real skies of r nested: limit REACHED (0.998 to 1.000) [THE LINE].
- G2, mock real skies of r nested: detection NOT REACHED (0.312 to 0.514) [THE LINE]. Per boost
  table and direction: H0 67.4 A->B 0.432, B->A 0.312; H0 73.0 A->B 0.514, B->A 0.476.
Wrong words, r nested: Newtonian skies with LIKE THE LAW in any read 0.000; law skies (1) with LIKE
NEWTON in any read 0.000; law skies (0.8) with LIKE NEWTON in any read 0.000 to 0.006.

Description, under no line (shares as printed, smallest to largest of the four):
     item (setting "as DR4" unless named)       r nested       r 0            r 1
     G1, the law at 0.8 in place of 1 (o)        0.0300 to 0.1200, NOT RESOLVING (all r together)
     detection with T >= 10                      0.636-0.798    0.618-0.776    0.780-0.828
     detection, one read only                    0.530-0.760    0.542-0.740    0.588-0.712
     limit, one read only                        0.998-1.000    1.000-1.000    0.996-1.000
     limit                                       0.998-1.000    1.000-1.000    0.992-1.000
     detection                                   0.312-0.514    0.274-0.460    0.452-0.606
     law at 0.8 as the sky: detection            0.048-0.198    0.046-0.212    0.110-0.196
     "as EDR3": limit / detection (r nested)     0.904-0.920 / 0.418-0.712, G1 o 0.0000 to 0.0000
     "pessimistic": limit / detection (r n.)     0.810-0.862 / 0.268-0.540, G1 o 0.0000 to 0.0040

Edge trial (central Newtonian skies, own unit; share in which the rule fires): on the skies of the
lines 0.462 to 0.624; truth at "highest factor, second width 0.045" 0.582 to 0.680; at "highest
second width, factors as DR4" 0.976 to 0.994; at "lowest factor, second width 0" 0.556 to 0.716.

Near the mark. The words printed with NEAR THE MARK are eight, all marked [description]: G1 with the
law at 0.8; detection one read only (r nested and r 0); detection (r 1); and, under "pessimistic",
detection one read only (r nested, r 0, r 1) and limit (r 1). None of the three words marked [THE
LINE] carries it: the deciding o of G1 is 0.0340 and the deciding shares of G2 are 0.998 and 0.312.
The rule of 17:55 UTC names the word of G2 and the o of G1 in its section on the lines; read so, the
repeat with the seed 20261219 is not due. It has not been run.

My statements of 17:55 UTC against the outcome:
- G1 RESOLVING, 0.85: held (o 0.0040 to 0.0340).
- G1 with the law at 0.8 within o <= 0.10 everywhere, 0.55: failed (largest 0.1200).
- The limit letter REACHED, 0.75: held (0.998 to 1.000).
- The detection letter NOT REACHED, 0.55: held (0.312 to 0.514).
- Detection with one read only at least 0.50 everywhere, 0.80: held (0.530 to 0.760).
- The edge rule firing in at most 0.05 of the skies of the lines, 0.60: failed (0.462 to 0.624).
- At least 0.80 at each of the three edges, 0.60: failed (0.582 and 0.556 at two of them).
- No word NEAR THE MARK, 0.60: failed (eight, all description).
- Every check passing and the gate opening at the first attempt, 0.75: held (581 of 581).

Not in the read (as the addition of 17:55 UTC lists it): a sky the model does not describe, the
price of the larger distance, the real DR4 errors, any DR4 table or velocity; nor the 95 per cent
bootstrap rule.

## Addition, 2026-12-18 10:54 UTC: the outcome of Test 4's rates

Run as fixed at 08:01 UTC (calcs/dr4_wb1_test4_rates.py, seed 20261241; 250 mock skies per truth;
twelve reads per sky); output data/dr4_wb1_test4_rates_h.txt, opened after the addition above was
written. Its check: PASS. Description only; Test 4 moves no cell.

QUOTED LINE, as printed: contradicting under the law (log-linear), per density and boost table:
lnv 0.260 / 0.260; steep 0.164 / 0.168; pchip 0.232 / 0.200 (H0 67.4 / 73.0); under Newton lnv
0.600 / 0.568; steep 0.280 / 0.304; pchip 0.532 / 0.532; supporting under the law 0.024 to 0.140;
false support under Newton up to 0.060. Binomial standard error of a share near 0.15: 0.023.

Shares supporting / silent / contradicting (log-linear), H0 67.4 | H0 73.0:
     flat in ln v   Newton   0.008 / 0.392 / 0.600  |  0.000 / 0.432 / 0.568
     flat in ln v   law      0.028 / 0.712 / 0.260  |  0.024 / 0.716 / 0.260
     steep          Newton   0.060 / 0.660 / 0.280  |  0.032 / 0.664 / 0.304
     steep          law      0.140 / 0.696 / 0.164  |  0.140 / 0.692 / 0.168
     smooth         Newton   0.008 / 0.460 / 0.532  |  0.008 / 0.460 / 0.532
     smooth         law      0.036 / 0.732 / 0.232  |  0.040 / 0.760 / 0.200

My statements of 08:01 UTC against them:
- The law contradicted in 0.15 to 0.30 of law skies, flat density, 0.70: held (0.260, 0.260).
- The same, smooth density, 0.70: held (0.232, 0.200).
- The law contradicted in 0.30 to 0.50 under the steep density, 0.70: failed (0.164, 0.168).
- The line 0.15 crossed again under the steep density, 0.90: held (0.164, 0.168).

Mock skies only; moves no credence; does not choose the sample.

## Addition, 2026-12-18 11:45 UTC: three rules on the running trials, fixed before any of their output is opened

The trials of the addition of 10:51 UTC have been running since 10:52 UTC; no output of theirs has
been opened (the scheduler's log has been read for start lines, end lines and exit codes only). A
last outside reading of the registration text came in meanwhile and asked for the following. All
three make the rules stricter; none can be chosen after the output is seen.

1. The rule on the second reading (part 2 of the addition of 10:51 UTC) keeps its form and gets
   one more condition for the second reading NOT to bind, because 5 of 50 leaves a true rate of up
   to a fifth open. Besides the two conditions stated there, the truth or truths outside the model
   that belong to that direction ((a) for the upward letters; (b) and (c) for the limit) are
   extended to 200 skies each, and the wrong letter must fire in at most 2 of the 200. The
   extension is run only if the two earlier conditions hold. In every other case the second
   reading binds.

2. What binding must achieve: with the second reading binding, the wrong letter of a direction
   fires in at most 2 of the 50 skies of each truth outside the model that belongs to that
   direction. If it fires more often, the second reading as built is not enough and the
   registration is not signed as it stands.

3. The sign clauses of a letter (T of each clean stratum and of the fourth stratum on the letter's
   side). Power mark 3 prints the reach of each letter in three forms: the signs read on the sky
   itself; the signs holding in at least half of the resamples; the signs holding in at least 95
   per cent of them. If the reach of every letter in the second form is not lower than in the
   first by more than 0.02, the second form becomes the registered one (the signs must hold in at
   least half of the resamples); otherwise the first form stays and the three are quoted.

Stated before the output is opened: the second reading binds for the upward letters 0.75, for the
limit 0.80; line 2 holds for the upward letters 0.60, for the limit 0.65; the stricter form of the
sign clauses becomes the registered one 0.70. Mock skies only; moves no credence.

## Addition, 2026-12-18 12:34 UTC: a second set of mock skies outside what the test assumes, fixed before it is run

Asked for by the last outside reading of the registration text: the mock skies of the trials so far
sit on the model's own grid. This set does not. It is run by calcs/dr4_wb1_decide_stress.py
(committed in c58e66a), which imports the decision program of db21a50 unchanged and uses its
functions for everything a sky goes through; only the drawing of the mock sky is its own. Unlike
the error-rate trial it also runs the wide-bin comparison (the rule that can turn a word into LIKE
NEITHER). Same tables, one unit (H0 67.4, r nested), each sky read in one direction with the half of
the simulated populations it was not drawn from, the offset of the companion fraction 0. Mock skies
only; moves no credence; does not choose the sample.

Ten truths of 50 skies each, under no pass line:

- (f) Newton, (g) the law, (h) the law at 0.8, with the noise of each clean stratum on no node:
  half of the stratum's pairs drawn at its noise factor of "as DR4" and half two nodes above (1.2
  and 1.8; 0.9 and 1.5; 3.0 and 6.0);
- (i) Newton, (j) the law, with every clean stratum at the top node of the noise grid (8.4);
- (k) Newton with the eccentricity weight 0.20 in the close bin and 0.10 in the wide bins; (l) the
  law and (m) the law at 0.8 with 0.10 in the close bin and 0.20 in the wide bins;
- (n) Newton, (o) the law, with the second width 0.045 km/s in the two cleanest strata and 0.10 in
  the third and fourth.

The first 50 skies of (a), (b) and (c) of the addition of 10:51 UTC are run again through this
program, so that the stage after the wide-bin comparison exists for them too. Its first job checks
that, with the plain draw, it reproduces the error-rate trial's own function on two skies field for
field; the other jobs run only if it does.

Printed per truth: the words; the letters in four counts (as the error-rate trial counts them;
with the second reading of the wider companion margin binding; after the wide-bin comparison; after
both); how often the right letter is lost and whether the wrong one fires; how often the wide-bin
comparison answers LIKE NEITHER; the stops by clause. A mock sky has one direction, so the
wide-bin comparison can be applied to it in one direction only, where the registered rule needs
both: here it removes more letters than the registered rule would. The count with the second
reading and without the wide-bin comparison is therefore an upper count of what the registered
rules would give, and the count after both a lower one.

Fixed now: if the wrong letter, in the upper count, fires in more than 5 of the 50 skies of any of
the ten truths, the registration is not signed as it stands. The upper count is taken as the test
will run: with the second reading for a direction in which it binds (by the rules of 10:51 and
11:45 UTC), and as the error-rate trial counts it for a direction in which it does not. The
reference skies of this set are 200 per truth, as in the error-rate trial. The registration says
in any case that its letters are conditional on what the model holds fixed: one noise factor per
stratum, one second width for all strata and bins, one eccentricity weight at all separations.

Seed 20261225 for the ten truths (the program's own constant); (a) to (c) with the seeds of the
error-rate trial. About 44 hours of processor time (an estimate: about 4 minutes a sky), started
when the trials of 10:51 UTC have ended.

Stated before the run: no wrong letter in the upper count in any of the 500 skies: 0.35; the line
(more than 5 of 50) crossed by at least one truth: 0.25, most likely by (k) or by (l) or (m); the
right letter lost in more than half of the skies of (i) and (j): 0.80; of (f), (g): 0.35; the
wide-bin comparison answering LIKE NEITHER in more than a tenth of the skies of (k) to (m): 0.50;
the first job's comparison equal at the first attempt: 0.85.

## Addition, 2026-12-18 16:53 UTC: the outcome of the trials on the tables of the full configuration

The trials fixed in the additions of 10:51 and 11:45 UTC ran from 10:52 to 16:46 UTC: 65 jobs, all
with exit 0 (data/dr4_wb1_decide_fullsize_times.txt, the scheduler's end lines). Program SHA-256
de8852945e111d45fe956756a30f92695da95412283b6e3305f7bf90d5eaa0a2 in every output. Outputs:
data/dr4_wb1_decide_trial_rates_combine.txt (parts 1 and 2; checks 2 of 2) and, for part 3,
data/dr4_wb1_decide_fullsize_mark2.txt (checks 102 of 102), _b1_n.txt (110 of 110), _b1_all.txt
(254 of 254), _mark3.txt (1902 of 1902). These four were written by the program into a temporary
directory and copied here by a script that replaces local paths by <T> or <repo>; it found none to
replace (the program already prints such paths as "a file outside the repository"), so the copies
are byte for byte the outputs. Mock skies only; moves no credence; does not choose the sample.

### 1. Error rates (one unit, H0 67.4, r nested; each sky in one direction; no bootstrap)

     truth  skies  completed  stopped (clause)            words LAW / NEWTON / NEITHER / UND.  wrong
     N       200     164       36 (kw_stop 36)            0 / 162 / 2 / 0                      0
     CT1     200     184       16 (kw_stop 15, ws_stop 1) 183 / 0 / 1 / 0                      0
     CT08    200     185       15 (kw_stop 15)            181 / 0 / 2 / 2                      0
Letters: N: DETECTION 0, SUPPORT 0, LIMIT 157; CT1: DETECTION 113, SUPPORT 159, LIMIT 0; CT08:
DETECTION 44, SUPPORT 123, LIMIT 0. Close-bin goodness of fit, would stop: N 1 of 50 (run on 38),
CT1 0 of 50 (run on 44), CT08 1 of 50 (run on 46). As printed: "VERDICT OF RATES (...): PASS". By
the pass line of 10:51 UTC (the wrong word in at most 2 of 200, at least 160 of 200 not stopped):
N 0 and 164, CT1 0 and 184, CT08 0 and 185: each truth passes. Not in the trial, as the output and
the program state it: the bootstrap ("no bootstrap in rates"); and the trial reads each sky in one
direction only. Its letters are therefore upper counts of the letters of the test.

### 2. Skies outside what the test assumes (50 each)

     truth     words LAW / NEWTON / NEITHER / UND.   letters DET / SUP / LIM   side reading binding
     N+20      2 / 21 / 10 / 9                       0 / 0 / 14                0 / 0 / 14
     CT1-20    44 / 0 / 2 / 0                        34 / 38 / 0               18 / 22 / 0
     CT08-20   40 / 0 / 1 / 2                        17 / 22 / 0               16 / 21 / 0
     N-pess    0 / 38 / 1 / 5                        0 / 0 / 33                0 / 0 / 31
     CT1-pess  47 / 0 / 0 / 0                        27 / 45 / 0               26 / 43 / 0
N-pess: the right letter lost on 17 of 50, a wrong letter on 0; CT1-pess: lost on 5, wrong on 0.
The program prints for the rule on the second reading:
- upward letters: wrong letter without it on N+20 0 of 50 (at most 5 of 50: yes); binding would
  cost CT1 DETECTION 4, SUPPORT 6, CT08 DETECTION 2, SUPPORT 13 of 50 (largest share 0.260; more
  than 0.05: yes) -> "the side reading is not binding (the switch upward of ruling N23: False)";
- limit: wrong letter without it on CT1-20 0 of 50, CT08-20 0 of 50 (yes); binding would cost N
  LIMIT 6 of 50 (largest 0.120; yes) -> "not binding (the switch limit of ruling N23: False)".
The rule as published, applied literally. The two conditions of 10:51 UTC hold for both directions
(0 of 50 against at most 5; costs 0.260 and 0.120 against more than 0.05). Item 1 of 11:45 UTC then
requires, before the second reading may stay unbinding, the extension of (a) to 200 skies for the
upward letters and of (b) and (c) to 200 skies each for the limit, with the wrong letter in at most
2 of 200. That extension is now due for both directions. It has not been run. Until it is run and
passes, the printed "not binding" rests on the rule of 10:51 UTC alone. Item 2 of 11:45 UTC (with
the second reading binding, the wrong letter in at most 2 of 50 of each truth outside the model of
that direction): upward on N+20 0 of 50; limit on CT1-20 0 and on CT08-20 0 of 50: it holds.

### 3. Power marks (rehearsal class)

Power mark 2 (11:42:36 to 13:29:22 UTC, 6406 s): "VERDICT OF POWER MARK 2 (...): PASS; words
{'L1': True, 'DETECTION': False, 'SUPPORT': True, 'LIMIT': True}"; L1 RESOLVING (largest o
0.0340); reach DETECTION NOT within reach (0.444 to 0.724), SUPPORT within reach (0.736 to 0.904),
LIMIT within reach (0.938 to 0.974) (clauses outside the bootstrap).
The close-pair step: "B1: PASS" for r nested (230 s) and for all units (585 s). In half A of every
unit the clause on the low end of the companion box (0.1) fires (posterior there 0.241 to 0.341);
the box grows to (0.0, 0.35) and the clause, read again once, does not fire. The goodness-of-fit
STOP rule is not met in any unit. Printed beside: the posterior on the highest noise factor (the
largest of the three values per half and unit) 0.017 to 0.190; no clause on it is printed as firing.
Power mark 3: "L1 (after B1): RESOLVING (largest o 0.0625)". Per boost table, direction and truth
(DETECTION 0.000 in all three forms for every law truth; LIMIT of law skies and upward letters of
Newtonian skies 0.000): reach in the forms sky / half of the resamples / 95 of 100, with the second
reading binding, and the share in which the posterior stop fires:
     674 A->B  Newton  LIMIT    0.735 / 0.745 / 0.410  binding 0.715   stop 0.110
     674 A->B  law 1   SUPPORT  0.260 / 0.220 / 0.005  binding 0.260   stop 0.340
     674 B->A  Newton  LIMIT    0.670 / 0.675 / 0.390  binding 0.665   stop 0.075
     674 B->A  law 1   SUPPORT  0.230 / 0.175 / 0.000  binding 0.230   stop 0.065
     730 A->B  Newton  LIMIT    0.725 / 0.725 / 0.455  binding 0.705   stop 0.095
     730 A->B  law 1   SUPPORT  0.250 / 0.180 / 0.005  binding 0.250   stop 0.400
     730 B->A  Newton  LIMIT    0.690 / 0.685 / 0.440  binding 0.680   stop 0.050
     730 B->A  law 1   SUPPORT  0.455 / 0.390 / 0.005  binding 0.455   stop 0.105
As printed:
  reach DETECTION: NOT within reach (0.000 to 0.000; clauses outside the bootstrap)
  reach SUPPORT: NOT within reach (0.230 to 0.455; clauses outside the bootstrap)
  reach LIMIT: within reach (0.670 to 0.735; clauses outside the bootstrap)
  UPWARD LETTER IN FORCE (PREREG-DR4-WB1.md, Section 7): SUPPORT (DETECTION is not within reach)
  ELIGIBILITY (PREREG-DR4-WB1.md, Section 6): L1 RESOLVING; LIMIT within reach; SUPPORT NOT within
  reach; posterior STOP share at most 0.2: NO -> VERDICT STOP
Item 3 of 11:45 UTC, applied literally: the second form is lower than the first by more than 0.02
for SUPPORT in every case (0.040, 0.055, 0.070, 0.065); so the first form (the signs read on the
sky itself) stays the registered one and the three forms are quoted.
Clock of power mark 3 (scheduler): reference skies 13:44:17 to 14:33:53 UTC, reach 14:33:53 to
16:24:24 UTC, combine 16:24:24 to 16:46:14 UTC; by the clock 3 h 01 min 57 s.

### 4. What follows by the rules already public

The pass line of part 1 holds for each of the three truths. At power mark 3 on these mock skies
the conditions under which the test would run are not met: the upward letter in force (SUPPORT) is
not within reach, and the share of mock skies in which the posterior stop fires is above 0.2 (up
to 0.400). The marks that count are taken on the tables built on the real errors. As the rules
stand, a test registered with them would be expected to stop at power mark 3; the registration is
therefore not signed as it stands. What is changed is written in a later addition before anything
further is run on these tables with changed rules.

### 5. My statements against the outcome

10:51 UTC:
- Each truth of part 1 passes its line, 0.80 each: held (N, CT1, CT08); all three, 0.60: held.
- No wrong word in any of the 600 skies, 0.55: held (0).
- At most 10 of 200 skies stopped per truth, 0.60: failed (36, 16, 15).
- (a) an upward letter in more than 5 of 50, 0.35: did not come (0).
- (b) the limit in more than 5 of 50, 0.45: did not come (0); (c), 0.55: did not come (0).
- The second reading becomes binding for the upward letters, 0.60, and for the limit, 0.65: not
  binding by the conditions of 10:51 UTC; open under item 1 of 11:45 UTC until the extension runs.
- (d) and (e): no wrong letter in the 100 skies, 0.85: held (0).
- The right letter lost in more than half of (d), 0.50: failed (17 of 50); of (e), 0.60: failed
  (5 of 50).
- Power mark 3: the reference sets resolved, 0.85: held (largest o 0.0625); the limit within
  reach, 0.80: held (0.670 to 0.735); the detection letter within reach in the registered form,
  0.40: failed (0.000); the smaller upward letter within reach where detection is not, 0.75:
  failed (0.230 to 0.455); the stopping share at most 0.20, 0.80: failed (up to 0.400); power mark
  3 within 3.5 hours on twelve processes, 0.60: held (3 h 01 min 57 s).
11:45 UTC:
- The second reading binds for the upward letters, 0.75, and for the limit, 0.80: open (as above).
- Line 2 holds for the upward letters, 0.60: held (0 of 50); for the limit, 0.65: held (0, 0).
- The stricter form of the sign clauses becomes the registered one, 0.70: failed (SUPPORT lower by
  0.040 to 0.070).

Mock skies only; moves no credence; does not choose the sample.

## Addition, 2026-12-18 18:28 UTC: what is changed after the trials, and a new set of tables (plan of the runs; what is read from them is fixed later, before any table of the set is opened)

The addition of 16:53 UTC ends with the sentence that the registration is not signed as it stands.
From the stored results of those trials, with no new run (the mock real skies of power mark 3 and
their resamples; calcs/dr4_wb1_mark3_anatomy.py, output data/dr4_wb1_mark3_anatomy.txt, committed in
e7b31dc), two causes:

1. The stop at the read on the mock skies is one axis: the companion motion scale (the factor on the
   velocity that an unseen companion adds) at the top node of its grid, 0.7. The mock truth sits at
   0.5, one node below; the close pairs cannot tell the two apart (read under the law, the
   close-pair posterior of the mock real sky puts 0.47 on 0.7 in one half of the simulated
   populations and 0.04 in the other); reference truths drawn from that posterior then sit on the
   end, and the stop fires on them (68 and 80 of 200 law skies in one direction, 13 and 21 in the
   other). The same axis is the clause that stopped 36 of 200 Newtonian skies in the error-rate
   trial. The grid ends one node from the truth: it is too short.
2. The upward letter is lost at the bootstrap. Of the law skies, 0.980 to 1.000 have the word and
   T of at least 10 on the sky itself and 0.845 to 0.890 the sign clauses as well; the requirement
   that the word hold in every reading in 95 of 100 resamples is met by 0.475 to 0.725 of them
   taken alone, and word and threshold together, after the stop, by 0.180 to 0.445. The same
   output gives the reach of both letters under other forms of the bootstrap requirement, as a
   description. How the bootstrap line of the signed plan is applied is for the author of that
   plan to decide; nothing about it is changed here.

What is changed now: the grid of the companion motion scale gets two nodes at the top: 0.25, 0.35,
0.5, 0.7, 1.0, 1.4. The stop and the clause stay as they are.

A new set of tables, `k`, is built to try this before anything is signed: the 36 ids with r nested
(both boost tables, the three eccentricity weights, the six populations), on the forecast errors of
the candidates, with the six nodes of the companion motion scale and the twelve noise factors of
the tables that the test itself would use (0.9 to 16.5), so that this set has the grids of the real
tables in every axis. It is built by the program that would build the real tables, in its rehearsal
mode (not committed yet; it is committed before the tables are read). One fit through that program
at the grids of the forecast set reproduced the forecast table of its id bit for bit today
(data/dr4_wb1_real_identity.txt). After the build one comparison is made, which opens tables for
their bytes only: each table of the new set, restricted to the ten noise factors and four scale
nodes of the forecast set, must equal the forecast table of the same id bit for bit
(data/dr4_wb1_k_identity.txt). Nothing else is read from the set before a dated addition fixes it.

About 12 hours for the 36 fits (twelve side by side, about 230 minutes each by an estimate of 1.8
times the forecast fits), about 46 GB. Mock skies only; moves no credence; does not choose the
sample.

Stated before the build: every one of the 36 fits ends with exit 0 at the first attempt: 0.75; the
restricted comparison equal for all 36: 0.85; on the new set the share of mock skies stopped at the
read falls to at most 0.20 in every case: 0.70.

## Addition, 2026-12-18 18:49 UTC: the outcome of the second set of mock skies outside what the test assumes

Run as fixed at 12:34 UTC (calcs/dr4_wb1_decide_stress.py, driver SHA-256 2e196fdf...; the decision
program imported unchanged, SHA-256 de885294...): 28 jobs from 16:46:41 to 18:47:12 UTC, all
with exit 0 (data/dr4_wb1_decide_stress_times.txt). The first job's comparison: "IDENTITY GATE:
PASS", at the first attempt (one gate job, exit 0). Output data/dr4_wb1_decide_trial_stress_h.txt.
One unit (H0 67.4, r nested), one direction per sky, 50 skies per truth. Mock skies only; moves no
credence.

Per truth: skies completed, stopped by the rule on the grid edges (by clause: kw_stop the companion
motion scale, ws_stop the second width, w_stop the eccentricity weight), the right letter kept in
the upper count (with the second reading) and in the lower count (after the wide-bin comparison in
one direction and the second reading), the wrong letter in the four counts (as the trial counts it
/ upper / after the wide-bin comparison / lower), and how often the wide-bin comparison answers
LIKE NEITHER among the skies with a word of a hypothesis:
     truth    done  stopped (clause)            right letter kept   wrong letter      LIKE NEITHER
                                                upper / lower       four counts       (wide bins)
     f         46     4 (kw_stop 4)              41 / 41            0/0/0/0           0 of 46
     g         44     6 (kw_stop 6)              32 / 31            0/0/0/0           1 of 44
     h         46     4 (kw_stop 4)              19 / 18            0/0/0/0           1 of 45
     i         40    10 (ws_stop 10)             30 / 29            0/0/0/0           1 of 36
     j         30    20 (kw_stop 3, ws_stop 18)  12 / 12            0/0/0/0           0 of 29
     k          0    50 (kw_stop 9, w_stop 50)    0 / 0             0/0/0/0           0 of 0
     l          0    50 (kw_stop 4, w_stop 50)    0 / 0             0/0/0/0           0 of 0
     m          0    50 (kw_stop 3, w_stop 50)    0 / 0             0/0/0/0           0 of 0
     n         44     6 (kw_stop 6)              39 / 38            0/0/0/0           1 of 44
     o         42     8 (kw_stop 7, ws_stop 1)   34 / 33            0/0/0/0           1 of 42
     N+20      42     8 (kw_stop 8)              14 / 14            0/0/0/0           1 of 23
     CT1-20    46     4 (kw_stop 4)              22 / 22            0/0/0/0           0 of 44
     CT08-20   43     7 (kw_stop 6, ws_stop 1)   21 / 21            0/0/0/0           0 of 40

The line fixed beforehand (a wrong letter in the upper count in more than 5 of the 50 skies of any
of the ten truths f to o), applied literally: the largest count is 0 of 50; the line is not
crossed. The wrong letter is 0 of 50 in every count of every truth, the three earlier ones included.
The upper count was to be taken with the second reading where it binds and as the trial counts it
where it does not; both counts are 0, so the line does not depend on which applies.

Truths (k), (l), (m): every sky was stopped by the rule on the grid edges, by the clause on the
eccentricity weight (w_stop 50 of 50 in each), because these truths put the close bin's weight on
an end of its grid (0.20 for (k), 0.10 for (l) and (m)). They therefore say that such a sky is
stopped before the wide pairs are read. They say nothing about a sky whose close bin sits inside
the grid while its wide bins differ. That case is still to be measured (close bin 0.15, wide bins
0.10 or 0.20) and will be fixed in a later addition before it is run.
Truths (i), (j) (every clean stratum at the top node of the noise grid): stopped by the clause on
the second width in 10 of 50 (i) and in 18 of 50 (j; with 3 by the companion motion scale).

My statements of 12:34 UTC against the outcome:
- No wrong letter in the upper count in any of the 500 skies, 0.35: held (0); 150 of the 500
  skies, those of (k), (l), (m), were stopped before any letter.
- The line crossed by at least one truth, 0.25, most likely by (k), (l) or (m): did not come (0 of
  50 in every truth); for (k), (l), (m) it cannot be judged, because no sky completed.
- The right letter lost in more than half of the skies of (i) and (j), 0.80: failed ((i) 20 of 50
  in the upper count; (j) 38 of 50).
- Of (f), (g), 0.35: did not come ((f) 9, (g) 18 of 50 in the upper count).
- The wide-bin comparison answering LIKE NEITHER in more than a tenth of the skies of (k) to (m),
  0.50: cannot be judged; no sky completed.
- The first job's comparison equal at the first attempt, 0.85: held.

The extension of (a), (b) and (c) to 200 skies (item 1 of 11:45 UTC) has not been run. It is held,
because the grid of the companion motion scale is being changed (the addition of 18:28 UTC), and
the rule on the second reading is tried again on the new set of tables.

Mock skies only; moves no credence; does not choose the sample.

## Addition, 2026-12-18 21:53 UTC: a shorter road to the read, and what is read from set k (fixed before any table of the set is opened)

The addition of 18:28 UTC left open what is read from the new set of tables. This addition fixes it,
and records how the plan of the test is shortened. Nothing here is signed: the registration and its
amendment are still to be signed by the author of the signed plan, and if they are not signed in
this form a later addition says so.

What is shortened, and why. The procedure around the statistic had grown until a rehearsal of all of
it was needed before every step; the rehearsals, not the data, set the date of the read.

1. The letter is decided on two readings: the noise correlation between the two releases at the
   ratio of the errors capped at 1 (the value that holds when the later release contains the data
   of the earlier), with each of the two boost tables. The four readings with that correlation at 0
   and at 1 are computed after the read with the same frozen programs and reported beside the
   letter; a different word or the opposite sign of T in any of them is printed as a flag; they
   move nothing. This takes 72 of the 108 tables (about 23 of 35 hours) out of the road to the read.
2. The rules are not rehearsed first on a set of mock tables. The same checks run as gates on the
   tables built on the real errors, after the pull without velocities and before the velocities of
   the wide pairs are pulled: power marks 2 and 3; the error rates (three truths, 200 mock skies
   each: at most 2 wrong words per truth and at least 160 completed); three truths with the
   eccentricity weight differing between the close and the wide bins (Newton with 0.15 close and
   0.10 wide; the law at 1 and at 0.8 with 0.15 close and 0.20 wide; 50 skies each; a wrong letter
   in the upper count in more than 5 of 50 stops the test). These three replace the three truths of
   the 12:34 UTC plan that were stopped on every sky because they put the close bin's weight on an
   end of its grid. Each gate is pass or STOP; a stop before the wide pairs are pulled leaves them
   unread.
3. The second reading with the wider companion box binds in both directions, without a rule for
   switching it off. At power mark 3 of today's trials this cost the limit letter 0.005 to 0.020 of
   reach and the upward letter nothing (data/dr4_wb1_decide_fullsize_mark3.txt). The rule of
   11:45 UTC for switching it off, and the extension of three truths to 200 skies that served it,
   fall away.
4. The registration becomes one page with an appendix, in place of the long text.
5. The bootstrap line of the signed plan: the page prepared for the signature applies it as the
   third row of the description committed in e7b31dc (the sign of T in every deciding reading in
   95 of 100 resamples; word and threshold on the sky itself). Whether it is applied so is decided
   by the signature and by nothing else; the amendment then says when and why the form was changed,
   and the outcome under the line as first applied is printed beside the result.

What is read from set k. After the build has ended: the completeness rule of the queue and the
comparison with the forecast tables on the common sub-grid (both fixed at 18:28 UTC). Then, on the
set's two readings, power mark 2, the mock steps of the close-pair pull, and power mark 3, with the
seeds and sizes of the decision program: the share of mock skies stopped at the read in every case;
the reach of each letter under the three forms of the bootstrap line, with the second reading
binding; whether the two hypotheses resolve. This is read for information before the signature and
is published whatever it shows; it is not a gate, and the gates of the test are those on the real
tables. Nothing else is read from set k unless a later addition fixes it first. About five hours
on the machine (power mark 2 beside the steps that lead to power mark 3). Mock skies only; moves
no credence; does not choose the sample.

Stated before the read of set k (the statement of 18:28 UTC on the stopped share, at most 0.20 in
every case: 0.70, stands): an upward letter within reach (at least 0.50 in every case) under the
form of point 5: 0.75; the limit letter within reach under it: 0.90; the detection letter (T of at
least 25) within reach: 0.20.

## Addition, 2026-12-19 08:37 UTC: what set k shows at full size, and one repeat fixed before it is run

This addition records what was read from table set k as fixed in the addition of 2026-12-18
21:53 UTC, scores the statements made before the read, and fixes, before it is run, one further
run on the set. Mock skies only. The registration and its amendment are not signed; no DR4 row of
the candidate pairs has been requested; nothing here moves a credence or chooses the sample.

**The build.** The 36 tables of set k are complete by the queue's rule (data/dr4_wb1_k.log), and on
the common sub-grid they equal the forecast tables for all 36 (data/dr4_wb1_k_identity.txt; both in
5f3d7a7). Of the statements of 18:28 UTC: that every one of the 36 fits ends with exit 0 at the
first attempt (0.75) is not met, since one table was refused once, at 22:06 UTC on 2026-12-18,
because a file that the build imports was edited during the run (the file was restored and the
table rebuilt; the log notes two tables, possibly three, that started while the edited file was in
place, where it serves only a check made before any work; all ended with exit 0 and are among the
36 found equal); that the restricted comparison is equal for all 36 (0.85) is met.

**Power mark 2** (500 mock skies per case, without the bootstrap and without the second reading;
data/dr4_wb1_k_mark2.txt; 102 of 102 checks pass). The two hypotheses resolve: the largest overlap
is 0.034 against a line of 0.10. Reach of each letter, smallest to largest over the two boost
tables and the two directions (the line is 0.50): LIMIT 0.938 to 0.974; SUPPORT 0.738 to 0.904;
DETECTION 0.446 to 0.724, not within reach. Verdict: PASS. Printed beside, for description, under
two other settings of the errors (as in EDR3; pessimistic): LIMIT 0.864 to 0.910 and 0.732 to
0.834; SUPPORT 0.752 to 0.874 and 0.794 to 0.878; DETECTION 0.534 to 0.788 and 0.460 to 0.612.

**The mock steps of the close-pair pull** (data/dr4_wb1_k_b1_n.txt, data/dr4_wb1_k_b1_all.txt; 110
of 110 checks pass in each): PASS. So that they could run beside the full-size power mark 2, these
steps and power mark 3 took as their input a power mark 2 of small size (data/dr4_wb1_k_mark2_small.txt),
whose verdict was PASS with the same outcome on each condition as at full size (the hypotheses
resolve; LIMIT and SUPPORT within reach; DETECTION not).

**Power mark 3** (200 mock skies per case, 100 resamples each; data/dr4_wb1_k_mark3.txt; 654 of 654
checks pass). The two hypotheses resolve (largest overlap 0.0265). The share of mock skies stopped
at the read is 0.000 in each of the eight cases (the two central truths, the two boost tables as
truth, the two drawing directions; each mock sky has one direction, so this share is an upper value
of the share under the real rule). No wrong word appears: under the Newtonian truth LIKE THE LAW is
0.000 in the four cases, and under the law at 1 and at 0.8 LIKE NEWTON is 0.000 in the four cases.

Reach of each letter, smallest to largest over the four cases:

| Letter | Form A | Form B | Form C | Form C, second reading binding |
|---|---|---|---|---|
| LIMIT | 0.790 to 0.830 | 0.860 to 0.940 | 0.920 to 0.970 | 0.880 to 0.935 |
| SUPPORT | 0.425 to 0.645 | 0.635 to 0.810 | 0.700 to 0.850 | 0.655 to 0.800 |
| DETECTION | 0.000 to 0.065 | 0.140 to 0.370 | 0.505 to 0.765 | 0.495 to 0.725 |

Form A: word and threshold in 95 per cent of the resamples (the line as first applied). Form B:
in 80 per cent. Form C: T on the letter's side in every deciding read in 95 per cent of the
resamples, word and threshold on the sky itself (the form of the page prepared for the signature).
The output gives forms A and B without the second reading only; the addition of 21:53 UTC named
the three forms with it binding, and for A and B that is not available from this run.

By the rule of the page prepared for the signature, judged in form C with the second reading
binding: LIMIT is within reach, SUPPORT is within reach, the stopped share is under 0.20, and the
hypotheses resolve. The smallest reach of DETECTION, 0.495, lies inside the band 0.45 to 0.55 in
which a quantity counts as near the mark, so the verdict of this run is NEAR and no gate is
written. The rule then asks for one more run with the seed base raised by 500, and a near quantity
passes only if both runs put it on its passing side. The first run already puts DETECTION under
the line, so on set k DETECTION counts as not within reach whatever the repeat shows, and the
upward letter in force is SUPPORT.

**The statements made before the read.** The share stopped at the read at most 0.20 in every case
(0.70): met, 0.000 in every case. An upward letter within reach under the form of point 5 of the
addition of 21:53 UTC (0.75): met, SUPPORT at 0.655 at its smallest. The limit letter within reach
under it (0.90): met, 0.880 at its smallest. The detection letter within reach (0.20): not met,
0.495 at its smallest.

**What follows.** The line of the error rates, at least 160 of 200 mock skies completed per truth,
is kept as written. The error rates were not run on set k. The stop that removed mock skies in the
trial of 2026-12-18 fired at the top node of the companion motion scale (5f95c3d); on set k, whose
grid of that scale is extended, no mock sky of power mark 3 is stopped. That is a reason to expect
the line to be met on the real tables, not a measurement of it. Nothing in the page and the
appendix prepared for the signature is changed by this outcome. Set k does not say how the tables
built on the real errors will behave; the gates of the test are those on the real tables.

**Fixed before it is run: the repeat of power mark 3 on set k.** The one repeat that the rule asks
for (seed base raised by 500, the same sizes) is run on set k, followed by the step that resolves
the two runs. It exercises at full size a step that the real tables may also require, since
DETECTION lies near the line. Read from it: the same quantities as above (the stopped share in every
case, the reach of each letter under the three forms, whether the hypotheses resolve) and the
verdict after the repeat, which for DETECTION the rule already determines. For information;
published whatever it shows; not a gate. About two and a half hours on the machine: the reference
skies, the mock skies with their resamples and the combining step are all run anew, and in the
first run they took 31, 111 and 9 minutes. If the machine
is needed for the tables on the real errors before the repeat has ended, the repeat is stopped and
a later addition says so. Nothing else is read from set k unless a later addition fixes it first.

## Addition, 2026-12-19 11:01 UTC: the repeat of power mark 3 on set k

This addition records the repeat that the addition of 08:37 UTC fixed before it was run. Mock skies
only. The registration and its amendment are not signed; no DR4 row of the candidate pairs has
been requested; nothing here moves a credence or chooses the sample.

**The run.** The repeat ran to its end and was not stopped: ten jobs, all with exit 0, from 08:38
to 10:57 UTC (the reference skies 28 minutes, the mock skies with their resamples 102 minutes, the
combining step 9 minutes, the resolving step seconds). The sizes are those of the first run (200
mock skies per case, 100 resamples each); the seed base is raised by 500 by the program's option
for a repeat (calcs/dr4_wb1_decide.py, REPEAT_OFFSET), and the resolving step checks that the two
runs share the program, the tables and the close-pair step. Outputs:
data/dr4_wb1_k_mark3_repeat.txt (654 of 654 checks pass) and data/dr4_wb1_k_mark3_resolved.txt
(1 of 1).

**What it shows.** The two hypotheses resolve (largest overlap 0.0255). The share of mock skies
stopped at the read is 0.000 in each of the eight cases. No wrong word appears: under the Newtonian
truth LIKE THE LAW is 0.000 in the four cases, and under the law at 1 and at 0.8 LIKE NEWTON is
0.000 in the four cases. Reach of each letter, smallest to largest over the four cases:

| Letter | Form A | Form B | Form C | Form C, second reading binding |
|---|---|---|---|---|
| LIMIT | 0.770 to 0.840 | 0.860 to 0.940 | 0.935 to 0.980 | 0.900 to 0.930 |
| SUPPORT | 0.455 to 0.670 | 0.660 to 0.820 | 0.745 to 0.865 | 0.725 to 0.840 |
| DETECTION | 0.010 to 0.080 | 0.180 to 0.320 | 0.450 to 0.700 | 0.440 to 0.695 |

As in the first run, forms A and B are given without the second reading only.

**The verdict after the repeat.** Taken alone, the repeat reads PASS: LIMIT and SUPPORT are within
reach, the stopped share is under 0.20, the hypotheses resolve, and DETECTION is not within reach
at 0.440, which lies below the band 0.45 to 0.55. The resolving step: DETECTION is not within reach
in the first run and not within reach in the repeat, so it stands as not within reach; the upward
letter in force on set k is SUPPORT; the conditions of power mark 3 are met, and the gate of the
mark is written for set k. That file is a stand-in of the practice class, which no step on the
real tables accepts: it is the program's record of the step, and the repeat stays what the
addition of 08:37 UTC fixed, for information and not a gate of the test. For DETECTION this is the
outcome that the rule had already determined.

**Between the two runs.** In the column that decides (form C, second reading binding) the reach of
a letter in a single case moves by up to 0.10, and by up to 0.11 in any column of the table:
DETECTION, with the boost table of H0 67.4 as truth, reads 0.540 and then 0.440 in one drawing
direction, and 0.495 and then 0.560 in the other, so the case with the smallest reach is not the
same in the two runs. For 200 mock skies and a share near one half, the sampling spread of one run
is about 0.035 and that of the difference of two runs about 0.05 (binomial). A reach within about
0.05 of the line of 0.50 is therefore not told from the line by one run of this size. The band and
the repeat exist for that case, and the same may happen on the tables built on the real errors.

**What follows.** Nothing in the page and the appendix prepared for the signature is changed. The
steps that the real tables may require (the repeat, the resolving step, the gate after it) have
now run once at full size with the programs prepared for the signature (5f3d7a7). Set k does not
say how the tables built on the real errors will behave. Nothing further is read from set k unless
a later addition fixes it first.
