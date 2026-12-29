# A look at the wide pairs after the read of test WB5: the plan

Written 2026-12-21, about 23:25 UTC, before the look is made. Test WB5 (PREREG-DR4-WB5.md, registration e46d11e) read the 11,348
wide pairs on 2026-12-21: LIMIT, cell -3 (commit 24d6ba7); its second record is commit 87286a9. Two things in those records ask for a
description. The statistic T (-81 to -100 in the four readings) lies beyond nearly all Newtonian mock skies, whose median is near
-20, so that by the word of test WB4 the sky reads LIKE NEITHER. And the two coarse numbers of the second record, the median
velocity cell and the share of pairs in the upper ten cells, differ between Newton, the law and the sky by 0.01 to 0.03 only, which
does not show where a difference of 80 to 100 in log likelihood comes from.

## What this look is

- A description of data already read. It names no letter, fills no cell and moves neither 32 nor 8. The letter and the cell of WB5
  stand as recorded, whatever the look shows.
- Nothing is fitted anew and no program of WB1 to WB5 is changed or run under its own name. A new program,
  calcs/dr4_wb5_look.py, reads the data file of WB5 and the tables through the frozen programs as libraries.

## What is computed

For each of the four readings, in the two clean strata, each hypothesis is taken at its own joint best node of the fit on all four
bins, the node at which the deviances of WB5 are computed. Then:

1. For each separation bin (the close bin and the three wide bins): the observed counts in the 20 velocity cells, summed over
   angle, beside the counts each hypothesis expects there, and the contribution of each velocity cell to the difference of log
   likelihood, law minus Newton. The same for the 6 angle cells, summed over velocity.
2. The totals of that difference by bin and by stratum, and the best nodes themselves (noise factor, spread, second width,
   companion share and scale) under each hypothesis, beside the best nodes of the close pairs alone.
3. For Newton alone: the same observed and expected counts read as a description of fit, cell by cell (where the sky departs
   from Newton's best node by more than twice the square root of the expected count).

## How it will be read

Fixed before the look. If most of the difference sits in the upper velocity cells of the wide bins, with fewer pairs observed than
the law expects, the sky lacks the fast pairs the law predicts. If it sits in the lower cells, with more slow pairs observed than
the law expects, the law is penalised for a deficit of slow pairs. If it sits in the angle cells, or in the close bin, or if the
best nodes of the two hypotheses differ by more than one node on an axis, the difference is one of the model's nuisance fit and not
plainly one of speed, and it is reported as that. A difference spread evenly over many cells is reported as spread. No reading
changes the record of WB5.

## Outcome (dated addition, 2026-12-21, 23:33 UTC)

The look ran once (calcs/dr4_wb5_look.py, data/dr4_wb5_look.txt; the sums below by calcs/dr4_wb5_look_sums.py,
data/dr4_wb5_look_sums.txt). Its three checks hold: the sums over cells reproduce the eight deviances of the second record of WB5,
the counts are those of the read, and the expected counts sum to the observed.

**1. Where the fits sit.** The joint best node of each hypothesis, in the four readings:

| Fit | Companion share, close / wide | Companion scale | Second width (km/s) | Noise factor, Q1 | Noise factor, Q2 |
|---|---|---|---|---|---|
| Close pairs alone, either hypothesis | 0.05 | 1.4 | 0.1 | 6 or 4.2 | 11.8 |
| All four bins, Newton | 0.2 / 0.1 | 0.5 (the low end of its grid) | 0 | 3 | 6 or 4.2 |
| All four bins, the law | 0.15 / 0.05 | 0.7 | 0 | 0.9 or 1.2 (0.9 is the low end of its grid) | 4.2 |

Under either hypothesis the wide pairs pull the fit toward less scatter than the close pairs alone ask for; under the law, to the
floor of the noise grid in the cleanest stratum. The two hypotheses differ by five or six nodes on that axis and by one node on the
companion share and scale.

**2. Where the difference sits.** In the reading H0 = 67.4 with the tables of half B, over the 8,055 wide pairs of the two clean
strata, each hypothesis at its own best node:

| Scaled velocity | Observed | Newton expects | The law expects | Difference of log likelihood, law minus Newton |
|---|---|---|---|---|
| below 0.346 | 1,986 | 2,013.9 | 1,960.1 | -58.1 |
| 0.346 to 0.613 | 2,686 | 2,608.5 | 2,496.5 | -124.9 |
| 0.613 to 0.815 | 1,616 | 1,630.4 | 1,626.0 | -13.0 |
| 0.815 to 1.442 | 1,620 | 1,635.5 | 1,851.1 | +166.6 |
| above 1.442 | 147 | 166.7 | 121.2 | -48.4 |

The law moves pairs from scaled velocities of 0.35 to 0.61 up to 0.82 to 1.44, where it expects 1,851; the sky has 1,620 there and
Newton expects 1,636. The totals of the difference in the four readings are -81.0, -85.6, -92.1 and -100.9. The close bin holds
between -3.2 and +3.1 of that; the first wide bin (2 to 6 kAU) 0.35 to 0.47 of it, the second (6 to 20 kAU) 0.54 to 0.57, the third
(20 to 50 kAU) between -0.05 and 0.10. It is the net of large terms of both signs, and two or three of the 120 velocity cells of the
wide bins hold half of it (the cleanest stratum at 6 to 20 kAU, scaled velocity 0.35 to 0.61). The angle cells carry terms of both
signs as well, +69 to +87 in the first and -72 to -89 in the last.

**3. Newton as a description.** Of the 208 velocity and angle cells of the clean strata, 15 or 16 differ from Newton's best node by
more than twice the square root of the expected count. The largest are an excess in the second stratum at 2 to 6 kAU at scaled
velocity 1.44 to 1.92 (46 pairs against 22 to 27 expected; 3.6 to 5.0 such units), a deficit in the same stratum at 6 to 20 kAU at
1.08 to 1.44 in two of the readings (53 against 84; 3.4), and deficits in the first angle cell (2.2 to 3.1) in three of the six wide
blocks.

**4. The reading, by the wording fixed before the look.** The best nodes of the two hypotheses differ by more than one node on an
axis, the noise factor of the cleanest stratum. The difference is therefore one of the model's nuisance fit and not plainly one of
speed, and it is reported as that. Beside it stands what the table shows: the pattern named in the plan for speed is present, fewer
pairs than the law expects in the upper cells and more below them, and it is there although the law's fit has already set the noise
of the cleanest stratum to the lowest node of its grid. The first weakness that the registration named, that the close pairs teach
the scatter of the wide pairs, is met here under both hypotheses: the wide pairs ask for less scatter than the close pairs do. The
mock skies of the registration were drawn at what the close pairs alone prefer, which is why T lies outside their range and why the
word of test WB4 reads LIKE NEITHER. The record of WB5, its letter and its cell are unchanged.

## Dated addition, 2026-12-24, 05:01 UTC: a second look, the statistic under other settings; plan

Written before the look is made. Why: the registered statistic was computed once, with the share of
orbits at eccentricity 0.95 to 0.995 held at 0.20 in every bin, the noise factor of the wide pairs
tied to that of the close pairs within two nodes (G), and a companion motion factor whose grid ends
at 0.5. The first look (above) found both best nodes at an end of a grid. Four cold readings of a
draft of the revised Paper 1, made on 2026-12-24, each ask first how T changes under other settings,
and a later description of the angles of the pairs (DR4-OPEN-READ.md) gives shares of 0.08, 0.10 and
0.02 where the test held 0.20. Tables built for the earlier tests on these pairs allow a part of the
answer with no new table.

### What this look is

- A description of data already read, made after T is known. It names no letter, fills no cell and
  moves neither 32 nor 8. The record of WB5, its letter and its cell stand whatever the look shows.
- No program of WB1 to WB5 is changed or run under its own name. A new program,
  calcs/dr4_ws_sens.py, imports the frozen programs as libraries and has its own writer. No table is
  built and no simulated sky is drawn. No variant below therefore has a rate of wrong outcomes:
  "the thresholds are met" describes three numbers and is not the outcome of a test.

### Tables (all on disk since the tests they were built for; both H0 tables, both halves)

- The read's tables (tag wb4q): share 0.20; 14 noise factors from 0.9 to 32.3; companion motion
  factor 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0; second width 0, 0.045, 0.1, 0.2, 0.3, 0.45 km/s.
- The tables of the first two tests (tags wb1q and wb2q): shares 0.10, 0.15, 0.20 and 0.25; 12 noise
  factors from 0.9 to 16.5; companion motion factor 0.25, 0.35, 0.5, 0.7, 1.0, 1.4; second width 0,
  0.045, 0.1, 0.2 km/s.
- The shared grid: the 12 noise factors, the companion motion factors 0.5 to 1.4, the four second
  widths. Every joint best node of the read lies inside it.

### Checks before any variant is computed (mode selftest)

If one fails, no variant is computed and only the failure is reported.

1. On the read's tables and full grid the new program returns T, S and G of the record
   (data/dr4_wb5_read.txt) to the four printed decimals, in the four readings.
2. The read's tables cut to the shared grid and the first test's tables at 0.20 cut to the same give
   the same T, S and G to 1e-6.
3. The function that frees the noise of the wide pairs agrees with a brute-force sum on a small
   synthetic table, for the widest set of offsets, to 1e-9.

Printed in the same mode, as the cost of the shorter grid and not as a variant: T, S and G at 0.20
on the shared grid minus their values on the full grid.

### Variants

Every one is printed, in the four readings: T, S, G with two nodes, the log evidence of each
hypothesis, and the joint best node of each hypothesis with a mark where it sits on an end of its
grid.

- V1. One share for all bins: 0.10, 0.15, 0.20, 0.25, on the shared grid.
- V2. One share for the close bin and another for the three wide bins: the sixteen combinations, on
  the shared grid (the likelihood is a product over bins, so the per-bin terms of two table sets
  are joined before the sums over the nuisances).
- V3. The flat average of the evidence over the four shares of V1, and over the sixteen
  combinations of V2.
- V4. The noise of the wide pairs freer than in G: offsets of up to 3 nodes, up to 5 nodes, and all
  nodes (the noise factors of close and wide pairs then independent; the spread stays shared), on
  the read's tables at 0.20; and with all nodes at each share of V1 on the shared grid.
- V5. The companion motion factor down to 0.25: the six factors 0.25 to 1.4 with the four second
  widths and the 12 noise factors, at each share of V1.
- V6. The floor of the noise grid, a proxy only: T on the read's tables at 0.20 with the node 0.9
  removed, and with the nodes 0.9 and 1.2 removed.

### How it will be read (fixed now)

The thresholds of the registered rule are T at most -10, S below 0 and G at most -5 in all four
readings.

- Share (V1, V2, V3). If the thresholds are met in every variant: "within the shares 0.10 to 0.25,
  alike or different for close and wide pairs, the three numbers of the rule stay beyond their
  thresholds". If not: "the three numbers depend on the share", with the variants that do not meet
  them. In either case the smallest and the largest T of each reading are given, and if in any
  reading the smallest size of T is less than half of the registered one the sentence "the margin
  depends strongly on the share" is added.
- Noise (V4). If G computed with all nodes is at most -5 in all four readings: "tying the noise
  factor of the wide pairs to that of the close pairs is not what carries the numbers". If not: "it
  is".
- Companion motion factor (V5). If the thresholds are met: "the end of the grid at 0.5 is not what
  carries the numbers", with the place of Newton's best node (inside the grid, or on its new end
  0.25). If not: "it is".
- V6 is given as numbers only. A T that moves toward zero when the lowest noise nodes are removed
  says that the law's evidence leans on them; nothing is concluded about nodes below 0.9.
- Which share the pairs prefer under each hypothesis (the largest log evidence and the differences
  from it) is printed and described. It is no measurement of the share: among these four the close
  pairs alone put their whole posterior on 0.20 (WB2).

### What it cannot say

Nothing about a share below 0.10, where the angles point, or above 0.25. Nothing about a noise
factor below 0.9. Nothing about another form of the eccentricity law, another model of the
companions, or a scatter that follows the orbital speed. No rate of wrong outcomes for any variant,
since no simulated sky is drawn at these settings. The fit of the wide pairs (k of 500) is not
recomputed: its reference deviances exist for 0.20 on the full grid only. Each of these needs new
tables or new simulated skies (by the build logs about four hours of machine time for one more
share and about two hours for a longer noise grid).

### Program and run

The program is committed with its hash and the output of its checks before its run. It is run once
(the run refuses if its record exists). Record: data/dr4_ws_sens.txt.

## Dated addition, 2026-12-24, 05:26 UTC: outcome of the second look (the statistic under other settings)

One run, 2026-12-24 05:19 to 05:23 UTC, record data/dr4_ws_sens.txt (SHA-256 4dcc489bcced...), program
calcs/dr4_ws_sens.py as committed before the run (SHA-256 39d0f45b9434...; its checks in
data/dr4_ws_sens_selftest.txt). The three checks pass in the run as well. A description of data
already read, made after T was known: no letter, no cell, 32 and 8 unchanged; the record of WB5
stands. No simulated sky was drawn, so no number below has a rate of wrong outcomes.

Order of the four readings throughout: H0 67.4 A->B, B->A; H0 73.0 A->B, B->A. Negative favours
Newton. The registered values: T -81.1, -85.6, -91.9, -100.4.

Before the variants. Check 1: T, S and G of the record are returned to the four printed decimals.
Check 2: the read's tables cut to the shared grid equal the first test's tables at 0.20 (difference
0); at H0 67.4 this holds by construction, the read's shared nodes having been copied from those
tables, at H0 73.0 the two sets were built apart. Check 3: the freed noise factor equals a
brute-force sum to 6e-14. The shorter grid costs nothing in T (0.0000) and at most 0.04 in S and
0.06 in G. The 96 table files of the first two tests have the hashes recorded when they were built.
The values of the companion motion factor and of the second width on those tables are not stored
in them: they are taken from the builders' text, and check 2 confirms them on the shared nodes only.

1. The share of orbits at eccentricity 0.95 to 0.995, one value for all bins (V1). T:
     share 0.10    -34.3   -44.5   -48.1   -53.9
     share 0.15    -53.6   -67.2   -66.6   -75.6
     share 0.20    -81.1   -85.6   -91.9  -100.4
     share 0.25   -108.0  -112.9  -120.3  -127.3
   S and G lie within 2.7 of T in every line. Each step of 0.05 in the share moves T by 18 to 28.
   At 0.10 the size of T is 0.42, 0.52, 0.52 and 0.54 of the registered size.
2. One share for the close bin and another for the wide bins (V2, sixteen combinations). T is of
   the smallest size where both are 0.10 (the line above) and of the largest where both are 0.25.
   Both shares matter, that of the wide bins more: with the close bin at 0.20 and the wide bins at
   0.10, T is -54.1, -63.0, -65.2, -70.9; with the close bin at 0.10 and the wide bins at 0.20 it
   is -65.1, -75.1, -76.1, -88.5. S is at most -35.6 and G at most -34.4 in every combination.
3. The flat average of the evidence over the shares (V3): over the four of V1, T is -53.6, -67.2,
   -66.6, -75.6 (the term at 0.15 carries the average under both hypotheses); over the sixteen of
   V2, -51.1, -67.9, -64.9, -77.7.
4. Which share the pairs prefer among these (no measurement of the share). With one share for all
   bins both hypotheses prefer 0.15: under Newton 0.20 lies 10.3 to 10.7 lower, 0.10 lower by 49.9 to
   54.8 and 0.25 by 76.3 to 80.5; under the law 0.10 lies 30.6 to 33.1 lower, 0.20 lower by 29.1 to
   37.7 and 0.25 by 126 to 132. With two shares Newton prefers 0.20 for the close bin and 0.15 for
   the wide bins; the law prefers 0.15 and 0.10, and 0.10 is the lowest share for which a table
   exists. The test held 0.20 in every bin.
5. The noise of the wide pairs freer than in G (V4), at 0.20 on the read's tables. G with two nodes
   (registered): -80.3, -86.6, -90.6, -101.6; up to three nodes -80.0, -85.6, -90.2, -100.8; up to
   five -77.2, -85.3, -90.1, -99.4; with the noise factors of close and wide pairs independent
   -74.3, -83.8, -89.3, -98.3. Independent, at the other shares on the shared grid: 0.10 -33.1,
   -45.3, -47.3, -54.8; 0.15 -52.7, -66.5, -66.0, -75.2; 0.25 -97.1, -103.0, -108.9, -115.3.
   Against G with two nodes on the same tables that is a move toward zero of 1.3 to 6.0 at 0.20,
   of at most 1.4 at 0.10 and 0.15, and of 10.0 to 11.7 at 0.25.
6. The companion motion factor down to 0.25 (V5). T changes by at most 0.9 against V1 at any share
   (0.10: -35.1, -44.5, -49.0, -53.9; the other three shares unchanged to the printed decimal).
   Newton's best factor stays at 0.5 at the shares 0.15, 0.20 and 0.25 in all four readings, now
   inside the grid; at 0.10 it is 0.35 in two readings and 0.5 in two.
7. The floor of the noise grid, a proxy only (V6). Without the node 0.9: -81.6, -85.6, -92.0, -101.4.
   Without 0.9 and 1.2: -81.2, -88.7, -91.8, -102.5. T does not move toward zero.

The readings, by the wording fixed in the plan:

- Share: "within the shares 0.10 to 0.25, alike or different for close and wide pairs, the three
  numbers of the rule stay beyond their thresholds". Smallest and largest T of each reading: -108.0
  and -34.3; -112.9 and -44.5; -120.3 and -48.1; -127.3 and -53.9. In the first reading the smallest
  size is less than half of the registered one (0.423), so the sentence is added: "the margin
  depends strongly on the share".
- Noise: "tying the noise factor of the wide pairs to that of the close pairs is not what carries
  the numbers" (G with all nodes at most -5 in all four readings, at 0.20 and at each other share).
- Companion motion factor: "the end of the grid at 0.5 is not what carries the numbers"; Newton's
  best node is inside the longer grid except as said in item 6.
- V6 as numbers only: the law's evidence does not lean on the two lowest noise nodes. Nothing is
  concluded about nodes below 0.9.

What this does not say, as the plan set out. Nothing about a share below 0.10. That is where it
matters: the angles of the pairs give 0.08, 0.10, 0.02 and 0.00 from the close bin outward
(DR4-OPEN-READ.md, twenty-fourth addition), the law's own preference above runs to the lowest wide
share available, and T shrinks toward that side by 18 to 23 per step of 0.05 between 0.15 and 0.10
(c, from the printed digits). Whether the three numbers stay beyond their thresholds at shares of 0
to 0.05 is not known from this run, and no continuation of the lines above is offered as a result.
Nothing either about a noise factor below 0.9, another form of the eccentricity law, another model
of the companions, or a scatter that follows the orbital speed. The fit of the wide pairs (k of
500) was not recomputed.

## Dated addition, 2026-12-24, 05:29 UTC: shares below 0.10 by continuing the tables; plan

Written before anything of it is computed. Why: the outcome above leaves open the side that matters.
The angles of the pairs give shares of 0.08, 0.10, 0.02 and 0.00 from the close bin outward, the
law's own preference runs to the lowest share for which a table exists, and T shrinks toward that
side. Tables at 0 and 0.05 do not exist; building them takes about eight hours of machine time.
This addition tries a shorter way first and says how far it can be trusted.

### The method

A model population holds the same simulated orbits at every share w: one fixed draw per orbit
decides whether it belongs to the part at eccentricity 0.95 to 0.995, and it does when the draw is
below w. A table is the mean over orbits of each orbit's probability per cell, so its expectation
is a straight line in w: P(w) = (1 - w) B + w E. Tables at lower shares can therefore be continued
from the stored ones, cell by cell in probability (not in its logarithm):

- form 1, from the two nearest: P(0.05) = 2 P(0.10) - P(0.15); P(0) = 3 P(0.10) - 2 P(0.15);
- form 2, from a longer lever: P(0.05) = 1.5 P(0.10) - 0.5 P(0.20); P(0) = 2 P(0.10) - P(0.20).

The continuation is exact in expectation and noisy in fact: the orbits between two shares stand in
for others, and a cell can come out at or below the smallest value a table can hold. Such cells are
set to the smallest value that the stored tables hold in the same block of cells (the builder floors
an empty cell at 1e-5 before it adds the parts for chance alignments), the block is normalised
again, and the number of such cells that hold pairs of the sky is printed. Read in the builder
(calcs/stage9i_finealpha.py): the share enters only through the choice between two eccentricities
per orbit by one fixed draw, and each block is normalised by the number of its draws. The floor is
the one place where a table is not a straight line in w; the gates below measure what that costs.

### Gates, on stored tables only (mode gates; they return numbers already in the record)

The same forms, moved up so that the target exists:

- g1 (form 1, one step): 2 P(0.15) - P(0.20) against the stored 0.10; 2 P(0.20) - P(0.25) against
  the stored 0.15.
- g2 (form 1, two steps): 3 P(0.20) - 2 P(0.25) against the stored 0.10.
- g3 (form 2, one step): 1.5 P(0.15) - 0.5 P(0.25) against the stored 0.10.
- g0 (between, no continuation): 0.5 P(0.10) + 0.5 P(0.20) against the stored 0.15.

For each gate and reading: T, S and G from the continued tables minus those from the stored ones
(the stored values are V1 of the outcome above, which the program must first return to 1e-6).
The error of a form is the largest absolute difference over the readings and over T, S, G: e1 for
one step of form 1 (g1, both targets), e2 for two steps (g2), e3 for form 2 (g3). Form 2 at a
share of 0 has no gate of its own (it would need a table at 0.30); it is given the larger of e2
and e3. If e1, e2 or e3 exceeds 10 the method is called too coarse for that form: its numbers are
printed and nothing is read from them. If all forms are too coarse, nothing is read at all and the
tables have to be built.

### Variants (mode run, once; every one printed in the four readings, both forms)

- L1. One share for all bins: 0.05 and 0.
- L2. The close bin at 0.10, 0.15 and 0.20 (stored tables) with the three wide bins at 0.05 and at 0.
- L3. Bin by bin, near what the angles give: 0.10, 0.10, 0, 0; and 0.10, 0.10, 0.05, 0 (close bin
  outward). Only the two outer bins are continued.
- L4. The flat average of the evidence over the six shares 0, 0.05, 0.10, 0.15, 0.20, 0.25 (one
  share for all bins), and which of the six each hypothesis prefers.

All on the shared grid of the outcome above. T, S, G with two nodes, the log evidence of each
hypothesis and the best nodes are printed as before.

### How it will be read (fixed now)

Thresholds as before: T at most -10, S below 0, G at most -5, in all four readings. With e the
error of the form in use:

- "beyond the thresholds" if T + e <= -10, S + e < 0 and G + e <= -5 in all four readings;
- "not beyond the thresholds" if in some reading T - e > -10, or S - e >= 0, or G - e > -5;
- otherwise "not decided by this method".

A variant is read only if both forms give the same of these three sentences; if they differ, "the
forms disagree" and nothing is read. For L3, the first of its two sets is the one read. The
sentences for the whole: if L1 at 0.05 and at 0, L2 and L3 are all "beyond the thresholds": "by
continuation of the tables the three numbers stay beyond their thresholds down to a share of 0".
If any is "not beyond": "by continuation of the tables the outcome of the rule depends on the share
below 0.10", with the variants. Otherwise: "not decided; the tables have to be built".

### What it is and is not

A description of data already read, after T is known: no letter, no cell, 32 and 8 unchanged, the
record of WB5 stands. No simulated sky: no rate of wrong outcomes. A continued table is not a built
one: whatever this gives, tables at 0 and 0.05 remain the proper check, and a sentence read here is
to be quoted with the word "continuation". The program (calcs/dr4_ws_low.py, new; it imports the
frozen programs and calcs/dr4_ws_sens.py as libraries) is committed with the output of its gates
before its run; the run is made once and refuses if its record data/dr4_ws_low.txt exists.

## Dated addition, 2026-12-24, 05:42 UTC: one sentence of the plan above corrected, before the run

Found while the program was written, before any variant was computed. The plan says of the table
builder that "each block is normalised by the number of its draws" and that "the floor is the one
place where a table is not a straight line in w". The first is not exact and the second is wrong.
The builder drops the draws beyond the catalogue's ceiling on the relative velocity and divides
each block by the number of draws KEPT (calcs/stage9i_finealpha.py, the lines that form `keep` and
the histogram that follows). That number changes with the share, because the two kinds of orbit
pass the ceiling at different rates. A stored table is therefore the ratio of two straight lines
in w, not a straight line, and a continuation carries a second source of error beside the floor
and the noise of the orbits that stand in.

What follows for this look. Nothing in the method, the gates, the variants or the readings is
changed. The gates continue stored tables by the same steps and compare with stored tables, so
their errors e1, e2 and e3 contain this effect as it is between the shares 0.10 and 0.25. They do
not measure it at 0.05 or 0 separately; the ratio of two straight lines is smooth, so no jump is
expected there, but that is an argument and not a measurement. The sentences of the plan stay as
fixed, each to be quoted with the word "continuation", and tables built at 0 and 0.05 remain the
proper check.

## Dated addition, 2026-12-24, 06:01 UTC: outcome of the continuation (shares below 0.10)

One run, 2026-12-24 05:46 to 05:59 UTC, record data/dr4_ws_low.txt (SHA-256 05e46d704a35...), program
calcs/dr4_ws_low.py as committed before the run (SHA-256 d9bb2aad940c...; its gates in
data/dr4_ws_low_gates.txt). A description of data already read, made after T was known: no letter,
no cell, 32 and 8 unchanged; the record of WB5 stands. No simulated sky: no rate of wrong outcomes.
Every number below at a share of 0.05 or 0 comes from continued tables, not from built ones.

Order of the four readings: H0 67.4 A->B, B->A; H0 73.0 A->B, B->A. Negative favours Newton.

The gates, on stored tables. The stored values of the outcome of 05:26 UTC are returned (against
the four printed decimals of the record to half a unit of the last one, and to 1e-6 against values
recomputed by the first program's path; the plan's 1e-6 against the record itself cannot be made
with four decimals). Continued against stored, largest difference over the four readings and over
T, S and G: between two stored shares 2.1 (g0); form 1, one step, 2.2 (e1); form 1, two steps, 8.0
(e2); form 2, 3.0 (e3). None is above the line of 10. These are measured differences at the shares
0.10 and 0.15. They are not bounds at 0.05 and 0.

1. One share for all bins (L1). T:
     share 0.05, form 1    -36.6   -40.9   -51.5   -49.3     form 2   -37.4   -42.1   -52.7   -50.1
     share 0,    form 1    -56.6   -57.2   -71.6   -70.3     form 2   -59.6   -62.1   -77.3   -73.1
   With the stored shares of the outcome above, T by share (first reading): 0: -57 or -60; 0.05:
   -37; 0.10: -34; 0.15: -54; 0.20: -81; 0.25: -108. The size of T is smallest near 0.05 to 0.10
   and grows on both sides; it does not go on shrinking toward a share of 0.
2. The close bin at a stored share, the wide bins continued (L2), form 1. Wide bins at 0.05: close
   bin 0.10: -33.7, -41.0, -48.4, -49.9; 0.15: -36.5, -44.6, -51.2, -54.0; 0.20: -50.3, -59.2, -65.6,
   -68.8. Wide bins at 0: close bin 0.10: -48.4, -50.8, -61.9, -60.0; 0.15: -50.8, -53.0, -64.2,
   -63.0; 0.20: -60.0, -62.3, -77.1, -72.2. Form 2 differs from form 1 by at most 5.7 in any line of
   this addition.
3. Bin by bin, near what the angles give (L3). Shares 0.10, 0.10, 0, 0 from the close bin outward:
   -39.1, -50.0, -55.0, -60.6 (form 2: -39.7, -49.3, -55.5, -59.2). Shares 0.10, 0.10, 0.05, 0:
   -35.4, -46.4, -50.5, -56.9 (form 2: -36.0, -45.6, -50.9, -55.7).
4. The flat average of the evidence over the six shares (L4): -53.6, -67.2, -66.6, -75.6 in both
   forms, the same as over the four stored shares, because the term at 0.15 carries it. The log
   evidence of either hypothesis lies 163 to 190 lower at a share of 0.05 than at 0.15, and 396 to
   414 lower at 0. That is not read as a measurement of the share: the gates measure the errors of
   T, S and G, which are differences between the hypotheses, not of the log evidence itself, and
   floored cells that hold pairs lower both hypotheses alike.
5. Over all 22 lines of the run the T nearest to zero is -33.7, -40.9, -48.4 and -49.3 by reading
   (0.42, 0.48, 0.53 and 0.49 of the registered size (c)), the largest S is -35.0 and the largest G
   -33.8. Of the entries of the continued tables 0.9 to 1.6 per cent were set to the floor; of the
   entries that hold pairs of the clean strata, 0.14 to 0.38 per cent.

The readings, by the wording fixed in the plan. Every variant is "beyond the thresholds" in both
forms, with the error of its form (2.2 or 3.0 at 0.05; 8.0 wherever a share of 0 enters). For the
whole: "by continuation of the tables the three numbers stay beyond their thresholds down to a
share of 0".

Beside the plan. The per-variant sentences in the record do not carry the word "continuation"; it
belongs to each of them. One line of the record ("thresholds met") is printed without the error of
the form and is not a reading. The count of floored entries is pooled over both hypotheses.

What this is and is not, as planned and as corrected at 05:42 UTC. A continued table is not a built
one: the orbits between two stored shares stand in for others, the floor acts on up to 0.38 per
cent of the entries that hold pairs, and a stored table is the ratio of two straight lines in the
share. The gates contain all three between 0.10 and 0.25 and say nothing separate about 0.05 and 0.
Tables built at 0 and 0.05 (about eight hours of machine time) remain the proper check. Not touched
by either part of this look: a noise factor below 0.9, another form of the eccentricity law,
another model of the companions, a scatter that follows the orbital speed, the fit of the wide
pairs, and the rate of wrong outcomes at any setting other than the registered one.

## Dated addition, 2026-12-24, 06:07 UTC: beside the outcomes above (a sentence corrected; a grid end)

Found on a cold reading of the two records, after both outcomes were written. Nothing is rerun.

1. A sentence corrected. The outcome of 05:26 UTC says of the lowest noise nodes that "T does not
   move toward zero". That is not exact. Without the node 0.9, T changes by -0.55, -0.02, -0.09 and
   -0.99 in the four readings, away from zero; without 0.9 and 1.2 by -0.08, -3.16, +0.12 and
   -2.06: in the third reading it moves toward zero, by 0.12 (-91.9379 to -91.8137). Right is:
   seven of the eight changes are away from zero, by 0.02 to 3.2, and one is toward zero by 0.12.
   The reading that the law's evidence does not lean on these nodes describes those sizes.

2. A grid end that the outcomes did not report, though the records print it. The plan asked for
   the best node of each hypothesis with a mark where it sits on an end of its grid. Under the law
   the best companion motion factor at the registered share is 0.7 in all four readings, inside
   every grid. At the lower shares it sits on the UPPER end of the grid that exists there: 1.4 in
   three of the four readings at a share of 0.10 (1.0 in the fourth), in two of four at 0.15 (0.7
   in the other two), and in three of four at 0.05 by continuation. At a share of 0 by continuation
   it is 0.5, the lower end, in all four. The longer grid, up to 4.0, exists only for the read's
   tables at 0.20, and the check that the shorter grid costs nothing in T was made at 0.20 only.
   At shares of 0.15 and below the law's evidence may therefore be understated, and T may lie
   nearer to zero than printed. By how much is not known from the tables on disk. The best factor
   changes between 0.7 or 1.0 and 1.4 from one half of the populations to the other, which suggests
   that the likelihood is shallow along this axis; that is an indication, not a measurement.
   Newton's best factor is 0.5 at every stored share (with the grid extended to 0.25 it stays at
   0.5 at the shares 0.15 to 0.25 and is 0.35 in two readings at 0.10, as the outcome says); at
   the continued shares it is 0.5 or 0.7.

What follows. The sentences fixed in the two plans were applied as fixed and stand as a record of
what was computed. They are to be quoted with this limit: at shares other than 0.20 they hold on
the grid available at those shares, whose upper end the law's best companion motion factor
reaches. Tables built at lower shares should carry the longer grid of the read. The record of WB5,
its letter and its cell are unchanged.

## Dated addition, 2026-12-24, 10:43 UTC: tables built at a share of 0.10 on the read's grid; plan

Written before any of the twelve tables is built and before anything of the statistic is computed
on them. Made beforehand, from 10:29 to 10:41 UTC: the small identity builds of gate b1 below (a
few cells of model tables compared with stored tables; nothing of the sky's statistic), record
data/dr4_ws_build_smoke.txt. Why this look: the addition of 06:07 UTC reported a grid
end. At shares of 0.15 and below the tables exist only on a shorter grid, whose companion motion
factor ends at 1.4, and the law's best factor sits on that end (at 0.10 in three of the four
readings). The law's evidence may be understated there and T may lie nearer zero than printed. The
share 0.10 is where the size of T is smallest among the shares with stored tables (-34.3, -44.5,
-48.1, -53.9). One share is built, on the grid of the registered read, and the statistic is
computed on it once. The other shares are not built: about ten hours of machine time each.

### What is built

Twelve model tables (populations 31, 101, 202, 303, 404, 505; H0 67.4 and 73.0) at a share of 0.10
on the grid of the registered read: 14 noise nodes from 0.9 to 32.3, companion motion factors 0.5,
0.7, 1.0, 1.4, 2.0, 2.8, 4.0, widths 0, 0.045, 0.1, 0.2, 0.3, 0.45 (588 cells a table), in one
pass. A new wrapper (calcs/dr4_ws_build.py) takes the source of the generic builder as the frozen
program of the first build makes it for the stored tables at a share of 0.10 on the shorter grid,
replaces only the lists of companion factors and widths and lengthens the list of noise factors
to 14 (the method of calcs/dr4_wb4_tables.py), and sets the same environment, variable by
variable, as the one logged for the stored table; the share enters in one place
(T3_ETAWR=1.05,0.10). It changes no existing file and writes outside the repository. About ten
hours of GPU machine time, six tables side by side, and 31 GB; the tables are too large for the
repository and are identified by their SHA-256 in the record of the check.

### Gates (pass lines fixed now; a failed gate is reported as failed and nothing is read)

- b1, before the build: the wrapper's path, run on a few cells at a share of 0.10 inside the
  shorter grid, returns the stored table at those cells; run at 0.20 on a few cells outside the
  shorter grid, it returns the stored table of the read. Largest difference in log probability at
  most 1e-6. Already made, with that line fixed in the program: PASS, difference 0 on 8 cells
  (share 0.10, H0 67.4, population 31) and on 4 cells (share 0.20, H0 73.0, population 202).
- b2, after the build: on the 192 cells that the new tables share with the stored tables at 0.10
  (the 12 noise nodes from 0.9 to 16.5, factors 0.5 to 1.4, widths 0 to 0.2), each of the twelve
  new tables equals the stored one, at most 1e-6 in log probability.
- g1: the program of the look, on the stored tables of the read, returns the registered T, S and G
  to the four printed decimals.
- g2: on the new tables cut to the shared grid of the outcome of 05:26 UTC, it returns the values
  of that outcome at a share of 0.10, to 1e-6 against values recomputed by that program's path.

### Variants (mode run, once; each in the four readings)

- F1. A share of 0.10 in all bins, on the full grid. This is the one that is read.
- F2. The close bin at 0.20 (the stored tables of the read) with the three wide bins at 0.10; and
  the reverse, the close bin at 0.10 with the wide bins at 0.20. Full grid.
- F3. The flat average of the evidence over the shares 0.10 and 0.20, one share for all bins, and
  over the four combinations of F1, F2 and the registered setting. Full grid.
- F4. For F1, G with the noise of the wide pairs entirely free of the close pairs' noise.

Printed for each: T, S, G (two nodes), the log evidence of each hypothesis, the best node of each
hypothesis on every axis by value, with a mark where it sits on an end of its grid. For F1 and F2
also d, the value of T on the full grid minus the value on the shorter grid from the outcome of
05:26 UTC (for F1: -34.3, -44.5, -48.1, -53.9).

### How it will be read (fixed now)

Thresholds as before: T at most -10, S below 0, G at most -5, in all four readings.

- F1 beyond the thresholds in all four readings: "with tables built on the grid of the read, the
  three numbers of the rule stay beyond their thresholds at a share of 0.10". Otherwise: "with
  tables built on the grid of the read, the three numbers of the rule do not all stay beyond their
  thresholds at a share of 0.10", with the readings and values.
- The grid end. If d of F1 is at most 5 in size in all four readings: "the end of the shorter grid
  at 1.4 is not what carried the numbers at this share". Otherwise: "the end of the shorter grid
  moved T by up to [the largest size of d] at this share", with the sign in each reading (toward
  zero or away from it).
- If a best node of either hypothesis still sits on an end of the full grid, the axis and the value
  are stated beside the sentences.
- F2, F3 and F4 are printed beside F1 and compared with the same thresholds; no further sentence
  is fixed for them.

### What it is and is not

A description of data already read, after T is known: no letter, no cell, 32 and 8 unchanged, the
record of WB5 stands. No simulated sky is drawn, so no variant has a rate of wrong outcomes. One
share only: it measures what the grid end cost at 0.10 and says nothing measured about 0.15, where
the law's factor sat on the same end in two of four readings, nor about the shares 0 and 0.05,
which remain continuations of tables and not built ones. The build starts after this addition is
public. The program of the look (calcs/dr4_ws_full.py, new; it imports the frozen programs and
calcs/dr4_ws_sens.py as libraries and changes none of them) is committed with the output of its
gates before its run, and its run refuses if its record exists.

## Dated addition, 2026-12-24, 18:29 UTC: outcome of the look on tables built at a share of 0.10

The plan is the addition of 10:43 UTC above. What was done, in order. The twelve tables were built
from 10:43 to 18:14 UTC (data/dr4_ws_build_log.txt, 12 of 12 finished). Gate b2
(data/dr4_ws_build_check.txt, PASS): on the 192 shared cells each new table equals the stored
table of the shorter grid at the same share, largest difference 0 in log probability over
106,168,320 entries a table, no bin without a value; the size and SHA-256 of every file of the
tables are in that record. Gates g1 and g2 (data/dr4_ws_full_gates.txt, PASS): the tables of the
read return the registered T, S and G to the four printed decimals; the new tables cut to the
shared grid return the values of the outcome of 05:26 UTC at a share of 0.10 (difference 0 from
the recomputed values, at most 4.9e-05 from the record of four decimals). Both records were
committed (702453c) before the run. The run was made once, 18:19 to 18:23 UTC; record
data/dr4_ws_full.txt. Nothing was fetched from the archive.

Order of the four readings throughout: H0 67.4 A->B, B->A; H0 73.0 A->B, B->A. Negative favours
Newton. Thresholds as before: T at most -10, S below 0, G at most -5.

### F1, the one that is read: a share of 0.10 in all bins, on the full grid

                        T          S          G (two nodes)    d
    H0 67.4, A->B    -34.3168   -35.6143   -34.3973         +0.0044
    H0 67.4, B->A    -44.4027   -45.1142   -45.0080         +0.1091
    H0 73.0, A->B    -48.1217   -49.6182   -48.0174         +0.0104
    H0 73.0, B->A    -53.4704   -55.0708   -54.0738         +0.3983

d is T on the full grid minus T on the shorter grid (-34.3212, -44.5118, -48.1321, -53.8687, the
values of the second look). The thresholds are met in all four readings.

The two sentences fixed in the plan, as fixed:

- "with tables built on the grid of the read, the three numbers of the rule stay beyond their
  thresholds at a share of 0.10";
- "the end of the shorter grid at 1.4 is not what carried the numbers at this share": d is at
  most 0.40 in size, against the line of 5. In all four readings it is toward zero.

What d contains. The full grid is longer than the shorter one on three axes at once: the companion
motion factor (to 4.0, from 1.4), the second width (to 0.45, from 0.2) and the noise factor (to
32.3, from 16.5). d is the change from all three together, not from the end of the factor alone.
Newton's log evidence is the same on both grids to the four printed decimals, so the whole of d is
a gain of the law's. An evidence here is an unnormalised sum over the nodes, which added nodes can
only raise; the longer axis of the factor alone therefore gives no more than d.

### Best nodes of F1 on an end of the full grid (the plan asks for the axis and the value)

- The law. Its best companion motion factor is 1.0 in the first reading and 1.4 in the other
  three. On the full grid these are inside values: the nodes 2.0, 2.8 and 4.0 are not taken. Its
  best noise factor is 0.9, the lowest node, in one of the two strata in every reading (Q1 in
  three readings, Q2 in the reading H0 67.4, B->A). Its far-field share is 0.05 (an axis of two
  nodes only) and its second width 0 (a natural lower end).
- Newton. Companion motion factor 0.5, the lowest node, in all four readings; far-field share
  0.05; second width 0. Its noise factors (1.2 to 3) are inside the grid.
- The lower ends were not extended in this look. On the shorter grid the second look found that a
  companion motion factor down to 0.25 moves T at a share of 0.10 away from zero, by 0.83 in the
  readings A->B and by 0.03 in the readings B->A (data/dr4_ws_sens.txt; outcome of 05:26 UTC,
  item 6). A noise factor below 0.9 has not been computed in any look.

### Beside F1 (no sentence is fixed for these)

The thresholds are met in all four readings of each. S and G are in the record.

- F2, the close bin at 0.20 and the wide bins at 0.10: T -54.1062, -62.9767, -65.1917, -70.9462;
  d is 0.0000 to the four decimals in all four readings (the added nodes carry a negligible part
  of both sums there; S of this combination does change between the grids, by up to 0.04). The
  reverse, the close bin at 0.10 and the wide bins at 0.20: T -65.1070, -75.0760, -76.0833,
  -88.3781; d +0.0015, +0.0166, +0.0078, +0.0918.
- F3, the evidence averaged over the shares 0.10 and 0.20, one share for all bins: T -73.9529,
  -85.5096, -87.7434, -97.5037. Averaged over the four combinations of F1, F2 and the registered
  setting: T -54.1113, -63.3028, -65.1968, -71.2722.
- F4, the noise of the wide pairs entirely free of that of the close pairs, on the tables of F1:
  G over all nodes -33.0686, -45.1608, -47.2584, -54.2492, against -34.3973, -45.0080, -48.0174,
  -54.0738 with two nodes. The thresholds are met with G of all nodes as well.

### What it is and is not

A description of data already read, made after T was known: no letter, no cell, 32 and 8
unchanged; the record of WB5 stands. No simulated sky was drawn, so no variant has a rate of wrong
outcomes. One share was built. What this changes in the record: the limit stated in the addition
of 06:07 UTC (at shares of 0.15 and below T may lie nearer to zero than printed, because the law's
best factor sat on the end of the shorter grid) is measured at a share of 0.10, where the longer
grid moves T toward zero by 0.004 to 0.40. It is not measured at 0.15, where the law's factor sat
on the same end in two of the four readings and no table on the full grid exists; there the limit
stands as stated. It stands as well for the values at 0 and 0.05, which remain continuations of
tables on the shorter grid, not built ones. No table at another share was built in this look.

## Dated addition, 2026-12-25, 17:26 UTC: what the stored tables of the read already say (four more settings); plan

Written before the look is made. Why the line is reopened: on 2026-12-24 the author closed the line of looks at the
registered statistic, with no further look without his word. On 2026-12-25 he gave it for the computations that
readings of the draft of the revised paper ask for. This is the first of them and the cheapest: it builds no table. The
readings ask how the registered comparison changes with a scatter that follows the orbital speed and not the formal
error, with another draw of the simulated orbits, and at the scale that the 2019 paper itself derives; and how much of
the evidence is carried by the fitted scatter. The twelve tables of the registered read hold a part of each answer that
the read did not use.

### What this look is

- A description of data already read, made after T is known. It names no letter, fills no cell and moves neither 32 nor
  8. The record of WB5, its letter and its cell stand whatever the look shows; nothing registered is recomputed.
- No program of WB1 to WB5 is changed or run under its own name. A new program, calcs/dr4_wr_stored.py, imports the
  frozen programs and calcs/dr4_ws_sens.py as libraries. No table is built.
- Unlike the earlier looks, made-up skies were read with the same code before this plan was written. The sentences
  fixed below therefore come with counts of how often each would be written when it is false.

### Three facts of the registered model, read in its code, that decide what the settings mean

1. T is not a fit. It is the difference of two log sums of the likelihood over every node of the grid, with equal
   weights (frozen marg_q: the noise factor and the spread are summed per quality stratum, the other parameters over
   the strata together). "Best values" below are the nodes of the largest likelihood, printed beside each number with a
   mark where they sit on an end of their range.
2. The model already holds a scatter that follows the speed. Each simulated pair's whole scaled speed (orbit, companion
   motion and noise together) is multiplied by exp(sq g), with g a standard normal number per pair, after the
   selection and without a change of direction (calcs/stage9i_finealpha.py, the lines that form `vts`); sq, called the
   spread here, has the nodes 0, 0.1, 0.2 and 0.3 for each stratum and is summed over in the registered T. It is a
   spread of the whole speed, not of the orbital part alone, and its range ends at 0.3. At the best nodes of the
   registered setting it is 0 in the first stratum and 0.1 in the second, under both hypotheses, in all four readings.
   The additions of 2026-12-24 list "a scatter that follows the orbital speed" among what no look had touched. More
   exactly: no look had held the other scatter terms and left this one free. That is setting c.
3. A registered reading averages the tables of three of the six simulated populations (31, 202, 404: half A; 101, 303,
   505: half B), and every table stores the law at three strengths, 0, 1 and 0.8, of which the read used 0 and 1. The
   strength multiplies the law's extra force.

### What is computed, in the four readings (H0 67.4 and 73.0; tables of half B, "A->B", and of half A, "B->A")

- a. T, S and G with the table of each of the six populations alone, at both values of H0 (twelve fits), beside the
  registered readings; and with all six averaged.
- b. T, S and G with the law at strength 0.8 in the place of strength 1.
- c. T with the noise factor held while the spread stays free. The noise grid is 0.9, 1.2, 1.5, ... : 0.9 and 1.2 are
  stored nodes, 1.0 and 1.1 are not. They are taken on the straight line between the two nodes in per-bin log
  likelihood and marked as such; the error of such a line is measured where it can be (the stored node 1.2 from 0.9
  and 1.5, the node 1.5 from 1.2 and 1.8). Two settings: c1, the second width (a constant width in km/s) free; c2, the
  second width held at zero, so that beside the companions only the spread is left to take up scatter. Beside them,
  without a sentence: c3, the second width at zero with the noise factor and the spread free; T with the noise factor
  held at each of the fourteen nodes in turn; T with the spread held at each of its four nodes.
- d. The scatter parameters (noise factor and spread of each clean stratum, second width) held for BOTH hypotheses at
  the values of Newton's best node, and at those of the law's best node; the other parameters (companion shares,
  far-field share, companion motion factor) summed as registered. E is the resulting difference of log sums, the kind
  of number T is; P the same with the largest likelihood in the place of the sum.

A held setting sums over a part of the nodes of the registered sum. Its ln Z minus the registered ln Z is therefore
the logarithm of the share of the registered sum that lies on the held nodes, and is printed as the loss of log
evidence of each hypothesis. T under a held setting equals the registered T plus Newton's loss minus the law's. At
the noise factors 1.0 and 1.1, which are not stored nodes, the printed loss is the same difference formed with the
straight-line values; it is not a share of the registered sum.

### Gates (mode check; made before this plan; they return numbers already in the records)

The 24 files of the twelve tables have the SHA-256 of the list of the read (data/dr4_wb4_tables.sha256); their large
files were moved to another drive on 2026-12-25 and also agree with the list written at the move. The program reads a
table's two files from two directories: one name of a frozen module, the function that names the two files, is
replaced in memory while tables are loaded. Its arrays equal those of the path of the second look bit for bit (four
readings, four strata). It returns T, S and G of the registered read to the four printed decimals; all 108 values that
the record of the second look prints for these tables at a share of 0.20 (registered setting, shared grid, noise of the
wide pairs free by 3, 5 and all nodes, lowest noise nodes removed); the eight best nodes as text; and the four
differences of log likelihood between the best nodes of the first look (-81.0142, -85.6359, -92.1321, -100.9283).
Record: data/dr4_wr_stored_check.txt. If a gate fails in the look, nothing of a to d is printed. To be exact about what
the gates do: to compare with the records they form, in memory, the arrays that a and b use and the difference of log
likelihood between the two best nodes, which is a part of d. The mode check has done so once already on the sky. It
printed none of the numbers of a to d, and nobody has seen one.

### Made-up skies (mode mock; made before this plan; no data file of the sky is opened)

Six kinds, 100 skies each, of the registered numbers of pairs, each drawn from one half of the populations and read
with the other in the two H0 readings of its direction (a made-up sky has two readings, the look four). First kind, as
the stress skies of the registration: one draw of the close pairs' posterior, under Newton, the law, and the law at
0.8. Second kind: at the joint best node that the registered setting gave for Newton, and for the law (at strength 1
and 0.8), taken from the record of the second look. The two kinds differ in their scatter: the first has what the
close pairs alone prefer (noise factors of about 6 and 12, second width 0.1), the second what all four bins prefer
(3 and 6 under Newton, second width 0). Registered T, 5th percentile / median / 95th: Newtonian skies -36.6 / -18.6 /
-7.2 (first kind) and -80.2 / -57.3 / -39.0 (second); the law +6.2 / +20.2 / +35.1 and +30.8 / +48.1 / +64.8. The
sky's registered T (-81.1 to -100.4) lies beyond the 5th percentile of the Newtonian skies of the second kind and far
outside those of the first. Record: data/dr4_wr_stored_mock.txt. What they showed, used in the lines below:

- A noise factor held far from the true one moves T by tens to hundreds of units whatever the truth. Held at 16.5 or
  more, the median T is -84 to -267 in all six kinds, including the four in which the law holds; in the second kind,
  whose true factors are 0.9 to 6, already at 8.4 (-81 to -158). Held at 0.9 or 1.2 with the second width at zero,
  Newtonian skies of the first kind give T of +51 to +211 (5th to 95th percentile).
- A line is therefore needed before c is read. Fixed after a first run of 30 skies per kind and before the run of 100:
  c1 or c2 is read only if the smaller of the two hypotheses' losses of log evidence is at most 50 in every reading and
  at both stored nodes. In the second kind that loss is 2 to 35 (c1) and 3 to 49 (c2) and every sky is read; in the
  first kind its median is 105 to 117 (c1) and 257 to 288 (c2), and 20, 16 and 18 skies of 100 are read under c1,
  none under c2.

### What was known when this plan was written

- The registered values. T -81.0950, -85.5616, -91.9379, -100.3940; S -79.8910, -85.4398, -90.9601, -100.5623; G
  -80.3047, -86.6205, -90.6277, -101.5983.
- For a. No record prints T for one population alone (searched: the records of the read and of the three looks, the
  registration, DR4.md and the draft). The only split by population in the records is that of the two halves: T
  differs between them by 4.5 at H0 67.4 and by 8.5 at 73.0. In the made-up skies T from one population differs from T
  from the three averaged by -8.0 / +0.3 / +7.7 (5th / median / 95th, Newtonian skies of the second kind; between
  -9.5 and +9.0 in every kind).
- For b. From H0 67.4 to 73.0 the factor on a far pair's speed rises from 1.144 to 1.158 and T moves away from zero by
  10.8 and 14.8. At strength 0.8 that factor is 1.116 and 1.128. In Newtonian made-up skies of the second kind T at 0.8
  is -53.9 / -38.1 / -21.8 where T at strength 1 is -80.2 / -57.3 / -39.0.
- For c. At the best nodes of the registered setting the second width is 0 and the spread 0 and 0.1 under both
  hypotheses; the noise factor is 3 and 6 or 4.2 under Newton and 0.9 or 1.2 and 4.2 under the law. Without the node
  0.9, T is -81.6, -85.6, -92.0, -101.4; without 0.9 and 1.2, -81.2, -88.7, -91.8, -102.5. The close pairs alone ask
  for noise factors of 6 or 4.2 and 11.8 and a second width of 0.1. No fit of the records sits near a noise factor of 1
  in both strata.
- For d. The first look: the two best nodes differ by five or six nodes on the noise factor of the first stratum; the
  differences of log likelihood between them are those of the gate above.

### How it will be read (fixed now)

The thresholds of the registered rule (T at most -10, S below 0, G at most -5) are used as a description, not as a
letter. Counts in brackets are of the 100 made-up skies of a kind; "first" and "second" name the two kinds. A made-up
sky has two readings (six single-population fits) where the look has four (twelve): a sentence that needs every
reading to pass is therefore written falsely somewhat more often for the look than the counts in brackets say, and a
sentence that needs one failure somewhat more easily.

- a. If all twelve fits meet the thresholds: "each of the six stored populations, taken alone, keeps the three numbers
  of the rule beyond their thresholds at both values of H0" (written for 0 of 400 skies in which the law holds). If
  not: "not every stored population, taken alone, keeps the three numbers of the rule beyond their thresholds", with
  the fits (Newtonian skies: 41 first, 0 second). If the size of T of any single population is less than half of that
  of the registered reading of its half and H0, the sentence "the margin depends strongly on the draw of orbits" is
  added (Newtonian skies: 24 first, 0 second). In every case the smallest, largest and mean T of the six and their
  standard deviation are given for each H0.
- b. If T, S and G at strength 0.8 meet the thresholds in all four readings: "at strength 0.8 the three numbers of the
  rule stay beyond their thresholds in all four readings" (0 of 400 skies in which the law holds, 200 of them drawn
  at 0.8). If not: "at strength 0.8 the three numbers of the rule do not all stay beyond their thresholds", with the
  readings (Newtonian skies: 38 first, 0 second).
- c, for c1 and for c2 apart. If the smaller loss exceeds 50 in at least one of the eight fits (two stored nodes, four
  readings; one such fit is enough, and the sentence then speaks of that fit, not of all eight): "with the noise factor held at 0.9 and 1.2 times the
  formal errors, the spread proportional to speed free up to 0.3 and the second width [free / held at zero], both
  hypotheses lose more than 50 units of log evidence against the registered setting: within the model the pairs reject
  this description of the scatter. Made-up Newtonian skies of which the same is true gave T on either side of zero
  (data/dr4_wr_stored_mock.txt), so nothing is read from T under this setting"; T is printed and not read (of the 80
  Newtonian skies of the first kind that c1 does not read, 14 have T beyond -10 in every fit and 55 above zero in
  some). Otherwise, if T is at most -10 at 0.9 and at 1.2 in all four readings: "with the noise factor held at 0.9 and
  at 1.2 times the formal errors, the spread proportional to speed free up to 0.3 and the second width [free / held at
  zero], T stays beyond -10 in all four readings" (skies in which the law holds: c1 12 of 200 first, 0 of 200 second;
  c2 0 of 400). Otherwise: "with the noise factor held at 0.9 or 1.2 times the formal errors, the spread proportional
  to speed free up to 0.3 and the second width [free / held at zero], T does not stay beyond -10", with the fits, the
  words "in at least one of these fits T is +10 or more" or, short of that, "in at least one of these fits T is above
  zero" where they apply, and the sentence "under that description of the scatter the stored tables give no evidence
  against the law at the registered threshold. The registered result stands as registered, for the registered model;
  it is not shown to hold with the formal errors taken at face value" (Newtonian skies: c1 10 first, 0 second; c2 0
  first, 18 second, of which 6 above zero and 3 at +10 or more).
  What follows for the paper, fixed now. Only if c1 is read and stays may the paper say that the comparison holds, as
  far as the stored tables reach, with the noise factor held near one and a spread proportional to speed; it then
  gives these counts with it. If c1 is read and does not stay, the paper says so in the words above, makes no statement
  that the result is independent of the description of the scatter, and names tables built with a width proportional
  to the circular speed as the computation that is missing. A "does not stay" is not read as support for the law in
  any case: Newtonian made-up skies give it. If c1 is not read, the paper says that the stored tables cannot answer
  the question. c2 is reported beside c1 and does not change these three cases.
  Beside the sentences: every best node with its marks; the number of the 16 fits (c1 and c2, two nodes, four readings)
  in which the spread rests on 0.3, with the sentence "a fit whose spread rests at 0.3, the end of its range, has not
  found its best value: a longer range could move T either way" if there is any (0 of 600 made-up skies); and the
  values at 1.0 and 1.1 with the measured error of the line (in the made-up skies its median is 0.8 to 1.6 and its
  largest value 9.0, for the middle between nodes 0.6 apart).
- d. If E is at most -10 at Newton's values and at the law's values in all four readings: "with the scatter parameters
  held for both hypotheses at Newton's best values, and at the law's best values, T stays beyond -10 in all four
  readings: the size of T does not come from the two fits taking different scatter" (0 of 400 skies in which the law
  holds). If E at the law's values is above -10 in some reading: "with the scatter parameters held for both hypotheses
  at the law's best values T does not stay beyond -10: at that scatter the pairs do not disfavour the law at the
  registered threshold, and the registered margin rests on Newton's fit taking other scatter values than the law's"
  (Newtonian skies: 83 first, whose registered T lies near the threshold, 4 second). If E at Newton's values is above
  -10 in some reading: "with the scatter parameters held for both hypotheses at Newton's best values T does not stay
  beyond -10" (Newtonian skies: 3 first, 0 second). In Newtonian skies of the second kind E is -102.2 / -74.5 / -52.9
  at Newton's values and -68.1 / -42.3 / -17.1 at the law's, about 17 below and 15 above the registered T: holding the
  scatter at one hypothesis's best values favours that hypothesis.

### What none of this can show

- a. Printed with its sentences in every case: "six stored draws are not a fresh simulation: they are the draws the
  registered read was made with, and a new draw of orbits has not been made". A table from one population is also
  noisier than the average of three.
- b. Printed with its sentences in every case: "strength 0.8 is not the scale of the 2019 paper: far out the two give
  nearly the same speeds, at 2 kAU they do not, and no table was built at that scale". The factors on a far pair's
  speed are 1.116 and 1.128 against 1.114 and 1.126; at 2 kAU a smaller scale changes how the law depends on the
  pair's own field, while a strength only multiplies the registered law.
- c. The spread multiplies the whole observed speed, noise included, not the orbital speed; it is lognormal and ends
  at 0.3; and a fit that rests on that end has not found its best value. The values at 1.0 and 1.1 are not stored
  ones. A setting that holds the noise factor is a part of the registered sum, never a new model: it cannot show what
  a width proportional to the circular speed, added in quadrature in place of the constant width, would give. The
  made-up skies are of two kinds only, both drawn from the registered model. A sky whose scatter the model does not
  contain is covered by neither; against the registration's own mock skies, which are of the first kind, the sky read
  LIKE NEITHER hypothesis (plan of the first look, above).
- d. The split is made at two nodes, the best ones of the two fits. It is not a decomposition of T into a part of the
  scatter and a part of the law, which the sums over the grid do not have.
- All of it: the share of very eccentric orbits stays at 0.20, the eccentricity law and the companion model are the
  registered ones, and the fit of the wide pairs (k of 500) is not recomputed.

### Program and run

The program is committed with its hash and with the records of its check and of the made-up skies before its run. Its
mode look writes a marker before it opens the data file, refuses to start if the marker or its record exists, repeats
the gates and writes its record as it goes (data/dr4_wr_stored_look.txt). It is run once. If it stops at a gate, it is
not restarted without a dated note here.

SHA-256 of calcs/dr4_wr_stored.py as committed with this plan: 3ec138bdd64c9126221f100f226987ae2423fc00d1e1dd907b5a4a55c150ae7c. It was read once against this plan, before the commit, by a reader who had not written it; the reading asked for no change of the program and for four clarifications of this text, which are in it.

## Dated addition, 2026-12-25, 17:40 UTC: what the stored tables of the read already say; outcome

One run, 2026-12-25 17:26 to 17:30 UTC (data/dr4_wr_stored_look.txt; plan and program of 032ce6a); the gates pass.
Readings: H0 67.4 A->B, B->A; 73.0 A->B, B->A. Brackets: made-up skies for which the plan says the sentence would be
false (two readings each; the look has four).

A correction to the plan above, found when this outcome was written: its remark on two and four readings is reversed
in its first half. A sentence that needs every reading to pass, and the five sentences written below are of that kind,
is written falsely less often with four readings than with two, not more often; the opposite sentences, which need
one failure, are written more easily, as the plan says.

**a.** "each of the six stored populations, taken alone, keeps the three numbers of the rule beyond their thresholds
at both values of H0" (0 of 400 skies in which the law holds). T, populations 31, 202, 404, 101, 303, 505; smallest,
largest, mean, standard deviation; six averaged:

    67.4   -76.6051 -108.9289  -77.7169  -80.0617  -78.4613  -84.1483    -108.9289  -76.6051  -84.3204  12.3386    -83.6809
    73.0   -92.1103 -114.9448  -99.1191  -82.5258  -96.9950  -94.0971    -114.9448  -82.5258  -96.6320  10.6540    -95.4398

Not foreseen: population 202 lies 23.4 and 14.6 below its half's reading, and population 101 at 73.0 lies 9.4 above
its half's. In made-up skies a single population differs from its half's reading by -9.5 to +9.0 (5th to 95th
percentile, widest kind) and by -18.4 to +20.2 at the extremes of 3,600 values: 23.4 lies outside both, 14.6 and 9.4
outside the first only.

**b.** "at strength 0.8 the three numbers of the rule stay beyond their thresholds in all four readings" (0 of 400).

    T   -57.2873  -63.9305  -68.0512  -73.6718
    S   -56.4673  -63.3616  -67.4116  -73.3461
    G   -57.0373  -64.7858  -67.1115  -74.6263

**c1.** "the smaller of the two hypotheses' losses of log evidence against the registered setting, largest over the
readings and the nodes 0.9 and 1.2: 10.26 (line 50)"; "with the noise factor held at 0.9 and at 1.2 times the formal
errors, the spread proportional to speed free up to 0.3 and the second width free, T stays beyond -10 in all four
readings" (law skies: 12 of 200 first kind, 0 of 200 second). **c2.** The same with 10.87 and "the second width held
at zero" (0 of 400). T, c1 then c2:

    0.9   -78.4081  -86.1664  -92.4900  -99.4570    -66.7126  -66.6561  -80.8110  -79.9468
    1.0   -79.38    -85.79    -92.92    -99.06      -67.57    -68.15    -81.13    -81.42
    1.1   -80.34    -85.35    -93.07    -98.66      -68.42    -69.58    -81.16    -82.88
    1.2   -81.2979  -84.8415  -92.9808  -98.2457    -69.2490  -70.9393  -80.9356  -84.3435

Losses at 0.9 and 1.2: c1 Newton 6.50 to 10.26, law 4.49 to 10.87; c2 Newton 18.55 to 29.77, law 4.49 to 10.87. 1.0
and 1.1 are not stored nodes; error of the line, where measured, at most 1.8658. "the spread rests on 0.3 at a best
node in 0 of the 16 fits that carry the two sentences".

**d.** "with the scatter parameters held for both hypotheses at Newton's best values, and at the law's best values, T
stays beyond -10 in all four readings: the size of T does not come from the two fits taking different scatter" (0 of
400). E at Newton's values, the law's, each its own:

    -97.2219   -96.1957  -111.9675  -111.1363
    -75.7173   -77.0672   -86.8354   -89.1669
    -81.0410   -85.6493   -92.1591  -100.9417

Reliable in one direction only, by the plan's counts: the opposite sentences are also written for Newtonian made-up
skies (a 41, b 38, c1 10, d 83 of 100 first kind; c2 18, d 4 second).

Printed in every case: "six stored draws are not a fresh simulation: they are the draws the registered read was made
with, and a new draw of orbits has not been made"; "strength 0.8 is not the scale of the 2019 paper: far out the two
give nearly the same speeds, at 2 kAU they do not, and no table was built at that scale".

Best nodes on an end of their range (starred): lower ends only. Every fit: wide companion share 0.10 below the close
one, lowest of three values; far-field share 0.05 (two nodes); first-stratum spread 0 (natural). Second width 0
(natural) where free, except Newton in c1 and populations 31, 202, 303. Companion motion factor 0.5: Newton except
population 31; the law in b at 67.4, in population 303 at 67.4 and twelve fits of c. Noise factor 0.9, first stratum: the law
in three readings each of the registered setting and c3, two of b, five single populations; Newton in populations
202, 303.

Beside, no sentence. c3: T -79.8696, -85.4784, -90.7126, -100.3108. Noise factor held at each node: T -78.41 to
-103.97 up to 3, then -230 to -296 from 11.8; from 16.5 (in the second kind from 8.4) made-up skies in which the law holds are strongly
negative too, so it is not read.
Spread held: T -74.21 to -107.08; nodes 0.2 and 0.3 cost 60 to 73 and 275 to 282.

Not shown: a fresh draw of orbits; the 2019 scale; a width proportional to the circular speed (a held setting is part
of the registered sum; the spread multiplies the whole observed speed, to 0.3); a split of T into scatter and law;
scatter the model lacks.

For the paper, the plan's words: "Only if c1 is read and stays may the paper say that the comparison holds, as far as
the stored tables reach, with the noise factor held near one and a spread proportional to speed; it then gives these
counts with it." That case occurred; c2 does not change it.

Data already read: no letter, no cell, 32 and 8 unchanged. "None of these is a letter. The record of WB5, its letter
and its cell stand as registered."

## Dated addition, 2026-12-29, 12:10 UTC: tables built at shares of 0.05, 0 and 0.15 on the read's grid; plan

Why this look. The addition of 2026-12-24, 06:07 UTC, stated a limit for shares of 0.15 and below:
on the shorter grid the law's best companion motion factor sat on an end of its axis, so the law's
evidence may be understated and T may lie nearer zero than printed. The counts, from the records:
at 0.15 the factor is 1.4, the upper end, in two of the four readings (0.7 in the other two); at
0.05, by continuation, 1.4 in three of four (1.0 in one); at 0, by continuation, it is 0.5, the
LOWER end, in all four, and the full grid has the same lower end. The outcome of 18:29 UTC measured
the limit at 0.10 only; at 0.15, 0.05 and 0 it stands. At 0.05 and 0 the values, which are also in
the table of the paper draft, rest on continued tables and not on built ones.

The author's word for this look was given on 2026-12-29. The 36 tables (three shares, two H0, six
populations) were built BEFORE this plan, unlike on 12-24, on the author's word of the night of 26
to 27 December (queue: 12-26 23:49 to 12-27 21:03 UTC; LOG.md). A build uses stand-in data and
reads no measured velocity. The builder's gates pass (data/dr4_wt_build_smoke.txt: difference 0 on
8 cells at 0.10 and 4 at 0.15), and so do the checks of all 36 (data/dr4_wt_build_check_w05.txt,
_w00.txt, _w15.txt): each bin sums to 1 within 6.7e-16, every entry is finite, and the twelve at
0.15 equal the stored tables on the shared cells (difference 0). At 0.05 and 0 no stored table
exists. The names, sizes and SHA-256 of the files of the 36 tables are published with this plan
(data/dr4_wt_build_hashes.txt, copied by calcs/dr4_wt_hashes.py from the lists the builder wrote
beside the tables; no table opened); the run prints the 72 it reads, to be compared. Nothing of
the statistic has been computed on any of the 36.

### What is read, and what was known when this was written

T, S and G on these tables, once, as calcs/dr4_ws_full.py did at 0.10. Known, on the shorter grid:
T for H0 67.4 A->B, B->A; 73.0 A->B, B->A. (c) = continued, form 1 (form 2 is within 5.7 of it).

    one share    0.15 -53.6 -67.2 -66.6 -75.6
                 0.05 (c) -36.6 -40.9 -51.5 -49.3    form 2  -37.4 -42.1 -52.7 -50.1
                 0    (c) -56.6 -57.2 -71.6 -70.3    form 2  -59.6 -62.1 -77.3 -73.1
    close/wide   0.15/0.10 -39.7 -51.0 -53.5 -60.9     0.10/0.15 -43.0 -54.9 -56.1 -65.4
                 0.15/0.20 -75.4 -81.0 -86.0 -94.8     0.20/0.15 -63.9 -73.3 -74.2 -82.7
                 0.10/0.05 (c) -33.7 -41.0 -48.4 -49.9    0.10/0 (c) -48.4 -50.8 -61.9 -60.0
                 0.15/0.05 (c) -36.5 -44.6 -51.2 -54.0    0.15/0 (c) -50.8 -53.0 -64.2 -63.0
                 0.20/0.05 (c) -50.3 -59.2 -65.6 -68.8    0.20/0 (c) -60.0 -62.3 -77.1 -72.2
    by bin (c)   .10 .10 0 0 -39.1 -50.0 -55.0 -60.6    .10 .10 .05 0 -35.4 -46.4 -50.5 -56.9

The list is not complete. Also in the outcomes of 05:26 and 06:01 UTC, and not repeated here:
form 2 of the lines close/wide and by bin; the pairs with a share of 0.25; the averages of the
evidence over the stored and over the continued shares (-53.6, -67.2, -66.6, -75.6, the same as
0.15 alone); and the log evidence by share (on the shorter grid both hypotheses prefer 0.15; 0.20
lies 10 to 38 lower, 0.05 by continuation 163 to 190 lower, 0 by continuation 396 to 414 lower).
So E4 below is nearly known: it should lie near E1 at 0.15. Two of the twenty lines of E2
(0.10/0.20 and 0.20/0.10) are already in data/dr4_ws_full.txt. Known about d: +0.004 to +0.40 at a
share of 0.10 (18:29 UTC) and 0.0000 at 0.20 (05:26 UTC).

"Stay beyond their thresholds" is thus the likely outcome by a wide margin, and "not what carried
the numbers" is the likely one for the grid end: 0.15 lies between two shares where d is small,
and at 0 the law's factor sat on the lower end, which both grids share. Not known: the size of d
at 0.15 and 0.05, the errors of the continuation at 0.05 and 0, and the best nodes on the full
grid.

### Gates (mode gates; made before this plan; data/dr4_wt_read_gates.txt, RESULT: PASS)

Only tables read earlier were opened. g1: the registered T, S, G to four decimals. g2: the
tables at 0.10 cut to the shorter grid return the outcome of 05:26 UTC (difference 0 from recomputed
values). g3: the paths of E1, E2, E4, E5 return data/dr4_ws_full.txt line by line. g4: the stored
tables at 0.15 and g5: the continued values return the recorded ones. g6: g3 with tables of another
share does not pass (difference 47.5). Added: g7, the path of E3 returns the recorded
bin-by-bin values; g8, names, refusals, made-up numbers; g9, the whole chain on tables already
read. Two earlier runs of the gates ended in FAIL by faults in the test code of g8 (a wrong call;
a list compared with a longer one); no pass line of g1 to g6 was changed. No gate runs the mode
run as a whole: its parts are covered by the gates, the whole only by a reading of the code.

### Variants (mode run, once; each in the four readings)
- E1, the ones that are read: one share for all bins, full grid, at 0.15, 0.05 and 0. Beside each:
  the same tables cut to the shorter grid ("short") and d = T(full) - T(short). At 0.15 short must
  equal the stored tables to 1e-6 in T, S, G and both log evidences. At 0.05 and 0: c1 and c2 =
  T(short, built) - T(continued), forms 1 and 2, and the same for S and G.
- E2: the close bin at one share, the wide bins at another, all twenty ordered pairs of 0, 0.05,
  0.10, 0.15, 0.20; and the T nearest to zero over E1, E2, E3 and the values at 0.10 and 0.20.
- E3: bin by bin from the close bin outward: 0.10, 0.10, 0, 0 and 0.10, 0.10, 0.05, 0.
- E4: the evidence averaged flat over the five shares; the log evidence by share. E5: for E1, G with
  the noise of the wide pairs entirely free of that of the close pairs.

### How it will be read (fixed now)

Thresholds as before: T at most -10, S below 0, G at most -5, in all four readings.
1. For each share s of 0.15, 0.05, 0: E1 beyond the thresholds in all four readings: "with tables
   built on the grid of the read, the three numbers of the rule stay beyond their thresholds at a
   share of s". Otherwise: "with tables built on the grid of the read, the three numbers of the
   rule do not all stay beyond their thresholds at a share of s", with the readings and values.
2. The grid end, for each share s of 0.15, 0.05, 0: if d is at most 5 in size in all four
   readings: "the end of the shorter grid at 1.4 is not what carried the numbers at a share of
   s". Otherwise: "the end of the shorter grid moved T by up to [the largest size of d] at a
   share of s", with the sign in each reading (toward zero or away from it).
3. The continuation, for each share s of 0.05 and 0 and each form: if c is at most the error
   stated for that form (2.2 for form 1 and 3.0 for form 2 at 0.05; 8.0 for both at 0) in size in
   all four readings: "the continued tables gave T within their stated error at a share of s
   (form f)". Otherwise: "the continued tables were off by up to [the largest size of c] at a
   share of s (form f), more than their stated error of [it]", with the sign in each reading.
4. If a best node of either hypothesis sits on an end of the full grid in E1, the axis and the
   value are stated beside the sentences.
5. E2 to E5 are printed and compared with the same thresholds; no further sentence is fixed for
   them. The log evidence by share is printed and is NOT read as a measurement of the share.

Beside the sentences. The lines 2.2, 3.0 and 8.0 are the recorded 2.2304, 3.0304 and 7.9556 to
one decimal, and the rounded values are the lines: a c of 2.21 counts as more than the stated
error. The stated errors were the largest over T, S and G; sentence 3 tests T, and c for S and G
is printed and reported beside it, whatever it is. Every line of E2 to E5 that misses a threshold
is named in the outcome.

If the identity at 0.15 fails (a difference above 1e-6 in T, S, G or either log evidence), the
failure is reported with its size and no sentence is read at 0.15, 0.05 or 0, although the program
prints them: the tables at 0.05 and 0 come by the same path and have no such test. The numbers
stay in the record; nothing is repeated without the author's word.

### What it is and is not

A description of data already read, after T is known: no letter, no cell, 32 and 8 unchanged, the
record of WB5 stands. No simulated sky, so no rate of wrong outcomes. The full grid is longer on
three axes at once, so d is not the factor's end alone. Not touched: a noise factor below 0.9,
another form of the eccentricity law, another model of the companions, a scatter that follows the
orbital speed. The paper draft is not edited by this look.

### Program and run

calcs/dr4_wt_read.py, SHA-256 b455f64bcbb972993142121c2f6bf11472f5962f18c4ba5178e79c3bec80b63b.
Its run refuses in each of these cases: the gates' record does not end in PASS or does not name
this program, and the nine programs it lists beside it, by their present SHA-256; a record of the
check of the build is not PASS; data/dr4_wt_read_plan_public.txt (written after this plan is
pushed) is absent; its record data/dr4_wt_read.txt exists.

A stopped run. The line VALUES COMPUTED ON THE NEW TABLES FOLLOW in the record decides. If the
record stops before it, no value of the new tables was printed: the record is renamed by hand to
data/dr4_wt_read_stopped_[UTC time].txt, its content unchanged, it is published and reported, and
run is started again with the same program (same SHA-256). If it stopped at a failed check, or if
the program would have to change, nothing is started again before the cause is in a dated addition
and, for a changed program, the gates are made again. If the line is there, the record keeps its
name, no sentence is read from an incomplete record (one without END OF THE RECORD), and nothing
is repeated without the author's word.

## Dated addition, 2026-12-29, 12:34 UTC: outcome of the look on tables built at shares of 0.05, 0 and 0.15

The identity on which the reading depends holds: the new tables at 0.15, cut to the shorter grid,
equal the stored ones in T, S, G and both log evidences (largest difference 0.00e+00, line 1e-06).
The record has its marker line and ends with END OF THE RECORD, so the sentences may be read.

What was done, in order. The plan is the addition of 12:10 UTC above, committed at 12:11:06 UTC
(9e998e2) and pushed before the run; the note that it was public is of 12:11:17
(data/dr4_wt_read_plan_public.txt). The run was made once, 12:11:28 to 12:22:06 UTC, with the
program named in the plan; record data/dr4_wt_read.txt (SHA-256 5c9a1581af60...), committed as
written (14e01e3). The nine gates made before the plan pass (data/dr4_wt_read_gates.txt), g1 and g2
again inside the run. The 72 table files read equal the published list in name, size and SHA-256
(data/dr4_wt_build_hashes.txt).

Order of the four readings throughout: H0 67.4 A->B, B->A; H0 73.0 A->B, B->A (674 and 730 in the
record). Negative favours Newton. Thresholds as before: T at most -10, S below 0, G at most -5.

### E1, the ones that are read: one share in all bins, on the full grid

    share  reading         T          S          G (two)    d         T short    c1        c2
    0.15   67.4, A->B   -53.6280   -53.8389   -54.1012   +0.0028
           67.4, B->A   -67.1763   -67.7473   -66.9349   +0.0019
           73.0, A->B   -66.5482   -66.9166   -67.0013   +0.0047
           73.0, B->A   -75.6050   -76.6474   -75.7371   +0.0006
    0.05   67.4, A->B   -36.7592   -37.2373   -38.7520   +0.0043   -36.7635   -0.1305   +0.6787
           67.4, B->A   -43.6451   -44.3388   -44.6340   +0.1242   -43.7694   -2.8908   -1.7146
           73.0, A->B   -50.7744   -51.0518   -52.3307   +0.0145   -50.7889   +0.6832   +1.8736
           73.0, B->A   -52.1863   -53.5503   -53.3846   +0.5035   -52.6898   -3.3960   -2.5755
    0      67.4, A->B   -60.4317   -58.8667   -71.9668   +0.0318   -60.4635   -3.8501   -0.8649
           67.4, B->A   -66.4012   -65.5907   -72.4670   +0.0112   -66.4124   -9.1668   -4.2650
           73.0, A->B   -72.7599   -71.3494   -84.4077   +0.0064   -72.7663   -1.1935   +4.5482
           73.0, B->A   -78.7291   -78.0541   -87.3855   +0.0129   -78.7420   -8.4495   -5.6416

d is T on the full grid minus T short, the T of the same tables cut to the shorter grid. c1 and c2
are T short minus the continued T of 2026-12-24, forms 1 and 2. Negative: the built T is farther
from zero than the continued one; positive: nearer.

The sentences fixed in the plan, as the record prints them:

1. "with tables built on the grid of the read, the three numbers of the rule stay beyond their
   thresholds at a share of 0.15"; "with tables built on the grid of the read, the three numbers of
   the rule stay beyond their thresholds at a share of 0.05"; "with tables built on the grid of the
   read, the three numbers of the rule stay beyond their thresholds at a share of 0" (the table
   above). The plan had named this the likely outcome by a wide margin.
2. "the end of the shorter grid at 1.4 is not what carried the numbers at a share of 0.15"; "the end
   of the shorter grid at 1.4 is not what carried the numbers at a share of 0.05"; "the end of the
   shorter grid at 1.4 is not what carried the numbers at a share of 0". The largest d is 0.0047,
   0.5035 and 0.0318 in size, against the line of 5; all twelve are toward zero. At a share of 0
   this sentence is about an end that the law's best factor did not touch: it sat at 0.5, the lower
   end, which both grids share. The sentence says nothing about that end.
3. Form 1: "the continued tables were off by up to 3.3960 at a share of 0.05 (form 1), more than
   their stated error of 2.2: H0 674 A->B -0.1305; H0 674 B->A -2.8908; H0 730 A->B +0.6832; H0 730
   B->A -3.3960"; "the continued tables were off by up to 9.1668 at a share of 0 (form 1), more than
   their stated error of 8.0: H0 674 A->B -3.8501; H0 674 B->A -9.1668; H0 730 A->B -1.1935; H0 730
   B->A -8.4495". Form 2: "the continued tables gave T within their stated error at a share of 0.05
   (form 2)" (largest 2.5755, line 3.0); "the continued tables gave T within their stated error at a
   share of 0 (form 2)" (largest 5.6416, line 8.0). These two hold for one share in all bins, which
   is what the plan fixed; they do not say that form 2 was within its error everywhere (see "Beside
   E1").

What d and c contain. The full grid is longer on three axes at once, so d is not the factor's end
alone. At 0.15 Newton's log evidence is the same on both grids to four decimals; at 0.05 it gains up
to 0.0001 and at 0 up to 0.0521, against up to 0.5036 and 0.0649 for the law. Between the grids G at
a share of 0 moves away from zero by 0.3803 and 0.4649 in the readings A->B.

c is taken on the shorter grid alone. Form 1 at 0.05: the built T is farther from zero in three
readings and nearer by 0.6832 in H0 73.0, A->B; at 0 it is farther in all four. Form 1 is beyond its
line in both readings B->A at each share, with the built value farther from zero. c for S and G,
which the plan asks for beside sentence 3:

    c, S and G      67.4 A->B   67.4 B->A   73.0 A->B   73.0 B->A
    0.05 form 1 S    -0.0174     -3.0424     +1.1166     -3.2419
                G    -0.1437     -2.5125     +0.4707     -3.1205
         form 2 S    +0.7396     -1.9702     +2.2078     -2.5932
                G    +0.8762     -1.4864     +2.0305     -2.4958
    0    form 1 S    -4.1317     -8.5488     -0.8268     -7.3448
                G    -5.6652    -11.0815     -3.1190     -7.5681
         form 2 S    -1.1882     -4.1057     +4.8507     -5.3742
                G    -2.2326     -6.6268     +3.0961     -4.2350

S and G of form 1 are beyond the lines of sentence 3 too, at both shares; those of form 2 are not.
The stated errors, measured at 0.10 and 0.15, were given as no bounds at 0.05 and 0. They were used
there as the errors of the reading all the same, and for form 1 they were too small.

### Best nodes of E1 on an end of the full grid

- Companion motion factor. The law: 1.4, 0.7, 1.4, 0.7 at 0.15 and 1, 1.4, 1.4, 1.4 at 0.05, inside
  the full grid; at 0 it is 0.5, the lowest node, in all four. Newton: 0.5 in all four at 0.15 and
  in the readings B->A at 0.05.
- Noise factor 0.9, the lowest node, in one stratum. The law: all four readings at 0.15, three at
  0.05 (not H0 67.4, B->A), one at 0 (H0 67.4, A->B). Newton: A->B at 0.05, B->A at 0.
- Wide minus close companion fraction at -0.10, the end: Newton in all four and the law in B->A at
  0.15; the law in all four at 0, where its wide fraction is 0 (a natural end).
- Far-field share 0.05 (two nodes only) everywhere. Second width 0, a natural end, everywhere but
  for Newton in B->A at 0; spread 0, also natural, in Q1 for both hypotheses in B->A at 0.15.

### Beside E1 (no sentence is fixed for these)

- No line of E2 to E5 misses a threshold in any reading.
- E2, twenty pairs of shares: T from -34.2107 to -94.7810. E3, shares 0.10, 0.10, 0, 0: T -43.3397,
  -51.3331, -55.6286, -62.8596; shares 0.10, 0.10, 0.05, 0: -37.7902, -46.3963, -51.6726, -56.3992.
  In the last reading the law's best factor is 2, beyond the shorter grid, with the wide bins at 0
  and the close bin at 0.05, 0.10 or 0.15, in the first line of E3, and in E5 at 0.05; no d is
  printed for these.
- E2 and E3 against the continued values of 06:01 UTC, T built minus T continued. No sentence is
  fixed for these. The built values are on the full grid and the continued ones on the shorter, so
  the differences contain d, which was not computed for these lines. Form 1, close bin at 0.10,
  0.15, 0.20 with the wide bins at 0: up to -9.4451, -9.9298, -10.2013, more than the 8.0 stated;
  close bin at 0.20 with the wide bins at 0.05: up to -2.3018, more than 2.2. Form 2, close bin at
  0.15 with the wide bins at 0: up to -8.0120, more than 8.0. All five are in the reading H0 73.0,
  B->A, and in each the built T is farther from zero. The largest miss of the whole look in T is
  here, -10.2013, not in E1. In T the other lines are within the stated errors (E3: at most 4.2723,
  against 8.0).
- T nearest to zero over 27 lines: -34.2107, -42.8987, -48.1217, -51.8728; the third is one share of
  0.10, the others the close bin at 0.10 with the wide bins at 0.05. The outcome of 06:01 UTC had
  -33.7, -40.9, -48.4, -49.3 over its 22 lines, which held no line of one share of 0.10. The line
  behind its -33.7 and -48.4 is the same two-share line; in the third reading it went from -48.4216
  to -48.4820.
- E4, the average over five shares: T equals that at 0.15 to 0.0001. The log evidence is largest at
  0.15 under both hypotheses. Newton lies lower by 408.0 to 412.2 at 0, 183.1 to 188.4 at 0.05, 49.9
  to 54.8 at 0.10 and 10.3 to 10.7 at 0.20; the law by 411.4 to 415.3, 164.8 to 167.4, 30.6 to 32.7
  and 29.1 to 37.7. The outcome of 06:01 UTC gave 163 to 190 lower at 0.05 and 396 to 414 lower at 0
  for the continued tables; the built ones give 164.8 to 188.4 and 408.0 to 415.3. This is not read
  as a measurement of the share.
- E5, G with the noise of the wide pairs free: at 0.15 -52.6618, -66.5391, -65.9986, -75.1581; at
  0.05 -34.4014, -43.3985, -49.6008, -51.8959; at 0 -47.1411, -55.8084, -59.7187, -68.5601, there
  nearer to zero than G with two nodes by 16.7 to 24.8, the largest effect of the freed noise in any
  look so far (at most 11.7 before, at a share of 0.25). At 0 the law's best factor is again 0.5 in
  all four readings, and Newton's in the readings B->A.

T by share, all on built tables of the full grid (0.10 from data/dr4_ws_full.txt, 0.20 registered):

    share              0        0.05       0.10       0.15        0.20
    67.4, A->B     -60.4317   -36.7592   -34.3168   -53.6280    -81.0950
    67.4, B->A     -66.4012   -43.6451   -44.4027   -67.1763    -85.5616
    73.0, A->B     -72.7599   -50.7744   -48.1217   -66.5482    -91.9379
    73.0, B->A     -78.7291   -52.1863   -53.4704   -75.6050   -100.3940

### What it is and is not

A description of data already read, after T was known: no letter, no cell, 32 and 8 unchanged; the
record of WB5 stands. No simulated sky, so no rate of wrong outcomes.

What it changes: the limit of 2026-12-24, 06:07 UTC (T may lie nearer to zero than printed at shares
of 0.15 and below, for the upper end of the shorter grid) is now measured at 0.15, 0.05 and 0 as
well as at 0.10, and the values at 0.05 and 0 now rest on built tables.

What this changes in the outcome of 2026-12-24, 06:01 UTC. (a) Its errors for form 1, 2.2 at a share
of 0.05 and 8.0 where a share of 0 enters, were too small; for form 2 the 8.0 was too small in one
two-share line. The readings "beyond the thresholds", with the error of the form, rested on them.
Their result does not change: the largest differences found here (T 10.2, S 10.2, G 11.1), put in
the place of the stated errors, leave every line of that outcome beyond the thresholds, and the
built tables give the same directly for every line of it that was built (E1, E2, E3; its average
over six shares was not). (b) Its values at 0.05 and 0 are replaced by those above. (c) Its T
nearest to zero is replaced by the values above. (d) Its item 4 named cells set to the floor by the
continuation among the reasons not to read the log evidence. They are not why it is low at 0.05 and
0: on built tables it lies as low.

What stands, and matters most at a share of 0: the lower end of the companion motion factor, 0.5.
The law's best factor sits on it there in all four readings, Newton's in none. The law's evidence at
a share of 0 may therefore be understated and T may lie nearer to zero than printed; by how much is
not known. The factor was extended down to 0.25 only at shares of 0.10 to 0.25, on the shorter grid
(outcome of 2026-12-24, 05:26 UTC, item 6), never at 0.05 or 0.

What stands besides: a noise factor below 0.9; another form of the eccentricity law; another model
of the companions; a scatter that follows the orbital speed; the rate of wrong outcomes at any
setting other than the registered one. The share of 0.25, and every pair of shares with 0.25, is
still on the shorter grid only (at one share of 0.25 the law's best factor is 0.7, inside that
grid).

Numbers of this addition that the record does not print as such (the differences from the continued
values in the lines with two shares, c for S and G, the comparisons with the earlier outcomes) are
computed from the records, with no table opened, by calcs/dr4_wt_read_numbers.py (output
data/dr4_wt_read_numbers.txt).
