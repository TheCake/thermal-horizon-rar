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
