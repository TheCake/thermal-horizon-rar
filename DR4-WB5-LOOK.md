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
