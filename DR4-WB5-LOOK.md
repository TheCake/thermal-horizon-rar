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
