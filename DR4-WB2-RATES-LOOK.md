# A look at the mock skies of test WB2 after its stop: the plan

Written 2026-12-21, before the look is made. Test WB2 (PREREG-DR4-WB2.md, registration 1bb1655) stopped on 2026-12-20 at its second
gate, the error rates (commit 309ebf3): of 200 mock skies per registered truth the edge rule stopped 82 (Newton), 70 (the law at
amplitude 1) and 71 (at 0.8), so 118, 130 and 129 were read against a line of at least 160. The stops came from the high end of the
companion scale (node 1.4; 68, 59 and 54 skies) and from the highest second width (0.2 km/s; 22, 22 and 27 skies). Where a sky was
read, the wrong word came in 2, 0 and 1 skies (line: at most 2) and no wrong letter in any sky. The registration is ended and nothing
of it is rerun.

## What this look is

- A description of mock skies and of the 27,379 close pairs (projected separation 0.2 to 2 kAU) whose DR4 motions were read by pull B1
  of test WB1. It names no letter, fills no cell and moves neither 35 nor 8 (DR4.md, sections 9A, 9C and 9D).
- The 11,348 kept wide pairs (2 to 50 kAU) are not touched. No DR4 motion of theirs has been fetched (pull B2 never ran). Every program
  of the look that reads real motions selects the close bin by the manifest before it reads one, and checks that it holds no pair of
  another bin.
- No file of test WB2 is changed. The programs of the look are new files; they may import the programs of WB2 and read their outputs.
- Purpose: to find why a third of the mock skies left the grid, and whether a longer grid would hold them. A successor test on the
  unread wide pairs needs its own registration and a dated amendment of DR4.md before any gate of it is run.

## Questions

1. Which mock skies stopped? From the stored parts of the error rates, for each of the fifteen truths: the stops by clause against the
   node of the companion scale and of the second width that the sky was drawn with; the share on the end node for stopped and for
   read skies; the words and letters of the read skies by the same split. This says whether the stops are the skies drawn at the end
   of a grid (the real close pairs put 0.43 to 0.49 of their posterior on the node 1.4, PREREG-DR4-WB2.md, section 8) or come from
   everywhere.
2. Do the stopped skies differ from the read ones in what they would have said? The statistic T and the word of a stopped sky, where
   the stored parts hold them, beside those of the read skies of the same truth. If the stored parts do not hold them, that is said
   and nothing is recomputed.
3. Where do the real close pairs put the companion scale when its grid goes on? The close-pair step of WB2, with nothing changed but
   the grid of the companion scale, continued by the same ratio above its end: 0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0. Printed:
   the marginal posterior of every axis per reading and half, the clauses of the edge rule as the registered step would read them, and
   the close-bin goodness of fit. At its identity point (the grid ending at 1.4) the program must return the posterior of the
   registered close-pair step (data/dr4_wb2_decide_b1_all.txt) before the longer grid is run.
4. The same with a node added to the second width between its two highest (0, 0.045, 0.10, 0.15, 0.20), the companion scale on the
   longer grid: whether the share on 0.20 falls.
5. A companion scale above 1.4: what it means in the model of the test (which velocities it adds, in which cells), and what else in
   the close pairs could be absorbed by it (noise that is not a multiple of the formal errors, hierarchical systems, chance pairs).
   A reading of the model's code and of the residuals of question 3, per stratum.

## What it cannot say

It reads no wide pair, so it says nothing about the law. Mock skies drawn from the close-pair posterior of WB2 were drawn on the grid
ending at 1.4: they do not say how many skies a longer grid would stop. That number needs new mock skies, which belong to a
successor's own gate and not to this look.

## Files

Programs calcs/dr4_wb2_look_rates.py (questions 1 and 2) and calcs/dr4_wb2_look_fit.py (questions 3 to 5); outputs
data/dr4_wb2_look_rates.txt and data/dr4_wb2_look_fit*.txt. Published with their results, whatever they are.
