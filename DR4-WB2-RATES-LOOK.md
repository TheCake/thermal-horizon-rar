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

## Dated addition 1 (2026-12-21, before any program of questions 3 to 5 is run)

Read in the code before a run: the companion scale and the second width are axes of the model tables of the test (six and four
nodes; calcs/dr4_wb2_decide.py, the table loader; calcs/stage9i_finealpha.py, the fill loop). A longer grid is therefore not a matter
of the fit alone: tables have to be built for the new nodes. Questions 3 and 4 change as follows; questions 1, 2 and 5 stand.

- Question 3 is answered on a part of the registered close-pair step: the eccentricity weight held at 0.20 (the registered step puts
  its joint best node at weight 0.20 and at companion scale 1.4 in all twelve of its printed cases, data/dr4_wb2_decide_b1_all.txt)
  and H0 = 67.4 only. For the six populations of that part, tables are built for the companion-scale nodes 1.4, 2.0, 2.8 and 4.0 by
  the builder of the test with nothing changed but the list of nodes, under new names (no stored table is written to).
- Two checks, with their marks fixed here. (a) The new tables' slice at 1.4 equals the stored tables' slice at 1.4: largest absolute
  difference of the log-probabilities at most 1e-9. (b) On the registered six nodes, with the weight held at 0.20 and H0 = 67.4, the
  program of the look returns the marginal posteriors of the registered step for that H0 to 0.005 absolute (the registered step sums
  over the weight; the mark allows for what the other weights hold). If a check fails, it is reported as failed and the longer grid
  is read only as far as the failure allows, which is said beside it.
- Then the posterior on the nine nodes 0.25 to 4.0, per half: the marginal of every axis, the share on each end node, and the joint
  best node.
- Question 4 (a node 0.15 in the second width) is not answered now: it needs tables of its own and is left for a successor's design.

Cost, stated before the build: one table is built alone first to measure the time; the six follow only if that one takes less than
90 minutes.

## Dated addition 2 (2026-12-21, after question 3 was read and before any program of question 6 is written or run)

Question 3 is answered (data/dr4_wb2_look_fit_long.txt): on the nine nodes the new end node 4.0 holds 0.014 to 0.031 of the
companion scale's marginal, where the end node 1.4 of the six held 0.38 to 0.49. One question follows from that answer and is fixed
here first.

6. Would the mock skies of the error rates have stopped on the longer grid? Only the close-pair step of mock skies is run: the wide
   bins of a mock sky are neither drawn nor read, no reference sky is drawn, no word and no letter is computed. No real pair is read
   beyond what the look already holds. Three arms, each of 200 mock skies per registered truth (Newton, the law at 1, the law at 0.8),
   with the seeds of the gate:
   - Arm A, the control. The registered configuration in full: six nodes, the four weights, the stored tables, the registered
     close-pair result as the source of the truths. Mark, fixed here: for every one of the 600 mock skies the program returns the
     status (read or stop) and the stop clauses that the gate's part records hold, 600 of 600.
   - Arm B, the bridge. Six nodes, the weight held at 0.20, H0 as the gate's; truths drawn from the look's six-node posterior, mock
     close pairs from the stored tables of weight 0.20. The clause of the weight axis is not read (the axis has one node). Mark,
     fixed here: the share of stopped skies, pooled over the 600, within 0.08 of arm A's share counted without the weight clause
     (three standard errors of the difference of two samples of 600).
   - Arm C, the answer. Nine nodes (0.25 to 4.0), the weight held at 0.20, H0 as the gate's; truths drawn from the look's nine-node
     posterior, mock close pairs from the joined tables, the edge rule exactly as the test codes it (the growth of the f_c box
     included). Reported: stops per clause, per truth and per truth node of the companion scale and of the second width; the number
     of skies that go on to be read, per truth, beside the gate's line of 160 of 200, with the exact 95 per cent binomial interval.
   - If mark A fails it is reported as failed, and arm C is shown but not read as an answer. If mark B fails, arm C is shown with
     that said beside it.
   - What this cannot say: the weight clause on the longer grid (3 of the gate's 600 skies stopped on it); the rate of wrong words on
     the longer grid (it needs the full read of every mock sky); the power; the other value of H0.

Program calcs/dr4_wb2_look_trial.py, output data/dr4_wb2_look_trial.txt. No table is built and no file of the test is changed.
Cost: minutes of computing. This is a look, like the rest of this plan: it gives no letter and moves no credence, and it is not a
gate of any test.

## Dated addition 3 (2026-12-21, after question 6 was read and before any program of question 7 is written or run)

Question 6 is answered (data/dr4_wb2_look_trial.txt, both marks PASS): on the nine nodes 150 / 161 / 162 of 200 mock skies go on to
be read against the line 160, and the stops have moved to the clause of the second width (49 / 35 / 36; share above 0.10 on its
highest node 0.2). So a longer grid alone does not meet the line. One more question, fixed here first.

7. How do other triggers of the same safety rule behave on the same mock skies? Close-pair step of mock skies only, as in question 6:
   no wide pair, no reference sky, no word, no letter. The axes and ends the rule reads stay as registered (companion scale, second
   width at its highest node, spread; the weight axis is not read here, it has one node). Four triggers:
   - R0, as registered: second width above 0.10 on its highest node; the other axes above 0.5 on an end.
   - R1: above 0.5 on the end node, for every axis.
   - R2: the end node is the most probable node of its axis.
   - R3: the end node holds more than 0.20, or it is in the joint best node.
   Four sets of mock skies, 200 per registered truth with the seeds of the gate:
   - S1, truths inside the grid: the skies of arm C of question 6 (nine scale nodes, four widths). Counted: skies that go on to be
     read, of 200 per truth, under each trigger. Under R0 this must return arm C's counts 150 / 161 / 162 (a check).
   - S2, the companion scale one node beyond the grid: truths drawn as in arm C, then the scale set to 2.8; fitted on the grid cut
     at 2.0 (seven nodes). Counted: the share of skies the trigger stops by the clause of the scale.
   - S3, two nodes beyond: the same with the scale set to 4.0.
   - S4, the second width beyond the grid: truths drawn as in arm C, then the second width set to 0.2; fitted on the widths cut at
     0.1 (three nodes). Counted: the share of skies the trigger stops by the clause of the width.
   The reading, fixed here: a trigger meets the completion need of this look if at least 180 of 200 skies of S1 go on to be read
   under each of the three truths. Among the triggers that do, the one with the highest share of stops pooled over S2, S3 and S4 is
   the one put before the author as a candidate; the shares of S2, S3 and S4 are printed for every trigger. If no trigger reaches
   180, none is put forward and the width axis needs a further node, which needs tables.
   - What this cannot say: what a sky with a truth beyond the grid would do to the test statistic when it is not stopped (that
     needs the full read of each mock sky); wrong words; power; the weight clause; the other value of H0. A trigger chosen here is a
     candidate for a successor's registration, which is the author's to sign; it changes nothing in WB2, which stays stopped.

Program calcs/dr4_wb2_look_rules.py, output data/dr4_wb2_look_rules.txt. No table is built; no file of the test is changed.
Cost: minutes of computing.

## Dated addition 4 (2026-12-21, after question 7 was read and before any program of question 8 is written or run)

Question 7 is answered (data/dr4_wb2_look_rules.txt): no trigger reaches 180 of 200 under each truth (best: R1 with 166 / 180 /
180), and under Newton 21 of the 200 truths are drawn on the end node 0.2 of the second width. By the reading fixed in addition 3
the width axis needs a further node. One last question, fixed here first.

8. Do mock skies get through the safety rule when the width axis is longer as well? As questions 6 and 7: close-pair step of mock
   skies only, the weight held at 0.20, H0 as the gate's, the six populations; no wide pair, no reference sky, no word, no letter.
   - Tables: for the companion-scale nodes 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0 the second widths 0.2, 0.3 and 0.45 km/s, built by
     the builder of the test with nothing changed but the two node lists, under new names. The two lowest scale nodes (0.25 and
     0.35, which hold 0.000 of the real close pairs' posterior) are left out. The grid of this question is then seven scale nodes
     by six widths (0, 0.045, 0.1, 0.2, 0.3, 0.45).
   - Two checks, marks fixed here. (c) The new tables' slice at width 0.2 equals the existing tables' slice at 0.2 on the seven
     scale nodes: largest absolute difference of the log-probabilities at most 1e-9. (d) On the nine scale nodes and four widths
     the program of this question returns, under the registered trigger, the 600 mock skies of question 6 sky by sky (600 of 600).
   - Then, on the seven-by-six grid: the real close pairs' marginal posteriors, the share on every end node, and what each trigger
     R0 to R3 of question 7 says on them; and 200 mock skies per registered truth with the gate's seeds, truths drawn from that
     posterior, read under R0 to R3: skies that go on to be read, per truth, with exact 95 per cent intervals, and stops per clause.
   - The reading, fixed here: the longer grids meet the completion need of this look under a trigger if at least 180 of 200 skies
     go on to be read under each of the three truths. If the registered trigger R0 does, the safety rule needs no change and that is
     what is put before the author; if R0 does not and another trigger does, that trigger is put forward with its shares of stops
     from question 7 beside it; if none does, that is said. Printed as information for every trigger: the chance that a fresh gate
     of 200 skies reaches its line of 160 under each truth (flat prior on the share of read skies).
   - What this cannot say: wrong words, power, the weight clause, the other value of H0, and what the wide pairs hold. Whatever it
     shows is a candidate for a successor's registration, which is the author's to sign; WB2 stays stopped.

Programs calcs/dr4_wb2_look_tables_ws.py (the build) and calcs/dr4_wb2_look_width.py, output data/dr4_wb2_look_width.txt.
Cost, stated before the build: six tables side by side, about two hours (21 combinations of scale and width per table, against 16
in the build of addition 1, which took 89 to 96 minutes side by side); the mock skies take minutes.
