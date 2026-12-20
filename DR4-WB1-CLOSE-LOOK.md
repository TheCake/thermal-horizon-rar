# A look at the close pairs of test WB1 after its stop: the plan

Written 2026-12-20, before the look is made. Test WB1 (PREREG-DR4-WB1.md) stopped on 2026-12-20 at the close-pair step (commit
3b4b686): more than 0.10 of the close-pair posterior lay on the highest second width, and the noise factor of the third stratum sat on
the top node of its grid. The registration is ended and nothing of it is rerun.

## What this look is

- A description of the 27,379 close pairs (projected separation 0.2 to 2 kAU) whose DR4 motions were read by pull B1. In the model of
  the test the two hypotheses differ little for these pairs (the registered step averages its posterior over the two with equal
  weight); they were fetched to fit the nuisances. How little is printed by the look (question 2) and not assumed.
- It names no letter, fills no cell and moves neither 35 nor 8 (DR4.md, sections 9A and 9C).
- The 11,348 kept wide pairs (2 to 50 kAU) are not touched. No DR4 motion of theirs has been fetched (pull B2 never ran). Their EDR3
  motions are not loaded either: every program of the look selects the close bin by the manifest before it reads a motion, and checks
  that it holds no pair of another bin.
- Purpose: to find why the close pairs left the grid, and to choose on the close pairs alone how a successor test would describe the
  noise. A successor test on the unread wide pairs needs its own registration and a dated amendment of DR4.md before any wide-pair
  motion is fetched.

## Questions

1. Is the data side sound? Counts against the reconcile record of pull B1; nulls and sentinel values in every motion, error and radial
   velocity that enters a kept pair; which archive table each motion came from; the units and scale of each column against the EDR3
   value of the same star; the relative proper motion of each close pair in DR4 against the same quantity in EDR3.
2. Where do the close pairs put each nuisance axis? The full marginal posterior of every axis of the stopped step, per reading and
   half, from its stored output, with the axes that rest on an end named.
3. What kind of excess is it in the third stratum? Per stratum: the share of pairs in the outer velocity cells and its run with ruwe,
   distance, brightness and separation inside the close bin; whether the excess follows the formal errors (a multiple of them) or is a
   tail of large velocities such as unseen companions make. The strata edges of this list (ruwe 1.0226, 1.0716, 1.4386) beside those of
   the development pairs.
4. Which description of the noise holds the close pairs inside its grid, read on the 36 existing tables without building new ones:
   (a) a companion fraction of its own for each stratum in place of one for all;
   (b) the third stratum taken out of the clean set (two clean strata, the third joining the fourth);
   (c) as registered, for comparison.
   A longer noise grid cannot be read on the existing tables; whether it is needed is judged from (a) and (b).

## Lines fixed before the look

- Data side sound: no null or sentinel value in a kept close pair; counts equal to the reconcile record; and, in the cleanest stratum,
  the difference between the DR4 and the EDR3 relative proper motion of a pair, divided by the EDR3 formal error of that difference,
  with a median absolute value between 0.4 and 1.5 per axis. Outside these, the data side is reported as suspect and is examined before
  anything else.
- A description "holds the close pairs" if, in both table sets (H0 67.4 and 73.0) and both halves, on the registered box of the
  companion fraction or on the box grown once by the registered rule: at most 0.10 of the posterior lies on the highest second width,
  at most 0.5 on the top noise factor of any clean stratum, at most 0.5 on the top velocity-scale spread of any clean stratum, and at
  most 0.5 on an end of the eccentricity weight or of the companion motion scale. These are the limits of the stopped step and of the
  stop at the read (PREREG-DR4-WB1.md, appendix, section 10).
- If neither (a) nor (b) holds them, that is reported as such, and the next step is a longer grid with new tables, described before
  they are built.

## What is published

The programs of the look, their text outputs and one LOG.md line. The fetched motions stay local, as the pull directories do.
