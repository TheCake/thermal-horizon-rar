# Stage 4QI: does a larger model population resolve the amplitude? (plan, written before any run)

2026-12-16, about 13:15 UTC. EDR3 only; no DR4 table is read; moves no credence. Committed alone
and pushed before the first run. Additions are dated and precede the runs they concern.

## Why

Stage 4QH (calcs/stage4qh_spec.md, outcome): with the weight of the near-parabolic eccentricity
component fitted (0.15, bracketed), the clean strata neither exclude half the galactic strength
nor show an amplitude. Two model populations of 500,000 orbits put the amplitude in different
places (0.3 to 0.4, and 0.1), the curve of the likelihood over the amplitude nodes is uneven by
up to 12 units between neighbours, and Newtonian synthetic skies read with a population other
than the one they were drawn from leave a median of only 0.08 to 0.10 of the posterior on zero.
Combining two populations cell by cell moved the share on zero to one half and smoothed the
curve. Whether Paper 1 must say "not resolved by these data" or "not resolved by a model of
this size" depends on what a larger model does, and so does the design of any DR4 test.

## The runs

Weight 0.15; the wobble factor on the nodes 0.25, 0.35, 0.5, 0.7 (free below 0.7, as stage 4QH
found it wants to be); the open joint noise grid; no depth term; corrected velocities. Model
populations 31, 101, 202, 303, 404, 505 (the six of stage 4QF), both families: twelve runs, each
one process of the fit pair through the wrappers of stages 4QG and 4QH, started side by side.
About two hours a run when twelve run together. Nothing in the fit scripts changes.

Checks before a run is read: its stored tables carry the weight 0.15 and the four wobble nodes,
with the shapes of the reference run; for population 31 the tables at the wobble node 0.7 equal
those of the stage 4QH run at the weight 0.15 with the standard grid exactly. A run that fails is
not read.

## What is read, and the lines (fixed now)

Tables are combined by averaging the model probability of every histogram cell over populations
before the logarithm is taken (stage 4QH, item W6 b; identity: a population combined with itself
returns its own read exactly).

- I1, calibration by halves. The six populations are split into halves A = {31, 202, 404} and
  B = {101, 303, 505} (fixed now). Per family, 200 Newtonian synthetic skies are drawn from the
  combined tables of A (amplitude 0; every other axis at the node that fits the real sky best
  among the nodes of amplitude 0) and read with the combined tables of B, and 200 skies drawn at
  an amplitude of 0.3 likewise; the reverse direction is printed. Quantities: the median share
  of the posterior on zero of the Newtonian skies (z0), and the share of the skies carrying 0.3
  whose largest posterior is on 0.3 or 0.4 (r3). RESOLVING if z0 is at least 0.50 and r3 at
  least 0.75 in both families; NOT RESOLVING if z0 is below 0.25 or r3 below 0.50 in at least one
  family; BETWEEN in every other case. Control: the same skies read with the tables they were
  drawn from must give z0 of at least 0.90, else the test is VOID. For comparison the same two
  numbers are printed for single populations (31 read with 101).
- I2, the real sky with all six populations combined, per family: the amplitude posterior, the
  share on zero, E, D0 (as in stage 4QH), the curve over the amplitude nodes and its roughness,
  and the same for each half. The outcome words of stage 4QH line W2 are applied (zero PREFERRED
  / PARTLY / NOT PREFERRED; the exclusion HOLDS / WEAKENED / FAILS; zero DISFAVOURED / BETWEEN /
  NOT DISFAVOURED), and they are read as statements about the sky only if I1 is RESOLVING; if I1
  is BETWEEN or NOT RESOLVING they are printed as description.
- I3, agreement of the halves on the real sky: AGREE if the two halves put their largest
  posterior share on the same or on neighbouring amplitude nodes and their shares on zero differ
  by less than 0.30, in both families; DISAGREE otherwise.

Printed without a line: every single population's read; the companion fraction and the wobble
factor in each; the roughness against the number of populations combined (1, 2, 3, 6).

## What each outcome means

RESOLVING with the halves in agreement: a model of three million orbits tells an amplitude of
0.3 from zero, and I2 is the statement of Paper 1 about the clean strata, whichever way it
reads, with its conditions (the companion sector; one eccentricity law for all separations).
NOT RESOLVING: three times the orbits do not help enough; the paper says the clean strata do not
resolve the amplitude with this method, and the number of orbits needed is estimated from the
trend of z0 and of the roughness. BETWEEN: the trend is reported and more populations are a
question of cost. In no case does a credence move: the signed map moves by its registered tests.

## My statements, before the runs

I1: RESOLVING 0.25, BETWEEN 0.40, NOT RESOLVING 0.35; z0 above its single-population value in
both families 0.85. I2, as description: share on zero with six populations at least 0.50 in both
families 0.50; E at least 5 in both 0.60; D0 at least 10 in both 0.03. I3: AGREE 0.50.
