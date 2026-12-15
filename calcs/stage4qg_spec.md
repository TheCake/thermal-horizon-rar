# Stage 4QG: the depth term in the stratified model, with both noise axes open (plan, written before any run)

Written 2026-12-15 in the evening, before any script of this stage exists. EDR3 only: the 14,071
pairs of Paper 1 on velocities with the turn of the axes removed, the stratified fits of stage 4QE
(tag c20, ceiling term 2.0). No DR4 table is read, no archive is asked, nothing here is a
registered test of the DR4 plan and no credence moves by it.

## Why

Stage 4QF found that the statement "the clean strata prefer zero amplitude" rested on the end of
the noise grid. With the noise factor FPM free above 3.0 one family prefers an amplitude of 0.2
and FPM piles on the new end 4.2; with the second noise width WS free instead, the amplitude stays
on zero and WS piles on its new end 0.10. Both axes free together has not been run, and neither
has found its upper end. Separately, the forward model lacks the depth term: the two stars of a
pair lie at different distances while one distance is used for both, which adds to the relative
velocity a vector along the pair's systemic motion that grows with separation. A model without it
can only take such scatter as noise or as amplitude.

Expectation stated honestly beforehand: the depth term is 0.001 to 0.003 of the velocity scale at
0.2 to 2 kAU, where 9,950 of the 14,071 pairs lie, and 0.02 to 0.15 at 6 to 50 kAU. It cannot be
what the noise factor asks for in the close pairs. It can matter for the amplitude, which acts
at wide separations.

## The model term (fixed now)

For a simulated pair k, matched as now to a real pair i of the same stratum and separation bin
for its observational properties:
- zeta_k = z_k / s_k, the line-of-sight offset of star 2 from star 1 over the projected separation,
  from the simulated orbit itself, so that depth and orbital velocity are drawn jointly under the
  gravity law of that grid node.
- kappa_k = q_i * s_k^1.5, with q_i = kappa_i / s_i^1.5 of the real pair and
  kappa_i = (systemic tangential velocity * angular separation) / (velocity scale), all three of
  the real pair, the systemic proper motion being the mean of the two stars in the common frame.
- psi_i, the angle from the separation vector to the systemic proper motion of the real pair.
- The scaled relative velocity of the simulated pair gets the added vector
  -zeta_k * kappa_k * (cos psi_i, sin psi_i) in the frame (along the separation, across it),
  before the noise is added and before the histogram and its selection weights are formed.
The term has no free parameter. Not included, and said so in every output: the turn of the axes
and the radial-velocity term inside the model's selection step (the catalogue was cut on the plain
difference), and the radial-velocity term of the pairs without a catalogue radial velocity.

## Checks before any read (each must pass, or the stage stops there)

- G1: with the switch off, on the joint grid of this stage, the tables restricted to the old nodes
  equal the c20 tables in every bit.
- G2: with the switch on and the term multiplied by zero, the tables equal those with the switch
  off in every bit (on a reduced grid, to keep the run short).
- G3: size. On the Newtonian node of the model, the ratio of medians of the scaled velocity, 6-30
  kAU over 0.2-2 kAU, with the term on over off, is +0.008 within 0.004 (the value the injection
  of stage 4QC gave for the depth term alone; the paper prints 1.008).
- G4: the median of |zeta| over the simulated pairs of the Newtonian node lies between 0.5 and 0.7
  (0.58 for isotropic orientations), and the mean of the signed added component along the
  separation is zero within its Monte Carlo error.
- G5: the real pairs' kappa as the model computes it has medians within 10 percent of those of
  data/stage4qc_geometry.txt near 9, 16 and 30 kAU (0.031, 0.078, 0.26).

## The runs

Joint noise grid: FPM with 4.2 and 6.0 added above 3.0; WS with 0.10 and 0.20 added above 0.045;
everything else as in tag c20; eccentricity cell pinned as in stage 4QF. Realization 31.
- R0: simple family, depth term off.
- R1: simple family, depth term on.
- R2, R3: the same for the occupation family. Run only if the line of the simple family is
  GEOMETRY EXPLAINS or PARTLY; if it is DOES NOT EXPLAIN the occupation family is not run.
Cost: not measured; from the single-axis runs of stage 4QF about 1.3 hours per run, so 2.6 hours
for R0 and R1 and 2.6 more for R2 and R3. The first run gives the rate.

## What is read, and the lines (fixed now)

Read on corrected velocities with the readers of Paper 1: E, E10 and A as in stage 4QF, the
posterior of the amplitude and of the companion fraction, the posterior of FPM per clean stratum
in the joint fit and of WS, each for R0 and R1.
R0 by itself (both noise axes open, no depth term), with the lines of stage 4QF part D per axis:
RESOLVED, BRACKETED or CARRIED; and whether the result WEAKENS (E below 5 or A above 0.05).
R1 against R0:
- GEOMETRY EXPLAINS: in R1, A is at most 0.05 and the largest share of the amplitude posterior is
  on zero, where in R0 A was above 0.05; or, if A is at most 0.05 already in R0: the posterior
  mean of FPM of the first and of the third quartile falls by at least 0.5 from R0 to R1.
- DOES NOT EXPLAIN: A changes by less than 0.03 and the posterior means of FPM of the first and
  third quartiles change by less than 0.2.
- PARTLY otherwise.
- In every read: FAILS if E is below 0.
My statements, with probabilities: in R0 A is above 0.05, 0.50; in R0 both noise axes are
RESOLVED or BRACKETED (neither CARRIED), 0.55; GEOMETRY EXPLAINS 0.15, PARTLY 0.40, DOES NOT
EXPLAIN 0.45; E is at least 5 in every read of this stage, 0.90.

## What each outcome means

- R0 with both axes bracketed gives the stratified numbers on a noise grid that no longer cuts the
  posterior: these, with their spread over realizations from stage 4QF, are what Paper 1 can print.
- GEOMETRY EXPLAINS or PARTLY: the depth term belongs in the model of the paper and of any later
  test; the occupation family is run, and the paper's numbers are those with the term on.
- DOES NOT EXPLAIN: the term is reported as tried and small; the small amplitude at free noise is
  then a property of the fit that geometry does not remove, and the paper says so.

## Addition, 2026-12-15 22:18 UTC: the checks, the read of R0, and why R1 is run although G3 failed (written before R1)

The checks (data/stage4qg_gates.txt, which is not rewritten). G1 PASS: R0 restricted to the old
nodes equals the c20 tables, largest difference exactly 0 in 20 arrays. G2 PASS: with the term
multiplied by zero the tables are identical byte for byte to those with the switch off. G4 PASS:
the median of |zeta| over the simulated pairs is 0.5777 (0.5774 for isotropic orientations). G5
PASS: the real pairs' kappa medians are 0.03132, 0.07849 and 0.26067 against 0.03132, 0.07849 and
0.2607 of stage 4QC. G3 FAIL: the ratio of medians with the term on over off is +0.0144, against
the mark +0.008 within 0.004.

The mark of G3 was centred on the wrong number, by my misreading of stage 4QC. Its output of
2026-12-09 (data/stage4qc_geometry.txt) gives the ratio 0.9960 with both terms off and 1.0080 with
the depth term alone: the effect of the term, on over off, is +0.0120 there, and the 1.008 that
the paper prints and that I took as the mark is a ratio to the median of the template. Against
+0.0120 the model's term is 1.20 times as large pooled over the strata (+0.0144) and 1.08 times
weighted by the real pairs (+0.0130). The model draws the depth from its own orbits and the
injection from an assumed law, whose own settings differ by a fifth among themselves. The
ingredients of the term are exact (G4, G5) and so is its plumbing (G1, G2).

A mark cannot be moved after its number is seen and the check then called passed. So: G3 stays on
record as FAILED against its mark as written. R1 is run all the same, for the reason above; the
rule of this plan that each check must pass is set aside for G3 alone, by this addition, before
R1 is run; every read of a run with the term on carries that sentence; and it is put to the
author, whose judgement that the stage should have stopped would void those reads.

The read of R0 (both noise axes open, no depth term; simple family; data/stage4qg_read.txt): E
29.47, E10 29.47, A 0.0017. The amplitude posterior has 0.991 on zero. The companion fraction is
wholly on 0.10. The posterior means of FPM in the joint fit are 2.65, 1.99 and 3.06 (first to
third quartile), with 0.19, 0.10 and 0.35 of the posterior on the added nodes; in the third
quartile it has two humps, 0.195 on 6.0 and 0.185 on 2.1. WS has 0.81 on 0.10 and nothing on
0.20. Lines: WS BRACKETED; FPM CARRIED by the letter, since the largest share of the third
quartile is on the outermost node, by 0.01; the result neither WEAKENS nor FAILS. My statements:
A above 0.05 in R0 (0.50), no; neither noise axis CARRIED (0.55), no by the letter.
With both noise axes open the amplitude of the simple family is back on zero. The preference for
0.2 of stage 4QF part D appeared when all further width had to pass through the noise factor.

A change to the runs, made before they are run: R2 (occupation family, joint noise grid, no depth
term) is run whatever the simple family reads, because the stratified numbers of the paper need
both families on this noise grid. R3 follows the rule of the plan. Durations so far: R0 45 and 26
minutes.
