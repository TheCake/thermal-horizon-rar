# Stage 4QK: the model orbits read at a time uniform over their own period (plan, written before any run)

2026-12-16, 23:05 UTC. EDR3 only; no DR4 table is read; moves no credence. Committed alone and
pushed before the first run. Additions are dated and precede the runs they concern.

## Why

The GPU kernel reads every model orbit after (8 + u) Newtonian periods from pericentre, with u
uniform in [0, 1): calcs/stage2b_population.py:28 `double P = sqrt(a*a*a/M);` and :51 `nsteps =
n_orbits*spo + (long long)(uphase_[i]*spo)`; u is drawn at calcs/stage9i_finealpha.py:296 (9J
:280); 8 orbits at 9I :881 (9J :800). Under the boosted force the turning points are kept fixed
(vp_c, 9I :376-386), so the radial period is shorter, P_rad = P_N / r with r > 1, and the phase
at the read is the fractional part of (8 + u) r. An interval of phase of width r - 1 is sampled
at twice the density, and its place moves round the orbit as the amplitude grows. The model at a
non-zero amplitude is then not sampled uniformly in time, and its response to the amplitude is
uneven (calcs/stage4qi_spec.md, addition of 22:53 UTC; data/stage4qi_look.txt,
data/stage4qi_nodes.txt). Whether this is the whole cause of the unevenness is what this stage
tests.

## What changes

Only the read time. For amplitude A > 0 each orbit's r is computed from its radial motion between
its turning points under the same force and table as the fit (calcs/stage4qk_phase.py; the
potential integrated exactly, the period by quadrature), and the kernel receives
(ceil(8 r) + u) / r - 8 in place of u, so that the phase at the read is u itself, uniform. At
amplitude 0 the kernel receives u unchanged (the same array), so the amplitude-0 tables stay bit
for bit those of stage 4QI. The fit scripts are not edited: calcs/stage4qk_run.py replaces the
one argument in the source it runs, in the manner of calcs/stage4qh_runk.py. With T3_PHASE=0 the
source is exactly that of the 4QI runs.

## Validation of the new piece, made before this plan (data/stage4qk_validate.txt)

- r = 1 at amplitude 0 to 8.8e-11, and r = sqrt(F) for a constant boost F to 1.1e-10: PASS.
- The quadrature against a direct integration of the radial motion, 200 orbits, e from 0 to
  0.995, amplitudes 0.3, 0.6, 1.0, both laws: FAILED in a first run (2.5e-4 against a bar of
  1e-4, all of it from one orbit at e = 0.001, which the module treated at a floor of 2e-3 for
  near-circular orbits). The floor was lowered to 3e-4, the bar left as it was; second run 3.0e-6:
  PASS. Both runs are on record.
- On the kernel itself, 20,000 orbits of population 31 at amplitude 0.3. Old read time: the
  measured phase equals the fractional part of (8 + u) r for 100.00 per cent of the orbits, and
  the share of reads inside each orbit's doubly sampled interval is 0.0225 against 0.0241
  predicted and 0.0127 for uniform phase. The helper's own bar on that excess (0.02) was NOT met
  (0.0098): most orbits of the population sit at small separations, where r is close to 1. On
  record as failed; the bar was mis-set, the prediction is met. New read time: uniform
  (Kolmogorov-Smirnov p 0.94; share within 0.1 of pericentre 0.199): PASS. Amplitudes 0.6 and
  1.0 were not run on the kernel.

## The runs

Four, side by side (calcs/stage4qk.sh start): populations 31 and 101, both laws, weight 0.15,
wobble nodes 0.25, 0.35, 0.5, 0.7, joint noise grid, depth term off, everything else as the 4QI
runs of the same populations. Tags c20j0skp15, c20j0bkp15, c20j0sk101p15, c20j0bk101p15. Wall
clock: about 1 h 45 min to 2 h for all four.

## Checks before a run is read

calcs/stage4qk_checks.py, logged by the queue in data/stage4qk.log; a run that fails one is not
read.
- W0: weight 0.15 and eta 1.05 in the stored tables; keys and shapes of the 4QI run of the same
  population; four wobble nodes.
- I0, the identity check: the amplitude-0 table and log-probability array of 9I equal those of
  the 4QI run of the same population and law bit for bit; grids, priors and data histograms equal.
- D0: every non-zero amplitude node differs from the 4QI run.

## What is read, and the line (fixed now)

1. The line, per law, on the NEW tables of populations 31 and 101. S(0, a) = sum over cells of
   N d31 d101 / pbar at the reference node of data/stage4qi_sep.txt, d = table at a minus table
   at 0, pbar the mean of the two tables at 0; q(a) = sqrt(S(0, a)) / a for a = 0.3, 0.4, ...,
   1.0. SMOOTH if S(0, a) rises from each of these nodes to the next and max q / min q is below
   1.5, in both laws; NOT SMOOTH otherwise.
   The line was tried before this plan on the OLD tables (calcs/stage4qk_control.py,
   data/stage4qk_control.txt), where it must and does read NOT SMOOTH: simple law, S falls from
   0.6 to 0.7 and from 0.7 to 0.8, ratio 1.64; occupation law, S falls from 0.7 to 0.8 and from
   0.8 to 0.9, ratio 1.54; none of the ten three-and-three splits of the six old populations is
   SMOOTH in either law. Known weakness: the ratio part allows any growth of S between about the
   power 1.3 and 2.7 of the amplitude, and the occupation law missed it only narrowly on the old
   tables; the rising part carries the line. The power fitted over 0.3 to 1.0 is printed.
2. Printed as description, with no line: S from zero to every node and between neighbouring
   nodes, and the cross product of the second differences, for the new pair beside the old pair.
3. Printed as description, and not characterised beyond its numbers until a calibration on
   synthetic skies read across populations exists for the corrected model: the real sky read with
   the two new populations combined and with each alone (amplitude posterior, share on zero, E,
   D0, the curve over the nodes), with the same reads from the old tables of the same two
   populations beside them.

The reader (calcs/stage4qk_read.py) is committed before any of the stage's runs is read.

## What each outcome means

- SMOOTH: the read time is confirmed as the cause of the uneven response of the model. Every
  number read at a non-zero amplitude from the old tables (stages 4QE to 4QI, and the fits of
  Paper 1, whose notice already says so) is then superseded as a statement of this model, and
  the wider rebuild (six populations, the synthetic skies, the fits of the paper) is planned
  next, in its own plan, with its cost stated first.
- NOT SMOOTH: the read time is not the whole cause; the remaining cause is looked for before any
  amplitude is read from the model.

In neither case does a credence move, and in neither case is the real sky's read of item 3 a
result: two populations, no calibration.

## My statements, before the runs

SMOOTH 0.70, NOT SMOOTH 0.30. I0 passes in all four runs: 0.90. sqrt(S(0, 0.3)) of the new pair
above that of the old pair in both laws: 0.75.
