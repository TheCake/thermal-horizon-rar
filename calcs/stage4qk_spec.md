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

## Addition, 2026-12-17 01:01 UTC: the outcome

Times on record. This plan was committed (605f8e7) at 23:01:01 UTC on 2026-12-16 and pushed before
the first run, which started at 23:01:05 UTC (data/stage4qk.log); the heading's 23:05 was written
with a clock a few minutes ahead of the commit. The reader was committed in afc4f0f at 23:06:56
UTC, before any run ended. Durations (9I + 9J): simple 31, 67 min 11 s + 37 min 29 s; simple 101,
67 min 12 s + 42 min 28 s; occupation 31, 72 min 41 s + 42 min 46 s; occupation 101, 72 min 4 s +
38 min 8 s; the last ended at 00:57:04 UTC. W0, I0 and D0 PASS in all four runs; I0, "amplitude 0
bit for bit": largest difference 0 in every array. The read: data/stage4qk_read.txt (00:58 UTC),
20 of 20 checks PASS, its old-table lines identical to data/stage4qk_control.txt and
data/stage4qi_read.txt.

1. THE LINE: SMOOTH in both laws (S(0, a), q(a); new pair beside old pair, populations 31 and 101).
     a               0.3     0.4     0.5     0.6     0.7     0.8     0.9     1.0
     simple S new   14.17   25.69   38.23   56.93   77.53  101.51  125.98  150.13
     simple S old   10.78   21.74   57.50  104.48   78.87   73.57   87.93  131.24
     simple q new   12.55   12.67   12.37   12.58   12.58   12.59   12.47   12.25
     simple q old   10.95   11.66   15.17   17.04   12.69   10.72   10.42   11.46
     occup. S new    9.19   17.89   27.15   39.49   55.48   72.18   90.88  110.12
     occup. S old    7.49   15.94   32.48   67.56   92.30   66.83   66.23   79.77
     occup. q new   10.11   10.57   10.42   10.47   10.64   10.62   10.59   10.49
     occup. q old    9.12    9.98   11.40   13.70   13.73   10.22    9.04    8.93
   New: S rises at every step in both laws; max q / min q 1.034 and 1.053 (old 1.635 and 1.537);
   fitted power of S 1.98 and 2.06 (old 1.88 and 1.99). With the read time made uniform over each
   orbit's own radial period, the model's distance from the Newtonian model grows with the square
   of the amplitude, as a force factor linear in the amplitude must give; the read time is
   confirmed as the cause of the uneven response.
   What it changes: sqrt(S(0, 0.3)) 3.764 new against 3.284 old (simple), 3.032 against 2.736
   (occupation). S at 0.5: 38.23 against 57.50 and 27.15 against 32.48; at 0.6: 56.93 against
   104.48 and 39.49 against 67.56; at 1.0: 150.13 against 131.24 and 110.12 against 79.77. The old
   tables understated the distance at 0.3 and beyond 0.7 and overstated it at 0.5 and 0.6.
2. Cross products of second differences, a = 0.1 to 1.1, new | old. Simple: -0.23 -0.15 0.36
   -0.02 -0.45 -0.27 0.14 -0.17 -0.14 -0.19 0.10 | 0.93 1.12 0.93 0.75 2.85 6.49 1.43 0.91 0.41
   0.10 1.29. Occupation: 0.20 0.51 -0.08 -0.34 -0.56 -0.38 0.30 0.40 0.46 0.27 -0.24 | -0.03
   -0.64 0.36 1.24 1.75 0.82 3.88 1.21 -0.61 -0.01 0.65.
3. The real sky (shared fit), new | old:
   law    set    E                share on 0       D0 (node)                 largest   rough
   simple 31     4.008 | 10.336   0.018 | 0.708    3.530 (0.2) | -1.504 (0.3)  0.2 | 0   2.79 | 3.78
   simple 101    5.567 | 11.270   0.172 | 0.004    1.426 (0.2) |  5.613 (0.1)  0.2 | 0.1 4.17 | 9.72
   simple pair   5.538 | 10.952   0.080 | 0.146    2.169 (0.2) |  1.667 (0.1)  0.2 | 0.1 2.97 | 5.90
   occup. 31     2.076 |  7.318   0.018 | 0.557    3.872 (0.2) | -0.972 (0.4)  0.2 | 0   5.55 | 4.07
   occup. 101    4.774 |  8.358   0.246 | 0.0003   0.442 (0.3) |  8.166 (0.1)  0.3 | 0.1 3.78 | 9.88
   occup. pair   4.027 |  8.749   0.191 | 0.124    0.704 (0.2) |  1.846 (0.1)  0.2 | 0.1 1.17 | 6.35
   Curve of the new pair relative to 0, at 0.5, 0.8, 0.9, 1.0: simple -5.54, -18.22, -21.55,
   -27.05; occupation -4.03, -13.76, -15.71, -20.11.
   By the plan these numbers are printed and not characterised: two populations, no calibration
   on synthetic skies read across populations.

My statements. SMOOTH 0.70: came. I0 passes in all four runs, 0.90: yes. sqrt(S(0, 0.3)) of the
new pair above that of the old pair in both laws, 0.75: yes.

What follows, by the plan: every number read at a non-zero amplitude from the old tables (stages
4QE to 4QI, and the fits of Paper 1) is superseded as a statement of this model. The wider
rebuild (six populations, the synthetic skies, the fits of the paper) gets its own plan, with its
cost stated first.

No paper is edited by this addition. No credence moves.
