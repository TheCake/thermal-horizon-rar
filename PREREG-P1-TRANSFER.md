# PREREG-P1-TRANSFER: Paper 1's full-sample fits re-measured under the newer transfer rule (stage 12A)

Registered 2026-12-02. This file, the change to the fitter, the reader,
the reader's identity output and two context scripts with their outputs
are committed together and pushed before the run they govern. No output of the
new mode exists when this is written (`data/` holds no file with `lker90`
in its name). The bars of Section 5 are binding: a change to a bar, or to
the tolerance of a check, is an amendment committed alone before the run
it governs.

Words used below, each for one thing only:

- A *fit* is one evaluation of the model's likelihood over its whole
  parameter grid, for one boost family and one realization of the model
  population. Its result is stored as a *cube*: a table of
  log-likelihoods, one number per grid point, in a `.npy` file. Each fit
  also stores a second cube that uses the transverse velocities only (file
  names with `cubevt`). A *node* is one value on the grid of a parameter.
- A *tag* is the part of a file name that says which mode of the fitter
  wrote the file. `photow3` is the tag of the cubes from which Paper 1's
  full-sample numbers are printed.
- The two *boost families* are called simple and occupation in Paper 1,
  `simple` and `BE` in the code. The two *realizations* are numbered 31 and
  101, after their random seeds. A *cell* is one family at one
  realization, so there are four cells.
- The companion fraction is *pinned* when it is fixed at one node instead
  of being left free. The *kinematics cost* of a pin is the largest
  log-likelihood anywhere in the cube minus the largest with the companion
  fraction held at that node. It is taken as script C of Section 3 takes
  it: on the cube with the Gaussian prior on the eccentricity index of the
  widest pairs added (`prior_eta` in the code; that index has two nodes).
  No prior on the companion fraction enters it.
- The *companion prior* is the prior on the companion fraction under
  which script A of Section 3 reads its amplitudes; it is built from the
  measured rate of companions and the conversion band of Paper 1,
  Section 5.2. A *posterior* is the likelihood times the priors, summed
  over every other parameter and normalized over the nodes of one
  parameter. Script A's *scan* replaces the companion prior by a Gaussian
  whose centre moves from 0.06 to 0.34 in steps of 0.02, at widths 0.05
  and 0.03, and reads each family's mean amplitude and mean margin at
  every centre.
- The *amplitude* of a fit is the boost amplitude at which the likelihood,
  summed over every other parameter, is largest. Its *margin over Newton*
  is the log-likelihood there minus the log-likelihood at amplitude zero.
- The *noise inflation* is a factor on the formal velocity errors, with
  nodes 1.2, 1.5, 1.8, 2.1, 2.4 and 3.0. The *five-node grid* stops at
  2.4; the *six-node grid* includes 3.0.
- The *width* is the per-system velocity smear s_q of Paper 1 (Table 2),
  with nodes 0, 0.1, 0.2 and 0.3. The *wobble scale* is a factor on the
  amplitude of the companions' wobble, with nodes 0.7, 1.0 and 1.4. The
  *near-parabolic weight* is w_rad of Paper 1, the weight of the
  near-parabolic component of the eccentricity mixture. The *eccentricity
  sector* is the range of eccentricities of that component.
- The *October corrections* are corrections 22 and 23 of Paper 1's
  Appendix A: the selection ceiling of the model, and the integration of
  near-parabolic orbits.

## 1. The question

A hidden close companion moves its host star. How much of that orbital
motion survives in a Gaia proper motion depends on the companion's period
P: a short orbit averages out over the years of observation, a long one
does not. Paper 1 uses two different rules for it.

- The older rule: S = min(1, P / 17.8 yr). It is the default of
  `calcs/stage7j_marginal.py`, and every full-sample fit of Paper 1 was
  built with it: Section 6.1 and the first five rows of Table 4, the
  velocity-only and two-dimensional pair of Section 7 (Figure 4), and the
  fit of the removed subsample in Section 9.3.
- The newer rule, the leakage curve derived in August (the entry headed
  8L-a in the lab notebook, NOTES-horizon-inertia.md):
  L(u) = 3 (sin u - u cos u) / u^3 with u = pi x 2.83 yr / P.
  It is the response of a straight-line fit over 2.83 yr to a sinusoid.
  The stratified fits of Section 6.3 were built with it.

17.8 yr is 2 pi x 2.83 yr. The two rules as functions of the period are
tabulated by `calcs/stage12a_rules.py` (output `data/stage12a_rules.txt`,
committed with this file). They agree for long periods, where both tend
to 1; above 17.8 yr the leakage curve is lower by at most 0.025. Between
2.3 and 17.3 yr the leakage curve lets more of the motion through (0.36
against 0.17 at 3 yr, 0.92 against 0.56 at 10 yr): on the model's
companion draws, the mean of L between 3 and 18 yr is 1.66 times the mean
of S (the fitter's own line from the August run, quoted in Section 3).
Below 2.3 yr it lets less through. It reaches zero at 1.98 yr and
oscillates about zero for shorter periods, where the older rule falls in
proportion to the period (0.007 against 0.112 at 2 yr); only in a narrow
window near 1.5 yr does its size reach the older rule's. Paper 1 prints
neither formula and does not say that its two sets of fits differ in this
rule.

The difference was measured once, in August (stage 8L-b;
`data/stage8lb_read.txt`). That run changed the rule alone: its identity
check compared it, at companion fraction zero, with the older-rule cube
of the same eccentricity sector. The amplitude moved by +0.009 and +0.003
(simple family, realizations 31 and 101) and by +0.079 and +0.009
(occupation family); as means over the two realizations, by +0.006 and
+0.044, inside the 0.11 band registered for it. The margins over Newton
moved from +7.8 to +11.4 and from +19.5 to +19.2 (simple), and from +3.4
to +8.4 and from +21.9 to +21.8 (occupation). From those printed values
the two means rose by 1.65 and 2.45, to +15.3 and +15.1. (The notebook
entry of that stage prints +11.0 for the first of these margins; the
output file is the source and has +11.4.)

That measurement does not carry over to Paper 1 as printed, for three
reasons.

1. It predates the October corrections, so it was made on a different
   model.
2. It ran on the eccentricity sector 0.95 to 0.995. The full-sample fits
   of Paper 1 use 0.90 to 0.995.
3. The fit sat somewhere else. In August every cell preferred the
   companion-fraction node 0.10 under either rule, and under the leakage
   curve the wobble scale sat on its lowest node (0.7) in every cell.
   Today every cell prefers 0.20, with the wobble scale at 1.0.

One thing the August pair does show is the direction in which the rule
acts on the companion fraction (`calcs/stage12a_august_pair.py`, output
`data/stage12a_august_pair.txt`, committed with this file). Under the
leakage curve the kinematics cost of the 0.20 node, relative to the 0.10
node, rose by 8.4 to 15.1 over the four cells, and that of the 0.35 node
by 54.4 to 56.0: with each companion moving its star more, the fit wanted
fewer of them. The same script adds those changes to today's costs, as an
illustration and not as a forecast. The 0.10 pin would then cost 0.29 to
0.66 of what it costs today (below one half in three cells) and the 0.35
pin 2.10 to 2.39 times as much. In Paper 1 the amplitude depends strongly
on the companion fraction (zero at 0.35, 0.70 to 0.91 at 0.10), so this is
the channel through which the rule could matter most, and bar B5 reads
it. Today's fit also has a freedom the August fit had used up: it can
lower the wobble scale. So neither the size nor the sign of the change in
amplitude can be predicted from August.

Question: with everything else held fixed, by how much do Paper 1's
full-sample numbers move when the older rule is replaced by the newer one,
and do the sentences Paper 1 writes about that fit remain true?

## 2. What is run

One new mode of the fitter, `LKERF=0.90` (it requires `LKER=1`): the
leakage curve on the eccentricity sector of the full-sample fits
(near-parabolic component from 0.90). The rule is then the only difference
from the mode that wrote the `photow3` cubes. Every grid is that mode's
(among them: amplitude 0, 0.5, 1.0, 1.5, 2.0; companion fraction 0, 0.10,
0.20, 0.35, 0.50, 0.70; and the grids listed above). The two
realizations, the two families and the random streams are the same too:
the rule is a deterministic function of the period and draws no random
number.

The command, run in Git Bash from the repository root, with no other
environment switch of the fitter or of the population code set (the fitter
reads SEL_LEGACY, FPME, WSHAPE, FUNCS, QLAW, ARMTAG, ESEC, WSRV, WSAT,
LKER, LKERF and WTRUTH; `calcs/stage2b_population.py` reads ADAPT):

    FPME=1 LKER=1 LKERF=0.90 py calcs/stage7j_marginal.py full photow 31 101

The mode writes under a tag that no earlier file carries: cubes
`data/stage7j_cube_full_lker90_{seed}_{law}.npy` with their `cubevt`
twins, and the log `data/stage7j_full_lker90.txt`. The August files (tag
`_lker`) are left as they are.

A fresh tag protects the first run only. The fitter saves each cube before
its check runs, reloads any cube it finds under the tag, appends to its
log, and reads finished rows back from that log. So after a failed or
interrupted run every file with `lker90` in its name, cubes and log, is
moved aside under a dated name and kept, and the next run starts from
nothing. Every attempt is entered in the program log (LOG.md) with the
names of the files moved aside. The reader enforces the rule on the log it
is given. It accepts only a log that holds exactly one header line, which
must begin `STAGE 7J-B full seeds [31, 101]:`; exactly one line "seed 31
done" followed by one line "seed 101 done"; exactly one clean line of
check G12A-1 per cell; and no line containing FAIL. The header check shows
the sample and the two realizations and nothing else. The mode is carried
by the tag in the file names. Of the switches the command does not set,
the fitter itself refuses seven under this mode (WSHAPE, FUNCS, QLAW,
ARMTAG, ESEC, WSRV, WSAT). SEL_LEGACY, WTRUTH and ADAPT are covered by
the rule that they are not set, which is checked in the shell before the
run and noted in the program log; a run under SEL_LEGACY would in
addition fail G12A-1, because the older selection does not reproduce the
companion-fraction-zero column of the `photow3` cube.

Wall-clock, on this machine's graphics card (an RTX 5090) with nothing
else running: about 7 hours. The one clean full-sample build of this grid
since the October corrections took 206.7 minutes for a realization with
both families (`data/stage7j_full_photow3.txt`). That log also holds an
entry of 739.6 minutes, which stands before the file's first header line
and which we cannot explain and do not use, and one of 55.1 minutes, short
enough that part of that pass was presumably loaded from disk instead of
being built (the log does not say). A build of the same grid on 92% of
the pairs took 110.1 and 109.9 minutes
(`data/stage7j_anticook_photow3.txt`), so the run may be shorter. The
August run of the leakage curve logged 21.5 minutes per realization; that
was before the October corrections and is no guide. A realization logged
in under 60 minutes is flagged by the reader, because a cube reloaded
from disk shows in the log by its time alone. The reader still prints its
verdict line, but a flagged run is void: nothing is quoted from it, its
files are moved aside as above, and it is run again from nothing. If the
repeat is flagged too, with each realization's time within 10% of the
first run's, the speed is taken as real, both logs are kept, and the
repeat is the run that is read.

## 3. Checks

**G12A-1, in the fitter, stops the run.** With no companions the rule has
nothing to act on. The companion-fraction-zero column of each new cube
must equal the same column of the `photow3` cube: largest absolute
difference at most 1e-9, on the cube and on its transverse-only twin. And
the rule must act where there are companions: on the cube, the largest
absolute difference from the `photow3` cube at companion fractions above
zero must be at least 1.0 in log-likelihood (a value near zero would mean
the mode fell through to the older rule). The fitter's two older identity
checks of this mode (GB0w, GB0e) have no counterpart under the leakage
curve; G12A-1 takes their place and they are logged as skipped. A value
that is not finite anywhere in a new cube fails this check in the fitter,
and a crash of the fitter counts as a failure of it. The reader tests the
presence, the shape and the finiteness of all eight new cubes again before
it reads them.

**G8Lb-2, reported.** The fitter prints the size of the rule on one of its
sets of companion draws (the one it calls slot 1), once per realization,
so twice in a clean run. In August the line read:

    G8Lb-2 kernel magnitude (slot-1 draws): L q25/50/75/90 = [0.895, 1.0, 1.0, 1.0] vs S_legacy [0.478, 1.0, 1.0, 1.0]; mean L/S at P 3-18 yr = 1.66

(the last number is the mean of L divided by the mean of S over those
draws; the August log holds the line four times because that run was
started three times). The reader prints the new lines, how many there
are, and whether they equal this one. A line that differs does not stop
the read and does not enter the verdict: the draws it describes may have
changed with the October corrections. The new line is then given in the
text Paper 1 gains, next to the August one.

**R0 and R1, in the reader, stop the read.**
`calcs/stage12a_kernel_read.py` runs the four scripts whose output Paper 1
prints. It loads each as source text and replaces only the cube loads and
the output files, by string substitutions that must match an exact number
of times. Scripts A and B run whole; of C and D the relevant block runs
under a short header (imports, grids and the line that defines the prior
on the eccentricity index, copied from the script by name).

| | script | what Paper 1 prints from it |
|---|---|---|
| A | `calcs/stage7jz_read.py` | Table 4 row 2 (0.52 / 0.59 at +8.0 / +8.8) and the classification |
| B | `calcs/stage7jz5_eread.py` | row 3, six-node noise grid (0.00 to 0.51 at +0.0 to +7.7) |
| C | `calcs/paper1_figures.py`, the pinned-fraction block | rows 4 and 5 (zero at 0.35; 0.70 to 0.91 at +27 to +32 at 0.10) |
| D | `calcs/stage11e_paperreads.py`, block E1 | row 1, noise inflation up to 1.8 (0.54 to 0.80 at +12 to +21) |

"Read A" below means the output of script A, and so on.

R0: with no cube replaced, the text each script produces must equal its
committed output (`data/stage7jz_read.txt`, `data/stage7jz5_eread.txt`,
the pinned-table line of `data/paper1_figs.txt`, the four lines of
`data/stage11e_paperreads.txt` that carry row 1). R1: with the cube loads
replaced by loaders that return the `photow3` cube, its five-node part,
and that part at zero width, the text must again equal the committed
output. Script A loads its cubes under two older tags (`photow`, the
five-node grid, and `photo`, the same at zero width); R1 is what shows
that those parts of the `photow3` cube give the same text, and so what
allows the measurement to hand script A the same parts of the new cubes.
Both passes were run before this commit and pass, character for
character: `data/stage12a_identity.txt`, committed with this file. That
file carries no date, so `py calcs/stage12a_kernel_read.py identity`
reproduces it (line endings aside). The measurement is the same loaders
pointed at the new cubes.

Three things are computed in the reader itself, in the scripts' own form.

- The read of row 1 per cell, which script D prints without storing. In
  R1 and in the measurement it must reproduce the line script D prints
  for that cell.
- The kinematics cost of pinning the companion fraction at each node, on
  the six-node grid and on the five-node grid. Script C stores this cost
  for the 0.35 pin on the six-node grid, and the reader's value must
  reproduce it to 1e-9, in R1 and in the measurement. No committed script
  printed a cost for the 0.10 pin before this reader.
- The statements of bar B5 (Section 5), read from the variables scripts A
  and B leave behind.

**The self-check of B5, in the reader, stops the read.** Each statement of
B5 encodes a sentence Paper 1 writes today, so each must be TRUE on the
older rule. If one is FALSE there, the statements do not encode the paper
and nothing is measured. All seven are TRUE in the identity output.

Script B carries a check of its own from October, named GE0: its margin
on the five-node grid must differ by at least 2.0 from the value printed
before the October corrections. It was written to show that a cube was
built after those corrections. It is not a check of this stage, because
G12A-1 already ties each new cube to the `photow3` cube. Its status on the
new cubes is printed. If it fails in any cell, script B leaves out its two
summary lines; the per-cell values are still read and used.

## 4. What is read

The reader writes `data/stage12a_kernel_read.txt`. It holds, under the
newer rule next to the older-rule values (amplitude / margin over Newton):

- A, per cell and as means over the two realizations, per family, with
  the script's own classification line. The script classifies on those
  means: a detection if either family reaches an amplitude of at least 0.5
  together with a margin of at least +25; no detection if both families
  stay at or below 0.3 and +10; ambiguous otherwise. It gives no
  classification when the two realizations of a family differ by more than
  0.25 in amplitude. This is called the *deferral rule* below (the
  script's own text calls it the extension rule).
- B, C at 0.10, at 0.20 and at 0.35, and D, per cell, and the range over
  the four cells.
- Read A minus read B, as means over the two realizations, per family.
  Paper 1 prints this difference in Section 4.2 ("ceding 5-7
  log-likelihood units and 0.2-0.3 of the fitted amplitude"; today 0.300
  and 6.50 for the simple family, 0.205 and 4.71 for the occupation
  family, as the reader prints them). No bar reads it: B1 and B3 bound
  the two reads separately, so the amplitude difference can move by up to
  0.22 with both bars passing. It is printed, and the text Paper 1 gains
  restates it.
- The kinematics cost of pinning the companion fraction at each of its
  six nodes, per cell, on both noise grids.
- The seven statements of B5 with the values each was read from.
- The node of the wobble scale with the largest posterior, per cell.
  Paper 1 makes no statement about it and no bar reads it; it is printed
  because a lower wobble scale is one way the fit can absorb the rule.
- The text the four scripts produce under the newer rule, in full.

Shifts are newer minus older, computed from the unrounded values.

Older-rule values the reader reproduces today (the identity output):

| read | simple 31 | simple 101 | occupation 31 | occupation 101 |
|---|---|---|---|---|
| A | 0.439 / +3.60 | 0.602 / +12.49 | 0.491 / +6.38 | 0.697 / +11.16 |
| B | 0.000 / +0.00 | 0.442 / +3.09 | 0.271 / +0.42 | 0.507 / +7.70 |
| C at 0.10 | 0.815 / +30.23 | 0.905 / +31.86 | 0.848 / +30.42 | 0.704 / +27.13 |
| C at 0.20 | 0.000 / +0.00 | 0.442 / +3.09 | 0.271 / +0.42 | 0.507 / +7.70 |
| C at 0.35 | 0.000 / +0.00 | 0.000 / +0.00 | 0.000 / +0.00 | 0.000 / +0.00 |
| D | 0.539 / +12.40 | 0.636 / +21.17 | 0.593 / +17.65 | 0.799 / +20.91 |
| cost of the 0.10 pin, six-node grid | 22.14 | 15.91 | 22.75 | 24.48 |
| cost of the 0.10 pin, five-node grid | 15.85 | 15.91 | 24.77 | 22.87 |
| cost of the 0.35 pin, six-node grid | 36.59 | 30.91 | 37.13 | 35.63 |
| cost of the 0.35 pin, five-node grid | 33.39 | 30.91 | 36.48 | 29.58 |

A as means: 0.521 / +8.05 (simple), 0.594 / +8.77 (occupation); classified
ambiguous; deferral rule silent (the realizations differ by 0.163 and
0.206). Row C at 0.20 equals row B today because every cell's fitted node
is 0.20, so pinning there changes nothing; the two rows separate only if
the fitted node moves.

Paper 1 gives the pin costs as "16-25 units at 0.10 and 31-37 units at
0.35". The second range is that of the six-node grid. The first matches
the five-node grid, and the six-node grid to within a unit. Bar B5
therefore reads both grids.

One property of the estimator matters for the bars. The amplitude grid has
a step of 0.5, and the scripts refine the best grid point with a parabola
only when it is not at the edge. A cell's amplitude is therefore either
exactly 0 or at least 0.25; it cannot move by a small amount away from
zero.

## 5. The bars (fixed before the run)

**WITHIN** needs all five:

- **B1, amplitude.** On read A, the mean over the two realizations moves
  by at most 0.11 in each family. The 0.11 is inherited: it is the bar the
  August stage registered for this same comparison (the lab notebook's
  entry 8L-b), and it is not re-derived here. For scale, the two realizations of one
  family differ today by 0.163 and 0.206.
- **B2, classification.** Read A under the newer rule is still classified
  ambiguous by the script's own line; the deferral rule stays silent; and
  the mean margin over Newton stays at or below +12.5 in both families
  (half the detection threshold of +25), so that Paper 1's sentence that
  this fit falls far short of the threshold remains true. The +12.5 was
  set on 2026-12-02 with the August rises known to us (1.65 and 2.45);
  today's room under it is 4.45 (simple) and 3.73 (occupation), and the
  August rises of the two weaker cells were 3.6 and 5.0. The deferral rule
  has room of 0.087 (simple) and 0.044 (occupation) before it fires. In
  both families realization 31 is the lower cell today, and in August the
  realization-31 cells rose by more than the others, a pattern that would
  narrow the differences. Failing this bar makes the disclosure longer. It
  does not make a claim.
- **B3, the other rows, amplitude.** For B, for C at 0.10, for C at 0.20
  and for D, each end of the amplitude range over the four cells (the
  smallest and the largest) moves by at most 0.11. For C at 0.35 the
  largest amplitude over the four cells is at most 0.11, which with this
  estimator means exactly zero in all four. Two limits of this bar, stated
  in advance. The low end of rows B and C at 0.20 is the exact zero of one
  cell (simple 31), so for that end the bar is a yes or no on whether some
  cell still reads zero. The occupation cell of realization 31 sits 0.42
  in log-likelihood from reading zero as well; if it did, both ends could
  hold while that cell moved by 0.27, and statement T6 of B5 would turn
  false. And a cell inside a range can move by more than 0.11 while both
  ends hold: every per-cell shift is printed, and any above 0.11 is named
  in the text Paper 1 gains.
- **B4, the threshold.** Paper 1 measures its fits against an amplitude of
  at least 0.5 together with a margin of at least +25. In reads A (per
  cell), B, C at 0.10, C at 0.20 and D, no cell changes side of that pair
  of conditions. Under the older rule the four cells of C at 0.10 meet it
  and no other cell does. The closest are D at 0.636 / +21.17 and
  0.799 / +20.91 from below, and C at 0.10 at 0.704 / +27.13 from above.
  A cell of B, C or D crossing would not be a detection (the
  classification is read A's, on the means), but it would change what
  Table 4 shows.
- **B5, the sentences.** Each of the seven statements below is TRUE under
  the newer rule. Each encodes a sentence Paper 1 writes about the
  full-sample fit, as a yes or no the reader computes.

| | Paper 1 says | the statement |
|---|---|---|
| T1 | Section 6.1: the fitted companion fraction is 0.20 and the quoted amplitudes live there | in read A the companion-fraction node with the largest posterior is 0.20 in all four cells |
| T2 | Section 6.1: the amplitude moves by 0.01 to 0.03 as the centre of the companion prior scans the plausible range | in script A's scan at width 0.03, over centres 0.06 to 0.30, the mean amplitude of each family spans at most 0.11; and the script's reading of the curve is not KNEE-REAPPEARS, the label it sets when at either width (0.05 or 0.03) and at any centre up to 0.30 a family's mean amplitude is at least 0.5 together with a mean margin of at least +25 |
| T3 | Section 6.1: the width is demanded, with a posterior probability of 0.90 to 0.98 for a width above zero, localized at 0.1 | script A labels the width as used (CHANNEL-USED: that probability, as a mean over the two realizations, is at least 0.7 in both families) with no flag for the top of its grid, and the width node with the largest posterior is 0.1 in all four cells |
| T4 | Sections 4.1, 4.2 and 9.4: the real sky places 99% or more of the posterior at the top node of the noise grid in three of four cells and 5% in the fourth | in read B the node 3.0 holds more than half of the posterior in exactly three of the four cells |
| T5 | Section 3.3: the fitted near-parabolic weight is 0.20 in every full-sample fit | in read A the near-parabolic weight with the largest posterior is 0.20 in all four cells |
| T6 | Section 6.1: on the six-node grid one realization of the simple family sits exactly at zero | in read B exactly one cell has an amplitude of exactly zero, and it is a cell of the simple family |
| T7 | Section 6.1: sitting at either pin costs the kinematics likelihood 16 to 25 units at 0.10 and 31 to 37 units at 0.35 | the kinematics cost of each of the two pins, in each cell and on each noise grid, lies between half and twice its older-rule value |

  Stated in advance. The statements are tolerances, and four of them are
  wider than the sentences they stand for: T2 allows 0.11 where Paper 1
  prints 0.03, T3 a mean probability of 0.7 where it prints 0.90 to 0.98,
  T4 more than half where it prints 99%, T7 a factor of two. A TRUE
  statement therefore does not mean that the printed value survives. The
  reader prints the value behind every statement, and the text Paper 1
  gains gives the newer-rule value wherever it no longer rounds to the
  printed one, under either outcome. T2: the printed "0.01 to 0.03" is
  itself older than the October corrections (LEDGER.csv, row
  `bin-7jz-width`); on today's cubes the spans are 0.013 and 0.000, and
  the text Paper 1 gains restates the range under either outcome. T2 also
  carries a margin clause of its own, through KNEE-REAPPEARS: the pair
  (0.5, +25) on a family's means anywhere along the scan, where B2 reads
  the margin under the companion prior itself only. With today's mean
  amplitudes at 0.52 and 0.59, that clause is in effect a condition on
  the margin along the scan. Script A's label for a flat curve
  (FLAT-PRESERVED) requires in addition that no mean margin along the
  width-0.03 scan exceeds +10; today's largest are +8.05 and +8.77, so
  that label can turn to INTERMEDIATE through a rise of 1.95 or 1.23 in
  the margin alone. INTERMEDIATE does not make T2 false; the label is
  printed. T3: if the deferral rule fires, script A gives no label and T3
  is false. T4: the four values are printed, with the number of cells at
  0.985 or more (the value that prints as 99%); today they are 0.998,
  0.045, 0.986 and 0.997. T7: the factor of two is a convention chosen
  here, before the run. It is wide for the sentence it protects, and it
  would still fail on the August pattern (Section 1).

Anything else is **OUTSIDE**.

What each outcome does:

- WITHIN: Paper 1 gains a short paragraph. It says that the full-sample
  fits use the older rule and the stratified fits the leakage curve, gives
  the measured shifts of amplitude and margin for each read, gives the
  older and the newer value behind each statement of B5, names every cell
  that moved by more than 0.11, and names what was not re-measured
  (Section 6). Paper 1's printed full-sample numbers stay as the
  older-rule values and are labelled as such. Where a newer-rule value no
  longer rounds to the printed one, the paragraph gives it beside the
  printed one; the stale range of T2 is corrected to today's older-rule
  value.
- OUTSIDE: a logged correction (number 25 in Paper 1's Appendix A). The
  full-sample rows of Table 4 and the sentences of Section 6.1 that carry
  them are printed under both rules, with the leakage-curve values as the
  operative ones, because that rule is the derived one and the stratified
  fits already use it. Every statement of B5 that turned false is
  rewritten to what the newer rule gives. If the classification changed,
  the correction says so in its first sentence. If the deferral rule
  fired, script A gives no classification under the newer rule: Paper 1
  then prints the older-rule classification, labelled as such, says that
  the two-realization read is not settled under the newer rule, and two
  further realizations (202, 303) under both rules become a separately
  registered follow-up. The correction also lists every place where
  Paper 1 would then set a leakage-curve number beside an older-rule one
  (the list of Section 6, first of all the mock skies, whose "0-31%"
  stands against the real sky's "99% or more in three of four"). Each such
  comparison is labelled as mixed, and the older-rule value stays printed
  beside it until the other side has been re-run under its own
  registration.

In both outcomes the two probabilities this program keeps on record (that
the anomaly is real, 35%; that the proposed mechanism causes it, 8%) do
not move. They move only by the table fixed in DR4.md Section 9A before
the Gaia DR4 release, and this is not a DR4 result; the author decides
afterwards whether anything else follows. Nothing changes for the DR4
companion test, which computes under both rules.

If G12A-1, R0, R1, the self-check of B5 or one of the reader's checks of
the log and the cubes fails, nothing is quoted. When a comparison of R0
or R1 fails, when a statement is FALSE in the self-check, or when
anything fails in the measurement, the reader writes what it had printed,
with the failure, and no verdict. If the reader stops on a program error
inside the identity passes or the self-check, it writes no file; that
counts as a failure too. The failure is diagnosed, and any repair is an
amendment committed alone before a re-run.

Expected outcome, stated before the run with low confidence. The mean
amplitudes probably move little, as in August. The companion fraction is
where we expect the rule to show: if the 0.10 node comes closer to the
fitted 0.20, as the August pair suggests, T7 fails first and T2 can follow
(a prior centred low would then pull the fit to 0.10, where the amplitude
is high). Rough probabilities, not exclusive of each other: B5 fails 0.80
(T7 0.75); B2 fails 0.30; B3 fails 0.30; B1 fails 0.20; B4 fails 0.20;
the deferral rule fires or the classification changes 0.15. WITHIN: 0.15.

## 6. What this does not measure

Every other number of Paper 1 that was computed with the older rule stays
on that rule. The older rule is written into the fitter and into the
scripts that build on its population draws. Among Paper 1's results they
cover:

- the velocity-only and two-dimensional pair of Section 7 (Figure 4). The
  new transverse-only cubes are stored, because the fitter writes them,
  and are not read: this stage has no reader for them that passes an
  identity check against a committed output;
- the fit of the removed subsample and the step of the velocity profile in
  Section 9.3;
- the mock skies of Sections 4.1, 4.2 and 9.4, and the injection and
  recovery tests of Section 6.1, which generate and fit under the same
  rule;
- the Newtonian skies of Section 6.3 that "return amplitudes of exactly
  zero through the full fitter": the fitter generates them with the older
  rule written into that block, whatever the mode;
- the two alternative shapes of the width that Section 4.2 reports as
  having failed their acceptance bars (`calcs/stage7jz6_widthshape.py`);
- the model side of the median statistic (Section 6.4);
- the model expectation of the perpendicular census (Section 8;
  `calcs/stage11g_censusmatched.py` on the machinery of
  `calcs/stage7kb_census.py`).

Also not measured:

- The converse (the stratified fits under the older rule). They stay on
  the leakage curve.
- The eccentricity-sector difference between the full-sample and the
  stratified fits. Its size in the corrected model would need a corrected
  cube at 0.95, which does not exist.
- Both model curves of Figure 1. They are drawn with the leakage curve
  and the sector from 0.95, at a configuration fitted with the older rule
  and the sector from 0.90.

The paragraph or the correction names all of these as not re-measured.

## 7. Files

Committed together, before the run:

- `PREREG-P1-TRANSFER.md`: this file.
- `calcs/stage7j_marginal.py`: the `LKERF` option and check G12A-1. The
  default mode and the August `LKER=1` mode are unchanged.
- `calcs/stage12a_kernel_read.py`: the reader.
- `data/stage12a_identity.txt`: its identity passes and the self-check of
  B5 on the existing cubes.
- `calcs/stage12a_august_pair.py` and `data/stage12a_august_pair.txt`:
  the August pair's pin costs (context for Section 1; no bar reads them).
  The script needs four archival cubes of August that the repository does
  not carry (tag `esec`, 4 MB each).
- `calcs/stage12a_rules.py` and `data/stage12a_rules.txt`: the two rules
  against the period (context for Section 1; reads no data).

After the run: `data/stage7j_full_lker90.txt` (the build log with the
lines of the checks), the eight new cubes, and
`data/stage12a_kernel_read.txt` (the read and the verdict), with one line
in the program log (LOG.md).
