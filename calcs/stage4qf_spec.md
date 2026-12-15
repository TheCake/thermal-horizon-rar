# Stage 4QF: three checks of the method behind the limit of Paper 1 (plan, written before any run)

Written 2026-12-15, before any script of this stage exists and before any number of it is read.
EDR3 only: the 14,071 pairs of Paper 1 on velocities with the turn of the axes removed (switch
T3_ROT=1 of calcs/dr4_t3_loader.py) and the stratified model tables of tag c20 (stage 4QE, ceiling
term 2.0). No DR4 table is read and no archive is asked. Nothing here is a registered test of the
DR4 plan and no credence moves by it. What it can change is the wording of Paper 1 (draft 0.22):
whether the stratified result may be called a limit, and with which numbers.

Quantities (per family and realization, read with the readers of Paper 1 as run by
calcs/stage4qe_reads.py with S4QE_STRATA=c20):
- E: the pooled exclusion of amplitude 0.5 on the clean strata over the measured companion prior,
  -(lnZ(0.5) - lnZ(0)). Present values: 20.67, 30.74 (simple family, realizations 31 and 101) and
  12.14, 25.90 (occupation family). The paper prints "12-31".
- E10: the same at the companion fraction 0.10. The paper prints "4.5-18".
- A: the marginal amplitude of the clean strata. The paper prints "0.00-0.01".

## Part A. More realizations of the model population (GPU)

Why: the paper's ranges are ranges over two realizations per family, and the two differ by 10.1
and 13.8 units in E, as much as the weakest value itself.
What: four more realizations (seeds 202, 303, 404, 505) of the stratified fits (stages 9I and 9J,
both families, the configuration of tag c20, eccentricity cell pinned at the values all four
present cells have, eta 1.05 and near-parabolic weight 0.30), read on corrected velocities.
Before them: realization 31 of the simple family run through the same path must return the c20
table in every bit; if it does not, nothing else of part A is run.
Cost: 22 + 14 minutes per cell as measured on 2026-12-14, so 4.8 hours for the four realizations
and 36 minutes for the identity cell.
Read: E, E10, A, the weakest clean stratum and the power test of the fine scan, for all twelve
family-realization cells (four present, eight new); mean and standard deviation per family.
Lines (fixed now):
- HOLDS: every one of the twelve E is at least 5 and every A is at most 0.05.
- WEAKENED: at least one E lies between 0 and 5, none below 0.
- FAILS: at least one E is below 0 (that realization prefers amplitude 0.5 or more).
- For the converted rate, separately: E10 HOLDS if all twelve are at least 2; NOT ESTABLISHED if one
  lies between 0 and 2; FAILS if one is below 0.
- Four further realizations (606, 707, 808, 909) are run only if the smallest of the twelve E lies
  between 5 and 10; otherwise the six stand.
My statements, with probabilities: E HOLDS 0.60, WEAKENED 0.30, FAILS 0.10. E10 HOLDS 0.50. The
power test fails in at least one of the eight new cells 0.50. The four further realizations are
needed 0.35.

## Part B. The component of the pair velocity that is free of the depth term (CPU)

Why: of the three geometric terms the depth term (the two stars at different distances, one
distance used for both) cannot be removed pair by pair and is the largest at wide separations. It
points along the pair's systemic tangential velocity. The component of the relative velocity
perpendicular to the systemic motion therefore does not carry it.
What: for every pair the relative velocity with the turn of the axes removed and the
radial-velocity term removed where the catalogue has a radial velocity, split into the component
along the systemic proper motion (mean of the two stars, in the common frame) and the component
perpendicular to it; each scaled as in Paper 1. R_par and R_perp are the ratios of the medians of
the absolute scaled component, 6-30 kAU over 0.2-2 kAU; D = R_par - R_perp, with a paired
bootstrap over pairs (2,000 draws).
First, before D is computed on the wide pairs: the size of D that the depth term predicts, D_inj,
by injecting the term into the close-pair template with the sample's own geometry (the method of
stage 4QC), and the bootstrap error of D from the sample size alone. Both are printed and the
script stops; the wide-pair statistic is read in a second invocation.
Identity: with no split the script must return the ratio of medians 1.0600 of stage 4QE.
Lines (fixed now):
- DEPTH SHOWS: the 95% interval of D excludes 0 and D is at least half of D_inj.
- NO DEPTH AT THE PREDICTED SIZE: the 95% interval of D lies below D_inj.
- UNDECIDED otherwise. If the predicted D_inj is smaller than 1.5 times the bootstrap error of D,
  the check is POWER-LIMITED and is reported as that whatever D comes out.
Also printed, as description only: R_perp with its interval beside the 1.060 of the full vector.
My statements: POWER-LIMITED or UNDECIDED 0.75; DEPTH SHOWS 0.15; NO DEPTH 0.10.

## Part C. Synthetic skies read by the same readers (CPU)

Why: the stratified fits under the leakage curve have been run on the real sky only. A claim of
exclusion needs the rate at which the same reader returns an exclusion when the amplitude is
truly there.
What: mock skies drawn from the c20 stratified tables (multinomial at the real counts of every
stratum and separation bin) at the truths amplitude 0 and amplitude 0.5, each at the companion
fractions 0.10, 0.20 and 0.35, the other nuisances at the nodes the real sky prefers in that cell;
200 skies per truth and cell. Each sky is read twice: with the tables of the realization it was
drawn from, and with the tables of the other realization of the same family (this second read
contains the difference between realizations).
Identity: the reader applied to the expectation (not a draw) of a truth must put the largest
posterior on that truth's amplitude node.
Lines (fixed now), on the skies with a true amplitude of 0.5:
- CALIBRATED at a companion fraction: E reaches 12 (the weakest value the paper prints) in at most
  5% of skies, in both reads.
- NOT CALIBRATED at that fraction: more than 5% in either read. If only the cross-realization read
  fails, the difference between realizations manufactures exclusions.
The same for A: a marginal amplitude of at most 0.01 in at most 5% of the skies with a true 0.5.
Printed as description: the distribution of E, E10 and A on the skies with a true amplitude of 0.
My statements: CALIBRATED at 0.20 and 0.35, 0.80; CALIBRATED at 0.10, 0.40 (I expect the prior to
pull the fit toward more companions and less amplitude there).

## What each outcome means for the paper

- A HOLDS, C CALIBRATED at all three fractions: the stratified result may be called a limit over the
  measured companion prior, quoted as a mean with its spread over realizations.
- C NOT CALIBRATED at 0.10, or E10 NOT ESTABLISHED: the paper leads with the companion-fraction
  ladder and says that at the converted rate the amplitude 0.5 is disfavoured, not excluded.
- A WEAKENED or FAILS: the word limit is withdrawn from the abstract and the title is reconsidered.
- Part B changes no wording about the limit; it decides how the geometric terms are described and
  whether the perpendicular component becomes the velocity definition of later work.

A fourth check (the companion population of the clean strata filtered by a simulated quality
flag) needs a new model term and gets its own dated addition to this file before it is run.

## Addition, 2026-12-15 06:58 UTC: Part D, the nuisances at the end of their grids (plan, before any run)

Found by part C (output data/stage4qf_synth.txt, read on 2026-12-15): at the nodes the real sky
prefers on the clean strata, nuisance axes of the stratified tables sit at an end of their grids in
all four cells. The wobble scale factor KW is at its lowest node (0.7 of 0.7, 1.0, 1.4); the share
of unbound pairs FF at its lowest (0.05 of 0.05, 0.10); the second noise width WS at its highest
(0.045 of 0, 0.045); and the posterior mean of the noise factor FPM in the cleanest quartile is
2.97-2.99 on a grid that ends at 3.0, as the paper prints. A fitted quantity at the end of its grid
may hide a preference beyond it, and the stratified result has not been read with these ends lifted.

This part replaces the fourth check announced above (the companion population of the clean strata
filtered by a simulated quality flag). The wobble scale factor is the model's own handle on how
much companion motion the clean strata carry; lifting its lower end is the direct test of whether
the quality cut has removed more of that motion than the templates allow. The filter itself is
built only if this part shows the need.

What: for realization 31 of both families (the occupation cell is the weakest the paper prints,
E = 12.14), one axis at a time, the stratified fits with that axis extended by two nodes beyond
its end and everything else as in tag c20:
- KW: 0.35 and 0.5 added below 0.7.
- FPM: 3.6 and 4.2 added above 3.0.
- WS: 0.07 and 0.10 added above 0.045.
- FF: 0.0 and 0.02 added below 0.05.
Order: KW, FPM, then WS, FF. Identity before each axis is read: the extended table restricted to
the old nodes equals the c20 table in every bit.
Read on corrected velocities: E, E10, A, and the posterior of the extended axis on the clean
strata (for FPM per clean stratum).
Cost: not measured. If the time grows with the number of nodes it is at most 60 minutes per cell
and axis, so at most 4 hours for KW and FPM and 4 more for WS and FF; the first cell gives the rate.
Lines (fixed now; per axis and cell):
- RESOLVED: the two added nodes together hold less than 0.20 of the axis' posterior, or its maximum
  is at a node with a neighbour on both sides; and E moves by less than 3 units and A by less than
  0.02.
- CARRIED: the outermost added node holds 0.50 or more. The end was hiding a preference; no third
  extension is run in this stage and the paper says that the axis is open on that side.
- BETWEEN otherwise, reported with its numbers.
- Whatever the line: the result WEAKENS under that axis if E falls below 5 or A rises above 0.05 in
  a cell, and FAILS under it if E falls below 0.
My statements: under KW the added nodes hold at least 0.20 in at least one cell, 0.60; E falls by
more than 3 in at least one cell under KW, 0.40; the result WEAKENS under KW, 0.20. Under FPM the
added nodes hold at least 0.20 in a clean stratum of at least one cell, 0.70; E moves by more than
3 in either direction under FPM, 0.30. WS and FF: no change of E beyond 3 in any cell, 0.70.

## Addition, 2026-12-15 07:08 UTC: two definitions of Part D made exact (before any run of Part D)

No fit of Part D has been run and no extended table exists. Preparing the reader showed two places
where the lines above can be read in more than one way. They are fixed here.

1. Which posterior of the noise factor FPM. The 2.97-2.99 quoted above is the posterior mean of a
   stratum fitted alone, as the paper prints it. The exclusion E is read from the joint fit of the
   clean strata, in which the noise factor of a stratum has another posterior. The lines of Part D
   for FPM are applied to the posterior of each clean stratum IN THE JOINT FIT, because that is the
   fit E comes from; the posterior of each stratum fitted alone is printed beside it as description.
2. The line RESOLVED. Its clause on a maximum with a neighbour on both sides is withdrawn: as
   written it could be met while the added nodes hold most of the posterior. The lines are now:
   - RESOLVED: the two added nodes together hold less than 0.20 of the axis' posterior, and E moves
     by less than 3 units and A by less than 0.02.
   - BRACKETED: the two added nodes together hold 0.20 or more, the outermost added node holds less
     than 0.50 and the largest posterior is not on it. The preference lay beyond the old end and
     is contained by the extended grid; the values of E, E10 and A on the extended grid are then the
     values for that axis.
   - CARRIED: the outermost added node holds 0.50 or more, or the largest posterior is on it.
   - WEAKENS and FAILS as written above, whatever the line.
My statements above are unchanged. One fact seen while the reader was prepared, on the tables of
tag c20 and before any extension: in the cell of realization 31 of the simple family the wobble
scale factor has all of its posterior on its lowest node 0.7.

## Addition, 2026-12-15 15:10 UTC: the outcome of parts A, B and C, and of part D for KW and FPM

Runs: part A, identity cell 06:18 to 06:56 UTC (every shared array equal to the c20 table, largest
difference exactly 0), four realizations 06:57:18 to 11:56:54 UTC; parts B and C on the CPU in the
morning; part D for KW and FPM 11:57:08 to 15:05:34 UTC (identity on the old nodes exactly 0 for
both axes). Part D for WS and FF is running as this is written and gets its own addition.
Outputs: data/stage4qf_realizations.txt, data/stage4qf_depthfree_forecast.txt,
data/stage4qf_depthfree.txt, data/stage4qf_synth.txt, data/stage4qf_edges.txt. The reader of part D
was brought in step with the addition of 07:08 UTC (the line BRACKETED) before this outcome was
written and prints two further posteriors as description; no number of its first print changed.

### Part A: six realizations per family

| | simple family | occupation family | draft 0.22 prints |
|---|---|---|---|
| E, measured companion prior | 25.8, sd 3.5 (20.7 to 30.7) | 17.3, sd 5.9 (11.6 to 25.9) | 12-31 |
| E10, companion fraction 0.10 | 17.6, sd 2.9 (13.0 to 21.1) | 9.1, sd 4.2 (3.9 to 13.6) | 4.5-18 |
| A | mean 0.020 (0.000 to 0.073) | mean 0.019 (0.000 to 0.078) | 0.00-0.01 |

By the lines: every one of the twelve E is at least 5 (smallest 11.55), but A is above 0.05 in two
cells (0.073, simple 404; 0.078, occupation 303). The plan asked for both under HOLDS and named no
line for an exclusion that holds with an amplitude above the mark: NONE OF THE THREE lines applies,
which is a gap in the plan and is reported as HOLDS not met. E10 HOLDS (smallest 3.85). The rule
asks for no further realizations. The power test passes in all eight new cells (one of them
recovers 0.20 from the injected 0.3); of the twelve, one fails, the cell of draft 0.22. The weakest
single clean stratum of a cell runs from -0.18 (occupation 404, third quartile) to 6.60; it is at
least 5 in three of twelve cells.
My statements: E HOLDS 0.60, not met by the letter; E10 HOLDS 0.50, met; the power test fails in a
new cell 0.50, no; further realizations needed 0.35, no.

### Part B: the component free of the depth term

Forecast, before the wide pairs were read: D_inj = 0.026 at the main setting of stage 4QC
(0.018 to 0.027 over its settings); error of D from the sample size alone 0.048. So the check is
POWER-LIMITED under every setting. Read: R_par 1.070 (95% 1.013 to 1.125), R_perp 1.071 (0.996 to
1.140), D = -0.001 (-0.088 to +0.090); on the pairs with a usable radial velocity D = -0.004
(-0.109 to +0.101). Line: POWER-LIMITED; UNDECIDED. The sample cannot tell D = 0 from D = 0.026.
Description: at 20-50 kAU (214 pairs) the median of the parallel component is 0.409 and of the
perpendicular one 0.348. My statement (POWER-LIMITED or UNDECIDED 0.75): met.

### Part C: synthetic skies

Identity: the path returns the committed E, E10 and A of the four cells to every printed digit;
on the expected histogram all 24 truths peak at their own amplitude node. On the skies with a true
amplitude of 0.5: E reaches 12 in 0 of 200 skies in every one of the 24 rows (four cells, three
fractions, both reads), and A is at most 0.01 in none; the highest 95th percentile of E is +2.37
and the medians run from -6.7 to -32.3. Lines: CALIBRATED at the companion fractions 0.10, 0.20 and
0.35, for E and for A. My statements: CALIBRATED at 0.20 and 0.35 (0.80), met; at 0.10 (0.40), met
although I gave it less than one half.
Description, skies with a true amplitude of 0. Read with their own tables: median E 19.3 to 23.3
(simple) and 14.2 to 16.5 (occupation), median A 0.000 to 0.003. Read with the tables of the other
realization: median E 9.7 to 17.1 and 6.0 to 9.2, E at least 12 in 0.36 to 0.79 and 0.18 to 0.33 of
the skies, median A 0.10 to 0.17. So the difference between two realizations of the model lowers E
by 5 to 10 units and lifts the amplitude of a sky that has none.

### Part D, KW and FPM (realization 31, both families)

KW, the wobble scale factor, extended below 0.7. The whole posterior moves to the added nodes
(0.46 on 0.35 and 0.54 on 0.5 in both families; nothing on 0.7 or above). Line: BRACKETED. E rises
from 20.67 to 36.18 (simple) and from 12.14 to 25.43 (occupation); E10 does not move (13.00 to
13.03; 4.47 to 4.50); A stays at 0.001 and 0.003; the companion fraction stays on 0.20. The clean
strata ask for about half the companion motion of the templates, and with it the exclusion grows.
Neither WEAKENS nor FAILS.
FPM, the noise factor, extended above 3.0. In the joint fit the first and third quartiles put 0.65
to 0.91 of their posterior on the new end 4.2 in both families (posterior means 3.98 to 4.14;
fitted alone 3.93 to 4.16). Line: CARRIED: the axis is open on that side. E hardly moves (20.67 to
19.79; 12.14 to 11.66) and E10 rises (13.00 to 19.50; 4.47 to 11.38), but the amplitude does not
stay at zero: A goes from 0.006 to 0.174 in the simple family, where the amplitude posterior is
0.19 on 0, 0.69 on 0.2 and 0.12 on 0.3, and from 0.002 to 0.045 in the occupation family (0.79 on
0, 0.16 on 0.2, 0.04 on 0.3). With it the companion fraction moves from 0.20 to 0.10 (0.96 and
0.81 of its posterior). By the line the result WEAKENS under FPM in the simple family (A above
0.05).
My statements: under KW the added nodes hold at least 0.20 (0.60), yes; E falls by more than 3
under KW (0.40), no, it rises by 13 to 16; WEAKENS under KW (0.20), no. Under FPM the added nodes
hold at least 0.20 (0.70), yes; E moves by more than 3 (0.30), no. That the amplitude leaves zero
under FPM I had not stated either way.

### What this means for the wording of Paper 1, by the plan's own section (nothing is edited here)

- The exclusion of an amplitude of 0.5 or more held in every read of this stage: twelve
  realizations (11.6 to 30.7), the synthetic skies (never returned when the amplitude was there),
  and with the ends of KW and FPM lifted (11.7 to 36.2).
- The statement that the clean strata prefer zero amplitude did not hold: across realizations A
  reaches 0.08, and with the noise factor free above 3.0 one family prefers 0.2 while the noise
  factor itself is still at the end of the grid. "0.00-0.01" and "two to three times formal" both
  rest on the grid ending at 3.0.
- The two-point ranges of draft 0.22 are to be replaced by means with their spread over six
  realizations, and the per-stratum statement by its range (-0.2 to 6.6).

## Addition, 2026-12-15 18:19 UTC: the outcome of part D for WS and FF

Runs 15:09:02 to 18:17:32 UTC; identity on the old nodes exactly 0 for both axes. Output:
data/stage4qf_edges_all.txt (all eight cells of part D; the four of KW and FPM as in
data/stage4qf_edges.txt). Realization 31, both families.

WS, the second noise width, extended above 0.045. The posterior goes to the new end: 0.90 (simple)
and 0.95 (occupation) on 0.10, the rest on 0.07, nothing on the old nodes. Line: CARRIED; the axis
is open on that side. E rises from 20.67 to 28.89 and from 12.14 to 18.18; the companion fraction
moves wholly from 0.20 to 0.10, so E10 equals E (28.89 and 18.18, from 13.00 and 4.47); A stays
near zero (0.013 and 0.003; the amplitude posterior has 0.93 and 0.99 on zero). Neither WEAKENS
nor FAILS.
FF, the share of unbound pairs, extended below 0.05. The posterior is 0.53 on 0, 0.37 on 0.02 and
0.10 on 0.05 in both families. By the line CARRIED, since the largest share is on the outermost
node; that node is zero, below which the share cannot go, so this end is closed by its meaning.
E, E10 and A hardly move (E 20.63 and 11.95; E10 12.09 and 3.42; A 0.004 and 0.001).
My statement (WS and FF: no change of E beyond 3 in any cell, 0.70): not met; under WS E rises by
8.2 and 6.0.

Part D as a whole, four axes: the exclusion of an amplitude of 0.5 is at least 11.7 in all eight
extended cells and grows under two axes. Three of the four ends were hiding a preference (KW
bracketed at 0.35-0.5; FPM and WS still at their new ends). The two noise axes do different things
to the amplitude: with the noise factor free the simple family prefers 0.2; with the second width
free both families stay on zero. In both cases the companion fraction moves from 0.20 to 0.10.
What the amplitude does when both noise axes are free together, and far enough to be bracketed,
has not been run.
