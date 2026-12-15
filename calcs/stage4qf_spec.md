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
