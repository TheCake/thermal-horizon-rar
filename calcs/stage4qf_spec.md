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
