# PREREG-DR4-T3T4: Tests 3 and 4 of the DR4 plan, on the frozen EDR3 pairs

## 0. Status

Committed alone and pushed on 2026-12-08; the commit and the push time are
on record at GitHub. At that time this program had queried
no Gaia DR4 table, row counts included. It had read the release
documentation and papers (records DR4-T0-READING.md, DR4-T0-PAPERS.md
and their dated additions), which hold catalogue-wide counts but no row
of our stars, and it knew every EDR3 result of Paper 1
(papers/paper1_wide_binaries.md, draft 0.21).

DR4.md §9A leaves "the DR4 sample definitions of Tests 1 to 7. Each is
locked in its own registration before any DR4 kinematics are read, and
until then its rows cannot fire." (L821-823). §9B adds that "no DR4
table is queried, row counts included, before the registrations of
Tests 3 and 4 are committed and pushed." (L1114-1116). This file is
that registration. It only fixes what §9A and §9B leave open; where it
seems to differ from them, they govern; it may be stricter than they
are, never weaker. A change to it is a dated
amendment, committed alone before the data it concerns are read.

Terms. A *cell* is one boost family (simple or occupation; `simple`,
`BE` in the code) at one population realization (seeds 31, 101), as in
Paper 1 (L129). A *node* is a grid value; a parameter is *pinned* when
fixed at one node. The *clean strata* are the three cleaner quartiles
of astrometric quality fitted together. The *transfer rule* is the
share of a hidden companion's orbital velocity that survives in a
proper motion (Paper 1 L131). A *co-read* is a number reported beside
the result that never decides a letter. A letter *fires* when its
conditions hold, and it then moves the credence by the amount DR4.md
9A.4 signed for it; a gate *vetoes* a letter when the letter may not
fire whatever the data say; an outcome with no letter is *unnamed* and
moves nothing. UNRESOLVED-CARRIED and POWER-FAIL are outcomes of Test
0, the companion census (DR4.md 9A.3). Two rules of 9A.3 are used by
number: rule 4, "A stopped test, a test whose own power gate fails, an
unnamed outcome and an instrument that is not built each contribute
0." (L767-768), and rule 7, quoted in Section 4.

## 1. Sample and counterparts

The sample is the frozen list of 14,071 EDR3 pairs (28,142 stars) of
Paper 1, data/dr4_t0_ids.csv (tracked; SHA-256
1d06e423bdb6e121e442bb53fd36d18db19c8cb8f5579b71bbdce46a9af97ac5). The
mask is
read from that list, never recomputed from DR4 values. Separation,
parallax, masses, photometry, radial velocities and chance-alignment
probability keep their EDR3 catalogue values (Zenodo 4435257). Only
proper motions, their errors and the quality statistic come from DR4.

Counterpart of a star (no counting rule exists to refer to, §9B item
1). The EDR3 position (J2016.0) is moved to J2017.5 with the EDR3
proper motion. A candidate is a row of all_source_astrometry with
astro_pipeline = 3 (the single-star solution of the astrometric
pipeline, AGIS) within 60 mas (the release's own probable-match
distance, Doc 21.2 in DR4-T0-READING.md L723-726) whose G minus the
EDR3 G lies between -0.25 and +0.35 mag, limits included (the window
of the same source, DR4 minus DR3). A row without G is a candidate by
position alone; such candidates and counterparts are counted in the
report. The counterpart is the candidate if
there is exactly one. No
DR4 proper motion and no EDR3-to-DR4 proper-motion comparison enters:
the release's match table moves positions with a DR4 proper motion that
about 3.5 million sources with binary solutions lack in gaia_source,
and 68.9% of our stars move fast enough for that to remove their match
(DR4-T0-READING.md L756-782; data/dr4_t0_sample.txt).

A star with no candidate, with several, or without a six-parameter
solution in its row (astrometric_params = 95, DR4-T0-PAPERS.md L559;
fallback in Section 2), is unmatched, and its pair is lost; lost
pairs are published per separation bin and per EDR3 RUWE quartile. The
both-ways rule of §9A.3 ("counted once as a companion host and once as
a non-host", L800-801) serves the companion census, which §9B removed;
a pair without a proper motion has no kinematic second way. If more
than 5% of the 14,071 pairs are lost, the unmatched and those with a
null quality statistic (Section 3) taken together (5% is about twice
what the release's 98.76% probable-match rate, Doc 21.3, loses for two
random stars), Test 3 stops (Section 12). The label counts of §9B item 6 are reported for
these counterparts and also, as §9A.5 words it, for "the release's own
cross-identification" (L944); the difference is published.

## 2. DR4 columns and the two pulls

Every star takes its AGIS solution, also where gaia_source adopted
another one: "the original AGIS solution is always available in the
all_source_astrometry table, using the selection astro_pipeline=3"
(Doc 4.4.3, DR4-T0-READING.md L1987-1988). No pair is removed or
conditioned on by companion label. This is option (b) of DR4.md §6.1
with one estimator for every star, avoiding the binarity-selected
parent of option (a) (L426-432).

Pull A (no proper motion, no parallax): source_id, ra, dec, ref_epoch,
astro_pipeline, astrometric_params, quality_flag, pmra_error,
pmdec_error, pmra_pmdec_corr, ruwe, astrometric_gof_al,
visibility_periods_used, unreliable_astrometry, blended; from
gaia_source by source_id, phot_g_mean_mag and astrometry_origin. Then:
match, lost-pair count, strata, noise pools, firewall and mock gates on
the real DR4 errors (Sections 10, 11). Pull B, only if all pass: pmra,
pmdec, parallax of the same rows. The label counts of Section 1 take
two further lookups after pull A, with no kinematic column: the rows
of the release's match table for the 28,142 EDR3 identifiers
(identifiers, distance, magnitude difference, its two flags), and the
solution type of the counterparts in the non-single-star tables.

Column facts only the table can show, with the fallback fixed now: no
G in all_source_astrometry, G from gaia_source, else position alone;
no row of pull A with astrometric_params = 95, a row is six-parameter
if its pmra_error and pmdec_error are not null; ruwe null, Section 3; quality_flag > 0,
kept and counted; correlations pulled and unused, as in Paper 1;
unreliable_astrometry and blended, no cut, counted. DR4 parallax: co-read.
If the archive cannot join all_source_astrometry by position, the rows
are found through gaia_source positions within 1 arcsec and their AGIS
rows taken by identifier; the 60 mas and the G window are then applied
to the AGIS rows as above (calcs/dr4_t3_build.py recomputes the
distance in either case).

## 3. Quality statistic and strata

The DR4 quality statistic (L833-834) is the ruwe of the AGIS row, the
larger of the pair's two values. Quartile edges are the 25th, 50th and
75th percentiles over the kept pairs (matched, statistic not null),
with the inequalities
of the `QMASKS` block of calcs/stage9i_finealpha.py. "Companion labels never define
the clean strata." (L823): a null ruwe is never routed by the star's
astrometry_origin. A pair with a null ruwe in either AGIS row is dropped
and counted lost (Section 1). If more than 1% of the matched pairs are
lost this way, ruwe is not used at all: every pair takes
astrometric_gof_al (pair maximum), and a pair null there too is
dropped and counted lost. Co-read: EDR3 quartile membership.

## 4. The two-epoch model

The pairs were selected on EDR3 proper motions and are measured with
DR4 ones, so the model carries two velocities per simulated pair from
the same wide orbit and companions (calcs/stage7j_marginal.py, mode
`T3MODE=two`, commit 1c4608a).

- Selection: the EDR3 expression unchanged: baseline 2.83 yr (the 34
  months behind EDR3, Paper 1 L131), EDR3 errors, ceiling 2.106 km/s
  kAU^0.5 plus twice the per-axis error (calcs/stage9i_finealpha.py
  L23-28; Paper 1 correction 22), precision cut 0.03 km/s on EDR3
  errors. A model pair is kept if its selection velocity passes.
- Observation: baseline T = 5.28 yr ("cover 1927.8 days or 5.28 yr",
  aa62345 p. 3, DR4-T0-PAPERS.md L1221; "T=1928 days", Doc 4.1.6,
  DR4-T0-READING.md L1935); DR4 formal errors of the same real pair the
  noise pool draws. The fitted histogram holds observed velocities of
  kept pairs; velocities outside its range are counted in its edge
  bins, in data and model alike, as in Paper 1's code, and the counts
  outside are published (EDR3: 18 of the 14,071 pairs).
- Transfer rule at T: leakage L(u) = 3(sin u - u cos u)/u^3, u = pi T/P
  (Paper 1 L131), sign kept; older rule min(1, P/(17.8 yr x T/2.83 yr)).
- Epoch advance: the companion direction turns by 2 pi DT/P, DT the
  shift between the mid-epochs of the two spans: DT = 1.43 yr, from
  25 July 2014 to 28 May 2017 (EDR3, calcs/dr4_t0_scans.py L109) and
  11 October 2014 plus 1927.8 d (DR4, aa62345 p. 3), printed by
  calcs/dr4_t3_epochs.py (data/dr4_t3_epochs.txt). DT = 0: co-read.
  The advance matters: without it the expected log-likelihood changes
  by up to 23 to 26 units, the largest value over the grid, reached at
  a companion fraction of 0.35 (data/dr4_t3_sens.txt; Section 15).
  Two checks of the single value, on models only. The shift of the
  mean observing epoch, forecast star by star from the scanning law,
  has a mean of 1.45 yr and an rms of 0.38 yr (calcs/dr4_t3_dtstar.py);
  drawn per pair, it changes the correlation between the two wobble
  contributions by 6% of the step from DT = 0, about 0.1 units by a
  quadratic scaling (calcs/dr4_t3_dtspread.py). Straight lines fitted
  to Kepler orbits in the two windows reproduce the model's amplitudes
  within 0.3% and its correlation within 0.002 for circular orbits;
  eccentric orbits lower both squared amplitudes alike, by 11 to 23%,
  which the wobble scale absorbs, and change the correlation by less
  than 2% of that step (calcs/dr4_t3_ecc_check.py).
- Noise correlation rho between the selection noise and the observed
  noise: three options under rule 7. The nested value, sigma_DR4 /
  sigma_EDR3 per pair, capped at 1 (DR4 contains most of the EDR3
  data; exact for nested least-squares estimates). 0 (EDR3 errors that
  the DR4 reprocessing removed). 1 (excess width that persists between
  the releases, which the inflation of Section 5 may absorb). The
  choice matters: against the nested value, the expected
  log-likelihood of a sample of our size changes by up to 7.9 units
  for 0 and 12.1 units for 1, where the step from amplitude 0 to 0.1
  is worth 17 to 18 (data/dr4_t3_sens.txt, full sample, DR4 errors
  taken as 0.37 of the EDR3 errors).
- Selection-side inflation: fixed at the EDR3 posterior mean of f_pm,
  the noise level the selection saw: 2.9703, 2.5648, 2.8347 and 2.7990
  for the four quartiles (by quartile number in the strata of Section
  3) and 3.0 for the full sample
  (data/dr4_t3_fpm_edr3.txt; these means sit at the top node of the
  EDR3 grid, 3.0, and are lower bounds in that sense). At the grade of
  this test the choice does not matter: any value from 1.8 to 4.2, or
  the observed side's own node, changes the expected log-likelihood by
  at most 0.45 units (data/dr4_t3_sens.txt), because the ceiling
  removes only 2 to 7% of the model pairs.
- The other nuisance parameters of Paper 1 (its Section 3.2: width,
  wobble scale, floor, flyby, eccentricity index and near-parabolic
  weight) keep Paper 1's grids. The last two describe the orbits of
  the same pairs and do not depend on the release: in the strata they
  are fixed at the EDR3 full-sample maximum of today's code, 1.05 and
  0.2 (calcs/dr4_t3_etawr.py), for the data and the mocks alike.
  Co-read: the strata at the DR4 full-sample maximum, if it differs.
- Perspective correction of the relative proper motion in the fits,
  with frozen EDR3 parallaxes, positions and radial velocities (the
  `pmcor_` lines of calcs/dr4_t3_loader.py).

Every option left open falls under rule 7: "Where a later registration
leaves a choice open, the result is computed under each option, and a
letter fires only if every option gives it." (L772-774)

## 5. Noise conventions

Test 3 uses "both of its noise conventions (the extended grid and the
physical error envelope of its Section 6.1), adapted to the DR4 error
model" (L863-864); a letter needs both. f_pm multiplies DR4 errors.
- Extended grid: Paper 1's nodes 1.2, 1.5, 1.8, 2.1, 2.4, 3.0
  (`FPM_GRID` in calcs/stage9i_finealpha.py) and three further nodes,
  4.2, 6.0 and 8.4: DR4 errors are smaller, so the same absolute width
  needs larger factors (EDR3's 3.0 on errors 2.7 times smaller is 8.1).
  Edge rule: while more than half of the f_pm posterior of any fit lies
  on the top node, a node 1.4 times higher is added (11.8, 16.5 and so
  on) before any letter is read; extensions are reported.
- Envelope: Paper 1 allows f_pm at most 1.8 (L139: 30% above 1.37,
  Brandt 2021). The DR4 documentation says formal errors are "generally
  underestimated by a moderate factor, usually in the range 1.05 to
  1.3" (Doc 4.6.2, DR4-T0-READING.md L2180-2181); 30% above 1.3 is
  1.69, which is not a node. Both neighbours are read, f_pm at most 1.5
  and f_pm at most 1.8, as two options under rule 7. The floor of the
  envelope mocks stays 0.015 km/s (Paper 1 L99).

## 6. Companion fraction

Test 0 is POWER-FAIL (§9B item 1); Test 3 "is read in its column" of
UNRESOLVED-CARRIED or POWER-FAIL (L1093), and "Each letter must hold
with that parameter anywhere in the range Test 0 leaves open" (L869-
870), here "Paper 1's ladder from 0.10 to 0.35" (L872) with "no such
reduction" (L875). The fraction is pinned at each ladder node, 0.10,
0.20 and 0.35 (L790); every letter must hold at all three. The grid
has no node between them.

## 7. Amplitude grids and the preferred amplitude

Clean strata and single quartiles: alpha 0 to 1.2 by 0.1 (`A_FULL` in
calcs/stage9j_stdext.py), extended by 0.1 until the maximum is
interior. Full sample: 0, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0, 1.5, 2.0
(`A_GRID` in calcs/stage7j_marginal.py with `T3_AGRID=fine`: Paper 1's
five nodes plus four), extended by 0.5 until interior. The *preferred* amplitude is the node of largest
lnZ(alpha), the log-likelihood marginalized over every other parameter
as Paper 1's readers do (calcs/stage11b_r1read.py,
calcs/stage11h_fcompladder.py), companion fraction pinned; the
posterior mean is printed beside it. The strata use the leakage rule,
the response of a proper-motion fit to a circular orbit and the
operative rule of Paper 1. The older rule is kept for the full sample,
where Paper 1 reports both, and the full-sample clauses need both. The
strata are not read under the older rule (Section 15).

Order of the fits. For each option the clean strata and the single
quartiles come first; their tables are the ones the mocks of Section
11 are drawn from. The full sample enters only the DETECTION and
NULL clauses. If the strata numbers already rule out both DETECTION and NULL (a_S
< 0.5 or D0 < 25 in some configuration, and X01 < 10 in some
configuration), the fine-grid full-sample fits under both rules do not
enter the letter; they are then run afterwards and reported.

## 8. The letters as printed numbers

A *configuration* k is one family, realization, node, noise convention
and option. There are 108: two families, two realizations, three nodes
(0.10, 0.20, 0.35), three noise conventions (extended grid, f_pm at
most 1.5, f_pm at most 1.8) and three options (rho nested, 0, 1). None
may be left out. Per k the reader prints: a_S, the preferred amplitude of
the clean strata; D0 = lnZ_S(a_S) - lnZ_S(0); X05 and X01, the minimum
of lnZ_S(a_S) - lnZ_S(alpha) over alpha >= 0.5 and >= 0.1; a_1, a_2,
a_3, each clean quartile alone; per transfer rule t, a_F,t and X01_F,t
in the full sample; a flag for any maximum at the top of an amplitude
grid (Section 7).

- "*excluded* when it is disfavored against the preferred amplitude by
  at least 10 log-likelihood units in every model family and population
  realization" (L834-836): X >= 10 in every k.
- DETECTION, "in the clean strata the preferred amplitude is at least
  0.5 and α = 0 is disfavored by at least 25 units" and "each of the
  three quartiles fitted separately prefers a nonzero amplitude, and in
  the full sample the preferred amplitude is at least 0.1" (L841-846):
  in every k, a_S >= 0.5, D0 >= 25, a_1, a_2, a_3 > 0, a_F,t >= 0.1
  for both t, no maximum at the top of an amplitude grid.
- NULL, "α ≥ 0.1 is excluded in the clean strata and in the full
  sample" (L849): in every k, X01 >= 10 and X01_F,t >= 10 for both t.
- LIMIT (L850-852): in every k, X05 >= 10 and D0 < 10; and not NULL.
- SMALL-AMPLITUDE (L855-857): in every k, X05 >= 10 and D0 >= 10; and
  not NULL. It moves nothing. Anything else is unnamed.
Values are compared as printed, to two decimals. For orientation, EDR3
at the identity point: X05 = 13 to 34 on the companion prior, 2.6 to
20 at the 0.10 node (Paper 1 L147, L175); held to every node, EDR3 is
unnamed (DR4.md L852-854).

## 9. Bootstrap and co-reads

"Each letter must hold in at least 95% of bootstrap resamples of the
pairs." (L861) 2,000 resamples of the kept pairs (Section 3) with
replacement,
seed 20261206. Each is read from the model log-probability of every
histogram bin, stored by the fits at every grid point, with model pools, templates
and quartile edges held fixed (an approximation; a model rebuild per
resample is out of reach). A letter fires only if the whole conjunction
of Section 8 over every k holds on the data and in at least 1,900
resamples. Co-reads, no letter: DT = 0; T = 5.49 yr (the whole collection span, 2005.5 d,
DR4-T0-PAPERS.md L1249-1251) if compute allows;
EDR3 quartile membership; DR4 parallax; the model-free velocity ratios
printed by calcs/stage4q_perspective.py, run on the DR4 proper motions
of the kept pairs (on EDR3: 1.086 for the median velocity of wide
against close pairs, 1.078 after its perspective correction;
data/stage4q_perspective.txt), a description in which the selection on
EDR3 velocities is not modelled.

## 10. Identity regression and code gates

The firewall binds (L817-819): "No sky likelihood is evaluated on DR4
until (a) the loader identity regression passes (§8.4), (b) the
manifest six-gate audit passes, and (c) each test's injection power
gate passes on DR4-error-scaled mocks." (L610-613)

(a) Done before this registration, on EDR3 data only, with the code of
commit 1c4608a (the reader and the checks of the epoch shift: d6975ce;
the second seed of the two-epoch identity: 6b1c862; the builder for
pulled rows: acf7801).
The identity point is T = 2.83 yr, DT = 0, rho = 1,
selection inflation tied to the fitted node and DR4 errors set to the
EDR3 errors.
- The shared loader (calcs/dr4_t3_loader.py) returns the mask (14,071
  pairs), separations, masses, velocities, angles, noise scales, data
  histograms, noise pools and quartile masks with the same SHA-256 as
  the code of Paper 1 (data/dr4_t3_gates_A.txt, gate A8;
  data/dr4_t3_gates_B.txt, gate B5).
- At the identity point the two-epoch code draws no extra random number
  in the main stream, and its log-likelihood differs by exactly 0 from:
  the four committed full-sample cubes
  data/stage7j_cube_full_lker_{31,101}_{simple,BE}.npy, in the
  configuration in which they were made, before Paper 1's corrections
  22 and 23 (gates A1, A2); the full-sample cubes of today's
  configuration, seed 31 in both modes and seed 101 in the two-epoch
  mode (A1c, A2c; the line for seed 101 is dated 2026-12-08); the
  older transfer rule at one
  fixed setting of the orbit parameters, 864 grid points, both seeds
  (X1); the committed clean-strata tables data/stage9i_tables_* and
  data/stage9j_tables_*, all four cells (B1, B2). The transfer of each
  rule at 5.28 yr agrees with its formula to 1e-12 (A5, A5o). The
  gate file carries two lines "A5 NOT RUN" marked FAIL: they come from
  the first runs under the older rule, for which A5 is not defined;
  A5o was added after them.
- The committed strata tables were made with the noise term of the
  selection ceiling at 1.4142 times the per-axis error; the code has
  used 2 since commit 662e4af (PREREG-FIX2223.md, amendment A8, L284-
  289). The identity runs against those tables go through
  calcs/dr4_t3_cs1414.py, which sets that one constant back. The DR4
  fits use 2.
- The reader (calcs/dr4_t3_read.py) reproduces the strings of
  data/stage11b_r1read.txt (M-DROP joint -22.12, -34.48, -12.65,
  -26.54) and the ladder of calcs/stage11h_fcompladder.py identically,
  and rebuilds the stored tables from the stored bin log-probabilities
  within 1e-9 (data/dr4_t3_gates_R.txt, gates R1 to R10).
- The builder that turns the pulled DR4 rows into the loader's arrays
  (calcs/dr4_t3_build.py, commit acf7801) was run on the EDR3 catalogue
  written in the format of the pulls (data/dr4_t3_gates_C.txt). Every
  array of the loader and of the strata has the same SHA-256 as from
  the catalogue itself, 73 of 73, with both pulls, and with pull A
  alone for the arrays that need no velocity (gates C0 to C3). The
  matching rules of Section 1 return the expected counts in nine
  constructed cases (C4). calcs/stage4q_perspective.py fed with the
  builder's columns prints 14,071 pairs and the anchor 1.0784 (CI
  1.052-1.103), line for line as on the catalogue (C5b; DR4.md §8.4,
  L638-641, which the firewall names). The first form of that gate, C5,
  compared with a stored file that also holds the output of a second
  script; it stays marked FAIL. Through the builder the fitting scripts
  reproduce the identity point with a difference of exactly 0 (C8, C9),
  and they run on a sample from which 7 pairs were removed on purpose
  (C10); in that run the loader comparison A8 of
  data/dr4_t3_gates_A.txt is marked FAIL, as it must be on 14,064
  pairs.
(b) With the DR4 inputs added, calcs/stage9h_manifest.py ends with
DATA-VERIFIED and calcs/stage6q_worldtable.py prints PASS for each of
its six gates G1 to G6. (c) Section 11.

## 11. Power gates and forecast

Each gate names the clause its failure vetoes (L817-818). Mock skies at
known truths are drawn from stored model tables of the DR4
configuration (Sections 4 and 5) with the real DR4 errors of pull A.
These tables do not use DR4 velocities and are computed before pull B:
their runs take the EDR3 velocities of the kept pairs as data, a
stand-in marked in the first line of every output and in the file
names (`T3_VEL=edr3`, tags beginning with `ev`), which also gives the
second set below its truths. A rehearsal with DR4 errors set to EDR3 errors divided by 2.7 (the low
end of DR4.md L450) is reported and gates nothing.

A mock sky is four quartile histograms, each drawn multinomially per
separation bin with the real pair counts from the bin probabilities of
one population realization at the truth; its full-sample histogram is
their sum. It is read with the tables of both realizations, as the
data are. Per truth there are 100 mocks, 50 generated from each
realization (mock seed 20261207). A mock is generated under the nested
option from one family and read as the data are: under every option,
both families, every node and convention, the full conjunction of
Section 8, without the bootstrap. Truths: alpha 0, 0.1, 0.2, 0.5 and
1.0, each with the companion fraction at 0.10, 0.20 and 0.35. The other
parameters of a truth are those EDR3 prefers: the best-fit grid point
of the generating realization on the EDR3 data in the EDR3
configuration (today's code, the extended inflation grid), with the
companion fraction pinned at the truth, carried over by node value.
The inflation of a mock is then EDR3's own in units of the formal
error. The tables are those of the data fits (Section 4).

The mock tables are not extended in amplitude. A clean-strata maximum
at the last table node is read at that node, where a_S and D0 are lower
bounds on their values after an extension: the reach count of DETECTION
takes them as they are, and its false-letter count waives the D0 clause
in such a configuration. For the mocks the clause of Section 8 on a
maximum at the top of an amplitude grid is therefore not applied.

Two gates per letter; each must pass for mocks generated from either
family:
- Reach. A letter must be returned by at least 50 of 100 mocks at one
  or more of its reach truths: for DETECTION, alpha = 1.0 with any of
  the three companion fractions; for NULL, alpha = 0 with any of the
  three; for LIMIT, alpha = 0, 0.1 or 0.2 with any of the three. A
  letter that fails is vetoed.
- False letter. A letter is vetoed if more than 5 of 100 mocks return
  it at any one of these truths: for DETECTION, alpha = 0 with any of
  the three companion fractions; for NULL, alpha = 0.1, 0.2 or 0.5 with
  any of the three; for LIMIT, alpha = 0.5 or 1.0 with any of the
  three.
SMALL-AMPLITUDE moves nothing and has no gate. Where the full-sample
tables of an option are not computed (Section 7), the count over the
strata clauses alone bounds the full count from above: below 50 it
vetoes on reach, at most 5 it passes a false-letter gate, and otherwise
the full-sample tables are computed before the gate is read.

A second set of mocks keeps the EDR3 width in absolute terms: its
truths are the best fit of the DR4-configuration tables to the EDR3
velocities, whose inflation is larger by about the ratio of the errors.
Both sets are computed and read before pull B. The false-letter gates
must pass in both sets. The reach gates must pass in the first set,
the plan's "DR4-error-scaled mocks" (L612-613). After the fits one
further veto applies, which can only remove a letter: if in any
configuration on the extended grid the posterior mean of the inflation
averaged over the three clean quartiles exceeds 5.0 (halfway in the
logarithm between 3.0 and 8.4), the reach gates of the second set
apply as well. The reader prints these averages.

Reported without a gate: every rate at every truth in both sets, and
the DETECTION rate at alpha = 0 with a companion fraction of 0.50,
above the ladder, where every pinned node is too low (the risk the
ladder's upper end accepts; Section 15).

The procedure was rehearsed on 2026-12-07, before this registration,
on the identity-point tables of Section 10 (EDR3 errors, one option,
strata clauses only; data/dr4_t3_read_identity_mocks.txt). With EDR3
errors DETECTION was returned by 67 of 100 mocks generated from the
simple family and 14 from the occupation family at alpha = 1.0 and a
companion fraction of 0.35, and by at most 1 at 0.10 and 0.20; NULL by
none; LIMIT by 25 and 23 at alpha = 0 and a companion fraction of 0.10,
by 1 to 5 at alpha = 0.1 and 0.2 with that fraction, and by none at
0.20 and 0.35. At alpha = 0 with a companion fraction of 0.50, above
the ladder, DETECTION was returned by 2 to 4. EDR3 errors would veto
all three letters on reach. The pass marks (50 and 5 of 100) were
written on 2026-12-06, before the rehearsal, and were not changed after
it. Four rules on how a mock is read were written after its first
runs, on 2026-12-07: the last-node rule (without it no mock could
return DETECTION, because single-quartile maxima sit at the last table
node), the reading with both realizations, the false-NULL truth at
alpha = 0.1, and the requirement for both generating families.

The rehearsal was repeated on 2026-12-08 on model tables of the DR4
configuration with EDR3 errors divided by 2.7, all three options,
strata clauses only, so that the DETECTION and NULL counts are upper
bounds (data/dr4_t3_read_forecast_mocks.txt,
data/dr4_t3_read_forecast_abs_mocks.txt). First set: DETECTION by 62 of
100 mocks generated from the simple family and 8 from the occupation
family at alpha = 1.0 and a companion fraction of 0.35, by none at 0.10
and 0.20; NULL by none; LIMIT by 35 and 38 at alpha = 0 and a companion
fraction of 0.10, by at most 11 at any other reach truth. Second set:
DETECTION by 69 and 11, LIMIT by 11 and 3, NULL by none. No mock
returned a false letter at a gated truth in either set, and none
returned DETECTION at alpha = 0 with a companion fraction of 0.50. The
smaller errors change little, because a letter must hold at every node
of the companion ladder: DETECTION fails at the 0.35 node unless the
true fraction is there (a_S below 0.5 or D0 below 25), and LIMIT fails
at the 0.10 node unless the true fraction is there (X05 below 10). If
the gates on the real errors of pull A read as this rehearsal does, all
three letters are vetoed before pull B and the outcome of Test 3 is
unnamed whatever the velocities are: every number of Section 8 is
published, and no letter. This registration is made knowing that.

A vetoed letter cannot fire (rule 4). The letter forecast with
probabilities and the wall-clock forecast (a condition proposed in
DR4.md L321-322 and adopted here) are committed before pull B.

## 12. STOP conditions

Test 3 stops without reading the sky, contributing 0 (rule 4), if the
identity regression or either script of Section 10 (b) fails, if more
pairs are
lost than the threshold of Section 1, or if the release is amended in
the pulled columns before the fits are done. In that case the rollback
rule proposed in DR4.md L122-125 is adopted here: every affected step
is run again, and no letter from the earlier state of the release is
quoted without the rerun.

## 13. What is published

The archive job identifiers and creation times of every query (L714-
716), the ADQL text, the SHA-256 of each pulled table, matched,
unmatched and dropped counts, counts by quality_flag, astrometry_origin
and unreliable_astrometry, every number of Section 8 for every k side
by side, bootstrap shares, gate and regression outputs, co-reads, and
the code at a tagged commit.

## 14. Test 4 on the frozen sample

Test 4 "is the matched band count of §5.4" and "is read only beside a
DETECTION" (L878-879): the band count at s >= 6 kAU and angle >= 75
degrees (calcs/stage11g_censusmatched.py; PREREG-FIX24.md L18-23) on
DR4 velocities, against the expectation of the full-sample fit of the
same configuration k under each transfer rule (each rule counting as
an option), with alpha fixed at a_S of that k, under the
DR4 error model; the overshoot count is
reported. Tails are summed Poisson terms (L879-880). It contradicts
under any k, as L881-884 state; one option suffices (L773-775).

Its supporting state needs, "under every one of them, the Newtonian
expectation puts a probability below 0.05 on a count at least as large
as the observed one, both for the full DR4 band count and for the count
restricted to pairs that are not in the frozen EDR3 sample" (L884-888).
Here every pair is in the frozen sample: the second count is 0 against
an expectation of 0, and a count of at least 0 has probability 1. The
supporting state cannot occur, and the largest upward cell open to this
registration is DETECTION with Test 4 silent in the POWER-FAIL column,
+6 (L894). The chain read here ends with that cell: no later test, on
new DR4 pairs or otherwise, can add the supporting state to it. Pairs
new in DR4 would be a new test with its own registration and its own
dated amendment of §9A.

## 15. Weak sides

- Written after the release. §9A expected that (L730-732: the sample
  definitions were to follow its first reading, which §9B removed).
  Before it, this program
  read the documentation and papers, never a row of our stars.
- It was designed knowing the EDR3 ladder, at whose 0.10 node EDR3
  misses the exclusion grade; the test leans toward unnamed. No signed
  bar was moved. The words "anywhere in the range" (L869) are read at
  three nodes, the ladder nodes the plan names (L790). Between them the
  numbers of Section 8 are assumed to change monotonically with the
  companion fraction; a sequence that does not is reported with the
  letter.
- The strata are read under the leakage rule only. A strata letter is
  not checked under the older rule, under which Paper 1's full-sample
  numbers differ.
- The bootstrap resamples pairs against fixed model tables (Section
  9): it measures the counting noise of the data, not the noise of the
  model's pools.
- DR4.md §5.3 words Test 3 as run "on the DR4 catalogue" (L315). Here
  that means the DR4 measurements of the frozen EDR3 pairs, the sample
  definition that §9A left to this registration (L821-823). A sample
  selected afresh on DR4 would be a different test.
- Choices that could move the result, with the direction of the bias
  ("up" can fake an amplitude, "down" can hide one): (0) the epoch
  advance of Section 4 is worth up to 23 to 26 units, more than the step
  from amplitude 0 to 0.1; it assumes circular inner orbits and one
  shift for every star. Two model checks put the cost of both near 0.1
  units or below (Section 4), by a scaling that is an order of
  magnitude and not a fit; no option brackets it (either); (i) the inflation
  grid on smaller DR4 errors, too tight (up) or too loose (down); (ii)
  the two-noise selection (rho, selection inflation, DT): either; (iii)
  DR4 ruwe sorts companion hosts into the worst quartile better than
  EDR3, leaving the clean strata fewer companions than a pinned node
  assumes (down); (iv) AGIS errors of real binaries are underestimated
  by 3 to more than 5 (paper 216 p. 9, DR4-T0-READING.md L2002-2007),
  not modelled (up); (v) companions blended in EDR3 and resolved in DR4
  get the blended photocentre factor (up); (vi) parallax errors are
  underestimated toward 80% within 4 arcsec (Paper 1 L93), close pairs
  not modelled (either); (vii) dropped unmatched pairs are likely
  companion-rich (down).

---

## Dated addition of 2026-12-08: Test 3 has stopped; a descriptive read is registered

Appended on 2026-12-08, committed alone and pushed before any DR4
proper motion or parallax of the sample was read. Sections 0 to 15
above are unchanged. One reference in them is corrected here: rules 4
and 7, which Section 0 places in 9A.3 of DR4.md, stand in 9A.2.

### A1. The stop

Pull A was made on 2026-12-08, after this file was public (commit
b0b6f6b). The archive ends anonymous jobs at 60 s and the single
statement of pull A did not finish within that, so the pull was asked
as two statements: the rows by position in parts of 3,000 stars, then
G and astrometry_origin by identifier in parts of 3,000 identifiers.
Rows and columns are those of Section 2; no proper motion and no
parallax was requested. Two rows with astro_pipeline other than 3 were
dropped. data/dr4_t3_jobs.json holds the 29 archive jobs with their
identifiers and times: 3 reads of the table metadata, 2 trial queries,
the 20 parts of the pull, and 4 jobs that the archive ended at its time
limit.

Under the rule of Section 1 as written, 784 stars have several
candidates, no star is without a candidate, no counterpart lacks a
six-parameter solution, no quality statistic is null, and 741 of the
14,071 pairs are lost: 5.27%, above the 5% of Section 1
(data/dr4_t3_pullA_report.txt). Test 3 has stopped under Section 12 and
contributes 0 (rule 4). This addition does not change that and amends
neither Section 1 nor Section 12. No letter of Test 3 will be quoted
for this sample, and Test 4, which "is read only beside a DETECTION"
(Section 14), is not read. Test 3 will not be restarted on this sample:
after the pull B of A3 its velocities are no longer unread.

### A2. The cause

Each of the 28,142 stars has exactly one row within 60 mas whose
identifier is in gaia_source (median distance from the moved EDR3
position 0.20 mas, largest 40.35 mas). all_source_astrometry holds
1,083 further rows within 60 mas of our stars (median distance 29.34
mas, smallest 0.07 mas) whose identifiers are not in gaia_source. Pull
A has no G for these rows, and the sentence of Section 1 on a row
without G made each of them a candidate by position alone. They lie
beside bright stars: 28.7% of the stars with EDR3 G below 9 have one,
2.6% of those between 9 and 11, and 0.2% to 0.4% of the fainter ones.
The lost pairs are spread evenly over the separation bins, 4.7% to 5.3%
(data/dr4_t3_lost_diag.txt). That sentence had been written for a
missing magnitude in a row of gaia_source; a second row that
gaia_source does not hold was not among the constructed cases the
matching code was checked on.

### A3. The descriptive read

Registered here, before any DR4 proper motion or parallax is read: the
fits and co-reads of this file on the pairs matched through
gaia_source, as a description. It is not Test 3 and has no cell in
DR4.md §9A.

(a) Counterpart. As in Section 1 with one change: a candidate must be
a row whose identifier is in gaia_source. The 60 mas, the G window, the
single candidate, the six-parameter condition, the null rule of Section
3 and the 5% limit are kept. On pull A this rule leaves 1 star without
a candidate (its row in gaia_source is 0.470 mag fainter in G than in
EDR3, outside the window) and loses 1 pair. 14,070 pairs are kept, no
quality statistic among them is null, and ruwe is used. These counts
were computed from pull A before this addition was written. The rule is
the switch `T3_MATCH=src` of calcs/dr4_t3_build.py; the switch, its
checks against the rule of Section 1
(data/dr4_t3_match_src_gate.txt) and the report on pull A
(data/dr4_t3_pullA_report_src.txt) are in the commit that follows this
one.

(b) Procedure and order. Sections 2 to 7 and 9 to 13 are followed with
"the read" in place of "Test 3"; where they speak of a letter that
fires or is vetoed, (c) governs. The order is: strata and noise pools
on the real DR4 errors; the model tables and both mock sets of Section
11; the gate outcomes and the forecast committed; pull B (pmra, pmdec
and parallax of the counterpart rows); the fits, the bootstrap and the
co-reads. Pull B is made when the checks of Section 10 (a) and (b)
stand, the lost pairs are within the limit and the gate outcomes are
committed. It does not wait for a gate to pass: Section 11 states for
Test 3 itself that with all three letters vetoed "every number of
Section 8 is published, and no letter", and the read has no letter to
veto. The gates are reported as the measure of what the fits can tell
apart at these errors.

(c) What is printed. Every number of Section 8 for every configuration,
the outcome of every gate of Section 11, and the bootstrap shares of
Section 9. Every output of the reader opens with a line saying that the
read is descriptive, and the lines that give the letter on the data and
the bootstrap verdict carry the words "descriptive: Test 3 has stopped,
no letter fires". Whatever those lines show, no letter fires, this read
moves neither the anomaly-real number (35) nor the mechanism number (8)
of DR4.md §9A, and its result is quoted neither as an outcome of Test 3
nor of the chain of Tests 0, 3 and 4. Test 4 is not run.

(d) Second sample. The model-free velocity ratios of Section 9 are
printed for the 14,070 pairs and also for the 13,329 of them that the
rule of Section 1 as written keeps as well, to show what the 741 pairs
with a further row change.

(e) One further lookup, with no kinematic column: for the rows of pull
A, in_gaia_source, duplicated_source, astrometric_duplicate_source_id
and raw_g_mean_mag of all_source_astrometry by identifier, to report
what the release itself says about the 1,083 rows. It decides nothing.

### A4. Weak sides of the read

- The matching rule of A3 (a) was written after the match counts of
  pull A were seen, though before any velocity. The model, the grids,
  the gates and the reader are those registered above; the differences
  are A3 (a) to (e). That is why the read is a description and moves no
  number.
- The firewall sentence quoted in Section 10 can be read more strictly
  than Section 11 reads it: as forbidding any fit to DR4 velocities
  while a power gate fails. In the rehearsal of Section 11 all three
  letters would have been vetoed. If the gates on the real errors read
  the same way, the fits of this read are, under the strict reading,
  not ones the plan allows a test. They are run as Section 11 announced
  for Test 3 before any DR4 table was read, and they count for nothing
  in the plan.
- By the same rehearsal the stop most likely removed no letter that was
  within reach. If the gates on the real errors show otherwise, the
  stop stands all the same.
- The 784 stars with a further row stay in the read. If such rows mark
  disturbed astrometry of bright stars, the disturbance enters through
  the stars' own rows; the quality strata and the second sample of A3
  (d) show only part of it.
- A striking number in this read establishes nothing here. A test of
  it would need its own registration on data this program has not
  read.

## Dated addition of 2026-12-11 (12:24 UTC): a third pull for the descriptive read

The descriptive read of the addition of 2026-12-08 made pull A, pull B and the lookup of
A3 (e). A third pull is added here, before it is made: for the rows of pull A, by
identifier, these columns of gaia_source: astrometry_origin, astrometric_params, pmra,
pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, parallax, parallax_error, ruwe,
astrometric_excess_noise, visibility_periods_used, blended, unreliable_astrometry,
ipd_frac_multi_peak, ipd_frac_odd_win, ipd_gof_harmonic_amplitude, ipd_frac_high_gof,
radial_velocity, radial_velocity_error, radial_velocity_origin, rv_nb_transits,
rv_renormalised_gof, rv_single_outlier_probability, rv_assumed_sb2,
fraction_double_lined, has_systemic_rv, rv_used_in_astrometry, vbroad, phot_g_mean_mag,
phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_variable_flag.

Why. The velocities of the read come from the single-star solution of every star. For
the stars with a companion solution, gaia_source holds the proper motion of that
solution; the split by companion label of 2026-12-10 named this as not yet read. The
other columns serve a ladder of cuts towards the cleanest pairs and the perspective term
with the radial velocities of DR4. The tables, their pass marks and the statements with
probabilities are in the addition of the same date to calcs/dr4_t3_spec_D.md, which is
committed after this one and before the pull is made.

A3 (c) holds unchanged. This is part of the descriptive read: Test 3 has stopped and
contributes 0, no letter fires, neither the anomaly-real number (35) nor the mechanism
number (8) of DR4.md §9A moves, and Test 4 is not run. A4 holds as well: a striking
number in these tables establishes nothing here. The archive job ids and creation times
of the pull are recorded in data/dr4_t3_jobs.json and published with the tables.
