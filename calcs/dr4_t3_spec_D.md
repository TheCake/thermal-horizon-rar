# Block D: the descriptive read on the DR4 velocities (spec, 2026-12-08)

Written after pull B was downloaded (10 archive jobs, 14:58:08 to 15:00:12 UTC, recorded in
data/dr4_t3_jobs.json; 28,141 rows) and before any fit, and before the parallax column of
pull B was read by anything. So far pull B has been read for three counts only: rows
(28,141), null proper motions (0 in pmra, 0 in pmdec) and repeated (star, source_id) (0).

This block is the descriptive read of the dated addition of 2026-12-08 to
PREREG-DR4-T3T4.md. Test 3 has stopped and contributes 0; no letter fires; neither the
anomaly-real number (35) nor the mechanism number (8) moves. The gate outcomes and the
forecast are in data/dr4_t3_gates_forecast.txt (commit 52b46f3, pushed 14:57:30 UTC,
before the first job of pull B was created at 14:58:08 UTC).

## 1. Main fits

Environment as for the gate tables (tags evn, ev0, ev1) with `T3_VEL=pull` in place of
`T3_VEL=edr3`: `T3_MATCH=src T3MODE=two T3_SRC=dr4 T3_PULLDIR=data/dr4_t3_pull
T3_TOBS=5.28 T3_DT=1.43 T3_FPMSEL=q:2.9703,2.5648,2.8347,2.7990 T3_SIGO=table
T3_FPMX=4.2,6.0,8.4 T3_ETAWR=1.05,0.2`; calcs/stage9i_finealpha.py then
calcs/stage9j_stdext.py; tags dn, d0, d1 for the three options (nested, 0, 1). Reader:
calcs/dr4_t3_cfg_read.json (tag `read`, key `descriptive`), modes `letters` and
`bootstrap --nboot 2000` (seed 20261206, a constant of the reader). The full-sample fits
follow afterwards as Section 7 orders.

Before the GPU block: the manifest check must print DATA-VERIFIED with pull B against its
stacking record, and the builder report must print "kept pairs 14070, velocities True".

## 2. Co-reads (Section 9; no letter)

Each co-read that needs tables is run for the three options, both families and both
realizations, read with a copy of the reader's config under its own tag.

- DT = 0: `T3_DT=0`, tags dzn, dz0, dz1. Nothing else changes.
- T = 5.49 yr, if compute allows: `T3_TOBS=5.49`, tags dtn, dt0, dt1. Nothing else changes.
- EDR3 quartile membership: the four quality quartiles are formed from the pair maximum of
  the EDR3 ruwe (edges 1.0506, 1.1179, 1.2312, the frozen sample's) in place of the DR4
  ruwe. Errors, velocities, noise pools and the `T3_FPMSEL` values stay those of the main
  fits. Tags dqn, dq0, dq1. Needs a switch in the builder, with an identity check (on the
  EDR3 data in pull format the two memberships are the same statistic and the build must
  be equal to the last bit).
- DR4 parallax: the pair parallax of the loader, 0.5 (parallax1 + parallax2), is taken
  from the DR4 parallaxes of the two counterpart rows in place of the EDR3 ones, in every
  place the loader uses it after its cuts: the velocity scale 4.74047 / parallax of the
  velocities and of their errors, the projected separation, and the perspective term. Not
  switched: the cuts (the sample is frozen: no pair enters or leaves; the number of pairs
  that would fail a cut on the DR4 parallax is printed), the absolute magnitudes and the
  masses. Tags dpn, dp0, dp1. Needs a switch in the builder, with an identity check (EDR3
  data in pull format: equal to the last bit).
- Model-free ratios: calcs/stage4q_perspective.py on the builder's view of the 14,070
  pairs (DR4 proper motions), and on the 13,329 of them that the rule of Section 1 as
  written keeps as well. Needs a `view` command of the builder and a mask for the second
  sample; check: the first printed pair count is 14,070, the second 13,329, and on the
  EDR3 data in pull format the stored anchor lines are reproduced (check C5b).

## 3. Pass marks, fixed here

- Identity checks of the two new switches: maximum absolute difference 0 in every array of
  the build on the EDR3 data in pull format.
- The reader's own checks (identity rebuild bar 1e-9 in the bootstrap) as before.
- A co-read whose check fails is not run; it is reported as not run.

## 4. Order

Main fits, letters, bootstrap; model-free ratios (CPU, can run beside the fits); then the
co-reads DT = 0, EDR3 quartile membership, DR4 parallax, and T = 5.49 yr last. Every
result is published with the archive job identifiers and creation times of pulls A and B.

## Addition, 2026-12-08 15:08 UTC: the pair-count check of the model-free ratios failed

The pass mark "the first printed pair count is 14,070, the second 13,329" was wrong about
the code: calcs/stage4q_perspective.py applies its own cuts to the view, among them
sig_vp < 0.03 km/s on the velocity error formed from the view's proper-motion errors. With
the DR4 errors 69 of the 14,070 pairs and 62 of the 13,329 do not pass it, so the script
describes 14,001 and 13,267 pairs (data/dr4_t3_ratio.txt prints the two FAIL lines and the
counts behind them). On the EDR3 data in pull format no pair fails the cut and the output
equals a fresh run on the catalogue line for line (data/dr4_t3_ratio_identity.txt). The
ratios had been printed before the check was read. They are reported beside the failed
check, as a description of the pairs that pass the script's own cuts; the pass mark is not
changed after the fact.

## Addition, 2026-12-08 19:19 UTC: the edge rule of Section 5 fires on the DR4 velocities; what is run next, written before it is run

The main fits of section 1 finished at 19:12 UTC (tables dn, d0, d1; reader outputs
data/dr4_t3_read_read_letters.txt and data/dr4_t3_read_read_bootstrap.txt; summary and
forecast scores in data/dr4_t3_read_score.txt). The reader prints: "EDGE RULE (Section 5):
f_pm top-node mass > 0.5 in 14 extended-grid configurations (max 0.937): the grid must be
extended (x1.4) before any letter is read; the letter below is NOT readable as final".
Section 5 of the registration: "while more than half of the f_pm posterior of any fit lies
on the top node, a node 1.4 times higher is added (11.8, 16.5 and so on) before any letter
is read; extensions are reported."

No letter is read in this read in any case. The rule is followed because the numbers of
the extended-grid convention are otherwise taken at the edge of a grid.

- The numbers of the first pass (grid ending at 8.4) stay published as they are, with the
  reader's line that they are not final.
- Round dx: the main fits of section 1 with `T3_FPMX=4.2,6.0,8.4,11.8`, nothing else
  changed; tags dxn, dx0, dx1; reader config calcs/dr4_t3_cfg_read_dx.json (tag
  `read_dx`), modes `letters` and `bootstrap --nboot 2000`.
- Round dy, only if the reader prints its EDGE RULE line for round dx: the same with
  `T3_FPMX=4.2,6.0,8.4,11.8,16.5`; tags dyn, dy0, dy1; reader config
  calcs/dr4_t3_cfg_read_dy.json (tag `read_dy`).
- If the line is printed for round dy as well, nothing further is started automatically;
  it is reported and decided then.
- Check of each round, pass mark fixed here: the conventions "f_pm at most 1.5" and "f_pm
  at most 1.8" use only nodes that both grids have, so their 72 rows (24 per option) must
  reproduce the first pass: a_S equal as printed, and D0, X05 and X01 within 0.01 of the
  printed values. A failed check is reported as failed.
- The co-reads of section 2 are run on the last grid of the main fits, so that "nothing
  else changes" is said against numbers that are final. The DT = 0 block that had started
  at 19:12 UTC on the grid ending at 8.4 was stopped at 19:17 UTC; it had written no
  file. Order after the extension: DT = 0, EDR3 quartile membership, DR4 parallax,
  T = 5.49 yr.
- The mock gates of Section 11 and the forecast were made on the grid ending at 8.4. They
  are not repeated on the extended grid: both mock sets veto all three letters, and no
  letter fires in this read.

## Addition, 2026-12-08 19:35 UTC: the two builder switches; where section 2 did not fit the code, decided before the DR4 parallax is read

The switches are `T3_QMEM=edr3` and `T3_PLX=dr4` (calcs/dr4_t3_build.py,
calcs/dr4_t3_loader.py; unset = the main fits). Identity checks of section 3, script
calcs/dr4_t3_switch_check.py, output data/dr4_t3_switch_check.txt: with both switches
unset, all 85 arrays of the loader and its strata equal those made with the code before
the switches, on the EDR3 data in pull format and on the real pulls; with each switch set
on the EDR3 data in pull format, all 85 equal the unset build. PASS. The parallax switch
has not been run on the real pulls.

Three points of section 2 did not fit the code. They are decided here.

1. Projected separation. Section 2 lists it among the places where the loader uses the
   pair parallax. It does not: the loader takes the separation from the catalogue
   (sep_AU), which the catalogue made with the parallax of the first star. Section 2 was
   wrong about the code. Decision: the separation is not rescaled in this co-read.
   Rescaling moves pairs between separation bins and out of the range, against "no pair
   enters or leaves" of the same bullet, and there are at least three ways to do it
   (ratio of the pair parallaxes; the catalogue's angle over the DR4 pair parallax; ratio
   of the first star's parallaxes), none of them named beforehand. Switched are the
   velocity scale 4.74047 / parallax of the velocities and of the observation-side errors
   and the parallax factor of the perspective term. Left out by this: the scaled velocity
   goes with the square root of the separation, so half of the fractional parallax change
   of a pair. The build prints the ratio of the pair parallaxes (median, 16%, 84%) and how
   many pairs would change bin or leave the range if the separation were rescaled with it.
2. Selection-side width. It stays on EDR3 as well (besides the cuts, absolute magnitudes
   and masses that section 2 names): it describes the selection, which was made on EDR3,
   and the fit scripts compare it with their own EDR3 block.
3. Count of pairs that would fail a cut. The loader's own cut terms in which a parallax
   stands (both parallaxes above 5 mas, parallax over error above 20, parallax difference
   within 3 sigma, the absolute-magnitude window, velocity error below 0.03 km/s) are
   evaluated with the DR4 parallaxes and every other column, errors included, from EDR3.
   The catalogue's separation and chance-alignment terms are not evaluated again. The
   count is printed by term. If any kept pair has a null DR4 parallax the co-read is not
   run until that is decided.

EDR3 quartile membership, the edges. Section 2 says "edges 1.0506, 1.1179, 1.2312, the
frozen sample's". The switch replaces the statistic and leaves the edges to the rule the
registration has for every quality statistic (Section 6: percentiles over the kept pairs).
On the 14,070 kept pairs the third edge prints as 1.2311, and 2 pairs would sit in another
quartile with the frozen sample's edges. The parenthesis of section 2 is not met by these
2 pairs; that is reported and not repaired. For scale: 7,416 of the 14,070 pairs change
quartile between the DR4 statistic (edges 1.0226, 1.054, 1.127) and the EDR3 ruwe.

The lines the build prints under a switch go to the logs of the fits, not into the table
texts. The build report under each switch is therefore saved before its fits
(data/dr4_t3_pullB_report_src_qmem.txt, data/dr4_t3_pullB_report_src_plx.txt). The report
with `T3_PLX=dr4` is the first read of the parallax column of pull B and is made after
this addition is public.

## Addition, 2026-12-09 12:22 UTC: the edge rule is printed a third time (grid ending at 16.5); which fits carry it; what is done next, written before it is done

The round with the node 16.5 (tags dyn, dy0, dy1; started again 07:20 UTC after the Windows
Update restart, fits done 12:03 UTC, reader's lines and 2,000 resamples done 12:15 UTC):

- The identity check of the addition of 12-08 19:19 UTC: PASS (the 72 rows of the two capped
  conventions reproduce the first pass, differences 0.00;
  data/dr4_t3_read_cmp_read_read_dy.txt).
- Extended-grid rows: largest preferred amplitude unchanged (0.20, 0.10, 0.10 at the
  companion nodes 0.10, 0.20, 0.35); largest D0 +5.38; smallest X05 +12.22. Reader's line
  LIMIT, kept in 370 of 2,000 resamples.
- The reader prints the EDGE RULE line again: 12 of 36 extended-grid configurations, largest
  share 0.920 (grid ending at 8.4: 14, 0.937; at 11.8: 19, 0.994).

By the addition of 19:19 UTC nothing was started; the queue of the co-reads refused, as
built.

Which fits carry it, from the reader's own lines of the three rounds
(`py -X utf8 calcs/dr4_t3_read_fpm.py lines` -> data/dr4_t3_read_fpm_lines.txt):

- By companion node, configurations with more than half of the posterior on the top node, in
  the rounds ending at 8.4, 11.8, 16.5: node 0.10: 9, 12, 11 of 12; node 0.20: 5, 7, 1 of
  12; node 0.35: 0, 0, 0 of 12 (largest share there 0.279, 0.073, 0.004).
- By quartile: the third clean quartile. At node 0.10 its posterior mean (median over the 12
  configurations) is 7.62, 11.68, 15.25 as the grid ends at 8.4, 11.8, 16.5, so it follows
  the top; the first and second quartile stay between 2.6 and 3.1. At node 0.35 the third
  quartile sits at 3.35, 3.53, 3.55.

So the rule fires where the companion fraction is pinned at 0.10 (and, weaker and receding,
at 0.20), through the third quartile, and in no round at 0.35.

What is done next. Decided here, before any of it is run.

1. A read of stored tables, no new fits: `py -X utf8 calcs/dr4_t3_read_fpm.py tables` reads
   the clean-strata tables of this round with the reader's own combiners at all six values
   of the companion fraction grid (0, 0.10, 0.20, 0.35, 0.50, 0.70; the reader pins the
   three registered nodes only). Its check, with the pass mark: the top-node shares the
   reader printed in the three rounds (108 values) are reproduced within 0.0015 from these
   tables and their sub-grids ending at 8.4 and 11.8. Three statements with my
   probabilities, counted by the script: (a) the joint fit of the clean quartiles prefers a
   fraction of 0.35 or more in at least 9 of the 12 table sets: 0.7; (b) at the fraction
   each table set prefers, no top-node share is above 0.5: 0.6; (c) the third quartile
   alone prefers a larger fraction than the first alone and the second alone in at least 9
   of 12: 0.65. A maximum at the top of the fraction grid (0.70) is counted and printed as
   such.
2. The extension. The registered rule (Section 5: a node 1.4 times higher is added while
   more than half of the posterior of any fit lies on the top node, before any letter is
   read) is not met at 16.5, and nothing here says it is. No letter is read in this
   descriptive read. A round with a node at 23.1 is run, after the co-reads, only if (b)
   fails, that is if some table set has more than half of the factor's posterior on the
   top node at its own preferred fraction. If (b) holds, the extension ends at 16.5:
   further nodes would then measure how far the factor has to go to stand in for
   companions that the pinned fraction leaves out. In both cases the reader's line stays
   "not readable as final" in every report, with the counts above.
3. The co-reads. The four co-reads of section 2 start when the output of step 1 is public,
   whatever it shows, on the grid ending at 16.5 (the grid of the main fits they are
   compared with), in the order fixed on 12-08: DT = 0, EDR3 quartile membership, DR4
   parallax, T = 5.49 yr. About 5 h each on the GPU.
4. What this cannot show. The tables do not say whether the extra scatter of the third
   quartile is unseen companions or something else: the companion model and the factor are
   two ways for the fit to take up the same excess. The registration forbids strata defined
   by companion labels, so the counterpart labels of the build report stay a description.
   The co-read with the EDR3 quartile membership is the registered handle on it.

## Addition, 2026-12-09 12:32 UTC: the table read missed all three statements; a table of what the quality quartiles are made of, written before it is run

Step 1 of the addition above was run at 12:22:29 UTC (data/dr4_t3_read_fpm_tables.txt). Its
check passed (the 108 top-node shares reproduced within 0.0005). The three statements all
missed: (a) 0 of 12 table sets prefer a companion fraction of 0.35 or more; the joint fit
of the clean quartiles prefers 0.10 in all 12, by 44.8 in lnZ over 0.20 and by 184.4 over
0.35 (medians). (b) 11 of 12 table sets keep more than half of the factor's posterior on
the top node at their preferred fraction. (c) 0 of 12; alone, the first quartile prefers
0.00, the second and the third 0.10. The explanation I had offered, that the factor stands
in for companions which the pinned fraction leaves out, is withdrawn: the fits prefer few
companions and a large factor in the third quartile (about 15, against about 3 in the
first and second). By item 2 the round with a node at 23.1 follows the co-reads; both run
in one queue since 12:25 UTC (config calcs/dr4_t3_cfg_read_dw.json, tags dwn, dw0, dw1).

Next, with no fit and no model in it: `calcs/dr4_t3_quart_comp.py` prints what each of the
four quality quartiles is made of, on the 14,070 kept pairs, the quartiles exactly as the
fits use them. It uses the DR4 velocities already fitted and columns already read (proper
motions and their errors, the quality statistic, the counterpart labels counted in the
build report); no archive query, and the DR4 parallax switch stays off. Per quartile:
number of pairs; G magnitude of the fainter component; the observation-side velocity
error in km/s and in the unit of the scaled velocity; medians of separation, distance and
total mass; the share of pairs with a scaled velocity above 1.4142, 2.0 and 3.0, also
separately for the pairs below and above the all-sample median of the scaled error;
counts per separation bin; the 4 by 4 table against the EDR3 quartile membership; the
share of pairs with a counterpart whose astrometry label is not the common one. Its
checks: quartile counts sum to the kept pairs; the masks are disjoint; the rows of the 4
by 4 table sum to the quartile counts; no NaN in the scaled velocity or error; the
counterparts it records give the error columns the build used. Before this addition it
has been run only on the EDR3 data in pull format (data/dr4_t3_pull_edr3), where all five
checks pass.

Nothing is decided by this table; it is description, and the registration's ban on strata
defined by companion labels stands. Statements with my probabilities, written before it
is run:

- (d) the share of pairs with a scaled velocity above 1.4142 is at least 1.3 times larger
  in the third quartile than in the first: 0.7;
- (e) within the third quartile that share is larger in the upper half of the scaled error
  than in the lower half by a larger ratio than in the first quartile: 0.55;
- (f) the median scaled error of the third quartile is within 20 percent of that of the
  first: 0.5;
- (g) the share of pairs with a counterpart label other than the common one is at least
  twice as large in the third quartile as in the first: 0.6.

## Addition, 2026-12-09 13:52 UTC: which histogram cells pay for the large factor; written before it is run

The table of what the quartiles are made of (data/dr4_t3_quart_comp.txt, run 12:32:38 UTC)
passed its five checks; of the four statements above, (d) and (g) hit, (e) and (f) missed.

A caution on a sentence I wrote with that table (log line and commit message of 7099b0c):
"a factor of 15 is about 0.05 of the velocity scale" holds for the median pair. The
velocity scale falls with separation, so for the pairs beyond 6 kAU the same factor is a
several times larger share of the scale. The median hides this; the table below prints the
scaled error by separation bin.

The fits stored the model's log-probability of every histogram cell at every grid point
(data/stage9i_lpp_*.npy and data/stage9j_lpp_*.npy, kept locally, about 630 MB per table
set). calcs/dr4_t3_read_bins.py reads them for the round ending at 16.5
(calcs/dr4_t3_cfg_read_dy.json). No new fit is made. Per table set (12) and quality
quartile, with the companion fraction at 0.10:

- H is the grid point with the largest log-likelihood of that quartile alone; L is the
  same with the factor held at 3.0; C is the best point with the companion fraction at
  0.35.
- G = lnL(H) - lnL(L) is split exactly into the contributions of the histogram cells
  (observed count times the difference of the model log-probabilities) and summed by
  separation bin (0.2-2, 2-6, 6-20, 20-50 kAU), by band of the scaled velocity (A: below
  0.111; B: 0.111 to 0.461; C: 0.461 to 1.084; D: 1.084 to 1.442, which holds the bound
  limit 1.4142; E: above 1.442) and by angle bin. GC = lnL(H) - lnL(C) likewise.
- For the third quartile: observed counts and the counts expected at L, H and C in each
  of the 20 cells (separation bin times band).
- Without a model: the observed share of pairs per band by quartile and separation bin,
  and the 16%, 50% and 84% points of the scaled formal error by quartile and separation
  bin.

Checks, pass marks fixed here: (A) the stored cell probabilities rebuild the stored
log-likelihood tables at H, L, C and at 50 random grid points per table set and quartile
to 1e-6; (B) the observed histograms are identical in all table files. The script was
written by a helper and tried only on the EDR3 stand-in tables
(calcs/dr4_t3_cfg_edr3x.json) before this addition was public; I read it once.

Statements about the third quartile, with my probability; each means "in at least 9 of
the 12 table sets" unless said otherwise:

- (h) the separation bins beyond 2 kAU carry more than half of G: 0.65;
- (i1) bands D and E together carry more than half of G: 0.4;
- (i2) band A carries more than half of G: 0.15;
- (j) at L the model expects fewer pairs in band E than are observed: 0.7;
- (k) G is above 10: 0.8;
- (l) at C the model expects more pairs in band E than are observed: 0.8;
- (m) H takes the extra dispersion of 0.045 km/s: 0.7;
- (n) one number, not a count: the median scaled formal error of the third quartile in
  the 6-20 kAU bin, times 16.5, is above 0.15: 0.8.

What it can show: where the gain in likelihood sits (which separations, which
velocities). What it cannot show: the cause. Nothing is decided by this table; the
reader's line stays "not readable as final".

## Addition, 2026-12-09 13:59 UTC: the per-cell read is in; a caution on its band split

Run 13:52:47 UTC, after the addition above was public (6ae2d91, 13:52:37 UTC). The file
in the repository, data/dr4_t3_read_bins.txt, is a second run of 13:54:26 UTC that is
identical outside its time stamp and its section 4b (see the caution below). Checks A and
B PASS (2,544 points, largest difference 0).

Third quartile, companion fraction 0.10, over the 12 table sets:

- G is 6.89 at the median (3.40 to 8.92). (k) missed: I had given 0.8 to "above 10". The
  run of the factor to the top of its grid rests on about 7 units of log-likelihood.
- Shares of G by separation bin, medians: 0.07, 0.08, 0.64, 0.17. (h) hit, 12 of 12.
  The 293 pairs beyond 6 kAU (of 3,517) carry 0.75 of the gain at the median of the
  sets (0.39 to 1.18).
- Cells. At 6-20 kAU, 12 pairs are observed above 1.442; the model expects 4.7 to 6.5
  with the factor at 3.0, 6.3 to 9.6 at H and 11.8 to 13.0 at a companion fraction of
  0.35. At 20-50 kAU, 3 are observed and 1.7 to 1.9 expected at L. At 0.2-2 kAU, 13 are
  observed above 1.442, 16.0 to 17.1 are expected at L and 46.0 to 47.3 at a companion
  fraction of 0.35. (j) and (l) hit, 12 of 12 each.
- (m) hit, 9 of 12. (n) hit: 0.2037. (i1): 10 of 12, a hit as defined. (i2): 0 of 12, as
  I expected (0.15).
- With the factor held at 3.0 the third quartile alone prefers an amplitude of 0.1 to 0.9
  (0.2 in 7 of the 12 sets); at H it prefers 0 in 9 of 12. In this quartile the factor and
  the amplitude trade against each other.
- All 108 best points of the three clean quartiles (H, L and C in 12 sets) take the kick
  scale of the companion model at its lowest node, 0.7. No rule of the registration
  watches that edge.
- First and second quartile: G is 1.50 (0.57 to 3.26) and 2.05 (0.21 to 3.21).

Caution, mine, on (i1) and (i2). The split by band as I defined it does not say where the
fit improves: a cell's term also grows where H merely predicts more pairs than L. The
split by separation bin is not affected, because the expected counts sum to the observed
total in every separation bin. Section 4b of the output, added after the first run and
covered by no statement, gives the split in deviance form (check C PASS). Third quartile,
medians, bands A to E: -0.32, +1.78, +3.30, -0.91, +3.08; of which beyond 6 kAU: +0.31,
+1.32, +1.43, -0.89, +3.27. The largest single term is the fast band of the wide pairs.

Reading, mine, not a result. The factor is not describing noise in the bulk of the pairs.
It is the one way the model has to make about 15 fast wide pairs in this quartile where
it expects about 7, without the many fast close pairs that a larger companion fraction
brings. The share of pairs above 1.442 at 6-20 kAU is 0.013 and 0.006 in the first two
quartiles, 0.047 in the third and 0.132 in the fourth. What the fast wide pairs of the
third quartile are is not known from this table.

## Addition, 2026-12-09 14:16 UTC: a correction missing from the loader (the turn of the coordinate axes between the two stars); a corrected read from the stored tables, written before it is made

What was found. calcs/dr4_t3_loader.py forms the relative proper motion of a pair as the
difference of the catalogue components (pmra, pmdec) of the two stars and adds the
radial-velocity part of the perspective effect (stage 4Q). It does not remove the turn of
the local east and north directions between the two sky positions. For a co-moving pair
the component difference (star 2 minus star 1) carries, to first order,
dalpha*sin(dec)*(pmdec, -pmra). The term does not depend on the data release. It was
found today on the EDR3 velocities of the 14,071 frozen pairs while following the
per-cell read above to the wide pairs (calcs/stage4qb_rotation.py ->
data/stage4qb_rotation.txt, four gates PASS):

- the first-order formula agrees with the exact projection to 7e-7 (median);
- the term is in the velocities: the slope of the relative proper motion along the
  predicted direction on the predicted size is +0.90 at 6-50 kAU (68% interval 0.64 to
  1.22; 1 if present, 0 if absent); five pairs carry 0.75 of that fit's weight, so the
  output also gives the unweighted ratio for the pairs with a large predicted term
  (medians 0.85 to 1.33);
- its size over the velocity scale, 50 / 84 / 97.5 percent points: 0.0002 / 0.0013 /
  0.0068 at 0.2-2 kAU, 0.0024 / 0.0119 / 0.0559 at 2-6 kAU, 0.010 / 0.061 / 0.259 at
  6-20 kAU, 0.060 / 0.226 / 0.978 at 20-50 kAU;
- EDR3 pairs above 1.442 before and after its removal: 178 and 178, 101 and 100, 41 and
  39, 13 and 5 in the four separation bins;
- the ratio of the median scaled velocity at 6-30 kAU to that at 0.2-2 kAU (the quantity
  of stage 4Q, same interval method) goes from 1.0784 (1.0537 to 1.1012) to 1.0600
  (1.0368 to 1.0844); the component across the separation, which stage 4Q called immune
  to the radial-velocity term, is not immune to this one (1.1512 to 1.1296);
- the same output shows that 16 to 29 percent of the pairs per separation bin have no
  catalogue radial velocity for either star (missing values are stored as 1e20, which
  the loader's test counted as present; the weights make their correction zero), so for
  those pairs the radial-velocity part is not corrected either. Nothing is changed for
  that here.

Naive component differences of this kind are in the EDR3 scripts of the earlier stages
too. What follows for the EDR3 results and the papers is not decided here.

What it means for this read. Every round of the descriptive read so far used velocities
with this term in them. The running co-reads and the round with a node at 23.1 do so too
and continue as written. The term is large where the velocity scale is small and the
separation on the sky large, that is beyond 6 kAU, in the pairs that carry most of the
gain of the large factor.

The switch. With env T3_ROT=1 the loader subtracts the term (exact form: the tangential
velocity of each star projected on the east and north directions of the other, mean of
the two directions; positions of the catalogue, the proper motions that enter the
difference). Unset, the loader's output is bit-identical to before, on the EDR3 load and
on the DR4 load (compared for equality only).

The corrected read needs no new fit. The stored log-probabilities of the histogram cells
do not depend on the data velocities (the model takes from the data the error pools and
the counts). The reader's new mode `rebuild` forms the likelihood tables as (histogram of
the loaded pairs) times (stored cell log-probabilities), as the bootstrap already does
for resampled histograms. With the switch unset it reproduces the stored tables of the
round ending at 16.5 to 1.6e-11 and the reader's 108 rows, quartile-mean lines and
edge-rule line exactly (data/dr4_t3_read_read_dy_rebuild.txt). What stays uncorrected:
the frozen sample was selected on EDR3 velocities with the term in them, and the model's
selection step is unchanged.

A third term of the same order is neither in the data correction nor in the model: the
two stars of a pair are at slightly different distances, and converting both proper
motions with one distance leaves (systemic tangential velocity) times (difference in
distance over distance) along the systemic motion. The difference in distance is not
measurable per pair, so this term cannot be removed from the data; it would have to be
put into the model. Its scale, kappa_geo = (systemic tangential velocity) times (angular
separation) over the velocity scale, is printed by step 1 below (EDR3 pairs, 16 / 50 / 84
percent points: 0.012 / 0.034 / 0.103 at 6-20 kAU and 0.067 / 0.183 / 0.435 at 20-50
kAU). The noise factor multiplies formal errors that are smaller than this in the wide
bins, so it may be standing in for geometry there. That is a candidate, not a result.

Steps, in this order, after this addition is public:

1. calcs/dr4_t3_rot_counts.py dr4: without a model, pairs in the two upper velocity
   bands by quartile and separation bin before and after (two checks: same pairs in both
   loads; the load with the switch unset reproduces the fitted histograms); and the pairs
   beyond 6 kAU split at their median kappa_geo, velocities with the switch on.
2. calcs/dr4_t3_read.py rebuild with T3_ROT=1 on calcs/dr4_t3_cfg_read_dy.json with 2,000
   resamples.

Statements, with my probability:

- (o) third quartile, 6-20 kAU: at least 10 of the 12 pairs above 1.442 stay above it:
  0.75;
- (p) third quartile, 20-50 kAU: at most 1 of the 3 stays above it: 0.5;
- (q) the edge rule still fires on the corrected tables (more than half of the factor's
  posterior on the top node in at least one configuration): 0.6; in fewer than 12 of 36
  configurations (0 included): 0.7;
- (r) the largest preferred amplitude per companion node (rows of the external
  convention; uncorrected 0.20, 0.10, 0.10) changes by at most 0.10 at every node: 0.7;
- (s) the reader's line on the data stays LIMIT: 0.8; it is kept in 200 to 600 of 2,000
  resamples: 0.6.

- (t) quartiles 1 to 3 together, beyond 6 kAU, switch on: the median scaled velocity of
  the half with the larger kappa_geo exceeds that of the other half by at least 5
  percent: 0.75 (the EDR3 velocities of the same pairs, EDR3 quartiles, give 0.591
  against 0.549);
- (u) same pairs: the half with the larger kappa_geo holds at least 1.5 times as many
  pairs above 1.442 as the other half: 0.65.

No letter fires in any case; 35 and 8 do not move.

## Addition, 2026-12-09 14:20 UTC: the corrected read is in

Step 1 (calcs/dr4_t3_rot_counts.py dr4 -> data/dr4_t3_rot_counts.txt, run 14:18:02 UTC,
after the addition above was public in eead484 at 14:17:48 UTC; two checks PASS).

- Third quartile, pairs above 1.442: 12 before and 10 after at 6-20 kAU ((o) hit), 3 and
  0 at 20-50 kAU ((p) hit).
- All kept pairs: 41 and 37, 14 and 8 in the two wide bins; unchanged below 6 kAU (175
  and 101).
- Pairs beyond 6 kAU of quartiles 1 to 3, split at the median kappa_geo (0.0410), switch
  on: the median scaled velocity is 0.5378 in the lower half and 0.5931 in the upper; 6
  and 17 pairs lie above 1.442. (t) and (u) hit. By quartile the lower half has 0.543,
  0.527, 0.543 and the upper half 0.562, 0.584, 0.666; the medians at 0.2-2 kAU are
  0.512, 0.537, 0.527.

Step 2 (calcs/dr4_t3_read.py rebuild with T3_ROT=1, run 14:19:00 UTC ->
data/dr4_t3_read_read_dy_rebuild_rot.txt; the run with 2,000 resamples is reported when
it ends). Against the uncorrected round ending at 16.5:

- the largest change of a table entry is 18.25 in lnL;
- the edge rule fires in 7 of 36 configurations (largest share 0.737), down from 12
  (0.920); (q) hit in both parts;
- preferred amplitude, rows of the external convention, largest per companion node:
  0.20, 0.00, 0.00 (uncorrected 0.20, 0.10, 0.10); 18 of the 108 rows change and all
  stay at or below 0.20; (r) hit;
- the reader's line is no longer LIMIT. Its clause D0 < 10 fails in one configuration
  (BE, 101, node 0.10, env1.5: 10.03), so none of the four lines holds. (s) missed: I
  had given 0.8 to LIMIT staying.

The line still reads "not readable as final", and no letter fires.

Reading, mine, not a result. The split by kappa_geo is the new fact: the wide pairs
with a small geometric scale are within a few percent of the close pairs, and the excess
sits in the half with the large scale. That half is also the wider half in separation,
so this table does not separate geometry from a dependence on separation. A table that
holds the internal acceleration fixed and splits by the systemic proper motion would,
and it can be made on the EDR3 velocities first.

## Addition, 2026-12-09 14:36 UTC: bootstrap of the corrected read

data/dr4_t3_read_read_dy_rebuild_rot_boot.txt (T3_ROT=1, 2,000 resamples, ended 14:34:31
UTC). No line holds on the data. Over the resamples the whole LIMIT conjunction holds in
369 of 2,000 (uncorrected round ending at 16.5: 370 of 2,000; 1,900 would be needed), the
other three lines in 0. The second part of (s) hit (200 to 600). The edge-rule line is
the one of the corrected read above (7 of 36 configurations).

The same day two stages on the EDR3 catalogue followed (LOG.md, stages 4QB and 4QC):
with the axis turn removed, the remaining geometric terms (the depth term and the
radial-velocity term of the pairs without a catalogue radial velocity) account for about
one point of the six-point excess of the wide pairs' median scaled velocity.

## Addition, 2026-12-10 11:55 UTC: the round with a node at 23.1 and the four co-reads are in; the same five reads with the axis turn removed, written before they are made

What is in (velocities as registered, without the axis-turn correction; commits 07007da
and 8e46a39, LOG.md lines of 2026-12-10).

- Round with a node at 23.1 (tags dwn, dw0, dw1): the edge rule is not printed. No
  extended-grid configuration keeps more than half of the factor's posterior on the top
  node (largest share 0.342). The capped rows reproduce the first pass exactly, and
  against the round ending at 16.5 nothing moves by more than 0.08. The grid extension
  ends here. The reader's line on the data is LIMIT and it is kept in 375 of 2,000
  resamples, so no line stands.
- Co-reads on the grid ending at 16.5: DT = 0, the DR4 parallax and T = 5.49 yr leave the
  largest preferred amplitude per companion node within 0.10 of the main round. With the
  quality quartiles formed from the EDR3 ruwe the capped conventions prefer up to 0.40,
  X05 falls to +4.68, and the edge rule is printed in 2 of 36 configurations instead of
  12. So both the size of the noise factor and how firmly an amplitude of 0.5 is
  disfavoured depend on which release's quality statistic sorts the pairs.

What is run next. The reader's mode `rebuild` with `T3_ROT=1` on the five configs
(calcs/dr4_t3_cfg_read_dw.json, _dz, _dq, _dp, _dt), from the stored cell probabilities
of each round, no new fit. The environment of each read is the one of its round
(`T3_QMEM=edr3` for dq, `T3_PLX=dr4` for dp). The config dw is also run with 2,000
resamples.

Pass mark, fixed here: each corrected rebuild is preceded by the same command with the
switch unset, and the largest difference between rebuilt and stored strata tables must
be below 1e-9 (the bar of the reader). A config that misses it is not read corrected.

Statements with probabilities, written before the runs.

- (v) Round with 23.1, corrected: the edge rule is not printed. 0.9.
- (w) Same read: the largest preferred amplitude per companion node on the rows of the
  external convention is 0.20, 0.00, 0.00, as in the corrected read on the grid ending
  at 16.5. 0.8.
- (x) Same read: LIMIT fails on the data through one configuration only (BE, 101, node
  0.10, env1.5, D0 = 10.03), because the capped rows do not depend on the added nodes.
  0.95. Over 2,000 resamples the LIMIT conjunction holds in 300 to 450. 0.8.
- (y) DT = 0, DR4 parallax, T = 5.49 yr, corrected: the largest preferred amplitude over
  all rows is at most 0.20 in each of the three. 0.85. The edge rule is printed in fewer
  configurations than in the uncorrected co-read (14, 13, 15) in each of the three. 0.8.
- (z) EDR3 quartile membership, corrected: the largest preferred amplitude over all rows
  is at least 0.30. 0.55. The edge rule is printed in at most 2 of 36. 0.75. LIMIT
  fails. 0.85.

Nothing here restarts Test 3. No letter fires and no credence moves.

## Addition, 2026-12-10 11:59 UTC: the EDR3 fits with the axis turn removed (the EDR3 co-read and stage 4QD), pass marks and statements written before they are made

The stages 4QB and 4QC changed the model-free ratio of the EDR3 sample. The fitted
numbers of the EDR3 sample have not been read on corrected velocities yet. The stored
cell probabilities allow it without a new fit, on EDR3 as on DR4. No DR4 table is read
here.

(1) The EDR3 co-read of this file (calcs/dr4_t3_cfg_edr3x.json, strata tables id20,
noise grid ending at 8.4): the reader's `rebuild`, first with the switch unset (pass
mark below 1e-9), then with `T3_ROT=1`. Uncorrected, the largest preferred amplitude at
the companion node 0.10 is 0.40 over all rows and 0.30 on the external rows, the largest
D0 is +11.01, the smallest X05 +6.78, and no line holds.

(2) Stage 4QD, a new script calcs/stage4qd_edr3_refit.py -> data/stage4qd_edr3_refit.txt.
It rebuilds the tables of the identity regression of the registration (strata tables
b2id; full-sample cube a2id, leakage rule) from the loader's histogram with the switch
unset and set, and reads them with the two readers behind Paper 1's fit numbers, taken
from their source: the combiner of calcs/stage11b_r1read.py for the strata and the one
of calcs/stage12a_kernel_read.py for the full sample.

Pass marks of stage 4QD, fixed here.

- G1: with the switch unset the rebuilt strata tables and full-sample cubes equal the
  stored ones within 1e-9.
- G2: with the switch unset the printed numbers are reproduced to their printed digits:
  for the strata the "new" rows of data/stage11b_r1read.txt (the drop at amplitude 0.5
  per quartile and joint, the marginal amplitudes); for the full sample the per-run and
  seed-mean values of the amplitude and of the gain over Newton under the adopted
  companion prior in data/stage12a_kernel_read.txt (0.64 at +10.0 and 0.68 at +8.7 as
  seed means). If the identity tables are not the tables behind a printed file, the
  script says which and by how much, and that part of G2 is reported as not checkable,
  not as passed.
- G3: the two loads hold the same 14,071 pairs with the same quality quartile and the
  same separation bin.

Statements with probabilities, written before either run.

- (E1) EDR3 co-read, corrected: the largest preferred amplitude over all rows at the node
  0.10 is at most 0.30. 0.6. The largest D0 is below 8. 0.6. No line holds. 0.85.
- (E2) Full sample, corrected: the gain over Newton (seed mean) falls by at least 3 in
  both families (from +10.0 and +8.7). 0.65.
- (E3) Full sample, corrected: the amplitude (seed mean) is below 0.55 in both families
  (from 0.64 and 0.68). 0.5. It stays above 0.20 in both. 0.75.
- (E4) Strata, corrected: the joint drop at amplitude 0.5 is larger in size than
  uncorrected in at least three of the four runs (uncorrected -22.12, -34.48, -12.65,
  -26.54). 0.7. The marginal amplitude of the clean strata stays at or below 0.05 in all
  four. 0.85.

What happens to Paper 1 with these numbers is the author's decision. Nothing in the
papers is edited here.

## Addition, 2026-12-10 12:02 UTC: the model-free ratio of medians on the DR4 velocities with the axis turn removed, written before it is run

The model-free ratio of this read (median scaled velocity at 6-30 kAU over the one at
0.2-2 kAU) was printed on 2026-12-08 for the DR4 proper motions without the axis-turn
correction: 1.062 (1.039 to 1.094) on the 14,001 pairs that pass the error cut of
calcs/stage4q_perspective.py. On EDR3 the correction took the ratio from 1.0784 to
1.0600 (stage 4QB).

Script: calcs/dr4_t3_rot_ratio.py. It takes the scaled velocity of the loader for the
14,070 kept pairs, with the switch unset and set, and prints the ratio with the
definition and bootstrap of stage 4QB, for all pairs and by quality quartile. Its run
on EDR3 (data/dr4_t3_rot_ratio_edr3.txt) reproduces both values of stage 4QB with their
intervals (check 2 PASS). The pass mark for the DR4 run is check 1 (the two loads hold
the same pairs).

Statements with probabilities, written before the DR4 run.

- (R1) All kept pairs: the correction lowers the ratio by 0.010 to 0.030. 0.75.
- (R2) All kept pairs, corrected: the 68% interval lies entirely above 1.010, the value
  that the remaining geometric terms gave on EDR3 (stage 4QC). 0.75.
- (R3) All kept pairs, corrected: the ratio is below the corrected EDR3 value 1.0600.
  0.6.

No letter fires and no credence moves.

## Addition, 2026-12-10 12:14 UTC: the corrected reads are in (five DR4 reads, the EDR3 co-read, the model-free ratio)

Each run was made after the addition naming it was public (11:55:33, 11:59:32 and
12:02:51 UTC; runs 11:56 to 11:59, 12:00 and 12:03 UTC, resamples ended 12:13:31 UTC).

Five DR4 reads with the axis turn removed (data/dr4_t3_read_read_<key>_rebuild_rot.txt;
the pass mark was met by all five: with the switch unset the rebuilt tables equal the
stored ones within 1.1e-11 to 1.3e-11).

- Round with a node at 23.1: the edge rule is not printed (largest top-node share
  0.012). (v) hit. Largest preferred amplitude per companion node on the external rows
  0.20, 0.00, 0.00. (w) hit. LIMIT fails on the data through one configuration (BE, 101,
  node 0.10, env1.5, D0 = 10.03). First part of (x) hit. Over 2,000 resamples the LIMIT
  conjunction holds in 370 (data/dr4_t3_read_read_dw_rebuild_rot_boot.txt); second
  part of (x) hit (300 to 450; the uncorrected round had 375).
- DT = 0: largest preferred amplitude over all rows 0.20; edge rule in 10 of 36
  configurations (uncorrected 14); LIMIT holds.
- DR4 parallax: the two capped conventions prefer 0.40 at the node 0.10 (D0 up to
  +12.54); edge rule in 9 of 36 (13); LIMIT fails (D0 at or above 10 in four
  configurations).
- T = 5.49 yr: largest preferred amplitude 0.20; edge rule in 7 of 36 (15); LIMIT fails
  (D0 up to +10.24, two configurations).
- First part of (y) missed, to which I had given 0.85: the read with the DR4 parallax
  reaches 0.40. Second part hit (10, 9, 7 against 14, 13, 15).
- EDR3 quartile membership: largest preferred amplitude 0.40 over all rows (0.20 on the
  external rows), D0 up to +15.76, X05 down to +5.41, edge rule in 3 of 36, LIMIT fails.
  (z): first part hit, second missed (3, not at most 2), third hit.

In the capped conventions the correction raises D0 in some configurations (main round:
+8.41 to +10.03; EDR3 quartiles: +11.88 to +15.76) while the rows with a free noise
factor stay at or below +6.26. No configuration comes near the marks of a detection
(amplitude at least 0.5 and D0 at least 25).

EDR3 co-read with the axis turn removed (data/dr4_t3_read_edr3x_rebuild_rot.txt; pass
mark met, 1.3e-11): at the node 0.10 the largest preferred amplitude over all rows
stays 0.40 (external rows 0.30 to 0.40); the largest D0 falls from +11.01 to +7.68; the
smallest X05 rises from +6.78 to +8.94; no line holds. (E1): first part missed, second
and third hit.

Model-free ratio on DR4 (calcs/dr4_t3_rot_ratio.py dr4 -> data/dr4_t3_rot_ratio.txt,
check 1 PASS), median scaled velocity at 6-30 kAU over 0.2-2 kAU, 68% interval:

- all 14,070 kept pairs: 1.0521 (1.0300 to 1.0868) uncorrected, 1.0467 (1.0198 to
  1.0665) corrected. (R1) missed: the correction lowers the DR4 ratio by 0.005, not by
  0.010 to 0.030. (R2) and (R3) hit.
- quartiles 1 to 3: 1.0641 to 1.0600 (1.0376 to 1.0788); EDR3 for comparison 1.0772 to
  1.0631 (1.0414 to 1.0923).
- by quartile, corrected: 1.069, 1.021, 1.153, 1.198 (EDR3 quartiles of the EDR3
  velocities: 1.096, 1.034, 1.056, 1.105). The third quartile, the one that asks for the
  large noise factor, has the largest ratio of the three clean ones on DR4.

Reading, mine, not a result. With the axis turn removed the wide pairs of the same
frozen sample are faster than the close pairs by 6.0 percent in the EDR3 velocities and
by 4.7 percent in the DR4 velocities, where the geometric terms left in the data
predict about 1 percent (stage 4QC, EDR3). The fits put this either into an amplitude
of 0.2 to 0.4 at a D0 of 10 to 16 when the noise factor is capped, or into the noise
factor when it is free. They cannot tell the two apart on this sample, and that is
what the read shows.

## Addition, 2026-12-10 12:14 UTC: stage 4QD, first run; the addition of 11:59 named the wrong full-sample cube; the run on the right one, written before it is made

Stage 4QD ran once (calcs/stage4qd_edr3_refit.py -> data/stage4qd_edr3_refit.txt,
12:11:09 UTC, after the addition of 11:59 was public at 11:59:32 UTC).

An error of mine in that addition. It called the full-sample cube of the identity
regression (a2id) the cube behind Paper 1's full-sample numbers. It is not. The script
checked before reading anything: a2id equals the cube of stage 8L-b (tag lker, the
older selection switches and the eccentricity sector at 0.95) to the last bit and
differs by up to 1.2e3 in lnL from the cubes of stage 12A (tag lker90), which Paper 1's
adopted numbers 0.64 at +10.0 and 0.68 at +8.7 were printed from. So the full-sample
part of G2 is NOT CHECKABLE on a2id, as the pass mark provided for, and is not passed.

Gates. G1 PASS (strata tables 1.1e-11, cubes 4.4e-11). G2 strata PASS: the strata tables
b2id are the tables behind data/stage11b_r1read.txt exactly, and 12 of 12 printed
strings are reproduced. G2 full sample not checkable; the same reader path on the
stored lker90 cubes reproduces all six printed values. G3 PASS (14,071 pairs, same
quartile and separation bin; 640 pairs change their velocity cell).

Strata, uncorrected -> corrected (the numbers of Paper 1's Section 6.3):

- joint drop at amplitude 0.5 of the clean strata: -22.12 -> -21.67, -34.48 -> -31.93,
  -12.65 -> -13.48, -26.54 -> -26.91;
- marginal amplitude of the clean strata: 0.036 -> 0.002, 0.000 -> 0.000, 0.027 ->
  0.001, 0.001 -> 0.011.
- (E4): the drop is larger in size in two of four runs, so the first part missed; the
  second part hit.

Full sample on a2id, uncorrected -> corrected, seed means: amplitude 0.613 -> 0.604 and
0.668 -> 0.615, gain over Newton +24.47 -> +22.44 and +20.90 -> +21.75. These are not
Paper 1's adopted numbers and (E2), (E3) are not scored on them.

What is run next. The same script on the cube a2c
(data/stage7j_cube_full_lker90_t3a2c_{seed}_{law}.npy, with its stored cell
probabilities), which equals the lker90 cubes to the last bit (printed by the first
run). Pass marks as fixed at 11:59, with the full-sample part of G2 now checkable: with
the switch unset the six printed values of data/stage12a_kernel_read.txt must be
reproduced. (E2) and (E3) are scored on this run as written. Having seen the numbers on
a2id I now expect (E2) and the first part of (E3) to miss, and I add:

- (E5) On a2c the seed-mean amplitude changes by less than 0.08 in both families. 0.8.
  The seed-mean gain over Newton changes by less than 3 in size in both. 0.65.

## Addition, 2026-12-10 12:19 UTC: the split of the kinematics by companion label (DR4.md 9A.5 and 9B item 6), written before it is run

DR4.md 9A.5 announced "a split of the EDR3 kinematics by label (pairs with and without a
flagged companion)", and 9B item 6 kept it: "reported as planned and carries no cell".
It has not been made yet. The labels are in hand: pull A carries the astrometry_origin
of every counterpart, and the table of 2026-12-09 printed their counts (1,481 kept pairs
have at least one component whose astrometry in gaia_source comes from a non-single-star
solution: 885 acceleration, 444 two-body orbit, 152 multiple orbits; some pairs carry
two types).

Why now. With the axis turn removed the wide pairs are faster than the close pairs by
6.0 percent (EDR3 velocities) and 4.7 percent (DR4 velocities), and the geometric terms
left in the data give about 1 percent. The model has one companion fraction per stratum
at every separation. If flagged companions are more common among the wide pairs, or
their pairs faster there, part of the excess is theirs.

Script: calcs/dr4_t3_label_split.py -> data/dr4_t3_label_split.txt. A pair is flagged if
at least one counterpart has an astrometry_origin beginning with nss_. Tables: flagged
share by separation bin; median scaled velocity of flagged and unflagged pairs by bin;
the ratio of medians 6-30 kAU over 0.2-2 kAU for all, unflagged and flagged pairs, on
the DR4 and the EDR3 velocities of the same 14,070 pairs, with the switch T3_ROT unset
and set. Pass marks: the five checks of the script (same pairs; counterparts; label
counts equal to the table of 2026-12-09; the DR4 row of all pairs equal to
data/dr4_t3_rot_ratio.txt; the EDR3 load equal to stage 4QB).

Two limits, known before the run. The DR4 velocities of this read come from the
single-star solution of every star, flagged or not, so a flagged star's proper motion
still holds its orbital motion. And the label finds only the companions that the
release could solve; a pair without a label is not a pair without a companion.

Statements with probabilities, written before the run.

- (L1) The flagged share is larger at 6-30 kAU than at 0.2-2 kAU. 0.5.
- (L2) On the corrected DR4 velocities the flagged pairs have a median scaled velocity
  more than 5 percent above the unflagged pairs of the same bin: at 0.2-2 kAU, 0.8; at
  6-30 kAU, 0.7.
- (L3) On the corrected DR4 velocities the ratio of medians of the unflagged pairs is
  lower than that of all pairs (1.0467). 0.55. It stays above 1.02. 0.7.

The split carries no cell. No letter fires and no credence moves.

## Addition, 2026-12-10 12:20 UTC: the split by companion label is in

calcs/dr4_t3_label_split.py -> data/dr4_t3_label_split.txt, run 12:19:26 UTC, after the
addition above was public at 12:19:21 UTC; five checks PASS. A correction to that
addition: the flagged pairs are 1,460 of 14,070 (0.104; 54 with both components
flagged), not 1,481, which was the sum over solution types.

- Share of flagged pairs by separation: 0.105 at 0.2-2 kAU, 0.104 at 2-6, 0.100 at 6-20,
  0.075 at 20-50; 0.097 at 6-30. It does not rise with separation. (L1) missed. In
  quartiles 1 to 3 the share is 0.05 at every separation. In the fourth quartile it
  rises from 0.23 at 0.2-2 kAU to 0.40 at 6-30 kAU.
- Flagged pairs are faster than unflagged pairs of the same separation, and more so the
  wider the pair: by a factor 1.20, 1.32, 1.38 at 0.2-2, 2-6, 6-20 kAU on the corrected
  DR4 velocities (1.34 at 6-30) and 1.24, 1.39, 1.50 on the corrected EDR3 velocities
  (1.41 at 6-30). Both parts of (L2) hit.
- Ratio of medians 6-30 kAU over 0.2-2 kAU, corrected velocities, 68% interval:

  | pairs | DR4 velocities | EDR3 velocities |
  |---|---|---|
  | all 14,070 | 1.0467 (1.0221-1.0686) | 1.0601 (1.0381-1.0828) |
  | unflagged, 12,610 | 1.0406 (1.0206-1.0661) | 1.0427 (1.0194-1.0727) |
  | flagged, 1,460 | 1.1677 (1.1026-1.2202) | 1.1877 (1.1463-1.2600) |
  | quartiles 1 to 3 | 1.0600 (1.0386-1.0770) | 1.0637 (1.0413-1.0907) |
  | quartiles 1 to 3, unflagged | 1.0590 (1.0323-1.0780) | 1.0559 (1.0408-1.0875) |
  | quartile 4, unflagged | 1.2149 (1.1275-1.2901) | 1.2204 (1.1447-1.2872) |

  Both parts of (L3) hit. (The intervals of the first row differ in the fourth decimal
  from data/dr4_t3_rot_ratio.txt because every row here starts its own generator; check
  4 reproduces that file with its order of draws.)

Reading, mine, not a result. The pairs in which the release itself solved a companion
show, model-free, what a companion does: the wider the pair, the larger the excess in
units of its orbital velocity, 17 to 19 percent between the two separation ranges. That
is the signature a low-acceleration boost would have. Taking those pairs out lowers the
ratio of the whole sample (to 1.041 and 1.043), almost all of it through the fourth
quartile. It does not lower the ratio of the three clean quartiles, which keep few
flagged pairs: 1.059 and 1.056 unflagged, against about 1.01 from the geometric terms.
The unflagged pairs of the fourth quartile, with a poor astrometric fit and no solved
companion, have 1.21. So what is left in the clean quartiles is either companions the
release could not solve or something else, and this table cannot say which.

## Addition, 2026-12-10 12:21 UTC: stage 4QD on the cube behind Paper 1's full-sample numbers

calcs/stage4qd_edr3_refit.py --cube a2c -> data/stage4qd_edr3_refit_a2c.txt, run 12:20:09
UTC, after the addition naming it was public at 12:15:01 UTC. G1 PASS (1.1e-11 and
5.1e-11), G2 strata PASS (12 of 12), G2 full sample PASS (with the switch unset the six
printed values of data/stage12a_kernel_read.txt are reproduced), G3 PASS.

Full sample under the adopted companion prior, uncorrected -> corrected:

| run | amplitude | gain over Newton |
|---|---|---|
| simple, 31 | 0.593 -> 0.517 | +5.42 -> +7.62 |
| simple, 101 | 0.690 -> 0.618 | +14.48 -> +13.99 |
| BE, 31 | 0.729 -> 0.773 | +8.26 -> +10.21 |
| BE, 101 | 0.633 -> 0.760 | +9.09 -> +9.97 |
| simple, seed mean | 0.642 -> 0.567 | +9.95 -> +10.80 |
| BE, seed mean | 0.681 -> 0.767 | +8.67 -> +10.09 |

The companion fraction stays on the node 0.20 in every run. With the fraction pinned at
0.10 the amplitude is 0.71 to 0.92 before and 0.77 to 0.86 after, at a gain of +28 to
+35 before and +24 to +32 after; pinned at 0.35 it is 0 in every run, before and after.

Statements. (E2) missed: the gain does not fall, it rises by 0.85 and 1.41. (E3): below
0.55 missed (0.567 and 0.767), above 0.20 hit. (E5): amplitude change below 0.08 missed
(-0.074 and +0.086), gain change below 3 hit. (E4) as in the first run.

Reading, mine, not a result. The fit numbers behind Paper 1 move by less than they
differ between the two realizations of the model: the clean strata still prefer zero and
exclude an amplitude of 0.5 by 13 to 32, and the full-sample amplitude is 0.57 and 0.77
at a gain of about +10. I had expected the correction to cost the full-sample fit a
third of its gain and it cost nothing. What changed in the EDR3 results is the
model-free ratio (1.078 to 1.060, stage 4QB) and the count of fast pairs at 20-50 kAU
(13 to 5). The comparison of that count with the model in Paper 1 has not been redone.
What happens to Paper 1 is the author's decision.

## Addition, 2026-12-11 12:25 UTC: a third pull (columns of gaia_source for the stars of pull A) and five tables towards the cleanest pairs, written before the pull is made

The pull is named in the dated addition of 2026-12-11 to PREREG-DR4-T3T4.md. Script:
calcs/dr4_t3_pull_c.py (the stars of pull A by identifier, parts of 3,000 rows, jobs
recorded in data/dr4_t3_jobs.json; its report prints row and null counts only). The
tables: calcs/dr4_t3_clean.py -> data/dr4_t3_clean.txt. All velocities with the axis
turn removed (T3_ROT=1), on the 14,070 pairs, from DR4 and from EDR3 proper motions.
"Ratio" is the median scaled velocity at 6-30 kAU over that at 0.2-2 kAU with the 16th
and 84th percentile of 400 resamples (a 68 percent interval, as in the tables so far).

Where the read stands. Ratio 1.047 (1.022-1.069) on DR4 and 1.060 (1.038-1.083) on EDR3;
the geometric terms left in the data give about 1.01. Pairs in which the release solved
a companion are faster than the others by a factor 1.20 at close and 1.34 at wide
separations; without them the ratio is 1.041 and 1.043. The question of these tables:
does the remaining excess shrink when the pairs are made cleaner, and by which cut.

A. Proper motions of the companion solutions. The stars with an nss_ label take pmra and
pmdec of gaia_source in place of the single-star solution: orbit stars only (two-body
and multiple orbits), acceleration stars only, all flagged stars, and all stars. Printed
per group of pairs (unflagged; at least one orbit star; acceleration only) and
separation bin: pairs, median scaled velocity, the same over the unflagged median; and
the ratio of all pairs. Known before the run: an orbit solution gives the motion of the
centre of mass; an acceleration solution gives the proper motion at the reference epoch,
which still holds the orbital motion; and a companion adds mass that the photometric
masses do not count, a factor that does not depend on the separation of the wide pair.

B. A ladder of cumulative cuts, thresholds fixed here from common practice and not from
these data:
1. no star with an nss_ label;
2. the pair at least 3 arcsec apart on the sky, and neither star flagged blended or
   unreliable_astrometry in DR4;
3. RUWE below 1.2 for both stars in EDR3 and in DR4;
4. image shape: ipd_frac_multi_peak at most 2 percent and ipd_gof_harmonic_amplitude
   below 0.1 for both stars in EDR3 and in DR4 (the DR4 column ipd_frac_multi_peak is
   read as percent if its largest value in the pull exceeds 1, as a fraction otherwise);
5. spectroscopy: no star with rv_assumed_sb2 set, with fraction_double_lined above 0.1,
   or with rv_renormalised_gof above 4 on at least 10 transits; and, where both stars
   have a DR4 radial velocity, their difference not larger than the escape velocity at
   the projected separation (1.414 times the circular velocity) plus 3 times its error;
6. colour-magnitude diagram: no star more than 0.4 mag brighter than the ridge of the
   sample at its colour (ridge = median absolute G magnitude in bins of 0.1 mag in
   BP-RP over the 28,140 stars, bins of at least 20 stars, interpolated; EDR3
   photometry and parallaxes; a star without a colour does not pass);
7. proper motion stable between the releases: for both stars the chi-square of the
   difference of the EDR3 and DR4 single-star proper motions at most 9.21 (two degrees
   of freedom, 1 percent), with the covariance C(EDR3) - C(DR4) (the EDR3 covariance
   alone where that difference is not positive definite), rescaled so that the median
   over the unflagged stars with RUWE below 1.2 is that of a chi-square with two degrees
   of freedom; EDR3 proper motions of stars brighter than G = 13 first put on the frame
   of the faint stars (table E);
8. quiet sky: the catalogue's density of sources around the pair (Sigma18) not above
   the median of the 14,070 pairs.
Printed per rung: pairs at 0.2-2 and at 6-30 kAU, the ratio on both velocity sets, and
the median total mass, distance and DR4 velocity error of the pairs in the two bins.
And every cut alone on the unflagged pairs: pairs removed, the median scaled velocity
of the removed over the kept pairs per bin, the ratio of the kept.

Known before the run. There are 1,361 pairs at 6-30 kAU. The interval of the ratio is
0.047 wide now and grows as the rungs remove pairs, so the ladder can show a large
change and cannot tell 1.05 from 1.01 at its upper rungs. A cut also changes the mix of
masses and distances, and rung 2 removes pairs from the close bin only. A pair that
passes every rung is not a pair known to be without a companion: faint companions with
periods of decades to centuries pass all of them.

C. Three splits that keep the numbers large, on the unflagged pairs and on the pairs of
rung 6: the ratio at the 25th, 50th, 75th and 90th percentile and the share of pairs above
1.414 per bin (a boost of all velocities moves every quantile by the same factor; a
minority of pairs with a kick moves the upper quantiles and the share above 1.414 more);
the ratio for the nearer and the farther half of the pairs; the ratio for the lower and
the upper half in total mass.

D. The perspective term with DR4 radial velocities: share of pairs with a radial
velocity for at least one star (catalogue against DR4) and the ratio with the DR4 values.

E. EDR3 proper motions of the bright stars. Cantat-Gaudin and Brandt (2021,
arXiv:2103.07432) give a rotation of the EDR3 proper-motion frame of stars brighter
than G = 13 against that of the faint stars, up to 0.08 mas/yr, with a correction (their
Table 1 and appendix function, taken from version 1 of the arXiv text). It has never
been applied in this program. A pair with one star on each side of G = 13 carries a
spurious relative proper motion. Needs no DR4 column beyond those in hand. Printed: the
EDR3 ratio before and after for all pairs and for pairs with both stars fainter, both
brighter, one of each; and the slope of the difference of the EDR3 and DR4 proper motions
on the published correction over the unflagged stars brighter than G = 13 with RUWE
below 1.2 (1 if DR4 is on the frame of the faint stars and the published values hold;
control: stars at 13 to 14 with the last row of the table, where 0 is expected).

Pass marks: the same pairs in every load; every star of the kept pairs found in the
pull with the label of pull A; the unchanged proper-motion mappings reproduce the
loader's velocities exactly, for DR4 and for EDR3; the rows "all pairs" and "unflagged"
reproduce the strings of data/dr4_t3_rot_ratio.txt and data/dr4_t3_label_split.txt; the
catalogue's own radial velocities passed through the replacement path reproduce the
velocities within 1e-9; stars at G of 13 or fainter are unchanged by the correction of
E. Reported without a mark: the share of single stars whose proper motion in gaia_source
equals that of the single-star table within 1e-6 mas/yr.

Statements with probabilities, written before the pull.

- (A1) Pairs with an orbit star, 0.2-2 kAU: the median scaled velocity changes by less
  than 5 percent when the orbit stars take the proper motion of their solution. 0.65.
- (A2) The same pairs at 6-30 kAU: it falls by more than 5 percent. 0.5.
- (A3) Acceleration-only pairs, 0.2-2 kAU: it changes by less than 5 percent. 0.75.
- (A4) All pairs, all flagged stars on their solutions: ratio within 0.010 of 1.0467.
  0.75.
- (B1) Rung 6 on DR4: ratio below that of the unflagged pairs (1.0406). 0.35. Above
  1.02. 0.75.
- (B2) Rung 8 on DR4: the interval is wider than 0.07. 0.85.
- (B3) A cut alone, 6-30 kAU, DR4: the removed pairs have the larger median. RUWE 0.85;
  image shape 0.7; spectroscopy 0.6; colour-magnitude 0.7; stable proper motion 0.75;
  quiet sky 0.5.
- (C1) Unflagged pairs on DR4: the ratio at the 75th percentile is larger than at the
  25th. 0.6.
- (C2) Unflagged pairs on DR4: the farther half has the larger ratio. 0.55.
- (D1) With DR4, more than 95 percent of the pairs have a radial velocity for at least
  one star. 0.6. The ratio on DR4 changes by less than 0.010. 0.8.
- (E1) EDR3, all pairs: the ratio with the correction is lower than without. 0.75. Lower
  by more than 0.004. 0.45.
- (E2) The slope lies between 0.5 and 1.5. 0.6.

These tables are part of the descriptive read. No letter fires and no credence moves.

## Addition, 2026-12-11 12:38 UTC: the third pull and tables A to E are in; rung 4 of the ladder did not cut what it was meant to cut; follow-up tables F, written before they are run

The pull: ten archive jobs created 2026-12-11 12:25:11 to 12:30:19 UTC (ids and times in
data/dr4_t3_jobs.json), 28,142 rows, one for every row of pull A that is in gaia_source
(data/dr4_t3_pullC_report.txt). The tables: data/dr4_t3_clean.txt. Two runs stopped on
errors of the script and printed nothing (a star without a proper motion in gaia_source;
the catalogue's null colour, stored as 1e20); the third ran through at 12:33 UTC; the
file is the rerun of 12:37 UTC with one more line of diagnosis under the failed check
and the same numbers.

One check FAILED: the catalogue's own radial velocities passed through the replacement
path reproduce the velocities within 3.2e-9, not 1e-9. The 3 pairs above the mark have
no catalogue radial velocity for either star; there the loader reads the catalogue's
null value 1e20 as a velocity with weight 1e-40, which leaves 2e-8 km/s where the
replacement path has 0. For the pairs with at least one catalogue radial velocity the
difference is 0. The other six checks pass.

A correction. The addition of today to PREREG-DR4-T3T4.md says that for the stars with a
companion solution gaia_source holds the proper motion of that solution. It does so for
533 of the 604 orbit stars (all 152 with multiple orbits, 381 of 452 with a two-body
orbit). For the 910 acceleration stars and 71 two-body stars the proper motion in
gaia_source is null. So the acceleration solutions could not be tried and statement (A3)
is not testable.

A. For the 26,518 single stars the two tables give the same proper motion. For the orbit
stars the solution's proper motion differs from the single-star one by 0.033 mas/yr in
the median (0.22 at the 90th percentile). With it, the median scaled velocity of the
595 pairs with an orbit star changes by +0.1 percent at 0.2-2 kAU and by -3.4 percent at
6-30 kAU (68 pairs); they stay faster than the unflagged pairs by a factor 1.16, 1.32
and 1.30 in the three bins (1.16, 1.30, 1.34 before). Ratio of all pairs 1.0467 ->
1.0438. The motion of the centre of mass does not remove the excess of these pairs.

B. The ladder on DR4 (EDR3 in brackets), pairs at 0.2-2 / 6-30 kAU:
0 all 1.0467 (1.0601), 9,949 / 1,361; 1 no label 1.0406 (1.0427), 8,907 / 1,229;
2 three arcsec 1.0431 (1.0454), 7,672 / 1,229; 3 RUWE 1.0654 (1.0641), 5,129 / 977;
4 image shape 0.9966, interval 0.976-1.034 (1.0168), 1,628 / 397; 5 spectroscopy 0.9996
(1.0081), 1,521 / 361; 6 colour-magnitude 1.0231, interval 0.995-1.070 (1.0411),
1,347 / 323; 7 stable proper motion 1.0265 (1.0452), 1,303 / 307; 8 quiet sky 1.1021,
interval 1.028-1.209 (1.0835), 600 / 146.

Rung 4 removed 73 percent of the unflagged pairs, and not for the reason it was written
for. Counted afterwards, without velocities: of the 12,610 unflagged pairs, 995 fail on
the EDR3 multi-peak share, 203 on the EDR3 harmonic amplitude, 1,083 on the DR4
multi-peak share, and 9,167 on the DR4 harmonic amplitude. The DR4 column
ipd_gof_harmonic_amplitude has a median of 0.111 over these stars (0.12 to 0.19 for
stars brighter than G = 13, 0.07 to 0.09 for fainter ones) where the EDR3 column has
0.017. The threshold 0.1 is EDR3 practice and does not mean in DR4 what it means there.
I had fixed the scale rule for the multi-peak column and not looked for one here. Rungs
4 to 8 are therefore "DR4 harmonic amplitude below 0.1" plus the later cuts, a selection
whose meaning is not known; they are reported as run. That selection alone leaves a
ratio of 0.9988 (0.9753-1.0344) on 27 percent of the unflagged pairs, and the removed
pairs are faster than the kept ones by a factor 0.997, 1.044 and 1.066 in the three bins.

Every cut alone (removed over kept median at 0.2-2 / 2-6 / 6-30 kAU): RUWE 1.11 / 1.17 /
1.09 (4,019 pairs removed); spectroscopy 1.07 / 1.06 / 1.05 (1,432); colour-magnitude
1.11 / 1.04 / 1.02 (2,579); stable proper motion 1.25 / 1.44 / 1.01 (1,543); quiet sky
0.97 / 1.00 / 0.91 (the removed half lies in the denser sky). No cut alone except the
harmonic amplitude lowers the ratio of the kept pairs; RUWE, colour-magnitude and stable
proper motion raise it to 1.06.

C. Unflagged pairs: ratio at the 25th, 50th, 75th, 90th percentile 1.012 (0.974-1.048),
1.041, 1.038, 1.038; share above 1.414: 0.014 at 0.2-2 kAU, 0.030 at 2-6, 0.025 at 6-30.
Nearer half (within 105 pc) 0.998 (0.967-1.037), farther half 1.067 (1.037-1.103).
Lower half in total mass 1.034, upper half 1.056.

D. A radial velocity for at least one star: 73.1 percent of the pairs in the catalogue,
99.3 percent with DR4 (both stars: 23.8 and 88.6). Ratio of all pairs 1.0467 -> 1.0438,
unflagged 1.0406 -> 1.0359.

E. EDR3, all pairs: 1.0601 -> 1.0659 with the correction; unflagged 1.0427 -> 1.0351.
By class, as read: both stars at 13 or fainter 1.098 (1.050-1.164), both brighter 1.121
(1.081-1.179), one of each 0.995 (0.966-1.036); on DR4 proper motions 1.094, 1.124 and
0.974 (0.953-1.006). The slope of the EDR3 minus DR4 proper motions on the published
correction is 1.375 (1.369-1.380) over 11,280 bright single stars and 0.020 in the
control at 13 to 14: the rotation of the EDR3 bright frame is in these data, 37 percent
larger against DR4 than the published table, and it does not move the ratio by more than
0.008 in either direction.

Statements: (A1) hit; (A2) missed (-3.4 percent); (A3) not testable; (A4) hit; (B1) both
parts hit, through rung 4 as described; (B2) hit (0.18); (B3) five of six hit, quiet sky
missed; (C1) hit; (C2) hit; (D1) both hit; (E1) both missed (the ratio rose by 0.006);
(E2) hit.

What the tables show together. The ratio is not one number. It is 0.97 to 1.12 between
the magnitude classes, 1.00 and 1.07 for the nearer and the farther half, 1.00 and 1.07
below and above 0.1 in the DR4 harmonic amplitude. These differences are as large as the
excess under study, and the intervals of the upper rungs are 0.07 to 0.18 wide.

F. Follow-up tables, defined after reading A to E, so their statements are informed by
what was seen and prove less than those above. Option `follow` of the same script ->
data/dr4_t3_clean_follow.txt. On the unflagged pairs, ratio on both velocity sets with
the median mass and distance of the two bins:
F1. thirds of the pair's rank in the harmonic amplitude at fixed magnitude (each star
ranked among the sample's stars of the same 1-mag bin in G, the pair taking the larger
rank), for the DR4 column and, separately, for the EDR3 column;
F2. the three magnitude classes of E, each split at the median of the DR4 rank;
F3. thirds of the magnitude difference of the two stars;
F4. the nearer and the farther half, each split at the median of the DR4 rank.

- (F1) DR4 rank, DR4 velocities: the highest third has a larger ratio than the lowest.
  0.7. The lowest third is below 1.03. 0.6.
- (F1b) EDR3 rank, DR4 velocities: the highest third has a larger ratio than the lowest.
  0.55.
- (F2) The upper half has the larger ratio in all three magnitude classes. 0.4. In at
  least two. 0.75.
- (F3) The third with the most alike stars has a larger ratio than the third with the
  most unlike. 0.7.
- (F4) In the farther half, the upper half of the rank has the larger ratio. 0.65.

All of this is part of the descriptive read. No letter fires and no credence moves.

## Addition, 2026-12-11 12:41 UTC: the follow-up tables F are in; one more table (G) on the pairs of two alike stars, written before it is run

Tables F: data/dr4_t3_clean_follow.txt (run 2026-12-11 12:38:50 UTC, after the addition
defining them was public at 12:38:44 UTC; same checks, same failed mark as before).
Unflagged pairs, ratio on DR4 velocities with EDR3 in brackets.

F1. Thirds of the pair's rank in the DR4 harmonic amplitude at fixed magnitude: lowest
1.002, interval 0.985-1.043 (1.019); middle 1.068 (1.051); highest 1.112, interval
1.030-1.169 (1.138). Wide pairs per third: 566, 399, 258; close pairs: 2,529, 2,926,
3,371, so the rank also follows the separation (a close partner raises it). With the
EDR3 column in place of the DR4 one: 1.010, 1.066, 1.035.
F2. Magnitude classes, lower and upper half of the DR4 rank: both fainter than 13: 1.049
and 1.152; both brighter: 1.115 and 1.168; one of each: 0.984 and 0.934.
F3. Thirds of the magnitude difference of the two stars: most alike (median 0.34 mag)
1.182, interval 1.158-1.269 (1.213); middle (1.70 mag) 0.958, interval 0.933-0.991
(0.983); most unlike (3.99 mag) 1.034, interval 0.993-1.069 (1.019).
F4. Nearer half: 0.997 and 1.035 for the lower and upper half of the rank; farther half:
1.060 and 1.120.

Statements: (F1) both parts hit; (F1b) hit; (F2) two of three classes: first part
missed, second hit; (F3) hit; (F4) hit.

The largest contrast of the day is F3. The excess of the wide over the close pairs sits
in the third of the pairs whose two stars are most alike in brightness (1.18), and the
other two thirds have none (0.96 and 1.03). A ratio can be high because its numerator is
high or because its denominator is low. Wide binaries of two nearly equal stars are
reported to be over-abundant out to some thousand AU and to have very eccentric orbits
(El-Badry et al. 2019; Hwang et al. 2022; references from memory, to be checked at the
source before any use outside this file). A pair on a very eccentric orbit spends most
of its time near its largest separation, moving slowly and nearly along the line joining
the stars. If that population is in the close bin, it lowers the median there, and the
angle between separation and relative velocity is small.

G. Option `follow twins` of calcs/dr4_t3_clean.py -> data/dr4_t3_clean_twins.txt. For
the three thirds of F3 and the bins 0.2-2, 2-6 and 6-30 kAU: pairs, the median scaled
velocity on DR4 and on EDR3 with 68 percent intervals, and the median angle between the
separation and the relative velocity (0 to 90 degrees; 45 for directions at random).

- (G1) At 0.2-2 kAU the third with the most alike stars has a lower median scaled
  velocity than each of the other two. 0.7.
- (G2) At 6-30 kAU its median is not more than 5 percent above the larger of the other
  two. 0.6.
- (G3) At 0.2-2 kAU its median angle is lower than that of each of the other two. 0.65.

Part of the descriptive read. No letter fires and no credence moves.

## Addition, 2026-12-11 12:42 UTC: table G is in

data/dr4_t3_clean_twins.txt (run 2026-12-11 12:41:35 UTC, after the addition defining it
was public at 12:41:18 UTC; same checks, same failed mark). Unflagged pairs, DR4
velocities, 68 percent intervals.

Third with the most alike stars (median difference 0.34 mag): median scaled velocity
0.529 (0.523-0.535) at 0.2-2 kAU, 0.527 at 2-6 kAU, 0.626 (0.615-0.676) at 6-30 kAU (325
pairs); median angle 39.9 (39.2-40.6), 36.2 (34.0-37.6) and 43.2 degrees. Middle third:
0.558, 0.594, 0.535; angles 44.2, 43.9, 43.4. Most unlike third: 0.540, 0.549, 0.559;
angles 43.2, 38.4, 43.2. EDR3 velocities give the same picture (0.531, 0.524, 0.644 for
the alike third).

Statements: (G1) hit; (G2) missed; (G3) hit.

Reading. Below 6 kAU the pairs of two alike stars move more slowly than the others, by 2
to 11 percent, and more along the line joining them (40 and 36 degrees where the others
have 43 to 44 at 0.2-2 kAU): what very eccentric orbits look like. That lowers the
denominator of their ratio. But the larger part of their 1.18 is the numerator: at 6-30
kAU the alike pairs are faster than the other two thirds by 12 to 17 percent, with
directions at random, on 325 pairs. Nothing in today's tables says why. It is one
contrast among the many ratios printed today, and it was looked for only after table E
had shown the magnitude classes.

Where the day leaves the question. No cut that removes known or suspected companions
lowers the ratio; several raise it. Three splits carry the excess: the pairs of alike
stars (1.18 against 0.96 and 1.03), the farther half (1.07 against 1.00) and the pairs
with a high DR4 image-asymmetry rank (1.11 against 1.00 in the lowest third). Each
has an ordinary reading (eccentric orbits of alike pairs; companions and errors that are
harder to see farther away; companions inside a few tenths of an arcsec), and none of
these readings has been tested here on its own data. The follow-ups were chosen after
looking, so their intervals understate the play in them. With 1,229 unflagged pairs at
6-30 kAU the sample cannot carry a finer division.

Part of the descriptive read. No letter fires and no credence moves.

## Addition, 2026-12-14 13:00 UTC: whether a letter comes within reach with 2, 4 and 8 times the pairs; mocks only, written before they are run

Why. On the 14,070 pairs both mock sets vetoed DETECTION, NULL and LIMIT on reach before any
DR4 velocity was read (data/dr4_t3_gates_forecast.txt L7-24). The registration had given the
reason beforehand: "a letter must hold at every node of the companion ladder: DETECTION
fails at the 0.35 node unless the true fraction is there (a_S below 0.5 or D0 below 25), and
LIMIT fails at the 0.10 node unless the true fraction is there (X05 below 10)"
(PREREG-DR4-T3T4.md L481-484). Before a larger pair sample is considered, this addition asks
whether more pairs change that. It is planning for a possible new sample. It is not a gate
of the registration and it is not a test.

What is run. calcs/dr4_t3_read.py in mode `mocks` with the new switch `T3_MOCKMULT` = 2, 4
and 8, on the two mock sets of 2026-12-08: calcs/dr4_t3_cfg_gates.json (truths carried over
from the fit of the EDR3-configuration tables) and calcs/dr4_t3_cfg_gates_abs.json (truths =
the best fit of the DR4-configuration tables to the EDR3 velocities). Everything else is as
on 2026-12-08: the tables of the tags evn, ev0, ev1 (DR4 errors of pull A, EDR3 velocities
as stand-in; files written 11:02 to 14:17 UTC on 2026-12-08, before the first job of pull B
was created at 14:58:08 UTC), 100 mocks per truth and generating family, mock seed 20261207,
strata clauses only, environment `T3_MATCH=src T3_VEL=edr3`, and a pull directory that holds
pull A alone. Six runs; outputs data/dr4_t3_read_gates_mocks_x2.txt, _x4.txt, _x8.txt and
data/dr4_t3_read_gates_abs_mocks_x2.txt, _x4.txt, _x8.txt. About 17 minutes each on the CPU,
1.7 hours one after the other; the time does not grow with the multiplier, because a mock is
a histogram of fixed shape whatever the number of pairs in it.

The switch. With `T3_MOCKMULT` = k every mock holds k times the pairs: per quality quartile
and separation bin the real pair count times k, drawn multinomially from the same bin
probabilities of the same generating table (one draw of k n pairs, which is the pair list
repeated k times with every copy drawn independently). Truth cells, tables, the reading and
the pass marks are unchanged. Unset or 1 is the reader as it was. Identity check, made on
2026-12-14 before this addition: with the switch unset both mock sets of 2026-12-08 were run
again into new files (12:22 to 12:57 UTC). All 109 lines of each stored output are
reproduced; the only bytes that differ are the time of day in the first line and the elapsed
seconds the reader prints (14 and 16 lines), and with those fields masked the files are
byte-identical.

No DR4 velocity is read. The mocks draw their velocities from the model tables. From the
real pairs they take the number of pairs per quality quartile and separation bin
(calcs/dr4_t3_read.py L1127-1129) and nothing else; the quartiles come from the DR4 ruwe of
pull A and the tables carry the DR4 errors of pull A. The runs are made with `T3_VEL=edr3`
and a pull directory without pull B (with pull B present calcs/dr4_t3_build.py L435-437
raises), so no DR4 proper motion and no DR4 parallax is opened. No archive is asked. No test
is run and no letter can fire.

What the multiplied mocks assume, and why their reach is an upper bound.

1. The added pairs are copies of the present ones: same errors, same separations, same
   quality quartiles. A real larger sample is less well measured. By
   calcs/dr4_road_counts.py (data/dr4_road_counts.txt, a forecast from EDR3 errors times the
   measured ratio of DR4 to EDR3 errors) the pairs that could be added under the cuts of
   Paper 1's Table 1 have a forecast precision statistic of 0.019 km/s at the median, against
   0.006 km/s for the present pairs on their DR4 errors.
2. Strata clauses only: the DETECTION and NULL counts are upper bounds of the full
   conjunction (PREREG L428-432).
3. The supply. The same count gives 27,026 candidate pairs inside 200 pc (1.9 times the
   present sample), 61,996 out to 400 pc (4.4 times) and 75,135 out to 600 pc (5.3 times),
   and a new test would hold new pairs only. So k = 2 is about what 200 pc can supply, k = 4
   needs the pairs out to about 400 pc, and k = 8 is more than the catalogue holds under
   these cuts; it is run for the trend.

A reach that fails at size k in these mocks fails for a real sample of that size. A reach
that passes says only that the size does not forbid the letter.

Lines to be read. The pass marks are the registration's, unchanged: "Reach. A letter must be
returned by at least 50 of 100 mocks at one or more of its reach truths: for DETECTION,
alpha = 1.0 with any of the three companion fractions; for NULL, alpha = 0 with any of the
three; for LIMIT, alpha = 0, 0.1 or 0.2 with any of the three. A letter that fails is
vetoed." (PREREG L418-422). "False letter. A letter is vetoed if more than 5 of 100 mocks
return it at any one of these truths: for DETECTION, alpha = 0 with any of the three
companion fractions; for NULL, alpha = 0.1, 0.2 or 0.5 with any of the three; for LIMIT,
alpha = 0.5 or 1.0 with any of the three." (L423-427). "each must pass for mocks generated
from either family" (L416-417). "The false-letter gates must pass in both sets. The reach
gates must pass in the first set" (L437-438).

Fixed here, per letter and size k: the letter is "within reach at size k" when, in the
output of the first set at that multiplier, its line under "Section 11 gates" does not print
FAIL for reach, and in both sets it prints PASS for the false letter. In counts:

- DETECTION: the column "DETECTION LOWER" is at least 50 of 100 at alpha 1.0 with one of the
  companion fractions 0.10, 0.20, 0.35, for mocks generated from the simple family and for
  mocks generated from the occupation family (the fraction may differ between the two); the
  column UPPER is at most 5 at alpha 0 with each of the three fractions, both families, both
  sets. The counts are strata-clause upper bounds, so the reader prints OPEN and never PASS
  for this reach: within reach means not excluded.
- NULL: at least 50 at alpha 0 with one of the three fractions, both families; at most 5 at
  alpha 0.1, 0.2 and 0.5 with each fraction. Upper bounds as well, so OPEN at best.
- LIMIT: the lower end of the printed range is at least 50 at alpha 0, 0.1 or 0.2 with one
  of the three fractions, both families; the upper end is at most 5 at alpha 0.5 and 1.0
  with each fraction.

The reach line of the second set is printed beside it; under the registration it binds only
when the fitted inflation is large (L440-444).

A second line is read beside the gate, because the gate asks for one truth and the true
companion fraction is one unknown value. "Across the ladder at size k": the same count is at
least 50 at each of the three true companion fractions (DETECTION at alpha 1.0, NULL and
LIMIT at alpha 0), both families, first set. Where it is not, the block "Why" of the output
names the pinned node and the clause that fail.

What each outcome would mean for a new sample.

- A letter not within reach at 2, 4 and 8: under the signed rule (every letter at the nodes
  0.10, 0.20 and 0.35) no sample of this kind can return it, however many pairs. If that
  holds for all three letters, a new sample can only describe, unless the companion fraction
  is measured first or a dated amendment of 9A changes the rule. Both are the author's
  decisions.
- Within reach by the gate at k = 2 or 4, but not across the ladder: a new sample could
  return the letter only if the true companion fraction sits at the end of the ladder that
  favours it (at the present size 0.35 for DETECTION and 0.10 for LIMIT). The registration
  of a new test would have to say so, and "no letter" would remain its likely outcome.
- Within reach across the ladder at a size the catalogue can supply: the size does not
  forbid the letter at any fraction of the ladder. The added pairs would be less well
  measured than these mocks assume, so the next step would be the same mocks on tables built
  with the forecast errors of the new pairs (a table run on the GPU, hours), before any
  registration.
- LIMIT within reach and DETECTION not, or the reverse: the new test could move the
  anomaly-real number in one direction only. Its registration and the amendment of 9A would
  have to state that.
- A false-letter gate that passes at the present size and fails at a larger one: fitting at
  a wrong pinned fraction, or the difference between the two population realizations of the
  tables, grows with the number of pairs into a wrong letter. Then the tables (larger
  populations or more realizations) come before the sample.

Statements with probabilities, written before the runs.

Each on the first set unless said; "within reach" as fixed above.

- (M1) LIMIT is within reach at k = 2 / 4 / 8: 0.70 / 0.50 / 0.30. At the present size it
  misses the mark by 2 to 6 mocks of 100; what the difference between the two realizations
  of the tables adds to D0 grows with k and can take it out of reach again.
- (M2) DETECTION is within reach (not excluded) at k = 2 / 4 / 8: 0.55 / 0.75 / 0.80.
- (M3) NULL is within reach (not excluded) at one of the three sizes: 0.25.
- (M4) Some letter is within reach across the ladder at k = 4: 0.07.
- (M5) At truth alpha 1.0 with a true companion fraction of 0.10, mocks of the occupation
  family, the node 0.35 still fails "a_S>=0.5" in at least 90 of 100 at k = 8: 0.85.
- (M6) At truth alpha 0 with a true companion fraction of 0.35, the node 0.10 still fails
  the LIMIT clauses in at least 90 of 100 at k = 8, both families: 0.80.
- (M7) A false-letter gate fails at some size in one of the two sets: 0.15.
- (M8) Wall-clock of the six runs one after the other: 1.6 to 1.9 hours: 0.80.

In one sentence: more pairs are expected to bring LIMIT and DETECTION within reach of the
gate where the companion fraction happens to favour them, and to leave the ladder rule in
force, so that no letter is within reach at every fraction of the ladder.

Not read and not changed by this block: any DR4 proper motion, parallax or velocity; the
registration; DR4.md. Planning only. No letter fires and no credence moves.

## Addition, 2026-12-14 15:04 UTC: the reach forecast with 2, 4 and 8 times the pairs is in

Run on 2026-12-14 from 13:00:20 to 14:51:35 UTC, six runs one after the other, after the
addition defining them was public at 13:00:12 UTC (commit 6f7e774). calcs/dr4_t3_read.py in mode `mocks`
with `T3_MOCKMULT` = 2, 4 and 8 on the two mock sets of 2026-12-08, as planned: 100 mocks per
truth and generating family, mock seed 20261207, strata clauses only. Outputs
data/dr4_t3_read_gates_mocks_x2.txt, _x4.txt, _x8.txt (first set) and
data/dr4_t3_read_gates_abs_mocks_x2.txt, _x4.txt, _x8.txt (second set); size 1 is the stored
pair of 2026-12-08, data/dr4_t3_read_gates_mocks.txt and data/dr4_t3_read_gates_abs_mocks.txt.
No DR4 proper motion, parallax or velocity was read and no archive was asked: the mocks draw
their velocities from the model tables and take from the real pairs only the number of pairs
per quality quartile and separation bin, times k (L5 of each new output: 28140, 56280 and
112560 pairs in place of 14070). This is planning for a possible new sample. It is not a
gate of the registration and not a test. The result: with more pairs DETECTION is no longer
excluded by the gate (k = 2, 4 and 8), LIMIT passes the gate at k = 2 only and is below the
mark again at 4 and 8, and NULL is returned by no mock at any size. No letter is within
reach across the ladder at any size: DETECTION reaches 50 of 100 only where the true
companion fraction is 0.35, and LIMIT only where it is 0.10, and there only at k = 2.

### By the gate

The gate lines stand under "Section 11 gates": L101 (DETECTION), L102 (NULL) and L103
(LIMIT) in the two outputs of size 1, and L102, L103, L104 in the six new ones. Each cell
gives the two words the line prints after its arrows (reach, then false letter) and its
"reach max" ranges for mocks generated from the simple family and from the occupation family
(BE in the outputs), in that order. "false max" is 0-0 for both families on all 24 lines.
"Within reach" is the plan's definition (L1252-1254): the first set does not print FAIL for
reach, and both sets print PASS for the false letter.

| letter | k | first set | second set | within reach |
|---|---|---|---|---|
| DETECTION | 1 | FAIL, PASS (0-79; 0-12) | FAIL, PASS (0-76; 0-15) | no |
| DETECTION | 2 | OPEN, PASS (0-100; 0-82) | OPEN, PASS (0-100; 0-81) | yes: not excluded |
| DETECTION | 4 | OPEN, PASS (0-100; 0-99) | OPEN, PASS (0-100; 0-94) | yes: not excluded |
| DETECTION | 8 | OPEN, PASS (0-100; 0-100) | OPEN, PASS (0-100; 0-100) | yes: not excluded |
| NULL | 1 | FAIL, PASS (0-0; 0-0) | FAIL, PASS (0-0; 0-0) | no |
| NULL | 2 | FAIL, PASS (0-0; 0-0) | FAIL, PASS (0-0; 0-0) | no |
| NULL | 4 | FAIL, PASS (0-0; 0-0) | FAIL, PASS (0-0; 0-0) | no |
| NULL | 8 | FAIL, PASS (0-0; 0-0) | FAIL, PASS (0-0; 0-0) | no |
| LIMIT | 1 | FAIL, PASS (44-44; 48-48) | FAIL, PASS (46-46; 35-35) | no |
| LIMIT | 2 | PASS, PASS (56-56; 56-56) | PASS, PASS (54-54; 58-58) | yes |
| LIMIT | 4 | FAIL, PASS (45-45; 46-46) | FAIL, PASS (38-38; 33-33) | no |
| LIMIT | 8 | FAIL, PASS (29-29; 24-24) | FAIL, PASS (16-16; 11-11) | no |

The three lines of the first set at k = 2 in full (data/dr4_t3_read_gates_mocks_x2.txt
L102-104), the others have the same form:

    DETECTION: reach at alpha [1.0] -> OPEN; false letter at alpha [0.0] -> PASS  (simple: reach max 0-100, false max 0-0; BE: reach max 0-82, false max 0-0)
    NULL: reach at alpha [0.0] -> FAIL; false letter at alpha [0.1, 0.2, 0.5] -> PASS  (simple: reach max 0-0, false max 0-0; BE: reach max 0-0, false max 0-0)
    LIMIT: reach at alpha [0.0, 0.1, 0.2] -> PASS; false letter at alpha [0.5, 1.0] -> PASS  (simple: reach max 56-56, false max 0-0; BE: reach max 56-56, false max 0-0)

For DETECTION and NULL the counts are upper bounds (strata clauses only), so the reader can
print OPEN and never PASS for their reach. "Within reach" for DETECTION therefore means not
excluded by these mocks, and nothing more; for NULL the outputs could have said OPEN at best
and say FAIL. The reader's closing lines read the same way: "DETECTION: undecided (reach not
decidable from upper bounds)" at k = 2, 4 and 8 (L106 of each new output, both sets), "NULL:
vetoed (reach)" at every size (L107; L106 at size 1), "LIMIT: allowed" at k = 2 (L108, both
sets) and "LIMIT: vetoed (reach)" at k = 4 and 8 (L108).

The reach of the second set is printed beside the first, as the plan said; under the
registration it binds only when the fitted inflation is large (PREREG-DR4-T3T4.md L440-444).
Its words are the same as the first set's for every letter and size.

LIMIT has three reach truths (alpha 0, 0.1 and 0.2). At alpha 0.1 and 0.2 it is returned by
at most 9 of 100 at size 1, at most 2 at k = 2 and by none at k = 4 and 8 (first set), so
its reach rests on the truth alpha 0 with a companion fraction of 0.10 alone.

### Across the ladder

Read from the two tables of each first-set output, "generated with law simple" and
"generated with law BE" (rows at L45-60 and L66-81 in the output of size 1, at L46-61 and
L67-82 in the new ones). DETECTION: column "DETECTION LOWER/UPPER (s)", the number before
the slash, rows alpha 1.0. NULL: column "NULL", rows alpha 0.0. LIMIT: column "LIMIT", rows
alpha 0.0 (one number is printed: lower and upper end coincide, as in the gate lines).
Entries are simple / BE, of 100 mocks.

| letter, truth | k | true fraction 0.10 | 0.20 | 0.35 | across the ladder |
|---|---|---|---|---|---|
| DETECTION, alpha 1.0 | 1 | 0 / 0 | 1 / 0 | 79 / 12 | no |
| DETECTION, alpha 1.0 | 2 | 0 / 0 | 14 / 0 | 100 / 82 | no |
| DETECTION, alpha 1.0 | 4 | 0 / 0 | 13 / 0 | 100 / 99 | no |
| DETECTION, alpha 1.0 | 8 | 0 / 0 | 5 / 0 | 100 / 100 | no |
| NULL, alpha 0 | 1 | 0 / 0 | 0 / 0 | 0 / 0 | no |
| NULL, alpha 0 | 2 | 0 / 0 | 0 / 0 | 0 / 0 | no |
| NULL, alpha 0 | 4 | 0 / 0 | 0 / 0 | 0 / 0 | no |
| NULL, alpha 0 | 8 | 0 / 0 | 0 / 0 | 0 / 0 | no |
| LIMIT, alpha 0 | 1 | 44 / 48 | 1 / 2 | 0 / 0 | no |
| LIMIT, alpha 0 | 2 | 56 / 56 | 0 / 2 | 0 / 0 | no |
| LIMIT, alpha 0 | 4 | 45 / 46 | 0 / 0 | 0 / 0 | no |
| LIMIT, alpha 0 | 8 | 29 / 24 | 0 / 0 | 0 / 0 | no |

By the second line no letter is within reach across the ladder at k = 1, 2, 4 or 8. With
eight times the pairs DETECTION is returned by all 100 mocks of both families where the
true fraction is 0.35, by at most 5 where it is 0.20 and by none where it is 0.10.

Why, from the block "Why" of the same outputs (first set; L86-91 and L93-98 at size 1,
L87-92 and L94-99 in the new ones). Per true companion fraction, generating family and
pinned node: the mocks of 100 that pass the node's conjunction and, in brackets, the clause
failing most often among the failures with its count, as printed. A letter needs all three
pinned nodes.

DETECTION LOWER at truth alpha 1.0 (a: a_S>=0.5; D: D0>=25):

| true fraction | family | pinned node | k = 1 | k = 2 | k = 4 | k = 8 |
|---|---|---|---|---|---|---|
| 0.10 | simple | 0.10 | 97 (D 3) | 100 | 100 | 100 |
| 0.10 | simple | 0.20 | 31 (D 69) | 74 (a 26) | 96 (a 3) | 100 |
| 0.10 | simple | 0.35 | 0 (D 100) | 0 (a 100) | 0 (a 100) | 0 (a 100) |
| 0.10 | BE | 0.10 | 60 (D 38) | 91 (a 9) | 100 | 99 (a 1) |
| 0.10 | BE | 0.20 | 1 (D 98) | 3 (a 97) | 0 (a 100) | 0 (a 100) |
| 0.10 | BE | 0.35 | 0 (a 100) | 0 (a 100) | 0 (a 100) | 0 (a 100) |
| 0.20 | simple | 0.10 | 100 | 100 | 100 | 100 |
| 0.20 | simple | 0.20 | 93 (D 7) | 100 | 100 | 100 |
| 0.20 | simple | 0.35 | 1 (D 99) | 14 (a 83) | 13 (a 87) | 5 (a 95) |
| 0.20 | BE | 0.10 | 91 (D 9) | 100 | 100 | 100 |
| 0.20 | BE | 0.20 | 26 (D 73) | 88 (a 8) | 98 (a 2) | 100 |
| 0.20 | BE | 0.35 | 0 (a 100) | 0 (a 100) | 0 (a 100) | 0 (a 100) |
| 0.35 | simple | 0.10 | 100 | 100 | 100 | 100 |
| 0.35 | simple | 0.20 | 100 | 100 | 100 | 100 |
| 0.35 | simple | 0.35 | 79 (D 21) | 100 | 100 | 100 |
| 0.35 | BE | 0.10 | 100 | 100 | 100 | 100 |
| 0.35 | BE | 0.20 | 90 (D 10) | 100 | 100 | 100 |
| 0.35 | BE | 0.35 | 12 (D 88) | 82 (a 17) | 99 (a 1) | 100 |

At k = 2, 4 and 8 DETECTION fails across the ladder at the pinned node 0.35, on the clause
a_S>=0.5: with a true fraction of 0.10 the node passes in 0 of 100 at every size, both
families (the clause fails in 100); with a true fraction of 0.20 it passes in 14, 13 and 5
(simple; the clause fails in 83, 87 and 95) and in 0 (BE; 100). With mocks of the
occupation family and a true fraction of 0.10 the node 0.20 fails as well (3, 0 and 0 pass;
a_S>=0.5 fails in 97, 100 and 100).

LIMIT clauses (X05>=10, D0<10) at truth alpha 0 (X: X05>=10; D: D0<10):

| true fraction | family | pinned node | k = 1 | k = 2 | k = 4 | k = 8 |
|---|---|---|---|---|---|---|
| 0.10 | simple | 0.10 | 46 (X 50) | 64 (D 31) | 58 (D 42) | 40 (D 60) |
| 0.10 | simple | 0.20 | 88 (X 8) | 84 (D 16) | 71 (D 29) | 57 (D 43) |
| 0.10 | simple | 0.35 | 100 | 98 (D 2) | 99 (D 1) | 98 (D 2) |
| 0.10 | BE | 0.10 | 48 (X 49) | 62 (D 34) | 58 (D 42) | 37 (D 63) |
| 0.10 | BE | 0.20 | 91 (X 6) | 83 (D 16) | 69 (D 31) | 52 (D 48) |
| 0.10 | BE | 0.35 | 99 (D 1) | 96 (D 4) | 99 (D 1) | 98 (D 2) |
| 0.20 | simple | 0.10 | 1 (X 96) | 0 (D 98) | 0 (D 100) | 0 (D 100) |
| 0.20 | simple | 0.20 | 48 (X 49) | 55 (D 44) | 41 (D 59) | 26 (D 74) |
| 0.20 | simple | 0.35 | 97 (X 2) | 94 (D 6) | 91 (D 9) | 82 (D 18) |
| 0.20 | BE | 0.10 | 2 (X 98) | 2 (D 96) | 0 (D 100) | 0 (D 100) |
| 0.20 | BE | 0.20 | 44 (X 52) | 55 (D 43) | 47 (D 53) | 26 (D 74) |
| 0.20 | BE | 0.35 | 98 (X 1) | 96 (D 4) | 89 (D 11) | 84 (D 16) |
| 0.35 | simple | 0.10 | 0 (X 100) | 0 (X 100) | 0 (X 100) | 0 (X 100) |
| 0.35 | simple | 0.20 | 1 (X 98) | 0 (X 99) | 0 (D 100) | 0 (D 100) |
| 0.35 | simple | 0.35 | 84 (D 9) | 85 (D 15) | 68 (D 32) | 64 (D 36) |
| 0.35 | BE | 0.10 | 0 (X 100) | 0 (X 100) | 0 (X 100) | 0 (X 100) |
| 0.35 | BE | 0.20 | 0 (X 100) | 2 (X 97) | 0 (D 100) | 0 (D 100) |
| 0.35 | BE | 0.35 | 82 (X 15) | 81 (D 19) | 76 (D 24) | 73 (D 27) |

At k = 2, 4 and 8 LIMIT fails across the ladder at the pinned node 0.10. With a true
fraction of 0.35 the node passes in 0 of 100 at every size, both families, on the clause
X05>=10 (100). With a true fraction of 0.20 it passes in 0, 0 and 0 (simple) and 2, 0 and 0
(BE), and the clause failing most often is D0<10 (98, 100 and 100; 96, 100 and 100). With a
true fraction of 0.35 the node 0.20 fails as well (at most 2 pass). At k = 4 and 8 the count
is below 50 at the true fraction 0.10 too: there the nodes 0.10 and 0.20 pass in 58 and 58,
71 and 69 of 100 at k = 4 and in 40 and 37, 57 and 52 at k = 8, and the clause failing most
often is D0<10.

NULL: the block "Why" has no part for NULL, so the outputs name no node and no clause. The
column NULL is 0 at every truth of every table in all eight outputs.

### The eight statements

Each on the first set, "within reach" as fixed in the plan. A statement is counted as a hit
when what happened is the side it gave more than 0.5.

- (M1) LIMIT within reach at k = 2 / 4 / 8, stated 0.70 / 0.50 / 0.30. Came out: yes at
  k = 2 (PASS, 56 and 56 of 100; false letter PASS in both sets), no at k = 4 (FAIL, 45 and
  46), no at k = 8 (FAIL, 29 and 24). k = 2: happened, hit. k = 4: did not happen; stated at
  even odds, so neither hit nor miss. k = 8: did not happen, hit.
- (M2) DETECTION within reach (not excluded) at k = 2 / 4 / 8, stated 0.55 / 0.75 / 0.80.
  Came out: OPEN at all three sizes, false letter PASS in both sets. Happened three times:
  three hits.
- (M3) NULL within reach (not excluded) at one of the three sizes, stated 0.25. Came out:
  FAIL at all three, 0 of 100 at every truth. Did not happen: hit.
- (M4) Some letter within reach across the ladder at k = 4, stated 0.07. Came out: none
  (DETECTION 0 of 100 at a true fraction of 0.10, LIMIT 0 at 0.20 and 0.35, NULL 0
  everywhere). Did not happen: hit.
- (M5) At truth alpha 1.0, true fraction 0.10, mocks of the occupation family, the node
  0.35 still fails "a_S>=0.5" in at least 90 of 100 at k = 8, stated 0.85. Came out: the
  node passes in 0 and the clause fails in 100 (data/dr4_t3_read_gates_mocks_x8.txt L88).
  Happened: hit.
- (M6) At truth alpha 0, true fraction 0.35, the node 0.10 still fails the LIMIT clauses in
  at least 90 of 100 at k = 8, both families, stated 0.80. Came out: the node passes in 0 of
  100 in both families, X05>=10 failing in 100 (same output, L98 and L99). Happened: hit.
- (M7) A false-letter gate fails at some size in one of the two sets, stated 0.15. Came
  out: all 18 gate lines of the six new outputs print PASS for the false letter, with "false
  max 0-0" for both families. Did not happen: hit.
- (M8) Wall-clock of the six runs one after the other 1.6 to 1.9 hours, stated 0.80. Came
  out: 13:00:20 to 14:51:35 UTC, 6675 s, 1.85 hours (a GPU job of another task shared the
  machine from 14:11 UTC). Happened: hit.

Of the twelve scored events eleven fell on the side given the larger probability and one was
stated at even odds. The plan's sentence in advance was: "more pairs are expected to bring
LIMIT and DETECTION within reach of the gate where the companion fraction happens to favour
them, and to leave the ladder rule in force, so that no letter is within reach at every
fraction of the ladder" (L1318-1320). Its first part holds for DETECTION at the three sizes
and for LIMIT at k = 2 and not for LIMIT at k = 4 and 8; its last part holds at every size.

### What it means for a new sample

In the cases the plan listed (L1279-1299), with nothing added to them.

DETECTION at k = 2, 4 and 8, and LIMIT at k = 2: the second case. "Within reach by the gate
at k = 2 or 4, but not across the ladder: a new sample could return the letter only if the
true companion fraction sits at the end of the ladder that favours it (at the present size
0.35 for DETECTION and 0.10 for LIMIT). The registration of a new test would have to say so,
and "no letter" would remain its likely outcome." (L1284-1287). The favoured ends are the
same at every size run: 0.35 for DETECTION and 0.10 for LIMIT.

NULL: the first case, its first sentence. "A letter not within reach at 2, 4 and 8: under
the signed rule (every letter at the nodes 0.10, 0.20 and 0.35) no sample of this kind can
return it, however many pairs." (L1279-1280). The sentence that follows it in the plan
begins "If that holds for all three letters"; it holds for NULL alone, so that sentence does
not apply.

DETECTION and LIMIT together at k = 4 and 8, where DETECTION is not excluded and LIMIT is
not within reach: the fourth case, in its reverse form. "LIMIT within reach and DETECTION
not, or the reverse: the new test could move the anomaly-real number in one direction only.
Its registration and the amendment of 9A would have to state that." (L1293-1295). At k = 2
both are within reach by the gate and this case does not apply.

The third case (within reach across the ladder at a size the catalogue can supply) applies
to no letter at any size. The fifth (a false-letter gate that passes at the present size
and fails at a larger one) did not occur.

Caveats, as fixed in the plan before the runs (L1222-1239):

1. The multiplied mocks are an upper bound on reach. The added pairs are copies of the
   present ones, with the same errors, separations and quality quartiles, and a real larger
   sample is less well measured: a forecast precision statistic of 0.019 km/s at the median
   for the pairs that could be added, against 0.006 km/s for the present pairs on their DR4
   errors (L1224-1229). "A reach that fails at size k in these mocks fails for a real sample
   of that size. A reach that passes says only that the size does not forbid the letter."
   (L1238-1239).
2. Strata clauses only: the DETECTION and NULL counts are upper bounds of the full
   conjunction (L1230-1231).
3. The supply: 27,026 candidate pairs inside 200 pc (1.9 times the present sample), 61,996
   out to 400 pc (4.4 times) and 75,135 out to 600 pc (5.3 times), and a new test would hold
   new pairs only. k = 2 is about what 200 pc can supply, k = 4 needs the pairs out to about
   400 pc, and k = 8 is more than the catalogue holds under these cuts; it was run for the
   trend (L1232-1236).

### What the plan did not anticipate, as observed

1. LIMIT does not gain steadily with the number of pairs. At alpha 0 with a true fraction of
   0.10 it is returned by 44 and 48 of 100 at size 1, by 56 and 56 at k = 2, by 45 and 46 at
   k = 4 and by 29 and 24 at k = 8 (first set; second set 46 and 35, 54 and 58, 38 and 33,
   16 and 11). It passes the mark of 50 at one size only, by 6 mocks of 100 in both families
   (by 4 and 8 in the second set), and at k = 8 it stands below its count at the present
   size. The plan's M1 allowed for a fall (0.70 / 0.50 / 0.30); it did not say the count
   would end below the present one.
2. In mocks without a signal, read at their own companion fraction, the LIMIT clauses pass
   less often as k grows beyond 2, and the clause that fails is D0<10. True fraction 0.10,
   node 0.10: 46 and 48 pass at size 1 (X05>=10 fails in 50 and 49), then 64 and 62, 58 and
   58, 40 and 37 (D0<10 fails in 31 and 34, 42 and 42, 60 and 63). True fraction 0.20, node
   0.20: 48 and 44, 55 and 55, 41 and 47, 26 and 26. True fraction 0.35, node 0.35: 84 and
   82, 85 and 81, 68 and 76, 64 and 73. The median D0 printed for the same truths at k = 8
   is +0.00 in all six rows (that median is of one configuration; the conjunction runs over
   every convention, fitting law and option). The plan's M1 named one possible source (the
   difference between the two realizations of the tables). The outputs do not separate
   sources, and none is asserted here.
3. The clause that fails changes between the present size and the larger ones. At size 1
   the failures at the unfavoured nodes are mostly D0>=25 for DETECTION and X05>=10 for
   LIMIT. From k = 2 on every DETECTION failure listed is a_S>=0.5, and the LIMIT failures
   are D0<10 except at the node 0.10 with a true fraction of 0.35 (X05>=10, 100 at every
   size) and at the node 0.20 with that fraction at k = 2. With a true fraction of 0.20 the
   node 0.10 fails LIMIT on D0<10 from k = 2 on (98, 100 and 100; 96, 100 and 100), where
   the registration gave "X05 below 10" as the reason for that node (PREREG-DR4-T3T4.md
   L481-484, quoted in the plan).
4. DETECTION is returned at half the amplitude. At truth alpha 0.5 with a true fraction of
   0.35, mocks of the simple family return DETECTION in 3, 49, 81 and 87 of 100 at k = 1, 2,
   4 and 8 (first set; second set 2, 30, 71 and 87); mocks of the occupation family in 0 at
   every size (first set) and in 0, 1, 2 and 1 (second set). With a true fraction of 0.20
   one mock of 100 returns it, in the second set at k = 8 (simple family). Alpha 0.5 is a
   gated truth of neither DETECTION gate (reach is read at alpha 1.0, the false letter at
   alpha 0), and the plan does not mention this row.
5. DETECTION at alpha 0 with a companion fraction of 0.50, the row reported without a gate
   (PREREG-DR4-T3T4.md L446-447): 0 of 100 in the four tables of size 1, and 1 of 100 in
   four of the twelve tables of the new outputs (first set k = 4, BE; first set k = 8,
   simple; second set k = 2, simple; second set k = 4, BE). At the gated truths no mock
   returns a false letter in any of the eight outputs.
6. Counts that do not rise with k, and families that differ. DETECTION at alpha 1.0 with a
   true fraction of 0.20, simple family: 1, 14, 13 and 5 of 100 in the first set and 0, 14,
   13 and 28 in the second; occupation family 0 at every size in both sets.
7. SMALL-AMPLITUDE (no gate) is returned by no mock at any truth in any of the eight
   outputs.
8. Run time. The plan said about 17 minutes each and that the time does not grow with the
   multiplier. The two runs at k = 2 took 1037 and 1050 s, the four at k = 4 and 8 took
   1222, 1092, 1136 and 1138 s (mock time printed by the reader: 1022 and 1036 s, then 1208,
   1078, 1122 and 1125 s; 1032 and 1027 s in the stored runs of size 1). A GPU job of
   another task shared the machine from 14:11 UTC; the slowest run, the first set at k = 4,
   had ended at 13:55:29.

Not read and not changed by this block: any DR4 proper motion, parallax or velocity; the
registration; DR4.md. Planning only. No test was run, no letter fires and no credence moves.
