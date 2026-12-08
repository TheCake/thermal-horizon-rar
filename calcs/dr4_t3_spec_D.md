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

## Addition, 2026-12-08 15:10 UTC: the pair-count check of the model-free ratios failed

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
