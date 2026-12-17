# WB1 devtest: plan of the one test query on pairs already read (2026-12-17)

Written and pushed before the query. Script: calcs/dr4_wb1_pull.py as committed in b0e9ca8, mode `devtest`; its dry output is data/dr4_wb1_pull_dry.txt.

1. What is tested. Whether the Gaia archive can match the two releases itself. The EDR3 identifiers are uploaded; inside the archive the query joins gaiadr3.gaia_source on them, moves each position from J2016.0 to J2017.5 with IVO_EPOCH_PROP_POS, and cone-matches gaiadr4.all_source_astrometry at 60.01 mas (60 mas plus Test 3's tolerance of 0.01 mas), keeping rows with astro_pipeline = 3, an identifier present in gaiadr4.gaia_source, and a G difference (DR4 minus EDR3) from -0.25 to +0.35 or a null DR4 G. The script then keeps a star's row only if it is the single candidate and has a six-parameter solution. This is the rule of Test 3 (PREREG-DR4-T3T4.md Section 1 with its addition A3 (a)). The test runs on the 14,071 pairs of data/dr4_t0_ids.csv, the pairs already read under Test 3. If it works, the new test can match its candidates without any motion of a candidate pair reaching this machine.

2. What goes up and what comes back. Uploaded: 28,142 rows (two stars per pair) with three columns: pair, star, source_id (the EDR3 identifier). They are sent in 10 jobs of at most 3,000 rows. Returned, per candidate row: pair, star, edr3_source_id, source_id, ref_epoch, astro_pipeline, astrometric_params, quality_flag, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe, astrometric_gof_al, visibility_periods_used, unreliable_astrometry, blended, phot_g_mean_mag, astrometry_origin. No proper motion, position, parallax or radial velocity column is requested or returned. These pairs were already read in full under Test 3, proper motions included.

3. Pass mark and meaning. DEVTEST_MIN = 0.995. The comparison is per pair. The reference is the stored Test 3 match, data/dr4_t3_pull/t3cp.csv (columns star, source_id; 28,141 stars; SHA-256 8f0938f9dc59a53debafc0674f1e476f6c5f78a5f29236cd27c51fc9ac24999d, computed for this plan). The denominator is the pairs with both stars in that file (14,070). A pair counts as reproduced when both of its stars get an archive-side counterpart and both DR4 identifiers equal the stored ones. A pair with a star that has no archive-side counterpart (no candidate, several candidates, or not six-parameter) counts as not reproduced. A pair with a star that had no counterpart in Test 3 is outside the denominator, whatever the archive returns for it. PASS if reproduced / 14,070 is at least 0.995, otherwise FAIL.

4. Also recorded. Every job is appended to data/dr4_wb1_jobs.jsonl with its job id and creation time the moment the archive returns them, and again with its end state, query text and SHA-256 of what went up and came down. The script as committed in b0e9ca8 records the submission time of each job but not its run time; one commit after this plan and before the query adds the run time of each job to the record (against the anonymous limit of 60 s per job) and changes nothing else. The query text of the completed jobs is the call form of the epoch propagation that the archive accepted. Counts of stars with no row, several candidates or no six-parameter solution, and of null and 1e20 values per column, are written beside the result.

5. Attempts. A query the archive rejects (syntax, a limit, a timeout) is recorded with its job id and error. The script is then corrected by a commit before the next attempt. No correction changes the pass mark, the returned columns or the uploaded rows.

6. What follows. PASS: the registration of the new test uses the archive-side match. FAIL: it uses the local match of Test 3, and the blind on the candidates is declared a blind by procedure, not by information.

7. Scope. The test reads nothing of any candidate pair of the new test. It is not a test of gravity and moves no credence.

8. Statement of the main session before the query: PASS 0.70; the first attempt accepted by the archive without a correction 0.35.

## Addition, 2026-12-17 18:34 UTC: the outcome

Four attempts between 18:24 and 18:31 UTC on 2026-12-17. The archive aborted each of them at its anonymous limit of 60 s, on the first part, and returned no rows: with 3,000 uploaded rows (the joined statement), with 500 rows, with 500 rows and the cone statement alone, and with 20 rows. Job ids, creation times and run times are in data/dr4_wb1_jobs.jsonl (the run times there are measured on this machine and include the polling: 63 to 74 s). The run time did not fall with the number of rows, so smaller parts do not help. The call form of IVO_EPOCH_PROP_POS raised no syntax error; whether it gives the right positions was not tested. The corrections between the attempts are the commits 4b21c3c, 9925f6e and 60cdd2e (after e68d907, which added the run times to the record); none of them changes the pass mark, the uploaded rows, the returned columns, the cone, the G window or the one-candidate rule. Two further attempts would have been allowed and were not used.

This is neither a PASS nor a measured FAIL in the sense of item 3: nothing came back to compare. It is taken as the second branch of item 6, the cautious one: the archive-side match is not available to an anonymous user, and the registration of the new test uses the local match of Test 3, with the blind on the candidates declared a blind by procedure. Not tried: the longer limits of a logged-in user.

Statements against the outcome. PASS, 0.70: did not come. The first attempt accepted without a correction, 0.35: did not come.

No row of any kind came down; nothing of a candidate pair of the new test was read; moves no credence.
