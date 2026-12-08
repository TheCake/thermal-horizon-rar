<!-- Working specification written before the code it describes; kept as written,
     except that its paragraph of working limits for the helper and the words naming
     files outside the repository (the draft registration, a scratch log) are left out.
     The draft registration of Tests 3 and 4 becomes PREREG-DR4-T3T4.md. -->

# Block C: from pulled DR4 rows to the loader's arrays (spec, 2026-12-08)

Written by the main loop BEFORE any code of this block. Pass marks below are fixed here.
Existing code to read: calcs/dr4_t3_loader.py
(whole, 179 lines), calcs/dr4_t3_spec_A.md section 2, the lines around `t3_load(` in
calcs/stage7j_marginal.py (L440-470, L585-595), calcs/stage9i_finealpha.py (L60-95,
L500-510), calcs/stage9j_stdext.py (L45-80, L445-452), calcs/dr4_t3_read.py (L520-530),
calcs/stage4q_perspective.py L33-42.

## C.1 What is built

1. `calcs/dr4_t3_build.py` (new). Module constants: `T_EPOCH_SHIFT = 1.5` (J2016.0 to
   J2017.5), `R_MATCH_MAS = 60.0`, `DG_LO, DG_HI = -0.25, 0.35` (G of DR4 minus G of EDR3,
   limits included), `SIXPAR = 95`, `LOST_STOP = 0.05`, `NULLQ_SWITCH = 0.01`, table names
   `T_AGIS = 'gaiadr4.all_source_astrometry'`, `T_SRC = 'gaiadr4.gaia_source'` with the
   comment that the names are confirmed on the archive's table list on the day of the pull
   and not before.
   - `frozen(d)`: the frozen mask `ok` (the cut expression of the loader) and the check
     that source ids at the `ok` rows equal data/dr4_t0_ids.csv (columns source_id1,
     source_id2), 14,071 pairs, same order. A mismatch raises.
   - `upload_table(d, ok)`: one row per star (28,142): `star` = 2*pair + component (0 or
     1), `ra_t`, `dec_t` = the EDR3 position moved by 1.5 yr with the EDR3 proper motion
     (ra + pmra*1.5/(3.6e6*cos(dec)), dec + pmdec*1.5/3.6e6, degrees, float64), `g_edr3`.
     CLI `upload <file>` writes it (CSV with repr-exact floats).
   - `ADQL_A`, `ADQL_B`: query texts only, NEVER run here. A: upload table joined to
     T_AGIS rows with astro_pipeline = 3 inside a circle of 60 mas around (ra_t, dec_t),
     left-joined to T_SRC by source_id for phot_g_mean_mag and astrometry_origin; columns
     exactly those of Section 2 of the registration plus `star`. B: pmra, pmdec, parallax
     of the same rows (source_id + astro_pipeline = 3), keyed by `star` and source_id.
   - `read_pulls(dir)`: reads `pullA.*` and, if present, `pullB.*` (astropy Table; FITS or
     ECSV/CSV); nulls become NaN in float columns; dtypes are kept as delivered.
   - `match(up, A)`: per star. The distance is recomputed here from (ra, dec) of the row
     and (ra_t, dec_t) (tangent plane, mas); rows farther than 60.0 mas + 0.01 mas are not
     candidates and are counted. Candidate = row with astro_pipeline == 3 within the
     distance whose G - g_edr3 lies in [DG_LO, DG_HI]; a row with a null G is a candidate
     by position alone and is counted. Exactly one candidate -> counterpart. Then the
     six-parameter test on the counterpart: astrometric_params == 95; if NO row of the
     pull has the value 95 the fallback fires for all rows (six-parameter = pmra_error and
     pmdec_error not null) and a line says so. Reasons for an unmatched star, exactly one
     per star, in this order of precedence: 'no candidate', 'several candidates', 'not
     six-parameter'. ref_epoch of every row must equal 2017.5, else raise.
   - `build(d, pulls)`: returns the same dict as `t3_load('edr3')` plus `lost` (report)
     and `has_vel`. Pair kept = frozen and both stars matched and quality statistic not
     null. Quality statistic: ruwe of the counterpart rows, pair maximum; a pair with a
     null ruwe in either row is lost ('null ruwe'); if these are more than 1% of the
     MATCHED pairs, the statistic of EVERY pair becomes astrometric_gof_al (pair maximum)
     and a pair null there is lost ('null gof'); the statistic used is printed. EDR3
     values stay for: separation, parallax, masses, G, radial velocities, positions and
     direction vectors, chance-alignment probability, sig_S. From the pull: pmra, pmdec
     (pull B), pmra_error, pmdec_error, ruwe. sig_O = the loader's sig_c expression
     evaluated with the pulled errors (EDR3 parallax), at the kept pairs. Without pull B:
     vt_d = gam_d = data_2d = None, has_vel False.
   - Lost report: counts by reason; by separation bin (SBINS); by EDR3 quality quartile
     (quartiles of the EDR3 pair-maximum ruwe over the 14,071, inequalities of
     `t3_strata`); value counts over the counterparts of astrometry_origin, quality_flag >
     0, unreliable_astrometry, blended. If lost pairs (all reasons) > 5% of 14,071 (704 or
     more): line starting `STOP:` and SystemExit(3).
   - `edr3_as_pull(dir, with_b=True)`: writes the EDR3 catalogue's frozen stars in the
     format of pulls A and B (position = the moved position, ref_epoch 2017.5,
     astro_pipeline 3, astrometric_params 95, quality_flag 0, G = EDR3 G, pm, errors and
     ruwe = the catalogue values WITH THE CATALOGUE'S DTYPES, astrometric_gof_al = ruwe
     as a stand-in, flags False). CLI `edr3pull <dir> [--no-b]`.
   - `view(d, B, file)`: a FITS table with the columns calcs/stage4q_perspective.py reads,
     all catalogue rows, pm and pm errors = pulled values at kept pairs and NaN elsewhere.
2. `calcs/dr4_t3_loader.py`: ONE code path. Move the verbatim block into an inner function
   used by both sources (same expressions, same order; constants in their arithmetic
   form); `t3_load('dr4', 'table')` = catalogue + pulls from the directory in env
   `T3_PULLDIR` (default `data/dr4_t3_pull`) through `build`. `source='dr4'` with another
   sigo, or `sigo='table'` with `source='edr3'`: ValueError. `t3_strata` returns D2 = None
   when there are no velocities.
3. `calcs/stage7j_marginal.py`, `stage9i_finealpha.py`, `stage9j_stdext.py`: env `T3_SRC`
   (`edr3` default | `dr4`), passed to `t3_load`; allowed only under T3MODE=two; with
   `dr4`, T3_SIGO must be `table`. 9i and 9j without velocities: the model tables and the
   bin log-probability files are computed and saved exactly as now, every step that needs
   the data histograms is skipped, one line says "no velocities: tables stored, fits
   skipped", exit code 0. 7j without velocities: a clear error before any GPU work.
   No other line of the three scripts changes; default behaviour must be untouched.
4. `calcs/dr4_t3_read.py`: config key `"source"` (`"edr3"` default | `"dr4"`) for the
   per-pair cells (L523-528) and the strata.
5. `calcs/stage4q_perspective.py`: env `STAGE4Q_PATH` overrides PATH (default unchanged).
6. `.gitignore`: `data/dr4_t3_pull*/` (pulled rows and the EDR3 stand-in are not tracked).
7. `calcs/dr4_t3_spec_C.md`: a public copy of this spec (header as in dr4_t3_spec_B2b.md,
   the HARD LIMITS paragraph and the private path lines left out).

## C.2 Gates (output data/dr4_t3_gates_C.txt, one line per gate, PASS/FAIL; all CPU)

- C0 Before editing the loader, store the SHA-256 of every array of
  `t3_load('edr3','scale:1')` and of `t3_strata` of it (ok, s_d, Mtot_d, vt_d, gam_d,
  sig_c, sig_S, sig_O, qual, each data_2d, each pool, qmasks, D2, PLs, PLOs). After the
  edit: identical, every one.
- C1 `frozen(d)`: 14,071 pairs, ids equal the list, same order.
- C2 `edr3pull` with pull B, then `t3_load('dr4','table')`: every array of C0 has the
  same SHA-256 as in C0 (sig_O equals sig_S bit for bit); lost pairs 0; max distance of a
  counterpart < 1e-6 mas.
- C3 Same with pull A only: ok, s_d, Mtot_d, sig_c, sig_S, sig_O, qual, pools, qmasks,
  PLs, PLOs identical; vt_d, gam_d, data_2d, D2 None.
- C4 Matcher, on edited copies of the EDR3 stand-in (edits in memory, fixed seed 20261208,
  pairs drawn without replacement; expected values exact):
  a. rows of 7 stars in 7 pairs removed -> 7 pairs lost, all 'no candidate';
  b. 5 stars get a second row 30 mas away with the same G -> 5 lost, 'several candidates';
  c. the same second rows with G + 0.349 or G - 0.249 -> 5 lost each; with G + 0.351 or
     G - 0.251 -> 0 lost each (the comparisons are <= and >=; the exact limits are not
     tested, a float sum does not land on them);
  d. 4 stars' rows moved by 61 mas -> 4 lost 'no candidate', 4 rows counted as beyond the
     distance; moved by 59 mas -> 0 lost;
  e. 6 counterpart rows with astrometric_params 31 -> 6 lost 'not six-parameter'; every
     row with code 7 -> fallback line printed, 0 lost;
  f. null ruwe in one star of 5 pairs -> 5 lost 'null ruwe', statistic ruwe; in one star
     of 140 pairs -> 140 lost, statistic ruwe; in one star of 141 pairs (more than 1% of
     14,071) -> statistic astrometric_gof_al for all, 0 lost; the same with a null gof in
     3 of them -> 3 lost 'null gof';
  g. null G in 9 counterpart rows -> 0 lost, 9 counted as matched by position alone;
  h. rows of one star in 703 pairs removed -> 703 lost, no STOP; in 704 pairs -> STOP and
     exit code 3;
  i. a row with ref_epoch 2016.0 -> raises.
- C5 Anchor: `view` from the stand-in pulls, then `STAGE4Q_PATH=<view> py -X utf8
  calcs/stage4q_perspective.py`: output identical line by line to
  data/stage4q_perspective.txt (which has "pairs after stage2c cuts: 14071",
  "RV-subsample boost ratio  corrected: 1.0784", "corrected CI: 1.052-1.103"). If the
  stored text differs from a fresh run on the catalogue itself, report that first.
- C6 Reader: `letters` with calcs/dr4_t3_cfg_edr3x.json and `"source": "dr4"`,
  T3_PULLDIR at the stand-in: every line from the first `[simple` line to the end equal
  to the same run with `"source": "edr3"`.
- C7 Default behaviour: `py -X utf8 -c "import ast,sys; [ast.parse(open(f,
  encoding='utf-8').read()) for f in sys.argv[1:]]"` on the edited scripts; and with
  T3_SRC unset the three scripts take the old branch (shown by reading the diff: every
  new line sits behind `T3_SRC == 'dr4'` or `has_vel`).

GPU gates for the main loop afterwards (give the exact command lines in the report):
C8 the fast gates of 7j with T3_SRC=dr4 at the identity point on the stand-in (X1 = 0.0);
C9 9i then 9j, one cell (T3_CELLS), pull A only, in the configuration of the id20 run
(T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1 T3_FPMX=4.2,6.0,8.4 T3_ETAWR=1.05,0.2): SHA-256 of the saved bin
log-probability files equal to data/stage9i_lpp_t3id20_31_simple.npy and
data/stage9j_lpp_t3id20_31_simple.npy.

## C.3 Report (message, at most 350 words)

Gate lines C0-C7 with numbers; files changed with line counts; the two ADQL texts'
location; the GPU command lines for C8, C9; anything in the registration's Sections 1-3
that the code could not implement as written (quote the sentence). A failed gate is
reported as failed, with the numbers.

## C.4 Second round (written 2026-12-08 after the first report, before its code)

Why: the binding mock gates need, with pull A alone, model tables in the DR4 configuration
that are FITTED TO THE EDR3 VELOCITIES (registration Section 11, second set of truths). A
table with empty data histograms cannot give that. So the no-velocity path of 9i and 9j
goes, and a marked stand-in of velocities comes.

1. Builder and loader: env `T3_VEL` = `pull` (default) | `edr3`. `edr3`: allowed only
   when pull B is ABSENT from the directory (pull B present and T3_VEL=edr3: raise, the
   two are never mixed); velocities, angles and data histograms are computed from the
   catalogue's own EDR3 proper motions (pm=None in `_arrays`), everything else as for
   pull A (kept pairs, sig_O, quality statistic from the pulled rows); the dict gets
   `has_vel = True` and `vel_source = 'edr3'`. With `pull`: `vel_source = 'pull'` when
   pull B is there, else has_vel False as now.
2. 9i and 9j: REMOVE the T3_NOVEL path completely (every line of it, the NaN
   placeholders included). Without velocities both scripts stop before any GPU work with
   a clear message, as 7j does (name T3_VEL=edr3 and pull B in the message). With
   `vel_source == 'edr3'` (all three scripts): the first line of the printed and saved
   output is "DATA VELOCITIES: EDR3 (stand-in for the mock gates; no DR4 velocity read)",
   and T3_TAG must start with `ev` (assert), so that every file of such a run carries
   `_t3ev` in its name.
3. `edr3pull <dir> [--no-b] [--drop N]`: `--drop N` leaves out the rows (A and B) of one
   star in each of N pairs drawn with seed 20261208.
4. Gate C5 keeps its FAIL line as it is (the pass mark of C.2 named a stored file that
   holds the output of two scripts; that was the spec's error and stays on record); C5b
   stays.
5. New CPU gates, same gate file, pass marks:
   - C3b pull A only with T3_VEL=edr3: all 73 hashes equal C0; vel_source 'edr3'.
   - C3c pulls A+B with T3_VEL=edr3: raises.
   - C3d `--drop 7` (A+B): 14,064 kept pairs; every per-pair array has length 14,064;
     the four quartile masks sum to 14,064; every array equals the C0 array restricted
     to the kept pairs EXCEPT the quartile masks, D2, PLs, PLOs (the edges move); lost
     report: 7 'no candidate'.
   - C7 rerun on the new diff.
6. GPU gates for the main loop (exact command lines in the report):
   - C8 as before (7j fast gates, stand-in A+B, tag c8).
   - C9 9i then 9j, one cell 31:simple, pull A only, T3_VEL=edr3, tag evc9,
     configuration of the id20 run: SHA-256 of both bin log-probability files equal to
     the t3id20 files, and the lines of that cell in the two saved texts equal to the
     id20 texts' lines of that cell (apart from the stand-in line, file names and
     minutes).
   - C10 7j fast gates on the `--drop 7` stand-in (A+B), tag c10: runs to its end and
     its printed pair count is 14,064. State which printed line shows the count.
Report: at most 250 words: gate lines, lines removed and added per file, the GPU command
lines, anything that could not be done as written.
