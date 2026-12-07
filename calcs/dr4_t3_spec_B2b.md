<!-- Working specification written before the code it describes; kept as written.
     Where it names private/t3_prep/REG_T3T4_draft.md, that is the draft of
     PREREG-DR4-T3T4.md; other private/ paths are working files outside the repository. -->

# Test 3 on DR4, code block B2b: strata tables into the reader, letter-level mock gates

Written by the main loop 2026-12-07. Private working file. Hard limits: no network, no
DR4 table, no commit, no push, nothing under private/ except reading this folder,
committed files under data/ never overwritten, `py -X utf8`, CPU ONLY (the GPU is busy
all night; do not start calcs/stage7j_marginal.py, stage9i_finealpha.py or
stage9j_stdext.py). Edit only calcs/dr4_t3_read.py (and new files). Read big files by
Grep and chunks, not whole. Do not try to write a report file: report in your final
message, at most 350 words.

## 1. Context (read these, nothing else is needed)

- calcs/dr4_t3_read.py: the reader written on 12-06 (modes gates | letters | bootstrap |
  mocks, --config JSON = a copy of EDR3_CFG). Its strata path for bootstrap and mocks
  (load_strata_lpp, strata_from_hist, truth_cell_strata, mock_set) was written blind:
  the stored log-probabilities did not exist yet. Its mock gates G1-G4 are obsolete.
- private/t3_prep/REG_T3T4_draft.md Sections 8, 9, 11 (L213-299): the letters, the
  bootstrap, the power gates. Section 11 is the specification of the mock gates.
- Stored tables that exist now (EDR3 errors, the identity point of the two-epoch mode,
  all four cells = seeds 31, 101 x laws simple, BE):
  data/stage9i_tables_t3b2id_{seed}_{law}.npz, data/stage9i_lpp_t3b2id_{seed}_{law}.npy
  (shape (7, 4, 6, 2, nFPM, 3, 4, 2, 4, 20, 6): alpha, quartile, f_comp, f_fly, f_pm, kw,
  sq, ws2, then separation bin, velocity bin, angle bin), the same for stage9j (6 alpha
  nodes; together alpha 0 to 1.2 by 0.1). Check the axis meaning in
  calcs/stage9i_finealpha.py (Grep `lpp`) rather than trusting this line.
  Full sample: data/stage7j_cube_full_lker_t3a2id_{seed}_{law}.npy and
  data/stage7j_logpp_full_lker_t3a2id_* (five amplitude nodes, leakage rule only).
- Pair-to-bin indices and quartile masks: t3_load() / t3_strata() in
  calcs/dr4_t3_loader.py.
- Tonight the GPU writes the same strata tables in the DR4 configuration for three
  options (tags fcn, fc0, fc1 = rho nested, 0, 1; f_pm nodes 1.2 ... 3.0, 4.2, 6.0, 8.4;
  files data/stage9{i,j}_{tables,lpp}_t3fc{n,0,1}_{seed}_{law}.*). They are not there
  yet; your code must take them by config without a rewrite.

## 2. Tasks

T1. Strata plug-in. A config (new file calcs/dr4_t3_cfg_identity.json) that points the
    reader at the b2id strata tables and log-probabilities and the a2id full-sample
    cubes. Make `bootstrap` run on it in strata mode. Fix whatever the blind code got
    wrong.
T2. Mock design (replace the present one where it differs):
    - one mock sky = four quartile histograms, each drawn multinomially per separation
      bin (real pair counts of that quartile and bin) from the strata log-probabilities
      of the GENERATING realization at the truth cell; clean strata = quartiles 1-3;
      the full-sample histogram of the same mock = the sum of its four quartile
      histograms. Fitted with the tables of the OTHER realization (strata tables for
      the strata clauses, full-sample log-probabilities for the full-sample clauses).
    - truth cell: alpha and f_comp given; every other parameter at the best-fit grid
      point of the generating realization on the EDR3 data with f_comp pinned at the
      truth node (shared f_fly, kw, ws2 at the joint maximum of quartiles 1-3; each
      quartile's own f_pm and sq, quartile 4 at its own maximum given the shared ones).
      A config key `truth_fpm` may override the f_pm truth of all quartiles by a node
      value (used later for a second, ungated forecast at 8.4).
    - several options: config lists options (each its own table set). A mock is
      generated under ONE option (config key `generate`, default the first) and read
      under EVERY option, node (0.10, 0.20, 0.35), noise convention (extended grid;
      f_pm <= 1.5; f_pm <= 1.8). The generating realization alternates (seed 31
      generates and 101 fits, then 101 generates and 31 fits; 50 mocks each, 100 per
      truth). A mock is generated from the tables of one law and read with the tables
      of both laws (the truth has one law; the data are read under both): print the
      letter table once per generating law.
      If your reading of Section 11 forces a different pairing, say so and do yours.
    - letters per mock exactly by the conjunctions of Section 8 (the same function the
      data use), no bootstrap. Where an option has no full-sample log-probabilities
      (true for every forecast option tonight, and the fine amplitude grid is missing
      in a2id), evaluate the strata clauses only and print the count as an UPPER BOUND
      (label it; an upper bound below 50 vetoes a reach gate, it can never pass one;
      for the false-letter gates an upper bound of at most 5 passes).
T3. `mocks` mode prints: per truth (alpha in 0, 0.1, 0.2, 0.5, 1.0 x f_comp in 0.10,
    0.20, 0.35, plus alpha = 0 at f_comp 0.50 ungated) the number of mocks of 100
    returning DETECTION, NULL, LIMIT, SMALL-AMPLITUDE, unnamed; then per letter the two
    gates of Section 11 (reach >= 50 of 100 at the stated truths for at least one f_comp;
    false letter <= 5 of 100 at the stated truths for every f_comp) and the line
    "<LETTER>: allowed | vetoed (which gate)". Mock seed 20261207. Output file named by
    the config tag: data/dr4_t3_read_<tag>_mocks.txt. Also print, per truth, the median
    of a_S and of D0 over the mocks at the truth node (extended grid, first option).
T4. Gates, appended to `gates` mode (R1-R6 must still pass; rewrite
    data/dr4_t3_gates_R.txt with all of them):
    R7 strata rebuild: lnL tables recomputed from the stored log-probabilities and the
       data histograms equal the stored tables, all four cells, 9i and 9j: <= 1e-9.
    R8 bootstrap in strata mode with every pair drawn exactly once reproduces the
       reader's data numbers (a_S, D0, X05, X01, a_1..a_3) as printed.
    R9 noise-free self-fit: a mock equal to the expected counts of a truth cell,
       fitted with the SAME realization's tables at the truth node of f_comp, has its
       preferred amplitude a_S at the truth alpha, for alpha in 0, 0.1, 0.2, 0.5, 1.0,
       both laws, both seeds (extended grid): 20 of 20.
    R10 the sum of the four quartile data histograms equals the full-sample data
       histogram of t3_load() bin by bin (exactly).
T5. Dry run (machinery only, NOT the registered power gate; say so in the output's
    first line): `mocks --config calcs/dr4_t3_cfg_identity.json` with 100 mocks per
    truth on the identity tables (EDR3 errors, one option), and `bootstrap` with 2,000
    resamples on EDR3. Report the letter table and the wall time. Write
    calcs/dr4_t3_cfg_forecast.json for the three options fcn, fc0, fc1 (generate =
    fcn; full-sample entries empty), ready to run when the tables exist; do not run it.

## 3. Pass marks

R1-R10 as stated; a failed gate is reported as failed, not repaired by loosening it.
If something in Sections 8, 9, 11 cannot be evaluated as written, stop on that item,
say exactly what is undefined, and propose one wording.

## 4. Final message (at most 350 words)

Gate table R1-R10; the dry-run letter table (15 + 1 truths) in compact form; wall
times; every place where you departed from this spec or from Section 11 and why; the
exact commands for the forecast run.
