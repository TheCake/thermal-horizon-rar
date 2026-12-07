<!-- Working specification written before the code it describes; kept as written.
     Where it names private/t3_prep/REG_T3T4_draft.md, that is the draft of
     PREREG-DR4-T3T4.md; other private/ paths are working files outside the repository. -->

# Test 3 on DR4, code block B1: the two-epoch mode in the stratified fit scripts

Written by the main loop 2026-12-06. Private working file. Hard limits as in SPEC_A.md
(no network, no DR4 table, no commit, no push, nothing under private/ except
private/t3_prep/, committed reference files never overwritten, `py -X utf8`, Edit tool).
Do not edit calcs/stage7j_marginal.py or calcs/dr4_t3_cmp.py (another helper may be
adding one entry there); you may extend calcs/dr4_t3_loader.py (add, never change what
exists).

## 1. What block A did (the pattern to copy)

calcs/stage7j_marginal.py now has a default-off mode T3MODE=two, all ten gates of
SPEC_A.md passed (data/dr4_t3_gates_A.txt). Read SPEC_A.md sections 1 and 2 (physics and
interface), then the implementation: Grep `T3\[` in calcs/stage7j_marginal.py; the model
is in build_pop (w_O, wdO), `_t3_deviates`, `_lnL_point_two`, `_forward_pp_two`. One
change since: the O-side noise deviates h1, h2 come from default_rng([seed, 5]), the
perpendicular direction wperp from default_rng([seed, 4]) (so h is the same with and
without the epoch shift). Use that in your scripts.

## 2. Task

The DR4 chain reads the clean strata from calcs/stage9i_finealpha.py and
calcs/stage9j_stdext.py (tables data/stage9i_tables_*, data/stage9j_tables_*, read by
calcs/stage11b_r1read.py and calcs/stage11h_fcompladder.py). First establish, from the
readers, exactly which scripts and tables the chain needs; calcs/stage9f_stratmarg.py
carries the pre-correction ceiling (2.978, 2.8284 hard-coded) and must NOT enter the DR4
chain: if 9i or 9j depend on a 9f product, report it and stop before improvising.

Give 9i and 9j the same mode with the same environment interface (T3MODE, T3_TAG,
T3_TOBS, T3_DT, T3_RHO, T3_FPMSEL, T3_SIGO, the same asserts for unsupported switches),
plus:
- per-stratum noise pools return the pair (sigma_S, sigma_O) under one index;
- T3_FPMSEL = 'tied' | one float | 'q:f1,f2,f3,f4' (a fixed selection-side inflation
  per quartile Q1..Q4);
- T3_FPMX = comma list of extra f_pm nodes appended to the grid (registration: 4.2,6.0);
  unset = the grid of today;
- the model log-probability of every histogram bin stored at every grid point (same
  layout idea as T3_LAST['lpp'] in stage7j: grid shape + (separation bins, velocity
  bins, angle bins)), together with what a reader needs to rebuild each table entry
  exactly; say dtype and size;
- the fixed (eta, w_rad) of the strata tables: today asserted against
  data/stage8lb_read.txt; in two-mode away from identity they come from an environment
  pair T3_ETAWR="eta,wr" (the DR4 full-sample maximum, supplied by the reader later);
- quartile membership through `t3_load()` (EDR3 mode: today's EDR3 RUWE rule, bit-exact).

Also extract, with a small script and its output file (data/dr4_t3_fpm_edr3.txt), the
EDR3 posterior mean of f_pm per quartile and for the full sample from the committed EDR3
tables (Paper 1 quotes 2.45 to 2.98 per quartile, papers/paper1_wide_binaries.md L93):
these become the fixed selection-side inflations.

## 3. Gates (pass marks fixed; a failed gate is reported as failed)

| Gate | What | Pass |
|---|---|---|
| B1 | legacy mode after the edit: 9i and 9j tables, all four cells (seeds 31, 101 x simple, BE), against the committed tables, in the configuration that produced them (find the commands by Grep in LOG.md / NOTES / script headers; state them) | max abs diff <= 1e-9 (0 expected) |
| B2 | two-mode at the identity point (T_OBS=2.83, DT=0, rho=1, tied, scale:1), same tables | <= 1e-9; the stored log-probabilities rebuild each table entry to <= 1e-9 |
| B3 | two-mode, rho=0, T_OBS=2.83, DT=0: kept count per separation bin and stratum against legacy at >= 3 grid cells | equal exactly |
| B4 | main-stream arrays hashed, two-mode (DT=1.43, rho=0.5) against legacy | identical |
| B5 | loader: strata masks, pools, data histograms from `t3_load()` against the inline blocks | identical hashes |
| B6 | T3_FPMX=4.2,6.0 at the identity point, one cell: the legacy f_pm nodes of the extended table against the legacy table | <= 1e-9 |
| B7 | data/dr4_t3_fpm_edr3.txt against Paper 1 L93 (2.45 to 2.98) | values inside that range per quartile, or report the difference |

GPU: logged 85 min (9i) and 55.5 min (9j) for the four cells; another helper may be using
the GPU for about an hour: run long jobs in the background, at most two at a time, and
wait for them. If B1 fails, stop and report.

## 4. Deliverables

Edited calcs/stage9i_finealpha.py and calcs/stage9j_stdext.py, the extraction script and
its output, gate output data/dr4_t3_gates_B.txt (gate number, PASS/FAIL, measured value,
the exact commands). Do not try to write a report file: put everything else in your
final answer (at most 400 words): gates table, commands, table file names and layout,
the EDR3 f_pm means, asserted-off switches, every place where you chose.
