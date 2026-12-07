<!-- Working specification written before the code it describes; kept as written.
     Where it names private/t3_prep/REG_T3T4_draft.md, that is the draft of
     PREREG-DR4-T3T4.md; other private/ paths are working files outside the repository. -->

# Test 3 on DR4, code block B2: the reader, the bootstrap and the table-level mocks

Written by the main loop 2026-12-06. Private working file. Hard limits: no network, no
DR4 table, no commit, no push, nothing under private/ except private/t3_prep/, committed
files under data/ never overwritten, `py -X utf8`. CPU only: do not start GPU jobs (two
other helpers use the GPU). Do not edit any existing script; you write NEW files only.

## 1. What it is for

A registration (private/t3_prep/REG_T3T4_draft.md, read Sections 5 to 9 and 11 fully;
they quote the signed plan DR4.md L826-865) defines letters (DETECTION, NULL, LIMIT,
SMALL-AMPLITUDE, unnamed) as conjunctions of printed numbers over every configuration
k = (boost family, population realization, companion-fraction node, noise convention,
option). You write the script that prints those numbers and evaluates the letters, so
that after the DR4 fits nothing is left to judgment.

## 2. Task: NEW calcs/dr4_t3_read.py (+ output data/dr4_t3_read_<tag>.txt)

Inputs: the clean-strata tables of calcs/stage9i_finealpha.py and calcs/stage9j_stdext.py
(data/stage9i_tables_*, data/stage9j_tables_*) and the full-sample cubes of
calcs/stage7j_marginal.py (data/stage7j_cube_full_*), for a given tag and transfer rule.
Study how calcs/stage11b_r1read.py and calcs/stage11h_fcompladder.py read them today and
IMPORT their combiners (the joint over the three clean quartiles with shared companion
fraction, flyby, wobble scale and per-stratum noise; the pinned-node ladder) rather than
copying expressions; if a combiner cannot be imported without running a script body,
say so and wrap it minimally.

It prints, per configuration k, exactly the quantities of registration Section 8
(a_S, D0, X05, X01, a_1, a_2, a_3, per transfer rule a_F and X01_F, grid-top flags,
posterior mean beside each preferred node), for: companion fraction pinned at 0.10,
0.20, 0.35; noise conventions = extended grid (all f_pm nodes present in the table) and
envelope read twice (f_pm <= 1.5 and f_pm <= 1.8); then the letter per the conjunctions
of Section 8, "compared as printed, to two decimals". It also prints the posterior mass
on the top f_pm node per fit (the edge rule of Section 5).

## 3. Bootstrap and mocks (registration Sections 9 and 11)

The fits will also store the model log-probability of every histogram bin at every grid
point (full sample: see `T3_LAST['lpp']` and where it is saved in
calcs/stage7j_marginal.py, Grep `lpp`; example files exist from the identity run with
tag a2id; the stratified scripts get the same layout from another helper, later). Write:
- bootstrap: 2,000 resamples of pairs with replacement, seed 20261206; a resample is a
  new data histogram; lnL from data counts x stored log-probabilities; the whole
  conjunction of a letter must hold on the data and in >= 1,900 resamples; print shares.
  The per-pair bin indices come from `t3_load()` in calcs/dr4_t3_loader.py (EDR3 mode).
- table-level mocks: per truth (grid point), 100 mock histograms drawn multinomially
  (sample size = the real number of pairs per separation bin and stratum) from the tables
  of one population realization and fitted with the other; print, per gate of Section
  11, the number of mocks that meet its condition (pass at >= 90).
Write both against the full-sample tables that exist now, with the stratum dimension as
a parameter, so that the stratified tables plug in without a rewrite.

## 4. Gates (pass marks fixed; a failed gate is reported as failed)

| Gate | What | Pass |
|---|---|---|
| R1 | on the committed EDR3 tables, the reader's joint numbers against data/stage11b_r1read.txt (M-DROP joint -22.12, -34.48, -12.65, -26.54; alpha_marg 0.036 / 0.000 / 0.027 / 0.001) | printed strings identical |
| R2 | the pinned-node ladder against the output of calcs/stage11h_fcompladder.py (its committed txt) | printed strings identical |
| R3 | EDR3 letter: per DR4.md L852-854 EDR3 held to every node "would be unnamed" | the reader prints unnamed, and shows the clause that fails at the 0.10 node |
| R4 | bootstrap with zero resampling noise (each pair drawn exactly once) | reproduces the data lnL to 1e-9 |
| R5 | rebuild of a full-sample cube entry from the stored log-probabilities and the data histogram, tag a2id | <= 1e-9 |
| R6 | mock sanity: mocks drawn at alpha = 0 give a mean preferred amplitude below that of mocks drawn at alpha = 0.5 (full-sample tables, any one family) | as stated |

## 5. Deliverables

calcs/dr4_t3_read.py (and helper modules if needed), data/dr4_t3_gates_R.txt (gate,
PASS/FAIL, measured value, commands). Do not try to write a report file: everything else
in your final answer (at most 400 words): gates table, how to run each mode, what the
stratified tables must contain for the bootstrap to plug in, anything in registration
Sections 8, 9 or 11 that is ambiguous or cannot be evaluated as written.
