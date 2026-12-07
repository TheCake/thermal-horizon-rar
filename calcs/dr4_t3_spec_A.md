<!-- Working specification written before the code it describes; kept as written.
     Where it names private/t3_prep/REG_T3T4_draft.md, that is the draft of
     PREREG-DR4-T3T4.md; other private/ paths are working files outside the repository. -->

# Test 3 on DR4, code block A: the two-epoch mode of calcs/stage7j_marginal.py

Written by the main loop 2026-12-06. Private working file. Read with T3_RULINGS.md and
T3_SKELETON.md (same folder; Grep sections B5, B7, C, D, never load whole).
Hard limits: NO network, NO DR4 table (none exists locally; do not look for one), no commit,
no push, nothing read under private/ except private/t3_prep/. Committed reference files
(data/stage7j_cube_*, data/stage7j_*.txt, every data/stage9* and stage11* output) are never
overwritten: every new output carries the tag (below). Python is `py -X utf8`. Edit code
with the Edit tool. Read the script in chunks (Grep first); it has 1,444 lines.

## 1. Physics of the new mode (what the code must compute)

The sample was SELECTED with EDR3 proper motions (baseline T_SEL = 2.83 yr, errors sigma_S)
and is now OBSERVED with DR4 proper motions (baseline T_OBS, errors sigma_O, mid-epoch later
by DT years). Today one velocity vector serves both the ceiling test (`keep`) and the
histogram. The new mode carries TWO vectors per simulated pair, built from the same pair,
the same companions and the same wide orbit:

- Selection vector S: today's expression, verbatim, nothing changed (companion amplitude
  with the kernel at 2.83 yr, direction `wd`, noise deviates gn1/gn2, sigma_S).
  `keep` is evaluated on S with sigma_S, exactly as today.
- Observation vector O: same wide-orbit part (vpar, vper, boost), but
  1. companion amplitude w_O: the same expression as `w` with the kernel evaluated at T_OBS:
     leakage rule u = pi*T_OBS/P_yr in the same series-guarded form; older rule
     min(1, P_yr/(17.8*T_OBS/2.83)). The kernel is SIGNED in the leakage rule; keep the sign.
  2. companion direction wd_O = cos(psi)*wd + sin(psi)*wperp, psi = 2*pi*DT/P_yr, wperp a
     unit vector perpendicular to wd (the velocity of a circular inner orbit, advanced by
     DT; exact for the linear fit of a circular motion over a symmetric window). wperp is
     drawn from a SEPARATE generator (np.random.default_rng([seed, 4])), never from the main
     stream. If DT == 0: wd_O is wd itself (no arithmetic, no draw).
  3. noise: deviates (rho*gn1 + sqrt(1-rho^2)*h1, same for 2) with h1, h2 from the separate
     generator; scale sigma_O of the SAME picked real pair (the noise pool returns the pair
     (sigma_S, sigma_O) under one index); inflation = the f_pm grid node. If rho == 1 for
     all pairs: the deviates are gn1/gn2 themselves (no arithmetic, no draw).
  4. every other nuisance (kw, ws floor or tail with the same `ut`, sq width, flyby and
     uniform templates, companion presence `uc`, boost) is applied to O exactly as today
     to the single vector. `cutp` of the templates stays on sigma_S.
- The histogram (vtn, gamma) is filled from O for the pairs with keep(S) true.
- Selection-side inflation: T3_FPMSEL = 'tied' (the same f_pm node multiplies sigma_S in
  the noise of S, as today) or a float (fixed inflation on the S side for every node).
- rho: T3_RHO = 'nested' (per pair min(1, sigma_O/sigma_S), formal errors) or a float.

Switches the DR4 chain does not use (WSRV, WSAT, ESEC, FUNCS, QLAW, ARMTAG and the like:
find out from the commands that produced the reference cubes, LOG.md / NOTES by Grep
`full_lker`, `stage12a`) must `assert` off in the new mode instead of being half-supported.

## 2. Interface (environment, so block B can copy it)

T3MODE = '' (legacy, default: the file must behave bit-identically to HEAD) | 'two'.
In 'two': T3_TAG (required; enters EVERY output name and every exists-check / resume key),
T3_TOBS (yr, required), T3_DT (yr, required), T3_RHO, T3_FPMSEL (default 'tied'),
T3_SIGO = 'scale:<k>' (sigma_O = k*sigma_S, for tests and mocks) | 'table' (from the DR4
pair table through the loader hook; raise NotImplementedError for now, with one clear
function `t3_load()` in a new module calcs/dr4_t3_loader.py that block B and the later
table builder share: it returns the data velocities, sigma_S, sigma_O and the quality
statistic; in EDR3 mode it must return arrays bit-identical to today's inline block),
T3_AGRID = 'fine' adds the amplitude nodes 0.1, 0.2, 0.3, 0.4 (legacy grid otherwise).
Identity point: T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1.
Both `lnL_point` and `forward_pp` (synthetic skies) get the mode; `forward_pp` must work
in the leakage rule in the new mode (today `assert SAMPLE == 'full'`-style limits: report).
In 'two' the fitter also stores, per grid cell, the model log-probability of every
histogram cell (so a bootstrap over pairs needs no model rebuild); float32 or float64,
say which and the size. Print in 'two': fraction of model draws and number of data pairs
outside the histogram range.

## 3. Gates (pass marks fixed here; a failed gate is reported as failed, never loosened)

| Gate | What | Pass |
|---|---|---|
| A1 | legacy mode after the edit: full leakage cubes, seeds 31 and 101, both families, against data/stage7j_cube_full_lker_{31,101}_{simple,BE}.npy (write to a tagged name) | max abs diff <= 1e-9 (0 expected) |
| A2 | 'two' at the identity point, same four cubes | max abs diff <= 1e-9 (0 expected; report the value) |
| A3 | 'two', T_OBS=2.83, DT=0, rho=0, scale:1, one seed, >= 3 grid cells: kept count per separation bin against legacy | equal exactly |
| A4 | 'two', scale:1e-6, f_comp=0, amplitude 0: histogram of O against the histogram of the noise-free wide-orbit velocity of the kept pairs, computed apart | equal exactly (counts) |
| A5 | w_O/w against L(pi*T_OBS/P)/L(pi*2.83/P) for valid companions, T_OBS=5.28; print quartiles of both kernels | max rel diff <= 1e-12 |
| A6 | abs(norm(wd_O)-1) and abs(wd_O.wd - cos(psi)), DT=1.32; DT=0 gives wd bit-identical | <= 1e-12; identical |
| A7 | main-stream arrays (gn1, gn2, comp w, wd, uc, pick, gs, ut) hashed, 'two' at DT=1.32, rho=0.5 against legacy, same seed | identical hashes |
| A8 | loader: `t3_load()` in EDR3 mode against the inline block (mask, vt, gamma, sigma, pools, data histograms), hashes | identical |
| A9 | T3_AGRID=fine, identity point otherwise, one seed one family: the five legacy amplitude nodes of the fine cube against the legacy cube | max abs diff <= 1e-9 |
| A10 | monotone sanity, one seed, fixed cell: mean observed speed of kept pairs falls when scale goes 1 -> 0.3; kept fraction unchanged by scale, rho, T_OBS, DT | as stated |

A3 to A7 and A10: one small entry (e.g. env T3GATES=1) that builds one population, runs
the checks at fixed cells and exits before the cube loop. GPU budget for the whole block:
about 3 hours; run the long cubes in the background and wait for them, do not poll in a
tight loop. If A1 fails, stop and report: nothing else counts.

## 4. Deliverables

Edited calcs/stage7j_marginal.py, new calcs/dr4_t3_loader.py, gate output in
data/dr4_t3_gates_A.txt (every gate with its number and PASS/FAIL), and
private/t3_prep/REPORT_A.md: the exact commands run, every gate's result, each place where
this spec was unclear or where you chose, the list of asserted-off switches, timings, and
anything in the script that contradicts section 1. Final answer: at most 350 words.
