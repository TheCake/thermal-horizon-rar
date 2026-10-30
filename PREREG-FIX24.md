# PREREG-FIX24 — correction #24: the perpendicular census compared a wide-only count with an all-separation model expectation

Registered 2026-10-30 (the session's fresh re-computing review of Paper 1
draft 0.18 found the defect; confirmed at code level in the main session
before this file was written). This file is committed BEFORE any fix code
or recomputation output exists. Bars, statistics, letter grammar, claim map
and propagation list below are binding; amendments follow the standing
pre-quote rule (an amendment that changes a bar is committed alone, before
the run it governs). Credences are FROZEN at 53 / 8 through this arc; no
pre-signed map covers it; the author adjudicates afterwards.

## 1. The defect

The census statistic of Paper 1 Section 8 (and of every stage that inherits
its machinery) compares two quantities defined on different separation
ranges.

- Data side: the observed counts are read from data/ceiling_pairs.csv
  (`census_corr == True` -> n_obs = 9 band pairs; gamma >= 75 deg and
  vt_corr in [1.67, 2.2) -> 2 overshoot pairs). Every row of that file
  lies at s >= 6.12 kAU; the paper defines the perpendicular column as
  s >= 6 kAU AND gamma >= 75 deg (paper1_wide_binaries.md line 189,
  Figure 5 caption line 207; paper1_figures.py G-F2 lines 162-165).
- Model side: `band_mu` in calcs/stage7kb_census.py (lines 200-245) sums
  mu_band and mu_hi over ALL FOUR separation bins SBINS = (0.2-2, 2-6,
  6-20, 20-50 kAU), each weighted by the full-sample bin count
  NDATA = (9950, 2684, 1223, 214).
- The 2026-07-27 pre-registration wrote both halves into one paragraph
  (NOTES-horizon-inertia.md lines ~6205-6216: "mu = sum_bins N_data(bin) x
  f_band(bin) over the v7 s-bins (9950/2684/1223/214). Observed: n_obs =
  9 (corrected convention)") and misread the data-side separation
  restriction as a conservative "quality cut" in the undercount direction.
  The mismatch is therefore in the registered definition itself; Round 54
  reproduced the arithmetic of that definition, not its convention.
- Preview size (the review's scratch probe, to be re-derived below): 78-86
  per cent of the all-bin expectation comes from the two bins the census
  excludes; at the landed Newton cell the matched (s >= 6 kAU) expectation
  is about 4.2-4.3 band pairs (observed 9) and 3.4-3.5 overshoot pairs
  (observed 2).

Scripts sharing the loop (grep `inb/nk`): stage7kb_census.py,
stage7jz8_adjacent.py, stage8h_censusshape.py, stage8i_read.py,
stage8j_read.py, stage8lb_read.py, stage8m_jointcensus.py,
stage8n_floodanatomy.py, stage8p_sqshape.py, stage8q_pprior.py,
stage8r_locwidth.py, stage8rb_complement.py, stage8t_floorcensus.py,
stage8u_mixture.py, stage11d_censuscurve.py (exec of the 7kb head),
and the Figure 5 inset of paper1_figures.py (which parses 7kb and 11d).

## 2. The fix: one convention, stated

PRIMARY (matched) convention: the model expectation is summed over the
census's own separation range only, SBINS[2:] = (6-20, 20-50 kAU) with
NDATA[2:] = (1223, 214); the data side stays (9, 2). CO-READ: the data
counted at all separations with the paper1_figures loader (per-bin band /
overshoot counts and the all-s totals) against the unchanged all-bin
expectation. Both are printed; the primary carries the letter.

Every stage listed above is ARCHIVE-FROZEN byte-for-byte (their outputs are
superseded for the census leg, not regenerated; the kinematic legs of the
8-series stages do not touch the census sum and stand). The recomputation
lives in ONE new stage, calcs/stage11g_censusmatched.py, which exec's the
7kb head verbatim (the stage11d pattern, including its guard against the
head truncating data/stage7kb_census.txt) and defines a per-bin expectation
function; it does not edit stage7kb_census.py.

## 3. Statistics the stage prints (both seeds 31 and 101; populations,
## kernel settings and cube reads verbatim from the 7kb head)

S1. The landed Newton-best cell (cube argmax with prior_eta + LNPI, exactly
    as 7kb/11d select it): per-bin (mu_band, mu_hi); the all-bin totals;
    the matched totals; the narrow-bin share.
S2. Companion ladder fcomp in {0.00, 0.10, 0.20, 0.35, 0.50} at (a) the
    landed-noise leg and (b) each of the four stage11d noise legs,
    reporting per leg the matched (mu_band, mu_hi) and, as a labelled
    co-read only, the stage11d "max over legs" convention.
S3. Boost cells per law (simple, BE): the PROF boost cell exactly as 7kb
    selects it, plus pinned alpha in {0.5, 1.0} x fcomp in {0.10, 0.35}
    with the remaining nuisances at the conditional cube argmax of that
    (alpha, fcomp) slice; matched (mu_band, mu_hi).
S4. The data side under both conventions from the paper1_figures loader:
    per-bin band / overshoot counts at gamma >= 75 deg, the s >= 6 totals
    (must be 9 / 2) and the all-s totals.
S5. For every model cell: P_excess = P(N_band >= 9 | mu_band),
    P_deficit_band = P(N_band <= 9 | mu_band), P_cliff = P(N_hi <= 2 |
    mu_hi), each labelled with its direction, and ONE joint statistic:
    P_pmf = sum over (i, j) with pmf(i, j) <= pmf(9, 2) of pmf(i, j) under
    independent Poissons (the probability of a configuration at least as
    improbable as the observed one). The stage11d product P(>=9) x P(<=2)
    is printed only as a labelled legacy co-read.
S6. The formal-noise reference at s >= 6 (fpm = 1, sq = 0, companions at
    the landed fraction and at zero), printed beside the Section 8
    "0.9 pairs" analytic figure for a convention check (no claim attached).
S7. Descriptive: the per-bin data/model band ratio at the landed cell (the
    separation trend).

## 4. Gates (each names the clause its failure vetoes)

G24-1 IDENTITY: the all-bin landed-cell totals must reproduce the committed
      data/stage7kb_census.txt "newton-best" values to |d| <= 0.02 (seed
      31: 30.62 / 20.15; seed 101: 29.31 / 19.34). Failure vetoes EVERY
      clause (the machinery is not the archived one).
G24-2 DATA: the loader must return (9, 2) at s >= 6 kAU, the ceiling-pairs
      file must give 9 band rows, and the per-bin data counts must sum to
      the all-s totals. Failure vetoes the data side and therefore the
      letter.
G24-3 ARITHMETIC: every P value is computed twice (scipy.stats.poisson and
      an explicit log-pmf summation) and must agree to 1e-9 relative.
      Failure vetoes the P columns.
G24-4 JOINT: P_pmf must equal 1 within 1e-9 when mu = (9, 2), and at the
      landed cell must lie in [P_excess x P_cliff, 1]. Failure vetoes the
      joint column only.

## 5. Letter grammar (descriptive; branches exclusive and exhaustive)

DISCLOSURE: this is a RE-COMPUTATION of a statistic whose mismatch is
already known, and preview values from the review's scratch probe exist
(landed matched P_excess 0.033 / 0.027; P_cliff 0.32 / 0.35; the companion
direction inverted). The letter below is therefore a label for the rewrite,
not a discovery claim; what this file locks is the convention, the printed
statistics, the claim map and the propagation, so that the Paper 1 rewrite
cannot drift toward a convenient reading. Branch priors given the preview:
M-LEAN ~0.9, M-NULL ~0.1, M-EXCESS ~0.

Primary statistic: the landed-cell matched P_excess and P_cliff, both seeds.

- M-NULL: min over seeds of P_excess > 0.10.
  Reading: the perpendicular census is consistent with the fitted
  Newton-plus-nuisance model; it is retired as an anomaly.
- M-LEAN: max over seeds of P_excess <= 0.10 and min over seeds > 0.01.
  Reading: a mild excess of perpendicular band pairs over the fitted
  model at s >= 6 kAU, quoted with both P values and the separation
  trend; it carries no rejection power.
- M-EXCESS: max over seeds of P_excess <= 0.01.
  Reading: a significant band excess over the fitted model.
- TERMINATION clause: if max over seeds of P_cliff <= 0.01, append
  "+TERMINATION" (the matched pair statement survives). Otherwise the
  "termination at two", the "(band, cliff) pair", the "self-defending"
  reading and the "relocation" of 2026-07-27 are RETRACTED as computed.
- COMPANION-DIRECTION clause (landed-noise leg): if P_excess(fcomp = 0.10)
  < P_excess(fcomp = 0.35), append "COMPANION-CONDITIONAL, DIRECTION
  INVERTED relative to draft 0.18" (fewer companions -> larger excess);
  otherwise "SAME DIRECTION".

## 6. Claim map (Paper 1 draft 0.18 -> 0.19), every site rewritten to the
## letter, none left in the all-separation convention

B1 Abstract, anomaly 3 ("a perpendicular census pair that the fitted model
   reproduces only at a lower companion fraction") -> the letter's matched
   statement; the word "pair" as a statistic goes unless +TERMINATION.
B2 Section 1 (line 21: "A small population ... a pair of counts the fitted
   model reproduces only below the measured companion rate") -> rewritten.
B3 Section 8: the fitted-absorber paragraph (30.4 / 29.1; 5e-6 / 1e-5;
   27-34), the joint-occupancy paragraph (20 / 19; 17-24; <= 1e-6;
   "2-7 x 10^-4"), the adversarial-campaign sentence "never exceeds 2.7"
   (8F-b; all-separation convention, not re-run -> labelled or dropped),
   the closing paragraph (x3, x10, the 0.10 curve, "companion-fraction-
   conditional", "the band fills and the cliff stays at 1.65") -> all
   recomputed or rewritten; the formal-noise reference paragraph keeps its
   analytic figures but gains the S6 forward-model check.
B4 Figure 5 caption and inset: paper1_figures.py parses
   data/stage11g_censusmatched.txt instead of 7kb/11d; the inset shows the
   matched expectations; G-F2 (data side) unchanged.
B5 Section 10.1 ("the companion-conditional census") -> updated wording.
B6 Conclusion 6 -> rewritten to the letter.
B7 Section 9.4 / DR4 sentences on the census -> the DR4 test is the matched
   statistic; "the band fills and the cliff stays" goes.
B8 Appendix A: correction #24 bullet; the count twenty-three -> twenty-four
   (Section Appendix A line 269; Paper 2 header + line 246 cross-quote).
B9 Draft 0.19 header entry naming every change.

## 7. Propagation (ledger, record, plan)

- LEDGER.csv: bin-7kb-corr -> RETRACTED (superseded_by bin-11g-
  censusmatched); bin-11d-censuscurve -> RETRACTED (same); bin-7jz8-
  contained -> RETRACTED for its census leg (the 5.5e-14 rests on the
  all-bin cliff expectation; the kinematic leg is noted as standing);
  bin-7kb-census (already SUPERSEDED) gains a note; the 8-series census
  legs (bin-8fb-censustail, bin-8h-censusshape, bin-8m-jointcensus,
  bin-8n-floodanatomy, bin-8p-sqshape, bin-8q-pprior, bin-8r-locwidth,
  bin-8rb-complement, bin-8t-floorcensus, bin-8u-mixture) -> CO-QUOTED
  with the note "census leg computed under the all-separation model
  expectation against the wide-only count (correction #24); kinematic
  legs unaffected; not re-run"; data-side rows bin-ceiling and
  bin-ceilingpairs unchanged; NEW row bin-11g-censusmatched (CURRENT).
  Six-gate audit must PASS after the surgery.
- PAPER.md ERRATA block: E6 (short, pointing here).
- DR4.md Section 5.4 (Test 4): dated annotation — the test statistic is
  the matched band count at s >= 6 kAU under the DR4 error model, with the
  overshoot as a co-read; the "band/cliff ratio" cells of the credence-map
  draft are rewritten on this basis.
- NOTES / LOG / DIARY entries at the close; the correction-arc banner of
  data/stage6q_worldtable.txt gains a line.
- NOT re-run (disclosed in-paper): the 8-series census legs and 7J-z8
  (GPU-hours; their kinematic legs stand).

## 8. What this correction does NOT touch

The joint likelihood, the amplitude limit, the clean-strata exclusion, the
companion-sector measurement, the width demand, the median statistic and
every galaxy-side result are unaffected: none of them reads the census
sum. The data-side census (9 band pairs, 2 overshoot pairs at s >= 6 kAU,
gamma >= 75 deg, perspective-corrected; data/ceiling_pairs.csv) is
unchanged as a measurement.

## Amendment A1 (2026-10-30, committed ALONE before run 2; run 1 preserved as data/stage11g_censusmatched_r1.txt)

G24-1 FIRED on run 1 exactly as an identity gate should: the stage's all-bin
landed totals are 30.62 / 20.15 (seed 31) and 29.31 / 19.34 (seed 101)
against the committed data/stage7kb_census.txt values 30.40 / 19.83 and
29.08 / 18.96 -- "|d| 0.219, 0.320" and "|d| 0.229, 0.376" (run-1 console
lines 34 and 84), all four outside the 0.02 bar. Cause, established from
the record before any code change: the committed 7kb output was last
written 2026-10-11 13:58 (commit 7ac7a34, amendment A7 of FIX2223), seven
hours BEFORE the per-axis-sigma code wave of 2026-10-11 20:37 (662e4af, CS
1.4142 -> 2.0); the head this stage exec's is the CS = 2.0 code, whose
archived landed-cell output is stage11d (2026-10-13): 30.62 / 20.15 and
29.31 / 19.34 -- the very numbers run 1 reproduced. So: (i) the identity
reference is RE-POINTED from the 7kb file to the stage11d landed lines
(same head, CS = 2.0), bar unchanged at |d| <= 0.02; (ii) the 7kb archive
is thereby identified as a PRE-A8 run, and Paper 1 draft 0.18's Section 8
figures 30.4 / 29.1 / 20 / 19 as pre-rebuild numbers (moot under the
matched convention, booked in the bin-7kb-corr ledger note and the 0.19
header); (iii) nothing else changes -- no statistic, no letter clause, no
claim-map entry. Run 1's physics output is identical to what run 2 will
print (deterministic seeds); run 2 exists so that the gate record reads
PASS under the amended reference rather than FAIL under a stale one.

## Amendment A2 (2026-10-30, committed ALONE before run 3; run 2 aborted mid-run because it would have reproduced a verifier defect)

G24-3 (the two-way Poisson arithmetic check) FAILED on run 1 on tails near
1e-8: e.g. P_excess at fcomp 0.00 / fpm 1.8 = 2.7235463301e-08 (scipy) vs
2.7235463218e-08 (the explicit sum), a relative difference of 3e-9 against
the 1e-9 bar. The cause is the VERIFIER, not the statistic: the explicit
method computed the upper tail as 1 minus the lower-tail sum, which loses
digits by cancellation when the tail is tiny; the scipy values (regularized
incomplete gamma) are the correct ones and are what the stage prints. The
verifier is an instrument too (trap #23; this is its fifth appearance in
the program's verifiers). Fix: the explicit method sums the upper tail
directly (pmf from k upward until the terms fall below 1e-300), with the
1e-9 relative bar unchanged and an absolute floor of 1e-15 for tails that
underflow both ways. No printed statistic, letter clause, bar or claim-map
entry changes. Run 2 (launched under A1 before the G24-3 line of run 1 had
been read) was stopped before its output was written and leaves no file.
