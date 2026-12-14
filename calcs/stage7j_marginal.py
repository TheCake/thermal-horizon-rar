"""
STAGE 7J part B: the marginalized-companion v7 fit — the decisive
instrument for 7I's COMPANION-DIRECTION verdict (design from the Opus
review exchange, adopted before the result made it urgent).

Everything the reviews contested is FREED JOINTLY, and the companion
fraction is constrained by the part-A completeness measurement instead
of a fence:
  WR_GRID    = [0.10, 0.20, 0.30, 0.40, 0.50]   (7I rode the 0.3 edge)
  FCOMP_GRID = [0.0, 0.10, 0.20, 0.35, 0.50, 0.70]  (spans Banik's 0.69)
  FPM_GRID   = [1.2, 1.5, 1.8]
Two samples: 'full' (14,071) and 'strict' (the 7I mask, 8,047). Two
result grades per seed-law: PROF (free profile, no prior — the
Banik-style full-freedom row, 4N continuity) and MARG (marginal over
eta/wr/fcomp/ffly/fpm with the part-A completeness prior on fcomp —
full sample: pi(f_true); strict sample: pi(residual rate r(f),
photometric-only = upper bound; grid values outside the prior's
support get ln pi = -1e9). Discrete-cell marginalization, stated.

GATE GB0 (regression, per seed-law, before anything is quoted): the
sub-cube at (wr <= 0.3, fcomp <= 0.1, fpm = 1.5) must reproduce the
stored baseline rows — data/stage4r_summary.txt (full) /
data/stage7i_s.txt (strict) — within |d a_hat| <= 0.02 and
|d dlnL(Newton)| <= 2.0. FAIL -> abort that sample's verdict.

BARS (pre-registered; evaluated on seed means; base seeds 31/101,
auto-extension to 202/303/404/505 on the ambiguous branch):
  FULL sample:
    ANCHOR-CONFIRMED  if a_marg >= 0.9 AND dNewton_marg >= +30, both laws.
    COMPANION-WIN     if a_marg <= 0.7 OR dNewton_marg <= +15, either law.
    else AMBIGUOUS -> extend, re-evaluate, then report as-is.
  STRICT sample:
    RESOLVED-INSTRUMENTAL if a_marg >= 0.9 AND dNewton_marg >= +25, both.
    COMPANION-CONFIRMED   if a_marg <= 0.7, both laws.
    else MIDDLE -> extend, re-evaluate, then report as-is.
  wr watch: flag EXTERNAL-INCONSISTENT if the marginal posterior puts
  >= 50% of its wr mass at wr >= 0.4 (beyond the Hwang-implied 20-22%).

SYNTHESIS QUADRANTS (credence moves pre-committed, NOTES-grade):
  (A) FULL confirmed & STRICT resolved      -> the 7I collapse was
      instrumentation (fence+grids); anomaly-real back to ~70%.
  (B) FULL confirmed & STRICT companion     -> unexplained subsample
      split; ~55-60%; carried openly; next = 7K/7L/DR4.
  (C) FULL companion-win (either strict)    -> the completeness-honest
      fit no longer needs the boost at detection grade; ~35-45%; the
      binary section is rebuilt around the model-light channels and the
      census; the mimicry ledger is reframed.
  (D) ambiguous after extension             -> reported as-is, carried.

PRE-VERDICT ADDITIONS (review exchange; logged before any MARG verdict
is read):
  PRIOR AXIS (amendment 3): the part-A prior is remapped to the HOST
  fraction — the axis the v7 fcomp parameter actually lives on (the
  blended-axis prior was restrictive-misspecified, biasing alpha HIGH).
  MARG rows produced under the earlier blended-axis prior are STALE and
  are purged before the verdict is read; cubes are prior-independent.
  STRICTPOW (the power gate; run as sample 'strictpow'): inject an
  alpha = 1.18 truth at the measured residual host rate into the strict
  selection (truth pop seed 777, count draws 888, multinomial at the
  strict bins' observed totals). GP bar: a_marg in [0.9, 1.5] and
  dN_marg >= +25 -> POWER-OK; otherwise POWER-FAIL and the
  strict-companion quadrant carries no weight (pre-stated).
  RIDGE + STRESS per seed-law: the (wr, fcomp) joint-posterior
  correlation (does the fit trade the two absorbers?) and the stress
  conditionals a_prof at fcomp = 0.5 and 0.7 (the conservative
  high-end quote a referee will ask for).

AMENDMENT 4 (logged pre-verdict; the third axis): the part-A host
inversion gives f_host = 0.42-0.57 (peak 0.51) — reproducing the known
solar-type multiplicity (~46%, Raghavan 2010) — which exposes the
model-side half of the units problem: 3K's fcomp <= 0.1 preference
under a TRUE ~0.5 host rate means the v7 companion amplitude law is
too strong per companion. The missing physics is identified: Gaia
astrometry tracks the PHOTOCENTER, whose wobble is
|q/(1+q) - l/(1+l)| * v_orb (l = L2/L1 from the same mass-magnitude
table) — the luminosity term cancels the mass wobble, exactly for
twins (the as-published law gives twins the maximum). The corrected
instrument ('photo' mode, the DECISIVE one for the bars):
  - photocenter amplitude law in the companion sector (mh unchanged —
    dynamical mass is real regardless of light);
  - amplitude-scale nuisance KW_GRID = [0.7, 1.0, 1.4] profiled
    jointly (residual amplitude-model error absorbed in BOTH
    directions; the S period-smearing factor is kept as published and
    NOT relitigated);
  - GATE GB0p (cross-mode regression): the photo-mode cube at
    fcomp = 0 must equal the as-published cube at fcomp = 0 to 1e-6
    (companions off => identical models);
  - the as-published ('raw') cubes are kept and reported as the
    continuity row (PROF only; the host prior does not apply to the
    raw fcomp axis);
  - photo-mode extension on ambiguity is +2 seeds (202/303), not +4
    (cost honesty: ~45-55 min per seed-law).

AMENDMENT 5 (logged before any photo-mode fit ran):
  (a) FPM grid-edge: raw-mode PROF rows chose fpm = 1.8 = the grid
      maximum — the correction-#4 standard applies; photo mode carries
      FPM_GRID = [1.2, 1.5, 1.8, 2.1, 2.4]. GB0p compares the shared
      first three fpm cells.
  (b) PROVENANCE OF THE PHOTOCENTER CORRECTION, disclosed: amendment 4
      was derived from part A's host inversion (f_host ~ 0.5 matching
      Raghavan vs 3K's 0.1 cap = amplitude-model overstrength; the
      a2ecf2e commit message's reasoning references no conditional),
      BUT the strict seed-31 stress row (fcomp = 0.5 -> alpha = 0) had
      already been written to disk, unread, before that commit.
      Registered-before-reading is not provably-before-existence, so
      THE AS-PUBLISHED (raw) CONDITIONAL VERDICT TRAVELS ALONGSIDE the
      corrected one everywhere. The raw conditional verdict, read from
      the cached cubes before any photo fit: at the measured host
      fraction (fcomp = 0.35/0.50) the full-sample fit returns
      alpha = 0 with Newton tying — at a likelihood cost of −505 to
      −1078 (−2000 at Banik's 0.69) relative to its own (0.1, ~1.1)
      optimum: the as-published amplitude law is internally
      inconsistent with the measured multiplicity; it cannot host it.
      Quote both halves together or not at all.
  (c) INDEPENDENT VALIDATION of the photocenter law: the same l(q)
      light-ratio table entering wfac = |q/(1+q) - l/(1+l)| is what
      part A's delta-distribution fit validated against the data
      (GA1/GA2; the twin shoulder at −0.75 mag is the high-q end where
      the cancellation is strongest).
  (d) Single-seed interim numbers are never verdict-grade (correction
      #10); bars evaluate on seed means only.

AMENDMENT 6 (7J-x, registered BEFORE the validation runs; adopted from
the second-review pass, whose per-arm standard we accept):
  (a) PER-ARM POWER VALIDATION. The 7J strictpow gate injected a
      simple-law truth into the STRICT selection only: the full sample
      carried the verdict without its own injection, and the BE arm was
      never asked to recover its own truth anywhere (the 2.00-edge
      failure was a cross-family read). Standard adopted: an arm's
      real-data null is VALIDATED only by an own-truth interior in-band
      recovery through the same prior on the same sample. New modes:
        fullpow      simple truth alpha = 1.18, full selection,
                     companions at the full-sample host peak; BAR (the
                     simple-full arm): a_marg in [0.9, 1.5] AND
                     dN_marg >= +25 on the simple row; the BE row is a
                     cross-family diagnostic, not a bar.
        fullpowbe    BE truth alpha = 1.13, full selection; BAR (the
                     BE-full arm): BE a_marg in [0.85, 1.45] AND
                     dN_marg >= +20.
        strictpowbe  BE truth alpha = 1.13, strict selection; BAR: as
                     fullpowbe (validates/repairs the BE strict arm
                     whose cross-family read failed).
      STANDING RULE (pre-committed): the COMPANION-WIN verdict is an
      either-law bar, so it STANDS if at least one full-sample arm
      validates; if BOTH full arms fail their own-truth injections, the
      verdict downgrades to PROVISIONAL-INSTRUMENT and the 7J credence
      move partially reverts (anomaly-real ~35% -> ~50%) pending
      instrument repair. A grid edge in a power gate disqualifies that
      arm exactly as it would a fit.
  (b) SEED BUDGET at the boundary (correction-#10 standard; agreement
      at a bound compresses the luck-detecting scatter): seeds 202,
      303, 404, 505 appended to full+strict photo. The boundary-free
      check statistic is the alpha-marginal gap lm(0.5) - lm(0).
      STANDING RULE: the verdict stands unless any new seed shows
      gap > -5 lnL or an interior a_marg > 0 at the peak prior; either
      event downgrades the verdict to AMBIGUOUS per the original tree.
  (c) LOW-END PRIOR CO-QUOTE (7J-e, stage7j_lowend.py): a_marg is
      quoted at the envelope peak AND at the 1-sigma-low recentring
      (full peak 0.51 -> 0.42). Result already on disk: the verdict
      survives the low end (a_marg seed means 0.19/0.25, bar <= 0.7
      fires) but the exact zero is peak-specific — at the low end the
      posterior sits at fcomp = 0.2 with a residual-boost scrap and
      Newton within +2..+7. Quote both.

AMENDMENT 7 (7J-z part 2 + 7J-g instrumentation; registered before any
photow run; batch may not be edited while running, as always):
  (a) 'photow' mode = photo + the per-system WIDTH CHANNEL: each system
      draws one g_i ~ N(0,1) (appended LAST in build_pop, so every
      earlier draw — hence every legacy cube — is unchanged), and its
      normalized velocity is smeared vtn -> vtn * exp(sq * g_i) AFTER
      the selection cut (mass/normalization-error semantics: the 3E
      sigma_m / 6P s-flat object; the cut acts on km/s observables,
      which a normalization error does not move). gamma is untouched —
      the channel is direction-neutral BY CONSTRUCTION, so 7J-g reads
      it cleanly. SQ_GRID = [0, 0.1, 0.2, 0.3]; legacy modes carry
      SQ_GRID = [0] and save 8-dim cubes exactly as before
      (exp(0) = 1.0 is an exact multiply).
  (b) GB0w regression gate: the photow cube's sq = 0 slice must equal
      the cached photo cube cell-for-cell to <= 1e-3 (the GB0p
      precedent bar — the reference cube comes from a different
      process, so the bar is cross-process-reproducibility grade;
      expected ~0). FAIL -> abort that seed-law.
  (c) the gamma-COLLAPSED TWIN cube (the 7J-g instrument): lnL_vt is
      accumulated from the SAME model histograms with the gamma axis
      summed out of both data and model (pp.sum over gamma), written to
      stage7j_cubevt_<sample>_photow_<seed>_<law>.npy. Gates: at
      alpha = 0 both cubes are law-blind (the BE Newton row is the
      simple row's cached array — bit-identical after save/load; the
      readers check it); disclosed: the vt construction is a collapse
      of the same model, not an independent reimplementation.
  (d) batch scope (cost honesty): FULL sample only, seeds 31/101, both
      laws (~40-55 min per seed-law). Extension rule: if
      |a_marg(31) - a_marg(101)| > 0.25 at the landed anchor (either
      law, read by stage7jz_read) -> +2 seeds (202/303). In photow
      mode the MARG/verdict blocks are SKIPPED — every anchor read
      lives in the pre-registered readers (stage7jz_read /
      stage7jg_read), because the landed anchor does not exist until
      part 1 ships it and cubes are prior-independent.
  (e) GB0w FIRST FIRING (2026-07-26, logged pre-results): the gate
      ABORTED seed-31-simple at 8.19e+02 — build_pop's photocenter
      amplitude branch was still gated on AMP == 'photo', so photow
      silently used the as-published raw wobble law (diff exactly 0 at
      fcomp = 0, growing monotonically along fcomp, kw-dependent = the
      companion-sector signature). Fixed to AMP in ('photo','photow');
      the invalid photow cube pair was DELETED before relaunch (the
      exists-check would otherwise resurrect it — the 7D stale-table
      lesson). Diagnostic peek at the invalid cube's sq-axis means is
      disclosed and superseded; no anchor read was performed on it.

argv: <sample: full|strict|strictpow|fullpow|fullpowbe|strictpowbe>
      [photo|photow] <seeds...>
Appends rows to data/stage7j_<sample>[_photo|_photow].txt; verdict
appended to data/stage7j_verdict.txt once both laws of all requested
seeds exist (raw/photo modes only).
"""
import os
import re
import sys
import time

import numpy as np
# correction #22 (PREREG-FIX2223.md): the model-side selection ceiling is
# the EBRH21 construction cut -- circular 5-Msun form (measured catalog
# edge 2.106 km/s kAU^0.5) + 2*sigma per axis (A8/H4: the sig pool
# carries the 0.5 factor in code and IS the per-axis sigma).
# SEL_LEGACY=1 restores the retired escape form (identity gate only).
import os as _os_sel
V0_CEIL = 2.978 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.106
CS_CEIL = 2.8284 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.0
from astropy.io import fits

SAMPLE = sys.argv[1] if len(sys.argv) > 1 else 'full'
POWS = ('strictpow', 'fullpow', 'fullpowbe', 'strictpowbe')
# 7J-z5 A-D arms (pre-reg f6916e0): twin-mismatch injections
ARMS = ('fullarma', 'fullarmb', 'fullarmc', 'fullarmd')
# 7J-z6 B4/GW1 arm (pre-reg 66a8045): width-shape truth injection
ARMW = ('fullarmw',)
# 7L: the Cookson-selection proxy sample (mask from stage7l_cookmask.py)
# 8D: 'anticook' = the COMPLEMENT of the cook mask (the removed 92% —
# the settling instrument, pre-reg in NOTES 8D; G17-ID partition
# identity lnL_full = lnL_cook + lnL_anti checked reader-side)
assert SAMPLE in ('full', 'strict', 'cook', 'anticook') \
    + POWS + ARMS + ARMW, SAMPLE
_rest = sys.argv[2:]
AMP = _rest[0] if (_rest and _rest[0] in ('photo', 'photow')) else 'raw'
if AMP != 'raw':
    _rest = _rest[1:]
SEEDS_REQ = [int(x) for x in _rest] or [31, 101]
TAG = {'photo': '_photo', 'photow': '_photow', 'raw': ''}[AMP]
OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
KW_GRID = (np.array([0.7, 1.0, 1.4]) if AMP in ('photo', 'photow')
           else np.array([1.0]))
# amendment 7: the per-system width channel (photow only; legacy grids
# carry the single sq=0 cell and save 8-dim cubes bit-identically)
SQ_GRID = (np.array([0.0, 0.1, 0.2, 0.3]) if AMP == 'photow'
           else np.array([0.0]))
# amendment 5: fpm rode the 1.8 grid edge in raw-mode PROF rows — the
# correction-#4 standard (grid-edge = artifact until the grid extends)
# applies; photo mode carries the extended grid
# E-ARM (7J-z5 pre-reg f6916e0): FPME=1 extends the grid to 3.0 (the
# D3 BE edge at 2.4, P = 0.95-0.98) and RETAGS the outputs '_photow3'
# so the operative decider cubes are never overwritten; the <=2.4
# slice must reproduce the operative photow cube <= 1e-3 (GB0e).
FPME = os.environ.get('FPME', '0') == '1'
FPM_EXT = np.array([1.2, 1.5, 1.8, 2.1, 2.4] + ([3.0] if FPME else []))
if FPME:
    assert AMP == 'photow', 'FPME is a photow-mode extension'
    TAG = '_photow3'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 7J-z6 (pre-reg 66a8045): WSHAPE adds one width-SHAPE axis to the noise
# model — 'floor': per-pair sigma_eff = sqrt((sg0*fpm)^2 + (ws/4.74047)^2)
# (error-INDEPENDENT jitter, ws in km/s); 'tail': fpm_eff = fpm*(1+
# (KT_TAIL-1)*[u_t < ws]) (a fraction ws of pairs at KT_TAIL x the core).
# The fpm grid keeps the 3.0 node (the chase must dissolve voluntarily).
# ws = 0 is BRANCHED to the legacy noise expression bit-for-bit, so the
# ws=0 slice of a WSHAPE cube must equal the photow3 cube EXACTLY (GW0).
# Grid values set from the Part A scales (amendment, logged pre-run).
WSHAPE = os.environ.get('WSHAPE', '')
WS_GRID = np.array([0.0])
KT_TAIL = 4.0
if WSHAPE:
    assert WSHAPE in ('floor', 'tail'), WSHAPE
    assert FPME and AMP == 'photow', 'WSHAPE needs the extended photow grid'
    WS_GRID = (np.array([0.0, 0.015, 0.030, 0.045]) if WSHAPE == 'floor'
               else np.array([0.0, 0.03, 0.08, 0.15]))
    TAG = f'_w{WSHAPE}'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 7J-d: FUNCS runs the function contest under the landed model — each
# fn in the comma list gets its own photow3-grid cube named
# ..._{seed}_{fn}.npy (the simple/BE naming pattern); OUT redirected so
# have_rows never collides with the sky rows.  Gates: G0-alpha0 (every
# function's alpha=0 row == the simple sky cube's, Newton is
# function-blind) and GD1 (lam100's table is bit-identical to BE, so
# its cube must reproduce the BE cube exactly = the free end-to-end
# FUNC-path regression).
FUNCS = os.environ.get('FUNCS', '')
if FUNCS:
    assert AMP == 'photow' and FPME and not WSHAPE, \
        'FUNCS = the landed photow3 model (9-dim)'
    assert SAMPLE == 'full', 'the function contest runs on the sky'
    OUT = 'data/stage7jd_funcs.txt'
# 7J-z7 (round 12): QLAW='t5' redraws the companion mass ratio from
# the arm-suite twin-t5 marginal law via a SINGLE-UNIFORM inverse CDF
# occupying the same rng slot as the flat draw — every other stream is
# untouched, so the fcomp = 0 slice must reproduce the operative
# photow3 cube BIT-FOR-BIT (G0-q; GB0w/GB0e are skipped-disclosed
# under QLAW because the q-draw differs at fcomp > 0 by design).
QLAW = os.environ.get('QLAW', '')
if QLAW:
    assert QLAW == 't5', QLAW
    assert AMP == 'photow' and FPME and not WSHAPE and not FUNCS, \
        'QLAW = the twin-q forced-scan mode on the photow3 grid'
    assert SAMPLE == 'full'
    TAG = '_qt5'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 8F (pre-reg in NOTES): ARMTAG suffixes OUT/cube naming so each
# WTRUTH config in the fat-tail arm sweep gets its own files — the
# cube exists-check would otherwise silently resurrect another
# config's cubes under the shared legacy name (the 7D stale-table
# lesson).  Naming-only: no model path reads it.
ARMTAG = os.environ.get('ARMTAG', '')
if ARMTAG:
    assert SAMPLE in ARMW and not WSHAPE and not FUNCS and not QLAW
    assert re.fullmatch(r'[a-z0-9]+', ARMTAG), ARMTAG
    TAG = f'{TAG}_{ARMTAG}'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 8G (pre-reg fd33fe0): ESEC=1 frees the 7J-z6-named frozen e-sector
# on the landed photow3 grid — EIN scales the power-law arm's frozen
# inner anchors (al = interp(..., [0.6*ein, 1.0*ein, eta, eta])), ERF
# frees the radial-component floor (e_rad = erf + (0.995-erf)*u_e).
# Two axes inserted after wr; cubes ..._esec_{seed}_{law}.npy, 11-dim.
# The (ein=1.0, erf=0.90) cell is BRANCHED to the legacy e_of verbatim,
# so that slice must equal the operative photow3 cube EXACTLY (G8G-0,
# abort-grade; GB0w/GB0e are skipped-disclosed — G8G-0 substitutes).
ESEC = os.environ.get('ESEC', '') == '1'
EIN_GRID = np.array([1.0])
ERF_GRID = np.array([0.90])
if ESEC:
    assert AMP == 'photow' and FPME and not WSHAPE and not FUNCS \
        and not QLAW and not ARMTAG, 'ESEC = the landed photow3 grid'
    assert SAMPLE == 'full', 'the e-sector control runs on the sky'
    EIN_GRID = np.array([0.5, 1.0, 1.5, 2.0])
    ERF_GRID = np.array([0.80, 0.90, 0.95])
    TAG = '_esec'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 8I-a (pre-reg 59a55cf): WSRV=1 = the wobble-survival instrument.
# Systems whose summed active-companion wobble amplitude
# kw*(w1+w2)*4.74047 km/s exceeds wcut LEAVE the model population
# (EDR3 RUWE-class selection physics: the catalog culls big
# wobblers; the model must too).  One WCUT axis between kw and sq;
# e-sector PINNED at the 8G mode (ein=1.0, erf=0.95) via singleton
# EIN/ERF grids; the wcut=1e9 branch passes the untouched arrays,
# so that slice must equal the esec cube's (1.0, 0.95) slice
# EXACTLY (G8I-0; GB0w/GB0e skipped-disclosed).
WSRV = os.environ.get('WSRV', '') == '1'
WCUT_GRID = np.array([1e9])
if WSRV:
    assert AMP == 'photow' and FPME and not WSHAPE and not FUNCS \
        and not QLAW and not ARMTAG and not ESEC, \
        'WSRV = the landed photow3 grid, exclusive mode'
    assert SAMPLE == 'full', 'the survival instrument runs on the sky'
    WCUT_GRID = np.array([0.05, 0.10, 0.20, 0.40, 1e9])
    EIN_GRID = np.array([1.0])
    ERF_GRID = np.array([0.95])
    TAG = '_wsrv'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 8J (pre-reg 2cec321): WSAT=1 = the wobble SATURATION instrument.
# Per-companion photocenter saturation w_eff = (w0/4.74047) *
# tanh(w*4.74047/w0) — the mid-shoulder mass survives, the km/s
# spike corner plateaus; mh (dynamical mass) untouched.  Shares the
# wx axis slot with WSRV (exclusive modes); the w0 = 1e9 node is
# BRANCHED to the verbatim legacy accumulation arrays, so that
# slice must equal the esec (1.0, 0.95) slice EXACTLY (G8J-0).
WSAT = os.environ.get('WSAT', '') == '1'
W0SAT_GRID = np.array([1e9])
if WSAT:
    assert AMP == 'photow' and FPME and not WSHAPE and not FUNCS \
        and not QLAW and not ARMTAG and not ESEC and not WSRV, \
        'WSAT = the landed photow3 grid, exclusive mode'
    assert SAMPLE == 'full', 'the saturation instrument runs on the sky'
    W0SAT_GRID = np.array([0.1, 0.2, 0.4, 0.8, 1e9])
    WCUT_GRID = W0SAT_GRID      # the shared wx axis (naming only)
    EIN_GRID = np.array([1.0])
    ERF_GRID = np.array([0.95])
    TAG = '_wsat'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 8L-b (pre-reg 2eeb161): LKER=1 replaces the legacy period-smearing
# S = min(1, P/17.8 yr) with the DERIVED PM-leakage curve
# L(u) = 3(sin u - u cos u)/u^3, u = pi*T/P, T = 2.83 yr (gated at
# 1.6e-9 in 8L-a; shape scout-confirmed; the 17.8-yr constant is
# NOT FOUND in the literature).  Parameter-free; rng streams
# untouched (S is deterministic in P), so the fcomp = 0 column is
# kernel-independent and must equal the esec (1.0, 0.95) slice
# EXACTLY (G8Lb-1; GB0w/GB0e skipped-disclosed).
LKER = os.environ.get('LKER', '') == '1'
if LKER:
    assert AMP == 'photow' and FPME and not WSHAPE and not FUNCS \
        and not QLAW and not ARMTAG and not ESEC and not WSRV \
        and not WSAT, 'LKER = the landed photow3 grid, exclusive'
    # T3 (SPEC_A s.2): in T3MODE=two the synthetic skies (forward_pp,
    # the fullpow/fullpowbe injections) also run under the kernel
    assert SAMPLE == 'full' or (os.environ.get('T3MODE', '') == 'two'
                                and SAMPLE in ('fullpow', 'fullpowbe')), \
        'the kernel round runs on the sky'
    EIN_GRID = np.array([1.0])
    ERF_GRID = np.array([0.95])
    TAG = '_lker'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# 12A (pre-reg PREREG-P1-TRANSFER.md): LKERF=0.90 runs the kernel on
# the OPERATIVE e-sector, the legacy singleton cell (ein=1.0,
# erf=0.90), instead of the 8L-b pin at 0.95 - so the kernel is the
# ONLY difference from the photow3 mode and the fcomp = 0 column must
# equal the operative photow3 cube's EXACTLY (G12A-1, abort-grade).
# Fresh tag '_lker90': no archived cube or row file shares the name.
LKERF = os.environ.get('LKERF', '')
assert not LKERF or (LKER and LKERF == '0.90'), \
    'LKERF = 0.90 only, and only with LKER=1'
if LKERF:
    ERF_GRID = np.array([0.90])
    TAG = '_lker90'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
# T3 (DR4 Test 3, code block A; calcs/dr4_t3_spec_A.md): T3MODE=two =
# the TWO-EPOCH mode. The sample was SELECTED with one velocity vector S
# (EDR3: kernel at 2.83 yr, sigma_S) and is OBSERVED with a second one O
# (DR4: kernel at T3_TOBS, companion direction advanced by T3_DT along a
# circular inner orbit, noise sigma_O of the SAME picked pair, deviates
# correlated with S's at rho). `keep` is evaluated on S exactly as in
# the legacy mode; the histogram is filled from O. Default T3MODE=''
# leaves every legacy path untouched. T3_TAG enters every output name,
# exists-check and resume key; in the legacy mode it is naming-only (the
# ARMTAG precedent: it lets the legacy regression A1 write to a fresh
# name). New random numbers come ONLY from np.random.default_rng([seed,
# 4]); the main stream is never touched (gate A7).
T3MODE = os.environ.get('T3MODE', '')
assert T3MODE in ('', 'two'), T3MODE
T3TWO = (T3MODE == 'two')
# T3 (block C, calcs/dr4_t3_spec_C.md): T3_SRC = 'edr3' (default) | 'dr4'
# (the pulled DR4 rows in env T3_PULLDIR through calcs/dr4_t3_build.py);
# 'dr4' only in T3MODE=two and with T3_SIGO=table
T3_SRC = os.environ.get('T3_SRC', 'edr3')
assert T3_SRC in ('edr3', 'dr4'), T3_SRC
assert T3_SRC == 'edr3' or T3TWO, 'T3_SRC=dr4 needs T3MODE=two'
T3_TAG = os.environ.get('T3_TAG', '')
if T3_TAG:
    assert re.fullmatch(r'[a-z0-9]+', T3_TAG), T3_TAG
    TAG = f'{TAG}_t3{T3_TAG}'
    OUT = f'data/stage7j_{SAMPLE}{TAG}.txt'
T3 = dict(two=False)
if not T3TWO:
    for _k in ('T3_TOBS', 'T3_DT', 'T3_RHO', 'T3_FPMSEL', 'T3_SIGO',
               'T3_AGRID', 'T3_LAWS', 'T3GATES', 'T3SENS'):
        assert _k not in os.environ, f'{_k} is set but T3MODE is not two'
else:
    assert T3_TAG, 'T3_TAG is required in T3MODE=two'
    # switches the DR4 chain does not use: asserted OFF (not half-supported)
    assert AMP == 'photow' and FPME, 'T3MODE=two = the photow3 grid'
    assert not WSHAPE and not FUNCS and not QLAW and not ARMTAG \
        and not ESEC and not WSRV and not WSAT, \
        'T3MODE=two: WSHAPE/FUNCS/QLAW/ARMTAG/ESEC/WSRV/WSAT must be off'
    # stage 4QE (2026-12-14): the Cookson selection and its complement are
    # admitted with the EDR3 source, so that their refit can store the
    # cell log-probabilities (the shared loader takes the sample mask)
    assert SAMPLE in ('full', 'fullpow', 'fullpowbe') or (
        SAMPLE in ('cook', 'anticook') and T3_SRC == 'edr3'), \
        'T3MODE=two runs on the frozen full sample (and its injections)'
    T3['two'] = True
    T3['tobs'] = float(os.environ['T3_TOBS'])
    T3['dt'] = float(os.environ['T3_DT'])
    _r = os.environ['T3_RHO']
    T3['rho'] = 'nested' if _r == 'nested' else float(_r)
    if T3['rho'] != 'nested':
        assert 0.0 <= T3['rho'] <= 1.0, T3['rho']
    _f = os.environ.get('T3_FPMSEL', 'tied')
    T3['fsel'] = 'tied' if _f == 'tied' else float(_f)
    T3['sigo'] = os.environ['T3_SIGO']
    assert T3['sigo'] == 'table' or T3['sigo'].startswith('scale:'), \
        T3['sigo']
    if T3_SRC == 'dr4':
        assert T3['sigo'] == 'table', 'T3_SRC=dr4 needs T3_SIGO=table'
    T3['agrid'] = os.environ.get('T3_AGRID', '')
    assert T3['agrid'] in ('', 'fine'), T3['agrid']
    T3['laws'] = os.environ.get('T3_LAWS', '')
# Stage 4QE (2026-12-14, Paper 1 recomputed on corrected pair velocities).
# T3_ROT is the switch of the shared loader calcs/dr4_t3_loader.py: unset
# = the pair velocities of the inline block below; '1' = the turn of the
# east/north axes between the two stars removed (stage 4QB). With T3_ROT
# unset this script runs as it did, line for line. With T3_ROT=1 and the
# EDR3 source it runs only in T3MODE=two (the mode that stores the cell
# log-probabilities), on the sky samples, under a tag that starts with
# 'rot'. Then (a) the loader with the switch OFF is still compared with
# the inline block bit for bit, (b) the data velocities, angles and
# histograms of the fit are the shared loader's corrected ones (asserted),
# (c) the model side is untouched: it reads no pair velocity, and every
# array without one is asserted unchanged, (d) the same run also sums the
# cubes on the histograms of the inline block (the switch-off cubes,
# files stage7j_cubeoff_* and stage7j_cubevtoff_*), and the archive
# identity gates are evaluated on those. T3_ROTREF = a path with {seed}
# and {law} that names the archived cube of the same configuration with
# the switch off (gate G4QE-0: equal exactly, abort-grade), or 'none'.
# The DR4 source (T3_SRC=dr4) reads the switch inside the build, as before.
_rot_raw = os.environ.get('T3_ROT', '')
assert _rot_raw in ('', '1'), f'T3_ROT: unknown {_rot_raw!r}'
T3ROT = (_rot_raw == '1') and T3_SRC == 'edr3'
T3_ROTREF = os.environ.get('T3_ROTREF', '')
if T3ROT:
    assert T3TWO, ('T3_ROT=1 with the EDR3 source needs T3MODE=two: the '
                   'legacy mode reads only its inline block and would fit '
                   'the uncorrected velocities without a word')
    assert SAMPLE in ('full', 'cook', 'anticook'), \
        'T3_ROT=1 (EDR3 source) runs on the sky samples'
    assert T3_TAG.startswith('rot'), \
        'T3_ROT=1 (EDR3 source): T3_TAG must start with rot'
    assert T3_ROTREF == 'none' or (
        'stage7j_cube_' in T3_ROTREF and '{seed}' in T3_ROTREF
        and '{law}' in T3_ROTREF), \
        ('T3_ROT=1 (EDR3 source): T3_ROTREF must name the switch-off '
         'reference cube (a path with {seed} and {law}), or be none')
    assert os.environ.get('T3GATES') != '1' \
        and os.environ.get('T3SENS') != '1', \
        'T3_ROT=1 (EDR3 source): the gate and sensitivity entries are off'
else:
    assert not (T3_SRC == 'edr3' and T3_TAG.startswith('rot')), \
        'a tag that starts with rot is kept for T3_ROT=1 runs'
    assert not T3_ROTREF, 'T3_ROTREF is set but T3_ROT=1 (EDR3) is not'
# Stage 4QE: T3_OCACHE = a directory in which the integrated wide orbits
# (the array returned by run(), one file per grid cell) are kept, so that
# a second sample at the same seeds does not integrate them again, and a
# restarted step does not either. The orbits depend on the seed, the
# family, the amplitude, eta, w_rad, the eccentricity sector and the
# integrator, and on nothing else: not on the sample, not on the transfer
# rule, not on any data (every input of run() is drawn before the noise
# pools are touched). Unset = no file is read or written. Allowed only
# with T3_ROT=1 and a named reference, so that gate G4QE-0 (the
# switch-off cube equal to the archived cube in every bit) stands behind
# every cube built from cached orbits.
T3_OCACHE = os.environ.get('T3_OCACHE', '')
if T3_OCACHE:
    assert T3ROT and T3_ROTREF != 'none', \
        'T3_OCACHE needs T3_ROT=1 (EDR3 source) and a reference in T3_ROTREF'
    os.makedirs(T3_OCACHE, exist_ok=True)


def _t3_ocache_path(seed, law, al, eta, wr, ein, erf):
    # Newton cells (amplitude 0) are the same for both families
    fam = 'newton' if al == 0.0 else law
    return os.path.join(
        T3_OCACHE, f"orbit_s{seed}_{fam}_a{al:.3f}_e{eta:.3f}_w{wr:.3f}"
        f"_x{ein:.3f}_r{erf:.3f}_adapt{os.environ.get('ADAPT', '1')}.npy")

src = open('calcs/stage2b_population.py').read()
ns = {}
exec(src.split('# ---------- validation')[0], ns)
run = ns['run']
GM = 4*np.pi**2; A0_CAN = 7.99e-7

def load_tab(path):
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)
LNY_U, TAB_S = load_tab('data/efe_boost_simple_g1p2.npy')
_,     TAB_B = load_tab('data/efe_boost_be_g1p2.npy')
LNY0, DLNY = LNY_U[0], LNY_U[1]-LNY_U[0]

d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
plx1,plx2 = d['parallax1'],d['parallax2']
eplx1,eplx2 = d['parallax_error1'],d['parallax_error2']
sep,Rch = d['sep_AU'],d['R_chance_align']
G1m,G2m = d['phot_g_mean_mag1'],d['phot_g_mean_mag2']
plx = 0.5*(plx1+plx2)
MG1 = G1m+5*np.log10(np.maximum(plx1,1e-6))-10
MG2 = G2m+5*np.log10(np.maximum(plx2,1e-6))-10
sigv = 4.74047/plx*np.sqrt(d['pmra_error1']**2+d['pmdec_error1']**2
                           +d['pmra_error2']**2+d['pmdec_error2']**2)
ok = (Rch<0.01)&(plx1>5)&(plx2>5)&(plx1/np.maximum(eplx1,1e-6)>20) \
   &(plx2/np.maximum(eplx2,1e-6)>20)&(np.abs(plx1-plx2)<3*np.hypot(eplx1,eplx2)) \
   &(sep>200)&(sep<50000)&(MG1>2.6)&(MG1<14.2)&(MG2>2.6)&(MG2<14.2)&(sigv<0.03)
if SAMPLE in ('strict', 'strictpow', 'strictpowbe'):
    ok0 = int(ok.sum())
    ok = ok & np.load('data/stage7i_strictmask.npy')
    print(f"strict sample: {int(ok.sum())}/{ok0} pairs", flush=True)
if SAMPLE == 'cook':
    ok0 = int(ok.sum())
    ok = ok & np.load('data/stage7l_cookmask.npy')
    print(f"cook sample: {int(ok.sum())}/{ok0} pairs", flush=True)
if SAMPLE == 'anticook':
    ok0 = int(ok.sum())
    ok = ok & ~np.load('data/stage7l_cookmask.npy')
    print(f"anticook sample: {int(ok.sum())}/{ok0} pairs", flush=True)
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])
Mtot_d = np.interp(MG1[ok],MG_T,MS_T)+np.interp(MG2[ok],MG_T,MS_T)
s_d = sep[ok]/1e3
# corrected velocities (4R convention, 6G formulas)
dec_m = np.deg2rad(0.5*(d['dec1']+d['dec2']))
dra = (d['ra2']-d['ra1']+180.0) % 360.0 - 180.0
sx_ = dra*np.cos(dec_m); sy_ = d['dec2']-d['dec1']
sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
sux_, suy_ = sx_/sn_, sy_/sn_
_cn = list(d.columns.names)
def _pick(*names):
    for n in names:
        if n in _cn: return np.asarray(d[n], dtype=np.float64)
    raise KeyError(names)
r1_ = _pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
r2_ = _pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
try:
    er1_ = _pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
    er2_ = _pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
except KeyError:
    er1_ = np.full(len(r1_), 2.0); er2_ = np.full(len(r2_), 2.0)
h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
       / np.maximum(w1_+w2_, 1e-12)
th_ = sep/(2.06265e8/plx)
pmcor_ = rvs_*th_*plx/4.74047
vx_ = d['pmra2']-d['pmra1'] + pmcor_*sux_
vy_ = d['pmdec2']-d['pmdec1'] + pmcor_*suy_
vt_d = (4.74047/plx[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
e_vx = np.sqrt(d['pmra_error1']**2+d['pmra_error2']**2)
e_vy = np.sqrt(d['pmdec_error1']**2+d['pmdec_error2']**2)
cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_,sy_)*np.hypot(vx_,vy_),
                                          1e-12)
gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
sig_c = ((4.74047/plx)*np.sqrt(0.5*(e_vx**2+e_vy**2)))
SBINS = [(0.2,2),(2,6),(6,20),(20,50)]
SC2 = (np.array([0.63, 3.46, 11.0, 31.6])/31.6)**2
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
GE = np.linspace(0, 90, 7)
NV, NG = 20, 6
data_2d, noise_pool = [], []
for b in SBINS:
    m = (s_d>=b[0])&(s_d<b[1])
    h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m], bins=[VE, GE])
    data_2d.append(h.astype(float))
    noise_pool.append(sig_c[ok][m])
if T3TWO and T3_SRC == 'dr4':
    # T3 on DR4 (block C): the kept pairs, data velocities and histograms
    # come from the DR4 build; sig_c stays EDR3, so sig_c[ok] = sigma_S.
    # T3_VEL=edr3 (pull A only): EDR3 velocities as a marked stand-in for
    # the mock gates, first line of the saved text, tags starting 'ev'.
    from dr4_t3_loader import t3_load
    from dr4_t3_build import EV_LINE
    _LD = t3_load('dr4', T3['sigo'], d=d)
    if not _LD['has_vel']:
        raise SystemExit('T3_SRC=dr4: no velocities (no pull B in '
                         'T3_PULLDIR, and T3_VEL is not edr3); the '
                         'fits need them: add pull B, or set '
                         'T3_VEL=edr3 (pull A only) for the marked '
                         'EDR3 stand-in. Stopped before any GPU work.')
    if _LD['vel_source'] == 'edr3':
        assert T3_TAG.startswith('ev'), \
            'T3_VEL=edr3 (EDR3 velocity stand-in): T3_TAG must start with ev'
        with open(OUT, 'a') as _f:    # printed by the build; saved here
            _f.write(EV_LINE + '\n')
    ok, s_d, Mtot_d = _LD['ok'], _LD['s_d'], _LD['Mtot_d']
    vt_d, gam_d = _LD['vt_d'], _LD['gam_d']
    data_2d, noise_pool = _LD['data_2d'], _LD['noise_pool']
vcen = np.sqrt(VE[:-1]*VE[1:]); gcen = 0.5*(GE[:-1]+GE[1:])
FLY = np.zeros((NV, NG))
for i in range(NV):
    for j in range(NG):
        FLY[i,j] = (1.0 if (0.5 <= vcen[i] <= 3.0) else 0.0) \
                   * max(30.0-gcen[j], 0.0)
FLY /= max(FLY.sum(), 1e-12)
UNI = np.ones((NV, NG))/(NV*NG)
sig_ok = sig_c[ok]
vc_ok = 0.9417*np.sqrt(Mtot_d/s_d)
UNI_B, FLY_B = [], []
for b in SBINS:
    m = (s_d>=b[0])&(s_d<b[1])
    cutp = V0_CEIL/np.sqrt(s_d[m]) + CS_CEIL*sig_ok[m]
    acc = np.array([(vcen[i]*vc_ok[m] <= cutp).mean() for i in range(NV)])
    for tpl, store in ((UNI, UNI_B), (FLY, FLY_B)):
        t = tpl*acc[:,None]
        store.append(t/max(t.sum(), 1e-12))

# T3: the shared loader (calcs/dr4_t3_loader.py). In EDR3 mode it must
# return arrays bit-identical to the inline block above (checked here
# on every two-epoch run, and by gate A8); the observation-side pools
# NOISE_O come from it (same pair order: one pick index = one pair).
NOISE_O = None
T3_RANGE = {}
# stage 4QE: the sample mask handed to the shared loader (None = the full
# sample, the call as it was). With T3_ROT=1 the switch is taken out of
# the environment for the check below, so that the loader with the switch
# OFF is still compared with the inline block on every run; it is put
# back in the stage 4QE block that follows.
_T3XM = None
if T3TWO and SAMPLE in ('cook', 'anticook'):
    _T3XM = np.load('data/stage7l_cookmask.npy')
    if SAMPLE == 'anticook':
        _T3XM = ~_T3XM
if T3ROT:
    _rot_env = os.environ.pop('T3_ROT')
if T3TWO:
    from dr4_t3_loader import t3_load
    _L = _LD if T3_SRC == 'dr4' else t3_load('edr3', T3['sigo'], d=d,
                                             extra_mask=_T3XM)
    assert np.array_equal(_L['ok'], ok) \
        and all(np.array_equal(_L[k_], v_) for k_, v_ in (
            ('s_d', s_d), ('Mtot_d', Mtot_d), ('vt_d', vt_d),
            ('gam_d', gam_d), ('sig_S', sig_ok))) \
        and all(np.array_equal(a_, b_) for a_, b_ in
                zip(_L['data_2d'] + _L['noise_pool'], data_2d + noise_pool)), \
        'T3 loader is not bit-identical to the inline block'
    NOISE_O = _L['noise_pool_O']

    def _t3_rho_one():
        # rho == 1 for every pair -> the S deviates serve O (no draw)
        if T3['rho'] == 'nested':
            return all(bool(np.all(qo >= qs)) for qo, qs in
                       zip(NOISE_O, noise_pool))
        return T3['rho'] == 1.0
    T3['rho_one'] = _t3_rho_one()
    # the identity point of SPEC_A s.2: the legacy post-cube lineage
    # gates (G8Lb-1 / G12A-1) are run there and skipped (disclosed)
    # elsewhere, where they cannot hold by construction
    T3['ident'] = (T3['tobs'] == 2.83 and T3['dt'] == 0.0
                   and T3['rho_one'] and T3['fsel'] == 'tied'
                   and T3['sigo'] == 'scale:1' and T3['agrid'] == '')
    _nout = [int(np.count_nonzero((vt_d[(s_d>=b[0])&(s_d<b[1])] < VE[0])
                                  | (vt_d[(s_d>=b[0])&(s_d<b[1])] > VE[-1])))
             for b in SBINS]
    print(f"T3 two-epoch: tag {T3_TAG}, T_OBS={T3['tobs']}, DT={T3['dt']}, "
          f"rho={T3['rho']} (rho_one={T3['rho_one']}), fpm_sel={T3['fsel']}"
          f", sigma_O={T3['sigo']}, agrid={T3['agrid'] or 'legacy'}; data "
          f"pairs outside the histogram range [{VE[0]}, {VE[-1]}] per bin "
          f"{_nout} (total {sum(_nout)} of {len(vt_d)}; clipped in, as "
          f"legacy)", flush=True)
    if os.environ.get('SEL_LEGACY') == '1' or \
            os.environ.get('ADAPT', '1') == '0':
        print("T3 WARNING: SEL_LEGACY=1 / ADAPT=0 = the pre-correction-22/23"
              " world (identity regression against the 8L-b archive cubes "
              "ONLY; never a DR4 run)", flush=True)

# Stage 4QE, T3_ROT=1 with the EDR3 source. The block above has compared
# the loader with the switch OFF against the inline block. Here the
# switch goes back on: every array that holds no pair velocity must be
# unchanged, and the data velocities, angles and histograms of the fit
# become the shared loader's corrected ones. DATA_OFF keeps the
# histograms of the inline block for the switch-off cubes.
DATA_OFF = None
T3ROT_MSG = ''
if T3ROT:
    os.environ['T3_ROT'] = _rot_env
    assert _L['rot'] is False, 'the switch-off check ran with the switch on'
    _LR = t3_load('edr3', T3['sigo'], d=d, extra_mask=_T3XM)
    assert _LR['rot'] is True, 'the shared loader did not apply T3_ROT=1'
    assert np.array_equal(_LR['ok'], ok) \
        and all(np.array_equal(_LR[k_], v_) for k_, v_ in (
            ('s_d', s_d), ('Mtot_d', Mtot_d), ('sig_S', sig_ok))) \
        and all(np.array_equal(a_, b_) for a_, b_ in
                zip(_LR['noise_pool'] + _LR['noise_pool_O'],
                    noise_pool + NOISE_O)), \
        'T3_ROT=1 changed an array that holds no pair velocity'
    DATA_OFF = [h_.copy() for h_ in data_2d]
    _vt_off, _gam_off = vt_d, gam_d
    vt_d, gam_d, data_2d = _LR['vt_d'], _LR['gam_d'], _LR['data_2d']
    # private copies of the loader's corrected arrays: the fit arrays are
    # compared with them again at the start of every seed
    _T3ROT_REF = dict(vt_d=_LR['vt_d'].copy(), gam_d=_LR['gam_d'].copy(),
                      data_2d=[h_.copy() for h_ in _LR['data_2d']])

    def _t3rot_check():
        assert np.array_equal(vt_d, _T3ROT_REF['vt_d']) \
            and np.array_equal(gam_d, _T3ROT_REF['gam_d']) \
            and len(data_2d) == len(_T3ROT_REF['data_2d']) \
            and all(np.array_equal(a_, b_) for a_, b_ in
                    zip(data_2d, _T3ROT_REF['data_2d'])), \
            'the fit arrays are not the corrected arrays of the shared loader'
        assert all(np.array_equal(a_, b_) for a_, b_ in
                   zip(_L['data_2d'], DATA_OFF)), \
            'the switch-off histograms are not those of the inline block'
        assert all(float(a_.sum()) == float(b_.sum()) for a_, b_ in
                   zip(data_2d, DATA_OFF)), 'pair counts per bin differ'
    _t3rot_check()

    def _t3rot_cell(vt_, gm_):
        # the (velocity, angle) cell of each pair, as np.histogram2d
        # places it (last edge inclusive)
        iv_ = np.clip(np.searchsorted(VE, np.clip(vt_, 0.021, 5.9),
                                      side='right') - 1, 0, NV-1)
        ig_ = np.clip(np.searchsorted(GE, gm_, side='right') - 1, 0, NG-1)
        return iv_*NG + ig_
    _c_off, _c_on = _t3rot_cell(_vt_off, _gam_off), _t3rot_cell(vt_d, gam_d)
    _nch, _nb = [], []
    for bi_, b in enumerate(SBINS):
        m = (s_d>=b[0])&(s_d<b[1])
        _nb.append(int(m.sum()))
        _nch.append(int(np.count_nonzero(_c_off[m] != _c_on[m])))
        # the cell index reproduces both histograms
        for c_, h_ in ((_c_off[m], DATA_OFF[bi_]), (_c_on[m], data_2d[bi_])):
            assert np.array_equal(
                np.bincount(c_, minlength=NV*NG).reshape(NV, NG), h_), \
                'cell index does not reproduce the histogram'
    assert sum(_nch) > 0, 'T3_ROT=1 moved no pair: the switch did not act'
    _nout_on = int(np.count_nonzero((vt_d < VE[0]) | (vt_d > VE[-1])))
    T3ROT_MSG = (
        f"T3ROT (stage 4QE): T3_ROT=1, EDR3 source, sample {SAMPLE}, "
        f"{len(vt_d)} pairs ({_nb} per separation bin). Loader with the "
        f"switch off = the inline block, bit for bit; mask, separations, "
        f"masses and noise pools unchanged by the switch; the fit arrays "
        f"are the shared loader's corrected velocities, angles and "
        f"histograms. Pairs in another (velocity, angle) cell: "
        f"{sum(_nch)} ({_nch} per bin); sum|histogram difference| = "
        f"{[int(np.abs(a_-b_).sum()) for a_, b_ in zip(data_2d, DATA_OFF)]}"
        f"; pairs outside the histogram range after the correction: "
        f"{_nout_on}; switch-off reference: {T3_ROTREF}")
    print(T3ROT_MSG, flush=True)

N = 500_000
A_GRID  = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID  = np.array([1.05, 1.3])
WR_GRID = np.array([0.10, 0.20, 0.30, 0.40, 0.50])
FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
FC0_GRID = np.array([0.10])
FFLY_GRID = np.array([0.05, 0.10])
FPM_GRID = np.array([1.2, 1.5, 1.8])
if AMP in ('photo', 'photow'):
    FPM_GRID = FPM_EXT
# T3 (E10): T3_AGRID=fine adds the amplitude nodes 0.1-0.4; the five
# legacy nodes keep their values and sit at indices 0, 5, 6, 7, 8 (A9)
if T3TWO and T3['agrid'] == 'fine':
    A_GRID = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0, 1.5, 2.0])

def build_pop(seed):
    rng = np.random.default_rng(seed)
    p = {}
    u = rng.random(N); lo, hi, g = 0.15, 60.0, -0.6
    p['a_s']  = ((lo**g+u*(hi**g-lo**g))**(1/g))*1e3
    p['u_e']  = rng.random(N)
    p['psi0'] = rng.random(N)*2*np.pi
    nrm = rng.normal(size=(N,3)); nrm /= np.linalg.norm(nrm,axis=1,keepdims=True)
    p['f_ip'] = np.sqrt(np.clip(1-nrm[:,0]**2,0,1))
    p['M_s']  = 0.6+1.8*rng.random(N)
    p['uph']  = rng.random(N)
    xhat = np.zeros((N,3)); xhat[:,0]=1
    ef = xhat-nrm*nrm[:,[0]]
    ef /= np.maximum(np.linalg.norm(ef,axis=1,keepdims=True),1e-12)
    p['ef'] = ef; p['e2'] = np.cross(nrm,ef)
    los = rng.normal(size=(N,3)); los /= np.linalg.norm(los,axis=1,keepdims=True)
    p['los'] = los
    p['u_mix'] = rng.random(N)
    p['pick'] = [rng.integers(0, max(len(q_),1), N) for q_ in noise_pool]
    p['gn1'], p['gn2'] = rng.normal(size=N), rng.normal(size=N)
    M_h = 0.5*p['M_s']
    p['comp'] = {}
    for k in (1, 2):
        u_q = rng.random(N)
        if QLAW == 't5':
            # twin-t5 marginal (the arm-suite convention: split 0.9/1.4,
            # low branch uniform [0.1, 0.9], spike uniform [0.9, 1.0])
            # from the SAME single uniform — stream-preserving
            s_ = 0.9/1.4
            q = np.where(u_q < s_, 0.1 + 0.8*(u_q/s_),
                         0.9 + 0.1*((u_q-s_)/(1.0-s_)))
        else:
            q = 0.1+0.9*u_q
        logP = rng.normal(5.03, 2.28, N)
        P_yr = 10**logP/365.25
        a_in = (M_h*(1+q)*P_yr**2)**(1/3)
        valid = (a_in < 130.0) & (a_in < p['a_s']/5.0)
        v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in,1e-3))
        if LKER:
            # 8L-b: the derived leakage kernel (series-guarded)
            u_ = np.pi*2.83/np.maximum(P_yr, 1e-9)
            S = np.where(u_ < 1e-2, 1.0 - u_*u_/10.0,
                         3.0*(np.sin(u_) - u_*np.cos(u_))
                         / np.maximum(u_, 1e-300)**3)
        else:
            S = np.minimum(1.0, P_yr/17.8)
        if AMP in ('photo', 'photow'):
            # photocenter wobble: astrometry follows the light, not the
            # mass — |q/(1+q) - l/(1+l)|, l = L2/L1 from the mass-mag
            # table; exactly zero for twins. (photow inherits the photo
            # amplitude law; the omission of 'photow' here was caught by
            # GB0w on its first firing — amendment 7e.)
            MGp = np.interp(-np.clip(M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
            MGs = np.interp(-np.clip(q*M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
            l_ = 10**(-0.4*(MGs-MGp))
            wfac = np.abs(q/(1+q) - l_/(1+l_))
        else:
            wfac = q/(1+q)
        w = wfac*v_orb*S/4.74047*valid
        if T3['two']:
            # T3: the observation-side amplitude, the same expression
            # with the kernel at T_OBS (deterministic in P: no draw).
            # Leakage rule: same series-guarded, SIGNED form. Older rule:
            # P/17.8*(2.83/T) = P/(17.8*T/2.83) (written so that T = 2.83
            # multiplies by 1.0 exactly).
            if LKER:
                u_O = np.pi*T3['tobs']/np.maximum(P_yr, 1e-9)
                S_O = np.where(u_O < 1e-2, 1.0 - u_O*u_O/10.0,
                               3.0*(np.sin(u_O) - u_O*np.cos(u_O))
                               / np.maximum(u_O, 1e-300)**3)
            else:
                S_O = np.minimum(1.0, P_yr/17.8*(2.83/T3['tobs']))
            w_O = wfac*v_orb*S_O/4.74047*valid
        if LKER and k == 1:
            sl_ = np.minimum(1.0, P_yr/17.8)
            mm = (P_yr > 3) & (P_yr < 18)
            P(f"G8Lb-2 kernel magnitude (slot-1 draws): L q25/50/75/90"
              f" = {np.round(np.percentile(S, [25, 50, 75, 90]), 3).tolist()}"
              f" vs S_legacy {np.round(np.percentile(sl_, [25, 50, 75, 90]), 3).tolist()};"
              f" mean L/S at P 3-18 yr = "
              f"{float(np.mean(S[mm])/np.mean(sl_[mm])):.2f}")
        wd = rng.normal(size=(N,3)); wd /= np.linalg.norm(wd,axis=1,keepdims=True)
        p['comp'][k] = dict(w=w, wd=wd, uc=rng.random(N), mh=q*M_h*valid)
        if T3['two']:
            p['comp'][k]['wO'] = w_O
            p['comp'][k]['P_yr'] = P_yr
    # amendment 7: the per-system width-channel draw — appended LAST so
    # every earlier draw (and therefore every legacy cube) is unchanged
    p['gs'] = rng.normal(size=N)
    # 7J-z6: the tail-membership draw — appended after gs, same rule
    p['ut'] = rng.random(N)
    if T3['two']:
        # T3: new random numbers come only from SEPARATE generators:
        # wperp (slot 1, slot 2) from default_rng([seed, 4]) only if
        # DT != 0; h1, h2 from default_rng([seed, 5]) only if rho != 1
        # for some pair.
        g4 = np.random.default_rng([seed, 4])
        for k in (1, 2):
            c = p['comp'][k]
            if T3['dt'] == 0.0:
                c['wdO'] = c['wd']          # no arithmetic, no draw
            else:
                # wperp: unit vector perpendicular to wd (one Gram-
                # Schmidt pass on a Gaussian draw); wd_O = cos(psi) wd +
                # sin(psi) wperp, psi = 2 pi DT / P (circular inner orbit
                # advanced by DT)
                r_ = g4.normal(size=(N, 3))
                r_ -= np.sum(r_*c['wd'], axis=1, keepdims=True)*c['wd']
                r_ /= np.linalg.norm(r_, axis=1, keepdims=True)
                psi_ = 2*np.pi*T3['dt']/c['P_yr']
                c['wdO'] = (np.cos(psi_)[:, None]*c['wd']
                            + np.sin(psi_)[:, None]*r_)
        if not T3['rho_one']:
            # main-loop ruling (12-06): h from its OWN generator [seed, 5]
            # so h is the same with and without the epoch shift (common
            # random numbers across DT options)
            g5 = np.random.default_rng([seed, 5])
            p['h1'], p['h2'] = g5.normal(size=N), g5.normal(size=N)
    return p

def e_of(p, eta, wr):
    al = np.interp(np.log10(p['a_s']), np.log10([100,500,1000,50000]),
                   [0.6, 1.0, eta, eta])
    e_pow = 0.95*p['u_e']**(1/(1+al))
    e_rad = 0.9+0.095*p['u_e']
    return np.where(p['u_mix'] < wr, e_rad, e_pow)

def e_of_x(p, eta, wr, ein, erf):
    # 8G generalized e-sector; the identity cell (1.0, 0.90) never
    # routes here — it takes the legacy e_of verbatim (G8G-0)
    al = np.interp(np.log10(p['a_s']), np.log10([100,500,1000,50000]),
                   [0.6*ein, 1.0*ein, eta, eta])
    e_pow = 0.95*p['u_e']**(1/(1+al))
    e_rad = erf+(0.995-erf)*p['u_e']
    return np.where(p['u_mix'] < wr, e_rad, e_pow)

def vp_c(p, e_s, tab_a):
    a_s, M_s = p['a_s'], p['M_s']
    rp, ra = a_s*(1-e_s), a_s*(1+e_s)
    xg, wg = np.polynomial.legendre.leggauss(32)
    lo_, hi_ = np.log(rp), np.log(ra)
    lr = 0.5*(hi_-lo_)[:,None]*xg[None,:] + 0.5*(hi_+lo_)[:,None]
    r = np.exp(lr)
    gN = GM*M_s[:,None]/r**2
    bst = np.interp(np.log(gN/A0_CAN), LNY_U, tab_a, right=1.0)
    dPhi = np.sum(wg[None,:]*bst*gN*r, axis=1)*0.5*(hi_-lo_)
    return np.sqrt(np.maximum(2*dPhi/(1-(rp/ra)**2), 0))

def _t3_deviates(p, idx, sg0, sgO):
    # T3: the O-side noise deviates. rho == 1 for every pair: the S
    # deviates themselves (no arithmetic, no draw); else
    # rho*g + sqrt(1-rho^2)*h with h from the separate generator.
    if T3['rho_one']:
        return p['gn1'][idx], p['gn2'][idx]
    rh_ = (np.minimum(1.0, sgO/sg0) if T3['rho'] == 'nested'
           else T3['rho'])
    cs_ = np.sqrt(1.0 - rh_*rh_)
    return (rh_*p['gn1'][idx] + cs_*p['h1'][idx],
            rh_*p['gn2'][idx] + cs_*p['h2'][idx])

def _lnL_point_two(p, o, diag=None):
    # T3 two-epoch version of lnL_point. Every model expression is
    # copied verbatim from the legacy body (WSAT/WSRV/WSHAPE are asserted
    # off in this mode, so their axes are singletons: wcut = 1e9 passes
    # the untouched arrays, ws = 0 takes the legacy noise expression).
    # S = selection vector (legacy, kernel at 2.83 yr, sigma_S, the
    # selection-side inflation); O = observation vector (kernel at T_OBS,
    # direction wd_O, sigma_O of the same picked pair, deviates at rho).
    # keep on S; histogram from O. Also stores log(pp) per histogram
    # cell (T3_LAST['lpp']) and counts kept model draws outside the
    # histogram range (T3_RANGE). `diag` = {'cells': set of (bi, fi, ki,
    # pi)}: the per-cell keep mask and O vectors are copied into it.
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    vpar = np.sum(vsky*b1,axis=1)
    vper = np.sum(vsky*b2,axis=1)
    s_kau = smag/1e3
    out = np.zeros((len(FCOMP_GRID), len(FC0_GRID), len(FFLY_GRID),
                    len(FPM_GRID), len(KW_GRID), len(WCUT_GRID),
                    len(SQ_GRID), len(WS_GRID)))
    out_vt = np.zeros_like(out)
    lpp = np.full(out.shape + (len(SBINS), NV, NG), np.nan)
    if T3ROT:
        # stage 4QE: the switch-off cubes (histograms of the inline block)
        out_off = np.zeros_like(out); out_vt_off = np.zeros_like(out)
    n_out = 0; n_all = 0; f_max = 0.0
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        if len(idx) < 500 or len(noise_pool[bi]) == 0: continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        pk_ = p['pick'][bi][idx] % len(noise_pool[bi])
        sg0 = noise_pool[bi][pk_]/4.74047
        sgO = NOISE_O[bi][pk_]/4.74047
        gfac = p['gs'][idx]
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        d1_i, d2_i = _t3_deviates(p, idx, sg0, sgO)
        sk_i = s_kau[idx]
        dvt = data_2d[bi].sum(axis=1)      # gamma-collapsed data (7J-g)
        if T3ROT:
            dvt_off = DATA_OFF[bi].sum(axis=1)
        for fi, fcm in enumerate(FCOMP_GRID):
            cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
            cvpO = np.zeros(len(idx)); cvqO = np.zeros(len(idx))
            mh_tot = np.zeros(len(idx))
            for k in (1, 2):
                c = p['comp'][k]
                act = c['uc'][idx] < fcm
                mh_tot += act*c['mh'][idx]
                cvp += act*c['w'][idx]*c['wd'][idx,0]
                cvq += act*c['w'][idx]*c['wd'][idx,1]
                cvpO += act*c['wO'][idx]*c['wdO'][idx,0]
                cvqO += act*c['wO'][idx]*c['wdO'][idx,1]
            boost = np.sqrt(1+mh_tot/p['M_s'][idx])
            for ki, kwv in enumerate(KW_GRID):
                vp_a = vpar[idx] + kwv*cvp
                vq_a = vper[idx] + kwv*cvq
                vp_aO = vpar[idx] + kwv*cvpO
                vq_aO = vper[idx] + kwv*cvqO
                for pi, fpm in enumerate(FPM_GRID):
                    fs_ = fpm if T3['fsel'] == 'tied' else T3['fsel']
                    # S: the legacy noisy vector and the legacy ceiling
                    vp_n = vp_a*boost + g1_i*sg0*fs_
                    vq_n = vq_a*boost + g2_i*sg0*fs_
                    vmag = np.hypot(vp_n, vq_n)
                    keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                                            + CS_CEIL*sg0*4.74047)
                    # O: the observed vector (same form, O-side inputs)
                    vp_nO = vp_aO*boost + d1_i*sgO*fpm
                    vq_nO = vq_aO*boost + d2_i*sgO*fpm
                    vmagO = np.hypot(vp_nO, vq_nO)
                    vtn = (vmagO/vc)[keep]
                    gmn = np.degrees(np.arccos(np.clip(
                        np.abs(vp_nO[keep])/np.maximum(vmagO[keep],1e-12),
                        0, 1)))
                    gk = gfac[keep]
                    if diag is not None and (bi, fi, ki, pi) in diag['cells']:
                        diag[(bi, fi, ki, pi)] = dict(
                            keep=keep.copy(), vtn=vtn.copy(), gmn=gmn.copy(),
                            vmagO=vmagO.copy(), idx=idx.copy())
                    for si, sqv in enumerate(SQ_GRID):
                        vts = vtn*np.exp(sqv*gk)
                        no_ = int(np.count_nonzero((vts < VE[0])
                                                   | (vts > VE[-1])))
                        n_out += no_; n_all += vts.size
                        f_max = max(f_max, no_/max(vts.size, 1))
                        h,_,_ = np.histogram2d(np.clip(vts,0.021,5.9), gmn,
                                               bins=[VE, GE])
                        p0 = np.maximum(h/max(h.sum(),1), 1e-5)
                        p0 /= p0.sum()
                        for ci, fc in enumerate(FC0_GRID):
                            for yi, ff in enumerate(FFLY_GRID):
                                wch = min(fc*SC2[bi], 0.5)
                                wfl = min(ff*SC2[bi], 0.5)
                                wtot = min(wch+wfl, 0.6)
                                mixc = (wch*UNI_B[bi]
                                        + wfl*FLY_B[bi])/(wch+wfl)
                                pp = (1-wtot)*p0 + wtot*mixc
                                lg_ = np.log(pp)
                                out[fi, ci, yi, pi, ki, 0, si, 0] += \
                                    np.sum(data_2d[bi]*lg_)
                                out_vt[fi, ci, yi, pi, ki, 0, si, 0] += \
                                    np.sum(dvt*np.log(pp.sum(axis=1)))
                                lpp[fi, ci, yi, pi, ki, 0, si, 0, bi] = lg_
                                if T3ROT:
                                    # stage 4QE: the same two sums on
                                    # the histograms of the inline block
                                    out_off[fi, ci, yi, pi, ki, 0, si, 0] += \
                                        np.sum(DATA_OFF[bi]*lg_)
                                    out_vt_off[fi, ci, yi, pi, ki, 0, si, 0] += \
                                        np.sum(dvt_off*np.log(pp.sum(axis=1)))
    if T3ROT:
        T3_LAST['off'] = (out_off, out_vt_off)
    T3_LAST['lpp'] = lpp
    T3_RANGE['out'] = T3_RANGE.get('out', 0) + n_out
    T3_RANGE['all'] = T3_RANGE.get('all', 0) + n_all
    T3_RANGE['fmax'] = max(T3_RANGE.get('fmax', 0.0), f_max)
    return out, out_vt

T3_LAST = {}

def lnL_point(p, o):
    if T3['two']:
        return _lnL_point_two(p, o)
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    vpar = np.sum(vsky*b1,axis=1)
    vper = np.sum(vsky*b2,axis=1)
    s_kau = smag/1e3
    out = np.zeros((len(FCOMP_GRID), len(FC0_GRID), len(FFLY_GRID),
                    len(FPM_GRID), len(KW_GRID), len(WCUT_GRID),
                    len(SQ_GRID), len(WS_GRID)))
    out_vt = np.zeros_like(out)
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        if len(idx) < 500 or len(noise_pool[bi]) == 0: continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        sg0 = noise_pool[bi][p['pick'][bi][idx] % len(noise_pool[bi])]/4.74047
        gfac = p['gs'][idx]
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        ut_i, sk_i = p['ut'][idx], s_kau[idx]
        dvt = data_2d[bi].sum(axis=1)      # gamma-collapsed data (7J-g)
        for fi, fcm in enumerate(FCOMP_GRID):
            cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
            mh_tot = np.zeros(len(idx)); wamp = np.zeros(len(idx))
            acts = []
            for k in (1, 2):
                c = p['comp'][k]
                act = c['uc'][idx] < fcm
                acts.append(act)
                mh_tot += act*c['mh'][idx]
                cvp += act*c['w'][idx]*c['wd'][idx,0]
                cvq += act*c['w'][idx]*c['wd'][idx,1]
                wamp += act*c['w'][idx]
            boost = np.sqrt(1+mh_tot/p['M_s'][idx])
            if WSAT:
                # 8J: per-node saturated wobble accumulations; the
                # identity node carries the VERBATIM legacy arrays
                cvv = []
                for w0 in W0SAT_GRID:
                    if w0 >= 1e8:
                        cvv.append((cvp, cvq))
                    else:
                        cp_ = np.zeros(len(idx))
                        cq_ = np.zeros(len(idx))
                        for kk in (1, 2):
                            cc = p['comp'][kk]
                            we = (w0/4.74047)*np.tanh(
                                cc['w'][idx]*4.74047/w0)
                            cp_ += acts[kk-1]*we*cc['wd'][idx,0]
                            cq_ += acts[kk-1]*we*cc['wd'][idx,1]
                        cvv.append((cp_, cq_))
            for ki, kwv in enumerate(KW_GRID):
                vp_a = vpar[idx] + kwv*cvp
                vq_a = vper[idx] + kwv*cvq
                amp_k = kwv*wamp*4.74047
                for wci, wct in enumerate(WCUT_GRID):
                  # 8I-a: wcut >= 1e8 passes the UNTOUCHED arrays (no
                  # boolean indexing), so the survival-off slice is
                  # bit-exact vs the esec (1.0, 0.95) slice (G8I-0)
                  if WSAT:
                      # 8J: node-wise saturated accumulation; no
                      # slicing; identity node = the legacy arrays
                      vp_b = vpar[idx] + kwv*cvv[wci][0]
                      vq_b = vper[idx] + kwv*cvv[wci][1]
                      bo_, sg_, gf_ = boost, sg0, gfac
                      g1_, g2_ = g1_i, g2_i
                      ut_, sk_, vc_ = ut_i, sk_i, vc
                  elif wct >= 1e8:
                      vp_b, vq_b, bo_ = vp_a, vq_a, boost
                      sg_, gf_, g1_, g2_ = sg0, gfac, g1_i, g2_i
                      ut_, sk_, vc_ = ut_i, sk_i, vc
                  else:
                      sv = amp_k <= wct
                      vp_b, vq_b, bo_ = vp_a[sv], vq_a[sv], boost[sv]
                      sg_, gf_ = sg0[sv], gfac[sv]
                      g1_, g2_ = g1_i[sv], g2_i[sv]
                      ut_, sk_, vc_ = ut_i[sv], sk_i[sv], vc[sv]
                  for pi, fpm in enumerate(FPM_GRID):
                    for wsi, ws in enumerate(WS_GRID):
                      # 7J-z6: ws = 0 keeps the LEGACY expression verbatim
                      # (same op order) so the slice is bit-exact (GW0)
                      if ws == 0.0:
                          vp_n = vp_b*bo_ + g1_*sg_*fpm
                          vq_n = vq_b*bo_ + g2_*sg_*fpm
                      elif WSHAPE == 'floor':
                          sig_eff = np.sqrt((sg_*fpm)**2 + (ws/4.74047)**2)
                          vp_n = vp_b*bo_ + g1_*sig_eff
                          vq_n = vq_b*bo_ + g2_*sig_eff
                      else:
                          sig_eff = sg_*fpm*(1.0 + (KT_TAIL-1.0)
                                             * (ut_ < ws))
                          vp_n = vp_b*bo_ + g1_*sig_eff
                          vq_n = vq_b*bo_ + g2_*sig_eff
                      vmag = np.hypot(vp_n, vq_n)
                      keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_)
                                              + CS_CEIL*sg_*4.74047)
                      vtn = (vmag/vc_)[keep]
                      gmn = np.degrees(np.arccos(np.clip(
                          np.abs(vp_n[keep])/np.maximum(vmag[keep],1e-12),
                          0, 1)))
                      gk = gf_[keep]
                      for si, sqv in enumerate(SQ_GRID):
                          # width channel: exp(0)=1.0 exactly, so sq=0
                          # reproduces the photo path bit-for-bit (GB0w)
                          vts = vtn*np.exp(sqv*gk)
                          h,_,_ = np.histogram2d(np.clip(vts,0.021,5.9), gmn,
                                                 bins=[VE, GE])
                          p0 = np.maximum(h/max(h.sum(),1), 1e-5)
                          p0 /= p0.sum()
                          for ci, fc in enumerate(FC0_GRID):
                              for yi, ff in enumerate(FFLY_GRID):
                                  wch = min(fc*SC2[bi], 0.5)
                                  wfl = min(ff*SC2[bi], 0.5)
                                  wtot = min(wch+wfl, 0.6)
                                  mixc = (wch*UNI_B[bi]
                                          + wfl*FLY_B[bi])/(wch+wfl)
                                  pp = (1-wtot)*p0 + wtot*mixc
                                  out[fi, ci, yi, pi, ki, wci, si, wsi] += \
                                      np.sum(data_2d[bi]*np.log(pp))
                                  out_vt[fi, ci, yi, pi, ki, wci, si, wsi] += \
                                      np.sum(dvt*np.log(pp.sum(axis=1)))
    return out, out_vt

def _forward_pp_two(p, o, fcm, fpm, fc, ff, sq=0.0):
    # T3 two-epoch version of forward_pp (synthetic skies): keep on S,
    # histogram from O; expressions copied verbatim from the legacy body
    # (the truth channels flr/ftl are asserted off in this mode).
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    vpar = np.sum(vsky*b1,axis=1)
    vper = np.sum(vsky*b2,axis=1)
    s_kau = smag/1e3
    pps = []
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        pk_ = p['pick'][bi][idx] % len(noise_pool[bi])
        sg0 = noise_pool[bi][pk_]/4.74047
        sgO = NOISE_O[bi][pk_]/4.74047
        vp_b = vpar[idx].copy(); vq_b = vper[idx].copy()
        vp_bO = vpar[idx].copy(); vq_bO = vper[idx].copy()
        mh_tot = np.zeros(len(idx))
        for k in (1, 2):
            c = p['comp'][k]
            act = c['uc'][idx] < fcm
            mh_tot += act*c['mh'][idx]
            vp_b += act*c['w'][idx]*c['wd'][idx,0]
            vq_b += act*c['w'][idx]*c['wd'][idx,1]
            vp_bO += act*c['wO'][idx]*c['wdO'][idx,0]
            vq_bO += act*c['wO'][idx]*c['wdO'][idx,1]
        boost = np.sqrt(1+mh_tot/p['M_s'][idx])
        fs_ = fpm if T3['fsel'] == 'tied' else T3['fsel']
        vp_n = vp_b*boost + p['gn1'][idx]*sg0*fs_
        vq_n = vq_b*boost + p['gn2'][idx]*sg0*fs_
        vmag = np.hypot(vp_n, vq_n)
        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(s_kau[idx])
                                + CS_CEIL*sg0*4.74047)
        d1_, d2_ = _t3_deviates(p, idx, sg0, sgO)
        vp_nO = vp_bO*boost + d1_*sgO*fpm
        vq_nO = vq_bO*boost + d2_*sgO*fpm
        vmagO = np.hypot(vp_nO, vq_nO)
        vtn = (vmagO/vc)[keep]
        if sq != 0.0:
            vtn = vtn*np.exp(sq*p['gs'][idx][keep])
        gmn = np.degrees(np.arccos(np.clip(
            np.abs(vp_nO[keep])/np.maximum(vmagO[keep],1e-12), 0, 1)))
        h,_,_ = np.histogram2d(np.clip(vtn,0.021,5.9), gmn, bins=[VE, GE])
        p0 = np.maximum(h/max(h.sum(),1), 1e-5); p0 /= p0.sum()
        wch = min(fc*SC2[bi], 0.5); wfl = min(ff*SC2[bi], 0.5)
        wtot = min(wch+wfl, 0.6)
        mixc = (wch*UNI_B[bi] + wfl*FLY_B[bi])/(wch+wfl)
        pps.append((1-wtot)*p0 + wtot*mixc)
    return pps

def forward_pp(p, o, fcm, fpm, fc, ff, sq=0.0, flr=0.0, ftl=0.0):
    if T3['two']:
        assert flr == 0.0 and ftl == 0.0, 'T3MODE=two: no truth channels'
        return _forward_pp_two(p, o, fcm, fpm, fc, ff, sq=sq)
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    vpar = np.sum(vsky*b1,axis=1)
    vper = np.sum(vsky*b2,axis=1)
    s_kau = smag/1e3
    pps = []
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        sg0 = noise_pool[bi][p['pick'][bi][idx] % len(noise_pool[bi])]/4.74047
        vp_b = vpar[idx].copy(); vq_b = vper[idx].copy()
        mh_tot = np.zeros(len(idx))
        for k in (1, 2):
            c = p['comp'][k]
            act = c['uc'][idx] < fcm
            mh_tot += act*c['mh'][idx]
            vp_b += act*c['w'][idx]*c['wd'][idx,0]
            vq_b += act*c['w'][idx]*c['wd'][idx,1]
        boost = np.sqrt(1+mh_tot/p['M_s'][idx])
        # 7J-z6 truth channels (defaults 0.0 keep the legacy expression
        # verbatim — every existing caller is bit-identical)
        if flr > 0.0:
            sig_eff = np.sqrt((sg0*fpm)**2 + (flr/4.74047)**2)
            vp_n = vp_b*boost + p['gn1'][idx]*sig_eff
            vq_n = vq_b*boost + p['gn2'][idx]*sig_eff
        elif ftl > 0.0:
            sig_eff = sg0*fpm*(1.0 + (KT_TAIL-1.0)*(p['ut'][idx] < ftl))
            vp_n = vp_b*boost + p['gn1'][idx]*sig_eff
            vq_n = vq_b*boost + p['gn2'][idx]*sig_eff
        else:
            vp_n = vp_b*boost + p['gn1'][idx]*sg0*fpm
            vq_n = vq_b*boost + p['gn2'][idx]*sg0*fpm
        vmag = np.hypot(vp_n, vq_n)
        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(s_kau[idx])
                                + CS_CEIL*sg0*4.74047)
        vtn = (vmag/vc)[keep]
        if sq != 0.0:
            vtn = vtn*np.exp(sq*p['gs'][idx][keep])
        gmn = np.degrees(np.arccos(np.clip(
            np.abs(vp_n[keep])/np.maximum(vmag[keep],1e-12), 0, 1)))
        h,_,_ = np.histogram2d(np.clip(vtn,0.021,5.9), gmn, bins=[VE, GE])
        p0 = np.maximum(h/max(h.sum(),1), 1e-5); p0 /= p0.sum()
        wch = min(fc*SC2[bi], 0.5); wfl = min(ff*SC2[bi], 0.5)
        wtot = min(wch+wfl, 0.6)
        mixc = (wch*UNI_B[bi] + wfl*FLY_B[bi])/(wch+wfl)
        pps.append((1-wtot)*p0 + wtot*mixc)
    return pps

def P(s):
    print(s, flush=True)
    with open(OUT, 'a') as f:
        f.write(s+"\n")

# --- the completeness prior on FCOMP_GRID ---------------------------------
pr = np.load('data/stage7j_prior.npz')
if SAMPLE in ('full', 'fullpow', 'fullpowbe', 'cook',
              'anticook') + ARMS + ARMW:
    xg, lp = pr['f_grid'], pr['lnpi_full']
else:
    xg, lp = pr['r_grid'], pr['lnpi_strict']
LNPI = np.full(len(FCOMP_GRID), -1e9)
inr = (FCOMP_GRID >= xg.min()) & (FCOMP_GRID <= xg.max())
LNPI[inr] = np.interp(FCOMP_GRID[inr], xg, lp)
P(f"STAGE 7J-B {SAMPLE} seeds {SEEDS_REQ}: wr={WR_GRID.tolist()}, "
  f"fcomp={FCOMP_GRID.tolist()}, fpm={FPM_GRID.tolist()}; "
  f"ln pi(fcomp) = {np.round(LNPI, 2).tolist()}")
if T3ROT:
    with open(OUT, 'a') as _f:      # printed above; saved with the rows
        _f.write(T3ROT_MSG + "\n")

if SAMPLE in POWS:
    if SAMPLE in ('strictpow', 'strictpowbe'):
        R_TR = float(np.load('data/stage7j_prior.npz')['r_host_hat'])
    else:
        R_TR = float(pr['f_grid'][int(np.argmax(pr['lnpi_full']))])
    A_TR, TAB_TR, LAWN = ((1.13, TAB_B, 'BE') if SAMPLE.endswith('be')
                          else (1.18, TAB_S, 'simple'))
    pt = build_pop(777)
    e_t = e_of(pt, 1.3, 0.2)
    tab_t = 1.0 + A_TR*(TAB_TR-1.0)
    vp_t = vp_c(pt, e_t, tab_t)
    ot = run(pt['a_s'], e_t, pt['psi0'], pt['f_ip'], pt['M_s'],
             pt['uph'], 8, 2500, 5, a0=A0_CAN, tab=tab_t, lny0=LNY0,
             dlny=DLNY, vp=vp_t)
    pps = forward_pp(pt, ot, R_TR, 1.5, 0.10, 0.05)
    rgs = np.random.default_rng(888)
    for bi in range(len(SBINS)):
        n_obs = int(data_2d[bi].sum())
        cnt = rgs.multinomial(n_obs, (pps[bi]/pps[bi].sum()).ravel())
        data_2d[bi] = cnt.reshape(NV, NG).astype(float)
    P(f"{SAMPLE}: injected {LAWN} alpha={A_TR} truth at host rate "
      f"{R_TR:.2f} (truth pop 777, count draws 888, observed-bin totals)")

if SAMPLE in ARMS:
    # 7J-z5 A-D twin-mismatch arms (pre-reg f6916e0): injected skies
    # carry the sky's confusion channels — sq_true = 0.2, fpm_true at
    # the per-law posterior mode, companions drawn TWIN t=5 (the GV7
    # winner) while the fitting model stays flat-q; fc/ff at the
    # pow-precedent 0.10/0.05; truth kw = 1.0 (forward_pp's implicit —
    # the fit profiles kw).  Run with FPME=1 so the 3.0 node is
    # available: whether twin-truth skies CHASE the fpm edge is the
    # E-read's attribution question.
    A_TR, TAB_TR, LAWN, FC_TR, FPM_TR = {
        'fullarma': (0.00, TAB_S, 'null',   0.20, 2.4),
        'fullarmb': (0.74, TAB_S, 'simple', 0.10, 2.1),
        'fullarmc': (0.70, TAB_B, 'BE',     0.10, 2.4),
        'fullarmd': (0.40, TAB_B, 'BE',     0.10, 2.4)}[SAMPLE]
    pt = build_pop(777)
    rga = np.random.default_rng(999)
    M_ha = 0.5*pt['M_s']
    NA = len(M_ha)
    for k in (1, 2):
        u = rga.random(NA)
        q = np.where(u < 0.9/1.4, 0.1 + 0.8*rga.random(NA),
                     0.9 + 0.1*rga.random(NA))
        logP = rga.normal(5.03, 2.28, NA)
        P_yr = 10**logP/365.25
        a_in = (M_ha*(1+q)*P_yr**2)**(1/3)
        valid = (a_in < 130.0) & (a_in < pt['a_s']/5.0)
        v_orb = 29.78*np.sqrt(M_ha*(1+q)/np.maximum(a_in, 1e-3))
        S_ = np.minimum(1.0, P_yr/17.8)
        MGp = np.interp(-np.clip(M_ha, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        MGs = np.interp(-np.clip(q*M_ha, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        l_ = 10**(-0.4*(MGs-MGp))
        wfac = np.abs(q/(1+q) - l_/(1+l_))
        w = wfac*v_orb*S_/4.74047*valid
        wd = rga.normal(size=(NA, 3))
        wd /= np.linalg.norm(wd, axis=1, keepdims=True)
        pt['comp'][k] = dict(w=w, wd=wd, uc=rga.random(NA),
                             mh=q*M_ha*valid)
    e_t = e_of(pt, 1.3, 0.2)
    if A_TR > 0:
        tab_t = 1.0 + A_TR*(TAB_TR-1.0)
        vp_t = vp_c(pt, e_t, tab_t)
        ot = run(pt['a_s'], e_t, pt['psi0'], pt['f_ip'], pt['M_s'],
                 pt['uph'], 8, 2500, 5, a0=A0_CAN, tab=tab_t, lny0=LNY0,
                 dlny=DLNY, vp=vp_t)
    else:
        ot = run(pt['a_s'], e_t, pt['psi0'], pt['f_ip'], pt['M_s'],
                 pt['uph'], 8, 2500, 1)
    pps = forward_pp(pt, ot, FC_TR, FPM_TR, 0.10, 0.05, sq=0.2)
    rgs = np.random.default_rng(888)
    for bi in range(len(SBINS)):
        n_obs = int(data_2d[bi].sum())
        cnt = rgs.multinomial(n_obs, (pps[bi]/pps[bi].sum()).ravel())
        data_2d[bi] = cnt.reshape(NV, NG).astype(float)
    P(f"{SAMPLE}: TWIN-MISMATCH injection {LAWN} alpha={A_TR} at "
      f"fcomp={FC_TR}, fpm={FPM_TR}, sq=0.2, twin-t5 companions "
      f"(truth pop 777, twin rng 999, count draws 888)")

if SAMPLE in ARMW:
    # 7J-z6 B4/GW1 arm: width-shape truth injection with MODEL-MATCHED
    # (flat-q, own-stream) companions — the arm isolates the width-shape
    # channel (design note logged in the amendment commit before any
    # run).  Truth via env WTRUTH = 'law,alpha,fcomp,fpm,sq,flr,ftl'.
    # The SAME injection is read twice: once with WSHAPE unset (B4 —
    # does the global-fpm fitter chase 3.0?) and once with WSHAPE set
    # (GW1 — own-truth shape recovery within one grid step); the
    # injection below is WSHAPE-independent by construction.
    wt = os.environ['WTRUTH'].split(',')
    LAWN = wt[0]
    A_TR, FC_TR, FPM_TR, SQ_TR, FLR_TR, FTL_TR = map(float, wt[1:])
    TAB_TR = TAB_B if LAWN == 'BE' else TAB_S
    pt = build_pop(777)
    e_t = e_of(pt, 1.3, 0.2)
    if A_TR > 0:
        tab_t = 1.0 + A_TR*(TAB_TR-1.0)
        vp_t = vp_c(pt, e_t, tab_t)
        ot = run(pt['a_s'], e_t, pt['psi0'], pt['f_ip'], pt['M_s'],
                 pt['uph'], 8, 2500, 5, a0=A0_CAN, tab=tab_t, lny0=LNY0,
                 dlny=DLNY, vp=vp_t)
    else:
        ot = run(pt['a_s'], e_t, pt['psi0'], pt['f_ip'], pt['M_s'],
                 pt['uph'], 8, 2500, 1)
    pps = forward_pp(pt, ot, FC_TR, FPM_TR, 0.10, 0.05, sq=SQ_TR,
                     flr=FLR_TR, ftl=FTL_TR)
    rgs = np.random.default_rng(888)
    for bi in range(len(SBINS)):
        n_obs = int(data_2d[bi].sum())
        cnt = rgs.multinomial(n_obs, (pps[bi]/pps[bi].sum()).ravel())
        data_2d[bi] = cnt.reshape(NV, NG).astype(float)
    P(f"{SAMPLE}: WIDTH-SHAPE injection {LAWN} alpha={A_TR} at "
      f"fcomp={FC_TR}, fpm={FPM_TR}, sq={SQ_TR}, flr={FLR_TR}, "
      f"ftl={FTL_TR} (truth pop 777, count draws 888, model-matched "
      f"companions)")
    chk = float(sum((data_2d[bi]*np.outer(np.arange(1, NV+1),
                                          np.arange(1, NG+1))).sum()
                    for bi in range(len(SBINS))))
    P(f"{SAMPLE}: injected-hist weighted checksum = {chk:.6f} (G8F-WT)")

# --- GB0 references -------------------------------------------------------
ROWRE = re.compile(r"seed (\d+) (simple|BE): a_hat=([0-9.]+) \(grid [0-9.]+, "
                   r"interior=(\w+)\), dlnL\(Newton\)=([+-][0-9.]+), "
                   r"wr=([0-9.]+)")
REF = {}
if SAMPLE not in POWS + ARMS + ARMW + ('anticook',):
    REFF = ('data/stage4r_summary.txt' if SAMPLE == 'full'
            else 'data/stage7i_s.txt')
    for m in ROWRE.finditer(open(REFF).read()):
        s_, law, ah, _, dn, _wr = m.groups()
        REF[(law, int(s_))] = (float(ah), float(dn))

prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
def profile_of(cb):
    prof = np.nanmax(cb, axis=tuple(range(1, cb.ndim)))
    imax = int(np.nanargmax(prof))
    ahat = A_GRID[imax]
    if 0 < imax < len(A_GRID)-1:
        x = A_GRID[imax-1:imax+2]; y = prof[imax-1:imax+2]
        c2_, c1_, _ = np.polyfit(x, y, 2)
        if c2_ < 0: ahat = -c1_/(2*c2_)
    return prof, ahat, imax

MROWRE = re.compile(r"MARG " + SAMPLE + r" seed (\d+) (simple|BE): "
                    r"a_marg=([0-9.]+), dN_marg=([+-][0-9.]+)")
PROWRE = re.compile(r"PROF " + SAMPLE + r" seed (\d+) (simple|BE): "
                    r"a_hat=([0-9.]+) ")
def have_rows():
    out = {}
    if os.path.exists(OUT):
        txt = open(OUT).read()
        rex = PROWRE if AMP == 'photow' else MROWRE
        for m in rex.finditer(txt):
            out[(m.group(2), int(m.group(1)))] = (
                float(m.group(3)),
                float(m.group(4)) if AMP != 'photow' else 0.0)
    return out

T3_OCN = {'read': 0, 'written': 0}      # stage 4QE: orbit cache counters


def run_seed(seed):
    t0 = time.time()
    if T3ROT:
        _t3rot_check()
    p = build_pop(seed)
    PHW = (AMP == 'photow')
    if FUNCS:
        law_list = []
        for fn in FUNCS.split(','):
            lu_f, tab_f = load_tab(f'data/efe_boost_{fn}_g1p2.npy')
            assert lu_f.shape == LNY_U.shape and \
                np.array_equal(lu_f, LNY_U), f'{fn}: grid mismatch'
            P(f"FUNC {fn}: B(y=1) = "
              f"{float(np.interp(0.0, LNY_U, tab_f)):.4f} (fingerprint)")
            law_list.append((fn, tab_f))
    else:
        law_list = [("simple", TAB_S), ("BE", TAB_B)]
    if T3['two'] and T3['laws']:
        # T3: optional family restriction (gate A9 runs one family)
        law_list = [x for x in law_list if x[0] in T3['laws'].split(',')]
        assert law_list, T3['laws']
    for li, (law, TAB) in enumerate(law_list):
        cpath = f'data/stage7j_cube_{SAMPLE}{TAG}_{seed}_{law}.npy'
        vpath = f'data/stage7j_cubevt_{SAMPLE}{TAG}_{seed}_{law}.npy'
        # T3: the per-cell log-probability table (float64), shape =
        # cube shape + (len(SBINS), NV, NG); part of the resume key
        lpath = f'data/stage7j_logpp_{SAMPLE}{TAG}_{seed}_{law}.npy'
        # stage 4QE (T3_ROT=1): the switch-off cubes of the same run,
        # part of the resume key
        opath = f'data/stage7j_cubeoff_{SAMPLE}{TAG}_{seed}_{law}.npy'
        ovpath = f'data/stage7j_cubevtoff_{SAMPLE}{TAG}_{seed}_{law}.npy'
        cube_off = cubevt_off = None
        cubevt = None
        if os.path.exists(cpath) and (not PHW or os.path.exists(vpath)) \
                and (not T3['two'] or os.path.exists(lpath)) \
                and (not T3ROT or (os.path.exists(opath)
                                   and os.path.exists(ovpath))):
            cube = np.load(cpath)
            if cube.ndim == 7:      # legacy raw cube without the K axis
                cube = cube[..., None]
            if PHW:
                cubevt = np.load(vpath)
            if T3ROT:
                cube_off, cubevt_off = np.load(opath), np.load(ovpath)
        else:
            shp = (len(A_GRID), len(E_GRID), len(WR_GRID))
            if ESEC:
                shp = shp + (len(EIN_GRID), len(ERF_GRID))
            shp = shp + (len(FCOMP_GRID), len(FC0_GRID), len(FFLY_GRID),
                         len(FPM_GRID), len(KW_GRID))
            if WSRV or WSAT:
                shp = shp + (len(WCUT_GRID),)
            if PHW:
                shp = shp + (len(SQ_GRID),)
            if WSHAPE:
                shp = shp + (len(WS_GRID),)
            cube = np.full(shp, np.nan)
            cubevt = np.full(shp, np.nan) if PHW else None
            if T3['two']:
                t3lp = np.full(shp + (len(SBINS), NV, NG), np.nan)
                t3_newt = {}
                T3_RANGE.clear()
            if T3ROT:
                cube_off = np.full(shp, np.nan)
                cubevt_off = np.full(shp, np.nan)
                off_newt = {}
            newt_cache = {}
            # 8G: legacy mode carries the singleton (1.0, 0.90) cell,
            # so this loop is the legacy loop cell-for-cell there
            esec_cells = [(xi, ri, float(ein), float(erf))
                          for xi, ein in enumerate(EIN_GRID)
                          for ri, erf in enumerate(ERF_GRID)]
            for ai, al in enumerate(A_GRID):
                tab_a = 1.0 + al*(TAB-1.0)
                for ei, eta in enumerate(E_GRID):
                    for wi, wr in enumerate(WR_GRID):
                      for xi, ri, ein, erf in esec_cells:
                        ix = ((ai, ei, wi, xi, ri) if ESEC
                              else (ai, ei, wi))
                        ck = (ei, wi, xi, ri)
                        if al == 0.0 and li > 0 and ck in newt_cache:
                            cube[ix], _vv = newt_cache[ck]
                            if PHW:
                                cubevt[ix] = _vv
                            if T3['two']:
                                t3lp[ix] = t3_newt[ck]
                            if T3ROT:
                                cube_off[ix], cubevt_off[ix] = off_newt[ck]
                            continue
                        if ein == 1.0 and erf == 0.90:
                            e_s = e_of(p, eta, wr)
                        else:
                            e_s = e_of_x(p, eta, wr, ein, erf)
                        vp = vp_c(p, e_s, tab_a) if al > 0 else None
                        mode = 5 if al > 0 else 1
                        kw = dict(a0=A0_CAN, tab=tab_a, lny0=LNY0, dlny=DLNY,
                                  vp=vp) if al > 0 else {}
                        o = None
                        if T3_OCACHE:
                            # stage 4QE: the orbits of this cell, if kept
                            ocp_ = _t3_ocache_path(seed, law, al, eta, wr,
                                                   ein, erf)
                            if os.path.exists(ocp_):
                                o = np.load(ocp_)
                                assert o.dtype == np.float64 \
                                    and o.shape == (N, 7), (ocp_, o.shape)
                                T3_OCN['read'] += 1
                        if o is None:
                            o = run(p['a_s'], e_s, p['psi0'], p['f_ip'], p['M_s'],
                                    p['uph'], 8, 2500, mode, **kw)
                            if T3_OCACHE:
                                assert o.dtype == np.float64 \
                                    and o.shape == (N, 7), o.shape
                                np.save(ocp_ + '.part.npy', o)
                                os.replace(ocp_ + '.part.npy', ocp_)
                                T3_OCN['written'] += 1
                        l2, lv = lnL_point(p, o)
                        if not (WSRV or WSAT):   # strip the wx axis (len 1)
                            l2 = l2[:, :, :, :, :, 0]
                            lv = lv[:, :, :, :, :, 0]
                        if not WSHAPE:      # strip the ws axis (len 1)
                            l2 = l2[..., 0]
                            lv = lv[..., 0]
                        if not PHW:
                            l2 = l2[..., 0]
                            lv = lv[..., 0]
                        cube[ix] = l2
                        if PHW:
                            cubevt[ix] = lv
                        if al == 0.0:
                            newt_cache[ck] = (l2, lv)
                        if T3['two']:
                            # strip the wx (axis 5) and ws axes as above
                            lp_ = T3_LAST['lpp'][:, :, :, :, :, 0]
                            lp_ = lp_[:, :, :, :, :, :, 0]
                            t3lp[ix] = lp_
                            if al == 0.0:
                                t3_newt[ck] = lp_
                        if T3ROT:
                            # stage 4QE: T3MODE=two is the photow3 grid;
                            # the wx (axis 5) and ws (last) axes are
                            # stripped exactly as for l2 and lv above
                            lo_, lvo_ = T3_LAST['off']
                            lo_ = lo_[:, :, :, :, :, 0][..., 0]
                            lvo_ = lvo_[:, :, :, :, :, 0][..., 0]
                            cube_off[ix] = lo_
                            cubevt_off[ix] = lvo_
                            if al == 0.0:
                                off_newt[ck] = (lo_, lvo_)
            if T3_OCACHE:
                P(f"T3 orbit cache {law} seed {seed}: {T3_OCN['read']} cells "
                  f"read from {T3_OCACHE}, {T3_OCN['written']} integrated "
                  f"and written (counts since the start of the process)")
            if T3ROT:
                np.save(opath, cube_off)
                np.save(ovpath, cubevt_off)
            np.save(cpath, cube)
            if PHW:
                np.save(vpath, cubevt)
            if T3['two']:
                np.save(lpath, t3lp)
                # self-check: the stored table rebuilds the cube
                rec = np.zeros(cube.shape)
                for bi in range(len(SBINS)):
                    rec += np.sum(data_2d[bi]*t3lp[..., bi, :, :],
                                  axis=(-2, -1))
                drec = float(np.nanmax(np.abs(rec - cube)))
                fr_ = T3_RANGE.get('out', 0)/max(T3_RANGE.get('all', 0), 1)
                P(f"T3 {law} seed {seed}: log-prob table {lpath} float64 "
                  f"{t3lp.shape} ({t3lp.nbytes/1e6:.0f} MB); "
                  f"max|cube rebuilt from table - cube| = {drec:.2e}; "
                  f"kept model draws outside the histogram range "
                  f"[{VE[0]}, {VE[-1]}]: {fr_:.3e} of all cells' draws "
                  f"(max per cell {T3_RANGE.get('fmax', 0.0):.3e}; "
                  f"Newton cells reused for BE are not recounted)")
        # Newton cache trick above only fills BE from simple within one
        # process run; cube files are per-law so reruns are consistent.
        if T3ROT:
            # Stage 4QE. (1) Both cubes of this run are rebuilt from the
            # stored table (pass mark 1e-9, as for the reader). (2) Gate
            # G4QE-0, abort-grade: the switch-off cubes must equal the
            # archived cubes named by T3_ROTREF exactly. (3) The lineage
            # gates below compare with archive cubes that were computed
            # on the velocities of the inline block, so they are
            # evaluated on the switch-off cubes; the corrected cubes come
            # back before the PROF row.
            assert bool(np.isfinite(cube).all()) \
                and bool(np.isfinite(cubevt).all()) \
                and bool(np.isfinite(cube_off).all()) \
                and bool(np.isfinite(cubevt_off).all()), \
                f'stage 4QE: non-finite cube value {law} seed {seed}'
            lpt_ = np.load(lpath, mmap_mode='r')
            assert lpt_.shape == cube.shape + (len(SBINS), NV, NG), lpt_.shape
            rec_on = np.zeros(cube.shape); rec_off = np.zeros(cube.shape)
            for bi in range(len(SBINS)):
                blk_ = np.asarray(lpt_[..., bi, :, :])
                rec_on += np.sum(data_2d[bi]*blk_, axis=(-2, -1))
                rec_off += np.sum(DATA_OFF[bi]*blk_, axis=(-2, -1))
            del lpt_
            dr_on = float(np.max(np.abs(rec_on - cube)))
            dr_off = float(np.max(np.abs(rec_off - cube_off)))
            dch = float(np.max(np.abs(cube - cube_off)))
            P(f"T3ROT {SAMPLE} seed {seed} {law}: max|cube rebuilt from "
              f"the table - cube| = {dr_on:.2e} (corrected histograms), "
              f"{dr_off:.2e} (histograms of the inline block) -> "
              f"{'PASS' if max(dr_on, dr_off) <= 1e-9 else 'FAIL'} (bar "
              f"1e-9); max|corrected cube - switch-off cube| = {dch:.3f}")
            assert max(dr_on, dr_off) <= 1e-9, \
                f'stage 4QE: table does not rebuild the cubes {law} {seed}'
            assert dch > 0.0, 'stage 4QE: the correction changed no cell'
            if T3_ROTREF == 'none':
                P(f"G4QE-0 {SAMPLE} seed {seed} {law}: no switch-off "
                  f"reference named (T3_ROTREF=none) - SKIPPED (disclosed)")
            else:
                rp_ = T3_ROTREF.format(seed=seed, law=law)
                rv_ = rp_.replace('stage7j_cube_', 'stage7j_cubevt_')
                rc_, rvv_ = np.load(rp_), np.load(rv_)
                assert rc_.shape == cube_off.shape == rvv_.shape, \
                    f'G4QE-0 shape {law} seed {seed}'
                d0 = float(np.max(np.abs(cube_off - rc_)))
                dv = float(np.max(np.abs(cubevt_off - rvv_)))
                same_ = bool(np.array_equal(cube_off, rc_)
                             and np.array_equal(cubevt_off, rvv_))
                P(f"G4QE-0 {SAMPLE} seed {seed} {law}: switch-off cubes of "
                  f"this run against {rp_} and its cubevt twin: max|diff| "
                  f"= {d0:.2e} / vt {dv:.2e}; equal in every bit = {same_}"
                  f" -> {'PASS' if same_ else 'FAIL'} (bar: exactly 0)")
                assert same_, f'G4QE-0 FAILED {law} seed {seed}'
            cube_on, cubevt_on = cube, cubevt
            cube, cubevt = cube_off, cubevt_off
        pe = prior_eta.reshape((1, len(E_GRID)) + (1,)*(cube.ndim-2))
        cb = cube + pe
        cube9 = cube[..., 0] if WSHAPE else cube
        if FUNCS:
            # G0-alpha0 (7J-d): Newton is function-blind — this cube's
            # alpha=0 row must equal the simple sky cube's exactly
            sref = f'data/stage7j_cube_{SAMPLE}_photow3_{seed}_simple.npy'
            if os.path.exists(sref):
                sc = np.load(sref)
                d0 = float(np.nanmax(np.abs(cube[0] - sc[0])))
                P(f"G0a0 {law} seed {seed}: max|alpha0-simple| = "
                  f"{d0:.2e} -> {'PASS' if d0 <= 1e-9 else 'FAIL'}")
                if d0 > 1e-9:
                    P(f"ABORT {law} seed {seed}: G0-alpha0 failed")
                    continue
            else:
                P(f"G0a0 {law} seed {seed}: simple reference absent - "
                  f"SKIPPED (disclosed)")
            if law == 'lam100':
                # GD1: the lam100 table is bit-identical to BE, so the
                # cube must reproduce the BE cube exactly
                bref = f'data/stage7j_cube_{SAMPLE}_photow3_{seed}_BE.npy'
                if os.path.exists(bref):
                    bc = np.load(bref)
                    d1 = float(np.nanmax(np.abs(cube - bc)))
                    P(f"GD1 lam100 seed {seed}: max|lam100-BE| = "
                      f"{d1:.2e} -> {'PASS' if d1 <= 1e-9 else 'FAIL'}")
                    if d1 > 1e-9:
                        P(f"ABORT lam100 seed {seed}: GD1 failed")
                        continue
        if QLAW:
            # G0-q (7J-z7 pre-reg): companions off => the q-law is
            # inert, and the redraw is stream-preserving, so the
            # fcomp = 0 slice must reproduce the operative photow3
            # cube EXACTLY
            p3p = f'data/stage7j_cube_{SAMPLE}_photow3_{seed}_{law}.npy'
            if os.path.exists(p3p):
                p3 = np.load(p3p)
                d0 = float(np.nanmax(np.abs(
                    cube[:, :, :, 0:1] - p3[:, :, :, 0:1])))
                P(f"G0q {SAMPLE} seed {seed} {law}: "
                  f"max|qt5(fcomp=0)-photow3| = {d0:.2e} -> "
                  f"{'PASS' if d0 <= 1e-9 else 'FAIL'}")
                if d0 > 1e-9:
                    P(f"ABORT {SAMPLE} seed {seed} {law}: G0-q failed")
                    continue
            else:
                P(f"G0q {SAMPLE} seed {seed} {law}: photow3 reference "
                  f"absent - SKIPPED (disclosed)")
        if WSHAPE:
            # GW0 (7J-z6 pre-reg): the ws = 0 slice must reproduce the
            # photow3 cube EXACTLY (the ws=0 branch keeps the legacy
            # noise expression verbatim)
            p3p = f'data/stage7j_cube_{SAMPLE}_photow3_{seed}_{law}.npy'
            if os.path.exists(p3p):
                p3 = np.load(p3p)
                dmax = float(np.nanmax(np.abs(cube9 - p3)))
                P(f"GW0 {SAMPLE} seed {seed} {law} [{WSHAPE}]: "
                  f"max|ws0-photow3| = {dmax:.2e} -> "
                  f"{'PASS' if dmax <= 1e-3 else 'FAIL'}")
                if dmax > 1e-3:
                    P(f"ABORT {SAMPLE} seed {seed} {law}: GW0 failed")
                    continue
            else:
                P(f"GW0 {SAMPLE} seed {seed} {law}: photow3 cube absent "
                  f"- SKIPPED (disclosed)")
        if PHW and QLAW:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED under QLAW "
              f"(q-draw differs at fcomp>0 by design; G0-q substitutes)")
        t3_lg = (not T3['two']) or T3['ident']
        if PHW and LKER and not t3_lg:
            P(f"G12A-1/G8Lb-1 {SAMPLE} seed {seed} {law}: SKIPPED in "
              f"T3MODE=two off the identity point (they compare against "
              f"one-vector archive cubes; disclosed)")
        if PHW and LKER and LKERF and t3_lg:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED under LKER "
              f"(G12A-1 substitutes at the fcomp=0 column)")
            # G12A-1 (12A pre-reg, abort-grade): fcomp = 0 is
            # kernel-independent and the e-sector is the legacy cell -
            # the column must equal the operative photow3 cube's EXACTLY
            p3p = f'data/stage7j_cube_{SAMPLE}_photow3_{seed}_{law}.npy'
            v3p = f'data/stage7j_cubevt_{SAMPLE}_photow3_{seed}_{law}.npy'
            c3_, v3_ = np.load(p3p), np.load(v3p)
            assert c3_.shape == cube.shape == v3_.shape == cubevt.shape, \
                f'G12A-1 shape {law} seed {seed}'
            # the maxima below skip NaN: a non-finite value fails here
            assert bool(np.isfinite(cube).all()) and \
                bool(np.isfinite(cubevt).all()), \
                f'G12A-1 non-finite value {law} seed {seed}'
            d0 = float(np.nanmax(np.abs(
                cube[:, :, :, 0:1] - c3_[:, :, :, 0:1])))
            dv = float(np.nanmax(np.abs(
                cubevt[:, :, :, 0:1] - v3_[:, :, :, 0:1])))
            # the kernel must ACT where companions exist (a silent
            # fall-through to the legacy S would give 0 here too)
            dk = float(np.nanmax(np.abs(
                cube[:, :, :, 1:] - c3_[:, :, :, 1:])))
            P(f"G12A-1 {SAMPLE} seed {seed} {law}: max|lker90(fcomp=0)-"
              f"photow3| = {d0:.2e} / vt {dv:.2e} -> "
              f"{'PASS' if max(d0, dv) <= 1e-9 else 'FAIL'}; "
              f"max|lker90-photow3| at fcomp>0 = {dk:.2e} -> "
              f"{'PASS' if dk >= 1.0 else 'FAIL'}")
            assert max(d0, dv) <= 1e-9, f'G12A-1 FAILED {law} seed {seed}'
            assert dk >= 1.0, f'G12A-1 kernel inert {law} seed {seed}'
        if PHW and LKER and not LKERF and t3_lg:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED under LKER "
              f"(G8Lb-1 substitutes at the fcomp=0 column)")
            # G8Lb-1 (8L-b pre-reg 2eeb161, abort-grade): fcomp = 0 is
            # kernel-independent - it must equal the esec (1.0, 0.95)
            # slice's fcomp = 0 column EXACTLY
            esp = f'data/stage7j_cube_{SAMPLE}_esec_{seed}_{law}.npy'
            esv = f'data/stage7j_cubevt_{SAMPLE}_esec_{seed}_{law}.npy'
            es0 = np.load(esp)[:, :, :, 1, 2][:, :, :, 0:1]
            d0 = float(np.nanmax(np.abs(cube[:, :, :, 0:1] - es0)))
            dv = (float(np.nanmax(np.abs(
                cubevt[:, :, :, 0:1]
                - np.load(esv)[:, :, :, 1, 2][:, :, :, 0:1])))
                if os.path.exists(esv) else 0.0)
            P(f"G8Lb-1 {SAMPLE} seed {seed} {law}: max|lker(fcomp=0)-"
              f"esec| = {d0:.2e} / vt {dv:.2e} -> "
              f"{'PASS' if max(d0, dv) <= 1e-9 else 'FAIL'}")
            assert max(d0, dv) <= 1e-9, f'G8Lb-1 FAILED {law} seed {seed}'
        if PHW and WSAT:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED under WSAT "
              f"(G8J-0 substitutes at the saturation-off slice)")
            # G8J-0 (8J pre-reg 2cec321, abort-grade): the w0=1e9 slice
            # must equal the esec cube's (ein=1.0, erf=0.95) slice
            # EXACTLY (identity node = the verbatim legacy arrays)
            esp = f'data/stage7j_cube_{SAMPLE}_esec_{seed}_{law}.npy'
            esv = f'data/stage7j_cubevt_{SAMPLE}_esec_{seed}_{law}.npy'
            es = np.load(esp)[:, :, :, 1, 2]
            d0 = float(np.nanmax(np.abs(
                cube[:, :, :, :, :, :, :, :, 4, :] - es)))
            dv = (float(np.nanmax(np.abs(
                cubevt[:, :, :, :, :, :, :, :, 4, :]
                - np.load(esv)[:, :, :, 1, 2])))
                if os.path.exists(esv) else 0.0)
            P(f"G8J-0 {SAMPLE} seed {seed} {law}: max|wsat(off)-esec"
              f"(1.0,0.95)| = {d0:.2e} / vt {dv:.2e} -> "
              f"{'PASS' if max(d0, dv) <= 1e-9 else 'FAIL'}")
            assert max(d0, dv) <= 1e-9, f'G8J-0 FAILED {law} seed {seed}'
        if PHW and WSRV:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED under WSRV "
              f"(G8I-0 substitutes at the survival-off slice)")
            # G8I-0 (8I-a pre-reg 59a55cf, abort-grade): the wcut=1e9
            # slice must equal the esec cube's (ein=1.0, erf=0.95)
            # slice EXACTLY (the pinned-sector survival-off model IS
            # that slice)
            esp = f'data/stage7j_cube_{SAMPLE}_esec_{seed}_{law}.npy'
            esv = f'data/stage7j_cubevt_{SAMPLE}_esec_{seed}_{law}.npy'
            es = np.load(esp)[:, :, :, 1, 2]
            d0 = float(np.nanmax(np.abs(
                cube[:, :, :, :, :, :, :, :, 4, :] - es)))
            dv = (float(np.nanmax(np.abs(
                cubevt[:, :, :, :, :, :, :, :, 4, :]
                - np.load(esv)[:, :, :, 1, 2])))
                if os.path.exists(esv) else 0.0)
            P(f"G8I-0 {SAMPLE} seed {seed} {law}: max|wsrv(off)-esec"
              f"(1.0,0.95)| = {d0:.2e} / vt {dv:.2e} -> "
              f"{'PASS' if max(d0, dv) <= 1e-9 else 'FAIL'}")
            assert max(d0, dv) <= 1e-9, f'G8I-0 FAILED {law} seed {seed}'
        if PHW and ESEC:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED under ESEC "
              f"(G8G-0 substitutes at the identity cell)")
            # G8G-0 (8G pre-reg fd33fe0, abort-grade): the (ein=1.0,
            # erf=0.90) slice — recomputed through the restructured
            # loop — must equal the operative photow3 cube EXACTLY
            p3p = f'data/stage7j_cube_{SAMPLE}_photow3_{seed}_{law}.npy'
            v3p = f'data/stage7j_cubevt_{SAMPLE}_photow3_{seed}_{law}.npy'
            d0 = float(np.nanmax(np.abs(
                cube[:, :, :, 1, 1] - np.load(p3p))))
            dv = (float(np.nanmax(np.abs(
                cubevt[:, :, :, 1, 1] - np.load(v3p))))
                if os.path.exists(v3p) else 0.0)
            P(f"G8G-0 {SAMPLE} seed {seed} {law}: max|esec(id)-photow3|"
              f" = {d0:.2e} / vt {dv:.2e} -> "
              f"{'PASS' if max(d0, dv) <= 1e-9 else 'FAIL'}")
            assert max(d0, dv) <= 1e-9, f'G8G-0 FAILED {law} seed {seed}'
        if PHW and not LKER and not t3_lg:
            P(f"GB0w/GB0e {SAMPLE} seed {seed} {law}: SKIPPED in "
              f"T3MODE=two off the identity point (disclosed)")
        if PHW and not QLAW and not ESEC and not WSRV and not WSAT \
                and not LKER and t3_lg:
            # GB0w: the sq=0 slice must reproduce the cached photo cube
            # (fpm axis sliced to the photo grid length under FPME)
            php = f'data/stage7j_cube_{SAMPLE}_photo_{seed}_{law}.npy'
            if os.path.exists(php):
                pc = np.load(php)
                nf = pc.shape[6]
                dmax = float(np.nanmax(np.abs(
                    cube9[:, :, :, :, :, :, :nf, :, 0] - pc)))
                P(f"GB0w {SAMPLE} seed {seed} {law}: max|photow(sq=0)-"
                  f"photo| = {dmax:.2e} -> "
                  f"{'PASS' if dmax <= 1e-3 else 'FAIL'}")
                if dmax > 1e-3:
                    P(f"ABORT {SAMPLE} seed {seed} {law}: GB0w failed")
                    continue
            else:
                P(f"GB0w {SAMPLE} seed {seed} {law}: photo cube absent - "
                  f"SKIPPED (disclosed)")
            if FPME:
                # GB0e (E-arm identity, pre-reg f6916e0): the <=2.4
                # slice must reproduce the OPERATIVE photow cube
                pwp = f'data/stage7j_cube_{SAMPLE}_photow_{seed}_{law}.npy'
                if os.path.exists(pwp):
                    pw = np.load(pwp)
                    nf = pw.shape[6]
                    dmax = float(np.nanmax(np.abs(
                        cube9[:, :, :, :, :, :, :nf] - pw)))
                    P(f"GB0e {SAMPLE} seed {seed} {law}: max|photow3"
                      f"(fpm<=2.4)-photow| = {dmax:.2e} -> "
                      f"{'PASS' if dmax <= 1e-3 else 'FAIL'}")
                    if dmax > 1e-3:
                        P(f"ABORT {SAMPLE} seed {seed} {law}: GB0e failed")
                        continue
                else:
                    P(f"GB0e {SAMPLE} seed {seed} {law}: operative photow "
                      f"cube absent - SKIPPED (disclosed)")
        if AMP == 'photo':
            # GB0p: cross-mode regression at fcomp = 0 (companions off
            # => the two amplitude laws are the same model)
            rawp = f'data/stage7j_cube_{SAMPLE}_{seed}_{law}.npy'
            if os.path.exists(rawp):
                rw = np.load(rawp)
                if rw.ndim == 7:
                    rw = rw[..., None]
                np_ = rw.shape[6]      # raw fpm axis length (3)
                dmax = float(np.nanmax(np.abs(
                    cube[:, :, :, 0:1, :, :, :np_, 0:1]
                    - rw[:, :, :, 0:1, :, :, :, 0:1])))
                P(f"GB0p {SAMPLE} seed {seed} {law}: max|photo-raw| at "
                  f"fcomp=0 = {dmax:.2e} -> "
                  f"{'PASS' if dmax <= 1e-3 else 'FAIL'}")
                if dmax > 1e-3:
                    P(f"ABORT {SAMPLE} seed {seed} {law}: GB0p failed")
                    continue
            else:
                P(f"GB0p {SAMPLE} seed {seed} {law}: raw cube absent - "
                  f"SKIPPED (disclosed)")
        if SAMPLE not in POWS and AMP == 'raw':
            # GB0: legacy sub-cube (wr<=0.3, fcomp<=0.1, fpm=1.5)
            sub = cb[:, :, :3, :2, :, :, 1:2, 0:1]
            _, ah_sub, _ = profile_of(sub)
            prof_sub = np.nanmax(sub, axis=(1,2,3,4,5,6,7))
            dn_sub = float(np.nanmax(prof_sub) - prof_sub[0])
            ra, rd = REF[(law, seed)]
            gb0 = (abs(ah_sub-ra) <= 0.02) and (abs(dn_sub-rd) <= 2.0)
            P(f"GB0 {SAMPLE} seed {seed} {law}: sub-cube a_hat={ah_sub:.2f} "
              f"(ref {ra:.2f}), dN={dn_sub:+.1f} (ref {rd:+.1f}) -> "
              f"{'PASS' if gb0 else 'FAIL'}")
            if not gb0:
                P(f"ABORT {SAMPLE} seed {seed} {law}: GB0 failed")
                continue
        if T3ROT:
            # stage 4QE: the row of the switch-off cube, in the format of
            # the PROF row (the name differs so that the resume key never
            # reads it); then the corrected cubes come back
            prof_o, ahat_o, imax_o = profile_of(cb)
            best_o = np.unravel_index(np.nanargmax(cb), cb.shape)
            P(f"PROFOFF {SAMPLE} seed {seed} {law}: a_hat={ahat_o:.2f} "
              f"(interior={0<imax_o<len(A_GRID)-1}), "
              f"dN={float(np.nanmax(prof_o)-prof_o[0]):+.1f}, "
              f"wr={WR_GRID[best_o[2]]}, fcomp={FCOMP_GRID[best_o[3]]}, "
              f"fpm={FPM_GRID[best_o[6]]}, sq={SQ_GRID[best_o[8]]}")
            cube, cubevt = cube_on, cubevt_on
            cb = cube + pe
            cube9 = cube[..., 0] if WSHAPE else cube
        # PROF: full freedom, no prior
        prof, ahat, imax = profile_of(cb)
        best = np.unravel_index(np.nanargmax(cb), cb.shape)
        off = 2 if ESEC else 0      # 8G: two axes inserted after wr
        if WSRV or WSAT:            # 8I-a/8J: wx axis between kw and sq
            sqtxt = (f", {'wcut' if WSRV else 'w0'}={WCUT_GRID[best[8]]}, "
                     f"sq={SQ_GRID[best[9]]}")
        else:
            sqtxt = f", sq={SQ_GRID[best[8+off]]}" if PHW else ""
        if WSHAPE:
            sqtxt += f", ws={WS_GRID[best[9]]}"
        if ESEC:
            sqtxt += (f", ein={EIN_GRID[best[3]]}, "
                      f"erf={ERF_GRID[best[4]]}")
        P(f"PROF {SAMPLE} seed {seed} {law}: a_hat={ahat:.2f} "
          f"(interior={0<imax<len(A_GRID)-1}), "
          f"dN={float(np.nanmax(prof)-prof[0]):+.1f}, "
          f"wr={WR_GRID[best[2]]}, fcomp={FCOMP_GRID[best[3+off]]}, "
          f"fpm={FPM_GRID[best[6+off]]}" + sqtxt)
        if PHW:
            # amendment 7(d): anchor reads live in the pre-registered
            # readers; no MARG/verdict from the batch in photow mode
            continue
        # MARG: discrete-cell marginal with the completeness prior
        cbp = cb + LNPI[None, None, None, :, None, None, None, None]
        m0 = np.nanmax(cbp)
        with np.errstate(over='ignore'):
            ex = np.exp(np.nan_to_num(cbp - m0, nan=-np.inf))
        lm = np.log(np.maximum(ex.sum(axis=(1,2,3,4,5,6,7)), 1e-300)) + m0
        ima = int(np.argmax(lm))
        am = A_GRID[ima]
        if 0 < ima < len(A_GRID)-1:
            x = A_GRID[ima-1:ima+2]; y = lm[ima-1:ima+2]
            c2_, c1_, _ = np.polyfit(x, y, 2)
            if c2_ < 0: am = -c1_/(2*c2_)
        dnm = float(lm.max() - lm[0])
        # wr posterior mass beyond the Hwang band
        wmass = ex.sum(axis=(0,1,3,4,5,6,7))
        whi = float(wmass[3:].sum()/wmass.sum())
        kmass = ex.sum(axis=(0,1,2,3,4,5,6))
        kpost = np.round(kmass/max(kmass.sum(), 1e-300), 2).tolist()
        P(f"MARG {SAMPLE} seed {seed} {law}: a_marg={am:.2f}, "
          f"dN_marg={dnm:+.1f}, P(wr>=0.4)={whi:.2f}, P(kw)={kpost}")
        # ridge + stress diagnostics (pre-verdict additions)
        mw = ex.sum(axis=(0,1,4,5,6,7))
        ww = mw/np.maximum(mw.sum(), 1e-300)
        wrv = WR_GRID[:, None]*np.ones_like(ww)
        fcv = FCOMP_GRID[None, :]*np.ones_like(ww)
        mwr = float((ww*wrv).sum()); mfc = float((ww*fcv).sum())
        cov = float((ww*(wrv-mwr)*(fcv-mfc)).sum())
        sd = np.sqrt(max(float((ww*(wrv-mwr)**2).sum()), 1e-24)
                     * max(float((ww*(fcv-mfc)**2).sum()), 1e-24))
        rho = cov/max(sd, 1e-12)
        st = {}
        for fv in (0.5, 0.7):
            fi_ = int(np.argmin(np.abs(FCOMP_GRID-fv)))
            _, a_c, _ = profile_of(cb[:, :, :, fi_:fi_+1])
            st[fv] = a_c
        P(f"RIDGE {SAMPLE} seed {seed} {law}: corr(wr,fcomp)={rho:+.2f}; "
          f"stress a_prof(fcomp=0.5)={st[0.5]:.2f}, (0.7)={st[0.7]:.2f}")
    P(f"  seed {seed} done ({(time.time()-t0)/60:.1f} min)")

def _t3_cfg(tobs, dt, rho, fsel, scale):
    # T3 gates: switch the two-epoch configuration in-process
    global NOISE_O
    T3.update(two=True, tobs=tobs, dt=dt, rho=rho, fsel=fsel)
    NOISE_O = [scale*q for q in noise_pool]
    T3['rho_one'] = _t3_rho_one()

def _t3_apart(p, o):
    # T3 gates: the wide-orbit sky velocities computed APART from the
    # fitter functions (the legacy geometry lines, re-typed here)
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    return np.sum(vsky*b1,axis=1), np.sum(vsky*b2,axis=1), smag

def _t3_legacy_keep(p, o, bi, fi, ki, pi):
    # T3 gates: the LEGACY keep mask of one cell, re-typed from the
    # legacy lnL_point (one vector, kernel at 2.83 yr, sigma_S)
    vpar, vper, smag = _t3_apart(p, o)
    s_kau = smag/1e3
    b = SBINS[bi]
    idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
    sg0 = noise_pool[bi][p['pick'][bi][idx] % len(noise_pool[bi])]/4.74047
    cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
    mh_tot = np.zeros(len(idx))
    for k in (1, 2):
        c = p['comp'][k]
        act = c['uc'][idx] < FCOMP_GRID[fi]
        mh_tot += act*c['mh'][idx]
        cvp += act*c['w'][idx]*c['wd'][idx,0]
        cvq += act*c['w'][idx]*c['wd'][idx,1]
    boost = np.sqrt(1+mh_tot/p['M_s'][idx])
    vp_n = (vpar[idx] + KW_GRID[ki]*cvp)*boost \
        + p['gn1'][idx]*sg0*FPM_GRID[pi]
    vq_n = (vper[idx] + KW_GRID[ki]*cvq)*boost \
        + p['gn2'][idx]*sg0*FPM_GRID[pi]
    vmag = np.hypot(vp_n, vq_n)
    keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(s_kau[idx])
                            + CS_CEIL*sg0*4.74047)
    return keep, idx, vpar, vper, smag

def _t3_gates():
    # T3 gates A3-A8 and A10 (SPEC_A s.3), one population, fixed cells,
    # exits before the cube loop. Pass marks are the spec's, verbatim.
    import hashlib
    seed = int(os.environ.get('T3GATES_SEED', '31'))
    GF = 'data/dr4_t3_gates_A.txt'
    lines = []
    def rep(s):
        print(s, flush=True); lines.append(s)
    def hsh(a):
        return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
    t0 = time.time()
    rep(f"DR4 Test 3, code block A gates (SPEC_A s.3), written "
        f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC by "
        f"calcs/stage7j_marginal.py T3GATES=1, sample {SAMPLE}{TAG}, "
        f"seed {seed}; SEL_LEGACY={os.environ.get('SEL_LEGACY', '')!r} "
        f"ADAPT={os.environ.get('ADAPT', '1')!r} LKER={LKER} "
        f"LKERF={LKERF!r}; V0_CEIL={V0_CEIL}, CS_CEIL={CS_CEIL}")
    eta, wr = 1.3, 0.2
    ein, erf = float(EIN_GRID[0]), float(ERF_GRID[0])
    # ---- A7: main-stream arrays, 'two' (DT=1.32, rho=0.5) vs legacy
    T3['two'] = False
    pL = build_pop(seed)
    _t3_cfg(5.28, 1.32, 0.5, 'tied', 1.0)
    pT = build_pop(seed)
    keys = ['a_s', 'u_e', 'psi0', 'f_ip', 'M_s', 'uph', 'ef', 'e2', 'los',
            'u_mix', 'gn1', 'gn2', 'gs', 'ut']
    hl, ht = [], []
    for k_ in keys:
        hl.append(hsh(pL[k_])); ht.append(hsh(pT[k_]))
    for j_ in range(len(SBINS)):
        hl.append(hsh(pL['pick'][j_])); ht.append(hsh(pT['pick'][j_]))
    for k in (1, 2):
        for f_ in ('w', 'wd', 'uc', 'mh'):
            hl.append(hsh(pL['comp'][k][f_])); ht.append(hsh(pT['comp'][k][f_]))
    a7 = (hl == ht) and ('h1' in pT) and ('wdO' in pT['comp'][1]) \
        and not np.array_equal(pT['comp'][1]['wdO'], pT['comp'][1]['wd'])
    rep(f"A7 main-stream arrays ({len(hl)} arrays: {', '.join(keys)}, "
        f"pick x{len(SBINS)}, comp w/wd/uc/mh x2), 'two' at T_OBS=5.28 "
        f"DT=1.32 rho=0.5 vs legacy, seed {seed}: identical hashes "
        f"{sum(a == b for a, b in zip(hl, ht))}/{len(hl)}; combined "
        f"{hashlib.sha256(''.join(hl).encode()).hexdigest()[:16]} vs "
        f"{hashlib.sha256(''.join(ht).encode()).hexdigest()[:16]}; new "
        f"draws present (h1/h2, wd_O != wd) -> {'PASS' if a7 else 'FAIL'}")
    # A7b (ruling 12-06): h1/h2 come from default_rng([seed, 5]) and are
    # the same with and without the epoch shift (common random numbers)
    _t3_cfg(5.28, 0.0, 0.5, 'tied', 1.0)
    pT0 = build_pop(seed)
    a7b = (np.array_equal(pT0['h1'], pT['h1'])
           and np.array_equal(pT0['h2'], pT['h2'])
           and np.array_equal(pT['h1'], np.random.default_rng(
               [seed, 5]).normal(size=N)))
    rep(f"A7b h1/h2 at DT=0 vs DT=1.32 (rho=0.5), and h1 = first draw of "
        f"default_rng([{seed}, 5]): identical = {a7b} -> "
        f"{'PASS' if a7b else 'FAIL'}")
    del pT0
    # one wide-orbit integration (Newton, the cell eta=1.3, wr=0.2, the
    # mode's e-sector cell); the main stream is common to every config
    if ein == 1.0 and erf == 0.90:
        e_s = e_of(pL, eta, wr)
    else:
        e_s = e_of_x(pL, eta, wr, ein, erf)
    o = run(pL['a_s'], e_s, pL['psi0'], pL['f_ip'], pL['M_s'],
            pL['uph'], 8, 2500, 1)
    rep(f"   (population + Newton integration: {time.time()-t0:.0f} s; "
        f"cell eta={eta}, wr={wr}, ein={ein}, erf={erf})")
    # ---- X1 (extra, not numbered): identity preview at the gate cell
    _t3_cfg(2.83, 0.0, 1.0, 'tied', 1.0)
    pI = build_pop(seed)
    o2, v2 = lnL_point(pI, o)
    fT = forward_pp(pI, o, 0.35, 1.8, 0.10, 0.05, sq=0.2)
    T3['two'] = False
    oL, vL = lnL_point(pL, o)
    fL = forward_pp(pL, o, 0.35, 1.8, 0.10, 0.05, sq=0.2)
    x1 = max(float(np.max(np.abs(o2-oL))), float(np.max(np.abs(v2-vL))))
    x1f = max(float(np.max(np.abs(a_-b_))) for a_, b_ in zip(fT, fL))
    rep(f"X1 (extra) identity point at the gate cell: max|lnL_two-lnL_legacy|"
        f" over {o2.size} cells (both cubes) = {x1:.2e}; forward_pp max|diff|"
        f" = {x1f:.2e} -> {'PASS' if (x1 == 0.0 and x1f == 0.0) else 'FAIL'}"
        f" (bar: exactly 0)")
    # ---- A3: rho=0 at T_OBS=2.83, DT=0, scale:1; kept counts vs legacy
    _t3_cfg(2.83, 0.0, 0.0, 'tied', 1.0)
    p3 = build_pop(seed)
    c3 = [(0, 1, 0), (3, 1, 2), (5, 2, 5), (2, 0, 3)]
    dg = {'cells': {(bi, f_, k_, q_) for bi in range(len(SBINS))
                    for (f_, k_, q_) in c3}}
    _lnL_point_two(p3, o, dg)
    a3 = True; rows = []
    for (f_, k_, q_) in c3:
        nt, nl = [], []
        for bi in range(len(SBINS)):
            kl, *_ = _t3_legacy_keep(pL, o, bi, f_, k_, q_)
            kt = dg[(bi, f_, k_, q_)]['keep']
            nt.append(int(kt.sum())); nl.append(int(kl.sum()))
            a3 = a3 and np.array_equal(kt, kl)
        a3 = a3 and nt == nl
        rows.append(f"fcomp={FCOMP_GRID[f_]} kw={KW_GRID[k_]} "
                    f"fpm={FPM_GRID[q_]}: two {nt} / legacy {nl}")
    rep(f"A3 rho=0, T_OBS=2.83, DT=0, scale:1, {len(c3)} cells x "
        f"{len(SBINS)} bins, kept count per separation bin: "
        + "; ".join(rows) + f" -> {'PASS' if a3 else 'FAIL'} (masks too)")
    # ---- A4: scale:1e-6, fcomp=0, alpha=0: O histogram vs noise-free
    _t3_cfg(2.83, 0.0, 'nested', 'tied', 1e-6)
    p4 = build_pop(seed)
    c4 = [(0, 1, 0), (0, 1, 2), (0, 2, 5)]
    dg = {'cells': {(bi, f_, k_, q_) for bi in range(len(SBINS))
                    for (f_, k_, q_) in c4}}
    _lnL_point_two(p4, o, dg)
    a4 = True; ndiff = 0; ntot = 0
    for (f_, k_, q_) in c4:
        for bi in range(len(SBINS)):
            kl, idx, vpar, vper, smag = _t3_legacy_keep(pL, o, bi, f_, k_, q_)
            vc_ = 2*np.pi*np.sqrt(pL['M_s'][idx]/smag[idx])
            vm0 = np.hypot(vpar[idx], vper[idx])
            vt0 = (vm0/vc_)[kl]
            g0 = np.degrees(np.arccos(np.clip(
                np.abs(vpar[idx][kl])/np.maximum(vm0[kl], 1e-12), 0, 1)))
            h0, _, _ = np.histogram2d(np.clip(vt0, 0.021, 5.9), g0,
                                      bins=[VE, GE])
            dd = dg[(bi, f_, k_, q_)]
            h1_, _, _ = np.histogram2d(np.clip(dd['vtn'], 0.021, 5.9),
                                       dd['gmn'], bins=[VE, GE])
            ndiff += int(np.abs(h1_-h0).sum()); ntot += int(h0.sum())
            a4 = a4 and np.array_equal(h1_, h0)
    rep(f"A4 scale:1e-6, fcomp=0, alpha=0, {len(c4)} (kw, fpm) cells x "
        f"{len(SBINS)} bins: O histogram vs noise-free wide-orbit histogram "
        f"of the kept pairs (computed apart): sum|count diff| = {ndiff} over "
        f"{ntot} kept draws -> {'PASS' if a4 else 'FAIL'} (bar: equal)")
    # ---- A5: w_O/w vs L(pi T_OBS/P)/L(pi 2.83/P), T_OBS = 5.28
    def Lf(u):
        return np.where(u < 1e-2, 1.0 - u*u/10.0,
                        3.0*(np.sin(u) - u*np.cos(u))/np.maximum(u, 1e-300)**3)
    if LKER:
        _t3_cfg(5.28, 0.0, 1.0, 'tied', 1.0)
        p5 = build_pop(seed)
        rmax = 0.0; qS, qO = [], []; nneg = 0; nv = 0; dser = 0.0
        for k in (1, 2):
            c = p5['comp'][k]
            v = (c['mh'] > 0) & (c['w'] != 0)
            Pv = c['P_yr'][v]
            uS = np.pi*2.83/np.maximum(Pv, 1e-9)
            uO = np.pi*5.28/np.maximum(Pv, 1e-9)
            LS, LO = Lf(uS), Lf(uO)
            ref = LO/LS
            rat = c['wO'][v]/c['w'][v]
            rmax = max(rmax, float(np.max(np.abs(rat-ref)/np.abs(ref))))
            qS.append(LS); qO.append(LO); nneg += int((LO < 0).sum())
            nv += int(v.sum())
            sm_ = uO < 1e-2      # series guard vs a longer series
            if sm_.any():
                u_ = uO[sm_]
                lx = 1 - u_**2/10 + u_**4/280 - u_**6/15120
                dser = max(dser, float(np.max(np.abs(LO[sm_]-lx)/lx)))
        qS = np.concatenate(qS); qO = np.concatenate(qO)
        a5 = rmax <= 1e-12
        rep(f"A5 leakage rule, T_OBS=5.28, {nv} valid companions: max rel "
            f"|w_O/w - L(pi*5.28/P)/L(pi*2.83/P)| = {rmax:.2e} -> "
            f"{'PASS' if a5 else 'FAIL'} (bar 1e-12); quartiles L(2.83) "
            f"{np.round(np.percentile(qS, [25, 50, 75]), 4).tolist()}, "
            f"L(5.28) {np.round(np.percentile(qO, [25, 50, 75]), 4).tolist()}"
            f"; negative L(5.28) kept signed: {nneg}; info: the series guard"
            f" (u<1e-2) vs a 4-term series, max rel {dser:.1e}")
    else:
        # A5o (added 12-07): the older rule's analogue, the reference in
        # another arithmetic form than build_pop's; bar 1e-12 as A5
        _t3_cfg(5.28, 0.0, 1.0, 'tied', 1.0)
        p5 = build_pop(seed)
        rmax = 0.0; nv = 0; ncap = 0
        for k in (1, 2):
            c = p5['comp'][k]
            v = (c['mh'] > 0) & (c['w'] != 0)
            Pv = c['P_yr'][v]
            ref = (np.minimum(1.0, Pv/(17.8*5.28/2.83))
                   / np.minimum(1.0, Pv/17.8))
            rat = c['wO'][v]/c['w'][v]
            rmax = max(rmax, float(np.max(np.abs(rat-ref)/np.abs(ref))))
            nv += int(v.sum()); ncap += int((Pv >= 17.8*5.28/2.83).sum())
        a5 = rmax <= 1e-12
        rep(f"A5o older rule (LKER unset), T_OBS=5.28, {nv} valid companions: "
            f"max rel |w_O/w - min(1,P/(17.8*5.28/2.83))/min(1,P/17.8)| = "
            f"{rmax:.2e} -> {'PASS' if a5 else 'FAIL'} (bar 1e-12); "
            f"{ncap} of them with full transfer at 5.28 yr (P >= 33.2 yr)")
    # ---- A6: wd_O geometry at DT=1.32; DT=0 gives wd itself
    _t3_cfg(2.83, 1.32, 1.0, 'tied', 1.0)
    p6 = build_pop(seed)
    en, ed = 0.0, 0.0
    for k in (1, 2):
        c = p6['comp'][k]
        psi = 2*np.pi*1.32/c['P_yr']
        en = max(en, float(np.max(np.abs(np.linalg.norm(c['wdO'], axis=1)-1))))
        ed = max(ed, float(np.max(np.abs(np.sum(c['wdO']*c['wd'], axis=1)
                                         - np.cos(psi)))))
    _t3_cfg(2.83, 0.0, 1.0, 'tied', 1.0)
    p6b = build_pop(seed)
    same = all(p6b['comp'][k]['wdO'] is p6b['comp'][k]['wd']
               and np.array_equal(p6b['comp'][k]['wd'], pL['comp'][k]['wd'])
               for k in (1, 2))
    a6 = en <= 1e-12 and ed <= 1e-12 and same
    rep(f"A6 DT=1.32: max|norm(wd_O)-1| = {en:.2e}, max|wd_O.wd-cos(psi)| "
        f"= {ed:.2e} (bar 1e-12); DT=0: wd_O is wd (same object, equal to "
        f"legacy) = {same} -> {'PASS' if a6 else 'FAIL'}")
    # ---- A8: the loader in EDR3 mode vs the inline block, hashes
    from dr4_t3_loader import t3_load as _tl
    ta = time.time()
    LA = _tl('edr3', 'scale:1', d=d)
    LB = _tl('edr3', 'scale:1')          # fresh read from disk
    pairs = [('ok', ok), ('s_d', s_d), ('Mtot_d', Mtot_d), ('vt_d', vt_d),
             ('gam_d', gam_d), ('sig_c', sig_c), ('sig_S', sig_ok),
             ('sig_O', sig_ok)]
    pairs += [(f'data_2d[{j}]', data_2d[j]) for j in range(len(SBINS))]
    pairs += [(f'noise_pool[{j}]', noise_pool[j]) for j in range(len(SBINS))]
    pairs += [(f'noise_pool_O[{j}]', noise_pool[j]) for j in range(len(SBINS))]
    def _get(L_, n_):
        if '[' in n_:
            b_, j_ = n_[:-1].split('[')
            return L_[b_][int(j_)]
        return L_[n_]
    nok = 0
    for n_, ref in pairs:
        hr = hsh(ref)
        nok += int(hsh(_get(LA, n_)) == hr and hsh(_get(LB, n_)) == hr)
    try:
        _tl('edr3', 'table', d=d); tab_ok = False
    except NotImplementedError:
        tab_ok = True
    a8 = (nok == len(pairs)) and tab_ok
    rep(f"A8 loader t3_load('edr3') vs the inline block, sha256 of "
        f"{len(pairs)} arrays (mask, s, M, vt, gamma, sigma, sigma_S/O, 4 "
        f"data histograms, 4+4 pools), passed table and fresh disk read: "
        f"{nok}/{len(pairs)} identical; 'table' raises NotImplementedError"
        f" = {tab_ok}; mask {int(LA['ok'].sum())} pairs; quality statistic "
        f"(pair max ruwe) median {float(np.median(LA['qual'])):.4f}, sha256 "
        f"{hsh(LA['qual'])[:16]} -> {'PASS' if a8 else 'FAIL'} "
        f"({time.time()-ta:.0f} s)")
    del LA, LB
    # ---- A10: monotone sanity at one fixed cell
    c10 = (3, 1, 2)
    cfgs = [('base T_OBS=5.28 DT=1.32 rho=nested scale=1', (5.28, 1.32, 'nested', 'tied', 1.0)),
            ('scale=0.3', (5.28, 1.32, 'nested', 'tied', 0.3)),
            ('rho=0', (5.28, 1.32, 0.0, 'tied', 1.0)),
            ('rho=0.5', (5.28, 1.32, 0.5, 'tied', 1.0)),
            ('rho=1', (5.28, 1.32, 1.0, 'tied', 1.0)),
            ('T_OBS=2.83', (2.83, 1.32, 'nested', 'tied', 1.0)),
            ('DT=0', (5.28, 0.0, 'nested', 'tied', 1.0))]
    res = []
    for nm, cf in cfgs:
        _t3_cfg(*cf)
        pX = build_pop(seed)
        dg = {'cells': {(bi,) + c10 for bi in range(len(SBINS))}}
        _lnL_point_two(pX, o, dg)
        ks = [dg[(bi,) + c10]['keep'] for bi in range(len(SBINS))]
        vm = np.concatenate([dg[(bi,) + c10]['vmagO'][dg[(bi,) + c10]['keep']]
                             for bi in range(len(SBINS))])*4.74047
        vn = np.concatenate([dg[(bi,) + c10]['vtn'] for bi in range(len(SBINS))])
        res.append((nm, ks, float(vm.mean()), float(vn.mean())))
    k0 = res[0][1]
    same_k = all(all(np.array_equal(a_, b_) for a_, b_ in zip(r_[1], k0))
                 for r_ in res)
    falls = res[1][2] < res[0][2]
    a10 = same_k and falls
    rep(f"A10 fixed cell fcomp={FCOMP_GRID[c10[0]]} kw={KW_GRID[c10[1]]} "
        f"fpm={FPM_GRID[c10[2]]}, alpha=0: kept per bin "
        f"{[int(k_.sum()) for k_ in k0]} of "
        f"{[int(k_.size) for k_ in k0]}; mean observed speed of kept pairs "
        f"[km/s] / mean v~: " + "; ".join(f"{r_[0]}: {r_[2]:.5f} / "
                                          f"{r_[3]:.5f}" for r_ in res)
        + f"; falls 1 -> 0.3: {falls}; kept masks identical across all "
        f"{len(res)} configs: {same_k} -> {'PASS' if a10 else 'FAIL'}")
    rep(f"   (gates A3-A8, A10 + X1: {time.time()-t0:.0f} s)")
    with open(GF, 'a') as f:      # appended: earlier gate lines are kept
        f.write("\n".join(lines) + "\n")

def _t3_sens():
    # T3SENS=1 (main-loop request 12-06): which model options must be
    # carried as alternatives. Base F0 = the env configuration; each
    # alternative differs from F0 in one thing; reference steps R1-R3
    # calibrate the scale. D = sum_bins n_bin * sum p_F0 ln(p_F0/p_X),
    # p = the final mixture probabilities of the likelihood. Common
    # random numbers: same seeds, populations rebuilt per configuration.
    SF = 'data/dr4_t3_sens.txt'
    lines = []
    def rep(s):
        print(s, flush=True); lines.append(s)
    t0 = time.time()
    sc0 = float(T3['sigo'].split(':', 1)[1])
    F0 = (T3['tobs'], T3['dt'], T3['rho'], T3['fsel'], sc0)
    def alt(**kw_):
        c_ = dict(zip(('tobs', 'dt', 'rho', 'fsel', 'scale'), F0))
        c_.update(kw_)
        return (c_['tobs'], c_['dt'], c_['rho'], c_['fsel'], c_['scale'])
    CF = {'F0': F0, 'F1 rho=0': alt(rho=0.0), 'F2 fsel=tied':
          alt(fsel='tied'), 'F3 DT=0': alt(dt=0.0), 'F4 rho=1':
          alt(rho=1.0), 'F5 fsel=2.4': alt(fsel=2.4), 'F6 fsel=3.0':
          alt(fsel=3.0), 'F7 fsel=1.8': alt(fsel=1.8),
          'F8 fsel=4.2': alt(fsel=4.2)}
    # f_pm = 6.0 lies beyond the fitter grid (max 3.0): this entry (which
    # exits before any cube) appends the node in-process
    global FPM_GRID
    FPM_GRID = np.append(FPM_GRID, 6.0)
    law = 'simple'
    ki = int(np.argmin(np.abs(KW_GRID-1.0))); si = int(np.argmin(
        np.abs(SQ_GRID-0.1)))
    FCS = [0.10, 0.20, 0.35]; FPS = [1.2, 1.8, 3.0, 6.0]
    fis = [int(np.argmin(np.abs(FCOMP_GRID-x))) for x in FCS]
    pis = [int(np.argmin(np.abs(FPM_GRID-x))) for x in FPS]
    assert np.allclose(FCOMP_GRID[fis], FCS) and np.allclose(
        FPM_GRID[pis], FPS) and KW_GRID[ki] == 1.0 and SQ_GRID[si] == 0.1
    nbin = np.array([data_2d[bi].sum() for bi in range(len(SBINS))])
    rep(f"DR4 Test 3 sensitivity (T3SENS=1), "
        f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC, "
        f"calcs/stage7j_marginal.py, tag {TAG}; LKER={LKER} LKERF={LKERF!r}"
        f" SEL_LEGACY={os.environ.get('SEL_LEGACY', '')!r} ADAPT="
        f"{os.environ.get('ADAPT', '1')!r}; family {law}; kw={KW_GRID[ki]}, "
        f"sq={SQ_GRID[si]}, fc0={FC0_GRID[0]}, ffly={FFLY_GRID[0]}; "
        f"e-sector cell ein={EIN_GRID[0]} erf={ERF_GRID[0]}; n_bin = "
        f"{nbin.astype(int).tolist()}")
    rep("F0 = (T_OBS, DT, rho, fsel, sigma_O scale) = " + str(F0) + "; "
        + "; ".join(f"{k}: {v}" for k, v in CF.items() if k != 'F0'))
    rep("D in lnL units (expected, real sample size), per bin [b0..b3] and"
        " total; keep = kept model fraction (all bins) at the cell; R1 = "
        "alpha 0->0.1 (alpha=0 cells), R2 = alpha 0.5->0.6 (alpha=0.5 "
        "cells), R3 = fcomp 0.20->0.35 (fcomp=0.20 cells), all at F0")
    # the fcomp prior of the MAP procedure: stage9i_finealpha.py L157-169
    # verbatim (the landed host prior through the conversion band)
    pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
    fg, lp9 = pz['fh_grid'], pz['lnpi_host']
    sup = lp9 > -1e8
    gband = pz['conv_band']/0.30
    GS = np.linspace(float(gband[0]), float(gband[1]), 25)
    fhmin, fhmax = fg[sup].min(), fg[sup].max()
    LNPI9 = np.full(len(FCOMP_GRID), -1e9)
    for gi in GS:
        fh_eq = FCOMP_GRID/gi
        m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
        cand = np.full(len(FCOMP_GRID), -1e9)
        cand[m] = np.interp(fh_eq[m], fg, lp9)
        LNPI9 = np.maximum(LNPI9, cand)
    summ = {}
    for seed in (31, 101):
        ref = np.load(f'data/stage7j_cube_full_lker_{seed}_{law}.npy')
        pri = (prior_eta.reshape((1, 2) + (1,)*7)
               + LNPI9.reshape((1, 1, 1, 6, 1, 1, 1, 1, 1)))
        bx = np.unravel_index(np.nanargmax(ref + pri), ref.shape)
        eta, wr = float(E_GRID[bx[1]]), float(WR_GRID[bx[2]])
        sh = [ln for ln in open('data/stage8lb_read.txt').read().splitlines()
              if ln.startswith(f'[{law} {seed}] MAP cell')][0]
        assert f'alpha={A_GRID[bx[0]]}' in sh and f'wr={wr}' in sh, (bx, sh)
        _t3_cfg(*F0)
        pb = build_pop(seed)
        ein, erf = float(EIN_GRID[0]), float(ERF_GRID[0])
        e_s = (e_of(pb, eta, wr) if (ein == 1.0 and erf == 0.90)
               else e_of_x(pb, eta, wr, ein, erf))
        oo = {}
        for al in (0.0, 0.1, 0.5, 0.6):
            if al == 0.0:
                oo[al] = run(pb['a_s'], e_s, pb['psi0'], pb['f_ip'],
                             pb['M_s'], pb['uph'], 8, 2500, 1)
            else:
                tab_a = 1.0 + al*(TAB_S-1.0)
                vp = vp_c(pb, e_s, tab_a)
                oo[al] = run(pb['a_s'], e_s, pb['psi0'], pb['f_ip'],
                             pb['M_s'], pb['uph'], 8, 2500, 5, a0=A0_CAN,
                             tab=tab_a, lny0=LNY0, dlny=DLNY, vp=vp)
        rep(f"--- seed {seed}: (eta, w_rad) = ({eta}, {wr}) = MAP of "
            f"data/stage7j_cube_full_lker_{seed}_{law}.npy with the eta and "
            f"fcomp priors (the stage9i procedure; wr and alpha asserted "
            f"against data/stage8lb_read.txt); integrations {time.time()-t0:.0f} s")
        LP, KP = {}, {}
        jobs = [(c_, al) for c_ in CF for al in (0.0, 0.5)] \
            + [('F0', 0.1), ('F0', 0.6)]
        for c_, al in jobs:
            _t3_cfg(*CF[c_])
            pX = build_pop(seed)
            dg = {'cells': {(bi, f_, ki, q_) for bi in range(len(SBINS))
                            for f_ in fis for q_ in pis}}
            _lnL_point_two(pX, oo[al], dg)
            lp = T3_LAST['lpp']
            LP[(c_, al)] = {(f_, q_): lp[f_, 0, 0, q_, ki, 0, si, 0]
                            for f_ in fis for q_ in pis}
            KP[(c_, al)] = {(f_, q_): (sum(int(dg[(bi, f_, ki, q_)]['keep']
                                               .sum()) for bi in range(4))
                                       / sum(dg[(bi, f_, ki, q_)]['keep'].size
                                             for bi in range(4)))
                            for f_ in fis for q_ in pis}
            del dg
        def Dv(a, b):
            # a, b: (4, NV, NG) log-probabilities; returns per-bin, total
            pa = np.exp(a)
            db = nbin*np.sum(pa*(a-b), axis=(1, 2))
            return db, float(db.sum())
        for al in (0.0, 0.5):
            for f_ in fis:
                for q_ in pis:
                    b0 = LP[('F0', al)][(f_, q_)]
                    parts = [f"keep F0 {KP[('F0', al)][(f_, q_)]:.5f}"]
                    X = [(c_, LP[(c_, al)][(f_, q_)], KP[(c_, al)][(f_, q_)])
                         for c_ in CF if c_ != 'F0']
                    if al == 0.0:
                        X.append(('R1 a0->0.1', LP[('F0', 0.1)][(f_, q_)],
                                  KP[('F0', 0.1)][(f_, q_)]))
                    else:
                        X.append(('R2 a0.5->0.6', LP[('F0', 0.6)][(f_, q_)],
                                  KP[('F0', 0.6)][(f_, q_)]))
                    if abs(FCOMP_GRID[f_]-0.20) < 1e-12:
                        f35 = fis[2]
                        X.append(('R3 fc0.20->0.35', LP[('F0', al)][(f35, q_)],
                                  KP[('F0', al)][(f35, q_)]))
                    for nm, lx, kx in X:
                        db, tot = Dv(b0, lx)
                        key = nm.split()[0]
                        summ.setdefault((seed, key), []).append(tot)
                        parts.append(f"{nm}: D={np.round(db, 3).tolist()} "
                                     f"tot={tot:.3f} keep={kx:.5f}")
                    rep(f"[{seed}] alpha={al} fcomp={FCOMP_GRID[f_]} "
                        f"fpm={FPM_GRID[q_]} | " + " | ".join(parts))
        rep(f"--- seed {seed} done ({time.time()-t0:.0f} s)")
    keys = ['F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'F7', 'F8', 'R1', 'R2',
            'R3']
    rep("SUMMARY max over cells of total D (lnL units): " + "; ".join(
        f"{k}: " + " / ".join(f"{max(summ[(s, k)]):.3f}" for s in (31, 101))
        + " (seed 31 / 101)" for k in keys))
    with open(SF, 'w') as f:
        f.write("\n".join(lines) + "\n")

if T3['two'] and os.environ.get('T3SENS') == '1':
    _t3_sens()
    sys.exit(0)

if T3['two'] and os.environ.get('T3GATES') == '1':
    _t3_gates()
    sys.exit(0)

for seed in SEEDS_REQ:
    have = have_rows()
    if ('simple', seed) in have and ('BE', seed) in have:
        continue
    run_seed(seed)

# --- verdict on whatever seeds now exist (raw/photo modes only) -----------
have = have_rows()
seeds = sorted({s for (_, s) in have})
if AMP != 'photow' and seeds \
        and all(('simple', s) in have and ('BE', s) in have for s in seeds):
    am_ = {law: np.mean([have[(law, s)][0] for s in seeds])
           for law in ('simple', 'BE')}
    dn_ = {law: np.mean([have[(law, s)][1] for s in seeds])
           for law in ('simple', 'BE')}
    amin, dmin = min(am_.values()), min(dn_.values())
    if SAMPLE == 'strictpow':
        v = ('POWER-OK' if (amin >= 0.9 and max(am_.values()) <= 1.5
                            and dmin >= 25) else
             'POWER-FAIL (the strict-companion quadrant carries no weight)')
    elif SAMPLE == 'fullpow':
        # amendment 6: per-arm bar on the truth-matched (simple) row only
        v = ('ARM-VALIDATED (simple-full)' if
             (0.9 <= am_['simple'] <= 1.5 and dn_['simple'] >= 25) else
             'ARM-FAIL (simple-full null UNVALIDATED)')
        v += f" [BE cross-family diagnostic: {am_['BE']:.2f}/{dn_['BE']:+.1f}]"
    elif SAMPLE in ('fullpowbe', 'strictpowbe'):
        arm = 'BE-full' if SAMPLE == 'fullpowbe' else 'BE-strict'
        v = (f'ARM-VALIDATED ({arm})' if
             (0.85 <= am_['BE'] <= 1.45 and dn_['BE'] >= 20) else
             f'ARM-FAIL ({arm} null UNVALIDATED)')
        v += (f" [simple cross-family diagnostic: "
              f"{am_['simple']:.2f}/{dn_['simple']:+.1f}]")
    elif SAMPLE == 'full':
        v = ('ANCHOR-CONFIRMED' if (amin >= 0.9 and dmin >= 30) else
             'COMPANION-WIN' if (amin <= 0.7 or dmin <= 15) else 'AMBIGUOUS')
    else:
        v = ('RESOLVED-INSTRUMENTAL' if (amin >= 0.9 and dmin >= 25) else
             'COMPANION-CONFIRMED' if max(am_.values()) <= 0.7 else 'MIDDLE')
    lines = [f"", f"7J {SAMPLE} [{AMP}] verdict ({len(seeds)} seeds): "
             f"simple a_marg={am_['simple']:.2f} dN={dn_['simple']:+.1f}; "
             f"BE a_marg={am_['BE']:.2f} dN={dn_['BE']:+.1f}  ==> {v}"]
    print("\n".join(lines))
    with open('data/stage7j_verdict.txt', 'a') as f:
        f.write("\n".join(lines)+"\n")
print(f"\nSTAGE 7J-B {SAMPLE} pass complete")
