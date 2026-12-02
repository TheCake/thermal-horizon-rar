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
    assert SAMPLE == 'full', 'the kernel round runs on the sky'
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
    # amendment 7: the per-system width-channel draw — appended LAST so
    # every earlier draw (and therefore every legacy cube) is unchanged
    p['gs'] = rng.normal(size=N)
    # 7J-z6: the tail-membership draw — appended after gs, same rule
    p['ut'] = rng.random(N)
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

def lnL_point(p, o):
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

def forward_pp(p, o, fcm, fpm, fc, ff, sq=0.0, flr=0.0, ftl=0.0):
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

def run_seed(seed):
    t0 = time.time()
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
    for li, (law, TAB) in enumerate(law_list):
        cpath = f'data/stage7j_cube_{SAMPLE}{TAG}_{seed}_{law}.npy'
        vpath = f'data/stage7j_cubevt_{SAMPLE}{TAG}_{seed}_{law}.npy'
        cubevt = None
        if os.path.exists(cpath) and (not PHW or os.path.exists(vpath)):
            cube = np.load(cpath)
            if cube.ndim == 7:      # legacy raw cube without the K axis
                cube = cube[..., None]
            if PHW:
                cubevt = np.load(vpath)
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
                            continue
                        if ein == 1.0 and erf == 0.90:
                            e_s = e_of(p, eta, wr)
                        else:
                            e_s = e_of_x(p, eta, wr, ein, erf)
                        vp = vp_c(p, e_s, tab_a) if al > 0 else None
                        mode = 5 if al > 0 else 1
                        kw = dict(a0=A0_CAN, tab=tab_a, lny0=LNY0, dlny=DLNY,
                                  vp=vp) if al > 0 else {}
                        o = run(p['a_s'], e_s, p['psi0'], p['f_ip'], p['M_s'],
                                p['uph'], 8, 2500, mode, **kw)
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
            np.save(cpath, cube)
            if PHW:
                np.save(vpath, cubevt)
        # Newton cache trick above only fills BE from simple within one
        # process run; cube files are per-law so reruns are consistent.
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
        if PHW and LKER and LKERF:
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
        if PHW and LKER and not LKERF:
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
        if PHW and not QLAW and not ESEC and not WSRV and not WSAT \
                and not LKER:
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
