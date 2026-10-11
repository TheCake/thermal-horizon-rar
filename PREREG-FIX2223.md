# PREREG-FIX2223 — corrections #22 (selection ceiling) + #23 (integrator)

Registered 2026-10-09, author's go on the Grok round-10 findings, both
independently confirmed in calcs/reviewgrok_battery3.py (commit 2ee9eb8).
This file is committed BEFORE any fix code is written. Bars and claim
maps below are binding; amendments follow the standing pre-quote rule.
Grok's own refit numbers (audit12_report.md) are NOT adopted anywhere;
the rebuild below produces the operative numbers.

## FIX-22: the model-side selection ceiling

Defect: every operative binary stage keeps model pairs under
  v <= 2.978/sqrt(s_kAU) + 2.8284*sigma_pool   [escape form, 5 Msun]
while the EBRH21 catalog was constructed with the circular form
(published 0.44 mas/yr; measured construction edge over 1.82M rows =
2.106 km/s kAU^0.5 = v_circ(5 Msun) with zero occupancy beyond it;
battery3 PART B). The model window overhangs the real selection by
~41% in the first term and sqrt(2) in the sigma term.

Fix (module constants, env-switchable for the identity gate only):
  V0_CEIL = 2.106 km/s kAU^0.5   (the measured construction edge,
            = exact v_circ of 5 Msun at 1 kAU; brackets the published
            rounded 0.44 = 2.0858 within +1.0%)
  CS_CEIL = 1.4142               (2*sigma_projected, with
            sigma_projected = sigma_pool/sqrt(2) under per-star
            isotropy; replaces 2.8284 = 2*sqrt(2)*sigma_pool)
  SEL_LEGACY=1 env restores (2.978, 2.8284) -- identity gate only.
The cut continues to apply to the NOISED model velocity with the
FORMAL pool sigma in the ceiling (never fpm-inflated), mirroring the
construction, exactly as the legacy code did.

Edit sites, wave 1 (the rebuild set): stage7j_marginal.py,
stage9i_finealpha.py, stage9j_stdext.py, stage7kb_census.py,
stage7ka_median.py, stage8m_jointcensus.py, stage7jz6_widthshape.py,
paper1_figures.py. Wave 2 (spot-check reruns only, edited when their
rerun is prepared): stage9l_nullinj.py, stage9lb/9lc, stage7jz8.
All other stages carrying the legacy constant are ARCHIVE-FROZEN
byte-for-byte (their outputs are superseded, not regenerated).
PAPER.md:249 ("El-Badry's 5-Msun cut at ~3.0") is frozen-record: it
gets erratum E5 in the ERRATA block at the paper pass, body untouched.

## FIX-23: the orbit integrator

Defect: stage2b_population.py fixed-step RK4 (dt = P/spo, operative
spo = 2500) under-resolves pericenter for e >~ 0.95; measured: e=0.98
is 99.9% spuriously unbound, e=0.97 spuriously collapses, e=0.95
carries 1.2e-2 median energy error (battery3 PART C). The e>0.95
radial arm entered in 3N; the 2B validation gate only ever ran e=0.5.

Fix (inside the CUDA kernel, per-thread): substep the macro-step so
the pericenter dynamical time stays resolved,
  msub = ceil(112.5 * (1-e)^(-3/2) / spo), capped at 8192, dts = dt/msub
(the coefficient reproduces the substep density Grok validated to
|dE/E| ~ 2e-5; msub = 1 for e <= ~0.93 at spo = 2500, so the thermal
bulk costs nothing). ADAPT=0 env forces msub = 1 = the legacy stepper
for the identity gate. Field phase and t advance per substep (identical
sequence at msub = 1).

## Gates (all must pass BEFORE any rebuild output is read)

  G-ID-K  (kernel identity): pre-edit reference batch (fixed seed,
          N=2048, e in {0.5,0.9,0.95,0.97,0.98,0.995}, modes 1 and 0,
          spo=2500, n_orbits=8) captured BEFORE the edit; post-edit
          ADAPT=0 run reproduces it BIT-EXACT (fallback: <=1e-12
          relative with the cause named and disclosed; a miss beyond
          that VETOES the kernel edit).
  G-ID-S  (ceiling identity): the stages' CPU data paths (cutp vectors
          and acceptance templates) under SEL_LEGACY=1 reproduce the
          pre-edit capture bit-exact on stage7j_marginal and
          stage9i_finealpha.
  G-CONT  (containment + saturation): under the new ceiling, 100% of
          the 14,071 observed pairs satisfy the model window at their
          own (s, sigma) within 1.5% tolerance at the edge, AND the
          sample's max (dV - 2*sigma_proj)*sqrt(s) lies in [2.00, 2.14]
          (the window neither overhangs nor floats off the data edge).
  G-EN    (energy): corrected integrator at spo=2500, Newton, e-ladder
          up to 0.995: median AND 99th-pct |dE/E| <= 1e-4, unbound = 0.
  G-CONV  (law convergence): mode-5 (BE table) snapshot statistics,
          adaptive spo=2500 vs adaptive spo=20000: rmax/a and vtilde
          quartiles agree within 0.5%.

## The rebuild (order; seeds 31+101, laws simple+BE wherever the
## archive had them; no seed or law dropped; any split reported)

  R1  9I STD tables + 9J STDX  -> M-DROP, Q-ladder, Table 3, Sec 6.3
  R2  7J photow cubes (operative joint read + PHYS-envelope read)
  R3  7KB census (+ 8M joint census)  -> Sec 7.2
  R4  7K-a forward median  -> the accounting sentence
  R5  Arm suite re-validation at the corrected machinery (bars
      INHERITED VERBATIM from f6916e0 + the battery2 PART P promotion
      bars; ARM-A null must stay alpha_marg <= 0.1)
  R6  9L-b / 9L-c powerlessness spot-checks (expected machinery-
      independent; any flip reported)
  R7  paper1_figures regeneration + gate suites

Nuisance grids are re-profiled exactly as each stage's archived run
profiled them; no grid is narrowed; if a corrected template pushes a
nuisance to a grid edge, the standing grid-edge rule applies (extend
before reading a verdict).

## Claim maps (pre-stated; the paper sentence follows the cell)

  B1 clean-strata exclusion (alpha >= 0.5): stands as "excluded" iff
     the drop is >= 5 lnL per clean stratum, both laws, both seeds;
     2-5 -> downgraded to "disfavored"; < 2 -> withdrawn.
  B2 joint fit (operative read): dN(alpha free vs 0) <= +2 both laws
     -> Sec 6.3 resolves to "consistent with alpha = 0" (clean upper-
     limit form); +2..+10 with interior alpha-hat -> "weak interior
     lean" at stated grade; >= +10 with interior alpha-hat AND
     P(fpm=3.0) < 0.1 -> the lean SURVIVED the fix; reported exactly
     so. PHYS-envelope co-quote continues in every cell.
  B3 census: min joint P over the archived config set, corrected
     ceiling. >= 0.01 -> the (9,2) anomaly statistic is WITHDRAWN
     (Sec 7.2 becomes selection accounting; the pair stays as a
     descriptive row). < 1e-3 -> it survives. Between -> "marginal,
     selection-dominated".
  B4 w_rad / eta: re-fit values reported; a move of > 1 grid step
     from the archived MAP updates Table 2 and the population text,
     and the Hwang+22 consistency sentence is re-evaluated either way.
  B5 noise hunger: P(fpm=3.0) at the corrected machinery. <= 0.10
     both laws -> the width-shape object is RESOLVED as this
     selection/integrator artifact (ledger rows get their close);
     >= 0.5 -> it SURVIVES the fix and is reported as such.

## Amendments

A1 (2026-10-09, pre-quote, before verify run 2): verify run 1 (preserved
in data/stage11a_fixgates.txt) failed G-ID-K[mode0] at max rel 1.78e26
while mode1 was bit-exact. Diagnosis: a HARNESS bug, not the kernel --
kernel_batch built the e array 2046 long against 2048 for the others,
so the kernel read two out-of-bounds eccentricities (undefined,
allocation-layout-dependent, mode-dependent). Fix: all batch arrays
share one length; the kernel reference is REBUILT from the committed
pre-edit stage2b source (git show HEAD:...) by the recapkernel mode.
The G-ID-K bar itself is UNCHANGED (bit-exact, else <=1e-12 disclosed,
else veto). Run 1 also caught six dangling-import corruptions from the
constants insertion (prefix-anchored edit on `import numpy as np, X`
lines); repaired before run 2; G-ID-S unchanged and must prove the
repairs numerically. Instrument lesson for the round file: a
fixed-count identity harness asserts equal lengths on every input.

A2 (2026-10-09, pre-quote, before verify run 3): run 2 passed every
identity, containment and convergence gate (mode0 bit-exact -- the A1
OOB diagnosis confirmed) and missed G-EN at the single extreme point
e = 0.995: |dE/E| = 1.45e-4 vs the 1e-4 bar (all e <= 0.99 within
bar). Instrument-side tuning, no sky read anywhere yet: the msub
coefficient rises 112.5 -> 150.0 (RK4 is 4th order; the 33% substep
increase gives a ~3.2x error margin at the failing point, cost limited
to the e >~ 0.97 threads). The G-EN bar is UNCHANGED.

A3 (2026-10-10, pre-quote, before verify run 4): the R1 relaunch at the
A2 kernel ran at GPU 100% but ~>=3x the archived block cadence with no
table saved in 45 min -- the adaptive substep count rides e while
threads launch in RANDOM e order, so each 32-thread warp pays close to
its slowest member (~22-60 substeps) instead of the ~4x population
mean; projected 18-28 h for the four blocks. Fix: run() sorts the
launch order by e (descending) and scatters outputs back to caller
order. Per-pair arithmetic is thread-independent, so this is a pure
schedule change with identical outputs; G-ID-K re-certifies it
bit-exactly against the UNSORTED pre-edit capture (the gate now proves
the scatter too). No bar changes; the partial R1 run is discarded
unread (no table was produced).

A4 (2026-10-10, pre-quote, before the R2 re-run): the first R2 runs
(seeds 31+101, 2.4 h each, exit 0) produced cubes whose shared-grid
content is bit-identical to the pre-fix archive -- stage7j_marginal
line ~1009 LOADS an existing cube and SKIPS the build when the file
exists (the stage's own docstring names this the 7D stale-table
hazard; the guard existed for some tags, not for the full_photow*
set). The alarm that caught it: GE0 PASSING on the "rebuilt" cubes --
a regression gate against the pre-fix shipped numbers that MUST fail
under changed physics. Both reads from those runs are VOID (the
canonical txt outputs restored from git; the void console records
kept as data/stage7jz_read_rebuild.txt / stage7jz5_eread_rebuild.txt).
Action: delete the 20 operative sky-cube files (cube+cubevt for
full_photow3 and full_photow, cube for full_photo, seeds 31+101, laws
simple+BE -- all git-tracked, restorable), then rebuild in one
sequential chain: photo 31, photo 101, photow 31, photow 101,
photow3 31, photow3 101. The 16-function photow3 zoo (amb/gm/lam*/
rb*/p065/boot/dwf/resn) and the arm-seed photo cubes (202-505) stay
ARCHIVED-STALE, disclosed: they feed no P1 0.18 sentence; any future
use requires rebuild-first. GE0's comparator inverts for the
corrected world: on the rebuilt cubes GE0-as-shipped MUST FAIL, and
the E-arm reader's regression role is retired for this read (noted
for the review round). NEW STANDING RULE: a physics-changing fix arc
DELETES every derived artifact of the changed physics before
re-running -- an exists-check cache is part of the instrument.

A5 (2026-10-10, pre-quote, before the R2 re-re-run): the stage has a
SECOND resume layer above the cube cache -- the driver skips run_seed
for any seed whose MARG/PROF rows already sit in the mode's OUT txt
(have_rows, stage7j_marginal:1355-1359). Reconstruction of both failed
attempts: attempt 1 ran (the archived photow3 txt had no PROF rows),
spent 2.4 h/seed in build_pop under the corrected integrator, then
RESURRECTED the archived cubes at the inner exists-check and APPENDED
PROF rows computed from them; attempt 2 (cubes deleted) was then
skipped entirely BY THOSE ROWS. Invalidation extends to the three OUT
files (data/stage7j_full_photo.txt, _photow.txt, _photow3.txt; all
git-tracked; the archived 6-seed photo rows live on in git and the
rebuilt files carry seeds 31+101 only, disclosed). Chain REORDERED
photow3-first so the binding B2/B5 read lands earliest. GE0's
shipped-comparator role stays retired per A4. The standing rule
sharpens: invalidate every RESUME KEY (outputs, caches, row files) of
the changed physics, and treat a suspiciously short rebuild as a FAIL
until the build log shows the build loop ran.

A5-CORRECTION (2026-10-10 14:5x, dated): A5's reconstruction of
attempt 1 ("2.4 h/seed in build_pop, cubes resurrected and re-saved")
was WRONG -- it rested on misread file timestamps (%H:%M display of
OLD dates taken as same-day saves). The wall clock shows both earlier
attempts completed within minutes: BOTH were full skips (have_rows on
the archived OUT rows), and no pre-fix cube was ever re-saved. The A4/
A5 ACTIONS (invalidate cubes + OUT files, relaunch) were correct and
sufficient; only the narrative is corrected here. Attempt 3 (python
start 14:26:41, post-invalidation) is the first run that can reach the
build loop. Instrument lesson: timestamps get read with DATES
(--time-style full-iso), and "it ran long" is established from process
accounting, never from conversation pacing.

A6 (2026-10-11, pre-quote, before the binding reads): GB0p (photo-mode
cross-regression against the RAW-mode cube at fcomp=0) fired FAIL/ABORT
on every rebuilt photo leg -- the raw cubes are pre-fix archive (never
in the A4 list; raw mode is not being rebuilt), so GB0p is a
legacy-identity comparator of the A4 class and its failure is REQUIRED.
Banked as a measurement: max|photo-raw| at fcomp=0 = 5.1-5.5e2 lnL =
the pure ceiling+integrator effect on the companion-free base model
(coheres with G9I-3's ~1e3 full-grid scale). Consequences: the photo
OUT carries no MARG rows (abort-skipped, disclosed; the binding readers
consume cubes, not rows); the raw-mode cubes join the ARCHIVED-STALE
set (rebuild-first on any future raw-mode use). GE0 in stage7jz5_eread
is expected to FAIL likewise on the rebuilt photow3 cubes; if that
reader hard-aborts, the EXT read is lifted into a stage11c reader with
the GE0 comparator retired (per A4), changing no read logic.

A7 (2026-10-11, pre-quote, before any R5 arm runs): the R5 arm set,
fresh ARMTAGs (no collision with archived outputs; no invalidation
needed), seed 31, fullarmw photow FPME=1, truth pop 777 / count draws
888 as always:
  ARM-fixa  WTRUTH='simple,0.00,0.20,1.0,0.1,0.015,0.0'
            (null-alpha, measured-rate companions, NO noise inflation,
             sq at the rebuilt sky value). BARS: alpha_marg <= 0.1
            (inherited null bar) AND the B5 comparator: the arm's
            P(fpm=3.0) <= 0.10 -> the sky's pinning is REAL (B5
            survives as a sky property); >= 0.5 -> the pinning is
            MECHANICAL under the corrected window (B5 resolved as
            accounting); between -> UNRESOLVED-CARRIED.
  ARM-fixb  WTRUTH='simple,0.74,0.20,1.8,0.2,0.015,0.0'
            (the inherited own-truth arm, f6916e0 verbatim truth).
            BAR: recovered alpha_marg = 0.74 +/- 0.25 (machinery
            validation under the fixes).
  ARM-fixn  WTRUTH='BE,0.00,0.20,1.0,0.1,0.015,0.0' (the BE-law null
            twin of fixa; same bars; the sky pinning is strongest on
            the BE side, so the null comparator must exist there too).
The census divergence from the round-10 report is REGISTERED here
before the arms run: our corrected census floods band/cliff (27-34 /
17-24 vs obs 9/2, P <= 5e-6 every config) where Grok's port reported
12-25 / 5.7-11.6 and P 0.065-0.077 -- at matched config a ~2.3x gap.
One implementation's window/noise wiring differs; ours is gated
against the catalog edge (G-CONT) and identity-gated, so ours is
operative; the cause goes to the review round (and back to the
author's Grok session if the round cannot settle it). B3 per the map:
joint P < 1e-3 -> THE CENSUS PAIR STATISTIC SURVIVES the fixes as a
misfit marker; its interpretation is coupled to B5 (the same
near-edge width residual seen twice).

A8 (2026-10-11, the ROUND-54 adoption, committed ALONE before any run
it governs; verification calcs/round54_gb.py -> data/round54_gb.txt,
GB-1..6 all confirmed at the stated grades):
  (1) The A7 census-divergence diagnosis is RETRACTED IN FULL. The
      2.3x gap decomposes as fcomp 0.10->0.20 (x2.01) times kw
      0.7->1.0 (x1.13); three independent implementations agree at
      their respective configs; G-CONT was not a valid tiebreaker.
  (2) B3 regrades to the middle branch: MARGINAL, COMPANION-DOMINATED.
      The registered min-over-configs statistic has the wrong sense
      for the claim (needs max); the corrected config set lost the
      archived lowest-fcomp cell. The census ships with its fcomp
      axis (max-joint-P vs fcomp curve; legs 0.10/0.20/0.35, both
      seeds -- stage11d).
  (3) "THE MULTIPLICITY TENSION DISSOLVES" is RETRACTED. The cost at
      the measured rate is 29.3-36.1 lnL (GB-4; from 131-153); the
      amplitude lean and the tension are ONE OBJECT on the fcomp
      axis: alpha is exactly 0.000 at fcomp = 0.35 in all four cells,
      0.72-0.91 at +27-33 at fcomp = 0.10 (GB-3).
  (4) CS_CEIL 1.4142 -> 2.0 (H4): sig_c carries the 0.5 factor in
      code = per-axis sigma (GB-2); the prereg FIX-22 derivation
      sentence is corrected accordingly. Identity gates re-run after
      the edit; measured-impact row (<= 2% census / <= 0.003 on the
      2C ratio per the round; one CS=2.0 rebuild leg to confirm)
      ships with the record; NO re-verdict (round-sanctioned).
  (5) fixn is VOID (byte-identical to fixa, GB-1); the R5 sentence
      becomes "one null arm, one realization, one seed"; the arm
      reader gains a duplicate-checksum abort.
  (6) B5 regrades to "NOT MANUFACTURED AT TRUTHS 1.0 AND 1.8" pending
      the decisive arms fixd31/fixd101: WTRUTH =
      'simple,0.00,0.20,1.8,0.1,0.015,0.0' at seeds 31 AND 101, A7
      comparator bars UNCHANGED (arm P(fpm=3.0) <= 0.10 -> sky-real;
      >= 0.5 -> mechanical; between -> unresolved-carried). These
      bars predate the runs; the A7-bundling defect is recorded and
      the sky values were in hand when A7 was written (disclosed).
  (7) B1 ships in the round's Sec-3.2 form (pooled strengthened 4/4,
      -12.65..-34.48, negative in 4/4 conventions; the registered
      per-stratum bar fired its withdrawal branch at -1.07 and that
      is said in the same breath). B2 ships with the two fpm grids
      separated (honest span +0.0..+12.8) and the fcomp-pinned table;
      never pair "fcomp at 0.35" with the 0.52/0.63 amplitudes.
  (8) R4 ships as R = 1.006-1.019 (two seeds), excess +0.059..+0.069
      raw and +0.042..+0.046 net of the scale-free control; the
      a_s-prior truncation (0.15/60 kAU) is the named repair
      (successor: widen the prior).
  (9) Correction #23 is SCOPED to energy and orbit shape; the
      8-period phase-closure error (order r_p at e=0.995: 1.63 r_p
      in GB-6's convention, ~4.6 in the round's; grows steeply with
      e) is recorded; epoch-resolved or per-system use above
      e ~ 0.97 must not reuse this kernel.
  (10) Lineage comparators get INVERTED IN CODE (9I G9I-0/G9I-3,
      eread GE0: assert pre-fix disagreement EXCEEDS a bar -- the A6
      banked 5.1-5.5e2 is the bar) so no operative record prints
      "do not quote" beside quoted numbers; GB0w/GB0e coverage is
      restored by a post-hoc cross-mode identity check on the
      rebuilt cubes (photow3 5-node slice vs rebuilt photow; photow
      sq=0 vs photo) -- stage11e.
  (11) The 9O anchoring ladder (13-61) is LABELED SUPERSEDED pending
      an optional corrected re-run; R1-E's archived-column estimator
      is withdrawn (axis swap) and the favourable closure stands (the
      archived world already pinned at cube grade -- the corrections
      did not manufacture the noise demand; say so in B5).
  (12) The arc letter adopts the round's Sec-7 wording verbatim:
      FIX-CLOSED-TWO-SIDED (COMPANION-CONDITIONAL).
  (13) Process rules adopted: bar amendments committed alone before
      the governed run; gate logs timestamped to the second; an
      amendment written with a sky value in hand says so.

## Bookkeeping

  - Credences FROZEN at 53/8 through this arc. The map question goes
    to the author WITH the rebuilt numbers and an advisory; the move
    (any direction, including none) is his.
  - Corrections #22/#23 enter P1 Appendix A at the paper pass; P1 ->
    0.18; superseded numbers (census P, joint alpha as operative)
    flip per ledger rules (CO-QUOTED/SUPERSEDED, never deleted).
  - P2 wave (CPU, independent, after R1 launches): 4z bootstrap to
    convergence (tol |d(-2lnL)| < 0.01, cap 40), 5m max_rounds -> 60
    with profile errors, 4s lambda box widened or edge fraction
    reported, 8S scan-edge artifact check, GD f-bound disclosure runs,
    MANIFEST/LF + lker-cube + encoding repro fixes. Bars: these are
    number corrections and disclosures; any CONCLUSION-grade change
    (sign flip lost, positivity < 0.5) escalates to its own prereg.
  - New standing gate born of this arc: any stage that draws orbits
    adds the e-ladder energy gate; any stage whose model mirrors a
    catalog construction rule gates that rule against the catalog's
    measured edge, not against a docstring.
