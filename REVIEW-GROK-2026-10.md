# REVIEW-GROK-2026-10.md — NEVER COMMIT

Grok rounds, October 2026. Continues REVIEW-GROK-2026-09.md (rounds #1–#9).

---

## ROUND #10 — the code audit of P1/P2 (2026-10-09)

Context: the author ran Grok over the public repo (their stated target:
commit 675f826 = the 2026-09-27 README commit; code identical to HEAD
c5a47a6 for every file they name). They re-ran on CPU against checksum-
verified EDR3 + SPARC. The author pasted the summary below; the full
report (file/line refs) is on the Grok side — EXPORT PENDING (asked).

### The paste (verbatim)

> I finished auditing Papers 1 and 2. Paper 2 mostly holds up and needs
> only moderate number fixes. Paper 1 has two real code bugs. The clean-
> strata limit survives them, and actually gets stronger, but the census
> anomaly does not survive, and the joint α has to be rebuilt.
>
> I audited commit `675f826`. I re-ran on CPU with the real Gaia EDR3 and
> SPARC catalogs, both checksum-verified. The data side of Paper 1 checks
> out exactly: the cuts down to 14,071 pairs, the anchor ratio of 1.078,
> ρ = 0.465, the 9/2 census counts, and the null injection behind the
> withdrawn 2.1× claim. Nothing was pushed anywhere.
>
> **Paper 1 bugs**
> 1. **The model uses the wrong selection cut.** The code lets model pairs
> reach `2.978/√s + 2√2·σ`. 2.978 km/s is the 5 M☉ escape speed at 1 kAU.
> El-Badry's actual cut is the circular speed, `0.44 mas/yr`, which is
> 2.0858 km/s at 1 kAU, plus 2σ. The catalog confirms it: no pair among
> 1.8M rows exceeds 0.44 by more than 1%. The same constant appears in
> stages 7J, 7KB, 9F, 9I, 9L and 8M. With the correct cut, the Newtonian
> model fits better by 9 to 21 log-likelihood units per quartile, so the
> data themselves prefer it.
> 2. **The orbit integrator breaks near-parabolic orbits.** The fixed-step
> RK4 in `stage2b_population.py` puts too few steps through pericenter
> when e ≥ 0.95. Between e = 0.97 and 0.98, 70% of orbits come out
> unbound. In the 9I population, about 15% of pairs end up with badly
> inflated separations. Your eccentricity settings were tuned against
> this broken integrator, so they need re-fitting.
>
> **What that does to Paper 1's claims**
> - The clean quartiles still exclude α ≥ 0.5 and get stronger: Newton is
> preferred by −21.3 with both fixes, versus −13.2 committed. I could
> only show this for one seed and one law, with the eccentricity settings
> frozen.
> - The census anomaly disappears. The joint probability goes from about
> 1.4×10⁻⁴ to 0.065 to 0.077 under the correct cut.
> - The all-quartile "α ≈ 0.5" support disappears too (+9.4 becomes −16.2).
> - The joint α = 0.74/0.70 and Table 3 inherit both bugs. Rebuilding them
> needs a GPU, so they're unverified.
>
> **Paper 2**
> - c1, the screening index, flat a0 and cH₀/2π all reproduce exactly.
> - The hierarchical bootstrap stops after 2 rounds, before the fit
> converges. Run to convergence, it gives c1 = 0.332 (+0.346/−0.310),
> P(λ > 0) = 87% instead of 89%, and P(c1 > ¼) = 0.61 instead of 0.70.
> - All four hierarchical a0 fits hit their round cap before converging.
> The finished values move up about 1%, for example 1.044 to 1.054.
> That's minor.
> - The gas-dominated sign flip is real: it holds with the mass-to-light
> limit relaxed and with a0 fixed. But the quoted −0.66 sits on the
> `f ≤ 2.5` bound. Relaxed, the fit wants −0.85 with an unphysical
> stellar M/L of about 1.7, which suggests a model misfit rather than
> clean physics.
> - Smaller items: 14.5% of flat-bootstrap resamples sit at the upper λ
> limit, so the upper error is understated. The manifest hashes a
> Windows-line-ending copy of `chae2021_table3.csv`, and four `lker`
> cube files were never committed, so the provenance check fails on a
> clean clone.
>
> This changes the MNRAS plan. I'd hold Paper 1 until the cut and
> integrator are fixed and the strata fits are rebuilt. Otherwise a
> referee who checks the 0.44 cut will find it.

### Verification (same night, calcs/reviewgrok_battery3.py ->
### data/reviewgrok_battery3.txt; bars pre-stated in the docstring)

R10-1 (selection cut) — **CONFIRMED at catalog grade.**
  Code census: the constant `2.978/np.sqrt(s) + 2.8284*sig` is in every
  operative binary stage (3O/3P/3Q/3S, 7J, 7JZ6/Z8, 7KA/KB, 7L, 8H-U,
  9A/9D/9F/9I/9J/9L*/9P, paper1_figures) — wider than Grok's list.
  The repo carried BOTH readings of the same external fact:
  stage3o_v7fit.py:87 asserts ESCAPE of 5 Msun; dr4_dryrun_adql.py:300
  derives 0.444 = CIRCULAR and says it reproduces EBR18's coefficient.
  The catalog decides: over all 1,817,594 rows, R_circ = dmu/(0.4446*
  plx^1.5/sqrt(theta) + 2*sigma_dmu) terminates at 1.0 (285 rows above
  1.00 at full-quadrature sigma = 1.6e-4 of rows, sigma-convention
  residue; ZERO rows above 1.20; the 127k low-sigma subset has max
  1.022 and ZERO mass in (1.05, 1.45)). An escape-form construction
  would populate R_circ continuously to ~1.41. It does not. The EBRH21
  construction cut IS the circular form; our model acceptance is sqrt(2)
  looser on the base constant and (2*sqrt(2) vs 2) on the sigma term.
  Model populations therefore keep pairs in a velocity zone the real
  catalog forbids, in every fit since 3O.

R10-2 (integrator) — **CONFIRMED, sharper than claimed.**
  The verbatim stage2b kernel at the operative call (8 orbits, spo=2500,
  Newton mode, exact invariant): e=0.90 clean (|dE|/|E| 4e-5); e=0.95
  med |dE|/|E| = 1.2e-2; e=0.96 = 8.7e-2; e=0.97 median energy error
  178% of binding WITH systematic shrinkage (med rmax/a 1.81 vs 1.97
  converged — orbits spuriously COLLAPSE); e=0.98 unbound 99.9%, med
  rmax/a = 1122 (orbits explode); e=0.99/0.995 total loss. spo=60000
  control clean everywhere. The failure is two-sided (collapse below
  ~0.975, ejection above), bracketing Grok's "70% unbound between 0.97
  and 0.98". Exposure of the operative draw (w_rad=0.20, eta=1.3):
  4.6% of all model pairs unbound-or-inflated; 48.7% of the e>=0.95
  arm. Grok's "~15% badly inflated" is criterion-dependent; the
  substance (the radial arm that carries w_rad is integrator-shaped)
  stands. stage2b's validation gate only ever tested e=0.5; the 2B
  production population capped e at 0.95; the e>0.95 arm arrived in 3N
  and inherited the integrator beyond its validated regime.

R10-3 (P2 hier bootstrap cap) — **STRUCTURALLY CONFIRMED** (code-read
  grade): stage4z_hierc1.py:192 `for rd in range(2)` hard alternation
  cap in the refit path (main path rounds=3). Their converged numbers
  (c1 0.332 +0.346/-0.310, P(lam>0) 87%, P(c1>1/4) 0.61) NOT yet
  re-derived by us — the P2 fix pass does that. No conclusion flips at
  the already-printed grades (positivity was quoted "disfavored, not
  excluded"; 1/4-vs-1/2 already OPEN).

R10-4 (P2 smaller items: a0 round caps ~1%, -0.66 on the f<=2.5
  boundary, 14.5% lambda-rail, CRLF manifest hash, four lker cubes
  uncommitted) — PLAUSIBLE, UNVERIFIED tonight; folded into the P2 fix
  pass. The boundary/rail items are disclosure-grade; the manifest/cube
  items are reproduction-package defects (real, cheap).

R10-5 (Grok's downstream refit numbers: -21.3 clean-strata, census
  joint-P 0.065-0.077, +9.4 -> -16.2, "data prefer Newton by 9-21/
  quartile") — NOT ADOPTED as numbers. Single-seed, one-law, frozen-e
  by their own statement, and produced by THEIR fix implementation.
  Our pre-registered fix arc produces the operative numbers.

### What this explains (the retrodictions that make it credible)

The two longest-standing unexplained objects in the binary chapter are
exactly what a model-vs-sky selection mismatch produces, and the arms
were structurally blind to it (injections are generated AND fitted
inside the same wrong window; the sky alone was generated by the true
tighter cut):
  - the sky's noise hunger (P(fpm=3.0) = 0.54/0.97 vs arms <= 0.02;
    PROMOTE-UNSUPPORTED; the fpm/floor edge-riding; the 7J-z6
    "unmodeled width" ~7-11 lnL);
  - the multiplicity-tension inversion (kinematics demanding fcomp ~
    0.1 vs measured ~0.3 host: under the loose window, companion-
    spiked model pairs that the real selection would silently REMOVE
    instead flood the model's tail and get priced as misfit).
Plus the integrator corrupting the e>=0.95 half of the radial arm that
carries w_rad=0.20. All three are candidates for ONE root cause each;
the refit measures how much of each survives.

### Dispositions

- MNRAS: ON HOLD (nothing submitted; the decline-trigger lapse during
  the author's offline week turns out to have been protective).
- Fix arc = corrections #22 (acceptance -> the measured circular form,
  per-pair, matched to the catalog edge) and #23 (integrator -> step
  policy adequate at e->1 + a standing e-ladder energy gate), each
  pre-registered with bars BEFORE the refit; identity regressions at
  the old constants first (GB0 pattern), then the operative chain
  rebuilt (7J cubes, 9I/9J tables, arms, census, Table 3, Sec 6.3).
- Credences: NO unilateral move. Direction of pressure is DOWN on the
  binary leg (both bugs inflated boost-side support in the joint fit;
  the exclusion headline strengthens, which is also boost-negative).
  Map question goes to the author with the refit verdict, pre-signed.
- Grok round grade: their strongest round of the ten. Both named bugs
  real; their data-side reproduction also matches ours.

### Full report ingested (2026-10-09, Downloads/audit12_report.md)

Cross-check vs our battery: their catalog edge (max (dmu-2sig)/orbital
= 1.0097 all rows; sample max (dV-2sig)*sqrt(s) = 2.108 km/s) matches
our R-edge at 1.0; their integrator table matches ours (70% unbound in
[0.97,0.98] interval-wide vs our 0%/99.9% at the endpoints; ~100%
above 0.98); their 9I exposure 14.6%/16% used the COMMITTED MAP
w_rad=0.3 + a looser criterion vs our 4.6% at w_rad=0.20 unbound-or-
inflated — arithmetic consistent, no conflict. Their sharpest framing:
at s >= 6 kAU the true selection caps vtilde below 2.2 for 74% of
pairs, the model ceiling for 5% — the mismatch lives exactly in the
verdict-carrying wide bins. They audited P1 0.13 text (commit 675f826,
2026-09-27); code identical to HEAD, paper line refs need 0.17 mapping.

HONEST NUANCE adopted: their "exclusion strengthens / preference
reverses" numbers are one-seed, one-law, FROZEN-NUISANCE (eta/w_rad at
the broken-integrator MAP); the integrator fix ALONE at frozen
nuisances moves 24-57 lnL/stratum TOWARD the boost side before
re-marginalization. Final numbers = our rebuild's, not theirs.

NEW items triaged into the fix arc (beyond the paste): e_rad lower
edge inconsistency (Table 2 says 0.9; 7J/7KB code 0.9 vs 9F/9I/9L
0.95); noise pool s-binned but M-blind; snapshot epoch uses the KEPLER
period even for boosted orbits; P2 "marginalization" vs profiling
register fix + 4z G2 injection not hierarchical; 8S bootstrap +
IMMUNITY checks = lambda-scan-edge artifacts (VERIFY in P2 pass);
quadrupole a0/g_ext style mismatch; manifest CRLF + four lker cubes +
cp1252 opens (repro-package fixes). Their suggested-fix list read;
we implement our own (adaptive substep form msub ~ (1-e)^-1.5 noted;
their validation 2e-5).

AUTHOR CONFIRMED 2026-10-09: nothing was submitted to MNRAS during the
offline week. The hold costs nothing public.

### R1 CLOSED (2026-10-10, stage11b read; data/stage11b_r1read.txt)

Fix chain: prereg ea6f9ae -> capture -> fixes 1b123f6 -> A1 (harness
OOB) -> A2 (msub 112.5->150) -> A3 (e-sorted launch; 18-28h projected
-> 85 min actual for 9I) -> gates ALL PASS x4 runs -> 9I+9J rebuilt
(internal gates: unit/census/power PASS; archive-lineage FAIL x4 =
REQUIRED, the fixes change the world; G9I-P recovers truth 0.3 as
0.29, P(a=0)=0.003 -> corrected instrument has power).

R1 verdicts (new vs archived, all four law x seed cells):
  - All-strata M-STD lnZ(0.5)-lnZ(0): +5.2..+9.4  ->  -4.5..-26.6.
    THE ALL-STRATA alpha~0.5 SUPPORT IS REVERSED (Grok's one-seed
    -16.2 sits inside our band; adopted as measured now).
  - Joint M-DROP exclusion: -12.0..-18.3 -> -12.7..-34.5 (STRONGER).
    DISCLOSURE: the prereg B1 bar was written PER-STRATUM, stricter
    than the paper's actual joint-form claim; at per-stratum grade
    BE-31 is weak (-1.1/-3.9/-2.5, all negative, under bar). The
    paper sentence scopes to the joint form it always used; the
    bar-form mismatch goes to the review round (trap-#31-adjacent:
    write the bar in the claim's own form).
  - alpha_marg: M-STD 0.39-0.79 -> 0.07-0.12; M-DROP -> 0.00-0.04.
  - Table-3 ladder: Q3 0.40-0.79 -> 0.11-0.21 (joins the clean
    quartiles); Q4 0.90-1.05 -> 0.68-0.89. The RUWE dose curve
    becomes a Q4-ONLY effect (reads as a RUWE-systematics signature).
  - P(fpm=3.0) indicator: ~1.00 everywhere (archived mixed 0.16-1.0).
    NOT resolved at table grade -- MECHANICAL CAVEAT: the tighter
    window truncates big-fpm tails, cheapening fpm=3.0; hunger vs
    bookkeeping separates only at R2 (joint) + corrected arms.
  - (eta, wr) MAP unchanged (1.05, 0.30) at 9I grid grade.

P2 wave item 1 BANKED: 4z bootstrap converged (tol 0.01, cap 40):
c1 = 0.335 +0.344/-0.314, P(lam>0) = 0.860, P(c1>1/4) = 0.61 (was
0.377/0.890/0.700); matches Grok to 0.003 = BUG-3 independently
re-derived; gates PASS; number-correction grade per the prereg bar.

R2 IN FLIGHT: 7J photow3 cubes seed 31 launched (then 101) -> the
binding B2 (joint alpha/dN) + B5 (noise hunger) reads + PHYS row.
Credences untouched 53/8 (frozen through the arc).

### R2/R3/R4 CLOSED (2026-10-11; amendments A4-A7 in the prereg)

Two resume layers (cube exists-check + have_rows on OUT txt) made the
first two R2 attempts silent no-ops; invalidated (A4/A5, narrative
corrected in A5-CORRECTION), rebuilt clean on attempt 3.

R2 (joint fit, rebuilt cubes; stage7jz_read + stage7jz5_eread):
  - LANDED-CONV: alpha 0.52/0.63 at dN +8.4/+8.7 (was 0.74/0.70 at
    +23.8/+23.2); anchor curve FLAT-PRESERVED.
  - EXTENDED band: alpha 0.00-0.53 at dN +0.0..+7.8, seed scatter as
    large as the signal (sim31 exactly 0.0; BE101 +7.8). B2 map: between
    "consistent with alpha=0" (simple) and "weak interior lean" (BE);
    the "survived" cell (>=+10 w/ noise resolved) NOT reached.
  - D2 multiplicity cost 135-153 -> 27-35; LANDED fcomp sits AT the
    measured 0.35: THE MULTIPLICITY TENSION DISSOLVES (the predicted
    companion-ejection mechanism, confirmed).
  - sq demand halves (0.2 -> 0.1). P(fpm=3.0) pins in 3/4 extended
    cells (one cell prefers 2.1) -> B5 arms-conditional.
  - GE0/GB0p legacy comparators FAIL-as-required (A6; GB0p's
    fcomp=0 magnitude 5.1-5.5e2 banked = the pure fix effect).

R3 (census, corrected machinery): mu_band 27-34 vs obs 9, overshoot
  17-24 vs obs 2, P <= 5e-6 at EVERY config incl. PHYS and sq=0 rows.
  B3 map: THE PAIR STATISTIC SURVIVES as a misfit marker. DIVERGES
  from the round-10 report (their 12-25/5.7-11.6, P 0.065-0.077) by
  ~2.3x at matched config -- registered (A7) for the review round;
  ours is the catalog-edge-gated implementation and is operative.

R4 (forward median, corrected): MEDIAN-SURVIVES SHARPENED -- Newton-
  best cell forward-produces 1.015-1.019 vs anchor 1.078 (CI 1.052-
  1.103); unabsorbed excess +0.059 (~2x archived); alpha=0.5 cells
  reproduce the anchor (1.077-1.084). The old absorbers were partly
  the bugs.

THE REBUILT WORLD, mid-arc: likelihood-side boost support collapsed;
location-side (median) excess strengthened; census misfit persists;
multiplicity tension gone; noise question open -> R5 arms (A7 bars:
fixa/fixb/fixn) decide whether the fpm pinning + census flood are
sky properties or corrected-window bookkeeping. NO credence
statements until the arc verdict (frozen 53/8).

### R5 CLOSED (2026-10-11 19:38, stage11c_armread) -- THE ARC VERDICT
### BOARD IS COMPLETE

R5 (A7 bars, ALL MET): fixa/fixn nulls recover alpha = 0.00 exactly;
fixb recovers truth 0.74 as 0.75 (machinery validated under the
fixes). B5 COMPARATOR: arm P(fpm=3.0) = 0.000 (both laws, truth
fpm=1.0) vs sky 0.989-0.995 in 3/4 cells -> **SKY-PINNING-REAL** per
the map. Disclosed riders: (i) mechanical fpm bias measured -- truth
1.0 recovers at mode 2.1, so ABSOLUTE fpm values are uncalibrated;
only the 3.0-edge contrast is meaningful (never print "the sky noise
is 3x formal" from this fit); (ii) sky simple/seed-101 is the
realization exception (P = 0.03) -- the 3A lesson, quote the 3/4
pattern never a single cell.

THE FIX2223 ARC VERDICT (letter form, for the review round to grade):
  FIX-CLOSED-TWO-SIDED. Corrections #22/#23 implemented, identity-
  gated, machinery re-validated. The LIKELIHOOD-side boost evidence
  collapses: joint band 0.68-0.74/+14.5-23.8 -> 0.0-0.6/+0-9
  (realization-dominated); all-strata preference reversed; Table-3
  dose curve Q4-only; clean-strata alpha >= 0.5 exclusion STRONGER
  (joint -13..-34). The MODEL-LIGHT signals SURVIVE the corrections:
  median excess unabsorbed +0.059 (alpha=0.5 cells reproduce the
  anchor), census pair P <= 5e-6 every config, and the sky's
  fpm-edge pinning is an arms-confirmed sky property. The
  multiplicity tension (135-153) DISSOLVES to 27-35 with fcomp at
  the measured rate. The paper's operative form: a stronger upper
  limit on the fitted amplitude + three named model-light residuals
  the corrected forward model cannot absorb, replacing the
  "width-shape incompleteness" single-object language.

Census divergence vs the round-10 port (2.3x at matched config)
stands REGISTERED for the round. Credences 53/8 FROZEN -> the
author's adjudication comes with the review round's ruling + my
advisory. Next: the fresh adversarial review round (announced to the
author), then P1 -> 0.18 (corrections #22/#23 in App A), MNRAS
re-render, Zenodo v1.5; P2 wave remainder (5m/4s/8s + manifest/
encoding) rides alongside.
