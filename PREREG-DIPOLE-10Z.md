# PREREG — STAGE 10Z: THE a0 DIPOLE / HEMISPHERE INSTRUMENT (FIRST EXECUTION) + PART 0 = R50-C11

Registered 2026-09-27, sky-blind: every bar, seed, world amplitude,
letter and veto below is frozen before any pull, dipole, hemisphere or
contrast statistic exists on the sky. This is (a) the PREDICTIONS F2
registered discriminant given its named executor ("direction +
amplitude band to be signed at that stage's own pre-registration" —
discharged in §6/§7 below), (b) the hammering-queue a0-dipole item,
and (c) the R50 condition-11 obligation (Part 0), which licenses this
stage's injection noise. A fresh review session reviews the fired
stage.

## 1. Objects and prior exposure (owned up front)

PRIOR ART (scout-grade 2026-09-27, both IDs verified at the arXiv abs
pages; FULL-TEXT primary reads are OWED before any paper text quotes
their numbers):
- Zhou, Zhao & Chang 2017 (ApJ 847, 86; arXiv:1707.00417): hemisphere
  comparison on 147 SPARC galaxies; max anisotropy level 0.37 +- 0.04
  toward galactic (l,b) = (175.5, -6.5); per-hemisphere a0 1.10 vs
  0.76 e-10 m/s^2. They report isotropic-mock calibration and a
  data-distribution check.
- Chang, Lin, Zhao & Zhou 2018 (Chin. Phys. C 42, 115103;
  arXiv:1803.08344): dipole fit, same sample; amplitude 0.25 +- 0.04
  toward (l,b) = (171.3 +- 7.2, -15.4 +- 4.9).
- NO published re-test, rebuttal, or flow-confound study of either
  result was found (scout NOT-FOUND, 2018-2026). Li+ 2018 (1803.00022)
  is per-galaxy a0 freedom, not directional.
Reference axes (verified): CMB apex (264.02, 48.25); CF4 bulk flow
419 +- 36 km/s toward (298, -8) (Watkins+ 2302.02028); Migkas+ 2021
cluster anisotropy ~9% in H0 toward (280, -15) (2103.13904).

PRIOR EXPOSURE owned: the axes and amplitudes above are known to me
at registration time. Our OWN sky (per-galaxy pulls, any dipole or
hemisphere statistic on our legs) has never been computed — the 10W
map was form-preference, not la0; no stage has ever joined SPARC fits
to sky positions. Coordinates were fetched tonight (instrument-side;
calcs/fetch_sparc_coords.py) and joined to NOTHING yet.

THE PHYSICS FRAME (stated pre-sky): SPARC's ~97 flow-leg distances
are cz/73 (the 10S circularity census). A coherent local velocity
field v missed by that rule biases D by (v.n)/(H0 D) and the engine
maps distance error to la0 by the pin-3 rule, so the flow leg is
EXPECTED to carry a direction-coherent la0 pattern that FALLS with
distance, while the anchored leg (ladder pegs, flow-free) is immune.
A real a0 anisotropy (world V / Migkas-lock transduction) appears in
BOTH legs. A Zhou-style constant dipole appears in both, flat in
distance. The two-leg contrast + the distance-profile filters are
therefore the instrument's discovery axes. Expected honest outcome
(branch priors, trap #33): Z-ISO-FLOOR ~55%, Z-FLOW-IMPRINT ~20%,
Z-MIXED ~20%, Z-ANISO-CANDIDATE ~5%.

NOTHING HERE CAN MOVE THE METER OR THE CREDENCES: band 65.4-70.4,
stat 5.0, validity 62-75, anomaly-real 53, mech 8 are out of scope by
construction (§10). The only registered downstream write is the
PREDICTIONS F2 dated append-only annotation (§10).

## 2. Engine

Exec-inheritance of calcs/stage10u_nuform.py truncated at its G10U-2
marker (the 10V/10W R47-addendum route, R48-audited), which carries
the 10T engine BIT-VERBATIM: SPARC/CF4 parse, census, FAMS, W78,
LEGA, FLOW, build_sub, fit_hier, fit_deep, h0_of_a0. Legs: leg A = the 10T primary 78
(41 anchored + 26 UMa + 11 CF4-reclassified); leg F = the 10S flow
census (~97, cz/73 distances); leg R = leg A ∪ leg F with CATALOG
distances everywhere (the Zhou-adjacent full sample; their exact 147
cut is a primary-read item, ours is disclosed as the SPARC standard
census). Estimator = fit_deep (R46 operative). The CPU pool
(calcs/fitpool.py) carries fits only under data/fitpool_gate.txt GATE
PASS + an in-stage 2-task spot re-check; else serial, disclosed.
Frozen conventions inherited and disclosed, not re-opened: bulge
Upsilon_bul = 0.7; global f_ML with no prior; UMa block distance
treatment; census-pending galaxies flagged wherever they appear.

## 3. Part 0 — R50-C11: the sky-matched injection arm (no sky read)

The 10T injection arm re-run with sky-matched nuisances (R50 cond 11
verbatim scope). Noise model per mock: per-point sigma_i^2 = sig2_i +
s_int^2 with s_int = 0.0324 (the sky-fitted value, replacing the
arm's 0.08); within-curve equicorrelation rho = 0.62 (draw: e_i =
sigma_i (sqrt(rho) z_g + sqrt(1-rho) z_i)); per-galaxy distance
offsets voff ~ N(0, (c sv_g)^2) at tiers c in {1.0, 1.7, 2.5}.
Truths {62, 73, 85} x 8 seeds (the 10T streams 1000*seed + truth,
tier-salted +int(100*c)) = 72 fits + the regression cell.

- REGRESSION CELL (bar): the OLD config (s_int 0.08, rho 0, c = 1.0)
  at truth 73, seeds (11..505), same streams as 10T — mean recovered
  bias must match the archived 10T truth-73 row to <= 0.10 percentage
  points (same-stream near-identity; FAIL -> engine drift, STOP).
- DELIVERABLE (no pass/fail): the 3x3 (truth x tier) bias +- 2SE and
  SD table, published in the stage output and quoted wherever
  "injection-validated" is used of this meter from now on.
- VALIDITY CLAUSE (pre-stated): if |bias| > max(1%, 2SE) at truths
  {62, 73} at tier 1.7 (the strain-census-matched tier, SD(dv/sv) =
  1.70), the 10T validity-domain wording gains a dated tier-qualified
  annotation (no number changes; the 10T sigma already rides the
  galaxy bootstrap, R46-affirmed).
- LICENSE RULE: Part-4 injection worlds use tier 1.7 noise (1.0 and
  2.5 bracket in the power table). No Part-4 power claim without
  Part 0 executed (gate GZ-8).

## 4. Part 1 — coordinates, census, coverage (instrument-side)

data/sparc_coords.csv (calcs/fetch_sparc_coords.py: SIMBAD TAP x
Sesame/NED, cross-gate 120 arcsec, honest-miss header). Census
printed per leg: members with src=both / single-route / CONFLICT /
MISS. CONFLICT+MISS members are EXCLUDED from all position statistics
with names printed (10V census rule); single-route members are
included and listed. UMa BLOCK RULE: the 26 UMa members share one
peg and one sky neighborhood — they enter every position statistic
as ONE exchangeable unit (their pulls stay individual; their
POSITION labels move together in all permutations; the block's joint
leverage is printed). Coverage moments printed per leg: mean sky
vector |<n>|, hemisphere counts along the three reference axes +
the Zhou/Chang axes, and the depth histogram (the D-weighted
filter's lever arm). No pull may be computed in Part 1.

## 5. Part 2 — the pull map (descriptive sky; fixed parent globals)

Per leg: fit_deep parent optimum th* (leg A must reproduce the
archived 65.36 central — gate GZ-1). Then per galaxy g: the la0
PROFILE PULL — scan la0 on parent la0* +- 0.5 dex (25-pt grid +
quadratic refine), per-galaxy nuisances (dv_g, dml_g) inner-profiled
at each grid point, (f_ML, s_int, u) FROZEN at th*. Outputs: pull
d_g = la0_g_hat - la0*, width sigma_g from local curvature, C15
flags (dml box-pin, one-sided profile, edge-of-grid). Overdispersion
s_pop per leg by method of moments (weights w_g = 1/(sigma_g^2 +
s_pop^2), one refresh, no iteration). TRAP-#34 PRINT (before any
Part-3 statistic): the sky pull dispersion per leg vs the Part-4
world-realized dispersions. Map committed as data/stage10z_map.csv
(name, leg, l, b, D, pull, sigma_g, flags) — the F-figure source.
No dipole/hemisphere/contrast number may be printed in Part 2.

## 6. Part 3 — the registered statistics (sky)

All nulls are POSITION PERMUTATIONS: pull values fixed, position
labels permuted across galaxies within leg (UMa = one unit; leg R
permutes within its two provenance strata separately — anchored
labels among anchored slots, flow among flow — so provenance-linked
pull structure cannot masquerade as sky structure). 10,000 perms
(pull-level), seed 2727. Weighted fits use w_g; permutation validity
is weight-independent by construction.

PRIMARY (one test per leg, 3 tests, Bonferroni x3 stated):
- The free-direction DIPOLE VECTOR: weighted LS fit of d_g = m0 +
  A.(n_g) (4 params); statistic |A| (dex); p_A = P(|A_perm| >=
  |A_sky|). Registered on legs A, F, R.

CO-READS (labeled, family Bonferroni x8 stated with every p):
- Fixed-axis projections A.(d_axis) (signed, 1 dof) at: CMB apex
  [kinematic-imprint world]; Chang+18 axis (171.3, -15.4)
  [replication world, dipole statistic]; Migkas axis (280, -15)
  [lock-transduction world] — on legs A and F (6 tests).
- Distance-profile filters on the free-direction fit: d_g regressed
  on (n_g)(D_g/50 Mpc)^q for q in {-1, +1} (the flow-artifact and
  void-gradient matched filters; 2 more tests on leg F and leg A
  respectively). The q = +1 leg-A filter IS the world-V discriminant
  (F2): direction FREE (the void off-center direction is
  unpublished), amplitude band REGISTERED = 0.01-0.05 dex per
  50 Mpc, a stated reading of Haslbauer+20's interior H contrast —
  OURS, not their printed number.
- HEMISPHERE REFITS (the legible co-primary): leg A split along CMB
  apex and along the Zhou axis (175.5, -6.5): fit_deep per
  hemisphere, Delta_la0 (and the H0-equivalents, labeled subset
  diagnostics, NEVER meter readings); null = 200 label permutations
  (UMa-blocked), seed 4343. Leg R at the Zhou axis only = THE
  REPLICATION READ: our measured anisotropy level (a0 contrast in
  their (max-min)/mean convention) with its permutation band, set
  against their 0.37 +- 0.04.
- Replication grammar (pre-stated): if our leg-R at-their-axis level
  + 2 sigma_perm < 0.29 (their central - 2 their sigma), print "not
  reproduced at face value at leg-R grade"; if our level's
  permutation p >= 0.05, print "consistent with isotropy at leg-R
  grade"; the free-direction MAX over axes (their actual statistic)
  is additionally re-graded against our permutation E[max] (the
  order-statistic-honest read of their calibration).

THE TWO-LEG CONTRAST (the attribution object, descriptive + letter
input): (A_F - A_A) with each leg's permutation band; plus the
q-profile amplitudes. No p of its own; it selects letter branches.

C5 CO-REQUIREMENT for any ESTABLISHED-grade positive: 200-rep
galaxy bootstrap (UMa-blocked, seed 5151) — the bootstrap 5th
percentile of |A| must exceed the permutation null's 95th
percentile; fixed-axis positives need P_boot(sign) >= 0.95.

## 7. Part 4 — worlds and power (trap #26; runs BEFORE Part 3)

Injected worlds on each leg's real geometry + C11-licensed noise
(tier 1.7 primary; 1.0/2.5 bracket rows), seed 3131, 400 reps each
at pull level + 10 full-refit hemisphere spot injections per world
(path-equivalence gate GZ-6):
- W-ISO: no signal (the permutation-null cross-check; also the
  P(fire|null) row for every branch and bar — trap #32).
- W-ZHOU: hemisphere step, level 0.37 at (175.5, -6.5).
- W-CHANG: dipole 0.25 (fractional a0; 0.109 dex in la0) at
  (171.3, -15.4).
- W-FLOW: the CF4 bulk flow 419 km/s toward (298, -8) missed by
  cz/73, injected as per-galaxy distance errors through pin-3 on
  leg F only (leg A immune by construction — asserted, not assumed:
  the injection touches only flow-leg distances).
- W-VOID: leg-A D-weighted gradient at the band edges 0.01 and 0.05
  dex per 50 Mpc, free direction drawn per rep.
DELIVERABLES: detection-rate table P(p <= bar | world) per branch
bar; the MINIMUM DETECTABLE AMPLITUDE (95% detection) per statistic
per leg = THE POWER SPEC (the letter's floor numbers); the
world-realized pull dispersions (the trap-#34 comparison row).
DEMOTION RULE (trap #35, pre-stated): any letter branch whose
P(fire | its own registered world) < 0.5 is DEMOTED to
diagnostic-grade language in the letter, named as demoted.

## 8. Letters (mutually exclusive; tie-break = listed order; each
falsifiable in-grid — trap #31; d/p symbols from §6)

- Z-FLOW-IMPRINT: leg-F p_A <= 0.005 with C5 co-requirement met,
  AND leg-A p_A >= 0.05. Grammar: "the flow-distance leg carries a
  direction-coherent la0 pattern that the anchored leg excludes at
  its measured floor — consistent with the cz/73 distance rule
  transducing the local velocity field; a candidate accounting for
  the published SPARC anisotropy claims, stated at re-test grade."
  (The q = -1 filter row and the W-FLOW comparison printed with it.)
- Z-ANISO-CANDIDATE: leg-A p_A <= 0.005 with C5 co-requirement met
  AND the top-|leverage| position unit dropped (UMa block; then the
  single largest field galaxy) keeps sign and p <= 0.05. Grammar:
  "an anchored-leg dipole candidate at [amplitude] toward
  [direction +- cone]" — with the leg-F co-read and the fixed-axis
  world labels printed; NO new-physics noun.
- Z-ISO-FLOOR: leg-A AND leg-F p_A >= 0.05 and no fixed-axis
  co-read survives its family correction. Grammar: "both legs are
  isotropy-consistent; the measured floors are [power spec]; the
  published 0.37/0.25 claims are [replication grammar §6]; the F2
  discriminant's first execution bounds world-V's dipole channel at
  [W-VOID power row]."
- Z-MIXED: anything else — descriptive, each row with its own p and
  family correction, no attribution word.

## 9. Gates (sky-blind; each names what its failure vetoes — trap #11)

- GZ-1 engine identity: leg-A fit_deep from scratch reproduces the
  archived 10T central 65.36 to <= 0.05 km/s/Mpc (and leg F its 10S
  flow-era baseline to <= 0.2). FAIL -> STOP everything.
- GZ-2 coordinates: every leg member present in the CSV or named in
  the exclusion census; 6 spot-checks SPANNING classes (NGC / UGC /
  ESO / F-name / D-name / UMa member — trap #30) against the SIMBAD
  web page at < 30 arcsec. FAIL -> STOP position legs.
- GZ-3 pull machinery: (a) self-world pull |d_g| <= 0.005 dex when a
  galaxy's lgobs is REGENERATED from the parent model (shape-true);
  (b) shape-true injected la0 offsets {+0.05, -0.05, +0.15} dex
  recovered to <= 20% of the offset on 12 galaxies spanning depth
  and point-count (trap #30); (c) C15 flags printed. FAIL -> vetoes
  all pull-level legs (dipole, filters); hemisphere legs survive on
  their own estimator.
- GZ-4 dipole wiring: planted dipoles (25 draws, random axes, 2
  amplitudes) recovered within 1 SE of the plant; on W-ISO draws the
  permutation p is uniform (KS p >= 0.1, 200 draws). FAIL -> vetoes
  the dipole statistic.
- GZ-5 hemisphere wiring: duplicated-leg split (both halves = full
  leg) returns Delta_la0 = 0 bit-exactly; unpermuted labels
  reproduce the sky split. FAIL -> vetoes hemisphere legs.
- GZ-6 path equivalence: on the 10-per-world full-refit spot
  injections, the pull-level predicted hemisphere Delta regresses on
  the refit Delta with slope in [0.75, 1.25]. FAIL -> power claims
  ride full-refit rows only (disclosed).
- GZ-7 pool certificate: data/fitpool_gate.txt GATE PASS + 2-task
  spot re-check. FAIL -> serial, disclosed.
- GZ-8 Part-0 dependency: C11 executed and its tier-1.7 row printed
  before any Part-4 power number. FAIL -> power rows labeled
  UNLICENSED and the letter's floor clauses do not fire.

## 10. Credence map (pre-signed), downstream writes, never-quote

EVERY branch of §8 = HOLD 53 / HOLD 8. No world-table rows change.
The meter is untouched by construction (no primary refit; hemisphere
H0s are subset diagnostics). REGISTERED WRITES on close: (a) the
PREDICTIONS F2 dated append-only annotation (first execution:
amplitudes, floors, which world filters fired; NO flip); (b) ledger
row cos-10z-dipole (+ the Part-0 note on the 10T row); (c) the F
systematics section gains the adopted paragraph at the next paper
touch. NEVER-QUOTE (new): hemisphere or subset H0 values as meter
readings; "the sky is (an)isotropic" without grade + leg; any
fixed-axis p without its family correction; the flow-leg dipole as
new physics; Zhou/Chang "refuted" unless the §6 replication
arithmetic fired; leg-A world-V language beyond the W-VOID power
row. Inherited never-quotes stand.

## 11. Seeds, sizes, order

Seeds: perms 2727 (10,000 pull-level; 200 refit-level 4343); worlds
3131; C5 boots 5151; C11 = 10T streams tier-salted. Order: commit
this file -> gates GZ-1..GZ-8 (synthetic + regression only; commit
gate record) -> Part 0 C11 -> Part 1 census -> Part 4 worlds/power
-> Part 2 pull map -> Part 3 statistics -> letter -> blind GA half
committed pre-report -> fresh review session. Fits budget ~1,500
(pool-carried); wall-clock hours, tonight.

## 12. Amendment A1 (2026-09-27, pre-gates, pre-quote — no sky
statistic exists)

Caught at build time: the §6 "position permutation with UMa as one
exchangeable unit" is SIZE-INFEASIBLE — a 26-member block cannot be
exchanged with singleton blocks, so the registered null cannot be
constructed (trap-#16 family: a null that cannot run). CORRECTED,
same intent (the UMa block must move as one and carry its internal
correlation): the null for EVERY position statistic is the RIGID
ROTATION null — the entire position set is rotated by a uniform
random SO(3) element (10,000 draws pull-level, seed 2727; 200 draws
refit-level, seed 4343), so co-located galaxies stay co-located and
correlated pulls stay attached to their geometry; the statistic's
null distribution is its distribution over orientations. Fixed-axis
projections inherit the same rotation draws. Hemisphere-refit nulls
= uniformly drawn split axes with a min-side >= 8 rejection rule
(redraw; count printed; every sky axis satisfies it at the §12
census counts). Leg R's provenance stratification concern is
conditioned on automatically (rotation preserves the joint
provenance-pull-geometry structure). SUPPLEMENTARY DIAGNOSTICS (not
letter-bearing): the UMa-excluded singleton permutation (field
galaxies only) and the drop-UMa jackknife already registered in §8.

## 13. Amendment A2 (2026-09-27, pre-gates, pre-quote — no gate has
run, no sky statistic exists; operationalizations caught at build)

- (i) GZ-1's flow clause references a non-existent archive: leg B
  was published POWER-LIMITED and no flow-leg H0 baseline exists to
  reproduce. REPLACED: leg-F cold-start = warm-start fit_deep(BE)
  identity to <= 0.2 km/s/Mpc in H0-equivalent (the 10T cold=warm
  pattern). The leg-A clause (65.36 +- 0.05) is untouched.
- (ii) GZ-2 spot-checks: single-route (NED-only) rows are checked
  against the resolving service's own page — SIMBAD cannot resolve
  them by construction; the spot-check set still spans classes and
  includes at least one NED-only F-name.
- (iii) GZ-3(b) recovery bar was physics-blind: a thin galaxy whose
  own profile width sigma_g exceeds the injected offset cannot
  recover it to 20%. REPLACED: |recovered - injected| <= max(0.2 x
  |offset|, 1.0 x sigma_g), per galaxy; the 12-galaxy set still
  spans depth and point count.
- (iv) Part-4 detection granularity pinned: 400 rotations per rep;
  "p <= 0.005" detection = the rep's statistic ranks above all but
  <= 2 of its own 400 rotations (granularity disclosed with the
  power table).

## 14. Amendment A3 (2026-09-27, post-gates-RUN-1, pre-sky — all
four catches are the instrument catching itself; run 1 preserved as
data/stage10z_gates_r1.txt; NO sky statistic exists: GZ-1's parents
are published baselines and no pull, dipole or hemisphere number was
computed on sky data)

- (i) THE A1 ROTATION NULL IS VACUOUS FOR AMPLITUDES (GZ-4 fired as
  designed): a rigid rotation maps the fitted dipole exactly A ->
  R.A, so |A| is rotation-INVARIANT and its "null" is float-noise
  tie-breaking — trap-#16 family, second occurrence in this prereg
  (A1's cure carried the disease for the amplitude statistic).
  REPLACED for ALL pull-level statistics (free amplitude, fixed-axis
  projections, q-profile filters): the UNIT-PERMUTATION null. The
  UMa members aggregate to ONE unit (inverse-variance mean pull,
  sigma_unit^2 = 1/sum(1/sigma_g^2); unit position = normalized
  inverse-variance mean direction; q-profile design vectors
  aggregated the same way); every other galaxy is a singleton unit;
  units are then EQUAL-STATUS exchangeable objects and the null
  permutes (pull, sigma) pairs across unit position-slots (10,000
  perms, seed 2727; Part-4 reps use 400 perms each, superseding
  A2-iv's "rotations" wording at the same granularity). s_pop is
  estimated at UNIT level (aggregate first, then moments). Sky
  statistics are computed on the same aggregated units — statistic
  and null share one estimator. This also discharges the ORIGINAL
  §6 intent (UMa as one exchangeable unit) at equal sizes.
  HEMISPHERE-REFIT nulls are unaffected (random split axes carry no
  invariance degeneracy; an axis assigns the UMa clump whole by its
  geometry).
- (ii) GZ-2 run 1 typed reference coordinates from memory into the
  verifier — 3 of 6 were wrong while the CSV's two-database
  agreement stood (the never-retype rule applies to verifiers;
  trap #23). REPLACED: reference positions are FETCHED at gate time
  from a third resolver route (Sesame backends, fallback order
  VizieR -> SIMBAD -> NED, backend printed per name; single-route
  rows are thereby join-integrity-grade checks, disclosed). Bar
  unchanged (< 30 arcsec).
- (iii) GZ-3 run 1 warm-carried (dv, dml) across the la0 grid —
  scan-direction hysteresis biased self-world pulls to −0.016 (the
  10W zero-re-init lesson, now found inside the pull profiler).
  FIXED: cold-start per grid point, alternate to |d obj| <= 1e-9
  (max 25 rounds). Bars unchanged.
- (iv) GZ-7 wiring: the pool engine's member key is 'BE', not 'be'
  (KeyError at the spot re-check; wiring only, no bar content).

## 15. Amendment A4 (2026-09-27, post-gates-RUN-2, pre-sky; run 2
preserved as data/stage10z_gates_r2.txt; still no sky statistic)

GZ-2's 30-arcsec bar was set at point-source grade for a gate whose
failure mode lives at arcminutes-to-degrees. Run 2 (with A3-ii live
references) measured the natural cross-database CENTROID scatter of
big nearby disks: NGC3198 32.3 arcsec and UGC07524 (= NGC 4395, a
~13-arcmin LSB disk) 57.2 arcsec against the VizieR third route,
while every true wrong-object catch in run 1 sat at 275-6557 arcsec.
BAR CORRECTED: 30 -> 120 arcsec, matching the CSV's own two-route
cross-gate. Safety argument: a 120-arcsec position error is 0.03 deg
on the sphere — nil against hemisphere and dipole geometry — and
positions are the DESIGN side of every statistic, so loosening this
bar cannot manufacture sky signal. The join-integrity purpose is
unchanged and run 2 already demonstrates the gate firing correctly
on true errors (run 1) and only on centroid conventions here.

## 16. Registration-time feasibility census (fit-free, disclosed)

What sky-side information existed when these bars were signed:
coordinates and counts ONLY (scratchpad feas10z.py; no pull, dipole,
hemisphere or contrast statistic was computed). Coverage moments
|<n>| = 0.643 (leg A) / 0.529 (leg F, N = 71 — the 10V flow census) /
0.587 (leg R, N = 149). Hemisphere counts (plus/minus): leg A — CMB
61/17, Zhou 67/11, Chang 62/16, Migkas 13/65, CF4flow 10/68; leg F —
CMB 46/25, Zhou 53/18; leg R — Zhou 120/29. UMa block (26, l
138.5-155.4, b 60.1-71.7) is all-in-plus on CMB/Zhou/Chang for legs
A and R. Depth medians: leg A 9.0 Mpc (max 69), leg F 21.3 (max
128), leg R 16.9. Consequences already encoded above: Migkas and
CF4flow axes are projection co-reads ONLY (never hemisphere refits);
the permutation nulls price the lopsided coverage by construction;
the leg-A D-weighted (world-V) filter has a short lever arm — its
honest power lands in the §7 spec, not in a promise.

## 17. Dated post-round annotations (2026-09-28, Round 53; append-only
— nothing above is edited; the operative letter is
data/stage10z_verdict.txt)

- (C5) THE §16 UMa BOX IS PROSE, NOT THE OPERATIVE BLOCK. The
  operative block is ISUMA = (SPARC f_D == 4), 26 members all at
  D = 18.0 Mpc. Three block members (NGC3972, NGC4157, NGC4183) lie
  just OUTSIDE the §16 box on 0.03-degree edges, and NGC3992 (= M109,
  the dominant UMa cluster galaxy, f_D = 5, D = 23.70) lies INSIDE
  the box as a separate singleton unit. Materiality: nil (all on the
  plus side of every fired split; the IVW aggregation is
  weight-exact). Recorded because the box wording could mislead a
  reader reconstructing the block.
- (C6) THE LETTER GRAMMAR LEFT A MULTIPLIER UNASSIGNED, AND THE
  BRANCH SET WAS NOT CALIBRATED AGAINST ITS OWN FIRING PROBABILITIES.
  §6 enumerates the co-read family ×8 (6 projections + 2 filters) and
  assigns the three hemisphere refits NO multiplier; §8's ISO-FLOOR
  clause turns on that unassigned multiplier (×3 → Z-MIXED, a fold
  ×11 → Z-ISO-FLOOR). Under isotropy and independence, P(at least
  one of 11 registered co-reads lands under 0.05) = 1 − 0.95^11 =
  0.43 (lower with the co-reads' correlations — the Zhou and Chang
  axes are 9.8 degrees apart), so the §1 branch priors (ISO-FLOOR
  ~55%, MIXED ~20%) were mis-calibrated: MIXED was close to certain
  by construction. DESIGN RULE going forward (trap-#31/#33
  extension): every co-read class carries an explicit multiplier at
  registration, and every letter branch gets P(fire | isotropy)
  computed from the registered family BEFORE the sky is read. The
  exact W-ISO branch-set scoring for THIS stage is booked to the
  successor prereg (this stage did not archive per-rep co-read maps).
- (C9) THE LEG-R TRAP-#34 PRINT COMPARES TO THE WRONG WORLD. The sky
  read's line "leg R: sky pull SD 0.2911 vs world-realized A-ISO
  0.2161" uses the leg-A world (code: tag != 'F' selects ISO_A). The
  correct comparator is the leg-R world pilot (realized SD 0.2623,
  data/stage10z_diag.txt), giving +11%, not +35% — and leg R's
  UNCENSORED pull SD (0.2340, EDGE rows removed) is BELOW its own
  world. The excess everywhere is the grid-censored pulls (verdict
  ROW 6), not broad-band overdispersion.
- (C10) AMENDMENT A4 IS NOT INDEPENDENTLY PRE-QUOTE. Its text (GZ-2
  bar 30 → 120 arcsec) entered in commit e3172a3 TOGETHER with the
  run-3 gate record that passes under the new bar. The substance is
  accepted (measured centroid conventions of extended disks;
  design-side; 0.03-degree scale cannot manufacture sky signal), but
  the protocol claim "each amendment pre-quote with failed runs
  preserved" holds only for A1–A3. NEW STANDING RULE: an amendment
  that changes a bar is committed ALONE, before the run it governs.
