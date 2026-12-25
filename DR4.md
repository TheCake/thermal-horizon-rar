# DR4.md — the Gaia DR4 day-one plan (v2, 2026-08-12)

**STATUS: ADOPTED 2026-08-12** (the author's free-hand session). Supersedes the
2026-08-06 v1 in place (v1 = git history). Produced by an adversarial red-team
round (findings F1–F18, report REVIEW-DR4-OPUS.md, uncommitted per convention)
plus a build session that dry-ran the day-one ADQL against the live DR3 archive
(11/11 probes) and verified the DR4 facts against ESA at source; reviewed in
full and merged by the main session.

**Nothing in this file is pre-registered.** Every threshold below is marked
**PROPOSED** and requires its own pre-registration commit, with bar-locking, in
advance of 2026-12-02. The red team's finding F4/F5 was precisely that DR4.md
claimed bars existed where they did not; this draft does not repeat that.

**No credence numbers are invented here.** The credence map (§9) is a skeleton
with empty outcome cells. Signing it is a DEDICATED pre-DR4 session task (it
gates every pre-registration commit and must land well before 2026-12-02); it
was deliberately NOT signed in the adopting session, which was at the end of a
long multi-arc day — pre-signing deserves fresh judgment, not leftover budget.

---

## 1. What this document is

DR4.md's purpose was to freeze WHAT gets tested, in WHAT order, so the first
week is mechanical. The red team's verdict was that the frozen list is
day-one executable for **zero of eleven** rows as written, and that its largest
single omission is the one thing DR4 uniquely delivers: a **direct measurement
of the hidden-companion population** that the whole binary chapter currently
infers photometrically.

This revision therefore does four things.

1. Puts the companion census first, as **Test 0** (F8), with its
   false-positive calibration requirement (F9).
2. Separates **Gaia-native** tests from **DR4-era, non-Gaia** tests (F2), and
   marks one row **NOT-GAIA-FEASIBLE** with the arithmetic attached (F3).
3. Gives every surviving Gaia-native row an exact table/column list, an ADQL
   sketch dry-run against DR3, a named statistic, and a PROPOSED bar (F4, F10).
4. Adds the guards the program's own standing rules require and the frozen plan
   omitted: the sky-blind firewall (F5), the solution-heterogeneity
   stratification (F7), the trap-#26 known-outcome scoring (F11), the loader
   identity regression (F16), and the credence-map skeleton (F14).

Companion artifacts produced with this draft:

- `calcs/dr4_dryrun_adql.py` — the day-one ADQL, dry-run against the public
  Gaia DR3 TAP service (11 probes, all returned).
- `data/dr4_dryrun_adql.txt` — the banked query text with DR3 row counts as the
  day-one regression target.

---

## 2. External facts, verified against ESA (2026-08-12)

Where ESA and the red team differ, **ESA is followed** and the difference is
noted.

| Fact | Value | Source |
|---|---|---|
| Release date | **2 December 2026** | [ESA DR4 page](https://www.cosmos.esa.int/web/gaia/data-release-4) |
| Data span | 25 Jul 2014 10:30 UTC → 20 Jan 2020 22:00 UTC, **66 months (5.5 yr)** | [ESA DR4 content](https://www.cosmos.esa.int/web/gaia/dr4) |
| Total volume | ~400 TB | ESA DR4 content |
| Sources processed | ~2.8 × 10⁹ | ESA DR4 content |
| `gaia_source` | **2,000,033,276 rows, 586 GB** — the *high-quality subset*, "high-quality astrometry and high-quality photometry" | ESA DR4 content |
| Model consolidation | `gaia_source` parameters are "consolidated from several different processing modules such that the best-suited model has been applied for a given source (e.g. a binary-star model instead of the default single-star model as was the case in Gaia DR3)" | ESA DR4 content (verbatim) |
| All-source tables | `all_source_astrometry` (610 GB), `all_source_photometry` (755 GB), `all_source_rvs` (28 GB), `all_source_flags` | ESA DR4 content |
| NSS | **10 tables**, named ones include `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_resolved_pair`, `nss_multiple_orbits`, `nss_masses`, `nss_non_linear_spectro`, `nss_multiplicity`, `nss_vim_fl`, `optical_pair` | ESA DR4 content |
| Epoch data | `epoch_astrometry` **62 TB**, `epoch_photometry` 7.2 TB, `epoch_photometry_ccd` 23 TB | ESA DR4 content |
| RVS | `rvs_mean_spectrum` 1.8 TB, `rvs_epoch_spectrum` 49 TB, `rvs_epoch_parameters_single/_double` | ESA DR4 content |
| RUWE | **not listed on the DR4 content page** | ESA DR4 content |
| DR3 NSS false positives | A software error found *during DR4 epoch-astrometry validation* invalidated four DR3 `nss_two_body_orbit` astrometric-orbit solutions: `4698424845771339520` (WD 0141-675), `5765846127180770432` (HIP 64690), `522135261462534528` (54 Cas), `1712614124767394816` (HIP 66074); three corresponding `binary_masses` rows are void. `gaia_source` parameters for all four remain valid. | [DR3 known issues](https://www.cosmos.esa.int/web/gaia/dr3-known-issues) |
| Residual images | new DR4 product, ~7 × 10⁶ sources | [ESA IoW 2025-12-18](https://www.cosmos.esa.int/web/gaia/iow_20251218) |
| Content detail | ESA states further specification (source counts per product) was expected end of June 2026; the content page is still partly a placeholder | ESA DR4 pages |

### 2.1 ESA-vs-red-team discrepancies found

- **Agreements (verified, not merely repeated):** the release date; the ~2.8 ×
  10⁹ / ~2 × 10⁹ / ~400 TB figures; the model-consolidation sentence *verbatim*;
  the absence of RUWE from the content page; the ten NSS tables; epoch
  astrometry; and the four-source DR3 NSS false-positive class. F7, F8, F9 and
  F15's date premise all survive external check.
- **Addition the red team missed, and it matters.** ESA publishes the four
  **`all_source_*` tables** alongside `gaia_source`. `gaia_source` in DR4 is
  **not** the catalogue — it is a **quality-selected 2.0 × 10⁹ subset of 2.8 ×
  10⁹**. Which of the two is our parent sample is therefore a *day-one
  pre-commitment*, not a detail, because the quality selection is correlated
  with binarity — the single nuisance the whole Paper-1 result is exposed to
  (7J). See §6.1. `all_source_flags` is also the most likely home of the
  applied-model flag that F7 needs.
- **Numbers in circulation that do not match the content page.** Secondary ESA
  text states "all ~2.5 billion sources will be published" with no quality
  filtering. The content page's own figures (2.8 × 10⁹ processed, 2.0 × 10⁹ in
  `gaia_source`) are taken as authoritative here; the 2.5 × 10⁹ figure is
  flagged as unreconciled and is not used in any yield estimate.
- **Measured, not quoted.** DR3 `nss_two_body_orbit` has **443,205** rows and
  `nss_acceleration_astro` **338,215** rows (measured this session, Q7/Q8 —
  see §4.2). Figures near 800k that circulate for "DR3 NSS" count all NSS
  solution products together, not this table.
- **Not verifiable today.** Whether DR4 publishes RUWE or a named analogue,
  whether the applied-model flag is exposed in `gaia_source` or only in
  `all_source_flags`, and the DR4 proper-motion improvement factor are all
  **unknown until the DR4 data model is published**. Every use of them below is
  conditional and labelled.

---

## 3. Timeline, and the F15 collision

The circulation priority is standing and is the author's call, not this
document's: **P1/P2 to arXiv before 2026-12-02 OUTRANKS the DR4 queue.**

| Date | Item | Owner | Blocking? |
|---|---|---|---|
| — | GitHub repo visibility flip (`thermal-horizon-rar` still answers 404 anonymously; all three papers cite its URL) | author (a click) | **YES** — blocks circulation, which outranks DR4 |
| when published | Read the DR4 **data model**, **known issues**, astrometric-solution description, NSS validation papers; pre-commit the error convention and the strata definition *from the documentation, before any kinematics* | main session | YES for every meter |
| 2026-11-01 | **DATE GATE (PROPOSED).** If `papers/note_pair_errors.md` and P1/P2 are not public by this date, the DR4 day-one queue reorders behind them. | author | — |
| 2026-12-02 | DR4 release | ESA | — |
| release + 0 | Documentation read, manifest audit, loader identity regression (§8.4). **No sky likelihood.** | main session | YES |
| release + days | Test 0 (§4), then the Gaia-native queue (§5) | main session | — |

**Rollback rule (PROPOSED, absent from DR4.md).** If DR4 slips, or ships
partially, or ESA amends the release post-launch: the manifest six-gate audit
(stage9h) re-runs, every affected stage re-runs, and no verdict letter written
against the pre-amendment release is quoted without the re-run. A partial
release is treated as a *different dataset*, not a delayed one.

**Compute reality (F18).** The 7J-z cube batches ran ~4 h GPU each; the arm
suite ~91 min. A sample larger by a factor N scales those roughly linearly in
the likelihood evaluation. A first-week claim on Test 3 (§5.3) is a **compute
claim** and must carry its own wall-clock forecast before it is scheduled.

---

## 4. TEST 0 (NEW, FIRST) — the NSS companion census

*Red-team F8: this is the collapse of the measurement's largest degeneracy, and
it is available day one from published tables with no modelling. It is not in
DR4.md at all.*

### 4.1 The question it answers

The entire binary chapter's dominant systematic is the **undetected companion
population**. Everything the program knows about it is a *photometric*
inference from overluminosity: the 7J→7J-z→7J-z2c chain, the retracted Part-A
scale (correction #18), the within-pair common-mode ρ ≈ +0.47, the v2c host
rate **0.29–0.32 per component**, the twin-heavy q-table (twin-convention host
≈ 0.23), and the *kinematic* preference of **~0.10–0.15**. The fork this feeds
is the operative one: **α_marg = 0.74/0.70 at +23.8/+23.2** versus **α_marg =
0.00** in the forced-multiplicity world, with the fifth-move exposure alive
(7J-z7: MATERIAL 4/4) and the exposure contained only by the census pair
(band = 9, cliff = 2; 7J-z8 rejects the twin-forced world at 5.5 × 10⁻¹⁴).

DR4 replaces that inference with a measurement over the period range that
dominates the wobble budget.

### 4.2 Tables and columns

**Primary (per component of every pair):**

| Table | Columns |
|---|---|
| `gaiadr4.nss_two_body_orbit` | `source_id`, `nss_solution_type`, `period`, `period_error`, `eccentricity`, `eccentricity_error`, `significance`, `mass_ratio`, `mass_ratio_error`, `a_thiele_innes`(+`b,f,g,c,h` and errors), `goodness_of_fit`, `astrometric_n_good_obs_al`, `flags`, `bit_index` — **all 77 DR3 columns enumerated in `data/dr4_dryrun_adql.txt` (probe Q9)**; the DR4 column set must be re-verified against the DR4 data model |
| `gaiadr4.nss_acceleration_astro` | `source_id`, acceleration terms and significances — the long-period companions that never close an orbit inside the baseline |
| `gaiadr4.nss_resolved_pair`, `nss_multiplicity`, `nss_masses`, `optical_pair` | disambiguation: which "companions" are resolved, which are catalogue artifacts |
| `gaiadr4.gaia_source` | `astrometric_excess_noise`, `astrometric_excess_noise_sig`, `ipd_frac_multi_peak`, `ipd_gof_harmonic_amplitude`, `phot_bp_rp_excess_factor`, `phot_g_mean_mag` |
| `gaiadr4.all_source_flags` | the applied-astrometric-model flag (see §6.1) and any RUWE analogue |
| `gaiadr4.epoch_astrometry` | per-epoch along-scan residual summaries, **source_id-list-driven server-side only** (62 TB; never bulk) |

**DR3 measurements banked as the regression target** (this session, `data/dr4_dryrun_adql.txt`):
`nss_two_body_orbit` = **443,205** rows; `nss_acceleration_astro` = **338,215**
rows; in a 28.3 deg² test patch at ϖ > 5 mas, **5** of 1,064 sources carry an
NSS orbit (≈ 0.5%). The DR4 rate must exceed this by a large factor for the
census to bite; **if it does not, that is itself the day-one result** and must
be reported as such rather than absorbed.

### 4.3 ADQL

Probe **Q10** in `calcs/dr4_dryrun_adql.py` is the cross-match grammar,
dry-run and returning. The day-one form joins the *pair table* (built by Q4)
to the NSS tables on `source_id`, once per component, producing a per-pair
4-state flag (neither / primary only / secondary only / both).

### 4.4 Statistic

1. The **measured companion rate per component**, `f_NSS`, in the wobble-relevant
   (q, P) window, with its **detection efficiency surface** ε(q, P, G, ϖ) — the
   rate alone is not the object; the program's round-10 lesson is that scalar
   conversions between differently-weighted moments are a trap, so the
   **(q, P) resolution function is passed, never a scalar**.
2. The **7J-z marginal re-run conditioned on the flag**, not marginalized over a
   prior: `f_comp` becomes a conditioning variable on the flagged stratum and a
   (much smaller) marginalized nuisance on the unflagged one.
3. A **companion-free stratum**: pairs with clean epoch residuals and no NSS
   solution in either component — the sample the α measurement has never had.
4. The standing cross-check: the census pair **(band = 9, cliff = 2)** recomputed
   in the companion-free stratum.

### 4.5 PROPOSED bars — *require pre-registration commit before DR4*

> **Annotation 2026-12-02.** The interval bars below (0.20 and 0.26) are
> registered as written in §9A.3, with one condition added there that can only
> withhold a letter: the rate is quoted in two conventions and a letter needs
> both. The power gate is registered in form in the same place.

> **PROPOSED (not registered).** Report the completeness-corrected per-component
> host rate as an **interval, not a verdict word** (F8's explicit instruction).
> Pre-registered letter clauses to be locked in advance, e.g.:
> - the 90% interval lies **below 0.20** ⇒ the kinematic anchoring (~0.10–0.15)
>   is corroborated and the photometric 0.29–0.32 is the over-attributed one;
> - the 90% interval lies **above 0.26** ⇒ the photometric anchoring is
>   corroborated and the fifth move fires on its own terms;
> - otherwise **UNRESOLVED-CARRIED**, and the α fork stays open.
>
> **PROPOSED power gate:** the census may not be read unless the detection
> efficiency ε over the wobble-relevant (q, P) window exceeds a pre-stated floor
> on injected mocks; below it the stage STOPs with the firewall intact (§8.2).
>
> **PROPOSED trap-#11 clause:** each gate names, at pre-reg time, which clause
> of which letter its failure vetoes. A gate that vetoes nothing is labelled a
> diagnostic and cannot carry the letter (trap #24).

### 4.6 Mandatory false-positive calibration (F9)

The companion flag becomes a **conditioning variable**, so an uncalibrated
false-positive mode biases α in an unknown direction. Required before any
conditioning:

- read the DR4 **known-issues** page and the NSS validation papers on day one,
  before any cross-match;
- calibrate the flag's **false-positive rate and completeness** against the
  **redundant validator set** — the resolved-companion population, the
  photometric δ-channel already built at 7J-z2c, and the acceleration solutions
  — never a single hand-built cross-check (**trap #24**);
- carry the four named DR3 false positives (§2) as the known template of this
  failure mode;
- **standing clause:** any ESA post-release amendment triggers a stage9h
  manifest re-audit and a re-run.

---

## 5. The Gaia-native queue

Order rationale unchanged in spirit: instrument-level first, then paper-level,
then theory-facing. But **Test 0 precedes all of them**, and nothing runs before
the §8 guards pass.

### 5.1 Test 1 — P9, the width-object discriminator (instrument-level)

**Registered form:** PREDICTIONS.md §C P9 (immutable). Quoted, not altered.

**Staleness restatement required (F12).** P9 was registered against a
*monolithic* sq = 0.2 and a chase at P(f_pm = 3.0) = 0.54/0.97. Since
registration: 8Z/9A/9D/9E/9J dissolved the monolith into the **RUWE dose curve**
(Q1 ≈ 0 width, Q2/Q3 ≈ 0.1), and **9L landed NOISE-REAL** — pair velocity errors
≈ 2× formal at 0.2–2 kAU, **quality-independent**, which partly pre-decides the
error branch in-sample. The two branches must therefore be restated in
**per-stratum dose-curve language**, with the DR4 strata **re-derived** (§8.1),
and the decision tree phrased against the **two-sided upper limit** headline
(α ≥ 0.5 excluded on clean strata; α ≲ 0.3–0.5 allowed; α = 0 not excluded), not
the retired 0.68–0.74 operative band.

**Tables/columns.** `gaia_source` (or `all_source_astrometry`, per §6.1):
`source_id, ra, dec, parallax, parallax_error, parallax_over_error, pmra, pmdec,
pmra_error, pmdec_error, pmra_pmdec_corr, phot_g_mean_mag`, the RUWE analogue,
`astrometric_params_solved` **and the applied-model flag**;
`radial_velocity`, `radial_velocity_error` for the perspective correction (4Q).

**ADQL.** Probes Q1/Q4 of `calcs/dr4_dryrun_adql.py` (dry-run, returning);
the `_pair_body` selection is the pair construction, the census probe is Q1.

**Statistic.** Per-stratum posterior of `f_pm` and per-stratum width, read in the
boost-free 0.2–2 kAU bin, **within a fixed solution type** (§8.1).

> **PROPOSED bars — require pre-registration commit before DR4.**
> - Error-tail branch: the f_pm posterior expectation falls to ≤ 1.4 × formal
>   **within every solution-type stratum** *and* the width term's posterior mass
>   below 0.05 exceeds a pre-stated fraction.
> - Astrophysical branch: the width term persists at ≥ 0.15 in at least the
>   cleanest stratum while f_pm normalizes to ≤ 1.4 ×.
> - **Artifact branch (new, F7):** a quench that appears only in the *mixed*
>   sample and not within a fixed solution type is an **artifact**, not the
>   error-tail branch, and vetoes the letter.
> - Every number quoted at **bootstrap grade** (9U/9V realization wall: ~31
>   nominal −2lnL units = +1.8σ), with between-draw estimator scatter measured
>   by control variates first (**trap #22**).
>
> **PROPOSED trap-#26 requirement (F11) — blocking, before any letter:**
> score **known-outcome worlds** through the P9 discriminator under
> **DR4-scaled errors**: the 8F-c `fc10` error-tail world and a matched
> `sq`-true astrophysical world, formal errors scaled by the forecast DR4
> factor. **If the two branches do not separate at bootstrap grade, P9 needs a
> different statistic before the data land, not after.** The specific worry is
> concrete: an f_pm sitting at "≈ 2× formal" against a formal budget that has
> itself shrunk by ~3× is not obviously the same object, and both branches may
> drift toward 1. Nobody has checked. (ROUND 39 / 10R: a statistic that scored
> AQUAL μ10/μ20 as SAFE when they fail at 3 × 10⁻¹⁶.)

### 5.2 Test 2 — the pair-error bound re-measurement

Same sample and columns as Test 1, restricted to 0.2–2 kAU. The prior
measurement is the RNAAS note's **2.1–2.3 × formal**, envelope floor **1.77**,
RUWE-quartile-flat. That is a *prior measurement*, **not a DR4 bar**.

> **PROPOSED bar:** the DR4 re-measurement is compared to the envelope
> [1.77, 2.52] as a pre-stated consistency interval per stratum; a value below
> 1.4 in every stratum is the error-tail branch of Test 1 and must agree with it
> — a disagreement between Test 1 and Test 2 vetoes both letters.

**F15 dependency:** the note should be public before DR4 lands, or the program
re-measures its own unpublished result.

### 5.3 Test 3 — the operative upper limit

The 7J-z marginal machinery on the DR4 catalogue, with the companion prior
**replaced by Test 0's conditioning variable**. This is the row Test 0 exists to
serve.

> **PROPOSED bar:** the α upper limit quoted as the **anchor curve**, primary,
> per correction #17 — labels are annotations. Bootstrap grade mandatory.
> **PROPOSED STOP:** not scheduled until its wall-clock forecast is written
> (F18); it is a 4 h-GPU-class batch per cube at EDR3 size.

### 5.4 Test 4 — the perpendicular ceiling census

> **Annotation 2026-10-30 (correction #24; PREREG-FIX24.md, stage11g).** The (band, cliff) pair statistic this section inherited from 7K-b compared a wide-only count (s ≥ 6 kAU; 9 and 2) with a model expectation summed over all four separation bins (86-86% / 83-83% of it from the excluded bins) and is RETRACTED. The DR4 test statistic is the matched one: the band count at s ≥ 6 kAU against the fitted model's expectation over the same range under the DR4 error model, with the overshoot count as a co-read. In EDR3 the fitted Newtonian cell expects 4.16-4.33 band pairs (observed 9, P(≥9) = 0.03) and 3.35-3.51 overshoot pairs (observed 2, P(≤2) = 0.32-0.35): a mild excess, no termination anomaly, companion-conditional in the direction OPPOSITE to the amplitude trade (fewer companions → a larger excess). The 'band/cliff ratio' cells of the credence-map draft are rewritten on this basis; the 7K-b and 11d numbers below are historical.


**F13 correction adopted: "~10× effective clean sample" is unsourced and is not
carried into this draft**, and "sharpens if real, dissolves if noise" is **not a
statistic** — a noise-driven band also grows with N.

The operative object is the self-defending **pair (band = 9, cliff = 2)**; the
raw count was retired ABSORBER-CONDITIONAL at 7K-b.

> **PROPOSED bar:** the **band/cliff ratio**, with the leakage null recomputed
> under DR4 errors and the pre-committed counts under each hypothesis stated
> before the read. The forecast yield must be computed from the EDR3 σ_v
> distribution under a stated DR4 improvement factor and printed **with its risk
> axis**, not asserted.

**Measured yield input available now.** The dry-run's full-sky pair-volume
estimate (§7) is the parent-population anchor for that forecast.

### 5.5 Test 5 — P7, the MI eccentricity signature (**rewritten, F6**)

**DR4.md's "eccentricity-resolved orbits" is wrong and is deleted.** Wide
binaries at 0.2–50 kAU have periods of 10⁴–10⁷ yr; DR4 NSS orbital solutions
cover periods within roughly the mission baseline. The program's eccentricity
information has always been **statistical**, through the v–r angle γ (3L/3N/4J)
and the radial-excess weight w_rad. DR4 improves the **precision of that 2D
statistic**, not the resolution of individual orbits.

Correct form: *improved γ and ṽ precision on a larger clean sample → re-run the
2D joint law × e machinery.*

> **PROPOSED bar:** the smallest α(s) step distinguishable at **bootstrap
> grade**, forecast from DR4-scaled errors against the **10O baseline of 35/200
> recovery of a −0.15 step** at Hwang-table grade. If the forecast does not beat
> that baseline by a pre-stated margin, the test is POWER-LIMITED and STOPs
> before the sky is read.

**One run, two registered rows:** the same instrument fires **P15 leg (i)**
(frozen-at-formation vs actively-pumped). Its registered kill (a) — e-distributions
shown actively pumped in a depth-tracking way — is a DR4-era clause.

### 5.6 Test 6 — P12, stream coherence (**added, F1**)

Registered 2026-08-11, Gaia-native, **absent from DR4.md**, and it is a
registered kill of the MI door's galaxy-scale leg. Data: Gaia stream members
(Pal 5, GD-1, Orphan) — astrometry plus RVs; the MG contrast class is Thomas+18
(arXiv:1709.01934, scout-grade, primary read owed).

**No instrument exists.** This row needs one built before DR4, or it will not be
a day-one item.

> **PROPOSED:** build the coherent-vs-local-field discriminator pre-release and
> score **known-outcome worlds** through it (trap #26) before any letter. No
> numeric bar is proposed here; the instrument does not exist yet.

### 5.7 Test 7 — P8 / P16, the ladder rungs

Listed for the DR4+/LSST era at population grade. 6L already measured that the
deep arm of 153 galaxies cannot read the c₃⁺ rungs; the binary rungs are P8's
DR4+ note. **Carried as a listed row with no day-one work**, so it is not
silently dropped again (F1).

### 5.8 P10 — the ambient-l2 amplitude (**added as an explicitly NON-DISCOVERY row, F17**)

P10 is the only registered row carrying an explicit numeric DR4 threshold, and
it was missing. It is added **with its bad news attached**, per F17:

- **σ_S = 0.02, the registered coarse discovery channel, is DEAD** at the
  mechanism's own derived amplitude. 10Q/ROUND 36 derived **e_a = 0.234 central,
  envelope [0.159, 0.388]** (matched-solve co-quote 0.268); S_max at the
  hi-envelope is **0.011 < 0.02** everywhere. **Revival requires e_a ≥ 0.662 =
  ×1.7 the hi-envelope.**
- The surviving channel is **σ_S ≈ 0.005**, and it is **edge**: central 0.0056
  — which ROUND 37 disclosed is the **convention-family maximum**, nominal
  convention ~0.002 — with a frozen-draw average of 0.0039.
- **This is not a κ = 1 crossing test.** 10N/ROUND 33: at detectable amplitude
  the response is a κ-**plateau** (S(1)/S(0.6) = 1.09); the detectable and
  diagnostic regimes are **mutually exclusive**.
- 10O/ROUND 34: any P10-amplitude cloud must be **frozen, τ_c ≳ 2.5 Gyr** — the
  derived cloud satisfies this automatically (×33).

**Coverage check owed before any effort is budgeted.** P10's instrument is an
**ambient-tide-correlated (R_gal / Z-height) split** in the transition window
x ∈ [0.5, 1.2]. Within the parallax-limited wide-binary volume there is very
little ambient contrast to split on — the same geometry that kills P4 (§6.2).
Scoping arithmetic (§6.2) gives ≲ ±10% in the radial term over the reachable
volume, with the vertical term adding, never subtracting.

> **PROPOSED:** run the P10 split-axis coverage check as a short arithmetic
> stage **now**, exactly as F17 asks. If the reachable ambient contrast cannot
> produce a split at σ_S ≈ 0.005, say so **in the plan**, not in December.
> No bar is proposed here until that check runs.

---

## 6. Reclassified rows

### 6.1 The parent-sample pre-commitment (blocking, all tests)

DR4's `gaia_source` is a **quality-selected 2.0 × 10⁹ subset** of 2.8 × 10⁹
processed sources; the complete astrometry is in `all_source_astrometry`. The
quality selection is **correlated with binarity**. This must be pre-committed
before any kinematics, with the choice and its selection bias stated:

- **(a) `gaia_source` only** — cleaner, but binarity-selected; the bias must be
  named in every downstream claim; **or**
- **(b) `all_source_astrometry`, stratified** — complete, but heterogeneous.

*(This item is not in the red-team review; it follows from the ESA content page.)*

### 6.2 P4 — the weak-ambient pair: **NOT-GAIA-FEASIBLE** (F3)

P4 is registered (PREDICTIONS.md §C) and stays registered, unaltered. What
changes here is its **data requirement**, written down with numbers, as 10I/10K
did for P2.

The scoping arithmetic (inputs stated; this is **not** a stage and is not
quotable until one runs):

| Quantity | Value | Source of the number |
|---|---|---|
| P4's requirement | binaries at ambient **e_N ≈ 0.4 a₀** (Δp ≈ 0.025) | PREDICTIONS.md P4 |
| Pipeline precision cut | σ_v < 0.03 km s⁻¹ | Paper 1 Table 1 |
| ⇒ EDR3 parallax floor | ϖ > 5 mas (**200 pc**) | Paper 1 Table 1; σ_v = 4.74 σ_μ/ϖ |
| DR4 baseline gain | 66 months vs EDR3's 34; σ_μ ∝ T^(−3/2) ⇒ **×2.7**, more with calibration gains — call it **×2.7–4** | ESA DR4 span; **conditional, unverifiable until the data model** |
| ⇒ DR4 reach at fixed σ_v | **540–800 pc**, ϖ > ~1.25–1.85 mas | linear in the pm gain |
| Solar-radius ambient | g ≈ V_c²/R₀ = (233 km/s)²/8.12 kpc = **2.17 × 10⁻¹⁰ m s⁻²** total; Newtonian g_ext = **1.2 a₀** after RAR inversion | 3S/3T |
| Radial contrast over ±0.8 kpc | flat curve ⇒ g ∝ 1/R ⇒ **∓9.8%**, i.e. e_N ∈ ~[1.09, 1.33] a₀ | arithmetic |
| Vertical term at \|z\| = 0.5 kpc | K_z = 2πGΣ ≈ **4.4 × 10⁻¹¹ m s⁻² = 0.36 a₀**, and it **adds** | Σ(\|z\|<0.5) ≈ 50 M⊙ pc⁻² |
| ⇒ off-plane pairs | sit at **higher**, never lower, ambient | arithmetic |
| To reach e_N = 0.4 a₀ | requires **R_gal ≳ 24 kpc** (factor-3 drop on a flat curve) or the halo | arithmetic |

**Conclusion (F3, confirmed by this arithmetic).** The ambient axis P4 needs
**does not exist in the volume where P4's own precision cut can be met**, in DR4
or DR5. The achievable lever arm is ~±10%; P4 needs a factor ~3.

This is exactly the **9V standing design check** — *verify y-coverage overlaps
the discriminating window before designing any tail/p/r instrument* — which
DR4.md skipped.

> **PROPOSED disposition:** either (a) **retire P4 from the day-one list with
> the number attached**, or (b) redesign it as a **low-precision, large-volume**
> statistic with a different likelihood, a different bar, and a new
> pre-registration — admitting the precision trade explicitly. Annotate P4 in
> PREDICTIONS.md with its measured data requirement (annotation only; the
> registered form is immutable). **This draft recommends (a).**

### 6.3 Moved out: DR4-era, non-Gaia (F2)

PREDICTIONS.md uses "DR4-era" as a **chronological** marker meaning "future,
better data of whatever kind". DR4.md read it as *the Gaia DR4 dataset*. These
rows are not Gaia tests and belong in a separate `DATA-ERA.md` (or a non-Gaia
section):

| Row | Why it is not a Gaia test | The actual data requirement |
|---|---|---|
| **P2** — environmental ordering (**strike-bearing**) | a *galaxy* tail-index ordering p(e_N); Gaia DR4 publishes no external-galaxy rotation curves | open arm: **density-field-selected (true void) galaxies with y ≳ 1 kinematic coverage** (10I); closed arm: **low-g_bar kinematics in genuinely dense environments** (10K) |
| **P6** — the γ discriminator | the 4Y/7C anchored subsample is Cepheid/TRGB-anchored **SPARC galaxies at Mpc distances**; Gaia measures Milky Way parallaxes | anchored-distance external-galaxy RCs with explicit non-circular modelling; IFU |
| **P1** void annotations | void asymptote / r-meter needs void-galaxy kinematics | density-field-selected void RCs with y ≳ 1 (9V feasibility close) |

**Why this matters more than tidiness (F2's own point).** P2 is the
**strike-bearing** row: DR4.md books "failure = REAL strike, pre-stated" against
a dataset that can produce neither outcome. The realistic failure mode is worse
than doing nothing — an underpowered environment split on whatever DR4-adjacent
sample is at hand returns a null, and a real strike is collected from an
instrument with no power. That is the 10I/10K pattern the program spent two
stages learning to avoid.

### 6.4 What does NOT get run (F18)

Stated explicitly, because a plan that lists only things to do is half a plan:

- **No** eccentricity-resolved wide-binary orbit fitting (does not exist, §5.5).
- **No** environment-ordering test on a Gaia sample (§6.3).
- **No** γ-discriminator work on Gaia data (§6.3).
- **No** P4 weak-ambient tail read at σ_v < 0.03 km s⁻¹ (§6.2).
- **No** σ_S = 0.02 P10 discovery claim (§5.8 — the channel is dead).
- **No** bulk `epoch_astrometry` pull (62 TB; source_id-list-driven only).
- **No** transfer of the 9J RUWE dose curve to DR4 — it is re-derived or not used.

---

## 7. Data access (F10)

**No community DR4 wide-binary catalogue will exist on day one.** EDR3 was
released 2020-12-03; the El-Badry/Rix/Heintz catalogue the entire pipeline
consumes appeared months later. The day-one state is 2.8 × 10⁹ sources, ~400 TB
of products, a loaded archive and per-query row limits.

**Dry-run executed, 2026-08-12** (`calcs/dr4_dryrun_adql.py`,
`data/dr4_dryrun_adql.txt`): **11/11 probes returned** against
`https://gea.esac.esa.int/tap-server/tap` in 9.5 s wall clock. The ADQL grammar
works: a self-join pair construction with parallax consistency, a
separation window mapped through the parallax, and an El-Badry-style proper-motion
ceiling.

**Full-sky pair-volume estimate.**

| Patch | Position | Pairs | Density | Full-sky |
|---|---|---|---|---|
| A | (150.0, +10.0), r = 3° (28.3 deg²), l ≈ 228, b ≈ +47 | 54 | 1.91 deg⁻² | 78,787 |
| B | (100.0, +10.0), r = 3° (28.3 deg²), l ≈ 204, b ≈ +12 | 57 | 2.02 deg⁻² | 83,164 |

**Bracket: 7.9 × 10⁴ – 8.3 × 10⁴ pairs** at ϖ > 5 mas, s ∈ [0.2, 50] kAU, on DR3
astrometry, **before** the main-sequence and chance-alignment cuts.

**Cross-check, and it lands.** Paper 1 Table 1 reaches **74,502 pairs** at the
same parallax and separation window *after* the main-sequence cut, from the
El-Badry catalogue. Our independent ADQL, which does **not** apply that cut,
returns 79k–83k — larger by the right amount in the right direction. The
grammar reproduces the parent-population scale.

**Risk axis shipped with the number** (standing rule):

- two cones only; the true distribution is latitude- and crowding-dependent, so
  this is a bracket of two samples, **not a confidence interval**;
- no chance-alignment subtraction — the 4I `R_chance` ladder is not applied;
- edge truncation: pairs straddling the cone boundary are lost (perimeter
  annulus ≈ 4.6% of area, partial loss within it ⇒ deficit ≲ 2%);
- the DR4 yield scales with the reachable volume (~f³ in the pm-improvement
  factor f) **only if** the magnitude and main-sequence cuts do not bind. **F13
  stands: compute it, do not assume "~10×".**

**Fallback order (PROPOSED, pre-committed here):**
(a) our own ADQL against the DR4 archive; (b) a community DR4 wide-binary
catalogue **if** one exists **and** it reproduces our cut ladder within a
pre-stated tolerance; (c) bulk mirror download (AIP `gaia.aip.de`,
ARI/Heidelberg, VizieR/CDS) only if (a) is rate-limited past week one.

**Storage/quota (PROPOSED):** the pair table and its ~20 pipeline columns are
the only bulk product; everything else is server-side. Products go under
`data/` with a `.gitignore` entry and a SHA256-pinned manifest audited by
stage9h, exactly as the 9H chain does today.

---

## 8. The guards

### 8.1 Solution-heterogeneity stratification — MANDATORY, day one (F7)

The 9L/9F pipeline reads `pmra_error1/2`, `pmdec_error1/2` as a homogeneous
formal budget on a **single-star fit**, and the entire quality-stratification arc
(8W/8Z/9A/9D/9E, the 9J dose curve) strata on **RUWE, a single-star fit
statistic**. In DR4, `gaia_source` parameters are consolidated across processing
modules and **a binary-star model may have been applied** (§2). RUWE is not on
the content page.

Blindly re-running the f_pm meter on DR4 measures the **mixture of solution
types**, not the noise — and the mixture is **correlated with binarity**, the one
nuisance the whole Paper-1 result is exposed to.

**Requirements (blocking, before any f_pm or RUWE-based meter):**

1. **Solution type / applied astrometric model is a first-class stratum axis**,
   alongside any RUWE analogue.
2. **Pre-commit** whether the primary sample is single-star-solution-only
   (clean but binarity-selected — flag the bias explicitly) or
   all-solutions-stratified. Ties to §6.1.
3. The **9J dose curve is re-derived on DR4**, never transferred.
4. **Stated in advance:** an f_pm quench that appears only in the *mixed* sample
   and not within a fixed solution type is an **artifact**, not the P9 error-tail
   branch (§5.1).

**DR3 template, measured this session** (probes Q2/Q3, 28.3 deg², ϖ > 5 mas,
n = 1,290):

| `astrometric_params_solved` | n | RUWE mean | RUWE min | RUWE max |
|---|---|---|---|---|
| 31 (5-parameter) | 970 (75.2%) | 1.397 | 0.750 | 26.06 |
| 95 (6-parameter) | 320 (24.8%) | 1.365 | 0.831 | 14.74 |

RUWE-null count at ϖ > 5 mas: **0** (2-parameter solutions carry no parallax, so
they never enter this sample — in DR4 the analogous exclusion is **not**
guaranteed and must be re-measured). **A quarter of the nearby sample already
sits in a different solution class in DR3**; DR4 adds the binary-model class on
top.

### 8.2 The sky-blind firewall — standing clause (F5)

Every recent stage that lacked power **never read the sky, by design**: 9R,
9R-b, 9R-c, 10I, 10K all halted at a pre-registered STOP with the firewall
intact. DR4.md contains no firewall clause and an explicit instruction to run
the meters first.

> **PROPOSED standing clause:** *No sky likelihood is evaluated on DR4 until
> (a) the loader identity regression passes (§8.4), (b) the manifest six-gate
> audit passes, and (c) each test's injection power gate passes on
> DR4-error-scaled mocks.* Each STOP letter is named in the test's own
> pre-registration, in advance.

> **Annotation 2026-12-02.** This clause is registered as written (§9A.3).

Day one is the highest-temptation moment the program will ever face, and the
moment with the most unknown systematics. A plan that does not name the firewall
will not have one at 3 a.m. on 2026-12-02.

### 8.3 Trap #26 — score the known-outcome worlds first

Applies to **every discriminator statistic** in this plan, and **blocking for
P9** (§5.1) and P12 (§5.6). ROUND 39's lesson: the 10R statistic scored AQUAL
μ10/μ20 as SAFE when they fail V-N-T at 3 × 10⁻¹⁶. A statistic that has not been
run against constructed truths under a DR4-grade error model cannot license a
letter.

### 8.4 Loader identity regression — blocking build item (F16)

Standing rule: *every new pipeline MODE gets a regression against the old mode
at its identity point* (the GB0w precedent, which caught a silent amplitude-law
fallthrough on first firing). A DR4 loader **plus** an error-model adapter
**plus** a new strata definition is **three new modes**, and DR4.md regresses
none of them.

> **PROPOSED blocking item:** feed the EDR3 catalogue through the DR4 code path
> and reproduce the cut ladder (**14,071 pairs**) and the anchor (**1.078,
> CI 1.052–1.103**) bit-exactly, plus an **lnL-grade** reader identity against a
> stored cube. No DR4 sky read until it passes.

### 8.5 PREDICTIONS.md as the single source of truth (F1)

DR4.md was a hand copy that went stale in five days: P10 registered 2026-08-10
and P11–P16 on 2026-08-11 were silently absent, including the only row with a
numeric DR4 threshold.

> **PROPOSED rule:** the day-one plan becomes a **generated view over
> PREDICTIONS.md** — one row per registered prediction with an explicit
> `data source = Gaia DR4 / other / not applicable` column — and **any new §C/§E
> registration adds its row in the same commit**.

---

## 9. Credence map SKELETON (F14)

**The program's standing rule is: no credence movement outside pre-signed maps.**
DR4.md restates the rule and supplies no map. Pre-signing is only credible
*before* the data; writing this in December 2026 is post-hoc by construction.

**Current values (context, from the record — not a proposal):** anomaly-real
**53**; bath-mechanism conditional **8**.

**This build session must not invent credence numbers.** The table below is the
structure only.

| Test | Outcome cell | anomaly-real (from 53) | mech-conditional (from 8) |
|---|---|---|---|
| **Test 0** companion census | rate interval **below 0.20** (kinematic anchoring corroborated) | *TO BE PRE-SIGNED BY THE MAIN SESSION* | *TO BE PRE-SIGNED* |
| | rate interval **above 0.26** (photometric anchoring corroborated; fifth move fires) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | **UNRESOLVED-CARRIED** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | census **POWER-FAIL** (efficiency floor not met, firewall holds) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Test 1** P9 | **error-tail** branch | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | **astrophysical-width** branch | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | **artifact** branch (quench only in the mixed sample) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | branches **do not separate** (trap-#26 pre-check fails) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Test 2** pair-error bound | confirmed in [1.77, 2.52] | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | revised **below 1.4** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | Test 1 / Test 2 **disagree** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Test 3** upper limit | α ≥ 0.5 **still excluded**, α = 0 still not excluded | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | α **interior and resolved away from 0** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | α = 0 **excluded from above** (limit collapses to null) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Test 4** census | band/cliff **ratio preserved** at larger N | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | ratio **dissolves** (band scales, cliff fills) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Test 5** P7 / P15(i) | e-statistics **frozen-at-formation** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | **actively pumped**, depth-tracking (P15 kill (a)) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | **POWER-LIMITED**, STOP before sky read | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Test 6** P12 streams | coherent component **present** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | MG-EFE local-field shape, **no coherent component** (MI galaxy leg killed) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | instrument **not built in time** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **P10** (§5.8) | σ_S ≈ 0.005 channel **runs and is null** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | σ_S ≈ 0.005 channel **finds the excess** | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| | **coverage check fails**, channel never runs | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **Any test** | firewall STOP fires; sky never read | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |
| **DR4 slips / partial** | rollback rule invoked (§3) | *TO BE PRE-SIGNED* | *TO BE PRE-SIGNED* |

**Note for the signer.** The cells where **nothing moves** are the ones that
protect the program, and they must be filled in explicitly rather than left
implicit.

> **Annotation 2026-12-02.** The signed map is §9A below. The skeleton above is
> kept as written.

---

## 9A. The signed credence map (2026-12-02, before the release)

**Status: signed.** This section fills the cells that §9 left blank. It was
signed on 2026-12-02 at 10:11 CET. The Gaia archive, closed since 2026-11-25,
was announced to reopen with DR4 at 12:00 CET the same day. At signing this
program had accessed no DR4 data. The order of events can be checked against the
push time GitHub records for this commit and against the Software Heritage and
Internet Archive snapshots requested after the push. From here on, the archive
job identifiers and creation times of this program's DR4 queries are published
with each result. The text of this file as it was public before this commit,
with the §4.5 bars, was archived the same morning at
https://web.archive.org/web/20261202084520/https://raw.githubusercontent.com/TheCake/thermal-horizon-rar/main/DR4.md

**On the date.** §9 warns that a map written in December 2026 is post-hoc. The
signing session planned for mid-November did not take place, and this map was
signed on release morning: later than planned, but before the public release.
Three things follow. No published bar is moved: the Test 0 bars stand exactly
as §4.5 has shown them since August (a draft of 2026-10-30 proposed raising the
upper bar from 0.26 to 0.30; that change is not adopted). Where the August text
left a definition open, the choice made today is the one that can only withhold
a letter. One such choice, the two conventions of Test 0, withholds the
downward letter in the outcome this program itself expects; 9A.7 says so
plainly and gives the alternative reading, and it lists everything else that is
new. And for Tests 3 and 4 this map registers grades and amounts, not complete
tests: their DR4 sample definitions will be written after the first reading
(9A.5) is known, and a reader should weigh a later letter accordingly.

### 9A.1 Starting values

anomaly-real **35**; mechanism-conditional **8** (unchanged).

The 35 is a re-anchoring of 53. Paper 1 draft 0.19 (Section 10.3) states that
the 53 was held through that draft's corrections by the pre-registration that
governed them, and that the re-anchoring was pending. §9 says that no credence
moves outside a signed map. This re-anchoring is the only movement made outside
a signed map; it is recorded here as such, and it is downward. Three things
changed under the 53. Two August results had moved it up by three points and
back down by three (stages 9I and 9L). Neither stands: the first proved fragile
and predates the corrected error model, the second was retracted in September.
After corrections #22 and #23 the binary result is an upper limit whose
strength trades against the companion fraction (Paper 1, Sections 6.1 and 6.3).
After correction #24 the perpendicular census is a mild excess (9 observed
against 4.2 to 4.3 expected, P ≈ 0.03) and no longer the two-count statistic
that the earlier text used against the companion explanation. The galaxy-side
evidence is unchanged. The value is a judgment made before the data, in the
direction corrections #22 to #24 pointed; it is not a computed posterior. The
diary of this repository (entry of 2026-11-06) already records the advice that
the number belongs in the mid-thirties. Every cell below is a difference, so a
reader who prefers another starting value can apply the same cells to it. (The
numbered corrections and the stages are recorded in the notebook of this
repository, NOTES-horizon-inertia.md.)

### 9A.2 Rules

1. A cell fires only on the letter its test registered, at the registered grade.
   An outcome this map does not name moves nothing and is reported as unnamed.
2. Tests 0, 3 and 4 share one axis, the companion fraction, and are read as one
   chain. The anomaly number moves on the chain as a whole, not once per test.
   The first reading (9A.5) is an advance against the chain's final cell.
3. The mechanism number moves only on Test 5 and P10.
4. A stopped test, a test whose own power gate fails, an unnamed outcome and an
   instrument that is not built each contribute 0.
5. Test 4 acts only beside a DETECTION. It can lower an upward move or cancel
   it. It cannot cancel or soften a downward move.
6. Every companion-rate number is quoted in both conventions of 9A.3.
7. Where a later registration leaves a choice open, the result is computed
   under each option, and a letter fires only if every option gives it. For
   Test 4 the rule runs the other way, as 9A.4 states: the state that cancels
   needs only one option, the state that pays needs all of them.

### 9A.3 Bars registered today

- **Test 0 bars (§4.5), registered as written, with one condition added.** The
  completeness-corrected companion rate per component is reported as a 90%
  interval. §4.5 names a host rate and reads its two bars as a choice between
  two anchorings, a kinematic one (about 0.10 to 0.15) and a photometric one
  (0.29 to 0.32). But the kinematic anchoring lives on the axis of the model's
  companion-fraction parameter, and since Paper 1 draft 0.19 (Section 6.1) the
  two anchorings are one measurement in two unit systems: a host rate of 0.29
  to 0.32 corresponds to 0.10 to 0.15 on the model's axis under the measured
  mass-ratio law (Paper 1's 0.35 node is that measurement taken at face value).
  The rate is therefore reported both ways: as a host rate with no conversion,
  as §4.5 words it, and on the model's axis, the one of the companion-fraction
  ladder of Paper 1, Section 6.3 (nodes 0.10, 0.20 and 0.35). **LOW**: both
  intervals entirely below 0.20. **HIGH**: both intervals entirely above 0.26.
  Anything else, a disagreement between the two conventions included, is
  **UNRESOLVED-CARRIED**. A census that confirms both the photometric host rate
  (0.29 to 0.32) and the measured conversion (0.10 to 0.15) is HIGH as a host
  rate and LOW on the model's axis, and is therefore UNRESOLVED-CARRIED. The
  condition makes both letters hard to reach, HIGH most of all, because on the
  measured conversion the model-axis rate lies well below the host rate. 9A.7
  states the direction of this choice.
- **Stars without a clean match.** A star of the frozen sample with no DR4
  counterpart, or with more than one, is counted once as a companion host and
  once as a non-host. A letter fires only if it is the same both ways (rule 7).
- **Test 0 power gate (§4.5), registered in form.** The census is not read as a
  rate unless the detection efficiency over the wobble-relevant (q, P) window
  exceeds a floor. The numbers of that window, the floor, the list of DR4 flags
  that count as a companion, the efficiency correction and the conversion to
  the model's axis are fixed in a separate registration, the counting rule.
  §4.5 words the gate on injected mocks; if the counting rule uses the
  release's published detection efficiency instead, it says so as a deviation.
  The counting rule is written from the DR4 documentation and is committed and
  pushed before this program queries any DR4 table, row counts included (the
  archive's table and column descriptions count as documentation). It lists
  every published DR4 companion statistic its authors had read when it was
  written, and wherever one of its choices (flag list, efficiency correction,
  conversion) has more than one defensible option, rule 7 applies to all of
  them. It is due by 2026-12-31. Without it Test 0 is **POWER-FAIL**, and a
  missed date is reported as a failure of this plan.
- **The §4.5 clause on gates** (each gate names the letter clause its failure
  vetoes; a gate that vetoes nothing is a diagnostic) **and the firewall
  (§8.2), registered as written.** Both bind every later registration.
- **Grades for Tests 3 and 4:** fixed today in 9A.4.
- **Not registered today:** the DR4 sample definitions of Tests 1 to 7. Each is
  locked in its own registration before any DR4 kinematics are read, and until
  then its rows cannot fire. Companion labels never define the clean strata.

### 9A.4 The chain: Tests 0, 3 and 4 (anomaly-real, change from 35)

The terms node, face-value rate and clean strata are those of Paper 1 draft
0.19, Sections 6.1 and 6.3.

Test 3 is run as §5.3 specifies, and the Test 0 letter only selects the column.
Its letters are decided on the clean strata, meaning the three cleaner
quartiles of astrometric quality fitted together (the pooled form behind
Paper 1's 13 to 34 units), with the DR4 quality statistic named in Test 3's
registration. An amplitude range is *excluded* when it is disfavored against
the preferred amplitude by at least 10 log-likelihood units in every model
family and population realization. Paper 1's 13 to 34 units meet that grade
(they are stated against Newton, and the preferred amplitude in its clean
strata is 0.00 to 0.04, so the two readings coincide); its 2.6 to 20 units at
the 0.10 node do not.

- **DETECTION**: in the clean strata the preferred amplitude is at least 0.5
  and α = 0 is disfavored by at least 25 units, in every family and
  realization. This is the detection threshold registered for Paper 1
  (Section 6.1), unchanged. In addition, each of the three quartiles fitted
  separately prefers a nonzero amplitude, and in the full sample the preferred
  amplitude is at least 0.1, both in every family and realization. A preferred
  amplitude at the upper edge of the grid is not read: the grid is extended
  until the maximum is interior.
- **NULL**: α ≥ 0.1 is excluded in the clean strata and in the full sample.
- **LIMIT**: α ≥ 0.5 is excluded in the clean strata, α = 0 is disfavored there
  by fewer than 10 units in every family and realization, and the result is
  not a NULL. On the marginal over the companion prior this is the present
  EDR3 state; held to every node of the ladder, EDR3 falls short at the 0.10
  node and would be unnamed.
- **SMALL-AMPLITUDE**: α ≥ 0.5 is excluded in the clean strata, α = 0 is
  disfavored there by at least 10 units in every family and realization, and
  the result is not a NULL. It is reported and moves nothing.
- Anything else is unnamed (rule 1). An amplitude resolved in the full sample
  alone is never a DETECTION.

Each letter must hold in at least 95% of bootstrap resamples of the pairs.
Test 3 uses at least the model families and population realizations of Paper 1
draft 0.19 and both of its noise conventions (the extended grid and the
physical error envelope of its Section 6.1), adapted to the DR4 error model.
Its registration may add to these and may not remove any.

Test 3 always carries a companion-fraction parameter for the companions that
the DR4 labels do not detect, whether flagged pairs are removed or conditioned
on. Each letter must hold with that parameter anywhere in the range Test 0
leaves open: the measured interval on the model's axis under LOW or HIGH; the
span from the lowest to the highest bound of the two conventions' intervals
under UNRESOLVED-CARRIED; Paper 1's ladder from 0.10 to 0.35 under POWER-FAIL.
Where flagged pairs are removed or conditioned on, the range is that of the
companions left undetected, computed from the same intervals with the
detection efficiency of the counting rule. Under POWER-FAIL no such reduction
is made.

Test 4 is the matched band count of §5.4 (annotation of 2026-10-30). It is read
only beside a DETECTION. Each tail probability is a Poisson probability,
computed by summing the terms of that tail and not as one minus the other tail.
Test 4 *contradicts* if, under any family, realization or companion fraction in
the range Test 0 leaves open, the expectation at the detected amplitude puts a
probability below 0.025 on a count at least as large as the observed one, or
below 0.025 on a count at least as small. Otherwise it *supports* if, under
every one of them, the Newtonian expectation puts a probability below 0.05 on
a count at least as large as the observed one, both for the full DR4 band
count and for the count restricted to pairs that are not in the frozen EDR3
sample, each against its own expectation. Otherwise it is *silent*. The overshoot count is reported and
carries no cell.

| Test 3 on DR4 kinematics | Test 0 LOW | Test 0 UNRESOLVED-CARRIED or POWER-FAIL | Test 0 HIGH |
|---|---|---|---|
| DETECTION, Test 4 supports | **+15** | **+10** | **+6** |
| DETECTION, Test 4 silent | **+10** | **+6** | **+6** |
| DETECTION, Test 4 contradicts | 0 | 0 | 0 |
| LIMIT | **−3** | **−3** | **−10** |
| NULL | **−18** | **−18** | **−18** |
| SMALL-AMPLITUDE; unnamed; firewall STOP; Test 3 not run | 0 | 0 | 0 |

In the 0 rows the total from 35 is whatever 9A.5 leaves standing, not
necessarily 0. The Test 0 letter that selects the column is read on the sample
Test 3 is fitted to. If it differs from the letter of 9A.5, both are reported
and the lower of the two cells applies. A DETECTION cell fires only once Test 4
has been read. A band count beside a LIMIT or a NULL changes no cell, whether
it shows an excess or not; an excess there is reported as an open residual. A
contradicted DETECTION is reported as contested.

Why these amounts:

- LOW with DETECTION: the companion degeneracy is measured away and the
  amplitude appears in the clean strata, with the band count agreeing (+15) or
  unable to say (+10). Short of certainty by design: one dataset.
- DETECTION under UNRESOLVED-CARRIED or POWER-FAIL (+10, +6): the letter has to
  hold across the whole range the census leaves open, so it does not lean on
  the companion fraction, but the degeneracy has not been measured away.
- DETECTION under HIGH (+6): EDR3 at the face-value companion fraction reads
  zero amplitude, so a detection that appears only in DR4 there would first
  have to be ruled out as an artifact of the DR4 error model or pipeline.
- LIMIT outside HIGH (−3): the low-companion world is where EDR3 leaves the
  most room for an amplitude (Paper 1: in the clean strata α ≥ 0.5 is
  disfavored by only 2.6 to 20 units at the 0.10 node, short of the exclusion
  grade). A limit that reaches the grade there with better data is mild
  evidence against.
- HIGH with LIMIT (−10): companions at the face-value rate account for the
  full-sample residual (EDR3 at the 0.35 node: zero fitted amplitude in the
  full sample, and α ≥ 0.5 disfavored by 35 to 67 units in the clean strata).
- NULL (−18): the binary leg closes Newtonian. Not lower, because the
  galaxy-side evidence is independent of it.

The upward cells are deliberately smaller than the downward ones, and the
upward letter is the hardest to reach. A program with twenty-four corrections
behind it should move up slowly on its own result, and a first detection in
one dataset is not a confirmation. On this program's own rough forecast the
expected movement on the chain is about two to three points down. That is the
price of the asymmetry, and it is stated here instead of being folded into the
starting value.

The largest reachable movements are +15 and −18.

### 9A.5 The first reading: DR4 companion labels on the frozen EDR3 sample

The first DR4 analysis of this program uses no DR4 kinematics. It looks up the
DR4 non-single-star information for the 28,142 stars of the 14,071 EDR3 pairs
(matched through the release's own cross-identification) and reads Test 0 on
that sample. The EDR3 kinematics, the pair catalogue and the error model stay
frozen as in Paper 1 draft 0.19, whose companion-fraction ladder already states
what the EDR3 data imply at each fraction. On this reading alone:

| Test 0 on the frozen sample | anomaly-real |
|---|---|
| LOW | **+2** |
| HIGH | **−9** |
| UNRESOLVED-CARRIED, POWER-FAIL, STOP | 0 |

These are advances against the table of 9A.4, not additions. Once Test 3 has
been read on DR4 kinematics and returns DETECTION (with Test 4 supporting or
silent), LIMIT or NULL, the total movement from 35 is that cell, whatever was
advanced here. In every other case the downward advance stands. The upward
advance lapses to 0 if Test 3 has not returned DETECTION, LIMIT or NULL on DR4
kinematics by 2027-06-30, and a contradicted DETECTION cancels it. The upward
advance is small because the likeliest cell of the LOW column is a LIMIT. The
downward advance is close to the LIMIT cell of the HIGH column because Paper
1's ladder already shows what the EDR3 kinematics give at a high fraction.

Forecast for this reading, stated so that it can be scored: LOW 0.07, HIGH
0.05, UNRESOLVED-CARRIED 0.48, POWER-FAIL 0.40. The likeliest first result is
no movement.

A split of the EDR3 kinematics by label (pairs with and without a flagged
companion) is reported as the first use of that instrument and carries no cell.
It will be seen before the DR4 sample definitions of Test 3 are registered; the
grades of 9A.4 are fixed today for that reason.

### 9A.6 The other cells

| Test | Outcome | anomaly-real | mechanism |
|---|---|---|---|
| **Test 1** (P9) | any branch | 0 | 0 |
| **Test 2** (pair errors) | any outcome | 0 | 0 |
| **Test 5** (P7 / P15(i)) | eccentricity statistics frozen at formation | 0 | **+1** |
| | actively pumped, depth-tracking | 0 | **−5** |
| | power-limited STOP | 0 | 0 |
| **Test 6** (P12 streams) | any outcome | 0 | 0 |
| **Test 7** (P8 / P16) | no day-one work (§5.7); any outcome | 0 | 0 |
| **P10** (§5.8) | channel runs and is null | 0 | **−1** |
| | channel finds the excess | 0 | **+8** |
| | coverage check fails | 0 | 0 |
| **Any test** | firewall STOP; sky never read | 0 | 0 |
| **DR4 slips, is partial or is amended** | the rollback rule of §3 applies. A test whose tables are missing cannot fire until its cells are signed before those tables are read. Every other cell and both starting values stand. | 0 | 0 |

Tests 1 and 6 are diagnostic only: the known-outcome scoring that §8.3 makes
blocking for both was not run before signing. Test 2 is diagnostic only
because its conditions could not be defined before the DR4 error model is
known, and it leans on Test 1. Test 5's downward cell is the larger one because
pumping is a registered kill condition of the prediction (§5.5), while a frozen
distribution only fails to kill it.

### 9A.7 What is new today, and what differs from the §9 skeleton

- Tests 0, 3 and 4 are one chain (rule 2). After the corrections of October the
  three share the companion-fraction axis, and summing three cells would count
  one piece of information three times.
- Test 0 is quoted in two conventions and a letter needs both (9A.3). The
  direction of this change, stated plainly: §4.5 names a host rate, and under
  its wording alone a DR4 host rate confirming 0.29 to 0.32 would lie above
  0.26 and fire the upper letter, which in this map pays −9 (9A.5) and selects
  the −10 LIMIT cell. Under today's rule that outcome is UNRESOLVED-CARRIED and
  pays 0 at the first reading. The reason for the rule is the conversion
  measured in October (Paper 1 draft 0.19, Section 6.1): the same host rate
  sits at 0.10 to 0.15 on the axis the model uses, where the EDR3 data leave
  the most room for an amplitude, so the upper letter would be paid on a
  result that does not show what the letter says. LOW is as reachable as
  before. A reader who holds the August wording to the host rate alone should
  apply the HIGH column and the −9 whenever the host-rate interval lies above
  0.26; both readings will be reported side by side. The meaning clauses of
  §4.5 ("kinematic anchoring corroborated", "photometric anchoring
  corroborated") are not carried.
- Stars without a clean match are counted both ways (9A.3).
- The counting rule has a due date, must be public before the first DR4 query,
  and lists the DR4 companion statistics its authors had read (9A.3).
- A Test 0 POWER-FAIL does not empty the chain: Test 3 is then read in the
  UNRESOLVED-CARRIED column over the whole ladder.
- The Test 3 letters carry grades. DETECTION is the threshold registered for
  Paper 1 (amplitude at least 0.5 and 25 log-likelihood units), required in
  the clean strata; the skeleton's row "α interior and resolved away from 0"
  would also have included a small resolved amplitude, which is now named
  SMALL-AMPLITUDE and moves nothing. Exclusion means 10 units, NULL means
  α ≥ 0.1 excluded, every letter needs 95% of bootstrap resamples, and Test 3
  always carries a parameter for undetected companions.
- Test 4 uses the matched band count of the 2026-10-30 annotation in §5.4, in
  three states with stated probabilities, beside a DETECTION only, and its
  supporting state needs an excess among pairs that are new in DR4. The
  band/cliff ratio rows are void (correction #24), and so is the
  "(band = 9, cliff = 2)" cross-check of §4.4.
- Test 1's four branches, Test 2's three rows and Test 6's three rows are each
  one zero row. Test 2's "[1.77, 2.52]" envelope was retracted at correction
  #21. Test 7 has a zero row; the skeleton had none.
- Rules 5 and 7 are new.
- The starting value is 35, not 53 (9A.1).
- 9A.5 is new: a first reading from companion labels alone, with a forecast,
  and an upward advance that lapses on 2027-06-30.
- The slips-or-partial row follows the rollback rule of §3 and adds a rule for
  tests whose tables are missing.

---

## 9B. Amendment of 2026-12-04: Test 0 is taken as POWER-FAIL, and the order of the remaining steps

**Status: dated amendment.** The text of §9A above is not edited. This section
amends it in two places, named in items 1 and 5. It was committed alone in the
evening of 2026-12-04 (CET); the commit and push times are on record at
GitHub. At that time this program had queried no DR4 table, row counts
included. It had read the release documentation and the papers that accompany
the release (DR4-T0-READING.md and DR4-T0-PAPERS.md, with their dated
additions), and those sources include catalogue-wide counts of non-single-star
solutions. The reason for the choice made here is the cost of the efficiency
model (item 2). This program does not know how Test 0 would have come out: the
efficiency that turns a count into a rate was never computed. A reader cannot
verify that, and this amendment was written after the release; it should be
weighed accordingly. The terms letter, cell, column, advance, ladder and the
model's axis are those of §9A; POWER-FAIL is its letter for a census that
cannot be read as a rate.

1. **The counting rule will not be delivered.** 9A.3 says of it: "It is due by
   2026-12-31. Without it Test 0 is **POWER-FAIL**, and a missed date is
   reported as a failure of this plan." This program declares today, before
   the due date, that it will not deliver the rule, and takes Test 0 as
   POWER-FAIL from today. This is a failure of the plan: it promised a
   companion census on DR4 labels and does not deliver one. The rule would
   also have listed every published DR4 companion statistic its authors had
   read; the two reading records named above are the record of what was read.
   A companion census made later would need a new registration and has no
   cell in this map.

2. **Why.** A counting rule needs an efficiency correction, the fraction of
   companions of given properties that the DR4 non-single-star processing
   publishes. The release documentation and papers, as far as this program has
   read them, give no such function for stellar companions. That left the
   route of §4.5, injected mocks, for which the processing has to be rebuilt
   as code from the documentation. This program built the forecast of scan
   counts and the acceleration fit (calcs/dr4_t0_scans.py and
   calcs/dr4_t0_accel.py; their outputs list the checks that failed beside
   those that passed) and an orbit fit that is unfinished and not in this
   repository at the time of this amendment. No detection efficiency was
   computed with any of it. Still missing are the selection steps between a
   fit and a published row, the second search path of the processing, and a
   validation on stars with known companions. The judgment of this program,
   which a reader cannot check, is that an efficiency good enough to support a
   LOW or HIGH letter is not reachable by 2026-12-31. The forecast of 9A.5
   gave POWER-FAIL 0.40; this choice makes it certain.

3. **What follows from §9A as signed.** The table of 9A.4 is unchanged. Test 3
   is read in its column "UNRESOLVED-CARRIED or POWER-FAIL". Each of its
   letters must hold with the companion fraction anywhere on "Paper 1's ladder
   from 0.10 to 0.35". The advance of 9A.5 is 0.

4. **What this choice gives up and what it avoids.** Both directions of Test 0
   are given up. On the advances of 9A.5 alone (LOW +2, HIGH −9; forecast 0.07
   and 0.05) the expected advance given up is 0.07 × 2 − 0.05 × 9 = −0.3
   points. The final cells of 9A.4 differ as well. Against the LOW column, a
   DETECTION now moves the anomaly-real number by +10 instead of +15 with
   Test 4 supporting, and by +6 instead of +10 with Test 4 silent. Against the
   HIGH column, a DETECTION with Test 4 supporting moves it by +10 instead of
   +6, and a LIMIT by −3 instead of −10. NULL is −18 in every column. The
   expected net effect over these cells is not computed here. The largest
   downward cell short of a NULL is avoided, and a reader may count that
   against this amendment.

5. **The first query.** 9A.3 ties the first DR4 query to the counting rule
   ("committed and pushed before this program queries any DR4 table, row counts
   included"). This program reads that sentence as keeping the census from
   being defined after its data were seen; with Test 0 fixed at POWER-FAIL, no
   DR4 table can change its letter. This amendment replaces the condition of
   that sentence by the following: no DR4 table is queried, row counts
   included, before the registrations of Tests 3 and 4 are committed and
   pushed. The new condition is stricter than §9A in one respect. §9A expected
   the DR4 sample definitions of Tests 3 and 4 to be "written after the first
   reading (9A.5) is known", and 9A.5 says that the label split "will be seen
   before the DR4 sample definitions of Test 3 are registered". They are now
   registered before any DR4 table is read, the labels included.

6. **What is still reported.** After those registrations the DR4
   non-single-star labels of the 28,142 stars are looked up and reported as
   counts by solution type, with no efficiency correction, no conversion to
   the model's axis and no cell. The split of the EDR3 kinematics by label
   (9A.5) is reported as planned and carries no cell.

7. The code of item 2 that is in this repository stays as it is. The orbit fit
   is added when it is finished.

---

## 9C. Amendment of 2026-12-19: cells for test WB1 on wide pairs not read in DR4

**Status: dated amendment.** §9A and §9B are not edited. Committed alone and pushed before the registration it serves (PREREG-DR4-WB1.md)
and before any DR4 row of that test's pairs is requested, row counts included. Written after Test 3 stopped (it contributes 0), after
the descriptive read of 14,070 pairs (PREREG-DR4-T3T4.md, A3), whose DR4 proper motions have been seen, after a calibrated read of the
EDR3 clean strata of Paper 1's pairs, none of which is in this test, that came out like Newtonian gravity (not blind), and after forecasts and trials on mock skies of the new pairs
(calcs/dr4_wb1_forecast_spec.md). PREREG-DR4-T3T4.md says that "Pairs new in DR4 would be a new test with its own registration and its
own dated amendment of §9A." (L534-536). This is that amendment; a reader should weigh it as written after the release and after those
reads. Where this amendment and the registration's page differ on how a rule is applied, the page holds; the cells and their amounts are
those of this amendment.

1. **The new test.** Newton against the Cadoni-Tuveri law at its predicted strength (a0 = c H0 / 2 pi, H0 = 67.4 and 73.0), on the 38,772
   pairs frozen by identifier in its registration. Test 3's cell stays 0 (rule 4). The mechanism number does not move (L766: "The mechanism
   number moves only on Test 5 and P10.").
2. **Its cells.** The test is read in the column "UNRESOLVED-CARRIED or POWER-FAIL" of 9A.4 (§9B item 3). DETECTION +6, the signed cell of
   a silent Test 4; LIMIT -3; SUPPORT +3; a stop, an unnamed outcome or a test not run: 0. Its cell is the total movement of the
   anomaly-real number from 35 on DR4 binary kinematics. The signed cells +10 (Test 4 supporting) and 0 (Test 4 contradicting) are not used:
   Test 4 is computed and reported if an upward letter holds, in place of L878-879 and L769 for this test, and moves no cell, because on
   mock skies it contradicted a true law about as often as a false one. "A DETECTION cell fires only once Test 4 has been read."
   (L903-904) is kept: the cell of an upward letter is written only after the Test 4 read has been made and its outcome recorded, a failed
   read included; no outcome of Test 4 changes or blocks the amount.
3. **The letters (in place of L841-848 and L850-854).** In each of the four values of the test (two deciding readings, each in both
   directions): DETECTION needs the word "like the law", T (the log-evidence for the law) at least 25, T_q > 0 in each clean stratum and
   T_4 > 0; SUPPORT the word "like the law", T at least 10 and the same stratum clauses; LIMIT the word "like Newton", T at most -10,
   T_q < 0 in each clean stratum and T_4 < 0. Only one upward letter exists: DETECTION alone if it is within reach at the registration's
   last power mark, otherwise SUPPORT alone if it is within reach (a sky with T at least 25 then earns SUPPORT), otherwise the test stops.
   LIMIT says that the sky is unlike the law at 0.8 to 1 of the modelled boost, not that a weaker boost is excluded. For this test every
   family is the occupation law, every realization each direction between two halves of six simulated populations, and the full sample the
   four strata together; the noise conventions of L862-865 are not used. NULL and SMALL-AMPLITUDE need intermediate amplitudes and cannot
   occur; the cell -18 is out of reach of this sample and is not removed from the map.
4. **The companion fraction (in place of L869-872).** The companion fraction of the close pairs is fitted on Paper 1's ladder from 0.10 to
   0.35; the box may grow once by two nodes at an end (to 0 or 0.45) by the registration's edge rule. That of the wider pairs differs from
   it by -0.10, 0 or +0.10; a combination whose wider fraction is not a node between 0 and 0.50 is left out and the flat prior renormalized
   over the rest. Both are marginalized, and each word is set against mock skies drawn from the fit of the close pairs, with their noise
   factors held as the registration's appendix states (section 6), not drawn from that fit, and taken at the least favourable truth. A second reading with a margin of 0.20 binds: a letter stands only if it gives the same word.
5. **Readings (rule 7).** The letter is decided on two readings: the noise correlation between the two releases set to the ratio of their
   errors, capped at 1, with each of the two boost tables, each read in both directions: four values of T. The four readings with that
   correlation at 0 and at 1 are computed after the read with the same frozen programs, published within seven days after the wide pairs
   are pulled, and reported beside the letter: a different word or the opposite sign of T in any of them is printed as a flag; no cell
   moves by them.
6. **How the bootstrap line is applied.** The signed line reads: "Each letter must hold in at least 95% of bootstrap resamples of the
   pairs." (L861). For this test the line is applied in form C: a resample counts for a letter only if all four values of T in that same
   resample are strictly on the letter's side (T > 0 for an upward letter, T < 0 for LIMIT; T = 0 does not count), and a letter stands only
   if at least 1,900 of 2,000 resamples count; the word, the threshold on T and the stratum clauses are read on the sky itself. The change
   was made after a rehearsal on mock skies left the upward letter out of reach with the line as first applied (word and threshold in 95
   per cent of the resamples): the outcome of the trials, the diagnosis of where the letters were lost and the shortened plan are public
   (calcs/dr4_wb1_forecast_spec.md, additions of 2026-12-18 16:53, 18:28 and 21:53 UTC; commits a4bc11a, e7b31dc, a878595 and 05c2df1). It
   was made before any pair of this test was pulled. The outcome under the line as first applied, and under the same line at 80 per cent,
   counted jointly in the same way, is printed beside the result.
7. **Stops and the pairs.** A stop before the wide pairs are pulled leaves them unread and ends the registration; they may enter a later
   test only under a new registration and a new dated amendment, both public before those pairs are pulled. From the start of the pull of
   the wide pairs every way of not completing spends them and contributes 0; the outcome is final seven days after the creation time of
   the first archive job of that pull.
8. **The firewall (§8.2, L610-613), applied for this test in this form.** This is a change in form, and the signature covers it.
   Clause (c), power on mock skies with DR4 errors, is applied as the registration's gates. Clause (a): in place of the cut-ladder regression of §8.4,
   which belongs to Test 3's path and was passed for it (PREREG-DR4-T3T4.md Section 10), the data path of this test has its own identity
   regression against Test 3's loader (on the DR4 rows of the 14,070 pairs already read: bit for bit with the axis-turn correction off and
   on, commit eead484, and the radial-velocity rule against an independent recomputation), and the tables' builder and the decision
   program have the identity checks listed in the registration's appendix, section 10; all are made once before the signature, on EDR3 data, mock skies and the DR4
   rows of the 14,070 pairs already read; no row of a pair of this test. Clause (b): the six-gate audit was passed for
   Test 3 and is not run again; for this test the manifest of pull A is recomputed, and its gate file is required by the steps that the
   registration lists (appendix, section 9).
9. **Unchanged.** Rules 1 to 4 and 6 of 9A.2; rule 7 for the two deciding readings only (item 5); rule 5 except that Test 4 is read beside
   SUPPORT too and moves no cell in this test; the amounts of 9A.4 except those that depend on Test 4, with SUPPORT's +3 added; "Companion
   labels never define the clean strata." (L823). "No letter" moves nothing.

## 9D. Amendment of 2026-12-20: test WB1 stopped; its cells are carried, unchanged, to test WB2 on the same unread wide pairs

**Status: dated amendment.** §9A, §9B and §9C are not edited. Committed alone and pushed before the registration it serves
(PREREG-DR4-WB2.md) and before any motion of a wide pair of that test is requested from the archive. Written after test WB1 stopped at its
close-pair step on 2026-12-20 (commit 3b4b686), after the DR4 motions of the 27,379 close pairs of its list had been read by that step,
and after a look at those close pairs (DR4-WB1-CLOSE-LOOK.md; plan 694bd33, results 6e3d7dc), in which their EDR3 motions were read as
well. §9C says that after a stop the wide pairs "may enter a later test only under a new registration and a new dated amendment, both
public before those pairs are pulled" (item 7). This is that amendment; a reader should weigh it as written after those reads. The
author authorized a successor test with the cells unchanged on 2026-12-20, in answer to the report of the stop; the changes of items 4
to 7 were made after that word and are reported to the author with this amendment. Where this amendment and the registration's page
differ on how a rule is applied, the page holds; the cells and their amounts are those of this amendment.

1. **WB1.** It stopped before its wide pairs were pulled and contributes 0 (§9C item 2: "a stop, an unnamed outcome or a test not run: 0").
   The anomaly-real number stays 35 and the mechanism number 8.
2. **The new test.** WB2: Newton against the Cadoni-Tuveri law at its predicted strength, on the 11,348 wide pairs of the list frozen for
   WB1, none of whose motions has been read in DR4 or in EDR3. The close pairs of that list, which are read, fit the nuisances. On them
   the log evidence of the law minus that of Newton is between -0.19 and +0.89 under WB1's way of fitting them and between -1.20 and
   +0.14 under the new registration's way with WB1's weight nodes (computed in the look; the node the registration adds receives 0.000
   of the posterior, and the value with it was not computed).
3. **Its cells.** Those of §9C item 2, unchanged: DETECTION +6, SUPPORT +3, LIMIT -3; a stop, an unnamed outcome or a test not run: 0.
   Its cell is the total movement of the anomaly-real number from 35 on DR4 binary kinematics; WB1 and WB2 together cannot move it by
   more than one cell. Test 4 is read beside an upward letter and moves no cell, as in §9C.
4. **The letters (in place of §9C item 3 for this test).** The thresholds are unchanged (25, 10, -10), and "each clean stratum" means
   the two strata of lowest ruwe. The third stratum is read beside them as the fourth is. T_4, on the four strata together, is
   computed and printed, and its sign is no longer a clause of a letter: fitted alone, the third and fourth strata of this list ask for
   a different eccentricity weight than the clean strata, and, read given the clean strata's nuisances, both sit on the top node of
   their noise grid, so the sign of T_4 would be the sign of a fit known to fail for them. This removes one veto of §9C; a reader should
   weigh the letters of this test accordingly. Only one upward letter exists, decided at the registration's power mark as in §9C.
5. **The companion fraction and the noise (in place of §9C item 4).** The companion fraction of the close pairs is fitted from 0 to 0.35,
   the box the rule of WB1 had grown to on these pairs; its upper end may grow once to 0.45. That of the wider pairs differs from it by
   -0.10, 0 or +0.10, as before. Each word is set against mock skies drawn from the fit of the close pairs, with every nuisance, the
   noise factors included, drawn from that fit, and taken at the least favourable truth. §9C held the noise factors at values assumed
   beforehand; these close pairs reject those of the second to fourth strata. The second reading with a margin of 0.20 binds as before.
6. **Interruptions (beside §9C item 7).** From the first archive job of the pull of the wide pairs they are spent and an outcome other
   than a letter is 0, as in §9C. What may be resumed and what may be corrected after that job is as the registration's section 7
   lists: an interruption that is not a result is resumed with the same frozen programs, inputs and queries; the decision program and
   Test 4 are never changed; the two programs that only fetch and assemble the wide pairs may be corrected if one ends with an error
   before the data file exists.
7. **Readings (beside §9C item 5).** The letter is decided on the four values of T as in §9C item 5. The four readings with the
   correlation at 0 and at 1 are not made under the new registration: their tables were never built (96 tables, an estimated 32 hours
   of computing). If a letter stands they are made afterwards under a dated plan, as a description beside it. No cell moved by them in
   §9C and none moves here.
8. **Unchanged from §9C:** items 6 (the bootstrap line in form C), 8 (the firewall, with the checks of the new
   registration's section 9 in place of those of WB1's appendix; those checks use mock skies and the DR4 rows of the close pairs,
   already read, and no row of a wide pair) and 9.

## 9E. Amendment of 2026-12-21: test WB2 stopped; its cells are carried, unchanged, to test WB3 on the same unread wide pairs

**Status: dated amendment.** §9A, §9B, §9C and §9D are not edited. Committed alone and pushed before the registration it serves (PREREG-DR4-WB3.md)
and before any motion of a wide pair of that test is requested from the archive. Written after test WB2 stopped at its second gate, the error rates on
mock skies, on 2026-12-20 (commit 309ebf3), and after a look at the mock skies of that gate and at the close pairs (DR4-WB2-RATES-LOOK.md with four
dated additions; the close pairs' DR4 motions had been read by WB1 and WB2). §9D carries the rule of §9C that after a stop the wide pairs "may enter a
later test only under a new registration and a new dated amendment, both public before those pairs are pulled". This is that amendment; a reader
should weigh it as written after two stops and that look. The author asked on 2026-12-21, in answer to the report of the stop and of the look, to
proceed to the read without further delay; the changes of items 4 and 5 were made after that word and are reported to the author with this amendment.
Where this amendment and the registration's page differ on how a rule is applied, the page holds; the cells and their amounts are those of this
amendment.

1. **WB2.** It stopped before its wide pairs were pulled and contributes 0 (§9C item 2: "a stop, an unnamed outcome or a test not run: 0"). The
   anomaly-real number stays 35 and the mechanism number 8.
2. **The new test.** WB3: Newton against the Cadoni-Tuveri law at its predicted strength, on the same 11,348 wide pairs of the list frozen for WB1,
   none of whose motions has been read in DR4 or in EDR3. The close pairs of that list, which are read, fit the nuisances.
3. **Its cells.** Those of §9C item 2, unchanged: DETECTION +6, SUPPORT +3, LIMIT -3; a stop, an unnamed outcome or a test not run: 0. Its cell is the
   total movement of the anomaly-real number from 35 on DR4 binary kinematics; WB1, WB2 and WB3 together cannot move it by more than one cell. Test 4
   is read beside an upward letter and moves no cell, as in §9C.
4. **The nuisances (beside §9D item 5).** The grids of two nuisances are longer than in WB2: the scale of the motion from unseen companions runs from
   0.5 to 4.0 (WB2: 0.25 to 1.4) and the second velocity width to 0.45 km/s (WB2: 0.2). On WB2's grids the close pairs sat near the end of the first,
   and mock skies drawn from their fit were stopped by the rule that guards the ends. The weight of very eccentric orbits is held at 0.20, the one
   node that received the whole posterior of the close pairs under WB2's fit of them (its page, section 4), in place of being fitted on four nodes:
   the tables on the longer grids exist for that weight only. The letters of this test therefore do not carry an uncertainty of that weight, and a
   different weight among the wide pairs is not probed by its gates.
5. **The lines on mock skies before the fetch.** Two lines of the registrations of WB1 and WB2 are changed, and a reader should weigh the letters of
   this test accordingly. The line that at least 160 of 200 mock skies per truth be read to the end is lowered to 150; a mock sky stopped by the rule
   that guards the ends counts as a sky without a word, as the real sky would. The line on wrong words is at most 5 of 200 per truth, where it was 2:
   the word is built to be wrong about once in 100 skies, and a line of 2 under three truths is met by a correct test in about three runs of ten. A
   line that did not exist is added: at most 2 wrong letters of 200 per truth, a letter being read there as the error rates read a sky (in one
   direction, without the bootstrap and without the second reading). The mock skies in which the wide pairs have another weight of eccentric orbits
   than the close pairs are not run in this test; WB2 ran them on its own grids.
6. **Unchanged from §9D:** items 4 (the letters: thresholds 25, 10, -10, the two cleanest strata, the role of T_4, one upward letter), 6
   (interruptions), 7 (the readings: the letter is decided on the four values of T) and 8; and item 5 as far as item 4 of this amendment does not
   change it (the companion fraction, its box, and every nuisance of a mock sky drawn from the fit of the close pairs).

## 9F. Amendment of 2026-12-21 (second of that day): test WB3 stopped; its cells are carried, unchanged, to test WB4 on the same unread wide pairs

**Status: dated amendment.** §9A to §9E are not edited. Committed alone and pushed before the registration it serves (PREREG-DR4-WB4.md) and before
any motion of a wide pair of that test is requested from the archive. Written after test WB3 stopped at its power mark 3, a gate on mock skies, on
2026-12-21 (commits 882868a and 0e45381). §9D, and through it §9E, carries the rule of §9C that after a stop the wide pairs "may enter a later test
only under a new registration and a new dated amendment, both public before those pairs are pulled". This is that amendment; a reader should weigh it
as the fourth of its kind, written after three stops. The stop of WB3 was reported to the author on 2026-12-21 with the plan of WB4; the author has
not signed this amendment. Where this amendment and the registration's page differ on how a rule is applied, the page holds; the cells and their
amounts are those of this amendment.

1. **WB3.** It stopped before its wide pairs were pulled and contributes 0 (§9C item 2: "a stop, an unnamed outcome or a test not run: 0"). The
   anomaly-real number stays 35 and the mechanism number 8.
2. **The new test.** WB4: Newton against the Cadoni-Tuveri law at its predicted strength, on the same 11,348 wide pairs of the list frozen for WB1,
   none of whose motions has been read in DR4 or in EDR3. The close pairs of that list, which are read, fit the nuisances.
3. **Its cells.** Those of §9C item 2, unchanged: DETECTION +6, SUPPORT +3, LIMIT -3; a stop, an unnamed outcome or a test not run: 0. Its cell is the
   total movement of the anomaly-real number from 35 on DR4 binary kinematics; WB1, WB2, WB3 and WB4 together cannot move it by more than one cell.
   Test 4 is read beside an upward letter and moves no cell, as in §9C.
4. **What changes against WB3.** One grid: the noise factor of each stratum runs to 32.3, by two nodes more than in WB3 (16.5). The gate that stopped
   WB3 found up to 0.275 of the mock skies stopped at the read (0.290 in its repeat), against a line of 0.20; the share is counted in the one
   direction in which a mock sky can be read and is an upper value of what the rule of the real read would stop. By a count made after the verdict,
   most of those stops came from the end of that grid, next to which the real close pairs sit. Every random number of the mock and reference skies is
   drawn anew. The two gates on mock skies run in a fixed order, power mark 3 first, and the error rates only after it has passed. No line of WB3 is
   moved: the lines of §9E item 5 and those of power mark 3 (the hypotheses resolved, LIMIT and the upward letter within reach of at least 0.50 with
   the band and the one repeat, at most 0.20 of the mock skies stopped at the read) hold as they stood.
5. **What a reader should know of its power.** In WB3's power mark 3 the upward letter SUPPORT was within reach by 0.510 in its weakest case in the
   first run and by 0.520 in the repeat, against the line of 0.50, and DETECTION was not within reach. WB4 is about as likely to stop at the same gate
   as to pass it; a stop leaves the wide pairs unread and is cell 0.
6. **Unchanged from §9E:** items 4 and 5 as far as item 4 of this amendment does not change them, and item 6.

## 9G. Amendment of 2026-12-21 (third of that day): test WB4 stopped; test WB5 reads the same unread wide pairs under a plain rule, without the cell of +6

**Status: dated amendment.** §9A to §9F are not edited. Committed alone and pushed before the registration it serves (PREREG-DR4-WB5.md) and before
any motion of a wide pair of that test is requested from the archive. Written after test WB4 stopped at its power mark 3, a gate on mock skies, on
2026-12-21 (commits f8def15 and 03319a1). §9F carries the rule of §9C that after a stop the wide pairs "may enter a later test only under a new
registration and a new dated amendment, both public before those pairs are pulled". This is that amendment. A reader should weigh it as the fifth
of its kind, written after four stops, and as the first that changes what a letter requires: §9C to §9F carried the cells unchanged to tests
whose letters were defined alike; this one does not. The stop of WB4 was reported to the author on 2026-12-21 with a count of what each condition of
the letter rule had cost on the stored mock skies and with the proposal of WB5; the author answered yes and left the remaining choices, the cells
among them, to the program. He has not read this amendment. Where this amendment and the registration's page differ on how a rule is applied, the
page holds; the cells and their amounts are those of this amendment.

1. **WB4.** It stopped before its wide pairs were pulled and contributes 0 (§9C item 2: "a stop, an unnamed outcome or a test not run: 0"). The
   anomaly-real number stays 35 and the mechanism number 8.
2. **The new test.** WB5: Newton against the Cadoni-Tuveri law at its predicted strength, on the same 11,348 wide pairs of the list frozen for WB1,
   whose DR4 motions have not been requested and of which no relative velocity, from DR4 or from EDR3, has been computed or looked at, with the
   statistic, tables, grids and close-pair fit of WB4.
3. **What a letter requires now.** In each of the four readings of the real sky: for SUPPORT the statistic at least 10, the part of it that the
   wide pairs add to the close pairs above 0, and the statistic with the wide pairs' noise set free by up to two grid nodes at least 5; for LIMIT
   the same three with the signs turned (at most -10, below 0, at most -5). One condition more: the letter falls if the wide pairs fit the letter's
   hypothesis worse than all but 4 of 500 reference skies in both halves of the simulated populations, for either boost table (the page's section 3
   states both exactly). The conditions that the letters of §9C carried beyond their thresholds (the word of the reading, the signs in the clean
   strata, the resamples, the second reading), the stop at the read and the gates on mock skies before the pull are no longer conditions; the page
   prints beside the letter what the first of these would have said. They are dropped after four tests stopped at gates built on them or beside
   them, not because a wide pair was seen.
4. **Its cells.** SUPPORT +3, LIMIT -3, anything else 0. There is no DETECTION letter and no cell of +6: the largest upward cell is +3, half of the
   largest that §9C allowed, as the price of the dropped conditions. The cell is the total movement of the anomaly-real number from 35 on DR4
   binary kinematics; WB1 to WB5 together cannot move it by more than one cell. The mechanism number 8 does not move. Test 4, which §9C to §9F read
   beside an upward letter, is not run by WB5: a change, though it moved no cell.
5. **What a reader should know of its power and its errors.** The page's section 5 gives the counts made on mock skies before it was committed.
   They ask agreement of two readings where the real read asks four. The rule without its third number gave an upward letter in three tenths of
   Newtonian mock skies whose wide pairs were made about twice as noisy as their close pairs (noise factor two grid nodes higher). By the rule fixed before those counts SUPPORT then
   carried cell 0. The third number was declared after that failure, sized to the failing case, and counted once on new mock skies under a
   condition fixed before that count (at most 10 wrong letters in 200; it gave 3). On that the cell of +3 rests.
6. **After WB5.** Once its data step has opened the motions, the 11,348 wide pairs are read, whatever follows. If the test ends before that (the
   page's section 7), they stay unread and may enter a later test only under a new registration and a new dated amendment. The anomaly-real number
   can move again on DR4 binary kinematics only through a new registered test on pairs not read by then, under a new dated amendment.

## 9H. Note of 2026-12-25: the name and the scale of the law in §9C to §9G

**Status: dated note, not an amendment.** §9A to §9G and the registrations are not edited; no cell, rule, letter or number of §9A changes. Written
after the read of WB5.

§9C to §9G and the registrations of WB1 to WB5 call the tested law "the Cadoni-Tuveri law at its predicted strength". The tested function is the
fitting function of McGaugh, Lelli and Schombert (2016), which Cadoni and Tuveri (2019) recover with a0 = c H / 2 pi. Their derivation defines H = c /
L with L = sqrt(3 / Lambda), the constant de Sitter rate. Evaluated by us at H0 = 67.4 and 73.0 km/s/Mpc with Omega_Lambda = 0.685 that is a0 =
0.863e-10 and 0.934e-10 m/s^2, against the registered 1.042e-10 and 1.129e-10. Their paper prints no value of c H / 2 pi, and its introduction uses
the same letter for today's Hubble constant; the choice of today's rate is this program's. What was tested is unchanged, and the letter and the cell
of WB5 stand for that law. At the de Sitter scale the factor on a wide pair's speed far out is 1.114 and 1.126 against 1.144 and 1.158
(calcs/corr29_scale.py). No test was made at that scale.

## 10. Build list (revised)

Blocking items are marked ⛔ — no DR4 sky read until they pass.

- [x] **ADQL written and dry-run against DR3** (F10) — `calcs/dr4_dryrun_adql.py`,
      11/11 probes returning; DR3 row counts banked in `data/dr4_dryrun_adql.txt`
      as the day-one regression target.
- [ ] ⛔ **Loader identity regression** (F16, §8.4): EDR3 through the DR4 code
      path → 14,071 pairs and 1.078 (1.052–1.103) bit-exact, plus lnL-grade
      reader identity against a stored cube.
- [ ] ⛔ **Solution-type stratification** built and pre-committed (F7, §8.1).
- [ ] ⛔ **Firewall clause** adopted with named STOP letters (F5, §8.2).
- [ ] ⛔ **Trap-#26 known-outcome scoring of the P9 discriminator** under
      DR4-scaled errors (F11, §5.1). If the branches do not separate, P9 needs a
      new statistic **before** December.
- [ ] **Test 0 instrument**: NSS cross-match + efficiency surface + the
      conditioned 7J-z marginal (F8, §4), with the false-positive calibration
      (F9, §4.6).
- [ ] **Coverage checks**: P4 (F3, §6.2 — arithmetic drafted here, needs a stage
      to be quotable) and P10's ambient-split axis (F17, §5.8).
- [ ] **Pre-registrations** for each surviving test: letter grammar,
      gate → clause mapping (trap #11), injection power gate with a pre-stated
      STOP, between-draw estimator scatter measured by control variates
      (trap #22), bootstrap-grade quoting mandated in the letter (F4).
- [ ] **Credence map signed** (F14, §9) — main session only.
- [ ] **Documentation read** with an owner and a date: DR4 data model, known
      issues, astrometric solution description, NSS validation papers, release
      scenario page (F18, §3).
- [ ] **Error-model adapter**: convention pre-committed from the published data
      model, *before* any kinematics.
- [ ] **Census re-count script**: 4J/7K-b machinery, (band, cliff) convention
      frozen, leakage null recomputed under DR4 errors (F13, §5.4).
- [ ] **P12 instrument** built, or the row is honestly not a day-one item (§5.6).
- [ ] **DATA-ERA.md** split for the non-Gaia rows (F2, §6.3), with each row's
      named data requirement.
- [ ] **PREDICTIONS.md annotations** (annotations only — registered forms are
      immutable): P4's measured data requirement; P6's; P10's coverage note.
- [ ] **Repo visibility flip** (author's click) — blocks circulation, which
      outranks DR4 (§3).

---

## 11. Standing rules that survive into the DR4 era

Unchanged from DR4.md, restated: pre-reg before any run; bars locked before
data; the six-gate manifest audit after any refetch (stage9h); **no credence
movement outside pre-signed maps**; NOTES/LOG/LEDGER discipline unchanged. The
in-sample function freeze (PREDICTIONS §0) remains in force — DR4 is
out-of-sample territory, where function-level claims are allowed to move again.

Added by this revision: the firewall (§8.2), the trap-#26 pre-check (§8.3), the
identity regression (§8.4), the generated-view rule (§8.5), the rollback rule
(§3), and the explicit not-run list (§6.4).

---

## 12. Finding traceability

| Finding | Where addressed |
|---|---|
| F1 stale vs PREDICTIONS.md | §5.6 (P12), §5.7 (P8/P16), §5.8 (P10), §5.5 (P15 i), §8.5 (generated-view rule) |
| F2 non-Gaia rows | §6.3, §6.4 |
| F3 P4 infeasible | §6.2 (arithmetic attached) |
| F4 no numbers | every PROPOSED bar; §10 pre-registration item |
| F5 no firewall | §8.2 |
| F6 P7 misdescribed | §5.5 (rewritten) |
| F7 solution heterogeneity | §8.1 (with measured DR3 template), §6.1 |
| F8 NSS companion census | §4 (Test 0, first) |
| F9 NSS false positives | §4.6, §2 (four named DR3 sources) |
| F10 no data-access plan | §7, `calcs/dr4_dryrun_adql.py` |
| F11 trap #26 on P9 | §5.1 (blocking), §8.3 |
| F12 staleness of the width object | §5.1 (dose-curve restatement, upper-limit vocabulary) |
| F13 "~10×" unsourced | §5.4 (dropped; ratio statistic proposed), §7 (measured parent volume + risk axis) |
| F14 no credence map | §9 (skeleton, unsigned) |
| F15 timeline collision | §3 (date gate, repo dependency) |
| F16 no identity regression | §8.4 |
| F17 P10 missing + its bad news | §5.8 |
| F18 operational scaffolding | §3 (compute, rollback, documentation), §6.4 (not-run list), §7 (storage/quota) |

---

*Plan v2 ends. Nothing above is pre-registered or credence-signed; every bar
marked PROPOSED awaits its own bar-locking commit.*
