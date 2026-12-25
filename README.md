# thermal-horizon-rar

**Does gravity's strange behavior at the edges of galaxies follow the thermodynamics
of the universe's own horizon? A research program that tests that idea hard, run as
an open human + AI collaboration.**

Updated 2026-12-25. The papers and their states:

- [Paper 1](papers/paper1_wide_binaries.md), wide binaries (version 0.23): its limit
  is withdrawn and its excess is not established; two photometric results stand; a
  later Gaia DR4 test prefers Newtonian gravity to the law at full strength and does
  not constrain weaker strengths.
- [Paper 2](papers/paper2_rar_coefficients.md), galaxy coefficients (version 0.17,
  new title): the fitted coefficient, screening index and scale stand; the scale as a
  derived value and the reversal in gas-dominated galaxies do not; whether the scale
  changes with redshift is open.
- [Paper 3](papers/paper3_mechanism.md), a thermal-horizon mechanism: archived, not
  maintained; its mathematics stands as statements about a model, but the exchange it
  proposes falls short of the required rate by a factor of about 40.
- [Paper F](papers/paperF_hubble_meter.md), a Hubble-constant meter from galaxy
  rotation curves: archived, not maintained; the fitted scale stands, its conversion
  to H₀ depends on which expansion rate sets the scale.
- [PAPER.md](PAPER.md), the internal record that Papers 1 and 2 grew from: archived
  with its errata.
- [PAPER4-SEED.md](PAPER4-SEED.md), an essay of ideas: archived as a dated
  speculation.

Papers 1 and 2 are deposited at DOI
[10.5281/zenodo.22050990](https://doi.org/10.5281/zenodo.22050990) and Paper F at DOI
[10.5281/zenodo.22923373](https://doi.org/10.5281/zenodo.22923373). The deposited
copies of Papers 1 and 2 are drafts of September 2026: they predate corrections 22 to
27 and the later notices of corrections 28 to 30, and they still state claims that
are withdrawn here. This is an active research program, not a settled result, and
none of it has yet been peer-reviewed.

---

## The problem, in plain words

Stars at the outer edges of galaxies orbit **too fast**. Given the matter we can see,
gravity out there should be weaker than what the stars' motion tells us. The two
classic answers:

1. **Dark matter**: there's invisible stuff adding gravity.
2. **Modified gravity**: the law of gravity itself changes when accelerations get
   absurdly tiny (below about a₀ ≈ 1.2×10⁻¹⁰ m/s², roughly a *hundred-billionth* of
   what you feel standing on Earth).

Two strange facts sit under this program:

- **Strange fact 1.** That tiny threshold a₀ is, numerically, the acceleration scale
  built from the universe's expansion rate: a₀ ≈ cH₀/2π. That's the combination that
  sets the **temperature of the cosmic horizon**: the faint thermal glow that de
  Sitter space is predicted to have. Why would galaxy edges know about that?
- **Strange fact 2.** When you plot observed gravity against Newtonian gravity for
  thousands of points in 153 galaxies (the "radial acceleration relation," RAR), the
  standard empirical fit to the measured curve is, as an algebraic identity,

  ν = 1 + **n_BE**(x),  x = √(g_N/a₀)

  where n_BE is the **Bose–Einstein occupation**: the formula that counts how many
  photons a warm object holds at each frequency. The extra gravity looks like a
  **thermal population**. (This identity and its horizon derivation were published by
  Cadoni & Tuveri in 2019; that credit is theirs. Our program is the *testing*:
  as far as we can find, nobody had ever tested the reading's quantitative structure
  against data before.)

*Notice, 2026-12-25 (correction 29). Strange fact 2 credits Cadoni & Tuveri (2019) with
more than they show; strange fact 1 ties today's rate to a temperature of the constant
de Sitter rate. The paper's derivation defines H = c/L with L = √(3/Λ); we evaluate a₀ =
0.863×10⁻¹⁰ m s⁻² (H₀ = 67.4 km/s/Mpc, Ω_Λ = 0.685), against 1.042×10⁻¹⁰ from today's
rate. The paper prints no value of cH/2π, and its introduction uses the same letter for
today's Hubble constant; today's rate, or a scale following it in time, is our reading.
Its first derivation gives another function; a second, with an added equality, the
fitted curve. Its authors leave lensing untreated. By our calculation their printed
metric bends light by half of the extra deflection that mass with the same extra pull
would give; published lensing shows no such deficit (notices in the papers). Of the five
DR4 tests registered on new wide pairs (WB1 to WB5) only WB5 was completed; its result
stands for the law at a₀ = cH₀/2π. No test was made at the de Sitter scale, where a very
wide pair, on average, would move 1.114 to 1.126 times as fast as under Newton
(registered: 1.144 to 1.158). Galaxy fits agree with today's rate; against the de Sitter
scale the occupation fit is 22 per cent high (13 at H₀ = 73.0; calcs/corr29_scale.py).*

## What we actually did

Two datasets, chosen because they can check each other:

- **153 galaxy rotation curves** (the quality-cut subset of the 175-galaxy
  SPARC release).
- **14,071 extremely wide binary stars** from Gaia: pairs so far apart (thousands of
  astronomical units) that their mutual pull sits in the same tiny-acceleration regime
  as galaxy edges. **Dark matter has no room there:** no dark-matter model
  puts meaningful invisible mass between two stars 10,000 AU apart, so if wide
  binaries misbehave the same way galaxies do, dark matter cannot be the
  explanation.

Highlights (each number has a script, an output file, and a row in the audited
[LEDGER.csv](LEDGER.csv); the papers state each with its full error budget):

- **The raw excess is not established, and the forward-model test does not decide.** The
  scaled velocities of the wide pairs are about 6% above those of the close pairs in the
  median (1.060, 68% interval 1.038–1.082). Newton itself gives a ratio of 1.02 to 1.09,
  depending on the eccentricities and hidden companions assumed. The ratio lies above
  the 1.010 to 1.020 of our forward model, but inside the range of 1.02 to 1.09, so it does
  not establish an excess; an excess is not shown to be absent either.
  The limit Paper 1 stated on the cleanest pairs was withdrawn on
  2026-12-16: it rested on a fixed share of very eccentric orbits that the data
  disfavour. With that share fitted or held near its preferred value, half the
  galactic strength is disfavoured by 4.7 to 9.3 log-likelihood units in
  single-population fits and by 4.5 and 9.4 in combined fits whose calibration failed:
  short of an exclusion, and no boost is established. Every fit of this
  EDR3 analysis at non-zero boost, these included, read its simulated orbits at wrongly
  distributed phases, a defect found the same day; the fitted non-zero amplitudes are kept
  for the record only. (The Gaia DR4 test described below used corrected orbits.)
  In the full sample the amplitude traded against the companion
  fraction: zero at the face-value photometric companion rate,
  0.8–0.9 of the galactic value one grid step lower.
  Gaia DR4 can measure companions
  directly. See the notice in [Paper 1](papers/paper1_wide_binaries.md).
- **Direction matters.** Added as a second observable, the velocity–separation
  *angle* caught a defect in our own pipeline: under the original selection window a
  velocity-only fit reported a boost that the angle data vetoed, and an external audit
  then traced the contrast to the window itself (corrections 22 and 23, both repaired).
  Under the corrected window the two channels agreed, in fits that have the phase
  defect named above and are kept for the record. Our earlier conclusion that much of the
  published disagreement in this field traces to sample construction and to the shared
  companion and error budget rests partly on such fits and is no longer relied on.
  Whether a small real boost remains is not settled.
- **The error model is an open question.** The joint fits of the EDR3 analysis,
  now kept for the record only, asked for pair-level velocity errors two to three times
  the formal Gaia values, with the origin (instrumental or astrophysical) left open for
  Gaia DR4.
  We measured this, over-claimed it, and then
  re-measured it honestly: our strongest calibration of the factor failed a
  null-injection test and was withdrawn in public as correction #21.
- **The galaxy side tests a published law.** The law of the 2019
  Cadoni–Tuveri identity predicts ½ for the leading coefficient and ½ for the screening
  index. The leading coefficient is measured at 0.45 (0.39–0.52) with one mass-to-light
  ratio for all galaxies and 0.26 (0.21–0.31) with one per galaxy. Profile likelihoods
  exclude zero, but bootstraps disfavour it without excluding it; their wider bands
  contain ½. The screening index is 0.58 ± 0.12, consistent with ½. Hierarchical fits with
  four functions give scales of 1.054 to 1.134 × 10⁻¹⁰ m s⁻². Together they
  cover about the range that cH₀/2π spans at today's expansion rate for H₀ between 67.4
  and 73.0 (1.042 to 1.129), but that rate is our choice, not a derived value: the 2019
  paper uses the constant de Sitter rate, and the fits lie 22 to 31 per cent above its
  scale at H₀ = 67.4 (13 to 21 at 73.0). No function is singled out: a rival with
  coefficient ¼ fits better than that law by 8 in −2 ln L.
- **A mechanism candidate exists but carries low credence.** A thermal-horizon
  mechanism is developed in a third, unpublished paper (archived on 2026-12-25). By
  our own calculation the exchange it proposes falls short of the required rate by a
  factor of about 40. We give the mechanism roughly 8 per cent, conditional on the
  low-acceleration anomaly being real. None of the measurements above depend on it.
  (Its core lending process is even buildable on a superconducting circuit bench,
  which would validate the mechanism class, not gravity itself.)

## Where this sits in the wide-binary debate

The field currently disagrees loudly: Banik et al. (2024) report a 16–19σ
preference for Newtonian gravity; Chae (2023–2026) reports detections of a
low-acceleration boost. Our analysis differs from both in three ways, and the
differences are the point:

- **A second observable.** The headline analyses on both sides fit velocity
  distributions; we fit the joint distribution of the velocity *and* the
  velocity–separation angle. The direction channel polices contaminants that the
  velocity channel absorbs.
- **The companion sector is measured, not assumed.** We measure the hidden-companion
  host rate photometrically (it is high, supporting Chae's critique of hard
  caps on the companion fraction)
  and the inner mass-ratio distribution (it is strongly twin-heavy, which makes
  those companions' kinematic effect small, closer to Banik's treatment in outcome).
  The two camps' companion choices turn out to be different points on one measured
  axis.
- **The error model is fitted, not assumed.** The joint fits, now kept for the
  record only, asked for pair-level velocity errors two to three times the formal Gaia
  values. We calibrated that demand, withdrew that calibration when it failed a null test
  (correction #21), and were left with what the joint fits themselves ask for, which no
  independent calibration supports; the origin of the extra width was
  left open for Gaia DR4 (what DR4 has shown since is in the status paragraph below).

Version 0.22 of Paper 1 concluded that the published analyses it re-measured (the
modelling choices of Banik et al. and the selection of Cookson et al.) are compatible
within that accounting, and that the disagreement lies in sample construction and the
shared error model. That conclusion rests partly on fits with the phase
defect named above and is kept for the record only.
Our own upper limit on the
cleanest pairs was withdrawn on 2026-12-16 (the notice of that date in Paper 1):
under the present model those fits neither exclude half the galactic strength
nor show a boost.

**The DR4 outcome table was fixed in advance and amended before the wide pairs
were read; one registered DR4 test is complete.** On 2026-12-02, less than two
hours before the announced public release of Gaia DR4 and before reading any DR4
data, we committed a table that says how far each named outcome of the DR4 tests
moves our stated probability that the wide-binary anomaly is real, starting from
35% (lowered that morning from 53%): [DR4.md](DR4.md), Section 9A, archived at
DOI [10.5281/zenodo.24745744](https://doi.org/10.5281/zenodo.24745744). The
registration is late and partial, and Section 9A says so (the file's header,
written in August, predates it).

Status on 2026-12-25. A test registered before the DR4 motions of its wide pairs
were requested ([PREREG-DR4-WB5.md](PREREG-DR4-WB5.md)) compared Newtonian
gravity with the law ν(y) = 1/(1 − e^(−√y)), a₀ = cH₀/2π, at full strength and
scaled to today's expansion rate.
Its 38,727 pairs are not in Paper 1 (11,348 of them at 2 to 50 kAU):
they meet the precision cut with forecast DR4 errors where Paper 1 asks it of
EDR3 errors, or lie at 200 to 250 pc. All four comparisons fixed in advance
favour Newton, by 81 to 100 log-evidence units against a threshold of 10. This
assumes 20 per cent of very eccentric orbits; computed afterwards, the margin is
34 to 127 units for 10 to 25 per cent. The model fits the close pairs only with
formal velocity errors enlarged 4 to 12 times. The fits of Newton and of the law
settle on different scatter, so the margin is not plainly one of speed; in a later
look at the same data and the same simulated orbits, which is not a test, the
margin stayed beyond the threshold when both were given the same scatter, set at
the best values of either fit ([DR4-WB5-LOOK.md](DR4-WB5-LOOK.md)). The test did
not cover weaker strengths or the lower de Sitter scale.
The probability moves
from 35% to 32%; the mechanism figure of 8% does not move. The step of three
points is the one that the table of 2026-12-02 assigns to an outcome of this
kind, carried over to the tests on these pairs by an amendment of 2026-12-19
([DR4.md](DR4.md), Section 9C), before any DR4 motion of these pairs was read.
An amendment of 2026-12-21 (Section 9G), made after four earlier tests on these
pairs had stopped at their own checks and before the wide pairs' motions were
requested, relaxed the conditions for an outcome and removed the larger upward
step.

A descriptive analysis of the same pairs and of Paper 1's, not a test
([DR4-OPEN-READ.md](DR4-OPEN-READ.md)), finds DR4 parallax errors within about
10% of the formal ones for clean pairs, EDR3 relative proper-motion errors too
small by a factor of about 1.4 for clean pairs beyond 2 kAU, and a star with an
acceleration or orbit solution in 14.1% of all pairs. If the proper-motion
errors behave like the parallax errors, measurement noise does not explain the
extra width that the fits ask for. Clean wide pairs at 2 to 6 and 6 to 20 kAU
are compared with the close pairs, relative to a Newtonian reference simulated
pair by pair, on both samples together (those of the test and Paper 1's own;
ranges are 5th to 95th percentiles over resamples). The median velocities give
0.987 [0.966, 1.014] and 0.995 [0.964, 1.023], with eccentricities fitted in
each bin in a form that does not fully describe the pairs below 6 kAU; Paper 1's
pairs alone give 1.04 [1.00, 1.09] and 0.99 [0.92, 1.03]. A second statistic,
which needs no fitted eccentricities if their distribution is the same at all
semi-major axes, gives 1.013 [0.997, 1.028] and 1.024 [1.004, 1.043]. Newton
gives 1.00 for it without hidden companions and 1.025 and 1.021 with a share of
them matched to the fastest pairs, so the small excess at 6 to 20 kAU is of the
size such companions give; pairs whose two stars both lie within 0.4 mag of the
main sequence give 1.006 [0.982, 1.031] there. The test's tables give 1.048 and
1.105 for the law's median velocities; the two samples together show no change
of that size in either statistic. Taken apart, with no reading fixed beforehand,
Paper 1's pairs give 1.055 [1.028, 1.085] and 1.010 [0.975, 1.047] by the second
statistic and the test's pairs 0.992 [0.974, 1.009] and 1.019 [0.997, 1.042].
With both stars on the main sequence Paper 1's pairs give 1.062 [1.030, 1.095]
at 2 to 6 kAU, 3.4 times the scatter of their Newtonian simulations above the
mean, against 0.995 [0.974, 1.018] for the test's pairs, and both samples give
1.00 at 6 to 20 kAU, where the law's factor is larger. The samples differ at 2
to 6 kAU mainly through the close pairs used for comparison; the difference is
not understood. Photometric mass errors that depend only on a star's absolute
magnitude and height above the main sequence do not explain Paper 1's
main-sequence value of 1.062: with true masses 0.8 to 1.6 times the photometric
ones they raise it by at most 1.3%, and with the close pairs weighted to the
wide pairs' mix of these properties it is 1.063 [1.030, 1.096]. The second
statistic exceeds the median one by 2.7 and 2.5 times the scatter of their
difference in Newtonian simulations, which is unexplained, and it puts the
pairs' dynamical masses at 1.15 to 1.22 times their photometric ones for the
assumed distribution of semi-major axes, which is not explained either. At 20 to
50 kAU no value is quoted, because the checks on simulated data fail there. For
Paper 1's pairs the Newtonian value of the ratio of median velocities that the
paper reports as a residual (1.060 against 1.010 to 1.020 modelled) is 1.02 to
1.09, depending on the eccentricity law and the hidden companions assumed, so
the residual does not establish an excess; the paper's notice of 2026-12-22,
updated on 2026-12-23, gives the numbers and the cautions. The records name the
files with the archive job identifiers and creation times.

## What we do NOT claim

- **The Saturn problem is real and carried openly.** In the field formulation, our
  rule (like every relative of MOND we tested) predicts a solar-system quadrupole
  several times above the Cassini bound. A trajectory-level formulation of the same
  measured function passes Saturn by an enormous margin, so the tension is a property
  of the formulation, not of the measured curve, but data do not yet decide between
  the formulations, and the papers say so.
- **Galaxy clusters are not addressed.**
- **Dark matter is not "disproven."** On galaxies alone, dark-matter-plus-feedback
  can mimic a lot. The binaries probe a regime where dark matter cannot act, but
  they establish no boost so far (our EDR3 limit is withdrawn, and a registered Gaia DR4
  test prefers Newton to the law at full strength), so no case that joins galaxies
  and binaries stands for now. What remains is on the galaxy side alone: the coefficient
  tests, and a fitted scale that agrees with cH₀/2π at today's expansion rate, which is our choice of rate
  and not a derived value.
  We say this and no more.
- Nothing here has passed peer review yet. Credences are stated with numbers
  throughout the notebook, and they are nowhere near certainty.

## The honesty machine (why you might take this seriously)

This program's identity is its discipline:

- **Pre-registration by git commit.** Every test's bars, including what counts as
  *failure*, are committed *before* the test runs. The hash is the timestamp.
- **The measurement ledger.** [LEDGER.csv](LEDGER.csv) holds every headline number
  with its script, output file, and status (current / co-quoted / superseded /
  retracted; superseded numbers are pointed forward, never deleted). Six audit
  gates verify it mechanically, including grepping quoted values against the actual
  stage outputs.
- **Twenty-seven corrections and counting.** The program's lab notebook logs every
  retraction and correction, and Paper 1's Appendix A lists those that changed the
  paper's conclusions. They include the embarrassing ones (a claimed priority that a
  careful read revoked; three hallucinated citations caught by primary-source rules; a
  headline significance that deflated 4× under an honest error model; a headline
  calibration claim withdrawn after it failed a null-injection test; three defects in
  the binary forward model up to correction 27,
  two found by an outside AI audit of the public code and one
  by a fresh re-derivation, each pre-registered before its repair). Correction 25: two
  sets of fits in Paper 1 had used different rules for how much of a
  hidden companion's orbital motion survives in a Gaia proper motion. Re-measured under
  the newer rule on the same EDR3 data, with tolerances committed before the run (about
  seven hours after the Gaia DR4 release; no DR4 table had been queried), the
  full-sample amplitude rose from 0.52 and 0.59 to 0.64 and 0.68, outside those
  tolerances; the fit stayed classified as ambiguous. Correction 26: Paper
  2 had reported that gas-dominated galaxies fit a coefficient of the opposite sign,
  through eight controls. That fit lay at the upper bound of a nuisance parameter, the
  mass-to-light ratio of the stellar disk. A clearly negative value is obtained only
  with stellar disks 2.5 to 3.5 times heavier than the population value; at the
  population value the coefficient is consistent with zero. Paper 2 (Section 8) withdraws the
  reversal as an established result and states what stays open. Correction 27:
  Paper 1 had formed each pair's relative velocity by differencing the
  two stars' catalogued proper-motion components directly, without removing the turn of
  the east and north axes between the two positions on the sky. With that term removed
  and the paper's numbers recomputed on the same 14,071 pairs, the median ratio falls from
  1.078 to 1.060, the census of fast perpendicular pairs from nine to eight with a
  third of its members changed, and the full-sample amplitudes move from 0.64 and 0.68
  to 0.57 and 0.77 (0.42 and 0.62 under the older rule of correction 25, where the fit
  no longer receives a classification); the upper limit on the cleanest strata stood at that time
  (12–31 units where it was 13–34). The stratified fits behind that limit were refitted
  in the same correction: they had been made a day before the noise term of the model's
  selection window took its present value and had not been run again. That limit was
  withdrawn on 2026-12-16 (the notice of that date in Paper 1).
  Corrections 28 to 30 came after correction 27; they are in the dated notices, the
  abstracts and the errata of the papers. Correction 31 (2026-12-25) brings this page
  into line with those abstracts; the paragraph on the DR4 test also gives the outcome of
  one later look that is not yet in them.
  Wrong things die fast and publicly here.
- **Signed falsifiers.** [PREDICTIONS.md](PREDICTIONS.md) lists the predictions with
  numeric kill conditions, including the parameter-free ones (example: the tail
  exponent can never exceed ¾; one clean void galaxy beyond that kills the
  construction).

## An open human + AI collaboration

This program is my work in collaboration with multiple AI models. The main
one is Anthropic's Claude, the Fable 5 model, and the commits are
co-authored to say so. The speed is the point: research iteration here runs
in minutes, not days. An idea becomes code, the code becomes a result, and
wrong turns usually die within the hour they appear. What keeps that speed
honest is the checking: all simulation code is re-read multiple times and
gated before its numbers count, and the physics is held to the same bar,
with every derivation re-checked by the models before it enters the record.
My mistakes and the models' are both logged in Appendix A. Along the way I
discussed parts of the work with other platforms, mainly xAI's Grok and an
OpenAI model. Those exchanges led to correction #20 (the OpenAI model) and, through
an audit of the public code, to corrections #22 and #23 (Grok). All the
simulation work ran on a single desktop with one RTX 5090. My rough guess
at the cost so far: a few hundred hours of my time, tens of GPU-hours, and
a few hundred million tokens generated by the models, with tens of billions
processed once you count every re-read of the growing record.

## Reproduce it

Three commands from a fresh clone (Windows `py`; on Linux/macOS use
`python3`):

```
py -m pip install -r requirements.txt
py calcs/stage6q_worldtable.py   # audit the ledger + committed outputs (<1 s, no data needed)
py calcs/fetch_inputs.py         # fetch SPARC + the EDR3 catalog (1.4 GB), verify every hash
```

The fetch script proves your inputs byte-identical to the papers' (it
checks the pre-registered SHA256 manifest, including an aggregate hash
over the 175 SPARC rotation curves). Then [REPRO.md](REPRO.md) walks the
rest: recomputing the provenance invariants, regenerating every paper
figure with its gates, and re-deriving headline numbers from the ledger.
A GPU is needed only for the wide-binary population fits; the
whole galaxy side, including the Hubble-meter stages, is plain CPU, and
the binary fits' posterior cubes are committed so downstream analyses
re-run without refitting.

Start reading with the abstracts of Papers 1 and 2 ([papers/](papers/); the
deposited PDFs are older drafts with the earlier abstracts), then
[NOTES-horizon-inertia.md](NOTES-horizon-inertia.md) (the chronological lab
notebook, retractions included) and [LOG.md](LOG.md) (the one-line-per-stage
program log).

## License

CC-BY-4.0. Use it, check it, break it — an issue that survives our gates is a
contribution.
