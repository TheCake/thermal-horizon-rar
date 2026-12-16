# thermal-horizon-rar

**Does gravity's strange behavior at the edges of galaxies follow the thermodynamics
of the universe's own horizon? A research program that tests that idea hard, run as
an open human + AI collaboration.**

*(Updated 2026-12-14. The citable versions of the results are the three papers:
[papers/paper1_wide_binaries.md](papers/paper1_wide_binaries.md) and
[papers/paper2_rar_coefficients.md](papers/paper2_rar_coefficients.md), archived
at DOI [10.5281/zenodo.22050990](https://doi.org/10.5281/zenodo.22050990), and
[papers/paperF_hubble_meter.md](papers/paperF_hubble_meter.md) (a Hubble-constant
meter built from the a0 = cH0/2pi inversion), archived at DOI
[10.5281/zenodo.22923373](https://doi.org/10.5281/zenodo.22923373).
The archived copies of the first two are drafts of September 2026 and predate
corrections 22 to 27; the files in this repository are the current drafts.
[PAPER.md](PAPER.md) is the frozen internal record the first two grew from, kept
with a running errata block. This is an active research program, not a settled
result, and none of it has yet been peer-reviewed.)*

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

- **A raw excess remains; the verdict is an upper limit.** Wide binaries show
  a median velocity excess of about 6% over Newton (1.060, 68% interval 1.038–1.082).
  The forward model, with the measured hidden-companion population and the error
  model included, absorbs a sixth to a third of that excess; the rest is a residual
  the model does not account for, carried at small statistical weight. Paper 1's
  headline is an **upper limit**: on the cleanest astrometric strata, a boost at or
  above half the value galaxies would imply is excluded and zero is preferred. In the
  full sample the fitted amplitude trades against the hidden-companion fraction: zero
  at the face-value photometric companion rate, 0.8–0.9 of the galactic value one
  grid step below the fitted fraction. The remaining question is a companion census,
  which Gaia DR4 will measure directly. The paper's job is that accounting, in the open.

  *Notice, 2026-12-16: this verdict is withdrawn pending a revised draft. The limit
  rested on an eccentricity convention of the stratified model that the data disfavour.
  With that component fitted, half strength is disfavoured by 5 to 8 log-likelihood
  units (5 to 9 over all variants run), which is not an exclusion: the likelihood is
  uneven by as much from one amplitude value to the next, and Newtonian synthetic skies
  fitted across model populations look like the real sky in a third to two thirds of
  cases. Neither a limit nor an amplitude is resolved. See the notice at the top of
  [Paper 1](papers/paper1_wide_binaries.md).*
- **Direction matters.** Added as a second observable, the velocity–separation
  *angle* caught a defect in our own pipeline: under the original selection window a
  velocity-only fit reported a boost that the angle data vetoed, and an external audit
  then traced the contrast to the window itself (corrections 22 and 23, both repaired).
  Under the corrected window the two channels agree. Much of the published
  disagreement in this field traces to sample construction and to the shared
  companion and error budget; whether a small real boost remains is not settled.
- **The error model is itself a finding.** The joint fits ask for pair-level velocity
  errors two to three times the formal Gaia values, with the origin (instrumental or
  astrophysical) left open for Gaia DR4. We measured this, over-claimed it, and then
  re-measured it honestly: our strongest calibration of the factor failed a
  null-injection test and was withdrawn in public as correction #21.
- **The galaxy side tests a published prediction ladder.** Treating the 2019
  Cadoni–Tuveri identity as parameter-free predictions: the leading coefficient is
  measured at c₁ ≈ 0.26–0.45 (zero excluded; the wider bootstrap bands all
  contain the predicted ½), the screening index is consistent with ½, and hierarchical fits return
  a₀ = (1.04–1.13)×10⁻¹⁰ m s⁻², consistent with the horizon temperature scale cH₀/2π.
- **A mechanism candidate exists but carries low credence.** A thermal-horizon
  mechanism is developed in a third, unpublished paper; after our own tests struck
  down its strongest form we carry it at roughly 8%. None of the measurements above
  depend on it. (Its core lending process is even buildable on a superconducting
  circuit bench, which would validate the mechanism class, not gravity itself.)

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
- **The error model is a result, not an input.** The joint fits demand pair-level
  velocity errors two to three times the formal Gaia values. We calibrated that demand,
  withdrew our strongest calibration when it failed a null test (correction #21),
  and kept the weaker, null-controlled version; the origin of the extra width is
  left open for Gaia DR4.

Within that accounting, the published Newtonian preference, the published
detections, and our upper limit are arithmetically compatible: much of the
disagreement traces to sample construction and the shared error model. Whether a
small real boost remains below the limit is what Gaia DR4's companion census and
pair-level error model will decide.

**The DR4 table of outcomes was fixed in advance.** On 2026-12-02, less than two
hours before the announced public release of Gaia DR4 and before reading any DR4
data, we committed a table that says how far each named outcome of the DR4 tests
will move our stated probability that the wide-binary anomaly is real, starting
from 35% (lowered that morning from 53%): [DR4.md](DR4.md), Section 9A, archived
at DOI [10.5281/zenodo.24745744](https://doi.org/10.5281/zenodo.24745744). The
registration is late and partial, and Section 9A says so (the file's header,
written in August, predates it). The rule for counting companions in the first
test will be registered before any DR4 table is queried. The sample definitions
of the later tests will be registered after that first result is known and
before any DR4 kinematics are read. No DR4 result is reported here yet.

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
  their result is an upper limit that allows zero, so the cross-system case rests for
  now on the galaxy side alone: the acceleration scale matching cH₀/2π and the
  coefficient tests. We say this and no more.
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
  the binary forward model, two found by an outside AI audit of the public code and one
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
  reversal as an established result and states what stays open. The latest is
  correction 27: Paper 1 had formed each pair's relative velocity by differencing the
  two stars' catalogued proper-motion components directly, without removing the turn of
  the east and north axes between the two positions on the sky. With that term removed
  and the paper's numbers recomputed on the same 14,071 pairs, the median ratio falls from
  1.078 to 1.060, the census of fast perpendicular pairs from nine to eight with a
  third of its members changed, and the full-sample amplitudes move from 0.64 and 0.68
  to 0.57 and 0.77 (0.42 and 0.62 under the older rule of correction 25, where the fit
  no longer receives a classification); the upper limit on the cleanest strata stands
  (12–31 units where it was 13–34). The stratified fits behind that limit were refitted
  in the same correction: they had been made a day before the noise term of the model's
  selection window took its present value and had not been run again.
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

Start reading with the three papers in [papers/](papers/) (or the archived PDFs
at [10.5281/zenodo.22050990](https://doi.org/10.5281/zenodo.22050990) and
[10.5281/zenodo.22923373](https://doi.org/10.5281/zenodo.22923373)), then
[NOTES-horizon-inertia.md](NOTES-horizon-inertia.md) (the chronological lab
notebook, retractions included) and [LOG.md](LOG.md) (the one-line-per-stage
program log).

## License

CC-BY-4.0. Use it, check it, break it — an issue that survives our gates is a
contribution.
