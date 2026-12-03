# Gaia DR4: what the release papers say about stellar companions

Reading record for the Test 0 counting rule, second part. Written on 2026-12-02,
the day of the Gaia DR4 release, after the record of the release documentation
([DR4-T0-READING.md](DR4-T0-READING.md), commit 2fcb0d4). Like that file it
reports what we read. It is not the counting rule and it decides nothing: where
it names a choice, the choice is left to the rule.

## 1. What this file is

This project measures the relative velocities of wide binary stars in Gaia EDR3
and asks whether they exceed the Newtonian expectation at low accelerations
([Paper 1](papers/paper1_wide_binaries.md)). The main known source of a false
excess is a close companion that Gaia did not separate from its host star. Test 0
of the project's DR4 plan ([DR4.md](DR4.md), with its Section 9A committed in
84f9de6 on 2026-12-02 at 09:12 UTC, before the release) asks what fraction of the
stars of our sample have such a companion according to Gaia DR4.

The plan asks us to "read the DR4 known-issues page and the NSS validation
papers on day one, before any cross-match" (plan, 4.6). The known-issues page and
the documentation were read first and are reported in the earlier record. The
papers could not be fetched automatically. One of us downloaded them in a browser
in the afternoon of the release day, and this file reports them.

State at the commit of this file:

- We have queried no DR4 table, row counts included. What we know of the
  tables comes from the documentation's descriptions of them. We have made no
  cross-match and we hold no DR4 value for any star of the sample.
- The counting rule is not written yet. The plan says of it: "It is due by
  2026-12-31. Without it Test 0 is POWER-FAIL, and a missed date is reported as a
  failure of this plan." (plan, 9A.3) POWER-FAIL is the plan's name for the
  outcome in which Test 0 cannot decide; the plan's table of outcomes describes
  it as the efficiency floor not being met. It leaves unchanged the probability
  that the project states for the excess being real.
- Nine papers that ESA lists as available are not in the downloaded folder
  (Section 2.3). Two of them bear on companions: Bashi et al. on the
  spectroscopy of astrometric binaries, and Harrison et al. (2023) on the
  pipeline of route 4. A third, which we take to be Lindegren et al. (2026),
  is cited for a bias in the parallaxes of sources less than about 4 arcsec
  apart (Section 7). We have not read them.
- Six more papers on companions are marked by ESA as expected in 2027 and
  cannot be read before the rule is due (Section 2.3).

How this file cites.

- Words in double quotes are copied from the source named in the parentheses
  that follow them. (216, p. 3) is page 3 of the paper whose file name holds 216;
  Section 2.2 lists the papers. (plan, 9A.3) is Section 9A.3 of DR4.md as
  committed in 84f9de6, and (plan, 9A) the opening text of its Section 9A.
  (reading record) is the earlier record, DR4-T0-READING.md.
  The page is the page of the saved PDF on which the passage starts. Most of the
  files are manuscripts in the journal's proof format, so a published version
  may number its pages differently.
- Typographic characters of the sources are written in plain ASCII. Three dots
  inside a quotation stand for words or symbols we left out; where it is a
  symbol, the sentence around the quotation says which. Where a quoted sentence
  runs across a page break, the three dots can also stand for the header of the
  new page. Where a source prints a formula, we give it in words outside the
  quotation marks.
- Every quotation was compared by a script with the text extracted from the
  saved PDF: [calcs/dr4_quote_check.py](calcs/dr4_quote_check.py), output
  [data/dr4_papers_quote_check.txt](data/dr4_papers_quote_check.txt).
- A number that is not printed in a paper was computed from printed numbers by
  [calcs/dr4_papers_facts.py](calcs/dr4_papers_facts.py), output
  [data/dr4_papers_facts.txt](data/dr4_papers_facts.txt).
- A paragraph or list item that starts with the words Our note is our inference
  or our arithmetic, not a statement of a source.
- Section N is a section of this file. Inside a quotation, section, table and
  figure numbers are the source's own. Doc N is a section or table of the Gaia
  DR4 documentation, release 1.0, as in the earlier record.

Terms used below.

- The sample: the 14,071 wide pairs (28,142 stars) of Paper 1, selected from
  EDR3, all within 200 pc.
- A route: one of the six ways in which DR4 can label a star as having a
  companion, numbered as in Section 3 of the earlier record. Route 1 is the main
  search for unresolved astrometric binaries, route 2 the second orbit search
  built for exoplanets, route 3 the joint solution of resolved pairs, route 4
  the image analysis of the surroundings of each source, route 5 the
  spectroscopic and eclipsing binaries, route 6 the combined solutions.
- NSS: non-single star, the name of the DR4 tables that hold these labels.
- Detection efficiency: of the stars that have a companion of a given kind, the
  fraction that DR4 labels. The papers mostly say completeness.
- The model: the population of unresolved companions that Paper 1 places on the
  stars of the sample to predict the part of the relative velocities that such
  companions cause. Its companions lie within 130 au of their host.
- A letter: the plan's word for a registered outcome of a test that moves the
  probability the project states for the excess being real. For Test 0 the
  letters are LOW and HIGH: the interval measured for the rate of companions
  lies entirely below 0.20, or entirely above 0.26, in both of the two ways in
  which the plan states the rate. Rule 7 of the plan, quoted in Section 4.5,
  says when a letter counts.

## 2. Sources

### 2.1 What was downloaded

The files were saved by hand in a browser on 2026-12-02 between 14:46 and 15:10
UTC, from the shared folder and the journal pages that ESA's list of DR4 papers
links to. There are 52 PDF files with 1,355 pages: one archive of 486,656,069
bytes that unpacked to 48 files, three files that carry the journal's file names
(aa62345-26, aa62807-26, aa63254-26), and ESA's list itself, printed to a PDF.
Two of the journal files are later versions of manuscripts that are also in the
archive, so the folder holds 49 different papers.

The papers are their authors' manuscripts and are not copied into this
repository. [data/dr4_papers_manifest.txt](data/dr4_papers_manifest.txt) gives
for every file the time it was saved, its size, its sha256, its number of pages,
how it was read, and its title as printed
([calcs/dr4_papers_manifest.py](calcs/dr4_papers_manifest.py)). The archive's
sha256 is 3b1a721aff7a24e8e101d47d4b25c530bb927b6790ee06ff943aca81fa878b5a.

How a paper was read is one of three words in the manifest.

- full: read from the first page to the last for this project. 12 papers (14
  files with the two later versions) and ESA's list.
- reduced: the sections on methods, completeness and published statistics read,
  the rest searched by keyword. 3 papers.
- sweep: searched by keyword (binaries, companions, completeness, detection
  efficiency, selection function, wide pairs, tests of gravity), and the
  passages found read in context. 34 papers.

Our working notes on the papers (4,979 lines of extracts with pages) are kept
outside the repository, because they reproduce long passages of manuscripts
that are not ours to redistribute. Their sha256 at the time of this commit is
c5a9443c7047331767ad7c1111bbd0191a5ac3d806b6ca20b21bea7aebbd920b. The
quotations and numbers of this file were checked again at the source,
independently of those notes. A statement that something is absent from the
papers rests on the reading and on the keyword search described in Section 3,
and is only as good as they are.

### 2.2 The papers named in this file

| Tag | Title | First author | Pages | Read |
|---|---|---|---|---|
| 216 | Astrometric Binary Processing | F. Arenou | 21 | full |
| 299 | Astrometric processing of resolved pairs | K. Dsilva | 32 | full |
| 223 | Astrometric orbit determination for exoplanet discovery | J. Sahlmann | 20 | full |
| 283 | Source environment analysis | D. L. Harrison | 11 | full |
| 270 | Single-lined spectroscopic binaries and multiple systems | Y. Damerdji | 21 | full |
| aa62345 | The astrometric solution | J. Hernández | 49 | full |
| 215 | Catalogue validation | C. Fabricius | 35 | full |
| 297 | Content and Properties | Gaia Collaboration, A.G.A. Brown | 38 | full |
| 209 | The Gaia ESA archive | J. H. J. de Bruijne | 18 | full |
| 226 | High-accuracy dynamics of the nearest stars | Gaia Collaboration, P. Kervella | 37 | full |
| 248 | Exploring the Brown Dwarf Desert and the Architectures of Multiple Systems from Stellar Companions down to Giant Planets | Gaia Collaboration, D. Ségransan | 47 | full |
| 211 | The bottom of the main sequence | Gaia Collaboration, L. M. Sarro | 34 | full |
| 292 | The Exoplanet Candidate Catalogue | Gaia Collaboration, A. Sozzetti | 75 | reduced |
| 225 | Dormant black holes discovered in binaries | Gaia Collaboration, T. Mazeh | 22 | reduced |
| 234 | Mass-luminosity relation | Gaia Collaboration, C. Babusiaux | 24 | reduced |
| 284 | Diffuse light imaging | D. L. Harrison | 19 | sweep |
| 245 | Scientific validation of the astrophysical parameters | U. Heiter | 37 | sweep |
| 212 | Star clusters: detection, dynamics, and stellar variability | Gaia Collaboration, A. Castro-Ginard | 30 | sweep |

Titles are given without the opening words Gaia Data Release 4 or Gaia DR4; the
manifest has them as printed. The journal file aa63254-26 is the later version
of 223 and aa62807-26 that of 226. Page numbers below are those of the
manuscripts 223 and 226. Paper 234 was read in part; what is taken from it is
in Sections 4.3, 5 and 7.

### 2.3 What is not in the folder

ESA's list has 87 entries: 58 marked as available and 29 marked as expected in
2027. Of the 58, 49 are in the folder and 9 are not.

ESA's list gives titles and no authors. The names below are those under which
the papers in the folder cite the missing ones.

Four are linked to the journal and were not downloaded:

- A tentative recipe for the parallax bias versus magnitude, colour, and
  position. We take this to be the Lindegren et al. (2026) that 216 cites for
  the parallax zero point published in the column `tentative_parallax_bias`
  (216, p. 10), and that 245 cites for a new catalogue of wide binaries
  (Section 7). Two papers cite its Appendix B.6 for a bias in the parallaxes
  of the components of close pairs (Section 7). The papers cite it without a
  title, so the identification is ours. If it is right, the paper matters for
  the later tests of the plan.
- Spectroscopic characterisation of astrometric binaries via a line integral
  analysis of Gaia RVS spectra. Paper 297 cites Bashi et al. (2026) for this
  analysis, which starts from the known orbits of astrometric binaries and
  "led to spectroscopic parameters for 640 thousand astrometric binaries which
  are published in a separate table (rvs_two_body_orbit)" (297, p. 15).
- Astrometry of the brightest stars from non-nominal observations.
- Surface brightness profiles of galaxies and the host galaxies of quasars.

Five are listed with a journal reference and an arXiv number, without a link,
and were not downloaded:

- The Gaia Mission (2016).
- Discovery of a dormant 33 solar-mass black hole in pre-release Gaia
  astrometry (2024).
- Gaia data processing. SEAPipe: The source environment analysis pipeline
  (2023). This is Harrison et al. (2023), which the earlier record lists as
  unread and which 283 cites for the purity of route 4 (Section 4.4).
- Modelling of drift-scan-related effects in Gaia's point spread function
  (2026).
- Performance analysis of extragalactic classifications in Gaia Data Release 4
  (2026).

Cited by the papers and not read: Pinamonti et al. (2026), which 223 cites for
the part of the exoplanet pipeline that uses radial velocities; Pinamonti &
Sozzetti (2026), whose injection-recovery framework 292 uses for its
completeness map (Section 3.3); Merle et al. (2026), the catalogue of known
spectroscopic binaries with which 270 compares its periods (Section 3.1);
Cantat-Gaudin et al. (2023) and El-Badry et al. (2024), which 223 cites on
selection functions; Pourbaix et al. (2022) and Halbwachs et al. (2023), for
the definitions that Section 4.1 mentions; LeBlanc et al. (2026) and Cifuentes
et al. (2025), which 211 cites on multiple systems among nearby stars; Harrison
(2011), on the image reconstruction of route 4; and the software nsstools that
216 names (p. 11). Of the documentation, Doc 11.5 to 11.7 and Doc 11.9.2 to
11.9.4 are still not downloaded.

Of the 29 papers that ESA marks as expected in 2027, six bear on companions by
their titles:

- Exoplanet orbit processing with radial velocity constraints.
- Identification and resolution of close source pairs.
- Measuring and validating radial velocities of RVS double lined spectra and
  the related SB2 orbital solutions.
- The second Gaia catalogue of eclipsing binary candidates, in two papers
  (identification and geometric modelling; astrophysical modelling).
- Search for binaries with compact companions through large-amplitude
  ellipsoidal modulation.

A seventh, Properties and validation of the radial velocities, matters for the
later tests of the plan. None of these can be read before the counting rule is
due. In place of a link, ESA's list points to the documentation for them.

## 3. What is published on detection efficiency

Test 0 needs, for a companion of given mass and period on a star of the sample,
the probability that DR4 labels the star. This section reports what the papers
print towards that. In short: we found no table or formula, and no figure as
the text and the captions describe it, that gives the labelled fraction of real
stellar companions for routes 1, 3, 5 or 6 (the figures themselves were not
looked at, Section 9), and the earlier record found none in the
documentation. What is printed comes near
it in several ways. Paper 248 gives a first-order completeness for a strict
sample of route 2, for companions from planets up to the lowest-mass stars
(Section 3.2). Paper 292 gives an average completeness for planets, from
injected signals (Section 3.3). Paper 283 gives recovery rates of injected
images for route 4, as figures, for the sources that its pipeline processed
(Section 3.1). Paper 284 gives recovery rates of point sources injected into
the window data and recovered in its residual images, which exist only for
sources that route 4 classed as single and carry no companion label (Section
3.1). Paper 270 gives rates of
period agreement for route 5, which
are not rates of detection (Section 3.1). And several papers count how often
one route labels what another route or an outside catalogue has found
(Sections 3.4, 4.2 and 4.3). Section 3.5 lists which of these numbers can
serve as a check.

How we searched. Beyond the reading described in Section 2.1, all 52 texts were
searched for the words completeness, incomplete, detection efficiency (also
detection probability, rate, limit and fraction), recovery rate, injection,
selection function, detectability, and the names of catalogues of known
binaries. Each hit that has a word for companions near it was read in context:
197 passages in 37 files. This rule passes over a passage that has no word
for companions near the hit. One such passage, the injection test of paper 284,
which speaks of point sources, was found by a later read of this file and not
by the search (Section 3.1). The script
[calcs/dr4_papers_effscan.py](calcs/dr4_papers_effscan.py) holds the exact
patterns and writes the pages of the hits to
[data/dr4_papers_effscan.txt](data/dr4_papers_effscan.txt).

### 3.1 Route by route

- Route 1. The input list was built for completeness, the output was not. "The
  input data were selected to try to achieve sample completeness, in order to
  allow for unbiased statistical analyses of the physical properties of
  unresolved binary systems." (216, p. 1) In the section called Completeness:
  "Although the input list for the binary search, summarised in App. A, had been
  built with completeness in mind, several constraints compete to complicate the
  achievement of complete samples." (216, p. 6) The same section says that the
  acceptance criteria of Appendix B, applied to remove spurious solutions,
  "simultaneously removed perfectly good solutions" (216, p. 7), and: "Any
  study of the distribution of orbital periods and binarity rate must absolutely
  account for these truncations." (216, p. 7) Against that, for one
  of its checks the paper restricts itself to orbits within 500 pc, "as we
  expect this volume-limited sample to be statistically complete" (216, p. 7),
  and its conclusion says that the changes since DR3 "have significantly
  enhanced the ... sample completeness" (216, pp. 12-13). Of its map of the
  density of solutions over the sky (its Figure 3) the paper says that "due to
  the high stellar density in the galactic plane, and especially towards the
  Galactic centre, many NSS solutions have not been detected, or have been
  rejected." (216, p. 7) No number comes with any of these statements, and the
  paper describes no test in which artificial companions are injected and
  recovered.
- The catalogue as a whole: "the production of the overall NSS catalogue
  prioritised purity over completeness, leaving a large discovery space for the
  users of Gaia DR4." (297, p. 16) The paper on black holes gives the same
  cause as one reason why its own list of candidates is not complete: "a number
  of filters were applied in the construction of the NSS catalogue to remove
  spurious solutions. This clearly limits the completeness of the catalogue."
  (225, p. 4)
- Route 2. "As explained in Sect. 6.1, a detailed evaluation of the completeness
  of the exoplanet pipeline is beyond the scope of this paper" (223, p. 9). Of
  its own output filters: "Inevitably, these filters also eliminated genuine
  orbital signals to an extent that has not been fully characterised." (223, p.
  11) And: "These limitations of the orbit catalogues originating from the Gaia
  DR4 exoplanet pipeline must be considered by users that seek using them for
  population studies." (223, p. 11) A second paper estimates the completeness
  of a strict selection of this route's orbits (Section 3.2).
- Route 3. In the paper on resolved pairs we found no completeness, efficiency
  or purity as a number and no injection test. It names several selection
  biases, and makes one statement about efficiency without a number (both in
  Section 4.3). Two things a reader of that paper will meet are not
  efficiencies in our sense. Its Section 5.3 uses the word efficiency for a
  property of the fit (299, p. 9, in our words). And its abstract and
  conclusions say that speckle imaging and the cross-matches confirm the
  share of candidate triples (299, pp. 1 and 22, in our words); the speckle
  part is shown on examples of known triples, in its Section 8.2.2 and Table
  4, and not as a confirmed fraction (299, pp. 19 and 21, in our words).
- Route 4 is the one of the six routes whose own paper measures a recovery
  rate with injected sources (paper 292 does so for the Orbital criteria of
  route 1 at planetary masses, Section 3.3). "This analysis was performed with
  injection-recovery tests." (283, p. 5) Its Figure 1 shows the
  recovered fraction of injected secondary sources around primaries of G about
  14 against separation and magnitude difference, and its Figure 2 the
  magnitude difference of 50% recovery for twelve primary magnitudes. The
  results are printed as figures, not as a table. The paper describes a
  pattern "with no recoveries close to the primary source followed by a steep
  rise at slightly larger separations." (283, p. 6) It adds that the tests do
  not give the whole picture: "The true selection function of SEAPipe, however,
  is much more complicated, as is revealed by Fig. 4." (283, p. 7) That figure
  shows the secondary sources actually detected in a region of low ecliptic
  latitude, where the pattern depends on the directions of the scans.
- The tests concern sources whose surroundings were analysed, and for many
  sources they were not: "955,347,662 sources (34.2% of the total) had fewer
  than 10 FoV transits matched to them in Gaia DR4 and hence could never
  qualify for SEAPipe processing." (283, p. 3) The paper's Table 3 (p. 4) gives
  the outcome for all 2,793,009,568 sources: `NotEnoughUsableTransits` 38.8%,
  `SinglePointSource` 45.0%, `MultiplePointSources` 3.9%, `NoSourcesFound`
  8.3%, `MaxGapLimitExceededTransits` 3.2%, and smaller classes for the rest
  (shares recomputed from the printed counts in
  [data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)).
- Our note: route 4 looks for a second image near each source. Among the
  model's companions it can therefore concern only those far enough from their
  host to form a separate image. Which outcome a star of the sample received
  is a DR4 fact that we have not looked up.
- A second injection test concerns the residual images of paper 284, a
  separate product made only where route 4 found no companion: "to be
  processed by DiffuseLightPipe, and hence have a residual image, a source
  must be found to be a companionless point source by SEAPipe." (284, p. 8)
  Point sources were injected into the window data of 11 groups of 100
  randomly selected sources, at 21 magnitude differences (284, p. 8, in our
  words), and the paper shows "the fraction of injected point sources
  successfully recovered in the residual images" (284, p. 8) against the
  magnitude difference and the distance from the image centre (its Figure 8),
  and compares the groups at a recovered fraction of 50% (its Figure 9). A
  recovery counts as successful when the flux of the point source in the
  residual image is within 10% of its flux in an image built from the
  injected fluxes alone (284, p. 8, in our words), so the rate is one of
  flux recovery, not of detection. It adds that route 4 "is likely to have
  missed sources particularly at small angular separations and large
  magnitude differences from their Gaia source." (284, p. 8) The residual
  images carry no companion label, so this test gives the efficiency of none
  of the six routes. The stated aim of the test is the sensitivity of the
  residual images (284, p. 7, in our words).
- Route 5. The paper on single-lined spectroscopic binaries prints recovery
  rates, but they are rates of period agreement. Its solutions were matched to
  a catalogue of known spectroscopic binaries (the SBX catalogue of Merle et
  al. 2026, which we have not read), and the rate is the share of the matched
  solutions whose period agrees with the known one: "The lowest recovery rate
  is observed for SB1TrendSB1, whereas the overall recovery rate reaches
  approximately 75%." (270, p. 13) The paper gives the number of matched
  solutions by type. We found no share of the known binaries that received a
  solution.
- Route 6. We found nothing on the efficiency of the combined solutions.

### 3.2 The first-order completeness of paper 248 (route 2)

Paper 248 studies companions from giant planets to low-mass stars with a strict
selection of the single-orbit solutions of route 2. A section headed
"First-order completeness correction" (248, p. 12) and the paper's Appendix E
estimate how complete that selection is. In our words:

- The orbits used: the strict selection, within 200 pc, with a parallax over
  error above 10.
- The noise: the median parallax uncertainty of these sources in each bin of G
  magnitude. The authors take the uncertainty of the parallax and not that of
  the semi-major axis, because it is less correlated with the other orbital
  elements.
- The limits, which the authors read off a plot of the semi-major axis over
  that noise against the period: the ratio must exceed 4.5 for periods below
  1200 days, and 4.5 times the square of (P / 1200 days) for longer periods.
- The reference stars: selected like the paper's best sample (within 200 pc;
  parallax over error above 10; at least 15 visibility periods; G minus GRP
  colour from 0.52 to 1.02; quality criteria on the spectroscopic parameters;
  and two thresholds on quantities that the paper defines on its pp. 6 and 7
  from the host's absolute magnitude relative to the main sequence at its
  colour and metallicity: the probability of belonging to the population
  whose companions are dark, above 0.9, and the fraction of the hosts at
  least as dark that belong to the bright population instead, below 0.1),
  "but adding to the gold sample all sources with single
  star solutions from the all_source_astrometry table matching these criteria.
  We obtain 179,197 gold-like sources." (248, p. 41)
- The completeness: for each reference star and each companion mass, the part
  of the period range from 300 to 3000 days in which the limit is met, with
  periods taken as uniform in logarithm. The paper's Figure E.3 shows it
  against companion mass from 1 to 100 Jupiter masses, for the stars within
  200, 150, 100 and 50 pc.

Two values are printed in the text: "Above 15 MJup the completeness is close to
unity (Appendix E)" (248, p. 13), and "only 101 gold hosts lie below 3.9 MJup,
where the completeness is below 0.5 and falls to about 0.01 at 1 MJup (Appendix
E)" (248, p. 13).

The authors limit the estimate themselves. "We stress out here that these
detection limits are only first order estimates, and disregard many effects,
such as the eccentricity and inclination of the orbits." (248, p. 41) And: "We
stress out that this completeness correction is only a first order
approximation" (248, p. 42). They add that the corrected counts should not be
compared with the 179,197 reference stars, because they did not assess how
many of those stars are affected by systematics or by spurious signals tied to
the scan angle, which the pipeline would have rejected altogether (248, p. 42). Of the share of
published solutions that the strict selection keeps (86.8% of the single-orbit
solutions), the paper says: "These catalogue retention fractions do not measure
detection completeness" (248, p. 4).

Our note: this is an estimate for the strict selection of one route. It is read
off the detected orbits and not measured with injected signals. The paper
applies it to its best sample, 1,800 companions below 120 Jupiter masses with
periods of 300 to 3000 days around dwarfs of spectral types G9 to M1.5 (248, p.
1). Among stellar companions it therefore reaches only those just above the
hydrogen-burning limit, which the paper takes at 78.5 Jupiter masses (248, p.
9). Within its range it says that a companion above 15 Jupiter masses would
pass the rough limit on nearly every reference star. For comparison, the
earlier record (its Section 11) puts 15.5% of the velocity variance that the
model's companions add at periods below 5.5 years under the newer of Paper 1's
two transfer rules, and 5.5% under the older (a transfer rule states how much
of a companion's orbital speed reaches the measured velocity, as a function of
its period). The share below 3000 days was not computed.

### 3.3 The completeness map of paper 292 (planets)

For planets, the paper on the exoplanet candidates makes a first calculation of
the kind that Test 0 needs for stars: "we performed a preliminary completeness
calculation on a volume-limited sample of solar-type stars" (292, p. 44).

- The candidates: those with a solution of type Orbital (the main type of route
  1) around stars of 0.65 to 1.4 solar masses with a parallax above 10 mas, 276
  in all. The reference sample: the 60,766 sources within the same limits,
  halved to allow for multiple stars.
- The method: "we adopted the injection-recovery framework from Pinamonti &
  Sozzetti (2026), and applied the Orbital selection criteria" (292, p. 44) of
  the documentation. We have not read Pinamonti & Sozzetti (2026).
- The errors: to represent what the formal uncertainties leave out, the authors
  added in quadrature 30 microarcseconds for stars fainter than G = 9 and 60
  microarcseconds for brighter ones.
- The map was computed on the 276 candidates and on 1,500 sources drawn at
  random from the reference sample. It is the paper's Figure 45, period against
  mass. The authors note that "the detectability drops rapidly after P = 2000
  d (due to limitations in the phase coverage) as well at short periods (due
  to the decreasing amplitude of the perturbations and bad sampling)." (292,
  p. 44)
- The one number: averaged over periods of 365.25 to 3000 days and masses of 1
  to 20 Jupiter masses, "We obtain a completeness of 38.7%." (292, p. 44) The
  authors add that the error budget is hard to simulate star by star, "and this
  might cause our completeness to be overestimated" (292, p. 45).
- A second caution of the authors concerns the criteria that were adopted
  against astrometric false positives: "However, this selection is difficult
  to consistently take into account in an injection-recovery simulation, and
  this can affect both the number of candidates taken into account and the
  computation of the completeness" (292, p. 45).

Our note: this is the method that Test 0 needs, applied by the authors to
planets and to the criteria of one solution type, in a calculation that they
call preliminary. The map is a figure at planetary masses and gives no
efficiency for stellar companions.

### 3.4 Statements on how much is missed

- Known visual binaries. Paper 284 studies the residual images that DR4
  publishes for about seven million sources. Its test on binaries uses the
  part of them that passes three cuts on the images (on the effective
  wavenumber, on the concentration of the flux and on a quantity the paper
  calls the bar fill-fraction): "This represents 11.92 % of the sources with
  residual images." (284, p. 9) The known binaries come from the orbit
  catalogue of the Washington Double Star catalogue, matched within 3 arcsec
  to Gaia positions moved back to the epoch 2000: "1,552 WDS systems matched a
  source in our sample of 838,713." (284, p. 10) The paper keeps those with a
  well-determined orbit (grades 1 to 4 and 8), a predicted separation of 0.03
  to 0.3 arcsec at 2017.5, and a period above 10 years. "This left 664 systems,
  with median period 46 yr, interquartile range 22-112 yr, and a tail extending
  to several thousand years." (284, p. 10) Of these, "only 75 of the 664
  systems (11.3 %) had a DR3 or DR4 non-single-star solution in any channel:
  DR3 two-body orbits; DR4 two-body orbits, resolved pairs and multiple-orbit
  solutions; DR4 acceleration solutions; and DR4 non-linear and RV-trend
  spectroscopic solutions." (284, p. 11) The paper's explanation is about the
  long periods of its selection: "At the longer periods" (284, p. 11) the
  binary processing "will not constrain an orbital solution" (284, p. 11). It
  expects the overlap at the short-period end of its selection, and says that
  the 75 have shorter periods.
- Our note: the 664 are known visual binaries inside a sample that was selected
  on its images, so they are not a fair sample of long-period binaries. The
  channels that the paper counts include the DR3 orbits and the DR4 resolved
  pairs. The share of these binaries that DR4 labels as having an unresolved
  companion is therefore not printed; it is at most 11.3%.
- For nearby low-mass stars: "Although, the NSS solutions recover some of these
  unresolved systems, many remain undetected." (211, p. 10)
- A system can give no astrometric signal at all: "Even close-by systems
  involving considerable masses will display zero astrometric binarity signals
  if the mass-to-light ratio of the partners is equal, for instance, in twin
  main-sequence binaries and in some pairs of a white dwarf and a main-sequence
  star." (aa62345, p. 26)

### 3.5 What follows for Test 0

Our note: Test 0 cannot take its efficiency from a publication. It has to be
built by us, from the published acceptance criteria applied to simulated
companions, and checked on known binaries that are not in the sample. The paper
on route 2 gives its users the same advice: "Users wishing to study the
occurrence rates of exoplanets, brown-dwarf companions, and binary stars using
Gaia DR4 astrometric data should incorporate detection limits, for example from
comprehensive injection-and-recovery studies" (223, p. 11).

The papers hold several outside points against which such an emulation can be
checked. Each has a limit.

- The rough limit of paper 248 (Section 3.2): route 2 only, its strict
  selection, periods of 300 to 3000 days.
- The effective threshold that paper 223 reports for the published solutions
  of route 2 (Section 4.2): stated for signals of planetary size.
- The map of paper 292 (Section 3.3): the Orbital criteria of route 1 at
  planetary masses, in a calculation that the authors call preliminary. It is
  a figure and we have not digitised it.
- The overlap of the two orbit searches within 200 pc (Section 4.2): shares of
  sources with an orbit, not efficiencies.
- The cross-match of the resolved pairs with the orbit tables in paper 299
  (Sections 4.3 and 5): its Table 3, and the 14.4% of the candidate triples
  for which the orbit tables hold an astrometric orbit (on our reading, of
  route 1 or a combined solution of route 6; Section 4.3). These are points
  of consistency, not efficiencies.
- The 11% of 103 nearby resolved pairs with a full orbit that the final
  filtering of route 3 rejected (paper 234; Section 4.3).
- The 11.3% of paper 284 (Section 3.4): long periods only, in a sample
  selected on its images, and it counts DR3 and resolved-pair solutions too.
  The paper prints no list of the 664 systems. The list would have to be
  rebuilt from the public orbit catalogue and matched to DR4 sources, which is
  a DR4 query and waits for the counting rule.

## 4. The criteria, route by route

This section adds to Section 3 of the earlier record. It gives what the papers
print beyond the documentation, and where they differ from it.

### 4.1 Route 1: unresolved astrometric binaries (paper 216)

Which stars were searched. "The processing was executed on 118 530 288 unique
sources, constructed by aggregating the following samples:" (216, p. 14). The
six lists, transcribed from Appendix A (checked on the page image):

| List | Conditions as printed | Sources |
|---|---|---|
| Distance-limited | parallax + 2 sigma above 2 mas; parallax above 3 sigma; `visibility_periods_used` above 12; six-parameter solution, `astrometric_params` = 95 | 56,235,757 |
| Magnitude-limited | G below 16.5; goodness of fit F2 above 0; parallax above 0.1 mas; `visibility_periods_used` above 12; `astrometric_params` = 95 | 63,483,560, of which 58,403,893 not in the first list |
| Accelerations from the astrometric solution | G below 18; parallax above 0.5 mas; parallax over error above 20; two-dimensional acceleration or jerk significance above 3; `visibility_periods_used` above 11; `astrometric_sigma5d_max` below 100 mas | 14,253,041 |
| Resolved acceleration solutions | component accelerations found in pairs | 539,348 |
| High mass function | `ruwe` above 1.15; G between 16.5 and 19; parallax + 2 sigma below 2 mas; `ipd_gof_harmonic_amplitude` below 0.2; `ipd_frac_multi_peak` at most 1 | 1,733,501 |
| Black-hole candidates | from Müller-Horn et al. (2026) | 40,692 |

Our note: the first two lists hold 114,639,650 sources, 96.7% of the total. A
star of the sample (EDR3 parallax above 5 mas) is in the distance-limited list
if its DR4 solution has a parallax above 3 sigma, more than 12 visibility
periods, and `astrometric_params` = 95. The paper on the astrometric solution
explains the value: "the flag astrometric_params is a bit-wise encoding of the
parameters updated for a given source" (aa62345, p. 8), and 95 is the code it
prints for the standard solution with six parameters (position, parallax,
proper motion and pseudocolour). Of the solutions made for all sources it
says: "in Gaia DR4 there is only one type of AGIS secondary solution giving
complete astrometry, namely the six-parameter solutions flagged
astrometric_params = 95." (aa62345, p. 17) The same paper prints two more
codes: 479 for a solution that also has the acceleration parameters, and 2015
for one with acceleration and jerk. A footnote to the ten-parameter
acceleration solutions says, with the binary form of the number left out: "In
gaia_source the field astrometric_params then takes the value ... = 2015."
(aa62345, p. 26) Which code a given star of the sample carries in DR4, and
whether it meets the other conditions, are DR4 facts that we have not looked
up.

Why the DR3 gate was dropped. In DR3 only sources with RUWE above 1.4 were
searched, and "the adverse effect was that low-amplitude signals were missed,
while large spurious signals from partially resolved or contaminated sources
were preferentially selected." (216, p. 3)

What changed in the method since DR3. The paper lists six changes. Three of
them in its words:

- "Model selection: while Gaia DR3 model selection was mostly based on an
  Occam's Razor logic (favouring the least complex model based on
  goodness-of-fit and significance), Gaia DR4 may prefer an orbit over an
  acceleration solution: a Bayesian Information Criterion (BIC) is now used to
  evaluate and select the best model." (216, p. 3)
- "Full-Catalogue acceleration: the acceleration solutions were tested against
  the entire Gaia catalogue, rather than a restricted input list (Sect. 2.2)."
  (216, p. 3)
- "Enhanced robustness: the statistical estimation of the orbital solutions have
  been improved through outlier rejection and use of an astrometric excess noise
  (jitter)." (216, p. 3)

The other three: a test against spurious solutions, "a 'scan-angle model' test
has been applied (Sect. 2.6)" (216, p. 3); orbital elements given in the
Campbell form; and new models of variability-induced motion.

How the data were prepared. "CCD transits for which the deviation exceeds 3
times the AL LPC uncertainty are rejected and the remaining ones binned per
transit, provided a minimum of 5 CCD observations survived the transit cleaning
phase." (216, p. 3) The uncertainties of the CCD observations were multiplied by
a factor called tuwe "when larger than 1.1, concerning about 2.5% of the
sources." (216, p. 3)

How an orbit is found. The search runs over a grid of frequencies below 0.1 per
day, eccentricities and periastron times, with a linear fit of the other
parameters at each grid point. Then, with the chi-square symbol left out: "We
then select the parameters in the grid with the minimum value of ... and run a
Levenberg-Marquardt non-linear fit with Thiele-Innes representation, search for
outliers (a maximum of one transit rejected per source), compute and apply a
jitter (quadratically added to the transit uncertainties), and finally run a fit
with Campbell representation." (216, p. 4)

The acceptance criteria, transcribed from Appendix B of 216 (p. 14, checked on
the page image). P is the period in days; exponents are written out because the
text extraction flattens them.

| Applies to | Criteria, with the paper's symbols written in words |
|---|---|
| All models | efficiency above 0; parallax error below the square root of 0.5 mas if G is below 18; SA_ASTRO_3PSI below 5.2 or goodness of fit below 3; `ipd_gof_harmonic_amplitude` below 2; SA_PHOTO_2PSI below 10; SA_ASTRO_3PSI below 10; `ipd_frac_multi_peak` below 10; matchedObsWithMultiPeak below 6; matchedObsWithBlendedPeaks below 6 |
| JerkColour (acceleration and jerk) | more than 11 transits; goodness of fit below 25; parallax over error above 20; significance above 5; at least 20 degrees of freedom |
| Orbital, processing | more than 13 transits and at least 13 visibility periods; parallax over error above the larger of 5 and 500 / P^(2/3); goodness of fit below 25; P above 10 days; at least 20 degrees of freedom |
| Orbital, P below 1 yr (stricter) | `ipd_gof_harmonic_amplitude` below 0.5; SA_PHOTO_2PSI below 5; SA_ASTRO_3PSI below 5; `ipd_frac_multi_peak` = 0; matchedObsWithMultiPeak = 0; matchedObsWithBlendedPeaks = 0 |
| Orbital, publication | parallax over error above the larger of 7 and 700 / P^(2/3); at least 25 degrees of freedom; at least 25 visibility periods available; eccentricity error at most 0.5 (if it is not a number, eccentricity at most 0.2); inclination error at most pi / 2.5 |
| OrbitalPoorlyConstrained, publication | parallax over error above the larger of 15 and 1500 / P^(2/3); at least 25 degrees of freedom; at least 25 visibility periods available; eccentricity error at most 0.5 (if it is not a number, eccentricity at most 0.2); eccentricity at most 0.95; inclination error at most pi; goodness of fit below 6; P at least 365.25 days; significance at least 1; semi-major axis over (parallax error times the square root of the degrees of freedom) above 2 |
| Variability-induced movers, five models; only the conditions common to all five | G below 15; parallax error below 0.1 mas; parallax over error above 10 (for the orbital model, the larger of 10 and 1000 / P^(2/3)); goodness of fit below 25; significance above 5; at least 30 degrees of freedom |

Each of the five models of variability-induced motion has further conditions
of its own (minimum numbers of transits and visibility periods from 8 to 14,
and thresholds on its fitted quantities), which are not transcribed here.

The table does not say what separates the two orbital types. The text does:
"Solutions with a significance > 5 are published with solution_type=Orbital,
while those falling below this threshold are flagged as
OrbitalPoorlyConstrained." (216, p. 4) The significance is the semi-major axis
of the orbit over its uncertainty.

The efficiency of this table is a property of the fitted model, not a detection
efficiency. The paper does not print its formula or that of the goodness of
fit: "The definitions of the model efficiency and of the Gaussianised
goodness-of-fit (gof, F2 statistic) follow Pourbaix et al. (2022, Sect. 7.6.5.6)
and Halbwachs et al. (2023)." (216, p. 14) We have not read those two sources.

A warning by the authors about short periods: "We recommend excluding those
solutions with a period below 1 year and astro_scanangle_ampl35_over_error > 5."
(216, p. 6)

The acceleration solutions were cut in distance, at about 2 kpc (the sign for
approximately is left out): "It also appears that the acceleration solutions
that have been truncated at ... 2 kpc (0.5 mas) could actually have been
detected further away." (216, p. 6) All stars of the sample are nearer than
that.

Among the improvements that the authors list as still possible: "The period
search shall be extended below 10 days." (216, p. 11) The start date is in
Section 6.1.

### 4.2 Route 2: the second orbit search (papers 223 and 248)

Which stars. "The exoplanet pipeline instead processed a sample that is mostly
complete within 200 pc" (248, p. 2), and it "processed the 66-month-long epoch
astrometry timeseries for 5 798 902 sources" (248, p. 2). The sample lies inside
that volume. The span of data that the pipeline used is shorter than 66 months
(Section 6.1).

The selection inside the pipeline, before any output filter (223, pp. 5-6).
It begins with a gate. The single-star model is fitted first and a periodogram
computed, and the acceleration, jerk and one-orbit models were evaluated only
if the false-alarm probability of the highest peak of that periodogram (the
paper's FAP) was below 0.5 (223, pp. 5-6, in our words). For each source the
fitted models were then ranked by their BIC. A model with two orbits was
accepted only if its BIC was better than that of the best other model "by at
least 20" (223, p. 6). The last step suppresses solutions: the best solution
was suppressed when its model had no orbit (single star, acceleration or
jerk), "as the minimum-complexity model for the exoplanet pipeline is of
single-Keplerian type" (223, p. 6). "This process resulted in 1 959 283
Keplerian solutions that were assigned a solution type of
'OrbitalAlternative*' and retained." (223, p. 6) That number is 33.8% of the
5,798,902 sources searched
([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)); the page counts
solutions and does not say that there is one per source.

The output filters (223, p. 6), in our words: parallax over error above 2;
semi-major axis over its error above 0.5; a period that changes by less than
0.0015 per day in frequency when terms tied to the scan angle are added to the
model; an astrometric mass function below 0.5 solar masses; and a BIC that
prefers the orbit to the best model without an orbit. Of the third the paper
says that it "was only designed to be effective for short-period orbits" (223,
p. 6), which it puts at periods below about 600 days. Together the five filters
reduce the number of solutions by an order of magnitude (223, p. 6, in our
words).

The paper calls the mass-function ceiling generous (its value, 0.5 solar masses,
is left out of the quotation): "Because of the generous mass-function cut at
... most of these systems correspond to binary stars." (223, p. 9)

Our note: whether this ceiling removes any of the model's companions has to be
computed. We have not done it.

A requirement that is not in the list of filters: the third filter "required the
K1A3H3 model to have been evaluated, which translates into a requirement of a
minimum number of 21 visibility periods being available. Solutions for sources
with fewer visibility periods were discarded in this step, although there was no
indication of them being spurious." (223, p. 7) K1A3H3 is the paper's short
name for the model with one orbit, a jerk and terms tied to the scan angle
(internal type OrbitalAlternativeJerkScanAngleK3). It has 19 free parameters in
the paper's Table 1 (223, p. 5), and the rule quoted in the next paragraph
adds two. The authors conclude, with the symbol of the filter left out: "The
effect of the ... filter is therefore that the published compilation of
astrometric orbits from the exoplanet pipeline is incomplete." (223, p. 7)

A model needs data. A model is fitted only if the number of visibility periods
"of the source must be equal to or greater than the number of free model
parameters (Nparam in Table 1) plus two." (223, p. 6)

The effective threshold. Forecasts of the planet yield had assumed thresholds
on the improvement in chi-square that an orbit brings: 30, 50 and 100 in one
study, 50 in a later one. The paper compares them with its 1,293 published
OrbitalAlternative solutions that have an astrometric mass function below
10^-6 solar masses. Only 5% of these have an improvement between 30 and 50,
and about 74% have one above 100. About 17% have a BIC difference below 19,
the value that the later study pairs with an improvement of 50 (all of this
223, p. 10, in our words, because the sentences carry symbols). The paper calls
the value of 100 "a threshold that was not imposed explicitly but that is the
result of a combination of empirical selection filters and that affects the
completeness and purity of the published solutions." (223, p. 10) For this
reason it expects fewer planet detections than the forecasts gave (223, p. 10,
in our words). Of the filters against signals tied to the scan angle it says:
"Those filters also eliminate valid solutions and hence reduce the number of
exoplanet detections." (223, p. 12) And of route 1 it says only that it "has a
different effective detection threshold and a different distance limit" (223,
p. 12).

Our note: these statements are about signals of planetary size. What an
emulation can take from them is that the filters, and not a nominal threshold,
set what route 2 publishes.

How the two orbit searches agree within 200 pc: "Over the 200 320 solutions
concerning 123 729 unique sources, 75% of sources are OASPC, 87% are alternative
and 62% received both solutions." (216, p. 10) OASPC is the paper's abbreviation
for three solution types: Orbital and OrbitalPoorlyConstrained of route 1, and
the combined type AstroSpectroSB1, which is route 6 in the numbering of this
file (216, p. 10). Paper 248 states the same 62% and adds that the parameters
agree (248, p. 2).

How the two searches differ, in the words of the paper on route 1: "Mostly
complete to sources within 200 pc, plus a small sample of known exoplanets, the
input list of OrbitalAlternative was roughly a subset of the input list for
astrometric binaries. Although the same epoch transit-binned astrometric input
data was used, the OrbitalAlternative did not apply the TUWE factor. The models
they tested were different, potentially extending to ternary systems (inner
orbital plus outer trend or orbital plus orbital) when better fitting than
binary. The period search algorithm was completely different. The parallax S/N
and semi-major axis significance thresholds were also much smaller to access
lower S/N planetary signals." (216, p. 10)

Our note: from these shares, 71% of the sources with an orbit from the second
search also have one from the first, and 83% of those with an orbit from the
first also have one from the second
([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)). Neither share is a
detection efficiency: both counts leave out the companions that neither search
found, and the two searches differ in their input lists and thresholds. What
the shares do show is that within 200 pc each search published orbits for
sources on which the other published none.

Paper 223 counts the overlap for the whole table: "Approximately 84 000 sources
with an 'OrbitalAlternative' solution also have an 'Orbital' or
'OrbitalPoorlyConstrained' solution in the same nss_two_body_orbit table" (223,
p. 9), and "There are 12 405 sources with both an 'OrbitalAlternative' and a
spectroscopic binary ('SB1', Arenou et al. 2026) solution in the
nss_two_body_orbit table." (223, p. 9)

Our note: one source can carry several solutions in the same table. A count of
companions has to count sources, not rows.

### 4.3 Route 3: resolved pairs (paper 299)

The table: "The Gaia DR4 nss_resolved_pair table publishes, for 22 829 105 pairs
with angular separations between 120 mas and 4 arcsec, the astrometric
parameters of both components obtained from a joint fit of the two sources"
(299, p. 20). 2,647 pairs of the sample (18.8%) are closer than 4 arcsec
([data/dr4_t0_sample.txt](data/dr4_t0_sample.txt)) and can appear in this table
as themselves.

The paper names these selection effects.

- Bright close pairs are missing. Of the distributions of separation: "One that
  stands out in both figures is the lack of bright pairs at close separations."
  (299, p. 8) For the cause the paper points to an appendix: "The origin of the
  instrumental features is discussed in Appendix E." (299, p. 8)
- Unequal pairs are disfavoured among the accelerating types. Because both
  components must show a significant acceleration, "there is a bias against
  extreme mass-ratio resolved pairs, since the more massive component would most
  likely not have a significant acceleration vector." (299, p. 9) And of its
  Figure 17, which compares the mass fraction derived from the accelerations of
  the accelerating pairs with the one from the table resolved_pair_orbit: "It
  also reveals that there is a strong selection bias in favour of systems with
  equal-mass components." (299, p. 15)
- The parallax threshold removes real accelerating pairs. An acceleration or
  jerk solution needs a parallax over error of at least 20, and (the formula
  left out) "the parallax-significance requirement ... for the acceleration and
  jerk solutions was calibrated empirically on AGIS jerk models of single
  stars." (299, p. 7) The paper then says that "parallax significance deems a
  fraction of true JK and AC solutions as ineligible for model selection, even
  if their statistical quality is high." (299, p. 11) And of its own figure:
  "The top panel shows that this criterion is unnecessarily severe" (299, p.
  11).
- Such pairs are published as fixed pairs: "pairs of genuine AC, DA, or JK
  character whose pair parallax significance falls below the threshold become
  ineligible for these model categories and are then classified as FX
  (seven-parameter) solutions" (299, p. 10). The paper's evidence is a
  cross-match with the orbit table: "37 545 Orbital or OrbitalPoorlyConstrained
  solutions are found among the FX pairs, whereas they would naively have been
  expected as AC, DA, JK, or DJ" (299, p. 10). The number is the sum of four
  cells of the paper's Table 3, the Orbital and OrbitalPoorlyConstrained
  solutions on the primaries and on the secondaries of FX pairs (Section 5).
  FX is the type with no relative motion, AC and JK the accelerating types. DA
  and DJ are the types to which a pair is moved when the curvature cannot be
  attributed to the motion of the pair itself, as judged from the directions
  of the accelerations of the two components, which should point at each
  other. Of these the paper says: "These re-categorised solutions are
  candidates for hierarchical triple or quadruple systems" (299, p. 3).
- The candidate triples, and how many of them have an astrometric orbit. The
  DA and DJ
  pairs are mostly wide, "with 85% of the DA and 78% of the DJ populations
  lying beyond 500 au. This combination of a curvature-like term paired with a
  wide separation is the hallmark of hierarchical triples, in which the
  resolved pair traces the slow motion induced by an inner subsystem" (299, p.
  8). The paper's count: "In total, potential triple systems amount to 945 523
  when adding DA and DJ solutions (with the caveat that a small fraction among
  these might in fact be misclassified AC or JK solutions) for a total of 22
  829 105 binary systems, representing a fraction of 4.1%." (299, p. 18) From
  the cross-match of the components with the orbit tables, for the types
  Orbital, OrbitalPoorlyConstrained, AstroSpectroSB1 and AstroSpectroSB2:
  "Astrometric solutions thus characterise 135 967 systems among 945 523 DA and
  DJ pairs, thus representing 14.4% of them." (299, p. 18) The cross-match is
  the paper's Table 3 (Section 5).
- Our note on these two numbers: the 4.1% is the share of the published
  resolved pairs in which a component shows an acceleration that does not
  point along the pair. It is not corrected for inner companions that give no
  such signal, and it concerns pairs closer than 4 arcsec, which 18.8% of the
  sample's pairs are. The 14.4% says how often the orbit tables hold an
  astrometric orbit where route 3 sees such an acceleration. We read it as
  counting the four types named just before it, those of route 1 and the
  combined ones of route 6; the paper does not say which types the count
  includes. Neither is a detection efficiency.
- A linear pair with an inner companion can be rejected for that reason. The
  post-processing rejects linear pairs whose relative velocity implies too
  large a system mass, and the paper warns that this "may unduly reject a few
  genuine LN solutions in which one (or both) of the components hosts an
  unresolved astrometric binary, because the additional velocity associated
  with the inner pair then pushes the inferred orbital velocity above the
  adopted threshold." (299, p. 10)
- Genuine nearby pairs were lost in the final filtering. Paper 234 fitted full
  orbits to resolved pairs with a parallax above 10 mas, collected in test runs
  before the final run: "11% of the 103 individual resolved pair masses we
  derive in this section were rejected by the final filtering of the processing
  and are therefore not present in the resolved pair tables." (234, p. 5)
- A physical pair can be published in another table. Besides the two tables of
  resolved pairs there is optical_pair, the table of pairs "for which the best
  astrometric solution corresponds to that of two chance alignment sources"
  (211, p. 15). Paper 211 counts its own candidate pairs of nearby low-mass
  stars in the three tables (its Table 3, p. 15). Of its high-confidence
  binaries, 160,369 are in nss_resolved_pair, 90 in nss_resolved_pair_supp and
  26,262 in optical_pair; of all its binaries, 165,504, 97 and 111,138; of its
  high-confidence multiples, 71,418, 41 and 28,480; of all its multiples,
  148,914, 72 and 224,205. There is also a table of the links between pairs:
  "Additional information on stellar multiplicity is provided in the
  nss_multiplicity table which lists for a given source all pairs in which it
  was analysed jointly with another source." (297, p. 16) Paper 211 describes
  it as holding the sources involved in more than one pair, at most 20 within
  4 arcsec (211, p. 16, in our words).
- Our note: among the high-confidence binary candidates of paper 211 that are
  found in one of the three tables, 14.1% are in optical_pair
  ([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)). The paper reads
  the same table by confidence: of its binary candidates found in
  nss_resolved_pair, nss_resolved_pair_supp and optical_pair, the
  high-confidence ones are 97%, 93% and 24%, in that order (211, pp. 15-16,
  in our words). Which side is
  right for these pairs is not something the papers settle; paper 211 names
  contamination by background sources among the weaknesses of its own list
  (Section 5). For the lookup it means that a close pair of the sample has to
  be searched in all three tables.
- The error scales differ from those of the single-star solution: "the parallax
  significances of pair and single-star (AGIS) solutions should not be compared
  at face value" (299, p. 8). The paper gives the size: "pair-parallax
  uncertainties are inflated by a factor ranging from about 1.25 (FX) to about
  1.6 (DJ/JK)" (299, p. 20), relative to the uncertainty of the primary in the
  single-star solution.
- For most pairs of the linear type the BIC prefers a jerk model, and the paper
  does not take this at face value. "74%, 70%, and 68% of the retained LN pairs
  below 50 au, between 50 and 500 au, and beyond 500 au, respectively, have"
  (299, p. 11) a BIC difference above 10 in favour of the jerk model. The paper
  goes on: "Taken at face value, this would imply that a jerk model fits the
  majority of the LN class substantially better." (299, p. 11) It did not make
  the BIC the only criterion, because "it yields an implausibly large number of
  JK solutions at the wide separations where so many of these pairs reside"
  (299, p. 12), which it reads as a sign that the assumptions of the comparison
  do not hold there. "The final selection therefore rests on the astrophysical
  criteria of parallax significance and of the significance of the fitted
  acceleration or jerk vectors." (299, p. 12)
- Part of the accelerating type has implausible masses: 1,833 pairs, "37% of
  the AC sample" (299, p. 15), have an inferred total mass above 100 solar
  masses. The paper's reading: "Since such masses are implausible for genuine
  binaries, this high-mass population is most plausibly composed of DA-like
  configurations misclassified as AC (Sect. 6.3), in which a residual
  acceleration at wide separation is interpreted as the pair's mutual motion; a
  genuine bound companion in a hierarchical system may account for a subset of
  these systems." (299, p. 16)
- Pairs that share a star were solved separately: among the limitations is "the
  independent processing of pairs sharing a common component" (299, p. 1).
- 273 bright pairs are absent because of a filter error: "273 bright pairs (with
  G1 < 7) are missing from the archive nss_resolved_pair table." (299, p. 13)
- Outlier information is missing for two types: "a bug in the data transfer has
  resulted in the absence of outlier information for DJ and DA solutions in the
  epoch data files, as reported in the 'known issues' page." (299, p. 12)

One statement of the paper is about efficiency, without a number. It concerns
primaries fainter than G = 16, which are observed in windows of 0.7 by 2.12
arcsec, and the step of the ground processing that looks for a second peak
inside a window (the paper names it DIPD / ClosePairs). According to the
paper that step resolves a second peak out to about 300 mas: "This is the
reason why a high detection efficiency is observed for pairs with a separation
around 300 mas and with a primary magnitude in the range 16 < G <= 20." (299,
p. 30)

### 4.4 Route 4: the source environment (paper 283)

The threshold: "The signal-to-noise ratio, S/N, which sources must reach to be
reported by SEAPipe was set at S/N = 10." (283, p. 5) The purity expected at
this threshold, about 99%, comes from a paper we have not read (the value is
left out of the quotation): "This is where we expect the purity of the vanilla
pipeline to be ... from the analysis presented in Harrison et al. (2023)."
(283, p. 5) The recovery tests are described in Section 3.1. Of the selection
function the paper says: "The full SEAPipe selection function is complicated by
the non-uniform coverage of the sky both in terms of the number of transits and
scan orientations." (283, p. 5) Its abstract calls the result of the tests "an
approximation to the selection function of SEAPipe" (283, p. 1). The tests hold
for the sources that the pipeline processed; 34.2% of all sources never
qualified (Section 3.1).

### 4.5 Route 5: spectroscopic binaries (paper 270)

The paper gives the input cuts, the models and the filters of the single-lined
spectroscopic solutions. Its counts are in Section 5. Whether a spectroscopic
label counts as a companion for Test 0 is a choice for the counting rule; the
plan's rule 7 applies to it: "Where a later registration leaves a choice open,
the result is computed under each option, and a letter fires only if every
option gives it." (plan, 9A.2) We did not read Doc 11.5 to 11.7.

### 4.6 The accelerations of the astrometric solution (paper aa62345)

The earlier record describes these in its Section 3.6. The paper gives the
conditions under which an acceleration or jerk was passed on to the binary
processing (aa62345, p. 26): parallax above 0.5 mas; G below 18; an
acceleration or a jerk vector larger than three times its formal uncertainty;
more than 11 visibility periods used; the largest semi-axis of the
nine-dimensional error ellipsoid below 100 mas; and a parallax over error above
20, of which the paper says: "This at first sight perhaps surprising criterion
was found experimentally, but it can also be motivated theoretically." (aa62345,
p. 26) These conditions "led to the delivery of 14,253,041 sources (slightly
under 1% of the total)" (aa62345, p. 26), the third list of Section 4.1. The
astrometric solution fitted no acceleration without a jerk: "Contrary to Gaia
DR3, no acceleration solutions without jerk terms were produced; for DR4 this
was no longer necessary, as sufficient numbers of observations were now
available for all sources except for very faint ones and highly crowded ones."
(aa62345, p. 26)

Two definitions that an emulation needs. "a visibility period is a group of
observations separated from other groups by a gap of at least four days"
(aa62345, p. 18). And the rule for outliers in what the paper calls the secondary
solutions, the six-parameter solutions made for all sources (aa62345, p. 5): an
observation whose weight factor in the first step of the solution is below 0.2
is rejected, and (the formula left out) "The threshold of 0.2 on the Step 1
downweighting factor corresponds to a threshold of ... 4.83 on the absolute
value of the normalised residual." (aa62345, p. 15)

## 5. Published companion statistics read in the papers

This extends the list of Section 9 of the earlier record, which the plan asks
for: the counting rule "lists every published DR4 companion statistic its
authors had read when it was written" (plan, 9A.3). All of it was read on
2026-12-02 between 15:10 UTC and the commit of this file. Counts printed with
spaces in the papers are written with commas. None is specific to the sample.

Route 1 (216).

- 118,530,288 sources processed, in the six lists of Section 4.1.
- Solutions by type (Table 1, p. 7): Orbital 3,421,010; AstroSpectroSB1
  262,011; AstroSpectroSB2 1,182; OrbitalPoorlyConstrained 551,418; JerkColour
  3,365,820; and five types of variability-induced movers, VIMO 200, VIMA2 38,
  VIMA4 89, VIMF 2,841 and VIML 934. The sum is 7,605,543. Orbital,
  OrbitalPoorlyConstrained and JerkColour sum to 7,338,248, the number the
  earlier record gives in its Section 9 for the main search of route 1. All
  ten counts equal those of the documentation's Table 11.1 (earlier record,
  Section 8).
- Which tables the counts cover. The caption of Table 1 says: "An asterisk
  indicates that the count sums the main and _supp archive tables." (216, p. 7)
  In the table as extracted, the asterisk is on every row except VIMO, VIMF
  and VIML. The earlier record noted in its Section 8 that JerkColour + VIMA2 +
  VIMA4 equals the row count that the documentation gives for the main
  acceleration table alone, although the documentation marks these counts in
  the same way. The paper does not resolve this, and we have not looked at the
  tables.
- What became of the DR3 solutions: "Among the Gaia DR3 Acceleration9, 84 293
  among 91 268 (92%) now become orbits, with an average period of 1 288 days.
  Concerning the Acceleration7, 166 647 among 246 947 (67%) become orbits, with
  an average period of 1 705 days." (216, p. 8) And: "a significant fraction
  (about 11 000 i.e. 6.5%) of the Gaia DR3 orbits appear not having been
  confirmed." (216, p. 8)
- Within 200 pc: 200,320 orbital solutions from the two searches on 123,729
  sources, with the shares of Section 4.2. Of the OrbitalPoorlyConstrained
  solutions: "among the 9 665 solutions within 200 pc, 6 576 also received an
  OrbitalAlternative solution" (216, p. 10), which is 68.0%.
- The gain in orbits over DR3 is given as a factor of about 22 (216, p. 12).
- A known error in the choice of model, for nearly circular orbits: the paper
  reports "about three hundred solutions, where the JerkColour has been
  preferred over the Orbital solution due to the BIC being incorrectly
  computed" (216, p. 11). The sentence stands in the paper's comparison of the
  two orbit searches, for which solutions were selected up to 200 pc (216, p.
  10); it does not say whether the number is for that selection or for the
  whole table.
- The error bars of binaries in the single-star solution: the comparison shows
  "that the AGIS uncertainties are underestimated when the single star model is
  applied on non-single star, increasing with the perturbation level. This
  represents a factor 3 underestimation for bright stars and much larger than 5
  on proper motions for long periods." (216, p. 9) The validation paper finds
  the same for parallaxes: "the factor 4 underestimation is still present"
  (215, p. 8).

Route 2 (223, 248).

- 5,798,902 sources searched (248, p. 2). Published single-orbit solutions of
  type OrbitalAlternative: 132,616 in nss_two_body_orbit (223, p. 8), which is
  2.3% of the sources searched. The other counts of this route are in the
  earlier record.
- 300 solutions passed every filter except the one that needs 21 visibility
  periods (223, p. 7).

Route 3 (299).

- 22,829,105 pairs. By type (p. 20): FX 20,032,214; LN 1,844,267; AC 4,932; JK
  2,169; DA 471,765; DJ 473,758; and 10,487,303 optical pairs. These agree with
  the documentation's Table 11.1.
- The input: "Starting from an input list of 170.7 million candidate pairs"
  (299, p. 1).
- "945 523 DA and DJ pairs" (299, p. 18), 4.1% of the pairs, which the paper
  reads as candidate triple systems. By the paper's count 135,967 of them,
  14.4%, have an astrometric orbit in the orbit tables (Section 4.3).
- "57% of the LN pairs and 89% of the FX pairs lie beyond 500 au." (299, p. 9)
  The paper's Table 2 (p. 9) gives the pairs of each type by physical
  separation, with the separation at which the distribution of the type peaks:

  | Type | Peak (au) | Below 50 au | 50 to 500 au | Above 500 au |
  |---|---|---|---|---|
  | JK | 7.5 | 237 | 1,009 | 923 |
  | AC | 22.5 | 2,608 | 1,257 | 1,067 |
  | LN | 177.5 | 21,006 | 781,077 | 1,042,184 |
  | DA | 217.5 | 2,615 | 66,699 | 402,451 |
  | DJ | 247.5 | 2,738 | 101,542 | 369,478 |
  | FX | 397.5 | 848,917 | 1,347,973 | 17,835,324 |

  Each row sums to the count of its type
  ([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)).
- Within 200 pc (a parallax of at least 5 mas) the table holds "92 166 physical
  pairs with accurate parallaxes" (299, p. 9), which means a parallax over
  error above 20, at separations of 50 to 50,000 au. The paper compares this
  with 55,128 wide pairs of a catalogue that it cites as El-Badry & Rix (2023).
  For that citation its reference list gives the VizieR catalogue
  J/MNRAS/480/4884 (299, p. 23), which is the catalogue of El-Badry and Rix
  (2018), and our copy of that catalogue has 55,128 rows
  ([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)). The paper notes
  that "the latter imposes, however, further photometric criteria that were not
  implemented in the above nss_resolved_pair count" (299, p. 9). The ratio is
  1.67.
- The cross-match of the components of the pairs with the orbit tables, the
  paper's Table 3 (p. 20). The columns are the types of pair, OP standing for
  the optical pairs. The first number of a cell counts the sources with a
  solution of the row's type that are the primary of such a pair, the second
  those that are the secondary; where the paper prints one number, one is
  given. "Only the most numerous cross-matches have been listed." (299, p. 20)
  The first ten solution types are from nss_two_body_orbit, the last two from
  nss_multiple_orbits.

  | Solution type | OP | FX | LN | AC | JK | DA | DJ |
  |---|---|---|---|---|---|---|---|
  | (pairs of the type) | 10,487,303 | 20,032,214 | 1,844,267 | 4,932 | 2,169 | 471,765 | 473,758 |
  | AstroSpectroSB1 | 5,185 | 2,019 + 7 | 1,132 + 43 | 2 + 0 | 11 + 0 | 728 + 17 | 4,204 + 72 |
  | AstroSpectroSB2 | 21 | 1 | 11 | 0 | 0 | 7 | 7 |
  | EclipsingSpectroSB1 | 172 | 89 | 122 | 0 | 0 | 68 | 85 |
  | EclipsingSpectroSB2 | 10 | 4 | 11 | 0 | 0 | 3 | 5 |
  | Orbital | 120,199 | 34,709 + 762 | 11,580 + 1,334 | 32 + 9 | 118 + 25 | 16,322 + 1,424 | 74,079 + 6,211 |
  | OrbitalPoorlyConstrained | 17,061 | 2,025 + 49 | 748 + 102 | 12 + 2 | 53 + 14 | 7,062 + 260 | 34,108 + 1,456 |
  | OrbitalAlternative | 5,363 | 441 + 18 | 2,161 + 501 | 15 + 7 | 21 + 5 | 421 + 97 | 2,626 + 513 |
  | SB1 | 10,602 | 4,118 + 52 | 4,689 + 549 | 36 + 5 | 16 + 4 | 2,369 + 139 | 4,229 + 227 |
  | SB1ScanAngleK1 | 112 | 73 | 133 | 3 | 2 | 49 | 87 |
  | SB2 | 97 | 22 | 184 | 10 | 1 | 46 | 72 |
  | OrbitalAlternativeAcceleration | 365 | 21 + 2 | 239 + 52 | 70 + 40 | 7 + 5 | 70 + 15 | 212 + 40 |
  | OrbitalAlternativeJerk | 175 | 5 + 0 | 72 + 31 | 20 + 12 | 17 + 1 | 61 + 7 | 180 + 26 |

  Both tables were transcribed from the extracted text and checked against the
  image of the page.
- Our note: in the DA and DJ columns the four types that the text names
  (Orbital, OrbitalPoorlyConstrained, AstroSpectroSB1, AstroSpectroSB2) sum to
  145,957 sources, 136,517 of them in the first numbers of the cells
  ([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)). The text gives
  135,967 systems and does not say how it counted them.
- 37,545 Orbital or OrbitalPoorlyConstrained solutions on components of fixed
  pairs; 1,833 accelerating pairs with implausible masses; 273 missing bright
  pairs; the shares of linear pairs for which the BIC prefers a jerk model,
  which the paper does not take at face value (all in Section 4.3).

Route 4 (283): no count of companions was taken from this paper; the threshold
and the tests are in Sections 3.1 and 4.4.

Route 5 (270): "This updated release expands the inventory of single-lined
spectroscopic solutions to 350 915 SB1 and 77 586 TrendSB1 solutions. It also
elevates the count of combined astrometric-spectroscopic binary solutions from
33 467 to 263 193. The main results include the identification of 1 028
triple-star systems (SB1+SB1) and 256 spectroscopic binaries featuring pulsating
stars." (270, p. 1) Against a catalogue of known spectroscopic binaries, the
periods of about 75% of the matched solutions agree (Section 3.1); this is a
rate of period agreement, not of detection.

Other papers.

- Known visual binaries with any DR3 or DR4 non-single-star solution: 75 of 664,
  11.3% (284, p. 11). The 664 are a selected set with periods above 10 years
  (Section 3.4).
- Companions from planets to low-mass stars in a strict selection of route 2
  (248; Section 3.2): 1,800 companions below 120 Jupiter masses with periods
  of 300 to 3000 days in the paper's best sample; 179,197 reference stars; a
  first-order completeness that the text gives as close to 1 above 15 Jupiter
  masses, below 0.5 under 3.9 and about 0.01 at 1 Jupiter mass; the strict
  selection keeps 86.8% of the published single-orbit solutions and 67.1% of
  the published two-orbit solutions (248, p. 4).
- Planet candidates: an average completeness of 38.7% from injected signals,
  over the range given in Section 3.3, and 246 candidates in that range (292,
  p. 44). Of the candidates matched to the resolved-pair tables: "Of the 419 TBO
  candidates matched to resolved_pair and resolved_pair_supp, 381 are found
  around primaries and 38 around secondaries. As for the 43 MAO candidates, 33
  are around primaries and 10 orbit secondaries." (292, p. 37) TBO and MAO are
  the paper's abbreviations for its candidates with a two-body orbital solution
  and with multiple astrometric orbital solutions.
- A noise floor. The paper fits the astrometry of stars with planets known
  from radial velocities and finds a bias in the size of the fitted orbit:
  where the expected size is below 50 microarcseconds, the fitted sizes align
  near 30 microarcseconds, which the paper reads as the systematic noise floor
  of DR4 per transit. "In such cases we cannot claim that the planetary signal
  is present in the Gaia data." (292, p. 23)
- Nearby low-mass stars: "426,179 high-confidence binary candidates and 240,818
  high-confidence higher-order multiple-system candidates" (211, p. 1) within
  500 pc. These come from a search for companions that Gaia resolves
  (separations above 0.15 arcsec), kept as high-confidence where the
  chance-alignment probability is below 0.1 (211, pp. 14-15); the same
  threshold leaves 1,689,217 low-confidence binary candidates and 2,646,440
  low-confidence candidates of multiple systems (211, p. 15). The list is
  public: "The gbms_multiples table in the Gaia DR4 archive contains the
  binary/multiple candidates found in this section." (211, p. 14) The paper
  gives wide-binary fractions of 2.2 to 4.2% in the 500 pc sample and 8.84% in
  a 100 pc sample of M0 to M7 dwarfs that it considers complete, against the
  3.4% of the 100 pc catalogue of 2021 (211, p. 15), and 3.2%, 8.7% and 11.5%
  for M dwarfs within 500, 100 and 25 pc (211, pp. 23-24), which it says is
  higher than the literature, likely because of contamination by background
  sources and unresolved multiples. How many of
  these candidates sit in the resolved-pair tables and in optical_pair is in
  Section 4.3.
- Masses from resolved pairs: paper 234 gives full orbital solutions with
  well-constrained masses for 103 resolved pairs, with a median precision of
  3%, and rough solutions for 381 systems, in the table resolved_pair_orbit
  (234, p. 13, in our words). Eleven per cent of the 103 are not in the
  resolved-pair tables (Section 4.3).
- Star clusters: paper 212 removes stars from its cluster radial velocities on
  the basis of the tables of binaries and of variables, and shows the effect of
  each criterion in its Figure 12. "Most exclude 10% or less of the stars in a
  given cluster, with the exception of nss_masses, which can exclude a higher
  fraction for some clusters." (212, p. 15)
- Radial velocities of astrometric binaries: "Some 1.5 million sources were
  assumed to be astrometric binaries from a preliminary NSS pipeline solution."
  (297, p. 14) Their spectra were corrected for the motion of the photocentre.
  "For a subset of 640 thousand of these sources, the astrometric orbital
  parameters were used to derive a systemic radial velocity" (297, p. 14).
- The nearest stars: a separate catalogue of fits for 358 sources, of which 351
  are closer than 10 pc (226, p. 8), and a comparison on "47 stars with jerk
  solutions" (226, p. 8). Of the 333 stars that this catalogue shares with the
  astrometric solution, "a majority of stars (57%) have an acceleration
  component with S/N > 3" (226, p. 8). The catalogue's models propagate the
  position in three dimensions "to properly account for the perspective
  acceleration effects" (226, p. 5), so the fitted acceleration comes on top
  of the perspective term. The page attributes the largest offsets in position
  and proper motion from the astrometric solution, 10 sigma or more, to
  "components of binaries or multiple stars" (226, p. 8) and does not say how
  many of the accelerations are due to companions.
- Radial velocities of wide pairs: with the catalogue of El-Badry et al. (2021)
  and a chance-alignment ratio below 0.1, "There are about 700 000 pairs with
  measurements of radial velocity for both members of the pair." (215, p. 19)
  This concerns the later tests of the plan, not Test 0.

## 6. Where the papers differ from the documentation or from our earlier record

### 6.1 The time span of the data

The earlier record grouped the model's companions at 5.5 years, "the time span
of the DR4 data, which ESA had published long before" (reading record). The
papers print two spans, and their dates give a third, shorter one.

- Data collection: 66 months. "With a temporal baseline of about 66 months,
  nearly double that of DR3" (216, p. 2).
- The astrometric solution: "The data for the astrometry therefore start on 11
  October 2014 (02:54 UTC) and cover 1927.8 days or 5.28 yr, with some
  interruptions mentioned below." (aa62345, p. 3)
- The binary processing started later than the astrometric solution. Among
  the improvements that its paper lists as still possible: "The starting date
  for the operations should be set to JD = 2456941.621854619, just after the
  fourth payload decontamination and refocus (cf. Table 1.13 of the online
  Documentation), instead of JD = 2456991.4814814813. This represents a gain of
  more than one month and a half compared to what has been used for NSS DR4
  processing" (216, p. 11). The gain is counted from 11 October 2014, the
  start of the astrometric solution.
- The exoplanet pipeline started at the same time: "Discard data taken before
  29 November 2014, which correspond to ~127 days since 25 July 2014." (223, p.
  2) Here the loss is counted from the start of the collection. "This filter
  removed ~6% of the full timespan" (223, p. 2). Its authors call these data
  "erroneously discarded during the pipeline processing" (223, p. 12), and
  advise: "We recommend that users disregard this filter and consider using the
  full available data timespan" (223, p. 2).
- The step was shared: "For Gaia DR4, all astrometric exoplanet and binary
  pipelines employed the same pre-processing that consisted of filtering and
  combining the input epoch_astrometry." (223, p. 2) The paper on the release
  has a sentence to the same effect. It follows directly on the description
  of the exoplanet catalogues, inside the same paragraph, and its wording
  names the non-single-star (NSS) processing, not that pipeline alone: "due to an oversight in the data
  filtering for NSS processing, the epoch astrometry collected before
  November 29, 2014 was not used. These data can (and should) of course be
  included in analyses of the epoch astrometry." (297, p. 16) The paper on
  route 1, quoted two bullets above, likewise speaks of what was used for the
  NSS DR4 processing.
- The collection itself, in the paper on the astrometric solution, runs from
  25 July 2014 (10:30 UTC) to 20 January 2020 (22:00 UTC), which the paper
  gives as 2005.5 days (aa62345, p. 3).
- Route 3. Its paper prints "a baseline of 66 months" (299, p. 1) and "over
  the 66-month baseline" (299, p. 8), speaks of a DR4 time span of about 5.5
  yr (299, p. 28, in our words) and prints no start date. For the handling of
  blended and multiple transits it points to Section 11.4.3.1.2 of the
  documentation, and it adds that "the description of the pre-processing and
  of the solving method may be found in Sects. 11.4.3.2 and 11.4.3.3 of the
  same documentation." (299, p. 4) Section 11.4.3.1.2 of the documentation, a
  page the earlier record lists as read, says that the transits of resolved
  pairs were filtered by the same rules as in its Section 11.1.3.1. That
  section holds the filter that removes every observation made before 29
  November 2014, which the earlier record has as "Observations from the first
  months, before 29 November 2014, are not used." (reading record) The
  statements of 223, p. 2 and 297, p. 16, quoted two bullets above, cover
  route 3 by their wording as well. We therefore take the later start to
  apply to route 3. This is our
  reading: paper 299 prints no start date, and we have not checked it on the
  tables.
- Route 5 works on radial velocities, not on the epoch astrometry: "the data
  treated are those acquired between 25 July 2014 and 20 January 2020, thus
  spanning the first 66 months of the extended mission of the satellite." (270,
  p. 2)

Our note: the astrometric solution, and so the accelerations of Section 4.6,
used 5.28 yr, and the whole collection spans 5.49 yr; both are printed
(aa62345, pp. 3 and 35). The span that the non-single-star processing and the
exoplanet pipeline used is not printed in any paper we read. We computed it
from the printed start, 29 November 2014, on the assumption that these
pipelines' data end where the astrometric solution's do: 1,877.9 days, 5.14 yr
([data/dr4_papers_facts.txt](data/dr4_papers_facts.txt)). An emulation must
give each route its own span: 5.14 yr for routes 1 and 2 and, on the reading
above, for route 3; for route 5 the 66 months of its radial velocities. For
route 4 we found no start or end date in print: its paper speaks of "Gaia DR4
comprising 5.5 yr of data" (283, p. 11), and paper 284 of "the nominal 5.5 yr
Gaia baseline (2014.6–2020.1)" (284, p. 10). For route 6 we found no span of
its own; it combines the data of other routes. The 5.5
yr of the earlier record's Section 11 was a boundary for description and enters
no threshold, so no number of that record changes; a companion with a period
between 5.14 and 5.5 yr is nearer to the acceleration regime than that grouping
suggests.

One sentence of the earlier record is affected. Its Section 3.6 says, from the
documentation, that the ten-parameter solutions were made "over a time range of
5.5 years" (reading record). The documentation's sentence, which defines a
suspiciously large acceleration, speaks of the 5.5 years of the mission that
enter DR4. The paper has the same sentence with "over the 5.28-year" (aa62345,
p. 27) in that place, the span of the astrometric solution.

### 6.2 The parallax-error ceiling

The earlier record gives the common criterion of route 1, from the
documentation, as a parallax error below 0.5 mas for G below 18. Appendix B of
216 prints the square root of 0.5 mas (0.707 mas). We checked both: the
documentation's formula has 0.5 with no root, and the paper's page image has the
root sign. We do not know which was applied. The counting rule should carry
both readings under the plan's rule 7.

### 6.3 Angular resolution

The earlier record used 0.2 arcsec as Gaia's approximate angular resolution, as
a boundary for description. Paper 211 gives 0.15 arcsec, citing the paper on the
astrometric solution (the arcsecond sign is left out): "At the maximum angular
resolution of Gaia, 0.15 ... (Hernandez et al. 2026), closely separated multiple
objects are blended into single sources." (211, p. 10) Paper 299 gives 120 mas
as the smallest separation of the resolved-pair table (Section 4.3), and the
documentation's statistics of the table give 160 mas (Section 6.5). The
boundary enters no threshold of the earlier record.

### 6.4 Sources without a probable DR3 match

The known-issues page estimates that fewer than 20 sources are, in its words,
apparently unmatched. The earlier record takes these to be the sources with no
DR3 neighbour at all (earlier record, Section 4). Paper 211 reports a much larger
number of nearby stars without a probable match. A probable match is a flag of
the match table: a DR3 source within 60 mas of the DR4 source, once that has
been moved back to the DR3 epoch, and of similar brightness (earlier record,
Section 4). Of
the low-mass stars of the Gaia Catalogue of Nearby Stars: "Therefore, there are
8883 sources that are missing because no probable match was found." (211, p. 8)
That is 4.3% of the 206,010 stars the paragraph starts from. (The paragraph's
own two counts differ by 8,881, not 8,883.)

Our note: the earlier record's Section 4 describes one way in which a nearby
star can lose its probable match: a source whose astrometry comes from the
non-single-star solution has no proper motion in the main source table, so it
is not moved back to the DR3 epoch before the match. The paper on the release
states the missing columns itself: "In the gaia_source table the parallax and
proper motions are missing for about 3 million sources with astrometry from
the NSS pipeline. This concerns mainly sources with 'JerkColour' solutions, as
well as sources with 'OrbitalPoorlyConstrained' or 'AstroSpectroSB2'
solutions." (297, p. 20) The earlier record (its Sections 4 and 5) counts
about 3.5 million sources for the same three types from the documentation's
statistics. Whether other types are affected is a fact of the tables that we
have not looked up. The validation paper
prints which pipeline supplied the astrometry of the main source table (215,
p. 7, Table 1): the astrometric solution with six parameters for 1,759 million
sources and with two parameters for 142 million, the source environment
analysis for 81 million, the processing of a selected set of crowded fields
(the table's SIF CF) for 10 million, the two-body orbits for 4 million, the
accelerations for 3 million, the multiple orbits for 14 thousand and the
variability-induced movers (the table's NSS VIM FL; the page does not explain
FL) for 3 thousand. "Because
each pipeline has its own needs and preferences, some fields in gaia_source
are not always populated." (215, p. 6) The count of paper 211 may be this
loss, seen on stars within 100 pc. The paragraph that prints it
does not say which stars are lost or why. Earlier, on its p. 2, the same paper
says that sources whose parallaxes should come from the non-single-star
pipeline have none in the main source table and were not in its initial
queries; 89,872 such sources meet its selection, 0.1% of its catalogue. They
were added to its table with a flag and are left out of its analysis (211, p.
2, in our words). It does not connect this to the 8,883. For the low-mass
stars of the Gaia Catalogue of Nearby Stars, then, the probable-match flag
lost 4.3%. What share a
counterpart definition that relies on the flag would lose among the stars of
our sample is not known. If the cause is the one just described, the lost
stars would be preferentially those that DR4 labels as having a companion.

### 6.5 Smaller differences

- The black-hole candidate list is cited as Müller-Horn et al. (2026) in 216 and
  as 2025 in the documentation.
- The separations of the resolved-pair table: between 120 mas and 4 arcsec in
  299 (Section 4.3); from 0.160 to 4.1 arcsec in the earlier record (its
  Section 3.5), which took them from the documentation's statistics of the
  table's columns.
- TrendSB1 solutions: 77,586 in the abstract of 270, 78,400 in the
  documentation's Table 11.1 (a difference of 814). The combined count 263,193
  agrees (262,011 + 1,182).
- Optical pairs: the abstract of 299 says 9.9 million, its table 10,487,303.
  The documentation's Table 11.1 has 9,915,773 optical pairs plus 571,530 with
  an acceleration, which sum to 10,487,303.
- The supplementary tables are not folded into the main source table: "These
  supplementary tables are not consolidated in gaia_source." (215, p. 21) The
  same holds for the binary astrometry of wide pairs: "one reason why the NSS
  astrometry of wide binaries is not consolidated in gaia_source is due to the
  colour dependency of the parallax zero point" (215, p. 22).
- The rejection of outliers inside a transit, before the binary fits: 216
  compares each CCD observation with the median of its transit and rejects it
  beyond three times its stated uncertainty (216, p. 3, in our words). The
  paper calls its account of the pre-processing a summary and refers to the
  documentation for the detail (216, p. 3, in our words). The documentation's
  Section 11.1.3.1, a page the earlier record lists as read, gives the step
  as part of a recipe meant to reproduce the filter, with a sigma estimated
  from the scatter of the observations (a median absolute deviation); it asks
  for at least 5 valid CCD observations before the clipping and at least 5
  after it. The paper asks for at least 5 after it. The two differ in the
  sigma. We do not know which was applied.

## 7. Wide binaries and tests of gravity in the papers

We searched all 52 texts for modified gravity (MOND as a word, Milgrom, modified
gravity or dynamics) and for tests of gravity (the phrases are listed in
[calcs/dr4_papers_sweep.py](calcs/dr4_papers_sweep.py); output
[data/dr4_papers_sweep.txt](data/dr4_papers_sweep.txt)).

- Modified gravity: no paper mentions it.
- A test of gravity: one passage, in the paper on the nearest stars and its
  later version, about the orbit of Proxima around Alpha Centauri: "It could
  eventually provide a valuable test of Newtonian gravity in the very-weak-field
  regime (Beech 2011; Banik & Zhao 2018) although Gaia's accuracy is not yet
  sufficient" (226, p. 18).
- Wide binaries appear in 8 papers, as tools and as products. The resolved-pair
  paper names "wide binaries as probes of the Galactic gravitational potential"
  (299, p. 1) among the uses of its table. The validation paper uses the
  catalogue of El-Badry et al. (2021) to test parallaxes and radial velocities
  (215, pp. 8 and 19). The paper on astrophysical parameters uses a catalogue
  we have not seen: "we exploit the new catalogue of Lindegren et al. (2026) who
  have identified several hundred thousand new wide binaries" (245, p. 13).
- A bias in the parallaxes of close pairs: "A peculiar effect noted only in
  Gaia DR4 is the 'proximity bias' described in Appendix B.6 of Lindegren et
  al. (2026). It was discovered as a systematic difference in parallax between
  the components of resolved binaries having a separation of less than about 4
  arcsec, but it is likely present whenever two sources are sufficiently close
  on the sky as a parallax bias in either or both sources." (aa62345, p. 32)
  The same page gives its largest size as about 13 microarcseconds for
  separations below 1 arcsec, much smaller beyond about 2 arcsec, and possibly
  absent at all separations for sources brighter than magnitude 13. The
  validation paper sees it in its own test and reports a second reading: "The
  wide binary test sees the proximity bias described in Appendix B.6 of
  Lindegren & et al. (2026) but Babusiaux & et al. (2026) shows that the issue
  does not seem to be due to an issue with the epoch astrometry but could be
  more related to the presence of orbital signal in the sample." (215, p. 8)
  Paper 234, in its fits of resolved pairs, let the zero point of the parallax
  of the secondary vary: "we do not see any systematic (Fig. 6). The small
  scatter across the full magnitude range indicates that there is no
  information in the data that would require the presence of a proximity
  bias." (234, p. 6)

Our note: we found no paper in the folder that analyses the internal velocities
of wide binaries at low accelerations. We found none that gives a rate of
unresolved companions for pairs wider than 4 arcsec, and none that gives such a
rate corrected for detection at any separation. What is printed for pairs
closer than 4 arcsec is the 4.1% of candidate triples of paper 299 and its
cross-match with the orbit tables (Sections 4.3 and 5). The proximity bias
concerns pairs closer than 4 arcsec, which 18.8% of the sample's pairs are. It
is a bias in parallax and not in a companion label, so it does not enter a
count of labels; whether it matters for the later tests of the plan, which use
DR4 kinematics, is a question for their registrations. The paper that we take
to be Lindegren et al. (2026) is among those not downloaded (Section 2.3).

## 8. Notes for the counting rule and for the emulation

These are working notes. They decide nothing.

1. The efficiency has to be built by us (Section 3.5). The earlier record's
   note 13 said that the thresholds of the second orbit search and of the
   resolved pairs were incomplete without the papers. For route 2 the papers
   now print the output filters and the requirements on the data (Section
   4.2), and one of them prints a rough detection limit against which an
   emulation of that route can be compared (Section 3.2). For route 1 they
   confirm the documentation's criteria with one difference (Section 6.2).
   Route 3 is different in kind: what it publishes for a pair depends on how
   the two images were separated and matched, which a simulation of the
   astrometry alone does not reproduce.
2. Some criteria cannot be emulated from astrometry alone: the efficiency and
   the goodness of fit, whose formulae are in sources we have not read, and the
   image-based quantities (`ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak`,
   the SA quantities, the counts of multi-peak and blended observations). The
   first two of these are columns of the EDR3 source table. Their DR4 values,
   and the other quantities, would need a DR4 query, which comes after the
   rule.
3. Each route has its own time span (Section 6.1): 5.28 yr, as printed, for
   the accelerations of the astrometric solution; 5.14 yr for routes 1 and 2,
   which is our computation from the printed start date, and for route 3 on
   our reading of the statements quoted there; for route 5 the 66 months of
   its radial velocities. For route 4 we found no start or end date in print
   (its papers speak of 5.5 yr of data), and for route 6 no span of its own.
4. The parallax-error ceiling has two readings (Section 6.2).
5. The model is chosen by BIC and an orbit can be preferred to an acceleration
   (Section 4.1): 92% of the DR3 nine-parameter accelerations are orbits in DR4
   (Section 5). A count by label must take all astrometric types together or
   state which it takes.
6. One source can carry labels from several routes and tables. Of the sources
   within 200 pc with an orbit, 62% have one from both searches; in the main
   orbit table about 84,000 sources carry orbits from both searches (and about
   360 sources in the supplementary table; 223, p. 9) and 12,405 carry an
   alternative orbit and a spectroscopic one (Section 4.2). The supplementary
   tables hold
   solutions that replace those of the main tables. They are not consolidated
   in the main source table (Section 6.5). The rule must count stars, not
   rows.
7. The orbit fit of route 1 rejects at most one transit as an outlier and
   adds a jitter in quadrature; the pre-processing before it rejects CCD
   observations that deviate from the median of their transit by more than
   three times their uncertainty, keeps a transit only if at least 5 CCD
   observations remain, and inflates the errors of about 2.5% of the sources
   (Section 4.1). The documentation, to which the paper refers for the detail,
   describes the rejection with a scatter estimated from the data in place of
   the stated uncertainty (Section 6.5).
   Fits of small signals that are constrained by radial velocities return
   orbit sizes near 30 microarcseconds, which their paper reads as the
   systematic noise floor per transit (Section 5). The one injection test
   for the Orbital criteria that we found in the papers added 30 or 60
   microarcseconds in quadrature, by magnitude (Section 3.3). Which errors
   and which rejection rule the emulation uses is a choice for the rule.
8. For pairs of the sample closer than 4 arcsec, route 3 has the biases of
   Section 4.3: a pair with an inner companion can be published as a fixed
   pair, and unequal pairs are disfavoured among the accelerating types. A
   linear pair with an inner binary can be rejected for its inferred mass; 11%
   of the genuine pairs of paper 234 were lost in the final filtering; the
   parallax errors of pairs are inflated by 1.25 to 1.6. A lookup of close
   pairs must include optical_pair, where a physical pair can be published,
   and nss_multiplicity, which lists the pairs that share a star.
9. The single-star error bars of real binaries are too small by a factor of 3
   to 4 or more (Section 5). This matters for any threshold of the form signal
   over error taken from the main source table, and for the later tests.
10. A counterpart definition must not rely on the probable-match flag alone
    (Section 6.4).
11. The archive paper gives the limits that apply to the lookup of the 28,142
    stars. Jobs without an account are limited to 1 minute and 50,000 rows and
    are kept for 24 hours; with an account, 120 minutes, no row limit, and no
    expiry (209, p. 7, Table 1). The plan requires that "the archive job
    identifiers and creation times of this program's DR4 queries are published
    with each result" (plan, 9A), which an account makes simpler to keep.
12. Outside points exist in print against which the emulation can be checked,
    each with its limits. Section 3.5 lists them: among them the rough limit
    of paper 248 and the effective threshold of paper 223 for route 2, the
    planet map of paper 292 for the Orbital criteria, the overlap of the two
    orbit searches within 200 pc, and the 11.3% of paper 284 for long periods.
13. Two available papers that bear on companions are unread (Section 2.3):
    Bashi et al. (2026), on the analysis behind the table rvs_two_body_orbit,
    and Harrison et al. (2023), on the pipeline of route 4. The plan asks for
    the validation papers "before any cross-match" (plan, 4.6). We intend to
    read both before any cross-match. The counting rule has to say whether a
    row of that table counts as a companion label; the table starts from
    astrometric orbits that were already found (Section 2.3). Two cited
    sources bear on the efficiency and are unread as well: Pinamonti &
    Sozzetti (2026), the injection framework behind the planet map, and Merle
    et al. (2026), the catalogue of known spectroscopic binaries. The six
    companion papers that ESA expects in 2027 cannot be read before the rule
    is due, and the rule has to be written without them.
14. The recovery rates of route 4 hold for sources that the pipeline
    processed. Whether a star of the sample was processed, and with which
    outcome, is a DR4 fact (Section 3.1).
15. Route 2 has three selections that an emulation has to reproduce or
    bracket: the gate before any companion model is tried (a periodogram peak
    with a false-alarm probability below 0.5); the choice of model inside the
    pipeline, after which 1,959,283 solutions with an orbit were retained, a
    number equal to 33.8% of the sources searched; and the output filters,
    which cut the number of solutions to about a tenth and act like a
    threshold that was never imposed explicitly (Section 4.2).

## 9. What remains unread

- The nine papers of Section 2.3 that ESA lists as available, among them Bashi
  et al. (2026) and Harrison et al. (2023), which bear on companions.
- The other sources named in Section 2.3. Pourbaix et al. (2022) and Halbwachs
  et al. (2023) hold the two formulae of Section 4.1. Pinamonti & Sozzetti
  (2026) holds the injection framework of Section 3.3, and Merle et al. (2026)
  the catalogue of known spectroscopic binaries of Section 3.1.
- The papers that ESA marks as expected in 2027, six of which bear on
  companions (Section 2.3). They are not available.
- Doc 11.5 to 11.7 and Doc 11.9.2 to 11.9.4.
- In the papers read in part (292, 225, 234), everything outside the sections on
  methods, completeness and statistics; in the 34 papers searched by keyword,
  everything outside the passages found.
- Figures. We worked from the text extracted from the PDF files, which holds no
  figures and can garble formulae and tables. Page images were looked at only
  for Appendices A and B of 216 and for Tables 2 and 3 of 299. The recovery
  rates of paper 283 (its Figures 1 and 2), the curves behind the estimate of
  paper 248 (its Figures E.1 to E.3) and the completeness map of paper 292 (its
  Figure 45) exist only as figures and were not digitised. The other figures
  that this file names were not looked at either (Figure 3 of 216, Figure 4 of
  283, Figure 17 of 299, Figure 12 of 212, Figure 6 of 234), nor were the
  figures behind any statement that we took from a paper's text: for all of
  these we have the papers' words about a figure and not the figure.

Anything read between this commit and the commit of the counting rule will be
listed, with dates, in the counting rule itself. Corrections to this file are
made as dated additions below this line.

## Addition of 2026-12-03: the error model of the astrometric solution, and three curves read from two of its figures

The text above this line is as committed in d23997d (2026-12-02, 22:39 UTC).
This addition is committed together with the scripts it names, and the commit
carries its time. The closing lines above say that later reading will be listed
in the counting rule, and it will be. It is recorded here already because code
that is committed with this addition rests on it.

On 2026-12-03 the acceleration fit of Section 4.6 was written as code
([calcs/dr4_t0_accel.py](calcs/dr4_t0_accel.py), with the results of its checks
in [data/dr4_t0_accel.txt](data/dr4_t0_accel.txt)). The script computes no
detection efficiency and nothing on the companions of our model. For it, paper
aa62345 was read again at pages 3, 9, 13 to 15, 17, 19, 20, 23, 26, 27, 38, 44
and 45, and paper 216 at pages 4 and 9. Section 2 lists both as read in full.
The passages below were not reported above, except where an item says so. No
DR4 table has been queried, row counts included.

1. Who fitted the accelerations. "Unlike other NSS models, acceleration
   solutions were computed by the AGIS pipeline, using unbinned epoch
   astrometry. This process used the standard error model, weighting and
   outlier rejection techniques native to the AGIS single-star model (Bastian
   & et al. 2026, Sect. 4.1.6), and simultaneously fitted the pseudocolour
   (Bastian & et al. 2026, Sect. 4.1.7)." (216, p. 4) The two section numbers
   do not match the released documentation, where Section 4.1.6 is the model
   with acceleration and jerk, 4.1.7 the error model and 4.3.5 the
   pseudocolour. The paper on the astrometric solution calls the production a
   secondary solution, the kind of solution of item 3, "consisting of one
   execution of the source update block of AGIS, using the calibration,
   attitude and global parameters from the primary solution." (aa62345, p. 26)
   And: "There are ten adjusted parameters for all sources treated: the five
   standard astrometric parameters, the pseudocolour and the four acceleration
   and jerk parameters." (aa62345, p. 26) Open: on which residuals the excess
   noise and the weights of the ten-parameter fit were estimated. Our reading
   is that the fit followed the weights and the outlier rule of Section 4.6,
   applied to the residuals of the ten-parameter model. The other reading
   takes the procedure of item 3 word for word. Its first step is "a regular
   6p source update including the estimation of the source excess noise and
   downweighting factors" (aa62345, p. 15), and a ten-parameter fit that took
   both from such an update would give a star with a companion an excess
   noise that holds a part of the companion's signal. We found no passage
   that decides between the two. Item 3 of the addition of the same date to
   DR4-T0-READING.md gives the passages of the documentation that bear on
   it, what can and what cannot be said about the direction of the
   difference, and the search behind this statement
   ([calcs/dr4_t0_accel_sweep.py](calcs/dr4_t0_accel_sweep.py) with
   [data/dr4_t0_accel_sweep.txt](data/dr4_t0_accel_sweep.txt)): a keyword
   search in papers 216 and aa62345 and on fourteen pages of the
   documentation, whose scope that item states. The script
   of the fit follows our reading and has no option for the other yet. Of
   the differences from the real fit that the script's header
   lists, four concern this passage: it fits the means of the transits and
   not the single observations; by default it rejects no outliers (the
   outlier rule of the astrometric solution is one of its options); it puts
   no excess noise of a source into the weights of its fit (item 3 of the
   addition of the same date to DR4-T0-READING.md says what it does in its
   place); and it has one constant column in place of the pseudocolour term.
2. The error model. For the details the paper refers to an earlier one: "the
   error model used in the primary solution (Sect. 4.2) is essentially
   unchanged since the original formulation in Lindegren et al. (2012), to
   which we refer for details including the algorithms to detect outliers and
   estimate the excess noise." (aa62345, p. 13) That sentence is about the
   primary solution. The next one is about the secondary solutions, to which
   the ten-parameter fit belongs: "The error model for the secondary solutions
   (Sect. 4.3), in which the final astrometric parameters are estimated, has
   undergone a more important change described below (Sect. 3.6.2)."
   (aa62345, p. 13) Item 3 is that change. The variance of an observation in
   the solution has three parts: the centroiding uncertainty of the image
   parameter determination, which the paper calls essentially photon noise,
   the calibration excess noise and the source excess noise (aa62345, p. 13).
   The first two together are what the documentation calls the formal
   uncertainty of the observation (Doc 4.1.7). The source parameters and the
   excess noise of a source are adjusted so that the weighted sum of squared
   residuals and the excess noise are both as small as possible, with the sum
   not above the number of degrees of freedom, which the paper gives as the
   number of along-scan observations minus six (aa62345, p. 13).
3. The procedure for the secondary solutions. Section 4.6 quotes its
   threshold; the steps are: "1. Produce a regular 6p source update including
   the estimation of the source excess noise and downweighting factors as
   described in Lindegren et al. (2012), and as was done up to and including
   EDR3. To cope with this inherently non-linear optimisation problem, several
   iterations may be necessary. 2. After convergence, change each
   downweighting factor to 1 or 0 depending on whether the downweighting
   factor from Step 1 was ≥0.2 or < 0.2. 3. Produce a new source update
   without further changing the source excess noise or downweighting
   factors." (aa62345, p. 15) The paper describes the first step a second
   time in its section on the secondary solutions (Sect. 4.3), in a list
   of what was improved in the secondary solution of DR4: "In the first
   step, the source excess noise and the downweighting factors were
   determined exactly as in the primary solution, applying a continuous
   downweighting function to the individual observations (Eq. 66 in
   Lindegren et al. 2012)." (aa62345, p. 17) This second description does
   not name the number of parameters. The first item of the same list is
   the six-parameter update of all sources, and it ends: "in Gaia DR4
   there is only one type of AGIS secondary solution giving complete
   astrometry, namely the six-parameter solutions flagged
   astrometric_params = 95." (aa62345, p. 17) Page 26 calls the production
   of the ten-parameter solutions a secondary solution, points to that
   section (item 1), and sets it apart: "The major difference to the main
   secondary solution (Sect. 4.3) was the usage of the extended source
   model described in the previous subsection." (aa62345, p. 26) So we
   read the list of page 17 as a description of the main secondary
   solution, the six-parameter one. Whether the ten-parameter production
   estimated its
   excess noise and its weights in the same two steps with the extended
   model, or in another way, neither page says, and the page that
   describes that production (p. 26, item 1) holds none of the words
   excess, weight or outlier.
4. Lindegren et al. (2012) is not in the folder. It was read on 2026-12-03 in
   the HTML rendering of arXiv:1112.4139 at ar5iv.labs.arxiv.org. We kept no
   copy of the page, so what follows is our transcription. Its equation 66
   gives the downweighting factor w as a function of the normalised residual
   z:

   ```
   w = 1                                    for |z| <= 2
   w = 1 - 1.773735 t^2 + 1.141615 t^3      for 2 < |z| < 3, with t = |z| - 2
   w = exp(-|z|/3)                          for |z| >= 3
   ```

   Three checks of the transcription. The two constants are the ones that make
   the value and the slope of w continuous at |z| = 3 (the script asserts
   both). The factor falls to 0.2 at |z| = 3 ln 5 = 4.83, the number that the
   paper on the astrometric solution prints (Section 4.6). And that paper
   describes the function as one that "is equal to 1 for |r| ≤2 and
   exponentially decreasing for |r| > 3, with a smooth transition in between."
   (aa62345, p. 15)
5. The noise of one observation. Fig. A.1 of the paper is captioned
   "Precision of along-scan astrometric measurements as a function of
   magnitude. The solid (upper) curves are robust estimates (RSE14) of the
   standard deviations of the post-fit residuals in DR2, DR3, and DR4. The
   dashed (bottom) curve is the median formal precision from the image
   parameter determination in DR4." (aa62345, p. 38) The 14 after RSE is a
   footnote mark. The footnote (p. 23) defines the RSE as 0.390152 times the
   difference between the 90th and the 10th percentile, which for a normal
   distribution is the standard deviation. The text adds that the residuals
   are those of the primary solutions. The two DR4 curves were read from the
   drawing commands of the PDF file, which hold the curves as coordinates, by
   [calcs/dr4_papers_curves.py](calcs/dr4_papers_curves.py). The script
   places the axes by the frame of the figure and checks that the printed
   tick labels lie where the frame puts them, which they do within 0.038 mag
   and 1.0%. Its output is
   [data/dr4_papers_curves.txt](data/dr4_papers_curves.txt), with the curves in
   data/dr4_papers_curves.csv. Per CCD observation, in mas:

   ```
   G                              9       10      11      12      13      14      15      16      17      18
   scatter of residuals           0.1180  0.1155  0.1106  0.0880  0.1070  0.1545  0.2375  0.3808  0.6411  1.1540
   centroiding uncertainty alone  0.0590  0.0599  0.0612  0.0542  0.0806  0.1286  0.2074  0.3414  0.5815  1.0467
   ```

   The acceleration script takes the first row as the noise of one
   observation and has the second as an option. The second row is the
   uncertainty of the image parameter determination alone, which this
   addition calls the centroiding uncertainty. The figure's caption calls it
   the formal precision and its legend "DR4 : median formal uncertainty"
   (aa62345, p. 38), and the option dr4_formal of our script is named after
   it. It is not the formal uncertainty of the observation in the
   documentation's sense, which also holds the calibration excess noise
   (item 2). One column of the script's output supports taking the first row
   as the noise that the published uncertainties correspond to. It gives
   every star of our sample the noise of the first row at the magnitudes of
   Table 4.7 of the documentation, with the forecast scan counts of our own
   stars: 88.4 transits in the mean, against 79.0 to 85.3 in the table. The
   median parallax uncertainty of a five-parameter fit is then 0.96 to 1.01
   times the table's, for its columns from G = 9 to 12 up to G = 18.
   Multiplied by the square root of the ratio of the two transit counts,
   which is a rough correction for the smaller number of transits and not a
   fit, the ratios are 1.00 to 1.06. The support is clear at the bright end,
   where the second row is 0.52 of the first at G = 10, and weak at G = 17
   and 18, where it is 0.91 of the first. That column is printed for
   information. It is not one of the script's checks.
6. Fig. C.2 of the paper was read in the same way and is in the same files.
   It shows the function of magnitude by which the scaled goodness of fit of
   the single-star solution is divided before it enters the catalogue (the
   paper's equation C.10). The acceleration script does not use it. The
   function is the width of the lower side of the distribution of the scaled
   goodness of fit at each magnitude, and not a typical value of the goodness
   of fit: "The function z0(G) was numerically determined by fitting the
   negative flank of the rescaled distribution to the expected unit width
   normal distribution, as can be seen in Fig. C.1." (aa62345, p. 44) For the
   sources with G between 10 and 11 the same page puts the mode of the
   goodness of fit before any scaling near 3.5 and says that a cut at 3 would
   have rejected 76% of them.
7. Three more passages that the script rests on. The number of observations
   in a transit: the astrometric field has "62 AF CCDs in total, taking into
   account the missing AF9 device on row 4." (aa62345, p. 9) The field has
   seven rows of nine CCDs, and one CCD is missing in row 4: a transit gives
   nine observations, or eight in row 4. Errors that are common to several
   observations: "A major shortcoming of this simplistic error model is that
   it implicitly assumes uncorrelated errors. This is usually a good
   approximation for the IPD centroiding errors, which are dominated by
   photon noise, but not so good for the calibration errors and (especially)
   the errors related to the source." (aa62345, p. 14) The next sentence says
   that in the solution "the correlated excess noise is propagated to the
   formal uncertainties of the astrometric parameters in exactly the same way
   as the (uncorrelated) photon noise, which is one of the reasons why the
   astrometric uncertainties are generally underestimated." (aa62345, p. 14)
   The paper does not say that the correlated errors are common to the nine
   observations of a transit. That is a case which our script prints, and
   the step is ours. Just before the passage on the shortcoming, the same
   page explains how the two excess noises are told apart: that of a source
   must be the same for all its along-scan observations, "while the
   calibration excess noise εcal typically varies from one CCD observation
   to the next, as it is linked to the different calibration units."
   (aa62345, p. 14) That sentence is about the value given to an
   observation. What it means for the errors is our inference. The page
   also gives the size: "The
   calibration excess noise is generally between 50 and 100 μas for G = 6 to
   16 mag, somewhat higher before the 5th decontamination at OBMT ≃2400 rev
   (Table 2) and much higher for brighter and fainter sources, especially in
   some CCDs (Fig. 2)." (aa62345, p. 14) A limit on errors that all sources
   share at a given time comes from the appendix: "The normal points are
   weighted averages of the AL residuals in the AGIS 4.8 primary solution,
   calculated in time bins of 42 s using the same weights as in the solution
   (Eq. 62 in Lindegren et al. 2012). The mean number of residuals per
   (nonempty) bin is 2577, yielding a formal statistical uncertainty of
   about 3.2 μas per normal point." (aa62345, p. 38) And: "The overall
   dispersion of the normal points, as measured by the RSE, is 4.4 μas in
   the PFoV and 5.0 μas in the FFoV, to be compared with 14.9 μas and 16.6
   μas in the solution for DR3." (aa62345, p. 38) Item 12 of the addition to
   DR4-T0-READING.md sets these numbers beside the cases of the script. And
   the excess noise under another model: "Naturally, if an alternative
   source model (e.g. an orbital solution) is fitted to the data, the source
   excess noise term should be omitted or re-evaluated." (aa62345, p. 45)
8. The single-star solution of a binary. Section 5 above, under route 1,
   already quotes the first sentence of the passage quoted here, on the
   factor 3 and the factor of much more than 5; what is new is the
   comparison it rests on, the cause the paper names and the consequence it
   draws. Paper 216 compares the parallaxes
   and proper motions of the single-star solution with those of the orbital
   solutions, "using the NSS Orbital plus AstroSpectroSB1 solutions" (216,
   p. 9). It finds that
   the scatter of the differences, in units of their uncertainty, grows with
   brightness, with RUWE and with the semi-major axis, and reads this as an
   underestimate of the single-star uncertainties: "This represents a factor
   3 underestimation for bright stars and much larger than 5 on proper
   motions for long periods. This underestimation, which was already present
   in DR3 (El-Badry et al. 2021), originates from the weighting and excess
   noise being simultaneously determined in AGIS, as described in Fabricius
   (2026, Sect. 4.5)." (216, p. 9) The paper adds that its own assumptions
   make the real underestimate probably larger than its figures show, and
   it draws a consequence for both tables of binary solutions: the formal
   precision of the single-star parallaxes of such stars in
   all_source_astrometry "can’t be compared at face value to the NSS
   parallax uncertainty in nss_two_body_orbit / nss_acceleration_astro
   tables" (216, p. 9) without an account of the underestimate. This
   bears on two points of the addition to DR4-T0-READING.md: its item 7,
   where the single-star solution kept in all_source_astrometry is noted as
   a possible way around the failure of the match table, and its item 3,
   since the passage is about the weights and the excess noise of a
   single-star fit to a star that has a companion.
9. The time coverage behind astrometric_sigma5d_max. The paper defines two
   spans. Section 6.1 above quotes the first sentence, that the data for the
   astrometry cover 1927.8 days or 5.28 yr. The next one names them:
   "Throughout this paper, we use TDR4,span for the full DR4 collection time
   span and TDR4,astro for the shorter astrometric observation baseline."
   (aa62345, p. 3) Of the quantity for the position, of which
   astrometric_sigma5d_max is the five-dimensional equivalent, the paper
   says: "The latter is calculated as described in Sect. 4.3 of Lindegren et
   al. (2018), but with TDR4,astro for the time coverage of the data used in
   the DR4 astrometric solution." (aa62345, p. 19) So in the paper the time
   coverage that enters the quantity for the position is the shorter span,
   5.28 yr. That the same T stands inside the five-dimensional formula is
   our reading. The
   documentation has the same sentence with a number in that place, T =
   5.49076 yr (Doc 4.4.3), which is the full span of 2005.5 days, and it
   cites Lindegren et al. (2021) where the paper cites 2018. Neither of
   those two papers is in the folder. Item 6 of the addition to
   DR4-T0-READING.md carries this as an option for an emulated column.
10. The flag unreliable_astrometry in the paper. After the three conditions
    that set the flag: "Solutions with quality_flag > 0 (Table 9) are also
    considered unreliable, while accepted two-parameter solutions (Sect.
    4.4) are not flagged as unreliable. Solutions not originating in AGIS
    have this flag undefined (NULL)." (aa62345, p. 20) Seven pages on, in
    its notes on the quantities of its tables of statistics: "This flag is
    undefined for
    two-parameter solutions, and the fraction of sources for which it is set
    to true is therefore only given for the six-parameter solutions."
    (aa62345, p. 27) The two passages do not agree on the two-parameter
    solutions, and the documentation has each of them on a different page
    (Doc 4.4.3 and Doc 4.6.1). Item 8 of the addition to DR4-T0-READING.md
    sets them beside the data model. The solutions with quality_flag > 0
    the first passage calls unreliable, without naming the value of their
    flag: the criterion that stands before it (the paper's equation 45) is
    worded for accepted six-parameter solutions with quality_flag = 0. Doc
    4.4.3 and the data model leave the flag of these solutions empty. A
    rule that uses the flag has to say how an empty value counts.

Two statements above are amended by this addition. Section 9 says that we
worked from the extracted text, which holds no figures. Two figures of
aa62345 have now been read from the drawing commands of the PDF file: the DR4
curves of Fig. A.1 and the curve of Fig. C.2. For all other figures Section 9
stands. Section 2.3 lists what is not in the folder: Lindegren et al. (2012)
belongs on that list and was read as item 4 says.

Seven pages of the documentation were read on the same day for the same
purpose. They are reported in the addition of 2026-12-03 at the end of
DR4-T0-READING.md.

Corrections to this addition are made as further dated additions below it.

## Addition of 2026-12-03 (afternoon): the formula of astrometric_sigma5d_max at its source, and the interval of the EDR3 solution

The text above this line is as committed in cc1a617 (2026-12-03, 10:18 UTC).
This addition is committed together with the second version of the script of
the acceleration fit ([calcs/dr4_t0_accel.py](calcs/dr4_t0_accel.py), results
of its checks in [data/dr4_t0_accel.txt](data/dr4_t0_accel.txt)), whose
Sections 10 and 11 rest on it, and the commit carries its time. The script
still computes no detection efficiency and nothing on the companions of our
model.

Three older papers on the astrometric solution are not in the folder and
were read in part on 2026-12-03: Lindegren et al. (2018, arXiv:1804.09366),
on the solution of Gaia DR2; Lindegren et al. (2021, arXiv:2012.03380), on
that of EDR3; and Lindegren et al. (2012, arXiv:1112.4139), on the
astrometric core solution, to which the DR4 paper refers for the first step
of its procedure for the secondary solutions. All three were read in the
HTML renderings at ar5iv.labs.arxiv.org, not in the published PDFs. The
pages of the first two were saved on 2026-12-03 at 15:15 UTC, that of the
third at 18:04 UTC, and they are kept locally with the other downloads,
outside the repository:

```
ar5iv.labs.arxiv.org/html/1804.09366   646,616 bytes     sha256 a8b81957359df340add3eef22e93db997eeb9d60b5c63384b04fcdea142643f8
ar5iv.labs.arxiv.org/html/2012.03380   879,841 bytes     sha256 9a0ce2b10f82b5903a512bf1b9da7b6c433997e00a9752c3e45500b0569f219c
ar5iv.labs.arxiv.org/html/1112.4139    1,495,195 bytes   sha256 fb19d72dac2238e18936067a2a67e6725becdfb8eb4965b9a87eaf2b4126964a
```

A rendering is not the published text. It has no page numbers, so a
quotation below names the section, table or appendix in which the rendering
has it, and it carries every formula twice, so a quotation leaves its
formulas out, marked [...]. The quote check looks for such a quotation in
the whole rendering and does not check the section named. Read, of the 2018
paper: one sentence of Section 2.1, the paragraph of Section 4.3 on
astrometric_sigma5d_max, and the passage of Appendix B with its equations
B.1 and B.2. Of the 2021 paper: the passages of Section 2.2 on the time span
of the data, Table 1 with its notes, the passage of Section 4.4 before its
equation 21, one sentence of Section 5.3, and the headings of Sections 4.3
and 4.4; its whole text was searched for the words singular value. Of the
2012 paper: Section 5.1.2 with its equations 62 to 66, equation 61, which
closes the section before it, and the sentence with equation 27 in Section
3.6. Nothing else of the three papers was read. Paper aa62345 was read again
at pages 3, 4, 13, 15, 18, 19 and 35. No DR4 table has been queried, row
counts included.

1. The formula of astrometric_sigma5d_max. The paper on the DR2 solution
   defines the column: "astrometric_sigma5d_max is a five-dimensional
   equivalent to the semi-major axis of the position error ellipse and is
   useful for filtering out cases where one of the five parameters, or some
   linear combination of several parameters, is particularly bad. It is
   measured in mas and computed as the square root of the largest singular
   value of the scaled [...] covariance matrix of the astrometric
   parameters. The matrix is scaled so as to put the five parameters on a
   comparable scale, taking into account the maximum along-scan parallax
   factor for the parallax and the time coverage of the observations for
   the proper motion components." (lindegren2018, Section 4.3) The scaling
   matrix that follows is diagonal, with the elements 1, 1, sin 45 degrees,
   T/2 and T/2, the angle being the solar aspect angle of the nominal
   scanning law, and T is "the time coverage of the data used in the
   solution" (lindegren2018, Section 4.3), for which the paper prints
   1.75115 yr. The ellipse of the position is another quantity, given in an
   appendix: "The semi-major axes of the error ellipses in position and
   proper motion are not given in the Gaia Archive but can be calculated as"
   (lindegren2018, Appendix B) its equations B.1 and B.2. Equation B.1, for
   the position, is formed from the variances and the covariance of the two
   position components. It holds no time coverage.
2. The same two quantities in the paper on the EDR3 solution. Each has a
   sentence of its own. The quantity for the position "(not in the Gaia
   Archive) is the semi-major axis of the error ellipse in position at the
   reference epoch J2016.0 (Eq. B1 in Lindegren et al. 2018)."
   (lindegren2021, Section 4.4) The next sentence has astrometric_sigma5d_max
   as its subject, which it says "is the five-dimensional equivalent to
   [...], calculated as described in Sect. 4.3 of Lindegren et al. (2018) but
   with [...] yr for the time coverage of the data used in the solution and
   ignoring the pseudocolour for six-parameter solutions." (lindegren2021,
   Section 4.4) The first formula left out is the symbol of the quantity for
   the position, the second is T = 2.76383.
3. A correction of item 9 of the addition above. Item 9 quoted the sentence
   of the DR4 paper that begins with the words The latter (aa62345, p. 19)
   and read it as a statement about the quantity for the position. It
   concluded that in the paper the shorter span enters the quantity for the
   position, and called it our reading that the same T stands inside the
   five-dimensional formula. We withdraw both sentences. The passage opens
   on the page before: "The decision whether a converged secondary solution
   is accepted as a six-parameter solution depends on two quantities: Nvpu
   and σ5d, max." (aa62345, p. 18) The next sentence but one defines the two
   in that order, the second as the five-dimensional equivalent of the
   quantity for the position, and the sentence with T follows. Of the two
   quantities that the passage sets out to define, the latter is
   astrometric_sigma5d_max. By grammar alone the words could also point to
   the quantity named last before them, the one for the position, which is
   how item 9 took them. Items 1 and 2 decide against that: the calculation
   that the sentence cites, Section 4.3 of the paper of 2018, is that of the
   five-dimensional quantity; the quantity for the position is calculated in
   Appendix B, without a time coverage; and the paper on the EDR3 solution
   puts the clause with T into the sentence on astrometric_sigma5d_max. The
   DR4 paper follows that passage closely (its Section 4.4 has the same
   heading), without the sentence on the quantity for the position and with
   the clause on T as a sentence of its own. The fourth support is a
   computation: with T = 2.76383 yr inside the five-dimensional formula the
   script reproduces the published EDR3 column of the 28,142 stars of our
   sample to 6.7e-7 in the median (check 11a; item 3 of the addition of the
   same afternoon to DR4-T0-READING.md). So the shorter span of the DR4
   paper, its 5.28 yr, and the 5.49076 yr of the documentation (Doc 4.4.3)
   are both stated of astrometric_sigma5d_max itself. Which of the two the
   catalogue used stays open and stays an option of the script.

   The sentence after it we read as the script now computes it: "Note that
   the calculation of σ5d, max ignores the uncertainty of the pseudocolour."
   (aa62345, p. 19) For a six-parameter solution the script takes the
   covariance of the five astrometric parameters and leaves out the row and
   the column of the pseudocolour. On the 1,575 stars of the sample with a
   six-parameter solution in EDR3 that reproduces the published column to
   6.5e-6 in the median (the same check).
4. Which paper the documentation cites. Doc 4.4.3 cites Section 4.3 of
   Lindegren et al. (2021) for the calculation, where the DR4 paper cites
   Section 4.3 of the paper of 2018. In the rendering of the 2021 paper,
   Section 4.3 is the section on the secondary solutions, and a search of
   the whole text for the words singular value, tolerant of line breaks,
   finds nothing. Its Section 4.4 points to Section 4.3 of the paper of
   2018 (item 2), where the formula stands (item 1). We read the
   documentation's citation as that section; this is our inference.
5. What T was in the two earlier releases. "The astrometric solution used
   data in the interval OBMT 1192.13–3750.56 rev, with major gaps at OBMT
   1316.49–1389.11 rev and 2324.90–2401.56 rev due to mirror decontamination
   events and the subsequent recovery of thermal equilibrium."
   (lindegren2018, Section 2.1) And for EDR3: "The astrometric solution used
   data in the interval OBMT 1192.13–5230.09 rev (J2014.64032–J2017.40415),
   with major gaps as listed in Table 1." (lindegren2021, Section 2.2) OBMT
   counts revolutions of six hours, and the DR4 paper converts them to years
   with 1461 revolutions a year (its equation 1; aa62345, p. 4). The two
   intervals over 1461 are 1.75115 yr and 2.76383 yr, the two printed values
   of T in all five decimals (the script prints the division). For DR4: "The
   astrometric solution used data in the interval OBMT 1389.11–9100.29 rev
   (J2014.78–2020.05), with major gaps as listed in Table 2." (aa62345,
   p. 4) Over 1461 that is 5.27802 yr, the paper's 5.28 yr. The number of
   the documentation, 5.49076 yr, is 8022.0 revolutions, the whole data
   collection: "It is based on 5.49 yr of data collection, of which 5.28 yr
   are used in the astrometric solution, compared with 2.76 yr for Gaia
   DR3." (aa62345, p. 35) The page of the documentation states its number
   for the time coverage of the data used in the astrometric solution of DR4
   (item 3 of the addition of the same afternoon to DR4-T0-READING.md quotes
   the words). By the sentence just quoted those data are the shorter span,
   so on that page the wording and the number disagree. The DR4 paper itself
   puts its symbol for the shorter span into the calculation (the sentence
   of item 3 on p. 19; the symbol is introduced on p. 3, directly after the
   sentence that gives the data for the astrometry as 1927.8 days or 5.28
   yr). So the paper states the shorter span for this T, in years to two
   decimals and in days to one. The value 5.27802 yr is ours, formed by the
   rule of the two earlier releases, and that the number of the page is the
   wrong one of the two is our inference: neither source says so. Item 3 of
   the addition to DR4-T0-READING.md says how the table could decide it
   after the counting rule is public.
6. The data of the EDR3 solution. "The data for the astrometry therefore
   start on 22 August 2014 (21:00 UTC) and cover 1009 days or 2.76 yr, with
   some interruptions mentioned below." (lindegren2021, Section 2.2) The
   sentence before it says that the solution, like that of DR2, did not use
   the observations of the first month of the operational phase, in which
   the scanning law of the ecliptic poles was followed. Further on in the
   section: "The nominal observations start at OBMT 1078.38 rev."
   (lindegren2021, Section 2.2) The sentence with the interval of the
   solution follows it directly (item 5). So the solution of EDR3 begins at
   revolution 1192.13, not with the nominal observations at revolution
   1078.38. The interruptions are Table 1 of the paper, 25 rows, with
   the note: "The table lists gaps longer than 1 revolution (0.25 day) and
   some other events of relevance for the calibration model."
   (lindegren2021, Table 1) Two of the rows are refocus events shorter than
   one revolution. The script takes all 25 rows as gaps when it forecasts
   the scans of EDR3's own interval, which the note does not say of every
   row. Item 5 of the addition to DR4-T0-READING.md uses this forecast: the
   two EDR3 forecasts of the scan forecast (calcs/dr4_t0_scans.py) had
   another window and the gap list of DR4.
7. Transits that the EDR3 solution did not use. One sentence that we met
   while reading: "Transits with odd windows were not used in the
   astrometric solution for EDR3." (lindegren2021, Section 5.3) The paper
   gives no share there, and we computed none. It is one known reason why a
   solution uses fewer transits than the scanning law brings. We did not
   look for others, and we do not say that it explains the 2.9% to 5.3% of
   item 5 of the addition to DR4-T0-READING.md.
8. The excess noise of the first step, kept through the third. Item 3 of
   the addition above quotes the three steps of the procedure for the
   secondary solutions. After them the paper says of the residuals of the
   third step: "Similarly, they will in general not be fully consistent with
   the source excess noise computed in Step 1." (aa62345, p. 15) And: "The
   slight inconsistency described above prevents the exact re-creation of
   the DR4 AGIS solutions from the DR4 epoch astrometry data (Sect. 5),
   unless the source excess noise from AGIS (available as
   agis_source_excess_noise in the epoch astrometry tables) is used."
   (aa62345, p. 15) So within the procedure the excess noise of a source is
   the value of the first step, and the catalogue's value differs from one
   recomputed on the final residuals. The second version of the script has
   the other reading of item 1 of the addition above as an option
   (exnoise='six'): the excess noise and the rejected transits come from a
   fit of the five astrometric parameters and the constant column, and the
   ten-parameter fit is the third step. Its check 10e tests that the value
   of the first step is the one kept. That sentence of item 1 which says
   that the script has no option for the other reading is thereby out of
   date. The passage does not say which reading is DR4's for the
   ten-parameter fit. It speaks of each source in the secondary solutions
   of DR4 and makes its first step a six-parameter update; it does not say
   whether the ten-parameter production kept that step (item 3 of the
   addition of the morning above, and item 3 of the addition of the morning
   to DR4-T0-READING.md). The epoch astrometry tables are DR4 tables and
   have not been queried.
9. The first step at its source. For the six-parameter update of the first
   step, with its excess noise and its downweighting factors, the DR4 paper
   refers to Lindegren et al. (2012) (item 3 of the addition of the morning
   quotes the step). Its own Section 3.6 gives the quantity Q that a source
   update minimises (its equation 41, p. 13) as a sum over all along-scan
   observations of the source, each term with the downweighting factor of
   its observation, and says that the update adjusts the parameters and the
   excess noise "subject to the constraint that Q does not exceed the number
   of degrees of freedom, i.e. number of AL observations minus 6."
   (aa62345, p. 13) The sentence does not say whether outliers leave that
   count. The paper of 2012 does. Under the assumption that the excess
   noise is right and the outliers are removed, its Q of a source "should
   follow the chi-square distribution with [...] degrees of freedom."
   (lindegren2012, Section 5.1.2) The formula left out is the number of
   observations of the source, less the number of outliers, less 5, the
   last being "the number of astrometric parameters estimated."
   (lindegren2012, Section 5.1.2) The number of outliers "is estimated by
   counting the number of observations with" (lindegren2012, Section 5.1.2)
   a downweighting factor below 0.2, and: "This limit was empirically found
   to give a reasonable estimate of the actual number of outliers in a
   variety of simulated cases." (lindegren2012, Section 5.1.2) The excess
   noise is zero if Q without it does not exceed those degrees of freedom,
   and otherwise the value at which Q equals them (equation 64 of the paper
   of 2012). Q itself is the sum over the observations of the squared
   residuals times their statistical weights, and the weight of an
   observation carries its downweighting factor (equation 27 of the paper
   of 2012, in its own Section 3.6; for one source, its equations 61 and
   62).

   What this settles for the script. An observation with a factor below
   0.2 still adds its weighted squared residual to Q and is no longer
   counted in the degrees of freedom, so the excess noise that brings Q
   down to them carries a share of the outlier itself. The outlier
   emulation of the script (outlier='agis') does the same, and under
   exnoise='six' that excess noise is the one kept (item 8). A fresh reader
   of the second run had pointed to this and asked whether it was intended;
   by the paper of 2012 it is the recipe. Whether the ten-parameter production
   of DR4 followed it is the open question of item 8, not a new one.

   Where the emulation differs from the paper of 2012. It works on the means
   of the transits, where the solution works on CCD observations (item 1 of
   the addition of the morning). It starts all factors from 1; the paper:
   "It is not possible to start by assuming [...] for all the observations,
   since we must take into account that some small fraction of the data
   could be utterly wrong." (lindegren2012, Section 5.1.2) The paper starts
   from a robust scale of the first residuals, which "is calculated as half
   the intersextile range of the elements in" (lindegren2012, Section 5.1.2)
   the vector of those residuals. And the emulation repeats the estimate
   until the factors stand still (the function stops the run if they do not
   within 200 passes), where the paper says: "Typically, four such
   iterations are found to be sufficient." (lindegren2012, Section 5.1.2)
   None of the three is an option of the script. The six parameters where
   the paper of 2012 has five, and the count of the DR4 paper that names no
   outliers, are differences between the two papers, not of the emulation.

   Item 4 of the addition of the morning says that we kept no copy of the
   page of the paper of 2012. A copy is kept now (the third line of the
   list at the head of this addition). The transcription of equation 66 in
   that item was compared with it by eye: the constants agree, and the
   rendering writes the middle branch for 2 ≤ |z| < 3 where the
   transcription has 2 < |z| < 3, which is the same function, since the
   polynomial is 1 at |z| = 2.

These statements above are amended by this addition. Item 9 of the addition
of the morning is corrected by item 3: its reading of the words The latter,
and with it the sentence that leads into its quotation, which names the
quantity for the position as the subject of the quoted sentence. The same
item says that neither of the two papers it names is in the folder; that
still holds, and both have now been read in part, in renderings. Item 1 of
the addition of the morning says that the script has no option for the
other reading; it has one now (item 8). Item 4 says that we kept no copy of
the page of the paper of 2012; a copy is kept now (item 9). Section 2.3
lists what is not in the folder: Lindegren et al. (2018) and Lindegren et
al. (2021) belong on that list, beside the paper of 2012, which the
addition of the morning had put there.

The options and the checks of the second version of the script, and a page
of the data model of Gaia DR3 read for them, are reported in the addition of
the same afternoon at the end of DR4-T0-READING.md.

Corrections to this addition are made as further dated additions below it.
