# Gaia DR4: what the release documentation says about stellar companions

Reading record for the Test 0 counting rule. Written on 2026-12-02, the day of the
Gaia DR4 release. It reports what we read. It is not the counting rule and it
decides nothing: where it names a choice, the choice is left to the rule.

## 1. What this file is

This project measures the relative velocities of wide binary stars in Gaia EDR3 and
asks whether they exceed the Newtonian expectation at low accelerations
([Paper 1](papers/paper1_wide_binaries.md)). The main known source of a false
excess is a close companion that Gaia did not separate from its host star: the
companion makes the host wobble, and the wobble adds to the measured relative
velocity of the wide pair.

Test 0 of the project's DR4 plan ([DR4.md](DR4.md), cited below as "Plan") asks
what fraction of the stars of our sample have such a companion according to Gaia
DR4. The plan is cited as committed in 84f9de6 on 2026-12-02 at 09:12 UTC, before
the release:
https://github.com/TheCake/thermal-horizon-rar/blob/84f9de691cc9f8e06cb6f8fc89802ee261c62807/DR4.md

That commit added the plan's Section 9A, which fixes in advance how the project's
stated probability that the anomaly is real (35% before the release) changes with
each outcome of each test, and three short annotations dated 2026-12-02 that
point to it (in Plan 4.5, 8.2 and 9). It removed nothing. The rest of the plan
carries the date 2026-08-12 and was public before that commit, with the same two
thresholds for Test 0 (0.20 and 0.26). One annotation in Plan 5.4 is dated
2026-10-30; it was committed locally on that date and became public in the same
push as Section 9A. A copy of the August text, archived at 08:45:20 UTC the same
morning, is at
https://web.archive.org/web/20261202084520/https://raw.githubusercontent.com/TheCake/thermal-horizon-rar/main/DR4.md

Plan 9A.3 requires a separate text, the counting rule: "The counting rule is
written from the DR4 documentation and is committed and pushed before this program
queries any DR4 table, row counts included (the archive's table and column
descriptions count as documentation). It lists every published DR4 companion
statistic its authors had read when it was written". And: "It is due by
2026-12-31. Without it Test 0 is POWER-FAIL, and a missed date is reported as a
failure of this plan."

This file is the record of that reading.

State on 2026-12-02, at the commit of this file:

- We have queried no DR4 table, row counts and table metadata included
  (Section 2.4). Every DR4 number below is catalogue-wide and is printed in the
  release documentation or on ESA's Gaia pages.
- We have no DR4 value for any of the 28,142 stars of the sample.
- We have not read the DR4 papers on non-single stars (Section 10). Plan 4.6 asks
  us to "read the DR4 known-issues page and the NSS validation papers on day one,
  before any cross-match". The known-issues page was read on day one. The papers
  could not be obtained on day one, so this step is late. The order is kept: no
  cross-match before they are read.

How this file cites.

- "Section N" is a section of this file. Inside a quotation, section and table
  numbers are the source's own.
- "Plan N" is a section of DR4.md as committed in 84f9de6.
- "Doc N" is a section, table or equation of the Gaia DR4 documentation, release
  1.0 (its pages carry the stamp "Generated on Mon Nov 30 11:10:53 2026").
- "Paper 1, Section N" is a section of
  [papers/paper1_wide_binaries.md](papers/paper1_wide_binaries.md), draft 0.20.
- A sentence or paragraph that starts with "Our note:" is our inference or our
  arithmetic, not a statement of the source.
- Words in double quotes are copied from the source named next to them (the
  five labels of this list excepted). Typographic characters of the sources
  (curved quotation marks, special spaces inside numbers, dashes in ranges,
  mathematical symbols) are written in plain ASCII, and the plan's bold type is
  dropped. Where a source prints a formula, we give it in words outside the
  quotation marks.

Terms used below.

- The sample: the 14,071 wide pairs (28,142 stars) of Paper 1, selected from EDR3
  and fixed before the release. Its identifier list is
  [data/dr4_t0_ids.csv](data/dr4_t0_ids.csv), committed in 3722fd1 (sha256
  1d06e423bdb6e121e442bb53fd36d18db19c8cb8f5579b71bbdce46a9af97ac5).
- Companion: a further body bound to one of the two stars of a wide pair, much
  closer to it than the other star of the pair.
- Wobble: the velocity that a companion's orbit adds to the measured proper motion
  of its host. Paper 1's model draws companions and adds this velocity.
- Host rate: the fraction of stars that have at least one companion. This is the
  quantity Plan 4.5 names.
- The model's axis: the companion fraction that Paper 1's model takes as a
  parameter (Paper 1, Section 6.3, evaluated at 0.10, 0.20 and 0.35). It is not
  the same number as the host rate. Plan 9A.3: "a host rate of 0.29 to 0.32
  corresponds to 0.10 to 0.15 on the model's axis under the measured mass-ratio
  law".
- The two thresholds: 0.20 and 0.26, the values Plan 4.5 compares the rate with.
  The plan calls them "bars".
- The named outcomes of Test 0. The plan calls them "letters". LOW: the rate lies
  below 0.20. HIGH: above 0.26. UNRESOLVED-CARRIED: neither, so no decision (the
  word has nothing to do with angular resolution). POWER-FAIL: the test could not
  be read. Section 12.1 quotes the exact conditions.
- The two readings. Plan 9A.3 quotes the rate both as a host rate and on the
  model's axis and gives LOW or HIGH only if both agree. Plan 4.5, written in
  August, names the host rate alone ("the August wording"). The plan promises to
  report both readings (Section 12.1).
- The window: the range of companion mass ratios and periods that carries the
  wobble. Plan 4.4 and 4.5: "the wobble-relevant (q, P) window".
- Detection efficiency: the probability that DR4 lists a companion of given
  properties, around a given star, as a companion. It is unrelated to the column
  `efficiency` of the DR4 non-single-star tables, which the data model describes
  as "the level of correlation between the parameters of a model".
- Eligibility: whether a star was in the input list of a search and had enough
  observations for a model to be attempted.
- Image-quality filters: the criteria of a search on how point-like the image of
  a source is (the columns whose names begin with ipd_, and the counts of
  observations with multiple or blended peaks).
- Transit: one passage of a source across Gaia's focal plane, the unit of
  observation.
- Visibility period: "a group of observations separated from other groups by a
  gap of at least 4 days" (data model, gaia_source).
- F2, goodness of fit: the fit statistic of a solution (column gof). The data
  model defines it as "the 'gaussianized chi-square' (Wilson and Hilferty
  (1931)'s cube root transformation), which for good fits should approximately
  follow a normal distribution with zero mean value and unit standard
  deviation". For nss_resolved_pair the documentation says this does not hold
  (Section 3.5).
- a0: the semi-major axis of the orbit of the photocentre, the centre of light of
  an unresolved pair (Section 3.3).
- astrometric_params = 95: a bit code for the astrometric parameters published
  for a source. 95 means position, parallax, proper motion and pseudo-colour.
- SA_ASTRO_3PSI and SA_PHOTO_2PSI: the significances of terms that depend on the
  scan angle, added to the single-star astrometric model and to the G flux. The
  documentation uses them "to test whether the solution may be spurious".
- RUWE: the goodness-of-fit number of the single-star astrometric solution, about
  1 for a good fit.
- AGIS: the astrometric global iterative solution, the main astrometric
  processing behind the positions, parallaxes and proper motions of gaia_source.
- GRVS: the magnitude in the band of Gaia's radial-velocity spectrometer.
- BIC: the Bayesian information criterion used to choose between models.

## 2. Sources, times and access

### 2.1 What was read and how

The pages were downloaded as static web pages, saved, converted to text and read
from the saved copies. The copies are not in this repository because they are
ESA's and other parties' pages. The file
[data/dr4_t0_reading_manifest.txt](data/dr4_t0_reading_manifest.txt), written by
[calcs/dr4_t0_reading_manifest.py](calcs/dr4_t0_reading_manifest.py), lists every
page with its download time, size, sha256 and the address requested: 126 pages, 8
downloaded before 11:00:00 UTC on 2026-12-02 and 118 after. 101 of the 118 are
pages of the DR4 documentation.

All times are UTC on 2026-12-02 unless a date is given. Central European Time is
UTC + 1.

| Downloaded | Pages | What |
|---|---|---|
| 10:39:26 to 10:55:55 | 8 | Before the release. 10:39:26, ESA's DR4 content summary (134,645 bytes). 10:39:27, ESA's list of DR4 papers. 10:40:06, ESA's feature story on binary stars. 10:40:06, the journal page of the DR4 paper collection (refused; a 769-byte script page). 10:40:34, the landing page of the file-sharing folder that holds the papers (no paper obtained). 10:46:07, one arXiv title search (four results, none on non-single stars). 10:50:04, the draft data model published in June 2026 (a zip file). 10:55:55, the content summary again (its visible text differs from the first copy by one inserted word, "GaiaXPy") |
| 11:00:28 to 11:01:15 | 60 | Documentation: the index; Chapter 11 (non-single stars), Sections 11.1 to 11.4 and 11.8; parts of Chapters 18 (consolidation, known issues), 19 (validation), 21 (match to DR3) and 22 (statistics) |
| 11:06:07 to 11:06:19 | 30 | Documentation: data model (table and column descriptions) of the non-single-star tables, gaia_source, the all-source tables, dr3_neighbourhood and some performance-verification tables |
| 11:06:50 to 11:07:19 | 10 | ESA pages after the release: known issues, content summary, papers list, the release overview page, tools pages, the feature story again, and a page titled "BINARYS" in which a keyword search found no companion statistics. One address of this batch (ending in dr4-special-issue) redirected to the journal's site and was refused there (769 bytes) |
| 11:12:44 to 11:12:46 | 4 | arXiv title searches for four DR4 papers: no result |
| 11:13:21 to 11:13:24 | 8 | Documentation: acceleration solutions in AGIS (Doc 4.4.9 and two related pages), field statistics of the non-single-star tables (Doc 22.1.5) and of the source-environment table (Doc 22.1.6), two validation pages on the source environment, the introduction to the masses section |
| 11:19:23 to 11:19:24 | 3 | Documentation: Chapter 7 (source environment analysis: its index page and its only section, the summary) and the data model of gaia_source_environment |
| 11:20:43 to 11:20:44 | 3 | README files of the GaiaUnlimited and nsstools-dr4 code repositories (the first nsstools address returned a not-found page; the second is the README) |

The manifest gives no address for the file-sharing folder. Its address is a
personal sharing link on ESA's file-sharing service, linked from ESA's list of
DR4 papers.

What counts as read. For the list that Plan 9A.3 asks for, every page in the
manifest is treated as read in full, whether or not this file reports on it.
Section 10 names the downloaded pages that are not summarised here.

### 2.2 Readings before the release, by date

Three earlier readings of ESA's pre-release material are on our record.

- 2026-08-12. The plan's own Section 2 ("External facts, verified against ESA
  (2026-08-12)") cites ESA's DR4 content page for the time span of the data, for
  the size of gaia_source ("2,000,033,276 rows, 586 GB") and for the names of the
  non-single-star tables ("10 tables"). That section says that source counts per
  product were not yet on the page.
- 2026-10-30. We read the draft data model that ESA published in June 2026. It
  prints a row count for every table. Our working notes of that day record four
  of them, rounded: nss_resolved_pair 22.8 million, nss_two_body_orbit 5.9
  million, nss_acceleration_astro 3.4 million, nss_multiplicity 229 million. The
  notes are a local draft that was never published; it is the draft Plan 9A
  mentions ("a draft of 2026-10-30 proposed raising the upper bar from 0.26 to
  0.30; that change is not adopted"). We treat every row count of the draft data
  model as read on that date.
- 2026-12-02, 10:39 to 10:56. The eight pages of the first row of the table in
  Section 2.1. The feature story and the content summary carry catalogue totals
  (Section 9).

So the table names were known to us when the two thresholds were written in
August, and the table sizes were known when Section 9A was written. Section 9
lists the statistics by date.

### 2.3 Timeline

| Time (UTC) | Event |
|---|---|
| 2026-08-12 | The plan with the two thresholds; ESA's content page read (Section 2.2) |
| 2026-10-30 | The June draft data model read, with its row counts (Section 2.2) |
| 2026-12-02, 08:45:20 | Internet Archive copy of the plan as it stood before Section 9A |
| 09:12:02 | Commit 84f9de6 (10:12:02 CET): the plan with its Section 9A. Public by 09:12:41 (Internet Archive snapshot 20261202091241); Software Heritage visit at 09:12:44 |
| 10:19:59 | Zenodo record of the plan created (DOI 10.5281/zenodo.24745744) |
| 10:39:26 to 10:55:55 | The eight pre-release pages of Section 2.1 |
| 10:45:53 | Commit 3722fd1: the sample's identifier list and the model's companion window |
| 10:55:39 | Commit 0711d4e: the model's companions as astrometric signals; pushed at 10:55:42 |
| 11:00 | Release (announced for 12:00 CET). Our first download of a documentation page is stamped 11:00:28 |
| 11:00:28 to 11:20:44 | The 118 pages downloaded after the release |
| 12:42 | One request to GitHub's public event list for our own repository (it returned nothing); not in the manifest |
| 11:20:44 to the commit of this file | Reading, this summary, and checks of its numbers and quotations against the saved pages |

Two commits of scripts (3722fd1 and 0711d4e) were made before the release and
after ESA's content summary (10:39:26, with the row counts of the DR4 tables) and
feature story (10:40:06) had been downloaded; the June draft data model was
downloaded again (10:50:04) between the two. They use EDR3 and the model only. Section 11 groups the model's companions by two boundaries chosen
then: 5.5 years, the time span of the DR4 data, which ESA had published long
before; and 0.2 arcsec, Gaia's approximate angular resolution. These are bins for
description. They are not thresholds of the counting rule, and they use no DR4
catalogue number.

Outside timestamps exist for commit 84f9de6 only (the two archives and the Zenodo
record). The times of the two script commits are the times git and our logs
record; GitHub's public event list for the repository returned nothing when we
asked for it at 12:42.

### 2.4 What was not accessed

- We made no request to the archive's query services: no TAP query, synchronous
  or asynchronous; no request for table metadata (TAP_SCHEMA or the table list);
  no use of the archive's web query interface; no login.
- The documentation is served from the archive's host, gea.esac.esa.int, under
  /archive/documentation/GDR4/. Before the release, five rounds of requests went
  to that host (08:02:30, 10:22:53, 10:35:05, 10:39:17 and 10:59:26), to the
  archive's start page and to the documentation address, to see whether the
  release was online. Where a size was logged (the last three rounds), every
  address returned the same 1,563,023-byte response, the archive's start page.
  Those responses were not kept and are not in the manifest. After the release,
  the logged requests to that host are documentation pages only.
- ESA's known-issues page redirected to a login page before the release. We did
  not log in.
- The file-sharing folder that holds the DR4 papers: its landing page was
  downloaded. One further request to the folder's service was refused by the
  permission settings of our own tools before it was sent. It was not repeated
  and not worked around. We obtained no DR4 paper by any route.
- The scripts of Section 11 read EDR3 files and the model. They contain no
  network request.
- The manifest lists the pages kept, not every request. The requests named in
  this section that returned no page are recorded only in our logs.

These statements rest on our own logs of the day's commands and web requests (21
log files, about 2,000 commands). A reader outside cannot verify our logs. What
can be verified from outside is the order of the public commits. For what
follows, the plan commits us: "From here on, the archive job identifiers and
creation times of this program's DR4 queries are published with each result"
(Plan 9A).

## 3. How DR4 searched for companions

### 3.1 The routes

| Route | Where described | Where published | Read by us |
|---|---|---|---|
| 1. Unresolved astrometric binaries: orbit and acceleration fits to the motion of one image | Doc 11.2 | nss_two_body_orbit, nss_acceleration_astro, nss_vim_fl | yes |
| 2. Alternative astrometric orbit search | Doc 11.3 | nss_two_body_orbit, nss_multiple_orbits | yes |
| 3. Resolved pairs: two Gaia sources closer than 4 arcsec, fitted together | Doc 11.4 | nss_resolved_pair, optical_pair, nss_multiplicity | yes |
| 4. Source environment analysis: a search for further sources in the image around each source | Doc Chapter 7, Doc 18.3 | gaia_source_environment, all_source_flags.sea_env_flag | yes, but the documentation has a summary only; the detail is in papers we have not read |
| 5. Spectroscopic and eclipsing binaries | Doc 11.5 to 11.7 | nss_two_body_orbit, nss_non_linear_spectro, nss_multiple_orbits; also rvs_two_body_orbit (Section 5) | no: these sections were not downloaded |
| 6. Combinations of the above | Doc 11.8 | nss_two_body_orbit | yes |

Route 1 is fed by an acceleration fit that AGIS ran on all sources (Doc 4.4.9,
Section 3.6 below). The overview of Chapter 11 states: "purity has been preferred
over completeness" (Doc 11.1.1).

### 3.2 Route 1: which stars were searched (Doc 11.2.2)

For DR3 the input list was reduced "mostly by selecting sources with a poor
single-star astrometric fit (RUWE >1.4)". For DR4 "this criterion was dropped in
favour of a physically grounded selection function that accounts for the
degradation of astrometric sensitivity with distance and photometric precision".
Here "selection function" means the definition of the input list: "the input list
was constructed by combining three complementary components: (a) a
distance-limited sample, (b) a magnitude-limited sample, and (c) a complementary
sample capturing high-value targets falling outside these primary boundaries."

The input list has 118,530,288 unique sources and is the union of:

- a distance-limited list (56,235,757 sources): parallax plus twice its error
  above 2 mas, parallax above three times its error, more than 12 visibility
  periods used, astrometric_params = 95;
- a magnitude-limited list (63,483,560 sources, 58,403,893 of them not in the
  first list): G below 16.5, F2 above 0, parallax above 0.1 mas, more than 12
  visibility periods used, astrometric_params = 95;
- 14,253,041 sources with a significant acceleration in AGIS (Section 3.6);
- 539,348 sources with an acceleration found by the resolved-pair processing;
- 1,733,501 sources of a "special list" (RUWE above 1.15, G between 16.5 and 19,
  parallax plus twice its error below 2 mas, ipd_gof_harmonic_amplitude below
  0.2, ipd_frac_multi_peak at most 1);
- 40,692 candidate hosts of a black-hole companion from Mueller-Horn et al.
  (2025).

The documentation starts from "an initial baseline of d<200 pc and G<18". It says
that the distance limit was extended to 500 pc, that tightening the magnitude
limit to 16.5 cut the magnitude-limited list by a factor of about four "at the
cost of losing only 7 % of the fainter binaries", and that adding the
acceleration list reduced "the net loss of genuine binaries from 7 % down to just
2.4 %".

Our note: these percentages compare the input list with a wider list. They are
not detection efficiencies.

Our note: every star of the sample has an EDR3 parallax above 5 mas with a
parallax over error above 20 (the cuts of
[calcs/dr4_t0_sample.py](calcs/dr4_t0_sample.py)), so the sample meets the
parallax conditions of the distance-limited list. Whether each star has more than
12 visibility periods and astrometric_params = 95 in DR4 is a DR4 fact that we
have not looked up in DR4.

### 3.3 Route 1: models and criteria (Doc 11.2.1, 11.2.3 to 11.2.5)

The order of the processing (Doc 11.2.3): "The processing starts with binned
epoch astrometry"; "Then, independently, all the following models are computed";
"Finally, valid solutions are sorted by increasing BIC, and the solution with the
lowest BIC is passed to the combination module (Section 11.8). If the combination
module does not produce a satisfactory solution, or if no combination with
spectroscopic solutions was attempted (such as for VIM models), a final
post-processing filtering is applied to the solution to check if it could be
published."

Criteria common to all models: `efficiency` above 0; parallax error below 0.5 mas
for G below 18; SA_ASTRO_3PSI below 5.2 or goodness of fit below 3;
ipd_gof_harmonic_amplitude below 2; SA_PHOTO_2PSI below 10; SA_ASTRO_3PSI below
10; ipd_frac_multi_peak below 10; fewer than 6 matched observations with multiple
peaks and fewer than 6 with blended peaks. Acceleration models need more than 11
transits; orbital models need more than 13 transits and at least 13 visibility
periods.

| Solution type | Table | Validity and publication criteria |
|---|---|---|
| Orbital (significance of the photocentre semi-major axis above 5) | nss_two_body_orbit | Valid: parallax over error above max(5, 500/P^(2/3)); goodness of fit below 25; P above 10; at least 20 degrees of freedom. For P below 1 yr also: ipd_gof_harmonic_amplitude below 0.5, SA_PHOTO_2PSI below 5, SA_ASTRO_3PSI below 5, no observation with multiple or blended peaks, ipd_frac_multi_peak equal to 0. Published, if not combined with another solution: parallax over error above max(7, 700/P^(2/3)); at least 25 degrees of freedom; at least 25 visibility periods available; eccentricity error at most 0.5 (eccentricity at most 0.2 where its error is undefined); inclination error at most pi/2.5 |
| OrbitalPoorlyConstrained (significance below 5) | nss_two_body_orbit | Valid: as for Orbital. Published, if not combined with another solution: parallax over error above max(15, 1500/P^(2/3)); at least 25 degrees of freedom; at least 25 visibility periods available; eccentricity error at most 0.5; eccentricity at most 0.95 (at most 0.2 where its error is undefined); inclination error at most pi; goodness of fit below 6; P at least 365.25; significance at least 1; a0/(parallax error x sqrt(degrees of freedom)) above 2 |
| JerkColour: ten parameters (position, parallax, proper motion, pseudo-colour, two of acceleration, two of jerk) | nss_acceleration_astro | Goodness of fit below 25; parallax over error above 20; significance above 5; at least 20 degrees of freedom |

Our note: the criteria print the period P without a unit, except in the condition
for periods below one year, which is printed with "yr". We read the unitless P as
days: limits of 10 and of 365.25 make sense only in days, and Doc 11.2.5 says
that no orbit was computed below 10 days. With P in days, 700/P^(2/3) is 151 at
10 days, 32.5 at 100 days and 7 at 1,000 days, so a published orbit of 10 days
needs a parallax over error above 151.

The documentation calls the OrbitalPoorlyConstrained solutions "'bonus'
solutions" and advises "that a significant portion of them may simply be noise
only".

The amplitude of an unresolved orbit (Doc 11.2.1, Equation 11.3): "For
non-variable components, the photocentre describes an elliptical orbit around the
barycentre with a semi-major axis a0 given by:" a0 = (M2/(M1+M2) - F2/(F1+F2))
(a1+a2), "where M1, F1 and a1 are the mass, the flux and the semi-major axis of
the orbit of the brightest component, while M2, F2 and a2 refer to the faintest
component." (In this formula F1 and F2 are fluxes, not the goodness of fit F2 of
Section 1.)

Our note: this is the factor |q/(1+q) - l/(1+l)| of our companion model, with q
the mass ratio and l the flux ratio. The formula describes one blended image. Our
model applies it at every separation, also where Gaia separates the two stars
(Section 11).

Quality statements of Doc 11.2.5: the fit quality depends on magnitude,
"degrading for bright stars, specifically in the 11.5 <~ G <~ 13 range where the
saturation starts and calibrations are more complicated"; "At longer periods, a
positive detection bias of larger eccentricities appears"; below about 200 days
the quality cuts "appear as a frequency comb filter on the period histogram";
separately, in the comparison of orbital and AGIS parallaxes, "a 'frequency comb'
at lower periods suggests that some spurious (scan angle related) solutions may
still be present"; "it was found with Gaia DR3 that edge-on orbits have the
lowest detection probability".

One naming point matters for any query. Chapter 11, the known-issues page and
the nsstools README call the ten-parameter solution type "JerkColour". The column
description of nss_acceleration_astro.solution_type in the data model lists it as
"Jerk".

### 3.4 Route 2: the alternative orbit search (Doc 11.3)

A second, independent orbit search ran on 5,798,902 sources. Its input list is
the union of: "sources within 200 pc at" three sigma "(no G mag limit), with
parallax_over_error >3, 6-parameter solutions available and
visibility_periods_used >14"; sources processed for Gaia DR3; and "a list of
confirmed exoplanet host stars as of September 2025". Doc 11.3 gives the aim of
this search as "small-amplitude or low signal-to-noise ratio (SNR) orbits, such
as the ones corresponding to planetary-mass or brown-dwarf companions as well as
near-equal mass binaries".

Our note: the page does not spell out what 200 pc at three sigma means. We read
it as a parallax compatible with 5 mas or more within three times its error.
Every star of the sample has an EDR3 parallax above 5 mas. Whether each one has
the required solution and more than 14 visibility periods in DR4 has not been
looked up.

"To increase efficiency, not all models are evaluated for every source": the
single-source model is fitted first, a periodogram is computed, and orbit models
are fitted only where it passes a false-alarm test. Then (Doc 11.3.5): "To remove
many suspected spurious solutions, i.e., solutions where the algorithm did not
detect orbital motion of astrophysical origin but rather noise patterns that
resemble orbital motion, these solutions were down-selected with the following
sequential filters. All numerical thresholds and details are given in Sahlmann et
al. (2026):". The five filters: parallax significance above 2; semi-major-axis
significance above 0.5; removal of "solutions for which the best-fit orbital
period is not robust against the inclusion of scan-angle related signals";
astrometric mass function below 0.5 solar masses; a positive BIC difference.

Published (Doc Table 11.7): OrbitalAlternative, 132,616 in nss_two_body_orbit and
3,243 in its supplementary table; in nss_multiple_orbits,
OrbitalAlternativeAcceleration 8,680, OrbitalAlternativeJerk 4,073 and
OrbitalAlternativeMultiple 1,065, with 732, 384 and 37 in the supplementary
table. These solutions were "intentionally excluded from combinations" (Doc
11.8.2). The data model has three tables of validation criteria for this route
(nss_orbital_alternative_validation_criteria_k1_a0, _k1_a23 and _k2_a0), which we
downloaded and have not summarised.

Our note: Doc 11.3.5 calls the filtered quantity the semi-major axis
significance, and the data model of nss_two_body_orbit defines the column
significance for astrometric binaries as "the semi-major axis divided by its
uncertainty". A threshold of 0.5 on that quantity admits orbits whose size is
barely constrained, so the share of false solutions is a question for this
route. The pages we read do not give that share.

### 3.5 Route 3: resolved pairs and optical pairs (Doc 11.4)

Pairs of Gaia sources closer than 4 arcsec, with the fainter one at G of 20 or
brighter and both parallaxes above 0.1 mas, were fitted together: 170,697,312
input pairs (170,697,315 in Doc 11.4.5.2.1), 22,829,105 published after
post-processing. A source can belong to several pairs, and "the consistency
between the different astrometric solutions for a given source involved in
different pairs must be performed by the user on a case-by-case basis". The
published separations run from 0.160 to 4.1 arcsec (Section 7).

On the assignment of image peaks to the two sources of a pair (Doc 11.4.3.1.2): "No
attempt has been made in the resolved-pair processing of Gaia DR4 to check and
correct the existing match, even though it is clear that some mismatches do
exist". And: "Often the companion has far fewer transits kept than the primary
star, as shown in Figure 11.16. This is especially the case for separations in
the range 500-700 mas, because the peaks are then often blended. For pairs wider
than 2 arcsec, the asymmetry in the number of secondary versus primary transits
has disappeared."

Solution types in nss_resolved_pair:

- ResolvedPairFixed, ResolvedPairLinear, ResolvedPairAcceleration and
  ResolvedPairJerk describe the relative motion of the visible pair itself.
- DiverseAcceleration and DiverseJerk mark pairs in which at least one component
  shows an acceleration or a jerk that does not come from the visible pair. The
  documentation reads them as candidate triples and quadruples.
- Chance alignments are in a separate table, optical_pair (OpticalPair and
  OpticalPairAcceleration).

How a type is chosen (Doc 11.4.3.4). First, the acceleration or jerk vector has
to be significant. "The second criterion is a parallax significance test" (a
parallax over error of at least 20) "applied only for acceleration or jerk
solutions: this is another empirical filter performed in the AGIS processing of
acceleration solutions (Section 4.1.6) that is adopted here for consistency. The
third criterion applies to the optical and optical with acceleration models and
is a test of whether the parallaxes for the two components are significantly
different:" the difference of the two parallaxes has to be at least three times
the root sum of squares of their errors (Doc Equation 11.36). "Among the
solutions that satisfy these criteria, the solution with the lowest BIC is
shortlisted along with those that have" a BIC within 10 of it, and of those the
one with the fewest parameters is selected. For the Diverse types the
post-processing asks for F2 at most 10 and, for at least one component, an
acceleration significance of at least 3 (for DiverseJerk, an acceleration or jerk
significance of at least 3), an acceleration over parallax of at most 10 au/yr^2
and at least 20 transits.

Doc 11.4.3.3 says that for resolved pairs the distribution of
gof_with_astrometric_jitter "may be far from a Gaussian with zero mean and unit
standard deviation", "having a maximum around z=4", and that for stars with G of
about 11.5 it "is over-estimated by a factor of" about 3.5. Our note: the limit
of F2 at most 10 is therefore stricter near G of 11.5; 26.6% of the stars of the
sample have G between 11 and 13 (Section 11).

Which component carries the signal is given by the boolean array physical_flags
(slots ACC1 and ACC2, and JRK1 and JRK2 for DiverseJerk: the significance of the
primary's or the secondary's acceleration or jerk exceeds 3). The column `flags`
carries nothing for this table: the data model says "For resolved pair models, no
specific flag applies", and the printed field statistics give a minimum and a
maximum of 0. In optical_pair, acceleration_flag marks an acceleration in "the
brightest source of the pair" (bit 1) or in "the faintest source of the pair"
(bit 2).

Our note: the printed field statistics of acceleration_flag give values from 0 to
2 with a mean of 0.0934. If the two bits had the values 1 and 2, a pair with both
set would have the value 3. Either no optical pair has both, or the column is
coded differently from its description. This can be settled only on the table.

Quality statements of Doc 11.4:

- "the AC and JK solutions with physical separations beyond 100 au are likely
  spurious since they correspond to unphysically large masses"; they are "most
  likely DA and DJ solutions misclassified as AC or JK" (AC and JK are
  ResolvedPairAcceleration and ResolvedPairJerk; DA and DJ are the Diverse
  types).
- The test on the angles of the acceleration vectors (Doc Equation 11.39), which
  separates ResolvedPairAcceleration and ResolvedPairJerk from the Diverse
  types, "was set up to minimise the rejection of true resolved-pair
  acceleration or jerk solutions" and "as a consequence, includes a large
  fraction of false positives". Our reading: the false positives are pairs
  published as ResolvedPairAcceleration or ResolvedPairJerk whose acceleration
  comes from an unseen companion.
- Before post-processing the documentation had "the concern that
  ResolvedPairLinear solutions may be severely contaminated by optical pairs".
  It says these are "adequately filtered out by the post-processing criterion",
  and that this criterion "may unduly reject a few LN solutions with one (or
  both) component(s) being an unresolved astrometric binary" (LN is
  ResolvedPairLinear). Our note: a pair of the sample with an inner companion
  can therefore be missing from nss_resolved_pair because of the companion.
- "The strong peak at small separations seen among OA pairs is suspicious" (OA is
  OpticalPairAcceleration).
- Acceleration-type solutions that were not kept because the parallax over error
  was below 20 "represent only about 3 %" of the peak of ResolvedPairFixed pairs
  below 500 mas; the other 97% are read as genuine common-proper-motion pairs
  "with physical separations peaking at 350 au".
- The input astrometry "has undergone a correction for perspective acceleration
  (when the radial velocity is available)". "When the input data for only one of
  the two stars is corrected for perspective acceleration, it can happen that a
  spurious acceleration is detected for the other component of the pair. This is
  more likely to occur for the secondary star in a pair, since it is the fainter
  component and thus is likely to lack RV data." The boolean columns
  perspective_accel_in_primary and perspective_accel_in_secondary say which
  input was corrected.
- For a DiverseAcceleration solution, Doc Equation 11.50 gives the scale
  acceleration/parallax = 8 pi Mb (Ma+Mb)^(-2/3) P^(-4/3), which "yields" about
  0.6, 1.4 or 1.8 au/yr^2 for a period of 12 yr, a host of one solar mass and a
  companion of 1, 5 or 10 solar masses.

Our note on the size of the perspective acceleration. It is 2.05e-6 times the
proper motion (arcsec/yr) times the parallax (arcsec) times the radial velocity
(km/s), in arcsec/yr^2: 1.3 mas/yr^2 for Barnard's star. For a typical star of
the sample (60 mas/yr, 9.5 mas, 30 km/s) it is about 3.5e-5 mas/yr^2, some
thousand times below the mean error of the primary's acceleration printed for
nss_resolved_pair (0.041 mas/yr^2 in RA, 0.037 in Dec; Doc 22.1.5), and some five
hundred times below the mean error of the acceleration solutions of route 1
(Section 7). Over the sample, with the EDR3 proper motions and parallaxes
(data/dr4_t0_sample.txt), the largest value at 30 km/s is 0.020 mas/yr^2, for
one star at 7.2 pc that moves 2.3 arcsec/yr, and four stars exceed 0.01
mas/yr^2; at 100 km/s the largest is 0.066 mas/yr^2. We therefore do not expect
the one-sided correction to be a leading source of false accelerations in this
sample; it remains on the list of Section 12.2.

Doc 11.4.5.2.2 points to further indicators of a close neighbour in other tables
(its Table 11.12) and adds: "It may also be useful to query the
sea_num_components field in all_source_astrometry table to get information on
possible further very close companions." The validation of this route is referred
to Dsilva et al. (2026) and Gaia Collaboration et al. (2026a).

### 3.6 Accelerations in AGIS, the input to route 1 (Doc 4.4.9)

For DR4, AGIS fitted a ten-parameter model, with acceleration and jerk, to all
sources with enough observations, without pre-selection: 2.793 billion sources
treated, 1.716 billion valid ten-parameter solutions, over a time range of 5.5
years. 14,253,041 of them were passed on to the non-single-star processing:
parallax above 0.5 mas, G below 18, parallax over error above 20, an acceleration
or jerk above three times its error, more than 11 visibility periods used, and
"Maximum semi-axis of the 9-dimensional error ellipsoid <100 mas: This criterion
eliminates a variety of peculiar cases." (Doc 11.2.2 and the data model name the
column for that semi-axis: astrometric_sigma5d_max.) On the parallax criterion
the section says: "This at first sight perhaps surprising criterion was found
experimentally, but it can also be motivated theoretically. It is highly
effective in eliminating spuriously large accelerations and jerks. The resulting
delivery of 14.23 million sources contains only about 0.4 percent (roughly 60
000) cases" with suspiciously large values, which it puts above 1.1 au/yr^2.

The section states that such a catalogue "cannot possibly aim at completeness
(this statement equally holds for acceleration and orbital solutions)": the
signal "can become arbitrarily small", and even nearby massive systems "will
display zero astrometric binarity signals if the mass-to-light ratio of the
partners is equal, e.g. in twin main-sequence binaries and in some pairs of a
White Dwarf and a main-sequence star".

### 3.7 Route 4: the source environment analysis (Doc 7.1, 18.3, 22.1.6)

A separate pipeline (SEAPipe) reconstructs a two-dimensional image around each
source from its transits and searches it for further sources, bound or not. Its
217,242,690 detections are published in gaia_source_environment, keyed to the
analysed source by parent_source_id, with distance_to_parent_source, a G
magnitude and, where fitted, a parallax and a proper motion.
all_source_flags.sea_env_flag summarises the result per source (0 single point
source, 1 multiple sources, 2 extended, 3 extended with additional sources).

What a row is (Doc 18.3.2.1): "In each case, the SEAPipe source is either
considered a match to its parent source (i.e. the source around which the
environment analysis is performed), or not. The former are also called 'primary'
SEAPipe components, and the latter 'secondary' SEAPipe components."

The detections were matched to the nominal source list (Doc Table 18.10):
103,365,757 primaries and 89,088,603 secondaries are matched, 19,862,769 are
unmatched, and 4,925,561 are duplicates. The four numbers add up to the row
count. The text says: "The cross-match radius used for this process is 120 mas.
It results in about 11 % of the SEAPipe sources being considered unmatched to any
nominal XM source (Table 18.10)." Unmatched detections were added to gaia_source,
with 1,708 exceptions. The astrometric errors of the secondary components "were
not computed accurately". The field `matched` has a bug: it reports 32,753,330
unmatched detections where the true number is 24,788,330.

Our note: primaries are 47.6% of the rows, so nearly half of
gaia_source_environment is the analysed source itself, and most of the other rows
are sources that Gaia already lists. A row of this table is therefore not by
itself a companion. The unmatched detections alone are 9.1% of the rows; with the
duplicates they are 24,788,330, or 11.4%, which fits the "about 11 %" of the text
and the true number in the description of the bug.

The pages we read give no separation or contrast limits for this route and refer
to Harrison et al. (2026b). The printed statistics of distance_to_parent_source
(Doc 22.1.6) are a minimum of 2.08e-05 mas, a mean of 436 mas, a standard
deviation of 2.85e+04 mas and a maximum of 4.18e+08 mas. Our note: the maximum is
116 degrees, so the column holds some values that are not the separation of a
neighbour. Chapter 7 of the documentation consists of a single summary section
(Doc 7.1); it refers to Harrison (2011), Harrison et al. (2023) and Harrison et
al. (2026b), which we have not read.

### 3.8 Route 5: spectroscopic and eclipsing binaries

Doc 11.5 to 11.7 were not downloaded. What we know of this route comes from Doc
Table 11.1 (types, tables and counts, Section 8), from the known-issues page
(Section 5) and from ESA's feature story: "Nearly complete down to magnitude GRVS
~ 12, Gaia DR4 provides around 700,000 spectroscopic binary orbits or
radial-velocity trends".

Our note: the feature story speaks of "composite solutions that disentangle
orbital motion from intrinsic stellar pulsations in Cepheid and Mira variables".
We take the types whose names begin with Pulsation to be those. Table 11.1
settles part of the question whether such a type marks a companion: its caption
says "The last solution types concern indirect products which are not binaries
(variable stars or optical doubles)", it gives Pulsation, PulsationScanAngleK1
and PulsationScanAngleK12 the binary type "(variability)", and it lists
PulsationSB1 and PulsationTrendSB1 as "spectroscopic". The details are in Doc
11.5, which we did not download.

### 3.9 Route 6: combination of solutions (Doc 11.8)

Astrometric and spectroscopic orbits were combined, and eclipsing and
spectroscopic ones. "Acceleration solutions have not been used" in combinations,
and "it happened that acceleration solutions have been adopted while orbital
solutions could have been also acceptable". A source can have several rows in the
non-single-star tables: "multiple NSS solutions for a given source do not imply
that the source pertains to a ternary or higher-order system".

### 3.10 Supplementary tables (Doc 11.1.3, 11.4.3.2, 11.8.6, 19.7)

Five tables carry the suffix `_supp`: nss_two_body_orbit_supp,
nss_acceleration_astro_supp, nss_multiple_orbits_supp, nss_resolved_pair_supp and
nss_masses_supp. They come from a second processing run that repaired a filter
error of the first one. Doc 11.1.3.1: "This effectively caused the sources
brighter than G ~6 to be filtered out, and some additional observations to be
accepted in the 'faint-star' gate 0 (roughly starting around G ~12). Though for
the vast majority of sources the latter added none, or perhaps one or two
additional observations (mainly constrained to the G 11-13 range), it did pass
significantly more observations for a small fraction of sources, causing their
solutions to alter significantly."

The supplementary tables hold "additional sources, or updated information for
sources already included in the main tables" (Doc 19.7), and "Astrometric results
in these supplementary tables supersede those in the main tables" (Doc 11.1.3).
They are therefore not only a bright-star appendix:

- nss_resolved_pair_supp holds 5,666 solutions "for pairs with a primary
  component in the magnitude range 10 <= G <=13 that changed with respect to the
  main table" (known-issues page). It does not contain the bright pairs that the
  first run lost. Those are listed in an appendix of Dsilva et al. (2026).
- nss_two_body_orbit_supp (Doc 11.8.6): "A supplementary processing run was
  carried out to address the flag filtering issue, resulting in 8 804 new
  AstroSpectroSBx combinations found in Gaia DR4 nss_two_body_orbit_supp table.
  Of these, 467 correspond to sources that had previously been modelled as Jerk
  Colour, and one as VIMF; in these cases, the combination had not been
  attempted. A total of 5 206 cases originate from Orbital and
  OrbitalPoorlyConstrained solutions, but with a different set of model
  parameters compared to the original processing. The remaining solutions
  correspond to objects that are either entirely new detections (e.g., bright
  sources), or were previously associated with low-quality
  OrbitalPoorlyConstrained solutions that have now improved in quality."

ESA's content summary nevertheless describes the supplementary tables as "Bright
source solutions of astrometric NSS pipelines".

The bright limit is given three ways. Sources "brighter than G ~6" were filtered
out (Doc 11.1.3.1). Solutions were missing for binaries with G below 5.5 (Doc
11.1.3.4, 11.4.3.2 and 11.8.6; the last says "most sources brighter than G=5.5
are generally missing from all binary models that involve astrometric
information", an issue "partially mitigated" by the second run). The resolved
pairs that stayed lost are those with a primary brighter than G of 7: 273 pairs
in Doc 11.4.3.2, 274 on the known-issues page. Our note: about 0.2% of the stars
of the sample are brighter than G of 6 (Section 11).

### 3.11 Pre-processing (Doc 11.1.3)

- Observations from the first months, before 29 November 2014, are not used.
- Blended transits are rejected and transits with multiple peaks are flagged.
- The uncertainties of "about 2.5 %" of the astrometric binaries were enlarged,
  "with a 1.15 median correction factor".
- Perspective acceleration (Doc 11.1.3.3) is computed from the radial velocity
  "measured by the RVS spectroscopic processing pipeline" and the parallax. "This
  correction has been made for all stars with" a parallax above 5 mas, "since the
  effects of perspective acceleration are negligible beyond 200 pc." Our note:
  only a star with a measured radial velocity can be corrected (Section 3.5).
- A solution is computed only "when the number of visibility periods (VP) is
  higher than the number of model parameters".

## 4. Matching our EDR3 stars to DR4 (Doc Chapter 21; table dr3_neighbourhood)

Source identifiers are not stable between releases: "the same physical object
might have a different source_id in each release", and "having the same numerical
identifier in both catalogues does also not necessarily mean they refer to the
same astronomical object" (Doc 21.1). The data model of dr3_neighbourhood (Doc
25.7.1): "It provides proximity (separation corrected by proper motion) and
photometric (G magnitude difference) similarity proxies. Within the neighbourhood
of a given DR4 source there may be none, one or several possible counterparts in
E/DR3 indicated by rows in this table. Most sources associated with the same
object can be identified by sharing the same source_id in both releases. However,
different identifiers are assigned in other scenarios." The same page notes that
the table "is the subject of one or more known issues in Gaia DR4".

The table (2,448,832,159 rows) lists, for each DR4 source, the DR3 sources within
2 arcsec after the DR4 position has been moved back by 1.5 years of proper
motion. It gives angular_distance in mas, magnitude_difference (DR4 minus DR3), a
boolean proper_motion_propagation and a boolean probable_match. Doc 21.2: "Column
probable_match identifies source pairs that are probably related. This criterion
is based on proximity (separation below 60 mas) and similar G-band photometry:" a
magnitude difference between -0.25 and 0.35. The table gives no unique best
neighbour.

What the documentation says about its reliability:

- "The selected thresholds are arbitrary and conservative, but they should not be
  trusted blindly (see, e.g., Section 21.3). On the astrometric side, non-linear
  movements beyond proper motion such as acceleration, jerk, orbital motion, or
  radial proper motion are not considered. In very few cases, this might result
  in incorrect values of probable_match for non-single stars. On the photometric
  side, variability or epoch photometry ad-hoc treatment have not been
  considered." (Doc 21.2)
- "the number of spurious counterparts surpasses genuine matches at angular
  distances around 120 mas", and "around 1 % of sources have close counterparts
  (below 60 mas) with a different G magnitude" (Doc 21.3).
- 1,789,319,199 DR3 sources (98.76%) have a probable match; 33,639 have two, and
  61 have three or four (Doc 21.3).

How the DR4 positions were moved (Doc 21.4; the first sub-query of the query that
reproduces the table, without its limit to 100,000 sources; line breaks ours):

```
select source_id,
  ra + 1. / 3600.e3 * to_double(coalesce(pmra, 0)) * -1.5 / cos(radians(dec)) as ra,
  dec + 1. / 3600.e3 * to_double(coalesce(pmdec, 0)) * -1.5 as dec,
  to_boolean(if_then_else(pmra > -1.e9, 1, 0)) as proper_motion_propagation,
  phot_g_mean_mag
from gaiadr4.gaia_source as dr4
```

The proper motion is taken from gaia_source, and a source without one is not
moved: "DR4 proper motions are used to correct DR4 positions when available"
(data model, angular_distance). Section 5 reports that about 3.5 million sources
whose astrometry comes from a non-single-star solution have no proper motion in
gaia_source (the documentation says about 3 million; its three counts add up to
3,536,522). ESA's known-issues entry on those sources adds: "This error also had
a colateral effect in the construction of table 'dr3_neighbourhood', which
provide source matches between Gaia DR3 and Gaia DR4. In the case where the
missing proper motion was high, the epoch propagation could not be done properly,
leading to apparently unmatched sources. We estimate that this affects less than
20 sources."

Our note: this could matter for Test 0 more than the entry suggests. A star that is
not moved appears 1.5 years of proper motion away from its DR3 position. Above
1,333 mas/yr that is more than 2 arcsec and the star has no row at all, which we
take to be the "less than 20 sources" of the entry. Above 40 mas/yr it is more
than 60 mas: the row exists, but probable_match is false. In the sample, 19,388
of the 28,142 stars (68.9%) have an EDR3 proper motion above 40 mas/yr, and 20
are above 1,333 mas/yr (data/dr4_t0_sample.txt). So if DR4 adopted a JerkColour,
OrbitalPoorlyConstrained or AstroSpectroSB2 solution for one of our stars, and
the table was built by the published query, then, if such stars have the proper
motions of the sample at large, in about two cases out of three that star has no
probable match. The stars affected are the ones DR4 found to have a companion. A
rule that treated a star without a probable match as a star without a
counterpart would move detected companions into the group that Plan 9A.3 counts
both ways (quoted below). We have not looked at the table; the column
proper_motion_propagation will show the affected rows.

Further notes of ours on the match:

- The data model writes "E/DR3" throughout ("Source identifier in Gaia E/DR3"),
  which treats EDR3 and DR3 as one identifier list (that the two share their
  identifiers is our earlier knowledge, not something the pages read today
  state).
- Stars with companions are the ones for which non-linear motion and a changed
  magnitude are most likely, so match failures will not be random with respect
  to what Test 0 counts.
- 268 pairs of the sample are closer than 2 arcsec. For those, the other star of
  the pair lies inside the 2 arcsec radius, so each star should have at least
  two rows.
- A star that EDR3 lists as one source and DR4 splits into two has two DR4
  neighbours, each fainter than the EDR3 source. Both can fail the magnitude
  condition. This case, too, is a companion.

Plan 9A.3 already fixes what happens to a star without a clean match: "A star of
the frozen sample with no DR4 counterpart, or with more than one, is counted once
as a companion host and once as a non-host. A letter fires only if it is the same
both ways (rule 7)." The plan does not define "counterpart" (a probable match
only, or any neighbour within some distance). The counting rule has to define it,
and the number of stars counted both ways has to be reported with the result.

## 5. Flags and known issues that touch the count

ESA's known-issues page had 35 entries when we read it, all dated 2 December
2026. Seven concern non-single stars: "non_single_star flag is missing certain
binary solution types"; "Spurious sources in rvs_two_body_orbit"; "Empty fields
in nss_* tables"; "Missing NSS bright sources solutions published in NSS
supplementary tables"; "Missing NSS epoch flags for some resolved binary
solutions"; and two entries on EclipsingSpectroSB1 and EclipsingSpectroSB2
solutions (excluded sources; swapped components). An eighth, filed under
astrometry, concerns the same sources: "Missing proper motion and parallax for
nearly 3 million binary sources in table gaia_source".

Five further entries concern the source environment table and close pairs of
sources: 942 spurious sources in gaia_source_environment, "found less than 75 mas
away from another source from that table"; 21,584 sources of that table with a
parallax or a proper-motion component set to zero; "Underestimated astrometric
errors for secondary sources"; the flag `matched` "erroneously set to false for
7,965,000 sources"; and 118,920 pairs of sources in gaia_source "separated by
less than 120 mas", 87,970 of them pairs of unmatched detections of the
source-environment and crowded-field analyses. Our note: such a duplicate can
give a star of the sample two DR4 neighbours within 60 mas, a case that Plan 9A.3
counts both ways (Section 4).

- gaia_source has no non-single-star column. gaia_source.astrometry_origin names
  the table that supplied the adopted astrometry. gaia_source.ruwe is null for
  sources whose astrometry comes from nss_two_body_orbit, nss_vim_fl,
  nss_multiple_orbits, gaia_source_environment or crowded_field_source, "and for
  non-Jerk solutions stemming from table nss_acceleration_astro" (data model).
  The page does not say that it is null for the JerkColour sources.
- all_source_flags.non_single_star has bits for astrometric, spectroscopic,
  eclipsing and resolved solutions. The known-issues page says a bit is not set
  for EclipsingSpectroSB1 (5,749), EclipsingSpectroSB2 (429),
  PulsationScanAngleK1 (60) and PulsationScanAngleK12 (4); that "around 619
  sources" with an OrbitalAlternativeMultiple solution lack the bit; and that the
  sources of the supplementary tables "are not covered by the counts in the flag
  non_single_star".
- nss_epoch_flags does not contain the observations used for the supplementary
  tables, and has no entries for the DiverseAcceleration and DiverseJerk
  solutions.
- Missing astrometry (Doc 18.4.2): "Owing to a bug in the final table, about 3
  million sources having their astrometry selected from the non-single-star
  pipeline appear in gaia_source with neither parallax nor proper motion. This
  affects all 2 995 624 sources with JerkColour solutions, as well as the 539 790
  sources with OrbitalPoorlyConstrained solutions and the 1 108 sources with
  AstroSpectroSB2 solutions. These parameters can be found in the respective
  nss_acceleration_astro and nss_two_body_orbit tables. Consequently, the value
  taken by the astrometric_params field is representative of the expected number
  of resolved parameters rather than those effectively tabulated in gaia_source."
  This affects the match to DR3 (Section 4) and any later use of DR4 kinematics.
- Our note on the 2,995,624. Doc Table 18.15 counts the sources of gaia_source by
  the origin of their astrometry and gives 2,995,624 for nss_acceleration_astro.
  Table 11.1 has 3,365,820 JerkColour solutions (Section 8). So the smaller
  number is the JerkColour solutions that were adopted as the astrometry of
  gaia_source, 89% of all; for OrbitalPoorlyConstrained the share is 539,790 of
  551,418, or 98%. The same page states: "In total, there are 77 533 931
  astrometric solutions from AGIS that have been superseded by those from another
  processing module."
- rvs_two_body_orbit ("Spurious sources in rvs_two_body_orbit"): some of its
  solutions "were derived using preliminary astrometric orbits that were later
  revised or not retained in the final Gaia Data Release 4 Non-Single Star (NSS)
  catalogue", and "such entries may be unreliable". Of the 638,966 published
  rows, the entry sets aside 51,717 and 59,646 in two groups, which leaves
  527,603.
- Empty fields ("Empty fields in nss_* tables"): in nss_resolved_pair,
  astrometric_n_obs_al_secondary and astrometric_n_good_obs_al_secondary are
  always 0; in nss_two_body_orbit, ref_flux_g, g_rank and rp_rank are always
  null.
- nss_multiplicity is a linking table built from the initial list of pairs
  within 4 arcsec, before post-processing. It is not a per-source count of
  companions.
- Doc 19.7.1: 294 of the 16,681 sources of nss_multiple_orbits "have correlation
  coefficients that are widely outside the valid range of [-1,1]".

Our note: for a count, companions have to be taken from the non-single-star
tables themselves, main and supplementary. The flag can serve as a cross-check
only.

## 6. What DR4 says about completeness

In the pages we examined we found no detection efficiency and no completeness for
the published non-single-star solutions. The documentation does use the words
"selection function", for two other things: the definition of the input list of
route 1 (Section 3.2), and the selection of the catalogue as a whole (Doc 19.20,
which covers the scan law, the on-board detection and data gaps). Neither is the
probability that a companion of given properties is listed.

Where we looked:

- Chapter 11, Sections 11.1 to 11.4 and 11.8. Not downloaded: Doc 11.5 to 11.7
  (spectroscopic and eclipsing) and Doc 11.9.2 to 11.9.4 (masses).
- The parts of the validation chapter that we downloaded: the pages on
  gaia_source, on the non-single-star tables, on the match to DR3 and on the
  source environment, and Doc 19.20 on the selection function.
- The field statistics (Doc 22.1.5, 22.1.6).
- The data model. The only table named after a selection function,
  gbms_selection_function (Doc 25.11.8), belongs to a performance-verification
  product, not to the non-single-star tables. The column `efficiency` is a
  measure of parameter correlation (Section 1).
- ESA's tools pages and the README files of the GaiaUnlimited selection-function
  toolkit and of nsstools-dr4.

The statements the documentation does make on the subject:

- "purity has been preferred over completeness" (Doc 11.1.1), and the catalogue
  "cannot possibly aim at completeness" (Doc 4.4.9).
- The input list of route 1 loses 7% of the fainter binaries relative to a wider
  list, 2.4% after the acceleration list is added (Doc 11.2.2).
- Edge-on orbits "have the lowest detection probability"; larger eccentricities
  are favoured at long periods; a comb of rejected periods below about 200 days
  (Doc 11.2.5).
- Equal mass-to-light ratios give no astrometric signal (Doc 4.4.9). Route 2 is
  aimed at small signals, near-equal pairs among them (Section 3.4); the pages
  give no detection probability for it.
- About 3% of the close ResolvedPairFixed peak are acceleration-type solutions
  that were not kept (Doc 11.4).
- Spectroscopic data "Nearly complete down to magnitude GRVS ~ 12" (ESA's
  feature story).

Chapter 11 refers to Arenou (2026) for astrometric binaries, Dsilva et al. (2026)
for resolved pairs and Sahlmann et al. (2026) for the alternative orbits. We do
not know whether those papers quantify completeness (Section 10).

## 7. Catalogue field statistics (Doc 22.1.5; gaia_source_environment: Doc 22.1.6)

The documentation prints, for every column of these tables, the number of rows
and the minimum, mean and maximum. The values below are copied from those pages.
They are statistics over whole tables; nothing was queried.

| Table | Rows | Fields read |
|---|---|---|
| nss_acceleration_astro | 3,365,947 | acceleration error in RA: minimum 0.002, mean 0.0179, maximum 0.447 mas/yr^2; in Dec: minimum 0.00298, mean 0.0164, maximum 0.429; jerk error in RA: mean 0.0406 mas/yr^3; significance: minimum 5, mean 17.3, maximum 1,750; goodness of fit -12 to 25, mean 3.88; parallax 0.16 to 768 mas, mean 1.43; the table's own column `ruwe`: mean 1.04, maximum 16; visibility periods used: mean 40.6, maximum 60 |
| nss_acceleration_astro_supp | 6,888 | significance mean 39; goodness of fit mean 12.3 |
| nss_two_body_orbit | 5,901,111 | period 0.125 to 68,300 d, mean 953; astrometric semi-major axis 0.0106 to 624 mas, mean 0.786, null for 1,562,001 rows; its error: mean 0.128 mas; significance 0 to 2,850, mean 16.7; goodness of fit and `efficiency` null for 132,616 rows |
| nss_two_body_orbit_supp | 37,603 | period mean 1,650 d; significance minimum 0.501 |
| nss_multiple_orbits | 16,681 | period 0.27 to 50,000 d, mean 732; significance minimum 0.5 |
| nss_multiple_orbits_supp | 1,153 | |
| nss_resolved_pair | 22,829,105 | separation 160 to 4,100 mas, mean 2,120; parallax significance mean 10.7; significance of additional parameters null for 20,032,214 rows, minimum 1.53, mean 11.9; `flags` minimum 0, maximum 0 |
| nss_resolved_pair_supp | 5,666 | separation 172 to 4,000 mas |
| optical_pair | 10,487,303 | separation 160 to 4,100 mas, mean 2,630; acceleration_flag 0 to 2, mean 0.0934 |
| nss_multiplicity | 229,083,823 | number_of_pairs mean 4.01 |
| nss_masses, nss_masses_supp | 4,323,300; 34,362 | |
| nss_non_linear_spectro, nss_vim_fl, rvs_two_body_orbit | 79,653; 3,775; 638,966 | |
| nss_epoch_flags | 2,677,248,510 | |
| gaia_source_environment | 217,242,690 | distance_to_parent_source: minimum 2.08e-05, mean 436, maximum 4.18e+08 mas |

Our note: the `ruwe` of nss_acceleration_astro is that table's own column for its
ten-parameter solution, not the RUWE of the single-star solution. The data model
of gaia_source sets its ruwe to null only for the "non-Jerk" solutions of this
table (Section 5), so what gaia_source.ruwe holds for a JerkColour source has to
be checked on the table.

## 8. Solutions per type (Doc Table 11.1)

Astrometric and resolved types: Orbital 3,421,010; OrbitalPoorlyConstrained
551,418; OrbitalAlternative 135,859; OrbitalAlternativeJerk 4,418;
OrbitalAlternativeAcceleration 9,367; OrbitalAlternativeMultiple 1,099;
AstroSpectroSB1 262,011; AstroSpectroSB2 1,182; VIMO 200; JerkColour 3,365,820;
VIMA2 38; VIMA4 89; VIML 934; VIMF 2,841; DiverseJerk 473,758;
DiverseAcceleration 471,765; ResolvedPairJerk 2,169; ResolvedPairAcceleration
4,932; ResolvedPairLinear 1,844,267; ResolvedPairFixed 20,032,214;
OpticalPairAcceleration 571,530; OpticalPair 9,915,773. (The VIM types are
variability-induced movers: an unresolved pair with a variable component.)

Spectroscopic, eclipsing and variability types: EclipsingBinary 1,182,252;
EclipsingSpectroSB1 5,749; EclipsingSpectroSB2 429; SB1 350,915; SB1ScanAngleK1
5,406; SB1ScanAngleK12 248; SB2 6,680; SB2ScanAngleK1 98; SB2ScanAngleK12 5;
PulsationSB1 256; PulsationTrendSB1 21; TrendSB1 78,400; TrendSB1ScanAngleK1
1,213; TrendSB1ScanAngleK12 28; TrendSB2 12; SB1SB1 1,028; SB2SB1 240;
SB2TrendSB1 58; SB1TrendSB1 1,260; Pulsation 4,355; PulsationScanAngleK1 69;
PulsationScanAngleK12 4.

Numbers that differ between places in the release material. We list them without
resolving them.

- The caption of Table 11.1 says: "The asterisk indicates counts accounting for
  both original and supplementary tables." The asterisk is on the astrometric and
  resolved types, except VIMO, VIML, VIMF, OpticalPairAcceleration and
  OpticalPair. Our note: OrbitalAlternative does include the supplementary rows
  (132,616 + 3,243 = 135,859). But JerkColour + VIMA2 + VIMA4 = 3,365,947, the
  row count of the main table alone (the supplementary table has 6,888 more), and
  the six types of nss_resolved_pair add up to 22,829,105, the main table alone.
- OrbitalAlternativeAcceleration, Jerk and Multiple: Table 11.1 prints 9,367,
  4,418 and 1,099; Table 11.7 gives 8,680 + 732 = 9,412, 4,073 + 384 = 4,457 and
  1,065 + 37 = 1,102. The feature story's 14,971 is the sum of the second set.
  Our note: each number of Table 11.1 lies between the main count and the sum
  (short of the sum by 45, 39 and 3), as a count of distinct sources would if
  some supplementary rows replace main rows. This is a guess.
- nss_multiple_orbits: its 16,681 rows are the 13,818 main-table solutions of
  route 2 (8,680 + 4,073 + 1,065) plus 2,863 spectroscopic ones (PulsationSB1
  256, PulsationTrendSB1 21, SB1SB1 1,028, SB2SB1 240, SB2TrendSB1 58,
  SB1TrendSB1 1,260). The feature story's 2,586 "Ternary star spectroscopic
  solutions" are the last four. This item is consistent; it is listed because
  the two sources count different things under one table name.
- PulsationScanAngleK1: 69 in Table 11.1, 60 on the known-issues page.
- Table 11.1 puts both optical types in nss_resolved_pair; the data model has a
  separate table optical_pair, whose row count equals OpticalPairAcceleration
  plus OpticalPair.
- "About 3 million" sources without parallax in gaia_source ("nearly 3 million"
  on the known-issues page): the three numbers given add up to 3,536,522
  (Section 5).
- Unmatched detections of the source environment analysis: "about 11 %" in the
  text; the table gives 9.1% for the unmatched detections alone and 11.4% with
  the duplicates (Section 3.7).
- The bright limit of the filter error: G of about 6, 5.5 or 7, and 273 or 274
  lost pairs (Section 3.10).
- Sources passed on by AGIS: 14,253,041 or "14.23 million" (Section 3.6). Input
  pairs: 170,697,312 or 170,697,315 (Section 3.5).
- The ten-parameter type: "JerkColour" or "Jerk" (Section 3.3).

## 9. Published DR4 companion statistics read so far

This is the list Plan 9A.3 asks for. The counting rule will carry it, extended by
anything read later.

Read by 2026-08-12 (Section 2.2), from ESA's DR4 content page: the row count of
gaia_source (2,000,033,276) and the names of the non-single-star tables.

Read on 2026-10-30 (Section 2.2), from the June draft data model:

- the row counts of the DR4 tables as the draft prints them. Our notes of that
  day record four, rounded: nss_resolved_pair 22.8 million, nss_two_body_orbit
  5.9 million, nss_acceleration_astro 3.4 million, nss_multiplicity 229 million;
- the table and solution-type names of the draft. Several released names, rules
  and columns differ from the draft, so nothing in the counting rule may be
  written from it.

Read on 2026-12-02 before the release (10:39 to 10:56 UTC), from ESA's
pre-release pages:

- the content summary: the row counts of the DR4 tables, among them
  nss_acceleration_astro 3,365,947; nss_two_body_orbit 5,901,111;
  nss_resolved_pair 22,829,105; optical_pair 10,487,303; nss_multiplicity
  229,083,823; nss_masses 4,323,300; nss_multiple_orbits 16,681;
  nss_non_linear_spectro 79,653; nss_vim_fl 3,775; nss_epoch_flags
  2,677,248,510; rvs_two_body_orbit 638,966; gaia_source 2,000,033,276;
  all_source_astrometry 2,793,009,568; dr3_neighbourhood 2,448,832,159;
- the feature story on binary stars: more than 28 million binary and multiple
  systems against about 800,000 in DR3; 22.8 million physical pairs out of 170
  million candidates, of which about 20 million fixed, 1.8 million with linear
  relative motion, 5,000 accelerating, 2,000 with jerk, and slightly fewer than a
  million with a wobble in one or both components; about 940,000 candidate
  triples or quadruples; 118.5 million stars searched for astrometric orbits;
  about 3.6 million full astrometric orbits plus nearly half a million less
  constrained ones; about 3.3 million acceleration and jerk solutions; about
  4,000 variability-induced movers; 1.18 million eclipsing binaries; about
  700,000 spectroscopic orbits or trends;
- the table of that page, DR4 against DR3: all non-single-star solutions
  32,239,379 against 838,228; astrometric orbits 4,376,713 against 169,227;
  astrometric accelerations 3,372,835 against 338,215; resolved pairs 22,829,105;
  astrometric plus spectroscopic 263,193 against 33,467; spectroscopic orbits
  638,770 against 220,527; spectroscopic accelerations 79,674 against 56,808;
  spectroscopic plus eclipsing 6,178 against 155; eclipsing 1,188,430 against
  87,073; ternary astrometric solutions 14,971; ternary spectroscopic solutions
  2,586.

Read on 2026-12-02 after the release (from 11:00:28 UTC), from the documentation
and the known-issues page: every number in Sections 3 to 8 of this file. The
other pages of the manifest are identified there by address and sha256 and are
treated as read in full (Section 2.1).

Our note: these catalogue-wide totals already give raw rates, and the counting
rule will be written knowing them.

- The alternative orbit search published 150,830 solutions (132,616 + 3,243 +
  8,680 + 4,073 + 1,065 + 732 + 384 + 37, not reduced to distinct sources) for
  5,798,902 input sources: 2.6%. Its input list includes the stars within 200
  pc, the volume that holds the whole sample.
- The main search of route 1 published 7,338,248 orbits and accelerations
  (Orbital 3,421,010 + OrbitalPoorlyConstrained 551,418 + JerkColour 3,365,820)
  for 118,530,288 input sources: 6.2%. With the 263,193 combined astrometric and
  spectroscopic orbits it is 7,601,441, or 6.4%.
- The Diverse types are 945,523 of the 22,829,105 published resolved pairs:
  4.1%. This concerns pairs closer than 4 arcsec, a category that 2,647 pairs of
  the sample fall in.

Each of these raw rates is several times below 0.20. They cannot be compared with
the two thresholds: they are catalogue-wide, they are not corrected for detection
efficiency, each covers one route, and none is the rate in a sample within 200 pc
with G of 17.71 or brighter.

None of the statistics read is specific to our sample or to wide binaries. Two
concern how the searches were defined for nearby stars: the distance-limited
input list of Section 3.2 and the 200 pc list of Section 3.4.

## 10. Not read yet

- The DR4 papers. ESA's papers page links "Astrometric binaries" (Arenou),
  "Astrometric processing of resolved pairs" (Dsilva et al.), "Catalogue
  validation" and "Content and properties" to a file-sharing folder, and
  "Astrometric orbit determination for exoplanet discovery" (Sahlmann et al.) to
  a journal page. We could not download them automatically and will fetch them
  by hand in a browser. Four of the five titles were searched on arXiv at 11:12
  UTC, with no result ("Content and properties" was not searched). Their
  statistics will be added to the list of Section 9 as a dated addition at the
  end of this file, and listed in the counting rule.
- Harrison et al. (2026b) on the source environment analysis (the pages we read
  cite it without a title), and the two earlier papers the summary of Chapter 7
  cites for the method, Harrison (2011) and Harrison et al. (2023). Chapter 7 of
  the documentation has no section beyond its summary.
- Doc 11.5 to 11.7 (spectroscopic and eclipsing binaries) and Doc 11.9.2 to
  11.9.4 (masses): not downloaded. Doc 11.5 to 11.7 and Harrison et al. (2026b)
  are needed before the rule can decide on routes 4 and 5.
- The bibliography of the documentation: not downloaded, so "Gaia Collaboration
  et al. (2026a)" is not identified.
- Downloaded and treated as read, but not summarised in this file: the list of
  published quantities for resolved pairs; the part of Doc 11.2.4 on
  variability-induced movers; the quality section of the combined solutions; the
  data-model pages of nss_epoch_flags, nss_masses, nss_vim_fl and
  nss_non_linear_spectro; the performance-verification tables of Doc 25.11
  (resolved_pair_orbit, the validation-criteria tables of the alternative
  orbits, and others); Doc Table 11.12; the validation pages on the source
  environment.
- The code of the two tool repositories. Only their README files were read.

## 11. Where the model's companions would fall

These numbers contain nothing from DR4. They come from three scripts that read
EDR3 and the model: [calcs/dr4_t0_sample.py](calcs/dr4_t0_sample.py) and
[calcs/dr4_t0_window.py](calcs/dr4_t0_window.py) (commit 3722fd1, 10:45:53 UTC)
and [calcs/dr4_t0_signal.py](calcs/dr4_t0_signal.py) (commit 0711d4e, 10:55:39
UTC). After the release the sample script gained five lines of output, two on
proper motion (used in Section 4) and three on the perspective acceleration
(used in Section 3.5); the signal script gained an option that repeats its run
with the older of the model's two transfer rules (below); and the header comment
of the window script was corrected (which fits of Paper 1 use which transfer
rule; no code changed and data/dr4_t0_window.txt is unchanged). All three
changes use EDR3 and the model only and are committed with this file. The list
of source identifiers written by the sample script is unchanged (same sha256).
Outputs:
data/dr4_t0_sample.txt, data/dr4_t0_window.txt, data/dr4_t0_signal.txt and
data/dr4_t0_signal_legacy.txt.

The sample: 14,071 pairs, 28,142 stars. G between 8.65 and 15.65 for the central
90% (median 12.72; brightest 3.48, faintest 17.71); 26.6% of the stars have G
between 11 and 13, and 0.2% are brighter than G of 6. Distances between 42 and
183 pc for the central 90% (median 105.5 pc). Proper motions between 14 and 235
mas/yr for the central 90% (median 60 mas/yr). There is no cut on RUWE: 6.34% of
the stars have an EDR3 RUWE of 1.4 or more. All pairs are wider than 200 au (a
cut of the sample script). 2,647 pairs (18.81%) are closer than 4 arcsec on the
sky and 268 closer than 2 arcsec, so the two stars of such a pair can appear in
DR4 as a resolved pair with each other.

The model (the draw of calcs/dr4_t0_signal.py, copied from the model code
calcs/stage7j_marginal.py) gives a star a companion with a period from a
log-normal law (mean 5.03 and standard deviation 2.28 in the base-10 logarithm of
the period in days) and a mass ratio between 0.1 and 1. It keeps the companion if
its orbit is smaller than 130 au and smaller than a fifth of the wide pair's
separation, and adds its wobble to the host's velocity. The wobble is the orbital
velocity times the photocentre factor of Section 3.3 times a transfer factor S:
the share of the orbital velocity that shows up in a proper motion measured over
EDR3's time span of 2.83 years.

The model code carries two rules for S, and Paper 1 uses both.

- The newer rule: S = 3 (sin u - u cos u) / u^3 with u = pi x 2.83 yr / P. The
  stratified fits of Paper 1 (the limits from its stratified subsamples) use it.
  The companion-fraction ladder of Paper 1, Section 6.3, which the plan names
  for the model's axis, is printed for these limits (at 0.10, 0.20 and 0.35).
- The older rule: S = min(1, P / 17.8 yr), where 17.8 yr is 2 pi times 2.83 yr.
  The full-sample fits of Paper 1 use it (Section 6.1, and the full-sample rows
  of Table 4 in Section 6.3, which fix the companion fraction at 0.10 and at
  0.35).

The companion fraction is a parameter of both sets of fits, so both rules are
carried here.

| Period | 1 yr | 2 yr | 3 yr | 5.5 yr | 10 yr | 17.8 yr |
|---|---|---|---|---|---|---|
| S, newer rule | 0.035 | 0.007 | 0.36 | 0.76 | 0.92 | 0.98 |
| S, older rule | 0.056 | 0.11 | 0.17 | 0.31 | 0.56 | 1 |

The tables below give, for the model's companions on the sample's own stars, the
share of the added velocity variance and the size of the signal an astrometric
survey would face. They have no noise model and no detection rule. In these
tables the separation is the semi-major axis of the companion's orbit divided by
the distance; the script does not project the orbit or place the companion on
it, so the separation on the sky at a given time is on average somewhat smaller.
The acceleration is the photocentre semi-major axis times (2 pi / P)^2, the
value for a circular face-on orbit.

| Regime | Variance share, newer rule | Variance share, older rule | Share by number of wobbles of at least 0.1 km/s, newer rule | The same, older rule |
|---|---|---|---|---|
| period below 5.5 yr | 0.155 | 0.055 | 0.139 | 0.264 |
| period at least 5.5 yr, separation below 0.2 arcsec | 0.694 | 0.718 | 0.436 | 0.372 |
| period at least 5.5 yr, separation at least 0.2 arcsec | 0.151 | 0.227 | 0.425 | 0.364 |

| Regime | Signal, newer rule (16th / 50th / 84th percentile, variance-weighted) | Signal, older rule |
|---|---|---|
| period below 5.5 yr | photocentre orbit 3.7 / 5.8 / 9.7 mas; separation 0.016 / 0.023 / 0.038 arcsec; magnitude difference 1.6 / 3.0 / 4.8 | photocentre orbit 2.6 / 4.9 / 8.6 mas; separation 0.012 / 0.020 / 0.033 arcsec; magnitude difference 1.6 / 3.0 / 4.8 |
| period at least 5.5 yr, separation below 0.2 arcsec | acceleration 0.52 / 2.3 / 6.4 mas/yr^2; separation 0.033 / 0.060 / 0.121 arcsec; magnitude difference 1.6 / 3.0 / 4.8; host G 9.5 / 11.5 / 13.7 | acceleration 0.36 / 1.3 / 3.7 mas/yr^2; separation 0.043 / 0.077 / 0.138 arcsec; magnitude difference 1.6 / 3.0 / 4.8; host G 9.6 / 11.6 / 13.7 |
| period at least 5.5 yr, separation at least 0.2 arcsec | acceleration 0.024 / 0.11 / 0.76 mas/yr^2; separation 0.23 / 0.34 / 0.65 arcsec; magnitude difference 1.6 / 2.9 / 4.8; host G 8.5 / 10.7 / 13.2 | acceleration 0.024 / 0.11 / 0.72 mas/yr^2; separation 0.23 / 0.34 / 0.65 arcsec; magnitude difference 1.6 / 2.9 / 4.8; host G 8.5 / 10.7 / 13.2 |

What the tables are. Each is the first of four runs: two mass-ratio laws times
two random seeds. The first law is flat (mass ratio uniform between 0.1 and 1;
the tables show it). The second is a twin-heavy variant that the model code
carries (64% of the companions uniform between 0.1 and 0.9, 36% uniform between
0.9 and 1). Under either rule the variance shares of the four runs agree within
0.01 and the shares by number within about 0.02 (0.245 to 0.265 for the
short-period share under the older rule). The signals differ a little more
between the laws: for example the 16th percentile of the magnitude difference is
1.5 with the twin-heavy law, and the middle regime's accelerations are 0.50 to
0.52, 2.2 to 2.3 and 6.3 to 6.5 mas/yr^2 across the four runs under the newer
rule. data/dr4_t0_window.txt gives the period split for the model's own population
(random host masses instead of the sample's stars): there the variance share
below 5.5 yr is 0.158 under the newer rule and 0.058 under the older, and the
variance-weighted median period is 14.5 yr against 27 yr.

Our note: whether the twin-heavy variant is the law that the plan calls "the
measured mass-ratio law" (the twin-concentrated law that Paper 1, Section 5.2,
fits to the photometry) is not settled here. The counting rule has to state which
transfer rule and which mass-ratio law its conversion and its efficiency
weighting use. Where more than one is defensible, rule 7 of the plan applies
(Section 12.1).

Our notes, comparing the tables with Sections 3 to 7. These are expectations, not
results. They say where the efficiency will be decided.

- Middle regime. Under the newer rule its accelerations are 29, 128 and 359
  times 0.0179 mas/yr^2, and 32, 140 and 392 times 0.0164 mas/yr^2, the mean
  errors of the published acceleration solutions in the two coordinates (Section
  7). Under the older rule the ratios are 20, 72 and 208, and 22, 79 and 227
  (all computed from the unrounded values of data/dr4_t0_signal.txt and
  data/dr4_t0_signal_legacy.txt).
  Those means are taken over solutions already selected at a significance above
  5, so they are not a sensitivity for all stars. With that caveat, signal size
  is not what limits detection here. In the documentation's other unit, at the
  sample's median parallax (9.48 mas), these accelerations are about 0.055, 0.24
  and 0.68 au/yr^2 under the newer rule, below the 1.1 au/yr^2 that Doc 4.4.9
  calls suspiciously large. That conversion holds at the median distance only;
  the joint distribution of acceleration and distance was not computed. As an
  upper illustration, the 84th-percentile angular acceleration at 183 pc, the
  95th-percentile distance, would be 1.18 au/yr^2. What can remove these
  companions from the catalogue are the ceiling on the goodness of fit (an orbit
  of a few times the 5.5-year data span is not a pure acceleration plus jerk),
  the image-quality filters (a second star at 0.03 to 0.14 arcsec, 1.6 to 4.8
  magnitudes fainter) and eligibility. The documentation does not let us put
  numbers on these.
- Short-period regime. The photocentre orbits are several mas, against a mean
  error of 0.128 mas for published orbits. The same caveat applies, and the
  stricter image-quality limits below one year concern a small part of this
  regime. The publication criterion on the parallax (Section 3.3) is easily met
  at these distances for periods of years; at 10 days it asks for a parallax
  over error above 151.
- Wide regime. These companions lie at 0.23 to 0.65 arcsec, where Gaia can
  separate the two stars. Two things follow. First, the photocentre formula
  holds for one blended image (Section 3.3), so for these companions the model's
  factor is an approximation, and the routes that could list them are routes 3
  and 4, not a fit to the motion of one image. Second, DR4's published resolved
  pairs start at 0.16 arcsec, but the companion "often" has far fewer transits,
  most of all at 0.5 to 0.7 arcsec (Section 3.5), and the pages read give no
  contrast limit for either route. A companion of this regime that is 3 to 5
  magnitudes fainter than its host may be listed by no route. This is a
  hypothesis to test with the mock companions of Section 12.2 (note 10), not a
  finding. By number this regime holds about two fifths of the model's wobbles
  of at least 0.1 km/s under either rule, so the resolved routes matter as much
  as the astrometric ones.
- Twins. Where the mass ratio equals the flux ratio the photocentre does not
  move: the unresolved astrometric routes see nothing (Section 3.6), and the
  model's wobble is zero as well.
- Magnitudes. The sample's median G is 12.72, and 26.6% of its stars have G
  between 11 and 13. Doc 11.2.5 reports degraded orbit quality at G of about
  11.5 to 13; the filter error added observations mainly at G of 11 to 13; and
  the changed resolved-pair solutions have primaries at G of 10 to 13 (Section
  3.10).
- The other star of the wide pair. In the 2,647 pairs closer than 4 arcsec, and
  most of all in the 268 closer than 2 arcsec, the other star can put a second
  peak into the observations of each star. The common criteria of route 1 limit
  the number of observations with multiple or blended peaks (Section 3.3). So
  the closest pairs of the sample may be less eligible than the rest for a
  reason that has nothing to do with a companion.
- Perspective acceleration. The correction applies above 5 mas, that is, to the
  whole sample, where a radial velocity exists. The one-sided correction is a
  named source of false accelerations in close pairs, but its size is small for
  these stars (Section 3.5).
- Every pair of the sample is wider than 200 au. A ResolvedPairAcceleration or
  ResolvedPairJerk solution for a sample pair itself would fall in the class
  that the documentation calls likely spurious and probably a misclassified
  Diverse solution (Section 3.5).

## 12. For the counting rule

### 12.1 What the plan already fixes

The plan is quoted here, not summarised. Nothing in this file changes it.

- The quantity (Plan 4.4): the measured companion rate per component "in the
  wobble-relevant (q, P) window", with its detection efficiency as a function of
  mass ratio, period, magnitude and parallax; "the rate alone is not the
  object", and the "(q, P) resolution function is passed, never a scalar".
- The two thresholds (Plan 4.5): "Report the completeness-corrected
  per-component host rate as an interval, not a verdict word"; "the 90% interval
  lies below 0.20"; "the 90% interval lies above 0.26"; "otherwise
  UNRESOLVED-CARRIED".
- Two conventions (Plan 9A.3): "The completeness-corrected companion rate per
  component is reported as a 90% interval." It is reported "as a host rate with
  no conversion" and "on the model's axis, the one of the companion-fraction
  ladder of Paper 1, Section 6.3 (nodes 0.10, 0.20 and 0.35)". "LOW: both
  intervals entirely below 0.20. HIGH: both intervals entirely above 0.26.
  Anything else, a disagreement between the two conventions included, is
  UNRESOLVED-CARRIED." Plan 9A.2, rule 6: "Every companion-rate number is quoted
  in both conventions of 9A.3."
- What this does to HIGH, in the plan's own words (Plan 9A.3): "A census that
  confirms both the photometric host rate (0.29 to 0.32) and the measured
  conversion (0.10 to 0.15) is HIGH as a host rate and LOW on the model's axis,
  and is therefore UNRESOLVED-CARRIED. The condition makes both letters hard to
  reach, HIGH most of all, because on the measured conversion the model-axis
  rate lies well below the host rate."
- Both readings are reported (Plan 9A.7): "A reader who holds the August wording
  to the host rate alone should apply the HIGH column" whenever "the host-rate
  interval lies above 0.26; both readings will be reported side by side." The
  same section: "LOW is as reachable as before."
- Stars without a clean match (Plan 9A.3): quoted in Section 4.
- The condition for reading the test at all, which the plan calls the power gate
  (Plan 9A.3): "The census is not read as a rate unless the detection efficiency
  over the wobble-relevant (q, P) window exceeds a floor. The numbers of that
  window, the floor, the list of DR4 flags that count as a companion, the
  efficiency correction and the conversion to the model's axis are fixed in a
  separate registration, the counting rule." Plan 4.5 words it "on injected
  mocks", and Plan 9A.3 adds: "if the counting rule uses the release's published
  detection efficiency instead, it says so as a deviation."
- Choices (Plan 9A.2, rule 7): "Where a later registration leaves a choice open,
  the result is computed under each option, and a letter fires only if every
  option gives it." Plan 9A.3 applies it to the counting rule: "wherever one of
  its choices (flag list, efficiency correction, conversion) has more than one
  defensible option, rule 7 applies to all of them."
- Order and date (Plan 9A.3): quoted in Section 1.
- Before any cross-match (Plan 4.6): "read the DR4 known-issues page and the NSS
  validation papers on day one, before any cross-match"; "calibrate the flag's
  false-positive rate and completeness against the redundant validator set" (the
  plan names the resolved companions, a photometric channel built earlier in the
  project, and the acceleration solutions), "never a single hand-built
  cross-check"; "carry the four named DR3 false positives" as "the known
  template of this failure mode"; and a standing clause for the case that ESA
  amends the release afterwards: our inputs are checked again and the analysis
  is run again.
- The first DR4 analysis (Plan 9A.5): "The first DR4 analysis of this program
  uses no DR4 kinematics. It looks up the DR4 non-single-star information for
  the 28,142 stars of the 14,071 EDR3 pairs (matched through the release's own
  cross-identification) and reads Test 0 on that sample." On that reading alone
  the project's stated probability of a real anomaly, 35% before the release,
  moves up 2 points for LOW, down 9 for HIGH, and not at all otherwise. The plan
  continues: "These are advances against the table of 9A.4, not additions. Once
  Test 3 has been read on DR4 kinematics and returns DETECTION (with Test 4
  supporting or silent), LIMIT or NULL, the total movement from 35 is that cell,
  whatever was advanced here. In every other case the downward advance stands.
  The upward advance lapses to 0 if Test 3 has not returned DETECTION, LIMIT or
  NULL on DR4 kinematics by 2027-06-30, and a contradicted DETECTION cancels
  it." (Test 3 and Test 4 are later tests of the plan that use DR4 kinematics.)
- The plan's forecast (Plan 9A.5): "LOW 0.07, HIGH 0.05, UNRESOLVED-CARRIED
  0.48, POWER-FAIL 0.40. The likeliest first result is no movement."
- Reporting (Plan 9A): the archive job identifiers and creation times are
  published with each result (quoted in Section 2.4).

### 12.2 Working notes (observations and options, not decisions)

1. The plan's "list of DR4 flags" becomes a list of tables and solution types.
   Companions are in the non-single-star tables, main and supplementary, where
   the supplementary result replaces the main one. The flag non_single_star has
   known gaps (Section 5).
2. Acceleration solutions can be selected by table or by the string in
   solution_type, which the documentation spells two ways (Section 3.3). The
   variability-induced types can be counted or left out. Both are options under
   rule 7.
3. Each route of Section 3.1 is a choice: orbits (with or without
   OrbitalPoorlyConstrained and OrbitalAlternative), accelerations, resolved
   companions, Diverse solutions, optical pairs with an acceleration,
   spectroscopic and eclipsing solutions (with rvs_two_body_orbit and its
   set-aside rows; of the Pulsation types, Table 11.1 marks three as not
   binaries and two as spectroscopic, Section 3.8), and the source environment
   table.
   Wherever more than one choice is defensible, rule 7 applies and the outcome
   has to hold under each.
4. A pair of the sample closer than 4 arcsec can be listed in nss_resolved_pair
   or in optical_pair as itself. That row is the wide pair, not a close
   companion. A Diverse solution on that row concerns only the component whose
   physical_flags slot is set, and optical_pair.acceleration_flag plays the same
   part there. A ResolvedPairAcceleration or ResolvedPairJerk solution on a
   sample pair itself is, by the documentation, probably a misclassified Diverse
   solution (Section 3.5): counting it as a companion or not is an option under
   rule 7.
5. A resolved companion is a row that pairs one of our stars with a third
   source. Such a count is like-for-like with the model only inside the model's
   own limits: an orbit smaller than 130 au and smaller than a fifth of the wide
   separation (Section 11). At the sample's distances 4 arcsec is 170 to 730 au
   for the central 90% of the stars, so many third sources within 4 arcsec lie
   outside what the model calls a companion. A third source near both stars of a
   close pair has to be assigned once. Background stars need a control, for
   example the same count at shifted sky positions.
6. In gaia_source_environment a row is not by itself a companion (Section 3.7).
   Detections of the star itself and of the other star of the wide pair are not
   companions.
7. Several rows for one star are one host, not several companions (Section 3.9).
8. The plan's word "counterpart" has to be defined for the match through
   dr3_neighbourhood (Section 4). A definition that relies on probable_match
   alone loses the fast-moving stars whose DR4 astrometry comes from a
   non-single-star solution. An alternative is to take every neighbour within 2
   arcsec, and for rows with proper_motion_propagation false to use the proper
   motion of the non-single-star table. The pairs of sources closer than 120 mas
   in gaia_source (Section 5) are a second case the definition has to cover. The
   definition is a choice under rule 7, and the number of stars counted both
   ways is reported.
9. False-positive mechanisms to be carried. Named by the documentation: the
   one-sided perspective-acceleration correction; misclassified acceleration and
   jerk pairs; the false positives of the resolved-pair decision tree; optical
   pairs among the linear pairs (which the documentation says the
   post-processing removes); the suspicious peak of accelerated optical pairs;
   noise among the OrbitalPoorlyConstrained solutions; scan-angle periods below
   200 days; the 0.4% of suspiciously large accelerations; the unreliable rows
   of rvs_two_body_orbit. Ours, not the documentation's: the low significance
   threshold of the alternative orbits (Section 3.4). And from Plan 4.6: the
   four false positives named for DR3. One mechanism named by the documentation
   works in the other direction: the post-processing of the linear pairs can
   reject a pair because one of its stars has an unresolved companion (Section
   3.5), so the absence of a row is not evidence of a single star.
10. The efficiency has to include eligibility (Sections 3.2, 3.4) and the
    fit-quality and image-quality filters, not only signal over noise (Section
    11). The pages read publish no efficiency, so it has to be built. Options:
    mock companions passed through an emulation of the released criteria (the
    form Plan 4.5 names); a calibration on known binaries that are not in the
    sample; forward-folding, that is, predicting the number of stars that DR4
    lists with a companion, as the model expects it at each companion fraction
    of Paper 1's ladder (0.10, 0.20 and 0.35), and comparing counts, instead of
    dividing
    a count by an efficiency. A calibration on known binaries queries DR4, so it
    can run only after the rule is public; the rule would then have to fix the
    list of binaries (with a checksum), the statistic and its binning before that
    query. The emulation would have to be fixed as code, and the floor as a
    number, before any efficiency is computed.
11. Weighting. The host rate counts stars, so its efficiency is weighted by
    number. The model's axis follows the wobble, so its efficiency is weighted
    by the wobble. Plan 4.4 forbids passing a single number between the two: the
    efficiency goes in as a function of mass ratio and period. The efficiency is
    also conditional on the sample's own EDR3 selection, which the mocks have to
    pass first.
12. The two transfer rules and the two mass-ratio laws of Section 11 move the
    window. Under the older rule 5.5% of the wobble variance lies at periods
    below 5.5 yr, under the newer 15.5%.
13. The published thresholds of the alternative orbits and of the resolved pairs
    are incomplete without the papers (Sections 3.4, 3.5), so an emulation of
    those two routes cannot be written from the documentation alone.
14. Rule 7 can only withhold LOW or HIGH; it cannot produce either. An option
    added under it can make either harder to reach, never easier. Withholding
    has a direction. In the outcome the plan describes (a host rate of 0.29 to
    0.32; Section 12.1) the two-convention condition of Plan 9A.3 already
    withholds HIGH, the letter that would lower the stated probability, and a
    further option under rule 7 can only withhold it again in the host-rate
    reading. The outcome under each option is therefore published, not only the
    combined one.

### 12.3 Order of work

1. Read the DR4 papers of Section 10 (Harrison et al. (2026b) among them), Doc
   11.5 to 11.7 and the downloaded pages not yet summarised, and add their
   statistics to the list of Section 9 as a dated addition at the end of this
   file and in the counting rule. The plan asks for the papers before any
   cross-match (Plan 4.6). We read them before writing the rule as well, because
   the thresholds of two routes are only there.
2. Write the counting rule, publish it as a separate commit.
3. Build the efficiency and make it public, with the statement whether it passes
   the floor, and with the calibration Plan 4.6 asks for. Publishing this before
   the lookup is our intention; the plan requires the condition, not this step.
4. Look up the 28,142 stars.
5. Report Test 0 in both readings, with job identifiers and creation times.

## 13. References and later reading

Cited by the documentation and not read by us: Arenou (2026), astrometric
binaries; Dsilva et al. (2026), resolved pairs; Sahlmann et al. (2026),
alternative astrometric orbits; Harrison (2011), Harrison et al. (2023) and
Harrison et al. (2026b), source environment analysis; Gaia Collaboration et al. (2026a), not identified; Mueller-Horn et al.
(2025), black-hole companion candidates; Gaia Collaboration et al. (2023a), the
DR3 paper cited for the detection probability of edge-on orbits.

Read: the Gaia DR4 documentation, release 1.0, at
https://gea.esac.esa.int/archive/documentation/GDR4/ and ESA's Gaia pages at
https://www.cosmos.esa.int/web/gaia/ (page list, times and checksums in
[data/dr4_t0_reading_manifest.txt](data/dr4_t0_reading_manifest.txt)).

Anything we read between this commit and the commit of the counting rule will be
listed, with dates, in the counting rule itself. This file is not rewritten after
the fact; corrections are made as dated additions below this line.

## Addition of 2026-12-02, evening: the DR4 papers

The text above this line is as committed in 2fcb0d4 (2026-12-02, 14:23 UTC).
This addition is committed together with the file it points to, and the commit
carries its time.

After that commit the DR4 papers of Section 10 were downloaded by hand in a
browser (14:46 to 15:10 UTC) and read. They are reported in a file of their own,
[DR4-T0-PAPERS.md](DR4-T0-PAPERS.md), which gives its statements with paper and
page. The companion statistics read in the papers are listed in its Section 5.
They extend the list of Section 9 of this file, as Sections 10 and 12.3
announce. Its Section 2 says which papers were read and how, and which were
not. No DR4 table has been queried, row counts included.

Where the papers add to this file or differ from it. The section named first is
a section of this file. The section in parentheses is the section of
DR4-T0-PAPERS.md that holds the evidence.

1. Sections 2.3 and 11, the boundary at 5.5 years. The papers print two time
   spans, 5.49 yr of data collection and 5.28 yr in the astrometric solution.
   The binary processing of route 1 and the orbit search of route 2 both
   started about seven weeks later than the astrometric solution, on 29
   November 2014. From that date we compute a span of 5.14 yr, on the
   assumption that their data end where the astrometric solution's do; no
   paper prints this number. The paper on route 1 names the earlier start
   among the improvements still possible, and the paper on route 2 calls the
   data before its start erroneously discarded. The paper on the release,
   directly after its description of the exoplanet catalogues, says that an
   oversight in the data filtering for the non-single-star processing left
   the epoch astrometry from before that date unused, and the paper on route 1
   likewise speaks of the non-single-star processing. We read both as
   including route 3 (Section
   3.11 of this file has the date from the documentation, whose page on
   resolved pairs says that their transits were filtered by the same rules;
   the paper on route 3 prints no start date). Route 5
   works on radial velocities, and its paper gives the full 66 months of the
   collection (Section 6.1). The boundary stays what
   Section 2.3 calls it, a bin for description. The tables of Section 11 and
   note 12 of Section 12.2 are not recomputed. A companion with a period
   between 5.14 and 5.5 yr is nearer to the acceleration regime than the
   grouping suggests. One sentence of Section 3.6 is affected: it gives the
   ten-parameter solutions a time range of 5.5 years, from the documentation,
   and the paper on the astrometric solution has 5.28 years in the same
   sentence (Section 6.1).
2. Sections 2.3 and 11, the boundary at 0.2 arcsec. One paper gives 0.15 arcsec
   as Gaia's maximum angular resolution, and the paper on resolved pairs gives
   120 mas as the smallest separation of its table (Section 6.3). This boundary
   is a bin for description as well.
3. Section 3.2. The paper on route 1 prints the same six input lists with the
   same counts. It cites the list of black-hole candidates as Müller-Horn et
   al. (2026), where the documentation has 2025. The paper on the astrometric
   solution prints the codes of astrometric_params: 95 for the standard
   solution with six parameters, 479 for one that also has the acceleration
   parameters, and 2015 for one with acceleration and jerk (Sections 4.1 and
   6.5).
4. Section 3.3. This file gives the common criterion on the parallax error as
   0.5 mas, from the documentation. The paper prints the square root of 0.5
   mas, which is 0.707 mas. We do not know which was applied (Section 6.2).
5. Section 3.4 and note 13 of Section 12.2. The output filters of route 2 and
   its requirements on the number of visibility periods are now read from the
   papers (Section 4.2). For route 3 the paper names selection effects; our
   note there is that a simulation of the astrometry alone does not reproduce
   what this route publishes (Sections 4.3 and 8).
6. Section 3.5. This file gives the separations of the resolved-pair table as
   0.160 to 4.1 arcsec, from the documentation's statistics of the table's
   columns. The paper says between 120 mas and 4 arcsec (Section 6.5). What the
   paper says of the Diverse types is in Section 4.3.
7. Section 4. The known-issues page estimates that fewer than 20 sources are
   apparently unmatched, which Section 4 takes to be the sources with no DR3
   neighbour at all. One paper reports 8,883 nearby low-mass stars, 4.3% of the
   low-mass stars of the Gaia Catalogue of Nearby Stars that it starts from,
   for which no probable match was found. The paragraph that prints the
   number does not say which stars or why. On its second page the same paper
   says that sources whose parallaxes should come from the non-single-star
   pipeline have none in the main source table and were not in its initial
   queries; the 89,872 of them that meet its selection were added to its table
   afterwards and are left out of its analysis. It does not connect this to
   the 8,883. The paper on the release prints that parallax and proper motions are
   missing from the main source table for about 3 million sources, where
   Section 5 of this file counts about 3.5 million from the documentation's
   statistics (Section 6.4).
8. Section 6. In the papers we found no table or formula, and no figure as the
   text and the captions describe it, that gives the labelled fraction of real
   stellar companions for routes 1, 3, 5 or 6.
   What is printed comes near it in several ways: a first-order completeness
   for a strict sample of route 2, for companions from planets up to the
   lowest-mass stars with periods of 300 to 3000 days; an average completeness
   for planets from injected signals; recovery rates of injected images for
   route 4, as figures, for the sources that its pipeline processed; recovery
   rates of point sources injected into the window data and recovered in the
   residual images, a product made only for sources that route 4 classed as
   single, which carries no companion label; for route 5, rates of period agreement with a catalogue of known binaries, which are
   not rates of detection; and cross-matches between routes and with known
   binaries, each on a sample selected in its own way (Section 3; its Section
   3.5 lists which of these numbers can serve as a check on our own
   calculation). For pairs closer than 4 arcsec the paper on route 3 prints
   the share of pairs that it flags as candidate triples, 4.1%, and how many
   of those have an astrometric orbit in the orbit tables, 14.4% (Sections 4.3
   and 5).
9. Section 8. Table 1 of the paper on route 1 has the same ten astrometric
   counts, with the asterisk on the same rows. It does not settle the
   observation made in Section 8 about the supplementary tables. TrendSB1 is
   77,586 in the abstract of the paper on spectroscopic binaries, against
   78,400 in Table 11.1 (Sections 5 and 6.5).
10. Sections 10 and 13, what is read now: Arenou (2026); Dsilva et al. (2026);
    Sahlmann et al. (2026); the papers on catalogue validation and on content
    and properties; and the paper on the source environment analysis by D. L.
    Harrison and others. We take the last to be the documentation's Harrison et
    al. (2026b), because the paper on content and properties uses that label
    for a paper on the same pipeline. Still not read: Harrison (2011) and
    Harrison et al. (2023); Müller-Horn et al.; Gaia Collaboration et al.
    (2023a); Doc 11.5 to 11.7 and Doc 11.9.2 to 11.9.4; and the bibliography of
    the documentation, so Gaia Collaboration et al. (2026a) is still not
    identified. Nine papers that ESA lists as available were not in the
    downloaded folder, and two of them bear on companions. Two sources that
    the papers cite and that bear on the efficiency are unread as well,
    Pinamonti & Sozzetti (2026) and Merle et al. (2026). Six papers on
    companions are marked by ESA as expected in 2027 (all in Section 2.3).
11. Section 12.3, step 1. Done for the papers in the folder. Doc 11.5 to 11.7
    and the downloaded pages that Section 10 lists as not summarised are as
    they were.

Corrections to this addition are made as further dated additions below it.

## Addition of 2026-12-03: seven pages of Chapter 4, read for the acceleration fit

The text above this line is as committed in d23997d (2026-12-02, 22:39 UTC).
This addition is committed together with the script it serves, and the commit
carries its time.

Section 3.6 describes the ten-parameter fit, with acceleration and jerk, that
the astrometric solution attempted on every source with enough observations.
To write that fit as code ([calcs/dr4_t0_accel.py](calcs/dr4_t0_accel.py)),
seven more pages of Chapter 4 of the documentation were downloaded on
2026-12-03, between 04:15 and 04:17 UTC, and read: Doc 4.1.7, 4.3.5, 4.4.3,
4.5.1, 4.6, 4.6.1 and 4.6.2. Their addresses, download times and checksums are
in
[data/dr4_t0_reading_manifest_1203.txt](data/dr4_t0_reading_manifest_1203.txt).
Six pages downloaded on 2026-12-02 were read again for it: Doc 4.1.6, Doc
4.4.9, Section 11.2.4.2 on the page Doc 11.2.4, and the data model of
all_source_astrometry, of gaia_source and of nss_acceleration_astro. Of the
three pages of the data model we read for this addition the entries that
items 3, 6, 7 and 8 name and the contexts that the keyword search of item 3
prints, not the whole pages. One page of the data model of Gaia DR3 was
downloaded on 2026-12-03 and compared with the page of DR4 in two sentences
and in its list of entries; item 3 gives the result.
No DR4 table has been queried, row counts included.

The script holds the fit and a set of checks of its code, and
[data/dr4_t0_accel.txt](data/dr4_t0_accel.txt) holds their results. It computes
no detection efficiency and nothing on the companions of our model. What
binds here is the plan: it does not read Test 0 as a rate unless the
detection efficiency exceeds a floor, and it has that floor fixed in the
counting rule (Section 12.1 quotes the plan). A floor chosen with the
efficiency in hand would be no test. Our own note 10 of Section 12.2 sets
the order that follows from this: the emulation as code and the floor as a
number first, any efficiency after. The counting rule is not written yet.
The script does not fix the values of its options either: the counting rule
says which are computed.

What the pages say that bears on the fit. A point marked Open is a choice that
the counting rule has to settle or to carry as an option.

1. Doc 4.1.7, the weights. The astrometric solution ends with weights of 1 or
   0: "the final iterations for all sources are always implemented using the
   Heaviside step function to give the end user clarity and to produce source
   statistics that can be easily reproduced by others." (Doc 4.1.7) The page
   gives the degrees of freedom of the six-parameter solution as the number of
   along-scan observations with weight 1, minus six. The solution of a source
   uses the along-scan observations alone: "we neglect the AC observations in
   the source update block of AGIS while still computing their weights to
   eliminate outliers in the attitude and calibration blocks." (Doc 4.1.7) The
   script fits along-scan positions only.
2. Doc 4.1.7, the uncertainty of a single observation. Three quantities have
   to be kept apart. The first is the centroiding uncertainty of the image
   fit (the page writes centroid uncertainty; we use the paper's word
   throughout). The second is the formal uncertainty that the solution gives an
   observation: "The formal uncertainty of the observation is a combination of
   the centroid uncertainty from the IDU-DIPD and of the calibration" (Doc
   4.1.7), where the calibration part is a calibration excess noise. The
   third is the real scatter of the residuals. Of the formal uncertainties the
   page says that they are generally underestimated. For the 0.66 million
   sources with G between 10 and 11 it reports that the goodness of fit of the
   single-star solution, before the scaling and the rescaling that the
   catalogue applies to it, has its mode near 3.5, and that a cut at 3 would
   have rejected 76% of them. It names unmodelled calibration errors as the
   cause. The script takes
   the noise of one observation from the third quantity, the scatter of the
   residuals of the primary solution, which the paper on the astrometric
   solution plots (the addition of the same date at the end of
   DR4-T0-PAPERS.md). As an option it has the first quantity, the centroiding
   uncertainty alone. That option is smaller than the formal uncertainty that
   the solution used, because it leaves out the calibration excess noise.
3. Doc 4.1.7, the excess noise. The excess noise in the source tables is a
   rescaled value. The value that the solution used is published only with the
   epoch astrometry, as agis_source_excess_noise. The page gives the total
   variance of an observation as the square of centroid_pos_error_al, which is
   the formal uncertainty of item 2, plus the square of
   agis_source_excess_noise (its equation 4.25), and adds: "Naturally, if an
   alternative source model (e.g. an orbital solution) is fitted to the data,
   the source excess noise term should be omitted or re-evaluated." (Doc
   4.1.7) Open: on which residuals the excess noise and the weights of the
   ten-parameter fit were estimated. Three passages say how the fit treated
   errors, weights and outliers. The paper on the astrometric binaries (216 in DR4-T0-PAPERS.md) says
   that the fit used the error model, the weighting and the outlier rejection
   of the single-star solution (quoted in the addition to DR4-T0-PAPERS.md).
   The chapter on the binaries says the same: "it is important to note that
   the computation was done using unbinned epoch astrometry, using the same
   error model, weighting and outlier elimination used for the AGIS single
   star model, as described in Section 4.1.6, and that the pseudocolour was
   also fitted." (Doc 11.2.4.2) The page on the fit says that its production
   consisted "of one execution of the source update block of AGIS, using the
   calibration, attitude and global parameters from the primary solution."
   (Doc 4.4.9) It names the extended source model as the major difference
   from the main secondary solution. Further down, directly after saying that
   the run was made at the computing centre of the Technical University at
   Dresden and not at ESAC, it says: "Apart from this, the algorithms used
   were the same as in the main AGIS secondary solution, including the new
   treatment of sources with blended observations, for instance." (Doc 4.4.9)
   All three say that the methods were the same. None says on which
   residuals they worked. There are two readings. Ours is that the excess
   noise and the weights were estimated on the residuals of the ten-parameter
   model, in the two steps of item 5. The other takes the printed procedure
   word for word: the paper on the astrometric solution describes its first
   step as a regular six-parameter update of the source, in which the excess
   noise and the downweighting factors are estimated (aa62345, p. 15; quoted
   as item 3 of the addition to DR4-T0-PAPERS.md). The paper describes that
   step a second time on its page 17, in its section on the secondary
   solutions (Sect. 4.3), in a list of what was improved in the secondary
   solution of DR4, without naming the number of parameters (quoted in the
   same item). The first item of that list is the six-parameter update of
   all sources, and it ends by saying that DR4 has only one type of
   secondary solution of AGIS with complete astrometry, the six-parameter
   solutions. Its page 26 calls the production of the ten-parameter
   solutions a secondary solution, points to that section, and names the
   extended source model as the major difference from what it calls the
   main secondary solution. So we read the list of page 17 as a description
   of the main secondary solution, the six-parameter one. Whether the
   ten-parameter
   production estimated its excess noise and its weights in the same two
   steps with the extended model, or in another way, neither page says. If
   the ten-parameter fit
   took both from such an update, the excess noise of a star with a companion
   would hold a part of the companion's signal. Where that excess noise is
   in the weights of the fit, the formal uncertainties of the acceleration
   and the jerk would be larger than in our reading, and for the same fitted
   values a significance formed with them lower. The fitted values would
   not be quite the same, because the observations given the weight 0 would
   be chosen on other residuals; that sentence is our reasoning. The
   significance meant is that of the delivery
   criterion of Section 3.6, which the paper words as a multiple of the
   formal uncertainty (aa62345, p. 26). For two other quantities we can
   give no direction. The first is the significance in the catalogue of the
   binaries, the one that the validity criterion of Doc 11.2.4.2 uses. By
   the entry of that column its uncertainty "is derived from the solution
   covariance matrix, where the uncertainties are corrected in order to
   obtain the corrected goodness-of-fit" (data model,
   nss_acceleration_astro), which it sets to zero. Whether that correction
   would undo, keep or add to a larger excess noise depends on what enters
   it, which the entry does not say. The second is the goodness of fit. The
   chi-square of
   the page is formed with the formal uncertainty of the observation and the
   downweighting factors (its equation 4.10), without the excess noise of
   the source. The data model of the main source table agrees: the values of
   its chi-square were computed "without taking into account the
   astrometric_excess_noise (if any) of the source" (data model,
   gaia_source). The data model of the acceleration table is less clear. It
   has two entries for a chi-square. The first is obj_func_value, the sum
   that its formula for the goodness of fit uses. Of the uncertainty in
   that sum the entry says that it "is
   the uncertainty obtained from the astrometric reduction, without any
   correction" (data model, nss_acceleration_astro). That entry does not
   mention the excess noise; the correction it speaks of may be the one to
   a goodness of fit of zero above. Its sentence is older than the fit of
   DR4: it stands word for word in the entry obj_func of the data model of
   DR3 (the page named below). The second is astrometric_chi2_al. Its
   values "are computed for all accepted observations of the source, without
   taking into account the source astrometric_jitter (if any). They do
   however take into account the attitude excess noise (if any) of each
   observation." (data model, nss_acceleration_astro) The sentence has the
   form of the one of gaia_source quoted above, with the astrometric_jitter
   of the source where gaia_source has astrometric_excess_noise, and with an
   excess noise of the attitude where gaia_source has one of the
   calibration. The page
   describes that jitter as "an excess astrometric noise quadratically added
   to the uncertainty on the observations such that the resulting
   gaussianised Goodness of Fit is null. This applies to
   OrbitalAlternative[Validated] and OrbitalTargetedSearch[Validated]
   solutions only." (data model, nss_acceleration_astro) Neither of those
   two is a solution type of this table, whose types are Jerk, VIMA2 and
   VIMA4. So the second entry names an excess noise of the source, the
   jitter, which by its own entry does not apply to the solutions of this
   table. It does not name astrometric_excess_noise, which the table has as
   a column of its own, and neither entry says how the two sums relate. If
   the sum behind the goodness of fit is formed like the
   chi-square of the main source table, the goodness of fit of the second
   reading would differ from ours through the observations that were given
   the weight 0 and through the change of the fitted parameters. If the
   excess noise of the source is inside that uncertainty, it would differ
   through the excess noise as well. Both sentences are our inference. None
   of this has been computed: the size of any of these effects for the
   companions of our model would be an efficiency.

   Three more entries of the data model of the acceleration table bear on
   the point and do not decide it. The first describes the excess noise of the table
   in the words used for the single-star solution: "it measures the
   disagreement, expressed as an angle, between the observations of a source
   and the best-fitting standard astrometric model (using six astrometric
   parameters)" (data model, nss_acceleration_astro). The data model of
   gaia_source has the same words. Whether they were written for the
   ten-parameter solutions or carried over with the column, we cannot tell.
   The second is the entry of astrometric_n_good_obs_al, which it describes
   as the along-scan CCD observations "that may have been used in the
   calculation of the solution. For the acceleration solutions, up to 5% of
   these transits may have been discarded as being outliers." (data model,
   nss_acceleration_astro) We read the transits of that sentence as CCD
   observations: the entry counts CCD observations, and the third entry
   speaks of CCD transits. The entry gives no rule for the 5%. It does not
   say at which step the observations were discarded, nor whether the 5% is
   a limit or a description of what was found. The sentence is also older
   than the fit of DR4. It stands word for word in the same entry of the
   data model of Gaia DR3 (Section 20.6.2 of the documentation of DR3,
   release 1.3; the page
   gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_non--single_stars_tables/ssec_dm_nss_acceleration_astro.html,
   downloaded on 2026-12-03 at 09:40 UTC, sha256 of the saved page
   02d6e3212e083e23f5395782baeff4a168de0879ec3a778bd9100d8c686c59d3; of
   that page we compared this sentence, the sentence of obj_func and the
   list of entries, and read no more). So the sentence was not written for
   the ten-parameter fit of DR4. Whether it was kept because it holds for
   that fit as well, we cannot tell. The page of DR3 has no entry
   astrometric_chi2_al, astrometric_excess_noise, astrometric_jitter or
   matched_observations_used. So the first and the third of the three
   entries here, and the second chi-square entry above, came into the
   description of this table after DR3. The third entry names a step. matched_observations_used counts the
   field-of-view transits "having CCD transits used to compute the
   astrometric solution" (data model, nss_acceleration_astro). By the entry
   that number is never larger than astrometric_matched_transits of
   all_source_astrometry, "the difference being those which were not used in
   the AGIS solution either because they did not have good IPD quality or
   because they where rejected as outliers during the AGIS source update."
   (data model, nss_acceleration_astro) The rule of that step is printed: an
   observation whose downweighting factor of the first step is below 0.2
   gets the weight 0 (aa62345, p. 15). The script emulates that rule in its
   outlier option, on the means of the transits and on the residuals of the
   model that it fits; a transit that it rejects loses all its CCD
   observations, where the rule of the paper rejects single observations.
   No entry says that the up to 5% of the second entry are the observations
   rejected in that step. If they are, the option of the script covers
   them, within our reading of the residuals and with whole transits in the
   place of single observations. If the 5% is a limit of its own, an option
   with such a limit is missing. It could be the outlier rule of the script
   with at most 5% of the transits of a star discarded, those with the
   smallest weights first. That definition would
   be ours; the data model gives none. The counting rule has to say whether
   such an option is computed.

   We found no passage that decides between the two readings. The search
   behind this statement is a script,
   [calcs/dr4_t0_accel_sweep.py](calcs/dr4_t0_accel_sweep.py). It counts the
   words excess, weight and outlier in papers 216 and aa62345 and on
   fourteen pages of the documentation: Doc 4.1.6, 4.1.7, 4.4.3, 4.4.4,
   4.4.9, 4.5.1 and 11.2.1 to 11.2.5, and the data model of
   all_source_astrometry, gaia_source and nss_acceleration_astro. It prints
   every occurrence that lies within 400 characters of a mention of the
   ten-parameter fit or of the procedure of the single-star solution (the
   script lists the terms): 112 of 298 occurrences
   ([data/dr4_t0_accel_sweep.txt](data/dr4_t0_accel_sweep.txt)). We read
   these 112 contexts. The other 186 occurrences lie farther from every such
   term. They are counted and not printed, and we did not read them as a
   set. Such a search finds words and not statements, and it is blind where
   none of its three words occurs: page 26 of aa62345, which describes the
   production of the ten-parameter solutions, holds none of them. We read
   that page, and the passages of pages 15 and 17 on the procedure, apart
   from the search.

   What the script of the fit does: it puts no excess noise of a
   source into the weights of its fit. For the delivery criteria of the
   astrometric solution it scales the covariance by max(1, chi2/nu) on the
   CCD observations (its scaling 'excess'). That has the effect of an excess
   noise estimated on the same residuals, because in the script all
   observations of a star have the same uncertainty. Its outlier option
   estimates an excess noise inside its iteration and uses it only to find
   the outliers. By default it rejects no outliers; the outlier rule of the
   astrometric solution is one of its options. All of this follows our
   reading. The script has no option for the other reading yet. It is owed
   before the counting rule, with a regression against the present mode on
   stars for which neither mode finds excess noise (in the present mode:
   the scaling 'excess' equal to 1) or rejects an observation, where the
   two must give the same numbers. Such a regression shows that the new
   option is the present mode where the two readings coincide. It shows
   nothing about the stars on which they differ. Its tolerance and the
   values of the other options at which it is run are fixed with the
   option, before its first run.
4. Doc 4.1.7 against the paper on the astrometric solution, two small
   differences in the description of the scaling and the rescaling of the
   goodness of fit. For the scaling, the page takes its reference value from
   the 39th and 32nd percentiles of z, its standard score (the goodness of
   fit before any scaling), the paper from the same percentiles of the
   unit-weight error (aa62345, p. 44). For the rescaling, the page says that
   the share of sources that agree with the standard model of a source rises
   with magnitude to 95% for faint sources, the paper to about 94% around
   G = 20. The script uses neither.
5. Doc 4.4.3, the two steps of the six-parameter solution, in agreement with
   the paper (Section 4.6 of DR4-T0-PAPERS.md): "The source update was done in
   two steps: in the first step the source excess noise and the weights using
   the Huber downweight (see Lindegren et al. (2012)) were estimated, but then
   the final source update was done using only 1 or 0 as the downweight factor,
   so that the strongly downweighted outliers were effectively not used in the
   solution." (Doc 4.4.3) A six-parameter solution was accepted if it
   converged with at least 8 visibility periods used and with
   astrometric_sigma5d_max below 50 mas (its equation 4.127). If not, a
   five-parameter solution with a prior on the parallax and the proper
   motion, taken from a model of the Galaxy, was made, and only its position
   was kept: "In such cases only the position parameters (α, δ) at epoch
   J2017.5 and their covariances were retained out of the full five-parameter
   solution." (Doc 4.4.3)
6. Doc 4.4.3 and the data model, the time coverage T and
   astrometric_sigma5d_max. Of astrometric_sigma5d_max the page says that it
   is the five-dimensional equivalent of a quantity for the position, and of
   that quantity: "The latter is calculated as described in Section 4.3 of
   Lindegren et al. (2021), but with T=5.49076 yr for the time coverage of
   the data used in the Gaia DR4 astrometric solution." (Doc 4.4.3)
   Lindegren et al. (2021) is not in the folder and was not read. For the
   five-dimensional quantity the data model prints the formula itself: the
   column is the square root of the largest singular value of a scaled
   covariance matrix of the five astrometric parameters. "The matrix is
   scaled so as to put the five parameters on a comparable scale, taking
   into account the maximum along-scan parallax factor for the parallax and
   the time coverage of the observations for the proper motion components."
   (data model, all_source_astrometry) The scaling matrix it prints is
   diagonal, with the elements 1, 1, sin 45 degrees, T/2 and T/2, and T is,
   in its words, the time coverage of the data used in the solution. The
   data model gives no number for T. So the page attaches its number to the
   quantity for the position, and the data model shows a T in the scaling of
   the five-dimensional one. That the two are the same T is our reading.

   The sources do not agree on the length of the data. At 365.25 days per
   year 5.49076 yr is 2005.5 days, the length of the whole data collection
   as the paper on the astrometric solution gives it (Section 6.1 of
   DR4-T0-PAPERS.md: 2005.5 days, aa62345, p. 3). The page on the fit has
   the same length in round numbers, as "the 5.5 years mission time range
   entering Gaia DR4" (Doc 4.4.9); Section 3.6 took its time range from that
   page, and item 1 of the addition of 2026-12-02 set the paper's 5.28 yr
   against it. The paper prints the interval of the data that the solution
   used as 5.28 yr (the same section), and the page on the model of the
   ten-parameter fit agrees with the paper: "Using the actual DR4 mission
   duration of T=1928 days" (Doc 4.1.6), which is 5.28 yr (the paper prints
   1927.8 days). So Doc 4.4.3 (5.49076 yr) and Doc 4.4.9 (5.5 years) give
   the longer length as the coverage or the range of the data, and Doc 4.1.6
   and the paper give 5.28 yr. Our reading is that the fit ran over the 5.28
   yr, as the paper and Doc 4.1.6 have it, and our scripts fit over the
   interval that the paper prints.

   On the T of that calculation the page and the paper disagree as well.
   The paper has the sentence of Doc 4.4.3 with the
   shorter span in the place of the number: on its page 19 the quantity for
   the position is calculated with the paper's symbol for the time coverage
   of the data used in the astrometric solution, and its page 3 defines that
   symbol as the shorter of its two spans, the 5.28 yr (both quoted as item
   9 of the addition to DR4-T0-PAPERS.md; the paper cites Lindegren et al.
   2018 for the calculation where the page cites 2021). The paper's
   sentence, like the page's, is about the quantity for the position. That
   the T inside the five-dimensional formula is the same T is our reading
   for the paper as for the page. With that reading T is an option of
   an emulated column, 5.28 yr or 5.49076 yr. Which of the two the catalogue
   used could be seen on the table, by computing the column from the
   published covariance of a six-parameter solution with either value. That
   is a DR4 query and comes after the rule is public.

   For a ten-parameter solution the column holds another quantity: "In case
   of acceleration&jerk solutions (10p-solutions) in the table, i.e. in
   cases where the 10p solution supersedes the 6p AGIS solution,
   astrometric_sigma5d_max actually is the longest principal axis in the
   9-dimensional error ellipsoid (again, like in the 6-parameter case,
   omitting the pseudocolour dimension)." (data model,
   nss_acceleration_astro) The data model of gaia_source has the same
   sentence. This is the quantity of the delivery criterion of Section 3.6
   (below 100 mas). No scaling is printed for the dimensions of acceleration
   and jerk. The script computes the longest axis with two scalings of its
   own, and neither is the printed one. Over all stars of our sample, from
   the covariance of the fit with the default noise of a single star, the
   largest value is 0.181 mas with the parameters in mas and years, and
   0.220 mas with each parameter multiplied by the largest displacement that
   it produces on the fitted transits. Both are far below 100 mas.

   The five-dimensional quantity matters where the published column of a
   single-star solution is used: in the acceptance criterion of item 5 and
   in the flag of item 8. The script does not compute it. Open: which value
   of T an emulated astrometric_sigma5d_max takes, and how the dimensions of
   acceleration and jerk are scaled in the nine-dimensional ellipsoid. Owed
   before the counting rule: the five-dimensional quantity, and the printed
   scaling for the first five of the nine dimensions as an option.
7. Doc 4.4.3, solutions that were replaced. Four other processing chains can
   replace the solution of the astrometric pipeline (AGIS) in the main source
   table: the non-single-star chain, the source environment analysis, the
   bright-star treatment and the crowded-field treatment. "These special
   processes take precedence over AGIS whenever their solution is considered
   better. The astrometry_origin field in the gaia_source table reflects this,
   and the original AGIS solution is always available in the
   all_source_astrometry table, using the selection astro_pipeline=3." (Doc
   4.4.3) The data model of that table agrees: "In particular, the present
   table all_source_astrometry does not invoke any DPAC processing pipelines
   other than AGIS and IDU." (data model, all_source_astrometry) A working
   note for Section 4: a star whose row in the main source table has no
   parallax and no proper motion, because a non-single-star solution replaced
   them, should by these sentences still have a single-star position and
   proper motion in all_source_astrometry, provided that its row there comes
   from the DR4 run of the astrometric pipeline (AGIS cycle 4,
   astro_pipeline = 3) and holds a six-parameter solution
   (astrometric_params = 95). The quality_flag of that row, which is 0 for
   astrometry of high confidence, would have to be read with it. This would
   give the counterpart definition a way around the failure of the match
   table that Section 4 describes. It has to be checked on the table, which
   is a DR4 query. One warning comes with it. Paper 216 (p. 9) compares the
   single-star solutions with the orbital solutions of the same sources
   (its solution types Orbital and AstroSpectroSB1) and finds the
   uncertainties of the single-star solutions underestimated, by a factor of
   3 for bright stars and by much more than 5 in the proper motions at long
   periods (quoted as item 8 of the addition to DR4-T0-PAPERS.md). The
   comparison is made on the orbital solutions. The paper draws the
   consequence for the parallax uncertainties of both tables,
   nss_two_body_orbit and nss_acceleration_astro. A counterpart definition
   that uses these rows cannot take their uncertainties at face value.
8. Doc 4.4.3, two flags. 14.1 million sources have the value 2 of the blended
   flag, which marks a solution that mixed blended and non-blended
   observations, and the page expects most of them to be of poor quality. In
   the data model of all_source_astrometry the column is called blended and
   takes the values 0, 1 and 2. By the page the number of blended transits
   of a source is in all_source_astrometry and in gaia_source, in a column
   blended_transits. The data model has that column for
   all_source_astrometry. On its page for gaia_source the name does not
   occur; that page has the column blended. The
   second flag is
   unreliable_astrometry. Among the sources of all_source_astrometry with
   astro_pipeline = 3, quality_flag = 0, a six-parameter solution and a G
   magnitude, about 24% are classed as unreliable. Most of these are faint:
   of the sources brighter than G = 16, 0.6% are classed so, and of those
   brighter than G = 18, 1.7%. Doc 4.6.1 gives the count on what it calls the
   core astrometry sample, the sources of all_source_astrometry with
   astro_pipeline = 3 and quality_flag = 0: 1,835,244,762 of them have a
   six-parameter solution and 147,185,303 a position only, and 439,906,205 of
   the six-parameter solutions (23.97%) are classed as unreliable. The flag
   is a warning, and it is not defined in every row. The page: "In the
   all_source_astrometry table accepted two-parameter solutions have the flag
   unreliable_astrometry set to false (i.e. not unreliable), while the flag
   is left undefined (NULL) for solutions not originating in AGIS
   (astro_pipeline≠3) or having quality_flag>0. It is important to note that
   many perfectly good solutions will have this flag set. The flag should be
   regarded as a warning to the user, in the absence of other information
   that might confirm or refute the validity of the solution." (Doc 4.4.3)
   The data model of the table describes the empty values differently: "For
   another 958 million sources in this table, the value of
   unreliable_astrometry is set to null. Among these are the 865 million
   2-parameter solutions, about 20 million 6-parameter solutions, and the 73
   million without an AGIS solution. The reason in all cases is that some of
   the defining quantities are unavailable." (data model,
   all_source_astrometry) The disagreement is about the accepted
   two-parameter solutions, in our reading the 147,185,303 solutions with a
   position only of Doc 4.6.1. By the page they have the value false, and
   only the solutions that do not come from AGIS or have quality_flag > 0
   are left without a value. The data model counts
   865 million two-parameter solutions without a value and names none with
   one. Doc 4.6.1 sides with the data model: "This flag is undefined for
   two-parameter solutions, and the fraction of sources for which it is set
   to true is therefore only given for the six-parameter solutions." (Doc
   4.6.1) The paper on the astrometric solution has both versions: its page
   20 says of the accepted two-parameter solutions that they are not flagged
   as unreliable, in a sentence close to that of Doc 4.4.3, and its page 27
   has the sentence of Doc 4.6.1 (both quoted as item 10 of the addition to
   DR4-T0-PAPERS.md). So Doc 4.4.3 and one passage of the paper have these
   solutions as not flagged, and Doc 4.6.1, another passage of the paper and
   the data model have the flag undefined for them. On a second group, the
   solutions with quality_flag > 0, the wording differs. By Doc 4.4.3 their
   flag is left undefined, and the data model says the same on the pages of
   both tables: "For sources where quality_flag differs from 0 in
   all_source_astrometry, the flag is left empty." (data model,
   all_source_astrometry) The page of gaia_source has the same sentence.
   The paper's page 20 calls such solutions unreliable as well, without
   saying which value their flag takes. Its criterion for the flag is worded
   for accepted six-parameter solutions with quality_flag = 0, and it names
   as undefined only the solutions that do not come from AGIS (item 10 of
   the addition to DR4-T0-PAPERS.md). The counts weigh on the side of the
   empty flag. The data model says: "This flag is only evaluated for sources
   having 6-parameter solutions (i.e. astrometric_params = 95) with
   astro_pipeline = 3 and quality_flag = 0 in all_source_astrometry." (data
   model, all_source_astrometry) And the about 20 million six-parameter
   solutions that it counts without a value are, in our inference, the
   six-parameter solutions with quality_flag > 0: the paper counts 1855
   million converged six-parameter solutions of the astrometric pipeline
   (aa62345, p. 18), and 1835 million six-parameter solutions have
   quality_flag = 0 (Doc 4.6.1, above), which leaves about 20 million. The
   data model also counts 440 million sources with the flag set to true in
   the whole table, and Doc 4.6.1 counts 439,906,205 inside the sample with
   quality_flag = 0 (above), so to the rounding of the first number no
   solution outside that sample has the value true. The inference has a
   limit. The reason that the data model gives for every empty value is
   that some of the defining quantities are unavailable (quoted above), two
   of the three conditions that set the flag (below) use the G magnitude,
   and the share of about 24% above is worded for sources that have a G
   magnitude. A six-parameter solution with quality_flag = 0 and no G
   magnitude may therefore be without a value as well. The subtraction
   leaves such a group little room (1855 million less 1835.2 million is
   19.8 million, against about 20 million), and 1855 million is itself a
   rounded number. The table can settle both points. A rule
   that uses the flag has to say how an empty value counts. The data model
   of all_source_astrometry lists three conditions, any of which
   sets the flag. Two of them use astrometric_sigma5d_max, the G magnitude
   and the number of visibility periods used, quantities that an emulation
   can compute. The third concerns duplicated sources that are not blended,
   within 15 degrees of the ecliptic, with a parallax above 90 mas in
   absolute value. The flag also differs
   between the two tables for 92,554 sources: it is true in gaia_source alone
   for 88,239 and in all_source_astrometry alone for 4,315, because the two
   were made with different G magnitudes. The data model adds: "In case of
   deviations, the latter are to be preferred." (data model,
   all_source_astrometry) The latter are the consolidated magnitudes that
   gaia_source used, and with them, in our reading, the flag of gaia_source.
   The entry gives these counts after saying that the flag may differ
   between the two tables "even when the astrometric source parameters in
   gaia_source are coming from all_source_astrometry" (data model,
   all_source_astrometry); we read them as counts of such sources. The page
   of gaia_source names one more case: "The
   flag is also set to true in gaia_source for sources holding astrometry
   from an unmatched SEAPipe sources, as these are secondary SEAPipe
   component, whose astrometric solution errors cannot be trusted (Harrison
   et al. 2026b)." (data model, gaia_source) By the same entry these sources
   have astrometry_origin set to gaia_source_environment.
   A rule that uses the flag has to name the table. Both flags are
   candidates for the flag list of the rule. Neither is emulated.
9. Doc 4.3.5, the colour term. A six-parameter solution was computed for
   every source: "a pseudocolour (six-parameter) solution was computed for all
   sources" (Doc 4.3.5). Its sixth parameter, the pseudocolour, has a Gaussian
   prior, entered as one extra observation that is not counted. The prior is
   the colour that the image fit used (nu_eff_used_in_astrometry, with
   nu_eff_error), a weighted mean of the photometric colour and a default
   value; 36.41% of the sources used the default colour. The factor that
   multiplies the pseudocolour in each observation is published with the
   epoch astrometry (colour_factor_al). We do not have that factor. The
   script fits once with a constant along-scan column in its place and once
   with no such column. Neither is the real term: the real factor changes
   from one observation to the next, and the real parameter has a prior,
   which puts it between free and fixed. In the median parallax uncertainty
   of a single star, the ratios of the two fits to Table 4.7, printed with
   two decimals, differ by 0.01 or less.
10. Doc 4.5.1, the epoch astrometry. "For most sources, the EpochAstrometry
    table makes it possible to reproduce the astrometric parameters published
    in the AllSourceAstrometry table with negligible deviations." (Doc 4.5.1)
    The page names a software package that does this for the single-star
    model. A working note for the rule: fitting the ten-parameter model to the
    published epoch astrometry of stars outside our sample and comparing with
    their published acceleration solutions could test the model of the
    script against the real pipeline. Run three ways (with the excess noise
    of the single-star solution, agis_source_excess_noise; without it; with
    an excess noise estimated again on the residuals of the ten-parameter
    model), it could also help to decide the Open point of item 3. Whether
    the three ways differ by enough to tell them apart is not known. The
    epoch astrometry is a DR4 table, so this can only come after the rule is
    public, and the rule would have to name it.
11. Doc 4.6 and 4.6.1, Table 4.7: statistics of the 1835 million six-parameter
    solutions of the core astrometry sample (item 8), in ten columns by
    magnitude. The first column holds all 2.9 million sources with G between
    9 and 12. The others are narrow slices around G = 13, 14 and so on to 21,
    from 0.1 mag wide on either side at G = 13 to 0.001 mag at G = 20 and 21,
    of 1.0 to 1.5 million sources each. "Median values are given for
    quantities with open-ended distributions, whereas mean values are
    preferred for other quantities." (Doc 4.6.1) The rows that the script
    compares with, for the columns G = 9 to 12, 13, 14, 15, 16, 17 and 18:

    ```
    median parallax uncertainty (mas)   0.0084  0.0086  0.0123  0.0188  0.0301  0.0503  0.089
    mean visibility periods used        39.6    39.0    38.6    38.4    37.9    37.4    36.9
    mean field-of-view transits used    85.3    83.1    82.5    82.3    81.3    80.2    79.0
    ```

    The first column also gives a mean of 748 good along-scan observations.
    Two more rows, noted for the later parts of the emulation: the share of
    sources with a rescaled goodness of fit above 2 is 36.3% in the first
    column and falls to 19.0% at G = 18, and the mean share of bad along-scan
    observations is between 0.6% and 1.0% in these columns. The table
    averages over the whole sky, each column over the sources that are in it.
    Our stars are not distributed over the sky like the table's sources, and
    the bins of the script are one magnitude wide where the table's columns
    are narrow slices. Two of the script's sixteen checks asked the forecast
    transits and visibility periods of our stars to lie within 10% of these
    means in every bin of at least 200 stars (six bins). They failed: the
    transits at G = 15, 16 and 17, where the forecast is 1.113, 1.184 and
    1.263 times the table's mean, and the visibility periods at G = 16 and 17
    (1.141 and 1.185). The output prints them as failed, followed by lines
    added after the run, which change no check.
12. Doc 4.6.2, the uncertainties of the astrometric parameters: "As has been
    the case in all previous Gaia data releases, the formal uncertainties of
    the astrometric parameters in Gaia DR4 are generally underestimated by a
    moderate factor, usually in the range 1.05 to 1.3." (Doc 4.6.2) The page
    goes on to say that users correct for this with a factor on the
    uncertainties or with a constant added in quadrature, and that it can
    give no general prescription. It names one stronger case: "The only
    known case of a stronger underestimate of formal uncertainties in the
    core astrometry of Gaia DR4 is shown in Section 4.5.1.4. It concerns the
    centroids of sky mapper images at G<10 in the epoch astrometry data."
    (Doc 4.6.2) Open: by how much the real noise of a transit exceeds what
    the fit assumes. The script has two factors for it: k_transit, the real
    noise of the mean of a transit in units of the noise that the fit
    assumes, and k_within, the real scatter of the observations inside a
    transit in the same units. Both are set to 1, which is a placeholder and
    not an estimate. An error that is added to the assumed noise and is
    common to the observations of a transit raises the first and leaves the
    second at 1. In the script k_transit acts only where the noise enters
    the sum of squared residuals by its mean (two of the three hand-built
    cases of its checks, 7a and 7b). Where the noise is drawn at random, the
    caller has to draw
    it with the factor, and the function refuses another value than 1.

    The cases that the output prints add no error. The default noise is the
    scatter of the residuals, so the excess of the residuals over the formal
    uncertainty is already inside it. A case divides that scatter into a
    part that is independent between the CCD observations and a part that is
    common to the nine of a transit, with the total held. It therefore fixes
    both factors: k_within is the independent part over the total, and
    k_transit is sqrt(9 - 8 k_within^2). For the excess over the formal
    uncertainty alone, and for G between 10 and 11, the pairs (k_transit,
    k_within) are (1.00, 1.000) if the excess is independent between the CCD
    observations and (1.51, 0.916) if it is common to the nine of a transit.
    The printed pairs satisfy the relation before rounding. In units of the formal uncertainty of a transit mean, which is that of
    an observation over the square root of nine, the transit mean scatters
    by 1.09 and by 1.65. These are not limits on the factors. They rest on
    a unit-weight error of 1.092, which we computed from the mode 3.5 of
    item 2 with 742 degrees of freedom: the 748 observations of the first
    column of Table 4.7 (item 11), less six parameters. The mode is for G
    between 10 and 11 and the column for G between 9 and 12; with 600 or 900
    degrees of freedom the unit-weight error would be 1.102 or 1.083. To take the mode over sources as the
    factor by which the residuals scatter is our assumption. It implies a
    calibration excess noise of 87 microarcsec at G = 10 and 81 at G = 11,
    inside the range of 50 to 100 microarcsec that the paper on the
    astrometric solution gives for G = 6 to 16 (aa62345, p. 14).

    The same page of the paper says that the assumption of uncorrelated
    errors is not so good for the calibration errors, and the calibration
    excess noise is inside the formal uncertainty. That the correlated part
    is common to the nine observations of a transit is our case and not the
    paper's statement. Where the page explains how the excess noise of the
    source and the calibration excess noise are told apart, it says that the
    calibration excess noise typically varies from one CCD observation to
    the next (both passages are quoted as item 7 of the addition to
    DR4-T0-PAPERS.md). That sentence is about the value given to an
    observation; what it means for the errors is our inference. The output
    adds the case at the other end, in which everything in the scatter of
    the residuals beyond the centroiding uncertainty is common to the nine
    observations of a transit. To three decimals the pairs are then (2.617,
    0.519) at G = 10, (2.559, 0.553) at 11, (2.442, 0.616) at 12, (2.112,
    0.753) at 13, (1.861, 0.832) at 14, (1.703, 0.873) at 15, (1.604, 0.896)
    at 16 and (1.555, 0.907) at 17 and 18. A transit in CCD row 4 has eight
    observations, which gives 2.47 in place of 2.62 at G = 10. That is a
    limiting case and not an estimate.

    Two published numbers bear on the cases. In both the step from the
    number to the factor is ours. The first is the range of this page. With
    the default noise the script gives 0.96 to 1.01 of the parallax
    uncertainties of Table 4.7 when every star of our sample is set to the
    table's magnitudes (a column of its output that is printed for
    information). If the underestimate of the page came from k_transit
    alone, with transits independent of each other, k_transit would be about
    1.05 to 1.3, and the case 1.51 and the limiting case would lie above the
    usual range. But the factor of the page is on the parameters, and errors
    that are correlated between transits raise it without k_transit. The
    second number: the paper averages the residuals of the primary solution
    in time bins of 42 s and finds a scatter of 4.4 and 5.0 microarcsec in
    the two fields of view (aa62345, p. 38), from 2577 residuals per bin in
    the mean and against a formal uncertainty of about 3.2 microarcsec. The
    part common to a transit would be 46 and 44 microarcsec at G = 10 and 11
    in the case 1.51, and 99 microarcsec at G = 10 in the limiting case. An
    error of that size cannot be shared by all the sources that cross a
    field of view in the same 42 s. It could be particular to the source or
    to its transit, or shared by a part of those sources (one CCD row, one
    gate or magnitude class), which an average over all of them limits less.
    That narrows the cases. It does not exclude them.

For Sections 10 and 13: these seven pages are read. Of Chapter 4 we have now
read them and, on 2026-12-02, Doc 4.1.6, 4.4.4 and 4.4.9. The rest of the
chapter is unread. The keyword search of item 3 is not a reading. Of the
pages it searches, this paragraph does not name Doc 11.2.1 to 11.2.5, which
were read on 2026-12-02 (Sections 3.2 and 3.3), and the three pages of the
data model, of which we have read the entries that this file names and the
contexts that the search prints, not the whole pages. The page of the data
model of DR3 that item 3 names is not in the manifest; its address, its
download time and its checksum are in that item.

Corrections to this addition are made as further dated additions below it.

## Addition of 2026-12-03 (afternoon): two options of the acceleration fit, and the column astrometric_sigma5d_max

The text above this line is as committed in cc1a617 (2026-12-03, 10:18 UTC).
This addition is committed together with the second version of the script it
serves, and the commit carries its time.

The addition above names two things as owed before the counting rule. Its
item 3 asks for an option for the other reading of where the ten-parameter
fit takes its excess noise and its weights from, with a regression against
the present mode. Its item 6 asks for the five-dimensional quantity
astrometric_sigma5d_max, and for the printed scaling of the first five of
the nine dimensions as an option. Both are now in the script
([calcs/dr4_t0_accel.py](calcs/dr4_t0_accel.py), second version), and
Sections 10 and 11 of its output
([data/dr4_t0_accel.txt](data/dr4_t0_accel.txt)) hold their checks. While
writing them we found that item 6 had read one sentence of the
documentation wrongly. Item 3 below corrects it.

What was read for it. No page of the DR4 documentation was downloaded. Read
again at the saved pages: the passages of Doc 4.4.3 and Doc 4.4.9 on
astrometric_sigma5d_max and on the delivery criteria, the entry
astrometric_sigma5d_max of the data model of all_source_astrometry, and the
list of inputs of the binary pipeline on the page Doc 11.2.2 (Section 3.2).
One more page of the data model of Gaia DR3 was downloaded, that of
gaia_source, and one entry of it was read (item 5 gives its address, its
download time and its checksum; the page is not in the manifest). Three
older papers were read in part: Lindegren et al. (2018) on the astrometric
solution of DR2, Lindegren et al. (2021) on that of EDR3, and Lindegren et
al. (2012), to which the paper on the DR4 solution refers for the first step
of its procedure (item 1). The addition of the same afternoon to
DR4-T0-PAPERS.md reports them and holds the quotations. The EDR3 values that
Section 11 of the output compares with are columns of the catalogue file
from which the sample was drawn (data/edr3_binaries.fits.gz, El-Badry et al.
2021, which carries the EDR3 astrometry of both stars of every pair). They
are not the result of a query. No DR4 table has been queried, row counts
included.

What binds is unchanged: the plan does not read Test 0 as a rate unless the
detection efficiency exceeds a floor, and it has that floor fixed in the
counting rule (Section 12.1 quotes the plan). The counting rule is not
written. So the second version, like the first, computes no efficiency and
runs nothing on the companions of our model. Its new checks run on single
stars: with noise in Section 10 (in check 10e with one displaced transit),
and in Section 11 on covariances alone, the published ones of EDR3 (check
11a) and those of the forecast scans (checks 11b and 11c). One check (10b)
adds an acceleration and a jerk drawn at random to half of its stars, to
test the algebra. It prints differences between two computations of the same
numbers and four counts: the stars on which the iteration downweights no
transit (197), how many of these carry a signal (5), the transits rejected
on them (0), and the stars on which the two modes agree about the acceptance
of the five-parameter fit (400 of 400). The new sections print no share of
accepted solutions for a star with a signal. Of the single stars, check 11b
states that all pass two geometric criteria (item 4). On stars with a signal
the two readings of item 1 are compared in one place only, part (v) of check
10b: the five-parameter fit, in which they are one computation. The script
fixes the value of no option: the counting rule says which are computed.

The runs. The pass conditions of the new checks were written into the script
before the first run of each (our statement: script and output enter the
repository together, so the repository cannot show it). The second version
was run five times, and the fifth run is the record. The first run (started
16:23 UTC) printed 21 of 23 checks passed. While writing this addition we
saw that none of its checks rejected a transit under the new option, so that
the path which takes the rejected transits from the six-parameter fit had
run without a test. Check 10e was added with its condition, and the second
run (started 16:54 UTC) printed 22 of 24. Two fresh readers then read that
output, the script and the drafts of this addition and of the one to
DR4-T0-PAPERS.md, with 13 and 12 findings. Each finding was checked in the
code or at the saved pages before it was adopted; numbers that a reader had
computed and no script of ours prints were not adopted. The third run (18:14
to 18:16 UTC) followed from them and printed 22 of 24. A third fresh reader
then read its output, the script and the two additions as they then stood,
and returned 13 points: one sentence that was false as worded and stood in
the output too, ten points on sentences that were loose, incomplete or
referred to the wrong place, one on format, and one note without an error.
They were checked in the same way before adoption, and the fourth run (19:43
to 19:45 UTC) followed and printed 22 of 24. A fourth fresh reader then
checked the sentences changed after the third read, in the two additions and
in the output, against the script, the output and the saved pages: 44
claims, of which it found one false as worded, three looser than their
source and four that it had no means to check (the times of the runs, the
count of the third reader's points, that a sweep was ours, and the outputs
of the earlier runs, which are not kept in the repository). It also named a
reference that could be read two ways and two line breaks that could be read
as list markers. Each finding was checked in the code or at the saved pages
before it was adopted. The fifth run (20:18 to 20:20 UTC) followed from the
false sentence: 22 of 24 checks pass. The two that fail are 4b and 4c of the
first version, with their bands unchanged (item 11 of the addition above).

What the third run changed stands in the header of the output. In the text:
the closing lines of check 10c had said that nothing is compared between the
two modes on stars with a signal, which was false as worded (part (v) of
check 10b compares them there); the head of Section 10 and the text of check
10a were made exact; lines under checks 10b and 10e now say what those
checks do not test. In the code: check 10d counts its rejected transits, and
seven checks that keep the largest of many differences (2, 3, 6, 8, 10b, 10c
and 10d) now count a difference that is not a number as infinite, where a
running maximum would have dropped it (for three comparisons inside check
10b that was not yet so: the paragraph on the fifth run below). No pass
condition was changed. Compared line by line with the output of the second
run, that of the third differs in the header, in the head of Section 10, in
the text of the lines of checks 10a and 10b, and in information lines under
checks 10b, 10c, 10d and 10e; no number that was printed before has changed.

What the fourth run changed stands there too. In the text: the last sentence
under check 10b had said that parts (iv) and (v) of the check run on all 400
stars, which was false of part (iv) (item 1 says what each part covers); the
header's sentence on the change to the outlier emulation now names an
assertion that was added with it; the text of check 10a names the new
passage of the header. In the code: check 1b keeps the largest of many
differences too and is now guarded like the seven. By our own sweep of the
script after the third read, these eight are the checks whose pass condition
rests on a running maximum of many differences. This paragraph went on to
say that the other maxima of the script feed printed numbers only, which was
false of three comparisons inside check 10b (the next paragraph). Check 10b
counts the stars with a signal among those of its part (iv). The outlier
emulation stops the run if its factors do not stand still within its limit
of 200 passes, where before it would have returned the result of the last
pass without a word; the output now prints its calls, 7,397 in the run, each
settled within the limit, the longest in 39 passes. No pass condition was
changed. Compared line by line with the output of the third run, that of the
fourth differs in the header (one sentence changed, one passage added), in
the text of check 10a, in the last sentence under check 10b, and in two new
lines under check 10e; no number that was printed before has changed.

What the fifth run changed stands there as well. The fourth reader found
that in parts (iii), (iv) and (v) of check 10b the script took the larger of
two to five differences with Python's own max before the guard saw the
result. That max drops a value that is not a number unless it stands first,
so the guard could not see one there, and the header of the output and the
two paragraphs above had said too much of check 10b. Each of these
differences now passes the guard by itself, and the reference value of the
significance in part (i) is formed with a maximum that keeps such a value.
We then read the pass conditions of all 24 checks for the same fault. A
condition that compares a value with a tolerance or a band fails on a value
that is not a number, and the check fails with it. We found two more places
where that does not hold. The tail shares of checks 5 and 8 are counted with
a comparison, which such a value fails without a word: it would lower a
share and stop nothing. The noise-only runs behind the two checks now stop
the run if a fit returns such a value, and they did not stop. And check 11c
takes its median over the stars that have an emulated value; it counts the
others as outside its band and prints their number, 0 in this run. No pass
condition was changed. Compared line by line with the output of the fourth
run, that of the fifth differs in ten new lines of the header and in the
text of check 10a; no number that was printed before has changed. Left as
they are, and owed an assertion before the script runs on anything but its
checks: one line of the outlier emulation, and one line each in the
references written out by hand for checks 10b and 10e, take the larger of a
floor and a computed variance or variance factor with the same max, the
floor first, so that a computed value that is not a number would be replaced
by the floor; and the solver of Kepler's equation leaves its loop after 200
passes without a word, whether it has converged or not.

The 248 lines of the first version are unchanged through all five runs:
check 10a compares their SHA-256 with that of the same lines of the output
of cc1a617, and it passed in each run. Against the first version the
arithmetic of one line of the outlier emulation was changed, with one new
argument of its function, as the header of the output says: where the noise
enters the sum of squared residuals by its mean, the iteration now adds the
expected noise of the transit means, which it had left out. No check of the
first version runs that combination, and with drawn noise the added term is
zero. Two assertions were added to the same function and change no number:
it stops the run if the iteration has no degrees of freedom left (second
version) and if its factors do not stand still within the limit (fourth
run). The assertion of the fifth run stands in the noise-only runs and
changes no number either. The third reader read the changes of the third
run, and both additions as they stood after the first two reads. The fourth
reader checked the changes of the fourth run and the sentences of both
additions that were changed after the third read. The changes of the fifth
run, and the corrections made to this addition and to the one to
DR4-T0-PAPERS.md after the fourth read, were checked by us in the code, in
the output and at the saved pages, and were not read again by a fresh
reader.

A point marked Open is a choice that the counting rule has to settle or to
carry as an option.

1. The option exnoise, with the values 'own' and 'six' (owed by item 3 of
   the addition above). In the script the excess noise of a source is one
   factor on the assumed variance of every observation of the source. All
   CCD observations of a star have the same assumed scatter there, so a
   noise added in quadrature to each of them is such a factor. It does not
   change the fitted parameters. It multiplies the covariance where the
   delivery criteria of Doc 4.4.9 are evaluated: the significance of the
   acceleration or the jerk against 3, the parallax over its uncertainty
   against 20, and the longest axis of the error ellipsoid against 100 mas.
   With the default values of the other options the goodness of fit and the
   significance and parallax uncertainty of the binary pipeline's criteria
   do not hold the factor; the two values of exnoise can differ in them only
   through the transits that each rejects. Under 'own', which is the first
   version and our reading, the factor is the larger of 1 and the chi-square
   of the ten-parameter fit over its degrees of freedom, both counted on CCD
   observations. Under 'six', the other reading, it comes from a fit of the
   five astrometric parameters and the constant column to the same transits,
   and the ten-parameter fit takes it over unchanged: the three steps of the
   paper on the astrometric solution (aa62345, p. 15) with the ten-parameter
   fit as the third. With the outlier rule on (outlier='agis') the fit that
   exnoise names is also the one whose iteration decides which transits are
   rejected. Under 'own' the factor is then computed from the final fit,
   after the weights have become 1 or 0. Under 'six' it keeps the value on
   which the iteration with continuous weights ended, as the third step
   says. The emulation works on transit means, as in the first version: a
   rejected transit loses all its CCD observations, where the solution
   rejects single observations. Under 'six' the scatter inside the transits
   enters by its expectation, and the script refuses the combination with
   within='drawn'.

   Four checks, all passed. Check 10b, the algebra: on 400 stars with a
   noise of twice the assumed scatter in the transit means, 200 of them with
   an acceleration and a jerk, the numbers of the option equal a fit written
   out by hand. The largest relative difference of the 13 printed
   comparisons is 7.0e-12 (condition: at most 1e-8, two arithmetic forms of
   one computation). Two of the 13 are no independent tests, as the output
   says: one says the same as another wherever there is excess noise, and
   one compares two outputs of one line of the code. The ten-parameter step
   of the fit written out by hand uses the script's own weighted least
   squares; its six-parameter step does not. The same check compares the
   direct form with the iteration of the outlier emulation (its part (iv))
   and, in its part (v), the five-parameter fit, in which the two values of
   exnoise are one fit. Part (v) runs on all 400 stars, those with a signal
   included. Part (iv) runs only on the stars on which the iteration
   downweights no transit: 197 of the 400, of which 5 carry a signal.

   Check 10c, the regression that item 3 asked for: 2,000 single stars with
   noise as assumed, the outlier rule on, 'own' against 'six'. The tolerance
   (1e-12, relative) and the values of the other options (the outlier rule
   on, within='expected') were fixed with the option, before its first run.
   On the 1,007 stars for which neither mode finds excess noise or rejects
   a transit, every compared number is identical: parameters, covariance,
   goodness of fit, 14 other numbers, the scalings and the four ellipsoid
   axes (largest relative difference 0), the used transits and 8 flags and
   counts. The condition asked for at least 400 such stars. On the other
   993 stars a mode finds excess noise: the present mode alone on 65, 'six'
   alone on 49, both on 879. With noise as assumed the chi-square exceeds
   its degrees of freedom on about half the stars by chance, which is all
   that this excess noise is. Over the 2,000 stars the variance factor of
   'six' over that of the present mode has the median 1.0000 and lies
   between 0.9909 and 1.0320. No transit was rejected in either mode on any
   of the 2,000 stars, so the second condition of the identity point
   excluded no star. The output gives the reason: the emulation takes the
   weight of a transit from the residual of its mean over the scatter of
   one CCD observation, so the mean of nine observations would have to lie
   6 of its own standard deviations off to be downweighted and more than 14
   to be rejected. That comes from working on transit means: the solution
   itself weights each CCD observation by its own residual. What the check
   shows: the new option is the present mode where the two readings
   coincide. By the code this is an identity: the modes differ only through
   the excess noise and the rejected transits, and the selection of the
   stars fixes both, so three of the compared items (the variance factor,
   the count of rejected transits and the scaling by the excess noise) are
   equal by the selection itself. The check confirms that nothing else in
   the fit depends on the mode. It shows nothing about the stars on which
   the readings differ, and it does not show which reading is DR4's.

   Check 10d, the expectation: with a noise of twice the assumed one in the
   transit means and the scatter inside the transits as assumed, the
   variance factor less 1 should be 3 (N - k)/(n - k), for N transits, n
   CCD observations and k fitted parameters (6 under 'six', 10 under
   'own'). With the noise entering by its mean the script gives this to
   2.2e-15 (300 stars, both modes, with and without the outlier rule;
   condition: at most 1e-9). With the noise drawn (2,000 stars, 'six') the
   mean of found over expected is 0.9972 +- 0.0049 (condition: within 4
   standard errors of 1). No transit was rejected under 'six' in either
   part of this check, and the variance factor of 'six' was at its floor of
   1 for none of the 2,000 stars.

   Check 10e, added after the first run: the case of check 7c under the new
   option. One transit is displaced by 10 times the scatter of a CCD
   observation, on 300 stars brighter than G = 13, with the outlier rule on
   and exnoise='six', so that the six-parameter fit has to find the transit.
   On 300 of 300 stars that transit and no other is removed, the ten
   parameters equal those of a fit without it (largest difference 5.6e-13;
   condition: at most 1e-9) and the excess noise equals that of the first
   step written out by hand (largest relative difference 2.1e-13; condition:
   at most 1e-8). The variance factor on these stars has the median 1.0471
   and lies between 1.0000 and 1.1465. It is that of the first step, in
   which the displaced transit still has a weight (below 0.2) and adds its
   weighted residual to the sum of squared residuals, while the degrees of
   freedom leave it out. That is the recipe of Lindegren et al. (2012),
   Section 5.1.2, to which the paper on the DR4 solution refers for that
   step (item 9 of the addition of the same afternoon to DR4-T0-PAPERS.md
   quotes it): the sum runs over all observations with their downweighting
   factors, and the degrees of freedom do not count the observations with a
   factor below 0.2. So under 'six' with the outlier rule on, the excess
   noise carries a share of the outlier itself, and that factor enters the
   three delivery criteria named above. The emulation differs from that
   paper in three ways: it works on transit means, it starts the factors
   from 1 where the paper starts them from a robust scale of the first
   residuals, and it iterates until the factors stand still where the paper
   finds four iterations typically sufficient (the function stops the run if
   they do not within 200 passes; in the record run it was called 7,397
   times, over checks 7c and 10b to 10e, and settled every time, in at most
   39 passes). (The six parameters, where the paper of 2012 has five, are
   DR4's own.) The step written out by hand follows the same recipe, so
   check 10e tests that the script keeps the value of the first step, not
   the recipe. The present mode takes its factor from the final fit, without
   the transit. The two factors are not compared. No check compares the two
   modes on a star with a rejected transit.

   What the checks of this item do not reach, as far as the code and the
   output show. The floor of 1 on the variance factor in the direct form of
   'six' (without the outlier rule): check 10d finds it reached for none of
   its 2,000 stars, and no other check prints whether it is reached. Inside
   the iteration of the outlier rule the same floor is reached in check
   10c, on the 1,072 stars for which 'six' finds no excess noise (1,007 and
   65). The term that the second version added to the iteration is tested
   in one case, the first part of check 10d, where the residuals are zero
   and all weights are 1. Under 'six' with excess noise, the three numbers
   from which the delivery criteria are formed (the significance, the
   parallax over its uncertainty, and the longest axis with the printed
   scaling of item 4) are compared with the fit written out by hand in
   check 10b. The flags formed from them, the flag of the validity criteria
   and two older variants of the longest axis are compared between the two
   modes only, in check 10c, where the modes are one computation; the
   acceptance of the five-parameter fit is compared between the modes
   (check 10b) and stated for single stars (check 11b). No check holds a
   flag against a decision written out by hand under the new option. The
   option of item 2 is tested with the default scaling of the covariance
   and with none, not with the script's four other scalings, and with the
   default form of the goodness of fit only.

   Open, as before: which of the two readings is DR4's. What item 3 of the
   addition above says about directions stands as it is, and nothing was
   computed for it.
2. The option gofnoise, with the values 'assumed' and 'source'. The first
   paragraph of item 3 of the addition above closes with two cases for the
   sum behind the goodness of fit of the acceleration table: formed like the
   chi-square of the main source table, without the excess noise of the
   source, or with that excess noise inside the uncertainty. 'assumed' is
   the first case, the computation of the first version and our reading.
   Under 'source' the chi-square is divided by the variance factor of
   item 1. Check 10b holds the option against the statements of its comment
   in the script, for both values of exnoise: the parameters and their
   covariance do not change, and with the default scaling, which corrects
   the covariance to a goodness of fit of zero, the significance and the
   parallax uncertainty of the binary pipeline's criteria do not change
   either (largest relative difference 3.1e-16). What changes is the
   goodness of fit itself. The factor is at least 1, so for the same value
   of exnoise the goodness of fit under 'source' is never higher than under
   'assumed', and a solution stays below its ceiling of 25 (the table of
   Section 3.3) at least as often. That is the direction, from the code. Its
   size for a star with a companion is not computed. Open: which case is
   DR4's.
3. astrometric_sigma5d_max: a correction of item 6 of the addition above,
   and the quantity as code. Item 6 quoted the sentence of Doc 4.4.3 that
   states T (it stands in subsection 4.4.3.1 of that page, on the acceptance
   criteria; we keep the number of the page as the tag) and read its first
   words, 'The latter', as the quantity for the position. It concluded that
   the page attaches its number to the quantity for the position, and called
   it our reading that the T inside the five-dimensional formula is the same
   T. Further down it said the same of the twin sentence of the paper. We
   withdraw these sentences. The passage opens: "The decision whether a
   converged secondary solution is accepted as a six-parameter solution
   depends on two quantities: Nvpu and σ5d, max." (Doc 4.4.3) The next
   sentence but one defines the two in that order, the number of visibility
   periods first and astrometric_sigma5d_max second, the second as the
   five-dimensional equivalent of the quantity for the position. Then comes
   the sentence with T. Of the two quantities that the passage sets out to
   define, the latter is astrometric_sigma5d_max. By grammar alone the two
   words could also point to the quantity named last before them, the one
   for the position, which is how item 6 took them. Four things decide
   against that. First, the subject of the passage, as just said. Second,
   the formula. The twin sentence of the paper cites Section 4.3 of
   Lindegren et al. (2018), and Section 4.4 of the paper of 2021 points to
   the same place (the page itself cites Section 4.3 of the paper of 2021;
   the next paragraph says what that citation holds). Section 4.3 of the
   paper of 2018 defines the five-dimensional quantity, with the time
   coverage T in its scaling, while the ellipse of the position (Appendix B
   of the same paper) is formed from the variances and the covariance of the
   two position components and holds no time coverage. A T can enter the
   five-dimensional quantity alone. Third, in the paper on the EDR3 solution
   the quantity for the position has a sentence and a reference of its own,
   and the clause with T stands in the next sentence, whose subject is
   astrometric_sigma5d_max (all three passages are quoted in the addition of
   the same afternoon to DR4-T0-PAPERS.md). Fourth, the computation: check
   11a below reproduces the published EDR3 column with the T of that
   sentence inside the five-dimensional formula. So the number of Doc 4.4.3,
   5.49076 yr, and the shorter span in the twin sentence of the paper
   (aa62345, p. 19) are both stated of astrometric_sigma5d_max itself. What
   stays open is which of the two the catalogue used. Four more sentences of
   item 6 are out of date. It says that Lindegren et al. (2021) is not in
   the folder and was not read: the paper is still not in the folder, and it
   has now been read in part, in a rendering (the papers addition of the
   same afternoon). It says that the script does not compute the
   five-dimensional quantity, and names that quantity and the printed
   scaling as owed before the counting rule: the script computes both now
   (this item and item 4). And where it says that the script's two scalings
   of the longest axis are both not the printed one, the script now has the
   printed one as well. The line of LOG.md of the morning repeats the
   withdrawn reading; the line of this commit says so.

   The page cites Section 4.3 of Lindegren et al. (2021) for the
   calculation. In the rendering of that paper that we read, Section 4.3 is
   the section on the secondary solutions, and a search of the whole text
   for the words singular value, tolerant of line breaks, finds nothing.
   Its Section 4.4 points to Section 4.3 of the paper of 2018, where the
   formula stands, and the DR4 paper cites 2018 as well. We read the page's
   citation as that section (our inference). The entry of the data model
   repeats the sentences of the 2018 paper with small changes and gives no
   number for T: the scaling matrix has the elements 1, 1, sin 45 degrees,
   T/2 and T/2, "and T the time coverage of the data used in the solution."
   (data model, all_source_astrometry) In the script this is sigma_max():
   the square root of the largest singular value of S C S, with C the
   covariance of the five astrometric parameters and S that matrix.

   Check 11a (passed): the formula on the published EDR3 uncertainties and
   correlations of the 28,142 stars, with the T that the EDR3 paper prints,
   2.76383 yr, against the published EDR3 column. The median of the
   absolute deviation of the ratio from 1 is 6.7e-7 (condition: at most
   1e-4). The share of the stars within 1e-3 is printed as 100.00%
   (condition: at least 99%), and the largest deviation is 1.4e-3. Of the
   stars, 1,575 have a six-parameter solution in EDR3
   (astrometric_params_solved = 95). For them the script takes the same
   five uncertainties and ten correlations, which leaves out the row and
   the column of the pseudocolour, and the median deviation is 6.5e-6. That
   is how we read the sentence of the DR4 page: "Note that the calculation
   of σ5d, max ignores the uncertainty of the pseudocolour." (Doc 4.4.3)
   With the T of DR2 instead (1.75115 yr) the ratio to the published column
   has the median 0.6713 (from 0.6336 to 0.9684): a wrong T shows.

   What T is. In both earlier releases the printed T is the interval of the
   astrometric solution, in revolutions of six hours, over the 1461
   revolutions of a year: (3750.56 - 1192.13)/1461 = 1.75115 yr for DR2 and
   (5230.09 - 1192.13)/1461 = 2.76383 yr for EDR3, each equal to the printed
   value in all five decimals (the intervals are quoted in the papers
   addition). For DR4 the same rule gives (9100.29 - 1389.11)/1461 = 5.27802
   yr, which is the 5.28 yr of the paper. The number of Doc 4.4.3, 5.49076
   yr, is 8022.0 revolutions or 2005.5 days, the length of the whole data
   collection. The words of the page do not fit its number: it states T "for
   the time coverage of the data used in the Gaia DR4 astrometric solution."
   (Doc 4.4.3) By the paper the data used in the astrometric solution are
   the shorter span, 5.28 yr of the 5.49 yr of data collection (item 5 of
   the papers addition quotes the sentence). So on the page the wording and
   the number disagree. The paper is plainer: its twin sentence puts its own
   symbol for the shorter span into the calculation, as the time coverage of
   the data used in the astrometric solution of DR4 (aa62345, p. 19; the
   symbol is introduced on p. 3, directly after the sentence that gives the
   data for the astrometry as 1927.8 days or 5.28 yr). So the paper states
   the shorter span for this T, in years to two decimals and in days to one.
   The value 5.27802 yr is ours, formed by the rule of the two earlier
   releases, and that the number of the page is the wrong one of the two is
   our inference: neither source says so. Both values stay options of the
   script (T_COVER). The two differ by 4.03%. On the forecast scans of DR4
   the two five-dimensional rows of the table of item 4 show them: 0.0149
   against 0.0155 mas in the median, 0.1141 against 0.1185 mas for the
   largest value. On the EDR3 covariances of our stars a T longer by that
   much changes the value by 3.88% in the median (the logarithmic derivative
   of the value by T has the median 0.963 and lies between 0.301 and 1.000),
   against a reproduction of the EDR3 column to 6.7e-7. The same computation
   from the uncertainties and correlations that DR4 publishes could
   therefore tell the two values apart, if it reproduces the column as
   closely. That is a DR4 query and comes after the rule is public. Open
   until then: the value of T.
4. The nine-dimensional quantity with the printed scaling. "Maximum
   semi-axis of the 9-dimensional error ellipsoid <100 mas: This criterion
   eliminates a variety of peculiar cases." (Doc 4.4.9) The list of inputs
   of the binary pipeline words the same criterion with the name of the
   column, astrometric_sigma5d_max below 100 mas (Doc 11.2.2), which agrees
   with the data model's statement that for a ten-parameter solution the
   column holds the nine-dimensional quantity (item 6 of the addition
   above). A scaling is printed for the five-parameter matrix alone. The
   second version computes the longest axis with the printed scaling on the
   first five dimensions, under both values of T, and with two scalings of
   our own on the four dimensions of acceleration and jerk: 'unit' leaves
   them in mas and years, and 'span' multiplies each by the displacement
   that a unit of it produces at half the time coverage from the reference
   epoch, which is what T/2 is for the proper motion. Check 11b (passed)
   runs all 28,142 stars as single stars with the forecast scans, the
   default noise and no excess noise, and asks that every star under every
   variant has the five-dimensional value below 50 mas with at least 8
   visibility periods (the acceptance of the six-parameter solution, Doc
   4.4.3) and the nine-dimensional value below 100 mas. Median and largest
   value over the stars, in mas:

   ```
   five dimensions, T = 5.27802 yr            0.0149   0.1141
   five dimensions, T = 5.49076 yr            0.0155   0.1185
   nine dimensions, T = 5.27802 yr, 'unit'    0.0205   0.2080
   nine dimensions, T = 5.27802 yr, 'span'    0.0271   0.2734
   nine dimensions, T = 5.49076 yr, 'unit'    0.0206   0.2126
   nine dimensions, T = 5.49076 yr, 'span'    0.0330   0.3139
   ```

   The smallest number of forecast visibility periods is 23. The excess
   noise multiplies these values by the square root of its variance factor,
   and the largest nine-dimensional value would reach 100 mas at a factor
   of 1.0e5. So under each variant the criterion does not bind for a single
   star of this sample. What it does for a star with a companion is not
   computed. The values of 0.181 and 0.220 mas in item 6 of the addition
   above are two other variants, without the printed scaling; the script
   still computes them. Open, as in item 6: how DR4 scaled the dimensions
   of acceleration and jerk.
5. A third forecast of the EDR3 scans, and check 11c. Of the three checks of
   Section 11, check 11c is the one whose condition holds our forecast of
   the scans against a published value (check 11a uses the published
   covariances alone, and check 11b holds the forecast scans of DR4 against
   the criteria, not against a published value). Under it the output prints
   three more comparisons of that kind, which carry no condition: the
   columns of the transits, the visibility periods and the parallax
   uncertainty in the table below. Its quantity is the ratio of
   astrometric_sigma5d_max to the parallax uncertainty, which does not
   depend on the level of the noise. It is emulated for EDR3, with the
   forecast scans in the interval of EDR3's own astrometric solution
   (revolutions 1192.13 to 5230.09) without the 25 rows of that solution's
   own table of gaps (Table 1 of Lindegren et al. 2021), with five
   parameters, and with the constant column where astrometric_params_solved
   is 95. All 25 rows are taken as gaps, which the notes of the table do not
   say of every row. Emulated over published, the ratio has the median
   0.9961 (condition: 0.95 to 1.05) and lies within 0.90 to 1.10 for 69.3%
   of the 28,142 stars (condition: at least 68%). The check passed, the
   second condition by 1.3 percentage points: the median of this one ratio
   is right to 0.4%, and for three stars in ten the emulated ratio differs
   from the published one by more than 10%. We have not looked for the cause
   of that scatter.

   This forecast is a third variant beside the two of the scan forecast
   (calcs/dr4_t0_scans.py, [data/dr4_t0_scans.txt](data/dr4_t0_scans.txt)),
   on which Section 4 of the output rests for our own stars. Neither of
   those two was like for like. Their window began with the nominal
   observations (revolution 1078.38), and they removed the gaps of the DR4
   list. The first kept the first two rows of that list as observed
   (revolutions 1078.38 to 1389.11): that counts the weeks before revolution
   1192.13, where the solution of EDR3 begins, and the gap that EDR3's own
   table lists from revolution 1316.49 to 1389.11. The second removed both
   rows, and with them the revolutions 1192.13 to 1316.49, which the
   solution of EDR3 used (its own table of gaps has one row inside that
   stretch, revolutions 1220.4 to 1225.2). Medians in the five magnitude
   bins of the scan forecast: EDR3 over the forecast of the third variant
   for the two counts, EDR3 over emulated for the parallax uncertainty,
   emulated over EDR3 for the ratio of check 11c:

   ```
   G          stars   matched    visibility   parallax      sigma5d_max over
                      transits   periods      uncertainty   parallax uncertainty
   up to 11   7669    0.947      0.967        1.082         1.001
   11 to 13   7481    0.962      1.000        1.111         0.995
   13 to 15   9390    0.967      1.000        1.054         0.994
   15 to 17   3554    0.971      1.000        1.061         0.993
   above 17     48    0.964      0.984        1.022         1.032
   ```

   The emulated parallax uncertainty uses gaiamock's EDR3 scatter of a CCD
   observation and no excess noise. Its column is not part of the check:
   the published uncertainty is 1.022 to 1.111 times the emulated one in
   the median of a bin.

   So in EDR3 the solutions of our stars used 2.9% to 5.3% fewer transits
   than the like-for-like forecast holds, in the median of every bin, and
   the visibility periods agree in the median in three bins of five. The
   scan forecast's ratios for the transits were 0.963 to 1.000 and 1.037 to
   1.076: the third variant lies below both, so its forecast is the highest
   of the three. We have not traced the difference. At several events that
   both lists name, the DR4 list removes a longer stretch than EDR3's own
   table (for example revolutions 1653.8 to 1672.0 against 1653.8 to 1660.0,
   and 1820.9 to 1849.15 against 1820.9 to 1830.0). The ratio of the
   transits rises over the first four bins and is lower in the last, of 48
   stars, than in the fourth. That amends the sentence of the output's
   Section 4 that neither ratio falls from one bin to the next: it holds for
   the two variants it was written about, and not for the third. We state no
   cause for the missing 2.9% to 5.3%. The column is
   astrometric_matched_transits, and the output's Section 4 says that its
   EDR3 definition was not read again. It is read now: the data model of DR3
   for gaia_source defines the column as the number of field-of-view
   transits matched to the source, counting only the transits that contain
   CCD observations actually used to compute the astrometric solution, and
   says that the number is never larger than matched_transits, the
   difference being the transits not used because of bad data or excluded
   time intervals (our paraphrase; the page
   gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html,
   downloaded on 2026-12-03 at 15:14 UTC, 270,358 bytes, sha256 of the saved
   page 800bf953fa4d5b63c4f7dabe024753eb4fc987833b6265e57ec5030d9d558c0c; of
   that page we read this entry and no more). The page is DR3's and the
   table read is EDR3's; the DR4 paper gives the astrometric solution of DR3
   the 2.76 yr that the EDR3 paper gives its own, and we take the definition
   to hold for the EDR3 column. So the column counts used transits, and a
   forecast counts all transits that the scanning law brings: a ratio below
   1 is what the definition allows. Whether DR4 loses the same share on our
   stars cannot be told from EDR3. The output's Section 4 also says of the
   first weeks of the mission that the DR4 solution leaves them out and EDR3
   may have used them. As said above, what those two variants keep or remove
   is the revolutions 1078.38 to 1389.11. Of these the interval of the EDR3
   solution holds only the revolutions 1192.13 to 1316.49, less the one gap
   row named above: it begins at 1192.13 (items 5 and 6 of the papers
   addition), and its table of gaps removes 1316.49 to 1389.11. Neither
   addition quotes that row of the table: it stands in Table 1 of the saved
   rendering of Lindegren et al. (2021), as 1316.490 to 1389.113, and in the
   script's list E3_GAPS. Item 5 of the papers addition quotes the same
   interval from the paper of 2018, as a gap of the solution of DR2. The
   lines of the first version are not rewritten; the third variant stands in
   the lines of check 11c.

One sentence on what was not done: the limit of 5% on the observations
discarded as outliers, which the header of the script names as the one
choice that is still no option, was not owed before the rule. Whether it
becomes an option is for the counting rule.

For Sections 10 and 13: no page of the DR4 documentation was added by this
addition. The page of the data model of DR3 that item 5 names is not in the
manifest; its address, its download time and its checksum are in that item.
The three older papers are listed in the addition of the same afternoon to
DR4-T0-PAPERS.md.

Corrections to this addition are made as further dated additions below it.
