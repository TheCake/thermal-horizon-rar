# The pairs after test WB5: their noise measured directly, and their velocities read against Newton

Plan, written and published before the measurements it describes. 2026-12-22.

## Status and terms

This is descriptive work on wide binary stars whose velocities are already read. The pairs are the
38,727 pairs of the registered test WB5 (PREREG-DR4-WB5.md, read on 2026-12-21): 27,379 at projected
separation 0.2 to 2 kAU ("close") and 11,348 at 2 to 50 kAU ("wide", in the bins 2 to 6, 6 to 20 and
20 to 50 kAU), from the catalogue of El-Badry, Rix and Heintz (2021) with Gaia DR4 proper motions.
"The law" is the modified-inertia law that WB5 tested against Newton. The quality strata Q1 to Q4 are
the quartiles of the larger DR4 ruwe of the two stars, Q1 the cleanest; Q1 and Q2 are called clean.
The scaled velocity v~ of a pair is its relative velocity on the sky divided by sqrt(G M / s), with M
the total mass and s the projected separation, exactly as WB5 computed it.

Nothing here is a test. The outcome of WB5, its record (data/dr4_wb5_read.txt) and the probabilities
that its signed map assigned are not changed by anything found here. A pattern found here is a lead
that would have to be registered and tested on pairs not yet read.

## Why

WB5 found for Newton and against the law at full strength, in every reading and in all 2,000
resamples. But the size of its statistic lies beyond nearly all Newtonian reference skies, and the
look after the read (DR4-WB5-LOOK.md) showed why: the model's noise factor, a multiple of the formal
proper-motion errors, is 6 when fitted to the close pairs alone, 3 when Newton fits all pairs and 0.9
(the lowest value the model has) when the law fits them. A factor of 6 is far above what is known of
Gaia's errors, so on the close pairs the factor stands in for something else, and what it should be
on the wide pairs was never measured. Three steps follow: measure the noise without any model of the
orbits; read the velocities bin by bin with that noise as an input and not as a fitted quantity; then
ask which strength of the law, if any, the bins allow.

## Step N: the noise, measured without dynamics

N-a. Proper motions of the two releases. For each pair, D = (relative proper motion in DR4) minus
(relative proper motion in EDR3), a two-component vector in which the orbital motion cancels (the
orbits take thousands of years and the releases lie a few years apart; the change expected from the
orbit's own acceleration is printed for the closest pairs, and D is given along and across the
separation vector, the component across being free of that acceleration). DR4 contains the
observations of EDR3, so for correct formal errors the covariance of D is C_E - C_D, the EDR3
covariance of the pair minus the DR4 one (correlations between the two components included, the two
stars taken as independent). Printed per slice: the robust width (1.4826 times the median absolute
deviation) of each whitened component, which is 1 if the formal errors are right, its resampling
error, and the share of pairs beyond 3. Slices: angular separation (below 2, 2 to 4, 4 to 10, 10 to
30, above 30 arcseconds); G magnitude of the fainter star (below 13, 13 to 15, 15 to 17, above 17);
both stars brighter than G = 13, both fainter, or one on each side (the reference frame of EDR3 is
known to differ across that magnitude); the four strata; the four separation bins. Pairs for which
C_E - C_D is not positive definite are counted and left out.
What N-a measures: if the true errors are f_E and f_D times the formal ones, the width is
sqrt((f_E^2 - r f_D^2) / (1 - r)), where r, the ratio of the DR4 variance to the EDR3 variance, is
well below 1 and is printed. N-a therefore measures the errors of EDR3, which are the errors behind
the catalogue's own selection, and is nearly blind to those of DR4. A disturbance that is the same in
both releases cancels in D and is not seen.

N-b. Parallaxes of DR4. The two stars of a pair are at one distance to within their separation, so
z = (parallax 1 - parallax 2) / sqrt(error 1 squared + error 2 squared) has unit width if the formal
errors are right. This needs the DR4 parallax errors, which were not fetched so far: one new archive
query on the 77,454 stars already read, in the table and solution the motions came from
(gaiadr4.all_source_astrometry, astro_pipeline = 3), for parallax_error and seven columns that
describe the quality of the images and of the fit (astrometric_excess_noise, ipd_frac_multi_peak,
ipd_gof_harmonic_amplitude, ipd_frac_odd_win, blended_transits, matched_transits,
tentative_parallax_bias). No position, proper motion or radial velocity is fetched. Job ids and
creation times are published with the result.
The true depth of a pair adds to z. The depth ratio of a pair is (p^2 s / 1000) / sqrt(error 1
squared + error 2 squared), with p the mean parallax in milliarcseconds, s the projected separation
in parsec and the errors in milliarcseconds: the parallax difference of two stars whose distances
differ by s, in units of the formal error. The main width is taken on pairs with a depth ratio below
0.3, and the width is also shown in five classes of the ratio. Same slices and the same numbers as
N-a. The catalogue kept only pairs whose EDR3 parallaxes agree; because DR4 contains the EDR3
observations this trims the tails of z slightly (second order for the width), so the share beyond 3
is a lower bound.

N-c. Check of the method: the same parallax statistic on EDR3 values (all on disk). The catalogue
kept only pairs whose EDR3 parallaxes agree within 3 formal errors (6 below 4 arcseconds), so this
distribution is cut there: the width is the robust width corrected for a normal distribution cut at
that point (the correction is computed in the program and printed), and no tail share is quoted. It
is compared with the function of magnitude that the catalogue's paper gives for the inflation of
EDR3 parallax errors of pairs wider than 4 arcseconds (its formula and constants are copied from the
paper into the record). If our width for pairs wider than 4 arcseconds differs from the published
one at the same magnitudes by more than 0.15, the method is not trusted and N-b is reported as not
established.

N-d. Companions that DR4 itself reports. For each star the release names the origin of its adopted
astrometric solution; for part of the stars it is a solution with an acceleration or an orbit, which
means a companion. These flags are on disk. Printed: the share of pairs with a flagged star per
stratum and separation bin, and the widths of N-a and N-b with and without those pairs.

The noise factor that step R uses. For each pair, the N-b width of its angular-separation slice (the
five slices above), measured on the clean strata without flagged pairs. If N-b is not established,
the factor is 1.3 for every pair. The EDR3 errors that enter the selection step of R are multiplied
by the N-a width of the pair's slice in the same way.

Readings fixed now, for the N-b width of clean pairs wider than 4 arcseconds without flags.
(i) At most 1.4: the formal DR4 errors are right to within 40 per cent, and fitted factors of 3 to 12
are not astrometric noise. (ii) Between 1.4 and 2: a moderate inflation, carried into step R as
measured; factors of 3 to 12 are still not explained by it. (iii) 2 or more: the noise is large, and
the fitted factors may be real noise in that proportion. Separately, (iv): if the width below 4
arcseconds exceeds the width above 4 arcseconds by more than 0.3, the errors depend on angular
separation and must not be carried from close pairs to wide ones. N-a and N-b measure different
things (a slope over years, a yearly ellipse); both are printed for the same slices, and a parallax
inflation is carried over to the proper motions as an assumption that the comparison of the two can
weaken but not prove.

## Step E: the eccentricities, from the angles

The angle between the relative velocity and the separation vector on the sky depends on the
eccentricities and on the noise, not on the strength of gravity (for any constant multiple of
Newton's force). Per separation bin, on the main sample of step R, the eccentricity law f(e)
proportional to e^alpha is fitted to the folded angle (0 to 90 degrees) in 18 cells of 5 degrees by
a multinomial likelihood against the reference of step R, alpha from 0 to 3 in steps of 0.1.
Printed: the best alpha per bin, its interval (where ln L lies within 0.5 of its maximum), the
chi-square of the fit in six cells of 15 degrees, and beside it the same fit for the form used in
the tables of WB5 (a power law of index 1.05 plus a share of orbits at eccentricity 0.95 to 0.995,
the share free from 0 to 0.4 in steps of 0.02). The share 0.20 that WB5 held fixed is thereby
compared with the sky.

## Step R: the read

Quantity. Per pair the scaled velocity v~ as WB5 used it, unbinned. Bins of Newtonian internal
acceleration g_N = G M / s^2, with edges in log10 of m/s^2 at -8, -8.5, -9, -9.5, -10, -10.5 and
one bin for everything below; the anchor is everything above -8. A bin with fewer than 200 pairs is
merged with its neighbour toward higher acceleration. The same is done per separation bin, with the
close bin as the anchor. Per bin: the median of ln v~, with the 25th, 75th and 90th percentiles.

Reference. A Newtonian simulation pair by pair: for each real pair (its own mass, projected
separation, distance, formal errors in both releases), Kepler orbits with isotropic orientation and
uniform mean anomaly, the eccentricity law of step E for its separation bin, drawn from a population
with semi-major axes distributed as dN/da proportional to a^-1.6 and conditioned on the pair's
projected separation; then the same geometry terms as the data (the depth of the pair along the
line of sight times its tangential velocity; the radial-velocity term for pairs without a radial
velocity); then DR4 noise from the pair's own formal covariance times the noise factor of step N;
then the catalogue's selection (its cut on the EDR3 proper-motion difference, with EDR3 noise drawn
consistently with the DR4 noise as nested releases require). No table of WB1 to WB5 enters.

Two numbers per bin, where m is the median of ln v~ and gamma = exp[(m_sky - m_ref)_bin -
(m_sky - m_ref)_anchor] is the velocity scale of the bin relative to the anchor (a common error of
the mass scale cancels; Newton gives 1):
- the ceiling: the reference has no hidden companions. A hidden companion adds a velocity that is
  fixed in km/s and therefore larger in scaled units the wider the pair, and it can only add. So this
  gamma is a ceiling for the strength of gravity in the wide bins, up to the contamination of the
  anchor, whose own share of fast pairs is printed.
- the matched estimate: the reference has a share of pairs with a hidden companion, chosen per bin
  so that the reference's share of pairs above v~ = 1.7 equals the observed share. The added
  velocity is a two-dimensional normal whose dispersion per axis is log-uniform between 0.05 and 2
  km/s. This number depends on that shape, which is varied below.

Main sample: clean strata, angular separation above 4 arcseconds, no star with a companion flag of
N-d. No cut is ever made on the relative velocity. Statistical interval: the 16th to 84th percentile
of 2,000 resamples of the pairs, with the 95th percentile beside it. Variants, all in one table:
noise factor times 0.8 and times 1.25; alpha at both ends of its interval, and the tables' form with
share 0.20; separation law a^-1 and a^-2; selection step off; all angular separations; pairs with a
companion flag included; Q1 and Q2 apart; for the matched estimate two further shapes of the added
velocity (log-uniform 0.02 to 5 km/s; log-normal with median 0.5 km/s and width 0.5 dex). The
systematic range of a number is the lowest to the highest value over its variants, quoted beside the
statistical interval and not combined with it.

Gates, on simulated skies (one draw per real pair from the reference at stated true settings, passed
through steps E and R as the sky will be), run and reported before the sky's own gamma is computed.
Each pass mark refers to the median over 200 skies; the scatter is printed.
1a. Newton, true noise 1.25 times the assumed: the ceiling within 0.03 of 1 in every bin.
1b. Newton, true alpha 0.3 above a base of 1.0 (close bin) and 1.3 (wide bins): the ceiling within
    0.03 of 1 in every bin, and the recovered alpha printed against the true one.
1c. Newton, a true companion share of 0.15: the matched estimate within 0.03 of 1 in every bin, and
    the ceiling at least 0.99 in every bin.
2a. No companions, all orbital velocities outside the anchor multiplied by 1.03, 1.05, 1.10, 1.20:
    the ceiling within 0.03 of the injected value.
2b. Companions 0.15 and the same factors: the matched estimate within 0.03 of the injected value.
3.  The reach per bin, for each of the two numbers: the smallest factor from 1.01 to 1.20 that
    exceeds, in 90 per cent of 200 skies, the value that 5 per cent of Newtonian skies exceed.
A gate that fails is reported as failed, with the measured bias, and the corresponding number of the
sky is then given without an interpretation.

Four splits, fixed now, each printed whatever it shows: distance (nearer and farther half); total
mass (lighter and heavier half: an effect of acceleration recurs at different separations for
different masses, an effect of separation does not); Q1 against Q2; the ratio of noise to orbital
speed (lower and upper half).

## Step L: a law

What the law predicts for the same quantity is taken from the tables of WB5 (strengths 0, 0.8 and 1;
they exist per separation bin only). At the settings of Newton's best fit in WB5's first reading
(H0 67.4, as printed in data/dr4_wb5_look.txt), and as a second line at the law's own best fit, the
median of ln v~ in each bin is read from the 20 velocity cells by interpolating the cumulative
distribution linearly in ln v~, and gamma_law = exp[(m_law - m_Newton)_bin - (m_law -
m_Newton)_close bin]. Printed per wide separation bin: the sky's two numbers with their intervals,
1 for Newton, and gamma_law at strengths 0.8 and 1. One further number per bin: the largest strength
the bin allows, defined as the strength at which a straight interpolation through strengths 0, 0.8
and 1 reaches the upper 95 per cent end of the ceiling; if that lies beyond 1 it is reported as
"not bounded below 1". The interpolation is named as such. One figure: gamma against log g_N with
the statistical bars, the systematic range and Newton's line at 1. One further number: the ceiling
for all main-sample pairs below g_N = 1e-10 m/s^2 together, with its 95 per cent upper end. No new
table is built for this step.

A lead, as defined now: the lower 95 per cent end of the matched estimate, taken at its lowest
variant, lies above 1 in every bin below 1e-10 m/s^2, and the matched estimate is above 1 in both
halves of each of the four splits. A bound, as defined now: the upper 95 per cent end of the
ceiling, taken at its highest variant. Anything between the two is reported as undecided.

## What is not done

No registered test, no fit of evidence between hypotheses on these pairs, no new kinematic data, no
change to the tables, programs and records of WB1 to WB5. New programs and records carry the names
calcs/dr4_wx_* and data/dr4_wx_*.

## Dated addition, 2026-12-22, 08:23 UTC: outcome of step N, the law's numbers, changes to step R

Written after step N and before step R is run on the sky. Records: data/dr4_wx_noise_na.txt,
data/dr4_wx_noise_nb.txt, data/dr4_wx_noise_nc.txt, data/dr4_wx_noise_nd.txt,
data/dr4_wx_noise_check.txt, data/dr4_wx_factors.txt, data/dr4_wx_law.txt. The archive query of N-b:
26 jobs on 2026-12-22 from 08:07:49 to 08:21:14 UTC, 77,454 stars, none missing, every returned
parallax equal to the one already on disk; job ids and creation times in data/dr4_wx_pull_jobs.txt.

N-c, the check of the method. On EDR3 values, treated as the catalogue's paper treats them (depth
ratio below 0.05, ruwe below 1.4, a normal distribution cut at 3 fitted by maximum likelihood), the
18,868 pairs wider than 4 arcseconds give a width of 1.192 against 1.071 from the paper's function
(arXiv:2101.05282v3, equation 16). The difference, 0.12, is inside the pass mark of 0.15. It has one
sign at every magnitude (0.00 to 0.19), and the paper's rise near G = 12 to 13 is reproduced (1.41
against 1.22). The method is trusted, with the note that our widths may be high by about 0.1. Two
differences from the paper may contribute: no parallax zero point is applied here, and the ruwe is
DR4's.

N-b, the DR4 parallaxes. Clean pairs without a companion flag, by angular separation: 1.05 below 2
arcseconds (118 pairs), 1.21 at 2 to 4, 1.11 at 4 to 10, 1.08 at 10 to 30, 1.06 above 30. Reading (i)
of the plan applies: the formal DR4 errors of the clean pairs are right to within about 10 per cent,
and fitted factors of 3 to 12 are not astrometric noise. Reading (iv) does not apply to the clean
strata (the slice at 2 to 4 arcseconds exceeds the wider ones by 0.10 to 0.15, below the mark of
0.3). Over all strata the picture is different: 2.06 below 2 arcseconds, 1.65 at 2 to 4, 1.19 above
30; by stratum 1.09, 1.13, 1.54 and 2.35, with 0.5, 1.4, 7.3 and 23 per cent of pairs beyond 3. Pairs
whose stars have no astrometric excess noise give 1.08, pairs with more than 0.2 mas give 2.08.

N-a, the proper motions of the two releases. The variance ratio r has a median of 0.119. For clean
pairs without a companion flag the width is 1.42 to 1.50 in every slice of angular separation: the
EDR3 errors of the relative proper motion are too small by a factor of about 1.4. By stratum (all
pairs, component along the separation) the widths are 1.38, 1.43, 1.92 and 4.51, and the shares
beyond 3 are 5.8, 7.0, 18 and 51 per cent. A normal distribution of width 1.4 has 3.2 per cent beyond
3, so even in the cleanest stratum a few per cent of the pairs changed their relative motion between
the releases by more than noise explains, and in the least clean stratum half of them did. Pairs
with one star on each side of G = 13 (wider than 4 arcseconds, no flag) have widths of 2.00 and
2.11 against 1.30 and 1.34 for pairs with both stars fainter: the difference of the EDR3 reference
frame across that magnitude is visible in the relative motions of pairs. The chi-square of D exceeds
the value that a normal vector exceeds in 0.27 per cent of cases for 12,148 of 38,010 pairs (8.5 to
14.6 per cent in the clean strata, 30 to 75 per cent in the other two), and for 1,741 of the 15,555
pairs of step R's main sample.

N-d, the companions DR4 reports. 5,449 of the 38,727 pairs (14.1 per cent) contain a star whose
adopted DR4 solution is one with an acceleration or an orbit: 1.2, 4.7, 19.9 and 30.4 per cent by
stratum.

What step N says. On the clean pairs the measurement noise of DR4 is the formal noise to within
about 10 per cent. In scaled units the formal error per axis has medians of 0.011, 0.023, 0.039 and
0.062 in the four separation bins, a few per cent of the orbital speed. The factor of 3 to 6 that
the model of WB1 to WB5 fitted is therefore not measurement noise. What does change between the
releases, in several per cent of the clean pairs and in half of the least clean ones, is the motion
itself, as hidden companions make it change.

The law's numbers for step L (data/dr4_wx_law.txt, from the tables alone). At the settings of
Newton's best fit, the law at strength 1 gives gamma_law = 1.048, 1.105 and 1.084 in the bins 2 to
6, 6 to 20 and 20 to 50 kAU (clean strata pooled), and at strength 0.8 it gives 1.039, 1.087 and
1.071; at the law's own best fit 1.050, 1.112, 1.104 and 1.039, 1.090, 1.087. The response is not
linear in strength (0.8 gives 80 to 85 per cent of the shift), so the "largest strength allowed" of
step L is approximate, as an interpolation is.

Three changes to step R, made now. None uses the velocities of the sky.
1. Beside every gamma, the offset m_sky - m_ref of the bin and of the anchor is printed, for both
   references. Reason: a hidden companion whose added velocity is comparable with the orbital speed
   of a close pair survives the catalogue's cut in the close bin, while in the wide bins the same
   velocity puts the pair beyond the cut. Such companions therefore raise the anchor more than the
   wide bins, which lowers every gamma. The plan's sentence that the first number is a ceiling holds
   only as far as the anchor is clean, and the anchor's own offset and matched share are the check
   on that.
2. One more variant: without the pairs of the chi-square list of N-a (data/dr4_wx_dflag_pairs.txt).
3. The noise factors are those of data/dr4_wx_factors_kke.txt: 1.054, 1.208, 1.112, 1.078, 1.062 on
   the DR4 errors and 1.499, 1.449, 1.416, 1.449, 1.424 on the EDR3 errors, for angular separations
   below 2, 2 to 4, 4 to 10, 10 to 30 and above 30 arcseconds.

## Dated addition, 2026-12-22, 08:33 UTC: one more measurement, defined before step R's sky run

N-e. Where the fast pairs are. Three groups of pairs: those on the chi-square list of N-a (their
relative motion changed between the releases), those with a companion flag of N-d, and those with
neither. Per stratum and separation bin, for each group: the number of pairs, the median of ln v~,
and the share of pairs above v~ = 1.7 (the fast tail that step R uses), each with a resampling
error. Reading fixed now: if in the clean strata the share above 1.7 among the listed or flagged
pairs exceeds the share among the others by more than three times the combined resampling error,
the fast tail is tied to stars whose own motion is disturbed, which means companions; if it does
not, the fast tail has another origin. N-e is computed after step R has been run on the sky, so
that R is run without knowledge of it.
