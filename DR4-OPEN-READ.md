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

## Dated addition, 2026-12-22, 09:08 UTC: outcome of steps E, R and L, and of N-e

Records: data/dr4_wx_gates.txt and data/dr4_wx_gates_v2.txt (simulated skies, first and second
version of the program), data/dr4_wx_skytest.txt, data/dr4_wx_sky.txt (the sky: one run, 08:55 to
08:59 UTC, with the program committed before it), data/dr4_wx_lawread.txt, data/dr4_wx_fast.txt.
Figure: figures/dr4_wx_gamma.png. Intervals in square brackets are the 5th and 95th percentiles of
the resamples; the 16th and 84th are in the record.

Before the sky run. The program of steps E and R was read for defects before it saw the sky, and
corrected: the catalogue's cut acts on raw motions, which contain an axis-turn term that the first
version of the reference left out; the catalogue's literal coefficient replaced a rounded one; every
variant received its own resampling interval; a group of all pairs below 1e-10 m/s^2 was added.
The gates on simulated skies, second record: 1a, 1b, 1c and 2a pass. Gate 2b passes at injected
factors of 1.03, 1.05 and 1.10 and fails at 1.20, where the matched estimate reads 0.03 to 0.04
low. By the plan's rule the matched estimate is given below without an interpretation. It is used
for one question only, whether there is a lead, because a number that reads low by at most 0.04
cannot hide one here: the lower ends in question are 0.92 and 0.80. Reach of the number without
companions (gate 3): 1.05, 1.07 and 1.12 in the three wide separation bins, 1.09 for all pairs
below 1e-10 together. Newtonian simulated skies exceed 1.025, 1.033 and 1.052 in those bins in 5
per cent of cases. The resampling intervals quoted below hold the eccentricity law fixed; with the
eccentricity law refitted in every resample they are wider by factors of 1.30, 1.34 and 1.21 in the
separation bins, 1.14 in the pooled group and at most 1.17 in the acceleration bins (measured on
the sky's main sample).

Step E, the eccentricities. The power law f(e) proportional to e^alpha gives alpha = 1.6 (1.5 to
1.6), 1.5 (1.4 to 1.5), 1.3 (1.2 to 1.4) and 0.9 (0.6 to 1.1) in the bins 0.2 to 2, 2 to 6, 6 to
20 and 20 to 50 kAU, with chi-square in six cells (four degrees of freedom) of 22.3, 11.5, 1.8 and
6.2: a poor fit in the two closer bins. The form of WB5's tables fits those two better (6.1, 2.8;
then 4.1, 7.0), with the share of orbits at eccentricity 0.95 to 0.995 at 0.08 (0.08 to 0.10),
0.08, 0.02 (0.02 to 0.04) and 0.00 (the end of its grid). The share of 0.20 that WB5 held fixed is
not what the angles of the sky ask for. (The eccentricities of the reference stop at 0.995, so
these alpha are not to be compared with published ones.)

Step R, the read. Main sample: 15,555 pairs (clean strata, wider than 4 arcseconds, no companion
flag). No bin had to be merged. In each line: pairs; the number without companions; the
companion-matched number.

    log10 g_N          pairs   without companions       companion-matched
    above -8 (anchor)   1,436  1                        1
    -8.5 to -8          4,199  1.001 [0.972, 1.047]     0.994 [0.965, 1.039]
    -9 to -8.5          3,488  0.969 [0.937, 1.015]     0.958 [0.927, 1.005]
    -9.5 to -9          2,645  0.968 [0.938, 1.020]     0.946 [0.916, 0.996]
    -10 to -9.5         1,739  0.989 [0.954, 1.035]     0.961 [0.927, 1.009]
    -10.5 to -10        1,132  1.024 [0.983, 1.074]     1.004 [0.963, 1.057]
    below -10.5           916  0.927 [0.888, 0.983]     0.901 [0.860, 0.955]
    all below -10       2,048  0.976 [0.945, 1.027]     0.952 [0.923, 1.005]

    separation         pairs   without companions       companion-matched
    0.2 to 2 kAU        7,741  1 (anchor)               1
    2 to 6 kAU          4,904  0.966 [0.947, 0.991]     0.955 [0.937, 0.981]
    6 to 20 kAU         2,384  0.991 [0.956, 1.015]     0.973 [0.940, 0.998]
    20 to 50 kAU          526  0.904 [0.879, 0.975]     0.887 [0.859, 0.959]

Over the variants the number without companions ranges from 0.952 to 0.990, from 0.978 to 1.015
and from 0.869 to 0.944 in the three separation bins, and from 0.941 to 1.037 for all pairs below
1e-10 together; the lowest values are those of Q1 alone and the highest those of Q2 alone (or, in
the 6 to 20 kAU bin, of the tables' eccentricity form with the share 0.20: 1.015). The ranges of
the matched number and of the single acceleration bins are in the record. The matched companion
shares are 0.04 in the close bin and 0.06 to 0.08 in the wide bins, set by 8 to 29 fast pairs per
bin; the anchor of the acceleration bins has one fast pair. The four splits, for all pairs below
1e-10 together (number without companions): nearer half 0.969 and farther half 1.017; lighter half
0.973 and heavier half 0.999; lower and upper half of noise over orbital speed 0.985 and 0.986; Q1
0.941 and Q2 1.037.

By the definitions fixed in the plan this is not a lead: the matched estimate, at its lowest
variant (Q1 alone), has its lower 95 per cent end below 1 in every bin (0.92 and 0.80 in the two
bins below 1e-10). The bound, as defined, is the upper 95 per cent end of the number without
companions, taken at the variant where that end is highest, which is Q2 alone in every case: 1.03,
1.05 and 1.05 in the three wide separation bins, 1.16 and 1.06 in the two acceleration bins below
1e-10, and 1.10 for all pairs below 1e-10 together. For the main sample the same ends are 0.99,
1.02 and 0.98, then 1.07 and 0.98, and 1.03. One half of the sample stands out in one bin: Q2 alone
reads 1.080 [1.016, 1.157] between -10.5 and -10, with its lower end above 1, where Q1 alone reads
0.983 [0.938, 1.075]; the bins of Q2 on either side read 0.987 and 0.972.

What the bound is conditional on. (1) In absolute terms the reference is too slow. The pairs of
the anchor (above 1e-8 m/s^2) have a median of ln v~ that is 0.081 above the reference's, and the
offset depends on the stars: 0.098 in the nearer half and 0.036 in the farther, 0.110 in the
lighter half and 0.042 in the heavier. For the close separation bin as a whole the same offsets
are 0.081, then 0.084 and 0.070, and 0.101 and 0.049. The masses, or companions too close to be
seen, are the candidates; neither is shown. A reference that is off by 4 to 12 per cent,
differently for different stars, can be off by a few per cent between bins: the bin at 2 to 6 kAU
reads 0.966 with an upper end of 0.991, below the 1 that Newton gives. (2) The widest bin reads
0.90 and the bin of lowest acceleration 0.93. The variants of the separation law move the widest
bin between 0.884 and 0.906 and those of alpha between 0.890 and 0.917; the low value is not
explained. (3) The addition of 08:23 applies: a number without companions is a ceiling only as far
as the anchor is clean.

Step L, the law. For the bins 2 to 6, 6 to 20 and 20 to 50 kAU the law predicts 1.048, 1.105 and
1.084 at full strength and 1.039, 1.087 and 1.071 at strength 0.8 (at the settings of Newton's
best fit; at the law's own best fit the values are equal or higher: 1.050, 1.112, 1.104 and 1.039,
1.090, 1.087, and the numbers below were not recomputed with them). The tables give no prediction
for acceleration bins or for the pooled group. The sky reads 0.966, 0.991 and 0.904, with upper 95
per cent ends of 0.991, 1.015 and 0.975 (0.999, 1.024 and 0.990 when widened for the refitted
eccentricity law). The law at full strength lies above the upper end in every bin, for the main
sample and for the variant with the highest upper end (Q2 alone), as printed and widened. At
strength 0.8 it lies above the upper end in every bin as printed, and in the 6 to 20 kAU bin also
when the upper end of Q2 alone is widened (1.063); in the other two bins it then does not (1.041
and 1.074). The largest strength each bin allows, by the straight interpolation of the plan: for
the main sample 0, 0.14 (0.22 widened) and 0; for Q2 alone 0.59, 0.45 and 0.58 (0.84, 0.58 and
0.85 widened). The bin where the law's effect is largest, 6 to 20 kAU, allows 0.14 to 0.22 of its
strength in the main sample and 0.45 to 0.58 for Q2 alone.

N-e, where the fast pairs are. 12,148 pairs are on the chi-square list ("listed"), 5,449 carry a
companion flag ("flagged"), 3,702 both, 24,832 neither. The reading fixed beforehand (share above
1.7 in the clean strata, three combined errors) is met in 1 of its 20 lines, a line for all bins
together (Q2, flagged pairs: 3.3 per cent against 0.5). By the wording fixed beforehand the fast
tail of the clean strata is therefore not tied to the listed or flagged pairs. Added after the
read: that tail holds 0.4 to 0.5 per cent of the pairs with neither mark, a few pairs per cell, so
the reading had little power to decide either way. Beside it, and not fixed beforehand, the
medians. Flagged pairs are faster than pairs with neither mark by a factor of 1.21 in Q1 (median
of ln v~ -0.427 +- 0.051 against -0.618 +- 0.008) and 1.22 in Q2 (-0.396 +- 0.033 against -0.598
+- 0.009). Listed pairs are not faster in Q1 (-0.603 +- 0.020) and slightly in Q2 (-0.564 +-
0.017). In the two less clean strata all groups are faster: the pairs with neither mark have
medians of -0.547 and -0.436 and fast tails of 1.5 and 4.4 per cent, the listed pairs medians of
-0.394 and -0.221, and in the wide bins of the least clean stratum the listed pairs have a median
v~ near 1 (ln v~ of +0.02, +0.08 and +0.22), twice that of clean pairs.

What the steps say together.
1. On clean pairs the DR4 parallax errors are the formal ones to within 5 to 21 per cent by angular
   separation, about 10 per cent beyond 4 arcseconds. Carried over to the proper motions, which is
   an assumption of the plan, the measurement noise is a few per cent of the orbital speed. A
   noise factor of 3 to 12 cannot have been measurement noise.
2. Velocities rise with the signs of a disturbed star: the median of ln v~ of pairs with neither
   mark goes from -0.62 in Q1 to -0.44 in Q4; pairs with DR4's companion flag are faster by a
   factor of about 1.2 in the clean strata; in the two less clean strata the listed pairs are
   faster than those with neither mark. Unseen companions would produce this pattern. The reading
   fixed for N-e does not establish it, and no record here ties these medians to the noise factor
   that the fits of WB1 to WB5 carried.
3. In the clean pairs, read against a Newtonian reference with the measured noise and with the
   eccentricities taken from the sky's own angles, the wide pairs are not faster than the close
   ones: 0.97, 0.99 and 0.90 in the three wide bins, 0.98 [0.94, 1.03] for all pairs below 1e-10
   m/s^2 together. At full strength the law (1.05, 1.10, 1.08) lies above the upper 95 per cent
   end in every wide bin, in the main sample and for Q2 alone; at strength 0.8 it does so in the
   main sample, and in one of the three bins for Q2 alone once widened. This agrees with the
   direction of WB5. The reference uses neither the tables of WB5, nor a fitted noise, nor its
   fixed share of very eccentric orbits; the law's predicted values still come from those tables.
4. Not explained: the reference is slow in absolute terms by 4 to 12 per cent depending on mass
   and distance, and the widest bin reads 10 per cent low.

None of this is a test: the pairs were read before. The record of WB5 is unchanged.

## Dated addition, 2026-12-22, 14:40 UTC: step X, the two releases side by side, defined before its look

Why. The program's paper on EDR3 wide binaries (papers/paper1_wide_binaries.md, Section 6.4) carries a
residual: the median scaled velocity of its pairs at 6 to 30 kAU is 1.060 times that of its pairs at
0.2 to 2 kAU (68 per cent interval 1.038 to 1.082), where its forward model gives 1.010 to 1.020. Two
things are already on record. On 2026-12-10 the same statistic was formed on the same pairs with DR4
motions (data/dr4_t3_rot_ratio.txt): 1.047 for all 14,070 pairs and 1.060 for quality quartiles 1 to
3. So the ratio does not fall when the errors shrink, and the noise of EDR3 is not its plain
explanation. And the read of this morning (third addition) put the clean wide pairs of WB5 at 0.97,
0.99 and 0.90 of the close pairs' scale against a reference built pair by pair, although their raw
medians (0.548, 0.533, 0.563, 0.562 in the four separation bins) give a raw ratio of 1.03 at 6 to 20
kAU: that reference itself expects 1.04 there. The question of step X is therefore what the two
releases say on the same pairs, and how much of the paper's gap of 0.04 to 0.05 belongs to the
Newtonian expectation and not to the sky.

Nothing here is blind. The EDR3 motions of all these pairs were used before (the catalogue's cut,
step N-a, the preparation of WB1 to WB5), the paper's pairs are read in both releases, and the DR4
velocities of the WB5 pairs were read last night. Step X is descriptive; it moves no probability.

X1, without a model. For the main sample of step R (clean strata, more than 4 arcsec apart, no DR4
companion flag), for Q1 and Q2 alone and for all strata: per separation bin the median scaled
velocity with DR4 motions and with EDR3 motions of the same pairs, each as a ratio to the close bin;
the median over pairs of ln(v~ EDR3 / v~ DR4) with its 5th and 95th percentile over 2,000 resamples;
and the paper's statistic (6 to 30 kAU over 0.2 to 2 kAU) for both releases. The EDR3 velocity is
formed exactly as the DR4 one (same parallaxes, masses, separations, axis-turn and radial-velocity
terms); only the proper motions change.

X2, the read on EDR3 motions. The number of step R per bin with the EDR3 velocity as the observed
one. The reference is the same orbit bank and geometry; the noise added is the EDR3 covariance times
the square of the factor measured in step N-a (1.50, 1.45, 1.42, 1.45, 1.42 by angular separation),
and the catalogue's cut acts on the raw EDR3 vector as before. Three versions: the measured factor
with the eccentricity index refitted from the EDR3 angles (main); the formal EDR3 errors (factor 1);
the measured factor with the index held at the DR4 values 1.6, 1.5, 1.3, 0.9. The DR4 numbers set
beside them are those of the third addition, not recomputed.

X3, on simulated pairs only. What ratio of medians a Newtonian sky gives for these pairs, one
ingredient at a time: thermal eccentricities in every bin, no noise, no cut; then the index per bin
from the angles; then the noise (DR4, EDR3 measured, EDR3 formal); then the catalogue's cut.

XP, the paper's own pairs. X1, X2 and X3 on the 14,070 pairs of the paper, in both releases, for all
pairs and for quality quartiles 1 to 3, with the noise factors of step N carried over by angular
separation (an assumption: they were measured on the WB5 pairs). Only if a loader for these pairs,
built from files already on disk, reproduces the two recorded ratios above to four decimals. No DR4
companion flag is on disk for these pairs unless the loader finds one; the sample is then not
cleaned of flagged pairs, and this is stated with the result.

Program: calcs/dr4_wx_e3.py, which imports calcs/dr4_wx_read.py and calcs/dr4_wx_common.py unchanged
and is committed with its gates on simulated skies before its run on the sky. Gates, pass marks fixed
here: with the EDR3 covariance set equal to the DR4 one the new mode reproduces the old reference
array by array; the velocity builder applied to DR4 motions reproduces the stored DR4 velocities
exactly; Newtonian simulated skies with EDR3 noise read 1 within 0.02 in each wide bin; injected
factors of 1.05 and 1.10 are recovered within 0.02. Measured on simulated skies and reported without
a pass mark: the error made by reading EDR3 skies with formal errors, and the reach per bin.

Readings fixed now.
1. "The errors of EDR3 made an excess": at 6 to 20 kAU the number with formal errors exceeds the
   number with the measured factor by 0.03 or more, and the latter lies inside the DR4 interval
   [0.956, 1.015].
2. "The releases agree": the EDR3 number with the measured factor lies inside the DR4 5-to-95
   interval in each wide bin ([0.947, 0.991], [0.956, 1.015], [0.879, 0.975]).
3. "EDR3 reads faster than its measured noise allows": that number lies above the DR4 upper end in
   a bin. Stated if it occurs, not interpreted.
4. The paper's gap: "a matter of the reference" if the Newtonian ratio of X3 with all ingredients is
   1.04 or more for 6 to 30 kAU over 0.2 to 2 kAU on the paper's pairs (on the WB5 main sample if XP
   is not run); "not closed by the reference" if it is below 1.03; undecided between.

Not done by step X: no new archive query; no fit of the law; no change to the paper (a notice in the
paper follows separately, by the author's decision of today).

## Dated addition, 2026-12-22, 15:37 UTC: step X, the program and its gates, before its run on the sky

Program: calcs/dr4_wx_e3.py (SHA-256 c053408a8f365602465915e6852b7c0d4cb83442d69d2b6cdb8a9591912b1a54).
It imports calcs/dr4_wx_read.py and calcs/dr4_wx_common.py unchanged (it asserts their hashes). Loader
of the paper's pairs: calcs/dr4_wx_p1pairs.py (SHA-256 1fc72798883325c6d9c749300804e5aafa9834f63d01
e999712e79c376f551d9, written here over two lines). Records: data/dr4_wx_e3_selftest.txt,
dr4_wx_e3_gates_n200.txt (and _n40), dr4_wx_e3_mock.txt, dr4_wx_e3_mock_p1.txt, dr4_wx_e3_skytest.txt,
dr4_wx_e3_skytest_p1.txt (one simulated sky through the whole path), dr4_wx_p1pairs_check.txt.

Gates, 200 simulated skies each. The new mode equals the old reference array by array when the EDR3
covariance is set to the DR4 one: PASS. The velocity builder on DR4 motions reproduces the stored DR4
velocities of all 38,727 pairs exactly: PASS. Newtonian skies with EDR3 noise read 1.000, 1.000 and
0.991 in the three wide bins: PASS. An injected factor of 1.05 is read as 1.048, 1.048, 1.034: PASS.
An injected factor of 1.10 is read as 1.095 and 1.085 in the first two bins (PASS) and as 1.064 at 20
to 50 kAU: FAILED. With EDR3 errors the noise in that bin is comparable to the orbital speed and does
not grow with the factor. Consequence: on EDR3 motions the number at 20 to 50 kAU is printed and not
read. The 95th percentile of Newtonian skies is 1.029, 1.026, 1.055.

What the gates say about the readings of the fourth addition. Reading 1 compares, in its first
clause, the number with formal errors and the number with the measured factor. Both use the same
sky, so their difference is a property of the two references: on Newtonian simulated skies it is
+0.009, +0.028 and +0.057 in the three wide bins, whatever the sky does. The threshold of 0.03 at 6
to 20 kAU was set without this knowledge and lies at the edge of that value. Reading 1 is kept as
written, and its outcome will be reported with this sentence beside it. Reading 2 compares with an
interval from the same pairs, which is not a paired comparison. One quantity is therefore added,
without a pass mark: the median over pairs of ln(v~ EDR3 / v~ DR4) per bin on the sky, beside the
value that the Newtonian reference expects for it, once with the measured factor and once with the
formal errors. It tests the EDR3 noise model directly.

The paper's pairs. The loader reproduces the two recorded DR4 ratios (1.0467 for all pairs, 1.0600
for quartiles 1 to 3) and gives 1.0601 for the EDR3 ratio where the record has 1.0600 on 14,071
pairs; its six checks pass. So part XP is run. DR4 errors, ruwe and the astrometric-solution flag of
these pairs are on disk from the queries of 2026-12-08 (job ids and creation times in
data/dr4_t3_jobs.json). The velocities keep the conventions of the read of 2026-12-10 (catalogue
radial velocities; strata are quartiles of the larger DR4 ruwe, edges 1.0226, 1.0540, 1.1270).
Samples: the clean sample as in step R (6,154 pairs), quartiles 1 to 3 (10,552, the composition of
the recorded 1.0600), and all 14,070. For these pairs the difference between the releases was
measured before, on 2026-12-16 (LEDGER.csv, row bin-c28-releases): 1.8 to 1.9 times its formal width
pooled over quartiles 1 to 3, against the 1.42 to 1.50 carried over from the WB5 clean pairs. The
EDR3 reads are therefore also made with the factor times 1.25 and times 0.8. Both releases are read
against the reference for these pairs, since no DR4 number of step R exists for them.

Part X3 uses simulated pairs only and is known before the sky. The ratio of medians, 6 to 30 kAU
over 0.2 to 2 kAU, of a Newtonian sky:

    pairs                      thermal,    index per   + noise and cut
                               no noise    bin         DR4     EDR3    EDR3 formal
    WB5 main sample            1.012       1.039       1.046   1.109   1.076
    paper, quartiles 1 to 3    1.025       1.053       1.052   1.060   1.056
    paper, all                 1.026       1.054       1.054   1.062   1.057

"Thermal, no noise" still holds the two geometric terms that the data hold (the depth term, and the
radial-velocity term of pairs without a radial velocity); they alone give 1.01 to 1.03. The index
per bin is that of step E (1.6, 1.5, 1.3, 0.9); for the paper's pairs it is provisional, and the run
refits it on their own angles before reading 4 is decided. With the EDR3 factor times 1.25 the last
two rows give 1.065 and 1.067. Not reconciled: the paper's own injection of the two geometric terms
(its Section 6.4) moved its model ratio by 0.014, from 0.996 to 1.010, where this reference gives
0.023 to 0.026 for them.

Limits of the new mode, known before the run: where the EDR3 covariance times its factor is not
larger than the DR4 one in every direction, the difference is cut at zero (1 pair of the WB5 main
sample, 107 of the paper's pairs); the reference's axis-turn and depth terms use DR4 motions; in the
simulated skies 0.15 pairs per sky, all at 6 to 20 kAU, keep a draw that fails the catalogue's cut.

Next: one run on the sky for each set of pairs (`sky`, then `sky --loader p1`).

## Dated addition, 2026-12-22, 15:55 UTC: outcome of step X (the two releases side by side)

Runs, one each: `sky` on the WB5 pairs, 15:37:31 to 15:42:35 UTC (data/dr4_wx_e3_sky.txt), and
`sky --loader p1` on the paper's pairs, 15:42:35 to 15:44:12 UTC (data/dr4_wx_e3_sky_p1.txt), with
the program of the fifth addition. No archive query was made for step X. The DR4 data of the
paper's pairs come from the queries of 2026-12-08 and 2026-12-11 (job ids and creation times in
data/dr4_t3_jobs.json), those of the WB5 pairs from the queries listed in data/dr4_wb5_read.txt.
Intervals in brackets are the 5th and
95th percentile over resamples of the pairs unless a 68 per cent interval is named.

A. The two releases without a model (X1). The paper's statistic is the median scaled velocity at 6
to 30 kAU over that at 0.2 to 2 kAU.

    pairs                        DR4 motions            EDR3 motions           EDR3 over DR4, paired
    WB5 main sample (15,555)     1.019 (1.004-1.037)    1.097 (1.074-1.118)    1.077 (1.060-1.090)
    paper, quartiles 1 to 3      1.060 (1.039-1.078)    1.064 (1.042-1.091)    1.004 (0.994-1.018)
    paper, all 14,070            1.047 (1.019-1.067)    1.060 (1.037-1.081)    1.013 (1.002-1.029)

(68 per cent intervals.) The medians of the WB5 main sample in the four separation bins are 0.548,
0.533, 0.563, 0.562 with DR4 motions and 0.548, 0.540, 0.599, 0.647 with EDR3 motions. The WB5 pairs
pass the paper's other cuts but fail its precision cut of 0.03 km/s on EDR3 errors, or lie beyond
its distance limit, between 200 and 250 pc; on them the EDR3 velocities raise the ratio by 8 per
cent. On the paper's pairs, which passed that cut, they raise it by 0.4 per cent (quartiles 1 to
3) to 1.3 per cent (all pairs; 1.6 per cent in the clean sample). EDR3 noise accounts for about 0.01
of the paper's ratio at most.

B. The EDR3 noise model, tested pair by pair. Median over pairs of ln(v~ EDR3 / v~ DR4), WB5 main
sample, beside what the Newtonian reference expects for it:

    bin          sky                        expected, measured factor    expected, formal errors
    0.2-2 kAU    +0.004 [+0.002, +0.007]    +0.008                       +0.004
    2-6 kAU      +0.018 [+0.014, +0.021]    +0.020                       +0.009
    6-20 kAU     +0.040 [+0.031, +0.050]    +0.054                       +0.025
    20-50 kAU    +0.116 [+0.088, +0.145]    +0.103                       +0.049

In the close bin the formal EDR3 errors match the sky and the factor of step N-a (1.42 to 1.50)
expects twice the shift seen. In every wide bin the formal errors expect about half of the shift
that the sky shows; the measured factor lies inside the sky's interval at 2 to 6 and at 20 to 50
kAU and expects 0.013 more than the sky shows at 6 to 20 kAU, outside the interval. On the
paper's pairs (quartiles 1 to 3) the sky shows +0.000, +0.001, +0.013 [+0.007, +0.022] and +0.015
where the measured factor expects +0.001, +0.003, +0.007 and +0.014: at 6 to 20 kAU the sky is
above (by 0.011 for all 14,070 pairs), the direction of the larger factor measured on these pairs on
2026-12-16. So one factor does not describe the EDR3 errors: the close pairs ask for little more
than the formal errors, the wide pairs for a factor near the measured one. The measured factor is
the better description where it matters for this read, in the wide bins.

C. The read of step R on EDR3 motions, WB5 main sample (X2). Number without companions.

    bin                   DR4 (third addition)    EDR3, measured factor    EDR3, formal errors
    2-6 kAU               0.966 [0.947, 0.991]    0.955 [0.933, 0.977]     0.963 [0.940, 0.986]
    6-20 kAU              0.991 [0.956, 1.015]    0.993 [0.961, 1.024]     1.021 [0.988, 1.053]
    20-50 kAU (printed)   0.904 [0.879, 0.975]    0.931 [0.876, 0.994]     0.981 [0.923, 1.047]
    below 1e-10 m/s^2     0.976 [0.945, 1.027]    0.995 [0.952, 1.041]     1.038 [0.992, 1.086]
    log g_N -10.5..-10    1.024 [0.983, 1.074]    1.036 [0.978, 1.081]     1.071 [1.011, 1.118]

The eccentricity index from the EDR3 angles is 1.6, 1.4, 1.2, 0.8 (DR4: 1.6, 1.5, 1.3, 0.9); with
the index held at the DR4 values the EDR3 numbers are 0.961, 0.999, 0.936 and 1.001 below 1e-10.
With the EDR3 factor times 0.8 they are 0.960, 1.012, 0.966 and 1.025 [0.980, 1.072]; times 1.25,
0.947, 0.967, 0.885 and 0.954 [0.912, 0.998]. When its noise factor moves by a quarter the EDR3
read moves by less than 0.01 at 2 to 6 kAU, by 0.02 to 0.03 at 6 to 20 kAU and by 0.03 to 0.04
below 1e-10 m/s^2; the DR4 read moves by at most 0.009 under the same change of its factor (third
addition), which is why DR4 and not EDR3 is the instrument here. The index fit of the close bin is
poor (chi-square 24 on 6 cells), as it was on DR4 angles.

The readings fixed in the fourth addition. 1, "the errors of EDR3 made an excess": NOT MET as
written (formal minus measured at 6 to 20 kAU is +0.028 against the 0.03 asked; the measured number
lies inside the DR4 interval). As the fifth addition said before the run, that difference is a
property of the two references. 2, "the releases agree": MET (0.955, 0.993 and 0.931 lie inside the
DR4 intervals). 3, "EDR3 reads faster than its measured noise allows": NOT MET. On the paper's
clean sample, against its own DR4 intervals: 1 NOT MET (difference +0.004); 2 NOT MET, because at
20 to 50 kAU the EDR3 number, 0.927, lies below the DR4 interval [0.937, 1.123] (a bin that is not
read in EDR3; the two other bins lie inside); 3 NOT MET.

What the table shows beyond the readings: read with the errors that the catalogue states, EDR3
motions put the pairs below 1e-10 m/s^2 at 1.04 [0.99, 1.09] and those at log g_N -10.5 to -10 at
1.07 [1.01, 1.12]. With the measured factor the same motions give 1.00 and 1.04, and DR4 motions
0.98 and 1.02. Newtonian simulated skies with EDR3 noise at the measured factor, read with formal
errors, give 1.036 below 1e-10 m/s^2 (gates of the fifth addition). So on these pairs an apparent
excess of about 4 per cent at low acceleration is what EDR3 errors too small by 1.4 produce in the
number without companions. With the companion share matched to the fast tail the formal-error
numbers are 1.01 [0.97, 1.06] and 1.05 [0.99, 1.10].

D. The paper's own pairs (XP).

D1. The eccentricity index from their own DR4 angles: 1.6 (1.6-1.6), 2.0 (1.9-2.2), 1.2 (1.1-1.4),
0.7 (0.4-1.1) for quartiles 1 to 3; 1.4, 1.8, 1.2, 0.7 for all pairs; 1.5, 2.1, 1.3, 0.6 for the
clean sample (6,154 pairs). It falls from the close bin to the bins beyond 6 kAU, as on the WB5
pairs, and is highest at 2 to 6 kAU, where the WB5 pairs give 1.5.

D2. The ratio of medians that a Newtonian sky gives for these pairs (X3, with that index):

    pairs               thermal,    index per   + noise and cut
                        no noise    bin         DR4     EDR3    EDR3 formal   EDR3 x 1.25
    quartiles 1 to 3    1.025       1.061       1.061   1.069   1.065         1.074
    all 14,070          1.026       1.048       1.047   1.056   1.051         1.060

Reading 4, on the pairs concerned: 1.069 and 1.056 are both at or above 1.04. The paper's gap is
"a matter of the reference".

D3. The sky's ratio over the reference's ratio, release by release (the reference held fixed in the
resampling; its own uncertainty is not included):

    pairs               DR4: sky / reference                  EDR3: sky / reference
    quartiles 1 to 3    1.060 / 1.061 = 0.999 [0.969, 1.037]  1.064 / 1.086 = 0.980 [0.952, 1.023]
    all 14,070          1.047 / 1.047 = 0.999 [0.962, 1.042]  1.060 / 1.070 = 0.991 [0.953, 1.023]
    clean sample        1.032 / 1.045 = 0.987 [0.954, 1.031]  1.048 / 1.078 = 0.973 [0.938, 1.014]

(The EDR3 reference here uses the index fitted on the EDR3 angles, 1.6, 2.0, 1.0, 0.5, hence 1.086
and not the 1.069 of D2.) With a companion share matched to the fast tail the references are 1.091
and 1.063 in DR4 and the ratios 0.972 [0.942, 1.009] and 0.985 [0.947, 1.027]. With the EDR3 factor
times 1.25 the EDR3 ratios are 0.976 and 0.986.

So the ratio of 1.060 that the paper reports as a residual is the ratio that a Newtonian reference
built pair by pair gives for these pairs. Of the 0.04 to 0.05 between the paper's model (1.010 to
1.020) and the sky, about 0.025 are the two geometric terms that the data hold and the paper's model
did not, and 0.02 to 0.04 are the fall of the eccentricity index with separation, which the paper's
model did not have either; DR4 noise adds nothing and EDR3 noise 0.008. Three conditions. The index
per bin is taken from the angles of the same pairs, read as Newtonian orbits; with thermal
eccentricities in every bin the reference gives 1.03 and an excess of about 0.03 would remain. The
paper's own injection of the two geometric terms gave 0.014 where this reference gives 0.025; the
two are not reconciled. And the reference without companions is not an estimate: with the matched
share the sky lies 0.02 to 0.03 below it.

D4. The paper's pairs bin by bin with DR4 motions, number without companions. The clean sample is
defined as the WB5 main sample is (two cleanest quartiles, more than 4 arcsec, no companion flag).

    bin          paper, clean sample     paper, quartiles 1 to 3   WB5 main sample
    2-6 kAU      1.061 [1.026, 1.102]    1.062 [1.026, 1.090]      0.966 [0.947, 0.991]
    6-20 kAU     0.984 [0.929, 1.022]    0.985 [0.953, 1.020]      0.991 [0.956, 1.015]
    20-50 kAU    1.018 [0.937, 1.123]    1.028 [0.970, 1.113]      0.904 [0.879, 0.975]

For all 14,070 pairs the numbers are 1.069 [1.039, 1.096], 0.984 [0.951, 1.021], 0.995 [0.936,
1.067]. With EDR3 motions quartiles 1 to 3 give 1.052 [1.018, 1.082] and 0.973 [0.945, 1.015].
Stated and not interpreted: at 2 to 6 kAU the paper's pairs read 1.05 to 1.07, the lower end above 1
in all three samples and in both releases, while the WB5 pairs read 0.97 with the upper end below
1. With the companion share matched to the fast tail the paper's pairs read 1.03 to 1.05 there,
with lower ends of 0.995 to 1.013 in DR4 and 0.982 to 1.006 in EDR3. The two sets come from one
catalogue and differ in the precision of their EDR3 motions and in distance; the law's values for
the paper's pairs were not computed. Their difference of 0.09 to 0.10 in this bin is larger than
either set's 5-to-95 interval is wide (0.04 to 0.08) and is not understood. Part of it is the
index: the paper's pairs ask for 2.0 in this bin, and with the WB5 value of 1.5 their reference
ratio would be 1.007 (data/dr4_wx_e3_mock_p1.txt) against a sky ratio of 1.035, a number near 1.03.
At 6 to 20 kAU the two sets agree: 0.98 to 0.99, upper ends 1.015 to 1.022. At 20 to 50 kAU they
differ again (1.02 to 1.03 against 0.90), with intervals that overlap.

E. What stands, and what this changes in the third addition.

1. EDR3 errors of relative proper motions are too small by about 1.4, now also seen pair by pair
   in the velocities of the wide bins (B; the close pairs ask for less). On pairs whose EDR3
   errors are large against the orbital speed, reading EDR3 with its formal errors produces an
   apparent excess of about 4 per cent below 1e-10 m/s^2 in the number without companions (C). It
   is absent with the measured errors and absent in DR4.
2. The residual of the paper's Section 6.4 is a matter of the reference (D2, D3): against the
   reference of step R the paper's ratio is 1.00 [0.97, 1.04] in DR4, under the three conditions
   of D3. EDR3 noise is at most 0.01 of it (A).
3. A caution on the third addition. Its intervals are resampling intervals of one set of pairs.
   Two disjoint sets from the same catalogue differ by 0.09 to 0.10 at 2 to 6 kAU (D4), so a
   difference between samples of that size exists that those intervals do not hold. The sentence
   "the law lies above the upper 95 per cent end in every bin" is true of the WB5 pairs. It is not
   true of the paper's pairs at 2 to 6 kAU, which read 1.06 where the law gives 1.05 for the WB5
   pairs, nor at 20 to 50 kAU, where their intervals reach 1.11 to 1.12 and the law gives 1.08 (the
   law's values for the paper's pairs were not computed). At 6 to 20 kAU, where the law gives its
   largest value (1.10), both sets read 0.98 to 0.99 with upper ends at 1.02.
4. Not explained: why the paper's pairs read high and ask for a high index at 2 to 6 kAU; the size
   of the geometric terms (0.014 against 0.025); and, as before, the absolute offset of the
   reference (the close bin lies above the reference by 0.036 and 0.046 in ln v~ for the paper's
   clean sample and quartiles 1 to 3, by 0.080 for all its pairs and by 0.071 for the WB5 main
   sample, all in the EDR3 read).

None of this is a test; no probability moves.

## Dated addition, 2026-12-22, 16:18 UTC: a check on simulated pairs; the sixth addition corrected

1. The geometric terms, switched off. The sixth addition (D3) gave "about 0.025" to the two geometric
   terms without a run in which they are absent. That run is now made, on simulated pairs only
   (calcs/dr4_wx_e3_geom.py, data/dr4_wx_e3_geom.txt): the ladder of X3 once as before and once with
   the depth term and the radial-velocity term removed. With both removed, thermal eccentricities,
   no noise and no cut, the ratio of medians is 1.001 to 1.004 on the paper's pairs and 1.000 on the
   WB5 main sample (the pass mark fixed in the script was 1 within 0.005: PASS). Across the steps
   of the ladder the two terms add 0.023 to 0.025 for quartiles 1 to 3 of the paper's pairs, 0.025
   for all its pairs, 0.019 to 0.021 for its clean sample and 0.011 to 0.013 on the WB5 main
   sample. So "about 0.025" stands as a property of this reference; the paper's own injection gave
   0.014, still not reconciled.

2. Corrections and sharper wordings of the sixth addition.
   - A and E2 say that EDR3 noise is "about 0.01 at most" of the paper's ratio. The paired changes
     from EDR3 to DR4 are 0.004 (quartiles 1 to 3), 0.013 (all pairs) and 0.016 (clean sample).
   - D3 and E2 call the paper's residual "a matter of the reference", the name of the reading fixed
     beforehand. What the numbers support is narrower: the Newtonian value of this ratio is itself
     uncertain at the size of the residual. For the paper's pairs with DR4 motions it is 1.02 to
     1.03 with thermal eccentricities in every bin (1.025 and 1.026 at the noise-free step; DR4
     noise and the cut move the ratio by less than 0.001), 1.05 to 1.06 with the index fitted on
     the angles, and 1.06 to 1.09 with a companion share matched to the fast tail; the paper's
     model gave 1.010 to 1.020 and the sky gives 1.047 and 1.060. A residual of 0.04 is therefore
     not evidence of an excess; it is not shown to be absent either.
   - The fitted index falls with separation beyond 6 kAU. The paper's own eccentricity sector is
     validated against a published law that is superthermal (its Section 3.3), and no check was made
     here of whether an index that falls with separation is real or absorbs a defect of the
     reference (the size of its geometric terms is one candidate). This is the weakest element of D.
   - The comparison of D concerns the total projected speed. The paper's second ratio, built on the
     velocity component perpendicular to the separation (1.130), was not read against the reference.
   - The "apparent excess of about 4 per cent" of C has the interval [0.99, 1.09], which holds 1.

3. Notices of these results were placed today in the program's papers and in the README (commit of
   this addition). They state the outcome of WB5, the probability of 32, the descriptive results
   with their conditions, and item 2 above in the papers' own terms.

Nothing here is a test; no probability moves.

## Dated addition, 2026-12-22, 17:07 UTC: step M, the anchor matched in mass and distance; plan

Why. The number of step R compares each wide bin with all close pairs. The close pairs lie above the
reference by an amount that depends on the stars (in the close separation bin 0.101 in the lighter
half and 0.049 in the heavier, 0.084 in the nearer and 0.070 in the farther half, third addition),
and a wide bin has another mix of mass and distance than the close pairs. The sixth addition found
two samples of one catalogue apart by 0.09 to 0.10 at 2 to 6 kAU and together at 6 to 20 kAU. Step M
asks how much of that is composition. One thing is known beforehand and stated here: the ratio of
the two samples' numbers at 2 to 6 kAU over the same ratio at 6 to 20 kAU is 1.106, and in it both
close anchors cancel. No change of one anchor as a whole can remove it; only different mixes of
stars inside the wide bins can, which is what matching bin by bin tests.

Nothing here is blind: every velocity used was read before. Step M is descriptive, moves no
probability, and makes no archive query. The design was shown to outside readers before this page
was written; the estimator, the control M4 and the comparison M3 follow their objections.

M1, the matched number (primary). The statistic of step R unchanged, four medians, with the close
pairs reweighted to the wide bin's composition. Cells: terciles of total mass times terciles of
distance, edges fixed from the sample's close pairs. A close pair in cell c gets the weight (share
of the bin's pairs in c) / (share of the close pairs in c), applied alike to its observed velocity
and to its reference draws. A cell with fewer than 30 close pairs is unusable; pairs in unusable
cells, wide or close, are dropped and their share is printed. Intervals: 2,000 resamples of the
pairs, edges and usable cells held, weights and medians recomputed. Printed first, before any
matched number: the correction per bin and sample, which needs the close pairs and the wide pairs'
masses and distances only. Variants: mass alone; distance alone; the absolute magnitude of the
fainter star in place of total mass; a third axis, the formal velocity error in km/s (two halves);
each of the two clean quartiles alone; the reference with matched companions; an anchor of close
pairs above 1e-8 m/s^2 only. Never matched on: separation, angular separation, acceleration, noise
over orbital speed, or anything formed from the observed velocity.

M2, a second estimator beside it. Per pair, ln v~ minus the median of that pair's own reference
draws; on the close pairs a median regression of this residual on ln mass, ln distance and their
product; the wide bin's number is the median of residual minus fit. Its value without any fit is
printed too, so that the change of estimator and the effect of matching are seen apart.

M3, the two samples like for like. In each wide bin both samples' wide pairs are reweighted to one
common composition (the pooled occupancy of the mass-distance cells), each sample's close pairs to
the same, and the difference of ln of the two numbers is formed with a joint resampling interval.
Repeated with the eccentricity index exchanged between the samples and with one common index per
bin, since the two samples ask for 2.1 and 1.5 at 2 to 6 kAU and a difference of reference must not
be credited to matching.

M4, a control where no law acts. Inside the close bin, the outer half in separation against the
inner half, matched as in M1. A reference that transfers in separation at fixed stellar properties
gives 1.

M5, what the offset is, on the close pairs alone. The 25th, 50th, 75th and 90th percentile of ln v~
minus the same percentile of the reference, in the four quadrants lighter or heavier, nearer or
farther, and by quality quartile.

Gates on simulated skies built on the real pairs' properties, pass marks fixed here (medians over
200 skies). (a) With uniform weights M1 equals the number of step R exactly. (b) Newtonian skies with
an offset in ln v~ of +0.11 in the lighter and +0.04 in the heavier half, +0.03 nearer and -0.03
farther: M1 reads 1 within 0.02 in every wide bin of both samples; the unmatched number is printed.
(c) A factor of 1.05 and of 1.10 beyond 2 kAU on top of that offset: recovered within 0.02 at 2 to 6
and 6 to 20 kAU and within 0.03 at 20 to 50 kAU (0.03 and 0.04 in the smaller sample). (d) A factor
that depends on acceleration only (1 above 1e-8 m/s^2, 1.10 below 1e-10, linear in the logarithm
between), applied to every pair, the close ones included: M1 with the offset lies within 0.02 of M1
on the same sky without the offset, and the share of the factor that matching itself removes is
printed. (e) Two-sample skies: with a common stellar offset and no other difference, reading 1 below
must come out in at least 90 per cent; with no offset and one sample's bin at 2 to 6 kAU multiplied
by 1.10, reading 2 in at least 90 per cent. (f) M4 on Newtonian skies: 1 within 0.02.

Readings fixed now, on the difference d of M3 at 2 to 6 kAU.
1. "Consistent with composition": the 5-to-95 interval of d holds 0 and |d| is 0.04 or less, and
   at 6 to 20 kAU the interval still holds 0.
2. "A gap that composition does not remove": |d| is 0.07 or more and its interval excludes 0.
3. Otherwise undecided.
4. Nothing is interpreted if a gate fails, if a sample keeps fewer than 90 per cent of its pairs at
   2 to 6 kAU in usable cells, or if M4 falls outside 0.95 to 1.05 in either sample.
5. M5: "a mass scale" if in each distance half the lighter-minus-heavier difference of the 25th
   percentile equals that of the median within 0.02; "added motion" (companions) if the median's
   difference exceeds the 25th percentile's by 0.03 or more; otherwise neither.
The law's values of step L (1.05, 1.10, 1.08) belong to the unmatched statistic on the WB5 pairs;
beside the matched numbers they are an orientation, not a comparison.

Program: calcs/dr4_wx_match.py, importing calcs/dr4_wx_read.py, calcs/dr4_wx_common.py and
calcs/dr4_wx_p1pairs.py unchanged; committed with its gates before its one run on the sky.

## Dated addition, 2026-12-22, 17:31 UTC: step M: a failed gate; readings changed before the look

Program: calcs/dr4_wx_match.py (SHA-256 951dd7e20fc1953cce10552752e00b2c3d23148779b151112a0dace29eb5
536c, written here over two lines), importing the programs of steps R and X unchanged. Records:
data/dr4_wx_match_selftest.txt, dr4_wx_match_gates.txt, dr4_wx_match_skytest.txt (one simulated sky
per sample through the whole path). No velocity of the sky was used.

Gates, 200 simulated skies each, on the properties of the real pairs of both samples.
(a) Uniform weights give the number of step R bit for bit: PASS.
(b) Newtonian skies with the stellar offset: the matched number reads 0.999, 0.996, 0.993 on the WB5
    pairs and 1.003, 0.989, 0.981 on the paper's pairs: PASS. Unmatched, the same skies read 0.981,
    0.974, 0.965 and 0.991, 0.975, 0.957: an offset of the size seen on the close pairs lowers the
    unmatched number of step R by 0.01 to 0.04.
(c) An injected factor of 1.05 is read as 1.054, 1.040, 1.036 and 1.045, 1.045, 1.026; one of 1.10 as
    1.100, 1.095, 1.081 and 1.102, 1.096, 1.067: PASS within the marks.
(d) A factor that depends on acceleration only, on every pair: with the offset the matched number
    lies within 0.010 of the one without it, and matching removes at most 1.4 per cent of the
    factor: PASS. Matching on mass and distance does not absorb a law of acceleration.
(f) The control inside the close bin reads 0.999 and 1.003: PASS. On Newtonian skies it leaves the
    range 0.95 to 1.05 in 0.5 per cent of cases for the WB5 pairs and in 7 per cent for the paper's.
(e) FAILED. On two-sample skies with a common stellar offset and nothing else, reading 1 came out
    in 54 per cent where 90 were asked; with one sample's bin multiplied by 1.10, reading 2 in 63
    per cent. The like-for-like difference d of M3 is unbiased (-0.002) but scatters by 0.048 at 2
    to 6 kAU, and its interval holds the truth in 84 per cent where 90 are nominal. With these
    numbers of pairs M3 cannot decide a difference of 0.04.

Changed before the look, for that reason. Readings 1 to 3 of the eighth addition are withdrawn; M3
is printed as description. Reading 5 is withdrawn too: on skies that carry a pure offset it says "a
mass scale" in 24 and 12 per cent only, so it cannot recognise what it was meant to recognise; M5 is
printed with resampling intervals as description. In their place, on a quantity the data measure
well: S, the change that matching (M1) makes to the difference between the two samples at 2 to 6
kAU, S = d(matched) - d(unmatched), d = ln(paper's number) - ln(WB5 number). S depends on the close
pairs' velocities and on the wide pairs' masses and distances only.
1'. "The mix of mass and distance accounts for the gap": matching removes at least half of the
    unmatched difference (S <= -0.5 d(unmatched), d(unmatched) > 0).
2'. "It does not": the 5-to-95 interval of S lies inside -0.03 to +0.03.
3'. Otherwise undecided.
4.  As before without the withdrawn parts: nothing is interpreted if one of the gates (a), (b), (c),
    (d), (f), (e') fails, if a sample keeps fewer than 90 per cent of its pairs at 2 to 6 kAU in
    usable cells, or if the control M4 leaves 0.95 to 1.05 in either sample.
Gate (e') counted the new readings before this page was written: with the offset multiplied by 5,
which opens a median gap of 0.059, reading 1' came out in 93 per cent of the skies with a gap above
0.03 (137 of 200); with one sample's bin multiplied by 1.10, reading 2' in 100 per cent: PASS.

Known from the simulated skies before the look, and stated now. The unmatched difference between
the two samples scatters by 0.034 at 2 to 6 kAU on Newtonian skies, so the 0.094 of the sixth
addition is 2.7 times that scatter, not "several times" an interval as that addition's draft put
it. A stellar offset of the size seen on the close pairs opens a gap of 0.008 (16 to 84 per cent:
-0.024 to +0.041) and matching moves it by -0.007. So the outcome of reading 1' is nearly known:
for it the real S would have to be -0.047 or lower, which simulated skies reach only with an offset
five times the one seen. And reading 2', if it comes out, says that the mix of mass and distance
does not account for the gap; it does not say that the gap is real.

Next: one run on the sky (`sky`), which reads the DR4 velocities of both samples already read.

## Dated addition, 2026-12-22, 17:39 UTC: outcome of step M (the anchor matched in mass and distance)

Run: `sky`, 17:31:34 to 17:32:53 UTC, record data/dr4_wx_match_sky.txt, with the program of the
ninth addition. No archive query. The unmatched numbers of both samples came out again to four
decimals. Intervals are the 5th and 95th percentile over 2,000 resamples of the pairs.

1. Matching changes almost nothing.

    sample, bin                 unmatched (step R)       matched in mass and distance (M1)
    WB5 main, 2-6 kAU           0.966 [0.947, 0.991]     0.972 [0.952, 0.997]
    WB5 main, 6-20 kAU          0.991 [0.956, 1.015]     0.998 [0.962, 1.023]
    WB5 main, 20-50 kAU         0.904 [0.879, 0.975]     0.911 [0.884, 0.981]
    paper's clean, 2-6 kAU      1.061 [1.026, 1.101]     1.061 [1.027, 1.101]
    paper's clean, 6-20 kAU     0.984 [0.928, 1.024]     0.985 [0.930, 1.027]
    paper's clean, 20-50 kAU    1.018 [0.932, 1.122]     1.018 [0.932, 1.124]

   The correction is -0.006 to -0.007 in the logarithm for the WB5 pairs and below 0.001 for the
   paper's pairs. No pair was dropped by M1 (9 of 9 cells usable in every bin). The variants (mass
   alone,
   distance alone, the fainter star's absolute magnitude, a third axis of velocity error, an anchor
   above 1e-8 m/s^2 only, the reference with matched companions) give corrections between -0.010
   and +0.007; a quality quartile taken alone gives up to 0.018. The second estimator (M2) reads
   0.971, 0.999, 0.930 on the WB5 pairs and 1.076, 1.001, 1.012 on the paper's, within 0.02 of M1.
   Its fit on the close pairs has a slope in ln mass of -0.062 [-0.104, -0.019] (WB5) and -0.045
   [-0.109, +0.003] (paper's): lighter pairs lie higher above the reference. The slope in ln
   distance is +0.024 [-0.026, +0.078] and +0.018 [-0.024, +0.077]: none is shown.

2. The reading. The conditions of reading 4 were met (gates; no pair lost in the cells of M1, 0.949
   of the WB5 pairs kept in the common cells of M3; the control of item 5 inside 0.95 to 1.05). The
   unmatched difference between the samples at 2 to 6 kAU is +0.094 [+0.053, +0.137], and matching
   each bin's close pairs in mass and distance changes it by S = -0.006 [-0.014, +0.004]. Reading
   2': that matching does not account for the gap.

3. Where the gap sits (description; M3 and its variants carry no reading). At 2 to 6 kAU the angles
   of the paper's pairs ask for an eccentricity index of 2.1 and those of the WB5 pairs for 1.5.
   With the two indices exchanged the unmatched difference is +0.003 [-0.038, +0.046]; with one
   index per bin fitted on both samples together (1.6, 1.6, 1.3, 0.8) it is +0.049 [+0.008,
   +0.092]; at a common composition and that common index (M3) it is +0.001 [-0.093, +0.053]. So
   about half of the gap is the difference between the two fitted indices: it sits in the
   reference, not in the velocities. The other half, 0.05, is 1.4 times the scatter of that
   difference on Newtonian skies (0.034, ninth addition); its own interval excludes 0. One line
   points elsewhere and is too wide to weigh: with both samples' wide pairs brought to one
   composition and each sample keeping its own index (M3), the difference is +0.046 [-0.049,
   +0.098]. Why the paper's pairs ask for 2.1 in this bin is not known. At 20 to 50 kAU the
   unmatched difference is +0.118 [+0.001, +0.214], +0.111 [-0.006, +0.208] after matching, and no
   variant of the index removes it; there the paper's sample has 153 pairs.

4. Both samples as one: 21,709 clean pairs, matched, one index per bin.

    2-6 kAU     0.988 [0.972, 1.011]     (6,576 wide pairs)
    6-20 kAU    0.989 [0.961, 1.012]     (3,163)
    20-50 kAU   0.934 [0.897, 0.996]     (679)

   With each sample's own index: 0.993, 0.991, 0.938. The law's values of step L (1.05, 1.10, 1.08)
   belong to the unmatched statistic on the WB5 pairs and are an orientation here, not a
   comparison; gate (d) showed that matching keeps a factor that depends on acceleration.

5. The control where no law acts, outer against inner half of the close bin: 1.000 [0.971, 1.029]
   on the WB5 pairs and 1.012 [0.978, 1.072] on the paper's.

6. The offset of the close pairs, percentile by percentile (M5; description, its reading was
   withdrawn). WB5 close pairs lie above the reference by 0.065 [0.039, 0.085], 0.081, 0.080 and
   0.092 at the 25th, 50th, 75th and 90th percentile: on these pairs the whole distribution is
   shifted, not its upper part alone. Lighter minus heavier pairs: 0.03 and 0.04 at the 25th
   percentile, with intervals that hold 0, and 0.08 and 0.05 at the median (nearer and farther
   half). The paper's close pairs: 0.011 [-0.014, +0.042], 0.032, 0.028, 0.040, so their 25th
   percentile is not shown to be shifted; its cleanest quality quartile shows no offset (-0.032
   [-0.065, +0.011], -0.002, 0.005, 0.012), its second quartile 0.059, 0.061, 0.058, 0.062. On the
   WB5 pairs the two quartiles give 0.047, 0.078, 0.076, 0.081 and 0.075, 0.083, 0.085, 0.098: a
   growth with the quality statistic is clear on the paper's pairs only. Two candidates fit what is
   seen and nothing here tells them apart: unseen extra mass in one of the stars (a closer
   companion adds mass and raises the statistic), and a mass scale that is low for light stars.

7. What stands.
   (a) Matching each bin's close pairs in mass and distance does not bring the two samples
       together, and it moves the read of the third addition by 0.007 at most.
   (b) The caution E3 of the sixth addition is narrowed. Half of the disagreement at 2 to 6 kAU
       belongs to the two fitted eccentricity indices; what remains is 0.05, 1.4 times the scatter
       on Newtonian skies. The intervals of step R do not hold the uncertainty of the fitted
       index: refitting it widens them by a factor of 1.30 at 2 to 6 kAU on the WB5 pairs (third
       addition); on the paper's pairs that factor was not measured.
   (c) Both samples together read 0.99, 0.99 and 0.93 of the close pairs' scale. At 2 to 20 kAU the
       wide pairs move as the close ones do to within about 1 per cent, with ranges of 0.02 to 0.03
       on either side.
   (d) Not explained: the index of 2.1 at 2 to 6 kAU on the paper's pairs; the widest bin, low in
       the pooled sample (0.93) and different between the samples; the origin of the close pairs'
       offset.

None of this is a test; no probability moves.

## Dated addition, 2026-12-22, 22:21 UTC: step I, the eccentricity index; plan before its look

Written and published before the look it describes. Descriptive; no archive query; no test.

Why. Item 7(d) of the tenth addition: the angles of the paper's clean pairs ask for an index of
2.1 at 2 to 6 kAU, those of the WB5 pairs for 1.5, and the read of that bin moves by about 0.045
when the index moves by 0.6. The step proposed after the tenth addition was to read the paper's
pairs with DR4 radial velocities: the WB5 pairs were read with them, the paper's pairs with the
catalogue's, which 27 per cent of its pairs lack (3,780 of 14,070; 89 lack one in DR4).

0. What arithmetic on the pairs' properties says (no velocity of the sky enters; computed
   between 22:12 and 22:18 UTC). For a pair without a radial velocity the uncorrected term is
   the line-of-sight speed times the angle between the two stars. At 35 km/s (the dispersion
   the reference uses), in units of each pair's circular speed, the paper's clean pairs without
   a catalogue radial velocity have a median term of 0.001, 0.010, 0.043 and 0.198 in the four
   bins (90th percentile 0.004, 0.024, 0.119, 0.506); they are 880 of 3,550, 339 of 1,672, 148
   of 779 and 21 of 153 pairs. The term lies along the line joining the stars with either sign,
   so it changes a median and a folded angle at second order in (term / speed of the pair): a
   few parts in 10,000 at 2 to 6 kAU for a typical pair, more for the slowest, and only a fifth
   of the pairs carry it. Expectation, stated now: DR4 radial velocities change neither the
   index nor the read at 2 to 6 kAU by a visible amount. The step was proposed before this
   arithmetic was done; that was a lapse. The check is kept: it costs minutes, it puts both
   samples on one convention, and the term is not small in the widest bin. Three further parts
   address 7(d) directly. The public record already shows that the paper's bin stands out
   against its own neighbours (1.5, 2.1, 1.3, 0.6; ranges 1.4-1.6, 1.9-2.3, 1.1-1.5, 0.2-1.0)
   while the WB5 pairs run smoothly (1.6, 1.5, 1.3, 0.9).

1. I1, the paper's pairs with DR4 radial velocities. Velocities vt_rv4, gam_rv4 of
   calcs/dr4_wx_p1pairs.py (perspective term removed with the DR4 radial velocity where value
   and error are finite, else with the catalogue's; the rule of the WB5 data; third pull of
   2026-12-11, job ids in data/dr4_t3_jobs.json), the reference built with has_rv4 and
   pmcor_rv4. Printed for the clean sample, quality quartiles 1 to 3 and all pairs: the index
   per bin, the numbers of step R without companions and with the matched share, each beside
   its value with the catalogue's radial velocities (clean: index 1.5, 2.1, 1.3, 0.6; numbers
   1.061, 0.984, 1.018), and the paired change with its 5th to 95th range over 2,000 resamples,
   once with each variant's own index and once with one index imposed on both. The pooled
   numbers of the tenth addition are printed again with these velocities.

2. I2, is the difference between the two samples' indices more than chance? 400 simulated
   Newtonian skies of both samples are drawn with ONE index per bin (the pooled fit 1.6, 1.6,
   1.3, 0.8) and each is read as the real one. From them: the scatter of the difference
   (paper's index minus WB5 index) in each wide bin, and the share of skies in which that
   difference is as large as the sky's or larger, in either direction, (i) at 2 to 6 kAU and
   (ii) for the largest of the three wide bins, each difference divided by its own scatter. The
   sky's differences are those found with the velocities of I1. The bin at 2 to 6 kAU was
   singled out after it had been seen, so (ii) is the share that counts and (i) is printed
   beside it. With 400 skies a share of 0.05 is known to 0.011.
   Reading fixed now. Share (ii) of 0.05 or more: "a difference of this size between two
   samples with the same orbits is not unusual; this record holds no evidence that the two
   samples' orbits differ". That is not a statement that they are the same. Below 0.05: "the
   two samples' angles differ beyond chance at that level". The same count is made on skies
   whose truth holds unseen companions at the matched share, read without them, to measure how
   far companions pull a fitted index and whether they pull the two samples differently.

3. I3, how far does the read lean on the index? A description, without a pass mark. For each
   sample and for both as one (anchor matched, as in the tenth addition), the three numbers are
   recomputed with the index imposed: each wide bin's index over the fit's own grid from 0.0 to
   3.0 in steps of 0.1 with the close bin held at its fit; the close bin's index moved alone;
   all four moved together. Beside the tables: the 5th to 95th range of the pooled index of
   each bin over resamples with the index refitted in each; the index fitted with the matched
   companion share in the reference, and with the noise factor times 1.25 and times 0.8; the
   chi-square of each fit; the pull measured in I2. The admitted range of the index, bin by
   bin, is the union of the resampling range and the three variant fits, widened toward higher
   values by the pull if companions lower a fitted index. Printed: each pooled number at the
   two ends of that range. From then on the pooled numbers are quoted with these ranges beside
   them. The values computed for the law in the third addition (1.05, 1.10, 1.08) belong to
   another statistic and to the WB5 pairs alone; no verdict on the law is drawn from I3.

4. I4, a look for what goes with the index. For each sample, the index of each bin fitted in
   two halves, four ways: (a) pairs of nearly equal masses (mass ratio 0.9 or more) against the
   others; (b) the nearer against the farther half; (c) the brighter against the fainter half,
   by the magnitude of the fainter star; (d) pairs whose relative motion changed between the
   releases (chi-square above 11.83 with the errors enlarged by the factors of step N-a,
   computed the same way for both samples) against the others. Halves by the median within
   sample and bin except in (a) and (d). Each half's index is quoted with the scatter of the
   same half on the simulated skies of I2. Reading fixed now: a split counts as a lead only if
   the two halves differ by more than twice the scatter of their difference at 2 to 6 kAU in
   BOTH samples with the same sign. Eight comparisons are made there; one that passes in one
   sample only is to be expected by chance and is not a lead. A lead is a thing to check, not
   a result.

5. Gates, on simulated skies before the sky. (b) Skies drawn with an index of 2.1 at 2 to 6
   kAU: the fit returns 2.1 within 0.1 in the mean, for each sample. (c) The paired change of
   index and number, when DR4 radial velocities replace the catalogue's, with its scatter, for
   a true dispersion of 35 km/s and of 70 km/s; pass mark for the mean change of the number at
   35 km/s: within 0.005 of zero in the two closer wide bins. (d) Skies drawn with 2.1 and read
   with 1.6: the mean number is printed (it describes what a wrong index does); the ratio to
   the same skies read with 2.1 equals the ratio in the table of I3 to nine decimals, as it
   must with a fixed reference. A failed gate is reported as failed and what rests on it is not
   read. Inside the run on the sky, before any new number is printed: (a) with the catalogue's
   radial velocities the program returns the numbers of the sixth and tenth additions (the
   paper's clean pairs 1.0607, 0.9841, 1.0178 with index 1.5, 2.1, 1.3, 0.6; WB5 0.9658, 0.9907,
   0.9042; both samples as one 0.9881, 0.9892, 0.9340); the run stops if it does not.

6. What this step cannot do. It does not test a law of gravity and moves no probability. An
   index fitted on angles describes the reference's form f(e) proportional to e^alpha, cut at
   0.995; it is not a measurement of the stars' eccentricities and is not compared with
   published ones. The sentence of the tenth addition that half of the samples' difference
   "belongs to" the fitted indices states how the reference responds to the index; it does not
   say what causes the indices to differ.

## Dated addition, 2026-12-22, 22:24 UTC: step I, two parts added to the plan before any look

Nothing of step I has been run on the sky. Two parts are added to the plan of the eleventh
addition.

I5, a read that does not use a fitted index. In each separation bin the draws of the reference
are weighted so that the reference's histogram of the folded angle equals the sky's, cell by
cell (the six cells of the index fit; eighteen cells as a variant); the weights are recomputed
in every resample. The number of step R is then formed with the weighted medians of the
reference. A factor on the speeds leaves the angles alone, so it still moves this number.
Gates on simulated skies, before the sky. (e) Newtonian skies drawn with an index of 2.1 at 2
to 6 kAU and the pooled fit elsewhere, read from a reference whose index is 1.0, 1.6 and 2.4
in every bin: the mean number lies within 0.01 of 1 in each wide bin, for each start and each
sample. (f) Skies with the wide pairs' speeds multiplied by 1.05: the mean number lies within
0.01 of 1.05. (g) Its scatter is printed beside that of the read with a fitted index. Where
(e) or (f) fails for a bin, I5 is not read in that bin. On the sky: I5 for each sample and for
both as one, from the three starts, with 5th to 95th ranges. From then on I5 is quoted beside
the numbers with a fitted index; where the two differ by more than 0.02 for the pooled sample,
the bin is said to depend on the form assumed for the eccentricities.
Weakness, stated now: the geometric terms move angle and speed together while the weights
follow the angle alone; and the speeds at a given angle still depend on the form of f(e), which
is what gate (e) measures.

I4, a fifth line. The second form of the third addition (the form of WB5's tables, with a
share of orbits at eccentricity 0.95 to 0.995) is fitted to the paper's pairs, to both samples
as one and to each half of I4, as it was to the WB5 pairs: share and chi-square per bin beside
those of the power law. A description; no reading rests on it.

## Dated addition, 2026-12-22, 22:39 UTC: step J, pairs moving along the line joining them; plan

Written and published before the look it describes, and before step I has been run on the
sky. Descriptive; no archive query; no test.

Where it comes from. The gates of step I were run on simulated skies (their record and the
program follow in the next addition). Two of them failed: weighting the reference so that its
angles match the sky's (I5) does not free the read from the eccentricity index, because the
index acts on the speeds at a given angle. A table printed with that failure, for the
reference alone (WB5 pairs, 2 to 6 kAU, simulated), shows where it acts. Median speed of the
pairs by folded angle, for an index of 1.0, 1.6, 2.1 and 2.4:
   below 15 degrees:      0.531, 0.534, 0.537, 0.537
   15 to 30 degrees:      0.531, 0.529, 0.527, 0.526
   75 to 90 degrees:      0.527, 0.464, 0.424, 0.405
The index moves the pairs that move across the line joining the two stars and hardly those
that move along it. No speed of the sky has been looked at by angle in this record.

J1. The number of step R formed with the pairs whose folded angle lies below 30 degrees only,
sky and reference alike, in the close bin and in each wide bin, for each sample and for both
as one (anchor matched as in the tenth addition; the paper's pairs with the velocities of I1).
The reference is taken at an index of 1.0, 1.6 and 2.4 in every bin, and at the fitted ones.
Beside it, as a description, the same for 30 to 60 and 60 to 90 degrees, which lean on the
index.

J2. The tilt. With the reference at the fitted index: sky minus reference in the logarithm of
the median speed, in each of the six cells of the angle, per bin. A reference of the right
form gives a flat line; a factor on the speeds lifts the line whole; a wrong index tilts it.
Printed with 5th to 95th ranges over 2,000 resamples, and the slope across the cells beside
the slope that simulated skies give when the index is wrong by 0.5.

Gates on simulated skies, before the sky. (a) Newtonian skies drawn with an index of 2.1 at 2
to 6 kAU and the pooled fit elsewhere, J1 read from references at 1.0, 1.6 and 2.4: the mean
lies within 0.01 of 1 in each wide bin, for each start, each sample and both as one. (b) The
wide pairs' speeds multiplied by 1.05: the mean lies within 0.01 of 1.05. Where (a) or (b)
fails for a bin, J1 is not read in that bin. Printed without a pass mark: (c) the shift of J1
when the truth holds unseen companions at the matched share and the reference none; (d) its
shift when the true noise is 1.25 times the reference's; (e) its shift when the line-of-sight
dispersion of the truth is 70 km/s and the reference's 35, since the term of a missing radial
velocity lies along the line joining the stars; (f) its scatter beside that of the number
with a fitted index.

Reading fixed now, for both samples as one, in the bins where the gates pass. J1 is quoted
from the three starts with its 5th to 95th range. If the three starts agree within 0.01 on the
sky, J1 is called the read that does not depend on the index, and from then on it is quoted
beside the fitted-index number of the tenth addition. If J1 and that number differ by more
than 0.02 in a bin, the bin is said to depend on the form assumed for the eccentricities, and
J2 is the place to look for why. No verdict on a law of gravity is drawn; the values computed
for the law in the third addition belong to another statistic and to the WB5 pairs alone.

Weakness, stated now. A third of the pairs carry J1, so its range is wider. The pairs moving
along the line are those to which the radial-velocity term and any error of position angle
matter most; gate (e) measures the first. The property was seen in one bin of one sample's
reference; gate (a) is what tests it in the others.

## Dated addition, 2026-12-22, 22:40 UTC: step I, the program and its gates, before its sky run

The program is calcs/dr4_wx_idx.py (SHA-256 0daf60dac902300c4fdeb67ac69daeb3cf32c93f737baf0eed24
258c65f31b2c, one string). It imports the earlier programs of this record unchanged. Records, all
on simulated skies or on the pairs' properties: data/dr4_wx_idx_selftest.txt (31 of 31 pass),
data/dr4_wx_idx_gates.txt, data/dr4_wx_idx_skytest.txt (one simulated sky per sample through the
code path of the run). Nothing of step I has been run on the sky.

Gates (200 skies; 400 for I2 and I4).
(b) PASS. Skies drawn with an index of 2.1 at 2 to 6 kAU return 2.15 (WB5 pairs) and 2.16 (the
    paper's), scatter 0.13 and 0.22. The fit runs high by about 0.05 in both samples, at 1.6 too
    (1.65, 1.66).
(c) PASS. Replacing the catalogue's radial velocities by DR4's changes the number by +0.0003 and
    +0.0011 at 2 to 6 and 6 to 20 kAU (scatter 0.003, 0.007) and by -0.0006 at 20 to 50 kAU
    (scatter 0.021); the index is unchanged in 93 per cent of the skies at 2 to 6 kAU. With a
    true dispersion of 70 km/s where the reference has 35: -0.0001, -0.004, -0.021.
(d) PASS. A sky of index 2.1 read with 1.6 gives 0.967 at 2 to 6 kAU in each sample (0.998 when
    read with 2.1); the ratio equals the table's to fifteen decimals.
(e) FAILED, in every wide bin, from every start, in both samples. I5 on skies of index 2.1,
    1.3, 0.8, read from a reference at 1.6: 0.967, 1.022, 1.053 (WB5 pairs), 0.968, 1.019, 1.052
    (the paper's); pass mark 1 within 0.01.
(f) FAILED likewise: 1.016, 1.072, 1.101 and 1.017, 1.069, 1.100 for a factor of 1.05.
    By the plan I5 is not read in any bin. The code does what the twelfth addition describes:
    where the index of the reference is the sky's, I5 returns 1.002, 0.997, 0.995 and 1.051,
    1.046, 1.040. The method fails: matching the angles leaves the number where it was (0.967
    with the weights and 0.967 without), because the index acts on the speeds at a given angle.
    The table behind that statement is quoted in the thirteenth addition.
(g) Scatter of I5, both samples as one: 0.010, 0.014, 0.025; of the number with a fitted
    index: 0.015, 0.019, 0.027.

Three results of the simulated skies that bear on the readings, stated before the run.
1. Two samples of these sizes drawn with one index differ in fitted index with a scatter of
   0.23, 0.31 and 0.51 in the three wide bins (0.16 in the close bin). The difference of 0.6
   at 2 to 6 kAU found with the catalogue's velocities is 2.6 times its scatter.
2. Unseen companions at the matched share lower a fitted index by 0.02 at most (pooled: 0.008,
   0.014, 0.009 in the three closer bins, none in the widest), and the two samples alike to
   within 0.01. Companions at that share are not what separates the two samples' indices.
3. I4 has little power. At 2 to 6 kAU the scatter of the difference between two halves is 0.22
   to 0.34 on the WB5 pairs and 0.40 to 0.50 on the paper's, so a lead there needs a difference
   of 0.8 to 1.0 on the paper's pairs.

Choices made in the program where the plan left room.
- I4 (c): the apparent EDR3 magnitude of the fainter star. I4 (d): step N-a had used formal
  errors (chi-square above 11.829 for the difference of the two covariances); the enlarged
  version divides that chi-square by the square of the EDR3 factor of the pair's angular slice,
  the factors measured on the WB5 pairs being used for both samples; the formal version is
  printed beside it. Its scatter on simulated skies is that of random subsets of the same
  share, since the simulated releases hold no pair that changed.
- The companion shares put into the simulated skies of the paper's pairs are those of its EDR3
  read; its DR4 read did not print them.
- The admitted range of I3 is widened by the pull on the pooled index, and the noise variants
  act on the DR4 factor.
- The identity check inside the run also covers the paper's quartiles 1 to 3 and all its pairs.
- The run is made once: py -X utf8 calcs/dr4_wx_idx.py sky; about three minutes; its record is
  data/dr4_wx_idx_sky.txt.

## Dated addition, 2026-12-22, 22:47 UTC: step J, the program and its gates; one reading changed

The program is calcs/dr4_wx_rad.py (SHA-256 7e5fed1ed96a7f953f797200a8d1045eb33abeb6111eaffa7f34
a2cd7341b9e2, one string); it imports the earlier programs unchanged. Records on simulated skies:
data/dr4_wx_rad_selftest.txt (22 of 22 pass), data/dr4_wx_rad_gates.txt, data/dr4_wx_rad_skytest.txt.
Nothing of step J has been run on the sky. Columns below: 2 to 6, 6 to 20, 20 to 50 kAU.

The property of the thirteenth addition holds in every bin and in both samples' references:
for an index of 1.0, 1.6, 2.1 and 2.4 the median speed of the simulated pairs with folded angle
below 15 degrees stays within 0.01 (for instance 0.533, 0.536, 0.539, 0.540 in the WB5 close
bin), and between 75 and 90 degrees it falls by a quarter (0.527 to 0.401).

Gates (200 skies; truth index 1.6, 2.1, 1.3, 0.8).
(a) PASS in every bin, from every start, for each sample and both as one. Both as one, start
    1.6: 1.0005, 0.9938, 0.9986 (WB5 pairs 1.002, 0.995, 0.999; the paper's 1.000, 0.992,
    0.996). The same skies read on the pairs of 60 to 90 degrees from a reference at 1.6 give
    0.92, 1.05, 1.12: the dependence on the index sits in the pairs that move across the line.
(b) PASS at 2 to 6 and 6 to 20 kAU: a factor of 1.05 returns 1.0503 and 1.0425 (both as one),
    that is, the whole factor on a null that sits 0.006 low at 6 to 20 kAU. FAILED at 20 to 50
    kAU for the paper's pairs (1.0395 and 1.0374 from the starts 1.6 and 2.4; pass mark 1.04 to
    1.06; 153 pairs in that bin). By the plan J1 is not read at 20 to 50 kAU.
(c) Unseen companions at the matched share in the truth, none in the reference: J1 rises by
    +0.010, +0.011, +0.005 (both as one), as the number with all angles does (+0.011, +0.010,
    +0.003). (d) True noise 1.25 times the reference's: +0.001, +0.002, +0.005. (e) A true
    line-of-sight dispersion of 70 km/s against 35: 0.000, +0.001, +0.005.
(f) Scatter per sky, both as one: J1 0.018, 0.023, 0.046; the number with all angles and a
    fitted index 0.016, 0.018, 0.032.
J2. With the reference's index 0.5 below the truth the slope of sky minus reference across
    the angle is -0.11 per 90 degrees, with it 0.5 above +0.15, in every bin; with the index
    right it is below +0.01, and +0.02 to 0.00 when the index is fitted on the same sky.
    Scatter of the
    slope, both as one, index fitted: 0.030, 0.037, 0.053, 0.100 (close bin first). A factor
    on the speeds does not change the slope. J2 therefore measures the index from the speeds,
    independently of the count of angles that the fits of step E use.

One reading changed before the look. The thirteenth addition said that a bin "depends on the
form assumed for the eccentricities" if J1 and the fitted-index number differ by more than
0.02. On Newtonian skies that difference scatters by 0.018 and 0.021 (both as one), so the line
would be crossed by chance in about a quarter and a third of such skies. It is withdrawn. In
its place: the difference is quoted in units of that scatter, and beyond twice it (0.035 and
0.041) the bin is said to depend on the form assumed for the eccentricities.
The other sentence of that reading, that the three starts agree within 0.01, is kept as a
check of the code only: on simulated skies they agree within 0.001 by the construction of the
selection, so their agreement on the sky says nothing new. That J1 does not depend on the
index rests on gate (a).

Choices made in the program. Reference draws are selected by their own simulated angle, after
noise, geometry and the catalogue's cut. J2 for both samples as one pools the pairs without
the matching in mass and distance. The fitted-index number that J1 is compared with is that of
the tenth addition (0.9881, 0.9892); the one with DR4 radial velocities for the paper's pairs
(0.9881, 0.9886) is printed beside it. J2 prints the cells below 30 degrees at 20 to 50 kAU
as it does elsewhere; they are not J1 and are not to be quoted as J1. In the resamples the
pairs are redrawn and the reference follows them; the index is held. A marker file blocks a
second run on the sky.
The run is made once: py -X utf8 calcs/dr4_wx_rad.py sky; about one minute; its record is
data/dr4_wx_rad_sky.txt.

## Dated addition, 2026-12-22, 22:51 UTC: outcome of step I (the eccentricity index)

One run, 22:40:28 to 22:42:49 UTC, record data/dr4_wx_idx_sky.txt (program of the fourteenth
addition, unchanged). The identity lines passed before any new number: with the catalogue's
radial velocities the program returned the numbers of the sixth and tenth additions for the WB5
pairs, the paper's clean pairs, its quartiles 1 to 3, all its pairs, and both samples as one.
Ranges are 5th to 95th over 2,000 resamples. Descriptive; no test; no probability moves.

1. I1, the paper's pairs with DR4 radial velocities. Of 14,070 pairs 3,780 lack a radial
   velocity in the catalogue and 89 under the DR4 rule (clean sample: 1,388 and 41 of 6,154).
   Clean sample, index per bin: 1.5, 2.1, 1.3, 0.5 (catalogue: 1.5, 2.1, 1.3, 0.6). Numbers:
   1.0606, 0.9798, 1.0179 (catalogue: 1.0607, 0.9841, 1.0178); changes -0.0001 [-0.003, +0.004],
   -0.004 [-0.008, +0.008], +0.0001 [-0.022, +0.024]. The expectation of item 0 of the
   eleventh addition held: at 2 to 6 kAU nothing moves. On the larger selections the two wider
   bins rise: quartiles 1 to 3 by +0.009 [+0.004, +0.016] and +0.035 [-0.003, +0.049] (to 0.994
   and 1.064), all pairs by +0.008 [+0.003, +0.014] and +0.031 [-0.002, +0.047] (to 0.993 and
   1.026). At 6 to 20 kAU the rise comes through an index refitted from 1.2 to 1.3 (with the
   catalogue's index kept: +0.002 and +0.001); at 20 to 50 kAU it does not (+0.028, +0.024),
   and its ranges hold zero. Both samples as one:
   0.9881, 0.9886, 0.9356 (tenth addition: 0.9881, 0.9892, 0.9340). The radial velocities are
   not what makes the paper's bin at 2 to 6 kAU ask for 2.1, and they do not move the pooled
   read.

2. I2, the two samples' indices against chance. Paper's index minus WB5 index in the wide
   bins: +0.6, 0.0, -0.4, which is +2.6, 0.0 and -0.8 times the scatter of that difference on
   400 simulated skies drawn with one index (0.23, 0.31, 0.51). Share of those skies with a
   difference as large at 2 to 6 kAU, either sign: 0.0225 (9 of 400). Share in which the
   largest of the three wide bins is as far out as the sky's: 0.030 (12 of 400, standard error
   0.009); with unseen companions in the simulated skies 0.020 and 0.0325. Reading, by the
   line fixed beforehand (share below 0.05): the two samples' angles differ beyond chance at
   that level. The level is one in 33: it is not strong, and it concerns one bin of three.
   The count rests on the power law, which fits the paper's bin poorly (chi-square 23.7 in
   six cells).

3. I3, how far the read leans on the index.
   (a) Moving all four bins' indices together changes the pooled numbers by 0.003 at most:
       with a common shift of +0.6 they go from 0.9881, 0.9886, 0.9356 to 0.9884, 0.9913,
       0.9374. The read
       depends on the index of a wide bin RELATIVE to that of the close bin, at 0.07 per unit
       of index, with opposite signs for the two (table 1 and table 2 of the record).
   (b) The range of the pooled index over resamples with refit is 1.4 to 1.7 (close), 1.4 to
       1.8, 1.1 to 1.5 and 0.4 to 1.2. The fits with the matched companion share and with the
       noise factor times 1.25 and times 0.8 all return 1.6, 1.6, 1.3, 0.8. The admitted
       ranges are those of the resamples, with the upper end raised by the pull of companions
       (0.014 at most).
   (c) The pooled numbers, to be quoted with these ranges from now on:
         2 to 6 kAU    0.988 [0.972, 1.012] with the indices held; 0.974 to 1.002 over the
                       range of its own index; 1.002 to 0.981 over that of the close bin;
                       [0.970, 1.020] with both refitted in every resample
         6 to 20 kAU   0.989 [0.960, 1.012]; 0.974 to 1.003; 1.003 to 0.982; [0.959, 1.021]
         20 to 50 kAU  0.936 [0.899, 0.997]; 0.905 to 0.961; 0.949 to 0.929; [0.890, 1.003]
       The plan said the pooled numbers would be quoted with the values at the two ends of
       the index range; they are the second and third entries of each line. The last bracket,
       with both indices refitted in every resample, was added by the program; it holds both
       sources of uncertainty at once (0.02 to 0.03 on either side at 2 to 20 kAU), and quoting
       it is a choice made after the look. At 20 to 50 kAU it holds 1; the bracket with the
       indices held did not.
   (d) For orientation only, and with no verdict on a law. The values computed for the law in
       the third addition, for another statistic and for the WB5 pairs alone, are 1.05 and
       1.10 in the two closer wide bins. From table 1, with the close bin at 1.6, the pooled
       number at 2 to 6 kAU is 1.020 at an index of 2.1 (the paper's pairs' value) and
       reaches 1.05 between 2.6 and 2.7; at 6 to 20 kAU it is 1.083 at the end of the grid
       (3.0). The pooled angles ask for 1.4 to 1.8 and 1.1 to 1.5.
   (e) The power law is a poor form for the pooled angles in the two closer bins (chi-square
       36 and 41 in twelve cells, six per sample, with one common index; 10.5 and 7.6 in the
       two wider bins). The second form of the third addition (the form of WB5's tables with
       a share of orbits at eccentricity 0.95 to 0.995) fits better there but not well (20
       and 22; 11.7 and 9.6 in the wider bins); its share at 2 to 6 kAU is 0.16 on the paper's
       pairs and 0.08 on the WB5 pairs.

4. I4, what goes with the index. Index of each part, with the scatter of the same part on the
   simulated skies; then the difference in units of its scatter.
   (a) Pairs of nearly equal masses (mass ratio 0.9 or more) against the rest:
         WB5,  0.2 to 2 kAU   3.0 +- 0.23 (1,161 pairs) | 1.4 +- 0.10 (6,580)   +1.6, 6.2 times
         WB5,  2 to 6 kAU     2.5 +- 0.31 (667)         | 1.3 +- 0.13 (4,237)   +1.2, 3.6 times
         WB5,  6 to 20 kAU    1.9 +- 0.44 (283)         | 1.2 +- 0.15 (2,101)   +0.7, 1.5 times
         WB5,  20 to 50 kAU   0.2 +- 0.76 (71)          | 1.0 +- 0.28 (455)     -0.8, 1.0 times
         paper, 0.2 to 2 kAU  2.7 +- 0.27 (848)         | 1.2 +- 0.15 (2,702)   +1.5, 4.9 times
         paper, 2 to 6 kAU    3.0 +- 0.45 (309)         | 1.8 +- 0.21 (1,363)   +1.2, 2.4 times
         paper, 6 to 20 kAU   1.2 +- 0.67 (125)         | 1.3 +- 0.29 (654)     -0.1, 0.1 times
         paper, 20 to 50 kAU  0.3 +- 1.03 (20)          | 0.6 +- 0.47 (133)     -0.3, 0.3 times
       By the rule fixed beforehand (more than twice the scatter at 2 to 6 kAU in both samples,
       same sign) this split is a lead: a thing to check, not a result. An index of 3.0 is
       the end of the grid, so it is a lower limit, and so are the differences that rest on
       it. The second form gives the same picture: share of orbits at
       eccentricity 0.95 to 0.995 of 0.22 and 0.20 (WB5, the two closer bins) and 0.20 and 0.28
       (paper) for the pairs of nearly equal masses, against 0.06, 0.06 and 0.02, 0.12 for the
       rest.
       This is not new. This program's own descriptive read of 2026-12-11 (LOG.md, entry of
       that date; data/dr4_t3_clean_twins.txt) was already on DR4 motions and on these same
       pairs of the paper, split by the difference of magnitude of the two stars. It noted
       that alike pairs below 6 kAU "are slow and move along the line joining them", and that
       at 6 to 30 kAU they were 12 to 17 per cent fast, which it left unexplained. A published
       study of EDR3 pairs reports such a population (Hwang, El-Badry, Rix et al. 2022, ApJL
       933, L32, arXiv:2205.05690: among wide pairs of equal masses at 400 to 1,000 AU, an
       excess of orbits with eccentricity 0.95 to 1). New here: the WB5 pairs, which share no
       pair with the paper's; a split by mass ratio; a scatter measured on simulated skies.
       It is seen out to 6 kAU.
       It does not bring the two samples together. Among the pairs of unequal masses the
       paper's bin at 2 to 6 kAU still asks for 1.8 where the WB5 pairs ask for 1.3 (a
       difference of 0.5; the two parts' scatters, added in quadrature, give 0.25). The
       paper's sample holds more pairs of nearly equal masses (24 against 15 per cent in the
       close bin, 18 against 14 at 2 to 6 kAU); that works toward the difference between the
       samples but accounts for about 0.06 of the 0.6 (five points of share times 1.2).
   (b) Nearer against farther half, at 2 to 6 kAU: WB5 1.5 and 1.5; paper 1.8 and 2.4 (1.5
       times the scatter). Not a lead.
   (c) Brighter against fainter half: WB5 1.4 and 1.6; paper 2.0 and 2.2. Not a lead.
   (d) Pairs whose motion changed between the releases (chi-square of step N-a divided by
       the square of the EDR3 error factor: 526 of 15,553 WB5 pairs, 479 of 6,153 of the
       paper's) against the rest, at 2 to 6 kAU: WB5 1.4 and 1.5; paper 2.2 and 2.1. Not a
       lead. At 6 to 20 kAU the paper's changed pairs give 3.0 against 1.2 (2.2 times the
       scatter; with formal errors 2.6 against 1.0, 2.7 times) and the WB5 ones 0.1 against
       1.4 (1.7 times, the other way; with formal errors 1.0 against 1.3): opposite signs, so
       nothing is made of it.

5. I5, the read weighted by angle of the twelfth addition, was not read: its gates had failed
   (fourteenth addition).

6. What stands.
   (a) The missing radial velocities are not the reason for the index of 2.1; the candidate
       that the eleventh addition set out to check is closed.
   (b) The two samples' angles differ at 2 to 6 kAU beyond chance at the level of 0.03. The
       difference does not follow the noise factor or companions at the matched share, and,
       within the little power of I4, neither distance, brightness nor a change of motion
       between the releases. It remains unexplained.
   (c) Pairs of nearly equal masses ask for an index higher by 1.2 to 1.6 than other pairs,
       out to 6 kAU, in both samples. The reference gives every pair of a bin one index; for
       a mixed population that is the wrong form. Whether this explains the poor chi-square
       of the power law is not shown: in the paper's bin at 2 to 6 kAU the pairs of unequal
       masses alone still give 21 in six cells, and in the WB5 close bin those of nearly
       equal masses give 24.
   (d) The pooled read depends on the difference between a wide bin's index and the close
       bin's. With both refitted (a bracket chosen after the look, see 3(c)) it is 0.99 [0.97,
       1.02], 0.99 [0.96, 1.02], 0.94 [0.89, 1.00].
   (e) Not done: a reference that gives pairs of nearly equal masses their own index; the
       read on unequal pairs alone. Step J (thirteenth addition), which is built to avoid
       the index, comes next.

## Dated addition, 2026-12-22, 22:51 UTC: step K, the reads without pairs of nearly equal masses; plan

Written and published before the look it describes. Descriptive; no archive query; no test.
Step J has been run (22:47 UTC) and its outcome follows in an addition of its own; this plan is
written with its record in hand, and says so where it leans on it.

Why. Step I found that pairs of nearly equal masses (mass ratio 0.9 or more) ask for a much
higher eccentricity index than other pairs, out to 6 kAU, in both samples. The record of step J
shows that the speeds, taken by angle, do not agree with the power law that the count of angles
asks for, in every bin out to 20 kAU (slope of sky minus reference across the angle: +0.14,
+0.20, +0.13 per 90 degrees for both samples together, where a right index gives +0.02), and
that the number on pairs moving along the line (J1) is 0.959 and 0.970. Two candidates were
named for the slope: a minority of very eccentric orbits over a less eccentric majority, and
unseen companions. The split by mass ratio was fixed in the plan of step I before its look.

K1. The number of step R (all angles, index fitted on the part's own angles) and J1 (folded
    angle below 30 degrees, reference at 1.6 in every bin) for the pairs of mass ratio below
    0.9, close and wide alike: each sample and both as one (anchor matched). Beside them, as a
    description, the same for the pairs of mass ratio 0.9 or more.
K2. The tilt of step J (sky minus reference in the logarithm of the median speed, by angle,
    reference at the part's own fitted index; slope per 90 degrees) for the pairs of unequal
    masses and for those of nearly equal masses, per bin, each sample and both together.
K3. On simulated skies only: the slope of the tilt and the shift of J1 when the truth holds
    unseen companions at the matched share, at twice and at four times that share, and the
    reference none.

Gates. Inside the run on the sky, before any new number: with all pairs kept the program
returns 0.9881, 0.9892, 0.9340 (tenth addition) and J1 = 0.9589, 0.9698 (record of step J); the
run stops if not. On simulated skies with the properties of the pairs of unequal masses: (a)
Newtonian skies, J1 within 0.01 of 1 in the mean; (b) speeds of the wide pairs times 1.05, J1
within 0.01 of 1.05; where either fails in a bin, J1 of that part is not read in that bin.
Printed without a pass mark: the scatter per sky of the number, of J1 and of the slope, for
each part.

Readings fixed now, for both samples together.
- The tilt, in the three closer bins. If the slope of the pairs of unequal masses lies within
  twice its scatter of the value that a right index gives on simulated skies, in each of the
  three bins: "the tilt belongs to the pairs of nearly equal masses". If it lies beyond in each
  of the three: "the form is wrong for the pairs of unequal masses too". Otherwise the bins
  are listed and nothing is concluded.
- J1 of the pairs of unequal masses, at 2 to 6 and 6 to 20 kAU: quoted with its range; within
  twice its scatter of its Newtonian mean it is said not to differ from 1, otherwise it is
  said to differ, with the sign.
- K3: if companions at up to four times the matched share give a slope of at least half the
  sky's (0.07, 0.10, 0.06 in the three closer bins), "unseen companions can make the tilt",
  with the share needed; otherwise "companions at up to four times the matched share do
  not".
No verdict on a law of gravity is drawn. Weakness, stated now: the masses come from the G
magnitudes, so "nearly equal masses" means nearly equal brightness; a pair of unequal masses
with an unseen companion in the fainter star can pass for an equal one and the reverse.

## Dated addition, 2026-12-22, 22:53 UTC: outcome of step J (pairs moving along the joining line)

One run, 22:47:47 to 22:48:36 UTC, record data/dr4_wx_rad_sky.txt (program of the fifteenth
addition, unchanged). The identity lines passed before any new number. Ranges are 5th to 95th
over 2,000 resamples with the index held. The paper's pairs are read with DR4 radial
velocities. Descriptive; no test; no probability moves. Columns: 2 to 6 kAU, then 6 to 20 kAU.
"Matched share" is the share of pairs with an unseen companion that the fast tail of each bin
asks for (step R).

1. J1, the pairs with folded angle below 30 degrees (WB5: 1,763 and 804 wide pairs against
   2,869 close; the paper's: 676 and 271 against 1,265; both as one: 2,439 and 1,075 against
   4,134). Reference at an index of 1.6 in every bin:
       both samples as one    0.959 [0.936, 0.993]    0.970 [0.933, 1.014]
       WB5 clean pairs        0.950 [0.921, 0.988]    0.996 [0.941, 1.035]
       the paper's            0.976 [0.930, 1.045]    0.914 [0.815, 0.992]
   From references at 1.0 and 2.4 the pooled numbers are the same to 0.0004 (a check of the
   code, as the fifteenth addition said). At 20 to 50 kAU J1 was not read: gate (b) had failed
   there for the paper's pairs.
   Beside the number with all angles and a fitted index (0.99 [0.97, 1.02] and 0.99 [0.96,
   1.02] with the indices refitted, sixteenth addition): J1 is lower by 0.029 and 0.019, which
   is 1.7 and 0.9 times the scatter of that difference on Newtonian skies (0.0175, 0.0206). By
   the reading as changed in the fifteenth addition (beyond twice the scatter) neither bin is
   said to depend on the form assumed for the eccentricities. Over the resamples the
   difference is [-0.051, -0.005] and [-0.050, +0.022]: the first range excludes zero, though
   the rule fixed beforehand is not met. The record of the run still prints, for 2 to 6 kAU,
   the sentence of the line of 0.02 that was withdrawn before the run; that sentence is void.
   Against its own value on Newtonian skies (1.0005 and 0.994, scatter 0.018 and 0.023) the
   pooled J1 lies 2.3 and 1.1 times the scatter below. At the matched share unseen companions
   do not explain that: they raise J1 by 0.01. A larger share among the close pairs was not
   tested.

2. The other ranges of angle (description). Both samples as one, reference at 1.6 in every
   bin: 30 to 60 degrees 1.017 [0.984, 1.052] and 1.040 [0.997, 1.093]; 60 to 90 degrees 0.998
   [0.965, 1.041] and 1.014 [0.971, 1.057]. With the fitted indices (1.6, 1.6, 1.3): 1.017 and
   1.021; 0.998 and 0.963 [0.922, 1.004]. Over the three ranges of angle and the indices 1.0,
   1.6 and 2.4 the pooled number runs from 0.959 to 1.042 at 2 to 20 kAU; the largest is 1.042
   [1.000, 1.095], at 30 to 60 degrees and 6 to 20 kAU with an index of 1.0, where the angles
   ask for 1.3.
   The samples apart, at 2 to 6 kAU, by range of angle: WB5 pairs 0.950, 1.003, 0.972 (index
   1.6 in every bin); the paper's 0.976, 1.032, 1.061 (within 0.001 of that from 1.0 and 2.4)
   and 0.976, 1.070, 1.171 with its fitted indices. The paper's high number in that bin (1.061
   with all angles) sits in the pairs that move across the line, and it grows when the index
   at 2 to 6 kAU is raised above the close bin's (2.1 against 1.5).

3. J2, the tilt: sky minus reference in the logarithm of the median speed, by angle, with the
   reference at the fitted index. Slope per 90 degrees, close bin first:
       WB5      +0.144 [+0.094, +0.187]  +0.167 [+0.104, +0.238]  +0.112 [+0.034, +0.202]
                +0.105 [-0.128, +0.285]
       paper's  +0.077 [+0.007, +0.144]  +0.352 [+0.211, +0.424]  +0.157 [-0.009, +0.332]
                +0.031 [-0.380, +0.295]
       both     +0.138 [+0.094, +0.175]  +0.197 [+0.144, +0.254]  +0.128 [+0.045, +0.197]
                +0.119 [-0.092, +0.260]   (pooled without the matching)
   On simulated skies a reference with the right index, fitted, gives +0.02, +0.02, +0.01,
   0.00 with a scatter of 0.030, 0.037, 0.053, 0.100; a reference whose index is 0.5 above the
   truth gives +0.15. The pooled slopes are 4.0, 4.8 and 2.2 times the scatter above the first
   in the three closer bins and have the size of the second.
   Cell by cell, both samples together (0 to 15, ..., 75 to 90 degrees):
       0.2 to 2 kAU   +0.069, +0.016, +0.008, +0.042, +0.113, +0.165
       2 to 6 kAU     +0.010, -0.009, +0.016, +0.066, +0.114, +0.156
       6 to 20 kAU    +0.003, +0.016, +0.059, +0.036, +0.084, +0.116
   The speeds, taken by angle, do not agree with the reference that the count of angles asks
   for. Pairs moving across the line (above 60 degrees) are faster than that reference by 9 to
   18 per cent in every bin out to 20 kAU; pairs moving along it (below 30 degrees) by -1 to 7
   per cent. The counts ask for an index of 1.6, 1.6, 1.3; the speeds for one 0.4 to 0.6
   lower. Without unseen companions a single power law does not give both in the two closer
   bins; at 6 to 20 kAU the evidence is weaker (2.2). Because the tilt is nearly the same in
   the close bin and in the wide bins, most of it cancels in the number of step R (table 3 of
   step I: a common change of the index of up to 0.5 moves that number by less than 0.003 at
   2 to 20 kAU).
   Two candidates, not separated here. (i) A mixed population: a minority of very eccentric
   orbits, which fill the cells of small angle, over a majority with less eccentric orbits
   than an index of 1.6 gives; the minority raises the count of small angles while the speeds
   across the line are the majority's. The pairs of nearly equal masses of step I may be part
   of such a minority; without them the index of the WB5 pairs falls only by 0.1 to 0.2. (ii)
   Unseen companions, which add a velocity in a random direction and matter most for the slow
   pairs that move across the line; the slope they produce was not put through the simulated
   skies.
   One cell stands apart: the close pairs below 15 degrees, +0.069 [+0.042, +0.099] where the
   next cell has +0.016 (WB5 +0.078, the paper's +0.055). J1 is a ratio of wide to close pairs
   in the cells below 30 degrees. By the cells' values this one accounts for more than half
   of J1's deficit: with +0.016 there J1 would be about 0.985 and 0.996 (an estimate without
   the matching, made after the look).

4. What stands.
   (a) The read built not to depend on the index of a power law gives 0.96 [0.94, 0.99] and
       0.97 [0.93, 1.01] for both samples as one, against 0.99 [0.97, 1.02] and 0.99 [0.96,
       1.02] with all angles and a fitted index; the two differ by 1.7 and 0.9 times the
       scatter of their difference. Neither shows the wide pairs faster than the close ones.
   (b) For each range of angle, with one index from 1.0 to 2.4 common to all bins, the pooled
       number at 2 to 20 kAU lies between 0.96 and 1.04 (ranges 0.93 to 1.10); the samples
       apart spread more.
   (c) The reference (a power law, no unseen companions) does not describe the speeds by
       angle: slopes 4.0, 4.8 and 2.2 times the scatter above those of a right, fitted
       reference. Whether the form or companions is at fault is open. A common error of the
       index mostly cancels between the bins; the excess of the close pairs below 15 degrees
       does not.
   (d) J1 does not depend on the index of a power law (gate (a)); it is not free of a wrong
       form or of companions. The cell that lowers it, close pairs moving straight along the
       line, is one in which the reference fails by 0.07.
   (e) Not done here: the same reads without the pairs of nearly equal masses, and the slope
       that unseen companions give on simulated skies. Both are step K (seventeenth addition).

## Dated addition, 2026-12-22, 23:01 UTC: step K, the program and its gates; one reading changed

The program is calcs/dr4_wx_uneq.py (SHA-256 3999b6b119758422a197ef03a00853e6197a517a6bed0840e977
f5ee7dd33b39, one string); it imports the earlier programs unchanged. Records on simulated skies:
data/dr4_wx_uneq_selftest.txt (28 of 28 pass), data/dr4_wx_uneq_gates.txt,
data/dr4_wx_uneq_skytest.txt. Nothing of step K has been run on the sky. The parts: pairs of
unequal masses, WB5 6,580, 4,237, 2,101, 455 in the four bins and the paper's 2,702, 1,363, 654,
133; pairs of nearly equal masses 1,161, 667, 283, 71 and 848, 309, 125, 20.

Gates for the pairs of unequal masses (200 skies; columns 2 to 6, 6 to 20, 20 to 50 kAU).
(a) PASS in every bin: both as one 1.002, 0.997, 1.004 (WB5 1.0005, 0.995, 1.008; the paper's
    1.002, 0.998, 0.992).
(b) PASS at 2 to 6 and 6 to 20 kAU (both as one 1.052, 1.045); FAILED at 20 to 50 kAU for the
    paper's pairs (1.036; pass mark 1.04 to 1.06). J1 of this part is not read at 20 to 50 kAU.
For the pairs of nearly equal masses the same gates fail in all three bins (too few pairs);
their J1 is printed as a description and carries that label.
Scatter per sky, pairs of unequal masses, both as one: the number 0.017, 0.020, 0.033; J1
0.022, 0.027, 0.052; the slope with a right, fitted index 0.035, 0.044, 0.058, 0.115 about a mean
of +0.02, +0.01, +0.01, +0.01 (close bin first). For the pairs of nearly equal masses the
scatter of the slope is 0.07, 0.11, 0.15 in the three closer bins.

K3 is complete, since it needs no sky. Slope of the tilt on simulated skies of all pairs, both
samples together, close bin, 2 to 6 and 6 to 20 kAU:
    no companions                  +0.023, +0.011, +0.010
    the matched share              +0.023, +0.013, +0.014
    twice the matched share        +0.024, +0.017, +0.016
    four times the matched share   +0.027, +0.024, +0.017
The sky gave +0.138, +0.197, +0.128 (eighteenth addition). Reading, by the line fixed in the
plan (half the sky's slope): companions at up to four times the matched share do not make
the tilt. The second candidate of the eighteenth addition is set aside to that extent: it
holds for companions as the reference draws them (an added velocity of 0.05 to 2 km/s per
axis, a share that does not depend on the orbit). Such companions raise J1 (by +0.010, +0.022
and +0.049 at 2 to 6 kAU for one, two and four times the share), and the sky's J1 lies below 1.

One reading changed before the look. The plan's first reading would say "the tilt belongs to
the pairs of nearly equal masses" whenever the pairs of unequal masses show none; a simulated
sky without any tilt printed that sentence. An absent tilt in one part does not show where
it sits. And at 6 to 20 kAU the reading cannot decide: pairs of unequal masses with exactly
the slope of all pairs would lie 1.99 times the scatter from a right index. The reading is
therefore restated for the two closer bins only (0.2 to 2 and 2 to 6 kAU): if the slope of the
pairs of unequal masses lies within twice its scatter of the right-index value in both, "the
pairs of unequal masses show no tilt beyond chance in the two closer bins"; if beyond in
both, "the tilt is in the pairs of unequal masses too"; otherwise the bins are listed. The
slope at 6 to 20 kAU is printed without a reading. The record of the run prints the plan's
older sentence; where the two differ, this one holds.
The second reading (J1 of the pairs of unequal masses against its Newtonian mean) stays as
written, with this said beforehand: a value equal to that of all pairs (0.959 at 2 to 6 kAU)
would lie 1.98 times the scatter below the mean, on the edge of the line, so that reading can
barely tell the part from the whole. The number is quoted with its distance in scatters.

Choices made in the program. Each part's cells of mass and distance are the terciles of its
own close pairs. The simulated skies are drawn for all pairs of a sample and then split. The
identity lines inside the run also cover the four slopes of step J. The run is made once:
py -X utf8 calcs/dr4_wx_uneq.py sky; about one and a half minutes; its record is
data/dr4_wx_uneq_sky.txt; a marker file blocks a second run.

## Dated addition, 2026-12-22, 23:07 UTC: outcome of step K (without pairs of nearly equal masses)

One run, 23:01:10 to 23:02:13 UTC, record data/dr4_wx_uneq_sky.txt (program of the nineteenth
addition, unchanged). The identity lines passed before any new number, those of step J's J1
and slopes included. Ranges are 5th to 95th over 2,000 resamples with the index held. The
paper's pairs are read with DR4 radial velocities. Descriptive; no test; no probability moves.
Columns: 2 to 6, 6 to 20, 20 to 50 kAU unless said. Pairs of unequal masses (mass ratio below
0.9) are 18,225 of the 21,709 clean pairs of the two samples.

1. K1, the number of step R on the pairs of unequal masses (all angles, the part's own index):
       both as one   0.984 [0.965, 1.006]   0.983 [0.959, 1.014]   0.977 [0.914, 1.022]
       WB5           0.963 [0.941, 0.985]   0.992 [0.957, 1.021]   0.923 [0.891, 0.999]
       the paper's   1.061 [1.018, 1.097]   0.961 [0.895, 1.001]   1.028 [0.963, 1.144]
   Fitted indices: 1.4, 1.4, 1.3, 0.9 (both; close bin first), 1.4, 1.3, 1.2, 1.0 (WB5), 1.2,
   1.8, 1.3, 0.6 (the paper's). On Newtonian skies the pooled number of this part averages
   1.002, 0.994, 0.997 with a scatter of 0.017, 0.020, 0.033; the sky lies 1.1, 0.5 and 0.6
   times the scatter below.
   Against all pairs (0.988, 0.989, 0.936, sixteenth addition): the two closer bins move by
   -0.004 and -0.006; the widest rises to 0.977 and its range holds 1. The pairs of nearly
   equal masses read 1.009 [0.958, 1.068], 1.015 [0.961, 1.071] and 0.829 [0.788, 0.898] (976,
   408 and 91 wide pairs; a description). Without those 91 pairs the widest bin rises by
   0.04, which is 1.3 times the scatter; by the tables of step I about half of that rise comes
   from the refitted indices (close bin 1.6 to 1.4, widest bin 0.8 to 0.9), not from the
   speeds. The widest bin of the WB5 pairs alone stays low (0.923 [0.891, 0.999]).

2. K1, J1 (folded angle below 30 degrees, reference at 1.6) on the pairs of unequal masses,
   at 2 to 6 and 6 to 20 kAU:
       both as one   0.948 [0.917, 0.978]   0.942 [0.902, 0.993]
       WB5           0.931 [0.896, 0.967]   0.979 [0.915, 1.022]
       the paper's   0.980 [0.924, 1.049]   0.837 [0.758, 0.945]
   On Newtonian skies the pooled J1 of this part averages 1.002 and 0.997 with a scatter of
   0.022 and 0.027. Reading, by the line fixed beforehand: it differs from 1, below, in both
   bins (2.5 and 2.0 times the scatter; the second is on the edge of the line). It was not
   read at 20 to 50 kAU (gate). For all pairs J1 was 0.959 and 0.970: its low value is not
   carried by the pairs of nearly equal masses; without them it is lower. For the pairs of
   nearly equal masses J1 is 1.02 and 1.09, a description only, since its gates failed there.
   The samples apart: at 2 to 6 kAU the WB5 pairs lie 2.6 times their scatter below and the
   paper's 0.6; at 6 to 20 kAU the paper's 3.2 and the WB5 pairs 0.5. Both bins share one set
   of close pairs, so they are not independent. As said beforehand, this reading can barely
   tell the part from the whole: the changes from all pairs (-0.011, -0.028) are 0.5 and 1.0
   times the scatter.

3. K2, the tilt (slope per 90 degrees of sky minus reference in the logarithm of the median
   speed; in brackets the range; then its distance from the slope of a correct, fitted index
   on simulated skies, in units of the scatter), both samples together, close bin first:
       unequal masses        +0.082 [+0.038, +0.124], 1.7    +0.164 [+0.115, +0.224], 3.4
                             +0.145 [+0.052, +0.233], 2.3    +0.132 [-0.123, +0.292], 1.0
       nearly equal masses   +0.305 [+0.214, +0.404], 3.8    +0.178 [+0.049, +0.408], 1.8
                             +0.100 [-0.066, +0.280], 0.6    -0.075 [-0.503, +0.548], -0.4
   Reading as restated in the nineteenth addition (the two closer bins): within twice the
   scatter in the close bin, beyond it at 2 to 6 kAU; the bins are listed and nothing is
   concluded about where the tilt sits. The bin at 6 to 20 kAU (2.3) carries no reading. What
   the numbers show: in the close bin, each part against its own fitted index (1.4 and 2.8;
   all pairs 1.6), the slope is +0.082 for the pairs of unequal masses and +0.305 for those of
   nearly equal masses (all pairs +0.138); part of the change comes from the change of index.
   At 2 to 6 kAU the pairs of unequal masses keep it (+0.164 against +0.197 for all). The
   samples apart, unequal masses, three closer bins: WB5 +0.075, +0.145, +0.085; the paper's
   +0.005, +0.268, +0.203.
   The cell that stood apart in step J, close pairs below 15 degrees, is +0.079 [+0.046,
   +0.110] for the pairs of unequal masses and +0.028 [-0.039, +0.089] for those of nearly
   equal masses: it is not a matter of the nearly equal pairs.

4. K3 (complete before the run, nineteenth addition): unseen companions at up to four times
   the matched share, as the reference draws them, do not make the tilt.

5. A note of arithmetic, made after the look and approximate (the reference of both samples
   together was not printed cell by cell). For the WB5 pairs at 2 to 6 kAU a reference of
   index 1.6 has median speeds of 0.534, 0.529, 0.520, 0.502, 0.482, 0.464 in the six cells of
   the angle (record of step J's gates). With the differences of step J for both samples
   (+0.010, -0.009, +0.016, +0.066, +0.114, +0.156) the sky's medians come out near 0.54, 0.52,
   0.53, 0.54, 0.54, 0.54: the same at every angle, which is what an index of 1.0 gives (0.531
   to 0.527). The count of angles is not that of an index of 1.0: the six cells hold 0.19,
   0.18, 0.16, 0.16, 0.15, 0.16 of the pairs (1,256, 1,183, 1,052, 1,072, 991, 1,022), where an
   index of 1.0 gives 0.160 to 0.170 in each (record of step I's gates, WB5 pairs at 2 to 6
   kAU). Speeds as for an index near 1, counts as for a higher one.
   The second form of the third addition is a candidate of that kind: a power law of index
   1.05 with a share of orbits at eccentricity 0.95 to 0.995. Its fit to the angles (step I)
   gave shares of 0.08, 0.10, 0.04, 0.00 for both samples with chi-square 20, 22, 12, 10 in
   twelve cells, against 36, 41, 10.5, 7.6 for the power law: still a poor fit in the two
   closer bins and no better in the wider. Its speeds by angle were never printed, and
   whether a reference of that form removes the tilt has not been tested.

6. What stands.
   (a) Without the pairs of nearly equal masses both samples as one read 0.98 [0.96, 1.01],
       0.98 [0.96, 1.01] and 0.98 [0.91, 1.02] (indices held). The widest pooled bin is no
       longer low beyond its range; that of the WB5 pairs still is.
   (b) Unseen companions at up to four times the matched share, as the reference draws them,
       do not make the tilt. At 2 to 6 kAU the pairs of unequal masses show it (3.4 times the
       scatter); in the close bin not beyond twice (1.7).
   (c) J1 of the pairs of unequal masses is 0.95 [0.92, 0.98] and 0.94 [0.90, 0.99], below its
       Newtonian value. The reference fails in the cells that J1 uses (close pairs below 15
       degrees, +0.08), so this says something about the reference before it says anything
       about the pairs.
   (d) Not done: a reference of the second form, fitted to the counts and to the speeds by
       angle together, and the number read against it (step R used that form with a share of
       0.20 as a variant, not fitted this way); whether the errors of the proper
       motions of two close stars have a preferred direction along the line joining them,
       which would raise the cell below 15 degrees in the close bin.

## Dated addition, 2026-12-22, 23:09 UTC: step F, a two-part reference fitted on counts and speeds; plan

Written and published before the look it describes. Descriptive; no archive query; no test.

Why. Steps J and K: in every bin out to 20 kAU the sky's median speed is nearly the same at
every angle between relative velocity and separation, as orbits of index near 1 give, while
the count of angles asks for more motion along the line (index 1.6, 1.6, 1.3 for both samples
together). A single power law cannot do both; unseen companions do not make the difference; it
does not sit in the pairs of nearly equal masses alone. The second form of the third addition
(a power law with a share of orbits at eccentricity 0.95 to 0.995) is a candidate.

F1. The form: f(e) = (1 - w) x (power law of index a) + w x (uniform between 0.95 and 0.995),
    per separation bin; a on a grid from 0.0 to 3.0 in steps of 0.1, w from 0.00 to 0.40 in
    steps of 0.02. With w = 0 it is the power law used so far; with a = 1.05 it is the second
    form. It is fitted, per bin, for each sample and for both together, on two things that a
    factor on the speeds leaves unchanged: the counts of pairs in the six cells of the folded
    angle, and the logarithm of the median speed in each cell minus its mean over the six
    cells. Chi-square: the term of the counts as in the fits so far, plus the term of the six
    centred medians with their covariance from resampling the pairs. Printed: a, w and their
    half-unit likelihood ranges; the two terms of the chi-square; the same with w = 0 and with
    a = 1.05.
F2. The number of step R (all angles) against the reference of the fitted form in every bin,
    for each sample and both as one (anchor matched), with 5th to 95th ranges over resamples
    in which the form is refitted. Beside it J1 and the slope of the tilt that is left.
F3. The same for the pairs of unequal masses (the part of step K), as a description.

Gates on simulated skies, before the sky.
(a) Skies drawn with the two-part form (a = 1.0; w = 0.10, 0.10, 0.04, 0.00 from the close
    bin outward): the fit returns a within 0.1 and w within 0.03 in the mean in the three
    closer bins; the number lies within 0.01 of 1 in each wide bin; with the wide pairs' speeds
    times 1.05 it lies within 0.01 of 1.05. Where this fails for a bin the number is not read
    in that bin.
(b) Skies drawn with the power law (1.6, 1.6, 1.3, 0.8): the number from the two-part fit lies
    within 0.01 of 1.
Printed without a pass mark: (c) the skies of (a) read as the record has read the sky so far
(one power law fitted on the counts): the mean number, which is the error of the numbers
quoted so far if the two-part form were the truth, and the slope of the tilt, to be set beside
the sky's (+0.14, +0.20, +0.13); (d) the scatter per sky of the number; (e) the distribution
over the skies of (a) of the second term of the chi-square.

Readings fixed now, for both samples together.
- The form, in each of the three closer bins: if the second term of the chi-square at the
  best fit lies below the 95th percentile of its values on the skies of (a), "the two-part form
  describes the counts and the speeds by angle in this bin"; otherwise "it does not", and the
  number of that bin is said to rest on a form that is not validated.
- The number: quoted with its range and with its distance from its mean on the Newtonian
  skies of (a) in units of the scatter; within twice the scatter it is said not to differ
  from 1.
- No verdict on a law of gravity is drawn.

Weakness, stated now. The window of the share (0.95 to 0.995) is taken from WB5's tables and
is not fitted. Errors of the proper motions that point along the line joining two stars would
pass for a share. Two more parameters per bin widen every range.

## Dated addition, 2026-12-22, 23:11 UTC: step F, the plan amended before any look; a part F4 added

Nothing of step F has been run on the sky. Four changes to the plan of the twenty-first
addition, and one part added.

1. The reading on the form. As written it looked at the speeds' term of the chi-square alone,
   which can pass beside counts that fit badly. It is replaced: in each of the three closer
   bins the minimised total chi-square and each of its two terms are set against their 95th
   percentiles on the simulated skies of gate (a), fitted in the same way. All three below:
   "no discrepancy is detected between the two-part form and the counts and speeds by angle in
   this bin". Otherwise: "the two-part form does not describe this bin", with the term that
   fails, and the number of that bin rests on a form that is not validated. Passing is not
   proof of the form.
2. One more gate, (a2): skies whose two-part truth differs from bin to bin and lies off the
   grid (a = 1.25, 0.85, 1.15, 0.95 and w = 0.13, 0.05, 0.09, 0.03 from the close bin outward).
   The number must lie within 0.01 of 1 in the mean, as in (a); a bin that fails is not read.
   Printed with every gate: the number of skies, the standard error of each mean, the share of
   fits that end at an edge of the grid, and the correlation of the fitted a and w.
3. Corrections of the plan's text. The grid of a (steps of 0.1) does not contain 1.05; the
   second form is evaluated at a = 1.05 beside the grid. Against the power law the two-part
   form has one more parameter per bin, not two. The factor of 1.05 in the gates multiplies
   the orbital speeds before noise, geometric terms and the catalogue's cut are applied, as in
   every gate of this record.
4. The statement of step K that the sky's median speed is the same at every angle was an
   approximate reconstruction; F1 prints the medians themselves.

F4, the direction of the errors. The alternative to a share of very eccentric orbits is an
error of the proper motions that points along the line joining the two stars. The difference
between the two releases, D = relative proper motion in EDR3 minus that in DR4 (step N-a),
holds errors and almost no orbital motion. For each sample and all its pairs, by angular
separation (below 2, 2 to 4, 4 to 10, 10 to 30, above 30 arcseconds): the robust width (half
the 16th to 84th percentile range) of the component of D along the line joining the stars and
of the component across it, each divided by its formal error (from the difference of the two
covariances), and their ratio, with a 5th to 95th range over 2,000 resamples. Gate on simulated
releases, whose errors have no preferred direction beyond their covariances: the ratio is 1
within 0.02 in the mean in every slice; a slice that fails is not read. Reading fixed now: a
ratio whose range lies wholly above 1.05 in a slice: "the errors point along the line in this
slice"; wholly below 0.95: "across it"; otherwise "no preferred direction is seen". Errors
common to both releases do not show in D; this check cannot exclude them.

## Dated addition, 2026-12-22, 23:24 UTC: step F, the program and its gates, before its sky run

The program is calcs/dr4_wx_form.py (SHA-256 efb529fe38a527d81733b3c7016fd1fb12797dde0a66b8ba921e
c9c9151b07fa, one string); it imports the earlier programs unchanged. Records on simulated skies:
data/dr4_wx_form_selftest.txt (25 of 25 pass), data/dr4_wx_form_gates.txt,
data/dr4_wx_form_skytest.txt. Nothing of step F has been run on the sky.

Gates (200 skies; both samples; columns 2 to 6, 6 to 20, 20 to 50 kAU unless said).
- The fit, gate (a): a = 1.00, 1.01, 0.99 and w = 0.106, 0.107, 0.044 in the three closer bins
  (truth 1.0 and 0.10, 0.10, 0.04): PASS. Fits ending at an edge of the grid: none, none, 0.09
  (all at w = 0). Correlation of the fitted a and w: -0.45, -0.53, -0.53.
- The number: (a) 1.001, 0.996, 0.993; with the speeds times 1.05: 1.051, 1.044, 1.0385; (a2)
  1.002, 0.998, 1.000; (b) 1.000, 0.998, 0.999. PASS at 2 to 6 and 6 to 20 kAU. FAILED at 20
  to 50 kAU (the factor returns 1.0385 for both as one, 1.0395 and 1.036 for the samples; pass
  mark 1.04 to 1.06). The number is not read at 20 to 50 kAU.
- F4: PASS in all ten slices (ratio 0.998 to 1.009 on simulated releases).

What the numbers quoted so far would be worth if the two-part form were the truth (gate (c),
no pass mark). The skies of (a), read as this record has read the sky (one power law fitted
on the counts): fitted index 1.65, 1.65, 1.21, 0.99 from the close bin outward; number 0.9995,
0.982, 0.973 (scatter 0.016, 0.017, 0.033); slope of the tilt +0.19, +0.18, +0.06, 0.00 from
the close bin outward (scatter 0.03, 0.04, 0.06, 0.11), where the sky has +0.14, +0.20, +0.13,
+0.12. The skies of (a2): 0.987, 0.985, 0.978 and +0.24, +0.10, +0.14, +0.04. Stated before the
run: a population of that kind does give a tilt of the sign and size the sky shows in the two
closer bins; and where the share differs between the close bin and a wide bin the number with
one power law errs, low by up to 0.03 in these examples, while it does not err where the
shares are equal.

The reading on the form, measured on simulated skies. Skies drawn with the form itself meet
its three conditions in 0.885 to 0.900 of cases, so a true form is refused in about one bin of
nine. At 6 to 20 kAU the skies of (a) fitted without any share still pass in 0.72 of cases: in
that bin the reading cannot tell the two-part form from a power law. In the two closer bins
they never pass.

Choices made in the program. The term of the counts is the likelihood-ratio statistic on six
cells (Pearson's is printed beside it; the fits of the earlier steps used eighteen cells). The
term of the speeds drops the sixth cell. Both samples together: the two samples' terms summed
at one form. In the resamples counts, medians and reference are redrawn and the covariance is
held; the range of J1 holds the form. The scatter of the number with the fitted form is 0.015
at 2 to 6 kAU, against 0.016 with one power law. F4: a pair is left out if either diagonal
element of the difference of the covariances is not positive; the widths are expected near
1.5, not 1, since the formal errors are too small (step N-a); the clean samples hold no pair
below 4 arcseconds, and the paper's sample has 265 pairs below 2 (its ratio scatters by 0.08).
At 20 to 50 kAU the fit, the medians and the slope are still printed; only the number is
withheld. The part of the pairs of unequal masses (F3) has no gates of its own and is a
description.
The run is made once: py -X utf8 calcs/dr4_wx_form.py sky; about two minutes; its record is
data/dr4_wx_form_sky.txt; a marker file blocks a second run.

## Dated addition, 2026-12-22, 23:30 UTC: outcome of step F (two-part reference; direction of errors)

One run, 2026-12-22 23:24:52 to 23:26:39 UTC, record data/dr4_wx_form_sky.txt (program of the
twenty-third addition, unchanged). The identity lines passed before any new number. Ranges are
5th to 95th over 2,000 resamples, with the form refitted in each unless said. The paper's pairs
are read with DR4 radial velocities. Descriptive; no test; no probability moves.

1. F1, the fit of the two-part form (a power law of index a with a share w of orbits at
   eccentricity 0.95 to 0.995) to the counts of angles and the speeds by angle. Both samples
   together; chi-square = term of the counts + term of the speeds; beside it the best single
   power law on the same two terms:
       0.2 to 2 kAU   a 1.1 [1.0, 1.2]  w 0.08 [0.06, 0.10]   38.4 = 19.1 + 19.2   (a 1.3: 96.0)
       2 to 6 kAU     a 1.0 [0.9, 1.1]  w 0.10 [0.08, 0.12]   28.8 = 22.4 +  6.4   (a 1.3: 69.6)
       6 to 20 kAU    a 1.1 [0.9, 1.2]  w 0.02 [0.00, 0.06]   16.8 = 11.3 +  5.5   (a 1.2: 18.5)
       20 to 50 kAU   a 0.6 [0.3, 0.9]  w 0.00 [0.00, 0.08]   16.6 =  7.5 +  9.0   (edge of the grid)
   With a held at 1.05, the value of WB5's tables, the chi-square rises by about 1 at most in
   the three closer bins (38.7, 29.8, 17.0). The samples apart: WB5 (1.0, 0.10), (1.0, 0.08),
   (1.1, 0.02), (0.7, 0.00); the paper's (1.1, 0.06), (0.9, 0.16), (1.0, 0.06), (0.5, 0.00). In
   the bin at 2 to 6 kAU the paper's share is 0.16 [0.10, 0.20] and that of the WB5 pairs 0.08
   [0.04, 0.10] (the ranges touch at 0.10): the difference between the two samples' angles
   (step I) appears in this form mainly as a difference of the share.
   The sky's median speed by angle (0 to 15, ..., 75 to 90 degrees), both samples, at 2 to 6
   kAU: 0.540, 0.524, 0.528, 0.535, 0.539, 0.541, against 0.536, 0.502, 0.504, 0.512, 0.515,
   0.516 of the fitted reference: the reconstruction of step K is confirmed at 2 to 6 kAU, to
   0.01. In the close bin:
   0.574, 0.535, 0.524, 0.521, 0.537, 0.544 against 0.538, 0.506, 0.508, 0.510, 0.509, 0.506.
   The slope of the tilt that is left: +0.003 [-0.040, +0.025], +0.035 [-0.006, +0.079], +0.074
   [-0.008, +0.113], +0.069 [-0.129, +0.187] from the close bin outward, where one power law on
   the counts left +0.138, +0.197, +0.128, +0.119. At 6 to 20 kAU the slope left is still 2.2
   times the scatter above that of simulated skies of the form.
   Reading on the form, by the rule of the twenty-second addition (in brackets the 95th
   percentile on simulated skies of the form):
       0.2 to 2 kAU   total 38.4 (31.0), counts 19.15 (18.47), speeds 19.2 (20.1)
                      "the two-part form does not describe this bin": total and counts
       2 to 6 kAU     total 28.8 (29.7), counts 22.4 (16.7), speeds 6.4 (17.5)
                      "the two-part form does not describe this bin": counts
       6 to 20 kAU    total 16.8 (30.2), counts 11.3 (16.4), speeds 5.5 (16.8)
                      "no discrepancy is detected" (the reading has little power in this bin,
                      twenty-third addition)
   Taken apart (no reading was fixed for the samples), the WB5 pairs meet all three conditions
   in both closer bins; the paper's pairs fail on the counts in both (12.7 against 9.0; 12.1
   against 9.4) and on the total in the close bin (23.6 against 17.3).
   In the two closer bins the two-part form fits far better than one power law (chi-square 38
   against 96 and 29 against 70, for one more parameter), and no discrepancy is detected in
   the speeds by angle in the three closer bins (the close bin near its limit, 19.2 against
   20.1). The counts of the six cells are still not described in the two closer bins. Beyond 6
   kAU no share is required (0.02 [0.00, 0.06]; 0.00 [0.00, 0.08]) and one power law does as
   well (18.5 against 16.8 at 6 to 20 kAU).

2. F2, the number of step R against the two-part reference, at 2 to 6 and 6 to 20 kAU (in
   brackets on the right the number with one power law fitted on the counts):
       both samples as one   0.9865 [0.966, 1.014]   0.9947 [0.964, 1.023]   (0.988, 0.989)
       WB5 clean pairs       0.968  [0.942, 0.993]   0.999  [0.959, 1.025]   (0.966, 0.991)
       the paper's           1.036  [1.000, 1.086]   0.987  [0.924, 1.034]   (1.061, 0.980)
   It was not read at 20 to 50 kAU (gate). Reading: against its mean on Newtonian skies of the
   two-part kind (1.001 and 0.996, scatter 0.015 and 0.016) the pooled number lies 1.0 and 0.1
   times the scatter below: it does not differ from 1 in either bin. It rests on a form that
   is not validated in the close bin (both numbers) and at 2 to 6 kAU (the first). Apart, at
   2 to 6 kAU, the WB5 pairs lie 2.2 times their scatter below their Newtonian mean and the
   paper's 1.2 above.
   The paper's number at 2 to 6 kAU comes down from 1.061 to 1.036; the two samples there now
   differ by 0.068 in the logarithm, against 0.094 with one power law each.
   J1 with the fitted form held: 0.964 [0.941, 0.999] and 0.957 [0.920, 1.001] for both as one.

3. F3, the pairs of unequal masses (a description; no gates of their own). Fit, both samples
   together: (1.1, 0.06), (0.9, 0.08), (1.1, 0.02), (0.7, 0.00). The share is 0.02 lower in the
   two closer bins than with all pairs (0.08, 0.10, 0.02, 0.00): the orbits of the share are
   not the pairs of nearly equal masses alone. Number: 0.973 [0.956, 1.005] and 0.981
   [0.952, 1.014] (with one power law 0.984 and 0.983).

4. F4, the direction of the errors: robust width of the difference between the releases along
   the line joining the stars over its width across it, each in formal errors; all pairs of
   each sample, by angular separation:
                              WB5 (38,727 pairs)       the paper's (14,070 pairs)
       below 2 arcsec         0.62 [0.59, 0.65]        0.61 [0.52, 0.69]
       2 to 4 arcsec          0.75 [0.73, 0.77]        0.75 [0.71, 0.80]
       4 to 10 arcsec         0.95 [0.93, 0.97]        0.98 [0.94, 1.01]
       10 to 30 arcsec        0.98 [0.95, 1.00]        1.01 [0.97, 1.06]
       above 30 arcsec        1.01 [0.97, 1.04]        0.94 [0.90, 0.98]
   Reading, by the rule fixed beforehand: below 4 arcseconds the errors point across the line,
   in both samples; at 4 arcseconds and beyond "no preferred direction is seen" in any slice.
   Five ranges there lie below 1 without lying below 0.95 (WB5 at 4 to 10, the paper's above
   30; and, on the clean samples, WB5 at 4 to 10 with 0.97 [0.94, 0.99], WB5 at 10 to 30 with
   0.95 [0.92, 0.99] and the paper's above 30 with 0.92 [0.88, 0.99]): a slight excess across
   the line, never along it. The clean samples hold no pair below 4 arcseconds. The ratio
   gives the direction only: both widths are 1.8 to 2.4 formal errors for all pairs, where the
   simulated releases give about 1.5. Errors along the joining line, which would pass for a
   share of very eccentric orbits, are not larger than those across it; errors common to both
   releases are not tested.

5. What stands.
   (a) A reference with a base of index 1.0 to 1.1 and a share of 0.08 to 0.10 of orbits at
       eccentricity 0.95 to 0.995 inside 6 kAU fits far better than one power law in the two
       closer bins, and no discrepancy is detected in the speeds by angle in the three closer
       bins. It does not describe the counts of angles in the two closer bins, on the paper's
       pairs in particular, so it is not validated there. Beyond 6 kAU no share is required.
   (b) Against it both samples as one read 0.9865 [0.966, 1.014] and 0.9947 [0.964, 1.023] at
       2 to 6 and 6 to 20 kAU, within one scatter of the Newtonian value. Three central values
       of the pooled number now stand side by side (one power law on the counts; without the
       pairs of nearly equal masses; the two-part form): 0.988, 0.984, 0.9865 and 0.989,
       0.983, 0.995. The two-part form without those pairs gives 0.973 and 0.981 (no gates of
       its own); J1 gives 0.964 and 0.957.
   (c) The paper's bin at 2 to 6 kAU asks for about twice the share of the WB5 pairs (0.16
       [0.10, 0.20] against 0.08 [0.04, 0.10]), and with the two-part reference its number is
       1.036 [1.000, 1.086] where one power law gave 1.061.
   (d) Errors along the line joining the stars are not larger than those across it at 4
       arcseconds and beyond; errors common to both releases are not tested.
   (e) Not explained: the counts of angles in the two closer bins; the general excess of the
       close pairs' speeds over the reference (2 to 8 per cent by angle; the cell below 15
       degrees, 7 per cent, no longer stands apart); why the paper's bin holds twice the
       share. The widest bin was not read against this reference.

## Dated addition, 2026-12-23, 12:06 UTC: step S, where the two-part form fails; plan before its look

Written and published before the look it describes. Descriptive; no archive query; no test; no
probability moves. Pairs, samples, bins, cells and the chi-square are those of step F.

Why. The two-part form of step F (a power law of index a with a share w of orbits at
eccentricity 0.95 to 0.995) describes the speeds by angle; it does not describe the counts of
angles in the two closer bins. Taken apart, the WB5 pairs pass and the paper's pairs fail on
the counts (12.7 against a 95th percentile of 9.0 at 0.2 to 2 kAU; 12.1 against 9.4 at 2 to 6
kAU), and the paper's bin at 2 to 6 kAU asks for twice the share (0.16 against 0.08). No
reading had been fixed for the samples apart, and the rule of step F refuses a true form in
about one bin of nine. The record does not yet say in which cells the counts fail, nor in
which pairs. Two things already in the record narrow the question. The pairs of unequal masses
alone give, for the paper's pairs, a share of 0.14 and a counts' term of 11.3 at 2 to 6 kAU,
and 0.02 and 14.6 in the close bin (data/dr4_wx_form_sky.txt), close to the values with all
pairs (0.16 and 12.1; 0.06 and 12.7): the pairs of nearly equal masses are not the reason. And
the share is not new to this program: the model of the paper's own fits carries it, and its
weight was bracketed at 0.15 on EDR3 motions, the bin at 2 to 6 kAU leaning to 0.20 (LOG.md,
stage 4QM). The reference of this open read had been one power law until step F.

S1. The counts by cell. For each sample and for both together, in every bin: the count in each
    of the six cells of the folded angle, the count expected under the two-part fit of step F,
    and the residual in units of its expected scatter. A description: it says where the counts
    fail.

S2. The lower edge of the share's window as a third parameter. The form becomes
    f(e) = (1 - w) x (power law of index a) + w x (uniform between e1 and 0.995), with e1 at
    0.60, 0.70, 0.80, 0.90, 0.95 or 0.98 and the grids of a and w of step F. At e1 = 0.95 it is
    the form of step F; at w = 0 every edge is the same form. Fitted per bin, for each sample
    and for both together, on the chi-square of step F (counts and centred medians). Printed
    at each e1: the least chi-square, its two terms and the fitted a and w; the best
    (a, w, e1); the share of resamples in which each e1 is the best.

S3. In which pairs the counts fail. In each of the two closer bins and for each sample the
    pairs are divided in two parts, in turn, by eleven properties, the first ten of which do
    not use the measured relative motion: at the median of (1) the angular separation, (2) the
    distance, (3) the ratio of the pair's noise to its circular speed, (4) the scale of the depth term
    (separation over distance, times the pair's speed across the sky) over the circular speed,
    (5) the total mass, (6) the projected separation, (7) the G magnitude of the fainter star;
    and by (8) mass ratio of 0.9 and above or below, (9) DR4 radial velocities for both stars
    or not, (10) the lower or the upper of the two quartiles of ruwe that make the clean
    sample; and (11) at the median of the difference between the two releases' relative proper
    motions in formal errors, which holds errors and almost no orbital motion (step N-a) and
    marks stars whose astrometry is disturbed. In each part the two-part form of step F is
    refitted. Printed for each part: a, w, the two terms of the chi-square, the counts by cell
    with their residuals as in S1; and the difference of w between the two parts in units of
    its scatter over simulated skies divided in the same way.

S4. The two samples at equal composition. In each of the two closer bins the WB5 pairs are
    weighted so that their distribution over nine cells equals that of the paper's pairs, and
    the two-part form is refitted with the weights; twice, with cells of (i) thirds of total
    mass by thirds of distance and (ii) thirds of projected separation by thirds of distance,
    the edges taken from the paper's pairs of that bin. Printed: the occupation of the cells,
    the largest weight, the effective number of pairs, a, w, the chi-square, and the
    difference of w between the paper's pairs and the weighted WB5 pairs in units of its
    scatter on simulated skies in which both samples are drawn anew and edges and weights are
    rebuilt.

S5. The number of step R (all angles) against the reference of the best form of S2 in every
    bin, at 2 to 6 and 6 to 20 kAU, for each sample and for both as one, with 5th to 95th
    ranges over resamples in which a, w and e1 are refitted. Beside it the number of step F.

S6. The level, a description. Against the fitted reference the sky's median speed is 2 to 8
    per cent high by angle in the close bin (twenty-fourth addition). Printed: the sky's
    excess over the reference of step F per bin and sample, all angles together; and, from
    simulated skies, by how much unseen companions at 1, 2 and 4 times the matched share (the
    skies of step K) raise the median speed of each bin over a reference without them. No
    reading.

S7. The same in the EDR3 motions, a description without gates of its own. The fit of step F
    and the table of S1 are repeated with the EDR3 relative motions of the same pairs against
    the EDR3 reference of step X, for each sample in the two closer bins. If the counts fail
    in the same cells in both releases, the failure belongs to the pairs and not to one
    release's proper motions.

Gates on simulated skies, before the sky.
(a) Identity. With e1 held at 0.95 the program returns the fits and numbers of step F's
    program on the same simulated sky bit for bit. On the sky, the fits and numbers of the
    twenty-fourth addition are reproduced to the last printed digit before any new number is
    printed.
(b) Skies of the two-part kind (gate (a) of step F: a = 1.0; w = 0.10, 0.10, 0.04, 0.00 from
    the close bin outward; edge 0.95), fitted with three parameters. Printed: how often each
    e1 is chosen; the share of fits at an end of a grid; on 100 of the skies, the share whose
    5th to 95th range of the number holds 1. The number of S5 lies within 0.01 of 1 in the
    mean in each wide bin, and within 0.01 of 1.05 with the wide pairs' speeds times 1.05; a
    bin that fails is not read in S5.
(c) Skies with a wider window, two truths: a = 1.0 with e1 = 0.80 and w = 0.16, 0.16, 0.06,
    0.00, and with e1 = 0.60 and w = 0.30, 0.30, 0.10, 0.00. Printed, per bin, for each sample
    and for both together: how often each e1 is returned, and the power, which is the share of
    skies in which the fall of the least chi-square from e1 = 0.95 to the best e1 exceeds its
    95th percentile on the skies of (b). The number of S5 lies within 0.01 of 1 in the mean,
    else the bin is not read. Without a pass mark: the number that the two-part fit of step F
    gives on these skies, which is what the numbers of the twenty-fourth addition would be
    worth if the window were wider.
(d) The count of false leads. On the skies of (b), where no property of a pair carries
    information, the readings of S3 and S4 below are applied. Printed: the share of skies in
    which each fires, for one property and for at least one of the eleven, and the scatter of
    every difference of w.
(e) Skies of one power law (1.6, 1.6, 1.3, 0.8): the number of S5 lies within 0.01 of 1 in the
    mean, else the bin is not read.
(f) Skies whose second part is not a window: a power law of index 1.0 with a share of 0.20,
    0.20, 0.08, 0.00 of orbits drawn from a power law of index 12. The number of S5 lies
    within 0.01 of 1 in the mean, else the bin is not read.

Readings fixed now.
- S2, the edge, in each of the two closer bins, for both samples together and for the paper's
  pairs: the fall of the least chi-square from e1 = 0.95 to the best e1 is set against the 95th
  percentile of that fall on the skies of gate (b). The reading is made only where gate (c)
  shows a power of at least 0.80 for the truth at 0.80; elsewhere: "the edge of the window
  cannot be determined at this number of pairs". Where it is made, above the percentile: "a
  window that begins below [or above] 0.95 is preferred", the value itself being given only by
  the printed profile; otherwise "no other edge is preferred to 0.95".
- S2, the form, by the rule of the twenty-second addition, now for each sample as well: at the
  best three-parameter fit the total chi-square and each of its two terms are set against their
  95th percentiles on the skies of gate (b) fitted in the same way. All three below: "no
  discrepancy is detected"; otherwise "the form with a free edge does not describe this bin",
  with the term that fails. Passing is not proof of the form.
- S3: a property is called a lead in a bin if the difference of w between its two parts exceeds
  three times the simulated scatter in one sample, or twice the scatter with the same sign in
  both samples. The rate at which this fires by chance is that of gate (d); for independent
  Gaussian differences it would be 0.6 per cent per property and bin, 13 per cent over all.
- S4, for each of the two weightings: beyond twice the scatter, "the two samples differ in the
  share at equal composition"; otherwise "no difference is seen at equal composition", with
  the scatter, which says how large a difference could have been seen.
- S5: the number is quoted with its range and with its distance from its mean on the skies of
  gate (b) in units of their scatter; within twice the scatter it is said not to differ from 1.
- No verdict on a law of gravity is drawn.

Weakness, stated now. Each added parameter and each division makes it easier to find a form
that fits: a form that passes is not thereby shown to be the true one, and a lead of S3 is a
place to look, not a cause; a difference of the share between two parts need not be where the
counts fail, which is why the counts by cell are printed for each part. The paper's pairs fail
on the counts by a moderate margin in each of two bins; a part of that may be chance, and
nothing here can exclude it. The halves of the paper's bin at 2 to 6 kAU hold about 840 pairs
each; the scatter printed with gate (d) says what S3 can see there. Properties (3) and (10)
are tied to how the samples were selected, (4) uses the mean of the same proper motions
whose difference is the relative motion, and (11) uses the measured motions themselves,
through the difference between the releases. The weighting of S4 leaves the history of the
precision cuts, the brightness and the unseen companions unmatched. An error common to the
simulated skies and the reference passes every gate. The upper end of the window (0.995) is
not varied.

## Dated addition, 2026-12-23, 12:43 UTC: step Q, a statistic that needs no eccentricity law; plan

Written and published before the look it describes. Descriptive; no archive query; no test; no
probability moves. Pairs, samples, bins and the reference are those of steps R to F.

Why. Every number of this record so far compares medians of the scaled speed with a reference
that must assume how eccentric the orbits are, and steps I to F were spent on that assumption.
Stellar dynamics has a statistic that does not need it. For bound pairs in a steady state,
oriented at random, with semi-major axes following a power law a^-alpha and eccentricities
distributed alike at every semi-major axis, the spherical Jeans equation, projected on the
sky, gives at a fixed projected separation s

    C = lambda <v_par^2> s / (G M) + mu <v_perp^2> s / (G M) = 1,
    mu = Gamma((alpha+1)/2) Gamma((alpha+5)/2) / [Gamma((alpha+2)/2) Gamma((alpha+4)/2)],
    lambda = (alpha + 1) mu,

where v_par and v_perp are the components of the relative velocity on the sky along and across
the line joining the two stars. It holds for any distribution of eccentricities: more radial
orbits move weight from the second term to the first and the sum does not change. For alpha =
1 the coefficients are those of the proper-motion mass estimator of Leonard and Merritt (1989,
ApJ 339, 195), which is a mean over a whole cluster; the relation here is the same balance at
one projected separation. A force stronger by a constant factor at the separations that
contribute raises C by that factor. We have not found it used on wide pairs; that is not a
claim that it is new. It needs true masses, orbital phases uniform in time, and a sample
chosen without regard to the relative velocity at given separation and mass.
Checked on simulated orbits (calcs/dr4_wx_jeans_check.py, record data/dr4_wx_jeans_check.txt,
no data of the sky): for seven eccentricity laws from circular orbits to e = 0.99 and alpha =
1.0, 1.5, 2.0, C lies within 0.11 per cent of 1 in all 21 cases, where the median of the
scaled speed differs by 59 to 74 per cent between the laws. The same record gives what breaks
it: a slope alpha wrong by 0.2 moves C by about 3 per cent; a noise variance wrong by a tenth
moves it by 0.5, 2 and 5 per cent at a noise of 0.1, 0.2 and 0.3 circular speeds per
component; five per cent of pairs with an unseen companion add 2 to 7 per cent, and more the
wider the pair if the added speed is fixed in km/s; a share of very eccentric orbits present
only at semi-major axes below 6 units moves the ratio of C between wide and close pairs by at
most 0.6 per cent (the ratio of medians by 1.9); a force 10 per cent stronger beyond 6 units
reads 10 per cent high at 6 to 20 units and 3 to 4 per cent high at 2 to 6.

Definitions. u_par and u_perp are a pair's two components in units of sqrt(G M / s), from the
relative velocity as read in steps R to F; n_par and n_perp are the pair's noise variances in
the same units, from its covariance times the noise factor of step N. The weights use alpha =
1.6, the separation law of the reference (lambda = 4.010, mu = 1.542). Per bin

    C = lambda mean(u_par^2 - n_par) + mu mean(u_perp^2 - n_perp),

over pairs with u at or below 2: without noise a bound pair cannot exceed 1.414, and in the
check this trim changes C by less than 0.2 per cent for a noise up to 0.25 circular speeds per
component, while a trim at 1.5 changes it by up to 5 per cent. The trim is a cut on the
relative velocity, which step R did not allow itself; the numbers without it and with trims at
1.5 and 2.5 are printed beside. One per cent of pairs just below the trim, moving along the
line, would raise C by 16 per cent (lambda x 4 x 0.01): the tail is this statistic's weak
side.

Q1. Against the reference. C for the sky and for the reference simulated pair by pair (noise,
    the two geometric terms, the catalogue's cut, the same trim, the same subtraction), and
        Gamma = sqrt{ [C_sky / C_ref]_bin / [C_sky / C_ref]_close bin },
    the scale of the speeds of a wide bin relative to the close bin, comparable with the
    number of step R. For each sample and for both as one (anchor matched as in step M), with
    5th to 95th ranges over 2,000 resamples. The reference has the two-part form of step F as
    fitted.
Q2. Without any simulated orbit: C of the sky alone per bin, which under Newton is the mean
    ratio of dynamical to photometric mass, and the square root of its ratio between a wide
    bin and the close bin. Beside it the same with alpha = 1.0, 1.3 and 2.0 in the weights,
    and the size of the two geometric terms in C as the reference gives it.
Q3. The two terms apart, per bin and sample: mean(u_par^2 - n_par) and mean(u_perp^2 -
    n_perp), sky and reference. A description: it shows where a difference between sky and
    reference sits.

Gates on simulated skies, before the sky.
(a) The form does not matter. Skies drawn with one power law of index 0.5, 1.0, 1.6 and 2.5,
    with the two-part form of step F's gate (a), and with the two-part form that differs from
    bin to bin (gate (a2) of step F), all read against ONE reference of index 1.0 in every
    bin: in each wide bin the mean of Gamma lies within 0.01 of 1 for each of the six truths,
    and the largest minus the smallest of the six means is at most 0.01. A bin that fails is
    not read. Printed beside it: the number of step R on the same skies against the same
    reference. (Which reference is used on the sky then changes Gamma by an amount that does
    not depend on the sky; that amount is printed for references of index 1.0 and 2.0 against
    the two-part one.)
(b) Skies of the two-part kind with the wide pairs' orbital speeds times 1.05 and times 0.95,
    the factor applied before noise, geometric terms and the catalogue's cut: the mean of
    Gamma within 0.01 of 1.05 and of 0.95. A bin that fails is not read.
(c) Printed without a pass mark, the shift of Gamma for: unseen companions at 1, 2 and 4
    times the matched share (the skies of step K) against a reference without them; a true
    noise 1.25 and 0.8 times the assumed; the radial-velocity term drawn at 70 km/s; skies
    whose separation law is a^-1 and a^-2 read against the reference of a^-1.6.
(d) The scatter of Gamma per sky; on 100 skies the share whose 5th to 95th range holds 1; the
    mean and the scatter over skies of the difference between Gamma and the number of step F.
(e) Q2 on the Newtonian skies of (a): the mean of its square-root ratio lies within 0.01 of 1,
    else Q2 is printed without a reading.
(f) Identity. On the sky the numbers of the twenty-fourth addition are reproduced to the last
    printed digit before any new number is printed.

Readings fixed now, for both samples as one, in each wide bin that passes its gates.
- Gamma is quoted with its range and with its distance from its mean on the Newtonian two-part
  skies of (a) in units of their scatter. Within twice the scatter: "it does not differ from
  1"; above: "an excess"; below: "a deficit".
- The two statistics: the difference between Gamma and the number of step F, minus its mean
  in (d), against its scatter in (d). Within twice: "the two statistics are compatible".
  Otherwise "they differ", and neither is preferred: unseen companions and noise raise Gamma
  more than the median, a wrong eccentricity law moves the median and not Gamma.
- An excess is reported with the multiple of the matched share of unseen companions that
  would produce it, by interpolation in (c), and is not read as stronger gravity.
- No verdict on a law of gravity is drawn.

Weakness, stated now. Second moments heed the tail: unseen companions and a wrong noise count
for more here than in a median, and both grow with separation in scaled units, as a stronger
force would. Photometric masses with a scatter of a tenth raise C by about 1 per cent, and
any error of the masses enters in full; what is common to the bins cancels in Gamma, what
differs between them does not. The identity needs a population without a scale; the share of
step F ends near 6 kAU and the separation law may bend, which gate (a) covers only for the
truths it holds. The slope alpha enters the weights; Q2 prints what it costs. Pairs that are
not bound, or not in a steady state, are outside the identity. The reach is that of the
median, not better: about 1.4 per cent on the scale of the speeds for two bins of 6,500 and
3,200 pairs in the check.

## Dated addition, 2026-12-23, 12:57 UTC: step S, the program and its gates; readings restated

Before the sky run. Program calcs/dr4_wx_share.py, SHA-256
211de107606f311ae436c0ee31008b0629cce3271f0d94fdefdff985d276e5b1; records
data/dr4_wx_share_selftest.txt (36 of 36 lines pass), data/dr4_wx_share_gates.txt (200 simulated
skies per truth) and data/dr4_wx_share_skytest.txt (the whole run rehearsed on a simulated
sky). Nothing of step S has been run on the sky.

1. Gates.
   (a) Identity. The comparison as the plan words it, bit for bit, is not met as run: the
       weighted counts are summed on the graphics processor in no fixed order, and step F's
       program differs from itself in the same way (tables by 1.8e-15). With the sums in a
       fixed order the two programs give identical tables, and fits and numbers agree bit for
       bit in 60 of 60 cases. As run, a and w are equal and the numbers agree within 1e-9 in
       60 of 60 cases, and the means, scatters and 95th percentiles of step F's gates record
       are returned to six decimals. The gate is counted as passed on these lines.
   (b), (c), (e), (f): the number of S5, mean over 200 skies, both samples as one, at 2 to 6, 6 to 20
       and 20 to 50 kAU:
           (b) two-part skies             1.0006   0.9961   0.9952
           (b) speeds times 1.05          1.0506   1.0446   1.0405
           (c) window from 0.80           1.0012   0.9971   0.9987
           (c) window from 0.60           1.0014   0.9983   0.9969
           (e) one power law              1.0002   0.9976   1.0009
           (f) second part a power law    1.0003   0.9977   1.0047
       All pass for both as one and for the WB5 pairs. For the paper's pairs the bin at 20 to
       50 kAU FAILS twice (1.0395 for 1.05; 0.9867 with the window from 0.80). S5 is read at
       2 to 6 and 6 to 20 kAU and not at 20 to 50 kAU. The 5th to 95th range holds 1 in 0.87
       to 0.94 of 100 skies (0.90 intended).
       Without a pass mark: on the skies of (c), (e) and (f) the two-part fit of step F gives
       0.9946 to 1.0047 at 2 to 6 and 6 to 20 kAU over the three samples. In the mean, and
       for the forms simulated here, a wider window or a smooth second part would have moved
       the numbers of the twenty-fourth addition by about half a per cent.
   (c) Power of the fit of the edge: the share of skies with a true window from 0.80 in which
       the fall of the chi-square exceeds its 95th percentile on skies with the window from
       0.95: both samples 0.995 at 0.2 to 2 kAU and 0.760 at 2 to 6 kAU; the paper's pairs
       0.590 and 0.225. By the rule of the plan the reading on the edge is made in one case
       only of the four it names, both samples together at 0.2 to 2 kAU. In the three others
       the sentence will be that the edge cannot be determined at this number of pairs:
       nothing will be said about the edge in the paper's pairs, where the counts fail. (For
       the WB5 pairs alone at 0.2 to 2 kAU, for which no reading was fixed, the power is
       0.850.) The window from 0.98 is realised with a share 1 to 4 per cent below its nominal
       value in the three closer bins (few orbits of the bank lie there).
   (d) Leads by chance, counted on skies where no property carries information: at least one
       of the eleven properties in 0.050 of skies per bin, in either bin 0.100 (the estimate
       for independent Gaussian differences was 0.13). The reading of S4 fires by chance in
       0.020 to 0.050 of skies, by bin and weighting, and in 0.110 in at least one of the
       four.

2. Four readings restated before the look, on what the simulated skies show.
   - S2, the form. Per case the rule refuses the true form in 0.090 to 0.115 of skies, and in
     at least one of the nine cases (three samples, three closer bins) in 0.515 of skies. One
     refusal among the nine is therefore not a finding. For the question of this step the
     reading is: if the form with a free edge is refused for the paper's pairs in both of the
     two closer bins, "the paper's pairs are not described by it" (by chance about one sky in
     a hundred if the two bins were independent, which was not counted); if in one, "not
     decided"; if in neither, "with a free edge no discrepancy is detected in the paper's
     pairs". The sentences the program prints case by case remain as descriptions.
   - S2, the edge. The one reading that is made rests on a low threshold: with both samples
     at 0.2 to 2 kAU the edge 0.95 wins in 0.945 of the skies of (b), so that the 95th
     percentile of the fall is 0.33. It fires in 0.855 of the skies of (f), whose second part
     is no window, and it fired on the rehearsal sky, whose truth is power laws with unseen
     companions and no second part (a fall of 0.98). Restated: above the percentile the
     sentence is "an edge below [or above] 0.95 fits better than 0.95, which does not show
     that there is a window"; and if the form with a free edge is refused in that bin, the
     edge is not read at all.
   - S4 has little power. With step F's shares at 2 to 6 kAU as the truth in both bins (0.16
     in the paper's pairs, 0.08 in the WB5 pairs) it fires in 0.325 and 0.155 of skies with
     cells of mass by distance (0.2 to 2 and 2 to 6 kAU) and in 0.665 and 0.345 with cells of
     separation by distance; the scatter of the difference is 0.051, 0.061, 0.031 and 0.043.
     At 2 to 6 kAU "no difference is seen" will therefore mean only that none above 0.12, or
     0.09, is seen.
     The reason for the first weighting: the WB5 list holds almost no heavy nearby pairs (one
     cell at 2 to 6 kAU has 3 WB5 pairs against 105 of the paper's; the effective number is
     467 of 4,904 pairs).
   - S3. A lead does not name its cause, because the properties go together: on skies whose
     share sits wholly in the nearer half of the pairs, the distance leads in every sky, and
     the total mass in 0.86 and 0.28 of skies (0.2 to 2 and 2 to 6 kAU), the angular
     separation in 0.15 and 0.47, the radial velocities in 0.45 and 0.33, the magnitude in
     0.36 and 0.27. For the paper's pairs at 2 to 6 kAU a lead in that sample alone needs a
     difference of the share of 0.16 to 0.25, as large as the share itself or larger.

3. Choices and departures. Property (3) uses the formal DR4 error over the circular speed,
   without the noise factor; (7) is the larger of the two EDR3 G magnitudes; (11) is the size
   of the difference between the releases in formal errors, diagonal elements only, as in F4.
   A best fit with w = 0 is counted as the edge 0.95. The scatter of S4 comes from skies in
   which the pairs of a bin are drawn with replacement. S7 reads the paper's pairs with the
   catalogue's radial velocities, as step X did, not with DR4's. The unseen companions of step
   K's skies add a velocity and no mass, so S6 gives what their motion does and not what their
   mass does: at 1, 2 and 4 times the matched share the logarithm of the median speed rises by
   0.007, 0.014, 0.029 at 0.2 to 2 kAU, by 0.019, 0.039, 0.082 at 2 to 6 kAU and by 0.017,
   0.035, 0.075 at 6 to 20 kAU (both samples; the matched share of the paper's pairs is
   that of step X's record, formed on EDR3 motions).

4. The two samples, from their selection (no measured motion). Both come from the EDR3
   catalogue of pairs with the same cuts on chance alignment, on the precision and agreement
   of the parallaxes, on separation and on absolute magnitude (the paper's table of cuts;
   PREREG-DR4-WB1.md; the sixth addition). The paper's pairs: both parallaxes above 5 mas,
   formal error of the relative velocity below 0.03 km/s on EDR3 errors. The WB5 pairs: above
   4 mas, below 0.03 km/s on the errors forecast for DR4, the paper's pairs taken out. Median
   distance by bin 106, 121, 128, 139 pc against 160, 184, 186, 195 pc; median total mass
   1.33 to 1.49 against 1.02 to 1.25 solar masses; median formal DR4 error of the relative
   velocity 0.004 against 0.012 km/s (data/dr4_wx_share_selftest.txt). The paper's pairs are
   measured about three times more finely. Stated before the look: a failure of a form that
   is seen only in the finer sample need not be a property of that sample.

The sky run is made once, with the identity lines first (48 lines of step F's record, compared
character by character; if one differs the run stops before any new number).

## Dated addition, 2026-12-23, 13:08 UTC: outcome of step S (where the two-part form fails)

One run, 2026-12-23 12:57:59 to 13:02:33 UTC, record data/dr4_wx_share_sky.txt (program of the
twenty-seventh addition, unchanged). The identity lines passed before any new number (48 of 48
lines of step F's record equal character by character). Ranges are 5th to 95th over 2,000
resamples. The readings are those of the twenty-fifth addition as restated in the
twenty-seventh. Descriptive; no test; no probability moves.

1. S1, the counts by cell of the folded angle (0 to 15 degrees = along the line joining the
   stars, 75 to 90 = across it) against the two-part fit of step F. Count / expected, and below
   it the residual in units of its expected scatter:
                         0-15        15-30       30-45       45-60       60-75       75-90
     0.2 to 2 kAU
       paper's        632/646.3   633/621.8   639/587.9   555/571.0   507/565.3   584/557.7
                        -0.62       +0.50       +2.30       -0.73       -2.67       +1.21
       WB5           1447/1484.3 1422/1380.1 1291/1251.4 1162/1208.9 1228/1210.1 1191/1206.1
                        -1.08       +1.24       +1.22       -1.47       +0.56       -0.47
     2 to 6 kAU
       paper's        339/346.7   337/308.8   258/260.4   260/251.4   209/252.7   269/252.0
                        -0.46       +1.78       -0.16       +0.59       -2.98       +1.16
       WB5            917/907.1   846/861.7   794/802.0   812/778.6   782/774.1   753/780.4
                        +0.36       -0.59       -0.31       +1.31       +0.31       -1.07
   In the paper's pairs the largest residual is in the same cell in both bins: too few pairs
   moving at 60 to 75 degrees from the line. The next largest, too many pairs, is in different
   cells: 30 to 45 degrees in the close bin, 15 to 30 at 2 to 6 kAU. The cell along the line
   holds slightly fewer pairs than expected, the cell across it slightly more. The WB5 pairs do
   not show the deficit at 60 to 75 degrees: their residual there is positive in both bins, and
   that at 75 to 90 degrees is negative. No WB5 residual in these bins exceeds 1.5.

2. S2, the lower edge e1 of the share's window as a third parameter. Least chi-square at each
   edge (* the best):
                                  0.60     0.70     0.80     0.90     0.95     0.98
       both,    0.2 to 2 kAU     95.97    91.01    45.54    31.04*   38.37    57.32
       both,    2 to 6 kAU       69.57    69.57    58.50    36.28    28.75*   31.51
       paper's, 0.2 to 2 kAU     33.54    23.16    18.59*   19.31    23.63    28.75
       paper's, 2 to 6 kAU       44.86    44.86    35.84    16.83    16.28*   23.86
   Best (a, w, e1): both samples together (0.9, 0.14, 0.90) and (1.0, 0.10, 0.95); the paper's
   pairs (0.7, 0.24, 0.80) and (0.9, 0.16, 0.95).
   The form, at the best fit (in brackets the 95th percentile on simulated skies of the form;
   ! marks a value above it):
                                  total             counts            speeds
       paper's, 0.2 to 2 kAU     18.59 (15.87) !    6.13 (8.47)     12.46 (10.36) !
       paper's, 2 to 6 kAU       16.28 (15.67) !   12.13 (8.15) !    4.15 (9.55)
       paper's, 6 to 20 kAU       6.86 (16.05)      4.78 (7.90)      2.08 (9.83)
       both,    0.2 to 2 kAU     31.04 (30.95) !   15.28 (17.71)    15.75 (20.08)
       both,    2 to 6 kAU       28.75 (29.73)     22.38 (16.57) !   6.37 (17.19)
       both,    6 to 20 kAU      15.83 (29.85)     10.61 (15.62)     5.22 (15.84)
   For the WB5 pairs all three conditions are met in the three closer bins (totals 10.64, 3.64
   and 6.11 against 16.32, 14.13 and 14.29). Four of the nine cases are refused; two of them,
   both samples together, contain the pairs of the other two.
   Reading for the paper's pairs, refused in both of the two closer bins: "the paper's pairs are
   not described by it". (A true form is refused in at least one of the nine cases in 0.515 of
   simulated skies, and in both of these two in about one sky of a hundred if the bins were
   independent, which was not counted.) The two refusals differ in kind. In the close bin the
   free edge brings the counts' term from 12.7 to 6.13, below its percentile, and the speeds'
   term, 10.9 with the edge at 0.95, is 12.46 and fails. At 2 to 6 kAU the best edge is that
   of step F and the counts fail as before. Narrow margins: the paper's total at 2 to 6 kAU
   (16.28 against 15.67), both together at 0.2 to 2 kAU (31.04 against 30.95, the only
   condition that fails there) and, on the other side, both together at 2 to 6 kAU (28.75
   against 29.73).
   The edge. Both samples together at 0.2 to 2 kAU: the chi-square falls by 7.34 (95th
   percentile 0.33), but the form with a free edge is refused in that bin, by the narrow margin
   above, so by the restated rule the edge is not read. The sentence the program prints there
   ("a window that begins below 0.95 is preferred") is replaced by that rule. In the three
   other cases: "the edge of the window cannot be determined at this number of pairs". No
   reading on the edge is therefore made anywhere. For the WB5 pairs alone at 0.2 to 2 kAU, for
   which no reading was fixed, the best edge is 0.90 with a fall of 3.15 (95th percentile
   2.55; power 0.850).

3. S3, the two-part fit in the parts of each closer bin, divided by eleven properties;
   difference of w between the parts, in units of its scatter on simulated skies.
   One lead, in the close bin: mass ratio of 0.9 and above against below.
       WB5 pairs        w 0.22 (1,161 pairs) against 0.06 (6,580)    +0.16, +4.10 scatters
       paper's pairs    w 0.18 (848 pairs)   against 0.02 (2,702)    +0.16, +3.53 scatters
   At 2 to 6 kAU there is no lead; the mass ratio gives +0.78 and +0.29 scatters there. In the
   paper's pairs alone a lead at 2 to 6 kAU needs a difference of w of 0.16 to 0.25, as large
   as the share itself (twenty-seventh addition). By chance at least one property leads in
   0.050 of simulated skies per bin.
   The largest differences that are not leads: distance in the close bin, WB5 pairs, -2.17 (the
   paper's +0.00); magnitude of the fainter star in the close bin, WB5 pairs, +2.00 (the paper's
   +1.42); DR4 radial velocities at 2 to 6 kAU, the paper's pairs, -1.94 (WB5 +0.53).
   A lead does not name its cause. This one was already in the record (sixteenth addition:
   pairs of nearly equal masses hold more radial motion; published by Hwang et al. 2022 for
   separations of 400 to 1,000 AU), and part F3 of step F had shown that these pairs are not
   the whole share. Nor do they
   carry the misfit of the counts: among the paper's pairs of mass ratio below 0.9 the counts'
   term is 14.6 in the close bin and 11.3 at 2 to 6 kAU, with residuals of -3.25 and -2.17 at
   60 to 75 degrees. At 2 to 6 kAU that residual is negative in both parts of the paper's pairs
   for every one of the eleven divisions (the divisions reuse the same pairs, and no reading was
   fixed for this).

4. S4, the two samples at equal composition: w of the paper's pairs, of the WB5 pairs weighted
   to the paper's composition, and of the WB5 pairs unweighted; paper's minus weighted, with its
   scatter; effective number of WB5 pairs and largest weight:
                              paper's  weighted  unw.   difference        eff. number    weight
       mass x distance
         0.2 to 2 kAU          0.06     0.08     0.10  -0.02 +- 0.0515    890 of 7,741    60.33
         2 to 6 kAU            0.16     0.08     0.08  +0.08 +- 0.0614    467 of 4,904   102.66
       separation x distance
         0.2 to 2 kAU          0.06     0.10     0.10  -0.04 +- 0.0315  2,909 of 7,741     6.25
         2 to 6 kAU            0.16     0.12     0.08  +0.04 +- 0.0429  1,866 of 4,904     6.83
   In scatters: -0.39, +1.30, -1.27, +0.93. Reading in all four: "no difference is seen at equal
   composition". It means only that none above about 0.10, 0.12, 0.06 and 0.09 (twice the
   scatters) is seen. The difference that step F found at 2 to 6 kAU, 0.16 against 0.08, is not
   above the two limits for that bin (0.12 and 0.09): the reading neither removes it nor
   shows that composition accounts for it.

5. S5, the number of step R against the form with a free edge, all three parameters refitted in
   the resamples; beside it the number of step F; distance from the mean on simulated skies:
     2 to 6 kAU
       both samples as one   0.9877 [0.9644, 1.0115]   (0.9865 [0.9662, 1.0135])   -0.88 scatters
       WB5 pairs             0.9696 [0.9405, 0.9923]   (0.9677 [0.9416, 0.9934])   -2.01
       the paper's pairs     1.0283 [0.9962, 1.0823]   (1.0355 [1.0003, 1.0856])   +0.98
     6 to 20 kAU
       both samples as one   0.9963 [0.9630, 1.0221]   (0.9947 [0.9636, 1.0233])   +0.01
       WB5 pairs             0.9971 [0.9571, 1.0248]   (0.9994 [0.9586, 1.0254])   +0.02
       the paper's pairs     0.9741 [0.9247, 1.0334]   (0.9869 [0.9239, 1.0340])   -0.68
   Readings: "it does not differ from 1" in five of the six. For both as one and for the paper's
   pairs "it rests on a form that does not describe" the bins at 0.2 to 2 and 2 to 6 kAU (the
   number at 2 to 6 kAU) or 0.2 to 2 kAU (that at 6 to 20). The sixth, the WB5 pairs at 2 to 6
   kAU, is printed as "it differs from 1, below": 2.01 scatters against a line of 2, on forms
   that are not refused; step F had 2.2. The plan has the number made for each sample and for
   both as one; its reading speaks of "the number" without naming samples, and fixes a sentence
   only for a distance within twice the scatter. At 20 to 50 kAU nothing is read (gate).

6. S6, the level, a description without a reading. Logarithm of the sky's median speed minus
   that of the reference of step F, and the mean of the same excess on simulated skies with
   unseen companions at 1, 2 and 4 times the matched share:
                                    sky         1 x       2 x       4 x
       both,    0.2 to 2 kAU      +0.0512     +0.0065   +0.0132   +0.0264
       both,    2 to 6 kAU        +0.0369     +0.0193   +0.0374   +0.0779
       both,    6 to 20 kAU       +0.0436     +0.0136   +0.0302   +0.0688
       both,    20 to 50 kAU      -0.0156     +0.0070   +0.0187   +0.0443
       WB5, the four bins         +0.0621, +0.0292, +0.0614, -0.0346
       paper's, the four bins     +0.0178, +0.0527, +0.0046, +0.0500
   In the close bin the excess of both samples together is above what the companions' motion
   gives at 4 times the matched share. The companions of these skies add a velocity and no mass:
   what their mass would do is not in the table.

7. S7, the same in the EDR3 motions of the same pairs, a description without gates of its own
   (the paper's pairs with the catalogue's radial velocities). Fit, counts' term in EDR3 and in
   DR4, and residuals by cell in EDR3 (those of DR4 are in item 1):
                             a, w      EDR3 DR4   0-15  15-30  30-45  45-60  60-75  75-90
       paper's 0.2-2 kAU   1.2, 0.04    7.5 12.7  +0.05  -0.14  +1.92  -0.80  -1.94  +0.89
       paper's 2-6 kAU     1.0, 0.14    6.9 12.1  -0.91  +1.85  +0.42  -0.79  -1.55  +0.93
       WB5 0.2-2 kAU       1.1, 0.10    4.7  5.7  -0.78  -0.29  +0.99  -1.54  +0.91  +0.81
       WB5 2-6 kAU         1.1, 0.06    2.7  2.9  -0.30  +1.45  -0.87  -0.56  +0.02  +0.24
   In the paper's pairs the two cells with the largest residuals are the same in both releases,
   with the same signs, in both bins; the deficit at 60 to 75 degrees is smaller in EDR3 (-1.94
   and -1.55 against -2.67 and -2.98). The two releases observe the same pairs and DR4
   contains the observations of EDR3, so the two are not independent. No percentiles were
   simulated for EDR3, so whether the counts fail there is not established, and the plan's
   inference (that the failure belongs to the pairs and not to one release's proper motions)
   is not drawn.

8. What stands.
   (a) The paper's pairs are not described by the two-part form with a free edge: refused at 0.2
       to 2 kAU (total and speeds) and at 2 to 6 kAU (total and counts). For the WB5 pairs no
       discrepancy is detected in the three closer bins.
   (b) With the fit of step F the largest misfit of the counts is a deficit of the paper's pairs
       at 60 to 75 degrees from the line, in both closer bins (507 against 565.3, 209 against
       252.7). The WB5 pairs do not show it.
   (c) Nothing is read on the edge of the window, in any bin or sample.
   (d) The share differs with the mass ratio at 0.2 to 2 kAU in both samples, which was known.
       None of the eleven properties is a lead at 2 to 6 kAU; in the paper's pairs alone a lead
       there needs a difference of 0.16 to 0.25, as large as the share itself, so this excludes
       little. The paper's misfit and its larger share there remain unexplained.
   (e) No difference of the share is seen at equal composition, with little power to see one.
   (f) The pooled number is nearly unchanged by the free edge: 0.9877 [0.9644, 1.0115] and 0.9963
       [0.9630, 1.0221] at 2 to 6 and 6 to 20 kAU, against 0.9865 and 0.9947. It does not differ
       from 1 in either bin; the form is refused, narrowly, in the close bin (on which both
       numbers rest) and on the counts at 2 to 6 kAU (on which the first rests).
   (g) Not explained: the deficit at 60 to 75 degrees in the paper's pairs, with the excess in
       the cells at 30 to 45 and 15 to 30 degrees (+2.30, +1.78), a part of which may be
       chance; whether it belongs to that sample or is seen only because that sample is measured
       more finely; the speeds' term of the paper's close bin once the edge is free (12.46
       against 10.36); its larger share at 2 to 6 kAU; the excess of the speeds over the
       reference; the WB5 pairs' number at 2 to 6 kAU, 2.01 scatters below its Newtonian mean.

## Dated addition, 2026-12-23, 13:11 UTC: step Q, the program and its gates; one reading restated

Before the sky run. Program calcs/dr4_wx_jeans.py, SHA-256
11884e00f32fe9df4b2e832d1d4ee3a7723a595912792c18f02238a5d3b751e0; records
data/dr4_wx_jeans_selftest.txt (43 of 43 lines pass), data/dr4_wx_jeans_gates.txt (800 simulated
skies per truth) and data/dr4_wx_jeans_skytest.txt (the whole run rehearsed on a simulated
sky). Nothing of step Q has been run on the sky.

1. The identity inside the program. On the reference's own orbits, without noise, C with the
   weights of the plan is 0.9993 to 0.9999 for seven eccentricity laws (standard errors
   0.0008 to 0.0016). The reference follows a^-1.6 exactly and has no inner or outer end near
   any bin; with the same weights on orbits of a^-1 and a^-2, C is 1.06 to 1.11 and 0.93 to
   0.96.

2. Gates, mean over 800 skies, both samples as one, at 2 to 6, 6 to 20 and 20 to 50 kAU. A bin
   is read only if the WB5 pairs, the paper's pairs and both as one all pass, as in step F;
   the plan did not say this. It was decided while the program was built, after a trial of
   20 skies had shown failures and before the run of 800 (a disclosure of this note; the
   trial left no record).
   (a) The form does not matter. Over the six truths, read against one reference of index
       1.0, the largest minus the smallest mean of Gamma is 0.0010, 0.0010, 0.0021, and
       every mean lies within 0.01 of 1 (0.9935 to 1.0021 over samples and bins). For the
       number of step R on the same skies against the same reference the spread is 0.058,
       0.023, 0.066. PASS in every bin.
   (b) Wide pairs' speeds times 1.05: 1.0513, 1.0491, 1.0411. Times 0.95: 0.9512, 0.9508,
       0.9562. PASS at 2 to 6 and 6 to 20 kAU. At 20 to 50 kAU the paper's pairs FAIL (1.0363
       for 1.05). The depth term, which does not scale with the speeds, makes 12 per cent of
       C there for the WB5 pairs and 17 for the paper's; against the same skies without the
       factor the paper's pairs return 1.0413, and the rest is their mean without it, 0.9952.
       That bin is not read.
   (c) Shift of Gamma (in brackets that of the median number), without a pass mark, at 2 to
       6 and 6 to 20 kAU:
           unseen companions, matched share    +0.0239 (+0.0119)    +0.0207 (+0.0093)
           twice the matched share             +0.0475 (+0.0251)    +0.0420 (+0.0203)
           four times                          +0.0927 (+0.0558)    +0.0855 (+0.0465)
           true noise 1.25 times the assumed   +0.0006 (+0.0005)    +0.0026 (+0.0020)
           true noise 0.8 times                -0.0004 (-0.0004)    -0.0017 (-0.0014)
           radial velocities at 70 km/s        +0.0001 (+0.0000)    +0.0010 (+0.0004)
           separations a^-1                    -0.0008 (-0.0008)    +0.0022 (+0.0044)
           separations a^-2                    -0.0008 (-0.0011)    -0.0009 (-0.0030)
       These rows use the skies and indices of step K (one power law per bin), not the
       two-part form. Unseen companions move this statistic 1.7 to 2.2 times as much as the
       median; at the matched share the trim halves what they do at 6 to 20 kAU (+0.0207
       with it, +0.0424 without).
   (d) Scatter of Gamma per sky 0.0080 and 0.0099 at 2 to 6 and 6 to 20 kAU, where the number
       of step F has 0.0141 and 0.0168; the range of the resamples holds 1 in 0.88 and 0.90
       of 100 skies. Gamma minus the number of step F: mean -0.0006 and +0.0015, scatter
       0.0099 and 0.0113.
   (e) Q2, which uses no simulated orbit, on the two-part skies: 1.0002, 1.0090, 1.0782 for
       both as one. PASS at 2 to 6 kAU. FAILED at 6 to 20 kAU for the paper's pairs (1.0129)
       and at 20 to 50 kAU for all: Q2 does not remove the depth term, which is 0.024 of C
       for the paper's pairs at 6 to 20 kAU. There Q2 is printed without a reading.
   Counted on the Newtonian two-part skies: "an excess" is read in 0.029 and 0.030 of skies,
   "a deficit" in 0.026 and 0.020, "the two statistics differ" in 0.045. With the speeds
   times 1.05 or 0.95 the excess or the deficit is read in every sky at 2 to 6 and 6 to 20
   kAU.

3. One reading restated before the look. With unseen companions at the matched share and
   nothing else, "an excess" is read in 0.825 of skies at 2 to 6 kAU and in 0.524 at 6 to 20
   kAU (on the skies of step K, against their own mean and scatter). An excess is thus what
   most Newtonian skies with that share give at 2 to 6 kAU and half of them at 6 to 20 kAU,
   and the plan had no sentence for its absence. Restated, for both samples as one in each
   wide bin that is read, with m0 the mean of Gamma on Newtonian skies without unseen
   companions (1.0012, 1.0000), m1 = m0 plus the shift of the matched share (1.0251, 1.0207)
   and s the scatter of (d) (0.0080, 0.0099):
   - Gamma within 2 s of m0: "it does not differ from the Newtonian value without unseen
     companions". If it is also within 2 s of m1: "nor from what the matched share of
     companions gives"; if it lies more than 2 s below m1: "it lies below what the matched
     share of companions would give".
   - Gamma more than 2 s above m0: "an excess over the Newtonian value without companions",
     with the multiple of the matched share that would produce it (linear interpolation of
     Gamma minus m0 in the rows of (c); beyond the last row, "more than 4"); within 2 s of
     m1 it is "of the size the matched share gives"; more than 2 s above m1 it is "beyond
     what the matched share gives". In no case is it read as stronger gravity.
   - Gamma more than 2 s below m0: "a deficit", which companions at the matched shares do
     not produce in these bins (in none of the simulated skies).
   The sentences the program prints follow the plan's wording and are replaced by these.
   The shifts were measured on skies of step K's indices, whose mean without companions is
   1.0017 and 0.9998; with those the sums would be 1.0256 and 1.0205, a difference far below
   s. The scatter is that of skies without companions; on the rehearsal sky, a tenth of
   whose pairs have a companion and which also carries offsets of mass and distance, the
   ranges are wider (0.0090 against 0.0080; 0.0115 against 0.0099), so a distance in units
   of s may be a little too large. "The two statistics differ" has little power against
   companions: it fires in 0.315 and 0.191 of skies at the matched share.

4. Choices and departures. The plan reads the sky against the fitted two-part form and takes
   the mean of Gamma from skies read against index 1.0; the program reads the simulated skies
   as it reads the sky, with the form fitted on each, and uses that mean (1.0012, 1.0000
   against 1.0006, 0.9996). The ranges hold the form fixed in the resamples. In a bin that is
   not read, Q2 and Q3 are not printed. The identity lines on the sky compare the numbers and
   fitted forms of the twenty-fourth addition, not its ranges. The multiple of the matched
   share rests on one law for the companions' added velocity (step K) and on matched shares
   that differ between the samples (0.04, 0.07, 0.08, 0.06 for the WB5 pairs and 0.01, 0.10,
   0.03, 0.00 for the paper's, from the close bin outward; the paper's are those of step X's
   record, formed on EDR3 motions). An error of the photometric
   masses that differs between the bins is in no gate. Noise along the line, median, in
   circular speeds: 0.015, 0.023, 0.040, 0.062 (WB5) and 0.004, 0.007, 0.012, 0.021 (the
   paper's), across the line the same within 0.001; the noise term in C is at most 0.034.
   For both samples as one, the values of C per bin that the program prints count every pair
   once, while Gamma and the root of Q2 use the close pairs matched in mass and distance to
   each wide bin (step M); the printed columns therefore do not reproduce them.

The sky run is made once, with the identity lines first.

## Dated addition, 2026-12-23, 13:17 UTC: outcome of step Q (a statistic that needs no eccentricity law)

One run, 2026-12-23 13:11:33 to 13:12:17 UTC, record data/dr4_wx_jeans_sky.txt (program of the
twenty-ninth addition, unchanged). The six identity lines passed before any new number: for the
WB5 pairs, the paper's pairs and both samples as one, the number of step F at 2 to 6 and 6 to 20
kAU and the fitted form in the four bins equal those of its record (twenty-fourth addition) to
the last printed digit. Ranges are 5th to 95th over 2,000 resamples with the form held. The bin
at 20 to 50 kAU failed its gate and is not read. The readings are those of the twenty-sixth
addition, that of Gamma as restated in the twenty-ninth. Descriptive; no test; no probability
moves.

1. Q1, Gamma, the scale of the speeds of a wide bin relative to the close bin (trim at u = 2),
   beside its mean (scatter) on Newtonian two-part skies without unseen companions and the
   number of step F:
                               Gamma                       Newtonian skies    step F
     2 to 6 kAU
       both samples as one     1.0125 [0.9970, 1.0275]     1.0012 (0.0080)    0.9865
       WB5 pairs               0.9918 [0.9744, 1.0089]     1.0010 (0.0089)    0.9677
       the paper's pairs       1.0551 [1.0275, 1.0846]     1.0023 (0.0142)    1.0355
     6 to 20 kAU
       both samples as one     1.0240 [1.0040, 1.0434]     1.0000 (0.0099)    0.9947
       WB5 pairs               1.0194 [0.9969, 1.0418]     1.0002 (0.0110)    0.9994
       the paper's pairs       1.0103 [0.9747, 1.0470]     0.9995 (0.0192)    0.9869
   Readings, fixed for both samples as one only, with m0 = 1.0012, 1.0000, m1 = 1.0251, 1.0207
   and s = 0.0080, 0.0099:
     2 to 6 kAU    (1.0125 - 1.0012) / 0.0080 = +1.41;  (1.0125 - 1.0251) / 0.0080 = -1.58
                   "it does not differ from the Newtonian value without unseen companions",
                   "nor from what the matched share of companions gives".
     6 to 20 kAU   (1.0240 - 1.0000) / 0.0099 = +2.42;  (1.0240 - 1.0207) / 0.0099 = +0.33
                   "an excess over the Newtonian value without companions", "of the size the
                   matched share gives"; 1.2 times the matched share would produce it. It is not
                   read as stronger gravity.
   The program prints the plan's sentences ("it does not differ from 1"; "an excess"); those
   above replace them. An excess is read at 6 to 20 kAU in 0.030 of Newtonian skies without
   companions and in 0.524 of those with the matched share (the skies of step K, against their
   own mean and scatter; twenty-ninth addition). That addition warned that a distance in units
   of s may be a little too large. The sky's own ranges, divided by 3.29 (the width of a 5th
   to 95th range of a normal distribution in standard deviations), give (1.0275 - 0.9970) /
   3.29 = 0.0093 and (1.0434 - 1.0040) / 3.29 = 0.0120 in place of 0.0080 and 0.0099; with
   the second the excess at 6 to 20 kAU stands at 0.0240 / 0.0120 = 2.00, on the line.
   The numbers of step F in the table rest on a form that is not validated in the close bin
   nor, for the first, at 2 to 6 kAU (twenty-fourth addition).
   The single samples, without a reading: at 2 to 6 kAU they lie on either side of the pooled
   value and their ranges do not overlap; at 6 to 20 kAU the paper's range contains that of the
   WB5 pairs. At 2 to 6 kAU the two samples have nearly the same C (1.1676 and 1.1811); in the close
   bin, on which every Gamma rests, they do not (1.1893 [1.1661, 1.2132] for the WB5 pairs,
   1.0652 [1.0363, 1.0948] for the paper's).

2. The two statistics, Gamma minus the number of step F, both samples as one:
                    sky                            skies, mean (scatter)     distance
     2 to 6 kAU     1.0125 - 0.9865 = +0.0260      -0.0006 (0.0099)          +2.70 scatters
     6 to 20 kAU    1.0240 - 0.9947 = +0.0293      +0.0015 (0.0113)          +2.47 scatters
   Reading in both bins: "they differ", and neither is preferred. On Newtonian skies this is read
   in 0.045 of cases per bin; the two bins share the close bin and are not independent.
   What can make them differ, with the sizes of the gates record:
   - Unseen companions raise Gamma 1.7 to 2.2 times as much as the median number: at the matched
     share +0.0239 against +0.0119 and +0.0207 against +0.0093, a difference of +0.0120 and
     +0.0114. The sky's differences less the skies' means are +0.0266 and +0.0278. Twice the share
     gives +0.0224 and +0.0217, four times +0.0369 and +0.0390, so that about 2.6 and 2.7 times
     the share would be needed (linear interpolation). By the same rows such shares would raise
     Gamma itself by about +0.061 and +0.057, where the sky has +0.0113 and +0.0240 over m0.
     That is for the central values. With the matched share alone the remainder is (0.0266 -
     0.0120) / 0.0099 = 1.5 and (0.0278 - 0.0114) / 0.0113 = 1.5 scatters, inside the line of
     two, and on skies with the matched share "they differ" is read in 0.315 and 0.191 of
     cases: companions at the matched share are not excluded as the reason.
   - A true noise 1.25 times the assumed gives +0.0001 and +0.0006, radial velocities at 70 km/s
     +0.0001 and +0.0006, separations a^-2 +0.0003 and +0.0021, a^-1 +0.0000 and -0.0022: each far
     below what is seen.
   - A wrong eccentricity law moves the median number and not Gamma (gate (a)). What would be
     needed is a median number about 0.027 too low. On simulated skies read as the sky is
     read, with the form fitted on each, the number of step F averages 1.0019 and 0.9985 (the
     two-part truth) and 1.0026 and 0.9989 (the truth that differs from bin to bin); read
     against one fixed reference of index 1.0 the six truths give 1.0000 to 1.0580 and 0.9964
     to 1.0192. None of the simulated cases gives a median number low by that amount. No
     simulated sky has a form that the two-part law does not describe, as it does not describe
     the paper's pairs (twenty-eighth addition), so this is not tested.
   No cause is concluded.

3. The trim. Gamma of both samples as one, with the mean (scatter) on the Newtonian skies:
                  2 to 6 kAU                                  6 to 20 kAU
     trim 1.5     0.9926 [0.9787, 1.0065]  1.0012 (0.0080)    1.0004 [0.9826, 1.0180]  0.9998 (0.0098)
     trim 2.0     1.0125 [0.9970, 1.0275]  1.0012 (0.0080)    1.0240 [1.0040, 1.0434]  1.0000 (0.0099)
     trim 2.5     1.0139 [0.9981, 1.0297]  1.0012 (0.0080)    1.0316 [1.0107, 1.0527]  1.0002 (0.0100)
     no trim      1.0139 [0.9982, 1.0299]  1.0012 (0.0080)    1.0512 [1.0177, 1.0914]  1.0010 (0.0110)
   Pairs above u = 2: 8 of 11,291 in the close bin, 8 of 6,576 at 2 to 6 kAU, 9 of 3,163 at 6 to
   20 kAU. The number between 1.5 and 2 is not printed.
   At 6 to 20 kAU the excess depends on the trim. With pairs up to u = 1.5 only, Gamma is 1.0004,
   its value on the Newtonian skies within 0.001. Pairs at u between 1.5 and 2, there and in the
   close bin, change it by +0.0236, which is nearly all of the +0.0240 read in item 1; those above
   2 add +0.0272 more. At 2 to 6 kAU the step from 1.5 to 2 is +0.0199, and what lies above 2 adds
   +0.0014. At 6 to 20 kAU the excess thus depends on the pairs between 1.5 and 2 circular
   speeds, there and in the close bin. Without noise a bound
   pair cannot exceed 1.414, and at 6 to 20 kAU the reference, which has the noise and the
   geometric terms, holds 0.018 per cent (WB5) and 0.069 per cent (the paper's) of its orbits
   above 1.5.
   No reading was fixed for the variants. The gates record gives for them, without a pass mark:
   the means and scatters above; for a factor of 1.05 or 0.95 on the speeds, over the same skies
   without it, 1.0499 and 1.0492 or 0.9500 and 0.9508 at a trim of 1.5, and the same within 0.0003
   at 2.5 and without trim. It gives no test of the independence of the form (gate (a)) for any
   trim but 2.0. For companions it gives the shift without trim (+0.0338 and +0.0424 at the
   matched share), not at 1.5 or 2.5: how much of their effect a trim at 1.5 leaves is not known.
   The plan's check found that a trim at 1.5 changes C by several per cent at a noise of 0.25
   circular speeds per component (up to 6.5 for one law); the median noise in the bins read is
   0.004 to 0.040.

4. Q2, the sky alone, no simulated orbit; C with alpha = 1.6 in the weights. Under Newton it is
   the mean ratio of dynamical to photometric mass, plus what companions and geometry add:
                             0.2 to 2 kAU             2 to 6 kAU               6 to 20 kAU
     both samples as one     1.1503 [1.1328, 1.1696]  1.1710 [1.1431, 1.1999]  1.2209 [1.1797, 1.2610]
     WB5 pairs               1.1893 [1.1661, 1.2132]  1.1676 [1.1348, 1.2007]  1.2549 [1.2062, 1.3036]
     the paper's pairs       1.0652 [1.0363, 1.0948]  1.1811 [1.1288, 1.2354]  1.1172 [1.0445, 1.1891]
     Newtonian skies, both   1.0007 (0.0094)          1.0010 (0.0123)          1.0188 (0.0176)
   Root of the ratio, wide over close (for both samples as one the close pairs are matched as
   for Gamma, so that the pooled values cannot be rebuilt from the C above):
     both samples as one     1.0114 [0.9960, 1.0267] at 2 to 6, 1.0334 [1.0134, 1.0530] at 6 to 20 kAU
     WB5 pairs               0.9908 [0.9735, 1.0078]            1.0272 [1.0049, 1.0496]
     the paper's pairs       1.0530 [1.0252, 1.0822]            1.0241 [0.9889, 1.0608]
     Newtonian skies, both   1.0002 (0.0080)                    1.0090 (0.0100)
   Gate (e) failed at 6 to 20 kAU (the paper's pairs), so the values there have no reading; the
   plan fixed no sentence for those at 2 to 6 kAU.
   The slope alpha in the weights, both samples as one:
                        C, the three bins             root of the ratio
     alpha 1.0          1.0479, 1.0681, 1.1184        1.0119, 1.0362
     alpha 1.6          1.1503, 1.1710, 1.2209        1.0114, 1.0334
     alpha 2.0          1.2244, 1.2459, 1.2961        1.0112, 1.0321
   From alpha 1.0 to 2.0 C rises by 16 to 17 per cent, and the root of the ratio falls by 0.0007
   and 0.0041 (alpha 1.3 is in the record).
   The level, without a reading: the sky's C is 1.15 to 1.22 where simulated Newtonian skies
   without companions give 1.00 to 1.02. Part of the distance from 1 hangs on alpha (1.05 to 1.12
   at alpha 1.0). Photometric masses with a scatter of a tenth raise C by about 1 per cent
   (twenty-sixth addition). The companions of the simulated skies carry no mass, so what their
   mass would add is not known from this record. It does not say whether the level comes from
   masses, companions, the slope or something else.

5. Q3, the two terms apart, a description: mean of the squared component less its noise, sky minus
   reference, every pair once, trim 2; and what each adds to C:
                          along the line              across the line             in C
     0.2 to 2 kAU
       both               +0.0276 [+0.0232, +0.0321]  +0.0251 [+0.0207, +0.0296]  +0.1105, +0.0387
       WB5                +0.0349 [+0.0294, +0.0408]  +0.0306 [+0.0250, +0.0364]  +0.1400, +0.0472
       the paper's        +0.0136 [+0.0069, +0.0207]  +0.0076 [+0.0008, +0.0146]  +0.0547, +0.0118
     2 to 6 kAU
       both               +0.0312 [+0.0248, +0.0380]  +0.0304 [+0.0242, +0.0371]  +0.1251, +0.0470
       WB5                +0.0301 [+0.0226, +0.0379]  +0.0303 [+0.0230, +0.0378]  +0.1207, +0.0467
       the paper's        +0.0361 [+0.0240, +0.0490]  +0.0269 [+0.0154, +0.0386]  +0.1448, +0.0415
     6 to 20 kAU
       both               +0.0350 [+0.0254, +0.0447]  +0.0396 [+0.0302, +0.0495]  +0.1403, +0.0611
       WB5                +0.0419 [+0.0306, +0.0529]  +0.0451 [+0.0342, +0.0562]  +0.1680, +0.0695
       the paper's        +0.0130 [-0.0033, +0.0301]  +0.0252 [+0.0073, +0.0433]  +0.0522, +0.0389
   For both samples as one the excess over the reference is in both components alike in each bin:
   slightly more along the line in the close bin, equal within 0.001 at 2 to 6 kAU, slightly more
   across it at 6 to 20 kAU, the ranges overlapping each time. All eighteen central values are
   positive; one range, the paper's along the line at 6 to 20 kAU, holds zero. The part along the
   line adds more to C because its weight is 2.6 times that of the other.

6. What stands.
   (a) For both samples as one Gamma is 1.0125 [0.9970, 1.0275] at 2 to 6 kAU and 1.0240 [1.0040,
       1.0434] at 6 to 20 kAU. The first does not differ from the Newtonian value without unseen
       companions, nor from what the matched share gives; the second is an excess over the value
       without companions, of the size the matched share gives (1.2 times that share); with
       the scatter of the sky's own range it stands at 2.00, on the line.
       Orientation, not a reading: in gate (b) a factor of 1.05 on the speeds returns 1.0513 and
       1.0491, a factor of 0.95 returns 0.9512 and 0.9508.
   (b) Over six eccentricity truths, at a trim of 2, the mean of Gamma moves by at most 0.0010
       in each of these bins (gate (a)); the identity still supposes eccentricities distributed
       alike at every semi-major axis. On the same pairs the median number of step F, which
       needs a fitted law, is 0.9865 and 0.9947.
   (c) The two statistics differ, by 2.70 and 2.47 scatters, and neither is preferred.
   (d) The excess at 6 to 20 kAU depends on the trim: 1.0004, 1.0240, 1.0316 and 1.0512 with trims
       at 1.5, 2.0, 2.5 and without. It depends on the pairs faster than 1.5 circular speeds,
       in that bin and in the close bin.
   (e) C of the sky alone is 1.15 to 1.22 for both samples as one, above the 1.00 to 1.02 of
       Newtonian skies without companions; it depends on the slope assumed and has no reading.
   (f) Not excluded, and in no gate: an error of the photometric masses that differs between the
       bins; pairs that are not bound or not in a steady state; a bend of the separation law.
       The multiple of the matched share rests on one law for the companions' added velocity,
       and the paper's matched shares come from EDR3 motions; no other was tried. The
       independence of the form was gated at a trim of 2 only. Errors common to both releases
       are not tested. Nothing is read at 20 to 50 kAU.
   (g) Not explained: why the two statistics differ; what the pairs between 1.5 and 2 circular
       speeds and above are; the level of C; why the two samples differ in the close bin (1.1893
       against 1.0652), and with it in Gamma at 2 to 6 kAU (0.9918 against 1.0551).

## Dated addition, 2026-12-23, 15:04 UTC: step P, the mass level and the fastest pairs; plan

Written and published before the look it describes. Descriptive; no archive query; no test; no
probability moves. Pairs, samples, bins, the reference and the statistic C are those of step Q.

Why. Step Q left three things open. C of the sky alone, which under Newton is the mean ratio of
dynamical to photometric mass, is 1.15, 1.17 and 1.22 in the three closer bins, where the
medians of the scaled speed ask for 8 to 11 per cent more mass. The excess of Gamma at 6 to 20
kAU is gone when pairs above 1.5 circular speeds are left out. And the paper's pairs read 1.07
in the close bin where the other sample reads 1.19. One cause could give all three: stars with
an unresolved companion. Its mass is missing from a photometric mass, which raises C at every
separation; a star that hides an equal companion has about 1.7 times its photometric mass, so
a bound pair of two such stars can reach 1.414 x sqrt(1.7) = 1.84 circular speeds as we
compute them; a companion on a long inner orbit adds motion as well, which a second moment
heeds more than a median; and how many such stars a sample keeps depends on how it was chosen.
This program's earlier work on the EDR3 pairs of the paper found 12.3 per cent of the stars
more than 0.4 mag above the main sequence at their colour (calcs/stage3j_massbudget.py) and
fitted a companion blended into the star's light in 0.12 to 0.20 of the stars, depending on
the law of mass ratios assumed, the better fits leaning to equal masses
(data/stage7jz2c_cert.txt). The look asks the sky with a
property of the stars that is not derived from the velocities: the height of a star above the
main sequence at its colour. It has been used once here as a cut, on the paper's pairs with
EDR3 motions, where leaving out pairs with a star above 0.4 mag raised the ratio of medians
of wide to close pairs (calcs/stage7i_ablations.py); the level of C was not known then.

Definitions.
- Height. delta = M_G - R(BP-RP) for each star, with M_G from the EDR3 G magnitude and the
  star's own parallax, as in its photometric mass, EDR3 colours, no correction for
  extinction. R is the ridge as in the earlier work: the running median of M_G in 40 equal
  bins of colour between the 0.5th and 99.5th percentiles of colour, bins with more than 30
  stars, interpolated linearly, drawn once from all stars of the clean pairs of both samples.
  Negative delta is brighter than the ridge.
- Stars: "high", -1.2 <= delta < -0.4; "on the ridge", |delta| <= 0.4; "low", 0.4 < delta <=
  1.2; "outside" otherwise (beyond 1.2 mag either way, which includes white dwarfs; no
  colour; colour outside the range of the ridge).
- Pairs: class A, both stars on the ridge; class B, at least one star high and the other on
  the ridge or high; class L, at least one star low and the other on the ridge or low. The
  rest is counted and left out. Class L is a comparison class, not a control: a companion
  does not move a star from the ridge to there, but the stars there are another population
  (metal-poor, or with a parallax in error), and a companion can sit on a low star.
- Redder pairs: both stars with BP-RP at or above 0.80. Bluer stars leave the main sequence
  with age and a height there need not be a companion. Every number is printed for all pairs
  and for the redder pairs; readings are made on all pairs and the redder pairs are quoted
  beside them.
- Masses are the photometric masses of the earlier steps, unchanged, in every part.
- The reference of each pair is the one of step Q. Cells of mass and distance, for the
  matched anchor and for the dealings, have the edges of the full samples in every class.
- The level of a class in a bin is the ratio of C of the sky to C of the reference over the
  pairs of that class. A dealing gives the pairs' classes at random among the pairs of the
  same sample, the same bin and the same cell of mass and distance.

P1. The classes, from photometry alone. Shares of stars and of pairs in each class, by bin and
    sample; the width of delta by colour and the correlation of the two stars' delta; the
    share of high stars against distance, angular separation and the larger ruwe; the count
    of stars "outside" and why.
P2. The level by class, and the level of the median (the sky's median of ln u minus the
    reference's), for classes A, B and L, by bin, for each sample and for both as one, with
    5th to 95th ranges over 2,000 resamples. Beside them the differences of level B minus A
    and L minus A with their place among 2,000 dealings.
P3. Wide over close on class A alone: Gamma of step Q and the median number of step S (the
    form of the full samples held), anchor matched among the class A pairs, with ranges; the
    level of the wide bin and of its matched anchor apart, for class A and for all pairs; the
    share of pairs kept in each cell and the occupancy of the anchor's cells; the same for
    class B, printed without a reading.
P4. The fastest pairs. Counts of pairs with u in (1.414, 1.5], (1.5, 2] and above 2, by bin
    and sample, beside the counts the reference gives; the part of C minus 1 carried by the
    pairs with u up to 1, in (1, 1.414] and in (1.414, 2]; the share of class B in each of
    the three slices against its share among the other pairs of the same bin, with its place
    among 2,000 dealings; medians of the larger ruwe, G of the fainter star, distance, angular
    separation, mass ratio, colour, galactic latitude, the difference of the two parallaxes
    over its error, the difference between the two releases and (where both stars have one)
    the radial-velocity difference, in the two groups; the two terms of C in each slice (a
    pair that is bound and heavier than its photometric mass keeps the reference's ratio of
    the two, added motion and chance pairs need not).
P5. Descriptions, no reading: the level by band of the higher star's delta (seven bands from
    -1.2 to above 0.4); by third of |delta_1 - delta_2|, in which a shift common to the two
    stars cancels as far as it is the same at both colours, and a lift of one star does not;
    by third of the difference between the two releases, within class A and within class B,
    and the median of that difference by class; by third of distance, by ruwe quartile inside
    the clean cut and by G of the fainter star; the ratio of the two terms of C (along and
    across the line) beside the reference's, by class; the paper's close bin against the other
    sample's, class by class; the slope of the counts in projected separation inside each
    bin, by sample and class.

Simulated skies, before the sky. They use the sky's photometry and no velocity of the sky.
(a) Newtonian skies of step Q's kind, every pair in its true class of the sky. Over skies
    the mean of the differences of level B minus A and L minus A lies within 0.02 of 0 in
    each bin; Gamma on class A lies within 0.01 of 1, and within 0.01 of 1.05 when the wide
    pairs' orbital speeds are multiplied by 1.05. A bin that fails is not read in P3; if the
    close bin fails the first mark, L1 is not read.
(b) Skies with companions that carry mass and light. Each star keeps its photometric mass. A
    share f of stars hides a companion of mass ratio q; the star's true mass is what gives
    its observed light together with the companion under the table of the photometric masses;
    the pair's orbital speed is multiplied by the square root of true over photometric mass;
    the heights are simulated: a shift common to the pair and one of each star, Gaussian, with
    the width of the low side of the sky's delta and the sky's correlation between the two
    stars, plus the lift of the combined light at the combined colour; the classes are those
    of the simulated heights. Cases: f = 0.124 with a density of mass ratios six times higher
    above 0.9 than below, and f = 0.159 with mass ratios uniform from 0.1 to 1 (the two fits
    of the earlier work); f = 0.30 uniform; f = 0.159 in the close bin and 0.212 in the wide
    bins. No added motion in these cases; one more adds to the second the motion of step K's
    skies at the matched share, dealt without regard to which stars hide a companion.
(c) Skies without companions in which the masses err with the height: true mass = photometric
    mass x exp(k delta), with k = -0.15 and +0.15 per mag (a star 0.4 mag above the ridge
    heavier, or lighter, by 6 per cent than the table gives), classes of the sky.
(d) For every case of (a), (b) and (c): the levels of all pairs, of A, B and L, the share of
    B, the counts of P4 and their share of B, Gamma of all pairs and of class A, and the
    share of skies in which each sentence of L1, L3 and L4 below is made. On the skies of (a)
    each must be made in at most about 0.05 of skies; a sentence that is made more often
    there is not read on the sky.
(e) Identity. On the sky the numbers of the thirtieth addition are reproduced to the last
    printed digit before any new number is printed.

Readings fixed now, for both samples as one.
L1. In the close bin, the difference of level B minus A among its dealings: above the 97.5th
    percentile, "the level is higher in pairs with a star above the main sequence"; below the
    2.5th, "the level is lower in pairs with a star above the main sequence"; otherwise "no
    difference between the classes is resolved", with the share of (d) for the first two
    cases of (b) beside it. The same three sentences for L minus A ("below the main
    sequence"). The wide bins are printed with the same percentiles and carry no reading.
L2. The levels of A and of B in the close bin are quoted beside the means and scatters of
    every case of (b) and (c), naming the cases within twice whose scatter both lie. If the
    level of A lies above the mean plus twice the scatter of every case of (b): "blended
    companions of the cases simulated do not account for the level of the pairs on the
    ridge". No sentence on the mass table is made.
L3. Gamma on class A, in each wide bin that passes (a), by the rule of the twenty-ninth
    addition with the mean and scatter of class A on the skies of (a): within twice the
    scatter "it does not differ from the Newtonian value without unseen companions", above
    "an excess", below "a deficit". It is quoted beside Gamma of all pairs; their difference,
    less its mean on the skies of (a), is read against its scatter there: within twice, "no
    change by the cut is resolved"; otherwise "the cut changes it", with the direction.
L4. The pairs with u in (1.414, 2], the three closer bins together: if the share of class B
    among them lies above the 97.5th percentile of the dealings, "pairs with a star above the
    main sequence are over-represented above the Newtonian bound"; otherwise "no
    over-representation is resolved". The three slices are printed apart.
- A reading is not a cause. A height can be youth, metallicity, extinction or a wrong
  parallax as well as a companion. A metal-rich star sits above the ridge, and at its
  magnitude it may be heavier than the table gives; how much is not measured here, and (c)
  shows what such a link alone would give in classes B and L.
- No verdict on a law of gravity is drawn.

Weakness, stated now. The height catches companions of comparable mass only: one of 0.6 of
the star's mass brightens it by about 0.1 mag and adds over half its mass, so class A is cleaner,
not clean, and (b) prints by how much. Companions resolved from the star but outside the
pair's two sources add mass and no light, and no class removes them. The width of delta at a
fixed colour is about 0.3 mag, so single stars cross the line at 0.4 in both directions. A
cut on height is a cut on metallicity, age and distance error; what is common to the bins
cancels in Gamma, what differs does not: the share of close companions may grow or fall with
the separation of the wide pair, "unresolved" is an angle and the bins differ in distance,
and young stars sit above the ridge. Class A drops pairs from the fast tail, so it is in
part a second trim on speed. The dealings take the pairs of a cell as alike; they may differ
in mass ratio, colour, angular separation and noise within it. The ridge is drawn from the
stars it classifies and is a median that holds the blended stars. The classes are smaller
than the samples, classes B and L much smaller: ranges are wider, and a level over fewer
than 100 pairs is printed as a count only. The skies of (b) deal companions without regard
to ruwe, which the clean cut has already used against them, and give their motion, in the
one case that has it, without regard to their mass or light; the photocentre of an equal
pair does not move. The cases of (b) and (c) are cases, not measurements.

## Dated addition, 2026-12-23, 15:43 UTC: step P, the program and its gates; readings restated

Committed with the program and before its one run on the sky. The program is
calcs/dr4_wx_height.py, SHA-256
ad209dbdeff42967d471a2232f9306e3bd3ffd22e3bb996866287231ff9c420d. Its records so far hold no
velocity of the sky: data/dr4_wx_height_selftest.txt (46 of 46 checks pass),
data/dr4_wx_height_gates.txt (800 skies per case, 2,000 dealings) and
data/dr4_wx_height_skytest.txt (the whole path of the sky run on one simulated sky; the
twelve identity lines pass). With all classes taken together the program returns the C and
the Gamma of step Q and the median number of step F.

A deviation from the plan, made before the look. The plan draws the ridge from the 0.5th
percentile of colour. That percentile is BP-RP 0.036, and in the four bluest of the forty
bins the running median of M_G is 12.0 to 12.8, where the next bin has 2.90: those four bins
hold mostly white dwarfs. Taken as worded, 170 white dwarfs would be "on the ridge" with a
main-sequence mass (a count from colour, G and parallax, made apart; it is in no record).
The program starts the ridge at BP-RP 0.390 and calls bluer stars "outside". 227 stars and
202 pairs change class by it (117, 23 and 40 pairs leave classes A, B and L). The sky run
prints the levels and their differences with the classes as worded as well, as a check
without a reading.

The classes, from photometry alone (P1). Of the stars of both samples 10.2 per cent are
high, 76.2 on the ridge, 9.1 low and 4.5 outside (1,940 stars: 857 more than 1.2 mag above,
407 more than 1.2 below, 672 with a colour out of range, 4 without a colour). High stars
are 11.6 per cent in the test's sample (called the WB5 pairs in the additions above) and 6.5
per cent in the paper's. Their share grows with distance (by fifths of distance 8.6 to 13.6
per cent in the test's sample, 4.4 to 9.1 in the paper's). The two stars' heights correlate
at 0.535, and at 0.549 for pairs with both within 0.83 mag of the ridge, the value used in
the simulations. The width of delta is 0.14 to 0.17 mag at BP-RP 1.13 to 1.92 and 0.41 to
0.43 beyond 2.47. Class B holds 0.135 of the pairs of the close bin. Class B of the paper's
pairs at 6 to 20 kAU holds 84 pairs, so no level is printed for it.

Gates. On the Newtonian skies (a) every mark is met at 0.2 to 2, 2 to 6 and 6 to 20 kAU,
for each sample and for both as one (the paper's classes B and L hold fewer than 100 pairs
at 6 to 20 kAU and have no mark there). For both as one the mean difference of level B
minus A is -0.0036, -0.0017 and +0.0034 in the three bins and L minus A -0.0033, -0.0018
and +0.0063 (mark 0.02); Gamma on class A is 1.0010 and 0.9986 at 2 to 6 and 6 to 20 kAU,
and 1.0510 and 1.0479 with the wide pairs' speeds times 1.05 (mark 0.01). Its scatter per
sky is 0.0103 and 0.0124, against 0.0080 and 0.0099 for all pairs; the difference between
the two has a scatter of 0.0058 and 0.0074. At 20 to 50 kAU the mark with speeds times 1.05
fails for the paper's pairs (1.0368), as in step Q, and the bin is not read; the program
prints no level there either, which the plan did not say. Every sentence of L1, L3 and L4
is made in at most 0.039 of the skies of (a), each direction counted apart, so all are read.

The cases, both samples as one. Levels in the close bin with their scatter per sky, Gamma of
all pairs at 2 to 6 and 6 to 20 kAU, and the number of pairs per sky with u in (1.414, 2]
in the three closer bins with the share of class B among them. "Twins" is the law six times
denser above a mass ratio of 0.9; "+ motion" is the second case with the motion of step K
added; f 0.159 / 0.212 is the rate in the close and in the wide bins.

  case                 all    A               B               L               Gamma          fast pairs
  (a) Newton           0.9996 1.0008 (0.0123) 0.9972 (0.0255) 0.9975 (0.0232) 1.001, 1.000   1.2 (0.06)
  (b) f 0.124, twins   1.0664 1.0233 (0.0137) 1.1698 (0.0230) 1.0244 (0.0269) 1.001, 1.000  18.1 (0.65)
  (b) f 0.159, uniform 1.0732 1.0395 (0.0135) 1.1614 (0.0227) 1.0367 (0.0268) 1.001, 0.999  17.1 (0.57)
  (b) f 0.30, uniform  1.1384 1.0804 (0.0144) 1.2453 (0.0215) 1.0733 (0.0304) 1.001, 0.999  35.4 (0.61)
  (b) f 0.159 / 0.212  1.0732 1.0395 (0.0135) 1.1614 (0.0227) 1.0367 (0.0268) 1.013, 1.011  20.3 (0.59)
  (b) f 0.159 + motion 1.1013 1.0658 (0.0145) 1.1904 (0.0242) 1.0683 (0.0285) 1.023, 1.019 110.4 (0.29)
  (c) k = -0.15        1.0006 1.0003 (0.0123) 1.0669 (0.0273) 0.9449 (0.0219) 1.004, 1.001   1.4 (0.19)
  (c) k = +0.15        1.0010 1.0020 (0.0123) 0.9343 (0.0240) 1.0551 (0.0246) 0.999, 0.999   1.4 (0.04)

Without added motion, blended companions at the rates fitted earlier raise the level of all
pairs by 7 per cent and a rate of 0.30 raises it by 14 per cent. The cut on height removes
only part of this: class A still reads 2 and 4 per cent high at the two fitted rates and 8
per cent high at 0.30. With the same rate in every bin and no added motion Gamma stays
within 0.002 of its value on the skies of (a), for all pairs and for class A; with the
motion of step K it rises by about 0.02 in both.

What the readings can tell, restated before the look on what these skies show. The rules of
the plan stand; these sentences go with them.
- L1. "Higher" for class B is made in 0.995 to 1.000 of the skies with companions, and also
  in 0.645 of the skies of (c) with k = -0.15, which hold no companion. The sentence on class
  B alone therefore does not tell a companion from masses that err with the height. The
  sentence on class L helps in one direction only: "lower" is made in 0.541 of the skies
  with k = -0.15 and in 0.018 to 0.024 of those with companions, where class L sits within
  0.01 of the level of class A. If "lower" is made, it speaks for masses that err with the
  height, as far as the low stars of the sky are like the simulated ones; if it is not
  made, nothing is decided. The two sentences are quoted together.
- L2. The simulated skies hold more pairs of class B than the sky (0.225 to 0.231 of the
  close bin in the first two cases, 0.290 in the third, against 0.135). The simulated
  heights of single stars have the width of the sky's low side on both sides of the ridge,
  and the companions come on top. Single stars on the high side dilute class B, so its
  levels in the table are probably too low for their rates; by how much was not simulated,
  nor what the width does to class A. The shares in which sentences are made are
  approximate for the same reason. The rule of L2 is applied as written, but a level of B
  above a case is not taken to exclude that rate. The sentence of L2 on the pairs on the
  ridge is made above 1.109, the mean plus twice the scatter of the case f = 0.30.
- L3. With the same rate of companions in every bin and no added motion "an excess" is made
  in 0.02 to 0.06 of skies and "the cut changes it" in 0.03 to 0.12 in each direction. With
  a rate a third higher in the wide bins these are 0.117 and 0.136 (an excess) and 0.159
  and 0.110 (the cut changes it, downward). With the motion of step K "an excess" on class
  A is made in 0.606 and 0.393 of skies: the cut does not remove companions that move the
  star, and an excess is not read as stronger gravity. A factor of 1.05 on the wide pairs'
  speeds is called an excess in 0.996 and 0.973 of skies. So on class A "it does not
  differ" speaks against a factor of that size, unless something offsets it, and says
  little about companions; "no change by the cut is resolved" says almost nothing about
  them.
- L4. With mass alone the sentence is made in 0.925 and 0.801 of skies of the first two
  cases; with the motion of step K, dealt without regard to class, in 0.301, where 110 pairs
  per sky lie in (1.414, 2] against 17 to 18 from mass alone. "No over-representation is
  resolved" would not speak against companions that move the star.

Weakness, added. On the skies of (a), in the close bin, "lower" is made more often than
"higher" (0.039 against 0.013 for class B): both B and L lie 0.003 to 0.004 below A in the
mean, within the mark, and the cause was not sought. The simulated pairs are less alike in
height than the sky's once companions are added (correlation 0.27 to 0.34 against 0.549).
Below 0.102 solar masses the companion's light is that of 0.102. The range of the dealings
of a difference of level need not be centred on zero, so a difference is quoted with that
range and never alone. The cases of (b) and (c) are taken one by one; none combines
companions with masses that err. Gamma of a single sample is not matched in mass and
distance, as in step Q. The identity lines hold C and Gamma of step Q; the median number of
step F is printed again in P3 for all pairs and is to be compared with 0.9865 and 0.9947.
Not exercised before the run: the reading of the measured velocities and the marker file
of a real run (its guard is tested).

## Dated addition, 2026-12-23, 15:54 UTC: outcome of step P (the mass level and the fastest pairs)

One run, 2026-12-23 15:43:39 to 15:44:31 UTC, record data/dr4_wx_height_sky.txt, program as
committed (calcs/dr4_wx_height.py, SHA-256
ad209dbdeff42967d471a2232f9306e3bd3ffd22e3bb996866287231ff9c420d). The twelve identity lines, C and
Gamma of step Q for each sample and for both as one, pass before any new number. The median number
of step F, printed again for all pairs, is 0.9865 at 2 to 6 kAU and 0.9947 at 6 to 20 kAU, as
recorded. Ranges are 5th to 95th over 2,000 resamples. The bin at 20 to 50 kAU failed its gate and
is not read (its counts are in the record). u is the projected relative speed over the circular
speed of the photometric masses at the projected separation; Gamma is the wide-over-close ratio of
the statistic C as a factor on speeds, 1 under Newton. The definitions and readings are those of
the thirty-first addition, with what they can tell as restated in the thirty-second. Descriptive;
no test; no probability moves.

1. The classes. Both stars on the ridge (A), a star more than 0.4 mag above it (B), a star more
   than 0.4 mag below it (L); pairs, both samples as one, with the share of the bin:
                     A                B                L                left out
     0.2 to 2 kAU    6,841 (60.6%)    1,521 (13.5%)    1,860 (16.5%)    1,069 (9.5%)
     2 to 6 kAU      4,175 (63.5%)    1,193 (18.1%)      696 (10.6%)      512 (7.8%)
     6 to 20 kAU     2,045 (64.7%)      544 (17.2%)      336 (10.6%)      238 (7.5%)

2. P2, the level by class: C of the sky over C of the reference, pairs with u up to 2, both samples
   as one. "Median" is the sky's median of ln u minus the reference's. The level is in squares of
   the speed: one factor on all speeds would give a level of exp(2 x median), about 1 + 2 x median
   for small shifts (for class B in the close bin 1.307, against 1.268 to first order).
              0.2 to 2 kAU                2 to 6 kAU                  6 to 20 kAU
     level
       all    1.1491 [1.1317, 1.1681]     1.1722 [1.1444, 1.2013]     1.1975 [1.1571, 1.2374]
       A      1.1095 [1.0869, 1.1343]     1.1483 [1.1156, 1.1845]     1.1238 [1.0757, 1.1725]
       B      1.2864 [1.2319, 1.3432]     1.2979 [1.2265, 1.3695]     1.4092 [1.3072, 1.5158]
       L      1.0390 [0.9973, 1.0809]     1.0818 [1.0028, 1.1616]     1.1796 [1.0614, 1.3129]
     median
       all    +0.0512 [+0.0393, +0.0612]  +0.0369 [+0.0243, +0.0559]  +0.0436 [+0.0170, +0.0633]
       A      +0.0315 [+0.0170, +0.0450]  +0.0280 [+0.0072, +0.0459]  +0.0086 [-0.0175, +0.0342]
       B      +0.1340 [+0.1026, +0.1648]  +0.0920 [+0.0456, +0.1249]  +0.1358 [+0.0950, +0.1847]
       L      +0.0071 [-0.0225, +0.0394]  +0.0211 [-0.0332, +0.0704]  +0.0344 [-0.0391, +0.1023]
   L1, close bin. The dealings are given from their 2.5th to their 97.5th percentile.
     B minus A  +0.1768, dealings -0.0436 to +0.0901, share below 1.0000 (redder pairs +0.2130,
                -0.0431 to +0.1047): "the level is higher in pairs with a star above the main sequence"
     L minus A  -0.0706, dealings -0.0261 to +0.0948, share below 0.0000 (redder pairs -0.0901,
                -0.0476 to +0.0813): "the level is lower in pairs with a star below the main sequence"
   The first sentence alone does not tell a companion from masses that err with the height. The
   second, by the restated reading, speaks for masses that err with the height, as far as the low
   stars of the sky are like the simulated ones ("lower" is made in 0.541 of skies with k = -0.15
   and in 0.018 to 0.024 of those with companions). Neither case of (c) gives the level of A.
   The wide bins, without a reading: B minus A +0.1496 (dealings -0.0866 to +0.0853) and +0.2854
   (-0.1089 to +0.1568); L minus A -0.0665 (-0.1065 to +0.1049) and +0.0558 (-0.1511 to +0.1497).
   L2, close bin. The level is 1.1095 for A and 1.2864 for B (redder pairs 1.1140 and 1.3270).
   Distances of the sky from each simulated case, in scatters of the case:
     case                      A, mean (scatter)  distance    B, mean (scatter)  distance
     (b) f 0.124, twins        1.0233 (0.0137)    +6.28       1.1698 (0.0230)    +5.08
     (b) f 0.159, uniform      1.0395 (0.0135)    +5.18       1.1614 (0.0227)    +5.50
     (b) f 0.30, uniform       1.0804 (0.0144)    +2.02       1.2453 (0.0215)    +1.91
     (b) f 0.159 + motion      1.0658 (0.0145)    +3.01       1.1904 (0.0242)    +3.96
     (c) k = -0.15             1.0003 (0.0123)    +8.87       1.0669 (0.0273)    +8.03
     (c) k = +0.15             1.0020 (0.0123)    +8.71       0.9343 (0.0239)    +14.70
   (The case f 0.159 / 0.212 is the second one in this bin.) No case has both levels within twice
   its scatter. The level of A lies above the mean plus twice the scatter of every case of (b):
   "blended companions of the cases simulated do not account for the level of the pairs on the
   ridge". For f = 0.30 this holds by 0.0003 only: the line is at 1.0804 + 2 x 0.0144 = 1.1092, and
   its mean over 800 skies is itself known to 0.0005 only (0.0144 / sqrt(800)), so against that case
   the sentence is marginal (redder pairs: 1.1140 against a line at 1.0797 + 2 x 0.0159 = 1.1115).
   As restated, a level of B above a case does not exclude its rate.

3. The two samples apart: the test's sample (the WB5 pairs) and the paper's. Levels in the close
   bin with the first minus the second, then class A in the two wider bins:
                     the test's                 the paper's                difference
       all           1.1868 [1.1636, 1.2109]    1.0666 [1.0371, 1.0963]    +0.1202 [+0.0832, +0.1577]
       A             1.1469 [1.1179, 1.1777]    1.0473 [1.0140, 1.0814]    +0.0996 [+0.0555, +0.1455]
       B             1.3026 [1.2396, 1.3667]    1.2291 [1.1209, 1.3395]    +0.0735 [-0.0507, +0.1983]
       L             1.0629 [1.0135, 1.1125]    0.9591 [0.8853, 1.0368]    +0.1039 [+0.0102, +0.1925]
       A, 2 to 6     1.1356 [1.0962, 1.1796]    1.1816 [1.1209, 1.2429]
       A, 6 to 20    1.1546 [1.0976, 1.2136]    1.0462 [0.9653, 1.1293]
   In the close bin the difference has the same sign in every class; for B its range holds zero (in
   the redder pairs for L as well). It is there with both stars on the ridge, so the different
   shares of the classes do not account for all of it. On class A the three levels of the test's
   sample are alike; in the paper's the middle bin stands above the other two, which are equal
   within 0.0011 (its range lies above that of the close bin and overlaps that of the widest). No
   reading was fixed for one sample.

4. P3, wide over close, class A, both samples as one. L3:
                                        2 to 6 kAU                  6 to 20 kAU
     Gamma of class A                   1.0163 [0.9974, 1.0361]     1.0063 [0.9819, 1.0306]
       Newtonian skies, distance        1.0010 (0.0103), +1.49      0.9986 (0.0123), +0.62
     Gamma of all pairs                 1.0125 [0.9970, 1.0275]     1.0240 [1.0040, 1.0434]
     A minus all                        +0.0039                     -0.0178
       its mean on the skies, distance  -0.0003 (0.0058), +0.71     -0.0013 (0.0074), -2.23
     redder pairs: class A              1.0188 [0.9988, 1.0404]     1.0083 [0.9803, 1.0367]
       all; A minus all, distance       1.0130; +0.0058, +0.96      1.0270; -0.0187, -2.17
   Redder pairs, class A: distances +1.56 and +0.67. For class A in both bins: "it does not differ
   from the Newtonian value without unseen companions". For the cut: "no change by the cut is
   resolved" at 2 to 6 kAU; "the cut changes it", downward, at 6 to 20 kAU.
   Fixed before the look: a factor of 1.05 on the wide pairs' speeds is called an excess on class A
   in 0.996 and 0.973 of skies, so "it does not differ" speaks against a factor of that size, unless
   something offsets it; it says little about companions. The change by the cut, downward, is also
   read in 0.110 of skies with a rate of companions a third higher in the wide bins, and the cut
   takes pairs from the fast tail, so it is in part a second trim on speed.
   The median number on class A is 0.9964 [0.9714, 1.0208] and 0.9795 [0.9511, 1.0095], against
   0.9865 and 0.9947 for all pairs; the ranges of both changes hold zero. Class B, without a
   reading: Gamma 1.0117 [0.9752, 1.0490] and 1.0538 [1.0094, 1.1001].
   The single samples, without a reading: at 2 to 6 kAU Gamma of class A is 0.9951 [0.9735, 1.0175]
   in the test's sample (skies 1.0000 (0.0120), distance -0.4) and 1.0622 [1.0296, 1.0954] in the
   paper's (skies 1.0036 (0.0170), distance +3.4); at 6 to 20 kAU 1.0034 and 0.9995. At 2 to 6 kAU
   the pooled value joins two samples that do not agree, as it does for all pairs (0.9918 and
   1.0551). The paper's value is not read as stronger gravity, nor is its cause known.

5. P4, the fastest pairs. Pairs of the sky, with the number the reference gives in brackets; both
   samples as one:
                     u 1.414 to 1.5    1.5 to 2     above 2
     0.2 to 2 kAU    18 (0.00)         41 (0.00)    8 (0.00)
     2 to 6 kAU      20 (0.04)         61 (0.02)    8 (0.00)
     6 to 20 kAU     14 (0.30)         38 (0.65)    9 (0.31)
   Between 1.414 and 2 the close bin holds 54 pairs of 7,741 in the test's sample and only 5 of 3,550
   in the paper's; at 2 to 6 kAU it is 62 of 4,904 and 19 of 1,672, at 6 to 20 kAU 45 of 2,384 and 7
   of 779. In all they are 192. The simulated skies hold there, per sky, 1.2 without companions, 17
   to 18 with companions of mass alone at the two fitted rates, 35 at f = 0.30, and 110 with the
   motion of step K added.
   C of the sky minus C of the reference (which stands for 1), by band of u:
                     u to 1     1 to 1.414    1.414 to 2    sum
     0.2 to 2 kAU    +0.0108    +0.1013       +0.0372       +0.1493
     2 to 6 kAU      -0.0164    +0.0941       +0.0944       +0.1720
     6 to 20 kAU     -0.0208    +0.1018       +0.1204       +0.2014
   The pairs up to 1.414 carry +0.1121, +0.0777 and +0.0810, those above it +0.0372, +0.0944 and
   +0.1204. From the close bin to 6 to 20 kAU the sum rises by 0.0521: the band above 1.414 rises
   by 0.0832 and the rest falls by 0.0311. For both samples as one the rise of C above the
   reference with separation is thus carried by pairs above the Newtonian bound; most of the excess
   in the close bin is not. In the paper's alone C does not rise steadily (sums +0.0665, +0.1863,
   +0.0911). This is arithmetic on bands, not a division by cause: a mass that is too low moves
   pairs in every band.
   L4, the three bins together: 39 of the 192 pairs are of class B (0.203, the others 0.154);
   dealings 0.120 to 0.219, share below 0.8845: "no over-representation is resolved". The opposite
   sentence is made in 0.925 and 0.801 of skies with companions of mass alone at the two fitted
   rates and in 0.301 with motion, so this does not speak against companions that move the star. In
   the redder pairs, 34 of 140 (0.243, the others 0.150; dealings 0.107 to 0.236, share below
   0.9825), the share lies above the 97.5th percentile; the reading was fixed on all pairs.
   Medians, each as three numbers: pairs above 1.414 (those above 2 included); the other pairs; the
   other pairs weighted to the bins of the fast ones. The record gives no ranges for them.
                                          the test's (184 fast)     the paper's (33 fast)
     larger ruwe                          1.0299 / 1.0204 / 1.0194  1.0246 / 1.0216 / 1.0198
     G of the fainter star                16.251 / 16.010 / 15.969  14.681 / 13.944 / 13.938
     difference between the releases      1.860 / 1.667 / 1.681     3.614 / 1.981 / 2.058
     radial-velocity difference, km/s     2.436 / 1.984 / 1.954     0.963 / 0.806 / 0.742
   In both samples the fast pairs have a larger ruwe, a fainter second star, a larger difference
   between the releases (in formal errors) and a larger radial-velocity difference (76 and 23 fast
   pairs with one); the third differs most in the paper's, on 33 pairs. In the redder pairs the
   first and the third keep this sense in both samples; the magnitude (not in the paper's) and the
   radial-velocity difference (not in the test's; 59 and 20 fast pairs) do not. Distance, mass ratio
   and colour (BP-RP) are lower for the fast pairs in both samples. Most of the difference in
   separation goes with the bins; the latitudes differ in opposite directions, and the parallax
   difference is not alike in the two. These are in the record.
   The two terms of C, along over across the line, sky against reference: 1.13 and 1.11 up to 1; 1.08
   and 1.16 from 1 to 1.414; 1.20 and 1.38 from 1.414 to 1.5; 0.94 and 1.16 from 1.5 to 2; 1.48 and
   2.21 above 2. No ranges are printed. Above 1.414 the reference holds almost no orbit in the two
   closer bins, so its last three ratios come almost wholly from 6 to 20 kAU, the sky's from all three.

6. P5, descriptions without a reading; both samples as one, the three bins in order.
   - Delta of the higher star. In the close bin the level falls from 1.4303 [1.3144, 1.5617] in the
     highest band (-1.2 to -0.8) through every band to 0.9472 [0.8770, 1.0193] in the lowest (0.4 to
     1.2), within the ridge too (1.1954, 1.1399, 1.0422 from -0.4 to 0.4). In the wider bins the fall
     is not steady.
   - Lowest and highest part of the pairs by a property, in the three bins (ranges, many of which
     overlap, are in the record):
       |delta_1 - delta_2|, thirds      1.0694, 1.1669     1.1132, 1.2618     1.1770, 1.2848
       release difference, A, thirds    1.1075, 1.1273     1.1382, 1.1816     1.1567, 1.1012
       release difference, B, thirds    1.3293, 1.2387     1.2273, 1.3865     1.2469, 1.5571
       distance, thirds                 1.1428, 1.1570     1.1690, 1.1538     1.0963, 1.2447
       larger ruwe, quarters            1.1345, 1.1823     1.0788, 1.2811     1.1408, 1.2960
       G of the fainter star, thirds    1.0660, 1.2283     1.1713, 1.2006     1.1148, 1.2671
   - The two terms of C, along over across, close bin: class A 1.201 [1.154, 1.253], class B 0.993
     [0.917, 1.077], reference 1.139 for both. The classes depart from it in opposite directions.
   - Slope p of the counts, dN/ds ~ s^-p, all pairs: -0.18 (0.02), 1.58 (0.04), 1.91 (0.05); in the
     close bin -0.41 (0.02) in the test's sample and 0.24 (0.03) in the paper's.
   - The ridge as worded in the plan, with the white dwarfs at its blue end, close bin: A is 1.1198,
     B minus A +0.1716 (dealings -0.0432 to +0.0891), L minus A -0.0716 (-0.0268 to +0.0919). Both
     sentences of L1 would be the same, and A would lie further above the line of L2, which was
     drawn for the ridge as used. L3 and L4 were not printed for it.

7. What this comes to.
   (a) In the close bin the level of C differs between the classes of height. The two sentences of L1
       together speak for masses that err with the height, under the condition in item 2.
   (b) The pairs on the ridge still read above 1 (1.1095, 1.1483, 1.1238). The companions of the
       cases simulated do not account for the first; against f = 0.30 that rests on 0.0003 and is
       marginal.
   (c) On class A, both samples as one, Gamma is 1.0163 and 1.0063 and does not differ from the
       Newtonian value. A factor of 1.05 on the wide pairs' speeds would have read 1.0510 and 1.0479
       in the mean, above the sky's ranges, unless something offsets it. The first value joins two
       samples that do not agree, 0.9951 and 1.0622, the second 3.4 scatters above its skies.
   (d) The excess of all pairs at 6 to 20 kAU, 1.0240, is not resolved on class A, and the cut lowers
       Gamma by 0.0178. The excess is not read as stronger gravity, and its loss under the cut does
       not show that companions made it.
   (e) For both samples as one, the rise of C with separation is carried by the pairs between 1.414
       and 2 circular speeds, 192 where the reference gives about one. No over-representation of
       class B among them is resolved; the redder pairs alone lie just beyond the line.
   (f) The two samples differ in the close bin on class A too, and in Gamma of class A at 2 to 6 kAU.
   (g) No cause is concluded, and no verdict on a law of gravity is drawn.

8. Open: what the pairs above the bound are, and why the paper's close bin holds only 5; why the
   pairs on the ridge read above 1, and the level rises with height within the ridge; why the two
   samples differ; why the level goes with ruwe at 2 to 6 kAU and with the magnitude of the fainter
   star in the close bin; why the two terms of C depart in opposite directions in classes A and B
   in the close bin; companions together with masses that err, simulated in no case; 20 to 50 kAU,
   not read.

## Dated addition, 2026-12-23, 16:28 UTC: step W, can the masses do it; plan

Written and published before the look it describes. Descriptive; no archive query; no test; no
probability moves. Pairs, samples, bins, the reference, the statistic C, the heights and the
classes are those of steps Q and P.

Why. Step P left two samples that disagree: with both stars on the ridge the paper's pairs read
1.0622 [1.0296, 1.0954] at 2 to 6 kAU over their close bin where the test's sample reads 0.9951,
and both read 1.00 at 6 to 20 kAU. The question put here is whether the photometric masses do
this. A mass error common to the bins cancels in a ratio of bins. One that depends on the kind
of star does not cancel if the bins hold different kinds of stars, and the single samples were
read without matching. The record shows that the level follows the kind of star (by the G
magnitude of the fainter star 1.066, 1.147, 1.228 in the close bin, 1.171, 1.147, 1.201 at 2 to
6 kAU; by height 1.286, 1.110, 1.039), and the paper's pairs are the bright ones (median G of
the fainter star 13.9 against 16.0). To give 1.0622 on speeds, the mean factor on the masses
would have to be 12.8 per cent larger in the paper's bin at 2 to 6 kAU than in its close bin.

Definitions.
- For a pair i, q_i = lambda (u_par^2 - n_par) + mu (u_perp^2 - n_perp), in units of the
  photometric masses as before, pairs with u up to 2; c_i is the mean of the same quantity
  over the pair's own reference orbits. The level of a set of pairs is the sum of q over the
  sum of c, as in step P.
- Kinds of stars. A star's true mass is taken as g times its photometric mass, with g any
  function of the form g = a_k + b delta + e delta^2: a_k one constant for each fifth of the
  absolute magnitude M_G (the fifths of all stars of the clean close pairs of both samples),
  delta the height of step P held within -1.2 and 1.2 (0 for a star without one). A pair then
  has the factor G_i = sum over k of beta_k X_ik, with seven numbers X_ik that are photometry
  alone: the share of the pair's photometric mass in each fifth of M_G, and the mass-weighted
  delta and delta^2 of its two stars. The composition of a set of pairs is the c-weighted
  mean of each X_k. Under Newton the level of a set is beta times its composition.
- Balance. The close pairs of a sample are given weights w_i = exp(theta X_i) such that their
  composition (weights w_i c_i) equals that of the wide bin of the same sample; theta is the
  solution of that condition, unique when one exists. The balanced number is
      Gamma_bal = sqrt(level of the wide bin / level of the balanced close pairs).
  For any beta the two levels are then the same multiple of what gravity does, so every mass
  error of the form above cancels, in each sample apart, without being estimated. Printed
  with it: the effective number of close pairs, (sum w)^2 / sum w^2. If no weights exist (the
  wide bin's composition lies outside what the close pairs span), that is printed and the
  number is not formed. For both samples as one the share of the paper's pairs is an eighth
  number to balance.
- Ranges are 5th to 95th over 2,000 resamples of the pairs, the weights solved again in each.
- Class A (both stars within 0.4 mag of the ridge) is read first, because the disagreement
  was stated there; all pairs are printed beside it.

W0. From photometry alone, before any velocity: the composition of every bin, for each sample
    and for both, class A and all pairs; and the largest ratio of mean mass factors between a
    wide bin and the close bin of the same sample that any g can give when its values per fifth
    of M_G and per class of height (above, on, below the ridge: fifteen kinds) lie between 1.0
    and 1.3, and between 0.8 and 1.6, as a factor on speeds (its square root). The sky's levels
    by kind of star lie between 1.04 and 1.29. This is the most that masses erring by kind of
    star could do; it is printed with the gates, before the sky.
W1. The balanced numbers: Gamma_bal with its range beside Gamma, the change between the two
    with its range, and the effective number, at 2 to 6 and 6 to 20 kAU, for the paper's
    pairs, the test's sample and both, class A and all pairs. The difference between the two
    samples, Gamma_bal of the paper's pairs minus that of the test's sample, with its range.
W2. A wider balance, printed beside without a reading: the same with three more numbers
    balanced, the logarithm of the distance, the logarithm of the total photometric mass and
    the G magnitude of the brighter star. It removes, besides masses, whatever follows
    distance and apparent brightness in the close pairs.
W3. An effective correction fitted on the close pairs, printed beside without a reading: the
    seven coefficients beta by least squares of q_i - c_i G_i on the pairs at 0.2 to 2 kAU
    (each sample, and both), required to give positive factors, with ranges; the factor g by
    fifth of M_G at delta 0, -0.6 and +0.6; the level it predicts for each wide bin from its
    composition; Gamma_cal = Gamma x sqrt(predicted level of the close bin / predicted level
    of the wide bin), which is exact for such a fit; the same without the pairs above 1.414.
    It is called effective because the close pairs' level holds unseen companions and
    whatever else follows the kind of star, not masses alone.
W4. Descriptions: the level at 2 to 6 kAU and in the close bin, with ranges, in the parts of
    the paper's pairs, of the test's sample and of both by G of the brighter star (up to 13,
    above), G of the fainter star, M_G of the heavier star, mass ratio, total mass, distance,
    galactic latitude, colour, class of height, ruwe quartile inside the clean cut, the
    difference between the two releases, and whether both stars have a radial velocity. No
    dealings and no sentence: the properties go together, and the parts are many.
W5. The pairs above the bound with the effective correction: counts of pairs with u /
    sqrt(G_i) in (1.414, 2] and above 2, by bin and sample, beside the counts of step P.

Simulated skies, before the sky; they use the sky's photometry and no velocity of the sky. In
all of them the factor on a pair's orbital speed is applied before noise, the geometric terms
and the catalogue's cut, so pairs cross the cut and the trim as they would.
(a) Newtonian skies with the photometric masses true: the mean of Gamma_bal over skies within
    0.01 of 1 in each wide bin, for each sample and for both, class A and all pairs; within
    0.01 of 1.05 with the wide pairs' orbital speeds times 1.05; its scatter beside that of
    Gamma. A bin and sample that fails is not read.
(b) Newtonian skies in which the masses err with the kind of star: true mass = photometric
    mass x exp(-0.3 delta) x (1 + 0.08 (M_G - 6.5)), and the case with the second factor
    reversed. Printed: Gamma (what such an error alone produces in each sample) and Gamma_bal,
    which must lie within 0.01 of 1, and within 0.01 of 1.05 with the speeds times 1.05.
(c) The second case of step P's skies with companions that carry mass and light, with the
    mass error of (b) added: printed, no mark.
(d) The skies of (a) in which the paper's Gamma of class A at 2 to 6 kAU lies more than twice
    its scatter above its mean: the mean of Gamma_bal among them, printed. An excess that is
    chance should stay under the balance.
(e) The share of skies in which each sentence below is made, on (a) and (b), where "an excess
    remains", "a deficit", "the balance lowers it", "the balance raises it" and "the two
    samples differ" are wrong, and on the skies of (a) with the speeds of the paper's pairs at
    2 to 6 kAU alone times 1.05, where the first and the last are right. A sentence that is
    wrong in more than 0.05 of the skies of (a) or (b) is not read on the sky.
(f) Identity. On the sky the levels and Gamma of step P for all pairs and for class A are
    reproduced to the last printed digit before any new number is printed.

Readings fixed now, on class A; all pairs are quoted beside them.
R0. From W0, before the sky: if the largest factor on speeds that masses between 1.0 and 1.3
    by kind of star can give between the paper's close bin and its bin at 2 to 6 kAU is below
    1.02, "masses that err by the kind of star cannot give the paper's excess at 2 to 6 kAU,
    whatever their errors within that range"; if it reaches 1.0622, "they could"; between the
    two, "they could give part of it", with the number.
R1. The paper's pairs at 2 to 6 kAU: Gamma_bal against its mean and scatter on the skies of
    (a). Within twice the scatter: "with the kinds of stars balanced, the paper's value at 2
    to 6 kAU does not differ from the Newtonian value"; above: "an excess remains with the
    kinds of stars balanced"; below: "a deficit". The change Gamma_bal minus Gamma: if its
    whole range lies within 0.01 of zero, "the balance does not move it"; if its whole range
    lies below -0.01, "the balance lowers it"; above +0.01, "the balance raises it";
    otherwise "the change is not resolved".
R2. The two samples at 2 to 6 kAU: the difference of their Gamma_bal. If its range excludes
    zero, "the two samples differ with the kinds of stars balanced"; if its whole range lies
    within 0.02 of zero, "the two samples agree"; otherwise "not resolved".
R3. Both samples as one, each wide bin that passes (a): Gamma_bal against its skies by the
    rule of R1's first part.
- An excess that remains is not read as stronger gravity: the balance removes what follows
  the magnitude and height of the stars, and nothing else. A value that does not differ does
  not show that the masses were the cause unless the balance lowered it.
- No verdict on a law of gravity is drawn.

Weakness, stated now. The balance compares the wide pairs with close pairs of the same kinds
of stars; it removes a mass error of the stated form and no other, and a form with more terms
could differ. It takes the close and the wide pairs of a kind of star as alike in everything
but separation: a share of unseen companions that changes with separation is not removed, and
the clean cut on ruwe works better for bright and near stars. The weights lower the effective
number of close pairs, so the ranges widen. The catalogue's cut on relative proper motion is
in physical units and the trim at 2 is in photometric units; the skies of (b) carry both, the
sky may differ from them. The effective correction of W3 is ruled by the fast pairs, as any
least squares on squared speeds is. Step P found the two terms of C departing from the
reference in opposite directions in classes A and B, which one factor on the mass cannot
mend. If the excess of the paper's pairs is chance in one bin of one sample (3.4 scatters,
seen with no reading fixed for it), no balance will remove it and none should; (d) shows it.

## Dated addition, 2026-12-23, 16:36 UTC: step W, three parts added before the look

Written and published before the look of step W and before its program exists; nothing of the
thirty-fourth addition is changed.

A line of the record that the outcome of step Q did not quote. The readings of step Q were
fixed for both samples as one. Its record of simulated skies (data/dr4_wx_jeans_gates.txt)
also holds each sample apart: for the paper's pairs, Newtonian skies give Gamma 1.0028 and
0.9995 at 2 to 6 and 6 to 20 kAU, and the motion of unseen companions at the share matched bin
by bin to that sample (0.01, 0.10, 0.03 from the close bin outward, matched on its EDR3
motions; kicks of step K) adds
+0.0415 and +0.0099, so 1.0443 and 1.0094. The sky gave 1.0551 [1.0275, 1.0846] and 1.0103 for
those pairs, with a scatter per sky of 0.0142 and 0.0192 without companions. The share is
matched in each bin to the sky's own count of pairs above 1.7 circular speeds, so this is not
an explanation: it says that the fast pairs of that bin and the excess of its bulk are of one
piece if both are companions' motion, and it leaves open why the share would be ten times
larger at 2 to 6 kAU than in the close bin. A kick of a given size in km/s is a larger part of
the circular speed in a wider pair, and beyond some separation it puts the pair over the
catalogue's cut and out of the sample, so one share of such stars at every separation could
give few fast pairs in the close bin, many at 2 to 6 kAU and fewer again beyond. Whether it
does is a matter of the sizes of the kicks, which the parts added here look at.

W6. By trim, a description: Gamma and Gamma_bal with the pairs up to u = 1.0, 1.2, 1.414 and 2
    (sky and reference trimmed alike), for the paper's pairs, the test's sample and both, class
    A and all pairs, with ranges. A factor on all speeds, as a mass error or a law of gravity
    would give, stays under every trim; fast pairs added to a Newtonian bulk do not. On the
    Newtonian skies of (a) the mean of each must lie within 0.01 of 1, and within 0.01 of 1.05
    with the speeds times 1.05, or that trim is printed without its number.
W7. Counts of pairs with u in (2, 4], by bin and sample, beside the counts between 1.414 and 2.

Simulated skies added.
(g) The motion of unseen companions at the matched shares of step K (the skies of step Q's
    gates), read with the balance: the mean and scatter of Gamma_bal for each sample and for
    both, class A and all pairs, and under each trim of W6.
(h) One share at every separation: skies in which the same share of pairs (0.03, 0.05 and
    0.10) has a moving companion in every bin, with the kicks of step K (a dispersion drawn
    between 0.05 and 2 km/s) and with kicks drawn around 0.5 km/s (the log-normal law that
    the earlier program holds). Printed for each sample: the share of pairs above 1.414 by bin, Gamma and
    Gamma_bal. No mark: the question is whether one share gives few fast pairs in the paper's
    close bin and many at 2 to 6 kAU, as the sky has (5 of 3,550 and 19 of 1,672).

Reading added.
R1b. The paper's pairs at 2 to 6 kAU, class A: beside R1, Gamma_bal against the mean of the
     skies of (g), in units of the scatter of the skies of (a). Within twice: "nor does it
     differ from what the motion of unseen companions at that sample's matched share gives";
     above: "it lies above what that share gives"; below: "below". The sentence says what a
     matched share gives and names no cause, for the reason given above.

## Dated addition, 2026-12-23, 17:13 UTC: step W, the program and its gates; what masses can do

Committed with the program and before its one run on the sky. The program is
calcs/dr4_wx_weigh.py, SHA-256
c0e6f33400601d76a80411383c39e8abdac958af561df0d88f455f0aaf6d7e9c. Its records so far hold no
velocity of the sky: data/dr4_wx_weigh_selftest.txt (42 of 42 checks pass),
data/dr4_wx_weigh_gates.txt (800 skies per case, 200 for each case of (h)) and
data/dr4_wx_weigh_skytest.txt (the whole path of the sky run on one simulated sky; thirty
identity lines pass). No clause of the thirty-fourth and thirty-fifth additions was changed.
Where they left room: a star without a colour or off the ridge's colours has delta 0 and
counts as on the ridge; ties at an edge of the fifths go to the fainter fifth; for both
samples as one Gamma is the matched number of step P and Gamma_bal uses all pairs without
cells; the weights c of a trim are the reference's within that trim.

W0, from photometry and the reference orbits, without a velocity. Share of the photometric mass
in the fifths of M_G, bright to faint, in per cent, each pair weighted by its c, and the mean
delta (height above the ridge, mag), for class A (the test's sample is the one called the WB5
pairs in the additions before step P):

                              fifths of M_G, bright to faint      mean delta
  the test's,  0.2 to 2 kAU   17.9  24.7  24.5  20.7  12.3        -0.011
  the test's,  2 to 6 kAU     27.6  26.1  22.6  16.0   7.7        -0.014
  the test's,  6 to 20 kAU    27.9  26.5  22.0  16.5   7.1        -0.002
  the paper's, 0.2 to 2 kAU   34.7  30.5  18.9   9.2   6.8        +0.031
  the paper's, 2 to 6 kAU     38.0  31.0  19.5   7.4   4.1        +0.018
  the paper's, 6 to 20 kAU    37.2  33.3  18.6   7.9   3.0        +0.030

The paper's bins hold nearly the same kinds of stars. The largest factor on speeds between its
close bin and its bin at 2 to 6 kAU that errors of the masses constant within a kind of star
can give is, for true over photometric masses between 1.0 and 1.3, 1.0053 in class A (1.0080
for all pairs); for 0.8 to 1.6 it is 1.0127 (1.0210). For the test's sample, whose bins differ
more, it is 1.0146 and 1.0400 in class A. The paper's value is 1.0622. R0, by the rule fixed
beforehand (class A, 1.0 to 1.3, below 1.02): "masses that err by the kind of star cannot give
the paper's excess at 2 to 6 kAU, whatever their errors within that range". That is a statement
on masses between 1.0 and 1.3 times the photometric ones, by a factor constant within each of
the fifteen kinds (in class A only five occur, all its stars being on the ridge). It does not
speak of larger errors or of errors that vary inside a kind. The mass law of (b) below,
reversed, is both, and gives the paper's pairs 1.0133 in class A and 1.0241 for all pairs:
more than the bounds, and less than half of the excess.

Gates. At 2 to 6 and 6 to 20 kAU every mark of (a) and (b) is met, for each sample and for
both, class A and all pairs; at 20 to 50 kAU marks fail, as in steps Q and P, and the bin is
not read. Balancing weights existed in every sky of (a) to (c) and in every resample of them.
The effective number of close pairs is 2,458 of 2,569 for the paper's class A at 2 to 6 kAU and
3,818 of 4,272 for the test's. Class A, mean over skies (scatter per sky); "bal" is Gamma_bal,
"x 1.05" the same with the speeds of the wide pairs times 1.05, "Gamma" in the columns of (b)
the number without the balance, "rev." the case with the second factor reversed:

                     (a) bal          (a) x 1.05  (b) bal  (b) Gamma  (b) rev. bal  (b) rev. Gamma
  the test's, 2-6    0.9998 (0.0123)  1.0498      0.9993   0.9787     1.0007        1.0280
  the test's, 6-20   0.9978 (0.0146)  1.0471      0.9957   0.9723     1.0007        1.0273
  the paper's, 2-6   1.0038 (0.0171)  1.0540      1.0028   0.9952     1.0049        1.0168
  the paper's, 6-20  1.0002 (0.0228)  1.0495      0.9989   0.9887     1.0023        1.0138
  both, 2-6          1.0009 (0.0103)  1.0509      1.0001   0.9997     1.0020        1.0052
  both, 6-20         0.9984 (0.0122)  1.0477      0.9964   0.9957     1.0013        1.0012

Against the skies of (a), whose Gamma is 1.0000, 0.9980, 1.0036 and 1.0002 in the first four
rows, a mass error of the kind simulated moves Gamma of the test's sample by 0.02 to 0.03 and of
the paper's by 0.008 to 0.014; Gamma_bal moves by at most 0.003 in either. The balance costs
almost no precision (scatter 0.0171 against 0.0170 for the paper's class A at 2 to 6 kAU). (d):
in the 21 skies of 800 in which the paper's Gamma lay more than twice its scatter above its
mean, the mean of Gamma is 1.0416 and of Gamma_bal 1.0419: an excess that is chance stays under
the balance.

The share of skies in which each sentence is made, class A. "Bin alone" is (a) with the
speeds of the paper's pairs at 2 to 6 kAU alone times 1.05; (g) is the motion of unseen
companions at the matched shares:

  sentence                   (a)     (b)     (b) rev.   bin alone   (g)
  R1 an excess remains       0.022   0.020   0.028      0.802       0.657
  R1 a deficit               0.020   0.025   0.016      0           0
  R1 the balance lowers it   0       0       0.016      0           0
  R1 the balance raises it   0       0       0          0           0
  R1b above                  0       0       0          0.066       0.039
  R2 the samples differ      0.086   0.086   0.091      0.796       0.305
  R3 an excess, 2-6          0.020   0.014   0.028      0.289       0.644
  R3 an excess, 6-20         0.028   0.020   0.043      0.028       0.371
  R3 a deficit, 2-6          0.026   0.029   0.020      0           0
  R3 a deficit, 6-20         0.024   0.036   0.009      0.024       0.001

With the speeds of all wide pairs times 1.05, R3 says "an excess" in 0.995 and 0.969 of skies.
By (e) every sentence but "the two samples differ" is read: the others are made in at most
0.043 of the skies of (a) and (b). (c), companions with mass and light and the mass errors of
(b) together: Gamma_bal lies between 0.9949 and 1.0056 at 2 to 6 and 6 to 20 kAU; there R3 says
"an excess" at 6 to 20 kAU in 0.080 of the skies with the second factor reversed.

What the readings can tell, restated before the look. The rules stand; these go with them.
- R2. "The two samples differ" is made in 0.086 to 0.091 of skies in which they do not: a 5th
  to 95th range that excludes zero is wrong in a tenth of cases, which the rule as written
  overlooked. By (e) the sentence is not read on the sky. "The two samples agree" is made in
  no sky of (a) to (c) or (g): the range has a half width of 0.035 against the tolerance of
  0.02. In practice R2 can say "not resolved" or nothing. The program prints the difference
  with its 5th to 95th and its 2.5th to 97.5th range and its distance from zero in scatters
  of (a), without a sentence (the wider range is wrong in 0.029 to 0.034 of skies and finds
  the bin alone in 0.705).
- R1, the change. "The balance lowers it" and "raises it" are almost never made, even on the
  skies of (b), where the masses do err (0.000 and 0.016); "the change is not resolved" is
  said in 0.92 to 0.98 of those skies and "does not move it" in 0.993 of the skies of (a).
  "Not resolved" is what a mass error of the size of (b) looks like; R0 is what speaks to the
  masses.
- R1 and R3, the excess: a factor of 1.05 on the paper's bin alone is found by R1 in 0.802 of
  skies, but the companions of (g), under Newton, give "an excess" in 0.657 (R1) and in 0.644
  and 0.371 (R3). The sentence does not tell one from the other.
- R1b cannot tell the companions of (g) from a factor on the speeds: the mean of (g) is 1.0463
  for the paper's class A at 2 to 6 kAU and a true factor of 1.05 reads 1.0540; "above" is said
  in 0.066 of skies with the factor. On Newtonian skies "below" is said in 0.681.

W6, a correction of the thirty-fifth addition. It said that a factor on all speeds stays under
every trim. It does not under a low one: the speeds of the wide pairs times 1.05 read 1.0297
with the pairs up to u = 1, 1.0443 up to 1.2, 1.0538 up to 1.414 and 1.0540 up to 2 (the
paper's class A, 2 to 6 kAU). The trim at 1.0 fails its mark everywhere and is not read; the
trim at 1.2 is read only where it passes (2 to 6 kAU, and the paper's class A at 6 to 20 kAU).
The clearest comparison is 1.414 against 2, between which a factor hardly changes: it gives
1.0538 and 1.0540, the companions of (g) 1.0236 and 1.0463.

(g) and (h). With the motion of unseen companions at the matched shares, Gamma_bal is 1.0463
(0.0198) and 1.0117 (0.0239) for the paper's class A at 2 to 6 and 6 to 20 kAU, 1.0182 (0.0133)
and 1.0212 (0.0168) for the test's, 1.0259 (0.0111) and 1.0184 (0.0135) for both. One share at
every separation does not do what the thirty-fifth addition thought it might. Mean number of
the paper's pairs with u in (1.414, 2] per sky, and Gamma_bal of all its pairs:

  kicks, share            0.2 to 2   2 to 6   6 to 20   Gamma_bal 2-6   6-20
  step K, 0.03             6.5        3.7      2.2      1.0051          1.0003
  step K, 0.05            10.9        6.2      3.5      1.0068          1.0028
  step K, 0.10            21.9       12.8      6.8      1.0111          1.0079
  log-normal, 0.03         7.6        4.8      2.9      1.0057          1.0020
  log-normal, 0.05        12.4        7.8      4.5      1.0082          1.0045
  log-normal, 0.10        24.8       15.7      8.8      1.0139          1.0118
  matched shares, (g)      2.1       12.8      2.4      1.0445          1.0093

The sky has 5 and 19 in the two closer bins, of 3,550 and 1,672 pairs. One share at every
separation, with either law of kicks, gives more fast pairs in the close bin than at 2 to 6
kAU, not fewer; as a part of the pairs of a bin they are 1.2 to 1.3 times as frequent at 2 to 6
kAU, where the sky has 8 times. At 2 to 6 kAU Gamma_bal rises by at most a third of the shift of
(g). None of these 1,200 skies has at most 5 in the close bin and at least 19 at 2 to 6 kAU; of
the skies of (g), 0.074 have (a count the plan did not ask for). Other laws of kicks were not
tried.

Weakness, added. The scatter behind R1 and R3 is that of skies without companions, smaller than
that of (g) (for R1 0.0171 against 0.0198). The kicks of (g) and (h) are dealt without regard to
the kind of star. R1 and R3 judge by the scatter of the skies of (a), not by the printed range
of the sky, so the two can seem to disagree. For both samples as one the change Gamma_bal minus
Gamma holds the change of anchor as well. The catalogue's cut lies at 2.215 / sqrt(total mass)
plus twice the error, below u = 2 for pairs above about 1.23 solar masses, so the counts of W7
between 2 and 4 are in part the cut and are to be set beside the reference's, not compared
between the samples; W7 prints counts at 20 to 50 kAU as well, which are not a reading. The
levels of W4 for both samples are not matched in mass and distance. Not exercised before the
run: the reading of the measured velocities, the marker file of a real run, and the lines that
print a balance without weights.

## Dated addition, 2026-12-23, 17:23 UTC: outcome of step W (can the masses do it)

One run, 2026-12-23 17:14:02 to 17:14:53 UTC, record data/dr4_wx_weigh_sky.txt, program as
committed (calcs/dr4_wx_weigh.py, SHA-256
c0e6f33400601d76a80411383c39e8abdac958af561df0d88f455f0aaf6d7e9c). The thirty identity lines,
levels and Gamma of step P for each sample and for both as one, pass before any new number.
Descriptive; no test; no probability moves.

Gamma is the wide-over-close ratio of the statistic C as a factor on speeds, 1 under Newton.
Gamma_bal is the same ratio with the close pairs of the same sample weighted to hold the same
kinds of stars as the wide bin, the kinds being the fifth of absolute magnitude and the height
above the main sequence; a mass error that follows these two, in the form of the plan, cancels in
it. u is the projected relative speed over the circular speed of the photometric masses; pairs
with u up to 2 are used unless a trim is named. Class A holds the pairs with both stars on the
main sequence. "The paper's" are the pairs of this program's paper on EDR3 wide binaries; the
test's sample is the one the record calls WB5. The close pairs, or close bin, are those at 0.2
to 2 kAU; the ridge is the running median of the main sequence. Ranges are 5th to 95th over
2,000 resamples. "Skies" are the simulated ones, mean (scatter per sky); a distance is the sky's
value minus that mean, in scatters. (a) is Newton with true masses; (g) adds the motion of unseen
companions at the share matched to each sample's own fast pairs, bin by bin. Definitions and
readings are those of the thirty-fourth and thirty-fifth additions; the thirty-sixth says what
they can tell. A correction of the thirty-sixth: it glossed delta as the height above the ridge;
delta is M_G minus the ridge, so a star above the ridge has a negative delta.

1. R0, from photometry alone, as in the thirty-sixth addition: "masses that err by the kind of
   star cannot give the paper's excess at 2 to 6 kAU, whatever their errors within that range".
   The range is 1.0 to 1.3 times the photometric masses; the largest factor on speeds is 1.0053
   (all pairs 1.0080), against a value of 1.0622. For 0.8 to 1.6 it is 1.0127 (1.0211).

2. W1, the balanced numbers. "Close pairs" is the effective number after weighting, of the number
   there.
                    Gamma    Gamma_bal                 change                      close pairs
     class A, 2 to 6 kAU
       the paper's  1.0622   1.0628 [1.0300, 1.0960]   +0.0006 [-0.0037, +0.0048]  2458 of 2569
       the test's   0.9951   0.9980 [0.9761, 1.0211]   +0.0030 [-0.0016, +0.0077]  3818 of 4272
       both         1.0163   1.0163 [0.9973, 1.0362]   -0.0000 [-0.0034, +0.0030]  6100 of 6841
     class A, 6 to 20 kAU
       the paper's  0.9995   1.0015 [0.9601, 1.0444]   +0.0020 [-0.0030, +0.0071]  2397 of 2569
       the test's   1.0034   1.0081 [0.9790, 1.0378]   +0.0047 [-0.0003, +0.0098]  3770 of 4272
       both         1.0063   1.0071 [0.9831, 1.0315]   +0.0009 [-0.0026, +0.0042]  6044 of 6841
     all pairs, 2 to 6 kAU
       the paper's  1.0551   1.0575 [1.0290, 1.0871]   +0.0024 [-0.0015, +0.0063]  3382 of 3550
       the test's   0.9918   0.9932 [0.9756, 1.0106]   +0.0015 [-0.0024, +0.0055]  6760 of 7741
       both         1.0125   1.0086 [0.9934, 1.0235]   -0.0039 [-0.0065, -0.0013]  9948 of 11291
     all pairs, 6 to 20 kAU
       the paper's  1.0103   1.0163 [0.9807, 1.0534]   +0.0059 [+0.0009, +0.0108]  3305 of 3550
       the test's   1.0194   1.0222 [0.9996, 1.0447]   +0.0028 [-0.0015, +0.0072]  6765 of 7741
       both         1.0240   1.0211 [1.0017, 1.0403]   -0.0030 [-0.0059, +0.0002]  9886 of 11291
   In no single sample does the balance lower the number. For both samples as one the change also
   holds a change of anchor (thirty-sixth addition).

3. The readings, on class A.
   R1, the paper's pairs at 2 to 6 kAU. Skies of (a) 1.0038 (0.0171), distance +3.45: "an excess
     remains with the kinds of stars balanced". The whole range of the change lies within 0.01 of
     zero: "the balance does not move it". All pairs: distance +3.86.
   R1b. Skies of (g) 1.0463 (0.0198); distance from that mean +0.97, in scatters of (a): "nor does
     it differ from what the motion of unseen companions at that sample's matched share gives".
     A factor of 1.05 on the wide pairs' speeds gives 1.0540 in the mean, and the reading does not
     tell the two apart.
   R2, the paper's minus the test's at 2 to 6 kAU: +0.0647 [+0.0259, +0.1041]. By the gates the
     sentence "the two samples differ" is not read: it is made in 0.086 to 0.091 of Newtonian skies.
     Beside it, without a sentence: 2.5th to 97.5th percentile [+0.0176, +0.1127]; skies +0.0040
     (0.0204), distance +2.99; all pairs +0.0643 [+0.0306, +0.0972].
   R3, both samples as one. At 2 to 6 kAU skies 1.0009 (0.0103), distance +1.49; at 6 to 20 kAU
     0.9984 (0.0122), distance +0.71. In both bins: "with the kinds of stars balanced, the value
     does not differ from the Newtonian value". All pairs: distances +0.92 and +2.15, the second
     beyond the two scatters of the rule, which is read on class A only; there (g) gives 1.0201,
     the sky 1.0211. The first value of class A joins two samples that lie 0.0647 apart.

4. W2, with distance, total mass and the G magnitude of the brighter star balanced as well; no
   reading. Class A, at 2 to 6 and 6 to 20 kAU:
       the paper's  1.0570 [1.0236, 1.0902]   0.9964 [0.9524, 1.0396]
       the test's   0.9944 [0.9723, 1.0180]   1.0033 [0.9744, 1.0325]
       both         1.0116 [0.9922, 1.0316]   1.0016 [0.9776, 1.0259]
   Every number, those of all pairs included, is lower than Gamma_bal, by 0.0007 to 0.0058. The
   largest step is that of the paper's class A at 2 to 6 kAU, which stays 3.02 scatters above its
   skies, 1.0042 (0.0175).

5. W6, by trim, sky and reference trimmed alike; a description, no reading was fixed. Gamma_bal;
   "x 1.05" is a factor of 1.05 on the wide pairs' speeds, on skies. Distances here are computed
   from the printed digits (+1.50 where the record prints +1.49). The trim at 1.0 failed its gate
   everywhere, that at 1.2 in most cases at 6 to 20 kAU.
                            sky                       (a), distance            x 1.05   (g)
     class A, 2 to 6 kAU
       the paper's, 1.2     1.0373 [1.0094, 1.0672]   1.0039 (0.0172)  +1.94   1.0443   1.0145
                    1.414   1.0369 [1.0073, 1.0671]   1.0038 (0.0171)  +1.94   1.0538   1.0236
                    2       1.0628 [1.0300, 1.0960]   1.0038 (0.0171)  +3.45   1.0540   1.0463
       the test's,  1.2     0.9751 [0.9559, 0.9945]   1.0002 (0.0121)  -2.07   1.0404   1.0039
                    1.414   0.9790 [0.9597, 0.9994]   0.9999 (0.0123)  -1.70   1.0496   1.0072
                    2       0.9980 [0.9761, 1.0211]   0.9999 (0.0123)  -0.15   1.0498   1.0182
       both,        1.2     0.9936 [0.9777, 1.0104]   1.0012 (0.0101)  -0.75   1.0414   1.0068
                    1.414   0.9958 [0.9788, 1.0137]   1.0009 (0.0103)  -0.50   1.0507   1.0117
                    2       1.0163 [0.9973, 1.0362]   1.0009 (0.0103)  +1.50   1.0509   1.0259
     class A, 6 to 20 kAU
       the paper's, 1.2     0.9621 [0.9265, 0.9986]   1.0004 (0.0226)  -1.69   1.0405   1.0030
                    1.414   0.9763 [0.9373, 1.0162]   1.0001 (0.0227)  -1.05   1.0492   1.0053
                    2       1.0015 [0.9601, 1.0444]   1.0002 (0.0228)  +0.06   1.0495   1.0117
       the test's,  1.414   0.9697 [0.9441, 0.9951]   0.9974 (0.0146)  -1.90   1.0463   1.0056
                    2       1.0081 [0.9790, 1.0378]   0.9978 (0.0146)  +0.71   1.0471   1.0212
       both,        1.414   0.9725 [0.9506, 0.9938]   0.9981 (0.0122)  -2.10   1.0471   1.0054
                    2       1.0071 [0.9831, 1.0315]   0.9984 (0.0122)  +0.71   1.0477   1.0184
     all pairs, up to 1.414
       the paper's, 2-6     1.0263 [1.0009, 1.0520]   1.0024 (0.0143)  +1.67   1.0523   1.0222
       the test's,  2-6     0.9721 [0.9571, 0.9878]   1.0009 (0.0091)  -3.16   1.0506   1.0084
       both,        2-6     0.9854 [0.9720, 0.9988]   1.0013 (0.0079)  -2.01   1.0510   1.0119
       the paper's, 6-20    0.9965 [0.9625, 1.0293]   0.9993 (0.0190)  -0.15   1.0480   1.0034
       the test's,  6-20    0.9874 [0.9683, 1.0066]   0.9998 (0.0110)  -1.13   1.0486   1.0083
       both,        6-20    0.9897 [0.9726, 1.0066]   0.9997 (0.0097)  -1.03   1.0485   1.0071
   All pairs up to 1.2 at 2 to 6 kAU read 1.0231, 0.9753 and 0.9873 in the same order.
   The paper's class A at 2 to 6 kAU. From the trim at 1.414 to that at 2 the sky rises by 0.0259,
   the skies of (g) by 0.0227 and a factor by 0.0002: the rise is nearer to that of the companions.
   The level up to 1.414, 1.0369, lies between the companions (1.0236) and the factor (1.0538),
   and up to 2 the sky lies above both. The rise comes with 10 pairs of 1,195 in the wide bin and
   one of 2,569 in the close bin. No scatter was printed for a rise, so its weight is not known.
   The other samples. In class A at 2 to 6 kAU the test's sample rises by 0.0190 and both by 0.0205
   (companions 0.0110 and 0.0142, a factor 0.0002 each). At 6 to 20 kAU the rises are 0.0252 for
   the paper's, 0.0384 for the test's and 0.0346 for both, two to four times those of (g).
   With the pairs above 1.414 set aside, the test's sample and both as one read below 1 in both
   bins, and at 2 to 6 kAU the two samples stand on opposite sides of 1 (1.0369 and 0.9790 in
   class A, 1.0263 and 0.9721 for all pairs). At 6 to 20 kAU the paper's read below 1 too. The
   lowest is the test's sample, all pairs, 2 to 6 kAU: 3.16 scatters of (a) below Newton, 3.99 below
   the companions of (g), and further below a factor of 1.05 (1.0506). Both samples as one lie 2.01
   below Newton for all pairs at 2 to 6 kAU and 2.10 for class A at 6 to 20 kAU. These are several
   looks at the same pairs, this one picked out after the look, and how often Newtonian skies give one
   as far was not counted. The trims were tried only on skies whose photometric masses are true; on
   the sky the levels lie above 1.

6. W3, a correction fitted on the close pairs; no reading. The factor g on the masses for a star on
   the ridge, by fifth of absolute magnitude, bright to faint (ranges in the record):
       the paper's  0.9923   1.0422   1.1153   1.0356   1.3240
       the test's   1.1098   1.0805   1.1732   1.1860   1.3517
       both         1.0527   1.0624   1.1568   1.1626   1.3496
   The faintest fifth needs the largest factor in each; without the pairs above 1.414 it falls to
   1.2810, 1.2437 and 1.2555 (same order). It is an effective factor: it holds
   companions and whatever else follows the kind of star. The number it gives, Gamma_cal, agrees
   with Gamma_bal within 0.0040 in every case; for the paper's class A at 2 to 6 kAU it is 1.0652
   [1.0326, 1.0981], and 1.0647 with the fit made without the pairs above 1.414.

7. W5 and W7, counts of all pairs with u between 1.414 and 2, then above 2: with the photometric
   masses, with the correction of item 6, and the number the reference gives:
                                  photometric   corrected   reference
       the paper's, 0.2 to 2 kAU    5,  0         2,  0      0.00, 0.00
                    2 to 6         19,  1        16,  1      0.02, 0.00
                    6 to 20         7,  1         6,  0      0.46, 0.18
       the test's,  0.2 to 2 kAU   54,  8        41,  5      0.00, 0.00
                    2 to 6         62,  7        46,  3      0.05, 0.00
                    6 to 20        45,  8        37,  1      0.49, 0.12
   With the correction the pairs between 1.414 and 2 go from 192 to 148 in all, in the paper's close
   bin from 5 to 2. The counts above 2 are in part set by the catalogue's cut and are not to be
   compared between the samples (thirty-sixth addition).
   Between 2 and 4 the counts are those above 2, except 7 for the test's at 6 to 20 kAU. In class A
   the paper's three bins hold 1, 10 and 5 pairs between 1.414 and 2, and 0, 1 and 1 from 2 to 4.
   At 20 to 50 kAU, a bin not read, all pairs between 1.414 and 2 are 5 in the paper's and 10 in
   the test's, against 1.17 and 3.78.

8. W4, the level (in squares of the speed) in the close bin and at 2 to 6 kAU, by parts of twelve
   properties; a description. For the paper's pairs the level at 2 to 6 kAU is the higher in all 34
   parts where both are printed (two parts have too few pairs), and in 11 its range lies wholly
   above that of the close bin. The largest differences, the paper's first, then the same part of
   the test's:
     radial velocity not for both    1.160 [1.068, 1.252], 1.427 [1.183, 1.690]   1.229, 1.187
     M_G of the heavier, 5.49-7.89   1.064 [1.016, 1.112], 1.294 [1.181, 1.412]   1.138, 1.151
     larger ruwe, third quarter      1.082 [1.025, 1.140], 1.306 [1.182, 1.444]   1.188, 1.203
     distance above 182 pc           1.059 [0.940, 1.180], 1.273 [1.118, 1.443]   1.163, 1.147
     release difference above 2.3    1.070 [1.024, 1.116], 1.250 [1.158, 1.349]   1.202, 1.195
   The first and the fourth rest on 155 pairs each at 2 to 6 kAU. The test's sample does not show
   the same: of its 36 parts 12 are higher at 2 to 6 kAU, 23 lower and one equal. In the close bin
   the test's sample has the higher level in all 36 parts, by 0.055 to 0.176. With the brighter star
   up to G = 13 in both (not matched inside that cut) it reads 1.157 [1.122, 1.193] in the test's and
   1.042 [1.009, 1.077] in the paper's; at 2 to 6 kAU it is 1.142 [1.100, 1.185] and 1.183
   [1.124, 1.244], ranges that overlap. The parts are many, and those of different properties hold
   the same pairs, so they are not separate pieces of evidence.

9. What this comes to.
   (a) Can the masses do it: not masses that err by the kind of star, as defined here. The paper's
       two bins hold nearly the same kinds of stars (thirty-sixth addition), so such errors,
       within the ranges of item 1, give at most its factors, and with the kinds balanced its value
       at 2 to 6 kAU stays at 1.0628 (items 2 and 3). A mass error that depends on something else,
       or on separation, is not tested by this.
   (b) An excess remains there, 3.45 scatters above its Newtonian skies. It is not read as stronger
       gravity. It does not differ from what companions' motion at the matched share gives, but
       that share was matched to the fast pairs of the same bin, so this is not an explanation.
   (c) Of the 0.059 above its skies, 0.026 comes with the few pairs from 1.414 to 2 (item 5). Without
       them it is 1.0369, 1.94 scatters above its skies.
   (d) Both samples as one do not differ from the Newtonian value on class A. Their values at 2 to
       6 kAU join two that lie 0.0647 apart, and the balance does not bring them together.
   (e) With the pairs above 1.414 set aside, the two samples stand on opposite sides of 1 at 2 to 6
       kAU, and the test's sample reads below its Newtonian skies, by 1.70 scatters on class A and
       3.16 for all pairs. No reading was fixed for this, its chance among the several looks was not
       counted, and the trims were not tried on skies with masses that err.
   (f) The paper's close bin stands lower than the test's, and its bin at 2 to 6 kAU higher than its
       own close bin, in every part that can be compared (item 8).
   (g) No cause is concluded, and no verdict on a law of gravity is drawn.

10. Open: why the paper's level rises from its close bin to 2 to 6 kAU in every part, and on class A
    is back at 6 to 20 kAU; why the matched share of companions would be 0.10 at 2 to 6 kAU and 0.01
    in its close bin; why the two samples differ in the close bin, bright pairs too; why the test's
    sample reads below 1 with the fast pairs set aside, and what the trims give on skies with masses
    that err, which were not simulated; what the pairs above 1.414 are; whether the paper's value at
    2 to 6 kAU is chance in one bin of one sample; 20 to 50 kAU, not read.

## Dated addition, 2026-12-23, 20:45 UTC: step C, the close pairs of the two samples; plan

Written and published before the look it describes. Descriptive; no archive query; no test; no
probability moves. Pairs, samples, bins, the reference, the statistic C, the heights, the
classes, the seven numbers of the kinds of stars and the balance are those of steps Q, P and W.

Why. Step W left the two samples on opposite sides of 1 at 2 to 6 kAU and found that they
differ in their close bins. With both stars on the ridge the level (dynamical over photometric
mass for a^-1.6) is 1.047, 1.182 and 1.046 for the paper's pairs at 0.2 to 2, 2 to 6 and 6 to 20
kAU, and 1.147, 1.136 and 1.155 for the test's sample. In the close bin the test's level is the
higher in every part of twelve properties taken one at a time. The question put here: what
separates the close pairs of the two samples, and does it bear on the paper's excess at 2 to 6
kAU?

How the two lists were cut, from the programs that made them. Both take the same cuts on the
EDR3 catalogue (chance-alignment ratio below 0.01, parallax over error above 20, parallaxes of
the two stars agreeing within 3 errors, 2.6 < M_G < 14.2, 200 to 50,000 AU) but for three. The
paper's pairs have both parallaxes above 5 mas and sigma_E < 0.03 km/s, with
    sigma_E = 4.74047 / parallax x sqrt(sum of the four EDR3 proper-motion errors squared).
The test's sample has parallaxes above 4 mas and the same statistic below 0.03 km/s on EDR3
errors scaled to the size forecast for DR4 (factors 0.24 to 0.36 by magnitude), and it leaves
out the paper's pairs. A pair of the test's sample with both stars above 5 mas is therefore
there because its sigma_E is 0.03 km/s or more (27,007 of the 38,772 listed); the other 11,765
have a star between 4 and 5 mas. The clean half is cut at the median of the larger DR4 ruwe of
each sample apart: 1.0540 for the paper's pairs and 1.0716 for the test's sample.

The thought to be tried. A star's formal error in EDR3 is large because the star is faint,
because it was scanned less often, or because its images did not fit the motion of a single
star (the errors grow with the excess noise of the fit). The third sorts stars by unseen
companions. A cut on sigma_E would then take out of the paper's list pairs whose stars are
moved by a companion and send them to the other sample. In a close pair (circular speed about
1 km/s) only a strongly moved star changes the speeds; at 2 to 6 kAU (0.4 km/s) a weakly moved
one does, and the cut may leave it in. Against the thought: the same motion is a larger part
of the circular speed in a wider pair, so pairs sent away should raise the other sample's
level more at 2 to 6 kAU than in the close bin, unless they leave it there through the
catalogue's cut on relative motion or the trim at u = 2; a star's motion can be changed by a
companion with little excess noise, and the reverse; a companion too tight to move the
photocentre adds mass and leaves the errors alone; and in both samples the level of the close
bin follows neither the DR4 ruwe inside the clean half nor the change of motion between the
releases (step W, W4). The other readings in play: the composition of the samples (the test's
stars are fainter and lighter, and the level follows the kind of star), the different clean
cuts, and chance.

Definitions.
- sigma_E as above, from the EDR3 errors, for every pair of both samples. The baseline error
  sigma_B: the same with each of a star's two EDR3 proper-motion errors replaced by the median
  of that error among the stars of both lists of the same G (running median, 40 parts of equal
  number). e = sigma_E / sigma_B, the excess of error. The lists were themselves cut on these
  errors, so sigma_B is the baseline of the selected lists, not of all stars. Read beside e,
  from the catalogue file on disk: the larger EDR3 ruwe of the pair, the larger EDR3
  excess-noise significance, the larger ipd_frac_multi_peak, the smaller number of visibility
  periods.
- Shared range: both parallaxes above 5 mas. The low side: sigma_E < 0.03 km/s (the paper's
  pairs); the high side: sigma_E >= 0.03 (the test's pairs of the shared range). Classes of the
  test's pairs, for description: far (a star between 4 and 5 mas); baseline above the cut
  (shared range, sigma_B >= 0.03); baseline below the cut (shared range, sigma_B < 0.03 <=
  sigma_E, so e above 1).
- The common clean cut: larger DR4 ruwe up to 1.0540 on both sides. It is used wherever the
  two samples are compared; each sample's own cut is printed beside.
- Bands. The overlap interval of sigma_B runs from the 5th percentile of the high side to the
  95th percentile of the low side (close pairs, common clean cut). Eight bands of sigma_B with
  equal numbers of the close pairs inside it; pairs outside the interval are left out, and the
  share of each side that stays is printed. Bands and edges are fixed from the whole set and
  are not drawn again in the resamples.
- Across the cut. In a bin, the pairs of the high side get weights exp(theta Z) such that
  their composition equals that of the low side: Z holds the seven numbers of step W and the
  band (so both sides have the same distribution over the bands). Then
      kappa = level of the weighted high side / level of the low side,
  the factor by which the pairs with the larger EDR3 errors stand above those with the
  smaller, at equal baseline error and kinds of stars. D = ln kappa at 2 to 6 kAU minus ln
  kappa in the close bin. Ranges: 5th to 95th over 2,000 resamples of the pairs of both sides
  and both bins together, the weights solved again; failed solves are counted. Not formed if
  the effective number of a side is below 300, or if more than 0.05 of the solves fail.
- Between the samples, for description: rho = level of a set S of the test's pairs weighted to
  the composition (seven numbers) of the paper's pairs of the same bin, over the level of the
  paper's pairs; a wider rho with ln distance, ln total photometric mass, G of the fainter
  star, ln projected separation and the larger DR4 ruwe added. Printed with every weighted
  number: the effective number, the largest share of the weight held by one pair, and the
  difference of the weighted means of distance, of both magnitudes, of angular separation and
  of ruwe from the target in units of the target's spread.

C0. Before any velocity, printed with the gates: by sample, class and bin, for class A and for
    all pairs, the counts; the medians of sigma_E, sigma_B, e, the EDR3 columns read beside,
    the larger DR4 ruwe, G of the fainter star and the distance; the number of far pairs with
    sigma_E below 0.03 km/s; the counts of the classes with sigma_B from 20 and from 80 parts
    and with the median taken by G and number of visibility periods; the bands with the counts
    of both sides; the effective numbers and the other diagnostics of every weighted number.
C1. Across the cut at equal baseline error: kappa at 0.2 to 2, 2 to 6 and 6 to 20 kAU, and D,
    with ranges. Beside: the same with each sample's own clean cut; with the pairs above u =
    1.414 set aside on both sides; the two terms of C apart (along and across the line joining
    the stars); the share of pairs with u in (1.414, 2] on each side.
C2. Between the samples at equal kinds of stars: rho and the wider rho by bin for the test's
    sample (common clean cut) and for its three classes apart. The far class cannot be made
    alike in distance; its numbers are description only.
C3. The dose inside each sample, in the close bin and at 2 to 6 kAU: the level in thirds of e
    (edges from the clean close pairs of that sample), each third weighted to the composition
    of the sample's whole bin; the contrast of the upper against the lower third with its
    range; the share of pairs with u in (1.414, 2] in each third. The same in thirds of the
    larger EDR3 ruwe and of the larger excess-noise significance.

Simulated skies, before the sky; they use the sky's photometry and astrometric errors and no
velocity of the sky. They hold the pairs that passed the cuts and draw no selection again; in
(a) to (c) nothing links a star's errors to its motion.
(a) Newtonian skies with the photometric masses true. The mean over skies of every kappa and
    rho within 0.01 of 1, of D and of every contrast of C3 within 0.01 of 0. The scatter over
    skies of each number is its unit below, and each number is read against its mean on these
    skies. The share of skies in which the range of a number holds its value on the skies'
    mean is printed. What fails a mark is not read.
(b) The masses err with the kind of star (the two cases of step W): every kappa and every rho
    of seven numbers within 0.01 of 1.
(c) Power, for each reading apart. The skies of (a) with the orbital speeds times sqrt(1.10)
    for the close pairs of the high side (R1; R2 by D); for the upper third of e in the test's
    close bin (R3); for the paper's pairs at 2 to 6 kAU (R4). Printed: the mean of the number
    and the share of skies in which the sentence names it.
(g) The motion of unseen companions at the matched shares of step K, as in step W: every
    number of C1 to C3, printed without a mark.
(p) A purge, printed without a mark. One share f of the pairs at every separation has a star
    moved by a companion (f = 0.05 and 0.10; kicks of step K). A draw whose kick exceeds x
    mas/yr on the sky (x = 0.3 and 1.0) is taken out of the low side with probability 1, and
    in a second case 0.5, and such draws are added to the high side in the proportion of the
    two counts. Printed for each setting: the levels by bin and side, kappa in the three bins
    and D, Gamma_bal of each sample and of both, the shares of pairs with u in (1.414, 2], and
    the share of the moved pairs lost to the catalogue's cut and to the trim, by bin. A purge
    answers the question only if one setting gives the sky's kappa in all three bins, the
    shares of fast pairs and both samples' Gamma_bal together; a share and a threshold chosen
    to resemble the sky in one of them explain nothing.
(e) The share of skies of (a) and of (b) in which each sentence below is made, and in which
    any of the sentences that name a direction is made. A sentence wrong in more than 0.05 of
    the skies of (a) or of (b) is not read on the sky.
(f) Identity. On the sky the levels and Gamma_bal of step W are reproduced to the last printed
    digit before any new number is printed.

Readings fixed now, on class A with the common clean cut; all pairs are quoted beside them.
R1. The close bin across the cut. kappa against its mean and scatter on (a). Beyond twice the
    scatter and with a range that excludes that mean: "at equal baseline error and kinds of
    stars, the close pairs with the larger EDR3 errors stand higher" (or "lower"); otherwise
    "no difference of the close pairs across the cut is resolved".
R2. The two bins. D by the same rule: "the cut separates the close pairs more than the pairs
    at 2 to 6 kAU" (D below zero), "less" (above), or "no difference between the two bins is
    resolved".
R3. The dose in the close bin of the test's sample. The contrast in e by the same rule:
    "between the lowest and the highest third of the excess of EDR3 error the level of the
    close pairs rises" (or "falls"); otherwise "no difference between the thirds is resolved".
    It is a contrast of two thirds, not a trend.
R4. The paper's pairs at 2 to 6 kAU against like pairs of the test's sample. 1 / rho there by
    the same rule: "at equal kinds of stars the paper's pairs at 2 to 6 kAU stand above the
    test's", "below", or "no difference is resolved". The same for the close bin.
- A difference across the cut does not show companions by itself: e also follows crowding and
  the scanning. No cause is concluded from one sentence; no verdict on a law of gravity is
  drawn. The question was chosen after step W showed the close bins to differ, so R4 in the
  close bin repeats what was seen; R1 to R3 were not seen.

Weakness, stated now. sigma_B uses the magnitude alone and comes from stars that were cut on
their errors, so e carries the scanning and the selection with the excess noise; C0 shows how
far the classes depend on it. Weights make compositions equal in their means, not in every
respect; the two samples overlap little in apparent brightness, and what cannot be made alike
is printed as such. The skies know nothing of a link between astrometric error and unseen
companions but for the sketch of (p), whose link is assumed; a companion too tight to disturb
the astrometry raises the level with no dose in e, and cancels in a ratio of bins only if its
share of the mass is the same in both. The DR4 excess noise of the two samples comes from
different archive tables and is not used. The readings are four and the rest is description.
If the paper's excess is chance in one bin of one sample, nothing here will remove it.

## Dated addition, 2026-12-23, 20:50 UTC: step C, one quantity added before the look

Written and published before the look of step C and before its program is finished; nothing of
the thirty-eighth addition is changed.

The excess of error e carries the scanning with the excess noise, as that addition says. The
two stars of a pair lie within arcminutes of each other and were scanned alike, so what the
scanning and the sky do to the errors is common to both. The asymmetry of a pair, a, is
therefore added: each star's excess is the root of the sum of its two EDR3 proper-motion
errors squared over the same with the list's medians at its G, and a is the larger of the two
excesses over the smaller. An unseen companion inflates the errors of one star of a pair;
scanning, crowding common to both and extinction do not change a.

Printed with C0: the medians of a by sample, class and bin, and on the two sides of the cut.
Printed with C3, beside the thirds of e and by the same procedure: the level in thirds of a,
each third weighted to the composition of the sample's whole bin, the contrast of the upper
against the lower third with its range, and the share of pairs with u in (1.414, 2] in each
third; in the close bin and at 2 to 6 kAU, for each sample. On the skies of (a) the mean of
that contrast must lie within 0.01 of 0, as for the others.

No reading is fixed on a: R3 stays on e. If the level of the close pairs follows e and not a,
the scanning or the sky is the likelier carrier; if it follows a as well, something that
belongs to one star of the pair is.

## Dated addition, 2026-12-23, 21:12 UTC: step C, what the counts allow; a reading added before the look

Written and published before the look of step C; no velocity of the sky has been read. The
first record of the program, made from the photometry and the errors alone, gives counts that
bear on the plan. The program is not finished; its full record of counts (C0) follows with
its gates.

The cut separated the two lists by brightness and distance far more than by an excess of
error. Of the 3,820 clean close pairs of the test's sample with both stars on the ridge
(common clean cut), 1,263 are far, 2,346 have a baseline above the cut and 211 a baseline
below it: about one in eighteen is in that sample because of an excess of error. Across the
cut at equal baseline error the overlap holds 248 pairs of the high side (effective number
191) against 295 of the low side in the close bin, and 146 against 198 at 2 to 6 kAU. That is
below the floor of 300 which the plan set, so by its rule kappa is not formed on the ridge
and R1 and R2 will not be read; with all pairs the close bin passes (345) and the wider bins
do not (174 and 60). The wider balance between the samples fails as well: weights that
make the test's pairs like the paper's in distance and apparent brightness together either do
not exist or rest on about a dozen pairs. These
are findings about the selection, and they stand whatever the velocities say: the close pairs
of the two samples differ, first, in how bright and how near they are.

The thought of the plan can still be tried, and more directly. The pairs of the test's sample
with a baseline below the cut are the pairs of the paper's own range of distance and
brightness that the cut removed for an excess of error: 211, 111 and 62 on the ridge at 0.2
to 2, 2 to 6 and 6 to 20 kAU (370 and 167 with all pairs in the first two). Added before the
look:

C4. The cut undone. The paper's clean pairs with those pairs returned (common clean cut), as
    one set: its level by bin, Gamma and Gamma_bal of step W at 2 to 6 and 6 to 20 kAU, and
    the change from the paper's pairs alone, with its range (resamples of both sets
    together). The returned pairs apart: their level by bin with its range and their share of
    pairs with u in (1.414, 2]. Beside: the same with every pair of the shared range returned
    (those with a baseline above the cut as well), and with the pairs above u = 1.414 set
    aside. Class A and all pairs.
    Simulated skies: on (a) the mean of the change within 0.005 of 0, and the share of skies
    in which each sentence of R5 is made; a case of power with the orbital speeds of the
    returned close pairs times sqrt(1.5); on (p), C4 for each setting.
R5. On class A at 2 to 6 kAU, the change of Gamma_bal when the pairs removed for an excess of
    error are returned. Its whole range below -0.01: "returning the pairs that the cut removed
    for an excess of error lowers the paper's value at 2 to 6 kAU"; above +0.01: "raises it";
    within 0.01 of zero: "does not move it"; otherwise "the change is not resolved". And
    Gamma_bal of the set with the pairs returned against its mean and scatter on (a), by the
    rule of step W: "an excess remains", "it does not differ from the Newtonian value", or "a
    deficit".
- If the cut made the paper's excess by taking strongly moved pairs out of its close bin,
  returning them must lower the value toward 1, and their own level in the close bin must
  stand far above the paper's: near 2.8 to bring the close bin to the level of the bin at 2
  to 6 kAU, since they are one twelfth as many as the paper's pairs there.

A floor changed, for descriptions only: rho of a class is formed with an effective number of
at least 150 (the plan said 200) if no pair holds more than 0.05 of the weight, so that the
class with a baseline below the cut (198 of 211 in the close bin) is printed. The floor of
kappa stays at 300.

## Dated addition, 2026-12-23, 21:42 UTC: step C, the program and its gates; what the selection shows

Before the sky run. Program calcs/dr4_wx_close.py, SHA-256
803705abe9b2fe9a7359ec5c2fc319a4ecf51b0411b9bde48c4beffbb562f3e6; records
data/dr4_wx_close_selftest.txt (25 of 25 lines pass), data/dr4_wx_close_gates.txt (400
simulated skies per case, 200 per setting of the purge and 100 for its second set) and
data/dr4_wx_close_skytest.txt (the
whole run rehearsed on a simulated sky, the 12 identity lines of step W reproduced). Nothing
of step C has been run on the sky. The EDR3 columns were read from the catalogue file on disk.

1. The selection, from photometry and errors alone (C0). The recomputed sigma_E reproduces
   both lists: all 14,071 listed pairs of the paper lie below 0.03 km/s and all 27,007 pairs
   of the test's list with both stars above 5 mas lie at or above it. Clean pairs on the
   ridge under the common clean cut, at 0.2 to 2, 2 to 6 and 6 to 20 kAU:
       the paper's pairs            2,569   1,196   583
       the test's, far              1,263   1,203   640
       the test's, baseline above   2,346   1,407   648
       the test's, baseline below     211     111    62
   Medians in the close bin, in that order: sigma_B 0.0205, 0.0513, 0.0510 and 0.0272 km/s; G
   of the fainter star 13.5, 15.1, 16.2 and 14.4; distance 111, 221, 151 and 141 pc. The two
   samples are separated by brightness and distance. The class with a baseline below the cut,
   the only one that is in the test's sample for an excess of error, has a median e of 1.29
   against 0.89 for the paper's pairs, an EDR3 ruwe of 1.107 against 1.070, and 15 visibility
   periods against 21: much of its excess is scanning. With the median error taken by G and
   by number of visibility periods the class shrinks from 370, 167 and 94 clean pairs (all
   heights) to 213, 74 and 38; with 20 or 80 parts of G instead of 40 it changes by at most 4
   pairs in a bin. The asymmetry a has medians 1.072, 1.058, 1.089 and 1.117 in the four
   sets. The excess-noise significance follows brightness (median 8.7 for the paper's close
   pairs, 1.3 for the test's) and cannot be put in thirds for the test's sample. Of the far
   pairs 1,100 of 11,765 listed have sigma_E below 0.03 km/s (259, 251 and 118 clean ones of
   all heights by bin): pairs as precise as the paper's and farther.

2. What cannot be formed. Across the cut the overlap of sigma_B is 0.0282 to 0.0342 km/s; in
   the close bin it keeps 0.10 of the high side and 0.12 of the low side (0.10 and 0.17 at 2
   to 6 kAU). Kappa is below its floor in every bin on the ridge, as
   the fortieth addition said, so R1 and R2 are not read. On the skies kappa of the close bin
   would have a scatter of 0.097 and D of 0.152, and a level 10 per cent higher on the high
   side would be named in 0.20 and 0.09 of skies: the comparison has no power at these
   counts, floor or no floor. With all pairs the close bin passes the floor and then fails
   the mark of (a), 1.0105 for a scatter of 0.075 (a first run of the gates, since replaced,
   had it inside the mark): no kappa is printed on the sky. The wider rho is formed nowhere.

3. Marks. On Newtonian skies rho of the test's whole sample is 0.9993, 0.9906 and 0.9974 in
   the three bins (scatter 0.026, 0.034, 0.052) and passes; with masses that err by the kind
   of star it stays within 0.01 of 1 in the close bin and at 6 to 20 kAU, and at 2 to 6 kAU
   it is 0.9935 in one case and 0.9878 in the other, which fails. So R4 at 2 to 6 kAU sits at
   its marks: inside the tolerance of (a) by 0.0006 and outside that of (b) by 0.0022. The
   plan writes "what fails a mark is not read" under (a); the rule is applied here to the
   mark of (b) as well, and R4 at 2 to 6 kAU is not read as a sentence. This addition
   overrules the records on that point: the gates record says "READ ON THE SKY" for it and
   the program will print the sentence its rule chooses with the flag of the failed mark
   beside it; that sentence is not a reading, and the number is a description with its
   distance from the mean of the skies. (The program puts the marks on rho, as the plan does;
   on 1 / rho, the number R4 is read on, the mean of (a) is 1.0107 and would fail as well.)
   Rho of the class with a baseline above the cut passes (a) in the close bin and fails one
   case of (b) at 1.0109; it is a description and carries that flag. Also failing a mark and
   not read: rho of the far class at 2 to
   6 kAU, rho of the class with a baseline above the cut at 6 to 20 kAU, and the contrast in
   e for the paper's close pairs (-0.0134). Rho of the classes in the close bin passes (a)
   (baseline above 1.0053, scatter 0.041; baseline below 1.0027, scatter 0.073). Every
   contrast in e, in a and in the EDR3 ruwe of the test's sample passes, and every change of
   C4 (with the pairs removed for an excess of error returned, Gamma_bal at 2 to 6 kAU 1.0034
   with a scatter of 0.0177, change -0.0006 with a scatter of 0.0050).

4. The sentences. Share of Newtonian skies in which each is made, largest of (a) and the two
   cases of (b): R3 "rises" 0.033, "falls" 0.022; R4 in the close bin "above" 0.048, "below"
   0.025; R5 "lowers" and "raises" 0, "an excess remains" 0.030, "a deficit" 0.025. Any one
   of the sentences of R3 and R4, that of R4 at 2 to 6 kAU included, is made in 0.138 of the
   skies of (a) (0.113 and 0.165 in
   (b)), each alone in at most 0.048. Power: with the level of the upper third of e 10 per
   cent higher, R3 says "rises" in 0.68 of skies; with the returned close pairs at 1.5 times
   their level, R5 says "lowers" in 0.46. On Newtonian skies R5 says "the change is not
   resolved" in 0.71 and "does not move it" in 0.29: the half-width of its range is 0.008
   against a line of 0.01.

5. The purge of (p). As the plan words it, the draws refused by the low side are spread over
   the whole high side, and the class that C4 returns then holds few of them; a second set,
   beside the plan, deals every refused draw into that class (0.26, 0.21 and 0.14 of its
   pairs by bin for f = 0.05, x = 0.3 mas/yr and probability 1). In neither does a purge of
   this kind give the paper's pattern: over the eight settings Gamma_bal of the paper's pairs
   on the ridge is at most 1.018 at 2 to 6 kAU, with 1.030 at 6 to 20 kAU in the same setting
   (f = 0.10, x = 1.0, probability 1), where the sky gave 1.063 and 1.00. The reason is in
   the losses: a moved pair leaves the wide bins through the catalogue's cut more often than
   the close bin (0.08, 0.20 and 0.32 of the moved draws of the low side by bin; 0.08, 0.18
   and 0.31 on the high side), and the purge takes moved
   pairs out of the paper's wide bins too. Returning the class changes Gamma_bal of the
   paper's pairs at 2 to 6 kAU by -0.0025 to +0.0059 in the mean of the eight settings of the
   second set, so "does not move it" or "not resolved" in R5 does not exclude a purge. What
   would show one is the level of the returned pairs themselves: 1.17 to 1.65 in the close
   bin in the mean of those settings, with a scatter of about 0.1 from sky to sky, where the
   paper's pairs stand at 1.00 to 1.05; the weakest settings would not show. The thought of the
   plan, in the form sketched, does not make the paper's excess even where its link between
   error and motion is granted.

6. Read on the sky, then: R3 (the contrast in e in the close bin of the test's sample), R4 in
   the close bin, R5. Described without a sentence: rho by class where it is formed and
   within the mark of (a), the levels and
   the shares of fast pairs on the two sides of the cut and in the classes, the thirds of e,
   of a and of the EDR3 ruwe, the returned pairs apart, and everything with all pairs.

7. From the reading of the code, before the run. No error of arithmetic and no use of a
   measured velocity outside the sky run were found. To be known with the numbers: the shares
   of pairs with u in (1.414, 2] are plain counts over all pairs of a set, those above u = 2
   in the denominator, without weights. In the pooled set of C4 each pair keeps the reference
   of its own sample, so the change holds whatever differs between the two fitted forms (on
   Newtonian skies -0.0006). In (p) the kicks are dealt in km/s, so some of the draws given to
   the high side lie below x mas/yr there, and the losses printed for the high side leave out
   the pairs given refused draws. Skies with the motion of unseen companions at the shares
   matched to each sample give 1 / rho of 1.033 at 2 to 6 kAU and 0.976 in the close bin: the
   matched shares make the samples differ in that direction by construction, since they are
   fitted to each sample's own fast pairs.

Weakness, added. The class that C4 returns is selected by scanning as much as by excess
noise. R5 has little power and its silence excludes nothing. The Newtonian skies hold no link
between a star's errors and its motion, so their marks say nothing about one. The ranges in
the gates come from 400 resamples (the skies of the purge have none), and the share of skies
in which a range holds the skies'
mean was counted on 100 skies for the numbers outside the readings (0.82 to 0.97, expected
0.90). The first version of this record had 500 skies per case; the present one has 400, with
the part added by the fortieth addition.

## Dated addition, 2026-12-23, 21:49 UTC: outcome of step C (the close pairs of the two samples)

One run, 2026-12-23 21:42:49 to 21:43:31 UTC, record data/dr4_wx_close_sky.txt, program as
committed in calcs/dr4_wx_close.py (SHA-256 803705abe9b2...). The twelve identity lines of step W
are reproduced before any new number. Descriptive; no test; no probability moves.

Terms are those of step W and of the plan. "Fast" pairs have u in (1.414, 2]. Ranges are 5th to
95th; "skies" are Newtonian, mean (scatter); a distance is from that mean, in scatters;
"companions" is the mean of skies with companions at the matched shares. The common clean cut holds
unless said; (c) marks what is computed here from printed digits. Close is 0.2 to 2 kAU.

1. The readings, on class A.
   R1 and R2 (across the cut at equal baseline error) are not formed: the effective number is 191
     in the close bin (248 and 295 pairs) and 91 at 2 to 6 kAU (146 and 198), below the floor of
     300. With all pairs the close bin fails the mark of (a).
   R3, the contrast in e in the test's close bin, ln(upper third / lower): -0.0389
     [-0.1099, +0.0314], skies +0.0031 (0.0381), distance -1.10, companions +0.0001: "no difference
     between the thirds is resolved". All pairs: -0.0457 [-0.1007, +0.0079], distance -1.67.
   R4 in the close bin, the paper's level over that of like pairs of the test's sample: 0.9402
     [0.8978, 0.9845], skies 1.0014 (0.0266), distance -2.30, companions 0.9759: "at equal kinds of
     stars the paper's close pairs stand below the test's". All pairs: 0.9302 [0.8966, 0.9649],
     distance -3.37. This repeats what step W had seen, as the plan says.
   R5, the pairs removed for an excess of error returned, 2 to 6 kAU. Gamma_bal goes from 1.0628 to
     1.0571 [1.0259, 1.0894]; change -0.0056 [-0.0166, +0.0062], skies -0.0006 (0.0050), companions
     -0.0028: "the change is not resolved". The value against its skies, 1.0034 (0.0177), distance
     +3.05: "an excess remains" (all pairs +3.36). That sentence is also made in 0.598 of the
     skies with companions at the matched shares.
   Not a reading: R4 at 2 to 6 kAU, whose rho fails the mark of (b). The number is 1.0506
     [0.9800, 1.1198], skies 1.0107 (0.0349), distance +1.14, companions 1.0327; all pairs 1.0510,
     distance +1.61. By the forty-first addition the sentence printed beside it is not read.

2. Between the samples at equal kinds of stars (C2), a description. rho is the level of the test's
   pairs, weighted to the paper's kinds of stars, over the paper's level (whole test's sample):
                        rho                       skies             dist.   comp.    test's  paper's
     class A, close     1.0636 [1.0158, 1.1138]   0.9993 (0.0264)   +2.43   1.0255   1.1139  1.0473
              2 to 6    0.9518 [0.8930, 1.0204]   0.9906 (0.0342)   -1.13   0.9698   1.1246  1.1816
              6 to 20   1.1183 [1.0130, 1.2333]   0.9974 (0.0517)   +2.34   1.0476   1.1700  1.0462
     all pairs, close   1.0751 [1.0364, 1.1153]   0.9997 (0.0209)   +3.60   1.0261   1.1466  1.0666
              2 to 6    0.9515 [0.9014, 1.0086]   0.9951 (0.0278)   -1.57   0.9732   1.1297  1.1873
              6 to 20   1.1064 [1.0199, 1.2018]   1.0031 (0.0426)   +2.42   1.0557   1.2046  1.0888
   Class A at 2 to 6 kAU fails the mark of (b). By class of the test's pairs, in the close bin: with
   the baseline above the cut 1.0504 [0.9818, 1.1223], distance +1.10 (fails (b)), all pairs 1.0892
   [1.0393, 1.1414], +3.30; below it 1.0401 [0.9077, 1.1705], +0.51, all pairs 0.9954 [0.8997,
   1.0923], -0.06. At 2 to 6 kAU, baseline above: 0.9081 [0.8229, 1.0057], -1.64. The far class is
   not formed or fails its mark in every bin, and the wider rho is formed nowhere.
   What the kinds of stars take away. On the ridge step W had 1.0473 against 1.1469 in the close
   bin, each sample with its own clean cut, a difference of 0.0996 (c). The common cut brings the
   test's level to 1.1434 (0.0961 (c)), and equal kinds of stars to 1.1139 (0.0666 (c)). In the
   central values the cut takes almost nothing, the kinds of stars about three tenths, and two
   thirds remain; rho itself runs from 1.0158 to 1.1138. In the close bin the matched companions
   give a difference of the same sign and less than half the size, which they do by
   construction, their shares being fitted to each sample's own fast pairs.
   The two sides of the cut in the close bin, class A, plain counts without weights: the paper's
   pairs at a level of 1.0473 with 1 fast pair of 2,569 (0.04 per cent); the test's pairs of the
   shared range 1.1655 with 14 of 2,557 (0.55); the far pairs 1.0986 with 5 of 1,263 (0.40); the
   test's whole sample 1.1434 with 19 of 3,820 (0.50).

3. The dose inside each sample (C3), class A. Contrasts of the upper against the lower third:
                        close bin                           2 to 6 kAU
     the test's, e      -0.0389 [-0.1099, +0.0314] -1.10    +0.0107 [-0.0827, +0.1033] +0.17
                 a      -0.0361 [-0.1085, +0.0379] -0.86    +0.1109 [+0.0131, +0.2111] +2.33
                 ruwe   +0.0416 [-0.0271, +0.1094] +0.96    +0.1022 [+0.0059, +0.1928] +2.23
     the paper's, e     not read (fails its mark)           +0.0309 [-0.1069, +0.1726] +0.36
                 a      -0.0038 [-0.0926, +0.0783] -0.03    +0.1115 [-0.0219, +0.2436] +1.55
                 ruwe   -0.0063 [-0.0871, +0.0783] +0.02    -0.1186 [-0.2479, +0.0032] -1.59
   The excess-noise significance is formed only for the paper's close pairs: +0.0243, +0.19. Levels
   by third, lower to upper, with the number of fast pairs in each:
     the test's, e      1.1517 1.1693 1.1077;  4, 10, 5     1.1305 1.1274 1.1427; 10, 9, 11
                 a      1.1617 1.1501 1.1205;  7, 7, 5      1.1030 1.0997 1.2324; 11, 9, 10
                 ruwe   1.1105 1.1494 1.1577;  5, 6, 8      1.1235 1.0353 1.2444; 11, 4, 15
     the paper's, e     not read;  1, 0, 0                  1.1749 1.1924 1.2117;  3, 4, 3
                 a      1.0455 1.0919 1.0415;  0, 0, 1      1.0837 1.2451 1.2116;  2, 5, 3
                 ruwe   1.0552 1.0576 1.0486;  0, 1, 0      1.2121 1.2449 1.0766;  6, 4, 0
   Shares of fast pairs in the test's sample, per cent: in e 0.29, 0.79, 0.43 (close) and 0.96,
   0.98, 1.45; in ruwe 0.39, 0.47, 0.63 and 1.01, 0.49, 1.84. In the close bin nothing stands out in
   either sample. At 2 to 6 kAU the test's sample is higher in the upper third of a and of the ruwe,
   not of e; with all pairs +0.0906 (+2.41) in a and +0.1342 [+0.0638, +0.2017] (+3.57) in the ruwe.
   The rise in the ruwe is not steady: the middle third is the lowest. The paper's pairs show no
   resolved contrast: in a it has the sign and the size of the test's (+0.1115, +1.55), in the
   ruwe the opposite sign (-0.1186, -1.59). These four are the only ones beyond two scatters of
   29 (c), four of which are e again with the test's own clean cut; they lie in one bin of one
   sample, they share pairs, and no reading was fixed on them. In the close bin the level
   follows neither e nor a, so the question of the thirty-ninth addition gets no answer.

4. The cut undone (C4). The returned pairs apart, level by bin, with fast pairs:
     class A     1.0891 [0.9652, 1.2135]   1.0749 [0.8541, 1.3278]   1.0931 [0.8284, 1.3891]
                 0 of 211                  2 of 111                  1 of 62
     all pairs   1.0719 [0.9760, 1.1614]   1.0235 [0.8568, 1.2092]   1.2516 [0.9790, 1.5447]
                 2 of 370                  2 of 167                  4 of 94
   The paper's levels on class A go from 1.0473, 1.1816, 1.0462 to 1.0505, 1.1724, 1.0508: what
   little Gamma_bal moves at 2 to 6 kAU (R5) comes more from the wide bin than from the close one;
   at 6 to 20 kAU it is 1.0020 [0.9627, 1.0438], change +0.0005. All pairs: levels 1.0666, 1.1873,
   1.0888 to 1.0671, 1.1724, 1.1063; Gamma_bal at 2 to 6 kAU 1.0575 to 1.0502 [1.0224, 1.0783],
   change -0.0073 [-0.0160, +0.0020]; at 6 to 20 kAU 1.0229, change +0.0066 [-0.0078, +0.0223].
   With every pair of the shared range returned, a set on which no reading was fixed, class A holds
   5,126, 2,714 and 1,293 pairs, at levels 1.1063, 1.1557 and 1.1000 (all pairs 8,530, 4,309 and
   2,048, at 1.1418, 1.1704 and 1.1599). Gamma_bal, and its change from the paper's alone:
                              Gamma_bal                 dist. (c)  change
     class A     2 to 6       1.0249 [1.0030, 1.0480]   +1.78      -0.0379 [-0.0631, -0.0129]
                 6 to 20      1.0028 [0.9724, 1.0318]   +0.39      +0.0012 [-0.0300, +0.0341]
     all pairs   2 to 6       1.0154 [0.9980, 1.0331]   +1.48      -0.0421 [-0.0640, -0.0200]
                 6 to 20      1.0132 [0.9906, 1.0363]   +1.25      -0.0031 [-0.0331, +0.0259]
   With pairs above u = 1.414 set aside, 2 to 6 kAU, the paper's alone, with the removed pairs, with
   every pair: class A 1.0369, 1.0268, 1.0033; all pairs 1.0263, 1.0173, 0.9920. None of these
   lies beyond two scatters of its skies (class A +1.83, +1.33, +0.10 (c); all pairs +1.61,
   +1.06, -0.98 (c)): the excess that R5 finds rests in part on the few pairs above 1.414 (10 of
   1,196 of the paper's at 2 to 6 kAU, 2 of 111 returned). The first step on class A is -0.0102
   [-0.0179, -0.0021], -1.92 (c); by R5's line of -0.01 it would not be resolved either. No
   reading was fixed on these sets.
   With every pair returned the change at 2 to 6 kAU is the one resolved change of C4 (-2.94
   and -3.85 (c) from its skies; companions give -0.014). Half to six tenths of that full set
   are the test's pairs: its lower value restates that the samples differ and does not say which
   of the two is right.

5. The thought of the plan. By the fortieth addition a level near 2.8 of the returned close
   pairs is needed to carry the whole excess. By the forty-first, a purge whose refused pairs
   all go to the returned class would show them at 1.17 to 1.65 in the mean of the simulated
   skies (scatter about 0.1); one spread over the whole high side, as the plan words it, at 1.05
   to 1.13, which the sky's value does not tell from none. They stand at 1.0891 [0.9652,
   1.2135], with no fast pair: 2.8 and most of 1.17 to 1.65 lie outside that range, the lower
   end inside. No dose in e is resolved in the test's close bin. The cut on the EDR3 error is
   not found to make the paper's excess. A weak purge is not excluded: R5 says "lowers" in 0.46
   of skies when the returned close pairs stand at 1.5 times their level, and the class is
   selected by scanning as much as by excess noise.

6. Not concluded, and open: why, against like pairs of the test's sample, the paper's level is low
   in its close bin and at 6 to 20 kAU, and high (not resolved) at 2 to 6. Brightness and distance
   cannot be made alike between the samples (almost no overlap): what goes with them is not
   separated.
   Chance in one sample is not excluded. 20 to 50 kAU is not read. No cause is concluded, and no
   verdict on a law of gravity is drawn.

## Dated addition, 2026-12-24, 10:54 UTC: step U, the clean cut of the paper's pairs weakened; plan

Written and published before the look it describes. Descriptive; no archive query; no test; no
probability moves. Pairs, samples, bins, the reference, the level, the classes and the balance
are those of steps W and C. Class A has both stars on the ridge; close is 0.2 to 2 kAU; fast
pairs have u in (1.414, 2]; Gamma is the root of the level at 2 to 6 kAU over the level of the
close bin (in speed), Gamma_bal its balanced form of step W. Ranges are 5th to 95th.

Why. Steps W and C left the difference between the two samples unexplained. On class A the
paper's clean pairs stand at 2 to 6 kAU above their close pairs (Gamma 1.0622 plain, 1.0628
balanced) and the test's sample does not; the paper's close pairs are the quieter (level 1.0473
with 1 fast pair of 2,569, against 1.1434 with 19 of 3,820 for the test's sample under the
common cut of step C). One reading has not been tried.
An unseen third star is found more easily in a bright, near star, so one clean cut removes more
of them from the paper's pairs than from the test's sample. With the catalogue's cut on relative
motion and the limit of stability of inner orbits, that could leave the paper's close pairs
quiet and its pairs at 2 to 6 kAU open to moved stars. If so, the paper's pairs under a clean cut
weakened to the sensitivity that the test's sample has should look like the test's sample. The
strong form of that reading, written down before the look: the close level rises to about 1.11
to 1.15, the fast close pairs several times over, and Gamma falls to about 1.00 to 1.02, a
change of about -0.04.

What is known beforehand: the look is not blind. (1) D4 of this record: the median number at 2
to 6 kAU is 1.061 for the clean sample, 1.062 for quartiles 1 to 3 and 1.069 [1.039, 1.096] for
all 14,070 pairs; no fall. (2) data/dr4_t3_clean.txt, table B: the 4,019 pairs removed by "RUWE
below 1.2" have medians 1.114, 1.166 and 1.092 times those of the kept pairs at 0.2 to 2, 2 to
6 and 6 to 30 kAU, so the disturbed pairs are faster in both ranges and more so at 2 to 6 kAU.
(3) No cleanliness cut lowered the wide-over-close ratio of these pairs (same file). These are
other statistics and other cuts than the one below; they make the strong form unlikely
beforehand. (4) The premise is half right: beyond 4 arcsec the share of pairs whose larger RUWE
exceeds 1.4 is 0.221 in the test's close bin against 0.113 in the paper's, and 0.161 against
0.085 at 2 to 6 kAU (counted for this plan; the program prints the counts again). The paper's
outset cut on sigma_E has probably sent its most disturbed pairs to the other list (step C),
and no weakening of a RUWE cut returns those.

### The cut

The clean cut of both samples (calcs/dr4_wx_read.py, main_mask): the larger DR4 RUWE of the two
stars at or below the median of the sample (1.053954 for the paper's pairs), no companion
solution adopted by DR4, separation above 4 arcsec. For the same companion the wobble on the sky
goes with the parallax and is measured against the star's astrometric error, so RUWE^2 - 1 goes
with the square of S, parallax over error. Per star of the paper's pairs, from catalogue columns:

    sigma_B(G) = running median of root((pmra_error^2 + pmdec_error^2)/2), DR4, over the stars of
                 both lists (the star's own error is not used: the excess sought inflates it)
    S          = parallax / sigma_B(G)
    S_like     = median S of the stars of the test's sample (kept pairs beyond 4 arcsec) in the
                 same bin of separation, in bins of 0.5 mag of M_G (at least 50 stars),
                 interpolated in ln S
    f          = min(1, S_like / S)
    RUWE'^2    = 1 + (RUWE^2 - 1) f^2 where RUWE > 1; RUWE' = RUWE elsewhere

- (i) the clean cut as it is: the reference.
- (ii) the weakened cut, the one that is read: larger RUWE' at or below 1.053954, no companion
  solution, above 4 arcsec. It contains (i).
- (iii) the bracket: no RUWE cut and companion solutions let in, above 4 arcsec; (iii-a) the same
  with companion solutions left out.
- Beside (ii): S_like not by bin of separation; the threshold of the test's sample, 1.071583;
  pairs with a companion solution let in if RUWE' passes.

Counts made for this plan from catalogue columns alone (no velocity; the program prints them
again before its look), close / 2 to 6 / 6 to 20 kAU. Clean: 3,550 / 1,672 / 779 pairs, class A
2,569 / 1,196 / 583. Returned by (ii): 2,309 / 541 / 258, class A 1,320 / 328 / 145. Returned by
(iii): 3,752 / 1,012 / 444, class A 2,068 / 581 / 244. f has a median of 0.51.

Held as they are for the clean pairs, so that the change is a change of pairs and of nothing
else: the ridge and the classes' definition, the form of the eccentricities of the reference,
the magnitude edges of the balance, the limit of 4 arcsec, the trim at u = 2 (the number of
returned pairs above it is printed). The 211 pairs of step C are not among the returned pairs
and are not added. One resampling of the weakened set, with (i) read as its subset.

### Numbers and readings (fixed now)

On class A under (ii): dG, the change of the plain Gamma from (i) to (ii), and dL, the change of
the close level, each with its range from joint resamples of the pairs; the fast pairs in the
close bin and at 2 to 6 kAU.

- SUPPORTS, if the range of dG lies wholly below -0.01 and the range of dL wholly above 0: "the
  weakened cut returns faster close pairs and lowers the ratio; the reading by unseen companions
  is supported for this range".
- AGAINST, if the range of dG does not lie wholly below 0 and its lower end is above -0.025: "the
  weakened cut does not lower the ratio by what the reading needs". If the range of dL lies
  wholly above 0, added: "companions are returned, but they do not lower the ratio".
- UNDECIDED otherwise. Two cases are named in it: "the ratio falls and the close level rises, by
  too little to explain the difference"; and "the ratio falls without a rise of the close
  level, which is what chance gives".
- Beside, a marker: five or more fast pairs among the close pairs of class A under (ii), or
  fewer.

How often each reading comes out when the answer is known (500 mock draws a case, stand-ins for
the returned pairs drawn from clean pairs already in the record, plain Gamma):

    the returned pairs are                           mean dG   SUPPORTS  AGAINST  UNDECIDED
    like the test's clean pairs                      -0.021    0.286     0.064    0.650
    as the strong form says (close set at 1.13)      -0.044    0.964     0.000    0.036
    like the paper's own clean pairs                  0.000    0.000     0.866    0.134
    such that the excess was chance, no companions   -0.013    0.002     0.332    0.666
    10 per cent faster in both bins                  -0.013    0.048     0.258    0.694

Five or more fast close pairs: 0.906 and 0.904 in the first two cases, 0 in the third and
fourth, 0.006 in the fifth. So the look can tell the strong form from "nothing moves"; the weak
form stays undecided in about two cases of three. The ratio alone does not separate companions
from chance: if 1.06 is a high fluctuation, any fresh pairs pull it down; only the close level
and the fast close pairs separate the two.

What selection alone would do. A velocity fixed in km/s is a larger part of u^2 where the
orbital speed is lower, so added noise raises Gamma; the reading predicts a fall. The amount is
negligible: the statistic subtracts the formal noise, and the mean formal variance in u^2 of
the returned pairs of class A is 0.00003, 0.00014 and 0.00049 in the three bins. A companion's
motion is itself a velocity in km/s and raises Gamma too, so the predicted fall needs companions
kept more in close pairs than in wide ones (the catalogue's cut and the trim remove kicked
pairs more in the wide bins), or an effect through the mass. A fall also comes from the share
returned, 0.34 of the close set against 0.22 at 2 to 6 kAU (the fifth case above).

Printed beside and not read: Gamma_bal and its change; all pairs; (iii), (iii-a) and the three
variants of (ii); the reference with the form of the eccentricities refitted to each set; the
level and the fast pairs of the returned pairs alone, by bin; the 6 to 20 kAU bin.

### What it is and is not

One look, on pairs whose DR4 motions are already on disk; the colours of the pairs outside the
clean half are read once from the local EDR3 catalogue. A reading AGAINST does not clear unseen
companions in general: the most disturbed pairs left the paper's list at the outset and this
look cannot return them. A reading SUPPORTS would not be an explanation either, only the first
sign of one; one population of inner companions followed through both lists and their cuts
would be. No letter, no cell, no probability moves. The program (calcs/dr4_wx_weak.py, new; it
imports the programs of steps W and C as libraries and changes none of them) is committed with
the output of its gates before the look: the gates return the clean numbers of the record
(levels 1.0473, 1.1816, 1.0462; fast pairs 1 of 2,569, 10 of 1,196, 5 of 583; Gamma 1.0622;
Gamma_bal 1.0628 [1.0300, 1.0960]) and print the counts above without any velocity of a
returned pair. The look runs once and refuses if its record exists.

## Dated addition, 2026-12-24, 11:18 UTC: step U, the program and its gates; a sentence made exact

Before the look. Program calcs/dr4_wx_weak.py (SHA-256 c4cc8f7682a7...); record of its gates
data/dr4_wx_weak_gates.txt (11:11 to 11:14 UTC), RESULT: PASS. No velocity of a returned pair
entered any sum in the gates.

1. The clean pairs through the program's own path return the record: levels of class A 1.0473,
   1.1816, 1.0462; fast pairs 1 of 2,569, 10 of 1,196, 5 of 583; Gamma 1.0622; Gamma_bal 1.0628
   [1.0300, 1.0960]. The classes formed from the colours read from the local catalogue equal the
   stored classes in all 6,154 clean pairs.
2. Every count of the plan is returned, with the shares of pairs whose larger RUWE exceeds 1.4
   (0.221 against 0.113; 0.161 against 0.085; at 6 to 20 kAU 0.125 against 0.064) and the mean
   formal variances (0.00003, 0.00014, 0.00049). Every clean pair passes (ii) and its variants.
3. The paired machinery on a known answer: with the returned pairs of class A replaced by clean
   pairs of the same bin, dG is -0.0116 [-0.0274, +0.0033] and dL +0.0059 [-0.0126, +0.0257], zero
   inside both ranges. In 200 further draws zero lies inside the range of dG in 0.935 and of dL in
   0.945, and the reading is AGAINST in 0.875 and UNDECIDED in 0.125 (the plan's third case:
   0.866 and 0.134).

One sentence of the plan made exact. "f has a median of 0.51" holds over the stars of all listed
pairs of the paper's sample, those within 4 arcsec included (0.507). Over the stars of the pairs
beyond 4 arcsec, the only ones the cut can return, the median is 0.479 (0.462, 0.508 and 0.518 in
the three bins). No cut, count or line of the plan uses the median.

Stated for the reading of the outcome. sigma_B is formed over the 28,140 stars of the paper's
pairs and the 77,454 stars of the test's kept pairs (38,727 of the 38,772 listed; the others have
no DR4 errors on disk). The resampling draws pairs from the whole weakened set, as the plan says,
so the number of clean pairs varies from draw to draw and the range printed for (i) can differ
slightly from the record's, while its point does not. Each set printed beside (ii) has resamples
of its own, paired with (i) inside its draws; ranges of different sets are not paired with each
other. The program computes on the processor alone; the gates reproduce the record's printed
digits through the functions of the earlier steps.

If the look stops before its record is complete (fixed now): a partial file that holds the line
"THE LOOK [REAL SKY]" is kept under a dated name, the stop is reported, and the look is repeated
only with the program of the same SHA-256; a partial file without that line holds nothing of the
sky and may be removed.

## Dated addition, 2026-12-24, 11:35 UTC: outcome of step U (the paper's clean cut weakened)

One look, 2026-12-24 11:18:28 to 11:30:13 UTC, record data/dr4_wx_weak_sky.txt (SHA-256
d9118ca3852b...), program as committed (SHA-256 c4cc8f7682a7...); the gates were repeated in the
run before any new number. Descriptive; no test; no probability moves. Terms are those of the
plan; ranges are 5th to 95th over 2,000 resamples of the weakened set; (c) marks what is computed
here from printed digits.

1. The reading, class A under (ii): 3,889 / 1,524 / 728 pairs, of them clean 2,569 / 1,196 / 583.
   dG, the change of the plain Gamma at 2 to 6 kAU: -0.0056 [-0.0247, +0.0132]. Gamma goes from
     1.0622 to 1.0566 [1.0269, 1.0870].
   dL, the change of the close level: +0.0324 [+0.0115, +0.0548]. The level goes from 1.0473 to
     1.0797 [1.0513, 1.1076].
   Fast pairs: close 12 of 3,889 (1 of 2,569 before); 2 to 6 kAU 19 of 1,524 (10 of 1,196).
   By the lines of the plan: AGAINST, "the weakened cut does not lower the ratio by what the
     reading needs", with the added sentence "companions are returned, but they do not lower the
     ratio".
   The marker: five or more fast pairs among the close pairs. In the plan's mock draws that came
     out in 0.90 to 0.91 of the first two cases, in none of the third and fourth, in 0.006 of the
     fifth.
   How near the line. The lower end of the range of dG is -0.0247 and the line is -0.025: a
     margin of 0.0003, which another seed of the resampling could remove (not measured). The word
     AGAINST rests on that margin. What does not rest on it: zero lies inside the range of dG, and
     the fall of about 0.04 of the strong form lies outside it.

2. What the returned pairs are, class A under (ii). Their level alone: 1.1426 [1.0883, 1.1988] in
   the close bin (1,320 pairs), 1.2915 [1.1473, 1.4384] at 2 to 6 kAU (328), 1.2396 [1.0565,
   1.4451] at 6 to 20 kAU (145). Fast pairs among them: 11 of 1,320, 9 of 328, 3 of 145; above
   u = 2 and so outside the level: 1, 1, 0. In the central values they are faster than the clean
   pairs in every bin, and by no smaller a factor at 2 to 6 kAU than in the close bin; only in
   the close bin is this resolved. The level of the whole set changes by +0.0324 [+0.0115,
   +0.0548], +0.0238 [-0.0113, +0.0577] and +0.0396 [-0.0015, +0.0829], and no change of the ratio
   is resolved. The ratio of the returned pairs alone is 1.063 (c), the root of 1.2915 over
   1.1426; its two levels have ranges of 5 and 11 per cent to either side, so that number
   separates nothing.

3. Beside, not read. Class A; each set has resamples of its own, and ranges of different sets
   are not paired with each other. "close" is the level of the close bin.
                                         pairs              close   Gamma   dG
     (ii), S_like not by bin             3935 / 1517 / 724  1.0813  1.0552  -0.0069 [-0.0255, +0.0123]
     (ii), threshold 1.071583            3965 / 1541 / 735  1.0829  1.0656  +0.0034 [-0.0180, +0.0253]
     (ii), companion solutions let in    4098 / 1607 / 769  1.1110  1.0503  -0.0119 [-0.0340, +0.0089]
     (iii-a) no RUWE cut, solutions out  4248 / 1623 / 769  1.1767  1.0650  +0.0028 [-0.0242, +0.0303]
     (iii) no RUWE cut, solutions in     4637 / 1777 / 827  1.2413  1.0643  +0.0021 [-0.0259, +0.0299]
   Fast close pairs in these sets: 13, 14, 19, 49 and 80. All pairs under (ii): the close level
   goes from 1.0666 to 1.1189 and Gamma from 1.0551 to 1.0430 [1.0174, 1.0680], a change of
   -0.0121 [-0.0291, +0.0047]; under (iii) the close level is 1.2990 and Gamma 1.0508, a change of
   -0.0043 [-0.0282, +0.0202]. Gamma_bal of class A under (ii) goes from 1.0628 to 1.0600 [1.0300,
   1.0903], a change of -0.0028 [-0.0221, +0.0162]. With the form of the eccentricities refitted
   to each set the values of dG differ from those above by at most 0.0002; for (ii) the range is
   then [-0.0250, +0.0132], its lower end on the line. At 6 to 20 kAU, class A under (ii), Gamma
   goes from 0.9995 to 1.0028, a change of +0.0033 [-0.0187, +0.0264]. One change of a ratio among
   all those printed has a range that leaves zero out, barely: Gamma_bal at 6 to 20 kAU, all
   pairs, (iii-a), -0.0262 [-0.0522, -0.0004]; no reading was fixed on it.
   Put through the same lines (they were fixed for (ii) alone), the threshold variant and (iii-a)
   would read AGAINST; S_like not by bin, companion solutions let in, (iii), and all pairs under
   (ii) would read UNDECIDED, their lower ends lying between -0.0255 and -0.0340. On all pairs dG
   is negative in all six sets, from -0.0043 to -0.0160; the two largest falls are -0.0160
   [-0.0354, +0.0029] (companion solutions let in) and -0.0145 [-0.0321, +0.0020] (S_like not by
   bin). There the threshold variant would read AGAINST and the other five UNDECIDED. In no set
   does the range of dG lie wholly below zero, and in none does it reach -0.04. Gamma stays
   between 1.050 and 1.066 on class A and between 1.039 and 1.051 on all pairs, and the lower end
   of its own range is above 1.015 in every set.

4. What it says. The clean cut does take faster pairs out of the paper's list, as unseen
   companions would make them: with the cut weakened the close level rises, resolved, and the
   fast close pairs go from 1 to 12. But the close level comes to 1.0797 [1.0513, 1.1076], short
   of the 1.11 to 1.15 of the strong form and of the 1.143 of the test's clean pairs (common
   cut): weakened in this way, the cut does not make the paper's close pairs look like the
   test's. With no RUWE cut at all the close level of class A is 1.18 to 1.24, above both in the
   central values. In the central values the returned pairs of (ii) stand above the clean ones
   by the same factor in both bins, 1.091 close and 1.093 at 2 to 6 kAU (c), the second not
   resolved. No fall of the ratio is found, and one of 0.04 lies outside the range: Gamma at 2
   to 6 kAU is 1.05 to 1.07 on class A with the clean cut as it is, weakened, or dropped. The
   thought of the plan, that a clean cut more sensitive in bright, near stars makes the paper's
   pairs differ from the test's sample at 2 to 6 kAU, is not supported in the form that could be
   tried.

5. What it does not say. Nothing about the outset cut on sigma_E: the most disturbed pairs have
   probably left the paper's list there, and this look cannot return them. Nothing on whether the
   excess is real: the size of dG does not separate "nothing changes" (mean 0.000 in the plan's
   table), "the excess was chance" (-0.013), "10 per cent faster in both bins" (-0.013) and "the
   returned pairs are like the test's clean pairs" (-0.021); only the strong form (-0.044) lies
   outside its range. The look was not blind (the plan names what was public beforehand, and
   those numbers, of other statistics and cuts, point the same way). The difference between the
   two samples at 2 to 6 kAU stays unexplained, and chance is not excluded. No letter, no cell,
   no probability moves.

## Dated addition, 2026-12-25, 16:25 UTC: a word corrected, the form of the law that WB5 tested

The section "Status and terms" of this file (line 11) calls the law that WB5 tested against
Newton "the modified-inertia law". That is wrong. The law was tested in its quasi-linear field
form, with the Sun's observed field (2.1456e-10 m/s^2) read as the total field and averaged over
angle. PREREG-DR4-WB1.md says so in its section 4 (line 137), and WB5 used the tables of that
form.

No number of this file depends on the word: the factors it quotes for the law come from those
tables. Nothing was run for this addition. No letter, no cell, no probability moves.
