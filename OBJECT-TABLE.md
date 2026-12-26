# The object table: plan, written before the table is built

2026-12-12. The author's proposal of this evening: collect clean objects in as many
described states as possible (gas-rich, isolated, fast, slow, bright, faint, bright in
different bands, active, old), look at what the odd ones share, see which reading could
fit, and then see whether the rest of the data fits that. This file fixes how that is
done before any of it is done. Later changes are dated additions at its end. Nothing
here moves a credence; a result that survives section 7 becomes the reason for a
registered test.

Terms. g_N is the Newtonian pull of the visible matter at a point of a galaxy and g_obs
the pull that the measured speed implies. The equation is g_obs = g_N nu(y) with
y = g_N/a0, nu(y) = 1/(1 - exp(-sqrt y)) and a0 = 1.2e-10 m/s2; "the effect" is the
excess of g_obs over g_N. For a dwarf, s is the a0 it would need, in units of a0, for
the equation to give its measured velocity dispersion. SPARC (Lelli, McGaugh and
Schombert 2016) is a set of 175 nearby disk galaxies with rotation curves and mass
models; the Local Volume Database (Pace 2024) is a compilation of the dwarf galaxies of
the Local Group and beyond. Stage codes such as 8Y are entries of LOG.md.

## 1. Why a table

Since 2026-12-11 seven properties were tested one at a time (pull of the host, density,
the epoch of quenching, isolation, the expansion, pressure of the gas, gas content), and
nearly every one turned out to be tangled with luminosity or with rotation speed. One
table with every object and every property shows the tangles first. It also shows where
a corner of the data holds too few objects for any test to decide.

## 2. The objects

Two kinds enter the table. They are measured with different methods, and a difference
between kinds can be a difference between methods; no statistic of section 6 mixes them.

- DISKS: the 149 SPARC galaxies used in paper 2: of the 175, those with an inclination
  of at least 30 degrees and quality flag 1 or 2 that keep at least one point with a
  velocity error of at most 10%. Loaded by executing the lines of
  calcs/stage8y_pressure.py up to its checks, as calcs/seed_gas_pressure.py does.
  Method: rotation of gas (HI and H-alpha).
- DWARFS: every row of the three tables of the Local Volume Database already on disk
  (Milky Way, field, M31, in that order) that has a stellar velocity dispersion with an
  error and is not an upper limit, with the expressions of calcs/seed_boundary.py. A
  dwarf is identified by the database's own "key" column; one that appears in more than
  one table is taken from the first. Method: velocity dispersion of stars along the
  line of sight.

Not in the table, and kept as fixed facts that any reading taken from the table must
also meet: the 15 loose outer globular clusters of the host-pull check of 2026-12-11
(they show none of the effect; fifteen objects cannot be halved usefully), and the wide
pairs of stars (14,070 in Gaia DR4; at most 0.20 of the effect; already sliced by
brightness, distance and image quality on 2026-12-11).

## 3. The columns of the first round (data already on disk)

For every object: name, kind, method, half (section 4).

DISKS, properties: Hubble type; distance, and whether it comes from the Hubble flow or
from another method; inclination; luminosity at 3.6 micron; effective radius and
effective surface brightness; disk scale length and central surface brightness; HI mass;
HI radius; rotation speed V (Vflat of the catalogue, else the largest observed speed, as
in stage 8Y); quality flag; gas share (the fraction of points at which the gas gives
more of the Newtonian pull than the stars); gas-dominated or not (that share at least
one half); gas-to-star mass ratio (1.33 M_HI over 0.5 L[3.6]); whether a bulge is
present; number of points; median of log10 y; range of log10 y; last radius in units of
the disk scale length.

DISKS, how odd (computed for the first half only, section 4), with mass-to-light ratios
0.5 (disk) and 0.7 (bulge): at each point r = log10 g_obs - log10 [g_N nu(y)].
LEVEL = the median of r over the galaxy's points. SHAPE = the slope of r against
log10 y by unweighted least squares, for galaxies with at least 5 points spanning at
least 0.5 in log10 y; no shape otherwise. The level carries the errors of distance,
inclination and mass-to-light ratio of each galaxy; the shape is the per-galaxy
counterpart of the coefficient of paper 2 (a negative shape is less pull at the higher
accelerations of the galaxy than the equation gives). Expected size of the gas-dominated
anomaly in this measure: a shape near -0.1 per dex, about the error of one galaxy.

DWARFS, properties: absolute magnitude M_V; half-light radius; ellipticity; surface
brightness within the half-light radius; metallicity; gas-to-star ratio (1.33 M_HI over
the stellar mass at 2 Msun/Lsun; an HI upper limit counts as no gas) and whether HI is
detected; distance from the Milky Way and from M31, and the smaller of the two; host;
in the Milky Way table or not; isolated (farther than 300 kpc from both) or not.

DWARFS, how odd (first half only): log10 s with the stars alone, and log10 s with the
gas counted, each with the range that the error of the dispersion gives. Only the
central value enters a statistic. A dwarf that needs no boost at all has no logarithm;
in every statistic it takes the lowest value, tied with the others of its kind.

MECHANICAL pairs. Some properties are ingredients of a measure, so a correlation
between them is built in and says nothing: for the disks, the shape against the median
and the range of log10 y; for the dwarfs, s against M_V, the half-light radius and the
surface brightness, and s with the gas counted against the gas-to-star ratio. These
looks are printed, marked, and cannot become candidates.

## 4. The two halves

Inside each kind the objects are ordered by the SHA-256 digest of the text
"kind:name" (kind is "disk" or "dwarf"; name is the galaxy name of the SPARC file or
the key of the database, in lower case) and are assigned alternately: the first to the
FIRST half, the second to the LOCKED half, and so on. No property enters the
assignment. The script prints the balance of the two halves in every property of
section 3 (medians and counts only; properties, never measures of oddness).

The measures of oddness of the locked half are not computed by the table script. They
are computed by a second script that is written and run only after the candidates of
section 7 are public. That script prints the statistic of each named candidate and
nothing else: no value of a measure of a locked object is printed or written to disk
until the sixth test is spent or the table is declared closed in a dated addition.

## 5. What the lock protects, and what it does not

The lock is a rule of procedure, not a wall: the points of every rotation curve and the
dispersions of every dwarf are on disk, and all of these objects have been looked at
before, the disks since July, the dwarfs since 2026-12-11. It protects against one
thing, patterns found from now on by looking at many columns. It gives no fresh
confirmation of what was found on the whole sample, listed here as KNOWN, and a
candidate that repeats one of these is not admitted: gas-dominated disks prefer a
different curve shape than disk-dominated ones (paper 2, section 8); the shape also
depends on rotation speed (2026-12-12); a switch on mean density fails in the disks
(2026-12-11); the need of the dwarfs rises toward faint luminosity; the need of the
dwarfs against the pull of the host, against the epoch of quenching and against
isolation (2026-12-11: fails, fails, undecided); the dwarfs that hold gas against
those that do not (2026-12-12: undecided). For columns matched in from outside in later
rounds (section 8) the lock is partly blind: nobody here has seen how the oddness runs
with them, but star formation and colour follow gas content and luminosity, which are
known here, and published scans of the level against galaxy properties exist (Lelli et
al. 2017, arXiv:1610.08981; Stiskalek and Desmond 2023, arXiv:2305.19978; both report
that the departures from the relation do not follow other galaxy properties).

## 6. Looking at the first half

The fixed family of looks: inside each kind, each measure of oddness against each
numeric property, by Spearman's rank correlation; and the same with the control held
fixed, the control being V for the disks and M_V for the dwarfs: the ranks of the
property and of the measure are each replaced by their residuals from an unweighted
least-squares line on the ranks of the control, and the two sets of residuals are
correlated. Properties that are not numbers are two-valued (distance from the Hubble
flow or not; gas-dominated or not; bulge or not; in the Milky Way table or not;
isolated or not; HI detected or not) and are compared by the difference of the medians
of the measure, for groups of at least 4. Every p is two-sided, from 10,000 random
reorderings of the measure (seed 1212), p = (k + 1)/(10,001) with k the number of
reorderings at least as extreme as the data. Every look is printed with its number, so
the count of looks is on record. Looks outside the family are allowed and are appended
to the same output with their numbers.

## 7. Candidates and the locked half

A candidate is one sentence: the kind, one measure (for the dwarfs, which of the two),
one property, the direction, and whether the control of section 6 is held fixed;
nothing else may be held fixed. At most three candidates per round and six over all
rounds are committed and pushed before the second script exists. Each is tested once
on the locked half with the statistic of section 6, one-sided in the stated direction,
and is CONFIRMED if p < 0.05/6, whatever the number of candidates finally submitted,
and NOT CONFIRMED otherwise, or if a group of the locked half has fewer than 4 members.
With the sizes of the locked halves this is a blunt instrument: a true rank correlation
of about 0.28 (disks, 74 or 75 objects) or 0.36 (dwarfs, about 45) is confirmed only
half the time, and the shape exists for fewer disks than that; the script prints the
exact values. A confirmed candidate is not a result. It is the reason for (a) a test
on a sample not yet looked at, named then, and (b) a statement of what it implies for
the clusters and the pairs, written before that test.

## 8. Rounds to come

Columns the author named that the data on disk do not hold: how active (star formation
rate), how old (colours), brightness in other bands, isolation of the disks (the
nearby-galaxy catalogue on disk since stage 9G), orbits of the dwarfs. Each outside
catalogue gets a dated addition here, with its source and the columns taken, before it
is downloaded or matched. New columns enter the family of section 6 for the first half
only.

## 9. Files

calcs/object_table.py -> data/object_table.csv (one row per object; the measures of
oddness empty for the locked half) and data/object_table.txt (the balance, the family
of looks, the count of looks).

## Dated additions

2026-12-12, after the first run (18:04:27 UTC; the plan was committed at 18:04:19 UTC
and pushed before it). The list of mechanical pairs in section 3 was incomplete, and
the first run showed it: the LEVEL of a disk against the ingredients of g_N and of
g_obs (distance, inclination, luminosity, HI mass and radius, gas-to-star ratio, the
radii and surface brightnesses, rotation speed, the median of log10 y, the last radius
in disk scale lengths), above all with V held fixed, is the scatter of the baryonic
Tully-Fisher relation: at a given speed a galaxy with more light has a larger g_N and
therefore a lower level (first half: rank correlation -0.73 with luminosity at fixed
V). These thirteen pairs stay in the output, are marked MECHANICAL from the second run
on, and cannot become candidates. Every number of the first run is unchanged in the
second; only the marks and the list of smallest p differ. The level remains usable
against properties that enter neither side: type, quality flag, number of points, gas
share, the two-valued properties, and every column matched in from outside.

2026-12-12, second round, written before any of its catalogues is downloaded or
matched (two of them are on disk from earlier stages; their values have not been set
against the measures of oddness here). The columns the author named: how active, how
old, bright in other bands, how isolated; for the dwarfs, their orbits.

Sources and what is taken.
(a) On disk, SPARC itself: the angular size of the disk, theta_eff = 206.265 Reff/D in
arcseconds.
(b) On disk, Chae et al. 2021 (arXiv:2109.04745), table 3, data/chae2021_table3.csv:
the logarithm of the Newtonian field of the surroundings in units of a0, its
"maxclust" value (the one stage 9G used first). Match: the SPARC name, exactly.
(c) HyperLEDA (the Lyon-Meudon extragalactic database, queried by designation): the
PGC number, the position, the total B magnitude corrected for extinction, the
corrected B-V colour. A SPARC name is turned into a designation by putting a space
between the catalogue prefix and the number, with a fixed list for the names that are
not of that form (the low-surface-brightness names in D and F, KK98-251, CamB,
PGC51017), written into the matching script before it is run. Taken: B_minus_36 =
M_B - M_3.6 with M_B from that B magnitude and the SPARC distance and M_3.6 from the
SPARC luminosity (solar value 3.24); B_minus_V.
(d) z0MGS (Leroy et al. 2019, arXiv:1910.13470), the table served by IRSA, matched by
PGC number, exactly: log_ssfr = LOGSFR - LOGMASS; delta_ms = DELTAMS (the distance
from the star-forming main sequence); nuv_minus_w1 = -2.5 log10(FLUX_NUV/FLUX_W1);
log_w3_w1 = log10(FLUX_W3/FLUX_W1). A band flagged as not measured gives no value.
(e) On disk, the Updated Nearby Galaxy Catalog (Karachentsev, Makarov and Kaisina
2013), data/karachentsev_ungc.csv, matched by position: the nearest of its galaxies
within 2 arcminutes of the HyperLEDA position, kept if its distance is between 0.6
and 1.6 times the SPARC distance. Taken: theta1 and theta5 (the tidal indices Ti1 and
Ti5; larger means less isolated); fuv_minus_b = FUV - Bmag where FUV is measured.
(f) For the dwarfs, Pace, Erkal and Li 2022 (arXiv:2205.05699), the machine-readable
tables of Zenodo record 6533295: the pericentre in the potential with the LMC
(peri_lmc), the pericentre without it (peri_nolmc), and the apocentre with the LMC
(apo_lmc), in kpc, the central values. Match: by position within 0.5 degree where the
table gives coordinates, else by name in lower case with spaces and punctuation
removed and Roman numerals read as numbers.
A value that a catalogue does not give stays empty; nothing is filled in.

How the new columns enter. They are properties; they are printed for both halves
(coverage and medians) and enter the family of section 6 for the first half only, as
a second block with its own random generator (seed 1213) that runs after the first
block, so that every number of the first round stays as it is. A look needs at least
8 objects. MECHANICAL for the level: B_minus_36 and theta_eff (both are built from
the SPARC distance and from quantities that enter g_N). KNOWN, and therefore not
admitted as candidates: the shape against theta_eff (stage 10Y of September found the
inner depression of the residuals organized by angular size and read it as beam
smearing); anything against the field of the surroundings inside the gas-dominated
class (stage 9G); the dwarfs' need against the epoch of quenching (2026-12-11).
Known tangles that the control does not remove and that a candidate has to face in
its own sentence: star formation and colour follow gas content, type and luminosity.

Coverage decides what can be tested. A candidate on a column that only part of the
objects carry is tested on that part of the locked half, and the smallest correlation
that can pass grows as 2.39/sqrt(n - 1): 0.40 for 37 objects, 0.55 for 20, 0.80 for
10. The script prints the coverage of each new column in each half.

2026-12-12, second round, change of route, written after the first matching run
(19:15:40 UTC) and before any further matching; none of the columns matched so far
(theta_eff for 75 and 74 objects of the two halves, the field of the surroundings for
45 and 46, the orbits for 16 and 21 dwarfs) has yet been set against a measure of
oddness. HyperLEDA does not answer from outside its institute (HTTP 403 at 19:12:34
UTC), and the CDS services, SIMBAD among them, are unavailable today. So source (c) is
replaced and (d) and (e) follow it:
(c') The name service of the NASA/IPAC Extragalactic Database (NED) gives, for the
designation of each SPARC galaxy made by the same rule, the position and, among the
aliases, the PGC number. A name NED does not resolve to one object is left without a
match.
(d') z0MGS as before, by the PGC number, exactly; where NED gives no PGC number, the
nearest z0MGS galaxy within 1 arcminute of the NED position. In addition, from the
same table, its column of the absolute B magnitude corrected for extinction (taken by
its authors from LEDA) and its distance: M_B at the SPARC distance = ABSBTC +
5 log10(DIST_MPC/D), and B_minus_36 = M_B - M_3.6 as defined before. B_minus_V is
dropped: no homogeneous source of it is in reach.
(e') The nearby-galaxy catalogue as before, with the NED position in place of the
HyperLEDA position.
Noted from the first run, no change of rule: the orbits come from the latest version
of the Zenodo record (14732612, file share_v2.zip); 39 dwarfs match by position
within the 0.5 degree of the rule (largest offset 20 arcminutes, Bootes III) with
names agreeing, 37 of them carry an orbit.

2026-12-12, outcome of the second look (table run 19:33:44 UTC, after the matching
run of 19:31:15 UTC; every number of the first block unchanged; 6 of 6 checks).
Coverage in the first and in the locked half: angular size 75 and 74; field of the
surroundings 45 and 46; B_minus_36 61 and 55; log_ssfr 60 and 54; delta_ms 52 and 48;
nuv_minus_w1 54 and 50; log_w3_w1 56 and 50; the tidal indices 26 and 27;
fuv_minus_b 24 and 26; orbits for 16 and 21 dwarfs. NED resolved all 149 names. A
reading of the matching script found two departures from the letter of the rules,
both without effect on their intent: a name to which NED gives two PGC numbers is
treated like one with none and matched by position (three names; one match, UGC04325,
whose z0MGS number is among its NED numbers), and a guard against two names resolving
to one object, which never fired. Ten W3 fluxes are measured at or below zero and
give no logarithm. Every new column was recomputed independently for seven disks and
three dwarfs and agrees with the table.

The second block made 52 looks, 168 in all; by chance alone about 8 of them fall
below p = 0.05 and between one and two below 0.01. On the first half:
(1) The less isolated a disk, the lower its level: tidal index theta1 at fixed V
-0.51 (p 0.008, 26 galaxies), theta5 -0.50 (p 0.011), the field of the surroundings
-0.35 (p 0.020, 45 galaxies; -0.28, p 0.065, at fixed V). The sign is that of an
external-field effect, which Chae et al. report in this sample, and also that of
halos cut back by tides.
(2) The more active a disk, the lower its level at fixed V: log_w3_w1 -0.36
(p 0.006, 56 galaxies). The reading at hand is a mass-to-light ratio at 3.6 micron
that is lower in active galaxies than the fixed 0.5 used here.
(3) The shape follows none of the new columns (smallest p 0.04).
(4) The dwarfs' need does not follow the pericentre, with or without the LMC (rank
correlations -0.01 to +0.03, and +0.13 to +0.27 at fixed M_V; 16 dwarfs). The first
half gives no support to closer passages as the reason for a larger need; 16 objects
cannot exclude it.

Admissibility. The field of the surroundings is NOT admitted as a candidate: stages
6H to 6J (July) fitted the whole sample with those fields and found that they improve
the fits, and an ordering claimed inside the sample was later withdrawn (correction
14), so the locked half is not blind to it. The tidal indices were never read against
the sky here (stages 10I and 10K stopped at their power checks) and are admitted.

Candidates: none committed. Two are proposed to the author, who decides: disks, the
level, theta1, falling, V held fixed (27 galaxies in the locked half; it passes only
at about -0.47 or stronger); disks, the level, log_w3_w1, falling, V held fixed
(50 galaxies; -0.34 or stronger).

2026-12-12, the candidates of the first locked test, committed alone and pushed
before the second script exists. The author's decision on the two proposed: "Go for
all."

Candidate 1. Disks; the LEVEL; against theta1, the tidal index Ti1 of the Updated
Nearby Galaxy Catalog; FALLING (the less isolated, the lower the level); V held fixed.
Candidate 2. Disks; the LEVEL; against log_w3_w1, the logarithm of the W3 over the W1
flux of z0MGS; FALLING (the more active, the lower the level); V held fixed.

The test, section 7 to the letter. Objects: the disks of the LOCKED half that carry
the property (27 for candidate 1, 50 for candidate 2). Statistic: that of section 6
with the control held fixed, computed exactly as for the first half (ranks of the
property and of the level, each replaced by its residuals from an unweighted
least-squares line on the ranks of V; the correlation of the two sets of residuals).
p: one-sided in the stated direction, from 10,000 random reorderings of the level
residuals with a generator of its own (seed 1214), p = (k + 1)/10,001 with k the
number of reorderings whose correlation is at or below the one observed. CONFIRMED if
p < 0.05/6 = 0.00833, NOT CONFIRMED otherwise. Before the locked half is touched the
script must reproduce, with the same function on the first half, the two correlations
printed in data/object_table.txt (-0.512 and -0.363); if it does not, it stops.
The script calcs/object_locked.py prints, for each candidate, the number of objects,
the correlation, p and the verdict, to data/object_locked.txt, and nothing else: no
level of a locked galaxy is printed or written. It is run once.

What the outcomes mean. CONFIRMED is not a result: it is the reason for a test on a
sample not yet looked at (PROBES, arXiv:2209.09912, is the one in view) and for a
statement, written before that test, of what the candidate implies for the outer
clusters and the wide pairs. NOT CONFIRMED leaves a lead of the first half and no
more: with 27 galaxies candidate 1 passes only at about -0.47 or stronger, with 50
candidate 2 at about -0.34, so a failure does not show that the trend is absent.
Forecast, from the sizes and from how often a first-half lead of this strength is
real: candidate 1 CONFIRMED 0.11, candidate 2 CONFIRMED 0.20. This spends two of the
six tests; four remain. Moves no credence either way.

2026-12-12, outcome of the first locked test (single run 19:51:41 UTC; the
candidates were committed at 19:49:39 UTC and pushed at 19:49:41, before
calcs/object_locked.py was written; a second reader read the script before the run,
and on that reading the one-sided reordering was first run on the first half, where
it gives 0.0034 and 0.0031, about half the two-sided values printed there; 6 of 6
checks; both candidates draw in turn from the one generator of seed 1214).

Candidate 1, the level against the tidal index at fixed V: locked half, 27 galaxies,
rank correlation -0.014, one-sided p 0.47: NOT CONFIRMED. The first half had -0.512.
The trend is absent in the locked half; the first-half value was, for the most part,
the luck of 168 looks.

Candidate 2, the level against the W3 over W1 flux at fixed V: locked half, 50
galaxies, rank correlation -0.329, one-sided p 0.0104 against the limit of 0.00833:
NOT CONFIRMED, by a narrow margin. The first half had -0.363: the locked half repeats
the trend at nearly the same strength and misses the mark set for it.

By section 7 neither is confirmed; no test on an unread sample follows from this
file and no statement about the clusters and the pairs is due. Two of the six tests
are spent, four remain. Outside the rules, said once: candidate 2 failed a mark that
is strict because six tests share one error budget; taken alone, its locked-half p of
0.010 is evidence at about the one-in-a-hundred level that more active disks sit
lower at equal speed, which is what a mass-to-light ratio at 3.6 micron below the
fixed 0.5 in active galaxies would give. Whether that is worth a registered test of
its own (on PROBES, or as a colour-dependent mass-to-light ratio in the fits of paper
2) is the author's decision. The forecasts for CONFIRMED were 0.11 and 0.20. Moves no
credence.

2026-12-13, looks outside the family, and the mass-to-light check, written before
its column is downloaded and before any of its fits is run.

Looks 169 to 172 (first half; run of this morning, blocks 1 and 2 unchanged). The
level of a disk at equal speed is, in effect, how far the disk lies from the baryonic
Tully-Fisher relation, and it falls with luminosity at equal speed by construction.
Is candidate 2's trend more than that? W3 over W1 rises with luminosity at equal
speed only weakly (+0.23 on the 56 disks of the first half, +0.22 on all 106 that
carry it), which by itself would give the level a trend of -0.16; the level against
W3 over W1 at equal speed AND equal luminosity is still -0.29 (p 0.03). So the trend
is not the built-in one alone. The same look for the NUV-W1 colour leaves nothing
(-0.07), for the specific star formation rate -0.22 (p 0.09), for the distance from
the main sequence -0.10.

Why a check and not a new sample. The reading of candidate 2, a mass-to-light ratio
that is lower in active disks, is not new: the z0MGS table carries for each galaxy a
W1 mass-to-light ratio (column MTOL, "Method used to determine MTOL, see Leroy et al.
(2019)" in its column description), and the fits of this program have always taken
0.5 for every disk. Taken now: MTOL and METHOD_MTOL from the z0MGS table at IRSA, for
the disks whose PGC number is recorded in data/object_round2.csv.

Part 1, first half only, a look outside the family. The level recomputed with each
disk's stellar disk term multiplied by MTOL/0.5, against log_w3_w1 at equal speed,
beside the -0.363 it has with the fixed 0.5. Stated in advance: if the published
ratio is the reason for the trend, the correlation moves at least half of the way to
zero (to -0.18 or weaker).

Part 2, a refit of the whole sample with the August instrument unchanged (the lines
of calcs/stage8y_pressure.py executed up to its checks: free a0, one free disk
factor, scatter, the dial). On the disks that carry MTOL: the fit with the disk term
as it is, against the fit with each galaxy's disk term multiplied by its MTOL over
the median MTOL of these disks. Same points, same number of free parameters. Printed
for all these disks, and for the gas-dominated and the disk-dominated among them: the
dial, a0, the disk factor, the scatter, and -2 ln L at the lowest point of the dial's
profile. Control: the same refit with the MTOL values dealt at random among the
galaxies, 20 times (seed 1216). Marks: the published ratio HELPS if -2 ln L of all
these disks falls by at least 10 and by more than in at least 19 of the 20 random
dealings; it HURTS if -2 ln L rises by at least 10; otherwise NO DIFFERENCE.
Forecast: HELPS 0.45, NO DIFFERENCE 0.40, HURTS 0.15. Check before any new number: the
profile written for this script returns the August dials of the two classes.

The lock. Part 2 is not a locked test and spends none of the four that remain. It is
a fit of the whole sample, as every fit of the program before the table was; the
rotation curves of the locked disks enter it; it prints fit parameters and
likelihoods and never a measure of a single galaxy. Because it shows in the aggregate
how the residuals of locked disks run with a quantity tied to star formation, no
candidate on star formation, colour, activity or mass-to-light ratio is admitted on
the locked half from now on.

What the outcomes mean. HELPS: a fixed 0.5 is the wrong choice for fits that compare
disks of different activity, and the shifts of a0 and of the dial printed here say
how far the program's numbers could move; what is done about the papers is the
author's decision. Otherwise the published ratio does not improve these fits and
candidate 2 stays a near miss without an explanation. Moves no credence.

2026-12-13, outcome of the mass-to-light check (run 09:35:29 UTC, 17 seconds; the
plan was committed at 09:34:03 UTC and pushed, the column downloaded at 09:34:12),
and one extension, written before the extension is run. 114 of the 149 disks carry
the published ratio (60 in the first half, 54 in the locked half); it runs from 0.20
to 0.50 with a median of 0.354.
Part 1 (first half, 55 disks): the level against log_w3_w1 at equal speed is -0.360
with 0.5 for all and -0.137 (p 0.31) with the published ratio (look 173): the trend
moves more than half of the way to zero, as stated in advance for the case that the
ratio is its reason. Look 174, added to the plan's one: the level with 0.5 against
the published ratio itself at equal speed, +0.07 (p 0.61, 60 disks).
Part 2 (all 114 disks, fit parameters only): with 0.5 for all the instrument gives a
dial of +1.173, a0 = 1.11e-10 m/s2, a disk factor of 1.07, a scatter of 0.054 and
-2 ln L = -9665.22; with each disk term multiplied by its published ratio over the
median, +1.022, 1.11e-10, 1.08, 0.054 and -9617.88. The published ratio makes the
fit WORSE by 47.3; by the marks it HURTS (forecast 0.15). The ratios dealt at random
among the galaxies make it worse by 33 to 391 (median 213), and the real assignment
does better than 18 of the 20 dealings. The classes: gas-dominated (22) dial -1.136
with 0.5 and -0.843 with the published ratio, disk-dominated (92) +1.500 at the edge
and +1.281; -2 ln L is worse in both (by 16 and by 20).
Reading. The published ratio removes the one trend it was brought in for and costs
more elsewhere: these rotation curves prefer one mass-to-light ratio for all disks to
the published one that follows activity over a range of 0.2 to 0.5. That the
scatter of such relations is smallest for a nearly constant ratio at 3.6 micron is
the position of the SPARC authors (from memory; not re-read today). Candidate 2
stays a near miss without a confirmed reason.

Extension, before it is run: is a weaker dependence better than none? The disk term
multiplied by (MTOL/median)^k for k = -0.5, -0.25, 0.25, 0.5, 0.75, beside k = 0
(0.5 for all) and k = 1 (the published ratio), all 114 disks, the same instrument,
-2 ln L at the lowest point of the profile. Mark: A WEAKER DEPENDENCE HELPS if some k
lowers -2 ln L by at least 10 below its value at k = 0 and by more than in at least
19 of 20 random dealings at that k (seed 1218); otherwise NONE HELPS. Forecast:
HELPS 0.25. Fit parameters and likelihoods only, as in part 2.

2026-12-13, outcome of the extension (run 09:37:05 UTC, 33 seconds; its plan was
committed at 09:36:41 UTC and pushed; parts 1 and 2 unchanged; 2 of 2 checks). Change
of -2 ln L against 0.5 for all, for the exponents k = -0.5, -0.25, +0.25, +0.5,
+0.75, +1: +79.6, +31.4, -14.0, -11.5, +9.0, +47.3. The profile has its lowest point
near k = 0.3, a third of the published strength and in its direction; the opposite
direction is clearly worse. The best exponent, +0.25, gains 14.0, but dealing the
ratios at random at that exponent changes -2 ln L by -30.8 to +66.0 (median +21.3)
and the real assignment does better than only 15 of the 20 dealings. By the mark:
NONE HELPS (forecast for HELPS 0.25). Across all exponents a0 stays between 1.10e-10
and 1.15e-10 m/s2 and the dial between +1.02 and +1.27.
Reading. These rotation curves reject the published dependence at its full strength
and its opposite, and cannot tell a dependence a third as strong from none. The fixed
0.5 of the program's fits is not shown to be wrong, and a0 does not depend on the
choice at the level of a few percent. Candidate 2 remains what the locked test made
it: not confirmed. Nothing further is planned on it here. Moves no credence.

2026-12-13, a third measure for the disks and a look at the first half, written before
its script exists (the author's go, on the outcome of the tenth note of Addendum 4 of
PAPER4-SEED.md: look at the gas-dominated galaxies of 66 to 163 km/s one by one). The
question: when each galaxy has its own stellar disk factor, which galaxies ask for a
heavy disk, and what do they share. The rule of section 4 binds: a galaxy's own factor
is a measure of that galaxy, so it is computed, printed and stored for the FIRST half
only. The fits of the ninth and tenth notes used both halves in aggregate (parameters
of a set, likelihoods, counts); none printed a value of a single galaxy. The offer made
to the author named all 19 galaxies of the middle band; it overlooked the lock, and
only the galaxies of the first half are looked at one by one.

The measure, OWN. With the acceleration scale held at 1.2e-10 m/s2 and the function
fixed, each galaxy's stellar disk term is multiplied by 10^delta, delta on the grid of
calcs/seed_bands2.py (-0.90 to +0.90 in steps of 0.06) under the penalty (delta/0.3)^2
around the catalogue's value, with the galaxy's vertical offset marginalised as in the
August instrument. The intrinsic scatter is the one fitted on the whole kind
(gas-dominated 38, disk-dominated 111; both halves in aggregate, a parameter of the
set) with every galaxy's delta profiled. OWN = the delta at the minimum (a parabola
through the lowest three grid values); GAIN = the fall of -2 ln L, penalty included,
from delta = 0 to the lowest grid value. Two versions: OWN0 with the standard function
(dial 0), which enters the looks, because the class fit of the tenth note with a factor
for each galaxy sits near it (-0.21); and OWN1 with our function (dial 1), printed
beside it with the rank correlation of the two.

Two new properties, computed for every disk from the rotation-curve files (properties,
both halves, with the balance): GAS_OUT, the share of a galaxy's points at which the
gas pulls outward (the catalogue's gas term is negative there: a central depression of
the atomic gas); PTS_2RD, the number of points inside two disk scale lengths.

The looks (first half; 10,000 reorderings, seed 1214; numbered on from 172).
(I) Inside the family of section 6: OWN0 against every numeric property of rounds 1
and 2 and the two new ones, plain and at fixed V, and against the three two-valued
properties. MECHANICAL, as for the level: the thirteen pairs of the first dated
addition, B - [3.6] and the angular size. KNOWN, not admissible as candidates: gas
share, gas-dominated or not, and V.
(II) Outside the family, inside the gas-dominated disks of the first half only, ten
properties, with the direction each reading expects:
- unseen gas that follows the starlight (molecular gas, which the catalogue leaves
  out, filling the central depression of the atomic gas): OWN0 rises with GAS_OUT,
  with the W3 over W1 flux (activity) and with the central surface brightness of the
  disk;
- the author's question on distances: OWN0 higher with a flow distance; and against
  the distance itself;
- resolution: OWN0 against the angular size and against PTS_2RD (blurring lowers the
  inner speeds, so a poorly resolved galaxy should ask for a LIGHTER disk);
- geometry and data: inclination, quality flag, Hubble type.
(III) The gas-dominated disks of the first half one by one, ordered by V: speed, kind
of distance, distance, inclination, quality flag, type, points, PTS_2RD, GAS_OUT,
gas-to-star ratio, OWN0 and OWN1 as factors, each with its GAIN.

Marks. A look STANDS OUT if its p is below 0.05 divided by the number of looks of this
addition that are neither MECHANICAL nor KNOWN (the number is printed); it is A LEAD if
p < 0.01. With about 80 looks one lead is expected by chance. A look that stands out is
reported to the author as a possible candidate; none is committed here and no locked
test is spent (four of six remain; a candidate is the author's call, in a commit of
its own before any test). Checks before any look: the halves equal those of
data/object_table.csv; the copy of the likelihood equals that of calcs/seed_bands2.py
on each whole kind (the total, and every galaxy's lowest grid value by position); the
total of a whole kind equals the sum of its two halves (only the difference is
printed); no OWN exists for a locked disk.

Forecasts. Nothing stands out: 0.70. One of the three looks for unseen gas a lead in
the expected direction: 0.25. Flow distances higher at p < 0.05 in (II): 0.20. One of
the two looks on resolution a lead: 0.20. What the outcomes would mean: a look that
stands out names what the heavy-disk galaxies share and is worth a locked test;
nothing standing out leaves the demand unexplained by these columns, on a half sample
that can only see strong dependences (the smallest rank correlation that reaches
p = 0.05 is printed). Script: calcs/object_own.py -> data/object_own.txt and
data/object_own.csv (first half only). Compute: the processor, about one minute.
Moves no credence; nothing in paper 2 is edited.

2026-12-13, outcome of the third measure (run 19:35:32 UTC, 4 seconds against the one
minute announced; its plan was committed at 19:28:07 UTC and pushed; 19 of 19 checks;
calcs/object_own.py, data/object_own.txt, data/object_own.csv). Departures from the
plan, all made before the run: the copy of the likelihood was checked against
calcs/seed_bands2.py on the first half of each kind and not on the whole kind, so that
the new code extracts no value of a locked disk even in memory (it agrees to the last
digit, and the whole kind equals the sum of its halves to 2e-12); the marks MECHANICAL
and KNOWN were carried into part (II), so the surface brightness, the distance, the
angular size and the inclination cannot stand out there; the flow distance was looked
at three times in (II) (the rank correlation plain and at fixed V, and the difference
of the medians, which is the one set against the forecast); V is marked KNOWN. First
half: 75 disks, 20 gas-dominated (10 slow, at or below 66.2 km/s, and 10 in the middle
band) and 55 disk-dominated.

The measure. The scatter fitted on the whole kind at the standard function is 0.030
dex (gas-dominated) and 0.042 (disk-dominated). OWN0 and OWN1 rank alike (+0.92). Own
factor of the first half, median and number above twice the catalogue's disk, at the
standard function (at our function in brackets): gas-dominated slow 0.69 (0.59), 2
(1) of 10; gas-dominated middle 3.42 (3.00), 9 (8) of 10; disk-dominated slow 0.68
(0.60), 0 of 3; disk-dominated middle 1.11 (0.88), 3 (1) of 31; disk-dominated fast
1.57 (1.11), 6 (4) of 21.

By the marks: NOTHING STANDS OUT (forecast 0.70) among 83 looks (numbers 173 to 255; 43
neither MECHANICAL nor KNOWN; the line was p < 0.00116). Six leads (p < 0.01), every
one of them MECHANICAL or KNOWN: the median acceleration at fixed V (-0.39, p 0.0011),
gas-dominated or not (+0.28 dex, p 0.0017), the gas share at fixed V (+0.35, p
0.0022), the distance inside the gas-dominated disks (+0.62, p 0.0047; at fixed V
+0.41, p 0.074), the last radius in scale lengths (+0.32, p 0.0055), the gas-to-star
ratio at fixed V (+0.31, p 0.0073). The smallest p among the other looks: the range of
acceleration (+0.29, p 0.012), the two tidal indices at fixed V (-0.47 and -0.45, p
0.015 and 0.022, 26 disks; the level against the first of them was candidate 1 and
was not confirmed on the locked half), the quality flag (-0.25, p 0.028). The three
forecasts on the readings all read NO. Unseen gas: GAS_OUT +0.14 (p 0.70), W3 over W1
+0.10 (p 0.79, 10 disks), surface brightness -0.08 (p 0.74). Flow distances:
difference of the medians +0.62 dex (p 0.062; 11 against 9); rank correlation at fixed
V +0.26 (p 0.28). Resolution: angular size -0.43 (p 0.058), points inside two scale
lengths +0.42 (p 0.071). GAS_OUT is zero for 19 of the 20 gas-dominated disks of the
first half. The sample keeps a point only where the Newtonian pull of gas, disk and
bulge together is positive (calcs/stage8y_pressure.py), and how many points with an
outward pull of the gas that rule removed in these galaxies was not counted; this look
therefore says little about a central depression of the gas, and the reading of unseen
gas is not tested by it.

One by one (part III of the output). In the middle band of the first half 9 of the 10
gas-dominated disks ask for more than twice the catalogue's disk, each with a gain of
26 to 151 in -2 ln L: UGC05716 3.0, UGC00731 (at the end of the grid), UGC08490 2.8,
UGC06446 4.0, NGC2915 5.5, UGC06667 6.1, UGC12732 3.0, UGC00128 6.6, NGC0289 2.6. The
tenth, NGC1003, does not (0.8). The three whose distances do not come from the flow
model (UGC08490, NGC2915, and UGC06667 at the distance of the Ursa Major cluster) ask
as the six with flow distances do. In the slow band seven of ten are indifferent
(gain below 4), two ask for a lighter disk (DDO154 0.28, NGC3109 0.26; gains 17 and
13) and one for a much heavier one (UGC05764, at the end of the grid, gain 40).
Against the angular size the lean is the opposite of what blurring would give: the
galaxy that is smaller on the sky asks for the heavier disk.

Reading. No column of the table names what the heavy-disk galaxies share, on a half
sample in which, inside the gas-dominated disks, a rank correlation below about 0.45
does not even reach p = 0.05. What the one-by-one table shows instead is that inside
the middle band of this half there is little to share: nine of ten ask, and the kind
of distance makes no visible difference there. The lean toward flow distances in the
tenth outcome of PAPER4-SEED.md is then, in this half, the speed band over again: 7 of
the 11 flow-distance disks are in the middle band and 3 of the 9 others. A stellar
factor is not a fair unit between the kinds: where the gas outweighs the stars, a
given amount of extra mass needs a larger factor on the stars (the MECHANICAL lead on
the gas-to-star ratio says so), and the own factor mixes the level of a galaxy with
the shape of its curve, because the vertical offset is free only within the quoted
errors.

Not explained, and a matter of the lock. The tenth outcome printed, for the 19
gas-dominated disks of the middle band of both halves together, 10 above twice the
catalogue's disk with the set's factor at 1 (15 with it free). That fit is not this
one (its dial is the set's own, +0.18, and its scatter is fitted on the 19), but if
the nine found here are among its ten, the count of both halves and the count of this
half leave very few for the nine disks of the locked half, a split that an even
dealing would rarely give (the chance is printed with addition 3). A count over both halves and a
count over the first half give a count over the locked half by subtraction; this was
not foreseen when the tenth note printed its counts. Nothing of the locked half is
computed to resolve it. "Nine of ten" is therefore a statement about the first half
and is not carried over to the class.

Three additions, declared here before they are run (calcs/object_own.py, mode "added",
first half only; data/object_own_added.txt). (1) Shape or level: OWN recomputed with
every galaxy's vertical offset free under a width of 1 dex, as in run A of the tenth
note, the scatter of each kind refitted. Mark, on the 10 gas-dominated disks of the
middle band at the standard function: A DEMAND OF SHAPE if at least 7 are above twice
the catalogue's disk; OF LEVEL if at most 3; MIXED otherwise. Forecast: shape 0.55,
mixed 0.30, level 0.15. (2) In units of all the baryons: B = (G + own factor)/(G + 1),
with G the catalogue's gas-to-star mass ratio, is the factor by which the galaxy's
baryonic mass would grow, and U = (own factor - 1)/G is the extra mass in units of the
catalogue's gas mass, to be set beside published ratios of molecular to atomic gas.
The two kinds are compared inside the middle band by the difference of the medians of
log B (10,000 reorderings, seed 1215; looks 256 to 259, marked KNOWN: this is the
anomaly of paper 2's section 8 over again and cannot be a candidate). The band is not
one speed (median V 83.7 km/s for the gas-dominated disks of the first half, 110.6 for
the disk-dominated). Mark: KIND INSIDE THE BAND if p < 0.05 with the gas-dominated
higher under both vertical widths at the standard function; otherwise NOT SHOWN.
Forecast 0.65. (3) The first-half disks of the gas-dominated middle band in the
setting of the tenth note's fit of that band (the dial and the scatter from the 19 of
both halves in aggregate, a0 held, the set's factor at 1): the number above twice the
catalogue's disk. No mark; forecast: 8 to 10 of 10 with 0.8. Moves no credence; no
candidate is committed; four of six locked tests remain.

2026-12-13, outcome of the three additions (run 20:05:00 UTC, 5 seconds; they were
declared in the outcome above, committed at 20:04:57 UTC and pushed; 12 of 12 checks;
calcs/object_own.py in mode "added", data/object_own_added.txt; first half only).

(1) Shape or level. With every galaxy's vertical offset free under a width of 1 dex,
9 of the 10 gas-dominated disks of the middle band are still above twice the
catalogue's disk at the standard function (median own factor 3.13 against 3.42 with
the quoted errors) and 9 of 10 at our function (2.78). By the mark: A DEMAND OF SHAPE
(forecast 0.55). Seven of the nine stay where they were or rise a little (UGC00128
reaches the end of the grid); NGC2915 falls from 5.5 to 3.2 (its gain from 38 to 9)
and UGC06667 from 6.1 to 4.6 (34 to 17); NGC1003 stays at 0.8. In
the slow band the two light disks and the heavy one stay as they were (DDO154 0.29,
NGC3109 0.18, UGC05764 at the end of the grid).

(2) In units of all the baryons. Median B, the factor on the baryonic mass, with the
quoted errors, at the standard function (at our function in brackets): gas-dominated
middle 1.63 (1.45); disk-dominated middle 1.06 (0.94); disk-dominated fast 1.48
(1.10); gas-dominated slow 0.95 (0.94). Inside the middle band the gas-dominated
disks ask for more: difference of the medians of log B +0.19 dex at the standard
function (p 0.0003; look 256) and at our function (p 0.0001; 257); with the vertical
offset free, +0.19 (p 0.016; 258) and +0.16 (p 0.016; 259). By the mark: KIND INSIDE
THE BAND (forecast 0.65). The looks are KNOWN: this is the anomaly of paper 2's
section 8 in another measure, in the first half, and it cannot be a candidate; the
band is not one speed (median V 83.7 against 110.6 km/s). U, the extra mass in units
of the catalogue's gas mass, runs for the nine heavy disks from 0.34 to 3.4 (UGC12732
0.34, UGC05716 0.40, UGC00731 0.47 at the end of the grid, UGC06446 0.79, UGC08490
0.98, NGC0289 1.55, NGC2915 2.1, UGC06667 3.3, UGC00128 3.4), median of the ten 0.89;
nine of ten are above 0.27, the largest median ratio of molecular to atomic gas
quoted from the surveys in PAPER4-SEED.md.

(3) The tenth note's fit. In the setting of that fit (the 19 of both halves fix the
dial, +0.18, read on its grid value +0.25 as the tenth note did, and the scatter,
0.022 dex; the check that the fit comes back passes), 9
of the 10 first-half disks are above twice the catalogue's disk. With the 10 of 19
that the tenth outcome printed, one is left for the nine disks of the locked half. An
even dealing of ten such disks among the 19 puts nine or more into the first half
with a chance of 0.0010.

The two halves inside this band, properties only (calcs/object_own_balance.py,
data/object_own_balance.txt; written and first run at 20:05:51 UTC, after (3) was
seen; medians and counts, as section 4 allows; no measure of any disk is read; the
first version also printed the smallest and largest value of each property, which
section 4 does not provide for, and the version committed prints medians and counts
only). First half against locked half: points per galaxy, median 18.5 against 5;
range of log acceleration 0.63 against 0.27 dex; last radius 9.8 against 5.5 disk
scale lengths; quality flag 1 for 7 of 10 against 4 of 9; median V 83.7 against 83.6
km/s; flow distances 7 against 8; gas-to-star ratio 2.2 against 3.3.

Reading. The dealing by digest gave the first half the better-measured galaxies of
this band. A disk with five points over a quarter of a dex may have too little to set
against the penalty, so "one of nine" in the locked half may say that few of them can
ask and not that they would not. That is not shown: UGC06667 asks strongly with 8
points, and the penalty for twice the catalogue's disk is only 1.0 in -2 ln L. It
could be tested without touching the locked half, by thinning the curves of the first
half to the locked half's numbers of points; that is not done here. What stands: of
the ten gas-dominated disks of the band that the first half holds, nine ask for a
heavy disk, as a demand of the shape of the curve; for the class the count remains
the tenth outcome's 10 of 19. What the heavy-disk galaxies share is, as far as this
table can see, the speed band; that they also share enough data is a reading. No
candidate is committed; four of six locked tests remain. Moves no credence.

2026-12-14, thinning the curves of the first half, written before the script it names
exists (clock 06:05 UTC; committed alone and pushed before anything is run). The
author's go: "Do it all if possible", to the three options of the report of the night
(the thinning check, a search for published molecular-gas and bar data on the ten
disks by name, the wording of paper 2's section 8).

The question. In the setting of the tenth note's fit, 9 of the 10 gas-dominated disks
of the band 66 to 163 km/s in the first half take more than twice the catalogue's
disk, and the counts already printed leave 1 of 9 for the locked half. The balance of
the halves showed that the locked nine have fewer points (median 5 against 18.5) over
a shorter reach (last radius 5.5 against 9.8 disk scale lengths; range of log
acceleration 0.27 against 0.63 dex). Would the ten of the first half still ask if
they had no more data than that?

What is computed. Only the ten first-half disks named in the outcome above, from the
points of their own curves, and from the locked half only two medians of properties
that are already printed (5 points; last radius 5.502 scale lengths, read again from
data/object_table.csv as the median of the nine). No measure of a locked disk is
computed. The three settings are those on record, each computed again as it was and
checked to come back before anything is thinned: (a) the tenth note's fit of the band
(the 19 in aggregate give the dial, read on its grid value +0.25, and the scatter,
0.0221 dex); (b) the standard function with the scatter of the kind (0.0298); (c) our
function (0.0314). In all three a0 is held at 1.2e-10, the set's factor is 1, and a
galaxy's own disk factor is found on the grid of 31 values with the penalty
(delta/0.3)^2, by the functions of calcs/object_own.py, which the new script imports.
A thinned curve "asks" when the lowest grid value of its own factor is above 2, the
count the tenth note used.

The thinnings (script calcs/object_thin.py, output data/object_thin.txt; seed 1215;
2,000 draws for each galaxy and each n where the draw is random):
  T   the points inside 5.502 disk scale lengths (the innermost n if fewer than n lie
      inside), then n of them at random without replacement;
  R   n of all the points of the curve at random without replacement;
  E   n points spread evenly by rank along the whole curve (one curve, no draw);
  T2  as T with the error of every point doubled (a sensitivity: the errors of the
      locked half are not in the table and nothing is matched here).
A curve with no more than n points is kept whole. n runs over 3, 4, 5, 6, 8, 10 and
12, so that the dependence on depth is printed with the answer. For each thinning and
each n: the share of draws that ask, galaxy by galaxy, and f, the mean of the ten
shares; the medians over the draws of the range of log acceleration and of the last
radius in scale lengths, to show how near the thinned curves come to the locked
half's medians; and the chance that nine disks which each ask with probability f
show at most one, (1-f)^9 + 9 f (1-f)^8.

Check at the identity point. With every point kept the script must return the own
factors of data/object_own.csv for the ten (to 6e-5 dex, settings (b) and (c)) and 9
of 10 above twice in setting (a). A failed check stops the run.

The line, fixed now, read in setting (a) at n = 5, on T and on R together:
  DATA DEPTH IS ENOUGH if f is at most 0.35 in both (the chance of at most one in
  nine is then at least 0.12);
  DATA DEPTH IS NOT ENOUGH if f is at least 0.60 in both (the chance is then at most
  0.004);
  UNDECIDED otherwise.
Settings (b) and (c), E, T2 and the other n are printed and decide nothing.

Forecast: NOT ENOUGH 0.55, UNDECIDED 0.35, ENOUGH 0.10. The reason: the gains of the
nine were 26 to 151 in -2 ln L over a median of 18.5 points, so five points should
still outweigh a penalty of 1.0 to 1.4 for most of them; four of the nine sit between
2.5 and 3.0 at the standard function and may fall below 2 once the penalty weighs
more.

What each outcome would mean. ENOUGH: "one of nine" in the locked half says nothing
about those disks, and the statement for the class is the first half's (nine of ten
among those with enough data). NOT ENOUGH: the number and the reach of the points do
not explain the difference between the halves; what remains is chance (0.0010 for the
dealing) or a difference that this thinning does not imitate (the locked nine hold
more gas for their stars, 3.3 against 2.2, a fainter disk, and fewer curves of the
best quality flag, 4 of 9 against 7 of 10), and the statement for the class stays 10
of 19. Neither outcome is a candidate for the locked half (the demand is the KNOWN
anomaly of section 8 in another measure), no locked test is spent (four of six
remain), and no credence moves. Compute: seconds on the processor.

2026-12-14, outcome of the thinning (run 06:11:21 UTC, after the plan above was
committed at 06:05:59 UTC and pushed; script calcs/object_thin.py, output
data/object_thin.txt; 11 of 11 checks pass). A second reader read the script against
the plan before the run and found nothing to fix; two checks it proposed (a stack of
two copies of a curve, the doubled errors) and a count of curves with every grid
value refused (none) were added before the run. A third reader checked this text
against the output; its corrections are in.

By the line: UNDECIDED. In the setting of the tenth note's fit, with five points to a
curve, the mean share of thinned curves that still take more than twice the
catalogue's disk is 0.58 under T (five points from inside 5.5 disk scale lengths)
and 0.77 under R (five points from the whole curve). The line asked for at least
0.60 in both for NOT ENOUGH and for at most 0.35 in both for ENOUGH; T is 0.02 short
of the upper line. The forecast gave NOT ENOUGH 0.55 and UNDECIDED 0.35.

What the numbers say beside the line. As an illustration, nine disks that each ask
with these shares show at most one with a chance of 0.0056 (T) and 0.0001 (R); with
the error of every point doubled as well (T2) the share is 0.48 and the chance
0.0265. The lowest mean share printed in this setting is 0.39 (T2 at three points),
against the 0.11 of one in nine. So fewer points and a shorter reach lower the
count, from nine of ten to about six of ten (T) or eight of ten (R). At the standard
function and at ours (settings (b) and (c), which decide nothing) the shares at five
points are 0.61 and 0.47 on T, 0.78 and 0.61 on R.

Number of points and reach, both sizes. Spread over the whole curve, the share falls
from 0.86 at twelve points to 0.77 at five and 0.60 at three (R); points spread
evenly by rank (E) give eight of ten from four points on, and five of ten at three.
Cutting the reach at five points costs 0.19 (0.77 to 0.58), nearly all of it from
two galaxies: UGC05716 and UGC12732, whose points inside 5.5 scale lengths (5 and 11
of them) give a share of 0.00, and which both ask once points beyond are added (the
rule takes the innermost n where fewer than n lie inside: UGC05716 asks at n = 8,
UGC12732 at n = 12). For these two the inner points alone do not show the demand;
outer points alone were not run. Under T at five points UGC00731, UGC06667 and
UGC00128 ask in every or nearly every draw (1.00, 1.00, 0.99), UGC06446 in 0.92,
UGC08490 in 0.71 and NGC0289 in 0.16. Three entries of T are not draws: UGC05716 at
five points is one curve (its five inner points); NGC2915 has one point inside 5.5
scale lengths, so its innermost five are kept whole, four of them beyond the cut,
and its 1.00 tests no short reach; UGC06667's whole curve of 8 points lies inside
1.5 scale lengths. UGC08490's ten inner points taken whole give 0.00 (T at n = 10),
though five of them drawn at random ask in 0.71 of the draws: it sits near the
threshold of 2. NGC0289 gives 0.00 under E at every n. NGC1003 asks in no thinning,
as with every point kept.

Caveats, from the reading of the script. The thinned curves keep the first half's
errors, quality flags and quoted vertical widths; the chance treats the nine as
alike, each with the mean share of the ten, and is an illustration only; the scatter
of each setting was fitted on the full curves, which favours asking; a random choice
of points is spaced differently from a sparsely observed curve. T at five points
gives curves with a median reach of 4.9 scale lengths and a median range of 0.39
dex, against 5.5 and 0.27 for the locked nine: a little shorter in radius and still
wider in acceleration. Differences from the wording of the plan: the medians printed
for the thinned curves are medians over the ten of each galaxy's median over its
draws; settings (b) and (c) are printed as the mean share only; the last radius of
the locked half comes from the rows the script builds, the same definition as the
table's; the locked half's median range (0.272 dex) is printed for comparison, a
property already on record.

Reading. The reading of the outcome above, that the locked nine may lack the data to
ask, is weakened and not removed: depth and reach account for a part of the
difference between the halves; whether for all of it, the line does not decide. If
not for all, what remains is the dealing (0.0010) or a difference that the thinning
does not imitate (the locked nine hold more gas for their stars, 3.3 against 2.2, a
fainter disk, and fewer curves of the best quality flag). The statement for the
class stays the tenth outcome's 10 of 19; the first half's nine of ten is not
carried over to the class by saying that the others lacked the data. No candidate is
committed; no locked test is spent, four of six remain; moves no credence.

2026-12-14, three readings and one count on the first half, written before any of them
is made (clock 10:30 UTC; committed alone and pushed first). The author's go: "Other
than that, let's continue", to the open items of the morning's report (a comparison
read of the kinematic remarks; halo fits of the nine).

The question. Nine of the ten gas-dominated disks of 66 to 163 km/s in the first half
take more than twice the catalogue's disk, and 3 of the 31 star-dominated disks of
that band do. The cause is unknown. Four things are looked up. In each, only galaxies
of the first half are read, by name, through a filter applied in code before anything
is shown; a slip is reported.

H. Does the demand stay when a dark halo is on offer? Li, Lelli, McGaugh and Schombert
2020 (arXiv:2001.10538) fitted halo profiles to the SPARC curves with the disk's
mass-to-light ratio free under a prior; Li et al. 2018 (arXiv:1803.00022) fitted the
radial acceleration relation with a prior of the same kind, and for eight of the nine
returned disks of 1.7 to 5 times the prior's centre. If the per-galaxy tables of the
2020 paper can be obtained (if not, this reading is not made, and fits of our own
would need their own plan): the disk's fitted mass-to-light ratio of each of the nine
under the NFW profile with that paper's cosmological priors. Which table and column
that is, and what prior the disk carries, is read from the paper and written into the
script before any row of a galaxy is read. The line: k, the number of the nine whose
disk under that fit is above 1.0 (twice the catalogue's 0.5, the count used so far).
k of 2 or fewer: a halo takes the demand over. k of 6 or more: the demand stays even
with a halo on offer. 3 to 5: undecided. Printed with it, without a line: the same
count under every other profile of the tables; the 2018 paper's values for the same
nine at the same threshold; the quality of each fit where the tables give one; and the
same counts for the other 32 first-half disks of the band (the 3 star-dominated ones
that ask shown apart from the 29 that do not). Forecast: takes
over 0.70, undecided 0.20, stays 0.10. Script calcs/object_halo_read.py, output
data/object_halo_read.txt.

K. Do the kinematic remarks single out the galaxies that ask? The morning's reading
had no comparison group. Sources: the two papers already read that carry a note on
each galaxy of a sample, Swaters et al. 2009 (arXiv:0901.4222) and Verheijen and
Sancisi 2001 (arXiv:astro-ph/0101404). Set: the 41 first-half disks of the band, both
kinds. A fresh reader is given the 41 names in alphabetical order, is not told which
of them ask, takes out the note of every name that has one and grades it by a rule
fixed here. A: the authors state doubt about the rotation curve or about a quantity
it rests on (the inclination, a strong warp, non-circular motion said to affect the
curve). B: an asymmetry or a disturbance is reported (lopsided, the two sides differ,
a bar, a mild warp, an interaction) with no stated doubt about the curve. 0: a note
with neither. The grades are set beside the asking only afterwards. The line, read on
the share graded A or B: if fewer than 4 of the 12 that ask or fewer than 8 of the 29
that do not have a note, too few to say; otherwise the remarks single the askers out
if their share is higher than the others' by 0.40 or more, do not if the difference
is 0.15 or less, undecided between. Forecast: too few 0.30, do not single out 0.40,
undecided 0.20, single out 0.10.

S. Could gas that forms stars at the ordinary rate be the mass? For the gas-dominated
askers with a star formation rate in the table (6 of the 9 have one; that count was
looked at before this line was written, the values were not): the extra disk mass
asked for, (factor - 1) x 0.5 x L[3.6] in the setting of the count (c1 = 0; c1 = 1/2
beside it), over the molecular mass that would keep the galaxy's star formation going
for the molecular depletion time of nearby disks, taken as 2 Gyr (Bigiel et al. 2008,
arXiv:0810.2541, and Leroy et al. 2008, arXiv:0810.2556; the published values are
checked and printed beside this one, which stays the line's whatever they are). Star
formation rate: z0MGS (Leroy et al. 2019) as matched in calcs/object_match.py, scaled
to the table's distance. The line: the ratio is 10 or more in at least 5 of the 6:
such gas cannot be the mass; 3 or less in at least 5 of the 6: it could; otherwise
undecided. Forecast: cannot 0.40, undecided 0.50, could 0.10. Script
calcs/object_sf_read.py, output data/object_sf_read.txt.

M. A reading with no line: what two papers that fitted galaxies of this kind say about
heavy disks, Swaters, Sanders and McGaugh 2010 (arXiv:1005.5456; fits of MOND to dwarf
and low-surface-brightness galaxies) and Swaters, Sancisi, van Albada and van der
Hulst 2011 (arXiv:1101.3120; maximum-disk fits of late-type dwarfs). Values are taken
for first-half names only.

What is not done. Nothing of the locked half is computed or read; no locked test is
spent and no candidate is committed, four of six remain. No paper is edited: the
author, today, asks that the papers be edited when something is found and not after
every check. Moves no credence. Compute: seconds.

2026-12-14, one more count for the block above, written before its script is run (clock
10:52 UTC; committed alone and pushed first; the script was drafted in the same minutes
and has not been run; the four readings H, K, S and M have come back and their outcome
is not yet written: it follows this addition).

T. Would the heavy disks agree with the mass that the speed asks for? In every law of
this family the outer speed fixes the total mass (far out, V^4 = G M a0), so mass added
to a disk shows in the outer curve as well as in the inner one. For each first-half
disk of the band: m = log10 of (0.5 L[3.6] + 1.33 MHI) / V^4, with V the speed column
of the table; the reference is the median of m over the 29 that do not ask; d_cat = m
minus the reference; d_heavy = the same with the galaxy's own disk factor (own0, the
committed value) in place of 1. Read on the medians over the nine. If the median d_cat
is -0.10 dex or lower and the median d_heavy is nearer to zero than it: the nine are
light for their speed and heavy disks mend it, hidden mass is a consistent reading. If
the median d_cat is within 0.10 dex of zero and the median d_heavy is +0.15 dex or
more: the nine hold the mass their speed asks for at the catalogue's weights and heavy
disks would make them too heavy; the curves ask for a shape and not for mass, and
under such a law hidden mass in the disk would have to come with a nearer distance.
Otherwise undecided. Printed beside, without a line: d_cat and d_heavy by name; how
many of the nine have |d_heavy| below |d_cat|; the spread of m among the 29 (half the
range from the 16th to the 84th percentile); the factor on the distance that would
undo each d_heavy (10 to the power -d_heavy/2, since both masses go as the distance
squared and the speed does not); the same medians with own1.

Known before this line was written: the factors on all the baryons that the heavy
disks imply are on record (data/object_own_added.txt: 1.29 to 3.11 for the nine,
median 1.64, which is +0.21 dex), and I had worked out by hand for two of the nine
(UGC 12732 and UGC 128) that the catalogue's masses sit near V^4 / (G a0). Forecast
with that knowledge: a shape and not mass 0.65, undecided 0.30, consistent 0.05.
Script calcs/object_mass_speed.py, output data/object_mass_speed.txt; first half only,
committed tables only, nothing of the locked half computed; compute: under a second.

2026-12-14, outcome of the three readings and the two counts (plans above: 72c7da0,
pushed 10:30 UTC, and bb9a62a, pushed 10:52 UTC; each reading and run below was made
after the plan that names it). First half only. Scripts and outputs:
calcs/object_halo_read.py, calcs/object_kin_read.py with data/object_kin_grades.csv,
calcs/object_sf_read.py, calcs/object_mass_speed.py, each with data/<same name>.txt. A
fresh checker read the four scripts and a first draft of this text; what it corrected
is carried below and is named where it changes a reading.

In short. By their lines: a halo takes the demand over (H), the remarks do not single
the askers out (K), undecided (S), a shape and not mass (T). Two of these are weaker
than their lines say: the line of K could not have read otherwise, and the line of T
holds in 0.61 of resamplings. What stands is small: the published halo fits do not
take the heavy disks, and gas that forms stars at the ordinary rate is short of the
extra mass 7.7 times or more in the six galaxies with a rate.

H. By the line: A HALO TAKES THE DEMAND OVER (k = 0 of the nine; forecast 0.70).
Source: Li, Lelli, McGaugh and Schombert 2020 (arXiv:2001.10538; ApJS 247, 31 by its
catalogue at VizieR, J/ApJS/247/31), table 1 from the VizieR mirror at CfA,
cross-checked against the authors' files on the SPARC site; Li et al. 2018 (A&A 615,
A3) from the table of the e-print and the site's copy. In both papers the disk carries
a prior centred on 0.5 at 3.6 micron with a width of 0.1 dex, distance and inclination
are fitted too under their own priors, and the tabulated values are posterior maxima;
under the cosmological priors the stellar mass is tied once more, through the relation
of stellar mass to halo mass. Under the NFW profile with the cosmological priors the
disks of the nine read 0.44 to 0.64 (median 0.51): they stay at the centre of their
prior, as do those of the 29 that do not ask (median 0.48). The mark of 1.0 is three
widths of the prior away, so k = 0 was close to given once a halo is free. Of the
twelve published halo fits (seven profiles, five of them under two sets of priors),
nine have none of the nine above 1.0 and three have 1, 2 and 1. In the 2018 fits of
the acceleration relation 5 of the nine are above 1.0 (median 1.04; one more reads
1.00). Of the 3 star-dominated disks that ask, none is above 1.0 under the line's fit
(1 and 2 of the 3 under two of the other fits); of the 29 that do not ask, none (at
most 2 in any fit).

Fit quality, without a line (reduced chi-squared). The two papers are not on one scale
(the 2018 number is computed on accelerations, the 2020 ones on velocities), and a
halo brings two or three more free numbers for each galaxy; what can be compared is,
inside each paper, the nine against the 29. In the 2018 fits the nine are the worse
fitted (median 4.02 against 2.49; six of the nine above 2, three at 1.00 or below).
Under the line's halo fit they are the better fitted (1.05 against 2.94; four of the
nine above 2). Over the twelve halo fits the medians run from 0.25 to 1.38 for the
nine and from 1.31 to 2.94 for the 29. Three of the nine are at 1.95 or more in every
halo fit (NGC 289, UGC 128, UGC 5716). That the 2018 fits are poor for the nine is the
demand seen a second time (the prior holds the disk back from what the curve would
take), not a second fact. In the 2018 fits the distances of the nine move by factors
of 0.71 to 1.32 and the inclinations by up to 16 degrees. A defect of the published
table: J/ApJS/247/31/table1 repeats the reduced chi-squared of the NFW fit with
cosmological priors in both Einasto fits (41 of 41 band disks); the Einasto qualities
above are from the authors' files, where they differ. What the reading says: with a
halo free, the curves stop pushing the disk against its prior. It does not say what
the disks weigh. The script was run four times by the helper who wrote it: the first
run gave the line's answer and already carried one block that the plan does not list
(fitted distances and inclinations); the later runs added the comparison with the
site's copies.

K. By the line: THE REMARKS DO NOT SINGLE THE ASKERS OUT (forecast 0.40); the line
could not have read otherwise, see below. The reader, not told which ask, found a
remark for 20 of the 41 names: 8 in the notes of Swaters et al. 2009 and 12 in
Verheijen and Sancisi 2001 (six of the 12 also have a row of numbers in the 2009
paper, as do five names counted as having no note). Askers with a remark: 6 of 12,
graded A or B 4 (0.67). Others: 14 of 29, graded A or B 12 (0.86). Difference -0.19.
Grade A alone: 1 of 6 against 4 of 14. Of the nine, 5 have a remark; 3 are graded A or
B and one A (UGC 8490).

What the line of K is worth. The text of the 2001 paper lacks the atlas pages that
carry its remarks; the grades from it rest on the marks of its Table 6 (warp,
asymmetry, interaction), whose columns the reader assigned by position, and those
marks grade nearly every galaxy B (2 of 3 askers, 9 of 9 others). With the others at
12 of 14, six askers of six would have given +0.14, still on the "do not" side: the
line as it was set had no room to single the askers out. On the notes of the 2009
paper alone it is 2 of 3 against 3 of 5, too few by the line's own first clause. With
every question mark raised by a step (NGC 4051 B?, UGC 7399 0?, UGC 12732 0?, and the
five names with only a row of numbers counted as notes graded 0) the shares are 5 of 6
and 13 of 19, difference +0.149. NGC 4010 and NGC 4138 are graded A by the rule's
clause on a strong warp; their authors do not call the curves doubtful. In plain
terms: the reading finds no sign that the remarks single the askers out, and it is too
thin to exclude it. The fault lies in the line and in the choice of the second source.
The twelfth note of PAPER4-SEED.md drew on further papers for NGC 2915 and UGC 6446;
this reading keeps to two papers so that askers and others are read alike.

S. By the line: UNDECIDED (forecast 0.50). The six with a rate (z0MGS, each matched by
its PGC number): the extra disk mass over the gas that would keep the star formation
going for 2 Gyr is 7.7, 8.5, 11.2, 21.0, 52.0 and 83.7; 10 or more in 4 of the 6 where
the line asks for 5, 3 or less in none. With c1 = 1/2: 4.3 to 69.6, 10 or more in 3.
With 1.9 Gyr the counts are the same. The catalogue's 0.20 dex on a rate moves the
count between 3 and 6, and the lowest ratio down to 4.9. The extra mass is 0.34 to 3.4
times the galaxy's catalogued gas (1.33 MHI). Context without a line: for their
starlight the askers form stars at the rate of the others (one catalogue disk mass is
6.8 depletion times of their star formation in the median, against 7.5 for the band
disks that do not ask; among the six it runs from 3.8 to 16.5). For three of the six
the WISE band 4 flux is negative or weak (negative for one, 7 and 10 times its
background scatter for two), so their rates probably rest on the far ultraviolet; how
the catalogue treats such cases was not read. Five of the six lie outside the formal
z0MGS sample; the three without a rate are not in z0MGS. Beyond the cache the helper
made one query that returned rows (the tracer and the flags of the six) and read the
table's column descriptions; no number of the line rests on them. In plain terms: gas
that forms stars at the rate molecular gas does in nearby disks falls short of the
extra mass 7.7 to 84 times in the six with a rate; the line asked for 10 times in five
of six and found it in four.

T. By the line: A SHAPE AND NOT MASS (forecast 0.65); the margin is thin, see below.
The 29 that do not ask: median m 1.693, that is 49 solar masses per (km/s)^4, with a
spread of 0.20 dex (V^4 / (G a0) would be 1.798). The nine: median d_cat +0.06 dex
(single galaxies from -0.38 to +0.32), median d_heavy +0.22 dex. The heavy disk brings
2 of the 9 nearer to the reference (NGC 2915 and UGC 8490). The factors on the
distance that would undo d_heavy run from 0.52 to 0.99, median 0.77; a higher speed
would undo it as well (median factor 1.14), which for four of the nine is an
inclination lower by 4 to 8 degrees and for four others by 15 to 34. With c1 = 1/2 (8
ask): +0.04 and +0.19. The own factor of UGC 731 is at the upper end of its grid
(7.94), so its d_heavy is a lower bound.

What the line of T is worth (lines added to the script after the first run, on the
checker's objections; they are not the line). The 29 are faster than the nine (median
110 against 84 km/s), 28 of them are star-dominated disks whose m rests on the assumed
0.5, and among them m falls with speed (slope -0.54 +/- 0.36 per dex). Against that
trend at each galaxy's own speed the nine read +0.03 and +0.21 (a shape, by the line's
marks). Against the 12 of the 29 at or below 100 km/s the 7 of the nine there read
-0.07 and +0.14 (undecided, by the same marks). Against V^4 / (G a0) itself the nine
read -0.04 and +0.12. Drawing the nine and the 29 again with replacement, the line
reads a shape in 0.61 of the draws, undecided in 0.36 and consistent in 0.03. The
count sets total mass against one speed and shows nothing by radius. The speed column
is the catalogue's flat speed where it gives one and the largest observed speed
otherwise. The script was drafted minutes before its plan was committed and first run
after the push; the numbers of the line are those of the first run.

M. No line. Swaters, Sancisi, van Albada and van der Hulst 2011 (arXiv:1101.3120;
maximum-disk fits of 18 late-type dwarf and low-surface-brightness galaxies, R band).
Its abstract: "the distribution of the total mass density is closely coupled to that
of the luminous mass density in the inner parts of late-type dwarf galaxies", with
"Some of the mass-to-light ratios required in our maximum disk fits" being "high,
however, up to about 15 in the R-band, with the highest values occurring in galaxies
with the lowest surface brightnesses". Its text says of values as high as 15 that they
"appear unlikely, as they would require a strong bias in the initial mass function
towards low-mass stars, or a large fraction of the stellar mass being locked up in
stellar remnants", and that "The presence of a nonstellar component of mass with a
distribution similar to that of the stars, e.g., in the form of cold molecular gas as
suggested by Pfenniger & Combes (1994) and Revaz et al. (2009), could provide an
explanation." Its maximum-disk ratios for first-half names of the band: UGC 731 15.1,
UGC 6446 4.0, UGC 7323 3.0, UGC 7399 7.7, UGC 8490 4.4, UGC 12732 7.5. Swaters,
Sanders and McGaugh 2010 (arXiv:1005.5456, ApJ 718, 380 by the arXiv listing; fits of
MOND to 27 dwarf and low-surface-brightness galaxies, R band): "for about a quarter of
the galaxies in the sample there are noticeable discrepancies between the observed and
the predicted curves"; "The mass-to-light ratios span a large range, from 0 up to 10."
Its ratios with a0 fixed, first-half names of the band: UGC 731 4.3, UGC 5721 3.9, UGC
6446 1.1, UGC 7323 0.8, UGC 7399 9.6, UGC 8490 3.0, F568-V1 5.4, F583-4 1.9 (the
column roles of that table were read from its header). This is a related result and
not the same demand: a maximum-disk fit scales every disk as far up as the inner curve
allows, and the high ratios of both papers are not confined to the galaxies that ask
here (UGC 7399, which does not ask, has 7.7 and 9.6; UGC 6446, which asks, has 1.1 in
the 2010 fit).

Reading. For nine of the ten faster gas-dominated disks of the first half, a
one-function law with either of the two functions tried (nine ask with the standard
function, eight with ours) does not give the curve from the catalogued matter without
a disk of more than twice the catalogue's weight. That was known before today. What
today adds, in the order of its weight. (1) In the published halo fits the disks of
the nine stay at the centre of their prior, and the nine are fitted better there than
the band disks that do not ask, where in the published fits of the acceleration
relation they are fitted worse. That is the direction expected of a model with two or
three more free numbers for each galaxy, now seen in published fits for these nine. It
is a point for the halo and no proof, and for three of the nine no published halo fit
is good either. (2) Gas forming stars at the ordinary rate falls short of the extra
mass 7.7 times or more in the six with a rate (undecided by its line). (3) At the
catalogue's weights the nine have, in the median, the mass for their speed that the
band disks that do not ask have, and with the heavy disks they lie above them by 0.22
dex (0.12 dex above V^4 / (G a0) itself; the spread of single galaxies is 0.20 dex).
By its line this reads as a shape and not mass, on a thin margin. If it holds, mass
added to the disk would under such a law have to come with a nearer distance or a
lower inclination; the published fits of 2018 moved five of the nine nearer by 10 to
29 per cent and two farther. (4) The published remarks on the kinematics give no sign
of singling the askers out, on a reading too thin to exclude it. (5) Maximum-disk fits
showed in 2011 that the inner curves of such dwarfs can be had from the starlight
scaled up, and their authors named unseen matter laid out like the stars as a possible
explanation. What this outcome does not show: that the curves are sound; that a halo
is the cause (it has the freedom to fit); anything about the locked half or about the
class, for which the record's statement stays that about half ask (10 of 19). No
candidate is committed; no locked test is spent, four of six remain; no paper is
edited; moves no credence.

Disclosed. (a) The reader of K wrote into a working file, verbatim, sentences of the
two papers that name 13 galaxies outside the list of 41, six of them of the locked
half by the checker's count (published remarks on warps and asymmetries; one such
sentence grounds two A grades and passed before me in a search output). None is a
measure of this program and none is used; the names are removed from the file.
Consequence: no candidate built on published kinematic remarks will be taken to the
locked half. (b) In M a search showed about two dozen rows of the sample table of the
2010 paper (distances, magnitudes, rotation speeds and the acceleration at the last
measured point; no fitted quantity), among them galaxies outside the list. None was
used. (c) In H the helper saw, in the header of the published table, the ranges of its
columns over all its galaxies. (d) The checker read the scripts of H and S and did not
rerun them; it reran the other two as they then stood and found their outputs
identical. Both were changed afterwards on its findings (the lines of K by source,
which had counted a name under a paper that holds only a row of numbers for it; the
flag and the added lines of T), and those changes were not read a second time.

2026-12-14, a count by radius and one more reading on the first half, written before
either is made (clock 11:59 UTC; committed alone and pushed first). The author's go:
"Yeah go on all", to the next steps of the midday report (where along each curve the
law falls short, with a comparison group matched in speed; the published thickness and
vertical motions of the nine).

R. Where along the curve does the law fall short? The count T above set total mass
against one speed, against faster disks, and came out thin. This one looks at the
curve itself. For each first-half disk of the band, at the catalogue's weights, with
the standard function, a0 = 1.2e-10 and no offset: the residual of every point, log10
of the observed over the predicted acceleration. The points of each curve are split at
the median radius of its points into an inner and an outer half; I and O are the
medians of the residuals of the two halves. The comparison group is matched in speed:
for each of the nine, the three band disks that do not ask nearest to it in log V (a
disk may serve for more than one of the nine). The line is read on I' and O': the
median over the nine of I, and of O, minus the median of the same over their matched
disks. I' of +0.05 dex or more with O' within 0.04 dex of zero: the law falls short in
the inner half and the outer half is in order (a shape). I' and O' both +0.05 dex or
more: short along the whole curve (mass, distance or inclination). Anything else:
undecided. Both readings can be reached: neither number is bounded by the other or by
the matched group.

Printed beside from the first run, without a line: I and O by name at the catalogue's
weights and with the galaxy's own disk factor (does the heavy disk mend the inner
half, and what does it do to the outer one); the share of resamplings in which each
reading holds (the nine drawn again with replacement, each with its matched disks;
20,000 draws, seed 1217); the same medians with our function; the same with the split
at 2.2 disk scale lengths for the galaxies that keep at least two points on each side;
the medians of I and O of the matched group itself. A check at the identity point
comes before anything is read: the script's predicted accelerations must reproduce the
fit of calcs/object_own.py for the same galaxy and setting. Forecast: the inner half
only 0.50, the whole curve 0.15, undecided 0.35. Script calcs/object_radius.py, output
data/object_radius.txt. This is one more look at the first half; no measure of a
locked disk is computed.

V. A reading with no line: what is published on the thickness of the disks and on the
vertical motions (scale height of stars or gas, flaring of the gas layer, vertical
velocity dispersion) of the nine, by name. It is the one kind of measure that weighs a
disk without its light. Identifiers are confirmed at the listing and quotations found
in the text before use.

What is not done. Nothing of the locked half is computed or read; no locked test is
spent and no candidate is committed, four of six remain. No paper is edited on the
strength of these two. Moves no credence. Compute: seconds.

2026-12-14, outcome of the count by radius and of the reading (plan above: eb8eccf,
pushed 11:59 UTC; the script was written after it and run once, 3.2 s). First half
only. Script and output: calcs/object_radius.py, data/object_radius.txt. A fresh
checker read a first draft of this text against the output; what it corrected is
carried below.

R. By the line: THE INNER HALF ONLY (A SHAPE) (forecast 0.50). I' = +0.182 dex, O' =
-0.022 dex. The nine at the catalogue's weights: median I +0.203, median O -0.030;
their matched disks (27 entries, 17 different disks, median speed 85.0 against 83.5
km/s): +0.021 and -0.009. Identity check: the fit of calcs/object_own.py, rebuilt
point by point from this script's residuals, agrees at every one of 2,536 grid values
(largest difference 0; 6 grid values are refused in both).

What the line is worth. Its reading holds in 0.54 of resamplings (the nine drawn again
with their matched disks; the whole curve in 0.18, undecided in 0.28), so it is no
firmer than the count T of this morning. Galaxy by galaxy, I lies above O in all nine,
by 0.09 to 0.35 dex (the medians of the nine differ by 0.233, those of the matched
group by 0.030); that is partly what choosing disks that ask for a heavier disk would
produce, since a disk asks when its inner part is short against its outer part. What
the choice does not produce by itself is where the outer half lies, and there the nine
are mixed: three lie high in the outer half too (NGC 2915 +0.23, UGC 6667 +0.20, UGC
8490 +0.11), one lies at +0.03 (UGC 6446) and five between -0.03 and -0.11. The
variants printed read "inner" as well, one of them narrowly: our function with the
same nine, I' +0.191 and O' +0.012; our function with the sets taken by its own
factors (8 ask), +0.201 and +0.038, inside the mark of 0.04 by 0.002; the split at 2.2
disk scale lengths, +0.159 and -0.013 (6 of the nine keep two points on each side, set
against the 12 of their matched entries that do; that pairing was the script's choice,
the plan did not fix it).

The heavy disks. With the galaxy's own heavy disk and no offset the inner half is
mended (median I -0.039) and the outer half lies low in the median (O -0.105): below
-0.07 in 6 of the 9, near zero in two (UGC 6667, UGC 8490) and above zero in NGC 2915.
So for six of the nine a heavier disk moves the misfit outward, and for the three
whose outer half lay high at the catalogue's weights it brings both halves to within
0.1 dex; that split was seen after the fact. The fits of calcs/object_own.py leave an
offset free for each galaxy and can take the outer deficit up in it.

Weaknesses. All 17 matched disks are star-dominated (one gas-dominated band disk does
not ask), so asking is not separated from being gas-dominated: a difference in how the
two kinds answer to fixed weights would look the same. The split at each curve's own
median radius need not fall at the same place in units of the disk in the two groups;
the split at 2.2 scale lengths is printed for that reason. UGC 6667 has 8 points; the
own factor of UGC 731 is at the upper end of its grid, so its heavy-disk numbers are
those of that bound. The scatter of each kind is refitted on both halves in aggregate,
as calcs/object_own.py does (a parameter of the set, equal to the values on record).

V. No line. No published measure was found that weighs the disk of any of the nine
without its light. UGC 6667, seen edge-on: a stellar scale height from 3.6 micron
images, 0.27 +/- 0.05 kpc with a radial scale length of 2.14 kpc (arXiv:2410.09762,
row found in the text); that is light, and no vertical velocity dispersion goes with
it. NGC 2915: "h = 413 pc as the approximate scale-height of the gaseous" disc in
Elson et al. 2011 (arXiv:1103.4427), a value their model assumes a dispersion for. For
UGC 6446 one paper extrapolates a dispersion from other galaxies and says the galaxy
is not in its sample (arXiv:1512.02162, read by the helper only). For UGC 128, UGC
731, UGC 5716, UGC 8490, UGC 12732 and NGC 289 nothing was found. The search was
incomplete: two bibliographic services refused the requests and the arXiv interface
did not answer, so three identifiers were seen in the texts and not at their listings,
and nothing found is not nothing published.

Reading. By its line R reads the misfit of the nine as one of shape: against
speed-matched disks the inner half lies 0.18 dex high at the catalogue's weights and
the outer half within 0.02 dex, on a margin as thin as that of T. For six of the nine
a heavier disk then leaves the outer half 0.08 to 0.27 dex low, so for those the heavy
disks of the fits may be a stand-in for more inner acceleration; this block does not
test that. What remains is an inner excess in nine gas-dominated disks, with readings
this block does not tell apart: the inner curves measured too high; mass concentrated
inward that is neither in the catalogued gas nor in the stars at a uniform weight (a
halo, or a mass-to-light ratio that rises inward); a difference of the gas-dominated
kind against the star-dominated comparison disks, which this count cannot separate
from asking; or a one-function law of this family not holding at these radii. Part of
the excess follows from how the nine were chosen. Nothing here is about the locked
half or the class. No candidate is committed; no locked test is spent, four of six
remain; no paper is edited; moves no credence.


2026-12-25, a correction to section 3 (08:09 UTC by the clock). Section 3 keeps, as fixed
facts that any reading taken from the table must also meet, "the 15 loose outer globular
clusters of the host-pull check of 2026-12-11 (they show none of the effect ...)". That
check took the clusters' masses from the catalogue's fitted mass-to-light column. The
column does not follow the dispersions the same catalogue lists as measured: of the 15
clusters 2 have no dispersion listed, and 6 of the other 13 lie more than 1.9 of their
errors above what the catalogue's mass gives (5 at a line of 2), none that far below
(calcs/seed_hostgate_recheck.py -> data/seed_hostgate_recheck.txt; PAPER4-SEED.md,
fifteenth dated note to Addendum 4). Until the check is redone on measured dispersions
the clusters are not a fixed fact, and a reading taken from the table is not required to
imply that they show none of the effect. This is no evidence that they show it: double
stars and tides are expected to raise a dispersion too, and few stars carry each value. The wide pairs of
stars remain a fixed fact as section 3 states them. Nothing here is about the locked half
or the class. No candidate is committed; no locked test is spent, four of six remain; no
paper is edited; moves no credence.

2026-12-26, the lock of section 4 was not kept (00:53 UTC by the clock; nothing was run
for this note except a count by name). Section 4 says that no value of a measure of a
locked object is printed or written to disk until the sixth test is spent or the table
is declared closed. On 2026-12-25 a later piece of this program, question 15 of its
second repository ("the ladder": every kind of weakly bound object in order of size, with
the share of the law's extra pull that each shows), computed such a value for single
objects from published lists and wrote it to disk with the object's name. The dwarfs are
also drawn with their names in its pictures; the disks are drawn as unnamed points, and
the middle value and the band printed for the disks are taken over both halves together.
The share is not the level or the log10 s of section 3, but it measures the same thing,
how far one object departs from the law, which is what section 4 withholds. Two
preparatory readings made for that question the same evening had written that the lock
applies; the warning was not carried into the plan, which does not mention this table,
and the two independent readings of the plan before its run did not raise it. Counted on
2026-12-26 by name against data/object_table.csv (names and halves only): all 74 disks of
the locked half have a share in that record, taken at the last measured radius; of the 46
dwarfs of the locked half, 21 have a value there (19 from the speeds of their stars:
Willman 1, Tucana V, Horologium I, Pictor II, Bootes II, Leo V, Hydrus I, Canes Venatici
II, Eridanus IV, Ursa Major II, Tucana IV, Leo IV, Leo II, Ursa Major I, Leo I, Canes
Venatici I, Sextans, Fornax, Sagittarius; 2 from the rotation of their gas: IC 1613,
WLM). Two pictures drawn on 2026-12-26 from the same record repeat them. That record is
in a repository that is not public; this note is. This is the second slip recorded in
this file; the first, of 2026-12-13, gave a count over the locked half by subtraction.

What was not touched: the other 25 dwarfs of the locked half have no value in that record
(Andromeda I, II, III, VI, XI, XIII, XV, XVII, XXIII, XXVI, NGC 147, NGC 185, Lacerta I,
LGS 3, the Pegasus dwarf irregular, NGC 6822, the Sagittarius dwarf irregular, Antlia II,
Antlia B, Aquarius II, Carina, Cetus, Crater II, Phoenix, Tucana II; two of them, Antlia
II and the Pegasus dwarf irregular, stand there as rows without a value). Question 15
computed no statistic of section 6 or 7 on the locked half and named no candidate, and
the two spent tests stand as they are. Whether another question of the second repository
did the same was not checked for this note; that check is owed.

What it costs. Section 5 calls the lock a rule of procedure that protects against one
thing, patterns found by looking at many columns. Whoever has seen that record has seen
how far each of these 95 locked objects departs from the law, so a candidate named from
now on for the disks or for these 21 dwarfs cannot be called blind to the locked half.
How much that weakens the four tests that remain is a judgement and is not made here.
The record is left as it is; whether the locked objects are masked in it is part of the
same decision. Until the author decides (to declare the table closed for the disks and
for these dwarfs, or to keep it with this stated), no locked test is run, no candidate is
committed, and no further measure of a locked object is computed in either repository.
Moves no credence; no paper is edited.

2026-12-26, the author's decision on the lock (nothing was run for this note except one
line of arithmetic, named in point 2). Asked today in these words, "Do you want the object
table declared closed for the 74 disks and the 21 dwarfs whose values were written by
mistake, and the 25 untouched dwarfs kept?" and "May I open question 16 and spend one
locked test on those 25 dwarfs with a frozen toy equation?", the author answered "Yes to
both, go for it". What follows from it:

1. Closed in part. Section 4 speaks only of closing the whole table; the addition above
foresaw closing part of it. With this note the table is declared closed for the 74 disks of
the locked half and for the 21 dwarfs of the locked half named there. Measures of these 95
objects may be computed and printed from now on. By this decision no test of section 7 is
run on them any more: whatever is found on them is a look, as on the first half. The record
of question 15 is left as it is, without masking.

2. Kept. The lock stays for the other 25 dwarfs of the locked half (Andromeda I, II, III,
VI, XI, XIII, XV, XVII, XXIII, XXVI, NGC 147, NGC 185, Lacerta I, LGS 3, the Pegasus dwarf
irregular, NGC 6822, the Sagittarius dwarf irregular, Antlia II, Antlia B, Aquarius II,
Carina, Cetus, Crater II, Phoenix, Tucana II). The four tests that remained of the six can
only be run on these 25 from now on. These 25 are not a random half: they are the dwarfs
for which question 15 had no value, and the balance of the two halves need not hold for
them. With 25 objects a rank correlation of section 7 must reach about 0.49 to pass (normal
approximation, 2.394 / sqrt(n - 1), which gives 0.36 for 45 and 0.28 for 74 as in section 7).

3. One of the four is given to question 16 of the second repository: an equation frozen
beforehand (the relation between visible matter and pull used in this file, with an
additional constant term, a floor, for old galaxies without gas) is to predict the spread of
star speeds of the 25 from their size, light, gas and host; a secondary form may use the
age of their stars. This departs from section 7, which admits only one measure against one
property by rank correlation and does not provide for a test of another form. Counting it
as one of the six is a decision made today, after the lock was not kept. The test has one
statistic and one p, with the limit 0.05/6, because the six tests share one error budget.
Its script is written and rehearsed on made-up speeds only; the plan is committed before
that script is run on the 25. That repository is not public, so the statistic, the limit,
the equation with its constants and the SHA-256 of the plan are added here and pushed
before the run. As section 4 requires, the script prints the statistic, p and the verdict,
and no value for a single dwarf. When the plan is committed, three tests remain; if a value
for a single dwarf is printed, the table is closed for the 25 as well and none remains. As
in section 7, a pass is not a result but the reason for a test on a sample not yet looked
at.

4. What the test can and cannot claim. Section 5 holds for it. The dispersions of these 25
dwarfs are published and on disk, and the looks since 2026-12-11 on the whole sample
included them. The list KNOWN of section 5 contains the rise of the need toward faint
luminosity and the comparison of dwarfs with and without gas, and section 5 does not admit
a candidate that repeats an entry of that list. The equation of question 16 is close to
these entries. Whether it is admitted as an exception is put to the author before the run.
If it is, a pass gives no fresh confirmation of those entries, and the plan asks more of
the equation than they contain: it must do better than a straight line of the need against
luminosity fitted on other dwarfs. The form of the equation was chosen with those looks
known, so it is not blind to the 25. What is fixed without them is narrower: the constants
are set from other objects, and the form and the constants are committed before the
prediction is compared with the 25.

5. Owed before that plan is committed: the check whether any other question of the second
repository computed a measure for one of the 25 (the addition above left it open). Its
result is added here; a dwarf for which such a value is found is taken out of the 25 and
closed like the 95.

Moves no credence; no paper is edited.

2026-12-26, later the same day: the check owed in point 5 of the note above, and the state
of the test of its point 3 (no star speed of a locked dwarf was read for this note; one
line of arithmetic, named in point 3 of this note).

1. The check. The files of both repositories, the working notes of the second repository
that are not committed, and its data directory were searched for the names of the 25
dwarfs and for a value of any measure beside each name. Not searched: text files above
5 MB, pictures, compressed archives, binary tables, files of the form .jsonl, the private
folder of this repository, and older commits whose text was later removed. A value printed
without the object's name would escape such a search. The published star speeds
themselves are on disk for all 25, as section 5 says; the search was for measures made
from them.

2. Found for eight of the 25, all written on 2026-12-25, after the lock:
- Carina. Question 8 of the second repository (the far star clusters of the Milky Way)
  printed, for eight dwarfs used as comparison objects, the published spread of star
  speeds beside what Newton and three forms of the relation predict (its output and its
  outcome page; commit 257d337 of that repository). Five of the eight belong to the locked
  half: Leo I, Leo II, Sextans and Fornax are among the 21 dwarfs closed above; Carina is
  one of the 25. This is a new measure made after the lock. The addition "the lock of
  section 4 was not kept" named only question 15 and left the other questions unchecked.
- Cetus, Phoenix, Crater II, Antlia II. No new measure was made, but values written in
  this repository on 2026-12-11 and 12-12, before the plan of the lock existed, were copied
  with the object's name into the history pages of the second repository (commit 0b54a05).
- NGC 6822, the Pegasus dwarf irregular, Antlia B. The same, into a working note of the
  second repository that is not committed (written on 2026-12-25).
By point 5 of the note above Carina is taken out of the 25. The other seven are taken out
too, although point 5 speaks only of a value that another question computed: section 4
withholds any value of a measure that is "printed or written to disk", and these copies
were written after the lock. All eight are closed like the 95. The table is now closed for
the 74 disks and for 29 of the 46 dwarfs of the locked half.

3. Still locked: 17 dwarfs. Thirteen satellites of Andromeda for which no value of any
measure was found in any searched file, before or after the lock (Andromeda I, II, III, VI,
XI, XIII, XV, XVII, XXIII, XXVI, NGC 147, NGC 185, Lacerta I); and four whose only values
are older than the plan of the lock (LGS 3 and the Sagittarius dwarf irregular in
data/seed_gas.txt, commit 958c31b of 2026-12-12 17:43, the plan of the lock being 0592751
of 19:04 the same day, the second also in data/seed_boundary.txt of 2026-12-11; Aquarius II
and Tucana II in data/seed_hostgate.txt of 2026-12-11). What point 2 of the note above
says of the 25 holds for these 17: they are not a random half, and section 5 holds for
them. With 17 objects a rank correlation of section 7 must reach about 0.60 to pass
(2.394 / sqrt(16), the normal approximation used above).

4. The test of point 3 of the note above has not been run and no plan for it is committed,
so no test is counted for it: four of the six remain, and they can only be run on these
17. No star speed of the 17 was read. Their sizes, light, gas, distances and hosts were,
and speeds were predicted from them. The program that loads the table for question 16
drops the measured star speeds of the locked dwarfs unless it is told otherwise, no output
of a run that told it otherwise exists, and it reads the catalogue's mass derived from the
speeds for no dwarf.

5. What the preparation of that test found, on open dwarfs only. It worked on made-up
speeds and on the 73 dwarfs that were open at the time: the first half, the 21 closed
above, and the five named first in point 2. These are looks and nothing of section 7.
They stand in the record of question 16 of the second repository, which is not public,
and not in the family of looks of section 6. "The relation alone" means the relation of
this file with the host's pull taken into account; "the need" is how much more pull than
that of the visible matter a dwarf's star speeds ask for.
- For the 64 dwarfs without gas the relation alone predicts star speeds too low by a
  factor of 3.6 at the middle of the sample. With a constant floor added the typical miss
  is a factor of 1.4 to 1.5, but for the ten of these larger than 500 pc the speeds come
  out too high, by a factor of 1.6 to 1.7 at their middle (1.4 to 1.6 for the seven that
  remain without Cetus, Crater II and Antlia II).
- A straight line of the need against luminosity, fitted each time on the other dwarfs,
  comes at least as close as the equation with the floor (typical miss a factor of 1.3).
  Its lead is not established: one-sided p 0.12 to 0.18 on the 73 dwarfs together and 0.04
  to 0.10 on the 64 without gas, for the three forms of the floor that were tried, and 0.27
  to 0.40 on the 68 that remain without the five named first in point 2.
- For the 9 dwarfs with gas the relation alone has a typical miss of a factor of 1.25
  (largest 1.9).
- If the departures of the open dwarfs are drawn again at random for a sample of 20, the
  size the test was designed for, the test favours the equation in about 1 case in 100 or
  fewer; on made-up speeds for which the equation is exactly true, in 20 to 25 cases in
  100.
These findings say how open dwarfs behave and give no value for a locked one. A candidate
drawn from them would be named after them, and the dependence on luminosity is already in
the list KNOWN of section 5, which admits no candidate that repeats it.
The recommendation put to the author is therefore not to run the test in this form and to
leave the 17 locked. Whether it is run is the author's decision; until then the question
of point 4 of the note above (the exception to section 5) stays unanswered and no locked
test is run.

Moves no credence; no paper is edited.

2026-12-26, evening: the author's decision on the test, and one correction to the note
above (no star speed of a locked dwarf was read for this note; no speed of a locked dwarf
was predicted or compared for it).

1. The decision. The author decided on 2026-12-26 that the test given to question 16 of
the second repository is not run, and that the 17 dwarfs named in point 3 of the note
above stay locked. Question 16 ends at its design step (its page is
q16-frozen-equation/OUTCOME.md in the second repository, which is not public). No locked
test was spent on it: of the six, two were spent earlier and four remain, and they can be
run only on those 17. The question of the exception to section 5, which the note above
left unanswered, needed no answer and gets none.

2. A correction to the wording of point 5 of the note above. It speaks of "a constant
floor added", of "the equation with the floor" and of "the three forms of the floor that
were tried", and its ranges cover all three forms. For two of the three the words are
right: they are the relation with a constant floor of pull under dwarfs without gas. In
the third form a second formula, which tends to a constant pull where matter is thin,
takes the place of the relation's extra pull as far as the visible matter is stars and not
gas. For a dwarf without gas that form therefore holds neither the relation's extra pull
nor the pull of the host, and for six of the 64 open dwarfs without gas it lies below the
relation alone. The numbers of the note above stand as printed; its description of the
third form was too short.

3. What was done for the closing pages of question 16. They were written from outputs
that existed, except for two calculations on open dwarfs only: the comparison with the
straight line was run again from a script now kept with the question, and gave the same
numbers; and the count of six in point 2 was made. The predicted speeds of locked dwarfs
of which point 4 of the note above speaks were not computed again.

Moves no credence; no paper is edited.
