# Stage 4QH: the eccentricity component of the stratified model (plan, written before any run)

2026-12-16, about 10:00 UTC. EDR3 only; no DR4 table is read; moves no credence. The plan is
committed alone and pushed before the first run starts. Additions to it are dated and precede
the runs they concern.

## Why

Stage 4QG, part V (calcs/stage4qg_spec.md; data/stage4qg_read2.txt, data/stage4qg_split3.txt):
the stratified fits behind the limit of Paper 1 give 0.30 of the orbits an eccentricity of 0.95
to 0.995, a convention inherited from an earlier fit, of which the paper says that its effect on
the limit "has not been measured". With that weight at 0.10, same model population, same draws:

- the clean strata fit better by 88.8 units of log-evidence in both families;
- the demand for an added velocity width disappears in every separation bin (it was 0.20 km/s
  or more below 2 kAU and 0.10 km/s at 2 to 6 kAU);
- the exclusion of an amplitude of 0.5 falls from 29.5 and 19.0 to 5.9 and 4.7, and zero
  amplitude keeps 0.21 of the posterior in both families, where it had 0.99; 0.73 and 0.76 of
  the posterior are on amplitudes of 0.3 and 0.4. With the width free per separation bin: zero
  0.11 and 0.21, E 7.5 and 5.5.

By the lines of part V the limit is WEAKENED and zero is NOT REPRODUCED. That is one weight, one
model population, the wobble factor on the lowest node of its grid (0.9999 on 0.7), the
companion fraction on its lowest node above zero (0.10), and a method that is known to return
amplitudes of 0.10 to 0.17 on Newtonian skies read across model populations (stage 4QF part C,
at the old weight). Before Paper 1 says anything new, four things have to be known.

## The runs (the open joint noise grid of stage 4QG, no depth term, corrected velocities)

Each run is one process of the fit pair (9I then 9J) through the wrappers of stage 4QG; nothing
in the fit scripts changes; the weight is the environment value T3_ETAWR = 1.05,w.

- Scan of the weight, model population 31: w = 0.00, 0.05, 0.15, 0.20 for the simple family
  (with the existing 0.10 and 0.30 six nodes) and the same four for the occupation family.
- Second model population (101) at w = 0.10, both families.
- The wobble factor free below 0.7 (nodes 0.25, 0.35, 0.5, 0.7, as in run R8) at w = 0.10,
  model population 31, both families.

Checks, before a run is read: its stored tables carry the weight that was set and the shapes of
the reference run; for a run with the wobble factor free, its tables at the node 0.7 equal those
of the run with the standard grid at the same weight exactly. A run that fails is not read.

About 75 to 110 minutes a run; they are started side by side (a fit uses one processor core and
the GPU in short bursts), at most eight at a time.

## What is read, and the lines (fixed now)

The reads are those of stage 4QG (the shared fit; and the read with the second width free per
separation bin, printed beside it). E, A, the amplitude posterior, the companion fraction and
the noise axes are printed for every run. The log-evidence of the clean strata is compared
between weights for the same family and model population.

- W1, which weight the clean strata prefer (per family, model population 31): the node of the
  largest log-evidence among 0.00, 0.05, 0.10, 0.15, 0.20, 0.30. BRACKETED if that node is not
  0.00 or 0.30 and both neighbours are lower by at least 3 units; AT ZERO if it is 0.00 (the
  physical end: no such component); NOT BRACKETED in every other case.
- W2, the amplitude with the weight marginalized (flat over the six nodes, per family): the share
  of the posterior on zero, read by the thresholds of line Z of stage 4QG (ZERO PREFERRED at 0.90
  or more in both families; PARTLY at 0.50 or more in both; NOT PREFERRED otherwise); the
  exclusion of 0.5 by the thresholds of line X (HOLDS at 5 or more in both, WEAKENED at 0 or
  more, FAILS below 0); and the other side, by the grade of the signed map (10 units): D0, the
  largest logarithm of the ratio of the marginal posterior of an amplitude node above zero to
  that of zero: ZERO DISFAVOURED if D0 is at least 10 in both families; NOT DISFAVOURED if it is
  below 3 in at least one; BETWEEN otherwise.
- W3, the second model population at w = 0.10: REPRODUCED if in both families the share on zero
  is below 0.50 and the largest share is on 0.3 or 0.4; NOT REPRODUCED if the share on zero is
  0.90 or more in at least one family; MIXED in every other case.
- W4, what a Newtonian sky gives at this weight (synthetic skies from the stored tables, no GPU,
  after the runs of W3): 200 skies per family drawn from model population 31 at w = 0.10, at
  amplitude 0 and, for every other axis, at the node that fits the real sky best among the nodes
  of amplitude 0, read with the tables of model population 101 at w = 0.10. The quantity is the share of those skies whose posterior
  has as little on zero as the real sky read the same way (model population 101's tables): p0.
  NULL-COMPATIBLE if p0 is at least 0.05 in at least one family; NOT NULL-COMPATIBLE if it is
  below 0.01 in both; BETWEEN otherwise. Control: the own read (drawn and read with 31) must
  return a median share on zero of at least 0.50, else the test is VOID. Printed without a line:
  the same for skies drawn at an amplitude of 0.3 (is it returned), the median A and E of each
  set, and the reverse direction.
- W5, the wobble factor free at w = 0.10: the share on zero and E by the thresholds of W2, per
  family; the wobble-factor and companion-fraction posteriors printed.

## What each outcome means for Paper 1

The paper's central statement on gravity is that the cleanest strata prefer zero amplitude and
exclude half the galactic strength. If W1 is BRACKETED at or near 0.10 and W2 is NOT PREFERRED or
WEAKENED, that statement was a property of the heavier eccentricity component and is withdrawn
as a limit: the paper then reports the amplitude posterior with the weight marginalized, the
dependence on the weight as a table, and what W3 to W5 say about how far the amplitude is told
from zero. If W4 is NULL-COMPATIBLE, an amplitude of 0.3 to 0.4 is within what a Newtonian sky
returns across model populations, and the paper says the clean strata neither exclude half
strength nor show an amplitude. If W4 is NOT NULL-COMPATIBLE, W3 REPRODUCED and W2 ZERO
DISFAVOURED, the clean strata show a nonzero amplitude under the eccentricity component they
prefer, conditional on the companion sector; that would be reported as such, with every
condition, and would still move no credence: the signed map moves by its registered tests only.
If W2 is ZERO PREFERRED and HOLDS after all, the limit stands with the weight marginalized.

## My statements, before the runs

W1: largest evidence at 0.05 or 0.10: 0.55; at 0.00: 0.20; at 0.15 or 0.20: 0.25; BRACKETED 0.55.
W2: ZERO PREFERRED 0.05; exclusion HOLDS 0.35, WEAKENED 0.55; ZERO DISFAVOURED 0.10, NOT
DISFAVOURED 0.50. W3: REPRODUCED 0.45, MIXED 0.35, NOT REPRODUCED 0.20. W4: NULL-COMPATIBLE 0.50,
NOT 0.20. W5: share on zero at least 0.50 in at least one family 0.50.

## Addition, 2026-12-16 10:25 UTC: two further items, fixed before any of the stage's runs is read

Two outside readers were given the numbers of stage 4QG part V and asked how they would read
them (their texts are kept out of the repository). Both would withdraw the limit, both read the
posterior at the weight 0.10 as unresolved and not as a preference (per amplitude node, 0.3 and
0.4 are only 1.5 to 3 times as likely as zero; the posterior falls and rises between neighbouring
nodes by 2 to 6 units, which no smooth likelihood does and which points to the finite size of a
model population), and both asked for the items below. All twelve runs are in progress; none has
been read.

### W6: prints from the stored tables (no lines; no GPU)

(a) Per run, the logarithm of the marginal likelihood at each amplitude node (zero at amplitude
    0) with the best nuisance node at each, so that the shape of the curve can be seen.
(b) The two model populations combined: at the weights 0.10 and 0.30 the model probability of
    every histogram cell is averaged over populations 31 and 101 before the logarithm is taken
    (one population of twice the size), and the real sky is read with the averaged tables: E, A,
    the amplitude posterior, the curve of (a). If the unevenness of (a) is the finite population,
    it should shrink.
(c) Per separation bin and weight, the log-evidence of that bin alone (every nuisance and the
    amplitude marginalized): whether the pairs above 6 kAU by themselves prefer the same weight
    as the pairs below 2 kAU, which dominate the total. One reader's objection is that a single
    weight set by the close pairs could starve the wide pairs of eccentric orbits and push the
    amplitude up there.
(d) In the bin of 6 to 20 kAU, at the weights 0.10 and 0.30: the change of log-likelihood between
    the amplitudes 0 and 0.3 and between 0 and 0.5 by cell of scaled speed and angle (nuisances
    at the best node of amplitude 0), summed over the clean strata: which cells carry the
    amplitude.

### W7: the integrator on the near-parabolic component (a check with a mark)

Everything now turns on orbits of eccentricity 0.95 to 0.995, and what was checked for them in
October is that the integrator keeps them bound, not that it gives each part of the orbit its
share of time. Check: at amplitude 0, for at least 100,000 model orbits of that component drawn
as the fit draws them, the state returned by the fit's own integrator is compared with the
analytic Kepler state at the same time. Quantities: per orbit, the difference of separation and
of speed relative to the analytic values; and the distributions of the scaled speed and of the
angle between separation and velocity in the sky plane, model against analytic, as the largest
difference between the two cumulative distributions (D).

Mark, fixed now: PASS if the median relative error of separation and of speed is below 0.01, the
share of orbits with an error above 0.10 in either is below 0.01, and D is below 0.01 for both
distributions; FAIL otherwise. Printed too: the same for the power-law part of the eccentricity
law (below 0.95), as a control, and the share of orbits the integrator returns as unbound.

What it means: a FAIL means the weight of the component in the fits is not the weight of such
orbits in the sky, and neither the old limit nor the preference of the data for a lighter weight
can be read at face value until the integrator is repaired; the scan is then a scan of an
artefact, and that is what would be reported. A PASS leaves the scan to be read as planned.

My statement: PASS 0.75.

## Addition, 2026-12-16 13:01 UTC: the outcome

Twelve runs, started side by side between 10:02 and 10:15 UTC, ended between 11:24 and 12:54
UTC, every check on record as PASS (weight as set; fixed arrays of population 101; identity at
the wobble node 0.7 exact). Outputs: data/stage4qh_read.txt (65 of 66 checks: one internal check
of the reader, the equality of two ways of forming the marginal over the weight, missed its own
bar of 1e-12 by a rounding-level difference of 1.9e-12 in one family and is on record as failed;
it is not a check of this plan), data/stage4qh_synth.txt (27 of 27), data/stage4qh_extra.txt (87
of 87), data/stage4qh_kepler.txt (W7).

### W7, the integrator: PASS

120,217 orbits of eccentricity 0.95 to 0.995 at amplitude 0 against the analytic Kepler state
at the same time: median relative error 9.0e-5 in separation and 2.9e-4 in speed; 0.05 per cent
of orbits beyond 0.10; D 0.00017 (scaled speed) and 0.00021 (angle); none unbound. Worst range,
0.99 to 0.995: 3.4e-4, 1.4e-3, 0.29 per cent, D 0.001. My statement: PASS 0.75. The scan is read.

### W1, the weight: BRACKETED at 0.15, in both families

| weight | 0.00 | 0.05 | 0.10 | 0.15 | 0.20 | 0.30 |
|---|---|---|---|---|---|---|
| log-evidence, simple | -230.9 | -102.8 | -27.8 | 0 | -9.3 | -116.5 |
| log-evidence, occupation | -231.6 | -103.8 | -28.9 | 0 | -9.9 | -117.6 |
| E, simple | 21.2 | 11.5 | 5.9 | 8.1 | 15.4 | 29.5 |
| E, occupation | 12.2 | 9.0 | 4.7 | 4.8 | 9.9 | 19.0 |
| share on zero, simple | 0.95 | 0.95 | 0.21 | 0.24 | 0.37 | 0.99 |
| share on zero, occupation | 0.64 | 0.84 | 0.21 | 0.08 | 0.22 | 0.99 |

Each separation bin by itself prefers 0.15 or 0.20 (the widest, with 173 pairs, is flat); the
bin of 6 to 20 kAU alone has 0.30 lower by 10.4 and 10.7 units. So the preference is not set by
the close pairs alone. The convention of the paper's stratified fits, 0.30, is 117 units below
the best weight; no such component at all is 231 below. My statement: largest at 0.05 or 0.10
0.55 (not met); at 0.15 or 0.20 0.25 (met); BRACKETED 0.55 (met).

### W2, the amplitude with the weight marginalized

Share on zero 0.238 (simple) and 0.080 (occupation): NOT PREFERRED. E 8.14 and 4.77: WEAKENED.
D0 0.80 and 2.08: zero NOT DISFAVOURED. The marginal sits on the weight 0.15 (0.9999). The
curve of the marginal likelihood over the amplitude nodes at that weight (simple), relative to
zero: -1.9 at 0.1, -0.9 at 0.2, +0.8 at 0.3, -0.9 at 0.4, -8.1 at 0.5, -17.9 at 0.6, -11.6 at
0.7, -5.4 at 0.8, -13.1 at 0.9, -21.5 at 1.0. It rises and falls between neighbouring nodes by
up to 12 units, which a smooth likelihood does not do; the node 0.8 is disfavoured by less than
the node 0.5. My statements: ZERO PREFERRED 0.05, WEAKENED 0.55, NOT DISFAVOURED 0.50: met.

### W3, the second model population at 0.10: MIXED

Share on zero 0.027 in both families, but the largest share is on 0.1 (0.93 in the simple
family), where population
31 has it on 0.3 and 0.4; E 8.6 and 9.3. The two populations agree that little is on zero and
disagree on where the amplitude is. With the two populations combined cell by cell (W6 b): share
on zero 0.47 and 0.50, A 0.14 and 0.15, E 7.8 in both, and the curve is smoother (roughness 3.1
and 3.6 against 4.5 to 6.3 for the single populations). My statement: REPRODUCED 0.45 (not met),
MIXED 0.35 (met).

### W4, what a Newtonian sky gives at 0.10: NULL-COMPATIBLE

Control: Newtonian skies read with the tables they were drawn from return a median share on zero
of 0.987 and 0.975 (not VOID). Read with the tables of the other population: median share on
zero 0.097 and 0.078, median amplitude 0.16 and 0.18, median E 10.0 and 4.3. The real sky read
with population 101 has 0.027 on zero; 75 and 70 of 200 Newtonian skies have as little or less:
p0 0.375 and 0.350. In the reverse direction 0.615 and 0.595. Printed without a line: skies that
carry an amplitude of 0.3 are returned as such by their own tables (median A 0.30, largest share
on 0.3 or 0.4 in 0.90 to 0.95 of skies) but across populations only in 0.40 to 0.50 of skies
(median A 0.20 to 0.25, median E 3.0 to 8.4): read across populations, a sky with an amplitude of
0.3 and a sky with none are hardly told apart. My statement: NULL-COMPATIBLE 0.50 (met).

### W5, the wobble factor free at 0.10

Share on zero 0.714 and 0.719 (PARTLY), E 6.35 and 6.25 (HOLDS by the threshold of 5); the wobble
factor goes to 0.35 and 0.5 (0.92 and 0.81 of the posterior), the companion fraction stays on
0.10. Freeing the companion motion moves most of the posterior back to zero. My statement: share
on zero at least 0.50 in at least one family 0.50 (met).

### What it means, by the plan's own section

W1 is BRACKETED near 0.10 (at 0.15) and W2 is NOT PREFERRED and WEAKENED: the statement of
Paper 1 that the cleanest strata prefer zero amplitude and exclude half the galactic strength
was a property of the heavier eccentricity component and is to be withdrawn as a limit. W4 is
NULL-COMPATIBLE: the amplitudes of 0.1 to 0.4 that single model populations return at the
preferred weights are within what a Newtonian sky returns when read across model populations.
So the clean strata neither exclude half strength (it is disfavoured by 4.7 to 9.3 units at the
weights 0.10 and 0.15, across two populations and with the wobble factor free, below the 10 units
that the signed plan asks for and within the unevenness of the curve) nor show an amplitude. What
limits the method is the size of a model population (500,000 orbits over all separations) and
the companion sector, not the measurement.

Not run: a second population at 0.15; the wobble factor free at 0.15; larger model populations;
a fit in which the weight varies with separation. Paper 1 is not edited by this stage; what it
must now say is for the author. No credence moves: the signed map moves by its registered tests.
