# Pre-registration: Newton against the Cadoni-Tuveri law on wide binary pairs not yet read in Gaia DR4 (test WB1)

**Status.** Registered on 2026-12-19 11:25 UTC. Committed alone and pushed after its amendment of the credence map
(DR4.md §9C) and before any DR4 row of these pairs is requested, row counts included. It is written after the release, after Test 3
stopped (it contributes 0), after the descriptive read of 14,070 other pairs in DR4 (PREREG-DR4-T3T4.md, A3), after a calibrated read of
the EDR3 clean strata of Paper 1's pairs that came out like Newtonian gravity (not blind), and after forecasts and trials on mock skies of
the new pairs (calcs/dr4_wb1_forecast_spec.md), which moved no credence. A reader should weigh it as written at that point. This page is the decision
rule; the appendix below it gives the sample, the model and the gates in full. Where the page differs from the appendix, the page holds;
where it differs from the amendment, the page holds on how a rule is applied, and the cells and their amounts are those of the amendment
(DR4.md §9C). An operation that neither spells out is defined by the decision program named at the end.

**1. The question and the sample.** Do wide pairs of stars move as Newtonian gravity says, or as the Cadoni-Tuveri law says at its
predicted strength (a0 = c H0 / 2 pi, no free parameter)? The sample is the 38,772 pairs of the frozen list (appendix, section 2). No velocity of
any of them, from EDR3 or from DR4, has been read.

**2. The number.** T = ln Z(law) - ln Z(Newton): the logarithm of the ratio of the likelihoods of the two hypotheses for the relative
velocities of the pairs in the three clean strata, each likelihood summed over the nuisance grids of the appendix, section 4. A positive T favours the
law. T is computed in two deciding readings (the two values of H0, appendix, section 4) and in each with either half of the simulated populations
(a "direction"): four values. Beside T, the same quantity is computed on each clean stratum alone (T_q) and on all four strata
together (T_4). Every condition of section 4 must hold for each of the four.

**3. The word.** Each of the four values is set against 2,000 mock skies per truth and gets one of four words: LIKE THE LAW, LIKE NEWTON,
LIKE NEITHER, UNDECIDED (appendix, section 6). The test has a word only if the four agree. A second reading with a wider allowance for unseen
companions must give the same word (appendix, section 6).

**4. The letters and what they move.** They move the number "the anomaly is real" (35 per cent since 2026-12-02). The mechanism number
(8) does not move by this test.

| Letter | It needs, in each of the four | Moves 35 by |
|---|---|---|
| DETECTION | the word LIKE THE LAW; T >= 25; T_q > 0 in each clean stratum and T_4 > 0 | +6 |
| SUPPORT | the word LIKE THE LAW; T >= 10; T_q > 0 in each clean stratum and T_4 > 0 | +3 |
| LIMIT | the word LIKE NEWTON; T <= -10; T_q < 0 in each clean stratum and T_4 < 0 | -3 |
| no letter, a stop, a failure | | 0 |

Only one upward letter exists, and power mark 3 (section 6) says which, before any wide pair is pulled: DETECTION alone if it is
within reach; otherwise SUPPORT alone if it is within reach, and a sky with T >= 25 then earns SUPPORT and +3; if neither is within
reach, the gate fails and the test stops. The grades 25 and 10 and the amounts are those of the plan signed on 2026-12-02 and of the
amendment. LIMIT says that the sky is unlike the law at 0.8 to 1 of the modelled boost. It does not exclude a weaker boost.

**5. The bootstrap.** 2,000 resamples of the pairs. A resample counts for a letter only if all four values of T in that same resample
are strictly on the letter's side: T > 0 for DETECTION and SUPPORT, T < 0 for LIMIT; T = 0 does not count. A letter stands only if at
least 1,900 of the 2,000 resamples count. The word, the threshold on T and the clauses on T_q and T_4 are read on the sky itself. The
line of the signed plan and the reason for applying it in this form are in the amendment, item 6; the outcome under the two other
forms (word and threshold in 95 and in 80 per cent of the resamples), counted jointly in the same way, is printed beside the result and
changes nothing.

**6. The order and the gates.**
1. Pull A: errors and quality columns of the candidates. No motions.
2. The 36 fit tables on the real errors (9 to 12 hours of computing).
3. Power mark 2 on mock skies built on those tables (the two hypotheses resolve; LIMIT and an upward letter within reach).
4. Pull B1: the motions of the close pairs (0.2 to 2 kAU, where the law predicts a boost below 2 per cent). They fix the nuisance
   posterior and are checked for goodness of fit.
5. Before any wide pair is pulled, on mock skies built on the real tables: power mark 3 (the two hypotheses resolve; LIMIT and an upward
   letter are each reached in at least 0.50 of the mock skies of their truth; at most 0.20 of mock skies are stopped at the read); the
   error rates (at most 2 wrong words in 200 skies per truth and at least 160 of the 200 completed); three truths outside the model,
   with the share of very eccentric orbits differing between close and wide pairs (at most 5 wrong letters in 50 skies each). The
   definitions are in the appendix, sections 6, 9 and 10.
6. Pull B2: the motions of the wide pairs. The read, once. The bootstrap. Test 4, reported beside an upward letter; it moves nothing.

A mock sky is drawn from one half of the simulated populations, and its T is computed only with the other half, so it has fewer values
than the real sky: two at the power marks (both deciding readings, one direction) and one at the error rates. Its close-pair step, which
decides whether it counts as completed, uses both halves, as that of the real sky does. The rules are applied to the values it has, as
the appendix states in sections 6 and 10. Every gate is pass or STOP. A stop before pull B2 leaves the wide pairs unread and ends this
registration. From the start of pull B2 every way of not completing spends the pairs and counts 0.

**7. What is fixed, and when.** At the signature: this page, the appendix, the list of pairs and every program of the test (the pull,
the tables, the decision, Test 4), each named below by its SHA-256. Pull A starts only after the commit that holds this page is public.
From then on nothing is changed: a defect found later is a STOP, not a repair, and so is a difference between a program and this page
on a rule that the page names. The list of section 13 of the appendix is verified from the committed registration before each pull, after
the last table and before power mark 2, before the read and before each resume of it, and before each step after the read; fewer lines
than stated, or a line that is not OK, is a STOP.

**8. Four further readings.** The same test with the noise correlation between the two Gaia releases at its two extremes (0 and 1), for
both values of H0, is computed after the read with the same frozen programs and published within seven days after pull B2. A different
word or the opposite sign of T in any of them is printed as a flag beside the letter. No number moves by them.

**9. What this test cannot do.** T compares two models. If both describe the real pairs badly, T picks the less bad one. The guards
against that are the word LIKE NEITHER, the goodness-of-fit checks on the close and the wide bins, the stops when a nuisance sits on the
end of its grid, and the truths outside the model at the gates. They are guards, not a proof: a letter from this test is evidence within
the model of the appendix, section 4.

**10. Publication.** Whatever the outcome: the four values of T, the word, the letter or its absence, the bootstrap counts under all
three forms, the flags of section 8, Test 4 if an upward letter holds, and every archive job id with its creation time, within seven
days after pull B2. If the test stops or fails, what exists is published, what does not exist is marked as not available with the
reason, and the stop or failure is recorded; if no archive job of pull B2 was created, within seven days of the recorded stop.

**Programs (SHA-256).** The eight entry points of the test; section 13 of the appendix lists them with the modules they import, the
inputs they read and the checks run before the signature.

```
9c25bb67e2e2c624efb43a6087648139c45a7a4642cba660ff41f503208972bc  calcs/dr4_wb1_pull.py
e75265b1cb8486276ba38113e33d82016e6784860d13905e9233cbe5f8582de2  calcs/dr4_wb1_data.py
af4de61ccd7091134fc782afe23e54e2e418a5ca0595d1f09333bf73647f01bd  calcs/dr4_wb1_real.py
b544fec9a9ae8ce78573bd5a08fbbbbb68f19b1ccaa2cd187b1ed4173f9d6587  calcs/dr4_wb1_real_run.py
c8a4a90d7c948a8c6bca4c6cb6848d8f9ab90ed2c4c43b2707927566fe6cf0c1  calcs/dr4_wb1_real_queue.py
bd7f45c5a54997043f35856998fb4de297155b8ee56cbdd602a90bd666a73d59  calcs/dr4_wb1_real.sh
291d4944fdb90cb555571f9bb01183363a6a43d4e8207b0f0cb60cf796850e6a  calcs/dr4_wb1_decide.py
d954e76ea673517a409a068b6d4e3d0d9f36f8a75b83d860fb420140b10df9a3  calcs/dr4_wb1_test4.py
```

**Signed.** The author's word: "sign, go", 2026-12-19 11:25 UTC.

# Appendix: the sample, the model and the gates

This appendix belongs to the one-page registration of the test on wide binary pairs not read in Gaia DR4. The page states the decision
rule; where the page and this appendix differ, the page holds; where the page and the amendment (DR4.md §9C) differ, the page
holds on how a rule is applied, and the cells and their amounts are those of the amendment. Its section numbers match those cited in the programs' comments and
outputs; a finer citation in a program is explained by the program's own comment. Where page and appendix do not spell out an
operation, the frozen decision program named in the page is the definition.

## 2. Sample

- The list: data/dr4_t3b_sample_candidates_v4.csv, written by calcs/dr4_t3b_sample_v4.py; 38,772 pairs. Its SHA-256 is that of the
  lines "source_id1,source_id2", each ending in a newline, sorted as pairs of integers (calcs/dr4_wb1_model.py L165-166):
  df46c118e218d09a6bccd09747f1599ba088d0be91a8a65f7baef3a1acb1eae7.
- The pairs come from the El-Badry et al. catalogue (Zenodo 4435257) and are selected from its EDR3 columns alone: every cut of Paper 1's
  Table 1 except its precision cut, with both parallaxes above 4 mas (250 pc), and a precision cut of 0.03 km/s taken on forecast DR4
  errors (each star's EDR3 errors times the median DR4/EDR3 ratio of its magnitude bin on the pairs already read). Paper 1's 14,071 pairs
  are excluded; 14,070 of them are the pairs read in DR4 before (the descriptive read of PREREG-DR4-T3T4.md A3, whose match lost one
  pair). No pair or star is shared with them.
- Separation bins, on the catalogue's EDR3 projected separation: [0.2, 2), [2, 6), [6, 20), [20, 50) kAU, holding 27,418, 7,355, 3,338
  and 661 pairs. The first is the close bin; the other three are the wide bins.
- Strata: the four quartiles of the larger DR4 ruwe (Gaia's goodness-of-fit measure of a single-star solution; high values point to an
  unseen companion) of the two stars, cut at the 25th, 50th and 75th percentiles (linear interpolation) over the kept pairs after pull A
  and frozen as numbers; a value equal to an edge goes to the cleaner stratum. The three with the lower ruwe are the clean strata. DR4
  companion labels never define them and select no pair; they are looked up only after the result is written, for description.
- Never read before the test: the EDR3 and DR4 velocities of these pairs. In every model run the catalogue's proper motions and radial
  velocities are replaced by 0 and NaN before anything is computed. Membership is never recomputed from DR4; separation, parallax, masses,
  photometry and chance-alignment probability keep their EDR3 values.
- Lost pairs: a pair is lost if either star has no single DR4 counterpart by the rule of Test 3 (PREREG-DR4-T3T4.md A3 (a)), or a missing
  ruwe or proper-motion error. At most 5 per cent may be lost overall and at most 5 per cent in each wide bin; otherwise STOP.

## 4. The model, with the readings

- Hypotheses: Newtonian gravity (amplitude 0) and the Cadoni-Tuveri law at its predicted strength (amplitude 1), nu(y) = 1/(1 -
  exp(-sqrt(y))), a0 = c H0 / 2 pi, in its quasi-linear field form with the Sun's observed field (2.1456e-10 m/s^2) read as the total
  field, angle-averaged. A third node, amplitude 0.8, stands for a weaker law (the unmodelled reductions: two bodies of comparable mass, an
  estimate of up to 0.04 in v/v_N near 6 kAU that has not been verified here; the Sun's field known to about 10 per cent). It serves the
  reference skies and their close-pair fits only.
- Two boost tables, for H0 = 67.4 and 73.0 (a0 1.042e-10 and 1.129e-10 m/s^2).
- The two-epoch model of PREREG-DR4-T3T4.md Section 4: observation over a span of 5.28 yr with DR4 errors, leakage of a companion's orbital
  motion L(u) = 3(sin u - u cos u)/u^3 with u = pi x span / period, epoch advance 1.43 yr; with the read time uniform over each orbit's
  radial period (stage 4QK). Selection-side inflation 3.0; each candidate takes the depth parameters of a development pair of its bin.
- Nuisance axes, all marginalized with flat priors on these nodes:
  - noise factor, per stratum, the multiple of the candidates' own formal errors: 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8,
    16.5;
  - second width, an extra velocity dispersion added in quadrature to the scaled errors, one for all strata and bins (km/s): 0, 0.045,
    0.10, 0.20;
  - velocity-scale spread, per stratum, the pair-to-pair scatter (standard deviation in natural logarithm) of the scale of a pair's
    velocity: 0, 0.1, 0.2, 0.3;
  - companion motion scale, the factor on the velocity that an unseen companion adds to a star: 0.25, 0.35, 0.5, 0.7, 1.0, 1.4;
  - far-star fraction, the share of unbound fly-by pairs mixed into each bin: 0.05, 0.10;
  - eccentricity weight, the share of orbits at eccentricity 0.95 to 0.995: 0.10, 0.15, 0.20; the power-law index of the eccentricity
    distribution is fixed at 1.05;
  - companion fraction of the close bin, f_c: 0.10, 0.15, ..., 0.35 (the f_c box); of the wide bins, f_w = f_c + delta with delta in
    {-0.10, 0, +0.10}, on the nodes 0 to 0.50, 0.05 apart. The box may grow once by two nodes at an end (to 0 or to 0.45) by the edge rule
    (section 10).
- Companion fractions off the grid: in the readings a combination (f_c, f_w) whose f_w is not a node between 0 and 0.50 is left out, and
  the flat prior is renormalized over the combinations kept, so that a value of f_c that keeps fewer combinations carries less prior
  weight. A truth drawn for a reference sky whose f_w falls outside 0 to 0.50 takes the nearest end.
- Populations: six simulated populations of 500,000 orbits, 31, 101, 202, 303, 404, 505, in two halves, A = {31, 202, 404} and B = {101,
  303, 505}; within a half the model probabilities of the populations are averaged. T of a sky drawn from one half is computed only with the
  other half, never with its own; the real sky is read with each half (a "direction"). The close-pair step of a mock sky at the error
  rates is read on both halves (section 10).
- Readings: a reading is one boost table with one option for the correlation between the noise of the EDR3 selection and of the DR4
  observation. Two deciding readings: the correlation "nested" (the ratio of the DR4 to the EDR3 error of each pair, capped at 1), with
  each boost table. "In every reading" in any rule means these two, each in both directions: four values. The 36 tables with the
  correlation nested are built before the read.
- Four further readings (correlation 0 and 1, both boost tables) are built after the read with the same frozen builder and read with the
  same frozen decision program in a step that moves no number: per reading and direction it fits the close-pair posterior of those tables
  on the read's close bin and box, draws from it the truths of power mark 3 (2,000 reference skies per truth, seed base 20261221 +
  70,000,000), drawn as those of the read are (noise factors held as in section 6, the other nuisances from the close-pair posterior of
  those tables conditioned on them), and reads the real sky. Their T and word are published within seven
  days after pull B2. Their word is formed without the wide-bin comparison and is compared with the test's word before that comparison; a
  different word or the opposite sign of T in any of them is printed as a flag beside the letter.

## 5. The statistic

T = ln Z(1) - ln Z(0) on the three clean strata, Z the joint likelihood of all four separation bins with the nuisances shared as the
tables share them, summed over every nuisance node with its prior. T is not conditioned on the close-pair posterior, which serves the
reference skies, the edge rule and the goodness of fit only. T_q is the same quantity on each clean stratum alone and T_4 on the four
strata together. The bootstrap recomputes T on each resample with the tables, the strata edges and the reference skies fixed.

## 6. Reference skies, the word, the power marks

- Reference skies: of the real sample's size per stratum and bin (from the manifest), drawn from one half and read with the other; 500
  per truth at power mark 2 (seed base 20261220), 2,000 at power mark 3 and for the read, which use the same skies (seed base 20261221).
- Truths before pull B1 (power mark 2): Newton at amplitude 0 at each corner of (f_c 0.10 or 0.35, delta -0.10 or +0.10, eccentricity
  weight 0.10 or 0.20) and at the centre (f_c 0.20, delta 0, weight 0.15): 9 truths; the law at amplitude 1 and at 0.8 at the same nine
  points: 18 truths. Their noise is the setting "as DR4" (the noise factors below, the second width 0.045 km/s), the companion motion
  scale 0.5, the other nuisances those of the Newtonian truth "as EDR3" (the nodes the EDR3 clean strata prefer).
- Truths after pull B1 (power mark 3 and the read): they differ only in delta (-0.10, 0, +0.10): three for Newton, three for the law at 1
  and three at 0.8. The noise factor is held at "as DR4": 1.2 in the cleanest stratum, 0.9 in the second, 3.0 in the third (the rule of
  calcs/dr4_wb1_forecast_spec.md, addition of 2026-12-17 12:55 UTC, on the grid of the addition of 17:55 UTC), and 6.0 in the fourth (the
  best node of the corrected EDR3 tables at amplitude 0). Every other nuisance, the second width included, is drawn jointly from the
  close-pair posterior of the drawing half conditioned on those noise factors; a combination at zero likelihood on that slice is never
  drawn, and a slice of zero mass is a STOP before pull B2. Mock skies with the noise off these held nodes gave no wrong letter (the
  second set of mock skies outside the model, commit a46ed3d).
- The central truth of a hypothesis is its truth with delta 0.
- The word, per reading and direction: p_N is the largest over the Newtonian truths of the reference ensemble in use of the share of
  reference skies with T at or above the real T; p_L the largest over the law's truths of that ensemble of the share at or below it; q_L
  the largest over the law's truths of the share at or above it, q_N the largest over the Newtonian truths of the share at or below it.
  The truths are 9 Newtonian and 18 of the law at power mark 2; 3 and 6 at power mark 3, at the read and at the error rates; one and one
  (the central sets of Newton and of the law at 1) in the second reading. LIKE THE LAW: p_L >= 0.05, p_N <= 0.01
  and q_L >= 0.01. LIKE NEWTON: p_N >= 0.05, p_L <= 0.01 and q_N >= 0.01. LIKE NEITHER: p_N <= 0.01 and p_L <= 0.01, or the conditions of
  a word hold except its own last one (q_L or q_N below 0.01). UNDECIDED otherwise. The test has a word only if the four agree.
- Wide-bin comparison: for the word's hypothesis, per reading and direction, the deviance 2 sum n ln(n / (N p)) over the occupied cells
  (20 velocity by 6 angle cells per bin) of the three wide bins of the clean strata, with the model probabilities conditional within
  stratum and bin, at the best node (the joint node of largest likelihood) of the fit on all four bins; set against 500 reference skies of
  the central truth of that hypothesis (amplitude 1 for the law, 0 for Newton), each refitted to its own best node; if the share of them
  with a deviance at or above the real one is below 0.01 in both directions of a reading, the word becomes LIKE NEITHER. It is applied only at the read of the real sky, never to mock skies (power marks, error rates,
  eccentricity truths).
- Second reading: the real sky and the central reference skies of Newton and of the law at 1 are read again with delta in {-0.20, 0,
  +0.20}, combinations off the grid left out as above; a word follows from those two sets alone, per deciding reading and direction like
  the main word. It binds for the upward letters and for LIMIT alike: a letter stands only if this word is the letter's word in each of the four.
- Power marks: checks on mock skies, built on the real tables, of what the test can return. A mock sky is one of the first central
  reference skies of a reading, drawn from one half and read with the other half in each deciding reading (two values of T); in its own
  reading it is left out of its own set. The overlap o of a reading and direction is the share of the Newtonian reference skies at or above
  the midpoint of the medians of T of the two central sets, plus the share of the reference skies of the law at 1 below it, each the
  largest over the truths; RESOLVING if in every reading and direction the median under the law is above the Newtonian one and o is at most
  0.10. The reach of LIMIT is its share among the Newtonian mock skies; the reach of an upward letter its share among the mock skies of the
  law at 1 (the law at 0.8 is reported beside); stopped skies stay in the denominator. A letter is within reach if the smallest of its
  shares over the boost table as truth and the drawing direction is at least 0.50. A mock sky stopped at the read stays in the
  denominator and still counts for a letter if it meets the letter's conditions; the stop is judged by its own share alone.
- On a mock sky, "each of the four" means the values it has: two at the power marks (both deciding readings, in its one direction), one
  at the error rates and the eccentricity truths (one reading, H0 = 67.4 with the correlation nested). Its word is the word of its reads
  only if they agree. The second reading is applied per mock sky in its one direction at power mark 3 and at the eccentricity truths,
  against the central sets of each reading read again with the wider box, not at power mark 2. A mock sky counts as stopped at the read
  when, in at least one deciding reading, the same end of the same axis (section 10) is in its stop set under both amplitudes in its one
  direction.
- Power mark 2 (before pull B1): the first 500 central reference skies are the mock skies; no bootstrap and no second reading; a mock
  sky counts for a letter when the letter holds on the sky itself in both its reads. The share of mock skies stopped at the read is
  printed only.
- Power mark 3 (before pull B2): the first 200 mock skies of each case, each with 100 resamples, with the second reading binding. In
  form C a mock sky counts for a letter when the letter holds on the sky itself (word, threshold and stratum clauses in both its reads)
  and, in at least 95 of its 100 resamples, T is strictly on the letter's side in both its reads in the same resample. The share of mock
  skies stopped at the read, counted on the 200 of each case, must be at most 0.20 for both central truths in every drawing direction
  and for both boost tables as truth; this condition applies at power mark 3 only.
- Near the mark, at power marks 2 and 3: a quantity is near when the largest o lies in 0.08 to 0.12, or when a letter's reach (its
  smallest share over boost tables and directions; at mark 3 in form C with the second reading binding) lies in 0.45 to 0.55; both bands
  include their ends. At mark 2 this applies to every letter; at mark 3 to LIMIT and DETECTION, and to SUPPORT only if it is, or may
  become, the letter in force. A near quantity makes the verdict NEAR, which writes no gate. The mark is then run once more with the seed
  base raised by 500, and each near quantity passes only if both runs put it on its passing side; otherwise the hypotheses count as not RESOLVING or
  the letter as not within reach. The mark's rule is then applied once to the result, with no further repeat. The share of mock skies
  stopped at the read (mark 0.20) has no band.

## 7. The letters and the bootstrap

| Letter | It needs, in each of the four | Moves 35 by |
|---|---|---|
| DETECTION | the word LIKE THE LAW; T >= 25; T_q > 0 in each clean stratum and T_4 > 0 | +6 |
| SUPPORT | the word LIKE THE LAW; T >= 10; T_q > 0 in each clean stratum and T_4 > 0 | +3 |
| LIMIT | the word LIKE NEWTON; T <= -10; T_q < 0 in each clean stratum and T_4 < 0 | -3 |

Only one upward letter exists, and power mark 3 says which, before any wide pair is pulled: DETECTION alone if it is within reach;
otherwise SUPPORT alone if it is within reach, and a sky with T >= 25 then earns SUPPORT and +3; if neither is within reach, the gate
fails and the test stops. The reaches of the two are computed independently.

Bootstrap: 2,000 resamples of the pairs, drawn with replacement within each stratum and separation bin, the same resample for every
reading and direction, seed 20261222. A resample counts for a letter only if all four values of T in that same resample are strictly on
the letter's side: T > 0 for DETECTION and SUPPORT, T < 0 for LIMIT; T = 0 does not count. A letter stands only if at least 1,900 of
the 2,000 resamples count (form C). The word, the threshold on T and the clauses on T_q and T_4 are read on the sky itself. The outcome
under form A (the letter's word and its threshold on T in every value of the resample, equality with the threshold counting as met, in
at least 95 per cent of the resamples) and form B (the same in 80 per cent), counted jointly in the same way, is printed beside the result
and changes nothing.

## 9. The order: pulls and gates

Every program of the test (the pull, the tables, the decision, Test 4) is frozen at the signature and named in the page by its SHA-256;
pull A starts only after the commit that holds the page is public; from then on nothing is changed, and a defect found later is a STOP.

1. Pull A: for each star its DR4 identifier, reference epoch, solution type and parameters, quality flag, proper-motion errors and their
   correlation, ruwe, goodness-of-fit and visibility columns, G magnitude and the origin of the astrometry; pull A as written holds no
   position, proper motion, parallax or radial velocity. The match between the releases is the local match of Test 3 (the match inside the archive is not available
   to an anonymous user): during it the EDR3 positions, proper motions and G of both stars are in memory, the positions moved to the DR4
   epoch and the EDR3 G are uploaded, the DR4 positions returned are dropped before pull A is written, and only counts are printed. A
   manifest of the kept pairs with stratum and bin is written and its SHA-256 committed, in the gate file of pull A, before the tables
   are built. Pull A holds no motion: if one of its requests fails or is cut off by the archive, pull A is run again; every attempt
   stays in the job record and is published.
2. The fit's own checks for each of the 36 tables; a table whose fit reports failed checks is never built again: STOP. A build that ended
   with an error or was interrupted may be made again from the same inputs with the same frozen programs.
3. Power mark 2: the two hypotheses RESOLVING, LIMIT within reach, and DETECTION or SUPPORT within reach.
4. Pull B1, for both stars of every kept pair of the close bin: proper motions and parallax from the DR4 table of single-star solutions,
   only rows with astro_pipeline = 3; and the radial velocity and its error from the DR4 main source table, by identifier (DR4 parallax: a co-read, not used
   in the read). The close-pair fit,
   the edge rule and the close-bin goodness of fit (section 10).
5. Before pull B2: power mark 3 (RESOLVING, LIMIT within reach, an upward letter within reach, the stopped share at most 0.20); the error
   rates and the three truths of the eccentricity weight (section 10).
6. Pull B2, for both stars of every kept pair of the wide bins: the same two requests as pull B1. The read, once.

Each of B1 and B2 must return both stars of every kept pair of its bins with the identifiers of the manifest and motions that are not
missing; a pull that does not is repeated once, then STOP. Pull A and pulls B1 and B2 read the same archive table, by the same source
identifier, with the same condition astro_pipeline = 3, and pull A further requires the six-parameter solution (or, failing that, both
proper-motion errors present) and finite proper-motion errors, so a pair kept at pull A has its row for B1 and B2; the one case not
excluded, finite errors beside a missing motion, would be a STOP. Velocities use these single-star solutions, with the turn of
the east and north directions between the two stars removed and the perspective term taken with the DR4 radial velocity of a star where
present, else its EDR3 one, else none. Each gate writes a gate file; each pull starts only on the gate files of the gates before it. Every
gate is pass or STOP; a stop before pull B2 leaves the wide pairs unread and ends this registration.

The five gate files, each naming the list's SHA-256 and the manifest it rests on, and the steps that require them:
- data/dr4_wb1_gate_A.txt, written by the data side (calcs/dr4_wb1_data.py) after pull A.
- data/dr4_wb1_gate_mark2.txt, written by the decision program after power mark 2.
- data/dr4_wb1_gate_B1.txt, written by the decision program after the close-pair step.
- data/dr4_wb1_gate_mark3.txt, written by the decision program after power mark 3.
- data/dr4_wb1_gate_rates.txt, written by the decision program after the error rates and the eccentricity truths.
Required, step by step:
- Pull A: no gate file (it requires the registration committed and public, and the programs equal to the commit).
- Every table fit: the gate of pull A.
- Power mark 2: the gate of pull A.
- Pull B1: the gates of pull A and power mark 2.
- The data side's step for the close pairs: the gates of pull A and power mark 2.
- The close-pair step: the gate of power mark 2, and the gate hash the data side recorded for it.
- Power mark 3: the complete result of the close-pair step (PASS), not its gate file.
- The error rates: the gate of pull A, when their parts are combined and their gate is written.
- Pull B2: the gates of pull A, power mark 2, the close-pair step, power mark 3 and the error rates.
- The data side's step for the wide pairs: the gates of pull A, power mark 2, the close-pair step and power mark 3. The gate of the error
  rates is required by pull B2 and by the read, not by this step.
- The read: the gate of power mark 3; the gates of power mark 2, the close-pair step and power mark 3 equal to those the data side
  recorded; and the gate of the error rates.
- Test 4: the gates of pull A, power mark 2, the close-pair step and power mark 3, each equal to the one the data side recorded.
- The further readings: no gate file; they require the read's complete result, the result of power mark 3 it used and its data file.

## 10. Checks before the read: firewall, edge rules, goodness of fit, the stop at the read

- Firewall (DR4.md §8.2, L610-613: no sky likelihood on DR4 until (a) the loader identity, (b) the manifest six-gate audit and (c) the power gate
  pass), applied for this test in three parts, a change in form that the signature covers:
  (a) Loader identity, applied for this test as its own regression of the data path, together with the identities of the tables'
  builder and of the decision program listed below, in place of the cut-ladder regression of DR4.md §8.4, which belongs to Test 3's path
  and was passed for it (PREREG-DR4-T3T4.md Section 10). In calcs/dr4_wb1_data.py the bins and cells, the mass table, the axis turn and
  the cut ladder are calls into the loader and builder of Test 3; the relative velocity, perspective term, tangential velocity, angle,
  mass and separation are the loader's arithmetic copied line for line; the choice between the DR4 and the catalogue radial velocity is
  new code. The regression is checks B1 to B3 of calcs/dr4_wb1_real_checks.py, on the DR4 rows of the 14,070 pairs already read (Test 3's
  pulls put into this test's formats): B1, with the axis-turn correction off, the data table equals the stored table of Test 3
  (data/stage9i_tables_t3dwn_31_BE.npz) bit for bit; B2, with the correction on (commit eead484), the velocities, angles, separations and
  strata histograms equal those of Test 3's loader bit for bit; B3, the radial-velocity rule equals an independent recomputation with
  largest difference 0. These checks and the identity checks below are run once before the signature on the frozen programs, on EDR3
  data and mock skies, and for B1 to B3 on the DR4 rows of the 14,070 pairs already read; no row of a pair of this test is used. Their
  outputs are committed with the programs; no program checks them again at run time. Outputs, their producers and outcomes:
  - data/dr4_wb1_real_checks.txt, by calcs/dr4_wb1_real_checks.py (the builder's checks, B1 to B3 among them): 26 of 26 PASS
    (SHA-256 f565fc2afc064130db4a074ac28abd2032f9abb07ff0fca858abbff45443121f). The stored table of check B1,
    data/stage9i_tables_t3dwn_31_BE.npz, is kept locally and is not in the repository; its SHA-256 is
    4e1de2f06262a58e1f7d8318667bd600c9730ea2ebff286d26a4be04e03cb506.
  - data/dr4_wb1_checks_source.txt (SHA-256 a0946372b86b6559b4a0ad3f8a86675728da530c1bb18a02b193293b240e5ecc), by
    calcs/dr4_wb1_checks.py: the wrapper's source at every default equals stage 4QK's, 1 of 1 PASS.
  - data/dr4_wb1_checks_identity.txt (node 0; SHA-256 9b19b00c3fc2bd18476ff12fb3a3ec30e882f7ecaaa8a4de6338908f3e61689a) and
    data/dr4_wb1_checks_identity_20261217T080813Z.txt (node 1.0; SHA-256
    5d68cc1aca61b48db7dd702365f005d73731d97b53178c7324a42a27b57eed7d), by calcs/dr4_wb1_checks.py: the tables at nodes 0 and 1.0 equal
    those of stage 4QK bit for bit, 4 of 4 PASS each.
  - data/dr4_wb1_real_identity.txt (SHA-256 62a455e1278a147ca302c4c854b1bf4384ea1543a69b707123eb809b79914211), by the builder of the
    real tables: it reproduces a forecast table bit for bit.
  - data/dr4_wb1_k_identity.txt, by calcs/dr4_wb1_k_identity.py: the 36 tables of set k equal the forecast tables on their common grid,
    PASS, 36 of 36 (SHA-256 acf7923d07ad003a46a0673e9bf4c739d0180e81a9732dbbf0d262dd6ca6f779).
  - data/dr4_wb1_decide_trial_gate4ql.txt and data/dr4_wb1_decide_trial_gatefull.txt, by the decision program at the SHA-256 of
    section 13 (291d4944...): data/stage4ql_read.txt reproduced on the EDR3 tables, 26 of 26 PASS (SHA-256
    eb0ce487565cd567f108524e8964d3934f439e3c9fdc4b3c0d70211782590d7d); the full identity gate, node 0 equal bit for bit between the two
    boost tables among its checks, 139 of 139 PASS (SHA-256 172f46884005bb484f9ebd53c6d1703ae08996369a13d45b638dd4717e3a4949).
  - data/dr4_wb1_pull_dry.txt, by the pull script's dry mode and self-tests: 136 of 136 (SHA-256
    52c12aa893dd0d12837fffe09869f2ee912839031f96241359e63ef2105b0420).
  - data/dr4_wb1_chain_rehearsal.txt, by calcs/dr4_wb1_chain_rehearsal.py: the rehearsal of the whole chain on mock pairs at small
    sizes (pull stand-in, data side, builder, decision program, Test 4, the gates between them), 46 of 46 steps PASS (SHA-256
    46783d62f1ed1651c16accf7b3d10daf2ac0ae48529a03489822701a15e71a0b). It tests the hand-overs, not the power: at its sizes (20
    reference skies) power mark 2 returned STOP after its one repeat, wrote no gate, as the rule requires, and the later steps ran on
    a stand-in for its result that the output labels as such.
  (b) Manifest: for Test 3, PREREG-DR4-T3T4.md Section 10 records that, with the DR4 inputs added, calcs/stage9h_manifest.py ended with
  DATA-VERIFIED and calcs/stage6q_worldtable.py printed PASS for its six gates. For this test the manifest of pull A is recomputed by
  calcs/dr4_wb1_data.py (step gateA), which writes the gate file data/dr4_wb1_gate_A.txt; the steps that require it are those
  listed in section 9. The six-gate audit of Test 3 is not run by any program of this test.
  (c) Power: power marks 2 and 3, the error rates and the eccentricity truths, recorded in the gate files of section 9 (the error
  rates and the eccentricity truths share one); which step requires which gate file is listed there and is not repeated here. The
  decision program checks the grids of every table it loads by value against those the table set declares (section 4;
  calcs/dr4_wb1_decide.py, load_run_x).
- Edge rule, on the close-pair posterior with the two amplitudes averaged with equal weight, read in any reading or half: more than 0.10
  on an end of the f_c box grows the box by two nodes at that end for all readings and halves, every reading is read again once on the
  grown box, both ends may grow in the same pass, and more than 0.10 on the new upper end 0.45 is a STOP; the lower end 0 cannot be
  negative and never fires. STOP before pull B2 if more than 0.10 lies on the highest second width (0.20 km/s), or more than 0.5 on an end
  of the eccentricity weight, on the top velocity-scale spread of a clean stratum, or on an end of the companion motion scale. The box
  fixed when every deciding reading and half has been read on it is the one power mark 3 and the read use.
- Close-bin goodness of fit: the deviance 2 sum n ln(n / (N p)) over the occupied cells of the close bin of the three clean strata at the
  best node of the close-pair fit; p is the share of 500 mock close bins, drawn at that node from the drawing half and refitted, whose
  deviance is at least the real one; STOP if p is below 0.01 in both directions for either hypothesis in any reading.
- Stop at the read: STOP if, in at least one reading, the same axis (for the noise factor and the spread: of the same clean stratum) has
  more than 0.5 of its posterior on the same end (top noise factor, top spread, top second width, an end of the companion motion scale,
  an end of the eccentricity weight, an end of the f_c box in use, the lower end 0 excepted) under both amplitudes and in both
  directions. The wide pairs have then been read and are spent; the cell is 0.
- Error rates (gate): three truths (Newton, the law at 1, the law at 0.8), 200 mock skies each, drawn at the centre of the box (f_c 0.20,
  weight 0.15) with the noise "as DR4", the offset delta cycling through -0.10, 0 and +0.10 by sky index, seed 20261223, in one reading
  (H0 = 67.4, correlation nested); for its T and its word each sky is read in its one direction, with the half it was not drawn from,
  the drawing half alternating with the index. A wrong word is only the word of the other hypothesis (LIKE THE LAW on a Newtonian sky; LIKE NEWTON on a sky
  of the law at 1 or 0.8); LIKE NEITHER and UNDECIDED are not wrong words. A sky is completed unless the edge rule stops it at its close-pair step, read on both
  halves of its one reading with the two amplitudes averaged (the STOP clauses of the edge rule, including more than 0.10 on a grown upper
  end 0.45); the stop at the read is not evaluated there and does not count against completion, nor does the close-bin goodness of fit.
  No bootstrap and no wide-bin comparison. Pass: at most 2 wrong words of 200 and at least 160 completed, per truth.
- Eccentricity truths (gate): Newton with the eccentricity weight 0.15 in the close bin and 0.10 in the wide bins; the law at 1 and at
  0.8 with 0.15 close and 0.20 wide; 50 skies each, offset 0, read as the error rates are. A wrong letter in the upper count is a letter of
  the wrong direction (DETECTION or SUPPORT on a Newtonian sky, LIMIT on a sky of the law) that holds on the sky and whose word with the
  wider allowance of the second reading is that letter's word, counted without the wide-bin comparison. STOP if it occurs in more than 5
  of the 50 skies of any of the three.

## 11. Test 4

The matched band count of PREREG-DR4-T3T4.md Section 14 on the DR4 velocities of these pairs, with two changes: its expectation comes
from the close-pair fit, not from a fit of the counted pairs, and the companion box is marginalized as in the read. It is computed and
reported if an upward letter holds, and moves no cell. The cell is written only after the Test 4 read has been made and its outcome
recorded, a failed read included; no outcome of it changes or blocks the amount.

## 12. Reporting, resume, deadline

- Verification of the programs and inputs: the list is read from the registration as committed at the signature, not from the working
  copy, and verified from the repository root with
  `git show <commit of the signature>:PREREG-DR4-WB1.md | grep -E '^[0-9a-f]{64}  ' | sha256sum -c`
  The output must hold exactly N lines, N as stated in section 13, and every line must read OK; fewer lines, or one not OK, is a STOP.
  The commit's hash is recorded with each output. The moments: before each of the three pulls; after the last table is built and before
  power mark 2; before the read and before each resume of it; before each step made after the read (Test 4, the tables of the four
  further readings, the further readings). Every output is published with the result. This is the check for the modules that no program
  verifies at run time, and for them it is what the resume rule below means; the programs' own checks stay as they are (the pull script
  against the committed tree, the decision program's own SHA-256 across steps and resumes). The verification shows that the files are
  those of the list at each of its moments; it cannot show that a file was not changed and restored in between, and no check on the
  machine that runs the test can. From the signature until the last step made after the read no file of the list is edited.
- Compiled files: after the first verification and before pull A, every bytecode cache directory under calcs/ is removed once, so that
  every program is compiled from the verified sources. The sources must remain unchanged thereafter; the later verifications establish their
  identity only at the stated moments.
- Versions, as read on 2026-12-19 05:56 UTC: Python 3.13.2 on Windows 11 (10.0.26300); numpy 2.5.1; scipy 1.18.0; astropy 8.0.1;
  cupy-cuda12x 14.1.1 (CUDA runtime 12.9.79); NVIDIA GeForce RTX 5090, driver 610.88. They are read again before the read, and a change is
  printed beside the result. It is not a stop: the machine's updates are outside the test, and the fit checks of each table guard the
  numbers.
- Sizes: in the real class the decision program refuses every option that changes a size and reads the real table set only, so the sizes
  of the real run are the program's defaults, those stated in this appendix.
- Settings: the pull script and the data side take the candidate list from a setting (WB1_LIST) whose default names an earlier, smaller
  list; for this test they are run with the setting v4, the list of section 2. The table builder fixes that setting itself and accepts
  the gate file of pull A only for that list, and every gate file names the list's identifier hash (section 2).
- The read writes no result unless it is complete. After an interruption or an error it may be run again only by an explicit resume flag,
  which verifies that the program, the data file and every table have the SHA-256 recorded when the attempt began; the outcome is the
  first complete result, and every resume is reported. Nothing of a result is printed before the result file exists.
- From the start of pull B2 every way of not completing spends the wide pairs and counts 0. The outcome becomes final seven days after the
  creation time of the first archive job of pull B2: if no complete result exists then, it is FAILED, the cell is 0. The four further
  readings (section 4) are published within the same seven days.
- If the test does not complete, what exists is published, quantities that do not exist are marked as not available with the reason,
  and the failure is recorded; the deadline and the cell of 0 stand. If the test stops before any archive job of pull B2 was created,
  this is published within seven days of the recorded stop.
- Published whatever the outcome: the four values of T, the word, the letter or its absence, the bootstrap counts under forms A, B and
  C, the flags of the four further readings, Test 4 if an upward letter holds, and every archive job id with its creation time.
- The result file also records the cell that DETECTION and LIMIT alone, without SUPPORT, would give under this test's definitions; when
  SUPPORT is the letter in force and T is at least 25, this figure reads +6 beside the cell of +3. It is a record for the reader and moves
  nothing: the cell is the one of section 7 and of the page.

## 13. Programs and inputs (SHA-256)

Lines "SHA-256, two spaces, path", verified as section 12 states. N = 63: the 55 lines of this section and the 8 lines of the page's
"Programs" block, which repeat entry points listed here; the command reads every such line of the registration. The list file's hash stands below; the identifier hash of the list
(df46c118..., section 2) is what the programs check.

Pull
```
9c25bb67e2e2c624efb43a6087648139c45a7a4642cba660ff41f503208972bc  calcs/dr4_wb1_pull.py
```
Tables
```
e75265b1cb8486276ba38113e33d82016e6784860d13905e9233cbe5f8582de2  calcs/dr4_wb1_data.py
af4de61ccd7091134fc782afe23e54e2e418a5ca0595d1f09333bf73647f01bd  calcs/dr4_wb1_real.py
b544fec9a9ae8ce78573bd5a08fbbbbb68f19b1ccaa2cd187b1ed4173f9d6587  calcs/dr4_wb1_real_run.py
c8a4a90d7c948a8c6bca4c6cb6848d8f9ab90ed2c4c43b2707927566fe6cf0c1  calcs/dr4_wb1_real_queue.py
bd7f45c5a54997043f35856998fb4de297155b8ee56cbdd602a90bd666a73d59  calcs/dr4_wb1_real.sh
```
Decision
```
291d4944fdb90cb555571f9bb01183363a6a43d4e8207b0f0cb60cf796850e6a  calcs/dr4_wb1_decide.py
```
Test 4
```
d954e76ea673517a409a068b6d4e3d0d9f36f8a75b83d860fb420140b10df9a3  calcs/dr4_wb1_test4.py
```
Shared modules (imported or executed on the run's path)
```
cb75d41efcdc0f1e9d5bdf34091ebe20502bfd5c2986c2dbafa9ba46aff92f21  calcs/dr4_wb1_power_full.py
6d804232ae50ff94856198774a4206582202e1bfe6c8b58d2264e463ccc23390  calcs/dr4_wb1_model.py
ff8fbe0325e0837e362f9319aa8fcf3d34f248e2cf359e38d7b07a9176e7ab82  calcs/dr4_wb1_run.py
68f269cae2849be11ea5a7dd34d0bf69bacfa883bf760dc9cabf4d6ec7a3cace  calcs/stage9i_finealpha.py
0656d1d8da6b2dc839b1a1a25547840fd59a477d5b2a52f81ab041609f592bc2  calcs/stage9j_stdext.py
e2680b22cb1c53c77b388656436c090ec7c5fdd0399b4434ec1d2f0b650aa7ca  calcs/stage2b_population.py
1e163162ecc35dc2742efa74b625da0109728b2b2bc7e8a393ee7c60eb54566a  calcs/dr4_t3_gates_b.py
b6d876d219ab343d09a63b8abb86622281dd5f63350b715815ce7f825d702d86  calcs/stage4qk_run.py
2c1e922b3c21ca2cae2ae94396b2550e3c1d0e81bca9b4c898a6e30ecdd7c537  calcs/stage4qk_phase.py
c0018f6337daae2737f48e3b8c903d8f7af35e32af0ddb0a86faaa9c0de92a98  calcs/stage4qg_runk.py
63321eeb0a9366c80b349d570247d6250bde1d876b7ea4b09e111bce05e7ed32  calcs/stage4qg_run.py
3388a98ac8c263faeea3a93e66058ceaa58383be2ce5570e3d03a4364d53044c  calcs/stage4qg_depth.py
ba47e0bcab715e0a85732e5f5ebc175d72337655f9ea021f6e542fdef2423376  calcs/stage4qf_depthfree.py
ffda16e88892d8052c716f323dd9d8515522195c9b32e531dc6d0c98e5a6256f  calcs/stage4qf_edges_run.py
246be4908f1789341f58a2a3edd7177ab9d60e271960793c9a67b2e0a11da759  calcs/dr4_t3_loader.py
751e8767130e3b447c531493f5cb01c108597b80d3ecd5cb160e0f3ab64f77ac  calcs/dr4_t3_build.py
3d8f2ef32c451856d02ab5970fa18c9fe5d36a72776926ef4afc6234466facc4  calcs/dr4_t3_tap.py
c9f6b40fd901557e481379ea98cf3c42947c5640d74c9eac2053d813a49fcb15  calcs/dr4_t3b_sample.py
8066e57571c26401a1d11200da41c47439237b9ffa03ba8d06f63f2643ed8af7  calcs/dr4_road_counts.py
f62d6cecd2c4cfc932fd3cca18e08c7280f2fa2f315c3894cf111ca1fc21dd9f  calcs/dr4_t3_read.py
87d15973714db35df28c75a31b51d30cbebd77f03aa67f0df537b71f541a0e7d  calcs/stage4qi_read.py
3a34a76f8d459857de8f112c6d87fc50d80c5941fd2ff791583dc0014d1f3018  calcs/stage4qh_read.py
3af643cd4d5ce7fc112720df23b467e88726d64d959d40b32f78b42777a932f9  calcs/stage4qh_extra.py
9552d1ff79f50b8f64b536106f18e6e0b9d706e2c5ef04158c327c54d6f0df97  calcs/stage4qh_synth.py
97400be18f7638d4e8ef1454d6d6ad490716be31ea7d7f400c0754afbba136ec  calcs/stage4qg_read2.py
168d6443f16d153aec6e98e5a130d0535d74860bec320489b7c7c2f0ba8521db  calcs/stage4qg_read.py
562a17f0ea0344e24e898a3a00f4d281b77bf7ac184a615d9f0847bec28e3962  calcs/stage4qg_split.py
6151bd8f0d8fec402f74397941edda8cd677fd3d07521d151585ba6a63beb3fd  calcs/stage4qg_synth.py
13f5d9a47087fd2bb12872b13e49d1cf195aac9015eca83f9ff95e5491f24149  calcs/stage4qf_edges_read.py
35e5a394a162a97a95376877323a1236b202d9b730ee71eb51015ca63044860f  calcs/stage4qf_realizations_read.py
84dd5c3df65a684d0ee7b9e9dad8f46730c00fe1afeceaab32064c3a007c0e56  calcs/stage4qe_reads.py
daebdf7e475c66766f54ab42444771d6b268b9e99f97d47cab5f4f38184fca0c  calcs/stage4qd_edr3_refit.py
```
Fixed inputs (data/edr3_binaries.fits.gz is not in the repository: it is the public catalogue file fetched by calcs/fetch_inputs.py)
```
4e715f43767f81b14be152f5b1d69090b5f430b17ac5a80d2cc1e69a5ae44c52  data/dr4_t3b_sample_candidates_v4.csv
5460b819f42e234936f86574dcf6d3ceacd9c45643361ceb454d9df468b86d2e  data/efe_boost_be_h674.npy
f82e768ff68e3b1765292141842216507bc668183c9a732fc6e3166b6a1d3ed2  data/efe_boost_be_h730.npy
412bffb442e8d3136612ecec4b6a7f9f19ac8bfc18e0835aedd91d762e4f35fe  data/efe_boost_be_g1p2.npy
d975a59c6df8794d23922c49109e4a701791e06a2394cc008c30f3ec133f874a  data/efe_boost_simple_g1p2.npy
252614851d5d5a2c49cb40529c447e02a4bf480fb6065f60e0a29e24b1ef587d  data/stage7jz_prior.npz
059908f5008acde36c377dbd66a7927d85a43201aec2aad847884d396361e621  data/stage8lb_read.txt
00d5fb3fabb4e59a583abb7ffca736d459605d3e6df2c444b1019f8ecd4725e5  data/stage4ql_read.txt
709c68b577c88f7360db1a4b005d5081f90a14601f1cdfd454d7a605a3bd191d  data/dr4_wb1_power_full_trialmulti.txt
1d06e423bdb6e121e442bb53fd36d18db19c8cb8f5579b71bbdce46a9af97ac5  data/dr4_t0_ids.csv
6d67d12bf15f6c579e4072aecbb995e8ce13f057ba1dc83115e7046d9c13bacf  data/edr3_binaries.fits.gz
```
Checks run before the signature (section 10)
```
803ea895a5e8f96aef8a1df8938a9811408dac64a459d98623db54616e876b5a  calcs/dr4_wb1_real_checks.py
da2241f3b387310a51a32d5a206553df49a1c2445fc87eef12ae91c998f25fed  calcs/dr4_wb1_k_identity.py
046089822b9ac0a01e3f432bee80ac96a6b772d3021b4e06018f1bcccc473622  calcs/dr4_wb1_checks.py
3f57e988c384dd1b53a940d0f82efa5cb1284e7a5e3c99b03252d7af26ef9a2e  calcs/dr4_wb1_chain_rehearsal.py
```
