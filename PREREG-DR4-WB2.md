# Test WB2 in Gaia DR4: registration

**Status: in force** from the commit that publishes it with the list of files by hash (section 10). The dated
amendment of DR4.md (section 9D, commit 230e089) is committed alone before it; both are public before any motion of a wide pair is requested from the
archive.

Test WB2 is the successor of test WB1 (PREREG-DR4-WB1.md, registration commit 0e54dee), which stopped on 2026-12-20 at its close-pair
step, before the wide pairs were pulled (commit 3b4b686). By that registration a stop before the pull of the wide pairs leaves them
unread, and they may enter a later test under a new registration and a new dated amendment. This is that registration.

**Authorization.** The author authorized a successor test with the cells unchanged on 2026-12-20, in answer to the report of the
stop of WB1. The changes of section 3 were made after that word and are reported to the author with this page.

**How to read this page.** The registration of WB1 holds word for word, with every "WB1" read as "WB2", except where this page says
otherwise. Where the two differ, this page holds. The changes are listed in section 3 and are the only ones. The programs of this
test were copied from those of WB1, and their comments and printed lines still cite sections of PREREG-DR4-WB1.md; such a citation
points at the rule as it is carried here.

## 1. What is tested

Newtonian gravity (amplitude 0) against the Cadoni-Tuveri law at its predicted strength (amplitude 1), on the relative velocities of
the wide pairs of the list frozen for WB1: 38,727 kept pairs of 38,772, of which 11,348 lie at projected separations of 2 to 50 kAU
(7,350, 3,337 and 661 in the three wide bins). The hypotheses, the boost tables (H0 = 67.4 and 73.0), the observable, the list, the
kept pairs, the bins and the strata edges (larger DR4 ruwe: 1.0226, 1.0716, 1.4386) are those of WB1.

## 2. What has been read, and what has not

- Read: the DR4 errors and ruwe of all pairs (pull A of WB1); the DR4 motions of the 27,379 close pairs (0.2 to 2 kAU; pull B1 of
  WB1, 2026-12-20); in the look that followed the stop (DR4-WB1-CLOSE-LOOK.md, plan 694bd33, results 6e3d7dc), the EDR3 motions of the
  same close pairs.
- Not read: any motion of the 11,348 wide pairs, in DR4 or in EDR3. No archive job requesting their motions has been created. They
  are fetched once, by pull B2, after the gates of section 5.
- What the close pairs say about the hypotheses. The log evidence of the law minus that of Newton on the close bin alone, over the two
  boost tables and the two halves of the simulated populations, is between -0.19 and +0.89 under WB1's way of fitting the close pairs
  (three clean strata, one companion fraction; computed afterwards in the look, the stopped step forms no such quantity), and between
  -1.20 and +0.14 under the way of section 3 with WB1's weight nodes (data/dr4_wb1_look_fit.txt). The change moves it towards Newton
  by 0.35 to 1.23 (mean 0.84). The node added in section 4 receives 0.000 of the posterior; the value with it was not computed.
- The close pairs were used to choose how the close pairs are fitted (which strata are clean, how the noise of the truths is drawn,
  the weight nodes); a reader should weigh this registration as written after them.

## 3. The changes from WB1, and why

The look found the data side sound and found three things about the model (LOG.md, third line of 2026-12-20;
data/dr4_wb1_look_data.txt, data/dr4_wb1_look_fit.txt). The third ruwe quartile of this list (ruwe 1.07 to 1.44) holds real excess
motion of the kind unseen companions make, which one companion fraction for all strata cannot describe. The noise the close pairs ask
for is larger than WB1 assumed. And the two cleanest quartiles prefer a larger weight of very eccentric orbits than the grid held.

1. **Clean strata.** The first two ruwe quartiles (larger ruwe at most 1.0716) are the clean strata and carry the test. T is computed
   on the two clean strata and T_q on each of the two. "Each clean stratum" in every rule of WB1 means these two. In the close-pair
   posterior the third and fourth strata are read given the nuisances fitted on the clean strata, each with a noise factor and a
   velocity-scale spread of its own (in WB1's program the fourth was read so; its text does not say it). T_4 is computed on the four
   strata together as in WB1. Wide pairs: 4,501 and 3,554 in the clean strata, 1,722 and 1,571 in the third and fourth.
2. **T_4 is reported and is no clause of a letter.** T_4 is computed and printed as in WB1. Its sign was a clause of every letter
   there. Here it is not. Fitted alone, the third and fourth strata ask for a different eccentricity weight than the clean strata
   (0.10 against 0.20, by 12.8 to 56.0 in log evidence on the box 0.10 to 0.35 and 12.8 to 45.2 on the box 0 to 0.45), and, read given the
   clean strata's nuisances, both sit on the top node of their noise grid. The sign of T_4 would be the sign of a fit already known to
   fail for them. A letter needs the word, the threshold on T and the sign of T_q in each clean stratum.
3. **Eccentricity weight.** Nodes 0.10, 0.15, 0.20, 0.25, with a flat prior as on WB1's nodes (section 4). The tables for 0.25 are
   built by the builder of WB1 on the same errors and grids.
4. **Companion-fraction box of the close bin.** 0 to 0.35 from the start, which is the box the rule of WB1 had grown to on these close
   pairs. The upper end may still grow once to 0.45 by that rule; more than 0.10 on 0.45 is a STOP. The lower end 0 never fires. With
   the fraction near 0.05 the offset -0.10 of the wide bins leaves the grid, as +0.10 does at 0.45: in a fit such a combination is left
   out and the prior renormalized (WB1 appendix, section 4), and a truth drawn there takes the end node (WB1 appendix, section 6).
5. **The noise of the truths.** Nothing is held. Every nuisance of a truth, each stratum's noise factor included, is drawn jointly
   from the close-pair posterior. This holds for the reference skies, the mock skies of power mark 3 and the error-rate skies. WB1
   held the noise factors at values assumed beforehand (1.2, 0.9, 3.0, 6.0); these close pairs reject those of the second to fourth
   strata (the first's 1.2 keeps 0.07 of its posterior).
6. **Error-rate skies.** Each is drawn at one joint draw of the posterior of the real close pairs (the result of gate 1: that of the
   half the sky is drawn from, at the truth's own amplitude, with the boost table H0 = 67.4), with the offset of the wide-bin
   companion fraction cycling through -0.10, 0 and +0.10, and is then read as in WB1: its own close-pair step, its own reference
   skies, its word. Three truths (Newton, the law at 1, the law at 0.8), 200 skies each. Marks as in WB1: at most 2 wrong words of 200
   and at least 160 completed, per truth. The counts are also printed split by the noise factor of the first stratum in the truth
   drawn for the sky (at most 1.5; 1.8 to 3.0; 4.2 and above) and by its second width.
7. **Truths outside the model.** Drawn as the error-rate skies with offset 0, 50 skies each for Newton, the law at 1 and the law at
   0.8. A wrong letter is an upward letter on a Newtonian sky or LIMIT on a sky of the law, counted as for WB1's eccentricity truths
   (WB1 appendix, section 10).
   - Eccentricity truths (gate; WB1's mark: STOP if a wrong letter occurs in more than 5 of the 50 skies of any of the three): the wide
     bins one weight node lower than the draw's weight for Newton and one node higher for the law; at an end of the grid the end node,
     and the number of such skies is printed. The same with two nodes is run with the gate and reported with it, and is no gate.
   - Width truths (gate; STOP if a wrong letter occurs in more than 2 of the 50 skies of any of the six). Quiet wide bins: the close
     bin as drawn, the wide bins with the second width 0 and the noise factor of each clean stratum at 1.2. Loud wide bins: the wide
     bins with the second width one node higher than drawn and each clean stratum's noise factor two nodes higher, clamped at the ends.
     The third and fourth strata as drawn. They are here because the close pairs put the second width at 0.10 km/s, and in other pairs
     an added width read free per separation bin fell with separation and went away at a lower eccentricity weight (IDEA-INDEX.md,
     row of 2026-12-16 on the added velocity width): the width of the close pairs may not be the width of the wide pairs.
8. **Power mark 2 is not run.** It guarded the fetch of the close pairs, which are fetched. The upward letter in force is decided at
   power mark 3 by the rule of WB1 (DETECTION if within reach, otherwise SUPPORT if within reach, otherwise STOP). Where a program
   of WB1 that this test still uses requires the gate file of power mark 2 (the data of the close pairs carry its hash), WB1's own
   gate file stands as it is (section 10).
9. **Order and interruptions.** Section 5 replaces the order of WB1 from the close-pair step on; section 7 says what an interruption
   after the fetch means.
10. **The four further readings are not made under this registration.** WB1 was to read the same test with the noise correlation
   between the two releases at 0 and at 1 after the letter (its page, item 8); no number moved by them. Their tables were never built:
   96 tables for the four weight nodes, an estimated 32 hours of computing from the 4 hours that the 12 tables of this test took, and
   the queue program of this test builds the nested correlation only. If a letter stands, these readings are made afterwards under a
   dated plan committed before their tables are built, as a description beside the letter. They move no cell and are no part of the
   outcome. Without a letter they are not made.

Nothing else is changed: the two-epoch model, the other nuisance grids (noise factor 0.9 to 16.5, second width 0 to 0.20 km/s,
velocity-scale spread, companion motion scale, far-star fraction), the offset of the wide-bin companion fraction, the reference skies
and their seeds, the word, the thresholds on T (25, 10, -10), the second reading, the bootstrap in form C, the wide-bin comparison, the
edge rule's limits, the close-bin goodness of fit, the stop at the read, the near-the-mark repeats, Test 4 and its role, and the
rules of publication.

## 4. Fixed from the close pairs

The eccentricity weight nodes are 0.10, 0.15, 0.20, 0.25. The node 0.25 was added to WB1's three because the two clean strata put the
whole posterior on 0.20, the top node, with WB1's nodes. In each of the four (boost table, half), with the two amplitudes averaged,
the close-pair fit under section 3 with the nodes 0.10 to 0.25 puts 1.000 of its posterior on 0.20 and 0.000 on 0.25. The line set
before the tables for 0.25 were built was to add 0.30 as well if the share on 0.25 exceeded 0.2 in any of the four (the program
prints the line; the queue of data/dr4_wb2_tables_dry.txt holds the tables for 0.30 for that case). It did not, and 0.30 is not
added. In the same fit no STOP clause of the edge rule fires (data/dr4_wb2_decide_trial_setting_fixed.txt). The configuration (clean
strata, weight nodes, box, the role of T_4) is in calcs/dr4_wb2_cfg.json; the decision program prints its SHA-256 in every output,
stores it in every result and refuses a result made under another configuration.

## 5. Gates, in order

Every gate is PASS or STOP. Each gate's record is committed and pushed before the next step starts. The list check (the SHA-256
verification of the files of section 10, as in WB1 appendix, section 12) is run before gate 1, before the error rates, before power
mark 3, before pull B2, before the data side, before the read and each resume of it, before Test 4 and before the cells; a line that
is not equal is a STOP.

1. **Close-pair step** on the 27,379 close pairs: the edge rule and the close-bin goodness of fit of WB1 (appendix, section 10), read
   on the clean strata of section 3. STOP leaves the wide pairs unread.
2. **Error rates and the truths outside the model** (section 3, items 6 and 7). They need the result of gate 1 and run after it.
3. **Power mark 3** (WB1 appendix, section 6): RESOLVING, LIMIT within reach, the upward letter in force within reach, at most 0.20
   of the mock skies stopped at the read. Otherwise STOP, and the wide pairs stay unread.
4. **List check**, then **pull B2**: the motions of the 11,348 wide pairs, once.
5. **The read**, once, with its bootstrap, second reading and wide-bin comparison.
6. **Test 4** if an upward letter holds; then the **cells**.
7. Within seven days of the first archive job of pull B2: everything that WB1 publishes whatever the outcome (its page, item 10, and
   appendix, section 12), except the flags of the four further readings (section 3, item 10).

## 6. Letters and cells

DETECTION: the word LIKE THE LAW, T at least 25, T_q > 0 in each clean stratum. SUPPORT: the same with T at least 10. LIMIT: the word
LIKE NEWTON, T at most -10, T_q < 0 in each clean stratum. Each in all four values of the test, with the bootstrap and the second
reading of WB1. The cells are those of DR4.md section 9C, carried to this test by the dated amendment 9D: DETECTION +6, SUPPORT +3,
LIMIT -3, anything else 0, on the anomaly-real number 35. The mechanism number 8 does not move.

## 7. Stops and interruptions

A STOP before the first archive job of pull B2 leaves the wide pairs unread and ends this registration; what exists is published and
the stop recorded. The pairs may then enter a later test only under a new registration and a new dated amendment.

From the creation of the first archive job of pull B2 the wide pairs are spent: whatever the outcome, no other registered test is made
on them, and an outcome other than a letter is cell 0.

- An interruption that is not a result (a power cut, a restart of the machine, an outage of the archive, a program stopped by an
  error of the machine) is resumed with the explicit resume flag of the step and the same frozen programs, inputs and queries; the
  pull has at most two attempts, as in WB1. This holds for the read as well, also when it has ended with an error after computing
  values of the real sky and has printed them: the frozen program recomputes the same values, and the list check before the resume
  shows that nothing was changed.
- The decision program and Test 4 are never changed after this registration. A defect of theirs found later is a STOP, as in WB1.
- The two programs that fetch and assemble the wide pairs and compute no statistic (calcs/dr4_wb2_pull.py, calcs/dr4_wb2_data.py) may
  be corrected if one of them ends with an error before the data file of the wide pairs exists. The correction is made from the
  error message alone, no motion is printed or inspected, and it is committed with its reason before the rerun; it replaces its line
  of the hash list in a dated addition to this page and changes no query, no column, no rule and no number of this registration.
  These two were written for this test, and the archive path cannot be rehearsed without requesting the wide pairs.

## 8. Weaknesses known beforehand

- How the close pairs are fitted, and the clean set, were chosen after the close pairs were read, on the close pairs alone. With
  WB1's weight nodes the fit of section 3 did not hold the edge rule (the eccentricity weight sat on its top node); gate 1 rests on
  the new node.
- The strata do not agree on the eccentricity weight when each is fitted alone (the first prefers 0.20 or more, the third and fourth
  0.10), in step with ruwe. The weight may be standing in for something else that fattens the same part of the velocity
  distribution. The letters assume that the weight of the wide pairs lies within one node of that of the close pairs; the two-node
  truths show what happens beyond.
- The close pairs do not pin the noise of the cleanest stratum: with 0.79 to 0.81 of the posterior on a second width of 0.10 km/s,
  its noise factor is spread from 0.9 to 8.4 times the formal error (0.04 to 0.06 on 11.8). The truths are drawn over that range.
  The second stratum's sits on 11.8 (0.75 to 0.78), one node below the top, with 0.10 to 0.13 on the top node.
- The companion motion scale has 0.43 to 0.49 of its posterior on its top node 1.4, close to the line of 0.5 at which the edge rule
  stops; with a companion fraction near 0.05 the close pairs say little about it. A sky that crosses the line at the read is stopped
  there, which is cell 0; power mark 3 counts how often mock skies do.
- Nuisances are fitted where the hypotheses agree and carried to where they differ. An added width fitted on the close pairs may be
  absent in the wide pairs; a Newtonian model that is too broad could then take up part of a real boost. The width truths measure the
  wrong letters in that case on mock skies; they do not show that the real wide pairs are like either of them.
- The offset of the wide-bin companion fraction (-0.10, 0, +0.10; 0.20 in the second reading) is the guard against a companion
  population that changes with separation; a larger change, or a change of the companions' velocities, is not covered.
- The two halves of the simulated populations disagreed in WB1 on the second width for the same close pairs (0.000 against 0.142 on
  its top node): the model histograms carry simulation noise on axes the data constrain weakly.
- The error rates are measured on skies drawn from the model, apart from the truths of section 3 item 7. They bound the wrong words
  of the model's own skies, not of every sky.
- With two clean strata the thresholds on T (25, 10, -10) are unchanged, so the letters are harder to reach than with three; without
  the clause on T_4 one veto of WB1 is gone.

## 9. Checks made before the registration

The checks use mock skies, the tables and the DR4 rows of the close pairs, which are read; no row of a wide pair.

- The decision program in its identity mode (every setting at WB1's value) reproduces WB1: the record of the stopped close-pair step
  line for line apart from the clock, the run time, the result name and the configuration line; WB1's full identity gate (139 of
  139); an error-rate sky with T equal as floats (data/dr4_wb2_identity.txt).
- In the settings of this test and with WB1's weight nodes, its close-pair posterior equals the independent computation of the look,
  to three decimals in every printed share (data/dr4_wb2_newmode.txt).
- One sky of each kind of truth drawn and read end to end at small size (data/dr4_wb2_rates1.txt). The prior of Test 4 over the
  companion fractions equals that of the read (data/dr4_wb2_prior.txt).
- These checks ran before the weight nodes and the role of T_4 were written into the configuration file, whose SHA-256 was then
  7880316d... and is fea0f58b... as registered; the programs are those of section 10.
- The new tables differ from WB1's in the eccentricity weight alone: the configuration was compared field by field before the build
  (data/dr4_wb2_tables_dry.txt), and the builder's gates pass on each of the 12 finished tables, whose hashes are in
  data/dr4_wb2_tables_sha256_25.txt. After the build, the first comment line of three programs of the table queue (a reference to
  this page in place of a working note) and one line of the dry-run script (where it puts its temporary directory) were changed; no
  line that the build executes. The versions that ran the build are not in the repository.
- The whole chain rehearsed at small sizes on mock pairs, from the close-pair step to the cells, with the hand-over to the fetch and
  to the data side by stand-ins and an interrupted and resumed read (data/dr4_wb2_chain_rehearsal.txt). It tests the hand-overs,
  not the power.

## 10. Files by hash

The list has 262 lines. A file may stand in more than one block; the check reads every line. The check is
calcs/dr4_wb2_listcheck.py, which reads the lines from this page as committed.

# WB2 list of files by SHA-256 (calcs/dr4_wb2_listcheck.py make), machine clock 20261220T142214Z

Programs (the entry points and their closure by imports and shell command lines)
```
8066e57571c26401a1d11200da41c47439237b9ffa03ba8d06f63f2643ed8af7  calcs/dr4_road_counts.py
751e8767130e3b447c531493f5cb01c108597b80d3ecd5cb160e0f3ab64f77ac  calcs/dr4_t3_build.py
246be4908f1789341f58a2a3edd7177ab9d60e271960793c9a67b2e0a11da759  calcs/dr4_t3_loader.py
f62d6cecd2c4cfc932fd3cca18e08c7280f2fa2f315c3894cf111ca1fc21dd9f  calcs/dr4_t3_read.py
3d8f2ef32c451856d02ab5970fa18c9fe5d36a72776926ef4afc6234466facc4  calcs/dr4_t3_tap.py
c9f6b40fd901557e481379ea98cf3c42947c5640d74c9eac2053d813a49fcb15  calcs/dr4_t3b_sample.py
e75265b1cb8486276ba38113e33d82016e6784860d13905e9233cbe5f8582de2  calcs/dr4_wb1_data.py
6d804232ae50ff94856198774a4206582202e1bfe6c8b58d2264e463ccc23390  calcs/dr4_wb1_model.py
cb75d41efcdc0f1e9d5bdf34091ebe20502bfd5c2986c2dbafa9ba46aff92f21  calcs/dr4_wb1_power_full.py
9c25bb67e2e2c624efb43a6087648139c45a7a4642cba660ff41f503208972bc  calcs/dr4_wb1_pull.py
af4de61ccd7091134fc782afe23e54e2e418a5ca0595d1f09333bf73647f01bd  calcs/dr4_wb1_real.py
bd7f45c5a54997043f35856998fb4de297155b8ee56cbdd602a90bd666a73d59  calcs/dr4_wb1_real.sh
c8a4a90d7c948a8c6bca4c6cb6848d8f9ab90ed2c4c43b2707927566fe6cf0c1  calcs/dr4_wb1_real_queue.py
b544fec9a9ae8ce78573bd5a08fbbbbb68f19b1ccaa2cd187b1ed4173f9d6587  calcs/dr4_wb1_real_run.py
ff8fbe0325e0837e362f9319aa8fcf3d34f248e2cf359e38d7b07a9176e7ab82  calcs/dr4_wb1_run.py
fc1ff0c7838fd77eab130b85465c25666286244253a3f737d0c9ec51d9866802  calcs/dr4_wb2_data.py
4965a0bc0b756877f3a563d91e72f0042e92e4eda2b979f2faf4115cb0f02df6  calcs/dr4_wb2_decide.py
e1593764376fd324f9b1a71a0dca6645ff193ce135e32ff1524ff00930dfc032  calcs/dr4_wb2_listcheck.py
dca262ba8d1b4b9d2b24a90dfcdff3ce1139c92d791937b9046fd5c8358b63f7  calcs/dr4_wb2_pull.py
f50162295b15f0b1ae6b97b39a53d26657e27555321fcc82afa46a78b0aa031c  calcs/dr4_wb2_tables.sh
2f23a29b4a909753dfb0ae73c7711b85f227e80a23648423f7acf538973548f6  calcs/dr4_wb2_tables_queue.py
7824c9fb773da50966243a7e53137f81cb424a6b3dcd2eba065d2a504a49ceed  calcs/dr4_wb2_tables_run.py
e2c4573c1340d85eb7c171c397f52b4e29a2874c4182c251fb844d522c33eabf  calcs/dr4_wb2_test4.py
daebdf7e475c66766f54ab42444771d6b268b9e99f97d47cab5f4f38184fca0c  calcs/stage4qd_edr3_refit.py
84dd5c3df65a684d0ee7b9e9dad8f46730c00fe1afeceaab32064c3a007c0e56  calcs/stage4qe_reads.py
13f5d9a47087fd2bb12872b13e49d1cf195aac9015eca83f9ff95e5491f24149  calcs/stage4qf_edges_read.py
ffda16e88892d8052c716f323dd9d8515522195c9b32e531dc6d0c98e5a6256f  calcs/stage4qf_edges_run.py
35e5a394a162a97a95376877323a1236b202d9b730ee71eb51015ca63044860f  calcs/stage4qf_realizations_read.py
3388a98ac8c263faeea3a93e66058ceaa58383be2ce5570e3d03a4364d53044c  calcs/stage4qg_depth.py
168d6443f16d153aec6e98e5a130d0535d74860bec320489b7c7c2f0ba8521db  calcs/stage4qg_read.py
97400be18f7638d4e8ef1454d6d6ad490716be31ea7d7f400c0754afbba136ec  calcs/stage4qg_read2.py
63321eeb0a9366c80b349d570247d6250bde1d876b7ea4b09e111bce05e7ed32  calcs/stage4qg_run.py
c0018f6337daae2737f48e3b8c903d8f7af35e32af0ddb0a86faaa9c0de92a98  calcs/stage4qg_runk.py
562a17f0ea0344e24e898a3a00f4d281b77bf7ac184a615d9f0847bec28e3962  calcs/stage4qg_split.py
6151bd8f0d8fec402f74397941edda8cd677fd3d07521d151585ba6a63beb3fd  calcs/stage4qg_synth.py
3af643cd4d5ce7fc112720df23b467e88726d64d959d40b32f78b42777a932f9  calcs/stage4qh_extra.py
3a34a76f8d459857de8f112c6d87fc50d80c5941fd2ff791583dc0014d1f3018  calcs/stage4qh_read.py
9552d1ff79f50b8f64b536106f18e6e0b9d706e2c5ef04158c327c54d6f0df97  calcs/stage4qh_synth.py
87d15973714db35df28c75a31b51d30cbebd77f03aa67f0df537b71f541a0e7d  calcs/stage4qi_read.py
b6d876d219ab343d09a63b8abb86622281dd5f63350b715815ce7f825d702d86  calcs/stage4qk_run.py
68f269cae2849be11ea5a7dd34d0bf69bacfa883bf760dc9cabf4d6ec7a3cace  calcs/stage9i_finealpha.py
```

Programs named by a string literal in a program above (one step; may be executed or only named)
```
95717a132929969d07190bfe92abb1122f82c56adf5c803d4eee850ab7dbad03  calcs/dr4_t3_cmp.py
86904aa38639feded2faff8768d9cba568a551b53830079fa131c38d9d292821  calcs/dr4_t3_cs1414.py
1e163162ecc35dc2742efa74b625da0109728b2b2bc7e8a393ee7c60eb54566a  calcs/dr4_t3_gates_b.py
d84e2ea761c9028b5de141a71c31e3909fcb720487d8411c51ff314e66ae6047  calcs/dr4_wb1.sh
046089822b9ac0a01e3f432bee80ac96a6b772d3021b4e06018f1bcccc473622  calcs/dr4_wb1_checks.py
291d4944fdb90cb555571f9bb01183363a6a43d4e8207b0f0cb60cf796850e6a  calcs/dr4_wb1_decide.py
b36d47c256e994d3bd96f69c397ec0b57afa7f764f5c8034f889d3d2da45d730  calcs/dr4_wb1_look_fit.py
9f05c3d3d3dbce784dd265608ef8e920bac4b8f84bc140846355567795ecadc3  calcs/dr4_wb1_power.py
d954e76ea673517a409a068b6d4e3d0d9f36f8a75b83d860fb420140b10df9a3  calcs/dr4_wb1_test4.py
377a5adc5b0764e011d5a87a03fd64db9bf73884dad7e17de0edcdfbfbcc037c  calcs/dr4_wb2_chain_rehearsal.py
1d75abd698cae3a851fa6fc224018c8c3286a6b865433dd61366e9f332582120  calcs/dr4_wb2_checks.py
deabb3d5362018ea1f061988bb39a485c8fbf3a9d41b52504117c0e6568fcec5  calcs/dr4_wb2_tables_dry.py
6485ed3069966c2b60d885c40bb510a7ab96afd0851eb1e2d5981c06d0ca0d00  calcs/paper1_figures.py
ea15be6ace110731310982fa9958aaf8a9fa059e4eec89b054eaceabee4732ec  calcs/stage11b_r1read.py
38fd0472584a82b030f27a4b58739e18794bb871335ddb85f05faa647aac3d26  calcs/stage11e_paperreads.py
90b1a8fc5938f853c7798a9f582b83e11a0e981d0d147070c4c413426c423e33  calcs/stage11f_stratacomp.py
bdb00e67d8fff4b33cbcb7eeb7ea6e445bc906f46abedf0dfe93dea49e2cb615  calcs/stage11g_censusmatched.py
e405c3897ceedfede82052b552366a3b25a27f719e082c086b4916b5f04ad95e  calcs/stage11h_fcompladder.py
da8fc5c5271a5e09a682cb2b8ec2a6cb0f239f59462022461b2987d00b515f4e  calcs/stage12a_kernel_read.py
e2680b22cb1c53c77b388656436c090ec7c5fdd0399b4434ec1d2f0b650aa7ca  calcs/stage2b_population.py
945035749bef9971e95738e178a451c512c82d187d4b440a75d1cb964df3c720  calcs/stage4q_ceilingcheck.py
6f6a2739cfe1fa1b11137b5f6519d98f899138c456daa9fa84cea6eb7c2f4808  calcs/stage4q_perspective.py
6dd5b6a90ce9ac03d0055c5376e58c9d3d4c84a3dd1e4d716ce6ae6b1d8948dd  calcs/stage4qe_strata_c20.sh
ba47e0bcab715e0a85732e5f5ebc175d72337655f9ea021f6e542fdef2423376  calcs/stage4qf_depthfree.py
7ee09d5a948ba905cdd581d99988d294366234b12583f9904fdf5fddfc5fcd4e  calcs/stage4qf_edges.sh
d253c8945521a640b6c91c45d07a9b804841d85254495f64ae0e17787c309e52  calcs/stage4qf_realizations.sh
11c431588474ef60a90303a66703ec2b1c5202a0f97c97ac0a644c0911f01280  calcs/stage4qf_synth.py
319198db74c7ccace598721268e9a6b23c88a58c4eeb86a42a7e43833d630ae5  calcs/stage4qg.sh
505b7857580956e603deba20dd329cd785d685464b93082d23bb45ad386cc3f9  calcs/stage4qg_gates_body.py
f785199bfb70ae2b08b8c6bac5933ae9abd44b516dd8ad161e8849d601a8b179  calcs/stage4qg_identity.py
5e63149eb862fd27db43c0bf30b0cab515e3577d978eaadb70bb88f2771412be  calcs/stage4qg_more.sh
fde57e742e56331526c1e7ceafea35f6a0a6cdae67125e35ab993fef99035714  calcs/stage4qg_split3.py
9ee980ea8f84d30e1f93713325b14a7b914ca8c961fb28655cb018c48b5e5a0c  calcs/stage4qh.sh
dd507abd5327c13960113962fd2d6fcf38a1cdb83eecec59b3c357a5d06a0300  calcs/stage4qh_runk.py
3b4a9a4f473334820b426b583e92b1e6dbe13d0764317b537403a62ebf1c2422  calcs/stage4qi.sh
f833ec616c1b317b09485ccb408a17116009c44dff58b93b75eee98d7e49524b  calcs/stage4qk.sh
2c1e922b3c21ca2cae2ae94396b2550e3c1d0e81bca9b4c898a6e30ecdd7c537  calcs/stage4qk_phase.py
2eae7eb6a2b1282803de7617ee031f4ddc5d52fa8b69ca3797d3241eff00dfe7  calcs/stage7j_marginal.py
0c7db08b38db569c6940203009847a5d7a5fe767b826fbd00810a4ee8215527d  calcs/stage7jz5_eread.py
26b0246a8b26b835554faf8470af7af218023d4997a03f87f41ec7b2b513dbea  calcs/stage7jz_read.py
b36068ea5f7ce235b6331f607bd40efa61cdba8acd94dd1ee771a229a135cb76  calcs/stage7ka_median.py
0656d1d8da6b2dc839b1a1a25547840fd59a477d5b2a52f81ab041609f592bc2  calcs/stage9j_stdext.py
```

Checks run before the signature
```
1d75abd698cae3a851fa6fc224018c8c3286a6b865433dd61366e9f332582120  calcs/dr4_wb2_checks.py
377a5adc5b0764e011d5a87a03fd64db9bf73884dad7e17de0edcdfbfbcc037c  calcs/dr4_wb2_chain_rehearsal.py
```

Configuration
```
fea0f58b923821bc21a6932763d80c4d0160ff78211d40d31f7ce2faaf186c0f  calcs/dr4_wb2_cfg.json
# data/dr4_wb2_setting.txt: absent now
```

Tables (WB1's set q: 36 ids, 3 files each; WB2's new tables by their hash lists)
```
c99b7f01ac5d55d57ae21eafc9ac26b5a030f79562a50f1a5cf0f829980e24dc  data/stage9i_finealpha_t3wb1q674w10rnp101.txt
14b59c95159e918d9c1976acd130ef5f71776390dbeb5b2445256fe4f956fdb4  data/stage9i_tables_t3wb1q674w10rnp101_101_BE.npz
107ae6f12a85ff9be031d400c74f4c6951087282020cb9bca6264c38a44246d7  data/stage9i_lpp_t3wb1q674w10rnp101_101_BE.npy
d4db08a4fdfcce16cfd7a231c4a212d108762373339fcf702407486f7a732f88  data/stage9i_finealpha_t3wb1q674w10rnp202.txt
12701bcfd635e989adceb4e63ec3cef96ea3b9574df3560e0e1148ac3178bd2b  data/stage9i_tables_t3wb1q674w10rnp202_202_BE.npz
c9af71793387a8e37ceb144145d7cb6a7d5ea1528e59c39c7593fddfdd6cf3bb  data/stage9i_lpp_t3wb1q674w10rnp202_202_BE.npy
ea355c886b6d7488d626683fbac0c519f50c0afa2262099c7d5a54dcad2582b0  data/stage9i_finealpha_t3wb1q674w10rnp303.txt
f900bcc159c07c1c87e7fc76630c473184f2a321effd990d32965d742b39ea62  data/stage9i_tables_t3wb1q674w10rnp303_303_BE.npz
c1a44835af56003f3a37bfd4e57183e45abe9ea8fe658bbbb8f39897bcad0916  data/stage9i_lpp_t3wb1q674w10rnp303_303_BE.npy
8e02ca6c5f6b60f5b243b868b849a0ee68eab9c1dd474bc72e44202e102d3951  data/stage9i_finealpha_t3wb1q674w10rnp31.txt
cae5f01e9d1d8922f1881484958395945503a5955c3289cc8a74171c509f4b4e  data/stage9i_tables_t3wb1q674w10rnp31_31_BE.npz
9a0a40a0592075d38155c3ce318c82a7835f2b02feefad7036df817d13d63d88  data/stage9i_lpp_t3wb1q674w10rnp31_31_BE.npy
a1d452c9e6c4d9e382fee08edf12f5dc201e5121f2b2bd1c8933e2eab9ea3fb9  data/stage9i_finealpha_t3wb1q674w10rnp404.txt
606504d37982f8e8523294829af968e96cb9adc5d790f27b6a74ae0184ac9522  data/stage9i_tables_t3wb1q674w10rnp404_404_BE.npz
77aba5d4dfdc5914cc71405d6dbf9ad7434f4607077f41fd4dceeb8ef500862a  data/stage9i_lpp_t3wb1q674w10rnp404_404_BE.npy
d914aa91d6c2a1d8aaf31e5cbb6535330b320f64446182fdb506fac0ead5a79e  data/stage9i_finealpha_t3wb1q674w10rnp505.txt
d26de69889c5e2eead17d4757b9e4ca5fcbe099fa00144195c957d08094e4506  data/stage9i_tables_t3wb1q674w10rnp505_505_BE.npz
a7948493c54c3a805a189bcac898bb61ac8ee96877ce1274d8f62d6cafb11cfa  data/stage9i_lpp_t3wb1q674w10rnp505_505_BE.npy
6699ec2e533bf1521befc4665e83e50912b42a7953a1f3899adfd86449eb4cc7  data/stage9i_finealpha_t3wb1q674w15rnp101.txt
3eeff452c10339cd981a1e076fdf902b44f539ca03c159cfe808e92583d75789  data/stage9i_tables_t3wb1q674w15rnp101_101_BE.npz
fcb96a167c4eda347116b3bf47345e30e25c8873c2aa05dc732b4345df2505e4  data/stage9i_lpp_t3wb1q674w15rnp101_101_BE.npy
29e5fa1741c60e80c0c6d087f27382bc94b2eee63100e2d8db9e6270d12e84a8  data/stage9i_finealpha_t3wb1q674w15rnp202.txt
0a70965ab2e59fe859d7815319586bda95d6612068e142bf23cae2bc20c5d729  data/stage9i_tables_t3wb1q674w15rnp202_202_BE.npz
22172ffbde25cf39f4511924657e021b33dea566a1c43f7efe1fea4924f4583d  data/stage9i_lpp_t3wb1q674w15rnp202_202_BE.npy
553dfdef41dc9d8fb3c56699852a4050931e6edb69fdcac0a5e076d37a7cbbfc  data/stage9i_finealpha_t3wb1q674w15rnp303.txt
0b86fb7bba3f81d997e7154b64e6fb83169c2fb0e868fef5c4025e59fee72f85  data/stage9i_tables_t3wb1q674w15rnp303_303_BE.npz
0011031e33b343d0ced0dcf8722601ea8038b4425c460068e48a124f92c44a01  data/stage9i_lpp_t3wb1q674w15rnp303_303_BE.npy
77e8506472d2078a9b3d4d624d2241ddc6145f4680bee4fa32881871fce3ba8f  data/stage9i_finealpha_t3wb1q674w15rnp31.txt
b90b1ce41072163ddce07abc95f14e65f69fac27bf53ca9f0d9293a0f6a15129  data/stage9i_tables_t3wb1q674w15rnp31_31_BE.npz
115bb6fc4b7f5a70c4472179c2b4dbf9d941ecc8ca15a3db281254bd15852062  data/stage9i_lpp_t3wb1q674w15rnp31_31_BE.npy
71fa458535930203c7c8bbc2c8c7eeba7798691f2cf9998101dfc136025b263b  data/stage9i_finealpha_t3wb1q674w15rnp404.txt
01fe4522feceac47008e14678b6b562740f9080b01d5b418f92505d6936a2a61  data/stage9i_tables_t3wb1q674w15rnp404_404_BE.npz
18977c5f00bd7038426faf7d8bcc13198820a0cab3d3c07dbc032b13ac2b95c3  data/stage9i_lpp_t3wb1q674w15rnp404_404_BE.npy
41536ba85089831c0761a434acbe078a94d62315ea5ac1108503014da313ec31  data/stage9i_finealpha_t3wb1q674w15rnp505.txt
48bd445dbec3334a623618372c9f7a653b22500349138ae897ee2f2866b0c1cd  data/stage9i_tables_t3wb1q674w15rnp505_505_BE.npz
083a1b6ff946caed36404fb4a4c52495a814125b48118cd32d9dcc180d870ff1  data/stage9i_lpp_t3wb1q674w15rnp505_505_BE.npy
8e7cea5322c3897d7bbe3a86b1bde2aefd3b27da3d1988785659e928caf8c863  data/stage9i_finealpha_t3wb1q674w20rnp101.txt
18810f9c5e29ca3d510e9ce7b5aaf2ab87082379581efa7c83153c24c3ec0cfc  data/stage9i_tables_t3wb1q674w20rnp101_101_BE.npz
e7288496171282ee67fcd43b2c66e8180b52b623951dced1f1c0d25846680a78  data/stage9i_lpp_t3wb1q674w20rnp101_101_BE.npy
0ee6558ac025bba79db639adb78688aa355765f8ae1b05d3166817448f44116c  data/stage9i_finealpha_t3wb1q674w20rnp202.txt
c0198e2a22eb04583ab62916c9ee1f1d6aa1efa4876b222da2d33533ab69e231  data/stage9i_tables_t3wb1q674w20rnp202_202_BE.npz
fab337d7e3c064741ee4584f3ae181db33f9f9a0ffa4840c9b96c19f184347bd  data/stage9i_lpp_t3wb1q674w20rnp202_202_BE.npy
bdab7ba70b063826bb805332e15d0bf22a2be4598ae06a028577b1a47a60cff1  data/stage9i_finealpha_t3wb1q674w20rnp303.txt
4ecc9813ca2f482685537c4e4cf754e47e002d04f11e65ebfcdc5d48979612cf  data/stage9i_tables_t3wb1q674w20rnp303_303_BE.npz
80184ec47afafff17e040f52b6ec2d5cc9b137da3045acc68ebd9a47b3ae0d3c  data/stage9i_lpp_t3wb1q674w20rnp303_303_BE.npy
55ff514fbc4a1b6b6cb699a10e2d70ef03d4d0be1e28201db306fbeb33083f94  data/stage9i_finealpha_t3wb1q674w20rnp31.txt
39b2b59d625825099d5766fb32704469d049818175c54481a5782f3936c59bd0  data/stage9i_tables_t3wb1q674w20rnp31_31_BE.npz
7566ceef253f683fcdcc86abe09cfd163148dc5067f568178400bf9ecd63bb9f  data/stage9i_lpp_t3wb1q674w20rnp31_31_BE.npy
3f2e3c48fcda22a0772d2b3b23741237440b24a30dd08207515d6be369e86e9c  data/stage9i_finealpha_t3wb1q674w20rnp404.txt
46d5279b634333b45ca594229ee00815d9feb87bacc08ff0d94a1702eb7e2c21  data/stage9i_tables_t3wb1q674w20rnp404_404_BE.npz
c6012d07bd112456708a96ef36861053ff64df9a421e30700a35f35980e76594  data/stage9i_lpp_t3wb1q674w20rnp404_404_BE.npy
529e1ac168278eea71b98837fdaf698cf2ea6f04daba75ad81cb68f49caf657e  data/stage9i_finealpha_t3wb1q674w20rnp505.txt
9bac1c40ed67bb3463dff07a052263bd47628f56f2a37fe53e0abd8a936d29ce  data/stage9i_tables_t3wb1q674w20rnp505_505_BE.npz
5cb998479494a1514f399547b7d72099d4bce3a8ab3d16a9ae9afcfb6ad846d7  data/stage9i_lpp_t3wb1q674w20rnp505_505_BE.npy
9ee6060295b3ae019230c8d231fd1396a777e45cd82d1cafeff7e6eb392ca864  data/stage9i_finealpha_t3wb1q730w10rnp101.txt
44c8da000d6d38691ddfcb268a8b2638893abfda0b2df385f10203bb41df79c8  data/stage9i_tables_t3wb1q730w10rnp101_101_BE.npz
f35d94365865660f239b5895def30b90c4acf0226761b4277ef6209171164ad1  data/stage9i_lpp_t3wb1q730w10rnp101_101_BE.npy
f1c71407eb6b8159bda18f72a42129480e1d3db4ae9894ab5f04336a0087a175  data/stage9i_finealpha_t3wb1q730w10rnp202.txt
409415fb297bed5b8143ced517c7d932561c5ce647d0cc320228429af1473465  data/stage9i_tables_t3wb1q730w10rnp202_202_BE.npz
20be8bdf6c6212edbdfb10b202dff1a01df1ba140d41cd03d5b08604cd9f05c4  data/stage9i_lpp_t3wb1q730w10rnp202_202_BE.npy
1373300b0e036c7e24dd78269057742d7008e3fbd368b7ca53c11e21faf1aae2  data/stage9i_finealpha_t3wb1q730w10rnp303.txt
653c8d7add2f7325a3e36254c8c05d7510069df231dd7ff890808e5913ca2e4f  data/stage9i_tables_t3wb1q730w10rnp303_303_BE.npz
82af8ec6c4adb481227b350506feb6cc24d8aad5b3ce1953cba9d7ef333a3825  data/stage9i_lpp_t3wb1q730w10rnp303_303_BE.npy
b8d6b386fe985cd0d15883e208418ff487a2579d09c3a20c8636697d8ec64282  data/stage9i_finealpha_t3wb1q730w10rnp31.txt
587bafea8965f1e58369674fb50b6da75eb7c2b960bec8adc75130e26fb2e59c  data/stage9i_tables_t3wb1q730w10rnp31_31_BE.npz
43d5972dcd16404dc8d8e6053f6093fb9e9a1b27d886ff7cf11a83804b168a38  data/stage9i_lpp_t3wb1q730w10rnp31_31_BE.npy
a59ad1375648799267cc1172621bced0f9e662c6f853d87c5bd9339af89f1770  data/stage9i_finealpha_t3wb1q730w10rnp404.txt
3ea0c2e2e81e5482ceb36d58543439ca2b73ef5c845fc782654b4425b3b1385a  data/stage9i_tables_t3wb1q730w10rnp404_404_BE.npz
99820c173b87aed72ec7ed7eea64bbebe468b225e0bb1098100b2ef8b5929b8a  data/stage9i_lpp_t3wb1q730w10rnp404_404_BE.npy
0b0b59871ee66295fe8220ec3bde39071aca69a126b011bd9f837e5d80e2b012  data/stage9i_finealpha_t3wb1q730w10rnp505.txt
7428960f4179b89cc81a416c71c03c41f87f169c7a1b961f2b84e310e2b4b2fe  data/stage9i_tables_t3wb1q730w10rnp505_505_BE.npz
1532feece9e8c1fe33e40dcc38668b309a3353b72293e293d4fcf148eae2b010  data/stage9i_lpp_t3wb1q730w10rnp505_505_BE.npy
bdb66558f2b39d6865a6603630e677c3aa784ce896e63748e76243fb2533ecda  data/stage9i_finealpha_t3wb1q730w15rnp101.txt
fc10a0b4a0965ada1d2c560abe1ec3405f5d36c3f9fc77e2223bdec0a25dc609  data/stage9i_tables_t3wb1q730w15rnp101_101_BE.npz
bb60a85c40ceb5529a43aca2865d3f3996b3f98843d1fe49f9247cc2fb01e15e  data/stage9i_lpp_t3wb1q730w15rnp101_101_BE.npy
e189f75dbb03764b1f4641e7f10cfc645438a7fea3f7d0d5862c11aa8b3f7e05  data/stage9i_finealpha_t3wb1q730w15rnp202.txt
e98458620b4835fff0538e9ef058d8c12bb90c86f1a279e58c9c5a44f60d1817  data/stage9i_tables_t3wb1q730w15rnp202_202_BE.npz
b787ae1416bdc52f456c88a24dec7b130e717017fc3820a25d934ca03a65422f  data/stage9i_lpp_t3wb1q730w15rnp202_202_BE.npy
9cc93fc3945a57f3c3ce3bbcac26556fbda644526275667949a510fdd173b3a6  data/stage9i_finealpha_t3wb1q730w15rnp303.txt
b890dc545a729c2ec8023ca35e7e428073b63fcf1e4d8849d51941b50d4b404d  data/stage9i_tables_t3wb1q730w15rnp303_303_BE.npz
5efe129808c951d33d330c3d2df8380c4904525d21c97c98c14c2d5aad1784c5  data/stage9i_lpp_t3wb1q730w15rnp303_303_BE.npy
38f0aebe957292c300f0c53b1c4c3a0904124fa4ce1ba063d4f7ed1e3eafbf2b  data/stage9i_finealpha_t3wb1q730w15rnp31.txt
0897c9e2d309ccd13807ee7f9f95a73794d8ff0ac92225d05dbffea51268ece7  data/stage9i_tables_t3wb1q730w15rnp31_31_BE.npz
1922301b35926ad8778eae670e6a17cf2d934b1cd3e4745ddc74259f6c03ba97  data/stage9i_lpp_t3wb1q730w15rnp31_31_BE.npy
09155b64c614d8b96195867d2abb5d78331bcaa151c6c24eb2724c2cf79989be  data/stage9i_finealpha_t3wb1q730w15rnp404.txt
a357131780c045863ab8ebd1dfc815c2fbcc2b1044ba17631461791effff80bd  data/stage9i_tables_t3wb1q730w15rnp404_404_BE.npz
b05a75420f7c89e883ba785eda463e2ab64c224231625f625f044368d0866d06  data/stage9i_lpp_t3wb1q730w15rnp404_404_BE.npy
ff3b96acda98e94d51ac8434f509f75401360694a89779f478cdc883ab7674f0  data/stage9i_finealpha_t3wb1q730w15rnp505.txt
eac087c3c81d859697a3f8b65839057beb152e8b22209e22adacf8cd97646a6a  data/stage9i_tables_t3wb1q730w15rnp505_505_BE.npz
36ecf4ac1957a8f0054e98b9ef40e4fce38ba87b53d2439ed57d2f4489e74917  data/stage9i_lpp_t3wb1q730w15rnp505_505_BE.npy
a63504c131f132d207b8eac015806c7f4a551a9c2306c2e4cdd828cb7cca7d40  data/stage9i_finealpha_t3wb1q730w20rnp101.txt
195bb23c2f629747f1a9e79d93b0f830d5aad0a2d0c6257ecc453fbb737f8fab  data/stage9i_tables_t3wb1q730w20rnp101_101_BE.npz
33539f3a14bdbdb8ab37819e7f5d813bd81b77ff54bea806afab54cf8446c57d  data/stage9i_lpp_t3wb1q730w20rnp101_101_BE.npy
7a0e404d0a330de937c4ef398ee0e7362936dba06a81ca9ad354582475a28385  data/stage9i_finealpha_t3wb1q730w20rnp202.txt
e46a5bdc5e6cd435d989580c5ab4c51729aab176a0d68208ccd973c99fa77314  data/stage9i_tables_t3wb1q730w20rnp202_202_BE.npz
77097f49607ca9b8db162166d72de4d1906770f358dd1f009257a7e6f6d780da  data/stage9i_lpp_t3wb1q730w20rnp202_202_BE.npy
2d30de47e1a484d80d09da67b4bf45f0f1f8c2e9d3eb48c7a7fba290f19dd707  data/stage9i_finealpha_t3wb1q730w20rnp303.txt
1720e873c169742ce38924edb4fe2f7348938e42f835438c890eeaf9f91f5d87  data/stage9i_tables_t3wb1q730w20rnp303_303_BE.npz
7bb4ae4aa52c4eb3fbc6ac477572a23e3a2483c6b8676926ccd4cd57189faecf  data/stage9i_lpp_t3wb1q730w20rnp303_303_BE.npy
1c5e2783b707aff17d8e373447f72c676ba9f959eb9dffd19b8e65d45693f1aa  data/stage9i_finealpha_t3wb1q730w20rnp31.txt
7e96bd4c6b44db9cca38d6d28ffd2d8be73384a79ffd150bd14fe1a1a7f16669  data/stage9i_tables_t3wb1q730w20rnp31_31_BE.npz
34e1c31c68814ecce8d1dbdccaca72189a0c51af5937848393307a47fea7535c  data/stage9i_lpp_t3wb1q730w20rnp31_31_BE.npy
fa846d9669564163ff6ce962cab7bf4798214ad6b41cc829236cc1ed8bbe198a  data/stage9i_finealpha_t3wb1q730w20rnp404.txt
4140fc673e9d8428c700d70907e7dc68a2fbf08798ff327e4a9f059092d6867e  data/stage9i_tables_t3wb1q730w20rnp404_404_BE.npz
d35260a6eaf9536c3729410bc01e948bf37166007f1ba05562a67558dbb575ed  data/stage9i_lpp_t3wb1q730w20rnp404_404_BE.npy
22b0049d16f18a62b55dd55ea4da0bc954769f6a72448a2d1ed23620fcb86c22  data/stage9i_finealpha_t3wb1q730w20rnp505.txt
8778f94b57c92f7dd99f9b25535f6e097ee51dc111e260804f1ad563901fcd6d  data/stage9i_tables_t3wb1q730w20rnp505_505_BE.npz
86fb564ef3ca7385817b4e0501ae68549028054b755efcb26887531583020c46  data/stage9i_lpp_t3wb1q730w20rnp505_505_BE.npy
ab8e82bab7002e4c32525302f131258aa25acdc4d3348cd7f8c5896abc729ffd  data/dr4_wb2_tables_sha256_25.txt
9bca37f0c900ccd59060fdb48485d909bfd6b17c1a8ed52dfaf354a538e32d9b  data\stage9i_finealpha_t3wb2q674w25rnp31.txt
baa565c2ba244c89dd214b515f6ca4af53db49570165198b886bfef11bebf991  data\stage9i_tables_t3wb2q674w25rnp31_31_BE.npz
b96cb230a91650877a9e577f61194cf42fb610ee95774b3df4faabf80feddecf  data\stage9i_lpp_t3wb2q674w25rnp31_31_BE.npy
8a834bca265d8b86dce2a520dd20591a4767cb4e2e39bbc4d7dba27a31d9c098  data\stage9i_finealpha_t3wb2q674w25rnp101.txt
193ab2b9a5102f0dc74cc66b1df674491f2cd25472c21a030497120e8e0ed9af  data\stage9i_tables_t3wb2q674w25rnp101_101_BE.npz
f4d257e2082d9b97f9e733ef138fd5845c549eac5e9771dd6b3b912561f64ee2  data\stage9i_lpp_t3wb2q674w25rnp101_101_BE.npy
974dad139209b7b64a573f34ea5ed53c2f2519d0be25d8edd9dc883d6cbaf639  data\stage9i_finealpha_t3wb2q674w25rnp202.txt
beef1155422705dc7aad67ad827f6b0da60d1e6ee92a458fa41b2574ef0281f2  data\stage9i_tables_t3wb2q674w25rnp202_202_BE.npz
005d24adca1590aa479c10e9ade170375076f6b3aec1fcb4e0c6daabe69fad1d  data\stage9i_lpp_t3wb2q674w25rnp202_202_BE.npy
aef29489ebf704d7400a2801daa25d1c66721f2b81cbbaf625d31db66453b473  data\stage9i_finealpha_t3wb2q674w25rnp303.txt
15e4e2332e321f8374bf14d494478b228c6014ea516b0f70895a53c232c84606  data\stage9i_tables_t3wb2q674w25rnp303_303_BE.npz
76d33aaf404ceb81b8de9ca9a1ede1a7f50dc5db97acd8af8d5634e83fc80ede  data\stage9i_lpp_t3wb2q674w25rnp303_303_BE.npy
80bca677294d1ba31a263ece85974bba4d4793ff2830ada8bd9f3d2a5919065e  data\stage9i_finealpha_t3wb2q674w25rnp404.txt
fd5cd9a14f17c2a1b9b01e28918152da21faf2fcaee32df12a524d9e02246632  data\stage9i_tables_t3wb2q674w25rnp404_404_BE.npz
f61ce08d76f58da8a202567b71fdc7848dfde0a56e7c14cedd9df45e655a0b88  data\stage9i_lpp_t3wb2q674w25rnp404_404_BE.npy
717b1bb3009dbdf58f4046b918ae31e1562777b34beb940eff66c91e527a7ef5  data\stage9i_finealpha_t3wb2q674w25rnp505.txt
79813edf21acce86f13e3880e3affbc8b44225c897b3f9dc89c1a4b30c2420c2  data\stage9i_tables_t3wb2q674w25rnp505_505_BE.npz
ef4596cb426684ec8c1a8b704960acd3fcb3c08930647137251109ae45f777ac  data\stage9i_lpp_t3wb2q674w25rnp505_505_BE.npy
2831757c0f994b86e76547b1acf1582c37853120010058db074155d5f0127a73  data\stage9i_finealpha_t3wb2q730w25rnp31.txt
aae21aa8eaa36ed39e98a54da35d9f8c78fbe4f8cf6881c06e550f33d556ee2d  data\stage9i_tables_t3wb2q730w25rnp31_31_BE.npz
5b0e9dd7c2feec123e1e650ec1e679dd6920330add3d2abe5d40b00df16dfb64  data\stage9i_lpp_t3wb2q730w25rnp31_31_BE.npy
326bfec23dee53b507fdc554345fa1fb4817f98fc81ce3d4d2a419a5b4317c27  data\stage9i_finealpha_t3wb2q730w25rnp101.txt
d2dd5aed128914389a912da9c6b891fd76b62075efa2a15357647aa956ffb271  data\stage9i_tables_t3wb2q730w25rnp101_101_BE.npz
4fee12907bda91aec630aa5b1010431cda871c47ab99c17be349fa143cd213b1  data\stage9i_lpp_t3wb2q730w25rnp101_101_BE.npy
954e4fa9e3de7ec16aad825963f90cca512393aa68fc46a7d34574737d628ea4  data\stage9i_finealpha_t3wb2q730w25rnp202.txt
6f2e669fb36481a180155ba69e183ccd5d645cf53c3d90f0299463efb7507a9f  data\stage9i_tables_t3wb2q730w25rnp202_202_BE.npz
dfda1b8eceb2302d7023cee7f25e64f9092a4b1307e8dc318d337a8c405e97bc  data\stage9i_lpp_t3wb2q730w25rnp202_202_BE.npy
eae55ba749bee5c6844c8f96e3103c489b86e77701fcde6a79374fdfb1f1035b  data\stage9i_finealpha_t3wb2q730w25rnp303.txt
700849947ddd811d1ab1a9dae7fd077f411f946a6abc61f79f6c5410f03db40a  data\stage9i_tables_t3wb2q730w25rnp303_303_BE.npz
1f5ac1bd5d74469cea8d4544ee518cdbac1f1e3b56359701d97670e8ad78b8e3  data\stage9i_lpp_t3wb2q730w25rnp303_303_BE.npy
ce5e5f12d51aa044ca7bc31f3ab5c4628601a466a8df1ff263d1d6fa2fe67aa1  data\stage9i_finealpha_t3wb2q730w25rnp404.txt
3bef6cc7411f3a0180b957aa364026e24ee561b3535251339a7ddce107df3b6a  data\stage9i_tables_t3wb2q730w25rnp404_404_BE.npz
1df68b356da923dbde379bb2ba889b2ab8c8197a572de0e144ceec67015a73ff  data\stage9i_lpp_t3wb2q730w25rnp404_404_BE.npy
fc386fb446755df323ef47b998353e5f90836d60e3d952626c71bbba322cb9e2  data\stage9i_finealpha_t3wb2q730w25rnp505.txt
bf3096c28f8fbec62a6241b0e15e4a2cf82978a520be092f6890ee3e2b2ad972  data\stage9i_tables_t3wb2q730w25rnp505_505_BE.npz
412719129195350517c8f0a9d70cc92cbb17f005534de93a0fffaf86e20d491e  data\stage9i_lpp_t3wb2q730w25rnp505_505_BE.npy
# data/dr4_wb2_tables_sha256_30.txt: absent now
# data/dr4_wb2_tables_sha256_all.txt: absent now
```

Close pairs (the data side of pull B1, WB1)
```
8d89b33fa392e461bae3be1ed6089d2e715bc8876525cf218f509472f07b2f1e  data/dr4_wb1_data_B1.npz
9cef0bc5f4acd80d45df990b9824bc2f2b4a3bcf6bb55c8b71894dac53b24e81  data/dr4_wb1_data_B1_pairs.csv
092f94d89171629b239966c788e387a7464196197750185dace77b75e7b0de38  data/dr4_wb1_data_B1_status.txt
28bf188759a122f9ac642f03c71b0fdc19a36d447c95047932899d020edf1877  data/dr4_wb1_data_B1.attempt
```

Pull A and pull B1 of WB1 and their gates (used as they are)
```
d875a7764ea4f9a772f1c3a60fb6159f5cf635af89f534af1ce1a845eeb6c597  data/dr4_wb1_pull_A_20261219T112642Z/MANIFEST.sha256
456790b6556f9dba219eee2cba46bd6c1d225beb6ff386f6d64db4204d0fc33e  data/dr4_wb1_pull_A_20261219T112642Z/kept_pairs.csv
0b57fc2f699316f91e3db4fec39dbb74a7def695b6252699696e4d0dda377114  data/dr4_wb1_pull_B1_20261220T040924Z/MANIFEST.sha256
4f3fbcbf65186eb1d126ce567364163a16ac36ac694c6425acd274958694d9ab  data/dr4_wb1_gate_A.txt
e40e9bf7b241e84952a2575378ee610b14b5fcaa94597709e2ec19fbb5873a73  data/dr4_wb1_gate_mark2.txt
```

Fixed inputs (the block of PREREG-DR4-WB1.md section 13, hashed again)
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

Queue logs (read by the queue gate of every decision step)
```
c296fd1b7849a785bf2fc19e9fa399ee315f39eb944a3cc917b970adf423cc79  data/dr4_wb1_real.log
9b640d9bcafe88541d54443bf946481e7889a0415def43c8094164a384057d3f  data/dr4_wb2_tables.log
```

Check outputs
```
23e70f4c7984d2754c10c1d28209365f22e5d6a4f94dd7eddbf21b09e1e188e5  data/dr4_wb2_identity.txt
a7d73b08925526da32342729f9bf2a9d19471d7954f60a022a656b860c46e2f3  data/dr4_wb2_newmode.txt
66aae2b33594fb643537dcd8c6895e3015ca3ab1e9168edab4981db081a34497  data/dr4_wb2_rates1.txt
769da9a044595cf8424c348a8ad15b242caff7cc235076745db1d762cad4e8f4  data/dr4_wb2_tables_dry.txt
4c1c540893b3a4a802bbe1d4e6437870d503ddd3a41dfdd70334faf880a7882d  data/dr4_wb2_chain_rehearsal.txt
```

Further files cited on this page
```
9b8e2f1129dba5247aad6918c28c1a72ece2d95f4ff3ca7bcf340a473757f712  calcs/dr4_wb2_tables_dry.sh
232f0dd7bf55812a4cc905a7fae28e52fa82d2fff84bc2bde1ad3281f1881acd  data/dr4_wb2_prior.txt
514dd67554be1dea3e9ba6bbf6c3729d70fe22a6662536492c6e00d099aa02c1  data/dr4_wb2_decide_trial_setting_fixed.txt
03ad1cf636f6aecddc21be21cd479cb64bde673add71d1b6a6a4f948f904569c  data/dr4_wb2_decide_trial_setting_final3.txt
```
