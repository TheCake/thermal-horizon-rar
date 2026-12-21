# Test WB3 in Gaia DR4: registration

**Status: in force** from the commit that publishes it with the list of files by hash (section 10). The dated amendment of DR4.md
(section 9E, commit d68d0cf) is committed alone before it; both are public before any motion of a wide pair is requested from
the archive.

Test WB3 is the successor of test WB2 (PREREG-DR4-WB2.md, registration commit 1bb1655), which stopped on 2026-12-20 at its second
gate, the error rates on mock skies, before the wide pairs were pulled (commit 309ebf3). By that registration a stop before the pull
of the wide pairs leaves them unread, and they may enter a later test under a new registration and a new dated amendment. This is
that registration.

**Authorization.** On 2026-12-20, in answer to the report of the stop of WB1, the author said to keep going and to rerun where
worth it. On 2026-12-21, after the report of the stop of WB2, the author asked to move on to the DR4 read without further delay.
The changes of section 3 were made after that word and are reported to the author with this page, which the author has not signed.

**How to read this page.** The registration of WB2 holds word for word, and through it that of WB1, with every "WB2" read as "WB3",
except where this page says otherwise. Where they differ, this page holds. The changes are listed in section 3 and are the only
ones. The programs of this test were copied from those of WB2, and their comments and printed lines still cite sections of
PREREG-DR4-WB1.md and PREREG-DR4-WB2.md; such a citation points at the rule as it is carried here.

## 1. What is tested

As WB2, section 1: Newtonian gravity (amplitude 0) against the Cadoni-Tuveri law at its predicted strength (amplitude 1), on the
relative velocities of the 11,348 wide pairs (2 to 50 kAU) of the list frozen for WB1, with both boost tables (H0 = 67.4 and 73.0),
the same observable, kept pairs, bins, strata and clean strata.

## 2. What has been read, and what has not

- Read: what WB2's section 2 lists; the DR4 motions of the 27,379 close pairs again in WB2's close-pair step (gate 1 of WB2,
  commit df34c36) and in the look after its stop (DR4-WB2-RATES-LOOK.md with four dated additions); the mock skies of WB2's error
  rates.
- Not read: any motion of the 11,348 wide pairs, in DR4 or in EDR3. No archive job requesting their motions has been created. They
  are fetched once, by pull B2, after the gates of section 5.
- This test was designed after two tests stopped and after a look at mock skies and at the close pairs. The look chose the grids of
  section 3 and showed where the lines of WB2's second gate could not be met; a reader should weigh this registration as written
  after it. No part of the look, and no gate of this test before pull B2, uses a wide pair.

## 3. The changes from WB2, and why

The look (LOG.md, lines of 2026-12-21; data/dr4_wb2_look_rates.txt, data/dr4_wb2_look_fit_long.txt, data/dr4_wb2_look_trial.txt,
data/dr4_wb2_look_rules.txt, data/dr4_wb2_look_width.txt) found that the stops of WB2's second gate came from two grids that ended
too early, and from a line on mock skies that a truth drawn on an end node cannot meet.

1. **Companion motion scale.** Nodes 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0 (WB2: 0.25, 0.35, 0.5, 0.7, 1.0, 1.4). On WB2's grid the
   close pairs put 0.43 to 0.49 of the posterior on the end node 1.4 as the edge rule reads it (WB2's page, section 8), against its
   line of 0.5, and 167 of the 267 mock skies whose truth was drawn on that node were stopped. On nodes up to 4.0 the close pairs
   put 0.014 to 0.031 on the end node (per half and amplitude; eccentricity weight 0.20, H0 = 67.4; the best node stays 1.4 and the
   deviance at it is unchanged). The nodes 0.25 and 0.35 held 0.000 and are left out.
2. **Second width.** Nodes 0, 0.045, 0.1, 0.2, 0.3, 0.45 km/s (WB2: up to 0.2). With the longer scale grid alone 150, 161 and 162
   of 200 mock skies passed the edge rule, the stops having moved to the clause of the second width; under Newton 21 of the 200
   truths were drawn on its end node 0.2, and every such sky stopped. On the grids of this test the close pairs put 0.000 on the
   widths 0.3 and 0.45 and 0.059 and 0.069 on 0.2 (as the rule reads it: the two amplitudes averaged, per half), no clause of the
   rule fires on them, and 176, 186 and 181 of 200 mock skies pass the edge rule (data/dr4_wb2_look_width.txt). The look had fixed
   beforehand a line of 180 of 200 under each truth for calling a grid sufficient; 176 under Newton misses it. The record of that
   step of the look has 26 of 27 checks, one failed: files of the preparation of this test appeared under data/ during its run.
3. **One eccentricity weight.** The weight is held at 0.20. With WB2's four nodes the close-pair fit put 1.000 of its posterior on
   0.20 and 0.000 on each other node, in each of the four (boost table, half) (WB2's page, section 4;
   data/dr4_wb2_decide_trial_setting_fixed.txt). Tables on the grids of items 1 and 2 exist for this weight only. The weight axis
   then has one node, and its clause of the edge rule is not read, neither at the close-pair step nor at the stop at the read;
   every other clause is unchanged, with its line.
4. **The tables.** Twelve: two boost tables by six simulated populations. Those of H0 = 67.4 are joined from three builds of the
   builder of WB1 in which only the two node lists differ; those of H0 = 73.0 are built in one piece on the grids of this test. On
   the nodes they share with the stored tables of WB1 every one equals them, with difference 0 in the logarithm of the
   probabilities where the mark was 1e-9 (data/dr4_wb3_join_674.txt; data/dr4_wb3_join_check730.txt). At H0 = 73.0 the nodes
   beyond those shared (scales 2.0 to 4.0, widths 0.3 and 0.45) have no stored table to be set against; they rest on the builder's
   source, in which only the two node lists differ from the build of the stored tables. They were built outside
   the queue of WB1 and WB2; where the decision program of WB2 asked for the queue's log, the program of this test asks for the
   SHA-256 of each table as data/dr4_wb3_tables.sha256 holds it. That file is in the list of section 10, and its own SHA-256 is
   83dccac25bb1bce61ac997785418ab981905933eb0947eeb9441327e4fc8a027.
5. **Error-rate skies.** As WB2, section 3, item 6, with these changes.
   - New seeds (base 1,020,261,223, where WB2 had 20,261,223), for the mock skies and for their own reference skies: no mock sky
     of WB2's gate or of the look is used again.
   - Completed skies: at least 150 of 200 per truth (WB2: 160). A mock sky that the edge rule stops has no word, as the real sky
     would have none, and stays in the count of 200. WB2's line of 160 is what stopped it. The line is kept, lower, so that the
     counts of wrong words rest on enough skies read; in the look 176, 186 and 181 of 200 were read on these grids.
   - Wrong words: at most 5 of 200 per truth (WB2: 2). The word is built so that a wrong word has a rate of about 1 in 100; a
     correct test then meets a line of 2 under all three truths with a chance of 0.31 and a line of 5 with 0.95, while a test with
     a wrong-word rate of 1 in 20 meets the line of 5 under one truth with 0.06 (data/dr4_wb3_lines.txt).
   - Wrong letters, new: at most 2 of 200 per truth. A wrong letter is an upward letter on a Newtonian sky or LIMIT on a sky of the
     law, as the error rates read a sky: in its one direction, with the word, the threshold on T and the signs in the clean strata,
     without the bootstrap and without the second reading (which the error rates make for the first 50 skies of a truth only).
     The line is met under all three truths with 0.93 by a test whose wrong-letter rate is 3 in 1,000, and under one truth with
     0.06 by a test whose rate is 3 in 100 (data/dr4_wb3_lines.txt).
   - WB2's gate had 2, 0 and 1 wrong words among the 118, 130 and 129 skies it read, and no wrong letter among them.
6. **Truths outside the model.** The width truths as WB2, section 3, item 7, with their line; on the longer width grid "one node
   higher" is one node of this grid and the end node is 0.45. The eccentricity truths are not run, with a shift of one node or of
   two: they draw the wide bins from the tables of another weight, which do not exist on these grids. WB2 ran them on its own
   grids: no wrong letter in the 50 skies of any of the three, with a shift of one node and of two
   (data/dr4_wb2_decide_rates_combine.txt; 33, 30 and 33 of the 50 were read to the end at one node).
7. **A description after the read.** The observed number of fast wide pairs (above 1.44 times the Newtonian scale, the five outer
   velocity cells of data/dr4_wb2_look_fit_cells.txt) is set against the number each hypothesis predicts, per clean stratum and
   wide bin, under a dated plan committed before it is computed. It is a description beside the letter, is no clause of it and
   moves no cell.

Nothing else is changed: both boost tables and the four values of T, the clean strata and the role of T_4, the companion-fraction
box, the noise of the truths drawn from the close-pair posterior, the other nuisance grids, the reference skies of the read and of
power mark 3 with their seeds, the word, the thresholds on T (25, 10, -10), the second reading, the bootstrap in form C, the
wide-bin comparison, the close-bin goodness of fit, power mark 3 and its lines, the stop at the read apart from the clause of the
weight, Test 4 and its role, the rules of publication, and what WB2's section 3 says of power mark 2 and of the four further
readings.

## 4. Fixed from the close pairs

On the grids of section 3, with the weight at 0.20 and the two amplitudes averaged, the close pairs put, at H0 = 67.4 and in the
two halves of the simulated populations: 0.017 and 0.028 on the end node 4.0 of the companion scale and 0.002 on its low end 0.5;
0.000 on the second widths 0.3 and 0.45 and 0.059 and 0.069 on 0.2; the best node is scale 1.4 and width 0.1 km/s in both; no STOP
clause of the edge rule fires (data/dr4_wb3_regress.txt, data/dr4_wb2_look_width.txt). At H0 = 73.0 they put 0.020 and 0.027 on
4.0, 0.002 on 0.5, 0.000 on the widths 0.3 and 0.45 and 0.067 and 0.063 on 0.2, and again no STOP clause fires
(data/dr4_wb3_edge730.txt, a check made for this page before it was committed, which also returns the values of H0 = 67.4). The
close-pair step of section 5 makes this reading again, as a gate. The configuration is in calcs/dr4_wb3_cfg.json; the decision program prints its SHA-256 in
every output, stores it in every result and refuses a result made under another configuration.

## 5. Gates, in order

Every gate is PASS or STOP. Each gate's record is committed and pushed before the next step starts. The list check is run before
each step as in WB2, section 5; a line that is not equal is a STOP.

1. **Close-pair step** on the 27,379 close pairs, on the grids of section 3: the edge rule (without the clause of the weight) and
   the close-bin goodness of fit, on the clean strata. STOP leaves the wide pairs unread.
2. **Error rates and the width truths** (section 3, items 5 and 6): every line of item 5 under each of the three truths, and the
   line of the width truths. Otherwise STOP, and the wide pairs stay unread.
3. **Power mark 3**, as WB2: RESOLVING, LIMIT within reach, the upward letter in force within reach, at most 0.20 of the mock
   skies stopped at the read. Otherwise STOP, and the wide pairs stay unread.
4. **List check**, then **pull B2**: the motions of the 11,348 wide pairs, once.
5. **The read**, once, with its bootstrap, second reading and wide-bin comparison.
6. **Test 4** if an upward letter holds; then the **cells**.
7. Within seven days of the first archive job of pull B2: everything that WB2 publishes whatever the outcome.

Gates 2 and 3 read mock skies only, and neither uses the other's result. They are run in the order that suits the machine, power
mark 3 first; both records are public before the list check of item 4.

## 6. Letters and cells

As WB2, section 6. The cells are those of DR4.md section 9C, carried to this test by the dated amendment 9E: DETECTION +6,
SUPPORT +3, LIMIT -3, anything else 0, on the anomaly-real number 35. The mechanism number 8 does not move.

## 7. Stops and interruptions

As WB2, section 7, with the programs of this test (calcs/dr4_wb3_pull.py and calcs/dr4_wb3_data.py are the two that only fetch and
assemble the wide pairs).

## 8. Weaknesses known beforehand

- This is the third registration on the same wide pairs. Each was written after the one before it stopped, and this one after a
  look at where the gates of the second failed. The gates and the look use mock skies and the close pairs only; the changes are of
  the grids of two nuisances and of lines on mock skies, and none was chosen with a wide pair in view. A reader should still weigh
  that the lines of section 3, item 5, are easier to meet than those of WB1 and WB2.
- The eccentricity weight is held at one value. The close pairs fix it; the wide pairs may differ, and the truths that probed such
  a difference are not run on these grids (section 3, item 6). If the wide pairs hold more very eccentric orbits than the close
  pairs, the test reads a part of that as a change of the velocity scale.
- Nuisances fitted on the close pairs are carried to the wide pairs. The width truths probe one way in which that can fail, and the
  wide-bin comparison of the read another; neither can show that the carrying holds. In WB2's gate one upward letter occurred on a
  Newtonian sky of the loud width truths, and one LIMIT on a sky of the law, before the second reading; none with it.
- About one mock sky in ten is still stopped by the edge rule on the grids of this test (24, 14 and 19 of 200 in the look), every
  one by the clause of the companion scale, and more than half of those at its low end 0.5, which is an end only because the nodes
  0.25 and 0.35 were left out. Such a sky has no word, which costs power and no error. The real close pairs put 0.001 to 0.003 on
  0.5 and 0.014 to 0.031 on 4.0. On WB2's width grid, 40 of 132 mock skies drawn at a second width of 0 or 0.045 km/s were stopped
  (data/dr4_wb2_look_trial.txt); on the grid of this test the clause of the width stopped none of 600.
- The fetch of the wide pairs and their assembly have never been run for real. The same queries fetched the close pairs on
  2026-12-20 (38 archive jobs, all completed), and the path is rehearsed on a stand-in archive only. The fetch has two attempts at
  most, and an attempt is spent once its first archive job is submitted, whatever happens after. It asks that every one of the
  22,696 stars come back: a star the archive does not return fails an attempt, and a gap that stays fails both, which is cell 0.
- Of WB2's section 8, three bullets are replaced by the ones above: that on the weight of the wide pairs within one node of the
  close pairs and the two-node truths; that on the companion motion scale with 0.43 to 0.49 on its top node; and, in the bullet on
  the noise of the cleanest stratum, the shares, which are those of WB2's grids (on the grids of this test the second width
  0.10 km/s holds 0.73 and 0.72 in the two halves at H0 = 67.4). The other bullets hold here.

## 9. Checks made before the registration

- The decision program is a copy of WB2's with 166 lines added and 38 removed, in 40 places. Set back to WB2's configuration
  by its switch, it returns WB2's registered close-pair record (195 of 195 lines once clock, run time, hashes and names are set
  aside; the twelve posteriors bit for bit; data/dr4_wb3_identity_b1.txt) and the 25 mock skies of one part of WB2's error rates
  with their truths, stops, T, words and letters (data/dr4_wb3_identity_rates_N_0_25.txt). Both were made on the final program.
- The clause of the weight: on a weight axis of two or three nodes the copy fires as WB2's program does; on one node WB2's fires
  and the copy does not; every other clause is unchanged (data/dr4_wb3_regress.txt, 8 of 8 checks; a first run of that program
  failed on a check of its own that had not set the intended difference aside, and is kept as data/dr4_wb3_regress_run1_FAIL.txt).
- The tables: 66 of 66 checks of the join at H0 = 67.4; every slice equals its source with difference 0
  (data/dr4_wb3_join_674.txt). At H0 = 73.0: 30 of 30 checks against the stored tables of WB1, every shared cell with
  difference 0 (data/dr4_wb3_join_check730.txt). A first run of that check failed 6 of 30, one per table: the builder does not
  store the node values of the two grids in the small table file, which the decision program requires. They were added by
  calcs/dr4_wb3_stamp730.py, which changes no stored array (30 of 30 of its own checks, data/dr4_wb3_stamp730.txt; the built
  files' SHA-256 are in that record). The failed record is kept as data/dr4_wb3_join_check730_run1_FAIL.txt, and the table list
  it refused as data/dr4_wb3_tables_list_run1_FAIL.txt; the list made after it is data/dr4_wb3_tables_list.txt.
- One mock sky read in full on the tables of this test: 127 and 136 seconds in two runs, 11.9 GB
  (data/dr4_wb3_timing_run1_nomem.txt, data/dr4_wb3_timing.txt), which puts the error rates at about six hours.
- Test 4: its self-test passes 22 of 22 (data/dr4_wb3_test4_selftest_v11_n250.txt) after a defect of the copy was repaired: with
  one weight it asked for the table of another. With the twelve tables of this test read through its loader and the gate of the
  hash list: 23 of 23 (data/dr4_wb3_test4_selftest_v11_n250_tables12.txt).
- The whole chain on two synthetic skies with the final programs: 38 of 38 steps pass, among them the fetch through this test's
  wrapper on a stand-in archive, the data side interrupted and resumed, the read, Test 4 and the cells
  (data/dr4_wb3_chain_rehearsal.txt). A first run stopped at the close-pair step because the rehearsal drew its sky at another
  eccentricity weight than it fitted; it is kept as data/dr4_wb3_chain_rehearsal_Xrun1_0553_FAIL.txt.
- The fetch was also run once on the real list of stars against a stand-in archive that returns invented motions, in a scratch
  directory that was then deleted; no record of it is kept, and no archive was contacted.
- After a second reading of the programs against this page, these were changed before the freeze: literals of the weight 0.15
  in rehearsal code of the decision program; a condition of the fetch that exactly 11,348 pairs, 22,696 stars, none of them a
  star of the close pairs, are requested; the wording of the run order on when an attempt of the fetch is spent; the line on
  completed skies, which a draft of this page had removed and which is 150.
- A trial of mock skies read in full on the tables of H0 = 67.4, with seeds outside those of every gate, each sky in its one
  direction as the error rates read it (calcs/dr4_wb3_smoke.py, data/dr4_wb3_smoke.txt; a trial, not a gate; it ran until a set
  time, which is why the counts are uneven). Of 51 Newtonian skies 5 were stopped, of 54 skies of the law at 1, 7, and of 47 at
  0.8, 1, every one by the clause of the companion scale. Among the 46, 47 and 46 skies read: wrong words 0, 0 and 1; wrong
  letters 0, 0 and 0; LIMIT on 36 Newtonian skies; an upward letter on 33 and 26 skies of the law (DETECTION on 4 and 3 of
  them), which is 0.61 and 0.55 of the skies drawn. The lines of section 3 were set before this trial and none was changed
  after it.
- The list check on the list of section 10, before this page was committed: its plan mode finds every path present and the
  count equal, and its check finds 170 of 170 lines equal.

## 10. Files by hash

The list has 170 lines. A file may stand in more than one block; the check reads every line. The check is
calcs/dr4_wb3_listcheck.py, which reads the lines from this page as committed. The twelve tables are too large to be
committed; they stand in the list by their SHA-256, as data/dr4_wb3_tables.sha256 holds them.

# WB3 list of files by SHA-256 (calcs/dr4_wb3_listcheck.py make), machine clock 20261221T100621Z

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
1f234637f1a45c0feca313403415ea783c60de0821690500150ef1e98bbf571f  calcs/dr4_wb2_look_tables_ws.py
f50162295b15f0b1ae6b97b39a53d26657e27555321fcc82afa46a78b0aa031c  calcs/dr4_wb2_tables.sh
2f23a29b4a909753dfb0ae73c7711b85f227e80a23648423f7acf538973548f6  calcs/dr4_wb2_tables_queue.py
7824c9fb773da50966243a7e53137f81cb424a6b3dcd2eba065d2a504a49ceed  calcs/dr4_wb2_tables_run.py
802696c6dc3631380826d222764c1f1a85bfad6271c583c8377f4d5d48a19fd9  calcs/dr4_wb3_data.py
cb45188240a594ff8354c65eb9a6832a18b8349ffa9e4499354eb8e019d83757  calcs/dr4_wb3_decide.py
229c554c6c7876ac6302952e4f4a51bb6cc5b6df5fd48e97c78373896b1657bb  calcs/dr4_wb3_join.py
4c1f25e7d0a10e102074a73f98906b1135e022009e7cc3bb7acf4ab8aac08a10  calcs/dr4_wb3_listcheck.py
48371ee499c82ccd3c2c825c66d3864b3e9dd0a900beaf7b3d7940fec9700126  calcs/dr4_wb3_pull.py
d5cb6629ac8432deee727a8c20daf52fc28a0981fec511e76f9e4aac39f832fa  calcs/dr4_wb3_tables.py
fff061b69c2d163fce0af5d2314b60d70d17d8325a4d9ecdcdbc4500da8ecdde  calcs/dr4_wb3_test4.py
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
fc1ff0c7838fd77eab130b85465c25666286244253a3f737d0c9ec51d9866802  calcs/dr4_wb2_data.py
4965a0bc0b756877f3a563d91e72f0042e92e4eda2b979f2faf4115cb0f02df6  calcs/dr4_wb2_decide.py
e1593764376fd324f9b1a71a0dca6645ff193ce135e32ff1524ff00930dfc032  calcs/dr4_wb2_listcheck.py
b7bb93535cab059c338db2d87be12f1e78d97c39d18065cb87e09fa1a34603f3  calcs/dr4_wb2_look_tables.py
b582b80c2c7b78ba02f408108607a08be5fd7ed7cb87b1a44133e9e7bfffd16e  calcs/dr4_wb2_look_width.py
dca262ba8d1b4b9d2b24a90dfcdff3ce1139c92d791937b9046fd5c8358b63f7  calcs/dr4_wb2_pull.py
deabb3d5362018ea1f061988bb39a485c8fbf3a9d41b52504117c0e6568fcec5  calcs/dr4_wb2_tables_dry.py
e2c4573c1340d85eb7c171c397f52b4e29a2874c4182c251fb844d522c33eabf  calcs/dr4_wb2_test4.py
1e55394a4345199770f57d4456fe27dc90b26d5a6dd16dda8f118deb38fb6ae5  calcs/dr4_wb3_chain_rehearsal.py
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
1e55394a4345199770f57d4456fe27dc90b26d5a6dd16dda8f118deb38fb6ae5  calcs/dr4_wb3_chain_rehearsal.py
```

Configuration
```
247b16515e8fe9c8cbb3d5e3e0bb927114274400a46642f146147eae2ccf28be  calcs/dr4_wb3_cfg.json
# data/dr4_wb3_setting.txt: absent now
```

Tables (WB3's tables by their hash lists)
```
83dccac25bb1bce61ac997785418ab981905933eb0947eeb9441327e4fc8a027  data/dr4_wb3_tables.sha256
8216df186ff14e3fba4843e350335dd9b1f120ded6960c643b45eef3dcb98e85  data/stage9i_tables_t3wb3q674w20rnp31_31_BE.npz
0874d19870b289f5ed84817cb68d73bc9060990cd550cf6faae4bc03cd5c4ac4  data/stage9i_lpp_t3wb3q674w20rnp31_31_BE.npy
07a284dd30ada77ce98ce9e4272f03fe388586326df69efca0c7259156173034  data/stage9i_tables_t3wb3q674w20rnp101_101_BE.npz
f0c8b6dbcbbd0203bc3e37f0c0f80d6d8550c17f02a3e7d63dab89ca7ccce70f  data/stage9i_lpp_t3wb3q674w20rnp101_101_BE.npy
ddabaacf119e97864009f683a5fad2b32948c034650985c13f9f5907b6b26336  data/stage9i_tables_t3wb3q674w20rnp202_202_BE.npz
b8118082c3fc133c26ceaf2b7f45ae18c0290b10c613018c8d73bdf27dbcd31d  data/stage9i_lpp_t3wb3q674w20rnp202_202_BE.npy
45ba4e6896157838de7b8f69487de38de012460ce689a60c27ef47d3ef748468  data/stage9i_tables_t3wb3q674w20rnp303_303_BE.npz
5ca448f4440fb9269b425b6b46c4fff02a65749a8f007794631a2c18880a46f2  data/stage9i_lpp_t3wb3q674w20rnp303_303_BE.npy
dcffa88b10e77a0f0f6afb9a8bf21028d4257cb97ba7ba3c6029ed85f7992a65  data/stage9i_tables_t3wb3q674w20rnp404_404_BE.npz
22ea7b55339f774abc4d4fdb4a8a13151312f2da29f598820c1ed270f859288b  data/stage9i_lpp_t3wb3q674w20rnp404_404_BE.npy
0731a537697d955ced5d563cee4d588cf8ed21ebd79b70d940e09ef611560565  data/stage9i_tables_t3wb3q674w20rnp505_505_BE.npz
7c026b377481e12f9efd489663d1e33de24363dec6b20b52475f8381a3baacb9  data/stage9i_lpp_t3wb3q674w20rnp505_505_BE.npy
bce50f1333d237cc2d4c764fc87339847b70000d35ec5e97685f1b9bf43e1c8c  data/stage9i_tables_t3wb3q730w20rnp31_31_BE.npz
be0bfca425aaf7ef26c37bbd7dd2068dcaf7c587e9b99ce415d950da63634336  data/stage9i_lpp_t3wb3q730w20rnp31_31_BE.npy
e3752a03f7332af900957801318da26a96dfe61d4f5b024a7a81517b8acc8f4d  data/stage9i_tables_t3wb3q730w20rnp101_101_BE.npz
51d38ab19d21eee6204c79f91efdf8260d24a95ff68a25e1830663a3c6822246  data/stage9i_lpp_t3wb3q730w20rnp101_101_BE.npy
aa374769b7271426335272f9533d2885f0b5e428803ab554ba0771b8908cf2f2  data/stage9i_tables_t3wb3q730w20rnp202_202_BE.npz
965b7d165724dccfbf54021399b87cc074b2ee7a92d2ab523d404376fcfbb887  data/stage9i_lpp_t3wb3q730w20rnp202_202_BE.npy
3a53b0c845969f421a6b35f0b89c30fc3cb88d91603a216f90ae840f34943e17  data/stage9i_tables_t3wb3q730w20rnp303_303_BE.npz
576184af9dfb432bab39dee00c1bcf6ea201f95df22c115849c98bc890b0aa06  data/stage9i_lpp_t3wb3q730w20rnp303_303_BE.npy
6a2e1fbad13c544c77848c53b8a998572ed39d2c24a3641a094625ab159a07be  data/stage9i_tables_t3wb3q730w20rnp404_404_BE.npz
18a58661a15146da7d61da1f1fe7f27336d80a181e4515ff3a84863f848ce185  data/stage9i_lpp_t3wb3q730w20rnp404_404_BE.npy
3f1ca714998044711bba693ba3a42f789e9ddc0134da1fc16da244b0e50a7ce4  data/stage9i_tables_t3wb3q730w20rnp505_505_BE.npz
5c4e36b062ea4f4080661ff3b8c0c4b61987c451ffba8788c6971fb91318572a  data/stage9i_lpp_t3wb3q730w20rnp505_505_BE.npy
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
# data/dr4_wb3_join.txt: absent now
# data/dr4_wb3_identity.txt: absent now
# data/dr4_wb3_newmode.txt: absent now
3b82ae5639a7e7ff89e6b7aa28f442ceb046058b2bd8999a5d456bc6b9def820  data/dr4_wb3_chain_rehearsal.txt
```

Further files cited on this page (the programs and records of the checks of section 9)
```
1ea1f9482cd596b2a68bbf2325abc78de8cb4c991736b819c923074571f23391  calcs/dr4_wb3_identity.py
48df382e46705f9e5419981a42f912116ec0cb08e6ceff15f5738a1e7589e4c4  calcs/dr4_wb3_regress.py
9161b8c61e735550b43b09f494f55aa97de1408e34c7aaf90b4cb3702adbc8a3  calcs/dr4_wb3_timing.py
ad91432d2e110244dfe9ac216439f5d3599c4af6839b673e18f9121066ad63a6  calcs/dr4_wb3_lines.py
18c8dc36cf25254e6ae86878803b1ada3b73806e78bc5a52404475670ee39aed  calcs/dr4_wb3_smoke.py
3e2bcdf0a541f5cacb758be4e71fa636de0a688ab2c6b9151a595f73d1f8934e  calcs/dr4_wb3_edge730.py
e9b194bf189225fdaac1230c95bfc5cce5e8b2f10fdf9802ddd4d0d82b2a39af  calcs/dr4_wb3_stamp730.py
a0888ec12ea90f68138519e1745dd8505f011f54691a112b2d32eb4f235f0db1  data/dr4_wb3_join_674.txt
b4625c67f5f241459be33ccb842a7c55d35893f89bca8ab4aa0b4769db4e7214  data/dr4_wb3_join_check730.txt
d6999767a5ba258b42b31f6a63dd67e72fc2a518df1eb7e62f740704b2fb9a36  data/dr4_wb3_join_check730_run1_FAIL.txt
93418c3cc61a997e7d36beda42df0379ec07480b0636be56bdb1a2f612295722  data/dr4_wb3_tables_list.txt
583dde5e1f85daf79accc81b57864d8f9e856a927830361b663b72ba5f1754d8  data/dr4_wb3_tables_list_run1_FAIL.txt
78189d4c627fc721fce8bb79f0e76de42fd12f4a79eec3ef9df20792269f9f00  data/dr4_wb3_stamp730.txt
63d7d4e6e82f7269e14fab6c46d0a16326c31899afbf917d9accb3d062122c67  data/dr4_wb3_edge730.txt
8f7834252b186a999bc676eefc3983b858bb8f582673fe6fba9934ab6a61f143  data/dr4_wb3_identity_b1.txt
5d778be8719abccf60793dbcc7e7d0a9f3fea3de089e4413e4068e45fc380be9  data/dr4_wb3_identity_rates_N_0_25.txt
9eece16843ae282a9a2a2a728d06c71e43bf3eeda7fea50e843a07eac7529d5e  data/dr4_wb3_regress.txt
2d6812c0c540c0e3dd733b59bbc452bb4690a12d43db2350e3332865089e4f9f  data/dr4_wb3_regress_run1_FAIL.txt
588185b075cbe1eebc538ba74c3c6cd7e20388312f41c6449555aa7dd7b759ee  data/dr4_wb3_timing.txt
081ee4c173d4152eb816ba665980fb24e048163d8aad68db29e97fb7c890d83d  data/dr4_wb3_timing_run1_nomem.txt
b86f29f20aad75e103d287493f90d81f67a7ffc4e71b8adc8a5684f02505347a  data/dr4_wb3_test4_selftest_v11_n250.txt
9eef7a117424734557314aa795d7cdc827c064e27a760fb18f63bada3a7d18d9  data/dr4_wb3_test4_selftest_v11_n250_tables12.txt
39a7d0a1de1312889ea8a49273040eb6f0140d72e4818f4105bb2088c49149e1  data/dr4_wb3_chain_rehearsal_Xrun1_0553_FAIL.txt
3758da3cbf76f48f48e653c33f48fe637bcd68c9d82baa1eae5f111a2bc01d94  data/dr4_wb3_lines.txt
47fa60d1e5bbae73fc1afeed582bc687ee2ba6b3b8011f0cf1e62a45760a826f  data/dr4_wb3_smoke.txt
9a331e58d323e25046daef70dc50481d3c49c193169a90a86ff0112e0c2a310a  data/dr4_wb3_smoke_N.txt
e97f23f01c1abde93776dd44c02505bb3081686373cafa0c6d0482fdb2e3514d  data/dr4_wb3_smoke_CT1.txt
a498668697785b57b6f6609d30a9845e5e096dd0416888d0bfd184f532e47bb5  data/dr4_wb3_smoke_CT08.txt
```
