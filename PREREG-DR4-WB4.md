# Test WB4 in Gaia DR4: registration

**Status: in force** from the commit that publishes it with the list of files by hash (section 10). The dated amendment of
DR4.md (section 9F, commit 1b51c87) is committed alone before it; both are public before any motion of a wide pair is
requested from the archive.

Test WB4 is the successor of test WB3 (PREREG-DR4-WB3.md, registration commit 3f3cb7f), which stopped on 2026-12-21 at power
mark 3, a gate on mock skies, before the wide pairs were pulled (commits 882868a and 0e45381). By that registration a stop
before the pull of the wide pairs leaves them unread, and they may enter a later test under a new registration and a new dated
amendment. This is that registration. It is the fourth on the same wide pairs.

**Authorization.** On 2026-12-20, in answer to the report of the stop of WB1, the author said to keep going and to rerun where
worth it. On 2026-12-21, after the report of the stop of WB2, the author asked to move on to the DR4 read without further
delay. The stop of WB3 was reported to the author on 2026-12-21 with the plan of this test; the author has not signed this
page.

**How to read this page.** The registration of WB3 holds word for word, and through it those of WB2 and WB1, with every "WB3"
read as "WB4", except where this page says otherwise. Where they differ, this page holds. The changes are listed in section 3
and are the only ones. The programs of this test were copied from those of WB3, and their comments and printed lines still cite
sections of the earlier pages; such a citation points at the rule as it is carried here.

## 1. What is tested

As WB3, section 1: Newtonian gravity (amplitude 0) against the Cadoni-Tuveri law at its predicted strength (amplitude 1), on
the relative velocities of the 11,348 wide pairs (2 to 50 kAU) of the list frozen for WB1, with both boost tables (H0 = 67.4
and 73.0), the same observable, kept pairs, bins, strata and clean strata.

## 2. What has been read, and what has not

- Read: what WB3's section 2 lists; the DR4 motions of the 27,379 close pairs again in WB3's close-pair step (commit 979a5df)
  and in the checks of section 9 of this page; the mock skies of WB3's power mark 3 and of its repeat, and the count of section
  3, item 1, made on them after the gate's verdict.
- Not read: no motion of any of the 11,348 wide pairs, in DR4 or in EDR3, has been requested from an archive or read. No gate
  before pull B2 uses a wide pair.

## 3. The changes from WB3, and why

1. **The grid of the noise factor is longer.** WB3's power mark 3 found the two hypotheses resolved (largest overlap 0.0265),
   LIMIT within reach (0.675 to 0.770), DETECTION not within reach (0.090 to 0.225), SUPPORT within reach but near its line
   (0.510 to 0.695), and the share of mock skies stopped at the read between 0.115 and 0.275 over the eight cases, above its
   line of 0.20 in two of them (data/dr4_wb3_decide_mark3.txt); in the repeat, on new seeds, 0.125 to 0.290, above it in three
   (data/dr4_wb3_decide_mark3_repeat.txt). A mock sky can be read in one direction only, so this share is an upper value of
   what the rule of the real read, which needs both directions, would stop; the line is set on it as it is counted. That line
   has no band; the test stopped on it (data/dr4_wb3_decide_mark3_resolved.txt). By a count made after the verdict, without a
   plan committed before it (data/dr4_wb3_look_stops.txt), one clause stops 16 to 51 of the 200 mock skies of a case, in both
   runs, and the two ends of the companion scale stop 1 to 11. The clause is that of the top node of the noise factor of the
   second-cleanest stratum: WB3's grid of that factor ends at 16.5, and the real close pairs prefer 11.8, the node below the
   end, and put 0.17 to 0.19 on the end (data/dr4_wb3_decide_b1_all.txt). In this test the grid has fourteen nodes: the twelve
   of WB3 followed by 23.1 and 32.3 (the upper nodes step by a factor of 1.4). The same weakness stopped WB2 on another grid
   (the companion scale); this time every end that a clause of the stop at the read uses was looked at on the real close pairs
   before the page was committed (section 4).
2. **The tables.** Twelve, as in WB3. Each is the table of WB3 on its twelve factor nodes, joined along the factor axis with
   the two new nodes from a build in which only the list of factor nodes differs from the build of WB3's tables
   (calcs/dr4_wb4_tables_x.py). That build makes three nodes, 16.5, 23.1 and 32.3. In each of the twelve its node 16.5 equals
   WB3's stored table at 16.5 with largest difference 0 (data/dr4_wb4_tables_x_check_674_31.txt and its eleven fellows; in the
   record of H0 = 73.0 and population 31 the same check, set against the node 11.8 and against the other boost table, gives 5.5
   and 2.8, so it can fail). The join (calcs/dr4_wb4_join.py) passes 54 of 54 checks at each boost table
   (data/dr4_wb4_join_674.txt, data/dr4_wb4_join_730.txt): the first twelve nodes of every written table equal WB3's table, and
   the last two equal the new build, each with largest difference 0. The 24 files stand by hash in data/dr4_wb4_tables.sha256,
   whose own SHA-256 is 53c57afdc4a731b560b8774274267930d51012a319451ed5c5e5064c1c352588; that file is in the list of section
   10, and the decision program reads no table that is not equal to its line.
3. **New random numbers.** Every seed base of the mock skies and of the reference skies is raised by 1,000,000,000 against
   WB3's: no mock or reference sky of WB3's gates, of its repeat or of its trial is drawn again. The bases: power mark 3
   1,020,261,221 (WB3: 20,261,221; the repeat adds 500), the bootstrap 1,020,261,222 (20,261,222), the error rates
   2,020,261,223 (1,020,261,223). Of 218,951 seed values that each program forms, none is shared between the two tests
   (data/dr4_wb4_identity_seeds.txt). Seeds of the program's own rehearsals and hand tests, which draw no sky of a registered
   step, are unchanged.
4. **The order of the two gates on mock skies is fixed.** WB3 let them run in either order. Here power mark 3 is run first, and
   the error rates are started only after it has passed. Neither uses the other's result.

Nothing else is changed. In particular the lines are those of WB3 and are not moved: at power mark 3 the hypotheses RESOLVING,
LIMIT and the upward letter in force within reach (0.50, with the band 0.45 to 0.55 and one repeat), the share of mock skies
stopped at the read at most 0.20, taken from the first run; at the error rates at least 150 of 200 skies read, at most 5 wrong
words and at most 2 wrong letters per truth, and the line of the width truths; the thresholds on T (25, 10, -10), the word, the
bootstrap in form C, the second reading, the wide-bin comparison, the one eccentricity weight (0.20) with its clause not read,
the companion scale from 0.5 to 4.0, the second width to 0.45 km/s, both boost tables and the four values of T, Test 4 and its
role, the fetch and its conditions, the description of the fast wide pairs after the read, and the rules of publication.

## 4. Fixed from the close pairs

Before this page was committed, the posterior of the close pairs (the weight at 0.20, the two amplitudes averaged) was looked
at on every end node that a clause of the stop at the read uses, on the grids of this test, at both boost tables and in both
halves of the simulated populations (calcs/dr4_wb4_stoptrial.py, part (a) of data/dr4_wb4_stoptrial.txt; a trial, not a gate).
The reading was fixed before it: every such end share below 0.05, and every best node at least two nodes from an end that a
clause reads. Nothing falls outside it:

- the noise factor of the second-cleanest stratum has its best node at 11.8 (share 0.68 to 0.71), three nodes below the end
  32.3, on which it puts 0.000; that of the cleanest stratum has its best node at 8.4 and puts 0.000 on the end;
- the spread of each clean stratum and the second width have their best node at 0.1 km/s and put 0.000 on their top nodes (0.3
  and 0.45);
- the companion scale has its best node at 1.4 or 1.0 and puts 0.002 on its low end 0.5 and 0.017 to 0.028 on its high end 4.0;
- the box of the companion share has its best node at 0.05 and puts 0.000 on its high end 0.35.

The close-pair step of section 5 makes the reading of the edge rule again, as a gate. The configuration is in
calcs/dr4_wb4_cfg.json; the decision program prints its SHA-256 in every output, stores it in every result and refuses a result
made under another configuration.

## 5. Gates, in order

Every gate is PASS or STOP. Each gate's record is committed and pushed before the next step starts. The list check is run
before each step; a line that is not equal is a STOP.

1. **Close-pair step** on the 27,379 close pairs, on the grids of this test: the edge rule (without the clause of the weight)
   and the close-bin goodness of fit, on the clean strata. STOP leaves the wide pairs unread.
2. **Power mark 3**, as WB3: RESOLVING, LIMIT within reach, the upward letter in force within reach, at most 0.20 of the mock
   skies stopped at the read. A verdict NEAR is followed by the one repeat, as in WB3. Otherwise STOP, and the wide pairs stay
   unread.
3. **Error rates and the width truths**, as WB3. Otherwise STOP, and the wide pairs stay unread.
4. **List check**, then **pull B2**: the motions of the 11,348 wide pairs, once.
5. **The read**, once, with its bootstrap, second reading and wide-bin comparison.
6. **Test 4** if an upward letter holds; then the **cells**.
7. Within seven days of the first archive job of pull B2: everything that WB3 publishes whatever the outcome.

## 6. Letters and cells

As WB3, section 6. The cells are those of DR4.md section 9C, carried to this test by the dated amendment 9F: DETECTION +6,
SUPPORT +3, LIMIT -3, anything else 0, on the anomaly-real number 35. The mechanism number 8 does not move. By power mark 3 of
WB3, DETECTION is not expected to be within reach; the upward letter in force is decided at power mark 3 of this test, by the
rule of WB1.

## 7. Stops and interruptions

As WB3, section 7, with the programs of this test.

## 8. Weaknesses known beforehand

- This is the fourth registration on the same wide pairs. Each was written after the one before it stopped at a gate on mock
  skies or on the close pairs; none was written with a wide pair in view. In this one no line is moved: one grid is lengthened
  where the gate of WB3 showed it too short.
- The power is at its line. In WB3's power mark 3 the reach of SUPPORT in its weakest case was 0.510 in the first run and 0.520
  in the repeat, against a line of 0.50, and 0.580 to 0.695 in the other cases of the two runs; DETECTION was out of reach. A
  longer noise grid is not expected to raise it. This test is about as likely to stop again at power mark 3, on the reach of
  its upward letter, as to pass it. If it reads the wide pairs and the law holds, it returns SUPPORT in roughly half to two
  thirds of skies, and no upward letter in the rest.
- The two new nodes of the noise factor have no stored table to be set against; they rest on the builder's source and on the
  equality of the node 16.5, built again with them, with the stored tables.
- The stop at the read takes its nuisance posterior from all bins, the wide pairs included, under each amplitude. The real read
  can therefore still be stopped by a clause that the close pairs alone do not fire; a stop at the read is cell 0.
- The bullets of WB3's section 8 hold here, except its first, which the first bullet above replaces.

## 9. Checks made before the registration

- The decision program is a copy of WB3's with 59 lines added and 22 removed. Set back to WB3's tables, grids and seeds by a
  switch in its environment (WB4_AS_WB3, under which it writes under other names; no step of this test sets it), it returns
  WB3's registered close-pair record (19 of 19 checks: the 123 lines of the record once clock, run time, hashes and names are
  set aside, and the twelve posteriors bit for bit; data/dr4_wb4_identity_b1.txt) and one reference job of WB3's power mark 3
  (5 of 5 checks, its 47 arrays bit for bit; data/dr4_wb4_identity_ref.txt). Both were made on the final program. The steps of
  power mark 3 after its reference jobs, the error rates and the read were not run through the switch; they are WB3's code but
  for the names.
- The seeds: 5 of 5 checks (data/dr4_wb4_identity_seeds.txt), among them that the largest seed stays below 2^31.
- The tables: section 3, item 2.
- The trial of section 4 (calcs/dr4_wb4_stoptrial.py; a trial, not a gate). Run first through that switch on WB3's tables, with
  seeds outside those of every gate, it gave what WB3's gate had found: the end of the noise factor of the second-cleanest
  stratum outside the reading (0.172 to 0.186 on it, the best node next to it) and stop shares of 0.120 to 0.275 on 200 mock
  skies per case (data/dr4_wb4id_stoptrial.txt). On the tables of this test: nothing is outside the reading in either part. In
  its second part, whose reading was fixed before it at a stop share of at most 0.12 in every case, the share of mock skies
  stopped at the read is 0.030 to 0.105 over the eight cases, on 200 mock skies each; the clause of the noise factor fires in
  no sky, and the stops left are those of the two ends of the companion scale (data/dr4_wb4_stoptrial.txt). The skies of the
  trial are not those of the gate.
- Test 4: its self-test passes 22 of 22 (data/dr4_wb4_test4_selftest_v11_n250.txt); with the twelve tables of this test read
  through its loader and the gate of the hash list: 23 of 23, the tables on fourteen factor nodes
  (data/dr4_wb4_test4_selftest_v11_n250_tables12.txt).
- The whole chain on two synthetic skies with the final programs: 38 of 38 steps pass, among them the fetch through this test's
  wrapper on a stand-in archive, the data side interrupted and resumed, the read, Test 4 and the cells
  (data/dr4_wb4_chain_rehearsal_run2.txt). The rehearsal runs the error rates before power mark 3, the order of WB3's
  rehearsal; neither step reads the other's result. A first run passed 37 of 38: its last step found a new file in the data
  directory, the record of the count of section 3, item 1, written by another program while the rehearsal ran; that run is kept
  as data/dr4_wb4_chain_rehearsal.txt, and the rehearsal no longer watches records of that name.
- The list check on the list of section 10, before this page was committed: its plan mode finds every path present and the
  count equal, and its check finds 175 of 175 lines equal.

## 10. Files by hash

The list has 175 lines. A file may stand in more than one block; the check reads every line. The check is
calcs/dr4_wb4_listcheck.py, which reads the lines from this page as committed. The twelve tables are too large to be
committed; they stand in the list by their SHA-256, as data/dr4_wb4_tables.sha256 holds them.

# WB4 list of files by SHA-256 (calcs/dr4_wb4_listcheck.py make), machine clock 20261221T150147Z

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
d5cb6629ac8432deee727a8c20daf52fc28a0981fec511e76f9e4aac39f832fa  calcs/dr4_wb3_tables.py
c00ce0ec5390a1309f8d132c9ad49ba048f2de09090c6161ea934cbb1f575ccf  calcs/dr4_wb4_data.py
dc75475a1958e5b7f51d1927625d40f6e7c56c2f68e5a232be1c42c7b6201be4  calcs/dr4_wb4_decide.py
64e950bcd049f9e68aa6c1939709eb95626346d43d5f5a091e16bac83bb75a06  calcs/dr4_wb4_join.py
4161c3ea9802cb277daa52b3a7384a44796f9503f88d7fb0e580ec31ee9ab6d2  calcs/dr4_wb4_listcheck.py
0ffa4c4724f10b087aa373ecc9a042f81adfd33892e3a100ee05346560481425  calcs/dr4_wb4_pull.py
d0164d62d72c82a2309fd42e33a2064f13b952f5a1dcb0fe9a9d97f4d3978226  calcs/dr4_wb4_tables.py
90e41f4397d145347a50b03923f3f6633e696de585e79c63b11a01e72619fbf6  calcs/dr4_wb4_tables_x.py
9e6ebd1429e6fdd046f2008525d4fbc61a2279792e463ee8453167f355e67662  calcs/dr4_wb4_test4.py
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
802696c6dc3631380826d222764c1f1a85bfad6271c583c8377f4d5d48a19fd9  calcs/dr4_wb3_data.py
cb45188240a594ff8354c65eb9a6832a18b8349ffa9e4499354eb8e019d83757  calcs/dr4_wb3_decide.py
229c554c6c7876ac6302952e4f4a51bb6cc5b6df5fd48e97c78373896b1657bb  calcs/dr4_wb3_join.py
4c1f25e7d0a10e102074a73f98906b1135e022009e7cc3bb7acf4ab8aac08a10  calcs/dr4_wb3_listcheck.py
48371ee499c82ccd3c2c825c66d3864b3e9dd0a900beaf7b3d7940fec9700126  calcs/dr4_wb3_pull.py
e9b194bf189225fdaac1230c95bfc5cce5e8b2f10fdf9802ddd4d0d82b2a39af  calcs/dr4_wb3_stamp730.py
fff061b69c2d163fce0af5d2314b60d70d17d8325a4d9ecdcdbc4500da8ecdde  calcs/dr4_wb3_test4.py
0d78a1bf270fe014c96bad56480124b7481906e12301192b9e8d519bab6f95e0  calcs/dr4_wb4_chain_rehearsal.py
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
0d78a1bf270fe014c96bad56480124b7481906e12301192b9e8d519bab6f95e0  calcs/dr4_wb4_chain_rehearsal.py
```

Configuration
```
7145caa660edfa05e8de15089ac437f3c15a40519f1028a0b7c50fe4590dbd29  calcs/dr4_wb4_cfg.json
# data/dr4_wb4_setting.txt: absent now
```

Tables (WB4's tables by their hash lists)
```
53c57afdc4a731b560b8774274267930d51012a319451ed5c5e5064c1c352588  data/dr4_wb4_tables.sha256
326b66e1f089c70c9f85f3e0db139f0e845e286150ae722ba81059bfe2dca268  data/stage9i_tables_t3wb4q674w20rnp31_31_BE.npz
4f6907af9d16e43cf09df6ec5240a88699730ccb26cfbf7e05c2881720dccaa1  data/stage9i_lpp_t3wb4q674w20rnp31_31_BE.npy
4377f42d6cde14cd7fb9f90296255371678b18ba20360f575be5ce5211225070  data/stage9i_tables_t3wb4q674w20rnp101_101_BE.npz
614ca9c464841e2c20b861b2cba7a76c7764e29c718518ec51f2af3dfd7baa59  data/stage9i_lpp_t3wb4q674w20rnp101_101_BE.npy
06ac00d7c9d641e447b66a79b9be59acea401ae092ac6001868cd4d08ac84a75  data/stage9i_tables_t3wb4q674w20rnp202_202_BE.npz
08ebc2f3fbe81bb00c1fe3dcbf216b1561eba40b9760f3255962d557e9483d9f  data/stage9i_lpp_t3wb4q674w20rnp202_202_BE.npy
5b4405b434aa5a9ed383dde06c2e78db36ad7f8d89e33785e4b73e654aacc0dc  data/stage9i_tables_t3wb4q674w20rnp303_303_BE.npz
167a283dd2f05279943bcb6216673506887d1155b8dd99f7a2528409782508cc  data/stage9i_lpp_t3wb4q674w20rnp303_303_BE.npy
7c7abe6be8545cbeafdf14d46827efabd7e8bea3687bfe1d771c2c1ba2f25d9d  data/stage9i_tables_t3wb4q674w20rnp404_404_BE.npz
609b72f6354a6c2ecc5b85c7fc6aaf994cfd6b497e36913fd640a48f4421a5c8  data/stage9i_lpp_t3wb4q674w20rnp404_404_BE.npy
af233d57d5583410b69e6db8ef4c9913d24cca998cdbabbcd124b9a11b6d231c  data/stage9i_tables_t3wb4q674w20rnp505_505_BE.npz
abbf9b9c86c098f3637891487557a509d128330b072bdf4d891cef859adc3e4c  data/stage9i_lpp_t3wb4q674w20rnp505_505_BE.npy
1589f00d907a758ab610e9f19e99f1d6160f64d7b31576d6dbca8edf92da4077  data/stage9i_tables_t3wb4q730w20rnp31_31_BE.npz
6f3025a94e024fad0dc919dc4563675697522c5f0b42e4f4692c17cf029bf71f  data/stage9i_lpp_t3wb4q730w20rnp31_31_BE.npy
b3926b71832aa9ce79abf38ccc4855ae9d6d2a910cf4803b269dd25f1d883a07  data/stage9i_tables_t3wb4q730w20rnp101_101_BE.npz
e73bc6c86f33eb9b1aee110053225215422e191abf55e6df9a1202bb43834539  data/stage9i_lpp_t3wb4q730w20rnp101_101_BE.npy
92eb20cf207ef16d58d2e0a1114bf00272dfc2303f3e8d0e8895964f52507e8c  data/stage9i_tables_t3wb4q730w20rnp202_202_BE.npz
f5e322bcb20e4ef4667f1d95b1e5f2a31f26d20c477518cb79b731f8796010a3  data/stage9i_lpp_t3wb4q730w20rnp202_202_BE.npy
b484bd7ae2a8a7a3748e347e113bed6e607aeec5329c6978e091aad33a125f08  data/stage9i_tables_t3wb4q730w20rnp303_303_BE.npz
8d53880c716cd3eedaa3ba25bea94e6c91a25999c6988227e0b53af0715c9c56  data/stage9i_lpp_t3wb4q730w20rnp303_303_BE.npy
c59125b1aa569d523ec05bfbb4247dc59c48a60c64289aa9dcc3c03f290fc03d  data/stage9i_tables_t3wb4q730w20rnp404_404_BE.npz
15dc51fee07b3c62306b6a5ce2b943d0bb7dd854a55521f56c3bb29ecd9a37b4  data/stage9i_lpp_t3wb4q730w20rnp404_404_BE.npy
972d35fb33cb6e40f2988e4d6e7e7a3986f0c5b29d42a7f51a704eab1b76a06b  data/stage9i_tables_t3wb4q730w20rnp505_505_BE.npz
ccb3d084221ff783685a9ff1509bc5595f57d4e2000fd4b4c00b12a11f34e508  data/stage9i_lpp_t3wb4q730w20rnp505_505_BE.npy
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
1d447c67e7d86dccc9c08dc8e2fb45c7435d7fbf70cf801034c460c323e36936  data/dr4_wb4_join_674.txt
827e319e2a73aa3798e39fe250585552cb76b8b731495f8b7e8e9f047bb3bcbc  data/dr4_wb4_join_730.txt
13156258abcd4643aaae3ed801b0e175386f3db6a0d53a28bf12677970067d06  data/dr4_wb4_identity_b1.txt
da2eaea42c79f43b0ac3d46e2825c73e180193e5e31b9d45c0b45b681709208d  data/dr4_wb4_identity_ref.txt
a00e4cbc987b4b382553b663c21e3e8fbde4bde970ddf4ac329b8b4dafde5546  data/dr4_wb4_stoptrial.txt
67a55cfd9b164df19f64043981ecf83328752516b7df768a542025883e77b28c  data/dr4_wb4_chain_rehearsal.txt
```

Further files cited on this page (the programs and records of the checks of section 9)
```
fdc978225c7b1fac1ccb5ce60209130f3070fd9333fc0640e5db1ba5f9b1d75e  calcs/dr4_wb4_identity.py
b514d1b42d4f1dcb184db344395558baf475c01b1fcf4498116a5fa1b447045f  calcs/dr4_wb4_stoptrial.py
e0bccf535ca5f08ebe7045f030ec3627fc4d09f5a3bf0f7b1487321355137366  data/dr4_wb4_identity_seeds.txt
286509262ffde3a818d65d76a707e1a217a67fb5021979076135aac028484125  data/dr4_wb4id_stoptrial.txt
93e6297b27ed6b232e6a8530d573dbacced39a6c2a91426dc2b941e0f8c73a11  data/dr4_wb4_chain_rehearsal_run2.txt
6e9c53cc936e33dd114f2c161cc158e59ca801e2328377c77ea356a05ec5c0b5  data/dr4_wb4_test4_selftest_v11_n250.txt
2c944baee264c7236523e0abac52d50668a33b18e795c149bbbbe09d7af3a451  data/dr4_wb4_test4_selftest_v11_n250_tables12.txt
2b3e92c2372ba577c952d1808329046eb6555ca0dedda44af697bfbcf141e0ab  data/dr4_wb4_tables_x_check_674_31.txt
e514f9ec5267fe102e5bd44a18eadedbd098b23872a8418dbcccba0608345c03  data/dr4_wb4_tables_x_check_674_101.txt
76827ac8da936e419cb3e8e7ac7c74b0c9de93b01d3c144765c8dc0cb1c22fd3  data/dr4_wb4_tables_x_check_674_202.txt
c39d5d35633f624cf9b11fa978d27160d63019196fd62ffeeab0a5f0703145f0  data/dr4_wb4_tables_x_check_674_303.txt
2314e9496adcda4c9fbddb02e1cc1df946ca420af8374cf0dbc867b42180f7cb  data/dr4_wb4_tables_x_check_674_404.txt
da08b010bb00cb8641627e2b17f2c062f5a6af31688e4113cf570b99c72351ac  data/dr4_wb4_tables_x_check_674_505.txt
023cde8f19788f65598ac15aa98bc350ee2ed083eb5a9e642b745e20e7ae6b51  data/dr4_wb4_tables_x_check_730_31.txt
2987ade6653e4d3da440c5c73b4f38182b2f75546c233c3466e4c270bd97ba5f  data/dr4_wb4_tables_x_check_730_101.txt
7c37610f1d388e932b7d9e55f9354861e66639d170f9846859800de9bf9ce73d  data/dr4_wb4_tables_x_check_730_202.txt
9850ae26ccb568ac3c6c74cad8a82c8bf08096d8a04b216bfb0e21a72ced2922  data/dr4_wb4_tables_x_check_730_303.txt
76d7c5fbaa619a120a8918556e208d0dd0d082606a9fc13aac22cdd0a319676c  data/dr4_wb4_tables_x_check_730_404.txt
372072c519cf6e0e810ee3cabcacdbfbba633bfab9ac3736d182ad4dedf89dd4  data/dr4_wb4_tables_x_check_730_505.txt
```
