# Test WB5 in Gaia DR4, the plain test: registration

**Status: in force** from the commit that publishes it with the list of files by hash (section 11). The dated amendment of
DR4.md (section 9G, commit 445c47d) is committed alone before it; both are public before any motion of a wide pair is
requested from the archive.

Test WB5 is the successor of test WB4 (PREREG-DR4-WB4.md, registration commit 31f407e), which stopped on 2026-12-21 at power
mark 3, a gate on mock skies, before the wide pairs were pulled (commits f8def15 and 03319a1). It is the fifth registration on
the same wide pairs, and the first that changes what a letter requires.

**Authorization.** The stop of WB4 was reported to the author on 2026-12-21 together with the count of section 4 and the
proposal of this test: the same statistic under a plain rule, published the same evening, then the one fetch and the read.
The author answered yes and left the remaining choices, the cells among them, to the program. He has not read this page.

**How to read this page.** The material is that of WB4 and is not restated: the candidate list, the observable, the kept
pairs, bins and strata, the twelve tables, the grids, the configuration and the statistic T (PREREG-DR4-WB1.md to
PREREG-DR4-WB4.md). The rule, the steps and the cells are this page's alone: no condition, gate or stop of an earlier page
holds here, and the programs' comments that cite earlier sections bind nothing.

## 1. What is tested

Newtonian gravity (amplitude 0) against the Cadoni-Tuveri law at its predicted strength (amplitude 1), on the relative
velocities of the 11,348 wide pairs (2 to 50 kAU) of the list frozen for WB1. The 27,379 close pairs of the list, whose DR4
motions are read, fit the nuisances. The decision program of WB4 (calcs/dr4_wb4_decide.py) and its likelihood are used as a
library and not changed, with WB4's tables, grids, companion box and setting; the two clean strata of the configuration (Q1
and Q2) carry every number of section 3.

## 2. What has been read, and what has not

- Read: what WB4's section 2 lists; the mock skies of WB4's power mark 3 and of its repeat; the mock skies of sections 4 and 5.
- Not read: the DR4 motions of the 11,348 wide pairs have not been requested from the archive, and no relative velocity of a
  wide pair, from DR4 or from EDR3, has been computed or looked at. (During the match between the releases the EDR3 proper
  motions of their stars were in memory, as PREREG-DR4-WB1.md states; nothing of them was printed or kept.)

## 3. The rule

The real sky is read four times: with each boost table (H0 = 67.4 and 73.0) and with the tables of each half of the simulated
populations. Each reading gives three numbers:

- **T**, the difference of the two log evidences (law minus Newton) over the four separation bins, as in WB4;
- **S** = T minus the same difference for the close bin alone: the evidence that the wide pairs add, given the close pairs;
- **G**, which is T computed with the noise factor of the wide bins free to differ from that of the close bin by up to two
  grid nodes either way, in each clean stratum (equal weight on the nodes inside the grid; calcs/dr4_wb5_free.py).

- **SUPPORT**: T at least 10, S above 0 and G at least 5, in every one of the four readings.
- **LIMIT**: T at most -10, S below 0 and G at most -5, in every one of the four readings.
- **Anything else: no letter.** There is no DETECTION letter: T at or above 25 in every reading is printed and changes
  nothing in the letter.

**One condition more, the fit of the wide pairs.** If a letter holds, then for the letter's hypothesis (the law for SUPPORT,
Newton for LIMIT) and in each reading, D is the deviance of the three wide bins at the joint best node of the fit on all four
bins, and k is the number of that reading's 500 reference skies whose deviance, computed the same way, is at least D. The
reference skies are the first 500 of WB4's first power-mark run drawn under that hypothesis at the central truth, without a
companion offset (data/dr4_wb4_decide_mark3.pkl). If for either boost table k is at most 4 in both halves, the letter falls,
whatever T is, and the outcome reads THE LETTER'S HYPOTHESIS DOES NOT FIT THE WIDE PAIRS. If wide pairs
were lost at the fetch, each reference sky is first thinned to the counts read, drawn without replacement in each stratum
and bin with a fixed seed, and its deviance computed anew.

Every comparison is made on unrounded values. A value that is not finite is a failed computation: the outcome reads NOT
AVAILABLE, and no letter is given. The cell of every outcome other than SUPPORT and LIMIT is 0.

## 4. What is dropped against WB4, and why

WB4 asked of a letter, beyond its threshold: the word of the reading (LIKE NEWTON or LIKE THE LAW, by where T falls among
reference skies of each hypothesis), the same sign of T in each of the two clean strata, the letter's sign in 95 of 100
resamples of the pairs (1,900 of 2,000 at the real read), and the word of a second reading; and it stopped the read where a
nuisance posterior leaned on a grid end. Its power gate asked that the upward letter be within reach in at least half of the
mock skies; the weakest case stood at 0.500 in the first run and at 0.490 in the repeat, which failed it. A count on the stored mock skies of that gate (the law true, the weakest of the four
cases, 200 skies) shows where the reach went: the word leaves 196, the threshold 162, the stratum signs 115, the resamples
101, the second reading 100. On 500 skies per case the word alone names the true hypothesis in 0.92 to 0.99 of the skies and
the other in at most 0.008; the threshold alone gives no letter against the truth in any of them. The conditions stacked on
the threshold cost three to four tenths of the reach, by case.

Those conditions, the stop at the read and the gates on mock skies are dropped; what they would have said is printed beside
the letter (section 9). They are dropped after the tests that carried them had stopped at them. A reader should weigh the
letters of this test accordingly; for that reason there is no upward cell of +6 (section 8).

## 5. Counted on mock skies before this page

Every count is of mock skies read twice: with both boost tables, from the tables of the half the sky was not drawn from. A
wrong letter is SUPPORT on a Newtonian sky or LIMIT on a sky of the law. Counts are taken before the fit of the wide pairs
unless said otherwise.

**Stored skies, the thresholds on T alone** (data/dr4_wb5_count.txt). WB4's power mark 3 and its repeat each hold 2,000 mock
skies per truth; S and G cannot be had for them without computing them anew. Newton true: T at most -10 in both readings in
0.871 of the skies in each run (0.84 to 0.90 by case). The law true: T at least 10 in both in 0.857 and 0.856 (0.76 to
0.92). The law at four fifths of its strength: 0.547 and 0.570 (0.39 to 0.71). A wrong letter: 0 of 2,000 in every run and
truth. Where Newton or the law is true, the fit of the wide pairs removes 15 to 18 of the letters of 2,000 skies.

**New skies, the rule of section 3** (data/dr4_wb5_stress.txt), 200 per truth:

| Truth of the mock skies | SUPPORT | LIMIT | Wrong |
|---|---|---|---|
| Newton | 0 | 164 | 0 |
| The law | 167 | 0 | 0 |
| The law at 0.8 | 99 | 0 | 0 |
| Newton, the wide pairs with a companion share higher by 0.20 than the close | 0 | 99 | 0 |
| The law, that share lower, by 0.05 to 0.15 (it cannot fall below 0) | 174 | 0 | 0 |
| The law at 0.8, that share lower, by 0.05 to 0.15 | 105 | 0 | 0 |
| Newton, the wide pairs quiet (noise factor 1.2, no second width) | 0 | 200 | 0 |
| The law, the wide pairs quiet | 200 | 0 | 0 |
| The law at 0.8, the wide pairs quiet | 148 | 0 | 0 |
| Newton, the wide pairs loud (noise factor two nodes up, second width one node up) | 3 | 4 | 3 |
| The law, the wide pairs loud | 66 | 0 | 0 |
| The law at 0.8, the wide pairs loud | 37 | 0 | 0 |
| Newton, the noise factor of the wide pairs one node up | 0 | 136 | 0 |
| The law, that factor one node down | 161 | 0 | 0 |
| Newton, that factor two nodes up | 0 | 64 | 0 |
| Newton, half of the pairs one noise node higher in every bin | 0 | 138 | 0 |
| The law, the same | 116 | 0 | 0 |
| Newton, a far-field excess in the wide bins | 0 | 178 | 0 |
| Close pairs under the law, wide pairs Newtonian | 0 | 178 | 0 |
| Close pairs Newtonian, wide pairs under the law | 155 | 0 | 0 |

In the last two rows the letter follows the wide pairs. The fit of the wide pairs then removed 2 to 4 of the letters of a
central truth, 11 of the 99 where the wide pairs hold more companions, and about half of the letters where the law holds and
the wide pairs are loud. On a mock sky, which has one half, the fit removes a letter when that half fits so badly; the real
rule asks it of both halves and removes fewer.

**The line, and what happened at it.** Fixed before the counts: a wrong letter in at most 0.05 of the skies of each of the
first twelve rows, which are the central truths and the stress cases that the earlier registrations named; and, where a case
failed and no remedy held, cell 0 for the letter it fakes. The first form of the rule, T and S alone, met the line in eleven
rows and failed it in one: with Newton true and the wide pairs loud it gave SUPPORT in 61 of 200 skies (36 after the fit of
the wide pairs). The forms counted beside it, thresholds on S and a second reading with a wider companion allowance, failed
there too (60 and 52). By the rule fixed beforehand SUPPORT then carried cell 0.

One attempt to restore its cell was declared after that failure and before any count of it: G, with its thresholds, and the
condition for taking it into the rule (at most 10 wrong letters in 200 in every case counted, and on each central truth at
most 20 right letters fewer than without it). G's two nodes of freedom are the size of the noise shift in the failing case;
a guard with one node of freedom had been named before the counts and had been counted on the one-node cases, where it
changed no letter (data/dr4_wb5_free_count.txt). On new skies (data/dr4_wb5_free_count2.txt) the wrong letters of the failing
case fell from 64 to 3 and no right letter of a central truth was lost; on the skies of the table they fell from 61 to 3. No
further form was tried. What G costs shows where the law holds and the wide pairs are loud: SUPPORT in 66 of 200 skies where
T and S alone gave 109. The records of this section were written by the programs of section 11, except that the skies of the
two counts of G were computed by an earlier version of calcs/dr4_wb5_free.py, before checks of its inputs were added; the
listed version combined them.

**What the counts do not cover.** A mock sky is drawn from one half of the simulated populations and can be read only with
the tables of the other half, so every count above asks agreement of two readings where the real read asks four. A real
letter is therefore less likely than the counts say, by an amount that is not measured; a wrong letter by the thresholds is
not more likely.

## 6. Steps, in order

1. **Identity**, on the committed programs, after this page is public: on stored mock skies of WB4's power mark 3 the read
   program returns the stored T and the stored deviance; G with its freedom switched off returns T, and G as registered
   agrees with a second, slower computation of it; the 500 reference deviances exist and are finite for every reading and
   both hypotheses; no cell of a table that the read uses has probability zero; the close bin is the one WB4's close-pair
   step fitted (SHA-256 of its counts); the rule functions return every outcome of section 3 on made-up numbers. Only if all
   hold is the gate file written, which names the programs, the tables and the rule by hash and without which neither the
   pull nor the data step nor the read runs.
2. **List check** on the list of section 11.
3. **The pull** of the DR4 motions of the 11,348 wide pairs (section 7).
4. **The data step**, then **the read**, once. The read writes one record: the four readings with T, S and G, the letter, the
   k of the fit, the cell. Its SHA-256 is taken before anything else is computed.
5. **The numbers beside** (section 9), in a second record. Nothing in it can change the first.

## 7. The pull, missing pairs, interruptions

- **The pull.** Every chunk of the request must return. A chunk that fails in transport is tried three times in a run. The
  pull may then be run again for the chunks not completed, without touching those that returned, at most three times and
  not after 2026-12-28, 24:00 UTC. An answer that is lost, or that comes without the archive's job id and creation time,
  stops the run; so does an answer that names a star not asked for or names a star twice.
- **Lost pairs.** A wide pair is lost if the archive answers without one of its stars or without a value the observable
  needs. The data step goes ahead if at most 56 of the 11,348 wide pairs are lost (0.5 per cent), at most 1 per cent in each
  clean stratum and wide bin, and no close pair. The record lists the lost pairs.
- **If the data step cannot go ahead** by that date, because the pull is not complete, its answer is faulty or too many pairs
  are lost, the test ends with the motions unopened, at cell 0, and the wide pairs stay unread.
- **Once the data step has opened the motions, the wide pairs are read, whatever follows.**
- An interrupted step is run again from the files it left. The read writes a note of its attempt before it opens the sky;
  the first complete record holds and cannot be replaced.
- Every archive job is published with its id and creation time, and the result within seven days of the read.

## 8. Cells

Those of DR4.md, section 9G: SUPPORT +3, LIMIT -3, anything else 0, on the anomaly-real number 35. The mechanism number 8 does
not move. Test 4 is not run by this test.

## 9. Printed beside, binding nothing

For each reading: T in each clean stratum, the word of WB4 with its shares, where the nuisance posterior leans on a grid end,
the fit of the wide pairs under both hypotheses, G with one node of freedom, and the number of 2,000 resamples of the pairs
in which each letter's three thresholds hold in all four readings. For each clean stratum and wide bin: the median velocity
cell and the share of pairs in the upper ten velocity cells, beside what Newton and the law predict for them at their best
nodes, with the close bin as the control. The definitions are those of the program of section 11.

## 10. Weaknesses known beforehand

- This is the fifth registration on the same wide pairs, and it removes conditions that the earlier ones failed on mock skies.
  None of the five was written with a wide pair in view.
- The close pairs fit only with catalogue errors enlarged by factors of 8.4 and 11.8 in the two clean strata
  (PREREG-DR4-WB4.md, section 4); the cause of that scatter is not known. The test assumes that what the close pairs teach
  about it and about unseen companions holds for the wide pairs. Section 5 shows what happens where it does not: wide pairs
  noisier than the close ones push T toward the law. G guards against that as far as two grid nodes of the noise factor,
  because the case it had to pass had two; a larger difference, or one of another kind, is guarded only by the fit of the
  wide pairs.
- The rule of section 3 is the second form of this evening's rule. The first, T and S alone, failed one stress case of
  section 5, and by the rule fixed before the counts SUPPORT then carried cell 0. G was declared after that failure, sized
  to the failing case, and counted once on new mock skies under a condition fixed before that count. A reader may weigh
  SUPPORT's cell of +3 with that in mind.
- The counts of section 5 are for two readings in agreement; the real rule asks four.
- Test 4, which the earlier registrations read beside an upward letter, is not run.
- If the law holds at four fifths of its predicted strength, SUPPORT is reached in about half of the mock skies.
- The weight of the high eccentricities is fixed at 0.20 and the nodes of every grid carry equal weight; both are choices.
- The thresholds 10 and -10 are those of WB1; 5 and -5 for G were fixed before G was counted on the stress case.
- The stored mock skies of section 4 had been seen before under WB4's rule.

## 11. Files by hash

The list has 196 lines. A file may stand in more than one block; the check reads every line. The check is
calcs/dr4_wb5_listcheck.py, which reads the lines from this page as committed. The twelve tables and the stored results
(.pkl) are too large or of a kind not committed; they stand in the list by their SHA-256.

# WB5 list of files by SHA-256 (calcs/dr4_wb5_listcheck.py make), machine clock 20261221T224207Z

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
dc75475a1958e5b7f51d1927625d40f6e7c56c2f68e5a232be1c42c7b6201be4  calcs/dr4_wb4_decide.py
64e950bcd049f9e68aa6c1939709eb95626346d43d5f5a091e16bac83bb75a06  calcs/dr4_wb4_join.py
d0164d62d72c82a2309fd42e33a2064f13b952f5a1dcb0fe9a9d97f4d3978226  calcs/dr4_wb4_tables.py
90e41f4397d145347a50b03923f3f6633e696de585e79c63b11a01e72619fbf6  calcs/dr4_wb4_tables_x.py
b787735dc94ae389bcb0e46e25a6ed0ce2456d0b229325c54659fc6e0e0b2b34  calcs/dr4_wb5_data.py
4b0d8a983c018b4dc5f51ec652dc9fdf657af3acb29514ead3202eb9b0e59df7  calcs/dr4_wb5_free.py
779fb822e26a938f9249936e2ccd5ec9b1618476886e5d21ea55c4124874d4da  calcs/dr4_wb5_listcheck.py
ecc8b754a037f38bd007cece853046c9b1c394f5d0109d6d1b9f626c7050518b  calcs/dr4_wb5_pull.py
7fe67eb8db1afae1c8bc201186c25f33b17f1ad368b210a76a4c475c0ebdc183  calcs/dr4_wb5_read.py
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
4965a0bc0b756877f3a563d91e72f0042e92e4eda2b979f2faf4115cb0f02df6  calcs/dr4_wb2_decide.py
b7bb93535cab059c338db2d87be12f1e78d97c39d18065cb87e09fa1a34603f3  calcs/dr4_wb2_look_tables.py
b582b80c2c7b78ba02f408108607a08be5fd7ed7cb87b1a44133e9e7bfffd16e  calcs/dr4_wb2_look_width.py
dca262ba8d1b4b9d2b24a90dfcdff3ce1139c92d791937b9046fd5c8358b63f7  calcs/dr4_wb2_pull.py
deabb3d5362018ea1f061988bb39a485c8fbf3a9d41b52504117c0e6568fcec5  calcs/dr4_wb2_tables_dry.py
cb45188240a594ff8354c65eb9a6832a18b8349ffa9e4499354eb8e019d83757  calcs/dr4_wb3_decide.py
229c554c6c7876ac6302952e4f4a51bb6cc5b6df5fd48e97c78373896b1657bb  calcs/dr4_wb3_join.py
e9b194bf189225fdaac1230c95bfc5cce5e8b2f10fdf9802ddd4d0d82b2a39af  calcs/dr4_wb3_stamp730.py
0d78a1bf270fe014c96bad56480124b7481906e12301192b9e8d519bab6f95e0  calcs/dr4_wb4_chain_rehearsal.py
c00ce0ec5390a1309f8d132c9ad49ba048f2de09090c6161ea934cbb1f575ccf  calcs/dr4_wb4_data.py
4161c3ea9802cb277daa52b3a7384a44796f9503f88d7fb0e580ec31ee9ab6d2  calcs/dr4_wb4_listcheck.py
0ffa4c4724f10b087aa373ecc9a042f81adfd33892e3a100ee05346560481425  calcs/dr4_wb4_pull.py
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
376b7a1c99cf5027a4f221d859a1073a3c6dc3183fcca89b69fe402e9916aca6  data/dr4_wb4_decide_b1_all.txt
052de6c1978d98afd64e77c2c9969b3c940cc28f7b23153fcc8f615577adc3ae  data/dr4_wb4_decide_b1_all.pkl
1fb49d3a59f991a80b056e3ea0b251784be55337f0b01a9b2246cbd41f05aaf1  data/dr4_wb4_decide_b1_all.pkl.sha256
355a570bd5913d54af50961f421799a5b37e40c5d0f41cd716419ae32180f841  data/dr4_wb4_gate_B1.txt
a6b86d0cf502157d95d548f89768d353030418cbe432b30d2184c8479cecf8c7  data/dr4_wb4_decide_mark3.pkl
9e84d1e0cf7a9149f9cdf57113b6cdd7a341883b5f3cafd723b597bd854f86bc  data/dr4_wb4_decide_mark3.pkl.sha256
3db69aae1dbd4c1281288255182bf52fd020c2103ab350fc80a15c4795588cec  data/dr4_wb4_decide_mark3.txt
6e349bc11df5dec00374cb841ba0dd13da334ba3bb0bcd9d37379ba3ddc70a3b  data/dr4_wb4_decide_mark3_repeat.pkl
d3aa6b6cae65448bbe4bff229794f7a44a3f6f20a0816fc883c0ab1bf4320388  data/dr4_wb4_decide_mark3_repeat.pkl.sha256
8288359a111583eef95941ccd6fc46380437f79bb32100fe194f7ad028b0c59a  data/dr4_wb4_decide_mark3_repeat.txt
# data/dr4_wb5_gate.txt: absent now
1b6a4ed935d6d2ffcb0b6a71e8d3f20a2a1c8801b1bf3ec231ef0ffd1fef9d0f  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT11.pkl
117fbf8565868c3b9df31a7750bd7834715bc48da360d7bf01a3c1b4c26d32bb  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT11.pkl.sha256
1534c23dbd5e4eb4616302a6c5c15fa5378242dd8e3c7c1a571c98ee57c8b7d4  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT11.txt
c3a3c341f233830d622bd4842f58a4632282eecf68257d8561c26c5a2f423a56  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT11_beside.pkl
14856091c5f7cc3c5ddac9ce504731436d1517e60f7b364deee59e73b478f4ec  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT11_beside.txt
25e3eac85cafca132070c4a0cf5e98cce557cfb4a4e8e5d5e6b6c73645c67921  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT13.pkl
cf3db787eb49cc35a5a96e26226b351f8899804e3867615b08fa8f591bb87c3d  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT13.pkl.sha256
bbfffd91e2ac4d7231a06b9cb699b2b8233e6c341f8360353b991de3639fe60b  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT13.txt
da5dab0e0b70a2c429801fba477c34deb8dcc0d062cee8a0915fb7790e4bb266  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT13_beside.pkl
4e1332a03ecdf95f45aab7298f6df9e0b6a29024298e16f4ac3ad9e826b1e4cd  data/dr4_wb5_read_rehearsal_20261221T223438Z_CT13_beside.txt
8d4c102efbf85cae0cf078f55072f72fc2fb6a5f5e7a74b58612e83e749323bc  data/dr4_wb5_read_rehearsal_20261221T223438Z_N0.pkl
f5b66588a1b7262e7fb5bc1b52c57b5e662548bce331a712f2c19c640e4dc2dc  data/dr4_wb5_read_rehearsal_20261221T223438Z_N0.pkl.sha256
653fd7a1fc7bd20a4a4ab23b4d608f3ff5be2fdaa37083d8b751846456acdac7  data/dr4_wb5_read_rehearsal_20261221T223438Z_N0.txt
58bc2df5c3afa8b6c41ff688c003ec6eae092da37b96906088f9193b888f71ef  data/dr4_wb5_read_rehearsal_20261221T223438Z_N0_beside.pkl
633c3088406e1bf4f813b457c4dfe830005bbafda5f53db764f6b35564da7ba3  data/dr4_wb5_read_rehearsal_20261221T223438Z_N0_beside.txt
12e9f19545c8399f7ae833b52ae56df9fe904226f6dea14a5d09d3929f362373  data/dr4_wb5_read_rehearsal_20261221T223438Z_N4.pkl
58be5f4684aec3c8517088346e5e1f49e78799390bc836d29e861a2c5be186c1  data/dr4_wb5_read_rehearsal_20261221T223438Z_N4.pkl.sha256
6ce7bd4129cd1d0d6995ee7e336a00be9963a4f5da3583c96394de0c3cdbaaa5  data/dr4_wb5_read_rehearsal_20261221T223438Z_N4.txt
9ecd3e41472be26f05f875c833adfbfdeeb90664ee9ce112280a0a71dd693d64  data/dr4_wb5_read_rehearsal_junctionD_full.pkl
d80b74bfda0dcfabb1e6a2d5f813fb00da875a0a82cded328f7ef1784a8e081b  data/dr4_wb5_read_rehearsal_junctionD_full.pkl.sha256
e0d4ebb9a32dbc9ca80e53ae1f363514bc999bdc57018d9a21537a03798eb87d  data/dr4_wb5_read_rehearsal_junctionD_full.txt
679825732eee51fae3d9dc5267c087df959a1e8f80ae261a326fe7f4d61659b2  data/dr4_wb5_read_rehearsal_junctionD_full_beside.pkl
b2aa2ca24d5426aa644382dbc15646f0aca4935a093feec74cd33861316469d6  data/dr4_wb5_read_rehearsal_junctionD_full_beside.txt
3f98eb2a694da6c5c0064398517c09b8485de6c25a9d171df70b627b675c491e  data/dr4_wb5_read_rehearsal_junctionD_lost5.pkl
c06d05e29c4b844d677531568203c0afa3681ec4b8de1a7db91aaefae861eb1d  data/dr4_wb5_read_rehearsal_junctionD_lost5.pkl.sha256
f7967b6c902c8cfced83c7c6dbdc5bdd875af1facac946e07ff57e7bdcc8e1b7  data/dr4_wb5_read_rehearsal_junctionD_lost5.txt
4b16dc2262a937bf9b3f4a25291777caa0cf9b00479e5680c9c1cef6ee1e840c  data/dr4_wb5_read_rehearsal_junctionD_lost5_beside.pkl
38462dabe6a16251af4d453f86f0b2dc529532f947ff82bf36c1bde19d121d25  data/dr4_wb5_read_rehearsal_junctionD_lost5_beside.txt
```

# WB5 records of section 5 (hashed by the assembly of this page)
a0fed7a73eca44c269a5d46fedc578601ee9a8f35cb3ef3bd30ccfc93c30242d  data/dr4_wb5_count.txt
f89367a5db6ab6959e47b846702f418bf97a6dd1b833cc37d00948aa0375ca07  data/dr4_wb5_stress.txt
a6db6b6cba6eb18629716e0fd0738c0cb56a508fc9763a5217f22180516e4aa1  data/dr4_wb5_stress.pkl
1f46729549b49cdec63474f576931021243b442e2ba3219e49d49df99f2050f4  data/dr4_wb5_free_count.txt
ce5d0d1f6b1593e0e4f064236d4b07883092b222ee7b2f9578ab52800ce62208  data/dr4_wb5_free_count2.txt
9d976b57bc10b4029aa4bbab6c46be4734cacf81d6fecba77c9cda2cda71a609  data/dr4_wb5_free_identity3.txt
