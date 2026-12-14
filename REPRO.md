# REPRO: clone → verify → data → recompute

This is the outsider's path into the repository: how to check that the
record is intact, how to get the data and prove it is byte-for-byte what
the papers used, and how to re-derive the numbers. The repository's rule,
in one line: **every claimed number has a named script under calcs/, a
committed output under data/, and a row in [LEDGER.csv](LEDGER.csv)**,
and every analysis stage was pre-registered by a git commit made before
the run, so the commit hash is the timestamp.

## 0. Environment

- Python 3.13 (3.13.2 is the version of record; any recent 3.x should
  work), then `py -m pip install -r requirements.txt`.
- Commands below are for Windows PowerShell, where Python is `py`. On
  Linux/macOS substitute `python3`. The scripts are OS-agnostic.
- Run everything **from the repository root** (scripts use relative paths).
- GPU: only the wide-binary *population fits* need CUDA (cupy; the runs
  of record used an RTX 5090, where a 10^6-binary population takes
  10–70 s). Everything else is plain CPU: the entire galaxy side, all
  audits, all figures, the Hubble-meter stages. Without a GPU you can
  still verify every committed output and re-derive every galaxy-side
  number; the binary fits' posterior cubes are committed, so downstream
  analyses re-run without refitting.
- Disk: about 1.6 GB after the data fetch.

## 1. Verify the skeleton (no data, under a second)

    py calcs/stage6q_worldtable.py

Six audit gates over the measurement ledger: every ledger row's script
and output exist on disk, supersessions resolve, quoted values are
grepped against the actual committed stage outputs, and the world table
regenerates. All six print PASS on a fresh clone.

## 2. Fetch the data and verify provenance (one command)

    py calcs/fetch_inputs.py

Downloads the two core datasets, the Gaia EDR3 wide-binary catalog
(El-Badry, Rix & Heintz 2021; Zenodo 4435257; 1.4 GB) and the SPARC
release (Lelli, McGaugh & Schombert 2016; Zenodo 16284118), and then
verifies **every** entry of [data/MANIFEST.sha256](data/MANIFEST.sha256),
the pre-registered provenance manifest, including an aggregate hash over
the 175 SPARC rotation-curve files. `--verify` re-checks without network;
`--selftest` tests the download path without touching data/. Exit code 0
means your inputs are byte-identical to the papers'.

Deeper than hashes:

    py calcs/stage9h_manifest.py

recomputes fifteen historical invariants live from the data (sample
sizes after the exact selection cuts, quality quartiles, the median-boost
statistic, galaxy census counts) and compares each to its
stage-of-record value.

One of these invariants needs a note since Paper 1 draft 0.22 (correction
27). The median-boost statistic that this script checks, 1.0779, is the
value of the script's own loader lines, which form a pair's velocity as
the plain difference of the two stars' proper-motion components. It still
verifies the inputs and stays the regression target of that path. The
value the paper quotes is now 1.060, computed with the turn of the local
east/north axes between the two stars removed (section 4).

## 3. Regenerate the papers' figures (CPU, with hard gates)

    py calcs/paper1_figures.py
    py calcs/paper2_figures.py
    py calcs/paper3_figures.py    # paper 3 = the unpublished mechanism draft
    py calcs/paperf_figures.py

Each rebuilds its paper's figures from the data and the committed stage
outputs, and each carries asserts (gates) that fail loudly if any plotted
number drifts from the record.

Paper 1 has two builds since draft 0.22 (correction 27; section 4). Run
as above, with no switch set, `calcs/paper1_figures.py` is the build of
draft 0.21: it uses the uncorrected pair velocities, its gates test the
uncorrected record, and it writes into papers/figs, where it would
replace the figures of draft 0.22. To run it beside them, set `P1F_OUT`
to a directory of your own first. The figures on corrected velocities
come from a driver that runs the same script three times (as it was
before the correction, with the switch unset, and with `T3_ROT=1`) and
writes the corrected figures, with a record of every plotted number, to
data/stage4qe_figs_c20/:

    $env:P1F_7KA = 'data/stage7ka_median_rot4qe.txt'
    $env:P1F_7L  = 'data/stage7l_step_rot4qe.txt'
    $env:P1F_11G = 'data/stage11g_censusmatched_rot4qe.txt'
    $env:S4QE_STRATA = 'c20'
    $env:S4QE_REFGIT = '1'
    py -X utf8 calcs/stage4qe_figures.py --gpu

The three P1F variables name the model-side texts of the corrected runs.
`S4QE_STRATA=c20` draws Figures 2(a) and 3(a) from the stratified fits
as refitted with the present noise term of the model's selection ceiling
(section 4) and takes their numbers from data/stage4qe_reads_c20.txt;
without it the driver writes to data/stage4qe_figs/ and draws those two
panels from the stratified tables of 2026-10-10, which is not the build
of draft 0.22. The driver needs the outputs of the GPU scripts of
section 4 and the tables described there, and the figure script as it
was before the correction (kept as
data/stage4qe_figs/reference/paper1_figures_before_4qe.py, or given once
with `--ref`). The run of record took 339 s. Without `--gpu` it uses no
GPU and leaves the model curves of Figure 1 out. In the run of record
the build with the switch unset agreed with the earlier script in every
plotted value and with the images of draft 0.21 pixel by pixel (40
checks, none failed; data/stage4qe_figs_c20/README.txt). That image
comparison needs the figures of draft 0.21. `S4QE_REFGIT=1` reads them
from the last commit, which held them at the time of the run of record;
once the corrected figures are committed, put the images of draft 0.21
back into papers/figs for the run and leave that switch unset, or the
comparison fails and the driver stops before the corrected build.

## 4. Re-derive headline numbers

The general recipe: find the number in [LEDGER.csv](LEDGER.csv); its row
names the stage script and the output file; run the script and compare
against the committed output. (Population fits draw random realizations;
seeds are fixed and printed, and realization scatter is part of every
quoted error budget.) Worked examples:

- **The Hubble meter (paper: H0 = 65.4 ± 5.0 stat, form band 65.4–70.4):**
  `py calcs/stage10s_h0meter.py` (first light, both arms) and
  `py calcs/stage10t_legregrow.py` (the anchored-arm regrow that sets the
  operative numbers). CPU. The operative verdicts are committed at
  [data/stage10s_verdict.txt](data/stage10s_verdict.txt) and
  [data/stage10t_verdict.txt](data/stage10t_verdict.txt); the ladder
  peg-gearing measurement (the meter's response to a coherent
  distance-calibration rescale) is `py calcs/round51_gearing.py`.
- **The wide-binary joint fits (paper 1):** the operative marginal lives
  in `calcs/stage7j_marginal.py` and its committed cubes
  (data/stage7j_cube_*.npy, hash-pinned in the manifest). Refitting needs
  cupy/CUDA; reading and re-analyzing the cubes does not.
- **Paper 1 on corrected pair velocities (draft 0.22, correction 27):**
  every earlier draft formed a pair's relative velocity as the plain
  difference of the two stars' catalogue proper-motion components and did
  not remove the turn of the local east/north axes between the two stars.
  The correction is one switch of the shared pair loader
  `calcs/dr4_t3_loader.py`: with the environment variable `T3_ROT=1` the
  turn is removed; with it unset the loader returns the old velocities in
  every bit. Leave it unset in your own shell: each script below sets the
  switch itself. Each first reproduces the numbers of draft 0.21 with the
  switch unset, stops if it cannot, and only then recomputes. In order,
  with the run times of 2026-12-14:

  ```
  py -X utf8 calcs/stage4qb_rotation.py              # the term: is it in the velocities, how large
  py -X utf8 calcs/stage4qc_geometry.py              # two terms that are not removed (7 min)
  py -X utf8 calcs/stage4qe_modelfree.py             # ratios of medians, census, pair list (40 s)
  py -X utf8 calcs/stage4qd_edr3_refit.py --cube a2c # T: first read of the fits (30 s)
  py -X utf8 calcs/stage4qe_reads.py                 # T: fit numbers, leakage curve and strata (1 min)
  bash calcs/stage4qe_strata_c20.sh                  # GPU: stratified fits, ceiling term 2.0 (2 h 29 min)
  S4QE_STRATA=c20 py -X utf8 calcs/stage4qe_reads.py # T: the stratified numbers of draft 0.22 (2 min)
  py -X utf8 calcs/stage4qe_second.py own            # T: independent second derivation (1 min for
  py -X utf8 calcs/stage4qe_second.py compare        #    the three parts; this order)
  py -X utf8 calcs/stage4qe_second.py control
  bash calcs/stage4qe_queue.sh                       # GPU: refits under the older transfer rule (4 h 07 min)
  bash calcs/stage4qe_gpu_runs.sh                    # GPU: model side of median, step and census (81 min)
  py -X utf8 calcs/stage4qe_gpu_reads.py             # T: reads of the refits (30 s)
  py -X utf8 calcs/stage4qe_extra.py                 # remaining numbers and sensitivities (30 s)
  ```

  Each Python script writes a text of its own name under data/ (with
  `--cube a2c` the name ends in `_a2c`), and the third also writes the
  recounted pair list data/ceiling_pairs_rot.csv. The queue
  (`stage4qe_queue.sh`) writes cubes, fit texts and tables with the tag
  `t3rot4qe`; `stage4qe_gpu_runs.sh` writes the model-side texts with the
  tags `off4qe` and `rot4qe`. The shell scripts are bash (Git Bash on
  Windows); these two skip a finished step, so an interrupted run can be
  started again. The lines marked GPU need CUDA; the times are those of
  an RTX 5090. The lines marked T need no GPU but read the tables
  described next. The first three lines and the last need neither (the
  last reads the texts written by `stage4qe_gpu_runs.sh`).

  The tables. The fit numbers under the leakage curve and in the quality
  strata need no fit on corrected velocities. The model side of the
  fitter reads no pair
  velocity: a fit's likelihood is the histogram of the pairs multiplied
  into a table of log-probabilities per histogram cell, so the corrected
  numbers follow from the corrected histogram and the table of the fit on
  record. These tables are large and are not in the repository: sixteen
  files for the fits on record (data/stage9i_lpp_t3b2id_*.npy,
  data/stage9j_lpp_t3b2id_*.npy, data/stage7j_logpp_full_lker90_t3a2c_*.npy
  and, for one check, data/stage7j_logpp_full_lker_t3a2id_*.npy; 159 to
  186 MB each, 2.7 GB) and eight written by the queue for the older-rule
  refits (data/stage7j_logpp_*_photow3_t3rot4qe_*.npy; 166 MB each,
  1.3 GB). Each is above GitHub's limit of 100 MB for a file and none is
  listed in data/MANIFEST.sha256. They are regenerated by the fitters on a
  GPU, in the mode that stores them (`T3MODE=two` at its identity point;
  calcs/dr4_t3_spec_A.md gives the switches). For the older-rule fits the
  queue above does this: 4 h 07 min in all, 106 min for each of the two
  full-sample realizations, 14 min for each of the two fits of the pairs
  removed by the Cookson selection, 5 min for the narrow-bin meter; while
  it runs it keeps about 5 GB of integrated orbits under
  data/stage4qe_orbits and removes them at the end. The leakage-curve and
  stratum tables come from the same mode of `calcs/stage7j_marginal.py`,
  `calcs/stage9i_finealpha.py` and `calcs/stage9j_stdext.py`; the runs of
  record and their identity checks are listed in data/dr4_t3_gates_A.txt
  (lines A2 and A2c) and data/dr4_t3_gates_B.txt (line B2 and the block
  COMMANDS). The stratum tables are built through
  `calcs/dr4_t3_cs1414.py`, which runs the two stratum fitters with the
  noise term of the model's selection ceiling at 1.4142 sigma, its value
  when the committed stratum tables were written on 2026-10-10; the
  fitters as they stand use 2.0. Every regenerated table is checked before
  it is used: summed on the uncorrected histograms it must give the
  committed cube or table again (in every bit for the queue, within 1e-9
  in log-likelihood for the others).

  The stratified fits of draft 0.22. The committed stratum tables were
  made a day before that noise term went from 1.4142 to 2.0 sigma
  (2026-10-11) and were not run again then, so they are the tables of
  drafts 0.18 to 0.21 only. `bash calcs/stage4qe_strata_c20.sh` runs the
  two stratum fitters as they stand, with 2.0 (GPU; 2 h 29 min on an RTX
  5090; log data/stage4qe_strata_c20.log), and writes tables, texts and
  eight further tables of log-probabilities with the tag `t3c20`
  (data/stage9i_lpp_t3c20_*.npy, data/stage9j_lpp_t3c20_*.npy; 1.4 GB,
  not in the repository). The reads are then run with the environment
  variable `S4QE_STRATA=c20` (the line above in bash; in PowerShell set
  `$env:S4QE_STRATA = 'c20'` first and remove it afterwards). That run
  repeats every check of the plain run on the tables of 2026-10-10, adds
  six checks of the refitted tables, and writes
  data/stage4qe_reads_c20.txt, where each stratified row carries five
  values: as printed in draft 0.21, then with the term at 1.4142 and at
  2.0, each with the correction off and on. Draft 0.22 prints the last
  (2.0, corrected). The figures are built with the same variable
  (section 3). `py -X utf8 calcs/stage4qe_ceiling_sweep.py` lists from
  the repository history every output of a model script that was last
  committed before the change of the term (data/stage4qe_ceiling_sweep.txt).

  One more model-side number changed for the same reason. The stored
  output of stage 7K-a (data/stage7ka_median.txt, the model's ratio of
  medians) was written on 2026-10-11 before the noise term of the
  selection ceiling went from 1.4142 to 2.0 sigma that day.
  `py -X utf8 calcs/stage4qe_7ka_ceiling.py` (GPU, 6 min; the last step of
  `stage4qe_gpu_runs.sh`) puts 1.4142 back and returns the stored file in
  every line; the numbers of draft 0.22 are those of the script as it
  stands (data/stage7ka_median_off4qe.txt with the switch unset,
  data/stage7ka_median_rot4qe.txt against the corrected data).
- Stages that need further small datasets (KiDS lensing, LITTLE THINGS,
  X-COP, ...) document their sources in their own docstrings and fetchers
  (`calcs/fetch_*.py`, `calcs/stage4e_lensing_rar.py`).

## 5. AI tools used (the disclosure the papers' acknowledgments point to)

The analysis, literature verification and drafting were done in collaboration
with Anthropic's Claude models through the Claude Code environment. The main
analysis and drafting sessions ran Claude Fable 5 from 2026-07-20 to
2026-10-18 (the model named in the commit attributions of that period) and
Claude Fable 5.1 (model id `claude-fable-5-1`) from 2026-10-30, and Claude
Fable 5.2 (model id `claude-fable-5-2`) from 2026-12-02. The review
sessions that attacked each stage ran Claude Opus-class agents (Opus 5.0
where the version is on record), and the literature scouts ran Claude Sonnet
and Haiku. Outside reads of the public papers and code came from xAI's Grok
(the audit behind corrections 22 and 23 among them) and from OpenAI's GPT
Sol. The author directed every analysis step, reviewed every output, and is
responsible for the content; every numerical issue a review session or an
outside read raised was re-verified by a script under calcs/ before
adoption. The per-session model identifiers are recorded in the author's
Claude Code configuration history.

## 6. Orientation

- [papers/](papers/): the manuscripts (the citable PDFs are archived at
  [10.5281/zenodo.22050990](https://doi.org/10.5281/zenodo.22050990) and
  [10.5281/zenodo.22923373](https://doi.org/10.5281/zenodo.22923373)).
- [LEDGER.csv](LEDGER.csv) + [LEDGER.md](LEDGER.md): every headline
  number: value, stage, script, output, status (current / co-quoted /
  superseded / retracted; superseded rows point forward, never deleted).
- [PREDICTIONS.md](PREDICTIONS.md): predictions registered before test,
  with numeric kill conditions.
- [NOTES-horizon-inertia.md](NOTES-horizon-inertia.md): the chronological
  lab notebook, corrections and retractions included;
  [LOG.md](LOG.md): one line per stage.

If a gate fails on your machine, that is exactly what the gates are for:
please open an issue with the printed diff — an issue that survives our
gates is a contribution.
