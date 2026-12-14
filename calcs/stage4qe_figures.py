# -*- coding: utf-8 -*-
"""
STAGE 4QE, step E4: the six figures of Paper 1 on pair velocities with the
turn of the east/north axes between the two stars of a pair removed.

Two things live in this file.

1. The class Corrected, which calcs/paper1_figures.py imports when it runs
   with T3_ROT=1. It hands the figure script what its panels plot on
   corrected data and checks every route at its switch-off point first. No
   model expression and no reader is typed again:
     pair velocities   calcs/dr4_t3_loader.py (T3_ROT=1), after the loader
                       with the switch unset is shown equal to the figure
                       script's inline block;
     anchor ratio, census counts, the meter's parse
                       the figure script's own lines, executed a second
                       time from its text (own());
     Figures 2a, 3a    the strata tables rebuilt by the legs of
                       calcs/stage4qd_edr3_refit.py (stored cell
                       log-probabilities times the pairs of the shared
                       loader), read by the per-quartile read of
                       calcs/stage11b_r1read.py as calcs/stage4qe_reads.py
                       runs it, and by the figure script's own combiner;
     Figure 3b         the figure script's own pinned-fraction lines, run
                       by reader C of calcs/stage12a_kernel_read.py on the
                       older-rule cubes of the refit queue
                       (calcs/stage4qe_queue.sh, tag rot4qe);
     Figure 4          calcs/stage7jg_read.py, from its source, on the
                       five-node part of the same cubes;
     Figure 2b         the meter text of the queue (step M1);
     Figures 1, 5, 6   the cells at which the model side is evaluated, by
                       the cell-choosing lines of calcs/stage7ka_median.py
                       and calcs/stage11g_censusmatched.py on the new cubes.
   What does not exist yet is reported as waiting and is not drawn.

2. The driver (this file run as a script). It runs the figure script three
   times, each time in a process of its own, and records what every figure
   plots (every line, bar, text, tick and limit, read from the figure
   object when it is saved):
     reference   the figure script as it was before this stage (argument
                 --ref, or the copy kept beside the reference record),
                 unchanged, with its outputs sent to a scratch directory;
     switch off  calcs/paper1_figures.py with T3_ROT unset;
     corrected   calcs/paper1_figures.py with T3_ROT=1, into
                 data/stage4qe_figs.
   Checks, one line each: reference against switch off, figure by figure
   (everything plotted equal in every value); the console text of the
   switch-off run against data/paper1_figs.txt; the PNG files of the
   switch-off run against the committed ones, pixel by pixel. Then
   data/stage4qe_figs/README.txt: per figure and panel, drawn or waiting,
   the check results, the numbers printed inside the figure before and
   after, and what changes visibly.

Without --gpu no GPU is used: the model curves of Figure 1 are left out in
all three runs and only its data histograms are compared.

Switches of the environment (all unset: this file is as it was, and writes
data/stage4qe_figs):
  S4QE_STRATA=c20  the corrected Figures 2a and 3a are drawn from the cell
      log-probabilities of the strata tables of tag c20 (the stratified
      fits with the noise term of the model's selection ceiling at 2.0
      sigma, calcs/stage4qe_strata_c20.sh; the committed tables were made
      at 1.4142), through the legs of calcs/stage4qe_reads.py under the
      same switch. The switch-off checks of these two panels are then made
      against the tables of the tag and against the text the run of the
      tag wrote itself (data/stage9j_stdext_t3c20.txt); the difference
      from the committed tables is measured and printed, not checked. The
      reads are taken from data/stage4qe_reads_c20.txt and everything is
      written to data/stage4qe_figs_c20 (data/stage4qe_figs is not
      touched; its reference record is copied if the new folder has none).
      The reference and switch-off runs do not read the switch.
  S4QE_REFGIT=1    the committed images of the pixel check are read from
      the last commit (one read-only "git show HEAD:papers/figs/<file>"
      per figure) instead of from the working tree, for a run made while
      papers/figs holds other images.
  S4QE_FIGS, S4QE_OUT, S4QE_STRATA_DIR   for tests: the output folder, the
      reads file, the folder that holds the files of the tag.

run from the repo root:
  py -X utf8 calcs/stage4qe_figures.py            (no GPU)
  py -X utf8 calcs/stage4qe_figures.py --gpu      (after the refit queue)
writes data/stage4qe_figs/ (figures as PNG and PDF, paper1_figs.txt,
       status.json, artists.json, README.txt, and the folders reference/
       and switch_off/ with the records of those two runs)
"""
import argparse
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIGSCRIPT = 'calcs/paper1_figures.py'
OUTDIR = 'data/stage4qe_figs'
COMMITTED = 'papers/figs'
F_PROV = 'data/paper1_figs.txt'
F_MF = 'data/stage4qe_modelfree.txt'       # the model-free record (E1)
F_RD = 'data/stage4qe_reads.txt'           # the reads (E2)
F_RD0 = F_RD                               # the reads of the tables b2id
# ---- switch S4QE_STRATA (see the docstring; unset: nothing changes) -------
STRATA = os.environ.get('S4QE_STRATA', '') or 'b2id'
ALT = STRATA != 'b2id'
if ALT:
    OUTDIR = f'data/stage4qe_figs_{STRATA}'
    F_RD = (os.environ.get('S4QE_OUT')
            or f'data/stage4qe_reads_{STRATA}.txt').replace('\\', '/')
if os.environ.get('S4QE_FIGS'):
    OUTDIR = os.environ['S4QE_FIGS'].replace('\\', '/').rstrip('/')
REFGIT = os.environ.get('S4QE_REFGIT', '') == '1'
F_7JG = 'data/stage7jg_read.txt'
CUBE_ST = 'data/stage7j_{k}_full_photow3_{seed}_{law}.npy'
CUBE_Q = 'data/stage7j_{k}_full_photow3_t3{tag}_{seed}_{law}.npy'
TXT_Q = 'data/stage7j_full_photow3_t3{tag}.txt'
METER_Q = 'data/stage9l_fpmmeter_{tag}.txt'
RUNS = [('simple', 31), ('simple', 101), ('BE', 31), ('BE', 101)]
TOL = 1e-9                                 # identity of a table, in lnL
SUFFIX = '_waiting'
# (file stem, figure of the text, what it shows)
FIGS = [
    ('fig1_vgamma', 'Figure 1', 'scaled velocity and angle in four '
     'separation bins: data histograms and two model curves'),
    ('fig2_dosecurve', 'Figure 2', '(a) fitted amplitude per quality '
     'quartile; (b) the narrow-bin noise diagnostic'),
    ('fig3_priorfamily', 'Figure 3', '(a) posterior of the clean strata; '
     '(b) amplitude at pinned companion fractions, older rule'),
    ('fig6_phantom', 'Figure 4', 'velocity-only against joint fits, before '
     'and after the window correction'),
    ('fig4_census', 'Figure 5', 'the perpendicular column and the census'),
    ('fig5_medians', 'Figure 6', 'median ratios: data and forward model'),
]
# words by which a check of the corrected run is listed under a figure
KEYS = {
    'fig1_vgamma': ('Figure 1', 'cells of the model side', 'return the cells'),
    'fig2_dosecurve': ('Figure 2a', 'Figures 2a'),
    'fig3_priorfamily': ('Figure 3a', 'Figures 2a', 'Figure 3b', 'G-F3'),
    'fig6_phantom': ('Figure 4',),
    'fig4_census': ('Figure 5', 'G-F2', 'cells of the model side',
                    'return the cells'),
    'fig5_medians': ('Figure 6', 'G-F1', 'Cookson', 'cells of the model side',
                     'return the cells'),
}
# what the driver cannot read from the records (read in the figure script)
REMARKS = {
    'fig1_vgamma': (
        "The model curves read no pair velocity: they depend on the "
        "correction only through the cell they are evaluated at (the "
        "Newton-best cell of the older-rule cube, realization 31, simple "
        "family), through nothing else. If that cell does not move, the "
        "curves of the corrected figure are those of the committed one.",
        "No number is printed inside this figure but the bin titles."),
    'fig2_dosecurve': (
        "Panel (a): the dotted line at 0.5 and its label are fixed.",
        "Panel (b): the grey band from 1.89 to 2.13, the dotted line at "
        "2.00 and their two labels are written in the figure script (the "
        "returns of the meter on mock data, data/stage9l_nullinj.txt, and "
        "the mean of its grid). They are not parsed and not recomputed "
        "here."),
    'fig3_priorfamily': (
        "Panel (b) prints the range of the lnL gain at the pinned fraction "
        "0.10 ('+27 to +32 lnL over Newton' in draft 0.21) and the fixed "
        "label 'alpha = 0 exactly' at 0.35. The first is computed from the "
        "cubes; for the second the corrected run prints whether it still "
        "holds (notes below).",
        "Panel (b), the tick label of the last node: the corrected run "
        "writes '0.35 (face-value)' where the committed figure has '0.35 "
        "(measured)'. The text calls 0.35 the face-value photometric rate; "
        "the measured fraction is 0.29-0.32. With the switch unset the "
        "label is the committed one."),
    'fig6_phantom': (
        "The left pair (fits under the selection window of before "
        "correction 22, read from the repository's history by the figure "
        "script's own two read-only git calls) is not repeated on "
        "corrected velocities. The labels 'the direction channel vetoes "
        "the phantom' and 'corrected window: channels agree' are fixed "
        "texts; for the second the corrected run prints whether the bar of "
        "gate G-F5 for agreement (0.10) still holds.",),
    'fig4_census': (
        "The expectations in the inset are model side and are printed from "
        "the stored text of stage 11G; they stand if the cells do not move "
        "(read after queue steps A31 and A101). Before, the tail of nine or "
        "more is the one stage 11G printed; after, the tail of the "
        "corrected count is computed from the stored expectations as "
        "printed (two decimals), by a route that returns the label of "
        "draft 0.21 when it is given nine.",
        "The expectations of the fitted Newton cell: the corrected run "
        "rounds them once from the unrounded values in the 4QE lines of "
        "the stage 11G text it reads; draft 0.21 printed them from the "
        "two decimals of that text, which rounds a second time. The other "
        "numbers of the inset are left as they were; the notes below set "
        "each against its unrounded value where the text has one.",
        "The inset box covers the upper part of the bars between 1.48 and "
        "1.72 in the committed figure and in the corrected one (the design "
        "is not changed here)."),
    'fig5_medians': (
        "Rows 1 and 4 are data (this script's own draw; the model-free "
        "record). Rows 2, 3, 5 and 6 are model side, from the stored texts "
        "of stages 7K-a and 7L; they stand if the cells do not move (read "
        "after queue steps A31 and A101).",
        "No number is printed inside this figure."),
}
if ALT:
    _R = ("of the corrected figure is drawn from the strata tables of tag "
          f"{STRATA} (the stratified fits with the noise term of the "
          "model's selection ceiling at its present value; the committed "
          "figure was drawn from tables made at 1.4142). What changes "
          "'switch off -> corrected' in this panel is therefore the sum of "
          "that step and of the correction of the velocities; the notes "
          "below give the two apart.")
    REMARKS['fig2_dosecurve'] += ("Panel (a) " + _R,)
    REMARKS['fig3_priorfamily'] += ("Panel (a) " + _R,)
# every variable the fitters, the loader or the integrator read from the
# environment (the list of calcs/stage4qe_queue.sh); none reaches a run
FITVARS = """FPME WSHAPE FUNCS QLAW ARMTAG ESEC WSRV WSAT LKER LKERF T3MODE
T3_SRC T3_TAG T3_TOBS T3_DT T3_RHO T3_FPMSEL T3_SIGO T3_AGRID T3_LAWS T3GATES
T3SENS T3GATES_SEED T3_ROT T3_ROTREF SEL_LEGACY ADAPT WTRUTH T3_PULLDIR
T3_MATCH T3_VEL T3_QMEM T3_PLX T3_MOCKMULT T3_OCACHE S9L_TAG""".split()


def rtext(path):
    return io.open(path, encoding='utf-8', errors='replace',
                   newline='').read().replace('\r\n', '\n')


def waiting_note(ax, text, y=0.40):
    """the note drawn in a panel whose corrected input does not exist yet"""
    ax.text(0.5, y, text, transform=ax.transAxes, ha='center',
            va='center', fontsize=7, color='0.4')


# ===========================================================================
# 1. what calcs/paper1_figures.py asks for when T3_ROT=1
# ===========================================================================
class Corrected:
    """corrected inputs of the figures, each behind its switch-off check.
    P = the figure script's print-and-keep function; qtag = the tag of the
    refit queue's outputs"""

    def __init__(self, P, qtag):
        if 'T3_ROT' in os.environ:
            raise SystemExit("stage 4QE figures: T3_ROT must not be in the "
                             "environment at this point (the loader call "
                             "and the legs set the switch themselves)")
        self.P, self.qtag = P, qtag
        self.ok, self.checks, self.wait, self.notes = True, [], [], []
        self._cubes = None
        self.rows = self.cell_on = None
        sys.path.insert(0, HERE)
        import dr4_t3_read as R           # no pairs are loaded through it
        import stage4qd_edr3_refit as Q   # the legs, the shelf
        import stage4qe_reads as E        # its functions; main() is not run
        os.chdir(ROOT)
        self.R, self.Q, self.E = R, Q, E
        self.S12, _ = E.take12(R, E.Tape())
        self.mf = rtext(F_MF)
        if not os.path.exists(F_RD):
            raise SystemExit(
                f"stage 4QE figures: {F_RD} does not exist; run "
                + (f"S4QE_STRATA={STRATA} " if ALT else "")
                + "py -X utf8 calcs/stage4qe_reads.py first")
        self.rd = rtext(F_RD)
        self.src = io.open(os.path.join(HERE, 'paper1_figures.py'),
                           encoding='utf-8').read()

    # ---- bookkeeping ------------------------------------------------------
    def say(self, s):
        self.P('4QE ' + s)

    def note(self, s):
        self.notes.append(s)
        self.say(s)

    def check(self, name, good, numbers):
        good = bool(good)
        self.checks.append([name, numbers, good])
        self.ok = self.ok and good
        self.say(f"check: {name}: {numbers} -> {'PASS' if good else 'FAIL'}")
        return good

    def waits(self, fig, element, why):
        self.wait.append([fig, element, why])
        self.say(f"WAITING {fig}, {element}: {why}")

    def finish(self, figdir):
        with io.open(os.path.join(figdir, 'status.json'), 'w',
                     encoding='utf-8', newline='\n') as f:
            json.dump(dict(ok=self.ok, checks=self.checks, wait=self.wait,
                           notes=self.notes), f, indent=1)

    # ---- the figure script's own lines ------------------------------------
    def own(self, a, b, swap=None):
        """the lines of calcs/paper1_figures.py from the first line that
        starts with a (kept) to the next line that starts with b (dropped);
        swap = (old, new), replaced where it occurs exactly once"""
        s = self.src
        i = s.index('\n' + a) + 1
        j = s.index('\n' + b, i) + 1
        blk = s[i:j]
        assert blk.strip(), (a, b)
        if swap is not None:
            assert blk.count(swap[0]) == 1, (swap, blk.count(swap[0]))
            blk = blk.replace(swap[0], swap[1])
        return blk

    # ---- pair velocities --------------------------------------------------
    def velocities(self, d, inl):
        """corrected scaled velocities and angles of the kept pairs from the
        shared loader; inl = the arrays of the figure script's inline block"""
        import dr4_t3_loader as LDR
        L0 = LDR.t3_load('edr3', 'scale:1', d=d)
        names = (('ok', 'ok'), ('s_d', 's_d'), ('Mtot_d', 'Mtot_d'),
                 ('vt_d', 'vt_d'), ('gam_d', 'gam_d'), ('sig_S', 'sig_ok'))
        bad = [a for a, b in names
               if not np.array_equal(np.asarray(L0[a]), np.asarray(inl[b]))]
        n = int(np.sum(L0['ok']))
        self.check("the shared loader (calcs/dr4_t3_loader.py) with T3_ROT "
                   "unset against the inline block of the figure script: "
                   "mask, separations, masses, velocities, angles, errors",
                   L0['rot'] is False and not bad,
                   f"{n} pairs; arrays that differ in any value: "
                   f"{', '.join(bad) if bad else 'none'}")
        os.environ['T3_ROT'] = '1'
        try:
            L1 = LDR.t3_load('edr3', 'scale:1', d=d)
        finally:
            os.environ.pop('T3_ROT', None)
        keep = all(np.array_equal(np.asarray(L1[k]), np.asarray(L0[k]))
                   for k in ('ok', 's_d', 'Mtot_d', 'sig_S'))
        nch = int(np.sum((L1['vt_d'] != L0['vt_d'])
                         | (L1['gam_d'] != L0['gam_d'])))
        self.check("the shared loader with T3_ROT=1: the same pairs, "
                   "separations, masses and errors",
                   L1['rot'] is True and keep,
                   f"{n} pairs; velocity or angle changed in {nch}; largest "
                   f"change of the scaled velocity "
                   f"{float(np.max(np.abs(L1['vt_d'] - L0['vt_d']))):.3f}")
        self.rows = np.flatnonzero(np.asarray(L0['ok']))
        self.say("every line above this one ran on the uncorrected "
                 "velocities (the switch-off point of this run); from here "
                 "on the pair velocities are the corrected ones")
        return L1['vt_d'], L1['gam_d']

    # ---- gates G-F1 and G-F2 on corrected velocities ----------------------
    def gate_anchor(self, OFF, B_all, ci):
        m = re.search(
            r"^P84 \| 254-258 \| Figure 6, anchor ratio of the figure script "
            r"\| [^|]+ \| ([\d.]+) \| ([\d.]+) \| its own draw \(seed 11, "
            r"2000\): (\[[^\]]+\]) -> (\[[^\]]+\])", self.mf, re.M)
        f = lambda v, c: (f"{v:.4f}", f"[{c[0]:.3f}, {c[1]:.3f}]")  # noqa
        off, on = f(OFF['B_all'], OFF['ci']), f(B_all, ci)
        rec = m.groups() if m else None
        return self.check(
            "G-F1 on corrected velocities: the anchor ratio and its 68% "
            "interval (the figure script's own draw, seed 11, 2000 "
            f"resamples) against row P84 of {F_MF}",
            rec is not None and off == (rec[0], rec[2])
            and on == (rec[1], rec[3]),
            f"switch off {off[0]} {off[1]}, corrected {on[0]} {on[1]}; the "
            f"record: {rec}")

    def gate_census(self, OFF, n_band, n_over, c_band, c_over, nb_all,
                    nh_all):
        m = re.search(
            r"^P79 \| 226-230 \| Figure 5, observed \(band, overshoot\) of "
            r"the figure script \| [^|]+ \| \((\d+), (\d+)\) \| "
            r"\((\d+), (\d+)\) \|", self.mf, re.M)
        a = [re.search(rf"^P76 \| 220 \| {w} pairs at all separations \| "
                       r"[^|]+ \| (\d+) \| (\d+) \|", self.mf, re.M)
             for w in ('band', 'overshoot')]
        rec = None
        if m and all(a):
            rec = ((int(m.group(1)), int(m.group(2)), int(a[0].group(1)),
                    int(a[1].group(1))),
                   (int(m.group(3)), int(m.group(4)), int(a[0].group(2)),
                    int(a[1].group(2))))
        off = (OFF['n_band'], OFF['n_over'], OFF['nb_all_s'], OFF['nh_all_s'])
        on = (n_band, n_over, nb_all, nh_all)
        return self.check(
            "G-F2 on corrected velocities: band and overshoot pairs at "
            "s >= 6 kAU, then at all separations, from the loader, from the "
            "recounted list data/ceiling_pairs_rot.csv and from rows P79 "
            f"and P76 of {F_MF}",
            rec == (off, on) and (c_band, c_over) == (n_band, n_over),
            f"switch off {off}, corrected {on}; list {c_band}/{c_over}; the "
            f"record: {rec}")

    def step(self, step_d):
        """the observed step on the Cookson selection (Figure 6, row 4):
        row P84 of the model-free record; its switch-off value must be the
        one the figure script parsed from data/stage7l_step.txt"""
        m = re.search(
            r"^P84 \| 254-258 \| Figure 6, the Cookson step it draws \| "
            r"[^|]+ \| ([\d.]+) \| ([\d.]+) \| ([\d.]+)-([\d.]+) -> "
            r"([\d.]+)-([\d.]+)", self.mf, re.M)
        off = on = None
        if m:
            g = [float(x) for x in m.groups()]
            off, on = (g[0], g[2], g[3]), (g[1], g[4], g[5])
        self.check("the observed step on the Cookson selection: switch-off "
                   f"value of row P84 of {F_MF} against the value parsed "
                   "from data/stage7l_step.txt",
                   off is not None and off == tuple(step_d),
                   f"record {off}, stage 7L {tuple(step_d)}; corrected {on}")
        return on if on is not None else tuple(step_d)

    def census_labels(self, OFF, n_band, n_over, nb_m, rng3, pex):
        """the strings of the inset of Figure 5 that follow the observed
        counts: the counts, and the Poisson tail of the band count at the
        stored expectations (parsed mu, two decimals)"""
        from scipy.stats import poisson
        mus = [a for a, _, _, _ in nb_m]
        route = rng3([float(poisson.sf(OFF['n_band'] - 1, mu)) for mu in mus])
        new = rng3([float(poisson.sf(n_band - 1, mu)) for mu in mus])
        m = re.search(r"^P75 \| 218 \| probability of that many or more \| "
                      r"[^|]+ \| ([\d.]+) to ([\d.]+) \| ([\d.]+) to "
                      r"([\d.]+) \|", self.mf, re.M)
        rec = f"{m.group(3)}-{m.group(4)}" if m else None
        good = self.check(
            "Figure 5, inset: the Poisson tail of the observed band count "
            "at the stored expectations",
            route == pex and OFF['n_band'] == 9
            and n_over == OFF['n_over'] == 2 and new == rec,
            f"with nine observed the route gives {route} (the label of "
            f"draft 0.21: {pex}); with {n_band} observed {new} (row P75 of "
            f"{F_MF}: {rec}); overshoot pairs {OFF['n_over']} -> {n_over}, "
            f"so the stored tail for two or fewer is kept")
        if not good:
            raise SystemExit("stage 4QE figures: STOP, the inset of Figure "
                             "5 cannot be labelled (see the check above)")
        return f"({n_band}, {n_over})", f"P(>={n_band})", f"P(<={n_over})", new

    # ---- Figures 2a and 3a: the strata tables -----------------------------
    def strata(self, dose, posts, marg13, order4):
        """-> (per-quartile amplitudes, clean-strata posteriors, gate) on
        the corrected strata tables. dose, posts = the figure script's
        values from the stored files (the switch-off point)"""
        from scipy.special import logsumexp
        E, R, Q, S = self.E, self.R, self.Q, self.S12
        assert E.ALT == ALT and E.STRATA == STRATA
        with tempfile.TemporaryDirectory(prefix='stage4qe_figs_') as tmp:
            # (E.run_leg is Q.run_leg unless S4QE_STRATA names another tag)
            B = E.run_leg(Q, 'off', tmp, 'a2c')
            A = E.run_leg(Q, 'on', tmp, 'a2c')
        os.chdir(ROOT)
        if ALT:
            return self.strata_alt(dose, posts, marg13, order4, B, A)
        same = (all(int(x['n']) == len(self.rows)
                    and np.array_equal(x['rows'], self.rows) for x in (A, B))
                and np.array_equal(A['strat'], B['strat'])
                and np.array_equal(A['sepbin'], B['sepbin']))
        moved = B['cell'] != A['cell']
        per = [int(moved[B['sepbin'] == b].sum())
               for b in range(int(B['sepbin'].max()) + 1)]
        m = re.search(r"pairs in another \(velocity, angle\) cell after the "
                      r"correction: (\d+); by separation bin ([\d, ]+);",
                      self.rd)
        rec = (int(m.group(1)),
               [int(x) for x in m.group(2).split(',')]) if m else None
        self.check("the legs of calcs/stage4qd_edr3_refit.py (stored cell "
                   "log-probabilities times the pairs of the shared loader) "
                   "hold the pairs of this script, each in the same quality "
                   "quartile and separation bin in both legs",
                   same and rec == (int(moved.sum()), per),
                   f"{len(self.rows)} pairs; in another (velocity, angle) "
                   f"cell after the correction: {int(moved.sum())}, by "
                   f"separation bin {per}; {F_RD} has {rec}")
        self.cell_on = A['cell']
        dmax, grid = 0.0, True
        for law, seed in RUNS:
            k = f'{law}_{seed}'
            ALL0, g0, L0 = R.load_strata(R.STRATA_EDR3, seed, law)
            dmax = max(dmax, float(np.max(np.abs(B['ALL_' + k] - ALL0))))
            grid = (grid and np.array_equal(B['LNPI_' + k], L0)
                    and np.array_equal(A['LNPI_' + k], L0)
                    and np.array_equal(B['gS_' + k], g0)
                    and np.array_equal(A['gS_' + k], g0))
        self.check("the strata tables rebuilt with the switch unset against "
                   "the stored tables the figure script reads "
                   "(data/stage9i_tables_*, data/stage9j_tables_*), largest "
                   "|difference| in lnL; same amplitude nodes and companion "
                   "prior", dmax <= TOL and grid,
                   f"{dmax:.3e} (mark {TOL:g}); nodes and prior equal: "
                   f"{grid}; with the switch set the tables move by up to "
                   f"{float(A['dmax']):.2f}")

        def dose_of(x):
            X = E.parse11b(E.run11b(S, E.Tables(
                {c: x[f'ALL_{c[0]}_{c[1]}'] for c in RUNS})))
            os.chdir(ROOT)
            return np.array([X['D'][c] for c in order4]), X
        d_off, _ = dose_of(B)
        d_on, XA = dose_of(A)
        dose = np.asarray(dose)
        self.check("Figure 2a, the route (per-quartile read of "
                   "calcs/stage11b_r1read.py on the tables rebuilt with the "
                   "switch unset) against the 16 amplitudes the figure "
                   "script parses from data/stage9j_stdext.txt",
                   d_off.shape == dose.shape and np.array_equal(d_off, dose),
                   f"values that differ: {int(np.sum(d_off != dose))} of 16")
        posts_on, w_off, dw, dx, g3c = {}, {}, 0.0, 0.0, True
        for law, seed in order4:
            k = f'{law}_{seed}'
            A13, w_st = posts[(law, seed)]
            w = {}
            for st, x in (('off', B), ('on', A)):
                zd = marg13(x['ALL_' + k], x['LNPI_' + k], [0, 1, 2])
                w[st] = np.exp(zd - logsumexp(zd))
            dw = max(dw, float(np.max(np.abs(w['off'] - w_st))))
            p9 = E.post9j(R, A['ALL_' + k], A['gS_' + k], A['LNPI_' + k])
            dx = max(dx, float(np.max(np.abs(p9['w'] - w['on']))),
                     float(np.max(np.abs(np.asarray(A['gS_' + k]) - A13))))
            am = float(np.sum(w['on']*A13))
            g3c = g3c and abs(am - XA['C'][(law, seed)]['DROP']) <= 0.002
            posts_on[(law, seed)] = (A13, w['on'])
            w_off[(law, seed)] = w_st
        self.check("Figure 3a, the route (the figure script's combiner on "
                   "the tables rebuilt with the switch unset) against its "
                   "posterior on the stored tables, largest |difference| of "
                   "a posterior weight", dw <= TOL, f"{dw:.3e} (mark {TOL:g})")
        self.check("Figure 3a on the corrected tables: the figure script's "
                   "combiner against the combiner of "
                   "calcs/stage11b_r1read.py (post9j of "
                   "calcs/stage4qe_reads.py), weights and amplitude nodes",
                   dx <= TOL, f"largest |difference| {dx:.3e} (mark {TOL:g})")
        g3c = self.check("G-F3 on the corrected tables: marginal amplitude "
                         "of the clean strata against the value the stage "
                         "11b reader prints (4 values, <= 0.002)", g3c,
                         "the reader prints " + "; ".join(
                             f"{l} {s} {XA['C'][(l, s)]['DROP']:.3f}"
                             for l, s in order4))
        # the same numbers as the reads printed them (detail lines S15-S18,
        # S49 of data/stage4qe_reads.txt)
        nrec, nsame = 0, 0
        for q in range(4):
            r = self._detail(f'S{15 + q}')
            for i, c in enumerate(order4):
                nrec += 2
                nsame += (c in r and r[c][0] == float(dose[i][q]))
                nsame += (c in r and r[c][1] == float(d_on[i][q]))
        r = self._detail('S49')
        for c in order4:
            nrec += 2
            nsame += (c in r and f"{r[c][0]:.3f}" == f"{w_off[c][0]:.3f}")
            nsame += (c in r and f"{r[c][1]:.3f}"
                      == f"{posts_on[c][1][0]:.3f}")
        rec_ok = self.check(
            "Figures 2a and 3a against the detail lines S15 to S18 and S49 "
            f"of {F_RD} (per-quartile amplitudes and the posterior share of "
            "zero amplitude, before and after)", nsame == nrec,
            f"{nsame} of {nrec} numbers equal to the printed digits")
        self.note("Figure 2a, amplitude per quartile Q1 to Q4, before -> "
                  "after: " + "; ".join(
                      f"[{l} {s_}] {dose[i].tolist()} -> {d_on[i].tolist()}"
                      for i, (l, s_) in enumerate(order4)))
        self.note("Figure 3a, posterior share of zero amplitude on the clean "
                  "strata, before -> after: " + "; ".join(
                      f"[{l} {s_}] {w_off[(l, s_)][0]:.3f} -> "
                      f"{posts_on[(l, s_)][1][0]:.3f}" for l, s_ in order4))
        return d_on, posts_on, g3c and rec_ok

    def strata_alt(self, dose, posts, marg13, order4, B, A):
        """strata() under S4QE_STRATA: the same steps on the strata tables
        of the tag (B, A = its legs). dose, posts = the figure script's
        values from the committed tables, made at the earlier ceiling term:
        they are not the switch-off point of the tag (that is the tables of
        the tag and the text its run wrote) and are set beside the result"""
        from scipy.special import logsumexp
        E, R, Q, S = self.E, self.R, self.Q, self.S12
        new = '2.0' if STRATA == 'c20' else f'tag {STRATA}'
        same = (all(int(x['n']) == len(self.rows)
                    and np.array_equal(x['rows'], self.rows) for x in (A, B))
                and np.array_equal(A['strat'], B['strat'])
                and np.array_equal(A['sepbin'], B['sepbin']))
        moved = B['cell'] != A['cell']
        per = [int(moved[B['sepbin'] == b].sum())
               for b in range(int(B['sepbin'].max()) + 1)]
        m = re.search(r"pairs in another \(velocity, angle\) cell after the "
                      r"correction: (\d+); by separation bin ([\d, ]+);",
                      self.rd)
        rec = (int(m.group(1)),
               [int(x) for x in m.group(2).split(',')]) if m else None
        self.check("the legs of calcs/stage4qd_edr3_refit.py on the strata "
                   f"files of tag {STRATA} (stored cell log-probabilities "
                   "times the pairs of the shared loader) hold the pairs of "
                   "this script, each in the same quality quartile and "
                   "separation bin in both legs",
                   same and rec == (int(moved.sum()), per),
                   f"{len(self.rows)} pairs; in another (velocity, angle) "
                   f"cell after the correction: {int(moved.sum())}, by "
                   f"separation bin {per}; {F_RD} has {rec}")
        self.cell_on = A['cell']
        sc = E.strata_cfg(Q.config(R, 'a2c'))['options']['base']['strata']
        dmax, dceil, grid, w_st = 0.0, 0.0, True, {}
        for law, seed in RUNS:
            k = f'{law}_{seed}'
            ALL0, g0, L0 = R.load_strata(R.STRATA_EDR3, seed, law)
            ALLx, gx, Lx = R.load_strata(sc, seed, law)
            dmax = max(dmax, float(np.max(np.abs(B['ALL_' + k] - ALLx))))
            dceil = max(dceil, float(np.max(np.abs(ALLx - ALL0))))
            grid = (grid and np.array_equal(Lx, L0) and np.array_equal(gx, g0)
                    and np.array_equal(B['LNPI_' + k], L0)
                    and np.array_equal(A['LNPI_' + k], L0)
                    and np.array_equal(B['gS_' + k], g0)
                    and np.array_equal(A['gS_' + k], g0))
            zd = marg13(ALLx, Lx, [0, 1, 2])
            w_st[(law, seed)] = np.exp(zd - logsumexp(zd))
        self.check(f"Figures 2a and 3a: the strata tables of tag {STRATA} "
                   "rebuilt with the switch unset against the stored tables "
                   "of the tag, largest |difference| in lnL; amplitude nodes "
                   "and companion prior as in the tables the figure script "
                   "reads", dmax <= TOL and grid,
                   f"{dmax:.3e} (mark {TOL:g}); nodes and prior equal: "
                   f"{grid}; measured, not checked: the tables of the tag "
                   f"against the tables the figure script reads "
                   f"(data/stage9i_tables_*, data/stage9j_tables_*, ceiling "
                   f"term 1.4142) differ by up to {dceil:.2f}; with the "
                   f"switch set the tables of the tag move by up to "
                   f"{float(A['dmax']):.2f}")
        # the text the run of the tag wrote, parsed by the figure script's
        # own lines
        f9 = f'{E.SDIR}/stage9j_stdext_t3{STRATA}.txt'
        if not os.path.exists(f9):
            self.check(f"Figures 2a and 3a: the text of the run of tag "
                       f"{STRATA}", False, f"{f9} does not exist")
            raise SystemExit(f"stage 4QE figures: STOP, {f9} does not exist")
        ns = dict(openr=rtext, re=re, np=np)
        exec(self.own("t9j = openr('data/stage9j_stdext.txt')",
                      'assert len(mdrop_t) == 4',
                      swap=("'data/stage9j_stdext.txt'", repr(f9))), ns)
        dose_x, mdrop_x = ns['dose'], ns['mdrop_t']

        def dose_of(x):
            X = E.parse11b(E.run11b(S, E.Tables(
                {c: x[f'ALL_{c[0]}_{c[1]}'] for c in RUNS})))
            os.chdir(ROOT)
            return np.array([X['D'][c] for c in order4]), X
        d_off, _ = dose_of(B)
        d_on, XA = dose_of(A)
        dose = np.asarray(dose)
        self.check("Figure 2a, the route (per-quartile read of "
                   "calcs/stage11b_r1read.py on the tables of tag "
                   f"{STRATA} rebuilt with the switch unset) against the 16 "
                   f"amplitudes the figure script's own lines parse from "
                   f"{f9}, the text the run of the tag wrote",
                   d_off.shape == dose_x.shape
                   and np.array_equal(d_off, dose_x),
                   f"values that differ: {int(np.sum(d_off != dose_x))} of "
                   f"16; measured, not checked: {int(np.sum(d_off != dose))} "
                   f"of 16 differ from the amplitudes of the committed "
                   f"figure (data/stage9j_stdext.txt, ceiling term 1.4142)")
        posts_on, w_off, dw, dx, g3c, g3x = {}, {}, 0.0, 0.0, True, True
        for i4, (law, seed) in enumerate(order4):
            k = f'{law}_{seed}'
            A13 = posts[(law, seed)][0]
            w = {}
            for st, x in (('off', B), ('on', A)):
                zd = marg13(x['ALL_' + k], x['LNPI_' + k], [0, 1, 2])
                w[st] = np.exp(zd - logsumexp(zd))
            dw = max(dw, float(np.max(np.abs(w['off'] - w_st[(law, seed)]))))
            g3x = g3x and abs(float(np.sum(w['off']*A13))
                              - mdrop_x[i4]) <= 0.002
            p9 = E.post9j(R, A['ALL_' + k], A['gS_' + k], A['LNPI_' + k])
            dx = max(dx, float(np.max(np.abs(p9['w'] - w['on']))),
                     float(np.max(np.abs(np.asarray(A['gS_' + k]) - A13))))
            am = float(np.sum(w['on']*A13))
            g3c = g3c and abs(am - XA['C'][(law, seed)]['DROP']) <= 0.002
            posts_on[(law, seed)] = (A13, w['on'])
            w_off[(law, seed)] = w['off']
        self.check("Figure 3a, the route (the figure script's combiner on "
                   f"the tables of tag {STRATA} rebuilt with the switch "
                   "unset) against its posterior on the stored tables of the "
                   "tag, largest |difference| of a posterior weight",
                   dw <= TOL, f"{dw:.3e} (mark {TOL:g})")
        g3x = self.check("G-F3 with the switch unset on the tables of tag "
                         f"{STRATA}: marginal amplitude of the clean strata "
                         "against the value the run of the tag printed (4 "
                         "values, <= 0.002)", g3x,
                         f"the run printed {mdrop_x}")
        self.check("Figure 3a on the corrected tables: the figure script's "
                   "combiner against the combiner of "
                   "calcs/stage11b_r1read.py (post9j of "
                   "calcs/stage4qe_reads.py), weights and amplitude nodes",
                   dx <= TOL, f"largest |difference| {dx:.3e} (mark {TOL:g})")
        g3c = self.check("G-F3 on the corrected tables: marginal amplitude "
                         "of the clean strata against the value the stage "
                         "11b reader prints (4 values, <= 0.002)", g3c,
                         "the reader prints " + "; ".join(
                             f"{l} {s} {XA['C'][(l, s)]['DROP']:.3f}"
                             for l, s in order4))
        nrec, nsame = 0, 0
        for q in range(4):
            r = self._detail(f'S{15 + q}')
            for i, c in enumerate(order4):
                nrec += 2
                nsame += (c in r and r[c][0] == float(d_off[i][q]))
                nsame += (c in r and r[c][1] == float(d_on[i][q]))
        r = self._detail('S49')
        for c in order4:
            nrec += 2
            nsame += (c in r and f"{r[c][0]:.3f}" == f"{w_off[c][0]:.3f}")
            nsame += (c in r and f"{r[c][1]:.3f}"
                      == f"{posts_on[c][1][0]:.3f}")
        rec_ok = self.check(
            "Figures 2a and 3a against the detail lines S15 to S18 and S49 "
            f"of {F_RD} (per-quartile amplitudes and the posterior share of "
            f"zero amplitude on the tables of tag {STRATA}, before and "
            f"after)", nsame == nrec,
            f"{nsame} of {nrec} numbers equal to the printed digits")
        self.note(f"Figures 2a and 3a are drawn from the strata tables of "
                  f"tag {STRATA}: the stratified fits with the noise term of "
                  f"the model's selection ceiling at {new} sigma, as the "
                  f"full-sample fits have it. The committed figure was drawn "
                  f"from tables made at 1.4142. In the sections of Figures 2 "
                  f"and 3, 'switch off -> corrected' therefore holds two "
                  f"steps for these panels; the next two notes give them "
                  f"apart.")
        self.note("Figure 2a, amplitude per quartile Q1 to Q4, committed "
                  f"figure (1.4142, switch off) -> {new}, switch off -> "
                  f"{new}, corrected: " + "; ".join(
                      f"[{l} {s_}] {dose[i].tolist()} -> "
                      f"{d_off[i].tolist()} -> {d_on[i].tolist()}"
                      for i, (l, s_) in enumerate(order4)))
        self.note("Figure 3a, posterior share of zero amplitude on the clean "
                  f"strata, committed figure (1.4142, switch off) -> {new}, "
                  f"switch off -> {new}, corrected: " + "; ".join(
                      f"[{l} {s_}] {posts[(l, s_)][1][0]:.3f} -> "
                      f"{w_off[(l, s_)][0]:.3f} -> "
                      f"{posts_on[(l, s_)][1][0]:.3f}" for l, s_ in order4))
        return d_on, posts_on, g3c and g3x and rec_ok

    def newton_cell(self, t11g, nb_m, nb_all, lad, b05, label, pex, pcl,
                    lab_all, n_band, n_over):
        """the expectations of the fitted Newton cell in the inset of
        Figure 5, rounded once (half up) from the unrounded values that the
        4QE lines of the stage 11G text carry; label = the string made from
        the two-decimal values of the same text (the route of draft 0.21,
        which rounds a second time). Every other number of the inset is set
        against its unrounded value where the text has one and is left as
        it is. -> the string for the inset"""
        import decimal
        from scipy.stats import poisson

        def once(x, nd):
            return str(decimal.Decimal(repr(float(x))).quantize(
                decimal.Decimal(1).scaleb(-nd),
                rounding=decimal.ROUND_HALF_UP))

        def rng(v, nd):
            a, b = once(min(v), nd), once(max(v), nd)
            return a if a == b else f"{a}-{b}"
        u = [tuple(float(x) for x in g) for g in re.findall(
            r"^  4QE seed \d+: landed matched expectation ([\d.]+) / "
            r"([\d.]+); counts on corrected velocities \(\d+, \d+\): "
            r"P\(>= \d+\) [\dEe.+-]+, P\(<= \d+\) [\dEe.+-]+; all "
            r"separations ([\d.]+) / ([\d.]+) against", t11g, re.M)]
        if len(u) != len(nb_m):
            self.note("Figure 5, inset: the stage 11G text read here has no "
                      "4QE lines with unrounded expectations; the fitted "
                      f"Newton cell is printed from its two decimals: {label}")
            return label
        same = (all(f"{a:.2f}" == f"{x[0]:.2f}" and f"{b:.2f}" == f"{x[1]:.2f}"
                    for (a, b, _, _), x in zip(nb_m, u))
                and all(f"{a:.2f}" == f"{x[2]:.2f}"
                        and f"{b:.2f}" == f"{x[3]:.2f}"
                        for (a, b), x in zip(nb_all, u)))
        good = self.check(
            "Figure 5, inset: the unrounded expectations of the 4QE lines "
            "of the stage 11G text, printed with two decimals, against the "
            "two-decimal values of the same text that the figure script "
            "parses (fitted Newton cell at s >= 6 kAU and at all "
            "separations, both realizations)", same,
            "; ".join(f"{x[0]:.4f} / {x[1]:.4f} and {x[2]:.4f} / {x[3]:.4f} "
                      f"against {a:.2f} / {b:.2f} and {c:.2f} / {d:.2f}"
                      for x, (a, b, _, _), (c, d) in zip(u, nb_m, nb_all)))
        if not good:
            raise SystemExit("stage 4QE figures: STOP, the unrounded "
                             "expectations are not those of the parsed lines")
        new = f"({rng([x[0] for x in u], 1)}, {rng([x[1] for x in u], 1)})"
        tails = (rng([float(poisson.sf(n_band - 1, x[0])) for x in u], 3),
                 rng([float(poisson.cdf(n_over, x[1])) for x in u], 3))
        alls = (f"({rng([x[2] for x in u], 0)}, "
                f"{rng([x[3] for x in u], 0)})")
        # two-decimal values of the other lines whose second decimal is 5:
        # their first decimal cannot be settled from this text
        open_ = sorted({f"{v:.2f}" for vals in (lad[0.1], lad[0.35],
                                                 b05[0.1], b05[0.35])
                        for row_ in vals for v in row_[:2]
                        if f"{v:.2f}".endswith('5')})
        self.note(
            "Figure 5, inset, rounding. The fitted Newton cell is printed "
            f"rounded once from the unrounded expectations: {new} (from two "
            f"decimals, as in draft 0.21, it would read {label}"
            + ("; the same" if new == label else "; DIFFERENT") + "). The "
            f"other numbers of the inset are left as they were and set "
            f"against their unrounded values: tail of the band count {pex} "
            f"(from the unrounded expectations {tails[0]}"
            + ("" if tails[0] == pex else ", DIFFERENT") + "); tail of the "
            f"overshoot count {pcl} (from the unrounded expectations "
            f"{tails[1]}" + ("" if tails[1] == pcl else ", DIFFERENT")
            + f"); all separations {lab_all} (rounded once {alls}"
            + ("" if alls == lab_all else ", DIFFERENT") + "). The companion "
            "ladder and the rows at amplitude 0.5 exist with two decimals "
            "only; of their values "
            + (", ".join(open_) + " end in 5, so the first decimal printed "
               "for them is not settled by this text" if open_ else
               "none ends in 5, so their first decimal is settled"))
        return new

    def _detail(self, key):
        """a detail line of the reads -> {(law, seed): (before, after)}"""
        hit = [l for l in self.rd.split('\n') if l.startswith(key + ' ')]
        if len(hit) != 1:
            return {}
        return {(a, int(b)): (float(c), float(e)) for a, b, c, e in re.findall(
            r"(simple|BE) (\d+) ([\d.]+) -> ([\d.]+) \(", hit[0])}

    def hist_check(self, data_2d):
        """the data histograms of Figure 1 against the per-pair cells of the
        corrected leg"""
        if self.cell_on is None:
            return
        nb = len(data_2d)
        nv, ng = data_2d[0].shape
        h = np.bincount(self.cell_on, minlength=nb*nv*ng).reshape(nb, nv, ng)
        self.check("Figure 1, data histograms of this run against the "
                   "per-pair cells of the corrected leg",
                   all(np.array_equal(h[bi], data_2d[bi].astype(np.int64))
                       for bi in range(nb)),
                   f"pairs per separation bin {[int(x.sum()) for x in h]}")

    # ---- the outputs of the refit queue -----------------------------------
    def meter_text(self):
        p = METER_Q.format(tag=self.qtag)
        if not os.path.exists(p):
            self.waits('fig2_dosecurve', 'panel (b)',
                       f"{p} does not exist yet (queue step M1)")
            return None
        t = rtext(p)
        if not re.search(r"^GATES: .* ALL PASS", t, re.M):
            self.waits('fig2_dosecurve', 'panel (b)',
                       f"{p} has no line 'GATES: ... ALL PASS' (queue step "
                       f"M1 not finished, or its gates failed)")
            return None
        self.say(f"Figure 2b: the meter is read from {p}")
        return t

    def cubes(self):
        """which older-rule cubes on corrected velocities are ready. A cube
        counts when the fit text has the PROF row of its realization and
        family, its four files load, and the switch-off cube of the same
        run equals the stored cube in every bit (gate G4QE-0 of the fitter,
        read here again; a difference is a failed check and stops the run)"""
        if self._cubes is not None:
            return self._cubes
        txt = TXT_Q.format(tag=self.qtag)
        t = rtext(txt) if os.path.exists(txt) else ''
        ready, why = {}, []
        for law, seed in RUNS:
            good = bool(re.search(rf"^PROF full seed {seed} {law}: ", t,
                                  re.M))
            if not good:
                why.append(f"{law} {seed}: no PROF row in {txt}")
            else:
                try:
                    q = {k: np.load(CUBE_Q.format(k=k, tag=self.qtag,
                                                  seed=seed, law=law))
                         for k in ('cube', 'cubevt', 'cubeoff', 'cubevtoff')}
                    st = {k: np.load(CUBE_ST.format(k=k, seed=seed, law=law))
                          for k in ('cube', 'cubevt')}
                except Exception as e:      # missing or half-written file
                    good = False
                    why.append(f"{law} {seed}: a cube file does not load "
                               f"({type(e).__name__})")
            if good:
                same = all(q[a].shape == st[b].shape and q[a].dtype
                           == st[b].dtype and q[a].tobytes() == st[b].tobytes()
                           for a, b in (('cubeoff', 'cube'),
                                        ('cubevtoff', 'cubevt')))
                good = self.check(
                    f"queue run, {law} {seed}: its switch-off cube and "
                    f"velocity-only twin against the stored older-rule cube "
                    f"and twin", same,
                    "equal in every bit" if same else "NOT equal")
                if not same:
                    why.append(f"{law} {seed}: switch-off cube differs")
            ready[(law, seed)] = good
        self._cubes = dict(ready=ready, all=all(ready.values()),
                           why='; '.join(why))
        return self._cubes

    def _kq(self, k):
        return lambda seed, law: np.load(CUBE_Q.format(
            k=k, tag=self.qtag, seed=seed, law=law))

    def _kst(self, k):
        return lambda seed, law: np.load(CUBE_ST.format(
            k=k, seed=seed, law=law))

    # ---- Figure 3b --------------------------------------------------------
    def pinned(self, pin, D2cur, order4):
        """amplitude and lnL gain at pinned companion fractions from the
        corrected older-rule cubes, by the figure script's own lines (reader
        C of calcs/stage12a_kernel_read.py); (None, None) while waiting"""
        S = self.S12
        rd = lambda kc6: S['reader_C'](dict(KC6=kc6))[0]       # noqa: E731
        ns = rd(self._kst('cube'))
        os.chdir(ROOT)
        self.check("Figure 3b, the route (reader C of "
                   "calcs/stage12a_kernel_read.py, which runs the figure "
                   "script's own pinned-fraction lines) on the stored cubes "
                   "against the table computed in this run",
                   ns['pin'] == pin and ns['D2cur'] == D2cur,
                   "12 pinned cells and 4 differences equal in every value"
                   if ns['pin'] == pin else "NOT equal")
        cs = self.cubes()
        if not cs['all']:
            self.waits('fig3_priorfamily', 'panel (b)',
                       "the older-rule cubes on corrected velocities, queue "
                       f"steps A31 and A101 ({cs['why']})")
            return None, None
        ns = rd(self._kq('cubeoff'))
        self.check("Figure 3b, the same reader on the switch-off cubes of "
                   "the queue's run against the table of this run",
                   ns['pin'] == pin and ns['D2cur'] == D2cur,
                   "equal in every value" if ns['pin'] == pin
                   else "NOT equal")
        ns = rd(self._kq('cube'))
        os.chdir(ROOT)
        new = ns['pin']
        z35 = max(float(new[(l, s, 0.35)][0]) for l, s in order4)
        self.note("Figure 3b on corrected velocities (amplitude / lnL gain "
                  "at pinned 0.10, 0.20, 0.35): " + "; ".join(
                      f"[{l} {s}] " + " ".join(
                          f"{new[(l, s, fv)][0]:.2f}/{new[(l, s, fv)][1]:+.1f}"
                          for fv in (0.10, 0.20, 0.35))
                      for l, s in order4)
                  + "; before: " + "; ".join(
                      f"[{l} {s}] " + " ".join(
                          f"{pin[(l, s, fv)][0]:.2f}/{pin[(l, s, fv)][1]:+.1f}"
                          for fv in (0.10, 0.20, 0.35))
                      for l, s in order4))
        self.note("Figure 3b, the label 'alpha = 0 exactly' at 0.35: largest "
                  f"pinned amplitude there {z35:.3f} -> the label "
                  f"{'holds' if z35 == 0.0 else 'DOES NOT HOLD'}")
        return new, ns['D2cur']

    # ---- Figure 4 ---------------------------------------------------------
    def _jg(self, c2d, cvt):
        """the lines calcs/stage7jg_read.py prints, from its source, on the
        five-node part (fpm <= 2.4) of the six-node cubes c2d and cvt
        ({(law, seed): cube}); the slice is the one of loaders() of
        calcs/stage12a_kernel_read.py"""
        S = self.S12
        k2 = self.Q.shelf_loaders(self.R, c2d)['KC5']
        kv = self.Q.shelf_loaders(self.R, cvt)['KC5']
        s = S['src_of']('stage7jg_read.py')
        s = S['sub'](s, "np.load(f'data/stage7j_cube_full_photow_{seed}_"
                     "{law}.npy')", 'KC2D(seed, law)')
        s = S['sub'](s, "np.load(f'data/stage7j_cubevt_full_photow_{seed}_"
                     "{law}.npy')", 'KCVT(seed, law)')
        s = S['sub'](s, "np.load(f'data/{tagf}_full_photow_{seed}_simple"
                     ".npy')", "KX[tagf](seed, 'simple')")
        s = S['sub'](s, "np.load(f'data/{tagf}_full_photow_{seed}_BE.npy')",
                     "KX[tagf](seed, 'BE')")
        parts = s.split("with open('data/stage7jg_read.txt', 'w') as f:")
        assert len(parts) == 2
        ns = S['run'](parts[0], dict(
            KC2D=k2, KCVT=kv, KX={'stage7j_cube': k2, 'stage7j_cubevt': kv}),
            'stage7jg_read.py')
        os.chdir(ROOT)
        return [str(x) for x in ns['L']]

    def phantom(self):
        """the text of the 7J-g read on the corrected older-rule cubes (the
        right pair of Figure 4), or None while waiting"""
        want = rtext(F_7JG).split('\n')
        while want and want[-1] == '':
            want.pop()
        load = lambda f: {(l, s): f(s, l) for l, s in RUNS}     # noqa: E731
        got = self._jg(load(self._kst('cube')), load(self._kst('cubevt')))
        got = "\n".join(got).split('\n')
        self.check("Figure 4, the route (calcs/stage7jg_read.py from its "
                   "source on the fpm <= 2.4 part of the stored older-rule "
                   f"cubes and their velocity-only twins) against {F_7JG}",
                   got == want,
                   f"{len(got)} lines, all equal" if got == want else
                   f"{sum(a == b for a, b in zip(got, want))} of "
                   f"{len(want)} lines equal")
        cs = self.cubes()
        if not cs['all']:
            self.waits('fig6_phantom', 'right pair (the whole figure is not '
                       'drawn)', "the older-rule cubes on corrected "
                       f"velocities, queue steps A31 and A101 ({cs['why']})")
            return None
        got = self._jg(load(self._kq('cubeoff')), load(self._kq('cubevtoff')))
        got = "\n".join(got).split('\n')
        self.check("Figure 4, the same reader on the switch-off cubes of "
                   f"the queue's run against {F_7JG}", got == want,
                   "all lines equal" if got == want else "NOT equal")
        new = self._jg(load(self._kq('cube')), load(self._kq('cubevt')))
        rows = [l for l in new if re.match(r"\[(simple|BE) \d+ (2D|vt) sq0\]",
                                           l)]
        self.note("Figure 4 on corrected velocities, the rows drawn: "
                  + "; ".join(l.split(' W_a')[0] for l in rows))
        return "\n".join(new)

    # ---- the cells of the model side --------------------------------------
    def _cells11g(self, kc6=None):
        """the cells of the boosted rows of calcs/stage11g_censusmatched.py,
        by its own lines, on the stored cubes or on the cubes handed in. The
        grids and the companion prior are the lines of
        calcs/stage7ka_median.py, as cells7ka() of calcs/stage4qe_reads.py
        takes them (stage 11G takes its own from calcs/stage7kb_census.py;
        that the two agree is shown by the check of cells() on the stored
        text)"""
        S, C_OLD = self.S12, self.E.C_OLD
        grid = S['cut'](S['src_of']('stage7ka_median.py'),
                        '# --- grids + landed anchor (photow3 convention)',
                        'def build_pop(seed):')
        blk = textwrap.dedent(S['cut'](
            S['src_of']('stage11g_censusmatched.py'),
            "        cwl = np.load(", "        for tag, ix in cells:"))
        if kc6 is not None:
            blk = S['sub'](blk, C_OLD, 'KC6(seed, law)')
        else:
            assert blk.count(C_OLD) == 1
        res = {}
        for seed in (31, 101):
            for law in ('simple', 'BE'):
                ns = dict(np=np, seed=seed, law=law)
                if kc6 is not None:
                    ns['KC6'] = kc6
                exec(compile(grid + "\n" + blk, 'stage11g_censusmatched.py',
                             'exec'), ns)
                for tag, ix in ns['cells']:
                    res[(seed, law, tag)] = dict(
                        idx=tuple(int(i) for i in ix),
                        line=(f"{law:<6} {tag:<22} (a={ns['A_GRID'][ix[0]]}, "
                              f"fc={ns['FCOMP_GRID'][ix[3]]}, "
                              f"fpm={ns['FPM_GRID'][ix[6]]}, "
                              f"kw={ns['KW_GRID'][ix[7]]}, "
                              f"sq={ns['SQ_GRID'][ix[8]]})"))
        os.chdir(ROOT)
        return res

    @staticmethod
    def _sections(text, a, b):
        """a text with one block per realization -> {31: ..., 101: ...}"""
        i, j = text.index(a), text.index(b)
        return {31: text[i:j], 101: text[j:]}

    def _found(self, c7, c11, t7ka, t7l, t11g):
        """how many cell lines of 7K-a, 7L, 11G (Newton-best) and 11G
        (boosted rows) occur in the texts, each in the block of its
        realization"""
        E = self.E
        s7 = self._sections(t7ka, '== seed 31 ==', '== seed 101 ==')
        sl = self._sections(t7l, '== seed 31 ==', '== seed 101 ==')
        s11 = self._sections(t11g, '================= seed 31',
                             '================= seed 101')
        nm = {'newton': 'newton-best ', 'prof-simple': 'boost-simple',
              'prof-BE': 'boost-BE    '}
        n7 = sum((E.cell7ka_line(tag, d) + ': R = ') in s7[seed]
                 for (seed, tag), d in c7.items())
        nl = sum(bool(re.search(
            rf"^{re.escape(nm[tag])} alpha={d['al']}: step = [\d.]+ "
            rf"\(fcomp={d['fcm']}, fpm={d['fpm']}, kw={d['kw']}, "
            rf"sq={d['sq']}\)", sl[seed], re.M))
            for (seed, tag), d in c7.items())
        n11 = sum(E.cell11g_line(c7[(s, 'newton')]) in s11[s]
                  for s in (31, 101))
        nb = sum(d['line'] in s11[seed] for (seed, law, tag), d in c11.items())
        return n7, nl, n11, nb

    def cells(self, t7ka, t7l, t11g):
        """whether the cells at which the model side is evaluated are where
        they were. t7ka, t7l, t11g = the model-side texts the figure script
        read (the stored ones unless P1F_7KA, P1F_7L, P1F_11G were given).
        -> dict known (the corrected cubes exist), m7k / m11g (the texts of
        7K-a and 7L / of 11G are evaluated at the cells of the corrected
        cubes), fig1 (the cell of Figure 1's curves)"""
        E, S = self.E, self.S12
        st7, stl, st11 = rtext(E.F7KA), rtext('data/stage7l_step.txt'), \
            rtext(E.F11G)
        old7, old11 = E.cells7ka(S), self._cells11g()
        os.chdir(ROOT)
        n = self._found(old7, old11, st7, stl, st11)
        self.check("the cells of the model side by the scripts' own lines "
                   "on the stored older-rule cubes against the stored texts "
                   "(7K-a: Newton-best and best cell per family; 7L: the "
                   "same cells; 11G: Newton-best cell; 11G: cells of its "
                   "boosted rows)", n == (6, 6, 2, len(old11)),
                   f"{n[0]} of 6, {n[1]} of 6, {n[2]} of 2 and {n[3]} of "
                   f"{len(old11)} cell lines found")
        cs = self.cubes()
        if not cs['all']:
            why = ("whether the cell moves is read on the older-rule cubes "
                   "on corrected velocities, queue steps A31 and A101")
            self.waits('fig1_vgamma', 'model curves',
                       why + "; then the GPU, a few minutes")
            self.waits('fig4_census', 'inset, model expectations',
                       "drawn now from the stored text of stage 11G; " + why)
            self.waits('fig5_medians', 'model rows',
                       "drawn now from the stored texts of stages 7K-a and "
                       "7L; " + why)
            return dict(known=False, m7k=False, m11g=False, fig1=None)
        off7, off11 = E.cells7ka(S, self._kq('cubeoff')), \
            self._cells11g(self._kq('cubeoff'))
        self.check("the same lines on the switch-off cubes of the queue's "
                   "run return the cells of the stored cubes",
                   all(off7[k]['idx'] == old7[k]['idx']
                       and off7[k]['al'] == old7[k]['al'] for k in old7)
                   and all(off11[k]['idx'] == old11[k]['idx'] for k in old11),
                   f"{len(old7)} and {len(old11)} cells")
        new7, new11 = E.cells7ka(S, self._kq('cube')), \
            self._cells11g(self._kq('cube'))
        os.chdir(ROOT)
        mv7 = [f"realization {s} {tag}: {E.cell7ka_line(tag, old7[(s, tag)])}"
               f" -> {E.cell7ka_line(tag, new7[(s, tag)])}"
               for (s, tag) in old7
               if (new7[(s, tag)]['idx'], new7[(s, tag)]['al'])
               != (old7[(s, tag)]['idx'], old7[(s, tag)]['al'])]
        used = [k for k in old11 if k[2] in ('pinned a=0.5 fc=0.1',
                                             'pinned a=0.5 fc=0.35')]
        assert len(used) == 8, used
        mv11 = [f"realization {k[0]} {old11[k]['line']} -> {new11[k]['line']}"
                f" (cell index {old11[k]['idx']} -> {new11[k]['idx']})"
                for k in used if new11[k]['idx'] != old11[k]['idx']]
        self.note("cells of 7K-a and 7L on the corrected older-rule cubes: "
                  + ("none of the six moves" if not mv7 else
                     f"{len(mv7)} of 6 move: " + "; ".join(mv7)))
        self.note("cells of the boosted rows of 11G that Figure 5 prints "
                  "(amplitude 0.5 at companion fractions 0.10 and 0.35): "
                  + ("none of the eight moves" if not mv11 else
                     f"{len(mv11)} of 8 move: " + "; ".join(mv11)))
        n = self._found(new7, {k: new11[k] for k in used}, t7ka, t7l, t11g)
        m7k = n[0] == 6 and n[1] == 6
        m11g = n[2] == 2 and n[3] == 8
        if not m7k:
            self.waits('fig5_medians', 'model rows',
                       "a cell moved and the texts read do not carry the new "
                       f"cells ({n[0]} of 6 lines of 7K-a, {n[1]} of 6 of "
                       "7L): rerun calcs/stage7ka_median.py and "
                       "calcs/stage7l_step.py on the corrected cubes (GPU, "
                       "not in the queue) and pass their outputs with "
                       "P1F_7KA and P1F_7L")
        if not m11g:
            self.waits('fig4_census', 'inset, model expectations',
                       "a cell moved and the text read does not carry the "
                       f"new cells ({n[2]} of 2 Newton-best lines, {n[3]} of "
                       "8 boosted rows): rerun "
                       "calcs/stage11g_censusmatched.py on the corrected "
                       "cubes (GPU, not in the queue) and pass its output "
                       "with P1F_11G")
        d = new7[(31, 'newton')]
        fig1 = tuple(float(d[k]) for k in ('eta', 'wr', 'fcm', 'fpm', 'kw',
                                           'sq'))
        return dict(known=True, m7k=m7k, m11g=m11g, fig1=fig1)


# ===========================================================================
# 2. the driver
# ===========================================================================
STUB = ("class GpuNotUsed(Exception):\n    pass\n\n\n"
        "def run(*a, **k):\n    raise GpuNotUsed()\n")
LOG = []


def out(s=''):
    print(s, flush=True)
    LOG.append(s)


FORMAT = 2            # of the records below (numbers as exact hex floats)
# sha256 of calcs/paper1_figures.py as it was before this stage (draft 0.21;
# its first 16 digits are the hash data/stage4qe_reads.txt of 2026-12-14
# 13:51 UTC names for the file)
REF_SHA = '63798c705a5b275f675c72ad7fcca93dd65151646472eabd924ad1d795a2a780'


def _hex(a):
    a = np.asarray(a)
    if a.dtype.kind not in 'fiub':
        try:
            a = a.astype(float)      # numbers kept in an object array
        except (TypeError, ValueError):
            return [str(v) for v in a.ravel()]
    return [float(v).hex() for v in a.astype(float).ravel()]


def _unhex(v):
    return [float.fromhex(x) for x in v]


def artists(fig):
    """everything a figure plots, as exact values: per axes the lines, bars
    and spans, texts, error bars, labels, ticks, limits, legend"""
    from matplotlib.colors import to_hex
    from matplotlib.patches import Rectangle
    from matplotlib.text import Annotation
    col = lambda c: to_hex(c, keep_alpha=True)                # noqa: E731
    axes = []
    for ax in fig.axes:
        d = dict(title=ax.get_title(), xlabel=ax.get_xlabel(),
                 ylabel=ax.get_ylabel(), xscale=ax.get_xscale(),
                 yscale=ax.get_yscale(), xlim=_hex(ax.get_xlim()),
                 ylim=_hex(ax.get_ylim()), xticks=_hex(ax.get_xticks()),
                 yticks=_hex(ax.get_yticks()),
                 xticklabels=[t.get_text() for t in ax.get_xticklabels()],
                 yticklabels=[t.get_text() for t in ax.get_yticklabels()],
                 lines=[], patches=[], texts=[], collections=[], legend=None)
        for l in ax.lines:
            d['lines'].append(dict(
                x=_hex(l.get_xdata(orig=True)), y=_hex(l.get_ydata(orig=True)),
                label=str(l.get_label()), color=col(l.get_color()),
                ls=str(l.get_linestyle()), lw=float(l.get_linewidth()).hex(),
                marker=str(l.get_marker()),
                ms=float(l.get_markersize()).hex(),
                draw=str(l.get_drawstyle())))
        for p in ax.patches:
            geo = (_hex([p.get_x(), p.get_y(), p.get_width(), p.get_height()])
                   if isinstance(p, Rectangle) else
                   _hex(p.get_path().vertices))
            d['patches'].append(dict(
                kind=type(p).__name__, geo=geo, fc=col(p.get_facecolor()),
                ec=col(p.get_edgecolor()),
                lw=float(p.get_linewidth()).hex()))
        for t in ax.texts:
            e = dict(s=t.get_text(), xy=_hex(t.get_position()),
                     size=float(t.get_fontsize()).hex(),
                     color=col(t.get_color()), ha=t.get_ha(), va=t.get_va(),
                     in_axes_fraction=bool(t.get_transform() is ax.transAxes))
            if isinstance(t, Annotation):
                e['target'] = _hex(t.xy)
            d['texts'].append(e)
        for c in ax.collections:
            segs = (c.get_segments() if hasattr(c, 'get_segments')
                    else [pp.vertices for pp in c.get_paths()])
            d['collections'].append(dict(kind=type(c).__name__,
                                         segs=[_hex(s) for s in segs]))
        leg = ax.get_legend()
        if leg is not None:
            d['legend'] = [t.get_text() for t in leg.get_texts()]
        axes.append(d)
    return dict(size=_hex(fig.get_size_inches()), axes=axes)


def one_pass(kind, src, outdir, gpu):
    """child process: run a figure script and record what it plots.
    kind 'ref': the script as it was before this stage, unchanged; what it
    writes under papers/figs and to data/paper1_figs.txt is sent to outdir,
    and without the GPU its integrator is replaced by a stub that stops the
    run where Figure 1's model curves would be computed.
    kind 'off' / 'on': calcs/paper1_figures.py, which writes to P1F_OUT."""
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib.figure import Figure
    os.chdir(ROOT)
    rec = {}
    real_save, real_open = Figure.savefig, io.open

    def savefig(self, fname, *a, **k):
        base = os.path.basename(str(fname))
        stem = os.path.splitext(base)[0]
        if stem not in rec:
            self.canvas.draw()
            rec[stem] = artists(self)
        if kind == 'ref':
            fname = os.path.join(outdir, base)
        return real_save(self, fname, *a, **k)

    def opener(file, *a, **k):
        f = str(file).replace('\\', '/')
        if kind == 'ref' and f == F_PROV:
            file = os.path.join(outdir, 'paper1_figs.txt')
        elif kind == 'ref' and f == 'calcs/stage2b_population.py' and not gpu:
            return io.StringIO(STUB)
        return real_open(file, *a, **k)

    Figure.savefig, io.open = savefig, opener
    ns = {'__name__': '__main__',
          '__file__': os.path.join(HERE, 'paper1_figures.py')}
    status = 'complete'
    try:
        exec(compile(real_open(src, encoding='utf-8').read(), src, 'exec'),
             ns)
    except SystemExit as e:
        status = f'exit {e.code}'
    except Exception as e:
        if type(e).__name__ != 'GpuNotUsed':
            raise
        status = 'stopped where the model curves of Figure 1 start (no GPU)'
    finally:
        Figure.savefig, io.open = real_save, real_open
    extra = {}
    if kind == 'ref' and 'fig1_vgamma' not in rec and 'data_2d' in ns:
        extra['fig1_data'] = [dict(v=_hex(h.sum(axis=1)), g=_hex(h.sum(axis=0)))
                              for h in ns['data_2d']]
        with real_open(os.path.join(outdir, 'paper1_figs.txt'), 'w',
                       encoding='utf-8') as f:
            f.write("\n".join(ns['L_']) + "\n")
    with real_open(os.path.join(outdir, 'artists.json'), 'w',
                   encoding='utf-8', newline='\n') as f:
        json.dump(dict(kind=kind, status=status, gpu=bool(gpu), format=FORMAT,
                       figures=rec, extra=extra), f)
    print(f"pass {kind}: {status}; figures recorded: {sorted(rec)}",
          flush=True)
    return 0 if status == 'complete' or kind == 'ref' else 1


def child(kind, src, outdir, gpu):
    env = {k: v for k, v in os.environ.items()
           if k not in FITVARS and not k.startswith('P1F_')}
    if kind != 'ref':
        env['P1F_OUT'] = outdir.replace('\\', '/')
        env['P1F_GPU'] = '1' if gpu else '0'
        for k in ('P1F_QTAG', 'P1F_7KA', 'P1F_7L', 'P1F_11G'):
            if kind == 'on' and os.environ.get(k):
                env[k] = os.environ[k]
    if kind == 'on':
        env['T3_ROT'] = '1'
    t0 = time.time()
    r = subprocess.run([sys.executable, '-X', 'utf8',
                        os.path.abspath(__file__), '--pass', kind, '--src',
                        src, '--dir', outdir, '--gpu', '1' if gpu else '0'],
                       env=env, cwd=ROOT)
    p = os.path.join(outdir, 'artists.json')
    A = json.load(io.open(p, encoding='utf-8')) if os.path.exists(p) else None
    return r.returncode, A, time.time() - t0


# ---- comparisons -----------------------------------------------------------
def first_diff(a, b, path=''):
    """where two recorded structures differ first"""
    if type(a) is not type(b):
        return f"{path}: {type(a).__name__} against {type(b).__name__}"
    if isinstance(a, dict):
        for k in a:
            if k not in b:
                return f"{path}/{k}: missing"
            r = first_diff(a[k], b[k], f"{path}/{k}")
            if r:
                return r
        return next((f"{path}/{k}: extra" for k in b if k not in a), '')
    if isinstance(a, list):
        if len(a) != len(b):
            return f"{path}: {len(a)} entries against {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            r = first_diff(x, y, f"{path}[{i}]")
            if r:
                return r
        return ''
    return '' if a == b else f"{path}: {a!r} against {b!r}"


def line_gap(fa, fb):
    """largest relative difference between the plotted lines of two records
    of a figure (said beside a failed comparison, never a pass mark)"""
    g = 0.0
    for a, b in zip(fa['axes'], fb['axes']):
        for la, lb in zip(a['lines'], b['lines']):
            for key in ('x', 'y'):
                u, v = _unhex(la[key]), _unhex(lb[key])
                if len(u) == len(v) and u:
                    u, v = np.array(u), np.array(v)
                    sc = np.maximum(np.maximum(np.abs(u), np.abs(v)), 1e-300)
                    g = max(g, float(np.nanmax(np.abs(u - v)/sc)))
    return g


def count_values(fig):
    n = 0
    for ax in fig['axes']:
        n += sum(len(l['x']) + len(l['y']) for l in ax['lines'])
        n += sum(len(p['geo']) for p in ax['patches'])
        n += sum(len(s) for c in ax['collections'] for s in c['segs'])
        n += len(ax['texts']) + len(ax['xticks']) + len(ax['yticks']) + 4
    return n


def same_pixels(a, b):
    import matplotlib.image as mi
    x, y = mi.imread(a), mi.imread(b)
    if x.shape != y.shape:
        return False, f"sizes {x.shape[1]}x{x.shape[0]} and " \
                      f"{y.shape[1]}x{y.shape[0]}"
    nd = int(np.sum(np.any(x != y, axis=-1)))
    return nd == 0, (f"{x.shape[1]}x{x.shape[0]} pixels, all equal" if nd == 0
                     else f"{nd} of {x.shape[0]*x.shape[1]} pixels differ")


def fmt(v, nd=3):
    return "[" + ", ".join(f"{x:.{nd}f}" for x in v) + "]"


def panel_name(stem, f, i):
    ax = f['axes'][i]
    if stem == 'fig1_vgamma':
        return (f"{'scaled velocity' if i < 4 else 'angle'}, "
                f"{f['axes'][i % 4]['title']}")
    return (ax['title'] or ax['xlabel'] or f"panel {i + 1}").replace('\n', ' ')


def median_rows(f):
    """Figure 6: (label, value, low end, high end) of its six rows"""
    ax = f['axes'][0]
    pts = [l for l in ax['lines'] if l['marker'] == 'o']
    labs = [t['s'] for t in ax['texts']]
    segs = [_unhex(c['segs'][0]) for c in ax['collections']]
    assert len(pts) == len(labs) == len(segs), (len(pts), len(labs),
                                                len(segs))
    return [(labs[k], _unhex(pts[k]['x'])[0], segs[k][0], segs[k][2])
            for k in range(len(pts))]


def describe_change(stem, fa, fb):
    """what differs between two records of a figure, in words: lines"""
    res = []
    if stem == 'fig5_medians':
        for ra, rb in zip(median_rows(fa), median_rows(fb)):
            f = lambda r: f"{r[1]:.4f} ({r[2]:.3f} to {r[3]:.3f})"  # noqa
            res.append(f"{ra[0]}: " + (f"{f(ra)}, unchanged" if ra == rb
                                       else f"{f(ra)} -> {f(rb)}"))
        return res
    for i, (a, b) in enumerate(zip(fa['axes'], fb['axes'])):
        nm = f"panel {i + 1} ({panel_name(stem, fa, i)})"
        if len(a['lines']) != len(b['lines']):
            res.append(f"{nm}: {len(a['lines'])} drawn lines before, "
                       f"{len(b['lines'])} after")
        for la, lb in zip(a['lines'], b['lines']):
            lab = la['label'] if not la['label'].startswith('_') else \
                f"line in {la['color']}"
            for key in ('x', 'y'):
                if la[key] == lb[key]:
                    continue
                ya, yb = _unhex(la[key]), _unhex(lb[key])
                if len(ya) != len(yb):
                    res.append(f"{nm}, {lab}: {len(ya)} points before, "
                               f"{len(yb)} after")
                elif len(ya) <= 13:
                    nd = 0 if all(float(v).is_integer() for v in ya + yb)                         else 3
                    res.append(f"{nm}, {lab}, {key} values: {fmt(ya, nd)} "
                               f"-> {fmt(yb, nd)}")
                else:
                    dd = [v - u for u, v in zip(ya, yb)]
                    k = int(np.argmax(np.abs(dd)))
                    res.append(
                        f"{nm}, {lab}: {sum(x != 0 for x in dd)} of "
                        f"{len(dd)} points change, the largest by "
                        f"{dd[k]:+.4g} (from {ya[k]:.4g} to {yb[k]:.4g})")
        ra = [p for p in a['patches'] if p['kind'] == 'Rectangle']
        rb = [p for p in b['patches'] if p['kind'] == 'Rectangle']
        if len(ra) == len(rb):
            ch = []
            for p, q in zip(ra, rb):
                if p['geo'] != q['geo']:
                    g, h = _unhex(p['geo']), _unhex(q['geo'])
                    ch.append(f"{g[0]:.2f}-{g[0] + g[2]:.2f}: "
                              f"{g[3]:.0f} -> {h[3]:.0f}")
            if ch:
                res.append(f"{nm}, bars that change ({len(ch)} of "
                           f"{len(ra)}; range of the bar, pairs before -> "
                           f"after): " + "; ".join(ch))
        else:
            res.append(f"{nm}: {len(ra)} bars before, {len(rb)} after")
        ta = [t['s'] for t in a['texts']]
        tb = [t['s'] for t in b['texts']]
        gone = [s.replace('\n', ' / ') for s in ta if s not in tb]
        came = [s.replace('\n', ' / ') for s in tb if s not in ta]
        if gone or came:
            nod = lambda v: [s for s in v if not re.search('[0-9]', s)]  # noqa
            res.append(f"{nm}: {len(gone)} text(s) leave, {len(came)} "
                       f"come (those with a digit are listed above)"
                       + (f"; without a digit, before: {nod(gone)}"
                          if nod(gone) else "")
                       + (f"; without a digit, after: {nod(came)}"
                          if nod(came) else ""))
        if a['ylim'] != b['ylim'] and stem != 'fig1_vgamma':
            res.append(f"{nm}: vertical range {fmt(_unhex(a['ylim']), 2)} "
                       f"-> {fmt(_unhex(b['ylim']), 2)}")
        if a['legend'] != b['legend']:
            res.append(f"{nm}: legend {a['legend']} -> {b['legend']}")
    return res


def numbers_inside(f):
    """the texts of a figure that carry a digit (labels, legends, titles)"""
    res = []
    for i, ax in enumerate(f['axes']):
        for s in ([t['s'] for t in ax['texts']] + (ax['legend'] or [])
                  + [ax['title']]):
            if re.search(r"\d", s):
                res.append(s.replace('\n', ' / '))
    return res


def wrap(s, ind='    '):
    return textwrap.fill(s, 96, initial_indent=ind,
                         subsequent_indent=ind + '  ',
                         break_long_words=False, break_on_hyphens=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pass', dest='kind', choices=('ref', 'off', 'on'))
    ap.add_argument('--src')
    ap.add_argument('--dir')
    ap.add_argument('--gpu', nargs='?', const='1', default='0')
    ap.add_argument('--ref', help='the figure script as it was before stage '
                    '4QE (a file); needed once, a copy is kept')
    a = ap.parse_args()
    gpu = a.gpu == '1'
    if a.kind:
        sys.exit(one_pass(a.kind, a.src, a.dir, gpu))

    os.chdir(ROOT)
    t0 = time.time()
    os.makedirs(OUTDIR, exist_ok=True)
    refdir, offdir = f'{OUTDIR}/reference', f'{OUTDIR}/switch_off'
    refcopy = f'{refdir}/paper1_figures_before_4qe.py'
    stamp = time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())
    out(f"STAGE 4QE, step E4: the figures of Paper 1 on corrected pair "
        f"velocities. Run {stamp}; GPU {'used' if gpu else 'not used'}.")
    if OUTDIR != 'data/stage4qe_figs':
        # another output folder (S4QE_STRATA or S4QE_FIGS): the reference
        # record of data/stage4qe_figs is copied if this folder has none
        if not a.ref and not os.path.isdir(refdir) \
                and os.path.isdir('data/stage4qe_figs/reference'):
            shutil.copytree('data/stage4qe_figs/reference', refdir)
            out(f"reference record copied from data/stage4qe_figs/reference "
                f"to {refdir}")
        out(f"output folder {OUTDIR}; strata tables of the corrected "
            f"Figures 2a and 3a: tag {STRATA}; reads: {F_RD}")
    checks = []

    def check(name, good, numbers):
        checks.append((name, bool(good), numbers))
        out(f"{'PASS' if good else 'FAIL'}  {name}: {numbers}")
        return bool(good)

    # ---- 0. the reference: the figure script before this stage ------------
    m = re.search(r"paper1_figures\.py ([0-9a-f]{16})", rtext(F_RD0))
    in_reads = (f"{F_RD0} names {m.group(1)} for calcs/paper1_figures.py"
                if m else f"{F_RD0} names no hash")
    refrec = f'{refdir}/artists.json'
    REF = json.load(io.open(refrec, encoding='utf-8')) \
        if os.path.exists(refrec) else None
    src_ref = a.ref or (refcopy if os.path.exists(refcopy) else None)
    need = (REF is None or a.ref or REF.get('format') != FORMAT
            or (gpu and not REF.get('gpu')))
    with tempfile.TemporaryDirectory(prefix='stage4qe_figs_') as tmp:
        if need:
            if src_ref is None:
                sys.exit("no reference record and no --ref: give the figure "
                         "script as it was before stage 4QE")
            sha = hashlib.sha256(io.open(src_ref, encoding='utf-8').read()
                                 .encode('utf-8')).hexdigest()
            if not check("the reference script is the figure script of "
                         "draft 0.21, as it was before this stage changed "
                         "the file", sha == REF_SHA,
                         f"sha256 {sha[:16]}, expected {REF_SHA[:16]}; "
                         f"{in_reads}"):
                sys.exit(1)
            os.makedirs(refdir, exist_ok=True)
            if os.path.abspath(src_ref) != os.path.abspath(refcopy):
                shutil.copyfile(src_ref, refcopy)
            d = os.path.join(tmp, 'ref')
            os.mkdir(d)
            rc, REF, dt = child('ref', refcopy, d, gpu)
            out(f"reference run: {REF['status'] if REF else 'no record'} "
                f"({dt:.0f} s)")
            if REF is None:
                sys.exit("the reference run left no record")
            REF['sha'] = sha
            json.dump(REF, io.open(refrec, 'w', encoding='utf-8',
                                   newline='\n'))
            shutil.copyfile(os.path.join(d, 'paper1_figs.txt'),
                            f'{refdir}/paper1_figs.txt')
        else:
            if not check("the reference record on disk was made from the "
                         "figure script of draft 0.21, as it was before "
                         "this stage changed the file",
                         REF.get('sha') == REF_SHA,
                         f"{refrec}: sha256 {str(REF.get('sha'))[:16]}, "
                         f"expected {REF_SHA[:16]}; made "
                         f"{'with' if REF.get('gpu') else 'without'} the "
                         f"GPU; {in_reads}"):
                sys.exit(1)

        # ---- 1. switch off --------------------------------------------------
        d = os.path.join(tmp, 'off')
        os.mkdir(d)
        rc, OFFR, dt = child('off', FIGSCRIPT, d, gpu)
        out(f"switch-off run: exit code {rc} ({dt:.0f} s)")
        if rc != 0 or OFFR is None:
            sys.exit("the switch-off run did not finish: no corrected "
                     "figure is drawn")
        os.makedirs(offdir, exist_ok=True)
        for fn in ('artists.json', 'paper1_figs.txt'):
            shutil.copyfile(os.path.join(d, fn), f'{offdir}/{fn}')
        R, O = REF['figures'], OFFR['figures']
        sw = {}
        for stem, fig, _ in FIGS:
            if stem in R and stem in O:
                df = first_diff(R[stem], O[stem])
                sw[stem] = check(
                    f"{fig} ({stem}), switch off: everything plotted "
                    "against the reference", not df,
                    f"{count_values(R[stem])} plotted values, texts, ticks "
                    f"and limits equal" if not df else f"differs at {df}; "
                    f"largest relative difference between plotted lines "
                    f"{line_gap(R[stem], O[stem]):.2e}")
            elif stem == 'fig1_vgamma' and stem + SUFFIX in O \
                    and 'fig1_data' in REF['extra']:
                ax = O[stem + SUFFIX]['axes']
                mine = [dict(v=ax[bi]['lines'][0]['y'],
                             g=ax[4 + bi]['lines'][0]['y']) for bi in range(4)]
                good = mine == REF['extra']['fig1_data']
                sw[stem] = check(
                    f"{fig} ({stem}), switch off: the data histograms "
                    "against the reference (the model curves are not "
                    "computed without the GPU and are NOT compared)", good,
                    f"{sum(len(x['v']) + len(x['g']) for x in mine)} "
                    f"histogram values in 8 panels "
                    f"{'equal' if good else 'NOT equal'}")
            else:
                sw[stem] = check(f"{fig} ({stem}), switch off", False,
                                 "not in both records")
        prov = [l for l in rtext(f'{offdir}/paper1_figs.txt').split('\n')
                if l and not l.startswith('4QE ')]
        stored = [l for l in rtext(F_PROV).split('\n') if l]
        nst = len(stored) if gpu else next(
            i for i, l in enumerate(stored) if l.startswith('fig1:'))
        check(f"console text of the switch-off run against {F_PROV} (the "
              f"record of the committed figures, {'all' if gpu else 'the'} "
              f"{nst} lines{'' if gpu else ' before the model curves'})",
              prov == stored[:nst], f"{sum(x == y for x, y in zip(prov, stored))}"
              f" of {nst} lines equal")
        px = {}
        for stem, fig, _ in FIGS:
            p, q = os.path.join(d, stem + '.png'), f'{COMMITTED}/{stem}.png'
            qf, src_q = q, ''
            if REFGIT and os.path.exists(p):
                # the image of the last commit, by a read-only git call
                g = subprocess.run(['git', 'show', f'HEAD:{q}'], cwd=ROOT,
                                   capture_output=True)
                if g.returncode == 0:
                    qf, src_q = os.path.join(d, f'head_{stem}.png'), ' of HEAD'
                    with open(qf, 'wb') as f:
                        f.write(g.stdout)
                else:
                    qf = ''
                    check(f"{fig} ({stem}.png), switch off: the image of "
                          f"the last commit", False, f"git show HEAD:{q} "
                          f"returned {g.returncode}")
            if os.path.exists(p) and os.path.exists(qf):
                good, txt = same_pixels(p, qf)
                px[stem] = (good, txt)
                check(f"{fig} ({stem}.png), switch off: the image against "
                      f"the committed {q}{src_q}", good, txt)
            else:
                px[stem] = (None, "no complete switch-off image in this run")
        if not all(g for _, g, _ in checks):
            out("a switch-off check failed: no corrected figure is drawn")
            io.open(f'{OUTDIR}/README.txt', 'w', encoding='utf-8',
                    newline='\n').write("\n".join(LOG) + "\n")
            sys.exit(1)

    # ---- 2. corrected --------------------------------------------------------
    for fn in os.listdir(OUTDIR):          # figures of an earlier run
        if re.fullmatch(r"fig\d_\w+\.(png|pdf)", fn):
            os.remove(os.path.join(OUTDIR, fn))
    rc, ONR, dt = child('on', FIGSCRIPT, OUTDIR, gpu)
    out(f"corrected run: exit code {rc} ({dt:.0f} s)")
    stp = f'{OUTDIR}/status.json'
    ST = json.load(io.open(stp, encoding='utf-8')) if os.path.exists(stp) \
        else dict(ok=False, checks=[], wait=[], notes=[])
    for nm, numbers, good in ST['checks']:
        check("corrected run, " + nm, good, numbers)
    if rc != 0 or ONR is None:
        out("the corrected run did not finish")
    N = ONR['figures'] if ONR else {}

    # ---- 3. the README -------------------------------------------------------
    nfail = sum(not g for _, g, _ in checks)
    L = []
    w = L.append
    w("STAGE 4QE, step E4: the six figures of Paper 1 on corrected pair "
      "velocities")
    w(f"written by calcs/stage4qe_figures.py, {stamp}; GPU "
      f"{'used' if gpu else 'not used'}; checks: {len(checks)}, failed: "
      f"{nfail}")
    w("")
    for s in (
        "The correction: the turn of the east/north axes between the two "
        "stars of a pair is removed from the pair velocities (switch "
        "T3_ROT=1 of calcs/dr4_t3_loader.py). The design of the figures is "
        "not changed; only what they plot.",
        "File names are those of the paper (Figures 4, 5, 6 of the text are "
        "the files fig6_phantom, fig4_census, fig5_medians). A file whose "
        f"name ends in {SUFFIX} is NOT a figure for the paper yet: an "
        "element in it is not drawn, or is drawn from a stored text whose "
        "cell has not been read on the corrected fits. A file without the "
        "suffix is complete.",
        "'Switch off' = calcs/paper1_figures.py with T3_ROT unset; "
        "'reference' = the figure script as it was before this stage "
        f"(sha256 {REF_SHA[:16]}, the hash that {F_RD0} of 2026-12-14 "
        "13:51 UTC names for it), run "
        "unchanged with its outputs sent to a scratch directory. Compared "
        "is everything a figure plots (lines, bars, spans, texts, error "
        "bars, ticks, limits), value for value, read from the figure "
        "object; then the PNG of the switch-off run against the committed "
        "one, pixel by pixel.",
        "Queue steps are those of calcs/stage4qe_queue.sh: A31 and A101 "
        "(older-rule fits of the full sample), M1 (the narrow-bin meter).",
    ):
        w(textwrap.fill(s, 98))
        w("")
    waits, shown = {}, set()
    for fg, el, why in ST['wait']:
        waits.setdefault(fg, []).append((el, why))
    w("IN SHORT (one line per figure; the sections below give the detail)")
    for stem, fig, _ in FIGS:
        state = ("complete" if stem in N else "in part, file "
                 + stem + SUFFIX if stem + SUFFIX in N else "not drawn")
        el = "; ".join(e for e, _ in waits.get(stem, []))
        mine = [g for nm, g, _ in checks if f"({stem}" in nm]
        w(wrap(f"{fig} ({stem}): {state}"
               + (f"; waiting: {el}" if el else "")
               + f"; switch-off checks: {sum(mine)} of {len(mine)} pass"
               + ("" if stem in O else " (data histograms only; the model "
                  "curves need the GPU)"), '  '))
    w("")
    for stem, fig, what in FIGS:
        w("-"*98)
        full, part = stem in N, stem + SUFFIX in N
        name = stem if full else stem + SUFFIX if part else None
        w(f"{fig}  (file {stem}): {what}")
        if full:
            w(f"  STATE: drawn, complete: {stem}.png, {stem}.pdf")
        elif part:
            w(f"  STATE: drawn in part: {name}.png, {name}.pdf")
        else:
            w("  STATE: not drawn")
        for el, why in waits.get(stem, []):
            w(wrap(f"waiting, {el}: {why}"))
        w("  SWITCH-OFF CHECK (and the checks of the routes behind the "
          "corrected values):")
        for nm, good, numbers in checks:
            if f"({stem}" in nm or any(k in nm for k in KEYS[stem]):
                shown.add(nm)
                w(wrap(f"{'PASS' if good else 'FAIL'}  {nm}: {numbers}"))
        if px.get(stem, (None,))[0] is None:
            w(wrap("image against the committed PNG: not compared (" +
                   px[stem][1] + ")"))
        ref_f = O.get(stem) or O.get(stem + SUFFIX)
        if name is None or ref_f is None:
            w("  REMARKS:")
            for s in REMARKS[stem]:
                w(wrap(s))
            w("")
            continue
        w("  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before "
          "= switch off, after = corrected):")
        na, nb = numbers_inside(ref_f), numbers_inside(N[name])
        keep = []
        for s in na:
            if s in nb and s not in keep:
                keep.append(s)
        if keep:
            w(wrap("unchanged: " + "; ".join(keep), '    '))
        for s in na:
            if s not in nb:
                w(wrap("before: " + s, '    '))
        for s in nb:
            if s not in na:
                w(wrap("after:  " + s, '    '))
        if not na and not nb:
            w("    none")
        w("  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):")
        ch = describe_change(stem, ref_f, N[name])
        for s in ch:
            w(wrap(s))
        if not ch:
            w("    nothing")
        w("  REMARKS:")
        for s in REMARKS[stem]:
            w(wrap(s))
        w("")
    w("-"*98)
    w("NOTES OF THE CORRECTED RUN")
    for s in ST['notes']:
        w(wrap(s, '  '))
    if not ST['notes']:
        w("  none")
    w("")
    w("CHECKS THAT BELONG TO NO SINGLE FIGURE (the others are listed under "
      "their figures)")
    for nm, good, numbers in checks:
        if nm not in shown:
            w(wrap(f"{'PASS' if good else 'FAIL'}  {nm}: {numbers}", '  '))
    w("")
    w("FILES")
    for s in (
        "fig*.png, fig*.pdf: the figures of the corrected run.",
        "paper1_figs.txt: the console text of the corrected run (lines that "
        "start with 4QE are those of this stage).",
        "status.json, artists.json: the checks and waits of the corrected "
        "run; everything its figures plot, as exact values.",
        "switch_off/: the same two records of the switch-off run.",
        "reference/: the record of the reference run, its console text, and "
        "the figure script as it was before this stage (a copy, kept so "
        "that the reference can be run again with the GPU).",
    ):
        w(wrap(s, '  '))
    w("")
    w(f"To finish after the queue: "
      + (f"S4QE_STRATA={STRATA} " if ALT else "")
      + f"py -X utf8 calcs/stage4qe_figures.py "
      f"--gpu   (run time of this run: {time.time() - t0:.0f} s)")
    io.open(f'{OUTDIR}/README.txt', 'w', encoding='utf-8',
            newline='\n').write("\n".join(L) + "\n")
    out(f"checks: {len(checks)}, failed: {nfail}; written: "
        f"{OUTDIR}/README.txt ({time.time() - t0:.0f} s)")
    sys.exit(0 if nfail == 0 and rc == 0 else 1)


if __name__ == '__main__':
    main()
