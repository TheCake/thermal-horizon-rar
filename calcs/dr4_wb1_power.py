# -*- coding: utf-8 -*-
"""
WB1, the power mark (draft registration the draft registration of the test, not yet public,
Sections 5 and 6, as far as the forecast tables allow; plan of the tables
calcs/dr4_wb1_forecast_spec.md, commit f54dc34). Forecast on mock skies: no
data read; no DR4 file; no GPU; moves no credence.

WHAT IS COMPUTED
Statistic, per sky and per half that reads it: T = ln Z(1) - ln Z(0) on the
clean strata (Q1-Q3), Z the likelihood summed over every nuisance node with a
flat prior: per stratum the noise factor FPM and the stratum's SQ node; shared
the far-star fraction FF, the companion motion scale KW, the second width WS,
the eccentricity weight (one table per weight, flat over the weights present),
and the companion sector: the CLOSE bin (0.2-2 kAU, the first separation bin)
at fraction f_c, the WIDE bins (2-6, 6-20, 20-50 kAU) at f_w = f_c + delta,
delta in {-M_DELTA, 0, +M_DELTA}; f_c flat over the nodes of the grid inside
[FC_LO, FC_HI], delta flat over the deltas whose f_w is a node of the grid.
Also T_q per clean quartile (each read alone, every nuisance marginalized
within it), T_4 on the four quartiles together, T_close (the close bin alone)
and T_wide (the wide bins alone), as description.
Halves A = {31, 202, 404}, B = {101, 303, 505}: populations combined by
averaging the model probability per cell (bins skipped in any population are
skipped); skies drawn from one half (A->B, B->A) and read with the other;
the reads with the drawing half (own) printed beside as description.
Truths: H_N (amplitude node 0) and H_CT (amplitude node 1) at the centre
(f_c 0.20, delta 0, weight 0.15) and at the corners (f_c at the lowest and
highest grid node inside [FC_LO, FC_HI], delta -M and +M, weight at the lowest
and highest weight present) that exist on the grid; the list is printed.
The other nuisances of a truth, two settings: "as EDR3" = the node the EDR3
clean strata prefer for the six-population read of the corrected EDR3 tables
(stage 4QL's rule HS.best_node_at with the measured companion prior, at the
amplitude of the hypothesis; Q4's own FPM and SQ given the shared nodes);
"pessimistic" = the same with FPM one node higher in every stratum and WS one
node higher (a node already at the top stays, printed).
L1, the power mark, per direction, boost table and setting: t* the midpoint of
the medians of T under the central truths; o = share of H_N skies with
T >= t* + share of H_CT skies with T < t*, at the worst pair (H_N truth,
H_CT truth) over the centre and the corners; RESOLVING if o <= O_MARK
everywhere and the central H_CT median is above the central H_N median
everywhere; else NOT RESOLVING.
Reach: share of H_CT central skies returning DETECTION (the word LIKE THE LAW
against the reference skies, T >= 25, T_q > 0 in each clean quartile and
T_4 > 0) and share of H_N central skies returning LIMIT (LIKE NEWTON and
-T >= 10); mark REACH_MARK each. The word of a mock sky: p_N = largest over
the H_N truths of the share of their skies with T >= the sky's T, p_L =
largest over the H_CT truths of the share with T <= it (the sky itself left
out of its own set); LIKE NEWTON if p_N >= 0.05 and p_L <= 0.01, LIKE THE LAW
if p_L >= 0.05 and p_N <= 0.01, LIKE NEITHER if both <= 0.01, UNDECIDED
otherwise; per direction (APPROXIMATION: the draft asks the word in every
direction for the same sky; a mock sky is drawn from one half and read only
with the other).

MODES
  py -X utf8 calcs/dr4_wb1_power.py
      the forecast tables (tags wb1f<H>w<W>p<P>, 9I only, amplitude nodes 0
      and 1), the boost tables h674 and h730 as separate reads; the nodes "as
      EDR3" from the corrected EDR3 tables of stages 4QK / 4QL; pair counts
      per stratum and bin from the forecast tables' stand-in data side;
      writes data/dr4_wb1_power.txt (never overwritten). A run is read only if
      data/dr4_wb1.log has its line "id done: <id> tag <tag>". NOT TO BE RUN
      before a dated addition fixes the power mark.
  py -X utf8 calcs/dr4_wb1_power.py v4
      the same on the wider candidate list (tags wb1g<H>w<W>p<P>; plan: the
      last addition of calcs/dr4_wb1_forecast_spec.md, commit c1464ec); pair
      counts from the tables' own stored counts; writes
      data/dr4_wb1_power_v4.txt (never overwritten).
  py -X utf8 calcs/dr4_wb1_power.py v4 testf <output outside the repository>
      TEST of the v4 switch: its path pointed at the wb1f* tables, with the
      NSKY and seed of data/dr4_wb1_power.txt; the queue log is not opened
      (the gate lines of the first read stand); every line of the first read
      but header, timing, pilot and gate lines must be reproduced.
  py -X utf8 calcs/dr4_wb1_power.py rereadbase <data/dr4_wb1_power_tier10.txt
      or an output outside the repository>
      the first list again with the seed and NSKY of data/dr4_wb1_power.txt,
      adding the description of the tier 10 (below); the same identity.
  Every mode prints in the reach block, as description, under no line of the
  signed rules: the share of central law skies with LIKE THE LAW and T >= 10,
  the share of central Newtonian skies with LIKE NEWTON and -T >= 10, the 5th
  percentile of T under the law and the 95th under Newton.
  py -X utf8 calcs/dr4_wb1_power.py standin <output outside the repository>
      TEST OF THE MACHINERY: the corrected EDR3 tables (stages 4QK, 4QL; BE,
      weight 0.15; amplitude nodes 0 and 1.0 of the stored tables) in the
      place of one boost table, on the EDR3 pair counts (part S, six
      populations); the weight axis on the stage 4QM runs where they exist
      (part W: halves {31} | {101}, weights 0.10, 0.15, 0.20). Identities:
      the real EDR3 sky through this reader with the old companion sector
      (f_w = f_c over the six nodes, measured prior) against c(1) printed in
      data/stage4ql_read.txt; the best node of half A and B at amplitude 0
      against the drawing nodes printed there.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')
import datetime
import gc
import io
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
T0 = time.time()

# ------------------------------------------------------------ constants
PLAN = 'calcs/dr4_wb1_forecast_spec.md (commit f54dc34)'
DRAFT = 'the draft registration of the test, not yet public, Sections 5 and 6'
NSKY_CHOICES = (1000, 500, 300)   # the largest whose run fits BUDGET_S
BUDGET_S = 3600.0
NPILOT = 100
PILOT_MARGIN = 1.6               # the stand-in trial of 2026-12-17 ran 1.47x its pilot estimate
SEED0 = 20261218
M_DELTA = 0.10
FC_LO, FC_HI = 0.10, 0.35          # support of the f_c prior (draft: 0.10 ... 0.35)
FC_CENTRE, W_CENTRE = 0.20, 0.15
O_MARK = 0.10
REACH_MARK = 0.50
T_DET, T_LIM = 25.0, 10.0
P_HI, P_LO = 0.05, 0.01
CLEAN = (0, 1, 2)
ALLQ = (0, 1, 2, 3)
CLOSE_BINS, WIDE_BINS = (0,), (1, 2, 3)
BIN_TXT = ('0.2-2', '2-6', '6-20', '20-50')
FCN = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)
POPS6 = (31, 101, 202, 303, 404, 505)
HALF_A6, HALF_B6 = (31, 202, 404), (101, 303, 505)
ETA = 1.05
QLOG_K = os.path.join(ROOT, 'data', 'stage4qk.log')
QLOG_L = os.path.join(ROOT, 'data', 'stage4ql.log')
QLOG_M = os.path.join(ROOT, 'data', 'stage4qm.log')
QLOG_W = os.path.join(ROOT, 'data', 'dr4_wb1.log')
QLREAD = os.path.join(ROOT, 'data', 'stage4ql_read.txt')
OUT_REAL = os.path.join(ROOT, 'data', 'dr4_wb1_power.txt')
OUT_V4 = os.path.join(ROOT, 'data', 'dr4_wb1_power_v4.txt')
OUT_TIER10 = os.path.join(ROOT, 'data', 'dr4_wb1_power_tier10.txt')
FIRST_READ = OUT_REAL            # the read of the first list (reference of rereadbase / v4 testf)
T_TIER = 10.0                    # description, under no line of the signed rules
DESC_TAG = '    description, under no line of the signed rules'
HS_DEFAULT = (674, 730)
# the third noise setting, "as DR4" (calcs/dr4_wb1_forecast_spec.md, addition of
# 2026-12-17 12:55 UTC, commit 67ac846): noise factor per clean stratum, second width
ASDR4_NAME = 'as DR4'
ASDR4_FPM = (1.2, 1.2, 3.0)
ASDR4_WS = 0.045
NOISE_CHECK = os.path.join(ROOT, 'data', 'dr4_wb1_noise_check.txt')
OUT_ASDR4 = os.path.join(ROOT, 'data', 'dr4_wb1_power_asdr4.txt')
OUT_V4_ASDR4 = os.path.join(ROOT, 'data', 'dr4_wb1_power_v4_asdr4.txt')
SUM_TAG = 'SUMMARY F1 F2'

LINES = []
CHECKS = []
FPM_SEEN = []        # (tag, FPM grid) of every run loaded
ASDR4_IDX = {}       # 'fpm': per clean stratum the node index, 'ws': the WS index


def out(s=''):
    print(s, flush=True)
    LINES.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def _outside(p):
    return not os.path.abspath(p).lower().startswith(ROOT.lower() + os.sep)


args = sys.argv[1:]
LIST = 'f'           # f = the first candidate list (wb1f*), g = the wider list (wb1g*)
FIXED_NSKY = False   # True: NSKY and SEED0 of the first read, no pilot, no queue log
ASDR4 = False        # True: the third noise setting "as DR4" is computed beside the two
if args == ['asdr4']:
    MODE, LIST, FIXED_NSKY, ASDR4 = 'asdr4', 'f', True, True
    OUTP = OUT_ASDR4
elif args == ['v4', 'asdr4']:
    MODE, LIST, FIXED_NSKY, ASDR4 = 'v4 asdr4', 'g', True, True
    OUTP = OUT_V4_ASDR4
    FIRST_READ = OUT_V4
    if not os.path.exists(FIRST_READ):
        sys.exit('dr4_wb1_power: v4 asdr4 needs data/dr4_wb1_power_v4.txt (the first read of '
                 'the wider list); nothing written')
elif len(args) == 4 and args[:2] == ['standin', 'asdr4']:
    # TEST of the third setting on the stand-in tables: NSKY and SEED0 of a stand-in
    # output of the two old settings (args[3]), whose lines it must reproduce
    MODE, FIXED_NSKY, ASDR4 = 'standin asdr4', True, True
    OUTP = os.path.abspath(args[2])
    FIRST_READ = os.path.abspath(args[3])
    if not _outside(OUTP):
        sys.exit('dr4_wb1_power: standin asdr4 writes outside the repository only')
    if not os.path.exists(FIRST_READ):
        sys.exit('dr4_wb1_power: standin asdr4 needs an existing stand-in output as reference')
elif not args:
    MODE = 'forecast'
    OUTP = OUT_REAL
elif args == ['v4']:
    MODE, LIST = 'v4', 'g'
    OUTP = OUT_V4
elif len(args) == 3 and args[:2] == ['v4', 'testf']:
    # TEST of the v4 switch: the v4 path pointed at the wb1f* tables
    MODE, LIST, FIXED_NSKY = 'v4 testf', 'f', True
    OUTP = os.path.abspath(args[2])
    if not _outside(OUTP):
        sys.exit('dr4_wb1_power: v4 testf writes outside the repository only')
elif len(args) == 2 and args[0] == 'rereadbase':
    MODE, LIST, FIXED_NSKY = 'rereadbase', 'f', True
    OUTP = os.path.abspath(args[1])
    if _outside(OUTP) is False and OUTP.lower() != os.path.abspath(OUT_TIER10).lower():
        sys.exit('dr4_wb1_power: rereadbase writes data/dr4_wb1_power_tier10.txt or '
                 'outside the repository only')
elif len(args) == 2 and args[0] == 'standin':
    MODE = 'standin'
    OUTP = os.path.abspath(args[1])
    if not _outside(OUTP):
        sys.exit('dr4_wb1_power: the stand-in mode writes outside the repository only')
else:
    sys.exit('usage: py -X utf8 calcs/dr4_wb1_power.py  |  ... v4  |  ... v4 testf <output '
             'outside the repository>  |  ... rereadbase <data/dr4_wb1_power_tier10.txt or '
             'output outside the repository>  |  ... standin <output outside the repository>'
             '  |  ... asdr4  |  ... v4 asdr4  |  ... standin asdr4 <output outside the '
             'repository> <stand-in output of the two old settings>')
if os.path.exists(OUTP):
    sys.exit('dr4_wb1_power: the output exists and is not overwritten: ' + OUTP)
STANDIN = MODE in ('standin', 'standin asdr4')

import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402
import stage4qi_read as QI               # noqa: E402  (T3_ROT=1, chdir to the root)
import dr4_t3_read as R                  # noqa: E402

HS, G2 = QI.HS, QI.G2


# ------------------------------------------------------------ run gates
def last_line(log, *keys):
    if not os.path.exists(log):
        return None
    hit = [l for l in io.open(log, encoding='utf-8', errors='replace').read()
           .split('\n') if all(k in l for k in keys)]
    return hit[-1] if hit else None


def gate_edr3(tag, pop, w):
    """the queue-log checks of a corrected EDR3 run"""
    if w == 0.15:
        log = QLOG_K if pop in (31, 101) else QLOG_L
        need = (('W0', 'PASS'), ('I0', 'PASS'), ('D0', 'PASS'))
    else:
        log = QLOG_M
        need = (('W0', 'PASS'), ('I0', 'PASS or NO REFERENCE'))
    ok = True
    for ck, rule in need:
        l = last_line(log, f' {ck} check {tag} ')
        st = ('none' if l is None else 'PASS' if ': PASS' in l else
              'NO REFERENCE' if 'NO REFERENCE' in l else 'FAIL')
        good = st == 'PASS' or (rule.endswith('NO REFERENCE') and st == 'NO REFERENCE')
        check(f'{ck}-{tag}', good, f'{os.path.relpath(log, ROOT)}: {st} (needed {rule})')
        ok &= good
    return ok


def gate_forecast(fid, tag):
    if FIXED_NSKY:
        # rereadbase / v4 testf: the queue log is not opened; the gate of the
        # first read stands (its line done-<tag> PASS in data/dr4_wb1_power.txt)
        ref = [l for l in io.open(FIRST_READ, encoding='utf-8').read().split('\n')
               if l.startswith(f'done-{tag} ')]
        ok = len(ref) == 1 and ref[0].startswith(f'done-{tag} PASS:')
        check(f'first-done-{tag}', ok, 'the queue log is not opened; the line done-'
              f'{tag} of {ref_txt()}: {"PASS" if ok else "ABSENT OR FAIL"}')
        return ok
    l = last_line(QLOG_W, f'id done: {fid} tag {tag}')
    check(f'done-{tag}', l is not None, f'data/dr4_wb1.log line "id done: {fid} '
          f'tag {tag}": {"present" if l else "ABSENT"}')
    return l is not None


# ------------------------------------------------------------ tables
def load_run(tag, pop, w, nine_j=True):
    """one run -> dict q -> (mats (rows2, NB*NC), skip (rows2, NB)), dims,
    LNPI, D2: amplitude nodes 0 and 1.0 only"""
    f = G2.files31(tag, 'BE', 'data', seed=pop)
    need = ['t9i', 'l9i'] + (['t9j', 'l9j'] if nine_j else [])
    miss = [f[k] for k in need if not os.path.exists(os.path.join(ROOT, f[k]))]
    if miss:
        sys.exit(f'dr4_wb1_power: files of {tag} absent: {miss}; nothing written')
    with np.load(f['t9i'], allow_pickle=True) as z:
        ag_i = [float(x) for x in z['A_FINE']]
        FPM_SEEN.append((tag, tuple(float(x) for x in z['FPM'])))
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        ew = [(float(z['eta']), float(z['wr']))]
        kwn = [int(z['STD'].shape[5])]
    ag_j = []
    if nine_j:
        with np.load(f['t9j'], allow_pickle=True) as z:
            ag_j = [float(x) for x in z['A_EXT']]
            ew.append((float(z['eta']), float(z['wr'])))
            kwn.append(int(z['STDX'].shape[5]))
    ok = all(abs(e - ETA) < 1e-12 and abs(x - w) < 1e-12 for e, x in ew) and \
        all(k == 4 for k in kwn)
    check(f'wr-kw-{tag}', ok, f'stored (eta, wr) {ew}, KW axis lengths {kwn}; '
          f'needed ({ETA}, {w}) and 4')
    if not ok:
        sys.exit(f'dr4_wb1_power: {tag} fails wr/kw; nothing written')
    src = []
    for a in (0.0, 1.0):
        hit = [('l9i', i) for i, x in enumerate(ag_i) if abs(x - a) < 1e-9] + \
              [('l9j', i) for i, x in enumerate(ag_j) if abs(x - a) < 1e-9]
        assert len(hit) == 1, (tag, a, ag_i, ag_j)
        src.append(hit[0])
    arrs = {k: np.load(os.path.join(ROOT, f[k]), mmap_mode='r') for k in set(s[0] for s in src)}
    T = {}
    dims = None
    for q in ALLQ:
        m = np.stack([np.asarray(arrs[k][i, q], dtype=float) for k, i in src])
        # (2, FC, FF, FPM, KW, SQ, WS, NB, NV, NG)
        d = m.shape[:7]
        nb = m.shape[7]
        nc = m.shape[8]*m.shape[9]
        dims = dict(sh=d, nb=nb, nc=nc, nv=m.shape[8], ng=m.shape[9])
        m = np.ascontiguousarray(m.reshape(-1, nb, nc))
        bad = np.isnan(m)
        assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), 'partial NaN bin'
        sk = bad.all(axis=2)
        m[bad] = 0.0
        T[q] = (m.reshape(m.shape[0], nb*nc), sk)
    del arrs
    assert dims['sh'][1] == len(FCN), dims
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2)


def avg_runs(runs):
    """probabilities averaged per cell over populations; a bin skipped in any
    is skipped"""
    if len(runs) == 1:
        return runs[0]
    n = len(runs)
    T = {}
    for q in ALLQ:
        ms = [r['T'][q][0] for r in runs]
        sk = runs[0]['T'][q][1].copy()
        for r in runs[1:]:
            sk |= r['T'][q][1]
        mx = ms[0].copy()
        for m in ms[1:]:
            np.fmax(mx, m, out=mx)
        with np.errstate(invalid='ignore', over='ignore'):
            s = (1.0/n)*np.exp(ms[0] - mx)
            for m in ms[1:]:
                s = s + (1.0/n)*np.exp(m - mx)
            v = mx + np.log(s)
        v[np.isneginf(mx)] = -np.inf
        nc = v.shape[1]//sk.shape[1]
        v[np.repeat(sk, nc, axis=1)] = 0.0
        T[q] = (v, sk)
    for r in runs[1:]:
        assert np.array_equal(r['LNPI'], runs[0]['LNPI'])
    return dict(T=T, dims=runs[0]['dims'], LNPI=runs[0]['LNPI'], D2=runs[0]['D2'])


# ------------------------------------------------------------ reading
def per_bin(H, tab):
    """H {q: (B, NB*NC)} -> {q: (B, NB) + sh} the log-likelihood per bin"""
    dm = tab['dims']
    nb, nc, sh = dm['nb'], dm['nc'], dm['sh']
    outd = {}
    for q in H:
        M = tab['T'][q][0]
        B = H[q].shape[0]
        L = np.empty((B, nb, M.shape[0]))
        for s in range(nb):
            L[:, s] = H[q][:, s*nc:(s + 1)*nc] @ M[:, s*nc:(s + 1)*nc].T
        outd[q] = L.reshape((B, nb) + sh)
    return outd


def sector_pairs(grid):
    """the companion pairs (i_c, i_w) and their log prior: f_c flat over the
    grid nodes in [FC_LO, FC_HI], delta flat over those landing on a node"""
    fcs = [i for i, x in enumerate(grid) if FC_LO - 1e-9 <= x <= FC_HI + 1e-9]
    pairs, lp = [], []
    for i in fcs:
        js = [j for j, x in enumerate(grid) for dl in (-M_DELTA, 0.0, M_DELTA)
              if abs(x - (grid[i] + dl)) < 1e-9]
        for j in js:
            pairs.append((i, j))
            lp.append(-np.log(len(fcs)) - np.log(len(js)))
    return pairs, np.array(lp)


def marg_q(Lq, pairs, bins, mx=False):
    """Lq (B, NB, A, FC, FF, FPM, KW, SQ, WS) -> (B, A, P, FF, KW, WS):
    per pair the close bin at i_c and the wide bins at i_w (restricted to
    `bins`), then summed (or maximized) over FPM and SQ"""
    cb = [s for s in CLOSE_BINS if s in bins]
    wb = [s for s in WIDE_BINS if s in bins]
    res = []
    for ic, iw in pairs:
        X = 0.0
        if cb:
            X = X + Lq[:, :, :, ic][:, cb].sum(axis=1)
        if wb:
            X = X + Lq[:, :, :, iw][:, wb].sum(axis=1)
        # X (B, A, FF, FPM, KW, SQ, WS)
        res.append(X.max(axis=(3, 5)) if mx else logsumexp(X, axis=(3, 5)))
    return np.stack(res, axis=2)


def evidences(Lw, pairs, lp):
    """Lw: list over weights of per_bin dicts -> dict of (B,) arrays: T, Tq
    (B, 3), T4, Tclose, Twide"""
    cache = {}

    def mq(k, q, bins):
        if (k, q, bins) not in cache:
            cache[(k, q, bins)] = marg_q(Lw[k][q], pairs, bins)
        return cache[(k, q, bins)]

    def lnz(qs, bins):
        S = []
        for k in range(len(Lw)):
            tot = lp[None, None, :, None, None, None]
            for q in qs:
                tot = tot + mq(k, q, bins)
            S.append(tot)
        S = np.stack(S, axis=1)                  # (B, W, A, P, FF, KW, WS)
        z = logsumexp(S, axis=(1, 3, 4, 5, 6))   # (B, A)
        return z[:, 1] - z[:, 0]
    allb = tuple(range(4))
    res = dict(T=lnz(CLEAN, allb))
    res['Tq'] = np.stack([lnz((q,), allb) for q in CLEAN], axis=1)
    res['T4'] = lnz(ALLQ, allb)
    res['Tclose'] = lnz(CLEAN, CLOSE_BINS)
    res['Twide'] = lnz(CLEAN, WIDE_BINS)
    return res


def read_sky_set(H, tabs, pairs, lp, full=True, chunk=100):
    """tabs: list over weights of a half's tables"""
    B = next(iter(H.values())).shape[0]
    parts = []
    for s in range(0, B, chunk):
        sub = {q: H[q][s:s + chunk] for q in H}
        Lw = [per_bin(sub, t) for t in tabs]
        if full:
            parts.append(evidences(Lw, pairs, lp))
        else:
            S = []
            for L in Lw:
                tot = lp[None, None, :, None, None, None]
                for q in CLEAN:
                    tot = tot + marg_q(L[q], pairs, tuple(range(4)))
                S.append(tot)
            z = logsumexp(np.stack(S, axis=1), axis=(1, 3, 4, 5, 6))
            parts.append(dict(T=z[:, 1] - z[:, 0]))
        del Lw
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def best_node(Lreal, LNPI, ai):
    """HS.best_node_at on per-bin tables (all bins summed): shared (FC, FF,
    KW, WS) at the joint maximum of the clean strata, each stratum maximized
    over its own (FPM, SQ); every stratum's (FPM, SQ) at its maximum given
    the shared nodes"""
    Lt = {q: Lreal[q][0].sum(axis=0)[ai] for q in ALLQ}   # (FC, FF, FPM, KW, SQ, WS)
    M = LNPI[:, None, None, None].copy()
    for q in CLEAN:
        M = M + Lt[q].max(axis=(2, 4))
    fc, ff, kw, ws = (int(v) for v in np.unravel_index(int(np.argmax(M)), M.shape))
    node = {}
    for q in ALLQ:
        sub = Lt[q][fc, ff, :, kw, :, ws]
        pi, si = np.unravel_index(int(np.argmax(sub)), sub.shape)
        node[q] = (int(pi), int(si))
    return dict(ab=int(ai), fc=fc, ff=ff, kw=kw, ws=ws, node=node)


def draw_truth(tab, tr, cq, seed, nsky):
    """tr: dict(a, ic, iw, ff, kw, ws, node{q:(fpm, sq)}) -> H {q: (nsky,
    NB*NC)}, pairs lost, largest |sum p - 1|, counts ok"""
    dm = tab['dims']
    nb, nc, sh = dm['nb'], dm['nc'], dm['sh']
    rng = np.random.default_rng(seed)
    H, lost, dmax, ok = {}, 0, 0.0, True
    for q in ALLQ:
        fp, sq = tr['node'][q]
        rc = int(np.ravel_multi_index((tr['a'], tr['ic'], tr['ff'], fp, tr['kw'], sq,
                                       tr['ws']), sh))
        rw = int(np.ravel_multi_index((tr['a'], tr['iw'], tr['ff'], fp, tr['kw'], sq,
                                       tr['ws']), sh))
        M, SK = tab['T'][q]
        lp = M[rw].copy()
        sk = SK[rw].copy()
        for s in CLOSE_BINS:
            lp[s*nc:(s + 1)*nc] = M[rc][s*nc:(s + 1)*nc]
            sk[s] = SK[rc][s]
        ps = np.exp(lp).reshape(nb, -1).sum(axis=1)
        if (~sk).any():
            dmax = max(dmax, float(np.max(np.abs(ps[~sk] - 1.0))))
        c = np.where(sk, 0, cq[q])
        lost += int(cq[q].sum() - c.sum())
        lpx = np.where(np.repeat(sk, nc), -np.inf, lp)
        Hq = R.draw_mocks(rng, lpx, c, nsky, (nb, dm['nv'], dm['ng']))
        got = Hq.reshape(nsky, nb, -1).sum(axis=2)
        ok = ok and bool(np.all(got == c[None, :]))
        H[q] = Hq
    return H, lost, dmax, ok


# ------------------------------------------------------------ words
def share_ge(ref, x):
    r = np.sort(ref)
    return 1.0 - np.searchsorted(r, x, side='left')/len(r)


def share_le(ref, x):
    r = np.sort(ref)
    return np.searchsorted(r, x, side='right')/len(r)


def words(Tm, Nsets, CTsets, self_in=None):
    """Tm (K,) mock T; Nsets / CTsets lists of arrays; self_in = ('N'|'CT',
    index of the set that holds the mocks themselves, in the same order) ->
    p_N, p_L, word arrays"""
    pN = np.zeros_like(Tm)
    pL = np.zeros_like(Tm)
    for k, ref in enumerate(Nsets):
        s = share_ge(ref, Tm)
        if self_in == ('N', k):
            n = len(ref)
            s = (s*n - 1.0)/(n - 1)
        pN = np.maximum(pN, s)
    for k, ref in enumerate(CTsets):
        s = share_le(ref, Tm)
        if self_in == ('CT', k):
            n = len(ref)
            s = (s*n - 1.0)/(n - 1)
        pL = np.maximum(pL, s)
    w = np.full(Tm.shape, 'UNDECIDED', dtype=object)
    w[(pN >= P_HI) & (pL <= P_LO)] = 'LIKE NEWTON'
    w[(pL >= P_HI) & (pN <= P_LO)] = 'LIKE THE LAW'
    w[(pN <= P_LO) & (pL <= P_LO)] = 'LIKE NEITHER'
    return pN, pL, w


def pct(x):
    x = np.asarray(x, float)
    return (f'median {np.median(x):+8.2f} (5th {np.percentile(x, 5):+8.2f}, 95th '
            f'{np.percentile(x, 95):+8.2f})')


# ------------------------------------------------------------ identity with the first read
VOLATILE_START = ('PILOT ', 'NSKY ', 'TIME:', 'run time', 'checks:', 'done-', 'first-',
                  'ID-first', 'LIST:',
                  # the closing line is written after the comparison is made
                  'Forecast on mock skies; no data read; moves no credence.')


def _third(l):
    """a line of the third setting or of its summary (absent from the plain modes)"""
    return ASDR4_NAME in l or l.startswith(('asDR4-', SUM_TAG))


def _kept(lines):
    return [l for l in lines[1:]
            if not l.startswith(VOLATILE_START) and ' s elapsed)' not in l
            and 'description, under no line of the signed rules' not in l and not _third(l)]


def _block(lines):
    i = next((k for k, l in enumerate(lines) if l.startswith('LINE L1')), None)
    if i is None:
        return []
    j = next((k for k in range(i, len(lines)) if lines[k].startswith('checks:')), len(lines))
    return [l for l in lines[i:j] if 'description, under no line of the signed rules' not in l
            and not _third(l)]


def ref_txt():
    """the reference read as printed: its path in the repository, never a path
    outside it"""
    if _outside(FIRST_READ):
        return 'the reference stand-in output named on the command line'
    return os.path.relpath(FIRST_READ, ROOT).replace(os.sep, '/')


def compare_first():
    """rereadbase / v4 testf: every line of data/dr4_wb1_power.txt but the
    header, the timing lines, the pilot, the NSKY line and the queue-log
    gate lines, reproduced exactly; the L1 and reach block on its own"""
    ref = io.open(FIRST_READ, encoding='utf-8').read().split('\n')
    if ref and ref[-1] == '':
        ref = ref[:-1]
    a, b = _block(ref), _block(LINES)
    bad = [k for k in range(max(len(a), len(b))) if k >= len(a) or k >= len(b) or a[k] != b[k]]
    check('ID-first-L1-reach', not bad and len(a) > 0,
          f'the L1 and reach block of {ref_txt()} ({len(a)} lines) against this '
          f'run ({len(b)} lines, the description lines of the tier 10 left out): '
          + ('every line identical' if not bad else f'{len(bad)} lines differ, first {bad[:5]}'))
    a, b = _kept(ref), _kept(LINES)
    bad = [k for k in range(max(len(a), len(b))) if k >= len(a) or k >= len(b) or a[k] != b[k]]
    check('ID-first-all', not bad,
          f'every line of {ref_txt()} ({len(a)} kept of {len(ref)}; left out: the '
          'header, pilot, NSKY, timing, queue-log gate and check-count lines) against this run '
          f'({len(b)} kept): ' + ('identical' if not bad else
                                  f'{len(bad)} lines differ, first {bad[:5]}: '
                                  + ' | '.join(f'{a[k] if k < len(a) else None!r} vs '
                                               f'{b[k] if k < len(b) else None!r}'
                                               for k in bad[:2])))


# ------------------------------------------------------------ parts
def edr3_tag(pop, w):
    sw = {0.10: 'p10', 0.15: 'p15', 0.20: 'p20'}[w]
    return f'c20j0bk{sw}' if pop == 31 else f'c20j0bk{pop}{sw}'


def forecast_tag(h, w, pop):
    return (f'wb1{LIST}{h}w{int(round(w*100)):02d}p{pop}',
            f'{LIST}{h}w{int(round(w*100)):02d}p{pop}')


def truths_of(weights, grid):
    """-> list of dict(name, ic, iw, w) and the notes"""
    fcs = [x for x in grid if FC_LO - 1e-9 <= x <= FC_HI + 1e-9]
    idx = {round(x, 6): i for i, x in enumerate(grid)}
    tl = [dict(name='centre', ic=idx[round(FC_CENTRE, 6)], iw=idx[round(FC_CENTRE, 6)],
               w=W_CENTRE)]
    notes = []
    wc = (min(weights), max(weights)) if len(weights) > 1 else (W_CENTRE,)
    if len(weights) == 1:
        notes.append(f'weight corners absent (only {weights[0]} present): corners at '
                     f'weight {W_CENTRE}')
    for fc in (min(fcs), max(fcs)):
        for dl in (-M_DELTA, M_DELTA):
            fw = round(fc + dl, 6)
            if fw not in idx:
                notes.append(f'corner f_c {fc:g}, delta {dl:+g}: f_w {fw:g} not a grid '
                             'node, absent')
                continue
            for w in wc:
                tl.append(dict(name=f'f_c {fc:g} f_w {fw:g} w {w:g}', ic=idx[round(fc, 6)],
                               iw=idx[fw], w=w))
    return tl, notes


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f'WB1, THE POWER MARK ({DRAFT}; plan of the tables {PLAN}). Script '
        f'calcs/dr4_wb1_power.py, mode {MODE}. Machine clock {stamp}. Forecast on mock '
        'skies; no data read; no DR4 file; no GPU; moves no credence.')
    if not STANDIN:
        out(f'LIST: tags wb1{LIST}<H>w<W>p<P> ('
            + ('the first candidate list' if LIST == 'f' else 'the wider candidate list, v4; '
               'plan: the last addition of calcs/dr4_wb1_forecast_spec.md, commit c1464ec')
            + ('; TEST of the v4 switch on the tables of the first list' if MODE == 'v4 testf'
               else '')
            + ('; rerun of the first read with its seed and NSKY, adding the description of '
               'the tier 10' if MODE == 'rereadbase' else '') + ')')
    if STANDIN:
        out('STAND-IN: TEST OF THE MACHINERY ONLY. The corrected EDR3 tables (stages 4QK '
            '/ 4QL, BE = the occupation law with the stored table, weight 0.15; stage '
            '4QM for weights 0.10 and 0.20, populations 31 and 101 only) in the place of '
            'ONE boost table, on the EDR3 pair counts. Amplitude node 1 = the stored '
            'table at 1.0, not the prediction. Counts for nothing.')
    out('APPROXIMATIONS OF THE FORECAST AGAINST THE DRAFT (each a departure):')
    for t in (
            'companion grid: the fit scripts\' coarse grid (0, .10, .20, .35, .50, .70), not '
            'nodes 0.05 apart; f_c prior support [0.10, 0.35] holds only 0.10, 0.20, 0.35',
            'm = 0.10 (the draft leaves m to the author); deltas landing off the grid dropped',
            'close bin read as 0.2-2 kAU and wide bins as 2-6, 6-20, 20-50 kAU (the draft '
            'names "close-bin fraction" without listing the bins)',
            'amplitude nodes 0 and 1 only: no truths at 0.8',
            'one noise correlation option (rho nested) in the tables, not three',
            'noise factor grid of the tables (1.2 ... 6.0), not 1.2 ... 23.1',
            'eccentricity weights 0.10, 0.15, 0.20 (the draft example 0.05, 0.15, 0.30)',
            'nuisances of the truths: the EDR3 best node (two settings), not pull B1 / '
            'the development set\'s best node on the forecast tables',
            'the word of a mock sky per direction (drawn from one half, read with the '
            'other), not in every direction for the same sky',
            'flat prior over f_c (the fit scripts carry a measured prior LNPI; used only '
            'in the identity check and in choosing the EDR3 nodes)',
            'quality strata of the forecast tables: quartiles of EDR3 RUWE, not DR4 ruwe',
            'reach includes T_q > 0 and T_4 > 0 per sky; the 95% bootstrap condition '
            'of 9A.4 is not forecast'):
        out('  - ' + t)
    out(f'Constants: M_DELTA {M_DELTA}; f_c support [{FC_LO}, {FC_HI}]; centre f_c '
        f'{FC_CENTRE}, weight {W_CENTRE}; O_MARK {O_MARK}; REACH_MARK {REACH_MARK}; '
        f'T >= {T_DET} (DETECTION), -T >= {T_LIM} (LIMIT); P_HI {P_HI}, P_LO {P_LO}; '
        f'SEED0 {SEED0}; NSKY from {NSKY_CHOICES} by a pilot of {NPILOT} skies per part, '
        f'budget {BUDGET_S:.0f} s.')
    out('')

    # ---------------------------------------- the EDR3 data (nodes, counts)
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    _, H0q = R.boot_hists(pp, 1, list(ALLQ), identity=True)
    Hreal = {q: np.asarray(H0q[q][0], float)[None, :] for q in ALLQ}
    nsb = pp['shape'][0]
    cq_edr3 = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1).astype(np.int64) for q in ALLQ}

    # EDR3 corrected tables, six populations, weight 0.15 (nodes "as EDR3")
    out('EDR3 CORRECTED TABLES (BE, weight 0.15; stages 4QK and 4QL)')
    singles = {}
    for p in POPS6:
        tag = edr3_tag(p, 0.15)
        if not gate_edr3(tag, p, 0.15):
            sys.exit(f'dr4_wb1_power: {tag} fails its queue-log checks; nothing written')
        singles[p] = load_run(tag, p, 0.15)
    dims = singles[31]['dims']
    LNPI = singles[31]['LNPI']
    E = {'A': avg_runs([singles[p] for p in HALF_A6]),
         'B': avg_runs([singles[p] for p in HALF_B6]),
         'all': avg_runs([singles[p] for p in POPS6])}
    out(f"  table dims (A, FC, FF, FPM, KW, SQ, WS) {dims['sh']}; separation bins "
        f"{dims['nb']} x cells {dims['nc']}; skipped (row, bin) entries in the six-"
        f"population combination: {sum(int(E['all']['T'][q][1].sum()) for q in ALLQ)}")
    # identity: the old sector through this reader against stage4ql_read.txt
    diag = [(i, i) for i in range(len(FCN))]
    txt = io.open(QLREAD, encoding='utf-8').read().split('\n')
    i0 = next(i for i, l in enumerate(txt) if l == 'THE REAL SKY [BE] (description)')
    Lreal = {}
    for nm, lab in (('A', 'half A'), ('B', 'half B'), ('all', 'all')):
        Lreal[nm] = per_bin(Hreal, E[nm])
        S = LNPI[None, None, :, None, None, None]
        for q in CLEAN:
            S = S + marg_q(Lreal[nm][q], diag, tuple(range(4)))
        z = logsumexp(S, axis=(2, 3, 4, 5))[0]
        c1 = float(z[1] - z[0])
        j = next(k for k in range(i0, len(txt)) if txt[k].startswith(f'    {lab} combined:'))
        ref = re.search(r' 1: ([+-][\d.]+)', txt[j + 2]).group(1)
        check(f'ID-c1-{nm}', f'{c1:+.5f}' == ref,
              f'the real EDR3 sky, {lab} of the corrected BE tables, old companion sector '
              f'(f_w = f_c, six nodes, measured prior) through this per-bin reader: c(1) '
              f'{c1:+.5f}; data/stage4ql_read.txt {ref}')
    agrid = np.array([0.0, 1.0])
    for d, dn, g in ((0, 'A->B', 'A'), (1, 'B->A', 'B')):
        bn = best_node(Lreal[g], LNPI, 0)
        mine = HS.node_txt(dict(bn, node={q: bn['node'][q] for q in CLEAN}), agrid)
        j = next((k for k in range(i0, len(txt)) if txt[k].startswith(f'  {dn} truth 0 (seed ')), None)
        ref = txt[j].split('drawn at ', 1)[1] if j is not None else None
        check(f'ID-node-{dn}', mine == ref, f'best node of half {g} at amplitude 0 on the '
              f'real EDR3 sky: "{mine}"; data/stage4ql_read.txt "{ref}"')
    NODES = {}
    for a in (0, 1):
        bn = best_node(Lreal['all'], LNPI, a)
        NODES[a] = bn
        out(f"  nodes 'as EDR3', amplitude {a}: FC {FCN[bn['fc']]:g} (not used: the truth "
            f"sets the sector), FF index {bn['ff']}, KW index {bn['kw']}, WS index "
            f"{bn['ws']}; " + ', '.join(f"Q{q + 1} FPM index {bn['node'][q][0]} SQ index "
                                        f"{bn['node'][q][1]}" for q in ALLQ))
    del Lreal
    nfpm, nws = dims['sh'][3], dims['sh'][6]

    def setting_nodes(a, setting):
        bn = NODES[a]
        if setting == ASDR4_NAME:
            # the noise nodes of the addition for both hypotheses; every other
            # nuisance (FF, KW, each stratum's SQ, the fourth stratum's FPM) as
            # in the Newtonian truth 'as EDR3'
            b0 = NODES[0]
            node = {q: ((ASDR4_IDX['fpm'][q] if q in CLEAN else b0['node'][q][0]),
                        b0['node'][q][1]) for q in ALLQ}
            return dict(ff=b0['ff'], kw=b0['kw'], ws=ASDR4_IDX['ws'], node=node), []
        if setting == 'as EDR3':
            return dict(ff=bn['ff'], kw=bn['kw'], ws=bn['ws'], node=dict(bn['node'])), []
        notes = []
        ws = bn['ws'] + 1
        if ws >= nws:
            ws = nws - 1
            notes.append('WS at its top node, kept')
        node = {}
        for q in ALLQ:
            fp = bn['node'][q][0] + 1
            if fp >= nfpm:
                fp = nfpm - 1
                notes.append(f'Q{q + 1} FPM at its top node, kept')
            node[q] = (fp, bn['node'][q][1])
        return dict(ff=bn['ff'], kw=bn['kw'], ws=ws, node=node), notes
    out('')

    # ---------------------------------------- the parts
    if STANDIN:
        parts = [dict(name='S (stand-in table; six populations; weight 0.15)',
                      halves={'A': {0.15: E['A']}, 'B': {0.15: E['B']}}, cq=cq_edr3,
                      half_n=True, ha=HALF_A6, hb=HALF_B6)]
        del E
        gc.collect()
        WW = (0.10, 0.15, 0.20)
        hw = {'A': {}, 'B': {}}
        for w in WW:
            for h, p in (('A', 31), ('B', 101)):
                tag = edr3_tag(p, w)
                if w != 0.15 and not gate_edr3(tag, p, w):
                    sys.exit(f'dr4_wb1_power: {tag} fails its checks; nothing written')
                hw[h][w] = singles[p] if w == 0.15 else load_run(tag, p, w)
        parts.append(dict(name='W (stand-in table; halves {31} | {101}; weights 0.10, '
                          '0.15, 0.20)', halves=hw, cq=cq_edr3, half_n=False,
                          ha=(31,), hb=(101,)))
        singles = None
    else:
        del E, singles
        gc.collect()
        parts = []
        WW = (0.10, 0.15, 0.20)
        cq_f = None
        for hh in HS_DEFAULT:
            hv = {'A': {}, 'B': {}}
            for w in WW:
                for h, mem in (('A', HALF_A6), ('B', HALF_B6)):
                    runs = []
                    for p in mem:
                        tag, fid = forecast_tag(hh, w, p)
                        if not gate_forecast(fid, tag):
                            sys.exit(f'dr4_wb1_power: {tag} not done; nothing written')
                        r = load_run(tag, p, w, nine_j=False)
                        c = {q: np.asarray(r['D2'][q]).reshape(nsb, -1).sum(axis=1)
                             .astype(np.int64) for q in ALLQ}
                        if cq_f is None:
                            cq_f = c
                        assert all(np.array_equal(c[q], cq_f[q]) for q in ALLQ), tag
                        runs.append(r)
                    hv[h][w] = avg_runs(runs)
                    del runs
                    gc.collect()
            parts.append(dict(name=f'boost table h{hh}', halves=hv, cq=None,
                              half_n=(hh == HS_DEFAULT[0]), ha=HALF_A6, hb=HALF_B6))
        for pt in parts:
            pt['cq'] = cq_f
    for pt in parts:
        out(f"PART {pt['name']}: pairs per stratum and separation bin "
            + '; '.join(f"Q{q + 1} {pt['cq'][q].tolist()}" for q in ALLQ))
    grid = list(FCN)
    pairs, lp = sector_pairs(grid)
    out('COMPANION SECTOR of the read: pairs (f_c, f_w) on the grid with their prior: '
        + ', '.join(f'({grid[i]:g}, {grid[j]:g}) {np.exp(l):.4f}' for (i, j), l in zip(pairs, lp)))
    out('')

    SETTINGS = ('as EDR3', 'pessimistic') + ((ASDR4_NAME,) if ASDR4 else ())
    DIRS = ((0, 'A->B', 'A', 'B'), (1, 'B->A', 'B', 'A'))
    if ASDR4:
        # the third setting: its rule, its nodes, and the checks of its constants
        nc_txt = io.open(NOISE_CHECK, encoding='utf-8').read()
        i = nc_txt.find('THE NOISE SETTING "AS DR4"')
        blk = nc_txt[i:].split('\n')[:8] if i >= 0 else []
        got = {}
        for l in blk:
            m = re.match(r'^  Q([123]): .*\| forecast grid: ([\d.]+)', l)
            if m:
                got[int(m.group(1)) - 1] = float(m.group(2))
        mw = next((re.match(r'^  ws = ([\d.]+)', l) for l in blk
                   if re.match(r'^  ws = ([\d.]+)', l)), None)
        okc = (sorted(got) == list(CLEAN) and all(abs(got[q] - ASDR4_FPM[q]) < 1e-12
                                                  for q in CLEAN)
               and mw is not None and abs(float(mw.group(1)) - ASDR4_WS) < 1e-12)
        check('asDR4-constants', okc,
              f'setting as DR4: the factors and the second width of data/dr4_wb1_noise_check.txt '
              f'(block THE NOISE SETTING "AS DR4", column forecast grid) '
              f'{[got.get(q) for q in CLEAN]}, ws {mw.group(1) if mw else None}; the constants '
              f'here {list(ASDR4_FPM)}, ws {ASDR4_WS}')
        grids = sorted(set(g for _, g in FPM_SEEN))
        okg = len(grids) == 1
        check('asDR4-grid', okg,
              f'setting as DR4: the noise factor grid of every table read ({len(FPM_SEEN)} '
              f'runs): ' + ('one grid ' + str(list(grids[0])) if okg else
                            f'{len(grids)} different grids'))
        idx = {}
        for q in CLEAN:
            hit = [k for k, x in enumerate(grids[0]) if abs(x - ASDR4_FPM[q]) < 1e-9] if okg else []
            if len(hit) == 1:
                idx[q] = hit[0]
        hw = [k for k, x in enumerate(G2.WS_J) if abs(x - ASDR4_WS) < 1e-12]
        okn = (okc and okg and sorted(idx) == list(CLEAN) and len(hw) == 1
               and len(G2.WS_J) == nws)
        check('asDR4-nodes', okn,
              f'setting as DR4: every factor a node of the tables (indices '
              f'{[idx.get(q) for q in CLEAN]}) and the second width a node of '
              f'{list(G2.WS_J)} (index {hw[0] if hw else None})')
        if not okn:
            sys.exit('dr4_wb1_power: setting as DR4: a constant is not a node of the tables or '
                     'does not match data/dr4_wb1_noise_check.txt; nothing written')
        ASDR4_IDX['fpm'], ASDR4_IDX['ws'] = idx, hw[0]
        out('SETTING as DR4 (calcs/dr4_wb1_forecast_spec.md, addition of 2026-12-17 12:55 UTC): '
            f'noise factor {ASDR4_FPM[0]:g}, {ASDR4_FPM[1]:g}, {ASDR4_FPM[2]:g} in the three '
            f'cleaner strata, second width {ASDR4_WS:g}, for Newton and for the law alike; the '
            "fourth stratum's factor, each stratum's SQ node, FF and KW as in the Newtonian "
            "truth 'as EDR3' (the rule of that addition; the setting is named as DR4)")

    # ---------------------------------------- pilot (time per sky)
    plan_n = 0
    per_part = []
    for ip, pt in enumerate(parts):
        ws = sorted(pt['halves']['A'])
        tl, _ = truths_of(ws, grid)
        pt['truths'] = tl
        if FIXED_NSKY:
            continue
        ncases = len(SETTINGS)*len(DIRS)*2*len(tl)
        tr = dict(a=0, ic=tl[0]['ic'], iw=tl[0]['iw'], **setting_nodes(0, 'as EDR3')[0])
        t1 = time.time()
        H, _, _, _ = draw_truth(pt['halves']['A'][W_CENTRE], tr, pt['cq'],
                                SEED0 + 9_000_000 + ip, NPILOT)
        tabsB = [pt['halves']['B'][w] for w in ws]
        tabsA = [pt['halves']['A'][w] for w in ws]
        read_sky_set(H, tabsB, pairs, lp)
        read_sky_set(H, tabsA, pairs, lp, full=False)
        per = PILOT_MARGIN*(time.time() - t1)/NPILOT
        extra = (len(SETTINGS)*len(DIRS)*2 if pt['half_n'] else 0)
        per_part.append((per, ncases + extra))
        out(f"PILOT part {pt['name']}: {1000*per:.1f} ms per sky (draw, cross and own "
            f"reads; {len(ws)} weight(s)); {ncases} cases + {extra} half-sample cases")
        del H
    elapsed = time.time() - T0
    if FIXED_NSKY:
        ref = io.open(FIRST_READ, encoding='utf-8').read()
        m = re.search(r'^NSKY (\d+) per truth', ref, re.M)
        ms = re.search(r'SEED0 (\d+);', ref)
        NSKY = int(m.group(1))
        check('first-seed', ms is not None and int(ms.group(1)) == SEED0,
              f'SEED0 of {ref_txt()} {ms.group(1) if ms else None}; here {SEED0}')
        out(f'NSKY {NSKY} per truth, direction and setting (fixed: the NSKY of '
            f'{ref_txt()}; no pilot)')
    else:
        NSKY = None
        for n in NSKY_CHOICES:
            est = elapsed + sum(per*n*c for per, c in per_part)
            if est <= BUDGET_S:
                NSKY = n
                break
        if NSKY is None:
            NSKY = NSKY_CHOICES[-1]
        est = elapsed + sum(per*NSKY*c for per, c in per_part)
        out(f'NSKY {NSKY} per truth, direction and setting (estimated whole run {est/60:.1f} '
            f'min, budget {BUDGET_S/60:.0f} min)')
    out('')

    # ---------------------------------------- skies
    RES = {}
    tsky, nsk = 0.0, 0
    for ip, pt in enumerate(parts):
        ws = sorted(pt['halves']['A'])
        tl = pt['truths']
        _, notes = truths_of(ws, grid)
        out(f"==================== PART {pt['name']}")
        out('TRUTHS: ' + '; '.join(t['name'] for t in tl) + (
            ' (' + '; '.join(notes) + ')' if notes else ''))
        for ist, st in enumerate(SETTINGS):
            for a in (0, 1):
                nd, nn = setting_nodes(a, st)
                out(f"  setting {st}, amplitude {a}: FF {nd['ff']}, KW {nd['kw']}, WS "
                    f"{nd['ws']}; " + ', '.join(f"Q{q + 1} FPM {nd['node'][q][0]} SQ "
                                                f"{nd['node'][q][1]}" for q in ALLQ)
                    + (' [' + '; '.join(nn) + ']' if nn else ''))
            for d, dn, g, r in DIRS:
                tabs_r = [pt['halves'][r][w] for w in ws]
                tabs_g = [pt['halves'][g][w] for w in ws]
                for a in (0, 1):
                    nd, _ = setting_nodes(a, st)
                    for it, t in enumerate(tl):
                        for half in ((False, True) if (pt['half_n'] and it == 0) else (False,)):
                            seed = (SEED0 + 1_000_000*ip + 100_000*ist + 10_000*d + 1000*a
                                    + 10*it + (5 if half else 0))
                            cq = ({q: pt['cq'][q]//2 for q in ALLQ} if half else pt['cq'])
                            tr = dict(a=a, ic=t['ic'], iw=t['iw'], **nd)
                            t2 = time.time()
                            H, lost, dp, okc = draw_truth(pt['halves'][g][t['w']], tr, cq,
                                                          seed, NSKY)
                            key = (ip, st, d, a, it, half)
                            if not (dp <= 1e-9 and okc and lost == 0):
                                check(f'draw-{ip}-{ist}-{d}-{a}-{it}', False,
                                      f'sum p dev {dp:.2e}, counts ok {okc}, lost {lost}')
                            res = read_sky_set(H, tabs_r, pairs, lp, full=not half)
                            own = read_sky_set(H, tabs_g, pairs, lp, full=False)
                            res['Town'] = own['T']
                            RES[key] = res
                            dt = time.time() - t2
                            tsky += dt
                            nsk += NSKY
                            del H
                out(f'  setting {st}, {dn}: {len(tl)} truths x 2 hypotheses drawn and read '
                    f'({time.time() - T0:.0f} s elapsed)')
        out('')
    check('draws', not any(n.startswith('draw-') for n, _ in CHECKS),
          'every drawn cell: probabilities per stratum and bin sum to 1 (1e-9), pairs '
          'per stratum and bin as the counts, none lost')
    out(f'TIME: {nsk} skies drawn and read (cross and own) in {tsky:.0f} s; '
        f'{1000*tsky/max(nsk, 1):.1f} ms per sky; NSKY {NSKY}')
    out('')

    # ---------------------------------------- per truth
    out('DESCRIPTION: T per truth (cross reads; own read median beside); T_close and '
        'T_wide medians; shares with T_q > 0 (Q1, Q2, Q3) and T_4 > 0')
    for ip, pt in enumerate(parts):
        tl = pt['truths']
        for st in SETTINGS:
            for d, dn, _, _ in DIRS:
                for a, hn in ((0, 'H_N'), (1, 'H_CT')):
                    for it, t in enumerate(tl):
                        x = RES[(ip, st, d, a, it, False)]
                        out(f"  [{ip}] {st:<11} {dn} {hn:<4} {t['name']:<22} T {pct(x['T'])}; "
                            f"own {np.median(x['Town']):+8.2f}; T_close "
                            f"{np.median(x['Tclose']):+8.2f}, T_wide {np.median(x['Twide']):+8.2f}; "
                            f"T_q>0 " + '/'.join(f"{np.mean(x['Tq'][:, k] > 0):.3f}"
                                                 for k in range(3))
                            + f"; T_4>0 {np.mean(x['T4'] > 0):.3f}"
                            + (f"; NON-FINITE {int(np.sum(~np.isfinite(x['T'])))}"
                               if not np.all(np.isfinite(x['T'])) else ''))
    out('')

    # ---------------------------------------- L1 and reach
    TIER = []
    SUM = {}
    for ip, pt in enumerate(parts):
        tl = pt['truths']
        out(f"LINE L1 (the power mark) and REACH, part {pt['name']}")
        res_l1 = []
        for st in SETTINGS:
            for d, dn, _, _ in DIRS:
                N = [RES[(ip, st, d, 0, it, False)]['T'] for it in range(len(tl))]
                C = [RES[(ip, st, d, 1, it, False)]['T'] for it in range(len(tl))]
                m0, m1 = float(np.median(N[0])), float(np.median(C[0]))
                ts = 0.5*(m0 + m1)
                oc = float(np.mean(N[0] >= ts) + np.mean(C[0] < ts))
                worst, wpair = -1.0, None
                for i, n in enumerate(N):
                    for j, c in enumerate(C):
                        o = float(np.mean(n >= ts) + np.mean(c < ts))
                        if o > worst:
                            worst, wpair = o, (tl[i]['name'], tl[j]['name'])
                above = m1 > m0
                res_l1.append((st, above and worst <= O_MARK))
                tg = f' [{ASDR4_NAME}]' if st == ASDR4_NAME else ''
                out(f'  {st:<11} {dn}: central medians H_N {m0:+.2f}, H_CT {m1:+.2f} '
                    f'({"above" if above else "NOT ABOVE"}); t* {ts:+.2f}; o centre {oc:.4f}; '
                    f'o worst {worst:.4f} (H_N {wpair[0]} / H_CT {wpair[1]})')
                # reach
                xc = RES[(ip, st, d, 1, 0, False)]
                pN, pL, w = words(xc['T'], N, C, self_in=('CT', 0))
                law = w == 'LIKE THE LAW'
                t25 = xc['T'] >= T_DET
                tq = np.all(xc['Tq'] > 0, axis=1)
                t4 = xc['T4'] > 0
                det = law & t25 & tq & t4
                xn = RES[(ip, st, d, 0, 0, False)]
                pN2, pL2, w2 = words(xn['T'], N, C, self_in=('N', 0))
                newt = w2 == 'LIKE NEWTON'
                lim = newt & (-xn['T'] >= T_LIM)
                out(f'    reach H_CT central: LIKE THE LAW {law.mean():.3f}; and T >= {T_DET:g} '
                    f'{(law & t25).mean():.3f}; and T_q > 0 in Q1-Q3 {(law & t25 & tq).mean():.3f}; '
                    f'and T_4 > 0 = DETECTION {det.mean():.3f} -> '
                    f'{"meets" if det.mean() >= REACH_MARK else "FAILS"} {REACH_MARK}' + tg)
                out(f'    reach H_N central: LIKE NEWTON {newt.mean():.3f}; and -T >= {T_LIM:g} = '
                    f'LIMIT {lim.mean():.3f} -> {"meets" if lim.mean() >= REACH_MARK else "FAILS"} '
                    f'{REACH_MARK}; words of the H_N central skies: ' + ', '.join(
                        f'{k} {np.mean(w2 == k):.3f}' for k in ('LIKE NEWTON', 'LIKE THE LAW',
                                                               'LIKE NEITHER', 'UNDECIDED')) + tg)
                out('    words of the H_CT central skies: ' + ', '.join(
                    f'{k} {np.mean(w == k):.3f}' for k in ('LIKE NEWTON', 'LIKE THE LAW',
                                                          'LIKE NEITHER', 'UNDECIDED')) + tg)
                t10 = law & (xc['T'] >= T_TIER)
                TIER.append((pt['name'], st, dn, float(t10.mean()), float(lim.mean())))
                out(f'{DESC_TAG}: H_CT central LIKE THE LAW and T >= {T_TIER:g} '
                    f'{t10.mean():.3f}; H_N central LIKE NEWTON and -T >= {T_LIM:g} '
                    f'{lim.mean():.3f} (the limit letter, beside for symmetry); 5th percentile '
                    f'of T under the law (central) {np.percentile(xc["T"], 5):+.2f}; 95th '
                    f'percentile of T under Newton (central) {np.percentile(xn["T"], 95):+.2f}'
                    + tg)
                SUM[(ip, st, d)] = dict(above=above, worst=worst, det=float(det.mean()),
                                        lt25=float((law & t25).mean()), lim=float(lim.mean()),
                                        t10=float(t10.mean()))
        word = ('RESOLVING' if all(ok for s_, ok in res_l1 if s_ != ASDR4_NAME)
                else 'NOT RESOLVING')
        out(f"  L1 part {pt['name']}: {word} (RESOLVING if o worst <= {O_MARK} and the H_CT "
            'median above the H_N median in every direction and setting)'
            + (' [STAND-IN: counts for nothing]' if STANDIN else ''))
        if ASDR4:
            word3 = ('RESOLVING' if all(ok for s_, ok in res_l1 if s_ == ASDR4_NAME)
                     else 'NOT RESOLVING')
            out(f"  L1 part {pt['name']}, setting {ASDR4_NAME}: {word3} (the same rule, in both "
                'directions)' + (' [STAND-IN: counts for nothing]' if STANDIN else ''))
        if pt['half_n']:
            out('  HALF THE PAIRS (central truths, counts per stratum and bin halved), '
                'description:')
            for st in SETTINGS:
                for d, dn, _, _ in DIRS:
                    n = RES[(ip, st, d, 0, 0, True)]['T']
                    c = RES[(ip, st, d, 1, 0, True)]['T']
                    ts = 0.5*(np.median(n) + np.median(c))
                    out(f'    {st:<11} {dn}: medians H_N {np.median(n):+.2f}, H_CT '
                        f'{np.median(c):+.2f}; o centre {np.mean(n >= ts) + np.mean(c < ts):.4f}')
        out('')

    if TIER and not STANDIN:
        out(f'{DESC_TAG.strip()}, the range over tables and directions: ' + '; '.join(
            f'{st}: LIKE THE LAW and T >= {T_TIER:g} '
            f'{min(t[3] for t in TIER if t[1] == st):.3f} to '
            f'{max(t[3] for t in TIER if t[1] == st):.3f}, LIKE NEWTON and -T >= {T_LIM:g} '
            f'{min(t[4] for t in TIER if t[1] == st):.3f} to '
            f'{max(t[4] for t in TIER if t[1] == st):.3f}' for st in SETTINGS
            if st != ASDR4_NAME))
        if ASDR4:
            st = ASDR4_NAME
            out(f'{DESC_TAG.strip()}, the range over tables and directions, setting {st}: '
                f'LIKE THE LAW and T >= {T_TIER:g} '
                f'{min(t[3] for t in TIER if t[1] == st):.3f} to '
                f'{max(t[3] for t in TIER if t[1] == st):.3f}, LIKE NEWTON and -T >= {T_LIM:g} '
                f'{min(t[4] for t in TIER if t[1] == st):.3f} to '
                f'{max(t[4] for t in TIER if t[1] == st):.3f}')

    if ASDR4:
        # lines F1 and F2 of the addition of 09:16 UTC, per setting, over both directions
        # and every part (boost table); F2's detection share is the DETECTION column
        # (with T_q > 0 and T_4 > 0), as read in the outcome of 10:58 UTC
        out(f'{SUM_TAG}: per setting, over both directions and every part '
            f'({", ".join(pt["name"] for pt in parts)})')
        for st in SETTINGS:
            ks = [(ip, st, d) for ip in range(len(parts)) for d, _, _, _ in DIRS]
            f1 = all(SUM[k]['above'] and SUM[k]['worst'] <= O_MARK for k in ks)
            lim_ok = all(SUM[k]['lim'] >= REACH_MARK for k in ks)
            det_ok = all(SUM[k]['det'] >= REACH_MARK for k in ks)
            out(f'{SUM_TAG}: {st}: F1 {"RESOLVING" if f1 else "NOT RESOLVING"} (o worst '
                f'{min(SUM[k]["worst"] for k in ks):.4f} to {max(SUM[k]["worst"] for k in ks):.4f}'
                f'{"" if all(SUM[k]["above"] for k in ks) else "; a median NOT ABOVE"}); F2 limit '
                f'{"REACHED" if lim_ok else "NOT REACHED"} ({min(SUM[k]["lim"] for k in ks):.3f} to '
                f'{max(SUM[k]["lim"] for k in ks):.3f}); F2 detection '
                f'{"REACHED" if det_ok else "NOT REACHED"} ({min(SUM[k]["det"] for k in ks):.3f} to '
                f'{max(SUM[k]["det"] for k in ks):.3f}; LIKE THE LAW and T >= {T_DET:g} alone '
                f'{min(SUM[k]["lt25"] for k in ks):.3f} to {max(SUM[k]["lt25"] for k in ks):.3f})'
                + (' [STAND-IN: counts for nothing]' if STANDIN else ''))

    if FIXED_NSKY and not ASDR4:
        compare_first()

    npass = sum(ok for _, ok in CHECKS)
    out(f'checks: {npass} of {len(CHECKS)} PASS' + ('' if npass == len(CHECKS) else
                                                    ' (failed: ' + ', '.join(
                                                        n for n, ok in CHECKS if not ok) + ')'))
    out(f'run time {time.time() - T0:.0f} s')
    out('Forecast on mock skies; no data read; moves no credence.')
    if ASDR4:
        # the identity, made after the last line is printed; the lines of the third
        # setting and of the summary left out
        compare_first()
        npass = sum(ok for _, ok in CHECKS)
        out(f'checks with the identity: {npass} of {len(CHECKS)} PASS'
            + ('' if npass == len(CHECKS) else ' (failed: ' + ', '.join(
                n for n, ok in CHECKS if not ok) + ')'))
    with io.open(OUTP, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
