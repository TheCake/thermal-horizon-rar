# -*- coding: utf-8 -*-
"""
WB1, the read of the forecast in the FULL configuration (the h set of
calcs/dr4_wb1.sh: H0 67.4 and 73.0, eccentricity weights 0.10, 0.15, 0.20, the
error correlation r nested, 0 and 1, populations 31 ... 505; amplitude nodes
0, 0.8 and 1; companion fractions 0, 0.05, ..., 0.50 and 0.70; noise factors
0.9 ... 8.4). Plan: calcs/dr4_wb1_forecast_spec.md (the addition that fixes
this read; DRAFT until it is committed). Forecast on mock skies: no data read;
no DR4 file; no GPU; moves no credence.

The reduced reader calcs/dr4_wb1_power.py is not imported (it parses its
command line at import); the pieces needed are copied here, unchanged in
their arithmetic, so that the degenerate configuration reproduces it.

WHAT IS COMPUTED (configuration-driven; CFG_FULL and CFG_DEGEN below)
Per sky and per read (H0 table, r): T = ln Z(1) - ln Z(0) on the clean strata,
Z the likelihood summed with flat priors over every nuisance node: per stratum
the noise factor and its SQ node, shared the far-star fraction, the companion
motion scale, the second width, the eccentricity weight (one table per weight)
and the companion sector (close bin 0.2-2 kAU at f_c, the wide bins at f_w =
f_c + delta, delta in DELTAS, f_c flat over the grid nodes in [FC_LO, FC_HI],
delta flat over those landing on a node). T_q per clean stratum, T_4 on the
four strata. Halves A = {31, 202, 404}, B = {101, 303, 505}, populations
averaged per cell; a sky drawn from one half is read with the other.
Truths: the centre (f_c 0.20, delta 0, weight 0.15) and the corners (f_c at the
lowest and highest node in the support, delta -m and +m, the two end weights)
that exist; H_N at amplitude 0, H_CT at 1 and (full) at 0.8.
Noise settings: "as DR4" (the lines), "as EDR3" and "pessimistic" (description).
Reference skies per unit (H0, r), setting, direction and truth: drawn under r
and read under r with the same H0 table. Mock real skies: the central reference
skies themselves of each unit (H0, r_draw), left out of their own set in their
own unit and judged against the full sets of the five other units; read in
every unit (full: both H0 tables x three r; degenerate: its own unit only).
The mock real skies of the LINES are those of the units with r nested; those of
r 0 and r 1 are description. Lines G1 (power mark) and G2 (reach); description
beside, every description line marked [description].

MODES
  py -X utf8 calcs/dr4_wb1_power_full.py trial <data/dr4_wb1_power_full_trial.txt or an
                                                  output outside the repository> [f|g]
      the DEGENERATE configuration (nodes 0 and 1, the coarse companion grid,
      r nested only, one read per sky, mock = reuse) on the reduced forecast's
      tables (wb1f*, or wb1g* with g), with the seed and the number of skies of
      that list's first read; settings "as EDR3" and "pessimistic"; the central
      lines of that read must be reproduced exactly (check ID-reduced).
  py -X utf8 calcs/dr4_wb1_power_full.py trialmulti <data/dr4_wb1_power_full_trialmulti.txt
                                                       or an output outside the repository> <nsky>
      TEST OF THE MACHINERY of the full read on the wb1f* tables: both H0
      tables as reads, the three r ALIASED to the same (nested) tables, the
      setting "as DR4" with all truths and the two others central only, mocks
      read six times. Its numbers mean nothing.
  py -X utf8 calcs/dr4_wb1_power_full.py shapes <output outside the repository>
      the loader on the single-node table of the timed run (tag
      wb1h674w15rnp31n08): shapes, grids, probability sums; no statistic.
      Then the time of a draw and of a read on SYNTHETIC tables of the full
      shape (random probabilities, three weights); no table of the h set.
  py -X utf8 calcs/dr4_wb1_power_full.py full ref <H0> <r> [workdir]
  py -X utf8 calcs/dr4_wb1_power_full.py full mock <H0> <r> [workdir]
  py -X utf8 calcs/dr4_wb1_power_full.py full combine [workdir]
      THE FULL READ in six units (H0 674, 730 x r n, 0, 1), 500 skies per case,
      fixed: step ref (the reference skies of the unit and the counts of its
      central skies), step mock (every unit's central skies read with this
      unit's tables), step combine (the lines; writes
      data/dr4_wb1_power_full.txt, never overwritten). Work directory
      data/dr4_wb1_full_work/ by default (NEVER committed). Each step refuses
      unless data/dr4_wb1.log holds, for each of the 108 h ids, an end line
      with exit 0 and no line of failed gates (only those lines are read).
  py -X utf8 calcs/dr4_wb1_power_full.py gatetest <synthetic log> <output outside the repository>
      the gate on a synthetic queue log (a test of the gate code).
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')
import datetime
import gc
import io
import pickle
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
T0 = time.time()

# ------------------------------------------------------------ constants
CLEAN = (0, 1, 2)
ALLQ = (0, 1, 2, 3)
CLOSE_BINS, WIDE_BINS = (0,), (1, 2, 3)
POPS6 = (31, 101, 202, 303, 404, 505)
HALF_A6, HALF_B6 = (31, 202, 404), (101, 303, 505)
ETA = 1.05
FC_COARSE = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)
FC_FINE = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70, 0.05, 0.15, 0.25, 0.30, 0.40, 0.45)  # wrapper order
FPM_EDR3 = (1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0)
FPM_FULL = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4)
WS_GRID = (0.0, 0.045, 0.10, 0.20)
FC_LO, FC_HI, FC_CENTRE, W_CENTRE = 0.10, 0.35, 0.20, 0.15
M_DELTA = 0.10
O_MARK, REACH_MARK = 0.10, 0.50
T_DET, T_LIM, T_TIER = 25.0, 10.0, 10.0
P_HI, P_LO = 0.05, 0.01
EDGE_SHARE = 0.10                # the close-bin noise-edge description
SEED_DEFAULT = 20261218          # the reduced forecast's
SEED0 = SEED_DEFAULT             # full modes: environment WB1_FULL_SEED (set below)
EDGE_OFFSET = 10_000_000         # seeds of the edge trial (all other cases lie below 7.3e6)
NEAR_G2 = (0.45, 0.55)
NEAR_G1 = (0.08, 0.12)
AMP_CODE = {0.0: 0, 1.0: 1, 0.8: 2}   # the seed digit of a truth's amplitude
R_CODE = {'n': 0, '0': 1, '1': 2}
NOISE_CHECK = os.path.join(ROOT, 'data', 'dr4_wb1_noise_check.txt')
QLOG_K = os.path.join(ROOT, 'data', 'stage4qk.log')
QLOG_L = os.path.join(ROOT, 'data', 'stage4ql.log')
QLOG_W = os.path.join(ROOT, 'data', 'dr4_wb1.log')
QLREAD = os.path.join(ROOT, 'data', 'stage4ql_read.txt')
FIRST = {'f': os.path.join(ROOT, 'data', 'dr4_wb1_power.txt'),
         'g': os.path.join(ROOT, 'data', 'dr4_wb1_power_v4.txt')}
OUT_FULL = os.path.join(ROOT, 'data', 'dr4_wb1_power_full.txt')
OUT_TRIAL = os.path.join(ROOT, 'data', 'dr4_wb1_power_full_trial.txt')
OUT_TRIALMULTI = os.path.join(ROOT, 'data', 'dr4_wb1_power_full_trialmulti.txt')
WORK_DEFAULT = os.path.join(ROOT, 'data', 'dr4_wb1_full_work')
WRAPPER = os.path.join(ROOT, 'calcs', 'dr4_wb1_run.py')
DESC = ' [description]'
DESC_P = (' [description; p values are largest values over 1 truth (H_N) and 2 truths (H_CT), '
          'not 9 and 18]')
N08 = 'wb1h674w15rnp31n08'

CFG_FULL = dict(
    name='full', list='h', hs=(674, 730), rs=('n', '0', '1'), weights=(0.10, 0.15, 0.20),
    amps=(0.0, 1.0, 0.8), fcgrid=FC_FINE, fpmgrid=FPM_FULL, deltas=(-M_DELTA, 0.0, M_DELTA),
    truth_amps=(0.0, 1.0, 0.8), settings=('as DR4', 'as EDR3', 'pessimistic'),
    setting_truths={'as DR4': 'all', 'as EDR3': 'central', 'pessimistic': 'central'},
    asdr4_fpm=(1.2, 0.9, 3.0), mock='reuse', mock_src_r=('n', '0', '1'), mock_reads='all',
    alias_r=False, nsky=500, tcw=False)
CFG_DEGEN = dict(
    name='degenerate', list='f', hs=(674, 730), rs=('n',), weights=(0.10, 0.15, 0.20),
    amps=(0.0, 1.0), fcgrid=FC_COARSE, fpmgrid=FPM_EDR3, deltas=(-M_DELTA, 0.0, M_DELTA),
    truth_amps=(0.0, 1.0), settings=('as EDR3', 'pessimistic'),
    setting_truths={'as EDR3': 'all', 'pessimistic': 'all'},
    asdr4_fpm=(1.2, 1.2, 3.0), mock='reuse', mock_src_r=('n',), mock_reads='own',
    alias_r=False, nsky=None, tcw=True)

LINES = []
CHECKS = []
PROB = []          # (tag, ok, largest |sum - 1|, a log-probability +inf) per table and stratum


def out(s=''):
    print(s, flush=True)
    LINES.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def _outside(p):
    return not os.path.abspath(p).lower().startswith(ROOT.lower() + os.sep)


# ------------------------------------------------------------ arguments
def rel(p):
    """a path as printed: repository-relative, never a local directory"""
    return (os.path.relpath(p, ROOT).replace(os.sep, '/') if not _outside(p)
            else '<a file outside the repository>')


args = sys.argv[1:]
MODE = args[0] if args else ''
OUTP = None
if MODE == 'trial' and len(args) in (2, 3):
    OUTP = os.path.abspath(args[1])
    LISTL = args[2] if len(args) == 3 else 'f'
    assert LISTL in ('f', 'g'), LISTL
elif MODE == 'trialmulti' and len(args) == 3:
    OUTP = os.path.abspath(args[1])
    NSKY_MULTI = int(args[2])
elif MODE == 'shapes' and len(args) == 2:
    OUTP = os.path.abspath(args[1])
elif MODE == 'gatetest' and len(args) == 3:
    GATE_LOG, OUTP = os.path.abspath(args[1]), os.path.abspath(args[2])
elif MODE == 'full' and len(args) in (4, 5) and args[1] in ('ref', 'mock'):
    FULL_STEP, FULL_H, FULL_R = args[1], int(args[2]), args[3]
    WORKDIR = os.path.abspath(args[4]) if len(args) == 5 else WORK_DEFAULT
    assert FULL_H in CFG_FULL['hs'] and FULL_R in CFG_FULL['rs'], args
elif MODE == 'full' and len(args) in (2, 3) and args[1] == 'combine':
    FULL_STEP = 'combine'
    WORKDIR = os.path.abspath(args[2]) if len(args) == 3 else WORK_DEFAULT
    OUTP = OUT_FULL
else:
    sys.exit('usage: py -X utf8 calcs/dr4_wb1_power_full.py trial <out> [f|g] | trialmulti '
             '<out> <nsky> | shapes <out> | gatetest <log> <out> | full ref|mock <H0> <r> '
             '[workdir] | full combine [workdir]')
if MODE == 'full':
    SEED0 = int(os.environ.get('WB1_FULL_SEED', str(SEED_DEFAULT)))
    if SEED0 != SEED_DEFAULT and WORKDIR == WORK_DEFAULT:
        WORKDIR = WORK_DEFAULT + f'_s{SEED0}'
    if SEED0 != SEED_DEFAULT and FULL_STEP == 'combine':
        OUTP = OUT_FULL.replace('.txt', f'_s{SEED0}.txt')
elif os.environ.get('WB1_FULL_SEED'):
    sys.exit('dr4_wb1_power_full: WB1_FULL_SEED is for the full modes only (the trials keep '
             'the seed of the first read)')
ALLOWED_IN_REPO = {'trial': OUT_TRIAL, 'trialmulti': OUT_TRIALMULTI}
if MODE in ('trial', 'trialmulti', 'shapes', 'gatetest') and not _outside(OUTP) and \
        OUTP.lower() != os.path.abspath(ALLOWED_IN_REPO.get(MODE, '?')).lower():
    sys.exit('dr4_wb1_power_full: this mode writes its own file in data/ or outside the '
             'repository only')
if OUTP is not None and os.path.exists(OUTP):
    sys.exit('dr4_wb1_power_full: the output exists and is not overwritten: ' + OUTP)

import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402
import stage4qi_read as QI               # noqa: E402  (T3_ROT=1, chdir to the root)
import dr4_t3_read as R                  # noqa: E402

G2 = QI.G2


# ------------------------------------------------------------ gates
def last_line(log, *keys):
    if not os.path.exists(log):
        return None
    hit = [l for l in io.open(log, encoding='utf-8', errors='replace').read()
           .split('\n') if all(k in l for k in keys)]
    return hit[-1] if hit else None


def gate_edr3(tag):
    log = QLOG_K if tag in ('c20j0bkp15', 'c20j0bk101p15') else QLOG_L
    ok = True
    for ck in ('W0', 'I0', 'D0'):
        l = last_line(log, f' {ck} check {tag} ')
        st = 'none' if l is None else 'PASS' if ': PASS' in l else 'FAIL'
        ok &= st == 'PASS'
        check(f'{ck}-{tag}', st == 'PASS', f'{os.path.relpath(log, ROOT)}: {st}')
    return ok


def gate_first(tag, first):
    """trials: the queue log is not opened; the gate line of the list's first
    read stands"""
    ref = [l for l in io.open(first, encoding='utf-8').read().split('\n')
           if l.startswith(f'done-{tag} ')]
    ok = len(ref) == 1 and ref[0].startswith(f'done-{tag} PASS:')
    check(f'first-done-{tag}', ok, f'the line done-{tag} of '
          f'{rel(first)}: {"PASS" if ok else "ABSENT OR FAIL"}')
    return ok


def gate_full_log(cfg, log=QLOG_W, stop=True):
    """the 108 h ids: an end line with exit 0 and no line of failed gates in
    the queue log (only those lines are read)"""
    ends, gfail = {}, set()
    if os.path.exists(log):
        for l in io.open(log, encoding='utf-8', errors='replace'):
            m = re.match(r'^\S+ end (h\d+w\d+r[n01]p\d+) tag (\S+) exit (\d+);', l)
            if m:
                ends[m.group(1)] = (m.group(2), int(m.group(3)))
            m = re.match(r'^\S+ GATES FAILED in (h\d+w\d+r[n01]p\d+);', l)
            if m:
                gfail.add(m.group(1))
    bad = []
    for h in cfg['hs']:
        for w in cfg['weights']:
            for r in cfg['rs']:
                for p in POPS6:
                    fid = f'h{h}w{int(round(w*100)):02d}r{r}p{p}'
                    e = ends.get(fid)
                    if e is None or e[1] != 0 or e[0] != 'wb1' + fid or fid in gfail:
                        bad.append(fid)
    ntot = len(cfg['hs'])*len(cfg['weights'])*len(cfg['rs'])*6
    check('queue-108', not bad, f'{rel(log)}: an end line with exit 0 and no line of failed '
          f'gates for every h id ({ntot - len(bad)} of {ntot}; failed-gate lines for '
          f'{len(gfail)} ids)' + (f'; missing, failed or gates failed: {bad[:6]}' if bad else ''))
    if bad and stop:
        sys.exit('dr4_wb1_power_full: the gate of the queue log does not open; nothing written')
    return not bad


# ------------------------------------------------------------ tables
def tag_of(cfg, h, w, r, p):
    ww = f'{int(round(w*100)):02d}'
    if cfg['list'] == 'h':
        return f'wb1h{h}w{ww}r{r}p{p}'
    assert r == 'n' or cfg['alias_r'], (cfg['list'], r)
    return f'wb1{cfg["list"]}{h}w{ww}p{p}'


def load_run(tag, pop, w, amps, fcgrid, fpmgrid, nine_j=False, agrid=None):
    """one run -> dict(T={q: (M (rows, NB*NC), SK (rows, NB))}, dims, LNPI, D2),
    the amplitude axis in the order of `amps` (the read amplitudes 0 and 1
    first, so that their rows are one contiguous block)"""
    f = G2.files31(tag, 'BE', 'data', seed=pop)
    need = ['t9i', 'l9i'] + (['t9j', 'l9j'] if nine_j else [])
    miss = [f[k] for k in need if not os.path.exists(os.path.join(ROOT, f[k]))]
    if miss:
        sys.exit(f'dr4_wb1_power_full: files of {tag} absent: {miss}; nothing written')
    with np.load(f['t9i'], allow_pickle=True) as z:
        ag_i = [float(x) for x in z['A_FINE']]
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        fpm = tuple(float(x) for x in z['FPM'])
        ew = [(float(z['eta']), float(z['wr']))]
        kwn = [int(z['STD'].shape[5])]
    ag_j = []
    if nine_j:
        with np.load(f['t9j'], allow_pickle=True) as z:
            ag_j = [float(x) for x in z['A_EXT']]
            ew.append((float(z['eta']), float(z['wr'])))
            kwn.append(int(z['STDX'].shape[5]))
    lsh = tuple(np.load(os.path.join(ROOT, f['l9i']), mmap_mode='r').shape)
    want = (len(ag_i), 4, len(fcgrid), 2, len(fpmgrid), 4, 4, 4, 4, 20, 6)
    ok_a = agrid is None or (len(ag_i) == len(agrid)
                             and np.allclose(ag_i, agrid, atol=1e-12, rtol=0))
    ok = (all(abs(e - ETA) < 1e-12 and abs(x - w) < 1e-12 for e, x in ew)
          and all(k == 4 for k in kwn) and len(LNPI) == len(fcgrid)
          and len(fpm) == len(fpmgrid) and np.allclose(fpm, fpmgrid, atol=1e-12, rtol=0)
          and ok_a and lsh == want)
    check(f'grid-{tag}', ok, f'stored (eta, wr) {ew}, amplitude nodes {ag_i}'
          + (f' (needed {list(agrid)})' if agrid is not None else '')
          + f', noise factors {list(fpm)} (needed {list(fpmgrid)}), companion nodes {len(LNPI)} '
          f'(needed {len(fcgrid)}), KW axis {kwn}; axis lengths of the log-probabilities '
          f'(A, strata, FC, FF, FPM, KW, SQ, WS, bins, v, angle) {lsh} (needed {want}); '
          f'needed (eta, wr) ({ETA}, {w})')
    if not ok and (lsh != want or any(not any(abs(x - a) < 1e-9 for x in ag_i + ag_j)
                                      for a in amps)):
        sys.exit(f'dr4_wb1_power_full: {tag}: the shape of its tables does not allow the read; '
                 'nothing written')
    src = []
    for a in amps:
        hit = [('l9i', i) for i, x in enumerate(ag_i) if abs(x - a) < 1e-9] + \
              [('l9j', i) for i, x in enumerate(ag_j) if abs(x - a) < 1e-9]
        assert len(hit) == 1, (tag, a, ag_i, ag_j)
        src.append(hit[0])
    arrs = {k: np.load(os.path.join(ROOT, f[k]), mmap_mode='r') for k in set(s[0] for s in src)}
    T = {}
    dims = None
    for q in ALLQ:
        m = np.stack([np.asarray(arrs[k][i, q], dtype=float) for k, i in src])
        d = m.shape[:7]
        nb = m.shape[7]
        nc = m.shape[8]*m.shape[9]
        dims = dict(sh=d, nb=nb, nc=nc, nv=m.shape[8], ng=m.shape[9])
        m = np.ascontiguousarray(m.reshape(-1, nb, nc))
        bad = np.isnan(m)
        assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), 'partial NaN bin'
        sk = bad.all(axis=2)
        if sk.any():
            sys.exit(f'dr4_wb1_power_full: {tag}: {int(sk.sum())} (row, bin) entries of stratum '
                     f'Q{q + 1} are missing (no probabilities); the read stops, nothing written')
        m[bad] = 0.0
        pinf = bool(np.isposinf(m).any())
        ps = np.exp(m).sum(axis=2)
        dev = float(np.max(np.abs(ps[~sk] - 1.0))) if (~sk).any() else 0.0
        PROB.append((tag, (not pinf) and dev <= 1e-9, dev, pinf))
        del ps
        T[q] = (m.reshape(m.shape[0], nb*nc), sk)
        del m, bad
    del arrs
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2, fpm=fpm)


def avg_runs(runs):
    """probabilities averaged per cell over populations; a bin skipped in any
    is skipped (calcs/dr4_wb1_power.py avg_runs)"""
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
        del s
        v[np.isneginf(mx)] = -np.inf
        del mx
        nc = v.shape[1]//sk.shape[1]
        v[np.repeat(sk, nc, axis=1)] = 0.0
        T[q] = (v, sk)
        for r in runs:                       # free the singles stratum by stratum
            r['T'][q] = None
    for r in runs[1:]:
        if not np.array_equal(r['LNPI'], runs[0]['LNPI']):
            sys.exit('dr4_wb1_power_full: the stored companion priors differ between '
                     'populations; the read stops, nothing written')
    return dict(T=T, dims=runs[0]['dims'], LNPI=runs[0]['LNPI'], D2=runs[0]['D2'],
                fpm=runs[0]['fpm'])


# ------------------------------------------------------------ reading
def per_bin(H, tab, nread=2):
    """H {q: (B, NB*NC)} -> {q: (B, NB, nread, FC, ...)}: the log-likelihood per
    bin at the first `nread` amplitude blocks (the read amplitudes 0 and 1)"""
    dm = tab['dims']
    nb, nc, sh = dm['nb'], dm['nc'], dm['sh']
    rows = int(np.prod(sh[1:]))*nread
    outd = {}
    for q in H:
        M = tab['T'][q][0]
        if M.shape[0] != rows:
            M = M[:rows]
        B = H[q].shape[0]
        L = np.empty((B, nb, M.shape[0]))
        for s in range(nb):
            L[:, s] = H[q][:, s*nc:(s + 1)*nc] @ M[:, s*nc:(s + 1)*nc].T
        outd[q] = L.reshape((B, nb, nread) + sh[1:])
    return outd


def sector_pairs(grid, deltas):
    fcs = [i for i, x in enumerate(grid) if FC_LO - 1e-9 <= x <= FC_HI + 1e-9]
    pairs, lp = [], []
    for i in fcs:
        js = [j for j, x in enumerate(grid) for dl in deltas
              if abs(x - (grid[i] + dl)) < 1e-9]
        for j in js:
            pairs.append((i, j))
            lp.append(-np.log(len(fcs)) - np.log(len(js)))
    return pairs, np.array(lp)


def marg_q(Lq, pairs, bins, keep_fpm=False):
    """(B, NB, A, FC, FF, FPM, KW, SQ, WS) -> (B, A, P, FF, KW, WS), or with
    keep_fpm (B, A, P, FF, FPM, KW, WS)"""
    cb = [s for s in CLOSE_BINS if s in bins]
    wb = [s for s in WIDE_BINS if s in bins]
    res = []
    for ic, iw in pairs:
        X = 0.0
        if cb:
            X = X + Lq[:, :, :, ic][:, cb].sum(axis=1)
        if wb:
            X = X + Lq[:, :, :, iw][:, wb].sum(axis=1)
        res.append(logsumexp(X, axis=4) if keep_fpm else logsumexp(X, axis=(3, 5)))
    return np.stack(res, axis=2)


def evidences(Lw, pairs, lp, edges=False, tcw=True):
    """calcs/dr4_wb1_power.py evidences; with edges, the close-bin posterior
    shares of the noise edges per clean stratum"""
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
        S = np.stack(S, axis=1)
        z = logsumexp(S, axis=(1, 3, 4, 5, 6))
        return z[:, 1] - z[:, 0]
    allb = tuple(range(4))
    res = dict(T=lnz(CLEAN, allb))
    res['Tq'] = np.stack([lnz((q,), allb) for q in CLEAN], axis=1)
    res['T4'] = lnz(ALLQ, allb)
    if tcw:                                  # description only; 0.6 of the cost
        res['Tclose'] = lnz(CLEAN, CLOSE_BINS)
        res['Twide'] = lnz(CLEAN, WIDE_BINS)
    if edges:
        res.update(edge_shares(Lw, pairs, lp, mq))
    return res


def edge_shares(Lw, pairs, lp, mq):
    """close-bin fit, the posterior normalized under each read amplitude and
    then averaged with equal weight: per clean stratum
    the posterior share on the top noise factor, on the top second width and
    on the corner (lowest factor, second width 0)"""
    cb = CLOSE_BINS
    W = len(Lw)
    tot = {}
    for k in range(W):
        tot[k] = lp[None, None, :, None, None, None] + sum(mq(k, q, cb) for q in CLEAN)
    S = np.stack([tot[k] for k in range(W)], axis=1)          # (B, W, A, P, FF, KW, WS)
    lz = logsumexp(S, axis=(1, 3, 4, 5, 6))                   # (B, A): per read amplitude
    ws_post = np.exp(logsumexp(S, axis=(1, 3, 4, 5)) - lz[:, :, None]).mean(axis=1)  # (B, WS)
    fpm_top, fpm_low, corner = [], [], []
    for q in CLEAN:
        J = []
        for k in range(W):
            rest = tot[k] - mq(k, q, cb)                      # (B, A, P, FF, KW, WS)
            X = marg_q(Lw[k][q], pairs, cb, keep_fpm=True)    # (B, A, P, FF, FPM, KW, WS)
            J.append(X + rest[:, :, :, :, None, :, :])
        J = np.stack(J, axis=1)                               # (B, W, A, P, FF, FPM, KW, WS)
        pf = np.exp(logsumexp(J, axis=(1, 3, 4, 6, 7)) - lz[:, :, None]).mean(axis=1)  # (B, FPM)
        pfw = np.exp(logsumexp(J, axis=(1, 3, 4, 6)) - lz[:, :, None, None]).mean(axis=1)
        fpm_top.append(pf[:, -1])
        fpm_low.append(pf[:, 0])
        corner.append(pfw[:, 0, 0])
    return dict(e_fpm_top=np.stack(fpm_top, 1), e_ws_top=ws_post[:, -1],
                e_corner=np.stack(corner, 1), e_fpm_low=np.stack(fpm_low, 1))


def read_sky_set(H, tabs, pairs, lp, edges=False, chunk=100, tcw=True):
    B = next(iter(H.values())).shape[0]
    parts = []
    for s in range(0, B, chunk):
        sub = {q: H[q][s:s + chunk] for q in H}
        Lw = [per_bin(sub, t) for t in tabs]
        parts.append(evidences(Lw, pairs, lp, edges=edges, tcw=tcw))
        del Lw
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def best_node(Lreal, LNPI, ai):
    """calcs/dr4_wb1_power.py best_node (HS.best_node_at on per-bin tables)"""
    Lt = {q: Lreal[q][0].sum(axis=0)[ai] for q in ALLQ}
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
    """calcs/dr4_wb1_power.py draw_truth (tr['a'] = the index on the table's
    amplitude axis)"""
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


def share_ge(ref, x):
    r = np.sort(ref)
    return 1.0 - np.searchsorted(r, x, side='left')/len(r)


def share_le(ref, x):
    r = np.sort(ref)
    return np.searchsorted(r, x, side='right')/len(r)


def words(Tm, Nsets, CTsets, self_in=None):
    """calcs/dr4_wb1_power.py words"""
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


# ------------------------------------------------------------ truths and settings
def truths_of(cfg):
    grid = list(cfg['fcgrid'])
    fcs = [x for x in grid if FC_LO - 1e-9 <= x <= FC_HI + 1e-9]
    idx = {round(x, 6): i for i, x in enumerate(grid)}
    ws = cfg['weights']
    tl = [dict(name='centre', ic=idx[round(FC_CENTRE, 6)], iw=idx[round(FC_CENTRE, 6)],
               w=W_CENTRE)]
    notes = []
    wc = (min(ws), max(ws)) if len(ws) > 1 else (W_CENTRE,)
    for fc in (min(fcs), max(fcs)):
        for dl in (-M_DELTA, M_DELTA):
            fw = round(fc + dl, 6)
            if fw not in idx:
                notes.append(f'corner f_c {fc:g}, delta {dl:+g}: f_w {fw:g} not a node, absent')
                continue
            for w in wc:
                tl.append(dict(name=f'f_c {fc:g} f_w {fw:g} w {w:g}', ic=idx[round(fc, 6)],
                               iw=idx[fw], w=w))
    return tl, notes


def edr3_nodes(cfg, Hreal):
    """the nodes 'as EDR3': the six-population corrected EDR3 tables (BE,
    weight 0.15), the best node at each truth amplitude (calcs/dr4_wb1_power.py)"""
    out('EDR3 CORRECTED TABLES (BE, weight 0.15; stages 4QK and 4QL): the nodes "as EDR3"')
    singles = []
    for p in POPS6:
        tag = 'c20j0bkp15' if p == 31 else f'c20j0bk{p}p15'
        if not gate_edr3(tag):
            sys.exit(f'dr4_wb1_power_full: {tag} fails its queue-log checks; nothing written')
        singles.append(load_run(tag, p, 0.15, cfg['truth_amps'], FC_COARSE, FPM_EDR3,
                                nine_j=True))
    LNPI = singles[0]['LNPI']
    prob_check('probs-EDR3')
    E = avg_runs(singles)
    del singles
    Lr = per_bin(Hreal, E, nread=len(cfg['truth_amps']))
    nodes = {}
    for ai, a in enumerate(cfg['truth_amps']):
        bn = best_node(Lr, LNPI, ai)
        nodes[a] = bn
        out(f"  amplitude {a:g}: FF {bn['ff']}, KW {bn['kw']}, WS {WS_GRID[bn['ws']]:g}; "
            + ', '.join(f"Q{q + 1} FPM {FPM_EDR3[bn['node'][q][0]]:g} SQ {bn['node'][q][1]}"
                        for q in ALLQ))
    del E, Lr
    gc.collect()
    return nodes


def asdr4_check(cfg):
    """the factors of the setting 'as DR4' by the rule of the addition of 12:55
    UTC (nearest node in logarithm to the unrounded values) on this grid"""
    txt = io.open(NOISE_CHECK, encoding='utf-8').read()
    i = txt.find('THE NOISE SETTING "AS DR4"')
    blk = txt[i:].split('\n')[:8]
    unr = {}
    for l in blk:
        m = re.match(r'^  Q([123]): .*= ([\d.]+) \|', l)
        if m:
            unr[int(m.group(1)) - 1] = float(m.group(2))
    grid = np.array(cfg['fpmgrid'])
    got = tuple(float(grid[int(np.argmin(np.abs(np.log(grid) - np.log(unr[q]))))])
                for q in CLEAN) if sorted(unr) == list(CLEAN) else None
    ok = got is not None and all(abs(a - b) < 1e-12 for a, b in zip(got, cfg['asdr4_fpm']))
    check('asDR4-rule', ok, f'unrounded factors of data/dr4_wb1_noise_check.txt '
          f'{[unr.get(q) for q in CLEAN]}; nearest node in logarithm on {list(grid)}: {got}; '
          f'constants {list(cfg["asdr4_fpm"])}')
    if not ok:
        sys.exit('dr4_wb1_power_full: the setting as DR4 does not follow its rule; nothing written')


def setting_nodes(cfg, nodes, setting, a):
    """-> dict(ff, kw, ws, node{q: (fpm index, sq)}) on the configuration's grid
    (noise factors mapped by value), notes"""
    grid = list(cfg['fpmgrid'])
    notes = []
    if setting == 'as DR4':
        b0 = nodes[0.0]
        node = {}
        for q in ALLQ:
            v = cfg['asdr4_fpm'][q] if q in CLEAN else FPM_EDR3[b0['node'][q][0]]
            node[q] = (grid.index(v), b0['node'][q][1])
        return dict(ff=b0['ff'], kw=b0['kw'], ws=WS_GRID.index(0.045), node=node), notes
    bn = nodes[a]
    node = {q: (grid.index(FPM_EDR3[bn['node'][q][0]]), bn['node'][q][1]) for q in ALLQ}
    ws = bn['ws']
    if setting == 'pessimistic':
        ws = ws + 1
        if ws >= len(WS_GRID):
            ws = len(WS_GRID) - 1
            notes.append('WS at its top node, kept')
        for q in ALLQ:
            fp = node[q][0] + 1
            if fp >= len(grid):
                fp = len(grid) - 1
                notes.append(f'Q{q + 1} FPM at its top node, kept')
            node[q] = (fp, node[q][1])
    return dict(ff=bn['ff'], kw=bn['kw'], ws=ws, node=node), notes


# ------------------------------------------------------------ a unit (H0, r)
def load_half(cfg, h, w, r, mem):
    runs = []
    for p in mem:
        tag = tag_of(cfg, h, w, r, p)
        runs.append(load_run(tag, p, w, cfg['amps'], cfg['fcgrid'], cfg['fpmgrid'],
                             agrid=sorted(cfg['amps'])))
    cq = {q: np.asarray(runs[0]['D2'][q]).reshape(runs[0]['dims']['nb'], -1).sum(axis=1)
          .astype(np.int64) for q in ALLQ}
    for r_ in runs[1:]:
        c = {q: np.asarray(r_['D2'][q]).reshape(r_['dims']['nb'], -1).sum(axis=1)
             .astype(np.int64) for q in ALLQ}
        if not all(np.array_equal(c[q], cq[q]) for q in ALLQ):
            sys.exit('dr4_wb1_power_full: the pair counts per stratum and bin differ between '
                     'populations; the read stops, nothing written')
    tab = avg_runs(runs)
    del runs
    gc.collect()
    return tab, cq


TABLE_CACHE = {}


def unit_tables(cfg, h, r):
    """{'A': {w: tab}, 'B': {w: tab}}, cq; r aliased to 'n' in trialmulti"""
    rr = 'n' if cfg['alias_r'] else r
    key = (h, rr)
    if key not in TABLE_CACHE:
        halves = {'A': {}, 'B': {}}
        cq = None
        for w in cfg['weights']:
            for hn, mem in (('A', HALF_A6), ('B', HALF_B6)):
                halves[hn][w], c = load_half(cfg, h, w, rr, mem)
                if cq is None:
                    cq, lnpi = c, halves[hn][w]['LNPI']
                if not all(np.array_equal(c[q], cq[q]) for q in ALLQ):
                    sys.exit('dr4_wb1_power_full: the pair counts per stratum and bin differ '
                             'between weights or halves; the read stops, nothing written')
                if not np.array_equal(halves[hn][w]['LNPI'], lnpi):
                    sys.exit('dr4_wb1_power_full: the stored companion priors differ between '
                             'weights or halves; the read stops, nothing written')
        TABLE_CACHE[key] = (halves, cq)
        prob_check(f'probs-H{h}-r{rr}')
    return TABLE_CACHE[key]


def prob_check(name):
    """the tables loaded since the last call: probabilities finite, not negative
    (no log-probability +inf or NaN outside a skipped bin), summing to 1 per
    row, stratum and bin"""
    global PROB
    if not PROB:
        return
    bad = sorted(set(t for t, ok, _, _ in PROB if not ok))
    dev = max(d for _, _, d, _ in PROB)
    check(name, not bad, f'{len(set(t for t, _, _, _ in PROB))} tables, every row: probabilities '
          f'finite and not negative, sums per stratum and bin within 1e-9 of 1 (largest |sum - 1| '
          f'{dev:.2e})' + (f'; failed: {bad[:4]}' if bad else ''))
    PROB = []


DIRS = ((0, 'A->B', 'A', 'B'), (1, 'B->A', 'B', 'A'))


def seed_of(ih, r, ist, d, a, it):
    return (SEED0 + 1_000_000*ih + 3_000_000*R_CODE[r] + 100_000*ist + 10_000*d
            + 1000*AMP_CODE[a] + 10*it)


def truths_for(cfg, st, tl):
    return tl if cfg['setting_truths'][st] == 'all' else tl[:1]


def run_ref(cfg, h, r, nodes, nsky, pairs, lp, keep_counts):
    """the reference skies of unit (h, r): {(st, d, a, it): res}; the central
    skies' counts if keep_counts"""
    ih = cfg['hs'].index(h)
    halves, cq = unit_tables(cfg, h, r)
    tl, _ = truths_of(cfg)
    ws = list(cfg['weights'])
    res, counts = {}, {}
    t0 = time.time()
    n = 0
    for ist, st in enumerate(cfg['settings']):
        for d, dn, g, rd in DIRS:
            tabs_r = [halves[rd][w] for w in ws]
            for a in cfg['truth_amps']:
                nd, _ = setting_nodes(cfg, nodes, st, a)
                for it, t in enumerate(truths_for(cfg, st, tl)):
                    seed = seed_of(ih, r, ist, d, a, it)
                    tr = dict(a=cfg['amps'].index(a), ic=t['ic'], iw=t['iw'], **nd)
                    H, lost, dp, okc = draw_truth(halves[g][t['w']], tr, cq, seed, nsky)
                    if not (dp <= 1e-9 and okc and lost == 0):
                        check(f'draw-{h}-{r}-{ist}-{d}-{a:g}-{it}', False,
                              f'sum p dev {dp:.2e}, counts ok {okc}, lost {lost}')
                    res[(st, d, a, it)] = read_sky_set(H, tabs_r, pairs, lp,
                                                       edges=(it == 0 and r == 'n'
                                                              and st == 'as DR4'
                                                              and cfg['name'] != 'degenerate'),
                                                       tcw=cfg['tcw'])
                    if keep_counts and it == 0:
                        counts[(st, d, a)] = {q: H[q].astype(np.int32) for q in ALLQ}
                    n += nsky
                    del H
    if r == 'n' and cfg['name'] != 'degenerate' and 'as DR4' in cfg['settings']:
        grid = list(cfg['fpmgrid'])
        nd0, _ = setting_nodes(cfg, nodes, 'as DR4', 0.0)
        t = tl[0]
        for ie, (en, fsel, wsel) in enumerate(EDGES):
            node = {q: ((fsel(grid, nd0['node'][q][0]) if q in CLEAN else nd0['node'][q][0]),
                        nd0['node'][q][1]) for q in ALLQ}
            tr = dict(a=cfg['amps'].index(0.0), ic=t['ic'], iw=t['iw'], ff=nd0['ff'],
                      kw=nd0['kw'], ws=wsel(nd0['ws']), node=node)
            for d, dn, g, rd in DIRS:
                seed = SEED0 + EDGE_OFFSET + 1_000_000*ih + 10_000*d + 10*ie
                H, lost, dp, okc = draw_truth(halves[g][t['w']], tr, cq, seed, nsky)
                if not (dp <= 1e-9 and okc and lost == 0):
                    check(f'draw-edge-{h}-{d}-{ie}', False,
                          f'sum p dev {dp:.2e}, counts ok {okc}, lost {lost}')
                res[('edge', d, en)] = read_sky_set(H, [halves[rd][w] for w in ws], pairs, lp,
                                                   edges=True, tcw=False)
                n += nsky
                del H
    out(f'  unit H0 {h} r {r}: {n} reference skies drawn and read in {time.time() - t0:.0f} s '
        f'({1000*(time.time() - t0)/max(n, 1):.1f} ms per sky)')
    return res, counts


# the edge trial: H_N central skies of the units with r nested, "as DR4" but for
# the noise truth moved to one edge at a time (clean strata only; Q4 as "as DR4")
EDGES = (('highest factor (clean strata), second width 0.045',
          lambda grid, i: len(grid) - 1, lambda w: WS_GRID.index(0.045)),
         ('highest second width, factors as DR4',
          lambda grid, i: i, lambda w: len(WS_GRID) - 1),
         ('lowest factor (clean strata), second width 0',
          lambda grid, i: 0, lambda w: 0))


def read_mocks(cfg, h, r, counts_by_src, pairs, lp):
    """the mock skies of every source read with unit (h, r)'s tables:
    {(src_h, src_r, st, d, a): res}"""
    halves, _ = unit_tables(cfg, h, r)
    ws = list(cfg['weights'])
    res = {}
    t0 = time.time()
    n = 0
    for (sh, sr), cnt in counts_by_src.items():
        if (sh, sr) == (h, r):
            continue                          # its own read is its reference read
        for (st, d, a), H in cnt.items():
            rd = DIRS[d][3]
            tabs_r = [halves[rd][w] for w in ws]
            res[(sh, sr, st, d, a)] = read_sky_set({q: H[q].astype(float) for q in ALLQ},
                                                   tabs_r, pairs, lp, tcw=cfg['tcw'])
            n += next(iter(H.values())).shape[0]
    out(f'  unit H0 {h} r {r}: {n} mock skies of other sources read in '
        f'{time.time() - t0:.0f} s')
    return res


# ------------------------------------------------------------ the lines
def se(x, n):
    """the binomial standard error of a share over n skies"""
    return float(np.sqrt(max(x*(1.0 - x), 0.0)/max(n, 1)))


def failed_remark():
    return ' [CHECK FAILED]' if any(not ok for _, ok in CHECKS) else ''


SELF_STEP = 25        # mock-self: every 25th sky of every set (20 of 500), explicitly


def mock_checks(cfg, REF, MOCK, tl):
    """mock-reads: every mock real sky is read in every unit of the
    configuration (six in the full read), each read holding as many skies as
    its own set; a missing read is a counted failure. mock-self: for a fixed
    sample of each set (every SELF_STEP-th sky), the p values of its own unit
    as the reader computes them (words) against p values computed explicitly
    with exactly one entry removed from the sky's own reference set (that entry
    equal to the sky's own T) and every other set whole"""
    units = [(h, r) for h in cfg['hs'] for r in cfg['rs']]
    nreads = len(units) if cfg['mock_reads'] == 'all' else 1
    bad_n, bad_self, nset, nsky_t = [], [], 0, 0
    for st in cfg['settings']:
        tls = truths_for(cfg, st, tl)
        for sr in cfg['mock_src_r']:
            for sh in cfg['hs']:
                for d in (0, 1):
                    for a in cfg['truth_amps']:
                        nset += 1
                        key = (sh, sr, st, d, a)
                        own = REF.get((sh, sr), {}).get((st, d, a, 0))
                        if own is None:
                            bad_n.append(key)
                            bad_self.append(key)
                            continue
                        n = len(own['T'])
                        got = 1
                        if cfg['mock_reads'] == 'all':
                            for u in units:
                                if u == (sh, sr):
                                    continue
                                x = MOCK.get(u, {}).get(key)
                                if x is not None and len(x['T']) == n:
                                    got += 1
                        if got != nreads:
                            bad_n.append(key)
                        # mock-self, explicitly
                        N = [REF[(sh, sr)][(st, d, 0.0, it)]['T'] for it in range(len(tls))]
                        Ca = [b for b in cfg['truth_amps'] if b != 0.0]
                        C = [REF[(sh, sr)][(st, d, b, it)]['T'] for b in Ca for it in range(len(tls))]
                        self_in = ('N', 0) if a == 0.0 else ('CT', Ca.index(a)*len(tls))
                        ks = np.arange(0, n, SELF_STEP)
                        pN, pL, _ = words(own['T'][ks], N, C, self_in=self_in)
                        ok = True
                        for m, k in enumerate(ks):
                            tk = own['T'][k]
                            sets_n = list(N)
                            sets_c = list(C)
                            ref = (sets_n if a == 0.0 else sets_c)
                            idx = self_in[1]
                            red = np.delete(ref[idx], k)
                            ok &= (len(ref[idx]) - len(red) == 1) and (ref[idx][k] == tk)
                            ref[idx] = red
                            en = max(float(np.mean(x >= tk)) for x in sets_n)
                            ec = max(float(np.mean(x <= tk)) for x in sets_c)
                            ok &= abs(en - pN[m]) <= 1e-12 and abs(ec - pL[m]) <= 1e-12
                        nsky_t += len(ks)
                        if not ok:
                            bad_self.append(key)
    check('mock-reads', not bad_n, f'{nset} sets of mock real skies: each sky read in exactly '
          f'{nreads} unit(s), every read holding as many skies as its own set'
          + (f'; failed (missing or short reads): {bad_n[:3]}' if bad_n else ''))
    check('mock-self', not bad_self, f'{nset} sets, a fixed sample of every {SELF_STEP}th sky '
          f'({nsky_t} skies): the p values of the own unit equal those computed with exactly one '
          "entry removed from the sky's own reference set, that entry equal to the sky's own T, "
          'and every other set whole (1e-12)'
          + (f'; failed: {bad_self[:3]}' if bad_self else ''))


def edge_block(cfg, REF, SUMM):
    """the edge trial (description): the share of skies in which the rule fires"""
    keys = [(h, d, en) for h in cfg['hs'] for d in (0, 1) for en, _, _ in EDGES
            if (h, 'n') in REF and ('edge', d, en) in REF[(h, 'n')]]
    if not keys:
        return
    out('EDGE TRIAL (description): central H_N skies, "as DR4" but for the noise truth moved to '
        'one edge, read in their own unit; share of skies in which, for any clean stratum, more '
        f'than {EDGE_SHARE} of the close-bin posterior falls on the highest factor, the highest '
        'second width or the corner of least noise' + DESC)
    for en, _, _ in EDGES:
        v = []
        for h in cfg['hs']:
            for d, dn, _, _ in DIRS:
                if ('edge', d, en) not in REF[(h, 'n')]:
                    continue
                e = REF[(h, 'n')][('edge', d, en)]
                ft = (e['e_fpm_top'] > EDGE_SHARE).any(axis=1)
                wt = e['e_ws_top'] > EDGE_SHARE
                co = (e['e_corner'] > EDGE_SHARE).any(axis=1)
                fl = ft | wt | co
                v.append(float(fl.mean()))
                out(f'  {en}: H0 {h} {dn}: fires in {fl.mean():.3f} +- {se(fl.mean(), len(fl)):.3f} '
                    f'(highest factor {ft.mean():.3f}, highest width {wt.mean():.3f}, corner '
                    f'{co.mean():.3f}){DESC}')
        SUMM[('EDGE', en)] = (None, min(v), max(v), False)
    out('')


def g1_block(cfg, REF, tl, SUMM):
    out('LINE G1 (the power mark), setting as DR4: per unit and direction, t* the midpoint of the '
        'central medians, o at the least favourable pair (9 x 9 truths); beside, as description: '
        'the law at 0.8 and the two other settings')
    words_ = {}
    for st in cfg['settings']:
        tls = truths_for(cfg, st, tl)
        for h in cfg['hs']:
            for r in cfg['rs']:
                for d, dn, _, _ in DIRS:
                    N = [REF[(h, r)][(st, d, 0.0, it)]['T'] for it in range(len(tls))]
                    for a in [x for x in cfg['truth_amps'] if x != 0.0]:
                        C = [REF[(h, r)][(st, d, a, it)]['T'] for it in range(len(tls))]
                        m0, m1 = float(np.median(N[0])), float(np.median(C[0]))
                        ts = 0.5*(m0 + m1)
                        oc = float(np.mean(N[0] >= ts) + np.mean(C[0] < ts))
                        # o: the largest share of H_N skies at or above t* plus the
                        # largest share of H_CT skies below it (two separate maxima)
                        sn = [float(np.mean(n_ >= ts)) for n_ in N]
                        sc = [float(np.mean(c_ < ts)) for c_ in C]
                        i, j = int(np.argmax(sn)), int(np.argmax(sc))
                        worst = sn[i] + sc[j]
                        wp = (tls[i]['name'], tls[j]['name'])
                        seo = float(np.hypot(se(sn[i], len(N[i])), se(sc[j], len(C[j]))))
                        above = m1 > m0
                        words_.setdefault((st, a), []).append((above and worst <= O_MARK, worst))
                        line = st == 'as DR4' and a == 1.0
                        out(f'  {st:<11} H0 {h} r {r} {dn} law {a:g}: medians H_N {m0:+.2f}, '
                            f'H_CT {m1:+.2f} ({"above" if above else "NOT ABOVE"}); t* {ts:+.2f}; '
                            f'o centre {oc:.4f}; o {worst:.4f} +- {seo:.4f} (H_N {wp[0]} {sn[i]:.4f}'
                            f' / H_CT {wp[1]} {sc[j]:.4f})'
                            + ('' if line else (DESC if st == 'as DR4' else DESC_P)))
    for (st, a), v in words_.items():
        w = 'RESOLVING' if all(ok for ok, _ in v) else 'NOT RESOLVING'
        lo, hi = min(o for _, o in v), max(o for _, o in v)
        near = NEAR_G1[0] <= hi <= NEAR_G1[1]
        SUMM[('G1', st, a)] = (w, lo, hi, near)
        line = st == 'as DR4' and a == 1.0
        out(f'  G1 {st}, law {a:g}: {w} (o {lo:.4f} to {hi:.4f}; the deciding o is the largest)'
            + (' NEAR THE MARK' if near else '')
            + (' [THE LINE]' + failed_remark() if line else (DESC if st == 'as DR4' else DESC_P)))
    out('')


def mock_words(cfg, REF, MOCK, st, sh, sr, d, a, tl):
    """per read (unit) of the mock real skies of unit (sh, sr): the word, the
    p values, T, T_q, T_4 (and the close-bin edges in the sky's own unit)"""
    tls = truths_for(cfg, st, tl)
    reads = ([(h, r) for h in cfg['hs'] for r in cfg['rs']] if cfg['mock_reads'] == 'all'
             else [(sh, sr)])
    outd = {}
    for (h, r) in reads:
        if (h, r) == (sh, sr):
            x = REF[(h, r)][(st, d, a, 0)]
        else:
            x = MOCK[(h, r)][(sh, sr, st, d, a)]
        N = [REF[(h, r)][(st, d, 0.0, it)]['T'] for it in range(len(tls))]
        Ca = [b for b in cfg['truth_amps'] if b != 0.0]
        C = [REF[(h, r)][(st, d, b, it)]['T'] for b in Ca for it in range(len(tls))]
        self_in = None
        if (h, r) == (sh, sr):
            self_in = ('N', 0) if a == 0.0 else ('CT', Ca.index(a)*len(tls))
        pN, pL, w = words(x['T'], N, C, self_in=self_in)
        outd[(h, r)] = dict(w=w, T=x['T'], Tq=x['Tq'], T4=x['T4'], pN=pN, pL=pL,
                            edges=(x if 'e_fpm_top' in x else None))
    return outd


WORDS4 = ('LIKE NEWTON', 'LIKE THE LAW', 'LIKE NEITHER', 'UNDECIDED')


def g2_block(cfg, REF, MOCK, tl, SUMM):
    nr = (len(cfg['hs'])*len(cfg['rs'])) if cfg['mock_reads'] == 'all' else 1
    out(f'LINE G2 (the reach), setting as DR4, mock real skies of the units with r nested, in '
        f'each of the {nr} reads; beside, as description: T >= {T_TIER:g}, one read only (the '
        "sky's own unit), the law at 0.8, wrong words, the close-bin noise edges, the two other "
        'settings, mock real skies of the units with r 0 and r 1')
    reach = {}
    for st in cfg['settings']:
        for sr in cfg['mock_src_r']:
            for sh in cfg['hs']:
                for d, dn, _, _ in DIRS:
                    for a in cfg['truth_amps']:
                        wd = mock_words(cfg, REF, MOCK, st, sh, sr, d, a, tl)
                        allw = list(wd.values())
                        own = wd[(sh, sr)]
                        line = st == 'as DR4' and sr == 'n' and a in (0.0, 1.0)
                        mark = '' if line else (DESC if st == 'as DR4' else DESC_P)
                        key = (st, sr, sh, d, a)
                        if a == 0.0:
                            lim = np.all([(v['w'] == 'LIKE NEWTON') & (-v['T'] >= T_LIM)
                                          for v in allw], axis=0)
                            lim1 = (own['w'] == 'LIKE NEWTON') & (-own['T'] >= T_LIM)
                            anyl = np.any([v['w'] == 'LIKE THE LAW' for v in allw], axis=0)
                            reach[key] = dict(lim=float(lim.mean()), lim1=float(lim1.mean()),
                                              wrong=float(anyl.mean()))
                            nsk = len(lim)
                            out(f'  {st:<11} r_draw {sr} H0 {sh} {dn} H_N: LIMIT (in each of '
                                f'{len(allw)} reads) {lim.mean():.3f} +- {se(lim.mean(), nsk):.3f}'
                                + (failed_remark() if line else '') + mark)
                            out(f'    one read only (own unit) {lim1.mean():.3f} +- '
                                f'{se(lim1.mean(), nsk):.3f}; LIKE THE LAW in any read '
                                f'{anyl.mean():.3f} +- {se(anyl.mean(), nsk):.3f} (wrong word); '
                                'words in the own unit: '
                                + ', '.join(f'{k} {np.mean(own["w"] == k):.3f}' for k in WORDS4)
                                + (DESC if st == 'as DR4' else DESC_P))
                        else:
                            def det(tt, vs):
                                return np.all([(v['w'] == 'LIKE THE LAW') & (v['T'] >= tt)
                                               & np.all(v['Tq'] > 0, axis=1) & (v['T4'] > 0)
                                               for v in vs], axis=0)
                            d25, d10 = det(T_DET, allw), det(T_TIER, allw)
                            one25, one10 = det(T_DET, [own]), det(T_TIER, [own])
                            anyn = np.any([v['w'] == 'LIKE NEWTON' for v in allw], axis=0)
                            reach[key] = dict(det=float(d25.mean()), det10=float(d10.mean()),
                                              det1=float(one25.mean()), det1_10=float(one10.mean()),
                                              wrong=float(anyn.mean()))
                            nsk = len(d25)
                            out(f'  {st:<11} r_draw {sr} H0 {sh} {dn} H_CT {a:g}: DETECTION (in each '
                                f'of {len(allw)} reads) {d25.mean():.3f} +- {se(d25.mean(), nsk):.3f}'
                                + (failed_remark() if line else '') + mark)
                            out(f'    with T >= {T_TIER:g} {d10.mean():.3f} +- {se(d10.mean(), nsk):.3f}; '
                                f'one read only (own unit) {one25.mean():.3f} +- '
                                f'{se(one25.mean(), nsk):.3f}, with T >= {T_TIER:g} {one10.mean():.3f} '
                                f'+- {se(one10.mean(), nsk):.3f}; LIKE NEWTON in any read '
                                f'{anyn.mean():.3f} +- {se(anyn.mean(), nsk):.3f} (wrong word); words '
                                'in the own unit: ' + ', '.join(f'{k} {np.mean(own["w"] == k):.3f}'
                                                         for k in WORDS4)
                                + (DESC if st == 'as DR4' else DESC_P))
                        e = own['edges']
                        if e is not None:
                            ft = (e['e_fpm_top'] > EDGE_SHARE).any(axis=1)
                            wt = e['e_ws_top'] > EDGE_SHARE
                            co = (e['e_corner'] > EDGE_SHARE).any(axis=1)
                            flag = ft | wt | co
                            reach[key]['edge'] = float(flag.mean())
                            out(f'    close-bin noise edges in the own unit: share of skies with more '
                                f'than {EDGE_SHARE} of a clean stratum\'s posterior on the highest '
                                f'noise factor, the highest second width or the corner of least '
                                f'noise {flag.mean():.3f} +- {se(flag.mean(), len(flag)):.3f} '
                                f'(highest factor {ft.mean():.3f}, highest width {wt.mean():.3f}, '
                                f'corner {co.mean():.3f}){DESC}')
    out('')
    # words per setting and mock source: REACHED over both boost tables and directions
    for st in cfg['settings']:
        for sr in cfg['mock_src_r']:
            ks = [(st, sr, sh, d) for sh in cfg['hs'] for d in (0, 1)]
            line = st == 'as DR4' and sr == 'n'
            mark = ' [THE LINE]' if line else (DESC if st == 'as DR4' else DESC_P)

            def rng_(field, a):
                v = [reach[k + (a,)][field] for k in ks]
                return min(v), max(v), all(x >= REACH_MARK for x in v)
            for nm, field, a in (('limit', 'lim', 0.0), ('detection', 'det', 1.0),
                                 (f'detection with T >= {T_TIER:g}', 'det10', 1.0),
                                 ('limit, one read only', 'lim1', 0.0),
                                 ('detection, one read only', 'det1', 1.0),
                                 ('law at 0.8 as the sky: detection', 'det', 0.8),
                                 ('law at 0.8 as the sky: detection, one read only', 'det1', 0.8)):
                if a not in cfg['truth_amps']:
                    continue
                lo, hi, ok = rng_(field, a)
                near = NEAR_G2[0] <= lo <= NEAR_G2[1]
                SUMM[('G2', st, sr, nm)] = ('REACHED' if ok else 'NOT REACHED', lo, hi, near)
                is_line = line and nm in ('limit', 'detection')
                out(f'  G2 {st}, mock real skies of r {sr}: {nm} '
                    f'{"REACHED" if ok else "NOT REACHED"} ({lo:.3f} to {hi:.3f}; the deciding '
                    'share is the smallest)' + (' NEAR THE MARK' if near else '')
                    + (mark + failed_remark() if is_line else (DESC if st == 'as DR4' else DESC_P)))
            for nm, field, a in (('wrong word (H_N skies with LIKE THE LAW in any read)', 'wrong', 0.0),
                                 ('wrong word (H_CT 1 skies with LIKE NEWTON in any read)', 'wrong', 1.0)):
                lo, hi, _ = rng_(field, a)
                SUMM[('G2', st, sr, nm)] = (None, lo, hi, False)
                out(f'  {st}, mock real skies of r {sr}: {nm} {lo:.3f} to {hi:.3f}'
                    + (DESC if st == 'as DR4' else DESC_P))
            if all('edge' in reach[k + (a,)] for k in ks for a in (0.0, 1.0)):
                v = [reach[k + (a,)]['edge'] for k in ks for a in cfg['truth_amps']
                     if 'edge' in reach[k + (a,)]]
                SUMM[('G2', st, sr, 'edges')] = (None, min(v), max(v), False)
                out(f'  {st}, mock real skies of r {sr}: close-bin noise edges, share of skies '
                    f'flagged {min(v):.3f} to {max(v):.3f}{DESC}')
    out('')


def summary_block(cfg, SUMM):
    fr = failed_remark()
    out('SUMMARY' + fr)
    nm_ = ' NEAR THE MARK'
    if ('G1', 'as DR4', 1.0) in SUMM:
        w, lo, hi, near = SUMM[('G1', 'as DR4', 1.0)]
        out(f'  G1 (as DR4): {w} (o {lo:.4f} to {hi:.4f}){nm_ if near else ""}{fr}')
    for nm in ('limit', 'detection'):
        k = ('G2', 'as DR4', 'n', nm)
        if k in SUMM:
            w, lo, hi, near = SUMM[k]
            out(f'  G2 (as DR4) {nm}: {w} (shares {lo:.3f} to {hi:.3f}){nm_ if near else ""}{fr}')
    for nm in (f'detection with T >= {T_TIER:g}', 'limit, one read only',
               'detection, one read only', 'law at 0.8 as the sky: detection',
               'law at 0.8 as the sky: detection, one read only'):
        k = ('G2', 'as DR4', 'n', nm)
        if k in SUMM:
            w, lo, hi, near = SUMM[k]
            out(f'  G2 (as DR4) {nm}: {w} (shares {lo:.3f} to {hi:.3f}){DESC}')
    if ('G1', 'as DR4', 0.8) in SUMM:
        w, lo, hi, near = SUMM[('G1', 'as DR4', 0.8)]
        out(f'  G1 (as DR4) with the law at 0.8: {w} (o {lo:.4f} to {hi:.4f}){DESC}')
    k = ('G2', 'as DR4', 'n', 'edges')
    if k in SUMM:
        out(f'  edge rule on the skies of the lines: fires in {SUMM[k][1]:.3f} to {SUMM[k][2]:.3f}'
            + DESC)
    for en, _, _ in EDGES:
        if ('EDGE', en) in SUMM:
            out(f'  edge rule, truth at the edge "{en}": fires in {SUMM[("EDGE", en)][1]:.3f} to '
                f'{SUMM[("EDGE", en)][2]:.3f}' + DESC)
    out('')


def amp0_check(cfg):
    """for each weight, r and population: the amplitude-0 log-probabilities of
    the two boost tables are equal bit for bit (NaN equal to NaN)"""
    if len(cfg['hs']) != 2:
        return
    bad, n = [], 0
    for w in cfg['weights']:
        for r in (['n'] if cfg['alias_r'] else cfg['rs']):
            for p in POPS6:
                tags = [tag_of(cfg, h, w, r, p) for h in cfg['hs']]
                arr = []
                for t in tags:
                    f = G2.files31(t, 'BE', 'data', seed=p)
                    with np.load(os.path.join(ROOT, f['t9i']), allow_pickle=True) as z:
                        i0 = [i for i, x in enumerate(z['A_FINE']) if float(x) == 0.0]
                    arr.append((np.load(os.path.join(ROOT, f['l9i']), mmap_mode='r'), i0))
                same = all(len(x[1]) == 1 for x in arr)
                if same:
                    for q in ALLQ:
                        same &= np.array_equal(np.asarray(arr[0][0][arr[0][1][0], q]),
                                               np.asarray(arr[1][0][arr[1][1][0], q]),
                                               equal_nan=True)
                n += 1
                if not same:
                    bad.append(f'{tags[0]} / {tags[1]}')
                del arr
    check('amp0-boost', not bad, f'the amplitude-0 log-probabilities of the two boost tables equal '
          f'bit for bit for each weight, r and population: {n - len(bad)} of {n}'
          + (f'; differ: {bad[:4]}' if bad else ''))


def reduced_lines(cfg, REF, tl):
    """the central lines in the format of calcs/dr4_wb1_power.py (L1 line and
    the reach block), per boost table, for the identity of the trial"""
    got = {}
    for h in cfg['hs']:
        r = 'n'
        L = []
        for st in cfg['settings']:
            for d, dn, _, _ in DIRS:
                N = [REF[(h, r)][(st, d, 0.0, it)]['T'] for it in range(len(tl))]
                C = [REF[(h, r)][(st, d, 1.0, it)]['T'] for it in range(len(tl))]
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
                L.append(f'  {st:<11} {dn}: central medians H_N {m0:+.2f}, H_CT {m1:+.2f} '
                         f'({"above" if above else "NOT ABOVE"}); t* {ts:+.2f}; o centre {oc:.4f}; '
                         f'o worst {worst:.4f} (H_N {wpair[0]} / H_CT {wpair[1]})')
                xc = REF[(h, r)][(st, d, 1.0, 0)]
                pN, pL, w = words(xc['T'], N, C, self_in=('CT', 0))
                law = w == 'LIKE THE LAW'
                t25 = xc['T'] >= T_DET
                tq = np.all(xc['Tq'] > 0, axis=1)
                t4 = xc['T4'] > 0
                det = law & t25 & tq & t4
                xn = REF[(h, r)][(st, d, 0.0, 0)]
                pN2, pL2, w2 = words(xn['T'], N, C, self_in=('N', 0))
                newt = w2 == 'LIKE NEWTON'
                lim = newt & (-xn['T'] >= T_LIM)
                L.append(f'    reach H_CT central: LIKE THE LAW {law.mean():.3f}; and T >= {T_DET:g} '
                         f'{(law & t25).mean():.3f}; and T_q > 0 in Q1-Q3 {(law & t25 & tq).mean():.3f}; '
                         f'and T_4 > 0 = DETECTION {det.mean():.3f} -> '
                         f'{"meets" if det.mean() >= REACH_MARK else "FAILS"} {REACH_MARK}')
                L.append(f'    reach H_N central: LIKE NEWTON {newt.mean():.3f}; and -T >= {T_LIM:g} = '
                         f'LIMIT {lim.mean():.3f} -> {"meets" if lim.mean() >= REACH_MARK else "FAILS"} '
                         f'{REACH_MARK}; words of the H_N central skies: ' + ', '.join(
                             f'{k} {np.mean(w2 == k):.3f}' for k in ('LIKE NEWTON', 'LIKE THE LAW',
                                                                    'LIKE NEITHER', 'UNDECIDED')))
                L.append('    words of the H_CT central skies: ' + ', '.join(
                    f'{k} {np.mean(w == k):.3f}' for k in ('LIKE NEWTON', 'LIKE THE LAW',
                                                          'LIKE NEITHER', 'UNDECIDED')))
        got[h] = L
    return got


def first_read_lines(path):
    """the same lines of the reduced read, per boost table"""
    txt = io.open(path, encoding='utf-8').read().split('\n')
    got, cur = {}, None
    for l in txt:
        m = re.match(r'^LINE L1 \(the power mark\) and REACH, part boost table h(\d+)', l)
        if m:
            cur = int(m.group(1))
            got[cur] = []
            continue
        if cur is None:
            continue
        if l.startswith('  L1 part') or l.startswith('  HALF') or l == '':
            if l.startswith('  L1 part'):
                cur = None
            continue
        if (l.startswith('  as EDR3 ') or l.startswith('  pessimistic ')
                or l.startswith('    reach ') or l.startswith('    words of the H_CT')):
            got[cur].append(l)
    return got


# ------------------------------------------------------------ the data
def edr3_real():
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    _, H0q = R.boot_hists(pp, 1, list(ALLQ), identity=True)
    return {q: np.asarray(H0q[q][0], float)[None, :] for q in ALLQ}


def header(cfg, mode_txt):
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f'WB1, THE READ OF THE FORECAST IN THE FULL CONFIGURATION. Script '
        f'calcs/dr4_wb1_power_full.py, mode {mode_txt}, configuration {cfg["name"]}. Machine '
        f'clock {stamp}. Forecast on mock skies; no data read; no DR4 file; no GPU; moves no '
        'credence.')
    if cfg['alias_r']:
        out('TEST OF THE MACHINERY: the three r are ALIASED to one table set (the nested tables '
            'of the first candidate list); every number below MEANS NOTHING.')
    out(f'Configuration: list {cfg["list"]}; H0 tables {list(cfg["hs"])}; r {list(cfg["rs"])}'
        + (' (aliased to one table set)' if cfg['alias_r'] else '')
        + f'; weights {list(cfg["weights"])}; amplitude nodes {list(cfg["amps"])}; companion '
        f'grid {sorted(cfg["fcgrid"])} (order of the wrapper as committed at 7ba80de); noise '
        f'factors {list(cfg["fpmgrid"])}; deltas {list(cfg["deltas"])}; settings '
        f'{list(cfg["settings"])} (truths: '
        + ', '.join(f'{k} {v}' for k, v in cfg['setting_truths'].items()) + '); mock real '
        f'skies: the central reference skies of the units with r {list(cfg["mock_src_r"])}, '
        f'read in {"every unit" if cfg["mock_reads"] == "all" else "their own unit"}; '
        f'T_close and T_wide {"computed" if cfg["tcw"] else "not computed"}; SEED0 {SEED0}'
        + (' (environment WB1_FULL_SEED)' if SEED0 != SEED_DEFAULT else '') + '; edge trial '
        f'seeds SEED0 + {EDGE_OFFSET:,} + 1e6 x boost table + 1e4 x direction + 10 x edge.')


def fc_order_check(cfg):
    """the wrapper in the working tree is the file committed at 7ba80de (git
    hash-object against git rev-parse, so that git handles line endings); the
    order of the fine companion grid as written in it"""
    try:
        a = subprocess.run(['git', 'hash-object', 'calcs/dr4_wb1_run.py'], cwd=ROOT,
                           capture_output=True, text=True, timeout=60)
        b = subprocess.run(['git', 'rev-parse', '7ba80de:calcs/dr4_wb1_run.py'], cwd=ROOT,
                           capture_output=True, text=True, timeout=60)
        ha, hb = a.stdout.strip(), b.stdout.strip()
        ok = a.returncode == 0 and b.returncode == 0 and len(ha) == 40 and ha == hb
        txt = f'git hash-object {ha or "(none)"}; 7ba80de {hb or "(none)"}'
    except Exception as ex:                   # git not runnable: a counted failure
        ok, txt = False, f'git could not be run ({type(ex).__name__})'
    check('wrapper-7ba80de', ok, f'calcs/dr4_wb1_run.py is the file committed at 7ba80de: {txt}')
    if cfg['fcgrid'] != FC_FINE:
        return
    txt = io.open(WRAPPER, encoding='utf-8').read()
    m = re.search(r'FC_FINE = \("FCOMP_GRID = np\.array\(\[([^\]]*)\]\)', txt.replace('"\n           "', ''))
    got = tuple(float(x) for x in m.group(1).split(',')) if m else None
    check('fc-order', got is not None and np.allclose(got, FC_FINE, atol=1e-12, rtol=0),
          f'companion nodes in the order of calcs/dr4_wb1_run.py {got}; here {list(FC_FINE)}')


def prolog(cfg):
    Hreal = edr3_real()
    nodes = edr3_nodes(cfg, Hreal)
    if 'as DR4' in cfg['settings']:
        asdr4_check(cfg)
    fc_order_check(cfg)
    pairs, lp = sector_pairs(list(cfg['fcgrid']), cfg['deltas'])
    out('COMPANION SECTOR of the read: ' + ', '.join(
        f'({cfg["fcgrid"][i]:g}, {cfg["fcgrid"][j]:g}) {np.exp(l):.4f}'
        for (i, j), l in zip(pairs, lp)))
    tl, notes = truths_of(cfg)
    out('TRUTHS: ' + '; '.join(t['name'] for t in tl) + (' (' + '; '.join(notes) + ')' if notes else ''))
    for st in cfg['settings']:
        for a in cfg['truth_amps']:
            nd, nn = setting_nodes(cfg, nodes, st, a)
            out(f"  setting {st}, amplitude {a:g}: FF {nd['ff']}, KW {nd['kw']}, WS "
                f"{WS_GRID[nd['ws']]:g}; " + ', '.join(
                    f"Q{q + 1} FPM {cfg['fpmgrid'][nd['node'][q][0]]:g} SQ {nd['node'][q][1]}"
                    for q in ALLQ) + (' [' + '; '.join(nn) + ']' if nn else ''))
    out('')
    return nodes, pairs, lp, tl


def run_inmemory(cfg, mode_txt, nsky, first=None):
    header(cfg, mode_txt)
    out(f'NSKY {nsky} per truth, direction, setting and unit')
    out('')
    nodes, pairs, lp, tl = prolog(cfg)
    if first is not None:
        for h in cfg['hs']:
            for w in cfg['weights']:
                for p in POPS6:
                    gate_first(tag_of(cfg, h, w, 'n', p), first)
    amp0_check(cfg)
    REF, CNT = {}, {}
    for h in cfg['hs']:
        for r in cfg['rs']:
            halves, cq = unit_tables(cfg, h, r)
            out(f'UNIT H0 {h} r {r}: pairs per stratum and bin '
                + '; '.join(f'Q{q + 1} {cq[q].tolist()}' for q in ALLQ))
            REF[(h, r)], c = run_ref(cfg, h, r, nodes, nsky, pairs, lp,
                                     keep_counts=r in cfg['mock_src_r'])
            if r in cfg['mock_src_r']:
                CNT[(h, r)] = c
    MOCK = {}
    if cfg['mock_reads'] == 'all':
        for h in cfg['hs']:
            for r in cfg['rs']:
                MOCK[(h, r)] = read_mocks(cfg, h, r, CNT, pairs, lp)
    check('draws', not any(n.startswith('draw-') for n, _ in CHECKS),
          'every drawn cell sums to 1 (1e-9) per stratum and bin; pairs as the counts; none lost')
    out('')
    mock_checks(cfg, REF, MOCK, tl)
    out('')
    SUMM = {}
    g1_block(cfg, REF, tl, SUMM)
    g2_block(cfg, REF, MOCK, tl, SUMM)
    edge_block(cfg, REF, SUMM)
    if first is not None:
        mine = reduced_lines(cfg, REF, tl)
        ref = first_read_lines(first)
        for h in cfg['hs']:
            a, b = ref.get(h, []), mine[h]
            bad = [k for k in range(max(len(a), len(b)))
                   if k >= len(a) or k >= len(b) or a[k] != b[k]]
            check(f'ID-reduced-h{h}', not bad and len(a) > 0,
                  f'the central lines of {rel(first)} for boost table h{h} (settings as EDR3 and '
                  f'pessimistic: medians, t*, o, the reach shares and words; {len(a)} lines) '
                  f'against this reader ({len(b)} lines): '
                  + ('every line identical' if not bad else
                     f'{len(bad)} differ, first: {a[bad[0]] if bad[0] < len(a) else None!r} vs '
                     f'{b[bad[0]] if bad[0] < len(b) else None!r}'))
        out('')
    summary_block(cfg, SUMM)


def finish():
    npass = sum(ok for _, ok in CHECKS)
    out(f'checks: {npass} of {len(CHECKS)} PASS' + ('' if npass == len(CHECKS) else
                                                    ' (failed: ' + ', '.join(
                                                        n for n, ok in CHECKS if not ok) + ')'))
    out(f'run time {time.time() - T0:.0f} s')
    out('Forecast on mock skies; no data read; moves no credence.')
    with io.open(OUTP, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(LINES) + '\n')


# ------------------------------------------------------------ shapes
def shapes_mode():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f'WB1 FULL READER, SHAPES. Machine clock {stamp}. The loader on the single-node table '
        f'of the timed run {N08} (no statistic printed), then timing on SYNTHETIC tables of the '
        'full shape (random probabilities). No table of the h set is opened.')
    f = G2.files31(N08, 'BE', 'data', seed=31)
    with np.load(f['t9i'], allow_pickle=True) as z:
        info = {k: tuple(z[k].shape) for k in z.files}
        ag, fpm = [float(x) for x in z['A_FINE']], [float(x) for x in z['FPM']]
        nfc = len(z['LNPI'])
    out(f'  {N08}: arrays {info}; amplitude nodes {ag}; noise factors {fpm}; companion nodes '
        f'{nfc}')
    t = load_run(N08, 31, 0.15, (0.8,), FC_FINE, tuple(fpm))
    prob_check('probs-n08')
    dm = t['dims']
    dev = 0.0
    for q in ALLQ:
        M, SK = t['T'][q]
        ps = np.exp(M).reshape(M.shape[0], dm['nb'], -1).sum(axis=2)
        dev = max(dev, float(np.max(np.abs(ps[~SK] - 1.0))))
    check('n08-shapes', dm['sh'][1] == 12 and dm['nb'] == 4 and dm['nc'] == 120,
          f'loader shapes (A, FC, FF, FPM, KW, SQ, WS) {dm["sh"]}, bins {dm["nb"]} x cells '
          f'{dm["nc"]}; skipped (row, bin) entries {sum(int(t["T"][q][1].sum()) for q in ALLQ)}')
    check('n08-sums', dev <= 1e-9, f'probabilities per row, stratum and bin sum to 1: largest '
          f'|sum - 1| {dev:.2e}')
    check('n08-fpm-grid', tuple(fpm) == FPM_FULL,
          f'the timed run stores noise factors {fpm}; the full configuration needs '
          f'{list(FPM_FULL)} (the timed run predates the switch WB1_FPMLOW / WB1_FPMX of the h '
          'ids, so a FAIL here is expected and says only that this table is not of the h set)')
    rows = 3*12*2*10*4*4*4
    out(f'  full shape per half table and stratum: {rows} rows x 480 cells = '
        f'{rows*480*8/1e6:.0f} MB; per half table {4*rows*480*8/1e9:.2f} GB; per population file '
        f'(lpp) the same; 108 files {108*4*rows*480*8/1e9:.0f} GB')
    del t
    gc.collect()
    rng = np.random.default_rng(1)
    sh = (3, 12, 2, 10, 4, 4, 4)

    def synth():
        T = {}
        for q in ALLQ:
            x = rng.gamma(1.0, 1.0, size=(int(np.prod(sh)), 4, 120))
            x /= x.sum(axis=2, keepdims=True)
            T[q] = (np.log(x).reshape(-1, 480), np.zeros((int(np.prod(sh)), 4), bool))
        return dict(T=T, dims=dict(sh=sh, nb=4, nc=120, nv=20, ng=6),
                    LNPI=np.zeros(12), D2=None, fpm=FPM_FULL)
    tabs = [synth() for _ in range(3)]
    pairs, lp = sector_pairs(list(FC_FINE), (-M_DELTA, 0.0, M_DELTA))
    cq = {q: np.array([9000, 2000, 900, 150]) for q in ALLQ}
    tr = dict(a=1, ic=2, iw=2, ff=0, kw=2, ws=1, node={q: (1, 0) for q in ALLQ})
    nb = 100
    t1 = time.time()
    H, _, _, _ = draw_truth(tabs[1], tr, cq, 5, nb)
    td = (time.time() - t1)/nb
    t1 = time.time()
    read_sky_set(H, tabs, pairs, lp)
    tr_ = (time.time() - t1)/nb
    t1 = time.time()
    read_sky_set(H, tabs, pairs, lp, edges=True)
    te = (time.time() - t1)/nb
    t1 = time.time()
    read_sky_set(H, tabs, pairs, lp, tcw=False)
    tn = (time.time() - t1)/nb
    out(f'  SYNTHETIC full shape, three weights, {len(pairs)} companion pairs: draw {1000*td:.1f} '
        f'ms per sky; read {1000*tr_:.1f} ms per sky; read with the close-bin edges '
        f'{1000*te:.1f} ms per sky; read without T_close and T_wide (the full configuration) '
        f'{1000*tn:.1f} ms per sky')
    finish()


# ------------------------------------------------------------ gate test
def gatetest_mode():
    out(f'WB1 FULL READER, GATE TEST on a synthetic queue log ({rel(GATE_LOG)}); no queue log of '
        'the project is read.')
    ok = gate_full_log(CFG_FULL, log=GATE_LOG, stop=False)
    out(f'  the gate {"OPENS" if ok else "STAYS SHUT"}')
    finish()


# ------------------------------------------------------------ full (units)
def full_unit():
    cfg = CFG_FULL
    gate_full_log(cfg)
    os.makedirs(WORKDIR, exist_ok=True)
    header(cfg, f'full {FULL_STEP} H0 {FULL_H} r {FULL_R}')
    nodes, pairs, lp, tl = prolog(cfg)
    h, r = FULL_H, FULL_R
    if FULL_STEP == 'ref':
        p = os.path.join(WORKDIR, f'ref_h{h}_r{r}.pkl')
        if os.path.exists(p):
            sys.exit(f'dr4_wb1_power_full: {rel(p)} exists; not overwritten')
        halves, cq = unit_tables(cfg, h, r)
        out(f'UNIT H0 {h} r {r}: pairs per stratum and bin '
            + '; '.join(f'Q{q + 1} {cq[q].tolist()}' for q in ALLQ))
        res, cnt = run_ref(cfg, h, r, nodes, cfg['nsky'], pairs, lp,
                           keep_counts=r in cfg['mock_src_r'])
        with open(p, 'xb') as fo:
            pickle.dump(dict(res=res, cnt=cnt, checks=CHECKS, lines=LINES), fo)
    else:
        p = os.path.join(WORKDIR, f'mock_h{h}_r{r}.pkl')
        if os.path.exists(p):
            sys.exit(f'dr4_wb1_power_full: {rel(p)} exists; not overwritten')
        cnt = {}
        for hh in cfg['hs']:
            for rr in cfg['mock_src_r']:
                with open(os.path.join(WORKDIR, f'ref_h{hh}_r{rr}.pkl'), 'rb') as fi:
                    cnt[(hh, rr)] = pickle.load(fi)['cnt']
        res = read_mocks(cfg, h, r, cnt, pairs, lp)
        with open(p, 'xb') as fo:
            pickle.dump(dict(res=res, checks=CHECKS, lines=LINES), fo)
    print(f'dr4_wb1_power_full: step {FULL_STEP} of unit H0 {h} r {r} written to {rel(p)}',
          flush=True)


def full_combine():
    cfg = CFG_FULL
    gate_full_log(cfg)
    header(cfg, 'full combine')
    out(f'NSKY {cfg["nsky"]} per truth, direction, setting and unit (fixed). Work files in '
        f'{rel(WORKDIR)}/, never committed.')
    out('')
    REF, MOCK = {}, {}
    for h in cfg['hs']:
        for r in cfg['rs']:
            for step, store in (('ref', REF), ('mock', MOCK)):
                with open(os.path.join(WORKDIR, f'{step}_h{h}_r{r}.pkl'), 'rb') as fi:
                    d = pickle.load(fi)
                store[(h, r)] = d['res']
                for l in d['lines']:
                    if l.startswith(('  unit H0', 'UNIT H0', 'draw-')) or ' FAIL: ' in l:
                        out(f'  [{step} H0 {h} r {r}] ' + l)
                CHECKS.extend((f'{step}-h{h}-r{r}-{n}', ok) for n, ok in d['checks'])
    amp0_check(cfg)
    check('draws', not any('-draw-' in n for n, _ in CHECKS),
          'every drawn cell of every unit sums to 1 (1e-9) per stratum and bin; pairs as the '
          'counts; none lost')
    out('')
    tl, _ = truths_of(cfg)
    mock_checks(cfg, REF, MOCK, tl)
    out('')
    SUMM = {}
    g1_block(cfg, REF, tl, SUMM)
    g2_block(cfg, REF, MOCK, tl, SUMM)
    edge_block(cfg, REF, SUMM)
    summary_block(cfg, SUMM)
    finish()


# ------------------------------------------------------------ main
def main():
    if MODE == 'trial':
        cfg = dict(CFG_DEGEN, list=LISTL)
        first = FIRST[LISTL]
        txt = io.open(first, encoding='utf-8').read()
        nsky = int(re.search(r'^NSKY (\d+) per truth', txt, re.M).group(1))
        ms = re.search(r'SEED0 (\d+);', txt)
        check('first-seed', ms is not None and int(ms.group(1)) == SEED0,
              f'SEED0 of {rel(first)} {ms.group(1) if ms else None}; here {SEED0}')
        run_inmemory(cfg, 'trial', nsky, first=first)
        finish()
    elif MODE == 'trialmulti':
        cfg = dict(CFG_FULL, name='trialmulti', list='f', amps=(0.0, 1.0), fcgrid=FC_COARSE,
                   fpmgrid=FPM_EDR3, truth_amps=(0.0, 1.0), asdr4_fpm=(1.2, 1.2, 3.0),
                   alias_r=True, nsky=NSKY_MULTI)
        run_inmemory(cfg, 'trialmulti', NSKY_MULTI)
        finish()
    elif MODE == 'shapes':
        shapes_mode()
    elif MODE == 'gatetest':
        gatetest_mode()
    elif MODE == 'full' and FULL_STEP in ('ref', 'mock'):
        full_unit()
    elif MODE == 'full':
        full_combine()


if __name__ == '__main__':
    main()
