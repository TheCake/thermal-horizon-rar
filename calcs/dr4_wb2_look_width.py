# -*- coding: utf-8 -*-
"""
The look after the stop of WB2 (DR4-WB2-RATES-LOOK.md, dated addition 4, question 8): do mock skies get through the
safety rule (the edge rule) when the width axis is longer as well? Close-pair step of mock skies only, as questions 6 and 7
(calcs/dr4_wb2_look_trial.py, calcs/dr4_wb2_look_rules.py): no wide pair, no reference sky, no word, no letter. Weight held
at 0.20, H0 as the gate's, the six populations, 200 mock skies per registered truth (N, CT1, CT08), k = 0..199, the gate's
seeds (rates_truth, rates_seeds), close bin only.

The grid of this question: seven companion-scale nodes 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0 by six second widths 0, 0.045,
0.1, 0.2, 0.3, 0.45 km/s, joined per population from
  - the stored six-node tables wb1q674w20rnp<P> (scale 0.5 .. 1.4 at the widths 0 .. 0.2),
  - the tables of question 3, wb2xq674w20rnp<P> (scale 2.0, 2.8, 4.0 at the widths 0 .. 0.2),
  - the tables of question 8, wb2yq674w20rnp<P> (calcs/dr4_wb2_look_tables_ws.py; seven scale nodes at the widths
    0.2, 0.3, 0.45): only the widths 0.3 and 0.45 are taken from them. At width 0.2 two sources exist: the stored /
    wb2x one is used and the wb2y one is checked against it (CHECK (c)).

Checks with marks fixed in dated addition 4:
  (c) the wb2y tables' slice at width 0.2 equals the existing tables' slice at 0.2 on the seven scale nodes: largest
      absolute difference of the log-probabilities at most 1e-9, NaN cells the same, in all six tables (every amplitude,
      stratum and cell of the stored arrays).
  (d) on the nine scale nodes and four widths (the tables and posterior of question 6, arm C) this program returns, under
      the registered trigger R0, arm C's per-sky lines of data/dr4_wb2_look_trial.txt, 600 of 600.
Further checks: probabilities of every joined table finite and summing to 1 per row; the seven-by-six tables on the old
sub-grid (seven scale nodes, four widths) equal the nine-by-four tables' slice bit for bit; the gate-1 hashes at start and
end; no file under data/ changed or added before the output; information (no mark): under R1 to R3 the nine-by-four run
against the per-sky lines of question 7's S1.

The four triggers R0 to R3 and the way they are applied are copied from calcs/dr4_wb2_look_rules.py (trig_detail,
half_reads, close_step_all; the width clause reads the highest width node of the grid, here 0.45):
  R0 as registered (edge_clauses_detail: second width above 0.10 on its highest node; spread and scale above 0.5 on an
     end); R1 above 0.5 on the end node, every axis; R2 the end node is the most probable node of its axis (a tie at the
     top fires); R3 above 0.20 on the end node, or the end node is in the joint best node of that half at law 0 or law 1.
  The weight clause is not read (one weight node).
Truths: one joint draw per sky from the real close pairs' posterior on the grid of the run, at the truth's amplitude
(as arm C); close-bin rows from the joined tables of that grid; the fit on the same grid.

THE READING (fixed in dated addition 4): the longer grids meet the completion need of this look under a trigger if at
least 180 of 200 skies go on to be read under each of the three truths. If R0 does, the safety rule needs no change and
that is what is put before the author; if R0 does not and another trigger does, that trigger is put forward with its
shares of stops from question 7 beside it; if none does, that is said. Printed as information for every trigger: the
chance that a fresh gate of 200 skies reaches its line of 160 under each truth (flat prior on the share of read skies:
betabinom.sf(159, 200, read + 1, 200 - read + 1)).

Code reused (copied, not imported, because those programs run at import): from calcs/dr4_wb2_look_rules.py the functions
sha, rp, data_listing, cp95, arith, load_joined (as load_joined94), cut-free run_set (generalized to a grid argument),
trig_detail, half_reads, close_step_all, count, the configuration, data and close-pair checks; from
calcs/dr4_wb2_look_fit.py marginals and logz (with the box and configuration as arguments). The frozen
calcs/dr4_wb2_decide.py is imported and only functions that write no file are called (dr4_wb2_decide.PRINT['quiet']).

Run from the repository root: py -X utf8 calcs/dr4_wb2_look_width.py   (--test n: n skies per truth, nothing written;
without the wb2y tables a test run stops after check (d))
Output: data/dr4_wb2_look_width.txt (refuses to overwrite).
"""
import sys
import os
sys.dont_write_bytecode = True
import csv
import gc
import hashlib
import io
import json
import pickle
import re
import time

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb2_decide.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
T0 = time.time()
TEST = int(sys.argv[sys.argv.index('--test') + 1]) if '--test' in sys.argv else 0

OUT = os.path.join('data', 'dr4_wb2_look_width.txt')
if not TEST and os.path.exists(OUT):
    sys.exit(f'{OUT} exists; nothing is overwritten')

_bad_env = sorted(k for k in os.environ if re.match(r'^(WB1|WB2|T3|S4QG)', k))
if _bad_env:
    sys.exit(f'variables set in the environment: {_bad_env}; stop')


def sha(path):
    h_ = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h_.update(b)
    return h_.hexdigest()


def rp(p_):
    return p_.replace(os.sep, '/')


GATE1 = [os.path.join('data', x) for x in ('dr4_wb2_decide_b1_all.txt', 'dr4_wb2_decide_b1_all.pkl',
                                           'dr4_wb2_gate_B1.txt')]
G1_START = {f: sha(f) for f in GATE1}


def data_listing():
    d = os.path.join(ROOT, 'data')
    return {x: (os.path.getsize(os.path.join(d, x)), os.path.getmtime(os.path.join(d, x)))
            for x in os.listdir(d) if os.path.isfile(os.path.join(d, x))}


DATA0 = data_listing()

import dr4_wb2_decide as D            # noqa: E402
import numpy as np                    # noqa: E402
from scipy.special import logsumexp   # noqa: E402
from scipy.stats import beta as _beta  # noqa: E402
from scipy.stats import betabinom     # noqa: E402

D.PRINT['quiet'] = True
F = D.F
ALLQ, CLEAN = D.ALLQ, D.CLEAN
PROGRAM_SHA = sha(os.path.abspath(__file__))
STAMP = time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())

KW6 = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
KW9 = KW6 + (2.0, 2.8, 4.0)
KW7 = KW9[2:]                                       # 0.5 .. 4.0
WS_Y = (0.2, 0.3, 0.45)                             # the widths of the wb2y tables
W = 0.20
POPS = (31, 202, 404, 101, 303, 505)
TRUTHS = [w_ for w_, _ in D.RATES_TRUTHS]          # N, CT1, CT08
NSKY = TEST or 200
LINE_160 = D.RATES_COMPLETE
LINE_180 = 180
R3_SHARE = 0.20
MARK_C = 1e-9
TRIGS = ('R0', 'R1', 'R2', 'R3')
TRIAL_OUT = os.path.join('data', 'dr4_wb2_look_trial.txt')
RULES_OUT = os.path.join('data', 'dr4_wb2_look_rules.txt')

L, CHK = [], []


def p(s=''):
    s = str(s)
    L.append(s)
    print(s, flush=True)


def chk(name, ok, txt):
    CHK.append((name, bool(ok)))
    p(f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')
    return ok


def cp95(k, n):
    """exact (Clopper-Pearson) 95 per cent interval of a binomial count k of n, as shares"""
    lo = 0.0 if k == 0 else float(_beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(_beta.ppf(0.975, k + 1, n - k))
    return lo, hi


def f3(x):
    return f'{float(x):.3f}'


p('WB2 LOOK, QUESTION 8: A LONGER WIDTH AXIS (SEVEN SCALE NODES BY SIX WIDTHS), THE REAL CLOSE PAIRS AND 600 MOCK SKIES '
  'UNDER FOUR TRIGGERS OF THE EDGE RULE (DR4-WB2-RATES-LOOK.md, dated addition 4)')
p(f'program calcs/dr4_wb2_look_width.py SHA-256 {PROGRAM_SHA}; run started {STAMP}' + (f'; TEST {TEST}' if TEST else ''))
p('gate-1 files at start: ' + '; '.join(f'{rp(f)} {G1_START[f]}' for f in GATE1))
p('close bin only; no real wide pair is read; no reference sky, word or letter is computed; the weight clause is not read '
  '(one weight node). Triggers as in question 7: R0 as registered (edge_clauses_detail); R1 more than 0.5 on the end node, '
  'every axis; R2 the end node is the most probable node of its axis (a tie at the top fires); R3 more than 0.20 on the end '
  'node, or the end node is the axis\'s node in the joint best node (profile_fit) of that half at law 0 or at law 1. The '
  'width clause reads the highest width node of the grid of the run.')

# ------------------------------------------------------------ the registered close-pair result and configuration
B1PKL = os.path.join('data', 'dr4_wb2_decide_b1_all.pkl')
with open(B1PKL, 'rb') as fi:
    B1R = pickle.load(fi)
cfg = D.cfg_of(D.REAL_LIST)
diff_keys = sorted(k for k in set(cfg) | set(B1R['cfg']) if
                   (tuple(cfg[k]) if isinstance(cfg.get(k), (list, tuple)) else cfg.get(k))
                   != (tuple(B1R['cfg'][k]) if isinstance(B1R['cfg'].get(k), (list, tuple)) else B1R['cfg'].get(k)))
WSG = tuple(cfg['wsgrid'])
chk('config', B1R['ok'] and B1R['verdict'] == 'PASS' and not diff_keys and tuple(cfg['kwgrid']) == KW6
    and W in tuple(cfg['weights']) and list(WSG) == sorted(WSG) and abs(WSG[3] - 0.2) < 1e-12
    and abs(WSG[2] - 0.1) < 1e-12 and len(WSG) == 4,
    f'cfg_of({D.REAL_LIST!r}) equals the registered close-pair step\'s on every key (differing: {diff_keys}); scales '
    f'{list(cfg["kwgrid"])}; widths {list(WSG)}; amplitudes {list(cfg["amps"])}; box start ({D.FC_LO0:g}, {D.FC_HI0:g}); '
    f'clean strata {list(CLEAN)}; STOP_KINDS {list(D.STOP_KINDS)}; shares edge {D.EDGE_SHARE} stop {D.STOP_SHARE}')
WS6 = WSG + WS_Y[1:]                                # 0, 0.045, 0.1, 0.2, 0.3, 0.45
h, r = cfg['hs'][0], D.NESTED
box_real = tuple(B1R['box'])
NREAD = len(cfg['amps'])
AMPS_T = list(cfg['truth_amps'])
cfg9 = dict(cfg, weights=(W,), kwgrid=KW9)
cfg76 = dict(cfg, weights=(W,), kwgrid=KW7, wsgrid=WS6)
p(f'grids: nine-by-four (check (d)) scales {list(KW9)} widths {list(WSG)}; seven-by-six (question 8) scales {list(KW7)} '
  f'widths {list(WS6)}; weight {W} held; H0 {h/10:g}; amplitudes read {list(cfg["amps"])}; truths {AMPS_T}')

# ------------------------------------------------------------ arm C's per-sky lines (question 6), question 7's S1 lines
rx_c = re.compile(r'^  C (\S+) (\d+) ')
CLINES = {}
with io.open(TRIAL_OUT, encoding='utf-8') as fi:
    for ln in fi:
        m = rx_c.match(ln)
        if m:
            CLINES[(m.group(1), int(m.group(2)))] = ln.rstrip('\n')
chk('trial-lines', len(CLINES) == 600, f'{rp(TRIAL_OUT)} holds {len(CLINES)} per-sky lines of arm C (needed 600)')
rx_s = re.compile(r'^  S1 (\S+) (\d+) ')
SLINES = {}
Q7 = {}
rx_q7 = re.compile(r"^  (R\d): S1 read (\d+)/(\d+)/(\d+); meets 180: \w+; pooled S2\+S3\+S4 stops by the moved axis's "
                   r"clause (\d+)/(\d+) = ([\d.]+)")
rx_q7s = re.compile(r'^  (R\d) (S[234]) \((\w+)\): .*; pooled (\d+)/(\d+) = ([\d.]+)')
with io.open(RULES_OUT, encoding='utf-8') as fi:
    for ln in fi:
        m = rx_s.match(ln)
        if m:
            SLINES[(m.group(1), int(m.group(2)))] = ln.rstrip('\n')
        m = rx_q7.match(ln)
        if m:
            Q7.setdefault(m.group(1), {})['pool'] = (int(m.group(5)), int(m.group(6)), float(m.group(7)))
            Q7[m.group(1)]['S1'] = (int(m.group(2)), int(m.group(3)), int(m.group(4)))
        m = rx_q7s.match(ln)
        if m:
            Q7.setdefault(m.group(1), {})[m.group(2)] = (int(m.group(4)), int(m.group(5)), float(m.group(6)))
chk('rules-lines', len(SLINES) == 600 and all(len(Q7.get(t, {})) == 5 for t in TRIGS),
    f'{rp(RULES_OUT)} holds {len(SLINES)} per-sky lines of S1 (needed 600) and the shares of stops of S2, S3, S4 and '
    f'pooled for {sorted(Q7)}')

# ------------------------------------------------------------ real close pairs (as dr4_wb2_look_rules.py L192-225)
NPZ = os.path.join('data', 'dr4_wb1_data_B1.npz')
CSV = os.path.join('data', 'dr4_wb1_data_B1_pairs.csv')
STAT = os.path.join('data', 'dr4_wb1_data_B1_status.txt')
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
MAN = os.path.join(ADIR, 'kept_pairs.csv')
with io.open(MAN, encoding='utf-8') as fi:
    _first = fi.readline()
    assert _first.startswith('#'), 'kept_pairs.csv: first line'
    man = [r_['sep_bin'] for r_ in csv.DictReader(fi)]
n_close_man = sum(1 for s in man if s == '0')
with io.open(CSV, encoding='utf-8') as fi:
    rows = list(csv.DictReader(fi))
sb = [r_['sbin'] for r_ in rows]
ok_close = chk('pairs-close-only', len(rows) == n_close_man == 27379 and all(s == '0' for s in sb),
               f'manifest of pull A: {n_close_man} kept pairs in the close bin; the pairs csv holds {len(rows)} rows, all '
               f'of separation bin 0: {all(s == "0" for s in sb)} (needed 27379, all 0)')
if not ok_close:
    sys.exit('not the close bin only; stop before any cell is read')
cells_ = np.array([[int(r_['stratum']), int(r_['sbin']), int(r_['iv']), int(r_['ig'])] for r_ in rows], np.int64)
del rows
rebuilt = np.zeros((4, 4, 20, 6), np.int64)
np.add.at(rebuilt, (cells_[:, 0], cells_[:, 1], cells_[:, 2], cells_[:, 3]), 1)
with np.load(NPZ, allow_pickle=False) as z:
    counts = np.asarray(z['counts']).astype(np.int64)
    meta = json.loads(str(z['meta']))
st_ = dict(l_.split(': ', 1) for l_ in io.open(STAT, encoding='utf-8').read().split('\n')[1:] if ': ' in l_)
nsha, csha = sha(NPZ), sha(CSV)
chk('data-as-b1', st_.get('npz_sha256') == nsha and meta.get('pairs_csv_sha256') == csha == st_.get('pairs_csv_sha256')
    and B1R['inputs'].get('data') == nsha and B1R['inputs'].get('pairs_csv') == csha
    and np.array_equal(rebuilt, counts) and int(counts[:, 1:].sum()) == 0,
    'npz and pairs csv as the status file and the registered close-pair step name them; the pairs rebuild the counts; '
    f'pairs in other bins {int(counts[:, 1:].sum())}')
Hreal = D.H_of(counts, bins=(0,))


# ------------------------------------------------------------ tables
def old_files(p_):
    t = D.tag_of(cfg, h, W, 'n', p_)
    f = D.files_of(cfg, t, p_)
    return t, f['t9i'], f['l9i']


def x_files(p_):
    """the tables of question 3 (dr4_wb2_look_rules.py new_files)"""
    t = f'wb2xq{h}w20rnp{p_}'
    return t, os.path.join('data', f'stage9i_tables_t3{t}_{p_}_BE.npz'), os.path.join('data', f'stage9i_lpp_t3{t}_{p_}_BE.npy')


def y_files(p_):
    """the tables of question 8 (calcs/dr4_wb2_look_tables_ws.py)"""
    t = f'wb2yq{h}w20rnp{p_}'
    return t, os.path.join('data', f'stage9i_tables_t3{t}_{p_}_BE.npz'), os.path.join('data', f'stage9i_lpp_t3{t}_{p_}_BE.npy')


def arith(m):
    """the arithmetic of dr4_wb2_decide.load_run_x (L519-535), verbatim (as dr4_wb2_look_rules.py L240-254)"""
    d = m.shape[:7]
    nb, nc = m.shape[7], m.shape[8]*m.shape[9]
    dims = dict(sh=d, nb=nb, nc=nc, nv=m.shape[8], ng=m.shape[9])
    m = np.ascontiguousarray(m.reshape(-1, nb, nc))
    bad = np.isnan(m)
    assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), 'partial NaN bin'
    sk = bad.all(axis=2)
    if sk.any():
        sys.exit('missing bins (no probabilities); stop')
    m[bad] = 0.0
    ps = np.exp(m).sum(axis=2)
    pb = bool(np.isposinf(m).any() or float(np.max(np.abs(ps - 1.0))) > 1e-9)
    return (m.reshape(m.shape[0], nb*nc), sk), dims, pb


def load_any(p_, grid):
    """the joined table of population p_ on grid '94' (nine scale nodes by four widths: dr4_wb2_look_rules.py load_joined,
    verbatim in its arithmetic) or '76' (seven scale nodes by six widths). Axes of S[i, q]: FC, FF, FPM, KW, SQ, WS, bins,
    NV, NG."""
    _, t9o, l9o = old_files(p_)
    with np.load(t9o, allow_pickle=True) as z:
        ag = [float(x) for x in z['A_FINE']]
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        fpm = tuple(float(x) for x in z['FPM'])
    S = np.load(l9o, mmap_mode='r')
    N = np.load(x_files(p_)[2], mmap_mode='r')
    Y = np.load(y_files(p_)[2], mmap_mode='r') if grid == '76' else None
    src = [ag.index(a) for a in cfg['amps']]
    T, dims, pbad = {}, None, []
    for q in ALLQ:
        if grid == '94':
            m = np.stack([np.concatenate([np.asarray(S[i, q], dtype=float), np.asarray(N[i, q, :, :, :, 1:], dtype=float)],
                                         axis=3) for i in src])
        else:
            m = np.stack([np.concatenate([
                np.concatenate([np.asarray(S[i, q, :, :, :, 2:], dtype=float),
                                np.asarray(N[i, q, :, :, :, 1:], dtype=float)], axis=3),
                np.asarray(Y[i, q, :, :, :, :, :, 1:], dtype=float)], axis=5) for i in src])
        T[q], dims, pb = arith(m)
        if pb:
            pbad.append(q)
        del m
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2, fpm=fpm), pbad


def halves_of(grid):
    out_, cq_ = {}, None
    for g, mem in (('A', F.HALF_A6), ('B', F.HALF_B6)):
        runs = []
        for p_ in mem:
            r_, pb_ = load_any(p_, grid)
            chk(f'probs-{grid}-{p_}', not pb_, f'{"nine-by-four" if grid == "94" else "seven-by-six"} table of population '
                f'{p_}: probabilities finite, summing to 1 per row, stratum and bin (strata failing: {pb_})')
            c_ = {q: np.asarray(r_['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64) for q in ALLQ}
            cq_ = c_ if cq_ is None else cq_
            if not all(np.array_equal(c_[q], cq_[q]) for q in ALLQ):
                sys.exit('pair counts differ between populations; stop')
            runs.append(r_)
        out_[g] = {W: F.avg_runs(runs)}
        del runs
        gc.collect()
    return out_, cq_


INPUTS = []
for p_ in POPS:
    for f_ in old_files(p_)[1:]:
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes')
    for f_ in x_files(p_)[1:]:
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes SHA-256 {sha(f_)}')
HAVE_Y = all(os.path.exists(f_) for p_ in POPS for f_ in y_files(p_)[1:])
if HAVE_Y:
    for p_ in POPS:
        for f_ in y_files(p_)[1:]:
            INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes SHA-256 {sha(f_)}')
elif not TEST:
    sys.exit('the wb2y tables are missing; stop')


# ------------------------------------------------------------ the triggers (copied from dr4_wb2_look_rules.py L374-458)
def trig_detail(trig, post, axes, best):
    """the stop and box clauses of one half under one trigger; post: the edge posterior (laws 0 and 1 averaged);
    best: the joint best nodes at laws 0 and 1 (profile_fit)"""
    reg = D.edge_clauses_detail(post, axes)
    if trig == 'R0':
        return [x for x in reg if x['kind'] != 'w_stop']
    out_ = [x for x in reg if x['kind'] in ('fc_high', 'fc_low')]

    def fires(v, ie, bidx):
        v = np.asarray(v, float)
        if trig == 'R1':
            return v[ie] > D.STOP_SHARE
        if trig == 'R2':
            others = np.delete(v, ie)
            return bool(v[ie] >= others.max())
        if trig == 'R3':
            return v[ie] > R3_SHARE or ie in bidx
        raise ValueError(trig)

    def add(kind, axis, stratum, end, value, share):
        out_.append(dict(kind=kind, text=f'{trig}', axis=axis, stratum=stratum, end=end, value=value, share=float(share)))
    sq_hi = D.ends(axes['sq'])[1]
    for q in CLEAN:
        v = post[f'sq{q}'][0]
        if fires(v, sq_hi, {b['node'][q][1] for b in best}):
            add('sq_stop', 'sq', q, 'high', axes['sq'][sq_hi], v[sq_hi])
    ws_hi = D.ends(axes['ws'])[1]
    v = post['ws'][0]
    if fires(v, ws_hi, {b['ws'] for b in best}):
        add('ws_stop', 'ws', None, 'high', axes['ws'][ws_hi], v[ws_hi])
    lo, hi = D.ends(axes['kw'])
    v = post['kw'][0]
    bk = {b['kw'] for b in best}
    flo, fhi = fires(v, lo, bk), fires(v, hi, bk)
    if flo or fhi:
        if flo and fhi:
            e = 'high' if v[hi] >= v[lo] else 'low'
        else:
            e = 'high' if fhi else 'low'
        ie = hi if e == 'high' else lo
        add('kw_stop', 'kw', None, e, axes['kw'][ie], v[ie])
    return out_


def half_reads(Lw, cfg_, box):
    pairs, lp = D.box_pairs(box, cfg_)
    axes = D.axes_of(cfg_, box)
    ps = [D.amp_posteriors(Lw, pairs, lp, cfg_['amps'].index(a), (0,), D.box_nodes(box, cfg_), axes) for a in (0.0, 1.0)]
    post = {x: 0.5*(ps[0][x] + ps[1][x]) for x in ps[0]}
    return post, axes, pairs


def close_step_all(Hc, fit_halves, cfg_):
    """the close-pair step of one mock sky under the four triggers: status, stop clauses and every clause that fired on
    the start box (dr4_wb2_look_rules.py close_step_all, verbatim)"""
    Lw = {g: [F.per_bin(Hc, fit_halves[g][W], nread=len(cfg_['amps']))] for g in ('A', 'B')}
    box0 = (D.FC_LO0, D.FC_HI0)
    st0 = {}
    for g in ('A', 'B'):
        post, axes, pairs = half_reads(Lw[g], cfg_, box0)
        best = [D.profile_fit(Lw[g], pairs, cfg_['amps'].index(a), (0,), (0,))[1][0] for a in (0.0, 1.0)]
        st0[g] = (post, axes, best)
    grown = {}
    out_ = {}
    for trig in TRIGS:
        detail, kinds = [], set()
        for g in ('A', 'B'):
            fx = trig_detail(trig, *st0[g])
            kinds |= {x['kind'] for x in fx}
            detail.extend(dict(x, half=g) for x in fx)
        status, why = 'read', []
        if kinds & set(D.STOP_KINDS):
            status, why = 'stop', sorted(kinds & set(D.STOP_KINDS))
        elif 'fc_high' in kinds or 'fc_low' in kinds:
            box = (0.0 if 'fc_low' in kinds else D.FC_LO0, 0.45 if 'fc_high' in kinds else D.FC_HI0)
            if box not in grown:          # the grown box's fc clauses do not depend on the trigger
                gk = set()
                for g in ('A', 'B'):
                    post, axes, _ = half_reads(Lw[g], cfg_, box)
                    gk |= {x['kind'] for x in D.edge_clauses_detail(post, axes)}
                grown[box] = gk
            if 'fc_high' in grown[box]:
                status, why = 'stop', ['fc_grown_high']
        out_[trig] = dict(status=status, why=why, kinds=sorted(kinds), sd=[x for x in detail if x['kind'] in why])
    return out_


def run_set(name, post_t, tabs, cfg_, kwv, wsv, cq_):
    """one set (dr4_wb2_look_rules.py run_set with move None, the grid as an argument): per truth, per k, the gate's seed,
    one joint draw from post_t, close-bin rows from tabs, the close-pair step under the four triggers on tabs"""
    res = {}
    for which in TRUTHS:
        a_true, _ = D.rates_truth(which, 0)
        res[which] = []
        for k in range(NSKY):
            _, delta = D.rates_truth(which, k)
            d0 = k % 2
            g0 = D.DIRS[d0][2]
            mseed, _, _, _ = D.rates_seeds(which, k)
            rng = np.random.default_rng(mseed)
            nd = D.draw_joint(post_t[(g0, a_true)], rng, 1)[0]
            tr = dict(a=cfg_['amps'].index(a_true), ic=nd['ic'], iw=D.land(cfg_, nd['ic'], delta), ff=nd['ff'],
                      kw=nd['kw'], ws=nd['ws'], node={q: nd['node'][q] for q in ALLQ})
            c0 = {q: np.array([cq_[q][0], 0, 0, 0], dtype=cq_[q].dtype) for q in ALLQ}
            H, oka = D.draw_rows(tabs[g0][W], tr, c0, rng, 1)
            c = D.counts_of_H(H, 0)
            del H
            Hc = D.H_of(c, bins=(0,))
            ncl = int(c[:, 0].sum())
            del c
            st = close_step_all(Hc, tabs, cfg_)
            res[which].append(dict(which=which, k=k, g0=g0, ok=oka and ncl == int(sum(cq_[q][0] for q in ALLQ)),
                                   kw=kwv[tr['kw']], ws=wsv[tr['ws']], st=st))
        print(f'  set {name} {which}: {NSKY} skies, {time.time() - T0:.0f} s', flush=True)
    return res


def count(R, trig, which, clause=None):
    xs = R[which]
    if clause is None:
        return sum(1 for x in xs if x['st'][trig]['status'] == 'stop')
    return sum(1 for x in xs if clause in x['st'][trig]['why'])


# ------------------------------------------------------------ marginals and summed likelihood (from dr4_wb2_look_fit.py)
def marginals(post, cfg_, box):
    """every marginal of a close_posterior result (summed over its (f_c, weight) keys); dr4_wb2_look_fit.py L314-337"""
    pj = post['pjoint']
    fcs = D.box_nodes(box, cfg_)
    nw = len(cfg_['weights'])
    m = dict(fc=np.zeros(len(fcs)), w=np.zeros(nw), ff=0.0, kw=0.0, ws=0.0)
    for q in ALLQ:
        m[f'fpm{q}'] = 0.0
        m[f'sq{q}'] = 0.0
    for (ic, k), pr in pj.items():
        nd = post['nodes'][(ic, k)]
        P = np.exp(nd['shared'])                                   # (FF, KW, WS)
        P = P/P.sum()
        m['fc'][fcs.index(ic)] += pr
        m['w'][k] += pr
        m['ff'] = m['ff'] + pr*P.sum(axis=(1, 2))
        m['kw'] = m['kw'] + pr*P.sum(axis=(0, 2))
        m['ws'] = m['ws'] + pr*P.sum(axis=(0, 1))
        for q in ALLQ:
            C = np.exp(nd['cond'][q])                              # (FF, FPM, KW, SQ, WS) given (FF, KW, WS)
            J = C*P[:, None, :, None, :]
            m[f'fpm{q}'] = m[f'fpm{q}'] + pr*J.sum(axis=(0, 2, 3, 4))
            m[f'sq{q}'] = m[f'sq{q}'] + pr*J.sum(axis=(0, 1, 2, 4))
    return m


def axis_values(cfg_, box):
    v = dict(fc=[cfg_['fcgrid'][i] for i in D.box_nodes(box, cfg_)], ff=list(D.FF_VALUES),
             kw=list(cfg_['kwgrid']), ws=list(cfg_['wsgrid']))
    for q in ALLQ:
        v[f'fpm{q}'] = list(cfg_['fpmgrid'])
        v[f'sq{q}'] = list(D.SQ_VALUES)
    return v


def logz(Lw1, ai, cfg_, box):
    """the log of the close bin's summed likelihood over (f_c in the box with its prior, FF, KW, WS, each clean stratum's
    FPM and SQ), weight held; and the count of (f_c, FF, KW, WS) at zero likelihood (dr4_wb2_look_fit.py L349-362)"""
    lpri = D.fc_logprior(box, cfg_)
    parts, dead = [], 0
    for ic in D.box_nodes(box, cfg_):
        M = {q: logsumexp(Lw1[q][0, 0, ai][ic], axis=(1, 3)) for q in ALLQ}
        sh = sum(M[q] for q in CLEAN)
        dd = np.zeros(sh.shape, bool)
        for q in ALLQ:
            dd |= ~np.isfinite(M[q])
        dead += int(dd.sum())
        parts.append(float(logsumexp(np.where(dd, -np.inf, sh))) + lpri[ic])
    return float(logsumexp(parts)), dead


NAMES = dict(fc='f_c', ff='far-star', kw='companion scale', ws='second width (km/s)')
for q in ALLQ:
    NAMES[f'fpm{q}'] = f'Q{q + 1} noise factor'
    NAMES[f'sq{q}'] = f'Q{q + 1} spread'


def real_fit(tabs, cfg_, label):
    """the real close pairs on a grid: per half and law the marginals, the joint best node, the summed likelihood; the
    edge posterior (laws 0 and 1 averaged) and what each trigger says"""
    pairs, _ = D.box_pairs(box_real, cfg_)
    res = {}
    for g in ('A', 'B'):
        Lw = [F.per_bin(Hreal, tabs[g][W], nread=NREAD)]
        for a in AMPS_T:
            ai = cfg_['amps'].index(a)
            post = D.close_posterior(Lw, cfg_, ai, box_real, pairs, None)
            _, nd = D.profile_fit(Lw, pairs, ai, (0,), (0,))
            res[(g, a)] = dict(m=marginals(post, cfg_, box_real), best=nd[0], lz=logz(Lw[0], ai, cfg_, box_real))
        post, axes, pr_ = half_reads(Lw, cfg_, box_real)
        best = [D.profile_fit(Lw, pr_, cfg_['amps'].index(a), (0,), (0,))[1][0] for a in (0.0, 1.0)]
        res[(g, 'edge')] = dict(post=post, axes=axes, best=best,
                                trig={t: trig_detail(t, post, axes, best) for t in TRIGS})
        del Lw
        gc.collect()
    return res, pairs


# ============================================================ PART 1: CHECK (c) on the stored arrays
tC = time.time()
if HAVE_Y:
    p('')
    p('CHECK (c): the wb2y tables\' slice at width 0.2 against the existing slice (stored tables at scale 0.5 .. 1.4, wb2x '
      'tables at 2.0 .. 4.0), every amplitude, stratum and cell of the arrays')
    cmax_all, nan_all, meta_ok = 0.0, True, True
    for p_ in POPS:
        _, t9o, l9o = old_files(p_)
        _, t9x, l9x = x_files(p_)
        _, t9y, l9y = y_files(p_)
        S = np.load(l9o, mmap_mode='r')
        N = np.load(l9x, mmap_mode='r')
        Y = np.load(l9y, mmap_mode='r')
        shape_ok = (Y.shape[:5] == S.shape[:5] and Y.shape[5] == 7 and Y.shape[6] == S.shape[6] and Y.shape[7] == 3
                    and Y.shape[8:] == S.shape[8:])
        with np.load(t9o, allow_pickle=True) as zo, np.load(t9y, allow_pickle=True) as zy:
            same_meta = all(np.array_equal(np.asarray(zo[k_]), np.asarray(zy[k_])) for k_ in ('A_FINE', 'LNPI', 'FPM', 'SQ', 'D2'))
        cmax, nan_same, ncell = 0.0, True, 0
        for i in range(S.shape[0]):
            for q in range(S.shape[1]):
                ref = np.concatenate([np.asarray(S[i, q, :, :, :, 2:, :, 3]), np.asarray(N[i, q, :, :, :, 1:, :, 3])], axis=3)
                yy = np.asarray(Y[i, q, :, :, :, :, :, 0])
                nr, ny = np.isnan(ref), np.isnan(yy)
                nan_same &= bool(np.array_equal(nr, ny))
                fin = ~nr & ~ny
                if fin.any():
                    cmax = max(cmax, float(np.max(np.abs(ref[fin] - yy[fin]))))
                ncell += int(ref.size)
                del ref, yy
        p(f'  population {p_}: wb2y shape {tuple(Y.shape)} (ok {shape_ok}); A_FINE, LNPI, FPM, SQ, D2 equal to the stored '
          f'table\'s: {same_meta}; cells compared {ncell}; largest |difference| {cmax:.3e}; NaN cells the same: {nan_same}')
        cmax_all = max(cmax_all, cmax)
        nan_all &= nan_same
        meta_ok &= shape_ok and same_meta
        del S, N, Y
    CHECK_C = chk('(c)', cmax_all <= MARK_C and nan_all and meta_ok,
                  f'wb2y slice at width 0.2 = the existing slice on the seven scale nodes in all six tables: largest '
                  f'|difference| of the log-probabilities {cmax_all:.3e} (mark {MARK_C:g}); NaN cells the same: {nan_all}; '
                  f'shapes and stored axes as expected: {meta_ok}')
    p(f'check (c) time {time.time() - tC:.0f} s')

# ============================================================ PART 2: CHECK (d) on nine scale nodes by four widths
p('')
p(f'CHECK (d): the nine-by-four grid (scales {list(KW9)}, widths {list(WSG)}), truths from its posterior, as arm C of '
  'question 6')
t_ = time.time()
halves94, cq94 = halves_of('94')
chk('tables-counts-94', all(int(cq94[q][0]) == int(counts[q, 0].sum()) for q in ALLQ),
    f'the nine-by-four tables\' close-bin pair counts per stratum equal the data\'s; read in {time.time() - t_:.0f} s')
pairsR, _ = D.box_pairs(box_real, cfg9)
post94 = {}
for g in ('A', 'B'):
    Lw = [F.per_bin(Hreal, halves94[g][W], nread=NREAD)]
    for a in AMPS_T:
        post94[(g, a)] = D.close_posterior(Lw, cfg9, cfg['amps'].index(a), box_real, pairsR, None)
    del Lw
t_ = time.time()
R94 = run_set('d', post94, halves94, cfg9, KW9, WSG, cq94)
t94 = time.time() - t_
n_eq = n_ok = n_eq7 = 0
first_diff = []
for which in TRUTHS:
    for x in R94[which]:
        s0 = x['st']['R0']
        mine = (f'  C {which} {x["k"]} {x["g0"]} kw {x["kw"]:g} ws {x["ws"]:g} {s0["status"]} '
                f'[{",".join(s0["why"])}] [{",".join(s0["kinds"])}]')
        same = mine == CLINES.get((which, x['k']))
        n_eq += same
        n_ok += x['ok']
        if not same and len(first_diff) < 3:
            first_diff.append((mine, CLINES.get((which, x['k']))))
        mine7 = (f'  S1 {which} {x["k"]} {x["g0"]} kw {x["kw"]:g} ws {x["ws"]:g} ' + ' '.join(
            f'{t}:{x["st"][t]["status"]}[{",".join(x["st"][t]["why"])}]' for t in TRIGS))
        n_eq7 += mine7 == SLINES.get((which, x['k']))
NS = len(TRUTHS)*NSKY
CHECK_D = chk('(d)', n_eq == NS and n_ok == NS, f'under R0 the per-sky line (half, truth scale and width, status, stop '
              f'clauses, every clause fired on the start box) equals arm C\'s in {n_eq} of {NS} skies (mark {NS} of {NS}); '
              f'every drawn sky holds the registered close-bin count: {n_ok} of {NS}')
for d_ in first_diff:
    p(f'  DIFFERS: here "{d_[0].strip()}"; arm C "{(d_[1] or "").strip()}"')
read94 = {t: [NSKY - count(R94, t, w_) for w_ in TRUTHS] for t in TRIGS}
p(f'  information: under R0 to R3 the per-sky lines equal question 7\'s S1 lines in {n_eq7} of {NS} skies; skies read '
  + '; '.join(f'{t} {"/".join(map(str, read94[t]))}' for t in TRIGS) + f' (question 7: '
  + '; '.join(f'{t} {"/".join(map(str, Q7[t]["S1"]))}' for t in TRIGS) + f'); run time {t94:.0f} s')
if not TEST:
    chk('d-counts', read94['R0'] == [150, 161, 162] and n_eq7 == NS,
        f'skies read under R0 {"/".join(map(str, read94["R0"]))} (mark 150/161/162, arm C); the lines of R0 to R3 equal '
        f'question 7\'s S1 in {n_eq7} of {NS}')
del R94, post94
gc.collect()

if not HAVE_Y:
    p('')
    p('the wb2y tables are not there: TEST run ends after check (d); nothing written')
    print(f'run time {time.time() - T0:.0f} s')
    sys.exit(0)

# ============================================================ PART 3: the seven-by-six grid
p('')
p(f'THE SEVEN-BY-SIX GRID: scales {list(KW7)} (0.5 .. 1.4 stored, 2.0 .. 4.0 wb2x), widths {list(WS6)} (0 .. 0.2 stored and '
  'wb2x, 0.3 and 0.45 wb2y)')
t_ = time.time()
halves76, cq76 = halves_of('76')
chk('tables-counts-76', all(int(cq76[q][0]) == int(counts[q, 0].sum()) for q in ALLQ),
    f'the seven-by-six tables\' close-bin pair counts per stratum equal the data\'s; read in {time.time() - t_:.0f} s; '
    f'shape per stratum {tuple(halves76["A"][W]["dims"]["sh"])} x {halves76["A"][W]["dims"]["nb"]} bins')
# the old sub-grid: seven scale nodes, four widths, bit for bit against the nine-by-four slice
sub_ok, sub_txt = True, []
for g in ('A', 'B'):
    a76, a94 = halves76[g][W], halves94[g][W]
    for q in ALLQ:
        M7, S7 = a76['T'][q]
        M9, S9 = a94['T'][q]
        sh7, sh9 = a76['dims']['sh'], a94['dims']['sh']
        nbc = a76['dims']['nb']*a76['dims']['nc']
        x7 = M7.reshape(sh7 + (nbc,))[:, :, :, :, :, :, 0:4]
        x9 = M9.reshape(sh9 + (nbc,))[:, :, :, :, 2:9]
        k7 = S7.reshape(sh7 + (a76['dims']['nb'],))[:, :, :, :, :, :, 0:4]
        k9 = S9.reshape(sh9 + (a94['dims']['nb'],))[:, :, :, :, 2:9]
        eq = bool(np.array_equal(x7, x9) and np.array_equal(k7, k9))
        sub_ok &= eq
        if not eq:
            sub_txt.append(f'{g} Q{q + 1} max {float(np.nanmax(np.abs(x7 - x9))):.2e}')
chk('old-subgrid', sub_ok, 'the seven-by-six tables (averaged per half) on the scales 0.5 .. 4.0 and the widths 0 .. 0.2 '
    'equal the nine-by-four tables\' slice bit for bit, every stratum, both halves' + (f' ({sub_txt})' if sub_txt else ''))

# the real close pairs: nine-by-four (summed likelihood only) and seven-by-six
p('')
p(f'THE REAL CLOSE PAIRS on the seven-by-six grid (weight {W} held, box {box_real} as the registered step; close bin only)')
F94, _ = real_fit(halves94, cfg9, '94')
del halves94
gc.collect()
F76, pairs76 = real_fit(halves76, cfg76, '76')
V76 = axis_values(cfg76, box_real)
for g in ('A', 'B'):
    for a in AMPS_T + ['avg01']:
        if a == 'avg01':
            m = {k: 0.5*(np.asarray(F76[(g, 0.0)]['m'][k]) + np.asarray(F76[(g, 1.0)]['m'][k])) for k in F76[(g, 0.0)]['m']}
            lab = 'laws 0 and 1 averaged'
        else:
            m, lab = F76[(g, a)]['m'], f'law {a:g}'
        p('')
        p(f'half {g}, {lab}:')
        for k_ in [k for k in V76 if k != 'w']:
            vals = V76[k_]
            lo, hi = D.ends(vals)
            p(f'  {NAMES[k_]}: ' + ', '.join(f'{v:g}:{f3(x)}' for v, x in zip(vals, m[k_]))
              + f'; ends {vals[lo]:g} {f3(m[k_][lo])} / {vals[hi]:g} {f3(m[k_][hi])}')
        p(f'  end shares: width 0.45 {f3(m["ws"][-1])}, width 0.3 {f3(m["ws"][-2])}, width 0.2 {f3(m["ws"][-3])}; scale 4.0 '
          f'{f3(m["kw"][-1])}, scale 0.5 {f3(m["kw"][0])}')
        if a != 'avg01':
            n0 = F76[(g, a)]['best']
            p(f'  joint best node: f_c {cfg76["fcgrid"][pairs76[n0["p"]][0]]:g}, far-star {D.FF_VALUES[n0["ff"]]:g}, '
              f'companion scale {KW7[n0["kw"]]:g}, second width {WS6[n0["ws"]]:g} km/s; ' + ', '.join(
                  f'Q{q + 1} factor {cfg76["fpmgrid"][n0["node"][q][0]]:g} spread {D.SQ_VALUES[n0["node"][q][1]]:g}'
                  for q in ALLQ))
            dlz = F76[(g, a)]['lz'][0] - F94[(g, a)]['lz'][0]
            p(f'  close-bin log-evidence, seven-by-six minus nine-by-four (weight held): summed likelihood {dlz:+.3f}; flat '
              f'prior on each grid (minus ln(42/36)) {dlz - np.log(42/36):+.3f}; combinations at zero likelihood '
              f'{F94[(g, a)]["lz"][1]} (nine-by-four) / {F76[(g, a)]["lz"][1]} (seven-by-six)')
p('')
p('the four triggers on the real close pairs (edge posterior: laws 0 and 1 averaged, as the rule reads it):')
for g in ('A', 'B'):
    e_ = F76[(g, 'edge')]
    post, best = e_['post'], e_['best']
    p(f'  half {g}: second width ' + '/'.join(f3(x) for x in post['ws'][0]) + '; companion scale '
      + '/'.join(f3(x) for x in post['kw'][0]) + '; ' + '; '.join(
          f'Q{q + 1} spread ' + '/'.join(f3(x) for x in post[f'sq{q}'][0]) for q in CLEAN)
      + '; f_c ' + '/'.join(f3(x) for x in post['fc'][0]))
    p(f'    joint best node at law 0 / law 1: scale {KW7[best[0]["kw"]]:g} / {KW7[best[1]["kw"]]:g}, second width '
      f'{WS6[best[0]["ws"]]:g} / {WS6[best[1]["ws"]]:g}, ' + ', '.join(
          f'Q{q + 1} spread {D.SQ_VALUES[best[0]["node"][q][1]]:g} / {D.SQ_VALUES[best[1]["node"][q][1]]:g}'
          for q in CLEAN))
    for trig in TRIGS:
        fx = [x for x in e_['trig'][trig] if x['kind'] in D.STOP_KINDS]
        bx = [x for x in e_['trig'][trig] if x['kind'] not in D.STOP_KINDS]
        p(f'    {trig}: ' + ('fires: ' + '; '.join(
            f'{x["kind"]} {x["axis"]}{"" if x["stratum"] is None else " Q" + str(x["stratum"] + 1)} {x["end"]} end '
            f'({x["value"]:g}) share {x["share"]:.3f}' for x in fx) if fx else 'no stop clause fires')
          + (('; box clauses ' + ', '.join(f'{x["kind"]} {x["share"]:.3f}' for x in bx)) if bx else ''))
del F94
gc.collect()

# the truths: the seven-by-six posterior
post76 = {}
for g in ('A', 'B'):
    Lw = [F.per_bin(Hreal, halves76[g][W], nread=NREAD)]
    for a in AMPS_T:
        post76[(g, a)] = D.close_posterior(Lw, cfg76, cfg['amps'].index(a), box_real, pairs76, None)
    del Lw
gc.collect()

# ------------------------------------------------------------ the mock skies
p('')
p(f'MOCK SKIES on the seven-by-six grid: {NSKY} per truth, the gate\'s seeds, truths one joint draw from the real close '
  'pairs\' seven-by-six posterior at the truth\'s amplitude; close-bin rows from the seven-by-six tables; read under R0 to R3')
t_ = time.time()
R76 = run_set('76', post76, halves76, cfg76, KW7, WS6, cq76)
t76 = time.time() - t_
n_ok = sum(x['ok'] for w_ in TRUTHS for x in R76[w_])
chk('drawn-76', n_ok == NS, f'every drawn sky holds the registered close-bin count: {n_ok} of {NS}')
p('')
p(f'RESULT: skies that go on to be read, of {NSKY} per truth (exact 95 per cent interval); the chance that a fresh gate of '
  f'200 reaches its line {LINE_160} (betabinom.sf(159, 200, read + 1, 200 - read + 1)); this look\'s line {LINE_180}')
READ = {}
for trig in TRIGS:
    READ[trig] = {}
    parts = []
    for which in TRUTHS:
        n_ = NSKY - count(R76, trig, which)
        READ[trig][which] = n_
        lo, hi = cp95(n_, NSKY)
        pr160 = float(betabinom.sf(159, 200, n_ + 1, NSKY - n_ + 1))
        parts.append(f'{which} {n_} [{lo*NSKY:.1f}, {hi*NSKY:.1f}] P(reach 160) {pr160:.3f}')
    p(f'  {trig}: ' + '; '.join(parts) + f'; at or above {LINE_180} under all three: '
      + ('yes' if all(READ[trig][w_] >= LINE_180*NSKY/200 for w_ in TRUTHS) else 'no'))
p('stops per clause (a sky stopped by two clauses counts under both):')
CLS = ['kw_stop', 'ws_stop', 'sq_stop', 'fc_grown_high']
for trig in TRIGS:
    p(f'  {trig}: ' + '; '.join(f'{w_} ' + ', '.join(f'{c_} {count(R76, trig, w_, c_)}' for c_ in CLS) for w_ in TRUTHS))
p('stops by the truth node of the second width (stopped / skies with that node), per trigger:')
for trig in TRIGS:
    p(f'  {trig}: ' + '; '.join(f'{w_} ' + ', '.join(
        f'{v:g}: {sum(1 for x in R76[w_] if x["ws"] == v and x["st"][trig]["status"] == "stop")}/'
        f'{sum(1 for x in R76[w_] if x["ws"] == v)}' for v in WS6) for w_ in TRUTHS))
p('stops by the truth node of the companion scale (stopped / skies with that node), per trigger:')
for trig in TRIGS:
    p(f'  {trig}: ' + '; '.join(f'{w_} ' + ', '.join(
        f'{v:g}: {sum(1 for x in R76[w_] if x["kw"] == v and x["st"][trig]["status"] == "stop")}/'
        f'{sum(1 for x in R76[w_] if x["kw"] == v)}' for v in KW7) for w_ in TRUTHS))
p('stop clauses by end (count of half-fires that stopped a sky; median share on the end):')
for trig in TRIGS:
    grp = {}
    for w_ in TRUTHS:
        for x in R76[w_]:
            for d_ in x['st'][trig]['sd']:
                grp.setdefault((d_['kind'], d_['axis'], d_['end'], d_['value']), []).append(d_['share'])
    p(f'  {trig}: ' + ('; '.join(f'{k_[0]} {k_[1]} {k_[2]} ({k_[3]:g}) {len(v_)}, median share '
                               f'{float(np.median(v_)):.3f}' for k_, v_ in sorted(grp.items())) or 'none'))
p(f'mock-sky run time {t76:.0f} s')

# ------------------------------------------------------------ the reading (addition 4)
p('')
p(f'THE READING (fixed in dated addition 4): a trigger meets the completion need of this look if at least {LINE_180} of '
  '200 skies go on to be read under each of the three truths; R0 first')
meet = [t for t in TRIGS if all(READ[t][w_] >= LINE_180*NSKY/200 for w_ in TRUTHS)]
for trig in TRIGS:
    q7 = Q7[trig]
    p(f'  {trig}: read {"/".join(str(READ[trig][w_]) for w_ in TRUTHS)}; meets {LINE_180}: '
      f'{"yes" if trig in meet else "no"}; question 7 shares of stops by the moved axis\'s clause: S2 {q7["S2"][2]:.3f}, '
      f'S3 {q7["S3"][2]:.3f}, S4 {q7["S4"][2]:.3f}, pooled {q7["pool"][0]}/{q7["pool"][1]} = {q7["pool"][2]:.3f}')
if 'R0' in meet:
    p('  OUTCOME: R0, the registered trigger, meets the line under each truth: on the longer grids the safety rule needs no '
      'change, and that is what is put before the author.' + (f' (Other triggers meeting it too: {[t for t in meet if t != "R0"]}.)'
                                                              if len(meet) > 1 else ''))
elif meet:
    p(f'  OUTCOME: R0 does not meet the line; {", ".join(meet)} ' + ('does' if len(meet) == 1 else 'do') + ', and '
      + ('it is' if len(meet) == 1 else 'each is') + ' put forward with its shares of stops from question 7 beside it (above)'
      + ('' if len(meet) == 1 else '; addition 4 fixes no choice among several'))
else:
    p('  OUTCOME: none. No trigger reaches 180 of 200 under each truth on the longer grids.')
if TEST:
    p('  (TEST run: the line is scaled to the number of skies; not a reading)')

# ------------------------------------------------------------ per-sky lines
p('')
p('one line per mock sky (seven-by-six grid): truth, k, half, truth scale, truth second width, then status [stop clauses] '
  'under R0, R1, R2, R3')
for which in TRUTHS:
    for x in R76[which]:
        p(f'  W {which} {x["k"]} {x["g0"]} kw {x["kw"]:g} ws {x["ws"]:g} ' + ' '.join(
            f'{t}:{x["st"][t]["status"]}[{",".join(x["st"][t]["why"])}]' for t in TRIGS))

# ------------------------------------------------------------ end
G1_END = {f: sha(f) for f in GATE1}
DATA1 = data_listing()
changed = sorted(x for x in DATA0 if DATA1.get(x) != DATA0[x])
added = sorted(x for x in DATA1 if x not in DATA0)
p('')
chk('gate1-unchanged', G1_END == G1_START, 'the three gate-1 files hash the same at the end: '
    + '; '.join(f'{rp(f)} {G1_END[f]}' for f in GATE1))
chk('no-file-written', not changed and not added, f'data/: no file changed ({changed[:3]}) and none added ({added[:3]}) '
    'before the output of this program')
chk('frozen-checks', D.checks_ok(), f'the frozen program\'s own checks during this run: {len(F.CHECKS)}, failed '
    f'{D.failed_checks()}')
p('inputs: ' + '; '.join(f'{rp(f_)} SHA-256 {sha(f_)}' for f_ in (NPZ, CSV, STAT, B1PKL, MAN, TRIAL_OUT, RULES_OUT))
  + '; the decision program calcs/dr4_wb2_decide.py SHA-256 ' + D.PROGRAM_SHA
  + '; calcs/dr4_wb2_look_rules.py SHA-256 ' + sha(os.path.join('calcs', 'dr4_wb2_look_rules.py'))
  + '; calcs/dr4_wb2_look_tables_ws.py SHA-256 ' + sha(os.path.join('calcs', 'dr4_wb2_look_tables_ws.py')))
for x in INPUTS:
    p('  table ' + x)
p(f'run times (s): check (c) and loading {time.time() - tC:.0f} in all; nine-by-four skies {t94:.0f}; seven-by-six skies {t76:.0f}')
p(f'run ended {time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())}; run time {time.time() - T0:.0f} s')
p(f'checks: {sum(1 for _, ok in CHK if ok)} of {len(CHK)} PASS'
  + ('' if all(ok for _, ok in CHK) else f'; FAILED: {[n_ for n_, ok in CHK if not ok]}'))
if TEST:
    print('TEST run: nothing written')
    sys.exit(0)
txt = '\n'.join(L) + '\n'
assert ROOT not in txt and ROOT.replace('\\', '/') not in txt and 'private' not in txt, 'a local path in the output'
with io.open(OUT, 'x', encoding='utf-8', newline='\n') as fo:
    fo.write(txt)
print(f'written: {rp(OUT)}')
