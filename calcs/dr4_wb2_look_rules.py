# -*- coding: utf-8 -*-
"""
The look after the stop of WB2 (DR4-WB2-RATES-LOOK.md, dated addition 3, question 7): how do other triggers of the same
safety rule (the edge rule) behave on the same mock skies? Close-pair step of mock skies only, as arm C of question 6
(calcs/dr4_wb2_look_trial.py): no wide pair, no reference sky, no word, no letter. Weight held at 0.20, H0 as the gate's,
200 mock skies per registered truth (N, CT1, CT08), k = 0..199, the gate's seeds (rates_truth, rates_seeds), close bin only.

The axes and ends the rule reads (dr4_wb2_decide.edge_clauses_detail, L1176-1211), kept under every trigger:
  - the spread of each clean stratum, its highest node only (sq_stop);
  - the second width, its highest node only (ws_stop);
  - the companion scale, both ends (kw_stop; when both ends fire, the end reported is the one coded: high if its share is
    at least the low end's);
  - the f_c box, both ends (fc_high, fc_low; the low end never fires at 0): these only make the box grow, at the share
    0.10 as coded, under EVERY trigger; the growth of the box and its second reading are as coded (L3270-3276 of the gate);
  - the weight axis (w_stop) is not read (one node held).
  Ends are read by value (dr4_wb2_decide.ends). Each half's posterior is the average of the posteriors at the two read
  amplitudes (laws 0 and 1, amp_posteriors), as coded. A sky stops if a stop clause fires in either half.

The four triggers (applied to the end nodes listed above; the f_c clauses are those of edge_clauses_detail in all four):
  R0 as registered: edge_clauses_detail itself (second width above 0.10 on its highest node; spread and scale above 0.5).
  R1: the end node holds more than 0.5 of its axis, on every axis read (so the second width at 0.5 too).
  R2: the end node is the most probable node of its axis. Ties, fixed before the run: the end node fires when its share is
      at least as large as the share of every other node of the axis (a tie at the top counts as most probable and fires).
  R3: the end node holds more than 0.20 of its axis, or it is the node of that axis in the joint best node of that half's
      fit. The joint best node is computed as calcs/dr4_wb2_look_fit.py computes it: dr4_wb2_decide.profile_fit(Lw, pairs,
      ai, (0,), (0,)) on the same box, at an amplitude ai; the edge posterior averages the two read amplitudes, so the
      joint best node is taken at law 0 and at law 1, and the clause fires if the end node is in either of the two
      (fixed before the run). For the spread the node is the stratum's own best spread (nodes[q][1]).

Sets (200 skies per truth each; truths drawn as in arm C from the nine-node posterior of the real close pairs, with the
gate's seeds; rows of the close bin only from the joined nine-node tables at the (possibly moved) truth):
  S1: arm C itself (nine scale nodes, four widths). CHECK: under R0 the per-sky status, stop clauses and fired clauses
      equal arm C's per-sky lines of data/dr4_wb2_look_trial.txt, 600 of 600, and the read counts are 150 / 161 / 162.
  S2: the truth's companion scale set to 2.8, fitted on the scale grid cut at 2.0 (the first seven nodes).
  S3: the same with the scale set to 4.0.
  S4: the truth's second width set to 0.2, fitted on the widths cut at 0.1 (the first three width nodes; nine scale nodes).
  CHECK for the cut grids: a fit on the first six scale nodes of the joined tables equals the registered six-node
  posterior at weight 0.20 (the check posterior-6 of question 6) to 1e-9.
The reading (fixed in addition 3): a trigger meets the completion need if at least 180 of 200 skies of S1 are read under
each truth; among those, the one with the highest share of stops by the clause of the moved axis pooled over S2, S3 and S4
(1,800 skies) is the candidate; else none.

Code reused: arith, load_joined, new_files, old_files and the per-sky draw are copied from calcs/dr4_wb2_look_trial.py
(that file runs at import and cannot be imported); the frozen calcs/dr4_wb2_decide.py is imported and only functions
that write no file are called. dr4_wb2_decide.PRINT['quiet'] = True. Output: data/dr4_wb2_look_rules.txt (refuses to
overwrite).

Run from the repository root: py -X utf8 calcs/dr4_wb2_look_rules.py   (--test n: n skies per truth, nothing written)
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
from collections import Counter

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb2_decide.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
T0 = time.time()
TEST = int(sys.argv[sys.argv.index('--test') + 1]) if '--test' in sys.argv else 0

OUT = os.path.join('data', 'dr4_wb2_look_rules.txt')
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
from scipy.stats import beta as _beta  # noqa: E402

D.PRINT['quiet'] = True
F = D.F
ALLQ, CLEAN = D.ALLQ, D.CLEAN
PROGRAM_SHA = sha(os.path.abspath(__file__))
STAMP = time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())

KW6 = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
KW9 = KW6 + (2.0, 2.8, 4.0)
W = 0.20
POPS = (31, 202, 404, 101, 303, 505)
TRUTHS = [w_ for w_, _ in D.RATES_TRUTHS]          # N, CT1, CT08
NSKY = TEST or 200
LINE_160 = D.RATES_COMPLETE
LINE_180 = 180
R3_SHARE = 0.20
TRIGS = ('R0', 'R1', 'R2', 'R3')
TRIAL_OUT = os.path.join('data', 'dr4_wb2_look_trial.txt')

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


p('WB2 LOOK, QUESTION 7: FOUR TRIGGERS OF THE EDGE RULE ON FOUR SETS OF MOCK SKIES (DR4-WB2-RATES-LOOK.md, dated '
  'addition 3)')
p(f'program calcs/dr4_wb2_look_rules.py SHA-256 {PROGRAM_SHA}; run started {STAMP}' + (f'; TEST {TEST}' if TEST else ''))
p('gate-1 files at start: ' + '; '.join(f'{rp(f)} {G1_START[f]}' for f in GATE1))
p('close bin only; no real wide pair is read; no reference sky, word or letter is computed; the weight clause is not read '
  '(one weight node). Axes and ends read under every trigger: the spread of each clean stratum (highest node), the '
  'second width (highest node), the companion scale (both ends); the f_c box clauses (share 0.10, growth of the box) as '
  'coded under every trigger.')
p('triggers: R0 as registered (edge_clauses_detail); R1 more than 0.5 on the end node, every axis; R2 the end node is the '
  'most probable node of its axis (a tie at the top fires); R3 more than 0.20 on the end node, or the end node is the '
  'axis\'s node in the joint best node (profile_fit) of that half at law 0 or at law 1')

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
h, r = cfg['hs'][0], D.NESTED
ws = list(cfg['weights'])
box_real = tuple(B1R['box'])
cfg9 = dict(cfg, weights=(W,), kwgrid=KW9)
cfg7 = dict(cfg, weights=(W,), kwgrid=KW9[:7])
cfg6c = dict(cfg, weights=(W,), kwgrid=KW9[:6])
cfg9w3 = dict(cfg, weights=(W,), kwgrid=KW9, wsgrid=WSG[:3])

# ------------------------------------------------------------ arm C's per-sky lines (question 6)
rx_c = re.compile(r'^  C (\S+) (\d+) ')
CLINES = {}
with io.open(TRIAL_OUT, encoding='utf-8') as fi:
    for ln in fi:
        m = rx_c.match(ln)
        if m:
            CLINES[(m.group(1), int(m.group(2)))] = ln.rstrip('\n')
chk('trial-lines', len(CLINES) == 600, f'{rp(TRIAL_OUT)} holds {len(CLINES)} per-sky lines of arm C (needed 600)')

# ------------------------------------------------------------ real close pairs (as dr4_wb2_look_trial.py L197-230)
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


# ------------------------------------------------------------ nine-node tables (copied from dr4_wb2_look_trial.py L438-486)
def new_files(p_):
    t = f'wb2xq{h}w20rnp{p_}'
    return t, os.path.join('data', f'stage9i_tables_t3{t}_{p_}_BE.npz'), os.path.join('data', f'stage9i_lpp_t3{t}_{p_}_BE.npy')


def old_files(p_):
    t = D.tag_of(cfg, h, W, 'n', p_)
    f = D.files_of(cfg, t, p_)
    return t, f['t9i'], f['l9i']


def arith(m):
    """the arithmetic of dr4_wb2_decide.load_run_x (L519-535), verbatim (as dr4_wb2_look_trial.py L449-464)"""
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


def load_joined(p_):
    """the nine-node table of population p_ (as dr4_wb2_look_trial.py L467-486)"""
    _, t9o, l9o = old_files(p_)
    with np.load(t9o, allow_pickle=True) as z:
        ag = [float(x) for x in z['A_FINE']]
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        fpm = tuple(float(x) for x in z['FPM'])
    S = np.load(l9o, mmap_mode='r')
    N = np.load(new_files(p_)[2], mmap_mode='r')
    src = [ag.index(a) for a in cfg['amps']]
    T, dims, pbad = {}, None, []
    for q in ALLQ:
        m = np.stack([np.concatenate([np.asarray(S[i, q], dtype=float), np.asarray(N[i, q, :, :, :, 1:], dtype=float)],
                                     axis=3) for i in src])
        T[q], dims, pb = arith(m)
        if pb:
            pbad.append(q)
        del m
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2, fpm=fpm), pbad


INPUTS = []
for p_ in POPS:
    _, t9o, l9o = old_files(p_)
    _, t9n, l9n = new_files(p_)
    for f_ in (t9o, l9o):
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes')
    for f_ in (t9n, l9n):
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes SHA-256 {sha(f_)}')
t_ = time.time()
halves9, cq = {}, None
for g, mem in (('A', F.HALF_A6), ('B', F.HALF_B6)):
    runs = []
    for p_ in mem:
        r_, pb_ = load_joined(p_)
        chk(f'probs-joined-{p_}', not pb_, 'nine-node table: probabilities finite, summing to 1 per row, stratum and bin')
        c_ = {q: np.asarray(r_['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64) for q in ALLQ}
        cq = c_ if cq is None else cq
        if not all(np.array_equal(c_[q], cq[q]) for q in ALLQ):
            sys.exit('pair counts differ between populations; stop')
        runs.append(r_)
    halves9[g] = {W: F.avg_runs(runs)}
    del runs
    gc.collect()
chk('tables-counts', all(int(cq[q][0]) == int(counts[q, 0].sum()) for q in ALLQ),
    f'the joined tables\' close-bin pair counts per stratum equal the data\'s; tables read in {time.time() - t_:.0f} s; '
    f'shape per stratum {tuple(halves9["A"][W]["dims"]["sh"])} x {halves9["A"][W]["dims"]["nb"]} bins')


def cut_tab(tab, nkw, nws):
    """the table on the first nkw companion-scale nodes and the first nws second-width nodes (axes 4 and 6 of the
    row shape (A, FC, FF, FPM, KW, SQ, WS)); nothing else changes"""
    dm = tab['dims']
    sh, nb, nc = dm['sh'], dm['nb'], dm['nc']
    sl = (slice(None),)*4 + (slice(0, nkw), slice(None), slice(0, nws))
    T = {}
    for q in ALLQ:
        M, SK = tab['T'][q]
        Mc = np.ascontiguousarray(M.reshape(sh + (nb*nc,))[sl])
        nsh = Mc.shape[:7]
        T[q] = (Mc.reshape(-1, nb*nc), np.ascontiguousarray(SK.reshape(sh + (nb,))[sl]).reshape(-1, nb))
    return dict(T=T, dims=dict(dm, sh=nsh), LNPI=tab['LNPI'], D2=tab['D2'], fpm=tab['fpm'])


# ------------------------------------------------------------ the truths: the nine-node posterior (as arm C)
pairsR, _ = D.box_pairs(box_real, cfg9)
post9 = {}
for g in ('A', 'B'):
    Lw = [F.per_bin(Hreal, halves9[g][W], nread=len(cfg['amps']))]
    for a in cfg['truth_amps']:
        post9[(g, a)] = D.close_posterior(Lw, cfg9, cfg['amps'].index(a), box_real, pairsR, None)
    del Lw

# CHECK for the cut grids: six scale nodes cut from the joined tables against the registered posterior at weight 0.20
kR = ws.index(W)
cmax = 0.0
for g in ('A', 'B'):
    t6 = cut_tab(halves9[g][W], 6, len(WSG))
    Lw = [F.per_bin(Hreal, t6, nread=len(cfg['amps']))]
    for a in cfg['truth_amps']:
        pc = D.close_posterior(Lw, cfg6c, cfg['amps'].index(a), box_real, pairsR, None)
        for ic in D.box_nodes(box_real, cfg):
            sR = B1R['posterior'][(h, r, g, a)]['nodes'][(ic, kR)]['shared']
            sL = pc['nodes'][(ic, 0)]['shared']
            fin = np.isfinite(sR) & np.isfinite(sL)
            same_inf = np.array_equal(np.isfinite(sR), np.isfinite(sL))
            cmax = max(cmax, float(np.max(np.abs(sR[fin] - sL[fin]))) if fin.any() else 0.0, 0.0 if same_inf else np.inf)
    del t6, Lw
    gc.collect()
chk('posterior-6-cut', cmax <= 1e-9, 'the posterior of (far-star, scale, width) given f_c on the first six scale nodes cut '
    f'from the joined tables equals the registered step\'s at weight {W} (question 6, check posterior-6): largest '
    f'|difference| {cmax:.3e} (mark 1e-9); box {box_real}')

# identity of the cuts on the real close counts (per-bin log-likelihood equals the slice of the nine-node one)
dk = dw = 0.0
for g in ('A', 'B'):
    Lf = F.per_bin(Hreal, halves9[g][W], nread=len(cfg['amps']))
    for (nk, nw_), lab in (((7, 4), 'k'), ((9, 3), 'w')):
        tc = cut_tab(halves9[g][W], nk, nw_)
        Lc = F.per_bin(Hreal, tc, nread=len(cfg['amps']))
        d_ = max(float(np.nanmax(np.abs(np.where(np.isfinite(Lc[q]), Lc[q], 0)
                                       - np.where(np.isfinite(Lf[q][..., :nk, :, :nw_]), Lf[q][..., :nk, :, :nw_], 0))))
                 + (0.0 if np.array_equal(np.isfinite(Lc[q]), np.isfinite(Lf[q][..., :nk, :, :nw_])) else np.inf)
                 for q in ALLQ)
        if lab == 'k':
            dk = max(dk, d_)
        else:
            dw = max(dw, d_)
        del tc, Lc
    del Lf
    gc.collect()
chk('cut-identity', dk <= 1e-9 and dw <= 1e-9, 'the close-bin log-likelihood of the real pairs on the cut tables equals the '
    f'nine-node one on the kept nodes: seven scale nodes {dk:.2e}, three widths {dw:.2e} (mark 1e-9)')


# ------------------------------------------------------------ the triggers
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
    """the close-pair step of one mock sky under the four triggers (dr4_wb2_look_trial.close_step, L249-280, with the
    clauses of each trigger): status, stop clauses and every clause that fired on the start box"""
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


def run_set(name, fit_halves, cfg_, move):
    """one set: per truth, per k, the gate's seed, one joint draw from the nine-node posterior (as arm C, L303-337 of
    the trial program), the truth moved (move: None, ('kw', index) or ('ws', index)), close-bin rows from the nine-node
    tables, the close-pair step under the four triggers on the fit tables"""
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
            nd = D.draw_joint(post9[(g0, a_true)], rng, 1)[0]
            tr = dict(a=cfg9['amps'].index(a_true), ic=nd['ic'], iw=D.land(cfg9, nd['ic'], delta), ff=nd['ff'],
                      kw=nd['kw'], ws=nd['ws'], node={q: nd['node'][q] for q in ALLQ})
            kw0, ws0 = tr['kw'], tr['ws']
            if move is not None:
                tr[move[0]] = move[1]
            c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in ALLQ}
            H, oka = D.draw_rows(halves9[g0][W], tr, c0, rng, 1)
            c = D.counts_of_H(H, 0)
            del H
            Hc = D.H_of(c, bins=(0,))
            ncl = int(c[:, 0].sum())
            del c
            st = close_step_all(Hc, fit_halves, cfg_)
            res[which].append(dict(which=which, k=k, g0=g0, ok=oka and ncl == int(sum(cq[q][0] for q in ALLQ)),
                                   kw=KW9[tr['kw']], ws=WSG[tr['ws']], kw0=KW9[kw0], ws0=WSG[ws0], st=st))
        print(f'  set {name} {which}: {NSKY} skies, {time.time() - T0:.0f} s', flush=True)
    return res


def count(R, trig, which, clause=None):
    xs = R[which]
    if clause is None:
        return sum(1 for x in xs if x['st'][trig]['status'] == 'stop')
    return sum(1 for x in xs if clause in x['st'][trig]['why'])


# ------------------------------------------------------------ S1
p('')
p(f'S1: arm C of question 6 (nine scale nodes {list(KW9)}, widths {list(WSG)}, weight {W} held, H0 {h/10:g})')
tS = {}
t_ = time.time()
R1_ = run_set('S1', halves9, cfg9, None)
tS['S1'] = time.time() - t_
n_eq, n_ok = 0, 0
first_diff = []
for which in TRUTHS:
    for x in R1_[which]:
        s0 = x['st']['R0']
        mine = (f'  C {which} {x["k"]} {x["g0"]} kw {x["kw"]:g} ws {x["ws"]:g} {s0["status"]} '
                f'[{",".join(s0["why"])}] [{",".join(s0["kinds"])}]')
        same = mine == CLINES.get((which, x['k']))
        n_eq += same
        n_ok += x['ok']
        if not same and len(first_diff) < 3:
            first_diff.append((mine, CLINES.get((which, x['k']))))
NS = len(TRUTHS)*NSKY
chk('S1-R0-per-sky', n_eq == NS and n_ok == NS, f'under R0 the per-sky line (half, truth scale and width, status, stop '
    f'clauses, every clause fired on the start box) equals arm C\'s in {n_eq} of {NS} skies (mark {NS} of {NS}); every '
    f'drawn sky holds the registered close-bin count: {n_ok} of {NS}')
for d_ in first_diff:
    p(f'  DIFFERS: here "{d_[0].strip()}"; arm C "{(d_[1] or "").strip()}"')
readR0 = [NSKY - count(R1_, 'R0', w_) for w_ in TRUTHS]
if not TEST:
    chk('S1-R0-counts', readR0 == [150, 161, 162], f'under R0 the skies read are {"/".join(map(str, readR0))} (mark '
        '150/161/162, arm C)')
p('')
p(f'S1 RESULT: skies that go on to be read, of {NSKY} per truth (exact 95 per cent interval), beside the line '
  f'{LINE_180} of this look and the gate\'s line {LINE_160}')
READ = {}
for trig in TRIGS:
    READ[trig] = {}
    parts = []
    for which in TRUTHS:
        n_ = NSKY - count(R1_, trig, which)
        READ[trig][which] = n_
        lo, hi = cp95(n_, NSKY)
        parts.append(f'{which} {n_} [{lo*NSKY:.1f}, {hi*NSKY:.1f}]')
    p(f'  {trig}: ' + '; '.join(parts) + f'; at or above {LINE_180} under all three: '
      + ('yes' if all(READ[trig][w_] >= LINE_180*NSKY/200 for w_ in TRUTHS) else 'no'))
p('S1 stops per clause (a sky stopped by two clauses counts under both):')
CLS = ['kw_stop', 'ws_stop', 'sq_stop', 'fc_grown_high']
for trig in TRIGS:
    p(f'  {trig}: ' + '; '.join(f'{w_} ' + ', '.join(f'{c_} {count(R1_, trig, w_, c_)}' for c_ in CLS) for w_ in TRUTHS))
p('S1 stops by the truth node of the second width (stopped / skies with that node), per trigger:')
for trig in TRIGS:
    p(f'  {trig}: ' + '; '.join(f'{w_} ' + ', '.join(
        f'{v:g}: {sum(1 for x in R1_[w_] if x["ws"] == v and x["st"][trig]["status"] == "stop")}/'
        f'{sum(1 for x in R1_[w_] if x["ws"] == v)}' for v in WSG) for w_ in TRUTHS))
p('S1 stops by the truth node of the companion scale (stopped / skies with that node), per trigger:')
for trig in TRIGS:
    p(f'  {trig}: ' + '; '.join(f'{w_} ' + ', '.join(
        f'{v:g}: {sum(1 for x in R1_[w_] if x["kw"] == v and x["st"][trig]["status"] == "stop")}/'
        f'{sum(1 for x in R1_[w_] if x["kw"] == v)}' for v in KW9) for w_ in TRUTHS))
p(f'S1 run time {tS["S1"]:.0f} s')
gc.collect()

# ------------------------------------------------------------ S2, S3 (scale cut at 2.0), S4 (widths cut at 0.1)
SETS = {}
fit7 = {g: {W: cut_tab(halves9[g][W], 7, len(WSG))} for g in ('A', 'B')}
for name, kwv in (('S2', 2.8), ('S3', 4.0)):
    p('')
    p(f'{name}: truth\'s companion scale set to {kwv:g}; fitted on the scale grid cut at 2.0 ({list(KW9[:7])})')
    t_ = time.time()
    SETS[name] = run_set(name, fit7, cfg7, ('kw', KW9.index(kwv)))
    tS[name] = time.time() - t_
    p(f'{name} run time {tS[name]:.0f} s')
del fit7
gc.collect()
fitw = {g: {W: cut_tab(halves9[g][W], 9, 3)} for g in ('A', 'B')}
p('')
p(f'S4: truth\'s second width set to 0.2; fitted on the widths cut at 0.1 ({list(WSG[:3])}); nine scale nodes')
t_ = time.time()
SETS['S4'] = run_set('S4', fitw, cfg9w3, ('ws', list(WSG).index(0.2)))
tS['S4'] = time.time() - t_
p(f'S4 run time {tS["S4"]:.0f} s')
del fitw
gc.collect()
n_ok = sum(x['ok'] for R in SETS.values() for w_ in TRUTHS for x in R[w_])
chk('sets-drawn', n_ok == 3*NS and all(x['kw'] == {'S2': 2.8, 'S3': 4.0}.get(nm, x['kw']) and
                                      (nm != 'S4' or x['ws'] == 0.2)
                                      for nm, R in SETS.items() for w_ in TRUTHS for x in R[w_]),
    f'every sky of S2, S3, S4 holds the registered close-bin count ({n_ok} of {3*NS}) and its moved truth')

SETAX = {'S2': 'kw_stop', 'S3': 'kw_stop', 'S4': 'ws_stop'}
p('')
p('S2, S3, S4 RESULT: share of skies stopped by the clause of the axis set beyond the grid (and, apart, by any clause), '
  'per trigger and truth, exact 95 per cent intervals; pooled over the three truths')
POOL = {}
for trig in TRIGS:
    POOL[trig] = [0, 0, 0]          # stops by the moved axis's clause, by any clause, skies
    for nm in ('S2', 'S3', 'S4'):
        R = SETS[nm]
        parts = []
        na = nn = 0
        for which in TRUTHS:
            a_ = count(R, trig, which, SETAX[nm])
            n_ = count(R, trig, which)
            na += a_
            nn += n_
            lo, hi = cp95(a_, NSKY)
            lo2, hi2 = cp95(n_, NSKY)
            parts.append(f'{which} {a_/NSKY:.3f} [{lo:.3f}, {hi:.3f}] (any {n_/NSKY:.3f} [{lo2:.3f}, {hi2:.3f}])')
        lo, hi = cp95(na, NS)
        lo2, hi2 = cp95(nn, NS)
        p(f'  {trig} {nm} ({SETAX[nm]}): ' + '; '.join(parts) + f'; pooled {na}/{NS} = {na/NS:.3f} [{lo:.3f}, {hi:.3f}] '
          f'(any {nn}/{NS} = {nn/NS:.3f} [{lo2:.3f}, {hi2:.3f}])')
        POOL[trig][0] += na
        POOL[trig][1] += nn
        POOL[trig][2] += NS
p('S2, S3, S4 stops per clause and end (count of half-fires that stopped a sky; median share on the end):')
for trig in TRIGS:
    for nm in ('S2', 'S3', 'S4'):
        grp = {}
        for w_ in TRUTHS:
            for x in SETS[nm][w_]:
                for d_ in x['st'][trig]['sd']:
                    grp.setdefault((d_['kind'], d_['axis'], d_['end'], d_['value']), []).append(d_['share'])
        p(f'  {trig} {nm}: ' + ('; '.join(f'{k_[0]} {k_[1]} {k_[2]} ({k_[3]:g}) {len(v_)}, median share '
                                         f'{float(np.median(v_)):.3f}' for k_, v_ in sorted(grp.items())) or 'none'))

# ------------------------------------------------------------ the reading (addition 3)
p('')
p(f'THE READING (fixed in dated addition 3): triggers with at least {LINE_180} of 200 skies of S1 read under each truth; '
  'among them, the highest pooled share of stops by the clause of the moved axis over S2 + S3 + S4')
meet = [t for t in TRIGS if all(READ[t][w_] >= LINE_180*NSKY/200 for w_ in TRUTHS)]
for trig in TRIGS:
    lo, hi = cp95(POOL[trig][0], POOL[trig][2])
    p(f'  {trig}: S1 read {"/".join(str(READ[trig][w_]) for w_ in TRUTHS)}; meets {LINE_180}: '
      f'{"yes" if trig in meet else "no"}; pooled S2+S3+S4 stops by the moved axis\'s clause {POOL[trig][0]}/'
      f'{POOL[trig][2]} = {POOL[trig][0]/POOL[trig][2]:.3f} [{lo:.3f}, {hi:.3f}]; by any clause {POOL[trig][1]}/'
      f'{POOL[trig][2]} = {POOL[trig][1]/POOL[trig][2]:.3f}')
if not meet:
    p('  OUTCOME: none. No trigger reaches 180 of 200 under each truth; none is put forward (addition 3: the width axis '
      'needs a further node, which needs tables).')
else:
    top = max(POOL[t][0] for t in meet)
    best_ = [t for t in meet if POOL[t][0] == top]
    p(f'  OUTCOME: {", ".join(best_)}' + (' (a tie)' if len(best_) > 1 else '') + ' put forward as the candidate '
      f'(pooled share {top/POOL[best_[0]][2]:.3f}); meeting the line: {meet}')
if TEST:
    p('  (TEST run: the line is scaled to the number of skies; not a reading)')

# ------------------------------------------------------------ the real close pairs' nine-node fit (information)
p('')
p(f'INFORMATION: the four triggers on the REAL close pairs\' nine-node fit (weight {W} held, box {box_real} as the '
  'registered step and the look\'s fit; laws 0 and 1 averaged; close bin only)')
for g in ('A', 'B'):
    Lw = [F.per_bin(Hreal, halves9[g][W], nread=len(cfg['amps']))]
    post, axes, pairs = half_reads(Lw, cfg9, box_real)
    best = [D.profile_fit(Lw, pairs, cfg9['amps'].index(a), (0,), (0,))[1][0] for a in (0.0, 1.0)]
    lo, hi = D.ends(axes['kw'])
    p(f'  half {g}: companion scale ' + '/'.join(f'{x:.3f}' for x in post['kw'][0]) + '; second width '
      + '/'.join(f'{x:.3f}' for x in post['ws'][0]) + '; ' + '; '.join(
          f'Q{q + 1} spread ' + '/'.join(f'{x:.3f}' for x in post[f'sq{q}'][0]) for q in CLEAN)
      + '; f_c ' + '/'.join(f'{x:.3f}' for x in post['fc'][0]))
    p(f'    joint best node at law 0 / law 1: scale {KW9[best[0]["kw"]]:g} / {KW9[best[1]["kw"]]:g}, second width '
      f'{WSG[best[0]["ws"]]:g} / {WSG[best[1]["ws"]]:g}, ' + ', '.join(
          f'Q{q + 1} spread {D.SQ_VALUES[best[0]["node"][q][1]]:g} / {D.SQ_VALUES[best[1]["node"][q][1]]:g}'
          for q in CLEAN))
    for trig in TRIGS:
        fx = [x for x in trig_detail(trig, post, axes, best) if x['kind'] in D.STOP_KINDS]
        bx = [x for x in trig_detail(trig, post, axes, best) if x['kind'] not in D.STOP_KINDS]
        p(f'    {trig}: ' + ('fires: ' + '; '.join(
            f'{x["kind"]} {x["axis"]}{"" if x["stratum"] is None else " Q" + str(x["stratum"] + 1)} {x["end"]} end '
            f'({x["value"]:g}) share {x["share"]:.3f}' for x in fx) if fx else 'no stop clause fires')
          + (('; box clauses ' + ', '.join(f'{x["kind"]} {x["share"]:.3f}' for x in bx)) if bx else ''))
    del Lw
    gc.collect()

# ------------------------------------------------------------ per-sky lines of S1
p('')
p('one line per mock sky of S1: truth, k, half, truth scale, truth second width, then status [stop clauses] under R0, '
  'R1, R2, R3')
for which in TRUTHS:
    for x in R1_[which]:
        p(f'  S1 {which} {x["k"]} {x["g0"]} kw {x["kw"]:g} ws {x["ws"]:g} ' + ' '.join(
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
p('inputs: ' + '; '.join(f'{rp(f_)} SHA-256 {sha(f_)}' for f_ in (NPZ, CSV, STAT, B1PKL, MAN, TRIAL_OUT))
  + '; the decision program calcs/dr4_wb2_decide.py SHA-256 ' + D.PROGRAM_SHA
  + '; calcs/dr4_wb2_look_trial.py SHA-256 ' + sha(os.path.join('calcs', 'dr4_wb2_look_trial.py')))
for x in INPUTS:
    p('  table ' + x)
p('run times (s): ' + ', '.join(f'{k_} {v_:.0f}' for k_, v_ in tS.items()))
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
