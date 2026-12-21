# -*- coding: utf-8 -*-
"""
The look after the stop of WB2 (DR4-WB2-RATES-LOOK.md, question 3 as changed by its dated addition 1, and the second
half of question 5): where the real close pairs put the companion scale when its grid goes on to 2.0, 2.8 and 4.0.

Reads only local files: the close-pair counts of pull B1 (data/dr4_wb1_data_B1.npz and its per-pair csv; every row of
the csv is asserted to be of the close bin, 0.2 to 2 kAU, before any cell of a pair is used; the manifest of pull A is
read for its separation bins first), the result of the registered close-pair step of WB2
(data/dr4_wb2_decide_b1_all.pkl), the six stored tables wb1q674w20rnp<P> (weight 0.20, H0 67.4, six companion-scale
nodes 0.25 ... 1.4) and the six new tables wb2xq674w20rnp<P> (nodes 1.4, 2.0, 2.8, 4.0; calcs/dr4_wb2_look_tables.py).
The nine-node tables are joined in memory: the stored six nodes, then the new tables' nodes 2.0, 2.8, 4.0 (the node 1.4
is taken from the STORED table). Imports the pure functions of calcs/dr4_wb2_decide.py (load_run_x, box_pairs, axes_of,
close_posterior, amp_posteriors, edge_clauses_detail, profile_fit, deviance, per_bin, avg_runs) and calls nothing that
writes; no random numbers. Module names overridden in this process: dr4_wb2_decide.PRINT['quiet'] = True (its check
lines go to its own list); nothing else. The configuration passed to its functions is the registered step's own
(stored in the .pkl) with two fields replaced: weights (0.20,) and, for the long grid, kwgrid (nine nodes).

Checks (DR4-WB2-RATES-LOOK.md, dated addition 1; marks fixed there):
  (a) per population, the new table's slice at companion scale 1.4 equals the stored table's slice at 1.4: largest
      absolute difference of the log-probabilities at most 1e-9 (and the same NaN cells);
  (b) on the six registered nodes, weight held at 0.20, H0 67.4: every marginal posterior (f_c, far-star, companion
      scale, second width, each stratum's noise factor and spread) per half and reading equals the registered step's
      (which sums over the four weights) to 0.005 absolute.
Outputs: data/dr4_wb2_look_fit_identity.txt, data/dr4_wb2_look_fit_long.txt, data/dr4_wb2_look_fit_cells.txt
(refuses to overwrite any). Outer velocity cells (fixed before the run): scaled speed v/v_c above 1.44 (the bins 15-19
of the 20 log bins 0.02-6, lower edge 1.437 > sqrt 2) and, beside it, above 1.08 (bins 14-19).

Run from the repository root: py -X utf8 calcs/dr4_wb2_look_fit.py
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
import time

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb2_decide.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
T0 = time.time()

OUT_ID = os.path.join('data', 'dr4_wb2_look_fit_identity.txt')
OUT_LONG = os.path.join('data', 'dr4_wb2_look_fit_long.txt')
OUT_CELLS = os.path.join('data', 'dr4_wb2_look_fit_cells.txt')
for f_ in (OUT_ID, OUT_LONG, OUT_CELLS):
    if os.path.exists(f_):
        sys.exit(f'{f_} exists; nothing is overwritten')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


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

import dr4_wb2_decide as D            # noqa: E402  (import: writes nothing; checked by the data listing at the end)
import numpy as np                    # noqa: E402
from scipy.special import logsumexp   # noqa: E402

D.PRINT['quiet'] = True
F = D.F
ALLQ, CLEAN = D.ALLQ, D.CLEAN
PROGRAM_SHA = sha(os.path.abspath(__file__))
STAMP = time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())

KW6 = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
KW_NEW = (1.4, 2.0, 2.8, 4.0)
KW9 = KW6 + KW_NEW[1:]
H0, W = 674, 0.20
POPS = (31, 202, 404, 101, 303, 505)
HALVES = {'A': F.HALF_A6, 'B': F.HALF_B6}
MARK_A, MARK_B = 1e-9, 0.005
OUTER = ((15, 'v/v_c > 1.44 (bins 15-19)'), (14, 'v/v_c > 1.08 (bins 14-19)'))

L_ID, L_LONG, L_CELLS = [], [], []
CHK = []


def p(L, s=''):
    s = str(s)
    L.append(s)
    print(s, flush=True)


def chk(L, name, ok, txt):
    CHK.append((name, bool(ok)))
    p(L, f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')
    return ok


def f3(x):
    return f'{x:.3f}'


def head(L, title):
    p(L, title)
    p(L, f'program calcs/dr4_wb2_look_fit.py SHA-256 {PROGRAM_SHA}; run {STAMP}')
    p(L, 'gate-1 files at start: ' + '; '.join(f'{rp(f)} {G1_START[f]}' for f in GATE1))


head(L_ID, 'WB2 LOOK, QUESTION 3: IDENTITY CHECKS (a) and (b) (DR4-WB2-RATES-LOOK.md, dated addition 1)')
head(L_LONG, 'WB2 LOOK, QUESTION 3: THE CLOSE-PAIR POSTERIOR ON NINE COMPANION-SCALE NODES (weight 0.20, H0 67.4)')
head(L_CELLS, 'WB2 LOOK, QUESTION 5 (second half): OUTER VELOCITY CELLS OF THE CLOSE PAIRS, OBSERVED AND FITTED')

# ------------------------------------------------------------ data: the close bin only, selected by the manifest first
NPZ = os.path.join('data', 'dr4_wb1_data_B1.npz')
CSV = os.path.join('data', 'dr4_wb1_data_B1_pairs.csv')
STAT = os.path.join('data', 'dr4_wb1_data_B1_status.txt')
B1PKL = os.path.join('data', 'dr4_wb2_decide_b1_all.pkl')
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
MAN = os.path.join(ADIR, 'kept_pairs.csv')
with io.open(MAN, encoding='utf-8') as fi:
    _first = fi.readline()                                      # the manifest's comment line (strata edges)
    assert _first.startswith('#'), 'kept_pairs.csv: first line'
    man = [r['sep_bin'] for r in csv.DictReader(fi)]          # the separation bin of every kept pair, nothing else
n_close_man = sum(1 for s in man if s == '0')
with io.open(CSV, encoding='utf-8') as fi:
    rows = list(csv.DictReader(fi))
sb = [r['sbin'] for r in rows]                                  # first the bin of every row, nothing else
ok_close = chk(L_ID, 'pairs-close-only', len(rows) == n_close_man == 27379 and all(s == '0' for s in sb),
               f'manifest of pull A: {n_close_man} kept pairs in the close bin (of {len(man)}); the pairs csv holds '
               f'{len(rows)} rows, all of separation bin 0: {all(s == "0" for s in sb)} (needed 27379, all 0)')
if not ok_close:
    sys.exit('not the close bin only; stop before any cell is read')
cells_ = np.array([[int(r['stratum']), int(r['sbin']), int(r['iv']), int(r['ig'])] for r in rows], np.int64)
del rows
rebuilt = np.zeros((4, 4, 20, 6), np.int64)
np.add.at(rebuilt, (cells_[:, 0], cells_[:, 1], cells_[:, 2], cells_[:, 3]), 1)
with np.load(NPZ, allow_pickle=False) as z:
    counts = np.asarray(z['counts']).astype(np.int64)
    meta = json.loads(str(z['meta']))
st = dict(l.split(': ', 1) for l in io.open(STAT, encoding='utf-8').read().split('\n')[1:] if ': ' in l)
nsha, csha = sha(NPZ), sha(CSV)
chk(L_ID, 'data-hashes', st.get('npz_sha256') == nsha and meta.get('pairs_csv_sha256') == csha == st.get('pairs_csv_sha256'),
    f'npz SHA-256 {nsha} as the status file names; pairs csv {csha} as meta and status name')
with open(B1PKL, 'rb') as fi:
    B1 = pickle.load(fi)
chk(L_ID, 'data-as-b1', B1['inputs'].get('data') == nsha and B1['inputs'].get('pairs_csv') == csha,
    'the registered close-pair step recorded the same npz and pairs csv')
chk(L_ID, 'counts-rebuilt', np.array_equal(rebuilt, counts) and int(counts[:, 1:].sum()) == 0,
    f'the pairs rebuild the counts; pairs in other bins {int(counts[:, 1:].sum())}; per stratum '
    + '/'.join(str(int(counts[q, 0].sum())) for q in ALLQ))
Hc = D.H_of(counts, bins=(0,))
NQ = {q: int(counts[q, 0].sum()) for q in ALLQ}

# ------------------------------------------------------------ configuration: the registered step's own
cfgR = dict(B1['cfg'])
box = tuple(B1['box'])
chk(L_ID, 'config', tuple(cfgR['kwgrid']) == KW6 and W in tuple(cfgR['weights']) and H0 in tuple(cfgR['hs'])
    and B1['verdict'] == 'PASS' and B1['grown'] is None,
    f'registered step: verdict {B1["verdict"]}, box {box} (grown {B1["grown"]}), weights {list(cfgR["weights"])}, '
    f'scales {list(cfgR["kwgrid"])}, amplitudes {list(cfgR["amps"])}, truth amplitudes {list(cfgR["truth_amps"])}, '
    f'f_c nodes {list(cfgR["fcgrid"])}, factors {list(cfgR["fpmgrid"])}, widths {list(cfgR["wsgrid"])}; clean strata '
    f'{list(CLEAN)}')
cfg6 = dict(cfgR, weights=(W,))
cfg9 = dict(cfgR, weights=(W,), kwgrid=KW9)
NREAD = len(cfgR['amps'])
AMPS_T = list(cfgR['truth_amps'])


# ------------------------------------------------------------ tables
def new_files(p_):
    t = f'wb2xq{H0}w20rnp{p_}'
    return t, os.path.join('data', f'stage9i_tables_t3{t}_{p_}_BE.npz'), os.path.join('data', f'stage9i_lpp_t3{t}_{p_}_BE.npy')


def old_files(p_):
    t = D.tag_of(cfgR, H0, W, 'n', p_)
    f = D.files_of(cfgR, t, p_)
    return t, f['t9i'], f['l9i']


def arith(m):
    """the arithmetic of dr4_wb2_decide.load_run_x (L519-535) on one stratum's stacked array, verbatim"""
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


def load_joined(p_, join=True):
    """the nine-node table of population p_ (join=False: the stored six nodes alone, for the arithmetic identity)"""
    _, t9o, l9o = old_files(p_)
    with np.load(t9o, allow_pickle=True) as z:
        ag = [float(x) for x in z['A_FINE']]
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        fpm = tuple(float(x) for x in z['FPM'])
    S = np.load(l9o, mmap_mode='r')
    N = np.load(new_files(p_)[2], mmap_mode='r') if join else None
    src = [ag.index(a) for a in cfgR['amps']]
    T, dims, pbad = {}, None, []
    for q in ALLQ:
        if join:
            m = np.stack([np.concatenate([np.asarray(S[i, q], dtype=float), np.asarray(N[i, q, :, :, :, 1:], dtype=float)],
                                         axis=3) for i in src])
        else:
            m = np.stack([np.asarray(S[i, q], dtype=float) for i in src])
        T[q], dims, pb = arith(m)
        if pb:
            pbad.append(q)
        del m
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2, fpm=fpm), pbad


# (a) the slice at 1.4, and the stored metadata of the new tables
p(L_ID, '')
p(L_ID, 'CHECK (a): the new tables\' slice at companion scale 1.4 against the stored tables\' (mark 1e-9)')
INPUTS = []
amax_all = 0.0
for p_ in POPS:
    tn, t9n, l9n = new_files(p_)
    to, t9o, l9o = old_files(p_)
    for f_ in (t9n, l9n):
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes SHA-256 {sha(f_)}')
    for f_ in (t9o, l9o):
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes (stored)')
    with np.load(t9n, allow_pickle=True) as zn, np.load(t9o, allow_pickle=True) as zo:
        same = all(np.array_equal(np.asarray(zn[k]), np.asarray(zo[k])) for k in ('A_FINE', 'LNPI', 'D2', 'FPM', 'SQ'))
        ew = (float(zn['eta']), float(zn['wr'])) == (float(zo['eta']), float(zo['wr'])) == (1.05, 0.2)
        kwn = int(zn['STD'].shape[5])
    chk(L_ID, f'meta-{tn}', same and ew and kwn == 4,
        f'amplitude nodes, companion priors, pair counts D2, noise factors, spreads equal to {to}\'s; (eta, wr) = (1.05, 0.2); '
        f'scale nodes {kwn}')
    Nn = np.load(l9n, mmap_mode='r')
    So = np.load(l9o, mmap_mode='r')
    shp_ok = Nn.shape[:5] == So.shape[:5] and Nn.shape[6:] == So.shape[6:] and Nn.shape[5] == 4 and So.shape[5] == 6
    dmax, nan_same, nfin = 0.0, True, 0
    for i in range(Nn.shape[0]):
        for q in range(Nn.shape[1]):
            a_ = np.asarray(Nn[i, q, :, :, :, 0], dtype=float)
            b_ = np.asarray(So[i, q, :, :, :, 5], dtype=float)
            na, nb_ = np.isnan(a_), np.isnan(b_)
            nan_same &= bool(np.array_equal(na, nb_))
            fin = ~na & ~nb_
            nfin += int(fin.sum())
            if fin.any():
                dmax = max(dmax, float(np.max(np.abs(a_[fin] - b_[fin]))))
    amax_all = max(amax_all, dmax)
    chk(L_ID, f'(a)-{tn}', shp_ok and nan_same and dmax <= MARK_A,
        f'shapes {tuple(Nn.shape)} / {tuple(So.shape)}; NaN cells the same: {nan_same}; largest |difference| at 1.4 '
        f'{dmax:.3e} over {nfin} cells (mark {MARK_A:g})')
    del Nn, So
CHECK_A = all(ok for n_, ok in CHK if n_.startswith('(a)-'))
p(L_ID, f'check (a): {"PASS" if CHECK_A else "FAIL"}; largest |difference| over the six tables {amax_all:.3e}')

# the arithmetic of the joined loader against load_run_x on one stored table (bit identity)
_t, _, _ = old_files(31)
ref = D.load_run_x(cfg6, _t, 31, W)
mine, pb = load_joined(31, join=False)
same = all(np.array_equal(ref['T'][q][0], mine['T'][q][0]) and np.array_equal(ref['T'][q][1], mine['T'][q][1])
           for q in ALLQ) and ref['dims'] == mine['dims'] and not pb
chk(L_ID, 'loader-identity', same, f'this program\'s loader on {_t} (six nodes, no join) equals dr4_wb2_decide.load_run_x '
    'bit for bit (every stratum\'s log-probabilities and skipped bins, dims)')
del ref, mine
gc.collect()


# ------------------------------------------------------------ halves
def halves_of(kind):
    out_, cq = {}, None
    for g, mem in HALVES.items():
        runs = []
        for p_ in mem:
            if kind == 6:
                runs.append(D.load_run_x(cfg6, old_files(p_)[0], p_, W))
            else:
                r_, pb_ = load_joined(p_)
                chk(L_LONG, f'probs-joined-{p_}', not pb_, 'nine-node table: probabilities finite, summing to 1 per row, '
                    'stratum and bin' + (f'; failed in strata {pb_}' if pb_ else ''))
                runs.append(r_)
            c = {q: np.asarray(runs[-1]['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64) for q in ALLQ}
            cq = c if cq is None else cq
            if not all(np.array_equal(c[q], cq[q]) for q in ALLQ):
                sys.exit('pair counts differ between populations; stop')
        out_[g] = F.avg_runs(runs)
        del runs
        gc.collect()
    return out_, cq


def marginals(post, cfg):
    """every marginal of a close_posterior result (summed over its (f_c, weight) keys)"""
    pj = post['pjoint']
    fcs = D.box_nodes(box, cfg)
    nw = len(cfg['weights'])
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


def axis_values(cfg):
    v = dict(fc=[cfg['fcgrid'][i] for i in D.box_nodes(box, cfg)], w=list(cfg['weights']), ff=list(D.FF_VALUES),
             kw=list(cfg['kwgrid']), ws=list(cfg['wsgrid']))
    for q in ALLQ:
        v[f'fpm{q}'] = list(cfg['fpmgrid'])
        v[f'sq{q}'] = list(D.SQ_VALUES)
    return v


def logz(Lw1, ai, pairs):
    """the log of the close bin's summed likelihood over (f_c in the box with its prior, FF, KW, WS, each clean stratum's
    FPM and SQ), weight held; and the count of (f_c, FF, KW, WS) where a stratum (Q4 included) has zero likelihood"""
    lpri = D.fc_logprior(box, cfg6)
    parts, dead = [], 0
    for ic in D.box_nodes(box, cfg6):
        M = {q: logsumexp(Lw1[q][0, 0, ai][ic], axis=(1, 3)) for q in ALLQ}
        sh = sum(M[q] for q in CLEAN)
        dd = np.zeros(sh.shape, bool)
        for q in ALLQ:
            dd |= ~np.isfinite(M[q])
        dead += int(dd.sum())
        parts.append(float(logsumexp(np.where(dd, -np.inf, sh))) + lpri[ic])
    return float(logsumexp(parts)), dead


H6, cq6 = halves_of(6)
chk(L_ID, 'tables-counts', all(int(cq6[q][0]) == NQ[q] for q in ALLQ),
    'the stored tables\' close-bin pair counts per stratum equal the data\'s')
pairs, lp = D.box_pairs(box, cfg6)
RES = {}
for g in ('A', 'B'):
    Lw = [F.per_bin(Hc, H6[g], nread=NREAD)]
    for a in AMPS_T:
        ai = cfgR['amps'].index(a)
        post = D.close_posterior(Lw, cfg6, ai, box, pairs, None)
        _, nd = D.profile_fit(Lw, pairs, ai, (0,), (0,))
        dv, _ = D.deviance(Hc, Lw, pairs, ai, (0,), (0,))
        RES[(6, g, a)] = dict(m=marginals(post, cfg6), post=post, best=nd[0], lz=logz(Lw[0], ai, pairs), dev=float(dv[0]))
    ps = [D.amp_posteriors(Lw, pairs, lp, cfgR['amps'].index(a), (0,), D.box_nodes(box, cfg6), D.axes_of(cfg6, box))
          for a in (0.0, 1.0)]
    RES[(6, g, 'edge')] = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
    del Lw
    gc.collect()

# (b) against the registered step's posterior at H0 67.4 (summed over its four weights)
p(L_ID, '')
p(L_ID, f'CHECK (b): six registered nodes, weight held at {W}, H0 {H0/10:g}: every marginal against the registered '
        f'step\'s (summed over its weights {list(cfgR["weights"])}); mark {MARK_B} absolute')
kR = list(cfgR['weights']).index(W)
worst = (0.0, '')
cond_max = 0.0
for g in ('A', 'B'):
    for a in AMPS_T:
        postR = B1['posterior'][(H0, 'n', g, a)]
        mR = marginals(postR, cfgR)
        mL = RES[(6, g, a)]['m']
        dl = []
        for k_ in mL:
            if k_ == 'w':
                continue
            d_ = float(np.max(np.abs(np.asarray(mL[k_]) - np.asarray(mR[k_]))))
            dl.append((d_, k_))
            if d_ > worst[0]:
                worst = (d_, f'half {g} law {a:g} axis {k_}')
        dmx = max(dl)
        # information: the registered posterior's own conditional at weight 0.20 against this program's
        for ic in D.box_nodes(box, cfgR):
            sR = postR['nodes'][(ic, kR)]['shared']
            sL = RES[(6, g, a)]['post']['nodes'][(ic, 0)]['shared']
            fin = np.isfinite(sR) & np.isfinite(sL)
            cond_max = max(cond_max, float(np.max(np.abs(sR[fin] - sL[fin]))) if fin.any() else 0.0)
        p(L_ID, f'  half {g} law {a:g}: largest |difference| {dmx[0]:.4f} on {dmx[1]}; companion scale registered '
                + '/'.join(f3(x) for x in mR['kw']) + ' here ' + '/'.join(f3(x) for x in mL['kw'])
                + '; registered weight marginal ' + '/'.join(f'{w_:g}:{f3(x)}' for w_, x in zip(cfgR['weights'], mR['w'])))
CHECK_B = chk(L_ID, '(b)', worst[0] <= MARK_B, f'largest |difference| of a marginal {worst[0]:.4f} ({worst[1]}); mark {MARK_B}')
p(L_ID, f'information (no mark): the registered posterior of (far-star, scale, width) given f_c at weight {W} against this '
        f'program\'s, largest |difference| of the log-probabilities {cond_max:.3e}')

# ------------------------------------------------------------ the nine-node grid
H9, cq9 = halves_of(9)
chk(L_LONG, 'tables-counts-9', all(int(cq9[q][0]) == NQ[q] for q in ALLQ),
    'the joined tables\' close-bin pair counts per stratum equal the data\'s')
pairs9, lp9 = D.box_pairs(box, cfg9)
assert pairs9 == pairs
for g in ('A', 'B'):
    Lw = [F.per_bin(Hc, H9[g], nread=NREAD)]
    # identity inside the join: the first six nodes of the nine-node likelihood equal the six-node one
    L6 = F.per_bin(Hc, H6[g], nread=NREAD)
    dj = max(float(np.max(np.abs(Lw[0][q][..., :6, :, :] - L6[q]))) for q in ALLQ)
    chk(L_LONG, f'join-first-six-{g}', dj <= 1e-9,
        f'half {g}: the nine-node close-bin log-likelihood on its first six scale nodes equals the six-node one: largest '
        f'|difference| {dj:.2e} (mark 1e-9; the matrix products differ in size only)')
    del L6
    for a in AMPS_T:
        ai = cfgR['amps'].index(a)
        post = D.close_posterior(Lw, cfg9, ai, box, pairs, None)
        _, nd = D.profile_fit(Lw, pairs, ai, (0,), (0,))
        dv, _ = D.deviance(Hc, Lw, pairs, ai, (0,), (0,))
        RES[(9, g, a)] = dict(m=marginals(post, cfg9), post=post, best=nd[0], lz=logz(Lw[0], ai, pairs), dev=float(dv[0]))
    ps = [D.amp_posteriors(Lw, pairs, lp9, cfgR['amps'].index(a), (0,), D.box_nodes(box, cfg9), D.axes_of(cfg9, box))
          for a in (0.0, 1.0)]
    RES[(9, g, 'edge')] = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
    del Lw
    gc.collect()

p(L_LONG, '')
p(L_LONG, 'check (a) ' + ('PASS' if CHECK_A else 'FAIL') + ', check (b) ' + ('PASS' if CHECK_B else 'FAIL')
      + ' (data/dr4_wb2_look_fit_identity.txt)' + ('' if CHECK_A and CHECK_B else
      ': a check FAILED; what follows is read only as far as that failure allows (see the report)'))
p(L_LONG, f'grid: companion scale {list(KW9)} (1.4 from the stored tables; 2.0, 2.8, 4.0 from wb2xq...); weight {W} held; '
          f'H0 {H0/10:g}; box {box}; every other axis as the registered step')
V9 = axis_values(cfg9)
NAMES = dict(fc='f_c', ff='far-star', kw='companion scale', ws='second width (km/s)')
for q in ALLQ:
    NAMES[f'fpm{q}'] = f'Q{q + 1} noise factor'
    NAMES[f'sq{q}'] = f'Q{q + 1} spread'
for g in ('A', 'B'):
    for a in AMPS_T + ['avg01']:
        if a == 'avg01':
            m9 = {k: 0.5*(np.asarray(RES[(9, g, 0.0)]['m'][k]) + np.asarray(RES[(9, g, 1.0)]['m'][k]))
                  for k in RES[(9, g, 0.0)]['m']}
            m6 = {k: 0.5*(np.asarray(RES[(6, g, 0.0)]['m'][k]) + np.asarray(RES[(6, g, 1.0)]['m'][k]))
                  for k in RES[(6, g, 0.0)]['m']}
            lab = 'laws 0 and 1 averaged'
        else:
            m9, m6, lab = RES[(9, g, a)]['m'], RES[(6, g, a)]['m'], f'law {a:g}'
        p(L_LONG, '')
        p(L_LONG, f'half {g}, {lab}:')
        p(L_LONG, '  companion scale, nine nodes: ' + ', '.join(f'{v:g}:{f3(x)}' for v, x in zip(KW9, m9['kw']))
              + f'; low end {f3(m9["kw"][0])}, high end (4.0) {f3(m9["kw"][-1])}')
        p(L_LONG, '  companion scale, six nodes (weight held):  ' + ', '.join(f'{v:g}:{f3(x)}' for v, x in zip(KW6, m6['kw']))
              + f'; high end (1.4) {f3(m6["kw"][-1])}')
        for k_ in [k for k in V9 if k not in ('kw', 'w')]:
            vals = V9[k_]
            lo, hi = D.ends(vals)
            p(L_LONG, f'  {NAMES[k_]}: ' + ', '.join(f'{v:g}:{f3(x)}' for v, x in zip(vals, m9[k_]))
                  + f'; ends {vals[lo]:g} {f3(m9[k_][lo])} / {vals[hi]:g} {f3(m9[k_][hi])}')
        if a != 'avg01':
            for kind in (9, 6):
                n0 = RES[(kind, g, a)]['best']
                cf = cfg9 if kind == 9 else cfg6
                p(L_LONG, f'  joint best node ({kind} scale nodes): f_c {cf["fcgrid"][pairs[n0["p"]][0]]:g}, far-star '
                      f'{D.FF_VALUES[n0["ff"]]:g}, companion scale {cf["kwgrid"][n0["kw"]]:g}, second width '
                      f'{cf["wsgrid"][n0["ws"]]:g} km/s; ' + ', '.join(
                          f'Q{q + 1} factor {cf["fpmgrid"][n0["node"][q][0]]:g} spread {D.SQ_VALUES[n0["node"][q][1]]:g}'
                          for q in ALLQ))
            dlz = RES[(9, g, a)]['lz'][0] - RES[(6, g, a)]['lz'][0]
            p(L_LONG, f'  close-bin log-evidence, nine nodes minus six (weight held): summed likelihood {dlz:+.3f}; '
                  f'flat prior on each grid (minus ln(9/6)) {dlz - np.log(9/6):+.3f}; combinations at zero likelihood '
                  f'{RES[(6, g, a)]["lz"][1]} (six) / {RES[(9, g, a)]["lz"][1]} (nine)')
            p(L_LONG, f'  close-bin deviance at the joint best node (clean strata, 2 sum n ln(n/Np)): six nodes '
                  f'{RES[(6, g, a)]["dev"]:.2f}, nine nodes {RES[(9, g, a)]["dev"]:.2f} (difference '
                  f'{RES[(9, g, a)]["dev"] - RES[(6, g, a)]["dev"]:+.2f})')
p(L_LONG, '')
p(L_LONG, 'the edge rule as dr4_wb2_decide.edge_clauses_detail reads it (amp_posteriors of laws 0 and 1 averaged, close bin; '
          f'weight held at {W}, so its weight clause has one node and fires by construction: shown, not read):')
for kind, cf in ((6, cfg6), (9, cfg9)):
    for g in ('A', 'B'):
        post = RES[(kind, g, 'edge')]
        fires = D.edge_clauses_detail(post, D.axes_of(cf, box))
        kwp = post['kw'][0]
        p(L_LONG, f'  {kind} scale nodes, half {g}: clauses ' + ('; '.join(f'{x["kind"]} ({x["text"]})' for x in fires)
              or 'none') + '; scale marginal ' + '/'.join(f3(x) for x in kwp))

# ------------------------------------------------------------ cells (question 5, second half)
p(L_CELLS, '')
p(L_CELLS, 'per stratum: observed share of the close pairs in the outer velocity cells, and the fitted share (the half\'s '
           'model cell probabilities, close bin, at the joint best node of the fit of that half) on six and nine scale '
           f'nodes; weight {W}, H0 {H0/10:g}')
TABS = {6: H6, 9: H9}
for lo_, lab in OUTER:
    p(L_CELLS, '')
    p(L_CELLS, f'outer cells: {lab}')
    for q in ALLQ:
        n = counts[q, 0]
        obs = float(n[lo_:].sum())/max(int(n.sum()), 1)
        txt = []
        for g in ('A', 'B'):
            for a in AMPS_T:
                ai = cfgR['amps'].index(a)
                fs = []
                for kind in (6, 9):
                    tab = TABS[kind][g]
                    nd = RES[(kind, g, a)]['best']
                    fp_, sq_ = nd['node'][q]
                    row = np.ravel_multi_index((ai, pairs[nd['p']][0], nd['ff'], fp_, nd['kw'], sq_, nd['ws']),
                                               tab['dims']['sh'])
                    nc = tab['dims']['nc']
                    pc = np.exp(tab['T'][q][0][row, 0:nc]).reshape(20, 6)
                    fs.append(float(pc[lo_:].sum()))
                txt.append(f'{g} law {a:g} {fs[0]:.4f}/{fs[1]:.4f}')
        p(L_CELLS, f'  Q{q + 1} ({int(n.sum())} pairs): observed {obs:.4f} ({int(n[lo_:].sum())} pairs); fitted six/nine nodes: '
              + '; '.join(txt))

# ------------------------------------------------------------ end: inputs, gate-1 files, the data listing
G1_END = {f: sha(f) for f in GATE1}
DATA1 = data_listing()
changed = sorted(x for x in DATA0 if DATA1.get(x) != DATA0[x])
added = sorted(x for x in DATA1 if x not in DATA0)
for L in (L_ID, L_LONG, L_CELLS):
    p(L, '')
    chk(L, 'gate1-unchanged', G1_END == G1_START, 'the three gate-1 files hash the same at the end: '
        + '; '.join(f'{rp(f)} {G1_END[f]}' for f in GATE1))
    chk(L, 'no-file-written', not changed and not added, f'data/: no file changed ({changed[:3]}) and none added '
        f'({added[:3]}) before the outputs of this program')
    p(L, 'inputs: ' + '; '.join(f'{rp(f_)} SHA-256 {sha(f_)}' for f_ in (NPZ, CSV, STAT, B1PKL, MAN))
      + '; the decision program calcs/dr4_wb2_decide.py SHA-256 ' + D.PROGRAM_SHA)
    for x in INPUTS:
        p(L, '  table ' + x)
    p(L, f'checks: {sum(1 for _, ok in CHK if ok)} of {len(CHK)} PASS'
      + ('' if all(ok for _, ok in CHK) else f'; FAILED: {[n_ for n_, ok in CHK if not ok]}'))
    p(L, f'run time {time.time() - T0:.0f} s')
for f_, L in ((OUT_ID, L_ID), (OUT_LONG, L_LONG), (OUT_CELLS, L_CELLS)):
    txt = '\n'.join(L) + '\n'
    assert ROOT not in txt and ROOT.replace('\\', '/') not in txt and 'private' not in txt, 'a local path in the output'
    with io.open(f_, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write(txt)
print('written: ' + ', '.join(rp(f_) for f_ in (OUT_ID, OUT_LONG, OUT_CELLS)))
