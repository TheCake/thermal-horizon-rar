# -*- coding: utf-8 -*-
"""
WB1 after its stop: the look at the close pairs, piece B (questions 2 and 4 of DR4-WB1-CLOSE-LOOK.md).

Reads only local files: the close-pair counts of pull B1 (data/dr4_wb1_data_B1.npz, its per-pair csv, whose rows are
all of the close bin, asserted before any cell of a pair is used) and the 36 tables of the set q. Imports the pure
functions of calcs/dr4_wb1_decide.py (never its b1 or any step that writes); writes data/dr4_wb1_look_fit.txt only.
No random numbers; no clock in the output.

Step 0 (gates everything): the edge-rule lines of the stopped step (data/dr4_wb1_decide_b1_all.txt L127-141) are
reproduced with the program's own functions (box_pairs, axes_of, amp_posteriors, edge_clauses_detail) on the same
inputs: set q, units H0 674 and 730 with rho nested, both halves, weights 0.10/0.15/0.20, the close bin only, the
posteriors of amplitudes 0 and 1 averaged with equal weight.
Step 1: this file's general posterior is checked against amp_posteriors (variant c) to 1e-9.
Question 2: every marginal of every axis, per table set and half, on the registered box and on the grown box; the
difference of the close bin's log evidence between amplitudes.
Question 4: variants (a) a companion fraction per clean stratum, (b) two clean strata (Q3 joins Q4 outside the
posterior), (c) as registered; the four limits of the plan; the deviance of the close bin, (a) beside (c).

Run from the repository root: py -X utf8 calcs/dr4_wb1_look_fit.py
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
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb1_decide.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
T0 = time.time()
import dr4_wb1_decide as D            # noqa: E402  (import: no file written, checked 2026-12-20)
import numpy as np                    # noqa: E402
from scipy.special import logsumexp   # noqa: E402

D.PRINT['quiet'] = True                # the program's own check lines go to its list, not to this output
F = D.F
ALLQ, CLEAN = D.ALLQ, D.CLEAN
OUTF = os.path.join('data', 'dr4_wb1_look_fit.txt')
LINES = []


def p(s=''):
    s = str(s)
    LINES.append(s)
    print(s, flush=True)


CHK = []


def chk(name, ok, txt):
    CHK.append((name, bool(ok)))
    p(f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def f3(x):
    return f'{x:.3f}'


# ------------------------------------------------------------ data: the close bin only
NPZ = os.path.join('data', 'dr4_wb1_data_B1.npz')
CSV = os.path.join('data', 'dr4_wb1_data_B1_pairs.csv')
STAT = os.path.join('data', 'dr4_wb1_data_B1_status.txt')
B1PKL = os.path.join('data', 'dr4_wb1_decide_b1_all.pkl')
p('WB1 LOOK, PIECE B: the close-pair posterior and its variants (DR4-WB1-CLOSE-LOOK.md, questions 2 and 4)')
p('inputs: ' + ', '.join(x.replace(os.sep, '/') for x in (NPZ, CSV, STAT, B1PKL)) + ', the 36 tables of the set q')
with io.open(CSV, encoding='utf-8') as fi:
    rows = list(csv.DictReader(fi))
sb = [r['sbin'] for r in rows]                       # first the bin of every row, nothing else
chk('pairs-close-only', len(rows) == 27379 and all(s == '0' for s in sb),
    f'{len(rows)} rows in the pairs csv, all of separation bin 0: {all(s == "0" for s in sb)} (needed 27379, all 0)')
if not CHK[-1][1]:
    sys.exit('not the close bin only; stop')
cells = np.array([[int(r['stratum']), int(r['sbin']), int(r['iv']), int(r['ig'])] for r in rows], np.int64)
del rows
rebuilt = np.zeros((4, 4, 20, 6), np.int64)
np.add.at(rebuilt, (cells[:, 0], cells[:, 1], cells[:, 2], cells[:, 3]), 1)
with np.load(NPZ, allow_pickle=False) as z:
    counts = np.asarray(z['counts']).astype(np.int64)
    meta = json.loads(str(z['meta']))
st = dict(l.split(': ', 1) for l in io.open(STAT, encoding='utf-8').read().split('\n')[1:] if ': ' in l)
nsha, csha = sha(NPZ), sha(CSV)
chk('data-hashes', st.get('npz_sha256') == nsha and meta.get('pairs_csv_sha256') == csha == st.get('pairs_csv_sha256'),
    f'npz SHA-256 {nsha[:16]}... as the status file names; pairs csv {csha[:16]}... as meta and status name')
with open(B1PKL, 'rb') as fi:
    B1 = pickle.load(fi)
chk('data-as-b1', B1['inputs'].get('data') == nsha and B1['inputs'].get('pairs_csv') == csha,
    'the stopped step recorded the same npz and pairs csv')
chk('counts-rebuilt', np.array_equal(rebuilt, counts) and int(counts[:, 1:].sum()) == 0,
    f'the pairs rebuild the counts; pairs in other bins {int(counts[:, 1:].sum())}; per stratum '
    + '/'.join(str(int(counts[q, 0].sum())) for q in ALLQ))
Hc = D.H_of(counts, bins=(0,))
NQ = {q: int(counts[q, 0].sum()) for q in ALLQ}

# ------------------------------------------------------------ configuration and tables (as b1: list q, units n)
cfg = D.cfg_of('q')
chk('config', tuple(cfg['hs']) == (674, 730) and tuple(cfg['rs']) == ('n',) and tuple(cfg['amps']) == (0.0, 1.0, 0.8)
    and tuple(cfg['fcgrid']) == F.FC_FINE and tuple(cfg['weights']) == (0.10, 0.15, 0.20)
    and tuple(cfg['fpmgrid']) == D.FPM_REAL and tuple(cfg['wsgrid']) == D.WS_BASE,
    f'set q: H0 {list(cfg["hs"])}, rho {list(cfg["rs"])}, amplitudes {list(cfg["amps"])}, weights '
    f'{list(cfg["weights"])}, f_c nodes {list(cfg["fcgrid"])}, factors {list(cfg["fpmgrid"])}, widths '
    f'{list(cfg["wsgrid"])}, scales {list(cfg["kwgrid"])}, far-star {list(D.FF_VALUES)}, spreads {list(D.SQ_VALUES)}')
WS = list(cfg['weights'])
NREAD = len(cfg['amps'])
LW = {}                 # (h, g) -> [per weight {q: (B, NB, NREAD, FC, FF, FPM, KW, SQ, WS)}]
LIN = []
for h in cfg['hs']:
    halves, cq = D.unit_tables(cfg, h, 'n')
    chk(f'tables-counts-{h}', all(int(cq[q][0]) == NQ[q] for q in ALLQ),
        f'H0 {h}: the tables\' close-bin pair counts per stratum equal the data\'s')
    for g in ('A', 'B'):
        LW[(h, g)] = [F.per_bin(Hc, halves[g][w], nread=NREAD) for w in WS]
    # information: is a stratum's close-bin probability linear in its own f_c (a mixture)? nodes 0, 0.10, 0.20
    t = halves['A'][0.15]
    sh = t['dims']['sh']
    for q in ALLQ:
        M = t['T'][q][0].reshape(sh + (4, 120))[:, :, :, :, :, :, :, 0, :]
        fg = list(cfg['fcgrid'])
        i0, i1, i2 = fg.index(0.0), fg.index(0.10), fg.index(0.20)
        P0, P1, P2 = (np.exp(M[:, i]) for i in (i0, i1, i2))
        LIN.append((h, q, float(np.max(np.abs(P1 - 0.5*(P0 + P2)))), float(np.max(np.abs(P2 - P0)))))
        del M, P0, P1, P2
    del halves, cq, t
    D.TABLE_CACHE.clear()
    gc.collect()
bad = [n for n, ok in F.CHECKS if not ok]
chk('program-checks', not bad, f'the program\'s own table checks while loading: {len(F.CHECKS)} run, failed {bad}')
for h, q, dev, span in LIN:
    p(f'  info: H0 {h} half A weight 0.15 Q{q + 1}: close-bin cell probability at f_c 0.10 minus the mean of 0 and 0.20, '
      f'largest |.| {dev:.2e} (largest change 0 -> 0.20: {span:.2e})')
UNITS = [(h, g) for h in cfg['hs'] for g in ('A', 'B')]
EXP = {  # data/dr4_wb1_decide_b1_all.txt L127-130 and L138-141
    (0.10, 0.35): dict(lo=['0.391', '0.325', '0.475', '0.320'], hi=['0.000'] * 4, fpm=['0.000/0.000/1.000'] * 4,
                       ws=['0.000', '0.142', '0.000', '0.142']),
    (0.0, 0.35): dict(lo=['0.000'] * 4, hi=['0.000'] * 4, fpm=['0.000/0.000/1.000'] * 4,
                      ws=['0.010', '0.293', '0.007', '0.283'])}
EXP_FIRES = {('H0 674 r n half A', 'fc_low'), ('H0 674 r n half B', 'ws_stop'), ('H0 674 r n half B', 'fc_low'),
             ('H0 730 r n half A', 'fc_low'), ('H0 730 r n half B', 'ws_stop'), ('H0 730 r n half B', 'fc_low')}

# ------------------------------------------------------------ step 0: identity with the stopped step
p()
p('STEP 0. The stopped step\'s edge-rule lines, recomputed with the program\'s own functions')
REGPOST = {}
for box in ((0.10, 0.35), (0.0, 0.35)):
    bi = D.box_nodes(box, cfg)
    pairs, lp = D.box_pairs(box, cfg)
    axes = D.axes_of(cfg, box)
    got = dict(lo=[], hi=[], fpm=[], ws=[])
    fires = set()
    for (h, g) in UNITS:
        Lw = LW[(h, g)]
        ps = [D.amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), bi, axes) for a in (0.0, 1.0)]
        post = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
        REGPOST[(box, h, g)] = post
        tag = f'H0 {h} r n half {g}'
        for x in D.edge_clauses_detail(post, axes):
            fires.add((tag, x['kind']))
        lo, hi = D.ends(axes['fc'])
        got['lo'].append(f3(post['fc'][0, lo]))
        got['hi'].append(f3(post['fc'][0, hi]))
        got['fpm'].append('/'.join(f3(post[f'fpm{q}'][0, D.ends(axes['fpm'])[1]]) for q in CLEAN))
        got['ws'].append(f3(post['ws'][0, D.ends(axes['ws'])[1]]))
        p(f'  box {box} {tag}: f_c ends {axes["fc"][lo]:g} {got["lo"][-1]} / {axes["fc"][hi]:g} {got["hi"][-1]}; '
          f'highest factor {got["fpm"][-1]}; highest width {got["ws"][-1]}')
    e = EXP[box]
    for k, nm in (('lo', 'low end of f_c'), ('hi', 'high end of f_c'), ('fpm', 'top noise factor Q1/Q2/Q3'),
                  ('ws', 'highest second width')):
        chk(f'identity-{nm.replace(" ", "-")}-box{box[0]:g}', got[k] == e[k],
            f'box {box}: {nm} (674 A, 674 B, 730 A, 730 B) {got[k]}; stopped step {e[k]}')
    if box == (0.10, 0.35):
        chk('identity-fires', fires == EXP_FIRES, f'the clauses that fire on the registered box: {sorted(fires)}')
if not all(ok for _, ok in CHK):
    p('STEP 0 FAILED: nothing else is computed')
    io.open(OUTF, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')
    sys.exit(1)
p('STEP 0: identity reached to the printed decimals; everything below rests on it')

# ------------------------------------------------------------ the general posterior
NFF, NKW, NWS = len(D.FF_VALUES), len(cfg['kwgrid']), len(cfg['wsgrid'])
AX = dict(fpm=list(cfg['fpmgrid']), sq=list(D.SQ_VALUES), ws=list(cfg['wsgrid']), kw=list(cfg['kwgrid']),
          w=WS, ff=list(D.FF_VALUES))


def slices(Lw, ai, bi):
    """per weight {q: (nf, FF, FPM, KW, SQ, WS)}: the close bin's log-likelihood at amplitude index ai, f_c nodes bi"""
    return [{q: np.asarray(Lw[k][q][0, 0, ai])[bi] for q in ALLQ} for k in range(len(Lw))]


def lse(a, axis=None):
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        return logsumexp(a, axis=axis)


def place(arr, j, m):
    """(nf, FF, KW, WS) -> shape with nf on axis j of m f_c axes"""
    nf = arr.shape[0]
    shp = [1]*m
    shp[j] = nf
    return arr.reshape(tuple(shp) + arr.shape[1:])


def posterior(Lw, ai, box, clean, passengers, per):
    """flat posterior on the close bin at amplitude index ai: shared (weight, FF, KW, WS); f_c shared by the clean
    strata (per=False, prior = the registered fc_logprior) or one per clean stratum (per=True, each with the same
    registered prior on the same nodes, independent); each clean stratum's FPM and SQ marginalized flat.
    Passenger strata do not enter the posterior; their FPM / SQ / f_c are read given it (their own f_c when per)."""
    bi = D.box_nodes(box, cfg)
    nf = len(bi)
    lpd = D.fc_logprior(box, cfg)
    lpri = np.array([lpd[i] for i in bi])
    A = slices(Lw, ai, bi)
    W = len(A)
    M = [{q: lse(A[k][q], axis=(2, 4)) for q in ALLQ} for k in range(W)]        # (nf, FF, KW, WS)
    m = len(clean) if per else 1
    T = []
    for k in range(W):
        if per:
            t = 0.0
            for j, q in enumerate(clean):
                t = t + place(lpri[:, None, None, None] + M[k][q], j, m)
        else:
            t = lpri[:, None, None, None] + sum(M[k][q] for q in clean)
        T.append(t)
    S = np.stack(T, axis=0)                                  # (W, nf x m, FF, KW, WS)
    lz = float(lse(S))
    nd = S.ndim
    d = {}

    def marg(ax):
        return np.exp(lse(S, axis=tuple(i for i in range(nd) if i != ax)) - lz)
    d['w'] = marg(0)
    d['ff'], d['kw'], d['ws'] = marg(1 + m), marg(2 + m), marg(3 + m)
    if per:
        for j, q in enumerate(clean):
            d[f'fc{q}'] = marg(1 + j)
    else:
        d['fc'] = marg(1)
    for j, q in enumerate(clean):
        Js = []
        for k in range(W):
            R = lse(T[k], axis=tuple(i for i in range(m) if i != j)) if (per and m > 1) else T[k]
            with np.errstate(invalid='ignore'):
                rest = np.where(np.isfinite(M[k][q]), R - M[k][q], -np.inf)
            Js.append(A[k][q] + rest[:, :, None, :, None, :])
        J = np.stack(Js, axis=0)                             # (W, nf, FF, FPM, KW, SQ, WS)
        d[f'fpm{q}'] = np.exp(lse(J, axis=(0, 1, 2, 4, 5, 6)) - lz)
        d[f'sq{q}'] = np.exp(lse(J, axis=(0, 1, 2, 3, 4, 6)) - lz)
    for q in passengers:
        Js = []
        for k in range(W):
            if per:
                G = lse(T[k], axis=tuple(range(m)))[None]                       # (1, FF, KW, WS)
                with np.errstate(invalid='ignore'):
                    lc = lpri[:, None, None, None] + M[k][q] - lse(lpri[:, None, None, None] + M[k][q], axis=0)
                G = G + lc
            else:
                G = T[k]
            with np.errstate(invalid='ignore'):
                rest = np.where(np.isfinite(M[k][q]), G - M[k][q], -np.inf)
            Js.append(A[k][q] + rest[:, :, None, :, None, :])
        J = np.stack(Js, axis=0)
        jz = lse(J)
        d[f'pfpm{q}'] = np.exp(lse(J, axis=(0, 1, 2, 4, 5, 6)) - jz)
        d[f'psq{q}'] = np.exp(lse(J, axis=(0, 1, 2, 3, 4, 6)) - jz)
        d[f'pfc{q}'] = np.exp(lse(J, axis=(0, 2, 3, 4, 5, 6)) - jz)
        d[f'pmass{q}'] = float(jz)
    d['lz'] = lz
    d['S'] = S
    d['lpri'] = lpri
    return d


def avg2(Lw, box, clean, passengers, per):
    ps = [posterior(Lw, cfg['amps'].index(a), box, clean, passengers, per) for a in (0.0, 1.0)]
    return {k: (0.5*(ps[0][k] + ps[1][k]) if k not in ('lz', 'S', 'lpri') and not k.startswith('pmass') else None)
            for k in ps[0]}


# ------------------------------------------------------------ step 1: the general posterior against amp_posteriors
p()
p('STEP 1. This file\'s posterior (shared f_c, clean Q1-Q3) against the program\'s amp_posteriors, both boxes, '
  'every unit, amplitudes 0 and 1')
worst = 0.0
for box in ((0.10, 0.35), (0.0, 0.35)):
    bi = D.box_nodes(box, cfg)
    pairs, lp = D.box_pairs(box, cfg)
    axes = D.axes_of(cfg, box)
    for (h, g) in UNITS:
        for a in (0.0, 1.0):
            ai = cfg['amps'].index(a)
            ref = D.amp_posteriors(LW[(h, g)], pairs, lp, ai, (0,), bi, axes)
            mine = posterior(LW[(h, g)], ai, box, CLEAN, (), False)
            for k in ('w', 'ff', 'kw', 'ws', 'fc') + tuple(f'{x}{q}' for x in ('fpm', 'sq') for q in CLEAN):
                worst = max(worst, float(np.max(np.abs(ref[k][0] - mine[k]))))
chk('general-posterior', worst < 1e-9, f'largest difference of any marginal share {worst:.1e} (line 1e-9)')
# the factorisation of variant (a): forced equal fractions must give variant (c)
worst = 0.0
for box in ((0.10, 0.35), (0.0, 0.35)):
    for (h, g) in UNITS:
        for a in (0.0, 1.0):
            ai = cfg['amps'].index(a)
            Pa = posterior(LW[(h, g)], ai, box, CLEAN, (), True)
            Pc = posterior(LW[(h, g)], ai, box, CLEAN, (), False)
            nf = len(Pa['lpri'])
            diag = np.stack([Pa['S'][:, i, i, i] - 2*Pa['lpri'][i] for i in range(nf)], axis=1)
            with np.errstate(invalid='ignore'):
                dd = np.where(np.isfinite(diag) | np.isfinite(Pc['S']), diag - Pc['S'], 0.0)
            worst = max(worst, float(np.nanmax(np.abs(dd))))
chk('factorisation-a', worst < 1e-8, 'variant (a) with the three fractions forced equal (diagonal of its joint log '
    f'posterior, prior counted once) against variant (c): largest difference of the log posterior {worst:.1e} '
    '(line 1e-8)')

# ------------------------------------------------------------ the variants
VARIANTS = (('c', 'as registered: one f_c for the clean strata Q1-Q3', CLEAN, (3,), False),
            ('a', 'a companion fraction of its own for each clean stratum Q1-Q3', CLEAN, (3,), True),
            ('b', 'two clean strata Q1-Q2; Q3 outside the posterior, as Q4 is', (0, 1), (2, 3), False))


def endflag(v, vals):
    lo, hi = D.ends(vals)
    fl = []
    if v[lo] > 0.10:
        fl.append(f'LOW END {vals[lo]:g} {v[lo]:.3f}')
    if v[hi] > 0.10:
        fl.append(f'HIGH END {vals[hi]:g} {v[hi]:.3f}')
    return ('  <- ' + '; '.join(fl)) if fl else ''


def show(nm, v, vals):
    p(f'      {nm}: ' + ' '.join(f'{x:g}:{y:.3f}' for x, y in zip(vals, v)) + endflag(v, vals))


def limits(post, clean, per, box):
    """the plan's four limits on a posterior (two amplitudes averaged); and the f_c ends (the growth clause)"""
    fails = []
    hi = D.ends(AX['ws'])[1]
    if post['ws'][hi] > 0.10:
        fails.append(f'highest second width {post["ws"][hi]:.3f}')
    for q in clean:
        t = post[f'fpm{q}'][D.ends(AX['fpm'])[1]]
        if t > 0.5:
            fails.append(f'top noise factor Q{q + 1} {t:.3f}')
        t = post[f'sq{q}'][D.ends(AX['sq'])[1]]
        if t > 0.5:
            fails.append(f'top spread Q{q + 1} {t:.3f}')
    for ax, nm in (('w', 'eccentricity weight'), ('kw', 'companion motion scale')):
        lo, hi = D.ends(AX[ax])
        for e, i in (('low', lo), ('high', hi)):
            if post[ax][i] > 0.5:
                fails.append(f'{nm} {e} end {post[ax][i]:.3f}')
    fcv = [cfg['fcgrid'][i] for i in D.box_nodes(box, cfg)]
    lo, hi = D.ends(fcv)
    grow = set()
    for k in ([f'fc{q}' for q in clean] if per else ['fc']):
        if post[k][hi] > 0.10:
            grow.add('high')
        if post[k][lo] > 0.10 and fcv[lo] > 1e-9:
            grow.add('low')
    return fails, grow


RESULT = {}
p()
p('QUESTIONS 2 AND 4. Marginal posteriors (amplitudes 0 and 1 averaged, as the edge rule reads them), per variant, '
  'box, table set and half. Passenger strata (outside the posterior) are read given it. "<- ... END" marks more than '
  '0.10 on an end of an axis.')
for vk, vdesc, clean, pas, per in VARIANTS:
    p()
    p(f'VARIANT ({vk}): {vdesc}')
    boxes = [(0.10, 0.35)]
    grow_all = set()
    bi_done = []
    while boxes:
        box = boxes.pop(0)
        bi_done.append(box)
        fcv = [cfg['fcgrid'][i] for i in D.box_nodes(box, cfg)]
        order = list(np.argsort(fcv))
        fcs = [fcv[i] for i in order]
        p(f'  box f_c {box} (nodes {", ".join(f"{x:g}" for x in fcs)}; prior per node as registered: '
          f'{", ".join(f"{np.exp(v):.4f}" for v in np.array([D.fc_logprior(box, cfg)[i] for i in D.box_nodes(box, cfg)])[order])})')
        grow = set()
        for (h, g) in UNITS:
            post = avg2(LW[(h, g)], box, clean, pas, per)
            fails, gr = limits(post, clean, per, box)
            grow |= gr
            RESULT[(vk, box, h, g)] = (fails, gr, post)
            p(f'    H0 {h} half {g}: limits {"MET" if not fails else "NOT MET: " + "; ".join(fails)}'
              + (f'; f_c end above 0.10: {sorted(gr)}' if gr else ''))
            show('eccentricity weight', post['w'], WS)
            show('far-star fraction', post['ff'], AX['ff'])
            show('companion motion scale', post['kw'], AX['kw'])
            show('second width (km/s)', post['ws'], AX['ws'])
            for k in ([f'fc{q}' for q in clean] if per else ['fc']):
                show(('f_c' if k == 'fc' else f'f_c Q{int(k[2:]) + 1}'), post[k][order], fcs)
            for q in clean:
                show(f'noise factor Q{q + 1}', post[f'fpm{q}'], AX['fpm'])
                show(f'spread Q{q + 1}', post[f'sq{q}'], AX['sq'])
            for q in pas:
                show(f'(passenger) noise factor Q{q + 1}', post[f'pfpm{q}'], AX['fpm'])
                show(f'(passenger) spread Q{q + 1}', post[f'psq{q}'], AX['sq'])
                show(f'(passenger) f_c Q{q + 1}', post[f'pfc{q}'][order], fcs)
        if len(bi_done) == 1 and grow:
            nb = (0.0 if 'low' in grow else box[0], 0.45 if 'high' in grow else box[1])
            p(f'  the growth clause fires ({sorted(grow)}): the box grows once to {nb}')
            boxes.append(nb)
        elif len(bi_done) == 2 and 'high' in grow:
            p('  on the grown box more than 0.10 still lies on the upper end (registered rule: STOP)')
        grow_all |= grow
    held = None
    for box in bi_done:
        if all(not RESULT[(vk, box, h, g)][0] for (h, g) in UNITS):
            held = box
            break
    RESULT[(vk, 'boxes')] = bi_done
    RESULT[(vk, 'held')] = held
    p(f'  VARIANT ({vk}): ' + (f'HOLDS (all four limits met in both table sets and both halves on the box {held})'
                               if held else 'DOES NOT HOLD (on no box are all four limits met in all four '
                               'table-set halves)'))

# ------------------------------------------------------------ log evidence between amplitudes (close bin alone)
p()
p('LOG EVIDENCE of the close bin alone, difference between amplitudes (flat priors; the normalizing constants of the '
  'nuisance grids cancel): ln Z(1) - ln Z(0) and ln Z(0.8) - ln Z(0)')
for vk, vdesc, clean, pas, per in VARIANTS:
    for box in RESULT[(vk, 'boxes')]:
        for (h, g) in UNITS:
            lz = {a: posterior(LW[(h, g)], cfg['amps'].index(a), box, clean, (), per)['lz'] for a in (0.0, 1.0, 0.8)}
            p(f'  ({vk}) box {box} H0 {h} half {g}: {lz[1.0] - lz[0.0]:+.3f} / {lz[0.8] - lz[0.0]:+.3f}')

# ------------------------------------------------------------ deviance of the close bin, (a) beside (c)
p()
p('DEVIANCE of the close bin (clean strata Q1-Q3; 2 sum n ln(n / N p) at the joint best node, as the program\'s '
  'deviance, L1008), variant (c) beside (a); per stratum at the best node')


def sat_q(q):
    n = counts[q, 0].reshape(-1).astype(float)
    N = n.sum()
    with np.errstate(divide='ignore', invalid='ignore'):
        return float(np.where(n > 0, n*np.log(n/N), 0.0).sum())


def profile(Lw, ai, box, clean, per):
    bi = D.box_nodes(box, cfg)
    A = slices(Lw, ai, bi)
    best, node = -np.inf, None
    for k in range(len(A)):
        Mx = {q: A[k][q].max(axis=(2, 4)) for q in clean}                  # (nf, FF, KW, WS)
        if per:
            tot = sum(Mx[q].max(axis=0) for q in clean)
            i = np.unravel_index(int(np.argmax(tot)), tot.shape)
            v = float(tot[i])
            ics = {q: int(np.argmax(Mx[q][:, i[0], i[1], i[2]])) for q in clean}
        else:
            s = sum(Mx[q] for q in clean)
            j = np.unravel_index(int(np.argmax(s)), s.shape)
            v = float(s[j])
            i = j[1:]
            ics = {q: int(j[0]) for q in clean}
        if v > best:
            best = v
            per_q = {}
            for q in clean:
                sub = A[k][q][ics[q], i[0], :, i[1], :, i[2]]
                fp, sq = np.unravel_index(int(np.argmax(sub)), sub.shape)
                per_q[q] = (float(sub[fp, sq]), cfg['fcgrid'][bi[ics[q]]], cfg['fpmgrid'][fp], D.SQ_VALUES[sq])
            node = dict(w=WS[k], ff=D.FF_VALUES[i[0]], kw=cfg['kwgrid'][i[1]], ws=cfg['wsgrid'][i[2]], q=per_q)
    return best, node


worst = 0.0
for box in RESULT[('c', 'boxes')]:
    pairs, _ = D.box_pairs(box, cfg)
    for (h, g) in UNITS:
        for a in (0.0, 1.0):
            ai = cfg['amps'].index(a)
            dref, _ = D.deviance(Hc, LW[(h, g)], pairs, ai, (0,), (0,))
            Lc, _ = profile(LW[(h, g)], ai, box, CLEAN, False)
            dmine = 2.0*(sum(sat_q(q) for q in CLEAN) - Lc)
            worst = max(worst, abs(float(dref[0]) - dmine))
chk('deviance-identity', worst < 1e-6, f'this file\'s deviance (c) against the program\'s deviance: largest '
    f'difference {worst:.1e} (line 1e-6)')
ncell = {q: int((counts[q, 0] > 0).sum()) for q in CLEAN}
p(f'  cells with pairs in the close bin: ' + ', '.join(f'Q{q + 1} {ncell[q]} of 120' for q in CLEAN))
for box in sorted(set(RESULT[('c', 'boxes')]) | set(RESULT[('a', 'boxes')])):
    for (h, g) in UNITS:
        for a in (0.0, 1.0):
            ai = cfg['amps'].index(a)
            row = []
            for vk, per in (('c', False), ('a', True)):
                L, nd = profile(LW[(h, g)], ai, box, CLEAN, per)
                dv = 2.0*(sum(sat_q(q) for q in CLEAN) - L)
                row.append((vk, dv, nd))
            p(f'  box {box} H0 {h} half {g} amplitude {a:g}: deviance (c) {row[0][1]:.2f}, (a) {row[1][1]:.2f}, '
              f'(c) - (a) {row[0][1] - row[1][1]:.2f}')
            for vk, dv, nd in row:
                p(f'      ({vk}) best node: weight {nd["w"]:g}, far-star {nd["ff"]:g}, scale {nd["kw"]:g}, width '
                  f'{nd["ws"]:g}; ' + '; '.join(f'Q{q + 1} f_c {x[1]:g} factor {x[2]:g} spread {x[3]:g} deviance '
                                               f'{2.0*(sat_q(q) - x[0]):.2f}' for q, x in nd['q'].items()))

# ------------------------------------------------------------ summary
p()
p('SUMMARY')
for vk, vdesc, clean, pas, per in VARIANTS:
    held = RESULT[(vk, 'held')]
    p(f'  ({vk}) {vdesc}: ' + ('HOLDS on the box ' + str(held) if held else 'DOES NOT HOLD'))
    for box in RESULT[(vk, 'boxes')]:
        for (h, g) in UNITS:
            fails = RESULT[(vk, box, h, g)][0]
            p(f'      box {box} H0 {h} half {g}: ' + ('met' if not fails else '; '.join(fails)))
nfail = sum(1 for _, ok in CHK if not ok)
p(f'checks: {len(CHK) - nfail} of {len(CHK)} PASS')

# ------------------------------------------------------------ added after the first results
p()
p('=' * 100)
p('ADDED AFTER THE FIRST RESULTS (variants not named in the plan)')
p('All on the close bin and the existing tables. Boxes named explicitly (no growth rule applied here).')
BOXES2 = ((0.10, 0.35), (0.0, 0.45))


def logmarg(Lw, box, clean, per, ax_name):
    """ln of the amplitude-averaged marginal posterior (amplitudes 0 and 1, weight 1/2 each, as the edge rule) of
    the eccentricity weight ('w') or the second width ('ws'), in log space; = the log evidence at each node with
    every other axis marginalised (flat priors), up to one constant"""
    Ls = []
    for a in (0.0, 1.0):
        P = posterior(Lw, cfg['amps'].index(a), box, clean, (), per)
        S, lz = P['S'], P['lz']
        m = S.ndim - 4
        ax = 0 if ax_name == 'w' else 3 + m
        Ls.append(lse(S, axis=tuple(i for i in range(S.ndim) if i != ax)) - lz)
    return np.logaddexp(Ls[0], Ls[1]) - np.log(2.0)


# (d)
p()
p('VARIANT (d): two clean strata Q1-Q2, each with a companion fraction of its own; Q3 and Q4 outside the posterior')
RES_D = {}
for box in BOXES2:
    fcv = [cfg['fcgrid'][i] for i in D.box_nodes(box, cfg)]
    order = list(np.argsort(fcv))
    fcs = [fcv[i] for i in order]
    p(f'  box f_c {box}')
    for (h, g) in UNITS:
        post = avg2(LW[(h, g)], box, (0, 1), (2, 3), True)
        fails, gr = limits(post, (0, 1), True, box)
        RES_D[(box, h, g)] = fails
        p(f'    H0 {h} half {g}: limits {"MET" if not fails else "NOT MET: " + "; ".join(fails)}'
          + (f'; f_c end above 0.10: {sorted(gr)}' if gr else ''))
        show('eccentricity weight', post['w'], WS)
        show('far-star fraction', post['ff'], AX['ff'])
        show('companion motion scale', post['kw'], AX['kw'])
        show('second width (km/s)', post['ws'], AX['ws'])
        for q in (0, 1):
            show(f'f_c Q{q + 1}', post[f'fc{q}'][order], fcs)
            show(f'noise factor Q{q + 1}', post[f'fpm{q}'], AX['fpm'])
            show(f'spread Q{q + 1}', post[f'sq{q}'], AX['sq'])
        for q in (2, 3):
            show(f'(passenger) noise factor Q{q + 1}', post[f'pfpm{q}'], AX['fpm'])
            show(f'(passenger) f_c Q{q + 1}', post[f'pfc{q}'][order], fcs)
held_d = next((b for b in BOXES2 if all(not RES_D[(b, h, g)] for (h, g) in UNITS)), None)
p('  VARIANT (d): ' + (f'HOLDS (all four limits met in both table sets and both halves on the box {held_d})' if held_d
                       else 'DOES NOT HOLD (on neither box are all four limits met in all four table-set halves)'))

# (e)
p()
p('(e) EACH STRATUM ALONE (own fraction), box (0.0, 0.45): marginals of the shared axes and of its own axes')
box = (0.0, 0.45)
fcv = [cfg['fcgrid'][i] for i in D.box_nodes(box, cfg)]
order = list(np.argsort(fcv))
fcs = [fcv[i] for i in order]
worst = 0.0
for q in ALLQ:
    p(f'  stratum Q{q + 1} alone ({NQ[q]} pairs)')
    for (h, g) in UNITS:
        post = avg2(LW[(h, g)], box, (q,), (), True)
        post_s = avg2(LW[(h, g)], box, (q,), (), False)
        worst = max(worst, max(float(np.max(np.abs(post[k] - post_s[k]))) for k in ('w', 'ff', 'kw', 'ws', f'fpm{q}')))
        p(f'    H0 {h} half {g}:')
        show('eccentricity weight', post['w'], WS)
        show('far-star fraction', post['ff'], AX['ff'])
        show('companion motion scale', post['kw'], AX['kw'])
        show('second width (km/s)', post['ws'], AX['ws'])
        show(f'f_c Q{q + 1}', post[f'fc{q}'][order], fcs)
        show(f'noise factor Q{q + 1}', post[f'fpm{q}'], AX['fpm'])
        show(f'spread Q{q + 1}', post[f'sq{q}'], AX['sq'])
chk('alone-per-equals-shared', worst < 1e-9, f'one stratum alone: own fraction (per) and shared fraction give the same '
    f'marginals, largest difference {worst:.1e} (line 1e-9)')

# (f)
p()
p('(f) LOG EVIDENCE BY NODE, all other axes marginalised (flat priors; amplitudes 0 and 1 averaged as above), as the '
  'difference from the best node, per table set and half. Eccentricity weight 0.10 / 0.15 / 0.20; second width '
  '0 / 0.045 / 0.10 / 0.20 km/s')
FV = (('a', 'Q1-Q3, own fractions', CLEAN, True), ('b', 'Q1-Q2, one fraction', (0, 1), False),
      ('c', 'Q1-Q3, one fraction (registered)', CLEAN, False), ('d', 'Q1-Q2, own fractions', (0, 1), True)) + tuple(
    (f'Q{q + 1}', f'Q{q + 1} alone, own fraction', (q,), True) for q in ALLQ)
worst = 0.0
for box in BOXES2:
    p(f'  box f_c {box}')
    for vk, vdesc, clean, per in FV:
        for (h, g) in UNITS:
            lw = logmarg(LW[(h, g)], box, clean, per, 'w')
            lws = logmarg(LW[(h, g)], box, clean, per, 'ws')
            worst = max(worst, abs(float(lse(lw))), abs(float(lse(lws))))
            p(f'    ({vk}) {vdesc:32s} H0 {h} half {g}: weight ' + ' / '.join(f'{x - lw.max():+.2f}' for x in lw)
              + '; width ' + ' / '.join(f'{x - lws.max():+.2f}' for x in lws))
chk('log-marginals-normalised', worst < 1e-9, f'every log marginal sums to 1 in probability, largest |ln sum| '
    f'{worst:.1e} (line 1e-9)')

# noise factor of (a) on (0, 0.45) and the posterior-mean noise in km/s
SIG_MED = {0: 0.01295, 1: 0.01225, 2: 0.01201}
p()
p('VARIANT (a), box (0.0, 0.45): full marginal of each clean stratum\'s noise factor and the posterior-mean noise in '
  'km/s = posterior-mean factor x the median formal velocity error per axis of the stratum\'s real close pairs, '
  '0.01295 / 0.01225 / 0.01201 km/s for Q1 / Q2 / Q3 (numbers taken from data/dr4_wb1_look_data.txt, '
  'FORMAL VELOCITY ERROR PER AXIS, S0-S2)')
for (h, g) in UNITS:
    post = avg2(LW[(h, g)], (0.0, 0.45), CLEAN, (3,), True)
    p(f'    H0 {h} half {g}:')
    for q in CLEAN:
        v = post[f'fpm{q}']
        mf = float(np.dot(v, AX['fpm']))
        show(f'noise factor Q{q + 1}', v, AX['fpm'])
        p(f'        Q{q + 1}: posterior-mean factor {mf:.2f}; posterior-mean noise {mf*SIG_MED[q]:.4f} km/s')
nfail = sum(1 for _, ok in CHK if not ok)
p(f'checks, all sections: {len(CHK) - nfail} of {len(CHK)} PASS')
io.open(OUTF, 'w', encoding='utf-8', newline='\n').write('\n'.join(LINES) + '\n')
print(f'[run time {time.time() - T0:.0f} s; written {OUTF}]', file=sys.stderr)
