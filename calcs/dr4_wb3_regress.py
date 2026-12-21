# -*- coding: utf-8 -*-
"""
WB3, THE NEW-MODE REGRESSION of calcs/dr4_wb3_decide.py on the merged tables wb3q674w20rnp<P> (H0 67.4; the tables at
73.0 are built by another program and checked by calcs/dr4_wb3_join.py check730). Nothing is written but this
program's own record and its scratch files (a directory of its own, removed by name); no random numbers; the real close
pairs only (data/dr4_wb1_data_B1.npz and its per-pair csv, the close bin). WB2's program and WB3's are never imported
in one process:

  ref <scratch.pkl>   imports calcs/dr4_wb2_decide.py (WB2's module, read only; nothing called that writes). Tables built
                      from the STORED sources only (wb1q674w20rnp<P> scale nodes 0.5-1.4, wb2xq674w20rnp<P> nodes 2.0-4.0,
                      widths 0-0.2) with the arithmetic of WB2's load_run_x (checked bit for bit against load_run_x on a
                      stored table) and the reader's avg_runs. On the grid 7 scale nodes x 4 widths (weight 0.20): WB2's
                      close_posterior and amp_posteriors per half and amplitude, the edge rule's clauses. On the nine-node
                      grid of data/dr4_wb2_look_fit_long.txt (0.25-4.0 x 4 widths): the companion-scale marginal per half
                      and law, compared with that file's printed values (print precision 0.0005).
  new <scratch.pkl> <ref.pkl>   imports calcs/dr4_wb3_decide.py in WB3 mode; its own loader (unit_tables: load_run_x on the
                      merged tables, with the checks grid- and probs-) on the grid 7 x 6. (i) its tables sliced to widths
                      0-0.2 equal the ref's (mark 1e-9); (ii) its close_posterior, amp_posteriors and edge clauses on that
                      sub-grid equal WB2's to 1e-9; (iii) on the full 7 x 6 grid the edge rule on the real close pairs,
                      both halves: no clause may fire; marginals printed. data/dr4_wb2_look_width.txt, when it exists, is
                      listed beside (not parsed: its format was not known when this was written).
  edge                the weight clause: on hand-made posteriors, the copy's edge_clauses_detail and stop_set equal WB2's
                      on two- and three-node weight axes (and fire the clause), and on a one-node axis do not read it
                      while WB2's fires it. Two child processes.
Record: data/dr4_wb3_regress.txt (all) or data/dr4_wb3_regress_edge.txt (edge); never overwritten.
Run: py -X utf8 calcs/dr4_wb3_regress.py all | edge
"""
import sys
import os
sys.dont_write_bytecode = True
import hashlib
import pickle
import subprocess
import time
import re
import numpy as np

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_regress.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
DATA, PAIRS = 'data/dr4_wb1_data_B1.npz', 'data/dr4_wb1_data_B1_pairs.csv'
KW7 = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
KW9 = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
WS4 = (0.0, 0.045, 0.10, 0.20)
H0, W = 674, 0.20
MARK = 1e-9


def files(tag, p_):
    return f'data/stage9i_lpp_t3{tag}_{p_}_BE.npy', f'data/stage9i_tables_t3{tag}_{p_}_BE.npz'


def arith(m):
    """the arithmetic of load_run_x on one stratum's stacked array (dr4_wb2_decide.py load_run_x), verbatim"""
    d = m.shape[:7]
    nb, nc = m.shape[7], m.shape[8]*m.shape[9]
    dims = dict(sh=d, nb=nb, nc=nc, nv=m.shape[8], ng=m.shape[9])
    m = np.ascontiguousarray(m.reshape(-1, nb, nc))
    bad = np.isnan(m)
    assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), 'partial NaN bin'
    sk = bad.all(axis=2)
    assert not sk.any(), 'missing bins'
    m[bad] = 0.0
    return (m.reshape(m.shape[0], nb*nc), sk), dims


def posts(D, F, halves, cfg, counts):
    """per half and amplitude: close_posterior, amp_posteriors; per half the averaged edge posterior and its clauses"""
    Hc = D.H_of(counts, bins=(0,))
    box = (D.FC_LO0, D.FC_HI0)
    pairs, lp = D.box_pairs(box, cfg)
    bi, axes = D.box_nodes(box, cfg), D.axes_of(cfg, box)
    o = {}
    for g in ('A', 'B'):
        Lw = [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in cfg['weights']]
        for a in cfg['truth_amps']:
            ai = cfg['amps'].index(a)
            o[('close', g, a)] = D.close_posterior(Lw, cfg, ai, box, pairs, None)
            o[('amp', g, a)] = D.amp_posteriors(Lw, pairs, lp, ai, (0,), bi, axes)
        ps = [o[('amp', g, a)] if a in cfg['truth_amps'] else
              D.amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), bi, axes) for a in (0.0, 1.0)]
        post = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
        o[('edge', g)] = post
        o[('fires', g)] = D.edge_clauses_detail(post, axes)
    return o


def imp(name):
    _argv = sys.argv
    sys.argv = [_argv[0]]
    D = __import__(name)
    sys.argv = _argv
    D.PRINT['quiet'] = True
    D.RUN['cls'] = 'real'     # the data side refuses the real close pairs to another class; nothing here writes through D
    return D


def ref(path):
    D = imp('dr4_wb2_decide')
    F = D.F
    counts, _, meta = D.load_data(DATA, PAIRS)
    cfgR = D.cfg_of('q')
    res = {}
    t0 = f'wb1q{H0}w20rnp31'
    r0 = D.load_run_x(dict(cfgR, weights=(W,)), t0, 31, W)
    S = np.load(files(t0, 31)[0], mmap_mode='r')
    with np.load(files(t0, 31)[1], allow_pickle=True) as z:
        ag = [float(x) for x in z['A_FINE']]
    src = [ag.index(a) for a in cfgR['amps']]
    same = True
    for q in F.ALLQ:
        (m, sk), dm = arith(np.stack([np.asarray(S[i, q], dtype=float) for i in src]))
        same &= bool(np.array_equal(m, r0['T'][q][0]) and np.array_equal(sk, r0['T'][q][1]) and dm == r0['dims'])
    res['loader_identity'] = same
    del r0, S

    def build(kwset):
        halves = {'A': {}, 'B': {}}
        for hn, mem in (('A', F.HALF_A6), ('B', F.HALF_B6)):
            runs = []
            for p_ in mem:
                S = np.load(files(f'wb1q{H0}w20rnp{p_}', p_)[0], mmap_mode='r')
                X = np.load(files(f'wb2xq{H0}w20rnp{p_}', p_)[0], mmap_mode='r')
                kS = [i for i, v in enumerate((0.25, 0.35, 0.5, 0.7, 1.0, 1.4)) if v in kwset]
                kX = [i for i, v in enumerate((1.4, 2.0, 2.8, 4.0)) if v in kwset and v > 1.4]
                T, dims = {}, None
                for q in F.ALLQ:
                    m = np.stack([np.concatenate([np.asarray(S[i, q], dtype=float)[:, :, :, kS],
                                                  np.asarray(X[i, q], dtype=float)[:, :, :, kX]], axis=3) for i in src])
                    T[q], dims = arith(m)
                    del m
                with np.load(files(f'wb1q{H0}w20rnp{p_}', p_)[1], allow_pickle=True) as z:
                    runs.append(dict(T=T, dims=dims, LNPI=np.asarray(z['LNPI'], float), D2=np.asarray(z['D2']),
                                     fpm=tuple(float(x) for x in z['FPM'])))
            halves[hn][W] = F.avg_runs(runs)
            del runs
        return halves
    h7 = build(KW7)
    cfg74 = dict(cfgR, kwgrid=KW7, wsgrid=WS4, weights=(W,))
    res['p74'] = posts(D, F, h7, cfg74, counts)
    res['t74'] = {g: {q: h7[g][W]['T'][q] for q in F.ALLQ} for g in ('A', 'B')}
    res['cfg74'] = {k: cfg74[k] for k in ('kwgrid', 'wsgrid', 'weights', 'fpmgrid', 'fcgrid', 'amps', 'truth_amps')}
    del h7
    h9 = build(KW9)
    cfg94 = dict(cfgR, kwgrid=KW9, wsgrid=WS4, weights=(W,))
    p9 = posts(D, F, h9, cfg94, counts)
    res['kw9'] = {(g, a): [float(x) for x in p9[('amp', g, a)]['kw'][0]] for g in ('A', 'B') for a in cfg94['truth_amps']}
    res['fires9'] = {g: [x['kind'] for x in p9[('fires', g)]] for g in ('A', 'B')}
    res['checks'] = [(n, ok) for n, ok in F.CHECKS]
    with open(path, 'wb') as f:
        pickle.dump(res, f)


def deq(a, b, path=''):
    """largest |difference| and structural defects between two nested results"""
    if isinstance(a, dict):
        if not isinstance(b, dict) or set(a) != set(b):
            return float('inf'), [f'{path}: keys differ']
        m, d = 0.0, []
        for k in a:
            x, y = deq(a[k], b[k], f'{path}/{k}')
            m, d = max(m, x), d + y
        return m, d
    if isinstance(a, (list, tuple)):
        if len(a) != len(b):
            return float('inf'), [f'{path}: length']
        m, d = 0.0, []
        for i, (x, y) in enumerate(zip(a, b)):
            u, v = deq(x, y, f'{path}[{i}]')
            m, d = max(m, u), d + v
        return m, d
    if isinstance(a, (np.ndarray, float, np.floating)) and not isinstance(a, bool):
        a_, b_ = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        if a_.shape != b_.shape:
            return float('inf'), [f'{path}: shape']
        na, nb = ~np.isfinite(a_), ~np.isfinite(b_)
        if not np.array_equal(na, nb) or not np.array_equal(a_[na], b_[nb]):
            return float('inf'), [f'{path}: non-finite cells differ']
        f = ~na
        return (float(np.max(np.abs(a_[f] - b_[f]))) if f.any() else 0.0), []
    return (0.0, []) if a == b else (float('inf'), [f'{path}: {str(a)[:40]} / {str(b)[:40]}'])


def new(path, refpath):
    D = imp('dr4_wb3_decide')
    F = D.F
    assert not D.WB3_ID and D.TAG2 == 'wb3'
    with open(refpath, 'rb') as f:
        R = pickle.load(f)
    counts, _, meta = D.load_data(DATA, PAIRS)
    cfg = D.cfg_of('q')
    L = []
    t1 = time.time()
    halves, cq = D.unit_tables(cfg, H0, 'n')
    L.append(f'the copy\'s loader on the merged tables (H0 67.4, six populations): {time.time() - t1:.0f} s; grid '
             f'{list(cfg["kwgrid"])} x {list(cfg["wsgrid"])}; weights {list(cfg["weights"])}; hs {list(cfg["hs"])}')
    sub = {}
    dmax, sk_same = 0.0, True
    for g in ('A', 'B'):
        tab = halves[g][W]
        dm = tab['dims']
        sh = tuple(dm['sh'])
        T = {}
        for q in F.ALLQ:
            m, sk = tab['T'][q]
            m4 = np.ascontiguousarray(m.reshape(sh + (-1,))[..., 0:4, :]).reshape(-1, m.shape[1])
            s4 = np.ascontiguousarray(sk.reshape(sh + (-1,))[..., 0:4, :]).reshape(-1, sk.shape[1])
            T[q] = (m4, s4)
            mr, sr = R['t74'][g][q]
            if m4.shape != mr.shape:
                dmax = float('inf')
                continue
            fin = np.isfinite(m4) & np.isfinite(mr)
            dmax = max(dmax, float(np.max(np.abs(m4[fin] - mr[fin]))))
            sk_same &= bool(np.array_equal(s4, sr)) and bool(np.array_equal(np.isfinite(m4), np.isfinite(mr)))
        sub[g] = {W: dict(tab, T=T, dims=dict(dm, sh=sh[:6] + (4,)))}
    c_i = dmax <= MARK and sk_same
    L.append(f'CHECK (i) tables: the merged tables through the copy\'s loader and averaging, widths 0-0.2, against the '
             f'stored sources joined by WB2\'s arithmetic: largest |difference| {dmax:.2e} (mark {MARK:g}); skipped bins and '
             f'non-finite cells alike {sk_same} -> {"PASS" if c_i else "FAIL"}')
    cfg74 = dict(cfg, wsgrid=WS4)
    same_cfg = all(tuple(cfg74[k]) == tuple(R['cfg74'][k]) for k in R['cfg74'])
    p74 = posts(D, F, sub, cfg74, counts)
    # WB2's module reads the weight clause on the one-node axis (it fires there by construction: the reason WB3 does not
    # read it); every other clause of WB2's must be the copy's, the weight clause of WB2's is listed apart
    r74 = dict(R['p74'])
    wfired = {g: [x for x in r74[('fires', g)] if x['kind'] == 'w_stop'] for g in ('A', 'B')}
    for g in ('A', 'B'):
        r74[('fires', g)] = [x for x in r74[('fires', g)] if x['kind'] != 'w_stop']
    L.append(f'  WB2\'s module on the one-node weight axis fires the weight clause (removed from the comparison, the one '
             f'intended difference): ' + str({g: [(x['kind'], x['value'], x['share']) for x in v] for g, v in wfired.items()}))
    dpost, defects = deq(p74, r74)
    c_ii = dpost <= MARK and not defects and same_cfg
    L.append(f'CHECK (ii) posteriors on the sub-grid 7 x 4 (weight 0.20, H0 67.4, both halves, truth amplitudes '
             f'{list(cfg["truth_amps"])}): the copy\'s close_posterior, amp_posteriors and edge clauses against WB2\'s module on '
             f'the stored sources: largest |difference| {dpost:.2e} (mark {MARK:g}); structural defects {defects[:3]}; grids '
             f'passed equal {same_cfg} -> {"PASS" if c_ii else "FAIL"}')
    del sub
    p76 = posts(D, F, halves, cfg, counts)
    fires = {g: [(x['kind'], x['end'], x['value'], round(x['share'], 3)) for x in p76[('fires', g)]] for g in ('A', 'B')}
    c_iii = not any(fires.values())
    L.append(f'CHECK (iii) the edge rule on the real close pairs, H0 67.4, grid 7 x 6, both halves (amplitudes 0 and 1 '
             f'averaged): clauses fired {fires} -> {"PASS (no clause fires)" if c_iii else "FAIL (a clause fires)"}')
    for g in ('A', 'B'):
        e = p76[('edge', g)]
        L.append(f'  half {g} (averaged): companion scale ' + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['kwgrid'], e['kw'][0]))
                 + '; second width ' + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['wsgrid'], e['ws'][0]))
                 + '; top spread ' + ', '.join(f'Q{q + 1} {e[f"sq{q}"][0, -1]:.3f}' for q in D.CLEAN))
        for a in cfg['truth_amps']:
            pa = p76[('amp', g, a)]
            L.append(f'  half {g} law {a:g}: companion scale ' + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['kwgrid'], pa['kw'][0]))
                     + '; second width ' + ', '.join(f'{v:g}:{x:.3f}' for v, x in zip(cfg['wsgrid'], pa['ws'][0])))
    lw = 'data/dr4_wb2_look_width.txt'
    if os.path.isfile(lw):
        t = open(lw, encoding='utf-8').read().splitlines()
        sel = [x for x in t if re.search(r'(companion scale|second width)', x)][:30]
        L.append(f'{lw} exists: its lines on the scale / width marginals, listed for the reader (not parsed):')
        L += ['    ' + x[:220] for x in sel]
    else:
        L.append(f'{lw} does not exist at this run: the comparison with it is NOT made')
    bad = [n for n, ok in F.CHECKS if not ok]
    c_load = not bad
    L.append(f'CHECK loader: the copy\'s checks while loading (grid-<tag>, probs-<tag>, data locks): {len(F.CHECKS)} run, '
             f'failed {bad} -> {"PASS" if c_load else "FAIL"}')
    with open(path, 'wb') as f:
        pickle.dump(dict(lines=L, ok=dict(i=c_i, ii=c_ii, iii=c_iii, load=c_load)), f)


EDGE_CODE = r'''
import sys, pickle, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, 'calcs')
name, outp = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0]]
D = __import__(name)
D.PRINT['quiet'] = True
r = {}
for nw in (1, 2, 3):
    ws = [0.20] if nw == 1 else ([0.15, 0.20] if nw == 2 else [0.10, 0.15, 0.20])
    axes = dict(fpm=[1.0, 2.0], sq=[0.0, 0.3], ws=[0.0, 0.2], kw=[0.5, 1.0], w=ws, fc=[0.0, 0.1, 0.35])
    for end in ('low', 'high'):
        wv = np.zeros((1, nw)); wv[0, 0 if end == 'low' else -1] = 1.0
        post = dict(ws=np.array([[0.95, 0.05]]), kw=np.array([[0.5, 0.5]]), w=wv, fc=np.array([[0.2, 0.6, 0.2]]))
        for q in range(4):
            post['sq%d' % q] = np.array([[0.9, 0.1]]); post['fpm%d' % q] = np.array([[0.9, 0.1]])
        r[(nw, end, 'detail')] = [(x['kind'], x['end'], x['value'], x['share']) for x in D.edge_clauses_detail(post, axes)]
        r[(nw, end, 'stop')] = sorted(map(str, D.stop_set(post, axes, 0)))
with open(outp, 'wb') as f:
    pickle.dump(r, f)
'''


def edge(tmpdir):
    out_ = {}
    env = dict(os.environ)
    env.pop('WB3_AS_WB2', None)
    for name in ('dr4_wb2_decide', 'dr4_wb3_decide'):
        po = os.path.join(tmpdir, f'edge_{name}.pkl')
        subprocess.run([sys.executable, '-X', 'utf8', '-c', EDGE_CODE, name, po], check=True, env=env, cwd=ROOT)
        with open(po, 'rb') as f:
            out_[name] = pickle.load(f)
        os.remove(po)
    a, b = out_['dr4_wb2_decide'], out_['dr4_wb3_decide']
    multi = all(a[k] == b[k] for k in a if k[0] > 1)
    fired = all(any(x[0] == 'w_stop' for x in b[(nw, e, 'detail')]) and any("'w'" in s for s in b[(nw, e, 'stop')])
                for nw in (2, 3) for e in ('low', 'high'))
    one_wb3 = all(not any(x[0] == 'w_stop' for x in b[(1, e, 'detail')]) and not any("'w'" in s for s in b[(1, e, 'stop')])
                  for e in ('low', 'high'))
    one_wb2 = all(any(x[0] == 'w_stop' for x in a[(1, e, 'detail')]) for e in ('low', 'high'))
    rest = all([x for x in a[(1, e, 'detail')] if x[0] != 'w_stop'] == b[(1, e, 'detail')]
               and sorted(s for s in a[(1, e, 'stop')] if "'w'" not in s) == b[(1, e, 'stop')] for e in ('low', 'high'))
    ok = multi and fired and one_wb3 and one_wb2 and rest
    L = [f'CHECK edge-weight-clause: hand-made posteriors (all mass on one end of the weight axis): with two and three '
         f'weight nodes the copy\'s edge_clauses_detail and stop_set equal WB2\'s ({multi}) and fire the weight clause '
         f'({fired}); with one node WB2\'s fires it ({one_wb2}), the copy\'s does not ({one_wb3}), every other clause '
         f'unchanged ({rest}) -> {"PASS" if ok else "FAIL"}']
    for k in sorted(a, key=str):
        L.append(f'    {k}: WB2 {a[k]} | WB3 {b[k]}')
    return L, ok


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode == 'ref':
        return ref(sys.argv[2])
    if mode == 'new':
        return new(sys.argv[2], sys.argv[3])
    if mode not in ('all', 'edge'):
        sys.exit('usage: py -X utf8 calcs/dr4_wb3_regress.py all | edge')
    out = 'data/dr4_wb3_regress.txt' if mode == 'all' else 'data/dr4_wb3_regress_edge.txt'
    if os.path.exists(out):
        sys.exit(f'{out} exists; nothing is overwritten')
    tmpdir = os.path.join('data', f'dr4_wb3_regress_scratch_{os.getpid()}')
    os.makedirs(tmpdir)
    t0 = time.time()
    L = [f'WB3 NEW-MODE REGRESSION ({mode}): the decision program calcs/dr4_wb3_decide.py, H0 67.4',
         'program SHA-256s: ' + ', '.join(f'{n} {hashlib.sha256(open(os.path.join("calcs", n), "rb").read()).hexdigest()}'
                                          for n in ('dr4_wb3_regress.py', 'dr4_wb3_decide.py', 'dr4_wb2_decide.py'))]
    oks = []
    el, eok = edge(tmpdir)
    L += el
    oks.append(eok)
    if mode == 'all':
        env = dict(os.environ)
        env.pop('WB3_AS_WB2', None)
        rp, npth = os.path.join(tmpdir, 'ref.pkl'), os.path.join(tmpdir, 'new.pkl')
        subprocess.run([sys.executable, '-X', 'utf8', 'calcs/dr4_wb3_regress.py', 'ref', rp], check=True, env=env)
        with open(rp, 'rb') as f:
            R = pickle.load(f)
        L.append(f'CHECK ref-loader: this program\'s arithmetic equals WB2\'s load_run_x bit for bit on wb1q{H0}w20rnp31 -> '
                 f'{"PASS" if R["loader_identity"] else "FAIL"}')
        oks.append(R['loader_identity'])
        txt = open('data/dr4_wb2_look_fit_long.txt', encoding='utf-8').read().splitlines()
        got, cur = {}, None
        for ln in txt:
            m = re.match(r'^half ([AB]), law ([0-9.]+):', ln)
            if m:
                cur = (m.group(1), float(m.group(2)))
            m = re.match(r'^\s+companion scale, nine nodes: (.*?); low end', ln)
            if m and cur is not None and cur not in got:
                got[cur] = [float(x.split(':')[1]) for x in m.group(1).split(', ')]
        dmax, n = 0.0, 0
        for k, v in R['kw9'].items():
            if k in got:
                n += 1
                dmax = max(dmax, max(abs(x - y) for x, y in zip(v, got[k])))
        ok9 = n == len(R['kw9']) and dmax <= 0.0005 + 1e-12
        L.append(f'CHECK look-fit-long: the companion-scale marginal on nine nodes per half and law (WB2\'s module, stored '
                 f'sources) against data/dr4_wb2_look_fit_long.txt: {n} of {len(R["kw9"])} found, largest |difference| '
                 f'{dmax:.4f} (print precision, mark 0.0005) -> {"PASS" if ok9 else "FAIL"}; clauses on nine nodes {R["fires9"]}')
        oks.append(ok9)
        bad_ref = [n_ for n_, ok in R['checks'] if not ok]
        L.append(f'CHECK ref-checks: WB2\'s module\'s own checks in the ref process: {len(R["checks"])} run, failed {bad_ref} -> '
                 f'{"PASS" if not bad_ref else "FAIL"}')
        oks.append(not bad_ref)
        subprocess.run([sys.executable, '-X', 'utf8', 'calcs/dr4_wb3_regress.py', 'new', npth, rp], check=True, env=env)
        with open(npth, 'rb') as f:
            N = pickle.load(f)
        L += N['lines']
        oks += list(N['ok'].values())
        for f_ in (rp, npth):
            os.remove(f_)
    os.rmdir(tmpdir)
    L.append(f'run time {time.time() - t0:.0f} s')
    L.append(f'REGRESSION: {"PASS" if all(oks) else "FAIL"} ({sum(oks)} of {len(oks)} checks)')
    with open(out, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))
    sys.exit(0 if all(oks) else 1)


if __name__ == '__main__':
    main()
