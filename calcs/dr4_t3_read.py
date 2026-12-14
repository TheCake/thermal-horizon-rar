# -*- coding: utf-8 -*-
"""
DR4 Test 3, code block B2: the reader (calcs/dr4_t3_spec_B2.md).

Turns the likelihood tables of the fit scripts into the printed numbers of
registration Section 8 (PREREG-DR4-T3T4.md) and the letter
(DETECTION, NULL, LIMIT, SMALL-AMPLITUDE or unnamed), per configuration
k = (family, realization, companion node, noise convention, option);
plus the pair bootstrap of Section 9 and the table-level mocks of Section
11, read from the stored per-bin model log-probabilities.

Combiners. The LNPI-marginal combiner (marg_shared, a_of, d05, lse_cells,
NC_STD, NC_SHR) is taken from calcs/stage11b_r1read.py and the full-sample
ladder read (amarg_dn, A_GRID, E_GRID, prior_eta) from
calcs/stage11h_fcompladder.py. Both scripts run their body on import and
OVERWRITE their committed outputs, so they are not imported with `import`:
their source is parsed (ast) and only the named function definitions and
constant assignments are executed, unchanged (the "minimal wrap" of SPEC
s.2). The pinned-node strata combiner is inline code in stage11h (L125-131,
not a function); lnz_strata() below is that expression with a leading batch
axis and an f_pm subset; its identity with the committed stage11h strings
is gate R2, and the literal inline line is checked present in the source.

Modes (run from the repository root):
  py -X utf8 calcs/dr4_t3_read.py gates               -> data/dr4_t3_gates_R.txt
  py -X utf8 calcs/dr4_t3_read.py letters  [--config C.json]
  py -X utf8 calcs/dr4_t3_read.py bootstrap [--config C.json] [--nboot 2000]
  py -X utf8 calcs/dr4_t3_read.py mocks    [--config C.json] [--nmock 100]
  py -X utf8 calcs/dr4_t3_read.py rebuild  --config C.json [--nboot N]
  letters/bootstrap/mocks -> data/dr4_t3_read_<tag>_<mode>.txt
  rebuild -> data/dr4_t3_read_<tag>_rebuild[_rot][_boot].txt: the tables
  rebuilt from the loader's histogram (current environment, T3_ROT
  included) x the stored cell log-probabilities, printed as letters
  (and with --nboot as bootstrap); with T3_ROT set only this mode runs.
Without --config: letters = the committed EDR3 tables (tag edr3);
bootstrap/mocks = calcs/dr4_t3_cfg_identity.json (strata b2id with their
stored log-probabilities, full sample a2id). The config format is the
dict EDR3_CFG below, as JSON, plus (block B2b, SPEC_B2b): per option
strata 'lpp' (list of .npy, same alpha order as 'tables') and optional
'fpm_nodes' (checked against the tables' FPM key); per full rule
'coarse': true when its amplitude grid is not the registered one;
top-level 'rules' (the transfer rules the full-sample clauses require,
default leak and old), 'generate' (the option mocks are drawn under,
default the first), 'truth_fpm' (override of the truth f_pm node),
'dry_run' (a sentence printed as the first line of a mocks output).
'truth_from' (a strata block of EDR3-configuration tables: the mock truth
cell is their best fit, carried onto the generating tables by node value).
Mocks (Section 11): every quartile drawn per separation bin with the real
counts from the generating realization's strata log-probabilities at the
truth cell; full sample = sum of the quartiles; read with both
realizations under every option, law, node and convention by decide().
When an option lacks registered-grade full-sample tables, DETECTION and
NULL counts are upper bounds and LIMIT/SMALL-AMPLITUDE are bracketed.
Env T3_MOCKMULT=k (mode mocks only, see mock_mult()): every mock holds k
times the real pairs, output data/dr4_t3_read_<tag>_mocks_x<k>.txt; unset
or 1 = the mocks as before.

No DR4 table is read; the pairs come from t3_load('edr3') only.
"""
import argparse, ast, hashlib, io, json, math, os, re, sys, time
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8',
                              errors='replace')

BOOT_SEED = 20261206          # registration Section 9
MOCK_SEED = 20261207          # not fixed by the registration (disclosed)
NBOOT, BOOT_PASS_2000 = 2000, 1900
NMOCK, MOCK_PASS_100 = 100, 90
PROTECTED = ('data/stage11b_r1read.txt', 'data/stage11h_fcompladder.txt')

# ---------------------------------------------------------------- output
_OUT = [None]
def P(s=''):
    print(s, flush=True)
    if _OUT[0] is not None:
        _OUT[0].write(str(s) + '\n'); _OUT[0].flush()

def open_out(path):
    assert path.startswith('data/dr4_t3_read_') or \
        path == 'data/dr4_t3_gates_R.txt', path
    _OUT[0] = io.open(path, 'w', encoding='utf-8')

# ------------------------------------------------- combiners via ast
def ast_take(path, funcs=(), consts=(), inject=None):
    """Execute ONLY the named top-level defs / constant assignments of a
    script (its body is not run). Returns (namespace, sha256[:16])."""
    src = io.open(path, encoding='utf-8').read()
    tree = ast.parse(src)
    keep, seen = [], set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in funcs:
            keep.append(node); seen.add(node.name)
        elif isinstance(node, ast.Assign) and all(
                isinstance(t, ast.Name) and t.id in consts
                for t in node.targets):
            keep.append(node); seen.update(t.id for t in node.targets)
    miss = set(funcs) | set(consts)
    miss -= seen
    assert not miss, f'{path}: not found at top level: {miss}'
    ns = dict(np=np, math=math, logsumexp=logsumexp)
    ns.update(inject or {})
    exec(compile(ast.Module(body=keep, type_ignores=[]), path, 'exec'), ns)
    return ns, hashlib.sha256(src.encode('utf-8')).hexdigest()[:16], src

C11B, H11B, SRC11B = ast_take(
    'calcs/stage11b_r1read.py',
    funcs=('lse_cells', 'a_of', 'marg_shared', 'marg_indep', 'd05'),
    consts=('NC_STD', 'NC_SHR'))
C11H, H11H, SRC11H = ast_take(
    'calcs/stage11h_fcompladder.py', funcs=('amarg_dn', 'lse_cells'),
    consts=('A_GRID', 'E_GRID', 'prior_eta', 'NC_STD', 'NC_SHR'))
lse_cells = C11H['lse_cells']
PRIOR_ETA = C11H['prior_eta']
# the inline pinned-node lines of stage11h that lnz_strata() batches
INLINE_11H = ('S = S + lse_cells(ALL[ai, qi, fi], (1, 3), NC_STD)',
              'lnZf[ai] = logsumexp(S) - math.log(NC_SHR)')
assert all(s in SRC11H for s in INLINE_11H), 'stage11h inline ladder moved'

# ---------------------------------------------------------- configs
FCOMP_GRID = [0.0, 0.10, 0.20, 0.35, 0.50, 0.70]
FPM_NODES = [1.2, 1.5, 1.8, 2.1, 2.4, 3.0]
STRATA_EDR3 = dict(
    tables=['data/stage9i_tables_{seed}_{law}.npz#STD#A_FINE',
            'data/stage9j_tables_{seed}_{law}.npz#STDX#A_EXT'],
    lpp=None)
EDR3_CFG = dict(
    tag='edr3', laws=['simple', 'BE'], seeds=[31, 101],
    nodes=[0.10, 0.20, 0.35], fcomp_grid=FCOMP_GRID, fpm_nodes=FPM_NODES,
    clean=[0, 1, 2],
    options={'base': dict(
        strata=STRATA_EDR3,
        full={'leak': dict(cube='data/stage7j_cube_full_lker_{seed}_{law}.npy',
                           lpp=None, agrid=[0.0, 0.5, 1.0, 1.5, 2.0]),
              'old': dict(cube='data/stage7j_cube_full_photow3_{seed}_{law}.npy',
                          lpp=None, agrid=[0.0, 0.5, 1.0, 1.5, 2.0])})})
A2ID_CFG = json.loads(json.dumps(EDR3_CFG))
A2ID_CFG['tag'] = 'a2id'
IDENTITY_CFG = 'calcs/dr4_t3_cfg_identity.json'   # strata b2id + full a2id
A2ID_CFG['options']['base']['full']['leak'] = dict(
    cube='data/stage7j_cube_full_lker_t3a2id_{seed}_{law}.npy',
    lpp='data/stage7j_logpp_full_lker_t3a2id_{seed}_{law}.npy',
    agrid=[0.0, 0.5, 1.0, 1.5, 2.0])

# ------------------------------------------------------- table loading
def _npkey(spec, seed, law):
    parts = spec.format(seed=seed, law=law).split('#')
    return parts[0], parts[1:]

def load_strata(scfg, seed, law):
    """-> ALL (A, NQ, FC, FF, FPM, KW, SQ, WS), agrid, LNPI"""
    tabs, grids, lnpi = [], [], None
    for spec in scfg['tables']:
        path, (key, gkey) = _npkey(spec, seed, law)
        z = np.load(path, allow_pickle=True)
        tabs.append(z[key]); grids.append(np.asarray(z[gkey], float))
        if lnpi is None:
            lnpi = z['LNPI']
        else:
            assert np.array_equal(lnpi, z['LNPI'])
    return np.concatenate(tabs, axis=0), np.concatenate(grids), lnpi

def load_strata_lpp(scfg, seed, law):
    """the stratified log-probabilities, one entry per table of
    scfg['tables'] (same alpha order), each (A_part, NQ, FC, FF, FPM, KW,
    SQ, WS, NB, NV, NG); concatenated along alpha"""
    if not scfg.get('lpp'):
        return None
    parts = []
    for spec in scfg['lpp']:
        path, keys = _npkey(spec, seed, law)
        if keys:
            parts.append(np.load(path, allow_pickle=True)[keys[0]])
        else:
            parts.append(np.load(path, mmap_mode='r'))
    return np.concatenate(parts, axis=0) if len(parts) > 1 else parts[0]

def strata_fpm(scfg, seed, law, fallback):
    """the f_pm nodes of a strata table set: the tables' own FPM key when
    stored (every part must agree), else scfg['fpm_nodes'], else the
    config-level fallback"""
    got = None
    for spec in scfg['tables']:
        path, _ = _npkey(spec, seed, law)
        z = np.load(path, allow_pickle=True)
        if 'FPM' in z.files:
            f = [float(v) for v in z['FPM']]
            assert got is None or np.allclose(got, f), (path, got, f)
            got = f
    want = scfg.get('fpm_nodes')
    if got is not None and want:
        assert np.allclose(got, want), ('fpm_nodes of config vs table',
                                        want, got)
    return list(got if got is not None else (want or fallback))

def strata_mats(LPS):
    """(A, NQ, FC, FF, FPM, KW, SQ, WS, NB, NV, NG) log-probabilities ->
    (mats, shp, skip): mats[q] = contiguous (A*FC*FF*FPM*KW*SQ*WS, nb)
    float64 with a skipped separation bin (NaN over the whole bin, the
    fitter's skip) set to 0; skip[q] = (rows, NB) bool; shp = table shape
    (A, NQ, FC, FF, FPM, KW, SQ, WS)"""
    nsb = LPS.shape[-3]
    nb = int(np.prod(LPS.shape[-3:]))
    mats, skip = [], []
    for q in range(LPS.shape[1]):
        m = np.array(LPS[:, q], dtype=float).reshape(-1, nb)
        bad = np.isnan(m).reshape(m.shape[0], nsb, -1)
        assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), \
            'a NaN that does not fill a whole separation bin'
        skip.append(bad.all(axis=2))
        m[np.isnan(m)] = 0.0
        mats.append(np.ascontiguousarray(m))
    return mats, tuple(LPS.shape[:-3]), skip

# --------------------------------------------- the batched combiners
def lnz_strata(ALLb, fi, strata, fsub):
    """stage11h pinned-node ladder (L125-131) with a batch axis:
    ALLb (B, A, NQ, FC, FF, FPM, KW, SQ, WS) -> lnZ (B, A) for the joint
    of `strata` (shared FF, KW, WS; per-stratum FPM, SQ), the companion
    fraction pinned at index fi, f_pm restricted to fsub."""
    T = ALLb[:, :, :, fi][:, :, :, :, fsub]
    nc = len(fsub)*T.shape[6]
    nshr = T.shape[3]*T.shape[5]*T.shape[7]
    S = 0.0
    for qi in strata:      # T[:, :, qi] = (B, A, FF, FPM, KW, SQ, WS)
        S = S + lse_cells(T[:, :, qi], (3, 5), nc)
    return logsumexp(S, axis=(2, 3, 4)) - math.log(nshr)

def fpm_top_strata(ALLb, fi, strata, fsub):
    """posterior mass on the top f_pm node of each stratum's own f_pm
    in the joint fit of `strata` (flat over alpha) -> {q: (B,)}"""
    T = ALLb[:, :, :, fi][:, :, :, :, fsub]
    nc = len(fsub)*T.shape[6]
    L = {qi: lse_cells(T[:, :, qi], (3, 5), nc) for qi in strata}
    out = {}
    for qi in strata:
        oth = 0.0
        for qj in strata:
            if qj != qi:
                oth = oth + L[qj]
        M = logsumexp(T[:, :, qi], axis=5)            # (B,A,FF,FPM,KW,WS)
        J = (oth[:, :, :, None] if np.ndim(oth) else oth) + M
        lz = logsumexp(J, axis=(1, 2, 4, 5))          # (B, FPM)
        out[qi] = np.exp(lz[:, -1] - logsumexp(lz, axis=1))
    return out

def fpm_mean_strata(ALLb, fi, strata, fsub, fvals):
    """posterior mean of each stratum's own f_pm in the joint fit of
    `strata` (flat over alpha, companion fraction pinned at index fi;
    the marginalization of fpm_top_strata) -> {q: (B,)}"""
    T = ALLb[:, :, :, fi][:, :, :, :, fsub]
    nc = len(fsub)*T.shape[6]
    L = {qi: lse_cells(T[:, :, qi], (3, 5), nc) for qi in strata}
    fv = np.asarray(fvals, float)[fsub]
    out = {}
    for qi in strata:
        oth = 0.0
        for qj in strata:
            if qj != qi:
                oth = oth + L[qj]
        M = logsumexp(T[:, :, qi], axis=5)            # (B,A,FF,FPM,KW,WS)
        J = (oth[:, :, :, None] if np.ndim(oth) else oth) + M
        lz = logsumexp(J, axis=(1, 2, 4, 5))          # (B, FPM)
        w = np.exp(lz - logsumexp(lz, axis=1, keepdims=True))
        out[qi] = (w*fv).sum(axis=1)
    return out

FPM_SWITCH = 5.0   # registration switch: mean posterior f_pm threshold

FULL_FC, FULL_FPM = 4, 7     # axes of the batched full cube (B, A, E, WR,
                             # FC, FC0, FF, FPM, KW, SQ)

def lnz_full(cubeb, fi, fsub):
    """stage11h full-sample read: prior_eta on E, companion pinned at fi,
    every other axis summed (logsumexp; amarg_dn's exp/sum without its
    1e-300 floor) -> (B, A) and the top-f_pm mass (B,)"""
    assert cubeb.ndim == 10, cubeb.shape
    cb = cubeb + PRIOR_ETA.reshape((1, 1, 2) + (1,)*7)
    sl = cb[:, :, :, :, fi][:, :, :, :, :, :, fsub]  # FPM -> axis 6
    lnz = logsumexp(sl, axis=(2, 3, 4, 5, 6, 7, 8))
    lf = logsumexp(sl, axis=(1, 2, 3, 4, 5, 7, 8))
    top = np.exp(lf[:, -1] - logsumexp(lf, axis=1))
    return lnz, top

# ------------------------------------------------- printed numbers
def r2(x):
    """compared as printed, to two decimals"""
    x = np.atleast_1d(np.asarray(x, float))
    return np.array([float(f'{v:.2f}') for v in x])

def amp(lnz, grid):
    im = np.argmax(lnz, axis=1)
    a = grid[im]
    best = lnz[np.arange(len(im)), im]
    w = np.exp(lnz - logsumexp(lnz, axis=1, keepdims=True))
    return dict(a=a, mean=(w*grid).sum(axis=1), best=best,
                top=(im == len(grid)-1), lnz=lnz)

def xmin(st, grid, thr):
    sel = grid >= thr - 1e-9
    return np.min(st['best'][:, None] - st['lnz'][:, sel], axis=1)

def numbers(S, Q, F, gS, gF):
    """S: lnZ_S (B,A); Q: list of 3 lnZ (or None = stand-in);
    F: {rule: lnZ (B,A)} -> dict of (B,) arrays (unrounded)"""
    i0 = int(np.argmin(np.abs(gS)))
    s = amp(S, gS)
    n = dict(aS=s['a'], mS=s['mean'], D0=s['best'] - S[:, i0],
             X05=xmin(s, gS, 0.5), X01=xmin(s, gS, 0.1), topS=s['top'])
    # deficit of every node (the mock gates' 'not excluded' reads it)
    n['_ex'] = {round(float(a), 6): s['best'] - S[:, j]
                for j, a in enumerate(gS)}
    tops = [s['top']]
    if Q is not None:
        for j, lq in enumerate(Q, 1):
            q = amp(lq, gS)
            n[f'a{j}'] = q['a']; n[f'm{j}'] = q['mean']; tops.append(q['top'])
    for t, lf in F.items():
        f = amp(lf, gF[t])
        n[f'aF_{t}'] = f['a']; n[f'mF_{t}'] = f['mean']
        n[f'X01F_{t}'] = xmin(f, gF[t], 0.1); tops.append(f['top'])
    n['top'] = np.any(np.array(tops), axis=0)
    return n

def clauses(n, rules, standin=False):
    """per-k clause truth values on printed numbers -> {letter: [(name,
    bool array)]}; the 'not NULL' parts are global and added later"""
    R = {k: r2(v) for k, v in n.items()
         if k not in ('top', 'topS') and not k.startswith('_')}
    det = [('a_S>=0.5', R['aS'] >= 0.5), ('D0>=25', R['D0'] >= 25)]
    if not standin:
        det += [(f'a_{j}>0', R[f'a{j}'] > 0) for j in (1, 2, 3)]
    det += [(f'a_F,{t}>=0.1', R[f'aF_{t}'] >= 0.1) for t in rules]
    det += [('no grid-top maximum', ~n['top'])]
    nul = [('X01>=10', R['X01'] >= 10)] + \
          [(f'X01_F,{t}>=10', R[f'X01F_{t}'] >= 10) for t in rules]
    lim = [('X05>=10', R['X05'] >= 10), ('D0<10', R['D0'] < 10)]
    sma = [('X05>=10', R['X05'] >= 10), ('D0>=10', R['D0'] >= 10)]
    return {'DETECTION': det, 'NULL': nul, 'LIMIT': lim,
            'SMALL-AMPLITUDE': sma}

LETTERS = ('DETECTION', 'NULL', 'LIMIT', 'SMALL-AMPLITUDE')
# suffix of the letter lines when the config has the key "descriptive"
DESC_TAG = ' [descriptive: Test 3 has stopped, no letter fires]'

def decide(per_k):
    """per_k: {k: clause dict}; returns (letter (B,) array of str,
    holds {letter: (B,) bool over every k})"""
    holds = {}
    for L in LETTERS:
        h = None
        for cl in per_k.values():
            for _, v in cl[L]:
                h = v if h is None else (h & v)
        holds[L] = h
    holds['LIMIT'] = holds['LIMIT'] & ~holds['NULL']
    holds['SMALL-AMPLITUDE'] = holds['SMALL-AMPLITUDE'] & ~holds['NULL']
    B = len(holds['NULL'])
    let = np.array(['unnamed']*B, dtype=object)
    for L in LETTERS:             # mutually exclusive by construction
        let[holds[L] & (let == 'unnamed')] = L
    nfire = sum(holds[L].astype(int) for L in LETTERS)
    assert np.all(nfire <= 1), 'two letters at once: logic error'
    return let, holds

# --------------------------------------------------- the evaluation
def conventions(fpm_nodes):
    f = np.asarray(fpm_nodes)
    return {'ext': list(range(len(f))),
            'env1.5': [i for i, v in enumerate(f) if v <= 1.5 + 1e-9],
            'env1.8': [i for i, v in enumerate(f) if v <= 1.8 + 1e-9]}

def eval_tables(cfg, ALLb, gS, cubes, gF, standin=False, nodes=None,
                convs=None, fpm_nodes=None):
    """one (option, law, seed): ALLb (B,...) or None (stand-in: S := full
    leak), cubes {rule: (B, ...)} -> {(node, conv): (numbers, clauses,
    fpm top-mass max)}; fpm_nodes = the option's f_pm nodes (default the
    config's)"""
    fg = list(cfg['fcomp_grid'])
    fpm_nodes = list(fpm_nodes or cfg['fpm_nodes'])
    if ALLb is not None:
        assert ALLb.shape[5] == len(fpm_nodes), (ALLb.shape, fpm_nodes)
    for cb in cubes.values():
        assert cb.shape[FULL_FPM] == len(fpm_nodes), (cb.shape, fpm_nodes)
    CV = conventions(fpm_nodes)
    out = {}
    for node in (nodes or cfg['nodes']):
        fi = int(np.argmin(np.abs(np.asarray(fg) - node)))
        for cv in (convs or CV):
            fsub = CV[cv]
            F, tops = {}, []
            for t, cb in cubes.items():
                F[t], tp = lnz_full(cb, fi, fsub); tops.append(tp)
            if standin:
                S, Q, gs = F['leak'], None, gF['leak']
            else:
                cl = cfg['clean']
                S = lnz_strata(ALLb, fi, cl, fsub)
                Q = [lnz_strata(ALLb, fi, (q,), fsub) for q in cl]
                gs = gS
                tops += list(fpm_top_strata(ALLb, fi, cl, fsub).values())
                for q in cl:
                    tops += list(fpm_top_strata(ALLb, fi, (q,),
                                                fsub).values())
            n = numbers(S, Q, F, gs, gF)
            out[(node, cv)] = (n, clauses(n, list(cubes), standin),
                               np.max(np.array(tops), axis=0))
    return out

def fmt_k(n, b, rules, standin):
    g = lambda k: float(n[k][b])
    s = (f"a_S {g('aS'):.2f} ({g('mS'):.2f}) D0 {g('D0'):+.2f} "
         f"X05 {g('X05'):+.2f} X01 {g('X01'):+.2f}")
    if not standin:
        s += ' | ' + ' '.join(f"a_{j} {g(f'a{j}'):.2f} ({g(f'm{j}'):.2f})"
                              for j in (1, 2, 3))
    for t in rules:
        s += (f" | {t}: a_F {g(f'aF_{t}'):.2f} ({g(f'mF_{t}'):.2f}) "
              f"X01_F {g(f'X01F_{t}'):+.2f}")
    s += f" | top {'YES' if n['top'][b] else 'no'}"
    return s

def load_option(cfg, opt, law, seed, need_lpp=False):
    """-> ALL, gS, LNPI, cubes, gF, lpps, fpm (the option's f_pm nodes)"""
    oc = cfg['options'][opt]
    ALL, gS, LNPI = load_strata(oc['strata'], seed, law)
    fpm = strata_fpm(oc['strata'], seed, law, cfg['fpm_nodes'])
    cubes, gF, lpps = {}, {}, {}
    for t, fc in (oc.get('full') or {}).items():
        cubes[t] = np.load(fc['cube'].format(seed=seed, law=law))
        gF[t] = np.asarray(fc['agrid'], float)
        assert cubes[t].shape[0] == len(gF[t]), (t, cubes[t].shape)
        if fc.get('lpp'):
            lpps[t] = fc['lpp'].format(seed=seed, law=law)
    return ALL, gS, LNPI, cubes, gF, lpps, fpm

def full_complete(cfg, opt):
    """the full-sample clauses of Section 8 are registered-grade for an
    option only if every required transfer rule (cfg 'rules', default
    leak and old) has a cube AND stored log-probabilities and is not
    flagged 'coarse' (an amplitude grid other than the registered fine
    one) -> (bool, reason)"""
    full = cfg['options'][opt].get('full') or {}
    miss = []
    for t in cfg.get('rules', ['leak', 'old']):
        fc = full.get(t)
        if not fc:
            miss.append(f'rule {t} absent')
        elif not fc.get('lpp'):
            miss.append(f'rule {t} has no log-probabilities')
        elif fc.get('coarse'):
            miss.append(f'rule {t} only on a coarse amplitude grid')
    return (not miss), '; '.join(miss)

def run_letters(cfg, verbose=True, tables=None):
    """tables: None (the stored tables, load_option) or a dict
    {(opt, law, seed): load_option-shaped tuple} (mode rebuild)"""
    rules = None
    per_k, edge = {}, []
    for opt in cfg['options']:
        for law in cfg['laws']:
            for seed in cfg['seeds']:
                ALL, gS, _, cubes, gF, _, fpm = load_option(
                    cfg, opt, law, seed) if tables is None else \
                    tables[(opt, law, seed)]
                rules = list(cubes)
                res = eval_tables(cfg, ALL[None], gS,
                                  {t: c[None] for t, c in cubes.items()}, gF,
                                  fpm_nodes=fpm)
                for (node, cv), (n, cl, tm) in res.items():
                    k = (law, seed, node, cv, opt)
                    per_k[k] = cl
                    if verbose:
                        P(f"  [{law:<6} {seed:>3} | node {node:.2f} | {cv:<6}"
                          f" | {opt}] {fmt_k(n, 0, rules, False)} | f_pm "
                          f"top mass max {float(tm[0]):.3f}")
                    if cv == 'ext' and tm[0] > 0.5:
                        edge.append((k, float(tm[0])))
                # posterior mean f_pm per clean quartile, joint clean-strata
                # fit, extended grid (the registration's switch number)
                CV = conventions(fpm)
                for node in cfg['nodes']:
                    fi = int(np.argmin(np.abs(np.asarray(cfg['fcomp_grid'])
                                              - node)))
                    mq = fpm_mean_strata(ALL[None], fi, cfg['clean'],
                                         CV['ext'], fpm)
                    vals = [float(mq[q][0]) for q in cfg['clean']]
                    FPM_MEANS.append(((law, seed, node, 'ext', opt),
                                      float(np.mean(vals))))
                    if verbose:
                        P(f"  [{law:<6} {seed:>3} | node {node:.2f} | ext    "
                          f" | {opt}] posterior mean f_pm, clean quartiles: "
                          + ' '.join(f'Q{q+1} {v:.2f}' for q, v in
                                     zip(cfg['clean'], vals))
                          + f" | mean {float(np.mean(vals)):.2f}")
    let, holds = decide(per_k)
    return let[0], holds, per_k, edge

FPM_MEANS = []

def fpm_switch_line():
    k, x = max(FPM_MEANS, key=lambda t: t[1])
    return (f"largest clean-quartile mean of posterior f_pm over the "
            f"extended-grid configurations: {x:.2f} (k = {k[0]} {k[1]} "
            f"node {k[2]:.2f} {k[3]} {k[4]}) -> second-set reach gates "
            f"apply as well: {'yes' if x >= FPM_SWITCH else 'no'} "
            f"(threshold {FPM_SWITCH:.1f})")

def explain(per_k, node=None, maxk=4):
    """for each letter: the clauses that fail, with the k where they do"""
    for L in LETTERS:
        fails = {}
        for k, cl in per_k.items():
            if node is not None and abs(k[2] - node) > 1e-9:
                continue
            for name, v in cl[L]:
                if not v[0]:
                    fails.setdefault(name, []).append(k)
        where = '' if node is None else f' at node {node:.2f}'
        if not fails:
            P(f"    {L}: every clause holds in every k{where}")
        for name, ks in fails.items():
            ex = ', '.join(f'{k[0]} {k[1]} {k[2]:.2f} {k[3]}'
                           for k in ks[:maxk])
            P(f"    {L}: clause '{name}' fails in {len(ks)} k{where} "
              f"(e.g. {ex})")

# ---------------------------------------------- pairs and histograms
_PAIRS = {}
def pairs(cfg):
    """per-pair cell indices from t3_load(): full-sample bin
    (sepbin*NV*NG + v*NG + g) and quality stratum (stage9i L380-384).
    Config key "source": "edr3" (default, t3_load('edr3', 'scale:1')) or
    "dr4" (t3_load('dr4', 'table'): the pulled DR4 rows in env T3_PULLDIR,
    through calcs/dr4_t3_build.py)"""
    if 'p' in _PAIRS:
        return _PAIRS['p']
    from dr4_t3_loader import t3_load, SBINS, VE, GE, NV, NG
    src = cfg.get('source', 'edr3')
    assert src in ('edr3', 'dr4'), src
    L = t3_load('edr3', 'scale:1') if src == 'edr3' else \
        t3_load('dr4', 'table')
    assert L['vt_d'] is not None, \
        'source dr4 without pull B: no velocities, no per-pair cells'
    s, vt, gm, qual = L['s_d'], L['vt_d'], L['gam_d'], L['qual']
    n = len(s)
    sb = np.full(n, -1)
    for bi, b in enumerate(SBINS):
        sb[(s >= b[0]) & (s < b[1])] = bi
    x = np.clip(vt, 0.021, 5.9)
    vi = np.searchsorted(VE, x, side='right') - 1
    gi = np.searchsorted(GE, gm, side='right') - 1
    gi[gm == GE[-1]] = NG - 1
    ok = (sb >= 0) & (vi >= 0) & (vi < NV) & (gi >= 0) & (gi < NG)
    assert ok.all(), int((~ok).sum())
    cell = sb*NV*NG + vi*NG + gi
    qs_ = np.percentile(qual, [25, 50, 75])
    qm = [qual <= qs_[0], (qual > qs_[0]) & (qual <= qs_[1]),
          (qual > qs_[1]) & (qual <= qs_[2]), qual > qs_[2]]
    strat = np.select(qm, [0, 1, 2, 3], -1)
    assert (strat >= 0).all()
    nb = len(SBINS)*NV*NG
    h = np.bincount(cell, minlength=nb).reshape(len(SBINS), NV, NG)
    same = all(np.array_equal(h[bi], L['data_2d'][bi].astype(np.int64))
               for bi in range(len(SBINS)))
    shape = (len(SBINS), NV, NG)
    # per-quartile data histograms from the per-pair cells (the mocks'
    # pair counts per quartile and separation bin)
    dq = {q: np.bincount(cell[strat == q], minlength=nb).reshape(shape)
          for q in range(4)}
    _PAIRS['p'] = dict(n=n, cell=cell, strat=strat, nb=nb, same=same,
                       data_2d=L['data_2d'], shape=shape, dq=dq, L=L)
    return _PAIRS['p']

def hist_from_idx(pp, idx, mask=None):
    c = pp['cell'][idx] if mask is None else pp['cell'][idx][mask[idx]]
    return np.bincount(c, minlength=pp['nb']).astype(float)

def lpp_matrix(path):
    """stored log-probabilities -> (cells, nb) with a skipped separation
    bin (NaN, never added to the cube) set to 0"""
    L = np.load(path, mmap_mode='r')
    M = np.array(L, dtype=float).reshape(-1, int(np.prod(L.shape[-3:])))
    bad = np.isnan(M)
    if bad.any():
        # a NaN must fill a whole separation bin (the fitter's skip)
        nbin = L.shape[-3]
        Bk = bad.reshape(M.shape[0], nbin, -1)
        assert np.all(Bk.all(axis=2) | (~Bk).all(axis=2)), path
        M[bad] = 0.0
    return M, tuple(L.shape[:-3])

def cubes_from_hist(H, M, shp):
    """H (B, nb) @ log-probabilities -> (B,) + grid shape"""
    return (H @ M.T).reshape((H.shape[0],) + shp)

def strata_from_hist(Hq, mats, shp):
    """Hq {q: (B, nb)}; mats from strata_mats() -> lnL tables (B,) + shp
    (A, NQ, FC, FF, FPM, KW, SQ, WS); a quartile absent from Hq stays 0"""
    B = next(iter(Hq.values())).shape[0]
    out = np.zeros((B,) + shp)
    for q, H in Hq.items():
        out[:, :, q] = (H @ mats[q].T).reshape((B, shp[0]) + shp[2:])
    return out

# --------------------------------------------------------- bootstrap
def boot_hists(pp, nboot, strata_needed, identity=False):
    rng = np.random.default_rng(BOOT_SEED)
    n = pp['n']
    Hf = np.zeros((nboot, pp['nb']))
    Hq = {q: np.zeros((nboot, pp['nb'])) for q in strata_needed}
    for b in range(nboot):
        idx = np.arange(n) if identity else rng.integers(0, n, n)
        Hf[b] = hist_from_idx(pp, idx)
        for q in strata_needed:
            Hq[q][b] = hist_from_idx(pp, idx, pp['strat'] == q)
    return Hf, Hq

def run_bootstrap(cfg, nboot, tables=None, strict=True):
    """tables: None, or the rebuilt tables of mode rebuild (the data
    letter is then read from them; the identity guard still compares the
    stored tables with the loader's histogram, asserted only if strict)"""
    pp = pairs(cfg)
    P(f"pairs from t3_load('{cfg.get('source', 'edr3')}'): {pp['n']}; "
      f"per-pair cells rebuild the "
      f"loader histograms exactly: {pp['same']}")
    standin = any(not cfg['options'][o]['strata'].get('lpp')
                  for o in cfg['options'])
    if standin:
        P("STAND-IN: no stratified log-probability table in the config; the "
          "clean-strata role is played by the full sample (leakage rule), "
          "the quartile clauses are not evaluated, and only rules with "
          "stored log-probabilities enter. This is NOT the registered "
          "letter; it exercises the machinery.")
    cl = cfg['clean']
    if not standin:
        inc = [f'{o}: {why}' for o in cfg['options']
               for ok, why in [full_complete(cfg, o)] if not ok]
        if inc:
            P("NOTE: the full-sample clauses use only the rules present ("
              + ' | '.join(inc) + "); the letter below is the machinery's, "
              "not a registered-grade letter.")
    t0 = time.time()
    Hf, Hq = boot_hists(pp, nboot, [] if standin else cl)
    P(f"{nboot} resamples drawn (seed {BOOT_SEED}) in {time.time()-t0:.0f} s")
    data_k, boot_k = {}, {}
    rules_used = None
    for opt in cfg['options']:
        oc = cfg['options'][opt]
        for law in cfg['laws']:
            for seed in cfg['seeds']:
                ALL, gS, _, cubes, gF, lpps, fpm = load_option(cfg, opt, law,
                                                               seed)
                ALLd, cubesd = (ALL, cubes) if tables is None else \
                    (tables[(opt, law, seed)][0], tables[(opt, law, seed)][3])
                if standin:
                    rules = [t for t in cubes if t in lpps]
                    assert 'leak' in rules, 'stand-in needs the leak lpp'
                else:
                    rules = list(cubes)
                    missing = [t for t in rules if t not in lpps]
                    assert not missing, f'no lpp for rule(s) {missing}'
                rules_used = rules
                res_d = eval_tables(cfg, None if standin else ALLd[None], gS,
                                    {t: cubesd[t][None] for t in rules}, gF,
                                    standin, fpm_nodes=fpm)
                for key, (n, c, _) in res_d.items():
                    data_k[(law, seed) + key + (opt,)] = c
                Ms = {t: lpp_matrix(lpps[t]) for t in rules}
                if not standin:
                    mats, shp, _ = strata_mats(
                        load_strata_lpp(oc['strata'], seed, law))
                    assert shp == ALL.shape, (shp, ALL.shape)
                    # identity guard: each pair once rebuilds the clean-
                    # strata tables from the stored log-probabilities
                    _, H0q = boot_hists(pp, 1, cl, identity=True)
                    A0 = strata_from_hist(H0q, mats, shp)[0]
                    d0 = float(np.max(np.abs(A0[:, cl] - ALL[:, cl])))
                    P(f"  [{opt} {law} {seed}] strata identity rebuild "
                      f"max|diff| = {d0:.2e} (bar 1e-9)")
                    assert d0 <= 1e-9 or not strict, \
                        'stratified lpp does not rebuild'
                CH = 100
                acc = {}
                for b0 in range(0, nboot, CH):
                    sl = slice(b0, min(b0+CH, nboot))
                    cb = {t: cubes_from_hist(Hf[sl], *Ms[t]) for t in rules}
                    Ab = None if standin else strata_from_hist(
                        {q: Hq[q][sl] for q in cl}, mats, shp)
                    res = eval_tables(cfg, Ab, gS, cb, gF, standin,
                                      fpm_nodes=fpm)
                    for key, (n, c, _) in res.items():
                        acc.setdefault(key, []).append(c)
                for key, lst in acc.items():
                    merged = {L: [(nm, np.concatenate([x[L][i][1]
                                                       for x in lst]))
                                  for i, (nm, _) in enumerate(lst[0][L])]
                              for L in LETTERS}
                    boot_k[(law, seed) + key + (opt,)] = merged
                P(f"  [{opt} {law} {seed}] {nboot} resamples read "
                  f"({time.time()-t0:.0f} s)")
    let_d, hold_d = decide(data_k)
    let_b, hold_b = decide(boot_k)
    # 95% (L861); 1,900 of the registered 2,000
    BOOT_PASS = BOOT_PASS_2000 if nboot == NBOOT else math.ceil(0.95*nboot)
    P('')
    P(f"letter on the data{' (stand-in)' if standin else ''}"
      f"{DESC_TAG if cfg.get('descriptive') else ''}: {let_d[0]}")
    for L in LETTERS:
        nb_ = int(hold_b[L].sum())
        P(f"  {L:<16} data {'holds' if hold_d[L][0] else 'fails'}; "
          f"resamples where the whole conjunction holds: {nb_} / {nboot} "
          f"(share {nb_/nboot:.4f}; needs >= {BOOT_PASS})")
    P('  per-clause shares over resamples (all k jointly):')
    for L in LETTERS:
        names = [nm for nm, _ in next(iter(boot_k.values()))[L]]
        for i, nm in enumerate(names):
            h = np.all(np.array([c[L][i][1] for c in boot_k.values()]),
                       axis=0)
            P(f"    {L:<16} {nm:<22} {h.mean():.4f}")
    fire = let_d[0] != 'unnamed' and \
        int(hold_b[let_d[0]].sum()) >= BOOT_PASS
    P(f"bootstrap verdict: {let_d[0] if fire else 'unnamed'}"
      f"{' (stand-in, not a registered letter)' if standin else ''}"
      f"{DESC_TAG if cfg.get('descriptive') else ''}")
    return let_d[0], hold_b

# ------------------------------------------------------------ rebuild
def rot_on():
    """the loader's reading of env T3_ROT: unset or '' = off"""
    return os.environ.get('T3_ROT', '') != ''

def rot_state():
    """T3_ROT as the header prints it: its value, or 'unset'"""
    v = os.environ.get('T3_ROT', '')
    return v if v else 'unset'

def rebuild_tables(cfg):
    """the tables of every (option, law, seed) rebuilt from the loader's
    unresampled per-pair histogram (current environment) x the stored
    cell log-probabilities, as the bootstrap's identity guard builds them
    (boot_hists identity=True, strata_mats, strata_from_hist; full-sample
    cubes by lpp_matrix and cubes_from_hist) -> (tables {(opt, law, seed):
    load_option-shaped tuple}, largest |rebuilt - stored| over the strata
    tables, the same for the rebuilt full-sample cubes or None, notes)"""
    pp = pairs(cfg)
    tables, dmax, dfull, notes = {}, 0.0, None, []
    H0f = H0q = None
    for opt in cfg['options']:
        oc = cfg['options'][opt]
        assert oc['strata'].get('lpp'), \
            f'option {opt}: no stratified log-probabilities, nothing to rebuild'
        for law in cfg['laws']:
            for seed in cfg['seeds']:
                ALL, gS, LNPI, cubes, gF, lpps, fpm = load_option(
                    cfg, opt, law, seed)
                mats, shp, _ = strata_mats(
                    load_strata_lpp(oc['strata'], seed, law))
                assert shp == ALL.shape, (shp, ALL.shape)
                if H0q is None:
                    H0f, H0q = boot_hists(pp, 1, list(range(shp[1])),
                                          identity=True)
                A0 = strata_from_hist(H0q, mats, shp)[0]
                del mats
                d = float(np.max(np.abs(A0 - ALL)))
                dmax = max(dmax, d)
                c0 = {}
                for t, cb in cubes.items():
                    if t in lpps:
                        c0[t] = cubes_from_hist(H0f, *lpp_matrix(lpps[t]))[0]
                        assert c0[t].shape == cb.shape, (t, c0[t].shape,
                                                         cb.shape)
                        df = float(np.max(np.abs(c0[t] - cb)))
                        dfull = df if dfull is None else max(dfull, df)
                    else:
                        assert not rot_on(), \
                            f'rule {t} has no lpp: cannot rebuild under T3_ROT'
                        c0[t] = cb
                        notes.append(f'{opt} {law} {seed} rule {t}: stored '
                                     f'cube kept (no log-probabilities)')
                tables[(opt, law, seed)] = (A0, gS, LNPI, c0, gF, lpps, fpm)
    return tables, dmax, dfull, notes

# ------------------------------------------------------------- mocks
# Registration Section 11 (PREREG-DR4-T3T4.md) and
# SPEC_B2b s.2 T2/T3. Truths: alpha x companion fraction; the extra truth
# (alpha 0, companions 0.50) is reported without a gate.
MOCK_ALPHAS = [0.0, 0.1, 0.2, 0.5, 1.0]
MOCK_FCOMPS = [0.10, 0.20, 0.35]
MOCK_EXTRA = [(0.0, 0.50)]
GATE_SPEC = {      # letter: (reach truths alpha, false-letter truths alpha)
    'DETECTION': ([1.0], [0.0]),
    'NULL': ([0.0], [0.1, 0.2, 0.5]),
    'LIMIT': ([0.0, 0.1, 0.2], [0.5, 1.0])}
COLS = ('DET_L', 'DET_U', 'NULL', 'LIMIT', 'SMALL-AMPLITUDE', 'unnamed')

def mock_mult():
    """env T3_MOCKMULT, read by run_mocks() and by main() in mode mocks
    only: unset, '' or '1' -> 1 (every mock holds the real pair counts:
    the reader as it was before the switch, same output). An integer
    k >= 2 -> every mock holds k times the pairs: per quality quartile
    and separation bin the real pair count times k, drawn from the same
    cell probabilities of the same generating table (one multinomial
    draw of k*n pairs, which is the pair list repeated k times with every
    copy drawn independently). The tables, the truth cells and the
    reading are unchanged, so the added pairs are as well measured as
    the real ones. The output then goes to ..._mocks_x<k>.txt and says
    so in the line after the mock seed line. Anything else raises."""
    v = os.environ.get('T3_MOCKMULT', '')
    if v in ('', '1'):
        return 1
    if not re.fullmatch(r'[1-9]\d*', v):
        raise ValueError(f"T3_MOCKMULT: unknown {v!r}")
    return int(v)

def truth_cell_full(cube, ai, fi):
    """the realization's own data-MAP cell at (alpha, node), prior_eta on
    (full sample; used by the stand-in mock sanity gate R6 only)"""
    cb = cube + PRIOR_ETA.reshape((1, 2) + (1,)*(cube.ndim-2))
    sl = cb[ai, :, :, fi]
    j = np.unravel_index(np.argmax(sl), sl.shape)
    return (ai, j[0], j[1], fi) + tuple(j[2:])

def draw_mocks(rng, logp, counts, nmock, shape):
    """logp (nb,) of one cell; counts per separation bin -> (nmock, nb),
    multinomial per separation bin"""
    nsb = shape[0]
    p = np.exp(logp).reshape(nsb, -1)
    H = np.zeros((nmock, p.shape[0]*p.shape[1]))
    for bi in range(nsb):
        if counts[bi] == 0:
            continue
        pb = p[bi]/p[bi].sum()
        H[:, bi*p.shape[1]:(bi+1)*p.shape[1]] = rng.multinomial(
            int(counts[bi]), pb, size=nmock)
    return H

def truth_cells(ALL, ai, fi, clean, fp_pin=None):
    """the generating realization's best-fit grid point on the EDR3 data
    with alpha (index ai) and the companion fraction (index fi) pinned:
    shared (FF, KW, WS) at the joint maximum of the clean strata (each
    clean stratum maximized over its own (FPM, SQ)); each stratum's own
    (FPM, SQ) at its maximum given the shared ones (the fourth quartile
    included). fp_pin = an f_pm index imposed on every quartile (the
    config's truth_fpm), (FF, KW, WS) and SQ then maximized with it.
    -> {q: (ai, fi, ff, fp, kw, sq, ws)} for every quartile"""
    T = ALL[ai, :, fi]                       # (NQ, FF, FPM, KW, SQ, WS)
    if fp_pin is None:
        Sq = {q: T[q].max(axis=(1, 3)) for q in clean}
    else:
        Sq = {q: T[q][:, fp_pin].max(axis=2) for q in clean}
    tot = sum(Sq.values())                  # (FF, KW, WS)
    ff, kw, ws = (int(v) for v in np.unravel_index(np.argmax(tot),
                                                   tot.shape))
    out = {}
    for q in range(T.shape[0]):
        sub = T[q][ff, :, kw, :, ws]         # (FPM, SQ)
        if fp_pin is None:
            fp, sq = (int(v) for v in np.unravel_index(np.argmax(sub),
                                                       sub.shape))
        else:
            fp, sq = int(fp_pin), int(np.argmax(sub[fp_pin]))
        out[q] = (ai, fi, ff, fp, kw, sq, ws)
    return out

def cell_row(shp, cell):
    """row of strata_mats()[q] for a cell (ai, fi, ff, fp, kw, sq, ws)"""
    return int(np.ravel_multi_index(cell, (shp[0],) + shp[2:]))

def expected_hists(R, cells, pp, qs):
    """noise-free mock: the expected counts of the truth cell (real pair
    counts per quartile and separation bin x the cell's probabilities)"""
    nsb = pp['shape'][0]
    out = {}
    for q in qs:
        row = cell_row(R['shp'], cells[q])
        p = np.exp(R['mats'][q][row]).reshape(nsb, -1)
        cq = pp['dq'][q].reshape(nsb, -1).sum(axis=1)
        cq = np.where(R['skip'][q][row], 0, cq)
        out[q] = (cq[:, None]*p/p.sum(axis=1, keepdims=True)).reshape(1, -1)
    return out

def load_real(cfg, opt, law, seed):
    """one realization of one option, prepared for drawing and reading"""
    oc = cfg['options'][opt]
    ALL, gS, _, cubes, gF, lpps, fpm = load_option(cfg, opt, law, seed)
    LPS = load_strata_lpp(oc['strata'], seed, law)
    assert LPS is not None, f'option {opt}: no stratified log-probabilities'
    mats, shp, skip = strata_mats(LPS)
    del LPS
    assert shp == ALL.shape, (opt, law, seed, shp, ALL.shape)
    M = {t: lpp_matrix(lpps[t]) for t in lpps}
    z = np.load(_npkey(oc['strata']['tables'][0], seed, law)[0],
                allow_pickle=True)
    sq = [float(v) for v in z['SQ']] if 'SQ' in z.files else None
    return dict(ALL=ALL, gS=np.asarray(gS, float), fpm=fpm, sq=sq, mats=mats,
                shp=shp, skip=skip, M=M, gF=gF)

TOP_CLAUSE = 'no grid-top maximum'

def mock_letters(per_k, waive, complete):
    """letters per mock (mock path only). per_k: Section 8 clauses per k
    with the grid-top clause already DROPPED from DETECTION (the mock
    tables are not extended, Section 7 extends the data's); waive[k] =
    the strata maximum of k sits at the top amplitude node.
    DETECTION: DET_L = conjunction as tabulated (LOWER); DET_U = the same
    with D0>=25 waived in every k whose strata maximum is at the top node
    (UPPER). NULL, LIMIT, SMALL-AMPLITUDE via decide() (the data's
    function). Without registered-grade full-sample tables the
    full-sample clauses are absent: DET_L, DET_U and NULL are then
    strata-clause values (upper bounds of the full conjunction), and
    LIMIT/SMALL-AMPLITUDE bracketed by the not-NULL read.
    -> lo, hi {col: (B,) bool}, the true count lies in [lo, hi]
    (for DET_L, DET_U: each column's own [lo, hi])"""
    let, holds = decide(per_k)
    DL = holds['DETECTION']
    DU = None
    for k, cl in per_k.items():
        for nm, v in cl['DETECTION']:
            if nm == 'D0>=25':
                v = v | waive[k]
            DU = v if DU is None else (DU & v)
    raw = {}
    for L in ('LIMIT', 'SMALL-AMPLITUDE'):
        h = None
        for cl in per_k.values():
            for _, v in cl[L]:
                h = v if h is None else (h & v)
        raw[L] = h
    N = holds['NULL']
    z = np.zeros_like(N)
    hi = {'DET_L': DL, 'DET_U': DU, 'NULL': N,
          'LIMIT': holds['LIMIT'] if complete else raw['LIMIT'],
          'SMALL-AMPLITUDE': (holds['SMALL-AMPLITUDE'] if complete
                              else raw['SMALL-AMPLITUDE'])}
    lo = {'DET_L': DL if complete else z, 'DET_U': DU if complete else z,
          'NULL': N if complete else z, 'LIMIT': holds['LIMIT'],
          'SMALL-AMPLITUDE': holds['SMALL-AMPLITUDE']}
    hi['unnamed'] = ~(lo['DET_L'] | lo['NULL'] | lo['LIMIT']
                      | lo['SMALL-AMPLITUDE'])
    lo['unnamed'] = ~(hi['DET_U'] | hi['NULL'] | hi['LIMIT']
                      | hi['SMALL-AMPLITUDE'])
    return lo, hi

def node_clauses(per_k, L):
    """{node: {clause: (B,) bool holding in every k at that node}}"""
    out = {}
    for k, cl in per_k.items():
        d = out.setdefault(k[2], {})
        for nm, v in cl[L]:
            d[nm] = v if nm not in d else (d[nm] & v)
    return out

def read_mock(cfg, ctx, Hq, complete):
    """read one batch of mock skies (Hq: every quartile) with the tables
    of BOTH realizations (as the data are read) under every option, law,
    node and convention; the conjunction runs over all of them ->
    (lo, hi, why); why = {letter: node_clauses} for DETECTION (LOWER)
    and LIMIT"""
    clean = cfg['clean']
    Hfull = sum(Hq.values())
    per_k, waive = {}, {}
    for opt in cfg['options']:
      for law_f in cfg['laws']:
        for sf in cfg['seeds']:
            R = ctx[(opt, law_f, sf)]
            Ab = strata_from_hist({q: Hq[q] for q in clean}, R['mats'],
                                  R['shp'])
            rules = ctx['rules'] if complete else []
            cubes = {t: cubes_from_hist(Hfull, *R['M'][t]) for t in rules}
            res = eval_tables(cfg, Ab, R['gS'], cubes,
                              {t: R['gF'][t] for t in rules},
                              fpm_nodes=R['fpm'])
            for (node, cv), (n, cl, _) in res.items():
                k = (law_f, sf, node, cv, opt)
                cl = dict(cl)
                cl['DETECTION'] = [(nm, v) for nm, v in cl['DETECTION']
                                   if nm != TOP_CLAUSE]
                per_k[k] = cl
                waive[k] = np.asarray(n['topS'], bool)
    lo, hi = mock_letters(per_k, waive, complete)
    why = {L: node_clauses(per_k, L) for L in ('DETECTION', 'LIMIT')}
    return lo, hi, why

def _node(grid, v, what):
    d = np.abs(np.asarray(grid, float) - v)
    i = int(np.argmin(d))
    assert d[i] < 1e-9, (f'{what} value {v} is not a node of', list(grid))
    return i

def load_truth_from(cfg):
    """cfg['truth_from'] = an EDR3-configuration strata block (layout of
    an option's 'strata'; only 'tables' is read) -> {(law, seed): dict(
    ALL, gS, fpm, sq)} or None"""
    tb = cfg.get('truth_from')
    if not tb:
        return None
    out = {}
    for law in cfg['laws']:
        for seed in cfg['seeds']:
            ALL, gS, _ = load_strata(tb, seed, law)
            fpm = strata_fpm(tb, seed, law, cfg['fpm_nodes'])
            path, _ = _npkey(tb['tables'][0], seed, law)
            z = np.load(path, allow_pickle=True)
            sq = [float(v) for v in z['SQ']] if 'SQ' in z.files else None
            out[(law, seed)] = dict(ALL=ALL, gS=np.asarray(gS, float),
                                    fpm=fpm, sq=sq)
    return out

def gen_cells(cfg, G, TFR, law, seed, ta, fi):
    """the truth cell of a mock in the GENERATING tables' indices.
    Without truth_from: the best fit of the generating tables (alpha and
    companion fraction pinned; truth_cells()). With truth_from: the best
    fit of the same law and seed in the truth_from (EDR3-configuration)
    tables, carried over by node value: alpha, f_pm and sq by value (the
    tables store A, FPM, SQ); f_comp, f_fly, kw, ws2 by index (their grids
    are not stored; the axis lengths must agree). truth_fpm (a node
    value) is imposed in the table where the fit is made."""
    src = G if TFR is None else TFR[(law, seed)]
    ai = _node(src['gS'], ta, 'truth alpha')
    fp_pin = None
    if cfg.get('truth_fpm') is not None:
        fp_pin = _node(src['fpm'], cfg['truth_fpm'], 'truth_fpm')
    cells = truth_cells(src['ALL'], ai, fi, cfg['clean'], fp_pin)
    if TFR is None:
        return cells
    sh_s, sh_g = src['ALL'].shape, G['ALL'].shape
    for ax in (1, 2, 3, 5, 7):          # NQ, FC, FF, KW, WS by index
        assert sh_s[ax] == sh_g[ax], ('truth_from axis length', ax, sh_s,
                                      sh_g)
    sq_g = G.get('sq')
    out = {}
    for q, (a, f, ff, fp, kw, sq, ws) in cells.items():
        a_g = _node(G['gS'], src['gS'][a], 'alpha')
        fp_g = _node(G['fpm'], src['fpm'][fp], 'f_pm')
        if src['sq'] is not None and sq_g is not None:
            sq_g_i = _node(sq_g, src['sq'][sq], 'sq')
        else:
            assert sh_s[6] == sh_g[6]; sq_g_i = sq
        out[q] = (a_g, f, ff, fp_g, kw, sq_g_i, ws)
    return out

def run_mocks(cfg, nmock):
    opts = list(cfg['options'])
    gen = cfg.get('generate') or opts[0]
    assert gen in opts, gen
    first = opts[0]
    s0, s1 = cfg['seeds']
    dirs = [(s0, s1), (s1, s0)]
    halves = [nmock//2, nmock - nmock//2]
    pp = pairs(cfg)
    comp = {o: full_complete(cfg, o) for o in opts}
    complete = all(ok for ok, _ in comp.values())
    P(f"mock seed {MOCK_SEED}; {nmock} mocks per truth and generating law "
      f"({halves[0]} drawn from seed {s0}, {halves[1]} drawn from {s1}; "
      f"each read with the tables of BOTH realizations, conjunction over "
      f"both, as the data); generated under option "
      f"'{gen}', read under every option {opts}, both laws, nodes "
      f"{cfg['nodes']}, conventions ext/env1.5/env1.8; no bootstrap")
    mult = mock_mult()
    if mult != 1:
        P(f"COUNT MULTIPLIER {mult} (env T3_MOCKMULT): every mock holds "
          f"{mult} times the real pairs ({mult*pp['n']} in place of "
          f"{pp['n']}): per quality quartile and separation bin the real "
          f"count times {mult}, drawn from the same cell probabilities of "
          f"the same tables. A planning forecast for a larger sample whose "
          f"added pairs are as well measured as the real ones; the gate "
          f"lines below are not gates of the registration.")
    if cfg.get('truth_fpm') is not None:
        P(f"truth f_pm of every quartile overridden by the node "
          f"{cfg['truth_fpm']} (config truth_fpm)")
    P("DETECTION in mocks (tables not extended past their top amplitude "
      "node, Section 7 extends only the data's): the grid-top clause is "
      "dropped; LOWER = the conjunction at the tabulated values; UPPER = "
      "LOWER with D0>=25 waived in every k whose strata maximum is at the "
      "top node. Reach gate on LOWER, false-letter gate on UPPER. The data "
      "path (letters, bootstrap) keeps the grid-top clause.")
    if not complete:
        P("STRATA CLAUSES ONLY: the full-sample clauses are not evaluated ("
          + ' | '.join(f'{o}: {w}' for o, (ok, w) in comp.items() if not ok)
          + "). DETECTION LOWER/UPPER and NULL are then upper bounds of the "
          "full conjunction (marked s / <=n); LIMIT, SMALL-AMPLITUDE and "
          "unnamed are printed lo-hi (not-NULL read on the strata only "
          "gives the lower end). Such a bound below the reach mark vetoes; "
          "it never passes a reach gate; a false-letter bound <= the mark "
          "passes.")
    t0 = time.time()
    ctx = {'rules': list(cfg.get('rules', ['leak', 'old']))}
    for opt in opts:
        for law in cfg['laws']:
            for seed in cfg['seeds']:
                ctx[(opt, law, seed)] = load_real(cfg, opt, law, seed)
    P(f"tables loaded ({time.time()-t0:.0f} s)")
    TFR = load_truth_from(cfg)
    fg0 = np.asarray(cfg['fcomp_grid'])
    P(f"truth cells (generating option '{gen}'; fitted in "
      + (f"truth_from tables {cfg['truth_from']['tables'][0]} ..., carried "
         f"over by node value" if TFR else "the generating tables themselves")
      + (f"; truth_fpm {cfg['truth_fpm']}" if cfg.get('truth_fpm')
         is not None else '')
      + "): f_fly, kw, ws2 as grid indices; f_pm and sq per quartile "
      "Q1/Q2/Q3/Q4 as values")
    for law in cfg['laws']:
        for seed in cfg['seeds']:
            G = ctx[(gen, law, seed)]
            for tf in sorted(set(MOCK_FCOMPS + [f for _, f in MOCK_EXTRA])):
                fi = _node(fg0, tf, 'truth companion fraction')
                parts = []
                for ta in MOCK_ALPHAS:
                    if (ta, tf) not in [(a, f) for a in MOCK_ALPHAS
                                        for f in MOCK_FCOMPS] + MOCK_EXTRA:
                        continue
                    c = gen_cells(cfg, G, TFR, law, seed, ta, fi)
                    sqv = (lambda i: G['sq'][i]) if G['sq'] else (lambda i: i)
                    parts.append(
                        f"a={ta:.1f}: ff{c[0][2]} kw{c[0][4]} ws{c[0][6]} fpm "
                        + '/'.join(f"{G['fpm'][c[q][3]]:g}" for q in range(4))
                        + ' sq ' + '/'.join(f"{sqv(c[q][5]):g}"
                                            for q in range(4)))
                P(f"  [{law} {seed} f_comp {tf:.2f}] " + ' | '.join(parts))
    nsb = pp['shape'][0]
    cq_data = {q: pp['dq'][q].reshape(nsb, -1).sum(axis=1)
               for q in range(4)}
    tot_data = np.array([pp['data_2d'][bi].sum() for bi in range(nsb)])
    if mult != 1:                # env T3_MOCKMULT: k times the pairs
        cq_data = {q: mult*c for q, c in cq_data.items()}
        tot_data = mult*tot_data
    truths = [(a, f) for a in MOCK_ALPHAS for f in MOCK_FCOMPS] + MOCK_EXTRA
    fg = np.asarray(cfg['fcomp_grid'])
    rng = np.random.default_rng(MOCK_SEED)
    cnt, med, lost, WHY = {}, {}, 0, {}
    for (ta, tf) in truths:
        fi = int(np.argmin(np.abs(fg - tf)))
        assert abs(fg[fi] - tf) < 1e-9, ('truth companion fraction not a '
                                         'node of the grid', tf)
        for law_g in cfg['laws']:
            los, his, aS, D0, whys = [], [], [], [], []
            for (sg, sf), nh in zip(dirs, halves):
                G = ctx[(gen, law_g, sg)]
                ai = int(np.argmin(np.abs(G['gS'] - ta)))
                assert abs(G['gS'][ai] - ta) < 1e-9, ('truth alpha not a '
                                                      'node', ta)
                cells = gen_cells(cfg, G, TFR, law_g, sg, ta, fi)
                Hq = {}
                for q in range(4):
                    row = cell_row(G['shp'], cells[q])
                    cq = np.where(G['skip'][q][row], 0, cq_data[q])
                    lost += int(cq_data[q].sum() - cq.sum())*nh
                    lp = np.where(np.repeat(G['skip'][q][row],
                                            G['mats'][q].shape[1]//nsb),
                                  -np.inf, G['mats'][q][row])
                    Hq[q] = draw_mocks(rng, lp, cq, nh, pp['shape'])
                Hfull = sum(Hq.values())
                if not lost:
                    assert np.all(Hfull.reshape(nh, nsb, -1).sum(axis=2)
                                  == tot_data), 'mock pair count'
                lo, hi, wy = read_mock(cfg, ctx, Hq, complete)
                los.append(lo); his.append(hi); whys.append(wy)
                # medians: truth node, extended grid, first option, the
                # generating law read with the other realization
                R = ctx[(first, law_g, sf)]
                Ab = strata_from_hist({q: Hq[q] for q in cfg['clean']},
                                      R['mats'], R['shp'])
                r = eval_tables(cfg, Ab, R['gS'], {}, {}, nodes=[tf],
                                convs=['ext'], fpm_nodes=R['fpm'])
                n = r[(tf, 'ext')][0]
                aS.append(n['aS']); D0.append(n['D0'])
            cnt[(ta, tf, law_g)] = {
                L: (int(sum(int(x[L].sum()) for x in los)),
                    int(sum(int(x[L].sum()) for x in his))) for L in COLS}
            med[(ta, tf, law_g)] = (float(np.median(np.concatenate(aS))),
                                    float(np.median(np.concatenate(D0))))
            for L, ta_w in (('DETECTION', 1.0), ('LIMIT', 0.0)):
                if abs(ta - ta_w) < 1e-9 and (ta, tf) not in MOCK_EXTRA:
                    WHY[(L, tf, law_g)] = {
                        node: {nm: np.concatenate([w[L][node][nm]
                                                   for w in whys])
                               for nm in whys[0][L][node]}
                        for node in whys[0][L]}
        P(f"  truth alpha {ta:.1f}, companions {tf:.2f} done "
          f"({time.time()-t0:.0f} s)")
    if lost:
        P(f"WARNING: {lost} mock pairs fell in separation bins the "
          f"generating tables skip")
    # ---------------------------------------------------------- tables
    def fmt(L, lo, hi):
        if lo == hi:
            return f'{lo}'
        if lo == 0 and L == 'NULL':
            return f'<={hi}'
        return f'{lo}-{hi}'
    sfx = '' if complete else 's'
    for law_g in cfg['laws']:
        P('')
        P(f"generated with law {law_g} (read with both laws and both realizations); of {nmock} "
          f"mocks per truth:")
        P(f'| alpha | f_comp | DETECTION LOWER/UPPER{" (s)" if sfx else ""}'
          ' | NULL | LIMIT | SMALL-AMPL. | unnamed | median a_S | '
          'median D0 |')
        P('|---|---|---|---|---|---|---|---|---|')
        for (ta, tf) in truths:
            c = cnt[(ta, tf, law_g)]; m = med[(ta, tf, law_g)]
            P(f"| {ta:.1f} | {tf:.2f}{'*' if (ta, tf) in MOCK_EXTRA else ''}"
              f" | {c['DET_L'][1]}/{c['DET_U'][1]}{sfx} | "
              + ' | '.join(fmt(L, *c[L]) for L in COLS[2:]) +
              f" | {m[0]:.2f} | {m[1]:+.2f} |")
        P('(* no gate; medians at the truth node, extended grid, option '
          f"'{first}', read with the other realization under the "
          'generating law)')
    # ------------------------------------------------------- why blocks
    grp = lambda nm: 'a quartile at 0' if re.fullmatch(r'a_\d>0', nm) \
        else nm
    P('')
    P(f"Why, of {nmock} mocks per truth and generating law; per pinned "
      f"node (every convention, fitting law and option inside): mocks "
      f"passing the node's conjunction, and among the failures the clause "
      f"failing most often (count):")
    for L, title in (('DETECTION', f'DETECTION LOWER{" (s)" if sfx else ""}'
                      ' at truth alpha 1.0'),
                     ('LIMIT', 'LIMIT clauses (X05>=10, D0<10) at truth '
                      'alpha 0')):
        P(f"  {title}:")
        for tf in MOCK_FCOMPS:
            for law_g in cfg['laws']:
                W = WHY[(L, tf, law_g)]
                parts = []
                for node in sorted(W):
                    d = W[node]
                    allp = np.all(np.array(list(d.values())), axis=0)
                    g = {}
                    for nm, v in d.items():
                        g[grp(nm)] = g.get(grp(nm), np.zeros_like(v)) | \
                            ((~v) & (~allp))
                    s = f"{node:.2f}: {int(allp.sum())}"
                    if (~allp).any():
                        top = max(g, key=lambda x: int(g[x].sum()))
                        s += f" (fails {top}: {int(g[top].sum())})"
                    parts.append(s)
                P(f"    f_comp {tf:.2f}, {law_g:<6} " + '; '.join(parts))
    # ----------------------------------------------------------- gates
    reach_mark = math.ceil(0.5*nmock)
    false_mark = math.floor(0.05*nmock)
    P('')
    P(f"Section 11 gates (every generating law must pass; reach >= "
      f"{reach_mark}/{nmock} at one gated truth, false letter <= "
      f"{false_mark}/{nmock} at every gated truth):")
    verdict = {}
    for L, (ra, fa) in GATE_SPEC.items():
        st_r, st_f, det = [], [], []
        kr, kf = ('DET_L', 'DET_U') if L == 'DETECTION' else (L, L)
        for law_g in cfg['laws']:
            cells_r = [cnt[(a, f, law_g)][kr] for a in ra
                       for f in MOCK_FCOMPS]
            if any(lo >= reach_mark for lo, _ in cells_r):
                st_r.append('pass')
            elif all(hi < reach_mark for _, hi in cells_r):
                st_r.append('fail')
            else:
                st_r.append('open')
            cells_f = [cnt[(a, f, law_g)][kf] for a in fa
                       for f in MOCK_FCOMPS]
            if any(lo > false_mark for lo, _ in cells_f):
                st_f.append('fail')
            elif all(hi <= false_mark for _, hi in cells_f):
                st_f.append('pass')
            else:
                st_f.append('open')
            det.append(f"{law_g}: reach max {max(lo for lo, _ in cells_r)}"
                       f"-{max(hi for _, hi in cells_r)}, false max "
                       f"{max(lo for lo, _ in cells_f)}-"
                       f"{max(hi for _, hi in cells_f)}")
        agg = lambda s: ('fail' if 'fail' in s else
                         'open' if 'open' in s else 'pass')
        gr, gf = agg(st_r), agg(st_f)
        P(f"  {L}: reach at alpha {ra} -> {gr.upper()}; false letter at "
          f"alpha {fa} -> {gf.upper()}  ({'; '.join(det)})")
        if 'fail' in (gr, gf):
            why = ' and '.join(g for g, s in (('reach', gr), ('false letter',
                                                               gf))
                               if s == 'fail')
            verdict[L] = f'vetoed ({why})'
        elif gr == gf == 'pass':
            verdict[L] = 'allowed'
        else:
            why = ' and '.join(g for g, s in (('reach', gr), ('false letter',
                                                               gf))
                               if s == 'open')
            verdict[L] = (f'undecided ({why} not decidable from upper '
                          f'bounds)')
    verdict['SMALL-AMPLITUDE'] = 'no gate (it moves nothing); rates reported'
    P('')
    for L in LETTERS:
        P(f"{L}: {verdict[L]}")
    P(f"(mocks: {time.time()-t0:.0f} s)")
    return verdict, cnt, med

def r6_standin(cfg, nmock):
    """gate R6 as written on 12-06 (the stand-in full-sample mock sanity
    check, unchanged numerics): full-sample mocks drawn from seed 31's
    leak-rule log-probabilities at its data-MAP cell, law simple, truth
    and fit at companions 0.20, fitted with seed 101, extended grid ->
    {alpha: mean preferred amplitude}"""
    pp = pairs(cfg)
    law, sA, sB = 'simple', cfg['seeds'][0], cfg['seeds'][1]
    ctx = {}
    for seed in (sA, sB):
        _, _, _, cubes, gF, lpps, fpm = load_option(cfg, 'base', law, seed)
        ctx[seed] = dict(cubes=cubes, gF={'leak': gF['leak']},
                         M={'leak': lpp_matrix(lpps['leak'])}, fpm=fpm)
    rng = np.random.default_rng(MOCK_SEED)
    nsb = pp['shape'][0]
    counts = np.array([pp['data_2d'][bi].sum() for bi in range(nsb)])
    fi = int(np.argmin(np.abs(np.asarray(cfg['fcomp_grid']) - 0.20)))
    out = {}
    for ta in (0.0, 0.5):
        A, B = ctx[sA], ctx[sB]
        gF = A['gF']
        ai = int(np.argmin(np.abs(gF['leak'] - ta)))
        cell = truth_cell_full(A['cubes']['leak'], ai, fi)
        MA, shpA = A['M']['leak']
        H = draw_mocks(rng, MA[np.ravel_multi_index(cell, shpA)], counts,
                       nmock, pp['shape'])
        cubes = {'leak': cubes_from_hist(H, *B['M']['leak'])}
        res = eval_tables(cfg, None, None, cubes, gF, standin=True,
                          nodes=[0.20], fpm_nodes=B['fpm'])
        out[ta] = float(np.mean(res[(0.20, 'ext')][0]['aS']))
    return out

# ------------------------------------------------------------- gates
def gates():
    open_out('data/dr4_t3_gates_R.txt')
    mt = {p: os.path.getmtime(p) for p in PROTECTED}
    P(f"DR4 Test 3, block B2 reader gates R1-R6 (SPEC_B2 s.4) and R7-R10 "
      f"(SPEC_B2b T4), "
      f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC, "
      f"calcs/dr4_t3_read.py gates")
    P(f"combiners from source (ast, body not run): stage11b sha256 "
      f"{H11B}, stage11h sha256 {H11H}; stage11h inline ladder lines "
      f"present: True")
    res = {}
    ref_b = io.open('data/stage11b_r1read.txt', encoding='utf-8').read()
    ref_h = io.open('data/stage11h_fcompladder.txt', encoding='utf-8').read()
    lines_b = ref_b.splitlines(); lines_h = ref_h.splitlines()

    # R1: the LNPI-marginal joint numbers with the stage11b combiner
    marg_shared, a_of, d05 = (C11B['marg_shared'], C11B['a_of'],
                              C11B['d05'])
    n_ok = n_all = 0; shown = []
    for law in ('simple', 'BE'):
        for seed in (31, 101):
            ALL, A13, LNPI = load_strata(STRATA_EDR3, seed, law)
            dj = d05(marg_shared(ALL, LNPI, (0, 1, 2), 13), A13)
            am, _ = a_of(marg_shared(ALL, LNPI, (0, 1, 2), 13), A13)
            amS, _ = a_of(marg_shared(ALL, LNPI, (0, 1, 2, 3), 13), A13)
            rowq = [d05(marg_shared(ALL, LNPI, (q,), 13), A13)
                    for q in range(4)]
            rq = [a_of(marg_shared(ALL, LNPI, (q,), 13), A13)[0]
                  for q in range(4)]
            QN = ('Q1', 'Q2', 'Q3', 'Q4')
            mine = [
                f'  [{law} {seed}] new  ' + ' '.join(
                    f'{q}:{v:+7.2f}' for q, v in zip(QN, rowq)) +
                f'  M-DROP joint {dj:+8.2f}',
                f'  [{law} {seed}] M-DROP: new {am:.3f}',
                f'  [{law} {seed}] M-STD: new {amS:.3f}',
                f'  [{law} {seed}] new  ' + ' '.join(
                    f'{q}:{v:.3f}' for q, v in zip(QN, rq))]
            for s in mine:
                n_all += 1
                hit = any(l == s or l.startswith(s + ' ') for l in lines_b)
                n_ok += hit
                if not hit:
                    shown.append(s)
            shown.append(f'{law} {seed}: joint {dj:+.2f} alpha_marg {am:.3f}')
    res['R1'] = (n_ok == n_all,
                 f"{n_ok}/{n_all} printed strings of data/stage11b_r1read.txt"
                 f" reproduced identically (M-DROP joint per quartile + joint,"
                 f" alpha_marg M-DROP and M-STD, Q-alone ladder); "
                 + '; '.join(s for s in shown if s.split()[0] in
                             ('simple', 'BE'))
                 + ('' if n_ok == n_all else ' MISMATCH: ' + ' / '.join(
                     s for s in shown if s.startswith('  ['))))

    # R2: the pinned-node ladder vs data/stage11h_fcompladder.txt
    amarg_dn = C11H['amarg_dn']; AG = C11H['A_GRID']
    def tail(lm):         # the tail of amarg_dn (am, dn) from an lnZ row
        ima = int(np.argmax(lm)); am = AG[ima]
        if 0 < ima < 4:
            x = AG[ima-1:ima+2]; y = lm[ima-1:ima+2]
            c2, c1, _ = np.polyfit(x, y, 2)
            if c2 < 0:
                am = -c1/(2*c2)
        return am, float(lm.max() - lm[0])
    n_ok = n_all = 0; n_imp = 0; bad = []
    fg = FCOMP_GRID
    for grade in ('photow3', 'photow'):
        for law in ('simple', 'BE'):
            for seed in (31, 101):
                c = np.load(f'data/stage7j_cube_full_{grade}_{seed}_{law}.npy')
                LNPI = np.load(f'data/stage9i_tables_{seed}_{law}.npz')['LNPI']
                cb = c + PRIOR_ETA.reshape((1, 2) + (1,)*(c.ndim-2))
                cbp = cb + LNPI.reshape((1, 1, 1, -1) + (1,)*(c.ndim-4))
                am_all, dn_all = amarg_dn(cbp, tuple(range(1, c.ndim)))
                row_imp, row_me = [], []
                for fi, fv in enumerate(fg):
                    sl = cb[:, :, :, fi]
                    am, dn = amarg_dn(sl, tuple(range(1, sl.ndim)))
                    row_imp.append(f"{fv:.2f}: {am:.2f}/{dn:+5.1f}")
                    lz, _ = lnz_full(c[None], fi, list(range(c.shape[6])))
                    am2, dn2 = tail(lz[0])
                    row_me.append(f"{fv:.2f}: {am2:.2f}/{dn2:+5.1f}")
                pre = (f"  [{grade:<7} {law:<6} {seed:>3}] marg "
                       f"{am_all:.2f}/{dn_all:+5.1f} | ")
                s_imp = pre + '  '.join(row_imp)
                s_me = pre + '  '.join(row_me)
                n_all += 1
                n_imp += s_imp in lines_h
                n_ok += s_me in lines_h
                if s_me not in lines_h:
                    bad.append(s_me)
    na_a = n_all
    for law in ('simple', 'BE'):
        for seed in (31, 101):
            ALL, A13, LN = load_strata(STRATA_EDR3, seed, law)
            i0 = int(np.argmin(np.abs(A13-0.0)))
            i5 = int(np.argmin(np.abs(A13-0.5)))
            row = []
            for fi, fv in enumerate(fg):
                lnZf = lnz_strata(ALL[None], fi, (0, 1, 2),
                                  list(range(ALL.shape[4])))[0]
                w = np.exp(lnZf - logsumexp(lnZf)); amf = float(np.sum(w*A13))
                row.append(f"{fv:.2f}: d05 {lnZf[i5]-lnZf[i0]:+6.2f} a "
                           f"{amf:.2f}")
            s = "      per node: " + ' | '.join(row)
            n_all += 1; n_ok += s in lines_h
            if s not in lines_h:
                bad.append(s)
    res['R2'] = (n_ok == n_all,
                 f"{n_ok}/{n_all} ladder lines of data/stage11h_fcompladder."
                 f"txt reproduced identically by this reader's lnZ paths "
                 f"({na_a} full-sample lines photow3+photow incl. the "
                 f"marginal, 4 stratified per-node lines); imported "
                 f"amarg_dn alone: {n_imp}/{na_a}"
                 + (f"; mismatches: {bad[:2]}" if bad else ''))

    # R3: the EDR3 letter held to every node
    P(''); P('R3 detail: EDR3 committed tables (strata 9i/9j; full sample '
             'leak = lker, old = photow3), every k:')
    let, holds, per_k, edge = run_letters(EDR3_CFG)
    P(f"  letter: {let}")
    P('  failing clauses at the 0.10 node:')
    explain(per_k, node=0.10)
    lim_fail = [k for k, cl in per_k.items() if abs(k[2]-0.10) < 1e-9
                and not all(v[0] for _, v in cl['LIMIT'])]
    x05f = [k for k, cl in per_k.items() if abs(k[2]-0.10) < 1e-9
            and not dict(cl['LIMIT'])['X05>=10'][0]]
    if edge:
        P(f"  edge rule (extended grid, f_pm top-node mass > 0.5): fires in "
          f"{len(edge)} of {sum(1 for k in per_k if k[3]=='ext')} ext "
          f"configurations (max {max(m for _, m in edge):.3f}); the grid "
          f"would have to be extended before a letter is read")
    res['R3'] = (let == 'unnamed' and len(lim_fail) > 0,
                 f"letter {let}; at node 0.10 the LIMIT conjunction fails in "
                 f"{len(lim_fail)} of 12 k, clause 'X05>=10' in {len(x05f)} "
                 f"(e.g. {x05f[0][0]} {x05f[0][1]} {x05f[0][3]})"
                 if x05f else f"letter {let}")

    # R4, R5: the pair path and the stored log-probabilities, tag a2id
    pp = pairs(A2ID_CFG)
    Hf, _ = boot_hists(pp, 1, [], identity=True)
    h_eq = bool(np.array_equal(Hf[0].reshape(pp['shape']),
                               np.array(pp['data_2d'])))
    d4 = d5 = 0.0
    for law in ('simple', 'BE'):
        for seed in (31, 101):
            cube = np.load(f'data/stage7j_cube_full_lker_t3a2id_{seed}_{law}.npy')
            M, shp = lpp_matrix(
                f'data/stage7j_logpp_full_lker_t3a2id_{seed}_{law}.npy')
            cb = cubes_from_hist(Hf, M, shp)[0]
            d4 = max(d4, float(np.max(np.abs(cb - cube))))
            L = np.load(f'data/stage7j_logpp_full_lker_t3a2id_{seed}_{law}.npy',
                        mmap_mode='r')
            rec = np.zeros(cube.shape)
            for bi in range(L.shape[-3]):
                rec += np.nansum(np.asarray(pp['data_2d'][bi])
                                 * np.asarray(L[..., bi, :, :]), axis=(-2, -1))
            d5 = max(d5, float(np.max(np.abs(rec - cube))))
    res['R4'] = (h_eq and pp['same'] and d4 <= 1e-9,
                 f"identity resample (each of {pp['n']} pairs once): "
                 f"histogram == loader data_2d: {h_eq}; max|lnL - cube| over "
                 f"4 x {int(np.prod(shp))} cells (a2id) = {d4:.2e} (bar 1e-9)")
    res['R5'] = (d5 <= 1e-9,
                 f"cube rebuilt from stored log-probabilities x data "
                 f"histogram, a2id, 4 files: max|diff| = {d5:.2e} (bar 1e-9)")

    # R6: mock sanity (the 12-06 stand-in, numerics unchanged)
    r6 = r6_standin(A2ID_CFG, NMOCK)
    res['R6'] = (r6[0.0] < r6[0.5],
                 f"stand-in full sample a2id, simple, draw 31 fit 101, truth "
                 f"and fit at companions 0.20, extended grid, {NMOCK} mocks: "
                 f"mean preferred amplitude {r6[0.0]:.3f} (alpha=0) vs "
                 f"{r6[0.5]:.3f} (alpha=0.5)")

    # R7-R10 (SPEC_B2b T4) on the identity strata tables
    icfg = json.load(io.open(IDENTITY_CFG, encoding='utf-8'))
    cl = icfg['clean']
    pp = pairs(icfg)
    dq_all = {q: pp['dq'][q].reshape(1, -1).astype(float) for q in range(4)}
    _, H0q = boot_hists(pp, 1, cl, identity=True)
    Hf0, _ = boot_hists(pp, 1, [], identity=True)
    d7 = {'9i': 0.0, '9j': 0.0}; dD2 = 0.0
    n8 = n8all = 0; bad8 = []
    r9 = []; r9x = []
    for law in icfg['laws']:
        for seed in icfg['seeds']:
            R = load_real(icfg, 'base', law, seed)
            ALL = R['ALL']
            # R7: every quartile, 9i (first parts) and 9j separately
            A0 = strata_from_hist(dq_all, R['mats'], R['shp'])[0]
            na = 0
            for spec in icfg['options']['base']['strata']['tables']:
                path, (key, gkey) = _npkey(spec, seed, law)
                z = np.load(path)
                k = z[key].shape[0]
                part = '9i' if 'stage9i' in path else '9j'
                d7[part] = max(d7[part], float(np.max(np.abs(
                    A0[na:na+k] - z[key]))))
                dD2 = max(dD2, float(np.max(np.abs(z['D2'] - np.array(
                    [pp['dq'][q] for q in range(4)])))))
                na += k
            # R8: identity resample through the bootstrap's own path
            _, _, _, cubes, gF, lpps, fpm = load_option(icfg, 'base', law,
                                                        seed)
            rules = list(cubes)
            rd = eval_tables(icfg, ALL[None], R['gS'],
                             {t: cubes[t][None] for t in rules}, gF,
                             fpm_nodes=fpm)
            Ab = strata_from_hist({q: H0q[q] for q in cl}, R['mats'],
                                  R['shp'])
            cb = {t: cubes_from_hist(Hf0, *R['M'][t]) for t in rules}
            rb = eval_tables(icfg, Ab, R['gS'], cb, gF, fpm_nodes=fpm)
            for key in rd:
                s_d = fmt_k(rd[key][0], 0, rules, False)
                s_b = fmt_k(rb[key][0], 0, rules, False)
                n8all += 1; n8 += (s_d == s_b)
                if s_d != s_b:
                    bad8.append((law, seed) + key)
            # R9: noise-free self-fit, truth node 0.20 (gated); 0.10 and
            # 0.35 printed alongside
            for tf in (0.20, 0.10, 0.35):
                fi = int(np.argmin(np.abs(np.asarray(icfg['fcomp_grid'])
                                          - tf)))
                for ta in MOCK_ALPHAS:
                    ai = int(np.argmin(np.abs(R['gS'] - ta)))
                    cells = truth_cells(ALL, ai, fi, cl)
                    E = expected_hists(R, cells, pp, cl)
                    Ab = strata_from_hist(E, R['mats'], R['shp'])
                    r = eval_tables(icfg, Ab, R['gS'], {}, {}, nodes=[tf],
                                    convs=['ext'], fpm_nodes=R['fpm'])
                    got = float(r[(tf, 'ext')][0]['aS'][0])
                    (r9 if tf == 0.20 else r9x).append(
                        (law, seed, tf, ta, got, abs(got - ta) < 1e-9))
            del R
    res['R7'] = (max(d7.values()) <= 1e-9,
                 f"strata lnL tables rebuilt from the stored log-probabilities"
                 f" x the per-quartile data histograms, every quartile, 4 cells"
                 f" (b2id): max|diff| 9i {d7['9i']:.2e}, 9j {d7['9j']:.2e} "
                 f"(bar 1e-9); reader's quartile histograms vs the tables' D2:"
                 f" max|diff| {dD2:.1e}")
    res['R8'] = (n8 == n8all,
                 f"identity resample (each pair once) through the bootstrap's "
                 f"strata + full-sample path: {n8}/{n8all} printed k-lines "
                 f"(a_S, D0, X05, X01, a_1..a_3, a_F, X01_F, top) identical to "
                 f"the data read, config {IDENTITY_CFG}"
                 + (f"; differ: {bad8[:3]}" if bad8 else ''))
    n9 = sum(x[5] for x in r9)
    res['R9'] = (n9 == len(r9) == 20,
                 f"noise-free self-fit (expected counts of the truth cell, "
                 f"same realization, companions 0.20, extended grid): a_S at "
                 f"truth alpha in {n9}/{len(r9)}"
                 + ('' if n9 == len(r9) else ' MISS: ' + ', '.join(
                     f'{l} {s} a={a} got {g:.1f}' for l, s, _, a, g, ok in r9
                     if not ok))
                 + f"; co-read at companions 0.10/0.35: "
                 f"{sum(x[5] for x in r9x)}/{len(r9x)}"
                 + ('' if all(x[5] for x in r9x) else ' (miss: ' + ', '.join(
                     f'{l} {s} {f:.2f} a={a} got {g:.1f}'
                     for l, s, f, a, g, ok in r9x if not ok) + ')'))
    from dr4_t3_loader import t3_strata
    TS = t3_strata(pp['L'])
    nbin = len(pp['data_2d'])
    s10 = all(np.array_equal(sum(TS['D2'][q][bi] for q in range(4)),
                             pp['data_2d'][bi]) for bi in range(nbin))
    q10 = all(np.array_equal(TS['D2'][q][bi], pp['dq'][q][bi])
              for q in range(4) for bi in range(nbin))
    m10 = all(np.array_equal(TS['qmasks'][q], pp['strat'] == q)
              for q in range(4))
    res['R10'] = (s10,
                  f"sum of the four quartile histograms of t3_strata(t3_load())"
                  f" == data_2d bin by bin, exactly: {s10}; reader's per-pair "
                  f"quartiles == t3_strata masks: {m10}; reader's quartile "
                  f"histograms == t3_strata D2: {q10}")

    assert all(os.path.getmtime(p) == mt[p] for p in PROTECTED)
    P('')
    P('| Gate | Result | Measured |')
    P('|---|---|---|')
    for g in ('R1', 'R2', 'R3', 'R4', 'R5', 'R6', 'R7', 'R8', 'R9', 'R10'):
        ok, txt = res[g]
        P(f"| {g} | {'PASS' if ok else 'FAIL'} | {txt} |")
    P('')
    P('Commands: py -X utf8 calcs/dr4_t3_read.py gates (this file); '
      'letters: py -X utf8 calcs/dr4_t3_read.py letters [--config C.json]; '
      'bootstrap: ... bootstrap [--config C.json]; mocks: ... mocks '
      '[--config C.json]')
    P(f"protected committed outputs untouched (mtime): {PROTECTED}")
    return res

# -------------------------------------------------------------- main
def letters_report(cfg, tables=None):
    """the printed body of mode letters (stored tables), or of mode
    rebuild (tables from rebuild_tables)"""
    P('per k: a_S (posterior mean) D0 X05 X01 | a_1 a_2 a_3 | per rule '
      'a_F (mean) X01_F | grid-top flag | f_pm top-node mass (max over '
      'the fits of k)')
    let, holds, per_k, edge = run_letters(cfg, tables=tables)
    P('')
    for L in LETTERS:
        P(f"  {L:<16} conjunction over every k: "
          f"{'holds' if holds[L][0] else 'fails'}")
    explain(per_k)
    if edge:
        P(f"EDGE RULE (Section 5): f_pm top-node mass > 0.5 in "
          f"{len(edge)} extended-grid configurations (max "
          f"{max(m for _, m in edge):.3f}): the grid must be extended "
          f"(x1.4) before any letter is read; the letter below is NOT "
          f"readable as final")
    P(f"LETTER (data, before bootstrap and power-gate vetoes)"
      f"{DESC_TAG if cfg.get('descriptive') else ''}: {let}")
    P(fpm_switch_line())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=('gates', 'letters', 'bootstrap',
                                     'mocks', 'rebuild'))
    ap.add_argument('--config')
    ap.add_argument('--nboot', type=int, default=None)   # NBOOT when absent
    ap.add_argument('--nmock', type=int, default=NMOCK)
    a = ap.parse_args()
    if a.mode == 'gates':
        gates(); return
    if a.config:
        cfg = json.load(io.open(a.config, encoding='utf-8'))
    else:
        cfg = EDR3_CFG if a.mode == 'letters' else \
            json.load(io.open(IDENTITY_CFG, encoding='utf-8'))
    # the stored tables were made without T3_ROT: with the switch on only
    # `rebuild` is consistent (its tables come from the loaded histogram)
    assert a.mode == 'rebuild' or not rot_on(), \
        'T3_ROT is set: only the rebuild mode reads corrected velocities'
    if a.mode == 'rebuild':
        open_out(f"data/dr4_t3_read_{cfg['tag']}_rebuild"
                 f"{'_rot' if rot_on() else ''}"
                 f"{'_boot' if a.nboot is not None else ''}.txt")
    else:
        # env T3_MOCKMULT = k >= 2 (mode mocks): its own output file
        mm = mock_mult() if a.mode == 'mocks' else 1
        open_out(f"data/dr4_t3_read_{cfg['tag']}_{a.mode}"
                 f"{'' if mm == 1 else f'_x{mm}'}.txt")
    if cfg.get('dry_run') and a.mode == 'mocks':
        P(f"DRY RUN: {cfg['dry_run']}")
    P(f"DR4 Test 3 reader, mode {a.mode}, tag {cfg['tag']}, "
      f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    P(f"config: {json.dumps(cfg)}")
    if cfg.get('descriptive'):
        # dated addition of 2026-12-08 to PREREG-DR4-T3T4.md, A3 (c)
        P(f"DESCRIPTIVE READ: {cfg['descriptive']}")
    if a.mode == 'letters':
        letters_report(cfg)
    elif a.mode == 'rebuild':
        t0 = time.time()
        tables, dmax, dfull, notes = rebuild_tables(cfg)
        P(f"REBUILT from the loader's histogram and the stored cell "
          f"probabilities; T3_ROT={rot_state()}; largest difference between "
          f"rebuilt and stored strata tables: {dmax:.3e}")
        if dfull is not None:
            P(f"  (full-sample cubes rebuilt as well; largest difference to "
              f"the stored cubes: {dfull:.3e})")
        for s in notes:
            P(f"  NOTE: {s}")
        if not rot_on():
            assert dmax <= 1e-9, 'rebuilt strata tables differ from stored'
            assert dfull is None or dfull <= 1e-9, \
                'rebuilt full-sample cubes differ from stored'
        letters_report(cfg, tables)
        P(f"rebuild and letters read in {time.time()-t0:.0f} s")
        if a.nboot is not None:
            P('')
            run_bootstrap(cfg, a.nboot, tables,
                          strict=not rot_on())
    elif a.mode == 'bootstrap':
        run_bootstrap(cfg, NBOOT if a.nboot is None else a.nboot)
    else:
        run_mocks(cfg, a.nmock)

if __name__ == '__main__':
    main()
