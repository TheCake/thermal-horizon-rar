# -*- coding: utf-8 -*-
"""
A SECOND LOOK AT THE WIDE PAIRS: THE STATISTIC OF WB5 UNDER OTHER SETTINGS.

The plan is the dated addition of 2026-12-24 of DR4-WB5-LOOK.md ("a second look, the statistic under other settings").
This is a description of data already read, made after the registered T is known: it names no letter, fills no cell and
changes no record. No table is built and no simulated sky is drawn, so no variant has a rate of wrong outcomes.

The frozen programs are imported as libraries only (calcs/dr4_wb5_read.py, and through it calcs/dr4_wb5_free.py,
calcs/dr4_wb4_decide.py and calcs/dr4_wb1_power_full.py); none of their command lines is run and none of their writers
is called.

How a number is formed. For one reading (H0 table, half) the log probabilities of the three populations of the half are
averaged by the frozen avg_runs, and the frozen per_bin turns them and the counts into the log likelihood L per
separation bin at every node. Everything after that works on L alone:
  shorter grid      nodes of L picked by VALUE;
  two shares        bin 0 of L from one table set, bins 1 to 3 from another, before any sum over the nuisances;
  ln Z(a)           the sums of the frozen evidences / evidences_free, kept per hypothesis instead of as a difference
                    (frozen marg_q and marg_free do the inner sums). The frozen functions are called beside it on the same
                    L and the program stops if a difference exceeds GUARD_TOL;
  T = ln Z(law) - ln Z(Newton); S = T - T_close; G = T with the noise factor of the wide pairs free by up to two nodes.

Modes:
  py -X utf8 calcs/dr4_ws_sens.py selftest   checks 1 to 3 and the cost of the shorter grid -> data/dr4_ws_sens_selftest.txt
  py -X utf8 calcs/dr4_ws_sens.py run        once: the checks again, then variants V1 to V6 -> data/dr4_ws_sens.txt
"""
import io
import os
import re
import sys
import time

T_START = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_wb5_read.py')]
import dr4_wb5_read as R5                # noqa: E402  the frozen read program, as a library (its main() never runs)
sys.argv = _argv
import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402

D, F, FREE = R5.D, R5.F, R5.FREE
DATA = R5.DATA
READ_TXT = os.path.join(DATA, 'dr4_wb5_read.txt')
OUT_RUN = os.path.join(DATA, 'dr4_ws_sens.txt')
OUT_SELF = os.path.join(DATA, 'dr4_ws_sens_selftest.txt')

SHARES = (0.10, 0.15, 0.20, 0.25)
TAG_SET = {0.10: 'wb1q', 0.15: 'wb1q', 0.20: 'wb1q', 0.25: 'wb2q'}     # the tables of the first two tests
FPM14 = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5, 23.1, 32.3)
FPM12 = FPM14[:12]
G_READ = dict(fpm=FPM14, kw=(0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0), ws=(0.0, 0.045, 0.1, 0.2, 0.3, 0.45))
G_FIRST = dict(fpm=FPM12, kw=(0.25, 0.35, 0.5, 0.7, 1.0, 1.4), ws=(0.0, 0.045, 0.1, 0.2))
G_SHARED = dict(fpm=FPM12, kw=(0.5, 0.7, 1.0, 1.4), ws=(0.0, 0.045, 0.1, 0.2))
AXIS = dict(fpm=5, kw=6, ws=8)           # axes of L[q]: (sky, bin, amplitude, fc, ff, fpm, kw, sq, ws)
TOL2, TOL3, GUARD_TOL = 1e-6, 1e-9, 1e-6
T_MAX, G_MAX = -10.0, -5.0               # the thresholds of the registered rule: T <= -10, S < 0, G <= -5
READINGS = tuple((h, d) for h in (674, 730) for d in (0, 1))
HYP = ('Newton', 'law')                  # amplitude nodes 0 and 1 of L
ALLB = (0, 1, 2, 3)

LINES = []
ECHO = dict(on=True)
GUARD = dict(worst=0.0, n=0)
LOADED = {}


class Failed(Exception):
    """a check of the plan failed, or a table could not be read as described"""


def say(s=''):
    s = R5.mask(s)
    assert all(ord(c) < 128 for c in s), 'a line that is not ASCII'
    LINES.append(s)
    if ECHO['on']:
        print(s, flush=True)


def write_text(path, text, overwrite):
    """the one writer of this program: its two own names in data/ only; to a temporary name, then renamed"""
    a = os.path.normcase(os.path.abspath(path))
    allowed = {os.path.normcase(os.path.abspath(OUT_RUN)): False, os.path.normcase(os.path.abspath(OUT_SELF)): True}
    assert a in allowed and (allowed[a] or not overwrite), 'not a name this program writes'
    tmp = f'{path}.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(text.encode('ascii'))
        fo.flush()
        os.fsync(fo.fileno())
    if overwrite:
        os.replace(tmp, path)
    else:
        os.rename(tmp, path)             # refuses an existing destination on Windows


def peak_gb():
    """peak memory of this process in GB (Windows), or None"""
    try:
        import ctypes
        from ctypes import wintypes

        class PMC(ctypes.Structure):
            _fields_ = [('cb', wintypes.DWORD), ('faults', wintypes.DWORD)] + [
                (n, ctypes.c_size_t) for n in ('peak', 'ws', 'a', 'b', 'c', 'd', 'pagefile', 'peakpagefile')]
        m = PMC()
        m.cb = ctypes.sizeof(PMC)
        k = ctypes.WinDLL('kernel32')
        k.GetCurrentProcess.restype = wintypes.HANDLE
        k.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
        return m.peak/1e9 if k.K32GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(m), m.cb) else None
    except Exception:
        return None


def rname(h, d):
    return f'H0 {h} {D.DIRS[d][1]}'


# ------------------------------------------------------------ the data and the tables
class Setup:
    pass


def setup():
    """configuration, companion pairs and counts exactly as the registered read took them"""
    X = Setup()
    M3, _ = R5.load_m3()
    X.cfg, ctx = R5.ctx_of(M3)
    X.pairs, X.lp = ctx['pairs'], ctx['lp']
    X.fc = tuple(X.cfg['fcgrid'])
    counts, _, _, meta = R5.load_data5(os.path.abspath(R5.REAL_DATA), 'real')
    X.rec_txt = io.open(READ_TXT, encoding='utf-8').read()
    if meta['data_sha256'] not in X.rec_txt:
        raise Failed('the data file is not the one the record of the read names')
    X.data_sha = meta['data_sha256']
    if tuple(X.cfg['fpmgrid']) != G_READ['fpm'] or tuple(X.cfg['kwgrid']) != G_READ['kw'] or \
            tuple(X.cfg['wsgrid']) != G_READ['ws'] or tuple(X.cfg['weights']) != (0.2,):
        raise Failed('the configuration of the read has other grids than this program names')
    if tuple(F.CLEAN) != (0, 1) or tuple(X.cfg['amps'][:2]) != (0.0, 1.0):
        raise Failed('clean strata or amplitude order are not those of the read')
    X.counts, X.Hq = counts, D.H_of(counts)
    X.lnpi = None
    return X


def load_L(X, tagset, share, grid, h, d):
    """the per-bin log likelihood of the sky {q: (1, 4, 2, fc, ff, fpm, kw, sq, ws)} for one reading and table set. The
    frozen load_run_x checks amplitudes, noise factors, spreads, share and axis lengths of every table by value; the big
    arrays are freed on return"""
    cfg = dict(X.cfg, fpmgrid=grid['fpm'], kwgrid=grid['kw'], wsgrid=grid['ws'], weights=(share,))
    mem = dict(A=F.HALF_A6, B=F.HALF_B6)[D.DIRS[d][3]]
    runs = []
    for p in mem:
        tag = f'{tagset}{h}w{int(round(share*100)):02d}rnp{p}'
        r = D.load_run_x(cfg, tag, p, share)
        LOADED[tag] = 2                  # the small file and the log probabilities
        for q in F.ALLQ:
            if not np.array_equal(np.asarray(r['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64),
                                  X.counts[q].reshape(4, -1).sum(axis=1)):
                raise Failed(f'{tag}: its pair counts per stratum and bin are not those of the data')
        if X.lnpi is None:
            X.lnpi = r['LNPI']
        if not np.array_equal(r['LNPI'], X.lnpi):
            raise Failed(f'{tag}: its companion nodes are not those of the other tables')
        runs.append(r)
    R5.tables_ok()
    tab = F.avg_runs(runs)
    del runs, r
    for q in F.ALLQ:
        if not np.all(np.isfinite(tab['T'][q][0])):
            raise Failed(f'{tagset} H0 {h} share {share}: a log probability that is not finite')
    L = F.per_bin(X.Hq, tab)
    want = (1, 4, 2, len(X.fc), 2, len(grid['fpm']), len(grid['kw']), len(D.SQ_VALUES), len(grid['ws']))
    if any(L[q].shape != want or not np.all(np.isfinite(L[q])) for q in F.ALLQ):
        raise Failed(f'{tagset} H0 {h} share {share}: the per-bin log likelihood has another shape or is not finite')
    return L


def cut(L, gfrom, gto):
    """the nodes gto of an array on the grid gfrom, by value"""
    res = dict(L)
    for ax, k in AXIS.items():
        if gfrom[ax] == gto[ax]:
            continue
        idx = []
        for v in gto[ax]:
            hit = [i for i, x in enumerate(gfrom[ax]) if abs(x - v) < 1e-12]
            if len(hit) != 1:
                raise Failed(f'node {v} of axis {ax} is not once on the grid {gfrom[ax]}')
            idx.append(hit[0])
        assert [gfrom[ax][i] for i in idx] == list(gto[ax])
        res = {q: np.take(res[q], idx, axis=k) for q in res}
    return res


def splice(Lc, Lw):
    """the close bin of one table set, the three wide bins of another"""
    res = {}
    for q in Lc:
        assert Lc[q].shape == Lw[q].shape
        res[q] = Lw[q].copy()
        res[q][:, list(F.CLOSE_BINS)] = Lc[q][:, list(F.CLOSE_BINS)]
    return res


# ------------------------------------------------------------ the statistic
def all_offsets(n):
    return tuple(range(-(n - 1), n))


def upto(n):
    return tuple(range(-n, n + 1))


def lnz(L, pairs, lp, bins=ALLB, offsets=None):
    """ln Z of Newton and of the law, (2,), on the clean strata. offsets None: the sums of the frozen evidences; else those
    of the frozen evidences_free (the noise factor of the wide pairs free by these node steps)"""
    tot = lp[None, None, :, None, None, None]
    for q in F.CLEAN:
        tot = tot + (F.marg_q(L[q], pairs, bins) if offsets is None else FREE.marg_free(L[q], pairs, offsets, True))
    return logsumexp(tot, axis=(2, 3, 4, 5))[0]


def guard(own, frozen):
    d = abs(float(own) - float(np.ravel(frozen)[0]))
    GUARD['worst'], GUARD['n'] = max(GUARD['worst'], d), GUARD['n'] + 1
    if not d <= GUARD_TOL:
        raise Failed(f'own sum {float(own):.9f} against the frozen function {float(np.ravel(frozen)[0]):.9f}')


def mean_z(zs):
    """ln of the flat mean of the evidences, separately per hypothesis"""
    return logsumexp(np.stack(zs), axis=0) - np.log(len(zs))


def stats(Ls, pairs, lp, offs=()):
    """the numbers of one variant in one reading; Ls: one array per share, or several for a flat average over them.
    -> z, zc (close bin), z2 (two free nodes), T, S, G, and per extra offset set its ln Z and G"""
    z = mean_z([lnz(L, pairs, lp) for L in Ls])
    zc = mean_z([lnz(L, pairs, lp, bins=tuple(F.CLOSE_BINS)) for L in Ls])
    x = F.evidences(Ls, pairs, lp, tcw=True)
    guard(z[1] - z[0], x['T'])
    guard(zc[1] - zc[0], x['Tclose'])
    res = dict(z=z, T=z[1] - z[0], S=(z[1] - z[0]) - (zc[1] - zc[0]), free=[])
    for i, of in enumerate((R5.G_OFFSETS,) + tuple(offs)):
        zf = mean_z([lnz(L, pairs, lp, offsets=of) for L in Ls])
        guard(zf[1] - zf[0], FREE.evidences_free(Ls, pairs, lp, of)['T_free'])
        if i == 0:
            res['G'] = zf[1] - zf[0]
        else:
            res['free'].append((zf, zf[1] - zf[0]))
    return res


# ------------------------------------------------------------ the best nodes
def best_free(L, pairs, ai, offsets):
    """the joint best node when the wide pairs' noise factor may differ by the given node steps: the largest likelihood,
    flat (the weight 1/n of the kept steps is no part of it), ties to the first in axis order"""
    cb, wb = list(F.CLOSE_BINS), list(F.WIDE_BINS)
    nf = L[0].shape[5]
    js = [[i + o for o in sorted(offsets) if 0 <= i + o < nf] for i in range(nf)]
    CW, S = {}, []
    for p, (ic, iw) in enumerate(pairs):
        s = 0.0
        for q in F.CLEAN:
            C = L[q][0, cb, ai, ic].sum(axis=0)              # (ff, fpm, kw, sq, ws)
            W = L[q][0, wb, ai, iw].sum(axis=0)
            Wm = np.stack([W[:, j].max(axis=1) for j in js], axis=1)
            CW[(p, q)] = (C + Wm, W)
            s = s + (C + Wm).max(axis=(1, 3))
        S.append(s)
    S = np.stack(S)
    p, ff, kw, ws = (int(v) for v in np.unravel_index(int(np.argmax(S)), S.shape))
    node = {}
    for q in F.CLEAN:
        X, W = CW[(p, q)]
        sub = X[ff, :, kw, :, ws]
        i, sq = (int(v) for v in np.unravel_index(int(np.argmax(sub)), sub.shape))
        node[q] = (i, sq, js[i][int(np.argmax(W[ff, js[i], kw, sq, ws]))])
    return dict(w=0, p=p, ff=ff, kw=kw, ws=ws, node=node)


def node_text(nd, X, grid, shares):
    """every axis by value, * where the value is an end of its grid. shares: (close, wide) per table of the variant"""
    def m(v, vals):
        return f'{v:g}' + ('*' if abs(v - min(vals)) < 1e-12 or abs(v - max(vals)) < 1e-12 else '')
    ic, iw = X.pairs[nd['p']]
    c, w = shares[nd['w']]
    if len(shares) > 1:
        s = f'share close {m(c, SHARES)} wide {m(w, SHARES)}; '
    else:
        s = f'share close {c:g} wide {w:g}; '
    off = [X.fc[j] - X.fc[i] for i, j in X.pairs]
    o = X.fc[iw] - X.fc[ic]
    s += (f'fc_c {m(X.fc[ic], [X.fc[i] for i, _ in X.pairs])}; fc_w {m(X.fc[iw], [X.fc[j] for _, j in X.pairs])} (minus '
          f'fc_c {o + 0.0:+.2f}{"*" if min(abs(o - min(off)), abs(o - max(off))) < 1e-9 else ""}); '
          f'ff {m(D.FF_VALUES[nd["ff"]], D.FF_VALUES)}; kw {m(grid["kw"][nd["kw"]], grid["kw"])}; '
          f'ws {m(grid["ws"][nd["ws"]], grid["ws"])}')
    for q in F.CLEAN:
        n = nd['node'][q]
        s += f'; Q{q + 1} fpm {m(grid["fpm"][n[0]], grid["fpm"])}'
        if len(n) == 3:
            s += f' wide {m(grid["fpm"][n[2]], grid["fpm"])}'
        s += f' sq {m(D.SQ_VALUES[n[1]], D.SQ_VALUES)}'
    return s


# ------------------------------------------------------------ the checks of the plan
def record_values(txt):
    f = r'([-+][0-9.]+)'
    v = {(int(h), 0 if dr == 'A->B' else 1): (t, s, g) for h, dr, t, _, s, g in
         re.findall(rf'^  H0 (\d+) (A->B|B->A): T {f}; T_close {f}; S {f}; G {f};', txt, re.M)}
    if set(v) != set(READINGS):
        raise Failed('the four readings were not found in data/dr4_wb5_read.txt')
    return v


def synthetic(rng, nf, nc=5):
    """a small table of random probabilities on axes (2 amplitudes, 3 fc, 2 ff, nf fpm, 2 kw, 2 sq, 2 ws), 4 bins"""
    sh = (2, 3, 2, nf, 2, 2, 2)
    T = {}
    for q in F.ALLQ:
        p = rng.random((int(np.prod(sh)), 4, nc)) + 0.05
        T[q] = (np.log(p/p.sum(axis=2, keepdims=True)).reshape(-1, 4*nc), None)
    return dict(T=T, dims=dict(sh=sh, nb=4, nc=nc))


def check3():
    """the frozen t_free and this program's own path against the loop version, the widest set of offsets on 14 and 12
    nodes; the counts are arbitrary integers, not a sky"""
    rng = np.random.default_rng(1)
    pairs = [(0, 0), (0, 1), (2, 1)]
    lp = np.full(3, -np.log(3.0))
    worst = 0.0
    for nf in (14, 12):
        of = all_offsets(nf)
        t1, t2 = synthetic(rng, nf), synthetic(rng, nf)
        nc = t1['dims']['nc']
        H = {q: rng.integers(0, 9, (1, 4*nc)).astype(float) for q in F.ALLQ}
        b = float(FREE.brute_T(H, [t1], pairs, lp, of)[0])
        v = float(FREE.t_free(H, [t1], pairs, lp, offsets=of)['T_free'][0])
        z = lnz(F.per_bin(H, t1), pairs, lp, offsets=of)
        # two shares: the loop on a table whose close-bin columns come from t1 and wide-bin columns from t2
        ts = dict(T={q: (np.concatenate([t1['T'][q][0][:, :nc], t2['T'][q][0][:, nc:]], axis=1), None) for q in F.ALLQ},
                  dims=t1['dims'])
        bs = float(FREE.brute_T(H, [ts], pairs, lp, of)[0])
        zs = lnz(splice(F.per_bin(H, t1), F.per_bin(H, t2)), pairs, lp, offsets=of)
        e = [abs(v - b), abs((z[1] - z[0]) - b), abs((zs[1] - zs[0]) - bs)]
        say(f'  {nf} nodes, offsets {of[0]} to {of[-1]}: loop {b:+.9f}, t_free {v:+.9f}, own sums {z[1] - z[0]:+.9f}; two '
            f'tables joined: loop {bs:+.9f}, own {zs[1] - zs[0]:+.9f}; largest difference {max(e):.2e}')
        worst = max([worst] + e) if np.all(np.isfinite(e)) else np.inf
    return worst


def checks(X):
    """checks 1 to 3 of the plan; raises Failed at the first that fails. -> the arrays of the read's tables on the full
    grid, of the first test's tables at 0.20 on their grid, and the numbers of the read's tables on both grids"""
    say('CHECK 1: the read\'s tables (wb4q), full grid, against data/dr4_wb5_read.txt to the four printed decimals')
    rec = record_values(X.rec_txt)
    L4, full = {}, {}
    ok = True
    for h, d in READINGS:
        L4[(h, d)] = load_L(X, 'wb4q', 0.20, G_READ, h, d)
        v = full[(h, d)] = stats([L4[(h, d)]], X.pairs, X.lp)
        got = tuple(f'{v[k]:+.4f}' for k in 'TSG')
        same = got == rec[(h, d)]
        ok = ok and same
        say(f'  {rname(h, d)}: T {got[0]} S {got[1]} G {got[2]}; record T {rec[(h, d)][0]} S {rec[(h, d)][1]} '
            f'G {rec[(h, d)][2]}: {"equal" if same else "DIFFERENT"}')
    say(f'CHECK 1: {"PASS" if ok else "FAIL"}')
    if not ok:
        raise Failed('check 1')
    say('CHECK 2: the read\'s tables cut to the shared grid against the first test\'s tables (wb1q) at 0.20 cut to the same')
    L1, short = {}, {}
    worst = 0.0
    for h, d in READINGS:
        L1[(h, d)] = load_L(X, 'wb1q', 0.20, G_FIRST, h, d)
        a = short[(h, d)] = stats([cut(L4[(h, d)], G_READ, G_SHARED)], X.pairs, X.lp)
        b = stats([cut(L1[(h, d)], G_FIRST, G_SHARED)], X.pairs, X.lp)
        e = [abs(a[k] - b[k]) for k in 'TSG']
        worst = max([worst] + e) if np.all(np.isfinite(e)) else np.inf
        say(f'  {rname(h, d)}: |difference| of T {e[0]:.2e}, S {e[1]:.2e}, G {e[2]:.2e}')
    ok = worst <= TOL2
    say(f'CHECK 2: {"PASS" if ok else "FAIL"} (largest difference {worst:.2e}, line {TOL2:g})')
    if not ok:
        raise Failed('check 2')
    say('CHECK 3: the freed noise factor against a brute-force sum on small synthetic tables')
    worst = check3()
    ok = worst <= TOL3
    say(f'CHECK 3: {"PASS" if ok else "FAIL"} (largest difference {worst:.2e}, line {TOL3:g})')
    if not ok:
        raise Failed('check 3')
    return L4, L1, full, short


def say_cost(full, short):
    say('COST OF THE SHORTER GRID, not a variant: the read\'s tables at 0.20 on the shared grid minus the full grid')
    for r in READINGS:
        a, b = short[r], full[r]
        say(f'  {rname(*r)}: T {a["T"]:+.4f} ({a["T"] - b["T"]:+.4f}); S {a["S"]:+.4f} ({a["S"] - b["S"]:+.4f}); '
            f'G {a["G"]:+.4f} ({a["G"] - b["G"]:+.4f})')


def say_guard():
    say(f'own sums against the frozen evidences and evidences_free on the same arrays: {GUARD["n"]} comparisons, largest '
        f'difference {GUARD["worst"]:.2e} (the program stops above {GUARD_TOL:g})')


def say_head(X, title):
    say(title)
    say('plan: DR4-WB5-LOOK.md, dated addition of 2026-12-24; a description of data already read: no letter, no cell')
    say('no simulated sky is drawn, so no variant has a rate of wrong outcomes; "thresholds met" describes three numbers and '
        'is not the outcome of a test')
    say(f'started {R5.stamp()}')
    for nm in ('dr4_ws_sens.py', 'dr4_wb5_read.py', 'dr4_wb5_free.py', 'dr4_wb4_decide.py', 'dr4_wb1_power_full.py'):
        say(f'program calcs/{nm} SHA-256 {R5.sha_file(os.path.join(HERE, nm))}')
    say(f'data {R5.rel(R5.REAL_DATA)} SHA-256 {X.data_sha}')


def say_tables():
    sets = sorted({re.sub(r'p\d+$', '', t) for t in LOADED})
    say(f'tables loaded: {len(LOADED)} ({sum(LOADED.values())} files); tags (six populations each): ' + ', '.join(sets))


# ------------------------------------------------------------ the variants
def met(v):
    return bool(v['T'] <= T_MAX and v['S'] < 0 and v['G'] <= G_MAX)


def variant(X, name, make, grid, shares, off_of=None, line=True):
    """print one variant in the four readings and return its numbers. make(reading) -> list of arrays (one per entry of
    shares); off_of = (words, offsets) for the variants with a freer noise factor: then ln Z and the best nodes are those of
    that freedom, and T, S and G (two nodes) of the same tables and grid stand beside them"""
    say('')
    say(name)
    res = {}
    for r in READINGS:
        Ls = make(r)
        assert len(Ls) == len(shares) and all(L[0].shape[5:7] == (len(grid['fpm']), len(grid['kw']))
                                              and L[0].shape[8] == len(grid['ws']) for L in Ls)
        v = res[r] = stats(Ls, X.pairs, X.lp, offs=(off_of[1],) if off_of else ())
        z = v['z']
        s = f'  {rname(*r)}: T {v["T"]:+.4f}; S {v["S"]:+.4f}; G (two nodes) {v["G"]:+.4f}'
        if off_of:
            z, v['Gfree'] = v['free'][0]
            s += f'; G ({off_of[0]}) {v["Gfree"]:+.4f}'
        say(s + f'; ln Z Newton {z[0]:.4f}, law {z[1]:.4f}')
        for ai in (0, 1):
            if off_of:
                assert len(Ls) == 1
                nd = best_free(Ls[0], X.pairs, ai, off_of[1])
            else:
                nd = D.profile_fit(Ls, X.pairs, ai, ALLB, ALLB)[1][0]
            v[HYP[ai]] = nd
            say(f'    best {HYP[ai]}: ' + node_text(nd, X, grid, shares))
    if line and not off_of:
        say(f'  thresholds (T <= -10, S < 0, G <= -5, G with two nodes) met in all four readings: '
            f'{"yes" if all(met(v) for v in res.values()) else "NO"}')
    return res


def say_preferred(title, res):
    say('')
    say(title)
    for r in READINGS:
        for ai in (0, 1):
            zs = {k: float(v[r]['z'][ai]) for k, v in res.items()}
            top = max(zs, key=zs.get)
            say(f'  {rname(*r)} {HYP[ai]}: largest at {top}; ln Z minus the largest: '
                + ', '.join(f'{k} {z - zs[top]:+.2f}' for k, z in zs.items()))


def variants(X, L4, LS, full):
    """V1 to V6 of the plan. L4: the read's tables, full grid, per reading; LS: {share: per reading}, the first two tests'
    tables on their own grid"""
    P = {w: {r: cut(LS[w][r], G_FIRST, G_SHARED) for r in READINGS} for w in SHARES}
    say('')
    say('HOW TO READ THE LINES. Newton = amplitude 0, law = amplitude 1; T = ln Z law - ln Z Newton, so negative favours '
        'Newton.')
    say('Best nodes (largest likelihood over all four bins, clean strata, flat): fc_c, fc_w companion fraction of close and '
        'wide pairs; ff far-field share;')
    say('kw companion motion factor; ws second width (km/s); per stratum fpm noise factor and sq spread. * = an end of its '
        'grid (ff has two nodes only, so it')
    say('always carries the mark; 0 is a natural lower end of fc, ws and sq). ln Z is an unnormalised sum over the grid '
        'nodes: compare it within one grid only.')
    for nm, g in (('full grid of the read', G_READ), ('shared grid', G_SHARED), ('grid of V5', G_FIRST)):
        n = (len(g['fpm'])*len(D.SQ_VALUES))**len(F.CLEAN)*len(D.FF_VALUES)*len(g['kw'])*len(g['ws'])
        say(f'  {nm}: fpm {" ".join(f"{x:g}" for x in g["fpm"])}; kw {" ".join(f"{x:g}" for x in g["kw"])}; '
            f'ws {" ".join(f"{x:g}" for x in g["ws"])}; ln(number of nodes) {np.log(n):.4f}')

    variant(X, 'THE REGISTERED SETTING (no variant): share 0.20, the read\'s tables, full grid', lambda r: [L4[r]], G_READ,
            [(0.2, 0.2)])
    V1 = {f'{w:.2f}': variant(X, f'V1 share {w:.2f} in every bin, shared grid', lambda r, w=w: [P[w][r]], G_SHARED,
                              [(w, w)]) for w in SHARES}
    combos = [(c, w) for c in SHARES for w in SHARES]
    V2 = {f'{c:.2f}/{w:.2f}': variant(X, f'V2 share {c:.2f} in the close bin, {w:.2f} in the wide bins, shared grid',
                                      lambda r, c=c, w=w: [splice(P[c][r], P[w][r])], G_SHARED, [(c, w)])
          for c, w in combos}
    V3 = {'four': variant(X, 'V3 flat average of the evidence over the four shares of V1 (best node: over the four)',
                          lambda r: [P[w][r] for w in SHARES], G_SHARED, [(w, w) for w in SHARES]),
          'sixteen': variant(X, 'V3 flat average of the evidence over the sixteen combinations of V2 (best node: over the '
                             'sixteen)', lambda r: [splice(P[c][r], P[w][r]) for c, w in combos], G_SHARED, combos)}
    V4 = {}
    for words, of in (('up to 3 nodes', upto(3)), ('up to 5 nodes', upto(5)), ('all nodes', all_offsets(len(FPM14)))):
        V4[f'0.20 full grid, {words}'] = variant(
            X, f'V4 noise factor of the wide pairs free, {words}; share 0.20, the read\'s tables, full grid',
            lambda r: [L4[r]], G_READ, [(0.2, 0.2)], (words, of))
    for w in SHARES:
        V4[f'{w:.2f} shared grid, all nodes'] = variant(
            X, f'V4 noise factor of the wide pairs free, all nodes; share {w:.2f} in every bin, shared grid',
            lambda r, w=w: [P[w][r]], G_SHARED, [(w, w)], ('all nodes', all_offsets(len(FPM12))))
    V5 = {f'{w:.2f}': variant(X, f'V5 companion motion factor 0.25 to 1.4; share {w:.2f} in every bin',
                              lambda r, w=w: [LS[w][r]], G_FIRST, [(w, w)]) for w in SHARES}
    V6 = {}
    for gone in ((0.9,), (0.9, 1.2)):
        g = dict(G_READ, fpm=tuple(x for x in FPM14 if x not in gone))
        assert len(g['fpm']) == len(FPM14) - len(gone)
        V6[gone] = variant(X, f'V6 noise factor {" and ".join(f"{x:g}" for x in gone)} removed; share 0.20, the read\'s '
                           'tables', lambda r, g=g: [cut(L4[r], G_READ, g)], g, [(0.2, 0.2)], line=False)

    say_preferred('WHICH SHARE EACH HYPOTHESIS PREFERS, V1 (one share for all bins). No measurement of the share', V1)
    say_preferred('WHICH SHARE EACH HYPOTHESIS PREFERS, V2 (close/wide). No measurement of the share', V2)

    say('')
    say('THE READING FIXED IN THE PLAN')
    allv = {**{f'V1 {k}': v for k, v in V1.items()}, **{f'V2 {k}': v for k, v in V2.items()},
            **{f'V3 {k}': v for k, v in V3.items()}}
    bad = [k for k, v in allv.items() if not all(met(x) for x in v.values())]
    if not bad:
        say('  share: within the shares 0.10 to 0.25, alike or different for close and wide pairs, the three numbers of the '
            'rule stay beyond their thresholds')
    else:
        say('  share: the three numbers depend on the share; variants that do not meet the thresholds: ' + ', '.join(bad))
    strong = False
    for r in READINGS:
        ts = {k: float(v[r]['T']) for k, v in allv.items()}
        lo, hi = min(ts, key=ts.get), max(ts, key=ts.get)
        sm = min(ts, key=lambda k: abs(ts[k]))
        strong = strong or abs(ts[sm]) < 0.5*abs(full[r]['T'])
        say(f'  {rname(*r)}: smallest T {ts[lo]:+.4f} ({lo}), largest T {ts[hi]:+.4f} ({hi}); smallest size of T '
            f'{abs(ts[sm]):.4f} ({sm}), {abs(ts[sm])/abs(full[r]["T"]):.3f} of the registered size')
    if strong:
        say('  share: the margin depends strongly on the share')
    ok4 = {k: all(v['Gfree'] <= G_MAX for v in x.values()) for k, x in V4.items() if 'all nodes' in k}
    say('  noise: G with all nodes at most -5 in all four readings: ' + '; '.join(f'{k.split(", ")[0]}: {"yes" if o else "NO"}'
                                                                               for k, o in ok4.items()))
    w4 = 'tying the noise factor of the wide pairs to that of the close pairs is not what carries the numbers'
    if all(ok4.values()):
        say(f'  noise: {w4}')
    else:
        say(f'  noise: {w4.replace("is not what", "is what")}')
    ok5 = {k: all(met(v) for v in x.values()) for k, x in V5.items()}
    say('  companion motion factor: thresholds met in all four readings, per share: '
        + '; '.join(f'{k}: {"yes" if o else "NO"}' for k, o in ok5.items()))
    if all(ok5.values()):
        say('  companion motion factor: the end of the grid at 0.5 is not what carries the numbers')
    else:
        say('  companion motion factor: the end of the grid at 0.5 is what carries the numbers')
    for k, x in V5.items():
        say(f'    share {k}, best kw of Newton: ' + '; '.join(
            f'{rname(*r)} {G_FIRST["kw"][x[r]["Newton"]["kw"]]:g} '
            f'({"on the new end 0.25" if x[r]["Newton"]["kw"] == 0 else "on the end 1.4" if x[r]["Newton"]["kw"] == 5 else "inside the grid"})'
            for r in READINGS))
    say('  lowest noise nodes (numbers only; nothing is concluded about nodes below 0.9), T and its change against the '
        'registered setting:')
    for gone, x in V6.items():
        say(f'    without {" and ".join(f"{g:g}" for g in gone)}: ' + '; '.join(
            f'{rname(*r)} {x[r]["T"]:+.4f} ({x[r]["T"] - full[r]["T"]:+.4f})' for r in READINGS))


# ------------------------------------------------------------ the modes
def end_line():
    pk = peak_gb()
    say(f'elapsed {time.time() - T_START:.0f} s' + (f'; peak memory {pk:.1f} GB' if pk else '') + f'; finished {R5.stamp()}')


def selftest():
    ok = False
    try:
        X = setup()
        say_head(X, 'SELF-TEST of the second look at the statistic of WB5: the three checks of the plan; no variant is computed')
        _, _, full, short = checks(X)
        say_cost(full, short)
        say_guard()
        say_tables()
        ok = True
    except (Failed, SystemExit, RuntimeError, AssertionError, OSError) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {e}'.encode('ascii', 'replace').decode())
    end_line()
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_text(OUT_SELF, '\n'.join(LINES) + '\n', overwrite=True)
    sys.exit(0 if ok else 1)


def run():
    if os.path.exists(OUT_RUN):
        sys.exit('dr4_ws_sens: data/dr4_ws_sens.txt exists; the run is made once and never overwritten')
    ECHO['on'] = False                   # nothing is shown before the record is complete
    try:
        X = setup()
        say_head(X, 'THE STATISTIC OF WB5 UNDER OTHER SETTINGS: a second look at the wide pairs')
        L4, L1, full, short = checks(X)
        say_cost(full, short)
    except (Failed, SystemExit, RuntimeError, AssertionError, OSError) as e:
        print('\n'.join(LINES))
        sys.exit(f'dr4_ws_sens: a check failed ({R5.mask(e)}); no variant is computed, nothing is written')
    LS = {0.20: L1}
    for w in SHARES:
        if w not in LS:
            LS[w] = {(h, d): load_L(X, TAG_SET[w], w, G_FIRST, h, d) for h, d in READINGS}
    variants(X, L4, LS, full)
    say('')
    say_guard()
    say_tables()
    end_line()
    text = '\n'.join(LINES) + '\n'
    write_text(OUT_RUN, text, overwrite=False)
    print(text)
    print(f'written data/dr4_ws_sens.txt SHA-256 {R5.sha_file(OUT_RUN)}')


if __name__ == '__main__':
    if sys.argv[1:] == ['selftest']:
        selftest()
    elif sys.argv[1:] == ['run']:
        run()
    else:
        sys.exit('usage: py -X utf8 calcs/dr4_ws_sens.py selftest | run')
