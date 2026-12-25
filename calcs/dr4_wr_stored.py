# -*- coding: utf-8 -*-
"""
WHAT THE STORED TABLES OF THE READ ALREADY SAY: THE STATISTIC OF WB5 UNDER FOUR MORE SETTINGS.

The plan is the dated addition of 2026-12-25 of DR4-WB5-LOOK.md ("what the stored tables of the read already say; plan").
This is a description of data already read, made after the registered T is known: it names no letter, fills no cell and
changes no record. No table is built. Everything is computed from the twelve tables of the registered read (tag wb4q:
two values of H0, six simulated populations, share 0.20) and the frozen data file.

The frozen programs are imported as libraries only: calcs/dr4_ws_sens.py (the second look) and, through it,
calcs/dr4_wb5_read.py, calcs/dr4_wb5_free.py, calcs/dr4_wb4_decide.py and calcs/dr4_wb1_power_full.py. None of their
command lines is run and none of their writers is called. One name of a frozen module is replaced in memory while tables
are loaded, and put back after: files_of of calcs/dr4_wb4_decide.py, which names the two files of a table in one
directory. The large files of the tables now lie on another drive than their small partner files; inside the block the
function answers with the large file in one directory and the small one in another. Both are checked by SHA-256 against
the list of the read (data/dr4_wb4_tables.sha256) before anything is loaded. In the mode mock the tables loaded here are
also handed to the frozen function that draws a made-up sky, through that module's own table cache.

What is computed, in the four readings (H0 67.4 and 73.0; the tables of half B, "A->B", and of half A, "B->A"):
  a  T, S and G with the table of each of the six simulated populations alone (a registered reading averages three);
  b  T, S and G with the law at strength 0.8, the third amplitude stored in every table, in the place of strength 1;
  c  T with the noise factor held (0.9 and 1.2 are stored nodes; 1.0 and 1.1 lie between them and are taken on the
     straight line between the two nodes, in per-bin log likelihood) while the spread that multiplies a pair's speed
     (sq, 0 to 0.3) stays free, with the second width free (c1) and with it held at zero (c2); and T with the second
     width held at zero and everything else free (c3). A held setting sums over a part of the nodes of the registered
     sum, so its ln Z minus the registered ln Z is the logarithm of the share of the registered sum on those nodes: the
     loss of log evidence. c1 and c2 are read only if the smaller of the two hypotheses' losses is at most LOSS_MAX;
  d  the scatter parameters (noise factor and spread of each clean stratum, second width) held for BOTH hypotheses at
     Newton's best values, and at the law's best values.
How a number is formed: as in calcs/dr4_ws_sens.py. The per-bin log likelihood L of the frozen per_bin is summed by the
frozen marg_q and marg_free; T = ln Z(law) - ln Z(Newton), S = T - T_close, G = T with the noise factor of the wide
pairs free by up to two nodes. The sums of this program are compared with stats of calcs/dr4_ws_sens.py (and through it
with the frozen evidences and evidences_free) on the same arrays, and the program stops above GUARD_TOL.

Modes:
  py -X utf8 calcs/dr4_wr_stored.py check     the gates: hashes of the twelve tables; the arrays against the frozen
                                              path bit for bit; the registered T, S, G and every value that the records
                                              give for these tables at a share of 0.20 -> data/dr4_wr_stored_check.txt
  py -X utf8 calcs/dr4_wr_stored.py mock [N]  the same code on made-up skies of the registered size (N per kind, default
                                              100): how often each sentence of the plan would be written
                                              -> data/dr4_wr_stored_mock.txt
  py -X utf8 calcs/dr4_wr_stored.py look      once: a marker, the gates again, then a to d -> data/dr4_wr_stored_look.txt
Where the tables lie (environment variables, with the places used here as defaults): DR4_WR_TABLES, the directory of the
twelve large files; DR4_WR_PARTNERS, a directory that holds copies of their twelve small partner files and nothing else;
DR4_WR_MOVE_LIST, the list of names, bytes and SHA-256 written when the large files were moved.
"""
import contextlib
import hashlib
import io
import os
import re
import sys
import time

T_START = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_ws_sens.py')]
import dr4_ws_sens as S                  # noqa: E402  as a library: its modes run only under its own name
sys.argv = _argv
import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402

R5, D, F, FREE = S.R5, S.D, S.F, S.FREE
DATA = S.DATA
Failed = S.Failed
NPY_ROOT = (os.environ.get('DR4_WR_TABLES') or 'A:/PhysicsResearch_data').replace('\\', '/').rstrip('/')
NPZ_ROOT = (os.environ.get('DR4_WR_PARTNERS') or 'A:/PhysicsResearch_wr/wb4q_partners').replace('\\', '/').rstrip('/')
MOVE_LIST = (os.environ.get('DR4_WR_MOVE_LIST') or NPY_ROOT + '/moved_tables_1225.txt').replace('\\', '/')
READ_HASHES = os.path.join(DATA, 'dr4_wb4_tables.sha256')
SENS_TXT = os.path.join(DATA, 'dr4_ws_sens.txt')
SENS_SHA = '4dcc489bccedec743306a45d47ec6f99a7ca0d4930ebba3fdb4a65c4079e9243'
LOOK1_TXT = os.path.join(DATA, 'dr4_wb5_look.txt')
LOOK1_SHA = '3397d454be08c32af969bfb9afa250e2a183654c6ad5e707d09427bfcbff4c31'
OUT_CHECK = os.path.join(DATA, 'dr4_wr_stored_check.txt')
OUT_MOCK = os.path.join(DATA, 'dr4_wr_stored_mock.txt')
OUT_MOCK_NPZ = os.path.join(DATA, 'dr4_wr_stored_mock.npz')
OUT_LOOK = os.path.join(DATA, 'dr4_wr_stored_look.txt')
MARKER = os.path.join(DATA, 'dr4_wr_stored_look.started')
OVERWRITE = {OUT_CHECK: True, OUT_MOCK: True, OUT_MOCK_NPZ: True, OUT_LOOK: False, MARKER: False}   # every name written

TAGSET, SHARE = 'wb4q', 0.20
HS = (674, 730)
POPS = tuple(F.POPS6)
READINGS = S.READINGS
ALLB = S.ALLB
FULL = dict(fpm=tuple(S.FPM14), kw=tuple(S.G_READ['kw']), sq=tuple(D.SQ_VALUES), ws=tuple(S.G_READ['ws']))
AX = dict(fpm=5, kw=6, sq=7, ws=8)       # axes of L[q]: (sky, bin, amplitude, fc, ff, fpm, kw, sq, ws)
HELD = (0.9, 1.0, 1.1, 1.2)              # the noise factors of c; 0.9 and 1.2 are stored nodes
HELD_NODES = (0.9, 1.2)
T_MAX, G_MAX = S.T_MAX, S.G_MAX          # the thresholds of the registered rule, used here as a description
FAV = 10.0
LOSS_MAX = 50.0                          # c is read only if the smaller loss of log evidence under the held setting is at most this
GUARD_TOL, AMP_TOL, SPLIT_TOL = 1e-9, 1e-9, 1e-7
WR_SEED = 8_020_261_225                  # above every seed of WB1 to WB5 and of their counts (the highest: 7,020,261,223 up)
NUM = r'([-+]?[0-9.]+)'

A_YES = 'each of the six stored populations, taken alone, keeps the three numbers of the rule beyond their thresholds at both values of H0'
A_NO = 'not every stored population, taken alone, keeps the three numbers of the rule beyond their thresholds'
A_STRONG = 'the margin depends strongly on the draw of orbits'
A_LIMIT = ('six stored draws are not a fresh simulation: they are the draws the registered read was made with, and a new draw of '
           'orbits has not been made')
B_YES = 'at strength 0.8 the three numbers of the rule stay beyond their thresholds in all four readings'
B_NO = 'at strength 0.8 the three numbers of the rule do not all stay beyond their thresholds'
B_LIMIT = ('strength 0.8 is not the scale of the 2019 paper: far out the two give nearly the same speeds, at 2 kAU they do not, and '
           'no table was built at that scale')
C_SET = dict(c1='the second width free', c2='the second width held at zero')
C_YES = ('with the noise factor held at 0.9 and at 1.2 times the formal errors, the spread proportional to speed free up to 0.3 '
         'and {w}, T stays beyond -10 in all four readings')
C_NO = ('with the noise factor held at 0.9 or 1.2 times the formal errors, the spread proportional to speed free up to 0.3 and '
        '{w}, T does not stay beyond -10')
C_NO_MEANS = ('under that description of the scatter the stored tables give no evidence against the law at the registered '
              'threshold. The registered result stands as registered, for the registered model; it is not shown to hold with the '
              'formal errors taken at face value')
C_CANNOT = ('with the noise factor held at 0.9 and 1.2 times the formal errors, the spread proportional to speed free up to 0.3 '
            'and {w}, both hypotheses lose more than 50 units of log evidence against the registered setting: within the model '
            'the pairs reject this description of the scatter. Made-up Newtonian skies of which the same is true gave T on either '
            'side of zero (data/dr4_wr_stored_mock.txt), so nothing is read from T under this setting')
C_CROSS = 'in at least one of these fits T is above zero'
C_FAV = 'in at least one of these fits T is +10 or more'
C_END = ('a fit whose spread rests at 0.3, the end of its range, has not found its best value: a longer range could move T '
         'either way')
D_YES = ('with the scatter parameters held for both hypotheses at Newton\'s best values, and at the law\'s best values, T stays '
         'beyond -10 in all four readings: the size of T does not come from the two fits taking different scatter')
D_NO_L = ('with the scatter parameters held for both hypotheses at the law\'s best values T does not stay beyond -10: at that '
          'scatter the pairs do not disfavour the law at the registered threshold, and the registered margin rests on Newton\'s '
          'fit taking other scatter values than the law\'s')
D_NO_N = 'with the scatter parameters held for both hypotheses at Newton\'s best values T does not stay beyond -10'

LINES = []
REC = dict(fo=None)
GUARD = dict(worst=0.0, n=0, amp=0.0, split=0.0)
LOADED = {}


# ------------------------------------------------------------ output
def say(s=''):
    s = R5.mask(str(s))
    for v, t in ((NPY_ROOT, '<tables>'), (NPZ_ROOT, '<partners>')):
        s = s.replace(v, t).replace(v.replace('/', '\\'), t)
    assert all(ord(c) < 128 for c in s), 'a line that is not ASCII'
    LINES.append(s)
    print(s, flush=True)
    if REC['fo'] is not None:            # the record of the look is written as it goes
        REC['fo'].write((s + '\n').encode('ascii'))
        REC['fo'].flush()
        os.fsync(REC['fo'].fileno())


def write_new(path, data):
    """the one writer of this program: its own names in data/ only; to a temporary name, then renamed"""
    overwrite = OVERWRITE[path]
    assert os.path.basename(path).startswith('dr4_wr_') and os.path.normcase(os.path.dirname(os.path.abspath(path))) == \
        os.path.normcase(os.path.abspath(DATA)), 'not a name this program writes'
    tmp = f'{path}.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(data)
        fo.flush()
        os.fsync(fo.fileno())
    if overwrite:
        os.replace(tmp, path)
    else:
        os.rename(tmp, path)             # refuses an existing destination on Windows


def rname(h, d):
    return S.rname(h, d)


def need(ok, what):
    say(f'  {what}: {"PASS" if ok else "FAIL"}')
    if not ok:
        raise Failed(what)


# ------------------------------------------------------------ the tables: two directories, hashes
def tag_of(h, p):
    return f'{TAGSET}{h}w{int(round(SHARE*100)):02d}rnp{p}'


def files_two(cfg, tag, p):
    """files_of of the frozen module for the tables of the read: the large file in one directory, its partner in another"""
    if not tag.startswith(TAGSET):
        raise Failed(f'a table of another set was asked for ({tag})')
    f = D.G2.files31(tag, 'BE', NPY_ROOT, seed=p)
    g = D.G2.files31(tag, 'BE', NPZ_ROOT, seed=p)
    return dict(f, t9i=g['t9i'], t9j=g['t9j'])


@contextlib.contextmanager
def two_roots():
    """the frozen loader finds the two files of a table of the read in two directories inside this block only"""
    old = D.files_of
    D.files_of = files_two
    try:
        yield
    finally:
        D.files_of = old


def verify_tables():
    """the 24 files of the twelve tables: SHA-256 against the list of the read; the twelve large files also against the
    list written when they were moved to another drive (bytes and SHA-256)"""
    listed = {}
    for ln in io.open(READ_HASHES, encoding='utf-8').read().splitlines():
        m = re.fullmatch(r'([0-9a-f]{64})  data/(\S+)', ln)
        if m:
            listed[m.group(2)] = m.group(1)
    if not os.path.isfile(MOVE_LIST):
        raise Failed('the list written at the move of the tables is not beside them')
    moved = {}
    for ln in io.open(MOVE_LIST, encoding='utf-8').read().splitlines():
        m = re.fullmatch(r'(\S+) (\d+) ([0-9a-f]{64}) \d+', ln)
        if m:
            moved[m.group(1)] = (int(m.group(2)), m.group(3))
    n = 0
    for h in HS:
        for p in POPS:
            f = files_two(None, tag_of(h, p), p)
            for k in ('t9i', 'l9i'):
                nm = os.path.basename(f[k])
                if nm not in listed:
                    raise Failed(f'{nm} is not in the list of the read')
                if not os.path.isfile(f[k]):
                    raise Failed(f'{nm} is absent')
                sha = R5.sha_file(f[k])
                if sha != listed[nm]:
                    raise Failed(f'{nm} is not the file of the list of the read (SHA-256)')
                if k == 'l9i' and (nm not in moved or moved[nm] != (os.path.getsize(f[k]), sha)):
                    raise Failed(f'{nm} is not the file of the list of the move (bytes or SHA-256)')
                n += 1
    say(f'  {n} files of the twelve tables {TAGSET} at a share of {SHARE:.2f}: SHA-256 as in data/dr4_wb4_tables.sha256 '
        f'(SHA-256 of that list {R5.sha_file(READ_HASHES)}); the twelve large files also as in the list of the move '
        f'(bytes and SHA-256; SHA-256 of that list {R5.sha_file(MOVE_LIST)})')
    return n


# ------------------------------------------------------------ configuration, data, arrays
def setup_model():
    """configuration and companion pairs as the registered read took them (setup of calcs/dr4_ws_sens.py without its data
    lines): no data file is opened"""
    X = S.Setup()
    M3, _ = R5.load_m3()
    X.cfg, ctx = R5.ctx_of(M3)
    X.pairs, X.lp = ctx['pairs'], ctx['lp']
    X.fc = tuple(X.cfg['fcgrid'])
    if tuple(X.cfg['fpmgrid']) != FULL['fpm'] or tuple(X.cfg['kwgrid']) != FULL['kw'] or \
            tuple(X.cfg['wsgrid']) != FULL['ws'] or tuple(X.cfg['weights']) != (SHARE,):
        raise Failed('the configuration of the read has other grids than this program names')
    if tuple(F.CLEAN) != (0, 1) or tuple(X.cfg['amps'][:2]) != (0.0, 1.0):
        raise Failed('clean strata or amplitude order are not those of the read')
    X.counts, X.Hq, X.lnpi, X.data_sha, X.rec_txt = None, None, None, None, None
    return extra(X, M3, ctx)


def setup_real():
    """setup of calcs/dr4_ws_sens.py itself: the data through the frozen loader, named by hash in the record of the read"""
    X = S.setup()
    M3, _ = R5.load_m3()
    _, ctx = R5.ctx_of(M3)
    return extra(X, M3, ctx)


def extra(X, M3, ctx):
    if tuple(X.cfg['amps']) != (0.0, 1.0, 0.8):
        raise Failed('the amplitudes of the configuration are not 0, 1 and 0.8')
    if not np.allclose(X.lp, X.lp[0], atol=0, rtol=0):
        raise Failed('the weights of the companion pairs are not flat')
    X.box_idx, X.axes, X.m3 = ctx['box_idx'], ctx['axes'], M3
    X.cq = None
    return X


def load_unit(X, h, half):
    """the tables of the three populations of one half at one H0, by the frozen loader, with the checks of load_L of
    calcs/dr4_ws_sens.py -> (the three averaged by the frozen avg_runs, {population: its own table})"""
    cfg = dict(X.cfg, fpmgrid=FULL['fpm'], kwgrid=FULL['kw'], wsgrid=FULL['ws'], weights=(SHARE,))
    runs, singles = [], {}
    with two_roots():
        for p in dict(A=F.HALF_A6, B=F.HALF_B6)[half]:
            tag = tag_of(h, p)
            assert tag == D.tag_of(cfg, h, SHARE, 'n', p)
            r = D.load_run_x(cfg, tag, p, SHARE)
            LOADED[tag] = 2
            c = {q: np.asarray(r['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64) for q in F.ALLQ}
            if X.cq is None:
                X.cq = c
            if not all(np.array_equal(c[q], X.cq[q]) for q in F.ALLQ) or (X.counts is not None and not all(
                    np.array_equal(c[q], X.counts[q].reshape(4, -1).sum(axis=1)) for q in F.ALLQ)):
                raise Failed(f'{tag}: its pair counts per stratum and bin are not those of the data or of the other tables')
            if X.lnpi is None:
                X.lnpi = r['LNPI']
            if not np.array_equal(r['LNPI'], X.lnpi):
                raise Failed(f'{tag}: its companion nodes are not those of the other tables')
            runs.append(r)
            singles[p] = dict(T=dict(r['T']), dims=r['dims'], LNPI=r['LNPI'], D2=r['D2'], fpm=r['fpm'])
    R5.tables_ok()
    tab = F.avg_runs(runs)               # frees the three in `runs`; `singles` keeps their arrays
    for q in F.ALLQ:
        if not np.all(np.isfinite(tab['T'][q][0])):
            raise Failed(f'{TAGSET} H0 {h} half {half}: a log probability that is not finite')
    return tab, singles


def six_of(tabs):
    """the six populations averaged: the flat mean of the two halves' means (shallow copies: avg_runs empties its inputs)"""
    return F.avg_runs([dict(t, T=dict(t['T'])) for t in tabs])


def per_bin_all(H, tab, n_amp):
    """{'L': amplitudes 0 and 1 (the call of the registered path), 'L08': amplitudes 0 and 0.8}; L08 only if n_amp = 3"""
    L = F.per_bin(H, tab)
    want = (4, 2, len(FULL['fpm']), len(FULL['kw']), len(FULL['sq']), len(FULL['ws']))
    for q in F.ALLQ:
        s = L[q].shape
        if (s[1], s[4], s[5], s[6], s[7], s[8]) != want or s[2] != 2 or not np.all(np.isfinite(L[q])):
            raise Failed('the per-bin log likelihood has another shape or is not finite')
    if n_amp == 2:
        return dict(L=L)
    L3 = F.per_bin(H, tab, nread=3)
    worst = max(float(np.max(np.abs(L3[q][:, :, :2] - L[q]))) for q in F.ALLQ)
    GUARD['amp'] = max(GUARD['amp'], worst)
    if not worst <= AMP_TOL or not all(np.all(np.isfinite(L3[q])) for q in F.ALLQ):
        raise Failed(f'the three-amplitude read differs from the two-amplitude read by {worst:.2e} or is not finite')
    return dict(L=L, L08={q: np.stack([L[q][:, :, 0], L3[q][:, :, 2]], axis=2) for q in F.ALLQ})


def arrays_of(H, tab, singles):
    """every array of one reading for the counts H {q: (B, 480)}"""
    A = per_bin_all(H, tab, 3)
    A['single'] = {p: per_bin_all(H, t, 2)['L'] for p, t in singles.items()}
    return A


# ------------------------------------------------------------ the statistic (batches of skies)
def lnz(L, X, bins=ALLB, offsets=None):
    """ln Z of Newton and of the law per sky, (B, 2): lnz of calcs/dr4_ws_sens.py for every sky of the array"""
    tot = X.lp[None, None, :, None, None, None]
    for q in F.CLEAN:
        tot = tot + (F.marg_q(L[q], X.pairs, bins) if offsets is None else FREE.marg_free(L[q], X.pairs, offsets, True))
    return logsumexp(tot, axis=(2, 3, 4, 5))


def tsg(L, X, g=True):
    """z (B, 2), T, S (B,) and, with g, G (two nodes)"""
    z = lnz(L, X)
    zc = lnz(L, X, bins=tuple(F.CLOSE_BINS))
    T = z[:, 1] - z[:, 0]
    v = dict(z=z, T=T, S=T - (zc[:, 1] - zc[:, 0]))
    if g:
        zf = lnz(L, X, offsets=R5.G_OFFSETS)
        v['G'] = zf[:, 1] - zf[:, 0]
    return v


def guard(L, X, v, b=0):
    """sky b of the arrays through stats of calcs/dr4_ws_sens.py (which compares with the frozen evidences) against v"""
    w = S.stats([{q: L[q][b:b + 1] for q in L}], X.pairs, X.lp)
    d = [abs(float(w['T']) - float(v['T'][b])), abs(float(w['S']) - float(v['S'][b])),
         float(np.max(np.abs(np.asarray(w['z']) - v['z'][b])))]
    if 'G' in v:
        d.append(abs(float(w['G']) - float(v['G'][b])))
    GUARD['worst'], GUARD['n'] = max([GUARD['worst']] + d), GUARD['n'] + 1
    if not max(d) <= GUARD_TOL:
        raise Failed(f'own sums differ from stats of calcs/dr4_ws_sens.py by {max(d):.2e}')


def met(T, S_, G):
    return bool(T <= T_MAX and S_ < 0 and G <= G_MAX)


def take(L, grid, ax, vals):
    """the nodes `vals` of one axis, by value -> (arrays, grid)"""
    idx = []
    for v in vals:
        hit = [i for i, x in enumerate(grid[ax]) if abs(x - v) < 1e-12]
        if len(hit) != 1:
            raise Failed(f'node {v} of axis {ax} is not once on the grid {grid[ax]}')
        idx.append(hit[0])
    return {q: np.take(L[q], idx, axis=AX[ax]) for q in L}, dict(grid, **{ax: tuple(grid[ax][i] for i in idx)})


def line_fpm(L, grid, lo, hi, v):
    """the noise factor v on the straight line between the stored nodes lo and hi, in per-bin log likelihood"""
    g = grid['fpm']
    i, j = (min(k for k, x in enumerate(g) if abs(x - w) < 1e-12) for w in (lo, hi))
    t = (v - g[i])/(g[j] - g[i])
    return ({q: (1.0 - t)*np.take(L[q], [i], axis=AX['fpm']) + t*np.take(L[q], [j], axis=AX['fpm']) for q in L},
            dict(grid, fpm=(v,)))


def held_fpm(L, grid, v):
    """-> (arrays, grid, how): a stored node, or between the two stored nodes that enclose v"""
    g = grid['fpm']
    if any(abs(x - v) < 1e-12 for x in g):
        return take(L, grid, 'fpm', (v,)) + ('stored node',)
    lo, hi = max(x for x in g if x < v), min(x for x in g if x > v)
    return line_fpm(L, grid, lo, hi, v) + (f'between the nodes {lo:g} and {hi:g}',)


def best(L, X, ai, b=0):
    """the joint best node of one hypothesis for sky b (frozen profile_fit: largest likelihood, flat)"""
    return D.profile_fit([{q: L[q][b:b + 1] for q in L}], X.pairs, ai, ALLB, ALLB)[1][0]


def node_text(nd, X, grid):
    """every fitted parameter of a best node by value; * = an end of its range on the grid of the read; (held) = one node"""
    def e(v, vals):
        return f'{v:g}' + ('*' if abs(v - min(vals)) < 1e-12 or abs(v - max(vals)) < 1e-12 else '')

    def m(ax, i):
        return f'{grid[ax][i]:g} (held)' if len(grid[ax]) == 1 else e(grid[ax][i], FULL[ax])
    ic, iw = X.pairs[nd['p']]
    off = [X.fc[j] - X.fc[i] for i, j in X.pairs]
    o = X.fc[iw] - X.fc[ic]
    s = (f'fc_c {e(X.fc[ic], [X.fc[i] for i, _ in X.pairs])}; fc_w {e(X.fc[iw], [X.fc[j] for _, j in X.pairs])} (minus '
         f'fc_c {o + 0.0:+.2f}{"*" if min(abs(o - min(off)), abs(o - max(off))) < 1e-9 else ""}); '
         f'ff {e(D.FF_VALUES[nd["ff"]], D.FF_VALUES)}; kw {m("kw", nd["kw"])}; ws {m("ws", nd["ws"])}')
    for q in F.CLEAN:
        n = nd['node'][q]
        s += f'; Q{q + 1} fpm {m("fpm", n[0])} sq {m("sq", n[1])}'
    return s


def sq_top(nd, grid):
    """the clean strata whose spread rests on the upper end of its range at a best node"""
    if len(grid['sq']) == 1:
        return []
    return [q for q in F.CLEAN if abs(grid['sq'][nd['node'][q][1]] - max(FULL['sq'])) < 1e-12]


def sq_shares(L, X, grid, b=0):
    """the share of the summed likelihood on each node of the spread, per hypothesis and clean stratum (frozen
    amp_posteriors); text, with * where the upper end holds the largest share"""
    if len(grid['sq']) == 1:
        return ''
    parts = []
    for ai in (0, 1):
        po = D.amp_posteriors([{q: L[q][b:b + 1] for q in L}], X.pairs, X.lp, ai, ALLB, X.box_idx, X.axes)
        for q in F.CLEAN:
            x = po[f'sq{q}'][0]
            parts.append(f'{S.HYP[ai]} Q{q + 1} ' + ' '.join(f'{v:.3f}' for v in x) + ('*' if int(np.argmax(x)) == len(x) - 1 else ''))
    return '; '.join(parts)


# ------------------------------------------------------------ d: the scatter parameters held for both hypotheses
def split(L, X, b=0):
    """sky b. sigma = (second width, noise factor and spread of each clean stratum). Z[a][sigma]: ln of the likelihood
    summed over the other parameters (companion shares, far-field share, companion motion factor) with their flat
    weights; M[a][sigma]: its largest value over them. sig[a]: sigma of the joint best node of hypothesis a."""
    q0, q1 = F.CLEAN
    Z, M, sig, nd = {}, {}, {}, {}
    for a in (0, 1):
        A0 = np.transpose(D.combine_pairs(L[q0][b:b + 1], X.pairs, ALLB, a)[0], (0, 1, 3, 5, 2, 4))   # (P, FF, KW, WS, FPM, SQ)
        A1 = np.transpose(D.combine_pairs(L[q1][b:b + 1], X.pairs, ALLB, a)[0], (0, 1, 3, 5, 2, 4))
        tot = A0[:, :, :, :, :, :, None, None] + A1[:, :, :, :, None, None, :, :]                     # (.., F1, S1, F2, S2)
        M[a] = tot.max(axis=(0, 1, 2))
        Z[a] = logsumexp(tot + X.lp[:, None, None, None, None, None, None, None], axis=(0, 1, 2))
        del tot
        nd[a] = best(L, X, a, b)
        sig[a] = (nd[a]['ws'],) + tuple(nd[a]['node'][q0]) + tuple(nd[a]['node'][q1])
    return Z, M, sig, nd


def split_values(L, X, v, b=0):
    """the numbers of d for sky b; v = tsg of the same arrays (for the identity of the sums)"""
    Z, M, sig, nd = split(L, X, b)
    e = max(abs(float(logsumexp(Z[a])) - float(v['z'][b, a])) for a in (0, 1))
    e = max([e] + [abs(float(M[a][sig[a]]) - float(M[a].max())) for a in (0, 1)])
    GUARD['split'] = max(GUARD['split'], e)
    if not e <= SPLIT_TOL:
        raise Failed(f'the sums of d differ from ln Z, or its best node from the frozen fit, by {e:.2e}')
    sN, sL = sig[0], sig[1]
    return dict(E1=float(Z[1][sN] - Z[0][sN]), E2=float(Z[1][sL] - Z[0][sL]), E0=float(Z[1][sL] - Z[0][sN]),
                P1=float(M[1][sN] - M[0][sN]), P2=float(M[1][sL] - M[0][sL]), P0=float(M[1][sL] - M[0][sN]),
                gainL=float(Z[1][sL] - Z[1][sN]), gainN=float(Z[0][sN] - Z[0][sL]),
                same=[tuple(int(i) for i in np.unravel_index(int(np.argmax(Z[a])), Z[a].shape)) == tuple(sig[a]) for a in (0, 1)],
                sig=sig, nd=nd)


def sigma_text(s):
    return (f'ws {FULL["ws"][s[0]]:g}; Q1 fpm {FULL["fpm"][s[1]]:g} sq {FULL["sq"][s[2]]:g}; Q2 fpm {FULL["fpm"][s[3]]:g} '
            f'sq {FULL["sq"][s[4]]:g}')


# ------------------------------------------------------------ every number of the plan for one reading (batches)
def values(X, A, full_d=True):
    """A = arrays_of(...) of one reading, B skies -> {name: arrays (B,)}. The same function serves the look (B = 1) and
    the made-up skies."""
    L, g0 = A['L'], FULL
    V = dict(reg=tsg(L, X), b=tsg(A['L08'], X), a={p: tsg(Lp, X) for p, Lp in A['single'].items()}, c1={}, c2={}, how={},
             curve={}, sqheld={}, arr={})
    B = len(V['reg']['T'])
    for v in HELD:
        Lh, gh, how = held_fpm(L, g0, v)
        V['c1'][v], V['how'][v] = tsg(Lh, X, g=False), how
        Lh0, gh0 = take(Lh, gh, 'ws', (0.0,))
        V['c2'][v] = tsg(Lh0, X, g=False)
        V['arr'][('c1', v)], V['arr'][('c2', v)] = (Lh, gh), (Lh0, gh0)
    for v in FULL['fpm']:
        V['curve'][v] = V['c1'][v] if v in V['c1'] else tsg(take(L, g0, 'fpm', (v,))[0], X, g=False)
    L0, gl0 = take(L, g0, 'ws', (0.0,))
    V['c3'], V['arr']['c3'] = tsg(L0, X), (L0, gl0)
    for v in FULL['sq']:
        Ls, gs = take(L, g0, 'sq', (v,))
        V['sqheld'][v], V['arr'][('sq', v)] = tsg(Ls, X), (Ls, gs)
    # the error of the straight line, on stored nodes: 1.2 from 0.9 and 1.5; 1.5 from 1.2 and 1.8
    V['line'] = {}
    for lo, mid, hi in ((0.9, 1.2, 1.5), (1.2, 1.5, 1.8)):
        Lm, gm = line_fpm(L, g0, lo, hi, mid)
        V['line'][mid] = (tsg(Lm, X, g=False)['T'] - V['curve'][mid]['T'],
                          tsg(take(Lm, gm, 'ws', (0.0,))[0], X, g=False)['T']
                          - tsg(take(take(L, g0, 'fpm', (mid,))[0], dict(g0, fpm=(mid,)), 'ws', (0.0,))[0], X, g=False)['T'])
    V['d'] = [split_values(L, X, V['reg'], b) for b in range(B)] if full_d else None
    V['sqtop'] = np.zeros(B, dtype=bool)   # the spread on 0.3 at a best node of the four held fits that carry the sentence
    for kind in ('c1', 'c2'):
        for v in HELD_NODES:
            Lh, gh = V['arr'][(kind, v)]
            for ai in (0, 1):
                for b, nd in enumerate(D.profile_fit([Lh], X.pairs, ai, ALLB, ALLB)[1]):
                    V['sqtop'][b] = V['sqtop'][b] or bool(sq_top(nd, gh))
    return V


def collect(Vs, b=0):
    """the numbers the sentences need, for sky b of the readings Vs {reading: values}"""
    C = dict(a=[], b=[], c=[], d=[], reg=[])
    for r, V in Vs.items():
        C['reg'].append((float(V['reg']['T'][b]), float(V['reg']['S'][b]), float(V['reg']['G'][b])))
        for p, v in V['a'].items():
            C['a'].append((r, p, float(v['T'][b]), float(v['S'][b]), float(v['G'][b]), float(V['reg']['T'][b])))
        C['b'].append((float(V['b']['T'][b]), float(V['b']['S'][b]), float(V['b']['G'][b])))
        for kind in ('c1', 'c2'):
            for v in HELD_NODES:         # with ln Z under the held setting minus ln Z of the registered one, per hypothesis
                z, z0 = V[kind][v]['z'][b], V['reg']['z'][b]
                C['c'].append((r, kind, v, float(V[kind][v]['T'][b]), float(z[0] - z0[0]), float(z[1] - z0[1])))
        C['d'].append((r, V['d'][b]['E1'], V['d'][b]['E2']))
    return C


def loss_of(C, kind):
    """the smaller of the two hypotheses' losses of log evidence under a held setting, its largest value over the
    readings and the two stored nodes (0 or more)"""
    return max(min(-x[4], -x[5]) for x in C['c'] if x[1] == kind)


def sentences(C):
    """which sentences of the plan the numbers C give"""
    return dict(
        reg=all(met(*x) for x in C['reg']),
        A=all(met(*x[2:5]) for x in C['a']),
        A_strong=any(abs(x[2]) < 0.5*abs(x[5]) for x in C['a']),
        B=all(met(*x) for x in C['b']),
        C1_can=loss_of(C, 'c1') <= LOSS_MAX,
        C1=all(x[3] <= T_MAX for x in C['c'] if x[1] == 'c1'),
        C1_cross=any(x[3] > 0 for x in C['c'] if x[1] == 'c1'),
        C1_fav=any(x[3] >= FAV for x in C['c'] if x[1] == 'c1'),
        C2_can=loss_of(C, 'c2') <= LOSS_MAX,
        C2=all(x[3] <= T_MAX for x in C['c'] if x[1] == 'c2'),
        C2_cross=any(x[3] > 0 for x in C['c'] if x[1] == 'c2'),
        C2_fav=any(x[3] >= FAV for x in C['c'] if x[1] == 'c2'),
        D=all(x[1] <= T_MAX and x[2] <= T_MAX for x in C['d']),
        D_notL=any(x[2] > T_MAX for x in C['d']),
        D_notN=any(x[1] > T_MAX for x in C['d']))


# ------------------------------------------------------------ the records
def norm_sha(path):
    return hashlib.sha256(io.open(path, 'rb').read().replace(b'\r\n', b'\n')).hexdigest()


def sens_block(title):
    """the lines of one variant of data/dr4_ws_sens.txt, the record of the second look"""
    if norm_sha(SENS_TXT) != SENS_SHA:
        raise Failed('data/dr4_ws_sens.txt is not the record of the second look')
    txt = io.open(SENS_TXT, encoding='utf-8').read().replace('\r\n', '\n')
    if txt.count(f'\n{title}\n') != 1:
        raise Failed(f'"{title}" is not once in data/dr4_ws_sens.txt')
    return txt.split(f'\n{title}\n')[1].split('\n\n')[0]


def sens_values(title):
    """{reading: {name: printed text}} and {reading: {hypothesis: best node text}} of one variant of that record"""
    blk, val, bn, r = sens_block(title), {}, {}, None
    for ln in blk.split('\n'):
        m = re.fullmatch(r'  H0 (\d+) (A->B|B->A): (.*)', ln)
        if m:
            r = (int(m.group(1)), 0 if m.group(2) == 'A->B' else 1)
            val[r] = {k: v for k, v in re.findall(r'(T|S|G \([a-z0-9 ]+\)|ln Z Newton|law) ([-+]?[0-9.]+)', m.group(3))}
            bn[r] = {}
        m = re.fullmatch(r'    best (Newton|law): (.*)', ln)
        if m and r is not None:
            bn[r][m.group(1)] = m.group(2)
    if set(val) != set(READINGS) or any(set(x) != set(S.HYP) for x in bn.values()):
        raise Failed(f'the four readings of "{title}" were not found')
    return val, bn


def look1_totals():
    """the difference of log likelihood at the two joint best nodes, all four bins, of the first look's record"""
    if norm_sha(LOOK1_TXT) != LOOK1_SHA:
        raise Failed('data/dr4_wb5_look.txt is not the record of the first look')
    txt = io.open(LOOK1_TXT, encoding='utf-8').read()
    v = {(int(h), 0 if dr == 'A->B' else 1): x for h, dr, x in re.findall(
        rf'^check i-b H0 (\d+) (A->B|B->A) wide total: PASS: .*; all four bins {NUM}$', txt, re.M)}
    if set(v) != set(READINGS):
        raise Failed('the four totals of the first look were not found')
    return v


REG_TITLE = 'THE REGISTERED SETTING (no variant): share 0.20, the read\'s tables, full grid'


def record_nodes(X):
    """the joint best nodes of the registered setting as indices, read from the record of the second look (no data):
    {reading: {hypothesis: node}}; the strata outside the clean ones take the node of the last clean stratum"""
    _, bn = sens_values(REG_TITLE)

    def idx(vals, v):
        hit = [i for i, x in enumerate(vals) if abs(x - float(v)) < 1e-9]
        assert len(hit) == 1, (vals, v)
        return hit[0]
    res = {}
    for r in READINGS:
        res[r] = {}
        for hyp in S.HYP:
            t = bn[r][hyp].replace('*', '')
            m = re.fullmatch(rf'share close 0.2 wide 0.2; fc_c {NUM}; fc_w {NUM} \(minus fc_c {NUM}\); ff {NUM}; kw {NUM}; '
                             rf'ws {NUM}; Q1 fpm {NUM} sq {NUM}; Q2 fpm {NUM} sq {NUM}', t)
            if not m:
                raise Failed('a best node of the record of the second look could not be read')
            g = m.groups()
            node = {0: (idx(FULL['fpm'], g[6]), idx(FULL['sq'], g[7])), 1: (idx(FULL['fpm'], g[8]), idx(FULL['sq'], g[9]))}
            node.update({q: node[1] for q in F.ALLQ if q not in node})
            res[r][hyp] = dict(ic=idx(X.fc, g[0]), iw=idx(X.fc, g[1]), ff=idx(D.FF_VALUES, g[3]), kw=idx(FULL['kw'], g[4]),
                               ws=idx(FULL['ws'], g[5]), node=node)
    return res


# ------------------------------------------------------------ the gates
def say_head(X, title):
    say(title)
    say('plan: DR4-WB5-LOOK.md, dated addition of 2026-12-25; a description of data already read: no letter, no cell')
    say(f'started {R5.stamp()}')
    for nm in ('dr4_wr_stored.py', 'dr4_ws_sens.py', 'dr4_wb5_read.py', 'dr4_wb5_free.py', 'dr4_wb4_decide.py',
               'dr4_wb1_power_full.py'):
        say(f'program calcs/{nm} SHA-256 {R5.sha_file(os.path.join(HERE, nm))}')
    if X is not None and X.data_sha:
        say(f'data {R5.rel(R5.REAL_DATA)} SHA-256 {X.data_sha}')


def far_factor():
    """the factor on a far pair's speed at strength 0.8: the table of the law enters as 1 + strength (table - 1) (the
    builder, calcs/stage9i_finealpha.py), so the squared factor is 1 + 0.8 (f^2 - 1) with f of data/corr29_scale.txt"""
    txt = io.open(os.path.join(DATA, 'corr29_scale.txt'), encoding='utf-8').read()
    f = [float(x) for x in re.search(r'far factor on a pair\'s speed, registered\s+([0-9.]+)\s+([0-9.]+)', txt).groups()]
    ds = [float(x) for x in re.search(r'far factor on a pair\'s speed, de Sitter scale\s+([0-9.]+)\s+([0-9.]+)', txt).groups()]
    m = re.findall(r'^today\'s rate, H0 = (?:67.4|73.0) \(registered\).*\s([0-9.]+)$', txt, re.M)
    f4 = [float(x) for x in m] if len(m) == 2 else f
    return [np.sqrt(1.0 + 0.8*(x*x - 1.0)) for x in f4], f, ds


def gates(X, real_arrays):
    """every gate of the plan. real_arrays(h) -> ({half: (tab, singles)}) loads the tables of one H0. -> the arrays of the
    four readings and of the six populations averaged, per H0. Raises Failed at the first gate that fails."""
    say('')
    say('GATE h: the files of the twelve tables')
    verify_tables()
    say('GATE h: PASS')
    rec = S.record_values(X.rec_txt)
    reg_val, reg_bn = sens_values(REG_TITLE)
    v1_val, _ = sens_values('V1 share 0.20 in every bin, shared grid')
    v4 = {w: (sens_values(f'V4 noise factor of the wide pairs free, {w}; share 0.20, the read\'s tables, full grid')[0], of)
          for w, of in (('up to 3 nodes', S.upto(3)), ('up to 5 nodes', S.upto(5)), ('all nodes', S.all_offsets(len(S.FPM14))))}
    v6 = {gone: sens_values(f'V6 noise factor {" and ".join(f"{x:g}" for x in gone)} removed; share 0.20, the read\'s '
                            'tables')[0] for gone in ((0.9,), (0.9, 1.2))}
    tot1 = look1_totals()
    A, SIX, ok = {}, {}, dict(i=True, r=True, s=True, n=True, f=True)
    worst_i, lines = 0.0, dict(r=[], s=[], n=[], f=[])
    for h in HS:
        U = real_arrays(h)
        for d in (0, 1):
            r = (h, d)
            tab, singles = U[D.DIRS[d][3]]
            A[r] = arrays_of(X.Hq, tab, singles)
            L = A[r]['L']
            with two_roots():
                Lf = S.load_L(X, TAGSET, SHARE, S.G_READ, h, d)         # the path of the second look
            same = all(np.array_equal(L[q], Lf[q]) for q in F.ALLQ)
            worst_i = max([worst_i] + [float(np.max(np.abs(L[q] - Lf[q]))) for q in F.ALLQ])
            ok['i'] = ok['i'] and same
            del Lf
            v = tsg(L, X)
            guard(L, X, v)
            got = tuple(f'{float(v[k][0]):+.4f}' for k in 'TSG')
            ok['r'] = ok['r'] and got == rec[r]
            lines['r'].append(f'  {rname(*r)}: T {got[0]} S {got[1]} G {got[2]}; record T {rec[r][0]} S {rec[r][1]} G {rec[r][2]}: '
                              f'{"equal" if got == rec[r] else "DIFFERENT"}')
            # the record of the second look: registered setting, V1 at 0.20 on the shared grid, V4, V6
            n_eq, n_all = 0, 0

            def cmp(have, want):
                nonlocal n_eq, n_all
                n_all += 1
                n_eq += int(have == want)
            for k, x in (('T', v['T'][0]), ('S', v['S'][0]), ('G (two nodes)', v['G'][0])):
                cmp(f'{float(x):+.4f}', reg_val[r][k])
            cmp(f'{float(v["z"][0, 0]):.4f}', reg_val[r]['ln Z Newton'])
            cmp(f'{float(v["z"][0, 1]):.4f}', reg_val[r]['law'])
            Lc = S.cut(L, S.G_READ, S.G_SHARED)
            Lt = take(take(take(L, FULL, 'fpm', S.G_SHARED['fpm'])[0], FULL, 'kw', S.G_SHARED['kw'])[0], FULL, 'ws',
                      S.G_SHARED['ws'])[0]
            ok['s'] = ok['s'] and all(np.array_equal(Lc[q], Lt[q]) for q in F.ALLQ)
            vc = tsg(Lt, X)
            guard(Lt, X, vc)
            for k, x in (('T', vc['T'][0]), ('S', vc['S'][0]), ('G (two nodes)', vc['G'][0])):
                cmp(f'{float(x):+.4f}', v1_val[r][k])
            for w, (val, of) in v4.items():
                zf = lnz(L, X, offsets=of)
                cmp(f'{float(zf[0, 1] - zf[0, 0]):+.4f}', val[r][f'G ({w})'])
                cmp(f'{float(zf[0, 0]):.4f}', val[r]['ln Z Newton'])
                cmp(f'{float(zf[0, 1]):.4f}', val[r]['law'])
            for gone, val in v6.items():
                Lg = take(L, FULL, 'fpm', tuple(x for x in FULL['fpm'] if x not in gone))[0]
                vg = tsg(Lg, X)
                guard(Lg, X, vg)
                for k, x in (('T', vg['T'][0]), ('S', vg['S'][0]), ('G (two nodes)', vg['G'][0])):
                    cmp(f'{float(x):+.4f}', val[r][k])
                cmp(f'{float(vg["z"][0, 0]):.4f}', val[r]['ln Z Newton'])
                cmp(f'{float(vg["z"][0, 1]):.4f}', val[r]['law'])
            ok['s'] = ok['s'] and n_eq == n_all
            lines['s'].append(f'  {rname(*r)}: {n_eq} of {n_all} printed values equal (registered setting; share 0.20 on the '
                              'shared grid; wide noise free by 3, 5 and all nodes; lowest noise nodes removed)')
            # the best nodes as text, and the first look's total at the two best nodes
            dv = split_values(L, X, v)   # only its best nodes and the total at them are used here; nothing else is shown
            for ai, hyp in enumerate(S.HYP):
                mine = 'share close 0.2 wide 0.2; ' + node_text(dv['nd'][ai], X, FULL)
                same = mine == reg_bn[r][hyp]
                ok['n'] = ok['n'] and same
                lines['n'].append(f'  {rname(*r)} best {hyp}: {"equal" if same else "DIFFERENT"}')
            got = f'{dv["P0"]:+.4f}'
            ok['f'] = ok['f'] and got == tot1[r]
            lines['f'].append(f'  {rname(*r)}: {got}; record {tot1[r]}: {"equal" if got == tot1[r] else "DIFFERENT"}')
        SIX[h] = per_bin_all(X.Hq, six_of([U['A'][0], U['B'][0]]), 2)['L']
        del U
    say('')
    say('GATE i: the arrays of this program against those of the path of calcs/dr4_ws_sens.py (frozen loader, average, per_bin), '
        'bit for bit')
    say(f'  four readings, four strata: {"equal in every entry" if ok["i"] else "DIFFERENT"}; largest difference {worst_i:.1e}')
    say(f'GATE i: {"PASS" if ok["i"] else "FAIL"}')
    say('')
    say('GATE r: T, S and G of the registered read (data/dr4_wb5_read.txt) to the four printed decimals')
    for ln in lines['r']:
        say(ln)
    say(f'GATE r: {"PASS" if ok["r"] else "FAIL"}')
    say('')
    say('GATE s: every value that the record of the second look (data/dr4_ws_sens.txt) prints for these tables at a share of '
        '0.20, to its four decimals;')
    say('  the nodes picked by this program equal those picked by cut of calcs/dr4_ws_sens.py')
    for ln in lines['s']:
        say(ln)
    say(f'GATE s: {"PASS" if ok["s"] else "FAIL"}')
    say('')
    say('GATE n: the joint best node of each hypothesis, as text with its end marks, against the same record')
    for ln in lines['n']:
        say(ln)
    say(f'GATE n: {"PASS" if ok["n"] else "FAIL"}')
    say('')
    say('GATE f: the difference of log likelihood between the two joint best nodes, all four bins, against the record of the '
        'first look (data/dr4_wb5_look.txt), four decimals')
    for ln in lines['f']:
        say(ln)
    say(f'GATE f: {"PASS" if ok["f"] else "FAIL"}')
    say('')
    say(f'own sums against stats of calcs/dr4_ws_sens.py on the same arrays: {GUARD["n"]} comparisons, largest difference '
        f'{GUARD["worst"]:.2e} (line {GUARD_TOL:g}); amplitudes 0 and 1 read with and without the third: largest difference '
        f'{GUARD["amp"]:.2e} (line {AMP_TOL:g}); sums of d against ln Z and the frozen best node: {GUARD["split"]:.2e} (line '
        f'{SPLIT_TOL:g})')
    ff, f, ds = far_factor()
    say(f'arithmetic, no data: factor on a far pair\'s speed at strength 0.8, sqrt(1 + 0.8 (f^2 - 1)): {ff[0]:.4f} and '
        f'{ff[1]:.4f} at H0 67.4 and 73.0 (strength 1: {f[0]:.3f} and {f[1]:.3f}; the 2019 paper\'s own scale: {ds[0]:.3f} and '
        f'{ds[1]:.3f}, data/corr29_scale.txt)')
    if not all(ok.values()):
        raise Failed('gates ' + ', '.join(k for k, o in ok.items() if not o))
    return A, SIX


def loader(X):
    def real_arrays(h):
        return {half: load_unit(X, h, half) for half in ('A', 'B')}
    return real_arrays


# ------------------------------------------------------------ a to d, printed (the body of the look)
def show(X, L, grid, v, g=True, shares=True, b=0):
    """the lines of one fit: numbers, every fitted parameter of both best nodes with end marks, the shares on the spread
    -> (lines, the hypotheses and strata whose spread rests on 0.3 at the best node)"""
    s = f'T {float(v["T"][b]):+.4f}; S {float(v["S"][b]):+.4f}'
    if g and 'G' in v:
        s += f'; G (two nodes) {float(v["G"][b]):+.4f}'
    s += f'; ln Z Newton {float(v["z"][b, 0]):.4f}, law {float(v["z"][b, 1]):.4f}'
    out, tops = [s], []
    for ai in (0, 1):
        nd = best(L, X, ai, b)
        out.append(f'      best {S.HYP[ai]}: {node_text(nd, X, grid)}')
        tops += [f'{S.HYP[ai]} Q{q + 1}' for q in sq_top(nd, grid)]
    if shares:
        t = sq_shares(L, X, grid, b)
        if t:
            out.append(f'      share of the summed likelihood on the spread 0, 0.1, 0.2, 0.3: {t}')
    return out, tops


def body(X, A, SIX):
    """sections a to d and the sentences fixed in the plan, from the arrays of the four readings"""
    say('')
    say('HOW TO READ THE LINES. Newton = amplitude 0, law = amplitude 1 (0.8 in b); T = ln Z law - ln Z Newton, so negative '
        'favours Newton.')
    say('Order of the four readings: H0 67.4 A->B (tables of half B: populations ' + ', '.join(str(p) for p in F.HALF_B6)
        + '), B->A (half A: ' + ', '.join(str(p) for p in F.HALF_A6) + '); H0 73.0 A->B, B->A.')
    say('Thresholds of the registered rule, used as a description and not as a letter: T <= -10, S < 0, G <= -5.')
    say('Best nodes (largest likelihood over all four bins, clean strata, flat): fc_c, fc_w companion fraction of close and '
        'wide pairs; ff far-field share;')
    say('kw companion motion factor; ws second width (km/s); per stratum fpm noise factor and sq spread (the standard deviation '
        'of the natural logarithm of a factor')
    say('on the pair\'s whole scaled speed). * = an end of the range of the grid of the read (ff has two nodes only; 0 is a '
        'natural lower end of fc, ws and sq);')
    say('(held) = fixed in that fit. ln Z is an unnormalised sum over the grid nodes; a fit with a parameter held sums over '
        'fewer nodes, so its ln Z minus that')
    say('of the registered setting is the logarithm of the share of the registered sum that lies on the held nodes.')
    say(f'Grid of the read: fpm {" ".join(f"{x:g}" for x in FULL["fpm"])}; kw {" ".join(f"{x:g}" for x in FULL["kw"])}; '
        f'sq {" ".join(f"{x:g}" for x in FULL["sq"])}; ws {" ".join(f"{x:g}" for x in FULL["ws"])}')
    Vs = {r: values(X, A[r]) for r in READINGS}
    reg = {r: Vs[r]['reg'] for r in READINGS}
    c_tops = {}

    def block(title, pick, g=True):
        """one fit in the four readings -> {reading: the strata whose spread rests on 0.3 at a best node}"""
        say('')
        say(title)
        tops = {}
        for r in READINGS:
            L, grid, v = pick(r)
            guard(L, X, v)
            out, tops[r] = show(X, L, grid, v, g=g)
            say(f'  {rname(*r)}: {out[0]}')
            for ln in out[1:]:
                say(ln)
        return tops

    block('THE REGISTERED SETTING (no variant)', lambda r: (A[r]['L'], FULL, reg[r]))

    # ---- a
    say('')
    say('a. EACH OF THE SIX POPULATIONS ALONE (the registered setting otherwise)')
    for h in HS:
        Ts = {}
        for d in (1, 0):                 # half A first: populations in the order of their halves
            r = (h, d)
            for p, Lp in A[r]['single'].items():
                v = Vs[r]['a'][p]
                guard(Lp, X, v)
                out, _ = show(X, Lp, FULL, v, shares=False)
                Ts[p] = float(v['T'][0])
                say(f'  H0 {h} population {p} (half {D.DIRS[d][3]}): {out[0]}')
                for ln in out[1:]:
                    say(ln)
        x = np.array(list(Ts.values()))
        v6 = tsg(SIX[h], X)
        guard(SIX[h], X, v6)
        say(f'  H0 {h}, the six T: smallest {x.min():+.4f}, largest {x.max():+.4f}, mean {x.mean():+.4f}, standard deviation '
            f'{x.std(ddof=1):.4f}; the registered readings (three averaged): half B {float(reg[(h, 0)]["T"][0]):+.4f}, half A '
            f'{float(reg[(h, 1)]["T"][0]):+.4f}; all six averaged: T {float(v6["T"][0]):+.4f}, S {float(v6["S"][0]):+.4f}, '
            f'G {float(v6["G"][0]):+.4f}')

    # ---- b
    block('b. THE LAW AT STRENGTH 0.8 IN THE PLACE OF STRENGTH 1 (everything else as registered)',
          lambda r: (A[r]['L08'], FULL, Vs[r]['b']))

    # ---- c
    for kind, words in (('c1', 'the second width free'), ('c2', 'the second width held at zero')):
        for v in HELD:
            t = c_tops[(kind, v)] = block(
                f'{kind}. THE NOISE FACTOR HELD AT {v:g} ({Vs[READINGS[0]]["how"][v]}), the spread free, {words}',
                lambda r, kind=kind, v=v: Vs[r]['arr'][(kind, v)] + (Vs[r][kind][v],), g=False)
            for r in READINGS:
                z, z0 = Vs[r][kind][v]['z'][0], reg[r]['z'][0]
                say(f'    {rname(*r)}: ln Z minus that of the registered setting: Newton {float(z[0] - z0[0]):+.2f}, law '
                    f'{float(z[1] - z0[1]):+.2f}' + ('; the spread rests on 0.3 at a best node: ' + ', '.join(t[r]) if t[r] else ''))
    say('')
    say('c. THE ERROR OF THE STRAIGHT LINE BETWEEN NODES, on stored nodes: T from the line minus T at the stored node (second '
        'width free; held at zero)')
    e_line = 0.0
    for mid, (lo, hi) in ((1.2, (0.9, 1.5)), (1.5, (1.2, 1.8))):
        xs = [(float(Vs[r]['line'][mid][0][0]), float(Vs[r]['line'][mid][1][0])) for r in READINGS]
        e_line = max([e_line] + [abs(y) for x in xs for y in x])
        say(f'  node {mid:g} from {lo:g} and {hi:g}: ' + '; '.join(f'{rname(*r)} {x[0]:+.4f}; {x[1]:+.4f}' for r, x in zip(READINGS, xs)))
    say(f'  largest size {e_line:.4f}. The values at 1.0 and 1.1 lie one third and two thirds of the way between nodes 0.3 '
        'apart; these lines are the middle between nodes 0.6 apart.')
    block('c3. THE SECOND WIDTH HELD AT ZERO, the noise factor and the spread free (the stored tables\' nearest setting to a '
          'spread that replaces the constant width)', lambda r: Vs[r]['arr']['c3'] + (Vs[r]['c3'],))
    for r in READINGS:
        z, z0 = Vs[r]['c3']['z'][0], reg[r]['z'][0]
        say(f'    {rname(*r)}: ln Z minus that of the registered setting: Newton {float(z[0] - z0[0]):+.2f}, law '
            f'{float(z[1] - z0[1]):+.2f}')
    say('')
    say('c, beside (no sentence is fixed): T with the noise factor held at each stored node in turn, the spread and the second '
        'width free')
    for r in READINGS:
        say(f'  {rname(*r)}: ' + '; '.join(f'{v:g}: {float(Vs[r]["curve"][v]["T"][0]):+.2f}' for v in FULL['fpm']))
    say('c, beside (no sentence is fixed): T, S, G with the spread held at each of its nodes in turn, everything else free; and '
        'ln Z minus that of the registered setting')
    for r in READINGS:
        for v in FULL['sq']:
            x = Vs[r]['sqheld'][v]
            guard(Vs[r]['arr'][('sq', v)][0], X, x)
            say(f'  {rname(*r)} spread {v:g}: T {float(x["T"][0]):+.4f}; S {float(x["S"][0]):+.4f}; G {float(x["G"][0]):+.4f}; '
                f'Newton {float(x["z"][0, 0] - reg[r]["z"][0, 0]):+.2f}, law {float(x["z"][0, 1] - reg[r]["z"][0, 1]):+.2f}')

    # ---- d
    say('')
    say('d. THE SCATTER PARAMETERS HELD FOR BOTH HYPOTHESES (second width; noise factor and spread of each clean stratum). The '
        'other parameters stay free.')
    say('  E = ln of the likelihood summed over the other parameters, law minus Newton (the kind of number T is); P = the same '
        'with the largest value in the place of the sum.')
    for r in READINGS:
        dv = Vs[r]['d'][0]
        say(f'  {rname(*r)}: registered T {float(reg[r]["T"][0]):+.4f}')
        say(f'    Newton\'s best scatter values: {sigma_text(dv["sig"][0])}; the law\'s: {sigma_text(dv["sig"][1])}')
        say(f'    both at Newton\'s values: E {dv["E1"]:+.4f}, P {dv["P1"]:+.4f}; both at the law\'s values: E {dv["E2"]:+.4f}, '
            f'P {dv["P2"]:+.4f}; each at its own: E {dv["E0"]:+.4f}, P {dv["P0"]:+.4f}')
        say(f'    what each hypothesis gains from its own scatter values over the other\'s (E): the law {dv["gainL"]:+.4f}, Newton '
            f'{dv["gainN"]:+.4f}; the best scatter values are also those of the largest sum: Newton '
            f'{"yes" if dv["same"][0] else "no"}, law {"yes" if dv["same"][1] else "no"}')

    # ---- the sentences
    C = collect(Vs)
    St = sentences(C)
    say('')
    say('THE SENTENCES FIXED IN THE PLAN')
    if St['A']:
        say(f'  a: {A_YES}')
    else:
        say(f'  a: {A_NO}: ' + '; '.join(f'H0 {x[0][0]} population {x[1]} T {x[2]:+.4f}, S {x[3]:+.4f}, G {x[4]:+.4f}'
                                         for x in C['a'] if not met(*x[2:5])))
    if St['A_strong']:
        say(f'  a: {A_STRONG}: ' + '; '.join(f'H0 {x[0][0]} population {x[1]} {abs(x[2])/abs(x[5]):.3f} of the size of its '
                                             'registered reading' for x in C['a'] if abs(x[2]) < 0.5*abs(x[5])))
    say(f'  a: {A_LIMIT}')
    if St['B']:
        say(f'  b: {B_YES}')
    else:
        say(f'  b: {B_NO}: ' + '; '.join(f'{rname(*r)} T {x[0]:+.4f}, S {x[1]:+.4f}, G {x[2]:+.4f}'
                                         for r, x in zip(READINGS, C['b']) if not met(*x)))
    say(f'  b: {B_LIMIT}')
    for kind in ('c1', 'c2'):
        k = kind.upper()
        say(f'  {kind}: the smaller of the two hypotheses\' losses of log evidence against the registered setting, largest over '
            f'the readings and the nodes 0.9 and 1.2: {loss_of(C, kind):.2f} (line {LOSS_MAX:g})')
        if not St[f'{k}_can']:
            say(f'  {kind}: {C_CANNOT.format(w=C_SET[kind])}. T under it: '
                + '; '.join(f'{rname(*x[0])} at {x[2]:g}: {x[3]:+.4f}' for x in C['c'] if x[1] == kind))
        elif St[k]:
            say(f'  {kind}: {C_YES.format(w=C_SET[kind])}')
        else:
            say(f'  {kind}: {C_NO.format(w=C_SET[kind])}: ' + '; '.join(f'{rname(*x[0])} noise factor {x[2]:g}: T {x[3]:+.4f}'
                                                                      for x in C['c'] if x[1] == kind and x[3] > T_MAX))
            if St[f'{k}_fav']:
                say(f'  {kind}: {C_FAV}')
            elif St[f'{k}_cross']:
                say(f'  {kind}: {C_CROSS}')
            say(f'  {kind}: {C_NO_MEANS}')
    n_top = sum(1 for kind in ('c1', 'c2') for v in HELD_NODES for r in READINGS if c_tops[(kind, v)][r])
    say(f'  c: the spread rests on 0.3 at a best node in {n_top} of the 16 fits that carry the two sentences'
        + (f'. {C_END}' if n_top else ''))
    say(f'  c: at 1.0 and 1.1 (between nodes; error of the line up to {e_line:.4f} where it could be measured): T '
        + '; '.join(f'{rname(*r)} ' + ', '.join(f'{float(Vs[r][k][v]["T"][0]):+.2f}' for k in ('c1', 'c2') for v in (1.0, 1.1))
                    for r in READINGS) + ' (second width free at 1.0, 1.1; held at zero at 1.0, 1.1)')
    if St['D']:
        say(f'  d: {D_YES}')
    else:
        if St['D_notL']:
            say(f'  d: {D_NO_L}: ' + '; '.join(f'{rname(*x[0])} {x[2]:+.4f}' for x in C['d'] if x[2] > T_MAX))
        if St['D_notN']:
            say(f'  d: {D_NO_N}: ' + '; '.join(f'{rname(*x[0])} {x[1]:+.4f}' for x in C['d'] if x[1] > T_MAX))
    say('  None of these is a letter. The record of WB5, its letter and its cell stand as registered.')
    return Vs, St


def end_line():
    pk = S.peak_gb()
    say(f'tables loaded: {len(LOADED)} ({sum(LOADED.values())} files)')
    say(f'elapsed {time.time() - T_START:.0f} s' + (f'; peak memory {pk:.1f} GB' if pk else '') + f'; finished {R5.stamp()}')


# ------------------------------------------------------------ mode check
def check():
    ok = False
    try:
        X = setup_real()
        say_head(X, 'CHECK of the program of the look at the stored tables of the read: the gates of the plan; nothing new '
                 'about the sky is computed or printed')
        gates(X, loader(X))
        ok = True
    except (Failed, SystemExit, RuntimeError, AssertionError, OSError) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {e}'.encode('ascii', 'replace').decode())
    end_line()
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_new(OUT_CHECK, ('\n'.join(LINES) + '\n').encode('ascii'))
    sys.exit(0 if ok else 1)


# ------------------------------------------------------------ mode look
def start_once():
    """the marker of the look and its open record; refuses if either exists. Nothing of the sky is read here."""
    if os.path.exists(MARKER) or os.path.exists(OUT_LOOK):
        sys.exit('dr4_wr_stored: the marker or the record of the look exists; the look is made once and is not restarted')
    write_new(MARKER, (f'the look of calcs/dr4_wr_stored.py was started {R5.stamp()}; program SHA-256 '
                       f'{R5.sha_file(os.path.abspath(__file__))}\n').encode('ascii'))
    REC['fo'] = open(OUT_LOOK, 'xb')     # written as it goes; never overwritten


def look():
    start_once()
    ok = False
    try:
        X = setup_real()                 # the data file is opened here, after the marker
        say_head(X, 'WHAT THE STORED TABLES OF THE READ ALREADY SAY: the statistic of WB5 under four more settings')
        say('no table is built; made-up skies were read with the same code beforehand (data/dr4_wr_stored_mock.txt); "beyond '
            'the thresholds" describes numbers and is not the outcome of a test')
        A, SIX = gates(X, loader(X))
        body(X, A, SIX)
        say('')
        say(f'own sums against stats of calcs/dr4_ws_sens.py: {GUARD["n"]} comparisons, largest difference {GUARD["worst"]:.2e}; '
            f'sums of d: {GUARD["split"]:.2e}')
        ok = True
    except (Failed, SystemExit, RuntimeError, AssertionError, OSError) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {e}'.encode('ascii', 'replace').decode())
        say('nothing below this line was computed; the look is not restarted without a dated note')
    end_line()
    say(f'RESULT: {"COMPLETE" if ok else "STOPPED"}')
    REC['fo'].close()
    REC['fo'] = None
    print(f'written data/dr4_wr_stored_look.txt SHA-256 {R5.sha_file(OUT_LOOK)}')
    sys.exit(0 if ok else 1)


# ------------------------------------------------------------ mode mock
KINDS = (('R', 'N', 0.0, 'Newton', 'drawn as the stress skies of the registration: Newton, a draw of the close pairs\' posterior'),
         ('R', 'CT1', 1.0, 'law', 'drawn as the stress skies of the registration: the law at strength 1'),
         ('R', 'CT08', 0.8, 'law', 'drawn as the stress skies of the registration: the law at strength 0.8'),
         ('B', 'N', 0.0, 'Newton', 'drawn at Newton\'s joint best node of the registered setting (record of the second look)'),
         ('B', 'L', 1.0, 'law', 'drawn at the law\'s joint best node of the registered setting, strength 1'),
         ('B', 'L08', 0.8, 'law', 'drawn at the law\'s joint best node of the registered setting, strength 0.8'))


def draw(X, store, B1, nodes, fam, which, a_true, hyp, wi, k):
    """one made-up sky of the registered size: counts (4, 4, 20, 6), its direction d and drawing H0. Family R: the frozen
    draw_sky of calcs/dr4_wb5_read.py (no real count enters: `close` is not given). Family B: the frozen draw_rows at
    the best node of the record, from the half the direction draws from, as draw_sky does."""
    seed = WR_SEED + 1000*wi + k
    if fam == 'R':
        c, info = R5.draw_sky(X.cfg, B1, which, k, seed)
        return c, info['d'], info['h']
    d = k % 2
    g = D.DIRS[d][2]
    h = X.cfg['hs'][(k//2) % len(X.cfg['hs'])]
    nd = nodes[(h, d)][hyp]
    tr = dict(nd, a=X.cfg['amps'].index(a_true))
    H, ok = D.draw_rows(store[(h, g)][0], tr, X.cq, np.random.default_rng(seed), 1)
    if not ok:
        raise Failed('a missing bin in a drawn row')
    return D.counts_of_H(H, 0), d, h


def mock(n):
    ok = False
    try:
        X = setup_model()
        say_head(X, 'MADE-UP SKIES read with the code of the look at the stored tables of the read: how often each sentence of '
                 'the plan would be written')
        say('no data file of the sky is opened in this mode; the made-up skies have the registered numbers of pairs per stratum '
            'and range of separation')
        say('')
        say('the files of the twelve tables')
        verify_tables()
        store = {(h, half): load_unit(X, h, half) for h in HS for half in ('A', 'B')}
        for h in HS:                     # the frozen drawing function finds these tables in its module's cache
            key = (X.cfg['list'], X.cfg.get('set', ''), X.cfg['root'], h, 'n', tuple(X.cfg['fpmgrid']),
                   tuple(X.cfg['wsgrid']), tuple(X.cfg['weights']), tuple(X.cfg['amps']))
            D.TABLE_CACHE[key] = ({hn: {SHARE: store[(h, hn)][0]} for hn in ('A', 'B')}, X.cq)
            halves, cq = D.unit_tables(X.cfg, h, 'n')
            assert halves['A'][SHARE] is store[(h, 'A')][0] and halves['B'][SHARE] is store[(h, 'B')][0] and cq is X.cq
        say('  pairs per stratum and range of separation, as stored in the tables: '
            + '; '.join(f'Q{q + 1} ' + ' '.join(str(int(x)) for x in X.cq[q]) for q in F.ALLQ))
        B1, b1sha = D.load_input(R5.B1_PATH, ('b1',), want_cls='real')
        if B1['box'] != X.m3['box'] or b1sha != X.m3['inputs']['b1']:
            raise Failed('the close-pair result is not the one the reference ensemble used')
        nodes = record_nodes(X)
        say(f'  made-up skies per kind: {n}; seeds {WR_SEED} + 1000 x kind + sky; each sky is drawn from one half of the '
            'populations and read with the other, in the two H0 readings of its direction')
        res, raw, cols = {}, {}, None
        first = True
        for wi, (fam, which, a_true, hyp, words) in enumerate(KINDS):
            t1 = time.time()
            sk = [draw(X, store, B1, nodes, fam, which, a_true, hyp, wi, k) for k in range(n)]
            per = [dict() for _ in range(n)]
            for d in (0, 1):
                idx = [k for k in range(n) if sk[k][1] == d]
                for i0 in range(0, len(idx), 20):
                    sub = idx[i0:i0 + 20]
                    Hq = R5.Hq_of_counts([sk[k][0] for k in sub])
                    for h in HS:
                        tab, singles = store[(h, D.DIRS[d][3])]
                        A = arrays_of(Hq, tab, singles)
                        V = values(X, A)
                        if first:        # the sums of this program against the frozen ones, on the first sky
                            guard(A['L'], X, V['reg'])
                            guard(A['L08'], X, V['b'])
                            guard(V['arr'][('c1', 0.9)][0], X, V['c1'][0.9])
                            guard(V['arr'][('c2', 1.0)][0], X, V['c2'][1.0])
                            guard(V['arr']['c3'][0], X, V['c3'])
                            first = False
                        for j, k in enumerate(sub):
                            per[k][(h, d)] = (V, j)
                        # keep only what the counts need: numbers, not arrays
                        V.pop('arr')
            st, rows = [], []
            for k in range(n):
                C = dict(a=[], b=[], c=[], d=[], reg=[])
                for r, (V, j) in per[k].items():
                    Cj = collect({r: V}, j)
                    for key in C:
                        C[key] += Cj[key]
                s = sentences(C)
                s['loss1'], s['loss2'] = loss_of(C, 'c1'), loss_of(C, 'c2')
                s['sqtop'] = any(bool(V['sqtop'][j]) for V, j in per[k].values())
                st.append(s)
                for r, (V, j) in per[k].items():
                    row = row_of(V, j, wi, k, r)
                    cols = cols or list(row)
                    assert list(row) == cols
                    rows.append(list(row.values()))
            res[(fam, which)] = st
            raw[(fam, which)] = np.array(rows)
            say(f'  {fam}-{which}: {n} skies read in {time.time() - t1:.0f} s')
        report(n, res, raw, cols)
        buf = io.BytesIO()
        np.savez_compressed(buf, columns=np.array(cols), kinds=np.array([f'{f}-{w}' for f, w, _, _, _ in KINDS]),
                            values=np.concatenate([raw[(f, w)] for f, w, _, _, _ in KINDS]))
        write_new(OUT_MOCK_NPZ, buf.getvalue())
        say('')
        say(f'own sums against stats of calcs/dr4_ws_sens.py: {GUARD["n"]} comparisons, largest difference {GUARD["worst"]:.2e}; '
            f'amplitudes: {GUARD["amp"]:.2e}; sums of d: {GUARD["split"]:.2e}')
        rehearse(X, store, B1, nodes)
        ok = True
    except (Failed, SystemExit, RuntimeError, AssertionError, OSError) as e:
        say(f'STOPPED: FAIL: {type(e).__name__}: {e}'.encode('ascii', 'replace').decode())
    end_line()
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_new(OUT_MOCK, ('\n'.join(LINES) + '\n').encode('ascii'))
    sys.exit(0 if ok else 1)


def row_of(V, j, wi, k, r):
    """the numbers of sky j of one reading, by name"""
    row = dict(kind=wi, sky=k, H0=r[0], direction=r[1], T=float(V['reg']['T'][j]), S=float(V['reg']['S'][j]),
               G=float(V['reg']['G'][j]), T08=float(V['b']['T'][j]), S08=float(V['b']['S'][j]), G08=float(V['b']['G'][j]))
    for i, v in enumerate(V['a'].values()):
        row[f'Ta{i + 1}'] = float(v['T'][j])
    for kind in ('c1', 'c2'):
        for v in HELD:
            row[f'{kind}_{v:g}'] = float(V[kind][v]['T'][j])
        for v in HELD_NODES:             # ln Z under the held setting minus ln Z of the registered setting
            row[f'{kind}_{v:g}_dzN'] = float(V[kind][v]['z'][j, 0] - V['reg']['z'][j, 0])
            row[f'{kind}_{v:g}_dzL'] = float(V[kind][v]['z'][j, 1] - V['reg']['z'][j, 1])
    row['c3'] = float(V['c3']['T'][j])
    for v in FULL['fpm']:
        row[f'held_{v:g}'] = float(V['curve'][v]['T'][j])
    for v in FULL['sq']:
        row[f'sq_{v:g}'] = float(V['sqheld'][v]['T'][j])
    for x in ('E1', 'E2', 'E0', 'P1', 'P2', 'P0', 'gainL', 'gainN'):
        row[x] = V['d'][j][x]
    for m in (1.2, 1.5):
        row[f'line_{m:g}'], row[f'line_{m:g}_ws0'] = float(V['line'][m][0][j]), float(V['line'][m][1][j])
    return row


def q3(x):
    x = np.asarray(x, float)
    return f'{np.percentile(x, 5):+.1f} / {np.median(x):+.1f} / {np.percentile(x, 95):+.1f}'


def report(n, res, raw, cols):
    names = (('A', 'a "each population alone keeps"'), ('A_strong', 'a "depends strongly on the draw"'),
             ('B', 'b "at 0.8 stay beyond"'), ('sqtop', 'c the spread on 0.3 at a best node'),
             ('D', 'd "stays beyond -10 at both"'), ('D_notL', 'd "not at the law\'s values"'),
             ('D_notN', 'd "not at Newton\'s values"'))
    ckinds = (('C1', 'c1 (second width free)'), ('C2', 'c2 (second width zero)'))

    def cnt(xs, f):
        return sum(1 for s in xs if f(s))
    say('')
    say('HOW OFTEN EACH SENTENCE WOULD BE WRITTEN. A made-up sky has two readings (the look has four); "all readings" means '
        'its two.')
    say('Of all skies of a kind, and in brackets of those whose registered numbers lie beyond the thresholds in both readings.')
    say(f'For c, "read" = the smaller of the two hypotheses\' losses of log evidence under the held setting is at most '
        f'{LOSS_MAX:g} in every reading and at both nodes (the line of the plan); otherwise the sentence is "nothing is read".')
    for fam, which, a_true, hyp, words in KINDS:
        st = res[(fam, which)]
        m = [s for s in st if s['reg']]
        say(f'  {fam}-{which} ({words}): {n} skies, {len(m)} with the registered numbers beyond the thresholds')
        for key, nm in names:
            say(f'    {nm}: {cnt(st, lambda s: s[key])} of {n} ({cnt(m, lambda s: s[key])} of {len(m)})')
        for K, nm in ckinds:
            ls = np.array([s['loss' + K[1]] for s in st])
            can = [s for s in st if s[K + '_can']]
            no = [s for s in st if not s[K + '_can']]
            say(f'    {nm}: read {len(can)} of {n} ({cnt(m, lambda s: s[K + "_can"])} of {len(m)}); of those read: "T stays '
                f'beyond -10" {cnt(can, lambda s: s[K])}, "does not stay" {cnt(can, lambda s: not s[K])} (of which "above zero" '
                f'{cnt(can, lambda s: s[K + "_cross"])}, "+10 or more" {cnt(can, lambda s: s[K + "_fav"])}); of the '
                f'{len(no)} not read: T beyond -10 in all fits {cnt(no, lambda s: s[K])}, above zero in some '
                f'{cnt(no, lambda s: s[K + "_cross"])}, +10 or more in some {cnt(no, lambda s: s[K + "_fav"])}; the smaller loss: '
                f'smallest {ls.min():.1f}, median {np.median(ls):.1f}, largest {ls.max():.1f}')
    say('')
    say('THE SENTENCES THAT WOULD BE FALSE, counted: a sentence that the result does not hold, on a Newtonian sky; a sentence '
        'that it holds, on a sky where the law holds')
    for fam, which, a_true, hyp, words in KINDS:
        st = res[(fam, which)]
        m = [s for s in st if s['reg']]
        if a_true == 0.0:
            parts = [('a "not every population"', lambda s: not s['A']), ('b "do not all stay"', lambda s: not s['B']),
                     ('c1 read and "does not stay beyond -10"', lambda s: s['C1_can'] and not s['C1']),
                     ('c2 read and "does not stay beyond -10"', lambda s: s['C2_can'] and not s['C2']),
                     ('d "not at the law\'s values"', lambda s: s['D_notL']), ('d "not at Newton\'s values"', lambda s: s['D_notN'])]
            say(f'  {fam}-{which}, Newtonian: ' + '; '.join(f'{nm} {cnt(st, f)} of {n} ({cnt(m, f)} of {len(m)})' for nm, f in parts))
        else:
            parts = [('a "each population alone keeps"', lambda s: s['A']), ('b "at 0.8 stay beyond"', lambda s: s['B']),
                     ('c1 read and "T stays beyond -10"', lambda s: s['C1_can'] and s['C1']),
                     ('c2 read and "T stays beyond -10"', lambda s: s['C2_can'] and s['C2']),
                     ('d "stays beyond -10 at both"', lambda s: s['D'])]
            say(f'  {fam}-{which}, the law at {a_true:g}: ' + '; '.join(f'{nm} {cnt(st, f)} of {n}' for nm, f in parts))
    say('')
    say('THE NUMBERS BEHIND THE COUNTS: 5th percentile / median / 95th percentile over the readings of each kind')
    ci = {c: i for i, c in enumerate(cols)}
    for fam, which, a_true, hyp, words in KINDS:
        x = raw[(fam, which)]

        def c(*nm):
            return x[:, [ci[k] for k in nm]]
        one = c('Ta1', 'Ta2', 'Ta3')
        say(f'  {fam}-{which}: registered T {q3(c("T"))}; at strength 0.8 {q3(c("T08"))}; one population alone {q3(one)}, largest '
            f'minus smallest of the three {q3(one.max(axis=1) - one.min(axis=1))}; one population minus the three averaged '
            f'{q3(one - c("T"))}')
        for kind, w in (('c1', 'second width free'), ('c2', 'second width zero')):
            say(f'    noise factor held, {w}: ' + '; '.join(f'{v:g} {q3(c(f"{kind}_{v:g}"))}' for v in HELD))
            say(f'      ln Z minus that of the registered setting, median: ' + '; '.join(
                f'{v:g} Newton {np.median(c(f"{kind}_{v:g}_dzN")):+.1f}, law {np.median(c(f"{kind}_{v:g}_dzL")):+.1f}'
                for v in HELD_NODES))
        say(f'    second width zero, noise factor free: {q3(c("c3"))}')
        say('    noise factor held at each node (median T): ' + '; '.join(f'{v:g}: {np.median(c(f"held_{v:g}")):+.1f}'
                                                                           for v in FULL['fpm']))
        say('    spread held at each node (median T): ' + '; '.join(f'{v:g}: {np.median(c(f"sq_{v:g}")):+.1f}' for v in FULL['sq']))
        say(f'    d: E both at Newton\'s scatter values {q3(c("E1"))}; both at the law\'s {q3(c("E2"))}; each at its own '
            f'{q3(c("E0"))}; P (largest values) {q3(c("P1"))}; {q3(c("P2"))}; {q3(c("P0"))}')
        l12, l15 = np.abs(c('line_1.2', 'line_1.2_ws0')), np.abs(c('line_1.5', 'line_1.5_ws0'))
        say(f'    error of the straight line between nodes, size: node 1.2 from 0.9 and 1.5: median {np.median(l12):.2f}, '
            f'largest {l12.max():.2f}; node 1.5 from 1.2 and 1.8: median {np.median(l15):.2f}, largest {l15.max():.2f}')


def rehearse(X, store, B1, nodes):
    """the whole printed body of the look on ONE made-up sky in the place of the data (kind B-N, sky 0), all four readings.
    Two of them read the sky with the half it was drawn from: this is a rehearsal of the code and of the page, not a count."""
    say('')
    say('REHEARSAL OF THE PRINTED BODY OF THE LOOK on one made-up Newtonian sky (kind B-N, sky 0) in the place of the data. '
        'Not the sky: every number below is of a made-up sky.')
    fam, which, a_true, hyp, _ = KINDS[3]
    c, d, h = draw(X, store, B1, nodes, fam, which, a_true, hyp, 3, 0)
    Hq = R5.Hq_of_counts([c])
    A = {(hh, dd): arrays_of(Hq, *store[(hh, D.DIRS[dd][3])]) for hh, dd in READINGS}
    SIX = {hh: per_bin_all(Hq, six_of([store[(hh, 'A')][0], store[(hh, 'B')][0]]), 2)['L'] for hh in HS}
    body(X, A, SIX)
    say('END OF THE REHEARSAL')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['check']:
        check()
    elif a[:1] == ['mock'] and len(a) <= 2 and all(x.isdigit() for x in a[1:]):
        mock(int(a[1]) if len(a) == 2 else 100)
    elif a == ['look']:
        look()
    else:
        sys.exit('usage: py -X utf8 calcs/dr4_wr_stored.py check | mock [N] | look')
