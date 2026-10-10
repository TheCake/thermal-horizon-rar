# -*- coding: utf-8 -*-
"""stage11b_r1read.py -- the R1 verdict read (PREREG-FIX2223.md maps B1,
B4-indicator, plus the Table-3 / Sec-6.3 feed rows), written and committed
BEFORE the rebuilt 9I/9J tables were complete, so the reader logic is
frozen ahead of the data. Combiners lifted BIT-VERBATIM from
calcs/reviewgrok_battery2.py (round-verified).

Reads, per (law, seed), rebuilt vs archived (archived = the npz committed
before the fix commit 1b123f6, pulled via git show -- machine-resolved,
no retyped hashes):
  R1-A  per-quartile d05 = lnZ(alpha=0.5) - lnZ(alpha=0), Q-alone -> B1
        (clean strata Q1-Q3: "excluded" stands iff d05 <= -5 per clean
        stratum, both laws, both seeds; -2..-5 "disfavoured"; > -2
        withdrawn), plus the M-DROP joint d05.
  R1-B  all-strata M-STD d05 (the archived "+9.4-class" object) both
        combiners (shared primary).
  R1-C  alpha_marg, M-DROP/M-STD, 13-pt grid, rebuilt vs archived
        (the Sec-6.3 feed at 9I/9J grade).
  R1-D  Q-alone alpha_marg ladder (the Table-3 feed) rebuilt vs archived.
  R1-E  EARLY INDICATOR (labeled, non-binding; the binding B5 read is the
        7J cube rebuild): the fpm-axis marginal P(fpm=3.0) under STD
        all-strata, rebuilt vs archived.
  R1-F  the stage-chosen (eta, w_rad) MAP scalars, rebuilt vs archived
        (B4 indicator at 9I grade; the binding B4 read rides the stages'
        own grids).

GUARD: refuses to run unless all eight rebuilt npz are NEWER than the
fix commit. GATES: G-R1-U (battery2 unit checks) and G-R1-0 (the
ARCHIVED npz through this reader reproduce the archived stage txt
a_marg rows to <= 0.002 -- proves the archive load and the combiner).

Run: py -X utf8 calcs/stage11b_r1read.py  -> data/stage11b_r1read.txt
"""
import io, math, os, re, subprocess, sys, time
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
FIX_COMMIT = '1b123f6'
LAWS = ('simple', 'BE')
SEEDS = (31, 101)
NC_STD = 6*4
NC_SHR = 2*3*2

OUT = io.open('data/stage11b_r1read.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()

P(f'stage11b R1 read -- {time.strftime("%Y-%m-%d %H:%M")}')
P('=' * 70)

def g(*args):
    return subprocess.run(['git'] + list(args), capture_output=True,
                          check=True).stdout

fix_t = int(g('show', '-s', '--format=%ct', FIX_COMMIT).decode().strip())
NPZ = [f'data/stage9i_tables_{s}_{l}.npz' for s in SEEDS for l in LAWS] + \
      [f'data/stage9j_tables_{s}_{l}.npz' for s in SEEDS for l in LAWS]
stale = [p for p in NPZ if os.path.getmtime(p) <= fix_t]
if stale:
    P(f'GUARD: stale (pre-fix) tables present, refusing to read: {stale}')
    OUT.close(); sys.exit(2)
P('guard: all eight rebuilt tables are newer than the fix commit')

# ---- combiners, bit-verbatim from reviewgrok_battery2.py ----
def lse_cells(T, axes, ncells):
    return logsumexp(T, axis=axes) - math.log(ncells)

def a_of(lnZ, agrid):
    w = np.exp(lnZ - logsumexp(lnZ))
    return float(np.sum(w*agrid)), w

def marg_shared(ALL, LNPI, strata, na):
    lnZ = np.zeros(na)
    for ai in range(na):
        S = LNPI[:, None, None, None].copy()
        for qi in strata:
            S = S + lse_cells(ALL[ai, qi], (2, 4), NC_STD)
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ

def marg_indep(ALL, LNPI, strata, na):
    lnZ = np.zeros(na)
    pri = LNPI[:, None, None, None, None, None]
    for ai in range(na):
        S = 0.0
        for qi in strata:
            S = S + (logsumexp(ALL[ai, qi] + pri, axis=(0, 2, 4))
                     - math.log(6*NC_STD))
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ

_T = np.log(np.array([[1.0, 2.0], [3.0, 4.0]]))
assert abs(float(lse_cells(_T, (0, 1), 4)) - math.log(2.5)) < 1e-12
rng_ = np.random.default_rng(7)
FAKE = np.repeat(rng_.normal(size=(3, 4, 1, 2, 6, 3, 4, 2)), 6, axis=2)
U6z = np.zeros(6)
a_s_, _ = a_of(marg_shared(FAKE, U6z, range(4), 3), np.array([0., 1., 2.]))
a_i_, _ = a_of(marg_indep(FAKE, U6z, range(4), 3), np.array([0., 1., 2.]))
assert abs(a_s_ - a_i_) < 1e-9
P('G-R1-U combiner unit checks -> PASS')

# ---- archive loads via git (pre-fix commits, machine-resolved) ----
SCR = os.environ.get('TEMP', '.') + os.sep
def load_arch(path):
    h = g('rev-list', '-1', FIX_COMMIT + '^', '--', path).decode().strip()
    raw = g('show', f'{h}:{path}')
    tmp = SCR + 'arch_' + os.path.basename(path)
    with open(tmp, 'wb') as f:
        f.write(raw)
    return np.load(tmp, allow_pickle=True), h

def tables(loader):
    """loader(path) -> npz dict-like; returns per (law,seed) pack."""
    T = {}
    for law in LAWS:
        for seed in SEEDS:
            zi = loader(f'data/stage9i_tables_{seed}_{law}.npz')
            zj = loader(f'data/stage9j_tables_{seed}_{law}.npz')
            STD, STDX = zi['STD'], zj['STDX']
            LNPI = zi['LNPI']
            assert np.array_equal(LNPI, zj['LNPI'])
            ALL = np.concatenate([STD, STDX], axis=0)
            A13 = np.concatenate([zi['A_FINE'], np.arange(0.7, 1.21, 0.1)])
            T[(law, seed)] = dict(ALL=ALL, LNPI=LNPI, A13=A13,
                                  eta=float(zi['eta']), wr=float(zi['wr']))
    return T

_arch_cache = {}
def arch_loader(path):
    if path not in _arch_cache:
        _arch_cache[path], h = load_arch(path)
        P(f'  archive {path} @ {h[:9]}')
    return _arch_cache[path]

NEW = tables(lambda p: np.load(p, allow_pickle=True))
P('')
ARC = tables(arch_loader)

# G-R1-0: archived npz through this combiner reproduce the archived txt
h9i = g('rev-list', '-1', FIX_COMMIT + '^', '--',
        'data/stage9i_finealpha.txt').decode().strip()
txt = g('show', f'{h9i}:data/stage9i_finealpha.txt').decode(
    'utf-8', errors='replace')
RX9I = re.compile(r"\[(simple|BE) (\d+)\] M-(DROP|STD) {0,2}fine: .*?"
                  r"a_marg = ([\d.]+)")
ref9i = {(m.group(1), int(m.group(2)), m.group(3)): float(m.group(4))
         for m in RX9I.finditer(txt)}
g0 = True
for law in LAWS:
    for seed in SEEDS:
        A = ARC[(law, seed)]
        for cfg, strata in (('DROP', (0, 1, 2)), ('STD', (0, 1, 2, 3))):
            z7 = marg_shared(A['ALL'][:7], A['LNPI'], strata, 7)
            am, _ = a_of(z7, A['A13'][:7])
            g0 &= abs(am - ref9i[(law, seed, cfg)]) <= 0.002
P(f'G-R1-0 archive lineage (16 rows vs archived txt, <=0.002) -> '
  f'{"PASS" if g0 else "FAIL"}')
if not g0:
    P('STOP: archive load or combiner broken'); OUT.close(); sys.exit(1)

# ---- the reads ----
QN = ('Q1', 'Q2', 'Q3', 'Q4')

def d05(lnZ, A13):
    i0 = int(np.argmin(np.abs(A13 - 0.0)))
    i5 = int(np.argmin(np.abs(A13 - 0.5)))
    return float(lnZ[i5] - lnZ[i0])

P(''); P('R1-A  per-quartile lnZ(0.5)-lnZ(0), Q-alone (B1; bar: <= -5 '
         'per clean stratum Q1-Q3, both laws+seeds, for "excluded")')
b1_vals = []
for law in LAWS:
    for seed in SEEDS:
        N, A = NEW[(law, seed)], ARC[(law, seed)]
        row_n = [d05(marg_shared(N['ALL'], N['LNPI'], (q,), 13), N['A13'])
                 for q in range(4)]
        row_a = [d05(marg_shared(A['ALL'], A['LNPI'], (q,), 13), A['A13'])
                 for q in range(4)]
        dj_n = d05(marg_shared(N['ALL'], N['LNPI'], (0, 1, 2), 13), N['A13'])
        dj_a = d05(marg_shared(A['ALL'], A['LNPI'], (0, 1, 2), 13), A['A13'])
        b1_vals.append(row_n[:3])
        P(f'  [{law} {seed}] new  ' +
          ' '.join(f'{q}:{v:+7.2f}' for q, v in zip(QN, row_n)) +
          f'  M-DROP joint {dj_n:+8.2f}')
        P(f'  [{law} {seed}] arch ' +
          ' '.join(f'{q}:{v:+7.2f}' for q, v in zip(QN, row_a)) +
          f'  M-DROP joint {dj_a:+8.2f}')
flat = [v for row in b1_vals for v in row]
if all(v <= -5 for v in flat):
    P('  B1 MAP CELL: EXCLUDED stands (every clean stratum <= -5)')
elif all(v <= -2 for v in flat):
    P('  B1 MAP CELL: DISFAVOURED (all <= -2, not all <= -5)')
else:
    P(f'  B1 MAP CELL: NOT EXCLUDED at bar (max {max(flat):+.2f}) -- '
      f'per-stratum table above is the record')

P(''); P('R1-B  all-strata M-STD lnZ(0.5)-lnZ(0) (the archived '
         '"+9.4-class" object), shared / indep-LNPI')
for law in LAWS:
    for seed in SEEDS:
        N, A = NEW[(law, seed)], ARC[(law, seed)]
        vn = d05(marg_shared(N['ALL'], N['LNPI'], (0, 1, 2, 3), 13), N['A13'])
        vi = d05(marg_indep(N['ALL'], N['LNPI'], (0, 1, 2, 3), 13), N['A13'])
        va = d05(marg_shared(A['ALL'], A['LNPI'], (0, 1, 2, 3), 13), A['A13'])
        P(f'  [{law} {seed}] new shared {vn:+8.2f}  new indep {vi:+8.2f}  '
          f'arch shared {va:+8.2f}')

P(''); P('R1-C  alpha_marg (13-pt), M-DROP / M-STD, new vs arch')
for law in LAWS:
    for seed in SEEDS:
        N, A = NEW[(law, seed)], ARC[(law, seed)]
        for cfg, strata in (('DROP', (0, 1, 2)), ('STD', (0, 1, 2, 3))):
            an, _ = a_of(marg_shared(N['ALL'], N['LNPI'], strata, 13),
                         N['A13'])
            aa, _ = a_of(marg_shared(A['ALL'], A['LNPI'], strata, 13),
                         A['A13'])
            P(f'  [{law} {seed}] M-{cfg}: new {an:.3f}  arch {aa:.3f}')

P(''); P('R1-D  Q-alone alpha_marg ladder (Table-3 feed), new vs arch')
for law in LAWS:
    for seed in SEEDS:
        N, A = NEW[(law, seed)], ARC[(law, seed)]
        rn = [a_of(marg_shared(N['ALL'], N['LNPI'], (q,), 13), N['A13'])[0]
              for q in range(4)]
        ra = [a_of(marg_shared(A['ALL'], A['LNPI'], (q,), 13), A['A13'])[0]
              for q in range(4)]
        P(f'  [{law} {seed}] new  ' +
          ' '.join(f'{q}:{v:.3f}' for q, v in zip(QN, rn)))
        P(f'  [{law} {seed}] arch ' +
          ' '.join(f'{q}:{v:.3f}' for q, v in zip(QN, ra)))

P(''); P('R1-E  EARLY INDICATOR (non-binding; B5 binds at the 7J rebuild):'
         ' P(fpm = 3.0), STD all-strata')
def p_fpm_top(T):
    ALL, LNPI, A13 = T['ALL'], T['LNPI'], T['A13']
    na, nf = len(A13), ALL.shape[4]
    lnZ = np.full((na, nf), -np.inf)
    for ai in range(na):
        for j in range(nf):
            S = LNPI[:, None, None, None].copy()
            for qi in (0, 1, 2, 3):
                S = S + (logsumexp(ALL[ai, qi][:, :, j, :, :, :],
                                   axis=2) - math.log(4))
            lnZ[ai, j] = logsumexp(S) - math.log(NC_SHR)
    w = np.exp(lnZ - logsumexp(lnZ))
    return float(w.sum(axis=0)[-1])
for law in LAWS:
    for seed in SEEDS:
        P(f'  [{law} {seed}] new P(fpm=3.0) = '
          f'{p_fpm_top(NEW[(law, seed)]):.3f}   arch = '
          f'{p_fpm_top(ARC[(law, seed)]):.3f}')

P(''); P('R1-F  stage-chosen (eta, w_rad) MAP (B4 indicator)')
for law in LAWS:
    for seed in SEEDS:
        N, A = NEW[(law, seed)], ARC[(law, seed)]
        P(f'  [{law} {seed}] new (eta, wr) = ({N["eta"]:.2f}, '
          f'{N["wr"]:.2f})   arch = ({A["eta"]:.2f}, {A["wr"]:.2f})')

P(''); P('done. Credences untouched (prereg: frozen 53/8 through the arc).')
OUT.close()
