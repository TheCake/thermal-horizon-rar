"""DR4 Test 3, block B1 (calcs/dr4_t3_spec_B1.md s.3): the table gates
B1, B2, B6 and the collection of B3-B5 (in-process parts) and B7 into
data/dr4_t3_gates_B.txt. Pass marks fixed in the spec:
  B1 legacy mode after the edit, 9I and 9J tables, four cells, vs the
     committed tables: max abs diff <= 1e-9
  B2 two-epoch mode at the identity point, same tables: <= 1e-9; and the
     stored per-bin log-probabilities rebuild each table entry to <= 1e-9
  B6 T3_FPMX=4.2,6.0 at the identity point, one cell: the legacy f_pm nodes
     of the extended table vs the legacy table: <= 1e-9
Run: py -X utf8 calcs/dr4_t3_gates_b_cmp.py   (after the runs listed in
COMMANDS below)
"""
import io, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
L = []
def P(s=''):
    print(s, flush=True); L.append(str(s))

CELLS = [(s, l) for s in (31, 101) for l in ('simple', 'BE')]
BAR = 1e-9
COMMANDS = """\
B1  (legacy, naming-only tag; CS_CEIL restored to 1.4142 = the configuration of
     1c74ab3 that wrote the committed tables, see calcs/dr4_t3_cs1414.py):
    T3_TAG=b1leg py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9i_finealpha.py
    T3_TAG=b1leg py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9j_stdext.py
B2  (two-epoch identity point, same configuration):
    T3MODE=two T3_TAG=b2id T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied \\
      T3_SIGO=scale:1 py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9i_finealpha.py
    (same env) py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9j_stdext.py
    RESTART after the power loss of 2026-12-07 ~00:05 UTC (seed-31 cells of
    both 9I runs had been written; cells are independent):
    T3_TAG=b1leg py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9i_finealpha.py --seeds 101
    (B2 env) T3_CELLS=101:simple,101:BE py -X utf8 calcs/dr4_t3_cs1414.py calcs/stage9i_finealpha.py
    py -X utf8 calcs/dr4_t3_merge9i.py b1leg <console log of the interrupted B1 run>
    py -X utf8 calcs/dr4_t3_merge9i.py b2id  <console log of the interrupted B2 run>
    then the two 9J commands above (all four cells).
B3-B5 (in-process, calcs/dr4_t3_gates_b.py; CS_CEIL as in HEAD, 2.0):
    T3MODE=two T3_TAG=gb T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_SIGO=scale:1 \\
      T3GATES=1 py -X utf8 calcs/stage9i_finealpha.py
    the same for calcs/stage9j_stdext.py with T3_TAG=b2id (that script reads the 9I
    text output of its tag before the gate entry; the gate block writes no tagged file)
B6 (identity point + T3_FPMX, one cell, CS_CEIL 1.4142):
    T3MODE=two T3_TAG=b6fx T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_SIGO=scale:1 \\
      T3_FPMX=4.2,6.0 T3_CELLS=31:simple py -X utf8 calcs/dr4_t3_cs1414.py \\
      calcs/stage9i_finealpha.py   (then the same for calcs/stage9j_stdext.py)
B7  py -X utf8 calcs/dr4_t3_fpm_edr3.py -> data/dr4_t3_fpm_edr3.txt"""

def maxdiff(za, zb, keys):
    m = 0.0
    for k in keys:
        a, b = np.asarray(za[k]), np.asarray(zb[k])
        if a.shape != b.shape:
            return float('inf')
        if a.size:
            m = max(m, float(np.max(np.abs(a.astype(float) - b.astype(float)))))
    return m

K9I = ['STD', 'SYN', 'synD2', 'A_FINE', 'LNPI', 'eta', 'wr']
K9J = ['STDX', 'A_EXT', 'LNPI', 'eta', 'wr']

def rebuild(T, LPP, D2):
    # T[a, q, ...] = 0.0 + sum_bi np.sum(D2[q, bi]*LPP[a, q, ..., bi]) (NaN
    # bins = skipped bins contribute nothing)
    R = np.zeros(T.shape)
    for bi in range(LPP.shape[-3]):
        lp = LPP[..., bi, :, :]
        for q in range(T.shape[1]):
            c = np.sum(D2[q, bi]*lp[:, q], axis=(-2, -1))
            R[:, q] += np.where(np.isnan(c), 0.0, c)
    return R

P(f"DR4 Test 3, block B1 gates -- {time.strftime('%Y-%m-%d %H:%M')} "
  f"(calcs/dr4_t3_gates_b_cmp.py)")
P("Pass marks fixed in calcs/dr4_t3_spec_B1.md s.3; committed reference "
  "tables = data/stage9i_tables_{seed}_{law}.npz, data/stage9j_tables_*.npz "
  "(commit 1c74ab3).")
P("")
res = {}
# ---- B1 ----
for scr, pre, keys in (('9i', 'stage9i_tables', K9I), ('9j', 'stage9j_tables', K9J)):
    ds = []
    for s, l in CELLS:
        zr = np.load(f'data/{pre}_{s}_{l}.npz')
        zt = np.load(f'data/{pre}_t3b1leg_{s}_{l}.npz')
        ds.append(maxdiff(zr, zt, keys))
    ok = max(ds) <= BAR
    res[f'B1-{scr}'] = ok
    P(f"B1 {scr} legacy (tag b1leg) vs committed, 4 cells, keys {keys}: max abs "
      f"diff per cell {['%.3e' % x for x in ds]} -> {'PASS' if ok else 'FAIL'}")
# ---- B2 ----
# the rebuild uses the data histograms from t3_load / t3_strata (the
# reader's source), checked equal to the D2 stored in the npz
import sys
sys.path.insert(0, HERE)
from dr4_t3_loader import t3_load, t3_strata
_Q = t3_strata(t3_load('edr3', 'scale:1'))
D2_LOAD = np.array([[_Q['D2'][q][bi] for bi in range(4)] for q in range(4)])
for scr, pre, keys, tk in (('9i', 'stage9i', K9I, 'STD'), ('9j', 'stage9j', K9J, 'STDX')):
    ds, dr, nanbins = [], [], []
    for s, l in CELLS:
        zr = np.load(f'data/{pre}_tables_{s}_{l}.npz')
        zt = np.load(f'data/{pre}_tables_t3b2id_{s}_{l}.npz')
        ds.append(maxdiff(zr, zt, keys))
        LPP = np.load(f'data/{pre}_lpp_t3b2id_{s}_{l}.npy')
        assert np.array_equal(zt['D2'], D2_LOAD), 'stored D2 != t3_load D2'
        _nn = np.isnan(LPP).reshape(LPP.shape[0], 4, -1, 4, 120)
        _nn = np.moveaxis(_nn, 3, 2).reshape(LPP.shape[0], 4, 4, -1)
        nan_whole = bool(np.all(_nn.all(axis=-1) | ~_nn.any(axis=-1)))
        nanbins.append(int(_nn.all(axis=-1).sum()))
        assert nan_whole, 'a NaN does not fill its whole separation bin'
        D2 = D2_LOAD
        r = float(np.max(np.abs(rebuild(zt[tk], LPP, D2) - zt[tk])))
        if scr == '9i':
            r = max(r, float(np.max(np.abs(
                rebuild(zt['SYN'], LPP[:, :3], zt['synD2']) - zt['SYN']))))
        dr.append(r)
        del LPP
    ok = max(ds) <= BAR and max(dr) <= BAR
    res[f'B2-{scr}'] = ok
    P(f"B2 {scr} two-epoch identity (tag b2id) vs committed, 4 cells: max abs "
      f"diff per cell {['%.3e' % x for x in ds]}; rebuild of every table entry"
      f"{' (STD and SYN)' if scr == '9i' else ''} from the stored log-probs: "
      f"max abs diff {['%.3e' % x for x in dr]} (data histograms from "
      f"t3_load/t3_strata; whole-NaN (alpha, stratum, s-bin) blocks per cell "
      f"{nanbins}, no partial NaN) -> {'PASS' if ok else 'FAIL'}")
# ---- B6 ----
for scr, pre, tk in (('9i', 'stage9i', ['STD', 'SYN']), ('9j', 'stage9j', ['STDX'])):
    fn = f'data/{pre}_tables_t3b6fx_31_simple.npz'
    if not os.path.exists(fn):
        P(f"B6 {scr}: {fn} not built -> NOT RUN"); res[f'B6-{scr}'] = None
        continue
    zr = np.load(f'data/{pre}_tables_31_simple.npz')
    zt = np.load(fn)
    d = 0.0
    for k in tk:
        a = zt[k]; b = zr[k]
        assert a.shape[4] == 8 and b.shape[4] == 6, (a.shape, b.shape)
        d = max(d, float(np.max(np.abs(a[:, :, :, :, :6] - b))))
    ok = d <= BAR
    res[f'B6-{scr}'] = ok
    P(f"B6 {scr} T3_FPMX=4.2,6.0 at identity (tag b6fx, cell 31 simple): FPM "
      f"grid {zt['FPM'].tolist()}; legacy nodes {tk} vs committed: max abs diff "
      f"{d:.3e} -> {'PASS' if ok else 'FAIL'}")
P("")
for part in ('9i', '9j'):
    fn = f'data/dr4_t3_gates_B_part_{part}.txt'
    if os.path.exists(fn):
        P(f"---- in-process gates ({fn}) ----")
        for ln in io.open(fn, encoding='utf-8').read().splitlines():
            P(ln)
P("")
P("---- B7 (data/dr4_t3_fpm_edr3.txt) ----")
for ln in io.open('data/dr4_t3_fpm_edr3.txt', encoding='utf-8').read().splitlines():
    P(ln)
P("")
P("COMMANDS (repo root, Git Bash env syntax):")
P(COMMANDS)
with io.open('data/dr4_t3_gates_B.txt', 'w', encoding='utf-8') as f:
    f.write("\n".join(L) + "\n")
print("saved: data/dr4_t3_gates_B.txt")
