# -*- coding: utf-8 -*-
"""
WB3: the time and peak memory of ONE mock sky of the error rates read in full (edge rule, the close-pair posterior of the
sky, its 1,800 reference skies in its one direction, the side reading and the close-bin goodness of fit, as the first 50
skies of a registered truth have them) on the merged tables at H0 67.4. A rehearsal of the cost, not of the gate: the
truths are drawn from a close-pair posterior computed here exactly as b1 computes it for H0 67.4 (the box (0, 0.35); b1's
own run needs the tables at 73.0 as well), and the seed base of the rates is moved OUTSIDE every registered range (WB2's
below 2.0e8, WB3's 1.02e9 to 1.2e9): base 1.6e9. Skies k = 0, 1, ... of the truth N are tried until one is read in full
(a sky stopped by the edge rule costs little: its time is printed too). Writes only its record
data/dr4_wb3_timing.txt (never overwritten). Peak memory: the process's peak working set (Windows).
Run: py -X utf8 calcs/dr4_wb3_timing.py
"""
import sys
import os
sys.dont_write_bytecode = True
import argparse
import ctypes
import ctypes.wintypes
import time

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_timing.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
OUT = 'data/dr4_wb3_timing.txt'
if os.path.exists(OUT):
    sys.exit(f'{OUT} exists; nothing is overwritten')
os.environ.pop('WB3_AS_WB2', None)


class PMC(ctypes.Structure):
    _fields_ = [('cb', ctypes.wintypes.DWORD), ('PageFaultCount', ctypes.wintypes.DWORD),
                ('PeakWorkingSetSize', ctypes.c_size_t), ('WorkingSetSize', ctypes.c_size_t),
                ('QuotaPeakPagedPoolUsage', ctypes.c_size_t), ('QuotaPagedPoolUsage', ctypes.c_size_t),
                ('QuotaPeakNonPagedPoolUsage', ctypes.c_size_t), ('QuotaNonPagedPoolUsage', ctypes.c_size_t),
                ('PagefileUsage', ctypes.c_size_t), ('PeakPagefileUsage', ctypes.c_size_t)]


def mem():
    c = PMC()
    c.cb = ctypes.sizeof(PMC)
    k32 = ctypes.windll.kernel32
    k32.GetCurrentProcess.restype = ctypes.c_void_p
    k32.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PMC), ctypes.wintypes.DWORD]
    if not k32.K32GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(c), c.cb):
        return float('nan'), float('nan'), float('nan')
    return c.PeakWorkingSetSize/1e9, c.WorkingSetSize/1e9, c.PeakPagefileUsage/1e9


L = []


def p(s):
    L.append(s)
    print(s, flush=True)


t0 = time.time()
_argv = sys.argv
sys.argv = [_argv[0]]
import dr4_wb3_decide as D        # noqa: E402
sys.argv = _argv
F = D.F
D.PRINT['quiet'] = True
assert not D.WB3_ID
D.RUN['cls'] = 'real'     # the data side refuses the real close pairs to another class; nothing here writes through D
D.SEED['rates'] = 1_600_000_000
p(f'WB3 TIMING OF ONE MOCK SKY (calcs/dr4_wb3_timing.py); decision program SHA-256 {D.PROGRAM_SHA}; rates seed base moved to '
  f'{D.SEED["rates"]} (outside every registered range)')
cfg = D.cfg_of('q')
counts, _, meta = D.load_data('data/dr4_wb1_data_B1.npz', 'data/dr4_wb1_data_B1_pairs.csv')
h, r = cfg['hs'][0], D.NESTED
t1 = time.time()
halves, cq = D.unit_tables(cfg, h, r)
p(f'tables loaded (H0 {h}, merged, 7 x 6, weight {list(cfg["weights"])}): {time.time() - t1:.0f} s; memory peak / now / peak '
  f'commit {mem()[0]:.1f} / {mem()[1]:.1f} / {mem()[2]:.1f} GB')
# the close-pair posterior of H0 67.4 as b1 computes it (box (FC_LO0, FC_HI0), no growth needed: checked)
t1 = time.time()
Hc = D.H_of(counts, bins=(0,))
box = (D.FC_LO0, D.FC_HI0)
nodes0 = F.prolog(dict(cfg, settings=('as DR4',)))[0]
fpm_fix = D.asdr4_fpm_nodes(cfg, nodes0)
pairs, lp = D.box_pairs(box, cfg)
POST = {}
for g in ('A', 'B'):
    Lw = [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in cfg['weights']]
    ps = [D.amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), D.box_nodes(box, cfg), D.axes_of(cfg, box)) for a in (0.0, 1.0)]
    fires = D.edge_clauses_detail({k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}, D.axes_of(cfg, box))
    p(f'  half {g}: edge clauses on the real close pairs {[x["kind"] for x in fires]}')
    for a in cfg['truth_amps']:
        POST[(h, r, g, a)] = D.close_posterior(Lw, cfg, cfg['amps'].index(a), box, pairs, fpm_fix)
p(f'close-pair posterior (fpm_fix {fpm_fix}): {time.time() - t1:.0f} s')
args = argparse.Namespace(b1_result=dict(posterior=POST, box=box), b1_sha='timing (not a b1 result)', nref=D.NREF['rates'],
                          ngof=D.N_GOF)
res_all = []
for k in range(0, 12):
    t1 = time.time()
    res = D.rates_part(args, cfg, 'N', k, k + 1)
    dt = time.time() - t1
    x = res[0]
    p(f'  sky N {k}: status {x["status"]} {x.get("stopped_by")}; word {x["word"]}; T {x["T"]}; {dt:.0f} s; memory peak '
      f'{mem()[0]:.1f} GB, now {mem()[1]:.1f} GB')
    res_all.append((k, x['status'], dt))
    if x['status'] == 'read':
        break
rd = [d for _, s, d in res_all if s == 'read']
p(f'ONE MOCK SKY READ IN FULL (k < 50: side reading and goodness of fit included): '
  + (f'{rd[0]:.0f} s' if rd else 'none of the skies tried was read') + f'; skies stopped: {sum(s == "stop" for _, s, _ in res_all)} '
  f'of {len(res_all)} tried; peak working set of the process {mem()[0]:.1f} GB, peak commit {mem()[2]:.1f} GB; total {time.time() - t0:.0f} s')
bad = [n for n, ok in F.CHECKS if not ok]
p(f'checks of the copy during the run: {len(F.CHECKS)}, failed {bad}')
with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
