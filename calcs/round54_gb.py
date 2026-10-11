# -*- coding: utf-8 -*-
"""round54_gb.py -- main-session verification of ROUND 54's load-bearing
claims BEFORE adoption (the standing verify-reviewer-math rule).

GB-1  fixn === fixa byte identity (sha256 of cubes + vt).
GB-2  sigma convention (H4): the code definition of the pooled sigma --
      per-axis or 2D-quadrature? (code grade; the reviewer's measured
      ratio 1.0038 is cross-read from data/round54_edge.txt).
GB-3  the fcomp-pinned amplitude table (H2 core): alpha and dN with the
      companion fraction pinned at 0.10 / 0.20 / 0.35, all four rebuilt
      sky cubes. Reviewer: 0.56-1.00/+27..+33 at 0.10; 0.00-0.50 at
      0.20; 0.000/+0.00 x4 at 0.35.
GB-4  D2 cost at the measured rate: global max lnL minus max at
      fcomp=0.35. Reviewer: 29-36 (from 131-153 archived).
GB-5  amendment-chain spot timestamps (A7 bundling; reader margin).
GB-6  integrator phase closure at e=0.995 (reviewer: ~4.6 r_p at 8
      periods, energy fine) -- corrected kernel, spo 2500 vs 80000.

Run: py -X utf8 calcs/round54_gb.py -> data/round54_gb.txt
"""
import hashlib, io, os, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
OUT = io.open('data/round54_gb.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()
P(f'round54 GB -- {time.strftime("%Y-%m-%d %H:%M")}')

# ---------------- GB-1 ----------------
def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()
pairs = [(f'data/stage7j_cube_fullarmw_photow3_{t}_31_{l}.npy')
         for t in ('fixa', 'fixn') for l in ('simple', 'BE')]
sa, sb = sha(pairs[0]), sha(pairs[2])
sa2, sb2 = sha(pairs[1]), sha(pairs[3])
P(f'GB-1 fixa/fixn simple identical: {sa == sb}; BE identical: '
  f'{sa2 == sb2}  -> reviewer claim '
  f'{"CONFIRMED" if sa == sb and sa2 == sb2 else "REFUTED"}')

# ---------------- GB-2 ----------------
src7 = io.open('calcs/stage7j_marginal.py', encoding='utf-8').read()
lines = [l for l in src7.splitlines() if 'sig_c' in l and '=' in l][:3]
P('GB-2 sigma definition lines (stage7j_marginal):')
for l in lines:
    P('   ' + l.strip())
try:
    et = io.open('data/round54_edge.txt', encoding='utf-8',
                 errors='replace').read()
    for ln in et.splitlines():
        if '1.003' in ln or 'per-axis' in ln.lower():
            P('   [reviewer edge file] ' + ln.strip())
except FileNotFoundError:
    P('   (round54_edge.txt absent)')

# ---------------- GB-3 / GB-4 ----------------
A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
def refine(x, y):
    i = int(np.nanargmax(y)); v = x[i]
    if 0 < i < len(x)-1:
        c2, c1, _ = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2)
        if c2 < 0:
            v = -c1/(2*c2)
    return v
P('GB-3 fcomp-pinned amplitude table (rebuilt photow3 sky cubes):')
FIDX = {0.10: 1, 0.20: 2, 0.35: 3}
d2rows = []
for law in ('simple', 'BE'):
    for seed in (31, 101):
        c6 = np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')
        cb = c6 + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
        gmax = float(np.nanmax(cb))
        out = []
        for fv, fi in FIDX.items():
            sl = cb[:, :, :, fi:fi+1]
            m0 = np.nanmax(sl)
            ex = np.exp(np.nan_to_num(sl-m0, nan=-np.inf))
            lm = np.log(np.maximum(
                ex.sum(axis=tuple(range(1, sl.ndim))), 1e-300)) + m0
            out.append((fv, refine(A_GRID, lm), float(lm.max()-lm[0])))
        d2 = gmax - float(np.nanmax(cb[:, :, :, 3:4]))
        d2rows.append(d2)
        P(f'  [{law} {seed}] ' + '  '.join(
            f'f={fv:.2f}: a={a:.2f}/{d:+.1f}' for fv, a, d in out)
          + f'   D2(0.35) = {d2:+.1f}')
P(f'GB-4 D2 cost at measured rate, range: '
  f'{min(d2rows):+.1f} .. {max(d2rows):+.1f}  (reviewer 29-36)')

# ---------------- GB-5 ----------------
def gl(fmt, *args):
    return subprocess.run(['git', 'log', fmt] + list(args),
                          capture_output=True, text=True).stdout.strip()
P('GB-5 spot timestamps:')
P('   ' + gl('--format=%h %ad %s', '--date=format:%m-%d %H:%M:%S',
             '-1', '7ac7a34'))
P('   ' + gl('--format=%h %ad %s', '--date=format:%m-%d %H:%M:%S',
             '-1', '6414bc5'))
P('   ' + gl('--format=%h %ad %s', '--date=format:%m-%d %H:%M:%S',
             '-1', '70df16b'))

# ---------------- GB-6 ----------------
src = io.open('calcs/stage2b_population.py', encoding='utf-8').read()
ns = {}
exec(src.split('# ---------- validation')[0], ns)
run = ns['run']
N = 8
a = np.full(N, 1.0e4); M = np.full(N, 1.2)
e = np.full(N, 0.995)
psi0 = np.linspace(0, 2*np.pi, N, endpoint=False)
fip = np.zeros(N); uph = np.zeros(N)   # integer periods, no phase jitter
o1 = run(a, e, psi0, fip, M, uph, 8, 2500, 1)
o2 = run(a, e, psi0, fip, M, uph, 8, 80000, 1)
rp = a[0]*(1-e[0])
disp = np.hypot(o1[:, 0]-o2[:, 0], o1[:, 1]-o2[:, 1])/rp
P(f'GB-6 phase closure e=0.995, 8 periods: displacement(2500 vs 80000) '
  f'median {np.median(disp):.2f} r_p, max {disp.max():.2f} r_p '
  f'(reviewer ~4.6 r_p); energy both legs fine per G-EN')
OUT.close()
