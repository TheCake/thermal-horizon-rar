# -*- coding: utf-8 -*-
"""stage11f_stratacomp.py -- the per-stratum companion accounting on the
REBUILT (corrected-physics) 9I/9J tables, for the 0.18 Section 6.3
rewrite. Lifts the battery2 PART-C combiner grammar (shared vs
independent per-stratum fcomp; PROF-grade per-stratum fcomp profiles);
the battery's own lineage gate is inapplicable here by design (the
archived comparators are pre-fix).

Reads, per (law, seed):
  F1  per-stratum fcomp PROFILE (max lnL over everything else incl.
      alpha, per (stratum, fcomp node)), relative to each stratum's own
      best: where does each quartile put the companion fraction, and
      what does 0.10 cost the cleaner quartiles?
  F2  the joint M-STD / M-DROP alpha_marg under shared-LNPI,
      independent-LNPI, and independent-UNIFORM fcomp (the
      "falls to X under per-stratum rates" sentence).
  F3  the gain of independent per-stratum rates over the shared rate
      (the old +68..+74 comparator).

Run: py -X utf8 calcs/stage11f_stratacomp.py -> data/stage11f_stratacomp.txt
"""
import io, math, os, time
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
OUT = io.open('data/stage11f_stratacomp.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()
P(f'stage11f per-stratum companion accounting -- '
  f'{time.strftime("%Y-%m-%d %H:%M")}')

NC_STD = 6*4
NC_SHR = 2*3*2
FCV = [0.0, 0.10, 0.20, 0.35, 0.50, 0.70]

def lse_cells(T, axes, ncells):
    return logsumexp(T, axis=axes) - math.log(ncells)

def a_of(lnZ, agrid):
    w = np.exp(lnZ - logsumexp(lnZ))
    return float(np.sum(w*agrid))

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

for law in ('simple', 'BE'):
    for seed in (31, 101):
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz')
        zj = np.load(f'data/stage9j_tables_{seed}_{law}.npz')
        ALL = np.concatenate([zi['STD'], zj['STDX']], axis=0)
        LNPI = zi['LNPI']
        A13 = np.concatenate([zi['A_FINE'], np.arange(0.7, 1.21, 0.1)])
        P(f'\n== [{law} {seed}] ==')
        # F1: per-stratum fcomp profile (max over alpha + all cells)
        prof_f = np.max(ALL, axis=(0, 3, 4, 5, 6, 7))  # -> (4 strata, 6 fcomp)
        P('F1 per-stratum fcomp profile (lnL relative to the stratum best):')
        gain_rows = []
        for q in range(4):
            r = prof_f[q] - prof_f[q].max()
            best = FCV[int(np.argmax(prof_f[q]))]
            P(f'  Q{q+1}: best fcomp = {best:.2f}; '
              + ' '.join(f'{FCV[j]:.2f}:{r[j]:+.1f}' for j in range(6)))
        # F3: independent vs shared profiled gain (alpha profiled too)
        sh = -np.inf
        for ci in range(6):
            v = sum(float(np.max(ALL[:, q, ci])) for q in range(4))
            sh = max(sh, v)
        ind = sum(float(np.max(ALL[:, q])) for q in range(4))
        P(f'F3 independent per-stratum rates vs one shared rate '
          f'(profiled): gain = {ind - sh:+.1f}')
        # F2: joint alpha under the three fcomp treatments
        U6 = np.zeros(6)
        for cfg, strata in (('DROP', (0, 1, 2)), ('STD', (0, 1, 2, 3))):
            a_sh = a_of(marg_shared(ALL, LNPI, strata, 13), A13)
            a_in = a_of(marg_indep(ALL, LNPI, strata, 13), A13)
            a_un = a_of(marg_indep(ALL, U6, strata, 13), A13)
            P(f'F2 M-{cfg}: alpha shared {a_sh:.3f} -> indep-LNPI '
              f'{a_in:.3f} -> indep-UNIFORM {a_un:.3f}')
OUT.close()
