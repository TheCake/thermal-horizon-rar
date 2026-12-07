"""DR4 Test 3, block B1 (calcs/dr4_t3_spec_B1.md s.2, gate B7): the EDR3
posterior mean of f_pm per RUWE quartile and for the full sample, from the
COMMITTED EDR3 strata tables data/stage9i_tables_{seed}_{law}.npz (alpha
0..0.6) + data/stage9j_tables_{seed}_{law}.npz (alpha 0.7..1.2). These
become the fixed selection-side inflations (T3_FPMSEL='q:f1,f2,f3,f4').

Per quartile: the E3 read of calcs/stage11e_paperreads.py, copied verbatim
(flat prior over the 13 alphas and the 6 f_pm nodes; sq marginalized at a
flat prior; fcomp with the LNPI prior; ffly, kw, ws marginalized flat) --
the source of Paper 1's "E[f_pm] = 2.45-2.98" (L93).
Full sample (a choice, stated): the four quartiles fitted JOINTLY with one
shared f_pm, one shared alpha and shared (fcomp, ffly, kw, ws), sq free per
quartile (the M-STD combiner of stage9i/9j with the f_pm axis tied across
strata instead of marginalized per stratum).

Note: the committed tables were built with the selection-ceiling width
CS_CEIL = 1.4142 (2026-10-10, commit 1c74ab3), before amendment A8 set 2.0.

Run: py -X utf8 calcs/dr4_t3_fpm_edr3.py -> data/dr4_t3_fpm_edr3.txt
"""
import io, math, os
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
OUT = io.open('data/dr4_t3_fpm_edr3.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()

FPMV = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])
NC_SHR = 2*3*2
P('EDR3 posterior mean of f_pm (committed 9I+9J tables, 13 alphas 0..1.2)')
P('script: calcs/dr4_t3_fpm_edr3.py')
allq = {q: [] for q in range(4)}; allf = []
for law in ('simple', 'BE'):
    for seed in (31, 101):
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz')
        zj = np.load(f'data/stage9j_tables_{seed}_{law}.npz')
        ALL = np.concatenate([zi['STD'], zj['STDX']], axis=0)
        LNPI = zi['LNPI']
        rows = []
        # ---- verbatim: stage11e_paperreads.py E3 ----
        for q in range(4):
            lnZ = np.full(6, -np.inf)
            for pi in range(6):
                S = LNPI[:, None, None, None] + \
                    (logsumexp(ALL[:, q][:, :, :, pi:pi+1, :, :, :],
                               axis=(0, 3, 5)) - math.log(4))
                lnZ[pi] = logsumexp(S) - math.log(NC_SHR)
            w = np.exp(lnZ - logsumexp(lnZ))
            rows.append(float(np.sum(w*FPMV)))
        # ---- end verbatim ----
        # full sample: one shared f_pm (and alpha) across the four strata
        lnZf = np.full(6, -np.inf)
        for pi in range(6):
            S = LNPI[None, :, None, None, None] + sum(
                logsumexp(ALL[:, q][:, :, :, pi, :, :, :], axis=4)
                - math.log(4) for q in range(4))     # (alpha, fc, ffly, kw, ws)
            lnZf[pi] = logsumexp(S) - math.log(NC_SHR)
        wf = np.exp(lnZf - logsumexp(lnZf))
        ef = float(np.sum(wf*FPMV))
        for q in range(4):
            allq[q].append(rows[q])
        allf.append(ef)
        P(f'  [{law} {seed}] E[f_pm] by quartile: '
          + ' '.join(f'Q{q+1}:{v:.4f}' for q, v in enumerate(rows))
          + f'  | full sample (shared f_pm): {ef:.4f}  '
            f'(P(f_pm=3.0) = {wf[-1]:.3f})')
P('')
P('mean over the four model realizations (seed x law):')
P('  ' + ' '.join(f'Q{q+1}:{np.mean(allq[q]):.4f}' for q in range(4))
  + f'  | full sample: {np.mean(allf):.4f}')
lo = min(min(v) for v in allq.values()); hi = max(max(v) for v in allq.values())
P(f'range of the 16 per-quartile values: {lo:.4f} .. {hi:.4f} '
  f'(rounded {lo:.2f} .. {hi:.2f})')
ins = all(2.45 <= round(v, 2) <= 2.98 for v in sum(allq.values(), []))
P(f'B7 per-quartile values inside Paper 1 L93 "2.45-2.98" (2-decimal): '
  f'{"PASS" if ins else "FAIL"}')
P('T3_FPMSEL (4-realization means): q:' + ','.join(
    f'{np.mean(allq[q]):.4f}' for q in range(4)))
OUT.close()
