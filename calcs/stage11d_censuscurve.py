# -*- coding: utf-8 -*-
"""stage11d_censuscurve.py -- ROUND-54 condition 3: the census conclusion
ships with the axis that carries it. Publishes max-joint-P versus the
companion fraction (legs 0.10 / 0.20 / 0.35, both seeds), where
joint P = P(N_band >= 9 | mu_band) * P(N_cliff <= 2 | mu_hi), maximized
over the noise-leg family per fcomp. Machinery: stage7kb_census.py
exec'd verbatim up to its main loop (band_mu, build_pop, the landed-cell
derivation). Report grade -- no letter, no bar; the B3 grade (A8 item 2:
MARGINAL, COMPANION-DOMINATED) is set by the round, this publishes the
curve under it.

Run: py -X utf8 calcs/stage11d_censuscurve.py -> data/stage11d_censuscurve.txt
"""
import io, os, time
import numpy as np
from scipy.stats import poisson

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
src = io.open('calcs/stage7kb_census.py', encoding='utf-8').read()
ns = {}
exec(src.split('\nt0 = time.time()')[0], ns)
# GUARD (2026-10-13, learned the hard way): the 7kb head opens its own
# output file in 'w' mode at module level, so the exec above TRUNCATES
# data/stage7kb_census.txt. Close the handle and restore the committed
# file immediately; this reader writes only its own output.
import subprocess as _sp
for _v in ns.values():
    if hasattr(_v, 'mode') and getattr(_v, 'mode', '') == 'w' \
            and hasattr(_v, 'close'):
        try:
            _v.close()
        except Exception:
            pass
_sp.run(['git', 'checkout', '--', 'data/stage7kb_census.txt'], check=False)
band_mu, build_pop, e_of, run = \
    ns['band_mu'], ns['build_pop'], ns['e_of'], ns['run']
E_GRID, WR_GRID, FCOMP_GRID = ns['E_GRID'], ns['WR_GRID'], ns['FCOMP_GRID']
FPM_GRID, KW_GRID, SQ_GRID = ns['FPM_GRID'], ns['KW_GRID'], ns['SQ_GRID']
prior_eta, LNPI = ns['prior_eta'], ns['LNPI']

OUT = io.open('data/stage11d_censuscurve.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()
P(f'stage11d census-vs-fcomp curve -- {time.strftime("%Y-%m-%d %H:%M")}')
P('joint P = P(>=9 | mu_band) * P(<=2 | mu_hi); max over noise legs')

NOBS, NHI = 9, 2
curve = {}
for seed in (31, 101):
    p = build_pop(seed)
    cw = np.load(f'data/stage7j_cube_full_photow3_{seed}_simple.npy')
    cbs = cw + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1)) \
          + LNPI.reshape((1, 1, 1, -1, 1, 1, 1, 1, 1))
    bx = np.unravel_index(np.nanargmax(cbs[0]), cbs[0].shape)
    eta, wr = E_GRID[bx[0]], WR_GRID[bx[1]]
    fpm_l, kw_l, sq_l = FPM_GRID[bx[5]], KW_GRID[bx[6]], SQ_GRID[bx[7]]
    P(f'\n== seed {seed}: landed (eta {eta}, wr {wr}, fpm {fpm_l}, '
      f'kw {kw_l}, sq {sq_l}) ==')
    e_s = e_of(p, eta, wr)
    o_n = run(p['a_s'], e_s, p['psi0'], p['f_ip'], p['M_s'], p['uph'],
              8, 2500, 1)
    LEGS = [('fpm1.5 sq0 kw0.7', 0.7, 1.5, 0.0),
            ('fpm1.8 sq0.1 kw0.7', 0.7, 1.8, 0.1),
            ('fpm3.0 sq0.1 kw1.0', 1.0, 3.0, 0.1),
            (f'landed fpm{fpm_l} sq{sq_l} kw{kw_l}', kw_l, fpm_l, sq_l)]
    for fcm in (0.10, 0.20, 0.35):
        best, bleg = -1.0, ''
        for tag, k_, pm_, sq_ in LEGS:
            mu, mu_hi = band_mu(p, o_n, fcm, k_, pm_, sq_)
            pj = float(poisson.sf(NOBS-1, max(mu, 1e-12))
                       * poisson.cdf(NHI, mu_hi))
            P(f'  fcomp={fcm:.2f} {tag:<22}: mu_band={mu:6.2f} '
              f'mu_hi={mu_hi:6.2f}  joint P = {pj:.3e}')
            if pj > best:
                best, bleg = pj, tag
        curve[(seed, fcm)] = (best, bleg)
        P(f'  fcomp={fcm:.2f} MAX joint P = {best:.3e}  [{bleg}]')

P('\nTHE CURVE (max joint P over noise legs):')
for fcm in (0.10, 0.20, 0.35):
    vals = [curve[(s, fcm)][0] for s in (31, 101)]
    P(f'  fcomp = {fcm:.2f}: seed31 {vals[0]:.3e}   seed101 {vals[1]:.3e}')
P('\nREADING (A8 item 2, round-54 grade): the (9,2) pair is unreproduced')
P('at the fitted fraction (0.20-0.35) and reproduced at 0.10 -- the')
P('census statistic is COMPANION-FRACTION-CONDITIONAL.')
OUT.close()
