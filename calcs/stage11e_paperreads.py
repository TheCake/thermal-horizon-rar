# -*- coding: utf-8 -*-
"""stage11e_paperreads.py -- two corrected-world reads the 0.18 paper pass
needs, computed from the rebuilt (CS=2.0) artifacts with the verbatim
eread/stage11b machinery:

  E1  the PHYSICAL-ENVELOPE row: the photow3 joint read with the fpm
      axis restricted to <= 1.8 (indices 0..2), both laws, both seeds
      (the 0.17 text's "alpha = 0.80 at +32..+35" comparator).
  E2  the per-stratum width (sq) posteriors from the rebuilt 9I tables
      (the 0.17 text's "cleanest 0.00-0.01 / middle ~0.1 / worst 0.30"
      comparator), STD config, shared-fcomp combiner.

Run: py -X utf8 calcs/stage11e_paperreads.py -> data/stage11e_paperreads.txt
"""
import io, math, os, time
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
OUT = io.open('data/stage11e_paperreads.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()
P(f'stage11e paper reads -- {time.strftime("%Y-%m-%d %H:%M")}')

# ---- E1: PHYS row via the eread machinery ----
A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
FCOMP = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
fg, lp = pz['fh_grid'], pz['lnpi_host']
sup = lp > -1e8
gband = pz['conv_band']/0.30
GS = np.linspace(float(gband[0]), float(gband[1]), 25)
fhmin, fhmax = fg[sup].min(), fg[sup].max()
lnc = np.full(len(FCOMP), -1e9)
for gi in GS:
    fh_eq = FCOMP/gi
    m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
    cand = np.full(len(FCOMP), -1e9)
    cand[m] = np.interp(fh_eq[m], fg, lp)
    lnc = np.maximum(lnc, cand)

def refine(x, y):
    i = int(np.nanargmax(y)); v = x[i]
    if 0 < i < len(x)-1:
        c2, c1, _ = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2)
        if c2 < 0:
            v = -c1/(2*c2)
    return v

def read6(cb9):
    cbp = cb9 + lnc.reshape((1, 1, 1, 6, 1, 1, 1, 1, 1))
    m0 = np.nanmax(cbp)
    ex = np.exp(np.nan_to_num(cbp-m0, nan=-np.inf))
    lm = np.log(np.maximum(ex.sum(axis=(1, 2, 3, 4, 5, 6, 7, 8)),
                           1e-300)) + m0
    pf = ex.sum(axis=(0, 1, 2, 3, 4, 5, 7, 8))
    return refine(A_GRID, lm), float(lm.max()-lm[0]), pf/pf.sum()

P('\nE1  PHYS-envelope row (photow3 cubes, fpm axis restricted to <=1.8):')
for law in ('simple', 'BE'):
    for seed in (31, 101):
        c6 = np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')
        cb = c6 + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
        am, dn, pf = read6(cb[:, :, :, :, :, :, :3])
        P(f'  [{law} {seed}] PHYS: a_marg={am:.2f} dN={dn:+.1f} '
          f'P(fpm|<=1.8)={np.round(pf, 2).tolist()}')

# ---- E2: per-stratum sq posteriors from the rebuilt 9I tables ----
NC_STD = 6*4
NC_SHR = 2*3*2
SQV = [0.0, 0.1, 0.2, 0.3]
P('\nE2  per-stratum width posteriors P(sq) (rebuilt 9I STD, per-stratum'
  ' read at the 13-pt grid):')
for law in ('simple', 'BE'):
    for seed in (31, 101):
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz')
        zj = np.load(f'data/stage9j_tables_{seed}_{law}.npz')
        ALL = np.concatenate([zi['STD'], zj['STDX']], axis=0)
        LNPI = zi['LNPI']
        rows = []
        for q in range(4):
            # per-stratum posterior over sq: marginalize everything else
            # within the stratum (fcomp via LNPI, fpm free, shared cells)
            lnZ = np.full(4, -np.inf)
            for si in range(4):
                S = LNPI[:, None, None, None] + \
                    (logsumexp(ALL[:, q][:, :, :, :, :, si:si+1, :],
                               axis=(0, 3, 5, 6)) - math.log(6))
                lnZ[si] = logsumexp(S) - math.log(NC_SHR)
            w = np.exp(lnZ - logsumexp(lnZ))
            rows.append(f'Q{q+1}: ' + '/'.join(f'{x:.2f}' for x in w)
                        + f' (mode {SQV[int(np.argmax(w))]})')
        P(f'  [{law} {seed}] ' + '  '.join(rows))
P('\n(sq node values 0.0/0.1/0.2/0.3; posterior shares in that order)')

# ---- E4: clean-strata (M-DROP) read under the physical envelope ----
# (added 2026-10-18 for the 0.18 Table-4 bracketing row: the fpm axis of
# the rebuilt 9I/9J tables restricted to <= 1.8, shared-LNPI combiner,
# strata Q1-Q3; the operative clean-strata row uses the full axis.)
P('\nE4  clean-strata M-DROP under the physical envelope (fpm <= 1.8):')
def marg13_env(ALL, LNPI, strata, fsl, ncell):
    lnZ = np.zeros(13)
    for ai in range(13):
        S = LNPI[:, None, None, None].copy()
        for qi in strata:
            S = S + (logsumexp(ALL[ai, qi][:, :, fsl], axis=(2, 4))
                     - math.log(ncell))
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ
for law in ('simple', 'BE'):
    for seed in (31, 101):
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz')
        zj = np.load(f'data/stage9j_tables_{seed}_{law}.npz')
        ALL = np.concatenate([zi['STD'], zj['STDX']], axis=0)
        A13 = np.concatenate([zi['A_FINE'], np.arange(0.7, 1.21, 0.1)])
        for tag, fsl, nc in (('envelope fpm<=1.8', slice(0, 3), 3*4),
                             ('full axis (check)', slice(None), 6*4)):
            lnZ = marg13_env(ALL, zi['LNPI'], (0, 1, 2), fsl, nc)
            w = np.exp(lnZ - logsumexp(lnZ))
            am = float(np.sum(w*A13))
            i5 = int(np.argmin(np.abs(A13-0.5)))
            d05 = float(lnZ[i5] - lnZ[0])
            dn = float(lnZ.max() - lnZ[0])
            P(f'  [{law} {seed}] {tag}: a_marg={am:.3f} dN={dn:+.1f} '
              f'lnZ(0.5)-lnZ(0)={d05:+.1f}')

# ---- E3: per-stratum noise posteriors E[fpm] (rebuilt 9I tables) ----
FPMV = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])
P('\nE3  per-stratum E[f_pm] (rebuilt tables; fit-internal label '
  'unchanged):')
for law in ('simple', 'BE'):
    for seed in (31, 101):
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz')
        zj = np.load(f'data/stage9j_tables_{seed}_{law}.npz')
        ALL = np.concatenate([zi['STD'], zj['STDX']], axis=0)
        LNPI = zi['LNPI']
        rows = []
        for q in range(4):
            lnZ = np.full(6, -np.inf)
            for pi in range(6):
                S = LNPI[:, None, None, None] + \
                    (logsumexp(ALL[:, q][:, :, :, pi:pi+1, :, :, :],
                               axis=(0, 3, 5)) - math.log(4))
                lnZ[pi] = logsumexp(S) - math.log(NC_SHR)
            w = np.exp(lnZ - logsumexp(lnZ))
            rows.append(float(np.sum(w*FPMV)))
        P(f'  [{law} {seed}] E[f_pm] by quartile: '
          + ' '.join(f'Q{q+1}:{v:.2f}' for q, v in enumerate(rows)))
OUT.close()
