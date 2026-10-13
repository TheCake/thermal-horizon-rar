# -*- coding: utf-8 -*-
"""stage11c_armread.py -- the R5 arm read against the A7 bars
(PREREG-FIX2223.md). Marginal machinery lifted BIT-VERBATIM from
calcs/stage7jz5_eread.py (read6 + the LANDED-CONV anchor); applied to
the fixa/fixb/fixn arm cubes and, for the comparator row, to the
rebuilt sky cubes.

A7 bars:
  fixa/fixn (null arms, truth fpm = 1.0): alpha_marg <= 0.1 AND the B5
    comparator -- arm P(fpm=3.0) <= 0.10 -> the sky's pinning is REAL;
    >= 0.5 -> MECHANICAL; between -> UNRESOLVED-CARRIED.
  fixb (truth alpha = 0.74): recovered alpha_marg = 0.74 +/- 0.25.

Run: py -X utf8 calcs/stage11c_armread.py -> data/stage11c_armread.txt
"""
import io, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
OUT = io.open('data/stage11c_armread.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s); OUT.write(str(s) + '\n'); OUT.flush()

P(f'stage11c R5 arm read -- {time.strftime("%Y-%m-%d %H:%M")}')

A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
FCOMP = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
FPM6 = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])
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
P(f'operative anchor (LANDED-CONV): {np.round(lnc, 2).tolist()}')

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

def row(path):
    c6 = np.load(path)
    cb9 = c6 + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
    return read6(cb9)

P('')
P('ARM rows (operative anchor, extended grid):')
fails = []
res = {}
# A8 cond-12: duplicate-injection abort -- two ARMTAGs with identical
# cube bytes are ONE arm (the fixa/fixn lesson: at alpha=0 the law tag
# is vacuous).
import hashlib as _hl
_seen = {}
TAGS = ['fixa', 'fixb', 'fixn'] + (
    ['fixd'] if os.path.exists(
        'data/stage7j_cube_fullarmw_photow3_fixd_31_simple.npy') else [])
for tag in TAGS:
    for law in ('simple', 'BE'):
        p = f'data/stage7j_cube_fullarmw_photow3_{tag}_31_{law}.npy'
        if not os.path.exists(p):
            continue
        h = _hl.sha256(open(p, 'rb').read()).hexdigest()
        if h in _seen:
            P(f'  [{tag} {law}] VOID -- byte-identical to {_seen[h]} '
              f'(duplicate injection; not counted)')
        _seen[h] = f'{tag} {law}'
for tag in [t for t in TAGS if t != 'fixn']:
    for seed in (31, 101):
        for law in ('simple', 'BE'):
            p = f'data/stage7j_cube_fullarmw_photow3_{tag}_{seed}_{law}.npy'
            if not os.path.exists(p):
                continue
            am, dn, pf = row(p)
            res[(tag, seed, law)] = (am, dn, float(pf[-1]))
            P(f'  [{tag} {seed} {law}] a_marg={am:.2f} dN={dn:+.1f} '
              f'P(fpm)={np.round(pf, 2).tolist()}  P(fpm=3.0)={pf[-1]:.3f}')

P('')
P('SKY comparator rows (rebuilt cubes, same machinery):')
sky3 = {}
for law in ('simple', 'BE'):
    for seed in (31, 101):
        p = f'data/stage7j_cube_full_photow3_{seed}_{law}.npy'
        if not os.path.exists(p):
            P(f'  [sky {law} {seed}] cube absent (rebuild in flight) '
              f'-- comparator deferred')
            continue
        am, dn, pf = row(p)
        sky3[(law, seed)] = float(pf[-1])
        P(f'  [sky {law} {seed}] a_marg={am:.2f} dN={dn:+.1f} '
          f'P(fpm=3.0)={pf[-1]:.3f}')
if not sky3:
    sky3 = {('n/a', 0): float('nan')}

P('')
P('A7/A8 BARS (fixn VOID per A8; fixd = the decisive truth-1.8 null):')
null_tags = [t for t in ('fixa', 'fixd') if any(k[0] == t for k in res)]
for tag in null_tags:
    cells = [v for k, v in res.items() if k[0] == tag]
    amx = max(v[0] for v in cells)
    p3x = max(v[2] for v in cells)
    ok_a = amx <= 0.1
    P(f'  {tag}: null alpha bar (<= 0.1): max a_marg = {amx:.2f} -> '
      f'{"PASS" if ok_a else "FAIL"}')
    if not ok_a: fails.append(tag + '-alpha')
    cell = ('SKY-PINNING-REAL' if p3x <= 0.10 else
            'MECHANICAL' if p3x >= 0.5 else 'UNRESOLVED-CARRIED')
    P(f'  {tag}: B5 comparator max P(fpm=3.0) = {p3x:.3f} -> {cell}')
amb = res[('fixb', 31, 'simple')][0]
okb = abs(amb - 0.74) <= 0.25
P(f'  fixb: truth 0.74 recovered as {amb:.2f} (simple row) -> '
  f'{"PASS" if okb else "FAIL"} (+/- 0.25)')
if not okb: fails.append('fixb')
P('')
P(f'R5: {"BARS MET" if not fails else "FAILED: " + str(fails)}; '
  f'sky P(fpm=3.0) range '
  f'{min(sky3.values()):.2f}-{max(sky3.values()):.2f}')
OUT.close()
