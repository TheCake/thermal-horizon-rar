# -*- coding: utf-8 -*-
"""dr4_t3b_sample_options.py: counts and a rough information proxy for wider
versions of the candidate sample of calcs/dr4_t3b_sample.py. No candidate
list is written; no DR4 file is read; no velocity of any pair is read.

Variants (all with every other cut of Paper 1's Table 1, through the
loader's expression, and the 14,071 pairs of data/dr4_t0_ids.csv excluded):
  V0  precision statistic on forecast DR4-size errors below 0.03 km/s,
      parallaxes above 5 mas (the list of dr4_t3b_sample.py, 27,007 pairs)
  V1  0.035 km/s;  V2  0.04 km/s;  V3  0.05 km/s   (5 mas)
  V4  0.03 km/s, parallaxes above 4 mas (250 pc)
  V5  0.04 km/s, 4 mas
  V6  no precision cut, 5 mas (ceiling);  V6b  no precision cut, 4 mas

sigma_v = the ladder's precision statistic, 4.74047/plx_mean *
sqrt(sum of the four squared proper-motion errors) [km/s], each error
multiplied by the DR4/EDR3 ratio of the star's G bin (the same typed ratios
as dr4_t3b_sample.py). It is the error of the pair's relative tangential
velocity in quadrature over both axes (the loader's per-axis error is it
over sqrt 2).
v_c = 0.9417*sqrt(Mtot/s_kAU) km/s, the circular-speed scale of the loader
(dr4_t3_loader.py L150 and L187, Mtot from its mass-magnitude table MG_T,
MS_T, s in kAU).
Proxy I = sum over pairs beyond 2 kAU (and, beside it, beyond 6 kAU) of
1/(1 + (sigma_v/(0.15 v_c))^2).

The 4 mas variants: the distance cut is moved by dr4_road_counts.loader_mask
(far=250), which leaves every other cut where it is; the precision statistic
is unchanged by that transformation, so it is taken on the true values.
The error ratios depend on G only; at 4 mas more stars fall in the G bins
that were not measured (G > 17, given the 16-17 ratio): their share is
printed per variant.

Usage (repository root):
  py -X utf8 calcs/dr4_t3b_sample_options.py -> data/dr4_t3b_sample_options.txt
"""
import csv
import io
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
import dr4_road_counts as RC                                  # noqa: E402
import dr4_t3b_sample as S                                    # noqa: E402
from dr4_t3_loader import SBINS, CATALOGUE, MG_T, MS_T        # noqa: E402

OUT = 'data/dr4_t3b_sample_options.txt'
L_ = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def main():
    from astropy.io import fits
    if os.path.exists(OUT):
        sys.exit(f"{OUT} exists; refusing to overwrite")
    P("dr4_t3b_sample_options.py: counts and an information proxy for wider "
      "candidate samples. EDR3 only; no DR4 file read; no list written.")
    assert S.ratios_in_road_file() == S.RATIO
    d = fits.open(CATALOGUE, memmap=False)[1].data
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)/1e3
    sid1 = np.asarray(d['source_id1'], dtype=np.int64)
    sid2 = np.asarray(d['source_id2'], dtype=np.int64)
    g = {i: np.asarray(d['phot_g_mean_mag' + i], dtype=np.float64)
         for i in '12'}
    kb = {i: np.digitize(g[i], RC.G_EDGES[1:-1]) for i in '12'}
    use = {'pmra_error': np.array([r[0] for r in S.RATIO]),
           'pmdec_error': np.array([r[1] for r in S.RATIO])}
    fac = {a + i: use[a][kb[i]] for a in RC.ERR for i in '12'}
    nmeas = int(np.searchsorted(RC.G_EDGES, 17))   # bins below G 17
    unm = (kb['1'] >= nmeas) | (kb['2'] >= nmeas)
    sp = RC.sigv_of(d, fac=fac)
    plx1 = np.asarray(d['parallax1'], dtype=np.float64)
    plx2 = np.asarray(d['parallax2'], dtype=np.float64)
    with np.errstate(all='ignore'):
        MG1 = g['1'] + 5*np.log10(np.maximum(plx1, 1e-6)) - 10
        MG2 = g['2'] + 5*np.log10(np.maximum(plx2, 1e-6)) - 10
        Mtot = np.interp(MG1, MG_T, MS_T) + np.interp(MG2, MG_T, MS_T)
        vc = 0.9417*np.sqrt(Mtot/s_kau)
        x = sp/vc

    ok = RC.loader_mask(d)                       # Paper 1's 14,071
    nop5 = RC.loader_mask(d, zero=True)
    nop4 = RC.loader_mask(d, far=250.0, zero=True)
    # identity: the 0.03 cut through the loader equals the cut on sp
    assert np.array_equal(nop5 & (sp < 0.03), RC.loader_mask(d, fac=fac))
    assert np.array_equal(nop4 & (sp < 0.03),
                          RC.loader_mask(d, far=250.0, fac=fac))
    assert not np.any(ok & ~nop4)

    ref = np.genfromtxt(S.IDS, delimiter=',', names=True, dtype=None,
                        encoding='utf-8')
    r1 = np.asarray(ref['source_id1'], dtype=np.int64)
    r2 = np.asarray(ref['source_id2'], dtype=np.int64)
    assert set(zip(r1.tolist(), r2.tolist())) == \
        set(zip(sid1[ok].tolist(), sid2[ok].tolist()))
    readpairs = set(zip(r1.tolist(), r2.tolist()))
    readstars = set(r1.tolist()) | set(r2.tolist())
    upload = set()
    jobs = json.load(io.open(S.JOBS, encoding='utf-8'))
    for f in sorted({j['upload_file'] for j in jobs if j.get('upload_file')}):
        with io.open(f, encoding='utf-8') as fh:
            rd = csv.DictReader(fh)
            if 'source_id' in rd.fieldnames:
                upload |= {int(r['source_id']) for r in rd}

    V = [('V0', '0.03 km/s, 5 mas (baseline)', nop5 & (sp < 0.03),
          'none (Table 1 cuts as in Paper 1, errors forecast)'),
         ('V1', '0.035 km/s, 5 mas', nop5 & (sp < 0.035),
          'precision cut of Table 1 (0.03 km/s)'),
         ('V2', '0.04 km/s, 5 mas', nop5 & (sp < 0.04),
          'precision cut of Table 1 (0.03 km/s)'),
         ('V3', '0.05 km/s, 5 mas', nop5 & (sp < 0.05),
          'precision cut of Table 1 (0.03 km/s)'),
         ('V4', '0.03 km/s, 4 mas', nop4 & (sp < 0.03),
          'distance cut of Table 1 (200 pc)'),
         ('V5', '0.04 km/s, 4 mas', nop4 & (sp < 0.04),
          'precision cut (0.03 km/s) and distance cut (200 pc)'),
         ('V6', 'no precision cut, 5 mas (ceiling)', nop5.copy(),
          'precision cut dropped'),
         ('V6b', 'no precision cut, 4 mas (ceiling)', nop4.copy(),
          'precision cut dropped and distance cut (200 pc)')]
    w2 = s_kau >= 2.0
    w6 = s_kau >= 6.0
    base = None
    rows = []
    for code, label, m, touches in V:
        m = m & ~ok
        n = int(m.sum())
        bins = RC.by_sep(m, s_kau)
        ip = 1.0/(1.0 + (sp/(0.15*vc))**2)
        I2 = float(np.sum(ip[m & w2]))
        I6 = float(np.sum(ip[m & w6]))
        if base is None:
            base = (I2, I6)
        c1, c2 = sid1[m].tolist(), sid2[m].tolist()
        npair_read = sum(1 for p in zip(c1, c2)
                         if p in readpairs or p[::-1] in readpairs)
        st = c1 + c2
        cnt = {}
        for s in st:
            cnt[s] = cnt.get(s, 0) + 1
        dup = [s for s, c in cnt.items() if c > 1]
        sh_read = len(set(st) & readstars)
        sh_up = len(set(st) & upload)
        P()
        P(f"{code}  {label}: {n:,} pairs; touches: {touches}")
        P("  per bin [kAU] " + ', '.join(f"{b[0]:g}-{b[1]:g}: {c:,}"
                                         for b, c in zip(SBINS, bins)))
        for b in SBINS:
            mm = m & (s_kau >= b[0]) & (s_kau < b[1])
            if mm.sum() == 0:
                continue
            q = np.percentile(sp[mm], (16, 50, 84))
            r = np.percentile(x[mm], (16, 50, 84))
            P(f"    {b[0]:g}-{b[1]:g} kAU: sigma_v 16/50/84 = "
              f"{q[0]:.4f} / {q[1]:.4f} / {q[2]:.4f} km/s; sigma_v/v_c = "
              f"{r[0]:.3f} / {r[1]:.3f} / {r[2]:.3f}")
        q6 = np.percentile(sp[m & w6], 50)
        P(f"  median sigma_v beyond 6 kAU: {q6:.4f} km/s")
        P(f"  proxy beyond 2 kAU {I2:.1f} (x{I2/base[0]:.3f} of V0); beyond "
          f"6 kAU {I6:.1f} (x{I6/base[1]:.3f} of V0)")
        P(f"  pairs with a star in a G bin not measured (G > 17): "
          f"{int((m & unm).sum()):,}")
        ck = npair_read == 0 and sh_read == 0 and sh_up == 0
        P(f"  {'PASS' if ck else 'FAIL'}  overlap with the pairs already "
          f"read: {npair_read} pairs, {sh_read} stars; candidate stars in the "
          f"upload lists of the DR4 jobs: {sh_up}")
        P(f"  stars shared between pairs of the variant: {len(dup)} stars "
          f"in {sum(1 for a, b in zip(c1, c2) if cnt[a] > 1 or cnt[b] > 1)}"
          f" pairs")
        rows.append((code, n, bins, q6, I2/base[0], I6/base[1]))
    assert rows[0][1] == 27007
    P()
    P("SUMMARY  variant, total, 2-6 / 6-20 / 20-50 kAU, median sigma_v "
      "beyond 6 kAU, proxy ratio beyond 2 / beyond 6 kAU")
    for code, n, bins, q6, a, b in rows:
        P(f"  {code:<4}{n:>8,}  {bins[1]:>6,} {bins[2]:>6,} {bins[3]:>5,}"
          f"  {q6:.4f}  {a:.3f}  {b:.3f}")
    with io.open(OUT, 'x', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(L_) + '\n')


if __name__ == '__main__':
    main()
