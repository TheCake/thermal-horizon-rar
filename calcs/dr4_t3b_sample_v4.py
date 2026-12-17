# -*- coding: utf-8 -*-
"""dr4_t3b_sample_v4.py: the candidate list of variant V4 of
calcs/dr4_t3b_sample_options.py (data/dr4_t3b_sample_options.txt): the cuts
of calcs/dr4_t3b_sample.py with the distance cut moved from 200 pc to 250 pc
(both parallaxes above 4 mas), everything else unchanged: the precision
statistic on forecast DR4-size errors below 0.03 km/s, the 14,071 pairs of
data/dr4_t0_ids.csv excluded. EDR3 only; no DR4 file is read; no velocity
of any pair is read or written.

The distance cut is moved by dr4_road_counts.loader_mask(far=250), which
multiplies parallaxes, parallax errors and proper-motion errors by 1.25 and
shifts magnitudes by 5 log10 1.25 inside the loader's expression: the
parallax cut lands at 4 mas and every other cut (signal to noise,
consistency, separation, absolute magnitude, precision statistic) where it
was. The ratio column of the forecast depends on the stars' true G.

Output: data/dr4_t3b_sample_candidates_v4.csv, the columns and number
formats of data/dr4_t3b_sample_candidates.csv (checked: every row of a
baseline pair is written byte for byte as in the baseline file).

Usage (repository root):
  py -X utf8 calcs/dr4_t3b_sample_v4.py -> data/dr4_t3b_sample_candidates_v4.csv
                                          (refuses to overwrite)
"""
import datetime
import hashlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
import dr4_road_counts as RC                                  # noqa: E402
import dr4_t3b_sample as S                                    # noqa: E402
from dr4_t3_loader import SBINS, CATALOGUE                    # noqa: E402

OUT = 'data/dr4_t3b_sample_candidates_v4.csv'
BASE = 'data/dr4_t3b_sample_candidates.csv'
FAR = 250.0
EXPECT = 38772
COLS = ['catalogue_row', 'source_id1', 'source_id2', 'sep_AU',
        'dist_pc_meanplx', 'parallax1', 'parallax2', 'parallax_error1',
        'parallax_error2', 'phot_g_mean_mag1', 'phot_g_mean_mag2',
        'M_G1', 'M_G2', 'R_chance_align', 'pmra_error1', 'pmdec_error1',
        'pmra_error2', 'pmdec_error2', 'sigv_edr3_kms',
        'sigv_dr4size_forecast_kms']


def main():
    from astropy.io import fits
    if os.path.exists(OUT):
        sys.exit(f"{OUT} exists; refusing to overwrite")
    print("dr4_t3b_sample_v4.py: variant V4 (4 mas), from EDR3 only; no DR4 "
          "file is read.")
    S.chk("the typed ratios equal the 'ratio used' column of " + S.ROAD,
          S.ratios_in_road_file() == S.RATIO)
    d = fits.open(CATALOGUE, memmap=False)[1].data
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)/1e3
    sid1 = np.asarray(d['source_id1'], dtype=np.int64)
    sid2 = np.asarray(d['source_id2'], dtype=np.int64)

    print("\nCOUNTS AT EACH CUT (both parallaxes above 4 mas)")
    steps = RC.ladder_steps(d, plx_min=1000.0/FAR)
    for i, (nm, _) in enumerate(steps[:7]):
        print(f"  {nm:<52}{int(RC.conj(steps, i + 1).sum()):>10,}")
    noprec = RC.loader_mask(d, far=FAR, zero=True)
    S.chk("the loader's mask without precision cut equals the written-out "
          "ladder at 4 mas", np.array_equal(noprec, RC.conj(steps, 7)))
    ok = RC.loader_mask(d)                      # Paper 1's 14,071 (5 mas)
    S.chk("Paper 1's pairs lie inside the 4 mas mask", not np.any(ok & ~noprec))
    print(f"  {'not among Paper 1s 14,071 (already read)':<52}"
          f"{int((noprec & ~ok).sum()):>10,}")
    g = {i: np.asarray(d['phot_g_mean_mag' + i], dtype=np.float64)
         for i in '12'}
    kb = {i: np.digitize(g[i], S.G_EDGES[1:-1]) for i in '12'}
    use = {'pmra_error': np.array([r[0] for r in S.RATIO]),
           'pmdec_error': np.array([r[1] for r in S.RATIO])}
    fac = {a + i: use[a][kb[i]] for a in RC.ERR for i in '12'}
    sp = RC.sigv_of(d, fac=fac)
    ok4 = RC.loader_mask(d, far=FAR, fac=fac)
    S.chk("the loader's mask on forecast errors equals the cut on the "
          "forecast statistic", np.array_equal(noprec & (sp < RC.CUT), ok4))
    cand = ok4 & ~ok
    nc = int(cand.sum())
    print(f"  {'pass the precision cut on DR4-size errors':<52}{nc:>10,}")
    bins = RC.by_sep(cand, s_kau)
    print("  by separation [kAU] " + ', '.join(
        f"{b[0]:g}-{b[1]:g}: {c:,}" for b, c in zip(SBINS, bins)))
    print(f"  beyond 6 thousand AU: {int(np.count_nonzero(cand & (s_kau >= 6))):,}")

    # pairs already read, upload lists
    ref = np.genfromtxt(S.IDS, delimiter=',', names=True, dtype=None,
                        encoding='utf-8')
    r1 = np.asarray(ref['source_id1'], dtype=np.int64)
    r2 = np.asarray(ref['source_id2'], dtype=np.int64)
    readpairs = set(zip(r1.tolist(), r2.tolist()))
    readstars = set(r1.tolist()) | set(r2.tolist())
    import csv
    import json
    upload = set()
    jobs = json.load(io.open(S.JOBS, encoding='utf-8'))
    files = sorted({j['upload_file'] for j in jobs if j.get('upload_file')})
    for f in files:
        with io.open(f, encoding='utf-8') as fh:
            rd = csv.DictReader(fh)
            if 'source_id' in rd.fieldnames:
                upload |= {int(r['source_id']) for r in rd}
    c1, c2 = sid1[cand], sid2[cand]
    cpairs = list(zip(c1.tolist(), c2.tolist()))
    cstars = c1.tolist() + c2.tolist()

    print("\nCHECKS")
    S.chk(f"final count equals {EXPECT:,}", nc == EXPECT,
          f"{nc:,} (difference {nc - EXPECT:+d})")
    S.chk(f"{S.IDS} holds Paper 1's pairs",
          readpairs == set(zip(sid1[ok].tolist(), sid2[ok].tolist())))
    n_p = sum(1 for p in cpairs if p in readpairs or p[::-1] in readpairs)
    S.chk("no candidate pair is among the pairs already read", n_p == 0,
          f"{n_p} pairs")
    sh = set(cstars) & readstars
    S.chk("no candidate star is a star of a pair already read", not sh,
          f"{len(sh)} stars")
    up = set(cstars) & upload
    S.chk(f"no candidate star in the {len(files)} upload lists of the DR4 "
          f"jobs ({len(upload):,} ids)", not up, f"{len(up)} stars")
    cnt = {}
    for s in cstars:
        cnt[s] = cnt.get(s, 0) + 1
    dup = [s for s, c in cnt.items() if c > 1]
    S.chk("no star appears in two candidate pairs", not dup,
          f"{len(dup)} stars")

    # the baseline list inside V4
    with io.open(BASE, encoding='utf-8') as fh:
        blines = [ln for ln in fh if not ln.startswith('#')]
    bhead, brows = blines[0], blines[1:]
    S.chk("the column order equals the baseline file's",
          bhead.rstrip('\n').split(',') == COLS)
    brow_idx = np.array([int(ln.split(',', 1)[0]) for ln in brows])
    inb = np.zeros(len(d), dtype=bool)
    inb[brow_idx] = True
    nb_in = int(np.count_nonzero(inb & cand))
    S.chk(f"every pair of the baseline list ({len(brows):,}) is in V4",
          nb_in == len(brows), f"{nb_in:,} in V4")
    print(f"  pairs new in V4: {int(np.count_nonzero(cand & ~inb)):,}")

    srt = sorted(cpairs)
    sha = hashlib.sha256(''.join(f"{a},{b}\n" for a, b in srt)
                         .encode('ascii')).hexdigest()
    print(f"\n  SHA-256 of the sorted identifier pairs (lines 'source_id1,"
          f"source_id2\\n', catalogue order within a pair, sorted "
          f"numerically): {sha}")

    plx1 = np.asarray(d['parallax1'], dtype=np.float64)
    plx2 = np.asarray(d['parallax2'], dtype=np.float64)
    dist = 2000.0/(plx1 + plx2)
    for nm, m in (('baseline', inb), ('V4', cand)):
        print(f"  distance [pc], {nm}: median {np.median(dist[m]):.1f}, 90th "
              f"percentile {np.percentile(dist[m], 90):.1f}, largest "
              f"{dist[m].max():.1f}")

    # write, formats of calcs/dr4_t3b_sample.py
    idx = np.nonzero(cand)[0]
    idx = idx[np.lexsort((sid2[idx], sid1[idx]))]
    ep1 = np.asarray(d['parallax_error1'], dtype=np.float64)
    ep2 = np.asarray(d['parallax_error2'], dtype=np.float64)
    MG = {i: g[i] + 5*np.log10(np.maximum(np.asarray(d['parallax' + i],
                                                     dtype=np.float64),
                                          1e-6)) - 10 for i in '12'}
    sig_e = RC.sigv_of(d)
    lines = {}
    for k in idx:
        v = [int(k), int(sid1[k]), int(sid2[k]),
             f"{float(d['sep_AU'][k]):.3f}",
             f"{2000.0/(plx1[k] + plx2[k]):.3f}",
             f"{plx1[k]:.5f}", f"{plx2[k]:.5f}", f"{ep1[k]:.5f}",
             f"{ep2[k]:.5f}", f"{g['1'][k]:.5f}",
             f"{g['2'][k]:.5f}", f"{MG['1'][k]:.4f}",
             f"{MG['2'][k]:.4f}",
             f"{float(d['R_chance_align'][k]):.6g}",
             f"{float(d['pmra_error1'][k]):.6g}",
             f"{float(d['pmdec_error1'][k]):.6g}",
             f"{float(d['pmra_error2'][k]):.6g}",
             f"{float(d['pmdec_error2'][k]):.6g}",
             f"{sig_e[k]:.6f}", f"{sp[k]:.6f}"]
        lines[int(k)] = ','.join(str(x) for x in v) + '\n'
    same = all(lines[int(ln.split(',', 1)[0])] == ln for ln in brows)
    S.chk("every baseline row is written byte for byte as in the baseline "
          "file", same)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%dT%H:%M:%SZ')
    with io.open(OUT, 'x', encoding='utf-8', newline='\n') as fh:
        fh.write(f"# written by calcs/dr4_t3b_sample_v4.py on {stamp}; source "
                 f"{CATALOGUE} (EDR3, El-Badry, Rix and Heintz 2021); variant "
                 f"V4 of data/dr4_t3b_sample_options.txt\n")
        fh.write("# cuts: R_chance_align<0.01; parallax1,2>4 mas (250 pc; the "
                 "baseline list has 5 mas); parallax/error>20 both; "
                 "|plx1-plx2|<3*hypot(errors); 200<sep_AU<50000; 2.6<M_G<14.2 "
                 "both; not in Paper 1's 14,071; sigv with each star's EDR3 pm "
                 "errors times the G-bin DR4/EDR3 ratio of "
                 "data/dr4_road_counts.txt <0.03 km/s\n")
        fh.write(f"# excluded: the 14,071 pairs of {S.IDS} (already read); "
                 f"pairs: {nc}; sha256 of sorted 'id1,id2' lines: {sha}\n")
        fh.write("# no velocity, proper motion or radial velocity column; "
                 "pm errors in mas/yr, sigv in km/s\n")
        fh.write(','.join(COLS) + '\n')
        for k in idx:
            fh.write(lines[int(k)])
    print(f"\n  wrote {OUT}: {len(idx):,} rows; velocity columns: none")
    print(f"  checks: {sum(c for _, c in S.CHECKS)} PASS, "
          f"{sum(not c for _, c in S.CHECKS)} FAIL")


if __name__ == '__main__':
    main()
