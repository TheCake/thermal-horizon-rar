# -*- coding: utf-8 -*-
"""dr4_t3b_sample.py: the candidate sample of a possible new DR4 test, frozen
by EDR3 source identifier before anything of DR4 is read for it.

It rebuilds, from the EDR3 wide-binary catalogue alone, the 27,026 pairs
counted on 2026-12-14 by calcs/dr4_road_counts.py (data/dr4_road_counts.txt,
section 4, row 'of these pass on DR4-size errors (forecast)'):

  * every cut of Paper 1's Table 1 except the precision cut, through the
    loader's own expression (dr4_t3_loader._arrays via
    dr4_road_counts.loader_mask(zero=True)): chance-alignment probability
    below 0.01; both parallaxes above 5 mas; parallax signal to noise above
    20 for both stars; parallaxes consistent within 3 sigma; projected
    separation 200 AU to 50 kAU; both stars 2.6 < M_G < 14.2;
  * fail the precision cut on EDR3 errors (Paper 1 kept those that pass:
    the 14,071 frozen pairs of data/dr4_t0_ids.csv, the pairs already read);
  * pass it on DR4-size errors: each star's four EDR3 proper-motion errors
    multiplied by the median DR4/EDR3 ratio of its EDR3 G-magnitude bin,
    then sigma_v = 4.74047/plx_mean * sqrt(sum of the four squared errors)
    below 0.03 km/s (dr4_road_counts.loader_mask(fac=...)).

The ratios are the 'ratio used (RA, Dec)' column of data/dr4_road_counts.txt
section 3, typed here to three decimals as printed there and checked against
that file at run time. They were measured on 2026-12-14 from the stars of
the 14,070 pairs already read; this script reads no DR4 file. The printed
ratios are rounded to three decimals, while the count of 2026-12-14 used the
unrounded medians: a pair within the rounding of the cut can fall either way.

The pairs already read: data/dr4_t0_ids.csv (14,071 pairs, EDR3 source_id1,
source_id2; the descriptive read and the stopped Test 3 used 14,070 of
them). As a further check, every identifier in the upload lists of the DR4
archive jobs (data/dr4_t3_jobs.json, field upload_file; only the upload
CSVs are opened, never a result file) is tested against the candidates.

No velocity, proper motion or radial velocity of any pair is read or
written; the output holds identifiers, positions in the cut space and the
proper-motion ERRORS the cut used.

Usage (repository root):
  py -X utf8 calcs/dr4_t3b_sample.py  -> data/dr4_t3b_sample_candidates.csv
                                         (refuses to overwrite)
"""
import csv
import datetime
import hashlib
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
from dr4_t3_loader import SBINS, CATALOGUE                    # noqa: E402

OUT = 'data/dr4_t3b_sample_candidates.csv'
IDS = 'data/dr4_t0_ids.csv'
JOBS = 'data/dr4_t3_jobs.json'
ROAD = 'data/dr4_road_counts.txt'
EXPECT = 27026
EXPECT_BINS = (19962, 4645, 2054, 365)
G_EDGES = RC.G_EDGES
# 'ratio used (RA, Dec)' of data/dr4_road_counts.txt section 3, per G bin
RATIO = ((0.263, 0.258), (0.280, 0.276), (0.291, 0.286), (0.276, 0.272),
         (0.242, 0.236), (0.257, 0.251), (0.335, 0.329), (0.351, 0.347),
         (0.357, 0.355), (0.360, 0.353), (0.360, 0.353), (0.360, 0.353),
         (0.360, 0.353))
CHECKS = []


def chk(name, ok, detail=''):
    CHECKS.append((name, bool(ok)))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f": {detail}" if detail
                                                     else ''), flush=True)


def ratios_in_road_file():
    t = io.open(ROAD, encoding='utf-8').read().split('\n')
    a = [i for i, s in enumerate(t) if 'ratio used (RA, Dec)' in s][0]
    out = []
    for s in t[a + 1:a + 1 + len(RATIO)]:
        tail = s.split('   ')
        pair = [x for x in tail if ',' in x and x.strip()[0].isdigit()][-1]
        ra, de = (float(v) for v in pair.split(','))
        out.append((ra, de))
    return tuple(out)


def main():
    from astropy.io import fits
    if os.path.exists(OUT):
        sys.exit(f"{OUT} exists; refusing to overwrite")
    print("dr4_t3b_sample.py: candidate pairs for a new DR4 test, from EDR3 "
          "only; no DR4 file is read.")
    road = ratios_in_road_file()
    chk("the typed ratios equal the 'ratio used' column of " + ROAD,
        road == RATIO)
    d = fits.open(CATALOGUE, memmap=False)[1].data
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)/1e3
    sid1 = np.asarray(d['source_id1'], dtype=np.int64)
    sid2 = np.asarray(d['source_id2'], dtype=np.int64)

    print("\nCOUNTS AT EACH CUT (inside 200 pc)")
    steps = RC.ladder_steps(d)
    for i, (nm, _) in enumerate(steps[:7]):
        print(f"  {nm:<52}{int(RC.conj(steps, i + 1).sum()):>10,}")
    noprec = RC.loader_mask(d, zero=True)
    ok = RC.loader_mask(d)
    assert np.array_equal(noprec, RC.conj(steps, 7))
    unread = noprec & ~ok
    print(f"  {'fail the precision cut on EDR3 errors':<52}"
          f"{int(unread.sum()):>10,}   (pass it: {int(ok.sum()):,}, "
          f"Paper 1's sample)")
    g = {i: np.asarray(d['phot_g_mean_mag' + i], dtype=np.float64)
         for i in '12'}
    kb = {i: np.digitize(g[i], G_EDGES[1:-1]) for i in '12'}
    use = {'pmra_error': np.array([r[0] for r in RATIO]),
           'pmdec_error': np.array([r[1] for r in RATIO])}
    fac = {a + i: use[a][kb[i]] for a in RC.ERR for i in '12'}
    ok4 = RC.loader_mask(d, fac=fac)
    sp = RC.sigv_of(d, fac=fac)
    assert np.array_equal(noprec & (sp < RC.CUT), ok4)
    cand = ok4 & ~ok
    nc = int(cand.sum())
    print(f"  {'of these pass on DR4-size errors (forecast)':<52}{nc:>10,}")
    bins = RC.by_sep(cand, s_kau)
    print("  by separation [kAU] " + ', '.join(
        f"{b[0]:g}-{b[1]:g}: {c}" for b, c in zip(SBINS, bins)))

    # ------------------------------------------------ the pairs already read
    ref = np.genfromtxt(IDS, delimiter=',', names=True, dtype=None,
                        encoding='utf-8')
    r1 = np.asarray(ref['source_id1'], dtype=np.int64)
    r2 = np.asarray(ref['source_id2'], dtype=np.int64)
    readpairs = set(zip(r1.tolist(), r2.tolist()))
    readstars = set(r1.tolist()) | set(r2.tolist())
    fro = set(zip(sid1[ok].tolist(), sid2[ok].tolist()))
    upload_ids = set()
    jobs = json.load(io.open(JOBS, encoding='utf-8'))
    files = sorted({j['upload_file'] for j in jobs if j.get('upload_file')})
    for f in files:
        with io.open(f, encoding='utf-8') as fh:
            rd = csv.DictReader(fh)
            if 'source_id' in rd.fieldnames:
                upload_ids |= {int(r['source_id']) for r in rd}

    c1, c2 = sid1[cand], sid2[cand]
    cpairs = list(zip(c1.tolist(), c2.tolist()))
    cstars = c1.tolist() + c2.tolist()

    print("\nCHECKS")
    chk(f"final count equals {EXPECT:,}", nc == EXPECT,
        f"{nc:,} (difference {nc - EXPECT:+d})")
    chk(f"per separation bin equals {EXPECT_BINS}", tuple(bins) == EXPECT_BINS,
        str(tuple(bins)))
    chk(f"{IDS} holds the {int(ok.sum()):,} pairs of Paper 1's sample",
        readpairs == fro and len(r1) == int(ok.sum()))
    n_p = sum(1 for p in cpairs if p in readpairs or p[::-1] in readpairs)
    chk("no candidate pair is among the pairs already read", n_p == 0,
        f"{n_p} pairs")
    cnt = {}
    for s in cstars:
        cnt[s] = cnt.get(s, 0) + 1
    dup = {s for s, c in cnt.items() if c > 1}
    n_dup_pairs = sum(1 for a, b in cpairs if a in dup or b in dup)
    chk("no star appears in two candidate pairs", not dup,
        f"{len(dup)} stars in {n_dup_pairs} pairs")
    shared = set(cstars) & readstars
    n_sh_pairs = sum(1 for a, b in cpairs if a in shared or b in shared)
    chk("no candidate star is a star of a pair already read", not shared,
        f"{len(shared)} stars in {n_sh_pairs} candidate pairs")
    upl = set(cstars) & upload_ids
    chk(f"no candidate star id in the {len(files)} upload lists of the DR4 "
        f"archive jobs ({len(upload_ids):,} ids)", not upl,
        f"{len(upl)} stars")
    beyond = int(np.count_nonzero(cand & (s_kau >= 6.0)))
    print(f"  pairs beyond 6 thousand AU: {beyond:,}")
    print("  per bin of the fits: " + ', '.join(
        f"{b[0]:g}-{b[1]:g} kAU {c:,}" for b, c in zip(SBINS, bins)))

    srt = sorted(cpairs)
    blob = ''.join(f"{a},{b}\n" for a, b in srt).encode('ascii')
    sha = hashlib.sha256(blob).hexdigest()
    print(f"\n  SHA-256 of the sorted identifier pairs (lines 'source_id1,"
          f"source_id2\\n' in catalogue order within a pair, sorted "
          f"numerically): {sha}")

    # ------------------------------------------------------------- write
    idx = np.nonzero(cand)[0]
    o = np.lexsort((sid2[idx], sid1[idx]))
    idx = idx[o]
    plx1 = np.asarray(d['parallax1'], dtype=np.float64)
    plx2 = np.asarray(d['parallax2'], dtype=np.float64)
    ep1 = np.asarray(d['parallax_error1'], dtype=np.float64)
    ep2 = np.asarray(d['parallax_error2'], dtype=np.float64)
    MG = {i: g[i] + 5*np.log10(np.maximum(np.asarray(d['parallax' + i],
                                                     dtype=np.float64),
                                          1e-6)) - 10 for i in '12'}
    sig_e = RC.sigv_of(d)
    cols = ['catalogue_row', 'source_id1', 'source_id2', 'sep_AU',
            'dist_pc_meanplx', 'parallax1', 'parallax2', 'parallax_error1',
            'parallax_error2', 'phot_g_mean_mag1', 'phot_g_mean_mag2',
            'M_G1', 'M_G2', 'R_chance_align', 'pmra_error1', 'pmdec_error1',
            'pmra_error2', 'pmdec_error2', 'sigv_edr3_kms',
            'sigv_dr4size_forecast_kms']
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%dT%H:%M:%SZ')
    with io.open(OUT, 'x', encoding='utf-8', newline='\n') as fh:
        fh.write(f"# written by calcs/dr4_t3b_sample.py on {stamp}; source "
                 f"{CATALOGUE} (EDR3, El-Badry, Rix and Heintz 2021)\n")
        fh.write("# cuts: R_chance_align<0.01; parallax1,2>5 mas; "
                 "parallax/error>20 both; |plx1-plx2|<3*hypot(errors); "
                 "200<sep_AU<50000; 2.6<M_G<14.2 both; sigv_edr3>=0.03 km/s "
                 "(not in Paper 1's 14,071); sigv with each star's EDR3 pm "
                 "errors times the G-bin DR4/EDR3 ratio of "
                 "data/dr4_road_counts.txt <0.03 km/s\n")
        fh.write(f"# excluded: the 14,071 pairs of {IDS} (already read); "
                 f"pairs: {nc}; sha256 of sorted 'id1,id2' lines: {sha}\n")
        fh.write("# no velocity, proper motion or radial velocity column; "
                 "pm errors in mas/yr, sigv in km/s\n")
        fh.write(','.join(cols) + '\n')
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
            fh.write(','.join(str(x) for x in v) + '\n')
    assert not any(c in ('pmra1', 'pmdec1', 'pmra2', 'pmdec2', 'pm1', 'pm2')
                   or 'radial_velocity' in c for c in cols)
    print(f"\n  wrote {OUT}: {len(idx):,} rows; velocity columns: none")
    print(f"  checks: {sum(c for _, c in CHECKS)} PASS, "
          f"{sum(not c for _, c in CHECKS)} FAIL")


if __name__ == '__main__':
    main()
