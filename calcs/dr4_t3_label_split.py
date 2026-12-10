"""The split of the kinematics by companion label announced in DR4.md
9A.5 and 9B item 6 ("reported as planned and carries no cell"), on the
kept pairs of the descriptive read (dated addition of 2026-12-08 to
PREREG-DR4-T3T4.md). No model, no fit. Test 3 has stopped: no letter
fires and no credence moves.

    py -X utf8 calcs/dr4_t3_label_split.py <output path>

Environment of the pull, as for the reader (T3_MATCH=src T3_VEL=pull
T3_PULLDIR=...). A pair is "flagged" if the astrometry_origin of at least
one counterpart (pull A, from gaia_source) begins with nss_, that is, the
release adopted a non-single-star solution for that star. The velocities
are the loader's scaled velocities: DR4 (pull B, single-star astrometry of
all_source_astrometry for every star, flagged or not) and EDR3 for the
same pairs, each with T3_ROT unset and set to 1. Printed:

  A  flagged pairs by separation bin, all kept pairs and quality
     quartiles 1 to 3, with the shares by solution type;
  B  median scaled velocity of flagged and unflagged pairs by separation
     bin (velocities with T3_ROT=1);
  C  the ratio of medians 6-30 kAU over 0.2-2 kAU with its 68% interval
     (definition and bootstrap of calcs/dr4_t3_rot_ratio.py; a fresh
     generator with seed 11 for every row) for all, unflagged and flagged
     pairs.

Checks (exit 1 if one fails, after writing the output):
  1 the two DR4 loads keep the same pairs; the EDR3 load holds them all;
  2 the counterparts recorded here give the error columns the build used;
  3 label counts over the components and flagged pairs by solution type
    equal those of data/dr4_t3_quart_comp.txt;
  4 row "all kept pairs" of table C on the DR4 velocities equals
    data/dr4_t3_rot_ratio.txt;
  5 the EDR3 load (all 14,071 pairs) gives the two values of
    data/stage4qb_rotation.txt.
"""
import io
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4_t3_build as BLD  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

REF_LABELS = {'all_source_astrometry': 26518, 'gaia_source_environment': 108,
              'nss_acceleration_astro': 910, 'nss_multiple_orbits': 152,
              'nss_two_body_orbit': 452}
REF_PAIRS = {'nss_acceleration_astro': 885, 'nss_multiple_orbits': 152,
             'nss_two_body_orbit': 444}
REF_RATIO = ('1.0521 (1.0300-1.0868)', '1.0467 (1.0198-1.0665)')
REF_EDR3 = ('1.0784 (1.0537-1.1012)', '1.0600 (1.0368-1.0844)')
BINS = [(0.2, 2), (2, 6), (6, 20), (20, 50), (6, 30)]
L_ = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def load(source, d, rot):
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    real_out = sys.stdout
    sys.stdout = io.StringIO()            # the build's lines: not repeated
    try:
        return LDR.t3_load(source, 'table' if source == 'dr4' else 'scale:1',
                           d=d)
    finally:
        sys.stdout = real_out
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


def ratio(v, a, w, n=400):
    """median(v[w])/median(v[a]) and its 16/84 percent bootstrap bounds;
    a fresh generator with seed 11 for every call"""
    rng = np.random.default_rng(11)
    va, vw = v[a], v[w]
    if len(va) == 0 or len(vw) == 0:
        return float('nan'), 'no pairs'
    r = [np.median(rng.choice(vw, len(vw)))/np.median(rng.choice(va, len(va)))
         for _ in range(n)]
    lo, hi = np.percentile(r, [16, 84])
    return (float(np.median(vw)/np.median(va)),
            f"{np.median(vw)/np.median(va):.4f} ({lo:.4f}-{hi:.4f})")


def ratio_pair(v0, v1, a, w, n=400):
    """the two strings of calcs/dr4_t3_rot_ratio.py for one row: one
    generator with seed 11, the draws for v0 first, then for v1"""
    rng = np.random.default_rng(11)
    out = []
    for v in (v0, v1):
        r = [np.median(rng.choice(v[w], len(v[w])))
             / np.median(rng.choice(v[a], len(v[a]))) for _ in range(n)]
        lo, hi = np.percentile(r, [16, 84])
        out.append(f"{np.median(v[w])/np.median(v[a]):.4f} "
                   f"({lo:.4f}-{hi:.4f})")
    return tuple(out)


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    outpath = sys.argv[1]
    from astropy.io import fits
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data

    rec = {}
    match0 = BLD.match

    def match_rec(up, A, *a, **k):
        M = match0(up, A, *a, **k)
        rec['M'], rec['A'] = M, A
        return M
    BLD.match = match_rec
    try:
        D0 = load('dr4', d, False)
    finally:
        BLD.match = match0
    D1 = load('dr4', d, True)
    E0, E1 = load('edr3', d, False), load('edr3', d, True)
    checks = []

    P("Split of the kinematics by companion label (DR4.md 9A.5, 9B item 6), "
      + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()))
    P("DESCRIPTIVE READ (dated addition of 2026-12-08 to PREREG-DR4-T3T4.md): "
      "Test 3 has stopped under its lost-pair rule and contributes 0; no "
      "letter fires and no credence moves. The split carries no cell.")
    P("archive jobs of the pulls: data/dr4_t3_jobs.json")
    if not D0.get('has_vel'):
        P("no velocities (pull B absent): nothing to split")
        P("checks of this script: FAIL")
        io.open(outpath, 'w', encoding='utf-8', newline='\n').write(
            '\n'.join(L_) + '\n')
        return 1

    ok = D0['ok']
    n = int(ok.sum())
    rows_k = np.nonzero(ok)[0]
    rows_e = np.nonzero(E0['ok'])[0]
    pe = np.searchsorted(rows_e, rows_k)
    c1 = (np.array_equal(D0['ok'], D1['ok'])
          and np.array_equal(D0['s_d'], D1['s_d'])
          and np.array_equal(E0['ok'], E1['ok'])
          and bool(np.all(pe < len(rows_e)))
          and np.array_equal(rows_e[np.minimum(pe, len(rows_e) - 1)], rows_k)
          and np.array_equal(E0['s_d'][pe], D0['s_d']))
    checks.append(('the two DR4 loads keep the same pairs and the EDR3 load '
                   'holds them all with the same separations', c1))
    s = D0['s_d']
    vel = {'DR4 uncorrected': D0['vt_d'], 'DR4 corrected': D1['vt_d'],
           'EDR3 uncorrected': E0['vt_d'][pe], 'EDR3 corrected': E1['vt_d'][pe]}
    QM = LDR.t3_strata(D0)['qmasks']
    clean = QM[0] | QM[1] | QM[2]

    # labels of the two counterparts of every kept pair
    M, A = rec.get('M'), rec.get('A')
    idx = np.nonzero(BLD.frozen(d))[0]
    pos = np.searchsorted(idx, rows_k)
    assert M is not None and np.array_equal(idx[pos], rows_k)
    cp1, cp2 = M['cp'][2*pos], M['cp'][2*pos + 1]
    c2 = all(np.array_equal(D0['rows'][nm + c][rows_k],
                            np.asarray(A[nm])[cc], equal_nan=True)
             for nm in ('pmra_error', 'pmdec_error')
             for c, cc in (('1', cp1), ('2', cp2)))
    checks.append(('counterparts recorded here give the error columns the '
                   'build used', c2))
    vm = np.ma.asarray(A['astrometry_origin'])
    lab = np.where(np.ma.getmaskarray(vm), 'null',
                   np.asarray(vm.data).astype(str))
    l1, l2 = lab[cp1], lab[cp2]
    vals, cts = np.unique(np.concatenate([l1, l2]), return_counts=True)
    got = {str(v): int(c) for v, c in zip(vals, cts)}
    nss = sorted(v for v in got if v.startswith('nss_'))
    f1 = np.char.startswith(l1, 'nss_')
    f2 = np.char.startswith(l2, 'nss_')
    flag = f1 | f2
    by = {v: (l1 == v) | (l2 == v) for v in nss}
    gotp = {v: int(by[v].sum()) for v in nss}
    c3 = got == REF_LABELS and gotp == REF_PAIRS
    checks.append(('label counts over the components and flagged pairs by '
                   'solution type equal data/dr4_t3_quart_comp.txt', c3))
    P()
    P(f"kept pairs {n}; labels over the {2*n} components: {got}")
    P(f"flagged pairs (at least one component with an nss_ label): "
      f"{int(flag.sum())} ({flag.mean():.4f}); both components flagged: "
      f"{int((f1 & f2).sum())}; by solution type {gotp}")

    def sel(b):
        return (s >= b[0]) & (s < b[1])

    P()
    P("A. FLAGGED PAIRS BY SEPARATION BIN (kAU): pairs, flagged, share; then "
      "the share by solution type")
    for name, g in (('all kept pairs', np.ones(n, bool)),
                    ('quartiles 1 to 3', clean), ('quartile 4', QM[3])):
        P(f"  {name}")
        for b in BINS:
            m = g & sel(b)
            k = int(m.sum())
            parts = '; '.join(
                f"{v[4:]} {int((m & by[v]).sum())} "
                f"({(m & by[v]).sum()/k if k else float('nan'):.4f})"
                for v in nss)
            P(f"    {b[0]:>4}-{b[1]:<3} {k:>6} {int((m & flag).sum()):>5} "
              f"{(m & flag).sum()/k if k else float('nan'):.4f} | {parts}")

    P()
    P("B. MEDIAN SCALED VELOCITY, velocities with T3_ROT=1: unflagged "
      "(pairs, median), flagged (pairs, median), flagged over unflagged")
    for vn in ('DR4 corrected', 'EDR3 corrected'):
        v = vel[vn]
        P(f"  {vn}")
        for b in BINS:
            u, f = sel(b) & ~flag, sel(b) & flag
            mu = np.median(v[u]) if u.any() else float('nan')
            mf = np.median(v[f]) if f.any() else float('nan')
            P(f"    {b[0]:>4}-{b[1]:<3} {int(u.sum()):>6} {mu:.4f} | "
              f"{int(f.sum()):>5} {mf:.4f} | {mf/mu:.4f}")

    P()
    P("C. RATIO OF MEDIANS 6-30 kAU OVER 0.2-2 kAU (68% interval, 400 "
      "resamples, seed 11 for every row): pairs at 0.2-2, pairs at 6-30 | "
      "ratio per velocity set")
    a0, w0 = sel((0.2, 2)), sel((6, 30))
    groups = [('all kept pairs', np.ones(n, bool)), ('unflagged', ~flag),
              ('flagged', flag), ('quartiles 1 to 3', clean),
              ('quartiles 1 to 3, unflagged', clean & ~flag),
              ('quartile 4, unflagged', QM[3] & ~flag)]
    res = {}
    for vn, v in vel.items():
        P(f"  {vn}")
        for name, g in groups:
            val, txt = ratio(v, g & a0, g & w0)
            res[(vn, name)] = val
            P(f"    {name:<28} {int((g & a0).sum()):>5} "
              f"{int((g & w0).sum()):>5} | {txt}")
    got_r = ratio_pair(vel['DR4 uncorrected'], vel['DR4 corrected'], a0, w0)
    c4 = got_r == REF_RATIO
    checks.append((f"all kept pairs on DR4, drawn as in "
                   f"calcs/dr4_t3_rot_ratio.py: {got_r} against {REF_RATIO}",
                   c4))
    se = E0['s_d']
    got_e = ratio_pair(E0['vt_d'], E1['vt_d'], (se >= 0.2) & (se < 2),
                       (se >= 6) & (se < 30))
    checks.append((f"EDR3 load, all {len(se)} pairs: {got_e} against "
                   f"{REF_EDR3}", got_e == REF_EDR3))

    P()
    P("STATEMENTS of the dated addition (calcs/dr4_t3_spec_D.md), computed "
      "here")
    sh = [(sel(b) & flag).sum()/sel(b).sum() for b in ((0.2, 2), (6, 30))]
    P(f"  (L1) flagged share at 6-30 kAU {sh[1]:.4f} against {sh[0]:.4f} at "
      f"0.2-2 kAU: larger at 6-30 kAU -> "
      f"{'HIT' if sh[1] > sh[0] else 'MISSED'}")
    v = vel['DR4 corrected']
    q = [np.median(v[sel(b) & flag])/np.median(v[sel(b) & ~flag])
         for b in ((0.2, 2), (6, 30))]
    P(f"  (L2) flagged over unflagged median, DR4 corrected: {q[0]:.4f} at "
      f"0.2-2 kAU (above 1.05 -> {'HIT' if q[0] > 1.05 else 'MISSED'}), "
      f"{q[1]:.4f} at 6-30 kAU (above 1.05 -> "
      f"{'HIT' if q[1] > 1.05 else 'MISSED'})")
    ru, ra = res[('DR4 corrected', 'unflagged')], \
        res[('DR4 corrected', 'all kept pairs')]
    P(f"  (L3) DR4 corrected, unflagged {ru:.4f} against all {ra:.4f}: lower "
      f"-> {'HIT' if ru < ra else 'MISSED'}; above 1.02 -> "
      f"{'HIT' if ru > 1.02 else 'MISSED'}")

    P()
    P("CHECKS")
    for name, c in checks:
        P(f"  {name}: {'PASS' if c else 'FAIL'}")
    allok = all(c for _, c in checks)
    P(f"checks of this script: {'PASS' if allok else 'FAIL'}")
    io.open(outpath, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L_) + '\n')
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
