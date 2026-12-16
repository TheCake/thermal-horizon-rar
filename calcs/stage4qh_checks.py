# -*- coding: utf-8 -*-
"""
Stage 4QH (calcs/stage4qh_spec.md, "The runs", the checks before a run is
read). Reads stored tables only; writes nothing; calcs/stage4qh.sh writes the
printed line to its log. Exit 0 on PASS (or, for P0 only, reference absent),
1 on FAIL.

W0 NEWTAG SEED LAW REFTAG ETA WR KWRULE      (KWRULE: std | k)
   For 9I and 9J: the new tables carry eta == ETA and wr == WR exactly; the
   keys of the .npz are those of the reference (R0 c20j0s for the simple
   family, R2 c20j0b for BE, both cell 31); every array of the .npz and the
   log-probability array (.npy header) has the reference's shape, except
   that with KWRULE k the tables STD, SYN, STDX and the log-probability
   array have 4 nodes on the wobble axis (axis 5) in place of 3 (the shape
   rule of run R8, calcs/stage4qg_more_checks.py K0). The reference's own
   (eta, wr) is printed.

P0 NEWTAG SEED LAW REFTAG
   Second model population (cell 101): the arrays that do not depend on the
   weight (A_FINE, A_EXT, LNPI, FPM, SQ, D2: grids, priors, data histograms)
   equal those of R4 / R5 (c20j0s101 / c20j0b101, cell 101) exactly, per
   stage. A stage whose reference files are absent is not compared and does
   not fail ("reference absent").

K0 NEWTAG SEED LAW REFTAG
   As K0 of calcs/stage4qg_more_checks.py (imported, unchanged): tables and
   log-probability arrays at the wobble node 0.7 (index 3 of the new grid
   0.25, 0.35, 0.5, 0.7; index 0 of the standard grid 0.7, 1.0, 1.4) equal
   the reference's exactly (largest |difference| 0, same NaN pattern), every
   other array equal exactly. Reference R6 c20j0se10 (simple) or R7
   c20j0be10 (BE), weight 0.10.
"""
import os
import sys

import numpy as np

from stage4qf_edges_identity import cmp
from stage4qg_more_checks import (KW_AX, TABLE_KEYS, FREE_KEYS, paths, k0)
from stage4qg_runk import KW_NEW, KW_OLD


def w0(new, seed, law, ref, ref_seed, eta, wr, rule):
    parts, ok = [], True
    for st in ('9i', '9j'):
        pn, ln = paths(st, new, seed, law)
        pr, lr = paths(st, ref, ref_seed, law)
        za, zb = np.load(pn), np.load(pr)
        if set(za.files) != set(zb.files):
            ok = False
            parts.append(f'{st} keys differ {sorted(za.files)} vs '
                         f'{sorted(zb.files)}')
        e_, w_ = float(za['eta']), float(za['wr'])
        good = (e_ == eta) and (w_ == wr)
        ok &= good
        word = 'as set' if good else f'NOT {eta:g}, {wr:g}'
        parts.append(f'{st} eta {e_:g} wr {w_:g} ({word}; reference '
                     f'{float(zb["eta"]):g}, {float(zb["wr"]):g})')

        def want(k, shp):
            if rule == 'k' and (k in TABLE_KEYS or k == 'lpp'):
                assert shp[KW_AX] == len(KW_OLD), (k, shp)
                return shp[:KW_AX] + (len(KW_NEW),) + shp[KW_AX+1:]
            return shp
        bad = []
        for k in sorted(set(za.files) & set(zb.files)):
            if za[k].shape != want(k, zb[k].shape):
                bad.append(f'{k} {za[k].shape} vs {want(k, zb[k].shape)}')
        la = np.load(ln, mmap_mode='r')
        lb = np.load(lr, mmap_mode='r')
        if la.shape != want('lpp', lb.shape):
            bad.append(f'lpp {la.shape} vs {want("lpp", lb.shape)}')
        ok &= not bad
        parts.append(f'{st} shapes ' + (('as the reference' if rule == 'std'
                                         else 'as the reference, KW 4 nodes')
                                        if not bad else
                                        'FAIL: ' + ', '.join(bad)))
    print(f"W0 check {new} vs {ref} cell {seed} {law} (eta {eta:g}, wr "
          f"{wr:g}, KW rule {rule}): {'PASS' if ok else 'FAIL'} ("
          + '; '.join(parts) + ')')
    return ok


def p0(new, seed, law, ref):
    parts, ok, made = [], True, 0
    for st in ('9i', '9j'):
        pn, _ = paths(st, new, seed, law)
        pr, _ = paths(st, ref, seed, law)
        if not os.path.exists(pr):
            parts.append(f'{st} reference absent ({pr}), not compared')
            continue
        made += 1
        za, zb = np.load(pn), np.load(pr)
        for k in sorted(set(FREE_KEYS) & set(za.files) | set(FREE_KEYS)
                        & set(zb.files)):
            if k not in za.files or k not in zb.files:
                ok = False
                parts.append(f'{st}.{k} missing in one')
                continue
            g, s = cmp(za[k], zb[k])
            ok &= g
            parts.append(f'{st}.{k} {s}')
    if made == 0:
        word = 'REFERENCE ABSENT (nothing compared; not failed)'
    else:
        word = 'PASS' if ok else 'FAIL'
    print(f"P0 check {new} vs {ref} cell {seed} {law} (arrays free of the "
          f"weight): {word} (largest |difference| per array: "
          + '; '.join(parts) + ')')
    return ok


def main():
    a = sys.argv[1:]
    if len(a) == 8 and a[0] == 'W0':
        assert a[7] in ('std', 'k'), a[7]
        ok = w0(a[1], a[2], a[3], a[4], '31', float(a[5]), float(a[6]),
                a[7])
    elif len(a) == 5 and a[0] == 'P0':
        ok = p0(a[1], a[2], a[3], a[4])
    elif len(a) == 5 and a[0] == 'K0':
        ok = k0(a[1], a[2], a[3], a[4])
    else:
        raise SystemExit('usage: stage4qh_checks.py W0 NEW SEED LAW REF ETA '
                         'WR std|k | P0 NEW SEED LAW REF | K0 NEW SEED LAW '
                         'REF')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
