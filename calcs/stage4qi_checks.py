# -*- coding: utf-8 -*-
"""
Stage 4QI (calcs/stage4qi_spec.md, "The runs", the checks before a run is
read). Reads stored tables only; writes nothing; calcs/stage4qi.sh writes the
printed line to its log. Exit 0 on PASS (or, for S0 only, reference absent),
1 on FAIL.

W0 NEWTAG SEED LAW REFTAG ETA WR
   w0 of calcs/stage4qh_checks.py (imported, unchanged) with the shape rule
   'std' against the stage 4QH run k10s / k10b (c20j0ske10 / c20j0bke10,
   population 31, which already carries the 4 wobble nodes 0.25, 0.35,
   0.5, 0.7): eta == ETA and wr == WR exactly in 9I and 9J, the same keys,
   every array and the log-probability array of the reference's shape. In
   addition the wobble axis (axis 5) of STD, SYN, STDX and the
   log-probability arrays has exactly 4 nodes.

K0 NEWTAG 31 LAW REFTAG
   k0 of calcs/stage4qg_more_checks.py (imported, unchanged): tables and
   log-probability arrays at the wobble node 0.7 (index 3 here, index 0 of
   the standard grid of the reference) equal exactly (largest |difference|
   0, same NaN pattern), every other array equal exactly. Reference: the
   stage 4QH run at weight 0.15 on the standard grid, c20j0se15 / c20j0be15.

P0 NEWTAG SEED LAW REFTAG
   Populations other than 31: the arrays that depend neither on the model
   population nor on the weight (A_FINE, A_EXT, LNPI, FPM, SQ, D2: grids,
   priors, data histograms) equal those of REFTAG at population 31
   (c20j0ske10 / c20j0bke10) exactly, per stage.

S0 NEWTAG SEED LAW REFTAG
   The population differs: in 9I and in 9J every model table present (STD,
   SYN, STDX) and the log-probability array are NOT equal to those of
   REFTAG at population 31 of this stage (c20j0ske15 / c20j0bke15). If the
   reference's text output of either stage does not exist (run not done):
   REFERENCE ABSENT, nothing compared, not a failure.
"""
import contextlib
import io
import os
import sys

import numpy as np

from stage4qf_edges_identity import cmp
from stage4qg_more_checks import KW_AX, TABLE_KEYS, FREE_KEYS, paths, k0
from stage4qg_runk import KW_NEW
from stage4qh_checks import w0

REF_SEED = '31'


def txt(st, tag):
    return (f'data/stage9i_finealpha_t3{tag}.txt' if st == '9i'
            else f'data/stage9j_stdext_t3{tag}.txt')


def w0x(new, seed, law, ref, eta, wr):
    # w0 prints its own verdict; it is captured and its verdict word
    # lowered, so that the one printed line carries ONE ': PASS' or ': FAIL'
    # (the queue reads the verdict by that text)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ok = w0(new, seed, law, ref, REF_SEED, eta, wr, 'std')
    inner = (buf.getvalue().strip().replace(': PASS', ' -> pass')
             .replace(': FAIL', ' -> fail').replace('\n', ' '))
    bad = []
    for st in ('9i', '9j'):
        pn, ln = paths(st, new, seed, law)
        z = np.load(pn)
        arrs = [(k, z[k].shape) for k in TABLE_KEYS if k in z.files]
        arrs.append(('lpp', np.load(ln, mmap_mode='r').shape))
        for k, shp in arrs:
            if len(shp) <= KW_AX or shp[KW_AX] != len(KW_NEW):
                bad.append(f'{st}.{k} {shp}')
    ok = ok and not bad
    print(f"W0 check {new} vs {ref} cell {seed} {law} (eta {eta:g}, wr "
          f"{wr:g}): {'PASS' if ok else 'FAIL'} (wobble axis "
          + (f'{KW_AX} has {len(KW_NEW)} nodes in STD, SYN, STDX, lpp'
             if not bad else 'NOT 4 nodes: ' + ', '.join(bad))
          + f'; stage4qh_checks.w0: {inner})')
    return ok


def p0(new, seed, law, ref):
    parts, ok = [], True
    for st in ('9i', '9j'):
        pn, _ = paths(st, new, seed, law)
        pr, _ = paths(st, ref, REF_SEED, law)
        za, zb = np.load(pn), np.load(pr)
        for k in FREE_KEYS:
            if k not in za.files and k not in zb.files:
                continue
            if k not in za.files or k not in zb.files:
                ok = False
                parts.append(f'{st}.{k} missing in one')
                continue
            g, s = cmp(za[k], zb[k])
            ok &= g
            parts.append(f'{st}.{k} {s}')
    print(f"P0 check {new} cell {seed} vs {ref} cell {REF_SEED} {law} (arrays "
          f"free of population and weight): {'PASS' if ok else 'FAIL'} "
          f"(largest |difference| per array: " + '; '.join(parts) + ')')
    return ok


def s0(new, seed, law, ref):
    miss = [txt(st, ref) for st in ('9i', '9j')
            if not os.path.exists(txt(st, ref))]
    if miss:
        print(f"S0 check {new} cell {seed} vs {ref} cell {REF_SEED} {law}: "
              f"REFERENCE ABSENT (not done: {', '.join(miss)}; nothing "
              f"compared; not failed)")
        return True
    parts, ok = [], True
    for st in ('9i', '9j'):
        pn, ln = paths(st, new, seed, law)
        pr, lr = paths(st, ref, REF_SEED, law)
        za, zb = np.load(pn), np.load(pr)
        arrs = [(k, za[k], zb[k]) for k in TABLE_KEYS
                if k in za.files and k in zb.files]
        arrs.append(('lpp', np.load(ln, mmap_mode='r'),
                     np.load(lr, mmap_mode='r')))
        for k, a, b in arrs:
            same, s = cmp(a, b)
            ok &= not same
            parts.append(f'{st}.{k} ' + ('EQUAL' if same else f'differs ({s})'))
    print(f"S0 check {new} cell {seed} vs {ref} cell {REF_SEED} {law} (model "
          f"tables must differ): {'PASS' if ok else 'FAIL'} ("
          + '; '.join(parts) + ')')
    return ok


def main():
    a = sys.argv[1:]
    if len(a) == 7 and a[0] == 'W0':
        ok = w0x(a[1], a[2], a[3], a[4], float(a[5]), float(a[6]))
    elif len(a) == 5 and a[0] == 'K0':
        assert a[2] == REF_SEED, 'K0 is for population 31 only'
        ok = k0(a[1], a[2], a[3], a[4])
    elif len(a) == 5 and a[0] == 'P0':
        ok = p0(a[1], a[2], a[3], a[4])
    elif len(a) == 5 and a[0] == 'S0':
        ok = s0(a[1], a[2], a[3], a[4])
    else:
        raise SystemExit('usage: stage4qi_checks.py W0 NEW SEED LAW REF ETA WR'
                         ' | K0 NEW 31 LAW REF | P0 NEW SEED LAW REF | S0 NEW '
                         'SEED LAW REF')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
