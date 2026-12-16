# -*- coding: utf-8 -*-
"""
Stage 4QG (calcs/stage4qg_spec.md, the dated addition of 2026-12-16 07:46
UTC): the checks V0 (part V, runs R6 and R7) and K0 (part K, run R8), made
before any read. Reads the stored tables only; writes nothing; the queue
(calcs/stage4qg_more.sh) writes the printed line to its log. Exit 0 on PASS,
1 on FAIL.

V0 NEWTAG SEED LAW REFTAG [ETA WR]   (ETA WR default 1.05 0.10)
   For 9I and 9J: the new tables carry eta == ETA and wr == WR; the keys of
   the .npz are those of the reference; every array of the .npz and the
   log-probability array (.npy, its header only) has the shape of the
   reference's; the arrays that do not depend on (eta, wr) (A_FINE, A_EXT,
   LNPI, FPM, SQ, D2) are equal to the reference's exactly. The reference
   is R0 (c20j0s, cell 31 simple) for R6 and R2 (c20j0b, cell 31 BE) for R7.
   The reference's own (eta, wr) is printed (1.05, 0.30 expected).

K0 NEWTAG SEED LAW REFTAG
   The run R8 (KW = 0.25, 0.35, 0.5, 0.7; calcs/stage4qg_runk.py) against
   R0 (KW = 0.7, 1.0, 1.4): the tables STD, SYN (9I), STDX (9J) and the two
   log-probability arrays at the node 0.7 (index 3 of axis 5 in the new,
   index 0 in the reference) are equal exactly: largest absolute difference
   0 and the same NaN pattern; the other axes have the same lengths; every
   other array of the .npz (A_FINE, A_EXT, LNPI, eta, wr, FPM, SQ, D2,
   synD2) is equal exactly, and the keys are the same. SYN is included: the
   synthetic draw synD2 is deterministic given the population, the truth
   cell and the generator seeded with 9, and calcs/stage4qg_runk.py keeps
   the truth at kw = 1.0 (KW_TRUTH_GRID), so synD2 and SYN at the node 0.7
   must equal R0's.

usage: py -X utf8 calcs/stage4qg_more_checks.py V0 c20j0se10 31 simple c20j0s
       py -X utf8 calcs/stage4qg_more_checks.py V0 c20j0be10 31 BE c20j0b
       py -X utf8 calcs/stage4qg_more_checks.py K0 c20j0sk 31 simple c20j0s
"""
import sys

import numpy as np

from stage4qf_edges_identity import cmp
from stage4qg_runk import KW_NEW, KW_OLD

KW_AX = 5                       # (A, NQ, FC, FF, FPM, KW, SQ, WS, ...)
TABLE_KEYS = ('STD', 'SYN', 'STDX')
FREE_KEYS = ('A_FINE', 'A_EXT', 'LNPI', 'FPM', 'SQ', 'D2')


def paths(st, tag, seed, law):
    return (f'data/stage{st}_tables_t3{tag}_{seed}_{law}.npz',
            f'data/stage{st}_lpp_t3{tag}_{seed}_{law}.npy')


def take(a, i):
    sl = [slice(None)]*a.ndim
    sl[KW_AX] = i
    return np.asarray(a[tuple(sl)])


def v0(new, seed, law, ref, eta, wr):
    parts, ok = [], True
    for st in ('9i', '9j'):
        pn, ln = paths(st, new, seed, law)
        pr, lr = paths(st, ref, seed, law)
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
        bad = []
        for k in sorted(set(za.files) & set(zb.files)):
            if za[k].shape != zb[k].shape:
                bad.append(f'{k} {za[k].shape} vs {zb[k].shape}')
            elif k in FREE_KEYS:
                g, s = cmp(za[k], zb[k])
                if not g:
                    bad.append(f'{k} differs ({s})')
        la = np.load(ln, mmap_mode='r')
        lb = np.load(lr, mmap_mode='r')
        if la.shape != lb.shape:
            bad.append(f'lpp {la.shape} vs {lb.shape}')
        ok &= not bad
        parts.append(f'{st} shapes and fixed arrays '
                     + ('as the reference' if not bad else
                        'FAIL: ' + ', '.join(bad)))
    print(f"V0 check {new} vs {ref} cell {seed} {law} (eta {eta:g}, wr "
          f"{wr:g}): {'PASS' if ok else 'FAIL'} (" + '; '.join(parts) + ')')
    return ok


def k0(new, seed, law, ref):
    i_new, i_ref = KW_NEW.index(0.7), KW_OLD.index(0.7)
    parts, ok = [], True
    for st in ('9i', '9j'):
        pn, ln = paths(st, new, seed, law)
        pr, lr = paths(st, ref, seed, law)
        za, zb = np.load(pn), np.load(pr)
        if set(za.files) != set(zb.files):
            ok = False
            parts.append(f'{st} keys differ {sorted(za.files)} vs '
                         f'{sorted(zb.files)}')
        arrs = [(k, za[k], zb[k]) for k in sorted(set(za.files)
                                                  & set(zb.files))]
        arrs.append(('lpp', np.load(ln, mmap_mode='r'),
                     np.load(lr, mmap_mode='r')))
        for k, a, b in arrs:
            if k in TABLE_KEYS or k == 'lpp':
                sa = a.shape[:KW_AX] + a.shape[KW_AX+1:]
                sb = b.shape[:KW_AX] + b.shape[KW_AX+1:]
                if a.shape[KW_AX] != len(KW_NEW) or \
                        b.shape[KW_AX] != len(KW_OLD) or sa != sb:
                    ok = False
                    parts.append(f'{st}.{k} shape {a.shape} vs {b.shape}: '
                                 f'not KW {len(KW_NEW)} vs {len(KW_OLD)}')
                    continue
                g, s = cmp(take(a, i_new), take(b, i_ref))
                k = f'{k}[kw 0.7]'
            else:
                g, s = cmp(a, b)
            ok &= g
            parts.append(f'{st}.{k} {s}')
    print(f"K0 check {new} (KW {KW_NEW}, node 0.7 = index {i_new}) vs {ref} "
          f"(KW {KW_OLD}, index {i_ref}) cell {seed} {law}: "
          f"{'PASS' if ok else 'FAIL'} (largest |difference| per array: "
          + '; '.join(parts) + ')')
    return ok


def main():
    a = sys.argv[1:]
    if len(a) in (5, 7) and a[0] == 'V0':
        eta, wr = (float(a[5]), float(a[6])) if len(a) == 7 else (1.05, 0.10)
        ok = v0(a[1], a[2], a[3], a[4], eta, wr)
    elif len(a) == 5 and a[0] == 'K0':
        ok = k0(a[1], a[2], a[3], a[4])
    else:
        raise SystemExit('usage: stage4qg_more_checks.py V0 NEW SEED LAW REF '
                         '[ETA WR] | K0 NEW SEED LAW REF')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
