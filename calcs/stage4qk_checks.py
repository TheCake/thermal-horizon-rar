# -*- coding: utf-8 -*-
"""
Stage 4QK (plan draft private/t3_prep/stage4qk_plan_draft.md), the checks of
a finished run before it is read. Reads stored tables only; writes nothing;
calcs/stage4qk.sh writes the printed line to its log. Exit 0 on PASS, 1 on
FAIL. A run that fails any check is not read.

Reference of each new run: the stage 4QI run of the SAME population and
family (c20j0skp15 -> c20j0ske15, c20j0bkp15 -> c20j0bke15, c20j0sk101p15
-> c20j0sk101e15, c20j0bk101p15 -> c20j0bk101e15).

W0 NEWTAG SEED LAW REFTAG ETA WR
   w0 of calcs/stage4qh_checks.py (imported, unchanged) with the shape rule
   'std' against the 4QI run of the same population (reference population =
   SEED): eta == ETA and wr == WR exactly in 9I and 9J, the same keys, every
   array and the log-probability array of the reference's shape; and the
   wobble axis (axis 5) of STD, SYN, STDX and the log-probability arrays
   has exactly 4 nodes (0.25, 0.35, 0.5, 0.7).
I0 NEWTAG SEED LAW REFTAG
   THE IDENTITY CHECK OF THE STAGE. 9I: the amplitude-0 table STD[0] and the
   amplitude-0 log-probability array lpp[0] equal those of REFTAG bit for
   bit (largest |difference| 0, same NaN pattern). Both stages: the arrays
   free of the model (A_FINE, A_EXT, LNPI, FPM, SQ, D2) equal exactly.
   Not compared, by construction: SYN and synD2 (the synthetic sky is drawn
   from the model at amplitude 0.3, which the fix changes) and 9J (its
   amplitudes are 0.7-1.2, no amplitude 0).
D0 NEWTAG SEED LAW REFTAG
   The fix acted: 9I STD[1:] (amplitudes 0.1-0.6) and 9J STDX (0.7-1.2)
   differ from REFTAG (not equal at every node; each node printed EQUAL or
   its largest |difference|). PASS if every non-zero node differs.
"""
import contextlib
import io
import sys

import numpy as np

from stage4qf_edges_identity import cmp
from stage4qg_more_checks import KW_AX, TABLE_KEYS, FREE_KEYS, paths
from stage4qg_runk import KW_NEW
from stage4qh_checks import w0


def w0x(new, seed, law, ref, eta, wr):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ok = w0(new, seed, law, ref, seed, eta, wr, 'std')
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


def i0(new, seed, law, ref):
    parts, ok = [], True
    pn, ln = paths('9i', new, seed, law)
    pr, lr = paths('9i', ref, seed, law)
    za, zb = np.load(pn), np.load(pr)
    for k, a, b in (('STD[0]', za['STD'][0], zb['STD'][0]),
                    ('lpp[0]', np.load(ln, mmap_mode='r')[0],
                     np.load(lr, mmap_mode='r')[0])):
        g, s = cmp(a, b)
        ok &= g
        parts.append(f'9i.{k} {s}')
    for st in ('9i', '9j'):
        pn, _ = paths(st, new, seed, law)
        pr, _ = paths(st, ref, seed, law)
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
    print(f"I0 check {new} vs {ref} cell {seed} {law} (amplitude 0 bit for "
          f"bit; arrays free of the model): {'PASS' if ok else 'FAIL'} "
          f"(largest |difference|: " + '; '.join(parts) + ')')
    return ok


def d0(new, seed, law, ref):
    parts, ok = [], True
    for st, key, lo in (('9i', 'STD', 1), ('9j', 'STDX', 0)):
        pn, _ = paths(st, new, seed, law)
        pr, _ = paths(st, ref, seed, law)
        a, b = np.load(pn)[key], np.load(pr)[key]
        if a.shape != b.shape:
            ok = False
            parts.append(f'{st}.{key} shape {a.shape} vs {b.shape}')
            continue
        for i in range(lo, a.shape[0]):
            same, s = cmp(a[i], b[i])
            ok &= not same
            parts.append(f'{st}.{key}[{i}] ' + ('EQUAL' if same else s))
    print(f"D0 check {new} vs {ref} cell {seed} {law} (non-zero amplitudes "
          f"must differ): {'PASS' if ok else 'FAIL'} (" + '; '.join(parts)
          + ')')
    return ok


def main():
    a = sys.argv[1:]
    if len(a) == 7 and a[0] == 'W0':
        ok = w0x(a[1], a[2], a[3], a[4], float(a[5]), float(a[6]))
    elif len(a) == 5 and a[0] == 'I0':
        ok = i0(a[1], a[2], a[3], a[4])
    elif len(a) == 5 and a[0] == 'D0':
        ok = d0(a[1], a[2], a[3], a[4])
    else:
        raise SystemExit('usage: stage4qk_checks.py W0 NEW SEED LAW REF ETA WR'
                         ' | I0 NEW SEED LAW REF | D0 NEW SEED LAW REF')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
