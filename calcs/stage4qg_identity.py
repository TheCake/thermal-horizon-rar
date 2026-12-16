# -*- coding: utf-8 -*-
"""
Stage 4QG (calcs/stage4qg_spec.md), check G1: with the depth term off, on
the joint noise grid of the stage, the tables restricted to the old nodes
equal the tables of tag c20 in every bit.

The joint grid appends its new nodes after the old ones on both axes (FPM:
4.2 and 6.0 after the six old nodes, through T3_FPMX; WS: 0.10 and 0.20
after 0.0 and 0.045, calcs/stage4qg_run.py), so the old nodes are the first
ones of each axis. Compared: every shared array of the 9I and 9J tables
(.npz) and, as an addition to the plan's wording, the two tables of
log-probabilities (.npy). STD, SYN, STDX and the log-probabilities are cut
to the first six nodes of the FPM axis (axis 4) and the first two of the WS
axis (axis 7); the stored FPM grid is cut to its first six nodes. PASS only
if the uncut arrays have the joint lengths (8 and 4), every compared array
has the same shape after the cut, and the largest difference of every array
is exactly 0 (NaN where the reference has NaN). Exit 0 on PASS, 1 on FAIL.
Writes nothing; the queue writes the printed line to its log.

usage: py -X utf8 calcs/stage4qg_identity.py NEWTAG SEED LAW   (reference c20)
       py -X utf8 calcs/stage4qg_identity.py NEWTAG SEED LAW REFTAG NAME

The second form (added 2026-12-16 for check H1 of part H, realization 101,
calcs/stage4qg_spec.md) names the reference tag and the name of the check
printed at the head of the line; the comparison is the same. Stage 4QF read
realization 101 from tag c20 itself (cells 101 simple and 101 BE: 101 is one
of the two seeds the fit scripts always carry), so H1 is called as
  stage4qg_identity.py c20j0s101 101 simple c20 H1
  stage4qg_identity.py c20j0b101 101 BE c20 H1
With three arguments the line is the one of G1, word for word.
"""
import sys

import numpy as np

from stage4qf_edges_identity import cmp

REF = 'c20'
NAME = 'G1'
CUT_KEYS = ('STD', 'SYN', 'STDX')
FPM_AX, FPM_OLD, FPM_NEW = 4, 6, 8
WS_AX, WS_OLD, WS_NEW = 7, 2, 4


def cut2(a):
    """-> the array cut to the old nodes of both axes, or None if it does
    not have the joint lengths"""
    if a.shape[FPM_AX] != FPM_NEW or a.shape[WS_AX] != WS_NEW:
        return None
    sl = [slice(None)]*a.ndim
    sl[FPM_AX] = slice(0, FPM_OLD)
    sl[WS_AX] = slice(0, WS_OLD)
    return a[tuple(sl)]


def main():
    args = sys.argv[1:]
    assert len(args) in (3, 5), \
        'usage: stage4qg_identity.py NEWTAG SEED LAW [REFTAG NAME]'
    new, seed, law = args[:3]
    ref, name = (args[3], args[4]) if len(args) == 5 else (REF, NAME)
    assert ref != new, (ref, new)
    parts = []
    allok = True
    for st in ('9i', '9j'):
        za = np.load(f'data/stage{st}_tables_t3{new}_{seed}_{law}.npz')
        zb = np.load(f'data/stage{st}_tables_t3{ref}_{seed}_{law}.npz')
        if set(za.files) != set(zb.files):
            allok = False
            parts.append(f'{st} keys differ {sorted(za.files)} vs '
                         f'{sorted(zb.files)}')
        for k in sorted(set(za.files) & set(zb.files)):
            a = za[k]
            if k in CUT_KEYS:
                a = cut2(a)
                if a is None:
                    allok = False
                    parts.append(f'{st}.{k} shape {za[k].shape}: not the '
                                 f'joint lengths')
                    continue
            elif k == 'FPM':
                if len(a) != FPM_NEW:
                    allok = False
                    parts.append(f'{st}.FPM {a.tolist()} not of length '
                                 f'{FPM_NEW}')
                    continue
                a = a[:FPM_OLD]
            ok, s = cmp(a, zb[k])
            allok &= ok
            parts.append(f'{st}.{k} {s}')
        la = np.load(f'data/stage{st}_lpp_t3{new}_{seed}_{law}.npy',
                     mmap_mode='r')
        lb = np.load(f'data/stage{st}_lpp_t3{ref}_{seed}_{law}.npy',
                     mmap_mode='r')
        a = cut2(la)
        if a is None:
            allok = False
            parts.append(f'{st}.lpp shape {la.shape}: not the joint lengths')
        else:
            ok, s = cmp(a, lb)
            allok &= ok
            parts.append(f'{st}.lpp {s}')
    print(f"{name} identity {new} (old nodes of FPM and WS) vs {ref} cell {seed} "
          f"{law}: {'PASS' if allok else 'FAIL'} (largest |difference| per "
          f"array: " + '; '.join(parts) + ')')
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
