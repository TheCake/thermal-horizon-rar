"""
DR4 Test 3, code block A: the cube gates A1, A2 and A9 (SPEC_A s.3).
Compares the tagged regression cubes written by calcs/stage7j_marginal.py
against the committed 8L-b reference cubes
data/stage7j_cube_full_lker_{31,101}_{simple,BE}.npy (and the cubevt
twins as an extra), and appends one line per gate to
data/dr4_t3_gates_A.txt. Pass marks are the spec's: max abs diff <= 1e-9.
Read-only on every reference file.

usage: py -X utf8 calcs/dr4_t3_cmp.py A1|A2|A9|A1c|A2c|A1d|A2d [seeds, e.g. 31]
"""
import os
import sys
import time

import numpy as np

GF = 'data/dr4_t3_gates_A.txt'
REF = 'data/stage7j_{k}_full_{m}_{s}_{law}.npy'
NEW = 'data/stage7j_{k}_full_{m}_t3{tag}_{s}_{law}.npy'
LEGACY_NODES = [0, 5, 6, 7, 8]     # 0, 0.5, 1, 1.5, 2 in the fine grid


def cmp(tag, cells, nodes=None, m='lker'):
    out, worst, ok = [], 0.0, True
    for s, law in cells:
        for k in ('cube', 'cubevt'):
            r = np.load(REF.format(k=k, m=m, s=s, law=law))
            pth = NEW.format(k=k, m=m, tag=tag, s=s, law=law)
            if not os.path.exists(pth):
                out.append(f"{k} {s} {law}: MISSING {pth}")
                ok = False
                continue
            n = np.load(pth)
            if nodes is not None:
                n = n[nodes]
            if n.shape != r.shape or not np.isfinite(n).all():
                out.append(f"{k} {s} {law}: shape/finite mismatch "
                           f"{n.shape} vs {r.shape}")
                ok = False
                continue
            dmax = float(np.max(np.abs(n - r)))
            if k == 'cube':
                worst = max(worst, dmax)
            out.append(f"{k} {s} {law} {dmax:.2e}")
            ok = ok and (dmax <= 1e-9 or k == 'cubevt')
    return ok and worst <= 1e-9, worst, out


def main():
    g = sys.argv[1]
    both = [(31, 'simple'), (31, 'BE'), (101, 'simple'), (101, 'BE')]
    seeds = None
    if len(sys.argv) > 2:          # optional: compare these seeds only
        seeds = [int(x) for x in sys.argv[2].split(',')]
        both = [c for c in both if c[0] in seeds]
    if g == 'A1':
        ok, w, rows = cmp('a1leg', both)
        txt = ("A1 legacy mode after the edit (T3MODE unset, T3_TAG=a1leg "
               "naming only; SEL_LEGACY=1 ADAPT=0 LKER=1 FPME=1 full photow "
               "31 101) vs data/stage7j_cube_full_lker_{31,101}_{simple,BE}")
    elif g == 'A2':
        ok, w, rows = cmp('a2id', both)
        txt = ("A2 T3MODE=two at the identity point (T_OBS=2.83 DT=0 rho=1 "
               "tied scale:1; same legacy switches) vs the same four cubes")
    elif g == 'A9':
        ok, w, rows = cmp('a9fine', [(31, 'simple')], nodes=LEGACY_NODES)
        txt = ("A9 T3_AGRID=fine at the identity point, seed 31 simple: the "
               "five legacy amplitude nodes (fine indices 0,5,6,7,8) vs "
               "data/stage7j_cube_full_lker_31_simple")
    elif g == 'A1c':
        ok, w, rows = cmp('a1c', both, m='lker90')
        txt = ("A1c legacy mode, current world (LKER=1 LKERF=0.90 FPME=1, no "
               "SEL_LEGACY, ADAPT default; T3_TAG=a1c naming only; one process "
               "per seed) vs data/stage7j_cube_full_lker90_{31,101}_{simple,BE}")
    elif g == 'A2c':
        ok, w, rows = cmp('a2c', both, m='lker90')
        txt = ("A2c T3MODE=two at the identity point, current world (LKER=1 "
               "LKERF=0.90 FPME=1) vs the same four lker90 cubes")
    elif g == 'A1d':
        ok, w, rows = cmp('a1d', both, m='photow3')
        txt = ("A1d legacy mode, current world, OLDER transfer rule (FPME=1, "
               "the photow3 mode that stage 12A compared against; T3_TAG=a1d "
               "naming only) vs data/stage7j_cube_full_photow3_{31,101}_{simple,BE}")
    elif g == 'A2d':
        ok, w, rows = cmp('a2d', both, m='photow3')
        txt = ("A2d T3MODE=two at the identity point, current world, older "
               "rule (FPME=1) vs the same four photow3 cubes")
    else:
        raise SystemExit(__doc__)
    if seeds is not None:
        txt += f" (compared for seed(s) {seeds} only)"
    line = (f"{txt}: max abs diff (cubes) = {w:.2e} [" + "; ".join(rows)
            + f"] -> {'PASS' if ok else 'FAIL'} (bar 1e-9; cubevt extra, "
            f"reported not gated) [{time.strftime('%Y-%m-%d %H:%M', time.gmtime())} UTC]")
    print(line)
    with open(GF, 'a') as f:
        f.write(line + "\n")


if __name__ == '__main__':
    main()
