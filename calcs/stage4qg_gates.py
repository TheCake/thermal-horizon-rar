# -*- coding: utf-8 -*-
"""
Stage 4QG (calcs/stage4qg_spec.md): the checks before any read, collected.

  py -X utf8 calcs/stage4qg_gates.py g2
      check G2: the tables of the fit scripts run with the depth term on and
      multiplied by zero (tag c20jg2b: S4QG_DEPTH=1, S4QG_DEPTH_SCALE=0)
      against the tables run with the switch off (tag c20jg2a), both on the
      reduced grid g2 of calcs/stage4qg_depth.py. Compared: every array of the
      9I and 9J tables (.npz) and the two tables of log-probabilities (.npy).
      PASS only if every array has the same shape and the same bytes (so the
      largest difference is exactly 0 and the NaN cells are the same), the
      texts of tag c20jg2b carry the statement of the term with factor 0, and
      the texts of tag c20jg2a do not carry it. Prints one line; exit 0 on
      PASS, 1 on FAIL. Writes nothing.
  py -X utf8 calcs/stage4qg_gates.py write
      writes data/stage4qg_gates.txt (never overwritten): G1 from the line of
      the queue log data/stage4qg.log, G2 as above, G3 to G5 from
      data/stage4qg_gates_diag.txt (written by calcs/stage4qg_gates_body.py).
      A check that was not run is listed as not run. Lines start with the
      name of the check and PASS or FAIL.

No GPU. Started by calcs/stage4qg_gates.sh.
"""
import datetime
import os
import sys

import numpy as np

SEED, LAW = 31, 'simple'
TA, TB = 'c20jg2a', 'c20jg2b'
LOG = 'data/stage4qg.log'
DIAG = 'data/stage4qg_gates_diag.txt'
OUT = 'data/stage4qg_gates.txt'
NOTE_KEY = 'STAGE 4QG: the depth term is ON'
G2_GRID = ("reduced grid g2: amplitudes 0.0, 0.3 (9I) and 0.7, 1.2 (9J); "
           "companion fraction, share of unbound pairs, wobble scale factor "
           "and SQ as in the joint grid; FPM 1.2, 3.0, 6.0; WS 0.0, 0.045, "
           "0.20; realization 31, simple family")


def same(a, b):
    """-> (same bytes, text of the largest |difference|)"""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape or a.dtype != b.dtype:
        return False, f'shape or type {a.shape} {a.dtype} vs {b.shape} {b.dtype}'
    eq = a.tobytes() == b.tobytes()
    if a.dtype.kind in 'fc' and a.size:
        na, nb = np.isnan(a), np.isnan(b)
        if not np.array_equal(na, nb):
            return False, 'NaN cells differ'
        d = float(np.max(np.abs(a[~na] - b[~nb]))) if (~na).any() else 0.0
        return eq, ('0' if d == 0.0 else f'{d:.3e}')
    return eq, ('0' if eq else 'differs')


def g2():
    parts, allok, ncell = [], True, 0
    for st in ('9i', '9j'):
        pa = f'data/stage{st}_tables_t3{TA}_{SEED}_{LAW}.npz'
        pb = f'data/stage{st}_tables_t3{TB}_{SEED}_{LAW}.npz'
        if not (os.path.exists(pa) and os.path.exists(pb)):
            return False, f'tables of stage {st} missing ({pa}, {pb})'
        za, zb = np.load(pa), np.load(pb)
        if set(za.files) != set(zb.files):
            allok = False
            parts.append(f'{st} keys differ')
        for k in sorted(set(za.files) & set(zb.files)):
            ok, s = same(za[k], zb[k])
            allok &= ok
            ncell += za[k].size
            parts.append(f'{st}.{k} {s}' + ('' if ok else ' (bytes differ)'))
        la = np.load(f'data/stage{st}_lpp_t3{TA}_{SEED}_{LAW}.npy')
        lb = np.load(f'data/stage{st}_lpp_t3{TB}_{SEED}_{LAW}.npy')
        ok, s = same(la, lb)
        allok &= ok
        ncell += la.size
        parts.append(f'{st}.lpp {s}' + ('' if ok else ' (bytes differ)'))
        del la, lb
    notes = []
    for st, nm in (('9i', 'stage9i_finealpha'), ('9j', 'stage9j_stdext')):
        ta = open(f'data/{nm}_t3{TA}.txt', encoding='utf-8',
                  errors='replace').read()
        tb = open(f'data/{nm}_t3{TB}.txt', encoding='utf-8',
                  errors='replace').read()
        first_b = tb.splitlines()[0] if tb else ''
        okn = (NOTE_KEY not in ta) and first_b.startswith(NOTE_KEY) \
            and 'factor 0)' in first_b
        allok &= okn
        notes.append(f"{st} {'yes' if okn else 'NO'}")
    return allok, (f"{ncell} numbers compared; largest |difference| per array: "
                   + '; '.join(parts) + "; statement of the term with factor "
                   "0 in the texts of the second run only: " + ', '.join(notes))


def g2_line():
    ok, txt = g2()
    return ok, (f"G2 {'PASS' if ok else 'FAIL'}: switch on with the term "
                f"multiplied by zero (tag {TB}) against switch off (tag {TA}),"
                f" every bit of every table ({G2_GRID}): {txt}")


def g1_line():
    if not os.path.exists(LOG):
        return None
    ls = [ln for ln in open(LOG, encoding='utf-8').read().splitlines()
          if 'G1 identity c20j0s ' in ln]
    if not ls:
        return None
    ln = ls[-1]
    ok = ': PASS' in ln
    return f"G1 {'PASS' if ok else 'FAIL'}: " + ln.split(' ', 1)[1]


def durations():
    if not os.path.exists(LOG):
        return []
    return [ln for ln in open(LOG, encoding='utf-8').read().splitlines()
            if 'duration' in ln and ('c20jg' in ln or 'c20j0s' in ln)]


def write():
    if os.path.exists(OUT):
        sys.exit(f'{OUT} exists; this script never overwrites a stored output')
    L = []
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    L.append("STAGE 4QG: the checks before any read (plan calcs/stage4qg_spec.md,"
             " G1 to G5). Each must pass, or the stage stops there.")
    L.append(f"Written {stamp} by calcs/stage4qg_gates.py. EDR3 only; no DR4 "
             "table read; moves no credence.")
    L.append("The depth term: calcs/stage4qg_depth.py through "
             "calcs/stage4qg_run.py (switch S4QG_DEPTH). Not in the term: the "
             "turn of the axes and the radial-velocity term inside the model's "
             "selection step (the catalogue was cut on the plain difference), "
             "and the radial-velocity term of the pairs without a catalogue "
             "radial velocity.")
    L.append("")
    g1 = g1_line()
    stop = False
    if g1 is None:
        L.append("G1 not run (no line in data/stage4qg.log)")
        stop = True
    else:
        L.append(g1)
        stop = g1.startswith('G1 FAIL')
    L.append("")
    if stop:
        L.append("G2, G3, G4, G5 not run: the stage stops at the first check "
                 "that does not pass.")
    else:
        ok2, l2 = g2_line()
        L.append(l2)
        L.append("")
        if not ok2:
            L.append("G3, G4, G5 not run: the stage stops at the first check "
                     "that does not pass.")
        elif not os.path.exists(DIAG):
            L.append(f"G3, G4, G5 not run ({DIAG} does not exist)")
        else:
            L.append(f"The text of {DIAG} (checks G3, G4, G5), unchanged:")
            L.append("")
            L += open(DIAG, encoding='utf-8').read().splitlines()
    L.append("")
    L.append("Durations of the runs (queue log data/stage4qg.log):")
    L += ['  ' + ln for ln in durations()]
    with open(OUT, 'w', encoding='utf-8') as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))
    print(f"\nsaved: {OUT}")


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode == 'g2':
        ok_, line_ = g2_line()
        print(line_)
        sys.exit(0 if ok_ else 1)
    elif mode == 'write':
        write()
    else:
        sys.exit("usage: py -X utf8 calcs/stage4qg_gates.py g2|write")
