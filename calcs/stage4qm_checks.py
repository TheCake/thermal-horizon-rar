# -*- coding: utf-8 -*-
"""
Stage 4QM (queue calcs/stage4qm.sh), the checks of a finished run before it
is read. Reads stored tables only; writes nothing; the queue writes the
printed line to data/stage4qm.log. Exit 0 on PASS or NO REFERENCE, 1 on FAIL.

W0 NEWTAG SEED LAW SHAPEREF ETA WR
   calcs/stage4qk_checks.py w0x unchanged: eta == ETA and wr == WR (the run's
   own weight, 0.10 or 0.20) exactly in 9I and 9J; keys and shapes of
   SHAPEREF, the stage 4QK run of the same population and law (c20j0skp15,
   c20j0bkp15, c20j0sk101p15, c20j0bk101p15; weight 0.15, so its own eta/wr
   are printed only as the reference's); 4 wobble nodes on axis 5.
I0 NEWTAG SEED LAW IDREF WR
   IDREF is the uncorrected run at the same weight, population, law AND
   wobble grid (c20j0{s,b}ke10 for population 31 at 0.10 from stage 4QH;
   the queue names c20j0{s,b}k<pop>e<ww> in general). If no file of IDREF
   exists (9I and 9J tables, 9I log-probability array), the line says
   'I0 NO REFERENCE' and exits 0: the run is readable, its amplitude-0
   identity simply has no partner. If IDREF exists in part, FAIL. If it
   exists: its eta/wr must equal 1.05/WR and its wobble axis must have 4
   nodes (else FAIL), then calcs/stage4qk_checks.py i0 unchanged (9I STD[0]
   and lpp[0] bit for bit; the arrays free of the model in 9I and 9J).
"""
import contextlib
import io
import os
import sys

import numpy as np

from stage4qg_more_checks import KW_AX, paths
from stage4qg_runk import KW_NEW
from stage4qk_checks import w0x, i0


def ref_files(ref, seed, law):
    fs = []
    for st in ('9i', '9j'):
        pn, ln = paths(st, ref, seed, law)
        fs.append(pn)
        if st == '9i':
            fs.append(ln)
    return fs


def i0m(new, seed, law, ref, wr):
    fs = ref_files(ref, seed, law)
    have = [os.path.exists(f) for f in fs]
    if not any(have):
        print(f"I0 check {new} vs {ref} cell {seed} {law}: I0 NO REFERENCE "
              f"(no uncorrected run at weight {wr:g}, population {seed}, "
              f"{law}, wobble nodes {KW_NEW}: {', '.join(fs)} absent); the "
              f"run is readable without the amplitude-0 identity")
        return True
    if not all(have):
        print(f"I0 check {new} vs {ref} cell {seed} {law}: FAIL (reference "
              f"present in part: " + ', '.join(
                  f'{f} {"present" if h else "ABSENT"}'
                  for f, h in zip(fs, have)) + ')')
        return False
    bad = []
    for st in ('9i', '9j'):
        pr, lr = paths(st, ref, seed, law)
        z = np.load(pr)
        e_, w_ = float(z['eta']), float(z['wr'])
        if e_ != 1.05 or w_ != wr:
            bad.append(f'{st} eta {e_:g} wr {w_:g} not 1.05, {wr:g}')
        k = z['STD' if st == '9i' else 'STDX']
        if len(k.shape) <= KW_AX or k.shape[KW_AX] != len(KW_NEW):
            bad.append(f'{st} wobble axis {k.shape} not {len(KW_NEW)} nodes')
    if bad:
        print(f"I0 check {new} vs {ref} cell {seed} {law}: FAIL (the "
              f"reference is not at the same weight and wobble grid: "
              + '; '.join(bad) + ')')
        return False
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ok = i0(new, seed, law, ref)
    print(buf.getvalue().strip().replace('\n', ' ')
          + f' [reference at eta 1.05, wr {wr:g}, {len(KW_NEW)} wobble nodes]')
    return ok


def main():
    a = sys.argv[1:]
    # the paths are relative to the repository root; elsewhere every
    # reference would look absent and I0 would say NO REFERENCE falsely
    if not (os.path.isdir('data') and os.path.isfile('calcs/stage4qm.sh')):
        raise SystemExit('stage4qm_checks: run from the repository root')
    if len(a) == 7 and a[0] == 'W0':
        ok = w0x(a[1], a[2], a[3], a[4], float(a[5]), float(a[6]))
    elif len(a) == 6 and a[0] == 'I0':
        ok = i0m(a[1], a[2], a[3], a[4], float(a[5]))
    else:
        raise SystemExit('usage: stage4qm_checks.py W0 NEW SEED LAW SHAPEREF '
                         'ETA WR | I0 NEW SEED LAW IDREF WR')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
