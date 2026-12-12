"""object_locked.py: the first locked test of the object table (OBJECT-TABLE.md, section 7)

The two candidates of the dated addition of 2026-12-12 "the candidates of the first locked
test", committed before this script existed:
  1  disks, the level against theta1 (tidal index), falling, V held fixed
  2  disks, the level against log_w3_w1 (W3 over W1 flux), falling, V held fixed

The script first reproduces, with the same function on the FIRST half, the two correlations
printed in data/object_table.txt, and stops if it does not. Only then are the levels of the
locked disks computed, in memory. It prints for each candidate the number of objects, the
correlation, the one-sided p and the verdict, and nothing else: no level of a locked galaxy
is printed or written. It is run once.

usage, from the repository root:
    py -I -X utf8 calcs/object_locked.py data/object_round2.csv data/object_locked.txt
    py -I -X utf8 calcs/object_locked.py data/object_round2.csv check      (first half only)
"""
import datetime
import importlib.util
import os
import sys

import numpy as np
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


OT = module('object_table')

CANDIDATES = (('1', 'theta1', -0.512, 27), ('2', 'log_w3_w1', -0.363, 50))   # property, first-half value, locked n
FIRST_P = (0.0083, 0.0060)           # the two-sided p of the first half, data/object_table.txt looks 132 and 130
MEASURE, CONTROL = 'level', 'V'
NPERM, SEED, ALPHA, NTESTS = 10000, 1214, 0.05, 6

LINES = []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def residual_pair(rows, prop):
    """section 6 with the control held fixed: ranks of the property and of the level, each replaced by
    its residuals from an unweighted least-squares line on the ranks of V; both standardized"""
    x, y, c = OT.col(rows, prop), OT.col(rows, MEASURE), OT.col(rows, CONTROL)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(c)
    rx, ry, rc = rankdata(x[ok]), rankdata(y[ok]), rankdata(c[ok])
    ex = rx - np.polyval(np.polyfit(rc, rx, 1), rc)
    ey = ry - np.polyval(np.polyfit(rc, ry, 1), rc)
    return OT.standard(ex), OT.standard(ey), int(ok.sum())


def falling_p(a, b, rng):
    """the correlation of the two residual sets and its one-sided p for a FALLING trend: the share of
    reorderings of the level residuals whose correlation is at or below the one observed"""
    obs = float(np.mean(a * b))
    idx = np.argsort(rng.random((NPERM, len(b))), axis=1)
    sims = (a[None, :] * b[idx]).mean(axis=1)
    return obs, (int(np.sum(sims <= obs + 1e-12)) + 1) / (NPERM + 1)


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    only_check = sys.argv[2] == 'check'
    E = OT.SG.august()
    dk = OT.split('disk', OT.disks(E))
    OT.merge(dk, sys.argv[1])
    first = [r for r in dk if r['half'] == 'first']
    locked = [r for r in dk if r['half'] == 'locked']
    for r in first:
        OT.disk_oddness(E, r)
    out()
    out(f"object_locked.py, run {stamp}")
    out("the first locked test of the object table; candidates and rules: OBJECT-TABLE.md; moves no credence")
    out()
    good = True
    rng0 = np.random.default_rng(SEED + 1000)      # for the first half only; the test has its own
    for (tag, prop, ref, n_locked), two_sided in zip(CANDIDATES, FIRST_P):
        a, b, n = residual_pair(first, prop)
        rho, p1 = falling_p(a, b, rng0)
        ok = abs(rho - ref) < 0.0006
        good = good and ok
        out(f"  CHECK {'pass' if ok else 'FAIL'}: the function on the first half gives the printed value for candidate {tag} "
            f"({prop}: {rho:+.3f} against {ref:+.3f}, {n} galaxies)")
        ok = 0.3 * two_sided <= p1 <= 0.8 * two_sided
        good = good and ok
        out(f"  CHECK {'pass' if ok else 'FAIL'}: the one-sided p on the first half is about half the two-sided p printed there "
            f"({p1:.4f} against {two_sided:.4f})")
    for tag, prop, ref, n_locked in CANDIDATES:
        n = int(np.isfinite(OT.col(locked, prop)).sum())
        ok = n == n_locked
        good = good and ok
        out(f"  CHECK {'pass' if ok else 'FAIL'}: the locked disks that carry {prop} are those of the table's count ({n} against {n_locked})")
    if not good:
        out("a check failed: the locked half is not touched")
        return 1
    if only_check:
        out("check only: the locked half is not touched")
        return 0
    for r in locked:
        OT.disk_oddness(E, r)                      # in memory only
    out()
    rng = np.random.default_rng(SEED)
    for tag, prop, ref, n_locked in CANDIDATES:
        a, b, n = residual_pair(locked, prop)
        obs, p = falling_p(a, b, rng)
        v = 'CONFIRMED' if p < ALPHA / NTESTS else 'NOT CONFIRMED'
        out(f"CANDIDATE {tag}: disks, the level against {prop}, falling, V held fixed; locked half, {n} galaxies: "
            f"rank correlation {obs:+.3f}, one-sided p {p:.4f} (limit {ALPHA / NTESTS:.5f}): {v}; first half {ref:+.3f}")
    out()
    out("tests spent on the locked half: 2 of 6")
    with open(sys.argv[2], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
