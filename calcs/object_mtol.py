"""object_mtol.py: the mass-to-light check of OBJECT-TABLE.md (dated addition of 2026-12-13)

The fits of this program take a mass-to-light ratio of 0.5 at 3.6 micron for every stellar
disk. The z0MGS table (Leroy et al. 2019) carries a W1 mass-to-light ratio for each galaxy
(column MTOL, 0.2 to 0.5, lower in active galaxies).

Part 1, FIRST HALF ONLY (a look outside the family): the level of each disk recomputed with
        its stellar disk term multiplied by MTOL/0.5, against log_w3_w1 at equal speed.
Part 2, the whole sample, fit parameters and likelihoods only: the August instrument
        (calcs/stage8y_pressure.py executed up to its checks) with each galaxy's disk term
        multiplied by MTOL over the median MTOL, against the fit as it is; control by dealing
        the MTOL values at random among the galaxies 20 times.
No measure of a single galaxy is printed or written.

usage, from the repository root:
    py -I -X utf8 calcs/object_mtol.py data/object_round2.csv \
        data/ext_seed/z0mgs/z0mgsdr1index_mtol.csv data/object_mtol.txt
the MTOL file: https://irsa.ipac.caltech.edu/TAP/sync with
    QUERY = SELECT pgc, mtol, method_mtol FROM z0mgsdr1index   and   FORMAT = CSV
"""
import csv
import datetime
import importlib.util
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


OT = module('object_table')

UPS = 0.5                           # the fixed value of the program's fits
NDEAL, SEED_DEAL, SEED_LOOK = 20, 1216, 1217
MARK = 10.0
KS, SEED_K = (-0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0), 1218      # the extension
AUG = (-1.309, 1.337)               # the August dials of the two classes

LINES, CHECKS = [], []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def profile(E, gals, lg):
    """the loop of the August estimator lam_hat_fast, keeping the lowest point of the profile and its fit"""
    cat, lab, svec, ninst = E['make_instance'](gals)
    prof, ths, th = [], [], None
    for lam in E['LGB']:
        starts = (([list(th)] if th is not None else []) + [[math.log10(E['A0_FID']), 1.0, 0.08]])
        best = None
        for th0 in starts:
            b = minimize(lambda t: E['m2ll_fast'](t, lam, cat, lab, svec, ninst, lg), th0, method='Nelder-Mead',
                         options=dict(maxiter=4000, xatol=1e-6, fatol=1e-7))
            if best is None or b.fun < best.fun:
                best = b
        prof.append(best.fun)
        th = best.x
        ths.append(best.x)
    i = int(np.argmin(prof))
    return float(prof[i]), ths[i], float(E['LGB'][i])


def fit_line(E, tag, gals, lg):
    m2, th, lam_grid = profile(E, gals, lg)
    lh, lo, hi = E['lam_hat_fast'](E['make_instance'](gals), lg)
    out(f"    {tag:34s} dial {lh:+.3f}{'*' if (lo or hi) else ' '}  a0 {10 ** th[0] / 1e-10:5.2f}e-10  disk factor {th[1]:5.2f}  "
        f"scatter {th[2]:.3f}  -2 ln L {m2:10.2f}")
    return m2, lh, lam_grid


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    E = OT.SG.august()
    dk = OT.split('disk', OT.disks(E))
    OT.merge(dk, sys.argv[1])
    with open(sys.argv[1], encoding='utf-8', newline='') as f:
        pgc = {x['name']: x['pgc'] for x in csv.DictReader(f) if x['kind'] == 'disk'}
    with open(sys.argv[2], encoding='utf-8', newline='') as f:
        mt = {x['pgc'].strip(): float(x['mtol']) for x in csv.DictReader(f) if x['mtol'].strip() not in ('', 'null', 'nan')}
    for r in dk:
        p = pgc.get(r['name'], '')
        if p != '' and p in mt:
            r['mtol'] = mt[p]
    have = [r for r in dk if 'mtol' in r]
    med = float(np.median([r['mtol'] for r in have]))
    out()
    out(f"object_mtol.py, run {stamp}")
    out("the mass-to-light check; plan: OBJECT-TABLE.md, dated addition of 2026-12-13; moves no credence")
    out(f"disks with a published W1 mass-to-light ratio (by PGC number): {len(have)} of {len(dk)}; "
        f"first half {sum(r['half'] == 'first' for r in have)}, locked half {sum(r['half'] == 'locked' for r in have)}; "
        f"range {min(r['mtol'] for r in have):.2f} to {max(r['mtol'] for r in have):.2f}, median {med:.3f}")
    lg0, base = E['LGOBS0'], E['g_dsk'].copy()
    GD = [r['_g'] for r in have if r['gas_dominated']]
    DD = [r['_g'] for r in have if not r['gas_dominated']]
    ALL = GD + DD

    lh_gd = E['lam_hat_fast'](E['make_instance'](E['GD_LIST']), lg0)[0]
    lh_dd = E['lam_hat_fast'](E['make_instance'](E['DD_LIST']), lg0)[0]
    g_gd, g_dd = profile(E, E['GD_LIST'], lg0)[2], profile(E, E['DD_LIST'], lg0)[2]
    check('the August dials of the two whole classes, and this script\'s profile has its lowest point beside them',
          abs(lh_gd - AUG[0]) <= 0.002 and abs(lh_dd - AUG[1]) <= 0.002 and abs(g_gd - lh_gd) <= 0.25 and abs(g_dd - lh_dd) <= 0.25,
          f"{lh_gd:+.3f} and {lh_dd:+.3f}; lowest grid points {g_gd:+.2f} and {g_dd:+.2f}")
    if not CHECKS[-1]:
        out("the check failed: nothing further is computed")
        return 1
    out()

    out("PART 1, FIRST HALF ONLY: does the published ratio take away the trend of candidate 2?")
    first = [r for r in have if r['half'] == 'first']
    for r in first:
        OT.disk_oddness(E, r)
        idx = E['GIDX'][r['_g']]
        gn = E['g_gas'][idx] + base[idx] * (r['mtol'] / UPS) + E['g_bul'][idx]
        r['level_lit'] = float(np.median(lg0[idx] - np.log10(gn * E['nu_be'](gn / E['A0_FID']))))
    rng = np.random.default_rng(SEED_LOOK)
    x, v = OT.col(first, 'log_w3_w1'), OT.col(first, 'V')
    a = OT.partial_multi(x, OT.col(first, 'level'), [v], rng)
    b = OT.partial_multi(x, OT.col(first, 'level_lit'), [v], rng)
    c = OT.partial_multi(OT.col(first, 'mtol'), OT.col(first, 'level'), [v], rng)
    out(f"  the level with 0.5 for all, against log_w3_w1 at equal speed, {a[0]} disks:        {a[1]:+.3f} (p {a[2]:.4f})")
    out(f"  look 173: the level with the published ratio, same disks:                       {b[1]:+.3f} (p {b[2]:.4f})")
    out(f"  look 174 (added to the plan's one): the level with 0.5, against the ratio itself: {c[1]:+.3f} (p {c[2]:.4f}), {c[0]} disks")
    moved = abs(b[1]) <= 0.5 * abs(a[1])
    out(f"  stated in advance: the trend moves at least half of the way to zero if the published ratio is its reason: "
        f"{'it does' if moved else 'it does not'}")
    out()

    out("PART 2, THE WHOLE SAMPLE (fit parameters and likelihoods only)")
    out("  the disk term as it is (0.5 for all)")
    res = {}
    for tag, gals in (('all disks with the ratio', ALL), ('gas-dominated among them', GD), ('disk-dominated among them', DD)):
        res[(tag, 0)] = fit_line(E, f"{tag} ({len(gals)})", gals, lg0)
    scale = np.ones_like(base)
    for r in have:
        scale[E['GIDX'][r['_g']]] = r['mtol'] / med
    E['g_dsk'] = base * scale
    out("  each disk term multiplied by its published ratio over the median")
    for tag, gals in (('all disks with the ratio', ALL), ('gas-dominated among them', GD), ('disk-dominated among them', DD)):
        res[(tag, 1)] = fit_line(E, f"{tag} ({len(gals)})", gals, lg0)
    d_real = res[('all disks with the ratio', 1)][0] - res[('all disks with the ratio', 0)][0]
    out(f"  change of -2 ln L for all disks with the ratio: {d_real:+.2f} (negative: the published ratio fits better)")
    rng2 = np.random.default_rng(SEED_DEAL)
    vals, deals = np.array([r['mtol'] for r in have]), []
    for _ in range(NDEAL):
        perm = rng2.permutation(len(have))
        scale = np.ones_like(base)
        for r, j in zip(have, perm):
            scale[E['GIDX'][r['_g']]] = vals[j] / med
        E['g_dsk'] = base * scale
        deals.append(profile(E, ALL, lg0)[0] - res[('all disks with the ratio', 0)][0])
    E['g_dsk'] = base
    deals = np.array(deals)
    beaten = int(np.sum(deals > d_real))
    out(f"  the ratios dealt at random among the galaxies, {NDEAL} times: change of -2 ln L from {deals.min():+.2f} to {deals.max():+.2f}, "
        f"median {np.median(deals):+.2f}; the real assignment does better than {beaten} of {NDEAL}")
    if d_real <= -MARK and beaten >= NDEAL - 1:
        v = 'HELPS'
    elif d_real >= MARK:
        v = 'HURTS'
    else:
        v = 'NO DIFFERENCE'
    out(f"  VERDICT: the published mass-to-light ratio {v}; forecasts of the plan: HELPS 0.45, NO DIFFERENCE 0.40, HURTS 0.15")
    out("  (* a dial at an edge of its grid)")
    out()

    out("PART 3 (extension of 2026-12-13): a weaker dependence, each disk term times (ratio/median)^k")
    ratio = np.ones_like(base)
    for r in have:
        ratio[E['GIDX'][r['_g']]] = r['mtol'] / med
    m2 = {}
    for k in KS:
        E['g_dsk'] = base * ratio ** k
        m2[k], th, _ = profile(E, ALL, lg0)
        lh = E['lam_hat_fast'](E['make_instance'](ALL), lg0)[0]
        out(f"    k = {k:+.2f}: -2 ln L {m2[k]:10.2f}  change against k = 0: {m2[k] - res[('all disks with the ratio', 0)][0]:+8.2f}  "
            f"dial {lh:+.3f}  a0 {10 ** th[0] / 1e-10:5.2f}e-10  disk factor {th[1]:5.2f}")
    check('k = 0 and k = 1 return the two fits of part 2',
          abs(m2[0.0] - res[('all disks with the ratio', 0)][0]) < 0.01 and abs(m2[1.0] - res[('all disks with the ratio', 1)][0]) < 0.01,
          f"{m2[0.0]:.2f} and {m2[1.0]:.2f}")
    kb = min((k for k in KS if k != 0.0), key=lambda k: m2[k])
    d_best = m2[kb] - m2[0.0]
    rng3, deals3 = np.random.default_rng(SEED_K), []
    for _ in range(NDEAL):
        perm = rng3.permutation(len(have))
        sc = np.ones_like(base)
        for r, j in zip(have, perm):
            sc[E['GIDX'][r['_g']]] = (vals[j] / med) ** kb
        E['g_dsk'] = base * sc
        deals3.append(profile(E, ALL, lg0)[0] - m2[0.0])
    E['g_dsk'] = base
    deals3 = np.array(deals3)
    beat3 = int(np.sum(deals3 > d_best))
    out(f"  best k other than 0: {kb:+.2f}, change of -2 ln L {d_best:+.2f}; random dealings at that k: {deals3.min():+.2f} to {deals3.max():+.2f}, "
        f"median {np.median(deals3):+.2f}; the real assignment does better than {beat3} of {NDEAL}")
    v3 = 'A WEAKER DEPENDENCE HELPS' if (d_best <= -MARK and beat3 >= NDEAL - 1) else 'NONE HELPS'
    out(f"  VERDICT of the extension: {v3}; forecast HELPS 0.25")
    out()
    nfail = sum(not c for c in CHECKS)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    return 1 if nfail else 0


if __name__ == '__main__':
    sys.exit(main())
