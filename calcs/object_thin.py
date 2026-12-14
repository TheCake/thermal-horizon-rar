"""object_thin.py: would the gas-dominated disks of the middle band of speed in the FIRST half of the object table
still ask for a heavy stellar disk if their curves had no more points, and no more reach, than the medians of the
locked half?  Nothing of the locked half is computed but two medians of properties.

plan: OBJECT-TABLE.md, dated addition of 2026-12-14, committed before this script existed
the measure, its grid and its penalty are those of calcs/object_own.py, whose functions are imported

usage, from the repository root:
    py -I -X utf8 calcs/object_thin.py data/object_table.csv data/object_own.csv data/object_thin.txt
"""
import csv
import datetime
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


OO = module('object_own')
OT, S2, SB = OO.OT, OO.S2, OO.SB
DGRID, A0H, FOPEN, SIGMA = OO.DGRID, OO.A0H, OO.FOPEN, OO.SIGMA
out, check, LINES, CHECKS = OO.out, OO.check, OO.LINES, OO.CHECKS

SEED4, NDRAW = 1215, 2000
NS = (3, 4, 5, 6, 8, 10, 12)
NREAD = 5                          # the n at which the line is read (the locked half's median number of points)
RCUT = 5.502                       # the locked half's median last radius, in disk scale lengths (checked below)
LO, HI = 0.35, 0.60                # the line of the plan
KEYS = ('gg', 'gd', 'gb', 's2', 'lg')
TEXT = {'T': 'T   inside 5.502 scale lengths, then n at random', 'R': 'R   n of all the points at random',
        'E': 'E   n points spread evenly by rank (one curve)', 'T2': 'T2  as T, the error of every point doubled'}


def one(E, g):
    """the points of one galaxy as the instance of seed_bands holds them, with their radii"""
    cat, _, svec, _ = E['make_instance']([g])
    P = dict(gg=E['g_gas'][cat], gd=E['g_dsk'][cat], gb=E['g_bul'][cat], s2=E['sig2'][cat], lg=E['LGOBS0'][cat])
    P['r'], P['sv'] = E['rkpc'][cat], float(svec[0])
    return P


def stack(P, subs, err=1.0):
    """an instance whose galaxies are the given subsets of one galaxy's points, each with that galaxy's vertical width"""
    idx = np.concatenate(subs)
    I = {k: P[k][idx] for k in KEYS}
    if err != 1.0:
        I['s2'] = I['s2']*err*err
    I['lab'] = np.repeat(np.arange(len(subs)), [len(s) for s in subs])
    I['svec'] = np.full(len(subs), P['sv'])
    I['n'] = len(subs)
    return I


def subsets(P, scheme, n, rcut, rng):
    """the index arrays of one thinning of one galaxy, and whether the curve (or its inner part) was kept whole"""
    order = np.argsort(P['r'], kind='stable')
    if scheme == 'T':
        inside = order[P['r'][order] <= rcut]
        pool = inside if len(inside) >= n else order[:n]
    else:
        pool = order
    if len(pool) <= n:
        return [np.sort(pool)], True
    if scheme == 'E':
        return [pool[np.unique(np.round(np.linspace(0, len(pool) - 1, n)).astype(int))]], False
    pick = np.argsort(rng.random((NDRAW, len(pool))), axis=1)[:, :n]
    return [pool[p] for p in pick], False


def asks(E, I, th, lam):
    """for each galaxy of the instance: is the lowest grid value of its own factor above 2 (the tenth note's count);
    and the number of galaxies with every value of the grid refused (they would count as not asking)"""
    tot = OO.table(E, I, th, lam, SIGMA)
    k = OO.lowest(tot)[0]
    return 10.0**DGRID[k] > 2.0, int(np.sum(~np.isfinite(tot).any(axis=0)))


def chance(f):
    """nine disks that each ask with probability f show at most one"""
    return (1.0 - f)**9 + 9.0*f*(1.0 - f)**8


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    E = SB.engine()
    out()
    out(f"object_thin.py, run {stamp}")
    out("thinning the curves of the gas-dominated disks of the middle band, first half of the object table only;")
    out("plan: OBJECT-TABLE.md, dated addition of 2026-12-14; spends no locked test; moves no credence")
    out()
    rows = OT.split('disk', OT.disks(E))
    with open(sys.argv[1], encoding='utf-8', newline='') as f:
        ref = {x['name']: x['half'] for x in csv.DictReader(f) if x['kind'] == 'disk'}
    same = sum(ref.get(r['name']) == r['half'] for r in rows)
    check('the halves are those of the object table', len(rows) == 149 and len(ref) == 149 and same == 149, f"{same} of {len(rows)}")
    vthr = E['VTHR']
    band = [r for r in rows if r['gas_dominated'] == 1 and r['V'] > vthr]
    gm = sorted([r for r in band if r['half'] == 'first'], key=lambda r: r['V'])
    lk = [r for r in band if r['half'] == 'locked']
    nmed, rmed = float(np.median(OT.col(lk, 'n_points'))), float(np.median(OT.col(lk, 'rlast_over_rdisk')))
    check('the band, and the two medians of properties taken from the locked half, are those of the plan',
          len(band) == 19 and len(gm) == 10 and len(lk) == 9 and nmed == float(NREAD) and abs(rmed - RCUT) < 5e-4,
          f"{len(band)} disks, {len(gm)} first, {len(lk)} locked; median points {nmed:.1f}, median last radius {rmed:.3f} scale lengths")
    check('every disk that is thinned is of the first half and has a disk scale length',
          all(r['half'] == 'first' and r['Rdisk'] > 0 for r in gm), f"{len(gm)} disks")

    # the three settings on record, each computed again as it was
    S, _ = S2.groups(E)
    prof, ths = S2.profile_h(E, S2.inst(E, S[S2.GDM]), A0H, 1.0, FOPEN, SIGMA)
    lam3, flag3, i3 = SB.read(prof, S2.GRID)
    check("setting (a): the tenth note's fit of the band comes back (the 19 in aggregate, a0 held, the set's factor at 1)",
          flag3 == '' and abs(lam3 - 0.178) < 0.002 and sorted(S[S2.GDM]) == sorted(r['_g'] for r in band), f"dial {lam3:+.3f} against +0.178")
    if not all(CHECKS):
        out()
        out("A CHECK FAILED: nothing is thinned")
        return 1
    tha, lama = [A0H, 1.0, float(ths[i3][2])], float(S2.GRID[i3])
    check('setting (a): the grid value of the dial and the scatter are those on record', lama == 0.25 and f"{tha[2]:.4f}" == '0.0221',
          f"dial on the grid {lama:+.2f}, scatter {tha[2]:.4f} dex")
    iall = S2.inst(E, [r['_g'] for r in rows if r['gas_dominated'] == 1])
    s0, s1 = OO.scatter(E, iall, 0.0)[0], OO.scatter(E, iall, 1.0)[0]
    check('settings (b) and (c): the scatter of the kind is that on record', f"{s0:.4f}" == '0.0298' and f"{s1:.4f}" == '0.0314',
          f"{s0:.4f} (standard function), {s1:.4f} (ours)")
    SET = (('a', tha, lama), ('b', [A0H, 1.0, s0], 0.0), ('c', [A0H, 1.0, s1], 1.0))

    # the identity point: every point kept
    with open(sys.argv[2], encoding='utf-8', newline='') as f:
        run1 = {x['name']: x for x in csv.DictReader(f)}
    P = {r['name']: one(E, r['_g']) for r in gm}
    ifull = S2.inst(E, [r['_g'] for r in gm])
    mine = [stack(P[r['name']], [np.arange(len(P[r['name']]['r']))]) for r in gm]
    worst, alike, n_a, full_a = 0.0, True, 0, None
    for tag, th, lam in SET:
        tf = OO.table(E, ifull, th, lam, SIGMA)
        k, _, _, place = OO.lowest(tf)
        tm = np.column_stack([OO.table(E, i1, th, lam, SIGMA)[:, 0] for i1 in mine])
        fin = np.isfinite(tf)
        alike = alike and np.array_equal(fin, np.isfinite(tm)) and np.allclose(tf[fin], tm[fin], rtol=1e-12, atol=1e-9)
        if tag == 'a':
            full_a = 10.0**DGRID[k]
            n_a = int(np.sum(full_a > 2))
        else:
            q = 'own0' if tag == 'b' else 'own1'
            worst = max(worst, max(abs(place[j] - float(run1[r['name']][q])) for j, r in enumerate(gm)))
    check('identity point: with every point kept the own factors of data/object_own.csv come back (settings (b), (c))',
          worst < 6e-5, f"{len(gm)} disks, largest difference {worst:.1e} dex")
    check('identity point: setting (a) gives 9 of 10 above twice', n_a == 9, f"{n_a} of {len(gm)}")
    check("the script's own stacking of a galaxy's points equals the instance of seed_bands2", alike, 'every point kept, three settings')
    p0 = P[gm[0]['name']]
    all0 = np.arange(len(p0['r']))
    t1, t2 = OO.table(E, stack(p0, [all0]), tha, lama, SIGMA), OO.table(E, stack(p0, [all0, all0]), tha, lama, SIGMA)
    check('a stack of two copies of a curve gives two columns equal to the single one, and doubled errors are four times the variance',
          t2.shape[1] == 2 and np.array_equal(t2[:, 0], t1[:, 0]) and np.array_equal(t2[:, 1], t1[:, 0])
          and np.array_equal(stack(p0, [all0], 2.0)['s2'], 4.0*p0['s2']), f"{gm[0]['name']}, setting (a)")
    if not all(CHECKS):
        out()
        out("A CHECK FAILED: nothing is thinned")
        return 1
    out()
    out(f"THE TEN, by speed (setting (a): dial {lama:+.2f}, scatter {tha[2]:.4f} dex; own factor = lowest grid value, every point kept)")
    out("    name          V   points  inside 5.502 Rd  last radius/Rd  range of log y   own factor")
    for j, r in enumerate(gm):
        p = P[r['name']]
        out(f"    {r['name']:11s} {r['V']:5.1f}  {len(p['r']):5d}  {int(np.sum(p['r'] <= RCUT*r['Rdisk'])):9d}  {r['rlast_over_rdisk']:14.2f}  "
            f"{r['range_logy']:12.3f}  {full_a[j]:9.2f}")
    out(f"    medians of the ten: points {np.median([len(P[r['name']]['r']) for r in gm]):.1f}, last radius "
        f"{np.median(OT.col(gm, 'rlast_over_rdisk')):.2f} Rd, range {np.median(OT.col(gm, 'range_logy')):.3f} dex; of the locked nine "
        f"(properties): {nmed:.0f} points, {rmed:.2f} Rd, {np.median(OT.col(lk, 'range_logy')):.3f} dex")

    # the thinnings: the same draws serve the three settings; T2 is T with the errors doubled
    rng = np.random.default_rng(SEED4)
    res, prop, dead = {}, {}, 0
    for scheme in ('T', 'R', 'E'):
        for n in NS:
            sh = {tag: [] for tag, _, _ in SET}
            sh2 = {tag: [] for tag, _, _ in SET}
            rg, rl, whole = [], [], 0
            for r in gm:
                p = P[r['name']]
                subs, kept = subsets(p, scheme, n, RCUT*r['Rdisk'], rng)
                whole += int(kept)
                ly = np.log10((p['gg'] + p['gd'] + p['gb'])/E['A0_FID'])
                rg.append(float(np.median([np.ptp(ly[s]) for s in subs])))
                rl.append(float(np.median([p['r'][s].max() for s in subs]))/r['Rdisk'])
                inst = stack(p, subs)
                for tag, th, lam in SET:
                    a, nb = asks(E, inst, th, lam)
                    sh[tag].append(float(np.mean(a)))
                    dead += nb
                if scheme == 'T':
                    inst2 = stack(p, subs, err=2.0)
                    for tag, th, lam in SET:
                        a, nb = asks(E, inst2, th, lam)
                        sh2[tag].append(float(np.mean(a)))
                        dead += nb
            for tag, _, _ in SET:
                res[(scheme, n, tag)] = np.array(sh[tag])
                if scheme == 'T':
                    res[('T2', n, tag)] = np.array(sh2[tag])
            prop[(scheme, n)] = (float(np.median(rg)), float(np.median(rl)), whole)
    prop.update({('T2', n): prop[('T', n)] for n in NS})
    out()
    check('no thinned curve has every value of the grid refused (such a curve would count as not asking)', dead == 0, f"{dead} curves")

    out()
    out("SETTING (a), the one the line is read in: the share of draws that ask, galaxy by galaxy (order as above), f their mean,")
    out("    the chance that nine such disks show at most one, and the medians over the ten of the thinned curves' range of log y")
    out("    and last radius (whole = disks whose curve, or whose inner part, has no more than n points and is not drawn)")
    for scheme in ('T', 'R', 'E', 'T2'):
        out(f"  {TEXT[scheme]}")
        out("      n     f   chance   range  last/Rd whole | " + ' '.join(f"{r['name'][0] + r['name'][-4:]:>5s}" for r in gm))
        for n in NS:
            x = res[(scheme, n, 'a')]
            f = float(np.mean(x))
            out(f"     {n:2d}  {f:.3f}  {chance(f):.4f}  {prop[(scheme, n)][0]:.3f}  {prop[(scheme, n)][1]:6.2f}  {prop[(scheme, n)][2]:4d}  | "
                + ' '.join(f"{v:5.2f}" for v in x))
    out()
    out("SETTINGS (b) the standard function and (c) ours, each with the scatter of the kind: f at each n (these decide nothing)")
    out("      thinning  setting  " + ' '.join(f"n={n:<3d}" for n in NS))
    for scheme in ('T', 'R', 'E', 'T2'):
        for tag in ('b', 'c'):
            out(f"      {scheme:8s}  ({tag})      " + ' '.join(f"{float(np.mean(res[(scheme, n, tag)])):.3f}" for n in NS))
    out()
    ft, fr = float(np.mean(res[('T', NREAD, 'a')])), float(np.mean(res[('R', NREAD, 'a')]))
    verdict = 'DATA DEPTH IS ENOUGH' if max(ft, fr) <= LO else 'DATA DEPTH IS NOT ENOUGH' if min(ft, fr) >= HI else 'UNDECIDED'
    out("MARK")
    out(f"  setting (a), n = {NREAD}: f = {ft:.3f} on T (chance of at most one in nine {chance(ft):.4f}) and {fr:.3f} on R ({chance(fr):.4f}): {verdict}")
    out(f"  (enough: both at most {LO:.2f}; not enough: both at least {HI:.2f}; forecast: not enough 0.55, undecided 0.35, enough 0.10)")
    out()
    out(f"checks: {sum(CHECKS)} of {len(CHECKS)} pass")
    return 0 if all(CHECKS) else 1


if __name__ == '__main__':
    code = 1
    try:
        code = main()
    finally:
        with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(LINES) + '\n')
    sys.exit(code)
