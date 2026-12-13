"""object_own.py: a third measure for the disks of the object table, FIRST HALF ONLY
(dated addition of 2026-12-13 to OBJECT-TABLE.md; eleventh note to Addendum 4 of PAPER4-SEED.md)

OWN. With the acceleration scale held at 1.2e-10 m/s2 and the function fixed, the stellar disk
term of a galaxy is multiplied by 10^delta, delta on the grid of calcs/seed_bands2.py under the
penalty (delta/0.3)^2, the vertical offset of the galaxy marginalised as in the August instrument.
The intrinsic scatter is fitted on the whole kind (both halves in aggregate, a parameter of the
set). OWN0 with the standard function (dial 0), OWN1 with our function (dial 1). GAIN = the fall
of -2 ln L, penalty included, from delta = 0 to the lowest grid value.

Two new properties for every disk: gas_out (the share of points at which the gas pulls outward)
and pts_2rd (the number of points inside two disk scale lengths).

No OWN of a disk of the locked half is extracted, printed or written.

usage, from the repository root:
    py -I -X utf8 calcs/object_own.py data/object_round2.csv data/object_table.csv \
        data/object_own.txt data/object_own.csv
the additions declared in the first outcome (they read data/object_own.csv and do not write it):
    py -I -X utf8 calcs/object_own.py data/object_round2.csv data/object_table.csv \
        data/object_own_added.txt data/object_own.csv added
"""
import csv
import datetime
import importlib.util
import os
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import hypergeom, rankdata

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


OT = module('object_table')
S2 = module('seed_bands2')
SB = S2.SB

DGRID, A0H, FOPEN = S2.DGRID, S2.A0H, S2.FOPEN
STEP = 0.06                                   # the step of DGRID
SIGMA, SEED3, LOOK0 = 0.3, 1214, 172
NEW = ('gas_out', 'pts_2rd')
# as for the level (first dated addition of OBJECT-TABLE.md, and the second round)
MECH_OWN = ('D', 'Inc', 'L36', 'Reff', 'SBeff', 'Rdisk', 'SBdisk', 'MHI', 'RHI', 'gas_to_star', 'med_logy',
            'rlast_over_rdisk', 'B_minus_36', 'theta_eff')
KNOWN_OWN = ('gas_share', 'gas_dominated', 'V')
# the looks inside the gas-dominated disks of the first half: property, expected sign, reading
HYP = (('gas_out', +1, 'unseen gas'), ('log_w3_w1', +1, 'unseen gas'), ('SBdisk', +1, 'unseen gas'),
       ('hubble_flow_distance', +1, 'distance'), ('D', 0, 'distance'),
       ('theta_eff', +1, 'resolution'), ('pts_2rd', +1, 'resolution'),
       ('Inc', 0, 'geometry'), ('Q', 0, 'data'), ('T', 0, 'data'))

out, check, LINES, CHECKS = OT.out, OT.check, OT.LINES, OT.CHECKS


def label(k):
    return 'MECHANICAL' if k in MECH_OWN else 'KNOWN' if k in KNOWN_OWN else ''


def table(E, I, th, lam, sigma):
    """the table of seed_bands2.m2ll_h before its minimum: -2 ln L of each galaxy at each delta of DGRID,
    penalty included; inf where the delta is not allowed"""
    la0, f, s_int = th
    a0 = 10**la0
    K, n, lab = len(DGRID), I['n'], I['lab']
    gN = I['gg'][None, :] + (f*10.0**DGRID)[:, None]*I['gd'][None, :] + I['gb'][None, :]
    bad = gN <= 0
    nv = E['nu_lam'](np.where(bad, 1.0, gN)/a0, lam)
    bad |= nv <= 0.05
    v = I['s2'] + s_int*s_int
    iv = 1.0/v
    a = np.where(bad, 0.0, I['lg'][None, :] - np.log10(np.where(bad, 1.0, gN*nv)))
    lab2 = (lab[None, :] + n*np.arange(K)[:, None]).ravel()
    Sa = np.bincount(lab2, weights=(a*iv).ravel(), minlength=K*n).reshape(K, n)
    Saa = np.bincount(lab2, weights=(a*a*iv).ravel(), minlength=K*n).reshape(K, n)
    nbad = np.bincount(lab2, weights=bad.ravel().astype(float), minlength=K*n).reshape(K, n) if bad.any() else 0.0
    Siv = np.bincount(lab, weights=iv, minlength=n)
    Slv = np.bincount(lab, weights=np.log(v), minlength=n)
    s2 = I['svec']*I['svec']
    on = I['svec'] > 1e-4
    res = np.where(on[None, :], Saa - Sa*Sa/(Siv + 1.0/np.maximum(s2, 1e-30))[None, :] + (Slv + np.log(1.0 + s2*Siv))[None, :],
                   Saa + Slv[None, :])
    tot = res + (DGRID[:, None]/sigma)**2
    if bad.any():
        tot = np.where(nbad > 0, np.inf, tot)
    return tot


def lowest(tot):
    """for each galaxy: the grid position of the minimum, the grid value, the value and the place of the
    parabola through the lowest three (the value as in seed_bands2.m2ll_h)"""
    K, n = tot.shape
    k, ar = np.argmin(tot, axis=0), np.arange(n)
    best = tot[k, ar]
    with np.errstate(invalid='ignore'):
        ym, yp = tot[np.clip(k - 1, 0, K - 1), ar], tot[np.clip(k + 1, 0, K - 1), ar]
        den = yp + ym - 2.0*best
        ok = (k > 0) & (k < K - 1) & np.isfinite(ym) & np.isfinite(yp) & (den > 0)
        val = np.where(ok, best - (yp - ym)**2/(8.0*np.where(ok, den, 1.0)), best)
        place = DGRID[k] - np.where(ok, 0.5*STEP*(yp - ym)/np.where(ok, den, 1.0), 0.0)
    return k, best, val, place


def scatter(E, I, lam):
    """the intrinsic scatter of a whole kind with every galaxy's delta profiled, a0 held, the set's factor 1"""
    def fun(s):
        return S2.m2ll_h(E, I, [A0H, 1.0, s], lam, FOPEN, SIGMA)
    b = minimize_scalar(fun, bounds=(0.002, 0.39), method='bounded', options=dict(xatol=1e-7))
    sc = np.round(np.arange(0.01, 0.3901, 0.01), 2)
    return float(b.x), float(sc[int(np.argmin([fun(s) for s in sc]))])


def spearman(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(rankdata(a[ok]), rankdata(b[ok]))[0, 1])


def look(part, rows, k, y, c, rng, count, found, expect=0, reading=''):
    """one property against the measure: the plain look and the look at fixed V, numbered and kept"""
    res = OT.look_num(OT.col(rows, k), y, None if k == 'V' else c, rng)
    if res is None:
        out(f"       -  {k:22s} fewer than 8 objects with a value, or one value only: no look")
        return
    n, rho, p, part2 = res
    lb = label(k)
    count[0] += 1
    n0 = count[0]
    found.append(dict(p=p, rho=rho, k=k, part=part, given=False, label=lb, look=n0, expect=expect, reading=reading, n=n))
    tail = ''
    if part2 is not None:
        count[0] += 1
        tail = f"{part2[0]:+.3f}  {part2[1]:.4f}  (look {count[0]})"
        found.append(dict(p=part2[1], rho=part2[0], k=k, part=part, given=True, label=lb, look=count[0], expect=expect,
                          reading=reading, n=n))
    out(f"    {n0:4d}  {k:22s} {n:4d}  {rho:+.3f}  {p:.4f}  | {tail}{'  ' + lb if lb else ''}"
        f"{'  expected ' + ('+' if expect > 0 else '-') + ' (' + reading + ')' if expect else ''}")


def look2(part, rows, k, y, rng, count, found, expect=0, reading=''):
    res = OT.look_bin(OT.col(rows, k), y, rng)
    if res is None:
        out(f"       -  {k:22s} a group has fewer than {OT.MIN_GROUP} members, no look")
        return
    k1, k0, d, p = res
    lb = label(k)
    count[0] += 1
    found.append(dict(p=p, rho=d, k=k + ' (yes minus no)', part=part, given=False, label=lb, look=count[0], expect=expect,
                      reading=reading, n=k1 + k0))
    out(f"    {count[0]:4d}  {k:22s} {k1:3d}/{k0:<3d} median yes minus no {d:+.3f}  p {p:.4f}{'  ' + lb if lb else ''}"
        f"{'  expected ' + ('+' if expect > 0 else '-') + ' (' + reading + ')' if expect else ''}")


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    E = SB.engine()
    out()
    out(f"object_own.py, run {stamp}")
    out("a galaxy's own stellar disk factor, first half of the object table only; plan: OBJECT-TABLE.md, dated")
    out("addition of 2026-12-13; moves no credence")
    out()
    rows = OT.split('disk', OT.disks(E))
    nm = OT.merge(rows, sys.argv[1])
    with open(sys.argv[2], encoding='utf-8', newline='') as f:
        ref = {x['name']: x['half'] for x in csv.DictReader(f) if x['kind'] == 'disk'}
    same = sum(ref.get(r['name']) == r['half'] for r in rows)
    check('the halves are those of the object table', len(rows) == 149 and len(ref) == 149 and same == 149,
          f"{len(rows)} disks, {same} with the half of {sys.argv[2]}")
    ngd = sum(r['gas_dominated'] for r in rows)
    check('the kinds are those of paper 2 and every disk has its row of the second round', ngd == 38 and len(rows) - ngd == 111 and nm == 149,
          f"{ngd} gas-dominated, {len(rows) - ngd} disk-dominated; second-round rows matched for {nm}")
    for r in rows:
        idx = E['GIDX'][r['_g']]
        r['gas_out'] = float(np.mean(E['g_gas'][idx] < 0))
        r['pts_2rd'] = float(np.sum(E['rkpc'][idx] <= 2.0*r['Rdisk'])) if r['Rdisk'] > 0 else np.nan
    first = [r for r in rows if r['half'] == 'first']
    k0 = int(np.argmin(np.abs(DGRID)))
    check('the grid of delta holds zero and has the step used here', DGRID[k0] == 0.0 and abs(DGRID[1] - DGRID[0] - STEP) < 1e-12,
          f"{len(DGRID)} values from {DGRID[0]:+.2f} to {DGRID[-1]:+.2f}")
    out()
    out("THE SCATTER OF EACH KIND (both halves in aggregate) AND THE COPY OF THE LIKELIHOOD")
    for kname, flag in (('gas-dominated', 1), ('disk-dominated', 0)):
        fr = [r for r in first if r['gas_dominated'] == flag]
        Iall = S2.inst(E, [r['_g'] for r in rows if r['gas_dominated'] == flag])
        Ifirst = S2.inst(E, [r['_g'] for r in fr])
        Ilock = S2.inst(E, [r['_g'] for r in rows if r['gas_dominated'] == flag and r['half'] == 'locked'])
        check(f"{kname}: every galaxy of the first half has points", Ifirst['n'] == len(fr), f"{Ifirst['n']} of {len(fr)}")
        for tag, lam in (('0', 0.0), ('1', 1.0)):
            s, sscan = scatter(E, Iall, lam)
            th = [A0H, 1.0, s]
            whole = S2.m2ll_h(E, Iall, th, lam, FOPEN, SIGMA)
            part1 = S2.m2ll_h(E, Ifirst, th, lam, FOPEN, SIGMA)
            part2 = S2.m2ll_h(E, Ilock, th, lam, FOPEN, SIGMA)
            pos = S2.m2ll_h(E, Ifirst, th, lam, FOPEN, SIGMA, detail=True)
            tf = table(E, Ifirst, th, lam, SIGMA)
            k, best, val, place = lowest(tf)
            out(f"  {kname}, dial {lam:.0f}: scatter {s:.4f} dex (coarse scan {sscan:.2f}); -2 ln L of the kind {whole:.3f}")
            check(f"{kname}, dial {lam:.0f}: the scatter is inside its bounds and at the scan's minimum",
                  0.003 < s < 0.389 and abs(s - sscan) <= 0.0101, f"{s:.4f} against {sscan:.2f}")
            check(f"{kname}, dial {lam:.0f}: the copy equals seed_bands2 on the first half",
                  np.ndim(pos) == 1 and abs(float(np.sum(val)) - part1) <= 1e-9*abs(part1) and np.array_equal(DGRID[k], pos),
                  f"total differs by {abs(float(np.sum(val)) - part1):.1e}; lowest grid value at the same place for "
                  f"{int(np.sum(DGRID[k] == pos)) if np.ndim(pos) == 1 else 0} of {len(fr)}")
            check(f"{kname}, dial {lam:.0f}: the whole kind is the sum of its halves", abs(whole - part1 - part2) <= 1e-6*abs(whole),
                  f"difference {abs(whole - part1 - part2):.1e}")
            for j, r in enumerate(fr):
                r['own' + tag] = float(place[j])
                r['gain' + tag] = float(tf[k0, j] - best[j])
                # at an end of the grid, or beside a delta that is not allowed (no parabola there)
                r['end' + tag] = int(k[j] in (0, len(DGRID) - 1) or not np.isfinite(tf[max(k[j] - 1, 0), j])
                                     or not np.isfinite(tf[min(k[j] + 1, len(DGRID) - 1), j]))
    keys = ('own0', 'gain0', 'end0', 'own1', 'gain1', 'end1')
    leak = sum(1 for r in rows if r['half'] == 'locked' and any(q in r for q in keys))
    check('no OWN exists for a disk of the locked half', leak == 0, f"{leak} locked rows with a value")
    check('every disk of the first half has both versions', all(all(q in r for q in keys) for r in first), f"{len(first)} disks")
    if not all(CHECKS):
        out()
        out("A CHECK FAILED: no look is taken")
        return 1
    out()
    out("BALANCE OF THE HALVES IN THE TWO NEW PROPERTIES (properties only)")
    OT.balance('disks', rows, NEW, ())
    out()

    y, c = OT.col(first, 'own0'), OT.col(first, 'V')
    gdf = sorted([r for r in first if r['gas_dominated'] == 1], key=lambda r: r['V'])
    ddf = [r for r in first if r['gas_dominated'] == 0]
    vthr, vmax = E['VTHR'], max(E['VMET'][g] for g in E['GD_LIST'])
    two = float(np.log10(2.0))
    out("OWN0 AND OWN1, FIRST HALF")
    out(f"  rank correlation of OWN0 and OWN1 over the {len(first)} disks: {spearman(y, OT.col(first, 'own1')):+.3f}")
    for nm_, grp in (('gas-dominated, slow (V <= %.1f)' % vthr, [r for r in gdf if r['V'] <= vthr]),
                     ('gas-dominated, middle', [r for r in gdf if r['V'] > vthr]),
                     ('disk-dominated, slow', [r for r in ddf if r['V'] <= vthr]),
                     ('disk-dominated, middle', [r for r in ddf if vthr < r['V'] <= vmax]),
                     ('disk-dominated, fast (V > %.1f)' % vmax, [r for r in ddf if r['V'] > vmax])):
        if not grp:
            out(f"  {nm_:34s} none in the first half")
            continue
        a0_, a1_ = OT.col(grp, 'own0'), OT.col(grp, 'own1')
        out(f"  {nm_:34s} {len(grp):3d} disks; own factor, median: {10**np.median(a0_):5.2f} (dial 0), {10**np.median(a1_):5.2f} (dial 1); "
            f"above 2: {int(np.sum(a0_ > two)):2d} and {int(np.sum(a1_ > two)):2d}; below 1/2: {int(np.sum(a0_ < -two)):2d} and "
            f"{int(np.sum(a1_ < -two)):2d}; at an end of the grid: {int(sum(r['end0'] for r in grp))} and {int(sum(r['end1'] for r in grp))}")
    out()

    rng = np.random.default_rng(SEED3)
    count, found = [LOOK0], []
    out(f"(I) THE FAMILY: OWN0 against every property, the {len(first)} disks of the first half; the control is V")
    out("    look  property                  n     rho      p     | given V:  rho      p")
    for k in OT.DISK_NUM + OT.R2_DISK + NEW:
        look('I', first, k, y, c, rng, count, found)
    for k in OT.DISK_BIN:
        look2('I', first, k, y, rng, count, found)
    out()
    y2, c2 = OT.col(gdf, 'own0'), OT.col(gdf, 'V')
    out(f"(II) OUTSIDE THE FAMILY: OWN0 inside the {len(gdf)} gas-dominated disks of the first half, ten properties")
    out("    look  property                  n     rho      p     | given V:  rho      p")
    for k, expect, reading in HYP:
        look('II', gdf, k, y2, c2, rng, count, found, expect, reading)
        if k == 'hubble_flow_distance':
            look2('II', gdf, k, y2, rng, count, found, expect, reading)
    out()

    out(f"(III) THE GAS-DOMINATED DISKS OF THE FIRST HALF ONE BY ONE, by speed ({len(gdf)}; own factor = 10^OWN, the gain in -2 ln L beside it;")
    out("      * = at an end of the grid; distance F = from the redshift, M = measured)")
    out("    name          V  band    dist   D    inc  Q   T   pts  in2Rd  gas_out  gas/star   own0 (gain)     own1 (gain)")
    for r in gdf:
        out(f"    {r['name']:11s} {r['V']:5.1f}  {'slow  ' if r['V'] <= vthr else 'middle'}  {'F' if r['hubble_flow_distance'] else 'M'}  "
            f"{r['D']:6.2f}  {r['Inc']:4.0f}  {r['Q']:.0f}  {r['T']:3.0f}  {r['n_points']:4d}  {r['pts_2rd']:5.0f}  {r['gas_out']:7.2f}  "
            f"{r['gas_to_star']:8.2f}  {10**r['own0']:5.2f}{'*' if r['end0'] else ' '}({r['gain0']:6.1f})  "
            f"{10**r['own1']:5.2f}{'*' if r['end1'] else ' '}({r['gain1']:6.1f})")
    out()

    free = [f for f in found if not f['label']]
    thr = 0.05/len(free)
    out("MARKS")
    out(f"  looks of this addition: {count[0] - LOOK0} (numbers {LOOK0 + 1} to {count[0]}); neither MECHANICAL nor KNOWN: {len(free)}; "
        f"a look STANDS OUT below p = 0.05/{len(free)} = {thr:.5f}; A LEAD below 0.01")
    out(f"  smallest rank correlation that reaches p = 0.05: about {1.96/np.sqrt(len(first) - 1):.2f} with {len(first)} disks, "
        f"about {1.96/np.sqrt(max(len(gdf) - 1, 1)):.2f} with {len(gdf)}")

    def tell(f):
        return (f"({f['part']}) {f['k']}{' given V' if f['given'] else ''}: {f['rho']:+.3f}, p {f['p']:.4f}, n {f['n']} (look {f['look']})"
                f"{' ' + f['label'] if f['label'] else ''}")
    stands = sorted([f for f in free if f['p'] < thr], key=lambda f: f['p'])
    leads = sorted([f for f in found if f['p'] < 0.01], key=lambda f: f['p'])
    out(f"  STANDS OUT: {len(stands)}")
    for f in stands:
        out("    " + tell(f))
    out(f"  LEADS (p < 0.01, with their marks): {len(leads)}")
    for f in leads:
        out("    " + tell(f))
    out("  the ten smallest p among the looks that are neither MECHANICAL nor KNOWN:")
    for f in sorted(free, key=lambda f: f['p'])[:10]:
        out("    " + tell(f))
    ii = [f for f in found if f['part'] == 'II']
    gas = [f for f in ii if f['reading'] == 'unseen gas' and f['p'] < 0.01 and f['rho'] > 0]
    # the statistic of section 6 for a two-valued property: the difference of the medians
    flow = [f for f in ii if f['k'] == 'hubble_flow_distance (yes minus no)' and f['p'] < 0.05 and f['rho'] > 0]
    reso = [f for f in ii if f['reading'] == 'resolution' and f['p'] < 0.01]
    out(f"  against the forecasts: nothing stands out: {'YES' if not stands else 'NO'} (0.70); a look for unseen gas a lead in the "
        f"expected direction: {'YES' if gas else 'NO'} (0.25); flow distances higher at p < 0.05 in (II): {'YES' if flow else 'NO'} "
        f"(0.20); a look on resolution a lead: {'YES' if reso else 'NO'} (0.20)")
    out()
    out(f"checks: {sum(CHECKS)} of {len(CHECKS)} pass")

    cols = ('name', 'half', 'gas_dominated', 'V', 'gas_out', 'pts_2rd') + keys
    with open(sys.argv[4], 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(cols)
        for r in first:
            w.writerow([r['name'], r['half'], r['gas_dominated'], f"{r['V']:.2f}", f"{r['gas_out']:.4f}",
                        '' if not np.isfinite(r['pts_2rd']) else f"{r['pts_2rd']:.0f}", f"{r['own0']:.4f}", f"{r['gain0']:.3f}",
                        r['end0'], f"{r['own1']:.4f}", f"{r['gain1']:.3f}", r['end1']])
    return 0 if all(CHECKS) else 1


def added():
    """the two additions declared in the first outcome (OBJECT-TABLE.md, 2026-12-13), first half only:
    (1) the measure with every galaxy's vertical offset free under a width of 1 dex (shape alone);
    (2) the factor on all the baryons that an own factor implies, B = (G + 10^OWN)/(G + 1), G the catalogue's
        gas-to-star mass ratio, with U = (10^OWN - 1)/G, the extra mass in units of the catalogue's gas mass,
        and the two kinds compared inside the middle band of speed;
    (3) the first-half disks of the gas-dominated middle band in the setting of the tenth note's fit of that
        band (PAPER4-SEED.md): the number above twice the catalogue's disk"""
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    E = SB.engine()
    out()
    out(f"object_own.py, the additions, run {stamp}")
    out("first half of the object table only; declared in the first outcome of the dated addition of 2026-12-13 to")
    out("OBJECT-TABLE.md; moves no credence")
    out()
    rows = OT.split('disk', OT.disks(E))
    with open(sys.argv[2], encoding='utf-8', newline='') as f:
        ref = {x['name']: x['half'] for x in csv.DictReader(f) if x['kind'] == 'disk'}
    same = sum(ref.get(r['name']) == r['half'] for r in rows)
    check('the halves are those of the object table', len(rows) == 149 and same == 149, f"{same} of {len(rows)}")
    with open(sys.argv[4], encoding='utf-8', newline='') as f:
        run1 = {x['name']: x for x in csv.DictReader(f)}
    first = [r for r in rows if r['half'] == 'first']
    k0, K = int(np.argmin(np.abs(DGRID))), len(DGRID)
    for vname, sv in (('q', None), ('w', ('=', 1.0))):
        for kname, flag in (('gas-dominated', 1), ('disk-dominated', 0)):
            fr = [r for r in first if r['gas_dominated'] == flag]
            Iall = S2.inst(E, [r['_g'] for r in rows if r['gas_dominated'] == flag], sv)
            Ifirst = S2.inst(E, [r['_g'] for r in fr], sv)
            for tag, lam in (('0', 0.0), ('1', 1.0)):
                s, sscan = scatter(E, Iall, lam)
                th = [A0H, 1.0, s]
                part1 = S2.m2ll_h(E, Ifirst, th, lam, FOPEN, SIGMA)
                tf = table(E, Ifirst, th, lam, SIGMA)
                k, best, val, place = lowest(tf)
                out(f"  {kname}, dial {lam:.0f}, vertical width {'as quoted' if sv is None else '1 dex'}: scatter {s:.4f} dex")
                check(f"{kname}, dial {lam:.0f}, {'quoted' if sv is None else '1 dex'}: scatter inside its bounds, copy equal on the first half",
                      0.003 < s < 0.389 and abs(s - sscan) <= 0.0101 and Ifirst['n'] == len(fr)
                      and abs(float(np.sum(val)) - part1) <= 1e-9*abs(part1), f"{s:.4f} against {sscan:.2f}; total differs by "
                      f"{abs(float(np.sum(val)) - part1):.1e}")
                for j, r in enumerate(fr):
                    q = tag + vname
                    r['own' + q] = float(place[j])
                    r['gain' + q] = float(tf[k0, j] - best[j])
                    r['end' + q] = int(k[j] in (0, K - 1) or not np.isfinite(tf[max(k[j] - 1, 0), j])
                                       or not np.isfinite(tf[min(k[j] + 1, K - 1), j]))
                    r['lb' + q] = float(np.log10((r['gas_to_star'] + 10**place[j])/(r['gas_to_star'] + 1.0)))
                    r['u' + q] = float((10**place[j] - 1.0)/r['gas_to_star'])      # extra mass over the catalogue's gas mass
    worst = max(max(abs(r['own0q'] - float(run1[r['name']]['own0'])), abs(r['own1q'] - float(run1[r['name']]['own1']))) for r in first)
    check('with the quoted widths the values of the first run come back', len(run1) == len(first) and worst < 6e-5,
          f"{len(first)} disks, largest difference {worst:.1e} dex")
    leak = sum(1 for r in rows if r['half'] == 'locked' and any(q.startswith(('own', 'gain', 'end', 'lb')) for q in r))
    check('no value exists for a disk of the locked half', leak == 0, f"{leak} locked rows with a value")
    if not all(CHECKS):
        out()
        out("A CHECK FAILED: nothing further is computed")
        return 1
    out()
    vthr, vmax = E['VTHR'], max(E['VMET'][g] for g in E['GD_LIST'])
    two = float(np.log10(2.0))
    gdf = sorted([r for r in first if r['gas_dominated'] == 1], key=lambda r: r['V'])
    ddf = [r for r in first if r['gas_dominated'] == 0]
    groups = (('gas-dominated, slow', [r for r in gdf if r['V'] <= vthr]), ('gas-dominated, middle', [r for r in gdf if r['V'] > vthr]),
              ('disk-dominated, slow', [r for r in ddf if r['V'] <= vthr]),
              ('disk-dominated, middle', [r for r in ddf if vthr < r['V'] <= vmax]),
              ('disk-dominated, fast', [r for r in ddf if r['V'] > vmax]))
    for vname, vtext in (('q', 'vertical width as quoted (the first run)'), ('w', 'vertical width 1 dex (shape alone)')):
        out(f"FIRST HALF, {vtext}: own factor (median; number above 2; below 1/2) and the factor on all the baryons, B (median)")
        for nm_, grp in groups:
            for tag in ('0', '1'):
                a, b = OT.col(grp, 'own' + tag + vname), OT.col(grp, 'lb' + tag + vname)
                out(f"  {nm_:24s} dial {tag}: {len(grp):3d} disks; own {10**np.median(a):5.2f}; above 2: {int(np.sum(a > two)):2d}; below 1/2: "
                    f"{int(np.sum(a < -two)):2d}; B {10**np.nanmedian(b):5.2f}; B above 1.5: {int(np.nansum(b > np.log10(1.5))):2d}")
        out()
    out("THE GAS-DOMINATED DISKS OF THE FIRST HALF ONE BY ONE, dial 0: own factor, B and U with the quoted widths, then with 1 dex")
    out("    (U = (own factor - 1)/G, the extra mass in units of the catalogue's gas mass; * = at an end of the grid or beside a refused value)")
    out("    name          V  band     gas/star   own (gain)      B      U    | own (gain)      B      U")
    for r in gdf:
        out(f"    {r['name']:11s} {r['V']:5.1f}  {'slow  ' if r['V'] <= vthr else 'middle'}  {r['gas_to_star']:8.2f}   "
            f"{10**r['own0q']:5.2f}{'*' if r['end0q'] else ' '}({r['gain0q']:6.1f})  {10**r['lb0q']:5.2f}  {r['u0q']:+5.2f}  | "
            f"{10**r['own0w']:5.2f}{'*' if r['end0w'] else ' '}({r['gain0w']:6.1f})  {10**r['lb0w']:5.2f}  {r['u0w']:+5.2f}")
    gm = groups[1][1]
    for vname, vtext in (('q', 'quoted widths'), ('w', '1 dex')):
        u = np.sort(OT.col(gm, 'u0' + vname))
        out(f"  gas-dominated middle band, {vtext}: U from {u[0]:+.2f} to {u[-1]:+.2f}, median {np.median(u):+.2f}; above 0.27 (the largest median "
            f"molecular-to-atomic ratio quoted from the surveys): {int(np.sum(u > 0.27))} of {len(u)}")
    out()

    # (3) the disks of the first half in the setting of the tenth note's fit of the gas-dominated middle band:
    #     the 19 of both halves in aggregate fix the dial and the scatter; only first-half disks are extracted
    S, _ = S2.groups(E)
    Imid = S2.inst(E, S[S2.GDM])
    prof, ths = S2.profile_h(E, Imid, A0H, 1.0, FOPEN, SIGMA)
    lam3, flag3, i3 = SB.read(prof, S2.GRID)
    check('the fit of the tenth note comes back (the 19 of the middle band, a0 held, the set\'s factor at 1)',
          flag3 == '' and abs(lam3 - 0.178) < 0.002 and sorted(S[S2.GDM]) == sorted(r['_g'] for r in rows if r['gas_dominated'] == 1 and r['V'] > vthr),
          f"dial {lam3:+.3f} against +0.178")
    if flag3 == '':
        th3 = [A0H, 1.0, float(ths[i3][2])]
        tf = table(E, S2.inst(E, [r['_g'] for r in gm]), th3, float(S2.GRID[i3]), SIGMA)
        k3, _, _, place3 = lowest(tf)
        out(f"(3) THE TENTH NOTE'S FIT OF THE MIDDLE BAND (dial on the grid {S2.GRID[i3]:+.2f}, scatter {th3[2]:.4f} dex from the 19 of both halves), "
            f"first-half disks only:")
        out(f"    above twice the catalogue's disk: {int(np.sum(10.0**DGRID[k3] > 2))} of {len(gm)} by the grid value (as the tenth note counted), "
            f"{int(np.sum(place3 > two))} by the parabola; the tenth outcome printed 10 of 19 for both halves together")
        n3 = int(np.sum(10.0**DGRID[k3] > 2))
        # 19 disks, 10 of them above twice in the tenth outcome, len(gm) of the 19 dealt to the first half
        out(f"    chance that an even dealing of 10 such disks among 19 puts at least {n3} into the {len(gm)} of the first half: "
            f"{float(hypergeom.sf(n3 - 1, 19, 10, len(gm))):.4f}")
    out()
    rng = np.random.default_rng(SEED3 + 1)
    count = [255]
    mid = groups[1][1] + groups[3][1]
    out(f"THE TWO KINDS INSIDE THE MIDDLE BAND OF SPEED ({vthr:.1f} to {vmax:.1f} km/s), first half: log10 B, gas-dominated minus disk-dominated")
    out(f"    median V: {np.median(OT.col(groups[1][1], 'V')):.1f} km/s (gas-dominated, {len(groups[1][1])}) and "
        f"{np.median(OT.col(groups[3][1], 'V')):.1f} (disk-dominated, {len(groups[3][1])}); the band is not one speed")
    res = {}
    for vname in ('q', 'w'):
        for tag in ('0', '1'):
            count[0] += 1
            r_ = OT.look_bin(OT.col(mid, 'gas_dominated'), OT.col(mid, 'lb' + tag + vname), rng)
            res[tag + vname] = r_
            if r_ is None:
                out(f"    {count[0]:4d}  dial {tag}, {'quoted' if vname == 'q' else '1 dex'}: a group has fewer than {OT.MIN_GROUP} members, no look")
                continue
            out(f"    {count[0]:4d}  dial {tag}, vertical width {'as quoted' if vname == 'q' else '1 dex   '}: {r_[0]:3d}/{r_[1]:<3d} "
                f"difference of the medians {r_[2]:+.3f} dex, p {r_[3]:.4f}  KNOWN (the anomaly of paper 2's section 8; not a candidate)")
    out()
    n2 = int(np.sum(OT.col(groups[1][1], 'own0w') > two))
    nmid = len(groups[1][1])
    out("MARKS")
    out(f"  (1) gas-dominated middle band of the first half, vertical width 1 dex, dial 0: {n2} of {nmid} above twice the catalogue's disk: "
        f"{'A DEMAND OF SHAPE' if n2 >= 7 else 'OF LEVEL' if n2 <= 3 else 'MIXED'} (at least 7: shape; at most 3: level; forecast for shape 0.55)")
    ok = all(res[q] is not None and res[q][3] < 0.05 and res[q][2] > 0 for q in ('0q', '0w'))
    out(f"  (2) the two kinds inside the middle band, dial 0, both widths: {'KIND INSIDE THE BAND' if ok else 'NOT SHOWN'} "
        f"(p < 0.05 with the gas-dominated higher in both; forecast 0.65)")
    out()
    out(f"checks: {sum(CHECKS)} of {len(CHECKS)} pass")
    return 0 if all(CHECKS) else 1


if __name__ == '__main__':
    code = 1
    try:
        code = added() if len(sys.argv) > 5 and sys.argv[5] == 'added' else main()
    finally:
        with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(LINES) + '\n')
    sys.exit(code)
