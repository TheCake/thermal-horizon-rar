"""object_table.py: the object table of OBJECT-TABLE.md, first round (data already on disk)

One row per object, two kinds that are never mixed in a statistic:
  disk   the 149 SPARC galaxies of paper 2 (gas rotation curves), loaded by executing
         calcs/stage8y_pressure.py up to its checks (through calcs/seed_gas_pressure.py)
  dwarf  the rows of three Local Volume Database tables (Pace 2024) with a stellar velocity
         dispersion and its error, with the expressions of calcs/seed_boundary.py

Each kind is ordered by the SHA-256 digest of "kind:name" and assigned alternately to the
FIRST half and to the LOCKED half. The measures of oddness (level and shape for disks,
log10 s for dwarfs) are computed for the first half ONLY; this script never computes them
for the locked half. It then prints the balance of the halves and the fixed family of
looks of OBJECT-TABLE.md section 6 on the first half.

usage, from the repository root:
    py -I -X utf8 calcs/object_table.py <dwarf_mw.csv> <dwarf_local_field.csv> <dwarf_m31.csv> \
        data/object_table.csv data/object_table.txt [data/object_round2.csv]
with the last argument the columns of the second round (calcs/object_match.py) are attached and a
second block of looks is made with its own random generator, after the first, which stays as it is.
"""
import csv
import datetime
import hashlib
import importlib.util
import os
import sys

import numpy as np
from scipy.stats import norm, rankdata

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


SG = module('seed_gas_pressure')
SB = module('seed_boundary')
HG = SB.HG

NPERM, SEED = 10000, 1212
MIN_PTS, MIN_RANGE = 5, 0.5          # for the shape of a disk
MIN_GROUP = 4
D_ISO = 300.0
ALPHA, NTESTS = 0.05, 6

DISK_NUM = ('T', 'D', 'Inc', 'L36', 'Reff', 'SBeff', 'Rdisk', 'SBdisk', 'MHI', 'RHI', 'V', 'Q', 'gas_share',
            'gas_to_star', 'n_points', 'med_logy', 'range_logy', 'rlast_over_rdisk')
DISK_BIN = ('hubble_flow_distance', 'gas_dominated', 'bulge')
DISK_ODD = ('level', 'shape')
DWARF_NUM = ('M_V', 'rhalf_pc', 'ellipticity', 'sb_rhalf', 'metallicity', 'gas_to_star', 'd_mw', 'd_m31', 'd_near')
DWARF_BIN = ('mw_table', 'isolated', 'hi_detected')
DWARF_ODD = ('log_s_stars', 'log_s_all')
CONTROL = {'disk': 'V', 'dwarf': 'M_V'}
EXTRA = ('host', 'log_s_stars_lo', 'log_s_stars_hi', 'log_s_all_lo', 'log_s_all_hi', 'no_boost', 'no_boost_all')
# a property that is an ingredient of the measure: printed, marked, never a candidate
MECH = {('shape', 'med_logy'), ('shape', 'range_logy'), ('log_s_stars', 'M_V'), ('log_s_stars', 'rhalf_pc'),
        ('log_s_stars', 'sb_rhalf'), ('log_s_all', 'M_V'), ('log_s_all', 'rhalf_pc'), ('log_s_all', 'sb_rhalf'),
        ('log_s_all', 'gas_to_star')}
# dated addition of 2026-12-12 to OBJECT-TABLE.md, after the first run: the level against the ingredients of
# g_N and of g_obs is the scatter of the baryonic Tully-Fisher relation and is built in
MECH |= {('level', k) for k in ('D', 'Inc', 'L36', 'Reff', 'SBeff', 'Rdisk', 'SBdisk', 'MHI', 'RHI', 'V',
                                'gas_to_star', 'med_logy', 'rlast_over_rdisk')}
# second round (dated addition of 2026-12-12 to OBJECT-TABLE.md): columns matched in by calcs/object_match.py
R2_DISK = ('theta_eff', 'log_e_env', 'B_minus_36', 'B_minus_V', 'log_ssfr', 'delta_ms', 'nuv_minus_w1', 'log_w3_w1',
           'theta1', 'theta5', 'fuv_minus_b')
R2_DWARF = ('peri_lmc', 'peri_nolmc', 'apo_lmc')
MECH |= {('level', 'B_minus_36'), ('level', 'theta_eff')}
KNOWN = {('shape', 'theta_eff')}     # stage 10Y: the inner depression is organized by angular size
SEED2 = 1213
NO_BOOST = {'log_s_stars': 'no_boost', 'log_s_all': 'no_boost_all'}
LOWEST = -99.0                       # a dwarf that needs no boost takes the lowest value in every statistic

LINES, CHECKS = [], []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def split(kind, rows):
    """order by the digest of "kind:name", assign alternately; no property enters"""
    order = sorted(rows, key=lambda r: hashlib.sha256(f"{kind}:{r['name'].lower()}".encode('utf-8')).hexdigest())
    for i, r in enumerate(order):
        r['half'] = 'first' if i % 2 == 0 else 'locked'
    return order


def sparc_master():
    meta = {}
    with open('data/sparc/SPARC_Lelli2016c.mrt') as f:
        lines = f.readlines()
    start = max(i for i, l in enumerate(lines) if set(l.strip()) <= set('- ')) + 1
    for l in lines[start:]:
        t = l.split()
        if len(t) < 18:
            continue
        try:
            v = [float(x) for x in t[1:18]]
        except ValueError:
            continue
        meta[t[0]] = dict(T=v[0], D=v[1], fD=v[3], Inc=v[4], L36=v[6], Reff=v[8], SBeff=v[9], Rdisk=v[10],
                          SBdisk=v[11], MHI=v[12], RHI=v[13], Vflat=v[14], Q=v[16])
    return meta


def disks(E):
    meta = sparc_master()
    rows = []
    for g in E['GD_LIST'] + E['DD_LIST']:
        name = os.path.basename(E['gals'][g]).replace('_rotmod.dat', '')
        m, idx = meta[name], E['GIDX'][g]
        gn = E['g_gas'][idx] + E['g_dsk'][idx] + E['g_bul'][idx]
        ly = np.log10(gn / E['A0_FID'])
        r = dict(kind='disk', name=name, method='gas rotation', T=m['T'], D=m['D'], Inc=m['Inc'], L36=m['L36'],
                 Reff=m['Reff'], SBeff=m['SBeff'], Rdisk=m['Rdisk'], SBdisk=m['SBdisk'], MHI=m['MHI'], RHI=m['RHI'],
                 V=E['VMET'][g], Q=m['Q'], gas_share=float(E['gdfrac'][g]),
                 gas_to_star=1.33 * m['MHI'] / (0.5 * m['L36']) if m['L36'] > 0 else np.nan,
                 n_points=len(idx), med_logy=float(np.median(ly)), range_logy=float(np.ptp(ly)),
                 rlast_over_rdisk=float(E['rkpc'][idx].max() / m['Rdisk']) if m['Rdisk'] > 0 else np.nan,
                 hubble_flow_distance=int(m['fD'] == 1), gas_dominated=int(g in E['GD_LIST']),
                 bulge=int(np.any(E['g_bul'][idx] > 0)), _g=g)
        rows.append(r)
    return rows


def disk_oddness(E, r):
    """for a disk of the FIRST half only"""
    idx = E['GIDX'][r['_g']]
    gn = E['g_gas'][idx] + E['g_dsk'][idx] + E['g_bul'][idx]
    y = gn / E['A0_FID']
    res = E['LGOBS0'][idx] - np.log10(gn * E['nu_be'](y))
    r['level'] = float(np.median(res))
    ly = np.log10(y)
    if len(idx) >= MIN_PTS and np.ptp(ly) >= MIN_RANGE:
        r['shape'] = float(np.polyfit(ly, res, 1)[0])


def dwarfs(paths):
    rows, seen = [], set()
    for ti, p in enumerate(paths):
        raw = HG.load_dwarfs(p)
        by = {x['key']: x for x in raw}
        for ga, st in zip(SB.rows_of(raw, gas=True), SB.rows_of(raw, gas=False)):
            assert ga['key'] == st['key']
            if ga['key'] in seen or not (np.isfinite(ga['lo']) and np.isfinite(st['lo'])):
                continue
            seen.add(ga['key'])
            x = by[ga['key']]
            lim = HG.num(x.get('mass_HI_ul', ''))
            rows.append(dict(kind='dwarf', name=ga['key'], method='stellar dispersion', M_V=ga['mv'],
                             rhalf_pc=HG.num(x[SB.RCOL]), ellipticity=HG.num(x.get('ellipticity', '')),
                             sb_rhalf=HG.num(x.get('surface_brightness_rhalf', '')),
                             metallicity=HG.num(x.get('metallicity', '')), gas_to_star=ga['gasfrac'],
                             d_mw=ga['d'], d_m31=ga['dm31'], d_near=min(ga['d'], ga['dm31']), host=x.get('host', ''),
                             mw_table=int(ti == 0), isolated=int(ga['d'] > D_ISO and ga['dm31'] > D_ISO),
                             hi_detected=int(ga['gasfrac'] > 0 and not np.isfinite(lim)), _ga=ga, _st=st))
    return rows


def dwarf_oddness(r):
    """for a dwarf of the FIRST half only"""
    def lg(v):
        return float(np.log10(v)) if v > 0 else np.nan
    ga, st = r['_ga'], r['_st']
    r['log_s_stars'], r['log_s_stars_lo'], r['log_s_stars_hi'] = lg(st['s']), lg(st['lo']), lg(st['hi'])
    r['log_s_all'], r['log_s_all_lo'], r['log_s_all_hi'] = lg(ga['s']), lg(ga['lo']), lg(ga['hi'])
    r['no_boost'], r['no_boost_all'] = int(not st['s'] > 0), int(not ga['s'] > 0)


def col(rows, k):
    return np.array([float(r.get(k, np.nan)) for r in rows])


def col_odd(rows, m):
    """a measure as it enters a statistic: the central value, the lowest value where no boost is needed"""
    y = col(rows, m)
    if m in NO_BOOST:
        y[np.array([r.get(NO_BOOST[m], 0) == 1 for r in rows])] = LOWEST
    return y


def standard(a):
    return (a - a.mean()) / a.std()


def perm_corr(a, b, rng):
    a, b = standard(a), standard(b)
    obs = float(np.mean(a * b))
    idx = np.argsort(rng.random((NPERM, len(b))), axis=1)
    sims = (a[None, :] * b[idx]).mean(axis=1)
    return obs, float((np.sum(np.abs(sims) >= abs(obs) - 1e-12) + 1) / (NPERM + 1))


def look_num(x, y, c, rng):
    """Spearman's rank correlation, and the same after the rank trend on the control is removed"""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 8 or np.ptp(x[ok]) == 0:
        return None
    rho, p = perm_corr(rankdata(x[ok]), rankdata(y[ok]), rng)
    part = None
    if c is not None:
        ok2 = ok & np.isfinite(c)
        if ok2.sum() >= 8:
            rx, ry, rc = rankdata(x[ok2]), rankdata(y[ok2]), rankdata(c[ok2])
            ex = rx - np.polyval(np.polyfit(rc, rx, 1), rc)
            ey = ry - np.polyval(np.polyfit(rc, ry, 1), rc)
            if ex.std() > 0:
                part = perm_corr(ex, ey, rng)
    return int(ok.sum()), rho, p, part


def look_bin(b, y, rng):
    ok = np.isfinite(b) & np.isfinite(y)
    g = b[ok] > 0.5
    if g.sum() < MIN_GROUP or (~g).sum() < MIN_GROUP:
        return None
    yy, k = y[ok], int(g.sum())
    obs = float(np.median(yy[g]) - np.median(yy[~g]))
    perm = yy[np.argsort(rng.random((NPERM, len(yy))), axis=1)]
    sims = np.median(perm[:, :k], axis=1) - np.median(perm[:, k:], axis=1)
    return k, int((~g).sum()), obs, float((np.sum(np.abs(sims) >= abs(obs) - 1e-12) + 1) / (NPERM + 1))


def partial_multi(x, y, controls, rng):
    """rank correlation of x and y with several controls held fixed: the ranks of each are replaced by their
    residuals from an unweighted least-squares fit on the ranks of the controls; two-sided p as elsewhere"""
    ok = np.isfinite(x) & np.isfinite(y)
    for c in controls:
        ok = ok & np.isfinite(c)
    if ok.sum() < 8:
        return None
    a = np.column_stack([np.ones(int(ok.sum()))] + [rankdata(c[ok]) for c in controls])
    rx, ry = rankdata(x[ok]), rankdata(y[ok])
    ex = rx - a @ np.linalg.lstsq(a, rx, rcond=None)[0]
    ey = ry - a @ np.linalg.lstsq(a, ry, rcond=None)[0]
    rho, p = perm_corr(ex, ey, rng)
    return int(ok.sum()), rho, p


def outside_family(dk, count):
    """looks outside the family (OBJECT-TABLE.md section 6, last sentence), 2026-12-13: is the trend of the level
    with activity at equal speed anything more than the built-in trend of the level with luminosity?"""
    out("LOOKS OUTSIDE THE FAMILY, 2026-12-13 (own generator, seed 1215; numbering continues)")
    out("  the level of a disk falls with its luminosity at equal speed by construction (look 8). If a property rises")
    out("  with luminosity at equal speed, the level falls with that property too, and the product of the two")
    out("  correlations says by how much.")
    rng = np.random.default_rng(1215)
    first = [r for r in dk if r['half'] == 'first']
    lv, v, lum = col(first, 'level'), col(first, 'V'), col(first, 'L36')
    va, la = col(dk, 'V'), col(dk, 'L36')
    for prop in ('log_w3_w1', 'nuv_minus_w1', 'log_ssfr', 'delta_ms'):
        x = col(first, prop)
        ok = np.isfinite(x)
        base = partial_multi(x, lv, [v], rng)
        tl = partial_multi(np.where(ok, lum, np.nan), lv, [v], rng)
        pl = partial_multi(x, lum, [v], rng)
        both = partial_multi(x, lv, [v, lum], rng)
        allp = partial_multi(col(dk, prop), la, [va], rng)
        count[0] += 1
        out(f"  {prop}: first half, {base[0]} disks")
        out(f"       the level against it at equal speed (repeat of the family): {base[1]:+.3f}")
        out(f"       the level against luminosity at equal speed, same disks:     {tl[1]:+.3f}")
        out(f"       it against luminosity at equal speed (properties only):      {pl[1]:+.3f} (p {pl[2]:.4f}); "
            f"all {allp[0]} disks of both halves: {allp[1]:+.3f} (p {allp[2]:.4f})")
        out(f"       expected for the level from luminosity alone (the product):  {tl[1] * pl[1]:+.3f}")
        out(f"  {count[0]:4d} the level against it at equal speed AND equal luminosity:      {both[1]:+.3f} (p {both[2]:.4f})")
    out()


def balance(kind, rows, nums, bins):
    a, b = [r for r in rows if r['half'] == 'first'], [r for r in rows if r['half'] == 'locked']
    out(f"  {kind}: first half {len(a)}, locked half {len(b)}; medians (first | locked), counts of yes for two-valued")
    for k in nums:
        xa, xb = col(a, k), col(b, k)
        out(f"    {k:22s} {np.nanmedian(xa):10.3f} | {np.nanmedian(xb):10.3f}   (with a value: {np.isfinite(xa).sum()} | {np.isfinite(xb).sum()})")
    for k in bins:
        out(f"    {k:22s} {int(np.nansum(col(a, k))):10d} | {int(np.nansum(col(b, k))):10d}")


def merge(rows, path):
    """attach the columns of the second round by kind and name; an empty cell stays without a value"""
    with open(path, encoding='utf-8', newline='') as f:
        extra = {(x['kind'], x['name']): x for x in csv.DictReader(f)}
    n = 0
    for r in rows:
        x = extra.get((r['kind'], r['name']))
        if x is None:
            continue
        n += 1
        for k in R2_DISK + R2_DWARF:
            if x.get(k, '') != '':
                r[k] = float(x[k])
    return n


def coverage(kind, rows, nums):
    a, b = [r for r in rows if r['half'] == 'first'], [r for r in rows if r['half'] == 'locked']
    z = norm.ppf(1.0 - ALPHA / NTESTS)
    out(f"  {kind}: objects with a value (first | locked), medians (first | locked), smallest rank correlation that can pass on the locked ones")
    for k in nums:
        xa, xb = col(a, k), col(b, k)
        na, nb = int(np.isfinite(xa).sum()), int(np.isfinite(xb).sum())
        ma = f"{np.nanmedian(xa):9.3f}" if na else '        -'
        mb = f"{np.nanmedian(xb):9.3f}" if nb else '        -'
        out(f"    {k:14s} {na:3d} | {nb:3d}   {ma} | {mb}   {'about %.2f' % (z / np.sqrt(nb - 1)) if nb > 2 else 'none'}")


def looks(kind, rows, nums, bins, odd, rng, count, found, tell=False):
    first = [r for r in rows if r['half'] == 'first']
    ck = CONTROL[kind]
    c = col(first, ck)
    out(f"  {kind}, first half ({len(first)} objects); the control is {ck}")
    out("    look  measure       property                 n     rho      p     | given the control: rho      p")
    for m in odd:
        y = col_odd(first, m)
        for k in nums:
            res = look_num(col(first, k), y, None if k == ck else c, rng)
            if res is None:
                if tell:
                    out(f"       -  {m:12s}  {k:22s} fewer than 8 objects with a value, no look")
                continue
            n, rho, p, part = res
            mech = (m, k) in MECH or (m, k) in KNOWN
            count[0] += 1
            n0 = count[0]
            if not mech:
                found.append((p, f"{kind} {m} against {k}: rho {rho:+.2f}, p {p:.4f}, n {n} (look {n0})"))
            tail = ''
            if part is not None:
                count[0] += 1
                tail = f"{part[0]:+.3f}  {part[1]:.4f}  (look {count[0]})"
                if not mech:
                    found.append((part[1], f"{kind} {m} against {k} given {ck}: rho {part[0]:+.2f}, p {part[1]:.4f} (look {count[0]})"))
            out(f"    {n0:4d}  {m:12s}  {k:22s} {n:4d}  {rho:+.3f}  {p:.4f}  | {tail}"
                f"{'  KNOWN' if (m, k) in KNOWN else '  MECHANICAL' if mech else ''}")
        for k in bins:
            res = look_bin(col(first, k), y, rng)
            if res is None:
                out(f"       -  {m:12s}  {k:22s} a group has fewer than {MIN_GROUP} members, no look")
                continue
            count[0] += 1
            k1, k0, d, p = res
            found.append((p, f"{kind} {m}, {k} yes minus no: {d:+.3f}, p {p:.4f}, groups {k1} and {k0} (look {count[0]})"))
            out(f"    {count[0]:4d}  {m:12s}  {k:22s} {k1:3d}/{k0:<3d} median yes minus no {d:+.3f}  p {p:.4f}")
    out()


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    E = SG.august()
    out()
    out(f"object_table.py, run {stamp}")
    out("the object table, first round; plan: OBJECT-TABLE.md; moves no credence")
    out()
    dk = split('disk', disks(E))
    dw = split('dwarf', dwarfs(sys.argv[1:4]))
    for r in dk:
        if r['half'] == 'first':
            disk_oddness(E, r)
    for r in dw:
        if r['half'] == 'first':
            dwarf_oddness(r)
    npts = sum(r['n_points'] for r in dk)
    check('the disks are the sample of paper 2', len(dk) == 149 and sum(r['gas_dominated'] for r in dk) == 38 and npts == 2700,
          f"{len(dk)} galaxies, {sum(r['gas_dominated'] for r in dk)} gas-dominated, {npts} points")
    check('the dwarfs carry a dispersion with its error', len(dw) > 60 and any(r['name'] == 'draco_1' for r in dw),
          f"{len(dw)} dwarfs from {len(sys.argv[1:4])} tables")
    odd = DISK_ODD + DWARF_ODD + EXTRA[1:]
    leak = sum(1 for r in dk + dw if r['half'] == 'locked' and any(k in r for k in odd))
    check('no measure of oddness exists for the locked half', leak == 0, f"{leak} locked rows with a measure")
    for kind, rows in (('disk', dk), ('dwarf', dw)):
        na = sum(r['half'] == 'first' for r in rows)
        check(f"the {kind}s are halved alternately in digest order", na - (len(rows) - na) in (0, 1) and rows[0]['half'] == 'first',
              f"{na} first, {len(rows) - na} locked; first three in digest order: {', '.join(r['name'] for r in rows[:3])}")
    out()
    out("BALANCE OF THE HALVES (properties only)")
    balance('disks', dk, DISK_NUM, DISK_BIN)
    balance('dwarfs', dw, DWARF_NUM, DWARF_BIN)
    z = norm.ppf(1.0 - ALPHA / NTESTS)
    for kind, rows in (('disks', dk), ('dwarfs', dw)):
        nl = sum(r['half'] == 'locked' for r in rows)
        out(f"  smallest rank correlation that can pass on the locked {kind} (n = {nl}, one-sided p < {ALPHA}/{NTESTS}): about {z / np.sqrt(nl - 1):.2f}")
    out()
    out("HOW ODD, FIRST HALF")
    a = [r for r in dk if r['half'] == 'first']
    lv, sh = col(a, 'level'), col(a, 'shape')
    out(f"  disks: level median {np.nanmedian(lv):+.3f} dex, scatter (half the 16th to 84th range) "
        f"{0.5 * (np.nanpercentile(lv, 84) - np.nanpercentile(lv, 16)):.3f}; shape for {np.isfinite(sh).sum()} of {len(a)}: "
        f"median {np.nanmedian(sh):+.3f} per dex, scatter {0.5 * (np.nanpercentile(sh, 84) - np.nanpercentile(sh, 16)):.3f}")
    b = [r for r in dw if r['half'] == 'first']
    ls, la = col(b, 'log_s_stars'), col(b, 'log_s_all')
    out(f"  dwarfs: log10 s with the stars alone for {np.isfinite(ls).sum()} of {len(b)} (the others need no boost): median {np.nanmedian(ls):+.2f}; "
        f"with the gas counted: median {np.nanmedian(la):+.2f}")
    out()
    out("THE FAMILY OF LOOKS (section 6; two-sided p from 10,000 reorderings)")
    rng, count, found = np.random.default_rng(SEED), [0], []
    looks('disk', dk, DISK_NUM, DISK_BIN, DISK_ODD, rng, count, found)
    looks('dwarf', dw, DWARF_NUM, DWARF_BIN, DWARF_ODD, rng, count, found)
    out(f"looks made: {count[0]}; by chance alone about {0.05 * count[0]:.0f} of them fall below p = 0.05 and about {0.01 * count[0]:.1f} below 0.01")
    out("the fifteen smallest p (a list for reading, not a result):")
    for p, s in sorted(found)[:15]:
        out(f"  {s}")
    out()
    r2 = len(sys.argv) > 6
    if r2:
        nm = merge(dk + dw, sys.argv[6])
        out("SECOND ROUND (dated addition of 2026-12-12): columns matched in from outside")
        check('every object is found in the file of the second round', nm == len(dk) + len(dw), f"{nm} of {len(dk) + len(dw)}")
        coverage('disks', dk, R2_DISK)
        coverage('dwarfs', dw, R2_DWARF)
        out()
        out("THE FAMILY OF LOOKS, SECOND BLOCK (its own generator, seed 1213; numbering continues)")
        rng2, n1, found2 = np.random.default_rng(SEED2), count[0], []
        looks('disk', dk, R2_DISK, (), DISK_ODD, rng2, count, found2, tell=True)
        looks('dwarf', dw, R2_DWARF, (), DWARF_ODD, rng2, count, found2, tell=True)
        out(f"looks made in the second block: {count[0] - n1}; in all: {count[0]}; by chance alone about {0.05 * count[0]:.0f} of all fall below "
            f"p = 0.05 and about {0.01 * count[0]:.1f} below 0.01")
        out("the fifteen smallest p of the second block (a list for reading, not a result):")
        for p, s in sorted(found2)[:15]:
            out(f"  {s}")
        out()
        outside_family(dk, count)
    cols = ['kind', 'name', 'method', 'half'] + sorted(set(DISK_NUM + DISK_BIN + DWARF_NUM + DWARF_BIN), key=str.lower) + list(DISK_ODD + DWARF_ODD + EXTRA)
    cols = list(dict.fromkeys(cols)) + (list(R2_DISK + R2_DWARF) if r2 else [])
    with open(sys.argv[4], 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(cols)
        for r in dk + dw:
            w.writerow(['' if (k not in r or (isinstance(r[k], float) and not np.isfinite(r[k]))) else
                        (f"{r[k]:.5g}" if isinstance(r[k], float) else r[k]) for k in cols])
    nfail = sum(not c for c in CHECKS)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[5], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    return 1 if nfail else 0


if __name__ == '__main__':
    sys.exit(main())
