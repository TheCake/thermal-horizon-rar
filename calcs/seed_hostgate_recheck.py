"""Recheck of the input of calcs/seed_hostgate.py, class C (star clusters), 2026-12-25.

The check of 2026-12-11 (PAPER4-SEED.md, Part B Addendum 4) took the "observed"
mass of each star cluster from the mass-to-light column of H. Baumgardt's catalogue.
That column belongs to a fitted model. This script asks whether the model agrees
with the velocity dispersions that the same catalogue lists as MEASURED. It checks
the input; it gives no new value of f and no new verdict.

For every cluster that entered the means of 2026-12-11:
  measured    the dispersion of the innermost listed bin (rv.dat), one bin only,
              whatever its type (RV = line of sight, others = proper motions)
  expected    sigma = sqrt(G M / (6 r_hm)), M and r_hm (3D half-mass radius) from
              the catalogue; the same relation as in seed_hostgate.py. It is a
              typical value for the whole cluster, not a central one
  sig0        the central dispersion of the catalogue's own model, printed there to
              one decimal; the model is at or below it at every other radius, so a
              measured value above sig0 is above the model everywhere
  errors      (measured - expected) / the measured error on the side of the
              expected value; the error of the catalogue mass is not included
  Gamma_W     mass inside the 3D half-light radius, 4 sigma^2 R_h / G (Wolf et al.
              2010, arXiv:0908.2995), over half the stellar mass; stellar mass =
              UPS times the catalogue's light (its mass over its M/L), UPS = 1.87
              Msun/Lsun in V, the value of 2026-12-11. Its errors carry the
              dispersion's error only. Wolf's sigma is an average over the whole
              cluster; here one inner bin stands for it

Usage (the tables are outside data, hence -I; run from the repository root):
    py -I -X utf8 calcs/seed_hostgate_recheck.py <combined_table.txt> <rv.dat> <data/seed_hostgate.txt> <output>

Sources:
    https://people.smp.uq.edu.au/HolgerBaumgardt/globular/combined_table.txt
        downloaded 2026-12-11 17:47:38 UTC (the file of the first check)
        sha256 783099d2ed825991b41d0c5f0c08d4ddf462b3b64e69984988aabd155c9ed7cc
    https://people.smp.uq.edu.au/HolgerBaumgardt/globular/rv.dat
        downloaded 2026-12-25 07:15:00 UTC (time of the file; linked from veldis.html there)
        sha256 b5cc44f92b4b9f916d6c1610d60c5975cb5c7d5ac087436bf79773b6d6662700
"""
import hashlib
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = {'table': '783099d2ed825991b41d0c5f0c08d4ddf462b3b64e69984988aabd155c9ed7cc',
       'rv': 'b5cc44f92b4b9f916d6c1610d60c5975cb5c7d5ac087436bf79773b6d6662700'}
UPS = 1.87
UPS_BAND = (1.49, 2.55)            # 16th to 84th percentile, one-dimensional form, data/seed_hostgate.txt
LINES = (1.9, 2.0)                 # errors; the lines of the counts. 1.9 is no standard line: it was set after the
                                   # values had been seen, and Crater lies between the two
CRATER_PUB = (2.04, 2.19, 1.06)    # km/s, Voggel et al. 2016, arXiv:1604.06806, as quoted in item (h) of the addendum
QUOTED = {'Crater': (1.96, 0.99, 0.71), 'Pal_3': (1.70, 0.38, 0.30)}
REF = {'one-dimensional': (15, -0.154, 0.017), 'angle-averaged': (26, -0.084, 0.009)}
ALIAS = {'Sgr 2': 'Sagittarius_II', '2MS-GC02': '2MASS-GC02', 'Pat 126': 'Patchick_126'}     # rv.dat -> cluster table
DOOR = ('Crater', 'Pal_4', 'Sagittarius_II', 'Pal_3', 'Pyxis')     # sample P of the pericentre door
FAR = ('Crater', 'Pal_3', 'Pal_4', 'Pal_14', 'Eridanus', 'NGC_2419')     # the six far clusters of the first outcome
OUT, CHECKS = [], []


def text(s=''):
    OUT.append(s)
    print(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    text(f"  CHECK {'PASS' if ok else 'FAILED'}: {name} ({detail})")


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def load_rv(path):
    """name -> rows (r arcsec, sigma, error up, error down, type), sorted by r."""
    rv, bad = {}, 0
    for line in open(path, encoding='utf-8', errors='replace'):
        if not line.strip():
            continue
        t = line.split()
        try:
            r, s, up, dn = (float(x) for x in t[-5:-1])
        except ValueError:
            bad += 1
            continue
        name = ' '.join(t[:-5])
        rv.setdefault(ALIAS.get(name, name.replace(' ', '_')), []).append((r, s, up, dn, t[-1]))
    return {k: sorted(v) for k, v in rv.items()}, bad


def used_lists(path):
    """the clusters marked 'yes' in the two class C tables of data/seed_hostgate.txt"""
    got, form, inside = {}, None, False
    for line in open(path, encoding='utf-8'):
        if line.startswith('Standard recipe in its '):
            form = line.split()[4]
            got[form] = []
        elif line.startswith('  cluster ') and line.rstrip().endswith('used'):
            inside = True
        elif inside and line.startswith('  inverse-variance'):
            inside = False
        elif inside and line.split()[-1] == 'yes':
            got[form].append(line.split()[0])
    return got


def errors_off(s, up, dn, model):
    return (s - model) / (dn if s > model else up)


def main():
    p_tab, p_rv, p_old, p_out = sys.argv[1:5]
    hg = module('seed_hostgate')
    text('Recheck of the cluster input of the host-pull check of 2026-12-11 (calcs/seed_hostgate_recheck.py)')
    text('It checks the input. It gives no new value of f and no new verdict.')
    text('')
    text('Checks')
    check('cluster table is the file of 2026-12-11', hg.sha256(p_tab) == SHA['table'], 'sha256')
    check('dispersion file is the downloaded file', hg.sha256(p_rv) == SHA['rv'], 'sha256')
    cl, _ = hg.load_clusters(p_tab)
    extra = {}
    for line in open(p_tab, encoding='utf-8', errors='replace'):
        t = line.split()
        if t and not line.startswith('#'):
            extra[t[0]] = dict(rhl=float(t[16]), dm=float(t[10]), sig0=float(t[30]), rsun=float(t[3]))
    old = used_lists(p_old)
    used = {}
    for form, fn in hg.FORMS:
        c = hg.cluster_class(cl, fn, hg.V_HOST[0])
        used[form] = [cl[i]['name'] for i in np.where(c['good'])[0]]
        m, s = hg.wmean(c['f'][c['good']], c['se'][c['good']])
        n0, m0, s0 = REF[form]
        check(f'{form}: list of used clusters equals data/seed_hostgate.txt',
              sorted(used[form]) == sorted(old[form]) and len(used[form]) == n0, f'{len(used[form])} clusters')
        check(f'{form}: the mean of 2026-12-11 is returned from the same input',
              abs(m - m0) < 6e-4 and abs(s - s0) < 6e-4, f'{m:.3f} +- {s:.3f}')
    rv, bad = load_rv(p_rv)
    stray = sorted(k for k in rv if k not in extra)
    check('every row of the dispersion file is read', bad == 0, f'{sum(len(v) for v in rv.values())} rows, {bad} not read')
    check('every name of the dispersion file is in the cluster table, so "none listed" is no spelling matter',
          not stray, f'{len(rv)} names; not found: {", ".join(stray) or "none"}')
    for k, v in QUOTED.items():
        check(f'the quoted dispersion of {k} is in the file', rv[k][0][1:4] == v, f'{v[0]:.2f} +{v[1]:.2f} -{v[2]:.2f} km/s')
    one, both = set(used['one-dimensional']), set(used['angle-averaged'])
    check('the clusters of the one-dimensional mean are all in the angle-averaged one', one <= both, f'{len(one)} in {len(both)}')
    text('')
    text('dM/M = relative error of the catalogue mass; sigma in km/s; r of the bin and R_h (projected) in arcsec')
    text('Gamma_W: errors from the dispersion only; at a stellar M/L of '
         f'{UPS_BAND[0]:.2f} or {UPS_BAND[1]:.2f} multiply by {UPS / UPS_BAND[0]:.2f} or {UPS / UPS_BAND[1]:.2f}')
    text('mean: 1 = in both means of 2026-12-11, 2 = in the angle-averaged one only')
    text(f'  {"cluster":<15}{"mean":>4}{"R_GC":>7}{"N_RV":>6}{"M/L":>6}{"err":>6}{"dM/M":>6}{"R_h":>7}{"r":>7} {"type":<5}'
         f'{"measured":>17}{"expected":>9}{"errors":>8}{"sig0":>6}{"errors":>8}{"Gamma_W":>9}{"up":>7}{"down":>7}')
    res = {}
    rows = {r['name']: r for r in cl}
    for name in sorted(both, key=lambda n: (n not in one, -rows[n]['rgc'])):
        r, e = rows[name], extra[name]
        rh_as = e['rhl'] / (e['rsun'] * 1000.0) * 206264.806
        exp = float(np.sqrt(hg.G * r['mass'] / (6.0 * r['rhm'])))
        head = (f'  {name:<15}{1 if name in one else 2:>4}{r["rgc"]:>7.1f}{r["nrv"]:>6d}{r["ml"]:>6.2f}{r["dml"]:>6.2f}'
                f'{e["dm"] / r["mass"]:>6.2f}{rh_as:>7.1f}')
        if name not in rv:
            res[name] = None
            text(head + f'{"":>13}{"none listed":>17}{exp:>9.2f}{"":>8}{e["sig0"]:>6.1f}')
            continue
        rad, s, up, dn, kind = rv[name][0]
        z, z0 = errors_off(s, up, dn, exp), errors_off(s, up, dn, e['sig0'])
        half = UPS * r['mass'] / r['ml'] / 2.0
        gam = lambda x: 4.0 * max(x, 0.0) ** 2 * e['rhl'] / hg.G / half
        g, gu, gd = gam(s), gam(s + up) - gam(s), gam(s) - gam(s - dn)
        res[name] = dict(z=z, z0=z0, g=g, gu=gu, gd=gd, s=s, kind=kind)
        text(head + f'{rad:>7.1f} {kind:<5}{f"{s:.2f} +{up:.2f} -{dn:.2f}":>17}{exp:>9.2f}{z:>+8.1f}{e["sig0"]:>6.1f}{z0:>+8.1f}'
             f'{g:>9.2f}{gu:>7.2f}{gd:>7.2f}')

    text('')
    text(f'Counts (lines: {LINES[0]} and {LINES[1]:.0f} errors of the measured value)')
    for label, names in (('one-dimensional mean', one), ('angle-averaged mean', both), ('five clusters of the pericentre door', set(DOOR))):
        have = sorted((n for n in names if res[n]), key=lambda n: -res[n]['z'])
        none = sorted(n for n in names if not res[n])
        text(f'  {label}, {len(names)} clusters: {len(none)} with no measured dispersion' + (f' ({", ".join(none)})' if none else ''))
        for key, what in (('z', 'value expected by the formula'), ('z0', 'central value of the catalogue model')):
            for ln in LINES:
                hi = [f'{n} {res[n][key]:.2f}' for n in have if res[n][key] > ln]
                lo = [f'{n} {res[n][key]:.2f}' for n in have if res[n][key] < -ln]
                text(f'    against the {what}: {len(hi)} of {len(have)} more than {ln:.1f} errors above' + (f' ({", ".join(hi)})' if hi else '')
                     + f'; {len(lo)} more than {ln:.1f} errors below' + (f' ({", ".join(lo)})' if lo else ''))
            text(f'      on either side at any distance: {sum(res[n][key] > 0 for n in have)} above, {sum(res[n][key] < 0 for n in have)} below')

    text('')
    text('The six far clusters of the outcome of 2026-12-11, by the dispersion the catalogue lists')
    for n in FAR:
        r = res[n]
        if not r:
            text(f'  {n:<10} N_RV {rows[n]["nrv"]:>3d}: none listed')
            continue
        lo, hi = r['g'] * UPS / UPS_BAND[1], r['g'] * UPS / UPS_BAND[0]
        text(f'  {n:<10} N_RV {rows[n]["nrv"]:>3d}: Gamma_W {r["g"]:.2f} +{r["gu"]:.2f} -{r["gd"]:.2f}; (Gamma_W - 1)/error '
             f'{(r["g"] - 1) / (r["gd"] if r["g"] > 1 else r["gu"]):+.1f}; {lo:.2f} to {hi:.2f} over the range of stellar M/L; '
             f'catalogue M/L over {UPS}: {rows[n]["ml"] / UPS:.2f}')
    s, up, dn = CRATER_PUB
    exp = float(np.sqrt(hg.G * rows['Crater']['mass'] / (6.0 * rows['Crater']['rhm'])))
    text(f'  Crater, published dispersion {s:.2f} +{up:.2f} -{dn:.2f} km/s: {errors_off(s, up, dn, exp):.1f} of its errors above the {exp:.2f} of the catalogue mass')
    dm = [extra[n]['dm'] / rows[n]['mass'] for n in one]
    nrv = [rows[n]['nrv'] for n in one]
    text('')
    text(f'Relative error of the catalogue mass over the {len(one)} clusters: {min(dm):.2f} to {max(dm):.2f}, with {min(nrv)} to {max(nrv)} velocities')
    text('')
    nfail = len(CHECKS) - sum(CHECKS)
    text(f'Checks: {sum(CHECKS)} of {len(CHECKS)} passed' + ('' if nfail == 0 else f'; {nfail} FAILED'))
    open(p_out, 'w', encoding='utf-8', newline='\n').write('\n'.join(OUT) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
