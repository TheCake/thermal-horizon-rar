"""The other slot of the equation: PAPER4-SEED.md, Part B Addendum 4, fourth dated note (2026-12-11).

What expansion rate would each Milky Way dwarf have to carry for the equation
to hold in it?

    Gamma_obs = nu(y_i/s),   s = a0*/a0 = H(z*)/H0

Isolated form (no host term) and angle-averaged form with a0* in both terms.
Sample, marks and forecasts are those of the note and were public before this
script was written. The dwarf loader is that of calcs/seed_hostgate.py, the
galaxy loader that of calcs/seed_thinzone.py. Intuition-grade: moves no credence.

Usage (the dwarf table is a download, hence -I; run from the repository root):
    py -I -X utf8 calcs/seed_whichh.py <dwarf_mw.csv> <output>
"""
import datetime
import importlib.util
import os
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


HG = module('seed_hostgate')
TZ = module('seed_thinzone')

OM, ORAD, OL = 0.315, 9.2e-5, 0.685
Z_FIRST = 20.0
V_HOST, UPS_D, RCOL = 200.0, 2.0, 'rhalf_sph_physical'
NBOOT, SEED = 2000, 20261211
REF_DWARFS, REF_MEDF = 46, 16.95     # data/seed_hostgate.txt, angle-averaged form (16.9 in the first run: my rounding)

LINES, CHECKS = [], []


def out(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def hz(z):
    return float(np.sqrt(OM * (1 + z) ** 3 + ORAD * (1 + z) ** 4 + OL))


S_FIRST = hz(Z_FIRST)


def z_of_s(s):
    if not np.isfinite(s) or s < hz(0.0):
        return np.nan
    return brentq(lambda z: hz(z) - s, 0.0, 1e8)


def s_iso(gam, yi, gh=None):
    if not gam > 1.0:
        return 0.0
    x = -np.log1p(-1.0 / gam)          # nu(x^2) = gam
    return yi / x ** 2


def s_avg(gam, yi, gh):
    if not gam > 1.0:
        return 0.0

    def fun(ls):
        s = 10.0 ** ls
        return HG.gam_avg(yi / s, HG.y_ext(gh / s)) - gam
    lo, hi = -6.0, 7.0                 # the host bracket of seed_hostgate.y_ext ends near gh/s = 1e-15
    if fun(lo) >= 0:
        return 0.0
    if fun(hi) <= 0:
        return np.inf
    return 10.0 ** brentq(fun, lo, hi, xtol=1e-10)


def s_avg_newt(gam, yi, gh):
    """as s_avg, but the host's Newtonian pull is kept and only rescaled (added after the first run)"""
    if not gam > 1.0:
        return 0.0
    ye0 = HG.y_ext(gh)

    def fun(ls):
        s = 10.0 ** ls
        return HG.gam_avg(yi / s, ye0 / s) - gam
    lo, hi = -6.0, 7.0
    if fun(lo) >= 0:
        return 0.0
    if fun(hi) <= 0:
        return np.inf
    return 10.0 ** brentq(fun, lo, hi, xtol=1e-10)


def zfmt(s):
    if s < hz(0.0):
        return 'below today'
    if not np.isfinite(s):
        return 'no solution'
    return f"z* {z_of_s(s):6.1f}"


def dwarf_block(d, name, sfun, mark=True):
    rows = []
    for r in d:
        gam, se, yi, gh = r['g_obs'], r['g_se'], r['yi'], r['xh'] ** 2
        if not np.isfinite(se):
            continue
        rows.append(dict(key=r['key'], mv=r['mv'], gam=gam, se=se, yi=yi,
                         s=sfun(gam, yi, gh), lo=sfun(gam - se, yi, gh), hi=sfun(gam + se, yi, gh),
                         w=(gam - 1.0) > 2.0 * se))
    w = [r for r in rows if r['w']]
    fit = [r for r in w if r['lo'] <= S_FIRST and r['hi'] >= 1.0]
    imp = [r for r in w if r['lo'] > S_FIRST]
    below = [r for r in w if r['hi'] < 1.0]
    if len(fit) >= 0.75 * len(w):
        v = 'ALIVE'
    elif len(imp) > 0.5 * len(w):
        v = 'DEAD'
    else:
        v = 'UNDECIDED'
    out(f"{name} form: {len(rows)} dwarfs with an error, sample W {len(w)}; fit {len(fit)}, ask the impossible "
        f"{len(imp)}, need less than today's {len(below)}  "
        + ('->  ' + v if mark else '(no mark in the note; the marks would say ' + v + ')'))
    sw = np.array([r['s'] for r in w])
    out(f"  s over W: median {np.median(sw):.1f}, quartiles {np.percentile(sw, 25):.1f} to {np.percentile(sw, 75):.1f}, "
        f"range {sw.min():.2f} to {sw.max():.0f}; median epoch {zfmt(float(np.median(sw)))}")
    rho, p = spearmanr([r['mv'] for r in w], sw)
    out(f"  Spearman of s with M_V over W: {rho:+.2f} (p = {p:.3g}); positive means fainter dwarfs need a larger s")
    out("  ask the impossible (added after the first run): " + ', '.join(r['key'] for r in imp))
    out("  need less than today's (added after the first run): " + ', '.join(r['key'] for r in below))
    out("  the eight bright dwarfs (not blind, see the note):")
    for k in HG.BRIGHT:
        for r in rows:
            if r['key'] == k:
                out(f"    {k:<14s} M_V {r['mv']:6.1f}  Gamma_obs {r['gam']:6.1f} +- {r['se']:5.1f}  y_i {r['yi']:.4f}  "
                    f"s {r['s']:7.2f} ({r['lo']:.2f} to {r['hi']:.2f})  {zfmt(r['s'])}")
    return v, rows


def sparc_block():
    gals = TZ.load(0.5, 0.7)
    npts = sum(g['n'] for g in gals)
    check('galaxy loader count', len(gals) == 153 and npts == 2700, f"{len(gals)} and {npts}")
    types = {}
    with open('data/sparc/SPARC_Lelli2016c.mrt') as f:
        lines = f.readlines()
    start = max(i for i, l in enumerate(lines) if set(l.strip()) <= set('- ')) + 1
    for l in lines[start:]:
        t = l.split()
        if len(t) >= 18:
            try:
                types[t[0]] = int(t[1])
            except ValueError:
                continue
    per = []
    for g in gals:
        if g['n'] == 0 or g['name'] not in types:
            continue
        m = g['y'] <= 0.5
        if not m.any():
            continue
        gam, y = g['gam'][m], g['y'][m]
        s = np.zeros(len(gam))
        ok = gam > 1.0
        s[ok] = y[ok] / (-np.log1p(-1.0 / gam[ok])) ** 2
        per.append((types[g['name']], s))
    alls = np.concatenate([p[1] for p in per])
    check('galaxies need today\'s value overall (median s in 0.7 to 1.3)', 0.7 <= np.median(alls) <= 1.3,
          f"median s {np.median(alls):.3f} over {len(alls)} points")
    meds, bins = [], []
    for lab, lo, hi in (('types 0 to 3 (S0 to Sb)', 0, 3), ('types 4 to 7 (Sbc to Sd)', 4, 7),
                        ('types 8 to 11 (Sdm to BCD)', 8, 11)):
        z = [p[1] for p in per if lo <= p[0] <= hi]
        rng = np.random.default_rng(SEED)
        bs = [np.median(np.concatenate([z[j] for j in rng.integers(0, len(z), len(z))])) for _ in range(NBOOT)]
        a, b = np.percentile(bs, [2.5, 97.5])
        med = float(np.median(np.concatenate(z)))
        meds.append(med)
        bins.append(z)
        out(f"  {lab:<28s} {len(z):3d} galaxies {sum(len(q) for q in z):4d} points   median s {med:5.2f}   "
            f"95% [{a:5.2f}, {b:5.2f}]")
    out(f"  early over late: {np.log10(meds[0] / meds[2]):+.3f} dex (the note's forecast: flat within 0.15 dex)")
    out("  medians of the galaxies' own medians (added after the first run): "
        + ', '.join(f"{np.median([np.median(q) for q in z]):.2f}" for z in bins))
    rng = np.random.default_rng(SEED)
    rr = []
    for _ in range(NBOOT):
        a = np.median(np.concatenate([bins[0][j] for j in rng.integers(0, len(bins[0]), len(bins[0]))]))
        b = np.median(np.concatenate([bins[2][j] for j in rng.integers(0, len(bins[2]), len(bins[2]))]))
        rr.append(np.log10(a / b))
    out(f"  early over late, 95% from resampling galaxies (added after the first run): "
        f"{np.percentile(rr, 2.5):+.2f} to {np.percentile(rr, 97.5):+.2f} dex")


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f"seed_whichh.py, run {stamp}")
    out("the other slot of the equation; PAPER4-SEED.md Part B Addendum 4, fourth dated note; intuition-grade")
    out()
    check('s of the isolated form inverts nu', abs(HG.nu(0.004 / s_iso(60.0, 0.004)) - 60.0) < 1e-9,
          f"nu = {HG.nu(0.004 / s_iso(60.0, 0.004)):.10f} for 60")
    check('angle-averaged form without a host equals the isolated form',
          abs(s_avg(60.0, 0.004, 1e-6) / s_iso(60.0, 0.004) - 1.0) < 1e-6,
          f"ratio {s_avg(60.0, 0.004, 1e-6) / s_iso(60.0, 0.004):.8f}")
    check('H(z)/H0 is 1 today and 54 at z = 20', abs(hz(0.0) - 1.0) < 1e-3 and 54.0 < S_FIRST < 54.5,
          f"{hz(0.0):.5f} and {S_FIRST:.2f}")
    d = HG.dwarf_class(HG.load_dwarfs(sys.argv[1]), HG.gam_avg, V_HOST, UPS_D, RCOL)
    medf = float(np.median([r['f'] for r in d]))
    check('dwarf sample and median f as in data/seed_hostgate.txt', len(d) == REF_DWARFS and abs(medf - REF_MEDF) < 0.005,
          f"{len(d)} dwarfs, median f {medf:.2f} against {REF_DWARFS} and {REF_MEDF}")
    out()
    out(f"DWARFS: the s = a0*/a0 each would need; window 1 to s20 = {S_FIRST:.1f} (z = 0 to {Z_FIRST:.0f})")
    v1, _ = dwarf_block(d, 'isolated', s_iso)
    out()
    v2, _ = dwarf_block(d, 'angle-averaged', s_avg)
    out()
    out("the angle-averaged form above converts the host's observed pull under a0*; the other convention follows")
    dwarf_block(d, "angle-averaged, host's Newtonian pull kept (added after the first run),", s_avg_newt, mark=False)
    out()
    verdict = v1 if v1 == v2 else 'UNDECIDED'
    # added after the first run, descriptive: the stellar mass-to-light ratio, which the note fixed at 2.0
    for ups in (1.0, 3.0):
        da = HG.dwarf_class(HG.load_dwarfs(sys.argv[1]), HG.gam_avg, V_HOST, ups, RCOL)
        ww = [r for r in da if np.isfinite(r['g_se']) and (r['g_obs'] - 1.0) > 2.0 * r['g_se']]
        ss = [(s_iso(r['g_obs'] - r['g_se'], r['yi']), s_iso(r['g_obs'] + r['g_se'], r['yi'])) for r in ww]
        nf = sum(1 for a, b in ss if a <= S_FIRST and b >= 1.0)
        ni = sum(1 for a, b in ss if a > S_FIRST)
        br = {r['key']: s_iso(r['g_obs'], r['yi']) for r in da}
        out(f"isolated form with {ups:.1f} Msun/Lsun (added after the first run, no mark): W {len(ww)}, fit {nf}, "
            f"ask the impossible {ni}; s of Fornax {br['fornax_1']:.2f}, Leo I {br['leo_1']:.2f}, "
            f"Draco {br['draco_1']:.1f}, Ursa Minor {br['ursa_minor_1']:.1f}")
    out()
    out(f"VERDICT: the reading is {verdict} (isolated {v1}, angle-averaged {v2}); forecasts ALIVE 0.45, "
        f"UNDECIDED 0.35, DEAD 0.2")
    raw = HG.load_dwarfs(sys.argv[1])
    for k in ('fornax_1', 'leo_1'):
        def one(ups, k=k):
            r = [q for q in HG.dwarf_class(raw, HG.gam_avg, V_HOST, ups, RCOL) if q['key'] == k][0]
            return s_iso(r['g_obs'], r['yi']) - 1.0
        out(f"isolated form: {k} needs s = 1 at {brentq(one, 0.3, 3.0):.2f} Msun/Lsun (added after the first run)")
    out()
    out("GALAXIES (SPARC, y <= 0.5), the s each point would need, by Hubble type; no mark")
    sparc_block()
    nfail = CHECKS.count(False)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[2], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
