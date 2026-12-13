"""seed_bands2.py: three runs after the ninth outcome
(PAPER4-SEED.md, Part B, Addendum 4, tenth dated note; the plan was committed before this script existed)

mode A  the distances: the vertical freedom of each galaxy widened; the gas-dominated class by kind of distance
mode B  a mass-to-light ratio for each galaxy (profiled under a Gaussian penalty in dex)
mode C  speed or acceleration inside the disk-dominated class

Engine, opened grid, walk and reading are those of seed_bands.py, whose functions are used here.

usage (from the repository root):
    py -X utf8 calcs/seed_bands2.py A data/seed_dist.txt [draws] [processes]
    py -X utf8 calcs/seed_bands2.py B data/seed_hier.txt [draws] [processes]
    py -X utf8 calcs/seed_bands2.py C data/seed_regime.txt [draws] [processes]
"""
import datetime
import glob
import importlib.util
import math
import multiprocessing
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


SB = module('seed_bands')

GRID = SB.GRID
NDRAW, CHUNK, SEED = 400, 25, 1220
A0H = math.log10(1.2e-10)
FOPEN = 10.0
DGRID = np.round(np.arange(-0.9, 0.9001, 0.06), 3)       # a galaxy's own factor is the set's times 10^delta
GFLOW, GMEAS = 'gas-dominated, flow distance', 'gas-dominated, measured distance'
ALLNAMES = SB.NAMES + (GFLOW, GMEAS)
GDA, GDS, GDM, DDM, DDF = (SB.NAMES[0], SB.NAMES[2], SB.NAMES[3], SB.NAMES[5], SB.NAMES[6])
METHODS = {1: 'flow (from the redshift)', 2: 'tip of the red giant branch', 3: 'Cepheids', 4: 'Ursa Major cluster', 5: 'supernovae'}

out, check, LINES, CHECKS = SB.out, SB.check, SB.LINES, SB.CHECKS


def methods(E):
    """the catalogue's distance method of every galaxy of the engine, by the engine's own index"""
    lines = open('data/sparc/SPARC_Lelli2016c.mrt').readlines()
    start = max(i for i, l in enumerate(lines) if set(l.strip()) <= set('- ')) + 1
    by_name = {}
    for l in lines[start:]:
        t = l.split()
        if len(t) >= 18:
            try:
                by_name[t[0]] = int(t[4])
            except ValueError:
                pass
    paths = sorted(glob.glob('data/sparc/rotmod/**/*_rotmod.dat', recursive=True))
    return {gi: by_name.get(os.path.basename(p).replace('_rotmod.dat', ''), 0) for gi, p in enumerate(paths)}


_G = None


def groups(E):
    global _G
    if _G is None:
        S = dict(SB.sets(E))
        m = methods(E)
        S[GFLOW] = [g for g in E['GD_LIST'] if m[g] == 1]
        S[GMEAS] = [g for g in E['GD_LIST'] if m[g] != 1]
        _G = (S, m)
    return _G


def inst(E, gals, sv=None, ylo=None, yhi=None):
    """the instance of a list of galaxies; sv = ('x', k) multiplies every vertical width by k, ('=', w) sets it
    to w dex; ylo, yhi keep the points with ylo <= log10(g_N/a0) < yhi at the factor 1 and a0 = 1.2e-10"""
    I = SB.instance(E, gals)
    if sv is not None:
        I['svec'] = I['svec']*sv[1] if sv[0] == 'x' else np.full_like(I['svec'], sv[1])
    if ylo is not None or yhi is not None:
        ly = np.log10((I['gg'] + I['gd'] + I['gb'])/1.2e-10)
        keep = (ly >= (-np.inf if ylo is None else ylo)) & (ly < (np.inf if yhi is None else yhi))
        for k in ('gg', 'gd', 'gb', 's2', 'lg', 'lab'):
            I[k] = I[k][keep]
    return I


def m2ll_h(E, I, th, lam, fmax, sigma, detail=False):
    """the likelihood of seed_bands.m2ll with a disk factor f*10^delta for each galaxy, delta profiled on DGRID
    under the penalty (delta/sigma)^2; a delta at which a point of the galaxy has g_N <= 0 or nu <= 0.05 is not allowed"""
    la0, f, s_int = th
    if not (-10.6 < la0 < -9.4) or not (0.3 <= f <= fmax): return 1e12
    if not (1e-3 <= s_int < 0.4): return 1e12
    a0 = 10**la0
    K, n, lab = len(DGRID), I['n'], I['lab']
    gN = I['gg'][None, :] + (f*10.0**DGRID)[:, None]*I['gd'][None, :] + I['gb'][None, :]
    bad = gN <= 0
    nv = E['nu_lam'](np.where(bad, 1.0, gN)/a0, lam)
    bad |= nv <= 0.05
    v = I['s2'] + s_int*s_int
    iv = 1.0/v
    a = np.where(bad, 0.0, I['lg'][None, :] - np.log10(np.where(bad, 1.0, gN*nv)))
    if 'lab2' not in I or len(I['lab2']) != K*len(lab):
        I['lab2'] = (lab[None, :] + n*np.arange(K)[:, None]).ravel()
    lab2 = I['lab2']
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
    k, ar = np.argmin(tot, axis=0), np.arange(n)
    best = tot[k, ar]
    if not np.all(np.isfinite(best)): return 1e12
    if detail:
        return DGRID[k]
    with np.errstate(invalid='ignore'):
        ym, yp = tot[np.clip(k - 1, 0, K - 1), ar], tot[np.clip(k + 1, 0, K - 1), ar]
        den = yp + ym - 2.0*best
        ok = (k > 0) & (k < K - 1) & np.isfinite(ym) & np.isfinite(yp) & (den > 0)
        best = np.where(ok, best - (yp - ym)**2/(8.0*np.where(ok, den, 1.0)), best)
    return float(np.sum(best))


def profile_h(E, I, la0, fheld, fmax, sigma):
    """the outward walk of seed_bands.profile_out on the likelihood with a factor for each galaxy"""
    n, i0 = len(GRID), int(np.argmin(np.abs(GRID)))
    prof, ths = np.full(n, np.inf), [None]*n

    def fit(lam, starts):
        def fun(t):
            return m2ll_h(E, I, [t[0] if la0 is None else la0, t[1] if fheld is None else fheld, t[2]], lam, fmax, sigma)
        best = None
        for th0 in starts:
            b = minimize(fun, list(th0), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-7))
            if best is None or b.fun < best.fun or (np.isfinite(b.fun) and not np.isfinite(best.fun)):
                best = b
        return best

    def step(i, prev):
        b = fit(GRID[i], ([list(prev)] if prev is not None else []) + [SB.STD])
        if not b.fun < 1e11:
            b = fit(GRID[i], SB.EXTRA)
        if not b.fun < 1e11:
            return prev
        prof[i], ths[i] = b.fun, b.x
        return b.x

    th0 = step(i0, None)
    th = th0
    for i in range(i0 + 1, n):
        th = step(i, th)
    th = th0
    for i in range(i0 - 1, -1, -1):
        th = step(i, th)
    return prof, ths


def solve(E, I, held, fheld, fmax, sigma=None, detail=False):
    """the optimum of one instance: (lambda, flag, set's factor, a0 in 1e-10, grid index, profile[, galaxies' factors])"""
    la0 = A0H if held else None
    if sigma is None:
        prof, ths = SB.profile_out(E, I, GRID, la0, fheld, fmax)
    else:
        prof, ths = profile_h(E, I, la0, fheld, fmax, sigma)
    lam, flag, i = SB.read(prof, GRID)
    if flag == 'N':
        return dict(lam=float('nan'), flag='N', f=float('nan'), a0=float('nan'), i=0, prof=prof, own=None)
    th = [la0 if held else float(ths[i][0]), fheld if fheld is not None else float(ths[i][1]), float(ths[i][2])]
    own = None
    if detail and sigma is not None:
        dl = m2ll_h(E, I, th, GRID[i], max(fmax, th[1]), sigma, detail=True)
        own = th[1]*10.0**dl if np.ndim(dl) == 1 else None
    return dict(lam=lam, flag=flag, f=th[1], a0=10**th[0]/1e-10, i=i, prof=prof, own=own)


def work(task):
    """('august', name, held) | ('fit', key, name, instance options, fit options) |
    ('boot', key, name, legs, chunk, n) with legs = ((instance options, fit options), ...) on the same draws"""
    E = SB.engine()
    if task[0] == 'august':
        return SB.work(task)
    S, _ = groups(E)
    if task[0] == 'fit':
        _, key, name, io, fo = task
        I = inst(E, S[name], *io)
        if len(I['lab']) == 0:
            return task, dict(lam=float('nan'), flag='N', f=float('nan'), a0=float('nan'), i=0, prof=None, own=None, npts=0, ngal=0)
        r = solve(E, I, *fo, detail=True)
        r['npts'], r['ngal'] = len(I['lab']), len(np.unique(I['lab']))
        return task, r
    _, key, name, legs, chunk, n = task
    gals = S[name]
    rng = np.random.default_rng([SEED, ALLNAMES.index(name), chunk])
    res = np.full((n, len(legs), 2), np.nan)
    for d in range(n):
        draw = [gals[j] for j in rng.integers(0, len(gals), size=len(gals))]
        for j, (io, fo) in enumerate(legs):
            I = inst(E, draw, *io)
            if len(I['lab']) == 0:
                continue
            r = solve(E, I, *fo)
            res[d, j] = (r['lam'], r['f'])
    return task, res


def pool_run(pool, tasks, label, t0):
    res, done = {}, 0
    for task, r in pool.imap_unordered(work, tasks):
        res[task] = r
        done += 1
        if done % 16 == 0 or done == len(tasks):
            print(f"  [{label}: {done} of {len(tasks)}, {time.time() - t0:.0f} s]", flush=True)
    return res


def boot_tasks(key, name, legs, ndraw):
    nch = int(math.ceil(ndraw/CHUNK))
    return [('boot', key, name, legs, c, min(CHUNK, ndraw - c*CHUNK)) for c in range(nch)]


def gather(B, key, name, legs, ndraw):
    """the draws of one boot key: array (draws, legs, 2) in the order of the chunks"""
    return np.concatenate([B[t] for t in boot_tasks(key, name, legs, ndraw)], axis=0)


def pct(x):
    q = np.nanpercentile(x, [5, 50, 95])
    nf = int(np.sum(~np.isfinite(x)))
    return f"5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}" + (f" ({nf} draws without a fit)" if nf else '')


def share(x, cond):
    """the share of the draws with a fit for which cond holds"""
    x = x[np.isfinite(x)]
    return float(np.mean(cond(x))) if len(x) else float('nan')


def head(mode, what, ndraw):
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out()
    out(f"seed_bands2.py, mode {mode}, run {stamp}")
    out(what + "; PAPER4-SEED.md Part B Addendum 4, tenth dated note")
    out(f"dial lambda, c1 = lambda/2; grid, walk and reading of seed_bands.py; {ndraw} draws of galaxies, seed {SEED}; a0 held means 1.2e-10 m/s2")
    out("  * an optimum at an end of the grid; # at the end of the family for that set")
    out()


def identities(pool):
    out("checks before anything is read")
    aug = dict(pool.imap_unordered(work, [('august', n_, h_) for n_ in SB.NAMES for h_ in (False, True)]))
    for name, held, val in SB.IDENT:
        r = aug[('august', name, held)]
        check(f"{name}, {SB.mode(held)}, on the August grid as in the eighth note ({val:+.3f})", abs(r['lam'] - val) <= 0.002, f"{r['lam']:+.3f}")


def mode_a(pool, E, ndraw, t0):
    S, meth = groups(E)
    head('A', "the distances: can a wrong distance of each galaxy stand behind the heavy disks", ndraw)
    identities(pool)
    if not all(CHECKS):
        out("a check failed: nothing below is read")
        return 1
    out()
    out("the catalogue's distance method, galaxies of each class")
    for cls, gl in (('gas-dominated', E['GD_LIST']), ('disk-dominated', E['DD_LIST'])):
        out(f"  {cls}: " + ', '.join(f"{METHODS[k]} {sum(meth[g] == k for g in gl)}" for k in sorted(METHODS)))
    out()
    SVS = ((None, 'as in the catalogue'), (('x', 3.0), 'times 3'), (('=', 1.0), 'set to 1 dex'))
    FITS = lambda h: ((h, None, FOPEN, None), (h, 1.0, 2.5, None))
    legs1 = lambda h: tuple(((sv, None, None), fo) for sv, _ in SVS for fo in FITS(h))
    legs2 = lambda h: tuple(((None, None, None), fo) for fo in FITS(h))
    names2 = [n_ for n_ in (GFLOW, GMEAS)]
    tasks = [('fit', 'a1', GDA, io, fo) for h in (True, False) for io, fo in legs1(h)]
    tasks += [('fit', 'a2', n_, io, fo) for n_ in names2 for h in (True, False) for io, fo in legs2(h)]
    D = pool_run(pool, tasks, 'fits', t0)
    bt = [t for h in (True, False) for t in boot_tasks(('a1', h), GDA, legs1(h), ndraw)]
    bt += [t for n_ in names2 for h in (True, False) for t in boot_tasks(('a2', h), n_, legs2(h), ndraw)]
    B = pool_run(pool, bt, 'draws', t0)

    out("A1  THE GAS-DOMINATED CLASS WITH THE VERTICAL WIDTH OF EVERY GALAXY WIDENED")
    out(f"  median width in the catalogue: {np.median(SB.instance(E, S[GDA])['svec']):.3f} dex")
    shares = {}
    for h in (True, False):
        x = gather(B, ('a1', h), GDA, legs1(h), ndraw)
        for j, (sv, tag) in enumerate(SVS):
            rf, r1 = D[('fit', 'a1', GDA, (sv, None, None), FITS(h)[0])], D[('fit', 'a1', GDA, (sv, None, None), FITS(h)[1])]
            ff, l1 = x[:, 2*j, 1], x[:, 2*j + 1, 0]
            shares[(h, tag)] = share(ff, lambda v: v > 1.5)
            out(f"    {SB.mode(h)}, width {tag}: factor free up to 10: {rf['f']:.2f} (lambda {rf['lam']:+.3f}{SB.star(rf['flag'])}, a0 {rf['a0']:.2f}e-10); "
                f"draws of the factor: {pct(ff).replace('+', '')}; above 1.5: {share(ff, lambda v: v > 1.5):.3f}, above 2.5: {share(ff, lambda v: v > 2.5):.3f}")
            out(f"             factor held at 1: lambda {r1['lam']:+.3f}{SB.star(r1['flag'])}; draws: {pct(l1)}")
    s = shares[(True, 'set to 1 dex')]
    out(f"  MARK (a0 held, width set to 1 dex; the share of draws with the factor above 1.5): {s:.3f} -> "
        f"{'NOT THE DISTANCES' if s >= 0.95 else 'COULD BE THE DISTANCES' if s < 0.80 else 'UNDECIDED'}")
    out("  forecasts of the note: NOT THE DISTANCES 0.75, UNDECIDED 0.15, COULD BE 0.10")
    out()
    out("A2  THE GAS-DOMINATED CLASS BY KIND OF DISTANCE")
    n1, n2 = len(S[GFLOW]), len(S[GMEAS])
    out(f"  flow distance {n1} galaxies, measured distance {n2} galaxies")
    if min(n1, n2) < 8:
        out("  fewer than 8 galaxies on one side: no fit, no mark")
    else:
        for h in (True, False):
            xs = {n_: gather(B, ('a2', h), n_, legs2(h), ndraw) for n_ in names2}
            for n_ in names2:
                rf, r1 = D[('fit', 'a2', n_, (None, None, None), FITS(h)[0])], D[('fit', 'a2', n_, (None, None, None), FITS(h)[1])]
                out(f"    {SB.mode(h)}, {n_} ({rf['npts']} points): factor free up to 10: {rf['f']:.2f} (lambda {rf['lam']:+.3f}{SB.star(rf['flag'])}); "
                    f"draws of the factor: {pct(xs[n_][:, 0, 1]).replace('+', '')}; above 1.5: {share(xs[n_][:, 0, 1], lambda v: v > 1.5):.3f}")
                out(f"             factor held at 1: lambda {r1['lam']:+.3f}{SB.star(r1['flag'])}; draws: {pct(xs[n_][:, 1, 0])}")
            d = xs[GFLOW][:, 0, 1] - xs[GMEAS][:, 0, 1]
            sh = float(np.mean(d[np.isfinite(d)] <= 0))
            line = f"    {SB.mode(h)}: factor of the flow side minus the measured side over paired draws: {pct(d)}; at or below zero {sh:.3f}"
            if h:
                line += f" -> {'DIFFERS BY KIND' if (sh <= 0.05 or sh >= 0.95) else 'does not differ by the mark'}"
            out(line)
        out("  forecast of the note: DIFFERS BY KIND 0.10")
    return 0


def mode_b(pool, E, ndraw, t0):
    S, _ = groups(E)
    head('B', "a mass-to-light ratio for each galaxy", ndraw)
    identities(pool)
    rng = np.random.default_rng(SEED)
    worst, nundef = 0.0, 0
    for name in (GDA, DDM):
        I = SB.instance(E, S[name])
        for _ in range(100):
            th = [rng.uniform(-10.5, -9.5), rng.uniform(0.35, 2.45), rng.uniform(0.01, 0.3)]
            lam = float(rng.choice(GRID[(GRID >= -2) & (GRID <= 1.5)]))
            with np.errstate(invalid='ignore', divide='ignore'):
                a, b = SB.m2ll(E, I, th, lam, 2.5), m2ll_h(E, I, th, lam, 2.5, 1e-9)
            if np.isfinite(a) and a < 1e11:
                worst = max(worst, abs(a - b))
            else:
                nundef += 1
    check("the likelihood with a factor for each galaxy, that freedom closed (sigma 1e-9), against the likelihood of seed_bands.py at 200 random values",
          worst <= 1e-6, f"largest difference {worst:.1e}; undefined or refused by the old one and not compared: {nundef}")
    if not all(CHECKS):
        out("a check failed: nothing below is read")
        return 1
    out()
    out(f"delta of each galaxy on a grid of {len(DGRID)} values, {DGRID[0]:+.2f} ... {DGRID[-1]:+.2f} dex, with a parabola through the lowest three")
    SETS = ((GDA, False), (GDA, True), (GDS, True), (GDM, True), (DDM, True))
    FITS = lambda h, sg: ((h, None, FOPEN, sg), (h, 1.0, 2.5, sg))
    NO = (None, None, None)
    tasks = [('fit', 'b', n_, NO, fo) for n_, h in SETS for sg in (0.1, 0.3) for fo in FITS(h, sg)]
    D = pool_run(pool, tasks, 'fits', t0)
    bt = [t for h in (False, True) for t in boot_tasks(('b', h), GDA, tuple((NO, fo) for fo in FITS(h, 0.3)), ndraw)]
    B = pool_run(pool, bt, 'draws', t0)
    out()
    out("B  EVERY GALAXY WITH A DISK FACTOR OF ITS OWN (the set's factor times 10^delta, penalty (delta/sigma)^2)")
    for n_, h in SETS:
        out(f"  {n_}, {SB.mode(h)} ({len(S[n_])} galaxies)")
        for sg in (0.1, 0.3):
            for fo, tag in zip(FITS(h, sg), ("set's factor free up to 10", "set's factor held at 1   ")):
                r = D[('fit', 'b', n_, NO, fo)]
                own = r['own']
                if own is None or np.ndim(own) == 0:
                    out(f"    sigma {sg}: {tag}: no fit")
                    continue
                out(f"    sigma {sg}: {tag}: lambda {r['lam']:+.3f}{SB.star(r['flag'])}, set's factor {r['f']:.2f}, a0 {r['a0']:.2f}e-10; "
                    f"galaxies' own factors: median {np.median(own):.2f}, quartiles {np.percentile(own, 25):.2f} to {np.percentile(own, 75):.2f}, "
                    f"above 2: {int(np.sum(own > 2))} of {len(own)}, below 1: {int(np.sum(own < 1))}, "
                    f"at an end of the delta grid: {int(np.sum((own >= r['f']*10.0**DGRID[-1]*0.999) | (own <= r['f']*10.0**DGRID[0]*1.001)))}")
    out()
    out("  the draws, gas-dominated class, sigma 0.3")
    verdict = {}
    for h in (False, True):
        x = gather(B, ('b', h), GDA, tuple((NO, fo) for fo in FITS(h, 0.3)), ndraw)
        ff, lf, l1 = x[:, 0, 1], x[:, 0, 0], x[:, 1, 0]
        q1 = np.nanpercentile(l1, [5, 95])
        verdict[h] = (float(np.nanpercentile(ff, 5)), q1)
        out(f"    {SB.mode(h)}: set's factor free: factor {pct(ff).replace('+', '')}; above 1.5: {share(ff, lambda v: v > 1.5):.3f}; lambda {pct(lf)}")
        out(f"             set's factor held at 1: lambda {pct(l1)}; at or above zero {share(l1, lambda v: v >= 0):.3f}")
    f5, q1 = verdict[False]
    out(f"  MARKS (a0 free, sigma 0.3): 5th percentile of the set's factor {f5:.2f} -> "
        f"{'STILL ASKS FOR HEAVY DISKS' if f5 > 1.5 else 'does not ask by the mark'}; with the set's factor held at 1 the dial's 5th and 95th "
        f"percentile {q1[0]:+.3f}, {q1[1]:+.3f} -> {'REVERSAL' if q1[1] < 0 else 'POSITIVE' if q1[0] > 0 else 'NO REVERSAL'}")
    out("  forecasts of the note: STILL ASKS 0.70; NO REVERSAL 0.60, REVERSAL 0.35, POSITIVE 0.05")
    return 0


def mode_c(pool, E, ndraw, t0):
    S, _ = groups(E)
    head('C', "speed or acceleration inside the disk-dominated class", ndraw)
    identities(pool)
    if not all(CHECKS):
        out("a check failed: nothing below is read")
        return 1
    out()
    ly = {n_: (lambda I: np.log10((I['gg'] + I['gd'] + I['gb'])/1.2e-10))(SB.instance(E, S[n_])) for n_ in (DDM, DDF)}
    wlo, whi = float(np.percentile(ly[DDF], 10)), float(np.percentile(ly[DDM], 90))
    med = {n_: float(np.median(ly[n_])) for n_ in (DDM, DDF)}
    out(f"log10(g_N/a0) of the points at the factor 1: middle band 10th, 50th, 90th percentile "
        f"{np.percentile(ly[DDM], 10):+.2f}, {med[DDM]:+.2f}, {np.percentile(ly[DDM], 90):+.2f}; fast band "
        f"{np.percentile(ly[DDF], 10):+.2f}, {med[DDF]:+.2f}, {np.percentile(ly[DDF], 90):+.2f}")
    out(f"common window: {wlo:+.2f} to {whi:+.2f}" + ('' if wlo < whi else '  (empty: no window fit)'))
    out()
    PARTS = lambda n_: (('whole', (None, None, None)), ('window', (None, wlo, whi)), ('lower half', (None, None, med[n_])), ('upper half', (None, med[n_], None)))
    FITS = ((True, 1.0, 2.5, None), (True, None, 2.5, None))
    legs = lambda n_: tuple((io, fo) for _, io in PARTS(n_) for fo in FITS)
    tasks = [('fit', 'c', n_, io, fo) for n_ in (DDM, DDF) for io, fo in legs(n_)]
    D = pool_run(pool, tasks, 'fits', t0)
    r0 = [D[('fit', 'c', n_, (None, None, None), FITS[0])]['lam'] for n_ in (DDM, DDF)]
    check("the whole bands at the factor 1 with a0 held, as in the ninth outcome (+0.952, +1.604)",
          abs(r0[0] - 0.952) <= 0.002 and abs(r0[1] - 1.604) <= 0.002, f"{r0[0]:+.3f}, {r0[1]:+.3f}")
    if not all(CHECKS):
        out("a check failed: nothing below is read")
        return 1
    B = pool_run(pool, [t for n_ in (DDM, DDF) for t in boot_tasks('c', n_, legs(n_), ndraw)], 'draws', t0)
    X = {n_: gather(B, 'c', n_, legs(n_), ndraw) for n_ in (DDM, DDF)}
    out("C  THE TWO BANDS OF THE DISK-DOMINATED CLASS, a0 held")
    ok = {}
    for n_ in (DDM, DDF):
        out(f"  {n_}")
        for j, (tag, io) in enumerate(PARTS(n_)):
            r1, rf = D[('fit', 'c', n_, io, FITS[0])], D[('fit', 'c', n_, io, FITS[1])]
            ok[(n_, tag)] = r1['npts'] >= 100
            out(f"    {tag:10s} {r1['npts']:4d} points in {r1['ngal']:2d} galaxies"
                + ('' if ok[(n_, tag)] else '  (fewer than 100 points: not read)')
                + f": factor 1: lambda {r1['lam']:+.3f}{SB.star(r1['flag'])}; draws {pct(X[n_][:, 2*j, 0])} | "
                f"factor free: lambda {rf['lam']:+.3f}{SB.star(rf['flag'])} at {rf['f']:.2f}; draws {pct(X[n_][:, 2*j + 1, 0])}")
    out()
    res = {}
    for k, ftag in ((0, 'factor 1'), (1, 'factor free')):
        d = X[DDF][:, 2 + k, 0] - X[DDM][:, 2 + k, 0]
        d = d[np.isfinite(d)]
        sw = float(np.mean(d <= 0))
        out(f"  window, fast minus middle, {ftag}: {pct(d)}; at or below zero {sw:.3f}")
        rr = []
        for n_ in (DDM, DDF):
            e = X[n_][:, 6 + k, 0] - X[n_][:, 4 + k, 0]
            e = e[np.isfinite(e)]
            lo_, hi_ = float(np.mean(e <= 0)), float(np.mean(e >= 0))
            rr.append((lo_, hi_))
            out(f"  {n_}, upper half minus lower half, {ftag}: {pct(e)}; at or below zero {lo_:.3f}, at or above zero {hi_:.3f}")
        res[k] = (sw, rr)
    sw, rr = res[0]
    readable = wlo < whi and ok[(DDM, 'window')] and ok[(DDF, 'window')]
    speed = readable and sw <= 0.05
    halves = all(ok[(n_, t_)] for n_ in (DDM, DDF) for t_ in ('lower half', 'upper half'))
    regime = halves and ((rr[0][0] <= 0.05 and rr[1][0] <= 0.05) or (rr[0][1] <= 0.05 and rr[1][1] <= 0.05))
    out(f"  MARKS (factor 1, a0 held): SPEED AT EQUAL ACCELERATION {'yes' if speed else 'no'} (window share {sw:.3f}"
        f"{'' if readable else ', window not readable'}); REGIME {'yes' if regime else 'no'} -> "
        f"{'SPEED AND REGIME' if speed and regime else 'SPEED AT EQUAL ACCELERATION' if speed else 'REGIME' if regime else 'UNDECIDED'}")
    out("  forecasts of the note: UNDECIDED 0.55, REGIME 0.25, SPEED 0.20")
    return 0


def main():
    mode, path = sys.argv[1], sys.argv[2]
    ndraw = int(sys.argv[3]) if len(sys.argv) > 3 else NDRAW
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else max(1, min(14, (os.cpu_count() or 2) - 2))
    t0 = time.time()
    E = SB.engine()
    code = 1
    try:
        with multiprocessing.get_context('spawn').Pool(nproc) as pool:
            code = {'A': mode_a, 'B': mode_b, 'C': mode_c}[mode](pool, E, ndraw, t0)
        out()
        out(f"checks: {sum(CHECKS)} of {len(CHECKS)} passed; {time.time() - t0:.0f} s on {nproc} processes")
    finally:
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(LINES) + '\n')
    return code


if __name__ == '__main__':
    sys.exit(main())
