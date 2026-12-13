"""seed_bands.py: the dial by kind and by band of speed, for section 8 of paper 2
(PAPER4-SEED.md, Part B, Addendum 4, ninth dated note; the plan was committed before this script existed)

Part 1  the grid of the dial opened to -6 ... +6: five sets and the two classes, a0 free and a0 held
Part 2  kind at equal speed and speed inside a kind, by paired draws of galaxies
Part 3  the dial against the disk factor

The instrument is the August engine (stage8y_pressure.py up to its checks). Its likelihood is copied
here with two changes that are idle on the August grid: it is evaluated on the points of the fitted
set only, and the upper bound of the disk factor is an argument.

usage (from the repository root): py -X utf8 calcs/seed_bands.py data/seed_bands.txt [draws] [processes]
the additions of the first outcome:  py -X utf8 calcs/seed_bands.py data/seed_bands_added.txt added [draws] [processes]
"""
import contextlib
import datetime
import importlib.util
import io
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


SG = module('seed_gas_pressure')

GRID = np.round(np.arange(-6.0, 6.001, 0.25), 3)
FLADDER = (0.5, 1.0, 1.5, 2.0, 2.5, 4.0)
FOPEN = 10.0
NDRAW, CHUNK, SEED = 400, 25, 1219
MARK_SHARE = 0.05
STD = (math.log10(1.2e-10), 1.0, 0.08)                  # the engine's standard start
EXTRA = ((-9.45, 1.0, 0.08), (-9.45, 0.35, 0.08), (-10.55, 1.0, 0.08), (-10.55, 2.4, 0.08))
NAMES = ('gas-dominated, all', 'disk-dominated, all', 'gas-dominated, slow', 'gas-dominated, middle',
         'disk-dominated, slow', 'disk-dominated, middle', 'disk-dominated, fast')
# the values of the eighth note on the August grid: (set, a0 held, value)
IDENT = (('gas-dominated, all', False, -1.309), ('disk-dominated, all', False, 1.337),
         ('gas-dominated, middle', False, -0.904), ('disk-dominated, middle', False, -0.431),
         ('gas-dominated, all', True, -1.497), ('disk-dominated, all', True, 1.262),
         ('gas-dominated, middle', True, -0.976), ('disk-dominated, middle', True, -0.153),
         ('disk-dominated, slow', True, 0.460))
COMPARE = (('K-slow', 'disk-dominated, slow', 'gas-dominated, slow'),
           ('K-middle', 'disk-dominated, middle', 'gas-dominated, middle'),
           ('S-disk', 'disk-dominated, fast', 'disk-dominated, middle'),
           ('S-gas', 'gas-dominated, middle', 'gas-dominated, slow'))
PART3 = ('gas-dominated, all', 'gas-dominated, slow', 'gas-dominated, middle', 'disk-dominated, all')

LINES, CHECKS = [], []
_E = None


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def engine():
    """the August engine, once per process, with its own printing kept off the screen"""
    global _E
    if _E is None:
        with contextlib.redirect_stdout(io.StringIO()):
            _E = SG.august()
    return _E


def sets(E):
    vthr, V = E['VTHR'], E['VMET']
    vmax = max(V[g] for g in E['GD_LIST'])
    GD, DD = E['GD_LIST'], E['DD_LIST']
    return dict(zip(NAMES, (GD, DD, E['gd_slow'], E['gd_fast'], [g for g in DD if V[g] <= vthr],
                            [g for g in DD if vthr < V[g] <= vmax], [g for g in DD if V[g] > vmax])))


def instance(E, gals):
    cat, lab, svec, ninst = E['make_instance'](gals)
    return dict(gg=E['g_gas'][cat], gd=E['g_dsk'][cat], gb=E['g_bul'][cat], s2=E['sig2'][cat],
                lg=E['LGOBS0'][cat], lab=lab, svec=svec, n=ninst)


def m2ll(E, I, th, lam, fmax):
    """m2ll_fast of the August engine on the points of the set, the upper bound of the disk factor an argument"""
    la0, f, s_int = th
    if not (-10.6 < la0 < -9.4) or not (0.3 <= f <= fmax): return 1e12
    if not (1e-3 <= s_int < 0.4): return 1e12
    a0 = 10**la0
    gN = I['gg'] + f*I['gd'] + I['gb']
    nv = E['nu_lam'](gN/a0, lam)
    if np.min(nv) <= 0.05: return 1e12
    gm = gN*nv
    v = I['s2'] + s_int*s_int
    a = I['lg'] - np.log10(gm)
    iv = 1.0/v
    lab, ninst, svec = I['lab'], I['n'], I['svec']
    Siv = np.bincount(lab, weights=iv, minlength=ninst)
    Sa = np.bincount(lab, weights=a*iv, minlength=ninst)
    Saa = np.bincount(lab, weights=a*a*iv, minlength=ninst)
    Slv = np.bincount(lab, weights=np.log(v), minlength=ninst)
    s2 = svec*svec
    on = svec > 1e-4
    res = np.where(on, Saa - Sa*Sa/(Siv + 1.0/np.maximum(s2, 1e-30)) + Slv + np.log(1.0 + s2*Siv), Saa + Slv)
    return float(np.sum(res))


def fit_at(E, I, lam, starts, la0, fheld, fmax):
    """the engine's two-start Nelder-Mead at one value of the dial; a held parameter leaves its slot idle"""
    def fun(t):
        return m2ll(E, I, [t[0] if la0 is None else la0, t[1] if fheld is None else fheld, t[2]], lam, fmax)
    best = None
    for th0 in starts:
        b = minimize(fun, list(th0), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-7))
        if best is None or b.fun < best.fun or (np.isfinite(b.fun) and not np.isfinite(best.fun)):
            best = b
    return best


def profile_up(E, I, grid, la0=None, fheld=None, fmax=2.5):
    """the engine's order: from the lowest value of the grid upward, each fit started from the last"""
    prof, ths, th = [], [], None
    for lam in grid:
        b = fit_at(E, I, lam, ([list(th)] if th is not None else []) + [STD], la0, fheld, fmax)
        prof.append(b.fun)
        th = b.x
        ths.append(b.x)
    prof = np.array(prof)
    return np.where(prof >= 1e11, np.inf, prof), ths


def profile_out(E, I, grid, la0=None, fheld=None, fmax=2.5):
    """outward from 0 in both directions; a value where no start finds nu above 0.05 on every point stays infinite"""
    n, i0 = len(grid), int(np.argmin(np.abs(grid)))
    prof, ths = np.full(n, np.inf), [None]*n

    def step(i, prev):
        b = fit_at(E, I, grid[i], ([list(prev)] if prev is not None else []) + [STD], la0, fheld, fmax)
        if not b.fun < 1e11:
            b = fit_at(E, I, grid[i], EXTRA, la0, fheld, fmax)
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


def read(prof, grid):
    """the optimum as the engine reads it (three-point parabola in the interior), and where it sits"""
    ok = np.isfinite(prof)
    if not ok.any():
        return float('nan'), 'N', 0     # no fit at any value of the grid
    i = int(np.argmin(np.where(ok, prof, np.inf)))
    lam, flag = float(grid[i]), ''
    if i == 0 or i == len(grid) - 1:
        flag = 'E'                      # at an end of the grid
    elif not (ok[i-1] and ok[i+1]):
        flag = 'F'                      # at the end of the family for this set
    else:
        c2, c1, _ = np.polyfit(grid[i-1:i+2], prof[i-1:i+2], 2)
        if c2 > 0:
            lh = -c1/(2*c2)
            if grid[i-1] <= lh <= grid[i+1]:
                lam = float(lh)
    return lam, flag, i


def interval(prof, grid, i):
    """where the profile rises by 1 above its lowest grid value, by linear interpolation, as text;
    'grid end' or 'family end' where it does not rise by 1 before the grid or the family ends"""
    res = []
    for d in (-1, 1):
        j, x = i, None
        while 0 <= j + d < len(grid) and np.isfinite(prof[j+d]):
            k = j + d
            if prof[k] - prof[i] >= 1.0:
                x = f"{grid[j] + (grid[k] - grid[j])*(1.0 - (prof[j] - prof[i]))/(prof[k] - prof[j]):+.2f}"
                break
            j = k
        res.append(x if x is not None else 'grid end' if not 0 <= j + d < len(grid) else 'family end')
    return res


def work(task):
    E = engine()
    S = sets(E)
    kind, name, held = task[0], task[1], task[2]
    la0 = math.log10(E['A0_FID']) if held else None
    if kind == 'august':
        prof, _ = profile_up(E, instance(E, S[name]), E['LGB'], la0)
        lam, flag, _ = read(prof, E['LGB'])
        return task, dict(lam=lam, flag=flag)
    if kind == 'direct':
        fheld, fmax = task[3], task[4]
        I = instance(E, S[name])
        nneg = 0
        if fheld is not None:
            # as the engine's loader does at the factor 1: a point whose Newtonian pull is not positive is left out
            keep = I['gg'] + fheld*I['gd'] + I['gb'] > 0
            nneg = int(np.sum(~keep))
            for k in ('gg', 'gd', 'gb', 's2', 'lg', 'lab'):
                I[k] = I[k][keep]
        prof, ths = profile_out(E, I, GRID, la0, fheld, fmax)
        lam, flag, i = read(prof, GRID)
        if flag == 'N':
            return task, dict(prof=prof, lam=lam, flag=flag, i=i, th=[float('nan')]*3, numin=float('nan'), nneg=nneg)
        th = [la0 if held else float(ths[i][0]), float(ths[i][1]) if fheld is None else fheld, float(ths[i][2])]
        nv = E['nu_lam']((I['gg'] + th[1]*I['gd'] + I['gb'])/10**th[0], GRID[i])
        return task, dict(prof=prof, lam=lam, flag=flag, i=i, th=th, numin=float(np.min(nv)), nneg=nneg)
    chunk, n = task[3], task[4]
    gals = S[name]
    rng = np.random.default_rng([SEED, NAMES.index(name), chunk])
    res = []
    if kind == 'boot2':                 # the added blocks: the same draws, the disk factor held or its bound opened
        fheld, fmax = task[5], task[6]
        for _ in range(n):
            draw = rng.integers(0, len(gals), size=len(gals))
            prof, ths = profile_out(E, instance(E, [gals[j] for j in draw]), GRID, la0, fheld, fmax)
            lam, flag, i = read(prof, GRID)
            res.append((lam, flag, fheld if fheld is not None else float(ths[i][1]) if flag != 'N' else float('nan')))
        return task, res
    for _ in range(n):
        draw = rng.integers(0, len(gals), size=len(gals))
        prof, _ = profile_out(E, instance(E, [gals[j] for j in draw]), GRID, la0)
        lam, flag, _ = read(prof, GRID)
        res.append((lam, flag))
    return task, res


def mode(held):
    return 'a0 held' if held else 'a0 free'


def star(flag):
    return {'': ' ', 'E': '*', 'F': '#', 'N': '?'}[flag]


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    ndraw = int(sys.argv[2]) if len(sys.argv) > 2 else NDRAW
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else max(1, min(14, (os.cpu_count() or 2) - 2))
    t0 = time.time()
    E = engine()
    S = sets(E)
    out()
    out(f"seed_bands.py, run {stamp}")
    out("the dial by kind and by band of speed, for section 8 of paper 2; PAPER4-SEED.md Part B Addendum 4, ninth dated note")
    out("dial lambda, c1 = lambda/2; lambda = 0 the standard function, lambda = 1 ours; a0 held means 1.2e-10 m/s2")
    out(f"grid of the dial {GRID[0]:+.2f} ... {GRID[-1]:+.2f} in steps of 0.25, walked outward from 0; {ndraw} draws of galaxies, seed {SEED}")
    out("  * an optimum at an end of the grid; # an optimum at the end of the family for that set (next value: nu <= 0.05 at some point)")
    out()
    out("the sets")
    for name in NAMES:
        idx = np.concatenate([E['GIDX'][g] for g in S[name]])
        out(f"  {name:24s} {len(S[name]):3d} galaxies, {len(idx):4d} points, median speed {np.median([E['VMET'][g] for g in S[name]]):4.0f} km/s")
    out()

    out("checks before anything is read")
    ygrid = np.logspace(-8, 8, 160001)
    numin = min(float(np.min(E['nu_lam'](ygrid, lam))) for lam in E['LGB'])
    check("the engine's guard (nu <= 0.05 at any point of the sample) cannot fire on the August grid", numin > 0.05,
          f"smallest nu over y = 1e-8 ... 1e8 and lambda = -2 ... +1.5: {numin:.3f}")
    rng = np.random.default_rng(SEED)
    worst, nundef = 0.0, 0
    for name in ('gas-dominated, all', 'disk-dominated, middle'):
        cat, lab, svec, ninst = E['make_instance'](S[name])
        I = instance(E, S[name])
        for _ in range(200):
            th = [rng.uniform(-10.5, -9.5), rng.uniform(0.35, 2.45), rng.uniform(0.01, 0.3)]
            lam = float(rng.choice(E['LGB']))
            with np.errstate(invalid='ignore'):
                mine, hers = m2ll(E, I, th, lam, 2.5), E['m2ll_fast'](th, lam, cat, lab, svec, ninst, E['LGOBS0'])
            if np.isfinite(mine) and np.isfinite(hers):
                worst = max(worst, abs(mine - hers))
            elif np.isfinite(mine) or np.isfinite(hers):
                worst = float('inf')
            else:
                nundef += 1
    check("the copied likelihood against the engine's at 400 random parameter values", worst <= 1e-9,
          f"largest difference {worst:.1e}; undefined in both (a negative Newtonian pull at a low disk factor): {nundef}")

    with multiprocessing.get_context('spawn').Pool(nproc) as pool:
        aug = dict(pool.imap_unordered(work, [('august', n_, h_) for n_ in NAMES for h_ in (False, True)]))
        for name, held, val in IDENT:
            r = aug[('august', name, held)]
            check(f"{name}, {mode(held)}, on the August grid as in the eighth note ({val:+.3f})", abs(r['lam'] - val) <= 0.002, f"{r['lam']:+.3f}")
        if not all(CHECKS):
            out("a check failed: nothing below is read")
            return finish(1)
        out()

        tasks = [('direct', n_, h_, None, 2.5) for n_ in NAMES for h_ in (False, True)]
        tasks += [('direct', n_, h_, f_, max(2.5, f_)) for n_ in PART3 for h_ in (False, True) for f_ in FLADDER]
        tasks += [('direct', n_, h_, None, FOPEN) for n_ in PART3 for h_ in (False, True)]
        D = dict(pool.imap_unordered(work, tasks))
        print(f"  [direct fits done, {time.time() - t0:.0f} s]", flush=True)
        nch = int(math.ceil(ndraw/CHUNK))
        btasks = [('boot', n_, h_, c_, min(CHUNK, ndraw - c_*CHUNK)) for n_ in NAMES for h_ in (False, True) for c_ in range(nch)]
        B, done = {}, 0
        for task, res in pool.imap_unordered(work, btasks):
            B[task] = res
            done += 1
            if done % 16 == 0 or done == len(btasks):
                print(f"  [draws: {done} of {len(btasks)} chunks, {time.time() - t0:.0f} s]", flush=True)

    def draws(name, held):
        rows = [x for c_ in range(nch) for x in B[('boot', name, held, c_, min(CHUNK, ndraw - c_*CHUNK))]]
        return np.array([x[0] for x in rows]), np.array([x[1] != '' for x in rows])

    out("PART 1  THE EDGES: the optimum of each set on the opened grid")
    for name in NAMES:
        out(f"  {name}")
        for held in (False, True):
            r = D[('direct', name, held, None, 2.5)]
            lo, hi = interval(r['prof'], GRID, r['i'])
            a = aug[('august', name, held)]
            th = r['th']
            fb = '^' if th[1] >= 2.499 else 'v' if th[1] <= 0.301 else ' '
            ab = '' if held else ('^' if th[0] >= -9.405 else 'v' if th[0] <= -10.595 else '')
            sb = '^' if th[2] >= 0.399 else 'v' if th[2] <= 0.0011 else ''
            out(f"    {mode(held)}: lambda {r['lam']:+.3f}{star(r['flag'])} interval {lo} to {hi}; "
                f"a0 {10**th[0]/1e-10:4.2f}e-10{ab}, disk factor {th[1]:4.2f}{fb}, scatter {th[2]:.3f}{sb}; "
                f"smallest nu {r['numin']:.2f}; on the August grid {a['lam']:+.3f}{star(a['flag'])}")
            p = r['prof']
            at0, at1 = p[int(np.argmin(np.abs(GRID)))] - p[r['i']], p[int(np.argmin(np.abs(GRID - 1.0)))] - p[r['i']]
            x, e = draws(name, held)
            q = np.nanpercentile(x, [5, 50, 95])
            out(f"             -2 ln L above the minimum: at lambda = 0 {at0:6.1f}, at lambda = 1 {at1:6.1f}; "
                f"draws: 5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}, {100*np.mean(e):.0f}% at an end"
                f"{'' if np.isfinite(x).all() else f', {int(np.sum(~np.isfinite(x)))} draws without a fit'}")
    out("    (^ v: a fitted parameter at its upper or lower bound; smallest nu below 1: less than Newtonian gravity at some point;")
    out("     the interval is where -2 ln L stands 1 above its lowest grid value; the smallest nu is taken at that grid value)")
    out()

    out("PART 2  KIND AND SPEED: differences over the paired draws; the mark is read with a0 held")
    verdicts = {}
    for tag, na, nb in COMPARE:
        out(f"  {tag}: {na} minus {nb}")
        for held in (True, False):
            ra, rb = D[('direct', na, held, None, 2.5)], D[('direct', nb, held, None, 2.5)]
            (xa, ea), (xb, eb) = draws(na, held), draws(nb, held)
            d = xa - xb
            d = d[np.isfinite(d)]
            q = np.percentile(d, [5, 50, 95])
            share = float(np.mean(d <= 0))
            both = ra['prof'] + rb['prof']
            common = np.isfinite(both)
            gain = float(np.min(both[common]) - ra['prof'][ra['i']] - rb['prof'][rb['i']]) if common.any() else float('nan')
            bound = ' (a bound: an optimum sits at an end)' if (ra['flag'] or rb['flag']) else ''
            v = 'ENTERS' if share <= MARK_SHARE else 'does not enter'
            if held:
                verdicts[tag] = v + bound
            out(f"    {mode(held)}: {ra['lam']:+.3f}{star(ra['flag'])} minus {rb['lam']:+.3f}{star(rb['flag'])} = {ra['lam'] - rb['lam']:+.3f}; "
                f"draws: 5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}; at or below zero {share:.3f}"
                f"{' -> ' + v + bound if held else ''}; gain of two dials over one {gain:.1f}")
    out("  VERDICTS (a0 held; ENTERS if at most 5% of the draws are at or below zero): "
        + '; '.join(f"{t} {verdicts[t]}" for t, _, _ in COMPARE))
    out("  forecasts of the note: K-slow enters 0.55, K-middle 0.15, S-disk 0.85, S-gas 0.60")
    out()

    out("PART 3  THE DISK FACTOR (1 is the catalogue's mass-to-light ratio 0.5 at 3.6 micron)")
    for name in PART3:
        out(f"  {name}")
        for held in (False, True):
            ro = D[('direct', name, held, None, FOPEN)]
            base = ro['prof'][ro['i']]
            cells = []
            for f_ in FLADDER:
                r = D[('direct', name, held, f_, max(2.5, f_))]
                cells.append(f"{f_:g}: {r['lam']:+.3f}{star(r['flag'])} "
                             + (f"({r['prof'][r['i']] - base:+.1f})" if r['nneg'] == 0 else f"(without {r['nneg']} points)"))
            r25 = D[('direct', name, held, None, 2.5)]
            out(f"    {mode(held)}, factor held at " + ', '.join(cells))
            out(f"             factor free up to 2.5: {r25['lam']:+.3f}{star(r25['flag'])} at {r25['th'][1]:.2f}; "
                f"free up to {FOPEN:g}: {ro['lam']:+.3f}{star(ro['flag'])} at {ro['th'][1]:.2f}, smallest nu {ro['numin']:.2f} "
                f"(in brackets: -2 ln L above this fit)")
    out("    (a held factor at which the Newtonian pull of some points is not positive is fitted without those points,")
    out("     as the engine's loader does at the factor 1; its -2 ln L is then not comparable and is not printed)")
    name = 'gas-dominated, all'
    rows = [D[('direct', name, False, f_, max(2.5, f_))] for f_ in FLADDER]
    nofit = [f"{f_:g}" for f_, r in zip(FLADDER, rows) if not np.isfinite(r['lam'])]
    if nofit:
        out(f"  ladder values without a fit, left out of the marks: {', '.join(nofit)}")
    lad = [r['lam'] for r in rows if np.isfinite(r['lam'])]
    lad5 = [r['lam'] for r in rows[:5] if np.isfinite(r['lam'])]
    rng5 = max(lad5) - min(lad5)
    sign = all(x < 0 for x in lad)
    moved = abs(D[('direct', name, False, None, FOPEN)]['lam'] - D[('direct', name, False, None, 2.5)]['lam'])
    ends = [f"{f_:g}" for f_, r in zip(FLADDER, rows) if r['flag']]
    out(f"  MARKS on the gas-dominated class with a0 free (ladder values at an end of the grid or of the family: "
        f"{', '.join(ends) if ends else 'none'}): the sign {'SURVIVES' if sign else 'DOES NOT SURVIVE'} "
        f"(highest value on the ladder {max(lad):+.3f}); range over 0.5 to 2.5: {rng5:.3f} -> "
        f"{'IMMUNE' if rng5 <= 0.25 else 'DEPENDS' if rng5 > 0.5 else 'MILD'}; opening the bound moves the dial by {moved:.3f} -> "
        f"{'PINNED BY THE BOUND' if moved > 0.25 else 'not pinned'}")
    out("  forecasts of the note: SIGN SURVIVES 0.70; IMMUNE 0.20, MILD 0.35, DEPENDS 0.45; PINNED 0.40")
    out()
    out(f"checks: {sum(CHECKS)} of {len(CHECKS)} passed; {time.time() - t0:.0f} s on {nproc} processes")
    return finish(0)


def added():
    """the additions written in the first outcome of the ninth note, before they were run; no marks"""
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    ndraw = int(sys.argv[3]) if len(sys.argv) > 3 else NDRAW
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else max(1, min(14, (os.cpu_count() or 2) - 2))
    t0 = time.time()
    nch = int(math.ceil(ndraw/CHUNK))
    gd = 'gas-dominated, all'
    out()
    out(f"seed_bands.py, the additions, run {stamp}")
    out("ADDED AFTER THE FIRST RUN (no marks), as written in the first outcome of the ninth note before this run")
    out(f"grid, walk, draws and seeds as in the first run ({ndraw} draws; the same galaxies drawn); * # as there")
    out()
    tasks = [('direct', n_, h_, f_, 2.5) for n_ in NAMES for h_ in (False, True) for f_ in (1.0, None)]
    tasks += [('direct', gd, False, f_, 2.5) for f_ in (0.5, 2.0)]
    btasks = [('boot2', n_, h_, c_, min(CHUNK, ndraw - c_*CHUNK), 1.0, 2.5) for n_ in NAMES for h_ in (False, True) for c_ in range(nch)]
    btasks += [('boot2', gd, h_, c_, min(CHUNK, ndraw - c_*CHUNK), None, FOPEN) for h_ in (False, True) for c_ in range(nch)]
    with multiprocessing.get_context('spawn').Pool(nproc) as pool:
        D = dict(pool.imap_unordered(work, tasks))
        B, done = {}, 0
        for task, res in pool.imap_unordered(work, btasks):
            B[task] = res
            done += 1
            if done % 16 == 0 or done == len(btasks):
                print(f"  [draws: {done} of {len(btasks)} chunks, {time.time() - t0:.0f} s]", flush=True)

    def draws(name, held, fheld, fmax):
        rows = [x for c_ in range(nch) for x in B[('boot2', name, held, c_, min(CHUNK, ndraw - c_*CHUNK), fheld, fmax)]]
        return np.array([x[0] for x in rows]), np.array([x[1] != '' for x in rows]), np.array([x[2] for x in rows])

    i0, i1 = int(np.argmin(np.abs(GRID))), int(np.argmin(np.abs(GRID - 1.0)))
    out("ADDITION 1  EVERY SET WITH THE DISK FACTOR HELD AT 1 (the catalogue's mass-to-light ratio)")
    for name in NAMES:
        out(f"  {name}")
        for held in (False, True):
            r, rf = D[('direct', name, held, 1.0, 2.5)], D[('direct', name, held, None, 2.5)]
            lo, hi = interval(r['prof'], GRID, r['i'])
            p = r['prof']
            x, e, _ = draws(name, held, 1.0, 2.5)
            q = np.nanpercentile(x, [5, 50, 95])
            out(f"    {mode(held)}: lambda {r['lam']:+.3f}{star(r['flag'])} interval {lo} to {hi}; a0 {10**r['th'][0]/1e-10:4.2f}e-10, "
                f"scatter {r['th'][2]:.3f}; smallest nu {r['numin']:.2f}; -2 ln L above the fit with the factor free "
                f"({rf['lam']:+.3f} at {rf['th'][1]:.2f}): {p[r['i']] - rf['prof'][rf['i']]:.1f}")
            out(f"             -2 ln L above the minimum: at lambda = 0 {p[i0] - p[r['i']]:6.1f}, at lambda = 1 {p[i1] - p[r['i']]:6.1f}; "
                f"draws: 5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}, {100*np.mean(e):.0f}% at an end")
    out("  the four differences of Part 2 at the factor 1 (no mark; the first run's rule would read the share with a0 held)")
    for tag, na, nb in COMPARE:
        for held in (True, False):
            ra, rb = D[('direct', na, held, 1.0, 2.5)], D[('direct', nb, held, 1.0, 2.5)]
            d = draws(na, held, 1.0, 2.5)[0] - draws(nb, held, 1.0, 2.5)[0]
            d = d[np.isfinite(d)]
            q = np.percentile(d, [5, 50, 95])
            both = ra['prof'] + rb['prof']
            gain = float(np.min(both[np.isfinite(both)]) - ra['prof'][ra['i']] - rb['prof'][rb['i']])
            out(f"    {tag:8s} {mode(held)}: {ra['lam']:+.3f}{star(ra['flag'])} minus {rb['lam']:+.3f}{star(rb['flag'])} = {ra['lam'] - rb['lam']:+.3f}; "
                f"draws: 5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}; at or below zero {float(np.mean(d <= 0)):.3f}; "
                f"gain of two dials over one {gain:.1f}")
    out()
    out("ADDITION 2  THE GAS-DOMINATED CLASS WITH THE DISK FACTOR FREE UP TO 10: the draws")
    for held in (False, True):
        x, e, f = draws(gd, held, None, FOPEN)
        qf, qx = np.nanpercentile(f, [5, 50, 95]), np.nanpercentile(x, [5, 50, 95])
        out(f"    {mode(held)}: fitted factor 5th {qf[0]:.2f}, median {qf[1]:.2f}, 95th {qf[2]:.2f}; share above 1.5: {np.mean(f > 1.5):.3f}, "
            f"above 2.5: {np.mean(f > 2.5):.3f}, at 10: {np.mean(f >= 9.99):.3f}; dial 5th {qx[0]:+.3f}, median {qx[1]:+.3f}, 95th {qx[2]:+.3f}, "
            f"{100*np.mean(e):.0f}% at an end")
    a, b = D[('direct', gd, False, 0.5, 2.5)], D[('direct', gd, False, 2.0, 2.5)]
    out(f"  the August check that was withdrawn, in its own terms (a0 free; the dial at the factor 0.5 against 2.0, to agree within 0.2): "
        f"{a['lam']:+.3f} against {b['lam']:+.3f}, difference {abs(a['lam'] - b['lam']):.3f}")
    out()
    out(f"{time.time() - t0:.0f} s on {nproc} processes")
    return finish(0)


def finish(code):
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(LINES) + '\n')
    return code


if __name__ == '__main__':
    sys.exit(added() if len(sys.argv) > 2 and sys.argv[2] == 'added' else main())
