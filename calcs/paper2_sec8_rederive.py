"""
Paper 2, section 8: an independent re-derivation of the fits to the gas-dominated galaxies.

Everything here (likelihood, optimiser, per-galaxy profiling, resampling) is written from
the formulas of the specification alone. Only the data points come from the shared loader
calcs/seed_bands.py, which is imported and never read; none of its likelihood or fit
functions is called.

Run from the repository root:

    py -I -X utf8 calcs/paper2_sec8_rederive.py

Output: data/paper2_sec8_rederive.txt

The model. For galaxy j with points i,

    g_N,i = g_gas,i + F_j * g_dsk,i + g_bul,i          (F_j = 1: the catalogue's disk)
    p_i   = log10( g_N,i * nu(g_N,i / a0) )
    nu(y) = (1 - lam) * nu_s(y) + lam * nu_B(y)
    nu_s  = sqrt( (1 + sqrt(1 + 4/y^2)) / 2 ),   nu_B = 1 / (1 - exp(-sqrt(y)))

lam is the dial (the coefficient of the paper is c1 = lam / 2). With a_i = obs_i - p_i,
v_i = sig2_i + s^2 and a vertical offset per galaxy of prior width w_j, integrated out,

    -2 ln L_j = sum a^2/v - (sum a/v)^2 / (sum 1/v + 1/w_j^2) + sum ln v + ln(1 + w_j^2 sum 1/v)

A parameter point is not allowed if any g_N,i <= 0 or any nu <= 0.05.

The script was first run without its last blocks. "ADDED AFTER THE TARGETS WERE OPENED"
was written after the comparison with the numbers of 2026-12-13, to find the reason of
the largest gaps. "ADDED 2026-12-14, SECOND REQUEST" (T9, T10, T11) was asked for after
that; it can be run alone and appended to the existing output with

    py -I -X utf8 calcs/paper2_sec8_rederive.py --second

Neither block changes anything that is computed before it; a full run prints everything.

The lock. Half of the galaxies are held back. A value that belongs to one galaxy is
printed only for galaxies of the first half; fits over a whole set print set-level
numbers only; no count over a set that holds locked galaxies is printed.
"""
import os

# one thread per process: the arrays are small and the resampling runs in parallel processes
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import csv
import importlib.util
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize, minimize_scalar

A0_HELD = 1.2e-10
LA0_LO, LA0_HI = -10.6, -9.4        # log10 a0
F_LO = 0.3                          # common disk factor, lower bound
S_LO, S_HI = 0.001, 0.4 - 1e-9      # intrinsic scatter, dex
LAM_LO, LAM_HI = -6.0, 6.0          # range of the dial
NU_MIN = 0.05
W_MIN = 1e-4                        # below this width the offset terms are dropped
D_MAX = 0.9                         # a galaxy's own factor is f * 10^d, |d| <= D_MAX
D_PRIOR = 0.3                       # penalty (d / D_PRIOR)^2
BIG = 1e30                          # stands for "not allowed"

N_DRAWS = 200
SEED = 20261214
N_DRAWS_2 = 2000                    # the second resampling (T2 and T3 only), added after the comparison
SEED_2 = 20261215

OUT_PATH = os.path.join('data', 'paper2_sec8_rederive.txt')

_BASE = None                        # the point arrays (set in the main process and in each worker)


# ----------------------------------------------------------------------------- the model

def nu_family(y, lam):
    nu_s = np.sqrt(0.5 * (1.0 + np.sqrt(1.0 + 4.0 / (y * y))))
    nu_b = 1.0 / (1.0 - np.exp(-np.sqrt(y)))
    return (1.0 - lam) * nu_s + lam * nu_b


class Instance:
    """The points of a list of galaxies (a galaxy may repeat; each repeat is its own galaxy)."""

    def __init__(self, cat, lab, svec, base=None):
        base = _BASE if base is None else base
        cat = np.asarray(cat, dtype=np.int64)
        self.lab = np.asarray(lab, dtype=np.int64)
        self.w = np.asarray(svec, dtype=float).copy()
        self.n = self.w.size
        self.gg = base['g_gas'][cat]
        self.gd = base['g_dsk'][cat]
        self.gb = base['g_bul'][cat]
        self.obs = base['LGOBS0'][cat]
        self.sig2 = base['sig2'][cat]
        self.npts = cat.size
        # indicator matrix: (M @ x)[j] = sum of x over the points of galaxy j
        self.M = np.zeros((self.n, self.npts))
        self.M[self.lab, np.arange(self.npts)] = 1.0
        self.rows = np.arange(self.n)

    def with_width(self, value):
        """The same galaxies with every offset width set to one value."""
        other = Instance.__new__(Instance)
        other.__dict__.update(self.__dict__)
        other.w = np.full(self.n, float(value))
        return other


def galaxy_m2ll(inst, lam, a0, F, s):
    """-2 ln L of each galaxy. F: disk factor per point, shape (npts, K) or a scalar.
    Returns shape (n, K); +inf where the point of parameter space is not allowed."""
    gN = inst.gg[:, None] + F * inst.gd[:, None] + inst.gb[:, None]
    bad = ~(gN > 0.0)
    gN = np.where(bad, 1e-11, gN)
    nu = nu_family(gN / a0, lam)
    bad_nu = ~(nu > NU_MIN)
    bad |= bad_nu
    nu = np.where(bad_nu, 1.0, nu)
    a = inst.obs[:, None] - np.log10(gN * nu)
    v = inst.sig2 + s * s
    iv = 1.0 / v
    S0 = inst.M @ iv
    S1 = inst.M @ (a * iv[:, None])
    S2 = inst.M @ (a * a * iv[:, None])
    SL = inst.M @ np.log(v)
    use = inst.w >= W_MIN
    w2 = np.where(use, inst.w, 1.0) ** 2
    shrink = np.where(use, 1.0 / (S0 + 1.0 / w2), 0.0)
    lndet = np.where(use, np.log1p(w2 * S0), 0.0)
    out = S2 - S1 * S1 * shrink[:, None] + (SL + lndet)[:, None]
    nbad = inst.M @ bad.astype(float)
    out[nbad > 0.0] = np.inf
    return out


def total_common(inst, lam, la0, f, s):
    """Sum over galaxies, every galaxy with the same disk factor f."""
    t = galaxy_m2ll(inst, lam, 10.0 ** la0, f, s).sum()
    return t if np.isfinite(t) else BIG


# ----------------------------------------------------------------------------- a factor per galaxy

_D1 = np.linspace(-D_MAX, D_MAX, 37)          # step 0.05
_OFF2 = np.linspace(-0.06, 0.06, 13)          # step 0.01
_OFF3 = np.linspace(-0.012, 0.012, 13)        # step 0.002
_H3 = _OFF3[1] - _OFF3[0]


def penalised(inst, lam, a0, f, s, D, dprior=D_PRIOR):
    """-2 ln L_j + (d_j / dprior)^2 for trial values D of shape (n, K) of each galaxy's d
    (dprior = 0.3 everywhere except T9, which asks for 0.1)."""
    F = f * 10.0 ** D[inst.lab]
    return galaxy_m2ll(inst, lam, a0, F, s) + (D / dprior) ** 2


def profile_own(inst, lam, a0, f, s, dprior=D_PRIOR):
    """Minimise over each galaxy's d in [-0.9, 0.9]: three nested grids (steps 0.05, 0.01,
    0.002) and a parabola through the lowest three values of the last.
    Returns (minimum per galaxy, d per galaxy); the minimum is +inf if no d is allowed."""
    rows = inst.rows
    D = np.broadcast_to(_D1, (inst.n, _D1.size))
    P = penalised(inst, lam, a0, f, s, D, dprior)
    k = np.argmin(P, axis=1)
    best = P[rows, k]
    dbest = _D1[k]
    if not np.all(np.isfinite(best)):
        return best, dbest
    for off in (_OFF2, _OFF3):
        D = np.clip(dbest[:, None] + off[None, :], -D_MAX, D_MAX)
        P = penalised(inst, lam, a0, f, s, D, dprior)
        k = np.argmin(P, axis=1)
        new = P[rows, k]
        take = new < best
        dbest = np.where(take, D[rows, k], dbest)
        best = np.where(take, new, best)
    # parabola through the lowest value of the last grid and its two neighbours
    ki = np.clip(k, 1, _OFF3.size - 2)
    x0, x1, x2 = D[rows, ki - 1], D[rows, ki], D[rows, ki + 1]
    y0, y1, y2 = P[rows, ki - 1], P[rows, ki], P[rows, ki + 1]
    with np.errstate(invalid='ignore', divide='ignore'):
        den = y0 - 2.0 * y1 + y2
        even = (np.abs((x1 - x0) - _H3) < 1e-9) & (np.abs((x2 - x1) - _H3) < 1e-9)
        ok = even & np.isfinite(y0) & np.isfinite(y2) & (den > 0.0)
        shift = np.where(ok, 0.5 * _H3 * (y0 - y2) / np.where(ok, den, 1.0), 0.0)
    shift = np.clip(shift, -1.5 * _H3, 1.5 * _H3)
    dv = np.clip(x1 + shift, -D_MAX, D_MAX)
    Pv = penalised(inst, lam, a0, f, s, dv[:, None], dprior)[:, 0]
    take = Pv < best
    dbest = np.where(take, dv, dbest)
    best = np.where(take, Pv, best)
    return best, dbest


def total_own(inst, lam, la0, f, s, dprior=D_PRIOR):
    """Sum over galaxies with every galaxy's own d profiled; the penalties are in the sum."""
    best, _ = profile_own(inst, lam, 10.0 ** la0, f, s, dprior)
    t = best.sum()
    return t if np.isfinite(t) else BIG


# ----------------------------------------------------------------------------- fits at a fixed dial

class Mode:
    """Which parameters are free. a0free: log10 a0 fitted, else a0 = 1.2e-10.
    fheld: None (f fitted in [0.3, fmax]) or its held value. own: a factor per galaxy,
    with the penalty (d_j / dprior)^2."""

    def __init__(self, a0free, fheld=None, fmax=10.0, own=False, dprior=D_PRIOR):
        self.a0free, self.fheld, self.fmax, self.own = a0free, fheld, fmax, own
        self.dprior = dprior
        self.free = (['la0'] if a0free else []) + (['f'] if fheld is None else []) + ['s']
        lo = {'la0': LA0_LO, 'f': F_LO, 's': S_LO}
        hi = {'la0': LA0_HI, 'f': fmax, 's': S_HI}
        st = {'la0': 0.05, 'f': 0.15, 's': 0.01}
        self.lo = np.array([lo[p] for p in self.free])
        self.hi = np.array([hi[p] for p in self.free])
        self.steps = np.array([st[p] for p in self.free])

    def unpack(self, x):
        """Free-parameter vector -> (log10 a0, f, s)."""
        i = 0
        if self.a0free:
            la0 = x[i]; i += 1
        else:
            la0 = np.log10(A0_HELD)
        if self.fheld is None:
            f = x[i]; i += 1
        else:
            f = self.fheld
        return la0, f, x[i]

    def pack(self, la0, f, s):
        x = []
        if self.a0free:
            x.append(la0)
        if self.fheld is None:
            x.append(f)
        x.append(s)
        return np.array(x, dtype=float)

    def total(self, inst, lam, la0, f, s):
        if self.own:
            return total_own(inst, lam, la0, f, s, self.dprior)
        return total_common(inst, lam, la0, f, s)


def nelder_mead(fun, x0, lo, hi, steps, tight):
    """Nelder-Mead inside the bounds, restarted from its own result with a smaller simplex
    until a restart gains nothing."""
    xtol, ftol, nrestart = (1e-6, 1e-9, 3) if tight else (1e-4, 1e-6, 1)
    x = np.array(x0, dtype=float)
    fx = fun(x)
    st = np.array(steps, dtype=float)
    bounds = list(zip(lo, hi))
    for _ in range(nrestart + 1):
        sim = np.tile(x, (x.size + 1, 1))
        for i in range(x.size):
            sim[i + 1, i] = x[i] + st[i] if x[i] + st[i] <= hi[i] else x[i] - st[i]
        res = minimize(fun, x, method='Nelder-Mead', bounds=bounds,
                       options={'initial_simplex': sim, 'xatol': xtol, 'fatol': ftol,
                                'maxiter': 4000, 'maxfev': 4000})
        gain = fx - res.fun
        if res.fun < fx:
            x, fx = np.array(res.x), float(res.fun)
        if gain < 100.0 * ftol:
            break
        st = st * 0.5
    return x, fx


def fit_scatter_only(fun1):
    """One free parameter (s): a coarse grid, then a bounded search between its neighbours."""
    sg = np.geomspace(S_LO, S_HI, 16)
    vals = np.array([fun1(s) for s in sg])
    k = int(np.argmin(vals))
    if vals[k] >= BIG:
        return None, BIG
    a, b = sg[max(k - 1, 0)], sg[min(k + 1, sg.size - 1)]
    res = minimize_scalar(fun1, bounds=(a, b), method='bounded', options={'xatol': 1e-8})
    if res.fun < vals[k]:
        return float(res.x), float(res.fun)
    return float(sg[k]), float(vals[k])


def inner_fit(inst, mode, lam, start=None, tight=True):
    """Minimise over the free parameters at a fixed dial.
    Returns (value, (log10 a0, f, s)); (BIG, None) if nothing is allowed."""

    def fun(x):
        if np.any(x < mode.lo) or np.any(x > mode.hi):
            return BIG
        la0, f, s = mode.unpack(x)
        return mode.total(inst, lam, la0, f, s)

    if len(mode.free) == 1:
        s, val = fit_scatter_only(lambda s: fun(np.array([s])))
        if s is None:
            return BIG, None
        la0, f, _ = mode.unpack(np.array([s]))
        return val, (la0, f, s)

    cands = []
    if start is not None:
        x = mode.pack(*start)
        fx = fun(x)
        if fx < BIG:
            cands.append((fx, x))
        elif mode.a0free:
            # the wall at negative dial recedes as a0 rises: step a0 up until allowed
            for k in range(1, 30):
                x2 = x.copy()
                x2[0] = min(x[0] + 0.05 * k, mode.hi[0])
                f2 = fun(x2)
                if f2 < BIG:
                    cands.append((f2, x2))
                    break
                if x2[0] >= mode.hi[0]:
                    break
    nstart = 1
    if not cands:
        # a coarse scan of the box
        nstart = 2
        axes = []
        for p, lo, hi in zip(mode.free, mode.lo, mode.hi):
            if p == 'la0':
                axes.append(np.linspace(lo + 0.1, hi - 0.02, 6))
            elif p == 'f':
                axes.append(np.geomspace(lo, hi, 6))
            else:
                axes.append(np.array([0.05, 0.12]))
        mesh = np.array(np.meshgrid(*axes, indexing='ij')).reshape(len(axes), -1).T
        vals = np.array([fun(x) for x in mesh])
        for i in np.argsort(vals)[:2]:
            if vals[i] < BIG:
                cands.append((vals[i], mesh[i]))
    if not cands:
        return BIG, None
    best_x, best_f = None, BIG
    for _, x in cands[:nstart]:
        xr, fr = nelder_mead(fun, x, mode.lo, mode.hi, mode.steps, tight)
        if fr < best_f:
            best_x, best_f = xr, fr
    return best_f, mode.unpack(best_x)


# ----------------------------------------------------------------------------- the dial

def dial_fit(inst, mode, step=0.25, tight=True):
    """The dial that minimises the profile (all other free parameters refitted at each dial).
    A grid from -6 to +6, each value started from its neighbour's solution, then a bounded
    search between the neighbours of the lowest grid value.
    Returns a dict: lam (continuous minimum), lam_par (parabola through the lowest three
    grid values, the method the specification describes), la0, f, s, m2ll, edge."""
    grid = np.arange(LAM_LO, LAM_HI + 0.5 * step, step)
    i0 = int(np.argmin(np.abs(grid)))
    prof = np.full(grid.size, BIG)
    sols = [None] * grid.size
    prof[i0], sols[i0] = inner_fit(inst, mode, grid[i0], None, tight)
    for direction in (1, -1):
        prev = sols[i0]
        i = i0 + direction
        while 0 <= i < grid.size:
            prof[i], sols[i] = inner_fit(inst, mode, grid[i], prev, tight)
            if sols[i] is not None:
                prev = sols[i]
            i += direction
    k = int(np.argmin(prof))
    if prof[k] >= BIG:
        return None
    # parabola through the lowest three grid values
    lam_par = float(grid[k])
    if 0 < k < grid.size - 1 and prof[k - 1] < BIG and prof[k + 1] < BIG:
        den = prof[k - 1] - 2.0 * prof[k] + prof[k + 1]
        if den > 0.0:
            lam_par = float(grid[k] + 0.5 * step * (prof[k - 1] - prof[k + 1]) / den)
    # continuous minimum between the neighbours
    a, b = grid[max(k - 1, 0)], grid[min(k + 1, grid.size - 1)]
    res = minimize_scalar(lambda lam: inner_fit(inst, mode, lam, sols[k], tight)[0],
                          bounds=(a, b), method='bounded',
                          options={'xatol': 1e-4 if tight else 2e-3})
    lam = float(res.x)
    val, sol = inner_fit(inst, mode, lam, sols[k], tight)
    if not val < prof[k]:
        lam, val, sol = float(grid[k]), float(prof[k]), sols[k]
    edge = (lam - LAM_LO < 0.01) or (LAM_HI - lam < 0.01)
    return {'lam': lam, 'lam_par': lam_par, 'la0': sol[0], 'f': sol[1], 's': sol[2],
            'm2ll': val, 'edge': edge, 'grid': grid, 'prof': prof, 'sols': sols}


def joint_fit(inst, mode, lam0=0.0):
    """A check of dial_fit by another route: Nelder-Mead over the dial and the other free
    parameters together, started at dial lam0 from that dial's own solution."""
    v0, sol0 = inner_fit(inst, mode, lam0, None, True)
    lo = np.concatenate(([LAM_LO], mode.lo))
    hi = np.concatenate(([LAM_HI], mode.hi))
    steps = np.concatenate(([0.3], mode.steps))

    def fun(x):
        if np.any(x < lo) or np.any(x > hi):
            return BIG
        la0, f, s = mode.unpack(x[1:])
        return mode.total(inst, x[0], la0, f, s)

    x, fx = nelder_mead(fun, np.concatenate(([lam0], mode.pack(*sol0))), lo, hi, steps, True)
    return float(x[0]), fx


# ----------------------------------------------------------------------------- resampling

def _init_worker(base):
    global _BASE
    _BASE = base
    warnings.filterwarnings('ignore')


def boot_task(task):
    """One draw of 38 galaxies with replacement: the fits of T2, T3 (f = 1) and T4.
    careful = False: the quick settings (dial grid of 0.5, loose tolerances);
    careful = True: the settings of the fits to the sample itself (a check on a few draws)."""
    idx, cat, lab, svec, careful = task
    inst = Instance(cat, lab, svec)
    step, tight = (0.25, True) if careful else (0.5, False)
    r2 = dial_fit(inst, Mode(True, None, 10.0, False), step=step, tight=tight)
    r3 = dial_fit(inst, Mode(True, 1.0, 10.0, False), step=step, tight=tight)
    r4 = dial_fit(inst, Mode(True, None, 10.0, True), step=step, tight=tight)
    return (idx, r2['lam'], r2['f'], r3['lam'], r4['lam'], r4['f'],
            r2['edge'], r3['edge'], r4['edge'])


def boot_task_common(task):
    """One draw, the two fits with a common factor only (T2 and T3 at f = 1), quick settings."""
    idx, cat, lab, svec = task
    inst = Instance(cat, lab, svec)
    r2 = dial_fit(inst, Mode(True, None, 10.0, False), step=0.5, tight=False)
    r3 = dial_fit(inst, Mode(True, 1.0, 10.0, False), step=0.5, tight=False)
    return idx, r2['f'], r3['lam'], r2['lam']


def worker_count():
    return max(1, min(14, (os.cpu_count() or 2) - 2))


def resample_common(E, gd_keys):
    """The second resampling (N_DRAWS_2 draws, SEED_2) of the 38 for the two fits with a common
    factor. Returns an array with one row per draw: T2 f, T3 dial, T2 dial."""
    rng2 = np.random.default_rng(SEED_2)
    tasks2 = []
    for i in range(N_DRAWS_2):
        pick = rng2.integers(0, len(gd_keys), size=len(gd_keys))
        cat, lab, svec, n = E['make_instance']([gd_keys[j] for j in pick])
        tasks2.append((i, np.asarray(cat), np.asarray(lab), np.asarray(svec)))
    with ProcessPoolExecutor(max_workers=worker_count(), initializer=_init_worker, initargs=(_BASE,)) as ex:
        res2 = list(ex.map(boot_task_common, tasks2, chunksize=8))
    res2.sort(key=lambda r: r[0])
    return np.array([r[1:4] for r in res2], dtype=float)


# ----------------------------------------------------------------------------- main

def load_module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join('calcs', name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def load_points():
    """The points, from the shared loader (imported, not read)."""
    global _BASE
    SB = load_module('seed_bands')
    E = SB.engine()
    _BASE = {k: np.asarray(E[k], dtype=float) for k in ('g_gas', 'g_dsk', 'g_bul', 'LGOBS0', 'sig2')}
    return E


def make_inst(E, keys):
    cat, lab, svec, n = E['make_instance'](list(keys))
    assert n == len(keys)
    return Instance(cat, lab, svec)


def flags(r, mode):
    """Which fitted parameters rest at a bound (a nuisance at its bound is a grid edge)."""
    out = []
    if r['edge']:
        out.append('DIAL AT THE EDGE OF ITS RANGE')
    if mode.a0free and (r['la0'] - LA0_LO < 2e-3 or LA0_HI - r['la0'] < 2e-3):
        out.append('a0 AT ITS BOUND')
    if mode.fheld is None and r['f'] - F_LO < 2e-3:
        out.append('f AT ITS FLOOR')
    if mode.fheld is None and mode.fmax - r['f'] < 2e-3:
        out.append('f AT ITS CEILING %.1f' % mode.fmax)
    if r['s'] - S_LO < 1e-4 or S_HI - r['s'] < 1e-3:
        out.append('s AT ITS BOUND')
    return ('  [' + '; '.join(out) + ']') if out else '  [no parameter at a bound]'


def main():
    global _BASE
    t_start = time.time()
    lines = []

    def out(text=''):
        print(text, flush=True)
        lines.append(text)

    def save():
        with open(OUT_PATH, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('\n'.join(lines) + '\n')

    def clock():
        return '%.1f min' % ((time.time() - t_start) / 60.0)

    # ---- the points, from the shared loader (imported, not read)
    E = load_points()
    gd_keys = list(E['GD_LIST'])
    vmet, vthr = E['VMET'], float(E['VTHR'])
    slow_keys = [k for k in gd_keys if vmet[k] <= vthr]
    mid_keys = [k for k in gd_keys if vmet[k] > vthr]
    assert len(gd_keys) == 38 and len(slow_keys) == 19 and len(mid_keys) == 19

    # galaxy key -> SPARC name: E['gals'][key] is the path of the galaxy's rotation-curve
    # file, <name>_rotmod.dat; the name is the file name without that ending
    def sparc_name(key):
        base = os.path.basename(str(E['gals'][key]).replace('\\', '/'))
        assert base.endswith('_rotmod.dat')
        return base[:-len('_rotmod.dat')]

    half, gas_to_star = {}, {}
    with open(os.path.join('data', 'object_table.csv'), encoding='utf-8') as fh:
        for row in csv.DictReader(fh):
            if row['kind'] == 'disk':
                half[row['name']] = row['half']
                gas_to_star[row['name']] = row['gas_to_star']
    assert all(sparc_name(k) in half for k in gd_keys), 'a galaxy name is missing from the object table'
    assert set(half[sparc_name(k)] for k in gd_keys) <= {'first', 'locked'}
    first_mid = [k for k in mid_keys if half[sparc_name(k)] == 'first']
    first_names = [sparc_name(k) for k in first_mid]

    def instance(keys):
        cat, lab, svec, n = E['make_instance'](list(keys))
        assert n == len(keys)
        return Instance(cat, lab, svec)

    ALL = instance(gd_keys)
    SLOW = instance(slow_keys)
    pos_first = [gd_keys.index(k) for k in first_mid]      # positions of the first-half ten in ALL

    out('PAPER 2, SECTION 8: AN INDEPENDENT RE-DERIVATION (calcs/paper2_sec8_rederive.py)')
    out('run started %s UTC' % time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(t_start)))
    out('points from the shared loader (seed_bands.engine, imported and not read); likelihood,')
    out('optimiser, profiling and resampling written here from the formulas of the specification')
    out('sets: ALL = the 38 gas-dominated galaxies of the loader; SLOW = V <= %.2f km/s (19);' % vthr)
    out('MIDDLE = the other 19; first-half galaxies of MIDDLE: %d' % len(first_mid))
    out('galaxy names: the file name in E["gals"][key] without "_rotmod.dat", matched exactly to')
    out('the column "name" of data/object_table.csv (rows of kind "disk")')
    out('the dial is quoted twice: "dial" = the continuous minimum of the profile (grid of 0.25')
    out('from -6 to +6, then a bounded search between the neighbours of the lowest value);')
    out('"parabola" = the vertex of the parabola through the lowest three grid values')
    out()

    # ---- checks of the machinery
    out('CHECKS OF THE MACHINERY')
    # C1: the analytic offset integral against a numerical one, on one first-half galaxy
    k1 = first_mid[0]
    one = instance([k1])
    lam_c, a0_c, f_c, s_c = 0.4, 1.0e-10, 1.3, 0.06
    analytic = float(galaxy_m2ll(one, lam_c, a0_c, f_c, s_c)[0, 0])
    gN = one.gg + f_c * one.gd + one.gb
    resid = one.obs - np.log10(gN * nu_family(gN / a0_c, lam_c))
    v = one.sig2 + s_c ** 2
    w = one.w[0]
    delta = np.linspace(-12.0 * w, 12.0 * w, 100001)
    expo = -0.5 * (((resid[:, None] - delta[None, :]) ** 2) / v[:, None]).sum(axis=0) - 0.5 * (delta / w) ** 2
    peak = expo.max()
    integral = np.sum(np.exp(expo - peak)) * (delta[1] - delta[0])
    numeric = -2.0 * (peak + np.log(integral)) + np.log(v).sum() + np.log(2.0 * np.pi * w * w)
    out('C1 offset integral, analytic minus numerical (one first-half galaxy): %.2e' % (analytic - numeric))
    # C2: the vectorised profile of d against a scalar search, one galaxy at a time, first-half ten
    def scalar_d(key, lam, s, width=None):
        """A galaxy's d by another route: a scan of 721 values, then a bounded scalar search."""
        g1 = instance([key])
        if width is not None:
            g1 = g1.with_width(width)
        fun_d = lambda d: float(penalised(g1, lam, A0_HELD, 1.0, s, np.array([[d]]))[0, 0])
        dg = np.linspace(-D_MAX, D_MAX, 721)
        vg = np.array([fun_d(d) for d in dg])
        j = int(np.argmin(vg))
        res = minimize_scalar(fun_d, bounds=(dg[max(j - 1, 0)], dg[min(j + 1, dg.size - 1)]),
                              method='bounded', options={'xatol': 1e-10})
        return float(res.x) if res.fun < vg[j] else float(dg[j])

    s_c2 = 0.07
    _, d_vec = profile_own(ALL, 0.0, A0_HELD, 1.0, s_c2)
    worst = max(abs(scalar_d(k, 0.0, s_c2) - d_vec[p]) for k, p in zip(first_mid, pos_first))
    out('C2 a galaxy\'s d, nested grids minus scalar search, largest of the first-half ten: %.1e' % worst)
    save()

    modes = {
        'T1': Mode(True, None, 2.5, False),
        'T2': Mode(True, None, 10.0, False),
        'T3': Mode(True, 1.0, 10.0, False),
        'T4': Mode(True, None, 10.0, True),
    }

    def line(tag, r, mode, full=True):
        txt = '%s dial %+.3f (parabola %+.3f; c1 = dial/2 = %+.3f)' % (tag, r['lam'], r['lam_par'], 0.5 * r['lam'])
        if full:
            txt += '  f %.3f  log10 a0 %.3f (a0 %.3e)  s %.4f  -2lnL %.3f' % (
                r['f'], r['la0'], 10.0 ** r['la0'], r['s'], r['m2ll'])
        return txt + flags(r, mode)

    # ---- T1, T2
    out()
    out('T1. ALL, a0 free, one disk factor f for every galaxy, f <= 2.5')
    R = {}
    R['T1'] = dial_fit(ALL, modes['T1'])
    out(line('T1', R['T1'], modes['T1']))
    out('T2. As T1 with f <= 10')
    R['T2'] = dial_fit(ALL, modes['T2'])
    out(line('T2', R['T2'], modes['T2']))
    save()

    # ---- T3
    out()
    out('T3. ALL, a0 free, f held')
    R3 = {}
    for fh in (0.5, 1.0, 1.5, 2.0, 2.5, 4.0):
        mode = Mode(True, fh, 10.0, False)
        r = dial_fit(ALL, mode)
        R3[fh] = r
        if fh == 1.0:
            R['T3'] = r
        out('T3 f = %.1f: dial %+.3f (parabola %+.3f; c1 %+.3f)  log10 a0 %.3f  s %.4f  -2lnL %.3f  minus T2: %+.3f%s' % (
            fh, r['lam'], r['lam_par'], 0.5 * r['lam'], r['la0'], r['s'], r['m2ll'],
            r['m2ll'] - R['T2']['m2ll'], flags(r, mode)))
    save()

    # ---- T4
    out()
    out('T4. ALL, a0 free, a factor for each galaxy F_j = f * 10^d_j, |d_j| <= 0.9, penalty (d_j/0.3)^2,')
    out('    f <= 10, every d_j minimised at each trial of the other parameters (dial and f only)')
    R['T4'] = dial_fit(ALL, modes['T4'])
    r = R['T4']
    out('T4 dial %+.3f (parabola %+.3f; c1 %+.3f)  f %.3f%s' % (
        r['lam'], r['lam_par'], 0.5 * r['lam'], r['f'], flags(r, modes['T4'])))
    out('(after T4: %s)' % clock())
    save()

    # ---- checks of the optimiser on the fits just made
    out()
    out('CHECKS OF THE OPTIMISER')
    for tag in ('T1', 'T2', 'T3', 'T4'):
        lam_j, val_j = joint_fit(ALL, modes[tag])
        out('C3 %s: all parameters together from dial 0: dial %+.3f, -2lnL minus the profile route %+.2e' % (
            tag, lam_j, val_j - R[tag]['m2ll']))
    for tag in ('T2', 'T3', 'T4'):
        rq = dial_fit(ALL, modes[tag], step=0.5, tight=False)
        out('C4 %s: the quick settings of the resampling (grid of 0.5, loose tolerances) minus the careful ones: '
            'dial %+.4f, f %+.4f' % (tag, rq['lam'] - R[tag]['lam'], rq['f'] - R[tag]['f']))
    out('(after the checks: %s)' % clock())
    save()

    # ---- T6
    out()
    out('T6. SLOW (19 galaxies), a0 held at 1.2e-10, f held: the dial')
    for fh in (0.5, 1.0, 1.5, 2.0, 2.5, 4.0):
        mode = Mode(False, fh, 10.0, False)
        r = dial_fit(SLOW, mode)
        if r is None:
            out('T6 f = %.1f: no allowed point' % fh)
            continue
        out('T6 f = %.1f: dial %+.3f (parabola %+.3f; c1 %+.3f)  s %.4f%s' % (
            fh, r['lam'], r['lam_par'], 0.5 * r['lam'], r['s'], flags(r, mode)))
    save()

    # ---- T7, T8
    out()
    out('T7. A galaxy\'s own disk factor 10^d_j: a0 held, f = 1, dial fixed, penalty (d_j/0.3)^2;')
    out('    s minimises the total over ALL 38 with every d_j profiled (the penalties in the total);')
    out('    values printed for the first-half galaxies of MIDDLE only')
    la0_held = np.log10(A0_HELD)
    T7 = {}
    for wname, inst in (('catalogue widths w_j', ALL), ('every w_j = 1 dex', ALL.with_width(1.0))):
        for lam in (0.0, 1.0):
            s_hat, _ = fit_scatter_only(lambda s: total_own(inst, lam, la0_held, 1.0, s))
            best, d = profile_own(inst, lam, A0_HELD, 1.0, s_hat)
            fac = 10.0 ** d[pos_first]                       # first-half galaxies only
            T7[(wname, lam)] = (s_hat, fac, d[pos_first])
            # the other reading: s minimising the sum without the penalties, at the profiled d_j

            def unpen(s):
                b, dd = profile_own(inst, lam, A0_HELD, 1.0, s)
                t = (b - (dd / D_PRIOR) ** 2).sum()
                return t if np.isfinite(t) else BIG

            s_alt, _ = fit_scatter_only(unpen)
            _, d_alt = profile_own(inst, lam, A0_HELD, 1.0, s_alt)
            shift = float(np.max(np.abs(10.0 ** d_alt[pos_first] - fac)))
            # C5: the printed factors again by the scalar route, one galaxy at a time
            width = None if inst is ALL else 1.0
            c5 = max(abs(10.0 ** scalar_d(k, lam, s_hat, width) - a) for k, a in zip(first_mid, fac))
            T7[(wname, lam)] += (s_alt, shift, c5)
    for wname in ('catalogue widths w_j', 'every w_j = 1 dex'):
        out()
        out('T7, %s' % wname)
        for lam in (0.0, 1.0):
            s_hat, fac, d, s_alt, shift, c5 = T7[(wname, lam)]
            out('  dial %.0f: s = %.4f (if the penalties are left out of the total that s minimises: '
                's = %.4f, largest change of a first-half factor %.3f)' % (lam, s_hat, s_alt, shift))
            out('          C5 the factors below by the scalar route, largest difference: %.1e' % c5)
        out('  %-12s %10s %10s' % ('galaxy', 'dial 0', 'dial 1'))
        f0, f1 = T7[(wname, 0.0)][1], T7[(wname, 1.0)][1]
        d0, d1 = T7[(wname, 0.0)][2], T7[(wname, 1.0)][2]
        for nm, a, b, da, db in zip(first_names, f0, f1, d0, d1):
            note = ''
            if abs(abs(da) - D_MAX) < 1e-6 or abs(abs(db) - D_MAX) < 1e-6:
                note = '   (d at its bound)'
            out('  %-12s %10.3f %10.3f%s' % (nm, a, b, note))
        out('  above 2, of the %d: %d at dial 0, %d at dial 1' % (len(first_names), int((f0 > 2.0).sum()), int((f1 > 2.0).sum())))
        out('  median of the %d: %.3f at dial 0, %.3f at dial 1' % (len(first_names), np.median(f0), np.median(f1)))
    out()
    out('T8. U_j = (10^d_j - 1) / G_j at dial 0 with the catalogue widths, G_j = gas_to_star of')
    out('    data/object_table.csv; first-half galaxies of MIDDLE only')
    f0 = T7[('catalogue widths w_j', 0.0)][1]
    U = []
    out('  %-12s %10s %10s %10s' % ('galaxy', '10^d', 'G', 'U'))
    for nm, a in zip(first_names, f0):
        G = float(gas_to_star[nm])
        U.append((a - 1.0) / G)
        out('  %-12s %10.3f %10.3f %10.3f' % (nm, a, G, U[-1]))
    out('  median U of the %d: %.3f' % (len(U), np.median(U)))
    out('(after T8: %s)' % clock())
    save()

    # ---- T5
    out()
    out('T5. Galaxy resampling: %d draws of 38 galaxies with replacement (numpy default_rng, seed %d),' % (N_DRAWS, SEED))
    out('    the same draws for T2, T3 (f = 1) and T4; quick settings (dial grid of 0.5, then the bounded search)')
    rng = np.random.default_rng(SEED)
    tasks = []
    for i in range(N_DRAWS):
        pick = rng.integers(0, len(gd_keys), size=len(gd_keys))
        cat, lab, svec, n = E['make_instance']([gd_keys[j] for j in pick])
        tasks.append((i, np.asarray(cat), np.asarray(lab), np.asarray(svec), False))
    n_check = min(8, N_DRAWS)
    checks = [t[:4] + (True,) for t in tasks[:n_check]]
    nw = max(1, min(14, (os.cpu_count() or 2) - 2))
    t5 = time.time()
    with ProcessPoolExecutor(max_workers=nw, initializer=_init_worker, initargs=(_BASE,)) as ex:
        fut_check = [ex.submit(boot_task, t) for t in checks]
        res = list(ex.map(boot_task, tasks, chunksize=1))
        res_check = [f.result() for f in fut_check]
    res.sort(key=lambda r: r[0])
    res_check.sort(key=lambda r: r[0])
    quick = np.array([r[1:6] for r in res[:n_check]], dtype=float)
    careful = np.array([r[1:6] for r in res_check], dtype=float)
    worst = np.max(np.abs(quick - careful), axis=0)
    arr = np.array([r[1:6] for r in res], dtype=float)
    edges = np.array([r[6:9] for r in res], dtype=bool)
    out('    %d worker processes, %.1f min' % (nw, (time.time() - t5) / 60.0))
    out('C6 the first %d draws refitted with the careful settings, largest difference from the quick ones:' % n_check)
    out('   T2 dial %.4f, T2 f %.4f, T3 dial %.4f, T4 dial %.4f, T4 f %.4f' % tuple(worst))

    def pct(x):
        return tuple(np.percentile(x, [5, 50, 95]))

    out('T5 T2  f     5/50/95: %.3f / %.3f / %.3f   (draws with f within 0.01 of 10: %d; of 2.5 or less: %d)' % (
        pct(arr[:, 1]) + (int((arr[:, 1] > 9.99).sum()), int((arr[:, 1] <= 2.5).sum()))))
    out('T5 T2  dial  5/50/95: %+.3f / %+.3f / %+.3f   (draws at the edge of the dial\'s range: %d)' % (
        pct(arr[:, 0]) + (int(edges[:, 0].sum()),)))
    out('T5 T3  dial  5/50/95: %+.3f / %+.3f / %+.3f   (draws at the edge: %d; draws with dial < 0: %d)' % (
        pct(arr[:, 2]) + (int(edges[:, 1].sum()), int((arr[:, 2] < 0).sum()))))
    out('T5 T4  dial  5/50/95: %+.3f / %+.3f / %+.3f   (draws at the edge: %d; draws with dial < 0: %d)' % (
        pct(arr[:, 3]) + (int(edges[:, 2].sum()), int((arr[:, 3] < 0).sum()))))
    out('T5 T4  f     5/50/95: %.3f / %.3f / %.3f' % pct(arr[:, 4]))
    out('(after T5: %s)' % clock())
    save()

    # ---- added after the comparison with the targets; it changes no line above
    out()
    out('ADDED AFTER THE TARGETS WERE OPENED (2026-12-14; every line above is computed as in the first run)')
    out('A1. The fits above read at the lowest grid value of the dial (grid of 0.25) instead of at the')
    out('    continuous minimum of the profile: the reading under which the largest gaps to the targets close')
    for tag in ('T1', 'T2', 'T4'):
        r = R[tag]
        k = int(np.argmin(r['prof']))
        sol = r['sols'][k]
        out('A1 %s: lowest grid dial %+.2f: f %.3f, a0 %.3e, -2lnL above the continuous minimum %+.3f; '
            'at the continuous minimum (dial %+.3f): f %.3f, a0 %.3e' % (
                tag, r['grid'][k], sol[1], 10.0 ** sol[0], r['prof'][k] - r['m2ll'],
                r['lam'], r['f'], 10.0 ** r['la0']))
    out('A1 T3, -2lnL minus T2 with both taken at their lowest grid value (in brackets: both at their')
    out('   continuous minimum, as in T3 above):')
    for fh in sorted(R3):
        r = R3[fh]
        k = int(np.argmin(r['prof']))
        out('A1 T3 f = %.1f: %+.3f (%+.3f); lowest grid dial %+.2f, continuous %+.3f' % (
            fh, r['prof'][k] - R['T2']['prof'].min(), r['m2ll'] - R['T2']['m2ll'], r['grid'][k], r['lam']))
    save()

    out()
    out('A2. A second, larger resampling for T2 and T3 (f = 1) only: %d draws, seed %d, quick settings;' % (N_DRAWS_2, SEED_2))
    out('    it asks whether the gaps of T5 to the targets for T3 (0.21 to 0.24) are the noise of 200 draws')
    arr2_full = resample_common(E, gd_keys)       # columns: T2 f, T3 dial, T2 dial
    arr2 = arr2_full[:, :2]
    out('A2 T2  f     5/50/95: %.3f / %.3f / %.3f' % pct(arr2[:, 0]))
    out('A2 T3  dial  5/50/95: %+.3f / %+.3f / %+.3f   (share of draws with dial < 0: %.3f)' % (
        pct(arr2[:, 1]) + (float((arr2[:, 1] < 0).mean()),)))
    nblock = N_DRAWS_2 // 200
    blocks = np.array([np.percentile(arr2[b * 200:(b + 1) * 200], [5, 50, 95], axis=0) for b in range(nblock)])
    # blocks has shape (nblock, 3 percentiles, 2 quantities)
    for q, name, fmt in ((0, 'T2  f   ', '%.2f'), (1, 'T3  dial', '%+.2f')):
        sd = blocks[:, :, q].std(axis=0, ddof=1)
        lo, hi = blocks[:, :, q].min(axis=0), blocks[:, :, q].max(axis=0)
        out(('A2 %s  across %d blocks of 200 draws: 5th ' + fmt + ' to ' + fmt + ' (sd %.2f), median ' + fmt + ' to ' + fmt
             + ' (sd %.2f), 95th ' + fmt + ' to ' + fmt + ' (sd %.2f)') % (
                 name, nblock, lo[0], hi[0], sd[0], lo[1], hi[1], sd[1], lo[2], hi[2], sd[2]))
    out()
    out('total wall-clock: %s' % clock())
    save()

    # ---- the second request (T9, T10, T11)
    second_request(E, out, save, arr2_full, alone=False)


def second_request(E, out, save, arr2_full, alone):
    """T9, T10 and T11, asked on 2026-12-14 after the first comparison. Fits over whole sets
    only: nothing that belongs to one galaxy is printed here.
    arr2_full: the second resampling, one row per draw (T2 f, T3 dial, T2 dial)."""
    t0 = time.time()
    gd_keys = list(E['GD_LIST'])
    dd_keys = list(E['DD_LIST'])
    assert len(gd_keys) == 38 and len(dd_keys) == 111 and not (set(gd_keys) & set(dd_keys))
    ALL = make_inst(E, gd_keys)

    def pct(x):
        return tuple(np.percentile(x, [5, 50, 95]))

    def at_grid(r):
        """The lowest grid value of the dial and the solution there (log10 a0, f, s)."""
        k = int(np.argmin(r['prof']))
        return r['grid'][k], r['sols'][k]

    out()
    out('ADDED 2026-12-14, SECOND REQUEST')
    if alone:
        out('(this block was run alone, with the option --second, and appended to the output of the full run')
        out(' above; for it the %d draws of A2 were drawn and fitted again; a full run prints the same block here)' % N_DRAWS_2)
    out('(as above: "dial" = the continuous minimum of the profile, "parabola" = the vertex through the lowest')
    out(' three values of the grid of 0.25; the values at the lowest grid dial are given beside)')

    # ---- T9
    out()
    out('T9. ALL, a0 free, a factor for each galaxy as in T4 but with the penalty (d_j/0.1)^2, f <= 10')
    m9 = Mode(True, None, 10.0, True, dprior=0.1)
    r9 = dial_fit(ALL, m9)
    g, sol = at_grid(r9)
    out('T9 dial %+.3f (parabola %+.3f; c1 %+.3f)  f %.3f  a0 %.3e; at the lowest grid dial %+.2f: f %.3f, a0 %.3e%s' % (
        r9['lam'], r9['lam_par'], 0.5 * r9['lam'], r9['f'], 10.0 ** r9['la0'], g, sol[1], 10.0 ** sol[0], flags(r9, m9)))
    lam_j, val_j = joint_fit(ALL, m9)
    out('   check, all parameters together from dial 0: dial %+.3f, -2lnL minus the profile route %+.2e' % (
        lam_j, val_j - r9['m2ll']))
    save()

    # ---- T10
    out()
    out('T10. The dial of T2 (ALL, a0 free, one common factor, f <= 10) under resampling')
    out('T10 200 draws (seed %d): the line "T5 T2  dial" above, printed in the first run' % SEED)
    d2 = arr2_full[:, 2]
    out('T10 %d draws (seed %d, the draws of A2): dial 5/50/95: %+.3f / %+.3f / %+.3f' % ((N_DRAWS_2, SEED_2) + pct(d2)))
    nblock = d2.size // 200
    b = np.array([np.percentile(d2[i * 200:(i + 1) * 200], [5, 50, 95]) for i in range(nblock)])
    sd, lo, hi = b.std(axis=0, ddof=1), b.min(axis=0), b.max(axis=0)
    out('T10 across %d blocks of 200 draws: 5th %+.2f to %+.2f (sd %.2f), median %+.2f to %+.2f (sd %.2f), '
        '95th %+.2f to %+.2f (sd %.2f)' % (nblock, lo[0], hi[0], sd[0], lo[1], hi[1], sd[1], lo[2], hi[2], sd[2]))
    out('    draws with the dial within 0.01 of the edge of its range: %d' % int(((d2 - LAM_LO < 0.01) | (LAM_HI - d2 < 0.01)).sum()))
    out('    the same draws again, as a check that they are those of A2: T2 f %.3f / %.3f / %.3f; '
        'T3 dial %+.3f / %+.3f / %+.3f' % (pct(arr2_full[:, 0]) + pct(arr2_full[:, 1])))
    save()

    # ---- T11
    out()
    out('T11. One common factor, a0 free, on two larger sets of the loader (a fit over each whole set)')
    for name, keys in (('full sample (GD_LIST + DD_LIST)', gd_keys + dd_keys),
                       ('disk-dominated (DD_LIST)', dd_keys)):
        inst = make_inst(E, keys)
        for fmax in (2.5, 10.0):
            mode = Mode(True, None, fmax, False)
            r = dial_fit(inst, mode)
            g, sol = at_grid(r)
            out('T11 %s, f <= %.1f: dial %+.3f (parabola %+.3f; c1 %+.3f)  f %.3f  a0 %.3e  s %.4f%s' % (
                name, fmax, r['lam'], r['lam_par'], 0.5 * r['lam'], r['f'], 10.0 ** r['la0'], r['s'], flags(r, mode)))
            lam_j, val_j = joint_fit(inst, mode)
            out('    at the lowest grid dial %+.2f: f %.3f, a0 %.3e; check, all parameters together from dial 0: '
                'dial %+.3f, -2lnL minus the profile route %+.2e' % (g, sol[1], 10.0 ** sol[0], lam_j, val_j - r['m2ll']))
    out()
    out('(the block of the second request: %.1f min)' % ((time.time() - t0) / 60.0))
    save()


def main_second():
    """Only the block of the second request, appended to the existing output of a full run."""
    head = 'ADDED 2026-12-14, SECOND REQUEST'
    with open(OUT_PATH, encoding='utf-8') as fh:
        lines = fh.read().split('\n')
    if head in lines:
        lines = lines[:lines.index(head)]
    while lines and lines[-1] == '':
        lines.pop()

    def out(text=''):
        print(text, flush=True)
        lines.append(text)

    def save():
        with open(OUT_PATH, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('\n'.join(lines) + '\n')

    E = load_points()
    arr2_full = resample_common(E, list(E['GD_LIST']))
    second_request(E, out, save, arr2_full, alone=True)


if __name__ == '__main__':
    warnings.filterwarnings('ignore')
    if '--second' in sys.argv[1:]:
        main_second()
    else:
        main()
