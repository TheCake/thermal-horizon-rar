"""WX looks, step P: the mass level and the fastest pairs against the height of the stars above the
main sequence (DR4-OPEN-READ.md, thirty-first dated addition). Descriptive; no test, no letter, no
archive query.

IMPORTS calcs/dr4_wx_jeans.py (step Q) and through it dr4_wx_form.py, dr4_wx_uneq.py, dr4_wx_rad.py,
dr4_wx_idx.py, dr4_wx_match.py, dr4_wx_read.py and the earlier programs, unchanged. Needs the GPU
(cupy). Three small functions (mg_of_mass, color_of_mg, the combined light of two stars) are copied
from calcs/stage7jz2c_cert.py, which runs fits when imported.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_height.py selftest        unit checks
  py -X utf8 calcs/dr4_wx_height.py gates           P1 (photometry) and the simulated skies (a), (b), (c), (d)
  py -X utf8 calcs/dr4_wx_height.py skytest         the code path of `sky` on simulated velocities (or: sky --synthetic)
  py -X utf8 calcs/dr4_wx_height.py sky             THE REAL READ (once, after the commit; reads the gates record)
Every mode but `sky` without --synthetic removes the measured velocities at loading (relative
velocities, proper motions, radial velocities). G, BP-RP, parallax, ruwe and positions are used in all.
A real run leaves data/dr4_wx_height_sky_started.txt while it runs and, if it does not complete,
data/dr4_wx_height_sky_stopped_<time>.txt; either blocks a further real run unless --after-stop.
BP-RP of the clean pairs is taken once from data/edr3_binaries.fits.gz and kept in
data/dr4_wx_height_cols.npz (tied to the list of catalogue rows).

Definitions beyond the plan.
 Colour: EDR3 BP-RP, valid between -0.5 and 6 (the catalogue stores 1e20 for a missing one).
 Range of the ridge: the 0.5th to 99.5th percentile of colour; a star beyond it is "outside".
 Between the centre of an end bin and its edge the ridge is held constant. DEVIATION: the bluest bins
 hold white dwarfs only, so their running median is the white-dwarf sequence (M_G 12 to 13 where the
 main sequence is at 3), and the plan wants white dwarfs outside. The ridge starts after its last
 step back by more than 1 mag in M_G; bluer stars are "outside" (colour out of range). The classes by
 the ridge as the plan words it are kept, and the sky mode prints their levels beside.
 Cells of mass and distance: the nine of dr4_wx_match.Design, edges from the close pairs of the two
 full samples, for every class, for the dealings and for the matched anchor. A cell of the anchor
 is used if it holds 30 close pairs of the class. Single samples are not matched, as in step Q.
 Resamples: one set of multiplicities per full sample (2,000); a class takes its pairs from it, so
 no resample is keyed by the label of a subset. Sky and reference together, form held.
 Form of the reference: the one fitted on the full samples (per object, per bin; on simulated skies
 fitted on each sky), for the level, Gamma and the median number, in every class.
 Dealings: the classes of all pairs (the fourth, "rest", included) are permuted inside each cell of
 a bin and sample; redder pairs among redder pairs. The 2,000 permutations are the same for every sky.
 Level of a class: C sky / C reference, pairs (draws) with u <= 2. Under 100 pairs: a count only.
 Counts of P4 use u as observed; the reference's counts are sums over pairs of the shares of their
 draws. "Other pairs" of P4: u <= 1.414. Matched to a slice: weights that give the others its bins.
 Skies of (b). Observed magnitude, colour, photometric mass, cell and cut stay those of the sky. A
 star hides a companion with probability f, of mass ratio q; the host's mass m solves
 light(m) + light(q m) = observed light with the table of the photometric masses, by bisection;
 true mass = m (1 + q). Below the table's lowest mass (0.102) the companion's light is that of
 0.102, as in stage7jz2c, while its mass is q m; a host cannot go below 0.102. The factor on the
 speed is sqrt(sum of true / sum of photometric masses) of the pair, in every bin.
 Lift = combined magnitude minus ridge at the flux-weighted colour of the two stars, each put on
 the ridge, less the same for the host alone (zero but where the ridge is clamped).
 Height without companion: w (sqrt(rho) Z + sqrt(1 - rho) z), Z common to the pair, z of the star,
 both normal; w = the 68.27th percentile of delta over 0 < delta <= 1.2 in the star's tenth of
 colour; rho = correlation of the two stars' delta of the sky, pairs with both inside 0.83 mag (the
 clip of stage 3J). Stars outside on the sky stay outside.
 Skies of (c): stars outside keep their photometric mass.
 Marks of (a) are asked of both samples and of the two as one. A sentence of a reading is read on
 the sky if it is made in at most 0.05 of the skies of (a); the two directions count apart.
 Slope of the counts (P5): maximum likelihood of dN/ds ~ s^-p between the edges of the bin.
"""
import argparse
import hashlib
import json
import os
import sys
import tempfile
import textwrap
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import dr4_wx_jeans as JN     # noqa: E402
import dr4_wx_form as FM      # noqa: E402
import dr4_wx_rad as J        # noqa: E402
import dr4_wx_idx as X        # noqa: E402
import dr4_wx_match as M      # noqa: E402
import dr4_wx_read as WXR     # noqa: E402
import dr4_wx_common as CO    # noqa: E402
import dr4_t3_loader as LDR   # noqa: E402
import cupy as cp             # noqa: E402

NAMES, BINS, WIDE, OBJ = M.NAMES, M.BINS, (1, 2, 3), J.OBJ
DATA = os.path.join(ROOT, 'data')
OUT = {k: os.path.join(DATA, f'dr4_wx_height_{k}.txt') for k in ('selftest', 'gates', 'sky', 'skytest')}
MARK = os.path.join(DATA, 'dr4_wx_height_sky_started.txt')
STOPPED = 'dr4_wx_height_sky_stopped'
COLS = os.path.join(DATA, 'dr4_wx_height_cols.npz')
Stop = X.Stop
T0, LAM, MU, TWO = JN.T0, JN.LAM, JN.MU, FM.TWO
CLS = ('A', 'B', 'L', 'rest')
STAR = ('high', 'on the ridge', 'low', 'outside')
REDS = ('all colours', 'redder pairs')
CUT, FAR, RED, CLIP = 0.4, 1.2, 0.80, 0.83
NMIN, NC = 100, 9
FAST = 1.414
UB = (0.0, 1.0, FAST, 1.5, 2.0, np.inf)
SLICE = ((2, '1.414-1.5'), (3, '1.5-2'), (4, 'above 2'))
SEDGE = (0.2, 2.0, 6.0, 20.0, 50.0)
SHORT = {'wb5': 'WB5', 'p1': 'paper', 'both': 'both'}
CASES = (('b1: f 0.124, twin law', (0.124,)*4, 5.0, False), ('b2: f 0.159, uniform q', (0.159,)*4, 0.0, False), ('b3: f 0.30, uniform q', (0.30,)*4, 0.0, False),
         ('b4: f 0.159 close, 0.212 wide', (0.159, 0.212, 0.212, 0.212), 0.0, False), ('b5: b2 with motion', (0.159,)*4, 0.0, True))
LINKS = (('c1: mass x exp(-0.15 delta)', -0.15), ('c2: mass x exp(+0.15 delta)', 0.15))
TAGS = tuple(c[0] for c in CASES) + tuple(c[0] for c in LINKS)
MG_T, MS_T = np.asarray(LDR.MG_T, float), np.asarray(LDR.MS_T, float)


# ------------------------------------------------------------------ photometry
def abs_mag(g, plx):
    """as in the photometric mass (dr4_wx_common._vel_block)"""
    return g + 5*np.log10(np.maximum(plx, 1e-6)) - 10


def valid(c):
    return np.isfinite(c) & (c > -0.5) & (c < 6.0)


class Ridge:
    """running median of M_G in 40 equal bins of colour (calcs/stage3j_massbudget.py), without the white-dwarf bins at its blue end
    unless `whole`"""
    def __init__(self, col, mg, whole=False):
        g = valid(col) & np.isfinite(mg)
        self.lo, self.hi = np.percentile(col[g], [0.5, 99.5])
        e = np.linspace(self.lo, self.hi, 41)
        cc, r = 0.5*(e[:-1] + e[1:]), np.full(40, np.nan)
        for i in range(40):
            m = g & (col >= e[i]) & (col < e[i + 1])
            if m.sum() > 30:
                r[i] = np.median(mg[m])
        v = np.isfinite(r)
        back = np.nonzero(np.diff(r[v]) < -1)[0]
        a = 0 if whole or len(back) == 0 else int(back[-1]) + 1
        self.c, self.m, self.nbin, self.dropped = cc[v][a:], r[v][a:], int(v.sum()) - a, a
        if a:
            self.lo = e[:-1][v][a]
        self.mono = np.maximum.accumulate(self.m)

    def __call__(self, c):
        return np.interp(c, self.c, self.m)

    def color_of_mg(self, mg):                            # stage7jz2c_cert.color_of_mg
        return np.interp(mg, self.mono, self.c)


def star_class(col, d, ridge):
    """0 high, 1 on the ridge, 2 low, 3 outside; and the reason of "outside": 1 no colour, 2 colour out of range, 3 too low, 4 too high"""
    k = np.full(len(d), 3)
    r = np.zeros(len(d), int)
    ok = valid(col)
    inr = ok & (col >= ridge.lo) & (col <= ridge.hi)
    k[inr & (d >= -FAR) & (d < -CUT)] = 0
    k[inr & (np.abs(d) <= CUT)] = 1
    k[inr & (d > CUT) & (d <= FAR)] = 2
    r[~ok], r[ok & ~inr], r[inr & (d > FAR)], r[inr & (d < -FAR)] = 1, 2, 3, 4
    return k, r


def pair_class(k1, k2):
    """0 A, 1 B, 2 L, 3 rest"""
    c = np.full(len(k1), 3)
    c[(k1 == 1) & (k2 == 1)] = 0
    hi, lo = np.minimum(k1, k2), np.maximum(k1, k2)
    c[(hi == 0) & (lo <= 1)] = 1
    c[(lo == 2) & (hi >= 1)] = 2
    return c


def columns(D, log):
    """EDR3 BP-RP and the type of the catalogue for the clean pairs of both samples"""
    rows = np.concatenate([np.asarray(D[nm].Pm['catalogue_row'], np.int64) for nm in NAMES])
    key = hashlib.sha256(rows.tobytes()).hexdigest()
    if not os.path.exists(COLS):
        from astropy.io import fits
        with fits.open(os.path.join(ROOT, 'data', 'edr3_binaries.fits.gz'), memmap=False) as h:
            d = h[1].data
            z = {}
            for c in ('source_id1', 'source_id2', 'bp_rp1', 'bp_rp2', 'phot_g_mean_mag1', 'phot_g_mean_mag2', 'binary_type'):
                a = np.asarray(d[c][rows])
                z[c] = a.astype('U8') if a.dtype.kind in 'SU' else a.astype(a.dtype.newbyteorder('='))
        np.savez(COLS, key=np.array(key), rows=rows, **z)
    z = np.load(COLS, allow_pickle=False)
    if str(z['key']) != key:
        raise Stop('data/dr4_wx_height_cols.npz belongs to other rows; move it aside by hand')
    out, a = {}, 0
    for nm in NAMES:
        P, n = D[nm].Pm, D[nm].n
        q = {c: z[c][a:a + n] for c in z.files if c not in ('key', 'rows')}
        a += n
        for i in '12':
            if not (np.array_equal(q['source_id' + i].astype(np.int64), np.asarray(P[f'source_id{i}_e'], np.int64))
                    and np.array_equal(q['phot_g_mean_mag' + i].astype(float), np.asarray(P[f'g{i}_e'], float))):
                raise Stop(f'{nm}: the rows of the catalogue are not those of the pairs')
        out[nm] = q
    log(f'BP-RP: EDR3, data/edr3_binaries.fits.gz through data/dr4_wx_height_cols.npz; source ids and G of {a} clean pairs equal those of the loaders')
    return out


class Height:
    """heights and classes of the stars and pairs of the two samples"""
    def __init__(self, D, log):
        self.D = D
        q = columns(D, log)
        self.col = {nm: np.stack([q[nm]['bp_rp1'], q[nm]['bp_rp2']], 1).astype(float) for nm in NAMES}
        self.type = {nm: np.char.strip(q[nm]['binary_type'].astype('U8')) for nm in NAMES}
        self.mg = {nm: np.stack([abs_mag(np.asarray(D[nm].Pm[f'g{i}_e'], float), np.asarray(D[nm].Pm[f'plx{i}_e'], float)) for i in '12'], 1) for nm in NAMES}
        self.mass = {nm: np.stack([np.asarray(D[nm].Pm['m1'], float), np.asarray(D[nm].Pm['m2'], float)], 1) for nm in NAMES}
        for nm in NAMES:                                  # G is in single precision in the catalogue
            if np.max(np.abs(np.interp(self.mg[nm], MG_T, MS_T) - self.mass[nm])) > 1e-5:
                raise Stop(f'{nm}: the magnitudes of the heights are not those of the photometric masses')
        a = [np.concatenate([x[nm].ravel() for nm in NAMES]) for x in (self.col, self.mg)]
        self.ridge, self.ridge0 = Ridge(*a), Ridge(*a, whole=True)
        self.d, self.k, self.why, self.cls, self.red, self.cls0, self.k0 = {}, {}, {}, {}, {}, {}, {}
        for nm in NAMES:
            self.k0[nm], _, _, self.cls0[nm] = self.classify(nm, self.ridge0)
            self.k[nm], self.why[nm], self.d[nm], self.cls[nm] = self.classify(nm, self.ridge)
            self.red[nm] = (valid(self.col[nm]) & (self.col[nm] >= RED)).all(1)
        dd = np.concatenate([self.d[nm][(self.k[nm] < 3).all(1)] for nm in NAMES])
        m = (np.abs(dd) < CLIP).all(1)
        self.rho_all, self.rho, self.npair = np.corrcoef(dd.T)[0, 1], np.corrcoef(dd[m].T)[0, 1], len(dd)

    def classify(self, nm, ridge):
        ok = valid(self.col[nm])
        d = np.where(ok, self.mg[nm] - ridge(np.where(ok, self.col[nm], 1.0)), np.nan)
        kr = [star_class(self.col[nm][:, i], np.nan_to_num(d[:, i], nan=99.0), ridge) for i in (0, 1)]
        k, w = (np.stack([x[i] for x in kr], 1) for i in (0, 1))
        return k, w, d, pair_class(k[:, 0], k[:, 1])


# ------------------------------------------------------------------ companions that carry mass and light
def mg_of_mass(m):                                        # stage7jz2c_cert.mg_of_mass
    return np.interp(-np.asarray(m), -MS_T, MG_T)


def pair_light(m, q):
    """(M_G of the host, of the companion, of both); the companion's light not below that of the table's lowest mass"""
    a, b = mg_of_mass(m), mg_of_mass(np.clip(q*m, MS_T[-1], MS_T[0]))
    return a, b, -2.5*np.log10(10**(-0.4*a) + 10**(-0.4*b))


def host_mass(mg, q):
    """host mass whose light with that of q times it is the observed magnitude"""
    lo, hi = np.full(len(mg), MS_T[-1]), np.full(len(mg), MS_T[0])
    for _ in range(50):
        m = 0.5*(lo + hi)
        faint = pair_light(m, q)[2] > mg
        lo, hi = np.where(faint, m, lo), np.where(faint, hi, m)
    return 0.5*(lo + hi)


def lift_of(m, q, ridge):
    """height of the combined light over the ridge at the combined colour (stage7jz2c_cert.combined_delta_grid), less that of the host alone"""
    a, b, t = pair_light(m, q)
    ca, cb = ridge.color_of_mg(a), ridge.color_of_mg(b)
    fa, fb = 10**(-0.4*a), 10**(-0.4*b)
    return t - ridge((fa*ca + fb*cb)/(fa + fb)) - (a - ridge(ca))


def draw_q(n, twins, rng):
    """density proportional to 1 + twins [q >= 0.9] on 0.1 to 1"""
    p = 0.1*(1 + twins)/(0.8 + 0.1*(1 + twins))
    return np.where(rng.random(n) < p, 0.9 + 0.1*rng.random(n), 0.1 + 0.8*rng.random(n))


class Hidden:
    """draws hosts, true masses and heights for the clean pairs"""
    def __init__(self, H):
        self.H = H
        col, d, k = (np.concatenate([x[nm].ravel() for nm in NAMES]) for x in (H.col, H.d, H.k))
        g = k < 3
        self.edge = np.percentile(col[g], np.arange(10, 100, 10))
        b = np.searchsorted(self.edge, col)
        self.width = np.array([np.percentile(d[g & (b == i) & (d > 0)], 68.27) for i in range(10)])
        self.w = {nm: self.width[np.searchsorted(self.edge, H.col[nm])] for nm in NAMES}

    def heights(self, nm, rng):
        z = rng.normal(size=(len(self.w[nm]), 3))
        return self.w[nm]*(np.sqrt(self.H.rho)*z[:, :1] + np.sqrt(1 - self.H.rho)*z[:, 1:])

    def draw(self, nm, f, twins, rng):
        """(class per pair, factor on the speed per pair, host flags, share of hosts at the lowest mass, heights)"""
        H, S = self.H, self.H.D[nm]
        n = S.n
        d = self.heights(nm, rng)
        host = rng.random((n, 2)) < np.asarray(f)[S.sb][:, None]
        q = draw_q(2*n, twins, rng).reshape(n, 2)
        m, mt = H.mass[nm], H.mass[nm].copy()
        h = host_mass(H.mg[nm][host], q[host])
        mt[host] = h*(1 + q[host])
        d[host] += lift_of(h, q[host], H.ridge)
        k = [np.where(H.k[nm][:, i] == 3, 3, star_class(H.col[nm][:, i], d[:, i], H.ridge)[0]) for i in (0, 1)]
        return pair_class(*k), np.sqrt(mt.sum(1)/m.sum(1)), host, float(np.mean(h < MS_T[-1] + 1e-6)) if host.any() else 0.0, d


def link_factor(H, nm, k):
    """factor on the speed when the true mass of a star is its photometric mass times exp(k delta)"""
    m, d = H.mass[nm], np.where(H.k[nm] < 3, H.d[nm], 0.0)
    return np.sqrt((m*np.exp(k*d)).sum(1)/m.sum(1))


def put(sim, q, seed, i, truth, kappa=None, share=None):
    """dr4_wx_jeans.put_sky with a factor on the orbital speed per pair in every bin (kappa: per sample)"""
    for x, nm in enumerate(NAMES):
        S = q.S[nm]
        ln, gam = np.empty(S.n), np.empty(S.n)
        for s in range(4):
            sim.samp.cur = ('m', FM.code(*truth[s]))
            st = dict(WXR.STD_TRUTH, kappa=1.0 if kappa is None else kappa[nm][S.pos[s]], comp=share[nm][s] if share else 0.0, vr_sig=35.0)
            z = dict(WXR.qsub(sim.Q[nm], S.pos[s]), n=len(S.pos[s]))
            v, g, _ = WXR.sim_sky(z, sim.B, sim.samp, st, np.random.default_rng([seed, i, x, s]))
            ln[S.pos[s]], gam[S.pos[s]] = np.log(v), g
        sim.samp.cur = None
        S.ln, S.gam = ln, gam


# ------------------------------------------------------------------ sums by cell and class
def cval(x):
    with np.errstate(divide='ignore', invalid='ignore'):
        return (LAM*x[..., 0] + MU*x[..., 1])/x[..., 2]


def pick(T, r, c):
    """(..., cells, 7) of a table (..., colour, cells, classes, 7): r = 1 redder pairs only, c a class or None"""
    x = T.sum(-4) if r == 0 else T[..., 1, :, :, :]
    return x.sum(-2) if c is None else x[..., c, :]


def level(T, r, c):
    """(C sky, C reference, pairs)"""
    x = pick(T, r, c).sum(-2)
    return cval(x[..., 0:3]), cval(x[..., 3:6]), x[..., 6]


def gamma(Tw, Tc, r, c, matched, pw=None, pc=None, parts=False):
    """root of the ratio of the levels, wide over close; matched: close pairs brought to the wide pairs' cells.
    pw, pc: point tables when Tw, Tc are resamples (the usable cells are those of the point); parts: the two levels"""
    a, b = pick(Tw, r, c), pick(Tc, r, c)
    if matched:
        u = (pick(Tc if pc is None else pc, r, c)[..., 6] >= M.MIN_CLOSE)[..., None]
        a, b = a*u, b*u
        na, nb = a[..., 6], b[..., 6]
        with np.errstate(divide='ignore', invalid='ignore'):
            f = np.where(nb > 0, (na/na.sum(-1, keepdims=True))/(nb/nb.sum(-1, keepdims=True)), 0.0)
        b = b*f[..., None]
    a, b = a.sum(-2), b.sum(-2)
    a, b = cval(a[..., 0:3])/cval(a[..., 3:6]), cval(b[..., 0:3])/cval(b[..., 3:6])
    return (a, b) if parts else np.sqrt(a/b)


class Look:
    """the pairs of a dr4_wx_uneq.Part with a class and a colour flag each"""
    def __init__(self, q, JQ, F, cls, red):
        self.q, self.JQ, self.F, self.cls, self.red = q, JQ, F, cls, red
        self.cell = {}
        for x, nm in enumerate(NAMES):
            c = np.empty(q.S[nm].n, int)
            for s in range(4):
                G = q.con['both'][s or 1].g[0 if s else 1]
                assert G.parts[x][0] is q.S[nm] and G.parts[x][1] == s
                c[q.S[nm].pos[s]] = G.cell[G.ends[x]:G.ends[x + 1]]
            self.cell[nm] = c
        assert q.con['both'][1].nc == NC
        self.group = {nm: self.cell[nm] + NC*x for x, nm in enumerate(NAMES)}            # cell and sample, for the dealings
        self.mcache = {}

    @staticmethod
    def ns(k):
        return NAMES if k == 'both' else (k,)

    def cat(self, k, s, d):
        return np.concatenate([d[nm][self.q.S[nm].pos[s]] for nm in self.ns(k)])

    def vals(self, k, s, form):
        """(n, 7): sky sums, reference sums (dr4_wx_jeans, trim 2), 1"""
        o = np.concatenate([self.JQ.o[nm, s][T0] for nm in self.ns(k)])
        r = np.concatenate([self.JQ.ref(nm, s, form[s])[T0] for nm in self.ns(k)])
        return np.concatenate([o, r, np.ones((len(o), 1))], 1)

    def key(self, k, s):
        return (self.cat(k, s, self.red).astype(int)*NC + self.cat(k, s, self.cell))*4 + self.cat(k, s, self.cls)

    def table(self, k, s, form, V=None):
        V, key = self.vals(k, s, form) if V is None else V, self.key(k, s)
        return np.stack([np.bincount(key, V[:, i], 2*NC*4) for i in range(7)], -1).reshape(2, NC, 4, 7)

    def W(self, k, s, C):
        return cp.concatenate([C[nm][:, cp.asarray(self.q.S[nm].pos[s])] for nm in self.ns(k)], 1).astype(cp.float64)

    def table_boot(self, k, s, form, C):
        V, key = self.vals(k, s, form), self.key(k, s)
        A = np.zeros((len(V), 2*NC*4, 7))
        A[np.arange(len(V)), key] = V
        return cp.asnumpy(self.W(k, s, C) @ cp.asarray(A.reshape(len(V), -1))).reshape(-1, 2, NC, 4, 7)

    # ---- medians
    def prob(self, nm, s, f):
        """weights of the reference draws at the form f, one row per pair"""
        d = self.F.D[nm, s]
        d.row(f[0])
        return d.weights(f[1])

    def mask(self, k, s, r, c):
        m = np.ones(sum(len(self.q.S[nm].pos[s]) for nm in self.ns(k)), bool)
        if r:
            m &= self.cat(k, s, self.red)
        if c is not None:
            m &= self.cat(k, s, self.cls) == c
        return m

    def ref_median(self, k, s, form, w, tag=None):
        """median of ln u of the reference draws with the pair weights w, fine histogram of dr4_wx_form"""
        key = None if tag is None else (k, s, tuple(form[s]), tag)
        if key is None or key not in self.mcache:
            h, e = 0.0, 0
            for nm in self.ns(k):
                d = self.F.D[nm, s]
                p = self.prob(nm, s, form[s])*cp.asarray(w[e:e + d.n])[:, None]
                e += d.n
                h = h + cp.bincount(d.vf.ravel(), p.ravel(), WXR.NB)
            v = float(FM.median_h(h, WXR.LO, WXR.DL))
            if key is None:
                return v
            self.mcache[key] = v
        return self.mcache[key]

    def coarse(self, k, s, form):
        """per pair coarse histograms of ln u of the reference (as in dr4_wx_form.Forms.boot)"""
        H = []
        for nm in self.ns(k):
            d = self.F.D[nm, s]
            kk = (cp.arange(d.n)[:, None]*FM.NV + d.vc).ravel()
            H.append(cp.bincount(kk, self.prob(nm, s, form[s]).ravel(), d.n*FM.NV).reshape(d.n, FM.NV))
        return cp.concatenate(H)

    def median(self, k, s, form, w, tag=None, WB=None, H=None):
        """ln median of the sky minus that of the reference, pair weights w; with WB (resamples x pairs) also the resamples"""
        v = np.concatenate([self.q.S[nm].ln[self.q.S[nm].pos[s]] for nm in self.ns(k)])
        o = np.argsort(v, kind='stable')
        ref = self.ref_median(k, s, form, w, tag)
        pt = float(M.wmed_rows(v[o], w[o][None])[0]) - ref
        if WB is None:
            return pt
        lo = WXR.LOC + X.K0*WXR.DLC
        h = FM.median_h(cp.concatenate([cp.asarray(w)[None], WB]) @ H, lo, WXR.DLC)
        return pt, cp.asnumpy(wmed_gpu(cp.asarray(v[o]), WB[:, cp.asarray(o)]) - (ref + h[1:] - h[0]))

    def pair_weights(self, k, b, r, c, tw, tc, boot=None):
        """pair weights (wide, close) of the contrast of a class; boot: multiplicities per sample -> resamples"""
        mw, mc = self.mask(k, b, r, c)*1.0, self.mask(k, 0, r, c)*1.0
        W = (mw[None], mc[None]) if boot is None else (self.W(k, b, boot)*cp.asarray(mw), self.W(k, 0, boot)*cp.asarray(mc))
        if k != 'both':
            return W
        xp = np if boot is None else cp
        u = xp.asarray((pick(tc, r, c)[:, 6] >= M.MIN_CLOSE)*1.0)
        cw, cc = xp.asarray(self.cat(k, b, self.cell)), xp.asarray(self.cat(k, 0, self.cell))
        n = [xp.stack([w[:, ce == i].sum(1) for i in range(NC)], 1)*u for w, ce in zip(W, (cw, cc))]
        fa, fb = (x/x.sum(1, keepdims=True) for x in n)
        f = xp.where(n[1] > 0, fa/xp.where(n[1] > 0, fb, 1.0), 0.0)
        return W[0]*u[cw], W[1]*f[:, cc]

    def number(self, k, b, form, r, c, tw, tc, tag=None, C=None, H=None):
        """the median number of a class, wide over close; with C also the resamples"""
        w = self.pair_weights(k, b, r, c, tw, tc)
        t = [None if tag is None else (tag, r, c, b, g) for g in (0, 1)]
        if C is None:
            return float(np.exp(self.median(k, b, form, w[0][0], t[0]) - self.median(k, 0, form, w[1][0], t[1])))
        W = self.pair_weights(k, b, r, c, tw, tc, C)
        a, z = self.median(k, b, form, w[0][0], None, W[0], H[k, b]), self.median(k, 0, form, w[1][0], None, W[1], H[k, 0])
        return float(np.exp(a[0] - z[0])), np.exp(a[1] - z[1])

    # ---- the tail
    def bands(self, k, s, form):
        """(pairs, bands of u, 3): the reference's share of draws and its sums along and across"""
        out = []
        for nm in self.ns(k):
            _, _, u, a, b = self.JQ.D[nm, s, 'main']
            p = self.prob(nm, s, form[s])
            out.append(cp.asnumpy(cp.stack([cp.stack([(p*m).sum(1), (p*m*a).sum(1), (p*m*b).sum(1)], 1) for m in ((u > x) & (u <= z) for x, z in zip(UB, UB[1:]))], 1)))
        return np.concatenate(out)


def wmed_gpu(v, W):
    """dr4_wx_match.wmed_rows on the GPU"""
    cs = cp.cumsum(W, 1)
    T = cs[:, -1:]
    i1, i2 = cp.sum(cs < T/2 - 1e-9*T, 1), cp.sum(cs <= T/2 + 1e-9*T, 1)
    n = len(v) - 1
    return 0.5*(v[cp.minimum(i1, n)] + v[cp.minimum(i2, n)])


# ------------------------------------------------------------------ dealings
class Deal:
    """random permutations of the pairs of one bin inside their groups (cell and sample); position j of a dealing takes the class of
    the pair layout[j]"""
    def __init__(self, group, nd, seed, sub=None):
        self.sub = np.arange(len(group)) if sub is None else np.nonzero(sub)[0]
        c = np.asarray(group)[self.sub]
        self.layout = np.argsort(c, kind='stable')
        g, rng = cp.asarray(c.astype(float)), cp.random.RandomState(int(np.random.SeedSequence(seed).generate_state(1)[0]))
        self.G = cp.concatenate([cp.argsort(g + 0.999*rng.random_sample((min(250, nd - a), len(c))), 1).astype(cp.int32) for a in range(0, nd, 250)])

    def sums(self, x, cls, ks):
        """(dealings, classes): sums of the per-pair values x over the pairs dealt to each class"""
        k = cp.asarray(np.stack([cls[self.sub][self.layout] == c for c in ks], 1).astype(float))
        return cp.asnumpy(cp.asarray(np.asarray(x, float)[self.sub])[self.G] @ k)

    def differences(self, V, cls):
        """level B minus A and level L minus A: the values and the dealings of them; nan for a class below 100 pairs"""
        c, V = cls[self.sub], V[self.sub]
        x = np.stack([LAM*V[:, 0] + MU*V[:, 1], V[:, 2], LAM*V[:, 3] + MU*V[:, 4], V[:, 5]], 1)
        one = np.stack([c == i for i in range(3)], 1)*1.0
        n = one.sum(0)
        k = cp.asarray(one[self.layout])
        gx = cp.asarray(x)
        with np.errstate(divide='ignore', invalid='ignore'):
            p = x.T @ one
            p = p[0]/p[1]/(p[2]/p[3])
            y = [cp.asnumpy(gx[:, i][self.G] @ k) for i in range(4)]
            d = y[0]/y[1]/(y[2]/y[3])
        p[n < NMIN] = np.nan
        return [(p[i] - p[0], d[:, i] - d[:, 0]) for i in (1, 2)]


def place(v, null):
    """(2.5th and 97.5th percentile of the dealings, share of the dealings below v)"""
    lo, hi = np.percentile(null, [2.5, 97.5])
    return lo, hi, float(np.mean(null < v))


# ------------------------------------------------------------------ readings
SIDE = {'B': 'above', 'L': 'below'}
L1_NO = '"no difference between the classes is resolved"'
L2_NO = '"blended companions of the cases simulated do not account for the level of the pairs on the ridge"'
L3_NO, CUT_NO = '"it does not differ from the Newtonian value without unseen companions"', '"no change by the cut is resolved"'
L4_YES, L4_NO = '"pairs with a star above the main sequence are over-represented above the Newtonian bound"', '"no over-representation is resolved"'


def read_L1(c, v, lo, hi):
    """(sentence, name of the sentence or None)"""
    w = 'higher' if v > hi else 'lower' if v < lo else None
    return (f'"the level is {w} in pairs with a star {SIDE[c]} the main sequence"', f'L1 {c} {w}') if w else (L1_NO, None)


def read_L3(v, m, s, b):
    z = (v - m)/s
    return (z, L3_NO, None) if abs(z) <= 2 else (z, '"an excess"', f'L3 excess {BINS[b]}') if z > 0 else (z, '"a deficit"', f'L3 deficit {BINS[b]}')


def read_cut(d, m, s, b):
    z = (d - m)/s
    if abs(z) <= 2:
        return z, CUT_NO, None
    w = 'upward' if z > 0 else 'downward'
    return z, f'"the cut changes it", {w}', f'L3 cut {w} {BINS[b]}'


def guard(out, mark, folder, after_stop):
    """reason why a real run is refused, or None"""
    if os.path.exists(out):
        return f'{os.path.basename(out)} exists; the read is made once'
    left = [f for f in sorted(os.listdir(folder)) if f.startswith(STOPPED)] + ([os.path.basename(mark)] if os.path.exists(mark) else [])
    if left and not after_stop:
        return f'an earlier real run did not complete ({", ".join(left)}); a further one needs --after-stop'
    return None


def ms(v, f='.4f'):
    """mean (scatter) over skies"""
    return f'{np.nanmean(v):{f}} ({np.nanstd(v, ddof=1):.4f})' if np.sum(np.isfinite(v)) > 1 else 'fewer than 100 pairs'


# ------------------------------------------------------------------ set-up
def setup(log, variants=False):
    """samples without velocities, reference, tables of the forms, heights"""
    Dc = M.load_samples(False, log)
    D = {'wb5': Dc['wb5'], 'p1': X.P1(False, log, names=('main',), cat=False).S['rv4']['main']}
    q = FM.make(D, 'all')
    sim = M.Simulator(D)
    sim.samp = FM.Sampler(sim.B, 1.6)
    JQ = JN.Jeans(q, WXR.bank(1_000_000, 101), variants=variants)
    return D, q, sim, JQ, FM.Forms(q), Height(D, log)


def fitted(F, C):
    F.sky(C)
    out = {}
    for k in OBJ:
        f = [F.fit(k, s)['free'] for s in range(4)]
        out[k] = [(x['i'], x['j']) for x in f]
    return out


# ------------------------------------------------------------------ P1
def photometry(H, L, log):
    D = H.D
    log('')
    log('P1. THE CLASSES, from photometry alone (no velocity)')
    r = H.ridge
    log(f'  ridge: {r.nbin} of 40 bins of BP-RP between {r.lo:.3f} and {r.hi:.3f}, M_G {r.m[0]:.2f} to {r.m[-1]:.2f}; steps back in M_G {int(np.sum(np.diff(r.m) < 0))}')
    c0, c1 = (np.concatenate([x[nm] for nm in NAMES]) for x in (H.cls0, H.cls))
    k0, k1 = (np.concatenate([x[nm].ravel() for nm in NAMES]) for x in (H.k0, H.k))
    log(f'  {r.dropped} bins at the blue end left out: white dwarfs, M_G {H.ridge0.m[0]:.2f} to {H.ridge0.m[max(r.dropped - 1, 0)]:.2f}; by the ridge as the plan words it, from BP-RP {H.ridge0.lo:.3f}, '
        f'{int(np.sum(k0 != k1))} stars and {int(np.sum(c0 != c1))} pairs are in another class; from A, B, L to the rest go {", ".join(str(int(np.sum((c0 == i) & (c1 == 3)))) for i in range(3))} pairs')
    for k in OBJ:
        n = L.ns(k)
        s, w = (np.concatenate([x[nm].ravel() for nm in n]) for x in (H.k, H.why))
        t = np.concatenate([np.repeat(H.type[nm], 2) for nm in n])
        log(f'  stars, {SHORT[k]}: {len(s)}; ' + ', '.join(f'{STAR[i]} {100*np.mean(s == i):.1f}%' for i in range(4)) + f' ({int(np.sum(s == 3))}: no colour {int(np.sum(w == 1))}, colour out of range '
            f'{int(np.sum(w == 2))}, more than 1.2 mag below {int(np.sum(w == 3))}, more than 1.2 mag above {int(np.sum(w == 4))}); stars in pairs the catalogue does not call MSMS: '
            f'{int(np.sum((s == 3) & (t != "MSMS")))} of the outside ones, {int(np.sum((s < 3) & (t != "MSMS")))} of the others')
    log('  pairs per class, count (share of the pairs of the bin): A, B, L, rest')
    for rr in (0, 1):
        for k in OBJ:
            y = []
            for s in range(4):
                c = L.cat(k, s, H.cls)[L.mask(k, s, rr, None)]
                y.append(', '.join(f'{int(np.sum(c == i))} ({100*np.mean(c == i):.1f}%)' for i in range(4)))
            log(f'    {REDS[rr]}, {SHORT[k]}: ' + ' | '.join(f'{b} {v}' for b, v in zip(BINS, y)))
    log('  pairs of class A in the nine cells of mass and distance (rows of mass, light to heavy; near to far), both samples; and the share of B in the cell')
    for s in range(4):
        c, ce = L.cat('both', s, H.cls), L.cat('both', s, L.cell)
        log(f'    {BINS[s]:>9s}: A ' + ' '.join(str(int(np.sum((ce == i) & (c == 0)))) for i in range(NC)) + '; share of B ' + ' '.join(f'{np.mean(c[ce == i] == 1):.3f}' for i in range(NC)))
    col, d, k = (np.concatenate([x[nm].ravel() for nm in NAMES]) for x in (H.col, H.d, H.k))
    g = k < 3
    e = np.percentile(col[g], np.linspace(0, 100, 9))
    b = np.clip(np.searchsorted(e, col, side='right') - 1, 0, 7)
    log('  width of delta (1.4826 median absolute deviation) and share of high and of low stars, by eighths of colour, both samples')
    for i in range(8):
        m = g & (b == i)
        log(f'    BP-RP {e[i]:.2f} to {e[i + 1]:.2f}: {1.4826*np.median(np.abs(d[m] - np.median(d[m]))):.3f} mag; high {100*np.mean(k[m] == 0):.1f}%, low {100*np.mean(k[m] == 2):.1f}%')
    log(f'  correlation of the two stars\' delta: {H.rho_all:.3f} ({H.npair} pairs without a star outside); within {CLIP} mag {H.rho:.3f}')
    log('  share of high stars, per cent, by fifths of a property of the pair (stars not outside)')
    for nm in NAMES:
        P = D[nm].Pm
        for t, v in (('distance, pc', P['dist_pc']), ('separation, arcsec', P['theta_arcsec']), ('larger ruwe', np.maximum(P['ruwe1_d'], P['ruwe2_d']))):
            v = np.asarray(v, float)
            e = np.percentile(v, [20, 40, 60, 80])
            b = np.searchsorted(e, v)
            for rr in (0, 1):
                y = []
                for i in range(5):
                    k = H.k[nm][(b == i) & (H.red[nm] | (rr == 0))]
                    y.append(f'{100*np.sum(k == 0)/max(np.sum(k < 3), 1):.1f}')
                log(f'    {SHORT[nm]}, {t}, {REDS[rr]}: ' + ' | '.join(y) + '; edges ' + ', '.join(f'{x:.4g}' for x in e))


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    res = []

    def ck(ok, txt):
        res.append(bool(ok))
        log(f'  [{"PASS" if ok else "FAIL"}] {txt}')
    log('(i) ridge and heights on a made-up main sequence')
    rng = np.random.default_rng(1)
    n = 40000
    col = rng.uniform(0.6, 3.0, n)
    true = 3.0 + 3.6*col
    hid = rng.random(n) < 0.08
    mg = true + rng.normal(0, 0.10, n) - 0.75*hid
    col[:200] = 1e20
    R = Ridge(col, mg)
    g = valid(col) & (col > R.c[0]) & (col < R.c[-1])
    e = np.max(np.abs(R(col[g]) - true[g]))
    ck(e < 0.05, f'ridge within {e:.3f} mag of the line put in (0.10 mag scatter, 8 per cent of the stars lifted by 0.75)')
    d = mg - R(np.where(valid(col), col, 1.0))
    e = np.mean(d[g & hid]) - np.mean(d[g & ~hid])
    ck(abs(e + 0.75) < 0.01, f'lift given back: {e:.3f} (put in -0.750)')
    k, w = star_class(col, d, R)
    wd = np.concatenate([rng.uniform(-0.2, 0.5, 1500), col]), np.concatenate([rng.normal(12, 0.2, 1500), mg])
    Rw, R0 = Ridge(*wd), Ridge(*wd, whole=True)
    ck(Rw.dropped > 5 and 0.5 <= Rw.lo < 0.65 and Rw.m[0] < 6 and R0.m[0] > 11 and np.max(np.abs(Rw(col[g]) - true[g])[(col[g] > Rw.c[0]) & (col[g] < Rw.c[-1])]) < 0.05,
       f'with white dwarfs at its blue end: {Rw.dropped} bins left out, the ridge starts at colour {Rw.lo:.2f} (the line put in starts at 0.60)')
    ck(np.mean(k[g & hid] == 0) > 0.99 and np.mean(k[g & ~hid] == 1) > 0.99 and np.all(k[:200] == 3) and np.all(w[:200] == 1), 'lifted stars high, the others on the ridge, no colour outside')
    ck(list(star_class(np.full(8, 1.5), np.array([-1.2, -1.21, -0.4, -0.41, 0.4, 0.41, 1.2, 1.21]), R)[0]) == [0, 3, 1, 0, 1, 2, 2, 3], 'limits of the star classes')
    a = np.array([(i, j) for i in range(4) for j in range(4)])
    want = [{(1, 1): 0, (0, 0): 1, (0, 1): 1, (1, 0): 1, (2, 2): 2, (2, 1): 2, (1, 2): 2}.get((i, j), 3) for i, j in a.tolist()]
    ck(list(pair_class(a[:, 0], a[:, 1])) == want, 'the sixteen combinations of two stars: A, B, L or rest')
    log('(ii) dealings')
    cell, cls = rng.integers(0, 9, 1400), rng.choice(4, 1400, p=[0.6, 0.2, 0.15, 0.05])
    sub, V = rng.random(1400) < 0.8, rng.uniform(0.5, 1.5, (1400, 7))
    for t, sb in (('all pairs', None), ('a subset', sub)):
        De = Deal(cell, 50, 3, sb)
        G, i = cp.asnumpy(De.G), De.sub
        same = all(np.array_equal(np.sort(x), np.arange(len(i))) and np.array_equal(cell[i][x], cell[i][De.layout]) for x in G)
        ck(same, f'{t}: every dealing uses each pair once and keeps the count of every class in every cell')
        x = V[:, 0]
        z = np.array([[x[i][G[j]][cls[i][De.layout] == c].sum() for c in (0, 1)] for j in range(50)])
        y = np.max(np.abs(De.sums(x, cls, (0, 1)) - z))

        def lv(v):
            v = v.sum(0)
            return cval(v[0:3])/cval(v[3:6])
        o = De.differences(V, cls)
        c = cls[i]
        y = max(y, abs(o[0][0] - lv(V[i][c == 1]) + lv(V[i][c == 0])), abs(o[1][0] - lv(V[i][c == 2]) + lv(V[i][c == 0])))
        u = c[De.layout]
        y = max(y, max(abs(o[0][1][j] - lv(V[i][G[j]][u == 1]) + lv(V[i][G[j]][u == 0])) for j in range(50)))
        ck(y < 1e-10, f'{t}: sums and differences of level over the dealt classes == direct sums, largest difference {y:.0e}')
    log('(iii) mass and light of a hidden companion against the table of the scout report (host mass, mass ratio: true over photometric mass, lift at the host)')
    want = {1.0: ((1.72, 0.75), (1.71, 0.28), (1.58, 0.06), (1.40, 0.01)), 0.8: ((1.77, 0.75), (1.72, 0.26), (1.58, 0.08), (1.39, 0.02)),
            0.6: ((1.78, 0.75), (1.69, 0.34), (1.56, 0.13), (1.39, 0.05)), 0.4: ((1.66, 0.75), (1.63, 0.44), (1.51, 0.26), (1.37, 0.08))}
    for m, L in want.items():
        qs = np.array([1.0, 0.8, 0.6, 0.4])
        a, _, t = pair_light(np.full(4, m), qs)
        h = host_mass(t, qs)
        f = h*(1 + qs)/np.interp(t, MG_T, MS_T)
        w = np.array(L)
        ck(np.max(np.abs(f - w[:, 0])) <= 0.02 and np.max(np.abs(a - t - w[:, 1])) <= 0.02 and np.max(np.abs(h - m)) < 1e-6,
           f'host {m}: factor {", ".join(f"{x:.3f}" for x in f)}; lift {", ".join(f"{x:.3f}" for x in a - t)}; the host\'s mass comes back within {np.max(np.abs(h - m)):.0e}')
    qq = draw_q(400000, 5.0, rng)
    r = np.mean(qq >= 0.9)/0.1/(np.mean(qq < 0.9)/0.8)
    ck(abs(r - 6) < 0.1 and abs(np.mean(draw_q(400000, 0.0, rng)) - 0.55) < 0.002, f'twin law: density above 0.9 over that below {r:.2f} (6); uniform law: mean 0.55')
    log('(iv) the samples')
    D, q, sim, JQ, F, H = setup(log, variants=True)
    L = Look(q, JQ, F, H.cls, H.red)
    hid = Hidden(H)
    rr = np.random.default_rng(4)
    x = np.linspace(H.ridge.m[0], H.ridge.m[-1], 500)
    e = np.max(np.abs(H.ridge(H.ridge.color_of_mg(x)) - x))
    m = np.linspace(0.25, 1.2, 40)
    lf = [lift_of(m, np.full(40, v), H.ridge) for v in (1.0, 0.8, 0.6, 0.4)]
    ck(e < 1e-9 and np.max(np.abs(lf[0] + 2.5*np.log10(2))) < 1e-9, f'the ridge is monotonic: magnitude to colour and back within {e:.0e}; an equal companion lifts by 0.753 at every mass; lift at the combined '
       'colour for q = 0.8, 0.6, 0.4, hosts of 0.25 to 1.2: ' + ', '.join(f'{v.min():.2f} to {v.max():.2f}' for v in lf[1:]))
    log('  widths of the low side of delta by tenths of colour: ' + ', '.join(f'{x:.3f}' for x in hid.width))
    for nm in NAMES:
        d = np.concatenate([hid.heights(nm, rr) for _ in range(20)])
        ww = np.tile(hid.w[nm], (20, 1))
        c = np.corrcoef((d/ww).T)[0, 1]
        ck(abs(np.std(d/ww) - 1) < 0.02 and abs(c - H.rho) < 0.02, f'{nm}: heights without companion: width over the one put in {np.std(d/ww):.4f}, correlation of the two stars {c:.3f} (put in {H.rho:.3f})')
        kap = hid.draw(nm, (0.0,)*4, 0.0, rr)[1]
        ck(np.array_equal(kap, np.ones(D[nm].n)), f'{nm}: no hosts, every factor 1')
        cl, kap, host, low, dd = hid.draw(nm, (0.3,)*4, 0.0, rr)
        ck(np.all(kap[~host.any(1)] == 1) and kap.min() > 0.98 and np.mean(kap < 1) < 0.001 and kap.max() < np.sqrt(1.85), f'{nm}: f = 0.30: hosts {host.mean():.3f}, factor on the speed of pairs with a host '
           f'{np.mean(kap[host.any(1)]):.3f}, largest {kap.max():.3f}; {int(np.sum(kap < 1))} pairs below 1 (least {kap.min():.3f}: faint hosts, the light of a companion below 0.102 being that '
           f'of 0.102); hosts at the lowest mass {100*low:.2f} per cent')
        kap = link_factor(H, nm, -0.15)**2
        a, b = (np.mean(kap[H.cls[nm] == c]) for c in (1, 2))
        ck(a > 1 > b and np.all(kap[(H.k[nm] == 3).all(1)] == 1), f'{nm}: skies (c), k = -0.15: true over photometric mass, mean of class B {a:.4f}, of class L {b:.4f}, of class A '
           f'{np.mean(kap[H.cls[nm] == 0]):.4f}')
    log('(v) C of the reference by class')
    f2 = JN.REFTWO
    for s in range(4):
        x = {v: np.concatenate([JQ.ref(nm, s, f2[s], v)[T0] for nm in NAMES]) for v in ('bare', 'main')}
        c = L.cat('both', s, H.cls)
        al = {v: cval(a.sum(0)) for v, a in x.items()}
        y = {v: [cval(a[c == i].sum(0)) for i in range(3)] for v, a in x.items()}
        se = [np.sqrt(np.sum((LAM*a[:, 0] + MU*a[:, 1] - cval(a.sum(0))*a[:, 2])**2))/a[:, 2].sum() for a in (x['bare'][c == i] for i in range(3))]
        dv = [abs(a - al['bare']) for a in y['bare']]
        use = [i for i in range(3) if np.sum(c == i) >= NMIN]
        ck(all(dv[i] <= max(0.005, 3*se[i]) for i in use), f'{BINS[s]}: orbits and noise alone, all {al["bare"]:.4f}; A, B, L ' + ', '.join(f'{a:.4f} (s.e. {e:.4f})' for a, e in zip(y['bare'], se))
           + ('; all within 0.005' if all(dv[i] <= 0.005 for i in use) else '; beyond 0.005 but within three errors of the 200 draws per pair') + f'; with the two geometric terms, all {al["main"]:.4f}; '
           + ', '.join(f'{a:.4f}' for a in y['main']))
    for k in list(JQ.D):
        if k[2] != 'main':
            del JQ.D[k]
    log('(vi) a factor per pair')
    sim.samp.cur = ('m', FM.code(1.0, 0.10))
    for nm in NAMES:
        Q = sim.Q[nm]
        i = sim.samp.sample(Q['sb'], None, 60, rr)
        Z = dict(Q, vtan=np.zeros_like(Q['vtan']), th=np.zeros_like(Q['th']))
        kap = hid.draw(nm, (0.3,)*4, 5.0, rr)[1]
        nv = JN.noise_var(Q)
        c = []
        for LD, kk in ((np.zeros_like(Q['LD']), 1.0), (np.zeros_like(Q['LD']), kap), (Q['LD'], kap)):
            u, _ = WXR.observe(dict(Z, LD=LD), sim.B, i, np.random.default_rng(6), kk)
            nn = nv if LD.any() else 0*nv
            c.append((LAM*(u[..., 0]**2 - nn[:, None, 0]) + MU*(u[..., 1]**2 - nn[:, None, 1])).mean(1))
        ck(np.max(np.abs(c[1] - kap**2*c[0])) < 1e-9, f'{nm}: without noise C of every pair is multiplied by the square of its own factor')
        d = c[2] - c[1]
        ck(abs(d.mean()) < 3*d.std()/np.sqrt(len(d)), f'{nm}: C {c[2].mean():.4f} with noise added and subtracted, {np.mean(kap**2*c[0]):.4f} expected (error of the difference {d.std()/np.sqrt(len(d)):.4f})')
    sim.samp.cur = None
    sh = {'wb5': [0.04, 0.07, 0.08, 0.06], 'p1': [0.01, 0.10, 0.03, 0.0]}
    keep = []
    for fn in (lambda: JN.put_sky(sim, q, 9900, 3, TWO, share=sh), lambda: put(sim, q, 9900, 3, TWO, {nm: np.ones(D[nm].n) for nm in NAMES}, sh)):
        fn()
        keep.append({nm: (q.S[nm].ln.copy(), q.S[nm].gam.copy()) for nm in NAMES})
    ck(all(np.array_equal(keep[0][nm][i], keep[1][nm][i]) for nm in NAMES for i in (0, 1)), 'with factors of 1 the simulated sky == dr4_wx_jeans.put_sky bit for bit, companions\' motion included')
    log('(vii) sums by cell and class against dr4_wx_jeans and dr4_wx_form')
    bs = M.Counts(200)
    C = FM.gpu_counts(bs, q)
    JQ.sky()
    form = fitted(F, C)
    one = {nm: cp.ones((1, D[nm].n), cp.uint8) for nm in NAMES}
    T = {(k, s): L.table(k, s, form[k]) for k in OBJ for s in range(4)}
    TB = {(k, s): L.table_boot(k, s, form[k], C) for k in OBJ for s in range(4)}
    HH = {(k, s): L.coarse(k, s, form[k]) for k in OBJ for s in range(4)}
    e = [0.0]*6
    for k in OBJ:
        for s in range(4):
            (o, r), (ob, _) = JQ.equal(k, s, form[k]), JQ.equal(k, s, form[k], C)
            e[0] = max(e[0], abs(level(T[k, s], 0, None)[0] - JN.cval(o)[T0, 0]), abs(level(T[k, s], 0, None)[1] - JN.cval(r)[T0, 0]), np.max(np.abs(level(TB[k, s], 0, None)[0] - JN.cval(ob)[T0])))
        for b in WIDE:
            q.con[k][b].set_boot(bs)
            e[1] = max(e[1], abs(gamma(T[k, b], T[k, 0], 0, None, k == 'both') - JN.gamma(JQ.groups(k, b, form[k]))[T0, 0]))
            e[2] = max(e[2], np.max(np.abs(gamma(TB[k, b], TB[k, 0], 0, None, k == 'both', T[k, b], T[k, 0]) - JN.gamma(JQ.groups(k, b, form[k], True))[T0])))
            v, w = L.number(k, b, form[k], 0, None, T[k, b], T[k, 0], C=C, H=HH)
            e[3] = max(e[3], abs(v - F.number(k, b, form[k])), abs(L.number(k, b, form[k], 0, None, T[k, b], T[k, 0], tag='x') - v))
            v, w = L.number(k, b, form[k], 1, 0, T[k, b], T[k, 0], C=one, H=HH)
            e[4] = max(e[4], abs(w[0] - v))
    ck(e[0] < 1e-10, f'all classes together: C of sky and reference and its resamples == dr4_wx_jeans.Jeans.equal, largest difference {e[0]:.0e}')
    ck(e[1] < 1e-10 and e[2] < 1e-6, f'Gamma == dr4_wx_jeans.gamma: points {e[1]:.0e}, resamples {e[2]:.0e} (its weights are in single precision)')
    ck(e[3] < 1e-10, f'the median number == dr4_wx_form.Forms.number, largest difference {e[3]:.0e}')
    ck(e[4] < 1e-9, f'median number of class A, redder pairs: a resample of unit multiplicities returns the point, {e[4]:.0e}')
    w = 0.0
    for r, c in ((0, 0), (1, 1)):                         # a class against a direct sum
        z = []
        for s in (2, 0):
            m = [H.cls[nm][q.S[nm].pos[s]] == c for nm in NAMES]
            if r:
                m = [a & H.red[nm][q.S[nm].pos[s]] for a, nm in zip(m, NAMES)]
            ce = np.concatenate([L.cell[nm][q.S[nm].pos[s]][a] for a, nm in zip(m, NAMES)])
            z.append((ce, np.concatenate([JQ.o[nm, s][T0][a] for a, nm in zip(m, NAMES)]), np.concatenate([JQ.ref(nm, s, form['both'][s])[T0][a] for a, nm in zip(m, NAMES)])))
        nw, nc = np.bincount(z[0][0], minlength=9), np.bincount(z[1][0], minlength=9)
        u = nc >= 30
        fac = np.where(u, nw/np.maximum(nc, 1), 0.0)
        a = [cval((x*u[z[0][0]][:, None]).sum(0)) for x in z[0][1:]]
        b = [cval((x*fac[z[1][0]][:, None]).sum(0)) for x in z[1][1:]]
        w = max(w, abs(np.sqrt(a[0]/a[1]/(b[0]/b[1])) - gamma(T['both', 2], T['both', 0], r, c, True)))
    ck(w < 1e-10, f'Gamma of class A, and of class B among the redder pairs, at 6-20 kAU == a direct weighted sum, largest difference {w:.0e}')
    x = [np.concatenate([D[nm].cov[v][q.S[nm].pos[1]] for nm in NAMES]) for v in ('mtot', 'dist')]
    p0 = [np.concatenate([D[nm].cov[v][D[nm].pos[0]] for nm in NAMES]) for v in ('mtot', 'dist')]
    ce = np.searchsorted(np.percentile(p0[0], [100/3, 200/3]), x[0])*3 + np.searchsorted(np.percentile(p0[1], [100/3, 200/3]), x[1])
    ck(np.array_equal(ce, L.cat('both', 1, L.cell)), 'the nine cells are terciles of mass and distance of the close pairs of the two full samples')
    B, V = L.bands('both', 2, form['both']), L.vals('both', 2, form['both'])
    e = max(np.max(np.abs(B[:, :4, i].sum(1) - V[:, j])) for i, j in ((0, 5), (1, 3), (2, 4)))
    ck(e < 1e-10, f'the bands of u up to 2 of the reference add up to its sums, largest difference {e:.0e}')
    y = np.random.default_rng(8).random(200000)
    v = [slope(((2**(1 - p) + y*(6**(1 - p) - 2**(1 - p)))**(1/(1 - p))), 2.0, 6.0) for p in (1.6, 0.4)]
    ck(all(abs(a - p) < 4*b for (a, b), p in zip(v, (1.6, 0.4))), 'slope of counts put in 1.6 and 0.4: ' + ', '.join(f'{a:.3f} (s.e. {b:.3f})' for a, b in v))
    log('(viii) readings, guard')
    ck([read_L1('B', v, -0.1, 0.1)[1] for v in (0.11, 0.1, -0.1, -0.11)] == ['L1 B higher', None, None, 'L1 B lower'] and 'below' in read_L1('L', 1, 0, 0.5)[0], 'L1, three sentences for each class')
    ck([read_L3(v, 1.0, 0.01, 1)[2] for v in (1.019, 1.021, 0.979)] == [None, 'L3 excess 2-6 kAU', 'L3 deficit 2-6 kAU'], 'L3, Gamma of class A')
    ck([read_cut(v, 0.0, 0.01, 2)[2] for v in (0.0, 0.021, -0.021)] == [None, 'L3 cut upward 6-20 kAU', 'L3 cut downward 6-20 kAU'], 'L3, the change by the cut')
    ck(say({'x': (0.03, True), 'y': (0.08, False)}, 'x', 'T') == 'T' and say({'y': (0.08, False)}, 'y', 'T') == 'not read: called in 0.080 of Newtonian skies' and say({}, None, 'T') == 'T',
       'a sentence that failed on the skies of (a) is replaced')
    with tempfile.TemporaryDirectory() as td:
        o, mk = os.path.join(td, 'sky.txt'), os.path.join(td, 'mark.txt')
        g = [guard(o, mk, td, False)]
        open(mk, 'w').close()
        g += [guard(o, mk, td, False), guard(o, mk, td, True)]
        os.remove(mk)
        open(os.path.join(td, STOPPED + '_x.txt'), 'w').close()
        g += [guard(o, mk, td, False), guard(o, mk, td, True)]
        open(o, 'w').close()
        g += [guard(o, mk, td, True)]
    ck([x is None for x in g] == [True, False, True, False, True, False], 'marker and stopped record block, --after-stop frees, a finished record blocks always')
    log(f'SELFTEST: {sum(res)} of {len(res)} PASS')


def slope(s, lo, hi):
    """(p, standard error): maximum likelihood of dN/ds ~ s^-p on lo..hi"""
    from scipy.optimize import brentq
    a, m = np.log(hi/lo), np.mean(np.log(s/lo))

    def mean(b):                                          # mean of x = ln(s/lo) with density ~ exp(b x) on 0..a
        return a/2 + b*a*a/12 if abs(b*a) < 1e-4 else a/(1 - np.exp(-b*a)) - 1/b
    b = brentq(lambda b: mean(b) - m, -40/a, 40/a)
    h = 1e-3
    return 1 - b, 1/np.sqrt(len(s)*(mean(b + h) - mean(b - h))/(2*h))


# ------------------------------------------------------------------ gates
def rec(log, *a):
    """a line of numbers for the sky mode"""
    log('REC ' + json.dumps(a, separators=(',', ':')))


SENT = ['L1 B higher', 'L1 B lower', 'L1 L higher', 'L1 L lower'] + [f'L3 {w} {BINS[b]}' for b in WIDE for w in ('excess', 'deficit', 'cut upward', 'cut downward')] + ['L4 over-represented']


def gates(args, log):
    t0 = time.time()
    D, q, sim, JQ, F, H = setup(log)
    share = X.shares_from_records(log)
    hid = Hidden(H)
    C = FM.gpu_counts(M.Counts(args.nboot), q)
    ns = args.nsky
    L = Look(q, JQ, F, H.cls, H.red)
    log(f'setup {time.time() - t0:.1f} s; {ns} skies per case; {args.ndeal} dealings, the same for every sky; form of the reference fitted on every sky; bins {" | ".join(BINS)}')
    photometry(H, L, log)
    DE = {(k, s, r): Deal(L.cat(k, s, L.group), args.ndeal, [77, OBJ.index(k), s, r], L.cat(k, s, H.red) if r else None) for k in OBJ for s in range(4) for r in (0, 1)}
    R = {}

    def add(*key, v):
        R.setdefault(key, []).append(v)

    def run(tag, kap=1.0, case=None, link=None):
        """kap: factor on the wide bins (skies of (a)); case: one of CASES; link: k of the skies of (c)"""
        t = time.time()
        for i in range(ns):
            Z = L
            if case is not None:
                _, f, tw, mot = case
                x = {nm: hid.draw(nm, f, tw, np.random.default_rng([9950, i, j])) for j, nm in enumerate(NAMES)}
                put(sim, q, 9900, i, TWO, {nm: x[nm][1] for nm in NAMES}, share if mot else None)
                Z = Look(q, JQ, F, {nm: x[nm][0] for nm in NAMES}, H.red)
                add(tag, 'floor', v=np.mean([x[nm][3] for nm in NAMES]))
                add(tag, 'corr', v=[np.corrcoef(x[nm][4][((H.k[nm] < 3) & (np.abs(x[nm][4]) < CLIP)).all(1)].T)[0, 1] for nm in NAMES])
            elif link is not None:
                put(sim, q, 9900, i, TWO, {nm: link_factor(H, nm, link) for nm in NAMES})
            else:
                JN.put_sky(sim, q, 9900, i, TWO, kap=kap)
            JQ.sky()
            form = fitted(F, C)
            V = {(k, s): Z.vals(k, s, form[k]) for k in OBJ for s in range(4)}
            T = {(k, s): Z.table(k, s, form[k], V[k, s]) for k in OBJ for s in range(4)}
            U = {nm: np.exp(q.S[nm].ln) for nm in NAMES}
            for k in OBJ:
                for r in (0, 1):
                    lv = [[level(T[k, s], r, c) for c in (None, 0, 1, 2)] for s in range(4)]
                    add(tag, k, r, 'lev', v=[[y[0]/y[1] if y[2] >= NMIN else np.nan for y in x] for x in lv])
                    add(tag, k, r, 'share', v=[x[2][2]/x[0][2] for x in lv])
                    add(tag, k, r, 'gam', v=[[gamma(T[k, b], T[k, 0], r, c, k == 'both') if min(lv[b][z][2], lv[0][z][2]) >= NMIN else np.nan for z, c in enumerate((None, 0, 1))] for b in WIDE])
                    if tag == 'a' or k == 'both':
                        y = []
                        for s in range(4):
                            y.append([(v, *np.percentile(n, [2.5, 97.5])) if np.isfinite(v) else (np.nan,)*3 for v, n in DE[k, s, r].differences(V[k, s], Z.cat(k, s, Z.cls))])
                        add(tag, k, r, 'deal', v=y)
                    if tag == 'a':
                        add(tag, k, r, 'med', v=[[Z.number(k, b, form[k], r, c, T[k, b], T[k, 0], tag='a') if min(lv[b][z][2], lv[0][z][2]) >= NMIN else np.nan for z, c in enumerate((None, 0))] for b in WIDE])
                    cnt, fb, fn, nul = [], 0, 0, 0
                    for s in range(4):
                        u, c, m = Z.cat(k, s, U), Z.cat(k, s, Z.cls), Z.mask(k, s, r, None)
                        cnt.append([[np.sum(m & (u > UB[j]) & (u <= UB[j + 1])), np.sum(m & (u > UB[j]) & (u <= UB[j + 1]) & (c == 1))] for j, _ in SLICE])
                        if s < 3 and k == 'both':
                            w = ((u > FAST) & (u <= 2))*1.0
                            fn, fb = fn + np.sum(w[m]), fb + np.sum(w[m & (c == 1)])
                            nul = nul + DE[k, s, r].sums(w, c, (1,))[:, 0]
                    add(tag, k, r, 'cnt', v=cnt)
                    if k == 'both':
                        add(tag, k, r, 'L4', v=(fn, fb, bool(fn > 0 and fb > np.percentile(nul, 97.5))))
        log(f'  (skies "{tag}": {time.time() - t:.0f} s)')
    log('')
    run('a')
    run('a x1.05', kap=1.05)
    for c in CASES:
        run(c[0], case=c)
    for c in LINKS:
        run(c[0], link=c[1])
    R = {k: np.array(v, float) for k, v in R.items()}

    def se(v):
        return np.nanstd(v, 0, ddof=1)/np.sqrt(len(v))
    ok = {}

    def mark(g, k, s, good):
        ok[g, k, s] = bool(good)
        return 'PASS' if good else 'FAILED'
    log('')
    log(f'(a) NEWTONIAN SKIES, two-part truth of step Q, every pair in its class of the sky; {ns} skies; the marks are on all colours, the redder pairs beside them')
    log('  marks: mean of level B - A and of level L - A within 0.02 of 0; mean Gamma of class A within 0.01 of 1, and of 1.05 on the skies with the speeds of the wide pairs x 1.05')
    for k in OBJ:
        for s in range(4):
            for r in (0, 1):
                c, d = R['a', k, r, 'lev'][:, s], R['a', k, r, 'deal'][:, s]
                y = []
                for j, cl in enumerate('BL'):
                    v = c[:, 2 + j] - c[:, 1]
                    if np.isnan(v).any():
                        y.append(f'{cl}: fewer than 100 pairs')
                        continue
                    hi, lo = np.mean(d[:, j, 0] > d[:, j, 2]), np.mean(d[:, j, 0] < d[:, j, 1])
                    p = ' ' + mark('level ' + cl, k, s, abs(v.mean()) <= 0.02) if r == 0 else ''
                    y.append(f'level {cl} - A {v.mean():+.4f} (s.e. {se(v):.4f}, scatter {v.std(ddof=1):.4f}){p}; dealings call higher {hi:.3f}, lower {lo:.3f}')
                log(f'  (a) {SHORT[k]:>5s} {BINS[s]:>9s}, {REDS[r]}: ' + ' | '.join(y))
    for k in OBJ:
        for b in WIDE:
            for r in (0, 1):
                y = []
                for t, w in (('a', 1.0), ('a x1.05', 1.05)):
                    v = R[t, k, r, 'gam'][:, b - 1]
                    z = '' if np.isnan(v[:, 1]).any() or r else ' ' + mark(f'Gamma {w}', k, b, abs(v[:, 1].mean() - w) <= 0.01)
                    y.append(f'{"" if w == 1 else "x 1.05: "}Gamma(A) {ms(v[:, 1])}{z}, Gamma(all) {ms(v[:, 0])}, Gamma(B) {ms(v[:, 2])}')
                v, m = R['a', k, r, 'gam'][:, b - 1], R['a', k, r, 'med'][:, b - 1]
                y.append(f'Gamma(A) - Gamma(all) {ms(v[:, 1] - v[:, 0], "+.4f")}; median number A {ms(m[:, 1])}, all {ms(m[:, 0])}')
                log(f'  (a) {SHORT[k]:>5s} {BINS[b]:>9s}, {REDS[r]}, mean (scatter per sky): ' + '; '.join(y))
    log('')
    log('(d) EVERY CASE of (a), (b), (c): level = C sky / C reference, pairs with u up to 2; mean (scatter per sky)')
    log(f'  the motion of b5 is that of step K at the matched share, on pairs drawn at random; correlation put into the heights {H.rho:.3f}; widths by tenths of colour '
        + ', '.join(f'{x:.3f}' for x in hid.width))
    ALLT = ('a', 'a x1.05') + TAGS
    for tag in ALLT:
        log(f'  CASE {tag}' + (f': correlation of the simulated heights, companions included, within {CLIP} mag: ' + ', '.join(f'{SHORT[nm]} {v:.3f}' for nm, v in zip(NAMES, R[tag, 'corr'].mean(0)))
            + f'; hosts at the lowest mass of the table {100*R[tag, "floor"].mean():.2f} per cent' if (tag, 'corr') in R else ''))
        for r in (0, 1):
            for k in OBJ if r == 0 else ('both',):
                for s in range(4):
                    c, sh, n = R[tag, k, r, 'lev'][:, s], R[tag, k, r, 'share'][:, s], R[tag, k, r, 'cnt'][:, s]
                    log(f'    {tag.split(":")[0]}, {REDS[r]}, {SHORT[k]}, {BINS[s]}: level all {ms(c[:, 0])}, A {ms(c[:, 1])}, B {ms(c[:, 2])}, L {ms(c[:, 3])}; share of B {sh.mean():.4f}; pairs (share of B) '
                        + ', '.join(f'{t} {n[:, j, 0].mean():.2f} ({n[:, j, 1].sum()/max(n[:, j, 0].sum(), 1):.3f})' for j, (_, t) in enumerate(SLICE))
                        + (f'; Gamma all {ms(R[tag, k, r, "gam"][:, s - 1, 0])}, A {ms(R[tag, k, r, "gam"][:, s - 1, 1])}' if s else ''))
    log('')
    log('(d) HOW OFTEN EACH SENTENCE IS MADE, both samples as one; share of skies; columns: ' + ' | '.join(t.split(':')[0] for t in ALLT))
    calls = {}
    for r in (0, 1):
        g0 = R['a', 'both', r, 'gam']
        m, sd = g0.mean(0), g0.std(0, ddof=1)
        df = g0[:, :, 1] - g0[:, :, 0]
        md, sdd = df.mean(0), df.std(0, ddof=1)
        for tag in ALLT:
            d, g, x = R[tag, 'both', r, 'deal'], R[tag, 'both', r, 'gam'], R[tag, 'both', r, 'L4']
            c = {}
            for j, cl in enumerate('BL'):
                c[f'L1 {cl} higher'], c[f'L1 {cl} lower'] = np.mean(d[:, 0, j, 0] > d[:, 0, j, 2]), np.mean(d[:, 0, j, 0] < d[:, 0, j, 1])
                for s in WIDE:
                    c[f'wide {cl} higher {BINS[s]}'], c[f'wide {cl} lower {BINS[s]}'] = np.mean(d[:, s, j, 0] > d[:, s, j, 2]), np.mean(d[:, s, j, 0] < d[:, s, j, 1])
            z, y = (g[:, :, 1] - m[:, 1])/sd[:, 1], (g[:, :, 1] - g[:, :, 0] - md)/sdd
            for b in WIDE:
                c[f'L3 excess {BINS[b]}'], c[f'L3 deficit {BINS[b]}'] = np.mean(z[:, b - 1] > 2), np.mean(z[:, b - 1] < -2)
                c[f'L3 cut upward {BINS[b]}'], c[f'L3 cut downward {BINS[b]}'] = np.mean(y[:, b - 1] > 2), np.mean(y[:, b - 1] < -2)
            c['L4 over-represented'] = x[:, 2].mean()
            calls[tag, r] = c
        for n in SENT + [x for x in calls['a', r] if x.startswith('wide')]:
            log(f'  {REDS[r]}, {n.replace("wide", "the rule of L1 (no reading),")}: ' + ' | '.join(f'{calls[t, r][n]:.3f}' for t in ALLT))
        log(f'  {REDS[r]}, pairs with u in 1.414-2 in the three closer bins, mean per sky (share of B): ' + ' | '.join(
            f'{R[t, "both", r, "L4"][:, 0].mean():.1f} ({R[t, "both", r, "L4"][:, 1].sum()/max(R[t, "both", r, "L4"][:, 0].sum(), 1):.3f})' for t in ALLT))
    log('')
    rd = lambda v: [round(float(x), 5) for x in v]                                       # noqa: E731
    for r in (0, 1):
        for k in OBJ:
            for z, c in enumerate(('all', 'A', 'B')):
                v = R['a', k, r, 'gam'][:, :, z]
                if np.isfinite(v).all():
                    rec(log, 'gam', k, r, c, rd(v.mean(0)), rd(v.std(0, ddof=1)))
            v = R['a', k, r, 'gam'][:, :, 1] - R['a', k, r, 'gam'][:, :, 0]
            if np.isfinite(v).all():
                rec(log, 'cut', k, r, 'A', rd(v.mean(0)), rd(v.std(0, ddof=1)))
            for z, c in enumerate(('all', 'A')):
                v = R['a', k, r, 'med'][:, :, z]
                if np.isfinite(v).all():
                    rec(log, 'med', k, r, c, rd(v.mean(0)), rd(v.std(0, ddof=1)))
        for i, tag in enumerate(('a',) + TAGS):
            for z, c in enumerate(('all', 'A', 'B', 'L')):
                v = R[tag, 'both', r, 'lev'][:, 0, z]
                rec(log, 'close', i, r, c, rd([v.mean()]), rd([v.std(ddof=1)]))
    for n in SENT:
        rec(log, 'call', n, 0, '', rd([calls['a', 0][n]]), rd([calls[c[0], 0][n] for c in CASES[:2]]))
    log('')
    qg = JN.Record().ok
    q_ok = {s: s == 0 or (qg['a', s] and qg['b', s]) for s in range(4)}
    names = ('level B', 'level L', 'Gamma 1.0', 'Gamma 1.05')
    for s in range(4):
        fail = [f'{g} ({SHORT[k]})' for g in names for k in OBJ if ok.get((g, k, s)) is False]
        w = ', '.join(f'{g} {"PASS" if all(ok.get((g, k, s), True) for k in OBJ) else "FAILED"}' for g in names[:4 if s else 2])
        log(f'P GATE {BINS[s]}: {"FAILED" if fail else "PASS"} | {w}' + (f' | fails: {", ".join(fail)}' if fail else ''))
        log(f'GATES SUMMARY {BINS[s]}: {"FAILED" if fail else "PASS"} ({w})' + ('' if q_ok[s] else ', NOT READ (its gates of step Q failed)'))
    for n in SENT:
        a, b1, b2 = (calls[t, 0][n] for t in ('a', CASES[0][0], CASES[1][0]))
        z = next((s for s in WIDE if n.endswith(' ' + BINS[s])), 0)
        log(f'GATES SUMMARY sentence "{n}": made on {a:.3f} of the skies of (a), {b1:.3f} of b1, {b2:.3f} of b2 => {"READ ON THE SKY" if a <= 0.05 and q_ok[z] else "NOT READ ON THE SKY"}'
            + ('' if q_ok[z] else ' (the bin failed the gates of step Q)'))
    log(f'gates done in {time.time() - t0:.0f} s')


class Record:
    """the gates record of this version of the program"""
    def __init__(self):
        if not os.path.exists(OUT['gates']):
            raise Stop('gates record data/dr4_wx_height_gates.txt absent; run mode gates first')
        L = open(OUT['gates'], encoding='ascii').read().splitlines()
        sha = [x.split()[-1] for x in L if x.startswith('program calcs/dr4_wx_height.py SHA-256')]
        self.summ = [x for x in L if x.startswith('GATES SUMMARY')]
        if sha[:1] != [WXR.sha256(os.path.abspath(__file__))] or not self.summ or not any(x.startswith('gates done') for x in L):
            raise Stop('the gates record is incomplete or was made by another version of the program; run mode gates again')
        g = {x[7:].split(':')[0]: x.split(': ')[1].startswith('PASS') for x in L if x.startswith('P GATE ')}
        self.ok = [g[b] for b in BINS]
        self.r = {tuple(a[:4]): (np.array(a[4]), np.array(a[5])) for a in (json.loads(x[4:]) for x in L if x.startswith('REC '))}
        self.call = {n: (float(self.r['call', n, 0, ''][0][0]), bool(self.r['call', n, 0, ''][0][0] <= 0.05)) for n in SENT}


def say(call, name, text):
    """the sentence, or its replacement when it is made too often on Newtonian skies"""
    return text if name is None or call[name][1] else f'not read: called in {call[name][0]:.3f} of Newtonian skies'


# ------------------------------------------------------------------ sky
def recorded(path):
    """C of the sky per bin and Gamma at trim 2.0 with their ranges, as printed by dr4_wx_jeans.py"""
    out, k, n = {}, None, iter(OBJ)
    names = [FM.LAB['wb5'], FM.LAB['p1'], 'both as one, matched in mass and distance']
    for x in open(path, encoding='ascii').read().splitlines():
        for b in BINS[:3]:
            if x.strip().startswith(b + ': ') and 'above the trim; C sky' in x:
                k = next(n) if b == BINS[0] else k
                out['C', k, BINS.index(b)] = x.split('C sky ')[1].split(', reference')[0]
        for o, t in zip(OBJ, names):
            if x.strip().startswith(t + ', trim 2.0: '):
                out['G', o] = x.split('trim 2.0: ')[1].split('; Newtonian')[0]
    if len(out) != 12:
        raise Stop(f'{os.path.basename(path)}: {len(out)} of 12 numbers found')
    return out


def release_change(D, simulated):
    """size of the difference between the EDR3 and the DR4 relative proper motion in units of its formal error; nan where that error is not defined"""
    out = {}
    for nm in NAMES:
        E = FM.Errors(nm, not simulated)
        r = np.searchsorted(E.P['pair'], D[nm].Pm['pair'])
        assert np.array_equal(np.asarray(E.P['pair'])[r], np.asarray(D[nm].Pm['pair']))
        z = np.random.default_rng([11, NAMES.index(nm)]).normal(size=(D[nm].n, 2)) if simulated else E.measured()[r]
        out[nm] = np.where(E.good[r], np.hypot(z[:, 0], z[:, 1]), np.nan)
    return out


def rv_change(D, simulated, log):
    """|difference| of the DR4 radial velocities of the two stars, km/s, and in units of its error; nan unless both stars have value and error.
    The values are replaced by random numbers as soon as they are joined, unless the run is the real one"""
    out = {}
    for nm in NAMES:
        P = D[nm].Pm
        files = [os.path.join(d, 'pullB.vot') for d in (CO.DIR_B1, CO.DIR_B2)] if nm == 'wb5' else [os.path.join('data', 'dr4_t3_pull', 'pullC.vot')]
        T = [CO.read_vot(os.path.join(ROOT, f)) for f in files]

        def get(c, t=np.float64):
            return np.concatenate([np.asarray(x[c], t) for x in T])
        sid = [np.asarray(P[f'source_id{i}_d'], np.int64) for i in (1, 2)]
        if nm == 'wb5':
            key = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(get('star', np.int64), get('source_id', np.int64)))}
            j = [np.array([key[2*int(p) + i, int(s)] for p, s in zip(P['pair'], sid[i])]) for i in (0, 1)]
        else:
            key = {int(a): i for i, a in enumerate(get('source_id', np.int64))}
            j = [np.array([key[int(s)] for s in x]) for x in sid]
        v, e = (np.stack([get(c)[x] for x in j], 1) for c in ('radial_velocity', 'radial_velocity_error'))
        has = (np.isfinite(v) & np.isfinite(e)).all(1)
        if simulated:
            v, e = np.random.default_rng([12, NAMES.index(nm)]).normal(0, 0.5, v.shape), np.full(e.shape, 0.5)
        d = np.abs(v[:, 1] - v[:, 0])
        out[nm] = np.where(has, d, np.nan), np.where(has, d/np.hypot(e[:, 0], e[:, 1]), np.nan)
        log(f'  DR4 radial velocity for both stars, {SHORT[nm]}: {int(has.sum())} of {len(has)} pairs')
    return out


def gal_lat(ra, dec):
    """|b| in degrees; north galactic pole (J2000) at 192.85948, +27.12825"""
    a, d, p = np.radians(np.asarray(ra, float) - 192.85948), np.radians(np.asarray(dec, float)), np.radians(27.12825)
    return np.abs(np.degrees(np.arcsin(np.sin(d)*np.sin(p) + np.cos(d)*np.cos(p)*np.cos(a))))


def sky(args, log, simulated):
    t0 = time.time()
    tag = 'SIMULATED SKY, NOT DATA' if simulated else 'REAL SKY'
    R = Record()
    log('gates record data/dr4_wx_height_gates.txt, made by this version of the program: bins ' + ', '.join(f'{b} {"PASS" if g else "FAILED"}' for b, g in zip(BINS, R.ok))
        + '; sentences not read: ' + (', '.join(n for n in SENT if not R.call[n][1]) or 'none'))
    Dc = M.load_samples(not simulated, log)
    p1 = X.P1(not simulated, log, names=('main',), cat=False)
    S4 = p1.S['rv4']['main']
    if simulated:                                         # the sky of data/dr4_wx_jeans_skytest.txt, as in dr4_wx_jeans.sky
        sim = M.Simulator(Dc)
        coff = M.common_offset(Dc)
        sim.Q['p1']['has_rv4'] = Dc['p1'].Pm['has_rv4'].astype(bool)
        with X.rv4_mode():
            sim.sky('p1', [4242], alpha=M.ALPHA_P1, comp=0.10)
        s4 = (Dc['p1'].ln + coff['p1'], Dc['p1'].gam)
        sim.sky('wb5', [4242], alpha=M.ALPHA_TRUE, comp=0.10)
        s5 = (Dc['wb5'].ln + coff['wb5'], Dc['wb5'].gam)
        log('SIMULATED: the sky of data/dr4_wx_jeans_skytest.txt (seed 4242); classes from the real photometry; differences of the releases and of the radial velocities are random numbers')
    else:
        P = p1.P['rv4']
        s4 = (np.log(np.asarray(P['vt'], float)[S4.rows]), np.asarray(P['gam'], float)[S4.rows])
        s5 = Dc['wb5'].sky
    if not all(np.all(np.isfinite(x)) for x in s4 + tuple(s5)):
        raise Stop('non-finite velocities')
    Dc['wb5'].set_sky(*s5)
    S4.set_sky(*s4)
    D = {'wb5': Dc['wb5'], 'p1': S4}
    q = FM.make(D, 'all')
    q.set()
    F = FM.Forms(q)
    bs = M.Counts(2000)
    C = FM.gpu_counts(bs, q)
    form = fitted(F, C)
    JQ = JN.Jeans(q, WXR.bank(1_000_000, 101))
    JQ.sky()
    # ---- identity
    src = 'dr4_wx_jeans_skytest.txt' if simulated else 'dr4_wx_jeans_sky.txt'
    log('')
    log(f'IDENTITY [{tag}], (e): the numbers of the thirtieth addition through the functions of step Q, 2,000 resamples, against data/{src}; the run stops here if a line fails')
    want, good = recorded(os.path.join(DATA, src)), True
    jok = JN.Record().ok
    for k in OBJ:
        for s in range(3):
            o, ob = JQ.equal(k, s, form[k])[0], JQ.equal(k, s, form[k], C)[0]
            a = f'{JN.cval(o)[T0, 0]:.4f} {J.pct(JN.cval(ob)[T0])}'
            good &= a == want['C', k, s]
            log(f'  {SHORT[k]:>5s}, C of the sky, {BINS[s]}: {a}; recorded {want["C", k, s]}  {"PASS" if a == want["C", k, s] else "FAIL"}')
        y = []
        for b in WIDE:
            if not (jok['a', b] and jok['b', b]):
                y.append('not read: gate failed')
                continue
            q.con[k][b].set_boot(bs)
            y.append(f'{JN.gamma(JQ.groups(k, b, form[k]))[T0, 0]:.4f} {J.pct(JN.gamma(JQ.groups(k, b, form[k], True))[T0])}')
        a = ' | '.join(y)
        good &= a == want['G', k]
        log(f'  {SHORT[k]:>5s}, Gamma: {a}; recorded {want["G", k]}  {"PASS" if a == want["G", k] else "FAIL"}')
    if not good:
        raise Stop('the identity failed; no new number was computed')
    # ---- set-up of step P
    H = Height(D, log)
    L = Look(q, JQ, F, H.cls, H.red)
    photometry(H, L, log)
    okb = {s: s == 0 or (jok['a', s] and jok['b', s]) for s in range(4)}          # the gates of step Q
    okg = {b: okb[b] and R.ok[b] for b in WIDE}                                   # P3: and the marks of (a) in the bin
    no = 'not read: gate failed'
    V = {(k, s): L.vals(k, s, form[k]) for k in OBJ for s in range(4)}
    T = {(k, s): L.table(k, s, form[k], V[k, s]) for k in OBJ for s in range(4)}
    TB = {(k, s): L.table_boot(k, s, form[k], C) for k in OBJ for s in range(4)}
    HH = {(k, s): L.coarse(k, s, form[k]) for k in OBJ for s in range(4)}
    e = max(abs(level(T[k, 0], 0, None)[0] - JN.cval(JQ.equal(k, 0, form[k])[0])[T0, 0]) for k in OBJ)
    e = max([e] + [abs(gamma(T[k, b], T[k, 0], 0, None, k == 'both') - JN.gamma(JQ.groups(k, b, form[k]))[T0, 0]) for k in OBJ for b in WIDE])
    log(f'the sums by class of this program, all classes together, against step Q: largest difference {e:.0e}')
    if not e < 1e-9:
        raise Stop('the sums by class do not add up to step Q')
    # ---- P2
    log('')
    log(f'P2 [{tag}]. THE LEVEL BY CLASS: C sky / C reference (pairs with u up to 2), C of the sky, level of the median (sky minus reference, ln u); [5th, 95th] of 2,000 resamples')
    lev = {}
    for r in (0, 1):
        for k in OBJ:
            for s in range(4):
                if not okb[s]:
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}: {no}')
                    continue
                W = L.W(k, s, C)
                for c in (None, 0, 1, 2):
                    a, b, n = level(T[k, s], r, c)
                    t = 'all' if c is None else CLS[c]
                    if n < NMIN:
                        log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}, {t}: {int(n)} pairs')
                        continue
                    x, y, _ = level(TB[k, s], r, c)
                    lev[r, k, s, t] = a/b, x/y
                    m = L.mask(k, s, r, c)*1.0
                    p, pb = L.median(k, s, form[k], m, None, W*cp.asarray(m), HH[k, s])
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}, {t}: {int(n)} pairs, level {a/b:.4f} {J.pct(x/y)}, C {a:.4f} {J.pct(x)}, median {p:+.4f} {J.pct(pb, "+")}')
    log('  differences of level against 2,000 dealings of the classes among the pairs of the same sample, bin and cell of mass and distance')
    diff, DE = {}, {}
    for r in (0, 1):
        for k in OBJ:
            for s in range(4):
                DE[k, s, r] = Deal(L.cat(k, s, L.group), args.ndeal, [77, OBJ.index(k), s, r], L.cat(k, s, H.red) if r else None)
                if not okb[s]:
                    continue
                x = DE[k, s, r].differences(V[k, s], L.cat(k, s, H.cls))
                for (v, nul), cl in zip(x, 'BL'):
                    if not np.isfinite(v):
                        log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}, level {cl} - A: fewer than 100 pairs in a class')
                        continue
                    lo, hi, pl = place(v, nul)
                    diff[r, k, s, cl] = v, lo, hi, pl
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}, level {cl} - A {v:+.4f} {J.pct(lev[r, k, s, cl][1] - lev[r, k, s, "A"][1], "+")}; dealings 2.5th to 97.5th '
                        f'{lo:+.4f} to {hi:+.4f}, share below {pl:.4f}')
    L0 = Look(q, JQ, F, H.cls0, H.red)
    log('  a check: the same with the ridge as the plan words it (white dwarfs at its blue end), both as one, all colours; no reading')
    for s in range(3):
        if okb[s]:
            t0_ = L0.table('both', s, form['both'], V['both', s])
            y = [level(t0_, 0, c) for c in (0, 1, 2)]
            x = DE['both', s, 0].differences(V['both', s], L0.cat('both', s, H.cls0))
            log(f'  {BINS[s]}: ' + ', '.join(f'{CLS[c]} {a/b:.4f} ({int(n)})' for c, (a, b, n) in enumerate(y)) + '; ' + '; '.join(
                '{} - A {:+.4f}, dealings {:+.4f} to {:+.4f}, share below {:.4f}'.format(cl, v, *place(v, z)) for (v, z), cl in zip(x, 'BL') if np.isfinite(v)))
    # ---- P3
    log('')
    log(f'P3 [{tag}]. WIDE OVER CLOSE BY CLASS: Gamma (trim 2), the levels of the wide bin and of its matched anchor, the median number (form of the full samples held); [5th, 95th]; '
        'Newtonian skies of (a): mean (scatter)')
    gm = {}
    for r in (0, 1):
        for k in OBJ:
            for b in WIDE:
                if not okg[b]:
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[b]}: {no}')
                    continue
                for c in (None, 0, 1):
                    t = 'all' if c is None else CLS[c]
                    n = [int(level(T[k, s], r, c)[2]) for s in (b, 0)]
                    if min(n) < NMIN:
                        log(f'  {REDS[r]}, {SHORT[k]}, {BINS[b]}, {t}: {n[0]} wide, {n[1]} close pairs')
                        continue
                    a = T[k, b], T[k, 0], r, c, k == 'both'
                    ab = TB[k, b], TB[k, 0], r, c, k == 'both', T[k, b], T[k, 0]
                    g, gb = gamma(*a), gamma(*ab)
                    (lw, lc), (lwb, lcb) = gamma(*a, parts=True), gamma(*ab, parts=True)
                    v, vb = L.number(k, b, form[k], r, c, T[k, b], T[k, 0], C=C, H=HH)
                    gm[r, k, b, t] = g, gb, v, vb
                    m = [R.r.get((x, k, r, t)) for x in ('gam', 'med')]
                    m = [f' (skies {y[0][b - 1]:.4f} ({y[1][b - 1]:.4f}))' if y else '' for y in m]
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[b]}, {t}: {n[0]} wide, {n[1]} close; Gamma {g:.4f} {J.pct(gb)}{m[0]}; level wide {lw:.4f} {J.pct(lwb)}, anchor {lc:.4f} {J.pct(lcb)}; '
                        f'median number {v:.4f} {J.pct(vb)}{m[1]}' + ('; no reading' if t == 'B' else ''))
                if (r, k, b, 'A') in gm:
                    a, z = gm[r, k, b, 'A'], gm[r, k, b, 'all']
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[b]}, A minus all: Gamma {a[0] - z[0]:+.4f} {J.pct(a[1] - z[1], "+")}; median number {a[2] - z[2]:+.4f} {J.pct(a[3] - z[3], "+")}')
    log('  the nine cells (mass light to heavy, in each near to far), both as one: share of the pairs of the cell kept by the class; and the close pairs of the class in it (used from 30)')
    for r in (0, 1):
        for c in (0, 1):
            for s in range(4):
                a, b = pick(T['both', s], r, c)[:, 6], pick(T['both', s], r, None)[:, 6]
                log(f'  {REDS[r]}, class {CLS[c]}, {BINS[s]}: ' + ' '.join(f'{x/max(y, 1):.3f}' for x, y in zip(a, b)) + (f'; pairs {" ".join(str(int(x)) for x in a)}'))
    # ---- P4
    log('')
    log(f'P4 [{tag}]. THE FASTEST PAIRS: counts by u, sky (reference); counts of the classes A/B/L/rest of the sky in brackets')
    U = {nm: np.exp(q.S[nm].ln) for nm in NAMES}
    BD = {(k, s): L.bands(k, s, form[k]) for k in OBJ for s in range(4)}
    for r in (0, 1):
        for k in OBJ:
            for s in range(4):
                m, u, c, y = L.mask(k, s, r, None), L.cat(k, s, U), L.cat(k, s, H.cls), []
                for i, t in SLICE:
                    z = m & (u > UB[i]) & (u <= UB[i + 1])
                    y.append(f'{t}: {int(z.sum())} ({BD[k, s][m, i, 0].sum():.2f}) [{"/".join(str(int(np.sum(z & (c == j)))) for j in range(4))}]')
                log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}, {int(m.sum())} pairs: ' + ', '.join(y))
    log('  C of the sky minus C of the reference (which stands for 1) by band of u: contribution of the sky, of the reference, difference; pairs with u up to 2')
    for r in (0, 1):
        for k in OBJ:
            for s in range(4):
                if not okb[s]:
                    log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}: {no}')
                    continue
                m, u, v = L.mask(k, s, r, None), L.cat(k, s, U), V[k, s]
                y, B = LAM*v[:, 0] + MU*v[:, 1], BD[k, s][m]
                o = np.array([y[m & (u > a) & (u <= b)].sum() for a, b in zip(UB[:4], UB[1:5])])/v[m, 2].sum()
                e = (LAM*B[:, :4, 1] + MU*B[:, :4, 2]).sum(0)/B[:, :4, 0].sum()
                o, e = (np.array([v[0], v[1], v[2] + v[3]]) for v in (o, e))
                log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}: ' + '; '.join(f'{t} {a:.4f}, {b:.4f}, {a - b:+.4f}' for t, a, b in zip(('u to 1', '1 to 1.414', '1.414 to 2'), o, e)) + f'; sum {o.sum() - e.sum():+.4f}')
    log('  the two terms of C by slice: means of u_par^2 - n_par and u_perp^2 - n_perp of the sky, their ratio; the same ratio of the reference; the three closer bins together, and each bin')
    A2 = {nm: np.empty((D[nm].n, 2)) for nm in NAMES}
    for nm in NAMES:
        for s in range(4):
            A2[nm][q.S[nm].pos[s]] = JQ.o[nm, s][0][:, :2]                          # no trim
    for r in (0, 1):
        for k in OBJ:
            for S_ in ((0, 1, 2), (0,), (1,), (2,)):
                y = []
                for i, t in ((0, 'to 1'), (1, '1-1.414')) + SLICE:
                    o = np.concatenate([L.cat(k, s, A2)[L.mask(k, s, r, None) & (L.cat(k, s, U) > UB[i]) & (L.cat(k, s, U) <= UB[i + 1])] for s in S_])
                    e = sum(BD[k, s][L.mask(k, s, r, None), i].sum(0) for s in S_)
                    if len(o) == 0:
                        y.append(f'{t}: no pair')
                        continue
                    a, b = o.mean(0)
                    y.append(f'{t} ({len(o)}): {a:.3f}, {b:.3f}, {a/b:.2f}; ' + (f'{e[1]/e[2]:.2f}' if e[0] > 0.05 else 'none in the reference'))
                log(f'  {REDS[r]}, {SHORT[k]}, {BINS[S_[0]] if len(S_) == 1 else "three closer bins"}: ' + ' | '.join(y))
    log('  share of class B in each slice and among the other pairs (u up to 1.414); dealings: 2.5th to 97.5th percentile of the share, share of the dealings below')
    fast = {}
    for r in (0, 1):
        for k in OBJ:
            for lo_, hi_, t in ((FAST, 1.5, '1.414-1.5'), (1.5, 2.0, '1.5-2'), (2.0, np.inf, 'above 2'), (FAST, 2.0, '1.414-2')):
                tot, y = np.zeros(4, int), []
                nul = 0
                for s in (0, 1, 2, None):
                    if s is None:
                        n, z, w = tot, nul, 'three closer bins'
                    else:
                        m, u, c = L.mask(k, s, r, None), L.cat(k, s, U), L.cat(k, s, H.cls)
                        g, o = m & (u > lo_) & (u <= hi_), m & (u <= FAST)
                        n = np.array([np.sum(g & (c == 1)), np.sum(g), np.sum(o & (c == 1)), np.sum(o)])
                        z = DE[k, s, r].sums(g*1.0, c, (1,))[:, 0]
                        tot, nul, w = tot + n, nul + z, BINS[s]
                    if n[1] == 0:
                        y.append(f'{w}: no pair')
                        continue
                    lo, hi, pl = place(n[0], z)
                    fast[r, k, s, t] = n[0], n[1], n[2]/n[3], lo, hi, pl
                    y.append(f'{w}: {n[0]} of {n[1]} ({n[0]/n[1]:.3f}), others {n[2]/n[3]:.3f}, {lo/n[1]:.3f} to {hi/n[1]:.3f}, {pl:.4f}')
                log(f'  {REDS[r]}, {SHORT[k]}, {t}: ' + ' | '.join(y))
    log('  medians in the three closer bins: pairs above 1.414 / the others / the others weighted to the bins of the fast pairs (fast pairs with a value, others)')
    chg, rvd = release_change(D, simulated), rv_change(D, simulated, log)

    def G(f):
        return {nm: np.asarray(f(D[nm].Pm), float) for nm in NAMES}
    prop = {'larger ruwe': (G(lambda P: np.maximum(P['ruwe1_d'], P['ruwe2_d'])), '.4f'), 'G of the fainter star': (G(lambda P: np.maximum(P['g1_e'], P['g2_e'])), '.3f'),
            'distance, pc': (G(lambda P: P['dist_pc']), '.1f'), 'separation, arcsec': (G(lambda P: P['theta_arcsec']), '.2f'),
            'mass ratio': (G(lambda P: np.minimum(P['m1'], P['m2'])/np.maximum(P['m1'], P['m2'])), '.3f'),
            'mean BP-RP of the two stars': ({nm: np.where(valid(H.col[nm]).all(1), np.where(valid(H.col[nm]), H.col[nm], 0).mean(1), np.nan) for nm in NAMES}, '.3f'),
            'galactic latitude, |b|': (G(lambda P: gal_lat(P['ra1'], P['dec1'])), '.1f'),
            'difference of the two EDR3 parallaxes over its error': (G(lambda P: np.abs(P['plx1_e'] - P['plx2_e'])/np.hypot(P['eplx1_e'], P['eplx2_e'])), '.3f'),
            'difference between the releases, formal errors': (chg, '.3f'), 'radial-velocity difference, km/s': ({nm: rvd[nm][0] for nm in NAMES}, '.3f'),
            'the same over its error': ({nm: rvd[nm][1] for nm in NAMES}, '.3f')}
    for r in (0, 1):
        for k in OBJ:
            y = []
            for t, (d, ft) in prop.items():
                m = {s: L.mask(k, s, r, None) for s in range(3)}
                v, w, b = (np.concatenate(x) for x in zip(*[(L.cat(k, s, d)[m[s]], L.cat(k, s, U)[m[s]] > FAST, np.full(int(m[s].sum()), s)) for s in range(3)]))
                g = np.isfinite(v)
                v, w, b = v[g], w[g], b[g]
                if w.sum() == 0:
                    y.append(f'{t}: no fast pair')
                    continue
                f = np.bincount(b[w], minlength=3)/np.maximum(np.bincount(b[~w], minlength=3), 1)
                y.append(f'{t} {np.median(v[w]):{ft}} / {np.median(v[~w]):{ft}} / {M.wmed(v[~w], f[b[~w]]):{ft}} ({int(w.sum())}, {int((~w).sum())})')
            log(f'  {REDS[r]}, {SHORT[k]}: ' + '; '.join(y))
    # ---- P5
    log('')
    log(f'P5 [{tag}]. DESCRIPTIONS, no reading: the level [5th, 95th] (pairs); both samples as one; thirds have their edges from the three closer bins together')
    W = {s: L.W('both', s, C) for s in range(3)}

    def split(title, groups, r):
        """groups: [(name, {sample: mask})]"""
        for s in range(3):
            if not okb[s]:
                continue
            v, y = cp.asarray(V['both', s]), []
            for t, g in groups:
                m = L.cat('both', s, g) & L.mask('both', s, r, None)
                if m.sum() < NMIN:
                    y.append(f'{t}: {int(m.sum())} pairs')
                    continue
                m_ = cp.asarray(m*1.0)
                p, b = cp.asnumpy(m_ @ v), cp.asnumpy((W[s]*m_) @ v)
                y.append(f'{t}: {cval(p[:3])/cval(p[3:6]):.4f} {J.pct(cval(b[:, :3])/cval(b[:, 3:6]))} ({int(m.sum())})')
            log(f'  {title}, {REDS[r]}, {BINS[s]}: ' + '; '.join(y))

    def parts_of(d, base, n=3, own=False):
        """n groups of equal number of the property d among the pairs `base` of the three closer bins (own: edges of each sample)"""
        sel = {nm: base[nm] & np.isfinite(d[nm]) & (q.S[nm].sb < 3) for nm in NAMES}
        pq = 100*np.arange(1, n)/n
        ed = np.percentile(np.concatenate([d[nm][sel[nm]] for nm in NAMES]), pq)
        b = {nm: np.searchsorted(np.percentile(d[nm][sel[nm]], pq) if own else ed, d[nm]) for nm in NAMES}
        lab = [f'part {i + 1}' for i in range(n)] if own else [f'to {ed[0]:.3g}'] + [f'{x:.3g} to {y:.3g}' for x, y in zip(ed, ed[1:])] + [f'above {ed[-1]:.3g}']
        return [(lab[i], {nm: sel[nm] & (b[nm] == i) for nm in NAMES}) for i in range(n)]
    inn = {nm: (H.k[nm] < 3).all(1) for nm in NAMES}
    al = {nm: np.ones(D[nm].n, bool) for nm in NAMES}
    top = {nm: np.where(inn[nm], np.min(np.nan_to_num(H.d[nm], nan=99.0), 1), np.nan) for nm in NAMES}
    ed = (-1.2, -0.8, -0.6, -0.4, -0.2, 0.0, 0.4, 1.2001)
    for r in (0, 1):
        split('delta of the higher star', [(f'{a:.1f} to {b:.1f}', {nm: (top[nm] >= a) & (top[nm] < b) for nm in NAMES}) for a, b in zip(ed, ed[1:])], r)
        split('|delta_1 - delta_2| by thirds', parts_of({nm: np.abs(H.d[nm][:, 0] - H.d[nm][:, 1]) for nm in NAMES}, inn), r)
        for c in (0, 1):
            split(f'difference between the releases by thirds, class {CLS[c]}', parts_of(chg, {nm: H.cls[nm] == c for nm in NAMES}), r)
        split('distance by thirds, pc', parts_of(prop['distance, pc'][0], al), r)
        split('larger ruwe by quarters of the clean pairs of each sample', parts_of(prop['larger ruwe'][0], al, 4, True), r)
        split('G of the fainter star by thirds', parts_of(prop['G of the fainter star'][0], al), r)
    log('  median of the difference between the releases, in formal errors, by class')
    for r in (0, 1):
        for k in OBJ:
            y = []
            for s in range(4):
                d = L.cat(k, s, chg)
                x = [d[L.mask(k, s, r, c) & np.isfinite(d)] for c in (None, 0, 1, 2)]
                y.append(f'{BINS[s]} ' + ', '.join(f'{t} {np.median(v):.3f}' if len(v) >= NMIN else f'{t} ({len(v)} pairs)' for t, v in zip(('all', 'A', 'B', 'L'), x)))
            log(f'  {REDS[r]}, {SHORT[k]}: ' + ' | '.join(y))
    log('  the two terms of C, along over across the line, sky and reference, by class; pairs with u up to 2')
    for r in (0, 1):
        for k in OBJ:
            for s in range(3):
                if not okb[s]:
                    continue
                y = []
                for c in (None, 0, 1, 2):
                    x, b = pick(T[k, s], r, c).sum(0), pick(TB[k, s], r, c).sum(1)
                    if x[6] >= NMIN:
                        y.append(f'{"all" if c is None else CLS[c]} {x[0]/x[1]:.3f} {J.pct(b[:, 0]/b[:, 1], d=3)}, {x[3]/x[4]:.3f}')
                log(f'  {REDS[r]}, {SHORT[k]}, {BINS[s]}: ' + '; '.join(y))
    log('  the close bin, level of the other sample minus that of the paper\'s pairs, class by class')
    for r in (0, 1):
        y = []
        for t in ('all', 'A', 'B', 'L'):
            a, b = lev.get((r, 'wb5', 0, t)), lev.get((r, 'p1', 0, t))
            y.append(f'{t}: {a[0]:.4f} - {b[0]:.4f} = {a[0] - b[0]:+.4f} {J.pct(a[1] - b[1], "+")}' if a and b else f'{t}: fewer than 100 pairs')
        log(f'  {REDS[r]}: ' + '; '.join(y))
    log('  slope p of the counts in projected separation, dN/ds ~ s^-p inside each bin (standard error)')
    sep = {nm: D[nm].cov['s'] for nm in NAMES}
    for r in (0, 1):
        for k in OBJ:
            y = []
            for s in range(4):
                x = [L.cat(k, s, sep)[L.mask(k, s, r, c)] for c in (None, 0, 1, 2)]
                y.append(f'{BINS[s]} ' + ', '.join('{} {:.2f} ({:.2f})'.format(t, *slope(v, SEDGE[s], SEDGE[s + 1])) if len(v) >= NMIN else f'{t} ({len(v)} pairs)' for t, v in zip(('all', 'A', 'B', 'L'), x)))
            log(f'  {REDS[r]}, {SHORT[k]}: ' + ' | '.join(y))
    # ---- readings
    log('')
    log(f'READINGS OF P [{tag}], both samples as one, all colours; the redder pairs quoted beside them')
    for cl in 'BL':
        if not R.ok[0]:
            log(f'  L1, {cl} minus A: {no}')
            continue
        if (0, 'both', 0, cl) not in diff:
            log(f'  L1, {cl} minus A: fewer than 100 pairs')
            continue
        v, lo, hi, pl = diff[0, 'both', 0, cl]
        t, n = read_L1(cl, v, lo, hi)
        p = [R.r['call', f'L1 {cl} {w}', 0, ''][1] for w in ('higher', 'lower')]
        log(f'  L1, close bin, level {cl} - A {v:+.4f}; dealings {lo:+.4f} to {hi:+.4f}, share below {pl:.4f} => {say(R.call, n, t)}'
            + ('' if n else f'; "higher" is said in {p[0][0]:.3f} and {p[0][1]:.3f}, "lower" in {p[1][0]:.3f} and {p[1][1]:.3f} of the skies of b1 and b2'))
        if (1, 'both', 0, cl) in diff:
            v, lo, hi, pl = diff[1, 'both', 0, cl]
            log(f'      redder pairs: {v:+.4f}; dealings {lo:+.4f} to {hi:+.4f}, share below {pl:.4f}')
    if all((0, 'both', 0, c) in lev for c in 'AB'):
        a, b = (lev[0, 'both', 0, c][0] for c in 'AB')
        log(f'  L2, close bin: level of A {a:.4f}, of B {b:.4f}' + ('; redder pairs {:.4f}, {:.4f}'.format(*(lev[1, 'both', 0, c][0] for c in 'AB')) if (1, 'both', 0, 'B') in lev else ''))
        near, above = [], True
        for i, c in enumerate(TAGS):
            (ma, sa), (mb, sb) = R.r['close', i + 1, 0, 'A'], R.r['close', i + 1, 0, 'B']
            za, zb = (a - ma[0])/sa[0], (b - mb[0])/sb[0]
            log(f'      {c}: A {ma[0]:.4f} ({sa[0]:.4f}), distance {za:+.2f}; B {mb[0]:.4f} ({sb[0]:.4f}), distance {zb:+.2f} scatters')
            if abs(za) <= 2 and abs(zb) <= 2:
                near.append(c.split(':')[0])
            if i < len(CASES):
                above &= za > 2
        log(f'      => cases within twice whose scatter both lie: {", ".join(near) if near else "none"}'
            + (f'; the level of A lies above the mean plus twice the scatter of every case of (b): {L2_NO}' if above else '; the level of A does not lie above every case of (b)'))
    for b in WIDE:
        if not okg[b]:
            log(f'  L3, {BINS[b]}: {no}')
            continue
        for r in (0, 1):
            if (r, 'both', b, 'A') not in gm or ('gam', 'both', r, 'A') not in R.r:
                continue
            (a, ab), (g, gb) = gm[r, 'both', b, 'A'][:2], gm[r, 'both', b, 'all'][:2]
            (m, s), (md, sd) = R.r['gam', 'both', r, 'A'], R.r['cut', 'both', r, 'A']
            z, t, n = read_L3(a, m[b - 1], s[b - 1], b)
            zc, tc, nc = read_cut(a - g, md[b - 1], sd[b - 1], b)
            if r == 0:
                log(f'  L3, {BINS[b]}: Gamma of class A {a:.4f} {J.pct(ab)}; skies {m[b - 1]:.4f}, scatter {s[b - 1]:.4f}; distance {z:+.2f} => {say(R.call, n, t)}')
                log(f'      Gamma of all pairs {g:.4f} {J.pct(gb)}; A minus all {a - g:+.4f}, less its mean on the skies {md[b - 1]:+.4f}; scatter {sd[b - 1]:.4f}; distance {zc:+.2f} => {say(R.call, nc, tc)}')
            else:
                log(f'      redder pairs: Gamma of class A {a:.4f} {J.pct(ab)}, distance {z:+.2f}; all {g:.4f}; A minus all {a - g:+.4f}, distance {zc:+.2f}')
    for r in (0, 1):
        t = 'redder pairs, ' if r else ''
        if (r, 'both', None, '1.414-2') not in fast:
            log(f'  L4, {t}the three closer bins: no pair with u in 1.414-2')
            continue
        b_, f_, o_, lo, hi, pl = fast[r, 'both', None, '1.414-2']
        x = f'{b_} of {f_} pairs with u in 1.414-2 are of class B ({b_/f_:.3f}; the others {o_:.3f}); dealings {lo/f_:.3f} to {hi/f_:.3f}, share below {pl:.4f}'
        if r:
            log(f'      {t}{x}')
        else:
            y = b_ > hi
            log(f'  L4, the three closer bins: {x} => {say(R.call, "L4 over-represented" if y else None, L4_YES if y else L4_NO)}'
                + ('' if y else '; it is said in {:.3f} and {:.3f} of the skies of b1 and b2'.format(*R.r['call', 'L4 over-represented', 0, ''][1])))
    log('  a reading is not a cause; no verdict on a law of gravity is drawn')
    log(f'{tag}: done in {time.time() - t0:.0f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'skytest', 'sky'])
    ap.add_argument('--synthetic', action='store_true', help='with sky: simulated velocities, no measured one (the same as mode skytest)')
    ap.add_argument('--after-stop', action='store_true', help='allow a real run after one that did not complete')
    ap.add_argument('--nsky', type=int, default=800)
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--ndeal', type=int, default=2000)
    ap.add_argument('--trial', help='write the record to this file instead (trial runs; not for the real sky)')
    args = ap.parse_args()
    name = 'skytest' if args.mode == 'sky' and args.synthetic else args.mode
    real = name == 'sky'
    if real:
        if args.trial or args.ndeal != 2000 or args.nboot != 2000:
            raise SystemExit('STOP: --trial and other numbers of resamples or dealings are not for the real sky')
        why = guard(OUT['sky'], MARK, DATA, args.after_stop)
        if why:
            raise SystemExit('STOP: ' + why)
        try:
            Record()                                      # before the marker: a missing gates record is not a started read
        except Stop as e:
            raise SystemExit(f'STOP: {e}')
        cp.zeros(1).sum().item()                          # and a GPU that does not answer
        with open(MARK, 'a', encoding='ascii', newline='\n') as f:
            f.write(f'real run of calcs/dr4_wx_height.py started {WXR.utcnow()}\n')
    lines, t = [], time.time()

    def log(s):
        ind = ' '*(len(s) - len(s.lstrip()))
        for x in textwrap.wrap(s, 198, subsequent_indent=ind + ' '*6, break_long_words=False, break_on_hyphens=False) or ['']:
            print(x, flush=True)
            lines.append(x)
    log(f'dr4_wx_height.py mode {name}{" --after-stop" if args.after_stop else ""}; started {WXR.utcnow()} (UTC, from the clock)')
    log(f'program calcs/dr4_wx_height.py SHA-256 {WXR.sha256(os.path.abspath(__file__))}')
    for f in ('jeans', 'form', 'uneq', 'rad', 'idx', 'read', 'common', 'e3', 'match', 'p1pairs', 'noise'):
        log(f'imported calcs/dr4_wx_{f}.py SHA-256 {WXR.sha256(os.path.join(HERE, f"dr4_wx_{f}.py"))}' + (' (asserted)' if f in ('read', 'common') else ''))
    out, done = args.trial or OUT[name], False
    try:
        {'selftest': lambda: selftest(args, log), 'gates': lambda: gates(args, log), 'skytest': lambda: sky(args, log, True), 'sky': lambda: sky(args, log, False)}[name]()
        done = True
    except Stop as e:
        log(f'STOP: {e}')
        raise SystemExit(1)
    finally:
        log(f'finished {WXR.utcnow()}; total run time {time.time() - t:.1f} s' + ('' if done else '; THE RUN DID NOT COMPLETE'))
        if not done:
            out = os.path.join(DATA, f'{STOPPED}_{time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())}.txt') if real else out.replace('.txt', '_incomplete.txt')
        with open(out, 'w', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
        print(f'written {os.path.basename(out)}')
        if real and done:
            os.remove(MARK)


if __name__ == '__main__':
    main()
